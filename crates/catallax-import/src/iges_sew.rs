//! Sewing of IGES trimmed surfaces into solids and surface models.
//!
//! IGES 143 and 144 faces carry their own model-space boundary curves and no
//! shared topology. Pieces of a boundary are chained by exact endpoint
//! equality, so a piece written end to start still closes its loop. Faces
//! then share an edge when their pieces are the same exact curve between the
//! same two points. Nothing joins by proximity.
//!
//! Writers disagree about which side a loop runs on, so each face takes its
//! side from its geometry where that is decided exactly: the corner order of a
//! complete rational patch, or the signed area of a planar loop. Other faces
//! keep the IGES reading, the face on the left of its loops about the surface
//! normal. Faces joined by edges are then turned to use each shared edge once
//! in each direction. A closed group is a solid, turned outward when a scratch
//! build proves its volume negative; an open group is a surface model.

use std::collections::BTreeMap;

use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational, Sign};
use catallax_shapes::spline_tools::RationalSplineCurve;
use catallax_topology::Model;

use crate::exact::{cross, dot, is_zero, sub};
use crate::iges::SewnGroup;
use crate::{
    Curve, Face, FaceLoop, FaceTolerance, ImportRefusal, OrientedEdge, Placement, Solid,
    StepSplineCurve, StepSplineSurface, Surface, SurfaceModel, SurfaceShell, Vec3, Vertex,
};

/// One model-space boundary curve, with its ends along its own direction.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    /// The curve's directory entry, such as `"D7"`.
    pub(crate) name: String,
    /// The curve; its natural direction runs from `start` to `end`.
    pub(crate) curve: Curve,
    pub(crate) start: Vec3,
    pub(crate) end: Vec3,
}

/// A face read from a trimmed or bounded surface, before sewing.
pub(crate) struct Patch {
    /// The surface entity's directory entry, the face key.
    pub(crate) name: String,
    pub(crate) surface: Surface,
    /// Whether the surface's normal is the IGES surface normal.
    pub(crate) agrees: bool,
    /// Which loops run against the IGES normal's directions for them (outer
    /// counter-clockwise, others clockwise), when the surface's parameters
    /// decide them, as for a surface of revolution.
    pub(crate) sides: Option<Vec<bool>>,
    /// Chained loops, outer first, each piece with its direction of travel.
    pub(crate) loops: Vec<Vec<(Piece, bool)>>,
}

fn not_solid(detail: impl Into<String>) -> ImportRefusal {
    ImportRefusal::NotSolid {
        detail: detail.into(),
        refusal: None,
    }
}

fn text(p: &Vec3) -> String {
    format!("({}, {}, {})", p[0], p[1], p[2])
}

fn gap(face: &str, from: &Vec3, to: &Vec3) -> ImportRefusal {
    not_solid(format!(
        "the boundary curves of {face} do not meet exactly: one ends at {} and the next starts at {}",
        text(from),
        text(to)
    ))
}

/// Puts the pieces of one boundary in travel order. Each piece is travelled
/// from whichever end meets the previous piece; the first follows the second.
pub(crate) fn chain(face: &str, pieces: Vec<Piece>) -> Result<Vec<(Piece, bool)>, ImportRefusal> {
    chain_within(face, pieces, &Rational::zero())
}

/// Whether two points are the same point, or within `tolerance` of each other.
fn within(a: &Vec3, b: &Vec3, tolerance: &Rational) -> bool {
    if tolerance.sign() != Sign::Positive {
        return a == b;
    }
    let d = sub(a, b);
    dot(&d, &d) <= tolerance * tolerance
}

/// Puts the pieces of one boundary in travel order within a tolerance.
pub(crate) fn chain_within(
    face: &str,
    pieces: Vec<Piece>,
    tolerance: &Rational,
) -> Result<Vec<(Piece, bool)>, ImportRefusal> {
    let Some(first) = pieces.first() else {
        return Err(ImportRefusal::Malformed {
            detail: format!("{face} has an empty boundary"),
        });
    };
    if pieces.len() == 1 {
        if !within(&first.start, &first.end, tolerance) {
            return Err(gap(face, &first.end, &first.start));
        }
        return Ok(pieces.into_iter().map(|p| (p, true)).collect());
    }
    let next = &pieces[1];
    let forward =
        if within(&first.end, &next.start, tolerance) || within(&first.end, &next.end, tolerance) {
            true
        } else if within(&first.start, &next.start, tolerance)
            || within(&first.start, &next.end, tolerance)
        {
            false
        } else {
            return Err(gap(face, &first.end, &next.start));
        };
    let origin = if forward {
        first.start.clone()
    } else {
        first.end.clone()
    };
    let mut at = origin.clone();
    let mut out = Vec::with_capacity(pieces.len());
    for (i, piece) in pieces.into_iter().enumerate() {
        let along = if i == 0 {
            forward
        } else if within(&piece.start, &at, tolerance) {
            true
        } else if within(&piece.end, &at, tolerance) {
            false
        } else {
            return Err(gap(face, &at, &piece.start));
        };
        at = if along {
            piece.end.clone()
        } else {
            piece.start.clone()
        };
        out.push((piece, along));
    }
    if !within(&at, &origin, tolerance) {
        return Err(gap(face, &at, &origin));
    }
    Ok(out)
}

/// A curve between two points, independent of the direction it was written in.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(crate) enum Key {
    Segment(Vec3, Vec3),
    Arc(Vec3, Vec3, Vec3, Rational, Vec3),
    Ring(Vec3, Vec3, Rational, Vec3),
    Spline(usize, Vec<Vec3>, Vec<Rational>, Vec<Rational>),
}

/// `v` divided by its first nonzero coordinate, or by that coordinate's
/// absolute value when `keep_sign` holds.
fn scaled(v: &Vec3, keep_sign: bool) -> Vec3 {
    let first = v
        .iter()
        .find(|x| !x.is_zero())
        .cloned()
        .unwrap_or_else(Rational::one);
    let by = if keep_sign { first.abs() } else { first };
    std::array::from_fn(|i| &v[i] / &by)
}

fn negated(v: &Vec3) -> Vec3 {
    std::array::from_fn(|i| &Rational::zero() - &v[i])
}

/// The key of a piece and whether the piece runs along the key's direction.
pub(crate) fn key(piece: &Piece) -> (Key, bool) {
    let (a, b) = (&piece.start, &piece.end);
    match &piece.curve {
        Curve::Circle(place, radius) if a == b => {
            let axis = scaled(&place.axis, false);
            let along = dot(&axis, &place.axis).sign() == Sign::Positive;
            (
                Key::Ring(a.clone(), place.origin.clone(), radius.clone(), axis),
                along,
            )
        }
        Curve::Circle(place, radius) => {
            let along = a < b;
            let (s, e, axis) = if along {
                (a.clone(), b.clone(), place.axis.clone())
            } else {
                (b.clone(), a.clone(), negated(&place.axis))
            };
            (
                Key::Arc(
                    s,
                    e,
                    place.origin.clone(),
                    radius.clone(),
                    scaled(&axis, true),
                ),
                along,
            )
        }
        Curve::BSpline(spline) => {
            let g = &spline.geometry;
            let closed = a == b;
            let along = if closed { true } else { a <= b };
            let w0 = g.weights()[0].clone();
            let mut controls: Vec<Vec3> = g.controls().to_vec();
            let mut weights: Vec<Rational> = g.weights().iter().map(|w| w / &w0).collect();
            let knots = g.knots();
            let (lo, hi) = (&knots[0], &knots[knots.len() - 1]);
            let span = hi - lo;
            let mut unit: Vec<Rational> = knots.iter().map(|k| &(k - lo) / &span).collect();
            if !along {
                controls.reverse();
                weights.reverse();
                let first = weights[0].clone();
                weights = weights.iter().map(|w| w / &first).collect();
                unit = unit.iter().rev().map(|k| &Rational::one() - k).collect();
            }
            if closed {
                let mut reversed = controls.clone();
                reversed.reverse();
                let reverse_weights = {
                    let mut reversed_weights = g.weights().to_vec();
                    reversed_weights.reverse();
                    let first = reversed_weights[0].clone();
                    reversed_weights
                        .iter()
                        .map(|w| w / &first)
                        .collect::<Vec<_>>()
                };
                let reverse_unit = unit
                    .iter()
                    .rev()
                    .map(|k| &Rational::one() - k)
                    .collect::<Vec<_>>();
                if (&reversed, &reverse_weights, &reverse_unit) < (&controls, &weights, &unit) {
                    return (
                        Key::Spline(g.degree(), reversed, reverse_weights, reverse_unit),
                        false,
                    );
                }
            }
            (Key::Spline(g.degree(), controls, weights, unit), along)
        }
        _ => {
            let along = a <= b;
            let (s, e) = if along {
                (a.clone(), b.clone())
            } else {
                (b.clone(), a.clone())
            };
            (Key::Segment(s, e), along)
        }
    }
}

/// The face's side: `Some(true)` when its normal is the surface normal.
fn patch_side(spline: &StepSplineSurface, loops: &[Vec<(Piece, bool)>]) -> Option<bool> {
    let [ring] = loops else { return None };
    if ring.len() != 4 {
        return None;
    }
    let g = &spline.geometry;
    let [nu, nv] = g.control_count();
    let c = g.controls();
    let corners = [&c[0], &c[(nu - 1) * nv], &c[nu * nv - 1], &c[nv - 1]];
    let starts = ring
        .iter()
        .map(|(piece, along)| {
            let s = if *along { &piece.start } else { &piece.end };
            corners.iter().position(|corner| *corner == s)
        })
        .collect::<Option<Vec<_>>>()?;
    // The positive walk visits the corners (u0,v0), (u1,v0), (u1,v1), (u0,v1).
    if (0..4).all(|k| starts[(k + 1) % 4] == (starts[k] + 1) % 4) {
        Some(true)
    } else if (0..4).all(|k| starts[(k + 1) % 4] == (starts[k] + 3) % 4) {
        Some(false)
    } else {
        None
    }
}

/// A plane through a bilinear patch whose net is a parallelogram with equal
/// weights. Its map is affine, so the trimmed region is the planar region
/// its model-space loops bound.
fn parallelogram_plane(spline: &StepSplineSurface) -> Option<Placement> {
    let g = &spline.geometry;
    let [p00, p01, p10, p11] = g.controls() else {
        return None;
    };
    if g.degrees() != [1, 1] || g.weights().iter().any(|w| *w != g.weights()[0]) {
        return None;
    }
    let (u, v) = (sub(p10, p00), sub(p01, p00));
    if !is_zero(&sub(&sub(p11, p10), &v)) {
        return None;
    }
    let normal = cross(&u, &v);
    (!is_zero(&normal)).then(|| Placement {
        origin: p00.clone(),
        axis: normal,
        ref_dir: u,
    })
}

/// The sign of a planar loop's area about `normal`, when exact: line loops,
/// and loops whose arcs all bulge to the side of the chord polygon's area.
fn winding(normal: &Vec3, ring: &[(Piece, bool)]) -> Option<Sign> {
    let points: Vec<&Vec3> = ring
        .iter()
        .map(|(p, along)| if *along { &p.start } else { &p.end })
        .collect();
    let n = points.len();
    let area = (0..n).fold(Rational::zero(), |sum, i| {
        sum + dot(&cross(points[i], points[(i + 1) % n]), normal)
    });
    let mut bulges = Vec::new();
    for (piece, along) in ring {
        match &piece.curve {
            Curve::Line(..) => {}
            Curve::Circle(place, _) => {
                let side = dot(&place.axis, normal).sign();
                let side = match (side, along) {
                    (Sign::Zero, _) => return None,
                    (side, true) => side,
                    (Sign::Positive, false) => Sign::Negative,
                    (_, false) => Sign::Positive,
                };
                if !bulges.contains(&side) {
                    bulges.push(side);
                }
            }
            _ => return None,
        }
    }
    match (area.sign(), bulges.as_slice()) {
        (Sign::Zero, [side]) => Some(*side),
        (Sign::Zero, _) => None,
        (side, []) => Some(side),
        (side, [bulge]) if *bulge == side => Some(side),
        _ => None,
    }
}

/// A face's surface, its side and which loops run against the side's outer
/// direction, all decided before sewing.
struct Sided {
    surface: Surface,
    same_sense: bool,
    reversed: Vec<bool>,
}

fn sided(patch: &Patch) -> Sided {
    let keep = |surface: Surface| Sided {
        surface,
        same_sense: patch.agrees,
        reversed: vec![false; patch.loops.len()],
    };
    if let Some(reversed) = &patch.sides {
        return Sided {
            reversed: reversed.clone(),
            ..keep(patch.surface.clone())
        };
    }
    let plane = match &patch.surface {
        Surface::BSpline(spline) => {
            if let Some(same_sense) = patch_side(spline, &patch.loops) {
                return Sided {
                    same_sense,
                    ..keep(patch.surface.clone())
                };
            }
            match parallelogram_plane(spline) {
                Some(place) => place,
                None => return keep(patch.surface.clone()),
            }
        }
        Surface::Plane(place) => place.clone(),
        other => return keep(other.clone()),
    };
    let signs: Option<Vec<Sign>> = patch
        .loops
        .iter()
        .map(|ring| winding(&plane.axis, ring))
        .collect();
    let surface = Surface::Plane(plane);
    let Some(signs) = signs.filter(|s| !s.contains(&Sign::Zero)) else {
        return keep(surface);
    };
    // The outer loop runs counter-clockwise about the face normal and every
    // other loop clockwise.
    let same_sense = signs[0] == Sign::Positive;
    let reversed = signs
        .iter()
        .enumerate()
        .map(|(i, sign)| (i == 0) != ((*sign == Sign::Positive) == same_sense))
        .collect();
    Sided {
        surface,
        same_sense,
        reversed,
    }
}

struct Use {
    face: usize,
    ring: usize,
    /// Travels along the key's direction as the file writes the loop.
    along: bool,
}

fn find(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}

fn cell(value: &Rational, tolerance: &Rational) -> i64 {
    let scaled = value / tolerance;
    scaled.floor().to_i64().unwrap_or(0)
}

struct PointClusters {
    tolerance: Rational,
    points: Vec<Vec3>,
    grid: BTreeMap<[i64; 3], Vec<usize>>,
    lookup: BTreeMap<Vec3, Vec3>,
}

impl PointClusters {
    fn new(tolerance: &Rational) -> Self {
        Self {
            tolerance: tolerance.clone(),
            points: Vec::new(),
            grid: BTreeMap::new(),
            lookup: BTreeMap::new(),
        }
    }

    fn canonical(&mut self, point: &Vec3) -> Vec3 {
        if let Some(found) = self.lookup.get(point) {
            return found.clone();
        }
        if self.tolerance.sign() != Sign::Positive {
            self.lookup.insert(point.clone(), point.clone());
            return point.clone();
        }
        let at = [
            cell(&point[0], &self.tolerance),
            cell(&point[1], &self.tolerance),
            cell(&point[2], &self.tolerance),
        ];
        let limit = &self.tolerance * &self.tolerance;
        let mut chosen = None;
        'search: for dx in -1..=1 {
            for dy in -1..=1 {
                for dz in -1..=1 {
                    let key = [
                        at[0].saturating_add(dx),
                        at[1].saturating_add(dy),
                        at[2].saturating_add(dz),
                    ];
                    if let Some(list) = self.grid.get(&key) {
                        for &index in list {
                            let d = sub(point, &self.points[index]);
                            if dot(&d, &d) <= limit {
                                chosen = Some(self.points[index].clone());
                                break 'search;
                            }
                        }
                    }
                }
            }
        }
        let canonical = match chosen {
            Some(point) => point,
            None => {
                let index = self.points.len();
                self.points.push(point.clone());
                self.grid.entry(at).or_default().push(index);
                point.clone()
            }
        };
        self.lookup.insert(point.clone(), canonical.clone());
        canonical
    }
}

fn point_movement(a: &Vec3, b: &Vec3) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| sum + (&a[i] - &b[i]).abs())
}

fn axis_movement(old: &Vec3, new: &Vec3, radius: &Rational) -> Rational {
    let same = (0..3).fold(Rational::zero(), |sum, i| sum + (&old[i] - &new[i]).abs());
    let flipped = (0..3).fold(Rational::zero(), |sum, i| sum + (&old[i] + &new[i]).abs());
    &same.min(flipped) * radius
}

fn canonical_radius(
    radii: &mut Vec<Rational>,
    radius: &Rational,
    tolerance: &Rational,
) -> Rational {
    for found in radii.iter() {
        if (radius - found).abs() <= tolerance.clone() {
            return found.clone();
        }
    }
    radii.push(radius.clone());
    radius.clone()
}

fn canonical_direction(
    directions: &mut Vec<Vec3>,
    axis: &Vec3,
    radius: &Rational,
    tolerance: &Rational,
) -> Vec3 {
    let axis2 = dot(axis, axis);
    let radius2 = radius * radius;
    for found in directions.iter() {
        let cr = cross(axis, found);
        let cr2 = dot(&cr, &cr);
        let fits = if tolerance.sign() == Sign::Positive {
            let limit = tolerance * tolerance;
            &cr2 * &radius2 <= &limit * &(&axis2 * &dot(found, found))
        } else {
            cr2.is_zero()
        };
        if fits {
            return if dot(axis, found).sign() == Sign::Negative {
                found.each_ref().map(|value| -value.clone())
            } else {
                found.clone()
            };
        }
    }
    directions.push(axis.clone());
    axis.clone()
}

fn rebased(place: &Placement, origin: Vec3, axis: Vec3) -> Placement {
    let axis2 = dot(&axis, &axis);
    let fit = |candidate: &Vec3| -> Vec3 {
        let along = &dot(candidate, &axis) / &axis2;
        std::array::from_fn(|i| &candidate[i] - &(&along * &axis[i]))
    };
    let mut ref_dir = fit(&place.ref_dir);
    if ref_dir.iter().all(Rational::is_zero) {
        let pick = [Rational::one(), Rational::zero(), Rational::zero()];
        ref_dir = fit(&pick);
        if ref_dir.iter().all(Rational::is_zero) {
            let pick = [Rational::zero(), Rational::one(), Rational::zero()];
            ref_dir = fit(&pick);
        }
    }
    Placement {
        origin,
        axis,
        ref_dir,
    }
}

/// Snaps boundary points, circles and spline controls that agree within the
/// file's stated tolerance to one exact representative.
fn canonicalize(
    patches: &mut [Patch],
    tolerance: &Rational,
    dec: &Decider,
) -> Result<Vec<Rational>, ImportRefusal> {
    let mut all = Vec::new();
    for patch in patches.iter() {
        for ring in &patch.loops {
            for (piece, _) in ring {
                all.push(piece.start.clone());
                all.push(piece.end.clone());
                match &piece.curve {
                    Curve::Circle(place, _) => all.push(place.origin.clone()),
                    Curve::BSpline(spline) => {
                        all.extend(spline.geometry.controls().iter().cloned())
                    }
                    _ => {}
                }
            }
        }
    }
    let mut points = PointClusters::new(tolerance);
    for point in &all {
        points.canonical(point);
    }
    let mut radii = Vec::new();
    let mut directions = Vec::new();
    let mut moved = vec![Rational::zero(); patches.len()];
    for (patch_index, patch) in patches.iter_mut().enumerate() {
        for ring in &mut patch.loops {
            for (piece, _) in ring.iter_mut() {
                let start = points.canonical(&piece.start);
                let end = points.canonical(&piece.end);
                let start_moved = point_movement(&piece.start, &start);
                let end_moved = point_movement(&piece.end, &end);
                let (curve, curve_moved) = match &piece.curve {
                    Curve::Line(..) => (
                        Curve::Line(start.clone(), sub(&end, &start)),
                        Rational::zero(),
                    ),
                    Curve::Circle(place, radius) => {
                        let center = points.canonical(&place.origin);
                        let new_radius = canonical_radius(&mut radii, radius, tolerance);
                        let axis = canonical_direction(
                            &mut directions,
                            &place.axis,
                            &new_radius,
                            tolerance,
                        );
                        let movement = point_movement(&place.origin, &center)
                            .max((radius - &new_radius).abs())
                            .max(axis_movement(&place.axis, &axis, &new_radius));
                        let placement = rebased(place, center, axis);
                        (Curve::Circle(placement, new_radius), movement)
                    }
                    Curve::BSpline(spline) => {
                        let g = &spline.geometry;
                        let controls: Vec<Vec3> = g
                            .controls()
                            .iter()
                            .map(|point| points.canonical(point))
                            .collect();
                        let movement = g
                            .controls()
                            .iter()
                            .zip(&controls)
                            .fold(Rational::zero(), |most, (old, new)| {
                                most.max(point_movement(old, new))
                            });
                        let geometry = RationalSplineCurve::new(
                            g.degree(),
                            g.knots().to_vec(),
                            controls.clone(),
                            g.weights().to_vec(),
                            dec,
                        )
                        .map_err(crate::recognize::source_error)?;
                        (
                            Curve::BSpline(StepSplineCurve {
                                geometry,
                                closed: spline.closed,
                                self_intersect: spline.self_intersect,
                            }),
                            movement,
                        )
                    }
                    other => (other.clone(), Rational::zero()),
                };
                let movement = start_moved.max(end_moved).max(curve_moved);
                if movement > moved[patch_index] {
                    moved[patch_index] = movement;
                }
                piece.start = start;
                piece.end = end;
                piece.curve = curve;
            }
        }
    }
    Ok(moved)
}

fn feature_size_squared(faces: &[Face]) -> String {
    let mut lengths = Vec::new();
    for face in faces {
        match &face.surface {
            Surface::Cylinder(_, r) | Surface::Sphere(_, r) => lengths.push(r * r),
            Surface::Torus(_, major, minor) => lengths.extend([major * major, minor * minor]),
            _ => {}
        }
        for edge in face.loops.iter().flat_map(|bound| &bound.edges) {
            if let Curve::Circle(_, r) = &edge.curve {
                lengths.push(r * r);
            }
            let chord = sub(&edge.end.point, &edge.start.point);
            lengths.push(dot(&chord, &chord));
        }
    }
    lengths
        .into_iter()
        .filter(|length| length.sign() == Sign::Positive)
        .min()
        .unwrap_or_else(Rational::zero)
        .to_string()
}

fn upper_decimal(value: &Rational) -> String {
    value.to_decimal_bounds(12).1
}

/// A cone face whose seam ran to its apex holds that point, and once the seam
/// is taken out nothing else says so. A vertex loop there keeps it.
fn keep_apex(face: &mut Face, seams: &[Vertex], tolerance: &Rational) {
    let Ok(Some(apex)) = crate::build::cone_apex(face) else {
        return;
    };
    let resolution = Rational::from_ratio(1, 10_000_000).expect("nonzero denominator");
    let reach = tolerance.clone().max(resolution);
    let reached = seams.iter().find(|vertex| {
        let off = sub(&vertex.point, &apex);
        dot(&off, &off) <= &reach * &reach
    });
    if let Some(vertex) = reached {
        face.loops.push(FaceLoop {
            outer: false,
            orientation: true,
            edges: Vec::new(),
            vertex: Some(Vertex {
                name: vertex.name.clone(),
                point: apex,
            }),
        });
    }
}

/// Sews faces into solids and surface models, in the order of their first face.
pub(crate) fn sew(
    mut patches: Vec<Patch>,
    dec: &Decider,
    tolerance: &Rational,
) -> Result<SewnGroup, ImportRefusal> {
    let moved = if tolerance.sign() == Sign::Positive {
        canonicalize(&mut patches, tolerance, dec)?
    } else {
        vec![Rational::zero(); patches.len()]
    };
    let sides: Vec<Sided> = patches.iter().map(sided).collect();
    // The first piece written for each key names the edge and fixes its data.
    let mut templates: BTreeMap<Key, (OrientedEdge, bool)> = BTreeMap::new();
    let mut uses: BTreeMap<Key, Vec<Use>> = BTreeMap::new();
    let mut parents: Vec<usize> = (0..patches.len()).collect();
    for (face, patch) in patches.iter().enumerate() {
        for (ring, pieces) in patch.loops.iter().enumerate() {
            for (piece, travel) in pieces {
                let (k, along_key) = key(piece);
                templates.entry(k.clone()).or_insert_with(|| {
                    let vertex = |end: usize, point: &Vec3| Vertex {
                        name: format!("{}:{end}", piece.name),
                        point: point.clone(),
                    };
                    (
                        OrientedEdge {
                            edge: piece.name.clone(),
                            start: vertex(1, &piece.start),
                            end: vertex(2, &piece.end),
                            curve_same_sense: true,
                            curve: piece.curve.clone(),
                            forward: true,
                        },
                        along_key,
                    )
                });
                let list = uses.entry(k).or_default();
                if let Some(first) = list.first() {
                    let (a, b) = (find(&mut parents, first.face), find(&mut parents, face));
                    parents[b] = a;
                }
                list.push(Use {
                    face,
                    ring,
                    along: along_key == *travel,
                });
            }
        }
    }
    // Turn faces so that each shared edge is used once in each direction.
    let mut flipped: Vec<Option<bool>> = vec![None; patches.len()];
    let mut neighbours: Vec<Vec<(usize, bool)>> = vec![Vec::new(); patches.len()];
    let mut boundary = vec![false; patches.len()];
    for list in uses.values() {
        let base = |u: &Use| u.along != sides[u.face].reversed[u.ring];
        match list.as_slice() {
            [single] => boundary[single.face] = true,
            [a, b] => {
                // Flipping b relative to a is needed when both run the same way.
                let differ = base(a) == base(b);
                neighbours[a.face].push((b.face, differ));
                neighbours[b.face].push((a.face, differ));
            }
            [first, ..] => {
                return Err(ImportRefusal::Unsupported {
                    entity: patches[first.face].name.clone(),
                    type_name: format!(
                        "IGES edge shared by {} trimmed surfaces (a non-manifold edge)",
                        list.len()
                    ),
                    refusal: None,
                });
            }
            [] => {}
        }
    }
    for start in 0..patches.len() {
        if flipped[start].is_some() {
            continue;
        }
        flipped[start] = Some(false);
        let mut queue = vec![start];
        while let Some(face) = queue.pop() {
            let here = flipped[face].expect("queued face");
            for &(other, differ) in &neighbours[face] {
                let wanted = here != differ;
                match flipped[other] {
                    None => {
                        flipped[other] = Some(wanted);
                        queue.push(other);
                    }
                    Some(actual) if actual != wanted => {
                        return Err(not_solid(format!(
                            "the trimmed surfaces joined at {} cannot be oriented consistently",
                            patches[face].name
                        )));
                    }
                    Some(_) => {}
                }
            }
        }
    }
    let faces: Vec<Face> = patches
        .iter()
        .zip(&sides)
        .enumerate()
        .map(|(index, (patch, side))| {
            let flip = flipped[index] == Some(true);
            let mut seams: Vec<Vertex> = Vec::new();
            let loops = patch
                .loops
                .iter()
                .enumerate()
                .map(|(ring, pieces)| {
                    let mut edges: Vec<OrientedEdge> = pieces
                        .iter()
                        .map(|(piece, travel)| {
                            let (k, along_key) = key(piece);
                            let (template, template_along) = &templates[&k];
                            OrientedEdge {
                                forward: (along_key == *travel) == *template_along,
                                ..template.clone()
                            }
                        })
                        .collect();
                    let mut cut = vec![false; edges.len()];
                    for i in 0..edges.len() {
                        for j in i + 1..edges.len() {
                            if edges[i].edge == edges[j].edge
                                && edges[i].forward != edges[j].forward
                            {
                                cut[i] = true;
                                cut[j] = true;
                            }
                        }
                    }
                    edges = edges
                        .into_iter()
                        .zip(cut)
                        .filter_map(|(edge, cut)| {
                            if cut {
                                seams.extend([edge.start.clone(), edge.end.clone()]);
                            }
                            (!cut).then_some(edge)
                        })
                        .collect();
                    FaceLoop {
                        outer: ring == 0,
                        orientation: side.reversed[ring] == flip,
                        edges,
                        vertex: None,
                    }
                })
                .collect();
            let mut face = Face {
                name: patch.name.clone(),
                surface: side.surface.clone(),
                same_sense: side.same_sense != flip,
                loops,
            };
            keep_apex(&mut face, &seams, tolerance);
            face
        })
        .collect();
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for face in 0..patches.len() {
        groups
            .entry(find(&mut parents, face))
            .or_default()
            .push(face);
    }
    let mut ordered: Vec<Vec<usize>> = groups.into_values().collect();
    ordered.sort_by_key(|members| members[0]);
    let mut solids = Vec::new();
    let mut surfaces = Vec::new();
    let mut face_tolerances = Vec::new();
    let approved = tolerance
        .to_decimal_exact()
        .unwrap_or_else(|| tolerance.to_decimal_bounds(17).1);
    for members in ordered {
        let name = patches[members[0]].name.clone();
        let closed = !members.iter().any(|f| boundary[*f]);
        let mut group: Vec<Face> = members.iter().map(|f| faces[*f].clone()).collect();
        if closed && inside_out(&name, &group, dec)? {
            for face in &mut group {
                face.same_sense = !face.same_sense;
                for bound in &mut face.loops {
                    bound.orientation = !bound.orientation;
                }
            }
        }
        let feature = feature_size_squared(&group);
        for member in &members {
            if moved[*member].sign() == Sign::Positive {
                face_tolerances.push(FaceTolerance {
                    solid: name.clone(),
                    face: patches[*member].name.clone(),
                    deviation_lower_mm: "0".into(),
                    deviation_upper_mm: upper_decimal(&moved[*member]),
                    approved_tolerance_mm: approved.clone(),
                    feature_size_squared_mm2: feature.clone(),
                });
            }
        }
        if closed {
            solids.push(Solid {
                name,
                faces: group,
                voids: Vec::new(),
                unsure: None,
            });
        } else {
            surfaces.push(SurfaceModel {
                name: name.clone(),
                shells: vec![SurfaceShell {
                    name,
                    closed: false,
                    faces: group,
                }],
            });
        }
    }
    Ok((solids, surfaces, face_tolerances))
}

/// Whether a scratch build of a closed group proves a negative volume. A
/// group that does not build or measure keeps its sides; the real build
/// then gives its refusal. The scratch work runs under the caller's policy
/// and deadline, and is refused when they run out.
fn inside_out(name: &str, faces: &[Face], dec: &Decider) -> Result<bool, ImportRefusal> {
    let solid = Solid {
        name: name.to_string(),
        faces: faces.to_vec(),
        voids: Vec::new(),
        unsure: None,
    };
    let mut scratch = Model::new();
    let mut local = Decider::new(*dec.policy());
    local.set_deadline(dec.deadline());
    let negative = crate::build::build_solid_until(&mut scratch, &solid, dec.deadline())
        .ok()
        .and_then(|body| volume(&scratch, body, &Accuracy::default(), &mut local).ok())
        .is_some_and(|answer| answer.value.hi.sign() == Sign::Negative);
    if dec.check_deadline().is_err() || catallax_numbers::current_operation_work().exhausted {
        return Err(ImportRefusal::ResourceLimit);
    }
    Ok(negative)
}
