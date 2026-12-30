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
use catallax_topology::Model;

use crate::exact::{cross, dot, is_zero, sub};
use crate::{
    Curve, Face, FaceLoop, ImportRefusal, OrientedEdge, Placement, Solid, StepSplineSurface,
    Surface, SurfaceModel, SurfaceShell, Vec3, Vertex,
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
    let Some(first) = pieces.first() else {
        return Err(ImportRefusal::Malformed {
            detail: format!("{face} has an empty boundary"),
        });
    };
    if pieces.len() == 1 {
        if first.start != first.end {
            return Err(gap(face, &first.end, &first.start));
        }
        return Ok(pieces.into_iter().map(|p| (p, true)).collect());
    }
    let next = &pieces[1];
    let forward = if first.end == next.start || first.end == next.end {
        true
    } else if first.start == next.start || first.start == next.end {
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
        } else if piece.start == at {
            true
        } else if piece.end == at {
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
    if at != origin {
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
            let along = a <= b;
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

/// Sews faces into solids and surface models, in the order of their first face.
pub(crate) fn sew(
    patches: Vec<Patch>,
    dec: &Decider,
) -> Result<(Vec<Solid>, Vec<SurfaceModel>), ImportRefusal> {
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
            let loops = patch
                .loops
                .iter()
                .enumerate()
                .map(|(ring, pieces)| FaceLoop {
                    outer: ring == 0,
                    orientation: side.reversed[ring] == flip,
                    edges: pieces
                        .iter()
                        .map(|(piece, travel)| {
                            let (k, along_key) = key(piece);
                            let (template, template_along) = &templates[&k];
                            OrientedEdge {
                                forward: (along_key == *travel) == *template_along,
                                ..template.clone()
                            }
                        })
                        .collect(),
                    vertex: None,
                })
                .collect();
            Face {
                name: patch.name.clone(),
                surface: side.surface.clone(),
                same_sense: side.same_sense != flip,
                loops,
            }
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
    for members in ordered {
        let name = patches[members[0]].name.clone();
        let closed = !members.iter().any(|f| boundary[*f]);
        let mut group: Vec<Face> = members.iter().map(|f| faces[*f].clone()).collect();
        if closed {
            if inside_out(&name, &group, dec)? {
                for face in &mut group {
                    face.same_sense = !face.same_sense;
                    for bound in &mut face.loops {
                        bound.orientation = !bound.orientation;
                    }
                }
            }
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
    Ok((solids, surfaces))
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
