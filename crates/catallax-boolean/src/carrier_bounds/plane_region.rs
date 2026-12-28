//! Point location in a planar face from control-net hulls of its boundary.
//!
//! Each boundary edge is cut into arcs whose control hulls lie in an open
//! half-plane through the query point. A ray from the point within the plane
//! meets such an arc only when its direction points into the arc's
//! half-plane, and then the arc crosses the ray an odd number of times
//! exactly when its two ends lie on opposite sides of the ray's line. The
//! face holds the point exactly when the crossings over all arcs are odd. An
//! edge's ends are placed on its curve by the same hulls: only the arcs a
//! vertex is not proved off can hold its parameter.
//!
//! Everything runs in hardware intervals rounded outward: it charges no work,
//! makes no decision and writes nothing. A point on or too near the boundary,
//! or an edge on a curve that is no chain of rational arcs, is left to the exact
//! tests.

use super::{Box3, cross, dot, point, vector};
use crate::region::Location;
use catallax_numbers::{Interval, Rational, Real};
use catallax_shapes::{BSplineCurve, Curve, Plane, Point3, PointId, Surface, Vector3};
use catallax_topology::{FaceId, Loop, LoopId, Model, Sense};

/// Halvings of one Bezier span before the location is given up. An arc that
/// short is no wider than the last places of its own coordinates.
const DEPTH: u32 = 48;
/// Arcs one location may hold before it is given up.
const ARCS: usize = 4096;

/// Homogeneous controls `(x w, y w, z w, w)` of one rational Bezier arc with
/// strictly positive weights, and how many times it was halved.
#[derive(Clone)]
struct Arc {
    controls: Vec<[Interval; 4]>,
    depth: u32,
}

/// An arc with a direction `m` such that every control `c` has
/// `(c - p) . m > 0` for the query point `p`.
#[derive(Clone)]
struct Facing {
    arc: Arc,
    toward: Box3,
}

/// A run of boundary between two known points, inside an open half-plane
/// through the query point.
struct Piece {
    toward: Box3,
    ends: [[Interval; 4]; 2],
    /// One where the boundary walks the piece from its first end to its
    /// second, and minus one where it walks it back.
    walk: i64,
}

fn one() -> Interval {
    Interval::point(1.0).expect("finite")
}

impl Arc {
    fn new(controls: Vec<[Interval; 4]>) -> Option<Self> {
        (controls.len() >= 2
            && controls
                .iter()
                .all(|control| control[3].lo() > 0.0 && control.iter().all(Interval::is_finite)))
        .then_some(Self { controls, depth: 0 })
    }

    /// The two halves by de Casteljau's averages. The shared middle control
    /// is one value, so both halves give it the same side.
    fn halves(&self) -> [Self; 2] {
        let half = Interval::point(0.5).expect("finite");
        let mut row = self.controls.clone();
        let count = row.len();
        let mut low = Vec::with_capacity(count);
        let mut high = Vec::with_capacity(count);
        for level in 0..count {
            low.push(row[0]);
            high.push(row[count - 1 - level]);
            for i in 0..count - 1 - level {
                row[i] = std::array::from_fn(|k| (row[i][k] + row[i + 1][k]) * half);
            }
        }
        high.reverse();
        [low, high].map(|controls| Self {
            controls,
            depth: self.depth + 1,
        })
    }

    fn start(&self) -> [Interval; 4] {
        self.controls[0]
    }

    fn end(&self) -> [Interval; 4] {
        *self.controls.last().expect("an arc has two controls")
    }

    /// The middle of the controls' points, for choosing a direction only.
    fn middle(&self) -> Option<[f64; 3]> {
        let mut sum = [0.0; 3];
        for control in &self.controls {
            let weight = control[3].mid();
            for (k, total) in sum.iter_mut().enumerate() {
                *total += control[k].mid() / weight;
            }
        }
        let count = self.controls.len() as f64;
        let middle = sum.map(|total| total / count);
        middle.iter().all(|x| x.is_finite()).then_some(middle)
    }
}

/// Whether every control of every arc lies strictly on the positive side of
/// the plane through `from` with normal `toward`.
fn ahead(arcs: &[&Arc], from: &Box3, toward: &Box3) -> bool {
    arcs.iter().all(|arc| {
        arc.controls.iter().all(|control| {
            ((control[0] - from[0] * control[3]) * toward[0]
                + (control[1] - from[1] * control[3]) * toward[1]
                + (control[2] - from[2] * control[3]) * toward[2])
                .lo()
                > 0.0
        })
    })
}

/// A direction that puts the arcs in one open half-plane through `from`:
/// from `from` toward the middle of their controls.
fn facing(arcs: &[&Arc], from: &Box3) -> Option<Box3> {
    let mut sum = [0.0; 3];
    for arc in arcs {
        let middle = arc.middle()?;
        for k in 0..3 {
            sum[k] += middle[k];
        }
    }
    let count = arcs.len() as f64;
    let toward: [f64; 3] = std::array::from_fn(|k| sum[k] / count - from[k].mid());
    if !toward.iter().all(|x| x.is_finite()) || toward.iter().all(|x| *x == 0.0) {
        return None;
    }
    let [x, y, z] = toward.map(Interval::point);
    let toward = [x?, y?, z?];
    ahead(arcs, from, &toward).then_some(toward)
}

/// Whether the arc is proved clear of every point of `target`.
fn clear_of(arc: &Arc, target: &Box3) -> bool {
    facing(&[arc], target).is_some()
}

/// The arc as a whole, or its halves until each faces `from`, in order.
fn cut(arc: Arc, from: &Box3, out: &mut Vec<Facing>) -> Option<()> {
    let mut pending = vec![arc];
    while let Some(arc) = pending.pop() {
        if let Some(toward) = facing(&[&arc], from) {
            out.push(Facing { arc, toward });
            if out.len() > ARCS {
                return None;
            }
            continue;
        }
        if arc.depth >= DEPTH {
            return None;
        }
        let [low, high] = arc.halves();
        pending.push(high);
        pending.push(low);
    }
    Some(())
}

fn interval(value: &Rational) -> Interval {
    Interval::from_rational(value)
}

/// The homogeneous Bezier controls of each nonzero span of a B-spline curve,
/// in parameter order, by blossoms evaluated in intervals.
fn spans(curve: &BSplineCurve) -> Option<Vec<Arc>> {
    let degree = curve.degree();
    let knots = curve.knots();
    let controls: Vec<[Interval; 4]> = curve
        .controls()
        .zip(curve.weights())
        .map(|(control, weight)| {
            let weight = weight.approx();
            let [x, y, z] = point(control);
            [x * weight, y * weight, z * weight, weight]
        })
        .collect();
    let mut arcs = Vec::new();
    for (span, [low, high]) in curve.spans() {
        let mut bezier = Vec::with_capacity(degree + 1);
        for i in 0..=degree {
            // The blossom at (low^(degree - i), high^i) by de Boor's scheme.
            let mut row: Vec<[Interval; 4]> = controls[span - degree..=span].to_vec();
            for r in 1..=degree {
                let argument = if r <= degree - i { low } else { high };
                for j in (r..=degree).rev() {
                    let left = &knots[span + j - degree];
                    let right = &knots[span + j + 1 - r];
                    let alpha = interval(&(&(argument - left) / &(right - left)));
                    let beta = one() - alpha;
                    row[j] = std::array::from_fn(|k| row[j - 1][k] * beta + row[j][k] * alpha);
                }
            }
            bezier.push(row[degree]);
        }
        arcs.push(Arc::new(bezier)?);
    }
    (!arcs.is_empty()).then_some(arcs)
}

fn homogeneous(at: &Point3) -> [Interval; 4] {
    let [x, y, z] = point(at);
    [x, y, z, one()]
}

/// The first and last of the arcs that a point is not proved off, and
/// whether every arc between them is one of those; `None` when the point is
/// proved off them all.
fn run(arcs: &[Arc], target: &Box3) -> Option<((usize, usize), bool)> {
    let held: Vec<usize> = (0..arcs.len())
        .filter(|&i| !clear_of(&arcs[i], target))
        .collect();
    let (&first, &last) = (held.first()?, held.last()?);
    Some(((first, last), last - first + 1 == held.len()))
}

/// Halves every arc in `range`; `None` past the limits.
fn split(arcs: &mut Vec<Arc>, (first, last): (usize, usize)) -> Option<()> {
    let halves: Vec<Arc> = arcs[first..=last].iter().flat_map(Arc::halves).collect();
    if halves.iter().any(|arc| arc.depth > DEPTH) {
        return None;
    }
    arcs.splice(first..=last, halves);
    (arcs.len() <= ARCS).then_some(())
}

/// The two runs of arcs that hold an edge's two ends, and whether every arc
/// that is not between them has been left out.
type Runs = ((usize, usize), (usize, usize), bool);

/// Leaves out the arcs of a curve that lie past an edge's ends, where each end
/// is in one run of arcs and the two runs are apart. `None` when every arc is
/// proved off an end: it is not on this curve.
fn keep(arcs: &mut Vec<Arc>, closed: &mut bool, [start, end]: [&Box3; 2]) -> Option<Runs> {
    // A closed curve can start at any arc: one clear of both ends, so that
    // no run of arcs goes over the seam.
    if *closed
        && let Some(first) = arcs
            .iter()
            .position(|arc| clear_of(arc, start) && clear_of(arc, end))
    {
        arcs.rotate_left(first);
    }
    let (first, whole_first) = run(arcs, start)?;
    let (last, whole_last) = run(arcs, end)?;
    if !(whole_first && whole_last && (first.1 < last.0 || (*closed && last.1 < first.0))) {
        return Some((first, last, false));
    }
    let count = arcs.len();
    arcs.rotate_left(first.0);
    let last = (
        (last.0 + count - first.0) % count,
        (last.1 + count - first.0) % count,
    );
    arcs.truncate(last.1 + 1);
    *closed = false;
    Some(((0, first.1 - first.0), last, true))
}

/// Halves both runs, the later first so the earlier keeps its place; runs that
/// overlap are halved once as one.
fn halve(arcs: &mut Vec<Arc>, first: (usize, usize), last: (usize, usize)) -> Option<()> {
    let (low, high) = if first.0 <= last.0 {
        (first, last)
    } else {
        (last, first)
    };
    if high.0 <= low.1 {
        split(arcs, (low.0, low.1.max(high.1)))
    } else {
        split(arcs, high)?;
        split(arcs, low)
    }
}

/// A whole circle or ellipse as four rational quadratic arcs, a quarter turn
/// each, in its own direction from its seam (Piegl and Tiller, "The NURBS
/// Book", section 7.3: the middle weight is the cosine of half the turn).
fn quarters(
    center: &Point3,
    normal: &Vector3,
    major: (&Vector3, &Real),
    minor: &Real,
) -> Option<Vec<Arc>> {
    let (center, normal, along) = (point(center), vector(normal), vector(major.0));
    let across = cross(normal, along);
    let axis = |way: Box3, length_sq: &Real| -> Option<Box3> {
        let square = dot(way, way);
        (square.lo() > 0.0).then_some(())?;
        let length = length_sq.approx().sqrt()?;
        let norm = square.sqrt()?;
        // The reciprocal of a positive interval, rounded outward.
        let unit = Interval::new((1.0 / norm.hi()).next_down(), (1.0 / norm.lo()).next_up())?;
        Some(way.map(|value| value * unit * length))
    };
    let (u, v) = (axis(along, major.1)?, axis(across, minor)?);
    let half = Interval::point(0.5).expect("finite").sqrt()?;
    let ways = [u, v, u.map(|x| -x), v.map(|x| -x)];
    let ends = ways.map(|way| -> [Interval; 4] {
        [
            center[0] + way[0],
            center[1] + way[1],
            center[2] + way[2],
            one(),
        ]
    });
    (0..4)
        .map(|turn| {
            let next = (turn + 1) % 4;
            let corner: Box3 = std::array::from_fn(|k| center[k] + ways[turn][k] + ways[next][k]);
            Arc::new(vec![
                ends[turn],
                [corner[0] * half, corner[1] * half, corner[2] * half, half],
                ends[next],
            ])
        })
        .collect()
}

/// The rational arcs of a finite curve in its own direction, and whether it
/// closes on itself. `None` for a curve that is no chain of them.
fn chain(curve: &Curve) -> Option<(Vec<Arc>, bool)> {
    Some(match curve {
        Curve::BSpline(curve) => (spans(curve)?, curve.is_closed() == Some(true)),
        Curve::Circle(c) => (
            quarters(
                &c.center,
                &c.normal,
                (&c.ref_dir, &c.radius_sq),
                &c.radius_sq,
            )?,
            true,
        ),
        Curve::Ellipse(e) => (
            quarters(
                &e.center,
                &e.normal,
                (&e.major_dir, &e.major_sq),
                &e.minor_sq,
            )?,
            true,
        ),
        _ => return None,
    })
}

/// The pieces of one curved edge from `from` to `to` along the curve's
/// own direction, cut to face the query point. The rest of the curve is left
/// out first, so the query may lie on it.
fn curved_pieces(
    model: &Model,
    (mut arcs, mut closed): (Vec<Arc>, bool),
    ends: (Option<PointId>, Option<PointId>),
    query: &Box3,
    walk: i64,
    pieces: &mut Vec<Piece>,
) -> Option<()> {
    let mut whole = |arcs: &[Arc]| -> Option<()> {
        let mut cuts = Vec::new();
        for arc in arcs {
            cut(arc.clone(), query, &mut cuts)?;
        }
        pieces.extend(cuts.iter().map(|facing| Piece {
            toward: facing.toward,
            ends: [facing.arc.start(), facing.arc.end()],
            walk,
        }));
        Some(())
    };
    let (from, to) = match ends {
        // A ring walks its whole closed curve.
        (None, None) => return whole(&arcs),
        (Some(from), Some(to)) => (from, to),
        _ => return None,
    };
    if from == to {
        return if closed { whole(&arcs) } else { None };
    }
    let start = homogeneous(&model.geom().position(from));
    let end = homogeneous(&model.geom().position(to));
    let boxed = |at: &[Interval; 4]| -> Box3 { [at[0], at[1], at[2]] };
    // Halve the arcs near each end until each end lies in one run of arcs
    // that faces the query point as a whole, and the two runs are apart.
    loop {
        let (first, last, kept) = keep(&mut arcs, &mut closed, [&boxed(&start), &boxed(&end)])?;
        if kept {
            let facing = |range: (usize, usize)| {
                facing(&arcs[range.0..=range.1].iter().collect::<Vec<_>>(), query)
            };
            if let (Some(head), Some(tail)) = (facing(first), facing(last)) {
                whole(&arcs[first.1 + 1..last.0])?;
                pieces.push(Piece {
                    toward: head,
                    ends: [start, arcs[first.1].end()],
                    walk,
                });
                pieces.push(Piece {
                    toward: tail,
                    ends: [arcs[last.0].start(), end],
                    walk,
                });
                return Some(());
            }
        }
        halve(&mut arcs, first, last)?;
    }
}

/// An edge as one piece, where the controls of its whole curve and its own ends
/// lie in one open half-plane through the query point. That is so of every edge
/// but the few near the point.
fn whole_edge(
    model: &Model,
    curve: &BSplineCurve,
    ends: (Option<PointId>, Option<PointId>),
    query: &Box3,
    walk: i64,
    off: impl Fn(&Box3) -> bool,
) -> Option<Piece> {
    let (Some(from), Some(to)) = ends else {
        return None;
    };
    if from == to {
        return None;
    }
    let mut net = Vec::with_capacity(curve.control_count() + 2);
    for (control, weight) in curve.controls().zip(curve.weights()) {
        let at = point(control);
        if off(&at) {
            return None;
        }
        let weight = weight.approx();
        net.push([at[0] * weight, at[1] * weight, at[2] * weight, weight]);
    }
    let ends = [from, to].map(|end| homogeneous(&model.geom().position(end)));
    net.extend(ends);
    let toward = facing(&[&Arc::new(net)?], query)?;
    Some(Piece { toward, ends, walk })
}

/// Whether a homogeneous point lies to the left of the line through `from`
/// along `along` in the plane with normal `normal`; `None` when the
/// intervals cannot tell.
fn left(at: &[Interval; 4], from: &Box3, along: &Box3, normal: &Box3) -> Option<bool> {
    let offset = [
        at[0] - from[0] * at[3],
        at[1] - from[1] * at[3],
        at[2] - from[2] * at[3],
    ];
    let side = dot(cross(*along, offset), *normal);
    if side.lo() > 0.0 {
        Some(true)
    } else if side.hi() < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// How often the pieces cross the ray from `from` along `along` from right to
/// left, less how often from left to right, or `None` when a piece or an end is
/// too near the ray's line.
fn crossings(pieces: &[Piece], from: &Box3, along: &Box3, normal: &Box3) -> Option<i64> {
    let mut sum = 0;
    for piece in pieces {
        let reach = dot(*along, piece.toward);
        if reach.hi() < 0.0 {
            // The piece's half-plane holds none of the ray.
            continue;
        }
        if reach.lo() <= 0.0 {
            return None;
        }
        let [a, b] = piece
            .ends
            .each_ref()
            .map(|end| left(end, from, along, normal));
        sum += match (a?, b?) {
            (false, true) => piece.walk,
            (true, false) => -piece.walk,
            _ => 0,
        };
    }
    Some(sum)
}

/// A point in a plane, in hardware intervals.
struct View {
    query: Box3,
    origin: Box3,
    normal: Box3,
}

impl View {
    /// `None` for a point proved off the plane.
    fn new(plane: &Plane, at: &Point3) -> Option<Self> {
        let view = Self {
            query: point(at),
            origin: point(&plane.origin),
            normal: vector(&plane.normal),
        };
        (!view.off(&view.query)).then_some(view)
    }

    /// Whether a point is proved off the plane.
    fn off(&self, at: &Box3) -> bool {
        !dot(std::array::from_fn(|k| at[k] - self.origin[k]), self.normal).contains_zero()
    }

    /// The pieces of one loop. The argument holds in the face's plane. A curve
    /// in the plane has every control there, so a control or point proved off it
    /// marks a face whose boundary leaves its plane; the exact tests decide that.
    fn walk(&self, model: &Model, lp: LoopId, pieces: &mut Vec<Piece>) -> Option<()> {
        let Loop::Coedges(coedges) = model.loop_(lp) else {
            return None;
        };
        // A closed curve does not wind round a point outside its box.
        if let Some(bounds) = crate::graph::loop_box(model, lp) {
            if self.off(&bounds) {
                return None;
            }
            if crate::graph::boxes_apart(&bounds, &self.query) {
                return Some(());
            }
        }
        for &coedge in coedges {
            let coedge = model.coedge(coedge);
            let edge = coedge.edge;
            let walk = match crate::geometry::product(coedge.sense, model.edge(edge).sense) {
                Sense::Same => 1,
                Sense::Reversed => -1,
            };
            let ends = crate::geometry::natural_ends(model, edge);
            match model.geom().curve(model.edge(edge).curve) {
                Curve::Line(_) => {
                    let (Some(from), Some(to)) = ends else {
                        return None;
                    };
                    if [from, to]
                        .iter()
                        .any(|&end| self.off(&point(&model.geom().position(end))))
                    {
                        return None;
                    }
                    let [from, to] = [from, to].map(|end| homogeneous(&model.geom().position(end)));
                    let arc = Arc::new(vec![from, to])?;
                    let mut arcs = Vec::new();
                    cut(arc, &self.query, &mut arcs)?;
                    pieces.extend(arcs.into_iter().map(|facing| Piece {
                        toward: facing.toward,
                        ends: [facing.arc.start(), facing.arc.end()],
                        walk,
                    }));
                }
                curve => {
                    if let Curve::BSpline(curve) = curve
                        && let Some(piece) =
                            whole_edge(model, curve, ends, &self.query, walk, |at| self.off(at))
                    {
                        pieces.push(piece);
                        continue;
                    }
                    let (arcs, closed) = chain(curve)?;
                    let leaves = |at: &[Interval; 4]| {
                        let offset = std::array::from_fn(|k| at[k] - self.origin[k] * at[3]);
                        !dot(offset, self.normal).contains_zero()
                    };
                    if arcs.iter().flat_map(|arc| &arc.controls).any(leaves) {
                        return None;
                    }
                    curved_pieces(model, (arcs, closed), ends, &self.query, walk, pieces)?;
                }
            }
        }
        Some(())
    }

    /// How often the pieces wind round the point, counterclockwise about the
    /// plane's normal.
    fn winding(&self, pieces: &[Piece]) -> Option<i64> {
        // Most loops of a large face are nowhere near the point.
        if pieces.is_empty() {
            return Some(0);
        }
        // In-plane directions: the normal crossed with each axis, then sums.
        let axes: Vec<Box3> = (0..3)
            .map(|axis| {
                cross(
                    self.normal,
                    std::array::from_fn(|i| {
                        Interval::point(if i == axis { 1.0 } else { 0.0 }).expect("finite")
                    }),
                )
            })
            .filter(|along| along.iter().any(|x| !x.contains_zero()))
            .collect();
        let mut directions = axes.clone();
        for i in 0..axes.len() {
            for j in i + 1..axes.len() {
                directions.push(std::array::from_fn(|k| axes[i][k] + axes[j][k]));
                directions.push(std::array::from_fn(|k| axes[i][k] - axes[j][k]));
                // Two skew ways, for a point on an outline's line of symmetry.
                for skew in [0.3125, -0.6875] {
                    let skew = Interval::point(skew).expect("finite");
                    directions.push(std::array::from_fn(|k| axes[i][k] + axes[j][k] * skew));
                }
            }
        }
        directions
            .iter()
            .find_map(|along| crossings(pieces, &self.query, along, &self.normal))
    }
}

/// A face with no more edges than this, all of them lines and conics, keeps the
/// exact walk. It is short there, and later steps read its signs again.
const SHORT_WALK: usize = 32;

/// The location of `at` in a planar face, from control hulls alone. A circle and
/// an ellipse are chains of rational arcs like any other. `None` leaves the
/// point to the exact tests.
pub(crate) fn planar_location(model: &Model, face: FaceId, at: &Point3) -> Option<Location> {
    let f = model.face(face);
    let Surface::Plane(plane) = model.geom().surface(f.surface) else {
        return None;
    };
    let mut edges = f.loops.iter().flat_map(|&lp| match model.loop_(lp) {
        Loop::Coedges(coedges) => coedges.as_slice(),
        Loop::Vertex(_) => &[],
    });
    if !edges.clone().any(|&coedge| {
        let edge = model.edge(model.coedge(coedge).edge);
        matches!(model.geom().curve(edge.curve), Curve::BSpline(_))
    }) && edges.nth(SHORT_WALK).is_none()
    {
        return None;
    }
    let view = View::new(plane, at)?;
    let mut pieces = Vec::new();
    for &lp in &f.loops {
        view.walk(model, lp, &mut pieces)?;
    }
    Some(if view.winding(&pieces)? % 2 != 0 {
        Location::Inside
    } else {
        Location::Outside
    })
}

/// How often each group of loops in a plane winds round `at`, counterclockwise
/// about the plane's normal, from control hulls alone. `None` leaves a group to
/// the exact tests.
pub(crate) fn planar_windings(
    model: &Model,
    plane: &Plane,
    groups: &[Vec<LoopId>],
    at: &Point3,
) -> Vec<Option<i64>> {
    let Some(view) = View::new(plane, at) else {
        return vec![None; groups.len()];
    };
    groups
        .iter()
        .map(|loops| {
            let mut pieces = Vec::new();
            for &lp in loops {
                view.walk(model, lp, &mut pieces)?;
            }
            view.winding(&pieces)
        })
        .collect()
}

/// Whether a planar curve of rational arcs, or the stretch of it between `ends`
/// in its own direction, is proved to meet the straight path from
/// `p` to `q` nowhere, or, when `own` holds, only at `p`, which the path
/// starts on and the curve crosses there.
///
/// The curve is cut into arcs. An arc is clear of the path when its controls
/// lie strictly to one side of the path's line, or strictly before `p` or
/// after `q` along it. An arc whose controls' sides of the line rise or fall
/// strictly from each to the next meets the line at most once, because the
/// side of its points is a Bernstein polynomial with those coefficients. On
/// its own curve the path's start lies in the one run of arcs that are not
/// clear; when that run is monotone one way, the start is all it shares with
/// the line.
pub(crate) fn clears_path(
    curve: &Curve,
    p: &Point3,
    q: &Point3,
    normal: &Vector3,
    ends: Option<[&Point3; 2]>,
    own: bool,
) -> bool {
    let Some((mut arcs, mut closed)) = chain(curve) else {
        return false;
    };
    // The path may well cross the rest of the curve. Whatever is not left out
    // here only has to be cleared as well.
    if let Some(ends) = ends {
        let ends = ends.map(point);
        while let Some((first, last, false)) = keep(&mut arcs, &mut closed, ends.each_ref()) {
            if halve(&mut arcs, first, last).is_none() {
                break;
            }
        }
    }
    let from = point(p);
    let to = point(q);
    let normal = vector(normal);
    let along: Box3 = std::array::from_fn(|k| to[k] - from[k]);
    let offset = |control: &[Interval; 4], at: &Box3| -> Box3 {
        std::array::from_fn(|k| control[k] - at[k] * control[3])
    };
    let sides = |arc: &Arc| -> Vec<Interval> {
        arc.controls
            .iter()
            .map(|control| dot(cross(offset(control, &from), along), normal))
            .collect()
    };
    let clear = |arc: &Arc| -> bool {
        let sides = sides(arc);
        sides.iter().all(|side| side.lo() > 0.0)
            || sides.iter().all(|side| side.hi() < 0.0)
            || arc
                .controls
                .iter()
                .all(|control| dot(offset(control, &from), along).hi() < 0.0)
            || arc
                .controls
                .iter()
                .all(|control| dot(offset(control, &to), along).lo() > 0.0)
    };
    let monotone = |arc: &Arc| -> Option<bool> {
        let sides = sides(arc);
        let steps: Vec<Interval> = sides.windows(2).map(|pair| pair[1] - pair[0]).collect();
        if steps.iter().all(|step| step.lo() > 0.0) {
            Some(true)
        } else if steps.iter().all(|step| step.hi() < 0.0) {
            Some(false)
        } else {
            None
        }
    };
    // Arcs in parameter order: each is clear, or holds the start one way.
    let mut held: Vec<(usize, bool)> = Vec::new();
    let mut seen = 0usize;
    let mut pending: Vec<Arc> = arcs.into_iter().rev().collect();
    while let Some(arc) = pending.pop() {
        if clear(&arc) {
            seen += 1;
            continue;
        }
        if own
            && !clear_of(&arc, &from)
            && let Some(rising) = monotone(&arc)
        {
            held.push((seen, rising));
            seen += 1;
            continue;
        }
        if arc.depth >= DEPTH || seen + pending.len() > ARCS {
            return false;
        }
        let [low, high] = arc.halves();
        pending.push(high);
        pending.push(low);
    }
    if !own {
        return held.is_empty();
    }
    // The path starts on another edge of this curve, and this one is clear.
    let Some(&(first, rising)) = held.first() else {
        return true;
    };
    held.iter()
        .enumerate()
        .all(|(i, &(index, way))| index == first + i && way == rising)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::Decider;
    use catallax_shapes::{Line, Plane, PointDef};
    use catallax_topology::{Coedge, Edge, Face, Sense, Vertex};

    fn point(x: &str, y: &str) -> Point3 {
        Point3::new(
            Rational::parse(x).unwrap().into(),
            Rational::parse(y).unwrap().into(),
            Real::zero(),
        )
    }

    /// The quarter circle of radius 4 about the origin from (4, 0) to (0, 4),
    /// as the rational quadratic with weights 1, 1, 2.
    fn quarter(dec: &mut Decider) -> BSplineCurve {
        BSplineCurve::new(
            2,
            [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
            vec![point("4", "0"), point("4", "4"), point("0", "4")],
            vec![Real::one(), Real::one(), Real::from_i64(2)],
            dec,
        )
        .unwrap()
    }

    /// The circle that arc is on, from its start.
    fn round() -> Curve {
        Curve::Circle(catallax_shapes::Circle {
            center: point("0", "0"),
            normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
            radius_sq: Real::from_i64(16),
            ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
        })
    }

    /// The quarter disc bounded by that arc and the two axes. With `circular`
    /// the arc is the circle's, and the axis after it is the spline.
    fn quarter_disc(circular: bool, model: &mut Model, dec: &mut Decider) -> FaceId {
        let surface = model.geom_mut().add_surface(Surface::Plane(
            Plane::new(
                point("0", "0"),
                Vector3::new(Real::zero(), Real::zero(), Real::one()),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                dec,
            )
            .unwrap(),
        ));
        let corners = [point("4", "0"), point("0", "4"), point("0", "0")];
        let vertices: Vec<_> = corners
            .iter()
            .map(|at| {
                let point = model.geom_mut().add_point(PointDef::Explicit(at.clone()));
                model.add_vertex(Vertex {
                    point,
                    tolerance: None,
                })
            })
            .collect();
        let after = Line {
            origin: corners[1].clone(),
            dir: corners[2].minus(&corners[1]),
        };
        let [arc, after] = if circular {
            let after = BSplineCurve::new(
                1,
                [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                corners[1..].to_vec(),
                vec![Real::one(); 2],
                dec,
            );
            [round(), Curve::BSpline(after.unwrap())]
        } else {
            [Curve::BSpline(quarter(dec)), Curve::Line(after)]
        };
        let curves = [
            arc,
            after,
            Curve::Line(Line {
                origin: corners[2].clone(),
                dir: corners[0].minus(&corners[2]),
            }),
        ];
        let mut coedges = Vec::new();
        for (index, curve) in curves.into_iter().enumerate() {
            let curve = model.geom_mut().add_curve(curve);
            let edge = model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: Some(vertices[index]),
                end: Some(vertices[(index + 1) % 3]),
                tolerance: None,
            });
            coedges.push(model.add_coedge(Coedge {
                edge,
                sense: Sense::Same,
            }));
        }
        let loop_ = model.add_loop(Loop::Coedges(coedges));
        model.add_face(Face {
            surface,
            sense: Sense::Same,
            loops: vec![loop_],
            tolerance: None,
        })
    }

    #[test]
    fn hulls_place_points_as_the_exact_test_does_and_leave_the_boundary() {
        for circular in [false, true] {
            let mut model = Model::new();
            let mut dec = Decider::default();
            let face = quarter_disc(circular, &mut model, &mut dec);
            for (x, y) in [
                ("1", "1"),
                ("2", "2"),
                ("3", "3"),
                ("5", "1"),
                ("-1", "2"),
                ("27/10", "29/10"),
                ("28/10", "29/10"),
            ] {
                let at = point(x, y);
                let found = planar_location(&model, face, &at)
                    .unwrap_or_else(|| panic!("({x}, {y}) was not placed"));
                let id = model.geom_mut().add_point(PointDef::Explicit(at));
                let exact = crate::fast_region::locate(&model, face, id, &mut dec);
                if let Ok(Some(exact)) = exact {
                    assert_eq!(found, exact, "({x}, {y})");
                }
                let inside = {
                    let [x, y] = [x, y].map(|v| Rational::parse(v).unwrap().to_f64_nearest());
                    x > 0.0 && y > 0.0 && x * x + y * y < 16.0
                };
                let expected = if inside {
                    Location::Inside
                } else {
                    Location::Outside
                };
                assert_eq!(found, expected, "({x}, {y})");
            }
            // A vertex, a point of the arc and a point of a line are left to the
            // exact tests.
            for (x, y) in [("4", "0"), ("12/5", "16/5"), ("0", "2")] {
                assert_eq!(
                    planar_location(&model, face, &point(x, y)),
                    None,
                    "({x}, {y})"
                );
            }
        }
    }

    #[test]
    fn a_loop_winds_once_round_a_point_inside_it_and_the_way_it_runs() {
        for circular in [false, true] {
            let mut model = Model::new();
            let mut dec = Decider::default();
            let face = quarter_disc(circular, &mut model, &mut dec);
            let Surface::Plane(plane) = model.geom().surface(model.face(face).surface).clone()
            else {
                unreachable!("a planar face");
            };
            let there = model.face(face).loops[0];
            let Loop::Coedges(coedges) = model.loop_(there).clone() else {
                unreachable!("a loop of edges");
            };
            let back = coedges
                .iter()
                .rev()
                .map(|&coedge| {
                    let edge = model.coedge(coedge).edge;
                    model.add_coedge(Coedge {
                        edge,
                        sense: Sense::Reversed,
                    })
                })
                .collect();
            let back = model.add_loop(Loop::Coedges(back));
            for (x, y, inside) in [
                ("1", "1", 1),
                ("27/10", "29/10", 1),
                ("28/10", "29/10", 0),
                ("9", "1", 0),
            ] {
                let at = point(x, y);
                let groups = [vec![there], vec![back], vec![there, back]];
                assert_eq!(
                    planar_windings(&model, &plane, &groups, &at),
                    [Some(inside), Some(-inside), Some(0)],
                    "({x}, {y})"
                );
                // The exact walk settles what this leaves open, in one signature
                // with it, so the two have to count the same way.
                let id = model.geom_mut().add_point(PointDef::Explicit(at.clone()));
                let exact = crate::fast_region::signatures(
                    &model,
                    &Surface::Plane(plane.clone()),
                    &[vec![there], vec![back]],
                    id,
                    &mut dec,
                );
                if let Some(exact) = exact.unwrap() {
                    assert_eq!(exact, [inside, -inside], "({x}, {y})");
                }
            }
        }
    }

    #[test]
    fn a_path_from_its_own_arc_clears_it_and_a_path_across_does_not() {
        let mut dec = Decider::default();
        for arc in [Curve::BSpline(quarter(&mut dec)), round()] {
            let normal = Vector3::new(Real::zero(), Real::zero(), Real::one());
            // From the arc's middle (12/5, 16/5) a short step toward the origin.
            let start = point("12/5", "16/5");
            assert!(clears_path(
                &arc,
                &start,
                &point("2", "3"),
                &normal,
                None,
                true
            ));
            // The same path does not clear a curve that merely passes its start.
            assert!(!clears_path(
                &arc,
                &start,
                &point("2", "3"),
                &normal,
                None,
                false
            ));
            // A path across the arc meets it.
            assert!(!clears_path(
                &arc,
                &point("1", "1"),
                &point("5", "5"),
                &normal,
                None,
                false
            ));
            // The same path clears a stretch of the curve that it goes past.
            let ends = [&point("4", "0"), &point("3.2", "2.4")];
            let past = [point("1", "1"), point("1", "6")];
            assert!(!clears_path(&arc, &past[0], &past[1], &normal, None, false));
            assert!(clears_path(
                &arc,
                &past[0],
                &past[1],
                &normal,
                Some(ends),
                false
            ));
            // Paths wholly inside or wholly outside clear it.
            assert!(clears_path(
                &arc,
                &point("1", "1"),
                &point("2", "1"),
                &normal,
                None,
                false
            ));
            assert!(clears_path(
                &arc,
                &point("5", "5"),
                &point("6", "5"),
                &normal,
                None,
                false
            ));
        }
    }
}
