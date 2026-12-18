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
//! or an edge on a curve other than a line or a B-spline, is left to the
//! exact tests.

use super::{Box3, cross, dot, point, vector};
use crate::region::Location;
use catallax_numbers::{Interval, Rational};
use catallax_shapes::{BSplineCurve, Curve, Point3, PointId, Surface};
use catallax_topology::{FaceId, Loop, Model};

/// Halvings of one Bezier span before the location is given up.
const DEPTH: u32 = 18;
/// Arcs one location may hold before it is given up.
const ARCS: usize = 4096;
/// Rounds of halving that may separate an edge's two ends on its curve.
const PLACING: u32 = 12;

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
fn run(arcs: &[Facing], target: &Box3) -> Option<((usize, usize), bool)> {
    let held: Vec<usize> = (0..arcs.len())
        .filter(|&i| !clear_of(&arcs[i].arc, target))
        .collect();
    let (&first, &last) = (held.first()?, held.last()?);
    Some(((first, last), last - first + 1 == held.len()))
}

/// Halves every arc in `range` that still faces `from`; `None` past the
/// limits.
fn split(arcs: &mut Vec<Facing>, (first, last): (usize, usize), from: &Box3) -> Option<()> {
    let mut finer = Vec::with_capacity(arcs.len() + last - first + 1);
    for (i, facing) in arcs.drain(..).enumerate() {
        if i < first || i > last {
            finer.push(facing);
            continue;
        }
        if facing.arc.depth >= DEPTH {
            return None;
        }
        cut_halves(facing.arc, from, &mut finer)?;
    }
    *arcs = finer;
    (arcs.len() <= ARCS).then_some(())
}

fn cut_halves(arc: Arc, from: &Box3, out: &mut Vec<Facing>) -> Option<()> {
    let [low, high] = arc.halves();
    cut(low, from, out)?;
    cut(high, from, out)
}

/// The pieces of one B-spline edge from `from` to `to` along the curve's
/// own direction, cut to face the query point.
fn spline_pieces(
    model: &Model,
    curve: &BSplineCurve,
    ends: (Option<PointId>, Option<PointId>),
    query: &Box3,
    pieces: &mut Vec<Piece>,
) -> Option<()> {
    let mut arcs = Vec::new();
    for arc in spans(curve)? {
        cut(arc, query, &mut arcs)?;
    }
    let whole = |arcs: &[Facing], pieces: &mut Vec<Piece>| {
        for facing in arcs {
            pieces.push(Piece {
                toward: facing.toward,
                ends: [facing.arc.start(), facing.arc.end()],
            });
        }
    };
    let (from, to) = match ends {
        (None, None) => {
            // A ring walks its whole closed curve.
            whole(&arcs, pieces);
            return Some(());
        }
        (Some(from), Some(to)) => (from, to),
        _ => return None,
    };
    let closed = curve.is_closed() == Some(true);
    if from == to {
        if !closed {
            return None;
        }
        whole(&arcs, pieces);
        return Some(());
    }
    let start = homogeneous(&model.geom().position(from));
    let end = homogeneous(&model.geom().position(to));
    let boxed = |at: &[Interval; 4]| -> Box3 { [at[0], at[1], at[2]] };
    // Halve the arcs near each end until each end lies in one run of arcs
    // that faces the query point as a whole, and the two runs are apart.
    let mut placed = None;
    for _ in 0..PLACING {
        // An end that every arc is proved off is not on this curve.
        let (first, whole_first) = run(&arcs, &boxed(&start))?;
        let (last, whole_last) = run(&arcs, &boxed(&end))?;
        let union = |range: (usize, usize)| -> Vec<&Arc> {
            arcs[range.0..=range.1]
                .iter()
                .map(|facing| &facing.arc)
                .collect()
        };
        let apart = first.1 < last.0 || (closed && last.1 < first.0);
        if whole_first
            && whole_last
            && apart
            && let (Some(head), Some(tail)) =
                (facing(&union(first), query), facing(&union(last), query))
        {
            placed = Some((first, last, head, tail));
            break;
        }
        // Halve both runs, the later first so the earlier keeps its place;
        // runs that overlap are halved once as one.
        let (low, high) = if first.0 <= last.0 {
            (first, last)
        } else {
            (last, first)
        };
        if high.0 <= low.1 {
            split(&mut arcs, (low.0, low.1.max(high.1)), query)?;
        } else {
            split(&mut arcs, high, query)?;
            split(&mut arcs, low, query)?;
        }
    }
    let (first, last, head, tail) = placed?;
    pieces.push(Piece {
        toward: head,
        ends: [start, arcs[first.1].arc.end()],
    });
    let middle: Vec<usize> = if first.1 < last.0 {
        (first.1 + 1..last.0).collect()
    } else {
        (first.1 + 1..arcs.len()).chain(0..last.0).collect()
    };
    for i in middle {
        pieces.push(Piece {
            toward: arcs[i].toward,
            ends: [arcs[i].arc.start(), arcs[i].arc.end()],
        });
    }
    pieces.push(Piece {
        toward: tail,
        ends: [arcs[last.0].arc.start(), end],
    });
    Some(())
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
    let side = dot(cross(offset, *along), *normal);
    if side.lo() > 0.0 {
        Some(true)
    } else if side.hi() < 0.0 {
        Some(false)
    } else {
        None
    }
}

/// The odd or even crossings of the ray from `from` along `along` with the
/// pieces, or `None` when a piece or an end is too near the ray's line.
fn parity(pieces: &[Piece], from: &Box3, along: &Box3, normal: &Box3) -> Option<bool> {
    let mut odd = false;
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
        odd ^= a? != b?;
    }
    Some(odd)
}

/// The location of `at` in a planar face that has at least one B-spline
/// edge and only line and B-spline edges, from control hulls alone. `None`
/// leaves the point to the exact tests.
pub(crate) fn planar_location(model: &Model, face: FaceId, at: &Point3) -> Option<Location> {
    let f = model.face(face);
    let Surface::Plane(plane) = model.geom().surface(f.surface) else {
        return None;
    };
    let query = point(at);
    // The argument holds in the face's plane. A curve in the plane has every
    // control there, so a control or point proved off it marks a face whose
    // boundary leaves its plane; the exact tests decide that.
    let origin = point(&plane.origin);
    let normal = vector(&plane.normal);
    let off = |at: &Box3| !dot(std::array::from_fn(|k| at[k] - origin[k]), normal).contains_zero();
    if off(&query) {
        return None;
    }
    let mut pieces = Vec::new();
    let mut spline = false;
    for &l in &f.loops {
        let Loop::Coedges(coedges) = model.loop_(l) else {
            return None;
        };
        for &coedge in coedges {
            let edge = model.coedge(coedge).edge;
            let ends = crate::geometry::natural_ends(model, edge);
            match model.geom().curve(model.edge(edge).curve) {
                Curve::Line(_) => {
                    let (Some(from), Some(to)) = ends else {
                        return None;
                    };
                    if [from, to]
                        .iter()
                        .any(|&end| off(&point(&model.geom().position(end))))
                    {
                        return None;
                    }
                    let [from, to] = [from, to].map(|end| homogeneous(&model.geom().position(end)));
                    let arc = Arc::new(vec![from, to])?;
                    let mut arcs = Vec::new();
                    cut(arc, &query, &mut arcs)?;
                    for facing in arcs {
                        pieces.push(Piece {
                            toward: facing.toward,
                            ends: [facing.arc.start(), facing.arc.end()],
                        });
                    }
                }
                Curve::BSpline(curve) => {
                    if curve.controls().any(|control| off(&point(control))) {
                        return None;
                    }
                    spline = true;
                    spline_pieces(model, curve, ends, &query, &mut pieces)?;
                }
                _ => return None,
            }
        }
    }
    if !spline {
        return None;
    }
    // In-plane directions: the normal crossed with each axis, then sums.
    let axes: Vec<Box3> = (0..3)
        .map(|axis| {
            cross(
                normal,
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
        }
    }
    for along in directions {
        if let Some(odd) = parity(&pieces, &query, &along, &normal) {
            return Some(if odd {
                Location::Inside
            } else {
                Location::Outside
            });
        }
    }
    None
}

/// Whether a planar B-spline curve is proved to meet the straight path from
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
pub(crate) fn spline_clears_path(
    curve: &BSplineCurve,
    p: &Point3,
    q: &Point3,
    normal: &catallax_shapes::Vector3,
    own: bool,
) -> bool {
    let Some(arcs) = spans(curve) else {
        return false;
    };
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
    let Some(&(first, rising)) = held.first() else {
        return false;
    };
    held.iter()
        .enumerate()
        .all(|(i, &(index, way))| index == first + i && way == rising)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Decider, Real};
    use catallax_shapes::{Line, Plane, PointDef, Vector3};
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

    /// The quarter disc bounded by that arc and the two axes.
    fn quarter_disc(model: &mut Model, dec: &mut Decider) -> FaceId {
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
        let curves = [
            Curve::BSpline(quarter(dec)),
            Curve::Line(Line {
                origin: corners[1].clone(),
                dir: corners[2].minus(&corners[1]),
            }),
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
        let mut model = Model::new();
        let mut dec = Decider::default();
        let face = quarter_disc(&mut model, &mut dec);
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

    #[test]
    fn a_path_from_its_own_arc_clears_it_and_a_path_across_does_not() {
        let mut dec = Decider::default();
        let arc = quarter(&mut dec);
        let normal = Vector3::new(Real::zero(), Real::zero(), Real::one());
        // From the arc's middle (12/5, 16/5) a short step toward the origin.
        let start = point("12/5", "16/5");
        assert!(spline_clears_path(
            &arc,
            &start,
            &point("2", "3"),
            &normal,
            true
        ));
        // The same path does not clear a curve that merely passes its start.
        assert!(!spline_clears_path(
            &arc,
            &start,
            &point("2", "3"),
            &normal,
            false
        ));
        // A path across the arc meets it.
        assert!(!spline_clears_path(
            &arc,
            &point("1", "1"),
            &point("5", "5"),
            &normal,
            false
        ));
        // Paths wholly inside or wholly outside clear it.
        assert!(spline_clears_path(
            &arc,
            &point("1", "1"),
            &point("2", "1"),
            &normal,
            false
        ));
        assert!(spline_clears_path(
            &arc,
            &point("5", "5"),
            &point("6", "5"),
            &normal,
            false
        ));
    }
}
