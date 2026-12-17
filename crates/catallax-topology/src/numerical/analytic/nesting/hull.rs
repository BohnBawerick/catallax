//! Certified tests on the convex hulls of cell controls.
//!
//! A control is a box that holds the exact control point. A cell's curve
//! lies in the convex hull of its exact controls, so it lies in the hull of
//! the boxes. Every test here is a proof for all points in the boxes or no
//! answer; none narrows a box.

use super::*;
use cell::Box2;

fn ball(value: &Rational, bits: u32) -> Ball {
    Ball::from_rational(value, bits)
}

/// The enclosed projection of a box on an exact axis.
fn along(point: &Box2, axis: &[Rational; 2]) -> Ball {
    let bits = point[0].precision().max(point[1].precision());
    project(point, &axis.each_ref().map(|c| ball(c, bits)))
}

fn project(point: &Box2, axis: &Box2) -> Ball {
    &(&point[0] * &axis[0]) + &(&point[1] * &axis[1])
}

/// The enclosed range of a hull on an exact axis, given as balls that hold
/// it exactly.
fn extent(points: &[Box2], axis: &Box2) -> [Rational; 2] {
    let mut range: Option<[Rational; 2]> = None;
    for point in points {
        let projected = project(point, axis);
        range = Some(match range {
            None => [projected.lo(), projected.hi()],
            Some([lo, hi]) => [lo.min(projected.lo()), hi.max(projected.hi())],
        });
    }
    range.expect("a hull has a control")
}

fn mid(point: &Box2) -> [Rational; 2] {
    point.each_ref().map(Ball::mid)
}

fn difference(a: &[Rational; 2], b: &[Rational; 2]) -> Option<[Rational; 2]> {
    let d = [&a[0] - &b[0], &a[1] - &b[1]];
    (!d[0].is_zero() || !d[1].is_zero()).then_some(d)
}

fn normal([x, y]: [Rational; 2]) -> [Rational; 2] {
    [-y, x]
}

/// Whether one exact axis separates the hulls of `a` and `b`: the line
/// through their centroids, an edge normal of either set of midpoints or a
/// coordinate axis. Any exact axis is a sound witness; these are the likely
/// ones. Axes stay dyadic, so each converts to balls exactly.
pub(super) fn apart(a: &[Box2], b: &[Box2]) -> bool {
    let bits = a[0][0].precision().max(b[0][0].precision());
    // Each set's centroid scaled by the other's size stays dyadic.
    let sum = |set: &[Box2]| -> [Rational; 2] {
        std::array::from_fn(|i| {
            set.iter()
                .fold(Rational::zero(), |sum, point| sum + point[i].mid())
        })
    };
    let (sa, sb) = (sum(a), sum(b));
    let (na, nb) = (
        Rational::from_i64(a.len() as i64),
        Rational::from_i64(b.len() as i64),
    );
    let mut axes = Vec::new();
    if let Some(d) = difference(&[&sb[0] * &na, &sb[1] * &na], &[&sa[0] * &nb, &sa[1] * &nb]) {
        axes.push(d);
    }
    for set in [b, a] {
        let edges = if set.len() == 2 { 1 } else { set.len() };
        for i in 0..edges {
            if let Some(d) = difference(&mid(&set[(i + 1) % set.len()]), &mid(&set[i])) {
                axes.push(normal(d));
            }
        }
    }
    axes.push([Rational::one(), Rational::zero()]);
    axes.push([Rational::zero(), Rational::one()]);
    axes.iter().any(|axis| {
        let axis = axis.each_ref().map(|c| ball(c, bits));
        let [a_lo, a_hi] = extent(a, &axis);
        let [b_lo, b_hi] = extent(b, &axis);
        a_hi < b_lo || b_hi < a_lo
    })
}

/// Whether the curves in the two hulls are proved to meet. Each curve runs
/// from its first control to its last. In a frame along `a`'s chord, `a`
/// runs from the left of a band to its right while staying strictly
/// between two levels, and `b` runs from below the lower level to above
/// the upper one while staying strictly inside the band. Two such curves
/// meet: a path joining the left and right sides of a rectangle crosses
/// every path joining its bottom and top.
pub(super) fn cross(a: &[Box2], b: &[Box2]) -> bool {
    crossed(a, b) || crossed(b, a)
}

fn crossed(a: &[Box2], b: &[Box2]) -> bool {
    let (first, last) = (&a[0], &a[a.len() - 1]);
    let Some(u) = difference(&mid(last), &mid(first)) else {
        return false;
    };
    let v = normal(u.clone());
    let (left, right) = (along(first, &u).hi(), along(last, &u).lo());
    if left >= right {
        return false;
    }
    let (start, end) = (along(&b[0], &v), along(&b[b.len() - 1], &v));
    let (low, high) = if start.hi() < end.lo() {
        (start.hi(), end.lo())
    } else if end.hi() < start.lo() {
        (end.hi(), start.lo())
    } else {
        return false;
    };
    let bits = a[0][0].precision().max(b[0][0].precision());
    let [a_lo, a_hi] = extent(a, &v.each_ref().map(|c| ball(c, bits)));
    let [b_lo, b_hi] = extent(b, &u.each_ref().map(|c| ball(c, bits)));
    a_lo > low && a_hi < high && b_lo > left && b_hi < right
}

/// The orientation of `c` against the line from `a` to `b`, enclosed.
pub(super) fn orient(a: &Box2, b: &Box2, c: &Box2) -> Ball {
    &(&(&b[0] - &a[0]) * &(&c[1] - &a[1])) - &(&(&b[1] - &a[1]) * &(&c[0] - &a[0]))
}

fn cross2(a: &Box2, b: &Box2) -> Ball {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}

/// `cross(v,Y)^2 + cross(X,v)^2 - cross(X,Y)^2` for `v = w - center` on the
/// projected circle `center + X cos(t) + Y sin(t)`. By Cramer's rule it is
/// negative exactly inside, with no division by a determinant that can be
/// tiny for a circle seen almost edge-on.
pub(super) fn disk(center: &Box2, x: &Box2, y: &Box2, w: &Box2) -> Ball {
    let v = [&w[0] - &center[0], &w[1] - &center[1]];
    cross2(&v, y).square() + cross2(x, &v).square() - cross2(x, y).square()
}

/// Whether a closed polygon of exact vertices winds an odd number of times
/// round `p`, which lies on none of its sides. The ray test is half-open.
pub(super) fn odd(polygon: &[[Rational; 2]], p: &[Rational; 2]) -> bool {
    let n = polygon.len();
    (0..n).fold(false, |odd, i| {
        odd ^ crate::numerical::crosses_ray(&[polygon[i].clone(), polygon[(i + 1) % n].clone()], p)
    })
}

/// A part's carrier at one precision: a segment between two boxes, or a
/// projected circle `center + x cos(t) + y sin(t)`.
pub(super) enum Shape {
    Segment([Box2; 2]),
    Conic { center: Box2, x: Box2, y: Box2 },
}

fn dot(a: &Box2, b: &Box2) -> Ball {
    &(&a[0] * &b[0]) + &(&a[1] * &b[1])
}

fn minus(a: &Box2, b: &Box2) -> Box2 {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn certainly_positive(value: &Ball) -> bool {
    value.lo().sign() == Sign::Positive
}

/// Whether two parts are apart because their whole carriers are: the
/// enclosed form of the exact tests in `carrier`, which also settles most
/// pairs at the filter's precision. Two circles, tilted or not, compare
/// their centres' distance with their largest and smallest radii, the
/// singular values of `[X Y]`.
pub(super) fn carriers_apart(a: &Shape, b: &Shape) -> bool {
    match (a, b) {
        (Shape::Segment([p, q]), Shape::Segment([r, s])) => {
            let side = |a: &Box2, b: &Box2, c: &Box2, d: &Box2| {
                let (x, y) = (certain(&orient(a, b, c)), certain(&orient(a, b, d)));
                x == y && x != Sign::Zero
            };
            side(p, q, r, s) || side(r, s, p, q)
        }
        (Shape::Segment(ends), Shape::Conic { center, x, y })
        | (Shape::Conic { center, x, y }, Shape::Segment(ends)) => {
            segment_clear(center, x, y, ends)
        }
        (
            Shape::Conic {
                center: c1,
                x: x1,
                y: y1,
            },
            Shape::Conic {
                center: c2,
                x: x2,
                y: y2,
            },
        ) => {
            let (Some([big1, small1]), Some([big2, small2])) = (radii(x1, y1), radii(x2, y2))
            else {
                return false;
            };
            let d = minus(c1, c2);
            let distance = dot(&d, &d);
            let outside = &distance - &(&big1 + &big2).square();
            let inside = |small: &Ball, big: &Ball| {
                let room = small - big;
                certainly_positive(&room) && certainly_positive(&(room.square() - distance.clone()))
            };
            certainly_positive(&outside) || inside(&small1, &big2) || inside(&small2, &big1)
        }
    }
}

/// The disk equation of a conic along a segment, `alpha s^2 + beta s +
/// gamma` with `alpha >= 0`: apart when it is negative at both ends, or
/// positive at its least point on the segment.
fn segment_clear(center: &Box2, x: &Box2, y: &Box2, [a, b]: &[Box2; 2]) -> bool {
    let form =
        |v: &Box2, w: &Box2| &(&cross2(v, y) * &cross2(w, y)) + &(&cross2(x, v) * &cross2(x, w));
    let v = minus(a, center);
    let d = minus(b, a);
    let alpha = form(&d, &d);
    let beta = &form(&v, &d) + &form(&v, &d);
    let gamma = form(&v, &v) - cross2(x, y).square();
    let end = &(&alpha + &beta) + &gamma;
    let (start, finish) = (certain(&gamma), certain(&end));
    if start == Sign::Negative && finish == Sign::Negative {
        return true;
    }
    if start != Sign::Positive || finish != Sign::Positive {
        return false;
    }
    let four = ball(&Rational::from_i64(4), beta.precision());
    certain(&beta) == Sign::Positive
        || certain(&(&beta + &(&alpha + &alpha))) == Sign::Negative
        || certainly_positive(&(&(&four * &alpha) * &gamma - beta.square()))
}

/// The largest and smallest radii of `center + x cos(t) + y sin(t)`.
fn radii(x: &Box2, y: &Box2) -> Option<[Ball; 2]> {
    let frobenius = dot(x, x) + dot(y, y);
    let det = cross2(x, y);
    let gap = (frobenius.square()
        - (&det.square() * &ball(&Rational::from_i64(4), det.precision())))
        .sqrt()?;
    let half = ball(&Rational::one().mul_pow2(-1), det.precision());
    Some([
        (&(&frobenius + &gap) * &half).sqrt()?,
        (&(&frobenius - &gap) * &half).sqrt()?,
    ])
}

/// Whether a cell lies strictly on one side of a part's whole carrier, so
/// that it cannot meet the part.
///
/// Against a segment's line the cell's controls must all lie strictly on
/// one side: its hull does. Against a projected circle, the disk equation
/// `E` along a rational quadratic with controls `P0, P1, P2` and weights
/// `1, w, 1` is `N(u) / D(u)^2`, where `D > 0` is the weight sum and `N` is a
/// quartic. With `h = (P0 - C, w (P1 - C), P2 - C)`, `d = (1, w, 1)` and
/// `f(i, j) = form(h_i, h_j) - det^2 d_i d_j`, its Bernstein coefficients are
/// `f00, f01, (f02 + 2 f11)/3, f12, f22`: all of one strict sign put the
/// cell strictly inside or outside the circle. A segment is the quadratic
/// case `f00, f01, f11`.
pub(super) fn off_carrier(points: &[Box2], weight: Option<&Ball>, carrier: &Shape) -> bool {
    let one_sign = |values: &[Ball]| {
        let first = certain(&values[0]);
        first != Sign::Zero && values.iter().all(|value| certain(value) == first)
    };
    match carrier {
        Shape::Segment([a, b]) => {
            let signs: Vec<Ball> = points.iter().map(|p| orient(a, b, p)).collect();
            one_sign(&signs)
        }
        Shape::Conic { center, x, y } => {
            let form = |v: &Box2, w: &Box2| {
                &(&cross2(v, y) * &cross2(w, y)) + &(&cross2(x, v) * &cross2(x, w))
            };
            let det = cross2(x, y).square();
            let bits = det.precision();
            let one = ball(&Rational::one(), bits);
            let (h, d): (Vec<Box2>, Vec<Ball>) = match (points, weight) {
                ([p0, p1, p2], Some(w)) => {
                    let lifted = minus(p1, center);
                    (
                        vec![
                            minus(p0, center),
                            [w * &lifted[0], w * &lifted[1]],
                            minus(p2, center),
                        ],
                        vec![one.clone(), w.clone(), one],
                    )
                }
                ([a, b], _) => (
                    vec![minus(a, center), minus(b, center)],
                    vec![one.clone(), one],
                ),
                _ => return false,
            };
            let f = |i: usize, j: usize| form(&h[i], &h[j]) - &det * &(&d[i] * &d[j]);
            let coefficients = if h.len() == 3 {
                let third = ball(&Rational::from_ratio(1, 3).unwrap(), bits);
                vec![
                    f(0, 0),
                    f(0, 1),
                    &(f(0, 2) + f(1, 1) + f(1, 1)) * &third,
                    f(1, 2),
                    f(2, 2),
                ]
            } else {
                vec![f(0, 0), f(0, 1), f(1, 1)]
            };
            one_sign(&coefficients)
        }
    }
}
