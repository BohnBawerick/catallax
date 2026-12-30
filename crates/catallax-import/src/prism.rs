//! Faces of extruded parts kept apart by their outlines across one axis.
//!
//! A wall is a face ruled along an axis: a plane, a circular cylinder or an
//! extruded spline. Seen along the axis it covers a piece of a flat curve, its
//! outline, over a range of heights. A cap is a planar face square to the axis:
//! a flat region at one height. For two such faces the question whether their
//! interiors meet is flat.
//!
//! Two walls whose heights do not overlap share at most points that are extreme
//! in height on both. A ruled face has a point of its interior above and below
//! every point of its interior, so those are on both boundaries. Where the
//! heights overlap, the walls meet only over points common to both outlines. A
//! common point that ends both outlines lies under boundary of both faces,
//! since the interior of a face covers the interior of its outline. So does a
//! point that ends one outline when every edge that face has over it is an edge
//! of the other face too, as where a rib ends on a longer wall. Two outlines
//! with no other common point belong to faces whose interiors do not meet.
//!
//! A cap meets a wall at one height. Over the wall's edges at that height that
//! are also edges of the cap, both faces have boundary. Any other piece of the
//! wall at that height must stay clear of the cap's boundary, but for single
//! points, and lie outside the cap. Two caps in one plane that look the same way
//! must be clear of each other in the same sense.
//!
//! Curves are kept apart by exact convex hulls. A straight piece is its own
//! hull. An arc of a circle or ellipse of less than half a turn lies in the
//! triangle of its ends and the meeting point of its end tangents. A rational
//! Bezier span with positive weights lies in the hull of its controls. Two hulls
//! are apart when a line strictly separates them, and meet only in a common
//! corner when a line through the corner has the rest of each strictly on its
//! own side. Where neither holds the curves are split at rational points and the
//! halves tried again. Binary64 proposes the lines and the split points. A line
//! that leaves more room than binary64 can be wrong by is proof as it is, which
//! costs the same however long the exact numbers are. Any other is checked in
//! rational arithmetic, and every split point lies exactly on its curve.
//!
//! Where walls meet at a point no rational number holds, such as where two holes
//! run into each other, the point is kept in a small rational square and known by
//! an exact comparison. A straight piece then ends in the square, and an arc runs
//! a little past it to a rational point. Two pieces meet only in such a corner
//! when one line through it has every direction the first runs in on one side and
//! every direction the second runs in on the other.
//!
//! The test never reports a crossing. Curves that cross or touch between their
//! ends, geometry that is not rational and faces of any other shape are left to
//! the surface intersection.

use std::cell::{OnceCell, RefCell};
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Refusal, Sign};
use catallax_shapes::spline_tools::RationalSplineCurve;
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve as GeomCurve, Point3, SplineSupport,
    Surface as GeomSurface, Vector3,
};
use catallax_topology::{EdgeId, FaceId, Loop, Model, Sense, VertexId};

use crate::exact::{cross, dot, is_zero, rational_sqrt};
use crate::{Face, Vec3};

/// A flat point: the coordinates of a point seen along the axis.
type Flat = [Rational; 2];

/// Splits allowed on the way to one pair of hulls. Each halves a curve, so
/// this resolves gaps far below the last digit of a written coordinate.
const DEPTH: usize = 64;
/// Hull pairs examined for one pair of curves.
const NODES: usize = 512;
/// The most span pairs compared for two faces.
const PAIRS: usize = 1 << 14;

fn flat_sub(a: &Flat, b: &Flat) -> Flat {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

fn flat_add(a: &Flat, b: &Flat) -> Flat {
    [&a[0] + &b[0], &a[1] + &b[1]]
}

fn flat_scale(a: &Flat, k: &Rational) -> Flat {
    [&a[0] * k, &a[1] * k]
}

fn flat_dot(a: &Flat, b: &Flat) -> Rational {
    &a[0] * &b[0] + &a[1] * &b[1]
}

/// Positive when `b` lies counter-clockwise of `a`.
fn turn(a: &Flat, b: &Flat) -> Sign {
    (&a[0] * &b[1] - &a[1] * &b[0]).sign()
}

fn near(p: &Flat) -> [f64; 2] {
    [p[0].to_f64_nearest(), p[1].to_f64_nearest()]
}

/// The room that is proof in binary64, as a part of the largest coordinate. A
/// coordinate is rounded once, so its product with a vector of length 1 is off by
/// less than a thousandth of this.
const SURE: f64 = 1e-12;

/// The largest coordinate, or none where binary64 is too coarse to prove anything.
fn scale_of<'a>(points: impl Iterator<Item = &'a [f64; 2]>) -> Option<f64> {
    let scale = points.flatten().fold(0.0_f64, |most, c| most.max(c.abs()));
    (1e-200..1e200).contains(&scale).then_some(scale)
}

/// Whether `a < b`, given each rounded to the nearest binary64, which never turns
/// their order round.
fn below(a: &Rational, b: &Rational, [a_near, b_near]: [f64; 2]) -> bool {
    match a_near.partial_cmp(&b_near) {
        Some(Ordering::Less) => true,
        Some(Ordering::Greater) => false,
        Some(Ordering::Equal) | None => a < b,
    }
}

fn half() -> Rational {
    Rational::from_ratio(1, 2).expect("nonzero")
}

/// A proposed direction with `bits` bits in its longer component.
fn rounded(v: [f64; 2], bits: i32) -> Option<Flat> {
    let most = v[0].abs().max(v[1].abs());
    if !most.is_finite() || most < f64::MIN_POSITIVE {
        return None;
    }
    let scale = 2f64.powi(bits) / most;
    let whole = |c: f64| Rational::from_f64_exact((c * scale).round());
    Some([whole(v[0])?, whole(v[1])?])
}

/// A flat point that a face's edges end at.
#[derive(Clone, PartialEq, Eq, Debug)]
struct Spot {
    /// The point, or a rational point within [`slack`] of it in each
    /// coordinate.
    at: Flat,
    /// The place of a point that is not rational in its axis's [`Table`].
    irrational: Option<usize>,
}

impl Spot {
    fn exact(at: Flat) -> Self {
        Self {
            at,
            irrational: None,
        }
    }

    /// The corners of the square that holds the point, or the point.
    fn square(&self) -> Vec<Flat> {
        if self.irrational.is_none() {
            return vec![self.at.clone()];
        }
        around(&self.at, &slack())
    }
}

/// How far, in each coordinate, an irrational point may lie from the rational
/// point that stands for it.
fn slack() -> Rational {
    Rational::one().mul_pow2(-62)
}

fn around(p: &Flat, reach: &Rational) -> Vec<Flat> {
    let [x, y] = p;
    vec![
        [x - reach, y - reach],
        [x + reach, y - reach],
        [x + reach, y + reach],
        [x - reach, y + reach],
    ]
}

/// The sign of the turn from `x - p` to `q - x`, when the points' squares
/// leave no doubt.
fn turn_at(p: &Spot, x: &Spot, q: &Spot) -> Option<Sign> {
    let exact = [p, x, q].iter().all(|spot| spot.irrational.is_none());
    if exact && let Some(sign) = turn_near(near(&p.at), near(&x.at), near(&q.at)) {
        return Some(sign);
    }
    let (u, v) = (flat_sub(&x.at, &p.at), flat_sub(&q.at, &x.at));
    let value = &(&u[0] * &v[1]) - &(&u[1] * &v[0]);
    if exact {
        return Some(value.sign());
    }
    // Each vector is off by at most two slacks in each coordinate.
    let off = slack().mul_pow2(1);
    let size = u
        .iter()
        .chain(&v)
        .fold(off.mul_pow2(1), |sum, c| &sum + &c.abs());
    (value.abs() > &size * &off).then(|| value.sign())
}

/// The sign of the turn from `x - p` to `q - x` where binary64 is sure of it, which it
/// never is of points on one line.
fn turn_near(p: [f64; 2], x: [f64; 2], q: [f64; 2]) -> Option<Sign> {
    let scale = scale_of([p, x, q].iter())?;
    let (u, v) = ([x[0] - p[0], x[1] - p[1]], [q[0] - x[0], q[1] - x[1]]);
    let value = u[0] * v[1] - u[1] * v[0];
    let size = u.iter().chain(&v).fold(0.0, |sum, c| sum + c.abs());
    (value.abs() > SURE * scale * size).then_some(if value > 0.0 {
        Sign::Positive
    } else {
        Sign::Negative
    })
}

/// The points seen along one axis.
#[derive(Default)]
struct Table {
    /// The irrational flat points, each once.
    irrational: Vec<([Real; 2], Flat)>,
    /// Each vertex met so far, or none where it has no place here.
    ends: BTreeMap<VertexId, Option<End>>,
}

impl Table {
    /// The coordinates of a spot.
    fn reals(&self, spot: &Spot) -> [Real; 2] {
        match spot.irrational {
            Some(at) => self.irrational[at].0.clone(),
            None => spot.at.clone().map(Real::from),
        }
    }

    /// The spot with these coordinates. `None` when they are not told apart from
    /// a point already known, or lie too far out.
    fn spot(&mut self, point: [Real; 2], dec: &mut Decider) -> Result<Option<Spot>, Refusal> {
        if let [Some(x), Some(y)] = point.each_ref().map(Real::rational_ref) {
            return Ok(Some(Spot::exact([x.clone(), y.clone()])));
        }
        let mut at = [Rational::zero(), Rational::zero()];
        for (value, coordinate) in at.iter_mut().zip(&point) {
            let ball = dec.enclose_at(coordinate, 160)?;
            let Some(short) = dec.charge_counted(|_| held(&ball))? else {
                return Ok(None);
            };
            *value = short;
        }
        let apart = slack().mul_pow2(1);
        for (place, (known, near)) in self.irrational.iter().enumerate() {
            if dec.charge_counted(|_| (0..2).any(|c| (&near[c] - &at[c]).abs() > apart))? {
                continue;
            }
            for (a, b) in known.iter().zip(&point) {
                if !same(a, b, dec)? {
                    return Ok(None);
                }
            }
            return Ok(Some(Spot {
                at: near.clone(),
                irrational: Some(place),
            }));
        }
        self.irrational.push((point, at.clone()));
        Ok(Some(Spot {
            at,
            irrational: Some(self.irrational.len() - 1),
        }))
    }
}

fn same(a: &Real, b: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    if a.same_definition(b) {
        return Ok(true);
    }
    let gap = dec.charge_counted(|_| a - b)?;
    Ok(matches!(dec.sign(&gap), Outcome::ProvenCoincident(_)))
}

/// The short number that stands for an enclosed value, when the enclosure is
/// within [`slack`] of it.
fn held(ball: &Ball) -> Option<Rational> {
    let value = nearby(&ball.mid());
    (ball.hi() <= &value + &slack() && ball.lo() >= &value - &slack()).then_some(value)
}

/// A short rational number next to a long one.
fn nearby(value: &Rational) -> Rational {
    Rational::from_integer((&value.mul_pow2(64) + &half()).floor()).mul_pow2(-64)
}

/// The view along one axis.
struct Frame {
    axis: Vec3,
    /// The axis component that is not zero, and the two after it in cyclic
    /// order. The flat coordinates are components `i` and `j` of `v x axis`.
    k: usize,
    /// The vectors square to the axis with flat coordinates (1, 0) and (0, 1).
    basis: [Vec3; 2],
}

impl Frame {
    fn new(axis: &Vec3) -> Option<Self> {
        let k = (0..3).max_by_key(|&i| axis[i].abs())?;
        let mut axis = match axis[k].sign() {
            Sign::Zero => return None,
            Sign::Positive => axis.clone(),
            Sign::Negative => axis.clone().map(|c| -c),
        };
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        if axis[i].is_zero() && axis[j].is_zero() {
            axis[k] = Rational::one();
        }
        let norm = dot(&axis, &axis);
        let lift = |x: i64, y: i64| {
            let (x, y) = (Rational::from_i64(x), Rational::from_i64(y));
            let mut w = [Rational::zero(), Rational::zero(), Rational::zero()];
            w[k] = -(&(&(&axis[i] * &x) + &(&axis[j] * &y)) / &axis[k]);
            w[i] = x;
            w[j] = y;
            cross(&axis, &w).map(|c| &c / &norm)
        };
        let basis = [lift(1, 0), lift(0, 1)];
        Some(Self { axis, k, basis })
    }

    fn flat(&self, v: &Vec3) -> Flat {
        let (i, j, k) = ((self.k + 1) % 3, (self.k + 2) % 3, self.k);
        let d = &self.axis;
        [&v[j] * &d[k] - &v[k] * &d[j], &v[k] * &d[i] - &v[i] * &d[k]]
    }

    /// The linear function whose value at a point is its flat coordinate.
    fn coordinate(&self, which: usize) -> Vec3 {
        std::array::from_fn(|c| {
            let mut v = [Rational::zero(), Rational::zero(), Rational::zero()];
            v[c] = Rational::one();
            self.flat(&v)[which].clone()
        })
    }

    fn height(&self, v: &Vec3) -> Rational {
        dot(v, &self.axis)
    }

    /// The flat coordinates and the height of a point that is not rational.
    fn view(&self, p: &Point3) -> ([Real; 2], Real) {
        let p = [&p.x, &p.y, &p.z];
        let sum = |along: &Vec3| {
            along
                .iter()
                .zip(p)
                .filter(|(c, _)| !c.is_zero())
                .map(|(c, x)| {
                    if *c == Rational::one() {
                        x.clone()
                    } else {
                        &Real::from(c.clone()) * x
                    }
                })
                .reduce(|a, b| &a + &b)
                .unwrap_or_else(Real::zero)
        };
        (
            [sum(&self.coordinate(0)), sum(&self.coordinate(1))],
            sum(&self.axis),
        )
    }
}

/// One end of an edge.
#[derive(Clone)]
struct End {
    /// The point, or a rational point within [`slack`] of it.
    point: Vec3,
    exact: bool,
    spot: Spot,
    /// The range its height lies in, one value when that is rational.
    height: [Rational; 2],
}

impl End {
    fn new(
        point: &Point3,
        frame: &Frame,
        table: &mut Table,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        if let Some(point) = rational_point(point) {
            let (height, flat) =
                dec.charge_counted(|_| (frame.height(&point), frame.flat(&point)))?;
            return Ok(Some(Self {
                spot: Spot::exact(flat),
                height: [height.clone(), height],
                exact: true,
                point,
            }));
        }
        let mut near = [Rational::zero(), Rational::zero(), Rational::zero()];
        for (value, coordinate) in near.iter_mut().zip([&point.x, &point.y, &point.z]) {
            let ball = dec.enclose_at(coordinate, 160)?;
            let Some(short) = dec.charge_counted(|_| held(&ball))? else {
                return Ok(None);
            };
            *value = short;
        }
        let (flat, height) = dec.charge_counted(|_| frame.view(point))?;
        let height = match height.rational_ref() {
            Some(height) => [height.clone(), height.clone()],
            None => {
                let ball = dec.enclose_at(&height, 160)?;
                [ball.lo(), ball.hi()]
            }
        };
        Ok(table.spot(flat, dec)?.map(|spot| Self {
            point: near,
            exact: false,
            spot,
            height,
        }))
    }
}

/// A circle or ellipse in space with rational data.
struct Ring {
    center: Vec3,
    normal: Vec3,
    /// Two perpendicular directions in its plane, not normalised, turning
    /// about the normal, and the squared semi-axis along each.
    axes: [(Vec3, Rational); 2],
}

impl Ring {
    /// Values that bound a linear function from below and above on the arc
    /// between two points along the natural direction, or on the whole ring,
    /// where the ends of the arc do not. Both are the function's one value when
    /// it does not change.
    fn beyond_ends(&self, ends: Option<[&End; 2]>, along: &Vec3) -> [Option<Rational>; 2] {
        let middle = dot(&self.center, along);
        let squared = self
            .axes
            .iter()
            .fold(Rational::zero(), |sum, (axis, squared)| {
                let reach = dot(axis, along);
                sum + &(&(&reach * &reach) * squared) / &dot(axis, axis)
            });
        if squared.is_zero() {
            return [Some(middle.clone()), Some(middle)];
        }
        let spread = root_above(&squared);
        let whole = [&middle - &spread, &middle + &spread].map(Some);
        let Some(ends) = ends else {
            return whole;
        };
        let offsets = ends.map(|end| crate::exact::sub(&end.point, &self.center));
        let [(u, a), (v, b)] = &self.axes;
        // The function's change along the ring at `y` has the sign of
        // `y . change`.
        let change: Vec3 = {
            let (on, back) = (&dot(v, along) * b, &dot(u, along) * a);
            std::array::from_fn(|i| &(&u[i] * &on) - &(&v[i] * &back))
        };
        let doubt = &change
            .iter()
            .fold(Rational::zero(), |sum, c| &sum + &c.abs())
            * &slack();
        // At an extreme point, the change just after the start or just before
        // the finish.
        let rising = |at: usize| {
            let y = &offsets[at];
            let value = dot(y, &change);
            if !ends[at].exact {
                return (value.abs() > doubt).then(|| value.sign() == Sign::Positive);
            }
            Some(match value.sign() {
                Sign::Zero => (dot(y, along).sign() == Sign::Positive) == (at == 1),
                sign => sign == Sign::Positive,
            })
        };
        let half_or_less =
            dot(&cross(&offsets[0], &offsets[1]), &self.normal).sign() != Sign::Negative;
        let exact = ends.iter().all(|end| end.exact);
        let [bottom, top] = whole;
        match (rising(0), rising(1)) {
            (Some(true), Some(false)) => [None, top],
            (Some(false), Some(true)) => [bottom, None],
            (Some(_), Some(_)) if exact && half_or_less => [None, None],
            _ => [bottom, top],
        }
    }
}

/// A rational number not below the square root, equal to it when that is
/// rational.
fn root_above(squared: &Rational) -> Rational {
    if let Some(root) = rational_sqrt(squared) {
        return root;
    }
    let mut guess = Rational::from_f64_exact(squared.to_f64_nearest().sqrt() * (1.0 + 1e-12))
        .filter(|guess| guess.sign() == Sign::Positive)
        .unwrap_or_else(|| squared + &Rational::one());
    while &(&guess * &guess) < squared {
        guess = &guess * &Rational::from_i64(2);
    }
    guess
}

/// A circle or ellipse seen along the axis: the points `center + y` where the
/// form `q` of `y` is one.
struct Conic {
    center: Flat,
    q: [Rational; 3],
    /// One rational point of it, relative to the centre.
    base: Flat,
}

impl Conic {
    fn form(&self, a: &Flat, b: &Flat) -> Rational {
        let [xx, xy, yy] = &self.q;
        &(&(xx * &a[0]) * &b[0])
            + &(&(xy * &(&(&a[0] * &b[1]) + &(&a[1] * &b[0]))) + &(&(yy * &a[1]) * &b[1]))
    }

    /// Whether binary64 is sure that a point is off it.
    fn misses(&self, p: [f64; 2]) -> bool {
        let center = near(&self.center);
        let Some(scale) = scale_of([p, center].iter()) else {
            return false;
        };
        let [xx, xy, yy] = self.q.each_ref().map(Rational::to_f64_nearest);
        let (x, y) = (p[0] - center[0], p[1] - center[1]);
        let form = xx * x * x + 2.0 * xy * x * y + yy * y * y;
        let size = (xx.abs() + 2.0 * xy.abs() + yy.abs()) * scale * scale;
        (form - 1.0).abs() > SURE * (1.0 + size)
    }

    fn holds(&self, p: &Flat) -> bool {
        let y = flat_sub(p, &self.center);
        self.form(&y, &y) == Rational::one()
    }

    /// A rational point of it near `center + target`, off by a small part of
    /// `width`.
    fn point_near(&self, target: [f64; 2], width: f64) -> Option<Flat> {
        let mut from = self.base.clone();
        let mut start = near(&from);
        // The far one of two opposite points gives the better aim.
        if start[0] * target[0] + start[1] * target[1] > 0.0 {
            from = from.map(|c| -c);
            start = start.map(|c| -c);
        }
        let aim = [target[0] - start[0], target[1] - start[1]];
        let ratio = libm::hypot(aim[0], aim[1]) / width;
        if !ratio.is_finite() {
            return None;
        }
        let bits = (libm::log2(ratio).ceil().max(0.0) as i32 + 6).min(60);
        let aim = rounded(aim, bits)?;
        let step = &(&self.form(&from, &aim) * &Rational::from_i64(-2))
            .checked_div(&self.form(&aim, &aim))?;
        Some(flat_add(
            &self.center,
            &flat_add(&from, &flat_scale(&aim, step)),
        ))
    }

    /// The direction the conic runs in at an offset, scaled to reach it a quarter
    /// turn on.
    fn ahead(&self, y: &Flat) -> [f64; 2] {
        let [xx, xy, yy] = &self.q;
        let ahead = near(&[
            -(&(xy * &y[0]) + &(yy * &y[1])),
            &(xx * &y[0]) + &(xy * &y[1]),
        ]);
        let [a, b, c] = self.q.each_ref().map(Rational::to_f64_nearest);
        let size =
            (a * ahead[0] * ahead[0] + 2.0 * b * ahead[0] * ahead[1] + c * ahead[1] * ahead[1])
                .sqrt();
        ahead.map(|v| v / size)
    }

    /// A rational point of the conic at an end of an arc: the end itself, or one
    /// a little before a start or past a finish that is not rational.
    fn reach(&self, spot: &Spot, finish: bool) -> Option<Flat> {
        if spot.irrational.is_none() {
            return self.holds(&spot.at).then(|| spot.at.clone());
        }
        let y = flat_sub(&spot.at, &self.center);
        let (start, ahead) = (near(&y), self.ahead(&y));
        let step = 2f64.powi(-36);
        let side = if finish { step } else { -step };
        let x = self.point_near(
            [start[0] + side * ahead[0], start[1] + side * ahead[1]],
            step * libm::hypot(start[0], start[1]),
        )?;
        // It lies on the outer side of every point of the square.
        let u = flat_sub(&x, &self.center);
        let doubt = &(&u[0].abs() + &u[1].abs()) * &slack();
        let value = &(&u[0] * &y[1]) - &(&u[1] * &y[0]);
        let value = if finish { -value } else { value };
        (value > doubt && self.form(&u, &y).sign() == Sign::Positive).then_some(x)
    }
}

#[derive(Clone)]
enum Shape {
    Straight,
    /// Less than half a turn, counter-clockwise.
    Arc(Rc<Conic>),
    /// Bezier controls with positive weights.
    Spline(Vec<(Flat, Rational)>),
}

/// One flat curve piece in a convex hull.
#[derive(Clone)]
struct Span {
    shape: Shape,
    ends: [Spot; 2],
    /// Whether contact at each end is contact between boundaries.
    tips: [bool; 2],
    /// Points whose convex hull holds the piece. An arc's are its first point,
    /// the corner of its end tangents and its last point, which lie past the ends
    /// that are not rational, and then what stands for those ends.
    hull: Vec<Flat>,
    near: Vec<[f64; 2]>,
    low: Flat,
    high: Flat,
    /// `low` and `high` in binary64.
    near_bounds: [[f64; 2]; 2],
    /// What [`Span::middle`] found, once for the piece and its copies.
    middle: Rc<OnceCell<Option<Flat>>>,
}

fn bounds_of<'a>(mut points: impl Iterator<Item = &'a Flat>) -> Option<[Flat; 2]> {
    let first = points.next()?.clone();
    let mut bounds = [first.clone(), first];
    for p in points {
        for c in 0..2 {
            if p[c] < bounds[0][c] {
                bounds[0][c] = p[c].clone();
            }
            if p[c] > bounds[1][c] {
                bounds[1][c] = p[c].clone();
            }
        }
    }
    Some(bounds)
}

impl Span {
    fn new(shape: Shape, ends: [Spot; 2], tips: [bool; 2], hull: Vec<Flat>) -> Self {
        let [low, high] = bounds_of(hull.iter()).expect("a hull has points");
        Self {
            shape,
            ends,
            tips,
            near: hull.iter().map(near).collect(),
            hull,
            near_bounds: [near(&low), near(&high)],
            low,
            high,
            middle: Rc::default(),
        }
    }

    fn straight(p: Spot, q: Spot, tips: [bool; 2]) -> Self {
        let mut hull = p.square();
        hull.extend(q.square());
        Self::new(Shape::Straight, [p, q], tips, hull)
    }

    /// An arc of less than half a turn between two points of the conic, given
    /// with the ends they reach.
    fn arc(
        conic: &Rc<Conic>,
        (from, p): (Spot, Flat),
        (to, q): (Spot, Flat),
        tips: [bool; 2],
    ) -> Option<Self> {
        let (y, z) = (flat_sub(&p, &conic.center), flat_sub(&q, &conic.center));
        if turn(&y, &z) != Sign::Positive {
            return None;
        }
        // The tangents at the ends meet on the line through the centre and the
        // middle of the chord.
        let along = &Rational::one() + &conic.form(&y, &z);
        let corner = flat_add(
            &conic.center,
            &flat_scale(&flat_add(&y, &z), &along.recip()?),
        );
        let mut hull = vec![p, corner, q];
        for spot in [&from, &to] {
            if spot.irrational.is_some() {
                hull.push(spot.at.clone());
            }
        }
        Some(Self::new(Shape::Arc(conic.clone()), [from, to], tips, hull))
    }

    fn spline(controls: Vec<(Flat, Rational)>, tips: [bool; 2]) -> Option<Self> {
        let hull: Vec<Flat> = controls.iter().map(|(p, _)| p.clone()).collect();
        let ends = [hull.first()?, hull.last()?].map(|p| Spot::exact(p.clone()));
        Some(Self::new(Shape::Spline(controls), ends, tips, hull))
    }

    /// The first and last point of the curve the hull was made for.
    fn chord(&self) -> [usize; 2] {
        match self.shape {
            Shape::Straight | Shape::Spline(_) => [0, self.hull.len() - 1],
            Shape::Arc(_) => [0, 2],
        }
    }

    /// An end with the point of an arc that reaches it.
    fn arm(&self, end: usize) -> (Spot, Flat) {
        (self.ends[end].clone(), self.hull[self.chord()[end]].clone())
    }

    /// The two halves at a point inside the piece. A straight piece is its own
    /// hull, so splitting it tells nothing more.
    fn halves(&self) -> Option<[Self; 2]> {
        match &self.shape {
            Shape::Straight => None,
            Shape::Arc(conic) => {
                let x = self.middle()?;
                let joint = (Spot::exact(x.clone()), x);
                Some([
                    Self::arc(conic, self.arm(0), joint.clone(), [self.tips[0], false])?,
                    Self::arc(conic, joint, self.arm(1), [false, self.tips[1]])?,
                ])
            }
            Shape::Spline(controls) => {
                let half = half();
                let mut row = controls.clone();
                let (mut first, mut last) =
                    (vec![row[0].clone()], vec![row[row.len() - 1].clone()]);
                while row.len() > 1 {
                    row = row
                        .windows(2)
                        .map(|pair| {
                            let [(a, u), (b, v)] = pair else {
                                unreachable!("windows of two")
                            };
                            let weight = &(u + v) * &half;
                            let sum = flat_add(&flat_scale(a, u), &flat_scale(b, v));
                            (sum.map(|c| &(&c * &half) / &weight), weight)
                        })
                        .collect();
                    first.push(row[0].clone());
                    last.push(row[row.len() - 1].clone());
                }
                last.reverse();
                Some([
                    Self::spline(first, [self.tips[0], false])?,
                    Self::spline(last, [false, self.tips[1]])?,
                ])
            }
        }
    }

    /// A point of the curve strictly between its ends. On a straight piece with an
    /// end that is not rational it is within [`slack`] of one. `None` where an
    /// arc is too short to find such a point.
    fn middle(&self) -> Option<Flat> {
        self.middle.get_or_init(|| self.find_middle()).clone()
    }

    fn find_middle(&self) -> Option<Flat> {
        match &self.shape {
            Shape::Straight => {
                let [p, q] = &self.ends;
                Some(flat_scale(&flat_add(&p.at, &q.at), &half()))
            }
            Shape::Arc(conic) => {
                let center = near(&conic.center);
                let (a, b) = (self.near[0], self.near[2]);
                let sum: [f64; 2] = std::array::from_fn(|c| a[c] + b[c] - 2.0 * center[c]);
                let [xx, xy, yy] = conic.q.each_ref().map(Rational::to_f64_nearest);
                let size =
                    (xx * sum[0] * sum[0] + 2.0 * xy * sum[0] * sum[1] + yy * sum[1] * sum[1])
                        .sqrt();
                let width = libm::hypot(b[0] - a[0], b[1] - a[1]);
                let x = conic.point_near(sum.map(|c| c / size), width)?;
                let [p, q] = &self.ends;
                (turn_at(p, &Spot::exact(x.clone()), q) == Some(Sign::Positive)).then_some(x)
            }
            Shape::Spline(_) => self.halves().map(|[first, _]| first.ends[1].at.clone()),
        }
    }

    /// Whether a point lies on the piece, away from its ends. `false` proves
    /// nothing. A spline's points are not looked for.
    fn holds_inside(&self, x: &Spot, table: &Table, dec: &mut Decider) -> Result<bool, Refusal> {
        let at = near(&x.at);
        let [low, high] = &self.near_bounds;
        if (0..2).any(|c| {
            below(&x.at[c], &self.low[c], [at[c], low[c]])
                || below(&self.high[c], &x.at[c], [high[c], at[c]])
        }) {
            return Ok(false);
        }
        let [p, q] = &self.ends;
        let exact = [p, x, q].iter().all(|spot| spot.irrational.is_none());
        match &self.shape {
            Shape::Straight => {
                if exact && turn_near(self.near[0], at, self.near[1]).is_some() {
                    return Ok(false);
                }
                let (before, after) =
                    dec.charge_counted(|_| (flat_sub(&x.at, &p.at), flat_sub(&q.at, &x.at)))?;
                if exact {
                    return dec.charge_counted(|_| {
                        turn(&before, &after) == Sign::Zero
                            && flat_dot(&before, &after).sign() == Sign::Positive
                    });
                }
                // Well inside, and so close to the line that it may lie on it.
                let ([a, b], [c, d]) = (near(&before), near(&after));
                let lengths = libm::hypot(a, b) * libm::hypot(c, d);
                if a * c + b * d < 0.5 * lengths || (a * d - b * c).abs() > 1e-14 * lengths {
                    return Ok(false);
                }
                let [left, right] = dec.charge_counted(|_| {
                    let [p, x, q] = [p, x, q].map(|spot| table.reals(spot));
                    [
                        &(&x[0] - &p[0]) * &(&q[1] - &x[1]),
                        &(&x[1] - &p[1]) * &(&q[0] - &x[0]),
                    ]
                })?;
                same(&left, &right, dec)
            }
            Shape::Arc(conic) => {
                // Between the real ends. The hull runs past an end that is not
                // rational, over points that are not on the piece.
                if x.irrational.is_none() && conic.misses(at) {
                    return Ok(false);
                }
                let between = dec.charge_counted(|_| {
                    turn_at(p, x, q) == Some(Sign::Positive)
                        && (x.irrational.is_some() || conic.holds(&x.at))
                })?;
                if !between || x.irrational.is_none() {
                    return Ok(between);
                }
                let near_it = dec.charge_counted(|_| {
                    let y = flat_sub(&x.at, &conic.center);
                    (conic.form(&y, &y).to_f64_nearest() - 1.0).abs() <= 1e-14
                })?;
                if !near_it {
                    return Ok(false);
                }
                let form = dec.charge_counted(|_| {
                    let [u, v] = table.reals(x);
                    let [a, b] = conic.center.clone().map(Real::from);
                    let (u, v) = (&u - &a, &v - &b);
                    let [xx, xy, yy] = conic.q.clone().map(Real::from);
                    &(&(&xx * &(&u * &u)) + &(&(&xy + &xy) * &(&u * &v))) + &(&yy * &(&v * &v))
                })?;
                same(&form, &Real::one(), dec)
            }
            Shape::Spline(_) => Ok(false),
        }
    }

    /// The pieces either side of a point inside, which becomes a tip of both.
    fn cut(&self, x: &Spot) -> Option<[Self; 2]> {
        let [p, q] = self.ends.clone();
        let tips = [[self.tips[0], true], [true, self.tips[1]]];
        match &self.shape {
            Shape::Straight => Some([
                Self::straight(p, x.clone(), tips[0]),
                Self::straight(x.clone(), q, tips[1]),
            ]),
            Shape::Arc(conic) => Some([
                Self::arc(
                    conic,
                    self.arm(0),
                    (x.clone(), conic.reach(x, true)?),
                    tips[0],
                )?,
                Self::arc(
                    conic,
                    (x.clone(), conic.reach(x, false)?),
                    self.arm(1),
                    tips[1],
                )?,
            ]),
            Shape::Spline(_) => None,
        }
    }

    /// How far the hull reaches from the chord, in binary64.
    fn depth(&self) -> f64 {
        if matches!(self.shape, Shape::Straight) {
            return 0.0;
        }
        let [a, b] = self.chord().map(|at| self.near[at]);
        let chord = [b[0] - a[0], b[1] - a[1]];
        let length = libm::hypot(chord[0], chord[1]);
        self.near
            .iter()
            .map(|p| {
                let y = [p[0] - a[0], p[1] - a[1]];
                if length > 0.0 {
                    (chord[0] * y[1] - chord[1] * y[0]).abs() / length
                } else {
                    libm::hypot(y[0], y[1])
                }
            })
            .fold(0.0, f64::max)
    }

    /// Directions that bound, as a cone, every direction the piece runs in on
    /// its way from one end.
    fn directions(&self, end: usize) -> Option<Vec<Flat>> {
        match &self.shape {
            Shape::Straight => Some(around(
                &flat_sub(&self.ends[1 - end].at, &self.ends[end].at),
                &slack().mul_pow2(1),
            )),
            Shape::Arc(_) => {
                let [first, corner, last] = &self.hull[..3] else {
                    return None;
                };
                let (from, to) = if end == 0 {
                    (first, last)
                } else {
                    (last, first)
                };
                Some(vec![flat_sub(corner, from), flat_sub(to, corner)])
            }
            Shape::Spline(_) => None,
        }
    }
}

/// Makes a point of the curve a tip of the pieces that meet there.
fn mark(spans: &mut Vec<Span>, x: &Spot, table: &Table, dec: &mut Decider) -> Result<(), Refusal> {
    let mut joint = false;
    for span in spans.iter_mut() {
        for end in 0..2 {
            if span.ends[end] == *x {
                span.tips[end] = true;
                joint = true;
            }
        }
    }
    if joint {
        return Ok(());
    }
    for at in 0..spans.len() {
        if spans[at].holds_inside(x, table, dec)? {
            if let Some(pieces) = dec.charge_counted(|_| spans[at].cut(x))? {
                spans.splice(at..=at, pieces);
            }
            return Ok(());
        }
    }
    Ok(())
}

fn boxes_apart(a: &Span, b: &Span) -> bool {
    let ([a_low, a_high], [b_low, b_high]) = (&a.near_bounds, &b.near_bounds);
    (0..2).any(|c| {
        below(&a.high[c], &b.low[c], [a_high[c], b_low[c]])
            || below(&b.high[c], &a.low[c], [b_high[c], a_low[c]])
    })
}

/// Whether a line with this normal has the hulls strictly on either side.
fn splits(normal: &Flat, a: &[Flat], b: &[Flat]) -> bool {
    let reach = |points: &[Flat]| {
        let mut values = points.iter().map(|p| flat_dot(normal, p));
        let first = values.next().expect("a hull has points");
        values.fold((first.clone(), first), |(low, high), value| {
            if value < low {
                (value, high)
            } else if value > high {
                (low, value)
            } else {
                (low, high)
            }
        })
    };
    let ((a_low, a_high), (b_low, b_high)) = (reach(a), reach(b));
    a_high < b_low || b_high < a_low
}

/// The line along a side of either hull, or across one that is a segment, that leaves
/// the most room between them: the room, below zero where they overlap, and the line's
/// normal.
fn widest_split(a: &[[f64; 2]], b: &[[f64; 2]]) -> Option<(f64, [f64; 2])> {
    let reach = |normal: [f64; 2], points: &[[f64; 2]]| {
        points
            .iter()
            .map(|p| normal[0] * p[0] + normal[1] * p[1])
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), v| {
                (low.min(v), high.max(v))
            })
    };
    let mut best: Option<(f64, [f64; 2])> = None;
    for hull in [a, b] {
        for i in 0..hull.len() {
            for j in i + 1..hull.len() {
                let side = [hull[j][0] - hull[i][0], hull[j][1] - hull[i][1]];
                let length = libm::hypot(side[0], side[1]);
                if length <= 0.0 {
                    continue;
                }
                let across = [-side[1] / length, side[0] / length];
                let along = (hull.len() == 2).then(|| side.map(|c| c / length));
                for normal in [Some(across), along].into_iter().flatten() {
                    let ((a_low, a_high), (b_low, b_high)) = (reach(normal, a), reach(normal, b));
                    let gap = (b_low - a_high).max(a_low - b_high);
                    if best.is_none_or(|(most, _)| gap > most) {
                        best = Some((gap, normal));
                    }
                }
            }
        }
    }
    best
}

/// Whether a line strictly separates the hulls.
fn separated(a: &Span, b: &Span) -> bool {
    if boxes_apart(a, b) {
        return true;
    }
    let Some((gap, _)) = widest_split(&a.near, &b.near) else {
        return false;
    };
    if let Some(scale) = scale_of(a.near.iter().chain(&b.near)) {
        if gap > SURE * scale {
            return true;
        }
        // The side of two points close together is only roughly known.
        if gap < -1e-9 * scale {
            return false;
        }
    }
    // A gap near the last digits: the sides themselves.
    splits_along(&a.hull, &a.hull, &b.hull) || splits_along(&b.hull, &a.hull, &b.hull)
}

/// Whether a line along a side of the hull, or across one that is a segment, has `a` and
/// `b` strictly on either side.
fn splits_along(hull: &[Flat], a: &[Flat], b: &[Flat]) -> bool {
    (0..hull.len()).any(|i| {
        (i + 1..hull.len()).any(|j| {
            let side = flat_sub(&hull[j], &hull[i]);
            let across = [-side[1].clone(), side[0].clone()];
            splits(&across, a, b) || (hull.len() == 2 && splits(&side, a, b))
        })
    })
}

/// A direction that leans evenly on the two arms furthest apart, which bound the rest.
fn lean_of(arms: &[[f64; 2]]) -> [f64; 2] {
    let units: Vec<[f64; 2]> = arms
        .iter()
        .map(|v| {
            let length = libm::hypot(v[0], v[1]);
            v.map(|c| c / length)
        })
        .collect();
    let mut widest = (f64::INFINITY, [0.0, 0.0]);
    for i in 0..units.len() {
        for j in i..units.len() {
            let (u, v) = (units[i], units[j]);
            let level = u[0] * v[0] + u[1] * v[1];
            if level < widest.0 {
                widest = (level, [u[0] + v[0], u[1] + v[1]]);
            }
        }
    }
    widest.1
}

/// Whether binary64 is sure that a line through a common corner has the rest of each hull
/// strictly on its own side.
fn hinged_near(a: &Span, b: &Span, corner: &Flat) -> bool {
    let Some(scale) = scale_of(a.near.iter().chain(&b.near)) else {
        return false;
    };
    let at = near(corner);
    let mut arms: Vec<[f64; 2]> = Vec::with_capacity(a.hull.len() + b.hull.len());
    for (span, way) in [(a, 1.0), (b, -1.0)] {
        let rest = span.hull.iter().zip(&span.near);
        arms.extend(
            rest.filter(|(p, _)| *p != corner)
                .map(|(_, p)| [way * (p[0] - at[0]), way * (p[1] - at[1])]),
        );
    }
    let lean = lean_of(&arms);
    let room = SURE * scale * (lean[0].abs() + lean[1].abs());
    arms.iter()
        .all(|arm| lean[0] * arm[0] + lean[1] * arm[1] > room)
}

/// Whether a line through a common corner has the rest of each hull strictly on
/// its own side, or every direction from an irrational corner on its own side.
fn hinged(a: &Span, b: &Span, corner: &Spot) -> bool {
    if corner.irrational.is_none() && hinged_near(a, b, &corner.at) {
        return true;
    }
    let mut arms: Vec<Flat> = Vec::with_capacity(a.hull.len() + b.hull.len());
    for (span, first) in [(a, true), (b, false)] {
        let from = if corner.irrational.is_none() {
            span.hull
                .iter()
                .filter(|p| **p != corner.at)
                .map(|p| flat_sub(p, &corner.at))
                .collect()
        } else {
            let end = usize::from(span.ends[0] != *corner);
            let Some(directions) = span.directions(end) else {
                return false;
            };
            directions
        };
        arms.extend(
            from.into_iter()
                .map(|arm| if first { arm } else { arm.map(|c| -c) }),
        );
    }
    let lean = lean_of(&arms.iter().map(near).collect::<Vec<_>>());
    let bits = if libm::hypot(lean[0], lean[1]) > 1e-4 {
        24
    } else {
        52
    };
    rounded(lean, bits).is_some_and(|normal| {
        arms.iter()
            .all(|arm| flat_dot(&normal, arm).sign() == Sign::Positive)
    })
}

/// Whether two pieces are proved to have no common point but common tips.
fn clear(
    a: &Span,
    b: &Span,
    depth: usize,
    nodes: &mut usize,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if boxes_apart(a, b) {
        return Ok(true);
    }
    if *nodes == 0 {
        return Ok(false);
    }
    *nodes -= 1;
    let mut shared: Vec<&Spot> = Vec::new();
    for i in 0..2 {
        for j in 0..2 {
            if a.ends[i] == b.ends[j] {
                if !(a.tips[i] && b.tips[j]) {
                    return Ok(false);
                }
                if !shared.contains(&&a.ends[i]) {
                    shared.push(&a.ends[i]);
                }
            }
        }
    }
    let proved = dec.charge_counted(|_| match shared[..] {
        [] => separated(a, b),
        [corner] => hinged(a, b, corner),
        _ => false,
    })?;
    if proved {
        return Ok(true);
    }
    if depth == 0 {
        return Ok(false);
    }
    // The hull that reaches further from its chord is split.
    let (reach_a, reach_b) = (a.depth(), b.depth());
    let size = a.near[0]
        .iter()
        .chain(&b.near[0])
        .fold(0.0_f64, |most, c| most.max(c.abs()));
    if reach_a.max(reach_b) <= 1e-17 * size {
        return Ok(false);
    }
    let first = reach_a >= reach_b;
    let split = if first { a } else { b };
    let Some(halves) = dec.charge_counted(|_| split.halves())? else {
        return Ok(false);
    };
    for part in &halves {
        let (x, y) = if first { (part, b) } else { (a, part) };
        if !clear(x, y, depth - 1, nodes, dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn all_clear(a: &[Span], b: &[Span], dec: &mut Decider) -> Result<bool, Refusal> {
    if a.len().saturating_mul(b.len()) > PAIRS {
        return Ok(false);
    }
    for x in a {
        for y in b {
            if !clear(x, y, DEPTH, &mut NODES.clone(), dec)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// Whether a ray from the first point crosses the piece an odd number of times.
/// `None` when the hull of the points is not proved off it.
fn crossed(span: &Span, points: &[(Flat, [f64; 2])], depth: usize) -> Option<bool> {
    let [low, high] = &span.near_bounds;
    let off = (0..2).any(|c| {
        let mut points = points.iter();
        (points.clone()).all(|(x, at)| below(&x[c], &span.low[c], [at[c], low[c]]))
            || points.all(|(x, at)| below(&span.high[c], &x[c], [high[c], at[c]]))
    }) || splits_from(span, points);
    if !off {
        if depth == 0 {
            return None;
        }
        let [first, last] = span.halves()?;
        return Some(crossed(&first, points, depth - 1)? != crossed(&last, points, depth - 1)?);
    }
    // The curve and the chord between what stands for its ends lie in one hull
    // without the point, so the ray crosses both equally often, counted in pairs.
    let (x, at) = &points[0];
    let [p, q] = [&span.ends[0].at, &span.ends[1].at];
    let [from, to] = [near(p), near(q)];
    let up = below(&x[1], &q[1], [at[1], to[1]]);
    if below(&x[1], &p[1], [at[1], from[1]]) == up {
        return Some(false);
    }
    // The chord passes the point on the side the turn there tells.
    if let Some(turn) = turn_near(from, *at, to) {
        return Some((turn == Sign::Negative) == up);
    }
    let run = &(&x[1] - &p[1]) * &(&q[0] - &p[0]);
    Some(x[0] < &p[0] + &(&run / &(&q[1] - &p[1])))
}

/// Whether a line is found that has the piece's hull and the points strictly on either side.
fn splits_from(span: &Span, points: &[(Flat, [f64; 2])]) -> bool {
    let (exact, rounded): (Vec<Flat>, Vec<[f64; 2]>) = points.iter().cloned().unzip();
    if let Some((gap, _)) = widest_split(&span.near, &rounded)
        && let Some(scale) = scale_of(span.near.iter().chain(&rounded))
        && gap > SURE * scale
    {
        return true;
    }
    splits_along(&span.hull, &span.hull, &exact)
}

/// Whether every piece, clear of the bounds but for tips, lies outside the region
/// they bound.
fn all_outside(pieces: &[Span], bounds: &[Span], dec: &mut Decider) -> Result<bool, Refusal> {
    for piece in pieces {
        let points = dec.charge_counted(|_| {
            let x = piece.middle()?;
            let mut points = vec![x];
            if matches!(piece.shape, Shape::Straight)
                && piece.ends.iter().any(|end| end.irrational.is_some())
            {
                points.extend(around(&points[0], &slack()));
            }
            let with_near = |x: Flat| {
                let at = near(&x);
                (x, at)
            };
            Some(points.into_iter().map(with_near).collect::<Vec<_>>())
        })?;
        let Some(points) = points else {
            return Ok(false);
        };
        let mut inside = false;
        for span in bounds {
            match dec.charge_counted(|_| crossed(span, &points, DEPTH))? {
                Some(odd) => inside ^= odd,
                None => return Ok(false),
            }
        }
        if inside {
            return Ok(false);
        }
    }
    Ok(true)
}

/// An edge of a wall seen along the axis.
struct Side {
    id: EdgeId,
    /// Its height when it is level.
    level: Option<Rational>,
    /// Heights that a part of it may keep though it is not level.
    partly_level: BTreeSet<Rational>,
    /// Whether it may be level at a height that is not known.
    unsure: bool,
    /// The spot it stands on when it runs along the axis.
    post: Option<Spot>,
    /// Flat points that a part of it may stand on though it does not run along
    /// the axis.
    partly_post: Vec<Flat>,
}

/// A face ruled along the axis.
struct Wall {
    /// A range that holds every height of the face.
    heights: [Rational; 2],
    outline: Vec<Span>,
    /// The corners of a box round the outline.
    bounds: [Flat; 2],
    sides: Vec<Side>,
    edges: Edges,
}

/// A face's edges, with the flat pieces of a level one found when first needed.
struct Edges {
    paths: Vec<PathEdge>,
    /// The flat vertices of closed edges, which keep none in the model.
    seams: Vec<Flat>,
    spans: Vec<OnceCell<Option<Rc<[Span]>>>>,
}

/// The flat pieces of the level edges of one solid along one axis. The two faces of an
/// edge share them.
type Levels = RefCell<BTreeMap<EdgeId, Rc<[Span]>>>;

impl Edges {
    fn new(paths: Vec<PathEdge>, seams: Vec<Flat>) -> Self {
        Self {
            spans: paths.iter().map(|_| OnceCell::new()).collect(),
            paths,
            seams,
        }
    }

    /// The flat pieces of a level edge, both ends tips. `None` when it has none
    /// that are known.
    fn level(&self, at: usize, axis: &Axis, dec: &mut Decider) -> Result<Option<&[Span]>, Refusal> {
        if self.spans[at].get().is_none() {
            let path = &self.paths[at];
            let known = axis.levels.borrow().get(&path.id).cloned();
            let found = match known {
                Some(spans) => Some(spans),
                None => dec
                    .charge_counted(|dec| level_spans(&axis.frame, path, &self.seams, dec))?
                    .map(Rc::from),
            };
            if let Some(spans) = &found {
                axis.levels.borrow_mut().insert(path.id, spans.clone());
            }
            let _ = self.spans[at].set(found);
        }
        Ok(self.spans[at].get().and_then(Option::as_deref))
    }
}

impl Wall {
    fn has(&self, id: EdgeId) -> bool {
        self.sides.iter().any(|side| side.id == id)
    }

    /// Whether every edge that stands on a spot is an edge of the other wall
    /// too.
    fn posts_shared(&self, x: &Spot, other: &Self) -> bool {
        self.sides.iter().all(|side| {
            !side.partly_post.contains(&x.at)
                && (side.post.as_ref() != Some(x) || other.has(side.id))
        })
    }

    /// The outline's tips.
    fn tips(&self) -> Vec<&Spot> {
        self.outline
            .iter()
            .flat_map(|span| {
                (0..2)
                    .filter(|&end| span.tips[end])
                    .map(|end| &span.ends[end])
            })
            .collect()
    }
}

/// A planar face square to the axis.
struct Cap {
    height: Rational,
    /// Whether the face looks along the axis.
    up: bool,
    ids: BTreeSet<EdgeId>,
    edges: Edges,
}

impl Cap {
    /// Every piece of its boundary.
    fn bounds(&self, axis: &Axis, dec: &mut Decider) -> Result<Option<Vec<Span>>, Refusal> {
        let mut bounds = Vec::new();
        for at in 0..self.edges.paths.len() {
            let Some(spans) = self.edges.level(at, axis, dec)? else {
                return Ok(None);
            };
            bounds.extend(spans.iter().cloned());
        }
        Ok(Some(bounds))
    }
}

enum Role {
    Wall(Box<Wall>),
    Cap(Cap),
}

fn rational_point(p: &Point3) -> Option<Vec3> {
    Some([
        p.x.rational_ref()?.clone(),
        p.y.rational_ref()?.clone(),
        p.z.rational_ref()?.clone(),
    ])
}

fn rational_vector(v: &Vector3) -> Option<Vec3> {
    Some([
        v.x.rational_ref()?.clone(),
        v.y.rational_ref()?.clone(),
        v.z.rational_ref()?.clone(),
    ])
}

/// A rational spline with its controls in space.
struct SplinePath {
    degree: usize,
    knots: Vec<Rational>,
    controls: Vec<Vec3>,
    weights: Vec<Rational>,
}

impl SplinePath {
    fn of_curve(curve: &BSplineCurve) -> Option<Self> {
        Some(Self {
            degree: curve.degree(),
            knots: curve.knots().to_vec(),
            controls: curve
                .controls()
                .map(rational_point)
                .collect::<Option<_>>()?,
            weights: curve
                .weights()
                .map(|w| w.rational_ref().cloned())
                .collect::<Option<_>>()?,
        })
    }

    /// The Bezier spans seen along the axis, over part of the domain when one
    /// is given.
    fn spans(
        &self,
        frame: &Frame,
        domain: Option<[&Rational; 2]>,
        tips: bool,
        dec: &Decider,
    ) -> Option<Vec<Span>> {
        let flat = self
            .controls
            .iter()
            .map(|p| {
                let [x, y] = frame.flat(p);
                [x, y, Rational::zero()]
            })
            .collect();
        let curve = RationalSplineCurve::new(
            self.degree,
            self.knots.clone(),
            flat,
            self.weights.clone(),
            dec,
        )
        .ok()?;
        let [from, to] = domain.unwrap_or_else(|| curve.domain());
        let mut knots = vec![from.clone()];
        knots.extend(
            curve
                .knots()
                .iter()
                .filter(|&k| k > from && k < to)
                .cloned(),
        );
        knots.push(to.clone());
        knots.dedup();
        let count = knots.len() - 1;
        let mut spans = Vec::with_capacity(count);
        for (i, pair) in knots.windows(2).enumerate() {
            let piece = curve.extracted([&pair[0], &pair[1]], dec).ok()?;
            let controls = piece
                .controls()
                .iter()
                .zip(piece.weights())
                .map(|([x, y, _], w)| ([x.clone(), y.clone()], w.clone()))
                .collect();
            spans.push(Span::spline(
                controls,
                [tips && i == 0, tips && i + 1 == count],
            )?);
        }
        // A closed curve has no end.
        if spans.first()?.ends[0] == spans.last()?.ends[1] {
            for span in &mut spans {
                span.tips = [false, false];
            }
        }
        Some(spans)
    }
}

/// An edge's curve with rational data.
enum Path {
    Straight,
    Ring(Box<Ring>),
    Spline(SplinePath),
}

struct PathEdge {
    id: EdgeId,
    path: Path,
    /// The ends along the curve's natural direction, none for a ring.
    ends: Option<[End; 2]>,
}

fn path(curve: &GeomCurve) -> Option<Path> {
    let ring = |center: &Point3, normal: &Vector3, first: &Vector3, squares: [&Real; 2]| {
        let normal = rational_vector(normal)?;
        let first = rational_vector(first)?;
        let second = cross(&normal, &first);
        Some(Path::Ring(Box::new(Ring {
            center: rational_point(center)?,
            axes: [
                (first, squares[0].rational_ref()?.clone()),
                (second, squares[1].rational_ref()?.clone()),
            ],
            normal,
        })))
    };
    match curve {
        GeomCurve::Line(_) => Some(Path::Straight),
        GeomCurve::Circle(c) => ring(
            &c.center,
            &c.normal,
            &c.ref_dir,
            [&c.radius_sq, &c.radius_sq],
        ),
        GeomCurve::Ellipse(c) => ring(
            &c.center,
            &c.normal,
            &c.major_dir,
            [&c.major_sq, &c.minor_sq],
        ),
        GeomCurve::BSpline(c) => SplinePath::of_curve(c).map(Path::Spline),
        _ => None,
    }
}

/// The face's edges, when every one is of a kind handled here.
fn path_edges(
    model: &Model,
    face: FaceId,
    frame: &Frame,
    table: &mut Table,
    dec: &mut Decider,
) -> Result<Option<Vec<PathEdge>>, Refusal> {
    let mut edges = Vec::new();
    for &id in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(id) else {
            return Ok(None);
        };
        for &coedge in coedges {
            let id = model.coedge(coedge).edge;
            let edge = model.edge(id);
            let Some(path) = dec.charge_counted(|_| path(model.geom().curve(edge.curve)))? else {
                return Ok(None);
            };
            let ends = match (edge.start, edge.end) {
                (Some(a), Some(b)) if edge.sense == Sense::Same => Some([a, b]),
                (Some(a), Some(b)) => Some([b, a]),
                (None, None) if matches!(path, Path::Ring(_)) => None,
                _ => return Ok(None),
            };
            let ends = match ends {
                None => None,
                Some(vertices) => {
                    let mut found = Vec::with_capacity(2);
                    for vertex in vertices {
                        if !table.ends.contains_key(&vertex) {
                            let point = model.geom().position(model.vertex(vertex).point);
                            let end = End::new(&point, frame, table, dec)?;
                            table.ends.insert(vertex, end);
                        }
                        let Some(end) = table.ends[&vertex].clone() else {
                            return Ok(None);
                        };
                        if !end.exact && matches!(path, Path::Spline(_)) {
                            return Ok(None);
                        }
                        found.push(end);
                    }
                    let Ok(ends) = <[End; 2]>::try_from(found) else {
                        return Ok(None);
                    };
                    Some(ends)
                }
            };
            edges.push(PathEdge { id, path, ends });
        }
    }
    Ok((!edges.is_empty()).then_some(edges))
}

/// A rational point of a conic relative to its centre: one of the given points,
/// or the end of a semi-axis of rational length.
fn base_point(
    center: &Flat,
    q: &[Rational; 3],
    points: &[Flat],
    axes: &[(Flat, Rational)],
) -> Option<Flat> {
    let conic = Conic {
        center: center.clone(),
        q: q.clone(),
        base: center.clone(),
    };
    if let Some(p) = points.iter().find(|p| conic.holds(p)) {
        return Some(flat_sub(p, center));
    }
    axes.iter()
        .find_map(|(axis, ratio)| Some(flat_scale(axis, &rational_sqrt(ratio)?)))
}

/// The pieces of a counter-clockwise arc of a conic, or of all of it.
fn arc_spans(conic: &Rc<Conic>, ends: Option<[Spot; 2]>) -> Option<Vec<Span>> {
    let open = ends.is_some();
    let [from, to] = ends.unwrap_or_else(|| {
        let p = Spot::exact(flat_add(&conic.center, &conic.base));
        [p.clone(), p]
    });
    if open && from == to {
        return None;
    }
    let (p, q) = (conic.reach(&from, false)?, conic.reach(&to, true)?);
    let (y, z) = (flat_sub(&p, &conic.center), flat_sub(&q, &conic.center));
    if open && (from.irrational.is_some() || to.irrational.is_some()) {
        // The points past the ends must not have passed each other round the
        // back.
        let center = Spot::exact(conic.center.clone());
        let mirrored = Spot {
            at: flat_sub(&flat_scale(&conic.center, &Rational::from_i64(2)), &to.at),
            irrational: to.irrational,
        };
        let back = turn_at(&mirrored, &center, &from);
        let opposite = conic.form(&y, &z).sign() == Sign::Negative;
        if !opposite
            && (back.is_none() || back == Some(Sign::Positive) && turn(&z, &y) != Sign::Positive)
        {
            return None;
        }
    }
    let mut cuts = vec![(from.clone(), p.clone())];
    let little = Rational::from_ratio(-1, 8).expect("nonzero");
    let short = open && turn(&y, &z) == Sign::Positive && conic.form(&y, &z) >= little;
    if !short {
        // Quarter turns from the start, as many as the arc holds.
        let ahead = conic.ahead(&y);
        let start = near(&y);
        let width = libm::hypot(start[0], start[1]);
        let quarters = [
            conic.point_near(ahead, width)?,
            flat_sub(&conic.center, &y),
            conic.point_near(ahead.map(|v| -v), width)?,
        ];
        for x in quarters {
            let spot = Spot::exact(x.clone());
            // Between the real ends, so that no piece runs backwards.
            if !open || turn_at(&from, &spot, &to) == Some(Sign::Positive) {
                cuts.push((spot, x));
            }
        }
    }
    cuts.push((to.clone(), q));
    let count = cuts.len() - 1;
    cuts.windows(2)
        .enumerate()
        .map(|(i, pair)| {
            Span::arc(
                conic,
                pair[0].clone(),
                pair[1].clone(),
                [open && i == 0, open && i + 1 == count],
            )
        })
        .collect()
}

/// A ring edge that is not seen edge-on, as a flat conic.
fn flat_ring(frame: &Frame, ring: &Ring, points: &[Flat]) -> Option<Rc<Conic>> {
    if !is_zero(&cross(&ring.normal, &frame.axis)) {
        return None;
    }
    let mut q = [Rational::zero(), Rational::zero(), Rational::zero()];
    for (axis, squared) in &ring.axes {
        let scale = &dot(axis, axis) * squared;
        let (x, y) = (dot(axis, &frame.basis[0]), dot(axis, &frame.basis[1]));
        for (sum, term) in q.iter_mut().zip([&x * &x, &x * &y, &y * &y]) {
            *sum = &*sum + &(&term / &scale);
        }
    }
    let center = frame.flat(&ring.center);
    let axes = ring
        .axes
        .each_ref()
        .map(|(axis, squared)| (frame.flat(axis), squared / &dot(axis, axis)));
    let base = base_point(&center, &q, points, &axes)?;
    Some(Rc::new(Conic { center, q, base }))
}

/// A level edge's flat pieces, with both ends tips.
fn level_spans(frame: &Frame, edge: &PathEdge, seams: &[Flat], dec: &Decider) -> Option<Vec<Span>> {
    let ends = edge
        .ends
        .as_ref()
        .map(|ends| ends.each_ref().map(|end| end.spot.clone()));
    match &edge.path {
        Path::Straight => {
            let [p, q] = ends?;
            (p != q).then(|| vec![Span::straight(p, q, [true, true])])
        }
        Path::Ring(ring) => {
            let points: Vec<Flat> = ends
                .iter()
                .flatten()
                .filter(|spot| spot.irrational.is_none())
                .map(|spot| spot.at.clone())
                .chain(seams.iter().cloned())
                .collect();
            let conic = flat_ring(frame, ring, &points)?;
            let ends = ends.map(|[p, q]| {
                if dot(&ring.normal, &frame.axis).sign() == Sign::Positive {
                    [p, q]
                } else {
                    [q, p]
                }
            });
            arc_spans(&conic, ends)
        }
        // An edge may use only part of its curve, between two points inside
        // it. Its pieces are known only when it uses the whole curve: from the
        // curve's first point to its last, or round a closed curve from one
        // vertex back to it.
        Path::Spline(path) => {
            let spans = path.spans(frame, None, true, dec)?;
            let [p, q] = ends?;
            let (first, last) = (&spans.first()?.ends[0], &spans.last()?.ends[1]);
            let whole = (*first == p && *last == q) || (p == q && first == last);
            whole.then_some(spans)
        }
    }
}

fn include(range: &mut Option<[Rational; 2]>, [low, high]: [Rational; 2]) {
    *range = Some(match range.take() {
        None => [low, high],
        Some([a, b]) => [a.min(low), b.max(high)],
    });
}

/// A range that holds every height of an edge.
fn edge_heights(edge: &PathEdge, frame: &Frame) -> Option<[Rational; 2]> {
    let mut range = None;
    if let Path::Ring(ring) = &edge.path {
        let ends = edge.ends.as_ref().map(|ends| ends.each_ref());
        for value in ring.beyond_ends(ends, &frame.axis).into_iter().flatten() {
            include(&mut range, [value.clone(), value]);
        }
        if is_zero(&cross(&ring.normal, &frame.axis)) {
            return range;
        }
    }
    for end in edge.ends.iter().flatten() {
        include(&mut range, end.height.clone());
    }
    if let Path::Spline(path) = &edge.path {
        for p in &path.controls {
            let height = frame.height(p);
            include(&mut range, [height.clone(), height]);
        }
    }
    range
}

/// Values that more than one but not all of a spline's controls share.
fn partly<T: Ord + Clone>(values: Vec<T>) -> Vec<T> {
    let mut counts: BTreeMap<&T, usize> = BTreeMap::new();
    for value in &values {
        *counts.entry(value).or_default() += 1;
    }
    counts
        .into_iter()
        .filter(|(_, count)| *count > 1 && *count < values.len())
        .map(|(value, _)| value.clone())
        .collect()
}

fn side(frame: &Frame, edge: &PathEdge) -> Side {
    let mut side = Side {
        id: edge.id,
        level: None,
        partly_level: BTreeSet::new(),
        unsure: false,
        post: None,
        partly_post: Vec::new(),
    };
    match &edge.path {
        Path::Straight => {
            let Some([a, b]) = &edge.ends else {
                return side;
            };
            let ([a_low, a_high], [b_low, b_high]) = (&a.height, &b.height);
            if a_low == a_high && b_low == b_high {
                side.level = (a_low == b_low).then(|| a_low.clone());
            } else {
                side.unsure = a_low <= b_high && b_low <= a_high;
            }
            if a.spot == b.spot {
                side.post = Some(a.spot.clone());
            }
        }
        Path::Ring(ring) => {
            if is_zero(&cross(&ring.normal, &frame.axis)) {
                side.level = Some(frame.height(&ring.center));
            }
        }
        Path::Spline(path) => {
            let heights: Vec<_> = path.controls.iter().map(|p| frame.height(p)).collect();
            if heights.iter().all(|h| *h == heights[0]) {
                side.level = Some(heights[0].clone());
            }
            side.partly_level = partly(heights).into_iter().collect();
            let flats: Vec<_> = path.controls.iter().map(|p| frame.flat(p)).collect();
            if flats.iter().all(|p| *p == flats[0]) {
                side.post = Some(Spot::exact(flats[0].clone()));
            }
            side.partly_post = partly(flats);
        }
    }
    side
}

/// The part of a line that a planar wall covers.
fn straight_outline(
    frame: &Frame,
    origin: &Vec3,
    normal: &Vec3,
    edges: &[PathEdge],
) -> Option<Vec<Span>> {
    let along = frame.flat(&cross(&frame.axis, normal));
    let which = usize::from(along[1].abs() > along[0].abs());
    let coordinate = frame.coordinate(which);
    let anchor = frame.flat(origin);
    let at = |value: Rational| {
        let step = &(&value - &anchor[which]) / &along[which];
        let mut p = flat_add(&anchor, &flat_scale(&along, &step));
        p[which] = value;
        Spot::exact(p)
    };
    // Each candidate for an end, with the range its coordinate lies in.
    let mut spots: Vec<([Rational; 2], Spot)> = Vec::new();
    for edge in edges {
        for end in edge.ends.iter().flatten() {
            let value = &end.spot.at[which];
            let doubt = if end.exact { Rational::zero() } else { slack() };
            spots.push(([value - &doubt, value + &doubt], end.spot.clone()));
        }
        let beyond = match &edge.path {
            Path::Straight => continue,
            Path::Ring(ring) => {
                let ends = edge.ends.as_ref().map(|ends| ends.each_ref());
                ring.beyond_ends(ends, &coordinate)
                    .into_iter()
                    .flatten()
                    .collect()
            }
            Path::Spline(path) => path
                .controls
                .iter()
                .map(|p| dot(p, &coordinate))
                .collect::<Vec<_>>(),
        };
        spots.extend(
            beyond
                .into_iter()
                .map(|value| ([value.clone(), value.clone()], at(value))),
        );
    }
    let low = spots.iter().min_by(|a, b| a.0[0].cmp(&b.0[0]))?;
    let high = spots.iter().max_by(|a, b| a.0[1].cmp(&b.0[1]))?;
    // An end that is not told apart from another is taken as the outer value.
    let low = if spots
        .iter()
        .all(|(r, spot)| *spot == low.1 || r[0] > low.0[1])
    {
        low.1.clone()
    } else {
        at(low.0[0].clone())
    };
    let high = if spots
        .iter()
        .all(|(r, spot)| *spot == high.1 || r[1] < high.0[0])
    {
        high.1.clone()
    } else {
        at(high.0[1].clone())
    };
    (low != high).then(|| vec![Span::straight(low, high, [true, true])])
}

/// The part of a circle that a cylindrical wall covers: every ruling of the face
/// ends on its boundary, so the edges cover it.
fn round_outline(
    frame: &Frame,
    origin: &Vec3,
    reference: &Vec3,
    radius_sq: &Rational,
    edges: &[PathEdge],
    seams: &[Flat],
) -> Option<Vec<Span>> {
    let [e, f] = &frame.basis;
    let q = [dot(e, e), dot(e, f), dot(f, f)].map(|c| &c / radius_sq);
    let center = frame.flat(origin);
    let mut arcs: Vec<[Spot; 2]> = Vec::new();
    let mut whole = false;
    for edge in edges {
        match (&edge.path, &edge.ends) {
            (Path::Straight, Some([a, b])) => {
                if a.spot != b.spot {
                    return None;
                }
            }
            (Path::Ring(ring), ends) => {
                let facing = dot(&ring.normal, &frame.axis).sign();
                match (facing, ends) {
                    (Sign::Zero, _) => return None,
                    (_, None) => whole = true,
                    (_, Some([a, b])) => {
                        let (p, q) = (a.spot.clone(), b.spot.clone());
                        arcs.push(if facing == Sign::Positive {
                            [p, q]
                        } else {
                            [q, p]
                        });
                    }
                }
            }
            _ => return None,
        }
    }
    let points: Vec<Flat> = arcs
        .iter()
        .flatten()
        .filter(|spot| spot.irrational.is_none())
        .map(|spot| spot.at.clone())
        .chain(seams.iter().cloned())
        .collect();
    let axes = [(
        frame.flat(reference),
        radius_sq / &dot(reference, reference),
    )];
    let base = base_point(&center, &q, &points, &axes)?;
    let conic = Rc::new(Conic { center, q, base });
    if arcs.iter().any(|[p, q]| p == q) {
        return None;
    }
    // The arcs' starts that no other arc runs over, and the same for ends.
    let bare = |end: usize| {
        let mut found: Vec<&Spot> = Vec::new();
        for arc in &arcs {
            let x = &arc[end];
            let mut covered = false;
            for [p, q] in &arcs {
                covered |=
                    x == [q, p][end] || (x != p && x != q && turn_at(p, x, q)? == Sign::Positive);
            }
            if !covered && !found.contains(&x) {
                found.push(x);
            }
        }
        Some(found)
    };
    let ends = match (&bare(0)?[..], &bare(1)?[..]) {
        _ if whole => None,
        ([], []) if !arcs.is_empty() => None,
        ([p], [q]) => Some([(*p).clone(), (*q).clone()]),
        _ => return None,
    };
    arc_spans(&conic, ends)
}

/// The direction a spline surface is ruled along, from its two rows of
/// controls across a straight parameter.
fn ruling(carrier: &BSplineSurface) -> Option<Vec3> {
    let count = carrier.control_count();
    let axis = (0..2).find(|&axis| carrier.degrees()[axis] == 1 && count[axis] == 2)?;
    let across = if axis == 0 { count[1] } else { 1 };
    let controls = carrier.controls();
    let (a, b) = (
        rational_point(&controls[0])?,
        rational_point(&controls[across])?,
    );
    let direction = crate::exact::sub(&b, &a);
    (!is_zero(&direction)).then_some(direction)
}

fn support(surface: &GeomSurface) -> Option<&BSplineSurface> {
    match surface {
        // The other kinds stand for a surface near their carrier.
        GeomSurface::BSpline(
            support @ (SplineSupport::RationalPatch(_)
            | SplineSupport::BezierExtrusion(_)
            | SplineSupport::RationalAtlas(_)),
        ) => Some(support.carrier()),
        _ => None,
    }
}

/// The curve an extruded spline face runs along. It covers the whole carrier,
/// or the whole finite patch, which holds the face.
fn spline_outline(frame: &Frame, surface: &GeomSurface, dec: &Decider) -> Option<Vec<Span>> {
    let carrier = support(surface)?;
    let count = carrier.control_count();
    let controls: Vec<Vec3> = carrier
        .controls()
        .iter()
        .map(rational_point)
        .collect::<Option<_>>()?;
    let weights: Vec<&Rational> = carrier
        .weights()
        .iter()
        .map(|w| w.rational_ref())
        .collect::<Option<_>>()?;
    for axis in 0..2 {
        let (rows, columns) = (count[axis], count[1 - axis]);
        let at = |row: usize, column: usize| {
            if axis == 0 {
                row * count[1] + column
            } else {
                column * count[1] + row
            }
        };
        // Every row looks the same along the axis, with weights in proportion.
        let ruled = (1..rows).all(|row| {
            (0..columns).all(|column| {
                let (a, b) = (at(0, column), at(row, column));
                frame.flat(&controls[a]) == frame.flat(&controls[b])
                    && weights[a] * weights[at(row, 0)] == weights[b] * weights[at(0, 0)]
            })
        });
        if !ruled {
            continue;
        }
        let path = SplinePath {
            degree: carrier.degrees()[1 - axis],
            knots: carrier.knots()[1 - axis].to_vec(),
            controls: (0..columns).map(|c| controls[at(0, c)].clone()).collect(),
            weights: (0..columns).map(|c| weights[at(0, c)].clone()).collect(),
        };
        let domain = match surface {
            GeomSurface::BSpline(SplineSupport::RationalPatch(patch)) => {
                Some(patch.domain()[1 - axis].each_ref())
            }
            _ => None,
        };
        return path.spans(frame, domain, true, dec);
    }
    None
}

fn role(
    model: &Model,
    face: FaceId,
    written: &Face,
    edges: Vec<PathEdge>,
    frame: &Frame,
    dec: &Decider,
) -> Option<Role> {
    // A closed edge keeps no vertex in the model.
    let seams: Vec<Flat> = written
        .loops
        .iter()
        .flat_map(|bound| &bound.edges)
        .filter(|e| e.start.point == e.end.point)
        .map(|e| frame.flat(&e.start.point))
        .collect();
    let surface = model.geom().surface(model.face(face).surface);
    let outline = match surface {
        GeomSurface::Plane(plane) => {
            let normal = rational_vector(&plane.normal)?;
            let origin = rational_point(&plane.origin)?;
            if is_zero(&cross(&normal, &frame.axis)) {
                let along = dot(&normal, &frame.axis).sign() == Sign::Positive;
                return Some(Role::Cap(Cap {
                    height: frame.height(&origin),
                    up: along == (model.face(face).sense == Sense::Same),
                    ids: edges.iter().map(|edge| edge.id).collect(),
                    edges: Edges::new(edges, seams),
                }));
            }
            if !dot(&normal, &frame.axis).is_zero() {
                return None;
            }
            straight_outline(frame, &origin, &normal, &edges)?
        }
        GeomSurface::Cylinder(cylinder) => {
            if !is_zero(&cross(&rational_vector(&cylinder.axis)?, &frame.axis)) {
                return None;
            }
            round_outline(
                frame,
                &rational_point(&cylinder.origin)?,
                &rational_vector(&cylinder.ref_dir)?,
                cylinder.radius_sq.rational_ref()?,
                &edges,
                &seams,
            )?
        }
        GeomSurface::BSpline(_) => spline_outline(frame, surface, dec)?,
        _ => return None,
    };
    let mut heights = None;
    for edge in &edges {
        include(&mut heights, edge_heights(edge, frame)?);
    }
    Some(Role::Wall(Box::new(Wall {
        heights: heights?,
        bounds: bounds_of(outline.iter().flat_map(|span| [&span.low, &span.high]))?,
        outline,
        sides: edges.iter().map(|edge| side(frame, edge)).collect(),
        edges: Edges::new(edges, seams),
    })))
}

fn walls_apart(a: &Wall, b: &Wall, table: &Table, dec: &mut Decider) -> Result<bool, Refusal> {
    if a.heights[1] <= b.heights[0] || b.heights[1] <= a.heights[0] {
        return Ok(true);
    }
    let ([a_low, a_high], [b_low, b_high]) = (&a.bounds, &b.bounds);
    if (0..2).any(|c| a_high[c] < b_low[c] || b_high[c] < a_low[c]) {
        return Ok(true);
    }
    let (mut first, mut second) = (a.outline.clone(), b.outline.clone());
    for (from, to, spans) in [(a, b, &mut second), (b, a, &mut first)] {
        for x in from.tips() {
            if from.posts_shared(x, to) {
                mark(spans, x, table, dec)?;
            }
        }
    }
    all_clear(&first, &second, dec)
}

/// Makes the points where only single points can be common tips of both.
fn meet_in_points(
    pieces: &mut Vec<Span>,
    bounds: &mut Vec<Span>,
    table: &Table,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let ends = |spans: &[Span]| -> Vec<Spot> {
        let mut found: Vec<Spot> = Vec::new();
        for span in spans {
            for end in 0..2 {
                if span.tips[end] && !found.contains(&span.ends[end]) {
                    found.push(span.ends[end].clone());
                }
            }
        }
        found
    };
    let (from_pieces, from_bounds) = (ends(pieces), ends(bounds));
    for x in &from_bounds {
        mark(pieces, x, table, dec)?;
    }
    for x in &from_pieces {
        mark(bounds, x, table, dec)?;
    }
    Ok(())
}

fn wall_cap_apart(wall: &Wall, cap: &Cap, axis: &Axis, dec: &mut Decider) -> Result<bool, Refusal> {
    let table = &axis.table;
    let [low, high] = &wall.heights;
    if cap.height < *low || cap.height > *high {
        return Ok(true);
    }
    let extreme = cap.height == *low || cap.height == *high;
    // At its extreme height the wall has only level edges and points.
    if extreme
        && wall
            .sides
            .iter()
            .any(|side| side.unsure || side.partly_level.contains(&cap.height))
    {
        return Ok(false);
    }
    let mut pieces = Vec::new();
    let mut shared: Vec<&Span> = Vec::new();
    for (at, side) in wall.sides.iter().enumerate() {
        if side.level.as_ref() != Some(&cap.height) || extreme && cap.ids.contains(&side.id) {
            continue;
        }
        let spans = wall.edges.level(at, axis, dec)?;
        if extreme {
            let Some(spans) = spans else {
                return Ok(false);
            };
            pieces.extend(spans.iter().cloned());
        } else if cap.ids.contains(&side.id) {
            shared.extend(spans.unwrap_or_default());
        }
    }
    if !extreme {
        pieces.extend(wall.outline.iter().cloned());
        for x in shared.iter().flat_map(|span| &span.ends) {
            mark(&mut pieces, x, table, dec)?;
            // Without a cut there, a piece may run on past the shared edge.
            if !pieces.iter().any(|piece| piece.ends.contains(x)) {
                return Ok(false);
            }
        }
        let mut open = Vec::with_capacity(pieces.len());
        for piece in pieces {
            if !covered(&piece, &shared, table, dec)? {
                open.push(piece);
            }
        }
        pieces = open;
    }
    if pieces.is_empty() {
        return Ok(true);
    }
    let Some(mut bounds) = cap.bounds(axis, dec)? else {
        return Ok(false);
    };
    meet_in_points(&mut pieces, &mut bounds, table, dec)?;
    Ok(all_clear(&pieces, &bounds, dec)? && all_outside(&pieces, &bounds, dec)?)
}

/// Whether a piece of a wall's outline, cut where the wall's level edges end,
/// runs under one of them.
fn covered(
    piece: &Span,
    edges: &[&Span],
    table: &Table,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    // Straight pieces of one line with the same ends are the same.
    if edges.is_empty() {
        return Ok(false);
    }
    if matches!(piece.shape, Shape::Straight) {
        return Ok(edges.iter().any(|edge| {
            matches!(edge.shape, Shape::Straight)
                && piece.ends.iter().all(|end| edge.ends.contains(end))
        }));
    }
    let Some(x) = dec.charge_counted(|_| piece.middle())? else {
        return Ok(false);
    };
    let x = Spot::exact(x);
    for edge in edges {
        if edge.ends.contains(&x) || edge.holds_inside(&x, table, dec)? {
            return Ok(true);
        }
    }
    Ok(false)
}

fn caps_apart(a: &Cap, b: &Cap, axis: &Axis, dec: &mut Decider) -> Result<bool, Refusal> {
    // Caps that look at each other in one plane touch without crossing.
    if a.height != b.height || a.up != b.up {
        return Ok(true);
    }
    if !a.ids.is_disjoint(&b.ids) {
        return Ok(false);
    }
    let Some(mut first) = a.bounds(axis, dec)? else {
        return Ok(false);
    };
    let Some(mut second) = b.bounds(axis, dec)? else {
        return Ok(false);
    };
    if first.len().saturating_mul(second.len()) > PAIRS {
        return Ok(false);
    }
    meet_in_points(&mut first, &mut second, &axis.table, dec)?;
    // With no piece of either boundary inside the other region, the regions
    // are nested or apart, and nested ones have a boundary piece inside.
    Ok(all_clear(&first, &second, dec)?
        && all_outside(&second, &first, dec)?
        && all_outside(&first, &second, dec)?)
}

/// What the faces of one solid are along one axis, each found once.
struct Axis {
    frame: Frame,
    table: Table,
    levels: Levels,
    roles: BTreeMap<usize, Option<Rc<Role>>>,
}

impl Axis {
    fn role(
        &mut self,
        model: &Model,
        written: &Face,
        (at, face): (usize, FaceId),
        dec: &mut Decider,
    ) -> Result<Option<Rc<Role>>, Refusal> {
        if let Some(known) = self.roles.get(&at) {
            return Ok(known.clone());
        }
        let edges = path_edges(model, face, &self.frame, &mut self.table, dec)?;
        let made = match edges {
            None => None,
            Some(edges) => dec
                .charge_counted(|dec| role(model, face, written, edges, &self.frame, dec))?
                .map(Rc::new),
        };
        self.roles.insert(at, made.clone());
        Ok(made)
    }
}

/// The axes of one solid's faces.
#[derive(Default)]
pub(crate) struct Prisms {
    axes: Vec<Axis>,
    /// The place of each axis in `axes`, by its direction. A faceted solid has
    /// a new direction for almost every pair of faces, so no search of the list.
    places: BTreeMap<Vec3, usize>,
}

impl Prisms {
    /// The place of an axis, one for all vectors along it.
    fn axis(&mut self, along: &Vec3) -> Option<usize> {
        // Every vector along one line gives the same key, whichever way it points.
        let lead = along.iter().find(|c| !c.is_zero())?;
        let key: Vec3 = std::array::from_fn(|i| &along[i] / lead);
        if let Some(&at) = self.places.get(&key) {
            return Some(at);
        }
        self.axes.push(Axis {
            frame: Frame::new(along)?,
            table: Table::default(),
            levels: Levels::default(),
            roles: BTreeMap::new(),
        });
        let at = self.axes.len() - 1;
        self.places.insert(key, at);
        Some(at)
    }

    /// Whether two faces are proved to have interiors that do not meet.
    /// `Ok(false)` proves nothing.
    pub(crate) fn apart(
        &mut self,
        model: &Model,
        faces: &[Face],
        ids: &[FaceId],
        pair: [usize; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let surfaces = pair.map(|at| model.geom().surface(model.face(ids[at]).surface));
        let sizes = pair.map(|at| faces[at].loops.iter().map(|bound| bound.edges.len()).sum());
        let Some(axes) = dec.charge_counted(|_| pair_axes(surfaces, sizes))? else {
            return Ok(false);
        };
        for along in &axes {
            let Some(at) = dec.charge_counted(|_| self.axis(along))? else {
                continue;
            };
            let axis = &mut self.axes[at];
            let [i, j] = pair;
            let Some(a) = axis.role(model, &faces[i], (i, ids[i]), dec)? else {
                continue;
            };
            let Some(b) = axis.role(model, &faces[j], (j, ids[j]), dec)? else {
                continue;
            };
            let proved = match (&*a, &*b) {
                (Role::Wall(a), Role::Wall(b)) => walls_apart(a, b, &axis.table, dec)?,
                (Role::Wall(wall), Role::Cap(cap)) | (Role::Cap(cap), Role::Wall(wall)) => {
                    wall_cap_apart(wall, cap, axis, dec)?
                }
                (Role::Cap(a), Role::Cap(b)) => caps_apart(a, b, axis, dec)?,
            };
            if proved {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// The axes along which two faces may both be walls or caps, given how many
/// edges each has.
fn pair_axes(surfaces: [&GeomSurface; 2], sizes: [usize; 2]) -> Option<Vec<Vec3>> {
    let mut axes = Vec::new();
    let mut normals = Vec::new();
    for surface in surfaces {
        match surface {
            GeomSurface::Plane(plane) => normals.push(rational_vector(&plane.normal)?),
            GeomSurface::Cylinder(cylinder) => axes.push(rational_vector(&cylinder.axis)?),
            _ => axes.push(support(surface).and_then(ruling)?),
        }
    }
    match (&axes[..], &normals[..]) {
        ([a, b], _) => {
            if !is_zero(&cross(a, b)) {
                return None;
            }
            axes.truncate(1);
        }
        ([axis], [normal]) => {
            if !dot(axis, normal).is_zero() && !is_zero(&cross(axis, normal)) {
                return None;
            }
        }
        (_, [m, n]) => {
            // Each plane may be a cap, the one with more edges sooner, since a wall
            // needs all its edges; otherwise both are walls along the line where
            // they meet.
            let line = cross(m, n);
            if is_zero(&line) {
                axes.push(m.clone());
            } else {
                if dot(m, n).is_zero() {
                    let (first, second) = if sizes[0] >= sizes[1] { (m, n) } else { (n, m) };
                    axes.extend([first.clone(), second.clone()]);
                }
                axes.push(line);
            }
        }
        _ => return None,
    }
    Some(axes)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn n(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    #[test]
    fn an_axis_is_looked_up_not_searched_for() {
        // Eight times the directions, each asked for twice, one way round and
        // the other: a search of the axes so far would cost 64 times as much.
        let work = |count: i64| {
            let (mut prisms, mut dec) = (Prisms::default(), Decider::default());
            let (_, work) = catallax_numbers::with_operation_budget(u64::MAX, || {
                for k in 0..count {
                    for way in [1, -1] {
                        let along = [1, k, k * k].map(|c| Rational::from_i64(way * c));
                        let at = dec.charge_counted(|_| prisms.axis(&along)).unwrap();
                        assert_eq!(at, Some(k as usize));
                    }
                }
            });
            work.used
        };
        let (few, many) = (work(64), work(512));
        assert!(few > 0 && many < 20 * few, "{few} {many}");
    }

    fn at(x: &str, y: &str) -> Flat {
        [n(x), n(y)]
    }

    /// An ellipse with the given semi-axes along x and y.
    fn conic(center: Flat, a: &str, b: &str) -> Rc<Conic> {
        let (a, b) = (n(a), n(b));
        Rc::new(Conic {
            center,
            q: [
                (&a * &a).recip().unwrap(),
                Rational::zero(),
                (&b * &b).recip().unwrap(),
            ],
            base: [a, Rational::zero()],
        })
    }

    fn whole(conic: &Rc<Conic>) -> Vec<Span> {
        arc_spans(conic, None).unwrap()
    }

    fn line(p: Flat, q: Flat) -> Vec<Span> {
        vec![Span::straight(Spot::exact(p), Spot::exact(q), [true, true])]
    }

    fn proved(a: &[Span], b: &[Span]) -> bool {
        let mut dec = Decider::default();
        let proved = all_clear(a, b, &mut dec).unwrap();
        assert_eq!(all_clear(b, a, &mut dec).unwrap(), proved);
        proved
    }

    /// Each pair misses by a picometre and, moved by two, crosses by one.
    #[test]
    fn curves_that_miss_by_a_hair_are_clear_and_ones_that_cross_are_not() {
        let hair = n("0.000000001");
        let round = whole(&conic(at("0", "0"), "3", "3"));
        let oval = whole(&conic(at("0", "0"), "3", "2"));
        // The parabola y = x^2 from (-1, 1) to (1, 1).
        let bent = vec![
            Span::spline(
                [("-1", "1"), ("0", "-1"), ("1", "1")]
                    .map(|(x, y)| (at(x, y), Rational::one()))
                    .to_vec(),
                [true, true],
            )
            .unwrap(),
        ];
        type Curve = Box<dyn Fn(&Rational) -> Vec<Span>>;
        let upright = |x: &'static str, side: i64| -> Curve {
            Box::new(move |gap| {
                let x = &n(x) + &(gap * &Rational::from_i64(side));
                line([x.clone(), n("-7")], [x, n("5")])
            })
        };
        let ring = |x: &'static str, y: &'static str, r: &'static str, move_y: bool, side: i64| {
            let curve: Curve = Box::new(move |gap| {
                let mut center = at(x, y);
                let slot = usize::from(move_y);
                center[slot] = &center[slot] + &(gap * &Rational::from_i64(side));
                whole(&conic(center, r, r))
            });
            curve
        };
        let cases: Vec<(&str, &Vec<Span>, Curve)> = vec![
            ("a line right of a circle", &round, upright("3", 1)),
            ("a line left of a circle", &round, upright("-3", -1)),
            ("a line right of an ellipse", &oval, upright("3", 1)),
            (
                "a circle beside a circle",
                &round,
                ring("5", "0", "2", false, 1),
            ),
            (
                "a circle inside a circle",
                &round,
                ring("1", "0", "2", false, -1),
            ),
            (
                "a circle above an ellipse",
                &oval,
                ring("0", "3", "1", true, 1),
            ),
            (
                "a circle under an ellipse",
                &oval,
                ring("0", "-3", "1", true, -1),
            ),
            (
                "a circle in a parabola",
                &bent,
                ring("0", "0.25", "0.25", true, 1),
            ),
            (
                "a line under a parabola",
                &bent,
                Box::new(|gap| line([n("-2"), -gap], [n("3"), -gap])),
            ),
        ];
        for (name, curve, other) in &cases {
            assert!(proved(curve, &other(&hair)), "{name} misses");
            assert!(!proved(curve, &other(&-&hair)), "{name} crosses");
            assert!(!proved(curve, &other(&Rational::zero())), "{name} touches");
        }
    }

    /// A chord from a corner it shares with an arc stops a hair short of the arc
    /// or passes it. The other way round the circle it is the same chord.
    #[test]
    fn pieces_that_share_a_corner_are_clear_until_they_meet_again() {
        let circle = conic(at("0", "0"), "5", "5");
        for y in ["4", "-4"] {
            let (p, q) = (Spot::exact(at("5", "0")), Spot::exact(at("-5", "0")));
            let ends = if y == "4" { [p, q] } else { [q, p] };
            let arc = arc_spans(&circle, Some(ends)).unwrap();
            let chord = |reach: &str| {
                let k = n(reach);
                line(at("5", "0"), [&n("3") * &k, &n(y) * &k])
            };
            assert!(proved(&arc, &chord("0.999999999999")));
            assert!(!proved(&arc, &chord("1.000000000001")));
            // A side that leaves along the tangent, away from the arc and with
            // it.
            let away = if y == "4" { "-3" } else { "3" };
            assert!(proved(&arc, &line(at("5", "0"), at("5", away))));
        }
        // Two halves of one circle share both ends; a corner that is no end of
        // the other outline proves nothing.
        let (p, q) = (Spot::exact(at("5", "0")), Spot::exact(at("-5", "0")));
        let upper = arc_spans(&circle, Some([p.clone(), q.clone()])).unwrap();
        let lower = arc_spans(&circle, Some([q, p])).unwrap();
        assert!(proved(&upper, &lower));
        assert!(!proved(&upper, &upper));
        assert!(!proved(&whole(&circle), &line(at("5", "0"), at("9", "0"))));
    }

    /// Unit circles about (0, 0) and (1, 0) meet at (1/2, +-sqrt(3)/2).
    #[test]
    fn arcs_between_irrational_corners_meet_only_there() {
        let (left, right) = (conic(at("0", "0"), "1", "1"), conic(at("1", "0"), "1", "1"));
        let mut table = Table::default();
        let mut dec = Decider::default();
        let mut spot = |y: Real| {
            let x = Real::from(half());
            table.spot([x, y], &mut dec).unwrap().unwrap()
        };
        let root = Real::from(n("0.75")).sqrt();
        let top = spot(root.clone());
        let bottom = spot(-&root);
        // The same point written another way is the same spot.
        assert_eq!(spot(&Real::from_i64(3).sqrt() * &Real::from(half())), top);
        assert_ne!(top, bottom);
        let arc = |conic: &Rc<Conic>, p: &Spot, q: &Spot| {
            arc_spans(conic, Some([p.clone(), q.clone()])).unwrap()
        };
        let outer = arc(&left, &top, &bottom);
        assert!(proved(&outer, &arc(&right, &bottom, &top)));
        assert!(proved(&outer, &arc(&right, &top, &bottom)));
        assert!(!proved(&outer, &whole(&right)));
        // The chord between the corners, and a line that runs on past one.
        let chord = vec![Span::straight(top.clone(), bottom.clone(), [true, true])];
        assert!(proved(&outer, &chord));
        let on = vec![Span::straight(
            top.clone(),
            Spot::exact(at("-2", "0.5")),
            [true, true],
        )];
        assert!(!proved(&outer, &on));
        // A whole circle cut at both corners meets the other's arc only there.
        let mut cut = whole(&right);
        for corner in [&top, &bottom] {
            mark(&mut cut, corner, &table, &mut dec).unwrap();
        }
        assert!(proved(&outer, &cut));
    }

    /// Two arcs end at irrational corners a picoradian apart or closer, inside
    /// the run that each arc's hull makes past its end.
    #[test]
    fn a_gap_between_two_irrational_corners_is_not_covered() {
        let circle = conic(at("0", "0"), "1", "1");
        for past in ["0.000000000001", "0.000000000000001"] {
            let mut table = Table::default();
            let mut dec = Decider::default();
            let mut corner = |x: Rational| {
                let y = Real::from(&Rational::one() - &(&x * &x)).sqrt();
                table.spot([Real::from(x), y], &mut dec).unwrap().unwrap()
            };
            let first = corner(half());
            let second = corner(&half() - &n(past));
            let arc =
                |p: &Spot, q: &Spot| arc_spans(&circle, Some([p.clone(), q.clone()])).unwrap();
            let edges = [
                arc(&Spot::exact(at("1", "0")), &first),
                arc(&second, &Spot::exact(at("-1", "0"))),
            ];
            let edges: Vec<&Span> = edges.iter().flatten().collect();
            let mut under =
                |piece: Vec<Span>| covered(&piece[0], &edges, &table, &mut dec).unwrap();
            assert!(!under(arc(&first, &second)), "a gap of {past}");
            assert!(under(arc(&second, &Spot::exact(at("0", "1")))));
        }
    }

    /// Down to where a gap is lost in the last digits, and past it, binary64 decides
    /// nothing that exact arithmetic decides otherwise.
    #[test]
    fn what_binary64_is_sure_of_is_true() {
        let circle = conic(at("1000.1", "-300.7"), "3", "3");
        let base = Span::straight(
            Spot::exact(at("1000.1", "-300.7")),
            Spot::exact(at("1007.4", "-298.4")),
            [true, true],
        );
        let (mut sure, mut unsure) = (0, 0);
        for places in 1..24 {
            for way in [-1, 1] {
                let gap = &Rational::from_i64(way) * &Rational::from_i64(10).pow(-places).unwrap();
                // A piece along the other, beside it by the gap or across it.
                let [p, q] = ["-0.5", "0.5"].map(|run| {
                    let x = &n("1003.75") + &n(run);
                    let y = &n("-299.55") + &(&n(run) * &n("23")).checked_div(&n("73")).unwrap();
                    [x, y]
                });
                for tilt in [0, 1] {
                    let lift =
                        |p: &Flat, k: i64| [p[0].clone(), &p[1] + &(&gap * &Rational::from_i64(k))];
                    let other = Span::straight(
                        Spot::exact(lift(&p, 1)),
                        Spot::exact(lift(&q, 1 - 2 * tilt)),
                        [true, true],
                    );
                    assert_eq!(separated(&base, &other), tilt == 0, "{places} {way}");
                    let x = &other.ends[0].at;
                    let (from, to) = (&base.hull[0], &base.hull[1]);
                    let exact = turn(&flat_sub(x, from), &flat_sub(to, x));
                    match turn_near(near(from), near(x), near(to)) {
                        Some(sign) => {
                            assert_eq!(sign, exact, "{places} {way}");
                            sure += 1;
                        }
                        None => unsure += 1,
                    }
                }
                let beside = [&n("1003.1") + &gap, n("-300.7")];
                assert!(!circle.holds(&beside));
                let misses = circle.misses(near(&beside));
                // Rounding hides a small gap, and never makes one.
                assert!(misses || places > 5, "{places} {way}");
                assert!(!misses || places < 17, "{places} {way}");
            }
        }
        assert!(!circle.misses(near(&at("1003.1", "-300.7"))));
        assert!(sure > 20 && unsure > 20, "{sure} {unsure}");
    }

    /// Where a curve is split decides the work charged, so the split points come
    /// from one maths library on every platform.
    #[test]
    fn split_points_do_not_use_the_platform_maths_library() {
        let code = include_str!("prism.rs");
        let code = code.split("#[cfg(test)]").next().unwrap();
        for call in [".hypot(", ".log2(", ".ln(", ".powf(", ".sin(", ".cos("] {
            assert!(!code.contains(call), "{call}");
        }
    }

    /// Reading a tilted cylinder's faces, and placing an arc's irrational corner
    /// on it, leaves no exact arithmetic off the meter.
    #[test]
    fn the_exact_arithmetic_of_faces_and_corners_is_charged() {
        use crate::fixtures::{Caps, Soup};
        use catallax_numbers::with_operation_budget;

        let mut source = Soup::new();
        source.cylinder(["0.1", "0.2", "0.3"], 2, "2", "1", Caps::Both);
        let solid = crate::read_step(source.finish().as_bytes())
            .unwrap()
            .solids
            .remove(0);
        let scratch = crate::curved::scratch(&solid.faces, None).unwrap();
        let mut axis = Axis {
            frame: Frame::new(&[n("0"), n("0"), n("1")]).unwrap(),
            table: Table::default(),
            levels: Levels::default(),
            roles: BTreeMap::new(),
        };
        let mut dec = Decider::default();
        for (at, face) in scratch.faces.iter().copied().enumerate() {
            let (role, work) = with_operation_budget(1_000_000, || {
                axis.role(&scratch.model, &solid.faces[at], (at, face), &mut dec)
            });
            assert!(role.unwrap().is_some());
            assert_eq!(work.uncharged, 0, "face {at}");
        }

        let root = Real::from(n("0.75")).sqrt();
        let corner = axis
            .table
            .spot([Real::from(half()), root], &mut dec)
            .unwrap()
            .unwrap();
        let circle = conic(at("0", "0"), "1", "1");
        let spans = arc_spans(&circle, None).unwrap();
        let chord = Span::straight(corner.clone(), Spot::exact(at("-1", "0")), [true, true]);
        let (found, work) = with_operation_budget(1_000_000, || {
            let mut held = false;
            for span in spans.iter().chain([&chord]) {
                held |= span.holds_inside(&corner, &axis.table, &mut dec)?;
            }
            Ok::<_, Refusal>(held)
        });
        assert!(found.unwrap());
        assert_eq!(work.uncharged, 0);
    }

    /// Arcs and segments against the crossings binary64 finds in closed form.
    #[test]
    fn random_pieces_agree_with_their_closed_form_crossings() {
        let mut state = 0x9e37_79b9_7f4a_7c15_u64;
        let mut draw = |limit: i64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            i64::try_from(state >> 33).unwrap() % limit
        };
        // A piece, and its points where the other's equation vanishes.
        struct Piece {
            spans: Vec<Span>,
            ends: [[f64; 2]; 2],
            round: Option<([f64; 2], f64)>,
        }
        let mut pieces = Vec::new();
        for _ in 0..80 {
            let mut grid = |limit: i64| Rational::from_ratio(draw(2 * limit) - limit, 16).unwrap();
            let center = [grid(48), grid(48)];
            pieces.push(if pieces.len() % 2 == 0 {
                let other = [grid(48), grid(48)];
                if other == center {
                    continue;
                }
                Piece {
                    ends: [near(&center), near(&other)],
                    spans: line(center, other),
                    round: None,
                }
            } else {
                let radius = &grid(16).abs() + &half();
                // Rational points by the half-angle's tangent.
                let mut point = || {
                    let t = grid(64);
                    let d = &Rational::one() + &(&t * &t);
                    let (x, y) = (&Rational::from_i64(2) - &d, &t * &Rational::from_i64(2));
                    flat_add(&center, &[&(&x * &radius) / &d, &(&y * &radius) / &d])
                };
                let (p, q) = (point(), point());
                if p == q {
                    continue;
                }
                let square = (&radius * &radius).recip().unwrap();
                let conic = Rc::new(Conic {
                    center: center.clone(),
                    q: [square.clone(), Rational::zero(), square],
                    base: flat_sub(&p, &center),
                });
                Piece {
                    ends: [near(&p), near(&q)],
                    spans: arc_spans(&conic, Some([Spot::exact(p), Spot::exact(q)])).unwrap(),
                    round: Some((near(&center), radius.to_f64_nearest())),
                }
            });
        }
        // How far inside a piece a point of its carrier lies: positive inside.
        let depth = |piece: &Piece, x: [f64; 2]| {
            let [p, q] = piece.ends;
            let ([a, b], [c, d]) = ([x[0] - p[0], x[1] - p[1]], [q[0] - x[0], q[1] - x[1]]);
            if piece.round.is_some() {
                (a * d - b * c) / (q[0] - p[0]).hypot(q[1] - p[1])
            } else {
                (a * c + b * d) / (q[0] - p[0]).hypot(q[1] - p[1])
            }
        };
        let meet = |a: &Piece, b: &Piece| -> Option<Vec<[f64; 2]>> {
            // The common points of a circle and the line through `o` along `d`.
            let on_line = |o: [f64; 2], d: [f64; 2], (c, r): ([f64; 2], f64)| {
                let size = d[0].hypot(d[1]);
                let d = d.map(|v| v / size);
                let w = [c[0] - o[0], c[1] - o[1]];
                let (along, off) = (w[0] * d[0] + w[1] * d[1], w[0] * d[1] - w[1] * d[0]);
                let square = r * r - off * off;
                if square.abs() < 1e-6 {
                    return None;
                }
                Some(if square < 0.0 {
                    vec![]
                } else {
                    [square.sqrt(), -square.sqrt()]
                        .map(|t| [o[0] + (along + t) * d[0], o[1] + (along + t) * d[1]])
                        .to_vec()
                })
            };
            let way = |p: &Piece| [p.ends[1][0] - p.ends[0][0], p.ends[1][1] - p.ends[0][1]];
            match (a.round, b.round) {
                (None, None) => {
                    let (d, e) = (way(a), way(b));
                    let across = d[0] * e[1] - d[1] * e[0];
                    if across.abs() < 1e-6 {
                        return None;
                    }
                    let w = [b.ends[0][0] - a.ends[0][0], b.ends[0][1] - a.ends[0][1]];
                    let t = (w[0] * e[1] - w[1] * e[0]) / across;
                    Some(vec![[a.ends[0][0] + t * d[0], a.ends[0][1] + t * d[1]]])
                }
                (None, Some(circle)) => on_line(a.ends[0], way(a), circle),
                (Some(circle), None) => on_line(b.ends[0], way(b), circle),
                (Some((c, r)), Some((k, s))) => {
                    let w = [k[0] - c[0], k[1] - c[1]];
                    let square = w[0] * w[0] + w[1] * w[1];
                    if square < 1e-6 {
                        return None;
                    }
                    let t = (r * r - s * s + square) / (2.0 * square);
                    on_line([c[0] + t * w[0], c[1] + t * w[1]], [-w[1], w[0]], (c, r))
                }
            }
        };
        let mut seen = [0, 0];
        for (i, a) in pieces.iter().enumerate() {
            for b in &pieces[i + 1..] {
                let Some(points) = meet(a, b) else { continue };
                let depths: Vec<f64> = points
                    .iter()
                    .map(|x| depth(a, *x).min(depth(b, *x)))
                    .collect();
                if depths.iter().any(|d| d.abs() < 1e-6) {
                    continue;
                }
                let crosses = depths.iter().any(|d| *d > 0.0);
                assert_eq!(
                    proved(&a.spans, &b.spans),
                    !crosses,
                    "{:?} {:?}",
                    a.ends,
                    b.ends
                );
                seen[usize::from(crosses)] += 1;
            }
        }
        assert!(seen[0] > 500 && seen[1] > 200, "{seen:?}");
    }
}
