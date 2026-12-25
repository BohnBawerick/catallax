//! Fitted shells and inward offsets of convex spline prisms (RECIPE.md
//! section 7.15).
//!
//! A prism whose two parallel caps are perpendicular to sides of lines and
//! polynomial Bezier spans has the same section at every axial level. From a
//! point of the prism, the nearest point of a side lies in the point's own
//! level, and the nearest point of a cap lies on the axis through the point.
//! Where the section is convex, the distance to its boundary is the least
//! distance to the supporting lines of its sides. So the material farther
//! than `t` from every side and from the kept caps is the section eroded by
//! `t`, between the kept caps moved inwards by `t`. The eroded section is
//! bounded by the inward offset of every side, trimmed where it meets the
//! offsets of its neighbours.
//!
//! A line offsets exactly. The offset of a Bezier side is not polynomial: it
//! is the certified offset net of the side's support, proved free of folds,
//! read at one level and extruded exactly. Each fitted wall lies within the
//! net's bound, plus the move that puts its ends on the corners, of the exact
//! offset of its side at the same parameters. So every fitted wall is farther
//! than `t` less that bound from every side: the cavity lies strictly inside the
//! prism and meets an open cap only in the cap's own plane.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{FaceRef, Origin, Role, StepId};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_shapes::{
    BSplineCurve, BezierExtrusion, Curve, Line, Plane, Point3, PointDef, RationalAtlas,
    SplineBoundary, SplineSupport, Surface, Vector3,
};
use catallax_topology::numerical::surface::{certified_offset, certify_offset_regularity};
use catallax_topology::{
    Body, BodyId, BodyKind, Edge, EdgeId, FaceId, Loop, Lump, Model, Sense, Shell, Vertex, VertexId,
};

pub(super) type P2 = [Rational; 2];
type P3 = [Rational; 3];

/// Halvings of a Bezier side before its curvature sign counts as unknown.
const CURVATURE_DEPTH: u32 = 6;
/// Halvings of a corner's parameter bracket.
const BISECTIONS: u32 = 64;
/// Samples per knot span in the search for a corner's bracket.
const SAMPLES: i64 = 8;

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("distance.unsupported-envelope", detail)
}

fn nonconvex() -> Refusal {
    bad(
        "a fitted spline prism shell needs a convex section; a nonconvex section needs a trim arrangement of its offsets",
    )
}

/// What the fit of a spline prism's cavity proved: for each fitted wall, by
/// stable face key, an upper bound in millimetres on its distance from the
/// exact inward offset of its side at the same parameters.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OffsetBounds {
    /// By stable face key.
    pub faces: BTreeMap<String, Rational>,
}

/// What the fitted construction is asked for.
#[derive(Clone, Copy)]
pub(crate) enum Request<'a> {
    /// A shell of the given thickness, open at the referenced faces.
    Shell {
        open: &'a [FaceRef],
        step: &'a StepId,
    },
    /// The inward offset by the given distance.
    Inset,
}

/// A fitted cavity, sewn into its prism for a shell or standing alone for an
/// inward offset.
pub(crate) struct Fitted {
    pub model: Model,
    pub body: BodyId,
    /// Each fitted or approximated wall's origins and the bound on its
    /// distance from the exact offset of its side.
    pub walls: Vec<(Vec<Origin>, Rational)>,
}

fn add2(a: &P2, b: &P2) -> P2 {
    [&a[0] + &b[0], &a[1] + &b[1]]
}
pub(super) fn sub2(a: &P2, b: &P2) -> P2 {
    [&a[0] - &b[0], &a[1] - &b[1]]
}
fn scale2(a: &P2, s: &Rational) -> P2 {
    [&a[0] * s, &a[1] * s]
}
pub(super) fn dot2(a: &P2, b: &P2) -> Rational {
    &a[0] * &b[0] + &a[1] * &b[1]
}
pub(super) fn cross2(a: &P2, b: &P2) -> Rational {
    &a[0] * &b[1] - &a[1] * &b[0]
}
/// The quarter turn to the left.
fn left(a: &P2) -> P2 {
    [&Rational::zero() - &a[1], a[0].clone()]
}
fn half() -> Rational {
    Rational::from_ratio(1, 2).expect("nonzero")
}
fn midpoint(a: &P2, b: &P2) -> P2 {
    scale2(&add2(a, b), &half())
}

fn add3(a: &P3, b: &P3) -> P3 {
    [&a[0] + &b[0], &a[1] + &b[1], &a[2] + &b[2]]
}
fn sub3(a: &P3, b: &P3) -> P3 {
    [&a[0] - &b[0], &a[1] - &b[1], &a[2] - &b[2]]
}
fn scale3(a: &P3, s: &Rational) -> P3 {
    [&a[0] * s, &a[1] * s, &a[2] * s]
}
fn dot3(a: &P3, b: &P3) -> Rational {
    &a[0] * &b[0] + &a[1] * &b[1] + &a[2] * &b[2]
}
fn cross3(a: &P3, b: &P3) -> P3 {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

fn rational(value: &Real) -> Result<Rational, Refusal> {
    value
        .as_rational()
        .ok_or_else(|| bad("a fitted spline prism shell needs rational section geometry"))
}
pub(super) fn rpoint(p: &Point3) -> Result<P3, Refusal> {
    Ok([rational(&p.x)?, rational(&p.y)?, rational(&p.z)?])
}
pub(super) fn rvector(v: &Vector3) -> Result<P3, Refusal> {
    Ok([rational(&v.x)?, rational(&v.y)?, rational(&v.z)?])
}
fn point(p: &P3) -> Point3 {
    Point3::new(
        Real::from(p[0].clone()),
        Real::from(p[1].clone()),
        Real::from(p[2].clone()),
    )
}
fn vector(v: &P3) -> Vector3 {
    Vector3::new(
        Real::from(v[0].clone()),
        Real::from(v[1].clone()),
        Real::from(v[2].clone()),
    )
}

/// An upper bound on the square root of a nonnegative rational.
pub(super) fn root_upper(value: &Rational, dec: &mut Decider) -> Result<Rational, Refusal> {
    if value.is_zero() {
        return Ok(Rational::zero());
    }
    let ball = dec.exact_ball(value, 96)?;
    dec.exact_ball_sqrt(&ball)?
        .map(|root| root.hi())
        .ok_or_else(|| bad("a distance bound has no square root enclosure"))
}

/// A lower bound on the square root of a nonnegative rational.
fn root_lower(value: &Rational, dec: &mut Decider) -> Result<Rational, Refusal> {
    if value.is_zero() {
        return Ok(Rational::zero());
    }
    let ball = dec.exact_ball(value, 96)?;
    Ok(dec
        .exact_ball_sqrt(&ball)?
        .map(|root| root.lo())
        .filter(|lo| lo.sign() == Sign::Positive)
        .unwrap_or_else(Rational::zero))
}

/// A rational orthonormal frame: two directions in the section plane and the
/// unit axis, with `e[0] x e[1] = e[2]`.
struct Frame {
    origin: P3,
    e: [P3; 3],
}

impl Frame {
    fn new(origin: P3, axis: P3) -> Self {
        let q = |n: i64| Rational::from(n);
        let z = [q(0), q(0), q(1)];
        let e = if axis == z {
            [[q(1), q(0), q(0)], [q(0), q(1), q(0)], axis]
        } else if axis == [q(0), q(0), q(-1)] {
            [[q(0), q(1), q(0)], [q(1), q(0), q(0)], axis]
        } else {
            // The reflection in the plane normal to z minus the axis swaps
            // the two and keeps lengths and rational coordinates. It turns
            // the frame over, so its images of x and y swap places.
            let v = sub3(&z, &axis);
            let vv = dot3(&v, &v);
            let reflect = |x: &P3| {
                let k = &(&dot3(&v, x) * &q(2)) / &vv;
                sub3(x, &scale3(&v, &k))
            };
            [
                reflect(&[q(0), q(1), q(0)]),
                reflect(&[q(1), q(0), q(0)]),
                axis,
            ]
        };
        Self { origin, e }
    }

    fn local(&self, p: &P3) -> P2 {
        let d = sub3(p, &self.origin);
        [dot3(&d, &self.e[0]), dot3(&d, &self.e[1])]
    }

    fn world(&self, q: &P2, level: &Rational) -> P3 {
        let planar = add3(&scale3(&self.e[0], &q[0]), &scale3(&self.e[1], &q[1]));
        add3(&self.origin, &add3(&planar, &scale3(&self.e[2], level)))
    }
}

/// One side of the section, in the order and direction of the section loop.
struct Side {
    face: FaceId,
    /// Section controls in loop order: the two ends of a line, or the
    /// controls of a Bezier span.
    controls: Vec<P2>,
    /// The side's Bezier support, and whether the loop runs against its
    /// parameter.
    support: Option<(BezierExtrusion, bool)>,
}

impl Side {
    fn start(&self) -> &P2 {
        &self.controls[0]
    }
    fn end(&self) -> &P2 {
        &self.controls[self.controls.len() - 1]
    }
    fn start_tangent(&self) -> P2 {
        sub2(&self.controls[1], &self.controls[0])
    }
    fn end_tangent(&self) -> P2 {
        let n = self.controls.len();
        sub2(&self.controls[n - 1], &self.controls[n - 2])
    }
    fn reverse(&mut self) {
        self.controls.reverse();
        if let Some((_, reversed)) = &mut self.support {
            *reversed = !*reversed;
        }
    }
}

/// The sides of a cap's one loop, in its order.
fn section(model: &Model, cap: FaceId, frame: &Frame) -> Result<Vec<Side>, Refusal> {
    let [lp] = model.face(cap).loops.as_slice() else {
        return Err(bad("a spline prism cap needs one loop"));
    };
    let Loop::Coedges(coedges) = model.loop_(*lp) else {
        return Err(bad("a spline prism cap needs finite edges"));
    };
    let position = |v: VertexId| -> Result<P2, Refusal> {
        Ok(frame.local(&rpoint(&model.geom().position(model.vertex(v).point))?))
    };
    let mut sides = Vec::new();
    for c in coedges {
        let coedge = model.coedge(*c);
        let edge = model.edge(coedge.edge);
        let (Some(a), Some(b)) = (edge.start, edge.end) else {
            return Err(bad("a spline prism rail needs two ends"));
        };
        let (from, to) = if coedge.sense == Sense::Same {
            (position(a)?, position(b)?)
        } else {
            (position(b)?, position(a)?)
        };
        let face = model
            .coedges_of_edge(coedge.edge)
            .iter()
            .find_map(|other| {
                model
                    .owner_of_coedge(*other)
                    .map(|(_, face)| face)
                    .filter(|face| *face != cap)
            })
            .ok_or_else(|| bad("a cap rail has no side face"))?;
        let side = match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::BezierExtrusion(support)) => {
                let mut controls = support
                    .controls()
                    .iter()
                    .map(|p| Ok(frame.local(&rpoint(p)?)))
                    .collect::<Result<Vec<_>, Refusal>>()?;
                let n = controls.len();
                let reversed = if controls[0] == from && controls[n - 1] == to {
                    false
                } else if controls[0] == to && controls[n - 1] == from {
                    controls.reverse();
                    true
                } else {
                    return Err(bad("a Bezier side's controls do not reach its rail's ends"));
                };
                Side {
                    face,
                    controls,
                    support: Some((support.clone(), reversed)),
                }
            }
            Surface::Plane(_) => Side {
                face,
                controls: vec![from, to],
                support: None,
            },
            _ => return Err(bad("spline prism sides are planes and Bezier extrusions")),
        };
        sides.push(side);
    }
    if sides.len() < 2 {
        return Err(bad("a spline prism section needs two sides"));
    }
    Ok(sides)
}

fn binomial(n: usize, k: usize) -> Rational {
    let mut value = Rational::one();
    for i in 0..k {
        value = &value * &Rational::from((n - i) as i64) / Rational::from((i + 1) as i64);
    }
    value
}

/// Bernstein coefficients of `cross(B', B'')` for a Bezier span of degree two
/// or more, up to a positive factor.
fn curvature_coefficients(controls: &[P2]) -> Vec<Rational> {
    let first: Vec<P2> = controls.windows(2).map(|w| sub2(&w[1], &w[0])).collect();
    let second: Vec<P2> = first.windows(2).map(|w| sub2(&w[1], &w[0])).collect();
    let (m, k) = (first.len() - 1, second.len() - 1);
    let mut out = vec![Rational::zero(); m + k + 1];
    for (i, a) in first.iter().enumerate() {
        for (j, b) in second.iter().enumerate() {
            let weight = &(&binomial(m, i) * &binomial(k, j)) / &binomial(m + k, i + j);
            out[i + j] = &out[i + j] + &(&weight * &cross2(a, b));
        }
    }
    out
}

/// The two halves of a Bezier span.
fn halves(controls: &[P2]) -> [Vec<P2>; 2] {
    let mut rows = vec![controls.to_vec()];
    while rows.last().expect("one row").len() > 1 {
        let row = rows.last().expect("one row");
        let next = row.windows(2).map(|w| midpoint(&w[0], &w[1])).collect();
        rows.push(next);
    }
    let first = rows.iter().map(|row| row[0].clone()).collect();
    let mut second: Vec<P2> = rows.iter().map(|row| row[row.len() - 1].clone()).collect();
    second.reverse();
    [first, second]
}

fn combine(a: Option<Sign>, b: Option<Sign>) -> Option<Sign> {
    match (a?, b?) {
        (Sign::Zero, other) | (other, Sign::Zero) => Some(other),
        (x, y) if x == y => Some(x),
        _ => None,
    }
}

/// The sign the curvature of a Bezier span keeps, or `None` where it changes
/// or the halvings cannot tell.
fn curvature_sign(controls: &[P2], depth: u32, dec: &mut Decider) -> Result<Option<Sign>, Refusal> {
    dec.charge_work(1)?;
    let coefficients = curvature_coefficients(controls);
    if coefficients.iter().all(Rational::is_zero) {
        return Ok(Some(Sign::Zero));
    }
    if coefficients.iter().all(|c| c.sign() != Sign::Negative) {
        return Ok(Some(Sign::Positive));
    }
    if coefficients.iter().all(|c| c.sign() != Sign::Positive) {
        return Ok(Some(Sign::Negative));
    }
    if depth == 0 {
        return Ok(None);
    }
    let [a, b] = halves(controls);
    Ok(combine(
        curvature_sign(&a, depth - 1, dec)?,
        curvature_sign(&b, depth - 1, dec)?,
    ))
}

fn note(seen: &mut Sign, sign: Sign) -> Result<(), Refusal> {
    match (*seen, sign) {
        (_, Sign::Zero) => Ok(()),
        (Sign::Zero, sign) => {
            *seen = sign;
            Ok(())
        }
        (a, b) if a == b => Ok(()),
        _ => Err(nonconvex()),
    }
}

/// The way the section loop turns: every side and every corner turns the
/// same way, or not at all, in a convex section. A simple closed loop that
/// turns one way throughout bounds a convex region.
fn orientation(sides: &[Side], dec: &mut Decider) -> Result<Sign, Refusal> {
    let mut seen = Sign::Zero;
    for side in sides {
        if side.support.is_some() {
            match curvature_sign(&side.controls, CURVATURE_DEPTH, dec)? {
                Some(sign) => note(&mut seen, sign)?,
                None => return Err(nonconvex()),
            }
        }
    }
    for (i, side) in sides.iter().enumerate() {
        let next = &sides[(i + 1) % sides.len()];
        let (a, b) = (side.end_tangent(), next.start_tangent());
        let turn = cross2(&a, &b);
        if turn.is_zero() && dot2(&a, &b).sign() != Sign::Positive {
            return Err(bad("the section turns back at a cusp"));
        }
        note(&mut seen, turn.sign())?;
    }
    if seen == Sign::Zero {
        return Err(bad("the section does not turn"));
    }
    Ok(seen)
}

/// The inward offset of one side by the shell thickness.
pub(super) enum Offset {
    /// Points `q` with `normal . q = level`, the normal of unit length.
    Line { normal: P2, level: Rational },
    /// A clamped polynomial B-spline in section coordinates, in the loop's
    /// direction and at its side's parameters.
    Curve {
        degree: usize,
        knots: Vec<Rational>,
        controls: Vec<P2>,
    },
}

impl Offset {
    fn domain(&self) -> Option<[&Rational; 2]> {
        match self {
            Self::Line { .. } => None,
            Self::Curve { knots, .. } => Some([&knots[0], &knots[knots.len() - 1]]),
        }
    }
}

/// The point of a clamped B-spline at an exact parameter in its domain.
pub(super) fn spline_at(degree: usize, knots: &[Rational], controls: &[P2], u: &Rational) -> P2 {
    let n = controls.len();
    let mut span = degree;
    while span + 1 < n && knots[span + 1] <= *u {
        span += 1;
    }
    let mut d: Vec<P2> = (0..=degree)
        .map(|j| controls[span - degree + j].clone())
        .collect();
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let i = span - degree + j;
            let width = &knots[i + degree + 1 - r] - &knots[i];
            let alpha = &(u - &knots[i]) / &width;
            let blend = add2(
                &scale2(&d[j - 1], &(&Rational::one() - &alpha)),
                &scale2(&d[j], &alpha),
            );
            d[j] = blend;
        }
    }
    d[degree].clone()
}

/// A binary64 point and first derivative of a clamped B-spline.
fn spline_jet64(
    degree: usize,
    knots: &[f64],
    controls: &[[f64; 2]],
    u: f64,
) -> ([f64; 2], [f64; 2]) {
    let n = controls.len();
    let mut span = degree;
    while span + 1 < n && knots[span + 1] <= u {
        span += 1;
    }
    let point = |degree: usize, knots: &[f64], controls: &[[f64; 2]], span: usize| {
        let mut d: Vec<[f64; 2]> = (0..=degree).map(|j| controls[span - degree + j]).collect();
        for r in 1..=degree {
            for j in (r..=degree).rev() {
                let i = span - degree + j;
                let width = knots[i + degree + 1 - r] - knots[i];
                let alpha = if width == 0.0 {
                    0.0
                } else {
                    (u - knots[i]) / width
                };
                d[j] = [
                    (1.0 - alpha) * d[j - 1][0] + alpha * d[j][0],
                    (1.0 - alpha) * d[j - 1][1] + alpha * d[j][1],
                ];
            }
        }
        d[degree]
    };
    let value = point(degree, knots, controls, span);
    if degree == 0 {
        return (value, [0.0, 0.0]);
    }
    let derived: Vec<[f64; 2]> = (0..n - 1)
        .map(|i| {
            let width = knots[i + degree + 1] - knots[i + 1];
            let scale = if width == 0.0 {
                0.0
            } else {
                degree as f64 / width
            };
            [
                scale * (controls[i + 1][0] - controls[i][0]),
                scale * (controls[i + 1][1] - controls[i][1]),
            ]
        })
        .collect();
    let tangent = point(degree - 1, &knots[1..knots.len() - 1], &derived, span - 1);
    (value, tangent)
}

/// The point of a Bezier span at an exact parameter.
fn bezier_at(controls: &[P2], u: &Rational) -> P2 {
    let mut row = controls.to_vec();
    let one = &Rational::one() - u;
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| add2(&scale2(&w[0], &one), &scale2(&w[1], u)))
            .collect();
    }
    row.swap_remove(0)
}

/// A rational unit vector close to the direction of `v`, from the rational
/// parametrisation of the unit circle.
fn unit_near(v: &P2) -> Result<P2, Refusal> {
    let (x, y) = (v[0].to_f64_nearest(), v[1].to_f64_nearest());
    let length = x.hypot(y);
    if !(length.is_finite() && length > 0.0) {
        return Err(bad("a section line has no direction"));
    }
    let (x, y) = (x / length, y / length);
    let flip = x < 0.0;
    let m = if flip { y / (1.0 - x) } else { y / (1.0 + x) };
    let m = Rational::from_f64_exact(m).ok_or_else(|| bad("a section line has no direction"))?;
    let mm = &m * &m;
    let denominator = &Rational::one() + &mm;
    let along = &(&Rational::one() - &mm) / &denominator;
    let across = &(&m * &Rational::from(2_i64)) / &denominator;
    Ok(if flip {
        [&Rational::zero() - &along, across]
    } else {
        [along, across]
    })
}

/// The inward offset of a line side, and a bound on how far the offset line
/// it uses is from the exact one over the section: zero where the side's
/// length is rational, so that its unit normal is.
fn line_offset(
    side: &Side,
    t: &Rational,
    reach: &Rational,
    dec: &mut Decider,
) -> Result<(Offset, Rational), Refusal> {
    let inward = left(&sub2(side.end(), side.start()));
    let length_sq = dot2(&inward, &inward);
    let (normal, error) = match crate::extrude::sqrt(&length_sq) {
        Some(length) => (
            scale2(&inward, &(Rational::one() / length)),
            Rational::zero(),
        ),
        None => {
            let normal = unit_near(&inward)?;
            // For unit n and n', |n - n'|^2 = 2 - 2 n . n'.
            let along = dot2(&inward, &normal);
            if along.sign() != Sign::Positive {
                return Err(bad("a section line's normal was not approximated"));
            }
            let cosine = root_lower(&(&(&along * &along) / &length_sq), dec)?;
            let two = Rational::from(2_i64);
            let gap = root_upper(&(&two - &(&two * &cosine)), dec)?;
            (normal, &gap * reach)
        }
    };
    let level = &dot2(&normal, side.start()) + t;
    Ok((Offset::Line { normal, level }, error))
}

/// The certified inward offset of a Bezier side, read at one level, and its
/// bound. The offset follows the support's unit normal, so its sign comes
/// from the way the support runs and is extruded.
fn curve_offset(
    side: &Side,
    frame: &Frame,
    t: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(Offset, Rational), Refusal> {
    let (support, reversed) = side.support.as_ref().expect("a curved side");
    let carrier = support.carrier();
    let controls = carrier
        .controls()
        .iter()
        .map(rpoint)
        .collect::<Result<Vec<_>, Refusal>>()?;
    let weights = carrier
        .weights()
        .iter()
        .map(rational)
        .collect::<Result<Vec<_>, Refusal>>()?;
    let knots = carrier.knots();
    let source = RationalSplineSurface::new(
        carrier.degrees(),
        [knots[0].to_vec(), knots[1].to_vec()],
        carrier.control_count(),
        controls,
        weights,
        dec,
    )?;
    // The support's normal is its u tangent crossed with its extrusion. With
    // the extrusion along the axis it points to the right of the u tangent in
    // the section, so inwards, to the left of the loop, where the loop runs
    // against u.
    let along = dot3(&rvector(support.direction())?, &frame.e[2]).sign();
    let distance = if (along == Sign::Positive) == *reversed {
        t.clone()
    } else {
        &Rational::zero() - t
    };
    certify_offset_regularity(&source, &distance, dec)?;
    let fit = certified_offset(&source, distance, tolerance, dec)?;
    let net = fit.net().clone().into_clamped(dec)?;
    if net.weights().iter().any(|w| *w != Rational::one()) {
        return Err(bad("the fitted offset of a polynomial side has weights"));
    }
    let [count, rows] = net.control_count();
    let degree = net.degrees()[0];
    let mut knots = net.knots()[0].to_vec();
    let mut controls: Vec<P2> = (0..count)
        .map(|i| frame.local(&net.controls()[i * rows]))
        .collect();
    if *reversed {
        controls.reverse();
        let sum = &knots[0] + &knots[knots.len() - 1];
        knots = knots.iter().rev().map(|k| &sum - k).collect();
    }
    // The fitted point halfway along must lie to the left of the side.
    let middle = &(&knots[0] + &knots[knots.len() - 1]) * &half();
    let on_side = bezier_at(&side.controls, &middle);
    let fitted = spline_at(degree, &knots, &controls, &middle);
    let tangent = {
        let derived: Vec<P2> = side
            .controls
            .windows(2)
            .map(|w| sub2(&w[1], &w[0]))
            .collect();
        bezier_at(&derived, &middle)
    };
    if cross2(&tangent, &sub2(&fitted, &on_side)).sign() != Sign::Positive {
        return Err(bad(
            "the fitted offset of a Bezier side is not inside the section",
        ));
    }
    Ok((
        Offset::Curve {
            degree,
            knots,
            controls,
        },
        fit.error_upper_mm().clone(),
    ))
}

/// Where the inward offsets of two neighbouring sides meet: the corner, and
/// the parameters it trims a curved offset at.
pub(super) struct Corner {
    pub(super) point: P2,
    /// On the offset of the side ending here.
    pub(super) before: Option<Rational>,
    /// On the offset of the side starting here.
    pub(super) after: Option<Rational>,
}

/// The point of a line offset nearest to `p`; exact, as the normal is a unit.
fn project(p: &P2, normal: &P2, level: &Rational) -> P2 {
    sub2(p, &scale2(normal, &(&dot2(normal, p) - level)))
}

/// The parameter nearest the given end where a curved offset meets a line
/// offset, approached from the inside of the line's half-plane.
fn crossing(
    (degree, knots, controls): (usize, &[Rational], &[P2]),
    (normal, level): (&P2, &Rational),
    at_end: bool,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let inside = |u: &Rational| &dot2(normal, &spline_at(degree, knots, controls, u)) - level;
    let mut samples: Vec<Rational> = Vec::new();
    for pair in knots.windows(2) {
        if pair[0] < pair[1] {
            for k in 0..SAMPLES {
                let s = Rational::from_ratio(k, SAMPLES).expect("nonzero");
                samples.push(&pair[0] + &(&(&pair[1] - &pair[0]) * &s));
            }
        }
    }
    samples.push(knots[knots.len() - 1].clone());
    if at_end {
        samples.reverse();
    }
    let mut outside = samples[0].clone();
    if inside(&outside).sign() == Sign::Positive {
        return Err(bad(
            "an offset ends inside its neighbour's offset at a convex corner",
        ));
    }
    let mut bracket = None;
    for u in &samples[1..] {
        dec.charge_work(1)?;
        if inside(u).sign() != Sign::Negative {
            bracket = Some(u.clone());
            break;
        }
        outside = u.clone();
    }
    let Some(mut within) = bracket else {
        return Err(bad("a side's offset vanishes from the eroded section"));
    };
    for _ in 0..BISECTIONS {
        dec.charge_work(1)?;
        let middle = &(&within + &outside) * &half();
        if inside(&middle).sign() == Sign::Negative {
            outside = middle;
        } else {
            within = middle;
        }
    }
    // The embedding reads a wall's parameters in binary64, so the trim is a
    // binary64 value, still on the inside: within a few units of the last
    // place of the bracket, which is far narrower than one.
    let mut float = within.to_f64_nearest();
    for _ in 0..8 {
        let candidate = Rational::from_f64_exact(float)
            .ok_or_else(|| bad("a corner parameter is not finite"))?;
        if inside(&candidate).sign() != Sign::Negative {
            return Ok(candidate);
        }
        float = if at_end {
            float.next_down()
        } else {
            float.next_up()
        };
    }
    Err(bad(
        "a corner parameter has no binary64 value inside the section",
    ))
}

/// The meeting of two curved offsets, by Newton's method in binary64 from
/// their ends at the corner.
fn meeting(
    a: (usize, &[Rational], &[P2]),
    b: (usize, &[Rational], &[P2]),
) -> Result<[Rational; 2], Refusal> {
    let float = |(degree, knots, controls): (usize, &[Rational], &[P2])| {
        (
            degree,
            knots
                .iter()
                .map(Rational::to_f64_nearest)
                .collect::<Vec<_>>(),
            controls
                .iter()
                .map(|p| [p[0].to_f64_nearest(), p[1].to_f64_nearest()])
                .collect::<Vec<_>>(),
        )
    };
    let (da, ka, ca) = float(a);
    let (db, kb, cb) = float(b);
    let (lo_a, hi_a) = (ka[0], ka[ka.len() - 1]);
    let (lo_b, hi_b) = (kb[0], kb[kb.len() - 1]);
    let (mut u, mut w) = (hi_a, lo_b);
    for _ in 0..100 {
        let (pa, ta) = spline_jet64(da, &ka, &ca, u);
        let (pb, tb) = spline_jet64(db, &kb, &cb, w);
        let f = [pa[0] - pb[0], pa[1] - pb[1]];
        if f[0].hypot(f[1]) < 1e-15 {
            break;
        }
        // Solve [ta, -tb] (du, dw) = -f.
        let det = ta[0] * (-tb[1]) - ta[1] * (-tb[0]);
        if det == 0.0 || !det.is_finite() {
            return Err(bad("two curved offsets meet tangentially at a corner"));
        }
        let du = (-f[0] * (-tb[1]) + tb[0] * (-f[1])) / det;
        let dw = (ta[0] * (-f[1]) - ta[1] * (-f[0])) / det;
        u = (u + du).clamp(lo_a, hi_a);
        w = (w + dw).clamp(lo_b, hi_b);
    }
    let exact =
        |x: f64| Rational::from_f64_exact(x).ok_or_else(|| bad("a corner parameter is not finite"));
    Ok([exact(u)?, exact(w)?])
}

fn as_curve(offset: &Offset) -> Option<(usize, &[Rational], &[P2])> {
    match offset {
        Offset::Curve {
            degree,
            knots,
            controls,
        } => Some((*degree, knots.as_slice(), controls.as_slice())),
        Offset::Line { .. } => None,
    }
}

fn as_line(offset: &Offset) -> Option<(&P2, &Rational)> {
    match offset {
        Offset::Line { normal, level } => Some((normal, level)),
        Offset::Curve { .. } => None,
    }
}

fn start_of(curve: (usize, &[Rational], &[P2])) -> Rational {
    curve.1[0].clone()
}

fn end_of(curve: (usize, &[Rational], &[P2])) -> Rational {
    curve.1[curve.1.len() - 1].clone()
}

pub(super) fn corner(
    before: &Offset,
    after: &Offset,
    vertex: &P2,
    convex: bool,
    t: &Rational,
    dec: &mut Decider,
) -> Result<Corner, Refusal> {
    let (curve, line) = (as_curve, as_line);
    if !convex {
        // The two sides run on tangentially: their offsets meet at the
        // vertex's offset along the shared normal.
        return Ok(match (line(before), line(after)) {
            (Some((normal, _)), _) | (None, Some((normal, _))) => Corner {
                point: add2(vertex, &scale2(normal, t)),
                before: curve(before).map(end_of),
                after: curve(after).map(start_of),
            },
            (None, None) => {
                let (a, b) = (
                    curve(before).expect("curved"),
                    curve(after).expect("curved"),
                );
                Corner {
                    point: midpoint(
                        &spline_at(a.0, a.1, a.2, &end_of(a)),
                        &spline_at(b.0, b.1, b.2, &start_of(b)),
                    ),
                    before: Some(end_of(a)),
                    after: Some(start_of(b)),
                }
            }
        });
    }
    Ok(match (curve(before), curve(after)) {
        (None, None) => {
            let ((n, l), (m, k)) = (line(before).expect("line"), line(after).expect("line"));
            let det = cross2(n, m);
            if det.is_zero() {
                return Err(bad("parallel sides meet at a corner"));
            }
            Corner {
                point: [
                    &(&(l * &m[1]) - &(&n[1] * k)) / &det,
                    &(&(&n[0] * k) - &(l * &m[0])) / &det,
                ],
                before: None,
                after: None,
            }
        }
        (Some(a), None) => {
            let (normal, level) = line(after).expect("line");
            let u = crossing(a, (normal, level), true, dec)?;
            Corner {
                point: project(&spline_at(a.0, a.1, a.2, &u), normal, level),
                before: Some(u),
                after: None,
            }
        }
        (None, Some(b)) => {
            let (normal, level) = line(before).expect("line");
            let w = crossing(b, (normal, level), false, dec)?;
            Corner {
                point: project(&spline_at(b.0, b.1, b.2, &w), normal, level),
                before: None,
                after: Some(w),
            }
        }
        (Some(a), Some(b)) => {
            let [u, w] = meeting(a, b)?;
            Corner {
                point: midpoint(&spline_at(a.0, a.1, a.2, &u), &spline_at(b.0, b.1, b.2, &w)),
                before: Some(u),
                after: Some(w),
            }
        }
    })
}

/// One wall of the cavity: its surface, its two rails and its bound.
struct Wall {
    surface: Surface,
    rails: [Curve; 2],
    bound: Rational,
}

/// The wall of a curved offset between two corners: the net extruded
/// between the cavity's levels, cut to the corners' parameters exactly and
/// with its end columns moved onto the corners.
#[allow(clippy::too_many_arguments)]
fn curved_wall(
    (degree, knots, controls): (usize, &[Rational], &[P2]),
    range: [&Rational; 2],
    ends: [&P2; 2],
    frame: &Frame,
    levels: [&Rational; 2],
    bound: &Rational,
    dec: &mut Decider,
) -> Result<Wall, Refusal> {
    let q = |n: i64| Rational::from(n);
    let net: Vec<P3> = controls
        .iter()
        .flat_map(|p| levels.map(|level| frame.world(p, level)))
        .collect();
    let count = controls.len();
    let full = RationalSplineSurface::new(
        [degree, 1],
        [knots.to_vec(), vec![q(0), q(0), q(1), q(1)]],
        [count, 2],
        net,
        vec![q(1); count * 2],
        dec,
    )?;
    let one = q(1);
    let zero = q(0);
    let cut = full.extracted([range, [&zero, &one]], dec)?;
    let [count, _] = cut.control_count();
    let mut net = cut.controls().to_vec();
    let mut moved = Rational::zero();
    for (column, end) in [(0, ends[0]), (count - 1, ends[1])] {
        let from = frame.local(&net[column * 2]);
        let shift = sub2(end, &from);
        moved = moved.max(dot2(&shift, &shift));
        for (row, level) in levels.iter().enumerate() {
            net[column * 2 + row] = frame.world(end, level);
        }
    }
    let snapped = RationalSplineSurface::new(
        cut.degrees(),
        [cut.knots()[0].to_vec(), cut.knots()[1].to_vec()],
        cut.control_count(),
        net,
        cut.weights().to_vec(),
        dec,
    )?;
    let carrier = snapped.to_surface(dec)?;
    let [atlas] = <[_; 1]>::try_from(RationalAtlas::partition_with_polynomial_bounds(
        carrier,
        [false, false],
        dec,
    )?)
    .map_err(|_| bad("a fitted cavity wall does not form one regular face"))?;
    let rails = [SplineBoundary::VMin, SplineBoundary::VMax]
        .map(|side| Curve::BSpline(BSplineCurve::boundary(atlas.source(), side)));
    // Moving an end column by d moves the wall by at most d, since the two
    // end basis functions never sum to more than one.
    let bound = bound + &root_upper(&moved, dec)?;
    Ok(Wall {
        surface: Surface::BSpline(SplineSupport::RationalAtlas(atlas)),
        rails,
        bound,
    })
}

fn line_wall(ends: [&P2; 2], frame: &Frame, levels: [&Rational; 2], bound: Rational) -> Wall {
    let lower = [
        frame.world(ends[0], levels[0]),
        frame.world(ends[1], levels[0]),
    ];
    let rise = sub3(&frame.world(ends[0], levels[1]), &lower[0]);
    let tangent = sub3(&lower[1], &lower[0]);
    let rails = levels.map(|level| {
        let start = frame.world(ends[0], level);
        Curve::Line(Line {
            origin: point(&start),
            dir: vector(&tangent),
        })
    });
    Wall {
        surface: Surface::Plane(Plane {
            origin: point(&lower[0]),
            normal: vector(&cross3(&tangent, &rise)),
            ref_dir: vector(&rise),
        }),
        rails,
        bound,
    }
}

pub(super) fn inner(step: &StepId, origins: &[Origin]) -> Vec<Origin> {
    origins
        .iter()
        .map(|of| Origin {
            step: step.clone(),
            role: Role::Inner {
                of: Box::new(of.clone()),
            },
        })
        .collect()
}

/// Builds the fitted cavity or inset of a convex spline prism. `None` leaves
/// the request to the exact verdict: the body is not a spline prism, or the
/// shell opens a side, which the exact construction decides.
pub(crate) fn fitted(
    model: &Model,
    body: BodyId,
    request: Request<'_>,
    thickness: &Rational,
    target_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Fitted>, Refusal> {
    if thickness.sign() != Sign::Positive {
        return Ok(None);
    }
    let faces = model.faces_of_body(body);
    let Some(axis) =
        faces.iter().find_map(
            |face| match model.geom().surface(model.face(*face).surface) {
                Surface::BSpline(SplineSupport::BezierExtrusion(support)) => {
                    Some(support.direction().clone())
                }
                _ => None,
            },
        )
    else {
        return Ok(None);
    };
    let caps = super::spline_caps::caps(model, body, &axis, dec)?;
    let open = match request {
        Request::Shell { open, .. } => {
            let opened = super::spline_caps::select(model, &faces, open)?;
            if opened.len() == faces.len()
                || faces
                    .iter()
                    .any(|f| opened.contains(f) && !caps.iter().any(|(cap, _)| cap == f))
            {
                return Ok(None);
            }
            let open = [opened.contains(&caps[0].0), opened.contains(&caps[1].0)];
            if !open.iter().any(|o| *o) {
                return Err(bad(
                    "a closed shell of a spline prism leaves a void, which this construction does not build",
                ));
            }
            open
        }
        Request::Inset => [false, false],
    };
    // The axis runs from the first cap into the material.
    let outward = rvector(&caps[0].1.normal)?;
    let length = crate::extrude::sqrt(&dot3(&outward, &outward))
        .ok_or_else(|| bad("a fitted spline prism shell needs an axis of rational length"))?;
    let axis = scale3(&outward, &(&Rational::zero() - &(Rational::one() / length)));
    let frame = Frame::new(rpoint(&caps[0].1.origin)?, axis);
    let height = dot3(
        &sub3(&rpoint(&caps[1].1.origin)?, &frame.origin),
        &frame.e[2],
    );
    let lower = if open[0] {
        Rational::zero()
    } else {
        thickness.clone()
    };
    let upper = if open[1] {
        height.clone()
    } else {
        &height - thickness
    };
    if lower >= upper {
        return Err(bad("the kept caps leave no cavity between them"));
    }
    let mut sides = section(model, caps[0].0, &frame)?;
    if orientation(&sides, dec)? == Sign::Negative {
        sides.reverse();
        for side in &mut sides {
            side.reverse();
        }
    }
    // Every section point lies in the hull of the controls.
    let mut reach = Rational::zero();
    for side in &sides {
        for a in &side.controls {
            for b in sides.iter().flat_map(|s| &s.controls) {
                let d = sub2(a, b);
                reach = reach.max(dot2(&d, &d));
            }
        }
    }
    let reach = root_upper(&reach, dec)?;
    // The fits take nine tenths of the target; the corners use the rest.
    let tolerance = target_mm * &Rational::from_ratio(9, 10).expect("nonzero");
    let mut offsets = Vec::with_capacity(sides.len());
    for side in &sides {
        offsets.push(if side.support.is_some() {
            curve_offset(side, &frame, thickness, &tolerance, dec)?
        } else {
            line_offset(side, thickness, &reach, dec)?
        });
    }
    let n = sides.len();
    let mut corners = Vec::with_capacity(n);
    for k in 0..n {
        let (before, after) = (&sides[(k + n - 1) % n], &sides[k]);
        let turn = cross2(&before.end_tangent(), &after.start_tangent());
        corners.push(corner(
            &offsets[(k + n - 1) % n].0,
            &offsets[k].0,
            after.start(),
            turn.sign() == Sign::Positive,
            thickness,
            dec,
        )?);
    }
    let levels = [&lower, &upper];
    let mut walls = Vec::with_capacity(n);
    for k in 0..n {
        let (start, end) = (&corners[k], &corners[(k + 1) % n]);
        let (offset, bound) = &offsets[k];
        walls.push(match offset {
            Offset::Line { .. } => {
                let run = sub2(&end.point, &start.point);
                if dot2(&run, &sub2(sides[k].end(), sides[k].start())).sign() != Sign::Positive {
                    return Err(bad("a side's offset vanishes from the eroded section"));
                }
                line_wall([&start.point, &end.point], &frame, levels, bound.clone())
            }
            Offset::Curve {
                degree,
                knots,
                controls,
            } => {
                let domain = offset.domain().expect("curved");
                let from = start.after.as_ref().unwrap_or(domain[0]);
                let to = end.before.as_ref().unwrap_or(domain[1]);
                if from >= to {
                    return Err(bad("a side's offset vanishes from the eroded section"));
                }
                curved_wall(
                    (*degree, knots, controls),
                    [from, to],
                    [&start.point, &end.point],
                    &frame,
                    levels,
                    bound,
                    dec,
                )?
            }
        });
    }
    let largest = walls
        .iter()
        .map(|wall| wall.bound.clone())
        .max()
        .unwrap_or_else(Rational::zero);
    if largest > *target_mm {
        return Err(bad(format!(
            "the fitted walls are within {} mm of the exact offsets, over the {} mm target",
            largest.to_f64_nearest(),
            target_mm.to_f64_nearest()
        )));
    }
    let mut model = model.clone();
    let names = |origins: &[Origin]| match request {
        Request::Shell { step, .. } => inner(step, origins),
        Request::Inset => origins.to_vec(),
    };
    // Vertices at both levels of every corner, and the generators between.
    let rise = sub3(
        &frame.world(&corners[0].point, &upper),
        &frame.world(&corners[0].point, &lower),
    );
    let mut vertices = Vec::with_capacity(n);
    let mut vertical = Vec::with_capacity(n);
    for c in &corners {
        let pair = levels.map(|level| {
            let id = model
                .geom_mut()
                .add_point(PointDef::Explicit(point(&frame.world(&c.point, level))));
            model.add_vertex(Vertex {
                point: id,
                tolerance: None,
            })
        });
        let curve = model.geom_mut().add_curve(Curve::Line(Line {
            origin: point(&frame.world(&c.point, &lower)),
            dir: vector(&rise),
        }));
        vertical.push(model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: Some(pair[0]),
            end: Some(pair[1]),
            tolerance: None,
        }));
        vertices.push(pair);
    }
    let mut rails: Vec<[EdgeId; 2]> = Vec::with_capacity(n);
    let mut bounds = Vec::new();
    let mut side_faces = Vec::with_capacity(n + 2);
    for (k, wall) in walls.into_iter().enumerate() {
        let next = (k + 1) % n;
        let pair: [EdgeId; 2] = std::array::from_fn(|layer| {
            let curve = model.geom_mut().add_curve(wall.rails[layer].clone());
            model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: Some(vertices[k][layer]),
                end: Some(vertices[next][layer]),
                tolerance: None,
            })
        });
        let origins = names(model.face_origins(sides[k].face));
        bounds.push((origins.clone(), wall.bound));
        side_faces.push(crate::extrude::face(
            &mut model,
            wall.surface,
            Sense::Same,
            vec![vec![
                (pair[0], Sense::Same),
                (vertical[next], Sense::Same),
                (pair[1], Sense::Reversed),
                (vertical[k], Sense::Reversed),
            ]],
            None,
            origins,
        ));
        rails.push(pair);
    }
    let mut bottom: Vec<_> = rails
        .iter()
        .map(|pair| (pair[0], Sense::Reversed))
        .collect();
    bottom.reverse();
    let top: Vec<_> = rails.iter().map(|pair| (pair[1], Sense::Same)).collect();
    for (layer, path, sense) in [(0, bottom, Sense::Reversed), (1, top, Sense::Same)] {
        let level = levels[layer];
        let origins = names(model.face_origins(caps[layer].0));
        side_faces.push(crate::extrude::face(
            &mut model,
            Surface::Plane(Plane {
                origin: point(&frame.world(&[Rational::zero(), Rational::zero()], level)),
                normal: vector(&frame.e[2]),
                ref_dir: vector(&frame.e[0]),
            }),
            sense,
            vec![path],
            None,
            origins,
        ));
    }
    let shell = model.add_shell(Shell { faces: side_faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let cavity = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: model.body(body).marks.clone(),
    });
    let faults = model.check(cavity);
    if !faults.is_empty() {
        return Err(bad(format!(
            "the fitted cavity is not a sewn solid: {faults:?}"
        )));
    }
    let result = match request {
        Request::Inset => cavity,
        Request::Shell { .. } => {
            let openings: Vec<Surface> = caps
                .iter()
                .zip(open)
                .filter(|(_, open)| *open)
                .map(|((_, plane), _)| Surface::Plane(plane.clone()))
                .collect();
            let sewn = super::analytic_shell::sew(&mut model, body, cavity, &openings, dec)?;
            let faults = model.check(sewn);
            if !faults.is_empty() {
                return Err(bad(format!(
                    "the fitted shell is not a sewn solid: {faults:?}"
                )));
            }
            sewn
        }
    };
    Ok(Some(Fitted {
        model,
        body: result,
        walls: bounds,
    }))
}
