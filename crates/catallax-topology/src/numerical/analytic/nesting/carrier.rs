//! Exact predicates on carriers, decided by the caller's decider.
//!
//! A line's own ends and a circle's carrier have exact definitions, so
//! these predicates refine as far as the caller's policy allows, charge the
//! caller, and can prove an exact zero. A cosine of a rational angle is not
//! an exact expression here, so arc ends stay with the enclosures of
//! `hull`.

use super::*;
use catallax_numbers::{NotExact, Outcome, Real, StrictSign};
use catallax_shapes::{Point3, Vector3};

pub(super) type Pair = [Real; 2];

/// The face's plane chart as expressions: the offset from its origin along
/// its two unit axes.
pub(super) struct Chart<'a> {
    origin: &'a Point3,
    axes: [Vector3; 2],
    lengths: [Real; 2],
}

impl<'a> Chart<'a> {
    pub(super) fn new(plane: &'a Plane) -> Self {
        let second = plane.normal.cross(&plane.ref_dir);
        let lengths = [
            plane.ref_dir.norm_squared().sqrt(),
            second.norm_squared().sqrt(),
        ];
        Self {
            origin: &plane.origin,
            axes: [plane.ref_dir.clone(), second],
            lengths,
        }
    }

    pub(super) fn point(&self, p: &Point3) -> Pair {
        self.vector(&p.minus(self.origin))
    }

    fn vector(&self, v: &Vector3) -> Pair {
        std::array::from_fn(|i| &v.dot(&self.axes[i]) / &self.lengths[i])
    }
}

fn cross(a: &Pair, b: &Pair) -> Real {
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}

fn minus(a: &Pair, b: &Pair) -> Pair {
    [&a[0] - &b[0], &a[1] - &b[1]]
}

/// A circle projected into the chart: `center + x cos(t) + y sin(t)`.
pub(super) struct Conic {
    center: Pair,
    x: Pair,
    y: Pair,
}

impl Conic {
    pub(super) fn new(circle: &catallax_shapes::Circle, chart: &Chart<'_>) -> Self {
        let radius = circle.radius_sq.sqrt();
        let unit = |v: &Vector3| v.scaled(&(&radius / &v.norm_squared().sqrt()));
        let second = circle.normal.cross(&circle.ref_dir);
        Self {
            center: chart.point(&circle.center),
            x: chart.vector(&unit(&circle.ref_dir)),
            y: chart.vector(&unit(&second)),
        }
    }

    /// The symmetric form of the disk equation: `cross(v,Y) cross(w,Y) +
    /// cross(X,v) cross(X,w)`.
    fn form(&self, v: &Pair, w: &Pair) -> Real {
        &(&cross(v, &self.y) * &cross(w, &self.y)) + &(&cross(&self.x, v) * &cross(&self.x, w))
    }

    fn det_squared(&self) -> Real {
        cross(&self.x, &self.y).square()
    }

    /// Negative exactly inside the projected circle. See `hull::disk`.
    pub(super) fn disk(&self, w: &Pair) -> Real {
        let v = minus(w, &self.center);
        &self.form(&v, &v) - &self.det_squared()
    }
}

/// A decided sign, zero included, or the decider's bound when it could not
/// decide within the caller's limits.
pub(super) enum Decided {
    Sign(Sign),
    Open(NotExact),
}

/// The caller's decision of a sign. A refusal (deadline, spent allowance,
/// undefined value) passes through with its own code.
pub(super) fn decide(value: &Real, dec: &mut Decider) -> Result<Decided, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Decided::Sign(Sign::Positive)),
        Outcome::Proven(StrictSign::Negative) => Ok(Decided::Sign(Sign::Negative)),
        Outcome::ProvenCoincident(_) => Ok(Decided::Sign(Sign::Zero)),
        Outcome::NotExact(bound) => Ok(Decided::Open(bound)),
        Outcome::Refused(refusal) => Err(refusal),
    }
}

/// What an exact carrier test proved about two pieces.
pub(super) enum Clear {
    /// The pieces are apart.
    Apart,
    /// The pieces cross.
    Cross,
    /// Nothing about the pieces; the bound is the decision that stopped.
    Open(Option<NotExact>),
    /// The test does not apply to these pieces: a tilted circle projects to
    /// an ellipse whose distance from another is not a radius.
    Inapplicable,
}

macro_rules! sign_or_open {
    ($value:expr, $dec:expr) => {
        match decide(&$value, $dec)? {
            Decided::Sign(sign) => sign,
            Decided::Open(bound) => return Ok(Clear::Open(Some(bound))),
        }
    };
}

/// A segment against the carrier of an arc: apart when it lies outside the
/// closed disk or inside the open one. Along the segment the disk equation
/// is `alpha s^2 + beta s + gamma` with `alpha >= 0`, so it is largest at an
/// end and smallest at an end or at its stationary point.
pub(super) fn segment_and_conic(
    conic: &Conic,
    [a, b]: [&Pair; 2],
    dec: &mut Decider,
) -> Result<Clear, Refusal> {
    let v = minus(a, &conic.center);
    let d = minus(b, a);
    let alpha = conic.form(&d, &d);
    let beta = &conic.form(&v, &d) + &conic.form(&v, &d);
    let gamma = &conic.form(&v, &v) - &conic.det_squared();
    let at_end = &(&alpha + &beta) + &gamma;
    let start = sign_or_open!(gamma, dec);
    let end = sign_or_open!(at_end, dec);
    match (start, end) {
        (Sign::Negative, Sign::Negative) => return Ok(Clear::Apart),
        (Sign::Positive, Sign::Positive) => {}
        _ => return Ok(Clear::Open(None)),
    }
    if sign_or_open!(beta, dec) != Sign::Negative {
        return Ok(Clear::Apart);
    }
    if sign_or_open!(&beta + &(&alpha + &alpha), dec) != Sign::Positive {
        return Ok(Clear::Apart);
    }
    let four = Real::from_i64(4);
    let lowest = &(&(&four * &alpha) * &gamma) - &beta.square();
    Ok(if sign_or_open!(lowest, dec) == Sign::Positive {
        Clear::Apart
    } else {
        Clear::Open(None)
    })
}

/// Two circles in planes parallel to the face's, so that each projects to
/// a circle of its own radius: apart when the squared distance of their
/// centres exceeds the squared sum of their radii, or is below the squared
/// difference.
pub(super) fn circles(
    [a, b]: [&catallax_shapes::Circle; 2],
    chart: &Chart<'_>,
    dec: &mut Decider,
) -> Result<Clear, Refusal> {
    let d = minus(&chart.point(&a.center), &chart.point(&b.center));
    let distance = &d[0].square() + &d[1].square();
    let sum = &a.radius_sq + &b.radius_sq;
    let product = &a.radius_sq.sqrt() * &b.radius_sq.sqrt();
    let twice = &product + &product;
    if sign_or_open!(&(&distance - &sum) - &twice, dec) == Sign::Positive {
        return Ok(Clear::Apart);
    }
    Ok(
        if sign_or_open!(&(&sum - &twice) - &distance, dec) == Sign::Positive {
            Clear::Apart
        } else {
            Clear::Open(None)
        },
    )
}

/// Whether a circle lies in a plane parallel to the face's, so that it
/// projects to a circle of its own radius. `None` when undecided.
pub(super) fn level(
    circle: &catallax_shapes::Circle,
    plane: &Plane,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let skew = circle.normal.cross(&plane.normal).norm_squared();
    Ok(match decide(&skew, dec)? {
        Decided::Sign(sign) => Some(sign == Sign::Zero),
        Decided::Open(_) => None,
    })
}

fn orientation(a: &Pair, b: &Pair, c: &Pair) -> Real {
    cross(&minus(b, a), &minus(c, a))
}

/// Two segments: apart when both ends of one lie strictly on one side of
/// the other's line, crossing when each pair of ends lies strictly on both
/// sides of the other's line.
pub(super) fn segments(
    [a, b]: [&Pair; 2],
    [c, d]: [&Pair; 2],
    dec: &mut Decider,
) -> Result<Clear, Refusal> {
    let first = [
        sign_or_open!(orientation(a, b, c), dec),
        sign_or_open!(orientation(a, b, d), dec),
    ];
    if first[0] == first[1] && first[0] != Sign::Zero {
        return Ok(Clear::Apart);
    }
    let second = [
        sign_or_open!(orientation(c, d, a), dec),
        sign_or_open!(orientation(c, d, b), dec),
    ];
    if second[0] == second[1] && second[0] != Sign::Zero {
        return Ok(Clear::Apart);
    }
    let strict = |[x, y]: [Sign; 2]| x != Sign::Zero && y != Sign::Zero && x != y;
    Ok(if strict(first) && strict(second) {
        Clear::Cross
    } else {
        Clear::Open(None)
    })
}

/// Whether `w` lies on the segment from `a` to `b`: on its line and
/// strictly between its ends. `None` when undecided.
pub(super) fn on_segment(
    [a, b]: [&Pair; 2],
    w: &Pair,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    match decide(&orientation(a, b, w), dec)? {
        Decided::Sign(Sign::Zero) => {}
        Decided::Sign(_) => return Ok(Some(false)),
        Decided::Open(_) => return Ok(None),
    }
    let d = minus(b, a);
    let dot = |v: &Pair| &(&v[0] * &d[0]) + &(&v[1] * &d[1]);
    let ahead = minus(w, a);
    let behind = minus(w, b);
    Ok(
        match (decide(&dot(&ahead), dec)?, decide(&dot(&behind), dec)?) {
            (Decided::Sign(Sign::Positive), Decided::Sign(Sign::Negative)) => Some(true),
            (Decided::Sign(_), Decided::Sign(_)) => Some(false),
            _ => None,
        },
    )
}
