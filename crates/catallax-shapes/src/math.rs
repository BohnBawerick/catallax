//! Shared certified arithmetic for frames and polynomial definitions.

use crate::{Point3, Vector3};
use catallax_numbers::{
    Ball, Decider, Integer, MPoly, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign,
};

pub(crate) fn exact_sqrt(value: &Real) -> Real {
    fn integer_sqrt(n: &Integer) -> Option<Integer> {
        if n.sign() == Sign::Negative {
            return None;
        }
        if n.is_zero() {
            return Some(Integer::zero());
        }
        let mut x = Integer::one().mul_pow2(n.bit_length().div_ceil(2));
        loop {
            let y = (&x + &n.div_rem_floor(&x)?.0)
                .div_rem_floor(&Integer::from_i64(2))?
                .0;
            if y >= x {
                return (&x * &x == *n).then_some(x);
            }
            x = y;
        }
    }
    let rational = value
        .rational_ref()
        .and_then(|q| Rational::new(integer_sqrt(q.numerator())?, integer_sqrt(q.denominator())?));
    rational.map_or_else(|| value.sqrt(), Real::from)
}

pub(crate) fn validate(value: &Real, dec: &mut Decider) -> Result<(), Refusal> {
    if value.as_rational().is_none() {
        if value.is_known_defined() {
            dec.check_deadline()?;
        } else {
            dec.enclose(value, &Rational::one())?;
        }
    }
    Ok(())
}

pub(crate) fn validate_point(point: &Point3, dec: &mut Decider) -> Result<(), Refusal> {
    for value in [&point.x, &point.y, &point.z] {
        validate(value, dec)?;
    }
    Ok(())
}

pub(crate) fn validate_vector(vector: &Vector3, dec: &mut Decider) -> Result<(), Refusal> {
    for value in [&vector.x, &vector.y, &vector.z] {
        validate(value, dec)?;
    }
    Ok(())
}

pub(crate) fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    if let Some(value) = value.as_rational() {
        return Ok(value.sign());
    }
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(_) => Ok(Sign::Zero),
        Outcome::NotExact(n) => Err(Refusal::from(n)),
        Outcome::Refused(r) => Err(r),
    }
}

pub(crate) fn directions(
    axis: &Vector3,
    reference: &Vector3,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    for vector in [axis, reference] {
        if sign(&vector.norm_squared(), dec)? == Sign::Zero {
            return Err(Refusal::new("shapes.zero-vector", "direction is zero"));
        }
    }
    Ok(())
}

pub(crate) fn perpendicular(
    axis: &Vector3,
    reference: &Vector3,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if sign(&axis.dot(reference), dec)? != Sign::Zero {
        return Err(Refusal::new(
            "shapes.not-perpendicular",
            "reference direction is not perpendicular",
        ));
    }
    Ok(())
}

pub(crate) fn positive(value: &Real, code: &'static str, dec: &mut Decider) -> Result<(), Refusal> {
    if sign(value, dec)? != Sign::Positive {
        return Err(Refusal::new(code, "parameter must be positive"));
    }
    Ok(())
}

pub(crate) fn displacement(origin: &Point3) -> [RealPoly; 3] {
    let coordinates = [&origin.x, &origin.y, &origin.z];
    if let Some(origin) = origin.as_rational() {
        let coordinates = [origin.x, origin.y, origin.z];
        return std::array::from_fn(|i| {
            RealPoly::from(MPoly::var(3, i) - MPoly::constant(3, coordinates[i].clone()))
        });
    }
    std::array::from_fn(|i| RealPoly::var(3, i) - RealPoly::constant(3, coordinates[i].clone()))
}

pub(crate) fn dot(p: &[RealPoly; 3], v: &Vector3) -> RealPoly {
    p[0].scale(&v.x) + p[1].scale(&v.y) + p[2].scale(&v.z)
}

pub(crate) fn norm(p: &[RealPoly; 3]) -> RealPoly {
    &p[0] * &p[0] + &p[1] * &p[1] + &p[2] * &p[2]
}

pub(crate) fn cross(p: &[RealPoly; 3], v: &Vector3) -> [RealPoly; 3] {
    [
        p[1].scale(&v.z) - p[2].scale(&v.y),
        p[2].scale(&v.x) - p[0].scale(&v.z),
        p[0].scale(&v.y) - p[1].scale(&v.x),
    ]
}

pub(crate) fn ball(r: &Rational, precision: u32) -> Ball {
    Ball::from_rational(r, precision)
}

pub(crate) fn point(p: &Point3, precision: u32, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&p.x, precision)?,
        dec.enclose_at(&p.y, precision)?,
        dec.enclose_at(&p.z, precision)?,
    ])
}

/// [`point`], reading rational coordinates by arithmetic alone.
pub(crate) fn read_point(p: &Point3, precision: u32, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.ball_at(&p.x, precision)?,
        dec.ball_at(&p.y, precision)?,
        dec.ball_at(&p.z, precision)?,
    ])
}

/// A fresh query point: charged, and refused above the caller's precision.
pub(crate) fn budgeted_point(
    p: &Point3,
    precision: u32,
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_budgeted_at(&p.x, precision)?,
        dec.enclose_budgeted_at(&p.y, precision)?,
        dec.enclose_budgeted_at(&p.z, precision)?,
    ])
}

/// A fresh query vector, under the same limits as [`budgeted_point`].
pub(crate) fn budgeted_vector(
    v: &Vector3,
    precision: u32,
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_budgeted_at(&v.x, precision)?,
        dec.enclose_budgeted_at(&v.y, precision)?,
        dec.enclose_budgeted_at(&v.z, precision)?,
    ])
}

fn rational_squared_norm(v: &[&Rational; 3]) -> Rational {
    v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
}

fn rational_unit(v: [&Rational; 3], precision: u32) -> [Ball; 3] {
    let n = rational_squared_norm(&v);
    v.map(|c| {
        let magnitude = ball(&(&(c * c) / &n), precision)
            .sqrt()
            .expect("nonnegative squared component");
        if c.sign() == Sign::Negative {
            -magnitude
        } else {
            magnitude
        }
    })
}

pub(crate) fn unit(v: &Vector3, precision: u32, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    if let Some(rational) = v.rational_components() {
        return Ok(rational_unit(rational, precision));
    }
    let length = v.norm_squared().sqrt();
    Ok([
        dec.enclose_at(&(&v.x / &length), precision)?,
        dec.enclose_at(&(&v.y / &length), precision)?,
        dec.enclose_at(&(&v.z / &length), precision)?,
    ])
}

pub(crate) fn frame(
    axis: &Vector3,
    reference: &Vector3,
    precision: u32,
    dec: &Decider,
) -> Result<[[Ball; 3]; 3], Refusal> {
    Ok([
        unit(reference, precision, dec)?,
        unit(&axis.cross(reference), precision, dec)?,
        unit(axis, precision, dec)?,
    ])
}

pub(crate) fn add(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    std::array::from_fn(|i| &a[i] + &b[i])
}
pub(crate) fn scale(a: &[Ball; 3], c: &Ball) -> [Ball; 3] {
    std::array::from_fn(|i| &a[i] * c)
}

// Exact affine bounds preserve tiny local coordinates at large rational offsets.
fn rational_project(
    p: &[Ball; 3],
    origin: Option<&[&Rational; 3]>,
    dir: &[&Rational; 3],
    precision: u32,
    length: &Ball,
) -> Ball {
    let mut lo = Rational::zero();
    let mut hi = Rational::zero();
    for (i, (b, c)) in p.iter().zip(dir.iter().copied()).enumerate() {
        let (low, high) = (b.lo(), b.hi());
        let (low, high) = match origin {
            Some(o) => (&low - o[i], &high - o[i]),
            None => (low, high),
        };
        let a = &low * c;
        let z = &high * c;
        let (lower, upper) = if a <= z { (a, z) } else { (z, a) };
        lo = lo + lower;
        hi = hi + upper;
    }
    let numerator = ball(&lo, precision).hull(&ball(&hi, precision));
    numerator
        .checked_div(length)
        .expect("positive length enclosure")
}

pub(crate) fn project(
    p: &[Ball; 3],
    origin: &Point3,
    dir: &Vector3,
    precision: u32,
    dec: &Decider,
) -> Result<Ball, Refusal> {
    let [projected] = project_many([(p, true)], origin, dir, precision, dec)?;
    Ok(projected)
}

// Enclose the axis and its origin once. Points are translated; displacement
// vectors are not. The first point is the ordinary chart-inverse sample.
pub(crate) fn project_many<const N: usize>(
    inputs: [(&[Ball; 3], bool); N],
    origin: &Point3,
    dir: &Vector3,
    precision: u32,
    dec: &Decider,
) -> Result<[Ball; N], Refusal> {
    if let (Some(origin), Some(dir)) = (origin.rational_components(), dir.rational_components()) {
        let length = ball(&rational_squared_norm(&dir), precision)
            .sqrt()
            .expect("positive squared length");
        return Ok(inputs.map(|(p, translate)| {
            rational_project(p, translate.then_some(&origin), &dir, precision, &length)
        }));
    }
    let origin = point(origin, precision, dec)?;
    let dir = unit(dir, precision, dec)?;
    Ok(inputs.map(|(p, translate)| {
        (0..3).fold(ball(&Rational::zero(), precision), |sum, i| {
            if translate {
                &sum + &(&(&p[i] - &origin[i]) * &dir[i])
            } else {
                &sum + &(&p[i] * &dir[i])
            }
        })
    }))
}

pub(crate) fn sqrt_upper(r: &Rational) -> Rational {
    ball(r, 64).sqrt().expect("nonnegative bound").hi()
}

pub(crate) fn rational_norm_squared(v: &Vector3) -> Option<Rational> {
    v.rational_components().map(|v| rational_squared_norm(&v))
}

pub(crate) fn inverse_length_upper(v: &Vector3, dec: &Decider) -> Result<Rational, Refusal> {
    if let Some(norm) = rational_norm_squared(v) {
        return Ok(sqrt_upper(&norm.recip().expect("nonzero direction")));
    }
    let inverse = &Real::one() / &v.norm_squared().sqrt();
    Ok(dec.enclose_at(&inverse, 64)?.hi())
}

#[cfg(test)]
mod domain_tests {
    use super::*;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};
    use std::time::{Duration, Instant};

    #[test]
    fn known_domains_do_not_need_unit_width_coordinates() {
        let root = Real::from_i64(2).sqrt();
        let value = root * Real::from(Rational::parse("1e1000").unwrap());
        assert!(value.is_known_defined());
        let (result, work) = with_operation_budget(10, || {
            validate(
                &value,
                &mut Decider::new(BudgetPolicy {
                    max_precision_bits: 64,
                    max_work: 10,
                }),
            )
        });
        result.unwrap();
        assert!(!work.exhausted);
        assert!(work.used <= 10);
    }

    #[test]
    fn inconclusive_domains_still_get_the_full_decision() {
        let bad = Real::from_i64(-1).sqrt();
        for value in [
            bad.clone(),
            bad.clone() * Real::zero(),
            &bad - &bad,
            Real::one() / Real::zero(),
        ] {
            assert!(!value.is_known_defined());
            assert!(validate(&value, &mut Decider::default()).is_err());
        }
        let tiny = Real::one()
            / (Real::from_i64(2).sqrt()
                - Real::from(
                    Rational::parse("1.4142135623730950488016887242096980785696").unwrap(),
                ));
        assert!(!tiny.is_known_defined());
        validate(&tiny, &mut Decider::default()).unwrap();
    }

    #[test]
    fn known_domain_validation_keeps_deadlines_and_request_limits() {
        let value = Real::from_i64(2).sqrt();
        let mut dec = Decider::default();
        dec.set_deadline(Some(Instant::now() - Duration::from_secs(1)));
        assert_eq!(
            validate(&value, &mut dec).unwrap_err().code,
            "numbers.deadline"
        );
        let (result, work) = with_operation_budget(0, || validate(&value, &mut Decider::default()));
        assert!(result.is_err());
        assert!(work.exhausted);
    }
}

/// A starved decision must reach the caller with its code and bound intact,
/// whatever code this wrapper reports. See docs/NOT-EXACT-INVENTORY.md.
#[cfg(test)]
mod undecided_evidence {
    use super::*;
    use catallax_numbers::{BudgetPolicy, Decider, NotExact, Outcome, Real};

    fn starved() -> Decider {
        Decider::new(BudgetPolicy {
            max_precision_bits: 64,
            max_work: 0,
        })
    }

    fn undecided(value: &Real) -> NotExact {
        match starved().sign(value) {
            Outcome::NotExact(decision) => decision,
            other => panic!("an empty allowance must stop undecided: {other:?}"),
        }
    }

    #[test]
    fn shapes_sign_keeps_the_decision() {
        let value = Real::from(2).sqrt();
        let decision = undecided(&value);
        let refusal = sign(&value, &mut starved()).unwrap_err();
        assert_eq!(refusal.code, decision.code);
        assert_eq!(refusal.undecided(), Some(&decision));
    }
}
