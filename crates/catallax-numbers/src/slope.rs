//! The slope of a wall asked for in degrees.
//!
//! A drafted wall or a hole's cone is given by an angle, and its geometry
//! holds that angle's sine, cosine and tangent. Those are algebraic numbers
//! whose degree grows with the angle's denominator: 16 at 3 degrees, 48 at 1
//! and 96 at 1/2. Every later exact decision about the wall pays for the
//! degree, although the angle is only a number somebody typed.
//!
//! The points `((1 - t^2) / (1 + t^2), 2t / (1 + t^2))` with rational `t`, the
//! tangent of half the angle, are rational and dense on the unit circle. So a
//! wall is built at the rational point just past the asked angle, and is exact
//! from there on. The angle built is never below the one asked, and exceeds it
//! by less than one part in `2^55`, under the last digit of a binary64 number.
//! [`WallSlope::excess_degrees`] bounds the difference.
//!
//! An angle whose tangent is rational or a single square root is a multiple of
//! 15 or 22.5 degrees. Those are cheap to keep and stay as asked.
//!
//! Turns are different: copies of a pattern must close exactly after a whole
//! turn, so they keep [`sin_cos_degrees`].

use crate::{Ball, Decider, Rational, Real, Refusal, Sign, sin_cos_degrees};

/// The half-angle tangent exceeds the asked one by at most this power of two
/// of itself.
const SHARE: i64 = -56;
/// First working precision of the tangent's enclosure.
const PRECISION: u32 = 128;
/// Precision past which an angle is too small to place.
const MAX_PRECISION: u32 = 4096;

/// The exact slope a wall is built at for an angle in degrees.
#[derive(Clone, Debug)]
pub struct WallSlope {
    asked: Rational,
    sine: Real,
    cosine: Real,
    excess: Rational,
}

impl WallSlope {
    /// The slope for an angle from the pull direction or cone axis, strictly
    /// between -90 and 90 degrees. Opposite angles give opposite slopes.
    pub fn new(degrees: &Rational, dec: &mut Decider) -> Result<Self, Refusal> {
        let size = degrees.abs();
        if size >= Rational::from_i64(90) {
            return Err(Refusal::new(
                "numbers.slope-angle",
                "a wall's angle must lie strictly between -90 and 90 degrees",
            ));
        }
        if kept(&size) {
            let [sine, cosine] = sin_cos_degrees(degrees, dec)?;
            return Ok(Self {
                asked: degrees.clone(),
                sine,
                cosine,
                excess: Rational::zero(),
            });
        }
        let (half, lower) = half_tangent(&size, dec)?;
        // The built angle is 2 atan(half) and the asked one at least
        // 2 atan(lower). An arc tangent grows no faster than its argument,
        // and a radian is less than 57.5 degrees.
        let excess = &(&half - &lower) * &Rational::from_i64(115);
        let square = &half * &half;
        let whole = &Rational::one() + &square;
        let sine = &(&half + &half) / &whole;
        Ok(Self {
            asked: degrees.clone(),
            sine: if degrees.sign() == Sign::Negative {
                -sine
            } else {
                sine
            }
            .into(),
            cosine: (&(&Rational::one() - &square) / &whole).into(),
            excess,
        })
    }

    /// The angle asked for, in degrees.
    pub fn asked_degrees(&self) -> &Rational {
        &self.asked
    }

    /// The built angle is at least the asked one in size, and larger by at
    /// most this many degrees. Zero when the wall has exactly the asked angle.
    pub fn excess_degrees(&self) -> &Rational {
        &self.excess
    }

    /// Sine of the built angle, with the asked angle's sign.
    pub fn sine(&self) -> &Real {
        &self.sine
    }

    /// Cosine of the built angle.
    pub fn cosine(&self) -> &Real {
        &self.cosine
    }

    /// Tangent of the built angle.
    pub fn tangent(&self, dec: &mut Decider) -> Result<Real, Refusal> {
        if !self.excess.is_zero() {
            return Ok(&self.sine / &self.cosine);
        }
        // Twice a kept angle has the simpler sine and cosine.
        let [sine, cosine] = sin_cos_degrees(&(&self.asked * &Rational::from_i64(2)), dec)?;
        Ok(&sine / &(&Real::one() + &cosine))
    }
}

/// Whether the tangent of an acute angle is rational or a single square root.
/// The tangent of `pi k / n` in lowest terms has degree at most two exactly for
/// `n` dividing 8 or 12.
fn kept(degrees: &Rational) -> bool {
    [
        degrees / &Rational::from_i64(15),
        degrees * &Rational::from_ratio(2, 45).expect("fixed denominator"),
    ]
    .iter()
    .any(|steps| steps.is_integer())
}

/// The simplest rational just above the tangent of half the angle, and a lower
/// bound of that tangent.
fn half_tangent(degrees: &Rational, dec: &mut Decider) -> Result<(Rational, Rational), Refusal> {
    let mut precision = PRECISION;
    while precision <= MAX_PRECISION {
        let found = dec.charge_counted(|_| {
            let turn = degrees / &Rational::from_i64(360);
            let half = Ball::from_rational(&turn, precision) * Ball::pi(precision);
            let tangent = half.sin().checked_div(&half.cos())?;
            let (low, high) = (tangent.lo(), tangent.hi());
            if low.sign() != Sign::Positive || &high - &low > low.mul_pow2(SHARE - 4) {
                return None;
            }
            let limit = &high + &high.mul_pow2(SHARE);
            Some((Rational::simplest_between(&high, &limit)?, low))
        })?;
        if let Some(found) = found {
            return Ok(found);
        }
        precision *= 2;
    }
    Err(Refusal::new(
        "numbers.budget-exhausted",
        "the angle is too small to place a wall slope",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Outcome, StrictSign};

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    #[test]
    fn a_built_slope_is_rational_and_just_past_the_asked_angle() {
        let mut dec = Decider::default();
        for text in [
            "1/1000000",
            "0.25",
            "0.5",
            "1",
            "3",
            "7.3",
            "10",
            "41",
            "59",
            "89.9",
        ] {
            let asked = q(text);
            let slope = WallSlope::new(&asked, &mut dec).unwrap();
            let sine = slope.sine().as_rational().unwrap();
            let cosine = slope.cosine().as_rational().unwrap();
            assert_eq!(&(&sine * &sine) + &(&cosine * &cosine), Rational::one());
            // Compare with an independent enclosure of the asked tangent.
            let angle = Ball::from_rational(&(&asked / &q("180")), 256) * Ball::pi(256);
            let tangent = angle.sin().checked_div(&angle.cos()).unwrap();
            let built = slope.tangent(&mut dec).unwrap().as_rational().unwrap();
            assert!(built > tangent.hi(), "{text}: below the asked angle");
            let end = &asked + slope.excess_degrees();
            let angle = Ball::from_rational(&(&end / &q("180")), 256) * Ball::pi(256);
            let limit = angle.sin().checked_div(&angle.cos()).unwrap();
            assert!(built < limit.lo(), "{text}: past the stated excess");
            assert!(slope.excess_degrees() < &asked.mul_pow2(-53), "{text}");
            assert!(built.denominator().bit_length() < 90, "{text}");

            let opposite = WallSlope::new(&-&asked, &mut dec).unwrap();
            assert_eq!(opposite.sine().as_rational().unwrap(), -sine);
            assert_eq!(opposite.cosine().as_rational().unwrap(), cosine);
        }
    }

    #[test]
    fn angles_with_simple_tangents_stay_as_asked() {
        let mut dec = Decider::default();
        for text in ["0", "15", "22.5", "30", "45", "60", "67.5", "75", "-45"] {
            let slope = WallSlope::new(&q(text), &mut dec).unwrap();
            assert!(slope.excess_degrees().is_zero());
            let [sine, cosine] = sin_cos_degrees(&q(text), &mut dec).unwrap();
            let tangent = slope.tangent(&mut dec).unwrap();
            assert!(matches!(
                dec.sign(&(&(&tangent * &cosine) - &sine)),
                Outcome::ProvenCoincident(_)
            ));
            assert!(matches!(
                dec.sign(slope.cosine()),
                Outcome::Proven(StrictSign::Positive)
            ));
        }
        for text in ["90", "-90", "120"] {
            assert_eq!(
                WallSlope::new(&q(text), &mut dec).unwrap_err().code,
                "numbers.slope-angle"
            );
        }
    }
}
