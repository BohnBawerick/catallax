//! The exact turn built for an angle asked for in degrees.
//!
//! An angle is a number somebody typed. Its sine and cosine are algebraic
//! numbers whose degree grows with the angle's denominator: the tangent has
//! degree 16 at 3 degrees, 48 at 1 and 96 at 1/2, and every later exact
//! decision pays for that degree.
//!
//! The points `((1 - t^2) / (1 + t^2), 2t / (1 + t^2))` with rational `t`, the
//! tangent of half the angle, are rational and dense on the unit circle. So an
//! angle that need not close a circle is built at the rational point just past
//! it, less than one part in `2^55` away, and is exact from there on.
//!
//! An [`Angle`] is an exact turn by a rational number of degrees followed by
//! such a rational turn. Angles add and multiply exactly, so sums and multiples
//! of built angles are the built sums and multiples. Which angles must be
//! exact, and which are sums of others, is for the caller that sees them all.

use crate::{Ball, Decider, Rational, Real, Refusal, Sign, sin_cos_degrees};

/// The half-angle tangent exceeds the asked one by at most this power of two
/// of itself.
const SHARE: i64 = -56;
/// First working precision of the tangent's enclosure.
const PRECISION: u32 = 128;
/// Precision past which an angle is too near a quarter turn to place.
const MAX_PRECISION: u32 = 4096;

/// A turn asked for in degrees and the exact turn built for it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Angle {
    asked: Rational,
    /// Degrees of the part kept as an exact algebraic turn.
    exact: Rational,
    /// Cosine and sine of the rational part.
    point: [Rational; 2],
    /// Bounds of the built angle less the asked one, in degrees.
    difference: [Rational; 2],
}

impl Angle {
    /// The turn by exactly this many degrees.
    pub fn exact(degrees: &Rational) -> Self {
        Self {
            asked: degrees.clone(),
            exact: degrees.clone(),
            point: [Rational::one(), Rational::zero()],
            difference: [Rational::zero(), Rational::zero()],
        }
    }

    /// The rational turn at or just past this many degrees in size, or the
    /// exact turn where [`Self::is_simple`] holds. Opposite angles give
    /// opposite turns, and the result depends on the angle alone.
    pub fn near(degrees: &Rational, dec: &mut Decider) -> Result<Self, Refusal> {
        if Self::is_simple(degrees) {
            return Ok(Self::exact(degrees));
        }
        let quarter = Rational::from_i64(90);
        let size = degrees.abs();
        let quarters = &quarter * &Rational::from((&size / &quarter).floor());
        let rest = &size - &quarters;
        let (half, lower) = half_tangent(&rest, dec)?;
        // The built angle is 2 atan(half) and the asked one at least
        // 2 atan(lower). An arc tangent grows no faster than its argument,
        // and a radian is less than 57.5 degrees.
        let excess = &(&half - &lower) * &Rational::from_i64(115);
        let square = &half * &half;
        let whole = &Rational::one() + &square;
        let angle = Self {
            asked: size,
            exact: quarters,
            point: [
                &(&Rational::one() - &square) / &whole,
                &(&half + &half) / &whole,
            ],
            difference: [Rational::zero(), excess],
        };
        Ok(if degrees.sign() == Sign::Negative {
            angle.reversed()
        } else {
            angle
        })
    }

    /// Whether the angle's tangent is rational or a single square root: the
    /// tangent of `pi k / n` in lowest terms has degree at most two exactly for
    /// `n` dividing 8 or 12. Those angles are cheap to keep exact.
    pub fn is_simple(degrees: &Rational) -> bool {
        [
            degrees / &Rational::from_i64(15),
            degrees * &Rational::from_ratio(2, 45).expect("fixed denominator"),
        ]
        .iter()
        .any(Rational::is_integer)
    }

    /// The angle asked for, in degrees.
    pub fn asked_degrees(&self) -> &Rational {
        &self.asked
    }

    /// The built angle less the asked one lies between these, in degrees.
    /// Both are zero when the angle is built exactly as asked.
    pub fn difference_degrees(&self) -> &[Rational; 2] {
        &self.difference
    }

    /// Whether the built angle is exactly the asked one.
    pub fn is_exact(&self) -> bool {
        self.exact == self.asked
    }

    /// The same turn the other way.
    pub fn reversed(&self) -> Self {
        self.times(-1)
    }

    /// This turn made `count` times, backwards when negative.
    pub fn times(&self, count: i64) -> Self {
        let factor = Rational::from_i64(count);
        let [cosine, sine] = &self.point;
        let base = if count < 0 {
            [cosine.clone(), -sine]
        } else {
            self.point.clone()
        };
        let mut difference = self.difference.each_ref().map(|bound| bound * &factor);
        if count < 0 {
            difference.reverse();
        }
        Self {
            asked: &self.asked * &factor,
            exact: &self.exact * &factor,
            point: power(base, count.unsigned_abs()),
            difference,
        }
        .settled()
    }

    /// Rational parts that cancel leave no difference.
    fn settled(mut self) -> Self {
        if self.is_exact() {
            self.difference = [Rational::zero(), Rational::zero()];
        }
        self
    }

    /// This turn followed by `other`.
    pub fn then(&self, other: &Self) -> Self {
        Self {
            asked: &self.asked + &other.asked,
            exact: &self.exact + &other.exact,
            point: compose(&self.point, &other.point),
            difference: std::array::from_fn(|i| &self.difference[i] + &other.difference[i]),
        }
        .settled()
    }

    /// Exact sine and cosine of the built angle, in that order.
    pub fn sin_cos(&self, dec: &mut Decider) -> Result<[Real; 2], Refusal> {
        let [sine, cosine] = sin_cos_degrees(&self.exact, dec)?;
        let [c, s] = &self.point;
        if s.is_zero() && *c == Rational::one() {
            return Ok([sine, cosine]);
        }
        if let (Some(sine), Some(cosine)) = (sine.rational_ref(), cosine.rational_ref()) {
            let [cosine, sine] = compose(&[cosine.clone(), sine.clone()], &self.point);
            return Ok([sine.into(), cosine.into()]);
        }
        let [c, s] = [c, s].map(|value| Real::from(value.clone()));
        Ok([
            &(&sine * &c) + &(&cosine * &s),
            &(&cosine * &c) - &(&sine * &s),
        ])
    }

    /// Exact tangent of the built angle, which must not be a quarter turn.
    pub fn tangent(&self, dec: &mut Decider) -> Result<Real, Refusal> {
        if self.is_exact() {
            // Twice a simple angle has the simpler sine and cosine.
            let [sine, cosine] = sin_cos_degrees(&(&self.exact + &self.exact), dec)?;
            return Ok(&sine / &(&Real::one() + &cosine));
        }
        let [sine, cosine] = self.sin_cos(dec)?;
        Ok(&sine / &cosine)
    }
}

fn compose([c, s]: &[Rational; 2], [d, t]: &[Rational; 2]) -> [Rational; 2] {
    [&(c * d) - &(s * t), &(s * d) + &(c * t)]
}

fn power(mut base: [Rational; 2], mut count: u64) -> [Rational; 2] {
    let mut result = [Rational::one(), Rational::zero()];
    while count != 0 {
        if count & 1 != 0 {
            result = compose(&result, &base);
        }
        count >>= 1;
        if count != 0 {
            base = compose(&base, &base);
        }
    }
    result
}

/// The simplest rational just above the tangent of half an acute angle, below
/// one, and a lower bound of that tangent.
fn half_tangent(degrees: &Rational, dec: &mut Decider) -> Result<(Rational, Rational), Refusal> {
    let one = Rational::one();
    let mut precision = PRECISION;
    while precision <= MAX_PRECISION {
        let found = dec.charge_counted(|_| {
            let turn = degrees / &Rational::from_i64(360);
            let half = Ball::from_rational(&turn, precision) * Ball::pi(precision);
            let tangent = half.sin().checked_div(&half.cos())?;
            let (low, high) = (tangent.lo(), tangent.hi());
            if low.sign() != Sign::Positive || high >= one || &high - &low > low.mul_pow2(SHARE - 4)
            {
                return None;
            }
            // Stay short of a quarter turn, by half of what is left to it.
            let limit = (&high + &high.mul_pow2(SHARE)).min((&high + &one).mul_pow2(-1));
            Some((Rational::simplest_between(&high, &limit)?, low))
        })?;
        if let Some(found) = found {
            return Ok(found);
        }
        precision *= 2;
    }
    Err(Refusal::new(
        "numbers.angle-precision",
        "the angle is too near a multiple of 90 degrees to place",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Outcome, StrictSign};

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }
    fn tangent(degrees: &Rational) -> Ball {
        let angle = Ball::from_rational(&(degrees / &q("180")), 512) * Ball::pi(512);
        angle.sin().checked_div(&angle.cos()).unwrap()
    }

    #[test]
    fn a_near_angle_is_rational_and_just_past_the_asked_one() {
        let mut dec = Decider::default();
        for text in [
            "1/1000000",
            "0.25",
            "1",
            "3",
            "7.3",
            "20",
            "41",
            "59",
            "89.9",
            "89.99999999999999",
            "89.9999999999999999999999",
        ] {
            let asked = q(text);
            let angle = Angle::near(&asked, &mut dec).unwrap();
            let [sine, cosine] = angle.sin_cos(&mut dec).unwrap();
            let (sine, cosine) = (sine.as_rational().unwrap(), cosine.as_rational().unwrap());
            assert!(cosine > q("0"), "{text}: reached a quarter turn");
            assert_eq!(&(&sine * &sine) + &(&cosine * &cosine), q("1"));
            let built = &sine / &cosine;
            assert!(
                built > tangent(&asked).hi(),
                "{text}: below the asked angle"
            );
            let [low, high] = angle.difference_degrees();
            assert!(low.is_zero() && *high < asked.mul_pow2(-53), "{text}");
            if asked < q("89") {
                assert!(
                    built < tangent(&(&asked + high)).lo(),
                    "{text}: past its bound"
                );
            }
            assert_eq!(Angle::near(&-&asked, &mut dec).unwrap(), angle.reversed());
        }
    }

    #[test]
    fn simple_angles_stay_exact() {
        let mut dec = Decider::default();
        for text in ["0", "15", "22.5", "45", "-60", "67.5", "90", "225", "360"] {
            let angle = Angle::near(&q(text), &mut dec).unwrap();
            assert!(angle.is_exact());
            let expected = sin_cos_degrees(&q(text), &mut dec).unwrap();
            for (value, expected) in angle.sin_cos(&mut dec).unwrap().iter().zip(&expected) {
                assert!(matches!(
                    dec.sign(&(value - expected)),
                    Outcome::ProvenCoincident(_)
                ));
            }
        }
        let tangent = Angle::exact(&q("60")).tangent(&mut dec).unwrap();
        assert!(matches!(
            dec.sign(&tangent),
            Outcome::Proven(StrictSign::Positive)
        ));
    }

    #[test]
    fn built_angles_add_and_multiply_exactly() {
        let mut dec = Decider::default();
        let three = Angle::near(&q("3"), &mut dec).unwrap();
        let hundred = Angle::near(&q("100"), &mut dec).unwrap();
        assert_eq!(three.times(5), three.times(2).then(&three.times(3)));
        assert_eq!(*three.times(5).asked_degrees(), q("15"));
        let back = three.then(&hundred).then(&three.reversed());
        assert_eq!(
            back.sin_cos(&mut dec).unwrap()[0].as_rational(),
            hundred.sin_cos(&mut dec).unwrap()[0].as_rational()
        );
        // An exact turn and a rational one still make one angle.
        let mixed = Angle::exact(&q("60")).then(&three);
        let [sine, cosine] = mixed.sin_cos(&mut dec).unwrap();
        let unit = &sine.square() + &cosine.square();
        assert!(matches!(
            dec.sign(&(&unit - &Real::one())),
            Outcome::ProvenCoincident(_)
        ));
    }
}
