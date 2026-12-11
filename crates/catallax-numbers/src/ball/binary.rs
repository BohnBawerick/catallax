//! Exact signed dyadics. Nonzero mantissas are odd; zero has exponent zero.

use crate::{Integer, Rational, Sign};
use num_bigint::BigInt;
use std::{
    cmp::Ordering,
    ops::{Add, Mul, Neg, Sub},
};

#[derive(Clone, Debug, PartialEq, Eq, catallax_numbers::Transfer)]
pub(super) struct Binary {
    mantissa: Integer,
    exponent: i64,
}
impl Binary {
    fn new(mut mantissa: Integer, mut exponent: i64) -> Self {
        if mantissa.is_zero() {
            exponent = 0;
        } else {
            let twos = mantissa.0.trailing_zeros().unwrap();
            if twos != 0 {
                mantissa.0 >>= twos;
                exponent += twos as i64;
            }
        }
        Self { mantissa, exponent }
    }

    pub(super) fn from_integer(value: Integer) -> Self {
        Self::new(value, 0)
    }

    pub(super) fn from_i128(value: i128) -> Self {
        if value == 0 {
            return Self::zero();
        }
        let twos = value.trailing_zeros();
        Self {
            mantissa: Integer(BigInt::from(value >> twos)),
            exponent: i64::from(twos),
        }
    }

    pub(super) fn from_rational(value: Rational) -> Self {
        let power = value.d.bit_length() - 1;
        debug_assert_eq!(value.d.0.trailing_zeros(), Some(power));
        Self::new(value.n, -(power as i64))
    }

    /// Whether it is negative, the words of its magnitude from the lowest,
    /// and its exponent.
    pub(super) fn parts(&self) -> (bool, impl Iterator<Item = u64> + '_, i64) {
        (
            self.mantissa.0.sign() == num_bigint::Sign::Minus,
            self.mantissa.0.magnitude().iter_u64_digits(),
            self.exponent,
        )
    }

    /// The dyadic of parts as [`Self::parts`] gives them: an odd magnitude,
    /// or zero with exponent zero.
    pub(super) fn from_parts(negative: bool, words: &[u64], exponent: i64) -> Self {
        let mut digits = Vec::with_capacity(2 * words.len());
        for word in words {
            digits.push(*word as u32);
            digits.push((*word >> 32) as u32);
        }
        let sign = if negative {
            num_bigint::Sign::Minus
        } else {
            num_bigint::Sign::Plus
        };
        Self {
            mantissa: Integer(BigInt::from_biguint(sign, num_bigint::BigUint::new(digits))),
            exponent,
        }
    }

    pub(super) fn expanded_bits(&self) -> u64 {
        self.mantissa
            .bit_length()
            .saturating_add(self.exponent.unsigned_abs())
            .saturating_add(1)
    }

    pub(super) fn to_rational(&self) -> Rational {
        if self.exponent >= 0 {
            Rational::from_integer(self.mantissa.mul_pow2(self.exponent as u64))
        } else {
            Rational {
                n: self.mantissa.clone(),
                d: Integer::one().mul_pow2(self.exponent.unsigned_abs()),
            }
        }
    }

    pub(super) fn into_rational(self) -> Rational {
        if self.exponent >= 0 {
            Rational::from_integer(Integer(self.mantissa.0 << self.exponent as u64))
        } else {
            Rational {
                n: self.mantissa,
                d: Integer::one().mul_pow2(self.exponent.unsigned_abs()),
            }
        }
    }

    pub(super) fn zero() -> Self {
        Self {
            mantissa: Integer::zero(),
            exponent: 0,
        }
    }

    pub(super) fn is_zero(&self) -> bool {
        self.mantissa.is_zero()
    }

    pub(super) fn sign(&self) -> Sign {
        self.mantissa.sign()
    }

    pub(super) fn abs(&self) -> Self {
        Self {
            mantissa: self.mantissa.abs(),
            exponent: self.exponent,
        }
    }

    pub(super) fn into_abs(self) -> Self {
        let mantissa = if self.mantissa.sign() == Sign::Negative {
            Integer(-self.mantissa.0)
        } else {
            self.mantissa
        };
        Self {
            mantissa,
            exponent: self.exponent,
        }
    }

    pub(super) fn abs_product(&self, other: &Self) -> Self {
        (self * other).into_abs()
    }

    pub(super) fn binary_exponent(&self) -> i64 {
        assert!(!self.is_zero());
        self.exponent + self.mantissa.bit_length() as i64 - 1
    }

    pub(super) fn fits_precision(&self, precision: u32) -> bool {
        self.mantissa.bit_length() <= u64::from(precision)
    }

    pub(super) fn mul_pow2(mut self, power: i64) -> Self {
        if !self.is_zero() {
            self.exponent += power;
        }
        self
    }

    pub(super) fn rounded(&self, precision: u32, upwards: bool) -> Self {
        let discard = self
            .mantissa
            .bit_length()
            .saturating_sub(u64::from(precision));
        if discard == 0 {
            return self.clone();
        }
        // The odd mantissa has a nonzero discarded part. Signed shifts floor;
        // nearest ties use the same positive-infinity convention as Ball.
        let mantissa = if upwards {
            (&self.mantissa.0 >> discard) + 1u32
        } else {
            ((&self.mantissa.0 >> (discard - 1)) + 1u32) >> 1u32
        };
        Self::new(Integer(mantissa), self.exponent + discard as i64)
    }

    /// Nearest midpoint and its exact absolute rounding error.
    pub(super) fn rounded_center(&self, precision: u32) -> (Self, Self) {
        let bits = self.mantissa.bit_length();
        let discard = bits - u64::from(precision);
        debug_assert!(discard > 0);
        if discard > 128 {
            let mid = self.rounded(precision, false);
            let error = (self - &mid).into_abs();
            return (mid, error);
        }

        let sign = self.mantissa.0.sign();
        let magnitude = self.mantissa.0.magnitude();
        let mut words = magnitude.iter_u64_digits();
        let low =
            u128::from(words.next().unwrap_or(0)) | (u128::from(words.next().unwrap_or(0)) << 64);
        let mask = u128::MAX >> (128 - discard);
        let tail = low & mask;
        let half = 1u128 << (discard - 1);
        let away = tail > half || (tail == half && self.sign() == Sign::Positive);
        let quotient = if bits <= 128 {
            ((low >> discard) + u128::from(away)).into()
        } else {
            let mut quotient = magnitude >> discard;
            if away {
                quotient += 1u32;
            }
            quotient
        };
        let mid = Self::new(
            Integer(BigInt::from_biguint(sign, quotient)),
            self.exponent + discard as i64,
        );
        // The error is odd at the original scale: the mantissa is odd and
        // the rounded value at that scale is a multiple of 2^discard.
        let error = if away {
            tail.wrapping_neg() & mask
        } else {
            tail
        };
        (
            mid,
            Self {
                mantissa: Integer(BigInt::from(error)),
                exponent: self.exponent,
            },
        )
    }

    pub(super) fn div_rounded(&self, denominator: &Self, precision: u32, upwards: bool) -> Self {
        debug_assert_eq!(denominator.sign(), Sign::Positive);
        debug_assert!(precision > 0);
        if self.is_zero() {
            return Self::zero();
        }
        if denominator.mantissa.bit_length() == 1 {
            return self
                .rounded(precision, upwards)
                .mul_pow2(-denominator.exponent);
        }
        let numerator = self.mantissa.0.magnitude();
        let divisor = denominator.mantissa.0.magnitude();
        let mut power = numerator.bits() as i64 - divisor.bits() as i64;
        let below = match power.cmp(&0) {
            Ordering::Equal => numerator < divisor,
            Ordering::Greater => numerator < &(divisor << power as u64),
            Ordering::Less => &(numerator << (-power) as u64) < divisor,
        };
        if below {
            power -= 1;
        }
        let shift = i64::from(precision) - power - 1;
        let divide = |numerator: &Integer, denominator: &Integer| {
            let (mut quotient, mut remainder) = numerator.div_rem_floor(denominator).unwrap();
            if !remainder.is_zero() {
                if !upwards {
                    remainder.0 <<= 1u32;
                }
                if upwards || remainder >= *denominator {
                    quotient.0 += 1u32;
                }
            }
            quotient
        };
        let mantissa = match shift.cmp(&0) {
            Ordering::Greater => {
                divide(&self.mantissa.mul_pow2(shift as u64), &denominator.mantissa)
            }
            Ordering::Less => divide(
                &self.mantissa,
                &denominator.mantissa.mul_pow2((-shift) as u64),
            ),
            Ordering::Equal => divide(&self.mantissa, &denominator.mantissa),
        };
        Self::new(mantissa, self.exponent - denominator.exponent - shift)
    }

    pub(super) fn cmp_abs(&self, other: &Self) -> Ordering {
        if self.is_zero() || other.is_zero() {
            return self
                .mantissa
                .0
                .magnitude()
                .cmp(other.mantissa.0.magnitude());
        }
        let magnitude = self.binary_exponent().cmp(&other.binary_exponent());
        if magnitude != Ordering::Equal {
            return magnitude;
        }
        match self.exponent.cmp(&other.exponent) {
            Ordering::Equal => self
                .mantissa
                .0
                .magnitude()
                .cmp(other.mantissa.0.magnitude()),
            Ordering::Less => self
                .mantissa
                .0
                .magnitude()
                .cmp(&(other.mantissa.0.magnitude() << (other.exponent - self.exponent) as u64)),
            Ordering::Greater => (self.mantissa.0.magnitude()
                << (self.exponent - other.exponent) as u64)
                .cmp(other.mantissa.0.magnitude()),
        }
    }

    fn add_sub(&self, other: &Self, subtract: bool) -> Self {
        if other.is_zero() {
            return self.clone();
        }
        if self.is_zero() {
            return if subtract { -other } else { other.clone() };
        }
        let exponent = self.exponent.min(other.exponent);
        let mantissa = match self.exponent.cmp(&other.exponent) {
            Ordering::Equal => {
                if subtract {
                    &self.mantissa.0 - &other.mantissa.0
                } else {
                    &self.mantissa.0 + &other.mantissa.0
                }
            }
            Ordering::Greater => {
                let mut value = &self.mantissa.0 << (self.exponent - exponent) as u64;
                if subtract {
                    value -= &other.mantissa.0;
                } else {
                    value += &other.mantissa.0;
                }
                value
            }
            Ordering::Less => {
                let shifted = &other.mantissa.0 << (other.exponent - exponent) as u64;
                if subtract {
                    &self.mantissa.0 - shifted
                } else {
                    shifted + &self.mantissa.0
                }
            }
        };
        Self::new(Integer(mantissa), exponent)
    }

    pub(super) fn add_sub_owned(self, mut other: Self, subtract: bool) -> Self {
        if other.is_zero() {
            return self;
        }
        if self.is_zero() {
            if subtract {
                other.mantissa.0 = -other.mantissa.0;
            }
            return other;
        }
        let exponent = self.exponent.min(other.exponent);
        let (mut left, mut right) = (self.mantissa.0, other.mantissa.0);
        match self.exponent.cmp(&other.exponent) {
            Ordering::Less => right <<= (other.exponent - exponent) as u64,
            Ordering::Greater => left <<= (self.exponent - exponent) as u64,
            Ordering::Equal => {}
        }
        let mantissa = if subtract { left - right } else { left + right };
        Self::new(Integer(mantissa), exponent)
    }
}
/// `Binary::rounded` of an i128 whose magnitude is at most 2^64, so the
/// result fits too. Arithmetic shifts floor like the signed big-integer ones.
pub(super) fn round_i128(value: i128, precision: u32, upwards: bool) -> i128 {
    debug_assert!(value.unsigned_abs() <= 1 << 64);
    if value == 0 {
        return 0;
    }
    let twos = value.trailing_zeros();
    let mantissa = value >> twos;
    let discard = (128 - mantissa.unsigned_abs().leading_zeros()).saturating_sub(precision);
    if discard == 0 {
        return value;
    }
    let mantissa = if upwards {
        (mantissa >> discard) + 1
    } else {
        ((mantissa >> (discard - 1)) + 1) >> 1
    };
    mantissa << (twos + discard)
}

/// `x / y` rounded to `precision` significant bits like `Binary::div_rounded`,
/// for `|x| < 2^63`, `0 < y < 2^62` and `precision <= 63`. Returns `(q, s, e)`:
/// the rounded value is `q 2^-s` and `|x - q 2^-s y| = e 2^-max(s, 0)`.
/// Every intermediate stays below 2^126.
pub(super) fn div_round_i128(x: i128, y: i128, precision: u32, upwards: bool) -> (i128, i64, i128) {
    debug_assert!(x.unsigned_abs() < 1 << 63 && 0 < y && y < 1 << 62 && precision <= 63);
    let bits = |v: u128| i64::from(128 - v.leading_zeros());
    let (a, b) = (x.unsigned_abs(), y.unsigned_abs());
    // floor(log2 |x / y|), as `div_rounded` finds it from the mantissas.
    let mut power = bits(a) - bits(b);
    let below = if power >= 0 {
        a < b << power
    } else {
        a << -power < b
    };
    if below {
        power -= 1;
    }
    let s = i64::from(precision) - power - 1;
    let (numerator, denominator) = if s >= 0 { (x << s, y) } else { (x, y << -s) };
    let mut q = numerator.div_euclid(denominator);
    let remainder = numerator.rem_euclid(denominator);
    if remainder != 0 && (upwards || 2 * remainder >= denominator) {
        q += 1;
    }
    (q, s, (numerator - q * denominator).abs())
}

impl Ord for Binary {
    fn cmp(&self, other: &Self) -> Ordering {
        let sign = self.sign().cmp(&other.sign());
        if sign != Ordering::Equal {
            return sign;
        }
        let magnitude = self.cmp_abs(other);
        if self.sign() == Sign::Negative {
            magnitude.reverse()
        } else {
            magnitude
        }
    }
}
impl PartialOrd for Binary {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Add for &Binary {
    type Output = Binary;
    fn add(self, other: Self) -> Binary {
        self.add_sub(other, false)
    }
}
impl Sub for &Binary {
    type Output = Binary;
    fn sub(self, other: Self) -> Binary {
        self.add_sub(other, true)
    }
}
impl Mul for &Binary {
    type Output = Binary;
    fn mul(self, other: Self) -> Binary {
        if self.is_zero() || other.is_zero() {
            Binary::zero()
        } else {
            Binary {
                mantissa: &self.mantissa * &other.mantissa,
                exponent: self.exponent + other.exponent,
            }
        }
    }
}
impl Neg for &Binary {
    type Output = Binary;
    fn neg(self) -> Binary {
        Binary {
            mantissa: -&self.mantissa,
            exponent: self.exponent,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn center_rounding_keeps_signed_ties_and_exact_residuals() {
        for discard in [1u32, 2, 63, 64, 65, 127, 128, 129] {
            let half = BigInt::from(1) << (discard - 1);
            for tail in [&half - 1u32, half.clone(), &half + 1u32] {
                for precision in [1u32, 64, 128] {
                    let upper = (BigInt::from(1) << precision) - 1u32;
                    let magnitude: BigInt = ((upper << discard) + &tail) | BigInt::from(1);
                    for mantissa in [magnitude.clone(), -magnitude] {
                        let center = Binary::new(Integer(mantissa), -97);
                        let expected = center.rounded(precision, false);
                        let (mid, error) = center.rounded_center(precision);
                        assert_eq!(mid, expected);
                        assert_eq!(error, (&center - &expected).into_abs());
                    }
                }
            }
        }
    }
}
