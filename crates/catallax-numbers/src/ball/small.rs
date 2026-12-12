//! Ball sums and products in machine words.
//!
//! A [`Ball`] keeps its midpoint and radius as big integers, and each of its
//! operations allocates several of them. At a working precision of a hundred
//! bits or so the arithmetic itself is a few words. These are the same
//! operations on arrays of words: a result is the ball [`Ball`] returns, bit
//! for bit, or `None` where an intermediate does not fit the words and the
//! caller has to ask [`Ball`].
//!
//! Each step follows the one it stands in for: `Binary` for the exact
//! dyadics, `Ball::round_center_radius` for the rounding, `Ball::add`,
//! `Ball::sub` and `Ball::mul` for the operations. A change to one of those
//! has to be made here as well, and the tests below compare the two on
//! random balls.

use super::{Ball, SERIES_RECIPROCALS, binary::Binary};
use crate::Integer;
use std::cmp::Ordering;

/// Words an intermediate may take: the exact centre of a product of two
/// balls is about four times the working precision wide.
const WORDS: usize = 12;
/// Words a midpoint or a radius is kept in.
const KEPT: usize = 3;

/// An unsigned integer of at most [`WORDS`] words. The first `len` words
/// are in use, the highest of them is not zero and the rest are.
#[derive(Clone, Copy)]
struct Wide {
    words: [u64; WORDS],
    len: usize,
}

impl Wide {
    const ZERO: Self = Self {
        words: [0; WORDS],
        len: 0,
    };

    fn one() -> Self {
        let mut one = Self::ZERO;
        one.words[0] = 1;
        one.len = 1;
        one
    }

    fn is_zero(&self) -> bool {
        self.len == 0
    }

    fn trimmed(mut self) -> Self {
        while self.len > 0 && self.words[self.len - 1] == 0 {
            self.len -= 1;
        }
        self
    }

    fn bits(&self) -> u64 {
        match self.len {
            0 => 0,
            len => 64 * len as u64 - u64::from(self.words[len - 1].leading_zeros()),
        }
    }

    /// Of a value that is not zero.
    fn trailing_zeros(&self) -> u64 {
        for (index, word) in self.words[..self.len].iter().enumerate() {
            if *word != 0 {
                return 64 * index as u64 + u64::from(word.trailing_zeros());
            }
        }
        0
    }

    fn shl(&self, by: u64) -> Option<Self> {
        if self.len == 0 || by == 0 {
            return Some(*self);
        }
        if self.bits().checked_add(by)? > 64 * WORDS as u64 {
            return None;
        }
        let (whole, part) = ((by / 64) as usize, (by % 64) as u32);
        let mut out = Self::ZERO;
        out.len = whole + self.len;
        if part == 0 {
            out.words[whole..out.len].copy_from_slice(&self.words[..self.len]);
        } else {
            let mut carry = 0;
            for index in 0..self.len {
                let word = self.words[index];
                out.words[whole + index] = (word << part) | carry;
                carry = word >> (64 - part);
            }
            if carry != 0 {
                out.words[out.len] = carry;
                out.len += 1;
            }
        }
        Some(out)
    }

    /// The floor of `self / 2^by`.
    fn shr(&self, by: u64) -> Self {
        let (whole, part) = ((by / 64) as usize, (by % 64) as u32);
        if whole >= self.len {
            return Self::ZERO;
        }
        let mut out = Self::ZERO;
        out.len = self.len - whole;
        for index in 0..out.len {
            let low = self.words[whole + index] >> part;
            let high = if part != 0 && whole + index + 1 < self.len {
                self.words[whole + index + 1] << (64 - part)
            } else {
                0
            };
            out.words[index] = low | high;
        }
        out.trimmed()
    }

    /// `self` modulo `2^bits`.
    fn low(&self, bits: u64) -> Self {
        let (whole, part) = ((bits / 64) as usize, (bits % 64) as u32);
        if whole >= self.len {
            return *self;
        }
        let mut out = Self::ZERO;
        out.words[..whole].copy_from_slice(&self.words[..whole]);
        out.len = whole;
        if part != 0 {
            out.words[whole] = self.words[whole] & ((1u64 << part) - 1);
            out.len += 1;
        }
        out.trimmed()
    }

    fn power_of_two(power: u64) -> Option<Self> {
        Self::one().shl(power)
    }

    fn add(&self, other: &Self) -> Option<Self> {
        let len = self.len.max(other.len);
        let mut out = Self::ZERO;
        let mut carry = false;
        for index in 0..len {
            let (sum, first) = self.words[index].overflowing_add(other.words[index]);
            let (sum, second) = sum.overflowing_add(u64::from(carry));
            out.words[index] = sum;
            carry = first || second;
        }
        out.len = len;
        if carry {
            if len == WORDS {
                return None;
            }
            out.words[len] = 1;
            out.len += 1;
        }
        Some(out)
    }

    /// Adds `value * 2^shift`.
    fn add_shifted(&mut self, value: &[u64], shift: u64) -> Option<()> {
        let count = value
            .iter()
            .rposition(|word| *word != 0)
            .map_or(0, |last| last + 1);
        if count == 0 {
            return Some(());
        }
        let (whole, part) = (usize::try_from(shift / 64).ok()?, (shift % 64) as u32);
        if whole >= WORDS || whole + count > WORDS {
            return None;
        }
        let mut carry = false;
        let mut spill = 0;
        for index in 0..count {
            let word = value[index];
            let shifted = if part == 0 {
                word
            } else {
                (word << part) | spill
            };
            if part != 0 {
                spill = word >> (64 - part);
            }
            let (sum, first) = self.words[whole + index].overflowing_add(shifted);
            let (sum, second) = sum.overflowing_add(u64::from(carry));
            self.words[whole + index] = sum;
            carry = first || second;
        }
        let mut index = whole + count;
        while spill != 0 || carry {
            if index == WORDS {
                return None;
            }
            let (sum, first) = self.words[index].overflowing_add(spill);
            let (sum, second) = sum.overflowing_add(u64::from(carry));
            self.words[index] = sum;
            carry = first || second;
            spill = 0;
            index += 1;
        }
        self.len = self.len.max(index);
        while self.len > 0 && self.words[self.len - 1] == 0 {
            self.len -= 1;
        }
        Some(())
    }

    /// `self - other`, for `other` no greater.
    fn sub(&self, other: &Self) -> Self {
        let mut out = Self::ZERO;
        let mut borrow = false;
        for index in 0..self.len {
            let (difference, first) = self.words[index].overflowing_sub(other.words[index]);
            let (difference, second) = difference.overflowing_sub(u64::from(borrow));
            out.words[index] = difference;
            borrow = first || second;
        }
        debug_assert!(!borrow);
        out.len = self.len;
        out.trimmed()
    }

    fn cmp(&self, other: &Self) -> Ordering {
        self.len.cmp(&other.len).then_with(|| {
            for index in (0..self.len).rev() {
                let order = self.words[index].cmp(&other.words[index]);
                if order != Ordering::Equal {
                    return order;
                }
            }
            Ordering::Equal
        })
    }

    fn mul(&self, other: &Self) -> Option<Self> {
        if self.len == 0 || other.len == 0 {
            return Some(Self::ZERO);
        }
        if self.len + other.len > WORDS {
            return None;
        }
        let mut out = Self::ZERO;
        for left in 0..self.len {
            let factor = u128::from(self.words[left]);
            let mut carry = 0u128;
            for right in 0..other.len {
                let total = factor * u128::from(other.words[right])
                    + u128::from(out.words[left + right])
                    + carry;
                out.words[left + right] = total as u64;
                carry = total >> 64;
            }
            out.words[left + other.len] = carry as u64;
        }
        out.len = self.len + other.len;
        Some(out.trimmed())
    }
}

/// An exact dyadic as `Binary` keeps one: an odd mantissa, or zero with
/// exponent zero.
#[derive(Clone, Copy)]
struct Exact {
    negative: bool,
    mantissa: Wide,
    exponent: i64,
}

impl Exact {
    const ZERO: Self = Self {
        negative: false,
        mantissa: Wide::ZERO,
        exponent: 0,
    };

    /// `Binary::new`.
    fn new(negative: bool, mantissa: Wide, exponent: i64) -> Option<Self> {
        if mantissa.is_zero() {
            return Some(Self::ZERO);
        }
        let twos = mantissa.trailing_zeros();
        Some(Self {
            negative,
            mantissa: mantissa.shr(twos),
            exponent: exponent.checked_add(i64::try_from(twos).ok()?)?,
        })
    }

    fn is_zero(&self) -> bool {
        self.mantissa.is_zero()
    }

    fn fits(&self, precision: u32) -> bool {
        self.mantissa.bits() <= u64::from(precision)
    }

    /// `Binary::binary_exponent`, of a value that is not zero.
    fn top(&self) -> i64 {
        self.exponent + self.mantissa.bits() as i64 - 1
    }

    fn abs(&self) -> Self {
        Self {
            negative: false,
            ..*self
        }
    }

    /// `Binary::mul_pow2(-1)`.
    fn halved(&self) -> Option<Self> {
        if self.is_zero() {
            return Some(*self);
        }
        Some(Self {
            exponent: self.exponent.checked_sub(1)?,
            ..*self
        })
    }

    /// `Binary::cmp_abs`.
    fn cmp_abs(&self, other: &Self) -> Ordering {
        match (self.is_zero(), other.is_zero()) {
            (true, true) => return Ordering::Equal,
            (true, false) => return Ordering::Less,
            (false, true) => return Ordering::Greater,
            (false, false) => {}
        }
        self.top().cmp(&other.top()).then_with(|| {
            // Equal highest bits: the exponents differ by what the mantissas'
            // lengths differ by, so the shorter one shifted is as long as
            // the longer and fits.
            let shifted = |short: &Self, long: &Self| {
                short
                    .mantissa
                    .shl(short.exponent.abs_diff(long.exponent))
                    .unwrap_or(long.mantissa)
            };
            match self.exponent.cmp(&other.exponent) {
                Ordering::Equal => self.mantissa.cmp(&other.mantissa),
                Ordering::Less => self.mantissa.cmp(&shifted(other, self)),
                Ordering::Greater => shifted(self, other).cmp(&other.mantissa),
            }
        })
    }

    /// `Binary`'s order.
    fn cmp(&self, other: &Self) -> Ordering {
        let sign = |value: &Self| match (value.is_zero(), value.negative) {
            (true, _) => 0,
            (false, true) => -1,
            (false, false) => 1,
        };
        sign(self).cmp(&sign(other)).then_with(|| {
            let magnitude = self.cmp_abs(other);
            if self.negative {
                magnitude.reverse()
            } else {
                magnitude
            }
        })
    }

    /// `Binary::add_sub`.
    fn add_sub(&self, other: &Self, subtract: bool) -> Option<Self> {
        if other.is_zero() {
            return Some(*self);
        }
        let other_negative = other.negative != subtract;
        if self.is_zero() {
            return Some(Self {
                negative: other_negative,
                ..*other
            });
        }
        let exponent = self.exponent.min(other.exponent);
        let left = self
            .mantissa
            .shl(u64::try_from(self.exponent.checked_sub(exponent)?).ok()?)?;
        let right = other
            .mantissa
            .shl(u64::try_from(other.exponent.checked_sub(exponent)?).ok()?)?;
        if self.negative == other_negative {
            return Self::new(self.negative, left.add(&right)?, exponent);
        }
        match left.cmp(&right) {
            Ordering::Equal => Some(Self::ZERO),
            Ordering::Greater => Self::new(self.negative, left.sub(&right), exponent),
            Ordering::Less => Self::new(other_negative, right.sub(&left), exponent),
        }
    }

    fn plus(&self, other: &Self) -> Option<Self> {
        self.add_sub(other, false)
    }

    fn minus(&self, other: &Self) -> Option<Self> {
        self.add_sub(other, true)
    }

    /// `Binary`'s product: of odd mantissas, so odd again.
    fn times(&self, other: &Self) -> Option<Self> {
        if self.is_zero() || other.is_zero() {
            return Some(Self::ZERO);
        }
        Some(Self {
            negative: self.negative != other.negative,
            mantissa: self.mantissa.mul(&other.mantissa)?,
            exponent: self.exponent.checked_add(other.exponent)?,
        })
    }

    /// `Binary::rounded_center`, of a mantissa longer than `precision`: the
    /// nearest value of that many bits, a tie going up, and how far it is.
    fn rounded_center(&self, precision: u32) -> Option<(Self, Self)> {
        let discard = self.mantissa.bits() - u64::from(precision);
        let tail = self.mantissa.low(discard);
        let half = Wide::power_of_two(discard - 1)?;
        let away = match tail.cmp(&half) {
            Ordering::Greater => true,
            Ordering::Equal => !self.negative,
            Ordering::Less => false,
        };
        let mut quotient = self.mantissa.shr(discard);
        if away {
            quotient = quotient.add(&Wide::one())?;
        }
        let mid = Self::new(
            self.negative,
            quotient,
            self.exponent.checked_add(i64::try_from(discard).ok()?)?,
        )?;
        // Odd at the scale of the mantissa, which is odd.
        let error = if away {
            Wide::power_of_two(discard)?.sub(&tail)
        } else {
            tail
        };
        Some((
            mid,
            Self {
                negative: false,
                mantissa: error,
                exponent: self.exponent,
            },
        ))
    }

    /// `Binary::rounded(precision, true)`, of a radius longer than
    /// `precision`.
    fn rounded_up(&self, precision: u32) -> Option<Self> {
        let discard = self.mantissa.bits() - u64::from(precision);
        Self::new(
            false,
            self.mantissa.shr(discard).add(&Wide::one())?,
            self.exponent.checked_add(i64::try_from(discard).ok()?)?,
        )
    }

    fn kept(&self) -> Option<Kept> {
        if self.mantissa.len > KEPT {
            return None;
        }
        let mut words = [0; KEPT];
        words.copy_from_slice(&self.mantissa.words[..KEPT]);
        Some(Kept {
            negative: self.negative,
            words,
            exponent: self.exponent,
        })
    }
}

/// An [`Exact`] of at most [`KEPT`] words.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Kept {
    negative: bool,
    words: [u64; KEPT],
    exponent: i64,
}

impl Kept {
    const ZERO: Self = Self {
        negative: false,
        words: [0; KEPT],
        exponent: 0,
    };

    /// `Binary::new` of a magnitude at an exponent: its trailing zeros go
    /// into the exponent.
    fn normalized(negative: bool, magnitude: &Wide, exponent: i64) -> Option<Self> {
        if magnitude.is_zero() {
            return Some(Self::ZERO);
        }
        let twos = magnitude.trailing_zeros();
        let odd = magnitude.shr(twos);
        if odd.len > KEPT {
            return None;
        }
        let mut words = [0; KEPT];
        words.copy_from_slice(&odd.words[..KEPT]);
        Some(Self {
            negative,
            words,
            exponent: exponent.checked_add(i64::try_from(twos).ok()?)?,
        })
    }

    fn bits(&self) -> u64 {
        for index in (0..KEPT).rev() {
            if self.words[index] != 0 {
                return 64 * (index as u64 + 1) - u64::from(self.words[index].leading_zeros());
            }
        }
        0
    }

    /// `Binary::binary_exponent`, of a value that is not zero.
    fn top(&self) -> i64 {
        self.exponent + self.bits() as i64 - 1
    }

    /// Whether the magnitude is at least `other`'s: `Binary::cmp_abs` is
    /// not `Less`.
    fn reaches(&self, other: &Self) -> bool {
        match (self.is_zero(), other.is_zero()) {
            (_, true) => true,
            (true, false) => false,
            (false, false) => match self.top().cmp(&other.top()) {
                Ordering::Greater => true,
                Ordering::Less => false,
                Ordering::Equal => self.exact().cmp_abs(&other.exact()) != Ordering::Less,
            },
        }
    }

    /// The product of the two magnitudes: its words, and the sum of the
    /// exponents.
    fn product(&self, other: &Self) -> Option<([u64; 2 * KEPT], i64)> {
        let mut words = [0; 2 * KEPT];
        for left in 0..KEPT {
            let factor = u128::from(self.words[left]);
            if factor == 0 {
                continue;
            }
            let mut carry = 0u128;
            for right in 0..KEPT {
                let total = factor * u128::from(other.words[right])
                    + u128::from(words[left + right])
                    + carry;
                words[left + right] = total as u64;
                carry = total >> 64;
            }
            words[left + KEPT] = carry as u64;
        }
        Some((words, self.exponent.checked_add(other.exponent)?))
    }

    fn exact(&self) -> Exact {
        let mut mantissa = Wide::ZERO;
        mantissa.words[..KEPT].copy_from_slice(&self.words);
        mantissa.len = KEPT;
        Exact {
            negative: self.negative,
            mantissa: mantissa.trimmed(),
            exponent: self.exponent,
        }
    }

    fn is_zero(&self) -> bool {
        self.words == [0; KEPT]
    }

    fn of(binary: &Binary) -> Option<Self> {
        let (negative, digits, exponent) = binary.parts();
        let mut words = [0; KEPT];
        for (place, digit) in digits.enumerate() {
            *words.get_mut(place)? = digit;
        }
        Some(Self {
            negative,
            words,
            exponent,
        })
    }

    fn binary(&self) -> Binary {
        Binary::from_parts(self.negative, &self.words, self.exponent)
    }
}

/// A [`Ball`] whose midpoint and radius each fit three machine words, for
/// arithmetic without allocation ([`SmallBalls`]). It carries no working
/// precision: an operation is told the one to round to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SmallBall {
    mid: Kept,
    rad: Kept,
}

impl SmallBall {
    const ZERO: Self = Self {
        mid: Kept::ZERO,
        rad: Kept::ZERO,
    };

    /// The same ball, or `None` where its midpoint or its radius is longer
    /// than three words.
    pub fn of(ball: &Ball) -> Option<Self> {
        Some(Self {
            mid: Kept::of(&ball.mid)?,
            rad: Kept::of(&ball.rad)?,
        })
    }

    /// The same ball at a working precision.
    pub fn ball(&self, precision: u32) -> Ball {
        Ball {
            mid: self.mid.binary(),
            rad: self.rad.binary(),
            precision: precision.max(1),
        }
    }

    /// `Ball::round_center_radius`.
    fn centered(center: Exact, radius: Exact, precision: u32) -> Option<Self> {
        let precision = precision.max(1);
        let (mid, radius) = if center.fits(precision) {
            (center, radius)
        } else {
            let (mid, error) = center.rounded_center(precision)?;
            (mid, radius.plus(&error)?)
        };
        let rad = if radius.fits(precision) {
            radius
        } else {
            radius.rounded_up(precision)?
        };
        Some(Self {
            mid: mid.kept()?,
            rad: rad.kept()?,
        })
    }

    /// `Ball::bounds_binary`.
    fn between(low: Exact, high: Exact, precision: u32) -> Option<Self> {
        Self::centered(
            low.plus(&high)?.halved()?,
            high.minus(&low)?.halved()?,
            precision,
        )
    }

    /// `Ball::round_center_radius` of a centre and a radius whose
    /// magnitudes are both in units of `2^base`, in one pass each: nothing
    /// is brought to an odd mantissa until it is kept.
    ///
    /// `Binary` rounds an odd mantissa of `bits` bits by dropping its low
    /// `bits - precision`. A magnitude with trailing zeros has that many more
    /// bits and drops as many more, so the quotient, the tail's order against
    /// the half and the error's value are the same.
    fn rounded(
        negative: bool,
        center: &Wide,
        mut radius: Wide,
        base: i64,
        precision: u32,
    ) -> Option<Self> {
        let precision = u64::from(precision.max(1));
        let at = |bits: u64| base.checked_add(i64::try_from(bits).ok()?);
        let mid = if center.is_zero() {
            Kept::ZERO
        } else if center.bits() - center.trailing_zeros() <= precision {
            Kept::normalized(negative, center, base)?
        } else {
            let discard = center.bits() - precision;
            let tail = center.low(discard);
            // The tail is not zero: the centre's lowest set bit is in it.
            let away =
                tail.bits() == discard && (tail.trailing_zeros() != discard - 1 || !negative);
            let mut quotient = center.shr(discard);
            if away {
                quotient = quotient.add(&Wide::one())?;
                radius.add_shifted(&Wide::power_of_two(discard)?.sub(&tail).words, 0)?;
            } else {
                radius.add_shifted(&tail.words, 0)?;
            }
            Kept::normalized(negative, &quotient, at(discard)?)?
        };
        let rad = if radius.is_zero() {
            Kept::ZERO
        } else if radius.bits() - radius.trailing_zeros() <= precision {
            Kept::normalized(false, &radius, base)?
        } else {
            let discard = radius.bits() - precision;
            Kept::normalized(false, &radius.shr(discard).add(&Wide::one())?, at(discard)?)?
        };
        Some(Self { mid, rad })
    }

    /// `Ball::add`.
    fn sum(&self, other: &Self, precision: u32) -> Option<Self> {
        let parts = [&self.mid, &other.mid, &self.rad, &other.rad];
        let Some(base) = parts
            .iter()
            .filter(|part| !part.is_zero())
            .map(|part| part.exponent)
            .min()
        else {
            return Some(Self::ZERO);
        };
        let place = |wide: &mut Wide, part: &Kept| {
            if part.is_zero() {
                return Some(());
            }
            wide.add_shifted(
                &part.words,
                u64::try_from(part.exponent.checked_sub(base)?).ok()?,
            )
        };
        let (mut left, mut right) = (Wide::ZERO, Wide::ZERO);
        place(&mut left, &self.mid)?;
        place(&mut right, &other.mid)?;
        let right_negative = other.mid.negative;
        let (negative, center) = if right.is_zero() {
            (self.mid.negative, left)
        } else if left.is_zero() {
            (right_negative, right)
        } else if self.mid.negative == right_negative {
            (right_negative, left.add(&right)?)
        } else {
            match left.cmp(&right) {
                Ordering::Equal => (false, Wide::ZERO),
                Ordering::Greater => (self.mid.negative, left.sub(&right)),
                Ordering::Less => (right_negative, right.sub(&left)),
            }
        };
        let mut radius = Wide::ZERO;
        place(&mut radius, &self.rad)?;
        place(&mut radius, &other.rad)?;
        Self::rounded(negative, &center, radius, base, precision)
    }

    /// `Ball::mul`.
    fn product(&self, other: &Self, precision: u32) -> Option<Self> {
        let stable = [self.mid.reaches(&self.rad), other.mid.reaches(&other.rad)];
        if !self.rad.is_zero() && !other.rad.is_zero() && stable != [true, true] {
            return self.crossing(other, stable[0], stable[1], precision);
        }
        // An exact factor, or two that each stay clear of zero: the centre
        // is `|m||n| + rs` with the sign of `mn`, and the radius is
        // `|m|s + |n|r`. A zero radius takes its terms out of both.
        let center = [self.mid.product(&other.mid)?, self.rad.product(&other.rad)?];
        let radius = [self.mid.product(&other.rad)?, other.mid.product(&self.rad)?];
        let Some(base) = center
            .iter()
            .chain(&radius)
            .filter(|(words, _)| *words != [0; 2 * KEPT])
            .map(|(_, exponent)| *exponent)
            .min()
        else {
            return Some(Self::ZERO);
        };
        let total = |terms: &[([u64; 2 * KEPT], i64); 2]| {
            let mut wide = Wide::ZERO;
            for (words, exponent) in terms {
                if *words != [0; 2 * KEPT] {
                    wide.add_shifted(words, u64::try_from(exponent.checked_sub(base)?).ok()?)?;
                }
            }
            Some(wide)
        };
        Self::rounded(
            self.mid.negative != other.mid.negative,
            &total(&center)?,
            total(&radius)?,
            base,
            precision,
        )
    }

    /// `Ball::mul` of two balls with radii where one of them, or each,
    /// holds zero inside.
    fn crossing(
        &self,
        other: &Self,
        left_stable: bool,
        right_stable: bool,
        precision: u32,
    ) -> Option<Self> {
        let (m, r) = (self.mid.exact(), self.rad.exact());
        let (n, s) = (other.mid.exact(), other.rad.exact());
        if left_stable || right_stable {
            let ((stable, reach), (crossing, spread)) = if left_stable {
                ((m, r), (n, s))
            } else {
                ((n, s), (m, r))
            };
            let far = stable.add_sub(&reach, stable.negative)?;
            return Self::centered(far.times(&crossing)?, far.times(&spread)?.abs(), precision);
        }
        let (a, b) = (m.minus(&r)?, m.plus(&r)?);
        let (c, d) = (n.minus(&s)?, n.plus(&s)?);
        let (ad, bc) = (a.times(&d)?, b.times(&c)?);
        let (ac, bd) = (a.times(&c)?, b.times(&d)?);
        let low = if bc.cmp(&ad) == Ordering::Less {
            bc
        } else {
            ad
        };
        let high = if bd.cmp(&ac) == Ordering::Greater {
            bd
        } else {
            ac
        };
        Self::between(low, high, precision)
    }

    /// Whether `|mid| + rad` is at most `2^power`: `Ball::magnitude`
    /// against a power of two.
    fn within(&self, power: i64) -> Option<bool> {
        // Each part is below twice the power of two at its highest bit.
        let highest = [&self.mid, &self.rad]
            .into_iter()
            .filter(|part| !part.is_zero())
            .map(Kept::top)
            .max();
        match highest {
            None => return Some(true),
            Some(highest) if highest.checked_add(2)? <= power => return Some(true),
            Some(highest) if highest > power => return Some(false),
            Some(_) => {}
        }
        let magnitude = self.mid.exact().abs().plus(&self.rad.exact())?;
        if magnitude.is_zero() {
            return Some(true);
        }
        Some(match magnitude.top().cmp(&power) {
            Ordering::Less => true,
            Ordering::Greater => false,
            // An odd mantissa with its highest bit there: one, or more.
            Ordering::Equal => magnitude.mantissa.bits() == 1,
        })
    }
}

/// Sums and products of [`SmallBall`]s at one working precision.
///
/// [`Self::counted`] counts the operations that ran, each at what [`Ball`]
/// counts for it ([`crate::OperationWork::uncharged`]). A caller that meets
/// a `None` and asks [`Ball`] for the whole computation instead drops this
/// uncounted: [`Ball`] counts its own.
#[derive(Debug)]
#[must_use]
pub struct SmallBalls {
    precision: u32,
    sums: u64,
    products: u64,
}

impl SmallBalls {
    /// At a working precision.
    pub fn new(precision: u32) -> Self {
        Self {
            precision: precision.max(1),
            sums: 0,
            products: 0,
        }
    }

    /// What [`Ball`]'s sum of the two is at this precision.
    pub fn add(&mut self, left: &SmallBall, right: &SmallBall) -> Option<SmallBall> {
        let sum = left.sum(right, self.precision)?;
        self.sums += 1;
        Some(sum)
    }

    /// What [`Ball`]'s product of the two is at this precision.
    pub fn mul(&mut self, left: &SmallBall, right: &SmallBall) -> Option<SmallBall> {
        let product = left.product(right, self.precision)?;
        self.products += 1;
        Some(product)
    }
}

impl SmallBalls {
    /// Counts the operations that ran.
    pub fn counted(self) {
        crate::operation::count_arithmetic_times(
            crate::decider::ball_cost(self.precision, false),
            self.sums,
        );
        crate::operation::count_arithmetic_times(
            crate::decider::ball_cost(self.precision, true),
            self.products,
        );
    }
}

/// `1 / (a (a + 1))` as `Ball::divide_series_term` works it out at
/// `precision`.
fn reciprocal(precision: u32, a: u64) -> Option<SmallBall> {
    let index = usize::try_from(a).ok().filter(|index| *index < 256)?;
    SERIES_RECIPROCALS.with_borrow_mut(|tables| {
        let tables = &mut tables.small;
        let table = match tables.iter().position(|(kept, _)| *kept == precision) {
            Some(table) => table,
            None => {
                // A fit visits a few precisions. Past that, start again.
                if tables.len() >= 16 {
                    tables.clear();
                }
                tables.push((precision, Vec::new()));
                tables.len() - 1
            }
        };
        let table = &mut tables[table].1;
        if table.len() <= index {
            table.resize(index + 1, None);
        }
        if table[index].is_none() {
            // Not counted here: each use counts a reciprocal, as each use of
            // `Ball::divide_series_term` does.
            let _closed = crate::operation::Uncounted::enter();
            let ball =
                Ball::from_integer(&Integer::from_u64(a * (a + 1)), precision).recip_inner()?;
            table[index] = Some(SmallBall::of(&ball)?);
        }
        table[index]
    })
}

/// The loop of `Ball::trig` from its first term and the negated square of
/// its reduced argument, both at `precision`: the sum when the loop stops and
/// the term it stopped at. `None` where a step does not fit.
pub(super) fn series(
    first: &Ball,
    square: &Ball,
    cosine: bool,
    precision: u32,
) -> Option<(Ball, Ball)> {
    let power = -i64::from(precision);
    let square = SmallBall::of(square)?;
    let mut term = SmallBall::of(first)?;
    let mut sum = term;
    let mut balls = SmallBalls::new(precision);
    let mut k = 1u64;
    loop {
        let a = if cosine { 2 * k - 1 } else { 2 * k };
        let divisor = reciprocal(precision, a)?;
        let numerator = balls.mul(&term, &square)?;
        term = balls.mul(&numerator, &divisor)?;
        // The reciprocal is a product's work whether it was kept or not.
        balls.products += 1;
        if a > 4 && term.within(power)? {
            balls.counted();
            return Some((sum.ball(precision), term.ball(precision)));
        }
        sum = balls.add(&sum, &term)?;
        k += 1;
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Rational, with_operation_budget};

    /// A generator with a fixed seed: the cases are the same on every run.
    struct Cases(u64);

    impl Cases {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }

        fn below(&mut self, bound: u64) -> u64 {
            self.next() % bound
        }

        /// A dyadic of up to `bits` bits at a scale within `reach` of one.
        fn dyadic(&mut self, bits: u64, reach: i64) -> Rational {
            let mut value = Rational::zero();
            for _ in 0..bits.div_ceil(32) {
                value = &value.mul_pow2(32) + &Rational::from_i64((self.next() >> 32) as i64);
            }
            let cut = self.below(bits) as i64;
            let scale = self.below(2 * reach as u64 + 1) as i64 - reach;
            let value = value
                .mul_pow2(-(32 * bits.div_ceil(32) as i64) + cut)
                .floor();
            Rational::from_integer(value).mul_pow2(scale - cut)
        }

        /// A ball as arithmetic at `precision` leaves one, or one of the
        /// shapes the cases of a product turn on.
        fn ball(&mut self, precision: u32) -> Ball {
            let bits = u64::from(precision);
            let mid = self.dyadic(bits, 40);
            let mid = if self.below(2) == 0 { -&mid } else { mid };
            let rad = match self.below(8) {
                // Exact.
                0 => Rational::zero(),
                // Wider than its midpoint is far from zero.
                1 => &mid.abs() * &Rational::from_i64(1 + self.below(4) as i64),
                // A few bits.
                2 => self.dyadic(8, 40),
                // What rounding leaves: far below the midpoint.
                _ => &self.dyadic(bits, 4).mul_pow2(-(bits as i64)) * &mid.abs(),
            };
            let mid = if self.below(16) == 0 {
                Rational::zero()
            } else {
                mid
            };
            Ball::bounds(&mid - &rad, &mid + &rad, precision)
        }
    }

    fn same(left: &Ball, right: &Ball) -> bool {
        left.mid == right.mid && left.rad == right.rad && left.precision == right.precision
    }

    #[test]
    fn sums_and_products_are_the_balls_ball_returns() {
        let mut cases = Cases(0x9e37_79b9_7f4a_7c15);
        let mut compared = 0;
        for round in 0..6000 {
            let precision = [53, 64, 96, 128, 130, 160][round % 6];
            let (left, right) = (cases.ball(precision), cases.ball(precision));
            let (Some(a), Some(b)) = (SmallBall::of(&left), SmallBall::of(&right)) else {
                continue;
            };
            assert!(same(&a.ball(precision), &left));
            let mut balls = SmallBalls::new(precision);
            if let Some(sum) = balls.add(&a, &b) {
                assert!(
                    same(&sum.ball(precision), &(&left + &right)),
                    "{left:?} + {right:?}"
                );
                compared += 1;
            }
            if let Some(product) = balls.mul(&a, &b) {
                assert!(
                    same(&product.ball(precision), &(&left * &right)),
                    "{left:?} * {right:?}"
                );
                compared += 1;
            }
        }
        // Nearly every case fits the words.
        assert!(compared > 10_000, "{compared}");
    }

    #[test]
    fn a_chain_of_operations_stays_the_same_ball() {
        let mut cases = Cases(0x2545_f491_4f6c_dd1d);
        for _ in 0..200 {
            let precision = 96;
            let mut slow = cases.ball(precision);
            let Some(mut fast) = SmallBall::of(&slow) else {
                continue;
            };
            let mut balls = SmallBalls::new(precision);
            for step in 0..40 {
                let other = cases.ball(precision);
                let Some(small) = SmallBall::of(&other) else {
                    break;
                };
                let next = if step % 2 == 0 {
                    balls.mul(&fast, &small).map(|ball| (ball, &slow * &other))
                } else {
                    balls.add(&fast, &small).map(|ball| (ball, &slow + &other))
                };
                let Some((ball, expected)) = next else {
                    break;
                };
                assert!(same(&ball.ball(precision), &expected));
                (fast, slow) = (ball, expected);
            }
        }
    }

    #[test]
    fn the_operations_count_what_balls_count() {
        let mut cases = Cases(0x1234_5678_9abc_def1);
        let pairs: Vec<(Ball, Ball)> = (0..50).map(|_| (cases.ball(96), cases.ball(96))).collect();
        let (_, slow) = with_operation_budget(u64::MAX, || {
            for (left, right) in &pairs {
                let _ = (left + right, left * right);
            }
        });
        let small: Vec<_> = pairs
            .iter()
            .map(|(left, right)| (SmallBall::of(left).unwrap(), SmallBall::of(right).unwrap()))
            .collect();
        let (_, fast) = with_operation_budget(u64::MAX, || {
            let mut balls = SmallBalls::new(96);
            for (left, right) in &small {
                balls.add(left, right).unwrap();
                balls.mul(left, right).unwrap();
            }
            balls.counted();
        });
        assert!(slow.uncharged > 0);
        assert_eq!(fast.uncharged, slow.uncharged);
    }

    /// A sine or a cosine summed by the big-integer loop alone.
    fn wide(ball: &Ball, cosine: bool) -> Ball {
        let precision = ball.precision();
        match ball.series_start(cosine) {
            Some((term, square, g)) => {
                let (sum, error) = Ball::series_wide(term, &square, cosine, g);
                sum.inflate(&error).with_precision(precision)
            }
            None => Ball::bounds(Rational::from_i64(-1), Rational::one(), precision),
        }
    }

    #[test]
    fn reciprocal_cache_heat_does_not_change_trig_balls_or_work() {
        for (trig, cosine) in [(Ball::sin as fn(&Ball) -> Ball, false), (Ball::cos, true)] {
            std::thread::spawn(move || {
                for precision in [64, 96] {
                    let angle =
                        Ball::from_rational(&Rational::from_ratio(1, 2).unwrap(), precision);
                    let (cold, cold_work) = with_operation_budget(u64::MAX, || trig(&angle));
                    let (warm, warm_work) = with_operation_budget(u64::MAX, || trig(&angle));
                    let (walked, walked_work) =
                        with_operation_budget(u64::MAX, || wide(&angle, cosine));
                    assert!(same(&cold, &walked) && same(&warm, &walked));
                    for work in [cold_work, warm_work] {
                        assert_eq!(work.uncharged, walked_work.uncharged);
                        assert_eq!(work.used, walked_work.used);
                        assert_eq!(work.refunded, walked_work.refunded);
                    }
                }
            })
            .join()
            .unwrap();
        }
    }

    #[test]
    fn sines_and_cosines_are_the_balls_the_long_loop_returns() {
        let mut cases = Cases(0x0f1e_2d3c_4b5a_6978);
        for round in 0..400 {
            let precision = [53, 96, 128][round % 3];
            let angle = cases.dyadic(u64::from(precision), 3);
            let angle = if round % 2 == 0 { -&angle } else { angle };
            let spread = if round % 5 == 0 {
                Rational::zero()
            } else {
                cases.dyadic(20, 2).mul_pow2(-80)
            };
            let ball = Ball::bounds(&angle - &spread, &angle + &spread, precision);
            for cosine in [false, true] {
                let (fast, counted) = with_operation_budget(u64::MAX, || ball.trig(cosine));
                let (slow, expected) = with_operation_budget(u64::MAX, || wide(&ball, cosine));
                assert!(same(&fast, &slow), "{ball:?} {cosine}");
                assert_eq!(counted.uncharged, expected.uncharged, "{ball:?} {cosine}");
            }
        }
    }
}
