//! Binary midpoint-radius arithmetic and elementary functions.
//!
//! Series are evaluated with outward binary rounding at guard precision.
//! Every truncation includes an explicit Taylor or geometric tail bound.

use crate::{Decider, Integer, Interval, Rational, Refusal, Sign, StrictSign};
use std::{borrow::Cow, cell::RefCell, collections::HashMap};

mod binary;
mod pi_constant;
mod small;
use binary::Binary;
pub use small::{SmallBall, SmallBalls};

struct SeriesReciprocals {
    wide: Option<HashMap<(u32, u64), Ball>>,
    small: Vec<(u32, Vec<Option<SmallBall>>)>,
}

thread_local! {
    static SERIES_RECIPROCALS: RefCell<SeriesReciprocals> = const {
        RefCell::new(SeriesReciprocals { wide: None, small: Vec::new() })
    };
}

/// Binary midpoint-radius enclosure with a working precision in bits.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Ball {
    mid: Binary,
    rad: Binary,
    precision: u32,
}
impl Ball {
    /// Contains a rational, rounding its midpoint to the requested significant bits.
    pub fn from_rational(r: &Rational, precision: u32) -> Self {
        let p = precision.max(1);
        if r.is_integer() {
            return Self::from_integer(r.numerator(), p);
        }
        if let Some(ball) = Self::from_small_ratio(r, p) {
            return ball;
        }
        Self::from_positive_ratio(
            Binary::from_integer(r.numerator().clone()),
            Binary::from_integer(r.denominator().clone()),
            p,
        )
    }
    /// Contains an integer ratio without normalizing it to a rational first.
    /// Returns `None` for a zero denominator.
    pub fn from_ratio(numerator: &Integer, denominator: &Integer, precision: u32) -> Option<Self> {
        let p = precision.max(1);
        let negative = match denominator.sign() {
            Sign::Zero => return None,
            Sign::Negative => true,
            Sign::Positive => false,
        };
        let numerator = Binary::from_integer(if negative {
            -numerator
        } else {
            numerator.clone()
        });
        let denominator = Binary::from_integer(denominator.abs());
        Some(Self::from_positive_ratio(numerator, denominator, p))
    }
    fn from_positive_ratio(numerator: Binary, denominator: Binary, p: u32) -> Self {
        let mid = numerator.div_rounded(&denominator, p, false);
        // |n/d - mid| = |n - mid*d| / d. Keep that residual dyadic;
        // normalizing a new rational would only add redundant GCDs.
        let error = numerator
            .add_sub_owned(&mid * &denominator, true)
            .into_abs();
        let rad = error.div_rounded(&denominator, p, true);
        Self {
            mid,
            rad,
            precision: p,
        }
    }
    // `from_positive_ratio` in machine arithmetic. Dividing the residual by the
    // denominator commutes with its power-of-two scale.
    fn from_small_ratio(r: &Rational, p: u32) -> Option<Self> {
        const LIMIT: u64 = 1 << 62;
        let n = r.numerator().to_i64()?;
        let d = r.denominator().to_i64()?;
        if p > 63 || n.unsigned_abs() >= LIMIT || d <= 0 || d.unsigned_abs() >= LIMIT {
            return None;
        }
        let (x, y) = (i128::from(n), i128::from(d));
        let (mid, s, residual) = binary::div_round_i128(x, y, p, false);
        let (rad, t, _) = binary::div_round_i128(residual, y, p, true);
        Some(Self {
            mid: Binary::from_i128(mid).mul_pow2(-s),
            rad: Binary::from_i128(rad).mul_pow2(-t - s.max(0)),
            precision: p,
        })
    }
    /// Contains an integer at the requested precision.
    pub fn from_integer(n: &Integer, precision: u32) -> Self {
        if let Some(value) = n.to_i64() {
            return Self::from_i64(value, precision);
        }
        Self::centered(Binary::from_integer(n.clone()), Binary::zero(), precision)
    }
    // `centered` with a zero radius, in machine arithmetic: an i64, its rounded
    // midpoint and the residual all fit in an i128.
    fn from_i64(value: i64, precision: u32) -> Self {
        let p = precision.max(1);
        let center = i128::from(value);
        let mid = binary::round_i128(center, p, false);
        let rad = binary::round_i128((center - mid).abs(), p, true);
        Self {
            mid: Binary::from_i128(mid),
            rad: Binary::from_i128(rad),
            precision: p,
        }
    }
    /// Working precision.
    pub fn precision(&self) -> u32 {
        self.precision
    }
    /// Reduces precision with outward rounding, or only changes the working precision.
    pub fn with_precision(&self, precision: u32) -> Self {
        let p = precision.max(1);
        if p >= self.precision {
            let mut b = self.clone();
            b.precision = p;
            b
        } else {
            Self::round_center_radius(Cow::Borrowed(&self.mid), Cow::Borrowed(&self.rad), p)
        }
    }
    pub(crate) fn expanded_mid_bits(&self) -> u64 {
        self.mid.expanded_bits()
    }

    pub(crate) fn expanded_endpoint_bits(&self) -> u64 {
        self.mid
            .expanded_bits()
            .saturating_add(self.rad.expanded_bits())
            .saturating_add(1)
    }

    /// Exact binary midpoint.
    pub fn mid(&self) -> Rational {
        self.mid.to_rational()
    }
    /// Exact binary non-negative radius.
    pub fn rad(&self) -> Rational {
        self.rad.to_rational()
    }
    /// Exact lower bound.
    pub fn lo(&self) -> Rational {
        self.lower().into_rational()
    }
    /// Exact upper bound.
    pub fn hi(&self) -> Rational {
        self.upper().into_rational()
    }
    fn lower(&self) -> Binary {
        &self.mid - &self.rad
    }
    fn upper(&self) -> Binary {
        &self.mid + &self.rad
    }
    /// Rational membership.
    pub fn contains(&self, r: &Rational) -> bool {
        self.lo() <= *r && *r <= self.hi()
    }
    /// Whether zero lies inside.
    pub fn contains_zero(&self) -> bool {
        self.mid.cmp_abs(&self.rad) != std::cmp::Ordering::Greater
    }
    /// Whether this ball is exactly the singleton zero, without copying its fields.
    pub fn is_exact_zero(&self) -> bool {
        self.mid.is_zero() && self.rad.is_zero()
    }
    /// Strict sign when zero is excluded.
    pub fn sign(&self) -> Option<StrictSign> {
        if self.contains_zero() {
            None
        } else if self.mid.sign() == Sign::Negative {
            Some(StrictSign::Negative)
        } else {
            Some(StrictSign::Positive)
        }
    }
    /// Double enclosure of the entire ball.
    pub fn to_interval(&self) -> Interval {
        Interval::new(
            Interval::from_rational(&self.lo()).lo(),
            Interval::from_rational(&self.hi()).hi(),
        )
        .unwrap()
    }
    /// Smallest binary ball containing both; uses the larger working precision.
    pub fn hull(&self, other: &Self) -> Self {
        let lo = self.lower().min(other.lower());
        let hi = self.upper().max(other.upper());
        Self {
            mid: (&lo + &hi).mul_pow2(-1),
            rad: (&hi - &lo).mul_pow2(-1),
            precision: self.precision.max(other.precision),
        }
    }
    /// Enclosure of the square.
    pub fn square(&self) -> Self {
        let _whole = counted(self.precision, true);
        let lo = self.lower();
        let hi = self.upper();
        let a = &lo * &lo;
        let b = &hi * &hi;
        let contains_zero = self.contains_zero();
        let (lo, hi) = if a <= b { (a, b) } else { (b, a) };
        let lo = if contains_zero { Binary::zero() } else { lo };
        Self::bounds_binary(lo, hi, self.precision)
    }
    /// Square root of the non-negative part; `None` only when entirely negative.
    pub fn sqrt(&self) -> Option<Self> {
        let _whole = counted(self.precision, true);
        let hi = self.hi();
        if hi.sign() == Sign::Negative {
            return None;
        }
        let lo = self.lo().max(Rational::zero());
        let a = sqrt_bounds(&lo, self.precision);
        let b = sqrt_bounds(&hi, self.precision);
        Some(Self::bounds(a.0, b.1, self.precision))
    }
    /// Reciprocal, or `None` if zero is inside.
    pub fn recip(&self) -> Option<Self> {
        let _whole = counted(self.precision, true);
        self.recip_inner()
    }

    fn recip_inner(&self) -> Option<Self> {
        if self.contains_zero() {
            return None;
        }
        let denominator = (&self.mid * &self.mid).add_sub_owned(&self.rad * &self.rad, true);
        let mid = self.mid.div_rounded(&denominator, self.precision, false);
        let error = (&self.mid - &(&mid * &denominator)).into_abs();
        let rad = (&self.rad + &error).div_rounded(&denominator, self.precision, true);
        Some(Self {
            mid,
            rad,
            precision: self.precision,
        })
    }
    /// Quotient, or `None` if the divisor contains zero.
    pub fn checked_div(&self, other: &Self) -> Option<Self> {
        Some(self * &other.recip()?)
    }

    /// Reuses the exact rounded reciprocals of Taylor series divisors for
    /// repeated trig evaluations on this thread. Each term still counts its
    /// reciprocal and its multiplication.
    pub fn with_series_reciprocals<T>(run: impl FnOnce() -> T) -> T {
        let outermost = SERIES_RECIPROCALS.with_borrow_mut(|tables| {
            if tables.wide.is_some() {
                false
            } else {
                tables.wide = Some(HashMap::new());
                true
            }
        });
        struct Scope(bool);
        impl Drop for Scope {
            fn drop(&mut self) {
                if self.0 {
                    SERIES_RECIPROCALS.with_borrow_mut(|tables| tables.wide = None);
                }
            }
        }
        let _scope = Scope(outermost);
        run()
    }

    fn divide_series_term(&self, divisor: u64, reuse: bool) -> Self {
        let key = (self.precision, divisor);
        let compute = || {
            Self::from_integer(&Integer::from_u64(divisor), self.precision)
                .recip_inner()
                .unwrap()
        };
        let multiply = |cache: Option<&mut HashMap<_, _>>| {
            let uncached;
            let reciprocal = {
                // Reuse saves computation, not the work of a logical reciprocal.
                let _whole = counted(self.precision, true);
                let cached = cache.and_then(|cache| {
                    // Bound the scratch space even when a fit visits many precisions.
                    if cache.len() < 4096 {
                        Some(&*cache.entry(key).or_insert_with(compute))
                    } else {
                        cache.get(&key)
                    }
                });
                match cached {
                    Some(cached) => cached,
                    None => {
                        uncached = compute();
                        &uncached
                    }
                }
            };
            self * reciprocal
        };
        if reuse {
            SERIES_RECIPROCALS.with_borrow_mut(|tables| multiply(tables.wide.as_mut()))
        } else {
            multiply(None)
        }
    }
    /// Non-negative integer power.
    pub fn pow_u32(&self, mut exp: u32) -> Self {
        let mut b = self.clone();
        let mut r = Self::from_rational(&Rational::one(), self.precision);
        while exp != 0 {
            if exp & 1 != 0 {
                r = &r * &b;
            }
            exp >>= 1;
            if exp != 0 {
                b = b.square();
            }
        }
        r
    }
    /// Pi, from Machin's identity `16 atan(1/5) - 4 atan(1/239)`.
    pub fn pi(precision: u32) -> Self {
        pi(precision, None).expect("unbounded pi enclosure")
    }
    /// Pi enclosure, abandoning the series when the caller's deadline passes.
    pub fn pi_checked(precision: u32, dec: &Decider) -> Result<Self, Refusal> {
        pi(precision, Some(dec))
    }
    /// Exponential enclosure.
    pub fn exp(&self) -> Self {
        let p = self.precision;
        let a = exp_point(&self.lo(), p);
        let b = exp_point(&self.hi(), p);
        Self::bounds(a.lo(), b.hi(), p)
    }
    /// Natural logarithm, requiring a strictly positive lower bound.
    pub fn ln(&self) -> Option<Self> {
        if self.lo().sign() != Sign::Positive {
            return None;
        }
        let a = ln_point(&self.lo(), self.precision);
        let b = ln_point(&self.hi(), self.precision);
        Some(Self::bounds(a.lo(), b.hi(), self.precision))
    }
    /// Sine enclosure with argument reduction by a proven pi ball.
    pub fn sin(&self) -> Self {
        self.trig(false)
    }
    /// Cosine enclosure with argument reduction by a proven pi ball.
    pub fn cos(&self) -> Self {
        self.trig(true)
    }
    /// Arctangent enclosure.
    pub fn atan(&self) -> Self {
        atan(self, None, crate::operation::angle_reductions())
            .expect("unbounded arctangent enclosure")
    }
    /// Arctangent enclosure, abandoning the series when the caller's deadline passes.
    pub fn atan_checked(&self, dec: &Decider) -> Result<Self, Refusal> {
        atan(self, Some(dec), crate::operation::angle_reductions())
    }
    /// Arctangent with repeated half-angle reduction for short series.
    /// The enclosure can differ from `atan_checked` at the same precision.
    pub fn atan_reduced_checked(&self, dec: &Decider) -> Result<Self, Refusal> {
        atan(self, Some(dec), 4)
    }
    /// Arcsine, requiring the entire ball inside `[-1, 1]`.
    pub fn asin(&self) -> Option<Self> {
        if self.lo() < Rational::from_i64(-1) || self.hi() > Rational::one() {
            return None;
        }
        let a = asin_point(&self.lo(), self.precision);
        let b = asin_point(&self.hi(), self.precision);
        Some(Self::bounds(a.lo(), b.hi(), self.precision))
    }
    /// Arccosine, requiring the entire ball inside `[-1, 1]`.
    pub fn acos(&self) -> Option<Self> {
        let p = self.precision;
        Some(
            (&(Self::pi(p.saturating_add(16)) * scalar_ratio(1, 2, p.saturating_add(16)))
                - &self.with_precision(p.saturating_add(16)).asin()?)
                .with_precision(p),
        )
    }
    /// Principal angle, or `None` when both coordinates contain zero.
    pub fn atan2(y: &Self, x: &Self) -> Option<Self> {
        if x.contains_zero() && y.contains_zero() {
            return None;
        }
        let p = x.precision.max(y.precision);
        let g = p.saturating_add(16);
        let x = x.with_precision(g);
        let y = y.with_precision(g);
        let pi = Self::pi(g);
        let result = if !y.contains_zero() && x.contains_zero() {
            let half = &pi * &scalar_ratio(1, 2, g);
            let half = if y.sign() == Some(StrictSign::Negative) {
                -half
            } else {
                half
            };
            &half - &x.checked_div(&y).unwrap().atan()
        } else if x.sign() == Some(StrictSign::Positive) {
            y.checked_div(&x).unwrap().atan()
        } else if y.lo().sign() == Sign::Negative && y.hi().sign() != Sign::Negative {
            Self::bounds(-pi.hi(), pi.hi(), g)
        } else {
            let angle = y.checked_div(&x).unwrap().atan();
            if y.hi().sign() == Sign::Negative {
                &angle - &pi
            } else {
                &angle + &pi
            }
        };
        Some(result.with_precision(p))
    }
    pub(crate) fn bounds(lo: Rational, hi: Rational, precision: u32) -> Self {
        assert!(lo <= hi);
        let p = precision.max(1);
        let center = (&lo + &hi).mul_pow2(-1);
        let mid = rounded(&center, p, false);
        // If mid lies outside [lo, hi], the farther endpoint still wins.
        let rad = rounded(&(&mid - &lo).max(&hi - &mid), p, true);
        Self {
            mid: Binary::from_rational(mid),
            rad: Binary::from_rational(rad),
            precision: p,
        }
    }
    fn bounds_binary(lo: Binary, hi: Binary, precision: u32) -> Self {
        debug_assert!(lo <= hi);
        Self::centered(
            (&lo + &hi).mul_pow2(-1),
            (&hi - &lo).mul_pow2(-1),
            precision,
        )
    }
    fn centered(center: Binary, radius: Binary, precision: u32) -> Self {
        Self::round_center_radius(Cow::Owned(center), Cow::Owned(radius), precision)
    }
    fn round_center_radius(
        center: Cow<'_, Binary>,
        radius: Cow<'_, Binary>,
        precision: u32,
    ) -> Self {
        let p = precision.max(1);
        // An odd normalized mantissa changes whenever significant bits are
        // discarded. Otherwise retain the owned center without cloning it.
        let (mid, radius) = if center.fits_precision(p) {
            (center.into_owned(), radius)
        } else {
            let (mid, error) = center.rounded_center(p);
            let radius = match radius {
                Cow::Owned(radius) => radius.add_sub_owned(error, false),
                Cow::Borrowed(radius) => radius + &error,
            };
            (mid, Cow::Owned(radius))
        };
        let rad = if radius.fits_precision(p) {
            radius.into_owned()
        } else {
            radius.rounded(p, true)
        };
        Self {
            mid,
            rad,
            precision: p,
        }
    }
    pub(crate) fn magnitude(&self) -> Rational {
        (&self.mid.abs() + &self.rad).into_rational()
    }
    fn inflate(&self, error: &Rational) -> Self {
        Self::bounds(&self.lo() - error, &self.hi() + error, self.precision)
    }
    fn add(&self, rhs: &Self) -> Self {
        let _whole = counted(self.precision.max(rhs.precision), false);
        Self::centered(
            &self.mid + &rhs.mid,
            &self.rad + &rhs.rad,
            self.precision.max(rhs.precision),
        )
    }
    fn add_owned(self, rhs: Self) -> Self {
        let precision = self.precision.max(rhs.precision);
        let _whole = counted(precision, false);
        Self::centered(
            self.mid.add_sub_owned(rhs.mid, false),
            self.rad.add_sub_owned(rhs.rad, false),
            precision,
        )
    }
    fn sub(&self, rhs: &Self) -> Self {
        let _whole = counted(self.precision.max(rhs.precision), false);
        Self::centered(
            &self.mid - &rhs.mid,
            &self.rad + &rhs.rad,
            self.precision.max(rhs.precision),
        )
    }
    fn mul(&self, rhs: &Self) -> Self {
        let precision = self.precision.max(rhs.precision);
        let _whole = counted(precision, true);
        if self.rad.is_zero() && rhs.rad.is_zero() {
            return Self::centered(&self.mid * &rhs.mid, Binary::zero(), precision);
        }
        if self.rad.is_zero() {
            return Self::centered(
                &self.mid * &rhs.mid,
                self.mid.abs_product(&rhs.rad),
                precision,
            );
        }
        if rhs.rad.is_zero() {
            return Self::centered(
                &self.mid * &rhs.mid,
                rhs.mid.abs_product(&self.rad),
                precision,
            );
        }
        let left_stable = self.mid.cmp_abs(&self.rad) != std::cmp::Ordering::Less;
        let right_stable = rhs.mid.cmp_abs(&rhs.rad) != std::cmp::Ordering::Less;
        match (left_stable, right_stable) {
            (true, true) => {
                // The exact extremal products have center mn +/- rs and
                // radius |m|s + |n|r. Form these before the same final rounding,
                // without expanding four much wider dyadic endpoints.
                let center = (&self.mid * &rhs.mid)
                    .add_sub_owned(&self.rad * &rhs.rad, self.mid.sign() != rhs.mid.sign());
                let radius = self
                    .mid
                    .abs_product(&rhs.rad)
                    .add_sub_owned(rhs.mid.abs_product(&self.rad), false);
                Self::centered(center, radius, precision)
            }
            (true, false) | (false, true) => {
                let (stable, crossing) = if left_stable {
                    (self, rhs)
                } else {
                    (rhs, self)
                };
                let far = if stable.mid.sign() == Sign::Negative {
                    stable.lower()
                } else {
                    stable.upper()
                };
                Self::centered(
                    &far * &crossing.mid,
                    far.abs_product(&crossing.rad),
                    precision,
                )
            }
            (false, false) => {
                let a = self.lower();
                let b = self.upper();
                let c = rhs.lower();
                let d = rhs.upper();
                Self::bounds_binary((&a * &d).min(&b * &c), (&a * &c).max(&b * &d), precision)
            }
        }
    }
    fn neg(&self) -> Self {
        Self {
            mid: -&self.mid,
            rad: self.rad.clone(),
            precision: self.precision,
        }
    }
    /// The series runs in machine words where it fits them
    /// ([`small::series`]) and in big integers where it does not
    /// ([`Self::series_wide`]), to the same ball.
    fn trig(&self, cosine: bool) -> Self {
        let p = self.precision;
        let Some((term, square, g)) = self.series_start(cosine) else {
            return Self::bounds(Rational::from_i64(-1), Rational::one(), p);
        };
        let (sum, error) = match small::series(&term, &square, cosine, g) {
            Some((sum, last)) => (sum, last.magnitude()),
            None => Self::series_wide(term, &square, cosine, g),
        };
        sum.inflate(&error).with_precision(p)
    }
    /// The argument less its whole turns, as the series takes it: the first
    /// term, what a term is multiplied by before its divisor, and the
    /// working precision. `None` where the reduced argument is too wide to
    /// sum.
    fn series_start(&self, cosine: bool) -> Option<(Self, Self, u32)> {
        let p = self.precision;
        let extra = if self.mid.is_zero() {
            0
        } else {
            self.mid.binary_exponent().max(0).min(i64::from(u32::MAX)) as u32
        };
        let g = p.saturating_add(extra).saturating_add(32);
        let pi = pi_constant::at(g);
        let period = &pi * &scalar(2, g);
        let turns = (&self.mid() / &period.mid()).mul_pow2(0);
        let n = (&turns + &Rational::from_ratio(1, 2).unwrap()).floor();
        let reduced = &self.with_precision(g) - &(&period * &Self::from_integer(&n, g));
        if reduced.magnitude() > Rational::from_i64(4)
            || reduced.rad() > Rational::from_ratio(1, 4).unwrap()
        {
            return None;
        }
        let square = -reduced.square();
        let term = if cosine { scalar(1, g) } else { reduced };
        Some((term, square, g))
    }
    /// The series from [`Self::series_start`] summed in big integers: the
    /// sum of the terms before the first one small enough to stop at, and
    /// that term's size.
    fn series_wide(mut term: Self, square: &Self, cosine: bool, g: u32) -> (Self, Rational) {
        let mut sum = term.clone();
        let mut k = 1u64;
        let eps = epsilon(g);
        let reuse = SERIES_RECIPROCALS.with_borrow(|tables| tables.wide.is_some());
        loop {
            let a = if cosine { 2 * k - 1 } else { 2 * k };
            term = (&term * square).divide_series_term(a * (a + 1), reuse);
            let error = term.magnitude();
            if a > 4 && error <= eps {
                return (sum, error);
            }
            sum = &sum + &term;
            k += 1;
        }
    }
}
// Counts one ball operation at working precision `p`, at the decider's price
// for it (`decider::ball_cost`), as one operation: the arithmetic it is made
// of is not counted again (`operation.rs`, "The count the number types keep").
#[inline]
fn counted(p: u32, product: bool) -> crate::operation::Uncounted {
    crate::operation::Uncounted::whole(crate::decider::ball_cost(p, product))
}
fn rounded(r: &Rational, p: u32, upwards: bool) -> Rational {
    if r.is_zero() {
        return Rational::zero();
    }
    let numerator = &r.numerator().0;
    let denominator = &r.denominator().0;
    let power = denominator.trailing_zeros().unwrap();
    if denominator.bits() == power + 1 {
        let discard = numerator.bits().saturating_sub(u64::from(p));
        if discard == 0 || numerator.trailing_zeros().unwrap() >= discard {
            return r.clone();
        }
        // Signed shifts round down. The second expression implements
        // floor(scaled + 1/2), including negative ties toward +infinity.
        let q = if upwards {
            (numerator >> discard) + 1u32
        } else {
            ((numerator >> (discard - 1)) + 1u32) >> 1u32
        };
        return Rational::from_integer(Integer(q)).mul_pow2(discard as i64 - power as i64);
    }
    let step = r.binary_exponent() - i64::from(p) + 1;
    let scaled = r.mul_pow2(-step);
    let q = if upwards {
        scaled.ceil()
    } else {
        (&scaled + &Rational::from_ratio(1, 2).unwrap()).floor()
    };
    Rational::from_integer(q).mul_pow2(step)
}
pub(crate) fn sqrt_bounds(r: &Rational, p: u32) -> (Rational, Rational) {
    if r.is_zero() {
        return (Rational::zero(), Rational::zero());
    }
    assert!(r.sign() == Sign::Positive);
    let step = r.binary_exponent().div_euclid(2) - i64::from(p.max(1));
    let t = r.mul_pow2(-2 * step);
    let n = t.floor();
    let root = Integer(n.0.sqrt());
    let lo = Rational::from_integer(root.clone()).mul_pow2(step);
    let hi = if &lo * &lo == *r {
        lo.clone()
    } else {
        Rational::from_integer(&root + &Integer::one()).mul_pow2(step)
    };
    (lo, hi)
}
fn scalar(v: i64, p: u32) -> Ball {
    Ball::from_rational(&Rational::from_i64(v), p)
}
fn scalar_ratio(n: i64, d: i64, p: u32) -> Ball {
    Ball::from_rational(&Rational::from_ratio(n, d).unwrap(), p)
}
fn epsilon(p: u32) -> Rational {
    Rational::one().mul_pow2(-i64::from(p))
}
fn pi(precision: u32, dec: Option<&Decider>) -> Result<Ball, Refusal> {
    let p = precision.max(1);
    if let Some(dec) = dec
        && crate::ahead::recording()
    {
        return crate::ahead::record_pi(p, dec);
    }
    if dec.is_none() {
        return Ok(known_pi(p));
    }
    pi_enclosure(p, dec, &mut |dec| pi_series(p, dec))
}
/// The enclosure of pi at one precision, summed once in the process. Every
/// angle asks for it, and its two series cost more than the angle's own. Which
/// request sums it says nothing about the request, so the sum is not counted.
fn known_pi(p: u32) -> Ball {
    static PI: std::sync::Mutex<std::collections::BTreeMap<u32, Ball>> =
        std::sync::Mutex::new(std::collections::BTreeMap::new());
    const PRECISIONS: usize = 64;
    let known = || PI.lock().unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(pi) = known().get(&p) {
        return pi.clone();
    }
    let pi = crate::operation::uncounted_memo(|| pi_series(p, None)).expect("unbounded pi series");
    let mut known = known();
    if known.len() >= PRECISIONS {
        known.clear();
    }
    known.insert(p, pi.clone());
    pi
}
/// The cache protocol of one checked pi enclosure: reuse this request's
/// completed ball at the same precision, or compute it with `series` and keep
/// it. A replayed computation runs this same protocol with the recorded ball
/// as `series` (`ahead.rs`), so it charges what a cold one does.
pub(crate) fn pi_enclosure(
    p: u32,
    dec: Option<&Decider>,
    series: &mut dyn FnMut(Option<&Decider>) -> Result<Ball, Refusal>,
) -> Result<Ball, Refusal> {
    if let Some(dec) = dec
        && crate::operation::operation_budget_active()
    {
        // Reuse the identical completed Machin enclosure, never a lower-precision
        // substitute. A cache hit must still honor cancellation and charge work.
        dec.check_deadline()?;
        if let Some(proof) = crate::operation::pi_proof(p) {
            return Ok(proof);
        }
    }
    let proof = series(dec)?;
    if dec.is_some() {
        crate::operation::record_pi_proof(p, &proof);
    }
    Ok(proof)
}
/// Machin's formula at working precision `p`. Reads no cache.
pub(crate) fn pi_series(p: u32, dec: Option<&Decider>) -> Result<Ball, Refusal> {
    let g = p.saturating_add(32);
    let a = atan_series(&Rational::from_ratio(1, 5).unwrap(), g, dec)?;
    let b = atan_series(&Rational::from_ratio(1, 239).unwrap(), g, dec)?;
    Ok((&(&a * &scalar(16, g)) - &(&b * &scalar(4, g))).with_precision(p))
}
fn atan(value: &Ball, dec: Option<&Decider>, reductions: u32) -> Result<Ball, Refusal> {
    let a = atan_point(&value.lo(), value.precision, dec, reductions)?;
    let b = atan_point(&value.hi(), value.precision, dec, reductions)?;
    Ok(Ball::bounds(a.lo(), b.hi(), value.precision))
}
fn atan_series(x: &Rational, p: u32, dec: Option<&Decider>) -> Result<Ball, Refusal> {
    let b = Ball::from_rational(x, p);
    let square = -b.square();
    let mut power = b.clone();
    let mut sum = b;
    let mut k = 1u64;
    let threshold = epsilon(p);
    let reuse = SERIES_RECIPROCALS.with_borrow(|tables| tables.wide.is_some());
    loop {
        if let Some(dec) = dec {
            dec.check_deadline()?;
        }
        power = &power * &square;
        let term = power.divide_series_term(2 * k + 1, reuse);
        let error = term.magnitude();
        if error <= threshold {
            return Ok(sum.inflate(&error));
        }
        sum = sum.add_owned(term);
        k += 1;
    }
}
fn atan_point(
    x: &Rational,
    p: u32,
    dec: Option<&Decider>,
    reductions: u32,
) -> Result<Ball, Refusal> {
    if let Some(dec) = dec {
        dec.check_deadline()?;
    }
    if x.sign() == Sign::Negative {
        return Ok(-atan_point(&(-x), p, dec, reductions)?);
    }
    let g = p.saturating_add(24);
    if *x > Rational::one() {
        return Ok((&(&pi(g, dec)? * &scalar_ratio(1, 2, g))
            - &atan_point(&x.recip().unwrap(), g, dec, reductions)?)
            .with_precision(p));
    }
    // Half-angle identity makes the alternating series geometrically convergent.
    let mut t = Ball::from_rational(x, g);
    for turn in 0..reductions {
        if turn != 0
            && let Some(dec) = dec
        {
            dec.check_deadline()?;
        }
        let divisor = &scalar(1, g) + &(&scalar(1, g) + &t.square()).sqrt().unwrap();
        t = t.checked_div(&divisor).unwrap();
    }
    let a = atan_series(&t.lo(), g, dec)?;
    let c = atan_series(&t.hi(), g, dec)?;
    Ok((&Ball::bounds(a.lo(), c.hi(), g) * &scalar(1i64 << reductions, g)).with_precision(p))
}
fn exp_point(x: &Rational, p: u32) -> Ball {
    if x.sign() == Sign::Negative {
        return exp_point(&(-x), p.saturating_add(16))
            .recip()
            .unwrap()
            .with_precision(p);
    }
    let k = if x.is_zero() {
        0
    } else {
        (x.binary_exponent() + 2).max(0) as u32
    };
    let g = p.saturating_add(k).saturating_add(32);
    let b = Ball::from_rational(&x.mul_pow2(-i64::from(k)), g);
    let mut sum = scalar(1, g);
    let mut term = sum.clone();
    let mut n = 1i64;
    loop {
        term = (&term * &b).checked_div(&scalar(n, g)).unwrap();
        let error = term.magnitude().mul_pow2(1);
        if error <= epsilon(g) {
            sum = sum.inflate(&error);
            break;
        }
        sum = &sum + &term;
        n += 1;
    }
    for _ in 0..k {
        sum = sum.square();
    }
    sum.with_precision(p)
}
fn log_unit(x: &Rational, p: u32) -> Ball {
    let t = (x - &Rational::one()) / (x + &Rational::one());
    let b = Ball::from_rational(&t, p);
    let square = b.square();
    let mut power = b.clone();
    let mut sum = b;
    let mut n = 1i64;
    loop {
        power = &power * &square;
        let term = power.checked_div(&scalar(2 * n + 1, p)).unwrap();
        // |t| <= 1/3, so the remaining odd-power tail is <= 2*next term.
        let error = term.magnitude().mul_pow2(1);
        if error <= epsilon(p) {
            return &sum.inflate(&error) * &scalar(2, p);
        }
        sum = &sum + &term;
        n += 1;
    }
}
fn ln_point(x: &Rational, p: u32) -> Ball {
    let e = x.binary_exponent();
    let extra = 64 - e.unsigned_abs().leading_zeros();
    let g = p.saturating_add(extra).saturating_add(32);
    let unit = log_unit(&x.mul_pow2(-e), g);
    if e == 0 {
        return unit.with_precision(p);
    }
    (&unit + &(&log_unit(&Rational::from_i64(2), g) * &scalar(e, g))).with_precision(p)
}
fn asin_point(x: &Rational, p: u32) -> Ball {
    if x.sign() == Sign::Negative {
        return -asin_point(&(-x), p);
    }
    let g = p.saturating_add(24);
    if *x == Rational::one() {
        return (&Ball::pi(g) * &scalar_ratio(1, 2, g)).with_precision(p);
    }
    let b = Ball::from_rational(x, g);
    let denominator = Ball::from_rational(&(&Rational::one() - &(x * x)), g)
        .sqrt()
        .unwrap();
    Ball::atan2(&b, &denominator).unwrap().with_precision(p)
}
binops!(Ball; Add::add, Sub::sub, Mul::mul);
negop!(Ball);

#[cfg(test)]
mod known_pi_tests {
    use super::*;

    #[test]
    fn pi_from_memory_is_the_pi_that_was_summed() {
        for p in [1, 53, 128, 257] {
            let summed = pi_series(p, None).unwrap();
            for pi in [Ball::pi(p), Ball::pi(p)] {
                assert_eq!((pi.lo(), pi.hi()), (summed.lo(), summed.hi()));
                assert_eq!(pi.precision(), p);
            }
        }
    }
}
