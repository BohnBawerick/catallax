//! Exact rational helpers for recognised data.

use catallax_numbers::{Integer, Rational, Sign};

use crate::Vec3;

pub(crate) fn sub(a: &Vec3, b: &Vec3) -> Vec3 {
    std::array::from_fn(|i| &a[i] - &b[i])
}

pub(crate) fn dot(a: &Vec3, b: &Vec3) -> Rational {
    (0..3).fold(Rational::zero(), |s, i| s + &a[i] * &b[i])
}

pub(crate) fn cross(a: &Vec3, b: &Vec3) -> Vec3 {
    [
        &a[1] * &b[2] - &a[2] * &b[1],
        &a[2] * &b[0] - &a[0] * &b[2],
        &a[0] * &b[1] - &a[1] * &b[0],
    ]
}

pub(crate) fn is_zero(a: &Vec3) -> bool {
    a.iter().all(Rational::is_zero)
}

/// Floor of the square root of a non-negative integer.
pub(crate) fn isqrt(n: &Integer) -> Integer {
    if n.sign() != Sign::Positive {
        return Integer::zero();
    }
    let two = Integer::from_i64(2);
    let mut x = Integer::one().mul_pow2(n.bit_length().div_ceil(2));
    loop {
        let (q, _) = n.div_rem_floor(&x).expect("nonzero");
        let (y, _) = (&x + &q).div_rem_floor(&two).expect("two");
        if y >= x {
            return x;
        }
        x = y;
    }
}

/// The square root when it is rational.
pub(crate) fn rational_sqrt(q: &Rational) -> Option<Rational> {
    if q.sign() == Sign::Negative {
        return None;
    }
    let (n, d) = (isqrt(q.numerator()), isqrt(q.denominator()));
    (&n * &n == *q.numerator() && &d * &d == *q.denominator())
        .then(|| Rational::new(n, d).expect("nonzero denominator"))
}

/// How far a length may be off that is worked out from these numbers of a file.
///
/// A file rounds each number it writes, to 15 digits or more, so each is off by
/// as much as half a unit in the 15th: at most 5 parts in 10^15 of itself.
/// Subtracting two keeps that much of the larger one however small the
/// difference is. So the limit is a share of the numbers subtracted, and
/// a part far from the origin is measured as one at the origin.
pub(crate) fn rounding<'a>(numbers: impl IntoIterator<Item = &'a Rational>) -> f64 {
    1e-14
        * numbers
            .into_iter()
            .map(|n| n.to_f64_nearest().abs())
            .fold(0.0, f64::max)
}

/// The square root of a length a file gives by the ends of a line. Their last
/// digits seldom leave a rational one, so it is the simplest number within them.
/// Whether what is built from it fits is for the solid's own checks.
pub(crate) fn root_near(squared: &Rational) -> Rational {
    rational_sqrt(squared).unwrap_or_else(|| {
        let near = Rational::from_f64_exact(squared.to_f64_nearest().sqrt())
            .unwrap_or_else(Rational::zero);
        let slack = &near * &Rational::from_ratio(1, 1_000_000_000_000_000).expect("nonzero");
        Rational::simplest_between(&(&near - &slack), &(&near + &slack)).unwrap_or(near)
    })
}

/// The direction scaled to length one, when its length is rational.
pub(crate) fn unit(v: &Vec3) -> Option<Vec3> {
    let len = rational_sqrt(&dot(v, v))?;
    Some(std::array::from_fn(|i| &v[i] / &len))
}

/// The most a surface may move to fit its edges without anybody being asked, in
/// millimetres.
pub(crate) fn auto_cap() -> Rational {
    Rational::from_ratio(1, 100).expect("nonzero")
}

/// The parts of a millimetre an enclosure below is written in.
const SCALE: i64 = 1_000_000_000_000;

/// Decimal enclosure of `sqrt(q)` at 1e-12 mm: exact when `q` is a perfect square there.
pub(crate) fn sqrt_enclosure(q: &Rational) -> (Rational, Rational) {
    let s = Rational::from_i64(SCALE);
    let scaled = &(q * &s) * &s;
    let k = isqrt(&scaled.floor());
    let lo = Rational::new(k.clone(), Integer::from_i64(SCALE)).expect("nonzero");
    let exact = Rational::from_integer(&k * &k) == scaled;
    let hi = if exact {
        lo.clone()
    } else {
        Rational::new(&k + &Integer::one(), Integer::from_i64(SCALE)).expect("nonzero")
    };
    (lo, hi)
}

pub(crate) fn decimal(q: &Rational) -> String {
    q.to_decimal_exact().expect("terminating decimal")
}
