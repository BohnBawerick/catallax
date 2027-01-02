//! Vector helpers over exact and enclosing numbers, written once.
//!
//! The functions take arrays of `Rational`, `Real` or `Ball`. None of them is
//! charged. A `Real` remembers how it was built and the width of a `Ball`
//! depends on the order of its operations, so the order written here is part of
//! what each function answers. [`by_value`] holds the forms for a number that
//! is copied, such as `Interval`.
//!
//! The binary64 forms are in `catallax_shapes::binary64::vector`.

use std::ops::{Add, Mul, Sub};

/// The dot product, summed from the first coordinate to the last.
///
/// # Panics
///
/// On arrays of no coordinates.
pub fn dot<T, const N: usize>(a: &[T; N], b: &[T; N]) -> T
where
    for<'x> &'x T: Add<Output = T> + Mul<Output = T>,
{
    let mut sum = &a[0] * &b[0];
    for axis in 1..N {
        sum = &sum + &(&a[axis] * &b[axis]);
    }
    sum
}

/// The cross product of two vectors in space.
pub fn cross<T>(a: &[T; 3], b: &[T; 3]) -> [T; 3]
where
    for<'x> &'x T: Sub<Output = T> + Mul<Output = T>,
{
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

/// The cross product of two vectors in the plane.
pub fn cross2<T>(a: &[T; 2], b: &[T; 2]) -> T
where
    for<'x> &'x T: Sub<Output = T> + Mul<Output = T>,
{
    &(&a[0] * &b[1]) - &(&a[1] * &b[0])
}

/// `a + b`, coordinate by coordinate.
pub fn add<T, const N: usize>(a: &[T; N], b: &[T; N]) -> [T; N]
where
    for<'x> &'x T: Add<Output = T>,
{
    std::array::from_fn(|axis| &a[axis] + &b[axis])
}

/// `a - b`, coordinate by coordinate.
pub fn sub<T, const N: usize>(a: &[T; N], b: &[T; N]) -> [T; N]
where
    for<'x> &'x T: Sub<Output = T>,
{
    std::array::from_fn(|axis| &a[axis] - &b[axis])
}

/// Each coordinate times `factor`, with the coordinate as the left operand.
pub fn scale<T, const N: usize>(a: &[T; N], factor: &T) -> [T; N]
where
    for<'x> &'x T: Mul<Output = T>,
{
    std::array::from_fn(|axis| &a[axis] * factor)
}

/// The forms for a number that is copied, such as `Interval`. The `_ref` forms take references.
pub mod by_value {
    use std::ops::{Add, Mul, Sub};

    /// The dot product, summed from the first coordinate to the last.
    pub fn dot<T>(a: [T; 3], b: [T; 3]) -> T
    where
        T: Copy + Add<Output = T> + Mul<Output = T>,
    {
        dot_ref(&a, &b)
    }

    /// [`dot`] of two vectors held by reference.
    pub fn dot_ref<T>(a: &[T; 3], b: &[T; 3]) -> T
    where
        T: Copy + Add<Output = T> + Mul<Output = T>,
    {
        a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    }

    /// The cross product of two vectors in space.
    pub fn cross<T>(a: [T; 3], b: [T; 3]) -> [T; 3]
    where
        T: Copy + Sub<Output = T> + Mul<Output = T>,
    {
        cross_ref(&a, &b)
    }

    /// [`cross`] of two vectors held by reference.
    pub fn cross_ref<T>(a: &[T; 3], b: &[T; 3]) -> [T; 3]
    where
        T: Copy + Sub<Output = T> + Mul<Output = T>,
    {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    }
}
