//! Vectors of three binary64 numbers.

/// A point or a vector.
pub type V = [f64; 3];

/// `a - b`.
pub fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a + b`.
pub fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

/// The inner product.
pub fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The outer product.
pub fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

/// `a` times `s`.
pub fn scaled(a: V, s: f64) -> V {
    a.map(|x| x * s)
}

/// `a + s d`.
pub fn along(a: V, d: V, s: f64) -> V {
    [a[0] + s * d[0], a[1] + s * d[1], a[2] + s * d[2]]
}

/// The length.
pub fn length(a: V) -> f64 {
    dot(a, a).sqrt()
}

/// The length, with the square root of `libm`, which is the same code on every
/// target.
pub fn length_libm(a: V) -> f64 {
    libm::sqrt(dot(a, a))
}

/// How far apart two points are.
pub fn distance(a: V, b: V) -> f64 {
    length(sub(a, b))
}

/// Like [`unit`], with a cut-off: `None` also where the length is 1e-300 or less.
pub fn unit_above_tiny(a: V) -> Option<V> {
    let long = length(a);
    (long.is_finite() && long > 1e-300).then(|| scaled(a, 1.0 / long))
}

/// Each number over the length. Unlike [`unit`], this divides and tests nothing:
/// a vector with no length comes back as NaN.
pub fn divided_by_length(a: V) -> V {
    let long = length(a);
    a.map(|x| x / long)
}

/// The vector of length one the same way. `None` where it has no length.
pub fn unit(a: V) -> Option<V> {
    let long = length(a);
    (long > 0.0 && long.is_finite()).then(|| scaled(a, 1.0 / long))
}
