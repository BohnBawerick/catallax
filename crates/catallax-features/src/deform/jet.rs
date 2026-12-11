//! Interval power series for the refit proof (docs/evidence/p21-bend-twist.md).
//!
//! A [`Jet`] is a polynomial in two increments `a` and `b`, cut off above a
//! chosen power of each, whose coefficients are closed double intervals
//! rounded outward. Evaluating a formula on the jets `u + a` and `v + b`
//! gives intervals that hold the normalised derivatives
//! `d^(i+j) f / du^i dv^j / (i! j!)` of the formula at every point of the
//! box the two constant terms span: a single point for a tight Taylor
//! polynomial, or a whole cell for the bound of a remainder.

use catallax_numbers::{Ball, Interval, Rational};

/// The highest power of an increment a jet keeps.
pub(super) const ORDER: usize = 4;
const N: usize = ORDER + 1;
/// Sines and cosines are enclosed at this precision. A binary64 end point is
/// exact in it, and the enclosure is far tighter than the interval it
/// returns to.
const TRIG_BITS: u32 = 64;

pub(super) type I = Interval;

/// The interval holding one binary64 value, or everything for a NaN.
pub(super) fn point(value: f64) -> I {
    Interval::point(value).unwrap_or_else(Interval::entire)
}

/// The interval between two values, or everything where they do not make one.
pub(super) fn between(lo: f64, hi: f64) -> I {
    Interval::new(lo, hi).unwrap_or_else(Interval::entire)
}

pub(super) fn zero() -> I {
    point(0.0)
}

pub(super) fn one() -> I {
    point(1.0)
}

/// The tight enclosure of an exact value.
pub(super) fn rational(value: &Rational) -> I {
    Interval::from_rational(value)
}

/// Whether the interval is exactly zero, which makes a product with it zero.
pub(super) fn is_zero(x: &I) -> bool {
    x.lo() == 0.0 && x.hi() == 0.0
}

/// The largest absolute value in the interval.
pub(super) fn magnitude(x: &I) -> f64 {
    x.lo().abs().max(x.hi().abs())
}

/// The next binary64 value above a non-negative one.
pub(super) fn up(value: f64) -> f64 {
    if value.is_finite() {
        value.next_up()
    } else {
        f64::INFINITY
    }
}

/// Enclosures of the sine and cosine over an interval, from the kernel's
/// ball arithmetic, whose series carry their own tail bounds. An interval a
/// quarter radian or more across gets `[-1, 1]` from it, which is still an
/// enclosure.
pub(super) fn sin_cos(x: I) -> (I, I) {
    let whole = between(-1.0, 1.0);
    let (Some(lo), Some(hi)) = (
        Rational::from_f64_exact(x.lo()),
        Rational::from_f64_exact(x.hi()),
    ) else {
        return (whole, whole);
    };
    let ball = Ball::from_rational(&lo, TRIG_BITS).hull(&Ball::from_rational(&hi, TRIG_BITS));
    let clamp = |value: Ball| {
        let value = value.to_interval();
        between(value.lo().max(-1.0), value.hi().min(1.0))
    };
    (clamp(ball.sin()), clamp(ball.cos()))
}

/// The highest powers of the two increments a jet keeps.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Shape {
    pub u: usize,
    pub v: usize,
}

impl Shape {
    /// One variable, to the given power.
    pub(super) fn line(power: usize) -> Self {
        Self { u: power, v: 0 }
    }

    /// Two variables, each to the given power.
    pub(super) fn square(power: usize) -> Self {
        Self { u: power, v: power }
    }
}

/// A truncated power series with interval coefficients: `c[i][j]` is the
/// coefficient of `a^i b^j`.
#[derive(Clone, Debug)]
pub(super) struct Jet {
    shape: Shape,
    c: [[I; N]; N],
}

impl Jet {
    pub(super) fn constant(shape: Shape, value: I) -> Self {
        assert!(shape.u <= ORDER && shape.v <= ORDER);
        let mut c = [[zero(); N]; N];
        c[0][0] = value;
        Self { shape, c }
    }

    /// The variable of one axis at `value`: `value + a` or `value + b`.
    pub(super) fn variable(shape: Shape, axis: usize, value: I) -> Self {
        let mut jet = Self::constant(shape, value);
        if axis == 0 && shape.u >= 1 {
            jet.c[1][0] = one();
        }
        if axis == 1 && shape.v >= 1 {
            jet.c[0][1] = one();
        }
        jet
    }

    /// The series with the given coefficient of each `a^i b^j` the shape
    /// keeps.
    pub(super) fn from_coefficients(
        shape: Shape,
        mut coefficient: impl FnMut(usize, usize) -> I,
    ) -> Self {
        let mut jet = Self::constant(shape, zero());
        for i in 0..=shape.u {
            for j in 0..=shape.v {
                jet.c[i][j] = coefficient(i, j);
            }
        }
        jet
    }

    pub(super) fn shape(&self) -> Shape {
        self.shape
    }

    /// The coefficient of `a^i b^j`.
    pub(super) fn coefficient(&self, i: usize, j: usize) -> I {
        self.c[i][j]
    }

    pub(super) fn add(&self, other: &Self) -> Self {
        let mut out = self.clone();
        for i in 0..=self.shape.u {
            for j in 0..=self.shape.v {
                out.c[i][j] = self.c[i][j] + other.c[i][j];
            }
        }
        out
    }

    pub(super) fn sub(&self, other: &Self) -> Self {
        let mut out = self.clone();
        for i in 0..=self.shape.u {
            for j in 0..=self.shape.v {
                out.c[i][j] = self.c[i][j] - other.c[i][j];
            }
        }
        out
    }

    /// The jet times a constant.
    pub(super) fn scale(&self, factor: I) -> Self {
        let mut out = self.clone();
        for i in 0..=self.shape.u {
            for j in 0..=self.shape.v {
                out.c[i][j] = self.c[i][j] * factor;
            }
        }
        out
    }

    /// The jet plus a constant.
    pub(super) fn offset(&self, by: I) -> Self {
        let mut out = self.clone();
        out.c[0][0] = out.c[0][0] + by;
        out
    }

    /// The product, cut off at the shape. Exact zeros are skipped, so a jet
    /// that is linear in one variable costs a few terms.
    pub(super) fn mul(&self, other: &Self) -> Self {
        let Shape { u, v } = self.shape;
        let mut out = Self::constant(self.shape, zero());
        for p in 0..=u {
            for q in 0..=v {
                let x = self.c[p][q];
                if is_zero(&x) {
                    continue;
                }
                for r in 0..=u - p {
                    for s in 0..=v - q {
                        let y = other.c[r][s];
                        if is_zero(&y) {
                            continue;
                        }
                        out.c[p + r][q + s] = out.c[p + r][q + s] + x * y;
                    }
                }
            }
        }
        out
    }

    /// `sum_k d[k] n^k` for the jet's part `n` above its constant term, by
    /// Horner's rule. With `d[k] = f^(k)(c) / k!` at the constant term `c`
    /// this is the jet of `f` of the series: `n^k` starts at total power
    /// `k`, so the sum is complete after `shape.u + shape.v` terms.
    fn compose(&self, d: &[I]) -> Self {
        let mut n = self.clone();
        n.c[0][0] = zero();
        let mut out = Self::constant(self.shape, d[d.len() - 1]);
        for k in (0..d.len() - 1).rev() {
            out = out.mul(&n).offset(d[k]);
        }
        out
    }

    /// The sine and the cosine of the series.
    pub(super) fn sin_cos(&self) -> (Self, Self) {
        let (sin, cos) = sin_cos(self.c[0][0]);
        let terms = self.shape.u + self.shape.v + 1;
        let mut of_sin = Vec::with_capacity(terms);
        let mut of_cos = Vec::with_capacity(terms);
        let mut factorial = one();
        for k in 0..terms {
            if k > 0 {
                factorial = factorial * point(k as f64);
            }
            // The derivatives of the sine run sin, cos, -sin, -cos, and
            // those of the cosine one place ahead.
            let (s, c) = match k % 4 {
                0 => (sin, cos),
                1 => (cos, -sin),
                2 => (-sin, -cos),
                _ => (-cos, sin),
            };
            of_sin.push(s / factorial);
            of_cos.push(c / factorial);
        }
        (self.compose(&of_sin), self.compose(&of_cos))
    }

    /// The reciprocal of the series, or `None` where its constant term is
    /// not known to keep off zero.
    pub(super) fn recip(&self) -> Option<Self> {
        let c = self.c[0][0];
        if c.contains_zero() || !c.is_finite() {
            return None;
        }
        let inverse = one() / c;
        let terms = self.shape.u + self.shape.v + 1;
        let mut d = Vec::with_capacity(terms);
        let mut power = inverse;
        for _ in 0..terms {
            d.push(power);
            power = -(power * inverse);
        }
        Some(self.compose(&d))
    }
}

pub(super) type Jet3 = [Jet; 3];

/// `sum_k p[k] a[k]` for a constant vector `a`.
pub(super) fn dot(p: &Jet3, a: &[I; 3]) -> Jet {
    p[0].scale(a[0])
        .add(&p[1].scale(a[1]))
        .add(&p[2].scale(a[2]))
}

/// `a x p` for a constant vector `a`.
pub(super) fn cross(a: &[I; 3], p: &Jet3) -> Jet3 {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        p[k].scale(a[j]).sub(&p[j].scale(a[k]))
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn holds(x: I, value: f64) -> bool {
        x.lo() <= value && value <= x.hi() && x.width() <= 1e-9 * (1.0 + value.abs())
    }

    /// The jet of `sin(u v) / (2 + u)` at a point holds its derivatives,
    /// here against the closed forms of a few of them.
    #[test]
    fn a_jet_holds_the_normalised_derivatives() {
        let shape = Shape::square(ORDER);
        let (u0, v0) = (0.375_f64, -1.25_f64);
        let u = Jet::variable(shape, 0, point(u0));
        let v = Jet::variable(shape, 1, point(v0));
        let (sin, _) = u.mul(&v).sin_cos();
        let f = sin.mul(&u.offset(point(2.0)).recip().unwrap());
        let (s, c) = (u0 * v0).sin_cos();
        let w = 2.0 + u0;
        assert!(holds(f.coefficient(0, 0), s / w));
        // d/dv = u cos(u v) / (2 + u).
        assert!(holds(f.coefficient(0, 1), u0 * c / w));
        // d/du = v cos(u v) / (2 + u) - sin(u v) / (2 + u)^2.
        assert!(holds(f.coefficient(1, 0), v0 * c / w - s / (w * w)));
        // d^2/dv^2 / 2 = -u^2 sin(u v) / (2 (2 + u)).
        assert!(holds(f.coefficient(0, 2), -u0 * u0 * s / (2.0 * w)));
        // d^4/dv^4 / 24 = u^4 sin(u v) / (24 (2 + u)).
        assert!(holds(f.coefficient(0, 4), u0.powi(4) * s / (24.0 * w)));
    }

    /// Seeded with a box, every coefficient holds the value at each point of
    /// the box.
    #[test]
    fn a_box_jet_holds_every_point_jet() {
        let shape = Shape::square(ORDER);
        let wide = |axis, lo: f64, hi: f64| Jet::variable(shape, axis, between(lo, hi));
        let formula = |u: &Jet, v: &Jet| {
            let (sin, cos) = u.scale(point(3.0)).add(v).sin_cos();
            sin.mul(v).add(&cos.mul(&u.mul(u)))
        };
        let over = formula(&wide(0, 0.5, 0.75), &wide(1, -0.25, 0.0));
        for (u0, v0) in [(0.5, -0.25), (0.6, -0.1), (0.75, 0.0), (0.7, -0.2)] {
            let at = formula(
                &Jet::variable(shape, 0, point(u0)),
                &Jet::variable(shape, 1, point(v0)),
            );
            for i in 0..=ORDER {
                for j in 0..=ORDER {
                    let (wide, tight) = (over.coefficient(i, j), at.coefficient(i, j));
                    assert!(
                        wide.lo() <= tight.lo() && tight.hi() <= wide.hi(),
                        "{i} {j}: {wide:?} does not hold {tight:?}"
                    );
                }
            }
        }
    }
}
