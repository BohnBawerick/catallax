//! Polynomials over a piece, as controls in Bernstein form.
//!
//! The controls of a polynomial bound it, and products and sums keep them exact
//! but for rounding (R. Farouki and V. Rajan, "Algorithms for polynomials in
//! Bernstein form", 1988). So terms that cancel along a whole piece, as they do
//! where two faces nearly coincide, cancel in the controls and leave a range as
//! narrow as the difference itself.

use super::cell::{point, span};
use catallax_numbers::Interval;

#[derive(Clone)]
pub(super) struct Poly {
    /// Controls along the first and the second parameter. The first is the outer
    /// index.
    count: [usize; 2],
    terms: Vec<Interval>,
}

fn choose(n: usize, k: usize) -> f64 {
    (0..k.min(n - k))
        .fold(1.0_f64, |c, i| c * (n - i) as f64 / (i + 1) as f64)
        .round()
}

impl Poly {
    pub(super) fn new(count: [usize; 2], terms: Vec<Interval>) -> Self {
        debug_assert_eq!(count[0] * count[1], terms.len());
        Self { count, terms }
    }
    pub(super) fn constant(value: Interval) -> Self {
        Self::new([1, 1], vec![value])
    }

    pub(super) fn terms(&self) -> &[Interval] {
        &self.terms
    }

    pub(super) fn by(&self, factor: Interval) -> Self {
        let terms = self.terms.iter().map(|x| *x * factor).collect();
        Self::new(self.count, terms)
    }

    pub(super) fn times(&self, other: &Self) -> Self {
        if other.terms.len() == 1 {
            return self.by(other.terms[0]);
        }
        if self.terms.len() == 1 {
            return other.by(self.terms[0]);
        }
        let shared = |p: &Self| -> Vec<Interval> {
            let [n, m] = p.count;
            (0..n * m)
                .map(|at| p.terms[at] * point(choose(n - 1, at / m) * choose(m - 1, at % m)))
                .collect()
        };
        let (a, b) = (shared(self), shared(other));
        let count: [usize; 2] = std::array::from_fn(|k| self.count[k] + other.count[k] - 1);
        let mut terms = vec![point(0.0); count[0] * count[1]];
        for (i, x) in a.iter().enumerate() {
            for (j, y) in b.iter().enumerate() {
                let row = i / self.count[1] + j / other.count[1];
                let column = i % self.count[1] + j % other.count[1];
                let at = row * count[1] + column;
                terms[at] = terms[at] + *x * *y;
            }
        }
        for (at, term) in terms.iter_mut().enumerate() {
            let share = choose(count[0] - 1, at / count[1]) * choose(count[1] - 1, at % count[1]);
            *term = *term / point(share);
        }
        Self::new(count, terms)
    }

    /// The same polynomial with more controls.
    fn raised(&self, count: [usize; 2]) -> Self {
        if self.count == count {
            return self.clone();
        }
        let more: [usize; 2] = std::array::from_fn(|k| count[k] + 1 - self.count[k]);
        if self.terms.len() == 1 {
            return Self::new(count, vec![self.terms[0]; count[0] * count[1]]);
        }
        self.times(&Self::new(more, vec![point(1.0); more[0] * more[1]]))
    }

    fn joined(&self, other: &Self, with: impl Fn(Interval, Interval) -> Interval) -> Self {
        let count: [usize; 2] = std::array::from_fn(|k| self.count[k].max(other.count[k]));
        let (a, b) = (self.raised(count), other.raised(count));
        let pairs = a.terms.iter().zip(&b.terms);
        Self::new(count, pairs.map(|(x, y)| with(*x, *y)).collect())
    }
    pub(super) fn plus(&self, other: &Self) -> Self {
        self.joined(other, |x, y| x + y)
    }
    pub(super) fn minus(&self, other: &Self) -> Self {
        self.joined(other, |x, y| x - y)
    }

    pub(super) fn range(&self) -> Interval {
        self.terms[1..]
            .iter()
            .fold(self.terms[0], |all, x| all.hull(x))
    }

    /// The range of this over a polynomial with positive controls. The value is
    /// a mean of the controls' quotients.
    pub(super) fn over(&self, below: &Self) -> Option<Interval> {
        let quotients = self.joined(below, |x, y| {
            if y.lo() > 0.0 {
                x / y
            } else {
                Interval::entire()
            }
        });
        let range = quotients.range();
        range.is_finite().then(|| span(range.lo(), range.hi()))
    }
}
