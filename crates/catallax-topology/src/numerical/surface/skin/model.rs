//! A function of two parameters as a polynomial of order two and a bound on
//! what that leaves out (Makino and Berz, "Taylor models and other validated
//! functional inclusion methods", 2003).
//!
//! What a cell of a surface does is worked out from these. Two terms that
//! cancel do so before anything is bounded, and the work does not grow with
//! the surface's degree.

use super::net::{Bezier, Net, choose};

/// The terms are 1, s, t, s^2, s t and t^2, with s and t from -1 to 1.
#[derive(Clone, Copy, Debug)]
pub(super) struct Model {
    pub c: [f64; 6],
    pub rest: f64,
}

/// The part of rounding each operation may add, for its largest number.
const ROUND: f64 = 1e-15;

impl Model {
    pub fn constant(value: f64) -> Self {
        let mut c = [0.0; 6];
        c[0] = value;
        Self { c, rest: 0.0 }
    }
    /// A polynomial over the unit square. The bound comes from its Bernstein
    /// coefficients less those of the terms kept.
    pub fn of(net: &Net) -> Self {
        // For each coefficient along an axis: what it weighs in the value, the
        // slope and the bend at the middle, and what s and s^2 are there.
        let rows = net.deg.map(|n| {
            let top = 0.5f64.powi(n as i32);
            let (row, n) = (choose(n), n as f64);
            row.iter()
                .enumerate()
                .map(|(i, x)| {
                    let (i, w) = (i as f64, x * top);
                    let bend = 2.0 * (i * (i - 1.0) - i * (n - 1.0) + 0.25 * n * (n - 1.0));
                    let s = if n > 0.0 { 2.0 * i / n - 1.0 } else { 0.0 };
                    let square = if n > 1.0 {
                        4.0 * i * (i - 1.0) / (n * (n - 1.0)) - 4.0 * i / n + 1.0
                    } else {
                        0.0
                    };
                    ([w, w * (2.0 * i - n), w * bend], [s, square])
                })
                .collect::<Vec<_>>()
        });
        let mut c = [0.0; 6];
        let mut most = 0.0f64;
        for (row, (u, _)) in net.c.chunks(net.deg[1] + 1).zip(&rows[0]) {
            for (x, (v, _)) in row.iter().zip(&rows[1]) {
                most = most.max(x.abs());
                let factors = [
                    u[0] * v[0],
                    u[1] * v[0],
                    u[0] * v[1],
                    u[2] * v[0],
                    u[1] * v[1],
                    u[0] * v[2],
                ];
                for (sum, f) in c.iter_mut().zip(factors) {
                    *sum += f * x;
                }
            }
        }
        let mut rest = 0.0f64;
        for (row, (_, u)) in net.c.chunks(net.deg[1] + 1).zip(&rows[0]) {
            for (x, (_, v)) in row.iter().zip(&rows[1]) {
                let kept = c[0]
                    + c[1] * u[0]
                    + c[2] * v[0]
                    + c[3] * u[1]
                    + c[4] * u[0] * v[0]
                    + c[5] * v[1];
                rest = rest.max((x - kept).abs());
            }
        }
        Self {
            c,
            rest: rest + 16.0 * ROUND * most,
        }
    }
    /// The way from one end of a parameter, from 0 to 1.
    pub fn way(axis: usize, end: usize) -> Self {
        let mut out = Self::constant(0.5);
        out.c[1 + axis] = if end == 0 { 0.5 } else { -0.5 };
        out
    }
    /// The largest change from the middle.
    pub fn spread(&self) -> f64 {
        self.c[1..].iter().map(|x| x.abs()).sum::<f64>() + self.rest
    }
    fn size(&self) -> f64 {
        self.c[0].abs() + self.spread()
    }
    pub fn times(&self, s: f64) -> Self {
        Self {
            c: self.c.map(|x| x * s),
            rest: self.rest * s.abs(),
        }
    }
    pub fn plus(&self, other: &Self, s: f64) -> Self {
        Self {
            c: std::array::from_fn(|k| self.c[k] + s * other.c[k]),
            rest: self.rest
                + s.abs() * other.rest
                + ROUND * (self.c[0].abs() + (s * other.c[0]).abs()),
        }
    }
    pub fn by(&self, other: &Self) -> Self {
        let (a, b) = (&self.c, &other.c);
        let c = [
            a[0] * b[0],
            a[0] * b[1] + a[1] * b[0],
            a[0] * b[2] + a[2] * b[0],
            a[0] * b[3] + a[3] * b[0] + a[1] * b[1],
            a[0] * b[4] + a[4] * b[0] + a[1] * b[2] + a[2] * b[1],
            a[0] * b[5] + a[5] * b[0] + a[2] * b[2],
        ];
        let first = |m: &[f64; 6]| m[1].abs() + m[2].abs();
        let second = |m: &[f64; 6]| m[3].abs() + m[4].abs() + m[5].abs();
        let (whole, wide) = (self.size(), other.size());
        let rest = first(a) * second(b)
            + second(a) * first(b)
            + second(a) * second(b)
            + self.rest * wide
            + other.rest * (whole - self.rest)
            + 4.0 * ROUND * whole * wide;
        Self { c, rest }
    }
    /// One over a function that is shown to be positive.
    pub fn over(&self) -> Option<Self> {
        let middle = self.c[0];
        if middle.is_nan() || middle <= 0.0 {
            return None;
        }
        let mut change = self.times(1.0 / middle);
        change.c[0] = 0.0;
        let most = change.spread();
        if most >= 0.9 {
            return None;
        }
        let mut out = change
            .by(&change)
            .plus(&change, -1.0)
            .plus(&Self::constant(1.0), 1.0);
        out.rest += most.powi(3) / (1.0 - most);
        Some(out.times(1.0 / middle))
    }
}

/// A point or a vector.
pub(super) type VModel = [Model; 3];

pub(super) fn sum(a: &VModel, b: &VModel, s: f64) -> VModel {
    std::array::from_fn(|k| a[k].plus(&b[k], s))
}
pub(super) fn scale(a: &VModel, b: &Model) -> VModel {
    a.each_ref().map(|x| x.by(b))
}
pub(super) fn dots(a: &VModel, b: &VModel) -> Model {
    a[0].by(&b[0])
        .plus(&a[1].by(&b[1]), 1.0)
        .plus(&a[2].by(&b[2]), 1.0)
}
pub(super) fn crosses(a: &VModel, b: &VModel) -> VModel {
    std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].by(&b[k]).plus(&a[k].by(&b[j]), -1.0)
    })
}

/// A piece of a surface with its derivatives in its own two variables, each
/// from 0 to 1: first along each, then twice along the first, along both,
/// and twice along the second.
pub(super) struct Jet {
    pub at: VModel,
    pub first: [VModel; 2],
    pub second: [VModel; 3],
}

impl Jet {
    pub fn of(net: &Bezier) -> Option<Self> {
        let of = |x: &[Net; 3]| x.each_ref().map(Model::of);
        let along = |x: &[Net; 3], axis: usize| x.each_ref().map(|n| n.derivative(axis));
        let xa = [along(&net.x, 0), along(&net.x, 1)];
        let xab = [along(&xa[0], 0), along(&xa[0], 1), along(&xa[1], 1)];
        let (at, first, second) = (of(&net.x), xa.each_ref().map(of), xab.each_ref().map(of));
        if net.w.plain() {
            let by = |x: &VModel| x.each_ref().map(|m| m.times(1.0 / net.w.c[0]));
            return Some(Self {
                at: by(&at),
                first: first.each_ref().map(by),
                second: second.each_ref().map(by),
            });
        }
        let wa = [net.w.derivative(0), net.w.derivative(1)];
        let wab = [
            wa[0].derivative(0),
            wa[0].derivative(1),
            wa[1].derivative(1),
        ];
        let (w1, w2) = (wa.each_ref().map(Model::of), wab.each_ref().map(Model::of));
        let one = Model::of(&net.w).over()?;
        let at = scale(&at, &one);
        let first: [VModel; 2] =
            std::array::from_fn(|k| scale(&sum(&first[k], &scale(&at, &w1[k]), -1.0), &one));
        let second = std::array::from_fn(|k| {
            let (i, j) = [(0, 0), (0, 1), (1, 1)][k];
            let less = sum(
                &sum(&scale(&first[i], &w1[j]), &scale(&first[j], &w1[i]), 1.0),
                &scale(&at, &w2[k]),
                1.0,
            );
            scale(&sum(&second[k], &less, -1.0), &one)
        });
        Some(Self { at, first, second })
    }
}
