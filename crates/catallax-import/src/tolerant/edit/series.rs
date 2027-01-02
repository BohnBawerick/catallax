//! Polynomials in two variables that carry a bound on what they leave out.
//!
//! A function over a part of a surface is held as a polynomial up to one order
//! on the square from -1 to 1 in both variables, and a number no smaller than
//! what the function is off it anywhere on the square. Sums, products, roots
//! and reciprocals keep both, so what comes out holds for every point of the
//! part and not only for those that were read (Makino and Berz, "Taylor models
//! and other validated functional inclusion methods", 2003). Two terms that
//! cancel do so before anything is bounded: the difference of two surfaces
//! that agree is small however large and bent the part is.

/// The highest order that is kept.
pub(super) const ORDER: usize = 6;
const COUNT: usize = start(ORDER + 1);

/// Where the terms of an order start. Those of order `k` are x^k, x^(k-1) y
/// and so on to y^k.
const fn start(k: usize) -> usize {
    k * (k + 1) / 2
}

#[derive(Clone, Copy, Debug)]
pub(super) struct Series {
    terms: [f64; COUNT],
    /// The highest order with a term.
    top: usize,
    /// The order up to which terms are kept.
    order: usize,
    /// What the function may be off the terms, anywhere on the square. Nothing
    /// is counted for a function that is only a guess.
    rest: f64,
    guess: bool,
}

/// A point or a vector of series.
pub(super) type Vector = [Series; 3];

impl Series {
    pub fn constant(value: f64) -> Self {
        let mut terms = [0.0; COUNT];
        terms[0] = value;
        Self {
            terms,
            top: 0,
            order: ORDER,
            rest: 0.0,
            guess: false,
        }
    }
    pub fn line(value: f64, slope: [f64; 2]) -> Self {
        let mut out = Self::constant(value);
        (out.terms[1], out.terms[2]) = (slope[0], slope[1]);
        out.top = 1;
        out
    }
    /// The sine and the cosine of an angle that goes from `middle - half` to
    /// `middle + half` along one of the variables.
    pub fn turn(middle: f64, half: f64, way: usize, order: usize) -> [Self; 2] {
        let (s, c) = libm::sincos(middle);
        let mut out = [Self::constant(s), Self::constant(c)];
        let mut share = 1.0;
        for k in 1..=order {
            share *= half / k as f64;
            // Each derivative is the one before it a quarter turn on.
            let next = [[c, -s], [-s, -c], [-c, s], [s, c]][(k - 1) % 4];
            for (series, x) in out.iter_mut().zip(next) {
                series.terms[start(k) + way * k] = x * share;
            }
        }
        for series in &mut out {
            (series.top, series.order) = (order, order);
            series.rest = share.abs() * half.abs() / (order + 1) as f64;
        }
        out
    }
    /// The term x^i y^j.
    fn add_term(&mut self, i: usize, j: usize, value: f64) {
        if i + j <= self.order {
            self.terms[start(i + j) + j] += value;
            self.top = self.top.max(i + j);
        } else {
            self.rest += value.abs();
        }
    }
    pub fn middle(&self) -> f64 {
        self.terms[0]
    }
    /// The same function with terms up to an order.
    pub fn to(mut self, order: usize) -> Self {
        if self.top > order {
            for x in &mut self.terms[start(order + 1)..start(self.top + 1)] {
                self.rest += x.abs();
                *x = 0.0;
            }
            self.top = order;
        }
        self.order = order;
        if self.guess {
            self.rest = 0.0;
        }
        self
    }
    /// Only the terms up to an order, as a guess that needs no bound.
    pub fn cut(mut self, order: usize) -> Self {
        self.guess = true;
        self.to(order)
    }
    /// A guess taken as a function of its own.
    pub fn settled(mut self) -> Self {
        (self.order, self.guess) = (ORDER, false);
        self
    }
    /// The size of the terms of each order.
    fn orders(&self) -> [f64; ORDER + 1] {
        let mut out = [0.0; ORDER + 1];
        for (k, sum) in out.iter_mut().enumerate().take(self.top + 1) {
            *sum = self.terms[start(k)..start(k + 1)]
                .iter()
                .map(|x| x.abs())
                .sum();
        }
        out
    }
    /// No value is farther from nothing than this.
    pub fn size(&self) -> f64 {
        self.orders().iter().sum::<f64>() + self.rest
    }
    /// No value is farther from the middle one than this.
    pub fn spread(&self) -> f64 {
        self.orders()[1..].iter().sum::<f64>() + self.rest
    }
    /// The least and the greatest value, from outside.
    pub fn range(&self) -> [f64; 2] {
        let mut out = [self.terms[0] - self.rest, self.terms[0] + self.rest];
        for k in 1..=self.top {
            for j in 0..=k {
                widen(&mut out, self.terms[start(k) + j], k % 2 == 0 && j % 2 == 0);
            }
        }
        out
    }
    /// The least and the greatest value where one variable is at an end.
    pub fn side(&self, way: usize, end: f64) -> [f64; 2] {
        let mut row = [0.0; ORDER + 1];
        for k in 0..=self.top {
            for j in 0..=k {
                let (held, free) = if way == 0 { (k - j, j) } else { (j, k - j) };
                let sign = if held % 2 == 1 { end } else { 1.0 };
                row[free] += sign * self.terms[start(k) + j];
            }
        }
        let mut out = [row[0] - self.rest, row[0] + self.rest];
        for (k, x) in row.iter().enumerate().skip(1) {
            widen(&mut out, *x, k % 2 == 0);
        }
        out
    }
    /// How much of what bends the function runs along each variable, and how
    /// much is not told.
    pub fn bends(&self) -> ([f64; 2], f64) {
        let mut out = [0.0; 2];
        for k in 2..=self.top {
            for j in 0..=k {
                let x = self.terms[start(k) + j].abs() / k as f64;
                out[0] += x * (k - j) as f64;
                out[1] += x * j as f64;
            }
        }
        (out, self.rest)
    }
    pub fn plus(mut self, other: &Self) -> Self {
        self.top = self.top.max(other.top);
        let count = start(other.top + 1);
        for (a, b) in self.terms[..count].iter_mut().zip(&other.terms) {
            *a += b;
        }
        self.rest += other.rest;
        self.guess |= other.guess;
        self.to(self.order.min(other.order))
    }
    pub fn less(self, other: &Self) -> Self {
        self.plus(&other.by(-1.0))
    }
    pub fn by(mut self, s: f64) -> Self {
        for x in &mut self.terms[..start(self.top + 1)] {
            *x *= s;
        }
        self.rest *= s.abs();
        self
    }
    pub fn times(&self, other: &Self) -> Self {
        let order = self.order.min(other.order);
        let mut out = Self::constant(0.0);
        out.order = order;
        out.top = (self.top + other.top).min(order);
        for k in 0..=self.top.min(order) {
            let a = &self.terms[start(k)..start(k + 1)];
            for l in 0..=other.top.min(order - k) {
                let b = &other.terms[start(l)..start(l + 1)];
                let sums = &mut out.terms[start(k + l)..start(k + l + 1)];
                for (i, x) in a.iter().enumerate() {
                    for (sum, y) in sums[i..].iter_mut().zip(b) {
                        catallax_numbers::tick();
                        *sum += x * y;
                    }
                }
            }
        }
        if self.guess || other.guess {
            out.guess = true;
            return out;
        }
        let (a, b) = (self.orders(), other.orders());
        let (whole, own): (f64, f64) = (a.iter().sum(), b.iter().sum());
        let mut rest = self.rest * (own + other.rest) + other.rest * whole;
        for (k, x) in a.iter().enumerate() {
            rest += x * b[(order + 1).saturating_sub(k)..].iter().sum::<f64>();
        }
        // The last digits.
        out.rest = rest + 4.0 * f64::EPSILON * whole * own;
        out
    }
    /// A function of `1 + g` from its power series in `g`, and a bound on the
    /// rest of it. `g` has no constant term.
    fn powers(g: &Self, powers: &[f64], rest: f64) -> Self {
        let last = powers.len() - 1;
        let mut out = Self::constant(powers[last]);
        for x in powers[..last].iter().rev() {
            out = out.times(g);
            out.terms[0] += x;
        }
        out.rest += rest;
        out
    }
    /// The function over its middle value, less one, and the size of that.
    fn about_one(&self) -> Option<(Self, f64)> {
        let mut g = self.by(1.0 / self.terms[0]);
        g.terms[0] = 0.0;
        let most = g.size();
        (most < 0.75).then_some((g, most))
    }
    /// One over the function, where it keeps well away from nothing.
    pub fn reciprocal(&self) -> Option<Self> {
        let (g, most) = self.about_one()?;
        let rest = most.powi(self.order as i32 + 1) / (1.0 - most);
        let powers = [1.0, -1.0, 1.0, -1.0, 1.0, -1.0, 1.0];
        let powers = &powers[..=self.order];
        Some(Self::powers(&g, powers, rest).by(1.0 / self.terms[0]))
    }
    /// The root of a function that keeps well above nothing.
    pub fn root(&self) -> Option<Self> {
        if self.terms[0].is_nan() || self.terms[0] <= 0.0 {
            return None;
        }
        let (g, most) = self.about_one()?;
        let powers: [f64; ORDER + 2] = [
            1.0,
            0.5,
            -1.0 / 8.0,
            1.0 / 16.0,
            -5.0 / 128.0,
            7.0 / 256.0,
            -21.0 / 1024.0,
            33.0 / 2048.0,
        ];
        let next = self.order + 1;
        let rest = powers[next].abs() * most.powi(next as i32) * (1.0 - most).sqrt()
            / (1.0 - most).powi(next as i32);
        Some(Self::powers(&g, &powers[..next], rest).by(self.terms[0].sqrt()))
    }
}

/// Adds a term to a range. A term even in both variables has one sign.
fn widen(range: &mut [f64; 2], x: f64, even: bool) {
    if !even || x < 0.0 {
        range[0] -= x.abs();
    }
    if !even || x > 0.0 {
        range[1] += x.abs();
    }
}

pub(super) fn dot(a: &Vector, b: &Vector) -> Series {
    a[0].times(&b[0])
        .plus(&a[1].times(&b[1]))
        .plus(&a[2].times(&b[2]))
}

pub(super) fn cross(a: &Vector, b: &Vector) -> Vector {
    let part = |i: usize, j: usize| a[i].times(&b[j]).less(&a[j].times(&b[i]));
    [part(1, 2), part(2, 0), part(0, 1)]
}

pub(super) fn less(a: &Vector, b: &Vector) -> Vector {
    std::array::from_fn(|i| a[i].less(&b[i]))
}

/// No vector is longer than this.
pub(super) fn long(a: &Vector) -> f64 {
    let [x, y, z] = [0, 1, 2].map(|i| a[i].size());
    (x * x + y * y + z * z).sqrt()
}

/// A polynomial patch in homogeneous coordinates, by the powers of its two
/// variables, each from -1 to 1. A curve is a patch of one row.
pub(super) struct Net(Vec<Vec<[f64; 4]>>);

/// What a patch is at the places two series give: its homogeneous coordinates
/// and their two derivatives.
pub(super) struct Read {
    pub point: [Series; 4],
    pub along: [[Series; 4]; 2],
}

/// The powers of each Bernstein polynomial of a degree on -1 to 1.
fn bernstein(degree: usize) -> Vec<Vec<f64>> {
    (0..=degree)
        .map(|i| {
            let mut out = vec![0.0; degree + 1];
            out[0] = 1.0;
            for k in 0..degree {
                // Times (1 + x) / 2 as often as the control's own number, then
                // times (1 - x) / 2, and the binomial on the way.
                let sign = if k < i { 0.5 } else { -0.5 };
                for j in (0..=k + 1).rev() {
                    let below = if j > 0 { out[j - 1] } else { 0.0 };
                    out[j] = 0.5 * out[j] + sign * below;
                }
            }
            let choose = (0..i).fold(1.0, |c, k| c * (degree - k) as f64 / (k + 1) as f64);
            out.into_iter().map(|x| x * choose).collect()
        })
        .collect()
}

impl Net {
    /// From the control points of a Bezier patch, first variable first.
    pub fn of(controls: &[Vec<[f64; 4]>]) -> Self {
        let turn = [
            bernstein(controls.len() - 1),
            bernstein(controls[0].len() - 1),
        ];
        let mut out = vec![vec![[0.0; 4]; controls[0].len()]; controls.len()];
        for (row, a) in controls.iter().zip(&turn[0]) {
            let mut powers = vec![[0.0f64; 4]; row.len()];
            for (control, b) in row.iter().zip(&turn[1]) {
                for (sum, y) in powers.iter_mut().zip(b) {
                    for (s, c) in sum.iter_mut().zip(control) {
                        catallax_numbers::tick();
                        *s += y * c;
                    }
                }
            }
            for (sums, x) in out.iter_mut().zip(a) {
                for (sum, power) in sums.iter_mut().zip(&powers) {
                    for (s, c) in sum.iter_mut().zip(power) {
                        catallax_numbers::tick();
                        *s += x * c;
                    }
                }
            }
        }
        Self(out)
    }
    /// The patch itself, over its own variables.
    pub fn whole(&self, order: usize) -> Read {
        let mut point = [Series::constant(0.0).to(order); 4];
        let mut along = [point; 2];
        for (i, row) in self.0.iter().enumerate() {
            for (j, c) in row.iter().enumerate() {
                for x in 0..4 {
                    point[x].add_term(i, j, c[x]);
                    if i > 0 {
                        along[0][x].add_term(i - 1, j, i as f64 * c[x]);
                    }
                    if j > 0 {
                        along[1][x].add_term(i, j - 1, j as f64 * c[x]);
                    }
                }
            }
        }
        Read { point, along }
    }
    /// The patch where two series lead.
    pub fn at(&self, [s, t]: &[Series; 2]) -> Read {
        let powers = |x: &Series, count: usize| -> Vec<Series> {
            let mut out = vec![Series::constant(1.0)];
            for k in 1..count {
                let next = out[k - 1].times(x);
                out.push(next);
            }
            out
        };
        let (rows, columns) = (self.0.len(), self.0[0].len());
        let (s, t) = (powers(s, rows), powers(t, columns));
        let none = Series::constant(0.0);
        let mut point = [none; 4];
        let mut along = [point; 2];
        for (j, power) in t.iter().enumerate() {
            for x in 0..4 {
                // Along the first variable at one power of the second.
                let (mut sum, mut steep) = (none, none);
                for i in 0..rows {
                    catallax_numbers::tick();
                    let c = self.0[i][j][x];
                    if c == 0.0 {
                        continue;
                    }
                    sum = sum.plus(&s[i].by(c));
                    if i > 0 {
                        steep = steep.plus(&s[i - 1].by(i as f64 * c));
                    }
                }
                let times = |a: &Series, b: &Series, k: usize| {
                    if k == 0 { *a } else { a.times(b) }
                };
                point[x] = point[x].plus(&times(&sum, power, j));
                along[0][x] = along[0][x].plus(&times(&steep, power, j));
                if j > 0 {
                    let part = times(&sum, &t[j - 1], j - 1).by(j as f64);
                    along[1][x] = along[1][x].plus(&part);
                }
            }
        }
        Read { point, along }
    }
    /// The largest second derivatives in space and the largest derivatives of
    /// the weight, for variables no farther from nothing than `most`: along
    /// the first twice, along both, along the second twice.
    pub fn second(&self, most: [f64; 2]) -> [[f64; 2]; 3] {
        let mut out = [[0.0f64; 2]; 3];
        for (i, row) in self.0.iter().enumerate() {
            for (j, c) in row.iter().enumerate() {
                let long = (c[0] * c[0] + c[1] * c[1] + c[2] * c[2]).sqrt();
                let part = |a: usize, b: usize, times: usize| {
                    if i < a || j < b {
                        return 0.0;
                    }
                    times as f64 * most[0].powi((i - a) as i32) * most[1].powi((j - b) as i32)
                };
                let shares = [
                    part(2, 0, i * i.saturating_sub(1)),
                    part(1, 1, i * j),
                    part(0, 2, j * j.saturating_sub(1)),
                ];
                for (sum, share) in out.iter_mut().zip(shares) {
                    catallax_numbers::tick();
                    sum[0] += share * long;
                    sum[1] += share * c[3].abs();
                }
            }
        }
        out
    }
}

impl Read {
    /// The point and the derivatives in space. `None` where the weight is not
    /// kept away from nothing.
    pub fn in_space(&self) -> Option<(Vector, [Vector; 2])> {
        let weight = &self.point[3];
        if weight.spread() <= 1e-14 * weight.middle() {
            let s = 1.0 / weight.middle();
            let part = |all: &[Series; 4]| std::array::from_fn(|i| all[i].by(s));
            return Some((part(&self.point), self.along.each_ref().map(part)));
        }
        if weight.middle().is_nan() || weight.middle() <= 0.0 {
            return None;
        }
        let over = weight.reciprocal()?;
        let point: Vector = std::array::from_fn(|i| self.point[i].times(&over));
        let along = self
            .along
            .each_ref()
            .map(|all| std::array::from_fn(|i| all[i].less(&point[i].times(&all[3])).times(&over)));
        Some((point, along))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Every value of a function built by sums, products, a root, a reciprocal
    /// and a turn is within its terms and their rest, and the rest falls as the
    /// seventh power of the size of the part.
    #[test]
    fn a_function_is_within_its_terms_and_rest() {
        let mut rests = Vec::new();
        for size in [0.4, 0.2, 0.1] {
            let x = Series::line(0.7, [size, 0.0]);
            let y = Series::line(-0.3, [0.3 * size, size]);
            let [sine, cosine] = Series::turn(1.1, size, 0, ORDER);
            let sum = x.times(&x).plus(&y.times(&y)).plus(&Series::constant(1.0));
            let all = sum.root().unwrap().times(&sine);
            let all = all.plus(&cosine.times(&sum.reciprocal().unwrap()));
            let [low, high] = all.range();
            for i in -8..=8 {
                for j in -8..=8 {
                    let (a, b) = (f64::from(i) / 8.0, f64::from(j) / 8.0);
                    let (p, q) = (0.7 + size * a, -0.3 + size * (0.3 * a + b));
                    let own = p * p + q * q + 1.0;
                    let (s, c) = libm::sincos(1.1 + size * a);
                    let value = own.sqrt() * s + c / own;
                    assert!(value >= low && value <= high);
                    let mut read = 0.0;
                    for k in 0..=ORDER {
                        for l in 0..=k {
                            let power = a.powi((k - l) as i32) * b.powi(l as i32);
                            read += all.terms[start(k) + l] * power;
                        }
                    }
                    assert!((value - read).abs() <= all.rest, "{size}: {value} {read}");
                }
            }
            rests.push(all.rest);
        }
        assert!(rests[0] > 60.0 * rests[1] && rests[1] > 60.0 * rests[2]);
    }
}
