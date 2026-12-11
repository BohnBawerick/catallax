//! A bounded hardware-interval proof for bicubic or lower source spans.
//! Subdivision restricts the error polynomials instead of rebuilding the
//! surface, its normal, and the error polynomials on every child.

use super::Grid;
use catallax_numbers::{Decider, Interval, Rational, Refusal, Sign};

type Degrees = [usize; 2];

pub(super) enum Span<T> {
    Within(T),
    Outside,
    Unresolved,
}

fn point(v: f64) -> Interval {
    Interval::point(v).unwrap()
}

fn sum(values: impl Iterator<Item = Interval>) -> Interval {
    values.fold(point(0.0), |a, b| a + b)
}

fn length(v: [Interval; 3]) -> Interval {
    sum(v.into_iter().map(|x| x.square())).sqrt().unwrap()
}

// The source and fit degrees are at most three. The largest intermediate
// degree is seventeen; its binomial coefficients are exact doubles.
fn choose(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    (0..k).fold(1_u32, |v, i| v * (n - i) as u32 / (i + 1) as u32) as f64
}

struct Polynomial {
    degree: Degrees,
    coefficients: Vec<Interval>,
}

impl Polynomial {
    fn new(degree: Degrees, dec: &mut Decider) -> Result<Self, Refusal> {
        let count = (degree[0] + 1) * (degree[1] + 1);
        dec.charge_work(count as u64)?;
        Ok(Self {
            degree,
            coefficients: vec![point(0.0); count],
        })
    }

    fn index(&self, u: usize, v: usize) -> usize {
        u * (self.degree[1] + 1) + v
    }

    fn coordinates(&self) -> impl Iterator<Item = (usize, usize)> + use<> {
        let [u, v] = self.degree;
        (0..=u).flat_map(move |i| (0..=v).map(move |j| (i, j)))
    }

    fn at(&self, u: usize, v: usize) -> Interval {
        self.coefficients[self.index(u, v)]
    }

    fn transform(
        &mut self,
        weight: impl Fn(usize, usize, usize) -> Interval,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let mut next = vec![point(0.0); self.coefficients.len()];
        for axis in 0..2 {
            let n = self.degree[axis];
            dec.charge_work((self.coefficients.len() * (n + 1)) as u64)?;
            for (u, v) in self.coordinates() {
                let i = [u, v][axis];
                next[self.index(u, v)] = sum((0..=i).map(|j| {
                    let value = if axis == 0 {
                        self.at(j, v)
                    } else {
                        self.at(u, j)
                    };
                    value * weight(n, i, j)
                }));
            }
            std::mem::swap(&mut self.coefficients, &mut next);
        }
        Ok(())
    }

    fn power(net: &Grid, dec: &mut Decider) -> Result<Self, Refusal> {
        dec.reserve_rational_copies(&net.v)?;
        if net.v.iter().all(|v| v == &net.v[0]) {
            return Ok(Self {
                degree: [0; 2],
                coefficients: vec![Interval::from_rational(&net.v[0])],
            });
        }
        let mut polynomial = Self {
            degree: net.deg,
            coefficients: net.v.iter().map(Interval::from_rational).collect(),
        };
        polynomial.transform(
            |n, i, j| {
                let c = choose(n, i) * choose(i, j);
                point(if (i - j).is_multiple_of(2) { c } else { -c })
            },
            dec,
        )?;
        Ok(polynomial)
    }

    fn bernstein(mut self, dec: &mut Decider) -> Result<Self, Refusal> {
        self.transform(|n, i, j| point(choose(i, j)) / point(choose(n, j)), dec)?;
        Ok(self)
    }

    fn minus(self, other: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        let degree = std::array::from_fn(|i| self.degree[i].max(other.degree[i]));
        let mut result = if degree == self.degree {
            self
        } else {
            let mut result = Self::new(degree, dec)?;
            for (u, v) in self.coordinates() {
                let i = result.index(u, v);
                result.coefficients[i] = self.at(u, v);
            }
            result
        };
        dec.charge_work(other.coefficients.len() as u64)?;
        for (u, v) in other.coordinates() {
            let i = result.index(u, v);
            result.coefficients[i] = result.coefficients[i] - other.at(u, v);
        }
        Ok(result)
    }

    fn times(&self, other: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut result = Self::new(
            std::array::from_fn(|i| self.degree[i] + other.degree[i]),
            dec,
        )?;
        dec.charge_work((self.coefficients.len() * other.coefficients.len()) as u64)?;
        for (u, v) in self.coordinates() {
            for (i, j) in other.coordinates() {
                let k = result.index(u + i, v + j);
                result.coefficients[k] = result.coefficients[k] + self.at(u, v) * other.at(i, j);
            }
        }
        Ok(result)
    }

    fn derivative(&self, axis: usize, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut degree = self.degree;
        degree[axis] = degree[axis].saturating_sub(1);
        let mut result = Self::new(degree, dec)?;
        if self.degree[axis] != 0 {
            for (u, v) in result.coordinates() {
                let i = result.index(u, v);
                let scale = point(([u, v][axis] + 1) as f64);
                result.coefficients[i] = self.at(u + usize::from(axis == 0), v + axis) * scale;
            }
        }
        Ok(result)
    }

    fn midpoint(&self, dec: &mut Decider) -> Result<Interval, Refusal> {
        dec.charge_work(self.coefficients.len() as u64)?;
        let half = point(0.5);
        let [u, v] = self.degree;
        Ok((0..=u).rev().fold(point(0.0), |total, i| {
            total * half
                + (0..=v)
                    .rev()
                    .fold(point(0.0), |row, j| row * half + self.at(i, j))
        }))
    }

    fn range(&self, dec: &mut Decider) -> Result<Interval, Refusal> {
        dec.charge_work(self.coefficients.len() as u64)?;
        Ok(self.coefficients[1..]
            .iter()
            .fold(self.coefficients[0], |range, value| range.hull(value)))
    }

    fn halves(&self, axis: usize, dec: &mut Decider) -> Result<[Self; 2], Refusal> {
        let [mut lo, mut hi] = [Self::new(self.degree, dec)?, Self::new(self.degree, dec)?];
        let n = self.degree[axis];
        dec.charge_work((self.coefficients.len() * (n + 1)) as u64)?;
        let mut row = Vec::with_capacity(n + 1);
        for j in 0..=self.degree[1 - axis] {
            let index = |i| {
                if axis == 0 {
                    self.index(i, j)
                } else {
                    self.index(j, i)
                }
            };
            row.extend((0..=n).map(|i| self.coefficients[index(i)]));
            for level in 0..=n {
                lo.coefficients[index(level)] = row[0];
                hi.coefficients[index(n - level)] = row[n - level];
                for i in 0..n - level {
                    row[i] = (row[i] + row[i + 1]) * point(0.5);
                }
            }
            row.clear();
        }
        Ok([lo, hi])
    }
}

fn three<T>(mut f: impl FnMut(usize) -> Result<T, Refusal>) -> Result<[T; 3], Refusal> {
    Ok([f(0)?, f(1)?, f(2)?])
}

fn cross(
    a: &[Polynomial; 3],
    b: &[Polynomial; 3],
    dec: &mut Decider,
) -> Result<[Polynomial; 3], Refusal> {
    three(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        a[j].times(&b[k], dec)?.minus(&a[k].times(&b[j], dec)?, dec)
    })
}

struct ErrorPolynomials {
    weight: Polynomial,
    delta: [Polynomial; 3],
    normal: [Polynomial; 3],
    transverse: [Polynomial; 3],
    residual: Polynomial,
}

impl ErrorPolynomials {
    fn bound(&self, distance: Interval, dec: &mut Decider) -> Result<f64, Refusal> {
        let weight = self.weight.range(dec)?;
        let a = three(|i| self.delta[i].range(dec))?;
        let n = three(|i| self.normal[i].range(dec))?;
        let normal = length(n);
        if weight.lo() <= 0.0
            || normal.lo() <= 0.0
            || (distance * sum(a.into_iter().zip(n).map(|(a, n)| a * n))).lo() <= 0.0
        {
            return Ok(f64::INFINITY);
        }
        // Only upper bounds matter: use the lower ends of the positive divisors.
        let w = point(weight.lo());
        let transverse =
            length(three(|i| self.transverse[i].range(dec))?) / (w * point(normal.lo()));
        let defect = self.residual.range(dec)?;
        let defect = point(defect.lo().abs().max(defect.hi().abs())) / w.square();
        let magnitude = point(distance.lo().abs().min(distance.hi().abs()));
        Ok((transverse + (defect + transverse.square()) / magnitude).hi())
    }

    fn split(&self, axis: usize, dec: &mut Decider) -> Result<[Self; 2], Refusal> {
        let [wl, wh] = self.weight.halves(axis, dec)?;
        let [[a0l, a0h], [a1l, a1h], [a2l, a2h]] = three(|i| self.delta[i].halves(axis, dec))?;
        let [[n0l, n0h], [n1l, n1h], [n2l, n2h]] = three(|i| self.normal[i].halves(axis, dec))?;
        let [[t0l, t0h], [t1l, t1h], [t2l, t2h]] = three(|i| self.transverse[i].halves(axis, dec))?;
        let [rl, rh] = self.residual.halves(axis, dec)?;
        Ok([
            Self {
                weight: wl,
                delta: [a0l, a1l, a2l],
                normal: [n0l, n1l, n2l],
                transverse: [t0l, t1l, t2l],
                residual: rl,
            },
            Self {
                weight: wh,
                delta: [a0h, a1h, a2h],
                normal: [n0h, n1h, n2h],
                transverse: [t0h, t1h, t2h],
                residual: rh,
            },
        ])
    }

    fn misses_at_corner(
        &self,
        distance: Interval,
        target: f64,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        dec.charge_work(4 * 16)?;
        for i in [0, 1] {
            for j in [0, 1] {
                let at = |p: &Polynomial| p.at(i * p.degree[0], j * p.degree[1]);
                let weight = at(&self.weight);
                let n = self.normal.each_ref().map(at);
                let norm = length(n);
                if weight.lo() > 0.0 && norm.lo() > 0.0 {
                    let error = std::array::from_fn(|k| {
                        at(&self.delta[k]) / weight - distance * n[k] / norm
                    });
                    if length(error).lo() > target {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    fn prove(
        &self,
        distance: Interval,
        tolerance: Interval,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Span<f64>, Refusal> {
        let bound = self.bound(distance, dec)?;
        if bound <= tolerance.lo() {
            return Ok(Span::Within(bound));
        }
        if self.misses_at_corner(distance, tolerance.hi(), dec)? {
            return Ok(Span::Outside);
        }
        if depth == 6 {
            return Ok(Span::Unresolved);
        }
        let [lo, hi] = self.split(depth % 2, dec)?;
        let low = match lo.prove(distance, tolerance, depth + 1, dec)? {
            Span::Within(low) => low,
            failure => return Ok(failure),
        };
        Ok(match hi.prove(distance, tolerance, depth + 1, dec)? {
            Span::Within(high) => Span::Within(low.max(high)),
            failure => failure,
        })
    }
}

pub(super) fn prove(
    source: &[Grid; 4],
    fit: &[Grid; 3],
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Span<Rational>, Refusal> {
    let [degree_u, degree_v] = source[0].deg;
    if !(1..=3).contains(&degree_u)
        || !(1..=3).contains(&degree_v)
        || tolerance.sign() != Sign::Positive
    {
        return Ok(Span::Unresolved);
    }
    let distance = Interval::from_rational(distance);
    let tolerance = Interval::from_rational(tolerance);
    if !distance.is_finite() || distance.contains_zero() || !tolerance.is_finite() {
        return Ok(Span::Unresolved);
    }
    let xyz = three(|i| Polynomial::power(&source[i], dec))?;
    let w = Polynomial::power(&source[3], dec)?;
    let a = three(|i| {
        Polynomial::power(&fit[i], dec)?
            .times(&w, dec)?
            .minus(&xyz[i], dec)
    })?;
    let mut tangent = |axis| {
        let dw = w.derivative(axis, dec)?;
        three(|i| {
            xyz[i]
                .derivative(axis, dec)?
                .times(&w, dec)?
                .minus(&xyz[i].times(&dw, dec)?, dec)
        })
    };
    let n = cross(&tangent(0)?, &tangent(1)?, dec)?;
    let normal_at = three(|i| n[i].midpoint(dec))?;
    let normal_length = length(normal_at);
    if normal_length.lo() > 0.0 {
        let weight = w.midpoint(dec)?;
        let delta =
            three(|i| Ok(a[i].midpoint(dec)? / weight - distance * normal_at[i] / normal_length))?;
        if length(delta).lo() > tolerance.hi() {
            return Ok(Span::Outside);
        }
    }
    let t = cross(&a, &n, dec)?;
    let mut residual = w.times(&w, dec)?;
    let distance_squared = distance.square();
    dec.charge_work(residual.coefficients.len() as u64)?;
    for coefficient in &mut residual.coefficients {
        *coefficient = *coefficient * distance_squared;
    }
    for coordinate in &a {
        residual = residual.minus(&coordinate.times(coordinate, dec)?, dec)?;
    }
    let [a0, a1, a2] = a;
    let [n0, n1, n2] = n;
    let [t0, t1, t2] = t;
    let error = ErrorPolynomials {
        weight: w.bernstein(dec)?,
        delta: [a0.bernstein(dec)?, a1.bernstein(dec)?, a2.bernstein(dec)?],
        normal: [n0.bernstein(dec)?, n1.bernstein(dec)?, n2.bernstein(dec)?],
        transverse: [t0.bernstein(dec)?, t1.bernstein(dec)?, t2.bernstein(dec)?],
        residual: residual.bernstein(dec)?,
    };
    Ok(match error.prove(distance, tolerance, 0, dec)? {
        Span::Within(bound) => {
            Span::Within(Rational::from_f64_exact(bound).expect("finite nonnegative bound"))
        }
        Span::Outside => Span::Outside,
        Span::Unresolved => Span::Unresolved,
    })
}
