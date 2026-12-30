//! The area form of a span whose weight separates, as a sum of products.
//!
//! An area's form is `sqrt(Q) / (a b)^3`, with `Q` the squared normal's
//! numerator. A sweep's `Q` is close to one product `q1(u) q2(v)`, and what
//! is left of it is a few products more: `Q = q1 q2 + sum_l f_l g_l + E`.
//! The factors are read off `Q` along lines of constant `u` and `v`, rounded,
//! and `E` is what their exact product misses. Then
//!
//! `sqrt(Q) = sqrt(q1 q2) sqrt(1 + s + d)`, `s = sum_l (f_l / q1)(g_l / q2)`,
//! `d = E / (q1 q2)`,
//!
//! and the binomial series in `s`, cut where its rest is below the request's
//! share, is a sum of products `c(u) h(v)` like any other form's. The rest,
//! the products left out and `d` are bounded over the whole span and added to
//! every panel's error.

use super::{Entry, Factor, PARTS, integral_coefficients, shifted, univariate};
use crate::integrate::section;
use crate::integrate::{Builder, Checked, Expr, Work};
use catallax_numbers::{Ball, Rational, Real, RealPoly, Sign};

/// How many products beside the first may make up `Q`.
const FACTORS: usize = 4;
/// The highest power of the binomial series.
const POWERS: u32 = 12;
/// How many products the form may come to. Past it, panels across the reach
/// cost less.
const PRODUCTS: usize = 24;
/// How many times a square may be quartered while its least modulus is
/// sought.
const COVERS: u32 = 5;

/// A polynomial in one parameter with exact coefficients, by power.
type Poly = Vec<Rational>;

/// One product of the form: `constant (prod f_l^i_l q1^(1/2 - k) / a^3)(u)`
/// times `(prod g_l^i_l q2^(1/2 - k) / b^3)(v)`, `k` the sum of the `i_l`.
struct Product {
    powers: Vec<u32>,
    constant: Rational,
}

/// The products of one span's area form, good to `2^-bits` of the form's
/// largest value.
pub(super) struct Split {
    precision: u32,
    bits: u32,
    leading: [Poly; 2],
    factors: Vec<[Poly; 2]>,
    products: Vec<Product>,
    /// A bound of the form less its products, anywhere on the span.
    pub(super) error: Rational,
}

/// The exact coefficients of `p(middle + x)`.
fn moved(poly: &[Rational], middle: &Rational) -> Poly {
    let mut out = poly.to_vec();
    for start in 0..out.len() {
        for index in (start..out.len() - 1).rev() {
            out[index] = &out[index] + &(&out[index + 1] * middle);
        }
    }
    out
}

/// `sum_k |c_k| r^k` for `k` from `from` up.
fn reach(poly: &[Rational], from: usize, r: &Rational) -> Rational {
    let mut sum = Rational::zero();
    for (index, c) in poly.iter().enumerate().rev() {
        sum = &sum * r;
        if index >= from {
            sum = &sum + &c.abs();
        }
    }
    sum
}

fn part_middle(base: &Rational, part: i64) -> Rational {
    base + &Rational::from_ratio(2 * part + 1, 2 * PARTS).expect("parts")
}

/// The least and most of a polynomial over the span `[base, base + 1]`, from
/// its expansion about each part's middle.
fn range(poly: &[Rational], base: &Rational) -> [Rational; 2] {
    let half = Rational::from_ratio(1, 2 * PARTS).expect("parts");
    let mut found: Option<[Rational; 2]> = None;
    for part in 0..PARTS {
        let local = moved(poly, &part_middle(base, part));
        let rest = reach(&local, 1, &half);
        let (lo, hi) = (&local[0] - &rest, &local[0] + &rest);
        found = Some(match found {
            None => [lo, hi],
            Some([least, most]) => [least.min(lo), most.max(hi)],
        });
    }
    found.expect("parts")
}

/// A lower bound of `|p(z)|` over the disk `|z| <= radius`, or `None` where
/// none above zero is found. The disk is covered by squares, each read by
/// the expansion about its own centre; the lower half mirrors the upper.
fn least_modulus(poly: &[Rational], radius: &Rational, work: &Work) -> Checked<Option<Rational>> {
    // Below sqrt(1/2) and above sqrt(2).
    let low = Rational::from_ratio(7, 10).expect("ratio");
    let corner = Rational::from_ratio(99, 70).expect("ratio");
    let half = radius.mul_pow2(-1);
    let mut pending = vec![
        (-half.clone(), half.clone(), half.clone(), 0),
        (half.clone(), half.clone(), half, 0),
    ];
    let square = radius * radius;
    let mut least: Option<Rational> = None;
    while let Some((x, y, half, depth)) = pending.pop() {
        let near = |c: &Rational| (&c.abs() - &half).max(Rational::zero());
        let (dx, dy) = (near(&x), near(&y));
        if &(&dx * &dx) + &(&dy * &dy) > square {
            continue;
        }
        // The expansion about x + iy, by synthetic division.
        let mut re = poly.to_vec();
        let mut im = vec![Rational::zero(); poly.len()];
        for start in 0..poly.len() {
            for index in (start..poly.len() - 1).rev() {
                work.dec.check_deadline()?;
                let next = &(&re[index + 1] * &x) - &(&im[index + 1] * &y);
                let turned = &(&re[index + 1] * &y) + &(&im[index + 1] * &x);
                re[index] = &re[index] + &next;
                im[index] = &im[index] + &turned;
            }
        }
        let moduli: Poly = re
            .iter()
            .zip(&im)
            .map(|(a, b)| &a.abs() + &b.abs())
            .collect();
        let lead = &moduli[0] * &low;
        let found = &lead - &reach(&moduli, 1, &(&half * &corner));
        if found.mul_pow2(2) >= lead && found.sign() == Sign::Positive {
            least = Some(least.map_or(found.clone(), |least| least.min(found)));
        } else if depth < COVERS {
            let half = half.mul_pow2(-1);
            for (sx, sy) in [(-1, -1), (-1, 1), (1, -1), (1, 1)] {
                pending.push((
                    &x + &(&half * &Rational::from_i64(sx)),
                    &y + &(&half * &Rational::from_i64(sy)),
                    half.clone(),
                    depth + 1,
                ));
            }
        } else {
            return Ok(None);
        }
    }
    Ok(least)
}

fn product(a: &[Ball], b: &[Ball], work: &mut Work) -> Checked<Vec<Ball>> {
    let zero = work.rational(&Rational::zero())?;
    let mut out = vec![zero; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let term = work.mul(x, y)?;
            out[i + j] = work.add(&out[i + j], &term)?;
        }
    }
    Ok(out)
}

/// The series of `sqrt(p)` through `order`, from
/// `2 n p_0 c_n = sum_k (3 k - 2 n) p_k c_(n - k)`.
fn root_series(poly: &[Ball], order: usize, work: &mut Work) -> Checked<Vec<Ball>> {
    let zero = work.rational(&Rational::zero())?;
    let mut series = Vec::with_capacity(order + 1);
    series.push(work.sqrt(&poly[0])?);
    for n in 1..=order {
        let mut sum = zero.clone();
        for (k, coefficient) in poly.iter().enumerate().take(n + 1).skip(1) {
            let scale = work.rational(&Rational::from_i64(3 * k as i64 - 2 * n as i64))?;
            let term = work.mul(coefficient, &series[n - k])?;
            let term = work.mul(&scale, &term)?;
            sum = work.add(&sum, &term)?;
        }
        let scale = work.rational(&Rational::from_i64(2 * n as i64))?;
        let divisor = work.mul(&scale, &poly[0])?;
        series.push(work.div(&sum, &divisor)?);
    }
    Ok(series)
}

/// The series of `s / p` through `s`'s order.
fn quotient(series: &[Ball], poly: &[Ball], work: &mut Work) -> Checked<Vec<Ball>> {
    let mut out: Vec<Ball> = Vec::with_capacity(series.len());
    for (n, value) in series.iter().enumerate() {
        let mut sum = value.clone();
        for (k, coefficient) in poly.iter().enumerate().take(n + 1).skip(1) {
            let term = work.mul(coefficient, &out[n - k])?;
            sum = work.sub(&sum, &term)?;
        }
        out.push(work.div(&sum, &poly[0])?);
    }
    Ok(out)
}

fn balls(poly: &[Rational], work: &mut Work) -> Checked<Vec<Ball>> {
    poly.iter().map(|c| work.rational(c)).collect()
}

/// A weight's factor as a polynomial, by power.
fn dense(factor: &Factor) -> Poly {
    let degree = factor.iter().map(|(p, _)| *p).max().unwrap_or(0) as usize;
    let mut out = vec![Rational::zero(); degree + 1];
    for (p, value) in factor {
        out[*p as usize] = value.clone();
    }
    out
}

/// Every choice of `count` powers with sum `total`.
fn choices(count: usize, total: u32) -> Vec<Vec<u32>> {
    if count == 0 {
        return if total == 0 {
            vec![Vec::new()]
        } else {
            Vec::new()
        };
    }
    (0..=total)
        .flat_map(|last| {
            choices(count - 1, total - last)
                .into_iter()
                .map(move |mut powers| {
                    powers.push(last);
                    powers
                })
        })
        .collect()
}

/// The binomial coefficient of `x^k` in `sqrt(1 + x)`.
fn binomial(k: u32) -> Rational {
    (0..i64::from(k)).fold(Rational::one(), |value, i| {
        &value * &Rational::from_ratio(1 - 2 * i, 2 * (i + 1)).expect("ratio")
    })
}

fn multinomial(powers: &[u32]) -> Rational {
    let mut value = Rational::one();
    let mut total = 0;
    for &power in powers {
        for i in 1..=i64::from(power) {
            total += 1;
            value = &value * &Rational::from_ratio(total, i).expect("ratio");
        }
    }
    value
}

fn power(value: &Rational, exponent: u32) -> Rational {
    (0..exponent).fold(Rational::one(), |product, _| &product * value)
}

/// What `Q` misses of the products taken from it, by the powers of `u` and
/// then of `v`.
struct Rest(Vec<Vec<Ball>>);

impl Rest {
    fn new(square: &RealPoly, work: &mut Work) -> Checked<Self> {
        let terms = square.terms();
        let degree = |axis: usize| {
            terms
                .iter()
                .map(|(power, _)| power.exponents()[axis])
                .max()
                .unwrap_or(0) as usize
        };
        let zero = work.rational(&Rational::zero())?;
        let mut rows = vec![vec![zero; degree(1) + 1]; degree(0) + 1];
        for (power, value) in &terms {
            let at = power.exponents();
            rows[at[0] as usize][at[1] as usize] = work.real(value)?;
        }
        Ok(Self(rows))
    }

    /// The products' factors through `(u, v)`: the rest along `v` constant,
    /// and along `u` constant over the rest there, both rounded. `None`
    /// where the rest there may be zero.
    fn factors(&self, [u, v]: [&Rational; 2], work: &mut Work) -> Checked<Option<[Poly; 2]>> {
        let (u, v) = (work.rational(u)?, work.rational(v)?);
        let mut line = |coefficients: &mut dyn DoubleEndedIterator<Item = &Ball>, x: &Ball| {
            let mut sum = work.rational(&Rational::zero())?;
            for c in coefficients.rev() {
                sum = work.mul(&sum, x)?;
                sum = work.add(&sum, c)?;
            }
            Checked::Ok(sum)
        };
        let mut along = Vec::with_capacity(self.0.len());
        for row in &self.0 {
            along.push(line(&mut row.iter(), &v)?);
        }
        let mut across = Vec::with_capacity(self.0[0].len());
        for column in 0..self.0[0].len() {
            across.push(line(&mut self.0.iter().map(|row| &row[column]), &u)?);
        }
        let pivot = line(&mut along.iter(), &u)?;
        if pivot.contains_zero() {
            return Ok(None);
        }
        let mut scaled = Vec::with_capacity(across.len());
        for value in &across {
            scaled.push(work.div(value, &pivot)?.mid());
        }
        Ok(Some([along.iter().map(Ball::mid).collect(), scaled]))
    }

    fn take(&mut self, [f, g]: &[Poly; 2], work: &mut Work) -> Checked<()> {
        let (f, g) = (balls(f, work)?, balls(g, work)?);
        for (row, f) in self.0.iter_mut().zip(&f) {
            for (value, g) in row.iter_mut().zip(&g) {
                let term = work.mul(f, g)?;
                *value = work.sub(value, &term)?;
            }
        }
        Ok(())
    }

    /// A bound over the span, from every coefficient.
    fn bound(&self, base: &Rational) -> Rational {
        let far = base.abs().max((base + &Rational::one()).abs());
        let rows: Poly = self
            .0
            .iter()
            .map(|row| {
                let sizes: Poly = row.iter().map(section::size).collect();
                reach(&sizes, 0, &far)
            })
            .collect();
        reach(&rows, 0, &far)
    }

    /// The point of a grid where the rest is largest.
    fn largest(&self, base: &Rational) -> [Rational; 2] {
        const GRID: i64 = 8;
        let points: Poly = (0..=GRID)
            .map(|i| base + &Rational::from_ratio(i, GRID).expect("grid"))
            .collect();
        let rows: Vec<Vec<f64>> = self
            .0
            .iter()
            .map(|row| row.iter().map(|c| c.mid().to_f64_nearest()).collect())
            .collect();
        let horner = |values: &mut dyn DoubleEndedIterator<Item = f64>, x: f64| {
            values.rev().fold(0., |sum, c| sum * x + c)
        };
        let mut best = (0., [0, 0]);
        for (i, u) in points.iter().enumerate() {
            for (j, v) in points.iter().enumerate() {
                let (u, v) = (u.to_f64_nearest(), v.to_f64_nearest());
                let value: f64 = horner(
                    &mut rows.iter().map(|row| horner(&mut row.iter().copied(), v)),
                    u,
                );
                if value.abs() > best.0 {
                    best = (value.abs(), [i, j]);
                }
            }
        }
        best.1.map(|i| points[i].clone())
    }
}

impl Split {
    /// Whether these products serve a request for `bits` at this precision.
    pub(super) fn serves(&self, bits: u32, work: &Work) -> bool {
        self.precision == work.precision && self.bits >= bits
    }

    pub(super) fn len(&self) -> usize {
        self.products.len()
    }

    /// The products of `sqrt(square) / (a b)^3` over the span, or `None`
    /// where they are too many or a factor may vanish.
    pub(super) fn new(
        square: &RealPoly,
        weights: [&Factor; 2],
        base: &Rational,
        bits: u32,
        work: &mut Work,
    ) -> Checked<Option<Self>> {
        let target = Rational::one().mul_pow2(-i64::from(bits) - 3);
        let mut rest = Rest::new(square, work)?;
        let middle = base + &Rational::one().mul_pow2(-1);
        let Some(leading) = rest.factors([&middle, &middle], work)? else {
            return Ok(None);
        };
        rest.take(&leading, work)?;
        let [first, second] = leading.each_ref().map(|poly| range(poly, base));
        let positive = |value: &Rational| value.sign() == Sign::Positive;
        if !positive(&first[0]) || !positive(&second[0]) {
            return Ok(None);
        }
        let least = &first[0] * &second[0];
        let mut factors: Vec<[Poly; 2]> = Vec::new();
        let mut shares: Vec<Rational> = Vec::new();
        let missed = loop {
            work.dec.check_deadline()?;
            let missed = &rest.bound(base) / &least;
            if missed <= target {
                break missed;
            }
            if factors.len() == FACTORS {
                return Ok(None);
            }
            let [u, v] = rest.largest(base);
            let Some(found) = rest.factors([&u, &v], work)? else {
                return Ok(None);
            };
            rest.take(&found, work)?;
            let [f, g] = found.each_ref().map(|poly| {
                let [lo, hi] = range(poly, base);
                lo.abs().max(hi.abs())
            });
            shares.push(&(&f * &g) / &least);
            factors.push(found);
        };
        // The series in s converges like its largest value's powers.
        let share = shares
            .iter()
            .fold(Rational::zero(), |sum, share| &sum + share);
        if share > Rational::one().mul_pow2(-2) {
            return Ok(None);
        }
        let past = |k: u32| {
            &(&binomial(k + 1).abs() * &power(&share, k + 1)) / &(&Rational::one() - &share)
        };
        let Some(highest) = (0..=POWERS).find(|k| past(*k) <= target) else {
            return Ok(None);
        };
        let all: Vec<Vec<u32>> = (0..=highest)
            .flat_map(|k| choices(factors.len(), k))
            .collect();
        let each = &target / &Rational::from_i64(all.len() as i64);
        let mut error = &past(highest) + &missed;
        let mut products = Vec::new();
        for powers in all {
            let constant = &binomial(powers.iter().sum()) * &multinomial(&powers);
            let size = powers
                .iter()
                .zip(&shares)
                .fold(constant.abs(), |size, (exponent, share)| {
                    &size * &power(share, *exponent)
                });
            if size <= each {
                error = &error + &size;
            } else {
                products.push(Product { powers, constant });
            }
        }
        if products.len() > PRODUCTS {
            return Ok(None);
        }
        // The form's largest value: sqrt(q1 q2) over the least weight's cube.
        let mut weight = Rational::one();
        for factor in weights {
            let [lo, _] = range(&dense(factor), base);
            if !positive(&lo) {
                return Ok(None);
            }
            weight = &weight * &lo;
        }
        let largest = work.rational(&(&first[1] * &second[1]))?;
        let largest = work.sqrt(&largest)?.hi();
        let error = &(&error * &largest) / &power(&weight, 3);
        Ok(Some(Self {
            precision: work.precision,
            bits,
            leading,
            factors,
            products,
            error,
        }))
    }

    /// Each product's factor in `v`, times `rate`, over the weight's `b(v)`.
    pub(super) fn outer<'a>(
        &self,
        k: &'a Builder,
        v: Expr<'a>,
        weight: Expr<'a>,
        rate: Expr<'a>,
    ) -> Vec<Expr<'a>> {
        let read = |poly: &Poly| {
            let terms: Vec<(u32, Real)> = (0..)
                .zip(poly)
                .map(|(power, value)| (power, Real::from_rational(value.clone())))
                .collect();
            univariate(k, &terms, v)
        };
        let leading = read(&self.leading[1]);
        let scale = leading.sqrt() / (weight.square() * weight) * rate;
        let ratios: Vec<_> = self
            .factors
            .iter()
            .map(|[_, g]| read(g) / leading)
            .collect();
        self.products
            .iter()
            .map(|product| {
                product.powers.iter().zip(&ratios).fold(
                    k.r(product.constant.clone()) * scale,
                    |form, (power, ratio)| (0..*power).fold(form, |form, _| form * *ratio),
                )
            })
            .collect()
    }

    /// Each product's factor in `u` about one middle: its integral's
    /// expansion there and its bound on the disk. `None` where `q1` or `a`
    /// may vanish on the disk.
    pub(super) fn entries(
        &self,
        weight: &Factor,
        middle: &Rational,
        radius: &Rational,
        order: usize,
        work: &mut Work,
    ) -> Checked<Option<Vec<Entry>>> {
        let leading = moved(&self.leading[0], middle);
        let weight = moved(&dense(weight), middle);
        let (Some(least), Some(least_weight)) = (
            least_modulus(&leading, radius, work)?,
            least_modulus(&weight, radius, work)?,
        ) else {
            return Ok(None);
        };
        let most = work.rational(&reach(&leading, 0, radius))?;
        let most = &work.sqrt(&most)?.hi() / &power(&least_weight, 3);
        let leading = balls(&leading, work)?;
        let weight = balls(&weight, work)?;
        let zero = work.rational(&Rational::zero())?;
        let middle = work.rational(middle)?;
        let mut factors = Vec::with_capacity(self.factors.len());
        for [f, _] in &self.factors {
            let f = balls(f, work)?;
            factors.push(shifted(&f, &middle, work)?);
        }
        let mut series = root_series(&leading, order, work)?;
        for _ in 0..3 {
            series = quotient(&series, &weight, work)?;
        }
        // The series over each power of q1, as the products come to it.
        let mut over = vec![series];
        let one = work.rational(&Rational::one())?;
        let mut entries = Vec::with_capacity(self.products.len());
        for found in &self.products {
            let k = found.powers.iter().sum::<u32>();
            while over.len() <= k as usize {
                let next = quotient(over.last().expect("a series"), &leading, work)?;
                over.push(next);
            }
            let mut numerator = vec![one.clone()];
            for (exponent, factor) in found.powers.iter().zip(&factors) {
                for _ in 0..*exponent {
                    numerator = product(&numerator, factor, work)?;
                }
            }
            let sizes: Poly = numerator.iter().map(section::size).collect();
            let bound = &(&reach(&sizes, 0, radius) * &most) / &power(&least, k);
            let integral = integral_coefficients(&numerator, &over[k as usize], order, work)?;
            entries.push((zero.clone(), integral, bound));
        }
        Ok(Some(entries))
    }
}

/// The bits an area's products must hold to for panels at `level`, with six
/// to spare for a form that is not even over its span; no more than the
/// working precision's share of a panel.
pub(super) fn bits(level: u32, work: &Work) -> u32 {
    (section::tolerance_bits(level, work) + 6).min(work.precision.saturating_sub(24))
}

#[cfg(test)]
mod tests;
