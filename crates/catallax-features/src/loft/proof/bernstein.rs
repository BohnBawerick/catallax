//! Positivity of a polynomial on a box from its tensor Bernstein form.
//!
//! On a box, the Bernstein coefficients of a polynomial enclose its values,
//! and at the box corners they are its values. Halving a box by de Casteljau
//! keeps that enclosure and narrows it with the square of the box width, so a
//! polynomial whose minimum is small against its variation is proved on far
//! fewer cells than by evaluating its power form in balls.

use super::*;

const MAX_CELLS: usize = 16_384;
const MAX_DEPTH: usize = 48;

/// Tensor Bernstein coefficients of one polynomial on one box, last axis
/// fastest.
struct Net<const N: usize> {
    bounds: [[Rational; 2]; N],
    values: Vec<Ball>,
}

fn strides<const N: usize>(degree: &[usize; N]) -> [usize; N] {
    let mut strides = [1; N];
    for axis in (0..N.saturating_sub(1)).rev() {
        strides[axis] = strides[axis + 1] * (degree[axis + 1] + 1);
    }
    strides
}

/// The first flat index of every coefficient line along `axis`.
fn line_starts<const N: usize>(degree: &[usize; N], axis: usize) -> Vec<usize> {
    let stride = strides(degree)[axis];
    let total: usize = degree.iter().map(|d| d + 1).product();
    (0..total)
        .filter(|index| (index / stride) % (degree[axis] + 1) == 0)
        .collect()
}

fn exact(value: &Rational, bits: u32) -> Ball {
    Ball::from_rational(value, bits)
}

/// The power coefficients as balls, each coefficient enclosed once.
fn power<const N: usize>(
    poly: &RealPoly,
    bits: u32,
    dec: &mut Decider,
) -> Result<([usize; N], Vec<Ball>), Refusal> {
    let terms = poly.terms();
    let mut degree = [0; N];
    for (monomial, _) in &terms {
        for (axis, exponent) in monomial.exponents().iter().enumerate() {
            degree[axis] = degree[axis].max(*exponent as usize);
        }
    }
    let strides = strides(&degree);
    let total: usize = degree.iter().map(|d| d + 1).product();
    let mut values = vec![exact(&Rational::zero(), bits); total];
    for (monomial, coefficient) in &terms {
        let index: usize = monomial
            .exponents()
            .iter()
            .zip(strides)
            .map(|(exponent, stride)| *exponent as usize * stride)
            .sum();
        values[index] = dec.enclose_at(coefficient, bits)?;
    }
    Ok((degree, values))
}

/// `C(m, j) / C(n, j)` for `j <= m <= n`: the power-to-Bernstein factors.
fn factors(n: usize, bits: u32) -> Vec<Vec<Ball>> {
    (0..=n)
        .map(|m| {
            let mut ratio = Rational::one();
            let mut row = vec![exact(&ratio, bits)];
            for j in 1..=m {
                ratio = &ratio
                    * &Rational::from_ratio((m + 1 - j) as i64, (n + 1 - j) as i64)
                        .expect("positive degree");
                row.push(exact(&ratio, bits));
            }
            row
        })
        .collect()
}

impl<const N: usize> Net<N> {
    /// The Bernstein form on `bounds` of the polynomial with these power
    /// coefficients: per axis a Taylor shift to the low end, a scaling by the
    /// width, then the change of basis.
    fn on_box(degree: &[usize; N], power: &[Ball], bounds: [[Rational; 2]; N], bits: u32) -> Self {
        let strides = strides(degree);
        let mut values = power.to_vec();
        for (axis, [lo, hi]) in bounds.iter().enumerate() {
            let n = degree[axis];
            if n == 0 {
                continue;
            }
            let stride = strides[axis];
            let low = exact(lo, bits);
            let width = exact(&(hi - lo), bits);
            let factors = factors(n, bits);
            for start in line_starts(degree, axis) {
                let mut line: Vec<Ball> = (0..=n)
                    .map(|i| values[start + i * stride].clone())
                    .collect();
                for k in 0..n {
                    for i in (k..n).rev() {
                        catallax_numbers::tick();
                        line[i] = &line[i] + &(&line[i + 1] * &low);
                    }
                }
                let mut scale = exact(&Rational::one(), bits);
                for value in line.iter_mut().skip(1) {
                    catallax_numbers::tick();
                    scale = &scale * &width;
                    *value = &*value * &scale;
                }
                for m in 0..=n {
                    let mut sum = exact(&Rational::zero(), bits);
                    for (j, factor) in factors[m].iter().enumerate() {
                        catallax_numbers::tick();
                        sum = &sum + &(factor * &line[j]);
                    }
                    values[start + m * stride] = sum;
                }
            }
        }
        Self { bounds, values }
    }

    /// The two halves of the box along `axis`, by de Casteljau at one half.
    fn split(&self, degree: &[usize; N], axis: usize, bits: u32) -> [Self; 2] {
        let n = degree[axis];
        let stride = strides(degree)[axis];
        let half = exact(&Rational::from_ratio(1, 2).expect("nonzero"), bits);
        let mut low = self.values.clone();
        let mut high = self.values.clone();
        for start in line_starts(degree, axis) {
            let mut work: Vec<Ball> = (0..=n)
                .map(|i| self.values[start + i * stride].clone())
                .collect();
            low[start] = work[0].clone();
            high[start + n * stride] = work[n].clone();
            for round in 1..=n {
                for i in 0..=n - round {
                    catallax_numbers::tick();
                    work[i] = &(&work[i] + &work[i + 1]) * &half;
                }
                low[start + round * stride] = work[0].clone();
                high[start + (n - round) * stride] = work[n - round].clone();
            }
        }
        let middle = (&self.bounds[axis][0] + &self.bounds[axis][1]).mul_pow2(-1);
        let mut low_bounds = self.bounds.clone();
        let mut high_bounds = self.bounds.clone();
        low_bounds[axis][1] = middle.clone();
        high_bounds[axis][0] = middle;
        [
            Self {
                bounds: low_bounds,
                values: low,
            },
            Self {
                bounds: high_bounds,
                values: high,
            },
        ]
    }

    /// Whether some corner value is proved not positive.
    fn corner_fails(&self, degree: &[usize; N]) -> bool {
        let strides = strides(degree);
        (0..1usize << N).any(|corner| {
            let index: usize = (0..N)
                .filter(|axis| (corner >> axis) & 1 == 1)
                .map(|axis| degree[axis] * strides[axis])
                .sum();
            self.values[index].hi() <= Rational::zero()
        })
    }
}

/// Whether `poly` is proved positive on `domain`. `Ok(false)` means not
/// proved: a corner value is not positive, or the cover ran out of cells or
/// depth.
pub(super) fn positive<const N: usize>(
    poly: &RealPoly,
    domain: &[[Rational; 2]; N],
    bits: u32,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (degree, power) = power::<N>(poly, bits, dec)?;
    let widths = domain.each_ref().map(|[lo, hi]| hi - lo);
    let mut pending = vec![(Net::on_box(&degree, &power, domain.clone(), bits), 0)];
    let mut visited = 0;
    while let Some((net, depth)) = pending.pop() {
        dec.check_deadline()?;
        visited += 1;
        if visited > MAX_CELLS || depth > MAX_DEPTH {
            return Ok(false);
        }
        if net.values.iter().all(|value| value.lo() > Rational::zero()) {
            continue;
        }
        if net.corner_fails(&degree) {
            return Ok(false);
        }
        let axis = (0..N).filter(|axis| degree[*axis] != 0).max_by(|a, b| {
            let wa = &(&net.bounds[*a][1] - &net.bounds[*a][0]) * &widths[*b];
            let wb = &(&net.bounds[*b][1] - &net.bounds[*b][0]) * &widths[*a];
            wa.cmp(&wb).then(b.cmp(a))
        });
        let Some(axis) = axis else {
            return Ok(false);
        };
        let [low, high] = net.split(&degree, axis, bits);
        pending.push((high, depth + 1));
        pending.push((low, depth + 1));
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn poly(terms: &[(&[u32], i64)], nvars: usize) -> RealPoly {
        RealPoly::from_terms(
            nvars,
            terms
                .iter()
                .map(|(e, c)| (e.to_vec(), Real::from_i64(*c)))
                .collect(),
        )
    }

    fn unit<const N: usize>() -> [[Rational; 2]; N] {
        std::array::from_fn(|_| [Rational::zero(), Rational::one()])
    }

    #[test]
    fn the_bernstein_form_on_a_box_matches_the_power_form() {
        // p(u, v) = 3 - 2u + u^2 v on [1/2, 2] x [-1, 3].
        let p = poly(&[(&[0, 0], 3), (&[1, 0], -2), (&[2, 1], 1)], 2);
        let mut dec = Decider::default();
        let (degree, power) = power::<2>(&p, 128, &mut dec).unwrap();
        assert_eq!(degree, [2, 1]);
        let bounds = [
            [Rational::from_ratio(1, 2).unwrap(), Rational::from_i64(2)],
            [Rational::from_i64(-1), Rational::from_i64(3)],
        ];
        let net = Net::on_box(&degree, &power, bounds.clone(), 128);
        // Corner values are the polynomial's values at the corners.
        let value = |u: &Rational, v: &Rational| {
            &(&Rational::from_i64(3) - &(u * &Rational::from_i64(2))) + &(&(u * u) * v)
        };
        let strides = strides(&degree);
        for (iu, u) in [(0, &bounds[0][0]), (2, &bounds[0][1])] {
            for (iv, v) in [(0, &bounds[1][0]), (1, &bounds[1][1])] {
                assert!(net.values[iu * strides[0] + iv * strides[1]].contains(&value(u, v)));
            }
        }
        // Halving keeps the corners of each half.
        let [low, high] = net.split(&degree, 0, 128);
        let middle = Rational::from_ratio(5, 4).unwrap();
        assert!(low.values[2 * strides[0]].contains(&value(&middle, &bounds[1][0])));
        assert!(high.values[0].contains(&value(&middle, &bounds[1][0])));
    }

    #[test]
    fn a_positive_polynomial_with_a_small_minimum_is_proved() {
        // (u - 1/2)^2 + 1/1000 on [0, 1], times 1000 to keep integers:
        // 1000 u^2 - 1000 u + 251.
        let p = poly(&[(&[0], 251), (&[1], -1000), (&[2], 1000)], 1);
        let mut dec = Decider::default();
        assert!(positive(&p, &unit::<1>(), 128, &mut dec).unwrap());
    }

    #[test]
    fn a_polynomial_with_a_root_inside_is_not_proved() {
        // (u - 1/2)(v - 1/3) changes sign inside the unit square.
        let p = poly(
            &[(&[1, 1], 6), (&[1, 0], -2), (&[0, 1], -3), (&[0, 0], 1)],
            2,
        );
        let mut dec = Decider::default();
        assert!(!positive(&p, &unit::<2>(), 128, &mut dec).unwrap());
        // A double root is never proved positive either.
        let q = poly(&[(&[0], 1), (&[1], -4), (&[2], 4)], 1);
        assert!(!positive(&q, &unit::<1>(), 128, &mut dec).unwrap());
    }
}
