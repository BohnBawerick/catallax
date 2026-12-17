//! Derivative bounds of one knot span with algebraic coefficients, in balls.
//!
//! The interval jet of a rational surface encloses `(W dX - X dW) / W^2`
//! term by term, so where the two products cancel it still keeps the size of
//! each. On a loft whose homogeneous height is `z(v) W(u)`, that turns an
//! exactly horizontal u derivative into a vertical enclosure as large as the
//! part. [`super::PolynomialBounds`] cancels these numerators exactly, but
//! only for rational coefficients. A span whose coefficients are algebraic,
//! such as a loft from a rounded rectangle to a circle split at an
//! irrational point, encloses its Bernstein controls once and forms the
//! numerators from those balls: a coefficient that cancels exactly becomes a
//! ball of the working width about zero. Each cell restricts the numerator
//! nets by de Casteljau and bounds each by the hull of its coefficients.

use super::Domain;
use crate::BSplineSurface;
use catallax_numbers::{Ball, Decider, Rational, Refusal};

/// A tensor Bernstein net of balls on the unit square, axis 1 fastest.
#[derive(Clone, Debug)]
struct Net {
    degree: [usize; 2],
    values: Vec<Ball>,
}

fn exact(value: &Rational, bits: u32) -> Ball {
    Ball::from_rational(value, bits)
}

fn binomial(n: usize, k: usize) -> Rational {
    (0..k).fold(Rational::one(), |value, i| {
        &value * &Rational::from_ratio((n - i) as i64, (i + 1) as i64).expect("positive index")
    })
}

impl Net {
    fn index(&self, i: usize, j: usize) -> usize {
        i * (self.degree[1] + 1) + j
    }

    /// The unit-parameter derivative along `axis`: degree `n - 1`, with
    /// coefficients `n (c[k + 1] - c[k])`.
    fn derivative(&self, axis: usize, bits: u32) -> Self {
        let mut degree = self.degree;
        let n = degree[axis];
        if n == 0 {
            let zero = exact(&Rational::zero(), bits);
            return Self {
                degree,
                values: vec![zero; self.values.len()],
            };
        }
        degree[axis] = n - 1;
        let scale = exact(&Rational::from_i64(n as i64), bits);
        let mut values = Vec::with_capacity((degree[0] + 1) * (degree[1] + 1));
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                let (a, b) = if axis == 0 {
                    (self.index(i + 1, j), self.index(i, j))
                } else {
                    (self.index(i, j + 1), self.index(i, j))
                };
                values.push(&(&self.values[a] - &self.values[b]) * &scale);
            }
        }
        Self { degree, values }
    }

    /// The Bernstein product: degree `m + n` on each axis, with coefficient
    /// `sum C(m,i1) C(n,i2) / C(m+n,i) * C(m',j1) C(n',j2) / C(m'+n',j) a b`.
    fn product(&self, other: &Self, bits: u32) -> Self {
        let degree = [
            self.degree[0] + other.degree[0],
            self.degree[1] + other.degree[1],
        ];
        let factors: [Vec<Vec<Ball>>; 2] = std::array::from_fn(|axis| {
            let (m, n) = (self.degree[axis], other.degree[axis]);
            (0..=m)
                .map(|a| {
                    (0..=n)
                        .map(|b| {
                            exact(
                                &(&(binomial(m, a) * binomial(n, b)) / &binomial(m + n, a + b)),
                                bits,
                            )
                        })
                        .collect()
                })
                .collect()
        });
        let zero = exact(&Rational::zero(), bits);
        let mut values = vec![zero; (degree[0] + 1) * (degree[1] + 1)];
        for i1 in 0..=self.degree[0] {
            for j1 in 0..=self.degree[1] {
                let a = &self.values[self.index(i1, j1)];
                for i2 in 0..=other.degree[0] {
                    for j2 in 0..=other.degree[1] {
                        let b = &other.values[other.index(i2, j2)];
                        let factor = &factors[0][i1][i2] * &factors[1][j1][j2];
                        let k = (i1 + i2) * (degree[1] + 1) + j1 + j2;
                        values[k] = &values[k] + &(&factor * &(a * b));
                    }
                }
            }
        }
        Self { degree, values }
    }

    fn difference(&self, other: &Self) -> Self {
        debug_assert_eq!(self.degree, other.degree);
        Self {
            degree: self.degree,
            values: self
                .values
                .iter()
                .zip(&other.values)
                .map(|(a, b)| a - b)
                .collect(),
        }
    }

    /// The part of the net on `[0, t]` (`keep_low`) or `[t, 1]` along `axis`.
    fn split(&self, axis: usize, t: &Rational, keep_low: bool, bits: u32) -> Self {
        let n = self.degree[axis];
        let at = exact(t, bits);
        let rest = exact(&(&Rational::one() - t), bits);
        let mut values = self.values.clone();
        let lines = self.degree[1 - axis] + 1;
        for line in 0..lines {
            let index = |k: usize| {
                if axis == 0 {
                    self.index(k, line)
                } else {
                    self.index(line, k)
                }
            };
            let mut work: Vec<Ball> = (0..=n).map(|k| self.values[index(k)].clone()).collect();
            if keep_low {
                values[index(0)] = work[0].clone();
            } else {
                values[index(n)] = work[n].clone();
            }
            for round in 1..=n {
                for k in 0..=n - round {
                    work[k] = &(&work[k] * &rest) + &(&work[k + 1] * &at);
                }
                if keep_low {
                    values[index(round)] = work[0].clone();
                } else {
                    values[index(n - round)] = work[n - round].clone();
                }
            }
        }
        Self {
            degree: self.degree,
            values,
        }
    }

    /// The net restricted to the unit-parameter rectangle `cuts`.
    fn restricted(&self, cuts: &[[Rational; 2]; 2], bits: u32) -> Self {
        let mut net = std::borrow::Cow::Borrowed(self);
        for (axis, [low, high]) in cuts.iter().enumerate() {
            if self.degree[axis] == 0 {
                continue;
            }
            if *high != Rational::one() {
                net = std::borrow::Cow::Owned(net.split(axis, high, true, bits));
            }
            if !low.is_zero() {
                net = std::borrow::Cow::Owned(net.split(axis, &(low / high), false, bits));
            }
        }
        net.into_owned()
    }

    /// The value at the unit-parameter point `(s, t)`, by de Casteljau.
    fn value(&self, at: &[Rational; 2], bits: u32) -> Ball {
        let rows: Vec<Ball> = (0..=self.degree[0])
            .map(|i| {
                line_value(
                    (0..=self.degree[1]).map(|j| self.values[self.index(i, j)].clone()),
                    &at[1],
                    bits,
                )
            })
            .collect();
        line_value(rows.into_iter(), &at[0], bits)
    }

    /// The row of the net at the `end` of `axis` (`false` for 0, `true` for
    /// 1), as a net along the other axis.
    fn boundary(&self, axis: usize, end: bool) -> Vec<Ball> {
        let k = if end { self.degree[axis] } else { 0 };
        (0..=self.degree[1 - axis])
            .map(|other| {
                if axis == 0 {
                    self.values[self.index(k, other)].clone()
                } else {
                    self.values[self.index(other, k)].clone()
                }
            })
            .collect()
    }

    /// The hull of the coefficients, which encloses the polynomial.
    fn range(&self) -> Ball {
        let lo = self
            .values
            .iter()
            .map(Ball::lo)
            .min()
            .expect("nonempty net");
        let hi = self
            .values
            .iter()
            .map(Ball::hi)
            .max()
            .expect("nonempty net");
        let bits = self.values[0].precision();
        exact(&lo, bits).hull(&exact(&hi, bits))
    }
}

/// The value of a one-variable Bernstein net at `t`, by de Casteljau.
fn line_value(values: impl Iterator<Item = Ball>, t: &Rational, bits: u32) -> Ball {
    let mut work: Vec<Ball> = values.collect();
    let at = exact(t, bits);
    let rest = exact(&(&Rational::one() - t), bits);
    for round in 1..work.len() {
        for k in 0..work.len() - round {
            work[k] = &(&work[k] * &rest) + &(&work[k + 1] * &at);
        }
    }
    work.swap_remove(0)
}

/// The Bernstein product of two one-variable nets.
fn line_product(a: &[Ball], b: &[Ball], bits: u32) -> Vec<Ball> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    let zero = exact(&Rational::zero(), bits);
    let mut values = vec![zero; m + n + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let factor = exact(
                &(&(binomial(m, i) * binomial(n, j)) / &binomial(m + n, i + j)),
                bits,
            );
            values[i + j] = &values[i + j] + &(&factor * &(x * y));
        }
    }
    values
}

/// The weight and the tangent numerators of one knot span, as Bernstein
/// nets of balls in the span's unit parameters.
#[derive(Debug)]
pub(crate) struct BallBounds {
    domain: Domain,
    widths: [Rational; 2],
    bits: u32,
    weight: Net,
    tangents: [[Net; 3]; 2],
}

fn weights_unproven() -> Refusal {
    Refusal::new(
        "shapes.rational-atlas-polynomial-weights",
        "the span weight has no strictly positive Bernstein hull",
    )
}

impl BallBounds {
    /// Encloses the span's homogeneous Bernstein controls once and forms its
    /// tangent numerators from them.
    pub(crate) fn from_span(
        source: &BSplineSurface,
        span: [usize; 2],
        bits: u32,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let degree = source.degrees();
        let knots = source.knots();
        let domain: Domain = std::array::from_fn(|axis| {
            [
                knots[axis][span[axis]].clone(),
                knots[axis][span[axis] + 1].clone(),
            ]
        });
        let controls = source.span_bezier_controls(span, dec)?;
        let mut coordinates: [Vec<Ball>; 4] =
            std::array::from_fn(|_| Vec::with_capacity(controls.len()));
        for control in &controls {
            for (axis, value) in control.iter().enumerate() {
                coordinates[axis].push(dec.enclose_budgeted_at(value, bits)?);
            }
        }
        let [x, y, z, w] = coordinates.map(|values| Net { degree, values });
        let weight = w;
        if weight
            .values
            .iter()
            .any(|value| value.lo() <= Rational::zero())
        {
            return Err(weights_unproven());
        }
        let tangents = dec.charge_counted(|_| {
            std::array::from_fn(|axis| {
                let dw = weight.derivative(axis, bits);
                [&x, &y, &z].map(|coordinate| {
                    weight
                        .product(&coordinate.derivative(axis, bits), bits)
                        .difference(&coordinate.product(&dw, bits))
                })
            })
        })?;
        let widths = domain.each_ref().map(|[lo, hi]| hi - lo);
        Ok(Self {
            domain,
            widths,
            bits,
            weight,
            tangents,
        })
    }

    /// Both first derivatives at a point of the span, in the surface's own
    /// parameters, rounded to rationals. A cell needs only some fixed
    /// projection whose margin it proves, so its centre tangents need not be
    /// the exact algebraic ones.
    pub(crate) fn rounded_tangents(
        &self,
        at: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<[[Rational; 3]; 2], Refusal> {
        let unit: [Rational; 2] =
            std::array::from_fn(|axis| &(&at[axis] - &self.domain[axis][0]) / &self.widths[axis]);
        let bits = self.bits;
        let (weight, tangents) = dec.charge_counted(|_| {
            (
                self.weight.value(&unit, bits),
                self.tangents
                    .each_ref()
                    .map(|axis| axis.each_ref().map(|net| net.value(&unit, bits))),
            )
        })?;
        if weight.lo() <= Rational::zero() {
            return Err(weights_unproven());
        }
        let squared = weight.square();
        let mut result: [[Rational; 3]; 2] =
            std::array::from_fn(|_| std::array::from_fn(|_| Rational::zero()));
        for axis in 0..2 {
            let denominator = &squared * &exact(&self.widths[axis], bits);
            for (coordinate, value) in tangents[axis].iter().enumerate() {
                result[axis][coordinate] = value
                    .checked_div(&denominator)
                    .ok_or_else(weights_unproven)?
                    .mid();
            }
        }
        Ok(result)
    }

    /// Whether the normals of this span and of `next`, which follows it
    /// along `axis`, are proved not parallel somewhere on their shared knot
    /// line. The normal numerator `T_u x T_v` of each span is taken on the
    /// line, and a Bernstein coefficient of the cross product of the two
    /// that excludes zero shows that product is not identically zero. Only
    /// a crease is proved; `false` leaves the join undecided.
    pub(crate) fn proves_crease(
        &self,
        next: &Self,
        axis: usize,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let bits = self.bits.min(next.bits);
        dec.charge_counted(|_| {
            let row = |bounds: &Self, end: bool| -> [Vec<Ball>; 3] {
                let [u, v] = &bounds.tangents;
                let component = |i: usize, j: usize| {
                    u[i].product(&v[j], bits)
                        .difference(&u[j].product(&v[i], bits))
                        .boundary(axis, end)
                };
                [component(1, 2), component(2, 0), component(0, 1)]
            };
            let left = row(self, true);
            let right = row(next, false);
            [(1, 2), (2, 0), (0, 1)].into_iter().any(|(i, j)| {
                let first = line_product(&left[i], &right[j], bits);
                let second = line_product(&left[j], &right[i], bits);
                first
                    .iter()
                    .zip(&second)
                    .any(|(a, b)| !(a - b).contains_zero())
            })
        })
    }

    /// Encloses both first derivatives on a cell of the span, in the
    /// surface's own parameters.
    pub(crate) fn derivatives(
        &self,
        cell: &Domain,
        bits: u32,
        dec: &mut Decider,
    ) -> Result<[[Ball; 3]; 2], Refusal> {
        for (axis, [lo, hi]) in cell.iter().enumerate() {
            if lo < &self.domain[axis][0] || hi > &self.domain[axis][1] || lo >= hi {
                return Err(Refusal::new(
                    "shapes.rational-atlas-polynomial-domain",
                    "a derivative cell must be a nonempty restriction of its source span",
                ));
            }
        }
        let cuts: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
            cell[axis]
                .each_ref()
                .map(|end| &(end - &self.domain[axis][0]) / &self.widths[axis])
        });
        let precision = self.bits.min(bits);
        let (weight, tangents) = dec.charge_counted(|_| {
            let weight = self.weight.restricted(&cuts, precision).range();
            let tangents = self.tangents.each_ref().map(|axis| {
                axis.each_ref()
                    .map(|net| net.restricted(&cuts, precision).range())
            });
            (weight, tangents)
        })?;
        if weight.lo() <= Rational::zero() {
            return Err(weights_unproven());
        }
        let squared = weight.square();
        let quotient = |axis: usize, value: &Ball| {
            value
                .checked_div(&(&squared * &exact(&self.widths[axis], precision)))
                .ok_or_else(|| {
                    Refusal::new(
                        "shapes.rational-atlas-polynomial-weights",
                        "the derivative denominator has no strictly positive enclosure",
                    )
                })
        };
        let [du, dv] = &tangents;
        Ok([
            [
                quotient(0, &du[0])?,
                quotient(0, &du[1])?,
                quotient(0, &du[2])?,
            ],
            [
                quotient(1, &dv[0])?,
                quotient(1, &dv[1])?,
                quotient(1, &dv[2])?,
            ],
        ])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Point3;
    use catallax_numbers::Real;

    fn q(n: i64, d: i64) -> Rational {
        Rational::from_ratio(n, d).unwrap()
    }

    #[test]
    fn cancelled_numerators_stay_narrow_where_interval_jets_do_not() {
        // A quarter cylinder of radius 2 between z = 0 and z = 3, with an
        // irrational middle weight: X and Y vary with u, the height is
        // z(v) W(u), so dZ/du is exactly zero.
        let mut dec = Decider::default();
        let half = Real::from_rational(q(1, 2)).sqrt();
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for (i, (x, y)) in [(2, 0), (2, 2), (0, 2)].into_iter().enumerate() {
            let weight = if i == 1 { half.clone() } else { Real::one() };
            for z in [0, 3] {
                controls.push(Point3::new(
                    Real::from_i64(x),
                    Real::from_i64(y),
                    Real::from_i64(z),
                ));
                weights.push(weight.clone());
            }
        }
        let source = BSplineSurface::new(
            [2, 1],
            [
                [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
            ],
            [3, 2],
            controls,
            weights,
            &mut dec,
        )
        .unwrap();
        let bounds = BallBounds::from_span(&source, [2, 1], 128, &mut dec).unwrap();
        let whole = [[q(0, 1), q(1, 1)], [q(0, 1), q(1, 1)]];
        let [du, dv] = bounds.derivatives(&whole, 128, &mut dec).unwrap();
        assert!(du[2].lo() > q(-1, 1_000_000_000) && du[2].hi() < q(1, 1_000_000_000));
        assert!(dv[2].contains(&q(3, 1)) && dv[0].contains(&q(0, 1)));
        // The ends of the quarter circle move at 2 sqrt(2) along -x and +y.
        assert!(du[0].lo() <= q(-282, 100) && du[1].hi() >= q(282, 100));
        // A cell encloses the derivative at its own points only.
        let cell = [[q(1, 4), q(1, 2)], [q(0, 1), q(1, 2)]];
        let [cu, _] = bounds.derivatives(&cell, 128, &mut dec).unwrap();
        assert!(cu[0].hi() - cu[0].lo() < du[0].hi() - du[0].lo());
    }
}
