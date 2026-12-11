//! Evaluate one homogeneous cubic row once for every section and native rail.

use super::bad;
use catallax_numbers::{Ball, Rational, Refusal};

const BITS: u32 = 128;

pub(super) fn binomial(n: usize, k: usize) -> i64 {
    (0..k).fold(1i64, |value, i| value * (n - i) as i64 / (i as i64 + 1))
}

pub(super) struct Basis {
    pub shares: [Rational; 3],
    pub section_shares: [Rational; 5],
    longitudinal: [[Ball; 4]; 3],
    /// Bernstein weights of the section's rows at its three interior shares.
    transverse: [Vec<Ball>; 3],
}

impl Basis {
    /// The bases for sections of `degree` across the strip.
    pub fn new(degree: usize) -> Self {
        Self {
            shares: std::array::from_fn(|i| Rational::from_ratio(i as i64 + 1, 4).unwrap()),
            section_shares: std::array::from_fn(|i| Rational::from_ratio(i as i64, 4).unwrap()),
            longitudinal: [[27, 27, 9, 1], [8, 24, 24, 8], [1, 9, 27, 27]].map(|row| {
                row.map(|value| {
                    Ball::from_rational(&Rational::from_ratio(value, 64).unwrap(), BITS)
                })
            }),
            transverse: std::array::from_fn(|i| {
                let quarter = i as i64 + 1;
                let whole = 4i64.pow(degree as u32);
                (0..=degree)
                    .map(|j| {
                        let value = binomial(degree, j)
                            * quarter.pow(j as u32)
                            * (4 - quarter).pow((degree - j) as u32);
                        Ball::from_rational(&Rational::from_ratio(value, whole).unwrap(), BITS)
                    })
                    .collect()
            }),
        }
    }
}

pub(super) struct Span<const N: usize> {
    controls: [[Ball; N]; 4],
}

pub(super) struct Sample {
    pub points: [[Ball; 3]; 5],
    pub parameters: [[Rational; 2]; 2],
}

fn cartesian(row: &[Ball; 4]) -> Result<[Ball; 3], Refusal> {
    let coordinate = |i: usize| {
        row[i]
            .checked_div(&row[3])
            .ok_or_else(|| bad("fitted section homogeneous denominator cannot be enclosed"))
    };
    Ok([coordinate(0)?, coordinate(1)?, coordinate(2)?])
}

impl<const N: usize> Span<N> {
    pub fn new(controls: &[[Rational; N]; 4]) -> Self {
        Self {
            controls: controls
                .each_ref()
                .map(|row| row.each_ref().map(|value| Ball::from_rational(value, BITS))),
        }
    }

    pub fn at(&self, quarter: usize, basis: &Basis) -> Result<Sample, Refusal> {
        let weights = &basis.longitudinal[quarter];
        let packed: [Ball; N] = std::array::from_fn(|axis| {
            (1..4).fold(&self.controls[0][axis] * &weights[0], |sum, i| {
                sum + &self.controls[i][axis] * &weights[i]
            })
        });
        let count = (N - 4) / 4;
        let rows: Vec<[Ball; 4]> = (0..count)
            .map(|row| std::array::from_fn(|axis| packed[4 * row + axis].clone()))
            .collect();
        let mut points: [Option<[Ball; 3]>; 5] = [const { None }; 5];
        points[0] = Some(cartesian(&rows[0])?);
        points[4] = Some(cartesian(&rows[count - 1])?);
        for (i, weights) in basis.transverse.iter().enumerate() {
            let row = std::array::from_fn(|axis| {
                (1..count).fold(&rows[0][axis] * &weights[0], |sum, j| {
                    sum + &rows[j][axis] * &weights[j]
                })
            });
            points[i + 1] = Some(cartesian(&row)?);
        }
        let parameter = |k: usize| packed[4 * count + k].mid();
        Ok(Sample {
            points: points.map(|point| point.expect("every section sample was assigned")),
            parameters: [[parameter(0), parameter(1)], [parameter(2), parameter(3)]],
        })
    }
}
