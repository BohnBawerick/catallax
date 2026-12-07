// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-License-Identifier: Apache-2.0
// Basis evaluation from Catallax's SMLib NL_SrfFit.cpp adaptation at
// c9c5979f04cea8c38213004d4f04df0dcfb40d05. This path uses charged rational
// arithmetic and factors the collocation bands before receiving samples.

use super::{
    RationalPoint, RationalSplineSurface, build::try_capacity, invalid, validate_bicubic_axis,
};
use catallax_numbers::{Decider, Rational, Refusal};

const DEGREE: usize = 3;
const BAND: usize = 2 * DEGREE + 1;
type BandRow = [Rational; BAND];

/// Factored interpolation at the Greville nodes of a clamped, simple-knot bicubic basis.
#[derive(Debug)]
pub struct BicubicGrid {
    knots: [Vec<Rational>; 2],
    nodes: [Vec<Rational>; 2],
    factors: [Vec<BandRow>; 2],
    weights: Vec<Rational>,
}

impl BicubicGrid {
    /// Validates the knots and charges sample-independent work before exposing the nodes.
    pub fn prepare(knots: [Vec<Rational>; 2], dec: &mut Decider) -> Result<Self, Refusal> {
        let count = knots.each_ref().map(|k| k.len().saturating_sub(DEGREE + 1));
        for (knots, count) in knots.iter().zip(count) {
            validate_bicubic_axis(knots, count, dec)?;
        }
        let points = count[0]
            .checked_mul(count[1])
            .ok_or_else(|| invalid("bicubic sample count overflows"))?;
        let grid_slots = points
            .checked_mul(2)
            .ok_or_else(|| invalid("bicubic grid storage overflows"))?;
        dec.reserve_exact_steps(grid_slots as u64)?;
        let mut weights = try_capacity(points)?;
        weights.resize(points, Rational::one());
        let (u, lu_u) = prepare_axis(&knots[0], count[0], dec)?;
        let (v, lu_v) = prepare_axis(&knots[1], count[1], dec)?;
        Ok(Self {
            knots,
            nodes: [u, v],
            factors: [lu_u, lu_v],
            weights,
        })
    }

    /// The sample coordinates on each axis.
    pub fn nodes(&self) -> [&[Rational]; 2] {
        self.nodes.each_ref().map(Vec::as_slice)
    }

    /// Interpolates the supplied u-major, v-minor samples with exact rational arithmetic.
    pub fn interpolate(
        self,
        mut samples: Vec<RationalPoint>,
        dec: &mut Decider,
    ) -> Result<RationalSplineSurface, Refusal> {
        if samples.len() != self.weights.len() {
            return Err(invalid(
                "bicubic sample count does not match the prepared grid",
            ));
        }
        let count = self.nodes.each_ref().map(Vec::len);
        let strides = [count[1], 1];
        for axis in 0..2 {
            solve_axis(
                &self.factors[axis],
                &mut samples,
                strides[axis],
                count[1 - axis],
                strides[1 - axis],
                dec,
            )?;
        }
        Ok(RationalSplineSurface {
            degrees: [DEGREE; 2],
            knots: self.knots,
            count,
            controls: samples,
            weights: self.weights,
        })
    }
}

impl RationalSplineSurface {
    /// Constructs a single unit-weight bicubic Bézier patch on the given parameter rectangle.
    pub fn bicubic_bezier(
        domain: [[&Rational; 2]; 2],
        controls: Vec<RationalPoint>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        if controls.len() != 16 {
            return Err(invalid("bicubic Bézier patch requires sixteen controls"));
        }
        dec.reserve_exact_steps(32)?;
        let mut knots = [try_capacity(8)?, try_capacity(8)?];
        for (knots, [lo, hi]) in knots.iter_mut().zip(domain) {
            if !dec.exact_cmp(lo, hi)?.is_lt() {
                return Err(invalid("empty bicubic Bézier parameter interval"));
            }
            for knot in [lo, lo, lo, lo, hi, hi, hi, hi] {
                knots.push(dec.exact_clone(knot)?);
            }
        }
        let mut weights = try_capacity(16)?;
        weights.resize(16, Rational::one());
        Ok(Self {
            degrees: [DEGREE; 2],
            knots,
            count: [4; 2],
            controls,
            weights,
        })
    }
}

fn allocate_axis(
    count: usize,
    dec: &mut Decider,
) -> Result<(Vec<Rational>, Vec<BandRow>), Refusal> {
    let slots = count
        .checked_mul(BAND)
        .ok_or_else(|| invalid("bicubic band size overflows"))?;
    dec.reserve_exact_steps(count as u64)?;
    let nodes = try_capacity(count)?;
    dec.reserve_exact_steps(slots as u64)?;
    Ok((nodes, try_capacity(count)?))
}

fn prepare_axis(
    knots: &[Rational],
    count: usize,
    dec: &mut Decider,
) -> Result<(Vec<Rational>, Vec<BandRow>), Refusal> {
    let (mut nodes, mut factors) = allocate_axis(count, dec)?;
    let three = Rational::from_i64(3);
    for (row, window) in knots.windows(DEGREE).skip(1).take(count).enumerate() {
        let sum = dec.exact_add(&window[0], &window[1])?;
        let sum = dec.exact_add(&sum, &window[2])?;
        let node = dec.exact_div(&sum, &three)?;
        factors.push(collocation_row(knots, count, row, &node, dec)?);
        nodes.push(node);
    }
    for pivot in 0..count {
        let end = (pivot + DEGREE + 1).min(count);
        let (upper, lower) = factors.split_at_mut(pivot + 1);
        let diagonal = &upper[pivot];
        if diagonal[DEGREE].is_zero() {
            return Err(invalid("singular bicubic collocation matrix"));
        }
        dec.reserve_exact_steps((end - pivot) as u64)?;
        for (row, band) in (pivot + 1..end).zip(lower) {
            let slot = DEGREE + pivot - row;
            if band[slot].is_zero() {
                continue;
            }
            let factor = dec.exact_div(&band[slot], &diagonal[DEGREE])?;
            dec.reserve_exact_steps((end - pivot - 1) as u64)?;
            for column in pivot + 1..end {
                let slot = DEGREE + column - row;
                let product = dec.exact_mul(&factor, &diagonal[DEGREE + column - pivot])?;
                band[slot] = dec.exact_sub(&band[slot], &product)?;
            }
            band[slot] = factor;
        }
    }
    Ok((nodes, factors))
}

fn collocation_row(
    knots: &[Rational],
    count: usize,
    row: usize,
    node: &Rational,
    dec: &mut Decider,
) -> Result<BandRow, Refusal> {
    dec.reserve_exact_steps(1)?;
    let span = if dec.exact_eq(node, &knots[count])? {
        count - 1
    } else {
        dec.exact_knot_upper_bound(knots, node)? - 1
    };
    let mut values = [(); DEGREE + 1].map(|_| Rational::zero());
    values[0] = Rational::one();
    for j in 1..=DEGREE {
        let mut saved = Rational::zero();
        for r in 0..j {
            let right = dec.exact_sub(&knots[span + r + 1], node)?;
            let left = dec.exact_sub(node, &knots[span + r + 1 - j])?;
            let width = dec.exact_add(&right, &left)?;
            let term = dec.exact_div(&values[r], &width)?;
            let right = dec.exact_mul(&right, &term)?;
            values[r] = dec.exact_add(&saved, &right)?;
            saved = dec.exact_mul(&left, &term)?;
        }
        values[j] = saved;
    }
    let mut band = [(); BAND].map(|_| Rational::zero());
    for (col, value) in (span - DEGREE..=span).zip(values) {
        if !value.is_zero() {
            let slot = (DEGREE + col)
                .checked_sub(row)
                .and_then(|i| band.get_mut(i))
                .ok_or_else(|| invalid("bicubic collocation exceeds its band"))?;
            *slot = value;
        }
    }
    Ok(band)
}

fn solve_axis(
    factors: &[BandRow],
    samples: &mut [RationalPoint],
    stride: usize,
    across: usize,
    across_stride: usize,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let apply = |row: usize,
                 columns: std::ops::Range<usize>,
                 samples: &mut [RationalPoint],
                 dec: &mut Decider| {
        dec.reserve_exact_steps(columns.len() as u64)?;
        for column in columns {
            let factor = &factors[row][DEGREE + column - row];
            if factor.is_zero() {
                continue;
            }
            dec.reserve_exact_steps((across as u64).saturating_mul(3))?;
            for line in 0..across {
                let target = row * stride + line * across_stride;
                let source = column * stride + line * across_stride;
                let (before, after) = samples.split_at_mut(target.max(source));
                let (target, source) = if target < source {
                    (&mut before[target], &after[0])
                } else {
                    (&mut after[0], &before[source])
                };
                for (target, source) in target.iter_mut().zip(source) {
                    if !source.is_zero() {
                        let product = dec.exact_mul(factor, source)?;
                        *target = dec.exact_sub(target, &product)?;
                    }
                }
            }
        }
        Ok::<_, Refusal>(())
    };
    for row in 1..factors.len() {
        apply(row, row.saturating_sub(DEGREE)..row, samples, dec)?;
    }
    let one = Rational::one();
    for row in (0..factors.len()).rev() {
        apply(
            row,
            row + 1..(row + DEGREE + 1).min(factors.len()),
            samples,
            dec,
        )?;
        let diagonal = &factors[row][DEGREE];
        if diagonal != &one {
            dec.reserve_exact_steps((across as u64).saturating_mul(3))?;
            for line in 0..across {
                for value in &mut samples[row * stride + line * across_stride] {
                    *value = dec.exact_div(value, diagonal)?;
                }
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::work_test::first_allowance;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn axis_allocation_charges_nodes_and_band_slots() {
        for count in [4, 9, 1000] {
            let allocate = |limit| {
                with_operation_budget(limit, || allocate_axis(count, &mut Decider::default())).0
            };
            let allowance = first_allowance(|limit| allocate(limit).is_ok());
            let node_slots = count as u64;
            let band_slots = 7 * node_slots;
            assert_eq!(allowance, node_slots + band_slots + 2);
            assert_eq!(
                allocate(allowance - 1).unwrap_err().code,
                "numbers.operation-budget"
            );
            let (nodes, band) = allocate(allowance).unwrap();
            assert!(nodes.capacity() >= count);
            assert!(band.capacity() >= count);
        }
    }
}
