// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-FileCopyrightText: Copyright (c) 2026 The solidcore contributors
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: NLib stacks and matrix descriptors become owned
// vectors, statuses become `Fault`, and the vectors SMLib rewrites in place
// are returned. Translated directly from SMLib SmBSplineCurveNLib.cpp
// (`CreateInterpolatingCurve`), NL_CrvFit.cpp (`N_FitCrvFirstDeriv`,
// `N_FitCrvHighDerivs`, `N_FitCalcCrvParamValues`, `N_FitCalcKnotsDerivs`,
// `N_FitCalcKnotsHighEndDerivs`), NL_BasisBasic.cpp (`N_BasisEval`), NL_Math.cpp
// (`N_RealMatrixLuDecompose`, `N_RealMatrixForBack`) and NL_Geom.cpp
// (`N_DistPtPt`, `N_DistPolygon`). The matching rust-brep unit
// (`curve/crv_fit_tangents_first_derivs.rs`) was read as a cross-check.
// The least-squares fit (`CreateApproximatingCurve`, `N_FitCrvApproxDerivs`,
// `N_FitCalcKnotsEndDerivs`) is adapted from solidcore's Rust port of the
// same SMLib routines, `solidcore-kernel/src/nurbs/crv_fit/p4.rs`
// (`approx_end_derivs`, `knots_end_derivs`) at SolidCraft commit
// fa961941203541412a870b17e5c72b2e594794ad, onto this file's basis, band and
// parameter routines, and checked against the SMLib source. The search of
// `approximate_within` follows the idea of solidcore's
// `nurbs/crv_fit/within.rs` (`refit_within`) on point data.
//! Interpolating and least-squares curves through points.
//!
//! The interpolation with a first derivative at each point:
//! The curve is degree 2 or 3 with a knot at every data parameter and halfway
//! (degree 2) or a third of the way (degree 3) between them. It solves a
//! banded system whose storage SMLib addresses by raw offsets: an entry that
//! falls outside its row but inside the block lands in the neighbouring row,
//! and the port reproduces that.
//!
//! The other branches of `CreateInterpolatingCurve` (derivatives at the ends
//! only, higher derivatives at the ends, no derivatives) go through
//! `N_FitCrvHighDerivs`, which fits a curve of any degree with a knot at each
//! data parameter and the ends' derivatives as extra conditions.
//!
//! `CreateApproximatingCurve` fits the points by least squares through the
//! two end points, optionally with end derivatives, on knots that average
//! clusters of the data parameters, and solves the banded normal equations.
//! [`approximate_within`] searches its control-point count for a fit within
//! a tolerance of the points.
//!
//! Every curve is an unproved candidate.

// Indexed loops keep SMLib's index arithmetic.
#![allow(clippy::needless_range_loop)]

use crate::{
    Fault,
    curve_build::constructed,
    curve_compat::division_is_bad,
    curve_degen::basis_value,
    geometry::solve_quadratic,
    scalar::{EFF_ZERO, EFF_ZERO_SQ},
    spline::{BSplineCurve, ControlPoint, NO_WEIGHT, NO_Z, basis_derivatives},
    vector::Vector3,
};

/// `NL_LUDT`, the pivot tolerance of the LU decomposition.
const LU_PIVOT_TOLERANCE: f64 = 1.0e-9;
/// `NL_MAXDEG`, the highest degree of an NLib curve.
const MAX_DEGREE: usize = 17;
/// `NL_PTOL`, the parameter-space tolerance.
const PARAMETER_TOLERANCE: f64 = 1.0e-12;

/// `SmCurveParameterizationType`: how the data parameters are spaced.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Parameterization {
    /// `SM_CP_UNIFORM`.
    Uniform,
    /// `SM_CP_CHORDLENGTH`.
    ChordLength,
    /// `SM_CP_CENTRIPETAL`.
    Centripetal,
}

/// An interpolating curve and the vectors as SMLib leaves them.
#[derive(Clone, Debug, PartialEq)]
pub struct Interpolation {
    /// The curve.
    pub curve: BSplineCurve,
    /// The input vectors after the call. With `ignore_vector_magnitude`
    /// SMLib normalises the caller's array and scales it by the length of
    /// the data polygon; otherwise they are unchanged.
    pub vectors: Vec<Vector3>,
}

fn distance(p: Vector3, q: Vector3) -> f64 {
    ((p.x - q.x) * (p.x - q.x) + (p.y - q.y) * (p.y - q.y) + (p.z - q.z) * (p.z - q.z)).sqrt()
}

/// `N_FitCalcCrvParamValues` for Euclidean points.
fn parameter_values(
    points: &[Vector3],
    parameterization: Parameterization,
) -> Result<Vec<f64>, Fault> {
    let n = points.len() - 1;
    let mut u = vec![0.0; n + 1];
    u[n] = 1.0;
    if parameterization == Parameterization::Uniform {
        let factor = 1.0 / n as f64;
        for i in 1..n {
            u[i] = i as f64 * factor;
        }
        return Ok(u);
    }
    let mut dist = vec![0.0; n + 1];
    let mut sum = 0.0;
    for i in 1..=n {
        dist[i] = distance(points[i - 1], points[i]);
        if parameterization == Parameterization::Centripetal {
            dist[i] = dist[i].sqrt();
        }
        sum += dist[i];
    }
    // When the data have no length SMLib writes no interior parameter. Its
    // allocator returns zeroed memory in the pinned build, so they are zero.
    if sum > PARAMETER_TOLERANCE {
        for i in 1..n {
            u[i] = u[i - 1] + dist[i] / sum;
        }
    }
    Ok(u)
}

/// `N_FitCalcKnotsDerivs`: the `2k + p + 3` knots.
fn derivative_knots(u: &[f64], k: usize, p: usize) -> Vec<f64> {
    let n = 2 * k + 1;
    let mut knots = vec![0.0; n + p + 2];
    for i in 0..=p {
        knots[i] = u[0];
        knots[n + i + 1] = u[k];
    }
    let mut j = p + 1;
    match p {
        2 => {
            knots[p + 1] = 0.5 * (u[1] + u[0]);
            for i in 1..k {
                j += 1;
                knots[j] = u[i];
                j += 1;
                knots[j] = 0.5 * (u[i] + u[i + 1]);
            }
        }
        3 => {
            if k > 1 {
                knots[p + 1] = 0.5 * (u[1] + u[0]);
                knots[n] = 0.5 * (u[k] + u[k - 1]);
            }
            let (alpha, beta) = (1.0 / 3.0, 2.0 / 3.0);
            for i in 1..k.saturating_sub(1) {
                j += 1;
                knots[j] = beta * u[i] + alpha * u[i + 1];
                j += 1;
                knots[j] = alpha * u[i] + beta * u[i + 1];
            }
        }
        _ => {}
    }
    knots
}

/// A banded `NL_RMATRIX` in SMLib's block layout: `rows` rows of `width`
/// entries, the entry for column `j` of row `i` at offset `j - i + width / 2`.
struct Band {
    values: Vec<f64>,
    rows: usize,
    width: usize,
    half: usize,
}

impl Band {
    fn new(rows: usize, width: usize) -> Self {
        Self {
            values: vec![0.0; rows * width],
            rows,
            width,
            half: width / 2,
        }
    }

    /// The flat position of `row`, offset `offset` (which may spill into a
    /// neighbouring row, as SMLib's pointer arithmetic does).
    fn slot(&self, row: usize, offset: i64) -> Result<usize, Fault> {
        let flat = (row * self.width) as i64 + offset;
        if flat < 0 || flat as usize >= self.values.len() {
            return Err(Fault::Degenerate);
        }
        Ok(flat as usize)
    }

    fn at(&self, row: usize, offset: i64) -> f64 {
        self.values[self
            .slot(row, offset)
            .expect("banded entry inside the block")]
    }

    fn set(&mut self, row: usize, offset: i64, value: f64) -> Result<(), Fault> {
        let slot = self.slot(row, offset)?;
        self.values[slot] = value;
        Ok(())
    }

    /// `N_RealMatrixLuDecompose` for a banded matrix.
    fn decompose(&mut self) -> Result<(), Fault> {
        let n = self.rows as i64 - 1;
        let half = self.half as i64;
        for i in 0..=n {
            let high = n.min(i + half);
            for j in i..=high {
                let low = 0.max(j - half);
                let mut sum = 0.0;
                for k in low..i {
                    catallax_numbers::tick();
                    sum += self.at(i as usize, k - i + half) * self.at(k as usize, j - k + half);
                }
                let slot = self.slot(i as usize, j - i + half)?;
                self.values[slot] -= sum;
            }
            for j in i + 1..=high {
                let low = 0.max(j - half);
                let mut sum = 0.0;
                for k in low..i {
                    catallax_numbers::tick();
                    sum += self.at(j as usize, k - j + half) * self.at(k as usize, i - k + half);
                }
                if self.at(i as usize, half).abs() < LU_PIVOT_TOLERANCE {
                    return Err(Fault::Degenerate);
                }
                let value = (self.at(j as usize, i - j + half) - sum) / self.at(i as usize, half);
                let slot = self.slot(j as usize, i - j + half)?;
                self.values[slot] = value;
            }
        }
        Ok(())
    }

    /// `N_RealMatrixForBack` for Euclidean points.
    fn solve(&self, rhs: &[Vector3]) -> Result<Vec<Vector3>, Fault> {
        let n = self.rows as i64 - 1;
        let half = self.half as i64;
        let mut z = vec![Vector3::new(0.0, 0.0, 0.0); self.rows];
        for i in 0..=n {
            let mut s = Vector3::new(0.0, 0.0, 0.0);
            for j in 0.max(i - half)..i {
                let b = self.at(i as usize, j - i + half);
                let zj = z[j as usize];
                s = Vector3::new(s.x + b * zj.x, s.y + b * zj.y, s.z + b * zj.z);
            }
            let p = rhs[i as usize];
            z[i as usize] = Vector3::new(p.x - s.x, p.y - s.y, p.z - s.z);
        }
        let mut q = vec![Vector3::new(0.0, 0.0, 0.0); self.rows];
        for i in (0..=n).rev() {
            let pivot = self.at(i as usize, half);
            if division_is_bad(1.0, pivot) {
                return Err(Fault::Degenerate);
            }
            let factor = 1.0 / pivot;
            let mut s = Vector3::new(0.0, 0.0, 0.0);
            for j in i + 1..=n.min(i + half) {
                let b = self.at(i as usize, j - i + half);
                let qj = q[j as usize];
                s = Vector3::new(s.x + b * qj.x, s.y + b * qj.y, s.z + b * qj.z);
            }
            let zi = z[i as usize];
            q[i as usize] = Vector3::new(
                factor * zi.x + -factor * s.x,
                factor * zi.y + -factor * s.y,
                factor * zi.z + -factor * s.z,
            );
        }
        Ok(q)
    }
}

/// `N_FitCrvFirstDeriv`: knots and control points of the interpolating
/// curve. `vectors` is rewritten as SMLib rewrites it for `tangents`.
fn fit_first_derivatives(
    points: &[Vector3],
    vectors: &mut [Vector3],
    p: usize,
    tangents: bool,
    parameterization: Parameterization,
) -> Result<(Vec<f64>, Vec<Vector3>), Fault> {
    if !(2..=3).contains(&p) {
        return Err(Fault::Degenerate);
    }
    let kk = points.len() - 1;
    let n = 2 * kk + 1;
    let u = parameter_values(points, parameterization)?;
    let knots = derivative_knots(&u, kk, p);
    let width = 2 * p - 1;
    let half = (p - 1) as i64;
    let mut a = Band::new(n + 1, width);
    let sbw = half;
    a.set(0, sbw, 1.0)?;
    a.set(1, sbw - 1, -1.0)?;
    a.set(1, sbw, 1.0)?;
    a.set(n - 1, sbw, -1.0)?;
    a.set(n - 1, sbw + 1, 1.0)?;
    a.set(n, sbw, 1.0)?;
    let high = if p == 3 { p } else { p - 1 };
    for i in 1..kk {
        let (span, derivatives) = basis_derivatives(&knots, p, u[i], false, 1)?;
        let row = 2 * i;
        let l = span as i64 - row as i64 - 1;
        for k in 0..=high {
            a.set(row, l + k as i64, derivatives[0][k])?;
            a.set(row + 1, l + k as i64 - 1, derivatives[1][k])?;
        }
    }
    a.decompose()?;
    if tangents {
        let length: f64 = (1..=kk)
            .map(|i| distance(points[i - 1], points[i]))
            .fold(0.0, |s, d| s + d);
        for vector in vectors.iter_mut() {
            // `N_VectorNormalizeRef`, then `N_VectorScale`.
            let magnitude =
                (vector.x * vector.x + vector.y * vector.y + vector.z * vector.z).sqrt();
            if division_is_bad(1.0, magnitude) {
                return Err(Fault::Degenerate);
            }
            let inverse = 1.0 / magnitude;
            let unit = Vector3::new(inverse * vector.x, inverse * vector.y, inverse * vector.z);
            *vector = Vector3::new(length * unit.x, length * unit.y, length * unit.z);
        }
    }
    let scale = |factor: f64, v: Vector3| Vector3::new(factor * v.x, factor * v.y, factor * v.z);
    let mut rhs = vec![Vector3::new(0.0, 0.0, 0.0); n + 1];
    rhs[0] = points[0];
    rhs[1] = scale(knots[p + 1] / p as f64, vectors[0]);
    for i in 1..kk {
        rhs[2 * i] = points[i];
        rhs[2 * i + 1] = vectors[i];
    }
    rhs[n - 1] = scale((1.0 - knots[n]) / p as f64, vectors[kk]);
    rhs[n] = points[kk];
    Ok((knots, a.solve(&rhs)?))
}

/// `N_FitCalcKnotsHighEndDerivs`: the knot vector for `n + 1` points and `k`
/// start and `l` end derivatives.
fn high_end_knots(u: &[f64], n: usize, p: usize, k: usize, l: usize) -> Vec<f64> {
    let m = n + k + l;
    let mut knots = vec![0.0; m + p + 2];
    for i in 0..=p {
        knots[i] = u[0];
        knots[m + i + 1] = u[n];
    }
    let mut r = p;
    let (first, last) = (1 - k as i64, (n + l) as i64 - p as i64);
    for i in first..=last {
        let start = 0.max(i) as usize;
        let end = (n as i64).min(i + p as i64 - 1) as usize;
        let mut sum = 0.0;
        for j in start..=end {
            sum += u[j];
        }
        r += 1;
        knots[r] = sum / (end as f64 - start as f64 + 1.0);
    }
    knots
}

/// `N_BasisEval` from the left: the span and the `p + 1` non-zero basis
/// functions at `u`, including the end-parameter shortcuts.
fn basis_eval(knots: &[f64], p: usize, u: f64) -> Result<(usize, Vec<f64>), Fault> {
    let m = knots.len() - 1;
    let mut basis = vec![0.0; p + 1];
    if u == knots[p] {
        basis[0] = 1.0;
        return Ok((p, basis));
    }
    if u == knots[m - p] {
        basis[p] = 1.0;
        return Ok((m - p - 1, basis));
    }
    let span = crate::spline::find_span(knots, p, u, false);
    let (mut left, mut right) = (vec![0.0; p + 1], vec![0.0; p + 1]);
    basis[0] = 1.0;
    for k in 1..=p {
        left[k] = u - knots[span + 1 - k];
        right[k] = knots[span + k] - u;
        let mut saved = 0.0;
        for l in 0..k {
            let delta = right[l + 1] + left[k - l];
            if delta < 1.0e-24 {
                return Err(Fault::Degenerate);
            }
            let temp = basis[l];
            basis[l] = saved + temp * (right[l + 1] / delta);
            saved = temp * (left[k - l] / delta);
        }
        basis[k] = saved;
    }
    Ok((span, basis))
}

/// `N_FitCrvHighDerivs`: interpolates the points with `start` derivatives
/// (first, second, ...) at the first and `end` derivatives at the last.
fn fit_high_derivatives(
    points: &[Vector3],
    start: &[Vector3],
    end: &[Vector3],
    p: usize,
    parameterization: Parameterization,
) -> Result<(Vec<f64>, Vec<Vector3>), Fault> {
    // With no points SMLib's highest index is -1 and the count test below
    // fails for every degree it accepts.
    let Some(nn) = points.len().checked_sub(1) else {
        return Err(Fault::Degenerate);
    };
    let (kk, ll) = (start.len(), end.len());
    let n = nn + kk + ll;
    if p < 1 || p > n || p > MAX_DEGREE || kk >= p || ll >= p {
        return Err(Fault::Degenerate);
    }
    let u = parameter_values(points, parameterization)?;
    let knots = high_end_knots(&u, nn, p, kk, ll);
    let half = (p - 1) as i64;
    let mut a = Band::new(n + 1, 2 * p - 1);
    a.set(0, half, 1.0)?;
    let mut row = 1;
    let (_, derivatives) = basis_derivatives(&knots, p, u[0], false, kk)?;
    for i in 1..=kk {
        for j in 0..=i {
            a.set(row, half - i as i64 + j as i64, derivatives[i][j])?;
        }
        row += 1;
    }
    for i in 1..nn {
        let (span, basis) = basis_eval(&knots, p, u[i])?;
        let l = span as i64 - row as i64 - 1;
        for k in 0..=p {
            a.set(row, l + k as i64, basis[k])?;
        }
        row += 1;
    }
    let (_, derivatives) = basis_derivatives(&knots, p, u[nn], false, ll)?;
    for i in (1..=ll).rev() {
        for j in 0..=i {
            a.set(row, half + j as i64, derivatives[i][p - i + j])?;
        }
        row += 1;
    }
    a.set(row, half, 1.0)?;
    a.decompose()?;
    let mut rhs = vec![Vector3::new(0.0, 0.0, 0.0); n + 1];
    rhs[0] = points[0];
    let mut row = 1;
    for vector in start {
        rhs[row] = *vector;
        row += 1;
    }
    for point in &points[1..nn] {
        rhs[row] = *point;
        row += 1;
    }
    for vector in end.iter().rev() {
        rhs[row] = *vector;
        row += 1;
    }
    rhs[row] = points[nn];
    Ok((knots, a.solve(&rhs)?))
}

/// An `N_AllocReal2dArray` block: `rows` rows of `columns` entries in one
/// allocation, so a column past a row's end reads into the next row, as
/// SMLib's pointer arithmetic does. An entry outside the whole block refuses.
struct Block {
    values: Vec<f64>,
    columns: i64,
}

impl Block {
    fn new(rows: usize, columns: usize) -> Self {
        Self {
            values: vec![0.0; rows * columns],
            columns: columns as i64,
        }
    }

    fn slot(&self, row: i64, column: i64) -> Result<usize, Fault> {
        let flat = row * self.columns + column;
        if flat < 0 || flat as usize >= self.values.len() {
            return Err(Fault::Degenerate);
        }
        Ok(flat as usize)
    }

    fn get(&self, row: i64, column: i64) -> Result<f64, Fault> {
        Ok(self.values[self.slot(row, column)?])
    }

    fn set(&mut self, row: i64, column: i64, value: f64) -> Result<(), Fault> {
        let slot = self.slot(row, column)?;
        self.values[slot] = value;
        Ok(())
    }
}

/// `N_FitCalcKnotsEndDerivs`: the `n + p + 2` knots of a least-squares fit
/// of the parameters `u` by `n + 1` control points with `k` start and `l`
/// end derivatives. Interior knots average `p` representatives of clusters
/// of the parameters, so every span holds parameters.
fn approximation_knots(u: &[f64], n: i64, p: i64, k: i64, l: i64) -> Result<Vec<f64>, Fault> {
    let m = u.len() as i64 - 1;
    if n > m || n <= k + l {
        return Err(Fault::Degenerate);
    }
    let at = |index: i64| u.get(index as usize).copied().ok_or(Fault::Degenerate);
    let nc = n - k - l;
    let mut knots = vec![0.0; (n + p + 2) as usize];
    for i in 0..=p {
        knots[i as usize] = at(0)?;
        knots[(n + i + 1) as usize] = at(m)?;
    }
    let mut representatives = vec![0.0; (nc + 1) as usize];
    let d = (m as f64 + 1.0) / (nc as f64 + 1.0);
    let mut low = 0;
    let mut reach = -1.0;
    for representative in &mut representatives {
        reach += d;
        // `ROUND(x)` is `(NL_INDEX)(x + 0.5)`.
        let high = (reach + 0.5) as i64;
        *representative = if low == high {
            at(low)?
        } else {
            let mut sum = 0.0;
            for j in low..=high {
                sum += at(j)?;
            }
            sum / (high as f64 - low as f64 + 1.0)
        };
        low = high + 1;
    }
    let mut r = p;
    for i in 1 - k..=nc - p + l {
        let (first, last) = (i.max(0), nc.min(i + p - 1));
        let mut sum = 0.0;
        for j in first..=last {
            sum += representatives[j as usize];
        }
        r += 1;
        knots[r as usize] = sum / (last as f64 - first as f64 + 1.0);
    }
    Ok(knots)
}

/// `N_FitCrvApproxDerivs`: knots and control points of the least-squares
/// curve of degree `p` with `n + 1` control points through the first and
/// last point, leaving the first with the `start` derivatives and reaching
/// the last with the `end` derivatives. The end control points come from the
/// derivatives; the others solve the banded normal equations of the points
/// between the ends.
#[allow(clippy::too_many_lines)]
fn approximate_derivatives(
    points: &[Vector3],
    start: &[Vector3],
    end: &[Vector3],
    n: i64,
    p: usize,
    u: &[f64],
) -> Result<(Vec<f64>, Vec<Vector3>), Fault> {
    // With no points SMLib's highest index is -1 and the count test fails.
    let m = points.len() as i64 - 1;
    let (k, l, pi) = (start.len() as i64, end.len() as i64, p as i64);
    if pi > n || k >= pi || l >= pi || m < n || n <= k + l {
        return Err(Fault::Degenerate);
    }
    // `N_CrvSizeArrays` holds no degree past NLib's limit.
    if p > MAX_DEGREE {
        return Err(Fault::Degenerate);
    }
    let zero = Vector3::new(0.0, 0.0, 0.0);
    // `N_VectorBlendPt` and `N_VectorBlendCPt` on unweighted points.
    let blend = |sum: Vector3, alpha: f64, point: Vector3| {
        Vector3::new(
            sum.x + alpha * point.x,
            sum.y + alpha * point.y,
            sum.z + alpha * point.z,
        )
    };
    let difference = |a: Vector3, b: Vector3| Vector3::new(a.x - b.x, a.y - b.y, a.z - b.z);
    let scaled = |alpha: f64, a: Vector3| Vector3::new(alpha * a.x, alpha * a.y, alpha * a.z);
    let (mm, nn) = (m as usize, n as usize);
    if u.len() != points.len() {
        return Err(Fault::Degenerate);
    }
    let knots = approximation_knots(u, n, pi, k, l)?;
    let mut controls = vec![zero; nn + 1];
    let (_, derivatives) = basis_derivatives(&knots, p, u[0], false, k as usize)?;
    controls[0] = points[0];
    for i in 1..=k as usize {
        let mut sum = zero;
        for j in 0..i {
            sum = blend(sum, derivatives[i][j], controls[j]);
        }
        if division_is_bad(1.0, derivatives[i][i]) {
            return Err(Fault::Degenerate);
        }
        let factor = 1.0 / derivatives[i][i];
        controls[i] = scaled(factor, difference(start[i - 1], sum));
    }
    let (_, derivatives) = basis_derivatives(&knots, p, u[mm], false, l as usize)?;
    controls[nn] = points[mm];
    for i in 1..=l as usize {
        let mut sum = zero;
        for j in 0..i {
            sum = blend(sum, derivatives[i][p - i + j + 1], controls[nn - i + j + 1]);
        }
        if division_is_bad(1.0, derivatives[i][p - i]) {
            return Err(Fault::Degenerate);
        }
        let factor = 1.0 / derivatives[i][p - i];
        controls[nn - i] = scaled(factor, difference(end[i - 1], sum));
    }
    if n == k + l + 1 {
        return Ok((knots, controls));
    }
    // What each point between the ends leaves once the end control points
    // are taken off.
    let mut rest = vec![zero; mm - 1];
    for i in 1..mm {
        let mut near_start = zero;
        for j in 0..=k {
            let value = basis_value(&knots, j, pi, u[i])?;
            near_start = blend(near_start, value, controls[j as usize]);
        }
        let mut near_end = zero;
        for j in 0..=l {
            let value = basis_value(&knots, n - j, pi, u[i])?;
            near_end = blend(near_end, value, controls[(n - j) as usize]);
        }
        rest[i - 1] = difference(difference(points[i], near_start), near_end);
    }
    // The normal equations: SMLib's band of width `2p + 1`, the basis rows of
    // the points in a block, and for each unknown the first and last point
    // whose row reaches it.
    let half = pi;
    let mut rj = pi;
    let mut sj = pi - k - 1;
    let mut ej = -2 - k;
    let nd = n - k - l - 2;
    let mut a = Block::new(mm - 1, p + 1);
    let mut index = vec![0i64; mm - 1];
    let mut first = vec![0i64; nd as usize + 1];
    let mut last = vec![m - 2; nd as usize + 1];
    let mut normal = Band::new(nd as usize + 1, 2 * p + 1);
    for i in 1..mm {
        let (span, basis) = basis_eval(&knots, p, u[i])?;
        let j = span as i64;
        let low = 0.max(k + 1 - j + pi);
        let count = pi.min(n - l - 1 - j + pi) - low;
        for kk in 0..=count {
            a.set(i as i64 - 1, kk, basis[(low + kk) as usize])?;
        }
        index[i - 1] = 0.max(j - pi - k - 1);
        if j > rj {
            for _ in 1..=j - rj {
                sj += 1;
                ej += 1;
                if sj <= nd {
                    first[sj as usize] = i as i64 - 1;
                }
                if ej >= 0 {
                    *last.get_mut(ej as usize).ok_or(Fault::Degenerate)? = i as i64 - 2;
                }
            }
            rj = j;
        }
    }
    for i in 0..=nd {
        for j in 0.max(i - pi)..=nd.min(i + pi) {
            let (iu, ju) = (i as usize, j as usize);
            for kk in first[iu].max(first[ju])..=last[iu].min(last[ju]) {
                catallax_numbers::tick();
                let ik = index[kk as usize];
                let value = normal.at(iu, j - i + half) + a.get(kk, i - ik)? * a.get(kk, j - ik)?;
                normal.set(iu, j - i + half, value)?;
            }
        }
    }
    let mut rhs = vec![zero; nd as usize + 1];
    for (j, value) in rhs.iter_mut().enumerate() {
        let mut sum = zero;
        for kk in first[j]..=last[j] {
            let ik = index[kk as usize];
            sum = blend(sum, a.get(kk, j as i64 - ik)?, rest[kk as usize]);
        }
        *value = sum;
    }
    normal.decompose()?;
    for (offset, point) in normal.solve(&rhs)?.into_iter().enumerate() {
        controls[k as usize + 1 + offset] = point;
    }
    Ok((knots, controls))
}

/// The least-squares curve of [`approximate_derivatives`] with no end
/// derivatives, solved by Givens rotations of the banded basis rows, as
/// FITPACK's `fpcurf` solves its fits, rather than by the normal equations.
/// The normal equations square the condition number of the basis rows, so
/// clustered parameters or a high degree can leave SMLib's elimination with
/// no pivot above its tolerance, or a large error, where the rows themselves
/// still fix the curve. The rotations are orthogonal, so they add no more
/// rounding than the rows hold. The points are taken relative to the first,
/// so a far offset does not round their differences away.
fn rotated_least_squares(
    points: &[Vector3],
    n: usize,
    p: usize,
    u: &[f64],
) -> Result<(Vec<f64>, Vec<Vector3>), Fault> {
    let m = points.len().checked_sub(1).ok_or(Fault::Degenerate)?;
    if p == 0 || p > MAX_DEGREE || n < p || n > m || u.len() != points.len() {
        return Err(Fault::Degenerate);
    }
    let knots = approximation_knots(u, n as i64, p as i64, 0, 0)?;
    let origin = points[0];
    let end = points[m] - origin;
    let zero = Vector3::new(0.0, 0.0, 0.0);
    let mut controls = vec![zero; n + 1];
    controls[n] = end;
    // The unknowns are control points 1 to n - 1. Row `c` of the triangle
    // holds columns `c` to `c + p` of the unknowns.
    let unknowns = n - 1;
    let width = p + 1;
    let mut triangle = vec![0.0f64; unknowns * width];
    let mut sides = vec![zero; unknowns];
    for i in 1..m {
        let (span, basis) = basis_eval(&knots, p, u[i])?;
        let mut side = points[i] - origin;
        let mut row = vec![0.0f64; width];
        let mut column = None;
        for (offset, &value) in basis.iter().enumerate() {
            let control = span + offset - p;
            if control == n {
                side = side - end * value;
            } else if control > 0 {
                let first = *column.get_or_insert(control - 1);
                row[control - 1 - first] = value;
            }
        }
        let Some(mut column) = column else {
            continue;
        };
        while column < unknowns {
            catallax_numbers::tick();
            if row[0] != 0.0 {
                let diagonal = triangle[column * width];
                let length = diagonal.hypot(row[0]);
                let (cos, sin) = (diagonal / length, row[0] / length);
                for offset in 0..width {
                    catallax_numbers::tick();
                    let old = triangle[column * width + offset];
                    triangle[column * width + offset] = cos * old + sin * row[offset];
                    row[offset] = cos * row[offset] - sin * old;
                }
                let old = sides[column];
                sides[column] = old * cos + side * sin;
                side = side * cos - old * sin;
            }
            row.rotate_left(1);
            row[width - 1] = 0.0;
            column += 1;
            if row.iter().all(|&value| value == 0.0) {
                break;
            }
        }
    }
    for column in (0..unknowns).rev() {
        let diagonal = triangle[column * width];
        if division_is_bad(1.0, diagonal) {
            return Err(Fault::Degenerate);
        }
        let mut sum = sides[column];
        for offset in 1..width.min(unknowns - column) {
            sum = sum - controls[column + 1 + offset] * triangle[column * width + offset];
        }
        controls[column + 1] = sum * (1.0 / diagonal);
    }
    Ok((knots, controls.into_iter().map(|c| c + origin).collect()))
}

/// The control points of a fit in `dimension` 2 or 3, unweighted.
fn unweighted(controls: Vec<Vector3>, dimension: usize) -> Vec<ControlPoint> {
    controls
        .into_iter()
        .map(|c| ControlPoint {
            coordinates: [c.x, c.y, if dimension == 2 { NO_Z } else { c.z }, NO_WEIGHT],
        })
        .collect()
}

impl BSplineCurve {
    /// `SmBSplineCurve::CreateInterpolatingCurve`. `vectors` holds one vector
    /// per point (more than two points), a start and an end vector, one start
    /// vector, or none; `higher` holds second and third derivatives for the
    /// ends. A degree-one curve through two points is a line.
    ///
    /// With a vector per point the vectors are first derivatives, or with
    /// `ignore_vector_magnitude` directions that SMLib scales by the length of
    /// the data polygon. A planar result has the planar marker; SMLib keeps
    /// the points' z and labels the curve two-dimensional.
    #[allow(clippy::too_many_arguments)]
    pub fn interpolating_curve(
        parameterization: Parameterization,
        dimension: usize,
        degree: usize,
        points: &[Vector3],
        vectors: &[Vector3],
        higher: Option<&[Vector3]>,
        ignore_vector_magnitude: bool,
    ) -> Result<Interpolation, Fault> {
        if degree == 1 && points.len() == 2 {
            let curve = BSplineCurve::line_segment(dimension, points[0], points[1])?;
            return Ok(Interpolation {
                curve,
                vectors: vectors.to_vec(),
            });
        }
        if dimension != 2 && dimension != 3 {
            return Err(Fault::Degenerate);
        }
        let mut vectors = vectors.to_vec();
        let (degree, (knots, controls)) = if vectors.len() == points.len() && points.len() > 2 {
            if degree != 2 && degree != 3 {
                return Err(Fault::Degenerate);
            }
            let fit = fit_first_derivatives(
                points,
                &mut vectors,
                degree,
                ignore_vector_magnitude,
                parameterization,
            )?;
            (degree, fit)
        } else if vectors.len() == 2 {
            if !(2..=MAX_DEGREE).contains(&degree) {
                return Err(Fault::Degenerate);
            }
            let (mut start, mut end) = (vec![vectors[0]], vec![vectors[1]]);
            let mut degree = degree;
            if let Some(more) = higher.filter(|more| more.len() > 1) {
                start.push(more[0]);
                end.push(more[1]);
                if degree <= 2 {
                    degree = 3;
                }
                if more.len() > 3 {
                    start.push(more[2]);
                    end.push(more[3]);
                    if degree <= 3 {
                        degree = 4;
                    }
                }
            }
            (
                degree,
                fit_high_derivatives(points, &start, &end, degree, parameterization)?,
            )
        } else if vectors.len() == 1 {
            let mut start = vec![vectors[0]];
            if let Some(more) = higher.filter(|more| !more.is_empty()) {
                start.push(more[0]);
            }
            (
                degree,
                fit_high_derivatives(points, &start, &[], degree, parameterization)?,
            )
        } else if vectors.is_empty() {
            (
                degree,
                fit_high_derivatives(points, &[], &[], degree, parameterization)?,
            )
        } else {
            return Err(Fault::Degenerate);
        };
        let points = controls
            .into_iter()
            .map(|c| ControlPoint {
                coordinates: [c.x, c.y, if dimension == 2 { NO_Z } else { c.z }, NO_WEIGHT],
            })
            .collect();
        let curve = constructed(degree, knots, points)?;
        Ok(Interpolation { curve, vectors })
    }

    /// `SmBSplineCurve::CreateApproximatingCurve`: the least-squares curve of
    /// `degree` with `controls` control points through the first and last
    /// point (`N_FitCrvApproxDerivs`). `vectors` holds a start and an end
    /// derivative, one start derivative, or none; `more` holds second and
    /// third derivatives for those ends, as in [`Self::interpolating_curve`].
    /// The knots average clusters of the data parameters
    /// (`N_FitCalcKnotsEndDerivs`). With as many control points as points
    /// the curve interpolates them.
    ///
    /// SMLib refuses a degree below 2 or past 17 with none or two vectors.
    /// A planar result has the planar marker, as an interpolating one has.
    pub fn approximating_curve(
        controls: usize,
        parameterization: Parameterization,
        dimension: usize,
        degree: usize,
        points: &[Vector3],
        vectors: &[Vector3],
        more: Option<&[Vector3]>,
    ) -> Result<Self, Fault> {
        if dimension != 2 && dimension != 3 {
            return Err(Fault::Degenerate);
        }
        let more = more.unwrap_or(&[]);
        let (start, end) = match vectors.len() {
            2 => {
                if !(2..=MAX_DEGREE).contains(&degree) {
                    return Err(Fault::Degenerate);
                }
                let (mut start, mut end) = (vec![vectors[0]], vec![vectors[1]]);
                if more.len() > 1 {
                    start.push(more[0]);
                    end.push(more[1]);
                    if more.len() > 3 {
                        start.push(more[2]);
                        end.push(more[3]);
                    }
                }
                (start, end)
            }
            1 => {
                let mut start = vec![vectors[0]];
                if !more.is_empty() {
                    start.push(more[0]);
                    if more.len() > 2 {
                        start.push(more[2]);
                    }
                }
                (start, Vec::new())
            }
            0 => {
                if !(2..=MAX_DEGREE).contains(&degree) {
                    return Err(Fault::Degenerate);
                }
                (Vec::new(), Vec::new())
            }
            _ => return Err(Fault::Degenerate),
        };
        // SMLib's `lNumPoints - 1` is -1 for no control points.
        let n = controls as i64 - 1;
        if points.is_empty() {
            return Err(Fault::Degenerate);
        }
        let u = parameter_values(points, parameterization)?;
        let (knots, controls) = approximate_derivatives(points, &start, &end, n, degree, &u)
            .map_err(|_| Fault::Degenerate)?;
        constructed(degree, knots, unweighted(controls, dimension))
    }
}

/// A least-squares curve within a tolerance of its points
/// ([`approximate_within`]).
#[derive(Clone, Debug, PartialEq)]
pub struct ToleranceFit {
    /// The curve.
    pub curve: BSplineCurve,
    /// The largest bound, over the points, of each point's distance from the
    /// curve point at its data parameter, rounding included.
    pub bound: f64,
    /// Each given point's data parameter, in the order the points were given:
    /// the parameter the bound was taken at.
    pub parameters: Vec<f64>,
    /// How many least-squares fits the search made.
    pub fits: usize,
}

/// Each point's distance from `curve` at its data parameter, plus the
/// rounding of the evaluation and the distance: at most `5p + 2` roundings
/// of the basis recursion and its sum, each relative to the largest control
/// point, and a few in the difference, so `8 (p + 2) ε` of the largest
/// control point and the point bounds them. The largest over the points.
fn point_bound(curve: &BSplineCurve, parameters: &[f64], points: &[Vector3]) -> Result<f64, Fault> {
    let largest = curve
        .control_points()
        .iter()
        .map(|point| point.euclidean().length())
        .fold(0.0, f64::max);
    let rounding = 8.0 * (curve.degree() as f64 + 2.0) * f64::EPSILON;
    let mut bound = 0.0f64;
    for (&parameter, &point) in parameters.iter().zip(points) {
        let distance = curve.evaluate_point(parameter)?.distance(point);
        bound = bound.max(distance + rounding * (largest + point.length()));
    }
    if !bound.is_finite() {
        return Err(Fault::Degenerate);
    }
    Ok(bound)
}

/// The least-squares curve of `degree` through the first and last of
/// `points` ([`BSplineCurve::approximating_curve`] with no derivatives)
/// with the fewest control points the search below finds whose every point
/// is within `tolerance` of it, and at most `most` control points.
///
/// The idea is solidcore's `refit_within`: grow the fit until a bound meets
/// the tolerance, then give back the smallest that met it. Here the bound is
/// taken at the given points ([`ToleranceFit::bound`]) and the search runs
/// over the count of control points: it doubles the count from `degree + 1`
/// until a fit is within the tolerance, then halves the gap between the
/// largest count that failed and the smallest that passed. The count it gives
/// back passed. A smaller count can pass where the error does not fall with
/// the count, and the search does not look for one.
///
/// As many control points as points interpolate them, so any tolerance above
/// the rounding of the data is met when `most` allows that many: no point set
/// that a curve can pass through is refused. SMLib's normal equations square
/// the basis rows' condition number, so where no count within `most` meets
/// the tolerance with them the search runs again with the same knots solved
/// by Givens rotations ([`rotated_least_squares`]). Fits that met the
/// tolerance with SMLib's solve are unchanged. Where SMLib leaves two points
/// on one parameter, as it does for a polygon shorter than `NL_PTOL`, the
/// retry spreads them (`spread_parameters`); [`ToleranceFit::parameters`]
/// gives the parameters the bound was taken at. When no count within
/// `most` meets the tolerance at the degree asked for, the retry lowers the
/// degree one step at a time, and the curve's degree says which met it. At
/// degree one, as many control points as points pass through every point,
/// so with `most` at least the number of distinct points every tolerance
/// above the rounding of the data is met. Repeated neighbouring points are
/// fitted once. The degree falls to the number of distinct points less one.
/// When no fit within `most` meets the tolerance the one with the smallest
/// bound comes back, for the caller to compare with its tolerance.
///
/// Refuses (`Fault::InvalidInput`) no points, a point or tolerance that is not
/// finite, a tolerance that is not positive, a degree of 0 or past 17, and a
/// `most` below the first fit's count; refuses (`Fault::Degenerate`) points
/// that are all one point.
pub fn approximate_within(
    points: &[Vector3],
    degree: usize,
    parameterization: Parameterization,
    tolerance: f64,
    most: usize,
) -> Result<ToleranceFit, Fault> {
    if points.is_empty()
        || !(tolerance.is_finite() && tolerance > 0.0)
        || !(1..=MAX_DEGREE).contains(&degree)
        || points
            .iter()
            .any(|point| !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite()))
    {
        return Err(Fault::InvalidInput);
    }
    let mut data: Vec<Vector3> = Vec::with_capacity(points.len());
    let mut index = Vec::with_capacity(points.len());
    for &point in points {
        if data.last() != Some(&point) {
            data.push(point);
        }
        index.push(data.len() - 1);
    }
    if data.len() < 2 {
        return Err(Fault::Degenerate);
    }
    let parameters = parameter_values(&data, parameterization)?;
    let stable = if increasing(&parameters) {
        parameters.clone()
    } else {
        spread_parameters(&data, parameterization)
    };
    let fit = search_within(&data, &parameters, &stable, degree, tolerance, most)?;
    let parameters = index.iter().map(|&i| fit.parameters[i]).collect();
    Ok(ToleranceFit { parameters, ..fit })
}

fn increasing(parameters: &[f64]) -> bool {
    parameters.windows(2).all(|pair| pair[0] < pair[1])
}

/// The parameters of [`parameter_values`] for the rotated retry, where
/// SMLib's leave two points on one parameter. SMLib writes no interior
/// parameter when the data polygon is shorter than `NL_PTOL`, so a tiny set
/// of distinct points gets its chord shares here however short it is, and
/// equal parameters left by rounding fall back to uniform ones.
fn spread_parameters(points: &[Vector3], parameterization: Parameterization) -> Vec<f64> {
    let n = points.len() - 1;
    let uniform = || (0..=n).map(|i| i as f64 / n as f64).collect::<Vec<_>>();
    if parameterization == Parameterization::Uniform {
        return uniform();
    }
    let gaps: Vec<f64> = points
        .windows(2)
        .map(|pair| {
            let gap = distance(pair[0], pair[1]);
            if parameterization == Parameterization::Centripetal {
                gap.sqrt()
            } else {
                gap
            }
        })
        .collect();
    let sum: f64 = gaps.iter().sum();
    let mut u = vec![0.0; n + 1];
    u[n] = 1.0;
    for i in 1..n {
        u[i] = u[i - 1] + gaps[i - 1] / sum;
    }
    if sum > 0.0 && increasing(&u) {
        u
    } else {
        uniform()
    }
}

/// [`approximate_within`] with the data parameter of each point given rather
/// than computed from the points, for a curve that must follow another
/// curve's parameter, such as the u/v curve of an edge at the edge's own
/// parameter. The parameters must be finite and strictly increasing; the
/// curve's domain runs from the first to the last. Points are not merged, so
/// a curve can stand still over an interval.
///
/// Refuses (`Fault::InvalidInput`) what [`approximate_within`] refuses, and
/// a parameter count other than the point count, a parameter that is not
/// finite and parameters that do not strictly increase; refuses
/// (`Fault::Degenerate`) fewer than two points.
pub fn approximate_within_at(
    points: &[Vector3],
    parameters: &[f64],
    degree: usize,
    tolerance: f64,
    most: usize,
) -> Result<ToleranceFit, Fault> {
    if points.is_empty()
        || points.len() != parameters.len()
        || !(tolerance.is_finite() && tolerance > 0.0)
        || !(1..=MAX_DEGREE).contains(&degree)
        || points
            .iter()
            .any(|point| !(point.x.is_finite() && point.y.is_finite() && point.z.is_finite()))
        || parameters.iter().any(|t| !t.is_finite())
        || parameters.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(Fault::InvalidInput);
    }
    if points.len() < 2 {
        return Err(Fault::Degenerate);
    }
    search_within(points, parameters, parameters, degree, tolerance, most)
}

/// How a count's least-squares system is solved.
#[derive(Clone, Copy)]
enum Solver {
    /// SMLib's banded normal equations ([`approximate_derivatives`]).
    Normal,
    /// Givens rotations of the basis rows ([`rotated_least_squares`]).
    Rotated,
}

/// The count search of [`approximate_within`] over `data`: first with
/// SMLib's normal equations at `parameters`, then, when no count within
/// `most` meets the tolerance, with rotations at `stable`, at the degree
/// asked for and then at each lower degree in turn.
fn search_within(
    data: &[Vector3],
    parameters: &[f64],
    stable: &[f64],
    degree: usize,
    tolerance: f64,
    most: usize,
) -> Result<ToleranceFit, Fault> {
    let p = degree.min(data.len() - 1);
    if most < p + 1 {
        return Err(Fault::InvalidInput);
    }
    let cap = most.min(data.len());
    let mut fits = 0;
    let mut best: Option<ToleranceFit> = None;
    let tries = std::iter::once((Solver::Normal, parameters, p))
        .chain((1..=p).rev().map(|q| (Solver::Rotated, stable, q)));
    for (solver, at, q) in tries {
        if let Some(within) =
            count_search(data, at, q, tolerance, cap, solver, &mut fits, &mut best)
        {
            return Ok(ToleranceFit { fits, ..within });
        }
    }
    let best = best.ok_or(Fault::Degenerate)?;
    Ok(ToleranceFit { fits, ..best })
}

/// One solver's count search: it doubles the count from `p + 1` until a
/// fit is within the tolerance, then halves the gap between the largest
/// count that failed and the smallest that passed. `best` keeps the fit
/// with the smallest bound seen.
#[allow(clippy::too_many_arguments)]
fn count_search(
    data: &[Vector3],
    parameters: &[f64],
    p: usize,
    tolerance: f64,
    cap: usize,
    solver: Solver,
    fits: &mut usize,
    best: &mut Option<ToleranceFit>,
) -> Option<ToleranceFit> {
    let mut fit = |count: usize| -> Option<ToleranceFit> {
        *fits += 1;
        let (knots, controls) = match solver {
            Solver::Normal => {
                approximate_derivatives(data, &[], &[], count as i64 - 1, p, parameters).ok()?
            }
            Solver::Rotated => rotated_least_squares(data, count - 1, p, parameters).ok()?,
        };
        let curve = constructed(p, knots, unweighted(controls, 3)).ok()?;
        let bound = point_bound(&curve, parameters, data).ok()?;
        Some(ToleranceFit {
            curve,
            bound,
            parameters: parameters.to_vec(),
            fits: 0,
        })
    };
    let mut failed = p;
    let mut count = p + 1;
    let mut passed = None;
    loop {
        catallax_numbers::tick();
        let candidate = fit(count);
        if let Some(candidate) = &candidate
            && best.as_ref().is_none_or(|old| candidate.bound < old.bound)
        {
            *best = Some(candidate.clone());
        }
        match candidate {
            Some(candidate) if candidate.bound <= tolerance => {
                passed = Some((count, candidate));
                break;
            }
            _ => failed = count,
        }
        if count == cap {
            break;
        }
        count = (2 * count).min(cap);
    }
    let (mut count, mut within) = passed?;
    while count - failed > 1 {
        catallax_numbers::tick();
        let middle = failed + (count - failed) / 2;
        match fit(middle) {
            Some(candidate) if candidate.bound <= tolerance => {
                count = middle;
                within = candidate;
            }
            _ => failed = middle,
        }
    }
    Some(within)
}

/// The tangents and higher derivatives after [`fair_blend_curve_derivatives`].
#[derive(Clone, Debug, PartialEq)]
pub struct FairedDerivatives {
    /// The two end tangents, scaled.
    pub tangents: [Vector3; 2],
    /// The higher-order derivatives, scaled when there are two or four.
    pub higher: Vec<Vector3>,
}

/// `smgu_LinePlaneIntersect`: the parameter at which `start + t * direction`
/// meets the plane through `plane_point` with normal `normal`.
fn line_plane_intersect(
    start: Vector3,
    direction: Vector3,
    plane_point: Vector3,
    normal: Vector3,
) -> Result<f64, Fault> {
    // `ZERO_VEC_ER`: a NaN length refuses too.
    for vector in [direction, normal] {
        let squared = vector.length_squared();
        if squared.is_nan() || squared < EFF_ZERO_SQ {
            return Err(Fault::InvalidInput);
        }
    }
    let plane_d = -normal.dot(plane_point);
    let tolerance = EFF_ZERO * direction.max_dimension() + EFF_ZERO_SQ;
    let denominator = direction.dot(normal);
    if denominator.abs() < tolerance {
        return Err(Fault::Degenerate);
    }
    Ok(-(plane_d + start.dot(normal)) / denominator)
}

/// `SmBSplineCurve::FairBlendCurveDerivatives`: scales the end tangents of a
/// blend between two points so the curve's control polygon is evenly spaced,
/// optionally keeping it free of inflections, and scales `higher` to match.
pub fn fair_blend_curve_derivatives(
    points: [Vector3; 2],
    tangents: [Vector3; 2],
    higher: &[Vector3],
    prevent_inflection: bool,
) -> Result<FairedDerivatives, Fault> {
    let (mut scale1, mut scale2) = (1.0, 1.0);
    let a = points[1] - points[0];
    let mut v1 = -tangents[1];
    v1.unitize()?;
    let mut v0 = tangents[0];
    v0.unitize()?;
    let b = v1 - v0;
    let coefficients = [a.dot(a), 2.0 * a.dot(b), b.dot(b) - 1.0];
    let (count, roots) = solve_quadratic(coefficients, EFF_ZERO);
    let mut t = 0.0;
    if count == 1 {
        t = 3.0 * roots[0];
    }
    if count == 2 {
        t = if roots[0] < 0.0 {
            3.0 * roots[1]
        } else if roots[1] < 0.0 {
            3.0 * roots[0]
        } else {
            3.0 * if roots[0] < roots[1] {
                roots[0]
            } else {
                roots[1]
            }
        };
    }
    if t > 0.0 {
        scale1 = t / tangents[0].length();
        scale2 = t / tangents[1].length();
    }
    if prevent_inflection {
        let z = tangents[0].cross(tangents[1]);
        let mut normal1 = z.cross(tangents[1]);
        let mut offset = points[0] - points[1];
        normal1.unitize()?;
        offset.unitize()?;
        let dot1 = offset.dot(normal1);
        let control1 = points[0] + tangents[0] * scale1 / 3.0;
        let line1 = control1 - points[0];
        let to_second = control1 - points[1];
        let dot2 = to_second.dot(normal1);
        let (mut t1, mut t2) = (1.0, 1.0);
        if dot1 * dot2 < 0.0 {
            t1 = line_plane_intersect(points[0], line1, points[1], normal1)?;
            if t1 < 0.03 {
                t1 = 1.0;
            }
        }
        let mut normal2 = z.cross(tangents[0]);
        normal2.unitize()?;
        offset = -offset;
        let dot3 = offset.dot(normal2);
        let control2 = points[1] - tangents[1] * scale2 / 3.0;
        let to_first = control2 - points[0];
        let dot4 = to_first.dot(normal2);
        let line2 = control2 - points[1];
        if dot3 * dot4 < 0.0 {
            t2 = line_plane_intersect(points[1], line2, points[0], normal2)?;
            if t2 < 0.03 {
                t2 = 1.0;
            }
        }
        t = if t1 < t2 { t1 } else { t2 };
        scale1 *= t;
        scale2 *= t;
    }
    let scaled = [tangents[0] * scale1, tangents[1] * scale2];
    let mut higher = higher.to_vec();
    if higher.len() == 2 {
        higher[0] = higher[0] * scale1 * scale1;
        higher[1] = higher[1] * scale2 * scale2;
    }
    if higher.len() == 4 {
        higher[0] = higher[0] * scale1 * scale1;
        higher[1] = higher[1] * scale2 * scale2;
        higher[2] = higher[2] * scale1 * scale1 * scale1;
        higher[3] = higher[3] * scale2 * scale2 * scale2;
    }
    Ok(FairedDerivatives {
        tangents: scaled,
        higher,
    })
}
