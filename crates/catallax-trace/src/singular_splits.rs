// SPDX-FileCopyrightText: Copyright (c) 2026 NVIDIA CORPORATION & AFFILIATES.
// SPDX-FileCopyrightText: Copyright (c) 2026 The solidcore contributors
// SPDX-License-Identifier: Apache-2.0
// Modified for Catallax: written for the curves and surfaces of `spline.rs`;
// a failed evaluation or split skips that split and never fails the
// intersection. Only the fork's split is carried: the pieces end where the
// traced curve passes the singular point and keep the curve's deviation.
// solidcore's later changes (the pieces moved onto a solved singular point,
// turned onto their branches and proved inside their domains) are not.
// Adapted from solidcore
// `crates/solidcore-kernel/src/intersect/surface_intersector/singular_splits.rs`
// (`split_curves_at_singular_points`, `singular_sine`), a Rust port of the
// SolidCraft SMLib fork's `sm_SplitCurvesAtSingularPoints` and
// `sm_SingularSine` in `SmSurfaceIntersector.cpp` (tangency-labs/smlib
// 3c9d1d3, fix WR-77). The pinned SMLib has no such split.
//! Splits traced crossing curves where they pass through a singular point
//! of the intersection (fix WR-77).
//!
//! `ComputeSingularityPoint` runs on start points only, so the marcher
//! steps straight through a point where two branches cross. Here
//! `s(t) = |n1 x n2|`, the sine of the angle between the unit surface
//! normals along the curve, is sampled eight times per knot span. Each
//! sharp local minimum is refined by golden section, and the curve and its
//! two parameter curves are split there when the normals are parallel to
//! numerical precision, the angle rises again on both sides and the point
//! is away from both ends.
//!
//! The split reads the angle between the normals. It chooses no point by
//! a distance threshold: the pieces are parts of the traced curve.

use crate::scalar::EFF_ZERO;
use crate::spline::{BSplineCurve, BSplineSurface, unique_knots};
use crate::surface_curves::{CurveKind, IntersectionCurve};
use crate::surface_eval::evaluate_normal;
use crate::vector::Vector2;

/// The samples of `s(t)` on each knot span.
const SAMPLES_PER_SPAN: usize = 8;

/// `sm_SingularSine`: `|n1 x n2|` at the parameter `t` the three curves
/// share. `None` when an evaluation fails or a normal is shorter than
/// `SM_EFF_ZERO`.
fn singular_sine(
    surfaces: [&BSplineSurface; 2],
    uv_curves: [&BSplineCurve; 2],
    t: f64,
) -> Option<f64> {
    let normal = |s: usize| {
        let p = uv_curves[s].evaluate_point(t).ok()?;
        let n = evaluate_normal(surfaces[s], Vector2::new(p.x, p.y), [true, true]);
        let length = n.length();
        (length >= EFF_ZERO).then_some((n, length))
    };
    let (n1, l1) = normal(0)?;
    let (n2, l2) = normal(1)?;
    Some(n1.cross(n2).length() / (l1 * l2))
}

/// The parameters where `curve` passes a singular point, in order.
fn singular_parameters(
    surfaces: [&BSplineSurface; 2],
    curve: &BSplineCurve,
    uv_curves: [&BSplineCurve; 2],
    tolerance: f64,
) -> Vec<f64> {
    let golden = 0.5 * (5.0_f64.sqrt() - 1.0);
    let sine = |t: f64| singular_sine(surfaces, uv_curves, t);
    let knots: Vec<f64> = unique_knots(curve.knots(), None)
        .into_iter()
        .map(|(knot, _)| knot)
        .collect();
    if knots.len() < 2 {
        return Vec::new();
    }
    let mut ts = Vec::new();
    for span in knots.windows(2) {
        for j in 0..SAMPLES_PER_SPAN {
            ts.push(span[0] + (span[1] - span[0]) * (j as f64) / (SAMPLES_PER_SPAN as f64));
        }
    }
    ts.push(knots[knots.len() - 1]);
    let sines: Vec<Option<f64>> = ts.iter().map(|&t| sine(t)).collect();
    let (Ok(start), Ok(end)) = (
        curve.evaluate_point(ts[0]),
        curve.evaluate_point(ts[ts.len() - 1]),
    ) else {
        return Vec::new();
    };
    let rise = |range: std::ops::Range<usize>| {
        sines[range]
            .iter()
            .flatten()
            .fold(0.0_f64, |most, &s| if s > most { s } else { most })
    };
    let mut splits = Vec::new();
    // The sample of the previous split, or the curve's start.
    let mut last_split = 0;
    for k in 1..sines.len().saturating_sub(1) {
        let (Some(before), Some(here), Some(after)) = (sines[k - 1], sines[k], sines[k + 1]) else {
            continue;
        };
        if !(here <= before && here < after) {
            continue;
        }
        let (mut a, mut b) = (ts[k - 1], ts[k + 1]);
        let mut c = b - golden * (b - a);
        let mut d = a + golden * (b - a);
        let (Some(mut fc), Some(mut fd)) = (sine(c), sine(d)) else {
            continue;
        };
        let mut failed = false;
        let mut steps = 0;
        while steps < 80 && b - a > EFF_ZERO * (1.0 + a.abs()) {
            catallax_numbers::tick();
            let next = if fc < fd {
                b = d;
                d = c;
                fd = fc;
                c = b - golden * (b - a);
                sine(c).map(|value| fc = value)
            } else {
                a = c;
                c = d;
                fc = fd;
                d = a + golden * (b - a);
                sine(d).map(|value| fd = value)
            };
            if next.is_none() {
                failed = true;
                break;
            }
            steps += 1;
        }
        if failed {
            continue;
        }
        let t = 0.5 * (a + b);
        let (Some(least), Ok(point)) = (sine(t), curve.evaluate_point(t)) else {
            continue;
        };
        // Parallel to numerical precision, a true crossing on both sides,
        // away from the curve's ends.
        if least < 1.0e-6
            && rise(last_split..k) > 1.0e-3
            && rise(k + 1..sines.len()) > 1.0e-3
            && point.distance(start) > 10.0 * tolerance
            && point.distance(end) > 10.0 * tolerance
        {
            splits.push(t);
            last_split = k;
        }
    }
    splits
}

/// `sm_SplitCurvesAtSingularPoints`: splits every crossing or near-tangent
/// curve, with its two parameter curves, at the singular points it passes
/// through. The leading part stays in place and each tail is appended with
/// the curve's kind and deviation. A curve one of whose three splits fails
/// is left whole.
pub(crate) fn split_curves_at_singular_points(
    surfaces: [&BSplineSurface; 2],
    tolerance: f64,
    curves: &mut Vec<IntersectionCurve>,
) {
    for index in 0..curves.len() {
        let entry = &curves[index];
        if !matches!(entry.kind, CurveKind::Crossing | CurveKind::NearTangent)
            || entry.curve.is_degenerate(EFF_ZERO)
        {
            continue;
        }
        let [Some(uv1), Some(uv2)] = &entry.uv_curves else {
            continue;
        };
        let splits = singular_parameters(surfaces, &entry.curve, [uv1, uv2], tolerance);
        // From the last parameter down: the curve keeps the leading part,
        // each new curve is a tail.
        let mut lead = entry.clone();
        let mut tails = Vec::new();
        let mut whole = true;
        for &split in splits.iter().rev() {
            let [Some(uv1), Some(uv2)] = &lead.uv_curves else {
                whole = false;
                break;
            };
            let (Ok([head, tail]), Ok([head1, tail1]), Ok([head2, tail2])) =
                (lead.curve.split(split), uv1.split(split), uv2.split(split))
            else {
                whole = false;
                break;
            };
            tails.push(IntersectionCurve {
                curve: tail,
                uv_curves: [Some(tail1), Some(tail2)],
                kind: lead.kind,
                deviation: lead.deviation,
            });
            lead.curve = head;
            lead.uv_curves = [Some(head1), Some(head2)];
        }
        if whole && !tails.is_empty() {
            curves[index] = lead;
            curves.extend(tails);
        }
    }
}
