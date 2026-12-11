//! Insert narrow strips at authored curvature breaks. Binary64 estimates
//! only choose candidate knots and jets; the fit still proves every cell.

use super::*;
use std::collections::BTreeSet;

pub(super) struct Plan {
    pub(super) axes: [Vec<OffsetInterval>; 2],
    pub(super) joins: [BTreeSet<Rational>; 2],
    pub(super) precut: bool,
}

fn cross_derivative(
    source: &trace::BSplineSurface,
    at: Vector2,
    axis: usize,
    left: bool,
    distance: f64,
) -> Result<Vector3, Refusal> {
    let mut sides = [false; 2];
    sides[axis] = left;
    let jet = evaluate_simple(source, at, 2, 2, sides, true)
        .map_err(|e| failure(format!("offset kink derivatives: {e:?}")))?;
    let [pu, pv, joint] = [jet[3], jet[1], jet[4]];
    let raw = pu.cross(pv);
    let derivative = if axis == 0 {
        jet[6].cross(pv) + pu.cross(joint)
    } else {
        joint.cross(pv) + pu.cross(jet[2])
    };
    let length = raw.length();
    if !length.is_finite() || length <= 0.0 {
        return Err(failure("offset kink normal is unresolved"));
    }
    let normal = raw / length;
    let delta = (derivative - normal * normal.dot(derivative)) / length;
    Ok([pu, pv][axis] + delta * distance)
}

fn jump(
    source: &trace::BSplineSurface,
    axis: usize,
    at: f64,
    transverse: &[OffsetInterval],
    distance: f64,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    let mut maximum = 0.0_f64;
    for span in transverse {
        let [lo, hi] = span.bounds.each_ref().map(Rational::to_f64_nearest);
        for t in [0.25, 0.5, 0.75] {
            dec.charge_work(512)?;
            let transverse = lo + t * (hi - lo);
            let uv = if axis == 0 {
                Vector2::new(at, transverse)
            } else {
                Vector2::new(transverse, at)
            };
            let left = cross_derivative(source, uv, axis, true, distance)?;
            let right = cross_derivative(source, uv, axis, false, distance)?;
            maximum = maximum.max((right - left).length());
        }
    }
    Ok(maximum)
}

fn cut(
    [lo, hi]: &[Rational; 2],
    offset: f64,
    from_left: bool,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let width = hi - lo;
    let ratio = width.to_f64_nearest() / offset;
    if !ratio.is_finite() || ratio <= 1.0 {
        return Ok(None);
    }
    let halvings = ratio.log2().ceil().clamp(1.0, 40.0) as i64;
    let strip = width / Rational::from_i64(1_i64 << halvings);
    let inner = &strip * &Rational::from_ratio(3, 4).unwrap();
    if from_left {
        decimal_between(&(lo + &inner), &(lo + &strip), dec).map(Some)
    } else {
        decimal_between(&(hi - &strip), &(hi - &inner), dec).map(Some)
    }
}

/// A cubic blending two jets that differ by J along a seam is off by
/// about (4/27) h J / 2 beside the averaged jet. Reserve half the target
/// for this part and leave the rest for the remaining fit error.
pub(super) fn plan(
    source: &trace::BSplineSurface,
    initial: &[Vec<OffsetInterval>; 2],
    distance: f64,
    target: f64,
    dec: &mut Decider,
) -> Result<Plan, Refusal> {
    let mut joins = [BTreeSet::new(), BTreeSet::new()];
    let mut axes = [Vec::new(), Vec::new()];
    let mut precut = false;
    for axis in 0..2 {
        let spans = &initial[axis];
        let mut widths = reserve(spans.len() + 1, dec)?;
        widths.push(f64::INFINITY);
        for pair in spans.windows(2) {
            let multiplicity = pair[1].source_span - pair[0].source_span;
            if multiplicity + 1 < source.degrees()[axis] {
                widths.push(f64::INFINITY);
                continue;
            }
            let knot = &pair[0].bounds[1];
            let jump = jump(
                source,
                axis,
                knot.to_f64_nearest(),
                &initial[1 - axis],
                distance,
                dec,
            )?;
            widths.push((27.0 / 4.0) * target / jump);
            joins[axis].insert(knot.clone());
        }
        widths.push(f64::INFINITY);
        let mut pieces = reserve(spans.len(), dec)?;
        for (i, span) in spans.iter().enumerate() {
            let [lo, hi] = &span.bounds;
            let left = cut(&span.bounds, widths[i], true, dec)?;
            let right = cut(&span.bounds, widths[i + 1], false, dec)?;
            let mut start = lo.clone();
            for cut in [left, right].into_iter().flatten() {
                if cut > start {
                    dec.charge_work(1)?;
                    pieces.push(OffsetInterval {
                        source_span: span.source_span,
                        bounds: [start, cut.clone()],
                    });
                    start = cut;
                    precut = true;
                }
            }
            pieces.push(OffsetInterval {
                source_span: span.source_span,
                bounds: [start, hi.clone()],
            });
        }
        axes[axis] = pieces;
    }
    Ok(Plan {
        axes,
        joins,
        precut,
    })
}
