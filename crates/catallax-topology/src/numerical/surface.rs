//! Spline faces moved along their normals: the certified offset of one spline,
//! the fold test, and a whole skin of tangent faces.

use super::*;
use catallax_shapes::BSplineSurface;
use catallax_shapes::spline_tools::{RationalPoint, RationalSplineSurface};
use catallax_trace::spline as trace;

mod offset;
/// A whole skin of tangent faces moved to one side.
pub mod skin;
pub use offset::{
    CertifiedSplineOffset, OFFSET_MAY_FOLD, OffsetRegularity, certified_adaptive_offset,
    certified_global_offset, certified_offset, certify_offset_regularity,
};

fn failure(detail: impl Into<String>) -> Refusal {
    Refusal::new("surface-body.construction", detail)
}

fn reserve<T>(count: usize, dec: &mut Decider) -> Result<Vec<T>, Refusal> {
    dec.charge_work(u64::try_from(count).map_err(|_| failure("storage count overflows"))?)?;
    let mut out = Vec::new();
    out.try_reserve_exact(count)
        .map_err(|e| failure(e.to_string()))?;
    Ok(out)
}

fn product(a: usize, b: usize) -> Result<usize, Refusal> {
    a.checked_mul(b)
        .ok_or_else(|| failure("surface construction dimensions overflow"))
}

#[derive(Clone)]
struct OffsetInterval {
    source_span: usize,
    bounds: [Rational; 2],
}

/// The knot spans of `source` along `axis`, each cut into `divisions`.
fn offset_intervals(
    source: &RationalSplineSurface,
    axis: usize,
    divisions: usize,
    dec: &mut Decider,
) -> Result<Vec<OffsetInterval>, Refusal> {
    let knots = source.knots()[axis];
    let first = source.degrees()[axis];
    let last = source.control_count()[axis];
    dec.charge_work(((last - first) as u64).saturating_mul(2))?;
    let mut count = 0;
    for i in first..last {
        count += usize::from(!dec.exact_eq(&knots[i], &knots[i + 1])?);
    }
    let mut intervals = reserve(product(count, divisions)?, dec)?;
    for span in first..last {
        if dec.exact_eq(&knots[span], &knots[span + 1])? {
            continue;
        }
        for part in 0..divisions {
            intervals.push(OffsetInterval {
                source_span: span,
                bounds: [
                    offset::exact_parameter(&knots[span], &knots[span + 1], part, divisions, dec)?,
                    offset::exact_parameter(
                        &knots[span],
                        &knots[span + 1],
                        part + 1,
                        divisions,
                        dec,
                    )?,
                ],
            });
        }
    }
    Ok(intervals)
}

/// Clamped cubic knots, simple at every inner end of `intervals`.
fn offset_knots(intervals: &[OffsetInterval], dec: &mut Decider) -> Result<Vec<Rational>, Refusal> {
    let first = intervals
        .first()
        .ok_or_else(|| failure("source has no active knot span"))?;
    let count = intervals
        .len()
        .checked_add(7)
        .ok_or_else(|| failure("offset knot count overflows"))?;
    let mut knots = reserve(count, dec)?;
    for _ in 0..4 {
        knots.push(dec.exact_clone(&first.bounds[0])?);
    }
    for interval in &intervals[1..] {
        knots.push(dec.exact_clone(&interval.bounds[0])?);
    }
    let last = intervals.last().expect("active intervals exist");
    for _ in 0..4 {
        knots.push(dec.exact_clone(&last.bounds[1])?);
    }
    Ok(knots)
}
