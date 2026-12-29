//! Curves and surfaces of several pieces as one spline.
//!
//! A file can join curves, or lay patches side by side, and the model has no such
//! kind. They are fitted once with cubics, and whoever stores one adds the error
//! of the fit to the tolerance of what lies on it.

use super::super::edit::fitted;
use super::super::edit::geom::{Patch as Fit, Spline};
use super::*;

/// A closed range cut into parts.
fn even([low, high]: [f64; 2], parts: usize) -> Vec<f64> {
    (0..=parts)
        .map(|k| low + (high - low) * k as f64 / parts as f64)
        .collect()
}

impl PlainCurve {
    /// Where the curve may change its law, over all that it has.
    fn breaks(&self) -> Option<Vec<f64>> {
        Some(match &self.form {
            CurveForm::Spline(strand) => {
                let [low, high] = strand.domain();
                let mut out = vec![low];
                out.extend(strand.breaks());
                out.push(high);
                out
            }
            CurveForm::Conic(_, Conic::Ellipse(_)) => {
                even([0.0, std::f64::consts::TAU / self.rate], 8)
            }
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.breaks()?,
            CurveForm::Pieces(parts) => {
                let mut out = vec![0.0];
                for (curve, on) in parts {
                    let [low, high] = on.span();
                    let turn = curve.period();
                    let mut own: Vec<f64> = match curve.breaks() {
                        Some(own) => (-1..=1)
                            .flat_map(|k| {
                                let shift = turn.map_or(0.0, |turn| f64::from(k) * turn);
                                own.iter().map(move |t| t + shift).collect::<Vec<_>>()
                            })
                            .filter(|t| *t > low && *t < high)
                            .collect(),
                        None => Vec::new(),
                    };
                    own.push(on.run[1]);
                    out.extend(own.into_iter().map(|t| on.whole(t)));
                }
                out.sort_by(f64::total_cmp);
                let width = out[out.len() - 1];
                out.dedup_by(|b, a| *b - *a <= 1e-12 * width);
                out
            }
            CurveForm::Line(..) | CurveForm::Conic(..) => {
                return None;
            }
        })
    }

    /// The curve as one spline at the reader's parameter. `None` where it has no
    /// ends or cannot be followed closely enough.
    pub(in crate::tolerant) fn fitted(&self, meter: &mut Meter) -> Option<Spline<3>> {
        fitted::curve(self.breaks()?, &mut |t| {
            let [p, d, ..] = self.evaluate(t, meter);
            [p, d]
        })
    }
}

impl PlainSurface {
    /// The surface as one patch at the reader's parameters.
    pub(in crate::tolerant) fn fitted(&self, meter: &mut Meter) -> Option<Fit> {
        let [us, vs] = self.limits();
        let cells = [us?, vs?].map(|ends| even(ends, ((ends[1] - ends[0]) as usize).max(1)));
        fitted::surface(cells, &mut |uv| self.evaluate(uv, meter)[0])
    }
}
