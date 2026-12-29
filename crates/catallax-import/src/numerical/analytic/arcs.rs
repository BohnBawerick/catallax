//! The u/v curve of an elliptic arc on a cylinder, such as the mitre where two
//! rounds meet.
//!
//! Points of the arc are dropped onto the cylinder in binary64 and fitted by
//! least squares at the arc's own parameter. Binary64 only proposes: admission
//! measures every edge use, end and loop again under the stated tolerance.

use catallax_numbers::Ball;
use catallax_shapes::{BSplineCurve, Point3};
use catallax_topology::numerical::{CopyTag, NumericalNativeTrim};
use catallax_trace::curve_fit::approximate_within_at;
use catallax_trace::spline::BSplineCurve as Curve64;
use catallax_trace::vector::Vector3;

use super::*;

/// Densities tried for a u/v curve, as multiples of the first sampling.
const DENSITIES: [usize; 4] = [1, 2, 4, 8];
/// The farthest an edge sample may lie from its face's carrier, as a share of
/// the admission tolerance. A farther one cannot pass admission.
const DROP_SHARE: i64 = 1;
/// A u/v curve must reproduce its edge within this share of the tolerance
/// between the samples it was fitted to.
const FIT_SHARE: i64 = 16;
/// u/v fit tolerances tried, loosest first, as shares of the domain's width.
const UV_SHARES: [f64; 4] = [1e-5, 1e-7, 1e-9, 1e-11];
const CURVE_SAMPLES: usize = 16;

fn refused(face: &crate::Face, detail: impl Into<String>) -> ImportError {
    Refusal::new(
        "import.numerical-spline-family",
        format!("{}: {}", face.name, detail.into()),
    )
    .into()
}

fn f64_of(q: &Rational) -> f64 {
    q.to_f64_nearest()
}

fn exact(value: f64) -> Result<Rational, ImportError> {
    Rational::from_f64_exact(value)
        .ok_or_else(|| unsupported("a fitted spline value is not finite"))
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// Where `curve` is at `t`, in binary64.
fn edge_point(curve: &Curve, t: f64, dec: &mut Decider) -> Result<[f64; 3], ImportError> {
    let at = Ball::from_rational(&exact(t)?, BITS);
    let p = curve
        .evaluate(&at, dec)?
        .ok_or_else(|| unsupported("an elliptic arc has no evaluator"))?;
    Ok(p.each_ref().map(|q| q.mid().to_f64_nearest()))
}

/// The arc's sample parameters over `[lo, hi]`, ascending, `density` times the
/// first sampling.
fn samples([lo, hi]: [f64; 2], density: usize) -> Vec<f64> {
    let count = CURVE_SAMPLES * density;
    let mut ts = vec![lo];
    for i in 1..=count {
        let t = if i == count {
            hi
        } else {
            lo + (hi - lo) * (i as f64 / count as f64)
        };
        if t > *ts.last().unwrap() {
            ts.push(t);
        }
    }
    ts
}

/// The binary64 chart of an analytic cylinder: u is the angle from the
/// reference direction and v the height along the axis, as the kernel's
/// cylinder has them. It proposes the u/v curve of an elliptic arc on a
/// cylindrical face. Admission measures the use again.
pub(super) struct CylinderChart {
    origin: [f64; 3],
    axes: [[f64; 3]; 3],
    radius: f64,
}

impl CylinderChart {
    pub(super) fn new(frame: &crate::Placement, radius: &Rational) -> Result<Self, ImportError> {
        let unit = |v: [f64; 3]| {
            let length = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
            (length.is_finite() && length > 0.0)
                .then(|| v.map(|x| x / length))
                .ok_or_else(|| unsupported("a cylinder frame has no binary64 form"))
        };
        let z = unit(frame.axis.each_ref().map(f64_of))?;
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let y = unit(cross(z, frame.ref_dir.each_ref().map(f64_of)))?;
        let x = cross(y, z);
        Ok(Self {
            origin: frame.origin.each_ref().map(f64_of),
            axes: [x, y, z],
            radius: f64_of(radius),
        })
    }

    /// The angle in (-pi, pi], the height and the distance from the wall.
    fn drop(&self, point: [f64; 3]) -> ([f64; 2], f64) {
        let [x, y, z] = self.axes.map(|axis| {
            (0..3)
                .map(|i| (point[i] - self.origin[i]) * axis[i])
                .sum::<f64>()
        });
        ([y.atan2(x), z], (x.hypot(y) - self.radius).abs())
    }

    fn point(&self, [u, v]: [f64; 2]) -> [f64; 3] {
        let [x, y, z] = &self.axes;
        let (sin, cos) = u.sin_cos();
        std::array::from_fn(|i| self.origin[i] + self.radius * (cos * x[i] + sin * y[i]) + v * z[i])
    }

    /// The u/v curve of one use of an elliptic arc, at the edge's own
    /// parameter, and its u/v ends in traversal order.
    ///
    /// The declared points are those of the use's two vertices in traversal
    /// order, the first already on the branch of the use before it. The
    /// curve starts there and follows the edge round the cylinder; the
    /// second point is moved by whole turns onto the branch the edge
    /// arrives on. Both are the curve's end controls exactly, so the face's
    /// u/v loop closes.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn trim(
        &self,
        face: &crate::Face,
        boundary: usize,
        use_index: usize,
        edge: &n::NumericalEdge,
        declared: [[Rational; 2]; 2],
        sense: Sense,
        options: &n::NumericalOptions,
        native: &mut Vec<NumericalNativeTrim>,
        dec: &mut Decider,
    ) -> Result<[[Rational; 2]; 2], ImportError> {
        use std::f64::consts::TAU;

        let mut interval = edge.parameters.clone();
        interval.sort();
        let first = if sense == Sense::Same {
            &edge.parameters[0]
        } else {
            &edge.parameters[1]
        };
        let ascending = first == &interval[0];
        let range = interval.each_ref().map(f64_of);
        let tolerance = f64_of(&options.tolerance_mm);
        let drop_limit = tolerance / DROP_SHARE as f64;
        let fit_limit = tolerance / FIT_SHARE as f64;
        let [start, end] = declared.each_ref().map(|uv| uv.each_ref().map(f64_of));
        let mut failure = "no u/v curve was fitted".to_owned();
        for density in DENSITIES {
            let ts = samples(range, density);
            dec.charge_work(ts.len() as u64)?;
            // The use's samples from its first vertex to its second, each
            // angle on the branch of the one before.
            let last = ts.len() - 1;
            let mut uvs = vec![[0.0; 2]; ts.len()];
            let mut previous = start[0];
            let mut end_gap = 0.0f64;
            for step in 0..ts.len() {
                let at = if ascending { step } else { last - step };
                let p = edge_point(&edge.curve, ts[at], dec)?;
                let (mut uv, gap) = self.drop(p);
                if step == 0 || step == last {
                    // The edge's own end may drop beside its vertex's point.
                    let vertex = if step == 0 { start } else { end };
                    end_gap = end_gap.max(distance(self.point(uv), self.point(vertex)));
                    uv = vertex;
                } else if gap > drop_limit {
                    return Err(refused(
                        face,
                        format!("edge {} lies {gap:e} mm from the cylinder", edge.key),
                    ));
                }
                uv[0] += TAU * ((previous - uv[0]) / TAU).round();
                previous = uv[0];
                uvs[at] = uv;
            }
            let arrived = if ascending { uvs[last] } else { uvs[0] };
            let turns = ((arrived[0] - end[0]) / TAU).round();
            if edge.vertices[0] == edge.vertices[1] && turns != 0.0 {
                return Err(refused(
                    face,
                    format!(
                        "closed edge {} winds round the cylinder and needs a paired seam",
                        edge.key
                    ),
                ));
            }
            let scale = uvs
                .iter()
                .flat_map(|uv| [(uv[0] - start[0]).abs(), (uv[1] - start[1]).abs()])
                .fold(TAU, f64::max);
            let data: Vec<Vector3> = uvs
                .iter()
                .map(|uv| Vector3::new(uv[0], uv[1], 0.0))
                .collect();
            let mut chosen = None;
            for share in UV_SHARES {
                let Ok(fit) = approximate_within_at(&data, &ts, 3, share * scale, ts.len()) else {
                    continue;
                };
                let mut worst = 0.0f64;
                for pair in ts.windows(2) {
                    let t = 0.5 * (pair[0] + pair[1]);
                    let uv = fit
                        .curve
                        .evaluate_point(t)
                        .map_err(|_| unsupported("a u/v fit does not evaluate"))?;
                    let on_edge = edge_point(&edge.curve, t, dec)?;
                    let (dropped, _) = self.drop(on_edge);
                    worst = worst.max(distance(self.point([uv.x, uv.y]), self.point(dropped)));
                }
                if worst <= fit_limit + end_gap {
                    chosen = Some(fit);
                    break;
                }
                failure = format!("edge {}: the u/v fit is {worst:e} mm off", edge.key);
            }
            let Some(fit) = chosen else {
                continue;
            };
            let mut arrival = declared[1].clone();
            if turns != 0.0 {
                arrival[0] = &arrival[0] + &(&turn() * &exact(turns)?);
            }
            let ends = if ascending {
                [declared[0].clone(), arrival.clone()]
            } else {
                [arrival.clone(), declared[0].clone()]
            };
            native.push(NumericalNativeTrim {
                face: face.name.clone(),
                boundary,
                use_index,
                edge: edge.key.clone(),
                curve: exact_uv_between(&fit.curve, &interval, ends, dec)?,
                tag: CopyTag::FittedCylinder,
            });
            return Ok([declared[0].clone(), arrival]);
        }
        Err(refused(face, failure))
    }
}

/// The exact u/v curve of a binary64 fit over an edge's parameter interval:
/// its end knots are the edge's exact end parameters, its end controls are
/// the given u/v ends, and its weights are one.
fn exact_uv_between(
    fit: &Curve64,
    interval: &[Rational; 2],
    ends: [[Rational; 2]; 2],
    dec: &mut Decider,
) -> Result<BSplineCurve, ImportError> {
    let degree = fit.degree();
    let knots = fit.knots();
    let count = knots.len();
    let mut exact_knots = Vec::with_capacity(count);
    for (i, knot) in knots.iter().enumerate() {
        exact_knots.push(if i <= degree {
            interval[0].clone()
        } else if i >= count - degree - 1 {
            interval[1].clone()
        } else {
            let value = exact(*knot)?;
            if value <= interval[0] || value >= interval[1] {
                return Err(unsupported("a u/v fit's knots leave its edge"));
            }
            value
        });
    }
    let controls = fit.control_points();
    let last = controls.len() - 1;
    let [low, high] = ends;
    let mut ends = [Some(low), Some(high)];
    let mut points = Vec::with_capacity(controls.len());
    for (i, control) in controls.iter().enumerate() {
        let [u, v] = match i {
            0 => ends[0].take().expect("one first control"),
            i if i == last => ends[1].take().expect("one last control"),
            _ => {
                let p = control.euclidean();
                [exact(p.x)?, exact(p.y)?]
            }
        };
        points.push(Point3::new(u.into(), v.into(), Rational::zero().into()));
    }
    let weights = vec![Real::one(); points.len()];
    Ok(BSplineCurve::new(
        degree,
        exact_knots,
        points,
        weights,
        dec,
    )?)
}
