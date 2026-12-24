//! Fit a missing face copy in the native curve parameter. Do not replace a
//! file pcurve, or publish a fit that missed the edge's measured allowance.
use super::*;
use crate::tolerant::admission::ReparametrisedTrace;
use crate::tolerant::native::Binary64Carrier;

type Station = (f64, [f64; 2]);

struct Fit {
    curve: Binary64Carrier,
    surface: Binary64Carrier,
    curve_work: u64,
    surface_work: u64,
    limits: [[f64; 2]; 2],
    tolerance: f64,
    check: SampledCheck,
    trace: ReparametrisedTrace,
}

impl Fit {
    fn inside(&self, mut uv: [f64; 2]) -> [f64; 2] {
        for (x, [lo, hi]) in uv.iter_mut().zip(self.limits) {
            *x = crate::geometry_source::rules::held(*x, [lo, hi]);
        }
        uv
    }

    // Refinement starts between two admitted stations, not on a global
    // projection grid. A singular or stalled step leaves the previous seed
    // for the independent correspondence check below.
    fn project(&self, t: f64, mut uv: [f64; 2], dec: &mut Decider) -> Result<[f64; 2], Error> {
        dec.charge_work(self.curve_work)?;
        let (point, _) = self.curve.evaluate([t, 0.]);
        let mut best = uv;
        let mut error = f64::INFINITY;
        for _ in 0..6 {
            dec.charge_work(self.surface_work)?;
            let (at, bound) = self.surface.evaluate(uv);
            let gap = distance(&at, &point) + bound;
            if !gap.is_finite() || gap >= error {
                break;
            }
            best = uv;
            error = gap;
            if gap <= self.tolerance * 0.01 {
                break;
            }
            let mut derivatives = [[0.; 3]; 2];
            for (axis, derivative) in derivatives.iter_mut().enumerate() {
                let mut nearby = uv;
                let step = 1e-7 * (1. + uv[axis].abs());
                nearby[axis] += if uv[axis] + step > self.limits[axis][1] {
                    -step
                } else {
                    step
                };
                nearby = self.inside(nearby);
                let h = nearby[axis] - uv[axis];
                if h == 0. {
                    continue;
                }
                dec.charge_work(self.surface_work)?;
                let (next, _) = self.surface.evaluate(nearby);
                *derivative = std::array::from_fn(|i| (next[i] - at[i]) / h);
            }
            let [u, v] = derivatives;
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let residual = std::array::from_fn(|i| point[i] - at[i]);
            let (uu, uv_dot, vv) = (dot(u, u), dot(u, v), dot(v, v));
            let det = uu * vv - uv_dot * uv_dot;
            if !det.is_finite() || det <= 1e-24 * (uu + vv).powi(2) {
                break;
            }
            let (du, dv) = (dot(u, residual), dot(v, residual));
            uv = self.inside([
                uv[0] + (vv * du - uv_dot * dv) / det,
                uv[1] + (uu * dv - uv_dot * du) / det,
            ]);
        }
        Ok(best)
    }

    // The parameter along which the surface collapses at uv, such as
    // longitude at a sphere's pole, if any.
    fn collapsed(&self, uv: [f64; 2], dec: &mut Decider) -> Result<Option<usize>, Error> {
        dec.charge_work(3 * self.surface_work)?;
        Ok(collapsed_axis(
            |uv| self.surface.evaluate(uv).0,
            self.limits,
            uv,
        ))
    }

    // At a closed spline boundary both limits can represent the vertex.
    // Only take the nearer branch if the endpoint check also accepts it.
    fn endpoint(&self, (t, mut uv): Station, neighbor: Station) -> Station {
        for (i, [lo, hi]) in self.limits.into_iter().enumerate() {
            if (uv[i] - neighbor.1[i]).abs() > (hi - lo) * 0.5 {
                let alternate = if uv[i] < neighbor.1[i] { hi } else { lo };
                if (alternate - neighbor.1[i]).abs() < (uv[i] - neighbor.1[i]).abs() {
                    uv[i] = alternate;
                }
            }
        }
        (t, uv)
    }

    fn span(
        &mut self,
        start: Station,
        end: Station,
        depth: u8,
        dec: &mut Decider,
    ) -> Result<bool, Error> {
        if self.trace.spans == 512 || depth == 12 {
            return Ok(false);
        }
        let (lo, a) = start;
        let (hi, d) = end;
        let at = |s: f64| lo + s * (hi - lo);
        let project = |s: f64, dec: &mut Decider| self.project(at(s), interpolate(a, d, s), dec);
        let b = project(1. / 3., dec)?;
        let c = project(2. / 3., dec)?;
        let p = self.inside(interior(a, b, c, d));
        let q = self.inside(interior(d, c, b, a));
        let mut maximum = 0_f64;
        for s in [0., 1. / 6., 0.5, 5. / 6., 1.] {
            let uv = cubic([a, p, q, d], s);
            dec.charge_work(self.curve_work + self.surface_work)?;
            let (sample, surface_error) = self.surface.evaluate(uv);
            let (point, curve_error) = self.curve.evaluate([at(s), 0.]);
            let gap = distance(&point, &sample) + curve_error + surface_error;
            self.check.samples += 1;
            if !gap.is_finite() {
                return Ok(false);
            }
            maximum = maximum.max(gap);
            if maximum > self.tolerance {
                let mid = at(0.5);
                if s <= 0. || s >= 1. || mid <= lo || mid >= hi {
                    return Ok(false);
                }
                let split = (mid, self.project(mid, interpolate(a, d, 0.5), dec)?);
                return Ok(self.span(start, split, depth + 1, dec)?
                    && self.span(split, end, depth + 1, dec)?);
            }
        }
        self.check.maximum_residual_mm = self.check.maximum_residual_mm.max(maximum);
        self.check.converged += 5;
        self.trace.controls.extend([p, q, d]);
        self.trace.knots.extend([hi; 3]);
        self.trace.spans += 1;
        Ok(true)
    }
}

impl Writer<'_> {
    pub(super) fn fitted(
        &mut self,
        builder: &mut Builder<'_>,
        edge: &crate::tolerant::TolerantEdge,
        original: u64,
        surface_id: u64,
        trim: &NativeTrim,
        dec: &mut Decider,
    ) -> Result<Option<u64>, Error> {
        let import = self.import;
        let (Some(curve), Some(surface)) = (
            import.native_curve(original),
            import.native_surface(surface_id),
        ) else {
            return Ok(None);
        };
        if builder
            .parsed
            .source_graph()
            .get(&surface_id)
            .is_some_and(|source| source.part("PLANE").is_some())
            || parameter_kind(builder, original, dec)?.is_none()
        {
            return Ok(None);
        }
        let forward = trim.samples[0].curve.parameters[0]
            < trim.samples.last().expect("finite trim").curve.parameters[0];
        let station = |i: usize| {
            let sample = &trim.samples[if forward {
                i
            } else {
                trim.samples.len() - 1 - i
            }];
            (sample.curve.parameters[0], sample.surface.parameters)
        };
        let (curve, surface) = match curve
            .binary64(dec)
            .and_then(|curve| Ok((curve, surface.binary64(dec)?)))
        {
            Ok(pair) => pair,
            Err(error) if crate::tolerant::native::control(&error) => return Err(error),
            Err(_) => return Ok(None),
        };
        let limits = std::array::from_fn(|i| {
            let [lo, hi] = surface.extent(i);
            [lo.unwrap_or(f64::NEG_INFINITY), hi.unwrap_or(f64::INFINITY)]
        });
        let residual = trim
            .samples
            .iter()
            .map(|sample| sample.residual_mm)
            .fold(0_f64, f64::max);
        let mut fit = Fit {
            curve_work: curve.work(),
            surface_work: surface.work(),
            limits,
            curve,
            surface,
            tolerance: edge.tolerance_mm().to_f64_nearest().min(residual + 1e-8),
            trace: ReparametrisedTrace {
                degree: 3,
                controls: Vec::new(),
                knots: Vec::new(),
                spans: 0,
            },
            check: SampledCheck {
                body: trim.body.clone(),
                scope: format!(
                    "{}:{}:{}:{}",
                    trim.face, edge.name, trim.boundary, trim.use_index
                ),
                check: "export.cubic-native-uv-sampled-correspondence",
                samples: 0,
                maximum_residual_mm: 0.,
                converged: 0,
            },
        };
        // A trace through a point where the surface collapses turns there in
        // UV and has no smooth copy. One that ends there takes the collapsed
        // parameter from its next station, or a reader's projection would not
        // meet it. Leave both to the reader.
        let stations: Vec<[f64; 2]> = (0..trim.samples.len()).map(|i| station(i).1).collect();
        if !clear_of_collapse(&stations, |uv| fit.collapsed(uv, dec))? {
            return Ok(None);
        }
        let mut a = fit.endpoint(station(0), station(1));
        fit.trace.controls.push(a.1);
        fit.trace.knots.extend([a.0; 4]);
        for i in 1..trim.samples.len() {
            let b = if i + 1 == trim.samples.len() {
                fit.endpoint(station(i), a)
            } else {
                station(i)
            };
            if b.0 <= a.0 {
                return Ok(None);
            }
            match fit.span(a, b, 0, dec) {
                Ok(true) => a = b,
                Err(error) if crate::tolerant::native::control(&error) => return Err(error),
                _ => return Ok(None),
            }
        }
        fit.trace.knots.push(station(trim.samples.len() - 1).0);
        let pcurve = self.reparametrised(builder, original, surface_id, trim, &fit.trace, dec)?;
        self.checks.push(fit.check);
        Ok(Some(pcurve))
    }
}

// The parameter along which a surface collapses at uv: the one whose
// derivative vanishes beside the other's, such as longitude at a sphere's pole.
fn collapsed_axis(
    evaluate: impl Fn([f64; 2]) -> [f64; 3],
    limits: [[f64; 2]; 2],
    uv: [f64; 2],
) -> Option<usize> {
    let at = evaluate(uv);
    let mut speeds = [0.; 2];
    for (axis, speed) in speeds.iter_mut().enumerate() {
        let step = 1e-7 * (1. + uv[axis].abs());
        let mut nearby = uv;
        nearby[axis] += if uv[axis] + step > limits[axis][1] {
            -step
        } else {
            step
        };
        nearby[axis] = crate::geometry_source::rules::held(nearby[axis], limits[axis]);
        let h = nearby[axis] - uv[axis];
        if h == 0. {
            return None;
        }
        *speed = distance(&evaluate(nearby), &at) / h.abs();
    }
    (0..2).find(|&axis| speeds[axis] <= 1e-6 * speeds[1 - axis])
}

// Whether a trace through these stations has a smooth copy that meets a
// reader's projection: no inner station where the surface collapses, and an
// end there whose collapsed parameter is its next station's.
fn clear_of_collapse(
    stations: &[[f64; 2]],
    mut collapsed: impl FnMut([f64; 2]) -> Result<Option<usize>, Error>,
) -> Result<bool, Error> {
    let count = stations.len();
    for (i, &uv) in stations.iter().enumerate() {
        let Some(axis) = collapsed(uv)? else {
            continue;
        };
        let next = match i {
            0 if count > 1 => stations[1],
            _ if i + 1 == count && count > 1 => stations[i - 1],
            _ => return Ok(false),
        };
        if (next[axis] - uv[axis]).abs() > 1e-9 * (1. + uv[axis].abs()) {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, PI, TAU};

    fn sphere([u, v]: [f64; 2]) -> [f64; 3] {
        [v.cos() * u.cos(), v.cos() * u.sin(), v.sin()]
    }

    // A horn torus: its tube passes through the axis at v = π.
    fn horn([u, v]: [f64; 2]) -> [f64; 3] {
        let r = 1. + v.cos();
        [r * u.cos(), r * u.sin(), v.sin()]
    }

    const LIMITS: [[f64; 2]; 2] = [[0., TAU], [-PI, PI]];

    #[test]
    fn longitude_collapses_at_a_pole_and_a_horn_point_only() {
        assert_eq!(collapsed_axis(sphere, LIMITS, [1., FRAC_PI_2]), Some(0));
        assert_eq!(collapsed_axis(sphere, LIMITS, [1., -FRAC_PI_2]), Some(0));
        assert_eq!(collapsed_axis(sphere, LIMITS, [1., 0.5]), None);
        assert_eq!(collapsed_axis(horn, LIMITS, [2., PI]), Some(0));
        assert_eq!(collapsed_axis(horn, LIMITS, [2., 1.]), None);
    }

    #[test]
    fn a_trace_through_a_pole_or_leaving_one_on_another_meridian_is_not_fitted() {
        let check = |stations: &[[f64; 2]]| {
            clear_of_collapse(stations, |uv| Ok(collapsed_axis(sphere, LIMITS, uv))).unwrap()
        };
        // A meridian from the north pole keeps its longitude there.
        assert!(check(&[[1., FRAC_PI_2], [1., 1.], [1., 0.5]]));
        // A great circle through the south pole turns there in UV.
        assert!(!check(&[[1., -1.], [1., -FRAC_PI_2], [1. + PI, -1.]]));
        // A trace that leaves the pole on another longitude than its end's.
        assert!(!check(&[[0.08, FRAC_PI_2], [PI, 1.], [PI, 0.5]]));
        // A parallel never meets a pole.
        assert!(check(&[[0., 0.5], [1., 0.5], [2., 0.5]]));
    }
}
