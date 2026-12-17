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
            *x = x.clamp(lo, hi);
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
