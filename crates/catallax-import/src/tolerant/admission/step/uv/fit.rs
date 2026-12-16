//! Fit a missing face copy in the native curve parameter. Do not replace a
//! file pcurve, or publish a fit that missed the edge's measured allowance.
use super::*;
use crate::tolerant::admission::ReparametrisedTrace;
use crate::tolerant::native::{NativeCurve, NativeSurface};

type Station = (f64, [f64; 2]);

struct Fit<'a> {
    curve: &'a NativeCurve,
    surface: &'a NativeSurface,
    closed: bool,
    tolerance: f64,
    check: SampledCheck,
    trace: ReparametrisedTrace,
}

impl Fit<'_> {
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
        let project = |s: f64, dec: &mut Decider| {
            let location = self.curve.location(at(s))?;
            let target = self.curve.sample(location, dec)?;
            let seed = interpolate(a, d, s);
            let projection = self.surface.project_for_trim(
                target.point_mm,
                Some(self.surface.location(seed)?),
                self.closed,
                dec,
            )?;
            Ok::<_, Error>(
                self.surface
                    .align_parameters(projection.location.parameters, Some(seed)),
            )
        };
        let b = project(1. / 3., dec)?;
        let c = project(2. / 3., dec)?;
        let p = interior(a, b, c, d);
        let q = interior(d, c, b, a);
        let mut maximum = 0_f64;
        for s in [0., 1. / 6., 0.5, 5. / 6., 1.] {
            let uv = cubic([a, p, q, d], s);
            let sample = self.surface.sample(self.surface.location(uv)?, dec)?;
            let point = self.curve.sample(self.curve.location(at(s))?, dec)?;
            let gap = distance(&point.point_mm, &sample.point_mm)
                + point.uncertainty_mm
                + sample.uncertainty_mm;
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
                let split = (mid, project(0.5, dec)?);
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
        let (lo, first) = station(0);
        let residual = trim
            .samples
            .iter()
            .map(|sample| sample.residual_mm)
            .fold(0_f64, f64::max);
        let mut fit = Fit {
            curve,
            surface,
            closed: edge.vertices[0] == edge.vertices[1],
            tolerance: edge.tolerance_mm().to_f64_nearest().min(residual + 1e-8),
            trace: ReparametrisedTrace {
                degree: 3,
                controls: vec![first],
                knots: vec![lo; 4],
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
        for i in 1..trim.samples.len() {
            let (a, b) = (station(i - 1), station(i));
            if b.0 <= a.0 {
                return Ok(None);
            }
            match fit.span(a, b, 0, dec) {
                Ok(true) => (),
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
