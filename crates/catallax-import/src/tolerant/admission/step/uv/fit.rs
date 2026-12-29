//! Fit a missing face copy in the native curve parameter. Do not replace a
//! file pcurve, or publish a fit that missed the edge's measured allowance.
//!
//! **At a pole** one parameter goes round while the edge hardly moves. Every miss is
//! measured in space, so the closer a place is to the pole the less its angle has to be
//! right, and halving a stretch always ends: an edge that passes a pole at a distance
//! takes about one more halving each time the distance is halved. An edge that ends at
//! one arrives at the angle it has just before. A reader that gets no curve there looks
//! for the edge itself, and can take the rest of the surface for the face.
use super::*;
use crate::tolerant::admission::ReparametrisedTrace;
use crate::tolerant::native::{Binary64Carrier, NativeLocation, NativeSurface};

type Station = (f64, [f64; 2]);

/// Stretches of one edge at most, and how often one is halved. A stretch of a
/// millimetre is down to the least tolerance after half as many halvings.
const SPANS: usize = 4096;
const DEEP: u8 = 40;

/// How near to a pole a place is on it, in millimetres.
const AT_POLE: f64 = 1e-7;

/// How far from its surface an edge can be between places where it is on it.
const ASTRAY: f64 = 1e-5;

/// How much further from the edge than its surface is a path may be, in millimetres.
const SLACK: f64 = 5e-8;

struct Fit<'a> {
    native: &'a NativeSurface,
    curve: Binary64Carrier,
    surface: Binary64Carrier,
    curve_work: u64,
    surface_work: u64,
    limits: [[f64; 2]; 2],
    tolerance: f64,
    check: SampledCheck,
    trace: ReparametrisedTrace,
}

impl Fit<'_> {
    fn inside(&self, mut uv: [f64; 2]) -> [f64; 2] {
        for (x, [lo, hi]) in uv.iter_mut().zip(self.limits) {
            *x = crate::geometry_source::rules::held(*x, [lo, hi]);
        }
        uv
    }

    // Refinement starts between two admitted stations, not on a global
    // projection grid. Where steps from there do not arrive, as beside a pole, the
    // surface's own search does. What either finds is checked below.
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
        if error > self.tolerance * 0.01 {
            let seed = NativeLocation {
                chart: 0,
                parameters: best,
            };
            let found = self.native.project(point, Some(seed), dec)?;
            if found.residual_mm < error {
                best = self.inside(found.location.parameters);
            }
        }
        Ok(best)
    }

    // Whether the surface comes no nearer to a place of the edge than the path does. The
    // allowance is what the edge was measured to miss its surface by at some places, and
    // it can miss it by a little more between two of them.
    fn nearest(
        &self,
        t: f64,
        uv: [f64; 2],
        point: &[f64; 3],
        gap: f64,
        dec: &mut Decider,
    ) -> Result<bool, Error> {
        if gap > ASTRAY.max(2. * self.tolerance) {
            return Ok(false);
        }
        let foot = self.project(t, uv, dec)?;
        dec.charge_work(self.surface_work)?;
        Ok(gap - distance(&self.surface.evaluate(foot).0, point) <= SLACK)
    }

    // A place that was read beside a pole can have an angle that is right to what the
    // reading asks for and no nearer. Reads it again where the surface has a nearer one.
    fn again(&self, (t, uv): Station, dec: &mut Decider) -> Result<Station, Error> {
        dec.charge_work(self.curve_work + 2 * self.surface_work)?;
        let point = self.curve.evaluate([t, 0.]).0;
        let gap = |uv| distance(&self.surface.evaluate(uv).0, &point);
        let mut foot = self.project(t, uv, dec)?;
        if gap(uv) - gap(foot) <= SLACK {
            return Ok((t, uv));
        }
        for (axis, period) in self.surface.periods().into_iter().enumerate() {
            if let Some(period) = period {
                foot[axis] += ((uv[axis] - foot[axis]) / period).round() * period;
            }
        }
        Ok((t, foot))
    }

    // An edge that ends where the surface collapses has any angle there. Gives it the
    // one that the edge comes by, from a place just before the end, and that place.
    fn arriving(
        &self,
        (t, mut uv): Station,
        (inner, near): Station,
        dec: &mut Decider,
    ) -> Result<(Station, Option<Station>), Error> {
        let Some(axis) = self.collapsed(uv, dec)? else {
            return Ok(((t, uv), None));
        };
        let end = self.curve.evaluate([t, 0.]).0;
        let away = |t: f64| distance(&self.curve.evaluate([t, 0.]).0, &end);
        let reach = 64. * self.tolerance;
        if away(inner) <= reach {
            uv[axis] = near[axis];
            return Ok(((t, uv), None));
        }
        let (mut at, mut beside) = (t, inner);
        dec.charge_work(60 * self.curve_work)?;
        for _ in 0..60 {
            let middle = 0.5 * (at + beside);
            if away(middle) < reach {
                at = middle;
            } else {
                beside = middle;
            }
        }
        let place = self.project(beside, near, dec)?;
        uv[axis] = place[axis];
        let between = beside > t.min(inner) && beside < t.max(inner);
        Ok(((t, uv), between.then_some((beside, place))))
    }

    // The parameter along which the surface collapses at uv, such as
    // longitude at a sphere's pole, if any.
    fn collapsed(&self, uv: [f64; 2], dec: &mut Decider) -> Result<Option<usize>, Error> {
        dec.charge_work(3 * self.surface_work)?;
        let evaluate = |uv| self.surface.evaluate(uv).0;
        // Right on it, as the reading has it: a corner beside a pole has an angle, and
        // the edges that meet there share it.
        Ok(collapsed_axis(evaluate, self.limits, uv).filter(|&axis| {
            let periods = self.surface.periods();
            let [low, high] = self.limits[axis];
            let mut other = uv;
            other[axis] += 0.5 * periods[axis].unwrap_or(high - low);
            if other[axis] > high {
                other[axis] = uv[axis] - 0.5 * (high - low);
            }
            distance(&evaluate(uv), &evaluate(other)) <= 2. * AT_POLE
        }))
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
        if self.trace.spans == SPANS || depth == DEEP {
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
            if gap > self.tolerance && !self.nearest(at(s), uv, &point, gap, dec)? {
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
        let native = surface;
        let (curve, surface) = (curve.binary64(), surface.binary64());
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
            native,
            curve_work: curve.work(),
            surface_work: surface.work(),
            limits,
            curve,
            surface,
            tolerance: edge.tolerance_mm().to_f64_nearest().min(residual + SLACK),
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
        // A station right at a pole has any angle, and the edge says its own on
        // either side.
        let count = trim.samples.len();
        let mut stations = Vec::with_capacity(count + 2);
        for i in 0..count {
            let own = station(i);
            if fit.collapsed(own.1, dec)?.is_none() {
                stations.push(fit.again(own, dec)?);
            } else if i == 0 || i + 1 == count {
                stations.push(own);
            }
        }
        let last = stations.len() - 1;
        let (first, after) = fit.arriving(stations[0], stations[1], dec)?;
        let (end, before) = fit.arriving(stations[last], stations[last - 1], dec)?;
        (stations[0], stations[last]) = (first, end);
        stations.splice(last..last, before);
        stations.splice(1..1, after);
        let last = stations.len() - 1;
        let mut a = fit.endpoint(stations[0], stations[1]);
        fit.trace.controls.push(a.1);
        fit.trace.knots.extend([a.0; 4]);
        for (i, own) in stations.iter().enumerate().skip(1) {
            let b = if i == last {
                fit.endpoint(*own, a)
            } else {
                *own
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
}
