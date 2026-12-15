//! Local normal coordinates for sections through a rounded spline seam.
//! The stored band supplies chart coordinates, never the ball equation.

use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::{BSplineSurface, SplineSupport, Surface};

use super::geometry::{Implicit, V, add, cross, distance, dot, mul, norm, sub, unit};
use super::operand::{Chart, Operand, Reading};
use crate::fillet::numerical::RollingBand;
use crate::numerical_embedding::nurbs::{Curve64, Surface64};

#[derive(Debug)]
struct Patch {
    surface: Surface64,
    domain: [[f64; 2]; 2],
    seeds: Vec<([f64; 2], V)>,
}

impl Patch {
    fn read(source: &BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        let domain = source.domain().map(|axis| axis.map(|q| q.to_f64_nearest()));
        let surface = Surface64::new(source, dec)?;
        let mut seeds = Vec::with_capacity(25);
        dec.charge_work(25)?;
        for i in 0..=4 {
            for j in 0..=4 {
                let uv = std::array::from_fn(|axis| {
                    let [a, b] = domain[axis];
                    a + (b - a) * f64::from([i, j][axis]) / 4.0
                });
                seeds.push((uv, surface.point(uv)));
            }
        }
        Ok(Self {
            surface,
            domain,
            seeds,
        })
    }

    fn seed(&self, p: V) -> [f64; 2] {
        self.seeds
            .iter()
            .min_by(|a, b| distance(p, a.1).total_cmp(&distance(p, b.1)))
            .expect("the seed grid includes both ends")
            .0
    }

    // The last tangent step is deliberately not clamped: an intersection
    // beyond the chart must classify outside, not on its rim.
    fn project(&self, p: V) -> Option<([f64; 2], V, V)> {
        let mut uv = self.seed(p);
        for _ in 0..48 {
            let [at, u, v] = self.surface.jet(uv);
            let n = cross(u, v);
            let det = dot(n, n);
            if !det.is_finite() || det == 0.0 {
                return None;
            }
            let r = sub(p, at);
            let next = [
                uv[0] + dot(r, cross(v, n)) / det,
                uv[1] + dot(r, cross(n, u)) / det,
            ];
            let mut bounded =
                std::array::from_fn(|i| next[i].clamp(self.domain[i][0], self.domain[i][1]));
            // Far from a bent chart a full tangent step can oscillate
            // between its sides. Keep only steps reducing the residual.
            loop {
                if (0..2).all(|i| (uv[i] - bounded[i]).abs() <= 1e-12 * (1.0 + uv[i].abs())) {
                    return Some((next, at, unit(n)?));
                }
                // At a nonzero offset the residual length loses the last
                // half of the significant digits before the normal does.
                if (0..2).all(|i| (uv[i] - bounded[i]).abs() < 1e-7 * (1.0 + uv[i].abs()))
                    || distance(self.surface.point(bounded), p) < norm(r)
                {
                    break;
                }
                bounded = std::array::from_fn(|i| 0.5 * (uv[i] + bounded[i]));
            }
            uv = bounded;
        }
        None
    }
}

#[derive(Debug)]
struct BallPath {
    seed: Curve64,
    offsets: [(Patch, f64); 2],
}

impl BallPath {
    /// The centre lies on both signed offsets. The vector to the query is
    /// perpendicular to their common tangent at the closest station.
    fn centre(&self, p: V, station: f64) -> Option<V> {
        let mut c = self.seed.point(station);
        let [(a, da), (b, db)] = &self.offsets;
        for _ in 0..24 {
            let (_, x, n) = a.project(c)?;
            let (_, y, m) = b.project(c)?;
            let tangent = unit(cross(n, m))?;
            if !c.iter().all(|v| v.is_finite()) {
                return None;
            }
            let errors = [
                dot(sub(c, x), n) - da,
                dot(sub(c, y), m) - db,
                dot(sub(c, p), tangent),
            ];
            if errors.iter().all(|v| v.abs() <= 1e-12) {
                return Some(c);
            }
            let det = dot(n, cross(m, tangent));
            let shift = add(
                mul(cross(m, tangent), errors[0] / det),
                mul(cross(tangent, n), errors[1] / det),
            );
            c = sub(c, add(shift, mul(tangent, errors[2])));
        }
        None
    }
}

#[derive(Debug)]
pub(super) struct Carrier {
    patch: Patch,
    ball: Option<BallPath>,
    pub(super) radius: f64,
}

impl Carrier {
    pub(super) fn distance(&self, p: V) -> Option<(f64, V)> {
        let Some(ball) = &self.ball else {
            let (_, at, normal) = self.patch.project(p)?;
            return Some((dot(sub(p, at), normal), normal));
        };
        // Off the band, its nearest chart point need not be unique. Only
        // the longitudinal seed matters to the offset solve.
        let radial = sub(p, ball.centre(p, self.patch.seed(p)[0])?);
        Some((norm(radial) - self.radius, unit(radial)?))
    }

    pub(super) fn point(&self, uv: [f64; 2]) -> V {
        self.patch.surface.point(uv)
    }

    pub(super) fn parameters(&self, p: V) -> [f64; 2] {
        self.patch.project(p).map_or([f64::NAN; 2], |(uv, _, _)| uv)
    }
}

pub(super) fn attach(
    target: &mut Operand,
    rolling: &RollingBand,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let radius = rolling.offsets[0].1.to_f64_nearest().abs();
    for face in &mut target.faces {
        let source = match &face.surface {
            Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => atlas.source(),
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => patch.carrier(),
            _ => continue,
        };
        let Chart::Parameters { reading, .. } = &mut face.chart else {
            continue;
        };
        let ball = if source.same_definition(rolling.surface.source()) {
            // This producer rounds convex seams: the radial direction is
            // outward regardless of the orientation of the fitted chart.
            face.outward = 1.0;
            let [a, b] = rolling.offsets.each_ref().map(|(support, gap)| {
                Patch::read(support.source(), dec).map(|patch| (patch, gap.to_f64_nearest()))
            });
            Some(BallPath {
                seed: Curve64::new(&rolling.seed, dec)?,
                offsets: [a?, b?],
            })
        } else {
            None
        };
        let carrier = Arc::new(Carrier {
            patch: Patch::read(source, dec)?,
            ball,
            radius,
        });
        face.implicit = Some(Implicit::Spline(carrier.clone()));
        *reading = Some(Reading::Spline(carrier));
    }
    Ok(())
}
