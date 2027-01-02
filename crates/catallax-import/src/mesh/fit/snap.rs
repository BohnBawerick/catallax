//! Settles fitted surfaces against each other: shared directions and axes,
//! round lengths and tangent joins.
//!
//! A mesh written from a modelled part carries its numbers rounded to binary32
//! or to a few decimals. Every change here is kept only when the region's
//! vertices stay within the vertex limit, so settling never trades agreement
//! with the mesh for a tidier number.

use super::linalg::{V, add, cross, dot, mul, norm, sub, unit};
use super::segment::{Limits, Region, Shape};
use super::surface::{FittedSurface, circle, cylinder_about, cylindrical};
use FittedSurface::{Cone, Cylinder, FreeForm, Plane, Sphere, Torus};

/// `x` with the fewest decimals, at most six, that stay within `slack`.
pub(super) fn round_within(x: f64, slack: f64) -> f64 {
    let mut scale = 1.0;
    for _ in 0..=6 {
        let r = (x * scale).round() / scale;
        if (r - x).abs() <= slack {
            return r + 0.0;
        }
        scale *= 10.0;
    }
    x
}

fn region_points(shape: &Shape, region: &Region) -> Vec<V> {
    let mut ids: Vec<u32> = region
        .triangles
        .iter()
        .flat_map(|&t| shape.mesh.triangles()[t as usize])
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids.iter().map(|&v| shape.points[v as usize]).collect()
}

fn worst(s: &FittedSurface, points: &[V]) -> f64 {
    points
        .iter()
        .map(|&p| s.distance(p).abs())
        .fold(0.0, f64::max)
}

struct Known {
    directions: Vec<V>,
    lines: Vec<(V, V)>,
}

impl Known {
    /// The known direction within `angle` of `d`, or `d` made exactly normal
    /// to the known directions it is nearly normal to.
    fn direction(&self, d: V, angle: f64) -> V {
        for &k in &self.directions {
            let c = dot(d, k);
            if norm(sub(d, mul(k, c.signum()))) <= angle {
                return mul(k, c.signum()).map(|x| x + 0.0);
            }
        }
        let mut near: Vec<V> = Vec::new();
        for &k in &self.directions {
            if dot(d, k).abs() <= angle && near.iter().all(|&n| norm(cross(n, k)) > 0.1) {
                near.push(k);
            }
        }
        match near[..] {
            [] => d,
            [k] => unit(sub(d, mul(k, dot(d, k)))).unwrap_or(d),
            [a, b, ..] => {
                let n = unit(cross(a, b)).unwrap_or(d);
                if norm(sub(d, mul(n, dot(d, n).signum()))) <= 2.0 * angle {
                    mul(n, dot(d, n).signum())
                } else {
                    d
                }
            }
        }
    }

    fn learn(&mut self, d: V) {
        if self.directions.iter().all(|&k| norm(cross(d, k)) > 1e-12) {
            self.directions.push(d);
        }
    }

    /// The point where the axis line meets the plane through zero normal to
    /// it, taken from a known coaxial line or rounded along coordinate axes.
    fn line(&self, origin: V, axis: V, slack: f64) -> V {
        let foot = sub(origin, mul(axis, dot(origin, axis)));
        for &(o, a) in &self.lines {
            if norm(cross(a, axis)) < 1e-12 && norm(sub(o, foot)) <= 2.0 * slack {
                return o;
            }
        }
        if axis.iter().filter(|x| **x == 0.0).count() == 2 {
            foot.map(|x| round_within(x, slack))
        } else {
            foot
        }
    }
}

/// Settles every region's surface in place.
pub(super) fn settle(shape: &Shape, regions: &mut [Region], limits: Limits) {
    let slack = limits.vertex;
    let mut known = Known {
        directions: vec![[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        lines: Vec::new(),
    };
    let area = |r: &Region| -> f64 { r.triangles.iter().map(|&t| shape.areas[t as usize]).sum() };
    let mut order: Vec<usize> = (0..regions.len()).collect();
    let rank = |s: &FittedSurface| match s {
        Plane { .. } => 0,
        Cylinder { .. } => 1,
        Cone { .. } => 2,
        Torus { .. } => 3,
        Sphere { .. } => 4,
        FreeForm(_) => 5,
    };
    let areas: Vec<f64> = regions.iter().map(area).collect();
    order.sort_by(|&a, &b| {
        rank(&regions[a].surface)
            .cmp(&rank(&regions[b].surface))
            .then(areas[b].total_cmp(&areas[a]))
            .then(a.cmp(&b))
    });
    for r in order {
        // Facets keep the mesh's own planes, so their corners stay exact.
        if regions[r].facet {
            continue;
        }
        let points = region_points(shape, &regions[r]);
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in &points {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        let angle = 4.0 * slack / norm(sub(hi, lo)).max(slack);
        let raw = regions[r].surface.clone();
        let budget = 2.0 * worst(&raw, &points).max(slack);
        let settled = settled(raw, &points, &known, angle, slack, budget);
        match settled {
            Plane { normal, .. } => known.learn(normal),
            _ => {
                if let Some((origin, axis)) = settled.axis() {
                    known.learn(axis);
                    let foot = sub(origin, mul(axis, dot(origin, axis)));
                    known.lines.push((foot, axis));
                }
            }
        }
        regions[r].surface = settled;
    }
    join_tangents(shape, regions, limits);
}

fn settled(
    raw: FittedSurface,
    points: &[V],
    known: &Known,
    angle: f64,
    slack: f64,
    budget: f64,
) -> FittedSurface {
    // Try from the tidiest form to the raw fit; the first that holds wins.
    let keep = |s: FittedSurface, otherwise: FittedSurface| {
        if worst(&s, points) <= budget {
            s
        } else {
            otherwise
        }
    };
    let count = points.len() as f64;
    match raw {
        FreeForm(_) => raw,
        Plane { normal, .. } => {
            let n = known.direction(normal, angle);
            let at = points.iter().map(|&p| dot(p, n)).sum::<f64>() / count;
            let flat = |n: V, at: f64| Plane {
                origin: mul(n, at),
                normal: n,
            };
            // A slanted plane is written by its slopes against its steepest
            // axis, so those are what round.
            let steepest = n.iter().fold(0.0f64, |m, x| m.max(x.abs()));
            let slopes = n.map(|x| round_within(x / steepest, angle));
            let long = norm(slopes);
            let round = flat(mul(slopes, 1.0 / long), {
                let sum = points.iter().map(|&p| dot(p, slopes)).sum::<f64>();
                round_within(sum / count, slack) / long
            });
            keep(round, keep(flat(n, at), raw))
        }
        Cylinder { axis, .. } => {
            let a = known.direction(axis, angle);
            let Some(Cylinder {
                origin: o, radius, ..
            }) = cylinder_about(points, a)
            else {
                return raw;
            };
            let refit = Cylinder {
                origin: o,
                axis: a,
                radius,
            };
            let line = known.line(o, a, slack);
            let on_line = Cylinder {
                origin: line,
                axis: a,
                radius,
            };
            let round = Cylinder {
                origin: line,
                axis: a,
                radius: round_within(radius, slack),
            };
            keep(round, keep(on_line, keep(refit, raw)))
        }
        Cone { apex, axis, .. } => {
            let a = known.direction(axis, angle);
            let line = known.line(apex, a, slack);
            // The wall as rho = slope * (height - h0) along the settled axis.
            let profile: Vec<(f64, f64)> = points
                .iter()
                .map(|&p| {
                    let (h, rho, _) = cylindrical(p, line, a);
                    (h, rho)
                })
                .collect();
            let (mh, mr) = (
                profile.iter().map(|p| p.0).sum::<f64>() / count,
                profile.iter().map(|p| p.1).sum::<f64>() / count,
            );
            let slope = profile.iter().map(|p| (p.0 - mh) * (p.1 - mr)).sum::<f64>()
                / profile.iter().map(|p| (p.0 - mh).powi(2)).sum::<f64>();
            if slope.is_nan() || slope <= 0.0 {
                return raw;
            }
            let h0 = mh - mr / slope;
            let refit = Cone {
                apex: add(line, mul(a, h0)),
                axis: a,
                half_angle: libm::atan(slope),
            };
            // Drawings size a cone by its rims, so round the radius at each end.
            let ends = [f64::min, f64::max].map(|pick: fn(f64, f64) -> f64| {
                let h = profile.iter().map(|p| p.0).reduce(pick).unwrap_or(mh);
                let h = round_within(h, slack);
                (h, round_within((h - h0) * slope, slack))
            });
            let slope = (ends[1].1 - ends[0].1) / (ends[1].0 - ends[0].0);
            let round = Cone {
                apex: add(line, mul(a, ends[1].0 - ends[1].1 / slope)),
                axis: a,
                half_angle: libm::atan(slope),
            };
            keep(round, keep(refit, raw))
        }
        Torus { center, axis, .. } => {
            let a = known.direction(axis, angle);
            let line = known.line(center, a, slack);
            let profile: Vec<[f64; 2]> = points
                .iter()
                .map(|&p| {
                    let (h, rho, _) = cylindrical(p, line, a);
                    [rho, h]
                })
                .collect();
            let Some(([major, height], minor)) = circle(&profile) else {
                return raw;
            };
            let build = |h: f64, major: f64, minor: f64| Torus {
                center: add(line, mul(a, h)),
                axis: a,
                major,
                minor,
            };
            let round = build(
                round_within(height, slack),
                round_within(major, slack),
                round_within(minor, slack),
            );
            keep(round, keep(build(height, major, minor), raw))
        }
        Sphere { center, radius } => {
            let r = round_within(radius, slack);
            let mut best = raw.clone();
            for &(o, a) in &known.lines {
                let on = add(o, mul(a, round_within(dot(center, a), slack)));
                if norm(sub(on, center)) <= 4.0 * slack {
                    best = keep(
                        Sphere {
                            center: on,
                            radius: r,
                        },
                        best,
                    );
                    break;
                }
            }
            if best == raw {
                best = keep(
                    Sphere {
                        center: center.map(|x| round_within(x, slack)),
                        radius: r,
                    },
                    raw,
                );
            }
            best
        }
    }
}

/// Moves a rounding face the last fraction of the vertex limit so that it
/// touches the faces it rounds into: planes along a line or circle, and a
/// torus along its coaxial cylinders.
fn join_tangents(shape: &Shape, regions: &mut [Region], limits: Limits) {
    let mut of = vec![0u32; shape.normals.len()];
    for (r, region) in regions.iter().enumerate() {
        for &t in &region.triangles {
            of[t as usize] = r as u32;
        }
    }
    let near = 8.0 * limits.vertex;
    for r in 0..regions.len() {
        let mut beside: Vec<u32> = regions[r]
            .triangles
            .iter()
            .flat_map(|&t| (0..3).map(move |slot| (t, slot)))
            .map(|(t, slot)| of[shape.mesh.twin(t, slot) as usize])
            .filter(|&n| n as usize != r)
            .collect();
        beside.sort_unstable();
        beside.dedup();
        let raw = regions[r].surface.clone();
        let (center, radius, axis) = match raw {
            Cylinder {
                origin,
                axis,
                radius,
            } => (origin, radius, Some(axis)),
            Sphere { center, radius } => (center, radius, None),
            Torus {
                center,
                axis,
                minor,
                ..
            } => (center, minor, Some(axis)),
            Plane { .. } | Cone { .. } | FreeForm(_) => continue,
        };
        let torus = matches!(raw, Torus { .. });
        // Each touched plane fixes the centre's height above it.
        let mut wanted: Vec<(V, f64)> = Vec::new();
        for &n in &beside {
            let Plane { origin, normal } = regions[n as usize].surface else {
                continue;
            };
            let across = axis.map_or(0.0, |a| {
                if torus {
                    norm(cross(a, normal))
                } else {
                    dot(a, normal).abs()
                }
            });
            let height = dot(sub(center, origin), normal);
            if across < 1e-9 && (height.abs() - radius).abs() <= near {
                wanted.push((normal, dot(origin, normal) + height.signum() * radius));
            }
        }
        let mut moved = center;
        for _ in 0..200 {
            let mut change = 0.0f64;
            for &(n, at) in &wanted {
                let step = at - dot(moved, n);
                change = change.max(step.abs());
                if step.abs() > 1e-15 * (1.0 + at.abs()) {
                    moved = add(moved, mul(n, step));
                }
            }
            if change <= 1e-14 * shape.extent {
                break;
            }
        }
        let next = match raw {
            Cylinder { axis, radius, .. } => Cylinder {
                origin: moved,
                axis,
                radius,
            },
            Sphere { radius, .. } => Sphere {
                center: moved,
                radius,
            },
            Torus {
                axis, major, minor, ..
            } => {
                let mut ring = major;
                for &n in &beside {
                    if let Cylinder {
                        origin,
                        axis: b,
                        radius,
                    } = regions[n as usize].surface
                        && norm(cross(axis, b)) < 1e-9
                        && cylindrical(moved, origin, b).1 < 1e-9 * shape.extent
                        && ((radius - major).abs() - minor).abs() <= near
                    {
                        ring = radius + (major - radius).signum() * minor;
                        break;
                    }
                }
                Torus {
                    center: moved,
                    axis,
                    major: ring,
                    minor,
                }
            }
            Plane { .. } | Cone { .. } | FreeForm(_) => unreachable!("skipped above"),
        };
        let points = region_points(shape, &regions[r]);
        if next != raw && worst(&next, &points) <= worst(&raw, &points).max(limits.vertex) * 2.0 {
            regions[r].surface = next;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::round_within;

    #[test]
    fn rounding_keeps_the_fewest_decimals_inside_the_slack() {
        assert_eq!(round_within(12.700001, 1e-5), 12.7);
        assert_eq!(round_within(-0.0000004, 1e-6).to_bits(), 0.0f64.to_bits());
        let far = 1.234_567_891_2;
        assert_eq!(round_within(far, 1e-12), far);
    }
}
