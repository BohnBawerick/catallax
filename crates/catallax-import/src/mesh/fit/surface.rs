//! The fitted surface families: signed distance, normals and least-squares fits.

use std::sync::Arc;

use super::linalg::{V, add, cross, dot, eigen, mul, norm, perpendicular, solve, sub, unit};
use super::patch::FreeFormSurface;

/// A surface fitted to part of a mesh. Lengths are in millimetres, directions
/// are unit vectors and angles are in radians.
#[derive(Clone, Debug, PartialEq)]
pub enum FittedSurface {
    /// A plane through `origin`.
    Plane {
        /// A point on the plane.
        origin: [f64; 3],
        /// The outward normal.
        normal: [f64; 3],
    },
    /// A circular cylinder.
    Cylinder {
        /// A point on the axis.
        origin: [f64; 3],
        /// The axis direction.
        axis: [f64; 3],
        /// The radius.
        radius: f64,
    },
    /// One nappe of a circular cone.
    Cone {
        /// The apex.
        apex: [f64; 3],
        /// The axis direction, from the apex into the cone.
        axis: [f64; 3],
        /// The angle between the axis and the wall.
        half_angle: f64,
    },
    /// A sphere.
    Sphere {
        /// The centre.
        center: [f64; 3],
        /// The radius.
        radius: f64,
    },
    /// A ring torus.
    Torus {
        /// The centre.
        center: [f64; 3],
        /// The axis direction.
        axis: [f64; 3],
        /// The distance from the axis to the centre of the tube.
        major: f64,
        /// The tube's radius.
        minor: f64,
    },
    /// A spline face, where the mesh bends freely.
    FreeForm(Arc<FreeFormSurface>),
}

use FittedSurface::{Cone, Cylinder, FreeForm, Plane, Sphere, Torus};

/// Axial height, distance from the axis and the unit radial direction.
pub(super) fn cylindrical(p: V, origin: V, axis: V) -> (f64, f64, V) {
    let d = sub(p, origin);
    let h = dot(d, axis);
    let r = sub(d, mul(axis, h));
    let rho = norm(r);
    let u = if rho > 1e-300 {
        mul(r, 1.0 / rho)
    } else {
        perpendicular(axis)
    };
    (h, rho, u)
}

impl FittedSurface {
    /// The family's name in plain words.
    pub fn kind(&self) -> &'static str {
        match self {
            Plane { .. } => "plane",
            Cylinder { .. } => "cylinder",
            Cone { .. } => "cone",
            Sphere { .. } => "sphere",
            Torus { .. } => "torus",
            FreeForm(_) => "spline",
        }
    }

    /// Signed distance from the surface, positive away from its axis or centre.
    pub fn distance(&self, p: [f64; 3]) -> f64 {
        match *self {
            FreeForm(ref s) => s.distance(p),
            Plane { origin, normal } => dot(sub(p, origin), normal),
            Cylinder {
                origin,
                axis,
                radius,
            } => cylindrical(p, origin, axis).1 - radius,
            Cone {
                apex,
                axis,
                half_angle,
            } => {
                let (h, rho, _) = cylindrical(p, apex, axis);
                rho * libm::cos(half_angle) - h * libm::sin(half_angle)
            }
            Sphere { center, radius } => norm(sub(p, center)) - radius,
            Torus {
                center,
                axis,
                major,
                minor,
            } => {
                let (h, rho, _) = cylindrical(p, center, axis);
                ((rho - major) * (rho - major) + h * h).sqrt() - minor
            }
        }
    }

    /// The unit gradient of [`Self::distance`].
    pub(super) fn gradient(&self, p: V) -> V {
        match *self {
            FreeForm(ref s) => s.normal(p),
            Plane { normal, .. } => normal,
            Cylinder { origin, axis, .. } => cylindrical(p, origin, axis).2,
            Cone {
                apex,
                axis,
                half_angle,
            } => {
                let u = cylindrical(p, apex, axis).2;
                sub(
                    mul(u, libm::cos(half_angle)),
                    mul(axis, libm::sin(half_angle)),
                )
            }
            Sphere { center, .. } => unit(sub(p, center)).unwrap_or([0.0, 0.0, 1.0]),
            Torus {
                center,
                axis,
                major,
                ..
            } => {
                let (h, rho, u) = cylindrical(p, center, axis);
                unit(add(mul(u, rho - major), mul(axis, h))).unwrap_or(u)
            }
        }
    }

    /// The axis line of a surface of revolution with one axis.
    pub(super) fn axis(&self) -> Option<(V, V)> {
        match *self {
            Cylinder { origin, axis, .. } => Some((origin, axis)),
            Cone { apex, axis, .. } => Some((apex, axis)),
            Torus { center, axis, .. } => Some((center, axis)),
            Plane { .. } | Sphere { .. } | FreeForm(_) => None,
        }
    }

    fn usable(&self, extent: f64) -> bool {
        let size = |r: f64| r.is_finite() && r > extent * 1e-7 && r < extent * 100.0;
        match *self {
            Plane { .. } => true,
            Cylinder { radius, .. } | Sphere { radius, .. } => size(radius),
            Cone { half_angle, .. } => (0.002..1.55).contains(&half_angle),
            Torus { major, minor, .. } => size(major) && size(minor) && minor < major,
            FreeForm(_) => true,
        }
    }

    /// Gauss-Newton with damping on the squared distances of `points`.
    pub(super) fn refine(mut self, points: &[V], extent: f64) -> Option<Self> {
        let cost = |s: &Self| -> f64 { points.iter().map(|&p| s.distance(p).powi(2)).sum() };
        let mut best = cost(&self);
        let mut damping = 1e-6;
        for _ in 0..40 {
            let n = self.row([0.0; 3]).len();
            let mut m = vec![vec![0.0; n]; n];
            let mut b = vec![0.0; n];
            for &p in points {
                let (row, d) = (self.row(p), self.distance(p));
                for i in 0..n {
                    b[i] -= row[i] * d;
                    for j in 0..n {
                        m[i][j] += row[i] * row[j];
                    }
                }
            }
            let mut improved = false;
            for _ in 0..8 {
                let mut damped = m.clone();
                for (i, row) in damped.iter_mut().enumerate() {
                    row[i] += damping * (row[i] + 1e-12);
                }
                let next = solve(damped, b.clone())
                    .and_then(|step| self.moved(&step))
                    .filter(|s| s.usable(extent));
                if let Some(next) = next {
                    let c = cost(&next);
                    if c < best {
                        let gain = best - c;
                        improved = gain > best * 1e-10;
                        best = c;
                        self = next;
                        damping = (damping * 0.1).max(1e-14);
                        break;
                    }
                }
                damping *= 10.0;
            }
            if !improved {
                break;
            }
        }
        self.usable(extent).then_some(self)
    }

    /// Derivatives of the distance at `p` by the parameters [`Self::moved`] takes.
    fn row(&self, p: V) -> Vec<f64> {
        match *self {
            FreeForm(_) => Vec::new(),
            Plane { origin, normal } => {
                let (e, f) = frame(normal);
                let d = sub(p, origin);
                vec![-1.0, dot(d, e), dot(d, f)]
            }
            Cylinder { origin, axis, .. } => {
                let (e, f) = frame(axis);
                let (h, _, u) = cylindrical(p, origin, axis);
                let (x, y) = (dot(u, e), dot(u, f));
                vec![-x, -y, -h * x, -h * y, -1.0]
            }
            Cone {
                apex,
                axis,
                half_angle,
            } => {
                let (e, f) = frame(axis);
                let (h, rho, u) = cylindrical(p, apex, axis);
                let (s, c) = (libm::sin(half_angle), libm::cos(half_angle));
                let (x, y) = (dot(u, e), dot(u, f));
                let tilt = -(h * c + rho * s);
                vec![-x * c, -y * c, s, tilt * x, tilt * y, -rho * s - h * c]
            }
            Sphere { center, .. } => {
                let u = unit(sub(p, center)).unwrap_or([0.0, 0.0, 1.0]);
                vec![-u[0], -u[1], -u[2], -1.0]
            }
            Torus {
                center,
                axis,
                major,
                ..
            } => {
                let (e, f) = frame(axis);
                let (h, rho, u) = cylindrical(p, center, axis);
                let q = rho - major;
                let d = (q * q + h * h).sqrt().max(1e-300);
                let (x, y) = (dot(u, e), dot(u, f));
                let (nq, nh) = (q / d, h / d);
                let tilt = nh * rho - nq * h;
                vec![-nq * x, -nq * y, -nh, tilt * x, tilt * y, -nq, -1.0]
            }
        }
    }

    fn moved(&self, s: &[f64]) -> Option<Self> {
        let shift = |o: V, e: V, f: V| add(o, add(mul(e, s[0]), mul(f, s[1])));
        let tilt = |a: V, e: V, f: V, i: usize| unit(add(a, add(mul(e, s[i]), mul(f, s[i + 1]))));
        Some(match *self {
            FreeForm(_) => return None,
            Plane { origin, normal } => {
                let (e, f) = frame(normal);
                Plane {
                    origin: add(origin, mul(normal, s[0])),
                    normal: tilt(normal, e, f, 1)?,
                }
            }
            Cylinder {
                origin,
                axis,
                radius,
            } => {
                let (e, f) = frame(axis);
                Cylinder {
                    origin: shift(origin, e, f),
                    axis: tilt(axis, e, f, 2)?,
                    radius: radius + s[4],
                }
            }
            Cone {
                apex,
                axis,
                half_angle,
            } => {
                let (e, f) = frame(axis);
                Cone {
                    apex: add(shift(apex, e, f), mul(axis, s[2])),
                    axis: tilt(axis, e, f, 3)?,
                    half_angle: half_angle + s[5],
                }
            }
            Sphere { center, radius } => Sphere {
                center: add(center, [s[0], s[1], s[2]]),
                radius: radius + s[3],
            },
            Torus {
                center,
                axis,
                major,
                minor,
            } => {
                let (e, f) = frame(axis);
                Torus {
                    center: add(shift(center, e, f), mul(axis, s[2])),
                    axis: tilt(axis, e, f, 3)?,
                    major: major + s[5],
                    minor: minor + s[6],
                }
            }
        })
    }
}

pub(super) fn frame(a: V) -> (V, V) {
    let e = perpendicular(a);
    (e, cross(a, e))
}

/// Centre and radius of the circle through points of a plane, by linear least squares.
pub(super) fn circle(points: &[[f64; 2]]) -> Option<([f64; 2], f64)> {
    let n = points.len() as f64;
    let mean = [0, 1].map(|i| points.iter().map(|p| p[i]).sum::<f64>() / n);
    let (mut m, mut b) = (vec![vec![0.0; 3]; 3], vec![0.0; 3]);
    for p in points {
        let row = [p[0] - mean[0], p[1] - mean[1], 1.0];
        let z = row[0] * row[0] + row[1] * row[1];
        for i in 0..3 {
            b[i] += row[i] * z;
            for j in 0..3 {
                m[i][j] += row[i] * row[j];
            }
        }
    }
    let x = solve(m, b)?;
    let c = [x[0] / 2.0, x[1] / 2.0];
    let r2 = x[2] + c[0] * c[0] + c[1] * c[1];
    (r2 > 0.0).then(|| ([c[0] + mean[0], c[1] + mean[1]], r2.sqrt()))
}

fn sphere_through(points: &[V]) -> Option<FittedSurface> {
    let n = points.len() as f64;
    let mean: V = std::array::from_fn(|i| points.iter().map(|p| p[i]).sum::<f64>() / n);
    let (mut m, mut b) = (vec![vec![0.0; 4]; 4], vec![0.0; 4]);
    for &p in points {
        let q = sub(p, mean);
        let row = [q[0], q[1], q[2], 1.0];
        let z = dot(q, q);
        for i in 0..4 {
            b[i] += row[i] * z;
            for j in 0..4 {
                m[i][j] += row[i] * row[j];
            }
        }
    }
    let x = solve(m, b)?;
    let c = [x[0] / 2.0, x[1] / 2.0, x[2] / 2.0];
    let r2 = x[3] + dot(c, c);
    (r2 > 0.0).then(|| Sphere {
        center: add(c, mean),
        radius: r2.sqrt(),
    })
}

/// One facet of a patch: its centroid, unit normal and area.
pub(super) struct Facet {
    pub at: V,
    pub normal: V,
    pub area: f64,
}

/// Starting surfaces for a patch, simplest family first. Each still needs
/// [`FittedSurface::refine`] and a check against the mesh.
pub(super) fn candidates(points: &[V], facets: &[Facet], extent: f64) -> Vec<FittedSurface> {
    let mut found = Vec::new();
    let total: f64 = facets.iter().map(|f| f.area).sum();
    if points.len() < 4 || total.is_nan() || total <= 0.0 {
        return found;
    }
    let mut second = [[0.0; 3]; 3];
    let mut mean = [0.0; 3];
    for f in facets {
        mean = add(mean, mul(f.normal, f.area / total));
        for i in 0..3 {
            for j in 0..3 {
                second[i][j] += f.normal[i] * f.normal[j] * f.area / total;
            }
        }
    }
    // The normals of a cylinder are perpendicular to its axis.
    let axis = eigen(second)[0].1;
    if let Some(s) = cylinder_about(points, axis) {
        found.push(s);
    }
    // The normals of a cone keep one angle to its axis, and its tangent
    // planes meet in its apex.
    let centred: [[f64; 3]; 3] =
        std::array::from_fn(|i| std::array::from_fn(|j| second[i][j] - mean[i] * mean[j]));
    let axis = eigen(centred)[0].1;
    let lean = dot(mean, axis);
    let (mut m, mut b) = (vec![vec![0.0; 3]; 3], vec![0.0; 3]);
    for f in facets {
        for i in 0..3 {
            b[i] += f.area * f.normal[i] * dot(f.normal, f.at);
            for j in 0..3 {
                m[i][j] += f.area * f.normal[i] * f.normal[j];
            }
        }
    }
    if lean.abs() < 0.9999
        && let Some(x) = solve(m, b)
    {
        let apex = [x[0], x[1], x[2]];
        let middle = facets.iter().fold([0.0; 3], |sum, f| {
            add(sum, mul(sub(f.at, apex), f.area / total))
        });
        let axis = if dot(middle, axis) < 0.0 {
            mul(axis, -1.0)
        } else {
            axis
        };
        found.push(Cone {
            apex,
            axis,
            half_angle: libm::asin(lean.abs()),
        });
    }
    found.extend(sphere_through(points));
    found.extend(torus_through(points, facets, total));
    found.retain(|s| s.usable(extent * 10.0));
    found
}

pub(super) fn cylinder_about(points: &[V], axis: V) -> Option<FittedSurface> {
    let (e, f) = frame(axis);
    let flat: Vec<[f64; 2]> = points.iter().map(|&p| [dot(p, e), dot(p, f)]).collect();
    let (c, radius) = circle(&flat)?;
    Some(Cylinder {
        origin: add(mul(e, c[0]), mul(f, c[1])),
        axis,
        radius,
    })
}

/// The normal lines of a surface of revolution all meet its axis, which makes
/// the axis the least eigenvector of a line complex; the profile of a torus
/// about that axis is a circle.
fn torus_through(points: &[V], facets: &[Facet], total: f64) -> Option<FittedSurface> {
    let middle = facets
        .iter()
        .fold([0.0; 3], |s, f| add(s, mul(f.at, f.area / total)));
    let mut aa = [[0.0; 3]; 3];
    let mut ab = [[0.0; 3]; 3];
    let mut bb = vec![vec![0.0; 3]; 3];
    for f in facets {
        let moment = cross(sub(f.at, middle), f.normal);
        for i in 0..3 {
            for j in 0..3 {
                aa[i][j] += f.area * moment[i] * moment[j];
                ab[i][j] += f.area * moment[i] * f.normal[j];
                bb[i][j] += f.area * f.normal[i] * f.normal[j];
            }
        }
    }
    let columns: Vec<Vec<f64>> = (0..3)
        .map(|j| solve(bb.clone(), (0..3).map(|i| ab[j][i]).collect()))
        .collect::<Option<_>>()?;
    let reduced = std::array::from_fn(|i| {
        std::array::from_fn(|j| aa[i][j] - (0..3).map(|k| ab[i][k] * columns[j][k]).sum::<f64>())
    });
    let axis = eigen(reduced)[0].1;
    // moment . axis + normal . b = 0 at b = -(bb^-1) ab^T axis = o x axis.
    let b: V = std::array::from_fn(|k| -(0..3).map(|j| columns[j][k] * axis[j]).sum::<f64>());
    let origin = add(middle, cross(axis, b));
    let profile: Vec<[f64; 2]> = points
        .iter()
        .map(|&p| {
            let (h, rho, _) = cylindrical(p, origin, axis);
            [rho, h]
        })
        .collect();
    let ([major, height], minor) = circle(&profile)?;
    (major > 0.0).then(|| Torus {
        center: add(origin, mul(axis, height)),
        axis,
        major,
        minor,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Each family is found again from its own points and approximate normals.
    #[test]
    fn a_patch_of_each_family_gives_its_surface_back() {
        let axis = unit([1.0, 2.0, 3.0]).unwrap();
        let (e, f) = frame(axis);
        let center = [3.0, -2.0, 7.0];
        let shapes = [
            Cylinder {
                origin: center,
                axis,
                radius: 4.0,
            },
            Cone {
                apex: center,
                axis,
                half_angle: 0.4,
            },
            Sphere {
                center,
                radius: 4.0,
            },
            Torus {
                center,
                axis,
                major: 9.0,
                minor: 2.0,
            },
        ];
        for shape in shapes {
            let at = |i: usize, j: usize| {
                let (u, v) = (0.15 * i as f64, 0.2 * j as f64);
                let radial = add(mul(e, libm::cos(u)), mul(f, libm::sin(u)));
                let (rho, h) = match shape {
                    Cylinder { radius, .. } => (radius, 5.0 * v),
                    Cone { half_angle, .. } => (
                        (5.0 + v) * libm::sin(half_angle),
                        (5.0 + v) * libm::cos(half_angle),
                    ),
                    Sphere { radius, .. } => (radius * libm::cos(v), radius * libm::sin(v)),
                    Torus { major, minor, .. } => {
                        (major + minor * libm::cos(v), minor * libm::sin(v))
                    }
                    Plane { .. } | FreeForm(_) => unreachable!(),
                };
                add(center, add(mul(radial, rho), mul(axis, h)))
            };
            let mut points = Vec::new();
            let mut facets = Vec::new();
            for i in 0..6 {
                for j in 0..6 {
                    points.push(at(i, j));
                    if i < 5 && j < 5 {
                        let (a, b, c) = (at(i, j), at(i + 1, j), at(i, j + 1));
                        let n = cross(sub(b, a), sub(c, a));
                        facets.push(Facet {
                            at: mul(add(add(a, b), c), 1.0 / 3.0),
                            normal: unit(n).unwrap(),
                            area: norm(n) / 2.0,
                        });
                    }
                }
            }
            let close = candidates(&points, &facets, 20.0)
                .into_iter()
                .filter(|s| s.kind() == shape.kind())
                .filter_map(|s| s.refine(&points, 20.0))
                .any(|s| points.iter().all(|&p| s.distance(p).abs() < 1e-9));
            assert!(close, "{shape:?}");
        }
    }
}
