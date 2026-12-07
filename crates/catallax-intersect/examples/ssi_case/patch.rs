//! The corpus's finite patches in doubles: membership, bounds and parameters.
//!
//! These follow the corpus's own conventions (`scoring/ssi_geom.py`), so the
//! runner trims Catallax's whole-surface answer to the patch the case means.
//! Adapted from `scoring/ssi_geom.py` under MIT (see `licenses/ssi-corpus-MIT.txt`).

use crate::build::{self, Fields, SurfaceKind, compare};
use crate::pose::Pose;
use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::{Point3, Vector3};
use serde_json::Value;
use std::cmp::Ordering;

const LINEAR_TRIM_TOL: f64 = 1e-9;

/// An orthonormal frame built the corpus's way: x normalised, then y made
/// perpendicular to it.
#[derive(Clone, Copy)]
pub struct Frame {
    o: [f64; 3],
    x: [f64; 3],
    y: [f64; 3],
    z: [f64; 3],
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

pub fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    a.map(|c| c / n)
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl Frame {
    fn local(&self, p: [f64; 3]) -> [f64; 3] {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }

    fn world(&self, l: [f64; 3]) -> [f64; 3] {
        std::array::from_fn(|i| self.o[i] + l[0] * self.x[i] + l[1] * self.y[i] + l[2] * self.z[i])
    }
}

/// One corpus patch.
pub enum Patch {
    Analytic(AnalyticPatch),
    Nurbs(([f64; 3], f64)),
}

pub enum AnalyticPatch {
    Plane {
        f: Frame,
        u: [f64; 2],
        v: [f64; 2],
    },
    Cylinder {
        f: Frame,
        r: f64,
        angle: [f64; 2],
        height: [f64; 2],
    },
    Cone {
        f: Frame,
        tan: f64,
        height: [f64; 2],
    },
    Sphere {
        f: Frame,
        r: f64,
        lon: [f64; 2],
        lat: [f64; 2],
    },
    Torus {
        f: Frame,
        major_r: f64,
        minor_r: f64,
        major: [f64; 2],
        minor: [f64; 2],
    },
}

pub fn number(v: &Value, key: &str) -> Result<f64, String> {
    v[key]
        .as_f64()
        .ok_or_else(|| format!("missing number {key}"))
}

fn numbers<const N: usize>(value: &Value) -> Result<[f64; N], String> {
    let list = value.as_array().ok_or("missing numeric list")?;
    if list.len() != N {
        return Err(format!("expected {N} numbers, found {}", list.len()));
    }
    let mut out = [0.0; N];
    for (slot, item) in out.iter_mut().zip(list) {
        *slot = item.as_f64().ok_or("list holds a non-number")?;
    }
    Ok(out)
}

fn vector<const N: usize>(v: &Value, key: &str) -> Result<[f64; N], String> {
    numbers(&v[key]).map_err(|e| format!("{key}: {e}"))
}

fn frame(spec: &Value, origin: &str) -> Result<Frame, String> {
    let o = vector::<3>(spec, origin)?;
    let x = unit(vector::<3>(spec, "xaxis")?);
    let y0 = vector::<3>(spec, "yaxis")?;
    let along = dot(y0, x);
    let y = unit(std::array::from_fn(|i| y0[i] - along * x[i]));
    Ok(Frame {
        o,
        x,
        y,
        z: cross(x, y),
    })
}

/// Whether an angle in degrees lies in `[lo, hi]`, as the corpus decides it.
fn angle_in(theta: f64, range: [f64; 2], tol: f64) -> bool {
    let [lo, hi] = range;
    if hi - lo >= 360.0 - 1e-12 {
        return true;
    }
    let t = (theta - lo).rem_euclid(360.0);
    t <= hi - lo + tol || t >= 360.0 - tol
}

fn within(x: f64, range: [f64; 2], tol: f64) -> bool {
    x >= range[0] - tol && x <= range[1] + tol
}

impl Patch {
    pub fn parse(raw: &serde_json::value::RawValue, kind: &SurfaceKind) -> Result<Self, String> {
        let decode = || serde_json::from_str::<Value>(raw.get()).map_err(|e| e.to_string());
        Ok(Self::Analytic(match kind {
            SurfaceKind::Plane => {
                let spec = &decode()?;
                AnalyticPatch::Plane {
                    f: frame(spec, "origin")?,
                    u: vector(spec, "u")?,
                    v: vector(spec, "v")?,
                }
            }
            SurfaceKind::Cylinder => {
                let spec = &decode()?;
                AnalyticPatch::Cylinder {
                    f: frame(spec, "origin")?,
                    r: number(spec, "radius")?,
                    angle: vector(spec, "angle")?,
                    height: vector(spec, "height")?,
                }
            }
            SurfaceKind::Cone(slope) => {
                let spec = &decode()?;
                AnalyticPatch::Cone {
                    f: frame(spec, "apex")?,
                    tan: slope.to_f64_nearest(),
                    height: vector(spec, "height")?,
                }
            }
            SurfaceKind::Sphere => {
                let spec = &decode()?;
                AnalyticPatch::Sphere {
                    f: frame(spec, "center")?,
                    r: number(spec, "radius")?,
                    lon: vector(spec, "lon")?,
                    lat: vector(spec, "lat")?,
                }
            }
            SurfaceKind::Torus => {
                let spec = &decode()?;
                AnalyticPatch::Torus {
                    f: frame(spec, "center")?,
                    major_r: number(spec, "R")?,
                    minor_r: number(spec, "r")?,
                    major: vector(spec, "major")?,
                    minor: vector(spec, "minor")?,
                }
            }
            SurfaceKind::Nurbs(spline) => {
                return Ok(Self::Nurbs(control_net_bound(spline.points())?));
            }
        }))
    }

    pub fn inside(&self, p: [f64; 3], linear_clipped: bool) -> bool {
        match self {
            Self::Analytic(patch) => patch.inside(p, linear_clipped),
            Self::Nurbs(_) => true,
        }
    }

    pub fn bound(&self) -> ([f64; 3], f64) {
        match self {
            Self::Analytic(patch) => patch.bound(),
            Self::Nurbs(bound) => *bound,
        }
    }
}

pub struct LinearPatch {
    origin: Point3,
    bounds: [Option<(Vector3, [Real; 2])>; 2],
    radial: Option<[Vector3; 2]>,
}

impl LinearPatch {
    pub fn parse(patch: &Patch, spec: &Fields<'_>, pose: &Pose) -> Result<Option<Self>, String> {
        let unit = |axis: Vector3| axis.scaled(&(Real::one() / axis.norm_squared().sqrt()));
        let (origin, x, z) = match patch {
            Patch::Analytic(AnalyticPatch::Plane { .. } | AnalyticPatch::Cylinder { .. }) => {
                build::frame(spec, "origin", pose)?
            }
            Patch::Analytic(AnalyticPatch::Cone { .. }) => build::frame(spec, "apex", pose)?,
            _ => return Ok(None),
        };
        let radial = if matches!(patch, Patch::Analytic(AnalyticPatch::Cylinder { .. })) {
            let radius = Real::from(pose.length(&build::scalar(spec, "radius")?));
            Some([
                unit(x.clone()).scaled(&radius),
                unit(z.cross(&x)).scaled(&radius),
            ])
        } else {
            None
        };
        let bounds = if matches!(patch, Patch::Analytic(AnalyticPatch::Plane { .. })) {
            let y = unit(z.cross(&x));
            [
                Some((unit(x), build::range(spec, "u", pose)?)),
                Some((y, build::range(spec, "v", pose)?)),
            ]
        } else {
            [None, Some((unit(z), build::range(spec, "height", pose)?))]
        };
        Ok(Some(Self {
            origin,
            bounds,
            radial,
        }))
    }

    pub fn edge_line(&self, edge: &Edge) -> (Point3, Vector3) {
        let (axis, [lo, hi]) = self.bounds[1 - edge.axis]
            .as_ref()
            .expect("straight edge axis");
        let base = match &self.bounds[edge.axis] {
            Some((fixed, bounds)) => self.origin.plus(&fixed.scaled(&bounds[edge.end])),
            None => {
                let [x, y] = self.radial.as_ref().expect("cylinder edge");
                let (sin, cos) = edge.value.to_radians().sin_cos();
                let coefficient =
                    |v| Real::from(Rational::from_f64_exact(v).expect("finite angle coefficient"));
                self.origin.plus(
                    &x.scaled(&coefficient(cos))
                        .plus(&y.scaled(&coefficient(sin))),
                )
            }
        };
        (base.plus(&axis.scaled(lo)), axis.scaled(&(hi - lo)))
    }

    pub fn clip_line(
        &self,
        origin: &Point3,
        direction: &Vector3,
        range: &mut [Option<Real>; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let offset = origin.minus(&self.origin);
        for (axis, [lo, hi]) in self.bounds.iter().flatten() {
            if compare(dec, lo, hi)?.is_gt() {
                return Ok(false);
            }
            let start = offset.dot(axis);
            let slope = direction.dot(axis);
            let [first, last] = match compare(dec, &slope, &Real::zero())? {
                Ordering::Less => [hi, lo],
                Ordering::Greater => [lo, hi],
                Ordering::Equal => {
                    if compare(dec, &start, lo)?.is_lt() || compare(dec, &start, hi)?.is_gt() {
                        return Ok(false);
                    }
                    continue;
                }
            };
            let first = &(first - &start) / &slope;
            let last = &(last - &start) / &slope;
            if range[0]
                .as_ref()
                .map(|lo| compare(dec, &first, lo))
                .transpose()?
                .is_none_or(Ordering::is_gt)
            {
                range[0] = Some(first);
            }
            if range[1]
                .as_ref()
                .map(|hi| compare(dec, &last, hi))
                .transpose()?
                .is_none_or(Ordering::is_lt)
            {
                range[1] = Some(last);
            }
            if let [Some(lo), Some(hi)] = range
                && compare(dec, lo, hi)?.is_gt()
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

impl AnalyticPatch {
    /// Membership in the trimmed patch, with the corpus's tolerances.
    pub fn inside(&self, p: [f64; 3], linear_clipped: bool) -> bool {
        match self {
            Self::Plane { .. } | Self::Cone { .. } if linear_clipped => true,
            Self::Plane { f, u, v } => {
                let l = f.local(p);
                within(l[0], *u, LINEAR_TRIM_TOL) && within(l[1], *v, LINEAR_TRIM_TOL)
            }
            Self::Cylinder {
                f, angle, height, ..
            } => {
                let l = f.local(p);
                angle_in(l[1].atan2(l[0]).to_degrees(), *angle, 1e-7)
                    && (linear_clipped || within(l[2], *height, LINEAR_TRIM_TOL))
            }
            Self::Cone { f, height, .. } => within(f.local(p)[2], *height, LINEAR_TRIM_TOL),
            Self::Sphere { f, r, lon, lat } => {
                let l = f.local(p);
                let n = norm(l).max(1e-300);
                let latitude = (l[2] / n).clamp(-1.0, 1.0).asin().to_degrees();
                let rho = l[0].hypot(l[1]);
                (angle_in(l[1].atan2(l[0]).to_degrees(), *lon, 1e-7) || rho < 1e-9 * r)
                    && within(latitude, *lat, 1e-7)
            }
            Self::Torus {
                f,
                major_r,
                major,
                minor,
                ..
            } => {
                let l = f.local(p);
                let rho = l[0].hypot(l[1]);
                angle_in(l[1].atan2(l[0]).to_degrees(), *major, 1e-7)
                    && angle_in(l[2].atan2(rho - major_r).to_degrees(), *minor, 1e-7)
            }
        }
    }

    /// A ball holding the patch: centre and radius.
    pub fn bound(&self) -> ([f64; 3], f64) {
        match self {
            Self::Plane { f, u, v } => {
                let c = f.world([(u[0] + u[1]) / 2.0, (v[0] + v[1]) / 2.0, 0.0]);
                (c, (u[1] - u[0]).hypot(v[1] - v[0]) / 2.0)
            }
            Self::Cylinder { f, r, height, .. } => {
                let c = f.world([0.0, 0.0, (height[0] + height[1]) / 2.0]);
                (c, r.hypot((height[1] - height[0]) / 2.0))
            }
            Self::Cone { f, tan, height } => {
                let top = height[0].abs().max(height[1].abs());
                (f.o, top * (1.0 + tan.abs()))
            }
            Self::Sphere { f, r, .. } => (f.o, *r),
            Self::Torus {
                f,
                major_r,
                minor_r,
                ..
            } => (f.o, major_r + minor_r),
        }
    }

    /// The parameter rectangle.
    fn parameters(&self) -> Option<[[f64; 2]; 2]> {
        Some(match self {
            Self::Plane { u, v, .. } => [*u, *v],
            Self::Cylinder { angle, height, .. } => [*angle, *height],
            Self::Sphere { lon, lat, .. } => [*lon, *lat],
            Self::Cone { .. } | Self::Torus { .. } => return None,
        })
    }

    /// The point at parameters `(s, t)` in the corpus's convention.
    fn at(&self, s: f64, t: f64) -> [f64; 3] {
        match self {
            Self::Plane { f, .. } => f.world([s, t, 0.0]),
            Self::Cylinder { f, r, .. } => {
                let a = s.to_radians();
                f.world([r * a.cos(), r * a.sin(), t])
            }
            Self::Sphere { f, r, .. } => {
                let (lo, la) = (s.to_radians(), t.to_radians());
                f.world([
                    r * la.cos() * lo.cos(),
                    r * la.cos() * lo.sin(),
                    r * la.sin(),
                ])
            }
            _ => unreachable!("only coincidence patches have boundary edges"),
        }
    }

    /// Edges of the parameter rectangle for coincidence drawing.
    pub fn boundary(&self) -> Option<[Edge; 4]> {
        let [u, v] = self.parameters()?;
        Some([
            Edge {
                axis: 0,
                end: 0,
                value: u[0],
                range: v,
            },
            Edge {
                axis: 0,
                end: 1,
                value: u[1],
                range: v,
            },
            Edge {
                axis: 1,
                end: 0,
                value: v[0],
                range: u,
            },
            Edge {
                axis: 1,
                end: 1,
                value: v[1],
                range: u,
            },
        ])
    }

    pub fn edge_is_linear(&self, edge: &Edge) -> bool {
        matches!(self, Self::Plane { .. })
            || (matches!(self, Self::Cylinder { .. }) && edge.axis == 0)
    }

    /// The point a fraction `w` along a boundary edge.
    pub fn edge_point(&self, e: &Edge, w: f64) -> [f64; 3] {
        let along = e.range[0] + w * (e.range[1] - e.range[0]);
        if e.axis == 0 {
            self.at(e.value, along)
        } else {
            self.at(along, e.value)
        }
    }
}

/// One boundary edge: a parameter held at `value`, the other over `range`.
pub struct Edge {
    axis: usize,
    end: usize,
    value: f64,
    range: [f64; 2],
}

fn control_net_bound(points: &[[Rational; 3]]) -> Result<([f64; 3], f64), String> {
    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for point in points {
        let point = point.each_ref().map(Rational::to_f64_nearest);
        if !point.iter().all(|x| x.is_finite()) {
            return Err("non-finite spline control point".into());
        }
        for i in 0..3 {
            lo[i] = lo[i].min(point[i]);
            hi[i] = hi[i].max(point[i]);
        }
    }
    let c = std::array::from_fn(|i| (lo[i] + hi[i]) / 2.0);
    Ok((c, norm(sub(hi, lo)) / 2.0))
}
