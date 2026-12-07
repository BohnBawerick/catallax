//! The corpus's finite patches in doubles: membership, bounds and parameters.
//!
//! These follow the corpus's own conventions (`scoring/ssi_geom.py`), so the
//! runner trims Catallax's whole-surface answer to the patch the case means.
//! Adapted from `scoring/ssi_geom.py` under MIT (see `licenses/ssi-corpus-MIT.txt`).

use serde_json::Value;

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

fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = norm(a);
    a.map(|c| c / n)
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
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
    Nurbs(Nurbs),
}

/// A tensor NURBS patch in doubles, for drawing coincident-region boundaries.
pub struct Nurbs {
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    count: [usize; 2],
    // Homogeneous (wx, wy, wz, w), u-major.
    net: Vec<[f64; 4]>,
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

fn full(range: [f64; 2]) -> bool {
    range[1] - range[0] >= 360.0 - 1e-12
}

impl Patch {
    pub fn parse(
        raw: &serde_json::value::RawValue,
        fields: &crate::build::Fields<'_>,
        tangent: bool,
    ) -> Result<Self, String> {
        let spec: Value = serde_json::from_str(raw.get()).map_err(|e| e.to_string())?;
        let spec = &spec;
        let kind = spec["type"].as_str().ok_or("surface without a type")?;
        Ok(match kind {
            "plane" => Self::Plane {
                f: frame(spec, "origin")?,
                u: vector(spec, "u")?,
                v: vector(spec, "v")?,
            },
            "cylinder" => Self::Cylinder {
                f: frame(spec, "origin")?,
                r: number(spec, "radius")?,
                angle: vector(spec, "angle")?,
                height: vector(spec, "height")?,
            },
            "cone" => Self::Cone {
                f: frame(spec, "apex")?,
                tan: crate::build::cone_slope(fields, tangent)?.to_f64_nearest(),
                height: vector(spec, "height")?,
            },
            "sphere" => Self::Sphere {
                f: frame(spec, "center")?,
                r: number(spec, "radius")?,
                lon: vector(spec, "lon")?,
                lat: vector(spec, "lat")?,
            },
            "torus" => Self::Torus {
                f: frame(spec, "center")?,
                major_r: number(spec, "R")?,
                minor_r: number(spec, "r")?,
                major: vector(spec, "major")?,
                minor: vector(spec, "minor")?,
            },
            "nurbs" => Self::Nurbs(Nurbs::parse(spec)?),
            other => return Err(format!("unknown surface type {other}")),
        })
    }

    /// Membership in the trimmed patch, with the corpus's tolerances. A
    /// NURBS patch is always whole, and Catallax's answer is already finite.
    pub fn inside(&self, p: [f64; 3]) -> bool {
        match self {
            Self::Plane { f, u, v } => {
                let l = f.local(p);
                within(l[0], *u, 1e-9) && within(l[1], *v, 1e-9)
            }
            Self::Cylinder {
                f, angle, height, ..
            } => {
                let l = f.local(p);
                angle_in(l[1].atan2(l[0]).to_degrees(), *angle, 1e-7) && within(l[2], *height, 1e-9)
            }
            Self::Cone { f, height, .. } => within(f.local(p)[2], *height, 1e-9),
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
            Self::Nurbs(_) => true,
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
            Self::Nurbs(n) => n.bound(),
        }
    }

    /// The parameter rectangle, and which directions close on themselves.
    fn parameters(&self) -> ([[f64; 2]; 2], [bool; 2]) {
        match self {
            Self::Plane { u, v, .. } => ([*u, *v], [false, false]),
            Self::Cylinder { angle, height, .. } => ([*angle, *height], [full(*angle), false]),
            Self::Cone { height, .. } => ([[0.0, 360.0], *height], [true, false]),
            Self::Sphere { lon, lat, .. } => ([*lon, *lat], [full(*lon), false]),
            Self::Torus { major, minor, .. } => ([*major, *minor], [full(*major), full(*minor)]),
            Self::Nurbs(n) => (n.domain(), [false, false]),
        }
    }

    /// The point at parameters `(s, t)` in the corpus's convention.
    fn at(&self, s: f64, t: f64) -> [f64; 3] {
        match self {
            Self::Plane { f, .. } => f.world([s, t, 0.0]),
            Self::Cylinder { f, r, .. } => {
                let a = s.to_radians();
                f.world([r * a.cos(), r * a.sin(), t])
            }
            Self::Cone { f, tan, .. } => {
                let a = s.to_radians();
                f.world([t * tan * a.cos(), t * tan * a.sin(), t])
            }
            Self::Sphere { f, r, .. } => {
                let (lo, la) = (s.to_radians(), t.to_radians());
                f.world([
                    r * la.cos() * lo.cos(),
                    r * la.cos() * lo.sin(),
                    r * la.sin(),
                ])
            }
            Self::Torus {
                f,
                major_r,
                minor_r,
                ..
            } => {
                let (a, b) = (s.to_radians(), t.to_radians());
                let rho = major_r + minor_r * b.cos();
                f.world([rho * a.cos(), rho * a.sin(), minor_r * b.sin()])
            }
            Self::Nurbs(n) => n.at(s, t),
        }
    }

    /// The patch's boundary edges: no seam of a closed direction, no edge
    /// that collapses to a point, and no edge glued to another one.
    pub fn boundary(&self) -> Vec<Edge> {
        let ([u, v], closed) = self.parameters();
        let mut edges = Vec::new();
        if !closed[0] {
            edges.push(Edge {
                axis: 0,
                value: u[0],
                range: v,
            });
            edges.push(Edge {
                axis: 0,
                value: u[1],
                range: v,
            });
        }
        if !closed[1] {
            edges.push(Edge {
                axis: 1,
                value: v[0],
                range: u,
            });
            edges.push(Edge {
                axis: 1,
                value: v[1],
                range: u,
            });
        }
        let size = self.bound().1.max(1e-300);
        let polyline = |e: &Edge| -> Vec<[f64; 3]> {
            (0..=64)
                .map(|k| self.edge_point(e, f64::from(k) / 64.0))
                .collect()
        };
        let lines: Vec<_> = edges.iter().map(polyline).collect();
        let length = |l: &Vec<[f64; 3]>| l.windows(2).map(|w| norm(sub(w[1], w[0]))).sum::<f64>();
        let same = |a: &Vec<[f64; 3]>, b: &Vec<[f64; 3]>| {
            a.iter()
                .zip(b)
                .all(|(p, q)| norm(sub(*p, *q)) <= 1e-9 * size)
                || a.iter()
                    .zip(b.iter().rev())
                    .all(|(p, q)| norm(sub(*p, *q)) <= 1e-9 * size)
        };
        let mut kept = Vec::new();
        for (i, edge) in edges.into_iter().enumerate() {
            if length(&lines[i]) <= 1e-9 * size {
                continue;
            }
            if lines
                .iter()
                .enumerate()
                .any(|(j, other)| j != i && same(&lines[i], other))
            {
                continue;
            }
            kept.push(edge);
        }
        kept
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

    /// Membership of a point of the patch's own surface, for coincident
    /// regions: a NURBS patch is tested by its nearest point.
    pub fn holds(&self, p: [f64; 3]) -> bool {
        match self {
            Self::Nurbs(n) => n.distance(p) <= 1e-9 * n.bound().1.max(1e-300),
            _ => self.inside(p),
        }
    }
}

/// One boundary edge: a parameter held at `value`, the other over `range`.
pub struct Edge {
    axis: usize,
    value: f64,
    range: [f64; 2],
}

impl Nurbs {
    fn parse(spec: &Value) -> Result<Self, String> {
        let degree = vector::<2>(spec, "degree")?.map(|d| d as usize);
        let list = |key: &str| -> Result<Vec<f64>, String> {
            spec[key]
                .as_array()
                .ok_or_else(|| format!("missing {key}"))?
                .iter()
                .map(|x| {
                    x.as_f64()
                        .ok_or_else(|| format!("{key} holds a non-number"))
                })
                .collect()
        };
        let knots = [list("knots_u")?, list("knots_v")?];
        let count = [number(spec, "nu")? as usize, number(spec, "nv")? as usize];
        let weights = list("weights")?;
        let points = spec["points"].as_array().ok_or("missing points")?;
        if count.contains(&0)
            || count[0].checked_mul(count[1]) != Some(points.len())
            || weights.len() != points.len()
        {
            return Err("control net size does not match nu * nv".into());
        }
        let mut net = Vec::with_capacity(points.len());
        for (p, w) in points.iter().zip(&weights) {
            let [x, y, z] = numbers::<3>(p)?;
            net.push([w * x, w * y, w * z, *w]);
        }
        Ok(Self {
            degree,
            knots,
            count,
            net,
        })
    }

    fn domain(&self) -> [[f64; 2]; 2] {
        std::array::from_fn(|axis| {
            let k = &self.knots[axis];
            [k[self.degree[axis]], k[k.len() - 1 - self.degree[axis]]]
        })
    }

    fn bound(&self) -> ([f64; 3], f64) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for h in &self.net {
            for i in 0..3 {
                lo[i] = lo[i].min(h[i] / h[3]);
                hi[i] = hi[i].max(h[i] / h[3]);
            }
        }
        let c = std::array::from_fn(|i| (lo[i] + hi[i]) / 2.0);
        (c, norm(sub(hi, lo)) / 2.0)
    }

    fn basis(&self, axis: usize, t: f64) -> (usize, Vec<f64>) {
        let p = self.degree[axis];
        let k = &self.knots[axis];
        let n = self.count[axis];
        let mut span = p;
        while span + 1 < n && t >= k[span + 1] {
            span += 1;
        }
        let mut basis = vec![0.0; p + 1];
        basis[0] = 1.0;
        let mut left = vec![0.0; p + 1];
        let mut right = vec![0.0; p + 1];
        for j in 1..=p {
            left[j] = t - k[span + 1 - j];
            right[j] = k[span + j] - t;
            let mut saved = 0.0;
            for r in 0..j {
                let temp = basis[r] / (right[r + 1] + left[j - r]);
                basis[r] = saved + right[r + 1] * temp;
                saved = left[j - r] * temp;
            }
            basis[j] = saved;
        }
        (span, basis)
    }

    /// Distance from `p` to the patch: a grid seed, then clamped
    /// Gauss-Newton steps with difference derivatives.
    fn distance(&self, p: [f64; 3]) -> f64 {
        let [du, dv] = self.domain();
        let clamp = |x: f64, r: [f64; 2]| x.clamp(r[0], r[1]);
        let gap = |u: f64, v: f64| norm(sub(self.at(u, v), p));
        let mut best = (f64::INFINITY, du[0], dv[0]);
        for i in 0..=24 {
            for j in 0..=24 {
                let u = du[0] + (du[1] - du[0]) * f64::from(i) / 24.0;
                let v = dv[0] + (dv[1] - dv[0]) * f64::from(j) / 24.0;
                let d = gap(u, v);
                if d < best.0 {
                    best = (d, u, v);
                }
            }
        }
        let (_, mut u, mut v) = best;
        for _ in 0..60 {
            let hu = 1e-7 * (du[1] - du[0]);
            let hv = 1e-7 * (dv[1] - dv[0]);
            let s = self.at(u, v);
            let su = self.at(clamp(u + hu, du), v);
            let sv = self.at(u, clamp(v + hv, dv));
            let a = sub(su, s).map(|c| c / hu);
            let b = sub(sv, s).map(|c| c / hv);
            let r = sub(p, s);
            let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
            let (ar, br) = (dot(a, r), dot(b, r));
            let det = aa * bb - ab * ab;
            if det.abs() < 1e-300 {
                break;
            }
            let step_u = (bb * ar - ab * br) / det;
            let step_v = (aa * br - ab * ar) / det;
            let (nu, nv) = (clamp(u + step_u, du), clamp(v + step_v, dv));
            if (nu - u).abs() < 1e-15 * (du[1] - du[0]) && (nv - v).abs() < 1e-15 * (dv[1] - dv[0])
            {
                break;
            }
            (u, v) = (nu, nv);
        }
        gap(u, v)
    }

    fn at(&self, u: f64, v: f64) -> [f64; 3] {
        let (su, bu) = self.basis(0, u);
        let (sv, bv) = self.basis(1, v);
        let mut h = [0.0; 4];
        for (i, nu) in bu.iter().enumerate() {
            for (j, nv) in bv.iter().enumerate() {
                let row = su - self.degree[0] + i;
                let col = sv - self.degree[1] + j;
                let c = self.net[row * self.count[1] + col];
                for k in 0..4 {
                    h[k] += nu * nv * c[k];
                }
            }
        }
        [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
    }
}
