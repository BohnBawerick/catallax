//! Plain curves and surfaces that a file stores as freeform ones: a cylinder written
//! as a spline surface, a circle written as a spline curve. An exact build takes the
//! plain ones, and takes no freeform face that closes on itself.
//!
//! A shape is fitted to samples of the spline and taken only where every sample is on
//! it within [`ON_IT`]. The exact build then judges the body as it judges any file.
use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational};

use super::{Curve, Geometry, KnotData, ParsedStep, SplineCurve, SplineSurface, Surface};
use crate::ImportRefusal;
use crate::part21::{Entity, Graph, Name, Param};

/// How far a sample of a spline may be from the plain shape that stands for it, in
/// millimetres: the rounding of the numbers a file writes, and no approximation.
pub(crate) const ON_IT: f64 = 1e-8;
/// Samples taken between two knots in each direction.
const PER_SPAN: usize = 5;

pub(crate) type V = [f64; 3];

fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn scale(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V) -> f64 {
    libm::sqrt(dot(a, a))
}
fn unit(a: V) -> Option<V> {
    let long = norm(a);
    (long > 1e-12).then(|| scale(a, 1.0 / long))
}

/// The eigenvectors of a symmetric matrix, by Jacobi's turns, with the one of the
/// least eigenvalue first.
fn eigen<const N: usize>(mut m: [[f64; N]; N]) -> [[f64; N]; N] {
    let mut v: [[f64; N]; N] = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)));
    for _ in 0..60 {
        for p in 0..N {
            for q in p + 1..N {
                if m[p][q].abs() <= 1e-18 * (m[p][p].abs() + m[q][q].abs()) {
                    continue;
                }
                let theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                let t = theta.signum() / (theta.abs() + libm::sqrt(theta * theta + 1.0));
                let c = 1.0 / libm::sqrt(t * t + 1.0);
                let s = t * c;
                for k in 0..N {
                    let (a, b) = (m[k][p], m[k][q]);
                    (m[k][p], m[k][q]) = (c * a - s * b, s * a + c * b);
                }
                for k in 0..N {
                    let (a, b) = (m[p][k], m[q][k]);
                    (m[p][k], m[q][k]) = (c * a - s * b, s * a + c * b);
                }
                for row in &mut v {
                    let (a, b) = (row[p], row[q]);
                    (row[p], row[q]) = (c * a - s * b, s * a + c * b);
                }
            }
        }
    }
    let mut order: [usize; N] = std::array::from_fn(|i| i);
    order.sort_by(|a, b| m[*a][*a].total_cmp(&m[*b][*b]));
    order.map(|k| std::array::from_fn(|i| v[i][k]))
}

/// The solution of a symmetric positive system, where it has one.
fn solve<const N: usize>(mut m: [[f64; N]; N], mut b: [f64; N]) -> Option<[f64; N]> {
    let size = m.iter().flatten().fold(0.0f64, |most, x| most.max(x.abs()));
    for c in 0..N {
        let pivot = (c..N).max_by(|a, z| m[*a][c].abs().total_cmp(&m[*z][c].abs()))?;
        if m[pivot][c].abs() <= 1e-10 * size {
            return None;
        }
        m.swap(c, pivot);
        b.swap(c, pivot);
        for r in c + 1..N {
            let f = m[r][c] / m[c][c];
            let from = m[c];
            for (x, y) in m[r].iter_mut().zip(from) {
                *x -= f * y;
            }
            b[r] -= f * b[c];
        }
    }
    let mut x = [0.0; N];
    for r in (0..N).rev() {
        let known: f64 = (r + 1..N).map(|k| m[r][k] * x[k]).sum();
        x[r] = (b[r] - known) / m[r][r];
    }
    Some(x)
}

/// The circle nearest places in a plane: its centre and radius.
fn circle_through(places: &[[f64; 2]]) -> Option<([f64; 2], f64)> {
    let mut m = [[0.0; 3]; 3];
    let mut b = [0.0; 3];
    for p in places {
        let row = [p[0], p[1], 1.0];
        let value = p[0] * p[0] + p[1] * p[1];
        for i in 0..3 {
            b[i] += row[i] * value;
            for j in 0..3 {
                m[i][j] += row[i] * row[j];
            }
        }
    }
    let [d, e, f] = solve(m, b)?;
    let centre = [0.5 * d, 0.5 * e];
    let square = f + centre[0] * centre[0] + centre[1] * centre[1];
    (square > 0.0).then(|| (centre, libm::sqrt(square)))
}

/// Two directions square to a third and to each other.
fn frame(axis: V) -> Option<[V; 2]> {
    let least = (0..3).min_by(|a, b| axis[*a].abs().total_cmp(&axis[*b].abs()))?;
    let mut other = [0.0; 3];
    other[least] = 1.0;
    let x = unit(sub(other, scale(axis, dot(other, axis))))?;
    Some([x, cross(axis, x)])
}

/// A spline along one parameter, in homogeneous coordinates.
struct Knots {
    degree: usize,
    at: Vec<f64>,
}

impl Knots {
    fn new(degree: usize, data: &KnotData, controls: usize) -> Option<Self> {
        let KnotData::Explicit(times, values, _) = data else {
            return None;
        };
        let at: Vec<f64> = times
            .iter()
            .zip(values)
            .flat_map(|(n, x)| std::iter::repeat_n(x.to_f64_nearest(), *n))
            .collect();
        (degree >= 1 && controls > degree && at.len() == controls + degree + 1)
            .then_some(Self { degree, at })
    }

    /// Parameters over each span, both its ends among them.
    fn spread_over(&self, steps: usize) -> Vec<f64> {
        let within = &self.at[self.degree..self.at.len() - self.degree];
        within
            .windows(2)
            .filter(|w| w[1] > w[0])
            .flat_map(|w| {
                (0..=steps).map(move |k| w[0] + (w[1] - w[0]) * k as f64 / steps as f64)
            })
            .collect()
    }

    /// The parameters sampled: inside each span, and none at an end of one.
    fn samples(&self) -> Vec<f64> {
        let within = &self.at[self.degree..self.at.len() - self.degree];
        within
            .windows(2)
            .filter(|w| w[1] > w[0])
            .flat_map(|w| {
                (0..PER_SPAN)
                    .map(move |k| w[0] + (w[1] - w[0]) * (k as f64 + 0.5) / PER_SPAN as f64)
            })
            .collect()
    }

    /// The derivative of a row of controls along this parameter: its own knots and
    /// controls, in homogeneous coordinates.
    fn derivative(&self, controls: &[[f64; 4]]) -> (Self, Vec<[f64; 4]>) {
        let p = self.degree;
        let steps = controls
            .windows(2)
            .enumerate()
            .map(|(i, pair)| {
                let wide = self.at[i + p + 1] - self.at[i + 1];
                let over = if wide > 0.0 { p as f64 / wide } else { 0.0 };
                std::array::from_fn(|k| over * (pair[1][k] - pair[0][k]))
            })
            .collect();
        let at = self.at[1..self.at.len() - 1].to_vec();
        (Self { degree: p - 1, at }, steps)
    }

    /// The point of a row of controls at a parameter, by de Boor's steps.
    fn point(&self, controls: &[[f64; 4]], t: f64) -> [f64; 4] {
        let p = self.degree;
        let last = controls.len() - 1;
        let span = (p..last).find(|i| t < self.at[i + 1]).unwrap_or(last);
        let mut d: Vec<[f64; 4]> = controls[span - p..=span].to_vec();
        for r in 1..=p {
            for j in (r..=p).rev() {
                let i = span - p + j;
                let wide = self.at[i + p + 1 - r] - self.at[i];
                let a = if wide > 0.0 {
                    (t - self.at[i]) / wide
                } else {
                    0.0
                };
                d[j] = std::array::from_fn(|k| (1.0 - a) * d[j - 1][k] + a * d[j][k]);
            }
        }
        d[p]
    }
}

fn plain(h: [f64; 4]) -> V {
    [h[0] / h[3], h[1] / h[3], h[2] / h[3]]
}

/// For each face of a file that was written as a plain shape, places of its spline,
/// by the face's name.
pub(crate) type SplinePlaces = BTreeMap<String, Vec<V>>;

/// Places on a surface with the normal at each, and where the surface lies.
type SurfaceSamples = (Vec<(V, V)>, Spread);

/// Where a spline lies and how large it is: the middle of its control points and
/// how far the farthest is from it. A fit is made about the one in units of the
/// other, so that a part far from the origin, or very small or large, is fitted as
/// well as one at it.
struct Spread {
    middle: V,
    size: f64,
}

impl Spread {
    /// Takes weighted controls about their middle, in units of their size.
    fn take(controls: &mut [&mut [f64; 4]]) -> Option<Self> {
        let count = controls.len() as f64;
        let middle = scale(
            controls
                .iter()
                .fold([0.0; 3], |sum, h| add(sum, plain(**h))),
            1.0 / count,
        );
        let size = (controls.iter())
            .map(|h| norm(sub(plain(**h), middle)))
            .fold(0.0, f64::max);
        if size <= 0.0 || !size.is_finite() {
            return None;
        }
        for h in controls {
            let w = h[3];
            for k in 0..3 {
                h[k] = (h[k] - middle[k] * w) / size;
            }
        }
        Some(Self { middle, size })
    }

    fn place(&self, p: V) -> V {
        add(self.middle, scale(p, self.size))
    }
}

/// What a surface is, by its samples.
enum Shape {
    Plane {
        origin: V,
        axis: V,
    },
    Sphere {
        centre: V,
        radius: f64,
    },
    Cylinder {
        origin: V,
        axis: V,
        radius: f64,
    },
    Cone {
        origin: V,
        axis: V,
        radius: f64,
        angle: f64,
    },
    Torus {
        centre: V,
        axis: V,
        major: f64,
        minor: f64,
    },
}

impl Shape {
    /// The surface where the spline lies, from one fitted about its middle.
    fn placed(self, spread: &Spread) -> Self {
        let size = spread.size;
        match self {
            Self::Plane { origin, axis } => Self::Plane {
                origin: spread.place(origin),
                axis,
            },
            Self::Sphere { centre, radius } => Self::Sphere {
                centre: spread.place(centre),
                radius: radius * size,
            },
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => Self::Cylinder {
                origin: spread.place(origin),
                axis,
                radius: radius * size,
            },
            Self::Cone {
                origin,
                axis,
                radius,
                angle,
            } => Self::Cone {
                origin: spread.place(origin),
                axis,
                radius: radius * size,
                angle,
            },
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => Self::Torus {
                centre: spread.place(centre),
                axis,
                major: major * size,
                minor: minor * size,
            },
        }
    }

    /// How far a place is from the surface, and the surface's outward way there.
    fn at(&self, p: V) -> (f64, Option<V>) {
        match *self {
            Self::Plane { origin, axis } => (dot(sub(p, origin), axis), Some(axis)),
            Self::Sphere { centre, radius } => {
                let out = sub(p, centre);
                (norm(out) - radius, unit(out))
            }
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let from = sub(p, origin);
                let out = sub(from, scale(axis, dot(from, axis)));
                (norm(out) - radius, unit(out))
            }
            Self::Cone {
                origin,
                axis,
                radius,
                angle,
            } => {
                let from = sub(p, origin);
                let height = dot(from, axis);
                let out = sub(from, scale(axis, height));
                let (s, c) = libm::sincos(angle);
                let off = (norm(out) - radius - height * s / c) * c;
                let way = unit(out).map(|out| sub(scale(out, c), scale(axis, s)));
                (off, way)
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let from = sub(p, centre);
                let Some(out) = unit(sub(from, scale(axis, dot(from, axis)))) else {
                    return (f64::INFINITY, None);
                };
                let tube = sub(from, scale(out, major));
                (norm(tube) - minor, unit(tube))
            }
        }
    }

    fn values(&self) -> [f64; 8] {
        let mut out = [0.0; 8];
        let mut put = |at: usize, x: &[f64]| out[at..at + x.len()].copy_from_slice(x);
        match *self {
            Self::Plane { origin, axis } => {
                put(0, &origin);
                put(3, &axis);
            }
            Self::Sphere { centre, radius } => {
                put(0, &centre);
                put(6, &[radius]);
            }
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                put(0, &origin);
                put(3, &axis);
                put(6, &[radius]);
            }
            Self::Cone {
                origin,
                axis,
                radius,
                angle,
            } => {
                put(0, &origin);
                put(3, &axis);
                put(6, &[radius, angle]);
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                put(0, &centre);
                put(3, &axis);
                put(6, &[major, minor]);
            }
        }
        out
    }

    /// The surface of the same kind with these values, its axis of length one.
    fn with(&self, x: [f64; 8]) -> Option<Self> {
        let origin = [x[0], x[1], x[2]];
        let axis = [x[3], x[4], x[5]];
        Some(match self {
            Self::Plane { .. } => Self::Plane {
                origin,
                axis: unit(axis)?,
            },
            Self::Sphere { .. } => Self::Sphere {
                centre: origin,
                radius: x[6],
            },
            Self::Cylinder { .. } => Self::Cylinder {
                origin,
                axis: unit(axis)?,
                radius: x[6],
            },
            Self::Cone { .. } => Self::Cone {
                origin,
                axis: unit(axis)?,
                radius: x[6],
                angle: x[7],
            },
            Self::Torus { .. } => Self::Torus {
                centre: origin,
                axis: unit(axis)?,
                major: x[6],
                minor: x[7],
            },
        })
    }

    /// The surface moved nearer to the places by Gauss and Newton's steps. A fit
    /// from the normals alone loses figures on a short arc.
    fn refined(self, places: &[(V, V)]) -> Self {
        let far = |s: &Self| {
            places
                .iter()
                .map(|(p, _)| s.at(*p).0.abs())
                .fold(0.0, f64::max)
        };
        let mut best = self;
        for _ in 0..4 {
            let x = best.values();
            let mut m = [[0.0; 8]; 8];
            let mut b = [0.0; 8];
            let step = 1e-6;
            for (p, _) in places {
                let r = best.at(*p).0;
                let row: [f64; 8] = std::array::from_fn(|i| {
                    let off = |by: f64| {
                        let mut moved = x;
                        moved[i] += by;
                        best.with(moved).map_or(r, |s| s.at(*p).0)
                    };
                    (off(step) - off(-step)) / (2.0 * step)
                });
                for i in 0..8 {
                    b[i] -= row[i] * r;
                    for j in 0..8 {
                        m[i][j] += row[i] * row[j];
                    }
                }
            }
            // A value that moves no place, as a point along an axis, stays.
            let most = (0..8).map(|i| m[i][i]).fold(0.0, f64::max);
            for (i, row) in m.iter_mut().enumerate() {
                row[i] += 1e-8 * most + 1e-30;
            }
            let Some(by) = solve(m, b) else { break };
            let moved = std::array::from_fn(|i| x[i] + by[i]);
            match best.with(moved) {
                Some(next) if far(&next) < far(&best) => best = next,
                _ => break,
            }
        }
        best
    }

    /// The surface with each of its values the shortest decimal that is within the
    /// tolerance in the file's units, where every place is on that surface too. A
    /// file writes a far coordinate with few figures after the point, and the exact
    /// build holds some pairs of curve and surface to exact equality.
    fn rounded(self, places: &[(V, V)], spread: &Spread, unit_mm: f64) -> Self {
        let mut values = self.values();
        for (i, value) in values.iter_mut().enumerate() {
            let (per, near) = match i {
                3..=5 => (1.0, ON_IT / spread.size / 4.0),
                7 if matches!(self, Self::Cone { .. }) => (1.0, ON_IT / spread.size / 4.0),
                _ => (unit_mm, SNAP),
            };
            *value = snapped(*value / per, near / per) * per;
        }
        let holds = |s: &Self| {
            places
                .iter()
                .all(|(p, _)| s.at(spread.place(*p)).0.abs() <= ON_IT)
        };
        self.with(values).filter(holds).unwrap_or(self)
    }

    fn holds(&self, places: &[(V, V)], within: f64) -> bool {
        places.iter().all(|(p, _)| self.at(*p).0.abs() <= within)
    }

    /// The first plain surface that has every place, with its normals.
    fn of(places: &[(V, V)], within: f64) -> Option<Self> {
        let count = places.len() as f64;
        let middle = scale(
            places.iter().fold([0.0; 3], |sum, (p, _)| add(sum, *p)),
            1.0 / count,
        );
        let mean = scale(
            places.iter().fold([0.0; 3], |sum, (_, n)| add(sum, *n)),
            1.0 / count,
        );
        let flat = unit(mean).map(|axis| Self::Plane {
            origin: middle,
            axis,
        });
        if let Some(flat) = flat.filter(|s| s.holds(places, within)) {
            return Some(flat);
        }
        // The normals of a ball meet at one point.
        let mut m = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for (p, n) in places {
            for i in 0..3 {
                for j in 0..3 {
                    let off = f64::from(i == j) - n[i] * n[j];
                    m[i][j] += off;
                    b[i] += off * (p[j] - middle[j]);
                }
            }
        }
        if let Some(x) = solve(m, b) {
            let centre = add(middle, x);
            let radius = places
                .iter()
                .map(|(p, _)| norm(sub(*p, centre)))
                .sum::<f64>()
                / count;
            let ball = Self::Sphere { centre, radius };
            if ball.holds(places, within) {
                return Some(ball);
            }
        }
        // Those of a cylinder are all square to one direction.
        let mut all = [[0.0; 3]; 3];
        let mut apart = [[0.0; 3]; 3];
        for (_, n) in places {
            let from = sub(*n, mean);
            for i in 0..3 {
                for j in 0..3 {
                    all[i][j] += n[i] * n[j];
                    apart[i][j] += from[i] * from[j];
                }
            }
        }
        if let Some(round) = Self::about(places, middle, eigen(all)[0], within) {
            return Some(round);
        }
        // Those of a cone lean alike from one direction, and its tangent planes meet
        // at its tip.
        let axis = eigen(apart)[0];
        let mut m = [[0.0; 3]; 3];
        let mut b = [0.0; 3];
        for (p, n) in places {
            let value = dot(*n, sub(*p, middle));
            for i in 0..3 {
                b[i] += n[i] * value;
                for j in 0..3 {
                    m[i][j] += n[i] * n[j];
                }
            }
        }
        if let (Some(x), Some(axis)) = (solve(m, b), unit(axis)) {
            let tip = add(middle, x);
            // The axis goes from the tip toward the surface, which widens that way.
            let height = places
                .iter()
                .map(|(p, _)| dot(sub(*p, tip), axis))
                .sum::<f64>()
                / count;
            let axis = if height < 0.0 {
                scale(axis, -1.0)
            } else {
                axis
            };
            let height = height.abs();
            let across = places
                .iter()
                .map(|(p, _)| {
                    let from = sub(*p, tip);
                    norm(sub(from, scale(axis, dot(from, axis))))
                })
                .sum::<f64>()
                / count;
            let angle = libm::atan2(across, height);
            let cone = Self::Cone {
                origin: add(tip, scale(axis, height)),
                axis,
                radius: across,
                angle,
            };
            if angle > 1e-6 && cone.holds(places, within) {
                return Some(cone);
            }
        }
        Self::ring(places, middle, within)
    }

    /// The cylinder about a direction.
    fn about(places: &[(V, V)], middle: V, axis: V, within: f64) -> Option<Self> {
        let axis = unit(axis)?;
        let [x, y] = frame(axis)?;
        let flat: Vec<[f64; 2]> = places
            .iter()
            .map(|(p, _)| [dot(sub(*p, middle), x), dot(sub(*p, middle), y)])
            .collect();
        let (centre, radius) = circle_through(&flat)?;
        let origin = add(middle, add(scale(x, centre[0]), scale(y, centre[1])));
        let round = Self::Cylinder {
            origin,
            axis,
            radius,
        };
        round.holds(places, within).then_some(round)
    }

    /// The ring whose axis every normal meets.
    fn ring(places: &[(V, V)], middle: V, within: f64) -> Option<Self> {
        let size = places
            .iter()
            .map(|(p, _)| norm(sub(*p, middle)))
            .fold(0.0, f64::max);
        if size <= 0.0 {
            return None;
        }
        // A line of direction d and moment m meets the normal at p along n where
        // d . (p x n) + n . m is nothing.
        let mut m = [[0.0; 6]; 6];
        for (p, n) in places {
            let around = cross(scale(sub(*p, middle), 1.0 / size), *n);
            let row = [around[0], around[1], around[2], n[0], n[1], n[2]];
            for i in 0..6 {
                for j in 0..6 {
                    m[i][j] += row[i] * row[j];
                }
            }
        }
        let line = eigen(m)[0];
        let along = [line[0], line[1], line[2]];
        let moment = [line[3], line[4], line[5]];
        let long = dot(along, along);
        let axis = unit(along)?;
        let on = add(middle, scale(cross(along, moment), size / long));
        let flat: Vec<[f64; 2]> = places
            .iter()
            .map(|(p, _)| {
                let from = sub(*p, on);
                let height = dot(from, axis);
                [norm(sub(from, scale(axis, height))), height]
            })
            .collect();
        let (tube, minor) = circle_through(&flat)?;
        let ring = Self::Torus {
            centre: add(on, scale(axis, tube[1])),
            axis,
            major: tube[0],
            minor,
        };
        (tube[0] > minor && ring.holds(places, within)).then_some(ring)
    }
}

/// The subset of a file being rewritten, and the next free entity number.
struct Rewrite {
    graph: Graph,
    next: u64,
}

/// A number as a file writes it, to fifteen figures, so that what a file wrote as 5
/// is 5 again.
fn number(x: f64) -> Param {
    let short: f64 = format!("{x:.14e}").parse().unwrap_or(x);
    let short = if short.abs() < 1e-14 { 0.0 } else { short };
    Param::number(&format!("{short:?}"))
}

/// How far a rounded length may be from the fitted one, in millimetres. A short arc
/// or a narrow band says little of its centre and radius, and the rounded shape is
/// taken only where every sample is on it all the same.
const SNAP: f64 = 100.0 * ON_IT;

/// A circle's centre, axis and radius, each the shortest decimal near it in the
/// file's units, where every sample is on that circle too.
fn rounded_circle(fitted: (V, V, f64), places: &[V], spread: &Spread, unit_mm: f64) -> (V, V, f64) {
    let (centre, axis, radius) = fitted;
    let length = |x: f64| snapped(x / unit_mm, SNAP / unit_mm) * unit_mm;
    let centre = centre.map(length);
    let Some(axis_near) = unit(axis.map(|x| snapped(x, ON_IT / spread.size / 4.0))) else {
        return fitted;
    };
    let radius = length(radius);
    let holds = places.iter().all(|p| {
        let from = sub(spread.place(*p), centre);
        dot(from, axis_near).abs() <= ON_IT
            && (norm(sub(from, scale(axis_near, dot(from, axis_near)))) - radius).abs() <= ON_IT
    });
    if holds {
        (centre, axis_near, radius)
    } else {
        fitted
    }
}

/// The shortest decimal no farther than `near` from a fitted number.
fn snapped(x: f64, near: f64) -> f64 {
    (0..=12)
        .map(|figures| {
            let grid = libm::pow(10.0, f64::from(figures));
            (x * grid).round() / grid
        })
        .find(|short| (short - x).abs() <= near)
        .map_or(x, |short| if short == 0.0 { 0.0 } else { short })
}

fn entity(kind: &str, args: Vec<Param>) -> Entity {
    Entity {
        parts: vec![(Name::from(kind), args)],
    }
}

fn label() -> Param {
    Param::Str("".into())
}

impl Rewrite {
    fn add(&mut self, kind: &str, args: Vec<Param>) -> Param {
        let id = self.next;
        self.next += 1;
        self.graph.insert(id, entity(kind, args));
        Param::Ref(id)
    }

    fn triple(&mut self, kind: &str, value: V, per_unit: f64) -> Param {
        let list = value.map(|x| number(x / per_unit)).to_vec();
        self.add(kind, vec![label(), Param::List(list)])
    }

    fn placement(&mut self, origin: V, axis: V, toward: V, unit_mm: f64) -> Param {
        let origin = self.triple("CARTESIAN_POINT", origin, unit_mm);
        let axis = self.triple("DIRECTION", axis, 1.0);
        let toward = self.triple("DIRECTION", toward, 1.0);
        self.add("AXIS2_PLACEMENT_3D", vec![label(), origin, axis, toward])
    }
}

impl ParsedStep {
    /// The control points of a spline in millimetres, weighted.
    fn weighted(
        &self,
        controls: &[u64],
        weights: Option<&[Rational]>,
        unit_mm: f64,
        dec: &mut Decider,
    ) -> Result<Vec<[f64; 4]>, ImportRefusal> {
        controls
            .iter()
            .enumerate()
            .map(|(i, id)| {
                let p = self.coordinates64(*id, dec)?;
                let w = weights.map_or(1.0, |w| w[i].to_f64_nearest());
                Ok([
                    p[0] * unit_mm * w,
                    p[1] * unit_mm * w,
                    p[2] * unit_mm * w,
                    w,
                ])
            })
            .collect()
    }

    /// Samples of a spline surface, about its middle in units of its size: places
    /// and the way its parameters turn there.
    fn surface_samples(
        &self,
        s: &SplineSurface,
        unit_mm: f64,
        dec: &mut Decider,
    ) -> Result<Option<SurfaceSamples>, ImportRefusal> {
        let (nu, nv) = (s.controls.len(), s.controls.first().map_or(0, Vec::len));
        let (Some(u), Some(v)) = (
            Knots::new(s.degree[0], &s.knots[0], nu),
            Knots::new(s.degree[1], &s.knots[1], nv),
        ) else {
            return Ok(None);
        };
        let mut rows = Vec::with_capacity(nu);
        for (i, row) in s.controls.iter().enumerate() {
            let weights = s.weights.as_ref().map(|w| w[i].as_slice());
            rows.push(self.weighted(row, weights, unit_mm, dec)?);
        }
        let mut all: Vec<&mut [f64; 4]> = rows.iter_mut().flatten().collect();
        let Some(spread) = Spread::take(&mut all) else {
            return Ok(None);
        };
        let (us, vs) = (u.samples(), v.samples());
        dec.charge_work((us.len() * vs.len() * nu) as u64)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let across: Vec<_> = rows.iter().map(|row| v.derivative(row)).collect();
        let mut places = Vec::with_capacity(us.len() * vs.len());
        for &b in &vs {
            let column: Vec<[f64; 4]> = rows.iter().map(|row| v.point(row, b)).collect();
            let crossing: Vec<[f64; 4]> = across.iter().map(|(k, row)| k.point(row, b)).collect();
            let (along, steps) = u.derivative(&column);
            for &a in &us {
                let h = u.point(&column, a);
                let place = plain(h);
                // The derivative of the quotient.
                let slope = |d: [f64; 4]| {
                    let d = sub([d[0], d[1], d[2]], scale(place, d[3]));
                    unit(scale(d, 1.0 / h[3]))
                };
                let (Some(x), Some(y)) =
                    (slope(along.point(&steps, a)), slope(u.point(&crossing, a)))
                else {
                    continue;
                };
                if let Some(normal) = unit(cross(x, y)) {
                    places.push((place, normal));
                }
            }
        }
        Ok((places.len() >= 9).then_some((places, spread)))
    }

    /// Places all over a spline surface, its edges among them, in millimetres, as
    /// built bodies are: what the finished body is held to.
    fn spline_places(
        &self,
        s: &SplineSurface,
        unit_mm: f64,
        dec: &mut Decider,
    ) -> Result<Vec<V>, ImportRefusal> {
        const ACROSS: usize = 16;
        let (nu, nv) = (s.controls.len(), s.controls.first().map_or(0, Vec::len));
        let (Some(u), Some(v)) = (
            Knots::new(s.degree[0], &s.knots[0], nu),
            Knots::new(s.degree[1], &s.knots[1], nv),
        ) else {
            return Ok(Vec::new());
        };
        let mut rows = Vec::with_capacity(nu);
        for (i, row) in s.controls.iter().enumerate() {
            let weights = s.weights.as_ref().map(|w| w[i].as_slice());
            rows.push(self.weighted(row, weights, unit_mm, dec)?);
        }
        let (us, vs) = (u.spread_over(ACROSS), v.spread_over(ACROSS));
        dec.charge_work((us.len() * vs.len() * nu) as u64)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let mut places = Vec::with_capacity(us.len() * vs.len());
        for &b in &vs {
            let column: Vec<[f64; 4]> = rows.iter().map(|row| v.point(row, b)).collect();
            for &a in &us {
                places.push(plain(u.point(&column, a)));
            }
        }
        Ok(places)
    }

    /// The plain surface a spline is, written into `out` in place of entity `id`, and
    /// whether its normal is against the spline's.
    fn plain_surface(
        &self,
        id: u64,
        s: &SplineSurface,
        unit_mm: f64,
        radians: bool,
        out: &mut Rewrite,
        dec: &mut Decider,
    ) -> Result<Option<bool>, ImportRefusal> {
        let Some((places, spread)) = self.surface_samples(s, unit_mm, dec)? else {
            return Ok(None);
        };
        let within = ON_IT / spread.size;
        let Some(shape) = Shape::of(&places, within) else {
            return Ok(None);
        };
        let shape = shape.refined(&places);
        if !shape.holds(&places, within) {
            return Ok(None);
        }
        let (p, n) = places[places.len() / 2];
        let Some(outward) = shape.at(p).1 else {
            return Ok(None);
        };
        let written = match shape.placed(&spread).rounded(&places, &spread, unit_mm) {
            Shape::Plane { origin, axis } => {
                let Some([x, _]) = frame(axis) else {
                    return Ok(None);
                };
                let place = out.placement(origin, axis, x, unit_mm);
                entity("PLANE", vec![label(), place])
            }
            Shape::Sphere { centre, radius } => {
                let place = out.placement(centre, [0.0, 0.0, 1.0], [1.0, 0.0, 0.0], unit_mm);
                entity(
                    "SPHERICAL_SURFACE",
                    vec![label(), place, number(radius / unit_mm)],
                )
            }
            Shape::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let Some([x, _]) = frame(axis) else {
                    return Ok(None);
                };
                let place = out.placement(origin, axis, x, unit_mm);
                entity(
                    "CYLINDRICAL_SURFACE",
                    vec![label(), place, number(radius / unit_mm)],
                )
            }
            Shape::Cone {
                origin,
                axis,
                radius,
                angle,
            } => {
                let Some([x, _]) = frame(axis).filter(|_| radians) else {
                    return Ok(None);
                };
                let place = out.placement(origin, axis, x, unit_mm);
                let args = vec![label(), place, number(radius / unit_mm), number(angle)];
                entity("CONICAL_SURFACE", args)
            }
            Shape::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let Some([x, _]) = frame(axis) else {
                    return Ok(None);
                };
                let place = out.placement(centre, axis, x, unit_mm);
                let args = vec![
                    label(),
                    place,
                    number(major / unit_mm),
                    number(minor / unit_mm),
                ];
                entity("TOROIDAL_SURFACE", args)
            }
        };
        out.graph.insert(id, written);
        Ok(Some(dot(outward, n) < 0.0))
    }

    /// The line or circle a spline curve is, written into `out` in place of entity
    /// `id`, going the way the spline goes.
    fn plain_curve(
        &self,
        id: u64,
        s: &SplineCurve,
        unit_mm: f64,
        out: &mut Rewrite,
        dec: &mut Decider,
    ) -> Result<bool, ImportRefusal> {
        let Some(knots) = Knots::new(s.degree, &s.knots, s.controls.len()) else {
            return Ok(false);
        };
        // A curve in the parameters of a surface is left: no edge keeps it.
        let flat = |id: &u64| {
            let point = self.graph.get(id).and_then(|e| e.part("CARTESIAN_POINT"));
            matches!(point.and_then(|p| p.get(1)), Some(Param::List(xs)) if xs.len() < 3)
        };
        if s.controls.first().is_some_and(flat) {
            return Ok(false);
        }
        let mut controls = self.weighted(&s.controls, s.weights.as_deref(), unit_mm, dec)?;
        let mut all: Vec<&mut [f64; 4]> = controls.iter_mut().collect();
        let Some(spread) = Spread::take(&mut all) else {
            return Ok(false);
        };
        let within = ON_IT / spread.size;
        let places: Vec<V> = knots
            .samples()
            .into_iter()
            .map(|t| plain(knots.point(&controls, t)))
            .collect();
        dec.charge_work((places.len() * controls.len()) as u64)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        if places.len() < 3 {
            return Ok(false);
        }
        let start = plain(controls[0]);
        // A line: every control on the one from the first to the farthest.
        let far = controls
            .iter()
            .map(|c| sub(plain(*c), start))
            .max_by(|a, b| norm(*a).total_cmp(&norm(*b)));
        if let Some(way) = far.and_then(unit)
            && controls.iter().all(|c| {
                let from = sub(plain(*c), start);
                norm(sub(from, scale(way, dot(from, way)))) <= within
            })
        {
            let along = |p: V| dot(sub(p, start), way);
            let way = if along(places[places.len() - 1]) < along(places[0]) {
                scale(way, -1.0)
            } else {
                way
            };
            let from = out.triple("CARTESIAN_POINT", spread.place(start), unit_mm);
            let way = out.triple("DIRECTION", way, 1.0);
            let step = out.add("VECTOR", vec![label(), way, number(1.0)]);
            out.graph
                .insert(id, entity("LINE", vec![label(), from, step]));
            return Ok(true);
        }
        let count = places.len() as f64;
        let middle = scale(
            places.iter().fold([0.0; 3], |sum, p| add(sum, *p)),
            1.0 / count,
        );
        let mut m = [[0.0; 3]; 3];
        for p in &places {
            let from = sub(*p, middle);
            for i in 0..3 {
                for j in 0..3 {
                    m[i][j] += from[i] * from[j];
                }
            }
        }
        let Some(axis) = unit(eigen(m)[0]) else {
            return Ok(false);
        };
        let Some([x, y]) = frame(axis) else {
            return Ok(false);
        };
        let flat: Vec<[f64; 2]> = places
            .iter()
            .map(|p| [dot(sub(*p, middle), x), dot(sub(*p, middle), y)])
            .collect();
        let Some((centre, radius)) = circle_through(&flat) else {
            return Ok(false);
        };
        let centre = add(middle, add(scale(x, centre[0]), scale(y, centre[1])));
        let on = |p: V| {
            let from = sub(p, centre);
            dot(from, axis).abs() <= within
                && (norm(sub(from, scale(axis, dot(from, axis)))) - radius).abs() <= within
        };
        if !places.iter().all(|p| on(*p)) {
            return Ok(false);
        }
        // The circle turns the way the spline does.
        let turn: f64 = places
            .windows(2)
            .map(|w| dot(cross(sub(w[0], centre), sub(w[1], centre)), axis))
            .sum();
        let axis = if turn < 0.0 { scale(axis, -1.0) } else { axis };
        let Some(toward) = unit(sub(start, centre)) else {
            return Ok(false);
        };
        let (centre, axis, radius) = rounded_circle(
            (spread.place(centre), axis, radius * spread.size),
            &places,
            &spread,
            unit_mm,
        );
        let place = out.placement(centre, axis, toward, unit_mm);
        let args = vec![label(), place, number(radius / unit_mm)];
        out.graph.insert(id, entity("CIRCLE", args));
        Ok(true)
    }

    /// One body with each spline that is a plain shape written as that shape, or
    /// `None` where the body has none such.
    pub(crate) fn with_plain_shapes(
        &self,
        body: u64,
        unit_mm: &Rational,
        radians: bool,
        dec: &mut Decider,
    ) -> Result<Option<(Self, SplinePlaces)>, ImportRefusal> {
        let unit_mm = unit_mm.to_f64_nearest();
        let graph = self
            .body_alone(body, &self.holders(), dec)
            .map_err(|_| ImportRefusal::ResourceLimit)?;
        let next = graph.keys().next_back().map_or(1, |last| last + 1);
        let mut out = Rewrite { graph, next };
        let splines: Vec<(u64, bool)> = out
            .graph
            .iter()
            .filter_map(|(id, e)| {
                let named = |start: &str| e.parts.iter().any(|(k, _)| k.starts_with(start));
                if named("B_SPLINE_SURFACE") {
                    Some((*id, true))
                } else {
                    named("B_SPLINE_CURVE").then_some((*id, false))
                }
            })
            .collect();
        let (mut turned, mut changed) = (Vec::new(), false);
        let mut written = BTreeMap::new();
        for (id, surface) in splines {
            let geometry = self.geometry(id, dec)?;
            match (surface, geometry) {
                (true, Geometry::Surface(Surface::BSpline(s))) => {
                    if let Some(against) =
                        self.plain_surface(id, &s, unit_mm, radians, &mut out, dec)?
                    {
                        changed = true;
                        if against {
                            turned.push(id);
                        }
                        written.insert(id, self.spline_places(&s, unit_mm, dec)?);
                    }
                }
                (false, Geometry::Curve(Curve::BSpline(s))) => {
                    changed |= self.plain_curve(id, &s, unit_mm, &mut out, dec)?;
                }
                _ => {}
            }
        }
        if !changed {
            return Ok(None);
        }
        // A curve kept with its traces on the faces is taken alone: the traces are in
        // the parameters of the splines. A face whose normal turned is marked anew.
        let kept_with: Vec<(u64, Param)> = out
            .graph
            .iter()
            .filter_map(|(id, e)| {
                let kinds = ["SURFACE_CURVE", "SEAM_CURVE", "INTERSECTION_CURVE"];
                let args = kinds.iter().find_map(|kind| e.part(kind))?;
                args.get(1).map(|curve| (*id, curve.clone()))
            })
            .collect();
        let alone = |id: u64| {
            kept_with
                .iter()
                .find(|(own, _)| *own == id)
                .map(|(_, c)| c.clone())
        };
        for e in out.graph.values_mut() {
            for (kind, args) in &mut e.parts {
                if kind == "EDGE_CURVE"
                    && let Some(Param::Ref(curve)) = args.get(3)
                    && let Some(curve) = alone(*curve)
                {
                    args[3] = curve;
                }
                if (kind == "ADVANCED_FACE" || kind == "FACE_SURFACE")
                    && let Some(Param::Ref(surface)) = args.get(2)
                    && turned.contains(surface)
                    && let Some(Param::Enum(sense)) = args.get(3)
                {
                    let other = if sense == "T" { "F" } else { "T" };
                    args[3] = Param::Enum(Name::from(other));
                }
            }
        }
        // Each face on a spline that was rewritten, with places of the spline.
        let places = out
            .graph
            .iter()
            .filter_map(|(id, e)| {
                let args = e.part("ADVANCED_FACE").or_else(|| e.part("FACE_SURFACE"))?;
                let Some(Param::Ref(surface)) = args.get(2) else {
                    return None;
                };
                let places = written.get(surface)?;
                Some((format!("#{id}"), places.clone()))
            })
            .collect();
        let plain = Self {
            graph: Arc::new(out.graph),
            source: Arc::clone(&self.source),
        };
        Ok(Some((plain, places)))
    }
}
