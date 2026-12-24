//! Curves and surfaces in binary64, with the parameterizations STEP gives them.
//!
//! Angles are radians and lengths millimetres. A frame is right handed and
//! orthonormal.

use std::f64::consts::{PI, TAU};

pub(crate) type V = [f64; 3];
pub(crate) type Uv = [f64; 2];

pub(crate) fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
pub(crate) fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
pub(crate) fn mul(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
pub(crate) fn along(a: V, d: V, s: f64) -> V {
    std::array::from_fn(|i| a[i] + d[i] * s)
}
pub(crate) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(crate) fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(crate) fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
pub(crate) fn dist(a: V, b: V) -> f64 {
    norm(sub(a, b))
}
pub(crate) fn unit(a: V) -> Option<V> {
    let n = norm(a);
    (n.is_finite() && n > 1e-300).then(|| mul(a, 1.0 / n))
}
pub(crate) fn mid(a: V, b: V) -> V {
    std::array::from_fn(|i| 0.5 * (a[i] + b[i]))
}
/// A unit vector square to a unit vector.
pub(crate) fn square_to(z: V) -> V {
    let least = (0..3)
        .min_by(|&a, &b| z[a].abs().total_cmp(&z[b].abs()))
        .expect("three axes");
    let mut e = [0.0; 3];
    e[least] = 1.0;
    unit(cross(z, e)).expect("a unit vector and an axis away from it")
}

/// An axis-aligned box.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Bounds {
    pub low: V,
    pub high: V,
}
impl Bounds {
    pub const EMPTY: Self = Self {
        low: [f64::INFINITY; 3],
        high: [f64::NEG_INFINITY; 3],
    };
    pub fn take(&mut self, p: V) {
        for i in 0..3 {
            self.low[i] = self.low[i].min(p[i]);
            self.high[i] = self.high[i].max(p[i]);
        }
    }
    pub fn join(&mut self, other: &Self) {
        if other.low[0] <= other.high[0] {
            self.take(other.low);
            self.take(other.high);
        }
    }
    pub fn grown(mut self, by: f64) -> Self {
        for i in 0..3 {
            self.low[i] -= by;
            self.high[i] += by;
        }
        self
    }
    pub fn meets(&self, other: &Self) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }
    pub fn overlap(&self, other: &Self) -> Self {
        Self {
            low: std::array::from_fn(|i| self.low[i].max(other.low[i])),
            high: std::array::from_fn(|i| self.high[i].min(other.high[i])),
        }
    }
    pub fn corners(&self) -> [V; 8] {
        std::array::from_fn(|i| {
            std::array::from_fn(|k| {
                if i >> k & 1 == 1 {
                    self.high[k]
                } else {
                    self.low[k]
                }
            })
        })
    }
    pub fn holds(&self, p: V) -> bool {
        (0..3).all(|i| p[i] >= self.low[i] && p[i] <= self.high[i])
    }
    pub fn size(&self) -> f64 {
        if self.low[0] > self.high[0] {
            0.0
        } else {
            dist(self.low, self.high)
        }
    }
    /// The parameters of a line inside the box.
    pub fn clip(&self, origin: V, dir: V) -> Option<[f64; 2]> {
        let mut range = [f64::NEG_INFINITY, f64::INFINITY];
        for i in 0..3 {
            if dir[i].abs() < 1e-14 {
                if origin[i] < self.low[i] || origin[i] > self.high[i] {
                    return None;
                }
                continue;
            }
            let a = (self.low[i] - origin[i]) / dir[i];
            let b = (self.high[i] - origin[i]) / dir[i];
            range[0] = range[0].max(a.min(b));
            range[1] = range[1].min(a.max(b));
        }
        (range[0] <= range[1]).then_some(range)
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub(crate) struct Frame {
    pub o: V,
    pub x: V,
    pub y: V,
    pub z: V,
}
impl Frame {
    /// A frame from an origin, an axis and a direction near its x axis.
    pub fn new(o: V, z: V, x: Option<V>) -> Option<Self> {
        let z = unit(z)?;
        let x = x
            .and_then(|x| unit(along(x, z, -dot(x, z))))
            .unwrap_or_else(|| square_to(z));
        Some(Self {
            o,
            x,
            y: cross(z, x),
            z,
        })
    }
    pub fn local(&self, p: V) -> V {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    pub fn point(&self, l: V) -> V {
        add(self.o, self.vector(l))
    }
    pub fn vector(&self, l: V) -> V {
        std::array::from_fn(|i| l[0] * self.x[i] + l[1] * self.y[i] + l[2] * self.z[i])
    }
}

/// The span of a clamped or unclamped knot vector that holds `t`.
fn span(degree: usize, knots: &[f64], count: usize, t: f64) -> usize {
    let (mut low, mut high) = (degree, count);
    if t >= knots[count] {
        let mut s = count - 1;
        while s > degree && knots[s] >= knots[s + 1] {
            s -= 1;
        }
        return s;
    }
    if t <= knots[degree] {
        let mut s = degree;
        while s + 1 < count && knots[s] >= knots[s + 1] {
            s += 1;
        }
        return s;
    }
    while high - low > 1 {
        let middle = (low + high) / 2;
        if t < knots[middle] {
            high = middle;
        } else {
            low = middle;
        }
    }
    low
}

/// The basis functions of one span and their first derivatives (Piegl and
/// Tiller, "The NURBS Book", algorithm A2.3 to the first derivative).
fn basis(degree: usize, knots: &[f64], s: usize, t: f64) -> (Vec<f64>, Vec<f64>) {
    let mut rows = vec![vec![1.0f64]];
    for d in 1..=degree {
        let last = &rows[d - 1];
        let mut row = vec![0.0; d + 1];
        for (i, value) in last.iter().enumerate() {
            let a = knots[s + 1 + i - d];
            let b = knots[s + 1 + i];
            let width = b - a;
            if width > 0.0 {
                row[i] += value * (b - t) / width;
                row[i + 1] += value * (t - a) / width;
            }
        }
        rows.push(row);
    }
    let mut slopes = vec![0.0; degree + 1];
    if degree > 0 {
        for (i, value) in rows[degree - 1].iter().enumerate() {
            let width = knots[s + 1 + i] - knots[s + 1 + i - degree];
            if width > 0.0 {
                slopes[i] -= degree as f64 * value / width;
                slopes[i + 1] += degree as f64 * value / width;
            }
        }
    }
    (rows.pop().expect("a row"), slopes)
}

/// A point a fitted curve goes through, with its derivatives before and after.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Node<const D: usize> {
    pub t: f64,
    pub p: [f64; D],
    pub d: [[f64; D]; 2],
}

/// A spline curve with controls of `D` coordinates and a full knot vector.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Spline<const D: usize> {
    pub degree: usize,
    pub knots: Vec<f64>,
    pub controls: Vec<[f64; D]>,
    pub weights: Option<Vec<f64>>,
}
impl<const D: usize> Spline<D> {
    pub fn domain(&self) -> [f64; 2] {
        [self.knots[self.degree], self.knots[self.controls.len()]]
    }
    pub fn at(&self, t: f64) -> ([f64; D], [f64; D]) {
        let [low, high] = self.domain();
        let t = t.clamp(low, high);
        let s = span(self.degree, &self.knots, self.controls.len(), t);
        let (n, m) = basis(self.degree, &self.knots, s, t);
        let (mut p, mut d) = ([0.0; D], [0.0; D]);
        let (mut w, mut dw) = (0.0, 0.0);
        for i in 0..=self.degree {
            let at = s - self.degree + i;
            let weight = self.weights.as_ref().map_or(1.0, |w| w[at]);
            for k in 0..D {
                p[k] += n[i] * weight * self.controls[at][k];
                d[k] += m[i] * weight * self.controls[at][k];
            }
            w += n[i] * weight;
            dw += m[i] * weight;
        }
        let point: [f64; D] = std::array::from_fn(|k| p[k] / w);
        (point, std::array::from_fn(|k| (d[k] - point[k] * dw) / w))
    }
    /// The cubic through points with their derivatives: the one a node is
    /// reached with, and the one it is left with. They differ at a corner.
    pub fn hermite(nodes: &[Node<D>]) -> Self {
        let mut knots = vec![nodes[0].t; 4];
        let mut controls = vec![nodes[0].p];
        for (i, pair) in nodes.windows(2).enumerate() {
            let (a, b) = (&pair[0], &pair[1]);
            let third = (b.t - a.t) / 3.0;
            controls.push(std::array::from_fn(|k| a.p[k] + a.d[1][k] * third));
            controls.push(std::array::from_fn(|k| b.p[k] - b.d[0][k] * third));
            knots.extend([b.t, b.t]);
            let size: f64 = b.d[0].iter().map(|x| x.abs()).sum();
            let corner = (0..D).any(|k| (b.d[0][k] - b.d[1][k]).abs() > 1e-6 * size);
            if corner && i + 2 < nodes.len() {
                controls.push(b.p);
                knots.push(b.t);
            }
        }
        controls.push(nodes[nodes.len() - 1].p);
        let end = nodes[nodes.len() - 1].t;
        knots.extend([end, end]);
        Self {
            degree: 3,
            knots,
            controls,
            weights: None,
        }
    }
    /// The part between two parameters of one span, as Bezier controls in
    /// homogeneous coordinates: the blossom of the span at the two ends.
    pub fn piece(&self, [a, b]: [f64; 2]) -> Vec<[f64; 4]>
    where
        [f64; D]: Into<[f64; 3]>,
    {
        let n = self.degree;
        let s = span(n, &self.knots, self.controls.len(), 0.5 * (a + b));
        (0..=n)
            .map(|i| {
                let mut row: Vec<[f64; 4]> = (s - n..=s)
                    .map(|at| {
                        let w = self.weights.as_ref().map_or(1.0, |w| w[at]);
                        let [x, y, z]: [f64; 3] = self.controls[at].into();
                        [x * w, y * w, z * w, w]
                    })
                    .collect();
                for step in 1..=n {
                    let t = if step <= n - i { a } else { b };
                    row = (0..row.len() - 1)
                        .map(|j| {
                            let at = s - n + step + j;
                            let (low, high) = (self.knots[at], self.knots[at + n + 1 - step]);
                            let share = (t - low) / (high - low);
                            std::array::from_fn(|k| {
                                (1.0 - share) * row[j][k] + share * row[j + 1][k]
                            })
                        })
                        .collect();
                }
                row[0]
            })
            .collect()
    }
    /// The part of a smooth cubic between two parameters, as a curve by itself.
    pub fn part(&self, range: [f64; 2]) -> Self {
        let nodes: Vec<Node<D>> = self
            .breaks(range)
            .into_iter()
            .map(|t| {
                let (p, d) = self.at(t);
                Node { t, p, d: [d, d] }
            })
            .collect();
        Self::hermite(&nodes)
    }
    /// The same closed curve from another of its points: a patch of one row
    /// ([`Patch::rolled`]).
    pub fn rolled(&self, start: f64) -> Self
    where
        [f64; D]: Into<[f64; 3]> + From<[f64; 3]>,
    {
        let patch = Patch {
            degree: [self.degree, 0],
            knots: [self.knots.clone(), vec![0.0, 1.0]],
            controls: self.controls.iter().map(|c| vec![(*c).into()]).collect(),
            weights: self
                .weights
                .as_ref()
                .map(|w| w.iter().map(|w| vec![*w]).collect()),
            samples: Samples::default(),
        }
        .rolled(0, start);
        let [knots, _] = patch.knots;
        Self {
            degree: self.degree,
            knots,
            controls: patch.controls.iter().map(|row| row[0].into()).collect(),
            weights: patch.weights.map(|w| w.iter().map(|row| row[0]).collect()),
        }
    }
    /// The distinct knots inside a range, with its ends.
    pub fn breaks(&self, range: [f64; 2]) -> Vec<f64> {
        let mut out = vec![range[0]];
        for &k in &self.knots {
            if k > out[out.len() - 1] + 1e-12 * (1.0 + k.abs()) && k < range[1] {
                out.push(k);
            }
        }
        out.push(range[1]);
        out
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Curve {
    Line { o: V, d: V },
    Ellipse { f: Frame, a: f64, b: f64 },
    Hyperbola { f: Frame, a: f64, b: f64 },
    Parabola { f: Frame, focal: f64 },
    Spline(Spline<3>),
}

impl Curve {
    pub fn circle(f: Frame, r: f64) -> Self {
        Self::Ellipse { f, a: r, b: r }
    }
    pub fn radius(&self) -> Option<f64> {
        match self {
            Self::Ellipse { a, b, .. } if a.total_cmp(b).is_eq() => Some(*a),
            _ => None,
        }
    }
    /// The point and its first derivative.
    pub fn at(&self, t: f64) -> (V, V) {
        match self {
            Self::Line { o, d } => (along(*o, *d, t), *d),
            Self::Ellipse { f, a, b } => {
                let (s, c) = libm::sincos(t);
                (f.point([a * c, b * s, 0.0]), f.vector([-a * s, b * c, 0.0]))
            }
            Self::Hyperbola { f, a, b } => {
                let (s, c) = (libm::sinh(t), libm::cosh(t));
                (f.point([a * c, b * s, 0.0]), f.vector([a * s, b * c, 0.0]))
            }
            Self::Parabola { f, focal } => (
                f.point([focal * t * t, 2.0 * focal * t, 0.0]),
                f.vector([2.0 * focal * t, 2.0 * focal, 0.0]),
            ),
            Self::Spline(s) => {
                let [low, high] = s.domain();
                let (p, d) = s.at(t);
                // Past its ends a spline runs on along its end tangent.
                if t < low {
                    (along(p, d, t - low), d)
                } else if t > high {
                    (along(p, d, t - high), d)
                } else {
                    (p, d)
                }
            }
        }
    }
    pub fn point(&self, t: f64) -> V {
        self.at(t).0
    }
    pub fn tangent(&self, t: f64) -> Option<V> {
        unit(self.at(t).1)
    }
    pub fn period(&self) -> Option<f64> {
        matches!(self, Self::Ellipse { .. }).then_some(TAU)
    }
    /// The parameter of the nearest point, by Newton steps from a start.
    pub fn refine(&self, p: V, start: f64, range: Option<[f64; 2]>) -> f64 {
        let clamp = |t: f64| range.map_or(t, |[a, b]| t.clamp(a, b));
        let mut t = clamp(start);
        let mut best = (dist(self.point(t), p), t);
        for _ in 0..30 {
            let (q, d) = self.at(t);
            let speed = dot(d, d);
            if speed <= 0.0 {
                break;
            }
            let h = 1e-5 * (1.0 + t.abs());
            let second = mul(sub(self.at(t + h).1, self.at(t - h).1), 0.5 / h);
            let off = sub(q, p);
            let slope = dot(off, d);
            let curve = speed + dot(off, second);
            let step = slope / if curve > 0.25 * speed { curve } else { speed };
            let next = clamp(t - step);
            let moved = (next - t).abs();
            t = next;
            let gap = dist(self.point(t), p);
            if gap < best.0 {
                best = (gap, t);
            }
            // Where the numbers are large, their last digit is a longer step.
            let last = 4.0 * f64::EPSILON * p.iter().map(|x| x.abs()).fold(0.0, f64::max);
            if moved * speed.sqrt() < last.max(1e-13) {
                break;
            }
        }
        best.1
    }
    /// The parameter of the nearest point of the whole curve, on the branch
    /// nearest `near` for a closed one.
    pub fn project(&self, p: V, near: f64) -> f64 {
        let turn = |t: f64| t + ((near - t) / TAU).round() * TAU;
        match self {
            Self::Line { o, d } => dot(sub(p, *o), *d) / dot(*d, *d),
            Self::Ellipse { f, a, b } => {
                let l = f.local(p);
                if a.total_cmp(b).is_eq() {
                    return turn(libm::atan2(l[1], l[0]));
                }
                let start = libm::atan2(l[1] * a, l[0] * b);
                let mut best = (f64::INFINITY, start);
                for k in 0..4 {
                    let t = self.refine(p, start + f64::from(k) * PI / 2.0, None);
                    let gap = dist(self.point(t), p);
                    if gap < best.0 - 1e-14 {
                        best = (gap, t);
                    }
                }
                turn(best.1)
            }
            Self::Hyperbola { f, b, .. } => self.refine(p, libm::asinh(f.local(p)[1] / b), None),
            Self::Parabola { f, focal } => self.refine(p, f.local(p)[1] / (2.0 * focal), None),
            Self::Spline(s) => {
                let range = s.domain();
                let breaks = s.breaks(range);
                let mut best = (f64::INFINITY, range[0]);
                for pair in breaks.windows(2) {
                    for k in 0..=6 {
                        let t = pair[0] + (pair[1] - pair[0]) * f64::from(k) / 6.0;
                        let gap = dist(self.point(t), p);
                        if gap < best.0 {
                            best = (gap, t);
                        }
                    }
                }
                let t = self.refine(p, best.1, Some(range));
                // A closed curve goes on past its joint: near it, the other
                // end may hold the nearest point.
                let joint = self.point(range[0]);
                if dist(joint, self.point(range[1])) > 1e-9 {
                    return t;
                }
                let step = 1e-3 * (range[1] - range[0]);
                [range[0] + step, range[1] - step]
                    .into_iter()
                    .map(|start| self.refine(p, start, Some(range)))
                    .chain([t])
                    .min_by(|a, b| dist(self.point(*a), p).total_cmp(&dist(self.point(*b), p)))
                    .expect("three candidates")
            }
        }
    }
    /// The curve grown about the origin, at the same parameters.
    pub fn scaled(&self, s: f64) -> Self {
        let at = |f: &Frame| Frame {
            o: mul(f.o, s),
            ..*f
        };
        match self {
            Self::Line { o, d } => Self::Line {
                o: mul(*o, s),
                d: mul(*d, s),
            },
            Self::Ellipse { f, a, b } => Self::Ellipse {
                f: at(f),
                a: a * s,
                b: b * s,
            },
            Self::Hyperbola { f, a, b } => Self::Hyperbola {
                f: at(f),
                a: a * s,
                b: b * s,
            },
            Self::Parabola { f, focal } => Self::Parabola {
                f: at(f),
                focal: focal * s,
            },
            Self::Spline(spline) => Self::Spline(Spline {
                controls: spline.controls.iter().map(|c| mul(*c, s)).collect(),
                ..spline.clone()
            }),
        }
    }
    /// The curve over a range as a spline through the same points, which may
    /// run through them at another speed. `None` for a line.
    pub fn as_spline(&self, [low, high]: [f64; 2]) -> Option<Spline<3>> {
        // A conic between two of its points is a rational quadratic (Piegl and
        // Tiller, "The NURBS Book", section 7.3).
        let conic = |step: f64, middle: &dyn Fn(f64, f64) -> (V, f64)| {
            let n = ((high - low) / step).ceil().max(1.0) as usize;
            let at = |k: usize| low + (high - low) * k as f64 / n as f64;
            let mut out = Spline {
                degree: 2,
                knots: vec![low; 3],
                controls: vec![self.point(low)],
                weights: None,
            };
            let mut weights = vec![1.0];
            for k in 0..n {
                let (p, w) = middle(at(k), at(k + 1));
                out.controls.extend([p, self.point(at(k + 1))]);
                weights.extend([w, 1.0]);
                out.knots.extend([at(k + 1); 2]);
            }
            out.knots.push(high);
            out.weights = Some(weights);
            out
        };
        Some(match self {
            Self::Line { .. } => return None,
            Self::Spline(s) => s.clone(),
            Self::Ellipse { f, a, b } => conic(std::f64::consts::FRAC_PI_2, &|s, t| {
                let ((sin, cos), w) = (libm::sincos(0.5 * (s + t)), libm::cos(0.5 * (t - s)));
                (f.point([a * cos / w, b * sin / w, 0.0]), w)
            }),
            Self::Hyperbola { f, a, b } => conic(1.0, &|s, t| {
                let (m, w) = (0.5 * (s + t), libm::cosh(0.5 * (t - s)));
                (
                    f.point([a * libm::cosh(m) / w, b * libm::sinh(m) / w, 0.0]),
                    w,
                )
            }),
            Self::Parabola { f, focal } => conic(f64::INFINITY, &|s, t| {
                (f.point([focal * s * t, focal * (s + t), 0.0]), 1.0)
            }),
        })
    }
    /// The length of the curve's part between two parameters, by its chords.
    pub fn length(&self, range: [f64; 2]) -> f64 {
        let ends = [range[0].min(range[1]), range[0].max(range[1])];
        let points: Vec<V> = self
            .samples(ends)
            .into_iter()
            .map(|t| self.point(t))
            .collect();
        points.windows(2).map(|w| dist(w[0], w[1])).sum()
    }
    /// Parameters to measure a curve's part at: 17 evenly spaced, and for a
    /// spline four steps to every span.
    pub fn samples(&self, range: [f64; 2]) -> Vec<f64> {
        let breaks = match self {
            Self::Spline(s) => s.breaks(range),
            _ => range.to_vec(),
        };
        let steps = 4.max(16usize.div_ceil(breaks.len() - 1));
        let mut out = vec![range[0]];
        for pair in breaks.windows(2) {
            out.extend(
                (1..=steps).map(|k| pair[0] + (pair[1] - pair[0]) * k as f64 / steps as f64),
            );
        }
        out
    }
    /// Parameters that a chord follows the curve between, to a sagitta.
    pub fn stations(&self, range: [f64; 2], sag: f64) -> Vec<f64> {
        let breaks = match self {
            Self::Line { .. } => return vec![range[0], range[1]],
            Self::Ellipse { a, b, .. } => {
                let r = a.max(*b);
                let step = 2.0 * libm::acos((1.0 - sag / r).clamp(0.93, 1.0 - 1e-12));
                let n = ((range[1] - range[0]) / step).ceil().max(2.0) as usize;
                return (0..=n)
                    .map(|i| range[0] + (range[1] - range[0]) * i as f64 / n as f64)
                    .collect();
            }
            Self::Spline(s) if s.degree == 1 => return s.breaks(range),
            Self::Spline(s) => s.breaks(range),
            _ => {
                let n = 8;
                (0..=n)
                    .map(|i| range[0] + (range[1] - range[0]) * f64::from(i) / f64::from(n))
                    .collect()
            }
        };
        let mut out = vec![breaks[0]];
        for pair in breaks.windows(2) {
            let mut stack = vec![(pair[0], pair[1], 0)];
            while let Some((a, b, depth)) = stack.pop() {
                let (pa, pb) = (self.point(a), self.point(b));
                let off = [0.25, 0.5, 0.75]
                    .map(|s| {
                        let q = self.point(a + (b - a) * s);
                        let d = sub(pb, pa);
                        let l = dot(d, d);
                        let at = if l > 0.0 {
                            (dot(sub(q, pa), d) / l).clamp(0.0, 1.0)
                        } else {
                            0.0
                        };
                        dist(q, along(pa, d, at))
                    })
                    .into_iter()
                    .fold(0.0, f64::max);
                if depth < 9 && (off > sag || depth < 1) {
                    let m = 0.5 * (a + b);
                    stack.push((m, b, depth + 1));
                    stack.push((a, m, depth + 1));
                } else {
                    out.push(b);
                }
            }
        }
        out
    }
}

/// A tensor product spline with full knot vectors and u-major controls.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct Patch {
    pub degree: [usize; 2],
    pub knots: [Vec<f64>; 2],
    pub controls: Vec<Vec<V>>,
    pub weights: Option<Vec<Vec<f64>>>,
    pub samples: Samples,
}

/// A piece of a patch that is nearly flat, in a box that holds it.
#[derive(Clone, Copy, Debug)]
struct Cell {
    bounds: Bounds,
    part: [[f64; 2]; 2],
}
impl Cell {
    fn middle(&self) -> Uv {
        self.part.map(|[a, b]| 0.5 * (a + b))
    }
}

/// The pieces of a patch that a search for a foot goes through, and whether
/// the patch closes on itself in each direction. Read once.
#[derive(Clone, Debug, Default)]
pub(crate) struct Samples {
    cells: std::sync::OnceLock<Vec<Cell>>,
    closed: std::sync::OnceLock<[bool; 2]>,
    poles: std::sync::OnceLock<Vec<V>>,
}

impl PartialEq for Samples {
    /// They follow from the patch, so they never tell two patches apart.
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Patch {
    pub fn domain(&self) -> [[f64; 2]; 2] {
        let count = [self.controls.len(), self.controls[0].len()];
        std::array::from_fn(|i| [self.knots[i][self.degree[i]], self.knots[i][count[i]]])
    }
    pub fn at(&self, uv: Uv) -> (V, V, V) {
        let domain = self.domain();
        let count = [self.controls.len(), self.controls[0].len()];
        let mut spans = [0; 2];
        let mut rows = Vec::with_capacity(2);
        for i in 0..2 {
            let t = uv[i].clamp(domain[i][0], domain[i][1]);
            spans[i] = span(self.degree[i], &self.knots[i], count[i], t);
            rows.push(basis(self.degree[i], &self.knots[i], spans[i], t));
        }
        let mut sums = [[0.0f64; 4]; 3];
        for i in 0..=self.degree[0] {
            let a = spans[0] - self.degree[0] + i;
            for j in 0..=self.degree[1] {
                let b = spans[1] - self.degree[1] + j;
                let w = self.weights.as_ref().map_or(1.0, |w| w[a][b]);
                let p = self.controls[a][b];
                let h = [p[0] * w, p[1] * w, p[2] * w, w];
                let factors = [
                    rows[0].0[i] * rows[1].0[j],
                    rows[0].1[i] * rows[1].0[j],
                    rows[0].0[i] * rows[1].1[j],
                ];
                for (sum, factor) in sums.iter_mut().zip(factors) {
                    for k in 0..4 {
                        sum[k] += factor * h[k];
                    }
                }
            }
        }
        let w = sums[0][3];
        let p: V = std::array::from_fn(|k| sums[0][k] / w);
        let du = std::array::from_fn(|k| (sums[1][k] - p[k] * sums[1][3]) / w);
        let dv = std::array::from_fn(|k| (sums[2][k] - p[k] * sums[2][3]) / w);
        (p, du, dv)
    }
}

impl Patch {
    /// Whether the patch meets itself along the two borders of each direction.
    pub fn closed(&self) -> [bool; 2] {
        *self.samples.closed.get_or_init(|| {
            // Both borders of a direction are splines on the same knots, so
            // they are one curve where they meet in every smooth piece.
            let d = self.domain();
            [0, 1].map(|i| {
                let j = 1 - i;
                let mut breaks = vec![d[j][0]];
                breaks.extend(
                    self.knots[j]
                        .iter()
                        .filter(|k| **k > d[j][0] && **k < d[j][1]),
                );
                breaks.push(d[j][1]);
                breaks.dedup();
                let steps = self.degree[j] + 1;
                breaks.windows(2).all(|w| {
                    (0..=steps).all(|k| {
                        let t = w[0] + (w[1] - w[0]) * k as f64 / steps as f64;
                        let at = |x: f64| if i == 0 { [x, t] } else { [t, x] };
                        dist(self.at(at(d[i][0])).0, self.at(at(d[i][1])).0) < 1e-6
                    })
                })
            })
        })
    }
    /// The points that whole sides of the patch shrink to. The parameter along
    /// such a side has no value there.
    pub fn poles(&self) -> &[V] {
        self.samples.poles.get_or_init(|| {
            let (first, last) = (&self.controls[0], &self.controls[self.controls.len() - 1]);
            let ends = |row: &Vec<V>| [row[0], row[row.len() - 1]];
            let sides = [
                first.clone(),
                last.clone(),
                self.controls.iter().map(|row| ends(row)[0]).collect(),
                self.controls.iter().map(|row| ends(row)[1]).collect(),
            ];
            sides
                .into_iter()
                .filter(|side: &Vec<V>| side.iter().all(|p| dist(*p, side[0]) < 1e-7))
                .map(|side| side[0])
                .collect()
        })
    }
    /// The same closed surface with its borders in direction `i` moved to
    /// `cut`. The old seam becomes an inner knot of full multiplicity.
    pub fn rolled(&self, i: usize, cut: f64) -> Self {
        let p = self.degree[i];
        let [from, to] = self.domain()[i];
        // The control points along direction `i`, one row at a time.
        let [m, n] = [self.controls.len(), self.controls[0].len()];
        let [rows, length] = if i == 0 { [n, m] } else { [m, n] };
        let place = |row: usize, k: usize| if i == 0 { (k, row) } else { (row, k) };
        let mut knots = Vec::new();
        let mut out = Vec::with_capacity(rows);
        for row in 0..rows {
            let mut line: Vec<[f64; 4]> = (0..length)
                .map(|k| {
                    let (a, b) = place(row, k);
                    let (q, w) = (
                        self.controls[a][b],
                        self.weights.as_ref().map_or(1.0, |w| w[a][b]),
                    );
                    [q[0] * w, q[1] * w, q[2] * w, w]
                })
                .collect();
            let mut own = self.knots[i].clone();
            while own.iter().filter(|k| k.total_cmp(&cut).is_eq()).count() < p {
                let k = own.iter().rposition(|k| *k <= cut).expect("a knot below");
                line = (0..=line.len())
                    .map(|j| {
                        if j + p <= k {
                            line[j]
                        } else if j > k {
                            line[j - 1]
                        } else {
                            let a = if own[j + p] > own[j] {
                                ((cut - own[j]) / (own[j + p] - own[j])).clamp(0.0, 1.0)
                            } else {
                                0.0
                            };
                            std::array::from_fn(|c| a * line[j][c] + (1.0 - a) * line[j - 1][c])
                        }
                    })
                    .collect();
                own.insert(k + 1, cut);
            }
            // The control the surface passes through at the cut.
            let first = own
                .iter()
                .position(|k| k.total_cmp(&cut).is_eq())
                .expect("a cut");
            let joint = first - 1;
            let scale = line[line.len() - 1][3] / line[0][3];
            let mut turned = line[joint..].to_vec();
            turned.extend(line[1..=joint].iter().map(|c| c.map(|x| x * scale)));
            out.push(turned);
            knots = vec![cut; p + 1];
            knots.extend(own.iter().filter(|k| **k > cut && **k < to));
            knots.extend(vec![to; p]);
            let on = to - from;
            knots.extend(
                own.iter()
                    .filter(|k| **k > from && **k < cut)
                    .map(|k| k + on),
            );
            knots.extend(vec![cut + on; p + 1]);
        }
        let length = out[0].len();
        let [m, n] = if i == 0 {
            [length, rows]
        } else {
            [rows, length]
        };
        let read = |a: usize, b: usize| if i == 0 { out[b][a] } else { out[a][b] };
        let grid = |a: usize| (0..n).map(move |b| read(a, b));
        let mut both = self.knots.clone();
        both[i] = knots;
        Self {
            degree: self.degree,
            knots: both,
            controls: (0..m)
                .map(|a| {
                    grid(a)
                        .map(|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]])
                        .collect()
                })
                .collect(),
            weights: Some((0..m).map(|a| grid(a).map(|c| c[3]).collect()).collect()),
            samples: Samples::default(),
        }
    }
    /// The control points of the patch over a part of one knot span in each
    /// direction, as that part's own Bezier patch (Ramshaw, "Blossoming",
    /// 1987). The part lies in their hull.
    fn net(&self, spans: [usize; 2], part: [[f64; 2]; 2]) -> Vec<Vec<V>> {
        let [p, q] = self.degree;
        let blossom = |i: usize, mut d: Vec<[f64; 4]>, high: usize| {
            let (degree, knots, s) = (self.degree[i], &self.knots[i], spans[i]);
            for r in 1..=degree {
                let t = part[i][usize::from(r <= high)];
                for j in (r..=degree).rev() {
                    let (from, to) = (knots[s + j - degree], knots[s + 1 + j - r]);
                    let a = if to > from {
                        (t - from) / (to - from)
                    } else {
                        0.0
                    };
                    d[j] = std::array::from_fn(|k| (1.0 - a) * d[j - 1][k] + a * d[j][k]);
                }
            }
            d[degree]
        };
        let own = |a: usize, b: usize| {
            let (c, w) = (
                self.controls[a][b],
                self.weights.as_ref().map_or(1.0, |w| w[a][b]),
            );
            [c[0] * w, c[1] * w, c[2] * w, w]
        };
        let rows: Vec<Vec<[f64; 4]>> = (0..=p)
            .map(|a| {
                let row: Vec<[f64; 4]> = (0..=q)
                    .map(|b| own(spans[0] - p + a, spans[1] - q + b))
                    .collect();
                (0..=q).map(|high| blossom(1, row.clone(), high)).collect()
            })
            .collect();
        (0..=p)
            .map(|high| {
                (0..=q)
                    .map(|b| {
                        let column: Vec<[f64; 4]> = rows.iter().map(|row| row[b]).collect();
                        let c = blossom(0, column, high);
                        [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
                    })
                    .collect()
            })
            .collect()
    }
    /// The patch in nearly flat pieces.
    fn cells(&self) -> &[Cell] {
        self.samples.cells.get_or_init(|| {
            let count = [self.controls.len(), self.controls[0].len()];
            let spans: [Vec<usize>; 2] = std::array::from_fn(|i| {
                (self.degree[i]..count[i])
                    .filter(|s| self.knots[i][s + 1] > self.knots[i][*s])
                    .collect()
            });
            let mut stack: Vec<([usize; 2], [[f64; 2]; 2], usize)> = Vec::new();
            for &a in &spans[0] {
                for &b in &spans[1] {
                    let part = [
                        [self.knots[0][a], self.knots[0][a + 1]],
                        [self.knots[1][b], self.knots[1][b + 1]],
                    ];
                    stack.push(([a, b], part, 0));
                }
            }
            let mut out = Vec::new();
            while let Some((spans, part, depth)) = stack.pop() {
                let net = self.net(spans, part);
                let mut bounds = Bounds::EMPTY;
                // How far the net bends along each direction: its second
                // differences against its size.
                let mut bend = [0.0f64; 2];
                for (a, row) in net.iter().enumerate() {
                    for (b, c) in row.iter().enumerate() {
                        bounds.take(*c);
                        if a >= 2 {
                            let d = sub(sub(*c, net[a - 1][b]), sub(net[a - 1][b], net[a - 2][b]));
                            bend[0] = bend[0].max(norm(d));
                        }
                        if b >= 2 {
                            let d = sub(sub(*c, row[b - 1]), sub(row[b - 1], row[b - 2]));
                            bend[1] = bend[1].max(norm(d));
                        }
                    }
                }
                let bend: [f64; 2] = std::array::from_fn(|i| {
                    bend[i] * (self.degree[i] * self.degree[i]) as f64 / 8.0
                });
                let i = usize::from(bend[1] > bend[0]);
                let [from, to] = part[i];
                let middle = part.map(|[a, b]| 0.5 * (a + b));
                if bend[i] <= 0.1 * bounds.size() || depth >= 12 {
                    out.push(Cell { bounds, part });
                    continue;
                }
                for half in [[from, middle[i]], [middle[i], to]] {
                    let mut next = part;
                    next[i] = half;
                    stack.push((spans, next, depth + 1));
                }
            }
            out
        })
    }
    /// A box round the patch over a range of its parameters.
    pub fn bounds_over(&self, range: [[f64; 2]; 2]) -> Bounds {
        let mut out = Bounds::EMPTY;
        for cell in self.cells() {
            if (0..2).all(|i| cell.part[i][0] <= range[i][1] && cell.part[i][1] >= range[i][0]) {
                out.join(&cell.bounds);
            }
        }
        out
    }
    /// The parameters of the nearest point, and its distance.
    ///
    /// The search goes down from the middle of the piece whose box is
    /// nearest, then from every other piece whose box is nearer than the best
    /// point so far. A piece it leaves out has nothing nearer.
    fn nearest(&self, p: V) -> (f64, Uv) {
        let cells = self.cells();
        let away = |cell: &Cell| {
            let b = &cell.bounds;
            let off: V = std::array::from_fn(|i| (b.low[i] - p[i]).max(p[i] - b.high[i]).max(0.0));
            norm(off)
        };
        // The nearest box first, and of boxes that hold the point the one
        // whose middle is nearest.
        let mut order: Vec<(f64, f64, usize)> = cells
            .iter()
            .enumerate()
            .map(|(i, cell)| {
                (
                    away(cell),
                    dist(mid(cell.bounds.low, cell.bounds.high), p),
                    i,
                )
            })
            .collect();
        let mut best = (f64::INFINITY, [0.0; 2]);
        while let Some(k) = (0..order.len()).min_by(|a, b| {
            let (a, b) = (order[*a], order[*b]);
            a.0.total_cmp(&b.0).then(a.1.total_cmp(&b.1))
        }) {
            let (gap, _, i) = order.swap_remove(k);
            if gap >= best.0 - 1e-9 {
                break;
            }
            let found = self.descend(p, cells[i].middle());
            if found.0 < best.0 {
                best = found;
            }
            order.retain(|cell| cell.0 < best.0 - 1e-9);
        }
        best
    }
    /// The parameters of the nearest point that steps from a start lead to,
    /// and its distance.
    fn descend(&self, p: V, start: Uv) -> (f64, Uv) {
        let domain = self.domain();
        let closed = self.closed();
        // A closed direction has no borders to stop at.
        let into = |t: f64, i: usize| {
            let [from, to] = domain[i];
            if closed[i] && !(from..=to).contains(&t) {
                from + (t - from).rem_euclid(to - from)
            } else {
                t.clamp(from, to)
            }
        };
        let mut uv: Uv = std::array::from_fn(|i| start[i].clamp(domain[i][0], domain[i][1]));
        let mut best = (f64::INFINITY, uv);
        // Near the foot of a point off the surface the distance turns so
        // slowly that its last digit hides a step of 1e-8. So a step that is
        // no farther but for that digit counts, and the last one is the best.
        let last = 4.0 * f64::EPSILON * p.iter().map(|x| x.abs()).fold(0.0, f64::max);
        for _ in 0..40 {
            let (q, du, dv) = self.at(uv);
            let off = sub(p, q);
            let gap = norm(off);
            if gap <= best.0 + last {
                best = (gap, uv);
            }
            // Gauss-Newton with the borders held.
            let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
            let (e, g) = (dot(off, du), dot(off, dv));
            let held = [(uv[0], e, 0), (uv[1], g, 1)].map(|(t, s, i)| {
                !closed[i] && ((t <= domain[i][0] && s <= 0.0) || (t >= domain[i][1] && s >= 0.0))
            });
            let step = match held {
                [true, true] => break,
                [true, false] => [0.0, if c > 0.0 { g / c } else { 0.0 }],
                [false, true] => [if a > 0.0 { e / a } else { 0.0 }, 0.0],
                _ => {
                    let det = a * c - b * b;
                    if det <= 1e-14 * a * c {
                        [
                            if a > 0.0 { e / a } else { 0.0 },
                            if a > 0.0 || c <= 0.0 { 0.0 } else { g / c },
                        ]
                    } else {
                        [(e * c - g * b) / det, (g * a - e * b) / det]
                    }
                }
            };
            let mut next = uv;
            let mut share = 1.0;
            let mut nearer = false;
            for _ in 0..8 {
                next = std::array::from_fn(|i| into(uv[i] + share * step[i], i));
                nearer = dist(self.at(next).0, p) <= gap + last;
                if nearer {
                    break;
                }
                share *= 0.5;
            }
            if !nearer {
                break;
            }
            let moved = norm(du) * (next[0] - uv[0]).abs() + norm(dv) * (next[1] - uv[1]).abs();
            uv = next;
            if moved < last.max(1e-13) {
                break;
            }
        }
        let gap = dist(self.at(uv).0, p);
        if gap <= best.0 + last {
            best = (gap, uv);
        }
        best
    }
}

#[derive(Clone, Debug, PartialEq)]
pub(crate) enum Surface {
    Plane(Frame),
    Cylinder {
        f: Frame,
        r: f64,
    },
    /// The radius at the frame's origin and the tangent of the half angle.
    Cone {
        f: Frame,
        r: f64,
        slope: f64,
    },
    Sphere {
        f: Frame,
        r: f64,
    },
    Torus {
        f: Frame,
        major: f64,
        minor: f64,
    },
    Patch(Patch),
    /// `u` is the angle about `f.z` and `v` the curve's parameter.
    Revolution {
        curve: Box<Curve>,
        f: Frame,
        range: [f64; 2],
    },
}

/// A foot of a point on a surface.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Foot {
    pub uv: Uv,
    /// The distance, positive on the side of the surface's own normal.
    pub signed: f64,
    /// The gradient of `signed`.
    pub normal: V,
    /// Whether the foot is held at a border of the surface.
    pub border: bool,
}

impl Surface {
    pub fn plane_frame(&self) -> Option<&Frame> {
        match self {
            Self::Plane(f) => Some(f),
            _ => None,
        }
    }
    /// The surface grown about the origin.
    pub fn scaled(&self, s: f64) -> Self {
        let at = |f: &Frame| Frame {
            o: mul(f.o, s),
            ..*f
        };
        match self {
            Self::Plane(f) => Self::Plane(at(f)),
            Self::Cylinder { f, r } => Self::Cylinder { f: at(f), r: r * s },
            Self::Cone { f, r, slope } => Self::Cone {
                f: at(f),
                r: r * s,
                slope: *slope,
            },
            Self::Sphere { f, r } => Self::Sphere { f: at(f), r: r * s },
            Self::Torus { f, major, minor } => Self::Torus {
                f: at(f),
                major: major * s,
                minor: minor * s,
            },
            Self::Patch(p) => Self::Patch(Patch {
                controls: p
                    .controls
                    .iter()
                    .map(|row| row.iter().map(|c| mul(*c, s)).collect())
                    .collect(),
                samples: Samples::default(),
                ..p.clone()
            }),
            Self::Revolution { curve, f, range } => Self::Revolution {
                curve: Box::new(curve.scaled(s)),
                f: at(f),
                range: *range,
            },
        }
    }
    /// How far a parameter may go from a point that moves by `d` for each unit
    /// of it before the distance from this surface can turn in a way that it
    /// does not show at the point. The distance bends at an axis or a centre,
    /// and is smooth over as long a way as the point is from it. On a spline it
    /// is smooth while the foot is in one span. `uv` is the foot.
    pub fn smooth_way(&self, p: V, d: V, uv: Uv) -> f64 {
        let speed = norm(d).max(1e-300);
        let axis = |f: &Frame| {
            let l = f.local(p);
            l[0].hypot(l[1])
        };
        // The spans the foot goes through, by its speed in each parameter.
        let spans = |knots: &[f64], domain: [f64; 2], t: f64, along: V| {
            let own = dot(along, along);
            let rate = dot(d, along).abs() / own.max(1e-300);
            let inner = |k: &&f64| **k > domain[0] && **k < domain[1];
            let low = knots.iter().filter(inner).filter(|k| **k <= t);
            let high = knots.iter().filter(inner).find(|k| **k > t);
            let low = low.copied().fold(domain[0], f64::max);
            (high.copied().unwrap_or(domain[1]) - low) / rate.max(1e-300)
        };
        match self {
            Self::Plane(_) => f64::INFINITY,
            Self::Cylinder { f, .. } | Self::Cone { f, .. } => axis(f) / speed,
            Self::Sphere { f, .. } => dist(p, f.o) / speed,
            Self::Torus { f, major, .. } => {
                let l = f.local(p);
                let ring = (l[0].hypot(l[1]) - major).hypot(l[2]);
                axis(f).min(ring) / speed
            }
            Self::Patch(patch) => {
                let (_, du, dv) = patch.at(uv);
                let domain = patch.domain();
                spans(&patch.knots[0], domain[0], uv[0], du).min(spans(
                    &patch.knots[1],
                    domain[1],
                    uv[1],
                    dv,
                ))
            }
            Self::Revolution { curve, f, range } => {
                let (_, _, dv) = self.at(uv);
                let own = match &**curve {
                    Curve::Spline(s) => spans(&s.knots, *range, uv[1], dv),
                    // An arc by its own radius, or a quarter of what it covers.
                    other => {
                        let long = other.length(*range);
                        other.radius().unwrap_or(long).min(long) / speed
                    }
                };
                own.min(axis(f) / speed)
            }
        }
    }
    /// Whether the motion that carries a line or a circle along itself carries
    /// this surface along itself too. All that is made square to the curve from
    /// such surfaces is the same at each of its points. `long` is the length of
    /// the curve.
    pub fn runs_along(&self, curve: &Curve, long: f64) -> bool {
        const OFF: f64 = 1e-9;
        match curve {
            Curve::Line { d, .. } => {
                let Some(d) = unit(*d) else { return false };
                // Rows of controls that go straight along the line, each with
                // the weights of the first, are a ruled wall.
                let ruled = |p: &Patch, i: usize| {
                    let [m, n] = [p.controls.len(), p.controls[0].len()];
                    let w = |a: usize, b: usize| p.weights.as_ref().map_or(1.0, |w| w[a][b]);
                    (0..m).all(|a| {
                        (0..n).all(|b| {
                            let (c, e) = if i == 0 { (0, b) } else { (a, 0) };
                            let off = sub(p.controls[a][b], p.controls[c][e]);
                            norm(cross(off, d)) <= OFF
                                && (w(a, b) * w(0, 0) - w(a, 0) * w(0, b)).abs()
                                    <= 1e-12 * w(a, b) * w(0, 0)
                        })
                    })
                };
                match self {
                    Self::Plane(f) => dot(f.z, d).abs() * long <= OFF,
                    Self::Cylinder { f, .. } => norm(cross(f.z, d)) * long <= OFF,
                    Self::Patch(p) => {
                        let domain = p.domain();
                        let (_, du, dv) = p.at(domain.map(|[a, b]| 0.5 * (a + b)));
                        let n = unit(cross(du, dv));
                        let flat = |n: V| {
                            let all = p.controls.iter().flatten();
                            dot(n, d).abs() * long <= OFF
                                && all
                                    .map(|c| dot(n, sub(*c, p.controls[0][0])).abs())
                                    .all(|off| off <= OFF)
                        };
                        ruled(p, 0) || ruled(p, 1) || n.is_some_and(flat)
                    }
                    _ => false,
                }
            }
            Curve::Ellipse { f: g, .. } if curve.radius().is_some() => {
                let square = |f: &Frame| norm(cross(f.z, g.z)) * long <= OFF;
                let centred = |o: V| norm(cross(sub(o, g.o), g.z)) <= OFF;
                match self {
                    Self::Plane(f) => square(f),
                    Self::Sphere { f, .. } => centred(f.o),
                    Self::Cylinder { f, .. }
                    | Self::Cone { f, .. }
                    | Self::Torus { f, .. }
                    | Self::Revolution { f, .. } => square(f) && centred(f.o),
                    Self::Patch(_) => false,
                }
            }
            _ => false,
        }
    }
    /// Whether this surface keeps within a distance of another of its kind all
    /// over a box. `None` for two kinds, and where one is a spline or turned
    /// curve.
    pub fn same_over(&self, other: &Self, bounds: &Bounds, tol: f64) -> Option<bool> {
        // The largest distance of an axis from another over the box.
        let axis = |f: &Frame, g: &Frame| {
            bounds
                .corners()
                .into_iter()
                .map(|c| {
                    let l = g.local(along(f.o, f.z, f.local(c)[2]));
                    l[0].hypot(l[1])
                })
                .fold(0.0, f64::max)
        };
        Some(match (self, other) {
            (Self::Plane(f), Self::Plane(g)) => bounds
                .corners()
                .into_iter()
                .all(|c| g.local(along(c, f.z, -f.local(c)[2]))[2].abs() <= tol),
            (Self::Cylinder { f, r }, Self::Cylinder { f: g, r: s }) => {
                axis(f, g) + (r - s).abs() <= tol
            }
            (
                Self::Cone { f, r, slope },
                Self::Cone {
                    f: g,
                    r: s,
                    slope: t,
                },
            ) => {
                let radii = bounds
                    .corners()
                    .into_iter()
                    .map(|c| {
                        ((r + slope * f.local(c)[2]).abs() - (s + t * g.local(c)[2]).abs()).abs()
                    })
                    .fold(0.0, f64::max);
                axis(f, g) + radii <= tol
            }
            (Self::Sphere { f, r }, Self::Sphere { f: g, r: s }) => {
                dist(f.o, g.o) + (r - s).abs() <= tol
            }
            (
                Self::Torus { f, major, minor },
                Self::Torus {
                    f: g,
                    major: other_major,
                    minor: other_minor,
                },
            ) => {
                dist(f.o, g.o)
                    + norm(cross(f.z, g.z)) * major
                    + (major - other_major).abs()
                    + (minor - other_minor).abs()
                    <= tol
            }
            _ => return None,
        })
    }
    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Plane(_) | Self::Patch(_) => [None, None],
            Self::Torus { .. } => [Some(TAU), Some(TAU)],
            // An arc that is no whole turn has two ends.
            Self::Revolution { curve, range, .. } => {
                let whole = |turn: &f64| range[1] - range[0] >= turn * (1.0 - 1e-9);
                [Some(TAU), curve.period().filter(whole)]
            }
            _ => [Some(TAU), None],
        }
    }
    /// The same surface with nothing of its parameters singular near some
    /// points. A ball has no axis of its own, so its poles can stand anywhere.
    pub fn away_from(&self, points: &[V]) -> Self {
        let Self::Sphere { f, r } = self else {
            return self.clone();
        };
        // The least sine of the angle between an axis and the way to a point.
        let clear = |z: V| {
            let near = |p: &V| unit(sub(*p, f.o)).map_or(1.0, |d| norm(cross(d, z)));
            points.iter().map(near).fold(1.0, f64::min)
        };
        if clear(f.z) > 0.3 {
            return self.clone();
        }
        let ways = (-2..=2).flat_map(|i| {
            (-2..=2)
                .flat_map(move |j| (0..=2).map(move |k| [f64::from(i), f64::from(j), f64::from(k)]))
        });
        let best = ways
            .filter_map(unit)
            .map(|z| (clear(z), z))
            .max_by(|a, b| a.0.total_cmp(&b.0));
        match best {
            Some((gap, z)) if gap > 1.5 * clear(f.z) => Self::Sphere {
                f: Frame::new(f.o, z, None).expect("a unit axis"),
                r: *r,
            },
            _ => self.clone(),
        }
    }
    /// The axis of a surface of revolution.
    pub fn axis(&self) -> Option<(V, V)> {
        match self {
            Self::Cylinder { f, .. }
            | Self::Cone { f, .. }
            | Self::Torus { f, .. }
            | Self::Revolution { f, .. } => Some((f.o, f.z)),
            _ => None,
        }
    }
    /// The point and the two first derivatives.
    pub fn at(&self, [u, v]: Uv) -> (V, V, V) {
        match self {
            Self::Plane(f) => (f.point([u, v, 0.0]), f.x, f.y),
            Self::Cylinder { f, r } => {
                let (s, c) = libm::sincos(u);
                (
                    f.point([r * c, r * s, v]),
                    f.vector([-r * s, r * c, 0.0]),
                    f.z,
                )
            }
            Self::Cone { f, r, slope } => {
                let (s, c) = libm::sincos(u);
                let q = r + v * slope;
                (
                    f.point([q * c, q * s, v]),
                    f.vector([-q * s, q * c, 0.0]),
                    f.vector([slope * c, slope * s, 1.0]),
                )
            }
            Self::Sphere { f, r } => {
                let ((s, c), (sv, cv)) = (libm::sincos(u), libm::sincos(v));
                (
                    f.point([r * cv * c, r * cv * s, r * sv]),
                    f.vector([-r * cv * s, r * cv * c, 0.0]),
                    f.vector([-r * sv * c, -r * sv * s, r * cv]),
                )
            }
            Self::Torus { f, major, minor } => {
                let ((s, c), (sv, cv)) = (libm::sincos(u), libm::sincos(v));
                let q = major + minor * cv;
                (
                    f.point([q * c, q * s, minor * sv]),
                    f.vector([-q * s, q * c, 0.0]),
                    f.vector([-minor * sv * c, -minor * sv * s, minor * cv]),
                )
            }
            Self::Patch(p) => p.at([u, v]),
            Self::Revolution { curve, f, .. } => {
                let (p, d) = curve.at(v);
                let (l, m) = (f.local(p), f.local(add(f.o, d)));
                let (s, c) = libm::sincos(u);
                let turn = |q: V| [q[0] * c - q[1] * s, q[0] * s + q[1] * c, q[2]];
                let q = turn(l);
                (f.point(q), f.vector([-q[1], q[0], 0.0]), f.vector(turn(m)))
            }
        }
    }
    pub fn point(&self, uv: Uv) -> V {
        self.at(uv).0
    }
    /// The surface's own unit normal, the direction of `Su x Sv`.
    pub fn normal_at(&self, uv: Uv) -> Option<V> {
        let (_, du, dv) = self.at(uv);
        let n = cross(du, dv);
        (norm(n) > 1e-12 * (1e-300 + norm(du) * norm(dv))).then(|| unit(n))?
    }
    fn foot_of(&self, p: V, uv: Uv, border: bool) -> Foot {
        let q = self.point(uv);
        let normal = self.normal_at(uv).unwrap_or([0.0, 0.0, 1.0]);
        let off = sub(p, q);
        let height = dot(off, normal);
        let gap = norm(off);
        // At a border or a crease the foot is not under the point, so the
        // whole gap is the distance, and it grows straight away from the foot.
        let aside = gap > 1e-9 && height.abs() < 0.999 * gap;
        Foot {
            uv,
            signed: if aside { gap.copysign(height) } else { height },
            normal: if aside && !border {
                mul(off, 1.0_f64.copysign(height) / gap)
            } else {
                normal
            },
            border: aside && border,
        }
    }
    /// The foot of a point. `seed` starts the search on a spline and picks
    /// the turn of a periodic parameter.
    pub fn foot(&self, p: V, seed: Option<Uv>) -> Foot {
        let near =
            |t: f64, axis: usize| seed.map_or(t, |s| t + ((s[axis] - t) / TAU).round() * TAU);
        match self {
            Self::Plane(f) => {
                let l = f.local(p);
                Foot {
                    uv: [l[0], l[1]],
                    signed: l[2],
                    normal: f.z,
                    border: false,
                }
            }
            Self::Cylinder { f, r } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                let (c, s) = if q > 0.0 {
                    (l[0] / q, l[1] / q)
                } else {
                    (1.0, 0.0)
                };
                Foot {
                    uv: [near(libm::atan2(s, c), 0), l[2]],
                    signed: q - r,
                    normal: f.vector([c, s, 0.0]),
                    border: false,
                }
            }
            Self::Cone { f, r, slope } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                // The half cone that the point is nearer to, by its height.
                let side = if r + l[2] * slope < 0.0 { -1.0 } else { 1.0 };
                let (mut c, mut s) = if q > 0.0 {
                    (l[0] / q, l[1] / q)
                } else {
                    (1.0, 0.0)
                };
                let size = slope.hypot(1.0);
                let signed = (side * q - (r + l[2] * slope)) / size;
                // The foot along the generator.
                let v = l[2] + signed * slope / size;
                c *= side;
                s *= side;
                Foot {
                    uv: [near(libm::atan2(s, c), 0), v],
                    signed: signed * side,
                    normal: f.vector([c * side / size, s * side / size, -slope * side / size]),
                    border: false,
                }
            }
            Self::Sphere { f, r } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                let whole = q.hypot(l[2]);
                let n = if whole > 0.0 {
                    l.map(|x| x / whole)
                } else {
                    [1.0, 0.0, 0.0]
                };
                Foot {
                    uv: [near(libm::atan2(l[1], l[0]), 0), libm::atan2(l[2], q)],
                    signed: whole - r,
                    normal: f.vector(n),
                    border: false,
                }
            }
            Self::Torus { f, major, minor } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                let (c, s) = if q > 0.0 {
                    (l[0] / q, l[1] / q)
                } else {
                    (1.0, 0.0)
                };
                let out = q - major;
                let whole = out.hypot(l[2]);
                let (cv, sv) = if whole > 0.0 {
                    (out / whole, l[2] / whole)
                } else {
                    (1.0, 0.0)
                };
                Foot {
                    uv: [near(libm::atan2(s, c), 0), near(libm::atan2(sv, cv), 1)],
                    signed: whole - minor,
                    normal: f.vector([c * cv, s * cv, sv]),
                    border: false,
                }
            }
            Self::Revolution { curve, f, range } => {
                let own = self.turned_foot(curve, f, *range, p, seed);
                if !own.border || curve.period().is_none() {
                    return own;
                }
                // An arc goes on past its ends, so that the surface has a
                // distance on both sides of its rims.
                let more = |v: f64, by: f64| if on_axis(curve, f, v) { v } else { v + by };
                let wide = [more(range[0], -0.2), more(range[1], 0.2)];
                self.turned_foot(curve, f, wide, p, seed)
            }
            Self::Patch(patch) => {
                let domain = patch.domain();
                let closed = patch.closed();
                let best = match seed {
                    Some(start) => patch.descend(p, start),
                    None => patch.nearest(p),
                };
                let border = (0..2).any(|i| {
                    !closed[i] && (best.1[i] <= domain[i][0] || best.1[i] >= domain[i][1])
                });
                let foot = self.foot_of(p, best.1, border);
                if seed.is_some() && foot.signed.abs() > 0.05 * self.scale() {
                    // The start may have led to another sheet.
                    let whole = self.foot(p, None);
                    if whole.signed.abs() < foot.signed.abs() {
                        return whole;
                    }
                }
                foot
            }
        }
    }
    /// The foot of a point that is known to be on the surface, but for a
    /// tolerance. A search from the last foot may stay on another turn of a
    /// thread or at a pole, so one that ends far off looks again everywhere.
    pub fn foot_on(&self, p: V, seed: Option<Uv>, tol: f64) -> Foot {
        let foot = self.foot(p, seed);
        if seed.is_some() && foot.signed.abs() > 1e-5 + 2.0 * tol {
            return self.foot(p, None);
        }
        foot
    }
    /// The foot on a turned curve, between two of the curve's parameters.
    fn turned_foot(
        &self,
        curve: &Curve,
        f: &Frame,
        range: [f64; 2],
        p: V,
        seed: Option<Uv>,
    ) -> Foot {
        let turn =
            |t: f64, axis: usize| seed.map_or(t, |s| t + ((s[axis] - t) / TAU).round() * TAU);
        let l = f.local(p);
        let (angle, q) = (libm::atan2(l[1], l[0]), l[0].hypot(l[1]));
        let gap = |v: f64| {
            let m = f.local(curve.point(v));
            (m[0].hypot(m[1]) - q).hypot(m[2] - l[2])
        };
        let n = 48;
        let mut best = (f64::INFINITY, range[0]);
        for i in 0..=n {
            let v = range[0] + (range[1] - range[0]) * f64::from(i) / f64::from(n);
            let g = gap(v);
            if g < best.0 {
                best = (g, v);
            }
        }
        let step = (range[1] - range[0]) / f64::from(n);
        let (mut a, mut b) = ((best.1 - step).max(range[0]), (best.1 + step).min(range[1]));
        // A golden section search, then Newton steps on the slope.
        for _ in 0..40 {
            let (c, d) = (b - 0.618_034 * (b - a), a + 0.618_034 * (b - a));
            if gap(c) < gap(d) {
                b = d;
            } else {
                a = c;
            }
        }
        let mut v = 0.5 * (a + b);
        for _ in 0..4 {
            let slope = |v: f64| {
                let (m, d) = curve.at(v);
                let (m, d) = (f.local(m), f.vector_local(d));
                let radius = m[0].hypot(m[1]);
                let dr = if radius > 0.0 {
                    (m[0] * d[0] + m[1] * d[1]) / radius
                } else {
                    0.0
                };
                (radius - q) * dr + (m[2] - l[2]) * d[2]
            };
            let h = 1e-6 * (range[1] - range[0]);
            let bend = (slope(v + h) - slope(v - h)) / (2.0 * h);
            if bend.abs() < 1e-14 {
                break;
            }
            let next = v - slope(v) / bend;
            if !(next >= a - step && next <= b + step) {
                break;
            }
            v = next.clamp(range[0], range[1]);
        }
        let m = f.local(curve.point(v));
        let u = turn(angle - libm::atan2(m[1], m[0]), 0);
        let rim = 1e-7 * (range[1] - range[0]);
        // Where the curve ends on the axis the surface has a point and no rim.
        let border = v <= range[0] + rim && !on_axis(curve, f, range[0])
            || v >= range[1] - rim && !on_axis(curve, f, range[1]);
        self.foot_of(p, [u, v], border)
    }
    /// A length typical of a spline surface.
    pub fn scale(&self) -> f64 {
        match self {
            Self::Patch(p) => {
                let mut bounds = Bounds::EMPTY;
                for q in p.controls.iter().flatten() {
                    bounds.take(*q);
                }
                bounds.size()
            }
            _ => 1.0,
        }
    }
}

impl Frame {
    /// A vector's coordinates.
    pub fn vector_local(&self, v: V) -> V {
        [dot(v, self.x), dot(v, self.y), dot(v, self.z)]
    }
}

/// Whether a turned curve is on its axis at a parameter.
pub(crate) fn on_axis(curve: &Curve, f: &Frame, v: f64) -> bool {
    let l = f.local(curve.point(v));
    l[0].hypot(l[1]) < 1e-7
}

/// A placement: a rotation, a turn or a reflection, and a shift.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Map {
    pub rows: [V; 3],
    pub shift: V,
}
impl Map {
    pub fn vector(&self, v: V) -> V {
        self.rows.map(|r| dot(r, v))
    }
    pub fn point(&self, p: V) -> V {
        add(self.vector(p), self.shift)
    }
    /// Whether the map turns a right hand into a left one.
    pub fn mirrors(&self) -> bool {
        dot(cross(self.rows[0], self.rows[1]), self.rows[2]) < 0.0
    }
    fn curve_frame(&self, f: &Frame) -> Frame {
        let (x, y) = (self.vector(f.x), self.vector(f.y));
        Frame {
            o: self.point(f.o),
            x,
            y,
            z: cross(x, y),
        }
    }
    /// The image of a curve, at the same parameters.
    pub fn curve(&self, c: &Curve) -> Curve {
        match c {
            Curve::Line { o, d } => Curve::Line {
                o: self.point(*o),
                d: self.vector(*d),
            },
            Curve::Ellipse { f, a, b } => Curve::Ellipse {
                f: self.curve_frame(f),
                a: *a,
                b: *b,
            },
            Curve::Hyperbola { f, a, b } => Curve::Hyperbola {
                f: self.curve_frame(f),
                a: *a,
                b: *b,
            },
            Curve::Parabola { f, focal } => Curve::Parabola {
                f: self.curve_frame(f),
                focal: *focal,
            },
            Curve::Spline(s) => Curve::Spline(Spline {
                controls: s.controls.iter().map(|p| self.point(*p)).collect(),
                ..s.clone()
            }),
        }
    }
    /// The image of a surface, and whether its own normal is the image of the
    /// source's.
    pub fn surface(&self, s: &Surface) -> (Surface, bool) {
        let mirrors = self.mirrors();
        // A round surface keeps its axis and x direction, so a reflection
        // turns its angle round and leaves its normal the image.
        let round = |f: &Frame| {
            let (x, z) = (self.vector(f.x), self.vector(f.z));
            Frame {
                o: self.point(f.o),
                x,
                y: cross(z, x),
                z,
            }
        };
        match s {
            Surface::Plane(f) => (Surface::Plane(self.curve_frame(f)), !mirrors),
            Surface::Cylinder { f, r } => (Surface::Cylinder { f: round(f), r: *r }, true),
            Surface::Cone { f, r, slope } => (
                Surface::Cone {
                    f: round(f),
                    r: *r,
                    slope: *slope,
                },
                true,
            ),
            Surface::Sphere { f, r } => (Surface::Sphere { f: round(f), r: *r }, true),
            Surface::Torus { f, major, minor } => (
                Surface::Torus {
                    f: round(f),
                    major: *major,
                    minor: *minor,
                },
                true,
            ),
            Surface::Patch(p) => (
                Surface::Patch(Patch {
                    controls: p
                        .controls
                        .iter()
                        .map(|row| row.iter().map(|q| self.point(*q)).collect())
                        .collect(),
                    samples: Samples::default(),
                    ..p.clone()
                }),
                !mirrors,
            ),
            Surface::Revolution { curve, f, range } => (
                Surface::Revolution {
                    curve: Box::new(self.curve(curve)),
                    f: round(f),
                    range: *range,
                },
                true,
            ),
        }
    }
}
