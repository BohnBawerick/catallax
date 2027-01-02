//! Curves and surfaces in binary64, with the parameterizations STEP gives them.
//!
//! Angles are radians and lengths millimetres. A frame is right handed and
//! orthonormal.

use catallax_shapes::binary64::{
    self, Axis, Conic, Jet, Knot, Net, Round, Strand, Tube, UNIT_ROUNDOFF, climb, quotients,
};
use std::f64::consts::{PI, TAU};
use std::sync::{Arc, Mutex};

use catallax_numbers::count_uncharged_work;

pub use crate::profile::Profile;

/// A point or a direction in space, as three coordinates.
pub type V = [f64; 3];
/// A place on a surface, as its two parameters.
pub type Uv = [f64; 2];

/// The sum of two vectors.
pub fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
/// The first vector less the second.
pub fn sub(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] - b[i])
}
/// The vector scaled by a number.
pub fn mul(a: V, s: f64) -> V {
    a.map(|x| x * s)
}
/// The point `s` steps of `d` from `a`.
pub fn along(a: V, d: V, s: f64) -> V {
    std::array::from_fn(|i| a[i] + d[i] * s)
}
/// The dot product of two vectors.
pub fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
/// The cross product of two vectors.
pub fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
/// The length of a vector.
pub fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
/// The distance between two points.
pub fn dist(a: V, b: V) -> f64 {
    norm(sub(a, b))
}
/// The vector at length one, where it has a length that can be divided by.
pub fn unit(a: V) -> Option<V> {
    let n = norm(a);
    (n.is_finite() && n > 1e-300).then(|| mul(a, 1.0 / n))
}
/// The point halfway between two points.
pub fn mid(a: V, b: V) -> V {
    std::array::from_fn(|i| 0.5 * (a[i] + b[i]))
}
/// A unit vector square to a unit vector.
pub fn square_to(z: V) -> V {
    let least = (0..3)
        .min_by(|&a, &b| z[a].abs().total_cmp(&z[b].abs()))
        .expect("three axes");
    let mut e = [0.0; 3];
    e[least] = 1.0;
    unit(cross(z, e)).expect("a unit vector and an axis away from it")
}

/// An axis-aligned box.
#[derive(Clone, Copy, Debug)]
pub struct Bounds {
    /// The corner with the least coordinates.
    pub low: V,
    /// The corner with the greatest coordinates.
    pub high: V,
}
impl Bounds {
    /// The box that holds nothing, from which boxes are grown.
    pub const EMPTY: Self = Self {
        low: [f64::INFINITY; 3],
        high: [f64::NEG_INFINITY; 3],
    };
    /// Grows the box to hold a point.
    pub fn take(&mut self, p: V) {
        for i in 0..3 {
            self.low[i] = self.low[i].min(p[i]);
            self.high[i] = self.high[i].max(p[i]);
        }
    }
    /// Grows the box to hold another box.
    pub fn join(&mut self, other: &Self) {
        if other.low[0] <= other.high[0] {
            self.take(other.low);
            self.take(other.high);
        }
    }
    /// The box widened by a distance on every side.
    pub fn grown(mut self, by: f64) -> Self {
        for i in 0..3 {
            self.low[i] -= by;
            self.high[i] += by;
        }
        self
    }
    /// Whether two boxes have a point in common.
    pub fn meets(&self, other: &Self) -> bool {
        (0..3).all(|i| self.low[i] <= other.high[i] && other.low[i] <= self.high[i])
    }
    /// The part that two boxes have in common.
    pub fn overlap(&self, other: &Self) -> Self {
        Self {
            low: std::array::from_fn(|i| self.low[i].max(other.low[i])),
            high: std::array::from_fn(|i| self.high[i].min(other.high[i])),
        }
    }
    /// The eight corners of the box.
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
    /// How far a point is from the box: nothing inside it.
    pub fn away(&self, p: V) -> f64 {
        norm(std::array::from_fn(|i| {
            (self.low[i] - p[i]).max(p[i] - self.high[i]).max(0.0)
        }))
    }
    /// Whether the point is inside the box or on it.
    pub fn holds(&self, p: V) -> bool {
        (0..3).all(|i| p[i] >= self.low[i] && p[i] <= self.high[i])
    }
    /// The length of the diagonal, and zero for an empty box.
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

/// A placement in space: an origin and three unit axes square to each other.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// The origin.
    pub o: V,
    /// The first axis.
    pub x: V,
    /// The second axis.
    pub y: V,
    /// The third axis.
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
    /// The coordinates of a point in the frame's axes, from its origin.
    pub fn local(&self, p: V) -> V {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    /// The point in space that has these coordinates in the frame.
    pub fn point(&self, l: V) -> V {
        add(self.o, self.vector(l))
    }
    /// The vector in space that has these coordinates along the frame's axes.
    pub fn vector(&self, l: V) -> V {
        std::array::from_fn(|i| l[0] * self.x[i] + l[1] * self.y[i] + l[2] * self.z[i])
    }
    pub(crate) fn own(&self) -> binary64::Frame {
        let Self { o, x, y, z } = *self;
        binary64::Frame { o, x, y, z }
    }
}

/// The length under which a move at `p` says nothing.
pub(crate) fn grain(p: V) -> f64 {
    let far = p.iter().fold(0.0_f64, |most, x| most.max(x.abs()));
    (8.0 * UNIT_ROUNDOFF * far).max(1e-13)
}

/// A point a fitted curve goes through, with its derivatives before and after.
#[derive(Clone, Copy, Debug)]
pub struct Node<const D: usize> {
    /// The parameter at the point.
    pub t: f64,
    /// The point itself.
    pub p: [f64; D],
    /// The derivative before the point and the derivative after it.
    pub d: [[f64; D]; 2],
}

/// A curve as a search for its nearest points goes through it, made once. It
/// follows from the curve, so it tells no two curves apart. A copy starts
/// without it, since a copy is what is changed.
#[derive(Debug, Default)]
pub struct Kept(std::sync::OnceLock<Option<Arc<Strand>>>);
impl Kept {
    fn strand<T: Into<Arc<Strand>>>(
        &self,
        make: impl FnOnce() -> Option<T>,
    ) -> Option<Arc<Strand>> {
        self.0.get_or_init(|| make().map(Into::into)).clone()
    }
}
impl Clone for Kept {
    fn clone(&self) -> Self {
        Self::default()
    }
}
impl PartialEq for Kept {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

/// A curve that moves less than this between two knots, in its own coordinates, has no
/// piece there.
const STANDS: f64 = 1e-6;

/// A spline curve with controls of `D` coordinates and a full knot vector.
#[derive(Clone, Debug, PartialEq)]
pub struct Spline<const D: usize> {
    /// The degree of the polynomial pieces.
    pub degree: usize,
    /// The full knot vector.
    pub knots: Vec<f64>,
    /// The control points.
    pub controls: Vec<[f64; D]>,
    /// The weight of each control point, where the spline is rational.
    pub weights: Option<Vec<f64>>,
    /// What searches for nearest points have made from the curve.
    pub kept: Kept,
}
impl<const D: usize> Spline<D> {
    /// The parameters over which the curve is defined.
    pub fn domain(&self) -> [f64; 2] {
        [self.knots[self.degree], self.knots[self.controls.len()]]
    }
    fn axis(&self) -> Axis<'_> {
        Axis::taken(self.degree, &self.knots, &[], self.controls.len())
    }
    /// The point and the first derivative at a parameter.
    pub fn at(&self, t: f64) -> ([f64; D], [f64; D]) {
        let [p, d] = self.jet(t);
        (p, d)
    }
    /// The point and its first derivatives, up to two, held to the ends.
    fn jet<const O: usize>(&self, t: f64) -> [[f64; D]; O] {
        let mut out = [[0.0; D]; O];
        let [low, high] = self.domain();
        if low >= high {
            out[0] = self.controls[0];
            return out;
        }
        let axis = self.axis();
        let t = t.clamp(low, high);
        let s = axis.span(t, Knot::Starts);
        let mut weights = [0.0; O];
        for (k, row) in axis.rows::<O>(s, t).iter().enumerate() {
            for (i, share) in row.iter().enumerate() {
                let at = s - self.degree + i;
                let share = share * self.weights.as_ref().map_or(1.0, |w| w[at]);
                weights[k] += share;
                for x in 0..D {
                    out[k][x] += share * self.controls[at][x];
                }
            }
        }
        quotients(out, weights)
    }
    /// Whether points of it can be worked out: a knot vector with a width, of no
    /// higher a degree than there is room for.
    pub fn is_sound(&self) -> bool {
        Axis::new(self.degree, &self.knots, self.controls.len()).is_some()
            && self.weights.iter().flatten().all(|w| *w > 0.0)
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
            kept: Default::default(),
        }
    }
    /// The part between two parameters of one span, as Bezier controls in
    /// homogeneous coordinates: the blossom of the span at the two ends.
    pub fn piece(&self, [a, b]: [f64; 2]) -> Vec<[f64; 4]>
    where
        [f64; D]: Into<[f64; 3]>,
    {
        let axis = self.axis();
        let s = axis.span(0.5 * (a + b), Knot::Starts);
        let row: Vec<[f64; 4]> = (s - self.degree..=s).map(|at| self.weighted(at)).collect();
        axis.restricted(s, &row, [a, b])
    }
    /// A control times its weight, with the weight.
    fn weighted(&self, at: usize) -> [f64; 4]
    where
        [f64; D]: Into<[f64; 3]>,
    {
        let w = self.weights.as_ref().map_or(1.0, |w| w[at]);
        let [x, y, z]: [f64; 3] = self.controls[at].into();
        [x * w, y * w, z * w, w]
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
        let patch = Patch::of_row(self).rolled(0, start);
        let [knots, _] = patch.knots;
        Self {
            degree: self.degree,
            knots,
            controls: patch.controls.iter().map(|row| row[0].into()).collect(),
            weights: patch.weights.map(|w| w.iter().map(|row| row[0]).collect()),
            kept: Default::default(),
        }
    }
    /// The part between two parameters as a curve that ends there: a patch of one
    /// row ([`Patch::stretch`]).
    pub fn stretch(&self, range: [f64; 2]) -> Self
    where
        [f64; D]: Into<[f64; 3]> + From<[f64; 3]>,
    {
        let patch = Patch::of_row(self).stretch(0, range);
        let [knots, _] = patch.knots;
        Self {
            degree: self.degree,
            knots,
            controls: patch.controls.iter().map(|row| row[0].into()).collect(),
            weights: patch.weights.map(|w| w.iter().map(|row| row[0]).collect()),
            kept: Default::default(),
        }
    }
    /// The same curve with its first and last controls at its two ends.
    ///
    /// A file may give a closed spline knots that run on past its ends on both
    /// sides. Its end controls are then off the curve. What joins, splits or
    /// carries on a curve goes by its controls, so every curve is brought into
    /// this form where it is read (Piegl and Tiller, "The NURBS Book", 1997,
    /// section 12.3).
    pub fn ended(self) -> Self
    where
        [f64; D]: Into<[f64; 3]> + From<[f64; 3]>,
    {
        if ends_at_controls(self.degree, &self.knots, self.controls.len()) {
            self
        } else {
            self.stretch(self.domain())
        }
    }
    /// The curve carried on straight past its ends to cover a range.
    pub fn carried_to(&self, range: [f64; 2]) -> Self {
        let mut out = self.clone();
        let p = self.degree;
        let [low, high] = self.domain();
        let steps = |t: f64, end: f64| -> Vec<[f64; D]> {
            let (q, d) = self.at(end);
            (1..=p)
                .map(|j| (t - end) * j as f64 / p as f64)
                .map(|s| std::array::from_fn(|k| q[k] + d[k] * s))
                .collect()
        };
        if range[1] > high {
            out.knots.pop();
            out.knots.extend(vec![range[1]; p + 1]);
            out.controls.extend(steps(range[1], high));
            if let Some(w) = &mut out.weights {
                w.extend(vec![w[w.len() - 1]; p]);
            }
        }
        if range[0] < low {
            out.knots.splice(..1, vec![range[0]; p + 1]);
            out.controls
                .splice(..0, steps(range[0], low).into_iter().rev());
            if let Some(w) = &mut out.weights {
                w.splice(..0, vec![w[0]; p]);
            }
        }
        out
    }
    /// Into how many equal parts each stretch between two knots is cut for
    /// [`summed`]: one where the curve is a polynomial that the rule sums
    /// exactly, and four where it has weights or a higher degree.
    pub fn parts(&self) -> u32 {
        if self.weights.is_some() || self.degree > 8 {
            4
        } else {
            1
        }
    }
    /// The distinct knots inside a range, with its ends. Two that are one but for their
    /// last digits are one, unless the curve moves between them: a piece may take next to
    /// nothing of the parameter and still be a piece of the curve.
    pub fn breaks(&self, range: [f64; 2]) -> Vec<f64> {
        let mut out = vec![range[0]];
        for &k in &self.knots {
            let last = out[out.len() - 1];
            if k <= last || k >= range[1] {
                continue;
            }
            let apart = || {
                let [p, q] = [last, k].map(|t| self.at(t).0);
                (0..D).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>().sqrt() > STANDS
            };
            if k > last + 1e-12 * (1.0 + k.abs()) || apart() {
                out.push(k);
            }
        }
        out.push(range[1]);
        out
    }
}

/// The integral of `of` over the stretches between `breaks`, each cut into
/// `parts` equal parts and summed by Gauss's rule with eight points. The
/// rule is exact for a polynomial of degree 15, so the area that a spline of
/// degree 8 sweeps between two knots is summed to the last digit.
///
/// Every area that a boundary holds is summed by this, in space and in the
/// parameters of a surface. Chords instead make a boundary's area depend on
/// how it is cut into edges, by more than a thin face is wide.
pub fn summed<const N: usize>(
    breaks: &[f64],
    parts: u32,
    of: impl Fn(f64) -> [f64; N],
) -> [f64; N] {
    const GAUSS: [(f64, f64); 4] = [
        (0.183_434_642_495_649_8, 0.362_683_783_378_362),
        (0.525_532_409_916_329, 0.313_706_645_877_887_3),
        (0.796_666_477_413_626_7, 0.222_381_034_453_374_5),
        (0.960_289_856_497_536_3, 0.101_228_536_290_376_3),
    ];
    let mut sum = [0.0; N];
    for pair in breaks.windows(2) {
        let wide = (pair[1] - pair[0]) / f64::from(parts);
        for part in 0..parts {
            let middle = pair[0] + (f64::from(part) + 0.5) * wide;
            for (x, weight) in GAUSS {
                for side in [-1.0, 1.0] {
                    let value = of(middle + 0.5 * wide * side * x);
                    for k in 0..N {
                        sum[k] += 0.5 * wide * weight * value[k];
                    }
                }
            }
        }
    }
    sum
}

/// The curve of an edge in binary64.
#[derive(Clone, Debug, PartialEq)]
pub enum Curve {
    /// A straight line.
    Line {
        /// The point at parameter zero.
        o: V,
        /// The way one unit of the parameter goes.
        d: V,
    },
    /// An ellipse or a circle.
    Ellipse {
        /// The placement of the plane and of the axes of the curve.
        f: Frame,
        /// The half axis along x.
        a: f64,
        /// The half axis along y.
        b: f64,
    },
    /// One branch of a hyperbola.
    Hyperbola {
        /// The placement of the plane and of the axes of the curve.
        f: Frame,
        /// The half axis along x.
        a: f64,
        /// The half axis along y.
        b: f64,
    },
    /// A parabola.
    Parabola {
        /// The placement of the plane and of the axes of the curve.
        f: Frame,
        /// The distance from the vertex to the focus.
        focal: f64,
    },
    /// A spline curve.
    Spline(Spline<3>),
}

impl Curve {
    /// A circle of radius `r` about the z axis of a frame.
    pub fn circle(f: Frame, r: f64) -> Self {
        Self::Ellipse { f, a: r, b: r }
    }
    /// The same curve gone the other way: its point at `t` is this one's at `-t`.
    pub fn reversed(&self) -> Self {
        let back = |f: &Frame| Frame {
            y: mul(f.y, -1.0),
            z: mul(f.z, -1.0),
            ..*f
        };
        match self {
            Self::Line { o, d } => Self::Line {
                o: *o,
                d: mul(*d, -1.0),
            },
            Self::Ellipse { f, a, b } => Self::Ellipse {
                f: back(f),
                a: *a,
                b: *b,
            },
            Self::Hyperbola { f, a, b } => Self::Hyperbola {
                f: back(f),
                a: *a,
                b: *b,
            },
            Self::Parabola { f, focal } => Self::Parabola {
                f: back(f),
                focal: *focal,
            },
            Self::Spline(s) => Self::Spline(Spline {
                degree: s.degree,
                knots: s.knots.iter().rev().map(|knot| -knot).collect(),
                controls: s.controls.iter().rev().copied().collect(),
                weights: (s.weights.as_ref()).map(|all| all.iter().rev().copied().collect()),
                kept: Kept::default(),
            }),
        }
    }
    /// What one of its parameters is in those that the reader of a written file counts:
    /// that takes a parabola by its height over the axis
    /// (`written_unit`).
    pub fn read_unit(&self) -> f64 {
        match self {
            Self::Parabola { focal, .. } => 2.0 * focal,
            _ => 1.0,
        }
    }
    /// The radius, where the curve is a circle.
    pub fn radius(&self) -> Option<f64> {
        match self {
            // The two may differ by the rounding of whoever wrote them.
            Self::Ellipse { a, b, .. } if (a - b).abs() <= 4.0 * f64::EPSILON * a => Some(*a),
            _ => None,
        }
    }
    fn conic(&self) -> Option<(&Frame, Conic)> {
        match self {
            Self::Ellipse { f, a, b } => Some((f, Conic::Ellipse([*a, *b]))),
            Self::Hyperbola { f, a, b } => Some((f, Conic::Hyperbola([*a, *b]))),
            Self::Parabola { f, focal } => Some((f, Conic::Parabola(*focal))),
            Self::Line { .. } | Self::Spline(_) => None,
        }
    }
    /// The point and its first derivative.
    pub fn at(&self, t: f64) -> (V, V) {
        if let Self::Spline(s) = self {
            let [low, high] = s.domain();
            let (p, d) = s.at(t);
            // Past its ends a spline runs on along its end tangent.
            return (along(p, d, t - t.clamp(low, high)), d);
        }
        let [p, d, _] = self.jet(t);
        (p, d)
    }
    /// The point and its first two derivatives.
    pub(crate) fn jet(&self, t: f64) -> [V; 3] {
        match self {
            Self::Line { o, d } => [along(*o, *d, t), *d, [0.0; 3]],
            Self::Spline(s) => {
                let [low, high] = s.domain();
                if (low..=high).contains(&t) {
                    s.jet(t)
                } else {
                    let (p, d) = self.at(t);
                    [p, d, [0.0; 3]]
                }
            }
            Self::Ellipse { .. } | Self::Hyperbola { .. } | Self::Parabola { .. } => {
                let (f, conic) = self.conic().expect("a conic");
                let [p, d, bend] = conic.jet(t).map(|[x, y]| [x, y, 0.0]);
                [f.point(p), f.vector(d), f.vector(bend)]
            }
        }
    }
    /// The part between two parameters as a spline through the same points. A
    /// spline keeps its own.
    pub(crate) fn strand(&self, range: [f64; 2]) -> Option<Arc<Strand>> {
        if let Self::Spline(s) = self {
            return s.kept.strand(|| {
                let controls = (0..s.controls.len()).map(|at| s.weighted(at));
                Strand::new(s.degree, s.knots.clone(), controls.collect())
            });
        }
        self.part(range).map(Arc::new)
    }
    fn part(&self, range: [f64; 2]) -> Option<Strand> {
        match self {
            Self::Line { .. } => {
                let ends = range.map(|t| {
                    let [x, y, z] = self.point(t);
                    [x, y, z, 1.0]
                });
                let [low, high] = range;
                Strand::new(1, vec![low, low, high, high], ends.to_vec())
            }
            _ => {
                let (f, conic) = self.conic()?;
                conic.strand(&f.own(), range)
            }
        }
    }
    /// The curve's parameter at one of [`Self::strand`]'s.
    pub(crate) fn of_strand(&self, strand: &Strand, x: f64) -> f64 {
        let Some((_, conic)) = self.conic() else {
            return x;
        };
        let ([low, high], inner) = (strand.domain(), strand.breaks());
        let after = inner.partition_point(|knot| *knot <= x);
        let from = if after == 0 { low } else { inner[after - 1] };
        conic.between([from, inner.get(after).copied().unwrap_or(high)], x)
    }
    /// The point at a parameter.
    pub fn point(&self, t: f64) -> V {
        match self {
            Self::Spline(s) if (s.domain()[0]..=s.domain()[1]).contains(&t) => {
                let [p] = s.jet(t);
                p
            }
            _ => self.at(t).0,
        }
    }
    /// The way the curve goes. A spline may slow to a stand, at an end most of
    /// all, as one often does that a fit runs into a pole. What is left of its
    /// derivative beside that place is rounding and points anywhere, so there it
    /// is the way from a little before to a little after.
    pub fn tangent(&self, t: f64) -> Option<V> {
        let Self::Spline(s) = self else {
            return unit(self.at(t).1);
        };
        let [low, high] = s.domain();
        let [_, d, bend] = self.jet(t);
        // At a distance s from a stand of any order the derivative is at most s
        // times the next one.
        if norm(d) > 1e-5 * (high - low) * norm(bend) {
            return unit(d);
        }
        let step = 1e-4 * (high - low);
        let ends = [(t - step).max(low), (t + step).min(high)];
        let [from, to] = ends.map(|t| self.point(t));
        unit(sub(to, from)).or_else(|| unit(d))
    }
    /// The turn after which the parameter comes back to its start, for an ellipse or a circle.
    pub fn period(&self) -> Option<f64> {
        matches!(self, Self::Ellipse { .. }).then_some(TAU)
    }
    /// The parameter of the nearest point that steps from a start lead to.
    pub fn refine(&self, p: V, start: f64, range: Option<[f64; 2]>) -> f64 {
        let jet = |[t, _]: Uv| {
            let [q, d, bend] = self.jet(t);
            Some(Jet {
                p: q,
                d: [d, [0.0; 3]],
                dd: [bend, [0.0; 3], [0.0; 3]],
            })
        };
        let found = climb(jet, p, [start, 0.0], [range, None], [false; 2], grain(p));
        found.map_or(start, |found| found.uv[0])
    }
    /// The parameter of the nearest point of the whole curve, on the branch
    /// nearest `near` for a closed one.
    pub fn project(&self, p: V, near: f64) -> f64 {
        let turn = |t: f64| t + ((near - t) / TAU).round() * TAU;
        match self {
            Self::Line { o, d } => dot(sub(p, *o), *d) / dot(*d, *d),
            Self::Ellipse { f, a, b } if a.total_cmp(b).is_eq() => {
                let l = f.local(p);
                turn(libm::atan2(l[1], l[0]))
            }
            Self::Spline(s) => {
                let range = s.domain();
                // A closed curve has its joint at both ends. The search starts at
                // the first, and the other is no nearer.
                let joint =
                    (dist(self.point(range[0]), self.point(range[1])) < 1e-9).then_some(range[0]);
                self.strand(range)
                    .and_then(|strand| strand.nearest(p, joint, false, || true))
                    .map_or(range[0], |found| found.at.uv[0])
            }
            Self::Ellipse { .. } | Self::Hyperbola { .. } | Self::Parabola { .. } => {
                let (f, conic) = self.conic().expect("a conic");
                let [x, y, _] = f.local(p);
                let t = conic.foot([x, y]);
                if self.period().is_some() { turn(t) } else { t }
            }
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
                kept: Default::default(),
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
    /// Half the integral of `(p - o) x p'` over a part of the curve: the area
    /// that the line from `o` to the curve's point sweeps, as a vector along
    /// the normal of the plane it sweeps in.
    ///
    /// Summed round a closed boundary in a plane this is the area inside,
    /// wherever `o` is and however the boundary is cut into edges (Green's
    /// theorem). A line and a conic have it in closed form: about its centre a
    /// conic sweeps at a constant rate, or for a parabola as the square of its
    /// parameter. A spline is summed between its knots ([`summed`]).
    pub fn swept(&self, [low, high]: [f64; 2], o: V) -> V {
        let (from, to) = (self.point(low), self.point(high));
        // About another point than the centre, the chord adds its share.
        let about = |centre: V, own: V| mul(add(cross(sub(centre, o), sub(to, from)), own), 0.5);
        match self {
            Self::Line { .. } => mul(cross(sub(from, o), sub(to, o)), 0.5),
            Self::Ellipse { f, a, b } | Self::Hyperbola { f, a, b } => {
                about(f.o, mul(f.z, a * b * (high - low)))
            }
            Self::Parabola { f, focal } => {
                let cubes = high * high * high - low * low * low;
                about(f.o, mul(f.z, -2.0 / 3.0 * focal * focal * cubes))
            }
            Self::Spline(s) => summed(&s.breaks([low, high]), s.parts(), |t| {
                let (p, d) = self.at(t);
                mul(cross(sub(p, o), d), 0.5)
            }),
        }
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

/// Puts knots into a row of controls until the spline goes through one of them
/// at a parameter (Boehm, 1980).
fn passed_through(line: &mut Vec<[f64; 4]>, own: &mut Vec<f64>, p: usize, cut: f64) {
    while own.iter().filter(|k| k.total_cmp(&cut).is_eq()).count() < p {
        let k = own.iter().rposition(|k| *k <= cut).expect("a knot below");
        *line = (0..=line.len())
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
                    // At the curve's own last parameter there is no control on
                    // this side, and none is needed.
                    if a <= 0.0 {
                        line[j - 1]
                    } else {
                        std::array::from_fn(|c| a * line[j][c] + (1.0 - a) * line[j - 1][c])
                    }
                }
            })
            .collect();
        own.insert(k + 1, cut);
    }
}

/// Whether a spline with these knots goes through its first and its last
/// control. The outermost knot on either side has no part in the curve.
fn ends_at_controls(degree: usize, knots: &[f64], count: usize) -> bool {
    let same = |a: usize, b: usize| knots[a].total_cmp(&knots[b]).is_eq();
    degree == 0 || same(1, degree) && same(count, count + degree - 1)
}

/// A tensor product spline with full knot vectors and u-major controls.
#[derive(Clone, Debug, PartialEq)]
pub struct Patch {
    /// The degree in u and in v.
    pub degree: [usize; 2],
    /// The full knot vector in u and in v.
    pub knots: [Vec<f64>; 2],
    /// The control points, one row for each index in u.
    pub controls: Vec<Vec<V>>,
    /// The weights of the control points, where the patch is rational.
    pub weights: Option<Vec<Vec<f64>>>,
    /// What has been read of the patch for searches on it.
    pub samples: Samples,
}

/// A piece of a patch that is nearly flat, in a box that holds it.
#[derive(Clone, Copy, Debug)]
struct Cell {
    bounds: Bounds,
    part: [[f64; 2]; 2],
}

/// The pieces of a patch that a search for a foot goes through, and whether
/// the patch closes on itself in each direction, and its size. Read once.
#[derive(Clone, Debug, Default)]
pub struct Samples {
    net: std::sync::OnceLock<std::sync::Arc<Net>>,
    cells: std::sync::OnceLock<Vec<Cell>>,
    closed: std::sync::OnceLock<[bool; 2]>,
    poles: std::sync::OnceLock<Vec<V>>,
    size: std::sync::OnceLock<f64>,
    held: Arc<Mutex<Readings>>,
}

impl PartialEq for Samples {
    /// They follow from the patch, so they never tell two patches apart.
    fn eq(&self, _: &Self) -> bool {
        true
    }
}

impl Patch {
    /// The parameters over which the patch is defined.
    pub fn domain(&self) -> [[f64; 2]; 2] {
        let count = [self.controls.len(), self.controls[0].len()];
        std::array::from_fn(|i| [self.knots[i][self.degree[i]], self.knots[i][count[i]]])
    }
    /// The patch as points are worked out on it.
    fn net(&self) -> &Net {
        self.samples.net.get_or_init(|| {
            std::sync::Arc::new(self.read().expect("a patch checked where it was made"))
        })
    }
    /// The controls, to be changed. What was kept of the patch as it was is
    /// dropped, or it would go on answering for the old one.
    pub fn change(&mut self) -> &mut Vec<Vec<V>> {
        self.samples = Samples::default();
        &mut self.controls
    }
    fn read(&self) -> Option<Net> {
        let controls = self.homogeneous().into_iter().flatten().collect();
        Net::new(self.degree, self.knots.clone(), controls)
    }
    /// The patch, if points of it can be worked out.
    pub fn sound(self) -> Option<Self> {
        let net = self.read()?;
        let _ = self.samples.net.set(std::sync::Arc::new(net));
        Some(self)
    }
    /// The point and the derivatives along u and v.
    pub fn at(&self, uv: Uv) -> (V, V, V) {
        let Jet { p, d: [du, dv], .. } = self.net().slopes(uv, Knot::Starts);
        (p, du, dv)
    }
    /// The three second derivatives beside what [`Self::at`] gives: twice along
    /// the first parameter, once along each, and twice along the second.
    fn bends(&self, uv: Uv) -> ((V, V, V), [V; 3]) {
        let Jet { p, d: [du, dv], dd } = self.net().jet(uv, Knot::Starts);
        ((p, du, dv), dd)
    }
    /// [`Surface::pole_normal`] of a border along either parameter.
    fn pole_normal(&self, uv: Uv) -> Option<V> {
        let ((_, du, dv), [_, mixed, _]) = self.bends(uv);
        let domain = self.domain();
        let inward = |k: usize| {
            let [low, high] = domain[k];
            let side = if uv[k] - low <= high - uv[k] {
                1.0
            } else {
                -1.0
            };
            mul(mixed, side)
        };
        if norm(du) <= norm(dv) {
            normal_of(inward(1), dv)
        } else {
            normal_of(du, inward(0))
        }
    }
}

impl Patch {
    /// A curve as a patch of one row.
    fn of_row<const D: usize>(curve: &Spline<D>) -> Self
    where
        [f64; D]: Into<[f64; 3]>,
    {
        Self {
            degree: [curve.degree, 0],
            knots: [curve.knots.clone(), vec![0.0, 1.0]],
            controls: curve.controls.iter().map(|c| vec![(*c).into()]).collect(),
            weights: curve
                .weights
                .as_ref()
                .map(|w| w.iter().map(|w| vec![*w]).collect()),
            samples: Samples::default(),
        }
    }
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
    /// The patch closed where two opposite borders miss each other by no more than `slack`
    /// and next to nothing of its size: each goes half of the way. `None` where no two do.
    /// `apart` says of a direction that its two borders are not one, however near they are.
    pub fn closed_within(&self, slack: f64, apart: impl Fn(usize) -> bool) -> Option<Self> {
        let mut out = Self {
            samples: Samples::default(),
            ..self.clone()
        };
        let count = [self.controls.len(), self.controls[0].len()];
        let mut any = false;
        for i in (0..2).filter(|i| !self.closed()[*i]) {
            let at = |k: usize, j: usize| if i == 0 { (k, j) } else { (j, k) };
            let (last, across) = (count[i] - 1, 0..count[1 - i]);
            let point = |k: usize, j: usize| self.controls[at(k, j).0][at(k, j).1];
            let even = self.weights.as_ref().is_none_or(|w| {
                let weight = |k: usize, j: usize| w[at(k, j).0][at(k, j).1];
                let mut row = across.clone();
                row.all(|j| (weight(0, j) - weight(last, j)).abs() <= 1e-9 * weight(0, j))
            });
            let gap = across.clone().map(|j| dist(point(0, j), point(last, j)));
            let gap = gap.fold(0.0, f64::max);
            let size = across
                .clone()
                .flat_map(|j| (1..last).map(move |k| dist(point(0, j), point(k, j))));
            let size = size.fold(0.0, f64::max);
            let ended = ends_at_controls(self.degree[i], &self.knots[i], count[i]);
            if !even || !ended || gap > slack.min(1e-2 * size) || apart(i) {
                continue;
            }
            for j in across {
                let middle = mul(add(point(0, j), point(last, j)), 0.5);
                for (a, b) in [at(0, j), at(last, j)] {
                    out.controls[a][b] = middle;
                }
            }
            any = true;
        }
        any.then_some(out)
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
    /// The same surface with its parameter in direction `i` so much larger.
    fn a_turn_on(&self, i: usize, turn: f64) -> Self {
        let mut next = self.clone();
        next.knots[i].iter_mut().for_each(|k| *k += turn);
        next.samples = Samples::default();
        next
    }
    /// The same surface with its first parameter for its second. Its normal looks the
    /// other way.
    pub fn swapped(&self) -> Self {
        fn across<T: Copy>(rows: &[Vec<T>]) -> Vec<Vec<T>> {
            (0..rows[0].len())
                .map(|j| rows.iter().map(|row| row[j]).collect())
                .collect()
        }
        let ([m, n], [u, v]) = (self.degree, &self.knots);
        Self {
            degree: [n, m],
            knots: [v.clone(), u.clone()],
            controls: across(&self.controls),
            weights: self.weights.as_deref().map(across),
            samples: Default::default(),
        }
    }
    /// The same surface with its first parameter run backwards between the same ends.
    /// Its normal looks the other way.
    pub fn backwards(&self) -> Self {
        let [from, to] = self.domain()[0];
        let mut out = self.clone();
        out.samples = Default::default();
        out.controls.reverse();
        if let Some(weights) = &mut out.weights {
            weights.reverse();
        }
        out.knots[0].reverse();
        for knot in &mut out.knots[0] {
            *knot = from + (to - *knot);
        }
        out
    }
    /// The same closed surface with its borders in direction `i` moved to
    /// `cut`. The old seam becomes an inner knot of full multiplicity.
    ///
    /// The parameter goes on from `cut` for one turn, wherever `cut` is. A
    /// reader that finds the start of an edge by whole turns may find it a last
    /// digit before the end, and reads the edge from there on.
    pub fn rolled(&self, i: usize, cut: f64) -> Self {
        let p = self.degree[i];
        let [from, to] = self.domain()[i];
        // The border is there already. Cut a last digit beside it, the row of
        // knots would end in one more than any reader takes. At the end it is
        // the border of the next turn.
        let near = 1e-12 * (to - from);
        if cut <= from + near {
            return self.clone();
        }
        if cut >= to - near {
            return self.a_turn_on(i, to - from);
        }
        // So is a knot a last digit beside the cut: it is where the cut goes.
        let cut = self.knots[i]
            .iter()
            .copied()
            .find(|knot| (knot - cut).abs() <= near)
            .unwrap_or(cut);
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
            passed_through(&mut line, &mut own, p, cut);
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
    /// The same patch with its outer controls on its borders
    /// ([`Spline::ended`]).
    pub fn ended(self) -> Self {
        let count = [self.controls.len(), self.controls[0].len()];
        (0..2).fold(self, |patch, i| {
            if ends_at_controls(patch.degree[i], &patch.knots[i], count[i]) {
                patch
            } else {
                patch.stretch(i, patch.domain()[i])
            }
        })
    }
    /// The part of the patch between two values of a parameter, as a patch that
    /// ends there.
    pub fn stretch(&self, i: usize, [from, to]: [f64; 2]) -> Self {
        let p = self.degree[i];
        let [low, high] = self.domain()[i];
        let near = 1e-12 * (high - low);
        let from = if from <= low + near { low } else { from };
        let to = if to >= high - near { high } else { to };
        let net = self.homogeneous();
        let [m, n] = [net.len(), net[0].len()];
        let [rows, length] = if i == 0 { [n, m] } else { [m, n] };
        let mut knots = Vec::new();
        let mut out: Vec<Vec<[f64; 4]>> = Vec::with_capacity(rows);
        for row in 0..rows {
            let of = |k: usize| if i == 0 { net[k][row] } else { net[row][k] };
            let mut line: Vec<[f64; 4]> = (0..length).map(of).collect();
            let mut own = self.knots[i].clone();
            for cut in [from, to] {
                passed_through(&mut line, &mut own, p, cut);
            }
            let first = |t: f64| own.iter().position(|k| *k >= t).expect("a knot");
            // The controls the surface goes through at the two ends.
            let [start, end] = [from, to].map(|t| first(t).max(1) - 1);
            out.push(line[start..=end].to_vec());
            knots = vec![from; p + 1];
            knots.extend(own.iter().filter(|k| **k > from && **k < to));
            knots.extend(vec![to; p + 1]);
        }
        let length = out[0].len();
        let [m, n] = if i == 0 {
            [length, rows]
        } else {
            [rows, length]
        };
        let read = |a: usize, b: usize| if i == 0 { out[b][a] } else { out[a][b] };
        let grid = |of: &dyn Fn([f64; 4]) -> V| -> Vec<Vec<V>> {
            (0..m)
                .map(|a| (0..n).map(|b| of(read(a, b))).collect())
                .collect()
        };
        let mut both = self.knots.clone();
        both[i] = knots;
        Self {
            degree: self.degree,
            knots: both,
            controls: grid(&|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]]),
            weights: self.weights.as_ref().map(|_| {
                (0..m)
                    .map(|a| (0..n).map(|b| read(a, b)[3]).collect())
                    .collect()
            }),
            samples: Samples::default(),
        }
    }
    /// The control points of the patch over a part of one knot span in each
    /// direction, as that part's own Bezier patch (Ramshaw, "Blossoming",
    /// 1987), in homogeneous coordinates. The part lies in their hull.
    pub fn net4(&self, spans: [usize; 2], part: [[f64; 2]; 2]) -> Vec<Vec<[f64; 4]>> {
        self.net()
            .piece_on(spans, part)
            .chunks(self.degree[1] + 1)
            .map(<[_]>::to_vec)
            .collect()
    }
    /// [`Self::net4`] as points.
    fn points(&self, spans: [usize; 2], part: [[f64; 2]; 2]) -> Vec<Vec<V>> {
        self.net4(spans, part)
            .into_iter()
            .map(|row| {
                row.into_iter()
                    .map(|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]])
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
                let net = self.points(spans, part);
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
    /// The patch carried on past every border it does not close at, by a length.
    pub fn carried_on(&self, by: f64) -> Self {
        self.longer(by, false)
    }
    /// The patch, to be written, carried on past those of its borders where its own
    /// polynomials go on so far. It has no more knots than it had: one at the old border
    /// would be a line across it that is no part of its shape, and edges run along there.
    pub fn grown(&self, by: f64) -> Self {
        self.longer(by, true)
    }
    fn longer(&self, by: f64, plain: bool) -> Self {
        let closed = self.closed();
        let mut out = Self {
            samples: Samples::default(),
            ..self.clone()
        };
        for i in (0..2).filter(|i| !closed[*i]) {
            for end in 0..2 {
                if let Some(longer) = out.carried(i, end, by, plain) {
                    out = longer;
                }
            }
        }
        out
    }
    /// One border of a patch carried on. Within half of the last span the
    /// patch's own polynomials go on, so a round wall stays round. Farther out
    /// they swing, and the patch goes on straight in its tangent planes. A `plain`
    /// one has a longer last span in place of a piece more, and does not go
    /// farther. `None` where it would, or where its border is one point; and for
    /// either where the surface stands still at the border, or the knots do not
    /// end there.
    fn carried(&self, i: usize, end: usize, by: f64, plain: bool) -> Option<Self> {
        let p = self.degree[i];
        // The rows of controls along the direction, the border last.
        let own = |a: usize, b: usize| {
            let (c, w) = (
                self.controls[a][b],
                self.weights.as_ref().map_or(1.0, |w| w[a][b]),
            );
            [c[0] * w, c[1] * w, c[2] * w, w]
        };
        let count = [self.controls.len(), self.controls[0].len()];
        let mut rows: Vec<Vec<[f64; 4]>> = (0..count[i])
            .map(|k| {
                (0..count[1 - i])
                    .map(|j| if i == 0 { own(k, j) } else { own(j, k) })
                    .collect()
            })
            .collect();
        let mut knots = self.knots[i].clone();
        let turn = |knots: &mut Vec<f64>, rows: &mut Vec<Vec<[f64; 4]>>| {
            knots.reverse();
            knots.iter_mut().for_each(|k| *k = -*k);
            rows.reverse();
        };
        if end == 0 {
            turn(&mut knots, &mut rows);
        }
        let n = rows.len();
        let b = knots[n];
        if p == 0 || knots[n + p] > b || knots[n - 1] >= b {
            return None;
        }
        // Past a pole the surface comes back over itself.
        let place = |c: &[f64; 4]| -> V { std::array::from_fn(|k| c[k] / c[3]) };
        let tip = place(&rows[n - 1][0]);
        if plain && rows[n - 1].iter().all(|c| dist(place(c), tip) < 1e-7) {
            return None;
        }
        let last = b - knots[n - 1];
        let slope = |j: usize| -> [f64; 4] {
            std::array::from_fn(|k| (rows[n - 1][j][k] - rows[n - 2][j][k]) * p as f64 / last)
        };
        let speeds: Vec<f64> = (0..rows[0].len())
            .map(|j| {
                let (a, d) = (rows[n - 1][j], slope(j));
                let v: V = std::array::from_fn(|k| (d[k] - a[k] / a[3] * d[3]) / a[3]);
                norm(v)
            })
            .collect();
        let speed = speeds.iter().sum::<f64>() / speeds.len() as f64;
        if speed * last < 1e-9 {
            return None;
        }
        let h = by / speed;
        let natural = || -> Option<Vec<Vec<[f64; 4]>>> {
            (h <= 0.5 * last).then_some(())?;
            // Each control is the last span's polynomial at its own knots. Those of a
            // new piece start at the old border, and those of a longer span before it.
            let more: Vec<Vec<[f64; 4]>> = (1..=p)
                .map(|high| {
                    (0..rows[0].len())
                        .map(|j| {
                            let s = n - 1;
                            let mut d: Vec<[f64; 4]> =
                                (0..=p).map(|k| rows[s - p + k][j]).collect();
                            for r in 1..=p {
                                let own = if plain { knots[s - p + r] } else { b };
                                let t = if r <= high { b + h } else { own };
                                for k in (r..=p).rev() {
                                    let (from, to) = (knots[s + k - p], knots[s + 1 + k - r]);
                                    let a = (t - from) / (to - from);
                                    d[k] = std::array::from_fn(|c| {
                                        (1.0 - a) * d[k - 1][c] + a * d[k][c]
                                    });
                                }
                            }
                            d[p]
                        })
                        .collect()
                })
                .collect();
            let fair = more.iter().all(|row| {
                row.iter()
                    .zip(&rows[n - 1])
                    .all(|(c, e)| c[3] > 0.25 * e[3] && c[3] < 4.0 * e[3])
            });
            fair.then_some(more)
        };
        let longer = natural();
        if longer.is_none() && plain {
            return None;
        }
        let kept = if plain { n - p } else { n };
        let more = longer.unwrap_or_else(|| {
            // The weights go on level, which only changes how fast the
            // parameter runs.
            let (mut rise, mut all) = (0.0, 0.0);
            for j in 0..rows[0].len() {
                rise += slope(j)[3];
                all += rows[n - 1][j][3];
            }
            let level = rise / all;
            (1..=p)
                .map(|k| {
                    let s = h * k as f64 / p as f64;
                    (0..rows[0].len())
                        .map(|j| {
                            let (a, d) = (rows[n - 1][j], slope(j));
                            std::array::from_fn(|c| a[c] + s * (d[c] - level * a[c]))
                        })
                        .collect()
                })
                .collect()
        });
        if more.iter().flatten().any(|c| c[3] <= 0.0) {
            return None;
        }
        rows.truncate(kept);
        rows.extend(more);
        knots.truncate(kept + p);
        knots.extend(std::iter::repeat_n(b + h, p + 1));
        if end == 0 {
            turn(&mut knots, &mut rows);
        }
        let at = |a: usize, b: usize| if i == 0 { rows[a][b] } else { rows[b][a] };
        let count = if i == 0 {
            [rows.len(), count[1]]
        } else {
            [count[0], rows.len()]
        };
        let net = |f: &dyn Fn([f64; 4]) -> V| -> Vec<Vec<V>> {
            (0..count[0])
                .map(|a| (0..count[1]).map(|b| f(at(a, b))).collect())
                .collect()
        };
        let mut all = self.knots.clone();
        all[i] = knots;
        Self {
            degree: self.degree,
            knots: all,
            controls: net(&|c| [c[0] / c[3], c[1] / c[3], c[2] / c[3]]),
            weights: self.weights.as_ref().map(|_| {
                (0..count[0])
                    .map(|a| (0..count[1]).map(|b| at(a, b)[3]).collect())
                    .collect()
            }),
            samples: Samples::default(),
        }
        .sound()
    }
    /// A box round the patch over a range of its parameters.
    pub fn bounds_over(&self, range: [[f64; 2]; 2]) -> Bounds {
        let mut out = Bounds::EMPTY;
        for cell in self.cells() {
            // Only the part of the piece in the range counts: a small face on
            // a large patch has a small box.
            let part: [[f64; 2]; 2] = std::array::from_fn(|i| {
                [
                    cell.part[i][0].max(range[i][0]),
                    cell.part[i][1].min(range[i][1]),
                ]
            });
            if part.iter().any(|[from, to]| from > to) {
                continue;
            }
            let spans = std::array::from_fn(|i| {
                let last = self.knots[i].len() - self.degree[i] - 2;
                (self.degree[i]..last)
                    .find(|s| cell.part[i][0] < self.knots[i][s + 1])
                    .unwrap_or(last)
            });
            for c in self.points(spans, part).into_iter().flatten() {
                out.take(c);
            }
        }
        out
    }
    /// Whether a place is on a border that the patch does not close at.
    fn at_border(&self, uv: Uv) -> bool {
        let (domain, closed) = (self.domain(), self.closed());
        (0..2).any(|i| !closed[i] && (uv[i] <= domain[i][0] || uv[i] >= domain[i][1]))
    }
    /// The parameters of the nearest point there is. `near` is where the search
    /// looks first, and does not change what it finds.
    fn nearest(&self, p: V, near: Option<Uv>) -> Uv {
        let look = || {
            count_uncharged_work(1);
            true
        };
        let found = self.net().nearest(p, near, self.closed(), look);
        found.map_or(self.domain().map(|[a, b]| 0.5 * (a + b)), |found| {
            found.at.uv
        })
    }
    /// The parameters of the nearest point that steps from a start lead to.
    fn descend(&self, p: V, start: Uv) -> Uv {
        let net = self.net();
        let jet = |uv| {
            count_uncharged_work(1);
            Some(net.jet(uv, Knot::Starts))
        };
        let limits = self.domain().map(Some);
        climb(jet, p, start, limits, self.closed(), net.grain(p)).map_or(start, |found| found.uv)
    }
}

/// A surface of a face in binary64.
#[derive(Clone, Debug, PartialEq)]
pub enum Surface {
    /// The plane through the origin of the frame, square to its z axis.
    Plane(Frame),
    /// A cylinder about the z axis of a frame.
    Cylinder {
        /// The placement of the cylinder.
        f: Frame,
        /// The radius.
        r: f64,
    },
    /// The radius at the frame's origin and the tangent of the half angle.
    Cone {
        /// The placement of the cone.
        f: Frame,
        /// The radius at the origin of the frame.
        r: f64,
        /// The tangent of the half angle.
        slope: f64,
    },
    /// A ball about the origin of a frame.
    Sphere {
        /// The placement of the ball.
        f: Frame,
        /// The radius.
        r: f64,
    },
    /// A ring about the z axis of a frame.
    Torus {
        /// The placement of the ring.
        f: Frame,
        /// The radius of the circle that the tube follows.
        major: f64,
        /// The radius of the tube.
        minor: f64,
    },
    /// A spline surface.
    Patch(Patch),
    /// `u` is the angle about `f.z` and `v` the curve's parameter.
    Revolution {
        /// The curve that is turned.
        curve: Profile,
        /// The placement of the axis, which is its z axis.
        f: Frame,
        /// The parameters of the curve that are turned.
        range: [f64; 2],
    },
}

/// A foot of a point on a surface.
#[derive(Clone, Copy, Debug)]
pub struct Foot {
    /// The parameters of the foot on the surface.
    pub uv: Uv,
    /// The distance, positive on the side of the surface's own normal.
    pub signed: f64,
    /// The gradient of `signed`.
    pub normal: V,
    /// Whether the foot is held at a border of the surface.
    pub border: bool,
}

/// The foot of a point at a place of a surface, from what the surface is there.
/// `normal` is the surface's own there, where it has one.
fn foot_at(p: V, uv: Uv, q: V, normal: Option<V>, border: bool) -> Foot {
    let off = sub(p, q);
    let normal = normal.or_else(|| unit(off)).unwrap_or([0.0, 0.0, 1.0]);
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

/// The unit normal of two derivatives, where they have one.
fn normal_of(du: V, dv: V) -> Option<V> {
    let n = cross(du, dv);
    (norm(n) > 1e-12 * (1e-300 + norm(du) * norm(dv))).then(|| unit(n))?
}

impl Surface {
    /// The frame of the surface, where it is a plane.
    pub fn plane_frame(&self) -> Option<&Frame> {
        match self {
            Self::Plane(f) => Some(f),
            _ => None,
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
    /// The period of each parameter, where it comes back to its start.
    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Plane(_) | Self::Patch(_) => [None, None],
            Self::Torus { .. } => [Some(TAU), Some(TAU)],
            // An arc that is no whole turn has two ends, and so has a turn that
            // starts on the axis: the surface comes to a point there, and what
            // is past the point is its other side.
            Self::Revolution { curve, range, f } => {
                let whole = |turn: &f64| {
                    range[1] - range[0] >= turn * (1.0 - 1e-9) && !on_axis(curve, f, range[0])
                };
                [Some(TAU), curve.period().filter(whole)]
            }
            _ => [Some(TAU), None],
        }
    }
    /// Whether both ends of a turned profile are at a place on the axis.
    pub fn ends_meet(&self, p: V, near: f64) -> bool {
        let Self::Revolution { curve, f, range } = self else {
            return false;
        };
        let end = |v: f64| on_axis(curve, f, v) && dist(curve.point(v), p) <= near;
        range.iter().all(|v| end(*v))
    }
    /// What each parameter comes back to its start after: the period where it has one,
    /// and all of a spline that ends where it starts.
    pub fn turns(&self) -> [Option<f64>; 2] {
        match self {
            Self::Patch(patch) => {
                let (closed, d) = (patch.closed(), patch.domain());
                std::array::from_fn(|i| closed[i].then(|| d[i][1] - d[i][0]))
            }
            Self::Revolution { curve, f, range } => {
                let [round, along] = self.periods();
                let whole = || {
                    let [from, to] = range.map(|v| curve.point(v));
                    let closes = range[1] > range[0] && dist(from, to) < 1e-6;
                    (closes && !on_axis(curve, f, range[0])).then(|| range[1] - range[0])
                };
                [round, along.or_else(whole)]
            }
            _ => self.periods(),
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
    /// A surface with a formula, and its frame.
    fn round(&self) -> Option<(&Frame, Round)> {
        Some(match self {
            Self::Plane(f) => (f, Round::Plane),
            Self::Cylinder { f, r } => (f, Round::Cylinder(*r)),
            Self::Cone { f, r, slope } => (
                f,
                Round::Cone {
                    r: *r,
                    slope: *slope,
                },
            ),
            Self::Sphere { f, r } => (f, Round::Sphere(*r)),
            Self::Torus { f, major, minor } => (
                f,
                Round::Torus {
                    major: *major,
                    minor: *minor,
                    tube: Tube::Outer,
                },
            ),
            Self::Patch(_) | Self::Revolution { .. } => return None,
        })
    }
    /// The point and the two first derivatives.
    pub fn at(&self, uv: Uv) -> (V, V, V) {
        match self {
            Self::Patch(p) => p.at(uv),
            Self::Revolution { curve, f, .. } => {
                let (p, d) = curve.at(uv[1]);
                let (l, m) = (f.local(p), f.vector_local(d));
                let (s, c) = libm::sincos(uv[0]);
                let turn = |q: V| [q[0] * c - q[1] * s, q[0] * s + q[1] * c, q[2]];
                let q = turn(l);
                (f.point(q), f.vector([-q[1], q[0], 0.0]), f.vector(turn(m)))
            }
            _ => {
                let (f, round) = self.round().expect("a surface with a formula");
                let Jet { p, d: [du, dv], .. } = round.jet(&f.own(), uv);
                (p, du, dv)
            }
        }
    }
    /// [`Self::jet`] at some places along a line, where the parameter `across` changes
    /// and the other is `at`.
    pub fn jets(&self, across: usize, at: f64, places: &[f64], each: &mut dyn FnMut(Jet)) {
        if let Self::Patch(patch) = self {
            let places = places.iter().copied();
            return patch.net().jets_along(across, at, places, each);
        }
        for place in places {
            let mut uv = [at; 2];
            uv[across] = *place;
            each(self.jet(uv));
        }
    }
    /// The point with its first and second derivatives.
    pub fn jet(&self, uv: Uv) -> Jet {
        match self {
            Self::Patch(p) => p.net().jet(uv, Knot::Starts),
            Self::Revolution { curve, f, .. } => {
                let [p, d, bend] = curve.jet(uv[1]);
                let (s, c) = libm::sincos(uv[0]);
                let turn = |q: V| [q[0] * c - q[1] * s, q[0] * s + q[1] * c, q[2]];
                let around = |q: V| [-q[1], q[0], 0.0];
                let (q, m) = (turn(f.local(p)), turn(f.vector_local(d)));
                Jet {
                    p: f.point(q),
                    d: [f.vector(around(q)), f.vector(m)],
                    dd: [
                        f.vector([-q[0], -q[1], 0.0]),
                        f.vector(around(m)),
                        f.vector(turn(f.vector_local(bend))),
                    ],
                }
            }
            _ => {
                let (f, round) = self.round().expect("a surface with a formula");
                round.jet(&f.own(), uv)
            }
        }
    }
    /// The forms that other readers share: a surface with a formula and its frame.
    pub fn formula(&self) -> Option<(binary64::Frame, Round)> {
        self.round().map(|(f, round)| (f.own(), round))
    }
    /// The point at a pair of parameters.
    pub fn point(&self, uv: Uv) -> V {
        match (self, self.round()) {
            (_, Some((f, round))) => round.point(&f.own(), uv).0,
            (Self::Patch(p), _) => p.net().point(uv),
            _ => self.at(uv).0,
        }
    }
    /// The surface carried on past its borders by a length. `None` where it has
    /// none, as a plane or a whole ring.
    pub fn carried_on(&self, by: f64) -> Option<Self> {
        match self {
            Self::Patch(patch) => Some(Self::Patch(patch.carried_on(by))),
            Self::Revolution { curve, f, range } => {
                let (curve, range) = turned_on(curve, f, *range, by)?;
                Some(Self::Revolution {
                    curve: Profile::from(curve),
                    f: *f,
                    range,
                })
            }
            _ => None,
        }
    }
    /// The parts of a line in which it can be within `near` of the surface, in
    /// order and apart. Elsewhere no search need look.
    pub fn along_line(&self, line: (V, V), range: [f64; 2], near: f64) -> Vec<[f64; 2]> {
        let mut all = match self {
            Self::Patch(p) => {
                let held = p.cells().iter();
                held.filter_map(|cell| cell.bounds.grown(near).clip(line.0, line.1))
                    .map(|[a, b]| [a.max(range[0]), b.min(range[1])])
                    .filter(|[a, b]| a <= b)
                    .collect()
            }
            Self::Revolution {
                curve,
                f,
                range: own,
            } => match curve.along_line(f, *own, line, range, near) {
                Some(all) => all,
                None => vec![range],
            },
            _ => vec![range],
        };
        all.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let mut out: Vec<[f64; 2]> = Vec::new();
        for [a, b] in all {
            match out.last_mut() {
                Some(last) if a <= last[1] => last[1] = last[1].max(b),
                _ => out.push([a, b]),
            }
        }
        out
    }
    /// The surface's own unit normal, the direction of `Su x Sv`.
    pub fn normal_at(&self, uv: Uv) -> Option<V> {
        self.normal_from(uv, self.at(uv))
    }
    /// [`Self::normal_at`] from the derivatives there. About a pole a full turn
    /// is no longer than rounding, and what is left of it has no direction.
    fn normal_from(&self, uv: Uv, (_, du, dv): (V, V, V)) -> Option<V> {
        let pole = || self.pole_normal(uv);
        let long = match self {
            Self::Revolution { range, .. } => [TAU, range[1] - range[0]],
            Self::Patch(patch) => patch.domain().map(|[low, high]| high - low),
            _ => return normal_of(du, dv),
        };
        let (a, b) = (long[0] * norm(du), long[1] * norm(dv));
        if a.min(b) <= 1e-9 * a.max(b) {
            pole().or_else(|| normal_of(du, dv))
        } else {
            normal_of(du, dv).or_else(pole)
        }
    }
    /// The normal at a point that a border of the surface is drawn together to:
    /// what the normals inside go to on the way there. The derivative along the
    /// border is nothing at it and grows inward by the mixed second one.
    fn pole_normal(&self, uv: Uv) -> Option<V> {
        let inward = |t: f64, [low, high]: [f64; 2]| if t - low <= high - t { 1.0 } else { -1.0 };
        match self {
            Self::Revolution { curve, f, range } => {
                let l = f.vector_local(curve.at(uv[1]).1);
                let (s, c) = libm::sincos(uv[0]);
                let q = [l[0] * c - l[1] * s, l[0] * s + l[1] * c, l[2]];
                let round = f.vector([-q[1], q[0], 0.0]);
                normal_of(mul(round, inward(uv[1], *range)), f.vector(q))
            }
            Self::Patch(patch) => patch.pole_normal(uv),
            _ => None,
        }
    }
    fn foot_of(&self, p: V, uv: Uv, border: bool) -> Foot {
        let at = self.at(uv);
        foot_at(p, uv, at.0, self.normal_from(uv, at), border)
    }
    /// The foot of a point. `seed` starts the search on a spline and picks
    /// the turn of a periodic parameter.
    pub fn foot(&self, p: V, seed: Option<Uv>) -> Foot {
        self.foot_near(p, seed, None)
    }
    /// The nearest of the whole surface. `near` is where the search looks first:
    /// a foot close by makes it shorter, and does not change what it finds.
    pub fn foot_after(&self, p: V, near: Option<Uv>) -> Foot {
        self.foot_near(p, None, near)
    }
    fn foot_near(&self, p: V, seed: Option<Uv>, near: Option<Uv>) -> Foot {
        if let Some((f, round)) = self.round() {
            let l = f.local(p);
            let own = round.foot(l, 0.0, 0.0);
            let normal = round.outward(own);
            let mut uv = own;
            for (axis, turn) in self.periods().into_iter().enumerate() {
                if let (Some(turn), Some(seed)) = (turn, seed) {
                    uv[axis] += ((seed[axis] - uv[axis]) / turn).round() * turn;
                }
            }
            return Foot {
                uv,
                signed: dot(sub(l, round.place(own)), normal),
                normal: f.vector(normal),
                border: false,
            };
        }
        match self {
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
                let uv = match seed {
                    Some(start) => patch.descend(p, start),
                    None => patch.nearest(p, near),
                };
                let foot = self.foot_of(p, uv, patch.at_border(uv));
                if seed.is_some() && foot.signed.abs() > 0.05 * self.scale() {
                    // The start may have led to another sheet.
                    let whole = self.foot(p, None);
                    if whole.signed.abs() < foot.signed.abs() {
                        return whole;
                    }
                }
                foot
            }
            _ => unreachable!("every other surface has a formula"),
        }
    }
    /// The values of each parameter where a spline surface may bend otherwise
    /// before than after: its inner knots at which its second derivatives need
    /// not agree.
    pub fn joints(&self) -> [Vec<f64>; 2] {
        let inner = |degree: usize, knots: &[f64], [low, high]: [f64; 2]| -> Vec<f64> {
            let most = degree.saturating_sub(1).max(1);
            let runs = knots.chunk_by(|a, b| a.total_cmp(b).is_eq());
            runs.filter(|run| run.len() >= most && run[0] > low && run[0] < high)
                .map(|run| run[0])
                .collect()
        };
        match self {
            Self::Patch(p) => {
                let domain = p.domain();
                [0, 1].map(|i| inner(p.degree[i], &p.knots[i], domain[i]))
            }
            Self::Revolution { curve, range, .. } => match &**curve {
                Curve::Spline(s) => [Vec::new(), inner(s.degree, &s.knots, *range)],
                _ => Default::default(),
            },
            _ => Default::default(),
        }
    }
    /// Whether a place is on a border of a spline surface.
    pub fn at_border(&self, uv: Uv) -> bool {
        matches!(self, Self::Patch(patch) if patch.at_border(uv))
    }
    /// The foot that steps from a place on a spline surface lead to, and no
    /// other. For any other surface it is the nearest.
    pub fn foot_from(&self, p: V, start: Uv) -> Foot {
        let Self::Patch(patch) = self else {
            return self.foot(p, Some(start));
        };
        let uv = patch.descend(p, start);
        self.foot_of(p, uv, patch.at_border(uv))
    }
    /// The foot of a point that is known to be on the surface, but for a
    /// tolerance. A search from the last foot may stay on another turn of a
    /// thread or at a pole, so one that ends far off looks again everywhere.
    pub fn foot_on(&self, p: V, seed: Option<Uv>, tol: f64) -> Foot {
        let foot = self.foot(p, seed);
        if seed.is_none() {
            return foot;
        }
        if foot.signed.abs() > 1e-5 + 2.0 * tol {
            return self.foot(p, None);
        }
        // Steps from another angle lead to the pole, where no turn moves the
        // place, and end there however near the point is.
        if let Self::Patch(patch) = self
            && patch.at_border(foot.uv)
        {
            let at = self.point(foot.uv);
            let miss = dist(at, p);
            if miss > 1e-9 && patch.poles().iter().any(|pole| dist(*pole, at) < 1e-9) {
                let whole = self.foot(p, None);
                if dist(self.point(whole.uv), p) < miss {
                    return whole;
                }
            }
        }
        foot
    }
    /// The foot on a turned curve, between two of the curve's parameters.
    fn turned_foot(
        &self,
        curve: &Profile,
        f: &Frame,
        range: [f64; 2],
        p: V,
        seed: Option<Uv>,
    ) -> Foot {
        // A range of no length is one point.
        let l = f.local(p);
        let (angle, out) = (libm::atan2(l[1], l[0]), l[0].hypot(l[1]));
        let mut v = curve.nearest(f, range, [out, l[2]]).unwrap_or(range[0]);
        // A profile that starts and ends at one point of the axis has that point
        // at both ends, and it is at the one that the search comes from.
        if let Some(seed) = seed {
            const ONE: f64 = 1e-7;
            let off = |v: f64| dist(curve.point(v), f.point([0.0, 0.0, l[2]]));
            let late = |v: f64| v > 0.5 * (range[0] + range[1]);
            if out < ONE && late(v) != late(seed[1]) && range.iter().all(|v| off(*v) < ONE) {
                v = range[usize::from(late(seed[1]))];
            }
        }
        let turn = |t: f64| seed.map_or(t, |s| t + ((s[0] - t) / TAU).round() * TAU);
        let (at, slope) = curve.at(v);
        let mut m = f.local(at);
        if m[0].hypot(m[1]) < 1e-7 {
            // On the axis the curve stands where it goes on to.
            let onward = if v > 0.5 * (range[0] + range[1]) {
                -1.0
            } else {
                1.0
            };
            m = mul(f.vector_local(slope), onward);
        }
        let u = turn(angle - libm::atan2(m[1], m[0]));
        let rim = 1e-7 * (range[1] - range[0]);
        // Where the curve ends on the axis the surface has a point and no rim.
        let border = v <= range[0] + rim && !on_axis(curve, f, range[0])
            || v >= range[1] - rim && !on_axis(curve, f, range[1]);
        self.foot_of(p, [u, v], border)
    }
    /// A length typical of a spline surface.
    pub fn scale(&self) -> f64 {
        match self {
            // Every nearest point asks for it.
            Self::Patch(p) => *p.samples.size.get_or_init(|| {
                let mut bounds = Bounds::EMPTY;
                for q in p.controls.iter().flatten() {
                    bounds.take(*q);
                }
                bounds.size()
            }),
            _ => 1.0,
        }
    }
}

/// A part of a surface: a range of each of its parameters.
pub(crate) type Part = [[f64; 2]; 2];

/// What was read of the parts of one spline surface: where each is, a cone
/// round its normals, and which way it is longer. Every search asks about the
/// same large parts, from every place it looks at, so a surface keeps them.
#[derive(Debug, Default)]
struct Readings(std::collections::HashMap<[u64; 4], Reading>);

type Reading = ((V, f64, Option<(V, f64)>), usize);

/// A cone that holds the normal of everything square to a tangent in each of
/// two balls of vectors: its axis and half angle. Each tangent is a middle
/// and a radius round it. A normal is square to one vector of each ball, so
/// it leans to either middle by no more than the ball is wide, and from the
/// line square to both middles by what follows (Sederberg and Meyers, "Loop
/// detection in surface patch intersections", 1988). `None` where the balls
/// leave the normal more than a quarter turn.
pub(crate) fn normal_cone(u: (V, f64), v: (V, f64)) -> Option<(V, f64)> {
    let lean = |(middle, radius): (V, f64)| {
        let long = norm(middle);
        (radius < long).then(|| radius / long)
    };
    let (su, sv) = (lean(u)?, lean(v)?);
    let (a, b) = (unit(u.0)?, unit(v.0)?);
    let n = cross(a, b);
    let sine = norm(n);
    if sine <= 1e-12 {
        return None;
    }
    let off = (su * su + 2.0 * su * sv * dot(a, b).abs() + sv * sv).sqrt() / sine;
    (off < 1.0).then(|| (mul(n, 1.0 / sine), libm::asin(off)))
}

/// What a surface is near a point.
#[derive(Clone, Copy, Debug, Default)]
pub struct Near {
    /// How far the gradient of the distance from the surface may turn there.
    /// `None` where nothing bounds it: about an axis, a centre or a tip.
    pub turn: Option<f64>,
    /// Whether a border of the surface is as near.
    pub rim: bool,
    /// The parameters of a spline or a turned curve that hold everything of it
    /// there. Past the end of a closed one they go on.
    pub over: Option<Part>,
}
impl Near {
    fn of(turn: Option<f64>) -> Self {
        Self {
            turn,
            ..Self::default()
        }
    }
    /// Adds a piece. Where the surface closes, by a period, the piece counts
    /// where it is beside the others.
    fn take(&mut self, part: Part, periods: [Option<f64>; 2]) {
        self.over = Some(match self.over {
            None => part,
            Some(all) => std::array::from_fn(|i| {
                let middle = |[a, b]: [f64; 2]| 0.5 * (a + b);
                let shift = periods[i].map_or(0.0, |period| {
                    ((middle(all[i]) - middle(part[i])) / period).round() * period
                });
                [
                    all[i][0].min(part[i][0] + shift),
                    all[i][1].max(part[i][1] + shift),
                ]
            }),
        });
    }
}

/// The angle between two lines.
pub(crate) fn aslant(a: V, b: V) -> f64 {
    libm::acos(dot(a, b).abs().min(1.0))
}

/// A Bezier piece in homogeneous coordinates: the point at its middle, how far
/// any of it is from there, and a ball round its derivative's directions.
///
/// With the middle as origin a point is `N / w` and no longer than the
/// radius, so the derivative `(N' - (N / w) w') / w` is the differences of
/// `N`, less the radius times those of `w`, over a weight.
pub(crate) fn piece_hold(controls: &[[f64; 4]]) -> (V, f64, Option<(V, f64)>) {
    let n = controls.len() - 1;
    let mut row = controls.to_vec();
    for step in 1..=n {
        for j in 0..=n - step {
            row[j] = std::array::from_fn(|k| 0.5 * (row[j][k] + row[j + 1][k]));
        }
    }
    let middle: V = std::array::from_fn(|k| row[0][k] / row[0][3]);
    let reach = controls
        .iter()
        .map(|c| dist([c[0] / c[3], c[1] / c[3], c[2] / c[3]], middle))
        .fold(0.0, f64::max);
    let moved: Vec<V> = controls
        .iter()
        .map(|c| std::array::from_fn(|k| c[k] - middle[k] * c[3]))
        .collect();
    let steps: Vec<V> = moved.windows(2).map(|w| sub(w[1], w[0])).collect();
    let weights = controls
        .windows(2)
        .map(|w| (w[1][3] - w[0][3]).abs())
        .fold(0.0, f64::max);
    let way = (!steps.is_empty()).then(|| {
        let mean = mul(
            steps.iter().fold([0.0; 3], |a, b| add(a, *b)),
            1.0 / n as f64,
        );
        let wide = steps.iter().map(|s| dist(*s, mean)).fold(0.0, f64::max);
        (mean, wide + reach * weights)
    });
    (middle, reach, way)
}

/// Both halves of a Bezier piece.
pub(crate) fn piece_halves(controls: &[[f64; 4]]) -> [Vec<[f64; 4]>; 2] {
    let mut now = controls.to_vec();
    let (mut low, mut high) = (Vec::new(), Vec::new());
    while !now.is_empty() {
        low.push(now[0]);
        high.push(now[now.len() - 1]);
        now = now
            .windows(2)
            .map(|w| std::array::from_fn(|k| 0.5 * (w[0][k] + w[1][k])))
            .collect();
    }
    high.reverse();
    [low, high]
}

impl Patch {
    /// The middle of a part that lies in one span each way, how far any of it
    /// is from there, and a cone round its normals where one is proved.
    fn hold(&self, part: Part) -> (V, f64, Option<(V, f64)>) {
        let spans = std::array::from_fn(|i| self.span_at(i, 0.5 * (part[i][0] + part[i][1])));
        let net = self.net4(spans, part);
        let middle = self.at(part.map(|[a, b]| 0.5 * (a + b))).0;
        let moved = |c: &[f64; 4]| -> V { std::array::from_fn(|k| c[k] - middle[k] * c[3]) };
        let mut reach = 0.0f64;
        for c in net.iter().flatten() {
            reach = reach.max(norm(moved(c)) / c[3]);
        }
        // The differences of the net along either direction.
        let ball = |along: usize| -> Option<(V, f64)> {
            let (p, q) = (net.len(), net[0].len());
            let pairs: Vec<([f64; 4], [f64; 4])> = if along == 0 {
                (0..p - 1)
                    .flat_map(|a| (0..q).map(move |b| (a, b)))
                    .map(|(a, b)| (net[a][b], net[a + 1][b]))
                    .collect()
            } else {
                (0..p)
                    .flat_map(|a| (0..q - 1).map(move |b| (a, b)))
                    .map(|(a, b)| (net[a][b], net[a][b + 1]))
                    .collect()
            };
            if pairs.is_empty() {
                return None;
            }
            let steps: Vec<V> = pairs.iter().map(|(a, b)| sub(moved(b), moved(a))).collect();
            let weights = pairs
                .iter()
                .map(|(a, b)| (b[3] - a[3]).abs())
                .fold(0.0, f64::max);
            let mean = mul(
                steps.iter().fold([0.0; 3], |a, b| add(a, *b)),
                1.0 / steps.len() as f64,
            );
            let wide = steps.iter().map(|s| dist(*s, mean)).fold(0.0, f64::max);
            Some((mean, wide + reach * weights))
        };
        let cone = ball(0).zip(ball(1)).and_then(|(u, v)| normal_cone(u, v));
        (middle, reach, cone)
    }

    /// The controls in homogeneous coordinates.
    pub fn homogeneous(&self) -> Vec<Vec<[f64; 4]>> {
        let own = |(a, row): (usize, &Vec<V>)| {
            let weight = |b: usize| self.weights.as_ref().map_or(1.0, |w| w[a][b]);
            let place = |(b, c): (usize, &V)| {
                let w = weight(b);
                [c[0] * w, c[1] * w, c[2] * w, w]
            };
            row.iter().enumerate().map(place).collect()
        };
        self.controls.iter().enumerate().map(own).collect()
    }
    /// The knot span that holds a parameter.
    pub fn span_at(&self, i: usize, t: f64) -> usize {
        self.net().axis(i).span(t, Knot::Starts)
    }
    /// How far each parameter goes round, where the patch closes on itself.
    pub fn periods(&self) -> [Option<f64>; 2] {
        let (domain, closed) = (self.domain(), self.closed());
        std::array::from_fn(|i| closed[i].then(|| domain[i][1] - domain[i][0]))
    }
    /// The knot spans that a range of one parameter goes over, and how far each
    /// is moved on where the patch closes by a period and the range goes past
    /// its end.
    pub fn spans_over(
        &self,
        i: usize,
        [low, high]: [f64; 2],
        period: Option<f64>,
    ) -> Vec<(usize, f64)> {
        let count = [self.controls.len(), self.controls[0].len()][i];
        let shifts = match period {
            Some(turn) => vec![-turn, 0.0, turn],
            None => vec![0.0],
        };
        let knots = &self.knots[i];
        let slack = 1e-9 * (high - low);
        shifts
            .into_iter()
            .flat_map(|shift| (self.degree[i]..count).map(move |s| (s, shift)))
            .filter(|(s, shift)| {
                knots[s + 1] > knots[*s]
                    && knots[*s] + shift < high - slack
                    && knots[s + 1] + shift > low + slack
            })
            .collect()
    }

    /// The parameters a way of the length `far` from a place of the patch
    /// leads over, by its slopes there. `None` where it has none.
    pub(crate) fn beside(&self, uv: Uv, far: f64) -> Option<Part> {
        let (_, du, dv) = self.at(uv);
        let (long, area) = ([norm(du), norm(dv)], norm(cross(du, dv)));
        let (domain, closed) = (self.domain(), self.closed());
        let part: Part = std::array::from_fn(|i| {
            let wide = far * long[1 - i] / area;
            let own = [uv[i] - wide, uv[i] + wide];
            if closed[i] {
                own
            } else {
                own.map(|t| t.clamp(domain[i][0], domain[i][1]))
            }
        });
        let holds = (0..2).all(|i| {
            let wide = part[i][1] - part[i][0];
            wide > 0.0 && wide <= domain[i][1] - domain[i][0]
        });
        holds.then_some(part)
    }

    /// The pieces of the patch that come within `far` of a point: how far
    /// their normals may lean from `normal`, and the parameters they are in. No
    /// lean where the normals of such a piece are not held in a cone.
    fn leans_near(&self, p: V, far: f64, normal: V) -> Near {
        // Nothing here can leave the readings half written.
        let mut held = self.samples.held.lock().unwrap_or_else(|e| e.into_inner());
        let (domain, closed) = (self.domain(), self.closed());
        let away = |b: &Bounds| {
            let off: V = std::array::from_fn(|i| (b.low[i] - p[i]).max(p[i] - b.high[i]).max(0.0));
            norm(off)
        };
        let mut stack: Vec<Part> = self
            .cells()
            .iter()
            .filter(|cell| away(&cell.bounds) <= far)
            .map(|cell| cell.part)
            .collect();
        let mut most = Some(0.0f64);
        let mut near = Near::default();
        let mut read = 0;
        while let Some(part) = stack.pop() {
            read += 1;
            count_uncharged_work(1);
            if read > 4096 {
                return Near::default();
            }
            let key = [part[0][0], part[0][1], part[1][0], part[1][1]].map(f64::to_bits);
            // What is kept is for the large parts that many places ask about.
            // A long search starts again with nothing rather than keep all.
            if held.0.len() >= 1 << 14 {
                held.0.clear();
            }
            let ((middle, reach, cone), i) = *held.0.entry(key).or_insert_with(|| {
                // The way that is longer, which is halved.
                let ends = |i: usize| {
                    let mut low = part.map(|[a, b]| 0.5 * (a + b));
                    let mut high = low;
                    (low[i], high[i]) = (part[i][0], part[i][1]);
                    dist(self.at(low).0, self.at(high).0)
                };
                (self.hold(part), usize::from(ends(1) > ends(0)))
            });
            if dist(middle, p) > reach + far {
                continue;
            }
            let wide = |i: usize| part[i][1] - part[i][0];
            let small = (0..2).all(|i| wide(i) <= 1e-12 * (domain[i][1] - domain[i][0]));
            // Down to pieces a good deal smaller than what is asked, so that
            // what they are in is no wider than it has to be.
            if 4.0 * reach > far && !small {
                let m = 0.5 * (part[i][0] + part[i][1]);
                for half in [[part[i][0], m], [m, part[i][1]]] {
                    let mut next = part;
                    next[i] = half;
                    stack.push(next);
                }
                continue;
            }
            let rim =
                |i: usize| !closed[i] && (part[i][0] <= domain[i][0] || part[i][1] >= domain[i][1]);
            near.take(part, self.periods());
            let at_rim = rim(0) || rim(1);
            near.rim |= at_rim;
            let lean = cone.and_then(|(axis, lean)| {
                if !at_rim {
                    return Some(aslant(axis, normal) + lean);
                }
                // Past a border the surface is taken to run on along the
                // border's own tangents, whose normals a cone twice as wide
                // holds.
                let twice = 2.0 * libm::sin(lean);
                (twice < 1.0).then(|| aslant(axis, normal) + libm::asin(twice))
            });
            most = most.zip(lean).map(|(most, lean)| most.max(lean));
        }
        near.turn = most.filter(|most| *most < std::f64::consts::FRAC_PI_2);
        near
    }

    /// The line of the patch along one parameter at a value of the other.
    fn iso(&self, along: usize, at: f64) -> Spline<3> {
        let other = 1 - along;
        let count = [self.controls.len(), self.controls[0].len()];
        let [low, high] = self.domain()[other];
        let t = at.clamp(low, high);
        let axis = self.net().axis(other);
        let s = axis.span(t, Knot::Starts);
        let [shares] = axis.rows::<1>(s, t);
        let mut controls = Vec::with_capacity(count[along]);
        let mut weights = Vec::with_capacity(count[along]);
        for k in 0..count[along] {
            let mut sum = [0.0f64; 4];
            for (j, share) in shares.iter().enumerate().take(self.degree[other] + 1) {
                let l = s - self.degree[other] + j;
                let (a, b) = if along == 0 { (k, l) } else { (l, k) };
                let w = self.weights.as_ref().map_or(1.0, |w| w[a][b]);
                let c = self.controls[a][b];
                for x in 0..3 {
                    sum[x] += share * w * c[x];
                }
                sum[3] += share * w;
            }
            controls.push([sum[0] / sum[3], sum[1] / sum[3], sum[2] / sum[3]]);
            weights.push(sum[3]);
        }
        Spline {
            degree: self.degree[along],
            knots: self.knots[along].clone(),
            controls,
            weights: self.weights.is_some().then_some(weights),
            kept: Default::default(),
        }
    }
}

/// The turn about an axis by an angle, as a placement.
pub(crate) fn turn_about(f: &Frame, angle: f64) -> Map {
    let (s, c) = libm::sincos(angle);
    let image = |v: V| {
        let l = f.vector_local(v);
        f.vector([l[0] * c - l[1] * s, l[0] * s + l[1] * c, l[2]])
    };
    let columns = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]].map(image);
    let rows: [V; 3] = std::array::from_fn(|i| std::array::from_fn(|j| columns[j][i]));
    let map = Map {
        rows,
        shift: [0.0; 3],
    };
    Map {
        rows,
        shift: sub(f.o, map.vector(f.o)),
    }
}

/// A curve turned about an axis, over a part of the turn and of the curve, as a
/// spline surface. Its first parameter is the angle at the part's ends and in
/// its middle, and nearly so between them.
pub(crate) fn turned_patch(curve: &Curve, f: &Frame, [angles, along]: Part) -> Option<Patch> {
    let half = 0.5 * (angles[1] - angles[0]);
    if half.is_nan() || half > 1.0 {
        return None;
    }
    let (degree, knots, row) = match curve {
        Curve::Spline(s) => {
            let own = |(i, c): (usize, &V)| {
                let w = s.weights.as_ref().map_or(1.0, |w| w[i]);
                [c[0] * w, c[1] * w, c[2] * w, w]
            };
            let row: Vec<[f64; 4]> = s.controls.iter().enumerate().map(own).collect();
            (s.degree, s.knots.clone(), row)
        }
        _ => {
            let mut all = crate::meet::bound::pieces(curve, along)?;
            let row = all.pop().filter(|_| all.is_empty())?;
            let knots = along.into_iter().flat_map(|t| vec![t; row.len()]).collect();
            (row.len() - 1, knots, row)
        }
    };
    let low = libm::cos(half);
    let steps = [
        (angles[0], 1.0),
        (0.5 * (angles[0] + angles[1]), low),
        (angles[1], 1.0),
    ];
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for (angle, share) in steps {
        let (sine, cosine) = libm::sincos(angle);
        let turned = row.iter().map(|c| {
            let l = f.vector_local(std::array::from_fn(|i| c[i] - c[3] * f.o[i]));
            let own = [
                l[0] * cosine - l[1] * sine,
                l[0] * sine + l[1] * cosine,
                l[2] * share,
            ];
            let w = c[3] * share;
            (f.point(own.map(|x| x / w)), w)
        });
        let (points, own): (Vec<V>, Vec<f64>) = turned.unzip();
        controls.push(points);
        weights.push(own);
    }
    let first = [vec![angles[0]; 3], vec![angles[1]; 3]].concat();
    Patch {
        degree: [2, degree],
        knots: [first, knots],
        controls,
        weights: Some(weights),
        samples: Samples::default(),
    }
    .sound()
}

/// The Bezier pieces of a curve between two parameters, each with whether it
/// has the first or the last point of the range.
#[allow(clippy::type_complexity)]
fn turned_pieces(curve: &Curve, range: [f64; 2]) -> Option<Vec<(Vec<[f64; 4]>, [bool; 2])>> {
    let all = crate::meet::bound::pieces(curve, range)?;
    let last = all.len().checked_sub(1)?;
    Some(
        all.into_iter()
            .enumerate()
            .map(|(i, piece)| (piece, [i == 0, i == last]))
            .collect(),
    )
}

/// The cone of normals of the surface a Bezier piece sweeps about an axis, at
/// the angle the piece itself stands at.
fn turned_cone(f: &Frame, controls: &[[f64; 4]]) -> (V, f64, Option<(V, f64)>) {
    let (middle, reach, way) = piece_hold(controls);
    let round = cross(f.z, sub(middle, f.o));
    let cone = way.and_then(|way| normal_cone((round, reach), way));
    (middle, reach, cone)
}

impl Surface {
    /// Parts that together hold every point of the surface in a box. Each is
    /// smooth inside.
    pub fn parts_in(&self, bounds: &Bounds) -> Vec<Part> {
        if (0..3).any(|i| bounds.low[i] > bounds.high[i]) {
            return Vec::new();
        }
        let corners = bounds.corners();
        let range = |f: &Frame, k: usize| {
            let all = corners.map(|c| f.local(c)[k]);
            [
                all.iter().copied().fold(f64::INFINITY, f64::min),
                all.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            ]
        };
        let quarters = |n: usize| -> Vec<[f64; 2]> {
            (0..n)
                .map(|k| [k as f64, (k + 1) as f64].map(|x| x * TAU / n as f64))
                .collect()
        };
        let grid = |us: Vec<[f64; 2]>, vs: Vec<[f64; 2]>| -> Vec<Part> {
            us.iter()
                .flat_map(|u| vs.iter().map(move |v| [*u, *v]))
                .filter(|part| part.iter().all(|[a, b]| b > a))
                .collect()
        };
        match self {
            Self::Plane(f) => vec![[range(f, 0), range(f, 1)]],
            Self::Cylinder { f, .. } => grid(quarters(4), vec![range(f, 2)]),
            Self::Cone { f, r, slope } => {
                let [low, high] = range(f, 2);
                let apex = -r / slope;
                let vs = if apex > low && apex < high {
                    vec![[low, apex], [apex, high]]
                } else {
                    vec![[low, high]]
                };
                grid(quarters(4), vs)
            }
            Self::Sphere { .. } => grid(quarters(4), vec![[-PI / 2.0, 0.0], [0.0, PI / 2.0]]),
            Self::Torus { .. } => grid(quarters(4), quarters(4)),
            Self::Patch(p) => {
                let breaks = |i: usize| -> Vec<[f64; 2]> {
                    let [low, high] = p.domain()[i];
                    let mut at = vec![low];
                    at.extend(p.knots[i].iter().filter(|k| **k > low && **k < high));
                    at.push(high);
                    at.dedup();
                    at.windows(2).map(|w| [w[0], w[1]]).collect()
                };
                grid(breaks(0), breaks(1))
            }
            Self::Revolution { curve, range, .. } => {
                let at = match &**curve {
                    Curve::Spline(s) => s.breaks(*range),
                    _ => range.to_vec(),
                };
                grid(quarters(4), at.windows(2).map(|w| [w[0], w[1]]).collect())
            }
        }
    }

    /// Whether a value of one parameter is a break between the smooth pieces
    /// of the surface, where it may have a crease.
    pub fn breaks_at(&self, axis: usize, value: f64) -> bool {
        match self {
            Self::Patch(p) => {
                let [low, high] = p.domain()[axis];
                let at = |k: &f64| k.total_cmp(&value).is_eq();
                value > low && value < high && p.knots[axis].iter().any(at)
            }
            Self::Revolution { curve, range, .. } if axis == 1 => match &**curve {
                Curve::Spline(s) => {
                    let at = |k: &f64| k.total_cmp(&value).is_eq();
                    value > range[0] && value < range[1] && s.breaks(*range).iter().any(at)
                }
                _ => false,
            },
            _ => false,
        }
    }

    /// The point at the middle of a part, how far any point of the part is
    /// from it at most, and a cone that holds the part's normals: its axis and
    /// half angle. No cone where none is proved, as at a tip.
    pub fn hold(&self, part: Part) -> (V, f64, Option<(V, f64)>) {
        let [um, vm] = part.map(|[a, b]| 0.5 * (a + b));
        let [du, dv] = part.map(|[a, b]| b - a);
        let middle = self.point([um, vm]);
        // The chord of a turn about an axis at a radius.
        let chord = |radius: f64| 2.0 * radius.abs() * libm::sin((0.25 * du).min(PI / 2.0));
        let cone =
            |axis: Option<V>, lean: f64| axis.filter(|_| lean < PI / 2.0).map(|axis| (axis, lean));
        match self {
            Self::Plane(f) => (middle, 0.5 * du.hypot(dv), Some((f.z, 0.0))),
            Self::Cylinder { r, .. } => (
                middle,
                chord(*r).hypot(0.5 * dv),
                cone(self.normal_at([um, vm]), 0.5 * du),
            ),
            Self::Cone { f, r, slope } => {
                let widest = part[1]
                    .map(|v| (r + v * slope).abs())
                    .into_iter()
                    .fold(0.0, f64::max);
                let (s, c) = libm::sincos(um);
                let side = if r + vm * slope < 0.0 { -1.0 } else { 1.0 };
                // The tip has no normal.
                let tip = -r / slope;
                let axis = unit(f.vector([c * side, s * side, -slope * side]))
                    .filter(|_| tip < part[1][0] || tip > part[1][1]);
                (
                    middle,
                    chord(widest) + 0.5 * dv * slope.hypot(1.0),
                    cone(axis, 0.5 * du),
                )
            }
            Self::Sphere { f, r } => {
                // Round a pole a turn is short: as the cosine of the height
                // nearest the equator.
                let [low, high] = part[1];
                let level = if low <= 0.0 && high >= 0.0 {
                    1.0
                } else {
                    libm::cos(low.abs().min(high.abs()))
                };
                let lean = 0.5 * (du * level + dv);
                (
                    middle,
                    2.0 * r * libm::sin((0.5 * lean).min(PI / 2.0)),
                    cone(unit(sub(middle, f.o)), lean),
                )
            }
            Self::Torus { f, major, minor } => {
                let ((s, c), (sv, cv)) = (libm::sincos(um), libm::sincos(vm));
                // A turn is as long as the tube is far from the axis there:
                // where the tube comes to the axis, a part is a point however
                // far it goes round.
                let far = |v: f64| (major + minor * libm::cos(v)).abs();
                let [low, high] = part[1];
                let mut widest = far(low).max(far(high));
                let (first, last) = ((low / PI).ceil(), (high / PI).floor());
                let mut k = first;
                while k <= last {
                    widest = widest.max(far(k * PI));
                    k += 1.0;
                }
                let reach =
                    chord(widest) + 2.0 * minor.abs() * libm::sin((0.25 * dv).min(PI / 2.0));
                (
                    middle,
                    reach,
                    cone(Some(f.vector([c * cv, s * cv, sv])), 0.5 * (du + dv)),
                )
            }
            Self::Patch(p) => p.hold(part),
            Self::Revolution { curve, f, .. } => {
                let Some(pieces) = turned_pieces(curve, part[1]) else {
                    return (middle, f64::INFINITY, None);
                };
                let own = curve.point(vm);
                let l = f.local(own);
                let mut reach = 0.0f64;
                let mut lean = Some(0.0f64);
                // The normal at the middle, at the angle the curve stands at.
                let (_, tangent) = curve.at(vm);
                let normal = unit(cross(cross(f.z, sub(own, f.o)), tangent));
                for (controls, _) in &pieces {
                    let (at, far, held) = turned_cone(f, controls);
                    reach = reach.max(dist(at, own) + far);
                    lean = match (lean, held, normal) {
                        (Some(lean), Some((axis, wide)), Some(normal)) => {
                            Some(lean.max(aslant(axis, normal) + wide))
                        }
                        _ => None,
                    };
                }
                let turned = turn_about(f, um);
                let axis = normal.map(|n| turned.vector(n));
                (
                    middle,
                    reach + chord(l[0].hypot(l[1])),
                    lean.and_then(|lean| cone(axis, lean + 0.5 * du)),
                )
            }
        }
    }

    /// Points whose hull holds a part of the surface that no break crosses, in
    /// rows along the second parameter, each as long as the number told.
    pub fn hull(&self, part: Part) -> Option<(Vec<V>, usize)> {
        let (net, long, _) = self.net(part)?;
        let flat = |c: [f64; 4]| [c[0] / c[3], c[1] / c[3], c[2] / c[3]];
        Some((net.into_iter().map(flat).collect(), long))
    }

    /// The controls of a part of the surface that no break crosses, in
    /// homogeneous coordinates and in rows along the second parameter, each as
    /// long as the number told. A turn about an axis has the point where its
    /// end tangents meet as its middle control. Whether they are the controls
    /// of one rational Bezier patch, and not of a row of them.
    pub fn net(&self, part: Part) -> Option<(Vec<[f64; 4]>, usize, bool)> {
        let [[u0, u1], [v0, v1]] = part;
        let arc = |x: f64, r: f64| -> Vec<[f64; 4]> {
            let half = 0.5 * (v1 - v0);
            [(v0, 1.0), (v0 + half, libm::cos(half)), (v1, 1.0)]
                .map(|(t, w)| [x * w + r * libm::cos(t), 0.0, r * libm::sin(t), w])
                .to_vec()
        };
        // The part's profile in the frame, where the turn starts.
        let mut one = true;
        let (f, profile) = match self {
            Self::Plane(f) => {
                let all = [[u0, v0], [u0, v1], [u1, v0], [u1, v1]];
                let all = all.map(|[x, y]| f.point([x, y, 0.0]));
                return Some((all.map(|p| [p[0], p[1], p[2], 1.0]).to_vec(), 2, true));
            }
            Self::Patch(p) => {
                let middle = part.map(|[a, b]| 0.5 * (a + b));
                let spans = std::array::from_fn(|i| p.span_at(i, middle[i]));
                let net = p.net4(spans, part);
                let long = net[0].len();
                return Some((net.into_iter().flatten().collect(), long, true));
            }
            Self::Cylinder { f, r } => (f, [v0, v1].map(|v| [*r, 0.0, v, 1.0]).to_vec()),
            Self::Cone { f, r, slope } => {
                let at = |v: f64| [r + v * slope, 0.0, v, 1.0];
                (f, [v0, v1].map(at).to_vec())
            }
            Self::Sphere { f, r } => (f, arc(0.0, *r)),
            Self::Torus { f, major, minor } => (f, arc(*major, *minor)),
            Self::Revolution { curve, f, .. } => {
                let pieces = crate::meet::bound::pieces(curve, [v0, v1])?;
                one = pieces.len() == 1;
                let own = |c: [f64; 4]| {
                    let l = f.local([c[0] / c[3], c[1] / c[3], c[2] / c[3]]);
                    [l[0] * c[3], l[1] * c[3], l[2] * c[3], c[3]]
                };
                (f, pieces.into_iter().flatten().map(own).collect())
            }
        };
        let half = 0.5 * (u1 - u0);
        if half >= 1.5 {
            return None;
        }
        let mut out = Vec::with_capacity(3 * profile.len());
        for (t, own) in [(u0, 1.0), (u0 + half, libm::cos(half)), (u1, 1.0)] {
            let (s, c) = libm::sincos(t);
            for [x, y, z, w] in &profile {
                let l = [c * x - s * y, s * x + c * y, own * z];
                let (p, w) = (f.vector(l), own * w);
                out.push([p[0] + w * f.o[0], p[1] + w * f.o[1], p[2] + w * f.o[2], w]);
            }
        }
        Some((out, profile.len(), one))
    }

    /// How far the gradient of the distance from this surface may turn between
    /// a point and any other within `reach` of it, where the nearest point of
    /// the surface is no farther than `gap` from the first and has the normal
    /// `normal`, and where on the surface the feet of all those points are.
    /// Past a border the surface is taken to run on along the border's own
    /// tangents, and the distance is the one from that.
    pub fn turns_near(&self, p: V, reach: f64, gap: f64, normal: V) -> Near {
        let swing = |radius: f64, reach: f64| (reach < radius).then(|| libm::asin(reach / radius));
        // Every foot of those points is this near the first.
        let far = gap.abs() + 2.0 * reach;
        match self {
            Self::Plane(_) => Near::of(Some(0.0)),
            Self::Cylinder { f, .. } => {
                let l = f.local(p);
                Near::of(swing(l[0].hypot(l[1]), reach))
            }
            Self::Sphere { f, .. } => Near::of(swing(dist(p, f.o), reach)),
            Self::Cone { f, r, slope } => {
                let l = f.local(p);
                // On the other side of the tip the other half is nearer.
                Near::of(
                    ((l[2] + r / slope).abs() > reach)
                        .then(|| swing(l[0].hypot(l[1]), reach))
                        .flatten(),
                )
            }
            Self::Torus { f, major, .. } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                let ring = (q - major).hypot(l[2]);
                // The middle of the tube moves round as the point does.
                let round = swing(q, reach);
                Near::of(round.and_then(|round| swing(ring, reach + major.abs() * round)))
            }
            Self::Patch(patch) => patch.leans_near(p, far, normal),
            Self::Revolution { curve, f, range } => {
                let l = f.local(p);
                let q = l[0].hypot(l[1]);
                let (Some(round), Some(pieces)) = (swing(q, far), turned_pieces(curve, *range))
                else {
                    return Near::default();
                };
                let closed = curve
                    .period()
                    .is_some_and(|turn| range[1] - range[0] >= turn * (1.0 - 1e-9));
                let joined = closed || dist(curve.point(range[0]), curve.point(range[1])) <= 1e-9;
                let period = joined.then_some(range[1] - range[0]);
                let breaks = match &**curve {
                    Curve::Spline(s) => s.breaks(*range),
                    _ => (0..=pieces.len())
                        .map(|i| range[0] + (range[1] - range[0]) * i as f64 / pieces.len() as f64)
                        .collect(),
                };
                let mut stack: Vec<_> = pieces
                    .into_iter()
                    .zip(breaks.windows(2))
                    .map(|((controls, ends), w)| (controls, ends, [w[0], w[1]]))
                    .collect();
                let mut most = Some(0.0f64);
                let mut near = Near::default();
                let mut read = 0;
                while let Some((controls, ends, along)) = stack.pop() {
                    read += 1;
                    if read > 4096 {
                        return Near::default();
                    }
                    let (at, wide, cone) = turned_cone(f, &controls);
                    let m = f.local(at);
                    let radius = m[0].hypot(m[1]);
                    if (radius - q).abs() > wide + far || (m[2] - l[2]).abs() > wide + far {
                        continue;
                    }
                    if 4.0 * wide > far && wide > 1e-12 {
                        let [low, high] = piece_halves(&controls);
                        let half = 0.5 * (along[0] + along[1]);
                        stack.push((low, [ends[0], false], [along[0], half]));
                        stack.push((high, [false, ends[1]], [half, along[1]]));
                        continue;
                    }
                    // The piece stands at its own angle about the axis, and no
                    // point of it more than this from its middle's.
                    let angle = libm::atan2(l[1], l[0]) - libm::atan2(m[1], m[0]);
                    let aside = swing(radius, wide);
                    let about = aside.map_or(PI, |aside| aside + round);
                    // A piece of a conic goes a little faster round its middle
                    // than its parameter does.
                    let more = 0.02 * (along[1] - along[0]);
                    near.take(
                        [
                            [angle - about, angle + about],
                            [along[0] - more, along[1] + more],
                        ],
                        [Some(TAU), period],
                    );
                    // Past a rim the curve runs on along its tangent there, and
                    // what it sweeps has the rim's own normals.
                    for (k, end) in ends.into_iter().enumerate() {
                        near.rim |= end && !closed && !on_axis(curve, f, range[k]);
                    }
                    let lean = cone.zip(aside).map(|((axis, lean), aside)| {
                        let axis = turn_about(f, angle).vector(axis);
                        aslant(axis, normal) + lean + aside + round
                    });
                    most = most.zip(lean).map(|(most, lean)| most.max(lean));
                }
                near.turn = most.filter(|most| *most < std::f64::consts::FRAC_PI_2);
                near
            }
        }
    }

    /// The line of the surface along one parameter, at a value of the other,
    /// as a curve with that parameter. `None` where the line is a point.
    pub fn iso(&self, way: usize, at: f64) -> Option<Curve> {
        // A circle about an axis through a point, with its angle from there.
        let ring = |f: &Frame, p: V| -> Option<Curve> {
            let l = f.local(p);
            let radius = l[0].hypot(l[1]);
            let x = f.vector([l[0] / radius, l[1] / radius, 0.0]);
            (radius > 1e-12).then(|| {
                Curve::circle(
                    Frame {
                        o: along_axis(f, l[2]),
                        x,
                        y: cross(f.z, x),
                        z: f.z,
                    },
                    radius,
                )
            })
        };
        fn along_axis(f: &Frame, h: f64) -> V {
            along(f.o, f.z, h)
        }
        Some(match (self, way) {
            (Self::Plane(f), 0) => Curve::Line {
                o: f.point([0.0, at, 0.0]),
                d: f.x,
            },
            (Self::Plane(f), _) => Curve::Line {
                o: f.point([at, 0.0, 0.0]),
                d: f.y,
            },
            (Self::Cylinder { f, .. }, 1) => Curve::Line {
                o: along(self.point([at, 0.0]), f.z, 0.0),
                d: f.z,
            },
            (Self::Cone { .. }, 1) => {
                let (o, _, d) = self.at([at, 0.0]);
                Curve::Line { o, d }
            }
            (Self::Sphere { f, r }, 1) | (Self::Torus { f, minor: r, .. }, 1) => {
                let (s, c) = libm::sincos(at);
                let x = f.vector([c, s, 0.0]);
                let o = match self {
                    Self::Torus { major, .. } => along(f.o, x, *major),
                    _ => f.o,
                };
                Curve::circle(
                    Frame {
                        o,
                        x,
                        y: f.z,
                        z: cross(x, f.z),
                    },
                    *r,
                )
            }
            (Self::Revolution { curve, f, .. }, 1) => turn_about(f, at).curve(curve),
            (Self::Patch(p), _) => Curve::Spline(p.iso(way, at)),
            // Round the axis: the circle through the point at angle zero.
            (
                Self::Cylinder { f, .. }
                | Self::Cone { f, .. }
                | Self::Sphere { f, .. }
                | Self::Torus { f, .. },
                _,
            ) => {
                // The angle is counted from the frame's own x direction.
                let p = self.point([0.0, at]);
                let l = f.local(p);
                let radius = l[0];
                if radius.abs() <= 1e-12 {
                    return None;
                }
                let side = radius.signum();
                Curve::circle(
                    Frame {
                        o: along(f.o, f.z, l[2]),
                        x: mul(f.x, side),
                        y: mul(f.y, side),
                        z: f.z,
                    },
                    radius.abs(),
                )
            }
            (Self::Revolution { curve, f, .. }, _) => return ring(f, curve.point(at)),
        })
    }
}

/// How near its axis a turned side is carried on, as a share of how far from it the
/// side ends.
pub(crate) const NEAR_AXIS: f64 = 0.01;

/// The curve a surface is turned from, and the range of it, carried on by a
/// length at both ends: on the curve itself as far as it goes, and past the end
/// of a spline as a patch is ([`Patch::carried_on`]). It stops short of the
/// axis, where the surface would turn inside out, and of a whole turn. `None`
/// where neither end can go on.
fn turned_on(curve: &Curve, f: &Frame, range: [f64; 2], by: f64) -> Option<(Curve, [f64; 2])> {
    let long = range[1] - range[0];
    let mut wide = range;
    let whole = match curve {
        Curve::Spline(s) => {
            let domain = s.domain();
            let patch = Patch::of_row(s).carried_on(by);
            let [knots, _] = patch.knots;
            let longer = Spline {
                degree: s.degree,
                knots,
                controls: patch.controls.iter().map(|row| row[0]).collect(),
                weights: patch.weights.map(|w| w.iter().map(|row| row[0]).collect()),
                kept: Default::default(),
            };
            // The parameters stay what they were on the curve's own part.
            let ends = longer.domain();
            for i in 0..2 {
                if (range[i] - domain[i]).abs() <= 1e-9 * long {
                    wide[i] = ends[i];
                }
            }
            Curve::Spline(longer)
        }
        curve => curve.clone(),
    };
    for (i, side) in [(0, -1.0), (1, 1.0)] {
        let (p, d) = whole.at(range[i]);
        let (l, speed) = (f.local(p), norm(d));
        let out = l[0].hypot(l[1]);
        if out <= 1e-6 || speed <= 0.0 {
            wide[i] = range[i];
            continue;
        }
        let limit = if wide[i].total_cmp(&range[i]).is_eq() {
            range[i] + side * by / speed
        } else {
            wide[i]
        };
        // As far as it stays on this side of the axis.
        let at = |k: i32| range[i] + (limit - range[i]) * f64::from(k) / 64.0;
        let on_this_side = |t: f64| {
            let q = f.local(whole.point(t));
            (q[0] * l[0] + q[1] * l[1]) / out > NEAR_AXIS * out
        };
        wide[i] = match (1..=64).find(|k| !on_this_side(at(*k))) {
            None => at(64),
            Some(k) => {
                let (mut here, mut past) = (at(k - 1), at(k));
                for _ in 0..40 {
                    let middle = 0.5 * (here + past);
                    if on_this_side(middle) {
                        here = middle;
                    } else {
                        past = middle;
                    }
                }
                here
            }
        };
    }
    if let Curve::Spline(s) = &whole {
        let [low, high] = s.domain();
        wide = [wide[0].max(low), wide[1].min(high)];
    }
    if let Some(turn) = whole.period() {
        // Round to itself it has no end to go on from.
        let room = 0.5 * (0.999 * turn - long);
        if room <= 0.0 {
            return None;
        }
        wide = [wide[0].max(range[0] - room), wide[1].min(range[1] + room)];
    }
    if !(wide[0] < range[0] || wide[1] > range[1]) {
        return None;
    }
    // A file has the whole of a curve that a surface is turned from. It may not go
    // on through the axis at an end that stays.
    let whole = match whole {
        Curve::Spline(s) => Curve::Spline(s.stretch(wide)),
        whole => whole,
    };
    Some((whole, wide))
}

/// A net of controls as the curve and axis it is turned from, where it is.
///
/// About its axis every point of one parameter line is equally far out and
/// equally high. Over a span of degrees p and q that is a polynomial of degrees
/// 2p and 2q, and one that is nothing at one place more than its degree in each
/// is nothing everywhere. So the readings here are a proof but for rounding.
pub(crate) fn turned_from(patch: &Patch) -> Option<Surface> {
    // A circle needs weights.
    patch.weights.as_ref()?;
    let domain = patch.domain();
    let whole = Surface::Patch(patch.clone());
    let places = |i: usize| -> Vec<f64> {
        let mut knots = patch.knots[i].clone();
        knots.retain(|k| (domain[i][0]..=domain[i][1]).contains(k));
        knots.dedup();
        let count = 2 * patch.degree[i];
        knots
            .windows(2)
            .flat_map(|w| (0..=count).map(|k| w[0] + (w[1] - w[0]) * k as f64 / count as f64))
            .collect()
    };
    (0..2).find_map(|round| {
        if patch.degree[round] < 2 {
            return None;
        }
        let [low, high] = domain[round];
        let at = |u: f64, v: f64| patch.at(if round == 0 { [u, v] } else { [v, u] }).0;
        let along_it = places(1 - round);
        // The widest of some circles gives the axis.
        let circle = |v: f64| {
            let [a, b, c] = [0.0, 0.3, 0.65].map(|s| at(low + s * (high - low), v));
            let (d, e) = (sub(b, a), sub(c, a));
            let n = cross(d, e);
            let size = dot(n, n);
            let off = add(mul(cross(n, d), dot(e, e)), mul(cross(e, n), dot(d, d)));
            let off = mul(off, 0.5 / size);
            (size > 0.0).then_some((norm(off), add(a, off), n))
        };
        let step = (along_it.len() / 8).max(1);
        let wide = along_it.iter().step_by(step).filter_map(|v| circle(*v));
        let (r, o, z) = wide.max_by(|a, b| a.0.total_cmp(&b.0))?;
        let f = Frame::new(o, z, None)?;
        let off = 1e-9 * (1.0 + r);
        let read = |p: V| {
            let l = f.local(p);
            [l[0].hypot(l[1]), l[2]]
        };
        let around = places(round);
        along_it
            .iter()
            .all(|v| {
                let own = read(at(low, *v));
                let same = |u: &f64| {
                    let other = read(at(*u, *v));
                    (0..2).all(|k| (own[k] - other[k]).abs() <= off)
                };
                around.iter().all(same)
            })
            .then(|| {
                Some(Surface::Revolution {
                    curve: Profile::from(whole.iso(1 - round, low)?),
                    f,
                    range: domain[1 - round],
                })
            })?
    })
}

impl Frame {
    /// A vector's coordinates.
    pub fn vector_local(&self, v: V) -> V {
        [dot(v, self.x), dot(v, self.y), dot(v, self.z)]
    }
}

/// Whether a turned curve is on its axis at a parameter.
pub fn on_axis(curve: &Curve, f: &Frame, v: f64) -> bool {
    let l = f.local(curve.point(v));
    l[0].hypot(l[1]) < 1e-7
}

/// A placement: a rotation, a turn or a reflection, and a shift.
#[derive(Clone, Copy, Debug)]
pub struct Map {
    /// The rows of the matrix that turns or reflects.
    pub rows: [V; 3],
    /// The shift added after the rows.
    pub shift: V,
}
impl Map {
    /// A vector under the rows alone, without the shift.
    pub fn vector(&self, v: V) -> V {
        self.rows.map(|r| dot(r, v))
    }
    /// A point under the rows and the shift.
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
                    curve: Profile::from(self.curve(curve)),
                    f: round(f),
                    range: *range,
                },
                true,
            ),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A chamfer round a hole, whose two ends miss each other by 0.0003 mm, as in public
    /// part 00003693. It is closed where that is let pass.
    #[test]
    fn a_round_patch_with_ends_that_nearly_meet_is_closed() {
        let row = |r: f64, z: f64| -> Vec<V> {
            let turn = |k: usize| std::f64::consts::TAU * k as f64 / 12.0;
            let mut row: Vec<V> = (0..=12)
                .map(|k| [r * libm::cos(turn(k)), r * libm::sin(turn(k)), z])
                .collect();
            row[12][1] = -3e-4;
            row
        };
        let inner: Vec<f64> = (0..=12).map(f64::from).collect();
        let ring = Patch {
            degree: [1, 1],
            knots: [
                vec![0.0, 0.0, 1.0, 1.0],
                [&[0.0], &inner[..], &[12.0]].concat(),
            ],
            controls: vec![row(2.0, 0.0), row(3.0, 1.0)],
            weights: None,
            samples: Samples::default(),
        };
        assert_eq!(ring.closed(), [false; 2]);
        assert!(ring.closed_within(1e-4, |_| false).is_none());
        let whole = ring.closed_within(2e-3, |_| false).expect("a closed patch");
        assert_eq!(whole.closed(), [false, true]);
        assert!(ring.closed_within(2e-3, |i| i == 1).is_none());
        for v in [0.0, 4.3, 11.9, 12.0] {
            let [own, new] = [&ring, &whole].map(|patch| patch.at([0.4, v]).0);
            assert!(dist(own, new) < 1.6e-4, "{v}");
        }
    }

    /// A curve of each kind gone the other way has the same points at the negative
    /// parameters, and goes against the curve there.
    #[test]
    fn a_reversed_curve_has_the_same_points() {
        let f = Frame::new([1.0, 2.0, 3.0], [0.0, 0.6, 0.8], None).unwrap();
        let spline = Spline {
            degree: 2,
            knots: vec![-1.0, -1.0, -1.0, 0.5, 2.0, 2.0, 2.0],
            controls: vec![
                [0.0, 0.0, 0.0],
                [1.0, 2.0, 0.0],
                [3.0, 1.0, 1.0],
                [4.0, 4.0, 2.0],
            ],
            weights: Some(vec![1.0, 0.7, 2.0, 1.0]),
            kept: Default::default(),
        };
        for curve in [
            Curve::Line { o: f.o, d: f.x },
            Curve::circle(f, 5.0),
            Curve::Ellipse { f, a: 5.0, b: 2.0 },
            Curve::Hyperbola { f, a: 5.0, b: 2.0 },
            Curve::Parabola { f, focal: 1.5 },
            Curve::Spline(spline),
        ] {
            let back = curve.reversed();
            for t in [-1.0, -0.4, 0.0, 0.5, 1.1, 2.0] {
                let off = dist(curve.point(t), back.point(-t));
                assert!(off < 1e-13, "{curve:?} {t}: {off:e}");
                let [on, against] = [curve.tangent(t), back.tangent(-t)].map(Option::unwrap);
                assert!(dist(on, mul(against, -1.0)) < 1e-12, "{curve:?} {t}");
            }
        }
    }

    /// A dome that is carried on at its rim ends at its pole as before: past it the surface
    /// would come back over itself.
    #[test]
    fn a_dome_is_not_carried_on_past_its_pole() {
        let turn = |k: usize| std::f64::consts::TAU * k as f64 / 8.0;
        let row = |r: f64, z: f64| -> Vec<V> {
            (0..=8)
                .map(|k| [r * libm::cos(turn(k)), r * libm::sin(turn(k)), z])
                .collect()
        };
        let inner: Vec<f64> = (0..=8).map(f64::from).collect();
        let dome = Patch {
            degree: [2, 1],
            knots: [
                vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                [&[0.0], &inner[..], &[8.0]].concat(),
            ],
            controls: vec![row(8.0, 0.0), row(8.0, 5.0), row(1e-16, 6.0)],
            weights: None,
            samples: Samples::default(),
        };
        let longer = dome.grown(0.01);
        let [from, to] = longer.domain()[0];
        assert!(from < -1e-4 && to <= 1.0, "{from} {to}");
        assert_eq!(longer.controls[2], dome.controls[2]);
    }

    /// At its pole a dome has the normal that it has beside it, whichever way it
    /// stands, whether it is a turned curve or a net of controls, and from either
    /// end of its parameter. A tip has one for every way that leads to it.
    #[test]
    fn a_pole_has_the_normal_beside_it() {
        for (z, lean) in [
            ([0.0, 0.0, 1.0], 0.0),
            ([0.0, 0.0, -1.0], 0.0),
            ([0.0, 1.0, 0.0], 0.0),
            ([1.0, -2.0, 0.5], 0.7),
        ] {
            let f = Frame::new([4.0, 1.0, -3.0], z, None).unwrap();
            let own = [[8.0, 0.0], [8.0, 4.4], [4.4, 8.0 - lean], [0.0, 8.0]];
            for back in [false, true] {
                let mut row = own;
                if back {
                    row.reverse();
                }
                let curve = Spline {
                    degree: 3,
                    knots: [[0.0; 4], [1.0; 4]].concat(),
                    controls: row.map(|[r, h]| f.point([r, 0.0, h])).to_vec(),
                    weights: None,
                    kept: Default::default(),
                };
                let curve = Curve::Spline(curve);
                let net = turned_patch(&curve, &f, [[0.0, 1.5], [0.0, 1.0]]).unwrap();
                let turned = Surface::Revolution {
                    curve: Profile::from(curve),
                    f,
                    range: [0.0, 1.0],
                };
                let (pole, beside) = if back { (0.0, 1e-7) } else { (1.0, 1.0 - 1e-7) };
                for surface in [turned, Surface::Patch(net)] {
                    let [at, near] = [pole, beside].map(|v| surface.normal_at([0.4, v]).unwrap());
                    assert!(dist(at, near) < 1e-5, "{z:?} {lean}: {at:?} for {near:?}");
                    let p = along(surface.point([0.4, pole]), at, 0.5);
                    if lean == 0.0 {
                        let foot = surface.foot(p, None);
                        assert!((foot.signed - 0.5).abs() < 1e-6, "{z:?}: {foot:?}");
                    }
                }
            }
        }
    }

    /// A closed curve or surface that starts elsewhere goes on from there for one
    /// turn and is the same all the way, also from a last digit beside its border or
    /// an inner knot. No knot is there more often than a reader takes.
    #[test]
    fn a_closed_spline_goes_on_from_wherever_it_is_cut() {
        let f = Frame::new([4.0, 1.0, -3.0], [1.0, -2.0, 0.5], None).unwrap();
        let across = Frame::new(along(f.o, f.x, 9.0), f.y, None).unwrap();
        let ring = Curve::circle(across, 2.5);
        let (low, high) = (0.4, 0.4 + TAU);
        let nodes: Vec<Node<3>> = (0..=16)
            .map(|k| {
                let t = low + TAU * f64::from(k) / 16.0;
                let (p, d) = ring.at(t);
                Node { t, p, d: [d, d] }
            })
            .collect();
        let curve = Spline::hermite(&nodes);
        let net = turned_patch(&Curve::Spline(curve.clone()), &f, [[0.0, 1.5], [low, high]]);
        let net = net.unwrap();
        let inner = curve.knots[curve.knots.len() / 2];
        for cut in [
            inner.next_down(),
            inner,
            inner.next_up(),
            low,
            low + 1e-15,
            low + 1e-9,
            2.0,
            high - 1e-9,
            high - 1e-14,
            high - 1e-15,
            high,
        ] {
            let (one, two) = (curve.rolled(cut), net.rolled(1, cut));
            for (knots, p) in [(&one.knots, one.degree), (&two.knots[1], two.degree[1])] {
                assert!(knots.is_sorted(), "{cut}: {knots:?}");
                let [from, to] = [knots[0], knots[knots.len() - 1]];
                for k in knots {
                    let times = knots.iter().filter(|x| (*x - k).abs() < 1e-12).count();
                    let border = [from, to].iter().any(|end| end.total_cmp(k).is_eq());
                    let most = if border { p + 1 } else { p };
                    assert!(times <= most, "{cut}: {k} is there {times} times");
                }
            }
            for [a, b] in [one.domain(), two.domain()[1]] {
                assert!(
                    (a - cut).abs() < 1e-11 && (b - a - TAU).abs() < 1e-11,
                    "{cut}: {a} {b}"
                );
            }
            for k in 0..=40 {
                let t = cut + TAU * f64::from(k) / 40.0;
                let own = low + (t - low).rem_euclid(TAU);
                let off = dist(one.at(t).0, curve.at(own).0);
                assert!(off < 1e-9, "{cut} at {t}: {off}");
                let off = dist(two.at([0.7, t]).0, net.at([0.7, own]).0);
                assert!(off < 1e-9, "{cut} at {t}: {off} on the surface");
            }
        }
    }

    /// A turned curve that a file states as a net is found to be one, and a net a
    /// thousandth off it is not.
    #[test]
    fn a_turned_net_is_told_from_one_that_is_bent() {
        let f = Frame::new([4.0, 1.0, -3.0], [1.0, -2.0, 0.5], None).unwrap();
        let row = [[8.0, 0.0], [8.0, 4.4], [4.4, 7.0], [5.0, 8.0], [3.0, 9.0]];
        let curve = Curve::Spline(Spline {
            degree: 3,
            knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0],
            controls: row.map(|[r, h]| f.point([r, 0.0, h])).to_vec(),
            weights: None,
            kept: Default::default(),
        });
        let mut net = turned_patch(&curve, &f, [[0.2, 1.7], [0.0, 2.0]]).unwrap();
        let Some(Surface::Revolution { f: own, .. }) = turned_from(&net) else {
            panic!("no axis");
        };
        assert!(norm(cross(own.z, f.z)) < 1e-9);
        assert!(norm(cross(sub(own.o, f.o), f.z)) < 1e-9);
        net.change()[1][2][0] += 1e-3;
        assert!(turned_from(&net).is_none());
    }

    /// A shaft of radius 20 with one narrow rib or groove, as a turned
    /// polyline.
    fn shaft(z: f64, w: f64, h: f64) -> Surface {
        let controls = vec![
            [20.0, 0.0, 0.0],
            [20.0, 0.0, z],
            [20.0 + h, 0.0, z + 0.5 * w],
            [20.0, 0.0, z + w],
            [20.0, 0.0, 100.0],
        ];
        Surface::Revolution {
            curve: Profile::from(Curve::Spline(Spline {
                degree: 1,
                knots: vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
                controls,
                weights: None,
                kept: Default::default(),
            })),
            f: Frame::new([0.0; 3], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).expect("a frame"),
            range: [0.0, 4.0],
        }
    }

    /// The distance of a point of the half plane from a polyline, piece by
    /// piece.
    fn from_polyline(points: &[[f64; 2]], q: [f64; 2]) -> f64 {
        points
            .windows(2)
            .map(|w| {
                let (d, o) = (
                    [w[1][0] - w[0][0], w[1][1] - w[0][1]],
                    [q[0] - w[0][0], q[1] - w[0][1]],
                );
                let long = d[0] * d[0] + d[1] * d[1];
                let s = ((o[0] * d[0] + o[1] * d[1]) / long).clamp(0.0, 1.0);
                (o[0] - s * d[0]).hypot(o[1] - s * d[1])
            })
            .fold(f64::INFINITY, f64::min)
    }

    /// A cubic whose last controls are one point but for rounding comes to a
    /// stand at its end. Its derivative there is that rounding.
    #[test]
    fn a_curve_that_slows_to_a_stand_keeps_its_direction() {
        for noise in [[0.0; 3], [1e-12, -2e-12, 3e-12], [0.0, 0.0, -4e-9]] {
            for back in [false, true] {
                let mut controls = vec![
                    [0.0, 0.0, 0.0],
                    [4.0, 1.0, 0.0],
                    [7.0, 5.0, 2.0],
                    add([7.0, 5.0, 2.0], noise),
                ];
                if back {
                    controls.reverse();
                }
                let curve = Curve::Spline(Spline::<3> {
                    degree: 3,
                    knots: vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0],
                    controls,
                    weights: None,
                    kept: Default::default(),
                });
                let way = unit([3.0, 4.0, 2.0]).unwrap();
                let way = mul(way, if back { -1.0 } else { 1.0 });
                for near in [0.0, 1e-12, 1e-9, 1e-7, 1e-6, 1e-5] {
                    let t = if back { near } else { 1.0 - near };
                    let found = curve.tangent(t).unwrap();
                    assert!(
                        dist(found, way) < 1e-3,
                        "{noise:?}, {near:e} from the stand: {found:?} for {way:?}"
                    );
                }
            }
        }
    }

    /// The foot of a point as far off a round wall as the wall is round, or
    /// nearly at its middle, is where a formula says, though steps that take the
    /// wall for flat go as far past it as they came.
    #[test]
    fn a_foot_far_off_a_bent_spline_is_exact() {
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let row = |x: f64, y: f64| vec![[x, y, 0.0], [x, y, 5.0]];
        let wall = Surface::Patch(Patch {
            degree: [2, 1],
            knots: [vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]],
            controls: vec![row(2.0, 0.0), row(2.0, 2.0), row(0.0, 2.0)],
            weights: Some(vec![vec![1.0; 2], vec![w; 2], vec![1.0; 2]]),
            samples: Samples::default(),
        });
        for far in [0.05, 1.0, 1.999, 2.001, 3.0, 4.0, 9.0] {
            for angle in [0.1, 0.7, 1.3f64] {
                let (s, c) = angle.sin_cos();
                let foot = wall.foot([far * c, far * s, 3.0], None);
                let off = dist(wall.point(foot.uv), [2.0 * c, 2.0 * s, 3.0]);
                assert!(off < 1e-9, "{far} {angle}: {off:e}");
            }
        }
    }

    /// A circle turned about an axis beside it is a ring, whose distance has a
    /// formula.
    #[test]
    fn a_turned_circle_is_a_ring() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).expect("a frame");
        let across = Frame::new([5.0, 0.0, 0.0], [0.0, 1.0, 0.0], None).expect("a frame");
        let ring = Surface::Torus {
            f,
            major: 5.0,
            minor: 1.3,
        };
        let turned = Surface::Revolution {
            curve: Profile::from(Curve::circle(across, 1.3)),
            f,
            range: [0.0, TAU],
        };
        for k in 0..2000 {
            let (a, b) = (0.7 * f64::from(k), 0.331 * f64::from(k));
            let r = 5.0 + (1.3 + 0.5 * libm::sin(1.7 * f64::from(k))) * libm::cos(b);
            let z = (1.3 + 0.5 * libm::sin(1.7 * f64::from(k))) * libm::sin(b);
            let p = [r * libm::cos(a), r * libm::sin(a), z];
            let far = [&ring, &turned].map(|s| s.foot(p, None).signed.abs());
            assert!((far[0] - far[1]).abs() < 1e-9, "{k}: {far:?}");
        }
    }

    /// A ring wider than its circle meets its own axis. Its outside is an arc
    /// turned from the axis to the axis, which its writer counts from zero.
    #[test]
    fn an_arc_from_axis_to_axis_has_its_nearest_point_all_along() {
        let half = libm::acos(-1.0 / 6.0);
        let (s, c) = libm::sincos(half);
        for (o, z, x) in [
            ([-81.0, 29.0, 4.0], [0.0, 0.0, -1.0], [0.6, -0.8, 0.0]),
            ([-81.0, 29.0, 4.0], [0.0, 0.0, -1.0], [1.0, 0.0, 0.0]),
            ([3.0, -7.0, 11.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]),
        ] {
            let f = Frame::new(o, z, Some(x)).expect("a frame");
            for (turned, range) in [(false, [0.0, 2.0 * half]), (true, [-half, half])] {
                let (x, y) = if turned {
                    (f.x, f.z)
                } else {
                    (
                        add(mul(f.x, c), mul(f.z, -s)),
                        add(mul(f.x, s), mul(f.z, c)),
                    )
                };
                let circle = Frame {
                    o: add(f.o, f.x),
                    x,
                    y,
                    z: cross(x, y),
                };
                let ring = Surface::Revolution {
                    curve: Profile::from(Curve::circle(circle, 6.0)),
                    f,
                    range,
                };
                for i in 0..=60 {
                    for j in 0..40 {
                        let v = range[0] + (range[1] - range[0]) * f64::from(i) / 60.0;
                        let q = ring.point([0.157 * f64::from(j), v]);
                        let foot = ring.foot(q, None);
                        assert!(dist(ring.point(foot.uv), q) < 1e-9, "{j} {v}: {foot:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn the_nearest_point_of_a_turned_face_is_found_on_a_part_of_any_size() {
        // A rib and a groove narrower than one 48th of the profile, and a
        // wider one, at several places along it.
        for (z, w, h) in [
            (51.0, 0.6, 2.0),
            (51.0, 0.4, -0.3),
            (30.0, 0.05, 0.5),
            (73.1, 0.2, -0.2),
            (12.3, 3.0, 1.0),
        ] {
            let surface = shaft(z, w, h);
            let profile = [
                [20.0, 0.0],
                [20.0, z],
                [20.0 + h, z + 0.5 * w],
                [20.0, z + w],
                [20.0, 100.0],
            ];
            let mut worst = 0.0f64;
            for i in 0..=80 {
                for j in 0..=80 {
                    let r = 20.0 + (h.abs() + 1.0) * (f64::from(i) / 40.0 - 1.0);
                    let height = z + 0.5 * w + (w + 2.0) * (f64::from(j) / 40.0 - 1.0);
                    let angle = 0.1 * f64::from(i + 3 * j);
                    let p = [r * libm::cos(angle), r * libm::sin(angle), height];
                    let found = surface.foot(p, None).signed.abs();
                    let true_gap = from_polyline(&profile, [r, height]);
                    // Beside a corner of the profile a foot gives the part of
                    // the distance along its normal, a thousandth less at most.
                    // The search itself tells nothing apart below a ten
                    // thousand millionth of the profile's size.
                    let off = (true_gap - found - 1.01e-3 * true_gap).max(found - true_gap);
                    worst = worst.max(off);
                }
            }
            assert!(worst < 3e-8, "z {z} w {w} h {h}: off by {worst}");
        }
    }
}
