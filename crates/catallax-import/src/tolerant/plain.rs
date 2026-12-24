//! Source curves and surfaces read straight into binary64.
//!
//! The last pass of the tolerant admission (`admission::fit::plain`) opens a
//! body the measured passes had no work left for. It asks each carrier only
//! for points and for the nearest point to a point, so it reads the file's
//! numbers as doubles and evaluates the textbook forms: placements for the
//! elementary carriers, and the basis functions of Piegl and Tiller, "The
//! NURBS Book", algorithms A2.1 to A2.3, for splines. The charts the measured
//! passes compile, one program for each knot span, cost a hundred times more
//! than the points this pass reads.
//!
//! Parameters are in the file's own units, as [`super::native`] states them,
//! so a location found here is a location there. A carrier this reader has no
//! form for is `None`, and the pass refuses the body.
//!
//! Work is counted as a display sample's is: a sixty-fourth of a unit for a
//! binary64 step ([`Meter`]).

use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

use catallax_numbers::{Decider, Rational};

use super::Error;
use crate::geometry_source::{
    AngleUnit, Curve as SourceCurve, EntityId, Geometry, KnotData, ParsedStep, SplineCurve,
    SplineSurface, Surface as SourceSurface, TrimSelect,
};

type V3 = [f64; 3];
/// How far out a spline's controls reach, and each times its weight, with the
/// weight.
type Controls = (f64, Vec<[f64; 4]>);

/// The highest spline degree this reader evaluates.
const DEGREE: usize = 15;
const NEWTON_STEPS: usize = 16;
/// A search that starts from a neighbour and ends this near needs no other
/// start, in millimetres.
const NEAR_MM: f64 = 1e-4;
/// This near the axis of a surface any angle places the same point, in
/// millimetres: the tolerance a body starts with.
const AXIS_MM: f64 = 1e-7;
/// Starting points along one parameter of a spline, at most.
const GRID: usize = 64;

/// Binary64 steps taken and not yet charged.
#[derive(Default)]
pub(super) struct Meter(u64);
impl Meter {
    fn add(&mut self, steps: usize) {
        self.0 += steps as u64;
    }
    /// Charges the whole units and keeps the rest.
    pub(super) fn charge(&mut self, dec: &mut Decider) -> Result<(), Error> {
        dec.charge_work(self.0 / 64)?;
        self.0 %= 64;
        Ok(())
    }
}

fn add(a: V3, b: V3) -> V3 {
    std::array::from_fn(|i| a[i] + b[i])
}
fn sub(a: V3, b: V3) -> V3 {
    std::array::from_fn(|i| a[i] - b[i])
}
fn scale(a: V3, s: f64) -> V3 {
    a.map(|x| x * s)
}
fn dot(a: V3, b: V3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: V3, b: V3) -> V3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: V3) -> f64 {
    libm::hypot(libm::hypot(a[0], a[1]), a[2])
}
fn unit(a: V3) -> Option<V3> {
    let length = norm(a);
    (length > 0.0 && length.is_finite()).then(|| scale(a, 1.0 / length))
}

#[derive(Clone, Copy, Debug)]
struct Frame {
    origin: V3,
    x: V3,
    y: V3,
    z: V3,
}
impl Frame {
    fn local(&self, p: V3) -> V3 {
        let d = sub(p, self.origin);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    fn direction(&self, a: f64, b: f64, c: f64) -> V3 {
        std::array::from_fn(|i| a * self.x[i] + b * self.y[i] + c * self.z[i])
    }
    fn point(&self, a: f64, b: f64, c: f64) -> V3 {
        add(self.origin, self.direction(a, b, c))
    }
}

/// One direction of a spline: its degree and full knot vector.
#[derive(Debug)]
struct Knots {
    degree: usize,
    knots: Vec<f64>,
    count: usize,
    /// The first knot index of every span that has a width.
    spans: Vec<usize>,
}
impl Knots {
    fn read(degree: usize, data: &KnotData, count: usize) -> Option<Self> {
        let KnotData::Explicit(multiplicities, values, _) = data else {
            return None;
        };
        if degree == 0 || degree > DEGREE || count <= degree || multiplicities.len() != values.len()
        {
            return None;
        }
        let mut knots = Vec::with_capacity(count + degree + 1);
        for (multiplicity, value) in multiplicities.iter().zip(values) {
            if knots.len() + multiplicity > count + degree + 1 {
                return None;
            }
            knots.extend(std::iter::repeat_n(value.to_f64_nearest(), *multiplicity));
        }
        if knots.len() != count + degree + 1
            || knots.iter().any(|knot| !knot.is_finite())
            || knots.windows(2).any(|pair| pair[1] < pair[0])
        {
            return None;
        }
        let spans: Vec<usize> = (degree..count)
            .filter(|&index| knots[index] < knots[index + 1])
            .collect();
        (!spans.is_empty()).then_some(Self {
            degree,
            knots,
            count,
            spans,
        })
    }
    fn domain(&self) -> [f64; 2] {
        [self.knots[self.degree], self.knots[self.count]]
    }
    fn steps(&self) -> usize {
        3 * (self.degree + 1) * (self.degree + 1) + 16
    }
    /// The span holding `t`: at a knot, the one before it, as the native
    /// charts resolve it.
    fn span(&self, t: f64) -> usize {
        let after = self.spans.partition_point(|&span| self.knots[span] < t);
        self.spans[after.saturating_sub(1)]
    }
    /// The basis functions that are not zero at `t` and their derivatives.
    fn basis(&self, span: usize, t: f64) -> [[f64; DEGREE + 1]; 2] {
        let (degree, knots) = (self.degree, &self.knots);
        let mut values = [0.0; DEGREE + 1];
        let mut lower = [0.0; DEGREE + 1];
        values[0] = 1.0;
        for round in 1..=degree {
            if round == degree {
                lower = values;
            }
            let mut saved = 0.0;
            for r in 0..round {
                let right = knots[span + r + 1];
                let left = knots[span + 1 + r - round];
                let share = values[r] / (right - left);
                values[r] = saved + (right - t) * share;
                saved = (t - left) * share;
            }
            values[round] = saved;
        }
        let mut slopes = [0.0; DEGREE + 1];
        for (r, slope) in slopes.iter_mut().enumerate().take(degree + 1) {
            let ratio = |value: f64, low: usize| {
                let width = knots[low + degree] - knots[low];
                if width > 0.0 { value / width } else { 0.0 }
            };
            let before = if r > 0 {
                ratio(lower[r - 1], span - degree + r)
            } else {
                0.0
            };
            let after = if r < degree {
                ratio(lower[r], span - degree + r + 1)
            } else {
                0.0
            };
            *slope = degree as f64 * (before - after);
        }
        [values, slopes]
    }
    /// Parameters to start a search from: a few in every span, fewer where
    /// there are many spans.
    fn starts(&self) -> Vec<f64> {
        let each = (GRID / self.spans.len()).clamp(1, self.degree + 1);
        let stride = self.spans.len().div_ceil(GRID);
        let mut starts = vec![self.domain()[0]];
        for &span in self.spans.iter().step_by(stride) {
            let [low, high] = [self.knots[span], self.knots[span + 1]];
            starts.extend(
                (0..each).map(|part| low + (high - low) * (part as f64 + 0.5) / each as f64),
            );
        }
        starts.push(self.domain()[1]);
        starts
    }
}

#[derive(Debug)]
enum CurveForm {
    Line(V3, V3),
    /// Centre and the two semi-axes as vectors.
    Ellipse(V3, V3, V3),
    /// Centre, real and imaginary semi-axes as vectors.
    Hyperbola(V3, V3, V3),
    /// Controls times their weight, and the weight.
    Spline(Knots, Vec<[f64; 4]>),
}

/// A curve in space, or a u/v curve with a zero third coordinate.
#[derive(Debug)]
pub(super) struct PlainCurve {
    form: CurveForm,
    /// Radians for one of the file's angles.
    angle: f64,
    size: f64,
    /// Whether the file wraps the curve in a `TRIMMED_CURVE`, which has no
    /// period, and the parameters that keeps, where it writes them.
    trimmed: bool,
    trim: Option<[f64; 2]>,
    starts: OnceLock<Vec<(f64, V3)>>,
}
impl PlainCurve {
    pub(super) fn line(origin: V3, direction: V3) -> Option<Self> {
        (dot(direction, direction) > 0.0 && norm(direction).is_finite()).then(|| Self {
            size: norm(origin),
            form: CurveForm::Line(origin, direction),
            angle: 1.0,
            trimmed: false,
            trim: None,
            starts: OnceLock::new(),
        })
    }
    fn steps(&self) -> usize {
        match &self.form {
            CurveForm::Line(..) => 8,
            CurveForm::Ellipse(..) | CurveForm::Hyperbola(..) => 64,
            CurveForm::Spline(knots, _) => knots.steps() + 16 * (knots.degree + 1),
        }
    }
    pub(super) fn period(&self) -> Option<f64> {
        (!self.trimmed && matches!(self.form, CurveForm::Ellipse(..)))
            .then(|| std::f64::consts::TAU / self.angle)
    }
    fn limits(&self) -> Option<[f64; 2]> {
        match &self.form {
            CurveForm::Spline(knots, _) => Some(knots.domain()),
            _ => self.trim,
        }
    }
    /// The span `t` lies in, counted as the native charts are.
    pub(super) fn chart(&self, t: f64) -> usize {
        match &self.form {
            CurveForm::Spline(knots, _) => {
                let span = knots.span(t);
                knots.spans.partition_point(|&s| s < span)
            }
            _ => 0,
        }
    }
    /// The point and derivative at `t`. Past a spline's ends the end answers.
    fn evaluate(&self, t: f64, meter: &mut Meter) -> [V3; 2] {
        meter.add(self.steps());
        match &self.form {
            CurveForm::Line(origin, direction) => [add(*origin, scale(*direction, t)), *direction],
            CurveForm::Ellipse(centre, a, b) => {
                let (sin, cos) = libm::sincos(t * self.angle);
                [
                    std::array::from_fn(|i| centre[i] + cos * a[i] + sin * b[i]),
                    std::array::from_fn(|i| self.angle * (cos * b[i] - sin * a[i])),
                ]
            }
            CurveForm::Hyperbola(centre, a, b) => {
                let (sinh, cosh) = (libm::sinh(t), libm::cosh(t));
                [
                    std::array::from_fn(|i| centre[i] + cosh * a[i] + sinh * b[i]),
                    std::array::from_fn(|i| cosh * b[i] + sinh * a[i]),
                ]
            }
            CurveForm::Spline(knots, controls) => {
                let [low, high] = knots.domain();
                let t = t.clamp(low, high);
                let span = knots.span(t);
                let [values, slopes] = knots.basis(span, t);
                let mut sums = [[0.0; 4]; 2];
                for r in 0..=knots.degree {
                    let control = &controls[span - knots.degree + r];
                    for axis in 0..4 {
                        sums[0][axis] += values[r] * control[axis];
                        sums[1][axis] += slopes[r] * control[axis];
                    }
                }
                divided(sums)
            }
        }
    }
    /// A point of the curve and a bound on what binary64 loses there.
    pub(super) fn point(&self, t: f64, meter: &mut Meter) -> (V3, f64) {
        let [point, _] = self.evaluate(t, meter);
        (point, rounding(self.size + norm(point)))
    }
    fn starts(&self, meter: &mut Meter) -> &[(f64, V3)] {
        if self.starts.get().is_none() {
            let starts = match &self.form {
                CurveForm::Spline(knots, _) => knots.starts(),
                CurveForm::Ellipse(..) => {
                    let [low, high] = self
                        .trim
                        .unwrap_or([0.0, std::f64::consts::TAU / self.angle]);
                    (0..=16)
                        .map(|part| low + (high - low) * part as f64 / 16.0)
                        .collect()
                }
                _ => vec![0.0],
            };
            let starts = starts
                .into_iter()
                .map(|t| (t, self.evaluate(t, meter)[0]))
                .collect();
            let _ = self.starts.set(starts);
        }
        self.starts.get().expect("starts were just set")
    }
    /// The parameter of the point nearest to `target`.
    pub(super) fn project(&self, target: V3, meter: &mut Meter) -> f64 {
        let relative = |centre: &V3, a: &V3, b: &V3| {
            let d = sub(target, *centre);
            [dot(d, *a) / dot(*a, *a), dot(d, *b) / dot(*b, *b)]
        };
        meter.add(16);
        let start = match &self.form {
            CurveForm::Line(origin, direction) => {
                return dot(sub(target, *origin), *direction) / dot(*direction, *direction);
            }
            CurveForm::Ellipse(centre, a, b) => {
                meter.add(64);
                let [x, y] = relative(centre, a, b);
                let turn = std::f64::consts::TAU / self.angle;
                let [low, high] = self.trim.unwrap_or([0.0, turn]);
                let t = low + (libm::atan2(y, x) / self.angle - low).rem_euclid(turn);
                // Past a trimmed end, the nearer end.
                if t - high > low + turn - t {
                    low
                } else {
                    t.min(high)
                }
            }
            CurveForm::Hyperbola(centre, a, b) => libm::asinh(relative(centre, a, b)[1]),
            CurveForm::Spline(knots, _) => {
                // An edge most often ends where its curve does.
                for end in knots.domain() {
                    if norm(sub(self.evaluate(end, meter)[0], target))
                        <= 4.0 * rounding(self.size + norm(target))
                    {
                        return end;
                    }
                }
                let mut starts: Vec<(f64, f64)> = self
                    .starts(meter)
                    .iter()
                    .map(|(t, point)| (norm(sub(*point, target)), *t))
                    .collect();
                meter.add(8 * starts.len());
                starts.sort_by(|a, b| a.0.total_cmp(&b.0));
                return starts
                    .iter()
                    .take(3)
                    .map(|(_, start)| self.refine(target, *start, meter))
                    .min_by(|a, b| a.0.total_cmp(&b.0))
                    .expect("a spline has starts")
                    .1;
            }
        };
        self.refine(target, start, meter).1
    }
    /// Gauss-Newton from `t`: the distance reached and where.
    fn refine(&self, target: V3, mut t: f64, meter: &mut Meter) -> (f64, f64) {
        let [mut point, mut slope] = self.evaluate(t, meter);
        let mut gap = norm(sub(target, point));
        for _ in 0..NEWTON_STEPS {
            let speed = dot(slope, slope);
            if speed <= 0.0 || gap == 0.0 {
                break;
            }
            let mut step = dot(sub(target, point), slope) / speed;
            let mut moved = false;
            for _ in 0..6 {
                let mut next = t + step;
                if let Some([low, high]) = self.limits() {
                    next = next.clamp(low, high);
                }
                if next.to_bits() == t.to_bits() {
                    break;
                }
                let [there, turned] = self.evaluate(next, meter);
                let reached = norm(sub(target, there));
                if reached < gap {
                    (point, slope, gap, moved) = (there, turned, reached, true);
                    t = next;
                    break;
                }
                step *= 0.5;
            }
            if !moved || step.abs() * speed.sqrt() <= rounding(self.size) {
                break;
            }
        }
        (gap, t)
    }
    /// The parameters of a finite edge from those of its ends, as
    /// [`super::native::NativeCurve::finite_range`] resolves them. A spline
    /// that closes on itself has two parameters for one point, and an edge
    /// that ends there takes the one its direction asks for.
    pub(super) fn finite_range(
        &self,
        mut ends: [f64; 2],
        same_sense: bool,
        closed: bool,
        meter: &mut Meter,
    ) -> Option<[f64; 2]> {
        if let Some(period) = self.period() {
            ends = ends.map(|end| end.rem_euclid(period));
            if closed {
                return Some(if same_sense {
                    [ends[0], ends[0] + period]
                } else {
                    [ends[0] + period, ends[0]]
                });
            }
            if same_sense {
                if ends[1] <= ends[0] {
                    ends[1] += period;
                }
            } else if ends[1] >= ends[0] {
                ends[0] += period;
            }
            return Some(ends);
        }
        let limits = self.limits();
        if closed && !self.trimmed {
            return limits.map(|[low, high]| if same_sense { [low, high] } else { [high, low] });
        }
        if let Some([low, high]) = limits
            && (ends[0] < ends[1]) != same_sense
        {
            let seam = norm(sub(
                self.evaluate(low, meter)[0],
                self.evaluate(high, meter)[0],
            ));
            if seam <= NEAR_MM {
                let [first, last] = if same_sense { [low, high] } else { [high, low] };
                if ends[0].to_bits() == last.to_bits() {
                    ends[0] = first;
                }
                if ends[1].to_bits() == first.to_bits() {
                    ends[1] = last;
                }
            }
        }
        Some(ends)
    }
}

/// What a point of this size may be off by after a few hundred roundings.
fn rounding(size: f64) -> f64 {
    64.0 * f64::EPSILON * size
}

/// A rational point and its derivatives from their weighted sums.
fn divided<const N: usize>(sums: [[f64; 4]; N]) -> [V3; N] {
    let weight = sums[0][3];
    let point: V3 = std::array::from_fn(|i| sums[0][i] / weight);
    std::array::from_fn(|n| {
        if n == 0 {
            point
        } else {
            std::array::from_fn(|i| (sums[n][i] - sums[n][3] * point[i]) / weight)
        }
    })
}

#[derive(Debug)]
enum SurfaceForm {
    Plane(Frame),
    Cylinder(Frame, f64),
    /// Radius at the placement and the tangent of the semi-angle.
    Cone(Frame, f64, f64),
    Sphere(Frame, f64),
    Torus(Frame, f64, f64),
    Extrusion(Arc<PlainCurve>, V3),
    /// The profile, a point of the axis and its unit direction.
    Revolution(Arc<PlainCurve>, V3, V3),
    Spline([Knots; 2], Vec<[f64; 4]>),
}

/// A nearest point found on a surface.
#[derive(Clone, Copy, Debug)]
pub(super) struct Nearest {
    pub uv: [f64; 2],
    pub point: V3,
    /// Whether the search ended where the surface comes no nearer.
    pub settled: bool,
}

#[derive(Debug)]
pub(super) struct PlainSurface {
    form: SurfaceForm,
    angle: f64,
    /// Millimetres for one of the file's lengths.
    length: f64,
    size: f64,
    starts: OnceLock<Vec<([f64; 2], V3)>>,
}
impl PlainSurface {
    /// A plane whose parameters are millimetres, for a face the file gives as
    /// a polygon.
    pub(super) fn plane(origin: V3, axis: V3, reference: V3) -> Option<Self> {
        let frame = frame(origin, axis, Some(reference))?;
        Some(Self::new(SurfaceForm::Plane(frame), 1.0, 1.0, norm(origin)))
    }
    fn new(form: SurfaceForm, angle: f64, length: f64, size: f64) -> Self {
        Self {
            form,
            angle,
            length,
            size,
            starts: OnceLock::new(),
        }
    }
    /// Whether a point of the surface is on the axis it turns about, where u
    /// is any angle.
    pub(super) fn on_axis(&self, point: V3) -> bool {
        let (origin, axis) = match &self.form {
            SurfaceForm::Cone(frame, ..)
            | SurfaceForm::Sphere(frame, _)
            | SurfaceForm::Torus(frame, ..) => (frame.origin, frame.z),
            SurfaceForm::Revolution(_, origin, axis) => (*origin, *axis),
            _ => return false,
        };
        norm(cross(sub(point, origin), axis)) <= AXIS_MM
    }
    pub(super) fn periods(&self) -> [Option<f64>; 2] {
        let turn = Some(std::f64::consts::TAU / self.angle);
        match &self.form {
            SurfaceForm::Cylinder(..) | SurfaceForm::Cone(..) | SurfaceForm::Sphere(..) => {
                [turn, None]
            }
            SurfaceForm::Torus(..) => [turn; 2],
            SurfaceForm::Extrusion(curve, _) => [curve.period(), None],
            SurfaceForm::Revolution(curve, ..) => [turn, curve.period()],
            SurfaceForm::Plane(_) | SurfaceForm::Spline(..) => [None; 2],
        }
    }
    fn limits(&self) -> [Option<[f64; 2]>; 2] {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => [curve.limits(), None],
            SurfaceForm::Revolution(curve, ..) => [None, curve.limits()],
            SurfaceForm::Spline([u, v], _) => [Some(u.domain()), Some(v.domain())],
            SurfaceForm::Sphere(..) => {
                let pole = (std::f64::consts::FRAC_PI_2 / self.angle).next_down();
                [None, Some([-pole, pole])]
            }
            _ => [None; 2],
        }
    }
    /// The patch a location lies in, counted as the native charts are.
    pub(super) fn chart(&self, uv: [f64; 2]) -> usize {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => curve.chart(uv[0]),
            SurfaceForm::Revolution(curve, ..) => curve.chart(uv[1]),
            SurfaceForm::Spline([u, v], _) => {
                let place = |knots: &Knots, t: f64| {
                    let span = knots.span(t);
                    knots.spans.partition_point(|&s| s < span)
                };
                place(u, uv[0]) * v.spans.len() + place(v, uv[1])
            }
            _ => 0,
        }
    }
    /// Equivalent parameters on the sheet of `reference`, or on the first. One
    /// that rounding left just past a limit is on it.
    pub(super) fn align(&self, mut uv: [f64; 2], reference: Option<[f64; 2]>) -> [f64; 2] {
        for (axis, limits) in self.limits().into_iter().enumerate() {
            if let Some([low, high]) = limits {
                let inside = uv[axis].clamp(low, high);
                if (inside - uv[axis]).abs() <= 1e-9 * (high - low) {
                    uv[axis] = inside;
                }
            }
        }
        for (axis, period) in self.periods().into_iter().enumerate() {
            let Some(period) = period else { continue };
            uv[axis] = match reference {
                Some(reference) => {
                    uv[axis] + ((reference[axis] - uv[axis]) / period).round() * period
                }
                None => {
                    let first = uv[axis].rem_euclid(period);
                    // Just below the seam is the seam.
                    if period - first <= 1e-12 * period {
                        0.0
                    } else {
                        first
                    }
                }
            };
        }
        uv
    }
    fn steps(&self) -> usize {
        match &self.form {
            SurfaceForm::Plane(_) => 24,
            SurfaceForm::Extrusion(curve, _) => curve.steps() + 8,
            SurfaceForm::Revolution(curve, ..) => curve.steps() + 128,
            SurfaceForm::Spline([u, v], _) => {
                u.steps() + v.steps() + 24 * (u.degree + 1) * (v.degree + 1) + 24
            }
            _ => 128,
        }
    }
    /// The point and both derivatives.
    fn evaluate(&self, [u, v]: [f64; 2], meter: &mut Meter) -> [V3; 3] {
        meter.add(self.steps());
        let angle = self.angle;
        let turned = |frame: &Frame, radius: f64, height: f64| {
            let (sin, cos) = libm::sincos(u * angle);
            (
                frame.point(radius * cos, radius * sin, height),
                frame.direction(-radius * angle * sin, radius * angle * cos, 0.0),
                [cos, sin],
            )
        };
        match &self.form {
            SurfaceForm::Plane(frame) => {
                let unit = self.length;
                [
                    frame.point(u * unit, v * unit, 0.0),
                    scale(frame.x, unit),
                    scale(frame.y, unit),
                ]
            }
            SurfaceForm::Cylinder(frame, radius) => {
                let (point, along, _) = turned(frame, *radius, v * self.length);
                [point, along, scale(frame.z, self.length)]
            }
            SurfaceForm::Cone(frame, radius, slope) => {
                let height = v * self.length;
                let (point, along, [cos, sin]) = turned(frame, radius + slope * height, height);
                let up = frame.direction(slope * cos, slope * sin, 1.0);
                [point, along, scale(up, self.length)]
            }
            SurfaceForm::Sphere(frame, radius) => {
                let (up, out) = libm::sincos(v * angle);
                let (point, along, [cos, sin]) = turned(frame, radius * out, radius * up);
                let over = frame.direction(-up * cos, -up * sin, out);
                [point, along, scale(over, radius * angle)]
            }
            SurfaceForm::Torus(frame, major, minor) => {
                let (up, out) = libm::sincos(v * angle);
                let (point, along, [cos, sin]) = turned(frame, major + minor * out, minor * up);
                let over = frame.direction(-up * cos, -up * sin, out);
                [point, along, scale(over, minor * angle)]
            }
            SurfaceForm::Extrusion(curve, direction) => {
                let [point, along] = curve.evaluate(u, meter);
                [add(point, scale(*direction, v)), along, *direction]
            }
            SurfaceForm::Revolution(curve, origin, axis) => {
                let [point, along] = curve.evaluate(v, meter);
                let (sin, cos) = libm::sincos(u * angle);
                let turn = |w: V3| {
                    let side = cross(*axis, w);
                    let up = dot(*axis, w) * (1.0 - cos);
                    std::array::from_fn(|i| cos * w[i] + sin * side[i] + up * axis[i])
                };
                let arm: V3 = turn(sub(point, *origin));
                [
                    add(*origin, arm),
                    scale(cross(*axis, arm), angle),
                    turn(along),
                ]
            }
            SurfaceForm::Spline([along, across], controls) => {
                let clamped = |knots: &Knots, t: f64| {
                    let [low, high] = knots.domain();
                    t.clamp(low, high)
                };
                let (u, v) = (clamped(along, u), clamped(across, v));
                let spans = [along.span(u), across.span(v)];
                let (a, b) = (along.basis(spans[0], u), across.basis(spans[1], v));
                let mut sums = [[0.0; 4]; 3];
                for i in 0..=along.degree {
                    let row = (spans[0] - along.degree + i) * across.count;
                    let mut inner = [[0.0; 4]; 2];
                    for j in 0..=across.degree {
                        let control = &controls[row + spans[1] - across.degree + j];
                        for axis in 0..4 {
                            inner[0][axis] += b[0][j] * control[axis];
                            inner[1][axis] += b[1][j] * control[axis];
                        }
                    }
                    for axis in 0..4 {
                        sums[0][axis] += a[0][i] * inner[0][axis];
                        sums[1][axis] += a[1][i] * inner[0][axis];
                        sums[2][axis] += a[0][i] * inner[1][axis];
                    }
                }
                divided(sums)
            }
        }
    }
    /// A point of the surface and a bound on what binary64 loses there.
    pub(super) fn point(&self, uv: [f64; 2], meter: &mut Meter) -> (V3, f64) {
        let [point, ..] = self.evaluate(uv, meter);
        (point, self.rounding(point))
    }
    pub(super) fn rounding(&self, point: V3) -> f64 {
        rounding(self.size + norm(point))
    }

    /// The nearest point to `target`. `seed` is where the point before it
    /// was found, which also chooses the sheet of a periodic parameter.
    /// `held` is the gap the points before it left on this edge: a search
    /// from the seed that ends as near is not tried again from elsewhere.
    pub(super) fn project(
        &self,
        target: V3,
        seed: Option<[f64; 2]>,
        held: f64,
        meter: &mut Meter,
    ) -> Nearest {
        meter.add(if matches!(self.form, SurfaceForm::Plane(_)) {
            16
        } else {
            64
        });
        let turn = |y: f64, x: f64| libm::atan2(y, x) / self.angle;
        let around = |local: V3| {
            let radius = libm::hypot(local[0], local[1]);
            if radius <= AXIS_MM {
                (radius, seed.map_or(0.0, |seed| seed[0]))
            } else {
                (radius, turn(local[1], local[0]))
            }
        };
        let uv = match &self.form {
            SurfaceForm::Plane(frame) => {
                let [x, y, _] = frame.local(target);
                [x / self.length, y / self.length]
            }
            SurfaceForm::Cylinder(frame, _) => {
                let local = frame.local(target);
                [around(local).1, local[2] / self.length]
            }
            SurfaceForm::Cone(frame, radius, slope) => {
                let local = frame.local(target);
                let (out, u) = around(local);
                // Along the generator on this side of the axis, and along the
                // one across it.
                let foot = |out: f64| {
                    let height = (local[2] + (out - radius) * slope) / (1.0 + slope * slope);
                    let gap = libm::hypot(radius + slope * height - out, height - local[2]);
                    (gap, height / self.length)
                };
                let (near, far) = (foot(out), foot(-out));
                if near.0 <= far.0 {
                    [u, near.1]
                } else {
                    [u + std::f64::consts::PI / self.angle, far.1]
                }
            }
            SurfaceForm::Sphere(frame, _) => {
                let local = frame.local(target);
                let (out, u) = around(local);
                [u, turn(local[2], out)]
            }
            SurfaceForm::Torus(frame, major, minor) => {
                let local = frame.local(target);
                let (out, u) = around(local);
                let gap = |out: f64| (libm::hypot(out - major, local[2]) - minor).abs();
                // A ring that crosses its axis has a second sheet there.
                if minor > major && gap(-out) < gap(out) {
                    [
                        u + std::f64::consts::PI / self.angle,
                        turn(local[2], -out - major),
                    ]
                } else {
                    [u, turn(local[2], out - major)]
                }
            }
            _ => return self.search(target, seed, held, meter),
        };
        let uv = self.align(uv, seed);
        Nearest {
            uv,
            point: self.evaluate(uv, meter)[0],
            settled: true,
        }
    }

    fn search(&self, target: V3, seed: Option<[f64; 2]>, held: f64, meter: &mut Meter) -> Nearest {
        let mut best: Option<(f64, Nearest)> = None;
        if let Some(seed) = seed {
            let found = self.refine(target, seed, meter);
            if found.1.settled && found.0 <= NEAR_MM.max(1.5 * held) {
                return found.1;
            }
            best = Some(found);
        }
        let mut starts: Vec<(f64, [f64; 2])> = match &self.form {
            // One parameter follows from the other: only the profile's is
            // searched.
            SurfaceForm::Extrusion(curve, direction) => curve
                .starts(meter)
                .iter()
                .map(|(u, point)| {
                    let d = sub(target, *point);
                    let v = dot(d, *direction) / dot(*direction, *direction);
                    (norm(sub(d, scale(*direction, v))), [*u, v])
                })
                .collect(),
            SurfaceForm::Revolution(curve, origin, axis) => {
                let split = |p: V3| {
                    let d = sub(p, *origin);
                    let up = dot(d, *axis);
                    (up, sub(d, scale(*axis, up)))
                };
                let (up, out) = split(target);
                curve
                    .starts(meter)
                    .iter()
                    .flat_map(|(v, point)| {
                        let (there, arm) = split(*point);
                        let u = libm::atan2(dot(*axis, cross(arm, out)), dot(arm, out));
                        [(u, 1.0), (u + std::f64::consts::PI, -1.0)].map(|(u, side)| {
                            let gap = libm::hypot(up - there, norm(out) - side * norm(arm));
                            (gap, [u / self.angle, *v])
                        })
                    })
                    .collect()
            }
            _ => self
                .grid(meter)
                .iter()
                .map(|(uv, point)| (norm(sub(target, *point)), *uv))
                .collect(),
        };
        meter.add(16 * starts.len());
        starts.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (_, start) in starts.into_iter().take(4) {
            let found = self.refine(target, self.align(start, seed), meter);
            if best.as_ref().is_none_or(|(gap, held)| {
                found.0 < gap - NEAR_MM * 1e-2 && (found.1.settled || !held.settled)
            }) {
                best = Some(found);
            }
        }
        best.expect("a surface has starts").1
    }
    fn grid(&self, meter: &mut Meter) -> &[([f64; 2], V3)] {
        if self.starts.get().is_none() {
            let starts = match &self.form {
                SurfaceForm::Spline([u, v], _) => {
                    let v = v.starts();
                    u.starts()
                        .into_iter()
                        .flat_map(|u| v.iter().map(move |v| [u, *v]))
                        .map(|uv| (uv, self.evaluate(uv, meter)[0]))
                        .collect()
                }
                _ => Vec::new(),
            };
            let _ = self.starts.set(starts);
        }
        self.starts.get().expect("starts were just set")
    }
    /// Damped Gauss-Newton inside the surface's limits: the distance reached
    /// and the point there.
    fn refine(&self, target: V3, start: [f64; 2], meter: &mut Meter) -> (f64, Nearest) {
        let limits = self.limits();
        let inside = |uv: [f64; 2]| -> [f64; 2] {
            std::array::from_fn(|axis| {
                limits[axis].map_or(uv[axis], |[low, high]| uv[axis].clamp(low, high))
            })
        };
        let mut uv = inside(start);
        let mut at = self.evaluate(uv, meter);
        let mut gap = norm(sub(target, at[0]));
        let stop = rounding(self.size + norm(target));
        let mut damping = 0.0;
        let mut settled = false;
        for _ in 0..NEWTON_STEPS {
            meter.add(64);
            let toward = sub(target, at[0]);
            let (a, b, c) = (dot(at[1], at[1]), dot(at[1], at[2]), dot(at[2], at[2]));
            let mut pull = [dot(toward, at[1]), dot(toward, at[2])];
            // At a limit, a pull outwards holds the point there.
            let held: [bool; 2] = std::array::from_fn(|axis| {
                limits[axis].is_some_and(|[low, high]| {
                    (uv[axis] <= low && pull[axis] < 0.0) || (uv[axis] >= high && pull[axis] > 0.0)
                })
            });
            for axis in 0..2 {
                if held[axis] {
                    pull[axis] = 0.0;
                }
            }
            let speed = [a.sqrt(), c.sqrt()];
            let along: f64 = (0..2)
                .filter(|&axis| speed[axis] > 0.0)
                .map(|axis| pull[axis].abs() / speed[axis])
                .fold(0.0, f64::max);
            if along <= stop.max(1e-9 * gap) {
                settled = true;
                break;
            }
            let (d, e) = (a * (1.0 + damping), c * (1.0 + damping));
            let determinant = d * e - b * b;
            let step = if held[0] || a == 0.0 {
                [0.0, pull[1] / e]
            } else if held[1] || c == 0.0 {
                [pull[0] / d, 0.0]
            } else if determinant > 1e-14 * d * e {
                [
                    (pull[0] * e - pull[1] * b) / determinant,
                    (pull[1] * d - pull[0] * b) / determinant,
                ]
            } else {
                [pull[0] / (2.0 * d), pull[1] / (2.0 * e)]
            };
            let next = inside([uv[0] + step[0], uv[1] + step[1]]);
            let there = self.evaluate(next, meter);
            let reached = norm(sub(target, there[0]));
            if reached < gap {
                (uv, at, gap) = (next, there, reached);
                damping = if damping < 1e-3 { 0.0 } else { damping * 0.1 };
            } else if next.map(f64::to_bits) == uv.map(f64::to_bits) || reached - gap <= stop {
                // No nearer than rounding tells.
                settled = true;
                break;
            } else {
                damping = (damping * 8.0).max(0.1);
            }
        }
        (
            gap,
            Nearest {
                uv,
                point: at[0],
                settled,
            },
        )
    }
}

fn frame(origin: V3, axis: V3, reference: Option<V3>) -> Option<Frame> {
    let z = unit(axis)?;
    let x = match reference {
        Some(x) => x,
        None if z[1] == 0.0 && z[2] == 0.0 => [0.0, 1.0, 0.0],
        None => [1.0, 0.0, 0.0],
    };
    let across = sub(x, scale(z, dot(x, z)));
    // A reference along the axis leaves only its rounding.
    if norm(across) <= 1e-12 * norm(x) {
        return None;
    }
    let x = unit(across)?;
    Some(Frame {
        origin,
        x,
        y: cross(z, x),
        z,
    })
}

/// Reads one file's carriers, each once.
pub(super) struct PlainReader<'a> {
    source: &'a ParsedStep,
    length: f64,
    angle: f64,
    curves: BTreeMap<EntityId, Option<Arc<PlainCurve>>>,
    uv_curves: BTreeMap<EntityId, Option<Arc<PlainCurve>>>,
    surfaces: BTreeMap<EntityId, Option<Arc<PlainSurface>>>,
}
impl<'a> PlainReader<'a> {
    pub(super) fn new(source: &'a ParsedStep, length_mm: &Rational, angles: &AngleUnit) -> Self {
        Self {
            source,
            length: length_mm.to_f64_nearest(),
            angle: match angles {
                AngleUnit::Radians => 1.0,
                AngleUnit::Degrees => std::f64::consts::PI / 180.0,
                AngleUnit::ScaledRadians(factor) => factor.to_f64_nearest(),
            },
            curves: BTreeMap::new(),
            uv_curves: BTreeMap::new(),
            surfaces: BTreeMap::new(),
        }
    }
    pub(super) fn source(&self) -> &'a ParsedStep {
        self.source
    }
    /// The physical curves and surfaces read so far.
    pub(super) fn read(&self) -> [Vec<EntityId>; 2] {
        [
            self.curves.keys().copied().collect(),
            self.surfaces.keys().copied().collect(),
        ]
    }

    pub(super) fn curve(
        &mut self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainCurve>>, Error> {
        if let Some(curve) = self.curves.get(&entity) {
            return Ok(curve.clone());
        }
        let curve = self
            .read_curve(entity, [self.length, self.angle], dec)?
            .map(Arc::new);
        self.curves.insert(entity, curve.clone());
        Ok(curve)
    }
    /// The curve a `PCURVE` draws in its surface's parameters.
    pub(super) fn uv_curve(
        &mut self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainCurve>>, Error> {
        if let Some(curve) = self.uv_curves.get(&entity) {
            return Ok(curve.clone());
        }
        let mut curve = None;
        if let Geometry::Curve(SourceCurve::Pcurve(_, representation)) =
            self.source.geometry(entity, dec)?
            && let [item] = self.source.representation(representation)?.items.as_slice()
        {
            // Its coordinates are surface parameters, not lengths, and its own
            // angles are radians, as the native charts read them.
            curve = self.read_curve(*item, [1.0; 2], dec)?.map(Arc::new);
        }
        self.uv_curves.insert(entity, curve.clone());
        Ok(curve)
    }
    pub(super) fn surface(
        &mut self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainSurface>>, Error> {
        if let Some(surface) = self.surfaces.get(&entity) {
            return Ok(surface.clone());
        }
        let surface = self.read_surface(entity, dec)?.map(Arc::new);
        self.surfaces.insert(entity, surface.clone());
        Ok(surface)
    }

    fn triple(&self, entity: EntityId, factor: f64, dec: &mut Decider) -> Result<V3, Error> {
        Ok(self.source.coordinates64(entity, dec)?.map(|x| x * factor))
    }
    fn placement(
        &self,
        entity: EntityId,
        length: f64,
        dec: &mut Decider,
    ) -> Result<Option<Frame>, Error> {
        let (origin, axis, reference) = match self.source.geometry(entity, dec)? {
            Geometry::Axis2Placement3d(origin, axis, reference) => (origin, axis, reference),
            Geometry::Axis2Placement2d(origin, reference) => (origin, None, reference),
            _ => return Ok(None),
        };
        let axis = match axis {
            Some(axis) => self.triple(axis, 1.0, dec)?,
            None => [0.0, 0.0, 1.0],
        };
        let reference = reference
            .map(|reference| self.triple(reference, 1.0, dec))
            .transpose()?;
        Ok(frame(self.triple(origin, length, dec)?, axis, reference))
    }
    /// A `VECTOR`: its direction times its magnitude.
    fn vector(
        &self,
        entity: EntityId,
        length: f64,
        dec: &mut Decider,
    ) -> Result<Option<V3>, Error> {
        let Geometry::Vector(direction, magnitude) = self.source.geometry(entity, dec)? else {
            return Ok(None);
        };
        let magnitude = magnitude.to_f64_nearest() * length;
        Ok(unit(self.triple(direction, 1.0, dec)?)
            .filter(|_| magnitude > 0.0 && magnitude.is_finite())
            .map(|direction| scale(direction, magnitude)))
    }

    fn read_curve(
        &self,
        mut entity: EntityId,
        [length, angle]: [f64; 2],
        dec: &mut Decider,
    ) -> Result<Option<PlainCurve>, Error> {
        let mut curve = None;
        let (mut trimmed, mut trim) = (false, None);
        for _ in 0..32 {
            match self.source.geometry(entity, dec)? {
                Geometry::Curve(SourceCurve::SurfaceCurve(parent, ..)) => entity = parent,
                // The native charts keep the parameters of the curve inside.
                Geometry::Curve(SourceCurve::Trimmed(parent, ends, ..)) => {
                    if let [Some(low), Some(high)] = ends.each_ref().map(|end| {
                        end.iter().find_map(|select| match select {
                            TrimSelect::Parameter(value) => Some(value.to_f64_nearest()),
                            TrimSelect::Point(_) => None,
                        })
                    }) && low < high
                    {
                        trim = Some([low, high]);
                    }
                    trimmed = true;
                    entity = parent;
                }
                Geometry::Curve(found) => {
                    curve = Some(found);
                    break;
                }
                _ => return Ok(None),
            }
        }
        let conic = |placement: EntityId, a: &Rational, b: &Rational, dec: &mut Decider| {
            let (a, b) = (a.to_f64_nearest() * length, b.to_f64_nearest() * length);
            Ok::<_, Error>(
                self.placement(placement, length, dec)?
                    .filter(|_| a > 0.0 && b > 0.0)
                    .map(|frame| {
                        (
                            norm(frame.origin) + a.max(b),
                            [frame.origin, scale(frame.x, a), scale(frame.y, b)],
                        )
                    }),
            )
        };
        let (size, form) = match curve {
            Some(SourceCurve::Line(origin, vector)) => {
                let Some(direction) = self.vector(vector, length, dec)? else {
                    return Ok(None);
                };
                let origin = self.triple(origin, length, dec)?;
                (norm(origin), CurveForm::Line(origin, direction))
            }
            Some(SourceCurve::Circle(placement, radius)) => {
                match conic(placement, &radius, &radius, dec)? {
                    Some((size, [centre, a, b])) => (size, CurveForm::Ellipse(centre, a, b)),
                    None => return Ok(None),
                }
            }
            Some(SourceCurve::Ellipse(placement, a, b)) => match conic(placement, &a, &b, dec)? {
                Some((size, [centre, a, b])) => (size, CurveForm::Ellipse(centre, a, b)),
                None => return Ok(None),
            },
            Some(SourceCurve::Hyperbola(placement, a, b)) => match conic(placement, &a, &b, dec)? {
                Some((size, [centre, a, b])) => (size, CurveForm::Hyperbola(centre, a, b)),
                None => return Ok(None),
            },
            Some(SourceCurve::BSpline(spline)) => {
                let SplineCurve {
                    degree,
                    controls,
                    weights,
                    knots,
                    ..
                } = *spline;
                let Some(knots) = Knots::read(degree, &knots, controls.len()) else {
                    return Ok(None);
                };
                let weights = weights.as_deref();
                let Some((size, controls)) = self.controls(&controls, weights, length, dec)? else {
                    return Ok(None);
                };
                (size, CurveForm::Spline(knots, controls))
            }
            _ => return Ok(None),
        };
        Ok(Some(PlainCurve {
            form,
            angle,
            size,
            trimmed,
            trim,
            starts: OnceLock::new(),
        }))
    }

    /// Controls times their weights, and how far out they reach.
    fn controls(
        &self,
        points: &[EntityId],
        weights: Option<&[Rational]>,
        length: f64,
        dec: &mut Decider,
    ) -> Result<Option<Controls>, Error> {
        if weights.is_some_and(|weights| weights.len() != points.len()) {
            return Ok(None);
        }
        let mut size: f64 = 0.0;
        let mut controls = Vec::with_capacity(points.len());
        for (index, &point) in points.iter().enumerate() {
            let [x, y, z] = self.triple(point, length, dec)?;
            let weight = weights.map_or(1.0, |weights| weights[index].to_f64_nearest());
            if weight <= 0.0 || !weight.is_finite() {
                return Ok(None);
            }
            size = size.max(norm([x, y, z]));
            controls.push([x * weight, y * weight, z * weight, weight]);
        }
        Ok(size.is_finite().then_some((size, controls)))
    }

    fn read_surface(
        &self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<PlainSurface>, Error> {
        let Geometry::Surface(surface) = self.source.geometry(entity, dec)? else {
            return Ok(None);
        };
        let length = self.length;
        let elementary = match &surface {
            SourceSurface::Plane(placement)
            | SourceSurface::Cylinder(placement, _)
            | SourceSurface::Cone(placement, ..)
            | SourceSurface::Sphere(placement, _)
            | SourceSurface::Torus(placement, ..) => self.placement(*placement, length, dec)?,
            _ => None,
        };
        let mm = |value: &Rational| value.to_f64_nearest() * length;
        let (size, form) = match (&surface, elementary) {
            (SourceSurface::Plane(_), Some(frame)) => {
                (norm(frame.origin), SurfaceForm::Plane(frame))
            }
            (SourceSurface::Cylinder(_, radius), Some(frame)) => (
                norm(frame.origin) + mm(radius),
                SurfaceForm::Cylinder(frame, mm(radius)),
            ),
            (SourceSurface::Cone(_, radius, angle), Some(frame)) => {
                let slope = libm::tan(angle.to_f64_nearest() * self.angle);
                if !slope.is_finite() || slope == 0.0 {
                    return Ok(None);
                }
                (
                    norm(frame.origin) + mm(radius),
                    SurfaceForm::Cone(frame, mm(radius), slope),
                )
            }
            (SourceSurface::Sphere(_, radius), Some(frame)) => (
                norm(frame.origin) + mm(radius),
                SurfaceForm::Sphere(frame, mm(radius)),
            ),
            (SourceSurface::Torus(_, major, minor), Some(frame)) => (
                norm(frame.origin) + mm(major) + mm(minor),
                SurfaceForm::Torus(frame, mm(major), mm(minor)),
            ),
            (SourceSurface::Extrusion(curve, vector), _) => {
                let Some(curve) = self.read_curve(*curve, [length, self.angle], dec)? else {
                    return Ok(None);
                };
                // The native charts take v in the file's lengths along the
                // direction, whatever the vector's own size.
                let Some(direction) = self.vector(*vector, 1.0, dec)?.and_then(unit) else {
                    return Ok(None);
                };
                let direction = scale(direction, length);
                (
                    curve.size,
                    SurfaceForm::Extrusion(Arc::new(curve), direction),
                )
            }
            (SourceSurface::Revolution(curve, axis), _) => {
                let Some(curve) = self.read_curve(*curve, [length, self.angle], dec)? else {
                    return Ok(None);
                };
                let Geometry::Axis1Placement(origin, axis) = self.source.geometry(*axis, dec)?
                else {
                    return Ok(None);
                };
                let axis = match axis {
                    Some(axis) => self.triple(axis, 1.0, dec)?,
                    None => [0.0, 0.0, 1.0],
                };
                let Some(axis) = unit(axis) else {
                    return Ok(None);
                };
                let origin = self.triple(origin, length, dec)?;
                (
                    curve.size + norm(origin),
                    SurfaceForm::Revolution(Arc::new(curve), origin, axis),
                )
            }
            (SourceSurface::BSpline(spline), _) => {
                let SplineSurface {
                    degree,
                    controls,
                    weights,
                    knots,
                    ..
                } = spline.as_ref();
                let count = [controls.len(), controls.first().map_or(0, Vec::len)];
                if controls.iter().any(|row| row.len() != count[1]) {
                    return Ok(None);
                }
                let (Some(u), Some(v)) = (
                    Knots::read(degree[0], &knots[0], count[0]),
                    Knots::read(degree[1], &knots[1], count[1]),
                ) else {
                    return Ok(None);
                };
                let weights = weights.as_ref().map(|weights| weights.concat());
                let Some((size, controls)) =
                    self.controls(&controls.concat(), weights.as_deref(), length, dec)?
                else {
                    return Ok(None);
                };
                (size, SurfaceForm::Spline([u, v], controls))
            }
            _ => return Ok(None),
        };
        Ok(size
            .is_finite()
            .then(|| PlainSurface::new(form, self.angle, length, size)))
    }
}

#[cfg(test)]
mod tests {
    use super::super::native::{NativeCurve, NativeSurface};
    use super::*;

    /// Every form this reader has, on tilted placements and in inches and
    /// degrees, so that a parameter in the wrong unit shows. One placement
    /// leaves its reference direction out and has a long x for its axis.
    const SOURCE: &str = "ISO-10303-21;
HEADER;FILE_DESCRIPTION((''),'2;1');FILE_NAME('','',(''),(''),'','','');FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(1.,-2.,0.5));
#2=DIRECTION('',(1.,2.,3.));
#3=DIRECTION('',(1.,0.,0.2));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=VECTOR('',#2,1.5);
#6=AXIS1_PLACEMENT('',#1,#2);
#7=AXIS2_PLACEMENT_3D('',#1,#10,$);
#10=DIRECTION('',(-0.0393700787402,0.,0.));
#8=DIRECTION('',(0.,1.,0.));
#9=AXIS2_PLACEMENT_3D('',#11,#8,#3);
#11=CARTESIAN_POINT('',(4.,0.,0.));
#12=CARTESIAN_POINT('',(5.,1.,1.E-1));
#13=CARTESIAN_POINT('',(6.,-1.,2.));
#14=CARTESIAN_POINT('',(8.,0.5,3.));
#15=CARTESIAN_POINT('',(9.,0.,4.));
#16=AXIS1_PLACEMENT('',#19,#17);
#17=DIRECTION('',(0.,0.,1.));
#19=CARTESIAN_POINT('',(0.,0.,0.));
#21=CARTESIAN_POINT('',(4.,3.,1.));
#22=CARTESIAN_POINT('',(5.,3.,2.));
#23=CARTESIAN_POINT('',(6.,4.,2.));
#24=CARTESIAN_POINT('',(8.,3.,4.));
#25=CARTESIAN_POINT('',(9.,3.,4.));
#30=LINE('',#1,#5);
#31=CIRCLE('',#4,2.5);
#32=ELLIPSE('',#7,2.5,1.);
#33=HYPERBOLA('',#4,1.,2.);
#34=B_SPLINE_CURVE_WITH_KNOTS('',2,(#11,#12,#13,#14,#15),.UNSPECIFIED.,.F.,.F.,(3,1,1,3),(0.,1.,2.5,3.),.UNSPECIFIED.);
#35=(BOUNDED_CURVE()B_SPLINE_CURVE(3,(#11,#12,#13,#14,#15),.UNSPECIFIED.,.F.,.F.)B_SPLINE_CURVE_WITH_KNOTS((4,1,4),(-1.,1.,2.),.UNSPECIFIED.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,2.,1.,0.5,1.))REPRESENTATION_ITEM(''));
#36=CIRCLE('',#9,1.);
#37=TRIMMED_CURVE('',#36,(PARAMETER_VALUE(10.)),(PARAMETER_VALUE(120.)),.T.,.PARAMETER.);
#40=PLANE('',#4);
#41=CYLINDRICAL_SURFACE('',#4,2.);
#42=CONICAL_SURFACE('',#4,2.,25.);
#43=SPHERICAL_SURFACE('',#4,2.);
#44=TOROIDAL_SURFACE('',#4,3.,1.);
#45=SURFACE_OF_LINEAR_EXTRUSION('',#34,#5);
#46=SURFACE_OF_REVOLUTION('',#37,#16);
#47=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#11,#21),(#12,#22),(#13,#23),(#14,#24),(#15,#25)),.UNSPECIFIED.,.F.,.F.,.F.,(3,1,1,3),(2,2),(0.,1.,2.5,3.),(0.,1.),.UNSPECIFIED.);
#48=SURFACE_OF_REVOLUTION('',#35,#6);
ENDSEC;
END-ISO-10303-21;
";

    /// The points are where the native charts put the same parameters, in the
    /// same chart, and a point set off the carrier finds its way back.
    #[test]
    fn plain_carriers_agree_with_the_native_charts() {
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(SOURCE.as_bytes(), &mut dec).unwrap();
        let inch = Rational::parse("25.4").unwrap();
        let angles = AngleUnit::Degrees;
        let mut reader = PlainReader::new(&parsed, &inch, &angles);
        let mut meter = Meter::default();
        for entity in 30..=37 {
            let plain = reader.curve(entity, &mut dec).unwrap().unwrap();
            let native =
                NativeCurve::from_source(&parsed, entity, &inch, angles.clone(), &mut dec).unwrap();
            let [low, high] = match entity {
                30 | 33 => [-1.0, 1.5],
                _ => plain.limits().unwrap_or([0.0, 360.0]),
            };
            for step in 0..=12 {
                let t = low + (high - low) * f64::from(step) / 12.0;
                let location = native.location(t).unwrap();
                let (point, _) = plain.point(t, &mut meter);
                let there = native.sample(location, &mut dec).unwrap().point_mm;
                assert!(norm(sub(point, there)) < 1e-10, "#{entity} at {t}");
                assert_eq!(plain.chart(t), location.chart, "#{entity} at {t}");
                let back = plain.project(point, &mut meter);
                assert!(norm(sub(plain.point(back, &mut meter).0, point)) < 1e-10);
            }
        }
        for entity in 40..=48 {
            let plain = reader.surface(entity, &mut dec).unwrap().unwrap();
            let native =
                NativeSurface::from_source(&parsed, entity, &inch, angles.clone(), &mut dec)
                    .unwrap();
            assert_eq!(plain.periods(), native.periods(), "#{entity}");
            let ranges = match entity {
                40 => [[-2.0, 3.0]; 2],
                41 | 42 => [[0.0, 350.0], [-1.0, 3.0]],
                43 => [[0.0, 350.0], [-80.0, 80.0]],
                44 => [[0.0, 350.0]; 2],
                _ => [plain.limits()[0], plain.limits()[1]].map(|r| r.unwrap_or([-1.0, 200.0])),
            };
            for step in 0..=48 {
                let [u, v] = [step % 7, step / 7].map(|i| f64::from(i) / 6.0);
                let uv = [
                    ranges[0][0] + (ranges[0][1] - ranges[0][0]) * u,
                    ranges[1][0] + (ranges[1][1] - ranges[1][0]) * v,
                ];
                let location = native.location(uv).unwrap();
                let [point, along, over] = plain.evaluate(uv, &mut meter);
                let there = native.sample(location, &mut dec).unwrap().point_mm;
                assert!(norm(sub(point, there)) < 1e-10, "#{entity} at {uv:?}");
                assert_eq!(plain.chart(uv), location.chart, "#{entity} at {uv:?}");
                // Each derivative is the change over a small step.
                for (axis, slope) in [along, over].into_iter().enumerate() {
                    let mut beside = uv;
                    let step = if [u, v][axis] < 0.5 { 1e-6 } else { -1e-6 };
                    beside[axis] += step;
                    let change = scale(sub(plain.point(beside, &mut meter).0, point), 1.0 / step);
                    assert!(norm(sub(change, slope)) < 1e-3 * (1.0 + norm(slope)));
                }
                let normal = unit(cross(along, over)).unwrap();
                for off in [0.0, 0.05] {
                    let target = add(point, scale(normal, off));
                    let found = plain.project(target, None, 0.0, &mut meter);
                    let gap = norm(sub(found.point, target));
                    assert!(
                        found.settled && gap <= off + 1e-9,
                        "#{entity} at {uv:?}: {gap}"
                    );
                }
            }
        }
    }
}
