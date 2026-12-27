//! Source curves and surfaces read straight into binary64.
//!
//! The plain pass of the tolerant admission (`admission::fit::plain`) asks a
//! carrier only for points and for the nearest point to a point, so this reads
//! the file's numbers as doubles and evaluates the textbook forms: placements
//! for the elementary carriers, and the basis functions of Piegl and Tiller,
//! "The NURBS Book", algorithms A2.1 to A2.3, for splines. Points are
//! projected as its section 6.1 does, by Newton's method, started on a spline in
//! each span that could hold a nearer point ([`boxes`]).
//!
//! Parameters are in the file's own units, as [`super::native`] states them,
//! so a location found here is a location there. A carrier this reader has no
//! form for is `None`, and the pass refuses the body.
//!
//! What a nested, trimmed or signed form means is [`rules`]' to say.
//!
//! Work is counted as a display sample's is: a sixty-fourth of a unit for a
//! binary64 step. A point is paid for before it is worked out ([`Meter`]).

use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

use catallax_numbers::{Decider, Rational, operation_work_left};

use super::Error;
use super::native::{control, mapped};
use crate::geometry_source::{
    AngleUnit, Curve as SourceCurve, EntityId, Geometry, KnotData, KnotReading, ParsedStep,
    RingPart, SplineCurve, SplineSurface, Surface as SourceSurface, readable_knots, rules,
};

mod boxes;
mod carry;
mod gap;
mod pieces;
use boxes::Boxes;
pub(super) use gap::{Place, Widest, widest};
pub(crate) use pieces::Piece;
use pieces::{Patch, Stretch};

type V3 = [f64; 3];
/// How far out a spline's controls reach, and each times its weight, with the
/// weight.
type Controls = (f64, Vec<[f64; 4]>);

/// The highest spline degree this reader evaluates: OpenCASCADE's
/// `Geom_BSplineCurve::MaxDegree`, so what it writes is read.
const DEGREE: usize = 25;
const NEWTON_STEPS: usize = 16;
/// The step that shows an offset's slope, as a share of its parameter's width.
const SLOPE_STEP: f64 = 1e-6;
/// Searches started where the samples of a carrier come nearest.
const SEARCHES: usize = 6;
/// How near two sides of a carrier are where it closes, in millimetres.
const NEAR_MM: f64 = super::native::CLOSES_MM;
/// This near the axis of a surface any angle places the same point, in
/// millimetres: the tolerance a body starts with.
const AXIS_MM: f64 = 1e-7;
/// A distance this small from a seeded search is the nearest there is, in
/// millimetres. A wider one may be another pass of the carrier.
const SURE_MM: f64 = 1e-6;

/// Binary64 steps taken and not yet charged.
///
/// A point of a form that holds others can cost any number of steps: each
/// offset around a surface asks for three points of it. So its price is known
/// before it is worked out, and one the allowance does not hold is not worked
/// out ([`Self::take`]). The price stays counted, and the next charge refuses.
#[derive(Default)]
pub(super) struct Meter(u64);
impl Meter {
    fn add(&mut self, steps: usize) {
        self.0 = self.0.saturating_add(steps as u64);
    }
    /// Counts a price, and says whether the allowance holds it.
    fn take(&mut self, price: u64) -> bool {
        self.0 = self.0.saturating_add(price);
        operation_work_left().is_none_or(|left| self.0 / 64 <= left)
    }
    /// Charges the whole units and keeps the rest.
    pub(super) fn charge(&mut self, dec: &mut Decider) -> Result<(), Error> {
        let units = self.0 / 64;
        self.0 %= 64;
        dec.charge_work(units)?;
        Ok(())
    }
}
/// What stands for a point that was not paid for. The charge after it refuses.
const UNPAID: V3 = [f64::NAN; 3];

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
    /// The knots as the exact reader takes them, whatever encoding the file
    /// uses, and the control points they keep.
    fn read(
        degree: usize,
        data: &KnotData,
        count: usize,
        dec: &mut Decider,
    ) -> Result<Option<(Self, Vec<usize>)>, Error> {
        let KnotReading { knots, kept } = match readable_knots(data, degree, count, dec) {
            Ok(read) if degree <= DEGREE => read,
            Err(error) => match mapped(error) {
                error if control(&error) => return Err(error),
                _ => return Ok(None),
            },
            Ok(_) => return Ok(None),
        };
        Ok(Self::full(degree, &knots, kept.len()).map(|knots| (knots, kept)))
    }
    /// A full knot vector, each knot as often as it is repeated.
    fn full(degree: usize, knots: &[Rational], count: usize) -> Option<Self> {
        let knots: Vec<f64> = knots.iter().map(Rational::to_f64_nearest).collect();
        if degree > DEGREE
            || knots.len() != count + degree + 1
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
    /// Parameters to start a search from, in every span.
    fn starts(&self) -> Vec<f64> {
        let mut starts = vec![self.domain()[0]];
        starts.extend((0..self.spans.len()).flat_map(|span| self.spread(span)));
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
    /// Vertex, and what the square of the parameter and the parameter add.
    Parabola(V3, V3, V3),
    /// Controls times their weight, and the weight.
    Spline(Knots, Vec<[f64; 4]>),
    /// A copy of another curve, moved.
    Moved(Box<PlainCurve>, Motion),
    /// Every point of another curve set off square to it and to a direction.
    Offset(Box<PlainCurve>, V3, f64),
    /// The segments of a composite, each on its stretch of the whole.
    Pieces(Vec<(PlainCurve, Stretch)>),
}

/// A `CARTESIAN_TRANSFORMATION_OPERATOR_3D`: a point goes to the origin and the
/// scale times the point along the axes ([`rules::moved_axes`]), which may
/// mirror.
#[derive(Clone, Copy, Debug)]
struct Motion {
    frame: Frame,
    size: f64,
}
impl Motion {
    fn point(&self, p: V3) -> V3 {
        add(self.frame.origin, self.direction(p))
    }
    fn direction(&self, d: V3) -> V3 {
        scale(self.frame.direction(d[0], d[1], d[2]), self.size)
    }
    fn back(&self, p: V3) -> V3 {
        scale(self.frame.local(p), 1.0 / self.size)
    }
}

/// A curve in space.
#[derive(Debug)]
pub(super) struct PlainCurve {
    form: CurveForm,
    /// Radians for one of the file's angles.
    angle: f64,
    size: f64,
    /// The part of a curve that repeats which a trim leaves of it, low end
    /// first. It may go past a whole turn from zero.
    run: Option<[f64; 2]>,
    /// Whether it runs against its parameter.
    back: bool,
    /// The steps a point costs, with those of the curves inside.
    price: u64,
    starts: OnceLock<Vec<(f64, V3)>>,
    boxes: OnceLock<Boxes<f64>>,
}
impl PlainCurve {
    fn new(form: CurveForm, angle: f64, size: f64) -> Self {
        let mut curve = Self {
            back: match &form {
                CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.back,
                _ => false,
            },
            form,
            angle,
            size,
            run: None,
            price: 0,
            starts: OnceLock::new(),
            boxes: OnceLock::new(),
        };
        let inside = match &curve.form {
            CurveForm::Moved(curve, _) => curve.price,
            CurveForm::Offset(curve, ..) => curve.price.saturating_mul(3),
            CurveForm::Pieces(parts) => parts
                .iter()
                .map(|(curve, _)| curve.price)
                .max()
                .unwrap_or(0),
            _ => 0,
        };
        curve.price = inside.saturating_add(curve.steps() as u64);
        curve
    }
    pub(super) fn line(origin: V3, direction: V3) -> Option<Self> {
        (dot(direction, direction) > 0.0 && norm(direction).is_finite())
            .then(|| Self::new(CurveForm::Line(origin, direction), 1.0, norm(origin)))
    }
    /// A curve that was recognised, and is no longer an entity of a file.
    pub(super) fn recognized(curve: &crate::Curve) -> Option<Self> {
        let triple = |v: &crate::Vec3| v.each_ref().map(Rational::to_f64_nearest);
        let conic = |placement: &crate::Placement, a: &Rational, b: &Rational| {
            let (a, b) = (a.to_f64_nearest(), b.to_f64_nearest());
            let origin = triple(&placement.origin);
            let frame = frame(
                origin,
                triple(&placement.axis),
                Some(triple(&placement.ref_dir)),
            )?;
            let size = norm(origin) + a.abs().max(b.abs());
            Some((size, [origin, scale(frame.x, a), scale(frame.y, b)]))
        };
        let (size, form) = match curve {
            crate::Curve::Line(origin, direction) => {
                return Self::line(triple(origin), triple(direction));
            }
            crate::Curve::Circle(placement, radius) => {
                let (size, [centre, a, b]) = conic(placement, radius, radius)?;
                (size, CurveForm::Ellipse(centre, a, b))
            }
            crate::Curve::Ellipse(placement, a, b) => {
                let (size, [centre, a, b]) = conic(placement, a, b)?;
                (size, CurveForm::Ellipse(centre, a, b))
            }
            crate::Curve::Hyperbola(placement, a, b) => {
                let (size, [centre, a, b]) = conic(placement, a, b)?;
                (size, CurveForm::Hyperbola(centre, a, b))
            }
            crate::Curve::BSpline(spline) => {
                let spline = &spline.geometry;
                let points = spline.controls();
                let knots = Knots::full(spline.degree(), spline.knots(), points.len())?;
                let mut size: f64 = 0.0;
                let controls = std::iter::zip(points, spline.weights())
                    .map(|(point, weight)| {
                        let ([x, y, z], weight) = (triple(point), weight.to_f64_nearest());
                        size = size.max(norm([x, y, z]));
                        [x * weight, y * weight, z * weight, weight]
                    })
                    .collect();
                (size, CurveForm::Spline(knots, controls))
            }
            crate::Curve::Retained(_) => return None,
        };
        Some(Self::new(form, 1.0, size))
    }
    /// The curve as an edge has it, whose vertices say where it ends.
    fn whole(mut self) -> Self {
        self.run = None;
        self.form = match self.form {
            CurveForm::Moved(curve, motion) => CurveForm::Moved(Box::new(curve.whole()), motion),
            CurveForm::Offset(curve, reference, distance) => {
                CurveForm::Offset(Box::new(curve.whole()), reference, distance)
            }
            form => form,
        };
        self
    }
    fn steps(&self) -> usize {
        match &self.form {
            CurveForm::Line(..) => 8,
            CurveForm::Ellipse(..) | CurveForm::Hyperbola(..) => 64,
            CurveForm::Parabola(..) => 16,
            CurveForm::Spline(knots, _) => knots.steps() + 16 * (knots.degree + 1),
            // [`Self::new`] adds the price of what is inside.
            CurveForm::Moved(..) => 32,
            CurveForm::Offset(..) | CurveForm::Pieces(_) => 48,
        }
    }
    /// Whether it runs against its parameter.
    pub(super) fn runs_back(&self) -> bool {
        self.back
    }
    /// A whole turn, unless a trim leaves less of it.
    pub(super) fn period(&self) -> Option<f64> {
        self.turn().filter(|_| self.arc().is_none())
    }
    /// A whole turn of the curve a trim is of.
    fn turn(&self) -> Option<f64> {
        match &self.form {
            CurveForm::Ellipse(..) => Some(std::f64::consts::TAU / self.angle),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.turn(),
            _ => None,
        }
    }
    fn limits(&self) -> Option<[f64; 2]> {
        self.run.or_else(|| match &self.form {
            CurveForm::Spline(knots, _) => Some(knots.domain()),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.limits(),
            CurveForm::Pieces(parts) => parts.last().map(|(_, on)| [0.0, on.whole[1]]),
            _ => None,
        })
    }
    /// Whether it is a straight line or a circle, which its parameter runs at
    /// an even pace.
    pub(super) fn is_even(&self) -> bool {
        match &self.form {
            CurveForm::Line(..) => true,
            CurveForm::Ellipse(_, a, b) => {
                (norm(*a) - norm(*b)).abs() <= 1e-12 * (norm(*a) + norm(*b))
            }
            _ => false,
        }
    }
    /// The half of a closed profile that sweeps the whole of its surface, where
    /// the profile is its own mirror image across the axis. It then has every
    /// point twice, with the normal out of one half and into the other. The half
    /// that rises along the axis is the one other readers take
    /// (OpenCASCADE, `StepToGeom::MakeSurfaceOfRevolution`): its normal looks
    /// away from the axis.
    fn half_about(&self, origin: V3, axis: V3, meter: &mut Meter) -> Option<[f64; 2]> {
        const LOOKS: u32 = 64;
        let turn = self.period()?;
        // The height along the axis, and the distance from it.
        let mut at = |t: f64| {
            let offset = sub(self.evaluate(t, meter)[0], origin);
            let height = dot(offset, axis);
            [height, norm(sub(offset, scale(axis, height)))]
        };
        let share = |k: u32| turn * f64::from(k) / f64::from(LOOKS);
        let lowest = (0..LOOKS)
            .map(|k| (at(share(k))[0], share(k)))
            .min_by(|a, b| a.0.total_cmp(&b.0))?;
        let (mut low, mut high) = (lowest.1 - share(1), lowest.1 + share(1));
        for _ in 0..60 {
            let [p, q] = [low + (high - low) / 3.0, high - (high - low) / 3.0];
            if at(p)[0] <= at(q)[0] {
                high = q;
            } else {
                low = p;
            }
        }
        // A least height is found to half the digits. Where the profile
        // mirrors, the places as high on either side of it say it to all of them.
        let mut foot = (low + high) * 0.5;
        for _ in 0..4 {
            let step = turn / 4.0;
            let ([before, _], [after, _]) = (at(foot - step), at(foot + step));
            let [near, far] = [at(foot + step * 0.999)[0], at(foot + step * 1.001)[0]];
            let slope = (far - near) / (step * 0.002);
            let move_by = (before - after) / (2.0 * slope);
            if !move_by.is_finite() || move_by.abs() > share(1) {
                return None;
            }
            foot += move_by;
        }
        let mirrored = (1..LOOKS / 2).all(|k| {
            let ([low, near], [high, far]) = (at(foot - share(k)), at(foot + share(k)));
            let slack = SURE_MM.max(1e-12 * self.size);
            (low - high).abs() <= slack && (near - far).abs() <= slack
        });
        mirrored.then(|| {
            // On the turn whose middle is nearest the curve's own start.
            let foot = foot - turn * ((foot + turn / 4.0) / turn).round();
            [foot, foot + turn / 2.0]
        })
    }
    /// The part a trim leaves of a circle or an ellipse, however held.
    fn arc(&self) -> Option<[f64; 2]> {
        self.run.or_else(|| match &self.form {
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.arc(),
            _ => None,
        })
    }
    /// Whether a curve with limits ends where it starts.
    fn closes(&self, meter: &mut Meter) -> bool {
        self.limits().is_some_and(|ends| {
            let [low, high] = ends.map(|end| self.evaluate(end, meter)[0]);
            norm(sub(low, high)) <= NEAR_MM
        })
    }
    /// The span `t` lies in, counted as the native charts are.
    pub(super) fn chart(&self, t: f64) -> usize {
        match &self.form {
            CurveForm::Spline(knots, _) => knots.place(rules::over_the_start(knots.domain(), t)),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.chart(t),
            CurveForm::Pieces(parts) => pieces::piece_chart(parts, pieces::inside(parts, t)),
            _ => 0,
        }
    }
    /// The point and derivative at `t`, once paid for.
    fn evaluate(&self, t: f64, meter: &mut Meter) -> [V3; 2] {
        if meter.take(self.price) {
            self.value(t)
        } else {
            [UNPAID; 2]
        }
    }
    /// Past an end, a curve that closes goes on from its start.
    fn value(&self, t: f64) -> [V3; 2] {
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
            CurveForm::Parabola(vertex, square, linear) => [
                std::array::from_fn(|i| vertex[i] + t * (t * square[i] + linear[i])),
                std::array::from_fn(|i| 2.0 * t * square[i] + linear[i]),
            ],
            CurveForm::Moved(curve, motion) => {
                let [point, slope] = curve.value(t);
                [motion.point(point), motion.direction(slope)]
            }
            CurveForm::Pieces(parts) => {
                let t = pieces::inside(parts, t);
                let (curve, on) = &parts[pieces::part(parts, t)];
                let [point, slope] = curve.value(on.own(t));
                [point, scale(slope, on.slope())]
            }
            CurveForm::Offset(curve, reference, distance) => {
                let at = |t: f64| {
                    let [point, slope] = curve.value(t);
                    let aside = unit(cross(slope, *reference)).unwrap_or([0.0; 3]);
                    add(point, scale(aside, *distance))
                };
                let point = at(t);
                let limits = self.limits();
                let width = limits.map(|[low, high]| high - low).or(self.period());
                let step = SLOPE_STEP * width.unwrap_or(1.0);
                // An offset of this one is set off square to its slope, which a
                // difference to one side would turn by half a step.
                let fits = |t: f64| limits.is_none_or(|[low, high]| low <= t && t <= high);
                let slope = if fits(t - step) && fits(t + step) {
                    scale(sub(at(t + step), at(t - step)), 0.5 / step)
                } else {
                    let step = if fits(t + step) { step } else { -step };
                    let [near, far] = [at(t + step), at(t + 2.0 * step)];
                    std::array::from_fn(|i| {
                        (4.0 * near[i] - 3.0 * point[i] - far[i]) / (2.0 * step)
                    })
                };
                [point, slope]
            }
            CurveForm::Spline(knots, controls) => {
                let t = rules::over_the_start(knots.domain(), t);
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
            let starts = self
                .samples()
                .into_iter()
                .map(|t| (t, self.evaluate(t, meter)[0]))
                .collect();
            let _ = self.starts.set(starts);
        }
        self.starts.get().expect("starts were just set")
    }
    /// Parameters to start a search from.
    fn samples(&self) -> Vec<f64> {
        match &self.form {
            CurveForm::Spline(knots, _) => knots.starts(),
            CurveForm::Ellipse(..) => {
                let [low, high] = self
                    .run
                    .unwrap_or([0.0, std::f64::consts::TAU / self.angle]);
                (0..=16)
                    .map(|part| low + (high - low) * f64::from(part) / 16.0)
                    .collect()
            }
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.samples(),
            CurveForm::Pieces(parts) => parts
                .iter()
                .flat_map(|(_, on)| {
                    let [low, high] = on.whole;
                    (0..=8).map(move |part| low + (high - low) * f64::from(part) / 8.0)
                })
                .collect(),
            _ => vec![0.0],
        }
    }
    /// The parameter of the point nearest to `target`.
    pub(super) fn project(&self, target: V3, meter: &mut Meter) -> f64 {
        let relative = |centre: &V3, a: &V3, b: &V3| {
            let d = sub(target, *centre);
            // An axis of no length has nothing along it.
            [a, b].map(|axis| {
                let square = dot(*axis, *axis);
                if square > 0.0 {
                    dot(d, *axis) / square
                } else {
                    0.0
                }
            })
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
                (libm::atan2(y, x) / self.angle).rem_euclid(turn)
            }
            CurveForm::Hyperbola(centre, a, b) => libm::asinh(relative(centre, a, b)[1]),
            CurveForm::Parabola(vertex, square, linear) => relative(vertex, square, linear)[1],
            CurveForm::Moved(curve, motion) => curve.project(motion.back(target), meter),
            // A point of the offset is nearest to the point it was set off
            // from.
            CurveForm::Offset(curve, ..) => curve.project(target, meter),
            CurveForm::Pieces(parts) => pieces::nearest_piece(parts, target, meter),
            CurveForm::Spline(knots, controls) => {
                // An edge most often ends where its curve does.
                for end in knots.domain() {
                    if norm(sub(self.evaluate(end, meter)[0], target))
                        <= 4.0 * rounding(self.size + norm(target))
                    {
                        return end;
                    }
                }
                return self.search(target, knots, controls, meter);
            }
        };
        let start = self
            .run
            .map_or(start, |run| rules::on_run(run, start, self.turn()));
        if matches!(self.form, CurveForm::Moved(..)) {
            return start;
        }
        self.refine(target, start, meter).1
    }
    /// The nearest of what a spline's spans hold.
    fn search(&self, target: V3, knots: &Knots, controls: &[[f64; 4]], meter: &mut Meter) -> f64 {
        let boxes = self.boxes.get_or_init(|| {
            let spans = (0..knots.spans.len()).map(|span| controls[knots.window(span)].iter());
            Boxes::of(spans, meter)
        });
        let stop = 4.0 * rounding(self.size + norm(target));
        let mut best = (f64::INFINITY, knots.domain()[0]);
        for (near, span) in boxes.order(target, meter) {
            if near >= best.0 || best.0 <= stop {
                break;
            }
            let mut samples = Vec::new();
            if boxes.unread(span) {
                samples = knots
                    .spread(span)
                    .map(|t| (t, self.evaluate(t, meter)[0]))
                    .collect();
            }
            for start in boxes.starts(span, knots.each(), target, || samples, meter) {
                let found = self.refine(target, start, meter);
                if found.0 < best.0 {
                    best = found;
                }
            }
        }
        best.1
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
                    next = rules::held(next, [low, high]);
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
    /// The parameters of a finite edge from those of its ends
    /// ([`rules::edge_range`]). One vertex at both ends of a curve without
    /// limits, such as a line, is an edge of no length.
    pub(super) fn finite_range(
        &self,
        ends: [f64; 2],
        same_sense: bool,
        closed: bool,
        meter: &mut Meter,
    ) -> [f64; 2] {
        let extent = rules::Extent {
            turn: self.period(),
            limits: self.limits(),
        };
        let closes = || Ok::<_, std::convert::Infallible>(self.closes(meter));
        let Ok(range) = rules::edge_range(ends, same_sense != self.back, closed, &extent, closes);
        range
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
    /// The two radii, and which part of the ring.
    Torus(Frame, [f64; 2], RingPart),
    Extrusion(Arc<PlainCurve>, V3),
    /// The profile, a point of the axis and its unit direction.
    Revolution(Arc<PlainCurve>, V3, V3),
    Spline([Knots; 2], Vec<[f64; 4]>),
    /// A copy of another surface, moved.
    Moved(Box<PlainSurface>, Motion),
    /// Every point of another surface set off along its normal.
    Offset(Box<PlainSurface>, f64),
    /// The patches of a composite, each on its cell of the whole.
    Patches(Vec<Patch>),
}

/// Where a curve lies on a spline surface that has it for one of its sides:
/// one parameter keeps its limit, and the other is the curve's own, or runs
/// against it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Side {
    /// The parameter that runs along the curve.
    along: usize,
    /// The limit the other one keeps.
    at: f64,
    /// The limits of the curve.
    limits: [f64; 2],
    backwards: bool,
}
impl Side {
    /// The place of the curve's point at `t`, if the curve has one there.
    pub(super) fn uv(&self, t: f64) -> Option<[f64; 2]> {
        let [low, high] = self.limits;
        if !(low..=high).contains(&t) {
            return None;
        }
        let mut uv = [self.at; 2];
        uv[self.along] = if self.backwards { low + high - t } else { t };
        Some(uv)
    }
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
    /// Whether its normal is against that of its parameters.
    back: bool,
    /// The steps a point costs, with those of the carriers inside.
    price: u64,
    boxes: OnceLock<Boxes<[f64; 2]>>,
    closes: OnceLock<[bool; 2]>,
}
impl PlainSurface {
    /// A plane whose parameters are millimetres, for a face the file gives as
    /// a polygon.
    pub(super) fn plane(origin: V3, axis: V3, reference: V3) -> Option<Self> {
        let frame = frame(origin, axis, Some(reference))?;
        Some(Self::new(SurfaceForm::Plane(frame), 1.0, 1.0, norm(origin)))
    }
    fn new(form: SurfaceForm, angle: f64, length: f64, size: f64) -> Self {
        let mut surface = Self {
            back: match &form {
                SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, ..) => curve.back,
                SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.back,
                _ => false,
            },
            form,
            angle,
            length,
            size,
            price: 0,
            boxes: OnceLock::new(),
            closes: OnceLock::new(),
        };
        let inside = match &surface.form {
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, ..) => curve.price,
            SurfaceForm::Moved(surface, _) => surface.price,
            SurfaceForm::Offset(surface, _) => surface.price.saturating_mul(3),
            SurfaceForm::Patches(patches) => patches.iter().map(Patch::price).max().unwrap_or(0),
            _ => 0,
        };
        surface.price = inside.saturating_add(surface.steps() as u64);
        surface
    }
    /// Whether the surface's normal is against that of its parameters.
    pub(super) fn faces_back(&self) -> bool {
        self.back
    }
    /// How far a point of the surface is from the axis it turns about.
    fn arm(&self, point: V3) -> Option<f64> {
        let (origin, axis) = match &self.form {
            SurfaceForm::Cylinder(frame, _)
            | SurfaceForm::Cone(frame, ..)
            | SurfaceForm::Sphere(frame, _)
            | SurfaceForm::Torus(frame, ..) => (frame.origin, frame.z),
            SurfaceForm::Revolution(_, origin, axis) => (*origin, *axis),
            SurfaceForm::Moved(surface, motion) => {
                return Some(surface.arm(motion.back(point))? * motion.size.abs());
            }
            SurfaceForm::Offset(surface, _) => return surface.arm(point),
            _ => return None,
        };
        Some(norm(cross(sub(point, origin), axis)))
    }
    /// Whether a point of the surface is on the axis it turns about, where u
    /// is any angle.
    pub(super) fn on_axis(&self, point: V3) -> bool {
        self.arm(point).is_some_and(|arm| arm <= AXIS_MM)
    }
    /// How well a point tells u where the surface turns about an axis: what
    /// binary64 loses in the point, seen from the axis.
    pub(super) fn turn_width(&self, point: V3) -> Option<f64> {
        let arm = self.arm(point).filter(|arm| *arm > AXIS_MM)?;
        Some(4.0 * self.rounding(point) / (arm * self.angle))
    }
    /// Whether it is a ball.
    pub(super) fn is_ball(&self) -> bool {
        matches!(self.form, SurfaceForm::Sphere(..))
    }
    /// Whether it is a cylinder, a cone, a ball or a ring.
    pub(super) fn is_round(&self) -> bool {
        matches!(
            self.form,
            SurfaceForm::Cylinder(..)
                | SurfaceForm::Cone(..)
                | SurfaceForm::Sphere(..)
                | SurfaceForm::Torus(..)
        )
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
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.periods(),
            SurfaceForm::Plane(_) | SurfaceForm::Spline(..) | SurfaceForm::Patches(_) => [None; 2],
        }
    }
    /// A whole turn of each parameter that counts angles, also where the
    /// surface has only part of it.
    fn turns(&self) -> [Option<f64>; 2] {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => [curve.turn(), None],
            SurfaceForm::Revolution(curve, ..) => [self.periods()[0], curve.turn()],
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.turns(),
            _ => self.periods(),
        }
    }
    /// The part of its profile's turn a swept surface has.
    fn arc(&self) -> Option<[f64; 2]> {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, ..) => curve.arc(),
            _ => None,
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
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.limits(),
            SurfaceForm::Patches(patches) => {
                let [u, v] = patches.last().map_or([0.0; 2], Patch::end);
                [Some([0.0, u]), Some([0.0, v])]
            }
            _ => [None; 2],
        }
    }
    /// The parameters that have no period and end where they start: a closed
    /// spline names one point at both limits.
    pub(super) fn closes(&self, meter: &mut Meter) -> [bool; 2] {
        *self.closes.get_or_init(|| {
            let periods = self.periods();
            let limits = match &self.form {
                // The poles of a sphere are two points.
                SurfaceForm::Sphere(..) => [None; 2],
                SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => {
                    return surface.closes(meter);
                }
                _ => self.limits(),
            };
            std::array::from_fn(|axis| {
                let Some(ends) = limits[axis].filter(|_| periods[axis].is_none()) else {
                    return false;
                };
                let across = limits[1 - axis].unwrap_or([0.0, 1.0]);
                (0..=4).all(|part| {
                    let other = across[0] + (across[1] - across[0]) * f64::from(part) / 4.0;
                    let [a, b] = ends.map(|end| {
                        let mut uv = [other; 2];
                        uv[axis] = end;
                        self.evaluate(uv, meter)[0]
                    });
                    norm(sub(a, b)) <= NEAR_MM
                })
            })
        })
    }
    /// The side of this surface that `curve` is, control for control.
    ///
    /// Where the knots at a limit are repeated in full, the surface there is
    /// the spline of its first or last row of controls (Piegl and Tiller, "The
    /// NURBS Book", section 3.4). A curve with the same knots and the same
    /// controls is that side, point for point, and needs no search. A curve
    /// that is two of the sides says nothing of which one an edge means.
    #[allow(clippy::float_cmp)] // The same numbers, or no claim.
    #[allow(clippy::float_cmp)] // The same numbers of one file, not places near each other.
    pub(super) fn side(&self, curve: &PlainCurve, meter: &mut Meter) -> Option<Side> {
        let (SurfaceForm::Spline(knots, controls), CurveForm::Spline(own, row)) =
            (&self.form, &curve.form)
        else {
            return None;
        };
        if curve.run.is_some() {
            return None;
        }
        let limits = own.domain();
        let count = own.count;
        let mut found = None;
        for along in 0..2 {
            let (run, across) = (&knots[along], &knots[1 - along]);
            if run.degree != own.degree || run.count != count {
                continue;
            }
            meter.add(8 * count);
            let same = run.knots == own.knots;
            let mirrored = run.domain() == limits
                && std::iter::zip(&run.knots, own.knots.iter().rev())
                    .all(|(knot, other)| *knot == limits[0] + limits[1] - other);
            let ends = [
                (0, across.knots[0], across.knots[across.degree]),
                (
                    across.count - 1,
                    across.knots[across.count + across.degree],
                    across.knots[across.count],
                ),
            ];
            for (line, outer, at) in ends {
                if outer != at {
                    continue;
                }
                let control = |index: usize| {
                    &controls[if along == 0 {
                        index * across.count + line
                    } else {
                        line * count + index
                    }]
                };
                let sides = [
                    (false, same && (0..count).all(|i| *control(i) == row[i])),
                    (
                        true,
                        mirrored && (0..count).all(|i| *control(count - 1 - i) == row[i]),
                    ),
                ];
                for (backwards, holds) in sides {
                    if holds
                        && found
                            .replace(Side {
                                along,
                                at,
                                limits,
                                backwards,
                            })
                            .is_some()
                    {
                        return None;
                    }
                }
            }
        }
        found
    }
    /// The limits of a parameter where a whole trace lies on them.
    pub(super) fn on_seam(&self, axis: usize, trace: &[[f64; 2]]) -> Option<[f64; 2]> {
        let [low, high] = self.limits()[axis]?;
        let slack = 1e-9 * (high - low);
        trace
            .iter()
            .all(|uv| uv[axis] - low <= slack || high - uv[axis] <= slack)
            .then_some([low, high])
    }
    /// The patch a location lies in, counted as the native charts are.
    pub(super) fn chart(&self, uv: [f64; 2]) -> usize {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => curve.chart(uv[0]),
            SurfaceForm::Revolution(curve, ..) => curve.chart(uv[1]),
            SurfaceForm::Spline([u, v], _) => u.place(uv[0]) * v.spans.len() + v.place(uv[1]),
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.chart(uv),
            SurfaceForm::Patches(patches) => pieces::patch_chart(patches, uv),
            _ => 0,
        }
    }
    /// How many patches [`Self::chart`] counts.
    fn charts(&self) -> usize {
        const ALL: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
        match &self.form {
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, ..) => {
                curve.spans_within(ALL)[1]
            }
            SurfaceForm::Spline([u, v], _) => u.spans.len() * v.spans.len(),
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.charts(),
            SurfaceForm::Patches(patches) => patches.iter().map(|p| p.charts()).sum(),
            _ => 1,
        }
    }
    /// Equivalent parameters on the sheet of `reference`, or on the first. One
    /// that rounding left just past a limit is on it.
    pub(super) fn align(&self, mut uv: [f64; 2], reference: Option<[f64; 2]>) -> [f64; 2] {
        for (axis, limits) in self.limits().into_iter().enumerate() {
            if let Some([low, high]) = limits {
                let inside = rules::held(uv[axis], [low, high]);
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
            // [`Self::new`] adds the price of what is inside.
            SurfaceForm::Extrusion(..) => 8,
            SurfaceForm::Moved(..) | SurfaceForm::Offset(..) | SurfaceForm::Patches(_) => 64,
            SurfaceForm::Spline([u, v], _) => {
                u.steps() + v.steps() + 24 * (u.degree + 1) * (v.degree + 1) + 24
            }
            _ => 128,
        }
    }
    /// The point and both derivatives, once paid for.
    fn evaluate(&self, uv: [f64; 2], meter: &mut Meter) -> [V3; 3] {
        if meter.take(self.price) {
            self.value(uv)
        } else {
            [UNPAID; 3]
        }
    }
    fn value(&self, [u, v]: [f64; 2]) -> [V3; 3] {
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
            SurfaceForm::Torus(frame, [major, minor], _) => {
                let (up, out) = libm::sincos(v * angle);
                let (point, along, [cos, sin]) = turned(frame, major + minor * out, minor * up);
                let over = frame.direction(-up * cos, -up * sin, out);
                [point, along, scale(over, minor * angle)]
            }
            SurfaceForm::Moved(surface, motion) => {
                let [point, along, over] = surface.value([u, v]);
                [
                    motion.point(point),
                    motion.direction(along),
                    motion.direction(over),
                ]
            }
            SurfaceForm::Patches(patches) => pieces::patch_point(patches, [u, v]),
            SurfaceForm::Offset(surface, distance) => {
                let at = |uv: [f64; 2]| {
                    let [point, along, over] = surface.value(uv);
                    let normal = unit(cross(along, over)).unwrap_or([0.0; 3]);
                    add(point, scale(normal, *distance))
                };
                let point = at([u, v]);
                // Its slopes need the parent's curvature, which a small step
                // shows.
                let (limits, periods) = (self.limits(), self.periods());
                let [along, over] = std::array::from_fn(|axis| {
                    let mut beside = [u, v];
                    let width = limits[axis].map(|[low, high]| high - low).or(periods[axis]);
                    let mut step = SLOPE_STEP * width.unwrap_or(1.0);
                    if limits[axis].is_some_and(|[_, high]| beside[axis] + step > high) {
                        step = -step;
                    }
                    beside[axis] += step;
                    scale(sub(at(beside), point), 1.0 / step)
                });
                [point, along, over]
            }
            SurfaceForm::Extrusion(curve, direction) => {
                let [point, along] = curve.value(u);
                [add(point, scale(*direction, v)), along, *direction]
            }
            SurfaceForm::Revolution(curve, origin, axis) => {
                let [point, along] = curve.value(v);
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
                    rules::held(t, [low, high])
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
    /// A bound on what binary64 loses at a point of the surface.
    /// The point at the surface's own parameters.
    pub(super) fn point(&self, uv: [f64; 2], meter: &mut Meter) -> V3 {
        self.evaluate(uv, meter)[0]
    }

    /// Whether a straight line in its parameters, going the way `d`, is a
    /// straight line or a circle in space, run at an even pace: any line of a
    /// plane, and a line that holds one parameter of a cylinder, a cone, a
    /// sphere or a ring.
    pub(super) fn line_is_even(&self, d: [f64; 2]) -> bool {
        match &self.form {
            SurfaceForm::Plane(_) => true,
            SurfaceForm::Cylinder(..)
            | SurfaceForm::Cone(..)
            | SurfaceForm::Sphere(..)
            | SurfaceForm::Torus(..) => d.contains(&0.0),
            _ => false,
        }
    }

    pub(super) fn rounding(&self, point: V3) -> f64 {
        rounding(self.size + norm(point))
    }

    /// The nearest point to `target`. `seed` is where the point before it
    /// was found, which also chooses the sheet of a periodic parameter.
    /// A search from the seed is only a start: unless it ends on the point
    /// itself, another part of the surface may be nearer.
    pub(super) fn project(&self, target: V3, seed: Option<[f64; 2]>, meter: &mut Meter) -> Nearest {
        meter.add(if matches!(self.form, SurfaceForm::Plane(_)) {
            16
        } else {
            64
        });
        let turn = |y: f64, x: f64| libm::atan2(y, x) / self.angle;
        // A radius with a sign puts the point across the axis.
        let across = |radius: f64| {
            if radius < 0.0 {
                std::f64::consts::PI / self.angle
            } else {
                0.0
            }
        };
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
            SurfaceForm::Cylinder(frame, radius) => {
                let local = frame.local(target);
                [around(local).1 + across(*radius), local[2] / self.length]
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
            SurfaceForm::Sphere(frame, radius) => {
                let local = frame.local(target);
                let (out, u) = around(local);
                [u + across(*radius), turn(local[2] * radius.signum(), out)]
            }
            SurfaceForm::Torus(frame, [major, minor], part) => {
                let local = frame.local(target);
                let (out, u) = around(local);
                let gap = |out: f64| (libm::hypot(out - major, local[2]) - minor).abs();
                // A ring that crosses its axis has a second sheet there.
                let inner = match part {
                    RingPart::Whole => gap(-out) < gap(out),
                    RingPart::Outer => false,
                    RingPart::Inner => true,
                };
                if minor > major && inner {
                    [
                        u + std::f64::consts::PI / self.angle,
                        turn(local[2], -out - major),
                    ]
                } else {
                    [u, turn(local[2], out - major)]
                }
            }
            // Both keep the parameters of the surface inside, and a point of
            // an offset is nearest to the point it was set off from.
            SurfaceForm::Moved(surface, motion) => {
                let found = surface.project(motion.back(target), seed, meter);
                return Nearest {
                    point: motion.point(found.point),
                    ..found
                };
            }
            // The parent's own search leaves a width along it that does not
            // show in a distance, so the offset ends the search.
            SurfaceForm::Offset(surface, _) => {
                // The parent is an offset away wherever the edge is on this,
                // so a search from the seed says more here than there.
                if let Some(found) = self.beside(target, seed, meter).filter(sure) {
                    return found.1;
                }
                let found = surface.project(target, seed, meter);
                return self.refine(target, found.uv, meter).1;
            }
            SurfaceForm::Patches(patches) => {
                let start = pieces::nearest_patch(patches, target, meter);
                return self.refine(target, start, meter).1;
            }
            _ => return self.search(target, seed, meter),
        };
        let uv = self.align(uv, seed);
        Nearest {
            uv,
            point: self.evaluate(uv, meter)[0],
            settled: true,
        }
    }

    /// What a search from the seed finds.
    fn beside(
        &self,
        target: V3,
        seed: Option<[f64; 2]>,
        meter: &mut Meter,
    ) -> Option<(f64, Nearest)> {
        seed.map(|seed| self.refine(target, seed, meter))
    }
    fn search(&self, target: V3, seed: Option<[f64; 2]>, meter: &mut Meter) -> Nearest {
        let mut best = self.beside(target, seed, meter);
        if let Some(found) = best.filter(sure) {
            return found.1;
        }
        // One for each sheet of the surface, so that none hides another.
        let sheets: Vec<Sheet<[f64; 2]>> = match &self.form {
            // One parameter follows from the other: only the profile's is
            // searched.
            SurfaceForm::Extrusion(curve, direction) => {
                let row: Vec<_> = curve
                    .starts(meter)
                    .iter()
                    .map(|(u, point)| {
                        let d = sub(target, *point);
                        let v = dot(d, *direction) / dot(*direction, *direction);
                        (norm(sub(d, scale(*direction, v))), [*u, v])
                    })
                    .collect();
                vec![(row.len(), row)]
            }
            SurfaceForm::Revolution(curve, origin, axis) => {
                let split = |p: V3| {
                    let d = sub(p, *origin);
                    let up = dot(d, *axis);
                    (up, sub(d, scale(*axis, up)))
                };
                let (up, out) = split(target);
                let samples = curve.starts(meter);
                [(0.0, 1.0), (std::f64::consts::PI, -1.0)]
                    .into_iter()
                    .map(|(turned, side)| {
                        let row: Vec<_> = samples
                            .iter()
                            .map(|(v, point)| {
                                let (there, arm) = split(*point);
                                let u = libm::atan2(dot(*axis, cross(arm, out)), dot(arm, out));
                                let gap = libm::hypot(up - there, norm(out) - side * norm(arm));
                                (gap, [(u + turned) / self.angle, *v])
                            })
                            .collect();
                        (row.len(), row)
                    })
                    .collect()
            }
            SurfaceForm::Spline(knots, controls) => {
                return self.search_patches(target, seed, best, knots, controls, meter);
            }
            _ => unreachable!("the other forms are solved or hold one of these"),
        };
        meter.add(24 * sheets.iter().map(|(_, sheet)| sheet.len()).sum::<usize>());
        for start in nearest_starts(&sheets, 3) {
            let found = self.refine(target, self.align(start, seed), meter);
            if nearer(&found, best.as_ref()) {
                best = Some(found);
            }
        }
        best.expect("a surface has starts").1
    }
    /// The nearest of what a spline's patches hold, and of `best`.
    fn search_patches(
        &self,
        target: V3,
        seed: Option<[f64; 2]>,
        mut best: Option<(f64, Nearest)>,
        [u, v]: &[Knots; 2],
        controls: &[[f64; 4]],
        meter: &mut Meter,
    ) -> Nearest {
        let across = v.spans.len();
        let boxes = self.boxes.get_or_init(|| {
            let patches = (0..u.spans.len() * across).map(|patch| {
                let columns = v.window(patch % across);
                u.window(patch / across)
                    .flat_map(move |row| columns.clone().map(move |column| row * v.count + column))
                    .map(|index| &controls[index])
            });
            Boxes::of(patches, meter)
        });
        let stop = 4.0 * self.rounding(target);
        for (near, patch) in boxes.order(target, meter) {
            if let Some((gap, held)) = &best
                && (near >= *gap || held.settled && *gap <= stop)
            {
                break;
            }
            let mut samples = Vec::new();
            if boxes.unread(patch) {
                for u in u.spread(patch / across) {
                    for v in v.spread(patch % across) {
                        samples.push(([u, v], self.evaluate([u, v], meter)[0]));
                    }
                }
            }
            for start in boxes.starts(patch, v.each(), target, || samples, meter) {
                let found = self.refine(target, self.align(start, seed), meter);
                if nearer(&found, best.as_ref()) {
                    best = Some(found);
                }
            }
        }
        best.expect("a spline has patches").1
    }
    /// Damped Gauss-Newton inside the surface's limits: the distance reached
    /// and the point there.
    fn refine(&self, target: V3, start: [f64; 2], meter: &mut Meter) -> (f64, Nearest) {
        let limits = self.limits();
        let inside = |uv: [f64; 2]| -> [f64; 2] {
            std::array::from_fn(|axis| {
                limits[axis].map_or(uv[axis], |[low, high]| rules::held(uv[axis], [low, high]))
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

/// Whether a search ended on the point, so that nothing is nearer. One that
/// ended any distance off may have missed another part of the carrier.
fn sure(found: &(f64, Nearest)) -> bool {
    found.1.settled && found.0 <= SURE_MM
}

/// Whether a search came nearer than the best so far, by more than rounding:
/// where a surface closes, both sides of its seam are as near.
fn nearer(found: &(f64, Nearest), best: Option<&(f64, Nearest)>) -> bool {
    best.is_none_or(|(gap, held)| {
        found.0 < gap - 1e-3 * SURE_MM && (found.1.settled || !held.settled)
    })
}

/// Samples in rows of the length given, each with its distance.
type Sheet<T> = (usize, Vec<(f64, T)>);

/// Where to start searches from: every sample no neighbour is nearer than, so
/// that each place the carrier comes near is searched, and the nearest samples
/// where those are few. Nearest first.
fn nearest_starts<T: Copy>(sheets: &[Sheet<T>], least: usize) -> Vec<T> {
    let mut starts: Vec<(bool, f64, T)> = Vec::new();
    for (row, samples) in sheets {
        for (index, &(gap, start)) in samples.iter().enumerate() {
            let (line, place) = (index / row, index % row);
            let beaten = (line.saturating_sub(1)..=line + 1).any(|line| {
                (place.saturating_sub(1)..=(place + 1).min(row - 1)).any(|place| {
                    samples
                        .get(line * row + place)
                        .is_some_and(|(beside, _)| *beside < gap)
                })
            });
            starts.push((beaten, gap, start));
        }
    }
    starts.sort_by(|a, b| a.0.cmp(&b.0).then(a.1.total_cmp(&b.1)));
    let dips = starts.iter().filter(|(beaten, ..)| !beaten).count();
    starts
        .into_iter()
        .take(dips.clamp(least, SEARCHES))
        .map(|(_, _, start)| start)
        .collect()
}

fn keep<T: Clone>(items: &[T], kept: &[usize]) -> Vec<T> {
    kept.iter()
        .filter_map(|&index| items.get(index).cloned())
        .collect()
}
/// The kept weights. Ones that do not match the controls stay so, and
/// [`PlainReader::controls`] refuses them.
fn keep_weights(weights: Option<Vec<Rational>>, kept: &[usize]) -> Option<Vec<Rational>> {
    weights.map(|weights| keep(&weights, kept))
}

fn frame(origin: V3, axis: V3, reference: Option<V3>) -> Option<Frame> {
    let z = unit(axis)?;
    // As `crate::recognize::placement_reference` chooses it.
    let x = reference
        .into_iter()
        .chain([[1.0, 0.0, 0.0]])
        .find(|x| norm(cross(z, *x)) > crate::recognize::PARALLEL * norm(*x))
        .unwrap_or([0.0, 1.0, 0.0]);
    let x = unit(sub(x, scale(z, dot(x, z))))?;
    Some(Frame {
        origin,
        x,
        y: cross(z, x),
        z,
    })
}

/// Reads one file's carriers, each once.
pub(crate) struct PlainReader<'a> {
    source: &'a ParsedStep,
    length: f64,
    angle: f64,
    curves: BTreeMap<EntityId, Option<Arc<PlainCurve>>>,
    surfaces: BTreeMap<EntityId, Option<Arc<PlainSurface>>>,
}
impl<'a> PlainReader<'a> {
    pub(crate) fn new(source: &'a ParsedStep, length_mm: &Rational, angles: &AngleUnit) -> Self {
        Self {
            source,
            length: length_mm.to_f64_nearest(),
            angle: match angles {
                AngleUnit::Radians => 1.0,
                AngleUnit::Degrees => std::f64::consts::PI / 180.0,
                AngleUnit::ScaledRadians(factor) => factor.to_f64_nearest(),
            },
            curves: BTreeMap::new(),
            surfaces: BTreeMap::new(),
        }
    }
    pub(super) fn source(&self) -> &'a ParsedStep {
        self.source
    }
    /// The physical curves and surfaces read, which it lets go of.
    pub(super) fn release(&mut self) -> [Vec<EntityId>; 2] {
        [
            std::mem::take(&mut self.curves).into_keys().collect(),
            std::mem::take(&mut self.surfaces).into_keys().collect(),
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
            .read_curve(entity, 0, dec)?
            .map(|curve| Arc::new(curve.whole()));
        self.curves.insert(entity, curve.clone());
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
        let surface = self.read_surface(entity, 0, dec)?.map(Arc::new);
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
    /// A `VECTOR`: its unit direction and its magnitude.
    fn vector(&self, entity: EntityId, dec: &mut Decider) -> Result<Option<(V3, Rational)>, Error> {
        let Geometry::Vector(direction, magnitude) = self.source.geometry(entity, dec)? else {
            return Ok(None);
        };
        Ok(unit(self.triple(direction, 1.0, dec)?).map(|direction| (direction, magnitude)))
    }

    fn read_curve(
        &self,
        entity: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Option<PlainCurve>, Error> {
        if depth > rules::NESTED {
            return Ok(None);
        }
        let length = self.length;
        let Geometry::Curve(curve) = self.source.geometry(entity, dec)? else {
            return Ok(None);
        };
        if curve.undefined().is_some() {
            return Ok(None);
        }
        let back = curve.runs_back();
        let conic = |placement: EntityId, a: &Rational, b: &Rational, dec: &mut Decider| {
            let (a, b) = (a.to_f64_nearest() * length, b.to_f64_nearest() * length);
            Ok::<_, Error>(self.placement(placement, length, dec)?.map(|frame| {
                (
                    norm(frame.origin) + a.abs().max(b.abs()),
                    [frame.origin, scale(frame.x, a), scale(frame.y, b)],
                )
            }))
        };
        let (size, form) = match curve {
            SourceCurve::Line(origin, vector) => {
                let Some((direction, magnitude)) = self.vector(vector, dec)? else {
                    return Ok(None);
                };
                let step = rules::line_step(&magnitude).to_f64_nearest() * length;
                let direction = scale(direction, step);
                let origin = self.triple(origin, length, dec)?;
                (norm(origin), CurveForm::Line(origin, direction))
            }
            SourceCurve::Circle(placement, radius) => {
                match conic(placement, &radius, &radius, dec)? {
                    Some((size, [centre, a, b])) => (size, CurveForm::Ellipse(centre, a, b)),
                    None => return Ok(None),
                }
            }
            SourceCurve::Ellipse(placement, a, b) => match conic(placement, &a, &b, dec)? {
                Some((size, [centre, a, b])) => (size, CurveForm::Ellipse(centre, a, b)),
                None => return Ok(None),
            },
            SourceCurve::Hyperbola(placement, a, b) => match conic(placement, &a, &b, dec)? {
                Some((size, [centre, a, b])) => (size, CurveForm::Hyperbola(centre, a, b)),
                None => return Ok(None),
            },
            SourceCurve::BSpline(spline) => {
                let SplineCurve {
                    degree,
                    controls,
                    weights,
                    knots,
                    ..
                } = *spline;
                let Some((knots, kept)) = Knots::read(degree, &knots, controls.len(), dec)? else {
                    return Ok(None);
                };
                let (controls, weights) = (keep(&controls, &kept), keep_weights(weights, &kept));
                let weights = weights.as_deref();
                let Some((size, controls)) = self.controls(&controls, weights, length, dec)? else {
                    return Ok(None);
                };
                (size, CurveForm::Spline(knots, controls))
            }
            SourceCurve::Polyline(points) if points.len() > 1 => {
                // Its parameter counts the points.
                let last = points.len() - 1;
                let knots = (0..points.len() + 2)
                    .map(|index| index.saturating_sub(1).min(last) as f64)
                    .collect();
                let knots = Knots {
                    degree: 1,
                    knots,
                    count: points.len(),
                    spans: (1..points.len()).collect(),
                };
                let Some((size, controls)) = self.controls(&points, None, length, dec)? else {
                    return Ok(None);
                };
                (size, CurveForm::Spline(knots, controls))
            }
            SourceCurve::Composite(segments, _) => {
                let mut parts = Vec::with_capacity(segments.len());
                for piece in self.laid_out(&segments, depth, dec)? {
                    let Some(curve) = self.read_curve(piece.parent, depth + 1, dec)? else {
                        return Ok(None);
                    };
                    // The piece says which part it takes.
                    parts.push((curve.whole(), piece));
                }
                return Ok(Some(PlainCurve::composite(parts, self.angle)));
            }
            SourceCurve::Parabola(placement, focal) => {
                let focal = focal.to_f64_nearest() * length;
                let Some(frame) = self.placement(placement, length, dec)? else {
                    return Ok(None);
                };
                let square = scale(frame.x, length * length / (4.0 * focal));
                let linear = scale(frame.y, length);
                (
                    norm(frame.origin) + focal.abs(),
                    CurveForm::Parabola(frame.origin, square, linear),
                )
            }
            SourceCurve::Replica(parent, motion) => {
                let (Some(curve), Some(motion)) = (
                    self.read_curve(parent, depth + 1, dec)?,
                    self.motion(motion, dec)?,
                ) else {
                    return Ok(None);
                };
                (
                    motion.size.abs() * curve.size + norm(motion.frame.origin),
                    CurveForm::Moved(Box::new(curve), motion),
                )
            }
            SourceCurve::Offset3d(parent, distance, _, reference) => {
                let (Some(curve), Some(reference)) = (
                    self.read_curve(parent, depth + 1, dec)?,
                    unit(self.triple(reference, 1.0, dec)?),
                ) else {
                    return Ok(None);
                };
                // The side of the direction the parent runs in, set off
                // against its tangent across the reference.
                let side = if curve.back { 1.0 } else { -1.0 };
                let distance = side * distance.to_f64_nearest() * length;
                (
                    curve.size + distance.abs(),
                    CurveForm::Offset(Box::new(curve), reference, distance),
                )
            }
            SourceCurve::SurfaceCurve(parent, ..) => {
                return self.read_curve(parent, depth + 1, dec);
            }
            SourceCurve::Trimmed(parent, ends, same_sense, preference) => {
                let Some(mut curve) = self.read_curve(parent, depth + 1, dec)? else {
                    return Ok(None);
                };
                // Of a curve that does not repeat, the trim says nothing its
                // use does not.
                if let Some(turn) = curve.turn() {
                    let run = match self.trimmed(&curve, &ends, preference, same_sense, dec) {
                        Ok(run) => run.map(|end| end.to_f64_nearest()),
                        Err(error) if control(&error) => return Err(error),
                        Err(_) => return Ok(None),
                    };
                    // Its low end in the first turn, where readers begin.
                    let first = (run[0].min(run[1]) / turn).floor() * turn;
                    let (low, high) = (run[0].min(run[1]) - first, run[0].max(run[1]) - first);
                    let run = (high - low < turn * (1.0 - rules::ONE_POINT)).then_some([low, high]);
                    // A trim of an arc leaves part of the arc.
                    curve.run = match (curve.arc(), run) {
                        (Some(arc), Some(run)) => {
                            let part = run.map(|end| rules::same_place(arc, end, turn));
                            let inside =
                                arc[0] <= part[0] && part[0] < part[1] && part[1] <= arc[1];
                            Some(if inside { part } else { arc })
                        }
                        (arc, run) => arc.or(run),
                    };
                }
                curve.back ^= !same_sense;
                return Ok(Some(curve));
            }
            _ => return Ok(None),
        };
        let mut curve = PlainCurve::new(form, self.angle, size);
        curve.back ^= back;
        Ok(Some(curve))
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

    fn motion(&self, entity: EntityId, dec: &mut Decider) -> Result<Option<Motion>, Error> {
        let Geometry::Transformation(written) = self.source.geometry(entity, dec)? else {
            return Ok(None);
        };
        // The two-dimensional one moves u/v curves, which this does not read.
        if written.dimension == Some(2) {
            return Ok(None);
        }
        let mut axes = [None, None, None];
        for (axis, id) in axes.iter_mut().zip(written.axes) {
            *axis = id
                .map(|id| self.source.direction_ratios(id, dec))
                .transpose()
                .map_err(mapped)?;
        }
        let Some([Some(x), Some(y), Some(z)]) = rules::moved_axes(axes)
            .map(|axes| axes.map(|axis| unit(axis.map(|part| part.to_f64_nearest()))))
        else {
            return Ok(None);
        };
        let origin = self.triple(written.origin, self.length, dec)?;
        let size = written.scales[0]
            .as_ref()
            .map_or(1.0, Rational::to_f64_nearest);
        let frame = Frame { origin, x, y, z };
        Ok((size != 0.0 && size.is_finite()).then_some(Motion { frame, size }))
    }

    fn read_surface(
        &self,
        entity: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Option<PlainSurface>, Error> {
        if depth > rules::NESTED {
            return Ok(None);
        }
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
                norm(frame.origin) + mm(radius).abs(),
                SurfaceForm::Cylinder(frame, mm(radius)),
            ),
            (SourceSurface::Cone(_, radius, angle), Some(frame)) => {
                let slope = libm::tan(angle.to_f64_nearest() * self.angle);
                if !slope.is_finite() {
                    return Ok(None);
                }
                (
                    norm(frame.origin) + mm(radius).abs(),
                    SurfaceForm::Cone(frame, mm(radius), slope),
                )
            }
            (SourceSurface::Sphere(_, radius), Some(frame)) => (
                norm(frame.origin) + mm(radius).abs(),
                SurfaceForm::Sphere(frame, mm(radius)),
            ),
            (SourceSurface::Torus(_, major, minor, part), Some(frame)) => {
                let radii = rules::ring_radii(major, minor);
                let [major, minor] = radii.each_ref().map(mm);
                (
                    norm(frame.origin) + major + minor,
                    SurfaceForm::Torus(frame, [major, minor], *part),
                )
            }
            (SourceSurface::Extrusion(curve, vector), _) => {
                let Some(curve) = self.read_curve(*curve, depth + 1, dec)? else {
                    return Ok(None);
                };
                // The native charts take v in the file's lengths along the
                // direction, whatever the vector's own size.
                let Some((direction, magnitude)) = self.vector(*vector, dec)? else {
                    return Ok(None);
                };
                let sense = rules::sweep_sense(&magnitude) as f64;
                let direction = scale(direction, sense * length);
                (
                    curve.size,
                    SurfaceForm::Extrusion(Arc::new(curve), direction),
                )
            }
            (SourceSurface::Revolution(curve, axis), _) => {
                let Some(mut curve) = self.read_curve(*curve, depth + 1, dec)? else {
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
                let mut meter = Meter::default();
                let half = curve.half_about(origin, axis, &mut meter);
                meter.charge(dec)?;
                curve.run = curve.run.or(half);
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
                if weights.as_ref().is_some_and(|rows| {
                    rows.len() != count[0] || rows.iter().any(|row| row.len() != count[1])
                }) {
                    return Ok(None);
                }
                let (Some((u, rows)), Some((v, columns))) = (
                    Knots::read(degree[0], &knots[0], count[0], dec)?,
                    Knots::read(degree[1], &knots[1], count[1], dec)?,
                ) else {
                    return Ok(None);
                };
                let kept: Vec<usize> = rows
                    .iter()
                    .flat_map(|row| columns.iter().map(move |column| row * count[1] + column))
                    .collect();
                let weights = weights.as_ref().map(|weights| weights.concat());
                let weights = keep_weights(weights, &kept);
                let Some((size, controls)) = self.controls(
                    &keep(&controls.concat(), &kept),
                    weights.as_deref(),
                    length,
                    dec,
                )?
                else {
                    return Ok(None);
                };
                (size, SurfaceForm::Spline([u, v], controls))
            }
            // Bounds the topology already gives. The parameters stay.
            (SourceSurface::RectangularTrim(..) | SourceSurface::CurveBounded(..), _) => {
                let Some((parent, holds)) = surface.inside() else {
                    return Ok(None);
                };
                let mut inside = self.read_surface(parent, depth + 1, dec)?;
                if let Some(inside) = &mut inside {
                    inside.back ^= holds == rules::Holds::Part { back: true };
                }
                return Ok(inside);
            }
            (SourceSurface::RectangularComposite(rows), _) => {
                let mut patches = Vec::new();
                for pieces in self.patches(rows, depth, dec)? {
                    let Some(surface) = self.read_surface(pieces[0].parent, depth + 1, dec)? else {
                        return Ok(None);
                    };
                    patches.push(Patch::new(surface, &pieces));
                }
                let size = patches.iter().map(Patch::size).fold(0.0, f64::max);
                (size, SurfaceForm::Patches(patches))
            }
            (SourceSurface::Replica(parent, motion), _) => {
                let (Some(surface), Some(motion)) = (
                    self.read_surface(*parent, depth + 1, dec)?,
                    self.motion(*motion, dec)?,
                ) else {
                    return Ok(None);
                };
                (
                    motion.size.abs() * surface.size + norm(motion.frame.origin),
                    SurfaceForm::Moved(Box::new(surface), motion),
                )
            }
            (SourceSurface::Offset(..), _) => {
                let stack = self.source.offset_stack(entity, dec)?;
                let Some(surface) = self.read_surface(stack.basis, depth + 1, dec)? else {
                    return Ok(None);
                };
                let distance = if surface.back {
                    -mm(&stack.distance)
                } else {
                    mm(&stack.distance)
                };
                let size = surface.size + distance.abs();
                let form = SurfaceForm::Offset(Box::new(surface), distance);
                let mut surface = PlainSurface::new(form, self.angle, length, size);
                surface.back ^= stack.back;
                return Ok(size.is_finite().then_some(surface));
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
#49=CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#3,#8,#1,0.5,$);
#50=PARABOLA('',#4,0.8);
#51=CURVE_REPLICA('',#31,#49);
#52=OFFSET_CURVE_3D('',#31,0.25,.F.,#17);
#53=POLYLINE('',(#11,#12,#13,#14));
#54=(BOUNDED_CURVE()B_SPLINE_CURVE(2,(#11,#12,#13,#14,#15),.UNSPECIFIED.,.F.,.F.)CURVE()GEOMETRIC_REPRESENTATION_ITEM()QUASI_UNIFORM_CURVE()REPRESENTATION_ITEM(''));
#60=SURFACE_REPLICA('',#44,#49);
#61=OFFSET_SURFACE('',#42,0.25,.F.);
#62=OFFSET_SURFACE('',#47,0.02,.F.);
#63=RECTANGULAR_TRIMMED_SURFACE('',#41,0.,90.,0.,2.,.T.,.T.);
ENDSEC;
END-ISO-10303-21;
";

    /// A thread passes close to every point many times. Forty turns, and the
    /// ribbon between two of them, find each of their own points again.
    #[test]
    fn a_thread_finds_its_own_points() {
        let count = 320;
        let knots = |degree: usize, count: usize| Knots {
            degree,
            knots: (0..count + degree + 1)
                .map(|i| i.saturating_sub(degree).min(count - degree) as f64)
                .collect(),
            count,
            spans: (degree..count).collect(),
        };
        let turn = |index: usize, radius: f64| {
            let (sin, cos) = libm::sincos(index as f64 * std::f64::consts::TAU / 8.0);
            [radius * cos, radius * sin, 0.05 * index as f64, 1.0]
        };
        let ridge: Vec<[f64; 4]> = (0..count).map(|index| turn(index, 5.0)).collect();
        let root = (0..count).map(|index| turn(index, 4.0));
        let ribbon = ridge.iter().copied().chain(root).collect();
        let curve = PlainCurve::new(CurveForm::Spline(knots(3, count), ridge), 1.0, 20.0);
        let form = SurfaceForm::Spline([knots(1, 2), knots(3, count)], ribbon);
        let surface = PlainSurface::new(form, 1.0, 1.0, 20.0);
        let mut meter = Meter::default();
        for step in 0..500 {
            let t = 317.0 * f64::from(step) / 499.0;
            let [target, _] = curve.evaluate(t, &mut meter);
            let found = curve.project(target, &mut meter);
            assert!(norm(sub(curve.evaluate(found, &mut meter)[0], target)) < 1e-10);
            let [target, ..] = surface.evaluate([t % 1.0, t], &mut meter);
            let found = surface.project(target, None, &mut meter);
            assert!(norm(sub(found.point, target)) < 1e-10, "at {t}");
        }
    }

    /// A point of a stack of offsets costs three times that of the stack under
    /// it, and is worked out only if the allowance holds that.
    #[test]
    fn a_point_the_allowance_does_not_hold_is_not_worked_out() {
        let stack = |deep: usize| {
            let plane = PlainSurface::plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).unwrap();
            (0..deep).fold(plane, |inside, _| {
                PlainSurface::new(SurfaceForm::Offset(Box::new(inside), 0.5), 1.0, 1.0, 1.0)
            })
        };
        let read = |deep: usize| {
            let surface = stack(deep);
            catallax_numbers::with_operation_budget(100_000, || {
                let mut meter = Meter::default();
                let [point, ..] = surface.evaluate([1.0, 2.0], &mut meter);
                (point, meter.charge(&mut Decider::default()).is_ok())
            })
        };
        let ((point, paid), work) = read(4);
        assert_eq!(
            (point, paid, work.exhausted),
            ([1.0, 2.0, 2.0], true, false)
        );
        let ((point, paid), work) = read(32);
        assert!(point.iter().all(|x| x.is_nan()) && !paid && work.exhausted);
    }

    /// The four sides of a net, each way round, are found where a search finds
    /// them. A curve one control off, and one that is two sides, are not.
    #[test]
    fn a_side_of_a_spline_surface_is_known_without_a_search() {
        let knots = |degree: usize, inner: &[f64], count: usize| {
            let knots: Vec<f64> = std::iter::repeat_n(0.0, degree + 1)
                .chain(inner.iter().copied())
                .chain(std::iter::repeat_n(4.0, degree + 1))
                .collect();
            Knots {
                degree,
                spans: (degree..count)
                    .filter(|&at| knots[at] < knots[at + 1])
                    .collect(),
                knots,
                count,
            }
        };
        let axes = || [knots(3, &[1.0, 1.5], 6), knots(2, &[2.0, 2.0], 5)];
        let net: Vec<[f64; 4]> = (0..30)
            .map(|at| {
                let (i, j) = ((at / 5) as f64, (at % 5) as f64);
                let weight = 1.0 + 0.1 * j;
                [i, j + 0.1 * i * i, 0.3 * i * j].map(|x| x * weight)
            })
            .zip(0..)
            .map(|([x, y, z], at)| [x, y, z, 1.0 + 0.1 * f64::from(at % 5)])
            .collect();
        let surface = PlainSurface::new(SurfaceForm::Spline(axes(), net.clone()), 1.0, 1.0, 10.0);
        let mirror = |knots: Knots| Knots {
            knots: knots.knots.iter().rev().map(|knot| 4.0 - knot).collect(),
            ..knots
        };
        let mut meter = Meter::default();
        for (along, line) in [(0, 0), (0, 4), (1, 0), (1, 5)] {
            let row: Vec<[f64; 4]> = if along == 0 {
                (0..6).map(|i| net[5 * i + line]).collect()
            } else {
                (0..5).map(|j| net[5 * line + j]).collect()
            };
            let [u, v] = axes();
            let own = || if along == 0 { &u } else { &v };
            let copy = || Knots {
                knots: own().knots.clone(),
                spans: own().spans.clone(),
                ..*own()
            };
            for backwards in [false, true] {
                let (knots, controls) = if backwards {
                    let mut knots = mirror(copy());
                    knots.spans = (knots.degree..knots.count)
                        .filter(|&at| knots.knots[at] < knots.knots[at + 1])
                        .collect();
                    (knots, row.iter().rev().copied().collect())
                } else {
                    (copy(), row.clone())
                };
                let curve = PlainCurve::new(CurveForm::Spline(knots, controls), 1.0, 10.0);
                let side = surface.side(&curve, &mut meter).expect("a side");
                for step in 0..=16 {
                    let t = f64::from(step) / 4.0;
                    let uv = side.uv(t).unwrap();
                    let [there, _] = curve.evaluate(t, &mut meter);
                    let [here, ..] = surface.evaluate(uv, &mut meter);
                    assert!(norm(sub(here, there)) < 1e-14, "{along} {line} at {t}");
                    let sought = surface.project(there, Some(uv), &mut meter);
                    assert!((0..2).all(|k| (sought.uv[k] - uv[k]).abs() < 1e-9));
                }
                assert!(side.uv(4.5).is_none());
            }
            let mut off = row.clone();
            off[2][1] = off[2][1].next_up();
            let curve = PlainCurve::new(CurveForm::Spline(copy(), off), 1.0, 10.0);
            assert!(surface.side(&curve, &mut meter).is_none());
        }
        let mut tube = net.clone();
        for i in 0..6 {
            tube[5 * i + 4] = tube[5 * i];
        }
        let row = (0..6).map(|i| net[5 * i]).collect();
        let [u, _] = axes();
        let curve = PlainCurve::new(CurveForm::Spline(u, row), 1.0, 10.0);
        let tube = PlainSurface::new(SurfaceForm::Spline(axes(), tube), 1.0, 1.0, 10.0);
        assert!(tube.side(&curve, &mut meter).is_none());
    }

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
        for entity in (30..=37).chain(50..=54) {
            let plain = reader.curve(entity, &mut dec).unwrap().unwrap();
            let native =
                NativeCurve::from_source(&parsed, entity, &inch, angles.clone(), &mut dec).unwrap();
            let [low, high] = match entity {
                30 | 33 | 50 => [-1.0, 1.5],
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
        for entity in (40..=48).chain(60..=63) {
            let plain = reader.surface(entity, &mut dec).unwrap().unwrap();
            let native =
                NativeSurface::from_source(&parsed, entity, &inch, angles.clone(), &mut dec)
                    .unwrap();
            // #46 turns a trimmed arc, which here ends where its trim does.
            let periods = native.periods();
            let periods = [periods[0], periods[1].filter(|_| entity != 46)];
            assert_eq!(plain.periods(), periods, "#{entity}");
            let ranges = match entity {
                40 => [[-2.0, 3.0]; 2],
                41 | 42 | 61 => [[0.0, 350.0], [-1.0, 3.0]],
                63 => [[0.0, 90.0], [0.0, 2.0]],
                43 => [[0.0, 350.0], [-80.0, 80.0]],
                44 | 60 => [[0.0, 350.0]; 2],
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
                // Each derivative is the change over a small step. That of an
                // offset is made so, and jumps at its parent's knots.
                let slopes = [along, over]
                    .into_iter()
                    .filter(|_| !matches!(plain.form, SurfaceForm::Offset(..)));
                for (axis, slope) in slopes.enumerate() {
                    let mut beside = uv;
                    let step = if [u, v][axis] < 0.5 { 1e-6 } else { -1e-6 };
                    beside[axis] += step;
                    let change = scale(
                        sub(plain.evaluate(beside, &mut meter)[0], point),
                        1.0 / step,
                    );
                    assert!(norm(sub(change, slope)) < 1e-3 * (1.0 + norm(slope)));
                }
                let normal = unit(cross(along, over)).unwrap();
                for off in [0.0, 0.05] {
                    let target = add(point, scale(normal, off));
                    let found = plain.project(target, None, &mut meter);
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
