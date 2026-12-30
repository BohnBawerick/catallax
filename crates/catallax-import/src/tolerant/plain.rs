//! Source curves and surfaces read straight into binary64.
//!
//! The plain pass of the tolerant admission (`admission::fit::plain`) asks a
//! carrier only for points and for the nearest point to a point. This reads the
//! file's numbers as doubles and hands them to the one evaluator there is
//! ([`catallax_shapes::binary64`]): what is here is which form a file means, in
//! which units its parameters count, and how forms hold each other.
//!
//! Every form comes down to a few. A replica is its parent moved. An offset is
//! its parent set off, and one of a plane, a cylinder, a ball or a ring is
//! another of the kind. A swept surface is looked for along its profile
//! ([`stretch`]). So one search serves them all, and no part of a carrier is
//! left out of it unseen.
//!
//! Parameters are in the file's own units, as [`super::native`] states them,
//! so a location found here is a location there. A carrier this reader has no
//! form for is `None`, and the pass refuses the body.
//!
//! What a nested, trimmed or signed form means is [`rules`]' to say.
//!
//! Work is counted as a display sample's is: a sixty-fourth of a unit for a
//! binary64 step. A point is paid for before it is worked out ([`Meter`]).

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use catallax_numbers::{Decider, Rational, operation_work_left};
use catallax_shapes::binary64::{
    Axis, Climb, Conic, Frame, Jet, Knot, Net, Round, Strand, Tube, climb, shrunk_normal,
    vector::{V as V3, add, along, cross, dot, length as norm, scaled as scale, sub, unit},
};

use super::Error;
use super::native::{control, mapped};
use crate::geometry_source::{
    AngleUnit, Curve as SourceCurve, EntityId, Geometry, KnotData, KnotReading, ParsedStep,
    RingPart, SplineCurve, SplineSurface, Surface as SourceSurface, readable_knots, rules,
};

mod carry;
mod gap;
mod pieces;
mod stretch;
pub(super) use gap::{Place, Widest, widest};
pub(crate) use pieces::Piece;
use pieces::{Patch, Stretch};

/// How far out a spline's controls reach, and each times its weight, with the
/// weight.
type Controls = (f64, Vec<[f64; 4]>);

/// A full knot vector, and which of the written controls it keeps.
type KeptKnots = (Vec<f64>, Vec<usize>);

/// The share of a parameter's width that shows how a slope changes.
const BEND_STEP: f64 = 1e-6;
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

/// Which span a knot belongs to here: the one before it, as the native charts
/// resolve it.
const AT_KNOT: Knot = Knot::Ends;

fn direction(f: &Frame, l: V3) -> V3 {
    f.vector(l)
}

/// The spans with a width, and which of them holds a parameter.
trait Spans {
    fn place(&self, t: f64) -> usize;
}
impl Spans for Axis<'_> {
    fn place(&self, t: f64) -> usize {
        let span = self.span(t, AT_KNOT);
        self.spans().take_while(|s| *s < span).count()
    }
}

/// The knots as the exact reader takes them, whatever encoding the file uses,
/// and the control points they keep.
fn read_knots(
    degree: usize,
    data: &KnotData,
    count: usize,
    dec: &mut Decider,
) -> Result<Option<KeptKnots>, Error> {
    match readable_knots(data, degree, count, dec) {
        Ok(KnotReading { knots, kept }) => Ok(Some((
            knots.iter().map(Rational::to_f64_nearest).collect(),
            kept,
        ))),
        Err(error) => match mapped(error) {
            error if control(&error) => Err(error),
            _ => Ok(None),
        },
    }
}

#[derive(Debug)]
enum CurveForm {
    Line(V3, V3),
    /// In the first two directions of a frame.
    Conic(Frame, Conic),
    Spline(Strand),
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
        add(self.frame.o, self.direction(p))
    }
    fn direction(&self, d: V3) -> V3 {
        scale(self.frame.vector(d), self.size)
    }
    fn back(&self, p: V3) -> V3 {
        scale(self.frame.local(p), 1.0 / self.size)
    }
    fn jet(&self, jet: Jet) -> Jet {
        Jet {
            p: self.point(jet.p),
            d: jet.d.map(|d| self.direction(d)),
            dd: jet.dd.map(|d| self.direction(d)),
        }
    }
    /// What a distance off a surface becomes before the motion, with its side:
    /// a mirror image has its normal on the other.
    fn offset_before(&self, distance: f64) -> f64 {
        let f = &self.frame;
        distance * dot(cross(f.x, f.y), f.z).signum() / self.size
    }
}

/// Where a profile that does not close goes over the axis it is turned about, and is its
/// own mirror image there. Its surface has every point near the axis twice, with the
/// normal up on one half of the profile and down on the other.
#[derive(Clone, Copy, Debug)]
struct Fold {
    at: f64,
    /// Whether the surface is that of the parameters above.
    above: bool,
}

impl Fold {
    /// Whether a parameter is on the half that the surface is of.
    fn has(self, t: f64) -> bool {
        let past = if self.above { t - self.at } else { self.at - t };
        past >= 0.0
    }
}

/// A curve in space.
#[derive(Debug)]
pub(crate) struct PlainCurve {
    form: CurveForm,
    /// What one of the file's parameters is in a conic's own.
    rate: f64,
    size: f64,
    /// The part of a curve that repeats which a trim leaves of it, low end
    /// first. It may go past a whole turn from zero.
    run: Option<[f64; 2]>,
    /// Of a profile that a surface is turned from, where its two halves meet.
    fold: Option<Fold>,
    /// Whether it runs against its parameter.
    back: bool,
    /// The steps a point costs, with those of the curves inside.
    price: u64,
    stretches: OnceLock<Vec<stretch::Run>>,
}
impl PlainCurve {
    fn new(form: CurveForm, rate: f64, size: f64) -> Self {
        let mut curve = Self {
            back: match &form {
                CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.back,
                _ => false,
            },
            form,
            rate,
            size,
            run: None,
            fold: None,
            price: 0,
            stretches: OnceLock::new(),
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
        let conic =
            |placement: &crate::Placement, sizes: [&Rational; 2], kind: fn([f64; 2]) -> Conic| {
                let sizes = sizes.map(Rational::to_f64_nearest);
                let origin = triple(&placement.origin);
                let axis = triple(&placement.axis);
                let frame = frame(origin, axis, Some(triple(&placement.ref_dir)))?;
                let size = norm(origin) + sizes[0].abs().max(sizes[1].abs());
                Some((size, CurveForm::Conic(frame, kind(sizes))))
            };
        let (size, form) = match curve {
            crate::Curve::Line(origin, direction) => {
                return Self::line(triple(origin), triple(direction));
            }
            crate::Curve::Circle(placement, radius) => {
                conic(placement, [radius, radius], Conic::Ellipse)?
            }
            crate::Curve::Ellipse(placement, a, b) => conic(placement, [a, b], Conic::Ellipse)?,
            crate::Curve::Hyperbola(placement, a, b) => conic(placement, [a, b], Conic::Hyperbola)?,
            crate::Curve::BSpline(spline) => {
                let spline = &spline.geometry;
                let controls = std::iter::zip(spline.controls(), spline.weights())
                    .map(|(point, weight)| {
                        let ([x, y, z], weight) = (triple(point), weight.to_f64_nearest());
                        [x * weight, y * weight, z * weight, weight]
                    })
                    .collect();
                let knots = spline.knots().iter().map(Rational::to_f64_nearest);
                let strand = Strand::new(spline.degree(), knots.collect(), controls)?;
                (strand.size(), CurveForm::Spline(strand))
            }
            crate::Curve::Retained(_) => return None,
        };
        Some(Self::new(form, 1.0, size))
    }
    /// The curve as an edge has it, whose vertices say where it ends.
    fn whole(mut self) -> Self {
        self.run = None;
        self.stretches = OnceLock::new();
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
            CurveForm::Conic(_, Conic::Parabola(_)) => 16,
            CurveForm::Conic(..) => 64,
            CurveForm::Spline(strand) => {
                let own = strand.net().axis(0).degree() + 1;
                4 * own * own + 24 * own + 16
            }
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
    pub(super) fn turn(&self) -> Option<f64> {
        match &self.form {
            CurveForm::Conic(_, Conic::Ellipse(_)) => Some(std::f64::consts::TAU / self.rate),
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.turn(),
            _ => None,
        }
    }
    pub(super) fn limits(&self) -> Option<[f64; 2]> {
        self.run.or_else(|| match &self.form {
            CurveForm::Spline(strand) => Some(strand.domain()),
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
            CurveForm::Conic(_, Conic::Ellipse([a, b])) => {
                (a.abs() - b.abs()).abs() <= 1e-12 * (a.abs() + b.abs())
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
    /// Where a profile without a turn of its own is folded over the axis: a line square
    /// to it, a parabola or a hyperbola about its own axis, or a piece of a curve that is
    /// the same on both sides.
    ///
    /// The half is the longer one. Of two as long, and of a profile without ends, it is
    /// the one that the curve's own start is on, or that its parameter grows on where it
    /// starts at the axis. A reader that takes a point of the surface at small parameters
    /// has the same one.
    fn fold_about(&self, origin: V3, axis: V3, meter: &mut Meter) -> Option<Fold> {
        const LOOKS: u32 = 16;
        if self.period().is_some() {
            return None;
        }
        let limits = self.limits();
        let slack = SURE_MM.max(1e-12 * self.size);
        // The height along the axis, and the distance from it.
        let mut at = |t: f64| {
            let offset = sub(self.evaluate(t, meter)[0], origin);
            let height = dot(offset, axis);
            [height, norm(sub(offset, scale(axis, height)))]
        };
        let (fold, reach) = match (&self.form, limits) {
            (CurveForm::Line(o, d), _) if dot(*d, axis).abs() <= 1e-12 * norm(*d) => {
                (dot(sub(origin, *o), *d) / dot(*d, *d), None)
            }
            (_, Some([low, high])) => (0.5 * (low + high), Some(0.5 * (high - low))),
            // A branch of its own has its parameter zero at its middle.
            _ => (0.0, Some(1.0)),
        };
        if limits.is_some_and(|[low, high]| fold <= low || fold >= high) {
            return None;
        }
        // The two halves meet on the axis, but for a line, which may go past it.
        if let Some(reach) = reach {
            let share = |k: u32| reach * f64::from(k) / f64::from(LOOKS);
            let mirrored = at(fold)[1] <= slack
                && (1..=LOOKS).all(|k| {
                    let ([low, near], [high, far]) = (at(fold - share(k)), at(fold + share(k)));
                    (low - high).abs() <= slack && (near - far).abs() <= slack
                });
            if !mirrored {
                return None;
            }
        }
        let [below, above] = limits.map_or([0.0; 2], |[low, high]| [fold - low, high - fold]);
        let as_long = (below - above).abs() <= 1e-9 * (below + above);
        // How far along the profile its own start is from the fold.
        let start = match &self.form {
            CurveForm::Line(_, d) if limits.is_none() => fold * norm(*d),
            _ => 0.0,
        };
        Some(Fold {
            at: fold,
            above: if as_long {
                start <= slack
            } else {
                above > below
            },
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
            CurveForm::Spline(strand) => {
                let t = rules::over_the_start(strand.domain(), t);
                strand.net().axis(0).place(t)
            }
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => curve.chart(t),
            CurveForm::Pieces(parts) => pieces::piece_chart(parts, pieces::inside(parts, t)),
            _ => 0,
        }
    }
    /// The point and derivative at `t`, once paid for.
    fn evaluate(&self, t: f64, meter: &mut Meter) -> [V3; 2] {
        self.paid(t, meter)
            .map_or([UNPAID; 2], |jet| [jet.p, jet.d[0]])
    }
    /// The point with its derivatives, unless the allowance does not hold it.
    fn paid(&self, t: f64, meter: &mut Meter) -> Option<Jet> {
        meter.take(self.price).then(|| self.jet(t))
    }
    /// The point with its first and second derivative. Past an end, a curve
    /// that closes goes on from its start.
    fn jet(&self, t: f64) -> Jet {
        let along = |p: V3, first: V3, second: V3| Jet {
            p,
            d: [first, [0.0; 3]],
            dd: [second, [0.0; 3], [0.0; 3]],
        };
        match &self.form {
            CurveForm::Line(origin, way) => along(add(*origin, scale(*way, t)), *way, [0.0; 3]),
            CurveForm::Conic(frame, conic) => {
                let rate = self.rate;
                let [p, first, second] = conic.jet(t * rate).map(|[x, y]| [x, y, 0.0]);
                along(
                    frame.point(p),
                    scale(direction(frame, first), rate),
                    scale(direction(frame, second), rate * rate),
                )
            }
            CurveForm::Spline(strand) => {
                strand.jet(rules::over_the_start(strand.domain(), t), AT_KNOT)
            }
            CurveForm::Moved(curve, motion) => motion.jet(curve.jet(t)),
            CurveForm::Pieces(parts) => {
                let t = pieces::inside(parts, t);
                let (curve, on) = &parts[pieces::part(parts, t)];
                let (jet, rate) = (curve.jet(on.own(t)), on.slope());
                along(jet.p, scale(jet.d[0], rate), scale(jet.dd[0], rate * rate))
            }
            CurveForm::Offset(curve, reference, distance) => {
                // Beside the parent, along the unit vector square to its slope
                // and the reference, which turns as the slope does.
                let at = |t: f64| {
                    let jet = curve.jet(t);
                    let aside =
                        turning(cross(jet.d[0], *reference), [cross(jet.dd[0], *reference)]);
                    aside.map_or([jet.p, jet.d[0]], |(way, [turn])| {
                        [
                            add(jet.p, scale(way, *distance)),
                            add(jet.d[0], scale(turn, *distance)),
                        ]
                    })
                };
                let [p, slope] = at(t);
                let limits = self.limits();
                let width = limits.map(|[low, high]| high - low).or(self.period());
                let step = BEND_STEP * width.unwrap_or(1.0);
                let inside = |t: f64| limits.map_or(t, |limits| rules::held(t, limits));
                let ends = [inside(t - step), inside(t + step)];
                let [before, after] = ends.map(|t| at(t)[1]);
                along(
                    p,
                    slope,
                    scale(sub(after, before), 1.0 / (ends[1] - ends[0])),
                )
            }
        }
    }
    /// The steps a point costs.
    pub(super) fn price(&self) -> u64 {
        self.price
    }
    /// A point whose price the caller has taken, and what binary64 loses there.
    pub(super) fn placed(&self, t: f64) -> (V3, f64) {
        let point = self.jet(t).p;
        (point, rounding(self.size + norm(point)))
    }
    /// A point of the curve and a bound on what binary64 loses there.
    pub(super) fn point(&self, t: f64, meter: &mut Meter) -> (V3, f64) {
        let [point, _] = self.evaluate(t, meter);
        (point, rounding(self.size + norm(point)))
    }
    /// The parameter of the point nearest to `target`.
    pub(super) fn project(&self, target: V3, meter: &mut Meter) -> f64 {
        meter.add(16);
        match &self.form {
            CurveForm::Line(origin, way) => {
                return dot(sub(target, *origin), *way) / dot(*way, *way);
            }
            CurveForm::Conic(frame, conic) => {
                meter.add(64);
                let [x, y, _] = frame.local(target);
                let mut at = conic.foot([x, y]) / self.rate;
                if let Some(turn) = self.turn() {
                    at = at.rem_euclid(turn);
                }
                let Some(run) = self.run else {
                    return at;
                };
                let turn = self.turn().unwrap_or(f64::INFINITY);
                let there = rules::same_place(run, at, turn);
                if (run[0]..=run[1]).contains(&there) {
                    return there;
                }
            }
            CurveForm::Moved(curve, motion) if self.run.is_none() => {
                return curve.project(motion.back(target), meter);
            }
            CurveForm::Pieces(parts) => return pieces::nearest_piece(parts, target, meter),
            CurveForm::Spline(strand) => {
                // An edge most often ends where its curve does.
                for end in strand.domain() {
                    if norm(sub(self.evaluate(end, meter)[0], target))
                        <= 4.0 * rounding(self.size + norm(target))
                    {
                        return end;
                    }
                }
            }
            _ => {}
        }
        self.nearest(target, meter).map_or(0.0, |found| found.uv[0])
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

/// A unit vector and how it turns, from a vector and how that changes. `None`
/// for one of no length.
fn turning<const N: usize>(v: V3, changes: [V3; N]) -> Option<(V3, [V3; N])> {
    let long = norm(v);
    let way = unit(v)?;
    Some((
        way,
        changes.map(|c| scale(along(c, way, -dot(way, c)), 1.0 / long)),
    ))
}

/// What a point of this size may be off by after a few hundred roundings.
fn rounding(size: f64) -> f64 {
    64.0 * f64::EPSILON * size
}

#[derive(Debug)]
enum SurfaceForm {
    Round(Frame, Round),
    Extrusion(Arc<PlainCurve>, V3),
    /// The profile, and a frame about the axis.
    Revolution(Arc<PlainCurve>, Frame),
    Spline(Net),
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
pub(crate) struct PlainSurface {
    form: SurfaceForm,
    angle: f64,
    /// Millimetres for one of the file's lengths.
    length: f64,
    size: f64,
    /// Whether its normal is against that of its parameters.
    back: bool,
    /// The steps a point costs, with those of the carriers inside.
    price: u64,
    closes: OnceLock<[bool; 2]>,
}
impl PlainSurface {
    /// The two ends of the part of its profile that a turned surface has, with
    /// a point between them, where that is less than the whole profile.
    pub(super) fn profile_part(&self, meter: &mut Meter) -> Option<[V3; 3]> {
        let SurfaceForm::Revolution(profile, _) = &self.form else {
            return None;
        };
        let [low, high] = match profile.fold {
            Some(fold) if fold.above => [fold.at, profile.limits()?[1]],
            Some(fold) => [profile.limits()?[0], fold.at],
            None => profile.arc()?,
        };
        Some([low, 0.5 * (low + high), high].map(|t| profile.point(t, meter).0))
    }
    /// Of a line turned about an axis that it is square to and goes over, whether the
    /// flat it gives looks along the axis: its half does by its own parameters
    /// ([`Fold`]). `None` for any other surface.
    pub(super) fn flat_looks_up(&self) -> Option<bool> {
        let SurfaceForm::Revolution(profile, _) = &self.form else {
            return None;
        };
        let fold = profile.fold?;
        // Out from the axis along the parameter, the normal is against the axis.
        matches!(profile.form, CurveForm::Line(..)).then_some(!fold.above)
    }
    /// A plane whose parameters are millimetres, for a face the file gives as
    /// a polygon.
    pub(super) fn plane(origin: V3, axis: V3, reference: V3) -> Option<Self> {
        let frame = frame(origin, axis, Some(reference))?;
        let form = SurfaceForm::Round(frame, Round::Plane);
        Some(Self::new(form, 1.0, 1.0, norm(origin)))
    }
    fn new(form: SurfaceForm, angle: f64, length: f64, size: f64) -> Self {
        let mut surface = Self {
            back: match &form {
                SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, _) => curve.back,
                SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.back,
                _ => false,
            },
            form,
            angle,
            length,
            size,
            price: 0,
            closes: OnceLock::new(),
        };
        let inside = match &surface.form {
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, _) => curve.price,
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.price,
            SurfaceForm::Patches(patches) => patches.iter().map(Patch::price).max().unwrap_or(0),
            _ => 0,
        };
        surface.price = inside.saturating_add(surface.steps() as u64);
        surface
    }
    /// The surface set off along the normal of its parameters. It keeps them,
    /// and it is of the same kind wherever such a surface is.
    fn set_off(self, distance: f64) -> Self {
        let (angle, length, back) = (self.angle, self.length, self.back);
        let size = self.size + distance.abs();
        let form = match self.form {
            SurfaceForm::Round(f, Round::Plane) => {
                let o = along(f.o, f.z, distance);
                SurfaceForm::Round(Frame { o, ..f }, Round::Plane)
            }
            SurfaceForm::Round(f, Round::Cylinder(r)) => {
                SurfaceForm::Round(f, Round::Cylinder(r + distance.copysign(distance * r)))
            }
            SurfaceForm::Round(f, Round::Sphere(r)) => {
                SurfaceForm::Round(f, Round::Sphere(r + distance))
            }
            // A ring stays one while its tube does not reach the axis, on either
            // side of its middle.
            SurfaceForm::Round(f, Round::Torus { major, minor, tube })
                if minor < major && (minor + distance).abs() < major =>
            {
                let minor = minor + distance;
                SurfaceForm::Round(f, Round::Torus { major, minor, tube })
            }
            // Parallel surfaces have the same normals, so offsets add up.
            SurfaceForm::Offset(inside, own) => SurfaceForm::Offset(inside, own + distance),
            SurfaceForm::Moved(inside, motion) => {
                let before = motion.offset_before(distance);
                SurfaceForm::Moved(Box::new(inside.set_off(before)), motion)
            }
            form => {
                let inside = Self {
                    form,
                    closes: OnceLock::new(),
                    ..self
                };
                SurfaceForm::Offset(Box::new(inside), distance)
            }
        };
        let mut out = Self::new(form, angle, length, size);
        out.back = back;
        out
    }
    /// Whether the surface's normal is against that of its parameters.
    pub(super) fn faces_back(&self) -> bool {
        self.back
    }
    /// How far a point of the surface is from the axis it turns about.
    pub(super) fn arm(&self, point: V3) -> Option<f64> {
        let frame = match &self.form {
            SurfaceForm::Round(_, Round::Plane | Round::EllipticCylinder(_)) => return None,
            SurfaceForm::Round(frame, _) | SurfaceForm::Revolution(_, frame) => frame,
            SurfaceForm::Moved(surface, motion) => {
                return Some(surface.arm(motion.back(point))? * motion.size.abs());
            }
            SurfaceForm::Offset(surface, _) => return surface.arm(point),
            _ => return None,
        };
        Some(norm(cross(sub(point, frame.o), frame.z)))
    }
    /// The way of the axis that a cone or a ball turns about.
    pub(super) fn axis(&self) -> Option<V3> {
        match &self.form {
            SurfaceForm::Round(frame, Round::Cone { .. } | Round::Sphere(_)) => Some(frame.z),
            SurfaceForm::Moved(surface, motion) => {
                let [from, to] = [[0.0; 3], surface.axis()?].map(|p| motion.point(p));
                unit(sub(to, from))
            }
            _ => None,
        }
    }
    /// The tip of a cone.
    pub(super) fn tip(&self) -> Option<V3> {
        match &self.form {
            SurfaceForm::Round(frame, Round::Cone { r, slope }) => {
                let tip = frame.point([0.0, 0.0, -r / slope]);
                tip.iter().all(|x| x.is_finite()).then_some(tip)
            }
            SurfaceForm::Moved(surface, motion) => Some(motion.point(surface.tip()?)),
            _ => None,
        }
    }
    /// The centre and radius of a ball, and its pole on the side of a place.
    pub(super) fn pole(&self, beside: V3) -> Option<(V3, f64, V3)> {
        match &self.form {
            SurfaceForm::Round(frame, Round::Sphere(r)) => {
                let up = r.abs().copysign(frame.local(beside)[2]);
                Some((frame.o, r.abs(), frame.point([0.0, 0.0, up])))
            }
            SurfaceForm::Moved(surface, motion) => {
                let (centre, radius, pole) = surface.pole(motion.back(beside))?;
                let radius = radius * motion.size.abs();
                Some((motion.point(centre), radius, motion.point(pole)))
            }
            _ => None,
        }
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
        matches!(self.form, SurfaceForm::Round(_, Round::Sphere(_)))
    }
    /// Whether it is a cylinder, a cone, a ball or a ring.
    pub(super) fn is_round(&self) -> bool {
        matches!(&self.form, SurfaceForm::Round(_, round) if *round != Round::Plane)
    }
    pub(super) fn periods(&self) -> [Option<f64>; 2] {
        let turn = Some(std::f64::consts::TAU / self.angle);
        match &self.form {
            SurfaceForm::Round(_, Round::Plane) => [None; 2],
            SurfaceForm::Round(_, Round::Torus { .. }) => [turn; 2],
            SurfaceForm::Round(..) => [turn, None],
            SurfaceForm::Extrusion(curve, _) => [curve.period(), None],
            SurfaceForm::Revolution(curve, _) => [turn, curve.period()],
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.periods(),
            SurfaceForm::Spline(_) | SurfaceForm::Patches(_) => [None; 2],
        }
    }
    /// A whole turn of each parameter that counts angles, also where the
    /// surface has only part of it.
    pub(super) fn turns(&self) -> [Option<f64>; 2] {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => [curve.turn(), None],
            SurfaceForm::Revolution(curve, _) => [self.periods()[0], curve.turn()],
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.turns(),
            _ => self.periods(),
        }
    }
    /// The part of its profile's turn a swept surface has.
    fn arc(&self) -> Option<[f64; 2]> {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) | SurfaceForm::Revolution(curve, _) => curve.arc(),
            _ => None,
        }
    }
    pub(super) fn limits(&self) -> [Option<[f64; 2]>; 2] {
        match &self.form {
            SurfaceForm::Extrusion(curve, _) => [curve.limits(), None],
            SurfaceForm::Revolution(curve, _) => [None, curve.limits()],
            SurfaceForm::Spline(net) => net.domain().map(Some),
            SurfaceForm::Round(_, Round::Sphere(_)) => {
                let pole = (std::f64::consts::FRAC_PI_2 / self.angle).next_down();
                [None, Some([-pole, pole])]
            }
            SurfaceForm::Moved(surface, _) | SurfaceForm::Offset(surface, _) => surface.limits(),
            SurfaceForm::Patches(patches) => {
                let [u, v] = patches.last().map_or([0.0; 2], Patch::end);
                [Some([0.0, u]), Some([0.0, v])]
            }
            SurfaceForm::Round(..) => [None; 2],
        }
    }
    /// The parameters that have no period and end where they start: a closed
    /// spline names one point at both limits.
    pub(super) fn closes(&self, meter: &mut Meter) -> [bool; 2] {
        *self.closes.get_or_init(|| {
            let periods = self.periods();
            let limits = match &self.form {
                // The poles of a sphere are two points.
                SurfaceForm::Round(..) => [None; 2],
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
    pub(super) fn side(&self, curve: &PlainCurve, meter: &mut Meter) -> Option<Side> {
        let (SurfaceForm::Spline(net), CurveForm::Spline(strand)) = (&self.form, &curve.form)
        else {
            return None;
        };
        if curve.run.is_some() {
            return None;
        }
        let (own, row, controls) = (
            strand.net().axis(0),
            strand.net().controls(),
            net.controls(),
        );
        let limits = own.domain();
        let count = own.count();
        let mut found = None;
        for along in 0..2 {
            let (run, across) = (net.axis(along), net.axis(1 - along));
            if run.degree() != own.degree() || run.count() != count {
                continue;
            }
            meter.add(8 * count);
            let same = run.knots() == own.knots();
            let mirrored = run.domain() == limits
                && std::iter::zip(run.knots(), own.knots().iter().rev())
                    .all(|(knot, other)| *knot == limits[0] + limits[1] - other);
            let (knots, last) = (across.knots(), across.count());
            let ends = [
                (0, knots[0], knots[across.degree()]),
                (last - 1, knots[last + across.degree()], knots[last]),
            ];
            for (line, outer, at) in ends {
                if outer != at {
                    continue;
                }
                let control = |index: usize| {
                    &controls[if along == 0 {
                        index * last + line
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
            SurfaceForm::Spline(net) => {
                let [u, v] = [net.axis(0), net.axis(1)];
                u.place(uv[0]) * v.spans().count() + v.place(uv[1])
            }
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
            SurfaceForm::Spline(net) => net.axis(0).spans().count() * net.axis(1).spans().count(),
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
            SurfaceForm::Round(_, Round::Plane) => 24,
            // [`Self::new`] adds the price of what is inside.
            SurfaceForm::Extrusion(..) => 8,
            SurfaceForm::Moved(..) | SurfaceForm::Offset(..) | SurfaceForm::Patches(_) => 64,
            SurfaceForm::Spline(net) => {
                let [m, n] = [0, 1].map(|i| net.axis(i).degree() + 1);
                3 * (m * m + n * n) + 24 * m * n + 56
            }
            _ => 128,
        }
    }
    /// The point and both derivatives, once paid for.
    fn evaluate(&self, uv: [f64; 2], meter: &mut Meter) -> [V3; 3] {
        self.paid(uv, meter)
            .map_or([UNPAID; 3], |jet| [jet.p, jet.d[0], jet.d[1]])
    }
    /// The point with its derivatives, unless the allowance does not hold it.
    fn paid(&self, uv: [f64; 2], meter: &mut Meter) -> Option<Jet> {
        meter.take(self.price).then(|| self.jet(uv))
    }
    /// What one of the file's parameters is in the chart of a round surface.
    fn units(&self, round: &Round) -> [f64; 2] {
        match round {
            Round::Plane => [self.length; 2],
            Round::Sphere(_) | Round::Torus { .. } => [self.angle; 2],
            _ => [self.angle, self.length],
        }
    }
    /// The point with its derivatives. The second ones of an offset are left
    /// out: they need the parent's third.
    fn jet(&self, [u, v]: [f64; 2]) -> Jet {
        match &self.form {
            SurfaceForm::Round(frame, round) => {
                let [a, b] = self.units(round);
                scaled_jet(round.jet(frame, [u * a, v * b]), [a, b])
            }
            SurfaceForm::Spline(net) => net.jet([u, v], AT_KNOT),
            SurfaceForm::Moved(surface, motion) => motion.jet(surface.jet([u, v])),
            SurfaceForm::Patches(patches) => pieces::patch_point(patches, [u, v]),
            SurfaceForm::Extrusion(curve, way) => {
                let jet = curve.jet(u);
                Jet {
                    p: along(jet.p, *way, v),
                    d: [jet.d[0], *way],
                    ..jet
                }
            }
            SurfaceForm::Revolution(curve, f) => {
                let (jet, angle) = (curve.jet(v), self.angle);
                let (sin, cos) = libm::sincos(u * angle);
                let local = |w: V3| [dot(w, f.x), dot(w, f.y), dot(w, f.z)];
                let turn = |[x, y, z]: V3| [cos * x - sin * y, sin * x + cos * y, z];
                // A quarter turn on, which is how a turned point moves.
                let ahead = |[x, y, _]: V3| [-angle * y, angle * x, 0.0];
                let arm = turn(f.local(jet.p));
                let [rise, bend] = [jet.d[0], jet.dd[0]].map(|w| turn(local(w)));
                Jet {
                    p: f.point(arm),
                    d: [ahead(arm), rise].map(|w| f.vector(w)),
                    dd: [ahead(ahead(arm)), ahead(rise), bend].map(|w| f.vector(w)),
                }
            }
            SurfaceForm::Offset(surface, distance) => {
                let jet = surface.jet([u, v]);
                let [du, dv] = jet.d;
                let [uu, between, vv] = jet.dd;
                let changes = [
                    add(cross(uu, dv), cross(du, between)),
                    add(cross(between, dv), cross(du, vv)),
                ];
                let across = cross(du, dv);
                if let Some(normal) = shrunk_normal([u, v], surface.limits(), across, changes) {
                    return Jet {
                        p: along(jet.p, normal, *distance),
                        ..jet
                    };
                }
                let Some((normal, turns)) = turning(across, changes) else {
                    return jet;
                };
                Jet {
                    p: along(jet.p, normal, *distance),
                    d: [0, 1].map(|i| along(jet.d[i], turns[i], *distance)),
                    ..Jet::default()
                }
            }
        }
    }
    /// The steps a point costs.
    pub(super) fn price(&self) -> u64 {
        self.price
    }
    /// A point whose price the caller has taken, and what binary64 loses there.
    pub(super) fn placed(&self, uv: [f64; 2]) -> (V3, f64) {
        let point = self.jet(uv).p;
        (point, self.rounding(point))
    }
    /// The unit normal of the surface's own parameters. `None` where one of them
    /// stands still or both go one way.
    pub(super) fn normal(&self, uv: [f64; 2], meter: &mut Meter) -> Option<V3> {
        let [_, along, over] = self.evaluate(uv, meter);
        let normal = cross(along, over);
        let flat = norm(normal) <= 1e-12 * norm(along) * norm(over);
        if flat { None } else { unit(normal) }
    }
    /// How fast the point moves with each parameter.
    pub(super) fn speeds(&self, uv: [f64; 2], meter: &mut Meter) -> [f64; 2] {
        let [_, du, dv] = self.evaluate(uv, meter);
        [norm(du), norm(dv)]
    }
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
            SurfaceForm::Round(_, Round::Plane) => true,
            SurfaceForm::Round(..) => d.contains(&0.0),
            _ => false,
        }
    }

    /// A bound on what binary64 loses at a point of the surface.
    pub(super) fn rounding(&self, point: V3) -> f64 {
        rounding(self.size + norm(point))
    }

    /// The nearest point to `target`. `seed` is where the point before it
    /// was found, which also chooses the sheet of a periodic parameter.
    pub(super) fn project(&self, target: V3, seed: Option<[f64; 2]>, meter: &mut Meter) -> Nearest {
        match &self.form {
            SurfaceForm::Round(frame, round) => {
                meter.add(64);
                let units = self.units(round);
                let near = seed.map_or(0.0, |seed| seed[0] * units[0]);
                let foot = round.foot(frame.local(target), AXIS_MM, near);
                let uv = self.align([foot[0] / units[0], foot[1] / units[1]], seed);
                Nearest {
                    uv,
                    point: self.evaluate(uv, meter)[0],
                    settled: true,
                }
            }
            // It keeps the parameters of the surface inside.
            SurfaceForm::Moved(surface, motion) => {
                let found = surface.project(motion.back(target), seed, meter);
                Nearest {
                    point: motion.point(found.point),
                    ..found
                }
            }
            _ => match self.nearest(target, seed, meter) {
                Some(found) => {
                    let own = self.unfolded(found.uv, seed, meter);
                    let uv = self.align(own, seed);
                    Nearest {
                        uv,
                        point: found.p,
                        settled: found.settled,
                    }
                }
                None => Nearest {
                    uv: seed.unwrap_or_default(),
                    point: UNPAID,
                    settled: false,
                },
            },
        }
    }
    /// The parameters of a point on the half of a folded profile that the surface is of.
    /// A search that starts on the other half stays there: the file has its trims so.
    fn unfolded(&self, uv: [f64; 2], seed: Option<[f64; 2]>, meter: &mut Meter) -> [f64; 2] {
        let SurfaceForm::Revolution(curve, f) = &self.form else {
            return uv;
        };
        let [u, v] = uv;
        let Some(fold) = curve
            .fold
            .filter(|fold| !fold.has(v) && seed.is_none_or(|seed| fold.has(seed[1])))
        else {
            return uv;
        };
        let other = 2.0 * fold.at - v;
        // Half a turn on, but for a line that goes past the axis.
        let mut angle = |t: f64| {
            let [x, y, _] = f.local(curve.evaluate(t, meter)[0]);
            libm::atan2(y, x)
        };
        [u + (angle(v) - angle(other)) / self.angle, other]
    }
    /// Where steps from a place lead. `None` once they are not paid for.
    fn climb(&self, target: V3, start: [f64; 2], meter: &mut Meter) -> Option<Climb> {
        let stop = rounding(self.size + norm(target));
        climb(
            |uv| {
                meter.add(64);
                self.paid(uv, meter)
            },
            target,
            start,
            self.limits(),
            [false; 2],
            stop,
        )
    }
}

/// A chart's derivatives by parameters that count otherwise.
fn scaled_jet(jet: Jet, [a, b]: [f64; 2]) -> Jet {
    let ([du, dv], [uu, uv, vv]) = (jet.d, jet.dd);
    Jet {
        d: [scale(du, a), scale(dv, b)],
        dd: [scale(uu, a * a), scale(uv, a * b), scale(vv, b * b)],
        ..jet
    }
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
        o: origin,
        x,
        y: cross(z, x),
        z,
    })
}

/// The curves and the surfaces read for a body.
#[derive(Default)]
pub(super) struct Held {
    curves: BTreeMap<EntityId, Option<Arc<PlainCurve>>>,
    surfaces: BTreeMap<EntityId, Option<Arc<PlainSurface>>>,
}

/// Reads one file's carriers, each once.
pub(crate) struct PlainReader<'a> {
    source: &'a ParsedStep,
    length: f64,
    angle: f64,
    held: Held,
    /// The curves and surfaces it has read and given away.
    past: [BTreeSet<EntityId>; 2],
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
            held: Held::default(),
            past: Default::default(),
        }
    }
    pub(super) fn source(&self) -> &'a ParsedStep {
        self.source
    }
    /// Goes on with what was read before, and gives away what it holds.
    pub(super) fn swap(&mut self, held: Held) -> Held {
        self.past[0].extend(self.held.curves.keys());
        self.past[1].extend(self.held.surfaces.keys());
        std::mem::replace(&mut self.held, held)
    }
    /// The physical curves and surfaces it has read.
    pub(super) fn into_read(mut self) -> [BTreeSet<EntityId>; 2] {
        self.swap(Held::default());
        self.past
    }

    pub(super) fn curve(
        &mut self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainCurve>>, Error> {
        if let Some(curve) = self.held.curves.get(&entity) {
            return Ok(curve.clone());
        }
        let curve = self
            .read_curve(entity, 0, dec)?
            .map(|curve| Arc::new(curve.whole()));
        self.held.curves.insert(entity, curve.clone());
        Ok(curve)
    }
    /// The curve an edge of a body lies on.
    pub(super) fn curve_of(
        &mut self,
        edge: &super::TolerantEdge,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainCurve>>, Error> {
        match edge.source_curve(self.source, dec)? {
            Some(entity) => self.curve(entity, dec),
            None => Ok(PlainCurve::recognized(&edge.curve).map(Arc::new)),
        }
    }
    pub(super) fn surface(
        &mut self,
        entity: EntityId,
        dec: &mut Decider,
    ) -> Result<Option<Arc<PlainSurface>>, Error> {
        if let Some(surface) = self.held.surfaces.get(&entity) {
            return Ok(surface.clone());
        }
        let surface = self.read_surface(entity, 0, dec)?.map(Arc::new);
        self.held.surfaces.insert(entity, surface.clone());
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
        let conic = |placement: EntityId,
                     sizes: [&Rational; 2],
                     kind: fn([f64; 2]) -> Conic,
                     dec: &mut Decider| {
            let sizes = sizes.map(|size| size.to_f64_nearest() * length);
            Ok::<_, Error>(self.placement(placement, length, dec)?.map(|frame| {
                (
                    norm(frame.o) + sizes[0].abs().max(sizes[1].abs()),
                    CurveForm::Conic(frame, kind(sizes)),
                )
            }))
        };
        // What one of the file's parameters is in a conic's own.
        let mut rate = 1.0;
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
                rate = self.angle;
                match conic(placement, [&radius, &radius], Conic::Ellipse, dec)? {
                    Some(read) => read,
                    None => return Ok(None),
                }
            }
            SourceCurve::Ellipse(placement, a, b) => {
                rate = self.angle;
                match conic(placement, [&a, &b], Conic::Ellipse, dec)? {
                    Some(read) => read,
                    None => return Ok(None),
                }
            }
            SourceCurve::Hyperbola(placement, a, b) => {
                match conic(placement, [&a, &b], Conic::Hyperbola, dec)? {
                    Some(read) => read,
                    None => return Ok(None),
                }
            }
            SourceCurve::BSpline(spline) => {
                let SplineCurve {
                    degree,
                    controls,
                    weights,
                    knots,
                    ..
                } = *spline;
                let Some((knots, kept)) = read_knots(degree, &knots, controls.len(), dec)? else {
                    return Ok(None);
                };
                let (controls, weights) = (keep(&controls, &kept), keep_weights(weights, &kept));
                let weights = weights.as_deref();
                let Some((size, controls)) = self.controls(&controls, weights, length, dec)? else {
                    return Ok(None);
                };
                let Some(strand) = Strand::new(degree, knots, controls) else {
                    return Ok(None);
                };
                (size, CurveForm::Spline(strand))
            }
            SourceCurve::Polyline(points) if points.len() > 1 => {
                // Its parameter counts the points.
                let last = points.len() - 1;
                let knots = (0..points.len() + 2)
                    .map(|index| index.saturating_sub(1).min(last) as f64)
                    .collect();
                let Some((size, controls)) = self.controls(&points, None, length, dec)? else {
                    return Ok(None);
                };
                let Some(strand) = Strand::new(1, knots, controls) else {
                    return Ok(None);
                };
                (size, CurveForm::Spline(strand))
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
                return Ok(Some(PlainCurve::composite(parts)));
            }
            SourceCurve::Parabola(placement, focal) => {
                let focal = focal.to_f64_nearest() * length;
                let Some(frame) = self.placement(placement, length, dec)? else {
                    return Ok(None);
                };
                // The readers count its height over the axis.
                rate = length / (2.0 * focal);
                (
                    norm(frame.o) + focal.abs(),
                    CurveForm::Conic(frame, Conic::Parabola(focal)),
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
                    motion.size.abs() * curve.size + norm(motion.frame.o),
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
        let mut curve = PlainCurve::new(form, rate, size);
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
        let frame = Frame { o: origin, x, y, z };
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
                (norm(frame.o), SurfaceForm::Round(frame, Round::Plane))
            }
            (SourceSurface::Cylinder(_, radius), Some(frame)) => (
                norm(frame.o) + mm(radius).abs(),
                SurfaceForm::Round(frame, Round::Cylinder(mm(radius))),
            ),
            (SourceSurface::Cone(_, radius, angle), Some(frame)) => {
                let slope = libm::tan(angle.to_f64_nearest() * self.angle);
                if !slope.is_finite() {
                    return Ok(None);
                }
                (
                    norm(frame.o) + mm(radius).abs(),
                    SurfaceForm::Round(
                        frame,
                        Round::Cone {
                            r: mm(radius),
                            slope,
                        },
                    ),
                )
            }
            (SourceSurface::Sphere(_, radius), Some(frame)) => (
                norm(frame.o) + mm(radius).abs(),
                SurfaceForm::Round(frame, Round::Sphere(mm(radius))),
            ),
            (SourceSurface::Torus(_, major, minor, part), Some(frame)) => {
                let radii = rules::ring_radii(major, minor);
                let [major, minor] = radii.each_ref().map(mm);
                (
                    norm(frame.o) + major + minor,
                    SurfaceForm::Round(
                        frame,
                        Round::Torus {
                            major,
                            minor,
                            tube: match part {
                                RingPart::Whole => Tube::Whole,
                                RingPart::Outer => Tube::Outer,
                                RingPart::Inner => Tube::Inner,
                            },
                        },
                    ),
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
                curve.run = curve.run.or(half);
                curve.fold = curve.fold_about(origin, axis, &mut meter);
                meter.charge(dec)?;
                curve.stretches = OnceLock::new();
                let Some(about) = frame(origin, axis, None) else {
                    return Ok(None);
                };
                (
                    curve.size + norm(origin),
                    SurfaceForm::Revolution(Arc::new(curve), about),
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
                    read_knots(degree[0], &knots[0], count[0], dec)?,
                    read_knots(degree[1], &knots[1], count[1], dec)?,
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
                let Some(net) = Net::new(*degree, [u, v], controls) else {
                    return Ok(None);
                };
                (size, SurfaceForm::Spline(net))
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
                    motion.size.abs() * surface.size + norm(motion.frame.o),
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
                let mut surface = surface.set_off(distance);
                surface.back ^= stack.back;
                return Ok(surface.size.is_finite().then_some(surface));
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
        let knots = |degree: usize, count: usize| -> Vec<f64> {
            (0..count + degree + 1)
                .map(|i| i.saturating_sub(degree).min(count - degree) as f64)
                .collect()
        };
        let turn = |index: usize, radius: f64| {
            let (sin, cos) = libm::sincos(index as f64 * std::f64::consts::TAU / 8.0);
            [radius * cos, radius * sin, 0.05 * index as f64, 1.0]
        };
        let ridge: Vec<[f64; 4]> = (0..count).map(|index| turn(index, 5.0)).collect();
        let root = (0..count).map(|index| turn(index, 4.0));
        let ribbon = ridge.iter().copied().chain(root).collect();
        let curve = PlainCurve::new(
            CurveForm::Spline(Strand::new(3, knots(3, count), ridge).unwrap()),
            1.0,
            20.0,
        );
        let net = Net::new([1, 3], [knots(1, 2), knots(3, count)], ribbon).unwrap();
        let form = SurfaceForm::Spline(net);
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

    /// A side of a surface that is all one point has no normal of its own. An offset is
    /// as far from it there as anywhere, and keeps to it from inside.
    #[test]
    fn an_offset_keeps_its_distance_where_a_side_is_one_point() {
        use catallax_shapes::binary64;
        // A bent sail with a corner for each of two sides.
        let across = [[0.0, 1.0], [1.0, 0.8], [2.0, 0.8], [3.0, 1.0]];
        let points = across.iter().enumerate().flat_map(|(k, [x, z])| {
            let wide = [0.0, 1.0, 1.5, 0.0][k];
            [[*x, wide, *z, 1.0], [*x, -wide, *z + 0.3 * wide, 1.0]]
        });
        let ends = |degree: usize| [vec![0.0; degree + 1], vec![1.0; degree + 1]].concat();
        let points: Vec<[f64; 4]> = points.collect();
        let net = || Net::new([3, 1], [ends(3), ends(1)], points.clone()).unwrap();
        let sail = || PlainSurface::new(SurfaceForm::Spline(net()), 1.0, 1.0, 4.0);
        // The same in the one solid model.
        let form = binary64::SurfaceForm::Spline(net(), [None; 2]);
        let form = binary64::SurfaceForm::Offset(Box::new(form), 0.05);
        let (sail, offset) = (sail(), sail().set_off(0.05));
        let meter = &mut Meter::default();
        for u in [0.0, 1.0] {
            for v in [0.0, 0.4, 1.0] {
                let [own, ..] = sail.evaluate([u, v], meter);
                let [at, ..] = offset.evaluate([u, v], meter);
                assert!((norm(sub(at, own)) - 0.05).abs() < 1e-12, "{u} {v}");
                assert!(norm(sub(at, form.point([u, v]))) < 1e-12, "{u} {v}");
                let [beside, ..] = offset.evaluate([(u - 1e-7f64).abs(), v], meter);
                assert!(norm(sub(at, beside)) < 1e-5, "{u} {v}");
            }
        }
    }

    /// Offsets of a surface add up to one, under a copy and over it, and a point
    /// is worked out only if the allowance holds its price.
    #[test]
    fn a_point_the_allowance_does_not_hold_is_not_worked_out() {
        let plane = || PlainSurface::plane([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]).unwrap();
        // A copy twice the size whose third axis is mirrored.
        let motion = Motion {
            frame: Frame {
                o: [0.0, 0.0, 5.0],
                x: [1.0, 0.0, 0.0],
                y: [0.0, 1.0, 0.0],
                z: [0.0, 0.0, -1.0],
            },
            size: 2.0,
        };
        let copy = |inside: PlainSurface| {
            PlainSurface::new(SurfaceForm::Moved(Box::new(inside), motion), 1.0, 1.0, 1.0)
        };
        let stack = (0..32).fold(plane(), |inside, _| inside.set_off(0.5));
        // Off the copy, the way its own parameters turn, which is up.
        let over = copy(plane()).set_off(0.5).set_off(1.5);
        let read = |surface: &PlainSurface, budget: u64| {
            catallax_numbers::with_operation_budget(budget, || {
                let mut meter = Meter::default();
                let [point, ..] = surface.evaluate([1.0, 2.0], &mut meter);
                (point, meter.charge(&mut Decider::default()).is_ok())
            })
        };
        assert_eq!(read(&stack, 10).0, ([1.0, 2.0, 16.0], true));
        assert_eq!(read(&over, 10).0, ([2.0, 4.0, 7.0], true));
        let ((point, paid), work) = read(&over, 0);
        assert!(point.iter().all(|x| x.is_nan()) && !paid && work.exhausted);
    }

    /// The four sides of a net, each way round, are found where a search finds
    /// them. A curve one control off, and one that is two sides, are not.
    #[test]
    fn a_side_of_a_spline_surface_is_known_without_a_search() {
        let knots = |degree: usize, inner: &[f64]| -> Vec<f64> {
            std::iter::repeat_n(0.0, degree + 1)
                .chain(inner.iter().copied())
                .chain(std::iter::repeat_n(4.0, degree + 1))
                .collect()
        };
        let axes = || [knots(3, &[1.0, 1.5]), knots(2, &[2.0, 2.0])];
        let made = |controls: Vec<[f64; 4]>| {
            let net = Net::new([3, 2], axes(), controls).unwrap();
            PlainSurface::new(SurfaceForm::Spline(net), 1.0, 1.0, 10.0)
        };
        let spline = |degree: usize, knots: Vec<f64>, controls: Vec<[f64; 4]>| {
            let strand = Strand::new(degree, knots, controls).unwrap();
            PlainCurve::new(CurveForm::Spline(strand), 1.0, 10.0)
        };
        let net: Vec<[f64; 4]> = (0..30)
            .map(|at| {
                let (i, j) = ((at / 5) as f64, (at % 5) as f64);
                let weight = 1.0 + 0.1 * j;
                [i, j + 0.1 * i * i, 0.3 * i * j].map(|x| x * weight)
            })
            .zip(0..)
            .map(|([x, y, z], at)| [x, y, z, 1.0 + 0.1 * f64::from(at % 5)])
            .collect();
        let surface = made(net.clone());
        let mirror =
            |knots: &[f64]| -> Vec<f64> { knots.iter().rev().map(|knot| 4.0 - knot).collect() };
        let mut meter = Meter::default();
        for (along, line) in [(0, 0), (0, 4), (1, 0), (1, 5)] {
            let row: Vec<[f64; 4]> = if along == 0 {
                (0..6).map(|i| net[5 * i + line]).collect()
            } else {
                (0..5).map(|j| net[5 * line + j]).collect()
            };
            let own = axes()[along].clone();
            let degree = [3, 2][along];
            for backwards in [false, true] {
                let curve = if backwards {
                    let turned = row.iter().rev().copied().collect();
                    spline(degree, mirror(&own), turned)
                } else {
                    spline(degree, own.clone(), row.clone())
                };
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
            let curve = spline(degree, own, off);
            assert!(surface.side(&curve, &mut meter).is_none());
        }
        let mut tube = net.clone();
        for i in 0..6 {
            tube[5 * i + 4] = tube[5 * i];
        }
        let row = (0..6).map(|i| net[5 * i]).collect();
        let [u, _] = axes();
        let curve = spline(3, u, row);
        let tube = made(tube);
        assert!(tube.side(&curve, &mut meter).is_none());
    }

    /// How far a point is from an enclosure of the exact one.
    fn off(point: V3, truth: &[catallax_numbers::Ball; 3]) -> f64 {
        norm(sub(
            point,
            truth.each_ref().map(|value| value.mid().to_f64_nearest()),
        ))
    }
    fn at(t: f64) -> [Rational; 2] {
        let t = Rational::from_f64_exact(t).unwrap();
        [t.clone(), t]
    }

    /// Every way a file writes a curve or a surface: the points are where exact
    /// arithmetic on the file's numbers puts the same parameters, in the same
    /// span, at random places. The slopes are what small steps show, and a
    /// point set off the carrier finds its way back.
    #[test]
    fn every_form_of_a_file_is_where_exact_arithmetic_puts_it() {
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(SOURCE.as_bytes(), &mut dec).unwrap();
        let inch = Rational::parse("25.4").unwrap();
        let angles = AngleUnit::Degrees;
        let mut reader = PlainReader::new(&parsed, &inch, &angles);
        let mut meter = Meter::default();
        let mut state = 7_u64;
        let mut dice = |[low, high]: [f64; 2]| {
            state = state
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            low + (high - low) * (state >> 11) as f64 / (1u64 << 53) as f64
        };
        for entity in (30..=37).chain(50..=54) {
            let plain = reader.curve(entity, &mut dec).unwrap().unwrap();
            let charts = parsed
                .curve_charts(entity, &inch, angles.clone(), &mut dec)
                .unwrap();
            let range = match entity {
                30 | 33 | 50 => [-1.0, 1.5],
                _ => plain.limits().unwrap_or([0.0, 360.0]),
            };
            for step in 0..40 {
                let t = if step < 2 { range[step] } else { dice(range) };
                let (point, _) = plain.point(t, &mut meter);
                let chart = &charts[plain.chart(t)];
                let truth = chart.evaluate_box(&[at(t)], 128, &mut dec).unwrap();
                assert!(off(point, &truth) < 1e-10, "#{entity} at {t}");
                let back = plain.project(point, &mut meter);
                let found = plain.point(back, &mut meter).0;
                assert!(norm(sub(found, point)) < 1e-9, "#{entity} at {t}: {back}");
            }
        }
        for entity in (40..=48).chain(60..=63) {
            let plain = reader.surface(entity, &mut dec).unwrap().unwrap();
            let charts = parsed
                .surface_charts(entity, &inch, angles.clone(), &mut dec)
                .unwrap();
            let ranges = match entity {
                40 => [[-2.0, 3.0]; 2],
                41 | 42 | 61 => [[0.0, 350.0], [-1.0, 3.0]],
                63 => [[0.0, 90.0], [0.0, 2.0]],
                43 => [[0.0, 350.0], [-80.0, 80.0]],
                44 | 60 => [[0.0, 350.0]; 2],
                _ => [plain.limits()[0], plain.limits()[1]].map(|r| r.unwrap_or([-1.0, 200.0])),
            };
            for _ in 0..60 {
                let uv = ranges.map(&mut dice);
                let [point, along, over] = plain.evaluate(uv, &mut meter);
                let chart = &charts[plain.chart(uv)];
                let truth = chart.evaluate_box(&uv.map(at), 128, &mut dec).unwrap();
                assert!(off(point, &truth) < 1e-10, "#{entity} at {uv:?}");
                // Each derivative is the change over a small step.
                for (axis, slope) in [along, over].into_iter().enumerate() {
                    let mut beside = uv;
                    let middle = 0.5 * (ranges[axis][0] + ranges[axis][1]);
                    let step = if uv[axis] < middle { 1e-6 } else { -1e-6 };
                    beside[axis] += step;
                    if plain.chart(beside) != plain.chart(uv) {
                        continue;
                    }
                    let change = scale(
                        sub(plain.evaluate(beside, &mut meter)[0], point),
                        1.0 / step,
                    );
                    assert!(
                        norm(sub(change, slope)) < 1e-3 * (1.0 + norm(slope)),
                        "#{entity} slope {axis} at {uv:?}"
                    );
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

    /// A ring set off by any distance, as far as past the middle of its tube and
    /// past its own axis, has every point of its own at no distance.
    #[test]
    fn a_ring_set_off_past_its_middle_finds_its_own_points() {
        let mut meter = Meter::default();
        let frame = Frame {
            o: [4.0, -2.0, 7.0],
            x: [0.6, 0.8, 0.0],
            y: [-0.8, 0.6, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        for by in [-0.5, -1.0, -1.5, -3.5, -4.5, 0.5, 1.9, 2.0, 2.5] {
            let (major, minor, tube) = (3.0, 1.0, Tube::Whole);
            let round = Round::Torus { major, minor, tube };
            let ring = PlainSurface::new(SurfaceForm::Round(frame, round), 1.0, 1.0, 12.0);
            let ring = ring.set_off(by);
            for i in 0..24 {
                for j in 0..24 {
                    let uv = [f64::from(i), f64::from(j)].map(|k| 0.26 * k);
                    let p = ring.evaluate(uv, &mut meter)[0];
                    let found = ring.project(p, None, &mut meter);
                    let gap = norm(sub(found.point, p));
                    assert!(gap < 1e-9, "{by} at {uv:?}: {gap:e}");
                }
            }
        }
    }

    /// No place of a grid is nearer to a far point than the one found, on every
    /// kind of surface that has no formula for it.
    #[test]
    fn no_place_of_a_swept_or_offset_surface_is_nearer() {
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(SOURCE.as_bytes(), &mut dec).unwrap();
        let inch = Rational::parse("25.4").unwrap();
        let mut reader = PlainReader::new(&parsed, &inch, &AngleUnit::Degrees);
        let mut meter = Meter::default();
        for entity in [45, 46, 47, 48, 60, 61, 62] {
            let plain = reader.surface(entity, &mut dec).unwrap().unwrap();
            let ranges = [0, 1].map(|axis| {
                plain.limits()[axis]
                    .or(plain.periods()[axis].map(|turn| [0.0, turn]))
                    .unwrap_or([-40.0, 40.0])
            });
            for turn in 0..12 {
                let (sin, cos) = libm::sincos(f64::from(turn) * 1.7);
                let long = 30.0 + 25.0 * f64::from(turn);
                let target = [long * cos, long * sin, 20.0 * f64::from(turn - 5)];
                let found = plain.project(target, None, &mut meter);
                let gap = norm(sub(found.point, target));
                let mut seen = f64::INFINITY;
                for i in 0..=120 {
                    for j in 0..=120 {
                        let uv = [(0, i), (1, j)].map(|(axis, k)| {
                            let [low, high]: [f64; 2] = ranges[axis];
                            low + (high - low) * f64::from(k) / 120.0
                        });
                        let there = plain.evaluate(uv, &mut meter)[0];
                        seen = seen.min(norm(sub(there, target)));
                    }
                }
                assert!(
                    gap <= seen + 1e-9,
                    "#{entity} from {target:?}: {gap} over {seen}"
                );
            }
        }
    }
}
