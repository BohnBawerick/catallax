//! Source carriers by their own parameters, with the place each fit is at.
//!
//! What a carrier is at a parameter, and which parameter is nearest a point,
//! the binary64 reader works out ([`super::plain`]). These types add what the
//! measured passes, the STEP writer and the display ask beside that: which of
//! a carrier's spans a place is in, whether a parameter is on the carrier at
//! all, and how far a fit is from its point. They confer no exact-model
//! authority.

use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use libm::hypot;
use serde::Serialize;

use super::Error;
use super::plain::{Meter, PlainCurve, PlainReader, PlainSurface};
use crate::geometry_source::{
    AngleUnit, Curve, EntityId, Geometry, MappingError, ParsedStep, rules,
};

/// How far past a border a point may be and count as on it, over the width of
/// the surface there.
const PAST_BORDER: f64 = 1e-6;

/// How near the ends of a curve are where it closes, in millimetres. The
/// binary64 reader asks the same.
pub(super) const CLOSES_MM: f64 = 1e-4;

/// A place on a carrier, in original source parameters.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeLocation {
    /// Which of the carrier's knot spans or pieces holds it.
    pub chart: usize,
    /// The second coordinate is zero for a physical curve.
    pub parameters: [f64; 2],
}

/// One evaluated physical sample, not a whole-domain deviation bound.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeSample {
    /// Cartesian position in millimetres.
    pub point_mm: [f64; 3],
    /// What binary64 may have lost in it.
    pub uncertainty_mm: f64,
}

/// A sampled fit. The residual is not asserted to be the nearest distance.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeProjection {
    /// Chosen source parameters and chart.
    pub location: NativeLocation,
    /// Actual evaluation at the chosen parameters.
    pub sample: NativeSample,
    /// Observed distance plus this evaluation's uncertainty, in millimetres.
    pub residual_mm: f64,
    /// Whether the sampled residual reached the numerical stopping width.
    pub converged: bool,
    /// Whether the search ended at a nearest point: the residual is then the
    /// gap there. A search that ended anywhere else still found a point of the
    /// carrier, so its residual is only an upper bound on the gap.
    #[serde(skip)]
    pub settled: bool,
}

impl NativeLocation {
    /// Whether both name the same span and the same parameter bits, so a
    /// sample at either is the same sample.
    pub(crate) fn same(&self, other: &Self) -> bool {
        self.chart == other.chart
            && self.parameters.map(f64::to_bits) == other.parameters.map(f64::to_bits)
    }
}

fn broken(detail: &str) -> Error {
    Refusal::new("import.tolerant-broken-geometry", detail).into()
}

pub(super) fn mapped(error: MappingError) -> Error {
    match error {
        MappingError::Source(error) => error.into(),
        MappingError::Geometry(error) => error.into(),
    }
}

pub(super) fn control(error: &Error) -> bool {
    match error {
        Error::Source(crate::ImportRefusal::ResourceLimit) => true,
        Error::Numerical(error) => {
            error.code.contains("budget")
                || error.code.contains("deadline")
                || error.code.contains("precision-limit")
        }
        _ => false,
    }
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2])
}

fn projection_stopping(target: [f64; 3]) -> f64 {
    1e-7 + 32.0 * f64::EPSILON * target.iter().map(|x| x.abs()).fold(1.0, f64::max)
}

/// A station on a closed parameter range, in either traversal direction.
pub(crate) fn sample_station([start, end]: [f64; 2], station: usize, stations: usize) -> f64 {
    let width = end - start;
    let parameter = start + width * station as f64 / stations as f64;
    let parameter = if parameter.is_finite() {
        parameter
    } else {
        let fraction = station as f64 / stations as f64;
        if width.is_finite() {
            start + width * fraction
        } else {
            start * (1.0 - fraction) + end * fraction
        }
    };
    rules::held(parameter, [start.min(end), start.max(end)])
}

/// A parameter where the carrier has it: on the turn of an arc, and on a
/// border it is past by no more than an edge's own error. `None` past that.
fn placed(t: f64, limits: Option<[f64; 2]>, turn: Option<f64>, past: f64) -> Option<f64> {
    let Some([low, high]) = limits else {
        return t.is_finite().then_some(t);
    };
    let t = turn.map_or(t, |turn| rules::same_place([low, high], t, turn));
    let held = rules::held(t, [low, high]);
    ((held - t).abs() <= past * (high - low)).then_some(held)
}

/// A point the reader worked out, once its work is charged.
fn sampled(
    point_mm: [f64; 3],
    uncertainty_mm: f64,
    meter: &mut Meter,
    dec: &mut Decider,
) -> Result<NativeSample, Error> {
    dec.check_deadline()?;
    dec.charge_work(1)?;
    meter.charge(dec)?;
    if point_mm.iter().any(|value| !value.is_finite()) || !uncertainty_mm.is_finite() {
        return Err(broken("source carrier sample has non-finite coordinates"));
    }
    Ok(NativeSample {
        point_mm,
        uncertainty_mm,
    })
}

fn projected(
    target: [f64; 3],
    location: NativeLocation,
    sample: NativeSample,
    settled: bool,
) -> NativeProjection {
    let residual_mm = distance(sample.point_mm, target) + sample.uncertainty_mm;
    let converged = residual_mm <= projection_stopping(target);
    NativeProjection {
        location,
        sample,
        residual_mm,
        converged,
        settled: settled || converged,
    }
}

fn check_target(target: [f64; 3]) -> Result<(), Error> {
    if target.iter().any(|value| !value.is_finite()) {
        return Err(broken("projection target is not finite"));
    }
    Ok(())
}

/// A physical source surface with sampled UV fitting, not an embedding proof.
#[derive(Clone, Debug)]
pub struct NativeSurface {
    source: EntityId,
    plain: Arc<PlainSurface>,
    period: f64,
}

impl NativeSurface {
    /// Reads a source surface without any whole-domain topology admission.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let reader = &mut PlainReader::new(source, length_mm, &angles);
        Self::read(reader, entity, &angles, dec)
    }
    /// The surface as `reader` has it.
    pub(super) fn read(
        reader: &mut PlainReader<'_>,
        entity: EntityId,
        angles: &AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let plain = reader
            .surface(entity, dec)?
            .ok_or_else(|| broken("the surface has no form that can be evaluated"))?;
        Ok(Self {
            source: entity,
            plain,
            period: turn(angles),
        })
    }
    /// The centre and radius of a ball in millimetres, and the way of its axis.
    pub(crate) fn ball(&self) -> Option<([f64; 3], f64, [f64; 3])> {
        let (centre, radius, _) = self.plain.pole([0.0; 3])?;
        Some((centre, radius, self.plain.axis()?))
    }
    /// Whether the source surface's normal is against that of its u and v, as
    /// a face's own sense must be read: a trim can turn a surface over and
    /// keeps its parameters.
    pub fn faces_back(&self) -> bool {
        self.plain.faces_back()
    }
    /// Original source surface identity.
    pub fn source(&self) -> EntityId {
        self.source
    }
    /// The parameters the surface has along each axis, where they end.
    pub fn limits(&self) -> [Option<[f64; 2]>; 2] {
        self.plain.limits()
    }
    /// The places along one parameter where the surface's own description lets it
    /// turn sharply, all the way across: knots that hold no more than the point,
    /// and the borders of patches. It need not turn there.
    pub fn corners(&self, axis: usize) -> Vec<f64> {
        self.plain.corners(axis)
    }
    /// Angular period in the source's plane-angle unit.
    pub fn angular_period(&self) -> f64 {
        self.period
    }
    /// Known angular periods in original source UV units. A closed spline
    /// declaration alone does not authorize a periodic parameter extension.
    pub fn periods(&self) -> [Option<f64>; 2] {
        self.plain.periods()
    }
    /// A whole turn of each parameter that counts angles, also where the
    /// surface has only part of it.
    pub(crate) fn turns(&self) -> [Option<f64>; 2] {
        self.plain.turns()
    }
    /// The limits of each parameter that counts no angles, if it ends.
    pub(crate) fn unturned_limits(&self) -> [Option<[f64; 2]>; 2] {
        let (limits, turns) = (self.limits(), self.turns());
        std::array::from_fn(|axis| limits[axis].filter(|_| turns[axis].is_none()))
    }
    /// Whether the surface ends where it starts along a parameter with limits.
    pub(crate) fn closes(&self, axis: usize, dec: &mut Decider) -> Result<bool, Error> {
        let mut meter = Meter::default();
        let closes = self.plain.closes(&mut meter);
        meter.charge(dec)?;
        Ok(closes[axis])
    }
    /// Keep equivalent periodic UV on one sheet. Without a reference that is the
    /// first, from zero. An arc has one sheet, and a parameter that only
    /// rounding put past a limit is that limit.
    pub fn align_parameters(&self, parameters: [f64; 2], reference: Option<[f64; 2]>) -> [f64; 2] {
        let (limits, turns) = (self.limits(), self.turns());
        let on_arcs = std::array::from_fn(|axis| match (limits[axis], turns[axis]) {
            (Some(limits), Some(turn)) => rules::same_place(limits, parameters[axis], turn),
            _ => parameters[axis],
        });
        self.plain.align(on_arcs, reference)
    }
    fn placed(&self, parameters: [f64; 2], past: f64) -> Result<NativeLocation, Error> {
        let (limits, turns) = (self.limits(), self.turns());
        let [u, v] = [0, 1].map(|axis| placed(parameters[axis], limits[axis], turns[axis], past));
        let (Some(u), Some(v)) = (u, v) else {
            return Err(broken("parameters are outside every native source chart"));
        };
        Ok(NativeLocation {
            chart: self.plain.chart([u, v]),
            parameters: [u, v],
        })
    }
    /// Resolve original source UV to its native knot span. An edge lies on its
    /// face to a tolerance, and one along a border of the surface may be that
    /// much past it. The point it means is on the border.
    pub fn location(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        self.placed(parameters, PAST_BORDER)
    }
    /// [`Self::location`], for a parameter that a u/v curve along a border
    /// puts outside the surface by no more than its fit: the border's own.
    pub(super) fn location_at_border(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        self.location(parameters).or_else(|refusal| {
            let limits = self.limits();
            let held: [f64; 2] = std::array::from_fn(|axis| {
                limits[axis].map_or(parameters[axis], |limits| {
                    rules::held(parameters[axis], limits)
                })
            });
            let near = (0..2).all(|axis| {
                (held[axis] - parameters[axis]).abs() <= 1e-7 * (1.0 + parameters[axis].abs())
            });
            if near {
                self.location(held)
            } else {
                Err(refusal)
            }
        })
    }
    /// One physical sample in original source UV.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        let mut meter = Meter::default();
        let point = self.plain.point(location.parameters, &mut meter);
        sampled(point, self.plain.rounding(point), &mut meter, dec)
    }
    /// Normal direction at one sample. `None` where the parameters collapse; it
    /// is not a whole-face regularity theorem.
    pub fn sampled_normal(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 3]>, Error> {
        let mut meter = Meter::default();
        let normal = self.plain.normal(location.parameters, &mut meter);
        meter.charge(dec)?;
        Ok(normal)
    }
    /// How fast the point moves with each parameter.
    pub(crate) fn speeds(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<[f64; 2], Error> {
        let mut meter = Meter::default();
        let speeds = self.plain.speeds(location.parameters, &mut meter);
        meter.charge(dec)?;
        Ok(speeds)
    }
    /// The nearest place of the surface to a point, on the turn of `seed` where
    /// there is one, which is also looked at first.
    pub fn project(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        check_target(point_mm)?;
        let mut meter = Meter::default();
        let seed = seed.map(|seed| seed.parameters);
        let found = self.plain.project(point_mm, seed, &mut meter);
        let sample = sampled(
            found.point,
            self.plain.rounding(found.point),
            &mut meter,
            dec,
        )?;
        let location = NativeLocation {
            chart: self.plain.chart(found.uv),
            parameters: found.uv,
        };
        let found = projected(point_mm, location, sample, found.settled);
        #[cfg(test)]
        if LOSE_SEARCHES.get() {
            return Ok(NativeProjection {
                converged: false,
                settled: false,
                ..found
            });
        }
        Ok(found)
    }
    /// This surface for the edge-gap checker. See [`Binary64Carrier`].
    pub(crate) fn binary64(&self) -> Binary64Carrier {
        Binary64Carrier::Surface(Arc::clone(&self.plain))
    }
}

/// A whole turn in the source's plane-angle unit.
fn turn(angles: &AngleUnit) -> f64 {
    match angles {
        AngleUnit::Radians => std::f64::consts::TAU,
        AngleUnit::Degrees => 360.0,
        AngleUnit::ScaledRadians(factor) => std::f64::consts::TAU / factor.to_f64_nearest(),
    }
}

#[cfg(test)]
thread_local! {
    /// Makes no search on a surface settle, wherever it ended.
    pub(crate) static LOSE_SEARCHES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A physical source curve, independent of any finite-edge certificate.
#[derive(Clone, Debug)]
pub struct NativeCurve {
    source: EntityId,
    plain: Arc<PlainCurve>,
    period: f64,
}
impl NativeCurve {
    /// Reads a physical source curve without monotonicity or embedding gates.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let reader = &mut PlainReader::new(source, length_mm, &angles);
        Self::read(reader, entity, &angles, dec)
    }
    /// The curve as `reader` has it.
    pub(super) fn read(
        reader: &mut PlainReader<'_>,
        entity: EntityId,
        angles: &AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let plain = reader
            .curve(entity, dec)?
            .ok_or_else(|| broken("the curve has no form that can be evaluated"))?;
        Ok(Self {
            source: entity,
            plain,
            period: turn(angles),
        })
    }
    /// The curve of an edge that was drawn anew, which no entity of the file is. Its angles
    /// are radians.
    pub fn drawn(edge: &super::TolerantEdge) -> Option<Self> {
        let plain = PlainCurve::recognized(&edge.curve).filter(|_| edge.redrawn)?;
        Some(Self {
            source: 0,
            plain: Arc::new(plain),
            period: std::f64::consts::TAU,
        })
    }
    /// Original curve identity.
    pub fn source(&self) -> EntityId {
        self.source
    }
    /// The parameters the curve has, if it ends.
    pub fn limits(&self) -> Option<[f64; 2]> {
        self.plain.limits()
    }
    /// Resolve an original source parameter to its native knot span. One past
    /// the limits, as [`Self::finite_range`] gives it for an edge over the
    /// start of a curve that closes, keeps its own number.
    pub fn location(&self, parameter: f64) -> Result<NativeLocation, Error> {
        let limits = self.limits();
        let on = limits.map_or(parameter, |limits| rules::over_the_start(limits, parameter));
        placed(on, limits, self.plain.turn(), PAST_BORDER)
            .ok_or_else(|| broken("parameters are outside every native source chart"))?;
        Ok(NativeLocation {
            chart: self.plain.chart(parameter),
            parameters: [parameter, 0.0],
        })
    }
    /// Source angular period for periodic analytic curves.
    pub fn angular_period(&self) -> f64 {
        self.period
    }
    /// Resolve a finite source EDGE_CURVE traversal from fitted endpoint
    /// parameters, as [`rules::edge_range`] says. A curve that closes without
    /// repeating is seen to by the points at its limits.
    pub fn finite_range(
        &self,
        endpoints: [f64; 2],
        same_sense: bool,
        closed: bool,
        dec: &mut Decider,
    ) -> Result<[f64; 2], Error> {
        if closed && self.plain.period().is_none() && self.limits().is_none() {
            return Err(broken(
                "closed edge has no finite or periodic source curve domain",
            ));
        }
        let mut meter = Meter::default();
        let range = self
            .plain
            .finite_range(endpoints, same_sense, closed, &mut meter);
        meter.charge(dec)?;
        Ok(range)
    }
    /// One physical curve sample.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        let mut meter = Meter::default();
        let (point, lost) = self.plain.point(location.parameters[0], &mut meter);
        sampled(point, lost, &mut meter, dec)
    }
    /// The nearest place of the curve to a point.
    pub fn project(
        &self,
        point_mm: [f64; 3],
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        check_target(point_mm)?;
        let mut meter = Meter::default();
        let parameter = self.plain.project(point_mm, &mut meter);
        let (point, lost) = self.plain.point(parameter, &mut meter);
        let sample = sampled(point, lost, &mut meter, dec)?;
        let location = NativeLocation {
            chart: self.plain.chart(parameter),
            parameters: [parameter, 0.0],
        };
        Ok(projected(point_mm, location, sample, true))
    }
    /// This curve for the edge-gap checker. See [`Binary64Carrier`].
    pub(crate) fn binary64(&self) -> Binary64Carrier {
        Binary64Carrier::Curve(Arc::clone(&self.plain))
    }
}

/// A source PCURVE. Its values are UV coordinates, never Cartesian millimetres.
#[derive(Debug)]
pub struct NativeUvCurve(Arc<PlainCurve>);
impl NativeUvCurve {
    /// Reads a retained PCURVE in its original mixed surface-parameter units.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let mut curve = entity;
        if let Geometry::Curve(Curve::Pcurve(_, representation)) = source.geometry(entity, dec)? {
            // Its curve is in the surface's parameters.
            match source.representation(representation)?.items.as_slice() {
                [item] => curve = *item,
                _ => return Err(broken("a PCURVE holds more than one curve")),
            }
        }
        PlainReader::new(source, &Rational::one(), &angles)
            .curve(curve, dec)?
            .map(Self)
            .ok_or_else(|| broken("the u/v curve has no form that can be evaluated"))
    }
    /// Evaluate UV; the uncertainty is in those same parameter units.
    pub fn sample(&self, parameter: f64, dec: &mut Decider) -> Result<([f64; 2], f64), Error> {
        let t = placed(parameter, self.0.limits(), self.0.turn(), 0.0)
            .ok_or_else(|| broken("a u/v curve has no such parameter"))?;
        let mut meter = Meter::default();
        let (point, lost) = self.0.point(t, &mut meter);
        let value = sampled(point, lost, &mut meter, dec)?;
        Ok(([value.point_mm[0], value.point_mm[1]], value.uncertainty_mm))
    }

    /// The u/v at the parameter of this curve nearest to `parameter`, and
    /// how far that parameter is from it: zero inside the curve's domain.
    /// A STEP edge has no parameter range of its own, so an end placed on
    /// its 3D curve from its vertex can fall just outside the interval the
    /// file gives the u/v curve.
    pub(crate) fn sample_nearest(
        &self,
        parameter: f64,
        dec: &mut Decider,
    ) -> Result<([f64; 2], f64), Error> {
        match self.sample(parameter, dec) {
            Ok((uv, _)) => return Ok((uv, 0.0)),
            Err(error) if control(&error) => return Err(error),
            Err(_) => {}
        }
        let inside = self
            .0
            .limits()
            .map_or(parameter, |limits| rules::held(parameter, limits));
        let (uv, _) = self.sample(inside, dec)?;
        Ok((uv, (inside - parameter).abs()))
    }

    pub(crate) fn hint(
        &self,
        parameter: f64,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 2]>, Error> {
        match self.sample(parameter, dec) {
            Ok((uv, _)) => Ok(Some(uv)),
            Err(error) if control(&error) => Err(error),
            Err(_) => Ok(None),
        }
    }
}

/// A carrier for the edge-gap checker, which reads both copies of an edge in
/// binary64 and puts what each point may have lost into the error it reports
/// (Checkpoint 2 decisions, section 4.2 step 7: "Record a noise floor from the
/// f64 error estimate instead of escalating precision"). A point that is no
/// number has an infinite bound, and the caller then measures that use
/// another way.
#[derive(Debug)]
pub(crate) enum Binary64Carrier {
    Curve(Arc<PlainCurve>),
    Surface(Arc<PlainSurface>),
}

impl Binary64Carrier {
    fn limits(&self) -> [Option<[f64; 2]>; 2] {
        match self {
            Self::Curve(curve) => [curve.limits(), None],
            Self::Surface(surface) => surface.limits(),
        }
    }
    /// Parameters on the turn the surface's arcs are read on.
    pub(crate) fn placed(&self, parameters: [f64; 2]) -> [f64; 2] {
        let turns = match self {
            Self::Curve(curve) => [curve.turn(), None],
            Self::Surface(surface) => surface.turns(),
        };
        let limits = self.limits();
        std::array::from_fn(|axis| match (limits[axis], turns[axis]) {
            (Some(limits), Some(turn)) => rules::same_place(limits, parameters[axis], turn),
            _ => parameters[axis],
        })
    }
    /// The point at `parameters` and a bound on what binary64 lost in it. Past
    /// the end of a parameter the border answers.
    pub(crate) fn evaluate(&self, parameters: [f64; 2]) -> ([f64; 3], f64) {
        let (at, limits) = (self.placed(parameters), self.limits());
        let at: [f64; 2] = std::array::from_fn(|axis| {
            limits[axis].map_or(at[axis], |limits| rules::held(at[axis], limits))
        });
        let (point, lost) = match self {
            Self::Curve(curve) => curve.placed(at[0]),
            Self::Surface(surface) => surface.placed(at),
        };
        if point.iter().all(|value| value.is_finite()) && lost.is_finite() {
            (point, lost)
        } else {
            ([0.0; 3], f64::INFINITY)
        }
    }
    /// The parameters of the surface's nearest place to a point, on the turn of
    /// `seed`, which is looked at first. A curve keeps the seed.
    pub(crate) fn nearest(
        &self,
        point: [f64; 3],
        seed: [f64; 2],
        dec: &mut Decider,
    ) -> Result<[f64; 2], Error> {
        let Self::Surface(surface) = self else {
            return Ok(seed);
        };
        let mut meter = Meter::default();
        let found = surface.project(point, Some(seed), &mut meter);
        meter.charge(dec)?;
        Ok(found.uv)
    }
    /// The work one evaluation counts, so that the checker takes it from its
    /// edge's allowance before it evaluates.
    pub(crate) fn work(&self) -> u64 {
        let price = match self {
            Self::Curve(curve) => curve.price(),
            Self::Surface(surface) => surface.price(),
        };
        price.div_ceil(64)
    }
    /// Every finite border of a span along one parameter: the knots of a
    /// spline, the ends of a trimmed carrier.
    pub(crate) fn borders(&self, axis: usize) -> Vec<f64> {
        match self {
            Self::Curve(curve) => curve.borders(),
            Self::Surface(surface) => surface.borders(axis),
        }
    }
    /// The least and greatest value along one parameter, `None` where it has no
    /// end.
    pub(crate) fn extent(&self, axis: usize) -> [Option<f64>; 2] {
        self.limits()[axis].map_or([None; 2], |ends| ends.map(Some))
    }
    /// The period of each parameter, where it has one.
    pub(crate) fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Curve(curve) => [curve.period(), None],
            Self::Surface(surface) => surface.periods(),
        }
    }
}
