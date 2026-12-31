//! Samples of a file's geometry in binary64, and the u/v curves it gives its edges.

use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use serde::Serialize;

use super::Error;
use super::plain::{Meter, PlainCurve, PlainReader};
use crate::geometry_source::{
    AngleUnit, Curve, EntityId, Geometry, MappingError, ParsedStep, rules,
};

/// How far past a border a point may be and count as on it, over the width of
/// the surface there.
pub(super) const PAST_BORDER: f64 = 1e-6;

/// How near the ends of a curve are where it closes, in millimetres. The
/// binary64 reader asks the same.
pub(super) const CLOSES_MM: f64 = 1e-4;

/// One evaluated physical sample, not a whole-domain deviation bound.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeSample {
    /// Cartesian position in millimetres.
    pub point_mm: [f64; 3],
    /// What binary64 may have lost in it.
    pub uncertainty_mm: f64,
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
pub(super) fn placed(
    t: f64,
    limits: Option<[f64; 2]>,
    turn: Option<f64>,
    past: f64,
) -> Option<f64> {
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

/// A whole turn in the source's plane-angle unit.
pub(super) fn turn(angles: &AngleUnit) -> f64 {
    match angles {
        AngleUnit::Radians => std::f64::consts::TAU,
        AngleUnit::Degrees => 360.0,
        AngleUnit::ScaledRadians(factor) => std::f64::consts::TAU / factor.to_f64_nearest(),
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
}
