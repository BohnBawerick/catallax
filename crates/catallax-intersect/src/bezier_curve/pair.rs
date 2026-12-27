//! Meetings of two finite sections of polynomial extrusions, and of the walls
//! that stand on them. One plane holds both profiles, or each is cut by the
//! other's plane.

use super::{along, meetings_along, section_data, sign};
use crate::plane_spans::{PlanePoint, SpanMeetings, change_of_parameter, span_meetings};
use crate::turned_spans::{self, TurnedPoint};
use crate::{BezierSectionPair, Contact};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{
    BSplineCurve, BezierExtrusion, CurveId, GeomStore, Plane, Point3, Surface, Vector3,
};

fn known(value: &Real, dec: &mut Decider) -> Result<Option<Rational>, Refusal> {
    match value.plain_rational() {
        Some(value) => Ok(Some(value)),
        None => dec.rational_value(value),
    }
}

fn number(value: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    known(value, dec)?.ok_or_else(|| {
        Refusal::new(
            "intersect.bezier-frame",
            "two polynomial profiles have no common frame with rational coordinates",
        )
    })
}

/// Two spans seen along a direction, in plain numbers or, where one is turned
/// against the other by an angle with roots in it, in the numbers of the turn.
pub(crate) enum Seen {
    Plain([Vec<PlanePoint>; 2]),
    Turned([Vec<TurnedPoint>; 2]),
}

impl Seen {
    /// Everything the two spans have in common.
    pub(crate) fn meetings(&self, dec: &mut Decider) -> Result<SpanMeetings, Refusal> {
        match self {
            Self::Plain([a, b]) => span_meetings(a, b, dec),
            Self::Turned([a, b]) => turned_spans::span_meetings(a, b, dec),
        }
    }

    fn change_of_parameter(&self, dec: &mut Decider) -> Result<Option<[Rational; 2]>, Refusal> {
        match self {
            Self::Plain([a, b]) => Ok(change_of_parameter(a, b)),
            Self::Turned([a, b]) => turned_spans::change_of_parameter(a, b, dec),
        }
    }
}

/// Two sets of points as seen along a direction, and whether a turn seen in
/// these coordinates is one about the direction. Places along the direction do
/// not show, so profiles at different heights may be compared.
///
/// Rational points are carried along the direction to a coordinate plane. Any
/// others are measured from the first profile's start along its chord and
/// square to it: a rigid motion changes neither product, so for two profiles
/// that share a turn they are the numbers the profiles were drawn with.
pub(crate) fn seen_along(
    direction: &Vector3,
    sets: [&[Point3]; 2],
    dec: &mut Decider,
) -> Result<(Seen, bool), Refusal> {
    let rational: Option<Vec<Vec<_>>> = sets
        .iter()
        .map(|set| set.iter().map(Point3::as_rational).collect())
        .collect();
    if let (Some(sets), Some(d)) = (rational, direction.as_rational()) {
        let d = [d.x, d.y, d.z];
        let k = (0..3)
            .max_by(|&i, &j| d[i].abs().cmp(&d[j].abs()))
            .expect("three axes");
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        let slopes = [&d[i] / &d[k], &d[j] / &d[k]];
        let mut sets = sets.into_iter().map(|set| {
            set.into_iter()
                .map(|p| {
                    let p = [p.x, p.y, p.z];
                    [&p[i] - &(&p[k] * &slopes[0]), &p[j] - &(&p[k] * &slopes[1])]
                })
                .collect()
        });
        let both = [sets.next().expect("two"), sets.next().expect("two")];
        return Ok((Seen::Plain(both), d[k].sign() == Sign::Positive));
    }
    let start = &sets[0][0];
    let chord = sets[0][sets[0].len() - 1].minus(start);
    let across = direction.cross(&chord);
    let seen = sets.map(|set| -> Vec<TurnedPoint> {
        set.iter()
            .map(|p| {
                let offset = p.minus(start);
                [offset.dot(&chord), offset.dot(&across)]
            })
            .collect()
    });
    let mut plain = [Vec::new(), Vec::new()];
    for (plain, turned) in plain.iter_mut().zip(&seen) {
        for p in turned {
            let mut row = [Rational::zero(), Rational::zero()];
            for (value, x) in row.iter_mut().zip(p) {
                let Some(found) = known(x, dec)? else {
                    return Ok((Seen::Turned(seen), true));
                };
                *value = found;
            }
            plain.push(row);
        }
    }
    Ok((Seen::Plain(plain), true))
}

pub(crate) fn meetings(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<BezierSectionPair>, Refusal> {
    let Some(first) = section_data(geom, a, dec)? else {
        return Ok(None);
    };
    let Some(second) = section_data(geom, b, dec)? else {
        return Ok(None);
    };
    let normals = [first.support.direction(), second.support.direction()];
    let Some(meetings) = prove(&first.curve, &second.curve, normals, dec)? else {
        return Ok(Some(BezierSectionPair::Coincident));
    };
    let mut points = Vec::with_capacity(meetings.len());
    for Meeting {
        position,
        contact,
        at,
    } in meetings
    {
        for (section, at) in [&first, &second].into_iter().zip(&at) {
            section.keep(&position, at, dec);
        }
        points.push((position, contact));
    }
    Ok(Some(BezierSectionPair::Points(points)))
}

fn controls(curve: &BSplineCurve) -> Vec<Point3> {
    curve.controls().cloned().collect()
}

/// One common point of two sections, with its parameter on each.
pub(super) struct Meeting {
    pub position: Point3,
    pub contact: Contact,
    pub at: [Real; 2],
}

/// Every meeting of two sections with these normals, or `None` for sections
/// that are the same.
pub(super) fn prove(
    first: &BSplineCurve,
    second: &BSplineCurve,
    normals: [&Vector3; 2],
    dec: &mut Decider,
) -> Result<Option<Vec<Meeting>>, Refusal> {
    let plane = Surface::Plane(Plane {
        origin: second.control(0).clone(),
        normal: normals[1].clone(),
        ref_dir: second
            .control(second.control_count() - 1)
            .minus(second.control(0)),
    });
    let equation = plane.implicit().expect("a plane has an equation");
    if sign(&normals[0].cross(normals[1]).norm_squared(), dec)? != Sign::Zero {
        // Curved profiles lie in one plane each, so the first meets the
        // second's plane in points.
        let height = along(&equation, first, dec)?;
        let found = meetings_along(&plane, &height, first, dec)?.ok_or_else(|| {
            Refusal::new(
                "intersect.bezier-curve-pair",
                "a curved section lies in two planes",
            )
        })?;
        let mut points = Vec::new();
        for found in found {
            if let Some(there) = second.unique_parameter_of(&found.position, dec)? {
                points.push(Meeting {
                    at: [found.at, there.value().clone()],
                    position: found.position,
                    contact: found.contact,
                });
            }
        }
        return Ok(Some(points));
    }
    let apart = first.control(0).minus(second.control(0)).dot(normals[1]);
    if sign(&apart, dec)? != Sign::Zero {
        return Ok(Some(Vec::new()));
    }
    let (first_controls, second_controls) = (controls(first), controls(second));
    let (seen, _) = seen_along(normals[1], [&first_controls, &second_controls], dec)?;
    let SpanMeetings { stretch, points } = seen.meetings(dec)?;
    if let Some(stretch) = stretch {
        let whole = |ends: &[Rational; 2]| {
            let unit = [Rational::zero(), Rational::one()];
            unit.iter().all(|end| ends.contains(end))
        };
        return if stretch.iter().all(whole) {
            Ok(None)
        } else {
            Err(Refusal::new(
                "intersect.bezier-curve-overlap",
                "two sections run along part of one curve",
            ))
        };
    }
    let mut found = Vec::with_capacity(points.len());
    for meeting in points {
        found.push(Meeting {
            position: placed([first, second], &meeting.at, dec)?,
            contact: meeting.contact,
            at: meeting.at,
        });
    }
    Ok(Some(found))
}

/// The point at a proved parameter of the first curve, known to both curves by
/// their own parameters. Neither passes a point twice.
fn placed(
    curves: [&BSplineCurve; 2],
    at: &[Real; 2],
    dec: &mut Decider,
) -> Result<Point3, Refusal> {
    // A rational parameter on either curve gives the plainest point.
    let plain = usize::from(at[0].rational_ref().is_none() && at[1].rational_ref().is_some());
    let point = curves[plain].point_at(&at[plain], dec)?;
    for (curve, at) in curves.into_iter().zip(at) {
        curve.keep_unique_point(&point, at, dec);
    }
    Ok(point)
}

/// How one wall's own coordinates give another's, for two walls that stand on
/// one curve. A place at `u` along the first profile and `v` up the first wall
/// is at `along[0] u + along[1]` and `up[0] v + up[1]` on the second, inside
/// that wall or beyond it.
#[derive(Clone, Debug)]
pub struct WallChange {
    /// Rate and start along the profile.
    pub along: [Rational; 2],
    /// Rate and start along the extrusion.
    pub up: [Rational; 2],
}

/// The change between two walls whose profiles, seen along one direction, are
/// pieces of one polynomial curve. `None` for any others.
pub fn wall_change(
    first: &BezierExtrusion,
    second: &BezierExtrusion,
    dec: &mut Decider,
) -> Result<Option<WallChange>, Refusal> {
    let (up, other) = (first.direction(), second.direction());
    if sign(&up.cross(other).norm_squared(), dec)? != Sign::Zero {
        return Ok(None);
    }
    let (seen, _) = seen_along(up, [first.controls(), second.controls()], dec)?;
    let Some(along) = seen.change_of_parameter(dec)? else {
        return Ok(None);
    };
    let square = other.norm_squared();
    let start = first.controls()[0].minus(&second.controls()[0]).dot(other);
    Ok(Some(WallChange {
        along,
        up: [
            number(&(&up.dot(other) / &square), dec)?,
            number(&(&start / &square), dec)?,
        ],
    }))
}
