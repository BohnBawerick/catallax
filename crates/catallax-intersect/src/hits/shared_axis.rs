//! A branch of two round surfaces against a third one.
//!
//! The points of a branch of `A` and `B` on a surface `S` are the points of `A` and `S` on
//! `B`. Where `A` and `S` turn about one axis they meet in circles about it, and parallel
//! cylinders meet in lines. So the question is that of a circle or a line against `B`, and no
//! question at all where `A` and `S` are apart. Eliminating the coordinates from all three
//! equations asks for the branch against all of `S`: between the two rounded rims of a bar that
//! a hole runs through, 50 mm apart, that took hours.

use super::*;
use crate::{Component, SurfacePair};

/// A point of the axis that a surface turns about, and its direction. A sphere turns about any
/// axis through its centre.
fn axis(surface: &Surface) -> Option<(&Point3, Option<&Vector3>)> {
    Some(match surface {
        Surface::Cylinder(own) => (&own.origin, Some(&own.axis)),
        Surface::Cone(own) => (&own.apex, Some(&own.axis)),
        Surface::Torus(own) => (&own.center, Some(&own.axis)),
        Surface::Sphere(own) => (&own.center, None),
        _ => return None,
    })
}

fn is_zero(value: &Vector3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(sign(&value.norm_squared(), dec)? == Sign::Zero)
}

/// Whether two surfaces meet in circles about one axis, or in lines, if they meet.
fn simple_pair(a: &Surface, b: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
    let (Some((from, first)), Some((to, second))) = (axis(a), axis(b)) else {
        return Ok(false);
    };
    if let (Some(first), Some(second)) = (first, second)
        && !is_zero(&first.cross(second), dec)?
    {
        return Ok(false);
    }
    if let (Surface::Cylinder(_), Surface::Cylinder(_)) = (a, b) {
        return Ok(true);
    }
    match first.or(second) {
        Some(axis) => is_zero(&to.minus(from).cross(axis), dec),
        None => Ok(true),
    }
}

/// Where a branch of two surfaces meets a third one that has an axis in common with one of
/// them. `None` for any other curve or surface.
pub(super) fn meetings(
    geom: &GeomStore,
    c: CurveId,
    s: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<Solutions>, Refusal> {
    let Curve::Intersection(branch) = geom.curve(c) else {
        return Ok(None);
    };
    let [a, b] = branch.surfaces;
    for (own, other) in [(a, b), (b, a)] {
        if own == s || other == s || !simple_pair(geom.surface(own), geom.surface(s), dec)? {
            continue;
        }
        let mut staged = geom.clone();
        let parts = match crate::intersect_surfaces(&mut staged, own, s, dec)?.value {
            SurfacePair::Disjoint => return Ok(Some(Solutions::Points(Vec::new()))),
            SurfacePair::Coincident { .. } => return Ok(Some(Solutions::Contained)),
            SurfacePair::Meets(parts) => parts,
        };
        let mut found = Vec::new();
        for part in parts {
            match part {
                Component::Point { point } => match staged.side(other, point, dec) {
                    Outcome::Proven(_) => {}
                    Outcome::ProvenCoincident(_) => found.push(staged.position(point)),
                    Outcome::NotExact(bound) => return Err(Failure::Uncertain(bound).into()),
                    Outcome::Refused(refusal) => return Err(refusal),
                },
                Component::Curve {
                    curve, singular, ..
                } => {
                    if !singular.is_empty() {
                        return Ok(None);
                    }
                    let canonical = PointConstruction::Canonical;
                    let hits =
                        intersect_with(&mut staged, curve, other, other, canonical, dec)?.value;
                    match hits {
                        CurveSurface::Disjoint => {}
                        // The three share a whole curve.
                        CurveSurface::Contained => return Ok(None),
                        CurveSurface::Meets(hits) => {
                            found.extend(hits.iter().map(|hit| staged.position(hit.point)));
                        }
                    }
                }
            }
        }
        return Ok(Some(Solutions::Points(found)));
    }
    Ok(None)
}
