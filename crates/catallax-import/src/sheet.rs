//! Where the outer part of a self-touching ring meets a face about its axis.
//!
//! The surface intersection engine has no plan for such a ring, because its
//! full equation also holds the inner part. About one axis the question is
//! flat: in a half-plane through the axis the ring is an arc of the tube's
//! circle, a flat square to the axis is a line at one height, and a cylinder is
//! a line at one radius. Each point they share turns into a whole circle.

use catallax_numbers::{Decider, Real, Sign};
use catallax_shapes::{Circle, Curve as GeomCurve, CurveId, Surface, SurfaceId, TorusSheet};
use catallax_topology::Model;

use crate::curved::{NotVerified, uncovered};

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, NotVerified> {
    use catallax_numbers::{Outcome, StrictSign};
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(_) => Ok(Sign::Zero),
        Outcome::NotExact(n) => Err(n.into()),
        Outcome::Refused(r) => Err(r),
    }
}

/// The circles in which two surfaces meet when one is a self-touching ring's
/// outer part. `None` when neither is.
pub(crate) fn circles(
    model: &mut Model,
    surfaces: [SurfaceId; 2],
    dec: &mut Decider,
) -> Result<Option<Vec<CurveId>>, NotVerified> {
    let [a, b] = surfaces.map(|id| model.geom().surface(id).clone());
    let (ring, other) = match (a, b) {
        (Surface::TorusSheet(ring), other) | (other, Surface::TorusSheet(ring)) => (ring, other),
        _ => return Ok(None),
    };
    let found = match &other {
        Surface::Plane(plane) => {
            if sign(&plane.normal.cross(&ring.axis).norm_squared(), dec)? != Sign::Zero {
                return Err(off_axis());
            }
            at_height(&ring, plane, dec)?
        }
        Surface::Cylinder(cylinder) => {
            let arm = cylinder.origin.minus(&ring.center);
            if sign(&cylinder.axis.cross(&ring.axis).norm_squared(), dec)? != Sign::Zero
                || sign(&arm.cross(&ring.axis).norm_squared(), dec)? != Sign::Zero
            {
                return Err(off_axis());
            }
            at_radius(&ring, &cylinder.radius(), dec)?
        }
        _ => return Err(off_axis()),
    };
    Ok(Some(
        found
            .into_iter()
            .map(|(height, radius)| {
                model.geom_mut().add_curve(GeomCurve::Circle(Circle {
                    center: ring.center.plus(&ring.axis.scaled(&height)),
                    normal: ring.axis.clone(),
                    radius_sq: radius.square(),
                    ref_dir: ring.ref_dir.clone(),
                }))
            })
            .collect(),
    ))
}

fn off_axis() -> NotVerified {
    uncovered("a ring that touches itself is only compared with flats and cylinders about its axis")
}

/// Heights, in multiples of the axis, and radii of the circles at a flat.
fn at_height(
    ring: &TorusSheet,
    plane: &catallax_shapes::Plane,
    dec: &mut Decider,
) -> Result<Vec<(Real, Real)>, NotVerified> {
    let norm = ring.axis.norm_squared();
    let height = &plane.origin.minus(&ring.center).dot(&ring.axis) / &norm;
    let left = &ring.minor.square() - &(&height.square() * &norm);
    Ok(match sign(&left, dec)? {
        Sign::Negative => Vec::new(),
        Sign::Zero => vec![(height, ring.major.clone())],
        Sign::Positive => {
            let reach = left.sqrt();
            let mut found = vec![(height.clone(), &ring.major + &reach)];
            // The near side of the tube is on this part only off the axis.
            if sign(&(&ring.major.square() - &left), dec)? == Sign::Positive {
                found.push((height, &ring.major - &reach));
            }
            found
        }
    })
}

/// Heights, in multiples of the axis, and radius of the circles at a cylinder.
fn at_radius(
    ring: &TorusSheet,
    radius: &Real,
    dec: &mut Decider,
) -> Result<Vec<(Real, Real)>, NotVerified> {
    let left = &ring.minor.square() - &(radius - &ring.major).square();
    Ok(match sign(&left, dec)? {
        Sign::Negative => Vec::new(),
        Sign::Zero => vec![(Real::zero(), radius.clone())],
        Sign::Positive => {
            let height = (&left / &ring.axis.norm_squared()).sqrt();
            vec![(-&height, radius.clone()), (height, radius.clone())]
        }
    })
}
