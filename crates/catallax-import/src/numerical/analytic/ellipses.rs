//! Axial ellipse sweeps use the exact authored frame in numerical admission.

use super::*;
use crate::planar_arithmetic as a;
use catallax_shapes::{Ellipse, EllipticCylinder};

struct Profile {
    frame: crate::Placement,
    major: Rational,
    minor: Rational,
}

impl Profile {
    fn new(
        mut frame: crate::Placement,
        [first, second]: [Rational; 2],
        dec: &mut Decider,
    ) -> Result<Self, ImportError> {
        let (major, minor) = if first < second {
            frame.ref_dir = a::cross(&frame.axis, &frame.ref_dir, dec)?;
            (second, first)
        } else {
            (first, second)
        };
        Ok(Self {
            frame,
            major,
            minor,
        })
    }

    fn parameters(&self, position: &Vec3, dec: &mut Decider) -> Result<[Rational; 2], ImportError> {
        let [x, y, z] = coordinates(position, &self.frame, dec)?;
        let scaled = |value: Ball, axis: &Rational| {
            value
                .checked_div(&Ball::from_rational(axis, BITS))
                .ok_or_else(|| unsupported("an ellipse axis is unresolved"))
        };
        let u = angle(&scaled(x, &self.major)?, &scaled(y, &self.minor)?)?;
        Ok([u, z.mid()])
    }

    fn curve(&self) -> Curve {
        let center = point(&self.frame.origin);
        let normal = vector(&self.frame.axis);
        let reference = vector(&self.frame.ref_dir);
        let major_sq = Real::from(&self.major * &self.major);
        if self.major == self.minor {
            Curve::Circle(Circle {
                center,
                normal,
                radius_sq: major_sq,
                ref_dir: reference,
            })
        } else {
            Curve::Ellipse(Ellipse {
                center,
                normal,
                major_dir: reference,
                major_sq,
                minor_sq: Real::from(&self.minor * &self.minor),
            })
        }
    }
}

pub(super) struct Extrusion {
    profile: Profile,
    pub(super) reversed: bool,
}

impl Extrusion {
    pub(super) fn read(face: &crate::Face, dec: &mut Decider) -> Result<Option<Self>, ImportError> {
        let crate::Surface::Retained(source) = &face.surface else {
            return Ok(None);
        };
        let Some(ellipse) = source.elliptic_extrusion(dec)? else {
            return Ok(None);
        };
        Ok(Some(Self {
            profile: Profile::new(ellipse.frame, ellipse.axes, dec)?,
            reversed: ellipse.reversed,
        }))
    }

    pub(super) fn surface(&self) -> Surface {
        let profile = &self.profile;
        let origin = point(&profile.frame.origin);
        let axis = vector(&profile.frame.axis);
        let reference = vector(&profile.frame.ref_dir);
        let major_sq = Real::from(&profile.major * &profile.major);
        if profile.major == profile.minor {
            Surface::Cylinder(Cylinder {
                origin,
                axis,
                radius_sq: major_sq,
                ref_dir: reference,
            })
        } else {
            Surface::EllipticCylinder(EllipticCylinder {
                origin,
                axis,
                major_dir: reference,
                major_sq,
                minor_sq: Real::from(&profile.minor * &profile.minor),
            })
        }
    }

    pub(super) fn parameters(
        &self,
        p: &Vec3,
        dec: &mut Decider,
    ) -> Result<[Rational; 2], ImportError> {
        self.profile.parameters(p, dec)
    }

    pub(super) fn frame(&self) -> &crate::Placement {
        &self.profile.frame
    }

    pub(super) fn rim_delta(
        &self,
        rim: &crate::OrientedEdge,
        forward: bool,
        dec: &mut Decider,
    ) -> Result<Rational, ImportError> {
        let profile = match &rim.curve {
            crate::Curve::Ellipse(frame, first, second) => {
                Profile::new(frame.clone(), [first.clone(), second.clone()], dec)?
            }
            crate::Curve::Circle(frame, radius) if self.profile.major == self.profile.minor => {
                Profile::new(frame.clone(), [radius.clone(), radius.clone()], dec)?
            }
            _ => {
                return Err(unsupported(
                    "a periodic elliptic rim must be a complete ellipse",
                ));
            }
        };
        let frame = self.frame();
        let centered = a::sub(&profile.frame.origin, &frame.origin, dec)?;
        if profile.major != self.profile.major
            || profile.minor != self.profile.minor
            || a::cross(&profile.frame.axis, &frame.axis, dec)?
                .iter()
                .any(|q| !q.is_zero())
            || a::cross(&centered, &frame.axis, dec)?
                .iter()
                .any(|q| !q.is_zero())
            || (profile.major != profile.minor
                && a::cross(&profile.frame.ref_dir, &frame.ref_dir, dec)?
                    .iter()
                    .any(|q| !q.is_zero()))
        {
            return Err(unsupported(
                "periodic elliptic rims must share the wall's profile",
            ));
        }
        let aligned = a::dot(&profile.frame.axis, &frame.axis, dec)?.sign() == Sign::Positive;
        Ok(if (rim.curve_same_sense == forward) == aligned {
            turn()
        } else {
            -turn()
        })
    }
}

pub(super) fn curve(
    edge: &crate::OrientedEdge,
    dec: &mut Decider,
) -> Result<(Curve, [Rational; 2]), ImportError> {
    let crate::Curve::Ellipse(frame, first, second) = &edge.curve else {
        unreachable!("only ellipse edges use this parameterization");
    };
    if edge.start.point == edge.end.point && edge.start.name != edge.end.name {
        return Err(unsupported(
            "coincident ellipse endpoints need the same explicit source vertex",
        ));
    }
    let profile = Profile::new(frame.clone(), [first.clone(), second.clone()], dec)?;
    let [start, _] = profile.parameters(&edge.start.point, dec)?;
    let [mut end, _] = profile.parameters(&edge.end.point, dec)?;
    if edge.curve_same_sense && end <= start {
        end = &end + &turn();
    } else if !edge.curve_same_sense && end >= start {
        end = &end - &turn();
    }
    Ok((profile.curve(), [start, end]))
}
