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
        if first == second {
            return Err(unsupported("an ellipse needs unequal semi-axes"));
        }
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
        Curve::Ellipse(Ellipse {
            center: point(&self.frame.origin),
            normal: vector(&self.frame.axis),
            major_dir: vector(&self.frame.ref_dir),
            major_sq: Real::from(&self.major * &self.major),
            minor_sq: Real::from(&self.minor * &self.minor),
        })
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
        Surface::EllipticCylinder(EllipticCylinder {
            origin: point(&profile.frame.origin),
            axis: vector(&profile.frame.axis),
            major_dir: vector(&profile.frame.ref_dir),
            major_sq: Real::from(&profile.major * &profile.major),
            minor_sq: Real::from(&profile.minor * &profile.minor),
        })
    }

    pub(super) fn parameters(
        &self,
        p: &Vec3,
        dec: &mut Decider,
    ) -> Result<[Rational; 2], ImportError> {
        self.profile.parameters(p, dec)
    }

    fn frame(&self) -> &crate::Placement {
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
            || a::cross(&profile.frame.ref_dir, &frame.ref_dir, dec)?
                .iter()
                .any(|q| !q.is_zero())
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
    if edge.start.name != edge.end.name || edge.start.point != edge.end.point {
        return Err(unsupported(&format!(
            "ellipse edge {} must be a complete rim",
            edge.edge
        )));
    }
    let profile = Profile::new(frame.clone(), [first.clone(), second.clone()], dec)?;
    let [start, _] = profile.parameters(&edge.start.point, dec)?;
    let end = if edge.curve_same_sense {
        &start + &turn()
    } else {
        &start - &turn()
    };
    Ok((profile.curve(), [start, end]))
}

/// An elliptic arc between two distinct vertices, such as the mitre where
/// two rounds meet. Its parameter is the eccentric angle from the major axis,
/// as the kernel's ellipse has it, and it runs the way the file's curve runs.
pub(super) fn arc(
    edge: &crate::OrientedEdge,
    dec: &mut Decider,
) -> Result<(Curve, [Rational; 2]), ImportError> {
    let crate::Curve::Ellipse(frame, first, second) = &edge.curve else {
        unreachable!("only ellipse edges use this parameterization");
    };
    let profile = Profile::new(frame.clone(), [first.clone(), second.clone()], dec)?;
    let [start, _] = profile.parameters(&edge.start.point, dec)?;
    let [mut end, _] = profile.parameters(&edge.end.point, dec)?;
    if edge.curve_same_sense {
        if end <= start {
            end = &end + &turn();
        }
    } else if end >= start {
        end = &end - &turn();
    }
    Ok((profile.curve(), [start, end]))
}
