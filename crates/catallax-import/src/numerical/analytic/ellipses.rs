//! Elliptic arcs with their exact written frame.

use super::*;
use crate::planar_arithmetic as a;
use catallax_shapes::Ellipse;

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
