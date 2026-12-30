//! Numerical continuation of certified rim-defined cone carriers.

use super::*;
use catallax_shapes::Cone;

fn fitted(face: &crate::Face) -> Result<crate::cone::RimCone, ImportError> {
    crate::cone::rim_cone(face)?.ok_or_else(|| unsupported("expected a fitted cone"))
}

pub(super) fn surface(face: &crate::Face) -> Result<Surface, ImportError> {
    let cone = fitted(face)?;
    let crate::Surface::Cone(frame, ..) = &face.surface else {
        unreachable!()
    };
    Ok(Surface::Cone(Cone {
        apex: point(&cone.apex),
        axis: vector(&cone.axis),
        slope: cone.physical_slope(),
        ref_dir: vector(&frame.ref_dir),
    }))
}

pub(super) fn parameters(
    p: &Vec3,
    face: &crate::Face,
    dec: &mut Decider,
) -> Result<[Rational; 2], ImportError> {
    let cone = fitted(face)?;
    let crate::Surface::Cone(source, ..) = &face.surface else {
        unreachable!()
    };
    let frame = crate::Placement {
        origin: cone.apex,
        axis: cone.axis,
        ref_dir: source.ref_dir.clone(),
    };
    let [x, y, z] = super::analytic::coordinates(p, &frame, dec)?;
    Ok([super::analytic::angle(&x, &y)?, z.mid()])
}

pub(super) fn rim_delta(
    edge: &crate::OrientedEdge,
    face: &crate::Face,
    forward: bool,
    dec: &mut Decider,
) -> Result<Rational, ImportError> {
    let crate::Curve::Circle(circle, _) = &edge.curve else {
        return Err(unsupported("a periodic cone rim must be a circle"));
    };
    let cone = fitted(face)?;
    let aligned =
        crate::planar_arithmetic::dot(&circle.axis, &cone.axis, dec)?.sign() == Sign::Positive;
    Ok(if (edge.curve_same_sense == forward) == aligned {
        super::analytic::turn()
    } else {
        -super::analytic::turn()
    })
}

pub(super) fn same_generator(
    face: &crate::Face,
    start: &Vec3,
    end: &Vec3,
) -> Result<bool, ImportError> {
    let cone = fitted(face)?;
    let delta = crate::exact::sub(end, start);
    Ok(cone.contains_line(start, &delta))
}
