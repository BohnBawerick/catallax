//! Circles against finite rational patches and atlases.
//!
//! A circle with a rational centre and a rational frame of its own radius is
//! an exact rational quadratic spline: four quarter arcs, each with controls
//! at its two ends and the corner of their square, and weights 1, 1 and 2.
//! The spline solver's complete points are then the circle's points.

use super::*;
use catallax_shapes::{BSplineCurve, RPoint3, RVector3, SectionHits, SplineSupport};

fn rational_point(p: &Point3) -> Option<RPoint3> {
    Some(RPoint3::new(
        p.x.rational_ref()?.clone(),
        p.y.rational_ref()?.clone(),
        p.z.rational_ref()?.clone(),
    ))
}

fn rational_vector(v: &Vector3) -> Option<RVector3> {
    Some(RVector3::new(
        v.x.rational_ref()?.clone(),
        v.y.rational_ref()?.clone(),
        v.z.rational_ref()?.clone(),
    ))
}

/// `direction` scaled to the radius, when that scale is rational.
fn radius_along(direction: &RVector3, radius_sq: &Rational) -> Option<RVector3> {
    let scale = rational_sqrt(&radius_sq.checked_div(&direction.norm_squared())?)?;
    Some(direction.scaled(&scale))
}

/// The whole circle from its seam, counter-clockwise about its normal.
/// `None` when the circle has no rational frame of its radius.
fn spline(circle: &Circle, dec: &mut Decider) -> Result<Option<BSplineCurve>, Refusal> {
    let (Some(center), Some(normal), Some(seam), Some(radius_sq)) = (
        rational_point(&circle.center),
        rational_vector(&circle.normal),
        rational_vector(&circle.ref_dir),
        circle.radius_sq.rational_ref(),
    ) else {
        return Ok(None);
    };
    let (Some(e1), Some(e2)) = (
        radius_along(&seam, radius_sq),
        radius_along(&normal.cross(&seam), radius_sq),
    ) else {
        return Ok(None);
    };
    let at = |a: i64, b: i64| {
        center
            .plus(&e1.scaled(&Rational::from_i64(a)))
            .plus(&e2.scaled(&Rational::from_i64(b)))
            .to_real()
    };
    let controls = vec![
        at(1, 0),
        at(1, 1),
        at(0, 1),
        at(-1, 1),
        at(-1, 0),
        at(-1, -1),
        at(0, -1),
        at(1, -1),
        at(1, 0),
    ];
    // Each quarter keeps the weights 1, 1 and 2 up to a common factor, so the
    // shared end of two quarters carries one weight.
    let weights = [1, 1, 2, 2, 4, 4, 8, 8, 16].map(Real::from_i64).to_vec();
    let knots = [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4]
        .map(Rational::from_i64)
        .to_vec();
    BSplineCurve::new(2, knots, controls, weights, dec).map(Some)
}

/// The complete meeting of a circle with a finite rational patch or atlas.
/// The spline solver labels no contact, so a point where the circle runs
/// along the surface is refused rather than called a crossing. Other
/// circles and supports return `None`.
pub(super) fn hits(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    plan: &Option<Arc<Plan>>,
    dec: &mut Decider,
) -> Result<Option<Answer<CurveSurface>>, Refusal> {
    let (Curve::Circle(circle), Surface::BSpline(support)) = (geom.curve(c), geom.surface(s))
    else {
        return Ok(None);
    };
    if !matches!(
        support,
        SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_)
    ) {
        return Ok(None);
    }
    let (circle, support) = (circle.clone(), support.clone());
    let Some(spline) = spline(&circle, dec)? else {
        return Ok(None);
    };
    let answer = match &support {
        SplineSupport::RationalPatch(patch) => patch.spline_hits(&spline, dec)?,
        SplineSupport::RationalAtlas(atlas) => atlas.spline_hits(&spline, dec)?,
        _ => None,
    };
    let positions = match answer {
        None => return Ok(None),
        Some(SectionHits::Contained) => return Ok(Some(Answer::exact(CurveSurface::Contained))),
        Some(SectionHits::Points(positions)) => positions,
    };
    let surface = Surface::BSpline(support);
    for position in &positions {
        let tangent = circle.normal.cross(&position.minus(&circle.center));
        let normal = surface.normal_at(position, dec)?;
        if sign(&tangent.dot(&normal), dec)? == Sign::Zero {
            return Err(Refusal::new(
                "intersect.parametric-surface",
                "a circle touching a finite patch needs a contact proof",
            ));
        }
    }
    finite_hits(geom, c, s, positions, None, plan, dec).map(Some)
}
