//! Circles and ellipses against finite rational patches and atlases.
//!
//! One with a rational centre and rational semi-axes along a rational frame is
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

/// A circle or an ellipse, by its centre and two perpendicular semi-axes.
struct Conic {
    center: RPoint3,
    axes: [RVector3; 2],
}

/// `None` for any other curve, and where the centre or a semi-axis is not
/// rational.
fn conic(curve: &Curve) -> Option<Conic> {
    let (center, normal, seam, squares) = match curve {
        Curve::Circle(circle) => (
            &circle.center,
            &circle.normal,
            &circle.ref_dir,
            [&circle.radius_sq; 2],
        ),
        Curve::Ellipse(ellipse) => (
            &ellipse.center,
            &ellipse.normal,
            &ellipse.major_dir,
            [&ellipse.major_sq, &ellipse.minor_sq],
        ),
        _ => return None,
    };
    let (normal, seam) = (rational_vector(normal)?, rational_vector(seam)?);
    Some(Conic {
        center: rational_point(center)?,
        axes: [
            radius_along(&seam, squares[0].rational_ref()?)?,
            radius_along(&normal.cross(&seam), squares[1].rational_ref()?)?,
        ],
    })
}

impl Conic {
    /// The direction in which the curve runs at one of its points.
    fn tangent(&self, position: &Point3) -> Vector3 {
        let from = position.minus(&self.center.to_real());
        let [first, second] = self.axes.each_ref().map(RVector3::to_real);
        let cosine = from.dot(&first) / first.norm_squared();
        let sine = from.dot(&second) / second.norm_squared();
        second.scaled(&cosine).minus(&first.scaled(&sine))
    }
}

/// The whole curve from its first semi-axis, counter-clockwise about its
/// normal.
fn spline(conic: &Conic, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let Conic {
        center,
        axes: [e1, e2],
    } = conic;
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
    BSplineCurve::new(2, knots, controls, weights, dec)
}

/// The complete meeting of a circle or an ellipse with a finite rational patch
/// or atlas. The spline solver labels no contact, so a point where the curve
/// runs along the surface is refused rather than called a crossing. Other
/// curves and supports return `None`.
pub(super) fn hits(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    plan: &Option<Arc<Plan>>,
    dec: &mut Decider,
) -> Result<Option<Answer<CurveSurface>>, Refusal> {
    let Surface::BSpline(support) = geom.surface(s) else {
        return Ok(None);
    };
    if !matches!(
        support,
        SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_)
    ) {
        return Ok(None);
    }
    let Some(conic) = conic(geom.curve(c)) else {
        return Ok(None);
    };
    let support = support.clone();
    let spline = spline(&conic, dec)?;
    if let SplineSupport::RationalAtlas(atlas) = &support
        && atlas.proves_apart_from_curve(&spline, dec)?
    {
        return Ok(Some(Answer::exact(CurveSurface::Disjoint)));
    }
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
        let tangent = conic.tangent(position);
        let normal = surface.normal_at(position, dec)?;
        if sign(&tangent.dot(&normal), dec)? == Sign::Zero {
            return Err(Refusal::new(
                "intersect.parametric-surface",
                "a circle or an ellipse touching a finite patch needs a contact proof",
            ));
        }
    }
    finite_hits(geom, c, s, positions, None, plan, dec).map(Some)
}
