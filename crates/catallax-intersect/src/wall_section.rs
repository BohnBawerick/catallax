//! Sections of a spline wall against another wall along the same direction, and
//! against sections known by places on another patch of the same curve.

use crate::math::sign;
use crate::{Contact, CurveSurface, wall_change};
use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_shapes::{
    BezierExtrusion, Curve, CurveId, GeomStore, PatchSectionBranch, Plane, Point3, RationalPatch,
    SectionSurface, SplineSupport, Surface, SurfaceId, Vector3,
};

/// Where a section of one wall meets another wall.
pub(crate) enum Meetings {
    /// The section lies in the other wall.
    Contained,
    /// At these points, each with whether the two touch there.
    Points(Vec<(Point3, bool)>),
}

/// Where a section of a wall's patch meets another wall along the same
/// direction. The two walls meet in lines along that direction, and a plane
/// square to the chord of the section's wall cuts that wall in one of those
/// lines alone. So the section meets the other wall exactly where it meets
/// those planes. `None` where either is no such wall.
pub(crate) fn meetings(
    branch: &PatchSectionBranch,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<Meetings>, Refusal> {
    let [chart] = branch.charts() else {
        return Ok(None);
    };
    let other = match surface {
        Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => Some(wall.clone()),
        Surface::BSpline(SplineSupport::RationalPatch(patch)) => {
            BezierExtrusion::of_patch(patch, dec)?
        }
        _ => None,
    };
    let (Some(other), Some(own)) = (other, BezierExtrusion::of_patch(chart, dec)?) else {
        return Ok(None);
    };
    let plan = match crate::pair::walls(&own, &other, dec) {
        Err(refusal) if refusal.code == "intersect.unsupported-pair" => return Ok(None),
        plan => plan?,
    };
    let (lines, points) = match plan {
        crate::pair::WallMeeting::Same => return Ok(Some(Meetings::Contained)),
        crate::pair::WallMeeting::Apart { lines, points } => (lines, points),
    };
    let mut found = Vec::new();
    for point in points {
        if branch.contains(&point, dec)? {
            found.push((point, true));
        }
    }
    for (origin, contact) in lines {
        let plane = SectionSurface::Plane(Plane {
            origin,
            normal: own.chord().clone(),
            ref_dir: own.direction().clone(),
        });
        let Some(contacts) = branch.surface_contacts(&plane, dec)? else {
            return Ok(Some(Meetings::Contained));
        };
        found.extend(
            contacts
                .into_iter()
                .map(|(point, touches)| (point, touches || contact == Contact::Tangent)),
        );
    }
    branch
        .in_order(found, dec)
        .map(|found| Some(Meetings::Points(found)))
}

/// Where a circle or an ellipse meets a wall's patch whose direction its plane
/// holds. The plane cuts the wall in lines, so the points come from the conic and
/// a line in one plane, in square roots alone. `None` for any other pair, and
/// where the plane touches the wall or holds a part of it.
pub(crate) fn conic_meetings(
    geom: &mut GeomStore,
    curve: CurveId,
    surface: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<Vec<(Point3, bool)>>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = geom.surface(surface) else {
        return Ok(None);
    };
    // The conic's plane, with the conic's seam as its direction.
    let plane = match geom.curve(curve) {
        Curve::Circle(circle) => Plane {
            origin: circle.center.clone(),
            normal: circle.normal.clone(),
            ref_dir: circle.ref_dir.clone(),
        },
        Curve::Ellipse(ellipse) => Plane {
            origin: ellipse.center.clone(),
            normal: ellipse.normal.clone(),
            ref_dir: ellipse.major_dir.clone(),
        },
        _ => return Ok(None),
    };
    let Some(wall) = BezierExtrusion::of_patch(patch, dec)? else {
        return Ok(None);
    };
    if sign(&plane.normal.dot(wall.direction()), dec)? != Sign::Zero {
        return Ok(None);
    }
    let lines = match crate::pair::plane_along_wall(&plane, &wall, dec) {
        Err(refusal) if refusal.code.starts_with("intersect.bezier-plane") => return Ok(None),
        lines => lines?,
    };
    let mut found = Vec::new();
    for (origin, contact) in lines {
        if contact == Contact::Tangent {
            return Ok(None);
        }
        // Square to the chord, along which the wall only advances, this plane
        // cuts the wall in the one line.
        let across = geom.add_surface(Surface::Plane(Plane {
            origin,
            normal: wall.chord().clone(),
            ref_dir: wall.direction().clone(),
        }));
        match crate::hits::intersect(geom, curve, across, false, dec)?.value {
            CurveSurface::Contained => return Ok(None),
            CurveSurface::Disjoint => {}
            CurveSurface::Meets(hits) => found.extend(
                hits.into_iter()
                    .map(|hit| (geom.position(hit.point), hit.contact == Contact::Tangent)),
            ),
        }
    }
    from_seam(found, &plane, dec).map(Some)
}

/// Points of a conic in the order in which it runs from its seam. Seen in its own
/// plane from its centre, a turn past the seam's line starts the second half.
fn from_seam(
    points: Vec<(Point3, bool)>,
    plane: &Plane,
    dec: &mut Decider,
) -> Result<Vec<(Point3, bool)>, Refusal> {
    let across = plane.normal.cross(&plane.ref_dir);
    let mut found: Vec<(bool, Vector3, (Point3, bool))> = Vec::with_capacity(points.len());
    for (point, touches) in points {
        let from = point.minus(&plane.origin);
        let second = match sign(&from.dot(&across), dec)? {
            Sign::Positive => false,
            Sign::Negative => true,
            Sign::Zero => sign(&from.dot(&plane.ref_dir), dec)? == Sign::Negative,
        };
        let mut at = found.len();
        while at > 0 {
            let (half, before, _) = &found[at - 1];
            let turn = before.cross(&from).dot(&plane.normal);
            if (!*half && second) || (*half == second && sign(&turn, dec)? != Sign::Negative) {
                break;
            }
            at -= 1;
        }
        found.insert(at, (second, from, (point, touches)));
    }
    Ok(found.into_iter().map(|(_, _, point)| point).collect())
}

/// `branch` as a section of `patch`, where its own patch has the points of
/// `patch` at the same parameters, or both are walls over one curve along one
/// direction. `None` where it already is, or no such relation is found.
pub fn section_on_patch(
    patch: &RationalPatch,
    branch: &PatchSectionBranch,
    dec: &mut Decider,
) -> Result<Option<PatchSectionBranch>, Refusal> {
    let [own] = branch.charts() else {
        return Ok(None);
    };
    if own.shares_definition_nodes(patch) {
        return Ok(None);
    }
    if own.carrier().same_definition(patch.carrier()) {
        let same = [Rational::one(), Rational::zero()];
        return Ok(branch.rebased(patch, [&same, &same]));
    }
    let (Some(from), Some(to)) = (
        BezierExtrusion::of_patch(own, dec)?,
        BezierExtrusion::of_patch(patch, dec)?,
    ) else {
        return Ok(None);
    };
    Ok(wall_change(&from, &to, dec)?
        .and_then(|change| branch.rebased(patch, [&change.along, &change.up])))
}

/// `other` as a section of the patch that `branch` is known on. `None` where
/// both are known on equal patches, or on patches that share no curve.
pub fn section_on_one_wall(
    branch: &PatchSectionBranch,
    other: &PatchSectionBranch,
    dec: &mut Decider,
) -> Result<Option<PatchSectionBranch>, Refusal> {
    match branch.charts() {
        [chart] if !branch.on_charts_of(other) => section_on_patch(chart, other, dec),
        _ => Ok(None),
    }
}
