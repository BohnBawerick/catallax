//! Sections of a spline wall against another wall along the same direction, and
//! against sections known by places on another patch of the same curve.

use crate::{Contact, WallChange, wall_change};
use catallax_numbers::{Decider, Refusal};
use catallax_shapes::{
    BezierExtrusion, PatchSectionBranch, Plane, Point3, RationalPatch, SectionSurface,
    SplineSupport, Surface,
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
    Ok(Some(Meetings::Points(found)))
}

/// `other` as a section of the patch that `branch` is known on, where both
/// patches are walls over one curve along one direction. `None` where they
/// already are on one patch, or are not such walls.
pub fn section_on_one_wall(
    branch: &PatchSectionBranch,
    other: &PatchSectionBranch,
    dec: &mut Decider,
) -> Result<Option<PatchSectionBranch>, Refusal> {
    let ([chart], [theirs]) = (branch.charts(), other.charts()) else {
        return Ok(None);
    };
    if branch.on_charts_of(other) {
        return Ok(None);
    }
    let Some(change) = change(theirs, chart, dec)? else {
        return Ok(None);
    };
    Ok(other.rebased(chart, [&change.along, &change.up]))
}

fn change(
    from: &RationalPatch,
    to: &RationalPatch,
    dec: &mut Decider,
) -> Result<Option<WallChange>, Refusal> {
    let (Some(from), Some(to)) = (
        BezierExtrusion::of_patch(from, dec)?,
        BezierExtrusion::of_patch(to, dec)?,
    ) else {
        return Ok(None);
    };
    wall_change(&from, &to, dec)
}
