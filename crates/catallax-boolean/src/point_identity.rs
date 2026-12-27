//! Optional uniqueness certificates for points known by the surfaces they lie on.

use catallax_numbers::{
    BoxRoots, Decider, FactKind, Outcome, PolySystem, Rational, RealPoly, Refusal, RootBox,
};
use catallax_shapes::{
    Curve, GeomKey, GeomStore, MeetOf, Point3, PointDef, PointId, Position, RationalPatch,
    SectionSurface, SplineSupport, Surface, SurfaceId,
};
use std::sync::Arc;

fn closed_position(geom: &GeomStore, point: PointId) -> Option<&Point3> {
    match geom.point(point) {
        PointDef::Explicit(position) => Some(position),
        PointDef::Meet(meeting) => match &meeting.position {
            Position::Closed(position) => Some(position),
            Position::Isolated(_) => None,
        },
    }
}

fn cylinder_sources(geom: &GeomStore, point: PointId) -> Option<[SurfaceId; 3]> {
    let PointDef::Meet(meeting) = geom.point(point) else {
        return None;
    };
    let MeetOf::CurveSurface(curve, surface) = &meeting.of else {
        return None;
    };
    let Curve::Intersection(intersection) = geom.curve(*curve) else {
        return None;
    };
    let surfaces = [intersection.surfaces[0], intersection.surfaces[1], *surface];
    if surfaces[0] == surfaces[1]
        || surfaces[0] == surfaces[2]
        || surfaces[1] == surfaces[2]
        || surfaces.iter().any(|&surface| {
            !matches!(geom.surface(surface), Surface::Cylinder(_))
                || !geom.surface(surface).has_rational_definition()
        })
    {
        None
    } else {
        Some(surfaces)
    }
}

/// Proves separation or equality; inconclusive bounds retain scalar equality.
/// Incidence establishes both roots, not which root, trim membership or orientation.
pub(crate) fn same_cylinder_point(
    geom: &GeomStore,
    existing: PointId,
    incoming: PointId,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    if dec.policy().max_precision_bits < 64 {
        return Ok(None);
    }
    let (Some(a), Some(b)) = (
        closed_position(geom, existing),
        closed_position(geom, incoming),
    ) else {
        return Ok(None);
    };
    let coordinates = [(&a.x, &b.x), (&a.y, &b.y), (&a.z, &b.z)];
    if coordinates
        .iter()
        .all(|(a, b)| a.rational_ref().is_some() && b.rational_ref().is_some())
        || coordinates.iter().any(|(a, b)| {
            let (a, b) = (a.approx(), b.approx());
            a.hi() < b.lo() || b.hi() < a.lo()
        })
    {
        return Ok(None);
    }
    let Some(surfaces) =
        cylinder_sources(geom, incoming).or_else(|| cylinder_sources(geom, existing))
    else {
        return Ok(None);
    };
    if surfaces.iter().any(|&surface| {
        [existing, incoming].into_iter().any(|point| {
            !geom.facts().holds(
                FactKind::Incident,
                GeomKey::Point(point),
                GeomKey::Surface(surface),
            )
        })
    }) {
        return Ok(None);
    }
    dec.check_deadline()?;
    let mut lo = std::array::from_fn::<_, 3, _>(|_| Rational::zero());
    let mut hi = std::array::from_fn::<_, 3, _>(|_| Rational::zero());
    let margin = Rational::one().mul_pow2(-32);
    for (axis, (a, b)) in coordinates.into_iter().enumerate() {
        let bounds = (|| {
            Ok::<_, Refusal>((
                dec.enclose_budgeted_at(a, 64)?,
                dec.enclose_budgeted_at(b, 64)?,
            ))
        })();
        let (a, b) = match bounds {
            Ok(bounds) => bounds,
            Err(error)
                if error.code == "numbers.deadline"
                    || error.code == "numbers.operation-budget"
                    || catallax_numbers::current_operation_work().exhausted =>
            {
                return Err(error);
            }
            Err(_) => return Ok(None),
        };
        if a.hi() < b.lo() || b.hi() < a.lo() {
            return Ok(Some(false));
        }
        lo[axis] = &a.lo().min(b.lo()) - &margin;
        hi[axis] = &a.hi().max(b.hi()) + &margin;
    }
    let Some(equations) = surfaces
        .iter()
        .map(|&surface| geom.implicit(surface)?.as_rational())
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(None);
    };
    let system = Arc::new(
        catallax_numbers::PolySystem::new(equations).expect("three cylinder equations in xyz"),
    );
    let candidate = RootBox::new(Vec::from(lo), Vec::from(hi)).expect("ordered coordinate hull");
    // Both retained witnesses are roots in this hull. Padding gives the
    // certificate an interior; it is not a coincidence tolerance. A hull with
    // two roots cannot prove uniqueness. One precision attempt leaves the
    // original scalar method available near singularities.
    match dec.certify_root_at(&system, &candidate, 64) {
        Outcome::Proven(BoxRoots::One(_)) => Ok(Some(true)),
        Outcome::Refused(error)
            if error.code == "numbers.root-not-certified"
                && !catallax_numbers::current_operation_work().exhausted =>
        {
            Ok(None)
        }
        Outcome::Refused(error) => Err(error),
        _ => Ok(None),
    }
}

/// The patches and the cuts of patches that a point lies on by definition: those
/// recorded for it, those of the curve and the surface it is a meeting of, and
/// those recorded for that curve.
fn patch_supports(geom: &GeomStore, point: PointId) -> (Vec<RationalPatch>, Vec<SectionSurface>) {
    let mut surfaces = Vec::new();
    let mut curves = Vec::new();
    if let PointDef::Meet(meeting) = geom.point(point)
        && let MeetOf::CurveSurface(curve, surface) = &meeting.of
    {
        curves.push(*curve);
        surfaces.push(*surface);
    }
    let incident = |key: GeomKey| {
        geom.facts()
            .facts_about(key)
            .into_iter()
            .filter(move |fact| fact.kind == FactKind::Incident && fact.a == key)
            .map(|fact| fact.b)
            .collect::<Vec<_>>()
    };
    for key in incident(GeomKey::Point(point)) {
        match key {
            GeomKey::Curve(curve) => curves.push(curve),
            GeomKey::Surface(surface) => surfaces.push(surface),
            GeomKey::Point(_) => {}
        }
    }
    let mut patches = Vec::new();
    let mut cuts = Vec::new();
    for curve in curves {
        if let Curve::PatchSection(branch) = geom.curve(curve) {
            if let [chart] = branch.charts() {
                patches.push(chart.clone());
            }
            cuts.push(branch.surface().clone());
        }
        surfaces.extend(
            incident(GeomKey::Curve(curve))
                .into_iter()
                .filter_map(|key| match key {
                    GeomKey::Surface(surface) => Some(surface),
                    _ => None,
                }),
        );
    }
    surfaces.sort_unstable();
    surfaces.dedup();
    for surface in surfaces {
        match geom.surface(surface) {
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => patches.push(patch.clone()),
            surface => cuts.extend(SectionSurface::of(surface)),
        }
    }
    (patches, cuts)
}

/// Whether two points of one patch are the same point, where both lie on the
/// same two cuts of it. Both are then roots of two rational equations in the
/// patch's parameters, and a box that holds both and only one root settles
/// them. Their coordinates may be written in unrelated ways, which makes a
/// comparison of the numbers themselves cost more than everything else.
/// `None` leaves that comparison to the caller.
pub(crate) fn same_patch_point(
    geom: &GeomStore,
    existing: PointId,
    incoming: PointId,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    const BITS: u32 = 64;
    if dec.policy().max_precision_bits < BITS {
        return Ok(None);
    }
    let (Some(a), Some(b)) = (
        closed_position(geom, existing),
        closed_position(geom, incoming),
    ) else {
        return Ok(None);
    };
    if [(&a.x, &b.x), (&a.y, &b.y), (&a.z, &b.z)]
        .iter()
        .all(|(a, b)| a.rational_ref().is_some() && b.rational_ref().is_some())
    {
        return Ok(None);
    }
    let (ours, cuts) = patch_supports(geom, existing);
    if ours.is_empty() {
        return Ok(None);
    }
    let (theirs, others) = patch_supports(geom, incoming);
    let Some(patch) = ours.iter().find(|patch| {
        theirs
            .iter()
            .any(|other| patch.carrier().same_definition(other.carrier()))
    }) else {
        return Ok(None);
    };
    let equations = |cuts: &[SectionSurface]| -> Vec<RealPoly> {
        cuts.iter()
            .filter_map(|cut| patch.cut_equation(cut))
            .filter(|equation| equation.rational().is_some())
            .collect()
    };
    let (cuts, others) = (equations(&cuts), equations(&others));
    let mut common: Vec<RealPoly> = Vec::new();
    for cut in cuts {
        let mut shared = false;
        for other in &others {
            shared = shared || cut.has_multiple(other, dec)?;
        }
        for known in &common {
            shared = shared && !cut.has_multiple(known, dec)?;
        }
        if shared {
            common.push(cut);
        }
        if common.len() == 2 {
            break;
        }
    }
    let Some(system) = common
        .iter()
        .map(RealPoly::as_rational)
        .collect::<Option<Vec<_>>>()
        .filter(|system| system.len() == 2)
        .and_then(PolySystem::new)
        .map(Arc::new)
    else {
        return Ok(None);
    };
    let place = |point: &Point3, dec: &mut Decider| match patch.parameters_at(point, dec) {
        Err(error)
            if error.code == "numbers.deadline"
                || error.code == "numbers.operation-budget"
                || catallax_numbers::current_operation_work().exhausted =>
        {
            Err(error)
        }
        Err(_) => Ok(None),
        found => found,
    };
    let (Some(a), Some(b)) = (place(a, dec)?, place(b, dec)?) else {
        return Ok(None);
    };
    let margin = Rational::one().mul_pow2(-32);
    let (mut lo, mut hi) = (Vec::with_capacity(2), Vec::with_capacity(2));
    for (a, b) in a.iter().zip(&b) {
        let a = dec.enclose_budgeted_at(a, BITS)?;
        let b = dec.enclose_budgeted_at(b, BITS)?;
        if a.hi() < b.lo() || b.hi() < a.lo() {
            return Ok(Some(false));
        }
        lo.push(&a.lo().min(b.lo()) - &margin);
        hi.push(&a.hi().max(b.hi()) + &margin);
    }
    let hull = RootBox::new(lo, hi).expect("an ordered hull");
    match dec.certify_root_at(&system, &hull, BITS) {
        Outcome::Proven(BoxRoots::One(_)) => Ok(Some(true)),
        Outcome::Refused(error)
            if error.code != "numbers.root-not-certified"
                || catallax_numbers::current_operation_work().exhausted =>
        {
            Err(error)
        }
        _ => Ok(None),
    }
}

#[cfg(test)]
mod tests;
