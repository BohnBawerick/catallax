//! Exact rays against trimmed faces. Boundary-edge hits never choose a side.

use crate::Containment;
use crate::geometry::{r, refusal, sign, undecided};
use crate::graph::FaceFilters;
use crate::region::{Location, locate};
use catallax_intersect::{
    Contact, CurveSurface, intersect_curve_surface, intersect_curve_surface_with_line_parameter,
};
use catallax_numbers::{Coincidence, Decider, Outcome, Refusal, Sign, ZeroProof};
use catallax_shapes::{Curve, Line, Point3, PointDef, RVector3, SplineSupport, Surface, Vector3};
use catallax_topology::{BodyId, BodyKind, FaceId, Loop, Model, Sense, SplinePrism};
use std::sync::Arc;

/// The body that points are placed in: its faces, and a box round each, so
/// that a point or a ray meets the faces near it and no others. A box is made
/// when it is first asked for and serves every later point.
#[derive(Clone)]
pub(crate) struct Target {
    pub(crate) body: BodyId,
    pub(crate) faces: Arc<[FaceId]>,
    filters: Arc<FaceFilters>,
    closed: bool,
}

impl Target {
    pub(crate) fn new(model: &Model, body: BodyId) -> Self {
        let faces = model.faces_of_body(body);
        Self {
            body,
            filters: FaceFilters::of(&faces),
            faces: faces.into(),
            closed: shells_closed(model, body),
        }
    }

    /// Whether a face's box leaves the point out.
    pub(crate) fn excludes(&self, model: &Model, face: FaceId, point: &Point3) -> bool {
        self.filters.excludes(model, face, point)
    }
}

pub(crate) fn faces(
    model: &mut Model,
    faces: &[FaceId],
    point: &Point3,
    dec: &mut Decider,
) -> Outcome<Containment> {
    faces_near(model, faces, &FaceFilters::of(faces), point, dec)
}

fn faces_near(
    model: &mut Model,
    faces: &[FaceId],
    filters: &Arc<FaceFilters>,
    point: &Point3,
    dec: &mut Decider,
) -> Outcome<Containment> {
    match classify(model, faces, filters, point, dec) {
        Ok(Some(value)) => Outcome::Proven(value),
        Ok(None) => Outcome::ProvenCoincident(Coincidence {
            proof: ZeroProof::ExactArithmetic,
        }),
        Err(error) => Outcome::Refused(error),
    }
}
/// Whether the query point lies on `face`, boundary included.
fn on_face(
    model: &mut Model,
    face: FaceId,
    query: catallax_shapes::PointId,
    point: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let surface = model.face(face).surface;
    // A point outside a patch's control nets is not on the patch.
    if crate::carrier_bounds::point_misses_patch(model.geom().surface(surface), point) {
        return Ok(false);
    }
    if matches!(
        model.geom().surface(surface),
        Surface::BSpline(
            SplineSupport::BezierExtrusion(_)
                | SplineSupport::RationalPatch(_)
                | SplineSupport::RationalAtlas(_)
        )
    ) {
        return Ok(crate::geometry::on_surface(
            model,
            surface,
            query,
            dec,
            "boolean.classify-ambiguous",
        )? && locate(model, face, query, dec)? != Location::Outside);
    }
    // A proved miss of a finite support owes no global side of it.
    if let Surface::BSpline(support) = model.geom().surface(surface)
        && support.misses_point(point, dec)?
    {
        return Ok(false);
    }
    match model.geom().side(surface, query, dec) {
        Outcome::Proven(_) => Ok(false),
        Outcome::ProvenCoincident(_) => Ok(locate(model, face, query, dec)? != Location::Outside),
        Outcome::NotExact(n) => Err(undecided("boolean.classify-ambiguous", n)),
        Outcome::Refused(error) => Err(error),
    }
}

fn classify(
    model: &mut Model,
    faces: &[FaceId],
    filters: &Arc<FaceFilters>,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<Containment>, Refusal> {
    if faces.is_empty() {
        return Ok(Some(Containment::Outside));
    }
    let query = model
        .geom_mut()
        .add_point(PointDef::Explicit(point.clone()));
    // Each face is tested on its own; workers test later faces ahead.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("point sides");
    let mut ahead = catallax_numbers::run_ahead!(dec, faces.len());
    for (index, &face) in faces.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        ahead.at(index, || {
            let (model, faces, point) = (model.clone(), faces.to_vec(), point.clone());
            let filters = filters.clone();
            move |index: usize, dec: &mut Decider| {
                if !filters.excludes(&model, faces[index], &point) {
                    let _ = on_face(&mut model.clone(), faces[index], query, &point, dec);
                }
            }
        });
        if !filters.excludes(model, face, point) && on_face(model, face, query, point, dec)? {
            return Ok(None);
        }
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    if let Some(found) = wall_parity(model, faces, filters, point, dec)? {
        return Ok(Some(found));
    }
    let substitute = faces.iter().any(|&face| algebraic_spline(model, face));
    // An exact cap normal avoids unnecessary high-height side intersections.
    let normal = faces.iter().find_map(|&face| {
        let surface = model.face(face).surface;
        match model.geom().surface(surface) {
            Surface::Plane(plane) => Some((surface, plane.normal.clone())),
            _ => None,
        }
    });
    if let Some(found) = clear_parity(
        model,
        faces,
        filters,
        point,
        normal.as_ref().map(|(_, direction)| direction),
        dec,
    )? {
        return Ok(Some(found));
    }
    let mut rejected_direction = None;
    if let Some((surface, direction)) = normal {
        // A ray that crosses plane faces alone needs no exact meeting with a
        // curved support. When control nets do not prove the cap normal's ray
        // clear of every curved face, a ray aimed at a plane's origin that
        // they do prove clear is counted first.
        if let Some(aimed) = aimed_past_curved(model, faces, point, &direction)
            && let Some(inside) =
                ray_parity_owned(model, faces, filters, point, aimed, substitute, dec)?
        {
            return Ok(Some(if inside {
                Containment::Inside
            } else {
                Containment::Outside
            }));
        }
        if let Some(inside) =
            ray_parity_owned(model, faces, filters, point, direction, substitute, dec)?
        {
            return Ok(Some(if inside {
                Containment::Inside
            } else {
                Containment::Outside
            }));
        }
        let Surface::Plane(plane) = model.geom().surface(surface) else {
            unreachable!("selected plane does not change");
        };
        // This is duplicate-work suppression, not a geometry predicate. An
        // algebraic direction with no cheap rational key simply remains eligible.
        if let Some([x, y, z]) = plane.normal.rational_components()
            && x.sign() == Sign::Positive
        {
            rejected_direction = Some((y / x, z / x));
        }
    }
    for choice in 0..crate::geometry::DIRECTION_ATTEMPTS {
        let (a, b) = crate::geometry::probe_parameters(choice);
        if rejected_direction
            .as_ref()
            .is_some_and(|(y, z)| &a == y && &b == z)
        {
            continue;
        }
        let direction = RVector3::new(r(1), a, b).to_real();
        if let Some(inside) =
            ray_parity_owned(model, faces, filters, point, direction, substitute, dec)?
        {
            return Ok(Some(if inside {
                Containment::Inside
            } else {
                Containment::Outside
            }));
        }
    }
    Err(refusal(
        "boolean.classify-ambiguous",
        "no rational ray avoided the face boundaries",
    ))
}
/// A direction from `point` to the origin of one of the plane faces whose
/// ray control nets prove clear of every other face, when they do not prove
/// the ray along `normal` clear. `None` when every other face is a plane,
/// when the ray along `normal` is already clear, or when no aimed ray is.
/// Only supports with control nets are ever proved clear.
fn aimed_past_curved(
    model: &Model,
    faces: &[FaceId],
    point: &Point3,
    normal: &Vector3,
) -> Option<Vector3> {
    let surface = |face: FaceId| model.geom().surface(model.face(face).surface);
    let curved: Vec<&Surface> = faces
        .iter()
        .map(|&face| surface(face))
        .filter(|support| !matches!(support, Surface::Plane(_)))
        .collect();
    let clear = |direction: &Vector3| {
        curved
            .iter()
            .all(|support| crate::carrier_bounds::ray_misses_patch(support, point, direction))
    };
    // Nothing here proves a ray clear of any other curved support.
    if curved.is_empty()
        || curved
            .iter()
            .any(|support| !matches!(support, Surface::BSpline(_)))
        || clear(normal)
    {
        return None;
    }
    faces.iter().find_map(|&face| {
        let Surface::Plane(plane) = surface(face) else {
            return None;
        };
        let direction = plane.origin.minus(point);
        // A direction whose length is not proved positive is passed over.
        (direction.norm_squared().approx().lo() > 0.0 && clear(&direction)).then_some(direction)
    })
}

/// Whole wall patches tried, nearest first, for an aimed ray.
const AIMED_PATCHES: usize = 8;
/// Where on a wall patch an aimed ray is sent, as fractions of its span. The
/// odd denominators keep each target off every halving of the span.
const AIMED_TARGETS: [[crate::carrier_bounds::Fraction; 2]; 6] = [
    [(3, 7), (1, 3)],
    [(3, 7), (2, 3)],
    [(1, 7), (1, 3)],
    [(1, 7), (2, 3)],
    [(5, 7), (1, 3)],
    [(5, 7), (2, 3)],
];

/// Primitive directions with small whole coordinates, shortest first.
fn clear_directions() -> Vec<RVector3> {
    fn common(a: i64, b: i64) -> i64 {
        if b == 0 { a.abs() } else { common(b, a % b) }
    }
    let mut all = Vec::new();
    for x in -3i64..=3 {
        for y in -3i64..=3 {
            for z in -3i64..=3 {
                if common(common(x, y), z) == 1 {
                    all.push((x * x + y * y + z * z, x, y, z));
                }
            }
        }
    }
    all.sort_unstable();
    all.into_iter()
        .map(|(_, x, y, z)| RVector3::new(r(x), r(y), r(z)))
        .collect()
}

/// Containment in a body with embedded wall patches, with no ray solved
/// against a patch.
///
/// A ray that control nets prove clear of every wall patch crosses only the
/// other faces, which are counted as usual. Failing that, a ray aimed at a
/// known point of one whole wall patch, proved to cross that patch once
/// there and to clear the others, adds that one crossing. `None` when the
/// body has no such wall or no such ray is found.
fn wall_parity(
    model: &mut Model,
    faces: &[FaceId],
    filters: &Arc<FaceFilters>,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<Containment>, Refusal> {
    use crate::curve_pair::PatchWalls;
    let patch_of =
        |model: &Model, face: FaceId| match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::RationalPatch(patch)) => Some(patch.clone()),
            _ => None,
        };
    if !faces.iter().any(|&face| patch_of(model, face).is_some()) {
        return Ok(None);
    }
    let rows = PatchWalls::recorded_rows(model);
    let (walls, others): (Vec<FaceId>, Vec<FaceId>) = faces
        .iter()
        .copied()
        .partition(|&face| rows.contains_key(&model.face(face).surface));
    if walls.is_empty() {
        return Ok(None);
    }
    let answer = |inside: bool| {
        if inside {
            Containment::Inside
        } else {
            Containment::Outside
        }
    };
    let clears = |model: &Model, aimed: Option<FaceId>, direction: &Vector3| {
        walls.iter().all(|&face| {
            Some(face) == aimed
                || crate::carrier_bounds::ray_misses_patch(
                    model.geom().surface(model.face(face).surface),
                    point,
                    direction,
                )
        })
    };
    let ray = |model: &mut Model, direction, dec: &mut Decider| match ray_parity_owned(
        model, &others, filters, point, direction, false, dec,
    ) {
        Err(refusal) if !refusal.code.starts_with("numbers.") => Ok(None),
        result => result,
    };
    for direction in clear_directions() {
        let direction = direction.to_real();
        if !clears(model, None, &direction) {
            continue;
        }
        dec.charge_work(1)?;
        if let Some(inside) = ray(model, direction, dec)? {
            return Ok(Some(answer(inside)));
        }
    }
    let here = [&point.x, &point.y, &point.z].map(|x| x.approx().mid());
    let mut near: Vec<(f64, FaceId)> = walls
        .iter()
        .filter_map(|&face| {
            let surface = model.face(face).surface;
            if !PatchWalls::whole(model, face, &rows[&surface]) {
                return None;
            }
            let centre = crate::carrier_bounds::patch_centre(model.geom().surface(surface))?;
            let distance: f64 = (0..3).map(|i| (centre[i] - here[i]).powi(2)).sum();
            distance.is_finite().then_some((distance, face))
        })
        .collect();
    near.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
    for &(_, face) in near.iter().take(AIMED_PATCHES) {
        let Some(patch) = patch_of(model, face) else {
            continue;
        };
        let carrier = patch.carrier();
        let Some(span) = carrier.span_indices().next() else {
            continue;
        };
        let domain = patch.domain();
        for target in AIMED_TARGETS {
            dec.charge_work(1)?;
            let at: [catallax_numbers::Rational; 2] = std::array::from_fn(|axis| {
                let [lo, hi] = &domain[axis];
                let (numerator, denominator) = target[axis];
                lo.clone()
                    + (hi.clone() - lo.clone())
                        * catallax_numbers::Rational::from_ratio(
                            numerator as i64,
                            denominator as i64,
                        )
                        .expect("fixed denominator")
            });
            let [x, y, z] = carrier.rational_point_on_span(span, [&at[0], &at[1]], dec)?;
            let direction = Point3::new(x.into(), y.into(), z.into()).minus(point);
            let surface = model.geom().surface(model.face(face).surface);
            if !crate::carrier_bounds::line_crosses_patch_once(surface, point, &direction, target)
                || !clears(model, Some(face), &direction)
            {
                continue;
            }
            if let Some(inside) = ray(model, direction, dec)? {
                // The aimed patch adds one crossing.
                return Ok(Some(answer(!inside)));
            }
        }
    }
    Ok(None)
}

/// Small whole directions tried for a ray clear of every spline face.
const CLEAR_DIRECTIONS: usize = 26;

/// Whether a face is a rational patch or atlas with algebraic coefficients.
/// Exact rays meet faces with rational coefficients cheaply; algebraic ones
/// make each exact hit a search in their field.
fn algebraic_spline(model: &Model, face: FaceId) -> bool {
    let surface = model.geom().surface(model.face(face).surface);
    matches!(
        surface,
        Surface::BSpline(SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_))
    ) && !surface.has_rational_definition()
}

/// Containment by a ray that control nets prove clear of every rational
/// patch and atlas face with algebraic coefficients, so that only the other
/// faces are met exactly. `None` when the body has no such face, when
/// `preferred` (the cap normal tried next) is already clear, or when no
/// small direction is.
fn clear_parity(
    model: &mut Model,
    faces: &[FaceId],
    filters: &Arc<FaceFilters>,
    point: &Point3,
    preferred: Option<&Vector3>,
    dec: &mut Decider,
) -> Result<Option<Containment>, Refusal> {
    let (nets, others): (Vec<FaceId>, Vec<FaceId>) = faces
        .iter()
        .copied()
        .partition(|&face| algebraic_spline(model, face));
    if nets.is_empty() {
        return Ok(None);
    }
    let clears = |model: &Model, direction: &Vector3| {
        nets.iter().all(|&face| {
            crate::carrier_bounds::ray_misses_patch(
                model.geom().surface(model.face(face).surface),
                point,
                direction,
            )
        })
    };
    if preferred.is_some_and(|direction| clears(model, direction)) {
        return Ok(None);
    }
    for direction in clear_directions().into_iter().take(CLEAR_DIRECTIONS) {
        let direction = direction.to_real();
        if !clears(model, &direction) {
            continue;
        }
        dec.charge_work(1)?;
        match ray_parity_owned(model, &others, filters, point, direction, true, dec) {
            Ok(Some(inside)) => {
                return Ok(Some(if inside {
                    Containment::Inside
                } else {
                    Containment::Outside
                }));
            }
            Ok(None) => {}
            Err(refusal) if !refusal.code.starts_with("numbers.") => {}
            Err(error) => return Err(error),
        }
    }
    Ok(None)
}

/// How many times the ray on line `curve` crosses the inside of `face`, or
/// `None` when the ray lies in the face's surface or meets its boundary.
fn ray_crossings(
    model: &mut Model,
    curve: catallax_shapes::CurveId,
    face: FaceId,
    filters: &FaceFilters,
    substitute: bool,
    dec: &mut Decider,
) -> Result<Option<usize>, Refusal> {
    // Most faces of a large body are nowhere near the ray.
    if let Curve::Line(line) = model.geom().curve(curve)
        && filters.misses_ray(model, face, &line.origin, &line.dir)
    {
        return Ok(Some(0));
    }
    let surface = model.face(face).surface;
    // A ray clear of a patch's control nets does not cross the patch.
    if let Curve::Line(line) = model.geom().curve(curve)
        && crate::carrier_bounds::ray_misses_patch(
            model.geom().surface(surface),
            &line.origin,
            &line.dir,
        )
    {
        return Ok(Some(0));
    }
    // A ray along a wall's generators lies in the wall or passes it by. It
    // crosses nothing.
    if let Curve::Line(line) = model.geom().curve(curve)
        && let Surface::BSpline(SplineSupport::BezierExtrusion(wall)) =
            model.geom().surface(surface)
    {
        let up = wall.direction();
        let across = line.dir.cross(up).norm_squared();
        if crate::geometry::sign(&across, dec, "boolean.classify-ambiguous")? == Sign::Zero {
            let height = &line.origin.minus(&wall.controls()[0]).dot(up) / &up.norm_squared();
            let foot = line.origin.plus(&up.scaled(&-height));
            let on = wall.lower_edge().unique_parameter_of(&foot, dec)?.is_some();
            return Ok((!on).then_some(0));
        }
    }
    let answer = if substitute && matches!(model.geom().surface(surface), Surface::Plane(_)) {
        intersect_curve_surface_with_line_parameter(model.geom_mut(), curve, surface, dec)
    } else {
        intersect_curve_surface(model.geom_mut(), curve, surface, dec)
    };
    let answer = match answer {
        Ok(answer) => answer,
        // A ray tangent to a patch, or along one of its straight lines, settles
        // no crossing count; another direction may.
        Err(error)
            if error.code == "shapes.rational-patch-unproven"
                && matches!(
                    error.detail.as_str(),
                    "the line is tangent to the finite rational patch"
                        | "the finite root query contains a whole parameter row"
                        | "the finite root query has a nonisolated parameter family"
                )
                || error.code == "intersect.parametric-surface"
                    && error.detail == "the line is tangent to the finite Bezier patch" =>
        {
            return Ok(None);
        }
        Err(error) => return Err(error),
    };
    if !answer.marks.is_empty() {
        return Err(refusal(
            "boolean.classify-ambiguous",
            "a ray intersection required an unresolved decision",
        ));
    }
    let hits = match answer.value {
        CurveSurface::Disjoint => return Ok(Some(0)),
        CurveSurface::Contained => return Ok(None),
        CurveSurface::Meets(hits) => hits,
    };
    let Curve::Line(line) = model.geom().curve(curve) else {
        unreachable!("parity ray is stored as a line");
    };
    let (origin, direction) = (line.origin.clone(), line.dir.clone());
    let mut crossings = 0usize;
    for hit in hits {
        let displacement = model.geom().position(hit.point).minus(&origin);
        if sign(
            &displacement.dot(&direction),
            dec,
            "boolean.classify-ambiguous",
        )? != Sign::Positive
        {
            continue;
        }
        let location = match locate(model, face, hit.point, dec) {
            Ok(location) => location,
            // A ray through a point where the support has no tangent plane,
            // such as a cone's apex, is not generic: another ray decides.
            // Only a refused location pays for this check.
            Err(refusal) => {
                if singular_on_support(model, face, hit.point, dec)? {
                    return Ok(None);
                }
                return Err(refusal);
            }
        };
        match location {
            Location::Outside => {}
            Location::Boundary => return Ok(None),
            Location::Inside => {
                if hit.contact == Contact::Crossing {
                    crossings += 1;
                }
            }
        }
    }
    Ok(Some(crossings))
}

/// Whether the face's support has a zero normal at the point.
fn singular_on_support(
    model: &Model,
    face: FaceId,
    point: catallax_shapes::PointId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let position = model.geom().position(point);
    let surface = model.geom().surface(model.face(face).surface);
    let Ok(normal) = surface.normal_at(&position, dec) else {
        return Ok(false);
    };
    Ok(sign(&normal.norm_squared(), dec, "boolean.classify-ambiguous")? == Sign::Zero)
}

pub(crate) fn ray_parity(
    model: &mut Model,
    faces: &[FaceId],
    point: &Point3,
    direction: &Vector3,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let filters = FaceFilters::of(faces);
    ray_parity_owned(model, faces, &filters, point, direction.clone(), false, dec)
}
/// As [`ray_parity`]. With `substitute`, for a body with algebraic spline
/// faces, the ray meets planes by substitution: its origin is then often an
/// algebraic point of those faces, and a plane gives the ray's own parameter
/// in closed form where eliminating the origin's coordinates would search
/// their field for every coefficient.
fn ray_parity_owned(
    model: &mut Model,
    faces: &[FaceId],
    filters: &Arc<FaceFilters>,
    point: &Point3,
    direction: Vector3,
    substitute: bool,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let curve = model
        .geom_mut()
        .add_curve(Curve::Line(Line::new(point.clone(), direction, dec)?));
    let mut crossings = 0usize;
    // Each face's crossings are counted on their own; workers count later
    // faces ahead.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("ray crossings");
    let mut ahead = catallax_numbers::run_ahead!(dec, faces.len());
    for (index, &face) in faces.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        ahead.at(index, || {
            let (model, faces, filters) = (model.clone(), faces.to_vec(), filters.clone());
            move |index: usize, dec: &mut Decider| {
                let (model, face) = (&mut model.clone(), faces[index]);
                let _ = ray_crossings(model, curve, face, &filters, substitute, dec);
            }
        });
        let Some(found) = ray_crossings(model, curve, face, filters, substitute, dec)? else {
            return Ok(None);
        };
        crossings += found;
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    Ok(Some(crossings % 2 == 1))
}
/// Whether every edge of each shell has as many same as reversed uses. A
/// ray's crossing parity is the same for every ray only then. A checked
/// solid has one use of each kind; a shell short of a face does not.
fn shells_closed(model: &Model, body: BodyId) -> bool {
    model.body(body).lumps.iter().all(|&lump| {
        model.lump(lump).shells.iter().all(|&shell| {
            let mut uses = std::collections::BTreeMap::new();
            for &face in &model.shell(shell).faces {
                for &lp in &model.face(face).loops {
                    if let Loop::Coedges(coedges) = model.loop_(lp) {
                        for &coedge in coedges {
                            let coedge = model.coedge(coedge);
                            *uses.entry(coedge.edge).or_insert(0_i64) += match coedge.sense {
                                Sense::Same => 1,
                                Sense::Reversed => -1,
                            };
                        }
                    }
                }
            }
            uses.values().all(|&count| count == 0)
        })
    })
}

// A complete checked prism has an exact closed form, with no ray to choose.
fn prism(
    model: &Model,
    body: BodyId,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<Outcome<Containment>>, Refusal> {
    if let Some(cell) = catallax_topology::DraftedCylinder::of_body(model, body, dec)? {
        return Ok(Some(match cell.locate(point, dec)? {
            Sign::Negative => Outcome::Proven(Containment::Inside),
            Sign::Positive => Outcome::Proven(Containment::Outside),
            Sign::Zero => Outcome::ProvenCoincident(Coincidence {
                proof: ZeroProof::ExactArithmetic,
            }),
        }));
    }
    let Some(prism) = SplinePrism::of_body(model, body, dec)? else {
        return Ok(None);
    };
    Ok(Some(match prism.locate(point, dec)? {
        Sign::Negative => Outcome::Proven(Containment::Inside),
        Sign::Positive => Outcome::Proven(Containment::Outside),
        Sign::Zero => Outcome::ProvenCoincident(Coincidence {
            proof: ZeroProof::ExactArithmetic,
        }),
    }))
}
pub(crate) fn classify_point(
    model: &mut Model,
    body: BodyId,
    point: &Point3,
    dec: &mut Decider,
) -> Outcome<Containment> {
    let target = Target::new(model, body);
    classify_in(model, &target, point, dec)
}

/// [`classify_point`] for a body asked about many points.
pub(crate) fn classify_in(
    model: &mut Model,
    target: &Target,
    point: &Point3,
    dec: &mut Decider,
) -> Outcome<Containment> {
    let body = target.body;
    match model.body(body).kind {
        BodyKind::Empty => Outcome::Proven(Containment::Outside),
        BodyKind::Solid => match prism(model, body, point, dec) {
            Ok(Some(answer)) => answer,
            Ok(None) if !target.closed => Outcome::Refused(refusal(
                "boolean.not-solid",
                "point containment requires closed shells",
            )),
            Ok(None) => faces_near(model, &target.faces, &target.filters, point, dec),
            Err(error) => Outcome::Refused(error),
        },
        _ => Outcome::Refused(refusal(
            "boolean.not-solid",
            "point containment requires a solid or empty body",
        )),
    }
}
