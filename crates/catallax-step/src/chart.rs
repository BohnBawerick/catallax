//! Exact, export-only cuts of periodic carrier charts.

use catallax_intersect::{Contact, CurveSurface};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{BSplineCurve, Curve, Point3, PointId, Surface, Vector3};
use catallax_topology::{EdgeId, FaceId, Model, VertexId};
use std::collections::BTreeSet;

use crate::{
    number,
    trim::{self, Geometry, Location},
};

pub(crate) struct Crossing {
    pub edge: EdgeId,
    pub point: PointId,
    pub height: Real,
    /// Signed distance from the torus core circle along the meridian
    /// reference; zero on other carriers.
    pub offset: Real,
    /// The normalized, surface-CCW boundary enters the meridian's upper side.
    pub enters: bool,
}

pub(crate) struct Meridian {
    pub reference: Vector3,
    pub crossings: Vec<Crossing>,
    /// Vertices of boundary lines that lie along the chart's seam, with the
    /// seam side the face lies on. Such a face has no crossings: the seam is
    /// its own boundary and needs no cut.
    pub aligned: Vec<(VertexId, crate::wire::Side)>,
}

enum Rail {
    Clear,
    Crosses { increasing: bool },
    Vertex { at_start: bool, side: Sign },
    Unresolved,
}

struct RailEndpoint {
    edge: EdgeId,
    forward: bool,
    at_start: bool,
    side: Sign,
}

fn exact_zero(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    match dec.sign(value) {
        catallax_numbers::Outcome::ProvenCoincident(proof) => {
            Ok(proof.proof != catallax_numbers::ZeroProof::SeparationBound)
        }
        catallax_numbers::Outcome::Refused(error) => Err(error),
        // An undecided zero refuses: reading it as "not zero" would try the
        // next frame, so the chart written would depend on the allowance.
        catallax_numbers::Outcome::NotExact(decision) => Err(Refusal::from(decision)),
        catallax_numbers::Outcome::Proven(_) => Ok(false),
    }
}

/// A rail against a periodic chart's half-plane, proved by positive-weight
/// Bezier control hulls. Closed rails can cross at their shared parameter end.
/// An open half-ellipse can instead end at a native pole; two opposite one-sided
/// incidences must then certify the transverse crossing together.
fn rail_event(
    rail: &BSplineCurve,
    origin: &Point3,
    axis: &Vector3,
    reference: &Vector3,
    dec: &mut Decider,
) -> Result<Rail, Refusal> {
    const BITS: u32 = 96;
    let degree = rail.degree();
    let count = rail.control_count();
    if !(count - 1).is_multiple_of(degree) {
        return Ok(Rail::Unresolved);
    }
    let normal = axis.cross(reference);
    let strict = |value: &Real, dec: &mut Decider| -> Result<Sign, Refusal> {
        let ball = dec.enclose_at(value, BITS)?;
        Ok(if ball.lo() > Rational::zero() {
            Sign::Positive
        } else if ball.hi() < Rational::zero() {
            Sign::Negative
        } else {
            Sign::Zero
        })
    };
    let mut sides = Vec::with_capacity(count);
    let mut ahead = Vec::with_capacity(count);
    for control in rail.controls() {
        dec.check_deadline()?;
        let radial = control.minus(origin);
        sides.push(strict(&radial.dot(&normal), dec)?);
        let projection = radial.dot(reference);
        let sign = strict(&projection, dec)?;
        ahead.push(if sign != Sign::Zero {
            Some(sign)
        } else {
            exact_zero(&projection, dec)?.then_some(Sign::Zero)
        });
    }
    let one_side = |side: Sign, range: std::ops::Range<usize>| {
        side != Sign::Zero && range.into_iter().all(|i| sides[i] == side)
    };
    if one_side(sides[0], 0..count) {
        return Ok(Rail::Clear);
    }
    // The whole control hull is valid for every positive-weight spline.
    // Consecutive degree-sized windows are Bezier spans only when every
    // interior knot has full degree multiplicity. Otherwise use exact cuts.
    if rail.knots()[degree + 1..count]
        .chunks(degree)
        .any(|knots| knots.iter().any(|knot| knot != &knots[0]))
    {
        return Ok(Rail::Unresolved);
    }
    let behind = |range: std::ops::Range<usize>| {
        range
            .into_iter()
            .all(|i| matches!(ahead[i], Some(Sign::Negative | Sign::Zero)))
    };
    if (0..count - 1).step_by(degree).all(|first| {
        let span = first..first + degree + 1;
        one_side(sides[first], span.clone()) || behind(span)
    }) {
        return Ok(Rail::Clear);
    }
    let side = sides[1];
    if one_side(side, 1..count - 1)
        && exact_zero(&rail.control(0).minus(origin).dot(&normal), dec)?
        && exact_zero(&rail.control(count - 1).minus(origin).dot(&normal), dec)?
    {
        return Ok(match (ahead[0], ahead[count - 1]) {
            (Some(Sign::Positive), Some(Sign::Negative)) => Rail::Vertex {
                at_start: true,
                side,
            },
            (Some(Sign::Negative), Some(Sign::Positive)) => Rail::Vertex {
                at_start: false,
                side,
            },
            _ => Rail::Unresolved,
        });
    }
    // The start lies on the plane exactly, ahead of the axis.
    let start = rail.control(0).minus(origin);
    if trim::sign(&start.dot(&normal), dec)? != Sign::Zero
        || trim::sign(&start.dot(reference), dec)? != Sign::Positive
    {
        return Ok(Rail::Unresolved);
    }
    let leaving = sides[1];
    let arriving = if leaving == Sign::Positive {
        Sign::Negative
    } else {
        Sign::Positive
    };
    if !one_side(leaving, 1..degree + 1) || !one_side(arriving, count - 1 - degree..count - 1) {
        return Ok(Rail::Unresolved);
    }
    for first in (degree..count - 1 - degree).step_by(degree) {
        let span = first..first + degree + 1;
        if !one_side(sides[first], span.clone()) && !behind(span) {
            return Ok(Rail::Unresolved);
        }
    }
    Ok(Rail::Crosses {
        increasing: leaving == Sign::Positive,
    })
}

/// Generic events avoid interior tangencies. A shared spline endpoint is
/// accepted only when its two one-sided incidences prove a transverse crossing.
/// No two crossings of the cut lie within twice `resolution` of each other:
/// see [`apart`].
pub(crate) fn meridian(
    geometry: &mut Geometry,
    model: &Model,
    face: FaceId,
    interior_cut: bool,
    resolution: &Rational,
    dec: &mut Decider,
) -> Result<Meridian, Refusal> {
    meridian_with(
        geometry,
        model,
        face,
        interior_cut,
        true,
        Some(resolution),
        dec,
    )
}

/// How many cuts with crowding crossings are passed over for a clear one.
const CROWDS: usize = 8;

/// Whether every two crossings that follow each other along a cut are farther
/// apart than twice what a reader resolves. Two that are not would leave a
/// piece of the seam, or a gap in it, that a reader takes for a point: the
/// boundaries pass each other there too closely, as a hole does that ends a
/// hair under a rim. Such a cut is not written, and a reader that lays its own
/// seam lays it in that same place, where the file's surface begins, and reads
/// the face wrongly. Another direction clears the place. Twice, so that the
/// rounding of the two written vertices cannot bring them within the
/// resolution again.
fn apart(
    geometry: &Geometry,
    crossings: &[Crossing],
    round: bool,
    resolution: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let limit = Real::from(&(resolution * resolution) * &Rational::from_i64(4));
    let count = crossings.len();
    // The cut of a torus is a circle: its last crossing is followed by its first.
    let pairs = if round && count > 2 {
        count
    } else {
        count.saturating_sub(1)
    };
    for first in 0..pairs {
        let [a, b] =
            [first, (first + 1) % count].map(|i| geometry.store.position(crossings[i].point));
        if trim::sign(&(&a.minus(&b).norm_squared() - &limit), dec)? != Sign::Positive {
            return Ok(false);
        }
    }
    Ok(true)
}

/// With `exterior` false, the first meridian that crosses the face is
/// returned: a probe through a partial torus face, not a chart cut.
fn meridian_with(
    geometry: &mut Geometry,
    model: &Model,
    face: FaceId,
    interior_cut: bool,
    exterior: bool,
    resolution: Option<&Rational>,
    dec: &mut Decider,
) -> Result<Meridian, Refusal> {
    let mut major = None;
    let mut elliptic = false;
    let (origin, axis, reference) = match geometry.store.surface(model.face(face).surface) {
        Surface::Cylinder(s) => (s.origin.clone(), s.axis.clone(), s.ref_dir.clone()),
        Surface::Sphere(s) => (s.center.clone(), s.axis.clone(), s.ref_dir.clone()),
        Surface::Cone(s) => (s.apex.clone(), s.axis.clone(), s.ref_dir.clone()),
        Surface::Torus(s) => {
            major = Some(s.major.clone());
            (s.center.clone(), s.axis.clone(), s.ref_dir.clone())
        }
        Surface::TorusSheet(s) => {
            major = Some(s.major.clone());
            (s.center.clone(), s.axis.clone(), s.ref_dir.clone())
        }
        Surface::EllipticCylinder(s) => {
            elliptic = true;
            (s.origin.clone(), s.axis.clone(), s.major_dir.clone())
        }
        _ => unreachable!("meridian on a non-periodic carrier"),
    };
    let (stored, plain) = (axis.clone(), reference.clone());
    let units = [number::unit(&axis), number::unit(&reference)];
    // A cutting plane needs directions of no given length. Where a unit one is
    // not rational and the stored one is, two roots less stand in every
    // coefficient of the plane and of where a boundary crosses it.
    let rational = |v: &Vector3| v.rational_components().is_some();
    let as_stored = rational(&axis) && rational(&reference) && !units.iter().all(rational);
    let up = units[0].clone();
    let [axis, reference] = if as_stored { [axis, reference] } else { units };
    let across = axis.cross(&reference);
    let boundaries = geometry.boundaries(model, face, dec)?;
    let attempts = boundaries.len().saturating_add(1).saturating_mul(128);
    // Chart cuts try rotations leaning away from the reference before their
    // reciprocals, so an earlier face keeps its chart cut. Interior probes
    // interleave both families without changing the candidate set.
    let leaning = attempts.saturating_add(4);
    let mut fallback = None;
    // The first cut whose crossings crowd, and how many such there were.
    let mut crowded: Option<Meridian> = None;
    let mut crowds = 0;
    for attempt in 0..leaning.saturating_add(attempts) {
        // A probe needs near-reference rays before exhausting exterior directions.
        let attempt = if !exterior && attempt >= 4 {
            let serial = attempt - 4;
            if serial.is_multiple_of(2) {
                leaning + serial / 2
            } else {
                4 + serial / 2
            }
        } else {
            attempt
        };
        if attempt == 4
            && let Some(meridian) = fallback.take()
        {
            return Ok(meridian);
        }
        // An ellipse starts its parameter on its major axis, so only the
        // reference direction and its opposite can carry the seam.
        if elliptic && attempt > 1 {
            match fallback.take() {
                Some(meridian) => return Ok(meridian),
                None => break,
            }
        }
        dec.check_deadline()?;
        // Prefer an exterior chart cut before splitting a contractible trim.
        // The antipodal ray shares the first plane/intersection cache and
        // keeps ordinary partial walls and caps as one face.
        let reference = match attempt {
            0 => reference.clone(),
            1 => reference.scaled(&(-Real::one())),
            2 => across.clone(),
            3 => across.scaled(&(-Real::one())),
            _ if attempt >= leaning => {
                // `(1 - t^2, 2 t)` at `t = 1 / m`, scaled by `m^2`.
                let serial = attempt - leaning;
                let m = (serial / 2 + 2) as i64;
                let turn = Real::from_i64(if serial % 2 == 0 { 2 * m } else { -2 * m });
                reference
                    .scaled(&Real::from_i64(m * m - 1))
                    .plus(&across.scaled(&turn))
            }
            _ => {
                let serial = attempt - 1;
                let magnitude = serial.div_ceil(2) as i64;
                let t = Real::from_i64(if serial % 2 == 0 {
                    -magnitude
                } else {
                    magnitude
                });
                reference
                    .scaled(&(Real::one() - &t * &t))
                    .plus(&across.scaled(&(&Real::from_i64(2) * &t)))
            }
        };
        let normal = axis.cross(&reference);
        let plane = geometry.plane(origin.clone(), normal, axis.clone(), dec)?;
        let mut crossings = Vec::new();
        let mut seen = BTreeSet::new();
        let mut endpoints = std::collections::BTreeMap::<_, Vec<RailEndpoint>>::new();
        let mut regular = true;
        // A boundary line along the seam keeps its face on one side of it.
        let mut aligned = Vec::new();
        let mut aligned_points = Vec::new();
        let mut aligned_edges = BTreeSet::new();
        if elliptic {
            for boundary in boundaries.iter() {
                let CurveSurface::Contained =
                    geometry.intersections(boundary.curve, plane, dec)?.as_ref()
                else {
                    continue;
                };
                let Curve::Line(line) = geometry.store.curve(boundary.curve).clone() else {
                    regular = false;
                    break;
                };
                if trim::sign(&line.origin.minus(&origin).dot(&reference), dec)? != Sign::Positive {
                    // The seam's other half-plane: the chart's far side.
                    aligned_edges.insert(boundary.edge);
                    continue;
                }
                let along = trim::sign(&line.dir.dot(&axis), dec)?;
                let source = model.edge(boundary.edge);
                let (Some(start), Some(end)) = (source.start, source.end) else {
                    regular = false;
                    break;
                };
                // The boundary keeps its face on the left, which in the
                // chart is the lower u side of an upward line.
                let side = if (along == Sign::Positive) == boundary.forward {
                    crate::wire::Side::High
                } else {
                    crate::wire::Side::Low
                };
                aligned.push((start, side));
                aligned.push((end, side));
                aligned_points.extend(boundary.from.into_iter().chain(boundary.to));
                aligned_edges.insert(boundary.edge);
            }
        }
        for boundary in boundaries.iter() {
            if aligned_edges.contains(&boundary.edge) {
                continue;
            }
            if major.is_some()
                && let Curve::BSpline(rail) = geometry.store.curve(boundary.curve)
                && matches!(
                    rail_event(rail, &origin, &stored, &reference, dec)?,
                    Rail::Clear
                )
            {
                continue;
            }
            if let Curve::BSpline(rail) = geometry.store.curve(boundary.curve).clone()
                && major.is_none()
            {
                let exact = match attempt {
                    0 => plain.clone(),
                    1 => plain.scaled(&(-Real::one())),
                    _ => reference.clone(),
                };
                match rail_event(&rail, &origin, &stored, &exact, dec)? {
                    Rail::Clear => {}
                    Rail::Vertex { at_start, side } => {
                        let source = model.edge(boundary.edge);
                        let vertex = if at_start == (source.sense == catallax_topology::Sense::Same)
                        {
                            source.start
                        } else {
                            source.end
                        };
                        let Some(vertex) = vertex else {
                            regular = false;
                            break;
                        };
                        let point = model.vertex(vertex).point;
                        let index = if at_start {
                            0
                        } else {
                            rail.control_count() - 1
                        };
                        if !exact_zero(
                            &geometry
                                .store
                                .position(point)
                                .minus(rail.control(index))
                                .norm_squared(),
                            dec,
                        )? {
                            regular = false;
                            break;
                        }
                        endpoints.entry(vertex).or_default().push(RailEndpoint {
                            edge: boundary.edge,
                            forward: boundary.forward,
                            at_start,
                            side,
                        });
                    }
                    // Only a frame from `frames::band_walls` or a quarter turn
                    // of it can clear a rail, so a further search cannot help.
                    Rail::Unresolved if attempt > 3 => {
                        return Err(Refusal::new(
                            "step.unsupported-geometry",
                            "a band's rail has no clear chart cut on its wall",
                        ));
                    }
                    Rail::Unresolved => regular = false,
                    Rail::Crosses { increasing } => {
                        let start = rail.control(0).clone();
                        let radial = start.minus(&origin);
                        crossings.push(Crossing {
                            edge: boundary.edge,
                            point: geometry.point(start),
                            height: radial.dot(&up),
                            offset: Real::zero(),
                            enters: increasing == boundary.forward,
                        });
                    }
                }
                if !regular {
                    break;
                }
                continue;
            }
            let intersections = geometry.intersections(boundary.curve, plane, dec)?;
            match intersections.as_ref() {
                CurveSurface::Disjoint => {}
                CurveSurface::Contained => {
                    regular = false;
                    break;
                }
                CurveSurface::Meets(hits) => {
                    for hit in hits {
                        let location = geometry.on_arc(boundary, hit.point, dec)?;
                        if location == Location::Outside {
                            continue;
                        }
                        let radial = geometry.store.position(hit.point).minus(&origin);
                        if trim::sign(&radial.dot(&reference), dec)? != Sign::Positive {
                            continue;
                        }
                        // An arc that ends on an aligned line leaves the seam
                        // with the face.
                        if location == Location::Boundary {
                            let mut touches = false;
                            for &point in &aligned_points {
                                if geometry.same_point(point, hit.point, dec)? {
                                    touches = true;
                                    break;
                                }
                            }
                            if touches {
                                continue;
                            }
                        }
                        if location == Location::Boundary || hit.contact != Contact::Crossing {
                            regular = false;
                            break;
                        }
                        if !seen.insert((boundary.edge, hit.point)) {
                            regular = false;
                            break;
                        }
                        let tangent = geometry.tangent(boundary.curve, hit.point, dec)?;
                        let direction = trim::sign(&axis.dot(&radial.cross(&tangent)), dec)?;
                        if direction == Sign::Zero {
                            regular = false;
                            break;
                        }
                        let offset = major.as_ref().map_or_else(Real::zero, |major| {
                            &radial.dot(&number::unit(&reference)) - major
                        });
                        crossings.push(Crossing {
                            edge: boundary.edge,
                            point: hit.point,
                            height: radial.dot(&up),
                            offset,
                            enters: (direction == Sign::Positive) == boundary.forward,
                        });
                    }
                }
            }
            if !regular {
                break;
            }
        }
        for (vertex, ends) in endpoints {
            if ends.len() != 2 || ends[0].side == ends[1].side {
                regular = false;
                break;
            }
            let leaves = ends[0].at_start == ends[0].forward;
            if leaves == (ends[1].at_start == ends[1].forward) {
                regular = false;
                break;
            }
            let outgoing = if leaves { &ends[0] } else { &ends[1] };
            let point = model.vertex(vertex).point;
            let radial = geometry.store.position(point).minus(&origin);
            let offset = major.as_ref().map_or_else(Real::zero, |major| {
                &radial.dot(&number::unit(&reference)) - major
            });
            crossings.push(Crossing {
                edge: outgoing.edge,
                point,
                height: radial.dot(&up),
                offset,
                enters: outgoing.side == Sign::Positive,
            });
        }
        if !regular {
            continue;
        }
        let torus = major.is_some();
        trim::try_sort(&mut crossings, |a, b| order(a, b, torus, dec))?;
        for pair in crossings.windows(2) {
            if order(&pair[0], &pair[1], torus, dec)? == std::cmp::Ordering::Equal {
                regular = false;
                break;
            }
        }
        if regular {
            if interior_cut && crossings.is_empty() {
                continue;
            }
            // A seam that is a boundary has no cut to pair with it.
            if !aligned.is_empty() && !crossings.is_empty() {
                continue;
            }
            let crowd = match resolution {
                Some(resolution) => !apart(geometry, &crossings, torus, resolution, dec)?,
                None => false,
            };
            let meridian = Meridian {
                reference: match attempt {
                    0..=3 if as_stored => number::unit(&reference),
                    _ => reference,
                },
                crossings,
                aligned,
            };
            // A cut whose crossings crowd waits for a clear one in another
            // direction. A near place shuts out one direction, so a few more
            // are enough to look at; a face smaller than a reader resolves
            // has no clear cut at all and keeps its first, as it always did.
            if crowd {
                crowded.get_or_insert(meridian);
                crowds += 1;
                if crowds == CROWDS {
                    break;
                }
                continue;
            }
            if !exterior {
                if !meridian.crossings.is_empty() {
                    return Ok(meridian);
                }
                continue;
            }
            if meridian.crossings.is_empty() || attempt >= 4 {
                return Ok(meridian);
            }
            if fallback.is_none() {
                fallback = Some(meridian);
            }
        }
    }
    match fallback.or(crowded) {
        Some(meridian) => Ok(meridian),
        None => Err(number::budget(
            "no transverse periodic meridian certificate",
        )),
    }
}

/// Whether every edge of a face is a whole circle with no vertex.
fn whole_circles(geometry: &Geometry, model: &Model, face: FaceId) -> bool {
    model.face(face).loops.iter().all(|lp| {
        let catallax_topology::Loop::Coedges(coedges) = model.loop_(*lp) else {
            return false;
        };
        coedges.iter().all(|coedge| {
            let edge = model.edge(model.coedge(*coedge).edge);
            edge.start.is_none() && matches!(geometry.store.curve(edge.curve), Curve::Circle(_))
        })
    })
}

/// The written toroidal chart puts its v seam on the outer equator. Accept a
/// torus face only when that whole circle is outside the face: no boundary arc
/// meets it, and the meridian's crossings alternate from entering to exiting
/// in tube-angle order, so the meridian arc through the equator is exterior.
/// A disjoint connected circle with one exterior point is exterior throughout.
pub(crate) fn torus_seam_outside(
    geometry: &mut Geometry,
    model: &Model,
    face: FaceId,
    meridian: &Meridian,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    // An outer torus sheet has the same written chart and v seam.
    let (center, axis, major, ref_dir) = match geometry.store.surface(model.face(face).surface) {
        Surface::Torus(s) => (&s.center, &s.axis, &s.major, &s.ref_dir),
        Surface::TorusSheet(s) => (&s.center, &s.axis, &s.major, &s.ref_dir),
        _ => unreachable!("torus seam check on another carrier"),
    };
    let (center, axis, major, ref_dir) =
        (center.clone(), axis.clone(), major.clone(), ref_dir.clone());
    // An exterior chart cut misses a partial face; probe its tube angles
    // through the face instead.
    let probe;
    let meridian = if meridian.crossings.is_empty() {
        // Where whole tube circles alone bound the face, no meridian crosses
        // a boundary, and the equator runs into the face from them.
        if whole_circles(geometry, model, face) {
            return Ok(false);
        }
        probe = meridian_with(geometry, model, face, false, false, None, dec)?;
        &probe
    } else {
        meridian
    };
    if meridian.crossings.is_empty() || !meridian.crossings.len().is_multiple_of(2) {
        return Ok(false);
    }
    // The first crossing may enter on the outer equator itself: a convex
    // plane/cylinder round is trimmed by its wall contact there. Its face then
    // starts at tube angle zero and never reaches the seam's other side.
    let mut on_seam = false;
    for (index, crossing) in meridian.crossings.iter().enumerate() {
        if crossing.enters != index.is_multiple_of(2) {
            return Ok(false);
        }
        if trim::sign(&crossing.height, dec)? == Sign::Zero
            && trim::sign(&crossing.offset, dec)? != Sign::Negative
        {
            if index != 0 || trim::sign(&crossing.offset, dec)? == Sign::Zero {
                return Ok(false);
            }
            on_seam = true;
        }
    }
    let axis = number::unit(&axis);
    let major_sq = major.square();
    let outer = |geometry: &Geometry, point: PointId, dec: &mut Decider| {
        let radial = geometry.store.position(point).minus(&center);
        let height = radial.dot(&axis);
        let distance = &(&radial.dot(&radial) - &(&height * &height)) - &major_sq;
        Ok::<_, Refusal>(trim::sign(&distance, dec)? != Sign::Negative)
    };
    let reference = number::unit(&ref_dir);
    let equator = geometry.plane(center.clone(), axis.clone(), reference, dec)?;
    for boundary in geometry.boundaries(model, face, dec)?.iter() {
        match geometry
            .intersections(boundary.curve, equator, dec)?
            .as_ref()
        {
            CurveSurface::Disjoint => {}
            CurveSurface::Contained => {
                // A contained trim curve is one of the two equator circles.
                let point = match boundary.from {
                    Some(point) => point,
                    None => {
                        let origin = geometry
                            .store
                            .curve(boundary.curve)
                            .parameter_origin(&geometry.store);
                        geometry.point(origin)
                    }
                };
                if !on_seam && outer(geometry, point, dec)? {
                    return Ok(false);
                }
            }
            CurveSurface::Meets(hits) => {
                for hit in hits {
                    // With the face above a seam trim, other trims may only
                    // end on the seam, arriving from above it.
                    let location = geometry.on_arc(boundary, hit.point, dec)?;
                    if location == Location::Outside || !outer(geometry, hit.point, dec)? {
                        continue;
                    }
                    if !(on_seam && location == Location::Boundary) {
                        return Ok(false);
                    }
                    let inside = catallax_intersect::arc_point(
                        &geometry.store,
                        boundary.curve,
                        boundary.from,
                        boundary.to,
                        dec,
                    )?
                    .value;
                    if trim::sign(&inside.minus(&center).dot(&axis), dec)? != Sign::Positive {
                        return Ok(false);
                    }
                }
            }
        }
    }
    Ok(true)
}

/// A cone's written chart has no regular parameters at its apex. A face is
/// charted only when the apex is proved outside it: no boundary arc passes
/// through the apex, and the meridian's crossings alternate from entering to
/// exiting in height order, so the generator leaves the face again before it
/// returns to the apex from either side. A bounded face holds no generator
/// beyond its last crossing.
pub(crate) fn apex_outside(
    geometry: &mut Geometry,
    model: &Model,
    face: FaceId,
    meridian: &Meridian,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Surface::Cone(cone) = geometry.store.surface(model.face(face).surface) else {
        unreachable!("apex check on another carrier");
    };
    let apex = geometry.point(cone.apex.clone());
    for boundary in geometry.boundaries(model, face, dec)?.iter() {
        match catallax_intersect::on_curve(&geometry.store, boundary.curve, apex, dec) {
            catallax_numbers::Outcome::Proven(_) => {}
            catallax_numbers::Outcome::ProvenCoincident(_) => {
                if geometry.on_arc(boundary, apex, dec)? != Location::Outside {
                    return Ok(false);
                }
            }
            catallax_numbers::Outcome::NotExact(n) => return Err(Refusal::from(n)),
            catallax_numbers::Outcome::Refused(r) => return Err(r),
        }
    }
    let crossings = &meridian.crossings;
    Ok(crossings.len().is_multiple_of(2)
        && crossings
            .iter()
            .enumerate()
            .all(|(index, crossing)| crossing.enters == index.is_multiple_of(2)))
}

/// Order crossings along the meridian. A torus meridian is a tube circle, so
/// its crossings are ordered by the tube angle in `[0, 2pi)`, starting on the
/// outer equator; other carriers order by height along the axis.
fn order(
    a: &Crossing,
    b: &Crossing,
    torus: bool,
    dec: &mut Decider,
) -> Result<std::cmp::Ordering, Refusal> {
    let ordering = |sign| match sign {
        Sign::Negative => std::cmp::Ordering::Less,
        Sign::Zero => std::cmp::Ordering::Equal,
        Sign::Positive => std::cmp::Ordering::Greater,
    };
    if !torus {
        return Ok(ordering(trim::sign(&(&a.height - &b.height), dec)?));
    }
    let mut half = |crossing: &Crossing| -> Result<u8, Refusal> {
        Ok(match trim::sign(&crossing.height, dec)? {
            Sign::Positive => 1,
            Sign::Negative => 3,
            Sign::Zero if trim::sign(&crossing.offset, dec)? == Sign::Negative => 2,
            Sign::Zero => 0,
        })
    };
    let (first, second) = (half(a)?, half(b)?);
    if first != second || first % 2 == 0 {
        return Ok(first.cmp(&second));
    }
    // Within one open half circle the earlier angle turns positively to the later.
    let turn = &(&a.offset * &b.height) - &(&a.height * &b.offset);
    Ok(ordering(trim::sign(&turn, dec)?).reverse())
}

pub(crate) struct Plan {
    pub faces: std::collections::BTreeMap<FaceId, crate::wire::ChartFace>,
    pub surfaces: BTreeSet<catallax_shapes::SurfaceId>,
    pub curves: BTreeSet<catallax_shapes::CurveId>,
    pub uses: std::collections::BTreeMap<EdgeId, Vec<(FaceId, catallax_topology::CoedgeId)>>,
    pub written_vertices:
        std::collections::BTreeMap<catallax_topology::VertexId, crate::number::Point>,
    pub added_edges: usize,
    pub added_vertices: usize,
    /// Unblended and nonspherical scenes retain their existing pcurve bytes.
    pub coaxial_circles: bool,
}

impl Plan {
    pub fn new(
        model: &Model,
        faces: std::collections::BTreeMap<FaceId, crate::wire::ChartFace>,
        added_edges: usize,
        added_vertices: usize,
    ) -> Self {
        let mut surfaces = BTreeSet::new();
        let mut curves = BTreeSet::new();
        let mut uses = std::collections::BTreeMap::<EdgeId, Vec<_>>::new();
        for &face in faces.keys() {
            surfaces.insert(model.face(face).surface);
            for loop_id in &model.face(face).loops {
                let catallax_topology::Loop::Coedges(coedges) = model.loop_(*loop_id) else {
                    unreachable!()
                };
                for &coedge in coedges {
                    let edge = model.coedge(coedge).edge;
                    curves.insert(model.edge(edge).curve);
                    uses.entry(edge).or_default().push((face, coedge));
                }
            }
        }
        Self {
            faces,
            surfaces,
            curves,
            uses,
            added_edges,
            added_vertices,
            written_vertices: Default::default(),
            coaxial_circles: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn non_bezier_control_windows_do_not_certify_a_clear_meridian() {
        let mut dec = Decider::default();
        let fraction = |n, d| Real::from(Rational::from_ratio(n, d).unwrap());
        let spline = BSplineCurve::new(
            2,
            vec![
                0.into(),
                0.into(),
                0.into(),
                Rational::from_ratio(1, 3).unwrap(),
                Rational::from_ratio(2, 3).unwrap(),
                1.into(),
                1.into(),
                1.into(),
            ],
            vec![
                Point3::new(2.into(), 1.into(), 0.into()),
                Point3::new(2.into(), 1.into(), 0.into()),
                Point3::new(fraction(-1, 10), fraction(1, 10), 0.into()),
                Point3::new(fraction(-1, 10), fraction(-8, 5), 0.into()),
                Point3::new(fraction(-1, 10), (-2).into(), 0.into()),
            ],
            vec![Real::one(); 5],
            &mut dec,
        )
        .unwrap();
        let origin = Point3::origin();
        let axis = Vector3::new(0.into(), 0.into(), 1.into());
        let reference = Vector3::new(1.into(), 0.into(), 0.into());
        assert!(matches!(
            rail_event(&spline, &origin, &axis, &reference, &mut dec).unwrap(),
            Rail::Unresolved
        ));
        let mut geometry = Geometry::new(&Model::new(), true);
        let curve = geometry.store.add_curve(Curve::BSpline(spline));
        let plane = geometry
            .plane(origin, axis.cross(&reference), axis, &mut dec)
            .unwrap();
        let hits = geometry.intersections(curve, plane, &mut dec).unwrap();
        let CurveSurface::Meets(hits) = hits.as_ref() else {
            panic!("the exact fallback must find the crossing");
        };
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].contact, Contact::Crossing);
        let point = geometry.store.position(hits[0].point);
        assert!(exact_zero(&(&point.x - &fraction(13, 80)), &mut dec).unwrap());
        assert!(exact_zero(&point.y, &mut dec).unwrap());
    }
}
