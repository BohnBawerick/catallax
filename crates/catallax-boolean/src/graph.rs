//! Boundary intersections trimmed to both operands, with canonical exact
//! points and curves. Temporary carrier cuts are removed from the answer.

use crate::geometry::{
    canonical_point, coincident, curve_coincidence_origin, on_arc, refusal, undecided,
};
use crate::points::curve_sample;
use crate::region::{Location, RegionCache};
use crate::stages::{IntersectionGraph, SectionEdge};
use catallax_intersect::{
    Component, CurveSurface, Cyclic, SurfacePair, curve_is_closed, cyclic_order,
    intersect_curve_surface, intersect_curve_surface_with_line_parameter, intersect_surfaces,
    on_curve, order_on_curve, same_curve,
};
use catallax_numbers::{
    Answer, Answered, Ball, Decider, Fact, FactKind, Interval, MarkLog, Outcome, Refusal,
    StrictOrder,
};
use catallax_shapes::{
    Curve, CurveId, GeomKey, Meet, MeetOf, PointDef, PointId, Position, SurfaceId,
};
use catallax_topology::{BodyId, BodyKind, EdgeId, FaceId, Loop, Model, VertexId};
use std::collections::{BTreeMap, BTreeSet};

pub(crate) fn sort_points(
    model: &Model,
    curve: CurveId,
    points: &mut [PointId],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if points.len() < 2 {
        return Ok(());
    }
    let open = !curve_is_closed(model.geom(), curve, dec)?;
    let anchor = points[0];
    for i in 1..points.len() {
        let mut j = i;
        while j > 0 {
            let before = if open {
                match order_on_curve(model.geom(), curve, points[j], points[j - 1], dec) {
                    Outcome::Proven(StrictOrder::Less) => true,
                    Outcome::Proven(StrictOrder::Greater) => false,
                    Outcome::ProvenCoincident(_) => {
                        return Err(refusal(
                            "boolean.imprint-ambiguous",
                            "canonical curve cuts were not distinct",
                        ));
                    }
                    Outcome::NotExact(n) => {
                        return Err(undecided("boolean.imprint-ambiguous", n));
                    }
                    Outcome::Refused(e) => return Err(e),
                }
            } else if j == 1 {
                false
            } else {
                match cyclic_order(model.geom(), curve, [anchor, points[j], points[j - 1]], dec) {
                    Outcome::Proven(Cyclic::Forward) => true,
                    Outcome::Proven(Cyclic::Backward) => false,
                    Outcome::ProvenCoincident(_) => {
                        return Err(refusal(
                            "boolean.imprint-ambiguous",
                            "cyclic cuts were not distinct",
                        ));
                    }
                    Outcome::NotExact(n) => {
                        return Err(undecided("boolean.imprint-ambiguous", n));
                    }
                    Outcome::Refused(e) => return Err(e),
                }
            };
            if !before {
                break;
            }
            points.swap(j, j - 1);
            j -= 1;
        }
    }
    Ok(())
}

/// A face's edges once each.
fn face_edges(model: &Model, face: FaceId) -> Vec<EdgeId> {
    let mut result = Vec::new();
    for &l in &model.face(face).loops {
        if let Loop::Coedges(cs) = model.loop_(l) {
            for &c in cs {
                let edge = model.coedge(c).edge;
                if !result.contains(&edge) {
                    result.push(edge);
                }
            }
        }
    }
    result
}

// Single embedded charts make an open component's endpoint set intrinsic.
// These are non-identity proofs only, never curve-disjointness proofs.
#[derive(Clone)]
struct SectionEnds {
    carriers: CarrierBoxes,
    boxes: BTreeMap<CurveId, Option<std::sync::Arc<[[Ball; 3]; 2]>>>,
    #[cfg(feature = "work-span")]
    span: catallax_numbers::work_span::Instance,
}

impl SectionEnds {
    fn new() -> Self {
        Self {
            boxes: BTreeMap::new(),
            carriers: BTreeMap::new(),
            #[cfg(feature = "work-span")]
            span: catallax_numbers::work_span::Instance::new(),
        }
    }

    fn differ(&mut self, model: &Model, a: CurveId, b: CurveId, dec: &mut Decider) -> bool {
        let (Curve::PatchSection(x), Curve::PatchSection(y)) =
            (model.geom().curve(a), model.geom().curve(b))
        else {
            return false;
        };
        if x.is_closed()
            || y.is_closed()
            || x.charts().len() != 1
            || y.charts().len() != 1
            || model.geom().curve(a).same_definition(model.geom().curve(b))
        {
            return false;
        }
        let bits = dec.policy().max_precision_bits.min(128);
        if bits == 0 {
            return false;
        }
        for (curve, branch) in [(a, x), (b, y)] {
            #[cfg(feature = "work-span")]
            catallax_numbers::work_span::read_at(
                "section endpoint bounds cache",
                self.span.id(),
                u64::from(curve.index()),
            );
            if let std::collections::btree_map::Entry::Vacant(entry) = self.boxes.entry(curve) {
                let enclose = |dec: &mut Decider| -> Result<_, Refusal> {
                    let ends = branch.endpoints();
                    let mut point = |p: &catallax_shapes::Point3| -> Result<[Ball; 3], Refusal> {
                        Ok([
                            dec.enclose_budgeted_at(&p.x, bits)?,
                            dec.enclose_budgeted_at(&p.y, bits)?,
                            dec.enclose_budgeted_at(&p.z, bits)?,
                        ])
                    };
                    Ok([point(&ends[0])?, point(&ends[1])?])
                };
                // An unavailable optional bound keeps the ordinary exact query.
                entry.insert(enclose(dec).ok().map(std::sync::Arc::new));
                #[cfg(feature = "work-span")]
                catallax_numbers::work_span::write_at(
                    "section endpoint bounds cache",
                    self.span.id(),
                    u64::from(curve.index()),
                );
            }
        }
        let (Some(a), Some(b)) = (&self.boxes[&a], &self.boxes[&b]) else {
            return false;
        };
        (0..3).any(|axis| {
            a.iter().any(|point| {
                b.iter().all(|other| {
                    point[axis].hi() < other[axis].lo() || point[axis].lo() > other[axis].hi()
                })
            })
        })
    }
}

fn add_curve(
    model: &mut Model,
    pool: &mut Vec<CurveId>,
    ends: &mut SectionEnds,
    curve: CurveId,
    dec: &mut Decider,
) -> Result<usize, Refusal> {
    // The first equal carrier ends the search; workers compare against later
    // carriers ahead. Merging a carrier into the shared pool is an ordered
    // append.
    #[cfg(feature = "work-span")]
    let _append = catallax_numbers::work_span::append();
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::search("carrier merge");
    let bounds = *ends
        .carriers
        .entry(curve)
        .or_insert_with(|| crate::carrier_bounds::enclosure(model.geom(), curve));
    let mut ahead = catallax_numbers::run_ahead!(dec, pool.len());
    for (index, &other) in pool.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        // Carriers whose boxes are apart are different curves. The boxes
        // are hardware intervals and cost no work.
        if let (Some(a), Some(b)) = (&bounds, ends.carriers[&other])
            && (0..3).any(|axis| a[axis].hi() < b[axis].lo() || b[axis].hi() < a[axis].lo())
        {
            continue;
        }
        if ends.differ(model, curve, other, dec) {
            continue;
        }
        ahead.at(index, || {
            let (model, pool) = (model.clone(), pool.clone());
            move |index: usize, dec: &mut Decider| {
                let _ = same_curve(model.geom(), curve, pool[index], dec);
            }
        });
        if let Some(origin) = curve_coincidence_origin(same_curve(model.geom(), curve, other, dec))?
        {
            model.geom_mut().record_fact(Fact {
                kind: FactKind::Coincident,
                a: GeomKey::Curve(curve),
                b: GeomKey::Curve(other),
                at: None,
                origin,
            });
            return Ok(index);
        }
    }
    let index = pool.len();
    pool.push(curve);
    Ok(index)
}

/// Canonicalizes the hits of `curve` on every operand surface in query order.
/// Returns the raw hits, their marks and, for each surface whose whole meeting
/// with `curve` is now canonical, that meeting's canonical points.
fn carrier_hits(
    model: &mut Model,
    curve: CurveId,
    surfaces: &[SurfaceId],
    points: &mut Vec<PointId>,
    asked: Asked<'_>,
    trimmed: &mut crate::trim_bounds::TrimBounds,
    dec: &mut Decider,
) -> Result<(Vec<PointId>, MarkLog, Complete), Refusal> {
    let query = if trimmed.has_fitted_band() {
        intersect_curve_surface_with_line_parameter
    } else {
        intersect_curve_surface
    };
    let mut found = Vec::new();
    let mut marks = MarkLog::new();
    let mut complete = Complete::new();
    let enclosure = asked
        .exclusions
        .then(|| trimmed.carrier_box(model, curve))
        .flatten();
    let mut validated = false;
    for &surface in surfaces {
        if asked.apart.is_some_and(|apart| apart.contains(&surface)) {
            continue;
        }
        if validated
            && let Some(bounds) = &enclosure
            && crate::carrier_bounds::excludes(bounds, model.geom().surface(surface))
        {
            // A strict exclusion proves the complete meeting empty, including
            // all tangencies and isolated points. Retain its coverage proof.
            complete.insert(surface, Vec::new());
            continue;
        }
        if let Some(meeting) = crate::curve_pair::finite_surface_points(model, curve, surface, dec)?
        {
            validated = true;
            if let crate::curve_pair::FiniteSurfacePoints::Points(positions) = meeting {
                let mut canonical = Vec::new();
                for position in positions {
                    let point = model.geom_mut().add_point(PointDef::Meet(Meet {
                        of: MeetOf::CurveSurface(curve, surface),
                        position: Position::Closed(position),
                    }));
                    let kept =
                        canonical_point(model, points, point, dec, "boolean.imprint-ambiguous")?;
                    if !canonical.contains(&kept) {
                        canonical.push(kept);
                    }
                    found.push(point);
                }
                complete.insert(surface, canonical);
            }
            continue;
        }
        let answer = match query(model.geom_mut(), curve, surface, dec) {
            Ok(answer) => answer,
            Err(refusal) => {
                // A refused query on a bounded support is empty when the
                // complete carrier's box misses the complete support's box.
                if matches!(
                    refusal.code,
                    "intersect.unsupported-curve"
                        | "intersect.unsupported-pair"
                        | "intersect.traced-pair-required"
                        | "intersect.parametric-surface"
                ) && let Some(bounds) = trimmed.carrier_box(model, curve)
                    && trimmed.carrier_misses_support(model, curve, &bounds, surface, dec)
                {
                    complete.insert(surface, Vec::new());
                    continue;
                }
                // A carrier on a patch of an embedded wall meets another
                // patch of that wall only along their shared rows.
                // A section of one face of a swept sheet meets the next face
                // only on the ruling they share, where a tangent join leaves
                // the general solvers without a contact proof.
                let fallback = match refusal.code {
                    "intersect.parametric-surface" => {
                        match trimmed.walls.meetings(model, curve, surface, dec)? {
                            Some(meeting) => Some(meeting),
                            None => {
                                crate::curve_pair::translation_points(model, curve, surface, dec)?
                            }
                        }
                    }
                    "shapes.rational-patch-unproven" => {
                        crate::curve_pair::translation_points(model, curve, surface, dec)?
                    }
                    // A spline carrier against an analytic support that the
                    // intersector has no form for: its spans go straight
                    // into the support's equation.
                    "intersect.parametric-curve" => {
                        crate::curve_pair::spline_implicit_points(model, curve, surface, dec)?
                    }
                    _ => None,
                };
                if let Some(meeting) = fallback {
                    if let crate::curve_pair::FiniteSurfacePoints::Points(positions) = meeting {
                        let mut canonical = Vec::new();
                        for position in positions {
                            let point = model.geom_mut().add_point(PointDef::Meet(Meet {
                                of: MeetOf::CurveSurface(curve, surface),
                                position: Position::Closed(position),
                            }));
                            let kept = canonical_point(
                                model,
                                points,
                                point,
                                dec,
                                "boolean.imprint-ambiguous",
                            )?;
                            if !canonical.contains(&kept) {
                                canonical.push(kept);
                            }
                            found.push(point);
                        }
                        complete.insert(surface, canonical);
                    }
                    continue;
                }
                return Err(named_curve(model, curve, surface, refusal));
            }
        };
        // Keep the first ordinary query's validation/refusal path unchanged.
        validated |= !matches!(
            model.geom().surface(surface),
            catallax_shapes::Surface::TorusSheet(_)
        );
        if !matches!(answer.value, CurveSurface::Contained) {
            complete.insert(surface, Vec::new());
        }
        if let CurveSurface::Meets(hits) = answer.value {
            let all: Vec<PointId> = hits.iter().map(|hit| hit.point).collect();
            for hit in hits {
                if !model.geom().facts().holds(
                    FactKind::Incident,
                    GeomKey::Point(hit.point),
                    GeomKey::Curve(curve),
                ) {
                    return Err(refusal(
                        "boolean.imprint-ambiguous",
                        "intersection branch membership lacks an incidence proof",
                    ));
                }
                let known =
                    known_meeting(model, (curve, surface, &all), hit.point, points, asked, dec)?;
                let canonical = match known {
                    Some(known) => {
                        crate::geometry::record_same_point(model, known, hit.point);
                        known
                    }
                    None => {
                        canonical_point(model, points, hit.point, dec, "boolean.imprint-ambiguous")?
                    }
                };
                // The solver kept its own point's parameter on a spline. The
                // point that stands for it has the same one.
                if canonical != hit.point {
                    let geom = model.geom();
                    let [met, kept] = [hit.point, canonical].map(|point| geom.position(point));
                    if let Curve::BSpline(spline) = geom.curve(curve)
                        && let Some(at) = spline.kept_parameter(&met, dec)?
                    {
                        spline.keep_unique_point(&kept, &at, dec);
                    }
                    catallax_intersect::share_wall_place(
                        geom,
                        (curve, surface),
                        [&met, &kept],
                        dec,
                    )?;
                    // It is the same point, so it lies on what the found one does.
                    for on in [GeomKey::Curve(curve), GeomKey::Surface(surface)] {
                        model.geom_mut().record_fact(Fact {
                            kind: FactKind::Incident,
                            a: GeomKey::Point(canonical),
                            b: on,
                            at: None,
                            origin: catallax_numbers::FactOrigin::Construction(
                                "boolean.same-point",
                            ),
                        });
                    }
                }
                complete.get_mut(&surface).unwrap().push(canonical);
                found.push(hit.point);
            }
        }
        marks.extend(&answer.marks);
    }
    Ok((found, marks, complete))
}

/// The known point that is the meeting `point` of a carrier and a surface, where
/// that is not a rational point. `all` is every meeting of the two.
///
/// A known point recorded on this carrier and surface is one of `all`. This
/// point, recorded on an earlier carrier and on a surface that one was asked
/// about, is one of the meetings found there. Either way it is the one it is not
/// proved apart from. Their coordinates can be roots of different polynomials,
/// whose equality costs far more than this.
fn known_meeting(
    model: &Model,
    (curve, surface, all): (CurveId, SurfaceId, &[PointId]),
    point: PointId,
    points: &[PointId],
    asked: Asked<'_>,
    dec: &mut Decider,
) -> Result<Option<PointId>, Refusal> {
    let geom = model.geom();
    if geom.position(point).as_rational().is_some() {
        return Ok(None);
    }
    let apart = |a: &[Interval; 3], b: &[Interval; 3]| {
        (0..3).any(|k| a[k].hi() < b[k].lo() || b[k].hi() < a[k].lo())
    };
    let hardware = |id: PointId| {
        let at = geom.position(id);
        [at.x.approx(), at.y.approx(), at.z.approx()]
    };
    let place = hardware(point);
    // Hardware boxes tell most points apart. Only the rest take narrow ones.
    let differ = |a: PointId, b: PointId, dec: &mut Decider| -> Result<bool, Refusal> {
        if apart(&hardware(a), &hardware(b)) {
            return Ok(true);
        }
        let (p, q) = (geom.position(a), geom.position(b));
        if p.x.same_definition(&q.x) && p.y.same_definition(&q.y) && p.z.same_definition(&q.z) {
            return Ok(false);
        }
        let (a, b) = (enclosed(geom, a, dec)?, enclosed(geom, b, dec)?);
        Ok((0..3).any(|k| a[k].hi() < b[k].lo() || b[k].hi() < a[k].lo()))
    };
    let mut supports = None;
    for &known in points {
        if known == point || apart(&place, &hardware(known)) {
            continue;
        }
        let on = |key: GeomKey| {
            geom.facts()
                .holds(FactKind::Incident, GeomKey::Point(known), key)
        };
        if !on(GeomKey::Surface(surface)) {
            continue;
        }
        if !on(GeomKey::Curve(curve)) {
            if supports.is_none() {
                supports = Some(sole_supports(model, curve, dec)?);
            }
            let both = supports.as_ref().expect("just set");
            if !both
                .iter()
                .any(|pair| pair.iter().all(|&side| on(GeomKey::Surface(side))))
            {
                continue;
            }
        }
        let mut only = true;
        for &other in all {
            only = only && (other == point || differ(known, other, dec)?);
        }
        if only {
            return Ok(Some(known));
        }
    }
    let on = |key: GeomKey| {
        geom.facts()
            .holds(FactKind::Incident, GeomKey::Point(point), key)
    };
    for (&carrier, meetings) in asked.pool.iter().zip(asked.complete) {
        let near = |known: &PointId| !apart(&place, &hardware(*known));
        if carrier == curve || !meetings.values().flatten().any(near) {
            continue;
        }
        if !on(GeomKey::Curve(carrier))
            && !sole_supports(model, carrier, dec)?
                .iter()
                .any(|pair| pair.iter().all(|&side| on(GeomKey::Surface(side))))
        {
            continue;
        }
        for (&surface, known) in meetings {
            let close: Vec<PointId> = known.iter().copied().filter(near).collect();
            if close.is_empty() || !on(GeomKey::Surface(surface)) {
                continue;
            }
            let mut held = Vec::new();
            if let [known] = close[..] {
                held.push(known);
            } else {
                for known in close {
                    if !differ(point, known, dec)? {
                        held.push(known);
                    }
                }
            }
            if let [known] = held[..] {
                return Ok(Some(known));
            }
        }
    }
    Ok(None)
}

/// What a pass brings to one carrier's questions.
#[derive(Clone, Copy, Default)]
struct Asked<'a> {
    /// Whether bounds of the complete carrier may prove a question empty.
    exclusions: bool,
    /// The carriers asked before about every surface, with what each met.
    pool: &'a [CurveId],
    complete: &'a [Complete],
    /// The supports no face of which comes near this carrier's own places.
    apart: Option<&'a BTreeSet<SurfaceId>>,
}

/// A narrow box of a point, for telling meetings apart.
fn enclosed(
    geom: &catallax_shapes::GeomStore,
    point: PointId,
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    let bits = 96.min(dec.policy().max_precision_bits);
    let at = geom.position(point);
    Ok([
        dec.enclose_budgeted_at(&at.x, bits)?,
        dec.enclose_budgeted_at(&at.y, bits)?,
        dec.enclose_budgeted_at(&at.z, bits)?,
    ])
}

/// The surfaces a curve is recorded on, each once.
fn recorded_supports(model: &Model, curve: CurveId) -> Vec<SurfaceId> {
    let mut on: Vec<SurfaceId> = model
        .geom()
        .facts()
        .facts_about(GeomKey::Curve(curve))
        .into_iter()
        .filter_map(|fact| match (fact.kind, fact.a, fact.b) {
            (FactKind::Incident, GeomKey::Curve(c), GeomKey::Surface(s)) if c == curve => Some(s),
            _ => None,
        })
        .collect();
    on.sort_unstable();
    on.dedup();
    on
}

/// Whether two planes are proved to cross, so that they meet in one line. A
/// curve in a flat face that two bodies share is recorded on a plane of each,
/// and those two are one plane.
fn planes_cross(
    a: &catallax_shapes::Plane,
    b: &catallax_shapes::Plane,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let across = a.normal.cross(&b.normal);
    let across = [&across.x, &across.y, &across.z];
    if across.iter().any(|size| !size.approx().contains_zero()) {
        return Ok(true);
    }
    let bits = 96.min(dec.policy().max_precision_bits);
    for size in across {
        let crosses = match size.rational_ref() {
            Some(size) => !size.is_zero(),
            None => !dec.enclose_budgeted_at(size, bits)?.contains_zero(),
        };
        if crosses {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Pairs of surfaces whose complete meeting is this one curve: two planes that
/// cross in a line, a plane and a quadric in a circle or an ellipse, and a plane
/// and a spline wall in a complete section.
fn sole_supports(
    model: &Model,
    curve: CurveId,
    dec: &mut Decider,
) -> Result<Vec<[SurfaceId; 2]>, Refusal> {
    use catallax_shapes::{SplineSupport, Surface};
    let geom = model.geom();
    let kind = match geom.curve(curve) {
        Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_) => geom.curve(curve),
        Curve::BSpline(_) if catallax_intersect::is_bezier_extrusion_section(geom, curve, dec)? => {
            geom.curve(curve)
        }
        _ => return Ok(Vec::new()),
    };
    let on = recorded_supports(model, curve);
    let mut pairs = Vec::new();
    for &plane in &on {
        let Surface::Plane(first) = geom.surface(plane) else {
            continue;
        };
        for &other in &on {
            let sole = match (kind, geom.surface(other)) {
                (Curve::Line(_), Surface::Plane(second)) => {
                    plane < other && planes_cross(first, second, dec)?
                }
                (
                    Curve::Circle(_) | Curve::Ellipse(_),
                    Surface::Cylinder(_)
                    | Surface::EllipticCylinder(_)
                    | Surface::Cone(_)
                    | Surface::Sphere(_),
                )
                | (Curve::BSpline(_), Surface::BSpline(SplineSupport::BezierExtrusion(_))) => true,
                _ => false,
            };
            if sole {
                pairs.push([plane, other]);
            }
        }
    }
    Ok(pairs)
}

/// A refused surface pair, named by the two support kinds it needs.
fn named_pair(model: &Model, a: SurfaceId, b: SurfaceId, mut refusal: Refusal) -> Refusal {
    let [a, b] = [a, b].map(|surface| model.geom().surface(surface));
    // Analytic refusals already name their pair. Spline pairs did not.
    if !matches!(a, catallax_shapes::Surface::BSpline(_))
        && !matches!(b, catallax_shapes::Surface::BSpline(_))
    {
        return refusal;
    }
    refusal.detail = format!(
        "{} with {}: {}",
        crate::trim_bounds::surface_name(a),
        crate::trim_bounds::surface_name(b),
        refusal.detail
    );
    refusal
}

/// A refused curve query on a spline support, named by the two kinds.
fn named_curve(model: &Model, curve: CurveId, surface: SurfaceId, mut refusal: Refusal) -> Refusal {
    let surface = model.geom().surface(surface);
    if !matches!(surface, catallax_shapes::Surface::BSpline(_)) {
        return refusal;
    }
    let curve = match model.geom().curve(curve) {
        catallax_shapes::Curve::Line(_) => "line",
        catallax_shapes::Curve::Circle(_) => "circle",
        catallax_shapes::Curve::Ellipse(_) => "ellipse",
        catallax_shapes::Curve::Intersection(_) => "traced section curve",
        catallax_shapes::Curve::BSpline(_) => "spline curve",
        catallax_shapes::Curve::PatchSection(_) => "section of a spline wall",
        catallax_shapes::Curve::PatchPair(_) => "meeting of two spline walls",
        _ => "curve",
    };
    refusal.detail = format!(
        "{curve} with {}: {}",
        crate::trim_bounds::surface_name(surface),
        refusal.detail
    );
    refusal
}

/// Each surface whose whole meeting with a carrier is canonical, with the
/// canonical points of that meeting.
type Complete = BTreeMap<SurfaceId, Vec<PointId>>;

type SectionWindow = [Option<[catallax_numbers::Interval; 3]>; 2];

fn in_window(model: &Model, point: PointId, window: &SectionWindow) -> bool {
    if window.iter().all(Option::is_none) {
        return true;
    }
    let point = model.geom().position(point);
    window
        .iter()
        .flatten()
        .all(|bounds| !crate::carrier_bounds::excludes_point(bounds, &point))
}

/// Borrowed graph state shared by every carrier's pieces.
struct Context<'a> {
    first: &'a [FaceId],
    second: &'a [FaceId],
    multiway: bool,
    mandatory: &'a BTreeSet<PointId>,
    point_faces: &'a BTreeMap<PointId, SharedFaces>,
    window: SectionWindow,
    /// Where each carrier can hold a piece.
    places: &'a BTreeMap<CurveId, Place>,
    /// Whether the faces of each operand close up, with no free edge.
    solids: bool,
}

/// The section pieces of `curve` between consecutive sorted `cuts`.
fn carrier_pieces(
    model: &mut Model,
    curve: CurveId,
    cuts: &[PointId],
    closed: bool,
    context: &Context<'_>,
    regions: &mut RegionCache,
    dec: &mut Decider,
) -> Result<Vec<SectionEdge>, Refusal> {
    let arcs = if !closed {
        cuts.windows(2)
            .map(|w| (Some(w[0]), Some(w[1])))
            .collect::<Vec<_>>()
    } else if cuts.is_empty() {
        vec![(None, None)]
    } else {
        (0..cuts.len())
            .map(|i| (Some(cuts[i]), Some(cuts[(i + 1) % cuts.len()])))
            .collect()
    };
    let mut pieces: Vec<SectionEdge> = Vec::new();
    for (start, end) in arcs {
        let sample = curve_sample(model, curve, start, end, dec)?;
        if !in_window(model, sample, &context.window)
            || context.places[&curve]
                .reach
                .misses(&point_box(&model.geom().position(sample)))
        {
            continue;
        }
        let Some((faces_of_first, faces_of_second)) = shared_faces(
            model,
            context.first,
            context.second,
            context.multiway,
            sample,
            regions,
            dec,
        )?
        else {
            continue;
        };
        if context.solids && inside_overlap(model, &faces_of_first, &faces_of_second) {
            continue;
        }
        let faces = [faces_of_first.as_slice(), faces_of_second.as_slice()];
        if !context.places[&curve].holds(model, sample, faces, dec)? {
            continue;
        }
        let edge = SectionEdge {
            curve,
            start,
            end,
            faces_of_first,
            faces_of_second,
        };
        if let Some(last) = pieces.last_mut()
            && last.end == edge.start
            && same_faces(last, &edge)
            && edge.start.is_some_and(|p| {
                !context.mandatory.contains(&p)
                    && context.point_faces.get(&p).is_some_and(|(first, second)| {
                        first == &edge.faces_of_first && second == &edge.faces_of_second
                    })
            })
        {
            last.end = edge.end;
            continue;
        }
        pieces.push(edge);
    }
    if closed && pieces.len() > 1 {
        let n = pieces.len();
        if pieces[n - 1].end == pieces[0].start
            && same_faces(&pieces[n - 1], &pieces[0])
            && pieces[0].start.is_some_and(|p| {
                !context.mandatory.contains(&p)
                    && context.point_faces.get(&p).is_some_and(|(first, second)| {
                        first == &pieces[0].faces_of_first && second == &pieces[0].faces_of_second
                    })
            })
        {
            let last = pieces.pop().expect("nonempty sections");
            pieces[0].start = last.start;
        }
    }
    if closed
        && pieces.len() == 1
        && pieces[0].start == pieces[0].end
        && pieces[0].start.is_some_and(|p| {
            !context.mandatory.contains(&p)
                && context.point_faces.get(&p).is_some_and(|(first, second)| {
                    first == &pieces[0].faces_of_first && second == &pieces[0].faces_of_second
                })
        })
    {
        pieces[0].start = None;
        pieces[0].end = None;
    }
    Ok(pieces)
}

/// Whether a place in both solids is strictly inside two coincident faces. No
/// edge of either solid and no crossing of their faces passes there: a carrier
/// that does only extends one from elsewhere. An edge of a solid has a face on
/// each side, so a place that only one face holds is inside that face. A
/// sheet's free edge has one face too, so sheets are not asked.
fn inside_overlap(model: &Model, first: &[FaceId], second: &[FaceId]) -> bool {
    let (&[a], &[b]) = (first, second) else {
        return false;
    };
    let surface = |face: FaceId| GeomKey::Surface(model.face(face).surface);
    surface(a) == surface(b)
        || model
            .geom()
            .facts()
            .holds(FactKind::Coincident, surface(a), surface(b))
}

/// The edges that only one stretch of one face bounds. A solid has none.
fn free_edges(model: &Model, faces: &[FaceId]) -> Vec<EdgeId> {
    let mut uses: BTreeMap<EdgeId, usize> = BTreeMap::new();
    for &face in faces {
        for &lp in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(lp) {
                for &coedge in coedges {
                    *uses.entry(model.coedge(coedge).edge).or_default() += 1;
                }
            }
        }
    }
    uses.into_iter()
        .filter_map(|(edge, count)| (count == 1).then_some(edge))
        .collect()
}

/// Discovery order of the complete curve/surface pass, recovered after
/// skipping inactive carriers. The skipped carriers are queried only when
/// their hits could come first.
#[derive(Clone, Default)]
struct Order {
    /// The active carrier whose hits first found each point; seeds are 0.
    finder: BTreeMap<PointId, usize>,
    /// Skipped carriers that cross each point before its finder.
    crossers: BTreeMap<PointId, BTreeSet<usize>>,
    /// Position in the pruned discovery order.
    index: BTreeMap<PointId, usize>,
    /// Hits of each queried skipped carrier, in query order.
    hits: BTreeMap<usize, Vec<PointId>>,
    /// Whether complete-carrier bounds may prove support queries empty.
    carrier_exclusions: bool,
    /// Boxes that settle a refused support query, as in the complete pass.
    trimmed: crate::trim_bounds::TrimBounds,
}

impl Order {
    /// The complete pass's discovery key of `point`: its carrier and position.
    fn key(
        &mut self,
        model: &mut Model,
        pool: &[CurveId],
        surfaces: &[SurfaceId],
        point: PointId,
        dec: &mut Decider,
    ) -> Result<(usize, usize), Refusal> {
        for skipped in self.crossers.get(&point).cloned().unwrap_or_default() {
            if let std::collections::btree_map::Entry::Vacant(entry) = self.hits.entry(skipped) {
                let (found, ..) = carrier_hits(
                    model,
                    pool[skipped],
                    surfaces,
                    &mut Vec::new(),
                    Asked {
                        exclusions: self.carrier_exclusions,
                        ..Asked::default()
                    },
                    &mut self.trimmed,
                    dec,
                )?;
                entry.insert(found);
            }
            for (rank, &hit) in self.hits[&skipped].iter().enumerate() {
                let mut known = vec![point];
                if canonical_point(model, &mut known, hit, dec, "boolean.imprint-ambiguous")?
                    == point
                {
                    return Ok((skipped, rank));
                }
            }
        }
        let finder = self.finder.get(&point).copied().unwrap_or(usize::MAX);
        Ok((finder, self.index[&point]))
    }

    /// The position in sorted `cuts` of the cut the complete pass finds first.
    fn first(
        &mut self,
        model: &mut Model,
        pool: &[CurveId],
        surfaces: &[SurfaceId],
        cuts: &[PointId],
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        let mut candidates: Vec<_> = (0..cuts.len())
            .filter_map(|i| Some((*self.crossers.get(&cuts[i])?.first()?, i)))
            .collect();
        if candidates.is_empty() {
            return Ok(0);
        }
        candidates.sort_unstable();
        let mut best = (usize::MAX, usize::MAX);
        let mut start = 0;
        for (i, &cut) in cuts.iter().enumerate() {
            if !self.crossers.contains_key(&cut) {
                let key = (
                    self.finder.get(&cut).copied().unwrap_or(usize::MAX),
                    self.index[&cut],
                );
                if key < best {
                    (best, start) = (key, i);
                }
            }
        }
        // A skipped carrier's hit comes first only from an earlier carrier.
        for (lower, i) in candidates {
            if lower > best.0 {
                break;
            }
            let key = self.key(model, pool, surfaces, cuts[i], dec)?;
            if key < best {
                (best, start) = (key, i);
            }
        }
        Ok(start)
    }
}

/// Short support names used in named refusals.
pub(crate) fn surface_kind(model: &Model, surface: SurfaceId) -> &'static str {
    match model.geom().surface(surface) {
        catallax_shapes::Surface::Plane(_) => "plane",
        catallax_shapes::Surface::Cylinder(_) => "cylinder",
        catallax_shapes::Surface::Cone(_) => "cone",
        catallax_shapes::Surface::Sphere(_) => "sphere",
        catallax_shapes::Surface::Torus(_) => "torus",
        catallax_shapes::Surface::TorusSheet(_) => "torus-sheet",
        catallax_shapes::Surface::EllipticCylinder(_) => "elliptic-cylinder",
        catallax_shapes::Surface::BSpline(_) => "fitted spline",
        _ => "surface",
    }
}

// A face whose boundary includes a spline edge needs the fitted boundary's
// chart to decide point membership. An exhausted exact check there is named
// by the two kinds instead of the generic allowance refusal.
fn spline_bounded(model: &Model, face: FaceId) -> bool {
    face_edges(model, face).into_iter().any(|edge| {
        matches!(
            model.geom().curve(model.edge(edge).curve),
            catallax_shapes::Curve::BSpline(_)
        )
    })
}

fn membership_refusal(model: &Model, face: FaceId, refusal: Refusal) -> Refusal {
    if refusal.code == "numbers.operation-budget" && spline_bounded(model, face) {
        return Refusal::new(
            "intersect.parametric-surface",
            format!(
                "{} face with fitted spline boundary: point incidence needs a certified boundary chart",
                surface_kind(model, model.face(face).surface)
            ),
        );
    }
    refusal
}

pub(crate) fn containing_faces(
    model: &mut Model,
    faces: &[FaceId],
    point: PointId,
    regions: &mut RegionCache,
    dec: &mut Decider,
) -> Result<Vec<FaceId>, Refusal> {
    let mut result = Vec::new();
    let position = model.geom().position(point);
    for &face in faces {
        // A point that a face's box or control net leaves out is not on it.
        // Both are hardware intervals and cost no work.
        let missed = match &regions.filters {
            Some(filters) => filters.excludes(model, face, &position),
            None => crate::carrier_bounds::point_misses_patch(
                model.geom().surface(model.face(face).surface),
                &position,
            ),
        };
        if missed {
            continue;
        }
        let on = crate::geometry::on_surface(
            model,
            model.face(face).surface,
            point,
            dec,
            "boolean.imprint-ambiguous",
        )
        .map_err(|refusal| membership_refusal(model, face, refusal))?;
        let contained = on
            && regions
                .locate(model, face, point, dec)
                .map_err(|refusal| membership_refusal(model, face, refusal))?
                != Location::Outside;
        if contained {
            result.push(face);
        }
    }
    Ok(result)
}

type HardwareBox = [catallax_numbers::Interval; 3];
pub(crate) type CarrierBoxes = BTreeMap<CurveId, Option<HardwareBox>>;

// Input faces never change during a graph pass. Workers can share their
// hardware filters, but not boxes of carriers their model copies append.
enum Filter {
    /// A box around a plane, cone or cylinder face.
    Box(Option<HardwareBox>),
    Patch(crate::carrier_bounds::Net),
    Atlas(Vec<crate::carrier_bounds::Net>),
    Unknown,
}

pub(crate) struct FaceFilters(BTreeMap<FaceId, std::sync::OnceLock<Filter>>);

pub(crate) fn boxes_apart(a: &HardwareBox, b: &HardwareBox) -> bool {
    (0..3).any(|axis| a[axis].hi() < b[axis].lo() || b[axis].hi() < a[axis].lo())
}

/// Where a carrier can hold a section piece. A piece lies in both faces of a
/// pair that gave the carrier, so it lies in one of these boxes: for two faces
/// that cross, what their own boxes share, and for the edges of coincident
/// faces, the edge's box. `None` is a pair with no box. A cut outside them all
/// divides no piece, and a face that meets none of them cuts none.
#[derive(Clone)]
struct Reach(Option<Vec<HardwareBox>>);

impl Default for Reach {
    fn default() -> Self {
        Self(Some(Vec::new()))
    }
}

impl Reach {
    fn add(&mut self, next: Option<HardwareBox>) {
        match (&mut self.0, next) {
            (Some(boxes), Some(next)) => boxes.push(next),
            (boxes, _) => *boxes = None,
        }
    }

    fn join(&mut self, other: &Self) {
        match (&mut self.0, &other.0) {
            (Some(boxes), Some(more)) => boxes.extend(more.iter().copied()),
            (boxes, _) => *boxes = None,
        }
    }

    /// Whether every place of the carrier that matters is outside a box.
    fn misses(&self, bounds: &HardwareBox) -> bool {
        self.0
            .as_ref()
            .is_some_and(|boxes| boxes.iter().all(|reach| boxes_apart(reach, bounds)))
    }

    /// Whether a box lies in one of the places whole, or one has no box.
    fn encloses(&self, bounds: &HardwareBox) -> bool {
        self.0.as_ref().is_none_or(|boxes| {
            boxes.iter().any(|reach| {
                (0..3).all(|k| reach[k].lo() <= bounds[k].lo() && bounds[k].hi() <= reach[k].hi())
            })
        })
    }

    fn misses_reach(&self, other: &Self) -> bool {
        other
            .0
            .as_ref()
            .is_some_and(|boxes| boxes.iter().all(|bounds| self.misses(bounds)))
    }
}

/// What gave a carrier: edges of coincident faces, and pairs of faces that
/// cross there.
#[derive(Clone, Default)]
struct Source {
    edges: Vec<EdgeId>,
    crossing: BTreeSet<(FaceId, FaceId)>,
}

/// Where one carrier can hold a section piece, and what put it there.
#[derive(Clone)]
struct Place {
    reach: Reach,
    source: Source,
}

impl Place {
    /// Whether a sample that lies in both operands shows a section piece.
    ///
    /// Crossings outside the reach are never looked for, so an arc between two
    /// known cuts may run over them. A piece ends at known cuts, so such an arc
    /// holds none. But its sample can land on a crossing, where it lies in both
    /// operands and yet on no piece. A piece lies in both faces of a pair that
    /// crosses in the carrier, or on an edge that gave the carrier, and there
    /// every cut is known. A crossing nobody looked for lies on neither.
    fn holds(
        &self,
        model: &Model,
        sample: PointId,
        faces: [&[FaceId]; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let on = |face: FaceId| faces.iter().any(|faces| faces.contains(&face));
        if self.source.crossing.iter().any(|&(a, b)| on(a) && on(b))
            || self
                .reach
                .encloses(&point_box(&model.geom().position(sample)))
        {
            return Ok(true);
        }
        for &edge in &self.source.edges {
            let beside = model
                .coedges_of_edge(edge)
                .into_iter()
                .filter_map(|coedge| model.owner_of_coedge(coedge).map(|(_, face)| face))
                .all(on);
            if !beside {
                continue;
            }
            let (from, to) = crate::geometry::natural_ends(model, edge);
            let curve = model.edge(edge).curve;
            if on_arc(
                model,
                curve,
                from,
                to,
                sample,
                dec,
                "boolean.imprint-ambiguous",
            )? {
                return Ok(true);
            }
        }
        Ok(false)
    }
}

/// Whether a cylinder face is one strip between two circular rims and two
/// straight sides. A circle square to the axis then meets it along a rim, along
/// one arc from side to side, or nowhere.
fn is_strip(model: &Model, face: FaceId) -> bool {
    let face = model.face(face);
    let (catallax_shapes::Surface::Cylinder(_), [only]) =
        (model.geom().surface(face.surface), face.loops.as_slice())
    else {
        return false;
    };
    let Loop::Coedges(coedges) = model.loop_(*only) else {
        return false;
    };
    let round: Vec<bool> = coedges
        .iter()
        .filter_map(|coedge| {
            match model
                .geom()
                .curve(model.edge(model.coedge(*coedge).edge).curve)
            {
                Curve::Circle(_) => Some(true),
                Curve::Line(_) => Some(false),
                _ => None,
            }
        })
        .collect();
    coedges.len() == 4
        && (round == [true, false, true, false] || round == [false, true, false, true])
}

/// Whether an edge runs over the whole of its finite curve, by its ends' own
/// definitions.
fn spans_curve(model: &Model, edge: EdgeId) -> bool {
    let Curve::BSpline(curve) = model.geom().curve(model.edge(edge).curve) else {
        return false;
    };
    let (Some(from), Some(to)) = crate::geometry::natural_ends(model, edge) else {
        return false;
    };
    from != to
        && [(from, 0), (to, curve.control_count() - 1)]
            .into_iter()
            .all(|(end, index)| {
                let (at, control) = (model.geom().position(end), curve.control(index));
                at.x.same_definition(&control.x)
                    && at.y.same_definition(&control.y)
                    && at.z.same_definition(&control.z)
            })
}

/// A box around an edge's own stretch of its curve.
pub(crate) fn edge_box(model: &Model, edge: EdgeId) -> Option<HardwareBox> {
    catallax_numbers::uncounted_memo(|| {
        conic_arc_box(model, edge).or_else(|| crate::carrier_bounds::edge_enclosure(model, edge))
    })
}

/// A box around a face, where one is known.
pub(crate) fn face_bounds(model: &Model, face: FaceId) -> Option<HardwareBox> {
    FaceFilters(BTreeMap::from([(face, std::sync::OnceLock::new())])).bounds(model, face)
}

impl FaceFilters {
    pub(crate) fn of<'a>(faces: impl IntoIterator<Item = &'a FaceId>) -> std::sync::Arc<Self> {
        std::sync::Arc::new(Self(
            faces
                .into_iter()
                .map(|&face| (face, std::sync::OnceLock::new()))
                .collect(),
        ))
    }

    fn get(&self, model: &Model, face: FaceId) -> &Filter {
        self.0[&face].get_or_init(|| {
            let surface = model.geom().surface(model.face(face).surface);
            match surface {
                // Reading a line endpoint at an isolated meet constructs a
                // coordinate ball. Which thread fills the box must not count.
                catallax_shapes::Surface::Plane(_) => {
                    Filter::Box(catallax_numbers::uncounted_memo(|| plane_box(model, face)))
                }
                catallax_shapes::Surface::Cone(_) | catallax_shapes::Surface::Cylinder(_) => {
                    Filter::Box(catallax_numbers::uncounted_memo(|| ruled_box(model, face)))
                }
                _ => match crate::carrier_bounds::Net::of(surface) {
                    Some(net) => Filter::Patch(net),
                    None => crate::carrier_bounds::Net::of_atlas(surface)
                        .map_or(Filter::Unknown, Filter::Atlas),
                },
            }
        })
    }

    fn net(&self, model: &Model, face: FaceId) -> Option<&crate::carrier_bounds::Net> {
        if !matches!(
            model.geom().surface(model.face(face).surface),
            catallax_shapes::Surface::BSpline(_)
        ) {
            return None;
        }
        match self.get(model, face) {
            Filter::Patch(net) => Some(net),
            _ => None,
        }
    }

    /// A box around a face, where one is known.
    fn bounds(&self, model: &Model, face: FaceId) -> Option<HardwareBox> {
        match self.get(model, face) {
            Filter::Box(bounds) => *bounds,
            Filter::Patch(net) => net.bounds(),
            Filter::Atlas(nets) => {
                let mut whole: Option<HardwareBox> = None;
                for net in nets {
                    let next = net.bounds()?;
                    whole = Some(match whole {
                        None => next,
                        Some(old) => std::array::from_fn(|axis| old[axis].hull(&next[axis])),
                    });
                }
                whole
            }
            Filter::Unknown => None,
        }
    }

    /// Whether a face's box holds no point of the ray from `origin` along
    /// `direction`.
    pub(crate) fn misses_ray(
        &self,
        model: &Model,
        face: FaceId,
        origin: &catallax_shapes::Point3,
        direction: &catallax_shapes::Vector3,
    ) -> bool {
        self.bounds(model, face).is_some_and(|bounds| {
            misses_line(
                &bounds,
                &point_box(origin),
                &vector_box(direction),
                [0.0, f64::INFINITY],
            )
        })
    }

    pub(crate) fn excludes(
        &self,
        model: &Model,
        face: FaceId,
        position: &catallax_shapes::Point3,
    ) -> bool {
        match self.get(model, face) {
            Filter::Box(Some(bounds)) => crate::carrier_bounds::excludes_point(bounds, position),
            Filter::Patch(net) => net.misses_point(position),
            Filter::Atlas(nets) => nets.iter().all(|net| net.misses_point(position)),
            _ => false,
        }
    }
}

fn plane_box(model: &Model, face: FaceId) -> Option<HardwareBox> {
    let f = model.face(face);
    let mut bounds: Option<[catallax_numbers::Interval; 3]> = None;
    for &lp in &f.loops {
        let Loop::Coedges(coedges) = model.loop_(lp) else {
            return None;
        };
        for &coedge in coedges {
            let edge = model.coedge(coedge).edge;
            let next = edge_box(model, edge)?;
            bounds = Some(match bounds {
                None => next,
                Some(old) => std::array::from_fn(|axis| old[axis].hull(&next[axis])),
            });
        }
    }
    bounds
}

/// A box around a loop of edges.
pub(crate) fn loop_box(model: &Model, lp: catallax_topology::LoopId) -> Option<HardwareBox> {
    let Loop::Coedges(coedges) = model.loop_(lp) else {
        return None;
    };
    catallax_numbers::uncounted_memo(|| {
        let mut bounds: Option<HardwareBox> = None;
        for &coedge in coedges {
            let next = edge_box(model, model.coedge(coedge).edge)?;
            bounds = Some(match bounds {
                None => next,
                Some(old) => std::array::from_fn(|axis| old[axis].hull(&next[axis])),
            });
        }
        bounds
    })
}

/// A box around a cone or cylinder face.
///
/// Every point of the face lies on a ruling, and the part of that ruling in
/// the face ends on the boundary or, on a cone, at the apex. So the face lies
/// in the convex hull of its boundary and the apex, and in the box of that
/// hull. When the boundary's box misses a cone's axis, the face cannot reach
/// the apex: the boundary leaves out some direction about the axis, the ray
/// of the cone in that direction meets no boundary point, and the bounded
/// face can hold none of that unbounded ray, while it would hold some of it
/// near an apex it reached. The boundary alone then bounds the face.
fn ruled_box(model: &Model, face: FaceId) -> Option<HardwareBox> {
    let mut bounds: Option<HardwareBox> = None;
    let mut include = |next: HardwareBox| {
        bounds = Some(match bounds {
            None => next,
            Some(old) => std::array::from_fn(|axis| old[axis].hull(&next[axis])),
        });
    };
    for &lp in &model.face(face).loops {
        match model.loop_(lp) {
            Loop::Vertex(vertex) => {
                include(point_box(
                    &model.geom().position(model.vertex(*vertex).point),
                ));
            }
            Loop::Coedges(coedges) => {
                for &coedge in coedges {
                    let edge = model.coedge(coedge).edge;
                    include(edge_box(model, edge)?);
                }
            }
        }
    }
    let bounds = bounds?;
    let catallax_shapes::Surface::Cone(cone) = model.geom().surface(model.face(face).surface)
    else {
        return Some(bounds);
    };
    let apex = point_box(&cone.apex);
    if misses_line(&bounds, &apex, &vector_box(&cone.axis), WHOLE_LINE) {
        return Some(bounds);
    }
    Some(std::array::from_fn(|i| bounds[i].hull(&apex[i])))
}

fn point_box(p: &catallax_shapes::Point3) -> HardwareBox {
    [p.x.approx(), p.y.approx(), p.z.approx()]
}

fn vector_box(v: &catallax_shapes::Vector3) -> HardwareBox {
    [v.x.approx(), v.y.approx(), v.z.approx()]
}

/// Every parameter of a line.
const WHOLE_LINE: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];

/// Whether no point of the line through `origin` along `direction`, between
/// two parameters, lies in the box. A coordinate whose direction is not known to
/// be zero or apart from zero leaves the line's parameter unconstrained there.
fn misses_line(
    bounds: &HardwareBox,
    origin: &HardwareBox,
    direction: &HardwareBox,
    [mut lo, mut hi]: [f64; 2],
) -> bool {
    for i in 0..3 {
        if direction[i].lo() == 0.0 && direction[i].hi() == 0.0 {
            if bounds[i].hi() < origin[i].lo() || origin[i].hi() < bounds[i].lo() {
                return true;
            }
            continue;
        }
        if direction[i].contains_zero() {
            continue;
        }
        // The line's parameters at which this coordinate is inside the box.
        let span = (bounds[i] - origin[i]) / direction[i];
        if !span.is_finite() {
            continue;
        }
        lo = lo.max(span.lo());
        hi = hi.min(span.hi());
    }
    hi < lo
}

/// A box around a finite arc of a circle or of a plane section of a cone,
/// cylinder or sphere: a conic, through its ends and its natural tangents
/// there. A section's tangent is the cross product of its surfaces'
/// gradients, as for its natural direction.
fn conic_arc_box(model: &Model, edge: EdgeId) -> Option<HardwareBox> {
    use catallax_shapes::Surface;
    let (Some(from), Some(to)) = crate::geometry::natural_ends(model, edge) else {
        return None;
    };
    if from == to {
        return None;
    }
    let geom = model.geom();
    let (a, b) = (geom.position(from), geom.position(to));
    let (normal, ta, tb) = match geom.curve(model.edge(edge).curve) {
        Curve::Circle(circle) => {
            let tangent =
                |p: &catallax_shapes::Point3| circle.normal.cross(&p.minus(&circle.center));
            (&circle.normal, tangent(&a), tangent(&b))
        }
        Curve::Intersection(section) => {
            let [first, second] = section.surfaces.map(|s| geom.surface(s));
            let normal = match (first, second) {
                (Surface::Plane(plane), other) | (other, Surface::Plane(plane))
                    if matches!(
                        other,
                        Surface::Cone(_)
                            | Surface::Cylinder(_)
                            | Surface::EllipticCylinder(_)
                            | Surface::Sphere(_)
                    ) =>
                {
                    &plane.normal
                }
                _ => return None,
            };
            let tangent =
                |p: &catallax_shapes::Point3| Some(first.gradient(p)?.cross(&second.gradient(p)?));
            (normal, tangent(&a)?, tangent(&b)?)
        }
        _ => return None,
    };
    conic_triangle(
        point_box(&a),
        point_box(&b),
        vector_box(&ta),
        vector_box(&tb),
        vector_box(normal),
    )
}

/// A box around a conic arc from `a` to `b` with tangents `ta` and `tb`
/// along it, in a plane of normal `n`. A conic curves one way, and an arc
/// that turns less than half a turn lies in the triangle of its ends and the
/// meeting point of its end tangents.
///
/// A conic lies on one side of each tangent line, so the side of `b` from
/// `a`'s tangent gives the way the arc turns, and the tangents at the two
/// ends then turn that same way by less than half a turn. The products
/// `n.(ta x (b - a))`, `n.(ta x tb)` and `n.((b - a) x tb)` all share one
/// strict sign exactly then.
fn conic_triangle(
    a: HardwareBox,
    b: HardwareBox,
    ta: HardwareBox,
    tb: HardwareBox,
    n: HardwareBox,
) -> Option<HardwareBox> {
    let dot = |u: HardwareBox, v: HardwareBox| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let cross = |u: HardwareBox, v: HardwareBox| -> HardwareBox {
        [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
    };
    let chord: HardwareBox = std::array::from_fn(|i| b[i] - a[i]);
    let turns = [
        dot(n, cross(ta, chord)),
        dot(n, cross(ta, tb)),
        dot(n, cross(chord, tb)),
    ];
    if !(turns.iter().all(|s| s.lo() > 0.0) || turns.iter().all(|s| s.hi() < 0.0)) {
        return None;
    }
    // The tangents from a and b meet at a + s ta.
    let s = turns[2] / turns[1];
    let corner: HardwareBox = std::array::from_fn(|i| a[i] + ta[i] * s);
    let bounds: HardwareBox = std::array::from_fn(|i| a[i].hull(&b[i]).hull(&corner[i]));
    bounds.iter().all(Interval::is_finite).then_some(bounds)
}

type SharedFaces = (Vec<FaceId>, Vec<FaceId>);

// Every graph consumer requires membership on both operands. Exact exclusion
// from the smaller face set therefore settles the conjunction without testing
// the other set; incidence alone never discharges either finite trim test.
fn shared_faces(
    model: &mut Model,
    first: &[FaceId],
    second: &[FaceId],
    multiway: bool,
    point: PointId,
    regions: &mut RegionCache,
    dec: &mut Decider,
) -> Result<Option<SharedFaces>, Refusal> {
    if multiway {
        let faces = containing_faces(model, first, point, regions, dec)?;
        return Ok((faces.len() >= 2).then(|| (faces, Vec::new())));
    }
    let reversed = first.len() > second.len();
    let (smaller, larger) = if reversed {
        (second, first)
    } else {
        (first, second)
    };
    // A face set whose boxes all leave the point out holds it nowhere, and
    // that settles the conjunction before either set is searched. The boxes
    // are hardware intervals and cost no work.
    let position = model.geom().position(point);
    let filters = regions
        .filters
        .as_ref()
        .expect("section graph face filters");
    for faces in [smaller, larger] {
        if faces
            .iter()
            .all(|&face| filters.excludes(model, face, &position))
        {
            return Ok(None);
        }
    }
    let small_faces = containing_faces(model, smaller, point, regions, dec)?;
    if small_faces.is_empty() {
        return Ok(None);
    }
    let large_faces = containing_faces(model, larger, point, regions, dec)?;
    if large_faces.is_empty() {
        return Ok(None);
    }
    Ok(Some(if reversed {
        (large_faces, small_faces)
    } else {
        (small_faces, large_faces)
    }))
}

fn same_faces(a: &SectionEdge, b: &SectionEdge) -> bool {
    a.faces_of_first == b.faces_of_first && a.faces_of_second == b.faces_of_second
}

// A failed pruning probe must not change the carrier/point definitions chosen
// by the ordinary graph. The append-only model snapshot shares its history;
// all optional witnesses and support meetings stay private to this probe.
fn boundaries_apart(model: &Model, first: &[FaceId], second: &[FaceId], dec: &mut Decider) -> bool {
    #[cfg(feature = "work-span")]
    let _probe_region = catallax_numbers::work_span::region("boundary pruning probe");
    let mut probe = model.clone();
    let mut bounds = crate::bounds::FaceBounds::new(false);
    let mut pairs = BTreeMap::new();
    for &a in first {
        for &b in second {
            if bounds.excludes(&mut probe, a, b, dec) {
                continue;
            }
            let surfaces = (probe.face(a).surface, probe.face(b).surface);
            let disjoint = *pairs.entry(surfaces).or_insert_with(|| {
                intersect_surfaces(probe.geom_mut(), surfaces.0, surfaces.1, dec).is_ok_and(
                    |answer| {
                        answer.marks.is_empty() && matches!(answer.value, SurfacePair::Disjoint)
                    },
                )
            });
            if !disjoint {
                return false;
            }
        }
    }
    true
}

pub(crate) fn intersect(
    model: &mut Model,
    a: BodyId,
    b: BodyId,
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    section(model, a, b, true, true, dec)
}

struct Inputs<'a> {
    bodies: [BodyId; 2],
    first: &'a [FaceId],
    second: &'a [FaceId],
    arrangement_vertices: Option<Vec<VertexId>>,
    multiway: bool,
    clip: Option<[Ball; 3]>,
    carrier_exclusions: bool,
}

pub(crate) fn arrangement(
    model: &mut Model,
    source: BodyId,
    faces: &[FaceId],
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    let mut vertices = BTreeSet::new();
    for &face in faces {
        for lp in &model.face(face).loops {
            match model.loop_(*lp) {
                Loop::Vertex(vertex) => {
                    vertices.insert(*vertex);
                }
                Loop::Coedges(coedges) => {
                    for coedge in coedges {
                        let edge = model.edge(model.coedge(*coedge).edge);
                        vertices.extend([edge.start, edge.end].into_iter().flatten());
                    }
                }
            }
        }
    }
    let clip = crate::bounds::body_box(model, source, dec)?;
    section_inputs(
        model,
        Inputs {
            bodies: [source, source],
            first: faces,
            second: faces,
            arrangement_vertices: Some(vertices.into_iter().collect()),
            multiway: true,
            clip,
            carrier_exclusions: true,
        },
        true,
        dec,
    )
}

/// One directed arc of a tool curve between natural ends; `None` ends with
/// `None` mean the whole closed curve.
pub(crate) type ToolArc = (CurveId, Option<PointId>, Option<PointId>);

/// The section graph of tool curves lying on `body`'s boundary. Each arc is
/// cut where it crosses a face support that does not contain it, where it
/// meets another tool arc and at its own ends; every piece takes the faces
/// that contain it. A piece on no face, two arcs that overlap along a curve,
/// and an end inside one face that no other piece shares all refuse.
pub(crate) fn curve_arcs(
    model: &mut Model,
    body: BodyId,
    arcs: &[ToolArc],
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    const CODE: &str = "boolean.imprint-ambiguous";
    if !matches!(model.body(body).kind, BodyKind::Solid) {
        return Err(refusal("boolean.not-solid", "imprint target is not solid"));
    }
    let faces = model.faces_of_body(body);
    let mut trimmed = crate::trim_bounds::TrimBounds::for_faces(model, faces.iter());
    let mut points = Vec::new();
    for vertex in model.vertices_of_body(body) {
        canonical_point(model, &mut points, model.vertex(vertex).point, dec, CODE)?;
    }
    let surfaces: Vec<SurfaceId> = faces
        .iter()
        .map(|&face| model.face(face).surface)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut marks = MarkLog::new();
    let mut ends = Vec::with_capacity(arcs.len());
    for &(curve, start, end) in arcs {
        let mut canonical = |point: Option<PointId>, dec: &mut Decider| {
            point
                .map(|point| canonical_point(model, &mut points, point, dec, CODE))
                .transpose()
        };
        let start = canonical(start, dec)?;
        let end = canonical(end, dec)?;
        ends.push((curve, start, end));
    }
    let mut cuts: Vec<Vec<PointId>> = vec![Vec::new(); arcs.len()];
    for (index, &(curve, _, _)) in ends.iter().enumerate() {
        let (found, found_marks, _) = carrier_hits(
            model,
            curve,
            &surfaces,
            &mut points,
            Asked::default(),
            &mut trimmed,
            dec,
        )?;
        marks.extend(&found_marks);
        for point in found {
            cuts[index].push(canonical_point(model, &mut points, point, dec, CODE)?);
        }
    }
    for i in 0..ends.len() {
        for j in i + 1..ends.len() {
            let (a, b) = (ends[i].0, ends[j].0);
            match crate::curve_pair::meetings(model, a, b, dec)? {
                crate::curve_pair::Meetings::Points(found) => {
                    for point in found {
                        let point = canonical_point(model, &mut points, point, dec, CODE)?;
                        cuts[i].push(point);
                        cuts[j].push(point);
                    }
                }
                crate::curve_pair::Meetings::Coincident
                | crate::curve_pair::Meetings::Covered(_) => {
                    return Err(refusal(
                        "boolean.imprint-overlap",
                        "two tool curves share a carrier",
                    ));
                }
            }
        }
    }
    let mut regions = RegionCache::default();
    let mut edges = Vec::new();
    for (index, &(curve, start, end)) in ends.iter().enumerate() {
        let mut on = Vec::new();
        for &point in cuts[index].iter().chain(start.iter()).chain(end.iter()) {
            if on.contains(&point) {
                continue;
            }
            let inside = match (start, end) {
                (Some(from), Some(to)) if from != to => {
                    on_arc(model, curve, Some(from), Some(to), point, dec, CODE)?
                }
                _ => true,
            };
            if inside {
                on.push(point);
            }
        }
        // A closed curve sorts cyclically from its first point; put the start first.
        if let Some(from) = start
            && let Some(at) = on.iter().position(|&point| point == from)
        {
            on.swap(0, at);
        }
        sort_points(model, curve, &mut on, dec)?;
        let closed = curve_is_closed(model.geom(), curve, dec)?;
        let pieces: Vec<(Option<PointId>, Option<PointId>)> = match (start, end) {
            (Some(from), Some(to)) if from != to || !closed => {
                on.windows(2).map(|w| (Some(w[0]), Some(w[1]))).collect()
            }
            _ if on.is_empty() => vec![(None, None)],
            _ => (0..on.len())
                .map(|i| (Some(on[i]), Some(on[(i + 1) % on.len()])))
                .collect(),
        };
        for (from, to) in pieces {
            let sample = curve_sample(model, curve, from, to, dec)?;
            let holders = containing_faces(model, &faces, sample, &mut regions, dec)?;
            if holders.is_empty() {
                return Err(refusal(
                    "boolean.imprint-off-body",
                    "a tool curve leaves the target's boundary",
                ));
            }
            edges.push(SectionEdge {
                curve,
                start: from,
                end: to,
                faces_of_first: holders,
                faces_of_second: Vec::new(),
            });
        }
    }
    // An end that lies inside one face must continue as another piece.
    let mut uses: BTreeMap<PointId, usize> = BTreeMap::new();
    for edge in &edges {
        for point in [edge.start, edge.end].into_iter().flatten() {
            *uses.entry(point).or_default() += 1;
        }
    }
    for (point, count) in uses {
        if count == 1 && containing_faces(model, &faces, point, &mut regions, dec)?.len() < 2 {
            return Err(refusal(
                "boolean.imprint-open-end",
                "a tool curve ends inside a face without dividing it",
            ));
        }
    }
    Ok(Answer::with_marks(
        IntersectionGraph {
            a: body,
            b: body,
            outside: BTreeSet::new(),
            outside_edges: BTreeSet::new(),
            edges,
            points: Vec::new(),
            singular: BTreeSet::new(),
            marks: marks.clone(),
        },
        marks,
    ))
}

/// The section graph of a solid's boundary, or of the listed faces of it,
/// with the faces of a surface body. The sheet has no inside, so only face
/// pairs and their carriers decide where the two meet.
pub(crate) fn sheet_section(
    model: &mut Model,
    target: BodyId,
    sheet: BodyId,
    faces: Option<&[FaceId]>,
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    assert_ne!(target, sheet, "a sheet section needs two bodies");
    if model.body(target).kind != BodyKind::Solid {
        return Err(refusal("boolean.not-solid", "the target is not solid"));
    }
    if model.body(sheet).kind != BodyKind::Surface {
        return Err(refusal(
            "boolean.imprint-tool-kind",
            "a sheet section takes a surface body",
        ));
    }
    // Every face of the target takes part: a cut leaves a face where it
    // crosses a neighbouring face's support. Only the chosen faces keep
    // their cuts.
    let first = model.faces_of_body(target);
    let second = model.faces_of_body(sheet);
    let mut graph = section_inputs(
        model,
        Inputs {
            bodies: [target, sheet],
            first: &first,
            second: &second,
            arrangement_vertices: None,
            multiway: false,
            clip: None,
            carrier_exclusions: true,
        },
        true,
        dec,
    )
    .map_err(|mut refusal| {
        if refusal.code == "boolean.classify-ambiguous" {
            refusal.code = "boolean.imprint-ambiguous";
        }
        refusal
    })?;
    if let Some(chosen) = faces {
        let chosen: BTreeSet<FaceId> = chosen.iter().copied().collect();
        graph.value.edges.retain_mut(|edge| {
            edge.faces_of_first.retain(|face| chosen.contains(face));
            !edge.faces_of_first.is_empty()
        });
    }
    Ok(graph)
}

/// How the free edges of a sheet, those that bound one sheet face, meet a
/// solid. The section of a sheet ends a cut where it crosses a support of
/// the target; a free edge has no neighbouring sheet face whose support
/// would end a cut there, so a sheet is cut correctly only where its free
/// edges stay clear of the target. This finds where they do not.
#[derive(Default)]
pub(crate) struct FreeEdges {
    /// A free edge meets the target's closed material.
    pub(crate) meets_material: bool,
    /// Target faces whose interior a free edge crosses, ending a cut there.
    pub(crate) inside_faces: BTreeSet<FaceId>,
}

pub(crate) fn sheet_free_edges(
    model: &mut Model,
    target: BodyId,
    sheet: BodyId,
    dec: &mut Decider,
) -> Result<FreeEdges, Refusal> {
    const CODE: &str = "boolean.imprint-ambiguous";
    let free = free_edges(model, &model.faces_of_body(sheet));
    let mut found = FreeEdges::default();
    if free.is_empty() {
        return Ok(found);
    }
    let faces = model.faces_of_body(target);
    let mut trimmed = crate::trim_bounds::TrimBounds::for_faces(model, faces.iter());
    // An edge whose box is apart from the target's meets none of it.
    let bounds = trimmed.solid_box(model, &faces, dec);
    let surfaces: Vec<SurfaceId> = faces
        .iter()
        .map(|&face| model.face(face).surface)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut points = Vec::new();
    for vertex in model.vertices_of_body(target) {
        canonical_point(model, &mut points, model.vertex(vertex).point, dec, CODE)?;
    }
    let mut regions = RegionCache::default();
    for edge in free {
        dec.charge_work(1)?;
        if let Some(bounds) = &bounds
            && trimmed.edge_outside(model, edge, bounds, dec)
        {
            continue;
        }
        let curve = model.edge(edge).curve;
        let (start, end) = crate::geometry::natural_ends(model, edge);
        let start = start
            .map(|point| canonical_point(model, &mut points, point, dec, CODE))
            .transpose()?;
        let end = end
            .map(|point| canonical_point(model, &mut points, point, dec, CODE))
            .transpose()?;
        let (hits, _, _) = carrier_hits(
            model,
            curve,
            &surfaces,
            &mut points,
            Asked::default(),
            &mut trimmed,
            dec,
        )?;
        let mut touches = false;
        for hit in hits {
            let hit = canonical_point(model, &mut points, hit, dec, CODE)?;
            let on_edge = match (start, end) {
                (Some(from), Some(to)) if from != to => {
                    on_arc(model, curve, Some(from), Some(to), hit, dec, CODE)?
                }
                _ => true,
            };
            if !on_edge {
                continue;
            }
            let holders = containing_faces(model, &faces, hit, &mut regions, dec)?;
            if holders.is_empty() {
                continue;
            }
            touches = true;
            // A point on one face only is inside it; on an edge or vertex it
            // lies on two or more.
            if let [face] = holders.as_slice() {
                found.inside_faces.insert(*face);
            }
        }
        if touches {
            found.meets_material = true;
            continue;
        }
        // Clear of the boundary, the edge is wholly inside or outside, so any
        // of its points decides. A point the classifier cannot settle, as one
        // whose rays run along a ruling of a face, gives way to another.
        let middle = curve_sample(model, curve, start, end, dec)?;
        let mut undecided = None;
        for attempt in 0..3 {
            let sample = match attempt {
                0 => middle,
                1 => curve_sample(model, curve, start, Some(middle), dec)?,
                _ => curve_sample(model, curve, Some(middle), end, dec)?,
            };
            let position = model.geom().position(sample);
            match crate::containment::classify_point(model, target, &position, dec) {
                Outcome::Proven(crate::Containment::Outside) => {
                    undecided = None;
                    break;
                }
                Outcome::Proven(crate::Containment::Inside) | Outcome::ProvenCoincident(_) => {
                    found.meets_material = true;
                    undecided = None;
                    break;
                }
                Outcome::NotExact(n) => undecided = Some(crate::geometry::undecided(CODE, n)),
                Outcome::Refused(error) => undecided = Some(error),
            }
        }
        if let Some(error) = undecided {
            return Err(error);
        }
    }
    Ok(found)
}

/// The section graph. `prune` enables optional finite-face exclusions.
pub(crate) fn section(
    model: &mut Model,
    a: BodyId,
    b: BodyId,
    prune: bool,
    carrier_exclusions: bool,
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    assert_ne!(a, b, "boolean operands must be distinct bodies");
    for body in [a, b] {
        if !matches!(model.body(body).kind, BodyKind::Solid | BodyKind::Empty) {
            return Err(refusal(
                "boolean.not-solid",
                "operand is not solid or empty",
            ));
        }
    }
    let first = model.faces_of_body(a);
    let second = model.faces_of_body(b);
    section_inputs(
        model,
        Inputs {
            bodies: [a, b],
            first: &first,
            second: &second,
            arrangement_vertices: None,
            multiway: false,
            clip: None,
            carrier_exclusions,
        },
        prune,
        dec,
    )
}

fn section_inputs(
    model: &mut Model,
    inputs: Inputs<'_>,
    prune: bool,
    dec: &mut Decider,
) -> Answered<IntersectionGraph> {
    let Inputs {
        bodies: [a, b],
        first,
        second,
        arrangement_vertices,
        multiway,
        clip,
        carrier_exclusions,
    } = inputs;
    use crate::trim_bounds::TrimBounds;
    let trimmed = TrimBounds::for_faces(model, first.iter().chain(second));
    let has_algebraic = |first: &[FaceId], second: &[FaceId]| {
        first.iter().chain(second).any(|face| {
            !model
                .geom()
                .surface(model.face(*face).surface)
                .has_rational_definition()
        })
    };
    let algebraic = has_algebraic(first, second);
    let fitted = trimmed.has_fitted_band();
    let mut outside = BTreeSet::new();
    let mut outside_edges = BTreeSet::new();
    let mut far_edges = BTreeSet::new();
    let mut bounds = [None, None];
    // Optional refinement can exhaust the allowance for algebraic analytic
    // supports. Fitted cuts still need the boxes to exclude remote contacts.
    if prune && !multiway && (fitted || !algebraic) {
        let mut broad = TrimBounds::default();
        // Even if we cannot bound the target, its individual faces may
        // still be excluded against the tool.
        bounds[1] = broad.solid_box(model, second, dec);
        bounds[0] = broad.solid_box(model, first, dec);
        for (faces, opposite) in [(first, &bounds[1]), (second, &bounds[0])] {
            if let Some(opposite) = opposite {
                outside.extend(
                    faces
                        .iter()
                        .copied()
                        .filter(|&face| broad.face_outside(model, face, opposite, dec)),
                );
            }
        }
        if fitted
            && first
                .iter()
                .chain(second)
                .all(|face| outside.contains(face))
        {
            // The existing disjoint fitted-body path retains its blend base.
            outside.clear();
            bounds = [None, None];
        }
        for (body, opposite) in [(a, &bounds[1]), (b, &bounds[0])] {
            let Some(opposite) = opposite else { continue };
            let far: Vec<EdgeId> = model
                .edges_of_body(body)
                .into_iter()
                .filter(|&edge| broad.edge_outside(model, edge, opposite, dec))
                .collect();
            let lumps = &model.body(body).lumps;
            // Distinct shells may touch. Only an already embedded single shell
            // needs no additional splits from its own operand vertices.
            if let [lump] = lumps.as_slice()
                && model.lump(*lump).shells.len() == 1
            {
                outside_edges.extend(far.iter().copied());
            }
            far_edges.extend(far);
        }
    }
    // A disjoint trim can still supply the first occurrence of a carrier
    // shared by a later pair. Filter finite membership, not carrier discovery.
    let face_order = [first, second];
    let candidates = |faces: &[FaceId]| {
        faces
            .iter()
            .copied()
            .filter(|face| !outside.contains(face))
            .collect::<Vec<_>>()
    };
    let (first_candidates, second_candidates);
    let (first, second) = if outside.is_empty() {
        (first, second)
    } else {
        first_candidates = candidates(first);
        second_candidates = candidates(second);
        (first_candidates.as_slice(), second_candidates.as_slice())
    };
    let algebraic = algebraic && (outside.is_empty() || has_algebraic(first, second));
    if !multiway && !algebraic && boundaries_apart(model, first, second, dec) {
        return Ok(Answer::exact(IntersectionGraph {
            a,
            b,
            outside,
            outside_edges,
            edges: Vec::new(),
            points: Vec::new(),
            singular: BTreeSet::new(),
            marks: MarkLog::new(),
        }));
    }
    let window = bounds.each_ref().map(|bounds| {
        bounds
            .as_ref()
            .map(|bounds| bounds.each_ref().map(Ball::to_interval))
    });
    let mut pass = PairPass {
        // Carrier discovery visits even the faces excluded from membership.
        filters: FaceFilters::of(face_order.into_iter().flatten()),
        bounds: crate::bounds::FaceBounds::new(algebraic),
        trimmed,
        finite_bounds: crate::bounds::FaceBounds::new(false),
        pruning_model: None,
        pairs: BTreeMap::new(),
        #[cfg(feature = "work-span")]
        pairs_span: catallax_numbers::work_span::Instance::new(),
        pool: Vec::new(),
        section_ends: SectionEnds::new(),
        has_native_spline: false,
        points: Vec::new(),
        mandatory: BTreeSet::new(),
        singular: BTreeSet::new(),
        supports: Vec::new(),
        reach: Vec::new(),
        sources: Vec::new(),
        far_edges: std::sync::Arc::new(far_edges),
        window,
        plane_torus_sections: first.iter().chain(second).all(|face| {
            matches!(
                model.geom().surface(model.face(*face).surface),
                catallax_shapes::Surface::Plane(_) | catallax_shapes::Surface::Torus(_)
            )
        }),
    };
    let mut regions = RegionCache::for_graph(pass.filters.clone());
    let own_vertices = arrangement_vertices.is_none();
    let vertices = arrangement_vertices.unwrap_or_else(|| {
        let mut vertices = Vec::new();
        for (body, opposite) in [(a, &bounds[1]), (b, &bounds[0])] {
            vertices.extend(model.vertices_of_body(body).into_iter().filter(|&vertex| {
                !opposite.as_ref().is_some_and(|bounds| {
                    let point = model.geom().position(model.vertex(vertex).point);
                    TrimBounds::point_outside(&point, bounds, dec)
                })
            }));
        }
        vertices
    });
    for vertex in vertices {
        let point = canonical_point(
            model,
            &mut pass.points,
            model.vertex(vertex).point,
            dec,
            "boolean.imprint-ambiguous",
        )?;
        pass.mandatory.insert(point);
    }
    pass.pruning_model = (prune && !algebraic).then(|| model.clone());
    let face_pairs: Vec<_> = face_order[0]
        .iter()
        .flat_map(|&fa| {
            let first_outside = outside.contains(&fa);
            let outside = &outside;
            face_order[1]
                .iter()
                .copied()
                .filter(move |&fb| !multiway || fb > fa)
                .map(move |fb| ((fa, fb), first_outside || outside.contains(&fb)))
        })
        .collect();
    // Each pair's support intersection is its own proof. Merging its carriers
    // and points into the pass stays in pair order on this thread; workers
    // intersect later pairs ahead against the pass as it stood.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("face pairs");
    let mut ahead = catallax_numbers::run_ahead!(dec, face_pairs.len());
    for (index, &(pair, outside)) in face_pairs.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        ahead.at(index, || {
            let (model, pass, face_pairs, clip) = (
                model.clone(),
                pass.clone(),
                face_pairs.clone(),
                clip.clone(),
            );
            move |index: usize, dec: &mut Decider| {
                let (pair, outside) = face_pairs[index];
                let _ = face_pair(
                    &mut model.clone(),
                    &mut pass.clone(),
                    pair,
                    outside,
                    algebraic,
                    clip.as_ref(),
                    dec,
                );
            }
        });
        face_pair(
            model,
            &mut pass,
            pair,
            outside,
            algebraic,
            clip.as_ref(),
            dec,
        )?;
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    let PairPass {
        mut trimmed,
        mut section_ends,
        mut pool,
        has_native_spline,
        mut points,
        mut mandatory,
        singular,
        mut supports,
        mut reach,
        mut sources,
        filters,
        far_edges,
        ..
    } = pass;
    // A carrier that lies on the supports of both faces at an edge crosses from
    // one face to the other there, and neither support tells where. Such an
    // edge, between coplanar neighbours say, joins the pool itself.
    for &face in first.iter().chain(second) {
        for edge in face_edges(model, face) {
            if far_edges.contains(&edge) {
                continue;
            }
            let faces: BTreeSet<FaceId> = model
                .coedges_of_edge(edge)
                .into_iter()
                .filter_map(|coedge| model.owner_of_coedge(coedge).map(|(_, face)| face))
                .collect();
            // Its other face asks nothing new.
            if faces.len() != 2 || faces.first() != Some(&face) {
                continue;
            }
            let sides: BTreeSet<SurfaceId> =
                faces.iter().map(|&face| model.face(face).surface).collect();
            let curve = model.edge(edge).curve;
            let bounds = edge_box(model, edge);
            let crossed = supports
                .iter()
                .zip(&reach)
                .zip(&pool)
                .any(|((on, reach), &c)| {
                    c != curve
                        && sides.is_subset(on)
                        && bounds.as_ref().is_none_or(|bounds| !reach.misses(bounds))
                });
            if crossed {
                let index = add_curve(model, &mut pool, &mut section_ends, curve, dec)?;
                reach.resize_with(pool.len(), Reach::default);
                reach[index].add(bounds);
                sources.resize_with(pool.len(), Source::default);
                sources[index].edges.push(edge);
                supports.resize(pool.len(), BTreeSet::new());
                supports[index].extend(sides);
            }
        }
    }
    let mut active = vec![true; pool.len()];
    if !section_ends.carriers.is_empty() {
        trimmed.carriers = Some(std::sync::Arc::new(section_ends.carriers));
    }
    let solids = [first, second]
        .iter()
        .all(|faces| free_edges(model, faces).is_empty());
    let mut covered = BTreeMap::new();
    let mut joined = Vec::new();
    if has_native_spline {
        let mut lines = Vec::new();
        for (index, curve) in pool.iter().copied().enumerate() {
            dec.charge_work(1)?;
            if matches!(model.geom().curve(curve), Curve::Line(_)) {
                lines.push((index, curve));
            }
        }
        for (index, finite) in pool.iter().copied().enumerate() {
            dec.charge_work(1)?;
            if !matches!(model.geom().curve(finite), Curve::BSpline(_)) {
                continue;
            }
            for &(owner, line) in &lines {
                dec.charge_work(1)?;
                if let Some(mut cover) =
                    crate::curve_pair::finite_line_cover(model, finite, line, dec)?
                {
                    for point in &mut cover.ends {
                        *point = canonical_point(
                            model,
                            &mut points,
                            *point,
                            dec,
                            "boolean.imprint-ambiguous",
                        )?;
                        mandatory.insert(*point);
                    }
                    active[index] = false;
                    active[owner] = true;
                    let own = reach[index].clone();
                    reach[owner].join(&own);
                    joined.push((index, owner));
                    covered.insert(cover.finite, cover);
                    break;
                }
            }
        }
    }
    // A face proved outside the other solid cuts no section piece, so its
    // support is not asked either.
    let surfaces: Vec<SurfaceId> = first
        .iter()
        .chain(second)
        .map(|f| model.face(*f).surface)
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    let mut near: BTreeMap<SurfaceId, Reach> = BTreeMap::new();
    for &face in first.iter().chain(second) {
        near.entry(model.face(face).surface)
            .or_default()
            .add(filters.bounds(model, face));
    }
    // An embedded solid's other faces meet its edge at the edge's ends alone, and
    // those are cuts already. So a carrier whose pieces on one solid all lie on
    // edges need not ask about them. That is so where the carrier is a whole
    // edge, and where it is a circle that crosses that solid's strips along their
    // rims alone. Any longer carrier may run on inside a face.
    let own = [first, second].map(|faces| {
        faces
            .iter()
            .map(|&face| model.face(face).surface)
            .collect::<BTreeSet<SurfaceId>>()
    });
    let edges = [first, second].map(|faces| {
        faces
            .iter()
            .flat_map(|&face| face_edges(model, face))
            .collect::<BTreeSet<EdgeId>>()
    });
    let embedded = [a, b].map(|body| {
        let body = model.body(body);
        own_vertices
            && body.kind == BodyKind::Solid
            && matches!(body.lumps.as_slice(), [lump] if model.lump(*lump).shells.len() == 1)
    });
    let faces_of = |edge: EdgeId| {
        model
            .coedges_of_edge(edge)
            .into_iter()
            .filter_map(|coedge| model.owner_of_coedge(coedge).map(|(_, face)| face))
    };
    let along_rims = |source: &Source, edge: EdgeId| {
        let Some(side) = [0, 1].into_iter().find(|&side| edges[side].contains(&edge)) else {
            return false;
        };
        let rims: BTreeSet<FaceId> = source.edges.iter().copied().flat_map(faces_of).collect();
        let other = [second, first][side];
        matches!(model.geom().curve(model.edge(edge).curve), Curve::Circle(_))
            && source.edges.iter().all(|edge| edges[side].contains(edge))
            && source
                .crossing
                .iter()
                .flat_map(|&(a, b)| [a, b])
                .filter(|face| !other.contains(face))
                .all(|face| rims.contains(&face) && is_strip(model, face))
    };
    let met_at_ends = |source: &Source| -> BTreeSet<SurfaceId> {
        let mut met = BTreeSet::new();
        for &edge in &source.edges {
            if !spans_curve(model, edge) && !along_rims(source, edge) {
                continue;
            }
            let beside: BTreeSet<SurfaceId> = faces_of(edge)
                .map(|face| model.face(face).surface)
                .collect();
            for side in [0, 1] {
                if embedded[side] && edges[side].contains(&edge) {
                    met.extend(
                        own[side]
                            .iter()
                            .filter(|s| !own[1 - side].contains(s) && !beside.contains(s)),
                    );
                }
            }
        }
        met
    };
    sources.resize_with(pool.len(), Source::default);
    // The supports no face of which meets each carrier at a place that matters
    // and is not a cut already.
    let apart: Vec<BTreeSet<SurfaceId>> = reach
        .iter()
        .zip(&sources)
        .map(|(reach, sources)| {
            let met = met_at_ends(sources);
            near.iter()
                .filter(|(surface, faces)| reach.misses_reach(faces) || met.contains(surface))
                .map(|(surface, _)| *surface)
                .collect()
        })
        .collect();
    let mut marks = MarkLog::new();
    // Surfaces whose whole meeting with each carrier is now canonical.
    let mut complete: Vec<Complete> = vec![Complete::new(); pool.len()];
    let mut order = Order {
        finder: points.iter().map(|&p| (p, 0)).collect(),
        carrier_exclusions,
        trimmed: trimmed.clone(),
        ..Order::default()
    };
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("carrier hits");
    let mut ahead = catallax_numbers::run_ahead!(dec, pool.len());
    for (index, &curve) in pool.iter().enumerate() {
        if covered.contains_key(&curve) {
            continue;
        }
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        // An inactive carrier has no potentially meeting generating face pair.
        // The complete curve/pair pass below still includes its crossings.
        if !active[index] {
            continue;
        }
        ahead.at(index, || {
            let (model, pool, active, surfaces, points, trimmed, complete, apart) = (
                model.clone(),
                pool.clone(),
                active.clone(),
                surfaces.clone(),
                points.clone(),
                trimmed.clone(),
                complete[..index].to_vec(),
                apart.clone(),
            );
            move |index: usize, dec: &mut Decider| {
                if active[index] {
                    let _ = carrier_hits(
                        &mut model.clone(),
                        pool[index],
                        &surfaces,
                        &mut points.clone(),
                        Asked {
                            exclusions: carrier_exclusions,
                            pool: &pool,
                            complete: &complete,
                            apart: Some(&apart[index]),
                        },
                        &mut trimmed.clone(),
                        dec,
                    );
                }
            }
        });
        let known = points.len();
        let (_, found_marks, found_complete) = carrier_hits(
            model,
            curve,
            &surfaces,
            &mut points,
            Asked {
                exclusions: carrier_exclusions,
                pool: &pool,
                complete: &complete[..index],
                apart: Some(&apart[index]),
            },
            &mut trimmed,
            dec,
        )?;
        marks.extend(&found_marks);
        complete[index] = found_complete;
        for &point in &points[known..] {
            order.finder.insert(point, index);
        }
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    let carrier_pairs: Vec<(usize, usize)> = (0..pool.len())
        .flat_map(|i| (i + 1..pool.len()).map(move |j| (i, j)))
        .collect();
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("carrier pairs");
    let mut ahead = catallax_numbers::run_ahead!(dec, carrier_pairs.len());
    for (index, &pair) in carrier_pairs.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        ahead.at(index, || {
            let (model, pairs, pool, active, supports, complete, points, order, reach, apart) = (
                model.clone(),
                carrier_pairs.clone(),
                pool.clone(),
                active.clone(),
                supports.clone(),
                complete.clone(),
                points.clone(),
                order.clone(),
                reach.clone(),
                apart.clone(),
            );
            move |index: usize, dec: &mut Decider| {
                let carriers = Carriers {
                    pool: &pool,
                    active: &active,
                    supports: &supports,
                    complete: &complete,
                    reach: &reach,
                    apart: &apart,
                };
                // Most pairs are settled by their supports alone; copy the
                // pass only for a pair that needs a proof.
                if carriers.settled_without_proof(pairs[index]) {
                    return;
                }
                let _ = carrier_pair(
                    &mut model.clone(),
                    pairs[index],
                    carriers,
                    &mut points.clone(),
                    &mut order.clone(),
                    dec,
                );
            }
        });
        let carriers = Carriers {
            pool: &pool,
            active: &active,
            supports: &supports,
            complete: &complete,
            reach: &reach,
            apart: &apart,
        };
        carrier_pair(model, pair, carriers, &mut points, &mut order, dec)?;
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    // Keep outlying cuts in carrier order: one can anchor a closed curve
    // even though it will not belong to both operands.
    order.index = points.iter().enumerate().map(|(i, &p)| (p, i)).collect();
    let mut point_faces = BTreeMap::new();
    // The faces that hold each point are found for each point on its own.
    // Other threads find them for later points whole, each on a copy of the
    // model and with the region cache as they were when the loop was handed
    // over. This thread takes such a result when the point would have been
    // placed the same on the model as it is now, and the other thread's copy
    // of the cache held all the point asked for.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("point faces");
    let mut ahead = catallax_numbers::values_ahead!(dec, points.len());
    for (index, &point) in points.iter().enumerate() {
        if !in_window(model, point, &window) {
            continue;
        }
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        let found = ahead.take_if(
            index,
            dec,
            || {
                let (base, first, second, points, regions) = (
                    std::sync::Arc::new(model.clone()),
                    first.to_vec(),
                    second.to_vec(),
                    points.clone(),
                    regions.clone(),
                );
                move |index: usize, dec: &mut Decider| {
                    let candidate = points[index];
                    if !in_window(&base, candidate, &window) {
                        return regions.ahead(&base, |_, _| Ok(None));
                    }
                    regions.ahead(&base, |model, regions| {
                        shared_faces(model, &first, &second, multiway, candidate, regions, dec)
                    })
                }
            },
            |ahead| ahead.holds(model),
        );
        let faces = match found {
            Some(ahead) => ahead.commit(model),
            None => shared_faces(model, first, second, multiway, point, &mut regions, dec),
        }?;
        if let Some(faces) = faces {
            point_faces.insert(point, faces);
        }
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    let mut edges = Vec::new();
    // Each carrier is cut into its section pieces on its own, and handed
    // over like the points above. A carrier that has to ask where a skipped
    // carrier crosses adds to the discovery order's own lists, which the
    // carriers after it read; another thread's result for such a carrier is
    // not taken, and this thread cuts it itself.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("carrier pieces");
    for (index, owner) in joined {
        let own = sources[index].clone();
        sources[owner].edges.extend(own.edges);
        sources[owner].crossing.extend(own.crossing);
    }
    let places = reach.into_iter().zip(sources);
    let places = places.map(|(reach, source)| Place { reach, source });
    let places: std::sync::Arc<BTreeMap<CurveId, Place>> =
        std::sync::Arc::new(pool.iter().copied().zip(places).collect());
    let carriers: Vec<_> = pool
        .iter()
        .zip(&active)
        .filter_map(|(&curve, &active)| (active && !covered.contains_key(&curve)).then_some(curve))
        .collect();
    let mut ahead = catallax_numbers::values_ahead!(dec, carriers.len());
    for (index, &curve) in carriers.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        let found = ahead.take_if(
            index,
            dec,
            || {
                let (base, pool, surfaces, points, first, second, mandatory, point_faces) = (
                    std::sync::Arc::new(model.clone()),
                    pool.clone(),
                    surfaces.clone(),
                    points.clone(),
                    first.to_vec(),
                    second.to_vec(),
                    mandatory.clone(),
                    point_faces.clone(),
                );
                let (regions, order, places) = (regions.clone(), order.clone(), places.clone());
                let carriers = carriers.clone();
                move |index: usize, dec: &mut Decider| {
                    let context = Context {
                        first: &first,
                        second: &second,
                        multiway,
                        mandatory: &mandatory,
                        point_faces: &point_faces,
                        window,
                        places: &places,
                        solids,
                    };
                    let mut order = order.clone();
                    let asked = order.hits.len();
                    let ahead = regions.ahead(&base, |model, regions| {
                        carrier_sections(
                            model,
                            carriers[index],
                            (&pool, &surfaces, &points),
                            &context,
                            regions,
                            &mut order,
                            dec,
                        )
                    });
                    (ahead, order.hits.len() != asked)
                }
            },
            |(ahead, asked)| !*asked && ahead.holds(model),
        );
        let context = Context {
            first,
            second,
            multiway,
            mandatory: &mandatory,
            point_faces: &point_faces,
            window,
            places: &places,
            solids,
        };
        edges.extend(match found {
            Some((ahead, _)) => ahead.commit(model),
            None => carrier_sections(
                model,
                curve,
                (&pool, &surfaces, &points),
                &context,
                &mut regions,
                &mut order,
                dec,
            ),
        }?);
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    let mut isolated = Vec::new();
    // Whether a point lies on a section is a value of what every thread
    // shares, so other threads test later points whole.
    #[cfg(feature = "work-span")]
    let span_tasks = catallax_numbers::work_span::parallel("isolated points");
    let mut ahead = catallax_numbers::values_ahead!(dec, points.len());
    for (index, &point) in points.iter().enumerate() {
        #[cfg(feature = "work-span")]
        let _span_task = span_tasks.task();
        let Some((first, second)) = point_faces.get(&point) else {
            continue;
        };
        if solids && inside_overlap(model, first, second) {
            continue;
        }
        let adopted = ahead.take(index, dec, || {
            let (model, points, edges) = (model.clone(), points.clone(), edges.clone());
            let kept: BTreeSet<PointId> = point_faces.keys().copied().collect();
            move |index: usize, dec: &mut Decider| {
                // The loop skips a point with no faces; its value is not read.
                if !kept.contains(&points[index]) {
                    return Ok(true);
                }
                on_section(&model, &edges, points[index], dec)
            }
        });
        let on = match adopted {
            Some(on) => on,
            None => on_section(model, &edges, point, dec),
        }?;
        if !on {
            isolated.push(point);
        }
    }
    drop(ahead);
    #[cfg(feature = "work-span")]
    drop(span_tasks);
    if isolated.iter().any(|p| order.crossers.contains_key(p)) {
        let mut keyed = Vec::with_capacity(isolated.len());
        for point in isolated {
            keyed.push((order.key(model, &pool, &surfaces, point, dec)?, point));
        }
        keyed.sort_unstable_by_key(|&(key, _)| key);
        isolated = keyed.into_iter().map(|(_, point)| point).collect();
    }
    let graph = IntersectionGraph {
        a,
        b,
        outside,
        outside_edges,
        edges,
        points: isolated,
        singular,
        marks: marks.clone(),
    };
    Ok(Answer::with_marks(graph, marks))
}

/// What the face-pair pass builds: the canonical carriers and points, in the
/// order the pairs produce them.
#[derive(Clone)]
struct PairPass {
    filters: std::sync::Arc<FaceFilters>,
    bounds: crate::bounds::FaceBounds,
    trimmed: crate::trim_bounds::TrimBounds,
    finite_bounds: crate::bounds::FaceBounds,
    // Optional bound witnesses stay on this fork, outside the graph's
    // canonical point pool.
    pruning_model: Option<Model>,
    pairs: BTreeMap<(SurfaceId, SurfaceId), SurfacePair>,
    // Work-span observation only: names the pair cache's entries.
    #[cfg(feature = "work-span")]
    pairs_span: catallax_numbers::work_span::Instance,
    // Every canonical carrier in insertion order.
    pool: Vec<CurveId>,
    section_ends: SectionEnds,
    has_native_spline: bool,
    points: Vec<PointId>,
    mandatory: BTreeSet<PointId>,
    singular: BTreeSet<PointId>,
    // Surfaces proven to contain each carrier: both supports of a section
    // component, or the face surface carrying a coincident face's edge.
    supports: Vec<BTreeSet<SurfaceId>>,
    reach: Vec<Reach>,
    sources: Vec<Source>,
    // Edges proved outside the other solid. No section piece lies on one, though
    // its whole carrier may come near.
    far_edges: std::sync::Arc<BTreeSet<EdgeId>>,
    // The box of each solid, where every section piece lies in both.
    window: [Option<[catallax_numbers::Interval; 3]>; 2],
    // Whether every face of both operands lies on a plane or a torus. Only
    // then does a plane and a torus at an angle to its axis take the traced
    // section: its curves meet only planes and their own torus quickly.
    plane_torus_sections: bool,
}

/// Intersects one face pair's supports and merges what they share into `pass`.
fn face_pair(
    model: &mut Model,
    pass: &mut PairPass,
    (fa, fb): (FaceId, FaceId),
    outside: bool,
    algebraic: bool,
    clip: Option<&[Ball; 3]>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    // A pair proved apart gives the section nothing, whatever its supports do.
    if outside {
        return Ok(());
    }
    if let Some(clip) = clip
        && pass
            .finite_bounds
            .excludes_clipped(model, fa, fb, clip, dec)
    {
        return Ok(());
    }
    let sa = model.face(fa).surface;
    let sb = model.face(fb).surface;
    // A rational patch lies in its control nets. Nets proved clear of the
    // other support hold no meeting with it, whatever the trims.
    for (patch, other) in [(fa, fb), (fb, fa)] {
        if let Some(net) = pass.filters.net(model, patch)
            && net.misses_surface(
                model.geom().surface(model.face(other).surface),
                pass.filters.net(model, other),
            )
        {
            return Ok(());
        }
    }
    if algebraic && pass.bounds.disjoint(model, fa, fb, dec)? {
        return Ok(());
    }
    // A trimmed corner cone is a small part of its support, whose sections are
    // the dearest to solve and to cut. Ask first whether the faces can meet. A
    // complete band has its own proof, and a plane cuts a rational cone in a
    // conic at less than the question costs.
    let [mut corner, mut plane] = [false; 2];
    for (face, surface) in [(fa, sa), (fb, sb)] {
        match model.geom().surface(surface) {
            catallax_shapes::Surface::Cone(_) => {
                corner |=
                    model.face(face).loops.iter().any(
                        |lp| matches!(model.loop_(*lp), Loop::Coedges(edges) if edges.len() > 1),
                    );
            }
            catallax_shapes::Surface::Plane(_) => plane = true,
            _ => {}
        }
    }
    if corner
        && (algebraic || !plane)
        && !pass.pairs.contains_key(&(sa, sb))
        && pass.trimmed.separated(model, fa, fb, dec)
    {
        return Ok(());
    }
    #[cfg(feature = "work-span")]
    catallax_numbers::work_span::read_at(
        "surface pair cache",
        pass.pairs_span.id(),
        (u64::from(sa.index()) << 32) | u64::from(sb.index()),
    );
    let pair = if let Some(value) = pass.pairs.get(&(sa, sb)) {
        value.clone()
    } else {
        let answer = match intersect_surfaces(model.geom_mut(), sa, sb, dec) {
            Ok(answer) => answer,
            Err(refusal) => {
                if refusal.code == "intersect.traced-pair-required"
                    && pass.bounds.disjoint(model, fa, fb, dec)?
                {
                    // This proves only this trimmed pair disjoint. Never
                    // cache it as a statement about the whole supports.
                    return Ok(());
                }
                // Supports with no known section still have none where the
                // finite faces are apart. A pair whose meeting may have a
                // closed form is asked for that first, except next to a
                // fitted band.
                let ask_boxes =
                    refusal.code == "intersect.unsupported-pair" || pass.trimmed.has_fitted_band();
                if matches!(
                    refusal.code,
                    "intersect.traced-pair-required" | "intersect.unsupported-pair"
                ) && ask_boxes
                    && pass.trimmed.separated(model, fa, fb, dec)
                {
                    return Ok(());
                }
                if !matches!(
                    refusal.code,
                    "intersect.traced-pair-required" | "intersect.unsupported-pair"
                ) {
                    return Err(named_pair(model, sa, sb, refusal));
                }
                if !pass.plane_torus_sections
                    && matches!(
                        (model.geom().surface(sa), model.geom().surface(sb)),
                        (
                            catallax_shapes::Surface::Plane(_),
                            catallax_shapes::Surface::Torus(_)
                        ) | (
                            catallax_shapes::Surface::Torus(_),
                            catallax_shapes::Surface::Plane(_)
                        )
                    )
                {
                    return Err(named_pair(model, sa, sb, refusal));
                }
                match catallax_intersect::intersect_surfaces_closed(model.geom_mut(), sa, sb, dec) {
                    Ok(answer) => answer,
                    Err(error) => {
                        if !ask_boxes && pass.trimmed.separated(model, fa, fb, dec) {
                            return Ok(());
                        }
                        let refusal = if matches!(
                            error.code,
                            "intersect.traced-pair-required" | "intersect.unsupported-pair"
                        ) {
                            refusal
                        } else {
                            error
                        };
                        return Err(named_pair(model, sa, sb, refusal));
                    }
                }
            }
        };
        if !answer.marks.is_empty() {
            return Err(refusal(
                "boolean.inexact-section",
                "the section of two surfaces is not exact",
            ));
        }
        pass.pairs.insert((sa, sb), answer.value.clone());
        #[cfg(feature = "work-span")]
        catallax_numbers::work_span::write_at(
            "surface pair cache",
            pass.pairs_span.id(),
            (u64::from(sa.index()) << 32) | u64::from(sb.index()),
        );
        answer.value
    };
    let window = pass.window;
    // What the two faces' boxes share. Faces whose boxes are apart share nothing.
    let shared = match [fa, fb].map(|face| pass.filters.bounds(model, face)) {
        [Some(a), Some(b)] if boxes_apart(&a, &b) => return Ok(()),
        [Some(a), Some(b)] => (|| {
            let mut both = a;
            for axis in 0..3 {
                both[axis] = Interval::new(
                    a[axis].lo().max(b[axis].lo()),
                    a[axis].hi().min(b[axis].hi()),
                )?;
            }
            Some(both)
        })(),
        [a, b] => a.or(b),
    };
    let PairPass {
        finite_bounds,
        pruning_model,
        pool,
        section_ends,
        has_native_spline,
        points,
        mandatory,
        singular,
        supports,
        reach,
        sources,
        far_edges,
        ..
    } = pass;
    // Every section piece lies in both operands, on a carrier of a potentially
    // meeting pair: on an edge of one solid, or where two faces cross. A carrier
    // of no such pair, or one clear of either solid's box, keeps no piece, and a
    // point found only on it is neither a kept cut nor an isolated point. It
    // never joins the pool, whose cost grows with the square of its size.
    // Disjoint and point-only supports have no carrier to ask about, so the
    // pair's own bound is found only with the first curve.
    let mut relevance = None;
    let mut relevant = |model: &Model, curve: CurveId, dec: &mut Decider| {
        !window
            .iter()
            .flatten()
            .any(|solid| crate::carrier_bounds::carrier_misses(model.geom(), curve, solid))
            && *relevance.get_or_insert_with(|| match pruning_model {
                Some(probe) => !finite_bounds.excludes_by_hull(probe, fa, fb, dec),
                None => true,
            })
    };
    match pair {
        SurfacePair::Disjoint => {}
        SurfacePair::Coincident { .. } => {
            for face in [fa, fb] {
                let surface = model.face(face).surface;
                for edge in face_edges(model, face) {
                    let curve = model.edge(edge).curve;
                    if far_edges.contains(&edge) || !relevant(model, curve, dec) {
                        continue;
                    }
                    let index = add_curve(model, pool, section_ends, curve, dec)?;
                    reach.resize_with(pool.len(), Reach::default);
                    reach[index].add(edge_box(model, edge));
                    sources.resize_with(pool.len(), Source::default);
                    sources[index].edges.push(edge);
                    *has_native_spline |=
                        matches!(model.geom().curve(pool[index]), Curve::BSpline(_));
                    supports.resize(pool.len(), BTreeSet::new());
                    supports[index].insert(surface);
                }
            }
        }
        SurfacePair::Meets(parts) => {
            for part in parts {
                match part {
                    Component::Point { point } => {
                        canonical_point(model, points, point, dec, "boolean.imprint-ambiguous")?;
                    }
                    Component::Curve {
                        curve,
                        singular: nodes,
                        ..
                    } => {
                        if !relevant(model, curve, dec) {
                            continue;
                        }
                        let index = add_curve(model, pool, section_ends, curve, dec)?;
                        reach.resize_with(pool.len(), Reach::default);
                        reach[index].add(shared);
                        sources.resize_with(pool.len(), Source::default);
                        sources[index].crossing.insert((fa, fb));
                        *has_native_spline |=
                            matches!(model.geom().curve(pool[index]), Curve::BSpline(_));
                        supports.resize(pool.len(), BTreeSet::new());
                        supports[index].extend([sa, sb]);
                        for node in nodes {
                            let point = canonical_point(
                                model,
                                points,
                                node,
                                dec,
                                "boolean.imprint-ambiguous",
                            )?;
                            mandatory.insert(point);
                            singular.insert(point);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

/// The carriers of one pass, as the carrier-pair pass reads them.
#[derive(Clone, Copy)]
struct Carriers<'a> {
    pool: &'a [CurveId],
    active: &'a [bool],
    supports: &'a [BTreeSet<SurfaceId>],
    complete: &'a [Complete],
    reach: &'a [Reach],
    apart: &'a [BTreeSet<SurfaceId>],
}

impl Carriers<'_> {
    /// Whether carrier `d` has given every crossing with carrier `c` that can
    /// cut a piece: a support of `c` was asked about it whole, or has no face
    /// where `d` matters. A crossing that matters lies in both faces of a pair
    /// of `c`, and `d` was asked about those.
    fn covered(&self, c: usize, d: usize) -> bool {
        self.supports[c]
            .iter()
            .any(|s| self.complete[d].contains_key(s) || self.apart[d].contains(s))
    }

    /// Whether `carrier_pair` returns for this pair before any decision.
    fn settled_without_proof(&self, (i, j): (usize, usize)) -> bool {
        if self.reach[i].misses_reach(&self.reach[j]) {
            return true;
        }
        let covered = |c: usize, d: usize| self.covered(c, d);
        match (self.active[i], self.active[j]) {
            (true, true) => covered(i, j) || covered(j, i),
            (true, false) => covered(j, i),
            (false, false) => true,
            (false, true) => false,
        }
    }
}

/// Canonicalizes where carriers `i < j` cross, unless their supports already
/// account for every crossing.
fn carrier_pair(
    model: &mut Model,
    (i, j): (usize, usize),
    carriers: Carriers<'_>,
    points: &mut Vec<PointId>,
    order: &mut Order,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if carriers.reach[i].misses_reach(&carriers.reach[j]) {
        return Ok(());
    }
    let Carriers {
        pool,
        active,
        supports,
        complete,
        ..
    } = carriers;
    // Two carriers meet only on each other's supports. When one
    // carrier's complete meeting with the other's support is already
    // canonical, the pair can add no point; equality is never inferred.
    let covered = |c: usize, d: usize| carriers.covered(c, d);
    let skip = match (active[i], active[j]) {
        (true, true) => covered(i, j) || covered(j, i),
        // A skipped carrier has no complete meetings of its own. A
        // later one's crossings were all found by the earlier active
        // carrier or before it, so its hits could not come first.
        (true, false) => covered(j, i),
        // An earlier skipped carrier could find a crossing first. Its
        // crossings with a covering active carrier are that carrier's
        // canonical hits on the skipped carrier's supports.
        (false, true) if covered(i, j) => {
            for surface in &supports[i] {
                for &point in complete[j].get(surface).into_iter().flatten() {
                    if order.finder.get(&point).is_some_and(|&found| i >= found) {
                        continue;
                    }
                    if coincident(
                        on_curve(model.geom(), pool[i], point, dec),
                        "boolean.imprint-ambiguous",
                    )? {
                        order.crossers.entry(point).or_default().insert(i);
                    }
                }
            }
            true
        }
        // Crossings of two skipped carriers lie on no kept piece.
        (false, false) => true,
        (false, true) => false,
    };
    if skip {
        return Ok(());
    }
    let meetings = match crate::curve_pair::meetings(model, pool[i], pool[j], dec)? {
        crate::curve_pair::Meetings::Coincident => return Ok(()),
        crate::curve_pair::Meetings::Points(points) => points,
        crate::curve_pair::Meetings::Covered(cover) => {
            for point in cover.ends {
                if !coincident(
                    on_curve(model.geom(), cover.carrier, point, dec),
                    "boolean.imprint-ambiguous",
                )? {
                    return Err(refusal(
                        "boolean.imprint-ambiguous",
                        "finite cover endpoint left its line carrier",
                    ));
                }
            }
            cover.ends.to_vec()
        }
    };
    for point in meetings {
        let canonical = canonical_point(model, points, point, dec, "boolean.imprint-ambiguous")?;
        // The complete pass could find this crossing first through
        // the skipped carrier.
        let skipped = if active[i] { j } else { i };
        if active[i] != active[j]
            && order
                .finder
                .get(&canonical)
                .is_none_or(|&found| skipped < found)
        {
            order.crossers.entry(canonical).or_default().insert(skipped);
        }
    }
    Ok(())
}

/// The section pieces of one carrier between the canonical points on it.
fn carrier_sections(
    model: &mut Model,
    curve: CurveId,
    (pool, surfaces, points): (&[CurveId], &[SurfaceId], &[PointId]),
    context: &Context<'_>,
    regions: &mut RegionCache,
    order: &mut Order,
    dec: &mut Decider,
) -> Result<Vec<SectionEdge>, Refusal> {
    let mut cuts = Vec::new();
    let bounds = order
        .carrier_exclusions
        .then(|| order.trimmed.carrier_box(model, curve))
        .flatten();
    for &point in points {
        let position = model.geom().position(point);
        if context.places[&curve].reach.misses(&point_box(&position))
            || bounds
                .as_ref()
                .is_some_and(|bounds| crate::carrier_bounds::excludes_point(bounds, &position))
            || (order.carrier_exclusions
                && crate::geometry::section_excludes(model, curve, point, dec)?)
        {
            continue;
        }
        if coincident(
            on_curve(model.geom(), curve, point, dec),
            "boolean.imprint-ambiguous",
        )? {
            cuts.push(point);
        }
    }
    sort_points(model, curve, &mut cuts, dec)?;
    let closed = curve_is_closed(model.geom(), curve, dec)?;
    let mut pieces = carrier_pieces(model, curve, &cuts, closed, context, regions, dec)?;
    // The cuts are proved to lie here. An edge made of a piece is asked again
    // when it is measured.
    for point in pieces
        .iter()
        .flat_map(|piece| [piece.start, piece.end])
        .flatten()
    {
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Curve(curve),
            at: None,
            origin: catallax_numbers::FactOrigin::Construction("boolean.section"),
        });
    }
    // A closed carrier starts at the cut the pass found first. Restore the
    // complete pass's choice when a skipped carrier could change it.
    if closed && !pieces.is_empty() {
        let start = order.first(model, pool, surfaces, &cuts, dec)?;
        if start != 0 {
            cuts.rotate_left(start);
            pieces = carrier_pieces(model, curve, &cuts, closed, context, regions, dec)?;
        }
    }
    Ok(pieces)
}

/// Whether `point` lies on a section piece.
fn on_section(
    model: &Model,
    edges: &[SectionEdge],
    point: PointId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for edge in edges {
        if on_arc(
            model,
            edge.curve,
            edge.start,
            edge.end,
            point,
            dec,
            "boolean.imprint-ambiguous",
        )? {
            return Ok(true);
        }
    }
    Ok(false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Rational, Real, with_operation_budget};
    use catallax_shapes::{
        BSplineSurface, Cylinder, Point3, RationalAtlas, SectionSurface, Vector3,
    };

    #[test]
    fn a_line_misses_a_box_only_when_none_of_it_is_inside() {
        let span = |lo: f64, hi: f64| Interval::new(lo, hi).unwrap();
        let at = |v: f64| Interval::point(v).unwrap();
        let bounds = [span(-2.0, 2.0), span(-11.0, -10.0), span(8.0, 12.0)];
        let line = |origin: [f64; 3], direction: [Interval; 3]| {
            misses_line(&bounds, &origin.map(at), &direction, WHOLE_LINE)
        };
        // The z axis, and a line through the box along it.
        assert!(line([0.0, 0.0, -100.0], [at(0.0), at(0.0), at(1.0)]));
        assert!(!line([0.0, -10.5, 0.0], [at(0.0), at(0.0), at(1.0)]));
        // Slanted lines through the origin, one into the box and one away.
        assert!(!line([0.0, 0.0, 0.0], [at(0.0), at(-1.0), at(1.0)]));
        assert!(line([0.0, 0.0, 0.0], [at(0.0), at(-1.0), at(-1.0)]));
        // A direction that may be zero constrains nothing, so this line,
        // which misses the box at x = 5, is not known to.
        assert!(!line(
            [5.0, -10.5, 0.0],
            [span(-1e-9, 1e-9), at(0.0), at(1.0)]
        ));
    }

    fn exact(p: [f64; 3]) -> HardwareBox {
        p.map(|v| Interval::point(v).unwrap())
    }

    fn holds(bounds: &HardwareBox, p: [f64; 3]) -> bool {
        (0..3).all(|i| bounds[i].lo() <= p[i] && p[i] <= bounds[i].hi())
    }

    #[test]
    fn a_short_conic_arc_lies_in_the_triangle_of_its_end_tangents() {
        // A circle of radius 10 about the z axis, counterclockwise from
        // -100 to -80 degrees, and the same ends the long way round.
        let at = |degrees: f64| {
            let t = degrees.to_radians();
            (
                [10.0 * t.cos(), 10.0 * t.sin(), 0.0],
                [-t.sin(), t.cos(), 0.0],
            )
        };
        let ((a, ta), (b, tb)) = (at(-100.0), at(-80.0));
        let up = exact([0.0, 0.0, 1.0]);
        let short = conic_triangle(exact(a), exact(b), exact(ta), exact(tb), up).unwrap();
        assert!(holds(&short, at(-90.0).0) && holds(&short, at(-85.0).0));
        assert!(short[1].lo() > -10.2 && short[1].hi() < -9.8, "{short:?}");
        assert!(conic_triangle(exact(b), exact(a), exact(tb), exact(ta), up).is_none());
        // Tangents against the arc's direction describe no arc from a to b.
        let back = |t: [f64; 3]| exact(t.map(|v| -v));
        assert!(conic_triangle(exact(a), exact(b), back(ta), back(tb), up).is_none());
        // A hyperbola branch y^2 - z^2 = 1 in the plane x = 0, from t = 0 to 1.
        let branch = |t: f64| ([0.0, t.cosh(), t.sinh()], [0.0, t.sinh(), t.cosh()]);
        let ((a, ta), (b, tb)) = (branch(0.0), branch(1.0));
        let across = exact([1.0, 0.0, 0.0]);
        let arc = conic_triangle(exact(a), exact(b), exact(ta), exact(tb), across).unwrap();
        for t in [0.25, 0.5, 0.75] {
            assert!(holds(&arc, branch(t).0), "{t}: {arc:?}");
        }
    }

    #[test]
    fn a_cone_face_around_its_axis_keeps_the_apex_in_its_box() {
        let mut dec = Decider::default();
        let mut model = Model::new();
        let r = Rational::from_i64;
        // Radius 10 at z = 0 and 12 at z = 20: the apex is at z = -100.
        let body = catallax_topology::cone(
            &mut model,
            r(10),
            r(12),
            r(20),
            &catallax_shapes::Pose::identity(),
        )
        .unwrap();
        let face = model
            .faces_of_body(body)
            .into_iter()
            .find(|&face| {
                matches!(
                    model.geom().surface(model.face(face).surface),
                    catallax_shapes::Surface::Cone(_)
                )
            })
            .unwrap();
        let bounds = ruled_box(&model, face).expect("a box");
        assert!(holds(&bounds, [0.0, 0.0, -100.0]), "{bounds:?}");
        let inside = crate::face_point(&mut model, face, &mut dec).unwrap().value;
        assert!(!crate::carrier_bounds::excludes_point(&bounds, &inside));
    }

    #[test]
    fn open_section_carriers_keep_a_shared_endpoint_without_merging() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let mut model = Model::new();
            let mut section = |low: i64, high: i64| {
                let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
                let carrier = BSplineSurface::new(
                    [1, 1],
                    [knots.clone(), knots],
                    [2, 2],
                    [[0, low, 0], [0, high, 0], [2, low, 0], [2, high, 0]]
                        .map(|[x, y, z]| Point3::new(x.into(), y.into(), z.into()))
                        .to_vec(),
                    vec![Real::one(); 4],
                    &mut dec,
                )
                .unwrap();
                let atlas = RationalAtlas::partition(carrier, [false, false], &mut dec)
                    .unwrap()
                    .remove(0);
                let cylinder = SectionSurface::Cylinder(Cylinder {
                    origin: Point3::new(Real::zero(), Real::zero(), Real::zero()),
                    axis: Vector3::new(Real::zero(), Real::zero(), Real::one()),
                    radius_sq: Real::from_i64(2),
                    ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
                });
                let cut = atlas.sections(&cylinder, &mut dec).unwrap();
                let [branch] = cut.branches() else {
                    panic!("one regular open circle arc");
                };
                model
                    .geom_mut()
                    .add_curve(Curve::PatchSection(branch.clone()))
            };
            let first = section(0, 1);
            let second = section(1, 2);
            let root = Real::from_i64(2).sqrt();
            let first_end = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                root.clone(),
                Real::zero(),
                Real::zero(),
            )));
            let second_end = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                Real::zero(),
                root,
                Real::zero(),
            )));
            let shared = model.geom_mut().add_point(PointDef::Explicit(Point3::new(
                Real::one(),
                Real::one(),
                Real::zero(),
            )));
            let center = Point3::new(Real::zero(), Real::zero(), Real::zero());
            let normal = Vector3::new(Real::zero(), Real::zero(), Real::one());
            let direction = Vector3::new(Real::one(), Real::zero(), Real::zero());
            let closed = [
                Curve::Circle(
                    catallax_shapes::Circle::new(
                        center.clone(),
                        normal.clone(),
                        Real::from_i64(2),
                        direction.clone(),
                        &mut dec,
                    )
                    .unwrap(),
                ),
                Curve::Ellipse(
                    catallax_shapes::Ellipse::new(
                        center,
                        normal,
                        direction,
                        Real::from_i64(3),
                        Rational::from_ratio(3, 2).unwrap().into(),
                        &mut dec,
                    )
                    .unwrap(),
                ),
            ];
            for closed in closed {
                let closed = model.geom_mut().add_curve(closed);
                assert!(on_curve(model.geom(), closed, shared, &mut dec).is_coincident());
                for arc in [first, second] {
                    for (a, b) in [(arc, closed), (closed, arc)] {
                        assert!(matches!(
                            same_curve(model.geom(), a, b, &mut dec),
                            Outcome::Proven(_)
                        ));
                    }
                }
            }
            for (a, b, far_a, far_b) in [
                (first, second, first_end, second_end),
                (second, first, second_end, first_end),
            ] {
                let mut pool = Vec::new();
                let mut ends = SectionEnds::new();
                let a = add_curve(&mut model, &mut pool, &mut ends, a, &mut dec).unwrap();
                let b = add_curve(&mut model, &mut pool, &mut ends, b, &mut dec).unwrap();
                assert!(on_curve(model.geom(), pool[a], far_a, &mut dec).is_coincident());
                assert!(on_curve(model.geom(), pool[b], far_b, &mut dec).is_coincident());
                assert!(matches!(
                    on_curve(model.geom(), pool[a], far_b, &mut dec),
                    Outcome::Proven(_)
                ));
                assert!(matches!(
                    on_curve(model.geom(), pool[b], far_a, &mut dec),
                    Outcome::Proven(_)
                ));
                assert!(on_curve(model.geom(), pool[a], shared, &mut dec).is_coincident());
                assert!(on_curve(model.geom(), pool[b], shared, &mut dec).is_coincident());
                let Curve::PatchSection(branch) = model.geom().curve(pool[a]) else {
                    unreachable!();
                };
                let reversed = branch.reversed();
                let reversed = model.geom_mut().add_curve(Curve::PatchSection(reversed));
                let kept = add_curve(&mut model, &mut pool, &mut ends, reversed, &mut dec).unwrap();
                assert_eq!(pool[kept], pool[a]);
            }
        });
        assert!(!work.exhausted);
    }
}
