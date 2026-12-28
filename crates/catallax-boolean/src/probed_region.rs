//! A surface probe follows a section through the query to its first
//! transverse boundary hit. Incidence, arc membership and order all use
//! the earlier pieces' public predicates.

use crate::geometry::{
    coincident, natural_ends, on_arc, oriented, product, refusal, sign, undecided,
};
use crate::region::Location;
use catallax_intersect::{
    Component, CurveForm, CurveSurface, Cyclic, SurfacePair, curve_form, curve_is_closed,
    cyclic_order, intersect_curve_surface, intersect_surfaces, on_curve, order_on_curve,
    tangent_at,
};
use catallax_numbers::{
    Decider, Fact, FactBook, FactKind, FactOrigin, Outcome, Refusal, Sign, StrictOrder, ZeroProof,
};
use catallax_shapes::{
    Cone, Curve, CurveId, GeomKey, MeetOf, Plane, Point3, PointDef, PointId, RVector3, Ray,
    SplineSupport, Surface, SurfaceId, Vector3,
};
use catallax_topology::{EdgeId, FaceId, Loop, Model, Sense};
use std::collections::{BTreeMap, BTreeSet};

const PROBE_CONSTRUCTION: &str = "boolean.surface-probe";
const GENERATOR_CONSTRUCTION: &str = "boolean.cone-generator-probe";

fn plane_through(
    model: &mut Model,
    incident: GeomKey,
    origin: Point3,
    normal: Vector3,
    dec: &mut Decider,
) -> Result<Option<SurfaceId>, Refusal> {
    if sign(&normal.norm_squared(), dec, "boolean.classify-ambiguous")? == Sign::Zero {
        return Ok(None);
    }
    let reference = crate::geometry::perpendicular(&normal, dec, "boolean.classify-ambiguous")?;
    let surface = model
        .geom_mut()
        .add_surface(Surface::Plane(Plane::new(origin, normal, reference, dec)?));
    // Every caller constructs the plane through this point or curve exactly.
    model.geom_mut().record_fact(Fact {
        kind: FactKind::Incident,
        a: incident,
        b: GeomKey::Surface(surface),
        at: None,
        origin: FactOrigin::Construction(PROBE_CONSTRUCTION),
    });
    Ok(Some(surface))
}
// Probe geometry: the planes a probe constructs, and the sections those
// planes cut. Curves a plane was constructed through stay inputs. Each test
// reads only the facts that name its subject.
fn probe_plane(facts: &FactBook<GeomKey>, surface: SurfaceId) -> bool {
    facts
        .facts_about(GeomKey::Surface(surface))
        .iter()
        .any(|fact| {
            fact.origin == FactOrigin::Construction(PROBE_CONSTRUCTION)
                && fact.b == GeomKey::Surface(surface)
        })
}
fn probe_section(facts: &FactBook<GeomKey>, curve: CurveId) -> bool {
    let about = facts.facts_about(GeomKey::Curve(curve));
    if about
        .iter()
        .any(|fact| fact.origin == FactOrigin::Construction(GENERATOR_CONSTRUCTION))
    {
        return true;
    }
    let input = about.iter().any(|fact| {
        fact.origin == FactOrigin::Construction(PROBE_CONSTRUCTION)
            && fact.a == GeomKey::Curve(curve)
    });
    !input
        && about.iter().any(|fact| match (fact.kind, fact.a, fact.b) {
            (FactKind::Incident, GeomKey::Curve(c), GeomKey::Surface(surface)) => {
                c == curve && probe_plane(facts, surface)
            }
            _ => false,
        })
}
fn boundary(model: &Model, face: FaceId) -> Vec<(EdgeId, Sense)> {
    let mut uses: BTreeMap<EdgeId, i32> = BTreeMap::new();
    for &l in &model.face(face).loops {
        if let Loop::Coedges(cs) = model.loop_(l) {
            for &c in cs {
                let c = model.coedge(c);
                *uses.entry(c.edge).or_default() += if c.sense == Sense::Same { 1 } else { -1 };
            }
        }
    }
    uses.into_iter()
        .filter_map(|(edge, count)| {
            if count > 0 {
                Some((edge, Sense::Same))
            } else if count < 0 {
                Some((edge, Sense::Reversed))
            } else {
                None
            }
        })
        .collect()
}
fn winding_edge(model: &Model, edge: EdgeId) -> bool {
    model.coedges_of_edge(edge).into_iter().any(|coedge| {
        model.owner_of_coedge(coedge).is_some_and(|(_, face)| {
            matches!(
                model.geom().surface(model.face(face).surface),
                Surface::BSpline(
                    SplineSupport::RollingSaddle(_)
                        | SplineSupport::RollingSphere(_)
                        | SplineSupport::SplineFillet(_)
                )
            )
        })
    })
}
/// How a probe curve on the face's carrier is followed from the point.
#[derive(Clone, Copy)]
enum Follow {
    /// A section of a probe surface, to its first crossing after the point.
    Section(SurfaceId),
    /// A ray on the carrier, to its nearest crossing after the point or,
    /// followed backward, before it.
    Ray { backward: bool },
}
/// What following a probe curve on the face's carrier found.
enum Probe {
    /// The first transverse boundary crossing after the point places it.
    Located(Location),
    /// The curve meets the boundary, but not in a way that places the point.
    Unsettled,
    /// No point of the curve lies on a boundary arc.
    Clear,
}
fn first_hit(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    follow: Follow,
    curve: CurveId,
    edges: &[(EdgeId, Sense)],
    dec: &mut Decider,
) -> Result<Probe, Refusal> {
    let backward = matches!(follow, Follow::Ray { backward: true });
    // The order along an open curve of the crossings to follow: after the
    // point, or before it when following the curve backward.
    let ahead = if backward {
        StrictOrder::Greater
    } else {
        StrictOrder::Less
    };
    let line = matches!(
        curve_form(model.geom(), curve, dec)?,
        CurveForm::Line { .. }
    );
    let open = !curve_is_closed(model.geom(), curve, dec)?;
    let f = model.face(face).clone();
    let mut first: Option<(PointId, Sign)> = None;
    // Whether any point of the curve lies on a boundary arc.
    let mut met = false;
    for &(edge_id, use_sense) in edges {
        let edge = model.edge(edge_id).clone();
        let (from, to) = natural_ends(model, edge_id);
        // These boundaries have certified traces but no curve-pair probe solver.
        if winding_edge(model, edge_id) {
            return Ok(Probe::Unsettled);
        }
        let hits = if line {
            // A generator already lies on the face. Intersect that line with
            // the boundary carrier instead of solving the branch against the
            // entire probe plane, which unnecessarily produces a quartic.
            match crate::curve_pair::meetings(model, curve, edge.curve, dec).map_err(
                |mut error| {
                    if error.code == "boolean.imprint-ambiguous" {
                        error.code = "boolean.classify-ambiguous";
                    }
                    error
                },
            )? {
                crate::curve_pair::Meetings::Coincident
                | crate::curve_pair::Meetings::Covered(_) => return Ok(Probe::Unsettled),
                crate::curve_pair::Meetings::Points(points) => points,
            }
        } else {
            let Follow::Section(probe_surface) = follow else {
                return Ok(Probe::Unsettled);
            };
            let answer = intersect_curve_surface(model.geom_mut(), edge.curve, probe_surface, dec)?;
            if !answer.marks.is_empty() {
                return Err(refusal(
                    "boolean.classify-ambiguous",
                    "surface probe required unresolved curve incidence",
                ));
            }
            match answer.value {
                CurveSurface::Disjoint => continue,
                CurveSurface::Contained => return Ok(Probe::Unsettled),
                CurveSurface::Meets(hits) => {
                    hits.into_iter().map(|candidate| candidate.point).collect()
                }
            }
        };
        for hit in hits {
            if !coincident(
                on_curve(model.geom(), curve, hit, dec),
                "boolean.classify-ambiguous",
            )? || !on_arc(
                model,
                edge.curve,
                from,
                to,
                hit,
                dec,
                "boolean.classify-ambiguous",
            )? {
                continue;
            }
            met = true;
            if crate::geometry::same_point(model, point, hit, dec, "boolean.classify-ambiguous")? {
                return Ok(Probe::Located(Location::Boundary));
            }
            let mut vertex = false;
            for endpoint in [from, to].into_iter().flatten() {
                if crate::geometry::same_point(
                    model,
                    endpoint,
                    hit,
                    dec,
                    "boolean.classify-ambiguous",
                )? {
                    vertex = true;
                    break;
                }
            }
            if vertex {
                return Ok(Probe::Unsettled);
            }
            if open {
                match order_on_curve(model.geom(), curve, point, hit, dec) {
                    Outcome::Proven(order) if order == ahead => {}
                    Outcome::Proven(_) => continue,
                    Outcome::ProvenCoincident(_) => return Ok(Probe::Located(Location::Boundary)),
                    Outcome::NotExact(n) => {
                        return Err(undecided("boolean.classify-ambiguous", n));
                    }
                    Outcome::Refused(e) => return Err(e),
                }
            }
            let probe_tangent = tangent_at(model.geom(), curve, hit, dec)?[0].clone();
            let boundary_tangent = oriented(
                &tangent_at(model.geom(), edge.curve, hit, dec)?[1],
                product(edge.sense, use_sense),
            );
            let normal = oriented(&model.geom().normal(f.surface, hit, dec)?, f.sense);
            let crossing = sign(
                &probe_tangent.dot(&normal.cross(&boundary_tangent)),
                dec,
                "boolean.classify-ambiguous",
            )?;
            if crossing == Sign::Zero {
                continue;
            }
            // Followed backward, the curve crosses the other way.
            let crossing = match (backward, crossing) {
                (true, Sign::Positive) => Sign::Negative,
                (true, Sign::Negative) => Sign::Positive,
                (_, crossing) => crossing,
            };
            let earlier = if let Some((previous, _)) = first {
                if crate::geometry::same_point(
                    model,
                    previous,
                    hit,
                    dec,
                    "boolean.classify-ambiguous",
                )? {
                    return Ok(Probe::Unsettled);
                }
                if open {
                    match order_on_curve(model.geom(), curve, hit, previous, dec) {
                        Outcome::Proven(order) => order == ahead,
                        Outcome::ProvenCoincident(_) => return Ok(Probe::Unsettled),
                        Outcome::NotExact(n) => {
                            return Err(undecided("boolean.classify-ambiguous", n));
                        }
                        Outcome::Refused(e) => return Err(e),
                    }
                } else {
                    match cyclic_order(model.geom(), curve, [point, hit, previous], dec) {
                        Outcome::Proven(Cyclic::Forward) => true,
                        Outcome::Proven(Cyclic::Backward) => false,
                        Outcome::ProvenCoincident(_) => return Ok(Probe::Unsettled),
                        Outcome::NotExact(n) => {
                            return Err(undecided("boolean.classify-ambiguous", n));
                        }
                        Outcome::Refused(e) => return Err(e),
                    }
                }
            } else {
                true
            };
            if earlier {
                first = Some((hit, crossing));
            }
        }
    }
    Ok(match first {
        Some((_, Sign::Negative)) => Probe::Located(Location::Inside),
        Some(_) => Probe::Located(Location::Outside),
        None if met => Probe::Unsettled,
        None => Probe::Clear,
    })
}
fn try_surface(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    surface: SurfaceId,
    edges: &[(EdgeId, Sense)],
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    if !matches!(model.geom().surface(surface), Surface::Plane(_)) {
        return Ok(None);
    }
    let face_surface = model.face(face).surface;
    let pair = intersect_surfaces(model.geom_mut(), face_surface, surface, dec)?;
    if !pair.marks.is_empty() {
        return Err(refusal(
            "boolean.classify-ambiguous",
            "surface probe section required an unresolved decision",
        ));
    }
    let SurfacePair::Meets(parts) = pair.value else {
        return Ok(None);
    };
    if let [Component::Curve { curve, .. }] = parts.as_slice()
        && model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Point(point),
            GeomKey::Surface(face_surface),
        )
        && model.geom().facts().holds(
            FactKind::Incident,
            GeomKey::Point(point),
            GeomKey::Surface(surface),
        )
    {
        // The unmarked pair exhausts the common zero set. With one component,
        // both surface incidences identify its curve, without eliminating a
        // second algebraic coordinate representation of the same point.
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Point(point),
            b: GeomKey::Curve(*curve),
            at: None,
            origin: FactOrigin::Proof(ZeroProof::Algebraic),
        });
    }
    for part in parts {
        if let Component::Curve { curve, .. } = part
            && coincident(
                on_curve(model.geom(), curve, point, dec),
                "boolean.classify-ambiguous",
            )?
            && let Probe::Located(location) = first_hit(
                model,
                face,
                point,
                Follow::Section(surface),
                curve,
                edges,
                dec,
            )?
        {
            return Ok(Some(location));
        }
    }
    Ok(None)
}
fn known(model: &Model, point: PointId) -> (Vec<SurfaceId>, Vec<CurveId>) {
    let facts = model.geom().facts();
    let mut surfaces = Vec::new();
    let mut curves = Vec::new();
    if let PointDef::Meet(m) = model.geom().point(point) {
        match &m.of {
            MeetOf::Surfaces(s) => surfaces.extend(s),
            MeetOf::CurveSurface(c, s) => {
                curves.push(*c);
                surfaces.push(*s);
            }
            MeetOf::Curves(a, b) => curves.extend([a, b]),
        }
    }
    for fact in model.geom().facts().facts_about(GeomKey::Point(point)) {
        if fact.kind == FactKind::Incident && fact.a == GeomKey::Point(point) {
            match fact.b {
                GeomKey::Curve(c) => curves.push(c),
                GeomKey::Surface(s) => surfaces.push(s),
                _ => {}
            }
        }
    }
    // Keep proof facts, but do not feed derived probe geometry back into the
    // next query's seed set. Its field can be more expensive than the carrier's.
    curves.retain(|&curve| !probe_section(facts, curve));
    let mut seen = BTreeSet::new();
    let mut index = 0;
    while index < curves.len() {
        let curve = curves[index];
        index += 1;
        if !seen.insert(curve) {
            continue;
        }
        if let Curve::Intersection(c) = model.geom().curve(curve) {
            surfaces.extend(c.surfaces);
        }
        for fact in model.geom().facts().facts_about(GeomKey::Curve(curve)) {
            if fact.kind == FactKind::Incident
                && fact.a == GeomKey::Curve(curve)
                && let GeomKey::Surface(s) = fact.b
            {
                surfaces.push(s);
            }
            if fact.kind == FactKind::Coincident {
                let other = if fact.a == GeomKey::Curve(curve) {
                    fact.b
                } else {
                    fact.a
                };
                if let GeomKey::Curve(c) = other
                    && !seen.contains(&c)
                    && !probe_section(facts, c)
                {
                    curves.push(c);
                }
            }
        }
    }
    surfaces.retain(|&surface| !probe_plane(facts, surface));
    surfaces.sort();
    surfaces.dedup();
    curves.sort();
    curves.dedup();
    (surfaces, curves)
}

/// A point where the face's carrier has no normal. On a cone that is the
/// apex, where no tangent plane exists, but every plane through the axis
/// cuts the carrier along generators through the apex. A first boundary hit
/// along one of them places the apex. A plane whose generators need an
/// algebraic direction proves nothing, so the next one is tried.
fn apex(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    p: &Point3,
    edges: &[(EdgeId, Sense)],
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let Surface::Cone(cone) = model.geom().surface(model.face(face).surface).clone() else {
        return Ok(None);
    };
    let mut normals: Vec<Vector3> = (0..3)
        .map(|axis| cone.axis.cross(&crate::geometry::unit(axis)))
        .collect();
    normals.push(cone.ref_dir.clone());
    normals.push(cone.axis.cross(&cone.ref_dir));
    for normal in normals {
        let surface = match plane_through(model, GeomKey::Point(point), p.clone(), normal, dec) {
            Ok(Some(surface)) => surface,
            Ok(None) => continue,
            Err(error) => return Err(error),
        };
        match try_surface(model, face, point, surface, edges, dec) {
            Ok(Some(location)) => return Ok(Some(location)),
            Ok(None) => {}
            Err(error) if error.code == "intersect.algebraic-direction-required" => {}
            Err(error) => return Err(error),
        }
    }
    Ok(None)
}

/// Locates a point of a cone face along the ray from the apex through the
/// point, which lies on the cone. Each boundary carrier then meets a ray. A plane section through a point of a cone that has no
/// rational definition has coefficients in the point's field, and following
/// it costs a polynomial system with those coefficients per boundary carrier.
/// The apex itself has no such ray; `apex` probes it.
///
/// A ray that meets no boundary arc places the point outside: the face is
/// bounded, so from a point inside it the ray would leave it through the
/// boundary.
fn generator(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    p: &Point3,
    cone: &Cone,
    edges: &[(EdgeId, Sense)],
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let outward = p.minus(&cone.apex);
    if sign(&outward.norm_squared(), dec, "boolean.classify-ambiguous")? == Sign::Zero {
        return Ok(None);
    }
    let ray = model
        .geom_mut()
        .add_curve(Curve::Ray(Ray::new(cone.apex.clone(), outward, dec)?));
    // The ray from the apex through the point lies on the cone and holds the
    // point.
    for (a, b) in [
        (
            GeomKey::Curve(ray),
            GeomKey::Surface(model.face(face).surface),
        ),
        (GeomKey::Point(point), GeomKey::Curve(ray)),
    ] {
        model.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction(GENERATOR_CONSTRUCTION),
        });
    }
    // Away from the apex first, then towards it: the nearest transverse
    // crossing on either side places the point.
    for backward in [false, true] {
        match first_hit(
            model,
            face,
            point,
            Follow::Ray { backward },
            ray,
            edges,
            dec,
        )? {
            Probe::Located(location) => return Ok(Some(location)),
            Probe::Clear => return Ok(Some(Location::Outside)),
            Probe::Unsettled => {}
        }
    }
    Ok(None)
}

pub(crate) fn locate(
    model: &mut Model,
    face: FaceId,
    point: PointId,
    dec: &mut Decider,
) -> Result<Option<Location>, Refusal> {
    let edges = boundary(model, face);
    if edges.is_empty() {
        return Ok(Some(Location::Inside));
    }
    if crate::spline_fillet::borders_fillet(model, face) {
        return Ok(None);
    }
    let (surfaces, curves) = known(model, point);
    for surface in surfaces {
        if !coincident(
            model
                .geom()
                .same_surface(surface, model.face(face).surface, dec),
            "boolean.classify-ambiguous",
        )? && let Some(location) = try_surface(model, face, point, surface, &edges, dec)?
        {
            return Ok(Some(location));
        }
    }
    let position = model.geom().position(point);
    let exact_probe = position.as_rational().is_some()
        || !model
            .geom()
            .surface(model.face(face).surface)
            .has_rational_definition();
    let attempts = crate::geometry::DIRECTION_ATTEMPTS
        .min((edges.len() as u32).saturating_mul(4).saturating_add(4));
    if exact_probe {
        let p = position;
        let axial = match model.geom().surface(model.face(face).surface) {
            Surface::Cylinder(c) => Some((c.origin.clone(), c.axis.clone())),
            Surface::EllipticCylinder(c) => Some((c.origin.clone(), c.axis.clone())),
            _ => None,
        };
        if let Some((origin, axis)) = axial {
            let normal = axis.cross(&p.minus(&origin));
            if let Some(surface) = plane_through(model, GeomKey::Point(point), origin, normal, dec)?
                && let Some(location) = try_surface(model, face, point, surface, &edges, dec)?
            {
                return Ok(Some(location));
            }
        }
        if let Surface::Cone(cone) = model.geom().surface(model.face(face).surface)
            && !model
                .geom()
                .surface(model.face(face).surface)
                .has_rational_definition()
        {
            let cone = cone.clone();
            if let Some(location) = generator(model, face, point, &p, &cone, &edges, dec)? {
                return Ok(Some(location));
            }
        }
        let normal = model
            .geom()
            .surface(model.face(face).surface)
            .normal_at(&p, dec)?;
        let Some(u) = crate::geometry::transverse(&normal, dec, "boolean.classify-ambiguous")?
        else {
            return apex(model, face, point, &p, &edges, dec);
        };
        let v = normal.cross(&u);
        for index in 0..attempts {
            let (a, b) = crate::geometry::probe_parameters(index);
            let n = u.plus(&v.scaled(&a.into())).plus(&normal.scaled(&b.into()));
            if let Some(surface) = plane_through(model, GeomKey::Point(point), p.clone(), n, dec)?
                && let Some(location) = try_surface(model, face, point, surface, &edges, dec)?
            {
                return Ok(Some(location));
            }
        }
    } else {
        for curve in curves {
            match model.geom().curve(curve).clone() {
                Curve::Line(line) => {
                    for index in 0..attempts {
                        let (a, b) = crate::geometry::probe_parameters(index);
                        let direction = RVector3::new(crate::geometry::r(1), a, b).to_real();
                        let normal = line.dir.cross(&direction);
                        if let Some(surface) = plane_through(
                            model,
                            GeomKey::Curve(curve),
                            line.origin.clone(),
                            normal,
                            dec,
                        )? && let Some(location) =
                            try_surface(model, face, point, surface, &edges, dec)?
                        {
                            return Ok(Some(location));
                        }
                    }
                }
                Curve::Circle(c) => {
                    if let Some(surface) =
                        plane_through(model, GeomKey::Curve(curve), c.center, c.normal, dec)?
                        && let Some(location) =
                            try_surface(model, face, point, surface, &edges, dec)?
                    {
                        return Ok(Some(location));
                    }
                }
                Curve::Ellipse(c) => {
                    if let Some(surface) =
                        plane_through(model, GeomKey::Curve(curve), c.center, c.normal, dec)?
                        && let Some(location) =
                            try_surface(model, face, point, surface, &edges, dec)?
                    {
                        return Ok(Some(location));
                    }
                }
                _ => {}
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geometry::unit;
    use catallax_numbers::{Rational, StrictSign};
    use catallax_shapes::{Pose, RPoint3};

    #[test]
    fn auxiliary_probe_history_does_not_spend_the_next_query_allowance() {
        let mut original = Model::new();
        let body = catallax_topology::cylinder(
            &mut original,
            Rational::one(),
            Rational::from_i64(2),
            &Pose::identity(),
        )
        .unwrap();
        let face = original
            .faces_of_body(body)
            .into_iter()
            .find(|face| {
                matches!(
                    original.geom().surface(original.face(*face).surface),
                    Surface::Cylinder(_)
                )
            })
            .unwrap();
        let position = RPoint3::new(Rational::one(), Rational::zero(), Rational::one()).to_real();
        let point = original
            .geom_mut()
            .add_point(PointDef::Explicit(position.clone()));
        let mut cold = original.clone();
        let (answer, work) = catallax_numbers::with_operation_budget(u64::MAX, || {
            locate(&mut cold, face, point, &mut Decider::default())
        });
        assert_eq!(answer.unwrap(), Some(Location::Inside));
        let mut warm = original;
        for n in 1..=4 {
            plane_through(
                &mut warm,
                GeomKey::Point(point),
                position.clone(),
                RVector3::new(Rational::one(), Rational::from_i64(n), Rational::one()).to_real(),
                &mut Decider::default(),
            )
            .unwrap()
            .unwrap();
        }
        let (answer, warm_work) = catallax_numbers::with_operation_budget(work.used, || {
            locate(&mut warm, face, point, &mut Decider::default())
        });
        assert!(
            !warm_work.exhausted,
            "auxiliary history consumed the query allowance"
        );
        assert_eq!(answer.unwrap(), Some(Location::Inside));
    }

    #[test]
    fn multi_component_probe_does_not_infer_a_branch() {
        for x in [-1, 1] {
            let mut model = Model::new();
            let body = catallax_topology::cylinder(
                &mut model,
                Rational::one(),
                Rational::from_i64(2),
                &Pose::identity(),
            )
            .unwrap();
            let face = model
                .faces_of_body(body)
                .into_iter()
                .find(|face| {
                    matches!(
                        model.geom().surface(model.face(*face).surface),
                        Surface::Cylinder(_)
                    )
                })
                .unwrap();
            let carrier = model.face(face).surface;
            let position = RPoint3::new(Rational::from_i64(x), Rational::zero(), Rational::one());
            let point = model
                .geom_mut()
                .add_point(PointDef::Explicit((position.clone()).into()));
            let mut dec = Decider::default();
            let Outcome::ProvenCoincident(proof) = model.geom().side(carrier, point, &mut dec)
            else {
                panic!("the rational query lies on the cylinder");
            };
            model.geom_mut().record_fact(Fact {
                kind: FactKind::Incident,
                a: GeomKey::Point(point),
                b: GeomKey::Surface(carrier),
                at: None,
                origin: FactOrigin::Proof(proof.proof),
            });
            let plane = plane_through(
                &mut model,
                GeomKey::Point(point),
                RPoint3::new(Rational::zero(), Rational::zero(), Rational::zero()).into(),
                unit(1),
                &mut dec,
            )
            .unwrap()
            .unwrap();
            let edges = boundary(&model, face);
            assert!(matches!(
                try_surface(&mut model, face, point, plane, &edges, &mut dec).unwrap(),
                Some(Location::Inside)
            ));
            let generators: BTreeSet<_> = model
                .geom()
                .facts()
                .iter()
                .filter_map(|fact| match fact.a {
                    GeomKey::Curve(curve) if fact.kind == FactKind::Incident => Some(curve),
                    _ => None,
                })
                .filter(|curve| {
                    model.geom().facts().holds(
                        FactKind::Incident,
                        GeomKey::Curve(*curve),
                        GeomKey::Surface(carrier),
                    ) && model.geom().facts().holds(
                        FactKind::Incident,
                        GeomKey::Curve(*curve),
                        GeomKey::Surface(plane),
                    )
                })
                .collect();
            let mut memberships = BTreeSet::new();
            for curve in generators {
                let CurveForm::Line { origin, dir } =
                    curve_form(model.geom(), curve, &mut dec).unwrap()
                else {
                    panic!("a meridian cuts a cylinder in two generators");
                };
                let distance = position.to_real().minus(&origin).cross(&dir).norm_squared();
                let on = match dec.sign(&distance) {
                    Outcome::ProvenCoincident(_) => true,
                    Outcome::Proven(StrictSign::Positive) => false,
                    other => panic!("line distance must be decided exactly: {other:?}"),
                };
                let got = on_curve(model.geom(), curve, point, &mut dec);
                assert!(
                    matches!(
                        (on, got),
                        (true, Outcome::ProvenCoincident(_)) | (false, Outcome::Proven(_))
                    ),
                    "a parent-surface fact must not choose the wrong component"
                );
                memberships.insert(on);
            }
            assert_eq!(memberships, BTreeSet::from([false, true]));
        }
    }
}
