//! Proofs that a fillet radius is too large for its edge.
//!
//! A proof finds the first failure of the selected edge's strict regular
//! contact conditions, or shows that a contact lies wholly outside its face.
//! A singular contact can still have centres and need topology continuation.
//! Each proof gives the radius at which its contact condition first fails.
//! Native offset constraints can refuse an impossible radius before walking.
//! Other proofs relabel failed constructions without changing what builds.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{Curve, Cylinder, Line, Plane, Point3, Surface, Vector3};
use catallax_topology::{BodyId, EdgeId, FaceId, Loop, Model, Sense};

use crate::{
    fillet::{FilletDefinition, RADIUS_TOO_LARGE, too_large},
    fillet_build::chains::ChainEdge,
    profile::sign,
};

type Uses = BTreeMap<EdgeId, Vec<(FaceId, Sense)>>;

const NO_CENTRE: &str = "no ball of this radius rolls along the edge against both faces";
const NO_CONTACT: &str = "the ball of this radius cannot touch one face of the edge";

pub(crate) fn named_contact(mut refusal: Refusal, model: &Model, faces: [FaceId; 2]) -> Refusal {
    if refusal.code == RADIUS_TOO_LARGE {
        let names = faces.map(|face| model.face_origins(face));
        crate::fillet::append_radius_context(
            &mut refusal,
            &format!(
                "; limiting contact supports {}",
                serde_json::to_string(&names).expect("face origins serialize")
            ),
        );
    }
    refusal
}

fn root(value: &Real) -> Real {
    value
        .as_rational()
        .and_then(|r| crate::extrude::sqrt(&r))
        .map(Real::from)
        .unwrap_or_else(|| value.sqrt())
}
fn unit(v: &Vector3) -> Vector3 {
    v.scaled(&(&Real::one() / &root(&v.norm_squared())))
}
fn toward(same: bool) -> Real {
    Real::from_i64(if same { 1 } else { -1 })
}
fn larger(a: Real, b: Real, dec: &mut Decider) -> Result<Real, Refusal> {
    Ok(if sign(&(&b - &a), dec)? == Sign::Positive {
        b
    } else {
        a
    })
}
fn smaller(a: Real, b: Real, dec: &mut Decider) -> Result<Real, Refusal> {
    Ok(if sign(&(&b - &a), dec)? == Sign::Negative {
        b
    } else {
        a
    })
}

/// A condition `start + slope r > 0` that every ball centre of radius `r` needs.
struct Affine {
    start: Real,
    slope: Real,
}
impl Affine {
    fn new(start: Real, slope: Real) -> Self {
        Self { start, slope }
    }
    /// The offset `radius - s r` of a cylinder, where `s` is 1 when the ball
    /// sits inside it.
    fn offset(cylinder: &Cylinder, inside: &Real) -> Self {
        Self::new(cylinder.radius(), -inside)
    }
}

/// The radius at which the first condition fails, when every condition holds
/// strictly at radius zero, so on the whole interval below it.
fn first_failure(conditions: &[Affine], dec: &mut Decider) -> Result<Option<Real>, Refusal> {
    let mut limit: Option<Real> = None;
    for condition in conditions {
        if sign(&condition.start, dec)? != Sign::Positive {
            return Ok(None);
        }
        if sign(&condition.slope, dec)? != Sign::Negative {
            continue;
        }
        let at = &condition.start / &(-&condition.slope);
        limit = Some(match limit {
            Some(limit) => smaller(limit, at, dec)?,
            None => at,
        });
    }
    Ok(limit)
}

/// The foot on a cylinder's axis of the normal section through a point.
fn axis_foot(cylinder: &Cylinder, at: &Point3) -> Point3 {
    cylinder.origin.plus(
        &cylinder.axis.scaled(
            &(at.minus(&cylinder.origin).dot(&cylinder.axis) / cylinder.axis.norm_squared()),
        ),
    )
}

/// The conditions on a ball centre for a straight generator between a plane
/// and a parallel cylinder: the centre lies on the plane's offset line and on
/// the cylinder's offset circle, which must cross.
fn plane_cylinder(plane: &Plane, cylinder: &Cylinder, same: [bool; 2], k: &Real) -> Vec<Affine> {
    let inside = k * &toward(same[1]);
    let outward = unit(&plane.normal).scaled(&toward(same[0]));
    let height = plane
        .origin
        .minus(&axis_foot(cylinder, &plane.origin))
        .dot(&outward);
    let radius = cylinder.radius();
    vec![
        Affine::offset(cylinder, &inside),
        // offset - across, with across = height - k r.
        Affine::new(&radius - &height, k - &inside),
        // offset + across.
        Affine::new(&radius + &height, -&(k + &inside)),
    ]
}

/// The conditions on a ball centre for a straight generator between two
/// parallel cylinders: their offset circles must cross.
fn cylinders(a: &Cylinder, b: &Cylinder, edge: &Line, same: [bool; 2], k: &Real) -> Vec<Affine> {
    let inside = same.map(|same| k * &toward(same));
    let apart = root(
        &axis_foot(b, &edge.origin)
            .minus(&axis_foot(a, &edge.origin))
            .norm_squared(),
    );
    let [ra, rb] = [a.radius(), b.radius()];
    vec![
        Affine::offset(a, &inside[0]),
        Affine::offset(b, &inside[1]),
        Affine::new(&(&ra + &rb) - &apart, -&(&inside[0] + &inside[1])),
        Affine::new(&(&apart - &ra) + &rb, &inside[0] - &inside[1]),
        Affine::new(&(&apart + &ra) - &rb, &inside[1] - &inside[0]),
    ]
}

/// The conditions on a ball centre for the ring where two nonparallel
/// cylinders cross: the offsets must cross the way the cylinders themselves
/// do, as a ring through the wide one or as one loop.
fn saddle(
    first: &Cylinder,
    second: &Cylinder,
    same: [bool; 2],
    k: &Real,
    dec: &mut Decider,
) -> Result<Vec<Affine>, Refusal> {
    let first_wide = sign(&(&first.radius_sq - &second.radius_sq), dec)? != Sign::Negative;
    let ([wide, narrow], sides) = if first_wide {
        ([first, second], same)
    } else {
        ([second, first], [same[1], same[0]])
    };
    let [sw, sn] = sides.map(|same| k * &toward(same));
    let normal = wide.axis.cross(&narrow.axis);
    let squared = normal.norm_squared();
    if sign(&squared, dec)? == Sign::Zero {
        return Ok(Vec::new());
    }
    let reach = root(&(narrow.origin.minus(&wide.origin).dot(&normal).square() / squared));
    let [rw, rn] = [wide.radius(), narrow.radius()];
    let mut conditions = vec![Affine::offset(wide, &sw), Affine::offset(narrow, &sn)];
    let clear = &(&rw - &rn) - &reach;
    if sign(&clear, dec)? == Sign::Positive {
        conditions.push(Affine::new(clear, &sn - &sw));
    } else {
        conditions.extend([
            Affine::new(&(&reach - &rw) + &rn, &sw - &sn),
            Affine::new(&(&reach + &rw) - &rn, &sn - &sw),
            Affine::new(&(&rw + &rn) - &reach, -&(&sw + &sn)),
        ]);
    }
    Ok(conditions)
}

/// The radius past which no ball centre touches both supports on their
/// material sides, when one exists. A cylinder the ball sits inside caps the
/// radius at its own; the other conditions depend on the family.
fn contact_limit(
    supports: &[Surface; 2],
    same: [bool; 2],
    edge: &Curve,
    convex: bool,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let k = Real::from_i64(if convex { 1 } else { -1 });
    let conditions = match (&supports[0], &supports[1], edge) {
        (Surface::Plane(p), Surface::Cylinder(c), Curve::Line(_)) => plane_cylinder(p, c, same, &k),
        (Surface::Cylinder(c), Surface::Plane(p), Curve::Line(_)) => {
            plane_cylinder(p, c, [same[1], same[0]], &k)
        }
        (Surface::Cylinder(a), Surface::Cylinder(b), Curve::Line(e)) => {
            cylinders(a, b, e, same, &k)
        }
        (Surface::Cylinder(a), Surface::Cylinder(b), Curve::Intersection(_)) => {
            saddle(a, b, same, &k, dec)?
        }
        _ => supports
            .iter()
            .zip(same)
            .filter_map(|(support, same)| match support {
                Surface::Cylinder(c) => Some(Affine::offset(c, &(&k * &toward(same)))),
                _ => None,
            })
            .collect(),
    };
    first_failure(&conditions, dec)
}

struct RollingContactLimit {
    radius: Real,
    supports: [FaceId; 2],
    contact: Option<(FaceId, Point3)>,
    cause: &'static str,
}

fn material_side(
    model: &Model,
    source: &ChainEdge,
    at: &Point3,
    tangent: &Vector3,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let outward = |face: FaceId, dec: &mut Decider| -> Result<Vector3, Refusal> {
        let definition = model.face(face);
        Ok(model
            .geom()
            .surface(definition.surface)
            .normal_at(at, dec)?
            .scaled(&toward(definition.sense == Sense::Same)))
    };
    let turn = sign(
        &outward(source.faces[0], dec)?
            .cross(&outward(source.faces[1], dec)?)
            .dot(tangent),
        dec,
    )?;
    if turn == Sign::Zero {
        return Ok(None);
    }
    let use_sense = model
        .face(source.faces[0])
        .loops
        .iter()
        .find_map(|boundary| {
            let Loop::Coedges(uses) = model.loop_(*boundary) else {
                return None;
            };
            uses.iter().find_map(|use_id| {
                let coedge = model.coedge(*use_id);
                (coedge.edge == source.edge).then_some(coedge.sense)
            })
        })
        .ok_or_else(|| {
            Refusal::new(
                "fillet.numerical-contact",
                "the selected edge has no first-support occurrence",
            )
        })?;
    Ok(Some(toward(
        (turn == Sign::Positive) == (use_sense == Sense::Same),
    )))
}

fn generator_limit(
    model: &Model,
    source: &ChainEdge,
    requested: &Real,
    dec: &mut Decider,
) -> Result<Option<RollingContactLimit>, Refusal> {
    dec.charge_work(1)?;
    let edge = model.edge(source.edge);
    let surfaces = source
        .faces
        .map(|face| model.geom().surface(model.face(face).surface));
    let (plane, cylinder, plane_side) = match surfaces {
        [Surface::Plane(plane), Surface::Cylinder(cylinder)] => (plane, cylinder, 0),
        [Surface::Cylinder(cylinder), Surface::Plane(plane)] => (plane, cylinder, 1),
        _ => return Ok(None),
    };
    if sign(&plane.normal.dot(&cylinder.axis), dec)? != Sign::Zero {
        return Ok(None);
    }
    let (Some(start), Some(end)) = (edge.start, edge.end) else {
        return Ok(None);
    };
    let start = model.geom().position(model.vertex(start).point);
    let end = model.geom().position(model.vertex(end).point);
    let same = source
        .faces
        .map(|face| model.face(face).sense == Sense::Same);
    let Some(k) = material_side(model, source, &start, &end.minus(&start), dec)? else {
        return Ok(None);
    };
    let cylinder_side = 1 - plane_side;
    let ordered = [same[plane_side], same[cylinder_side]];
    let Some(limit) = first_failure(&plane_cylinder(plane, cylinder, ordered, &k), dec)? else {
        return Ok(None);
    };
    if sign(&(requested - &limit), dec)? == Sign::Negative {
        return Ok(None);
    }
    let radius = cylinder.radius();
    let remaining = &radius - &(&(&k * &toward(ordered[1])) * &limit);
    let normal = unit(&plane.normal).scaled(&toward(ordered[0]));
    let across = plane
        .origin
        .minus(&axis_foot(cylinder, &plane.origin))
        .dot(&normal)
        - (&k * &limit);
    let contact = if sign(&remaining, dec)? == Sign::Positive {
        let direction = sign(&across, dec)?;
        if direction == Sign::Zero {
            None
        } else {
            let middle = start.plus(
                &end.minus(&start)
                    .scaled(&Real::from(Rational::from_ratio(1, 2).unwrap())),
            );
            let radial = normal.scaled(&(&toward(direction == Sign::Positive) * &radius));
            Some(axis_foot(cylinder, &middle).plus(&radial))
        }
    } else {
        None
    };
    Ok(Some(RollingContactLimit {
        radius: limit,
        supports: source.faces,
        contact: contact.map(|point| (source.faces[cylinder_side], point)),
        cause: "no ball of this radius rolls along the edge against both faces; proof: a strict signed native offset-contact condition is nonpositive",
    }))
}

fn uses_edge(model: &Model, face: FaceId, edge: EdgeId) -> bool {
    model.face(face).loops.iter().any(|boundary| {
        let Loop::Coedges(uses) = model.loop_(*boundary) else {
            return false;
        };
        uses.iter().any(|use_id| model.coedge(*use_id).edge == edge)
    })
}

/// A shrinking circular plane-contact rail must cross the actual sharp border
/// terminating an open selection. At R-distance(axis,border) it is tangent.
/// This proves loss of that regular termination, not absence of every centre
/// or impossibility of a different topology beyond the contact.
fn rim_end_limit(
    model: &Model,
    body: BodyId,
    source: &ChainEdge,
    selected: &[EdgeId],
    requested: &Real,
    dec: &mut Decider,
) -> Result<Option<RollingContactLimit>, Refusal> {
    let edge = model.edge(source.edge);
    let (Some(start_id), Some(end_id)) = (edge.start, edge.end) else {
        return Ok(None);
    };
    if start_id == end_id {
        return Ok(None);
    }
    let open = [start_id, end_id].map(|endpoint| {
        !selected.iter().copied().any(|other| {
            let other_edge = model.edge(other);
            other != source.edge
                && (other_edge.start == Some(endpoint) || other_edge.end == Some(endpoint))
        })
    });
    if !open.into_iter().any(|value| value) {
        return Ok(None);
    }
    let surfaces = source
        .faces
        .map(|face| model.geom().surface(model.face(face).surface));
    let (plane, cylinder, plane_side) = match surfaces {
        [Surface::Plane(plane), Surface::Cylinder(cylinder)] => (plane, cylinder, 0),
        [Surface::Cylinder(cylinder), Surface::Plane(plane)] => (plane, cylinder, 1),
        _ => return Ok(None),
    };
    if sign(&plane.normal.cross(&cylinder.axis).norm_squared(), dec)? != Sign::Zero {
        return Ok(None);
    }
    let start = model.geom().position(model.vertex(start_id).point);
    let [before, after] = catallax_intersect::tangent_at(
        model.geom(),
        edge.curve,
        model.vertex(start_id).point,
        dec,
    )?;
    let tangent = if edge.sense == Sense::Same {
        after
    } else {
        before.scaled(&Real::from_i64(-1))
    };
    let Some(k) = material_side(model, source, &start, &tangent, dec)? else {
        return Ok(None);
    };
    let cylinder_side = 1 - plane_side;
    let inside = &k * &toward(model.face(source.faces[cylinder_side]).sense == Sense::Same);
    if sign(&inside, dec)? != Sign::Positive {
        return Ok(None);
    }
    let plane_face = source.faces[plane_side];
    let centre = axis_foot(cylinder, &plane.origin);
    let body_faces = model.faces_of_body(body);
    let mut first: Option<RollingContactLimit> = None;
    for (endpoint, open) in [start_id, end_id].into_iter().zip(open) {
        if !open {
            continue;
        }
        for boundary in &model.face(plane_face).loops {
            let Loop::Coedges(uses) = model.loop_(*boundary) else {
                continue;
            };
            for use_id in uses {
                dec.charge_work(1)?;
                let border_id = model.coedge(*use_id).edge;
                let border = model.edge(border_id);
                if border_id == source.edge
                    || (border.start != Some(endpoint) && border.end != Some(endpoint))
                {
                    continue;
                }
                let Curve::Line(line) = model.geom().curve(border.curve) else {
                    continue;
                };
                let line_square = line.dir.norm_squared();
                let offset = centre.minus(&line.origin);
                let point = line
                    .origin
                    .plus(&line.dir.scaled(&(&offset.dot(&line.dir) / &line_square)));
                // Use the native line, not endpoint differences carrying
                // unrelated algebraic trim roots, for the exact distance.
                let distance = root(&(&offset.cross(&line.dir).norm_squared() / &line_square));
                let (Some(a), Some(b)) = (border.start, border.end) else {
                    continue;
                };
                let a = model.geom().position(model.vertex(a).point);
                let b = model.geom().position(model.vertex(b).point);
                let direction = b.minus(&a);
                let square = direction.norm_squared();
                if sign(&square, dec)? != Sign::Positive {
                    continue;
                }
                let along = point.minus(&a).dot(&direction);
                if sign(&along, dec)? == Sign::Negative
                    || sign(&(&along - &square), dec)? == Sign::Positive
                {
                    continue;
                }
                let limit = &cylinder.radius() - &distance;
                if sign(&limit, dec)? != Sign::Positive
                    || sign(&(requested - &limit), dec)? == Sign::Negative
                {
                    continue;
                }
                let mut sharp_border = false;
                for &neighbour in &body_faces {
                    if neighbour != plane_face
                        && uses_edge(model, neighbour, border_id)
                        && sharp(model, plane_face, neighbour, border_id, dec)?
                    {
                        sharp_border = true;
                        break;
                    }
                }
                if !sharp_border {
                    continue;
                }
                if let Some(old) = &first
                    && sign(&(&limit - &old.radius), dec)? != Sign::Negative
                {
                    continue;
                }
                first = Some(RollingContactLimit {
                    radius: limit,
                    supports: source.faces,
                    contact: Some((plane_face, point)),
                    cause: "the plane-contact rail has no strict crossing of its sharp original end boundary; proof: the signed native offset-circle radius minus its finite boundary-line distance is nonpositive; continuation past this contact needs different topology",
                });
            }
        }
    }
    Ok(first)
}

fn reached_faces(
    model: &Model,
    body: BodyId,
    support: FaceId,
    point: &Point3,
    dec: &mut Decider,
) -> Result<BTreeSet<FaceId>, Refusal> {
    let body_faces = model.faces_of_body(body);
    let mut reached = BTreeSet::new();
    for boundary in &model.face(support).loops {
        let Loop::Coedges(uses) = model.loop_(*boundary) else {
            continue;
        };
        for use_id in uses {
            dec.charge_work(1)?;
            let edge_id = model.coedge(*use_id).edge;
            let edge = model.edge(edge_id);
            if !matches!(model.geom().curve(edge.curve), Curve::Line(_)) {
                continue;
            }
            let (Some(start), Some(end)) = (edge.start, edge.end) else {
                continue;
            };
            let start = model.geom().position(model.vertex(start).point);
            let end = model.geom().position(model.vertex(end).point);
            let direction = end.minus(&start);
            let square = direction.norm_squared();
            if sign(&square, dec)? != Sign::Positive {
                continue;
            }
            let delta = point.minus(&start);
            if sign(&delta.cross(&direction).norm_squared(), dec)? != Sign::Zero {
                continue;
            }
            let along = delta.dot(&direction);
            if sign(&along, dec)? == Sign::Negative
                || sign(&(&along - &square), dec)? == Sign::Positive
            {
                continue;
            }
            for &face in &body_faces {
                dec.charge_work(1)?;
                if face != support && uses_edge(model, face, edge_id) {
                    reached.insert(face);
                }
            }
        }
    }
    Ok(reached)
}

/// Checks cheap necessary offset conditions before fitting any selected strip.
/// A satisfied or unavailable proof never bypasses the general constructor.
pub(crate) fn check_rolling_contacts<'a>(
    model: &Model,
    body: BodyId,
    selected: &[EdgeId],
    sources: impl Iterator<Item = &'a ChainEdge>,
    radius: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let requested = Real::from(radius.clone());
    let mut first: Option<RollingContactLimit> = None;
    for source in sources {
        for candidate in [
            generator_limit(model, source, &requested, dec)?,
            rim_end_limit(model, body, source, selected, &requested, dec)?,
        ]
        .into_iter()
        .flatten()
        {
            let earlier = match &first {
                Some(old) => sign(&(&candidate.radius - &old.radius), dec)? == Sign::Negative,
                None => true,
            };
            if earlier {
                first = Some(candidate);
            }
        }
    }
    let Some(first) = first else {
        return Ok(());
    };
    let mut refusal = too_large(first.cause, Some(&first.radius), dec);
    if let Some((support, point)) = &first.contact {
        for face in reached_faces(model, body, *support, point, dec)? {
            crate::fillet::append_radius_context(&mut refusal, &format!("; reaches face {face:?}"));
        }
    }
    Err(named_contact(refusal, model, first.supports))
}

/// Relabels a failed strip at or beyond its first strict contact limit.
/// Edge and radius validation keep their own codes.
pub(crate) fn contact(
    refusal: Refusal,
    supports: &[Surface; 2],
    same: [bool; 2],
    edge: &Curve,
    radius: &Real,
    convex: bool,
    dec: &mut Decider,
) -> Refusal {
    if matches!(
        refusal.code,
        "fillet.invalid-edge" | "fillet.non-positive-radius" | RADIUS_TOO_LARGE
    ) {
        return refusal;
    }
    let proof = (|| -> Result<Option<(Real, Sign)>, Refusal> {
        let Some(limit) = contact_limit(supports, same, edge, convex, dec)? else {
            return Ok(None);
        };
        let position = sign(&(radius - &limit), dec)?;
        Ok((position != Sign::Negative).then_some((limit, position)))
    })();
    match proof {
        Ok(Some((limit, Sign::Zero))) => too_large(
            "the ball reaches this edge's regular contact limit; proof: a strict affine offset-contact condition reaches zero",
            Some(&limit),
            dec,
        ),
        Ok(Some((limit, _))) => too_large(
            &format!("{NO_CENTRE}; proof: a strict affine offset-contact condition is negative"),
            Some(&limit),
            dec,
        ),
        _ => refusal,
    }
}

/// A point of an edge: its start, or a point of a closed conic.
fn point_on(model: &Model, edge: EdgeId) -> Option<Point3> {
    let e = model.edge(edge);
    if let Some(start) = e.start {
        return Some(model.geom().position(model.vertex(start).point));
    }
    match model.geom().curve(e.curve) {
        Curve::Circle(c) => Some(c.center.plus(&unit(&c.ref_dir).scaled(&root(&c.radius_sq)))),
        Curve::Ellipse(c) => Some(
            c.center
                .plus(&unit(&c.major_dir).scaled(&root(&c.major_sq))),
        ),
        _ => None,
    }
}

/// Whether a face meets its neighbour across an edge at a fixed nonzero
/// angle, so a contact leaving the face cannot continue smoothly onto the
/// neighbour. Only pairs whose angle cannot reach zero part way along the
/// edge are decided from one point; others prove nothing.
fn sharp(
    model: &Model,
    face: FaceId,
    other: FaceId,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [a, b] = [face, other].map(|f| model.geom().surface(model.face(f).surface));
    let curve = model.geom().curve(model.edge(edge).curve);
    let fixed = match (a, b) {
        (Surface::Plane(_), Surface::Plane(_)) => true,
        (Surface::Plane(_), Surface::Cylinder(_)) | (Surface::Cylinder(_), Surface::Plane(_)) => {
            matches!(curve, Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_))
        }
        (Surface::Cylinder(_), Surface::Cylinder(_)) => matches!(curve, Curve::Line(_)),
        _ => false,
    };
    let Some(at) = point_on(model, edge).filter(|_| fixed) else {
        return Ok(false);
    };
    let [na, nb] = [a.normal_at(&at, dec)?, b.normal_at(&at, dec)?];
    Ok(sign(&na.cross(&nb).norm_squared(), dec)? != Sign::Zero)
}

/// The edges bounding a face, or `None` when the face has no edge loop or a
/// neighbour may continue it smoothly.
fn boundary(
    model: &Model,
    uses: &Uses,
    face: FaceId,
    selected: EdgeId,
    dec: &mut Decider,
) -> Result<Option<Vec<EdgeId>>, Refusal> {
    let loops = &model.face(face).loops;
    if loops.is_empty() {
        return Ok(None);
    }
    let mut edges = Vec::new();
    for lp in loops {
        let Loop::Coedges(coedges) = model.loop_(*lp) else {
            return Ok(None);
        };
        for coedge in coedges {
            let edge = model.coedge(*coedge).edge;
            edges.push(edge);
            if edge == selected {
                continue;
            }
            let Some(incident) = uses.get(&edge) else {
                return Ok(None);
            };
            for (other, _) in incident {
                if *other != face && !sharp(model, face, *other, edge, dec)? {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(edges))
}

/// An upper bound of `(p - origin) . w` over a face's boundary edges, which
/// bounds it over the face: a linear function has no maximum inside a plane
/// region, nor inside a cylinder region when `w` runs along the axis.
fn highest(
    model: &Model,
    edges: &[EdgeId],
    origin: &Point3,
    w: &Vector3,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let f = |p: &Point3| p.minus(origin).dot(w);
    let mut best: Option<Real> = None;
    for edge in edges {
        let e = model.edge(*edge);
        let value = match model.geom().curve(e.curve) {
            Curve::Line(_) => {
                let (Some(start), Some(end)) = (e.start, e.end) else {
                    return Ok(None);
                };
                let [a, b] = [start, end].map(|v| f(&model.geom().position(model.vertex(v).point)));
                larger(a, b, dec)?
            }
            Curve::Circle(c) => {
                let n = c.normal.dot(w);
                let across = &w.norm_squared() - &(n.square() / c.normal.norm_squared());
                let centre = f(&c.center);
                if sign(&across, dec)? == Sign::Zero {
                    centre
                } else {
                    &centre + &(&root(&c.radius_sq) * &root(&across))
                }
            }
            Curve::Ellipse(c) => &f(&c.center) + &(&root(&c.major_sq) * &root(&w.norm_squared())),
            _ => return Ok(None),
        };
        best = Some(match best {
            Some(best) => larger(best, value, dec)?,
            None => value,
        });
    }
    Ok(best)
}

/// Lower and upper bounds of the distance from `centre` to a face's boundary
/// edges.
fn distances(
    model: &Model,
    edges: &[EdgeId],
    centre: &Point3,
    dec: &mut Decider,
) -> Result<Option<(Real, Real)>, Refusal> {
    let mut bounds: Option<(Real, Real)> = None;
    for edge in edges {
        let e = model.edge(*edge);
        let (low, high) = match model.geom().curve(e.curve) {
            Curve::Line(_) => {
                let (Some(start), Some(end)) = (e.start, e.end) else {
                    return Ok(None);
                };
                let [a, b] = [start, end].map(|v| model.geom().position(model.vertex(v).point));
                let along = b.minus(&a);
                let offset = centre.minus(&a);
                let foot = offset.dot(&along);
                let length_sq = along.norm_squared();
                let nearest_sq = if sign(&foot, dec)? != Sign::Positive {
                    offset.norm_squared()
                } else if sign(&(&foot - &length_sq), dec)? != Sign::Negative {
                    centre.minus(&b).norm_squared()
                } else {
                    offset.norm_squared() - foot.square() / length_sq
                };
                let far_sq = larger(offset.norm_squared(), centre.minus(&b).norm_squared(), dec)?;
                (root(&nearest_sq), root(&far_sq))
            }
            Curve::Circle(c) => {
                let d = root(&c.center.minus(centre).norm_squared());
                let r = root(&c.radius_sq);
                let gap = &d - &r;
                let low = if sign(&gap, dec)? == Sign::Negative {
                    -&gap
                } else {
                    gap
                };
                (low, &d + &r)
            }
            Curve::Ellipse(c) => {
                let d = root(&c.center.minus(centre).norm_squared());
                let a = root(&c.major_sq);
                (&d - &a, &d + &a)
            }
            _ => return Ok(None),
        };
        bounds = Some(match bounds {
            Some((lo, hi)) => (smaller(lo, low, dec)?, larger(hi, high, dec)?),
            None => (low, high),
        });
    }
    Ok(bounds)
}

/// A proof that one contact misses its face, with the radius past which it
/// does when the contact moves linearly with the radius.
fn misses(
    model: &mut Model,
    uses: &Uses,
    selected: EdgeId,
    face: FaceId,
    index: usize,
    definition: &FilletDefinition,
    dec: &mut Decider,
) -> Result<Option<Option<Real>>, Refusal> {
    let support = &definition.supports[index];
    let contact = &definition.contacts[index];
    let radius = &definition.radius;
    let Some(edges) = boundary(model, uses, face, selected, dec)? else {
        return Ok(None);
    };
    match (support, contact, &definition.edge) {
        // A straight contact on a plane, at a fixed distance from the edge.
        (Surface::Plane(_), Curve::Line(rail), Curve::Line(edge)) => {
            let d = rail.origin.minus(&edge.origin);
            let w = d.minus(
                &edge
                    .dir
                    .scaled(&(d.dot(&edge.dir) / edge.dir.norm_squared())),
            );
            let reach = w.norm_squared();
            if sign(&reach, dec)? == Sign::Zero {
                return Ok(None);
            }
            let Some(high) = highest(model, &edges, &edge.origin, &w, dec)? else {
                return Ok(None);
            };
            if sign(&(&reach - &high), dec)? != Sign::Positive {
                return Ok(None);
            }
            // Between two planes every contact scales with the radius.
            let planar = matches!(definition.supports, [Surface::Plane(_), Surface::Plane(_)]);
            Ok(Some(planar.then(|| &(radius * &high) / &reach)))
        }
        // The wall contact of a torus strip, a radius along the axis from the edge.
        (Surface::Cylinder(_), Curve::Circle(rail), Curve::Circle(edge)) => {
            let w = rail.center.minus(&edge.center);
            let reach = w.norm_squared();
            if sign(&reach, dec)? == Sign::Zero {
                return Ok(None);
            }
            let Some(high) = highest(model, &edges, &edge.center, &w, dec)? else {
                return Ok(None);
            };
            if sign(&(&reach - &high), dec)? != Sign::Positive {
                return Ok(None);
            }
            Ok(Some(Some(&(radius * &high) / &reach)))
        }
        // The plane contact of a torus strip, a circle about the edge's centre.
        (Surface::Plane(_), Curve::Circle(rail), Curve::Circle(edge)) => {
            let Some((low, high)) = distances(model, &edges, &edge.center, dec)? else {
                return Ok(None);
            };
            let [contact, own] = [&rail.radius_sq, &edge.radius_sq].map(root);
            let moved = &contact - &own;
            let bound = if sign(&(&contact - &high), dec)? == Sign::Positive {
                high
            } else if sign(&(&low - &contact), dec)? == Sign::Positive
                && !catallax_boolean::face_contains(model, face, &edge.center, dec)?
            {
                low
            } else {
                return Ok(None);
            };
            // The contact's radius is affine in the ball's.
            let limit = &(radius * &(&bound - &own)) / &moved;
            Ok(Some(
                (sign(&limit, dec)? == Sign::Positive).then_some(limit),
            ))
        }
        _ => Ok(None),
    }
}

/// Whether the foot of `at` on a straight edge lies between its ends.
fn beside(model: &Model, edge: EdgeId, at: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    let edge = model.edge(edge);
    let (Some(start), Some(end)) = (edge.start, edge.end) else {
        return Ok(false);
    };
    let [start, end] = [start, end].map(|v| model.geom().position(model.vertex(v).point));
    let along = end.minus(&start);
    Ok(sign(&at.minus(&start).dot(&along), dec)? != Sign::Negative
        && sign(&end.minus(at).dot(&along), dec)? != Sign::Negative)
}

/// Whether the contact of a straight edge leaves it on the side of `at`.
fn closes(edge: &Line, rail: &Line, at: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    let step = rail.origin.minus(&edge.origin);
    let across = step.minus(
        &edge
            .dir
            .scaled(&(step.dot(&edge.dir) / edge.dir.norm_squared())),
    );
    Ok(sign(&at.minus(&edge.origin).dot(&across), dec)? == Sign::Positive)
}

/// The radius at which the rounds of two edges meet on the face `shared` by
/// both, when they do at the radius asked for. Each contact leaves its edge by
/// a distance in proportion to the radius: from a line between planes, and
/// from a circle on a plane or cylinder whose other support has a straight
/// meridian. The gap between the edges is measured along the common normal
/// where the contacts first touch.
fn meeting(
    model: &Model,
    strips: [&(EdgeId, [FaceId; 2], FilletDefinition); 2],
    shared: FaceId,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let [first, second] = strips;
    let radius = &first.2.radius;
    let mut sides = Vec::with_capacity(2);
    for (_, faces, definition) in strips {
        let Some(index) = faces.iter().position(|face| *face == shared) else {
            return Ok(None);
        };
        if !matches!(
            (&definition.edge, &definition.supports[1 - index]),
            (Curve::Line(_), Surface::Plane(_))
                | (
                    Curve::Circle(_),
                    Surface::Plane(_) | Surface::Cylinder(_) | Surface::Cone(_)
                )
        ) {
            return Ok(None);
        }
        sides.push((&definition.edge, &definition.contacts[index]));
    }
    let apart = |a: &Point3, b: &Point3| root(&a.minus(b).norm_squared());
    // How far a contact line runs from its edge.
    let step = |edge: &Line, rail: &Line| {
        root(
            &(rail
                .origin
                .minus(&edge.origin)
                .cross(&edge.dir)
                .norm_squared()
                / edge.dir.norm_squared()),
        )
    };
    let support = model.geom().surface(model.face(shared).surface);
    let (gap, taken) = match (support, sides[0], sides[1]) {
        (
            Surface::Plane(_),
            (Curve::Line(a), Curve::Line(ra)),
            (Curve::Line(b), Curve::Line(rb)),
        ) => {
            if sign(&a.dir.cross(&b.dir).norm_squared(), dec)? != Sign::Zero {
                return Ok(None);
            }
            // The two edges have to lie beside each other somewhere.
            let mut faced = false;
            for (edge, other) in [(first.0, second.0), (second.0, first.0)] {
                let other = model.edge(other);
                for v in [other.start, other.end].into_iter().flatten() {
                    let at = model.geom().position(model.vertex(v).point);
                    faced |= beside(model, edge, &at, dec)?;
                }
            }
            if !faced {
                return Ok(None);
            }
            if !closes(a, ra, &b.origin, dec)? || !closes(b, rb, &a.origin, dec)? {
                return Ok(None);
            }
            (step(a, b), &step(a, ra) + &step(b, rb))
        }
        (
            Surface::Plane(_),
            (Curve::Line(line), Curve::Line(rail)),
            (Curve::Circle(rim), Curve::Circle(contact)),
        )
        | (
            Surface::Plane(_),
            (Curve::Circle(rim), Curve::Circle(contact)),
            (Curve::Line(line), Curve::Line(rail)),
        ) => {
            let straight = if matches!(sides[0].0, Curve::Line(_)) {
                first.0
            } else {
                second.0
            };
            if !beside(model, straight, &rim.center, dec)? {
                return Ok(None);
            }
            let at_centre = Line {
                origin: rim.center.clone(),
                dir: line.dir.clone(),
            };
            let own = root(&rim.radius_sq);
            if !closes(line, rail, &rim.center, dec)?
                || sign(&(&contact.radius_sq - &rim.radius_sq), dec)? != Sign::Positive
            {
                return Ok(None);
            }
            (
                &step(line, &at_centre) - &own,
                &step(line, rail) + &(&root(&contact.radius_sq) - &own),
            )
        }
        (
            Surface::Plane(_),
            (Curve::Circle(a), Curve::Circle(ra)),
            (Curve::Circle(b), Curve::Circle(rb)),
        ) => {
            let off = apart(&a.center, &b.center);
            let [ea, eb, ca, cb] =
                [&a.radius_sq, &b.radius_sq, &ra.radius_sq, &rb.radius_sq].map(root);
            let [grows_a, grows_b] = [&ca - &ea, &cb - &eb];
            match (sign(&grows_a, dec)?, sign(&grows_b, dec)?) {
                (Sign::Positive, Sign::Positive) => (&(&off - &ea) - &eb, &grows_a + &grows_b),
                // One rim round the other.
                (Sign::Positive, Sign::Negative) => (&(&eb - &ea) - &off, &grows_a - &grows_b),
                (Sign::Negative, Sign::Positive) => (&(&ea - &eb) - &off, &grows_b - &grows_a),
                _ => return Ok(None),
            }
        }
        (
            Surface::Cylinder(_),
            (Curve::Circle(a), Curve::Circle(ra)),
            (Curve::Circle(b), Curve::Circle(rb)),
        ) => {
            let between = b.center.minus(&a.center);
            for (rail, edge, toward) in [(ra, a, 1), (rb, b, -1)] {
                let step = rail.center.minus(&edge.center).dot(&between);
                if sign(&(step * Real::from_i64(toward)), dec)? != Sign::Positive {
                    return Ok(None);
                }
            }
            (
                apart(&a.center, &b.center),
                &apart(&a.center, &ra.center) + &apart(&b.center, &rb.center),
            )
        }
        _ => return Ok(None),
    };
    if sign(&gap, dec)? != Sign::Positive || sign(&(&taken - &gap), dec)? == Sign::Negative {
        return Ok(None);
    }
    Ok(Some(&(radius * &gap) / &taken))
}

/// The smallest radius at which the rounds of two edges that share no corner
/// meet on a face, with the strips it is about.
fn first_meeting(
    model: &Model,
    strips: &[(EdgeId, [FaceId; 2], FilletDefinition)],
    dec: &mut Decider,
) -> Result<Option<(Real, [usize; 2])>, Refusal> {
    let mut first: Option<(Real, [usize; 2])> = None;
    for (i, a) in strips.iter().enumerate() {
        for (j, b) in strips.iter().enumerate().skip(i + 1) {
            let [ends, others] = [a.0, b.0].map(|edge| {
                let edge = model.edge(edge);
                [edge.start, edge.end]
            });
            if ends.iter().flatten().any(|v| others.contains(&Some(*v))) {
                continue;
            }
            for face in a.1.into_iter().filter(|face| b.1.contains(face)) {
                if let Some(limit) = meeting(model, [a, b], face, dec)?
                    && match &first {
                        Some((least, _)) => sign(&(&limit - least), dec)? == Sign::Negative,
                        None => true,
                    }
                {
                    first = Some((limit, [i, j]));
                }
            }
        }
    }
    Ok(first)
}

/// Relabels a refusal from building strips when a contact of one of them
/// lies wholly outside its face, so the ball cannot touch that face at all,
/// and names two edges whose rounds meet first.
/// The cause of a refusal whose radius is past the one where the rounds of two
/// edges meet, so that each would cut into the other. No other construction
/// makes good such a step.
pub(crate) const ROUNDS_CROSS: &str = "fillet.rounds-cross";

pub(crate) fn width(
    model: &mut Model,
    uses: &Uses,
    strips: &[(EdgeId, [FaceId; 2], FilletDefinition)],
    refusal: Refusal,
    dec: &mut Decider,
) -> Refusal {
    if refusal.code == RADIUS_TOO_LARGE {
        return refusal;
    }
    let proof = (|| -> Result<_, Refusal> {
        let mut found: Option<(Option<Real>, FaceId)> = None;
        let mut cylinder_rail_misses = false;
        for (edge, faces, definition) in strips {
            if !uses.contains_key(edge) {
                continue;
            }
            for (index, face) in faces.iter().enumerate() {
                let Some(limit) = misses(model, uses, *edge, *face, index, definition, dec)? else {
                    continue;
                };
                // The fitted round needs the same circular rail on the
                // cylinder where a plane meets it.
                cylinder_rail_misses |= matches!(
                    (&definition.supports[index], &definition.supports[1 - index]),
                    (Surface::Cylinder(_), Surface::Plane(_))
                );
                found = Some(match (found, limit) {
                    (Some((Some(a), old_face)), Some(b)) => {
                        if sign(&(&b - &a), dec)? == Sign::Negative {
                            (Some(b), *face)
                        } else {
                            (Some(a), old_face)
                        }
                    }
                    (Some(a), None) => a,
                    (None | Some((None, _)), b) => (b, *face),
                });
            }
        }
        Ok(found.map(|(limit, face)| (limit, face, cylinder_rail_misses)))
    })();
    let mut crossed = false;
    let mark = |crossed: bool, refusal: Refusal| {
        if crossed {
            let told = "the rounds of two edges cross";
            refusal.with_cause(Refusal::new(ROUNDS_CROSS, told))
        } else {
            refusal
        }
    };
    if let Ok(Some((limit, pair))) = first_meeting(model, strips, dec) {
        let radius = strips.first().map(|(_, _, definition)| {
            let asked = definition.requested_radius.as_ref();
            asked.unwrap_or(&definition.radius)
        });
        // Rounds that only just meet are built. A turned part's rounded numbers
        // put the meeting radius a few 1e-12 mm under half a typed width.
        crossed = radius
            .zip(Rational::from_ratio(1, 10_000_000))
            .is_some_and(|(radius, slack)| {
                let past = &(radius - &limit) - &Real::from(slack);
                matches!(sign(&past, dec), Ok(Sign::Positive))
            });
        let edges = pair.map(|index| match &strips[index].2.origin.role {
            catallax_recipe::Role::Blend { edge } => {
                serde_json::to_string(edge).expect("an edge name serializes")
            }
            _ => "of a corner".to_owned(),
        });
        let reason = format!(
            "the rounds of two edges meet on their shared face; edges {} and {}",
            edges[0], edges[1]
        );
        let sooner = match &proof {
            // Another cause names the radius where it starts.
            Ok(Some((Some(other), ..))) => matches!(
                sign(&(&limit - other), dec),
                Ok(Sign::Negative | Sign::Zero)
            )
            .then(|| too_large(&reason, Some(&limit), dec)),
            Ok(Some((None, ..))) => Some(too_large(&reason, Some(&limit), dec)),
            _ if refusal.code.starts_with("numbers.") => None,
            _ => {
                let mut refusal = Refusal::new("fillet.unsupported-overflow", &reason);
                if let Some((bound, _)) = crate::refusal_limit::bound(&limit, dec) {
                    refusal
                        .detail
                        .push_str(&format!("; they meet at a radius of {bound}"));
                }
                Some(refusal)
            }
        };
        if let Some(refusal) = sooner {
            return mark(crossed, refusal);
        }
    }
    let told = match proof {
        Ok(Some((limit, face, cylinder_rail_misses))) => {
            let reason = format!(
                "{NO_CONTACT}; contact leaves face {}; proof: the whole contact lies outside the closed trim bound",
                serde_json::to_string(model.face_origins(face)).expect("face origins serialize")
            );
            let refusal = too_large(&reason, limit.as_ref(), dec);
            if cylinder_rail_misses {
                refusal.without_fitted_continuation()
            } else {
                refusal
            }
        }
        _ => refusal,
    };
    mark(crossed, told)
}
