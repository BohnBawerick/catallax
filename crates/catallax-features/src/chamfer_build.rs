//! Rail-first elementary chamfer construction over an immutable input skin.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Real, Refusal, Sign};
use catallax_recipe::{EdgeSelection, Origin, Role, StepId};
use catallax_shapes::{Curve, Line, Point3, PointDef, Surface, SweptRegion};
use catallax_topology::{BodyId, Edge, EdgeId, FaceId, Loop, Model, Sense, Vertex, VertexId};

use crate::{
    chamfer::{ChamferDefinition, root},
    edge_blend::{self, Gap, Replacement},
    extrude::reverse,
    fillet::turned_points,
    profile::sign,
    refusal_limit::unknown,
    trimmed_region::clear_of_face,
};

type Uses = BTreeMap<EdgeId, Vec<(FaceId, Sense)>>;

#[path = "chamfer_corner.rs"]
mod corner;

fn bad(detail: &str) -> Refusal {
    Refusal::new("chamfer.unsupported-topology", detail)
}
fn vertex(model: &mut Model, p: Point3) -> VertexId {
    let point = model.geom_mut().add_point(PointDef::Explicit(p));
    model.add_vertex(Vertex {
        point,
        tolerance: None,
    })
}
fn same(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(sign(&a.minus(b).norm_squared(), dec)? == Sign::Zero)
}
fn uses(model: &Model, body: BodyId) -> Uses {
    let mut uses: Uses = BTreeMap::new();
    for face in model.faces_of_body(body) {
        for lp in &model.face(face).loops {
            if let Loop::Coedges(cs) = model.loop_(*lp) {
                for c in cs {
                    catallax_numbers::tick();
                    let c = model.coedge(*c);
                    uses.entry(c.edge).or_default().push((face, c.sense));
                }
            }
        }
    }
    uses
}
fn matching(model: &Model, face: FaceId, pattern: &catallax_recipe::OriginPattern) -> bool {
    model.face_origins(face).iter().any(|o| pattern.matches(o))
}
fn resolve(
    model: &Model,
    selection: &EdgeSelection,
    uses: &Uses,
    distances: &[Real; 2],
    unequal: bool,
    dec: &mut Decider,
) -> Result<BTreeMap<EdgeId, [Real; 2]>, Refusal> {
    let mut selected = BTreeMap::new();
    let EdgeSelection::Refs(refs) = selection else {
        if unequal {
            return Err(Refusal::new(
                "chamfer.ambiguous-order",
                "two setbacks require ordered edge references",
            ));
        }
        return Ok(uses.keys().map(|e| (*e, distances.clone())).collect());
    };
    for reference in refs {
        let mut found = Vec::new();
        for (edge, incident) in uses {
            let [(a, _), (b, _)] = incident.as_slice() else {
                continue;
            };
            let forward = matching(model, *a, &reference.between[0])
                && matching(model, *b, &reference.between[1]);
            let backward = matching(model, *b, &reference.between[0])
                && matching(model, *a, &reference.between[1]);
            if !forward && !backward {
                continue;
            }
            let e = model.edge(*edge);
            if !reference.touching.iter().all(|pattern| {
                uses.iter().any(|(other, faces)| {
                    let other = model.edge(*other);
                    [e.start, e.end]
                        .into_iter()
                        .flatten()
                        .any(|v| other.start == Some(v) || other.end == Some(v))
                        && faces.iter().any(|(f, _)| matching(model, *f, pattern))
                })
            }) {
                continue;
            }
            found.push((*edge, forward, backward));
        }
        if let Some(near) = &reference.near
            && found.len() > 1
        {
            let edges: Vec<EdgeId> = found.iter().map(|(edge, ..)| *edge).collect();
            let only = crate::fillet_build::nearest(model, &edges, near, dec)?;
            found.retain(|(edge, ..)| *edge == only);
        }
        if found.is_empty() {
            return Err(Refusal::new(
                "chamfer.lost-edge",
                "an edge reference has no input boundary",
            ));
        }
        for (edge, forward, backward) in found {
            if unequal && forward && backward {
                return Err(Refusal::new(
                    "chamfer.ambiguous-order",
                    "an edge matches its two-distance reference both ways",
                ));
            }
            let ordered = if forward {
                distances.clone()
            } else {
                [distances[1].clone(), distances[0].clone()]
            };
            if let Some(previous) = selected.get(&edge) {
                let previous: &[Real; 2] = previous;
                for (a, b) in previous.iter().zip(&ordered) {
                    catallax_numbers::tick();
                    if sign(&(a - b), dec)? != Sign::Zero {
                        return Err(Refusal::new(
                            "chamfer.conflicting-distances",
                            "overlapping references assign different setbacks to an input face",
                        ));
                    }
                }
            }
            selected.insert(edge, ordered);
        }
    }
    Ok(selected)
}

struct Run {
    edge: EdgeId,
    faces: [FaceId; 2],
    senses: [Sense; 2],
    definition: ChamferDefinition,
    ends: BTreeMap<(VertexId, FaceId), VertexId>,
    continuations: BTreeMap<VertexId, (Point3, Point3)>,
    /// At each input end vertex, the connected edges that close the strip
    /// between its two rails' ends.
    caps: BTreeMap<VertexId, Vec<EdgeId>>,
}
fn outward(
    model: &Model,
    face: FaceId,
    at: &Point3,
    dec: &mut Decider,
) -> Result<catallax_shapes::Vector3, Refusal> {
    let f = model.face(face);
    let surface = model.geom().surface(f.surface);
    let n = surface.normal_at(at, dec)?;
    if sign(&n.norm_squared(), dec)? == Sign::Zero {
        return Err(bad("singular support has no normal"));
    }
    Ok(n.scaled(&Real::from_i64(if f.sense == Sense::Same { 1 } else { -1 })))
}
fn convex(
    model: &Model,
    edge: EdgeId,
    incident: &[(FaceId, Sense)],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [(a, sense), (b, _)] = incident else {
        return Err(bad("a chamfer edge must have two incident faces"));
    };
    let e = model.edge(edge);
    let orientation = if *sense == e.sense { 1 } else { -1 };
    match model.geom().curve(e.curve) {
        Curve::Circle(c) => {
            let plane = [*a, *b]
                .into_iter()
                .find(|f| {
                    matches!(
                        model.geom().surface(model.face(*f).surface),
                        Surface::Plane(_)
                    )
                })
                .ok_or_else(|| bad("circular elementary chamfers need one plane"))?;
            let coedge = incident.iter().find(|(f, _)| *f == plane).unwrap().1;
            let orientation = if coedge == e.sense { 1 } else { -1 };
            let n = outward(model, plane, &c.center, dec)?;
            let cylinder = [*a, *b]
                .into_iter()
                .find(|f| {
                    matches!(
                        model.geom().surface(model.face(*f).surface),
                        Surface::Cylinder(_)
                    )
                })
                .ok_or_else(|| bad("circular bevels need a cylindrical incident face"))?;
            let radial_orientation = if model.face(cylinder).sense == Sense::Same {
                1
            } else {
                -1
            };
            Ok(sign(
                &(c.normal.dot(&n) * Real::from_i64(orientation * radial_orientation)),
                dec,
            )? == Sign::Positive)
        }
        Curve::Line(l) => {
            let na = outward(model, *a, &l.origin, dec)?;
            let nb = outward(model, *b, &l.origin, dec)?;
            let value = nb.dot(&na.cross(&l.dir)) * Real::from_i64(orientation);
            match sign(&value, dec)? {
                Sign::Negative => Ok(true),
                Sign::Positive => Ok(false),
                Sign::Zero => Err(bad("tangent faces do not define a regular sharp edge")),
            }
        }
        _ => Err(bad("elementary chamfers need a line or circle")),
    }
}
fn line_plane(
    line: &Line,
    plane: &catallax_shapes::Plane,
    dec: &mut Decider,
) -> Result<Point3, Refusal> {
    let divisor = line.dir.dot(&plane.normal);
    if sign(&divisor, dec)? == Sign::Zero {
        return Err(bad("end face is not transversal to the contact rail"));
    }
    Ok(line.origin.plus(
        &line
            .dir
            .scaled(&(plane.origin.minus(&line.origin).dot(&plane.normal) / divisor)),
    ))
}
fn line_line(a: &Line, b: &Line, dec: &mut Decider) -> Result<Point3, Refusal> {
    let cross = a.dir.cross(&b.dir);
    let divisor = cross.norm_squared();
    if sign(&divisor, dec)? == Sign::Zero {
        return Err(bad("parallel contact rails need chain continuation"));
    }
    let t = b.origin.minus(&a.origin).cross(&b.dir).dot(&cross) / divisor;
    let p = a.origin.plus(&a.dir.scaled(&t));
    if sign(&p.minus(&b.origin).cross(&b.dir).norm_squared(), dec)? != Sign::Zero {
        return Err(bad("contact rails do not meet"));
    }
    Ok(p)
}
fn rail(run: &Run, face: FaceId) -> Result<&Line, Refusal> {
    let index = run
        .faces
        .iter()
        .position(|f| *f == face)
        .ok_or_else(|| bad("rail has no input support"))?;
    let Curve::Line(line) = &run.definition.contacts[index] else {
        return Err(bad("vertex trimming needs straight rails"));
    };
    Ok(line)
}
fn plane(model: &Model, face: FaceId) -> Result<&catallax_shapes::Plane, Refusal> {
    let Surface::Plane(p) = model.geom().surface(model.face(face).surface) else {
        return Err(bad(
            "transversal line-strip ends currently require planar neighbours",
        ));
    };
    Ok(p)
}

fn connector(
    model: &mut Model,
    a: &Surface,
    b: &Surface,
    from: VertexId,
    to: VertexId,
    dec: &mut Decider,
) -> Result<EdgeId, Refusal> {
    let p = model.geom().position(model.vertex(from).point);
    let q = model.geom().position(model.vertex(to).point);
    if same(&p, &q, dec)? {
        return Err(bad("a collapsed end needs corner continuation"));
    }
    for surface in [a, b] {
        let Surface::Plane(plane) = surface else {
            return Err(bad("line-strip connectors need planes"));
        };
        for point in [&p, &q] {
            if sign(&point.minus(&plane.origin).dot(&plane.normal), dec)? != Sign::Zero {
                return Err(bad("connector endpoints do not lie on both supports"));
            }
        }
    }
    Ok(section(model, from, to))
}

/// The straight edge that closes a strip between its two contacts.
fn section(model: &mut Model, from: VertexId, to: VertexId) -> EdgeId {
    let [p, q] = [from, to].map(|v| model.geom().position(model.vertex(v).point));
    let curve = model.geom_mut().add_curve(Curve::Line(Line {
        dir: q.minus(&p),
        origin: p,
    }));
    model.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: Some(from),
        end: Some(to),
        tolerance: None,
    })
}

/// Where one selected edge runs smoothly into the next, both bevels end on one
/// straight section across the edge. Returns its ends on the `common` and the
/// `outer` supports, and nothing where the edges meet at an angle.
fn smooth_join(
    model: &Model,
    runs: [&Run; 2],
    common: FaceId,
    outer: [FaceId; 2],
    old: VertexId,
    dec: &mut Decider,
) -> Result<Option<[Point3; 2]>, Refusal> {
    let point = model.vertex(old).point;
    let [first, second] = runs.map(|run| {
        catallax_intersect::tangent_at(model.geom(), model.edge(run.edge).curve, point, dec)
            .map(|[_, leaving]| leaving)
    });
    if sign(&first?.cross(&second?).norm_squared(), dec)? != Sign::Zero {
        return Ok(None);
    }
    if runs[0].definition.convex != runs[1].definition.convex {
        return Err(bad(
            "a smooth join of convex and concave bevels needs a transition",
        ));
    }
    let at = model.geom().position(point);
    let foot = |run: &Run, face: FaceId| {
        let index = run.faces.iter().position(|f| *f == face)?;
        match (&run.definition.edge, &run.definition.contacts[index]) {
            (Curve::Line(edge), Curve::Line(rail)) => {
                Some(at.plus(&rail.origin.minus(&edge.origin)))
            }
            (Curve::Circle(edge), Curve::Circle(rail)) => {
                let grown = &root(&rail.radius_sq) / &root(&edge.radius_sq);
                Some(rail.center.plus(&at.minus(&edge.center).scaled(&grown)))
            }
            _ => None,
        }
    };
    let mut ends = Vec::with_capacity(2);
    for faces in [[common; 2], outer] {
        let (Some(p), Some(q)) = (foot(runs[0], faces[0]), foot(runs[1], faces[1])) else {
            return Err(bad("a smooth join needs line and circle contacts"));
        };
        if !same(&p, &q, dec)? {
            return Err(bad("smoothly joined bevels have different setbacks"));
        }
        ends.push(p);
    }
    Ok(ends.try_into().ok())
}

/// The region a strip changes: between its ends for an arc, and as its
/// definition gives it otherwise.
fn run_region(model: &Model, run: &Run, dec: &mut Decider) -> Result<Option<SweptRegion>, Refusal> {
    let input = model.edge(run.edge);
    if let (Curve::Circle(edge), [Curve::Circle(a), Curve::Circle(b)], Some(start), Some(end)) = (
        &run.definition.edge,
        &run.definition.contacts,
        input.start,
        input.end,
    ) && start != end
    {
        let [start, end] = [start, end].map(|v| model.geom().position(model.vertex(v).point));
        let ends = if input.sense == Sense::Same {
            [&start, &end]
        } else {
            [&end, &start]
        };
        let circles = [edge, a, b];
        if let Some(points) = turned_points(edge, &circles, ends, dec)? {
            return SweptRegion::arc(points, &circles, dec).map(Some);
        }
    }
    run.definition.region(&region_points(model, run), dec)
}

/// Whether the regions two strips change are proved to share no point.
fn runs_apart(model: &Model, a: &Run, b: &Run, dec: &mut Decider) -> Result<bool, Refusal> {
    match (run_region(model, a, dec)?, run_region(model, b, dec)?) {
        (Some(a), Some(b)) => a.apart(&b, dec),
        _ => Ok(false),
    }
}

fn region_vertices(model: &Model, run: &Run) -> Vec<(VertexId, VertexId)> {
    let input = model.edge(run.edge);
    let mut vertices: Vec<_> = [input.start, input.end]
        .into_iter()
        .flatten()
        .map(|v| (v, v))
        .chain(run.ends.iter().map(|(&(old, _), &v)| (old, v)))
        .collect();
    for (&old, cap) in &run.caps {
        for edge in cap {
            let edge = model.edge(*edge);
            for v in [edge.start, edge.end].into_iter().flatten() {
                catallax_numbers::tick();
                if !vertices.iter().any(|&(_, point)| point == v) {
                    vertices.push((old, v));
                }
            }
        }
    }
    vertices
}

fn region_points(model: &Model, run: &Run) -> Vec<Point3> {
    region_vertices(model, run)
        .into_iter()
        .map(|(_, v)| model.geom().position(model.vertex(v).point))
        .collect()
}

fn region_tracks(model: &Model, run: &Run, crossings: &[corner::Crossing]) -> Vec<corner::Track> {
    region_vertices(model, run)
        .into_iter()
        .map(|(old, v)| corner::foot_track(model, run, old, v, crossings))
        .collect()
}

fn corner_at(runs: &[Run], old: VertexId) -> bool {
    runs.iter()
        .filter(|run| run.ends.keys().any(|(at, _)| *at == old))
        .nth(1)
        .is_some()
}

fn corner_run(model: &Model, runs: &[Run], i: usize, crossings: &[corner::Crossing]) -> bool {
    let edge = model.edge(runs[i].edge);
    crossings.iter().any(|crossing| crossing.runs.contains(&i))
        || [edge.start, edge.end]
            .into_iter()
            .flatten()
            .any(|v| corner_at(runs, v))
}

/// Appends the connected cap edges to a strip boundary from `from`, each in
/// the sense that continues the walk, and returns the vertex reached.
fn chain(
    model: &Model,
    from: VertexId,
    edges: &[EdgeId],
    path: &mut Vec<(EdgeId, Sense)>,
) -> Result<VertexId, Refusal> {
    let mut at = from;
    let mut left = edges.to_vec();
    while !left.is_empty() {
        catallax_numbers::tick();
        let k = left
            .iter()
            .position(|e| {
                let e = model.edge(*e);
                e.start == Some(at) || e.end == Some(at)
            })
            .ok_or_else(|| bad("corner connectors do not join the strip's rails"))?;
        let edge = left.remove(k);
        let e = model.edge(edge);
        let (sense, next) = if e.start == Some(at) {
            (Sense::Same, e.end)
        } else {
            (Sense::Reversed, e.start)
        };
        path.push((edge, sense));
        at = next.ok_or_else(|| bad("a corner connector has no end vertex"))?;
    }
    Ok(at)
}

fn non_end_faces(
    model: &Model,
    body: BodyId,
    run: &Run,
    uses: &Uses,
) -> impl Iterator<Item = FaceId> {
    let edge = model.edge(run.edge);
    let ends = [edge.start, edge.end];
    let neighbours: BTreeSet<_> = uses
        .iter()
        .filter(|(e, _)| {
            let e = model.edge(**e);
            ends.into_iter()
                .flatten()
                .any(|v| e.start == Some(v) || e.end == Some(v))
        })
        .flat_map(|(_, incident)| incident.iter().map(|(f, _)| *f))
        .collect();
    let supports = run.faces;
    model
        .faces_of_body(body)
        .into_iter()
        .filter(move |face| !supports.contains(face) && !neighbours.contains(face))
}

fn describe_support_failure(
    model: &Model,
    body: BodyId,
    (runs, uses, applied, pending): (&[Run], &Uses, &[corner::Crossing], &[corner::Crossing]),
    mut failure: corner::CrossingFailure,
    distances: &[Real; 2],
    dec: &mut Decider,
) -> Refusal {
    if failure.refusal.code.starts_with("chamfer.") {
        for (i, run) in runs.iter().enumerate() {
            let vertices = region_vertices(model, run);
            let provisional: Vec<_> = pending
                .iter()
                .filter_map(|c| c.provisional_foot(i).map(|v| (v, c.onset(model).0)))
                .collect();
            let supports: Vec<_> = non_end_faces(model, body, run, uses)
                .map(|face| model.geom().surface(model.face(face).surface))
                .filter(|surface| matches!(surface, Surface::Plane(_)))
                .collect();
            for until in provisional
                .iter()
                .map(|(_, scale)| Some(scale))
                .chain([None])
            {
                let tracks: Vec<_> = vertices
                    .iter()
                    .filter(|&&(_, v)| {
                        provisional
                            .iter()
                            .filter(|(foot, _)| *foot == v)
                            .all(|(_, onset)| {
                                until.is_some_and(|end| {
                                    matches!(
                                        sign(&(onset - end), dec),
                                        Ok(Sign::Positive | Sign::Zero)
                                    )
                                })
                            })
                    })
                    .map(|&(old, v)| corner::foot_track(model, run, old, v, applied))
                    .collect();
                for support in &supports {
                    catallax_numbers::tick();
                    if let Ok(Some(scale)) = corner::support_limit(support, &tracks, dec)
                        && until.is_none_or(|end| {
                            matches!(sign(&(&scale - end), dec), Ok(Sign::Negative | Sign::Zero))
                        })
                        && failure.limit.as_ref().is_none_or(|(limit, _)| {
                            matches!(sign(&(&scale - limit), dec), Ok(Sign::Negative))
                        })
                    {
                        failure.limit = Some((scale, "this corner stays clear of the support"));
                    }
                }
            }
        }
    }
    failure.describe(distances, dec)
}

fn guard(
    model: &Model,
    body: BodyId,
    run: &Run,
    uses: &Uses,
    dec: &mut Decider,
) -> Result<Option<FaceId>, Refusal> {
    for face in non_end_faces(model, body, run, uses) {
        let support = model.geom().surface(model.face(face).surface);
        let points = region_points(model, run);
        if run.definition.avoids_support(support, &points, dec)? {
            continue;
        }
        // The support runs on past its face, which may stay clear.
        if let Some(region) = run_region(model, run, dec)?
            && clear_of_face(model, face, &region, dec)?
        {
            continue;
        }
        return Ok(Some(face));
    }
    Ok(None)
}

/// Ends two strips on their shared `cap` from `p` on the common support to `q`,
/// where the other edges at the vertex now end.
#[allow(clippy::too_many_arguments)]
fn close_pair(
    model: &Model,
    uses: &Uses,
    runs: &mut [Run],
    pair: [usize; 2],
    common: FaceId,
    old: VertexId,
    [p, q]: [VertexId; 2],
    cap: EdgeId,
    end_changes: &mut BTreeMap<(EdgeId, VertexId), VertexId>,
) {
    for index in pair {
        for face in runs[index].faces {
            let end = if face == common { p } else { q };
            runs[index].ends.insert((old, face), end);
        }
        runs[index].caps.insert(old, vec![cap]);
    }
    let selected = pair.map(|index| runs[index].edge);
    for edge in uses.keys().filter(|edge| !selected.contains(edge)) {
        let e = model.edge(*edge);
        if e.start == Some(old) || e.end == Some(old) {
            end_changes.insert((*edge, old), q);
        }
    }
}

pub(crate) fn build(
    model: &mut Model,
    body: BodyId,
    selection: &EdgeSelection,
    distances: &[Real; 2],
    unequal: bool,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(BodyId, Vec<ChamferDefinition>), Refusal> {
    for distance in distances {
        if sign(distance, dec)? != Sign::Positive {
            return Err(Refusal::new(
                "chamfer.non-positive-distance",
                "chamfer distances must be positive",
            ));
        }
    }
    let uses = uses(model, body);
    let selected = resolve(model, selection, &uses, distances, unequal, dec)?;
    if selected.is_empty() {
        return Ok((body, Vec::new()));
    }
    let mut runs = Vec::with_capacity(selected.len());
    for (edge, distances) in selected {
        let incident = &uses[&edge];
        let [(a, sa), (b, sb)] = incident.as_slice() else {
            return Err(bad("a selected edge must have two incident faces"));
        };
        let name = model
            .edge_name(body, edge)
            .ok_or_else(|| bad("a selected edge needs an unambiguous origin-pair name"))?;
        let faces = [*a, *b];
        let definition = ChamferDefinition::new(
            Origin {
                step: step.clone(),
                role: Role::Bevel { edge: name },
            },
            faces.map(|f| model.geom().surface(model.face(f).surface).clone()),
            faces.map(|f| model.face(f).sense == Sense::Same),
            model.geom().curve(model.edge(edge).curve).clone(),
            distances,
            convex(model, edge, incident, dec)?,
            dec,
        )?;
        runs.push(Run {
            edge,
            faces,
            senses: [*sa, *sb],
            definition,
            ends: BTreeMap::new(),
            continuations: BTreeMap::new(),
            caps: BTreeMap::new(),
        });
    }
    let mut edit = Replacement::default();
    let mut end_changes = BTreeMap::new();
    for old in model.vertices_of_body(body) {
        let active: Vec<_> = runs
            .iter()
            .enumerate()
            .filter_map(|(i, run)| {
                let e = model.edge(run.edge);
                (e.start == Some(old) || e.end == Some(old)).then_some(i)
            })
            .collect();
        if active.is_empty() {
            continue;
        }
        let incident: BTreeSet<_> = uses
            .iter()
            .filter(|(edge, _)| {
                let e = model.edge(**edge);
                e.start == Some(old) || e.end == Some(old)
            })
            .flat_map(|(_, incident)| incident.iter().map(|(f, _)| *f))
            .collect();
        if incident.len() != 3 {
            let edges = uses
                .keys()
                .filter(|edge| {
                    let e = model.edge(**edge);
                    e.start == Some(old) || e.end == Some(old)
                })
                .count();
            if incident.len() > 3 && active.len() == edges {
                let face = corner::facet(model, body, old, &active, &mut runs, step, dec)
                    .map_err(corner::CornerRefusal::describe)?;
                edit.faces.push((runs[active[0]].faces[0], face));
                continue;
            }
            return Err(corner::CornerRefusal::Coverage(
                "line-strip end needs a regular three-face vertex",
            )
            .describe());
        }
        match active.as_slice() {
            [i] => {
                let faces = runs[*i].faces;
                let third = *incident.iter().find(|f| !faces.contains(f)).unwrap();
                let a = line_plane(rail(&runs[*i], faces[0])?, plane(model, third)?, dec)?;
                let b = line_plane(rail(&runs[*i], faces[1])?, plane(model, third)?, dec)?;
                let [a, b] = [vertex(model, a), vertex(model, b)];
                for (face, v) in faces.into_iter().zip([a, b]) {
                    runs[*i].ends.insert((old, face), v);
                }
                let surface = runs[*i].definition.surface.clone();
                let third_surface = model.geom().surface(model.face(third).surface).clone();
                let cap = connector(model, &surface, &third_surface, a, b, dec)?;
                runs[*i].caps.insert(old, vec![cap]);
                edit.gaps.insert((third, old), Gap::Edge(cap));
                for (edge, adjacent) in &uses {
                    if *edge == runs[*i].edge {
                        continue;
                    }
                    let e = model.edge(*edge);
                    if e.start != Some(old) && e.end != Some(old) {
                        continue;
                    }
                    let v = if adjacent.iter().any(|(f, _)| *f == faces[0]) {
                        a
                    } else {
                        b
                    };
                    end_changes.insert((*edge, old), v);
                }
            }
            [i, j] => (|| {
                let common = *runs[*i]
                    .faces
                    .iter()
                    .find(|f| runs[*j].faces.contains(f))
                    .ok_or_else(|| bad("selected strips do not share a support at their end"))?;
                let a = *runs[*i].faces.iter().find(|f| **f != common).unwrap();
                let b = *runs[*j].faces.iter().find(|f| **f != common).unwrap();
                if let Some([p, q]) =
                    smooth_join(model, [&runs[*i], &runs[*j]], common, [a, b], old, dec)?
                {
                    let [p, q] = [vertex(model, p), vertex(model, q)];
                    let cap = section(model, p, q);
                    close_pair(
                        model,
                        &uses,
                        &mut runs,
                        [*i, *j],
                        common,
                        old,
                        [p, q],
                        cap,
                        &mut end_changes,
                    );
                    return Ok(());
                }
                let p = line_line(rail(&runs[*i], common)?, rail(&runs[*j], common)?, dec)?;
                let qa = line_plane(rail(&runs[*i], a)?, plane(model, b)?, dec)?;
                let qb = line_plane(rail(&runs[*j], b)?, plane(model, a)?, dec)?;
                if !same(&qa, &qb, dec)? {
                    corner::mitre_pair(
                        model,
                        old,
                        [*i, *j],
                        [common, a, b],
                        [p, qa, qb],
                        &uses,
                        &mut runs,
                        &mut edit,
                        &mut end_changes,
                        dec,
                    )?;
                    return Ok(());
                }
                let p = vertex(model, p);
                let q = vertex(model, qa);
                let cap = connector(
                    model,
                    &runs[*i].definition.surface,
                    &runs[*j].definition.surface,
                    p,
                    q,
                    dec,
                )?;
                close_pair(
                    model,
                    &uses,
                    &mut runs,
                    [*i, *j],
                    common,
                    old,
                    [p, q],
                    cap,
                    &mut end_changes,
                );
                Ok::<_, corner::CornerRefusal>(())
            })()
            .map_err(corner::CornerRefusal::describe)?,
            [i, j, k] => {
                if let Some(face) =
                    corner::three(model, body, old, [*i, *j, *k], &mut runs, step, dec)
                        .map_err(corner::CornerRefusal::describe)?
                {
                    edit.faces.push((runs[*i].faces[0], face));
                }
            }
            _ => {
                return Err(unknown(bad(
                    "a regular vertex has at most three selected strips",
                )));
            }
        }
    }
    let mut crossings = Vec::new();
    let mut unresolved = BTreeSet::new();
    let nonincident = |model: &Model, a: &Run, b: &Run| {
        let a = model.edge(a.edge);
        let b = model.edge(b.edge);
        ![a.start, a.end]
            .into_iter()
            .flatten()
            .any(|v| b.start == Some(v) || b.end == Some(v))
    };
    for (i, a) in runs.iter().enumerate() {
        for (j, b) in runs.iter().enumerate().skip(i + 1) {
            if !nonincident(model, a, b) {
                continue;
            }
            if !runs_apart(model, a, b, dec)? {
                match corner::crossing(model, &uses, &runs, [i, j], dec).map_err(unknown)? {
                    Some(crossing) => crossings.push(crossing),
                    None => {
                        unresolved.insert((i, j));
                    }
                }
            }
        }
    }
    if let Some(failure) = crossings.iter().find_map(|c| c.blocked(model)) {
        return Err(describe_support_failure(
            model,
            body,
            (&runs, &uses, &[], &crossings),
            failure,
            distances,
            dec,
        ));
    }
    for (index, &crossing) in crossings.iter().enumerate() {
        if let Err(failure) =
            corner::cross(model, crossing, &mut runs, &mut edit, &mut end_changes, dec)
        {
            return Err(describe_support_failure(
                model,
                body,
                (&runs, &uses, &crossings[..index], &crossings[index..]),
                failure,
                distances,
                dec,
            ));
        }
    }
    corner::sew_crossings(model, &runs, &crossings, &mut edit)?;
    for run in &runs {
        if let Some(face) = guard(model, body, run, &uses, dec)? {
            let mut refusal = Refusal::new(
                "chamfer.unsupported-overflow",
                "the affected region may reach a non-end support; neighbour continuation needs proof",
            );
            if !matches!(
                model.geom().surface(model.face(face).surface),
                Surface::Plane(_)
            ) {
                let support = model.geom().surface(model.face(face).surface);
                if let Ok(Some(detail)) = corner::curved_clearance(
                    run,
                    support,
                    &region_tracks(model, run, &crossings),
                    distances,
                    dec,
                ) {
                    refusal.detail.push_str(&detail);
                } else {
                    refusal
                        .detail
                        .push_str("; no positive clearance proved against the curved support");
                }
            }
            return Err(
                if (0..runs.len()).any(|i| corner_run(model, &runs, i, &crossings)) {
                    describe_support_failure(
                        model,
                        body,
                        (&runs, &uses, &crossings, &[]),
                        refusal.into(),
                        distances,
                        dec,
                    )
                } else {
                    refusal
                },
            );
        }
    }
    let resolved: BTreeSet<_> = crossings.iter().map(|c| (c.runs[0], c.runs[1])).collect();
    let changed: BTreeSet<_> = crossings.iter().flat_map(|c| c.runs).collect();
    unresolved.retain(|(i, j)| !changed.contains(i) && !changed.contains(j));
    for &i in &changed {
        for j in 0..runs.len() {
            if i == j || (j < i && changed.contains(&j)) {
                continue;
            }
            let pair = (i.min(j), i.max(j));
            let (a, b) = (&runs[pair.0], &runs[pair.1]);
            if !resolved.contains(&pair)
                && nonincident(model, a, b)
                && !runs_apart(model, a, b, dec)?
            {
                unresolved.insert(pair);
            }
        }
    }
    // Neighbours on opposite sides of a jointly trimmed cap can overlap
    // in every world coordinate. A strict gap along the cap separates
    // their complete planar affected hulls.
    'pair: while let Some((i, j)) = unresolved.pop_first() {
        catallax_numbers::tick();
        let (a, b) = (&runs[i], &runs[j]);
        for caps in runs.iter().flat_map(|run| run.caps.values()) {
            let [_, _, bridge] = caps[..] else { continue };
            let edge = model.edge(bridge);
            let at = |v: VertexId| model.geom().position(model.vertex(v).point);
            let a = at(edge.start.expect("finite cap"));
            let b = at(edge.end.expect("finite cap"));
            let axis = b.minus(&a);
            let middle = axis.norm_squared();
            let side = |run: &Run, dec: &mut Decider| -> Result<Option<Sign>, Refusal> {
                if !matches!(run.definition.edge, Curve::Line(_)) {
                    return Ok(None);
                }
                let mut side = None;
                for p in region_points(model, run) {
                    catallax_numbers::tick();
                    let projected = p.minus(&a).dot(&axis) * Real::from_i64(2);
                    let s = sign(&(&projected - &middle), dec)?;
                    if s == Sign::Zero || side.is_some_and(|previous| previous != s) {
                        return Ok(None);
                    }
                    side = Some(s);
                }
                Ok(side)
            };
            if let (Some(left), Some(right)) = (side(&runs[i], dec)?, side(&runs[j], dec)?)
                && left != right
            {
                continue 'pair;
            }
        }
        let refusal = Refusal::new(
            "chamfer.unsupported-overflow",
            "nonincident affected regions need a simultaneous overlap proof",
        );
        let corner =
            corner_run(model, &runs, i, &crossings) || corner_run(model, &runs, j, &crossings);
        return Err(
            if corner
                && matches!(
                    (&a.definition.edge, &b.definition.edge),
                    (Curve::Line(_), Curve::Line(_))
                )
            {
                corner::name_overlap_limit(
                    refusal,
                    &region_tracks(model, a, &crossings),
                    &region_tracks(model, b, &crossings),
                    distances,
                    dec,
                )
                .map_err(unknown)?
            } else if corner {
                unknown(refusal)
            } else {
                refusal
            },
        );
    }
    for (old, incident) in &uses {
        let e = model.edge(*old).clone();
        let start = e
            .start
            .map(|v| end_changes.get(&(*old, v)).copied().unwrap_or(v));
        let end = e
            .end
            .map(|v| end_changes.get(&(*old, v)).copied().unwrap_or(v));
        if start == e.start && end == e.end {
            continue;
        }
        if let (Some(old_start), Some(old_end), Some(start), Some(end)) =
            (e.start, e.end, start, end)
        {
            let position = |v| model.geom().position(model.vertex(v).point);
            let old_direction = position(old_end).minus(&position(old_start));
            let trimmed = position(end).minus(&position(start)).dot(&old_direction);
            if sign(&trimmed, dec)? != Sign::Positive {
                return Err(corner::name_span_limit(
                    Refusal::new(
                        "chamfer.unsupported-overflow",
                        "end trimming consumes or reverses a neighbouring edge",
                    ),
                    distances,
                    &old_direction.norm_squared(),
                    &trimmed,
                    dec,
                ));
            }
        }
        let edge = model.add_edge(Edge { start, end, ..e });
        for (face, _) in incident {
            edit.edges.insert((*face, *old), edge);
        }
    }
    for run in &runs {
        let input = model.edge(run.edge).clone();
        let mut rails = Vec::with_capacity(2);
        for (i, face) in run.faces.iter().enumerate() {
            for old in [input.start, input.end].into_iter().flatten() {
                catallax_numbers::tick();
                let v = run.ends[&(old, *face)];
                let p = model.geom().position(model.vertex(v).point);
                if !catallax_boolean::face_contains(model, *face, &p, dec)? {
                    if let Some((shallow, deep)) = run.continuations.get(&v)
                        && catallax_boolean::face_contains(model, *face, shallow, dec)?
                        && catallax_boolean::face_contains(model, *face, deep, dec)?
                    {
                        continue;
                    }
                    let mut refusal = Refusal::new(
                        "chamfer.unsupported-overflow",
                        "a contact foot leaves the input face and needs neighbour continuation",
                    );
                    if corner_at(&runs, old) || crossings.iter().any(|c| c.at.contains(&old)) {
                        let track = corner::foot_track(model, run, old, v, &crossings);
                        refusal =
                            corner::name_foot_limit(model, refusal, *face, &track, distances, dec)
                                .map_err(unknown)?;
                    }
                    return Err(refusal);
                }
            }
            if let (Some(start), Some(end)) = (input.start, input.end) {
                let position = |v| model.geom().position(model.vertex(v).point);
                let direction = position(end).minus(&position(start));
                let a = run.ends[&(start, *face)];
                let b = run.ends[&(end, *face)];
                let trimmed = position(b).minus(&position(a)).dot(&direction);
                if sign(&trimmed, dec)? != Sign::Positive {
                    let refusal = Refusal::new(
                        "chamfer.unsupported-overflow",
                        "contact runs collapse or reverse and need continuation",
                    );
                    return Err(corner::name_rail_limit(
                        refusal,
                        distances,
                        &direction,
                        &[(start, a), (end, b)]
                            .map(|(old, v)| corner::foot_track(model, run, old, v, &crossings)),
                        dec,
                    )
                    .map_err(unknown)?);
                }
            }
            let curve = model
                .geom_mut()
                .add_curve(run.definition.contacts[i].clone());
            let edge = model.add_edge(Edge {
                curve,
                sense: input.sense,
                start: input.start.map(|v| run.ends[&(v, *face)]),
                end: input.end.map(|v| run.ends[&(v, *face)]),
                tolerance: None,
            });
            edit.edges.insert((*face, run.edge), edge);
            rails.push((edge, reverse(run.senses[i])));
        }
        let paths = if input.start.is_none() && input.end.is_none() {
            vec![vec![rails[0]], vec![rails[1]]]
        } else {
            let mut path = Vec::new();
            for rail in rails {
                path.push(rail);
                let end = edge_blend::ends(model, rail.0, rail.1).1.unwrap();
                let old = if rail.1 == Sense::Same {
                    input.end.unwrap()
                } else {
                    input.start.unwrap()
                };
                chain(model, end, &run.caps[&old], &mut path)?;
            }
            vec![path]
        };
        let face = crate::extrude::face(
            model,
            run.definition.surface.clone(),
            if run.definition.surface_same_sense {
                Sense::Same
            } else {
                Sense::Reversed
            },
            paths,
            None,
            vec![run.definition.origin.clone()],
        );
        edit.faces.push((run.faces[0], face));
    }
    let result = edge_blend::apply(model, body, &edit)?;
    Ok((result, runs.into_iter().map(|run| run.definition).collect()))
}
