//! Solids with one thing wrong. Each fault is put into a sound body of the model
//! by hand, so what is right is known without asking the kernel: a face turned
//! over is wrong because it was turned over. Two of the changes are harmless, and
//! a check that calls those broken is no better than one that misses the others.
#![allow(dead_code)]

use std::collections::BTreeMap;

use catallax_import::tolerant::Filled;
use catallax_numbers::{Decider, MarkLog, Rational, Real};
use catallax_shapes::{Isometry, Point3, PointDef, RVector3};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, CoedgeId, Edge, EdgeId, FaceId, Loop, Lump, Model, Sense,
    Shell, ShellId, Tolerance, Trace, TracePath, Vertex, VertexId, transformed_body,
};

type V = [f64; 3];

/// What is done to a body.
pub const WAYS: [&str; 22] = [
    "a face looks the other way",
    "a face is turned with its loops",
    "a face is moved a little",
    "a face is moved far",
    "an edge is moved a little",
    "an edge is moved far",
    "a corner is moved a little",
    "a corner is moved far",
    "a face is left out",
    "two faces have each other's surfaces",
    "an edge ends early",
    "a copy of an edge is beside it",
    "a shell is there twice",
    "a shell and its copy a little aside",
    "a shell and its copy farther aside",
    "a shell and its copy far aside",
    "a hollow far outside",
    "every face looks the other way",
    "everything is turned inside out",
    "a tolerance is less than the gap",
    "a tolerance takes up the body",
    "the body is moved",
];

/// Whether a way leaves a solid.
pub fn harmless(way: usize) -> bool {
    WAYS[way] == "a shell and its copy far aside" || WAYS[way] == "the body is moved"
}

/// What is said of a face that can be turned over and leave another solid: on a
/// ball the other side of its loops is a face too, and a dome becomes a dent.
const OTHER: &str = "on a surface that closes beyond its loops";

/// Whether an answer is right: whether the check passed what it had to pass, and
/// nothing else.
pub fn right(way: usize, what: &str, passed: bool) -> bool {
    passed == harmless(way) || what.contains(OTHER)
}

/// Numbers that look like chance and are the same every time.
pub struct Chance(pub u64);
impl Chance {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        ((x ^ (x >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn of<T: Copy>(&mut self, all: &[T]) -> T {
        all[((self.next() * all.len() as f64) as usize).min(all.len() - 1)]
    }
    fn way(&mut self) -> V {
        loop {
            let v: V = std::array::from_fn(|_| 2.0 * self.next() - 1.0);
            let size = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            if (0.2..1.0).contains(&size) {
                return v.map(|x| x / size);
            }
        }
    }
}

fn exact(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap()
}

/// The changes to the entities of a body.
#[derive(Default)]
struct Changes {
    looks_back: Vec<FaceId>,
    turned: Vec<FaceId>,
    left_out: Vec<FaceId>,
    surfaces: BTreeMap<FaceId, catallax_shapes::SurfaceId>,
    edges: BTreeMap<EdgeId, EdgeId>,
    vertices: BTreeMap<VertexId, VertexId>,
    traces: BTreeMap<CoedgeId, Trace>,
}

fn other(sense: Sense) -> Sense {
    match sense {
        Sense::Same => Sense::Reversed,
        Sense::Reversed => Sense::Same,
    }
}

/// The body again with its changes, and with everything else as it was.
fn rebuilt(model: &mut Model, body: BodyId, changes: &Changes) -> BodyId {
    let mut edges: BTreeMap<EdgeId, EdgeId> = BTreeMap::new();
    let mut lumps = Vec::new();
    for lump in model.body(body).lumps.clone() {
        let mut shells = Vec::new();
        for shell in model.lump(lump).shells.clone() {
            let mut faces = Vec::new();
            for id in model.shell(shell).faces.clone() {
                if changes.left_out.contains(&id) {
                    continue;
                }
                let turned = changes.turned.contains(&id);
                let mut face = model.face(id).clone();
                if let Some(surface) = changes.surfaces.get(&id) {
                    face.surface = *surface;
                }
                if turned != changes.looks_back.contains(&id) {
                    face.sense = other(face.sense);
                }
                face.loops = face
                    .loops
                    .iter()
                    .map(|ring| {
                        let ring = match model.loop_(*ring).clone() {
                            Loop::Vertex(v) => {
                                Loop::Vertex(changes.vertices.get(&v).copied().unwrap_or(v))
                            }
                            Loop::Coedges(mut uses) => {
                                if turned {
                                    uses.reverse();
                                }
                                Loop::Coedges(
                                    uses.into_iter()
                                        .map(|id| use_of(model, id, turned, changes, &mut edges))
                                        .collect(),
                                )
                            }
                        };
                        model.add_loop(ring)
                    })
                    .collect();
                faces.push(model.add_face(face));
            }
            shells.push(model.add_shell(Shell { faces }));
        }
        lumps.push(shells);
    }
    of_shells(model, lumps)
}

fn use_of(
    model: &mut Model,
    id: CoedgeId,
    turned: bool,
    changes: &Changes,
    edges: &mut BTreeMap<EdgeId, EdgeId>,
) -> CoedgeId {
    let mut coedge = model.coedge(id).clone();
    let source = coedge.edge;
    let trace = changes.traces.get(&id).or(model.trace(id)).cloned();
    let made = edges.get(&source).copied();
    coedge.edge = made.unwrap_or_else(|| {
        let base = changes.edges.get(&source).copied().unwrap_or(source);
        let mut edge: Edge = model.edge(base).clone();
        for end in [&mut edge.start, &mut edge.end].into_iter().flatten() {
            if let Some(moved) = changes.vertices.get(end) {
                *end = *moved;
            }
        }
        match model.edge_range(base).cloned() {
            Some(range) => model.add_ranged_edge(edge, range),
            None => model.add_edge(edge),
        }
    });
    edges.insert(source, coedge.edge);
    if turned {
        coedge.sense = other(coedge.sense);
    }
    let coedge = Coedge { ..coedge };
    match trace {
        Some(trace) => model.add_traced_coedge(coedge, trace),
        None => model.add_coedge(coedge),
    }
}

pub fn of_shells(model: &mut Model, lumps: Vec<Vec<ShellId>>) -> BodyId {
    let lumps = lumps
        .into_iter()
        .map(|shells| model.add_lump(Lump { shells }))
        .collect();
    model.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    })
}

fn shells(model: &Model, body: BodyId) -> Vec<Vec<ShellId>> {
    let lumps = &model.body(body).lumps;
    lumps
        .iter()
        .map(|lump| model.lump(*lump).shells.clone())
        .collect()
}

fn shift(way: V, by: f64) -> Isometry {
    let [x, y, z] = way.map(|x| exact(x * by));
    Isometry::translation(RVector3::new(x, y, z))
}

fn aside(model: &mut Model, body: BodyId, way: V, by: f64) -> BodyId {
    transformed_body(model, body, &shift(way, by), |origin| origin.clone())
}

/// A body with one thing done to it, and what was done. `None` where the body has
/// nothing to do it to.
pub fn broken(sound: &Filled, way: usize, chance: &mut Chance) -> Option<(Model, BodyId, String)> {
    let mut model = sound.model.clone();
    let m = &mut model;
    let body = sound.body;
    let mut dec = Decider::default();
    let (faces, edges, vertices) = (
        m.faces_of_body(body),
        m.edges_of_body(body),
        m.vertices_of_body(body),
    );
    let place = |m: &Model, v: VertexId| -> V {
        let p = m.geom().position(m.vertex(v).point);
        [&p.x, &p.y, &p.z].map(|x| x.as_rational().map_or(f64::NAN, |x| x.to_f64_nearest()))
    };
    let mut low = [f64::INFINITY; 3];
    let mut high = [f64::NEG_INFINITY; 3];
    let mut most = 1e-7f64;
    let mut take = |p: V| {
        for i in 0..3 {
            (low[i], high[i]) = (low[i].min(p[i]), high[i].max(p[i]));
        }
    };
    for v in &vertices {
        take(place(m, *v));
        let tolerance = m.vertex(*v).tolerance.as_ref();
        most = most.max(tolerance.map_or(0.0, |t| t.mm().to_f64_nearest()));
    }
    for e in &edges {
        let edge = m.edge(*e);
        let tolerance = edge.tolerance.as_ref();
        most = most.max(tolerance.map_or(0.0, |t| t.mm().to_f64_nearest()));
        let form = m.geom().curve_form(edge.curve, &mut dec).ok()??;
        let range = m.edge_range(*e)?.each_ref().map(|t| t.to_f64_nearest());
        for k in 0..=8 {
            take(form.point(range[0] + (range[1] - range[0]) * f64::from(k) / 8.0));
        }
    }
    let size = (0..3)
        .map(|i| (high[i] - low[i]).powi(2))
        .sum::<f64>()
        .sqrt();
    if size <= 0.0 || !size.is_finite() {
        return None;
    }
    // Clearly more than what the tolerances take up.
    let little = little_of(most, size) * (1.0 + 9.0 * chance.next());
    let far = size * (0.1 + 0.4 * chance.next());
    let along = chance.way();
    let mut changes = Changes::default();
    let mut other = "";
    let name = WAYS[way];
    // Across a face at a place on one of its edges, or along any way for one
    // without edges.
    let across = |m: &Model, face: FaceId| -> Option<V> {
        let stored = m.face(face);
        let form = m
            .geom()
            .surface_form(stored.surface, &mut Decider::default())
            .ok()?;
        let ring = stored.loops.iter().find_map(|l| match m.loop_(*l) {
            Loop::Coedges(uses) => uses.first().copied(),
            Loop::Vertex(_) => None,
        })?;
        let edge = m.coedge(ring).edge;
        let curve = m
            .geom()
            .curve_form(m.edge(edge).curve, &mut Decider::default())
            .ok()??;
        let range = m.edge_range(edge)?.each_ref().map(|t| t.to_f64_nearest());
        let p = curve.point(0.37 * range[0] + 0.63 * range[1]);
        let foot = form.nearest(form.limited(), p, None, || true)?;
        form.normal(foot.at.uv)
    };
    match name {
        "a face looks the other way" => {
            let face = chance.of(&faces);
            changes.looks_back.push(face);
            let form = m.geom().surface_form(m.face(face).surface, &mut dec).ok()?;
            if form.poles(1e-7).iter().any(|poles| !poles.is_empty()) || form.all().is_some() {
                other = OTHER;
            }
        }
        "a face is turned with its loops" => {
            // A shell of one face without edges is then a whole shell turned.
            changes.turned.push(chance.of(&faces));
        }
        "every face looks the other way" => changes.looks_back = faces.clone(),
        "everything is turned inside out" => changes.turned = faces.clone(),
        "a face is left out" => {
            let face = chance.of(&faces);
            if m.face(face).loops.is_empty() {
                return None;
            }
            changes.left_out.push(face);
        }
        "a face is moved a little" | "a face is moved far" => {
            let face = chance.of(&faces);
            let by = if name.ends_with("far") { far } else { little };
            let way = across(m, face)?;
            let moved = shift(way, by).surface(m.geom().surface(m.face(face).surface));
            let surface = m.geom_mut().add_surface(moved);
            changes.surfaces.insert(face, surface);
        }
        "two faces have each other's surfaces" => {
            let (one, two) = (chance.of(&faces), chance.of(&faces));
            let (a, b) = (m.face(one).surface, m.face(two).surface);
            // Two faces on one plane are the same with it.
            let [p, q] = [across(m, one)?, across(m, two)?];
            let same = (0..3).map(|i| p[i] * q[i]).sum::<f64>().abs() > 0.99;
            if a == b || same {
                return None;
            }
            changes.surfaces = BTreeMap::from([(one, b), (two, a)]);
        }
        "an edge is moved a little" | "an edge is moved far" => {
            let edge = chance.of(&edges);
            let by = if name.ends_with("far") { far } else { little };
            let map = shift(along, by);
            // Along itself a line is where it was.
            let form = m.geom().curve_form(m.edge(edge).curve, &mut dec).ok()??;
            let range = m.edge_range(edge)?.each_ref().map(|t| t.to_f64_nearest());
            let slope = form.jet(range[0])[1];
            let long = slope.iter().map(|x| x * x).sum::<f64>().sqrt();
            if (0..3).map(|i| slope[i] * along[i]).sum::<f64>().abs() > 0.8 * long {
                return None;
            }
            let moved = map.curve(m.geom().curve(m.edge(edge).curve))?;
            let mut stored = m.edge(edge).clone();
            let range = m.edge_range(edge)?.clone();
            stored.curve = m.geom_mut().add_curve(moved);
            let made = m.add_ranged_edge(stored, range);
            changes.edges.insert(edge, made);
        }
        "a corner is moved a little" | "a corner is moved far" => {
            if vertices.is_empty() {
                return None;
            }
            let vertex = chance.of(&vertices);
            let by = if name.ends_with("far") { far } else { little };
            let p = place(m, vertex);
            let [x, y, z] = [0, 1, 2].map(|i| Real::from(exact(p[i] + by * along[i])));
            let point = m
                .geom_mut()
                .add_point(PointDef::Explicit(Point3::new(x, y, z)));
            let tolerance = m.vertex(vertex).tolerance.clone();
            let made = m.add_vertex(Vertex { point, tolerance });
            changes.vertices.insert(vertex, made);
        }
        "an edge ends early" => {
            let edge = chance.of(&edges);
            let stored = m.edge(edge).clone();
            let range = m.edge_range(edge)?.clone();
            let form = m.geom().curve_form(stored.curve, &mut dec).ok()??;
            let ends = range.each_ref().map(|t| t.to_f64_nearest());
            let early = ends[1] - 0.3 * (ends[1] - ends[0]);
            let (a, b) = (form.point(early), form.point(ends[1]));
            let gap = (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
            if gap < little {
                return None;
            }
            let made = m.add_ranged_edge(stored, [range[0].clone(), exact(early)]);
            changes.edges.insert(edge, made);
        }
        "a copy of an edge is beside it" => {
            let uses: Vec<CoedgeId> = edges
                .iter()
                .flat_map(|e| m.coedges_of_edge(*e))
                .filter(|c| m.trace(*c).is_some())
                .collect();
            if uses.is_empty() {
                return None;
            }
            let coedge = chance.of(&uses);
            let (_, face) = m.owner_of_coedge(coedge)?;
            let form = m.geom().surface_form(m.face(face).surface, &mut dec).ok()?;
            let trace = m.trace(coedge)?.clone();
            let edge = m.coedge(coedge).edge;
            let range = m.edge_range(edge)?.each_ref().map(|t| t.to_f64_nearest());
            let at = trace
                .place(range, 0.5 * (range[0] + range[1]), &mut dec)
                .ok()?;
            let slope = form.jet(at).d[1];
            let long = slope.iter().map(|x| x * x).sum::<f64>().sqrt();
            let TracePath::Straight(ends) = &trace.path else {
                return None;
            };
            let step = exact(little / long);
            let moved = ends.as_ref().clone().map(|[u, v]| [u, &v + &step]);
            changes
                .traces
                .insert(coedge, Trace::new(TracePath::Straight(moved.into())));
        }
        "a tolerance is less than the gap" => {
            let mut found = None;
            for edge in &edges {
                let gap = widest(m, *edge, &mut dec)?;
                if gap > 1e-6 && found.is_none_or(|(_, most)| gap > most) {
                    found = Some((*edge, gap));
                }
            }
            let (edge, gap) = found?;
            let mut stored = m.edge(edge).clone();
            stored.tolerance = Some(Tolerance::new(exact(0.4 * gap)).ok()?);
            let range = m.edge_range(edge)?.clone();
            let made = m.add_ranged_edge(stored, range);
            changes.edges.insert(edge, made);
        }
        "a tolerance takes up the body" => {
            // A corner holds its edges, so it is the one to grow.
            if vertices.len() < 2 {
                return None;
            }
            let vertex = chance.of(&vertices);
            let p = place(m, vertex);
            let away = vertices
                .iter()
                .map(|v| {
                    let q = place(m, *v);
                    (0..3).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>().sqrt()
                })
                .fold(0.0, f64::max);
            let point = m.vertex(vertex).point;
            let tolerance = Some(Tolerance::new(exact(1.5 * away)).ok()?);
            let made = m.add_vertex(Vertex { point, tolerance });
            changes.vertices.insert(vertex, made);
        }
        _ => {
            let whole = shells(m, body);
            let out = match name {
                "a shell is there twice" => {
                    let copy = rebuilt(m, body, &Changes::default());
                    let copy = shells(m, copy);
                    whole.into_iter().chain(copy).collect()
                }
                "a shell and its copy a little aside" | "a shell and its copy farther aside" => {
                    let little = name.contains("little");
                    // A move uncovers no more than the area times its length. So
                    // one shorter than the volume by the area leaves the two in
                    // each other, whatever the shape.
                    let (mut volume, mut area) = (0.0, 0.0);
                    for shell in m.shell_measures(body, &mut dec).ok()? {
                        let shell = shell?;
                        (volume, area) = (volume + shell.volume, area + shell.area);
                    }
                    let by = if little { 0.1 } else { 0.9 } * volume / area;
                    if by < little_of(most, size) {
                        return None;
                    }
                    let copy = aside(m, body, along, by);
                    let copy = shells(m, copy);
                    whole.into_iter().chain(copy).collect()
                }
                "a shell and its copy far aside" => {
                    let copy = aside(m, body, along, 3.0 * size);
                    let copy = shells(m, copy);
                    whole.into_iter().chain(copy).collect()
                }
                "a hollow far outside" => {
                    let copy = aside(m, body, along, 3.0 * size);
                    let faces = m.faces_of_body(copy);
                    let turned = Changes {
                        turned: faces,
                        ..Changes::default()
                    };
                    let copy = rebuilt(m, copy, &turned);
                    let mut whole = whole;
                    let hollow = shells(m, copy)[0][0];
                    whole[0].push(hollow);
                    whole
                }
                "the body is moved" => {
                    let copy = aside(m, body, along, far);
                    shells(m, copy)
                }
                _ => unreachable!("{name}"),
            };
            let made = of_shells(m, out);
            return Some((model, made, name.into()));
        }
    }
    let made = rebuilt(m, body, &changes);
    let what = format!("{name} {other} (little {little:.3e}, far {far:.3e})");
    Some((model, made, what))
}

/// The least length that is clearly more than the tolerances of a body take up.
fn little_of(most: f64, size: f64) -> f64 {
    (20.0 * most).max(1e-5 * size)
}

/// The widest gap between an edge and its copies, at 101 places.
fn widest(m: &Model, edge: EdgeId, dec: &mut Decider) -> Option<f64> {
    let form = m.geom().curve_form(m.edge(edge).curve, dec).ok()??;
    let range = m.edge_range(edge)?.each_ref().map(|t| t.to_f64_nearest());
    let mut most = 0.0f64;
    for coedge in m.coedges_of_edge(edge) {
        let (Some(trace), Some((_, face))) = (m.trace(coedge), m.owner_of_coedge(coedge)) else {
            continue;
        };
        let surface = m.geom().surface_form(m.face(face).surface, dec).ok()?;
        for k in 0..=100 {
            let t = range[0] + (range[1] - range[0]) * f64::from(k) / 100.0;
            let p = form.point(t);
            let q = surface.point(trace.place(range, t, dec).ok()?);
            most = most.max((0..3).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>().sqrt());
        }
    }
    Some(most)
}
