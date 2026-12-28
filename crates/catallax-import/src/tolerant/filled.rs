//! The body of a file as the one solid model.
//!
//! The file says which corners, edges and faces there are. What it leaves out is
//! found here and stored: which part of its curve an edge is, its copy on each
//! face that is not flat, and how far the two are apart. Nothing is moved. An
//! edge gets the widest gap found as its tolerance, and a corner that of its
//! edges with its own distance from their ends.
//!
//! A place where a side of a face's parameters is one point is a corner in the
//! model and no edge, so an edge of no length that a file writes there is left
//! out.

use std::collections::BTreeMap;

use catallax_numbers::{Decider, MarkLog, Rational, Refusal};
use catallax_shapes::binary64::vector::{V, length, sub};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};
use catallax_shapes::{CurveId, Point3, PointDef, SurfaceId};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, EdgeId, Face, FaceId, Followed, Loop, LoopEdge, Lump,
    Model, Sense, Shell, ShellId, Tolerance, Vertex, VertexId, follow_loop, widest_gap,
};

use super::stored::{Shapes, first_turn, whole};
use super::{Error, TolerantBody, TolerantUse};
use crate::geometry_source::{AngleUnit, EntityId, ParsedStep, Topology, rules};

/// A file's body in the model.
#[derive(Debug)]
pub struct Filled {
    /// The model that holds it alone.
    pub model: Model,
    /// The body.
    pub body: BodyId,
    /// Each face by its name in the file, in the file's order.
    pub faces: Vec<(String, FaceId)>,
    /// How many shells the file states the wrong way round. They are turned.
    pub turned: usize,
}

/// Places in each smooth piece of an edge that it is compared with a flat face
/// at.
const FLAT_PLACES: u32 = 4;

fn broken(name: &str, detail: &str) -> Error {
    Refusal::new(
        "import.tolerant-broken-topology",
        format!("{name}: {detail}"),
    )
    .into()
}
fn entity(name: &str) -> Result<EntityId, Error> {
    name.strip_prefix('#')
        .and_then(|id| id.parse().ok())
        .ok_or_else(|| broken(name, "it is no entity of the file"))
}
fn exact(name: &str, x: f64) -> Result<Rational, Error> {
    Rational::from_f64_exact(x).ok_or_else(|| broken(name, "a number is not finite"))
}
fn sense(same: bool) -> Sense {
    if same { Sense::Same } else { Sense::Reversed }
}

/// An edge once its curve is known.
struct Span {
    curve: CurveId,
    /// The part of the curve, the lower parameter first.
    range: [f64; 2],
    /// Whether the edge runs along the curve.
    along: bool,
    gap: f64,
    places: u32,
}

/// A use of an edge, in the order the face goes round.
#[derive(Clone, Copy)]
struct Step {
    edge: usize,
    forward: bool,
}

/// A loop of a face: its edges, or the one corner it is.
enum Ring {
    Edges(Vec<Step>, Vec<Option<Followed>>),
    Corner(usize),
}

/// A surface of the file once it is stored.
#[derive(Clone, Copy)]
struct Known {
    id: SurfaceId,
    back: bool,
    part: [Option<[f64; 2]>; 2],
}

struct Side {
    surface: SurfaceId,
    sense: Sense,
    rings: Vec<Ring>,
}

/// Puts one body of a file into a model of its own.
pub(super) fn fill(
    source: &ParsedStep,
    length_mm: &Rational,
    angles: &AngleUnit,
    body: &TolerantBody,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let mut model = Model::new();
    let mut shapes = Shapes::new(source, length_mm, angles);
    let corners: Vec<V> = body
        .vertices
        .iter()
        .map(|v| v.source.point.each_ref().map(Rational::to_f64_nearest))
        .collect();
    let mut spans: Vec<Option<Span>> = Vec::with_capacity(body.edges.len());
    let mut used = vec![false; body.edges.len()];
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        for step in face.loops.iter().flat_map(|ring| &ring.edges) {
            used[step.edge] = true;
        }
    }
    for (edge, used) in body.edges.iter().zip(used) {
        spans.push(if used && !edge.degenerate {
            Some(span(&mut model, source, &shapes, edge, &corners, dec)?)
        } else {
            None
        });
    }
    let mut surfaces: BTreeMap<EntityId, Known> = BTreeMap::new();
    let mut sides = Vec::new();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        dec.check_deadline()?;
        let id = match source.topology(entity(&face.name)?, dec)? {
            Topology::Face {
                surface: Some(surface),
                ..
            } => surface,
            _ => return Err(broken(&face.name, "a face has no surface")),
        };
        let known = match surfaces.get(&id) {
            Some(known) => *known,
            None => {
                let stored = shapes.surface(id, dec)?;
                let known = Known {
                    id: model.geom_mut().add_surface(stored.shape),
                    back: stored.back,
                    part: stored.part,
                };
                surfaces.insert(id, known);
                known
            }
        };
        let Known {
            id: surface,
            back,
            part,
        } = known;
        let same = face.same_sense != back;
        let form = model.geom().surface_form(surface, dec)?;
        let mut rings = Vec::with_capacity(face.loops.len());
        for ring in &face.loops {
            if let Some(corner) = ring.vertex {
                rings.push(Ring::Corner(corner));
                continue;
            }
            let steps = steps(&ring.edges, ring.orientation, &spans);
            if steps.is_empty() {
                let Some(first) = ring.edges.first() else {
                    return Err(broken(&face.name, "a loop is empty"));
                };
                rings.push(Ring::Corner(body.edges[first.edge].vertices[0]));
                continue;
            }
            let copies = copies(&model, form, part, &steps, same, &mut spans, dec)?;
            rings.push(Ring::Edges(steps, copies));
        }
        // A closed surface with nothing else on it is a whole face, and the
        // point a file writes for want of a loop says nothing.
        if rings.iter().all(|ring| matches!(ring, Ring::Corner(_))) {
            rings.clear();
        }
        sides.push(Side {
            surface,
            sense: sense(same),
            rings,
        });
    }
    build(model, body, &corners, spans, sides, dec)
}

/// The edges of a loop the way the face goes round them.
fn steps(uses: &[TolerantUse], orientation: bool, spans: &[Option<Span>]) -> Vec<Step> {
    let mut steps: Vec<Step> = uses
        .iter()
        .filter(|step| spans[step.edge].is_some())
        .map(|step| Step {
            edge: step.edge,
            forward: step.forward == orientation,
        })
        .collect();
    if !orientation {
        steps.reverse();
    }
    steps
}

/// An edge's curve, and the part of it between the edge's corners.
fn span(
    model: &mut Model,
    source: &ParsedStep,
    shapes: &Shapes<'_>,
    edge: &super::TolerantEdge,
    corners: &[V],
    dec: &mut Decider,
) -> Result<Span, Error> {
    let name = &edge.name;
    let stored = match source.topology(entity(name)?, dec)? {
        Topology::Edge {
            curve: Some(curve), ..
        } => shapes.curve(curve, dec)?,
        _ => return Err(broken(name, "an edge has no curve")),
    };
    let along = edge.curve_same_sense != stored.back;
    let curve = model.geom_mut().add_curve(stored.shape);
    let form = form_of(model, curve, name, dec)?;
    let ends = edge.vertices.map(|v| corners[v]);
    let mut feet = [0.0; 2];
    for (foot, end) in feet.iter_mut().zip(ends) {
        dec.charge_work(1)?;
        *foot = form
            .nearest(whole(form, end), end, || true)
            .ok_or_else(|| broken(name, "no point of its curve is near its end"))?
            .t;
    }
    let extent = rules::Extent {
        turn: form.period().filter(|_| form.limits().is_none()),
        limits: form.limits(),
    };
    let closes = || Ok::<_, Error>(form.period().is_some());
    let one = edge.vertices[0] == edge.vertices[1];
    let [start, end] = rules::edge_range(feet, along, one, &extent, closes)?;
    let mut range = [start.min(end), start.max(end)];
    if form.limits().is_none() && form.period().is_some() {
        range = first_turn(range);
    } else if let (Some([low, _]), Some(turn)) = (form.limits(), form.period()) {
        // Over the joint of a spline that closes, it runs on.
        let by = ((range[0] - low) / turn + 1e-12).floor() * turn;
        range = range.map(|t| t - by);
    }
    if range[0] >= range[1] {
        return Err(broken(name, "an edge has no length on its curve"));
    }
    let gap = form.rounding(form.point(range[0]));
    Ok(Span {
        curve,
        range,
        along,
        gap,
        places: 0,
    })
}

fn form_of<'a>(
    model: &'a Model,
    curve: CurveId,
    name: &str,
    dec: &mut Decider,
) -> Result<&'a CurveForm, Error> {
    model
        .geom()
        .curve_form(curve, dec)?
        .ok_or_else(|| broken(name, "its curve has no parameters"))
}

/// The copies of a loop's edges on their face, and what they add to the gaps. A
/// flat face needs none: an edge's copy there is its own foot.
fn copies(
    model: &Model,
    surface: &SurfaceForm,
    part: [Option<[f64; 2]>; 2],
    steps: &[Step],
    leftwards: bool,
    spans: &mut [Option<Span>],
    dec: &mut Decider,
) -> Result<Vec<Option<Followed>>, Error> {
    let mut uses = Vec::with_capacity(steps.len());
    for step in steps {
        let span = spans[step.edge].as_ref().expect("a used edge");
        uses.push(LoopEdge {
            curve: form_of(model, span.curve, "edge", dec)?,
            range: span.range,
            forward: step.forward == span.along,
        });
    }
    let found: Vec<(f64, u32, Option<Followed>)> =
        if let SurfaceForm::Round(frame, Round::Plane) = surface {
            let mut out = Vec::with_capacity(uses.len());
            for on in &uses {
                let breaks = on.curve.breaks(on.range);
                dec.charge_work(1 + breaks.len() as u64 / 16)?;
                let mut widest: f64 = 0.0;
                let off = |t: f64| frame.local(on.curve.point(t))[2].abs();
                for part in breaks.windows(2) {
                    let part = [part[0], part[1]];
                    widest = widest.max(widest_gap(off, part, FLAT_PLACES, widest));
                }
                let places = (breaks.len() as u32 - 1) * FLAT_PLACES;
                out.push((widest, places, None));
            }
            out
        } else {
            follow_loop(surface, part, &uses, leftwards, dec)?
                .into_iter()
                .map(|copy| (copy.gap_mm, copy.places, Some(copy)))
                .collect()
        };
    let mut out = Vec::with_capacity(steps.len());
    for (step, (gap, places, copy)) in steps.iter().zip(found) {
        let span = spans[step.edge].as_mut().expect("a used edge");
        let lost = surface.rounding(uses_point(model, span, dec)?);
        span.gap = span.gap.max(gap + lost);
        span.places += places;
        out.push(copy);
    }
    Ok(out)
}

fn uses_point(model: &Model, span: &Span, dec: &mut Decider) -> Result<V, Error> {
    Ok(form_of(model, span.curve, "edge", dec)?.point(span.range[0]))
}

fn build(
    mut model: Model,
    body: &TolerantBody,
    corners: &[V],
    spans: Vec<Option<Span>>,
    sides: Vec<Side>,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let floor = body.options.initial_mm.to_f64_nearest();
    // A corner holds the ends of its edges with all that they may be off.
    let mut reach: Vec<Option<(f64, u32)>> = vec![None; corners.len()];
    for (edge, span) in body.edges.iter().zip(&spans) {
        let Some(span) = span else { continue };
        let form = form_of(&model, span.curve, &edge.name, dec)?;
        let ends = if span.along {
            span.range
        } else {
            [span.range[1], span.range[0]]
        };
        for (vertex, t) in edge.vertices.into_iter().zip(ends) {
            let off = length(sub(form.point(t), corners[vertex]));
            let (most, places) = reach[vertex].unwrap_or((floor, 0));
            reach[vertex] = Some((most.max(span.gap.max(floor) + off), places + 1));
        }
    }
    for side in &sides {
        let form = model.geom().surface_form(side.surface, dec)?;
        for ring in &side.rings {
            let Ring::Corner(corner) = ring else { continue };
            dec.charge_work(1)?;
            let p = corners[*corner];
            let across = form
                .limits()
                .map(|ends| ends.filter(|e| e.iter().all(|x| x.is_finite())))
                .map(|ends| ends.unwrap_or([-1.0, 1.0]));
            let foot = form
                .nearest(across, p, None, || true)
                .ok_or_else(|| broken("vertex", "its face has no point near it"))?;
            let (most, places) = reach[*corner].unwrap_or((floor, 0));
            reach[*corner] = Some((most.max(foot.at.gap + form.rounding(p)), places + 1));
        }
    }
    let mut vertices: Vec<Option<VertexId>> = vec![None; corners.len()];
    for (index, reach) in reach.iter().enumerate() {
        let Some((mm, places)) = reach else { continue };
        let source = &body.vertices[index].source;
        let [x, y, z] = source.point.clone();
        let point = PointDef::Explicit(Point3::new(x.into(), y.into(), z.into()));
        let point = model.geom_mut().add_point(point);
        vertices[index] = Some(model.add_vertex(Vertex {
            point,
            tolerance: Some(Tolerance::measured(exact(&source.name, *mm)?, *places)?),
        }));
    }
    let mut edges: Vec<Option<EdgeId>> = Vec::with_capacity(spans.len());
    for (edge, span) in body.edges.iter().zip(&spans) {
        let Some(span) = span else {
            edges.push(None);
            continue;
        };
        let mm = exact(&edge.name, span.gap.max(floor))?;
        let stored = Edge {
            curve: span.curve,
            sense: sense(span.along),
            start: vertices[edge.vertices[0]],
            end: vertices[edge.vertices[1]],
            tolerance: Some(Tolerance::measured(mm, span.places)?),
        };
        let range = [
            exact(&edge.name, span.range[0])?,
            exact(&edge.name, span.range[1])?,
        ];
        edges.push(Some(model.add_ranged_edge(stored, range)));
    }
    let solid = body.declared_solid;
    let mut turned = vec![false; body.shells.len()];
    let mut order = vec![(0..body.shells.len()).collect()];
    if solid && body.shells.len() > 1 {
        // Looked at in a copy, so that nothing of it stays in the model.
        let mut trial = model.clone();
        let (shells, _) = faces_of(&mut trial, body, &vertices, &edges, &sides, &turned);
        (order, turned) = material(&mut trial, &shells, dec)?;
    }
    let (shells, faces) = faces_of(&mut model, body, &vertices, &edges, &sides, &turned);
    let lumps = order
        .iter()
        .map(|own: &Vec<usize>| own.iter().map(|&i| shells[i]).collect())
        .collect();
    let body = add_body(&mut model, lumps, solid);
    Ok(Filled {
        model,
        body,
        faces,
        turned: turned.into_iter().filter(|turned| *turned).count(),
    })
}

/// Adds the shells of a body with their faces. One that is `turned` gets every
/// face the other way round.
fn faces_of(
    model: &mut Model,
    body: &TolerantBody,
    vertices: &[Option<VertexId>],
    edges: &[Option<EdgeId>],
    sides: &[Side],
    turned: &[bool],
) -> (Vec<ShellId>, Vec<(String, FaceId)>) {
    let mut shells = Vec::with_capacity(body.shells.len());
    let mut faces = Vec::with_capacity(sides.len());
    let mut sides = sides.iter();
    for (shell, turned) in body.shells.iter().zip(turned) {
        let mut own = Vec::with_capacity(shell.faces.len());
        for (face, side) in shell.faces.iter().zip(&mut sides) {
            let mut loops = Vec::with_capacity(side.rings.len());
            for ring in &side.rings {
                let ring = match ring {
                    Ring::Corner(corner) => {
                        Loop::Vertex(vertices[*corner].expect("measured above"))
                    }
                    Ring::Edges(steps, copies) => {
                        let mut uses = Vec::with_capacity(steps.len());
                        for (step, copy) in steps.iter().zip(copies) {
                            let coedge = Coedge {
                                edge: edges[step.edge].expect("a used edge"),
                                sense: sense(step.forward != *turned),
                            };
                            uses.push(match copy {
                                Some(copy) => model.add_traced_coedge(coedge, copy.trace.clone()),
                                None => model.add_coedge(coedge),
                            });
                        }
                        if *turned {
                            uses.reverse();
                        }
                        Loop::Coedges(uses)
                    }
                };
                loops.push(model.add_loop(ring));
            }
            let id = model.add_face(Face {
                surface: side.surface,
                sense: sense((side.sense == Sense::Same) != *turned),
                loops,
                tolerance: None,
            });
            faces.push((face.name.clone(), id));
            own.push(id);
        }
        shells.push(model.add_shell(Shell { faces: own }));
    }
    (shells, faces)
}

fn add_body(model: &mut Model, lumps: Vec<Vec<ShellId>>, solid: bool) -> BodyId {
    let lumps = lumps
        .into_iter()
        .map(|shells| model.add_lump(Lump { shells }))
        .collect();
    model.add_body(Body {
        kind: if solid {
            BodyKind::Solid
        } else {
            BodyKind::Surface
        },
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    })
}

/// Which shells bound each piece of material of a solid, the outer one first, and
/// which of them the file states the wrong way round.
///
/// Files list pieces that lie apart as hollows of the first, and some state a
/// hollow with its faces looking out. Where the shells lie settles both: one
/// inside an odd number of others is a hollow and has to look in, and one inside
/// none or an even number is a piece and has to look out. The first is taken as
/// it is.
fn material(
    trial: &mut Model,
    shells: &[ShellId],
    dec: &mut Decider,
) -> Result<(Vec<Vec<usize>>, Vec<bool>), Error> {
    let count = shells.len();
    let body = add_body(trial, vec![shells.to_vec()], true);
    let volumes: Vec<Option<f64>> = trial
        .shell_measures(body, dec)?
        .into_iter()
        .map(|measure| measure.map(|measure| measure.volume))
        .collect();
    let mut boxes = Vec::with_capacity(count);
    for shell in shells {
        boxes.push(reach(trial, *shell, dec)?);
    }
    // Only a shell whose box holds another's can hold the shell.
    let mut pairs = Vec::new();
    let mut asked = Vec::new();
    for inner in 0..count {
        let places = places_on(trial, shells[inner], dec)?;
        for outer in (0..count).filter(|&outer| outer != inner) {
            let round = boxes[outer]
                .iter()
                .zip(&boxes[inner])
                .all(|(a, b)| a[0] <= b[0] && a[1] >= b[1]);
            if round {
                pairs.push((inner, outer, places.len()));
                asked.extend(places.iter().map(|place| (shells[outer], *place)));
            }
        }
    }
    let mut within: Vec<Vec<usize>> = vec![Vec::new(); count];
    if !asked.is_empty() {
        let winds = trial.shells_wind(body, &asked, dec)?;
        let mut winds = winds.into_iter();
        for (inner, outer, count) in pairs {
            // All of it: parts that a file lists as hollows can reach into each
            // other.
            let own: Vec<_> = winds.by_ref().take(count).collect();
            if count > 0 && own.iter().all(|w| w.is_some_and(|w| w.abs() > 0.5)) {
                within[inner].push(outer);
            }
        }
    }
    let hollow = |i: usize| within[i].len() % 2 == 1;
    let turned = (0..count)
        .map(|i| i > 0 && volumes[i].is_some_and(|volume| (volume < 0.0) != hollow(i)))
        .collect();
    let mut order: Vec<Vec<usize>> = Vec::new();
    for piece in (0..count).filter(|&i| !hollow(i)) {
        let mut own = vec![piece];
        // Its hollows are inside it and inside nothing else that it is not in.
        own.extend((0..count).filter(|&i| {
            hollow(i) && within[i].contains(&piece) && within[i].len() == within[piece].len() + 1
        }));
        order.push(own);
    }
    Ok((order, turned))
}

/// Places spread over a shell: the middles of some of its edges, or a place on a
/// face where it has none.
fn places_on(model: &Model, shell: ShellId, dec: &mut Decider) -> Result<Vec<V>, Error> {
    const PLACES: usize = 8;
    let faces = &model.shell(shell).faces;
    let mut edges: Vec<EdgeId> = faces
        .iter()
        .flat_map(|face| &model.face(*face).loops)
        .filter_map(|ring| match model.loop_(*ring) {
            Loop::Coedges(uses) => Some(uses),
            Loop::Vertex(_) => None,
        })
        .flatten()
        .map(|coedge| model.coedge(*coedge).edge)
        .collect();
    edges.sort_unstable();
    edges.dedup();
    let step = edges.len().div_ceil(PLACES).max(1);
    let mut out = Vec::new();
    for edge in edges.iter().step_by(step) {
        let range = model.edge_range(*edge).expect("every edge has one");
        let [low, high] = range.each_ref().map(Rational::to_f64_nearest);
        let form = form_of(model, model.edge(*edge).curve, "edge", dec)?;
        out.push(form.point(0.5 * (low + high)));
    }
    if out.is_empty()
        && let Some(face) = faces.first()
    {
        let form = model.geom().surface_form(model.face(*face).surface, dec)?;
        out.extend(
            form.all()
                .map(|all| form.point(all.map(|[a, b]| 0.5 * (a + b)))),
        );
    }
    Ok(out)
}

/// The box round the edges of a shell, or round its faces where it has none.
fn reach(model: &Model, shell: ShellId, dec: &mut Decider) -> Result<[[f64; 2]; 3], Error> {
    let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    let mut take = |own: [[f64; 2]; 3]| {
        for (out, own) in out.iter_mut().zip(own) {
            *out = [out[0].min(own[0]), out[1].max(own[1])];
        }
    };
    for face in &model.shell(shell).faces {
        let face = model.face(*face);
        let mut bare = true;
        for ring in &face.loops {
            let Loop::Coedges(uses) = model.loop_(*ring) else {
                continue;
            };
            for coedge in uses {
                bare = false;
                let edge = model.coedge(*coedge).edge;
                let range = model.edge_range(edge).expect("every edge has one");
                let range = range.each_ref().map(Rational::to_f64_nearest);
                take(form_of(model, model.edge(edge).curve, "edge", dec)?.bounds(range));
            }
        }
        if bare {
            let surface = model.geom().surface_form(face.surface, dec)?;
            take(surface.bounds(surface.limited()));
        }
    }
    Ok(out)
}
