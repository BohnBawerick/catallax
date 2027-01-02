//! The body of a file as the one solid model.
//!
//! The file says which corners, edges and faces there are. What it leaves out is
//! found here and stored: which part of its curve an edge is, its copy on each
//! face that is not flat, and how far the two are apart. Nothing is moved. An
//! edge gets the widest gap found as its tolerance, and a corner that of its
//! edges with its own distance from their ends. How far repair took an edge or a
//! corner from the file's own cannot be found any more, so what repair recorded of it
//! counts too.
//!
//! A place where a side of a face's parameters is one point is a corner in the
//! model and no edge, so an edge of no length that a file writes there is left
//! out.

use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

use catallax_numbers::{Decider, MarkLog, Rational, Refusal};
use catallax_shapes::binary64::vector::{V, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};
use catallax_shapes::{CurveId, GeomStore, Point3, PointDef, SurfaceId};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, CoedgeId, Edge, EdgeId, Face, FaceId, Followed, Loop, LoopEdge,
    Lump, Model, Sense, Shell, ShellId, Tolerance, Vertex, VertexId, follow_loop, widest_gap,
};

use super::Error;
use super::draft::{Draft, DraftEdge, DraftFace, DraftUse};
use super::plain::PlainReader;
use super::stored::{Shapes, first_turn, whole};
use crate::geometry_source::{AngleUnit, EntityId, ParsedStep, Topology, rules};

/// A file's body in the model.
#[derive(Clone, Debug)]
pub struct Filled {
    /// The model that holds it alone.
    pub model: Model,
    /// The body.
    pub body: BodyId,
    /// Each face by its name in the file, in the file's order.
    pub faces: Vec<(String, FaceId)>,
    /// How far repair moved a corner of each face at most, in millimetres, in the same
    /// order. It is no gap between the face and its edges.
    pub(super) moved: Vec<f64>,
    /// Each edge by its name in the file, in the file's order. One that is a point has
    /// no edge here.
    pub edges: Vec<(String, Option<EdgeId>)>,
    /// How far each of those edges, or a face of it, may be from the file's own, in
    /// millimetres.
    pub(super) off: Vec<f64>,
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
    /// How far it was from its faces when the file was opened.
    opened: f64,
    places: u32,
    /// How far it or a face of it may be from the file's own.
    off: f64,
}

impl Span {
    fn new(form: &CurveForm, curve: CurveId, range: [f64; 2], along: bool, off: f64) -> Self {
        Self {
            curve,
            range,
            along,
            gap: form.rounding(form.point(range[0])),
            opened: 0.0,
            places: 0,
            off,
        }
    }
    /// How far the edge is from its copies as the file means them.
    fn apart(&self) -> f64 {
        self.gap + self.off
    }
    /// How far it may be.
    fn wide(&self) -> f64 {
        self.apart().max(self.opened)
    }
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
#[derive(Clone, Copy, Debug)]
struct Known {
    id: SurfaceId,
    back: bool,
    part: [Option<[f64; 2]>; 2],
    /// How far it may be from the file's own, in millimetres.
    off: f64,
}

struct Side {
    surface: SurfaceId,
    sense: Sense,
    rings: Vec<Ring>,
    /// How far the surface may be from the file's own.
    off: Option<Tolerance>,
}

/// What to find of a body besides its corners, edges and faces.
#[derive(Clone, Copy, Debug)]
pub(super) struct Asked<'a> {
    /// The tolerance that the file itself states, in millimetres. It is taken for
    /// every edge that is no farther off than it says.
    pub stated: Option<&'a Rational>,
    /// Whether every shell stays in the file's order, each hollow where it is listed.
    pub as_listed: bool,
    /// Whether the tolerances found when the file was opened are taken with those found
    /// here. They hold what an edge without copies does not show.
    pub as_opened: bool,
    /// Whether the body is a solid, where that is not for the file to say.
    pub solid: Option<bool>,
}

impl Asked<'_> {
    /// What a body needs that is read once and dropped.
    pub const READ: Self = Self {
        stated: None,
        as_listed: false,
        as_opened: false,
        solid: None,
    };
    /// What a drawing needs, which reads the body and drops it.
    pub const DRAWN: Self = Self {
        as_listed: true,
        as_opened: true,
        ..Self::READ
    };
}

/// An edge as its own curve has it, and where its ends were when that was found.
#[derive(Clone, Debug)]
struct LaidEdge {
    ends: [V; 2],
    along: bool,
    curve: CurveId,
    range: [f64; 2],
    runs_along: bool,
    off: f64,
}

/// The curves and surfaces of one body as they are stored, and what part of its curve each
/// edge is. To find that takes most of the time of [`fill`]. It hangs on the entities of the
/// file and on where the corners are, and on nothing that is asked of the body.
#[derive(Clone, Debug, Default)]
pub(crate) struct Laid {
    geometry: GeomStore,
    /// By name. One that repair drew is not among them.
    edges: BTreeMap<String, LaidEdge>,
    surfaces: BTreeMap<EntityId, Known>,
}

impl Laid {
    /// An edge that is still between the same places, running the same way.
    fn edge(&self, edge: &DraftEdge, ends: [V; 2]) -> Option<&LaidEdge> {
        let bits = |ends: [V; 2]| ends.map(|p| p.map(f64::to_bits));
        self.edges.get(&edge.name).filter(|laid| {
            !edge.redrawn && laid.along == edge.curve_same_sense && bits(laid.ends) == bits(ends)
        })
    }
}

/// What was laid of each body when the sides of its faces were looked at, until the body is
/// written. Two files are the same whatever they still hold of it.
#[derive(Clone, Debug, Default)]
pub(crate) struct LaidBodies(Arc<Mutex<BTreeMap<EntityId, Laid>>>);

impl PartialEq for LaidBodies {
    fn eq(&self, _: &Self) -> bool {
        true
    }
}
impl Eq for LaidBodies {}

impl LaidBodies {
    fn all(&self) -> MutexGuard<'_, BTreeMap<EntityId, Laid>> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }
    pub fn keep(&self, body: &str, laid: Laid) {
        if let Ok(body) = entity(body) {
            self.all().insert(body, laid);
        }
    }
    pub fn take(&self, body: &str) -> Laid {
        let body = entity(body).ok();
        body.and_then(|body| self.all().remove(&body))
            .unwrap_or_default()
    }
    /// Drops what no body has taken.
    pub fn clear(&self) {
        self.all().clear();
    }
}

/// Puts one body of a file into a model of its own.
pub(super) fn fill(
    source: &ParsedStep,
    length_mm: &Rational,
    angles: &AngleUnit,
    body: &Draft,
    asked: Asked<'_>,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    fill_on(
        source,
        length_mm,
        angles,
        body,
        asked,
        &mut Laid::default(),
        dec,
    )
}

/// [`fill`], going on with what was laid of the body before, and adding to it.
pub(super) fn fill_on(
    source: &ParsedStep,
    length_mm: &Rational,
    angles: &AngleUnit,
    body: &Draft,
    asked: Asked<'_>,
    laid: &mut Laid,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let reader = &mut PlainReader::new(source, length_mm, angles);
    lay_and_build(reader, length_mm, angles, body, asked, laid, dec)
}

/// [`fill`], going on with what `reader` has read of the file.
pub(super) fn fill_from(
    reader: &mut PlainReader<'_>,
    length_mm: &Rational,
    angles: &AngleUnit,
    body: &Draft,
    asked: Asked<'_>,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let laid = &mut Laid::default();
    lay_and_build(reader, length_mm, angles, body, asked, laid, dec)
}

fn lay_and_build(
    reader: &mut PlainReader<'_>,
    length_mm: &Rational,
    angles: &AngleUnit,
    body: &Draft,
    asked: Asked<'_>,
    laid: &mut Laid,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let mut model = Model::new();
    *model.geom_mut() = std::mem::take(&mut laid.geometry);
    let source = reader.source();
    let mut shapes = Shapes::new(reader, length_mm, angles);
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
    let repaired = repaired(body);
    for (edge, used) in body.edges.iter().zip(used) {
        spans.push(if used {
            let ends = edge.vertices.map(|v| corners[v]);
            let mut span = if let Some(known) = laid.edge(edge, ends) {
                let form = form_of(&model, known.curve, &edge.name, dec)?;
                Span::new(form, known.curve, known.range, known.runs_along, known.off)
            } else {
                let (span, own) =
                    span(&mut model, source, &mut shapes, (body, edge), &corners, dec)?;
                if own && !edge.redrawn {
                    let known = LaidEdge {
                        ends,
                        along: edge.curve_same_sense,
                        curve: span.curve,
                        range: span.range,
                        runs_along: span.along,
                        off: span.off,
                    };
                    laid.edges.insert(edge.name.clone(), known);
                }
                span
            };
            let own = repaired.get(&(true, edge.name.as_str()));
            span.off = span.off.max(own.copied().unwrap_or(0.0));
            if asked.as_opened {
                span.opened = edge.tolerance_mm.to_f64_nearest();
            }
            Some(span)
        } else {
            None
        });
    }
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
        let known = match laid.surfaces.get(&id) {
            Some(known) => *known,
            None => {
                let stored = shapes.surface(id, dec)?;
                let known = Known {
                    id: model.geom_mut().add_surface(stored.shape),
                    back: stored.back,
                    part: stored.part,
                    off: stored.off,
                };
                laid.surfaces.insert(id, known);
                known
            }
        };
        let Known {
            id: surface,
            back,
            part,
            off,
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
            // Where a part of the surface is meant, the file's surface goes over the same
            // places twice, and only a copy tells which of the two the face is on.
            let wanted = if asked.as_opened {
                part.iter().any(Option::is_some)
            } else {
                matches!(form, SurfaceForm::Round(_, Round::Plane))
            };
            let copies = if wanted {
                copies(&model, form, part, &steps, same, &mut spans, dec)?
            } else {
                vec![None; steps.len()]
            };
            for step in &steps {
                catallax_numbers::tick();
                if let Some(span) = &mut spans[step.edge] {
                    span.off = span.off.max(off);
                }
            }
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
            off: (off > 0.0)
                .then(|| Tolerance::measured(exact(&face.name, off)?, 0).map_err(Error::from))
                .transpose()?,
        });
    }
    laid.geometry = model.geom().clone();
    build(model, body, &corners, spans, sides, asked, dec)
}

/// The tolerance that repair needed of each edge and corner: whether it is an edge, and
/// its name.
pub(super) fn repaired(body: &Draft) -> BTreeMap<(bool, &str), f64> {
    let edges = (body.edges.iter()).map(|e| ((true, e.name.as_str()), &e.repaired_mm));
    let corners = (body.vertices.iter()).map(|v| ((false, v.source.name.as_str()), &v.repaired_mm));
    let needed = edges.chain(corners).filter(|(_, mm)| !mm.is_zero());
    needed
        .map(|(part, mm)| (part, mm.to_f64_nearest()))
        .collect()
}

/// The edges of a loop the way the face goes round them.
fn steps(uses: &[DraftUse], orientation: bool, spans: &[Option<Span>]) -> Vec<Step> {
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

/// An edge's curve, and the part of it between the edge's corners. Where they lie so far
/// off the curve that it has nothing between them, the edge is the straight line from one
/// to the other. Whether it is its own curve comes with it.
fn span(
    model: &mut Model,
    source: &ParsedStep,
    shapes: &mut Shapes<'_, '_>,
    (body, edge): (&Draft, &DraftEdge),
    corners: &[V],
    dec: &mut Decider,
) -> Result<(Span, bool), Error> {
    let name = &edge.name;
    let stored = match (edge.source_curve(source, dec)?, &edge.curve) {
        (Some(curve), _) => shapes.curve(curve, dec)?,
        (None, crate::Curve::Line(origin, along)) if edge.redrawn => {
            super::stored::line(origin, along, dec)?
        }
        (None, crate::Curve::Circle(at, radius)) if edge.redrawn => {
            super::stored::circle(at, radius, dec)?
        }
        _ => return Err(broken(name, "an edge has no curve")),
    };
    let along = edge.curve_same_sense != stored.back;
    let off = stored.off;
    let curve = model.geom_mut().add_curve(stored.shape);
    let form = form_of(model, curve, name, dec)?;
    let ends = edge.vertices.map(|v| corners[v]);
    let mut feet = [0.0; 2];
    for (foot, end) in feet.iter_mut().zip(ends) {
        dec.charge_work(1)?;
        *foot = foot_of(form, end)
            .ok_or_else(|| broken(name, "no point of its curve is near its end"))?;
    }
    let extent = rules::Extent {
        turn: form.period().filter(|_| form.limits().is_none()),
        limits: form.limits(),
    };
    let closes = || Ok::<_, Error>(form.period().is_some());
    let one = edge.vertices[0] == edge.vertices[1];
    let [start, end] = rules::edge_range(feet, along, one, &extent, closes)?;
    // A curve that does not repeat goes from one corner to the other one way only, whatever
    // the file says of it.
    let along = start < end;
    let mut range = [start.min(end), start.max(end)];
    if form.limits().is_none() && form.period().is_some() {
        range = first_turn(range);
    } else if let (Some([low, _]), Some(turn)) = (form.limits(), form.period()) {
        // Over the joint of a spline that closes, it runs on.
        let by = ((range[0] - low) / turn + 1e-12).floor() * turn;
        range = range.map(|t| t - by);
    }
    if range[0] >= range[1] {
        let far = std::iter::zip(feet, ends).map(|(foot, end)| length(sub(form.point(foot), end)));
        let off = far.fold(off, f64::max);
        let [from, to] = edge.vertices.map(|v| &body.vertices[v].source.point);
        if from == to {
            return Err(broken(name, "an edge has no length on its curve"));
        }
        let way = std::array::from_fn(|axis| &to[axis] - &from[axis]);
        let line = super::stored::line(from, &way, dec)?;
        let curve = model.geom_mut().add_curve(line.shape);
        let form = form_of(model, curve, name, dec)?;
        let mut range = [0.0; 2];
        for (foot, end) in range.iter_mut().zip(ends) {
            *foot = foot_of(form, end)
                .ok_or_else(|| broken(name, "no point of its curve is near its end"))?;
        }
        return Ok((Span::new(form, curve, range, true, off), false));
    }
    Ok((Span::new(form, curve, range, along, off), true))
}

/// Where a curve comes nearest to an end of an edge on it. Most splines end where their
/// edge does, but for the digits of a file. Steps from there find the place without the
/// search and what a curve keeps for it.
fn foot_of(form: &CurveForm, end: V) -> Option<f64> {
    from_an_end(form, end).or_else(|| Some(form.nearest(whole(form, end), end, || true)?.t))
}

/// Where Newton's steps from the nearer end of a curve lead, for a point beside that end.
fn from_an_end(form: &CurveForm, target: V) -> Option<f64> {
    /// How far from its curve's end an edge may end to be beside it, in millimetres.
    const BESIDE: f64 = 1e-3;
    const STEPS: usize = 8;
    let limits = form.limits()?;
    let off = |t: f64| length(sub(form.point(t), target));
    let mut t = limits
        .into_iter()
        .min_by(|a, b| off(*a).total_cmp(&off(*b)))?;
    let gap = off(t);
    if gap > BESIDE {
        return None;
    }
    let end = form.point(t);
    for _ in 0..STEPS {
        let [p, d, dd] = form.jet(t);
        let way = sub(target, p);
        let bend = dot(d, d) - dot(way, dd);
        if bend.is_nan() || bend <= 0.0 {
            return None;
        }
        let next = (t + dot(way, d) / bend).clamp(limits[0], limits[1]);
        let step = (next - t).abs() * length(d);
        t = next;
        if step <= form.rounding(p) {
            let there = form.point(t);
            return (off(t) <= gap && length(sub(there, end)) <= 2.0 * gap + step).then_some(t);
        }
    }
    None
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

/// The copies of a loop's edges on their face, and what they add to the gaps.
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
    let found = follow(surface, part, &uses, leftwards, dec)?;
    let mut out = Vec::with_capacity(steps.len());
    for (step, (gap, places, copy)) in steps.iter().zip(found) {
        let span = spans[step.edge].as_mut().expect("a used edge");
        span.gap = span.gap.max(gap);
        span.places += places;
        out.push(copy);
    }
    Ok(out)
}

/// The copy of each edge of a loop on their face, with the gap between the two and at how
/// many places it was measured. A flat face needs no copy: an edge's copy there is its
/// own foot.
fn follow(
    surface: &SurfaceForm,
    part: [Option<[f64; 2]>; 2],
    uses: &[LoopEdge<'_>],
    leftwards: bool,
    dec: &mut Decider,
) -> Result<Vec<(f64, u32, Option<Followed>)>, Refusal> {
    let lost = |on: &LoopEdge<'_>| surface.rounding(on.curve.point(on.range[0]));
    let SurfaceForm::Round(frame, Round::Plane) = surface else {
        let copies = follow_loop(surface, part, uses, leftwards, dec)?;
        return Ok(std::iter::zip(uses, copies)
            .map(|(on, copy)| (copy.gap_mm + lost(on), copy.places, Some(copy)))
            .collect());
    };
    let mut out = Vec::with_capacity(uses.len());
    for on in uses {
        let breaks = on.curve.breaks(on.range);
        dec.charge_work(1 + breaks.len() as u64 / 16)?;
        let mut widest: f64 = 0.0;
        let off = |t: f64| frame.local(on.curve.point(t))[2].abs();
        for part in breaks.windows(2) {
            let part = [part[0], part[1]];
            widest = widest.max(widest_gap(off, part, FLAT_PLACES, widest));
        }
        let places = (breaks.len() as u32 - 1) * FLAT_PLACES;
        out.push((widest + lost(on), places, None));
    }
    Ok(out)
}

impl Filled {
    /// The same body with each edge's copy on its faces. An edge that is farther from a
    /// copy than its tolerance says gets a wider one, and so do its corners.
    pub(super) fn followed(
        &self,
        stated: Option<&Rational>,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let old = &self.model;
        let mut copies: BTreeMap<CoedgeId, Followed> = BTreeMap::new();
        let mut gaps: BTreeMap<EdgeId, Reach> = BTreeMap::new();
        // The surfaces are searched here, point by point, and what the searches keep of them
        // is not kept for as long as the body.
        let searched = old.geom().with_forms_apart();
        for face in old.faces_of_body(self.body) {
            dec.check_deadline()?;
            let face = old.face(face);
            let surface = searched.surface_form(face.surface, dec)?;
            for ring in &face.loops {
                let Loop::Coedges(ring) = old.loop_(*ring) else {
                    continue;
                };
                // Where only a copy tells which part of the surface is meant, it is there
                // already, and the gaps to it are in the tolerances.
                if ring.iter().all(|own| old.trace(*own).is_some()) {
                    continue;
                }
                let mut uses = Vec::with_capacity(ring.len());
                for own in ring {
                    catallax_numbers::tick();
                    let Coedge { edge, sense } = *old.coedge(*own);
                    let (curve, range) = part_of(old, edge, dec)?;
                    uses.push(LoopEdge {
                        curve,
                        range,
                        forward: sense == old.edge(edge).sense,
                    });
                }
                let found = follow(surface, [None; 2], &uses, face.sense == Sense::Same, dec)?;
                for (own, (gap, places, copy)) in ring.iter().zip(found) {
                    catallax_numbers::tick();
                    let widest = gaps.entry(old.coedge(*own).edge).or_default();
                    *widest = (widest.0.max(gap), widest.1 + places);
                    copies.extend(copy.map(|copy| (*own, copy)));
                }
            }
        }

        let mut corners: BTreeMap<VertexId, Reach> = BTreeMap::new();
        let mut edges = BTreeMap::new();
        for ((name, edge), off) in self.edges.iter().zip(&self.off) {
            let Some(id) = *edge else { continue };
            let mut edge = old.edge(id).clone();
            if let Some((gap, places)) = gaps.get(&id) {
                let apart = gap + off;
                edge.tolerance = wider(name, edge.tolerance, (apart, *places), stated)?;
                let (curve, [low, high]) = part_of(old, id, dec)?;
                let ends = match edge.sense {
                    Sense::Same => [low, high],
                    Sense::Reversed => [high, low],
                };
                for (corner, t) in [edge.start, edge.end].into_iter().zip(ends) {
                    let Some(corner) = corner else { continue };
                    let at = old.geom().approx_point(old.vertex(corner).point);
                    let far = length(sub(curve.point(t), at));
                    let (most, places) = corners.entry(corner).or_default();
                    *most = most.max(apart + far);
                    *places += 1;
                }
            }
            edges.insert(id, edge);
        }
        self.copied(&edges, &corners, copies, stated)
    }

    /// The body once more in a model of its own, with these edges, corners and copies.
    fn copied(
        &self,
        edges: &BTreeMap<EdgeId, Edge>,
        corners: &BTreeMap<VertexId, Reach>,
        mut copies: BTreeMap<CoedgeId, Followed>,
        stated: Option<&Rational>,
    ) -> Result<Self, Error> {
        let old = &self.model;
        let mut model = Model::new();
        *model.geom_mut() = old.geom().clone();
        let mut vertices = BTreeMap::new();
        for id in old.vertices_of_body(self.body) {
            let mut vertex = old.vertex(id).clone();
            if let Some(reach) = corners.get(&id) {
                vertex.tolerance = wider("vertex", vertex.tolerance, *reach, stated)?;
            }
            vertices.insert(id, model.add_vertex(vertex));
        }
        let mut made = BTreeMap::new();
        for (id, edge) in edges {
            let range = old.edge_range(*id).expect("written with its range").clone();
            let [start, end] = [edge.start, edge.end].map(|corner| corner.map(|v| vertices[&v]));
            let edge = Edge {
                start,
                end,
                ..edge.clone()
            };
            made.insert(*id, model.add_ranged_edge(edge, range));
        }
        let mut faces = BTreeMap::new();
        let mut lumps = Vec::new();
        for lump in &old.body(self.body).lumps {
            let mut shells = Vec::new();
            for shell in &old.lump(*lump).shells {
                let mut own = Vec::new();
                for id in &old.shell(*shell).faces {
                    let mut face = old.face(*id).clone();
                    for ring in &mut face.loops {
                        catallax_numbers::tick();
                        let copy = match old.loop_(*ring) {
                            Loop::Vertex(corner) => Loop::Vertex(vertices[corner]),
                            Loop::Coedges(uses) => {
                                let uses = uses.iter().map(|id| {
                                    let Coedge { edge, sense } = *old.coedge(*id);
                                    let edge = made[&edge];
                                    let coedge = Coedge { edge, sense };
                                    let new = copies.remove(id).map(|copy| copy.trace);
                                    match new.or_else(|| old.trace(*id).cloned()) {
                                        Some(trace) => model.add_traced_coedge(coedge, trace),
                                        None => model.add_coedge(coedge),
                                    }
                                });
                                Loop::Coedges(uses.collect())
                            }
                        };
                        *ring = model.add_loop(copy);
                    }
                    let new = model.add_face(face);
                    faces.insert(*id, new);
                    own.push(new);
                }
                shells.push(model.add_shell(Shell { faces: own }));
            }
            lumps.push(shells);
        }
        let solid = old.body(self.body).kind == BodyKind::Solid;
        let body = add_body(&mut model, lumps, solid);
        let named = |(name, id): &(String, FaceId)| (name.clone(), faces[id]);
        let edge = |(name, id): &(String, Option<EdgeId>)| (name.clone(), id.map(|id| made[&id]));
        Ok(Self {
            model,
            body,
            faces: self.faces.iter().map(named).collect(),
            moved: self.moved.clone(),
            edges: self.edges.iter().map(edge).collect(),
            off: self.off.clone(),
        })
    }
}

/// How far a corner or an edge must reach, in millimetres, and at how many places that was
/// measured.
type Reach = (f64, u32);

/// The tolerance that something has, or a wider one where it does not hold what was
/// measured since.
fn wider(
    name: &str,
    own: Option<Tolerance>,
    (mm, places): Reach,
    stated: Option<&Rational>,
) -> Result<Option<Tolerance>, Error> {
    match own {
        Some(own) if holds(own.mm().to_f64_nearest(), mm) => Ok(Some(own)),
        _ => told(name, mm, places, stated).map(Some),
    }
}

/// An edge's curve and the part of it that the edge is.
fn part_of<'a>(
    model: &'a Model,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<(&'a CurveForm, [f64; 2]), Error> {
    let curve = form_of(model, model.edge(edge).curve, "edge", dec)?;
    let range = model.edge_range(edge).expect("written with its range");
    Ok((curve, range.each_ref().map(Rational::to_f64_nearest)))
}

fn build(
    mut model: Model,
    body: &Draft,
    corners: &[V],
    spans: Vec<Option<Span>>,
    sides: Vec<Side>,
    asked: Asked<'_>,
    dec: &mut Decider,
) -> Result<Filled, Error> {
    let stated = asked.stated;
    let repaired = repaired(body);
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
            reach[vertex] = Some((most.max(span.apart() + off), places + 1));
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
            let off = side.off.as_ref().map_or(0.0, |t| t.mm().to_f64_nearest());
            let wide = foot.at.gap + form.rounding(p) + off;
            reach[*corner] = Some((most.max(wide), places + 1));
        }
    }
    let mut vertices: Vec<Option<VertexId>> = vec![None; corners.len()];
    for (index, reach) in reach.iter().enumerate() {
        let Some((mm, places)) = reach else { continue };
        let source = &body.vertices[index].source;
        let own = repaired.get(&(false, source.name.as_str()));
        let mut mm = mm.max(own.copied().unwrap_or(0.0));
        if asked.as_opened {
            mm = mm.max(body.vertices[index].tolerance_mm.to_f64_nearest());
        }
        let [x, y, z] = source.point.clone();
        let point = PointDef::Explicit(Point3::new(x.into(), y.into(), z.into()));
        let point = model.geom_mut().add_point(point);
        vertices[index] = Some(model.add_vertex(Vertex {
            point,
            tolerance: Some(told(&source.name, mm, *places, stated)?),
        }));
    }
    let mut edges: Vec<Option<EdgeId>> = Vec::with_capacity(spans.len());
    for (edge, span) in body.edges.iter().zip(&spans) {
        let Some(span) = span else {
            edges.push(None);
            continue;
        };
        let stored = Edge {
            curve: span.curve,
            sense: sense(span.along),
            start: vertices[edge.vertices[0]],
            end: vertices[edge.vertices[1]],
            tolerance: Some(told(
                &edge.name,
                span.wide().max(floor),
                span.places,
                stated,
            )?),
        };
        let range = [
            exact(&edge.name, span.range[0])?,
            exact(&edge.name, span.range[1])?,
        ];
        edges.push(Some(model.add_ranged_edge(stored, range)));
    }
    let off = (spans.iter())
        .map(|span| span.as_ref().map_or(0.0, |span| span.off))
        .collect();
    let (source, solid) = (body, asked.solid.unwrap_or(body.declared_solid));
    let (shells, faces) = faces_of(&mut model, body, &vertices, &edges, &sides);
    let order = if solid && !asked.as_listed && shells.len() > 1 {
        // Looked at in a copy, so that nothing of it stays in the model.
        pieces(&mut model.clone(), &shells, dec)?
    } else {
        vec![(0..shells.len()).collect()]
    };
    let lumps = order
        .iter()
        .map(|own: &Vec<usize>| own.iter().map(|&i| shells[i]).collect())
        .collect();
    let moved = |face: &DraftFace| {
        let ends = |step: &DraftUse| source.edges[step.edge].vertices;
        let corners = (face.loops.iter())
            .flat_map(|ring| ring.edges.iter().flat_map(ends).chain(ring.vertex));
        let moved = corners.map(|corner| source.vertices[corner].moved_mm.to_f64_nearest());
        moved.fold(0.0, f64::max)
    };
    let moved = (source.shells.iter().flat_map(|shell| &shell.faces))
        .map(moved)
        .collect();
    let body = add_body(&mut model, lumps, solid);
    Ok(Filled {
        model,
        body,
        faces,
        moved,
        edges: (source.edges.iter().zip(edges))
            .map(|(edge, made)| (edge.name.clone(), made))
            .collect(),
        off,
    })
}

/// Whether a tolerance that a file states holds what was measured. The digits lost in
/// measuring say nothing against it.
pub(super) fn holds(stated_mm: f64, mm: f64) -> bool {
    /// What binary64 loses of a point some metres off.
    const DIGITS_MM: f64 = 1e-12;
    mm <= stated_mm + DIGITS_MM
}

/// A tolerance that was measured, or the one the file states where that holds what
/// was measured.
fn told(name: &str, mm: f64, places: u32, stated: Option<&Rational>) -> Result<Tolerance, Error> {
    Ok(match stated {
        Some(stated) if holds(stated.to_f64_nearest(), mm) => Tolerance::stated(stated.clone())?,
        _ => Tolerance::measured(exact(name, mm)?, places)?,
    })
}

/// Adds the shells of a body with their faces, as the file marks them.
fn faces_of(
    model: &mut Model,
    body: &Draft,
    vertices: &[Option<VertexId>],
    edges: &[Option<EdgeId>],
    sides: &[Side],
) -> (Vec<ShellId>, Vec<(String, FaceId)>) {
    let mut shells = Vec::with_capacity(body.shells.len());
    let mut faces = Vec::with_capacity(sides.len());
    let mut sides = sides.iter();
    for shell in &body.shells {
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
                            catallax_numbers::tick();
                            let coedge = Coedge {
                                edge: edges[step.edge].expect("a used edge"),
                                sense: sense(step.forward),
                            };
                            uses.push(match copy {
                                Some(copy) => model.add_traced_coedge(coedge, copy.trace.clone()),
                                None => model.add_coedge(coedge),
                            });
                        }
                        Loop::Coedges(uses)
                    }
                };
                loops.push(model.add_loop(ring));
            }
            let id = model.add_face(Face {
                surface: side.surface,
                sense: side.sense,
                loops,
                tolerance: side.off.clone(),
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

/// Which shells bound each piece of material of a solid, the outer one first.
///
/// Files list pieces that lie apart as hollows of the first. A shell whose faces
/// look out, and that lines find outside all others or in a hollow, is a piece. Any
/// other is a hollow of the innermost piece that lines find round it, and of the
/// first, as the file has it, where they find none. No shell is turned: which side
/// of a face is material was settled when the file was opened, and what is not
/// proved stays as the file says.
fn pieces(
    trial: &mut Model,
    shells: &[ShellId],
    dec: &mut Decider,
) -> Result<Vec<Vec<usize>>, Error> {
    let body = add_body(trial, vec![shells.to_vec()], true);
    let places = trial.shell_places(body, dec)?;
    let within = |i: usize| places[i].as_ref().map_or(&[][..], |place| &place.within);
    let out = |i: usize| places[i].as_ref().map(|place| place.outward);
    let proved = |i: usize| out(i) == Some(true) && within(i).len() % 2 == 0;
    // The first is a piece as the file has it, but for a hollow written before the
    // piece that lines find round it.
    let hollow = out(0) == Some(false)
        && (1..shells.len()).any(|i| proved(i) && within(0).contains(&shells[i]));
    let piece = |i: usize| proved(i) || i == 0 && !hollow;
    let mut order: Vec<Vec<usize>> = (0..shells.len())
        .filter(|&i| piece(i))
        .map(|i| vec![i])
        .collect();
    for hollow in (0..shells.len()).filter(|&i| !piece(i)) {
        let round = (0..order.len())
            .rev()
            .filter(|&k| within(hollow).contains(&shells[order[k][0]]))
            .max_by_key(|&k| within(order[k][0]).len());
        order[round.unwrap_or(0)].push(hollow);
    }
    Ok(order)
}
