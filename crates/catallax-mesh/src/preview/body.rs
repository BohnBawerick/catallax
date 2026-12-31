//! Draws a body of the model by its binary64 forms, whatever it came from.
//!
//! Every edge is sampled once, on its own curve, and every face that uses it takes
//! those points, at the places its stored copy of the edge gives or at their own feet.
//! The samples are many and claim no bound, so nothing here is proved.
use std::{
    collections::{BTreeMap, BTreeSet, btree_map::Entry},
    io::Write,
    rc::Rc,
};

use catallax_numbers::{Decider, Rational, Refusal, refund_on_refusal};
use catallax_shapes::binary64::{
    Conic, CurveForm,
    vector::{cross, dot, length, sub},
};
use catallax_topology::{
    BodyId, BodyKind, CoedgeId, EdgeId, FaceId, Loop, Model, Sense, Tolerance, TraceForm, VertexId,
};

use super::{
    PreviewOmission, WITHOUT_AREA,
    chart::{Chart, SAME_MM, follow_feet, unrolled},
    imported::{Node, SurfaceSamples, off_chord, push, without_spikes},
    looking_out,
    places::Places,
    region::{
        OUT_OF_STEP, Region, TURN_DEPTH, WELD, control, crossing, distance, draw, draw_other,
        failure, fewest_chords, follows, straightened, turns_far,
    },
    shell::settle,
    sides::Shared,
    turning::{Chord, Closure, Corner, Corners, Turning, note_edge, travelled},
};
use crate::float::traced_edge;
use crate::{PreviewEdge, PreviewMesh, PreviewOptions};

type P = [f64; 3];
type Uv = [f64; 2];

pub(crate) fn mm(tolerance: Option<&Tolerance>) -> f64 {
    tolerance.map_or(0.0, |tolerance| tolerance.mm().to_f64_nearest())
}

/// Points along an edge, each with its fraction of the way.
type Points = Rc<[(f64, P)]>;
/// Those of the edges that have to be traced.
type Traces = BTreeMap<EdgeId, Points>;

/// Where the points of an edge come from.
enum Way<'a> {
    /// Its curve.
    Form(&'a CurveForm),
    /// Points along it from its start to its end, each with its fraction of the way:
    /// its curve is known only as where other shapes meet.
    Traced(Points),
}

impl Way<'_> {
    /// The point at a parameter of the curve, or a fraction of the way along a trace.
    fn point(&self, at: f64) -> P {
        match self {
            Way::Form(form) => form.point(at),
            Way::Traced(points) => between(points, at),
        }
    }
}

/// Two points are one where they are this much of an edge apart or less: more than the
/// place of a corner on it is off, and less than the finest halving of a chord.
const SAME_PART: f64 = 1.0 / (1u64 << 34) as f64;

/// How many times closer than the chord target an edge is traced. Its samples are taken
/// from the chords between those points.
const TRACED: [f64; 3] = [64.0, 8.0, 1.0];

/// An edge as it is drawn.
struct Line<'a> {
    way: Way<'a>,
    /// The parameters at its start and at its end.
    range: [f64; 2],
    /// The mesh points at its ends, and where they are.
    ends: [usize; 2],
    points: [P; 2],
    /// Whether it ends at corners.
    cornered: bool,
    /// The most that the model says of it and of the corners it was made to end at.
    tolerance: f64,
}

impl Line<'_> {
    fn straight(&self) -> bool {
        matches!(self.way, Way::Form(CurveForm::Line(..)))
    }
    /// The curve's parameter at a fraction of the way. Rounding does not carry it past
    /// either end.
    fn at(&self, fraction: f64) -> f64 {
        let [from, to] = self.range;
        (from + fraction * (to - from)).clamp(from.min(to), from.max(to))
    }
    /// The point there. A straight edge is drawn between its corners.
    fn point(&self, fraction: f64) -> P {
        if self.straight() {
            let [from, to] = self.points;
            std::array::from_fn(|axis| from[axis] + fraction * (to[axis] - from[axis]))
        } else {
            self.way.point(match self.way {
                Way::Form(_) => self.at(fraction),
                Way::Traced(_) => fraction,
            })
        }
    }
    /// The edge in `pieces` chords or more that keep to an eighth of the chord target
    /// and to the angle target, each point by its fraction of the way.
    fn samples(
        &self,
        pieces: u32,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Vec<(f64, P)>, Refusal> {
        if self.straight() {
            return Ok([0.0, 1.0].map(|at| (at, self.point(at))).to_vec());
        }
        let whole = options.chord_tolerance.to_f64_nearest();
        let target = whole * 0.125;
        // The halves of a chord turn by half of what the curve does along it. At a kink
        // they turn however short they are, so the angle stops at the chord target.
        let angle = (options.angular_deviation.as_ref()).map(|angle| angle.to_f64_nearest());
        let turns = |[first, last]: [P; 2], actual: P| {
            angle.is_some_and(|angle| {
                let [a, b] = [sub(actual, first), sub(last, actual)];
                distance(first, last) > whole
                    && libm::atan2(length(cross(a, b)), dot(a, b)) > angle * 0.5
            })
        };
        let points = [0.0, 0.5, 1.0].map(|at| self.point(at));
        let mut output = vec![(0.0, points[0])];
        let mut stack = vec![(0.0, 1.0, points, 0)];
        while let Some((a, b, [first, actual, last], depth)) = stack.pop() {
            dec.charge_work(1)?;
            let mid = (a + b) * 0.5;
            let quarters = [self.point((a + mid) * 0.5), self.point((mid + b) * 0.5)];
            let ends = [first, last];
            let coarse = depth < TURN_DEPTH && turns_far(ends, actual, quarters);
            let fine = 1 << depth >= pieces
                && !coarse
                && !turns(ends, actual)
                && follows(ends, actual, quarters, target)
                && off_chord(self.point(a + (b - a) * OUT_OF_STEP), ends) <= target;
            if fine {
                if output.len() > options.max_vertices {
                    return Err(Refusal::new(
                        "mesh.preview-resource-limit",
                        "the preview reached max_vertices",
                    ));
                }
                output.push((b, last));
            } else {
                if depth == 24 || mid <= a || mid >= b {
                    return Err(failure("edge subdivision reached its sampling limit"));
                }
                stack.push((mid, b, [actual, quarters[1], last], depth + 1));
                stack.push((a, mid, [first, quarters[0], actual], depth + 1));
            }
        }
        Ok(output)
    }
}

/// The point at a fraction of the way along a row of points.
fn between(points: &[(f64, P)], fraction: f64) -> P {
    let after = points.partition_point(|(at, _)| *at < fraction);
    let [(from, a), (to, b)] =
        [after.saturating_sub(1), after.min(points.len() - 1)].map(|at| points[at]);
    if to <= from {
        return b;
    }
    let part = (fraction - from) / (to - from);
    std::array::from_fn(|axis| a[axis] + part * (b[axis] - a[axis]))
}

/// Points along an edge whose curve has no parameters, or whose centre is so far away
/// that binary64 cannot follow it from there.
fn trace_of(model: &Model, id: EdgeId, target: f64, dec: &mut Decider) -> Result<Points, Refusal> {
    for closer in TRACED {
        dec.check_deadline()?;
        let Some(points) = traced_edge(model, id, target / closer) else {
            continue;
        };
        dec.charge_work(points.len() as u64)?;
        let mut length = 0.0;
        let mut row = Vec::with_capacity(points.len());
        for (at, point) in points.iter().enumerate() {
            length += distance(points[at.saturating_sub(1)], *point);
            row.push((length, *point));
        }
        if length > 0.0 {
            row.iter_mut().for_each(|(at, _)| *at /= length);
            return Ok(row.into());
        }
    }
    Err(failure("the points of an edge cannot be found"))
}

/// Whether the centre of a circle or an ellipse is too far away for binary64 to follow
/// the curve from there to a thousandth of the chord target.
fn far_away(form: &CurveForm, target: f64) -> bool {
    let CurveForm::Conic(frame, Conic::Ellipse(radii)) = form else {
        return false;
    };
    let far = frame.o.iter().map(|x| x.abs()).sum::<f64>() + radii[0].max(radii[1]);
    far * 4.0 * f64::EPSILON > target * 1e-3
}

/// An edge's samples: the fraction of the way along it, and the mesh point.
type Row = Vec<(f64, usize)>;
type Rows = BTreeMap<EdgeId, Row>;
type Lines<'a> = BTreeMap<EdgeId, Line<'a>>;

/// Extra samples that a round asks for, by edge and fraction.
type Requests = BTreeMap<EdgeId, Vec<f64>>;

/// Where a sample of an edge is on a face: by the face, its use of the edge and the
/// fraction.
type Station = (FaceId, CoedgeId, u64);

/// What one round of splitting leaves to the next. Only the chords split in between ask
/// for new samples.
#[derive(Default)]
struct Kept<'a> {
    /// Extra samples of each edge.
    refined: Requests,
    rows: BTreeMap<EdgeId, Vec<(f64, P)>>,
    traced: Traces,
    charts: BTreeMap<FaceId, (Chart<'a>, Closure)>,
    /// The foot of each sample and how far off it is, as a search finds it.
    feet: BTreeMap<Station, (Uv, f64)>,
    /// The place of each sample once the poles of the surface have had their say.
    places: BTreeMap<Station, Uv>,
    /// The boundary chords that follow their edge on a face's surface: by use and the
    /// fractions at their ends.
    straight: BTreeSet<(FaceId, CoedgeId, [u64; 2])>,
}

impl Kept<'_> {
    /// Forgets where a face's samples are, once a pole is known that was not.
    fn place_again(&mut self, face: FaceId) {
        self.places.retain(|station, _| station.0 != face);
        self.straight.retain(|span| span.0 != face);
    }
}

/// Rounds of chord splitting a pass may spend.
const SPLIT_ROUNDS: usize = 8;

/// Draws a body of a model at the chord target, or where the caller's limits do not
/// reach that far, at the finest of a few coarser targets they do reach.
///
/// What cannot be drawn is named in [`PreviewMesh::omitted`] with the reason, and the
/// rest is drawn. Draw the edges even where `triangles` is empty: some bodies have a
/// visible boundary and no drawable face. A face whose every boundary runs out along
/// its edges and straight back has no area. It is left out and named there too.
///
/// The triangles have no watertightness or deviation claim, and the drawing certifies
/// nothing about the body.
pub fn preview_body(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    super::validate(options)?;
    if let Some(preview) = crate::moved::preview(model, body, options, dec)? {
        return Ok(preview.joined());
    }
    let mut preview = finest(model, body, options, dec)?;
    for face in model.faces_of_body(body) {
        if encloses_nothing(model, face, dec)? {
            let reason = Refusal::new(
                WITHOUT_AREA,
                "its boundary runs out and back along one trace",
            );
            preview.omitted.push(PreviewOmission::Face { face, reason });
        }
    }
    name_the_missing(model, body, &mut preview);
    Ok(preview.joined())
}

/// Names every face that has no triangles where the drawing has an open side.
///
/// A face that encloses nothing as it is drawn is passed over, and the faces beside it
/// meet. Where they do not, it is missing, whatever let it through.
fn name_the_missing(model: &Model, body: BodyId, preview: &mut PreviewMesh) {
    let mut known: BTreeSet<FaceId> = preview.faces.iter().map(|face| face.face).collect();
    known.extend(
        preview
            .omitted
            .iter()
            .filter_map(|omission| match omission {
                PreviewOmission::Face { face, .. } => Some(*face),
                PreviewOmission::Edge { .. } => None,
            }),
    );
    let mut missing = model.faces_of_body(body);
    missing.retain(|face| !known.contains(face));
    if missing.is_empty() {
        return;
    }
    let mut sides: Vec<([usize; 2], i32)> = Vec::with_capacity(preview.triangles.len() * 3);
    for triangle in &preview.triangles {
        let [a, b, c] = triangle.vertices;
        let run = [[a, b], [b, c], [c, a]].into_iter();
        sides.extend(run.map(|[a, b]| ([a.min(b), a.max(b)], if a < b { 1 } else { -1 })));
    }
    sides.sort_unstable();
    let open = sides
        .chunk_by(|a, b| a.0 == b.0)
        .any(|side| side.iter().map(|(_, way)| way).sum::<i32>() != 0);
    if open || preview.triangles.is_empty() {
        let omission = |face| PreviewOmission::Face {
            face,
            reason: failure("the face has no triangles, and the faces beside it do not meet"),
        };
        preview.omitted.extend(missing.into_iter().map(omission));
    }
}

/// Draws the body at the finest target that the caller's limits reach. Every pass
/// measures its triangles against its own target, and a face it cannot cover once is
/// left out with the reason.
///
/// A body no larger than the target would be a point. It is drawn at a finer one, so that
/// there is something to see.
fn finest(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    let mut limit = None;
    for scale in [1, 4, 16, 64] {
        dec.check_deadline()?;
        let coarser = scaled(options, &Rational::from(scale));
        let mesh = match refund_on_refusal(|| build(model, body, &coarser, dec)) {
            Ok(mesh) => mesh,
            Err(reason) => {
                limit.get_or_insert(reason);
                continue;
            }
        };
        let (mut mesh, target) = if is_a_point(&mesh, &coarser) {
            grown(model, body, &coarser, dec)?.unwrap_or((mesh, coarser))
        } else {
            (mesh, coarser)
        };
        let seen = |edge: &PreviewEdge| {
            edge.vertices
                .windows(2)
                .any(|pair| distance(mesh.positions[pair[0]], mesh.positions[pair[1]]) > 0.0)
        };
        if mesh.triangles.is_empty()
            && !mesh.edges.iter().any(seen)
            && let Some(omitted) = mesh.omitted.pop()
        {
            return Err(omitted.into_reason());
        }
        if let Some(reason) = &limit {
            let _ = writeln!(
                std::io::stderr().lock(),
                "preview drawn at {scale} times the chord target: {}: {}",
                reason.code,
                reason.detail,
            );
        }
        // The faces of a body that is not taken for a solid are drawn as they are marked.
        return if model.body(body).kind == BodyKind::Solid {
            looking_out(mesh, &target)
        } else {
            Ok(mesh)
        };
    }
    dec.check_deadline()?;
    Err(limit.unwrap_or_else(|| failure("body has no drawable target")))
}

fn scaled(options: &PreviewOptions, scale: &Rational) -> PreviewOptions {
    PreviewOptions {
        chord_tolerance: &options.chord_tolerance * scale,
        ..options.clone()
    }
}

/// Whether a drawing has no triangles, and all there is of it lies within a few chord
/// targets.
fn is_a_point(mesh: &PreviewMesh, options: &PreviewOptions) -> bool {
    let near = 8.0 * options.chord_tolerance.to_f64_nearest();
    mesh.triangles.is_empty()
        && mesh
            .positions
            .iter()
            .all(|point| distance(*point, mesh.positions[0]) <= near)
}

/// The drawing of a very small body at the first of a few finer targets that gives it
/// triangles, with that target.
fn grown(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<(PreviewMesh, PreviewOptions)>, Refusal> {
    for share in [8, 64, 512] {
        dec.check_deadline()?;
        let share = Rational::from_ratio(1, share).expect("the share is not zero");
        let finer = scaled(options, &share);
        if let Ok(mesh) = refund_on_refusal(|| build(model, body, &finer, dec))
            && !mesh.triangles.is_empty()
        {
            return Ok(Some((mesh, finer)));
        }
    }
    Ok(None)
}

/// Builds the display, and again with the curve's own points along every chord that
/// crosses another or bends away from its edge on a face, until none is left or none
/// can be split.
fn build(
    model: &Model,
    body: BodyId,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    let mut kept = Kept::default();
    let mut round = 0;
    loop {
        let mut requests = Requests::new();
        let asked = (round < SPLIT_ROUNDS).then_some(&mut requests);
        let mesh = once(model, body, options, (&mut kept, asked), dec)?;
        if requests.is_empty() {
            return Ok(mesh);
        }
        let mut added = false;
        for (edge, fractions) in requests {
            added |= add_places(kept.refined.entry(edge).or_default(), fractions);
        }
        // A pass that asks for points leaves the faces undrawn that want them. Where it
        // has them all already, the last pass draws what there is.
        round = if added { round + 1 } else { SPLIT_ROUNDS };
    }
}

/// Puts places along an edge in the order of those it has. Whether any is new: two faces
/// that find the edge at one line of theirs find it to rounding.
fn add_places(row: &mut Vec<f64>, places: Vec<f64>) -> bool {
    let before = row.len();
    for place in places {
        let at = row.partition_point(|known| *known < place);
        let mut beside = row[..at].last().into_iter().chain(row.get(at));
        if beside.all(|known| (known - place).abs() > SAME_PART) {
            row.insert(at, place);
        }
    }
    row.len() > before
}

/// The mesh points of a body's corners, and the places they are at. Those at one place
/// are one, and a closed edge without a corner starts at the one that is there.
fn corners_of(
    model: &Model,
    body: BodyId,
    (mesh, traced): (&mut PreviewMesh, &mut Traces),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(BTreeMap<VertexId, usize>, Places), Refusal> {
    let vertices = model.vertices_of_body(body);
    let points = vertices
        .iter()
        .map(|vertex| {
            let point = model.corner_place(*vertex, dec)?;
            if point.iter().all(|value| value.is_finite()) {
                Ok(point)
            } else {
                Err(failure("vertex exceeds binary64 range"))
            }
        })
        .collect::<Result<Vec<P>, _>>()?;
    let mut starts = Vec::new();
    for id in model.edges_of_body(body) {
        let edge = model.edge(id);
        if edge.start.is_none() || edge.end.is_none() {
            // One that cannot be read is left out where it is drawn, with the reason.
            let read = way_of(model, id, traced, options, dec);
            starts.extend(read.ok().map(|(way, range)| way.point(range[0])));
        }
    }
    starts.retain(|start| start.iter().all(|value| value.is_finite()));
    let mut places = Places::of(points.iter().copied().chain(starts));
    let corners = vertices
        .into_iter()
        .zip(points)
        .map(|(vertex, point)| Ok((vertex, places.corner(point, mesh, options)?)))
        .collect::<Result<_, Refusal>>()?;
    Ok((corners, places))
}

/// Where the points of an edge come from, with the parameters at its start and end.
fn way_of<'a>(
    model: &'a Model,
    id: EdgeId,
    traced: &mut Traces,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(Way<'a>, [f64; 2]), Refusal> {
    let target = options.chord_tolerance.to_f64_nearest();
    // A stored copy on a face goes by the parameter of the curve.
    let copied = |id| {
        let uses = model.coedges_of_edge(id);
        uses.into_iter().any(|coedge| model.trace(coedge).is_some())
    };
    let span =
        (model.edge_span(id, dec)?).filter(|(form, _)| !far_away(form, target) || copied(id));
    let Some((form, mut range)) = span else {
        let points = match traced.entry(id) {
            Entry::Occupied(known) => known.get().clone(),
            Entry::Vacant(empty) => empty.insert(trace_of(model, id, target, dec)?).clone(),
        };
        return Ok((Way::Traced(points), [0.0, 1.0]));
    };
    if model.edge(id).sense == Sense::Reversed {
        range.reverse();
    }
    Ok((Way::Form(form), range))
}

/// An edge with the part of its curve that it is and its mesh points.
fn line<'a>(
    model: &'a Model,
    id: EdgeId,
    (corners, places): (&BTreeMap<VertexId, usize>, &mut Places),
    (mesh, traced): (&mut PreviewMesh, &mut Traces),
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Line<'a>, Refusal> {
    let edge = model.edge(id);
    let (way, range) = way_of(model, id, traced, options, dec)?;
    let cornered = edge.start.is_some() && edge.end.is_some();
    let ends = match (edge.start, edge.end) {
        (Some(start), Some(end)) => [corners[&start], corners[&end]],
        _ => [places.corner(way.point(range[0]), mesh, options)?; 2],
    };
    let tolerance = [edge.start, edge.end]
        .into_iter()
        .flatten()
        .map(|vertex| mm(model.vertex(vertex).tolerance.as_ref()))
        .fold(mm(edge.tolerance.as_ref()), f64::max);
    Ok(Line {
        way,
        range,
        ends,
        points: ends.map(|at| mesh.positions[at]),
        cornered,
        tolerance,
    })
}

/// Whether every loop of a face runs out along its edges and straight back over the
/// same ones, as a face does whose two edges were welded into one. Such a face has no
/// area at any sampling.
fn encloses_nothing(model: &Model, face: FaceId, dec: &mut Decider) -> Result<bool, Refusal> {
    let mut loops = 0;
    for ring in &model.face(face).loops {
        let Loop::Coedges(uses) = model.loop_(*ring) else {
            continue;
        };
        loops += 1;
        let mut open: Vec<CoedgeId> = Vec::new();
        for id in uses {
            if let Some(last) = open.last()
                && cancels(model, face, [*last, *id], dec)?
            {
                open.pop();
            } else {
                open.push(*id);
            }
        }
        while open.len() >= 2 && cancels(model, face, [open[0], open[open.len() - 1]], dec)? {
            open.pop();
            open.remove(0);
        }
        if !open.is_empty() {
            return Ok(false);
        }
    }
    Ok(loops > 0)
}

/// Whether two uses of a face run out along one edge and back over it. Two uses of a
/// seam, a turn apart, do not cancel: with stored copies those are apart, and without
/// them the seam of a surface that closes runs from one of its poles to another.
fn cancels(
    model: &Model,
    face: FaceId,
    [a, b]: [CoedgeId; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (one, two) = (model.coedge(a), model.coedge(b));
    if one.edge != two.edge || one.sense == two.sense {
        return Ok(false);
    }
    let Some((curve, range)) = model.edge_span(one.edge, dec)? else {
        return Ok(true);
    };
    if let (Some(first), Some(second)) = (model.trace(a), model.trace(b)) {
        let first = TraceForm::of(first, range, dec)?;
        let second = TraceForm::of(second, range, dec)?;
        return Ok((0..=8).all(|k| {
            let t = range[0] + (range[1] - range[0]) * f64::from(k) / 8.0;
            let (p, q) = (first.at(t)[0], second.at(t)[0]);
            (0..2).all(|i| (p[i] - q[i]).abs() <= 1e-9 * (1.0 + p[i].abs()))
        }));
    }
    let surface = model.geom().surface_form(model.face(face).surface, dec)?;
    let edge = model.edge(one.edge);
    let near = [edge.start, edge.end]
        .into_iter()
        .flatten()
        .map(|vertex| mm(model.vertex(vertex).tolerance.as_ref()))
        .fold(SAME_MM, f64::max);
    if surface.closed(near, None).is_none() {
        return Ok(true);
    }
    let poles: Vec<P> = surface
        .poles(near)
        .into_iter()
        .enumerate()
        .flat_map(|(axis, poles)| {
            poles.into_iter().map(move |pole| {
                let mut uv = surface.limited().map(|[low, _]| low);
                uv[axis] = pole.at;
                surface.point(uv)
            })
        })
        .collect();
    let seam = range.into_iter().all(|t| {
        let end = curve.point(t);
        poles.iter().any(|pole| distance(*pole, end) <= 2.0 * near)
    });
    Ok(!seam)
}

/// The mesh points of the chords of some loops that cross another. One that only
/// touches it is not among them: a point of the one lies on the other, as it does
/// where a hole just reaches the rim, and stays there however fine the chords are.
fn crossing_chords(loops: &[Vec<Node>], dec: &mut Decider) -> Result<Vec<[usize; 2]>, Refusal> {
    let chords = loops.iter().flat_map(|ring| {
        let next = ring.iter().cycle().skip(1);
        ring.iter().zip(next).map(|(a, b)| [*a, *b])
    });
    let found: BTreeSet<[usize; 2]> = crossing(chords, WELD, dec)?
        .into_iter()
        .filter(|(_, crosses)| *crosses)
        .map(|([a, b], _)| [a.mesh.min(b.mesh), a.mesh.max(b.mesh)])
        .collect();
    Ok(found.into_iter().collect())
}

/// Asks for the curve's own point halfway along every chord of a curved edge that
/// crosses another chord of the boundary. A shared edge gains the same samples in every
/// face that uses it.
fn request_splits(
    loops: &[Vec<Node>],
    rows: &Rows,
    lines: &Lines<'_>,
    requests: &mut Requests,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let mut chords = BTreeMap::new();
    // Only a curved edge's own points can move its chords.
    for (edge, row) in rows.iter().filter(|(edge, _)| !lines[*edge].straight()) {
        for pair in row.windows(2) {
            let [a, b] = [pair[0].1, pair[1].1];
            chords
                .entry([a.min(b), a.max(b)])
                .or_insert((*edge, (pair[0].0 + pair[1].0) * 0.5));
        }
    }
    for chord in crossing_chords(loops, dec)? {
        if let Some((edge, middle)) = chords.get(&chord) {
            requests.entry(*edge).or_default().push(*middle);
        }
    }
    Ok(())
}

/// Notes what a body's display has to do without, unless the caller's limit is the
/// reason.
fn omit(omitted: &mut Vec<PreviewOmission>, omission: PreviewOmission) -> Result<(), Refusal> {
    if control(omission.reason()) {
        return Err(omission.into_reason());
    }
    omitted.push(omission);
    Ok(())
}

/// An edge as a loop of a face goes along it.
struct Use<'k, 'a> {
    id: CoedgeId,
    edge: EdgeId,
    line: &'k Line<'a>,
    row: &'k Row,
    /// Whether the loop runs along the edge.
    along: bool,
    /// The edge's stored copy on the face.
    trace: Option<TraceForm>,
}

impl Use<'_, '_> {
    /// The samples in the order that the loop comes to them.
    fn travelled(&self) -> impl Iterator<Item = (f64, usize)> + '_ {
        let count = self.row.len();
        (0..count).map(move |k| self.row[if self.along { k } else { count - 1 - k }])
    }
    /// A search that ends further off than the edge is known to is stopped at another
    /// place: the far side of a narrow gap, say.
    fn missed(&self, chord: f64) -> f64 {
        chord.min(self.line.tolerance * 2.0 + SAME_MM)
    }
    /// How far a point of the edge may be from the face.
    fn reach(&self, chord: f64) -> f64 {
        chord + self.line.tolerance.max(SAME_MM)
    }
    /// The place of a point of the edge, by its stored copy or its own foot.
    fn place(
        &self,
        chart: &Chart<'_>,
        (fraction, point): (f64, P),
        near: Option<Uv>,
        missed: f64,
        dec: &mut Decider,
    ) -> Result<(Uv, f64), Refusal> {
        match &self.trace {
            Some(trace) => Ok((trace.at(self.line.at(fraction))[0], 0.0)),
            None => chart.foot(point, near, missed, dec),
        }
    }
}

/// Finds the feet of a loop's samples that are not known yet, each from the one before
/// it.
fn find_feet(
    face: FaceId,
    chart: &Chart<'_>,
    uses: &[Use<'_, '_>],
    (chord, positions): (f64, &[P]),
    feet: &mut BTreeMap<Station, (Uv, f64)>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let read = |edge: usize, (fraction, at): (f64, usize), near, dec: &mut Decider| {
        let usage = &uses[edge];
        Ok(match feet.entry((face, usage.id, fraction.to_bits())) {
            Entry::Occupied(known) => known.get().0,
            Entry::Vacant(empty) => {
                let sample = (fraction, positions[at]);
                let found = usage.place(chart, sample, near, usage.missed(chord), dec)?;
                empty.insert(found).0
            }
        })
    };
    let edges = uses.iter().map(|usage| usage.travelled().collect());
    follow_feet(chart, edges, read, dec)
}

/// What earlier rounds left, and where a round may ask for more samples.
type Splits<'s, 'a> = (&'s mut Kept<'a>, Option<&'s mut Requests>);

/// Samples every edge once, with the points that all of its faces share.
fn rows_of<'a>(
    model: &'a Model,
    body: BodyId,
    (corners, places): (&BTreeMap<VertexId, usize>, &mut Places),
    (kept, omitted): (&mut Kept<'a>, &mut Vec<PreviewOmission>),
    mesh: &mut PreviewMesh,
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<(Lines<'a>, Rows), Refusal> {
    let mut pieces: BTreeMap<EdgeId, u32> = BTreeMap::new();
    for face in model.faces_of_body(body) {
        for ring in &model.face(face).loops {
            let Loop::Coedges(uses) = model.loop_(*ring) else {
                continue;
            };
            for coedge in uses {
                let most = pieces.entry(model.coedge(*coedge).edge).or_insert(1);
                *most = (*most).max(fewest_chords(uses.len()));
            }
        }
    }
    let target = options.chord_tolerance.to_f64_nearest();
    let (mut lines, mut rows) = (BTreeMap::new(), BTreeMap::new());
    for id in model.edges_of_body(body) {
        let row = kept.rows.entry(id).or_default();
        let (wanted, traced) = (kept.refined.get(&id), &mut kept.traced);
        let mut sample = |mesh: &mut PreviewMesh, dec: &mut Decider| {
            let line = line(
                model,
                id,
                (corners, &mut *places),
                (mesh, traced),
                options,
                dec,
            )?;
            if row.is_empty() {
                *row = line.samples(pieces.get(&id).copied().unwrap_or(1), options, dec)?;
            }
            // Points of the curve itself where a chord was split.
            for fraction in wanted.into_iter().flatten() {
                let at = row.partition_point(|(f, _)| f < fraction);
                if row
                    .get(at)
                    .is_none_or(|(f, _)| f.to_bits() != fraction.to_bits())
                {
                    row.insert(at, (*fraction, line.point(*fraction)));
                }
            }
            Ok(line)
        };
        let line = match sample(mesh, dec) {
            Ok(line) => line,
            Err(reason) => {
                omit(omitted, PreviewOmission::Edge { edge: id, reason })?;
                row.clear();
                continue;
            }
        };
        // The edge ends at its shared corners, not at the curve's own ends.
        let mut row = row.clone();
        let inner = row.len() - 1;
        row[0] = (0.0, line.points[0]);
        row[inner] = (1.0, line.points[1]);
        without_spikes(&mut row, |(_, point)| *point, target);
        let mut samples = vec![(0.0, line.ends[0])];
        for &(fraction, point) in &row[1..row.len() - 1] {
            samples.push((fraction, push(mesh, point, options)?));
        }
        samples.push((1.0, line.ends[1]));
        mesh.edges.push(PreviewEdge {
            edge: id,
            vertices: samples.iter().map(|(_, index)| *index).collect(),
        });
        rows.insert(id, samples);
        lines.insert(id, line);
    }
    Ok((lines, rows))
}

/// What the body allows for at each of its corners.
fn slacks(
    model: &Model,
    vertices: &BTreeMap<VertexId, usize>,
    lines: &Lines<'_>,
    rows: &Rows,
    positions: &[P],
) -> Corners {
    let mut corners = Corners::new();
    for (edge, samples) in rows.iter().filter(|(edge, _)| lines[*edge].cornered) {
        debug_assert_eq!(lines[edge].ends[0], samples[0].1);
        let row: Vec<usize> = samples.iter().map(|(_, index)| *index).collect();
        note_edge(&mut corners, &row, positions, 0.0);
    }
    for (vertex, at) in vertices {
        let slack = mm(model.vertex(*vertex).tolerance.as_ref());
        let corner = corners.entry(*at).or_insert(Corner {
            slack,
            long: 0.0,
            apart: slack,
        });
        corner.slack = corner.slack.max(slack);
        corner.apart = corner.apart.max(slack);
    }
    corners
}

/// A body's edges and corners as the faces need them.
struct Outline<'k, 'a> {
    model: &'a Model,
    lines: &'k Lines<'a>,
    rows: &'k Rows,
    corners: &'k Corners,
}

/// The boundaries of a face in its chart, and what is asked for on the way.
///
/// `None` where the loops close up on themselves and nothing else is left of the face.
fn boundaries_of(
    (body, face): (&Outline<'_, '_>, FaceId),
    walks: &[Vec<Use<'_, '_>>],
    (kept, requests): (&mut Kept<'_>, &mut Option<&mut Requests>),
    positions: &[P],
    options: &PreviewOptions,
    dec: &mut Decider,
) -> Result<Option<Vec<Vec<Node>>>, Refusal> {
    let chord = options.chord_tolerance.to_f64_nearest();
    let Kept {
        charts,
        feet,
        places,
        straight,
        ..
    } = kept;
    let (chart, closure) = &charts[&face];
    let turning = Turning {
        carrier: chart,
        closure,
    };
    let corner = |at: usize| body.corners.get(&at).copied();
    let mut boundaries = Vec::with_capacity(walks.len());
    let mut closed_up = false;
    for uses in walks {
        let mut nodes: Vec<Node> = Vec::new();
        for usage in uses {
            let (reach, missed) = (usage.reach(chord), usage.missed(chord));
            let mut before: Option<(f64, Node)> = None;
            for (fraction, index) in usage.travelled() {
                if let Some(node) = nodes.last()
                    && node.mesh == index
                {
                    before = Some((fraction, *node));
                    continue;
                }
                let station = (face, usage.id, fraction.to_bits());
                let mut uv = match places.get(&station) {
                    Some(uv) => *uv,
                    None => {
                        let target = positions[index];
                        let (mut uv, mut off) = feet[&station];
                        let start = chart.wrap(uv);
                        // A corner may lie beside a pole, or another point where the
                        // search did not get there. Between corners, a chord that turns
                        // far asks for the poles below.
                        let asks = off > missed
                            || turning.known_pole()
                            || body.corners.contains_key(&index) && turning.narrow(uv, dec)?;
                        if asks
                            && let Some((place, away)) =
                                turning.beside_pole(target, (&nodes, start), dec)?
                            && away <= chord
                        {
                            // The search would stop short of its digits.
                            (uv, off) = (chart.wrap(place), away);
                        }
                        // The face's triangles are measured on its surface, so a
                        // boundary sample's own miss is checked here, once.
                        if off > reach {
                            return Err(failure(format!(
                                "a sample of an edge is {off:e} mm from the face, past the \
                                 {:e} mm recorded for the edge",
                                usage.line.tolerance
                            )));
                        }
                        uv = turning.same_side(uv, &nodes, dec)?;
                        places.insert(station, uv);
                        uv
                    }
                };
                // A boundary runs on without a jump from one node to the next, but at a
                // pole, whose own turn the drawing finds.
                if let Some(previous) = nodes.last() {
                    uv = unrolled(closure.periods, uv, previous.uv);
                }
                // A chord straight in space can bend on the surface: the face would
                // then end off its edge, and triangles pile up between the two. Both
                // faces take the split.
                if let (Some(requests), Some((start, from))) = (requests.as_deref_mut(), before) {
                    let span = (face, usage.id, [start, fraction].map(f64::to_bits));
                    // Later rounds ask only about the chords they split.
                    if !straight.contains(&span) {
                        let ends = [from.mesh, index];
                        let piece = Chord {
                            uv: [from.uv, uv],
                            points: ends.map(|at| positions[at]),
                            corners: ends.map(corner),
                            range: [start, fraction],
                        };
                        let mut curve = |at: f64, _: &mut Decider| Ok(usage.line.point(at));
                        let mut wanted = turning.round_poles(&piece, &mut curve, dec)?;
                        if wanted.is_empty() {
                            let mut place = |at: f64, near: Uv, dec: &mut Decider| {
                                let sample = (at, usage.line.point(at));
                                let found = usage.place(chart, sample, Some(near), missed, dec);
                                match found {
                                    Ok((uv, off)) => Ok((off <= reach).then_some(uv)),
                                    Err(reason) if control(&reason) => Err(reason),
                                    Err(_) => Ok(None),
                                }
                            };
                            wanted = straightened(&turning, &piece, chord, &mut place, dec)?;
                        } else {
                            // The face was read before its pole was known.
                            places.retain(|station, _| station.0 != face);
                        }
                        if wanted.is_empty() {
                            straight.insert(span);
                        } else {
                            requests.entry(usage.edge).or_default().extend(wanted);
                        }
                    }
                }
                let node = Node { uv, mesh: index };
                before = Some((fraction, node));
                nodes.push(node);
            }
        }
        // Out along one chord and back, or all at one point: as drawn it encloses
        // nothing, and the faces beside it meet there.
        if nodes.len() == 1 || nodes.len() == 3 && nodes[0].mesh == nodes[2].mesh {
            closed_up = true;
            continue;
        }
        if nodes.len() < 4 || nodes[0].mesh != nodes[nodes.len() - 1].mesh {
            return Err(failure("a loop of the face is not closed"));
        }
        let tolerance = uses.first().map_or(0.0, |usage| {
            let edge = body.model.edge(usage.edge);
            let vertex = if usage.along { edge.start } else { edge.end };
            vertex.map_or(usage.line.tolerance, |vertex| {
                mm(body.model.vertex(vertex).tolerance.as_ref())
            })
        });
        for end in [nodes[0], nodes[nodes.len() - 1]] {
            let gap = distance(chart.position(end.uv, dec)?, positions[end.mesh]);
            if gap > tolerance.max(SAME_MM) {
                return Err(failure("a loop closes further off than its corner allows"));
            }
        }
        boundaries.push(nodes);
    }
    Ok((!closed_up || !boundaries.is_empty()).then_some(boundaries))
}

/// The uses of a face's edges, loop by loop, and the most that the model says of them.
fn walks_of<'k, 'a>(
    body: &Outline<'k, 'a>,
    face: FaceId,
    dec: &mut Decider,
) -> Result<(Vec<Vec<Use<'k, 'a>>>, f64), Refusal> {
    let model = body.model;
    let mut recorded = 0.0f64;
    let mut walks = Vec::new();
    for ring in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*ring) else {
            continue;
        };
        let mut uses = Vec::with_capacity(coedges.len());
        for id in coedges {
            let own = model.coedge(*id);
            let (Some(line), Some(row)) = (body.lines.get(&own.edge), body.rows.get(&own.edge))
            else {
                return Err(failure("a shared edge of the face has no preview samples"));
            };
            recorded = recorded.max(line.tolerance);
            let mut range = line.range;
            range.sort_by(f64::total_cmp);
            let trace = model
                .trace(*id)
                .map(|trace| TraceForm::of(trace, range, dec))
                .transpose()?;
            uses.push(Use {
                id: *id,
                edge: own.edge,
                line,
                row,
                along: own.sense == Sense::Same,
                trace,
            });
        }
        walks.push(uses);
    }
    Ok((walks, recorded))
}

fn once<'a>(
    model: &'a Model,
    body: BodyId,
    options: &PreviewOptions,
    (kept, mut requests): Splits<'_, 'a>,
    dec: &mut Decider,
) -> Result<PreviewMesh, Refusal> {
    let mut mesh = PreviewMesh::default();
    let mut omitted = Vec::new();
    let start = (&mut mesh, &mut kept.traced);
    let (vertices, mut places) = corners_of(model, body, start, options, dec)?;
    let (lines, rows) = rows_of(
        model,
        body,
        (&vertices, &mut places),
        (kept, &mut omitted),
        &mut mesh,
        options,
        dec,
    )?;
    let corners = slacks(model, &vertices, &lines, &rows, &mesh.positions);
    let outline = Outline {
        model,
        lines: &lines,
        rows: &rows,
        corners: &corners,
    };
    let numbers: BTreeMap<EdgeId, usize> = (lines.keys().copied()).zip(0..).collect();
    let mut sides = Shared::of(&mesh);
    let mut drawn = Vec::new();
    let faces = model.faces_of_body(body);
    // The boundary of each drawn face whose surface has another part for it.
    let mut regions: BTreeMap<usize, Region<'_, FaceId>> = BTreeMap::new();
    for face in &faces {
        if encloses_nothing(model, *face, dec)? {
            continue;
        }
        let start = (mesh.positions.len(), mesh.triangles.len(), mesh.faces.len());
        let mut face_mesh = |mesh: &mut PreviewMesh, dec: &mut Decider| {
            let stored = model.face(*face);
            let form = model.geom().surface_form(stored.surface, dec)?;
            let (walks, recorded) = walks_of(&outline, *face, dec)?;
            // A face with no edges is all of its surface.
            let natural = if walks.is_empty() {
                form.closed(recorded.max(1e-7), None)
            } else {
                None
            };
            let chord = options.chord_tolerance.to_f64_nearest();
            let mut fresh = None;
            if !kept.charts.contains_key(face) {
                let points = |usage: &Use<'_, '_>| {
                    let row = usage.travelled();
                    row.map(|(_, at)| mesh.positions[at]).collect()
                };
                let edges: Vec<Vec<P>> = walks.iter().flatten().map(points).collect();
                let mut chart = Chart::new(form, recorded, (stored.sense, &edges), dec)?;
                chart.off = mm(stored.tolerance.as_ref());
                fresh = Some(chart);
            }
            for uses in &walks {
                let chart = fresh.as_ref().unwrap_or_else(|| &kept.charts[face].0);
                let sampled = (chord, &*mesh.positions);
                find_feet(*face, chart, uses, sampled, &mut kept.feet, dec)?;
            }
            let mut poles = stored
                .loops
                .iter()
                .filter_map(|ring| match model.loop_(*ring) {
                    Loop::Vertex(vertex) => Some(*vertex),
                    Loop::Coedges(_) => None,
                });
            let pole = poles.next().filter(|_| poles.next().is_none());
            if let Some(chart) = fresh {
                let foot = |usage: &Use<'_, '_>, (fraction, _): (f64, usize)| {
                    kept.feet[&(*face, usage.id, fraction.to_bits())].0
                };
                let first = walks.iter().flatten().next();
                let first = first.and_then(|usage| Some(foot(usage, usage.travelled().next()?)));
                let near = natural.map(|limits| limits.map(|[low, _]| low));
                let loops = walks.iter().map(|uses| {
                    let own = uses.iter().map(|usage| {
                        let points = usage.row.iter().map(|(_, at)| mesh.positions[*at]);
                        (numbers[&usage.edge], travelled(points, usage.along))
                    });
                    own.collect()
                });
                let around = (chart.periods(), chart.limits);
                let closure = Closure::of(around, recorded, near.or(first).unwrap_or_default())
                    .with_loops(loops);
                let turning = Turning {
                    carrier: &chart,
                    closure: &closure,
                };
                for usage in walks.iter().flatten() {
                    turning.look_past(usage.travelled().map(|at| foot(usage, at)), dec)?;
                }
                if pole.is_some() {
                    turning.look(dec)?;
                }
                kept.charts.insert(*face, (chart, closure));
            }
            let boundaries = loop {
                let found = boundaries_of(
                    (&outline, *face),
                    &walks,
                    (&mut *kept, &mut requests),
                    &mesh.positions,
                    options,
                    dec,
                )?;
                let Some(boundaries) = found else {
                    return Ok(None);
                };
                let (chart, closure) = &kept.charts[face];
                let turning = Turning {
                    carrier: chart,
                    closure,
                };
                if !turning.look_back(&boundaries, &corners, dec)? {
                    break boundaries;
                }
                // Placed beside poles that nobody knew of.
                kept.place_again(*face);
            };
            // Every face is built again with the splits asked for so far.
            if requests.as_ref().is_some_and(|asked| !asked.is_empty()) {
                return Ok(None);
            }
            let (chart, closure) = &kept.charts[face];
            let region = Region {
                name: face,
                same_sense: stored.sense == Sense::Same,
                boundaries,
                vertex: pole.map(|vertex| {
                    let tolerance = mm(model.vertex(vertex).tolerance.as_ref());
                    (vertices[&vertex], tolerance)
                }),
                natural,
                closure: closure.clone(),
                corners: &corners,
            };
            let split = |loops: &[Vec<Node>], dec: &mut Decider| {
                let Some(requests) = requests.as_deref_mut() else {
                    return Ok(false);
                };
                request_splits(loops, &rows, &lines, requests, dec)?;
                Ok(!requests.is_empty())
            };
            let own = (false, &mut sides);
            let found = draw(&region, chart, own, split, mesh, options, dec)?;
            Ok(found.map(|found| (found, region)))
        };
        match face_mesh(&mut mesh, dec) {
            Ok(None) => {}
            Ok(Some((found, region))) => {
                if found.choice {
                    regions.insert(drawn.len(), region);
                }
                drawn.push(found);
            }
            Err(reason) => {
                omit(
                    &mut omitted,
                    PreviewOmission::Face {
                        face: *face,
                        reason,
                    },
                )?;
                mesh.positions.truncate(start.0);
                mesh.triangles.truncate(start.1);
                mesh.faces.truncate(start.2);
            }
        }
    }
    // A pass that asked for finer edges is not the one shown.
    if requests.is_none_or(|asked| asked.is_empty()) {
        let charts = &kept.charts;
        let mut other = |at: usize, mesh: &mut PreviewMesh, dec: &mut Decider| {
            let region = &regions[&at];
            let chart = &charts[region.name].0;
            draw_other(region, chart, &mut sides, mesh, options, dec)
        };
        let solid = 0..drawn.len();
        settle(&mut mesh, &drawn, &[solid], &mut other, dec)?;
    }
    mesh.omitted = omitted;
    dec.check_deadline()?;
    Ok(mesh)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opened(source: &[u8]) -> catallax_import::tolerant::Filled {
        use catallax_import::{sha256_hex, tolerant::opened::open_step};
        use catallax_numbers::with_operation_budget;
        use catallax_recipe::StepId;
        let (digest, step) = (sha256_hex(source), StepId::new("part").unwrap());
        // With no work left for a proof, so that the solid is as it was read.
        let open = |allowance| {
            let dec = &mut Decider::default();
            let open = || open_step(source, &digest, &step, Default::default(), dec);
            with_operation_budget(allowance, open).0.unwrap()
        };
        let whole = open(20_000_000);
        let opened = open(whole.read_work_used() + whole.native_admission_work_used() + 50);
        let solid = opened.solid(0, &mut Decider::default()).unwrap();
        solid.clone()
    }

    /// Two straight degree-one splines between the same two vertices, 1.5 um
    /// apart, which admission welds into one edge.
    const WELDED_DIGON: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('welded digon'),'2;1');
FILE_NAME('digon.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(1.,2.,0.));
#2=DIRECTION('',(0.,0.,1.));
#3=DIRECTION('',(1.,0.,0.));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=PLANE('',#4);
#6=CARTESIAN_POINT('',(1.,2.,0.));
#7=CARTESIAN_POINT('',(1.2,2.01,0.));
#8=VERTEX_POINT('',#6);
#9=VERTEX_POINT('',#7);
#10=B_SPLINE_CURVE_WITH_KNOTS('',1,(#6,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#11=CARTESIAN_POINT('',(1.2,2.0115,0.));
#12=CARTESIAN_POINT('',(1.,2.0015,0.));
#13=B_SPLINE_CURVE_WITH_KNOTS('',1,(#11,#12),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);
#14=EDGE_CURVE('',#8,#9,#10,.T.);
#15=EDGE_CURVE('',#9,#8,#13,.T.);
#16=ORIENTED_EDGE('',*,*,#14,.T.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#18=EDGE_LOOP('',(#16,#17));
#19=FACE_BOUND('',#18,.T.);
#20=FACE_SURFACE('',(#19),#5,.T.);
#21=CLOSED_SHELL('',(#20));
#22=SHELL_BASED_SURFACE_MODEL('',(#21));
#23=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#24=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#23)) REPRESENTATION_CONTEXT('','') );
#25=MANIFOLD_SURFACE_SHAPE_REPRESENTATION('',(#22),#24);
ENDSEC;
END-ISO-10303-21;";

    #[test]
    fn a_place_that_two_faces_ask_for_is_added_once() {
        let mut row = vec![0.25];
        let place = 1.0 / 3.0;
        assert!(add_places(
            &mut row,
            vec![place, place + 1e-13, 0.25 - 1e-13]
        ));
        assert_eq!(row, [0.25, place]);
        assert!(!add_places(&mut row, vec![place - 1e-13]));
        // The finest halving of a chord is another place.
        assert!(add_places(&mut row, vec![0.25 + libm::ldexp(1.0, -32)]));
        assert_eq!(row.len(), 3);
    }

    #[test]
    fn a_welded_digon_is_left_out_rather_than_refused() {
        let source = WELDED_DIGON.as_bytes();
        let filled = opened(source);
        let faces = filled.model.faces_of_body(filled.body);
        assert_eq!(faces.len(), 1);
        let mut dec = Decider::default();
        assert!(encloses_nothing(&filled.model, faces[0], &mut dec).unwrap());
        // The first pass draws the body: its edge and no face.
        let options = PreviewOptions::default();
        let mesh = build(&filled.model, filled.body, &options, &mut dec).unwrap();
        assert!(mesh.omitted.is_empty());
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 1);
        // The answer says which face it did without.
        let mesh = preview_body(&filled.model, filled.body, &options, &mut dec).unwrap();
        let [PreviewOmission::Face { face, reason }] = mesh.omitted.as_slice() else {
            panic!("{:?}", mesh.omitted);
        };
        assert_eq!((*face, reason.code), (faces[0], WITHOUT_AREA));
    }

    /// Two lines on a cylinder between the same two vertices, 0.06 um apart, as a
    /// public file has them. Each is one chord, so the face encloses nothing as it is
    /// drawn, and the faces beside it meet there.
    #[test]
    fn a_face_between_two_equal_chords_is_passed_over() {
        let data = "#1=CARTESIAN_POINT('',(29.0630249607978,10.795,-13.5523111083699));
#2=DIRECTION('',(0.,-1.,0.));
#3=DIRECTION('',(0.979628198366334,0.,0.200819802224608));
#4=AXIS2_PLACEMENT_3D('',#1,#2,#3);
#5=CYLINDRICAL_SURFACE('',#4,25.4);
#6=CARTESIAN_POINT('',(49.2682708548393,15.5575,1.83950614500094));
#7=CARTESIAN_POINT('',(49.2682708548393,6.0325,1.83950614500092));
#8=VERTEX_POINT('',#6);
#9=VERTEX_POINT('',#7);
#10=CARTESIAN_POINT('',(49.2683077166824,10.795,1.83945775536862));
#11=CARTESIAN_POINT('',(49.268269339899,10.795,1.83950813370798));
#12=VECTOR('',#2,1.);
#13=LINE('',#10,#12);
#26=LINE('',#11,#12);
#14=EDGE_CURVE('',#8,#9,#13,.T.);
#15=EDGE_CURVE('',#8,#9,#26,.T.);
#16=ORIENTED_EDGE('',*,*,#14,.F.);
#17=ORIENTED_EDGE('',*,*,#15,.T.);
#27=ORIENTED_EDGE('',*,*,#15,.F.);
#28=ORIENTED_EDGE('',*,*,#14,.T.);
#29=EDGE_LOOP('',(#27,#28));
#30=FACE_BOUND('',#29,.T.);
#31=FACE_SURFACE('',(#30),#5,.F.);
";
        let [from, to] = ["#1=CART", "#18=EDGE"].map(|at| WELDED_DIGON.find(at).unwrap());
        // The second face runs the two edges the other way: a free edge would be joined
        // to the one beside it.
        let rest = WELDED_DIGON[to..].replace("(#20)", "(#20,#31)");
        let source = [&WELDED_DIGON[..from], data, &rest].concat();
        let filled = opened(source.as_bytes());
        let faces = filled.model.faces_of_body(filled.body);
        assert_eq!(faces.len(), 2);
        let mut dec = Decider::default();
        for face in faces {
            assert!(!encloses_nothing(&filled.model, face, &mut dec).unwrap());
        }
        let options = PreviewOptions::default();
        let mesh = build(&filled.model, filled.body, &options, &mut dec).unwrap();
        assert!(mesh.omitted.is_empty(), "{:?}", mesh.omitted);
        assert!(mesh.faces.is_empty() && mesh.triangles.is_empty());
        assert_eq!(mesh.edges.len(), 2);
    }
}
