//! When a body with tolerances is a solid.
//!
//! Qi and Shapiro ("Topological formulation of tolerant solid modeling",
//! Computer-Aided Design 38, 2006, definition 2.12) call a body valid when the
//! points clearly inside and the points clearly outside still describe one
//! bounded solid with an inside. [`Model::check`] has the structure and the
//! order of the tolerances. Two things are left, and both are read here from the
//! stored numbers:
//!
//! - The zones round two entities that share no topology keep clear of each
//!   other, by the pair rule of the tolerance decisions (rule T5). Neighbours
//!   then meet only in the zone of what they share, so the zones together are
//!   one band about the boundary, no thicker than twice the largest tolerance.
//! - Every shell encloses more than that band holds: its volume is more than its
//!   area times the largest tolerance, and it is the right way out.
//!
//! The zones are searched and the volume is summed in binary64. Neither is a
//! proof, and nothing here closes a gap: one inside its tolerance is part of a
//! valid body (section 3.2 of the paper).

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::SurfaceId;
use catallax_shapes::binary64::vector::{V, cross, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};

use crate::numerical::tolerance::{PAIR_ERROR_DIVISOR, PairVerdict, pair_verdict};
use crate::trace::TraceForm;
use crate::{
    BodyCheck, BodyId, BodyKind, CoedgeId, EdgeId, FaceId, Loop, LoopId, Model, Sense, ShellId,
    Tolerance, TopologyFault, VertexId,
};

/// The volume and the area that one shell encloses, by its own faces.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ShellMeasure {
    /// The shell.
    pub shell: ShellId,
    /// Its volume in cubic millimetres: below zero where its faces look inward,
    /// as those of a hollow do.
    pub volume: f64,
    /// Its area in square millimetres.
    pub area: f64,
}

/// Gauss's rule with five points on [-1, 1]: exact to the ninth degree.
const GAUSS: [(f64, f64); 5] = [
    (0.0, 0.568_888_888_888_888_9),
    (-0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (0.538_469_310_105_683_1, 0.478_628_670_499_366_5),
    (-0.906_179_845_938_664, 0.236_926_885_056_189_08),
    (0.906_179_845_938_664, 0.236_926_885_056_189_08),
];

/// How finely a shell is summed when its measure is asked for. A check of what
/// tolerances take up needs no digits and has one step.
const MEASURE_STEPS: u32 = 8;

/// Binary64 steps that are one unit of work, as a display's are.
const STEPS_PER_UNIT: u64 = 64;

/// The largest distance at which two places are one, when it is asked how a
/// boundary goes on. A tolerance larger than this is used instead.
const SAME_MM: f64 = 1e-7;

fn mm(tolerance: Option<&Tolerance>) -> f64 {
    tolerance.map_or(0.0, |t| t.mm().to_f64_nearest())
}

impl Model {
    /// Whether the tolerances of a body leave it a solid: empty when they do.
    ///
    /// [`Self::check`] comes first, and its faults are returned alone. A body
    /// with no tolerance has nothing more to answer. A shell with an edge whose
    /// curve has no parameters is not measured, and is not refused for it. A
    /// body that passes is recorded so ([`BodyCheck::Tolerances`]).
    pub fn check_tolerances(
        &mut self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<Vec<TopologyFault>, Refusal> {
        let mut faults = self.check(body);
        if !faults.is_empty() {
            return Ok(faults);
        }
        if self.tolerant_entity(body).is_some() {
            let read = Read::new(self, body, dec)?;
            read.zones(&mut faults, dec)?;
            if self.body(body).kind == BodyKind::Solid {
                read.shells(&mut faults, dec)?;
            }
        }
        if faults.is_empty() {
            self.record_check(body, BodyCheck::Tolerances);
        }
        Ok(faults)
    }

    /// The volume and the area of each shell of a solid, by its faces, or
    /// `None` for a shell with an edge whose curve has no parameters.
    pub fn shell_measures(
        &self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<Vec<Option<ShellMeasure>>, Refusal> {
        let mut read = Read::new(self, body, dec)?;
        read.steps = MEASURE_STEPS;
        let mut out = Vec::new();
        for lump in &self.body(body).lumps {
            for shell in &self.lump(*lump).shells {
                out.push(read.shell(*shell, dec)?);
            }
        }
        Ok(out)
    }

    /// The largest distance found between an edge's curve and its copy on each
    /// of its faces, at `places` parameters in each smooth piece, and how many
    /// were looked at. `None` without a range, a curve with parameters or a
    /// face. On a plane the copy is the curve's own foot. This is what
    /// [`Tolerance::measured`] is given; between the places the two may be
    /// farther apart.
    pub fn measured_edge_gap(
        &self,
        edge: EdgeId,
        places: u32,
        dec: &mut Decider,
    ) -> Result<Option<(f64, u32)>, Refusal> {
        let stored = self.edge(edge);
        let Some(range) = self.edge_range(edge) else {
            return Ok(None);
        };
        let range = range.each_ref().map(Rational::to_f64_nearest);
        let Some(curve) = self.geom().curve_form(stored.curve, dec)? else {
            return Ok(None);
        };
        let (mut widest, mut looked) = (None, 0);
        for coedge in self.coedges_of_edge(edge) {
            let Some((_, face)) = self.owner_of_coedge(coedge) else {
                continue;
            };
            let surface = self.geom().surface_form(self.face(face).surface, dec)?;
            let trace = match self.trace(coedge) {
                Some(trace) => Some(TraceForm::of(trace, range, dec)?),
                None if matches!(surface, SurfaceForm::Round(_, Round::Plane)) => None,
                None => return Ok(None),
            };
            let mut breaks = curve.breaks(range);
            breaks.extend(trace.iter().flat_map(TraceForm::breaks));
            breaks.retain(|t| (range[0]..=range[1]).contains(t));
            breaks.sort_by(f64::total_cmp);
            breaks.dedup();
            let steps = places.max(1);
            dec.charge_work(1 + breaks.len() as u64 * u64::from(steps) / STEPS_PER_UNIT)?;
            for part in breaks.windows(2) {
                for k in 0..=steps {
                    let t = part[0] + (part[1] - part[0]) * f64::from(k) / f64::from(steps);
                    let p = curve.point(t);
                    let gap = match (&trace, surface) {
                        (Some(trace), _) => length(sub(p, surface.point(trace.at(t)[0]))),
                        (None, SurfaceForm::Round(f, _)) => f.local(p)[2].abs(),
                        (None, _) => unreachable!("left above"),
                    };
                    widest = Some(widest.unwrap_or(0.0f64).max(gap));
                    looked += 1;
                }
            }
        }
        Ok(widest.map(|gap| (gap, looked)))
    }
}

/// One use of an edge by a face, as it is summed and searched.
struct Side<'a> {
    curve: &'a CurveForm,
    range: [f64; 2],
    /// Whether the loop runs along the curve.
    forward: bool,
    trace: Option<TraceForm>,
}

/// A step of a loop in the parameters: a place, how it moves, and its share.
struct Node {
    uv: [f64; 2],
    d: [f64; 2],
    weight: f64,
}

/// A loop in the parameters of its face, closed.
struct Walk {
    nodes: Vec<Node>,
    /// The places it passes, for a drawing of it with straight sides.
    outline: Vec<[f64; 2]>,
    /// How many turns it makes round each parameter that repeats.
    turns: [i64; 2],
}

/// How the loops of a face go round its surface.
struct Going {
    /// The parameter to sum over, and to cross the loops at: the one they go
    /// round, if any.
    over: usize,
    /// Where the face goes on to beyond its loops: a side that is one point.
    end: Option<f64>,
}

struct Read<'a> {
    model: &'a Model,
    body: BodyId,
    edges: BTreeMap<EdgeId, Option<(&'a CurveForm, [f64; 2])>>,
    surfaces: BTreeMap<SurfaceId, &'a SurfaceForm>,
    points: BTreeMap<VertexId, V>,
    /// How many equal steps each smooth piece is summed in, each way.
    steps: u32,
    /// A point of the body, so that no volume is lost to a far origin.
    centre: V,
    largest: f64,
}

impl<'a> Read<'a> {
    fn new(model: &'a Model, body: BodyId, dec: &mut Decider) -> Result<Self, Refusal> {
        let points: BTreeMap<_, _> = model
            .vertices_of_body(body)
            .into_iter()
            .map(|v| {
                let p = model.geom().position(model.vertex(v).point);
                let read = |x: &Real| -> Result<f64, Refusal> {
                    Ok(match x.rational_ref() {
                        Some(x) => x.to_f64_nearest(),
                        None => dec.enclose_at(x, 128)?.mid().to_f64_nearest(),
                    })
                };
                Ok((v, [read(&p.x)?, read(&p.y)?, read(&p.z)?]))
            })
            .collect::<Result<_, Refusal>>()?;
        let mut edges = BTreeMap::new();
        for edge in model.edges_of_body(body) {
            edges.insert(edge, span(model, edge, &points, dec)?);
        }
        let mut surfaces = BTreeMap::new();
        for face in model.faces_of_body(body) {
            let id = model.face(face).surface;
            surfaces.insert(id, model.geom().surface_form(id, dec)?);
        }
        let centre = match (points.values().next(), edges.values().flatten().next()) {
            (Some(p), _) => *p,
            (None, Some((curve, range))) => curve.point(range[0]),
            (None, None) => surfaces
                .values()
                .next()
                .map_or([0.0; 3], |s| s.point([0.0; 2])),
        };
        let largest = model
            .faces_of_body(body)
            .into_iter()
            .map(|f| mm(model.face(f).tolerance.as_ref()))
            .chain(edges.keys().map(|e| mm(model.edge(*e).tolerance.as_ref())))
            .chain(
                points
                    .keys()
                    .map(|v| mm(model.vertex(*v).tolerance.as_ref())),
            )
            .fold(0.0, f64::max);
        Ok(Self {
            model,
            body,
            edges,
            surfaces,
            points,
            steps: 1,
            centre,
            largest,
        })
    }

    fn surface(&self, face: FaceId) -> &'a SurfaceForm {
        self.surfaces[&self.model.face(face).surface]
    }

    /// Whether a face's outward side is the one its parameters give, as far as
    /// the kind of its surface tells.
    fn along(&self, face: FaceId) -> bool {
        self.model.face(face).sense == Sense::Same
    }

    fn side(&self, coedge: CoedgeId, dec: &mut Decider) -> Result<Option<Side<'a>>, Refusal> {
        let coedge_ = self.model.coedge(coedge);
        let edge = self.model.edge(coedge_.edge);
        let Some((curve, range)) = self.edges[&coedge_.edge] else {
            return Ok(None);
        };
        let trace = match self.model.trace(coedge) {
            Some(trace) => Some(TraceForm::of(trace, range, dec)?),
            None => None,
        };
        Ok(Some(Side {
            curve,
            range,
            forward: coedge_.sense == edge.sense,
            trace,
        }))
    }

    /// A loop in the parameters of its face. An edge without a trace is placed
    /// by its own feet, which only a surface with a formula for them has:
    /// `None` for another.
    fn walk(
        &self,
        face: FaceId,
        boundary: LoopId,
        dec: &mut Decider,
    ) -> Result<Option<Walk>, Refusal> {
        let Loop::Coedges(coedges) = self.model.loop_(boundary) else {
            return Ok(Some(Walk {
                nodes: Vec::new(),
                outline: Vec::new(),
                turns: [0; 2],
            }));
        };
        let surface = self.surface(face);
        let (periods, limits) = (surface.periods(), surface.limits());
        let mut nodes: Vec<Node> = Vec::new();
        let mut outline: Vec<[f64; 2]> = Vec::new();
        for coedge in coedges {
            let Some(side) = self.side(*coedge, dec)? else {
                return Ok(None);
            };
            if side.trace.is_none() && !matches!(surface, SurfaceForm::Round(..)) {
                return Ok(None);
            }
            let first = nodes.len();
            let start = outline.len();
            if !self.run(surface, &side, &mut nodes, &mut outline, dec)? {
                return Ok(None);
            }
            // Whole turns, so that the side starts where the last one ended.
            let shift = match start.checked_sub(1).map(|last| outline[last]) {
                Some(last) => self.turn_to(face, last, outline[start], periods, limits),
                None => [0.0; 2],
            };
            for node in &mut nodes[first..] {
                node.uv = [node.uv[0] + shift[0], node.uv[1] + shift[1]];
            }
            for uv in &mut outline[start..] {
                *uv = [uv[0] + shift[0], uv[1] + shift[1]];
            }
            // What the last side did not reach: a whole side of the parameters
            // that is one point, or a gap inside the tolerance.
            if start > 0 {
                straight(outline[start - 1], outline[start], &mut nodes);
            }
        }
        let (Some(first), Some(last)) = (outline.first().copied(), outline.last().copied()) else {
            return Ok(None);
        };
        let shift = self.turn_to(face, last, first, periods, limits);
        let end = [first[0] + shift[0], first[1] + shift[1]];
        straight(last, end, &mut nodes);
        outline.push(end);
        let turns = [0, 1]
            .map(|i| periods[i].map_or(0, |period| ((end[i] - first[i]) / period).round() as i64));
        Ok(Some(Walk {
            nodes,
            outline,
            turns,
        }))
    }

    /// The whole turns that bring `next` to where a loop goes on from `last`.
    ///
    /// Both name one point. Where that point is a whole side of the parameters,
    /// the loop runs along the side with the face on its left, as it does
    /// everywhere: back along the high side and on along the low one.
    fn turn_to(
        &self,
        face: FaceId,
        last: [f64; 2],
        next: [f64; 2],
        periods: [Option<f64>; 2],
        limits: [Option<[f64; 2]>; 2],
    ) -> [f64; 2] {
        let surface = self.surface(face);
        let same = SAME_MM.max(4.0 * self.largest);
        std::array::from_fn(|i| {
            let Some(period) = periods[i] else { return 0.0 };
            let other = 1 - i;
            let side = limits[other].and_then(|ends| {
                let near = |end: f64| {
                    let mut uv = last;
                    uv[other] = end;
                    let mut across = uv;
                    across[i] += 0.5 * period;
                    end.is_finite()
                        && length(sub(surface.point(uv), surface.point(last))) <= same
                        && length(sub(surface.point(uv), surface.point(across))) <= same
                };
                [false, true]
                    .into_iter()
                    .find(|high| near(ends[usize::from(*high)]))
            });
            let step = next[i] - last[i];
            match side {
                None => -(step / period).round() * period,
                Some(high) => {
                    // On for the low side of the second parameter, back for its
                    // high one, and the other way for the sides of the first.
                    let on = (high == (i == 1)) == self.along(face);
                    let slack = 1e-9 * period;
                    let turns = if on {
                        ((slack - step) / period).ceil()
                    } else {
                        ((-slack - step) / period).floor()
                    };
                    turns * period
                }
            }
        })
    }

    /// One side of a loop: its nodes and the places it passes. `false` where a
    /// foot was not found.
    fn run(
        &self,
        surface: &SurfaceForm,
        side: &Side<'_>,
        nodes: &mut Vec<Node>,
        outline: &mut Vec<[f64; 2]>,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let [low, high] = side.range;
        let mut breaks = side.curve.breaks(side.range);
        breaks.extend(side.trace.iter().flat_map(TraceForm::breaks));
        breaks.retain(|t| (low..=high).contains(t));
        breaks.sort_by(f64::total_cmp);
        breaks.dedup();
        let mut breaks = finer(breaks, self.steps);
        dec.charge_work(1 + (breaks.len() * GAUSS.len()) as u64 / STEPS_PER_UNIT)?;
        if !side.forward {
            breaks.reverse();
        }
        let mut seed = None;
        // The place at a parameter, and how it moves with it: the trace's own,
        // or the foot's, whose move is that of the curve along the surface.
        let mut place = |t: f64| -> Option<[[f64; 2]; 2]> {
            if let Some(trace) = &side.trace {
                return Some(trace.at(t));
            }
            let [p, d, _] = side.curve.jet(t);
            let found = surface.nearest([[0.0; 2]; 2], p, seed, || true)?;
            let uv = found.at.uv;
            // The first foot has no turn to follow and keeps its own.
            seed = Some(uv);
            let [du, dv] = found.at.d;
            let (a, b, c) = (dot(du, du), dot(du, dv), dot(dv, dv));
            let (e, g) = (dot(d, du), dot(d, dv));
            let size = a * c - b * b;
            let way = if size > 1e-24 * a * c && size > 0.0 {
                [(e * c - g * b) / size, (g * a - e * b) / size]
            } else {
                [0.0, if c > 0.0 { g / c } else { 0.0 }]
            };
            Some([uv, way])
        };
        for part in breaks.windows(2) {
            let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
            let Some([from, _]) = place(part[0]) else {
                return Ok(false);
            };
            outline.push(from);
            // In the order they lie, so that a foot follows the one before.
            for (x, weight) in [GAUSS[3], GAUSS[1], GAUSS[0], GAUSS[2], GAUSS[4]] {
                let Some([uv, d]) = place(middle + half * x) else {
                    return Ok(false);
                };
                outline.push(uv);
                nodes.push(Node {
                    uv,
                    d,
                    weight: weight * half,
                });
            }
        }
        let Some([end, _]) = place(breaks[breaks.len() - 1]) else {
            return Ok(false);
        };
        outline.push(end);
        Ok(true)
    }

    /// The volume and the area of a shell, by Green's theorem over the
    /// parameters of each face, and by the divergence theorem over them all.
    fn shell(&self, shell: ShellId, dec: &mut Decider) -> Result<Option<ShellMeasure>, Refusal> {
        let (mut volume, mut area) = (0.0, 0.0);
        for face in &self.model.shell(shell).faces {
            let Some([v, a]) = self.face(*face, dec)? else {
                return Ok(None);
            };
            volume += v;
            area += a;
        }
        Ok(Some(ShellMeasure {
            shell,
            volume,
            area,
        }))
    }

    /// What a face adds to the volume of its shell, and its area.
    fn face(&self, face: FaceId, dec: &mut Decider) -> Result<Option<[f64; 2]>, Refusal> {
        let surface = self.surface(face);
        let mut walks = Vec::new();
        for boundary in &self.model.face(face).loops {
            let Some(walk) = self.walk(face, *boundary, dec)? else {
                return Ok(None);
            };
            if !walk.nodes.is_empty() {
                walks.push(walk);
            }
        }
        let (periods, limits) = (surface.periods(), surface.limits());
        let way = if self.along(face) { 1.0 } else { -1.0 };
        // What a place adds to the volume and to the area.
        let share = |uv: [f64; 2]| {
            let jet = surface.jet(uv);
            let n = cross(jet.d[0], jet.d[1]);
            [dot(sub(jet.p, self.centre), n) / 3.0, length(n)]
        };
        // The sum along one parameter between two of its values.
        let line = |axis: usize, at: f64, [from, to]: [f64; 2], dec: &mut Decider| {
            let (range, sign) = if from <= to {
                ([from, to], 1.0)
            } else {
                ([to, from], -1.0)
            };
            let mut sum = [0.0; 2];
            if range[0] >= range[1] {
                return Ok(sum);
            }
            let breaks = finer(surface.breaks(axis, range), self.steps);
            dec.charge_work(1 + (breaks.len() * GAUSS.len()) as u64 / STEPS_PER_UNIT)?;
            for part in breaks.windows(2) {
                let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
                for (x, weight) in GAUSS {
                    let mut uv = [at; 2];
                    uv[axis] = middle + half * x;
                    let own = share(uv);
                    for k in 0..2 {
                        sum[k] += sign * weight * half * own[k];
                    }
                }
            }
            Ok::<_, Refusal>(sum)
        };
        if walks.is_empty() {
            // The whole of a closed surface.
            let whole = |i: usize| match (periods[i], limits[i]) {
                (Some(period), _) => Some([0.0, period]),
                (None, Some(ends)) if ends[0].is_finite() && ends[1].is_finite() => Some(ends),
                _ => None,
            };
            let (Some(first), Some(second)) = (whole(0), whole(1)) else {
                return Ok(None);
            };
            let mut sum = [0.0; 2];
            for part in finer(surface.breaks(0, first), self.steps).windows(2) {
                let (middle, half) = (0.5 * (part[0] + part[1]), 0.5 * (part[1] - part[0]));
                for (x, weight) in GAUSS {
                    let own = line(1, middle + half * x, second, dec)?;
                    for k in 0..2 {
                        sum[k] += weight * half * own[k];
                    }
                }
            }
            return Ok(Some([way * sum[0], sum[1]]));
        }
        let Some(Going { over, end }) = self.going(face, &walks) else {
            return Ok(None);
        };
        let inner = 1 - over;
        let turned = if over == 0 { -1.0 } else { 1.0 };
        let above = |turns: i64| self.above(face, over, turns);
        let base = end.unwrap_or(walks[0].nodes[0].uv[inner]);
        // On a surface that also repeats across, a loop with the face below it
        // is the next one above a loop with the face above it.
        let mean = |walk: &Walk| {
            walk.outline.iter().map(|uv| uv[inner]).sum::<f64>() / walk.outline.len() as f64
        };
        let lowest = walks
            .iter()
            .find(|walk| walk.turns[over] != 0 && above(walk.turns[over]))
            .map(mean);
        let mut sum = [0.0; 2];
        for walk in &walks {
            let lift = match (periods[inner], lowest) {
                (Some(period), Some(lowest))
                    if walk.turns[over] != 0 && !above(walk.turns[over]) =>
                {
                    ((lowest - mean(walk)) / period).ceil() * period
                }
                _ => 0.0,
            };
            for node in &walk.nodes {
                let part = turned * node.weight * node.d[over];
                if part.abs() > 0.0 {
                    let own = line(inner, node.uv[over], [base, node.uv[inner] + lift], dec)?;
                    for k in 0..2 {
                        sum[k] += part * own[k];
                    }
                }
            }
        }
        // The loops have the face on their left as seen from outside, so the
        // sum has the sign of the side that looks out.
        Ok(Some([sum[0], way * sum[1]]))
    }

    /// Whether the face is on the high side of a loop with so many turns round a
    /// parameter: the face is on the left of its loops.
    fn above(&self, face: FaceId, over: usize, turns: i64) -> bool {
        (turns > 0) == (self.along(face) == (over == 0))
    }

    /// `None` for loops that go round both parameters, and for a face that goes
    /// on without end.
    fn going(&self, face: FaceId, walks: &[Walk]) -> Option<Going> {
        let over = match [0, 1].map(|i| walks.iter().any(|walk| walk.turns[i] != 0)) {
            [true, true] => return None,
            [false, true] => 1,
            _ => 0,
        };
        let net: i64 = walks.iter().map(|walk| walk.turns[over]).sum();
        if net == 0 {
            return Some(Going { over, end: None });
        }
        let ends = self.surface(face).limits()[1 - over]?;
        let end = ends[usize::from(self.above(face, over, net))];
        end.is_finite().then_some(Going {
            over,
            end: Some(end),
        })
    }

    fn shells(&self, faults: &mut Vec<TopologyFault>, dec: &mut Decider) -> Result<(), Refusal> {
        for lump in &self.model.body(self.body).lumps {
            for (place, shell) in self.model.lump(*lump).shells.iter().enumerate() {
                let Some(ShellMeasure { volume, area, .. }) = self.shell(*shell, dec)? else {
                    continue;
                };
                let volume = if place == 0 { volume } else { -volume };
                let band = area.abs() * self.largest;
                // Written so that a volume that is no number fails too.
                if volume.abs() > band {
                    if volume < 0.0 {
                        faults.push(TopologyFault {
                            code: "topology.inside-out",
                            detail: format!("the faces of shell {shell:?} look into its material"),
                        });
                    }
                } else {
                    faults.push(TopologyFault {
                        code: "topology.no-inside",
                        detail: format!(
                            "shell {shell:?} encloses {volume} cubic mm, and its tolerances of up to {} mm over {area} square mm take up {band}",
                            self.largest
                        ),
                    });
                }
            }
        }
        Ok(())
    }

    /// The pair rule over every two entities that share no topology, of which
    /// one has a tolerance. Two faces are not paired: what brings them near is
    /// an edge or a vertex of one of them, or they cross, which is asked only
    /// of a proof.
    fn zones(&self, faults: &mut Vec<TopologyFault>, dec: &mut Decider) -> Result<(), Refusal> {
        let mut zones = self.entities(dec)?;
        zones.sort_by(|a, b| a.bounds[0][0].total_cmp(&b.bounds[0][0]));
        let mut open: Vec<usize> = Vec::new();
        for (i, zone) in zones.iter().enumerate() {
            open.retain(|j| zones[*j].bounds[0][1] >= zone.bounds[0][0]);
            dec.charge_work(1 + open.len() as u64 / STEPS_PER_UNIT)?;
            for j in &open {
                let other = &zones[*j];
                let near = (1..3).all(|axis| {
                    other.bounds[axis][0] <= zone.bounds[axis][1]
                        && zone.bounds[axis][0] <= other.bounds[axis][1]
                });
                if !near || zone.tolerance + other.tolerance <= 0.0 || zone.touches(other) {
                    continue;
                }
                let Some((gap, rounding)) = self.apart(zone, other, dec)? else {
                    continue;
                };
                let verdict = pair_verdict(zone.tolerance, other.tolerance, gap, rounding);
                if matches!(verdict, PairVerdict::Error | PairVerdict::Unresolved) {
                    faults.push(TopologyFault {
                        code: "topology.zones-touch",
                        detail: format!(
                            "{} and {} share no topology and are {gap} mm apart, and their tolerances of {} and {} mm take up more than half of that",
                            zone.name(), other.name(), zone.tolerance, other.tolerance
                        ),
                    });
                }
            }
            open.push(i);
        }
        Ok(())
    }

    fn entities(&self, dec: &mut Decider) -> Result<Vec<Zone<'a>>, Refusal> {
        let mut out = Vec::new();
        let mut add_zone = |what: What<'a>, tolerance: f64, touch: Touch, bounds: [[f64; 2]; 3]| {
            let reach = PAIR_ERROR_DIVISOR * tolerance;
            out.push(Zone {
                what,
                tolerance,
                touch,
                bounds: bounds.map(|[low, high]| [low - reach, high + reach]),
            });
        };
        for (vertex, p) in &self.points {
            let touch = Touch {
                vertices: BTreeSet::from([*vertex]),
                edges: BTreeSet::new(),
            };
            let tolerance = mm(self.model.vertex(*vertex).tolerance.as_ref());
            add_zone(
                What::Vertex(*vertex, *p),
                tolerance,
                touch,
                p.map(|x| [x, x]),
            );
        }
        for (edge, form) in &self.edges {
            let Some((curve, range)) = form else { continue };
            let stored = self.model.edge(*edge);
            let touch = Touch {
                vertices: [stored.start, stored.end].into_iter().flatten().collect(),
                edges: BTreeSet::from([*edge]),
            };
            dec.charge_work(1)?;
            let tolerance = mm(stored.tolerance.as_ref());
            add_zone(
                What::Edge(*edge, curve, *range),
                tolerance,
                touch,
                curve.bounds(*range),
            );
        }
        for face in self.model.faces_of_body(self.body) {
            let mut touch = Touch::default();
            let mut walks = Vec::new();
            for boundary in &self.model.face(face).loops {
                match self.model.loop_(*boundary) {
                    Loop::Vertex(v) => {
                        touch.vertices.insert(*v);
                    }
                    Loop::Coedges(coedges) => {
                        for coedge in coedges {
                            let edge = self.model.coedge(*coedge).edge;
                            touch.edges.insert(edge);
                            let ends = self.model.edge(edge);
                            touch
                                .vertices
                                .extend([ends.start, ends.end].into_iter().flatten());
                        }
                        walks.push(self.walk(face, *boundary, dec)?);
                    }
                }
            }
            // A face whose loops have no reading cannot say what is in it.
            let Some(walks) = walks.into_iter().collect::<Option<Vec<_>>>() else {
                continue;
            };
            let surface = self.surface(face);
            let Some(going) = self.going(face, &walks) else {
                continue;
            };
            let Some(region) = region(surface, &walks, &going) else {
                continue;
            };
            dec.charge_work(1)?;
            let bounds = surface.bounds(region);
            let tolerance = mm(self.model.face(face).tolerance.as_ref());
            let mut loops: Vec<_> = walks
                .into_iter()
                .map(|walk| walk.outline)
                .filter(|outline| !outline.is_empty())
                .collect();
            // The point the face goes on to is a side of it like any other.
            if let Some(end) = going.end {
                let side = region[going.over].map(|t| {
                    let mut uv = [end; 2];
                    uv[going.over] = t;
                    uv
                });
                loops.push(side.to_vec());
            }
            let outlines = Outlines {
                over: going.over,
                loops,
            };
            add_zone(
                What::Face(face, surface, region, outlines),
                tolerance,
                touch,
                bounds,
            );
        }
        Ok(out)
    }

    /// The least distance found between two entities, and what binary64 loses
    /// in it. `None` for two faces, and where a foot lies outside its face: the
    /// face's own edges are then the nearer pair.
    fn apart(
        &self,
        a: &Zone<'_>,
        b: &Zone<'_>,
        dec: &mut Decider,
    ) -> Result<Option<(f64, f64)>, Refusal> {
        dec.charge_work(1)?;
        Ok(match (&a.what, &b.what) {
            (What::Vertex(_, p), What::Vertex(_, q)) => {
                Some((length(sub(*p, *q)), 1e-15 * (length(*p) + length(*q))))
            }
            (What::Vertex(_, p), What::Edge(_, curve, range))
            | (What::Edge(_, curve, range), What::Vertex(_, p)) => curve
                .nearest(*range, *p, || true)
                .map(|foot| (foot.gap, curve.rounding(*p))),
            (What::Vertex(_, p), What::Face(_, surface, region, outlines))
            | (What::Face(_, surface, region, outlines), What::Vertex(_, p)) => {
                foot_in(surface, *region, outlines, *p).map(|(gap, _)| (gap, surface.rounding(*p)))
            }
            (What::Edge(_, first, range), What::Edge(_, second, other)) => {
                let mut best: Option<(f64, V)> = None;
                for t in stations(first, *range) {
                    let p = first.point(t);
                    if let Some(foot) = second.nearest(*other, p, || true)
                        && best.is_none_or(|(gap, _)| foot.gap < gap)
                    {
                        best = Some((foot.gap, foot.p));
                    }
                }
                dec.charge_work(stations(first, *range).len() as u64)?;
                // From foot to foot until neither comes nearer.
                let Some((mut gap, mut p)) = best else {
                    return Ok(None);
                };
                for turn in 0..64 {
                    let (curve, range) = if turn % 2 == 0 {
                        (first, range)
                    } else {
                        (second, other)
                    };
                    let Some(foot) = curve.nearest(*range, p, || true) else {
                        break;
                    };
                    let gained = gap - foot.gap;
                    (gap, p) = (gap.min(foot.gap), foot.p);
                    if turn > 1 && gained <= 1e-3 * gap {
                        break;
                    }
                }
                Some((gap, first.rounding(p) + second.rounding(p)))
            }
            (What::Edge(_, curve, range), What::Face(_, surface, region, outlines))
            | (What::Face(_, surface, region, outlines), What::Edge(_, curve, range)) => {
                let stations = stations(curve, *range);
                dec.charge_work(stations.len() as u64)?;
                let mut least: Option<f64> = None;
                let mut before: Option<f64> = None;
                for t in stations {
                    let found = foot_in(surface, *region, outlines, curve.point(t));
                    let signed = found.map(|(gap, side)| gap * side);
                    if let Some(signed) = signed {
                        // Through the face between two places on it.
                        let gap = if before.is_some_and(|before| before * signed < 0.0) {
                            0.0
                        } else {
                            signed.abs()
                        };
                        least = Some(least.map_or(gap, |least| least.min(gap)));
                    }
                    before = signed;
                }
                let at = curve.point(range[0]);
                least.map(|gap| (gap, curve.rounding(at) + surface.rounding(at)))
            }
            (What::Face(..), What::Face(..)) => None,
        })
    }
}

/// The same pieces, each in so many equal steps.
fn finer(breaks: Vec<f64>, steps: u32) -> Vec<f64> {
    let Some(last) = breaks.last().copied().filter(|_| steps > 1) else {
        return breaks;
    };
    let mut out: Vec<f64> = breaks
        .windows(2)
        .flat_map(|part| {
            (0..steps).map(|k| part[0] + (part[1] - part[0]) * f64::from(k) / f64::from(steps))
        })
        .collect();
    out.push(last);
    out
}

/// The nodes of a straight way between two places.
fn straight(from: [f64; 2], to: [f64; 2], nodes: &mut Vec<Node>) {
    let d = [to[0] - from[0], to[1] - from[1]];
    if d[0].hypot(d[1]) <= 1e-12 {
        return;
    }
    // A way along a whole turn is as long as eight pieces of a surface.
    let parts = 8;
    for part in 0..parts {
        for (x, weight) in GAUSS {
            let share = (f64::from(part) + 0.5 * (1.0 + x)) / f64::from(parts);
            nodes.push(Node {
                uv: [from[0] + d[0] * share, from[1] + d[1] * share],
                d,
                weight: 0.5 * weight / f64::from(parts),
            });
        }
    }
}

/// An edge's curve and the part of it the edge is. An exact edge stores none:
/// its ends say it, or a whole turn where it has none.
fn span<'a>(
    model: &'a Model,
    edge: EdgeId,
    points: &BTreeMap<VertexId, V>,
    dec: &mut Decider,
) -> Result<Option<(&'a CurveForm, [f64; 2])>, Refusal> {
    let stored = model.edge(edge);
    let Some(curve) = model.geom().curve_form(stored.curve, dec)? else {
        return Ok(None);
    };
    if let Some(range) = model.edge_range(edge) {
        let range = range.each_ref().map(Rational::to_f64_nearest);
        return Ok(Some((curve, range)));
    }
    let whole = curve
        .limits()
        .or(curve.period().map(|period| [0.0, period]));
    let (Some(start), Some(end)) = (stored.start, stored.end) else {
        return Ok(whole.map(|whole| (curve, whole)));
    };
    let ends = if stored.sense == Sense::Same {
        [start, end]
    } else {
        [end, start]
    };
    let place = |vertex: VertexId| match (curve, whole) {
        (CurveForm::Line(o, d), _) => Some(dot(sub(points[&vertex], *o), *d) / dot(*d, *d)),
        (_, Some(whole)) => curve
            .nearest(whole, points[&vertex], || true)
            .map(|foot| foot.t),
        (CurveForm::Conic(f, conic), None) => {
            let [x, y, _] = f.local(points[&vertex]);
            Some(conic.parameter([x, y]))
        }
        _ => None,
    };
    let (Some(low), Some(mut high)) = (place(ends[0]), place(ends[1])) else {
        return Ok(None);
    };
    if let Some(period) = curve.period()
        && high <= low + 1e-12 * period
    {
        high += period;
    } else if ends[0] == ends[1]
        && let Some(whole) = whole
    {
        return Ok(Some((curve, whole)));
    }
    Ok((low < high).then_some((curve, [low, high])))
}

/// The loops of a face in its parameters, with straight sides.
struct Outlines {
    /// The parameter they go round, if they go round one.
    over: usize,
    loops: Vec<Vec<[f64; 2]>>,
}

/// What an entity shares with its neighbours.
#[derive(Default)]
struct Touch {
    vertices: BTreeSet<VertexId>,
    edges: BTreeSet<EdgeId>,
}

enum What<'a> {
    Vertex(VertexId, V),
    Edge(EdgeId, &'a CurveForm, [f64; 2]),
    /// With the rectangle of its parameters and its loops in them.
    Face(FaceId, &'a SurfaceForm, [[f64; 2]; 2], Outlines),
}

struct Zone<'a> {
    what: What<'a>,
    tolerance: f64,
    touch: Touch,
    bounds: [[f64; 2]; 3],
}

impl Zone<'_> {
    fn name(&self) -> String {
        match &self.what {
            What::Vertex(v, _) => format!("vertex {v:?}"),
            What::Edge(e, ..) => format!("edge {e:?}"),
            What::Face(f, ..) => format!("face {f:?}"),
        }
    }
    fn touches(&self, other: &Self) -> bool {
        !self.touch.vertices.is_disjoint(&other.touch.vertices)
            || !self.touch.edges.is_disjoint(&other.touch.edges)
    }
}

/// Places along an edge that a search starts from: its ends and eight steps in
/// each smooth piece.
fn stations(curve: &CurveForm, range: [f64; 2]) -> Vec<f64> {
    let breaks = curve.breaks(range);
    let mut out: Vec<f64> = breaks
        .windows(2)
        .flat_map(|part| (0..8).map(|k| part[0] + (part[1] - part[0]) * f64::from(k) / 8.0))
        .collect();
    out.push(range[1]);
    out
}

/// The rectangle of the parameters a face lies in: that of its loops, with a
/// whole turn of a parameter they go round and up to the point it goes on to.
fn region(surface: &SurfaceForm, walks: &[Walk], going: &Going) -> Option<[[f64; 2]; 2]> {
    let (periods, limits) = (surface.periods(), surface.limits());
    let whole = walks.iter().all(|walk| walk.outline.is_empty());
    let round = walks.iter().any(|walk| walk.turns[going.over] != 0);
    let mut out = [[0.0; 2]; 2];
    for i in 0..2 {
        let own = walks
            .iter()
            .flat_map(|walk| &walk.outline)
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], uv| {
                [low.min(uv[i]), high.max(uv[i])]
            });
        out[i] = match (periods[i], limits[i], going.end) {
            (Some(period), ..) if whole => [0.0, period],
            (_, Some(ends), _) if whole => ends,
            (Some(period), ..) if round && i == going.over => [own[0], own[0] + period],
            (_, _, Some(end)) if i != going.over => [own[0].min(end), own[1].max(end)],
            _ => own,
        };
        if !(out[i][0].is_finite() && out[i][1].is_finite()) {
            return None;
        }
    }
    Some(out)
}

/// The distance from a point to a face where its foot lies inside the loops,
/// and the side of the face it is on.
fn foot_in(
    surface: &SurfaceForm,
    region: [[f64; 2]; 2],
    outlines: &Outlines,
    p: V,
) -> Option<(f64, f64)> {
    let found = surface.nearest(region, p, None, || true)?.at;
    if !inside(surface, outlines, found.uv) {
        return None;
    }
    let n = surface.normal(found.uv).unwrap_or([0.0; 3]);
    let side = if dot(sub(p, found.p), n) < 0.0 {
        -1.0
    } else {
        1.0
    };
    Some((found.gap, side))
}

/// Whether a place is inside the loops: a line from it, across the parameter
/// they go round, meets them an odd number of times. A face without loops is the
/// whole of its surface.
fn inside(surface: &SurfaceForm, outlines: &Outlines, uv: [f64; 2]) -> bool {
    if outlines.loops.is_empty() {
        return true;
    }
    let (over, along) = (outlines.over, 1 - outlines.over);
    let period = surface.periods()[over];
    let mut odd = false;
    for outline in &outlines.loops {
        for pair in outline.windows(2) {
            let (a, b) = (pair[0], pair[1]);
            // The loops are drawn on any turn, and one may pass the place twice.
            let nearest = period.map_or(0.0, |p| ((a[over] - uv[over]) / p).round() * p);
            let beside = period.unwrap_or(0.0);
            let turns = [nearest - beside, nearest, nearest + beside];
            for turn in &turns[..if period.is_some() { 3 } else { 1 }] {
                let x = uv[over] + turn;
                if (a[over] > x) == (b[over] > x) {
                    continue;
                }
                let share = (x - a[over]) / (b[over] - a[over]);
                if a[along] + share * (b[along] - a[along]) > uv[along] {
                    odd = !odd;
                }
            }
        }
    }
    odd
}
