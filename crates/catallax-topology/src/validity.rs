//! When a body with tolerances is a solid.
//!
//! Qi and Shapiro ("Topological formulation of tolerant solid modeling",
//! Computer-Aided Design 38, 2006, definition 2.12) call a body valid when the
//! points clearly inside and the points clearly outside still describe one
//! bounded solid with an inside. [`Model::check`] has the structure and the
//! order of the tolerances. What is left is read here from the stored numbers:
//!
//! - The tolerances hold what they speak of (Jackson 1995): an edge's curve is
//!   within the edge's tolerance of its copy on each face, and a vertex within
//!   its own of the ends of its edges.
//! - The zones round two entities that share no topology keep clear of each
//!   other, by the pair rule of the tolerance decisions (rule T5). Entities that
//!   do share some are not compared.
//! - Every shell encloses more than the zones of its faces hold: its volume is
//!   more than the sum of each face's area times the largest tolerance on it.
//! - The faces bound one solid: along lines through every one of them the solid
//!   is entered and left in turn, as each face says of its own side ([`crate::Lines`]),
//!   and no two faces that share nothing pass through each other.
//!
//! The distances are searched and the volume is summed in binary64. Neither is a
//! proof, and nothing here closes a gap: one inside its tolerance is part of a
//! valid body (section 3.2 of the paper). What could not be read is said, and a
//! body with such a part has not passed.

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::binary64::vector::{V, cross, dot, length, sub};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};

use crate::crossing::meeting;
use crate::lines::{Hit, Lines, Skin};
use crate::numerical::tolerance::{PAIR_ERROR_DIVISOR, too_close};
use crate::pieces::{Piece, Shape, Tree, chords, clipped, middle, seen, tiles};
use crate::region::{Region, STEPS_PER_UNIT, Side, Unread};
use crate::trace::TraceForm;
use crate::{
    BodyCheck, BodyId, BodyKind, EdgeId, FaceId, Loop, LoopEdge, Model, Sense, ShellId, Tolerance,
    TopologyFault, VertexId, follow_loop,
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

/// Where one shell of a solid lies among the others.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ShellPlace {
    /// The shell.
    pub shell: ShellId,
    /// Whether its faces look away from what it encloses.
    pub outward: bool,
    /// The shells it is wholly inside.
    pub within: Vec<ShellId>,
}

/// What a check of a body's tolerances found.
#[derive(Clone, Debug, Default)]
pub struct ToleranceCheck {
    /// What is wrong with it.
    pub faults: Vec<TopologyFault>,
    /// Faces that have no reading, each with the reason. Nothing is known of
    /// them, so a body with one has not passed.
    pub unread: Vec<(FaceId, &'static str)>,
}

impl ToleranceCheck {
    /// Whether all of the body was looked at and nothing is wrong.
    pub fn passed(&self) -> bool {
        self.faults.is_empty() && self.unread.is_empty()
    }
}

/// How finely a shell is summed when its measure is asked for. A check of what
/// tolerances take up needs no digits and has one step.
const MEASURE_STEPS: u32 = 8;

/// The largest distance at which two places are one, when it is asked how a
/// boundary goes on. A tolerance larger than this is used instead. It is also
/// the least tolerance a measured gap is held against (rule T1's floor).
const SAME_MM: f64 = 1e-7;

/// A measured tolerance is the widest gap at some places, and between them the
/// gap can be a little wider. One that is wider by more than this share is not
/// what the tolerance says.
const SHORT: f64 = 1.1;

/// Lines through each face that have to say the solid is entered and left in turn.
const LINES: usize = 2;

/// Faces of a shell that say where it lies.
const SHELL_LINES: usize = 5;

/// Places in each smooth piece of an edge that it is compared with its copies
/// at.
const FIT_PLACES: u32 = 3;

fn mm(tolerance: Option<&Tolerance>) -> f64 {
    tolerance.map_or(0.0, |t| t.mm().to_f64_nearest())
}

/// Whether there is time left, for a search to ask at each step.
fn time(dec: &Decider) -> impl Fn() -> bool + '_ {
    move || dec.check_deadline_if_set().is_ok()
}

impl Model {
    /// Whether the tolerances of a body leave it a solid.
    ///
    /// [`Self::check`] comes first, and its faults are returned alone. A body that
    /// passes, all of it, is recorded so ([`BodyCheck::Tolerances`]). One with
    /// something that could not be looked at does not pass.
    pub fn check_tolerances(
        &mut self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<ToleranceCheck, Refusal> {
        self.check_tolerances_between(body, false, true, dec)
    }

    /// [`Self::check_tolerances`] for a body whose maker has proved that no
    /// face runs into another. No pair of faces is searched for a place where
    /// they cross, which is done in floating point and on long flat faces
    /// takes minutes. Every other rule is applied.
    pub(crate) fn check_tolerances_faces_apart(
        &mut self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<ToleranceCheck, Refusal> {
        self.check_tolerances_between(body, true, true, dec)
    }

    /// [`Self::check_tolerances`] for a sound solid carried through a map that
    /// is one to one over it, which keeps what is inside it. No line is drawn
    /// through it: on a face far narrower than it is long a line can miss
    /// where it leaves, and refuse a solid that is sound.
    pub(crate) fn check_tolerances_carried(
        &mut self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<ToleranceCheck, Refusal> {
        self.check_tolerances_between(body, false, false, dec)
    }

    fn check_tolerances_between(
        &mut self,
        body: BodyId,
        faces_apart: bool,
        lines: bool,
        dec: &mut Decider,
    ) -> Result<ToleranceCheck, Refusal> {
        let mut out = ToleranceCheck {
            faults: self.check(body),
            unread: Vec::new(),
        };
        if out.faults.is_empty() {
            let read = Read::new(self, body, 1, dec)?;
            out.unread = read.unread.clone();
            read.fit(&mut out.faults, dec)?;
            let parts = read.parts(dec)?;
            read.zones(&parts, faces_apart, &mut out.faults, dec)?;
            if self.body(body).kind == BodyKind::Surface {
                // Lines through a solid see what its boundaries leave out. A sheet
                // has only the boundaries themselves.
                for (face, own) in &read.faces {
                    if let Some(why) = own.region.ill_bounded() {
                        out.faults.push(TopologyFault {
                            code: "topology.ill-bounded",
                            detail: format!("face {face:?}: {why}"),
                        });
                    }
                }
            }
            if self.body(body).kind == BodyKind::Solid {
                // What the sums of a volume lose, as a share of the size cubed.
                // A form's faces are proved apart and the right way out, so
                // a wire thinner than the common share keeps its inside.
                let lost = if faces_apart { 1e-15 } else { 1e-12 };
                read.shells(lost, &mut out.faults, dec)?;
                // A line sees nothing of a face without a reading, and would
                // blame the others. And what is wrong already is wrong along
                // lines too.
                if lines && out.passed() {
                    read.turns(&parts, &mut out, dec)?;
                }
            }
        }
        if out.passed() {
            self.record_check(body, BodyCheck::Tolerances);
        }
        Ok(out)
    }

    /// The least distance between two vertices, edges or faces of a body that share no
    /// topology, of which one is not a face, where that is within `reach` millimetres:
    /// the smallest thing on the body. A short edge shows as its two ends, and a sliver
    /// as two of its edges.
    pub fn least_distance_within(
        &self,
        body: BodyId,
        reach: f64,
        dec: &mut Decider,
    ) -> Result<Option<f64>, Refusal> {
        let read = Read::new(self, body, 1, dec)?;
        let (entities, pieces) = read.pieces(0.5 * reach / PAIR_ERROR_DIVISOR, dec)?;
        let mut looked = 0;
        let mut near = Vec::new();
        Tree::new(&pieces).pairs(&pieces, &mut looked, &mut |i, j| {
            let [i, j] = if pieces[i].of < pieces[j].of {
                [i, j]
            } else {
                [j, i]
            };
            let (one, two) = (&entities[pieces[i].of], &entities[pieces[j].of]);
            let faces = matches!((&one.what, &two.what), (What::Face(..), What::Face(..)));
            if !faces && !one.touches(two) && !pieces[i].clear(&pieces[j], reach) {
                near.push((i, j));
            }
        });
        dec.charge_work(looked / STEPS_PER_UNIT + near.len() as u64)?;
        let mut least: Option<f64> = None;
        for (i, j) in near {
            let (one, two) = (&entities[pieces[i].of], &entities[pieces[j].of]);
            let found = read.gap(one, &pieces[i], two, &pieces[j], reach, dec);
            dec.check_deadline_if_set()?;
            if let Some((gap, _)) = found.filter(|(gap, _)| *gap <= reach) {
                least = Some(least.map_or(gap, |least| least.min(gap)));
            }
        }
        Ok(least)
    }

    /// The volume and the area of each shell of a solid, by its faces, or
    /// `None` for a shell with a face that has no reading.
    pub fn shell_measures(
        &self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<Vec<Option<ShellMeasure>>, Refusal> {
        let read = Read::new(self, body, MEASURE_STEPS, dec)?;
        let mut out = Vec::new();
        for lump in &self.body(body).lumps {
            for shell in &self.lump(*lump).shells {
                out.push(read.shell(*shell, dec)?.map(|(measure, _)| measure));
            }
        }
        Ok(out)
    }

    /// Where each shell of a body lies among the others, by the crossings along
    /// lines through its faces. `None` for one that the lines do not agree on,
    /// and for all where a face has no reading.
    pub fn shell_places(
        &self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<Vec<Option<ShellPlace>>, Refusal> {
        let read = Read::new(self, body, 1, dec)?;
        let shells: Vec<ShellId> = self
            .body(body)
            .lumps
            .iter()
            .flat_map(|lump| self.lump(*lump).shells.iter().copied())
            .collect();
        if !read.unread.is_empty() {
            return Ok(vec![None; shells.len()]);
        }
        let walls = read.walls();
        let lines = Lines::new(walls.iter().collect(), dec)?;
        let mut out = Vec::with_capacity(shells.len());
        for (place, shell) in shells.iter().enumerate() {
            let own: Vec<usize> = (0..walls.len())
                .filter(|&wall| walls[wall].shell == place)
                .collect();
            // Whether the shell looks out, and of each other one what the lines say
            // of being inside it: that it is, and that it is not.
            let mut outward = [false; 2];
            let mut inside = vec![[false; 2]; shells.len()];
            // A shell of few faces has more lines through each.
            let each = SHELL_LINES.div_ceil(own.len().max(1));
            for wall in own.iter().step_by(own.len().div_ceil(SHELL_LINES).max(1)) {
                dec.check_deadline()?;
                for line in lines.through(*wall).take(each) {
                    let (hits, all) = (&line.hits, &walls);
                    let of =
                        |shell: usize| hits.iter().filter(move |hit| all[hit.face].shell == shell);
                    let turn = of(place)
                        .next()
                        .is_some_and(|first| walls[first.face].out(first));
                    let even = of(place)
                        .enumerate()
                        .all(|(k, hit)| walls[hit.face].out(hit) == (turn != (k % 2 == 1)));
                    if !even || of(place).count() % 2 == 1 {
                        continue;
                    }
                    outward[usize::from(turn)] = true;
                    // Inside another where that one is crossed an odd number of times
                    // before the face is reached. Where the two touch, the line does
                    // not say which comes first.
                    let room = walls[*wall].room;
                    for other in (0..shells.len()).filter(|&other| other != place) {
                        if of(other).all(|hit| hit.at.abs() > room.max(walls[hit.face].room)) {
                            let before = of(other).filter(|hit| hit.at < 0.0).count();
                            inside[other][usize::from(before % 2 == 0)] = true;
                        }
                    }
                }
            }
            lines.charge(dec)?;
            out.push((outward[0] != outward[1]).then(|| {
                ShellPlace {
                    shell: *shell,
                    outward: outward[0],
                    // All of it: pieces that a file lists as hollows can reach into each
                    // other.
                    within: (0..shells.len())
                        .filter(|&other| inside[other] == [true, false])
                        .map(|other| shells[other])
                        .collect(),
                }
            }));
        }
        Ok(out)
    }

    /// Where a corner is, in binary64.
    pub fn corner_place(&self, vertex: VertexId, dec: &mut Decider) -> Result<V, Refusal> {
        place_of(self, vertex, dec)
    }

    /// An edge's curve in binary64 and the part of it the edge is, the lower
    /// parameter first. An exact edge stores no part: its ends say it, or a whole
    /// turn where it has none. `None` without a curve that has parameters.
    pub fn edge_span(
        &self,
        edge: EdgeId,
        dec: &mut Decider,
    ) -> Result<Option<(&CurveForm, [f64; 2])>, Refusal> {
        let points = [self.edge(edge).start, self.edge(edge).end]
            .into_iter()
            .flatten()
            .map(|v| Ok((v, place_of(self, v, dec)?)))
            .collect::<Result<_, Refusal>>()?;
        span(self, edge, &points, dec)
    }

    /// The largest distance found between an edge's curve and its copy on each
    /// of its faces, at `places` parameters in each smooth piece, and how many
    /// were looked at. `None` without a curve with parameters or a face. Where
    /// the edge has no copy on a face, its own feet there are taken. This is what
    /// [`Tolerance::measured`] is given; between the places the two may be
    /// farther apart.
    pub fn measured_edge_gap(
        &self,
        edge: EdgeId,
        places: u32,
        dec: &mut Decider,
    ) -> Result<Option<(f64, u32)>, Refusal> {
        let Some((curve, range)) = self.edge_span(edge, dec)? else {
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
                None => None,
            };
            let mut seed = None;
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
                        (Some(trace), _) => {
                            let uv = trace.at(t)[0];
                            length(sub(p, surface.point(uv))) + outside(surface, uv)
                        }
                        (None, SurfaceForm::Round(f, Round::Plane)) => f.local(p)[2].abs(),
                        (None, _) => {
                            let Some(foot) = surface.nearest(surface.limited(), p, seed, time(dec))
                            else {
                                dec.check_deadline()?;
                                return Ok(None);
                            };
                            seed = Some(foot.at.uv);
                            foot.at.gap
                        }
                    };
                    widest = Some(widest.unwrap_or(0.0f64).max(gap));
                    looked += 1;
                }
            }
        }
        Ok(widest.map(|gap| (gap, looked)))
    }
}

/// A face as it is read: its region, and what it shares with others.
struct Read64<'a> {
    region: Region<'a>,
    tolerance: f64,
    /// The largest tolerance on it, with those of its edges.
    widest: f64,
    /// How near to its edges a line through it says nothing.
    room: f64,
}

type Span<'a> = (&'a CurveForm, [f64; 2]);

struct Read<'a> {
    model: &'a Model,
    body: BodyId,
    edges: BTreeMap<EdgeId, Option<Span<'a>>>,
    points: BTreeMap<VertexId, V>,
    faces: BTreeMap<FaceId, Read64<'a>>,
    unread: Vec<(FaceId, Unread)>,
    /// A point of the body, so that no volume is lost to a far origin.
    centre: V,
}

impl<'a> Read<'a> {
    fn new(model: &'a Model, body: BodyId, steps: u32, dec: &mut Decider) -> Result<Self, Refusal> {
        let points: BTreeMap<_, _> = model
            .vertices_of_body(body)
            .into_iter()
            .map(|v| Ok((v, place_of(model, v, dec)?)))
            .collect::<Result<_, Refusal>>()?;
        let mut edges = BTreeMap::new();
        for edge in model.edges_of_body(body) {
            edges.insert(edge, span(model, edge, &points, dec)?);
        }
        let faces = model.faces_of_body(body);
        let centre = match (points.values().next(), edges.values().flatten().next()) {
            (Some(p), _) => *p,
            (None, Some((curve, range))) => curve.point(range[0]),
            (None, None) => match faces.first() {
                Some(face) => {
                    let surface = model.geom().surface_form(model.face(*face).surface, dec)?;
                    surface.point([0.0; 2])
                }
                None => [0.0; 3],
            },
        };
        let mut out = Self {
            model,
            body,
            edges,
            points,
            faces: BTreeMap::new(),
            unread: Vec::new(),
            centre,
        };
        for face in faces {
            dec.check_deadline()?;
            match out.face(face, steps, dec)? {
                Ok(read) => {
                    out.faces.insert(face, read);
                }
                Err(why) => out.unread.push((face, why)),
            }
        }
        Ok(out)
    }

    fn face(
        &self,
        face: FaceId,
        steps: u32,
        dec: &mut Decider,
    ) -> Result<Result<Read64<'a>, Unread>, Refusal> {
        let stored = self.model.face(face);
        let surface = self.model.geom().surface_form(stored.surface, dec)?;
        let along = stored.sense == Sense::Same;
        let tolerance = mm(stored.tolerance.as_ref());
        let mut widest = tolerance;
        // The tolerance of a vertex counts for how a loop goes on.
        let mut same = SAME_MM;
        let (mut loops, mut rooms) = (Vec::new(), Vec::new());
        for boundary in &stored.loops {
            let Loop::Coedges(coedges) = self.model.loop_(*boundary) else {
                continue;
            };
            let mut sides = Vec::with_capacity(coedges.len());
            let (mut edges, mut corners) = (tolerance, 0.0f64);
            for coedge in coedges {
                let own = self.model.coedge(*coedge);
                let edge = self.model.edge(own.edge);
                let Some((curve, range)) = self.edges[&own.edge] else {
                    return Ok(Err("an edge of it has no parameters"));
                };
                edges = edges.max(mm(edge.tolerance.as_ref()));
                for vertex in [edge.start, edge.end].into_iter().flatten() {
                    corners = corners.max(mm(self.model.vertex(vertex).tolerance.as_ref()));
                }
                let trace = match self.model.trace(*coedge) {
                    Some(trace) => Some(TraceForm::of(trace, range, dec)?),
                    None => None,
                };
                sides.push(Side {
                    curve,
                    range,
                    forward: own.sense == edge.sense,
                    trace,
                });
            }
            // An exact edge has no copy. A surface without a formula for its
            // feet has it drawn.
            let drawn = sides.iter().all(|side| side.trace.is_some());
            if !drawn && !matches!(surface, SurfaceForm::Round(..)) {
                let uses: Vec<LoopEdge<'_>> = sides
                    .iter()
                    .map(|side| LoopEdge {
                        curve: side.curve,
                        range: side.range,
                        forward: side.forward,
                    })
                    .collect();
                let copies = follow_loop(surface, [None; 2], &uses, along, dec)?;
                for (side, copy) in sides.iter_mut().zip(copies) {
                    side.trace = Some(TraceForm::of(&copy.trace, side.range, dec)?);
                }
            }
            loops.push(sides);
            widest = widest.max(edges);
            same = same.max(4.0 * corners);
            // Two faces may put an edge this far apart at most. The pair rule leaves
            // more than that between the two sides of a narrow face.
            rooms.push(SAME_MM.max(2.0 * edges.max(corners)));
        }
        let room = rooms
            .iter()
            .copied()
            .fold(SAME_MM.max(2.0 * tolerance), f64::max);
        Ok(
            Region::new(surface, along, loops, rooms, same, steps, dec)?.map(|region| Read64 {
                region,
                tolerance,
                widest,
                room,
            }),
        )
    }

    /// The volume and the area of a shell by the divergence theorem over its
    /// faces, and what the tolerances on them take up.
    fn shell(
        &self,
        shell: ShellId,
        dec: &mut Decider,
    ) -> Result<Option<(ShellMeasure, f64)>, Refusal> {
        let (mut volume, mut area, mut band) = (0.0, 0.0, 0.0);
        for face in &self.model.shell(shell).faces {
            let Some(read) = self.faces.get(face) else {
                return Ok(None);
            };
            let [v, a] = read.region.measure(self.centre, dec)?;
            volume += v;
            area += a;
            band += a.abs() * read.widest;
        }
        let measure = ShellMeasure {
            shell,
            volume,
            area,
        };
        Ok(Some((measure, band)))
    }

    fn shells(
        &self,
        lost: f64,
        faults: &mut Vec<TopologyFault>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let reach = self
            .points
            .values()
            .copied()
            .chain(self.edges.values().flatten().flat_map(|(curve, range)| {
                [range[0], 0.5 * (range[0] + range[1])].map(|t| curve.point(t))
            }))
            .map(|p| length(sub(p, self.centre)))
            .fold(0.0, f64::max);
        for lump in &self.model.body(self.body).lumps {
            for (place, shell) in self.model.lump(*lump).shells.iter().enumerate() {
                let Some((ShellMeasure { volume, area, .. }, band)) = self.shell(*shell, dec)?
                else {
                    continue;
                };
                let volume = if place == 0 { volume } else { -volume };
                // What the tolerances take up, and what the sums lose.
                let band = band.max(lost * reach.powi(3));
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
                            "shell {shell:?} encloses {volume} cubic mm within {area} square mm, and its tolerances take up {band}"
                        ),
                    });
                }
            }
        }
        Ok(())
    }

    /// Whether each tolerance holds what it speaks of.
    fn fit(&self, faults: &mut Vec<TopologyFault>, dec: &mut Decider) -> Result<(), Refusal> {
        let allowed = |tolerance: f64, lost: f64| SHORT * tolerance.max(SAME_MM) + lost;
        for (edge, span) in &self.edges {
            let stored = self.model.edge(*edge);
            let Some((curve, range)) = span else { continue };
            let ends = if stored.sense == Sense::Same {
                *range
            } else {
                [range[1], range[0]]
            };
            for (vertex, t) in [stored.start, stored.end].into_iter().zip(ends) {
                let Some(vertex) = vertex else { continue };
                let tolerance = mm(self.model.vertex(vertex).tolerance.as_ref());
                let p = self.points[&vertex];
                let gap = length(sub(curve.point(t), p));
                if gap.is_nan() || gap > allowed(tolerance, curve.rounding(p)) {
                    faults.push(TopologyFault {
                        code: "topology.end-apart",
                        detail: format!(
                            "an end of edge {edge:?} is {gap} mm from vertex {vertex:?}, whose tolerance is {tolerance} mm"
                        ),
                    });
                }
            }
            let tolerance = mm(stored.tolerance.as_ref());
            if let Some((gap, _)) = self.model.measured_edge_gap(*edge, FIT_PLACES, dec)? {
                let lost = 4.0 * curve.rounding(curve.point(range[0]));
                if gap.is_nan() || gap > allowed(tolerance, lost) {
                    faults.push(TopologyFault {
                        code: "topology.copy-apart",
                        detail: format!(
                            "edge {edge:?} is {gap} mm from its copy on a face, and its tolerance is {tolerance} mm"
                        ),
                    });
                }
            }
        }
        // A corner that is a loop of its own, such as the tip of a cone.
        for (face, read) in &self.faces {
            for boundary in &self.model.face(*face).loops {
                let Loop::Vertex(vertex) = self.model.loop_(*boundary) else {
                    continue;
                };
                let (p, surface) = (self.points[vertex], read.region.surface);
                let tolerance = mm(self.model.vertex(*vertex).tolerance.as_ref());
                dec.charge_work(1)?;
                let foot = surface.nearest(surface.limited(), p, None, time(dec));
                dec.check_deadline_if_set()?;
                let gap = foot.map_or(f64::INFINITY, |foot| foot.at.gap);
                if gap.is_nan() || gap > allowed(tolerance, surface.rounding(p)) {
                    faults.push(TopologyFault {
                        code: "topology.corner-apart",
                        detail: format!(
                            "vertex {vertex:?} is {gap} mm from face {face:?}, and its tolerance is {tolerance} mm"
                        ),
                    });
                }
            }
        }
        Ok(())
    }

    /// The pair rule over every two entities that share no topology, of which
    /// one has a tolerance. What brings two faces near is an edge or a vertex of
    /// one of them, or they meet inside both, and that is what is asked of them.
    ///
    /// Curves are cut into short pieces and faces into tiles, each with a box
    /// that holds it and its zone. Only pairs whose boxes meet are looked at.
    fn zones(
        &self,
        parts: &Parts<'_>,
        faces_apart: bool,
        faults: &mut Vec<TopologyFault>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let Parts {
            entities,
            pieces,
            tree,
            walls,
            of,
        } = parts;
        let mut near: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
        let mut looked = 0;
        tree.pairs(pieces, &mut looked, &mut |i, j| {
            let (a, b) = (pieces[i].of, pieces[j].of);
            if a == b {
                return;
            }
            let (one, two) = (&entities[a], &entities[b]);
            let faces = matches!((&one.what, &two.what), (What::Face(..), What::Face(..)));
            if faces && faces_apart {
                return;
            }
            if !faces && one.tolerance + two.tolerance <= 0.0 || one.touches(two) {
                return;
            }
            let reach = PAIR_ERROR_DIVISOR * (one.tolerance + two.tolerance);
            if pieces[i].clear(&pieces[j], reach) {
                return;
            }
            let (key, pair) = if a < b {
                ((a, b), (i, j))
            } else {
                ((b, a), (j, i))
            };
            near.entry(key).or_default().push(pair);
        });
        dec.charge_work(looked / STEPS_PER_UNIT + near.len() as u64)?;
        for ((a, b), pairs) in near {
            dec.check_deadline()?;
            let (one, two) = (&entities[a], &entities[b]);
            let reach = PAIR_ERROR_DIVISOR * (one.tolerance + two.tolerance);
            if let (Some(first), Some(second)) = (of[a], of[b]) {
                let mut looked = 0;
                let both = [&walls[first], &walls[second]];
                for (i, j) in pairs {
                    let tiles = [&pieces[i].shape, &pieces[j].shape];
                    let Some((gap, _)) = meeting(both, tiles, reach, &mut looked, dec)? else {
                        continue;
                    };
                    faults.push(TopologyFault {
                        code: "topology.faces-cross",
                        detail: format!(
                            "{} and {} share no topology and meet inside both, to {gap} mm",
                            one.name(),
                            two.name()
                        ),
                    });
                    break;
                }
                dec.charge_work(1 + looked / STEPS_PER_UNIT)?;
                continue;
            }
            let mut least: Option<(f64, f64)> = None;
            for (i, j) in pairs {
                dec.charge_work(1)?;
                let found = self.gap(one, &pieces[i], two, &pieces[j], reach, dec);
                dec.check_deadline_if_set()?;
                if let Some(found) = found
                    && least.is_none_or(|least| found.0 < least.0)
                {
                    least = Some(found);
                }
                if least.is_some_and(|(gap, _)| gap <= 0.0) {
                    break;
                }
            }
            let Some((gap, rounding)) = least else {
                continue;
            };
            if too_close(one.tolerance, two.tolerance, gap, rounding) {
                faults.push(TopologyFault {
                    code: "topology.zones-touch",
                    detail: format!(
                        "{} and {} share no topology and are {gap} mm apart, and their tolerances of {} and {} mm take up more than half of that",
                        one.name(), two.name(), one.tolerance, two.tolerance
                    ),
                });
            }
        }
        Ok(())
    }

    /// Draws lines through every face and asks that the solid is entered and left
    /// in turn along each: all of it, and the lump of the face alone, so that no
    /// hollow is one of another lump's.
    fn turns(
        &self,
        parts: &Parts<'_>,
        out: &mut ToleranceCheck,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let walls = &parts.walls;
        let lines = Lines::new(walls.iter().collect(), dec)?;
        let mut named: BTreeSet<FaceId> = BTreeSet::new();
        for (index, wall) in walls.iter().enumerate() {
            dec.check_deadline()?;
            let mut told = 0;
            let mut wrong = None;
            // Of all the body, and of the lump of the face alone.
            let first = |hits: &[Hit]| {
                first_wrong(walls, hits, None).or_else(|| first_wrong(walls, hits, Some(wall.lump)))
            };
            for line in lines.through(index) {
                let Some(hit) = first(&line.hits) else {
                    told += 1;
                    if told == LINES {
                        break;
                    }
                    continue;
                };
                // A line beside it has to say so too.
                let mut beside = lines.beside(&line).peekable();
                if beside.peek().is_some() && beside.all(|hits| first(&hits).is_some()) {
                    wrong = Some(hit);
                    break;
                }
            }
            lines.charge(dec)?;
            match wrong {
                Some(hit) => {
                    let face = walls[hit.face].face;
                    if named.insert(face) {
                        let twice = if walls[hit.face].out(&hit) {
                            "left"
                        } else {
                            "entered"
                        };
                        out.faults.push(TopologyFault {
                            code: "topology.out-of-turn",
                            detail: format!(
                                "a line through face {:?} has the solid {twice} twice running at face {face:?}",
                                wall.face
                            ),
                        });
                    }
                }
                None if told == 0 => {
                    out.unread
                        .push((wall.face, "no line through it says where the solid is"));
                }
                None => {}
            }
        }
        Ok(())
    }

    /// The faces that have a reading, by lump and shell.
    fn walls(&self) -> Vec<Wall<'_>> {
        let mut walls = Vec::with_capacity(self.faces.len());
        let mut shells = 0;
        for (lump, own) in self.model.body(self.body).lumps.iter().enumerate() {
            for shell in &self.model.lump(*own).shells {
                for face in &self.model.shell(*shell).faces {
                    if let Some(read) = self.faces.get(face) {
                        walls.push(Wall {
                            face: *face,
                            lump,
                            shell: shells,
                            region: &read.region,
                            room: read.room,
                        });
                    }
                }
                shells += 1;
            }
        }
        walls
    }

    /// Everything in pieces, with the faces as lines meet them.
    fn parts(&self, dec: &mut Decider) -> Result<Parts<'_>, Refusal> {
        let (entities, pieces) = self.pieces(0.0, dec)?;
        let walls = self.walls();
        let places: BTreeMap<FaceId, usize> = walls
            .iter()
            .enumerate()
            .map(|(place, wall)| (wall.face, place))
            .collect();
        let of = entities
            .iter()
            .map(|entity| match &entity.what {
                What::Face(face, _) => places.get(face).copied(),
                _ => None,
            })
            .collect();
        let tree = Tree::new(&pieces);
        Ok(Parts {
            entities,
            pieces,
            tree,
            walls,
            of,
        })
    }

    /// Every vertex, edge and face in pieces. The box of a piece is wider than it by the
    /// tolerance there, or by `least` where that is more.
    fn pieces(
        &self,
        least: f64,
        dec: &mut Decider,
    ) -> Result<(Vec<Entity<'_>>, Vec<Piece>), Refusal> {
        let mut entities = Vec::new();
        let mut pieces = Vec::new();
        for (vertex, p) in &self.points {
            let tolerance = mm(self.model.vertex(*vertex).tolerance.as_ref());
            pieces.push(Piece::new(
                entities.len(),
                Shape::Point(*p),
                tolerance.max(least),
            ));
            entities.push(Entity {
                what: What::Vertex(*vertex),
                tolerance,
                touch: Touch {
                    vertices: BTreeSet::from([*vertex]),
                    edges: BTreeSet::new(),
                },
            });
        }
        for (edge, span) in &self.edges {
            let Some((curve, range)) = span else { continue };
            let stored = self.model.edge(*edge);
            let tolerance = mm(stored.tolerance.as_ref());
            let before = pieces.len();
            for part in curve.breaks(*range).windows(2) {
                chords(curve, [part[0], part[1]], 0, &mut |shape| {
                    pieces.push(Piece::new(entities.len(), shape, tolerance.max(least)));
                });
            }
            dec.charge_work(1 + (pieces.len() - before) as u64 / 16)?;
            entities.push(Entity {
                what: What::Edge(*edge, curve),
                tolerance,
                touch: Touch {
                    vertices: [stored.start, stored.end].into_iter().flatten().collect(),
                    edges: BTreeSet::from([*edge]),
                },
            });
        }
        for (face, read) in &self.faces {
            let mut touch = Touch::default();
            for boundary in &self.model.face(*face).loops {
                match self.model.loop_(*boundary) {
                    Loop::Vertex(v) => {
                        touch.vertices.insert(*v);
                    }
                    Loop::Coedges(coedges) => {
                        for coedge in coedges {
                            let edge = self.model.coedge(*coedge).edge;
                            touch.edges.insert(edge);
                            let ends = self.model.edge(edge);
                            let ends = [ends.start, ends.end];
                            touch.vertices.extend(ends.into_iter().flatten());
                        }
                    }
                }
            }
            let surface = read.region.surface;
            let before = pieces.len();
            let [us, vs] = [0, 1].map(|i| surface.breaks(i, read.region.rect[i]));
            for u in us.windows(2) {
                for v in vs.windows(2) {
                    tiles(
                        &|uv| surface.point(uv),
                        [[u[0], u[1]], [v[0], v[1]]],
                        0,
                        &mut |shape| {
                            pieces.push(Piece::new(
                                entities.len(),
                                shape,
                                read.tolerance.max(least),
                            ));
                        },
                    );
                }
            }
            dec.charge_work(1 + (pieces.len() - before) as u64 / 4)?;
            entities.push(Entity {
                what: What::Face(*face, &read.region),
                tolerance: read.tolerance,
                touch,
            });
        }
        Ok((entities, pieces))
    }

    /// The least distance found between two pieces, and what binary64 loses in
    /// it. `None` where a foot lies outside its face: the face's own edges are
    /// then the nearer pair.
    fn gap(
        &self,
        a: &Entity<'_>,
        on_a: &Piece,
        b: &Entity<'_>,
        on_b: &Piece,
        reach: f64,
        dec: &Decider,
    ) -> Option<(f64, f64)> {
        match (&a.what, &on_a.shape, &b.what, &on_b.shape) {
            (_, Shape::Point(p), _, Shape::Point(q)) => {
                Some((length(sub(*p, *q)), 1e-15 * (length(*p) + length(*q))))
            }
            (_, Shape::Point(p), What::Edge(_, curve), Shape::Chord { t, .. }) => curve
                .nearest(*t, *p, time(dec))
                .map(|foot| (foot.gap, curve.rounding(*p))),
            (_, Shape::Point(p), What::Face(_, region), Shape::Tile { uv, .. }) => {
                let foot = region.surface.foot_from(middle(*uv), *p, time(dec))?;
                region
                    .holds(foot.uv)
                    .then(|| (foot.gap, region.surface.rounding(*p)))
            }
            (What::Edge(_, first), Shape::Chord { t, .. }, What::Edge(_, second), other) => {
                let Shape::Chord { t: range, .. } = other else {
                    return None;
                };
                let mut p = first.point(0.5 * (t[0] + t[1]));
                let mut gap = f64::INFINITY;
                // No point of the first piece is farther than this from its
                // middle, so its foot says how near the two can come.
                let half =
                    [first.point(t[0]), first.point(t[1])].map(|end| SHORT * length(sub(end, p)));
                let near = second.nearest(*range, p, time(dec))?.gap;
                if near - half[0].max(half[1]) > reach {
                    return None;
                }
                // From foot to foot until neither comes nearer.
                for turn in 0..64 {
                    let foot = if turn % 2 == 0 {
                        second.nearest(*range, p, time(dec))?
                    } else {
                        first.nearest(*t, p, time(dec))?
                    };
                    let gained = gap - foot.gap;
                    (gap, p) = (gap.min(foot.gap), foot.p);
                    if turn > 1 && gained <= 1e-3 * gap {
                        break;
                    }
                }
                Some((gap, first.rounding(p) + second.rounding(p)))
            }
            (What::Edge(_, curve), Shape::Chord { t, .. }, What::Face(_, region), tile) => {
                let Shape::Tile {
                    uv, frame, extent, ..
                } = tile
                else {
                    return None;
                };
                // A long piece is looked at only beside the tile.
                let Shape::Chord { ends, bow, .. } = &on_a.shape else {
                    return None;
                };
                let ends = ends.map(|end| seen(end, frame));
                let [from, to] = clipped(ends, extent, bow + reach)?;
                let wide = t[1] - t[0];
                let part = [t[0] + from * wide, t[0] + to * wide];
                through(curve, part, region, middle(*uv), reach, dec)
            }
            // The other way round: the lower entity comes first, and points
            // come before edges and edges before faces.
            _ => None,
        }
    }
}

/// How near a piece of an edge comes to a face inside the face's loops: where it
/// goes through, or where it is nearest.
fn through(
    curve: &CurveForm,
    [from, to]: [f64; 2],
    region: &Region<'_>,
    start: [f64; 2],
    reach: f64,
    dec: &Decider,
) -> Option<(f64, f64)> {
    let surface = region.surface;
    let mut seed = start;
    // The foot, and on which side of the surface the edge is there.
    let mut look = |t: f64| {
        let p = curve.point(t);
        let foot = surface.foot_from(seed, p, time(dec))?;
        seed = foot.uv;
        let side = dot(sub(p, foot.p), cross(foot.d[0], foot.d[1]));
        Some((foot, side, p))
    };
    let least: Cell<Option<f64>> = Cell::new(None);
    let mut lost: f64 = 0.0;
    let take = |uv: [f64; 2], gap: f64| {
        if region.holds(uv) {
            least.set(Some(least.get().map_or(gap, |least| least.min(gap))));
        }
    };
    const PLACES: usize = 4;
    let mut feet = Vec::with_capacity(PLACES + 1);
    for k in 0..=PLACES {
        let t = from + (to - from) * k as f64 / PLACES as f64;
        let (foot, side, p) = look(t)?;
        lost = lost.max(curve.rounding(p) + surface.rounding(p));
        take(foot.uv, foot.gap);
        feet.push((t, foot.gap, side, p));
    }
    for pair in feet.windows(2) {
        let [(low, one, side, a), (high, two, other, b)] = [pair[0], pair[1]];
        // The distance to the surface changes no faster than the edge goes, so
        // two feet say how near it can come between them.
        if 0.5 * (one + two - SHORT * length(sub(b, a))) > reach {
            continue;
        }
        if side * other < 0.0 {
            // Halving closes in on where it goes through.
            let (mut low, mut high) = (low, high);
            for _ in 0..60 {
                let half = 0.5 * (low + high);
                let (foot, here, _) = look(half)?;
                if here * side > 0.0 {
                    low = half;
                } else {
                    high = half;
                }
                if high - low <= 1e-15 * (low.abs() + high.abs()) || foot.gap <= lost {
                    break;
                }
            }
            let (foot, _, _) = look(0.5 * (low + high))?;
            take(foot.uv, foot.gap);
            continue;
        }
        // Where it only comes near: from foot to foot until neither comes nearer.
        let (mut t, mut gap) = if one < two { (low, one) } else { (high, two) };
        for _ in 0..32 {
            let (foot, _, _) = look(t)?;
            take(foot.uv, foot.gap);
            let back = curve.nearest([low, high], foot.p, time(dec))?;
            let gained = gap - back.gap;
            (t, gap) = (back.t, gap.min(back.gap));
            if gained <= 1e-3 * gap || gap <= 1e-3 * reach {
                break;
            }
        }
        let (foot, _, _) = look(t)?;
        take(foot.uv, foot.gap);
    }
    least.get().map(|gap| (gap, lost))
}

/// How far a place is outside the parameters of a surface, in millimetres as the
/// surface goes at its border. A surface has no point there, and gives the one on
/// its border instead.
fn outside(surface: &SurfaceForm, uv: [f64; 2]) -> f64 {
    let (periods, limits) = (surface.periods(), surface.limits());
    let away = [0, 1].map(|i| match (periods[i], limits[i]) {
        (None, Some([low, high])) => (low - uv[i]).max(uv[i] - high).max(0.0),
        _ => 0.0,
    });
    if away[0].max(away[1]) <= 0.0 {
        return 0.0;
    }
    let slopes = surface.jet(uv).d;
    away[0] * length(slopes[0]) + away[1] * length(slopes[1])
}

fn place_of(model: &Model, vertex: VertexId, dec: &mut Decider) -> Result<V, Refusal> {
    let p = model.geom().position(model.vertex(vertex).point);
    let read = |x: &Real| -> Result<f64, Refusal> {
        Ok(match x.rational_ref() {
            Some(x) => x.to_f64_nearest(),
            None => dec.enclose_at(x, 128)?.mid().to_f64_nearest(),
        })
    };
    Ok([read(&p.x)?, read(&p.y)?, read(&p.z)?])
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

/// A face with where it belongs.
pub(crate) struct Wall<'a> {
    pub face: FaceId,
    /// The places of its lump and its shell, each counted through the body.
    lump: usize,
    shell: usize,
    pub region: &'a Region<'a>,
    pub room: f64,
}

impl Wall<'_> {
    /// Whether the face looks on along a line that crosses it, as one does where a
    /// solid is left.
    fn out(&self, hit: &Hit) -> bool {
        hit.along == self.region.looks_along()
    }
}

impl Skin for &Wall<'_> {
    fn rect(&self) -> [[f64; 2]; 2] {
        self.region.rect
    }
    fn breaks(&self, axis: usize) -> Vec<f64> {
        self.region.surface.breaks(axis, self.region.rect[axis])
    }
    fn periods(&self) -> [Option<f64>; 2] {
        self.region.surface.periods()
    }
    fn jet(&self, uv: [f64; 2]) -> [V; 3] {
        let jet = self.region.surface.jet(uv);
        [jet.p, jet.d[0], jet.d[1]]
    }
    fn place(&self, uv: [f64; 2], _: f64) -> Option<bool> {
        self.region.place(uv)
    }
    fn spots(&self) -> Vec<[f64; 2]> {
        self.region.spots().to_vec()
    }
    fn room(&self) -> f64 {
        self.room
    }
    fn lost(&self, p: V) -> f64 {
        self.region.surface.rounding(p)
    }
    fn misses(&self, rect: [[f64; 2]; 2]) -> bool {
        self.region.misses(rect)
    }
}

/// The first crossing of a line that is not in turn: a solid is entered first, and
/// left before it is entered again. Of one lump alone, if one is given.
fn first_wrong(walls: &[Wall<'_>], hits: &[Hit], lump: Option<usize>) -> Option<Hit> {
    let mut inside = false;
    let mut last = None;
    let mut asked: Vec<Hit> = hits
        .iter()
        .filter(|hit| lump.is_none_or(|lump| walls[hit.face].lump == lump))
        .copied()
        .collect();
    for place in 0..asked.len() {
        // Where two faces lie on each other, one solid is left before the other is
        // entered.
        if inside
            && !walls[asked[place].face].out(&asked[place])
            && asked[place].twin
            && asked
                .get(place + 1)
                .is_some_and(|next| next.twin && next.at - asked[place].at <= walls[next.face].room)
        {
            asked.swap(place, place + 1);
        }
        let hit = asked[place];
        if walls[hit.face].out(&hit) != inside {
            return Some(hit);
        }
        inside = !inside;
        last = Some(hit);
    }
    last.filter(|_| inside)
}

/// A body in pieces, and its faces as lines meet them.
struct Parts<'b> {
    entities: Vec<Entity<'b>>,
    pieces: Vec<Piece>,
    tree: Tree,
    walls: Vec<Wall<'b>>,
    /// The wall of each entity that is a face.
    of: Vec<Option<usize>>,
}

/// What an entity shares with its neighbours.
#[derive(Default)]
struct Touch {
    vertices: BTreeSet<VertexId>,
    edges: BTreeSet<EdgeId>,
}

enum What<'a> {
    Vertex(VertexId),
    Edge(EdgeId, &'a CurveForm),
    Face(FaceId, &'a Region<'a>),
}

struct Entity<'a> {
    what: What<'a>,
    tolerance: f64,
    touch: Touch,
}

impl Entity<'_> {
    fn name(&self) -> String {
        match &self.what {
            What::Vertex(v) => format!("vertex {v:?}"),
            What::Edge(e, _) => format!("edge {e:?}"),
            What::Face(f, _) => format!("face {f:?}"),
        }
    }
    fn touches(&self, other: &Self) -> bool {
        !self.touch.vertices.is_disjoint(&other.touch.vertices)
            || !self.touch.edges.is_disjoint(&other.touch.edges)
    }
}
