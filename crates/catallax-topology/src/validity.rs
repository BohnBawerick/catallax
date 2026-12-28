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
//!   more than the sum of each face's area times the largest tolerance on it,
//!   and it is the right way out.
//!
//! The distances are searched and the volume is summed in binary64. Neither is a
//! proof, and nothing here closes a gap: one inside its tolerance is part of a
//! valid body (section 3.2 of the paper). What could not be read is said, and a
//! body with such a part has not passed.

use std::cell::Cell;
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Rational, Real, Refusal};
use catallax_shapes::binary64::vector::{V, along, cross, dot, length, sub, unit};
use catallax_shapes::binary64::{CurveForm, Round, SurfaceForm};

use crate::numerical::tolerance::{PAIR_ERROR_DIVISOR, PairVerdict, pair_verdict};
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
    /// [`Self::check`] comes first, and its faults are returned alone. A body
    /// with no tolerance has nothing more to answer. A body that passes, all of
    /// it, is recorded so ([`BodyCheck::Tolerances`]).
    pub fn check_tolerances(
        &mut self,
        body: BodyId,
        dec: &mut Decider,
    ) -> Result<ToleranceCheck, Refusal> {
        let mut out = ToleranceCheck {
            faults: self.check(body),
            unread: Vec::new(),
        };
        if out.faults.is_empty() && self.tolerant_entity(body).is_some() {
            let read = Read::new(self, body, 1, dec)?;
            out.unread = read.unread.clone();
            read.fit(&mut out.faults, dec)?;
            read.zones(&mut out.faults, dec)?;
            if self.body(body).kind == BodyKind::Solid {
                read.shells(&mut out.faults, dec)?;
            }
        }
        if out.passed() {
            self.record_check(body, BodyCheck::Tolerances);
        }
        Ok(out)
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

    /// How often shells of a body wind round points, for each pair asked: about
    /// one for a point inside a shell that looks out, about minus one inside one
    /// that looks in, and about zero outside. `None` for a shell with a face that
    /// has no reading. The number is summed, and close to a shell it is only
    /// near those.
    pub fn shells_wind(
        &self,
        body: BodyId,
        asked: &[(ShellId, [f64; 3])],
        dec: &mut Decider,
    ) -> Result<Vec<Option<f64>>, Refusal> {
        let read = Read::new(self, body, 2, dec)?;
        let mut out = Vec::with_capacity(asked.len());
        for (shell, about) in asked {
            let mut winds = Some(0.0);
            for face in &self.shell(*shell).faces {
                winds = match (winds, read.faces.get(face)) {
                    (Some(sum), Some(face)) => Some(sum + face.region.winds(*about, dec)?),
                    _ => None,
                };
            }
            out.push(winds);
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

/// A face as it is read: its region, and what it shares with others.
struct Read64<'a> {
    region: Region<'a>,
    tolerance: f64,
    /// The largest tolerance on it, with those of its edges.
    widest: f64,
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
        let mut loops = Vec::new();
        for boundary in &stored.loops {
            let Loop::Coedges(coedges) = self.model.loop_(*boundary) else {
                continue;
            };
            let mut sides = Vec::with_capacity(coedges.len());
            for coedge in coedges {
                let own = self.model.coedge(*coedge);
                let edge = self.model.edge(own.edge);
                let Some((curve, range)) = self.edges[&own.edge] else {
                    return Ok(Err("an edge of it has no parameters"));
                };
                widest = widest.max(mm(edge.tolerance.as_ref()));
                for vertex in [edge.start, edge.end].into_iter().flatten() {
                    same = same.max(4.0 * mm(self.model.vertex(vertex).tolerance.as_ref()));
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
        }
        Ok(
            Region::new(surface, along, &loops, same, steps, dec)?.map(|region| Read64 {
                region,
                tolerance,
                widest: widest.max(tolerance),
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

    fn shells(&self, faults: &mut Vec<TopologyFault>, dec: &mut Decider) -> Result<(), Refusal> {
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
                let band = band.max(1e-12 * reach.powi(3));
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
                if tolerance <= 0.0 {
                    continue;
                }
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
            if stored.tolerance.is_none() {
                continue;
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
        Ok(())
    }

    /// The pair rule over every two entities that share no topology, of which
    /// one has a tolerance. Two faces are not paired: what brings them near is
    /// an edge or a vertex of one of them, or they cross, which is asked only
    /// of a proof.
    ///
    /// Curves are cut into short pieces and faces into tiles, each with a box
    /// that holds it and its zone. Only pairs whose boxes meet are looked at.
    fn zones(&self, faults: &mut Vec<TopologyFault>, dec: &mut Decider) -> Result<(), Refusal> {
        let (entities, pieces) = self.pieces(dec)?;
        let mut near: BTreeMap<(usize, usize), Vec<(usize, usize)>> = BTreeMap::new();
        let mut looked = 0;
        let tree = Tree::new(&pieces);
        tree.pairs(&pieces, &mut looked, &mut |i, j| {
            let (a, b) = (pieces[i].of, pieces[j].of);
            if a == b {
                return;
            }
            let (one, two) = (&entities[a], &entities[b]);
            let faces = matches!((&one.what, &two.what), (What::Face(..), What::Face(..)));
            if faces || one.tolerance + two.tolerance <= 0.0 || one.touches(two) {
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
            let verdict = pair_verdict(one.tolerance, two.tolerance, gap, rounding);
            if matches!(verdict, PairVerdict::Error | PairVerdict::Unresolved) {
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

    fn pieces(&self, dec: &mut Decider) -> Result<(Vec<Entity<'_>>, Vec<Piece>), Refusal> {
        let mut entities = Vec::new();
        let mut pieces = Vec::new();
        for (vertex, p) in &self.points {
            let tolerance = mm(self.model.vertex(*vertex).tolerance.as_ref());
            pieces.push(Piece::new(entities.len(), Shape::Point(*p), tolerance));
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
                    pieces.push(Piece::new(entities.len(), shape, tolerance));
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
                    tiles(surface, [[u[0], u[1]], [v[0], v[1]]], 0, &mut |shape| {
                        pieces.push(Piece::new(entities.len(), shape, read.tolerance));
                    });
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

fn middle(uv: [[f64; 2]; 2]) -> [f64; 2] {
    uv.map(|[low, high]| 0.5 * (low + high))
}

/// The shares of a straight way between which it is in a box grown by `by`, with
/// a tenth more at each end. `None` where it passes the box by.
fn clipped([a, b]: [V; 2], bounds: &[[f64; 2]; 3], by: f64) -> Option<[f64; 2]> {
    let (mut from, mut to) = (0.0f64, 1.0f64);
    for axis in 0..3 {
        let way = b[axis] - a[axis];
        let [low, high] = [
            bounds[axis][0] - by - a[axis],
            bounds[axis][1] + by - a[axis],
        ];
        if way.abs() > 0.0 {
            let ends = [low / way, high / way];
            from = from.max(ends[0].min(ends[1]));
            to = to.min(ends[0].max(ends[1]));
        } else if low > 0.0 || high < 0.0 {
            return None;
        }
    }
    let more = 0.1 * (to - from);
    (from <= to).then(|| [(from - more).max(0.0), (to + more).min(1.0)])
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

/// A part of an entity small enough to be nearly straight or flat.
enum Shape {
    Point(V),
    /// The part of a curve between two parameters, its ends, and how far it
    /// leaves the straight way between them.
    Chord {
        t: [f64; 2],
        ends: [V; 2],
        bow: f64,
    },
    /// The part of a surface over a rectangle: its corners, how far it leaves the
    /// plane between them, and the box that holds it along its own directions.
    Tile {
        uv: [[f64; 2]; 2],
        corners: [V; 4],
        bow: f64,
        frame: [V; 3],
        extent: [[f64; 2]; 3],
    },
}

struct Piece {
    /// The entity it is a part of.
    of: usize,
    shape: Shape,
    /// The box that holds it and its zone.
    bounds: [[f64; 2]; 3],
}

impl Piece {
    fn new(of: usize, shape: Shape, tolerance: f64) -> Self {
        let (points, bow): (&[V], f64) = match &shape {
            Shape::Point(p) => (std::slice::from_ref(p), 0.0),
            Shape::Chord { ends, bow, .. } => (ends, *bow),
            Shape::Tile { corners, bow, .. } => (corners, *bow),
        };
        // Two zones that meet at the reach of a pair each hold their half.
        let by = bow + PAIR_ERROR_DIVISOR * tolerance;
        let bounds = std::array::from_fn(|axis| {
            let (low, high) = points
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), p| {
                    (low.min(p[axis]), high.max(p[axis]))
                });
            let slack = by + 1e-12 * (low.abs() + high.abs());
            [low - slack, high + slack]
        });
        Self { of, shape, bounds }
    }

    /// Whether two pieces are surely farther apart than `reach`.
    fn clear(&self, other: &Self, reach: f64) -> bool {
        match (&self.shape, &other.shape) {
            (
                Shape::Chord { ends, bow, .. },
                Shape::Chord {
                    ends: b, bow: c, ..
                },
            ) => between(*ends, *b) - bow - c > reach,
            (Shape::Point(p), Shape::Chord { ends, bow, .. })
            | (Shape::Chord { ends, bow, .. }, Shape::Point(p)) => {
                between([*p; 2], *ends) - bow > reach
            }
            (Shape::Point(p), Shape::Tile { frame, extent, .. })
            | (Shape::Tile { frame, extent, .. }, Shape::Point(p)) => {
                clipped([seen(*p, frame); 2], extent, reach).is_none()
            }
            (Shape::Chord { ends, bow, .. }, Shape::Tile { frame, extent, .. })
            | (Shape::Tile { frame, extent, .. }, Shape::Chord { ends, bow, .. }) => {
                clipped(ends.map(|end| seen(end, frame)), extent, bow + reach).is_none()
            }
            _ => false,
        }
    }
}

/// A point along three directions.
fn seen(p: V, frame: &[V; 3]) -> V {
    frame.map(|way| dot(p, way))
}

/// The distance of two straight lines between their ends.
fn between([a, b]: [V; 2], [c, d]: [V; 2]) -> f64 {
    let (u, v, w) = (sub(b, a), sub(d, c), sub(a, c));
    let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
    let (uw, vw) = (dot(u, w), dot(v, w));
    let size = uu * vv - uv * uv;
    let share = |x: f64| {
        if x.is_finite() {
            x.clamp(0.0, 1.0)
        } else {
            0.0
        }
    };
    let s = if size > 1e-12 * uu * vv {
        share((uv * vw - vv * uw) / size)
    } else {
        0.0
    };
    // Each held to its line, and then the other to that.
    let t = share((uv * s + vw) / vv);
    let s = share((uv * t - uw) / uu);
    let t = share((uv * s + vw) / vv);
    length(sub(along(a, u, s), along(c, v, t)))
}

/// Halvings of a smooth part at most, so that a sharp bend does not run on.
const HALVINGS: u32 = 5;

fn chords(curve: &CurveForm, [from, to]: [f64; 2], depth: u32, add: &mut impl FnMut(Shape)) {
    let ends = [curve.point(from), curve.point(to)];
    let half = 0.5 * (from + to);
    let bow = [0.25, 0.5, 0.75]
        .map(|s| between([curve.point(from + s * (to - from)); 2], ends))
        .into_iter()
        .fold(0.0, f64::max);
    if depth < HALVINGS && bow > 0.05 * length(sub(ends[1], ends[0])) {
        chords(curve, [from, half], depth + 1, add);
        chords(curve, [half, to], depth + 1, add);
        return;
    }
    add(Shape::Chord {
        t: [from, to],
        ends,
        bow: 2.0 * bow,
    });
}

fn tiles(surface: &SurfaceForm, uv: [[f64; 2]; 2], depth: u32, add: &mut impl FnMut(Shape)) {
    let [[u0, u1], [v0, v1]] = uv;
    let corners = [[u0, v0], [u1, v0], [u1, v1], [u0, v1]].map(|at| surface.point(at));
    let (u, v) = (0.5 * (u0 + u1), 0.5 * (v0 + v1));
    let middle = surface.point([u, v]);
    let sides = [
        ([u, v0], [0, 1]),
        ([u1, v], [1, 2]),
        ([u, v1], [2, 3]),
        ([u0, v], [3, 0]),
    ];
    let mean = |ends: &[usize]| -> V {
        std::array::from_fn(|k| {
            ends.iter().map(|i| corners[*i][k]).sum::<f64>() / ends.len() as f64
        })
    };
    // How far it bends each way, and how far it is twisted.
    let bends = sides.map(|(at, ends)| length(sub(surface.point(at), mean(&ends))));
    let twist = length(sub(middle, mean(&[0, 1, 2, 3])));
    let sizes = [
        length(sub(corners[1], corners[0])).max(length(sub(corners[2], corners[3]))),
        length(sub(corners[3], corners[0])).max(length(sub(corners[2], corners[1]))),
    ];
    let bow = bends.into_iter().fold(twist, f64::max);
    if depth < HALVINGS && bow > 0.05 * sizes[0].max(sizes[1]) {
        // Across the way it bends most.
        if bends[0].max(bends[2]) >= bends[1].max(bends[3]) {
            tiles(surface, [[u0, u], [v0, v1]], depth + 1, add);
            tiles(surface, [[u, u1], [v0, v1]], depth + 1, add);
        } else {
            tiles(surface, [[u0, u1], [v0, v]], depth + 1, add);
            tiles(surface, [[u0, u1], [v, v1]], depth + 1, add);
        }
        return;
    }
    let across = |a: V, b: V| unit(cross(a, b)).unwrap_or([0.0; 3]);
    let normal = across(sub(corners[2], corners[0]), sub(corners[3], corners[1]));
    // Along its longer side, square to that, and out of it. Where it has no
    // width any box will do.
    let long = if sizes[0] >= sizes[1] {
        sub(corners[1], corners[0])
    } else {
        sub(corners[3], corners[0])
    };
    let side = across(normal, long);
    let frame = if length(side) > 0.0 {
        [cross(side, normal), side, normal]
    } else {
        [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    };
    let points = corners
        .into_iter()
        .chain(sides.map(|(at, _)| surface.point(at)))
        .chain([middle]);
    let mut extent = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
    for p in points {
        for (own, x) in extent.iter_mut().zip(seen(p, &frame)) {
            *own = [own[0].min(x), own[1].max(x)];
        }
    }
    // Between nine places it may go a little farther.
    for own in &mut extent {
        let slack = 0.5 * bow + 1e-12 * (own[0].abs() + own[1].abs());
        *own = [own[0] - slack, own[1] + slack];
    }
    add(Shape::Tile {
        uv,
        corners,
        bow: 2.0 * bow,
        frame,
        extent,
    });
}

/// The pieces in a tree of boxes, halved along the longest side each time.
struct Tree {
    order: Vec<usize>,
    /// The box of each part of the order, with where it begins and ends. A part
    /// of more than a few is followed by its first half, and the place of its
    /// second is kept.
    nodes: Vec<([[f64; 2]; 3], usize, usize, usize)>,
}

const LEAF: usize = 8;

impl Tree {
    fn new(pieces: &[Piece]) -> Self {
        let mut out = Self {
            order: (0..pieces.len()).collect(),
            nodes: Vec::new(),
        };
        if !pieces.is_empty() {
            out.grow(pieces, 0, pieces.len());
        }
        out
    }

    fn grow(&mut self, pieces: &[Piece], from: usize, to: usize) {
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for i in &self.order[from..to] {
            for (own, other) in bounds.iter_mut().zip(&pieces[*i].bounds) {
                *own = [own[0].min(other[0]), own[1].max(other[1])];
            }
        }
        let node = self.nodes.len();
        self.nodes.push((bounds, from, to, 0));
        if to - from <= LEAF {
            return;
        }
        let axis = (0..3)
            .max_by(|&a, &b| {
                let wide = |i: usize| bounds[i][1] - bounds[i][0];
                wide(a).total_cmp(&wide(b))
            })
            .expect("three axes");
        let half = (from + to) / 2;
        let at = |i: &usize| pieces[*i].bounds[axis][0] + pieces[*i].bounds[axis][1];
        self.order[from..to]
            .select_nth_unstable_by(half - from, |a, b| at(a).total_cmp(&at(b)).then(a.cmp(b)));
        self.grow(pieces, from, half);
        self.nodes[node].3 = self.nodes.len();
        self.grow(pieces, half, to);
    }

    /// Every pair of pieces whose boxes meet, once.
    fn pairs(&self, pieces: &[Piece], looked: &mut u64, found: &mut impl FnMut(usize, usize)) {
        if self.nodes.is_empty() {
            return;
        }
        let meet = |a: &[[f64; 2]; 3], b: &[[f64; 2]; 3]| {
            (0..3).all(|i| a[i][0] <= b[i][1] && b[i][0] <= a[i][1])
        };
        let mut open = vec![(0, 0)];
        while let Some((a, b)) = open.pop() {
            *looked += 1;
            let (one, two) = (&self.nodes[a], &self.nodes[b]);
            if !meet(&one.0, &two.0) {
                continue;
            }
            match (one.3, two.3) {
                (0, 0) => {
                    for i in one.1..one.2 {
                        let from = if a == b { i + 1 } else { two.1 };
                        for j in from..two.2 {
                            let (i, j) = (self.order[i], self.order[j]);
                            *looked += 1;
                            if meet(&pieces[i].bounds, &pieces[j].bounds) {
                                found(i, j);
                            }
                        }
                    }
                }
                (second, _) if a == b => {
                    open.extend([(a + 1, a + 1), (a + 1, second), (second, second)]);
                }
                (0, second) => open.extend([(a, b + 1), (a, second)]),
                (second, 0) => open.extend([(a + 1, b), (second, b)]),
                (first, second) => {
                    open.extend([
                        (a + 1, b + 1),
                        (a + 1, second),
                        (first, b + 1),
                        (first, second),
                    ]);
                }
            }
        }
    }
}
