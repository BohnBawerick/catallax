//! The tolerances of a body of the model, by measurement.
//!
//! A maker of fitted shapes adds its body with the range of each edge and the
//! trace of each coedge, and gives no tolerance. The gap checker then reads
//! every edge that is not known to lie on its faces, and the body gets the
//! tolerances of rules T1, T3 and T4 (`tolerance.rs`).

use super::gap::{self, EdgeCopies, FaceCopyRef, GapSurface, Hints, Limits};
use super::tolerance::{BodyFrame, floor_minimum_mm};
use super::*;
use crate::transform::{Tolerances, toleranced_body};
use crate::{BodyEdit, BodyKind, CoedgeId, EdgeId, FaceId, Loop, Shells, TracePath};
use catallax_numbers::FactKind;
use catallax_shapes::GeomKey;

/// A body with its measured tolerances.
#[derive(Clone, Debug)]
pub struct MeasuredBody {
    /// The body. It is the one that was given where nothing needed a tolerance.
    pub body: BodyId,
    /// Its vertices, by those of the body that was given.
    pub vertices: BTreeMap<VertexId, VertexId>,
    /// Its edges, by those of the body that was given.
    pub edges: BTreeMap<EdgeId, EdgeId>,
    /// Its faces, by those of the body that was given.
    pub faces: BTreeMap<FaceId, FaceId>,
    /// The frame its least tolerance is taken from.
    pub frame: BodyFrame,
}

/// A body of a model within a stated tolerance, with what it was measured under.
#[derive(Clone, Debug)]
pub struct FittedBody {
    /// The model that holds it.
    pub model: Model,
    /// The body.
    pub body: BodyId,
    /// The largest tolerances it may have.
    pub options: NumericalOptions,
    /// Rule T1's floor in the frame of its vertices.
    pub floor_mm: Rational,
}

impl FittedBody {
    /// Measures a laid-out body ([`measured_body`]) with its faces in these shells.
    pub fn measured(
        edit: BodyEdit,
        kind: BodyKind,
        shells: &Shells,
        options: NumericalOptions,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let (mut model, body) = edit.finish(kind, shells)?;
        let cap = &options.tolerance_mm;
        let vertex_cap = options.vertex_tolerance_mm.as_ref().unwrap_or(cap);
        let out = measured_body(&mut model, body, cap, vertex_cap, dec)?;
        Ok(Self {
            model,
            body: out.body,
            options,
            floor_mm: out.frame.floor_mm(),
        })
    }

    /// The body as one that can be changed.
    pub fn edit(&self) -> Result<BodyEdit, Refusal> {
        BodyEdit::of(&self.model, self.body)
    }

    /// The largest tolerance of its vertices and edges, zero where all are exact.
    pub fn largest_mm(&self) -> Rational {
        let edges = self.model.edges_of_body(self.body).into_iter();
        let vertices = self.model.vertices_of_body(self.body).into_iter();
        edges
            .filter_map(|edge| self.model.edge(edge).tolerance.as_ref())
            .chain(vertices.filter_map(|vertex| self.model.vertex(vertex).tolerance.as_ref()))
            .map(|tolerance| tolerance.mm().clone())
            .max()
            .unwrap_or_else(Rational::zero)
    }
}

/// Measures a body and gives its vertices and edges their tolerances.
///
/// An edge is exact whose curve lies on the surface of each of its faces, where no
/// face has a copy of it that is off by more than the least floor. So is a vertex
/// known to lie on the curves of all its edges. Any other edge gets 1.1 times the
/// widest gap between its curve and its copies, and any other vertex 1.1 times its
/// distance to the farthest end that meets there, or the tolerance of an edge where
/// that is larger. None is under the floor of the body's frame. A tolerance that an
/// entity has already stays, except that a vertex is never tighter than its edges.
///
/// Refuses a gap over `edge_cap_mm`, a distance over `vertex_cap_mm`, an edge
/// that cannot be measured, and a body that its tolerances do not leave whole
/// ([`Model::check_tolerances`]).
pub fn measured_body(
    model: &mut Model,
    body: BodyId,
    edge_cap_mm: &Rational,
    vertex_cap_mm: &Rational,
    dec: &mut Decider,
) -> Result<MeasuredBody, Refusal> {
    let out = with_tolerances(model, body, [edge_cap_mm, vertex_cap_mm], dec)?;
    passed(model.check_tolerances(out.body, dec)?)?;
    Ok(out)
}

/// [`measured_body`] for a maker that has proved that no face of the body runs
/// into another. The model's check then searches no pair of faces for a place
/// where they cross, and applies every other rule.
pub fn measured_proved_body(
    model: &mut Model,
    body: BodyId,
    edge_cap_mm: &Rational,
    vertex_cap_mm: &Rational,
    dec: &mut Decider,
) -> Result<MeasuredBody, Refusal> {
    let out = with_tolerances(model, body, [edge_cap_mm, vertex_cap_mm], dec)?;
    passed(model.check_tolerances_faces_apart(out.body, dec)?)?;
    Ok(out)
}

/// [`measured_body`] for a bend or a twist of a sound solid, whose map is one
/// to one over it. The model's check draws no line through the body.
pub fn measured_carried_body(
    model: &mut Model,
    body: BodyId,
    edge_cap_mm: &Rational,
    vertex_cap_mm: &Rational,
    dec: &mut Decider,
) -> Result<MeasuredBody, Refusal> {
    let out = with_tolerances(model, body, [edge_cap_mm, vertex_cap_mm], dec)?;
    passed(model.check_tolerances_carried(out.body, dec)?)?;
    Ok(out)
}

/// Refuses what the model's check found. Zones that take up too much of the way
/// between two entities refuse by the name the pair rule has for it.
fn passed(check: crate::ToleranceCheck) -> Result<(), Refusal> {
    if let Some(fault) = check.faults.into_iter().next() {
        let code = match fault.code {
            "topology.zones-touch" => "numerical.tolerance-pair",
            code => code,
        };
        return Err(Refusal::new(code, fault.detail));
    }
    match check.unread.first() {
        Some((face, reason)) => Err(bad("unsupported", format!("face {face:?}: {reason}"))),
        None => Ok(()),
    }
}

/// The body with the tolerances of its vertices and edges.
fn with_tolerances(
    model: &mut Model,
    body: BodyId,
    caps: [&Rational; 2],
    dec: &mut Decider,
) -> Result<MeasuredBody, Refusal> {
    precision_allowed(dec)?;
    if let Some(fault) = crate::check::structure(model, body).into_iter().next() {
        return Err(Refusal::new(fault.code, fault.detail));
    }
    charts(model, body, dec)?;
    let (frame, found) = guarded(|| {
        let frame = BodyFrame::of_body(model, body, dec)?;
        let floor = frame.floor_mm();
        let found = tolerances(model, body, &floor, caps, dec)?;
        Ok((frame, found))
    })?;
    let out = if found.edges.is_empty() && found.vertices.is_empty() {
        MeasuredBody {
            body,
            vertices: same(model.vertices_of_body(body)),
            edges: same(model.edges_of_body(body)),
            faces: same(model.faces_of_body(body)),
            frame,
        }
    } else {
        let copy = toleranced_body(model, body, found);
        MeasuredBody {
            body: copy.body,
            vertices: copy.vertices,
            edges: copy.edges,
            faces: copy.faces,
            frame,
        }
    };
    Ok(out)
}

/// Refuses a face on a part of a spline surface whose copies of its edges, or whose
/// inside, leave that part: the surface goes on under other faces.
fn charts(model: &Model, body: BodyId, dec: &mut Decider) -> Result<(), Refusal> {
    const BITS: u32 = 64;
    const STEPS: i64 = 16;
    for face in model.faces_of_body(body) {
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
            model.geom().surface(model.face(face).surface)
        else {
            continue;
        };
        if atlas.covers_source() {
            continue;
        }
        let coedges = model.face(face).loops.iter().filter_map(|boundary| {
            let Loop::Coedges(coedges) = model.loop_(*boundary) else {
                return None;
            };
            Some(coedges.iter().copied())
        });
        let coedges: Vec<CoedgeId> = coedges.flatten().collect();
        // The cover of a rolled strip is proved between its rails only.
        let rolled = coedges.iter().any(|coedge| {
            let tag = model.trace(*coedge).map(|trace| &trace.tag);
            matches!(
                tag,
                Some(CopyTag::Derived {
                    rule: CopyRule::BlendRow,
                    ..
                })
            )
        });
        if rolled {
            atlas::check_sampled(atlas, dec)?;
        } else {
            atlas::check_filled(atlas, dec)?;
        }
        let charts = atlas.charts().iter().map(|chart| chart.patch().domain());
        let slack = Rational::from_ratio(1, 1 << 40).expect("a share");
        let bounds: [[Rational; 2]; 2] = std::array::from_fn(|axis| {
            let sides = charts.clone().map(|chart| &chart[axis]);
            let low = sides.clone().map(|side| &side[0]).min().expect("a chart");
            let high = sides.map(|side| &side[1]).max().expect("a chart");
            let slack = &(high - low) * &slack;
            [low - &slack, high + &slack]
        });
        let inside = |uv: &[Rational; 2]| {
            (0..2).all(|axis| bounds[axis][0] <= uv[axis] && uv[axis] <= bounds[axis][1])
        };
        for coedge in coedges {
            let edge = model.coedge(coedge).edge;
            let held = match model.trace(coedge).map(|trace| &trace.path) {
                Some(TracePath::Straight(ends)) => ends.iter().all(inside),
                Some(TracePath::Curve(copy)) => {
                    dec.charge_work(STEPS as u64)?;
                    let [low, high] = range(model, edge)?;
                    let mut held = true;
                    for step in 0..=STEPS {
                        let share = Rational::from_ratio(step, STEPS).expect("a share");
                        let at = low + &(&(high - low) * &share);
                        let [u, v, _] = copy.sample(&at, BITS, dec)?;
                        held &= inside(&[u.mid(), v.mid()]);
                    }
                    held
                }
                None => true,
            };
            if !held {
                return Err(bad(
                    "trim",
                    format!("the copy of edge {edge:?} leaves the charts of its face {face:?}"),
                ));
            }
        }
    }
    Ok(())
}

fn same<T: Copy + Ord>(all: Vec<T>) -> BTreeMap<T, T> {
    all.into_iter().map(|one| (one, one)).collect()
}

/// What the body's vertices and edges are to be given. An edge found to lie on
/// all its faces gets its facts here instead.
fn tolerances(
    model: &mut Model,
    body: BodyId,
    floor: &Rational,
    [edge_cap, vertex_cap]: [&Rational; 2],
    dec: &mut Decider,
) -> Result<Tolerances, Refusal> {
    let mut found = Tolerances::default();
    let mut ends: BTreeMap<VertexId, Rational> = BTreeMap::new();
    for (edge, uses) in uses(model, body) {
        dec.check_deadline()?;
        let own = model.edge(edge).tolerance.clone();
        let mut new = false;
        if own.is_none() {
            new = !on_all(model, edge, &uses);
            let curve = model.edge(edge).curve;
            let surfaces: Vec<_> = uses.iter().map(|(_, f)| model.face(*f).surface).collect();
            let geom = model.geom();
            let lies = !new
                || surfaces
                    .iter()
                    .all(|s| retighten::lies_on(geom.curve(curve), geom.surface(*s)));
            let traced = uses
                .iter()
                .any(|(coedge, _)| model.trace(*coedge).is_some());
            if !lies || traced {
                let (gap, places) = widest_gap(model, edge, &uses, edge_cap, dec)?;
                if !lies || gap > floor_minimum_mm() {
                    let tolerance = Tolerance::measured(gap.max(floor.clone()), places)?;
                    found.edges.insert(edge, tolerance);
                }
            }
            if lies && new {
                for surface in surfaces {
                    retighten::record(model, curve, surface);
                }
            }
        }
        let held = found.edges.get(&edge).or(own.as_ref());
        for (vertex, last) in vertex_ends(model, edge) {
            let known = model.vertex(vertex).tolerance.is_some();
            let mut least = held.map(|t| t.mm().clone());
            if (new || !known)
                && let Some(apart) = end_distance(model, edge, vertex, last, dec)?
            {
                if apart > *vertex_cap {
                    return Err(over("vertex", &vertex, &apart, vertex_cap));
                }
                least = least.max(Some(apart.max(floor.clone())));
            }
            if let Some(least) = least {
                let most = ends.entry(vertex).or_insert_with(Rational::zero);
                if least > *most {
                    *most = least;
                }
            }
        }
    }
    for (vertex, least) in ends {
        let own = &model.vertex(vertex).tolerance;
        if own.as_ref().is_none_or(|own| *own.mm() < least) {
            found.vertices.insert(vertex, Tolerance::proved(least)?);
        }
    }
    Ok(found)
}

/// One derived copy of a body as the gap checker reads it.
#[derive(Clone, Debug)]
pub struct TraceAudit {
    /// The face of the use.
    pub face: FaceId,
    /// Its edge.
    pub edge: EdgeId,
    /// The rule the trace's tag names.
    pub rule: CopyRule,
    /// The bound the tag states, in millimetres.
    pub bound_mm: Rational,
    /// The largest gap the checker found, in millimetres.
    pub measured_mm: Rational,
    /// The measurement error of that reading, in millimetres.
    pub error_mm: Rational,
}

impl TraceAudit {
    /// Whether the measured gap is inside the stated bound plus the
    /// measurement error. A copy that fails this carries a wrong tag.
    pub fn holds(&self) -> bool {
        self.measured_mm <= &self.bound_mm + &self.error_mm
    }
}

/// Runs the gap checker on every derived copy of a body, the copies that
/// [`measured_body`] takes at their word: one row each. The derived uses of an
/// edge share one work allowance.
pub fn audit_traces(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
) -> Result<Vec<TraceAudit>, Refusal> {
    let mut rows = Vec::new();
    for (edge, uses) in uses(model, body) {
        let curve = model.geom().curve(model.edge(edge).curve);
        let ends = range(model, edge)?.each_ref();
        let mut left = Limits::default();
        for (coedge, face) in uses {
            let surface = model.geom().surface(model.face(face).surface);
            let Some(CopyTag::Derived { rule, bound, .. }) =
                model.trace(coedge).map(|trace| &trace.tag)
            else {
                continue;
            };
            let copy = model_copy(model, coedge, surface).ok_or_else(|| {
                bad(
                    "trim",
                    format!("edge {edge:?} has no copy on face {face:?}"),
                )
            })?;
            let copies = EdgeCopies {
                curve,
                parameters: ends,
                surface: GapSurface::Kernel(surface),
                face_copy: copy,
            };
            let mut spent = 0;
            let found = gap::measure_counted(&copies, &Hints::default(), left, &mut spent, dec)?;
            left.work = left.work.saturating_sub(spent);
            rows.push(TraceAudit {
                face,
                edge,
                rule: *rule,
                bound_mm: bound.clone(),
                measured_mm: edge_gap::exact(found.raw_mm)?,
                error_mm: edge_gap::exact(found.error_mm)?,
            });
        }
    }
    Ok(rows)
}

/// Each edge of a body with its coedges there and their faces, in the body's
/// order.
pub(super) fn uses(model: &Model, body: BodyId) -> Vec<(EdgeId, Vec<(CoedgeId, FaceId)>)> {
    let mut of: BTreeMap<EdgeId, Vec<(CoedgeId, FaceId)>> = BTreeMap::new();
    for face in model.faces_of_body(body) {
        for boundary in &model.face(face).loops {
            if let Loop::Coedges(coedges) = model.loop_(*boundary) {
                for coedge in coedges {
                    let uses = of.entry(model.coedge(*coedge).edge).or_default();
                    uses.push((*coedge, face));
                }
            }
        }
    }
    let edges = model.edges_of_body(body).into_iter();
    edges
        .map(|edge| (edge, of.remove(&edge).unwrap_or_default()))
        .collect()
}

/// Whether the edge's curve is known to lie on the surfaces of all its faces.
pub(super) fn on_all(model: &Model, edge: EdgeId, uses: &[(CoedgeId, FaceId)]) -> bool {
    let curve = GeomKey::Curve(model.edge(edge).curve);
    uses.iter().all(|(_, face)| {
        let surface = GeomKey::Surface(model.face(*face).surface);
        let facts = model.geom().facts();
        facts.holds(FactKind::Incident, curve, surface)
    })
}

/// The copy of an edge on the surface of one of its faces: its trace there, or
/// on a plane without one its own foot. `None` without either.
pub(super) fn model_copy<'a>(
    model: &'a Model,
    coedge: CoedgeId,
    surface: &Surface,
) -> Option<FaceCopyRef<'a>> {
    match (model.trace(coedge).map(|trace| &trace.path), surface) {
        (Some(TracePath::Straight(uv)), _) => Some(FaceCopyRef::Linear(uv)),
        (Some(TracePath::Curve(copy)), _) => Some(FaceCopyRef::Native(copy)),
        (None, Surface::Plane(_)) => Some(FaceCopyRef::Projected),
        (None, _) => None,
    }
}

/// The vertices of an edge, each with whether it is at the high end of the
/// edge's range.
fn vertex_ends(model: &Model, edge: EdgeId) -> impl Iterator<Item = (VertexId, bool)> + use<> {
    let edge = model.edge(edge);
    let turned = edge.sense == Sense::Reversed;
    [(edge.start, turned), (edge.end, !turned)]
        .into_iter()
        .filter_map(|(vertex, last)| Some((vertex?, last)))
}

fn range(model: &Model, edge: EdgeId) -> Result<&[Rational; 2], Refusal> {
    let missing = || {
        bad(
            "trim",
            format!("edge {edge:?} does not say which part of its curve it is"),
        )
    };
    model.edge_range(edge).ok_or_else(missing)
}

fn over(what: &str, which: &dyn std::fmt::Debug, found: &Rational, cap: &Rational) -> Refusal {
    let (found, cap) = (found.to_f64_nearest(), cap.to_f64_nearest());
    Refusal::new(
        TOLERANCE_EXCEEDED,
        format!("{what} {which:?} needs a tolerance of {found} mm, over {cap} mm"),
    )
}

/// Rule T4 for the distance between a vertex and an end of an edge, or `None`
/// where the vertex is known to lie on the edge's curve.
fn end_distance(
    model: &Model,
    edge: EdgeId,
    vertex: VertexId,
    last: bool,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let curve = model.edge(edge).curve;
    let point = GeomKey::Point(model.vertex(vertex).point);
    let facts = model.geom().facts();
    if facts.holds(FactKind::Incident, point, GeomKey::Curve(curve)) {
        return Ok(None);
    }
    dec.charge_work(1)?;
    let at = &range(model, edge)?[usize::from(last)];
    let end = curve_at(model.geom().curve(curve), at, dec)?
        .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
    let apart = distance(&vertex_box(model, vertex, dec)?, &end);
    Ok(Some(edge_gap::margin() * apart))
}

/// The widest gap between an edge's curve and its copies with rule T4's margin,
/// and the number of places it was read at.
///
/// All its copies share one work allowance. The stated bound of a derived copy
/// is taken as it is. An edge has no trace on a plane, and is held against its
/// own foot there.
fn widest_gap(
    model: &Model,
    edge: EdgeId,
    uses: &[(CoedgeId, FaceId)],
    cap: &Rational,
    dec: &mut Decider,
) -> Result<(Rational, u32), Refusal> {
    let curve = model.geom().curve(model.edge(edge).curve);
    let ends = range(model, edge)?.each_ref();
    let mut left = Limits::default();
    let mut widest = Rational::zero();
    let mut places = 0u64;
    for (coedge, face) in uses {
        let surface = model.geom().surface(model.face(*face).surface);
        if let Some(CopyTag::Derived { bound, .. }) = model.trace(*coedge).map(|trace| &trace.tag) {
            if *bound < Rational::zero() {
                return Err(bad(
                    "definition",
                    format!("edge {edge:?} states a negative bound for a derived copy"),
                ));
            }
            widest = widest.max(bound.clone());
            continue;
        }
        let copy = model_copy(model, *coedge, surface).ok_or_else(|| {
            bad(
                "trim",
                format!("edge {edge:?} has no copy on face {face:?}"),
            )
        })?;
        let copies = EdgeCopies {
            curve,
            parameters: ends,
            surface: GapSurface::Kernel(surface),
            face_copy: copy,
        };
        let mut spent = 0;
        let found = gap::measure_counted(&copies, &Hints::default(), left, &mut spent, dec)?;
        left.work = left.work.saturating_sub(spent);
        if let Some(exit) = found.domain_exit {
            return Err(bad(
                "trim",
                format!(
                    "the copy of edge {edge:?} leaves the surface of face {face:?} at parameter {exit}"
                ),
            ));
        }
        let at = edge_gap::exact(found.parameter)?
            .max(ends[0].clone())
            .min(ends[1].clone());
        let stored = edge_gap::settled(&found, cap, || {
            edge_gap::upper_at(curve, surface, &copy, ends, &at, dec)
        })?;
        widest = widest.max(stored);
        places += found.evaluations;
    }
    if widest > *cap {
        return Err(over("edge", &edge, &widest, cap));
    }
    Ok((widest, u32::try_from(places).unwrap_or(u32::MAX)))
}
