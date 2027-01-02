//! Rounds and bevels edges of a binary64 solid.
//!
//! Each run of chosen edges gives a sheet of strips between their contact
//! curves ([`crate::round::sheet`]). The sheet and the body are cut along each other,
//! and the sheet takes the place of the part of the boundary that holds the
//! chosen edges ([`crate::cut::boolean::glue`]). A strip between planes, or about one
//! axis, is a plane, cylinder, cone or torus. Any other is a spline through
//! sections square to the edge.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeRef, EdgeSelection, FilletFit, OriginPattern, StepId, VertexName};

use crate::cut::boolean::{Glued, Kind, Stand, boolean, glue, touching};
use crate::geom::{Curve, Surface, V, along, cross, dist, dot, mul, norm, unit};
use crate::meet::apart::{Border, meeting};
use crate::round::roll::pieces;
use crate::round::sheet::{Ball, JOINT, Link, Made, Run, fan, sheet, unite};
use crate::round::strip::{Law, Ramp, Side, Supports, Wedge};
use crate::round::wedge::{Asked, Sharp};
use crate::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, refuse};

/// The sharpest corner that a run goes on over, in radians. OpenCASCADE carries
/// a strip on over the same.
const BEND: f64 = 0.1;

/// What replaces a chosen edge.
#[derive(Clone, Copy, Debug)]
pub enum Blend {
    /// A rolling ball's strip, by its radius.
    Round(f64),
    /// A flat between two setbacks. The first is on the face the reference
    /// names first.
    Bevel([f64; 2]),
    /// A strip with continuous curvature between a rolling ball's contacts: the
    /// ball's radius and the share of the recipe's tangent length (RECIPE.md
    /// section 4.5.3).
    Curvature {
        /// The rolling ball's radius.
        radius: f64,
        /// The share of the recipe's tangent length, above 0 and at most 5/4.
        fullness: f64,
    },
}

impl Blend {
    pub(crate) fn code(&self, round: &'static str, bevel: &'static str) -> &'static str {
        match self {
            Self::Round(_) | Self::Curvature { .. } => round,
            Self::Bevel(_) => bevel,
        }
    }
    /// The radius of the ball that finds the strip's contacts, where one does.
    pub(crate) fn ball(&self) -> Option<f64> {
        match self {
            Self::Round(radius) | Self::Curvature { radius, .. } => Some(*radius),
            Self::Bevel(_) => None,
        }
    }
    pub(crate) fn reach(&self) -> f64 {
        match self {
            Self::Round(r) | Self::Curvature { radius: r, .. } => *r,
            Self::Bevel([a, b]) => a.max(*b),
        }
    }
    /// A share of the same.
    pub(crate) fn sized(&self, share: f64) -> Self {
        match self {
            Self::Round(r) => Self::Round(share * r),
            Self::Bevel(far) => Self::Bevel(far.map(|x| share * x)),
            Self::Curvature { radius, fullness } => Self::Curvature {
                radius: share * radius,
                fullness: *fullness,
            },
        }
    }
    pub(crate) fn end(&self, detail: impl Into<String>) -> Refusal {
        refuse(
            self.code("fillet.tolerant-end", "chamfer.tolerant-end"),
            detail,
        )
    }
    /// Whether a refusal says that the strips of a run could not be made or do
    /// not meet.
    pub(crate) fn misses(&self, refusal: &Refusal) -> bool {
        [
            self.code("fillet.tolerant-end", "chamfer.tolerant-end"),
            self.code("fillet.radius-too-large", "chamfer.tolerant-clearance"),
            self.code("fillet.tolerant-support", "chamfer.tolerant-support"),
        ]
        .contains(&refusal.code)
    }
    pub(crate) fn large(&self, detail: impl Into<String>) -> Refusal {
        refuse(
            self.code("fillet.radius-too-large", "chamfer.tolerant-clearance"),
            detail,
        )
    }
}

/// A radius law as a step gives it: the edge, the faces at the end it starts
/// at, and the radii at that end and the other.
pub struct RadiusAsk {
    /// The edge.
    pub edge: EdgeRef,
    /// The faces that name the end the law starts at.
    pub from: VertexName,
    /// The radius there, then at the other end.
    pub radii: [f64; 2],
}

/// What a round has beside its size.
pub enum Extra<'a> {
    /// A round or bevel of its size and nothing more.
    Plain,
    /// A round with a corner of the shape named.
    Corner(Corner),
    /// A round whose radius follows a law along its edges.
    Laws(&'a [RadiusAsk]),
}

/// The laws of a step, each on its edge of the body.
fn laws(source: &Solid, asks: &[RadiusAsk]) -> Result<Vec<Arc<Law>>, Refusal> {
    let mut out = Vec::new();
    // Each law's edge, and the radius at each of its vertices.
    let mut edges = BTreeSet::new();
    let mut at: BTreeMap<usize, f64> = BTreeMap::new();
    for ask in asks {
        let named = EdgeSelection::Refs(vec![ask.edge.clone()]);
        let [(e, _)] = select(source, &named, &Blend::Round(1.0), false)?[..] else {
            return Err(refuse(
                "fillet.ambiguous-edge",
                "each radius law must resolve to one input edge",
            ));
        };
        let edge = &source.edges()[e];
        let [a, b] = edge.ends;
        if a == b {
            return Err(refuse(
                "fillet.unsupported-variable-contact",
                "an endpoint law needs an open edge with two endpoints",
            ));
        }
        let names = |v: usize| {
            let here: Vec<_> = source
                .faces()
                .iter()
                .filter(|face| {
                    let uses = face.loops.iter().flatten();
                    uses.flat_map(|u| source.edges()[u.edge].ends)
                        .any(|w| w == v)
                })
                .flat_map(|face| face.origins.iter())
                .collect();
            ask.from.faces().iter().all(|face| here.contains(&face))
        };
        let forward = match (names(a), names(b)) {
            (true, false) => true,
            (false, true) => false,
            _ => {
                return Err(refuse(
                    "fillet.invalid-law-endpoint",
                    "from must name exactly one endpoint of its selected edge",
                ));
            }
        };
        let [start, end] = ask.radii;
        if !(start >= 0.0 && end >= 0.0 && start.max(end) > 0.0 && (start + end).is_finite()) {
            return Err(refuse(
                "fillet.non-positive-radius",
                "a radius law is not negative anywhere and not zero at both ends",
            ));
        }
        if !edges.insert(e) {
            return Err(refuse(
                "fillet.conflicting-radius-laws",
                "two radius laws resolve to the same input edge",
            ));
        }
        let ends = if forward { [a, b] } else { [b, a] };
        for (v, radius) in ends.into_iter().zip(ask.radii) {
            if (*at.entry(v).or_insert(radius) - radius).abs() > 1e-9 {
                return Err(refuse(
                    "fillet.incompatible-radius-laws",
                    "the laws give two radii at one junction",
                ));
            }
        }
        let curve = Arc::clone(&edge.curve);
        out.push(Arc::new(Law::new(curve, edge.range, forward, ask.radii)));
    }
    Ok(out)
}

/// The laws of a step with the ones of the edges that a chosen edge runs on
/// into tangentially, which the strip takes too, as the ordinary round does:
/// each keeps the radius that the strip comes to it with, and one between two
/// chosen edges goes from the one radius to the other. An edge that the strip
/// comes to with no radius is left as it is.
fn carried_on(source: &Solid, chosen: &mut Vec<Chosen>, mut laws: Vec<Arc<Law>>) -> Vec<Arc<Law>> {
    if laws.is_empty() {
        return laws;
    }
    let law_of = |laws: &[Arc<Law>], e: usize| {
        let edge = &source.edges()[e];
        let p = edge.curve.point(edge.middle());
        laws.iter()
            .find(|law| law.through(p, edge.tol.max(1e-6)))
            .cloned()
    };
    // The radius at each vertex that a strip comes to.
    let mut at: BTreeMap<usize, f64> = BTreeMap::new();
    let mut bare = Vec::new();
    for &(e, _) in chosen.iter() {
        match law_of(&laws, e) {
            Some(law) => {
                for v in source.edges()[e].ends {
                    at.insert(v, law.radius(source.vertices()[v].p));
                }
            }
            None => bare.push(e),
        }
    }
    let mut none = BTreeSet::new();
    while let Some(k) = bare
        .iter()
        .position(|e| source.edges()[*e].ends.iter().any(|v| at.contains_key(v)))
    {
        let e = bare.remove(k);
        let edge = &source.edges()[e];
        let [a, b] = edge.ends.map(|v| at.get(&v).copied());
        let radii = [a.or(b).unwrap_or(0.0), b.or(a).unwrap_or(0.0)];
        // Law::radius is never quite nothing.
        if radii[0].max(radii[1]) < 1e-6 {
            none.insert(e);
        } else {
            laws.push(Arc::new(Law::new(
                Arc::clone(&edge.curve),
                edge.range,
                true,
                radii,
            )));
        }
        for (v, radius) in edge.ends.into_iter().zip(radii) {
            at.entry(v).or_insert(radius);
        }
    }
    chosen.retain(|(e, _)| !none.contains(e));
    laws
}

/// A round's curvature-continuous corner: how far along each edge from the
/// corner's vertex the rounds pass into its section, one and a half radii when
/// absent, and what to do on an edge too short for that.
#[derive(Clone, Copy, Debug)]
pub struct Corner {
    /// The setback in millimetres.
    pub setback: Option<f64>,
    /// How a setback that overruns an edge is shortened.
    pub fit: Option<FilletFit>,
}

/// The corners where three chosen edges end between three planes square to each
/// other, as what each edge's round runs into (RECIPE.md section 4.5.3).
fn ramps(
    read: &Read<'_>,
    chosen: &[Chosen],
    radius: f64,
    corner: Corner,
) -> Result<BTreeMap<usize, Vec<Ramp>>, Refusal> {
    let solid = read.solid;
    let unsupported = |why: &str| refuse("fillet.unsupported-corner", why);
    let mut ends: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &(e, _) in chosen {
        let [a, b] = solid.edges()[e].ends;
        if a != b {
            ends.entry(a).or_default().push(e);
            ends.entry(b).or_default().push(e);
        }
    }
    let mut patched = BTreeSet::new();
    for (&v, edges) in &ends {
        if edges.len() < 3 {
            continue;
        }
        if edges.len() > 3 {
            return Err(unsupported(
                "more than three chosen edges end at one vertex: a curvature-continuous corner \
                 closes three",
            ));
        }
        let faces: BTreeSet<usize> = edges
            .iter()
            .flat_map(|e| read.users[*e].iter().map(|(face, _)| *face))
            .collect();
        let p = solid.vertices()[v].p;
        let normals: Vec<V> = faces
            .iter()
            .filter(|face| matches!(*solid.faces()[**face].surface, Surface::Plane(_)))
            .map(|face| outward(&solid.faces()[*face], p))
            .collect();
        let square = |i: usize| dot(normals[i], normals[(i + 1) % 3]).abs() <= 1e-9;
        if faces.len() != 3 || normals.len() != 3 || !(0..3).all(square) {
            return Err(unsupported(
                "a curvature-continuous corner patch needs three planes square to each other",
            ));
        }
        patched.insert(v);
    }
    let mut out: BTreeMap<usize, Vec<Ramp>> = BTreeMap::new();
    if patched.is_empty() {
        return Ok(out);
    }
    let setback = corner.setback.unwrap_or(1.5 * radius);
    if setback.is_nan() || setback <= radius {
        return Err(refuse(
            "fillet.setback-too-short",
            format!(
                "the setback must be more than the radius ({radius} mm): the corner's ball touches \
                 the faces {radius} mm from it along each edge, and the rounds need room past that \
                 to pass into the corner's section"
            ),
        ));
    }
    let mut shortest = setback;
    for &(e, _) in chosen {
        let [a, b] = solid.edges()[e].ends;
        let at = [a, b].map(|v| patched.contains(&v));
        if a == b || !(at[0] || at[1]) {
            continue;
        }
        let length = dist(solid.vertices()[a].p, solid.vertices()[b].p);
        let share = if at[0] && at[1] { 0.5 } else { 1.0 };
        let mut reach = setback;
        // An edge of just the length asked is long enough.
        if length * share < setback * (1.0 - 1e-9) {
            reach = length * share;
            if corner.fit.is_none() || reach <= radius {
                return Err(refuse(
                    "fillet.setback-too-long",
                    format!(
                        "the setback ({setback} mm) from its corner does not fit an edge \
                         {length:.6} mm long"
                    ),
                ));
            }
            shortest = shortest.min(reach);
        }
        for (k, v) in [a, b].into_iter().enumerate() {
            if at[k] {
                let vertex = solid.vertices()[v].p;
                out.entry(e).or_default().push(Ramp {
                    vertex,
                    setback: reach,
                });
            }
        }
    }
    if corner.fit == Some(FilletFit::Reduce) {
        for ramp in out.values_mut().flatten() {
            ramp.setback = shortest;
        }
    }
    Ok(out)
}

/// An edge to blend, with the face that takes the first setback.
type Chosen = (usize, usize);

/// Each edge's two uses: the face and the direction there.
fn users(solid: &Solid) -> Vec<Vec<(usize, bool)>> {
    let mut out = vec![Vec::new(); solid.edges().len()];
    for (i, face) in solid.faces().iter().enumerate() {
        for u in face.loops.iter().flatten() {
            out[u.edge].push((i, u.forward));
        }
    }
    out
}

fn outward(face: &Face, p: V) -> V {
    let n = face.surface.foot(p, None).normal;
    if face.same { n } else { mul(n, -1.0) }
}

/// Whether the two faces of an edge go on into each other without a crease.
fn smooth(solid: &Solid, faces: [usize; 2], edge: usize) -> bool {
    let e = &solid.edges()[edge];
    e.curve.samples(e.range).into_iter().all(|t| {
        let p = e.curve.point(t);
        let [a, b] = faces.map(|f| outward(&solid.faces()[f], p));
        dot(a, b) > 0.0 && norm(cross(a, b)) < 2e-3
    })
}

/// The edges a selection names.
fn select(
    solid: &Solid,
    selection: &EdgeSelection,
    blend: &Blend,
    ordered: bool,
) -> Result<Vec<Chosen>, Refusal> {
    let users = users(solid);
    let matches = |face: usize, pattern: &OriginPattern| {
        solid.faces()[face]
            .origins
            .iter()
            .any(|o| pattern.matches(o))
    };
    let mut chosen: Vec<Chosen> = Vec::new();
    let real: Vec<(usize, [usize; 2])> = users
        .iter()
        .enumerate()
        .filter_map(|(i, u)| match u[..] {
            [(a, _), (b, _)] if a != b => Some((i, [a, b])),
            _ => None,
        })
        .collect();
    match selection {
        EdgeSelection::All => {
            for (edge, faces) in real {
                if !smooth(solid, faces, edge) {
                    chosen.push((edge, faces[0]));
                }
            }
        }
        EdgeSelection::Refs(references) => {
            for reference in references {
                let mut found = Vec::new();
                for (edge, [a, b]) in &real {
                    let [p, q] = &reference.between;
                    let forward = matches(*a, p) && matches(*b, q);
                    let backward = matches(*b, p) && matches(*a, q);
                    if !forward && !backward {
                        continue;
                    }
                    let ends = solid.edges()[*edge].ends;
                    let touches = reference.touching.iter().all(|pattern| {
                        solid.faces().iter().enumerate().any(|(i, face)| {
                            matches(i, pattern)
                                && face.loops.iter().flatten().any(|u| {
                                    u.edge != *edge
                                        && solid.edges()[u.edge]
                                            .ends
                                            .iter()
                                            .any(|v| ends.contains(v))
                                })
                        })
                    });
                    if touches {
                        found.push((*edge, if forward { *a } else { *b }, forward && backward));
                    }
                }
                if found.is_empty() {
                    return Err(refuse(
                        blend.code("fillet.lost-edge", "chamfer.lost-edge"),
                        format!("no edge matches {reference:?}"),
                    ));
                }
                if let Some(near) = &reference.near
                    && found.len() > 1
                {
                    let p = near.0.each_ref().map(|x| x.value().to_f64_nearest());
                    let gap = |edge: usize| {
                        let e = &solid.edges()[edge];
                        let chords = crate::solid::Chords::of(e, 1e-3);
                        dist(chords.near_point(e, p), p)
                    };
                    found.sort_by(|a, b| gap(a.0).total_cmp(&gap(b.0)));
                    if gap(found[1].0) - gap(found[0].0) < 1e-9 {
                        return Err(refuse(
                            "recipe.ambiguous-reference",
                            "the near point is as near to two edges",
                        ));
                    }
                    found.truncate(1);
                }
                for (edge, first, both) in found {
                    if both && ordered {
                        return Err(refuse(
                            "chamfer.ambiguous-order",
                            "an edge matches its two-distance reference both ways",
                        ));
                    }
                    match chosen.iter().find(|(e, _)| *e == edge) {
                        // One edge has one bevel. Two references that give it
                        // the two distances the other way round ask for two,
                        // whichever is read first.
                        Some((_, other)) if ordered && *other != first => {
                            return Err(refuse(
                                "chamfer.conflicting-distances",
                                "overlapping references assign different setbacks to an input face",
                            ));
                        }
                        Some(_) => {}
                        None => chosen.push((edge, first)),
                    }
                }
            }
        }
    }
    if chosen.is_empty() {
        return Err(refuse(
            blend.code("fillet.tolerant-selection", "chamfer.tolerant-selection"),
            "the selection contains no edge",
        ));
    }
    Ok(chosen)
}

/// Adds the sharp edges that go on from a chosen one without a corner of more
/// than [`BEND`].
///
/// A run takes its two setbacks the same way round along all of it. Where it
/// comes to an edge that is chosen already, `ordered` asks that the edge has
/// them the way the run would give them: one that has them the other way
/// round is two bevels asked of one run, and the run would otherwise be cut
/// by whichever reference is read first.
fn run_on(solid: &Solid, chosen: &mut Vec<Chosen>, ordered: bool) -> Result<(), Refusal> {
    let users = users(solid);
    let mut at: Vec<Vec<usize>> = vec![Vec::new(); solid.vertices().len()];
    for (i, e) in solid.edges().iter().enumerate() {
        if users[i].len() == 2 {
            at[e.ends[0]].push(i);
            if e.ends[1] != e.ends[0] {
                at[e.ends[1]].push(i);
            }
        }
    }
    let leaving = |edge: usize, v: usize| {
        let e = &solid.edges()[edge];
        let k = usize::from(e.ends[0] != v);
        let t = e.curve.tangent(e.range[k]);
        t.map(|t| if k == 0 { t } else { mul(t, -1.0) })
    };
    let mut i = 0;
    while i < chosen.len() {
        let (edge, first) = chosen[i];
        i += 1;
        let ends = solid.edges()[edge].ends;
        if ends[0] == ends[1] {
            continue;
        }
        let own = [users[edge][0].0, users[edge][1].0];
        for v in ends {
            let Some(out) = leaving(edge, v) else {
                continue;
            };
            for &next in &at[v] {
                let has = chosen.iter().find(|(e, _)| *e == next).map(|(_, f)| *f);
                if has.is_some() && !ordered {
                    continue;
                }
                let [(a, _), (b, _)] = users[next][..] else {
                    continue;
                };
                if a == b || smooth(solid, [a, b], next) {
                    continue;
                }
                let Some(on) = leaving(next, v) else { continue };
                if dot(out, on) > -libm::cos(BEND) {
                    continue;
                }
                // The face on the first setback's side goes on, or its
                // smooth neighbour does.
                let p = solid.vertices()[v].p;
                let n = outward(&solid.faces()[first], p);
                let facing = |f: usize| dot(outward(&solid.faces()[f], p), n);
                let same = if own.contains(&a) && !own.contains(&b) {
                    if a == first { a } else { b }
                } else if own.contains(&b) && !own.contains(&a) {
                    if b == first { b } else { a }
                } else if facing(a) > facing(b) {
                    a
                } else {
                    b
                };
                match has {
                    Some(other) if other != same => {
                        return Err(refuse(
                            "chamfer.conflicting-distances",
                            format!(
                                "two references give one run of edges its two distances the other way round, near ({:.4}, {:.4}, {:.4})",
                                p[0], p[1], p[2]
                            ),
                        ));
                    }
                    Some(_) => {}
                    None => chosen.push((next, same)),
                }
            }
        }
    }
    Ok(())
}

/// A chosen edge as it is found again in a body that has changed: its curve, the
/// stretch of it, and the two faces it lies between, the one that takes the
/// first setback first.
///
/// An edge of the changed body is the chosen one where it lies on an equal
/// curve over part of the same stretch, between the same two faces. The
/// body's edges are rewritten between the choice and the search: a strip cuts
/// an edge short, and the pieces of a cut edge are joined to one that keeps
/// the first piece's curve and spans both stretches ([`Solid::join_edges`]).
/// Neither the curve's address nor the place of the edge's middle survives
/// that; the points of the curve do.
///
/// The points alone are not one edge. Where a second lump stands along the
/// chosen edge, a plug on a bore's rim or a block along a top edge, its edge
/// has the same points. The faces tell the two apart: a face is its surface
/// and the side of it the body is on, and no two edges of a body lie on one
/// stretch between the same two, since the material behind them would be the
/// same wedge twice.
#[derive(Clone)]
struct Want {
    curve: Arc<Curve>,
    range: [f64; 2],
    faces: [Looking; 2],
}

/// A face as an edge beside it knows it: its surface, and whether it looks
/// the surface's own way.
type Looking = (Arc<Surface>, bool);

impl Want {
    fn of(solid: &Solid, users: &[Vec<(usize, bool)>], (edge, first): Chosen) -> Self {
        let e = &solid.edges()[edge];
        let other = users[edge].iter().map(|(face, _)| *face);
        let other = other
            .into_iter()
            .find(|face| *face != first)
            .unwrap_or(first);
        let looking = |face: usize| {
            let f = &solid.faces()[face];
            (Arc::clone(&f.surface), f.same)
        };
        Self {
            curve: Arc::clone(&e.curve),
            range: e.range,
            faces: [looking(first), looking(other)],
        }
    }
    /// Whether an edge lies on part of the stretch.
    fn shares(&self, e: &Edge) -> bool {
        if !Arc::ptr_eq(&e.curve, &self.curve) && *e.curve != *self.curve {
            return false;
        }
        let [low, high] = self.range;
        let least = 1e-9 * (1.0 + (high - low));
        let over = |by: f64| high.min(e.range[1] + by) - low.max(e.range[0] + by) > least;
        match self.curve.period() {
            // The same stretch of a closed curve may be named a turn on.
            Some(turn) => {
                let by = ((0.5 * (low + high) - e.middle()) / turn).round() * turn;
                [by - turn, by, by + turn].into_iter().any(over)
            }
            None => over(0.0),
        }
    }
    /// The edges that are left of it.
    fn edges(&self, solid: &Solid, users: &[Vec<(usize, bool)>]) -> Vec<Chosen> {
        let mut out = Vec::new();
        for (i, e) in solid.edges().iter().enumerate() {
            if !self.shares(e) {
                continue;
            }
            let [(a, _), (b, _)] = users[i][..] else {
                continue;
            };
            let is = |face: usize, (surface, same): &Looking| {
                let f = &solid.faces()[face];
                f.same == *same && (Arc::ptr_eq(&f.surface, surface) || *f.surface == **surface)
            };
            let [first, other] = &self.faces;
            if is(a, first) && is(b, other) {
                out.push((i, a));
            } else if is(b, first) && is(a, other) {
                out.push((i, b));
            }
        }
        out
    }
}

/// The chosen edges as runs. Two that meet at a corner of their own go on from
/// one to the other. At a corner of more, each ends by itself.
fn runs(read: &Read<'_>, supports: &Supports<'_>, chosen: &[Chosen], blend: Blend) -> Vec<Run> {
    let solid = read.solid;
    let at = |v: usize| -> Vec<usize> {
        let here = |(e, _): &&Chosen| solid.edges()[*e].ends.contains(&v);
        chosen.iter().filter(here).map(|(e, _)| *e).collect()
    };
    let sign = |edge: usize| {
        let [(a, _), (b, _)] = read.users[edge][..] else {
            return 0.0;
        };
        Side::new(supports, edge, [a, b], blend).map_or(0.0, |side| side.ball)
    };
    let last = |link: &Link| solid.edges()[link.edge].ends[usize::from(link.forward)];
    // An edge as the link after one, if a run can go on to it.
    let onto = |link: &Link, next: usize| -> Option<Link> {
        let v = last(link);
        if next == link.edge || sign(next) * sign(link.edge) <= 0.0 {
            return None;
        }
        // Round the corner on each side, at most one edge lies between.
        let side = |i: usize| -> Option<usize> {
            let (edges, faces) = fan(read, link.edge, link.faces[i], v, &|_, edge| edge == next)?;
            (edges.len() < 2).then(|| faces.last().copied().unwrap_or(link.faces[i]))
        };
        let faces = [side(0)?, side(1)?];
        let own: Vec<usize> = read.users[next].iter().map(|(f, _)| *f).collect();
        if faces[0] == faces[1] || !faces.iter().all(|f| own.contains(f)) {
            return None;
        }
        // The setback of each side goes on with it.
        if let Blend::Bevel([x, y]) = blend
            && x.total_cmp(&y).is_ne()
        {
            let first = |edge: usize| chosen.iter().find(|(e, _)| *e == edge).map(|(_, f)| *f);
            if first(link.edge) != Some(link.faces[0]) || first(next) != Some(faces[0]) {
                return None;
            }
        }
        Some(Link {
            edge: next,
            faces,
            forward: solid.edges()[next].ends[0] == v,
        })
    };
    // The link after one, if a run goes on.
    let after = |link: &Link| -> Option<Link> {
        let [a, b] = at(last(link))[..] else {
            return None;
        };
        onto(link, if a == link.edge { b } else { a })
    };
    let turned = |link: &Link| Link {
        forward: !link.forward,
        ..*link
    };
    let mut done: BTreeSet<usize> = BTreeSet::new();
    let mut out = Vec::new();
    for (edge, first) in chosen {
        if done.contains(edge) {
            continue;
        }
        let [(a, _), (b, _)] = read.users[*edge][..] else {
            continue;
        };
        let start = Link {
            edge: *edge,
            faces: if a == *first { [a, b] } else { [b, a] },
            forward: true,
        };
        let ends = solid.edges()[*edge].ends;
        let mut links = vec![start];
        let mut closed = ends[0] == ends[1];
        if !closed {
            while let Some(next) = after(&links[links.len() - 1]) {
                if next.edge == *edge {
                    closed = true;
                    break;
                }
                if done.contains(&next.edge) || links.iter().any(|l| l.edge == next.edge) {
                    break;
                }
                links.push(next);
            }
            if !closed {
                while let Some(last) = after(&turned(&links[0])) {
                    if done.contains(&last.edge) || links.iter().any(|l| l.edge == last.edge) {
                        break;
                    }
                    links.insert(0, turned(&last));
                }
            }
        }
        // A run that comes back to a corner of more edges closes there, or its
        // last edge goes by itself: two ends of one run must not meet.
        if !closed && links.len() > 1 && last(&links[links.len() - 1]) == last(&turned(&links[0])) {
            closed = onto(&links[links.len() - 1], links[0].edge).is_some();
            if !closed {
                links.pop();
            }
        }
        done.extend(links.iter().map(|link| link.edge));
        out.push(Run { links, closed });
    }
    out
}

/// Edges that wait for others. Where one edge of a corner is hollow and the
/// others stand out, or the other way round, it goes first, and what is left of
/// the others runs on round it.
fn waiting(
    read: &Read<'_>,
    supports: &Supports<'_>,
    chosen: &[Chosen],
    blend: Blend,
) -> BTreeSet<usize> {
    let mut at: Vec<[Vec<usize>; 2]> = vec![Default::default(); read.solid.vertices().len()];
    for (edge, _) in chosen {
        let [(a, _), (b, _)] = read.users[*edge][..] else {
            continue;
        };
        let Some(side) = Side::new(supports, *edge, [a, b], blend) else {
            continue;
        };
        for v in read.solid.edges()[*edge].ends {
            at[v][usize::from(side.ball > 0.0)].push(*edge);
        }
    }
    let mut out = BTreeSet::new();
    for [out_edges, hollow] in &at {
        if !out_edges.is_empty() && !hollow.is_empty() {
            let few = hollow.len() <= out_edges.len();
            out.extend(if few { out_edges } else { hollow });
        }
    }
    out
}

/// Refuses strips of continuous curvature that meet at a corner. Their mitre
/// is not the shape the recipe defines there.
fn meets(solid: &Solid, chosen: &[Chosen]) -> Result<(), Refusal> {
    // The ways out of each vertex along the chosen edges.
    let mut ways: BTreeMap<usize, Vec<V>> = BTreeMap::new();
    for &(edge, _) in chosen {
        let e = &solid.edges()[edge];
        for (k, sense) in [1.0, -1.0].into_iter().enumerate() {
            let (_, d) = e.curve.at(e.range[k]);
            if let Some(way) = unit(d) {
                ways.entry(e.ends[k]).or_default().push(mul(way, sense));
            }
        }
    }
    let goes_on = |ways: &[V]| match ways {
        [_] => true,
        [a, b] => dot(*a, mul(*b, -1.0)) > BEND.cos(),
        _ => false,
    };
    // Three at a corner close on the recipe's patch, which [`balls`] asks
    // for.
    if ways.values().all(|ways| goes_on(ways) || ways.len() == 3) {
        return Ok(());
    }
    Err(refuse(
        "fillet.unsupported-corner",
        "variable and curvature-continuous rounds that meet at a corner need a junction \
         construction",
    ))
}

/// Replaces the chosen edges of a body of [`whole_edges`]. Also gives what is
/// asked of the result.
pub fn blend(
    source: &Solid,
    selection: &EdgeSelection,
    kind: Blend,
    extra: Extra<'_>,
    ordered: bool,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(Solid, Asked), Refusal> {
    if !(kind.reach() > 0.0 && kind.reach().is_finite()) {
        return Err(refuse(
            kind.code(
                "fillet.non-positive-radius",
                "chamfer.non-positive-distance",
            ),
            "the size must be positive",
        ));
    }
    let shells = source.shells();
    let lumps = crate::lumps::lumps(source, &shells, dec)?;
    let (corner, laws) = match extra {
        Extra::Plain => (None, Vec::new()),
        Extra::Corner(corner) => (Some(corner), Vec::new()),
        Extra::Laws(asks) => (None, laws(source, asks)?),
    };
    let mut chosen = select(source, selection, &kind, ordered)?;
    run_on(source, &mut chosen, ordered)?;
    let laws = carried_on(source, &mut chosen, laws);
    let without_law = |&(e, _): &Chosen| {
        let edge = &source.edges()[e];
        let p = edge.curve.point(edge.middle());
        !laws.iter().any(|law| law.through(p, edge.tol.max(1e-6)))
    };
    if !laws.is_empty() && chosen.iter().any(without_law) {
        return Err(refuse(
            "fillet.unsupported-variable-contact",
            "the edge continues tangentially into an edge it is not blended with, so no face cuts \
             its strip off there",
        ));
    }
    if matches!(kind, Blend::Curvature { .. }) || !laws.is_empty() {
        meets(source, &chosen)?;
    }
    let uses = users(source);
    let wants: Vec<Want> = chosen.iter().map(|c| Want::of(source, &uses, *c)).collect();
    let mut found = vec![false; wants.len()];
    // Where the result may touch itself: where the body did, and where a
    // strip comes to lie against a face it does not end on.
    let mut near: Vec<Vec<V>> = source.touches.iter().map(|p| vec![*p]).collect();
    let mut whole = Solid::default();
    let mut asked = Asked::default();
    for (outer, voids) in lumps {
        let faces = std::iter::once(outer)
            .chain(voids)
            .flat_map(|shell| shells[shell].iter())
            .map(|face| source.faces()[*face].clone())
            .collect();
        let mut lump = Solid::of(source.vertices().to_vec(), source.edges().to_vec(), faces);
        lump.compact();
        lump.join_edges();
        lump.compact();
        let seen = Seen {
            found: &mut found,
            near: &mut near,
            asked: &mut asked,
        };
        let shape = (corner, laws.as_slice());
        whole.append(&replace(
            lump, &wants, seen, kind, shape, ordered, step, dec,
        )?);
    }
    // A chosen edge that no lump has was replaced by nothing.
    if let Some(k) = found.iter().position(|found| !found) {
        let p = wants[k]
            .curve
            .point(0.5 * (wants[k].range[0] + wants[k].range[1]));
        return Err(refuse(
            kind.code("fillet.lost-edge", "chamfer.lost-edge"),
            format!(
                "the chosen edge near ({:.4}, {:.4}, {:.4}) was not found in the body again",
                p[0], p[1], p[2]
            ),
        ));
    }
    touching(&mut whole, near, dec)?;
    if !laws.is_empty() {
        asked_radii(source, &whole, &laws, step, dec)?;
    }
    Ok((whole, asked))
}

/// Holds each strip of a radius law to its law before the result goes out. A
/// ball of the asked radius is set on the two faces of the edge at places
/// along it, without what the strips were made from, and the middle of its arc
/// must lie on a face that the step made.
fn asked_radii(
    source: &Solid,
    made: &Solid,
    laws: &[Arc<Law>],
    step: &StepId,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let read = Read::new(source, dec)?;
    let off = 1e-3_f64.max(10.0 * source.tolerance());
    let new: Vec<_> = made
        .faces()
        .iter()
        .filter(|face| face.origins.iter().any(|origin| origin.step == *step))
        .collect();
    for (e, edge) in source.edges().iter().enumerate() {
        let (middle, within) = (edge.curve.point(edge.middle()), edge.tol.max(1e-6));
        let Some(law) = laws.iter().find(|law| law.through(middle, within)) else {
            continue;
        };
        let [(a, _), (b, _)] = read.users[e][..] else {
            continue;
        };
        for share in [0.25, 0.5, 0.75] {
            let t = edge.range[0] + share * (edge.range[1] - edge.range[0]);
            let radius = law.radius(edge.curve.point(t));
            // Beside an end where the radius is nothing there is no arc to hold.
            if radius < 10.0 * off {
                continue;
            }
            dec.charge_work(400 + 50 * new.len() as u64)?;
            let blend = Blend::Round(radius);
            let supports = Supports::new(&read, &blend);
            let Some(section) =
                Side::new(&supports, e, [a, b], blend).and_then(|side| side.section(t))
            else {
                continue;
            };
            let on_it = new.iter().any(|face| {
                let uv = face.surface.foot(section.m, None).uv;
                dist(face.surface.point(uv), section.m) <= off
            });
            if !on_it {
                let p = edge.curve.point(t);
                return Err(refuse(
                    "fillet.tolerant-support",
                    format!(
                        "the strip built does not have the asked radius of {radius:.3} mm near \
                         ({:.4}, {:.4}, {:.4})",
                        p[0], p[1], p[2]
                    ),
                ));
            }
        }
    }
    Ok(())
}

/// The body with the pieces of each cut edge joined to one edge. Edges are
/// chosen on this body, and it is the one the strips are put into: an edge
/// chosen as a piece and then joined would not be the chosen one any more.
pub fn whole_edges(source: &Solid) -> Solid {
    let mut joined = source.clone();
    joined.join_edges();
    joined.compact();
    joined
}

/// What the lumps of a body tell of it as their edges are replaced: which of
/// the chosen edges were found, where a strip came to lie against a face it
/// does not end on, and what is asked of the result.
struct Seen<'a> {
    found: &'a mut [bool],
    near: &'a mut Vec<Vec<V>>,
    asked: &'a mut Asked,
}

/// Replaces the chosen edges of one lump.
#[allow(clippy::too_many_arguments)]
fn replace(
    mut lump: Solid,
    wants: &[Want],
    Seen { found, near, asked }: Seen<'_>,
    kind: Blend,
    (corner, laws): (Option<Corner>, &[Arc<Law>]),
    ordered: bool,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let loose = lump.tolerance();
    let mut wants = wants.to_vec();
    let mut strips = false;
    let mut carried = Vec::new();
    // What stands where a strip took a face away. Its walls are carried on
    // once every strip is in, to whatever strip is under it then.
    let mut feet: Vec<Stand> = Vec::new();
    for pass in 0..8 {
        let users = users(&lump);
        let mut chosen: Vec<Chosen> = Vec::new();
        for (k, want) in wants.iter().enumerate() {
            for edge in want.edges(&lump, &users) {
                if pass == 0 {
                    found[k] = true;
                }
                if chosen.iter().all(|(e, _)| *e != edge.0) {
                    chosen.push(edge);
                }
            }
        }
        if chosen.is_empty() {
            if strips {
                lump = carry(lump, &feet, kind, dec)?;
                join_walls(&mut lump, &carried);
                check(&lump, step, &kind, dec)?;
            }
            return Ok(lump);
        }
        if strips {
            run_on(&lump, &mut chosen, ordered)?;
        }
        wants = chosen.iter().map(|c| Want::of(&lump, &users, *c)).collect();
        let again = std::mem::replace(&mut strips, true);
        let before = lump.clone();
        let read = Read::new(&before, dec)?;
        // No pass may leave an edge that it was to replace. What may change
        // is said by the edges of the body as it was.
        let places = chosen.iter().flat_map(|(edge, _)| Sharp::of(&read, *edge));
        asked.sharp.extend(places);
        let mut supports = Supports::new(&read, &kind);
        supports.laws = laws.to_vec();
        if let (Blend::Round(radius), Some(corner)) = (kind, corner) {
            supports.ramps = ramps(&read, &chosen, radius, corner)?;
        }
        if !again {
            let wedges = wedges_of(&read, &supports, &chosen, kind, dec)?;
            asked.wedges.extend(wedges);
        }
        let wait = waiting(&read, &supports, &chosen, kind);
        if chosen.iter().any(|(e, _)| !wait.contains(e)) {
            chosen.retain(|(e, _)| !wait.contains(e));
        }
        let runs = runs(&read, &supports, &chosen, kind);
        let balls = balls(&read, &supports, &chosen, kind, step);
        if matches!(kind, Blend::Curvature { .. }) || corner.is_some() {
            let three = |v: usize| {
                let here = chosen
                    .iter()
                    .filter(|(e, _)| read.solid.edges()[*e].ends.contains(&v));
                here.count() == 3
            };
            // Without its patch a corner would be left as a mitre.
            if (0..read.solid.vertices().len())
                .filter(|v| three(*v))
                .count()
                != balls.len()
            {
                return Err(refuse(
                    "fillet.unsupported-corner",
                    "a corner of three rounds with continuous curvature needs three planes square \
                     to each other, all convex or all concave",
                ));
            }
        }
        for run in &runs {
            dec.charge_work(200 * run.links.len() as u64)?;
            let Made { sheet, walls } = sheet(&supports, run, kind, step, dec)?;
            let made = match glue(&lump, &sheet, dec)? {
                Glued::Done(solid, made, stands, touch) => {
                    lump = *solid;
                    feet.extend(stands);
                    near.extend(touch);
                    made
                }
                Glued::Short(p) => {
                    return Err(kind.large(format!(
                        "the strip runs into the body near ({:.4}, {:.4}, {:.4})",
                        p[0], p[1], p[2]
                    )));
                }
                Glued::Crossed(p) => {
                    return Err(kind.large(format!(
                        "the strip runs into a face beside it near ({:.4}, {:.4}, {:.4})",
                        p[0], p[1], p[2]
                    )));
                }
                Glued::Wide => {
                    return Err(kind.large("the strip is wider than both faces of its edge"));
                }
                Glued::Lost => {
                    return Err(kind.large("other strips take the whole of a chosen edge"));
                }
            };
            // A piece of a wall is part of the wall.
            let mut pieces: Vec<usize> = made
                .iter()
                .filter(|(_, face)| walls.contains(face))
                .map(|(face, _)| *face)
                .collect();
            pieces.sort_unstable();
            for piece in pieces.into_iter().rev() {
                if let Some(wall) = wall_of(&lump, piece) {
                    unite(&mut lump, piece, wall);
                }
            }
            lump.join_edges();
            lump.compact();
        }
        for ball in &balls {
            let made = ball
                .sheet(&lump, kind)
                .map(|sheet| glue(&lump, &sheet, dec));
            let Some(Glued::Done(solid, _, stands, touch)) = made.transpose()? else {
                return Err(kind.end("the strips at a corner do not close round their ball"));
            };
            lump = *solid;
            feet.extend(stands);
            near.extend(touch);
        }
        carried.extend(supports.carried());
        // Strips of one run may miss each other by a joint, and a loose part
        // stays as loose as it was. A wider gap is a mistake here.
        let widest = lump.tolerance();
        if widest > 4.0 * loose + 1.1 * JOINT {
            return Err(kind.end(format!(
                "an edge of the result leaves its face by {widest:.1e} mm"
            )));
        }
    }
    Err(kind.end("part of a chosen edge is left"))
}

/// Carries the walls of what stands on a face on to the strip that took the
/// face away from under it.
///
/// The body is closed under each foot by a piece of the face. A column from
/// that piece towards the strip, between the walls carried on, is joined to
/// the body where the strip took material away, and cut out of it where the
/// strip added some. The Boolean finds where the walls meet the strips, however
/// many strips and corners lie under the foot. The walls go on straight: every
/// wall of the foot keeps its surface when it is moved along one direction.
/// Walls that do not, such as a cone's, refuse.
fn carry(
    mut lump: Solid,
    feet: &[Stand],
    kind: Blend,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    for foot in feet {
        let p = foot.curve.point(foot.at);
        let refusal = |why: String| {
            kind.large(format!(
                "what stands on a face near ({:.4}, {:.4}, {:.4}) is closer to the edge than \
                 the strip is wide, and {why}",
                p[0], p[1], p[2]
            ))
        };
        let column = column(&lump, foot, kind.reach(), dec)?.map_err(|why| refusal(why.into()))?;
        let how = if foot.adds {
            Kind::Subtract
        } else {
            Kind::Unite
        };
        let mut made = boolean(&lump, &column.solid, how, dec).map_err(|r| {
            refusal(format!(
                "its walls could not be carried on to the strip: {}",
                r.detail
            ))
        })?;
        if under(&made, foot).is_some() {
            return Err(refusal(
                "its walls could not be carried on to the strip".into(),
            ));
        }
        // A piece of a wall between its foot and the strip is part of the wall.
        let side = |solid: &Solid, face: usize| -> Option<f64> {
            let uses = solid.faces()[face].loops.iter().flatten();
            let ends = uses.flat_map(|u| solid.edges()[u.edge].ends);
            let off = ends.map(|v| column.beyond(solid.vertices()[v].p));
            off.reduce(|a, b| if a.abs() > b.abs() { a } else { b })
        };
        let find = |solid: &Solid| {
            (0..solid.faces().len()).find_map(|piece| {
                let own = &solid.faces()[piece];
                let [short, long] = column
                    .walls
                    .iter()
                    .find(|[_, long]| Arc::ptr_eq(long, &own.surface))?;
                if side(solid, piece)? < 1e-6 {
                    return None;
                }
                let edges: BTreeSet<usize> = own.loops.iter().flatten().map(|u| u.edge).collect();
                let wall = (0..solid.faces().len()).find(|j| {
                    let face = &solid.faces()[*j];
                    *j != piece
                        && face.same == own.same
                        && [short, long].iter().any(|s| Arc::ptr_eq(s, &face.surface))
                        && face.loops.iter().flatten().any(|u| edges.contains(&u.edge))
                        && side(solid, *j).is_some_and(|off| off < -1e-6)
                })?;
                Some((piece, wall, Arc::clone(long)))
            })
        };
        while let Some((piece, wall, long)) = find(&made) {
            made.faces_mut()[wall].surface = long;
            unite(&mut made, piece, wall);
        }
        made.join_edges();
        made.compact();
        lump = made;
    }
    Ok(lump)
}

/// The piece of a face that closes the body under a foot.
fn under(solid: &Solid, foot: &Stand) -> Option<usize> {
    solid.faces().iter().position(|face| {
        Arc::ptr_eq(&face.surface, &foot.surface)
            && face.loops.iter().flatten().any(|u| {
                let e = &solid.edges()[u.edge];
                Arc::ptr_eq(&e.curve, &foot.curve) && (e.range[0]..=e.range[1]).contains(&foot.at)
            })
    })
}

/// A column from the piece of a face under a foot towards the strip.
struct Column {
    solid: Solid,
    /// The surface of each wall of the foot, and the same carried on.
    walls: Vec<[Arc<Surface>; 2]>,
    /// The surface of the face the foot is on, and the side of it the column
    /// is on.
    floor: Arc<Surface>,
    way: f64,
}

impl Column {
    /// How far a point is from the foot's face on the column's side of it.
    fn beyond(&self, p: V) -> f64 {
        self.way * self.floor.foot(p, None).signed
    }
}

/// The column under a foot: the piece of the face moved along the one
/// direction that all the walls of the foot go on in, as far as the body's
/// boundary next along it and a little more. Where there is none, it says why.
fn column(
    lump: &Solid,
    foot: &Stand,
    reach: f64,
    dec: &mut Decider,
) -> Result<Result<Column, &'static str>, Refusal> {
    const LOST: &str = "a later strip changed the face under it";
    let Some(disc) = under(lump, foot) else {
        return Ok(Err(LOST));
    };
    let face = &lump.faces()[disc];
    let [row] = &face.loops[..] else {
        return Ok(Err(LOST));
    };
    let read = Read::new(lump, dec)?;
    // Each border of the piece with its wall, and points along it.
    let mut walls: Vec<usize> = Vec::new();
    let mut points: Vec<Vec<V>> = Vec::new();
    for u in row {
        let [(a, _), (b, _)] = read.users[u.edge][..] else {
            return Ok(Err(LOST));
        };
        if a == b || row.iter().filter(|w| w.edge == u.edge).count() > 1 {
            return Ok(Err(LOST));
        }
        walls.push(if a == disc { b } else { a });
        let e = &lump.edges()[u.edge];
        let at = |k: i32| e.range[0] + (e.range[1] - e.range[0]) * (f64::from(k) + 0.5) / 16.0;
        points.push((0..16).map(|k| e.curve.point(at(k))).collect());
    }
    let start = points[0][0];
    let out = outward(face, start);
    // Towards the strip: out of the piece where the strip took material away.
    let base = if foot.adds { mul(out, -1.0) } else { out };
    let mut ways = vec![base];
    for wall in &walls {
        ways.extend(lump.faces()[*wall].surface.axis().map(|(_, axis)| axis));
    }
    for u in row {
        let v = lump.run(*u)[0];
        for wall in &walls {
            for w in lump.faces()[*wall].loops.iter().flatten() {
                let e = &lump.edges()[w.edge];
                if row.iter().any(|own| own.edge == w.edge) || !e.ends.contains(&v) {
                    continue;
                }
                let k = usize::from(e.ends[0] != v);
                ways.extend(e.curve.tangent(e.range[k]));
            }
        }
    }
    let after = 1e-6 * (1.0 + reach);
    // The walls carried on, where each keeps its surface along a way so far.
    let straight = |way: V, far: f64| -> Option<Vec<Arc<Surface>>> {
        let long: Vec<Arc<Surface>> = walls
            .iter()
            .map(|wall| match &*lump.faces()[*wall].surface {
                Surface::Patch(patch) => Arc::new(Surface::Patch(patch.carried_on(2.0 * far))),
                _ => Arc::clone(&lump.faces()[*wall].surface),
            })
            .collect();
        let keeps = long.iter().zip(&points).all(|(surface, points)| {
            points.iter().all(|p| {
                (1..=3).all(|k| {
                    let q = along(*p, way, far * f64::from(k) / 3.0);
                    surface.foot(q, None).signed.abs() <= 1e-7 * (1.0 + far)
                })
            })
        });
        keeps.then_some(long)
    };
    let mut why = "its walls do not go on straight to the strip";
    for way in ways {
        let Some(way) = unit(way) else { continue };
        let way = if dot(way, base) < 0.0 {
            mul(way, -1.0)
        } else {
            way
        };
        if dot(way, base) < 0.2 || straight(way, reach).is_none() {
            continue;
        }
        why = "too little of the body lies past the strip to carry its walls on";
        // Where the body's boundary is next along the way, and after that.
        let mut next: Vec<[f64; 2]> = Vec::new();
        for p in points.iter().flatten() {
            dec.charge_work(8)?;
            if let Some(passes) = read.passes(*p, way, after, dec)?
                && let Some(first) = passes.first()
            {
                next.push([first.t, passes.get(1).map_or(f64::MAX, |pass| pass.t)]);
            }
        }
        if 2 * next.len() < points.iter().flatten().count() {
            continue;
        }
        let deep = next.iter().map(|at| at[0]).fold(0.0, f64::max);
        let Some(depth) = [0.5, 0.2, 0.05]
            .map(|share| deep + share * reach)
            .into_iter()
            .find(|depth| next.iter().all(|at| at[1] > depth + 0.5 * (depth - deep)))
        else {
            continue;
        };
        let Some(long) = straight(way, depth) else {
            continue;
        };
        let shift = crate::geom::Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: mul(way, depth),
        };
        let mut solid = Solid::default();
        // Each corner of the foot, and the same at the column's far end.
        let mut corners: BTreeMap<usize, [usize; 2]> = BTreeMap::new();
        let mut ups: BTreeMap<usize, usize> = BTreeMap::new();
        for u in row {
            for v in lump.edges()[u.edge].ends {
                if corners.contains_key(&v) {
                    continue;
                }
                let near = lump.vertices()[v];
                let at = solid.vertices().len();
                solid.vertices_mut().push(near);
                solid.vertices_mut().push(Vertex {
                    p: shift.point(near.p),
                    tol: near.tol,
                });
                corners.insert(v, [at, at + 1]);
                ups.insert(v, solid.edges().len());
                solid.edges_mut().push(Edge {
                    curve: Arc::new(Curve::Line { o: near.p, d: way }),
                    range: [0.0, depth],
                    ends: [at, at + 1],
                    tol: near.tol,
                });
            }
        }
        // The borders at the foot and at the far end, in the order that goes
        // round the way to the left.
        let mut turn: Vec<(Use, [usize; 2])> = Vec::new();
        for u in row {
            let e = &lump.edges()[u.edge];
            let at = solid.edges().len();
            for k in 0..2 {
                solid.edges_mut().push(Edge {
                    curve: if k == 0 {
                        Arc::clone(&e.curve)
                    } else {
                        Arc::new(shift.curve(&e.curve))
                    },
                    range: e.range,
                    ends: e.ends.map(|v| corners[&v][k]),
                    tol: e.tol,
                });
            }
            turn.push((*u, [at, at + 1]));
        }
        if foot.adds {
            turn.reverse();
            for (u, _) in &mut turn {
                u.forward = !u.forward;
            }
        }
        let one = |edge: usize, forward: bool| Use { edge, forward };
        let far = shift.surface(&face.surface);
        let ends = [
            Face {
                same: face.same == foot.adds,
                loops: vec![
                    turn.iter()
                        .rev()
                        .map(|(u, at)| one(at[0], !u.forward))
                        .collect(),
                ],
                points: Vec::new(),
                ..face.clone()
            },
            Face {
                surface: Arc::new(far.0),
                same: (face.same != foot.adds) == far.1,
                loops: vec![turn.iter().map(|(u, at)| one(at[1], u.forward)).collect()],
                points: Vec::new(),
                ..face.clone()
            },
        ];
        solid.faces_mut().extend(ends);
        for (k, (u, at)) in turn.iter().enumerate() {
            let e = &lump.edges()[u.edge];
            let n = row.iter().position(|own| own.edge == u.edge).unwrap_or(k);
            let wall = &lump.faces()[walls[n]];
            let [a, b] = lump.run(*u);
            let loops = if a == b {
                vec![vec![one(at[0], u.forward)], vec![one(at[1], !u.forward)]]
            } else {
                vec![vec![
                    one(at[0], u.forward),
                    one(ups[&b], true),
                    one(at[1], !u.forward),
                    one(ups[&a], false),
                ]]
            };
            let (p, d) = e.curve.at(e.middle());
            let ahead = if u.forward { d } else { mul(d, -1.0) };
            let normal = long[n].foot(p, None).normal;
            solid.faces_mut().push(Face {
                surface: Arc::clone(&long[n]),
                same: dot(normal, cross(ahead, way)) > 0.0,
                loops,
                points: Vec::new(),
                ..wall.clone()
            });
        }
        let floor = Arc::clone(&face.surface);
        let side = if face.same { 1.0 } else { -1.0 };
        return Ok(Ok(Column {
            solid,
            walls: walls
                .iter()
                .zip(&long)
                .map(|(wall, long)| [Arc::clone(&lump.faces()[*wall].surface), Arc::clone(long)])
                .collect(),
            floor,
            way: if foot.adds { -side } else { side },
        }));
    }
    Ok(Err(why))
}

/// The wedge of each chosen edge, in pieces by the faces its strip rests on.
fn wedges_of(
    read: &Read<'_>,
    supports: &Supports<'_>,
    chosen: &[Chosen],
    kind: Blend,
    dec: &mut Decider,
) -> Result<Vec<Wedge>, Refusal> {
    // An edge whose two faces run on smoothly has no wedge.
    let angled: Vec<Chosen> = chosen
        .iter()
        .filter(|(edge, _)| match read.users[*edge][..] {
            [(a, _), (b, _)] => Side::new(supports, *edge, [a, b], kind).is_some(),
            _ => false,
        })
        .copied()
        .collect();
    let mut out = Vec::new();
    for run in runs(read, supports, &angled, kind) {
        let found = pieces(supports, &run, &BTreeSet::new(), kind, dec)?;
        let sides = found.all.iter().map(|piece| (&piece.side, piece.range));
        fits(read, sides, &kind, dec)?;
        out.extend(
            found
                .all
                .iter()
                .map(|piece| Wedge::of(&piece.side, piece.range)),
        );
    }
    Ok(out)
}

/// Refuses a strip that rests nowhere on a wall beside its edge.
///
/// A strip ends on the faces beside its edge, or on what goes on from them
/// without a crease. Where its contact runs past a sharp border of a wall, the
/// strip is cut off there. That is an end like any other while part of the
/// contact is on the wall, as beside a hole in it. Where none is, the wall is
/// lower than the strip is wide: nothing is left of the wall, and what is built
/// is no round or bevel between the two faces. The exact way refuses there too
/// (docs/RECIPE.md section 4.5). A contact along the border itself still fits.
fn fits<'s, 'a: 's>(
    read: &Read<'_>,
    sides: impl Iterator<Item = (&'s Side<'a>, [f64; 2])>,
    kind: &Blend,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    const PLACES: u32 = 8;
    // For each wall of the run, whether the strip rests on it anywhere, and a
    // place across from it.
    let mut walls: Vec<(Arc<Surface>, bool, V)> = Vec::new();
    for (side, [from, to]) in sides {
        dec.charge_work(4 * u64::from(PLACES))?;
        for k in 0..PLACES {
            let t = from + (to - from) * (f64::from(k) + 0.5) / f64::from(PLACES);
            let Some(section) = side.section(t) else {
                continue;
            };
            for i in 0..2 {
                let rests = read.place(side.on[i].face, section.q[i], ON_WALL) != Place::Out;
                let own = &side.own[i].own;
                match walls.iter_mut().find(|(wall, ..)| **wall == **own) {
                    Some((_, some, _)) => *some |= rests,
                    None => walls.push((Arc::clone(own), rests, section.q[1 - i])),
                }
            }
        }
    }
    match walls.iter().find(|(_, rests, _)| !rests) {
        Some((.., p)) => Err(kind.large(format!(
            "the strip is wider than a face beside its edge near ({:.4}, {:.4}, {:.4})",
            p[0], p[1], p[2]
        ))),
        None => Ok(()),
    }
}

/// A contact this near the border of a wall, in mm, is on the wall.
const ON_WALL: f64 = 1e-5;

/// What is asked of a body in which the edges a selection names were replaced,
/// and those that run on from them.
pub fn asked(
    source: &Solid,
    selection: &EdgeSelection,
    kind: Blend,
    ordered: bool,
    dec: &mut Decider,
) -> Result<Asked, Refusal> {
    let mut chosen = select(source, selection, &kind, ordered)?;
    run_on(source, &mut chosen, ordered)?;
    let read = Read::new(source, dec)?;
    let supports = Supports::new(&read, &kind);
    Ok(Asked {
        wedges: wedges_of(&read, &supports, &chosen, kind, dec)?,
        sharp: chosen
            .iter()
            .flat_map(|(edge, _)| Sharp::of(&read, *edge))
            .collect(),
    })
}

/// The corners of exactly three chosen edges, where one ball ends all three
/// strips.
fn balls(
    read: &Read<'_>,
    supports: &Supports<'_>,
    chosen: &[Chosen],
    blend: Blend,
    step: &StepId,
) -> Vec<Ball> {
    let solid = read.solid;
    (0..solid.vertices().len())
        .filter_map(|v| {
            let here: Vec<(usize, [usize; 2])> = chosen
                .iter()
                .filter(|(e, _)| solid.edges()[*e].ends.contains(&v))
                .filter_map(|(e, _)| match read.users[*e][..] {
                    [(a, _), (b, _)] => Some((*e, [a, b])),
                    _ => None,
                })
                .collect();
            let edges = <[_; 3]>::try_from(here).ok()?;
            Ball::at(supports, v, edges, blend, step)
        })
        .collect()
}

/// The face of the same surface that a piece shares an edge with.
pub(crate) fn wall_of(solid: &Solid, piece: usize) -> Option<usize> {
    let own = &solid.faces()[piece];
    let edges: BTreeSet<usize> = own.loops.iter().flatten().map(|u| u.edge).collect();
    solid.faces().iter().enumerate().position(|(i, face)| {
        i != piece
            && face.same == own.same
            && Arc::ptr_eq(&face.surface, &own.surface)
            && face.loops.iter().flatten().any(|u| edges.contains(&u.edge))
    })
}

/// Joins the pieces of walls that were carried on past their borders to the
/// walls, which take the longer surface.
pub(crate) fn join_walls(lump: &mut Solid, carried: &[[Arc<Surface>; 2]]) {
    let find = |lump: &Solid| {
        lump.faces().iter().enumerate().find_map(|(i, piece)| {
            let [own, long] = carried
                .iter()
                .find(|[_, long]| Arc::ptr_eq(long, &piece.surface))?;
            let edges: BTreeSet<usize> = piece.loops.iter().flatten().map(|u| u.edge).collect();
            let wall = lump.faces().iter().enumerate().position(|(j, face)| {
                j != i
                    && face.same == piece.same
                    && [own, long].iter().any(|s| Arc::ptr_eq(s, &face.surface))
                    && face.loops.iter().flatten().any(|u| edges.contains(&u.edge))
            })?;
            Some((i, wall, Arc::clone(long)))
        })
    };
    let mut joined = false;
    while let Some((piece, wall, long)) = find(lump) {
        lump.faces_mut()[wall].surface = long;
        unite(lump, piece, wall);
        joined = true;
    }
    if joined {
        lump.join_edges();
        lump.compact();
    }
}

/// Checks a lump with new strips: no strip goes through another, and along
/// lines the body is one deep or none.
fn check(lump: &Solid, step: &StepId, kind: &Blend, dec: &mut Decider) -> Result<(), Refusal> {
    let read = Read::new(lump, dec)?;
    let strips: Vec<usize> = (0..lump.faces().len())
        .filter(|i| lump.faces()[*i].origins.iter().any(|o| o.step == *step))
        .collect();
    let edges = |face: usize| -> BTreeSet<usize> {
        let uses = lump.faces()[face].loops.iter().flatten();
        uses.flat_map(|u| lump.edges()[u.edge].ends).collect()
    };
    for (k, a) in strips.iter().enumerate() {
        for b in &strips[k + 1..] {
            if !read.boxes[*a].meets(&read.boxes[*b]) || !edges(*a).is_disjoint(&edges(*b)) {
                continue;
            }
            // Over a very short edge the strips before and after it come as
            // near as their corners are loose.
            let loose = |v: &usize, w: &usize| {
                let (v, w) = (&lump.vertices()[*v], &lump.vertices()[*w]);
                let tol = v.tol + w.tol;
                (dist(v.p, w.p) <= tol).then_some(tol)
            };
            let own = edges(*a);
            let others = edges(*b);
            let touch = own
                .iter()
                .flat_map(|v| others.iter().filter_map(move |w| loose(v, w)))
                .reduce(f64::max);
            let border = touch.map(|give| Border { wide: JOINT, give });
            if let Some(p) = meeting([&read, &read], [*a, *b], border, dec)? {
                return Err(kind.large(format!(
                    "two strips run into each other near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                )));
            }
        }
    }
    let mut new: BTreeSet<usize> = strips.iter().copied().collect();
    for strip in &strips {
        for u in lump.faces()[*strip].loops.iter().flatten() {
            new.extend(read.users[u.edge].iter().map(|(face, _)| *face));
        }
    }
    crate::check::sound(&read, new.into_iter(), dec).map_err(|refusal| {
        if refusal.code == "tolerant.check" {
            kind.large(refusal.detail)
        } else {
            refusal
        }
    })
}
