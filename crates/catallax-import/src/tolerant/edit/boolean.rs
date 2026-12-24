//! Unites, subtracts and intersects two binary64 solids within their stored
//! tolerances.
//!
//! The outline is OpenCASCADE's: vertices, edges and faces that come within
//! their tolerances share a point or a piece of an edge
//! (`BOPAlgo_PaveFiller`); the faces' shared curves are cut at those points;
//! each face is cut along what crosses it (`BOPAlgo_BuilderFace`); and each
//! part of a face is kept or dropped by the side of the other solid it is on.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use super::bound::whole_gap;
use super::chart::{Chart, Side};
use super::geom::{Curve, Surface, V, along, dist, dot, sub};
use super::read::seams;
use super::roots;
use super::section::sections;
use super::solid::{Edge, Face, Place, Read, Solid, Use, Vertex, refuse, tangential, turn};

/// Which of the two solids' material is kept.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// Either.
    Unite,
    /// The first without the second.
    Subtract,
    /// Both.
    Intersect,
}

/// Two entities closer than this are one, on top of their own tolerances.
pub(super) const JOIN: f64 = 1e-6;

/// Two things no farther apart than this over a stretch touch there. A
/// curve that two faces share is kept where it is farther than this from
/// their boundaries, so every stretch is either one contact or has its curve.
const CONTACT: f64 = 2.0 * JOIN;

/// How far a fitted curve may be off its two faces.
pub(super) const FIT: f64 = 2e-6;

/// A piece of an edge, or of a curve two faces share.
#[derive(Clone, Debug)]
struct Piece {
    curve: Arc<Curve>,
    range: [f64; 2],
    ends: [usize; 2],
    tol: f64,
}
impl Piece {
    fn middle(&self) -> V {
        self.curve.point(0.5 * (self.range[0] + self.range[1]))
    }
    fn length(&self) -> f64 {
        (0..8)
            .map(|k| {
                let at = |k: i32| {
                    self.curve
                        .point(self.range[0] + (self.range[1] - self.range[0]) * f64::from(k) / 8.0)
                };
                dist(at(k), at(k + 1))
            })
            .sum()
    }
}

/// A piece travelled one way.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct Dart {
    piece: usize,
    forward: bool,
}
impl Dart {
    fn side(self) -> Side {
        (self.piece, self.forward)
    }
}

struct Work<'a> {
    reads: [Read<'a>; 2],
    vertices: Vec<Vertex>,
    /// The first vertex of the tool, and the first one made here.
    starts: [usize; 2],
    /// The vertex each stands for.
    stands: Vec<usize>,
    /// Points on each edge: the parameter and the vertex.
    paves: [Vec<Vec<(f64, usize)>>; 2],
    /// Vertices inside each face of either solid.
    held: [Vec<BTreeSet<usize>>; 2],
    /// Faces of the other solid whose surface each edge lies in.
    lies: [Vec<Vec<usize>>; 2],
    pieces: Vec<Piece>,
    /// How many of the pieces are pieces of edges; the rest are of curves
    /// two faces share.
    of_edges: usize,
}

impl<'a> Work<'a> {
    fn new(target: &'a Solid, tool: &'a Solid, dec: &mut Decider) -> Result<Self, Refusal> {
        let reads = [Read::new(target, dec)?, Read::new(tool, dec)?];
        let mut vertices = target.vertices.clone();
        let start = vertices.len();
        vertices.extend(tool.vertices.iter().copied());
        let made = vertices.len();
        let solids = [target, tool];
        let shift = [0, start];
        Ok(Self {
            paves: std::array::from_fn(|s| {
                solids[s]
                    .edges
                    .iter()
                    .map(|e| {
                        vec![
                            (e.range[0], e.ends[0] + shift[s]),
                            (e.range[1], e.ends[1] + shift[s]),
                        ]
                    })
                    .collect()
            }),
            held: std::array::from_fn(|s| vec![BTreeSet::new(); solids[s].faces.len()]),
            lies: std::array::from_fn(|s| vec![Vec::new(); solids[s].edges.len()]),
            stands: (0..made).collect(),
            starts: [start, made],
            pieces: Vec::new(),
            of_edges: 0,
            reads,
            vertices,
        })
    }

    fn stand(&self, mut v: usize) -> usize {
        while self.stands[v] != v {
            v = self.stands[v];
        }
        v
    }

    /// Makes one vertex of two: the earlier one, with a tolerance that
    /// covers the other.
    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.stand(a), self.stand(b));
        if a == b {
            return;
        }
        let (keep, gone) = (a.min(b), a.max(b));
        let gap = dist(self.vertices[keep].p, self.vertices[gone].p);
        self.vertices[keep].tol = self.vertices[keep].tol.max(gap + self.vertices[gone].tol);
        self.stands[gone] = keep;
    }

    /// The vertex at a point: one already there, or a new one.
    fn vertex_at(&mut self, p: V, tol: f64) -> usize {
        let mut best: Option<(f64, usize)> = None;
        for (i, v) in self.vertices.iter().enumerate() {
            if self.stands[i] != i {
                continue;
            }
            let reach = JOIN + tol + v.tol;
            if (v.p[0] - p[0]).abs() > reach {
                continue;
            }
            let gap = dist(v.p, p);
            if gap <= reach && best.is_none_or(|b| gap < b.0) {
                best = Some((gap, i));
            }
        }
        if let Some((gap, v)) = best {
            self.vertices[v].tol = self.vertices[v].tol.max(gap);
            return v;
        }
        self.vertices.push(Vertex { p, tol });
        self.stands.push(self.vertices.len() - 1);
        self.vertices.len() - 1
    }

    /// Puts a vertex on an edge, unless it is on it already.
    fn pave(&mut self, side: usize, edge: usize, t: f64, v: usize) {
        let v = self.stand(v);
        let e = &self.reads[side].solid.edges[edge];
        let at = e.curve.point(t);
        if self.paves[side][edge]
            .iter()
            .any(|(_, w)| self.stand(*w) == v)
        {
            return;
        }
        let gap = dist(at, self.vertices[v].p);
        self.vertices[v].tol = self.vertices[v].tol.max(gap);
        self.paves[side][edge].push((t, v));
    }

    fn edge_tol(&self, side: usize, edge: usize) -> f64 {
        self.reads[side].solid.edges[edge].tol
    }

    fn vertices_of(&self, side: usize) -> std::ops::Range<usize> {
        if side == 0 {
            0..self.starts[0]
        } else {
            self.starts[0]..self.starts[1]
        }
    }

    /// Vertices on vertices, on edges and in faces of the other solid.
    fn touch_vertices(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        for side in [1, 0] {
            let other = 1 - side;
            let place = self.reads[other].bounds.grown(0.05);
            for v in self.vertices_of(side) {
                let p = self.vertices[v].p;
                if !place.holds(p) {
                    continue;
                }
                dec.charge_work(2)?;
                let own = self.vertices[v].tol;
                if side == 1 {
                    for w in self.vertices_of(0) {
                        let q = self.vertices[w];
                        if (q.p[0] - p[0]).abs() < 0.05 && dist(q.p, p) <= JOIN + own + q.tol {
                            self.join(w, v);
                            break;
                        }
                    }
                }
                for edge in 0..self.reads[other].solid.edges.len() {
                    let reach = JOIN + own + self.edge_tol(other, edge);
                    if !self.reads[other].chords[edge].bounds.grown(reach).holds(p) {
                        continue;
                    }
                    let near = self.reads[other].nearest_on(edge, p);
                    if near.gap > reach {
                        continue;
                    }
                    let ends = self.reads[other].solid.edges[edge].ends;
                    let shift = if other == 0 { 0 } else { self.starts[0] };
                    let closed = ends[0] == ends[1];
                    let by_end = near.end.map(|k| ends[k] + shift);
                    match by_end {
                        Some(w) if closed || dist(self.vertices[w].p, p) <= reach => {
                            self.join(w, v);
                        }
                        _ => {
                            let near_end = (0..2)
                                .find(|k| dist(self.vertices[ends[*k] + shift].p, p) <= reach);
                            match near_end {
                                Some(k) => self.join(ends[k] + shift, v),
                                None => self.pave(other, edge, near.t, v),
                            }
                        }
                    }
                }
                for face in 0..self.reads[other].solid.faces.len() {
                    let reach = JOIN + own;
                    if !self.reads[other].boxes[face].grown(reach).holds(p) {
                        continue;
                    }
                    let foot = self.reads[other].solid.faces[face].surface.foot(p, None);
                    if foot.signed.abs() <= reach
                        && self.reads[other].place(face, p, reach) == Place::In
                    {
                        let v = self.stand(v);
                        self.held[other][face].insert(v);
                    }
                }
            }
        }
        Ok(())
    }

    /// Edges that cross edges of the other solid.
    fn cross_edges(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        for a in 0..self.reads[0].solid.edges.len() {
            for b in 0..self.reads[1].solid.edges.len() {
                let reach = JOIN + self.edge_tol(0, a) + self.edge_tol(1, b);
                let (ca, cb) = (&self.reads[0].chords[a], &self.reads[1].chords[b]);
                if !ca.bounds.grown(reach).meets(&cb.bounds) {
                    continue;
                }
                dec.charge_work(4)?;
                let slack = reach + 2.0 * (ca.sag + cb.sag);
                let mut found: Vec<[f64; 2]> = Vec::new();
                for i in 0..ca.p.len() - 1 {
                    for j in 0..cb.p.len() - 1 {
                        let (gap, s, t) = chord_gap([ca.p[i], ca.p[i + 1]], [cb.p[j], cb.p[j + 1]]);
                        if gap > slack {
                            continue;
                        }
                        let start = [
                            ca.t[i] + s * (ca.t[i + 1] - ca.t[i]),
                            cb.t[j] + t * (cb.t[j + 1] - cb.t[j]),
                        ];
                        if let Some(at) = meet(
                            &self.reads[0].solid.edges[a],
                            &self.reads[1].solid.edges[b],
                            start,
                            reach,
                        ) {
                            found.push(at);
                        }
                    }
                }
                let edges = [&self.reads[0].solid.edges[a], &self.reads[1].solid.edges[b]];
                // The points of both so far, and the closest crossing first.
                let mut met: Vec<f64> = self.paves[0][a]
                    .iter()
                    .filter(|(_, v)| {
                        let v = self.stand(*v);
                        self.paves[1][b].iter().any(|(_, w)| self.stand(*w) == v)
                    })
                    .map(|(s, _)| *s)
                    .collect();
                let gap =
                    |at: &[f64; 2]| dist(edges[0].curve.point(at[0]), edges[1].curve.point(at[1]));
                found.sort_by(|x, y| gap(x).total_cmp(&gap(y)));
                found.retain(|[s, _]| {
                    let turn = edges[0].curve.period();
                    let turn = turn.filter(|_| edges[0].ends[0] == edges[0].ends[1]);
                    let beside = |range: [f64; 2]| {
                        let c = &edges[1].curve;
                        let middle = 0.5 * (edges[1].range[0] + edges[1].range[1]);
                        edges[0].curve.samples(range).into_iter().all(|t| {
                            let p = edges[0].curve.point(t);
                            dist(c.point(c.project(p, middle)), p) <= reach.max(CONTACT)
                        })
                    };
                    let new = !met.iter().any(|m| one_contact([*s, *m], turn, beside));
                    if new {
                        met.push(*s);
                    }
                    new
                });
                for [s, t] in found {
                    let p = self.reads[0].solid.edges[a].curve.point(s);
                    let q = self.reads[1].solid.edges[b].curve.point(t);
                    let v = self.vertex_at(super::geom::mid(p, q), 0.5 * dist(p, q));
                    self.pave(0, a, s, v);
                    self.pave(1, b, t, v);
                }
            }
        }
        Ok(())
    }

    /// Edges that go through faces of the other solid, or lie in them.
    ///
    /// The clearest crossings come first. An edge that grazes a face is near
    /// it over a stretch, and where another edge goes through at the same
    /// place, such as the seam of a bore tangent to the edge, that point is
    /// the place and the grazing ones join it.
    fn cross_faces(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        let mut found: Vec<(f64, [usize; 3], roots::Hit)> = Vec::new();
        for side in 0..2 {
            let other = 1 - side;
            for edge in 0..self.reads[side].solid.edges.len() {
                let reach = JOIN + self.edge_tol(side, edge);
                let bounds = self.reads[side].chords[edge].bounds.grown(reach);
                if !bounds.meets(&self.reads[other].bounds) {
                    continue;
                }
                for face in 0..self.reads[other].solid.faces.len() {
                    if !bounds.meets(&self.reads[other].boxes[face]) {
                        continue;
                    }
                    dec.charge_work(1)?;
                    let e = &self.reads[side].solid.edges[edge];
                    let surface = &self.reads[other].solid.faces[face].surface;
                    let flat = (0..=8).all(|k| {
                        let t = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 8.0;
                        let foot = surface.foot(e.curve.point(t), None);
                        foot.signed.abs() <= reach
                    });
                    if flat {
                        self.lies[side][edge].push(face);
                        continue;
                    }
                    for hit in roots::crossings(&e.curve, e.range, surface, reach, dec)? {
                        let normal = surface.foot(e.curve.point(hit.t), None).normal;
                        let steep = e.curve.tangent(hit.t).map_or(0.0, |t| dot(t, normal).abs());
                        found.push((steep, [side, edge, face], hit));
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        for (_, [side, edge, face], hit) in found {
            let other = 1 - side;
            let reach = JOIN + self.edge_tol(side, edge);
            let e = &self.reads[side].solid.edges[edge];
            let curve = Arc::clone(&e.curve);
            let turn = curve.period().filter(|_| e.ends[0] == e.ends[1]);
            let surface = Arc::clone(&self.reads[other].solid.faces[face].surface);
            let p = curve.point(hit.t);
            let near = self.paves[side][edge]
                .iter()
                .map(|(t, v)| (*t, self.stand(*v)))
                .find(|(t, v)| {
                    dist(self.vertices[*v].p, p) <= reach + self.vertices[*v].tol
                        || one_contact([hit.t, *t], turn, |range| {
                            stays_on(&curve, range, &surface, reach.max(CONTACT))
                        })
                })
                .map(|(_, v)| v);
            let place = self.reads[other].place(face, p, reach);
            // An edge that touches a face from one side is a point of both:
            // the faces beside the edge cross the other one along curves that
            // end or turn there. Where it touches the face's own edge, two
            // edges touch and nothing ends.
            let touch = near.is_none() && !hit.through;
            if place == Place::Out || (touch && place != Place::In) {
                continue;
            }
            let v = match near {
                Some(v) => v,
                None => {
                    let v = self.vertex_at(p, 0.0);
                    self.pave(side, edge, hit.t, v);
                    v
                }
            };
            match place {
                Place::In => {
                    self.held[other][face].insert(v);
                }
                Place::On(crossed) => {
                    let near = self.reads[other].nearest_on(crossed, p);
                    self.pave(other, crossed, near.t, v);
                }
                Place::Out => {}
            }
        }
        Ok(())
    }

    /// Cuts an edge at its paves: its pieces in the order of its parameter.
    fn cut(&mut self, side: usize, edge: usize) -> Vec<usize> {
        let mut paves: Vec<(f64, usize)> = self.paves[side][edge]
            .iter()
            .map(|(t, v)| (*t, self.stand(*v)))
            .collect();
        paves.sort_by(|a, b| a.0.total_cmp(&b.0));
        let e = &self.reads[side].solid.edges[edge];
        let mut out = Vec::new();
        for pair in paves.windows(2) {
            let ((a, v), (b, w)) = (pair[0], pair[1]);
            // Two points of an edge that have become one hold no piece of it.
            if v == w
                && paves.len() > 2
                && dist(e.curve.point(a), e.curve.point(b)) <= 4.0 * JOIN
                && dist(e.curve.point(0.5 * (a + b)), e.curve.point(a)) <= 4.0 * JOIN
            {
                continue;
            }
            out.push(self.pieces.len());
            self.pieces.push(Piece {
                curve: Arc::clone(&e.curve),
                range: [a, b],
                ends: [v, w],
                tol: e.tol,
            });
        }
        out
    }
}

/// Whether a curve stays near something from one parameter to another. A curve
/// that touches at an angle of nothing is within the tolerance over a stretch,
/// and the whole stretch is one contact. `turn` is the period of a closed edge,
/// and `near` answers for a whole stretch.
fn one_contact([from, to]: [f64; 2], turn: Option<f64>, near: impl Fn([f64; 2]) -> bool) -> bool {
    let all = |to: f64| near([from.min(to), from.max(to)]);
    all(to) || turn.is_some_and(|turn| all(to + turn) || all(to - turn))
}

/// Whether a stretch of a curve stays within a distance of a surface: a bound
/// over the whole of it where the surface has an equation, and otherwise read
/// in every smooth piece.
fn stays_on(curve: &Curve, range: [f64; 2], surface: &Surface, reach: f64) -> bool {
    match whole_gap(curve, range, surface) {
        Some(gap) => gap <= reach,
        None => curve
            .samples(range)
            .into_iter()
            .all(|t| surface.foot(curve.point(t), None).signed.abs() <= reach),
    }
}

/// The least distance of two chords and where on each it is.
pub(super) fn chord_gap(a: [V; 2], b: [V; 2]) -> (f64, f64, f64) {
    let (u, v, w) = (sub(a[1], a[0]), sub(b[1], b[0]), sub(a[0], b[0]));
    let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
    let (uw, vw) = (dot(u, w), dot(v, w));
    let det = uu * vv - uv * uv;
    let mut s = if det > 1e-14 * uu * vv {
        ((uv * vw - vv * uw) / det).clamp(0.0, 1.0)
    } else {
        0.5
    };
    let mut t = if vv > 0.0 {
        ((uv * s + vw) / vv).clamp(0.0, 1.0)
    } else {
        0.0
    };
    s = if uu > 0.0 {
        ((uv * t - uw) / uu).clamp(0.0, 1.0)
    } else {
        0.0
    };
    t = if vv > 0.0 {
        ((uv * s + vw) / vv).clamp(0.0, 1.0)
    } else {
        t
    };
    (dist(along(a[0], u, s), along(b[0], v, t)), s, t)
}

/// Where two edges cross within a distance. Edges that run along each other
/// have no such point.
pub(super) fn meet(a: &Edge, b: &Edge, [mut s, mut t]: [f64; 2], reach: f64) -> Option<[f64; 2]> {
    for _ in 0..30 {
        let ((p, u), (q, v)) = (a.curve.at(s), b.curve.at(t));
        let w = sub(p, q);
        let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
        let det = uu * vv - uv * uv;
        if det <= 1e-8 * uu * vv {
            return None;
        }
        let (uw, vw) = (dot(u, w), dot(v, w));
        let ds = (uv * vw - vv * uw) / det;
        let dt = (uu * vw - uv * uw) / det;
        let next = [
            (s + ds).clamp(a.range[0], a.range[1]),
            (t + dt).clamp(b.range[0], b.range[1]),
        ];
        let moved = (next[0] - s).abs() * uu.sqrt() + (next[1] - t).abs() * vv.sqrt();
        [s, t] = next;
        if moved < 1e-13 {
            break;
        }
    }
    (dist(a.curve.point(s), b.curve.point(t)) <= reach).then_some([s, t])
}

/// A point inside a face with the outward normal there.
type Spot = Option<(V, V)>;

/// Whether two faces lie in one surface.
fn one_surface(reads: &[Read<'_>; 2], a: usize, b: usize, inside: &[Spot; 2]) -> bool {
    let tol = JOIN;
    let on = |side: usize, face: usize, other: usize| {
        let surface = &reads[1 - side].solid.faces[other].surface;
        let read = &reads[side];
        let mut any = false;
        for u in read.solid.faces[face].loops.iter().flatten() {
            let e = &read.solid.edges[u.edge];
            for k in 0..=4 {
                let t = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 4.0;
                let foot = surface.foot(e.curve.point(t), None);
                if !foot.border && foot.signed.abs() > tol + e.tol {
                    return false;
                }
                any |= !foot.border;
            }
        }
        let Some((p, n)) = inside[side] else {
            return false;
        };
        let foot = surface.foot(p, None);
        (any || read.solid.faces[face].loops.is_empty())
            && foot.signed.abs() <= 2.0 * tol
            && dot(foot.normal, n).abs() > 1.0 - 1e-6
    };
    on(0, a, b) || on(1, b, a)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Class {
    In,
    Out,
    /// On the other solid's boundary, facing the same way.
    Along,
    /// On it, facing the other way.
    Against,
}

struct Region {
    side: usize,
    face: usize,
    loops: Vec<Vec<Dart>>,
    points: Vec<usize>,
    /// The cut face's boundary, where the face was cut.
    chart: Option<Arc<Chart>>,
}

fn ends(pieces: &[Piece], d: Dart) -> [usize; 2] {
    let [a, b] = pieces[d.piece].ends;
    if d.forward { [a, b] } else { [b, a] }
}

/// The part of a dart's curve next to its start: the start and a point a
/// small way along.
fn leaving(pieces: &[Piece], d: Dart, share: f64) -> [V; 2] {
    let p = &pieces[d.piece];
    let span = p.range[1] - p.range[0];
    if d.forward {
        [
            p.curve.point(p.range[0]),
            p.curve.point(p.range[0] + share * span),
        ]
    } else {
        [
            p.curve.point(p.range[1]),
            p.curve.point(p.range[1] - share * span),
        ]
    }
}

/// Cuts a face along the pieces inside it.
#[allow(clippy::too_many_arguments)]
fn regions(
    read: &Read<'_>,
    side: usize,
    face: usize,
    rows: &[Vec<Dart>],
    inner: &[usize],
    pieces: &[Piece],
    vertices: &[Vertex],
    points: &[usize],
) -> Result<Vec<Region>, Refusal> {
    let whole = |loops: Vec<Vec<Dart>>| Region {
        side,
        face,
        loops,
        points: points.to_vec(),
        chart: None,
    };
    // A curve with a free end separates nothing: an edge of the other body
    // that only rests on this face. Where a curve is missing instead, the
    // faces of the result do not close.
    let mut inner: Vec<usize> = inner.to_vec();
    let edge: BTreeSet<usize> = rows
        .iter()
        .flatten()
        .flat_map(|d| pieces[d.piece].ends)
        .collect();
    loop {
        let mut met: BTreeMap<usize, usize> = BTreeMap::new();
        for end in inner.iter().flat_map(|piece| pieces[*piece].ends) {
            *met.entry(end).or_default() += 1;
        }
        let before = inner.len();
        inner.retain(|piece| {
            let tied = |v: &usize| edge.contains(v) || met[v] > 1;
            pieces[*piece].ends.iter().all(tied)
        });
        if inner.len() == before {
            break;
        }
    }
    if inner.is_empty() {
        return Ok(vec![whole(rows.to_vec())]);
    }
    let mut leave: BTreeMap<usize, Vec<Dart>> = BTreeMap::new();
    let mut next: BTreeMap<Dart, Dart> = BTreeMap::new();
    let mut darts: Vec<Dart> = Vec::new();
    let mut crossed: BTreeSet<usize> = BTreeSet::new();
    for row in rows {
        for (i, d) in row.iter().enumerate() {
            darts.push(*d);
            next.insert(*d, row[(i + 1) % row.len()]);
            leave.entry(ends(pieces, *d)[0]).or_default().push(*d);
        }
    }
    for &piece in &inner {
        for forward in [true, false] {
            let d = Dart { piece, forward };
            darts.push(d);
            let v = ends(pieces, d)[0];
            crossed.insert(v);
            leave.entry(v).or_default().push(d);
        }
    }
    for v in &crossed {
        let out = &leave[v];
        let p = vertices[*v].p;
        if out.len() < 2 {
            return Err(refuse(
                "tolerant.section",
                format!(
                    "a curve two faces share stops inside a face near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                ),
            ));
        }
        let n = read.normal(face, p);
        // Read every direction the same small way out from the vertex, and
        // farther out where two leave together: a fitted curve may be off by
        // FIT, so curves that touch are told apart only where they have
        // parted by more.
        let least = out
            .iter()
            .map(|d| pieces[d.piece].length())
            .fold(f64::INFINITY, f64::min);
        let way = |d: Dart, share: f64| {
            let share = (share * least / pieces[d.piece].length()).max(1e-6);
            let [a, b] = leaving(pieces, d, share);
            tangential(sub(b, a), n)
        };
        // Every dart that leaves, and the way back along each that arrives.
        let mut all: BTreeSet<Dart> = out.iter().copied().collect();
        all.extend(
            darts
                .iter()
                .filter(|d| ends(pieces, **d)[1] == *v)
                .map(|d| Dart {
                    piece: d.piece,
                    forward: !d.forward,
                }),
        );
        // Lines and conics are exact. A fitted curve leaves in its own true
        // direction and may stray by FIT farther on, so it is told from its
        // neighbour by a clear angle, or by a gap wider than it strays.
        let stray = |d: &Dart| match &*pieces[d.piece].curve {
            Curve::Spline(_) => 2.0 * FIT,
            _ => 1e-12,
        };
        let parted = |share: f64| {
            let ways: Vec<(V, f64)> = all.iter().map(|d| (way(*d, share), stray(d))).collect();
            ways.iter().enumerate().all(|(i, (a, x))| {
                ways[i + 1..]
                    .iter()
                    .all(|(b, y)| turn(n, *a, *b).abs() > 1e-3 || dist(*a, *b) > x + y)
            })
        };
        let shares = [0.004, 0.02, 0.08, 0.25];
        let Some(share) = shares.into_iter().find(|s| parted(*s)) else {
            return Err(refuse(
                "tolerant.section",
                format!(
                    "two curves leave a corner too close together near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                ),
            ));
        };
        let way = |d: Dart| way(d, share);
        let ways: Vec<V> = out.iter().map(|d| way(*d)).collect();
        for arriving in darts.iter().filter(|d| ends(pieces, **d)[1] == *v) {
            let back = way(Dart {
                piece: arriving.piece,
                forward: !arriving.forward,
            });
            let twin = Dart {
                piece: arriving.piece,
                forward: !arriving.forward,
            };
            let mut best: Option<(f64, Dart)> = None;
            for (d, w) in out.iter().zip(&ways) {
                // Clockwise from the way back.
                let mut angle = -turn(n, back, *w);
                if *d == twin {
                    angle = std::f64::consts::TAU;
                } else if angle <= 1e-9 {
                    angle += std::f64::consts::TAU;
                }
                if best.is_none_or(|b| angle < b.0) {
                    best = Some((angle, *d));
                }
            }
            next.insert(*arriving, best.expect("a way on").1);
        }
    }
    let mut cycles: Vec<Vec<Dart>> = Vec::new();
    let mut cycle_of: BTreeMap<Dart, usize> = BTreeMap::new();
    for d in &darts {
        if cycle_of.contains_key(d) {
            continue;
        }
        let mut row = Vec::new();
        let mut at = *d;
        loop {
            if cycle_of.insert(at, cycles.len()).is_some() {
                return Err(refuse(
                    "tolerant.section",
                    "the curves across a face do not cut it into closed parts",
                ));
            }
            row.push(at);
            at = next[&at];
            if at == *d {
                break;
            }
        }
        cycles.push(row);
    }
    let used = darts.iter().map(|d| {
        let p = &pieces[d.piece];
        (d.piece, &*p.curve, p.range)
    });
    let sides = darts.iter().map(|d| d.side()).collect();
    let chart = Arc::new(Chart::new(&read.solid.faces[face], used, sides));
    let group = grouped(&chart, &cycles, &cycle_of)?;
    let mut out: BTreeMap<usize, Region> = BTreeMap::new();
    for (i, cycle) in cycles.iter().enumerate() {
        out.entry(group[i])
            .or_insert_with(|| Region {
                side,
                face,
                loops: Vec::new(),
                points: Vec::new(),
                chart: Some(Arc::clone(&chart)),
            })
            .loops
            .push(cycle.clone());
    }
    // The apex of a cone where a curve ends is a corner of the parts beside it.
    for p in points.iter().filter(|p| !leave.contains_key(p)) {
        let q = vertices[*p].p;
        let seen = chart
            .seen(q)
            .flatten()
            .ok_or_else(|| refuse("tolerant.section", "a corner is in no part of its face"))?;
        let cycle = cycle_of[&Dart {
            piece: seen.0,
            forward: seen.1,
        }];
        out.get_mut(&group[cycle])
            .expect("a region")
            .points
            .push(*p);
    }
    let out: Vec<Region> = out.into_values().collect();
    Ok(out)
}

/// Which cycles bound one region.
///
/// A path across the face stays in one region from one crossing to the next,
/// so the sides that face each other over that stretch bound the same one. A
/// path from one cycle to another finds all it needs: on a surface without a
/// handle, a path that leaves a region through a cycle comes back through the
/// same one. A torus has two ways round, and a path is sent each way.
fn grouped(
    chart: &Chart,
    cycles: &[Vec<Dart>],
    cycle_of: &BTreeMap<Dart, usize>,
) -> Result<Vec<usize>, Refusal> {
    let mut group: Vec<usize> = (0..cycles.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            i = group[i];
        }
        i
    }
    let sides: Vec<Vec<Side>> = cycles
        .iter()
        .map(|cycle| cycle.iter().map(|d| d.side()).collect())
        .collect();
    for row in sides.iter().skip(1) {
        let paths = chart.between(&sides[0], row).ok_or_else(|| {
            refuse(
                "tolerant.section",
                "two boundaries of a face are too close to tell apart",
            )
        })?;
        for path in paths {
            for pair in path.windows(2) {
                let of = |(piece, forward): Side| cycle_of.get(&Dart { piece, forward });
                let (Some(&x), Some(&y)) = (of(pair[0].to), of(pair[1].from)) else {
                    continue;
                };
                let (x, y) = (root(&mut group, x), root(&mut group, y));
                group[x.max(y)] = x.min(y);
            }
        }
    }
    Ok((0..cycles.len()).map(|i| root(&mut group, i)).collect())
}

/// Points inside a region, those with the most room first.
fn points_in(read: &Read<'_>, region: &Region) -> Vec<V> {
    let Some(chart) = &region.chart else {
        return read.points_in(region.face);
    };
    let sides: Vec<Side> = region.loops.iter().flatten().map(|d| d.side()).collect();
    chart.interiors(&sides)
}

/// A point inside a region with the face's normal there.
fn inside_region(read: &Read<'_>, region: &Region) -> Option<(V, V)> {
    let Some(chart) = &region.chart else {
        return read.inside(region.face);
    };
    let sides: Vec<Side> = region.loops.iter().flatten().map(|d| d.side()).collect();
    let q = chart.interior(&sides)?;
    Some((q, read.normal(region.face, q)))
}

/// The Boolean of two solids. Faces keep their origins.
///
/// Each lump of a body is taken by itself, because the lumps of one part may
/// touch each other. Lumps the tool does not join stay lumps.
pub(crate) fn boolean(
    target: &Solid,
    tool: &Solid,
    kind: Kind,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let (targets, tools) = (
        super::write::parts(target, dec)?,
        super::write::parts(tool, dec)?,
    );
    let mut out: Vec<Solid> = Vec::new();
    // Where the two may touch: a few points for each contact.
    let mut near: Vec<Vec<V>> = target
        .touches
        .iter()
        .chain(&tool.touches)
        .map(|p| vec![*p])
        .collect();
    match kind {
        Kind::Subtract => {
            for lump in targets {
                let mut rest = vec![lump];
                for tool in &tools {
                    let mut next = Vec::new();
                    for lump in rest {
                        match pair(&lump, tool, kind, &mut near, dec)? {
                            Outcome::Apart => next.push(lump),
                            Outcome::Empty => {}
                            Outcome::Joined(solid) => {
                                next.extend(super::write::parts(&solid, dec)?)
                            }
                        }
                    }
                    rest = next;
                }
                out.extend(rest);
            }
        }
        Kind::Unite => {
            out = targets;
            for tool in tools {
                let mut whole = tool.clone();
                let mut rest = Vec::new();
                let mut joined = false;
                for lump in out {
                    // The lumps of one body may run into each other. Only those
                    // that meet the tool itself join it, whatever their order.
                    if joined
                        && !matches!(
                            pair(&lump, &tool, kind, &mut Vec::new(), dec)?,
                            Outcome::Joined(_)
                        )
                    {
                        rest.push(lump);
                        continue;
                    }
                    match pair(&lump, &whole, kind, &mut near, dec)? {
                        Outcome::Joined(solid) => {
                            whole = solid;
                            joined = true;
                        }
                        Outcome::Apart | Outcome::Empty => rest.push(lump),
                    }
                }
                rest.push(whole);
                out = rest;
            }
        }
        Kind::Intersect => {
            for lump in &targets {
                for tool in &tools {
                    if let Outcome::Joined(solid) = pair(lump, tool, kind, &mut near, dec)? {
                        out.push(solid);
                    }
                }
            }
        }
    }
    let mut all = Solid::default();
    for lump in &out {
        all.append(lump);
    }
    if all.faces.is_empty() {
        return Err(refuse("tolerant.empty", "nothing is left of the body"));
    }
    near.extend(all.touches.drain(..).map(|p| vec![p]));
    if !near.is_empty() {
        let read = Read::new(&all, dec)?;
        let mut touches: Vec<V> = Vec::new();
        for points in near {
            dec.charge_work(4 * points.len() as u64)?;
            let found = points.into_iter().find(|p| read.touches_itself(*p));
            touches.extend(found.filter(|p| touches.iter().all(|q| dist(*p, *q) > 1e-5)));
        }
        all.touches = touches;
    }
    Ok(all)
}

/// What two lumps make.
enum Outcome {
    /// They share no more than edges and points, so neither changes.
    Apart,
    /// Nothing is left.
    Empty,
    Joined(Solid),
}

/// The Boolean of two lumps.
fn pair(
    target: &Solid,
    tool: &Solid,
    kind: Kind,
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    let mut work = Work::new(target, tool, dec)?;
    if !work.reads[0]
        .bounds
        .grown(JOIN)
        .meets(&work.reads[1].bounds)
    {
        return Ok(if kind == Kind::Intersect {
            Outcome::Empty
        } else {
            Outcome::Apart
        });
    }
    work.touch_vertices(dec)?;
    work.cross_edges(dec)?;
    work.cross_faces(dec)?;
    // The pieces of every edge, then of every curve two faces share.
    let mut parts: [Vec<Vec<usize>>; 2] = [Vec::new(), Vec::new()];
    for side in 0..2 {
        for edge in 0..work.reads[side].solid.edges.len() {
            let cut = work.cut(side, edge);
            parts[side].push(cut);
        }
    }
    work.of_edges = work.pieces.len();
    dec.charge_work(work.pieces.len() as u64)?;
    // Pieces of the two solids that run together become the target's.
    let mut stands: Vec<(usize, bool)> = (0..work.pieces.len()).map(|i| (i, true)).collect();
    let mut by_ends: BTreeMap<[usize; 2], Vec<usize>> = BTreeMap::new();
    let sorted = |[a, b]: [usize; 2]| if a < b { [a, b] } else { [b, a] };
    for piece in parts[0].iter().flatten() {
        by_ends
            .entry(sorted(work.pieces[*piece].ends))
            .or_default()
            .push(*piece);
    }
    let mut shared: BTreeSet<usize> = BTreeSet::new();
    for piece in parts[1].iter().flatten() {
        let p = &work.pieces[*piece];
        let Some(others) = by_ends.get(&sorted(p.ends)) else {
            continue;
        };
        for other in others {
            let q = &work.pieces[*other];
            if let Some(same) = runs_with(p, q) {
                stands[*piece] = (*other, same);
                shared.extend([*piece, *other]);
                break;
            }
        }
    }
    for v in work.starts[0]..work.starts[1] {
        let own = work.stand(v);
        if own < work.starts[0] || work.held[0].iter().any(|held| held.contains(&own)) {
            near.push(vec![work.vertices[own].p]);
        }
    }
    let mut inner: [Vec<BTreeSet<usize>>; 2] =
        std::array::from_fn(|s| vec![BTreeSet::new(); work.reads[s].solid.faces.len()]);
    for side in 0..2 {
        let other = 1 - side;
        for edge in 0..parts[side].len() {
            for &face in &work.lies[side][edge] {
                for &piece in &parts[side][edge] {
                    if shared.contains(&piece) {
                        continue;
                    }
                    let tol = JOIN + work.pieces[piece].tol;
                    let middle = work.pieces[piece].middle();
                    if work.reads[other].place(face, middle, tol) == Place::In {
                        inner[other][face].insert(piece);
                        shared.insert(piece);
                    }
                }
            }
        }
    }
    near.extend(
        shared
            .iter()
            .map(|piece| vec![work.pieces[*piece].middle()]),
    );
    // The vertices on each face: on its boundary and inside it.
    let on: [Vec<BTreeSet<usize>>; 2] = std::array::from_fn(|side| {
        (0..work.reads[side].solid.faces.len())
            .map(|face| {
                let mut all: BTreeSet<usize> = work.held[side][face]
                    .iter()
                    .map(|v| work.stand(*v))
                    .collect();
                for u in work.reads[side].solid.faces[face].loops.iter().flatten() {
                    all.extend(work.paves[side][u.edge].iter().map(|(_, v)| work.stand(*v)));
                }
                all
            })
            .collect()
    });
    // Read once for each face: a point inside it with its normal, if any.
    let mut inside: [Vec<Option<Spot>>; 2] =
        std::array::from_fn(|s| vec![None; work.reads[s].solid.faces.len()]);
    let mut partners: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for a in 0..target.faces.len() {
        for b in 0..tool.faces.len() {
            if !work.reads[0].boxes[a]
                .grown(JOIN)
                .meets(&work.reads[1].boxes[b])
            {
                continue;
            }
            dec.charge_work(10)?;
            for (side, face) in [(0, a), (1, b)] {
                if inside[side][face].is_none() {
                    inside[side][face] = Some(work.reads[side].inside(face));
                }
            }
            let points = [inside[0][a].flatten(), inside[1][b].flatten()];
            if one_surface(&work.reads, a, b, &points) {
                partners.entry((0, a)).or_default().push(b);
                partners.entry((1, b)).or_default().push(a);
                continue;
            }
            let mut both: Vec<usize> = on[0][a].intersection(&on[1][b]).copied().collect();
            let known: Vec<V> = both.iter().map(|v| work.vertices[*v].p).collect();
            let bounds = work.reads[0].boxes[a]
                .overlap(&work.reads[1].boxes[b])
                .grown(1e-3 + 1e-3 * work.reads[1].bounds.size());
            let mut touch = Vec::new();
            let found = sections(
                &target.faces[a].surface,
                &tool.faces[b].surface,
                &bounds,
                &known,
                &mut touch,
                dec,
            )?;
            touch.retain(|p| {
                work.reads[0].place(a, *p, JOIN) != Place::Out
                    && work.reads[1].place(b, *p, JOIN) != Place::Out
            });
            if !touch.is_empty() {
                near.push(touch);
            }
            // Curves of one pair cross each other where the surfaces touch.
            for (i, one) in found.iter().enumerate() {
                for two in &found[i + 1..] {
                    for p in one.crossings(two) {
                        both.push(work.vertex_at(p, 0.0));
                    }
                }
            }
            for s in found {
                let curve = Arc::new(s.curve);
                let period = curve.period();
                let mut at: Vec<(f64, usize)> = Vec::new();
                for &v in &both {
                    let p = work.vertices[v].p;
                    let mut t = curve.project(p, 0.5 * (s.range[0] + s.range[1]));
                    if s.closed && period.is_none() && t >= s.range[1] - 1e-9 {
                        t = s.range[0];
                    }
                    let reach = 10.0 * JOIN + 2.0 * work.vertices[v].tol;
                    if dist(curve.point(t), p) <= reach {
                        at.push((t, v));
                    }
                    // A curve through a cone's apex runs from it and back to
                    // it, and meets it at both ends.
                    at.extend(
                        s.range
                            .into_iter()
                            .filter(|end| !s.closed && curve.length([t, *end]) > 4.0 * reach)
                            .filter(|end| dist(curve.point(*end), p) <= reach)
                            .map(|end| (end, v)),
                    );
                }
                at.sort_by(|a, b| a.0.total_cmp(&b.0));
                at.dedup_by_key(|x| x.1);
                let span = s.range[1] - s.range[0];
                let mut spans: Vec<([f64; 2], [usize; 2])> = at
                    .windows(2)
                    .map(|w| ([w[0].0, w[1].0], [w[0].1, w[1].1]))
                    .collect();
                if s.closed {
                    match (at.first().copied(), at.last().copied()) {
                        (Some(first), Some(last)) => {
                            spans.push(([last.0, first.0 + span], [last.1, first.1]));
                        }
                        _ => {
                            let q = curve.point(s.range[0]);
                            let clear = [0.0, 0.37, 0.71].into_iter().all(|k| {
                                let q = curve.point(s.range[0] + k * span);
                                work.reads[0].place(a, q, JOIN) == Place::In
                                    && work.reads[1].place(b, q, JOIN) == Place::In
                            });
                            if clear {
                                let v = work.vertex_at(q, 0.0);
                                spans.push((s.range, [v, v]));
                            }
                        }
                    }
                }
                // Both ends of a curve at one corner would leave a reader to
                // guess which end an edge from there starts at.
                let twice =
                    !s.closed && at.len() > 1 && at.first().map(|x| x.1) == at.last().map(|x| x.1);
                for (range, ends) in spans {
                    let curve = match &*curve {
                        Curve::Spline(whole) if twice => Arc::new(Curve::Spline(whole.part(range))),
                        _ => Arc::clone(&curve),
                    };
                    let mut pieces = vec![range];
                    // A closed spline has no parameters past its end.
                    if s.closed && period.is_none() && range[1] > s.range[1] + 1e-12 {
                        let v = if (range[0] - s.range[1]).abs() < 1e-9 {
                            pieces = vec![[s.range[0], range[1] - span]];
                            None
                        } else if (range[1] - span - s.range[0]).abs() < 1e-9 {
                            pieces = vec![[range[0], s.range[1]]];
                            None
                        } else {
                            pieces = vec![[range[0], s.range[1]], [s.range[0], range[1] - span]];
                            Some(curve.point(s.range[0]))
                        };
                        if let Some(joint) = v {
                            let keep = |p: V| {
                                work.reads[0].place(a, p, JOIN) == Place::In
                                    && work.reads[1].place(b, p, JOIN) == Place::In
                            };
                            if !keep(joint) {
                                continue;
                            }
                            let v = work.vertex_at(joint, 0.0);
                            for (range, ends) in
                                [(pieces[0], [ends[0], v]), (pieces[1], [v, ends[1]])]
                            {
                                add_section(
                                    &mut work,
                                    &parts,
                                    &mut inner,
                                    [a, b],
                                    &curve,
                                    range,
                                    ends,
                                );
                            }
                            continue;
                        }
                    }
                    add_section(
                        &mut work,
                        &parts,
                        &mut inner,
                        [a, b],
                        &curve,
                        pieces[0],
                        ends,
                    );
                }
            }
        }
    }
    stands.extend((stands.len()..work.pieces.len()).map(|i| (i, true)));
    // Cut the faces.
    let mut all: Vec<Region> = Vec::new();
    for side in 0..2 {
        for (face, f) in work.reads[side].solid.faces.iter().enumerate() {
            let rows: Vec<Vec<Dart>> = f
                .loops
                .iter()
                .map(|row| {
                    row.iter()
                        .flat_map(|u| {
                            let mut run: Vec<Dart> = parts[side][u.edge]
                                .iter()
                                .map(|p| {
                                    let (piece, same) = stands[*p];
                                    Dart {
                                        piece,
                                        forward: u.forward == same,
                                    }
                                })
                                .collect();
                            if !u.forward {
                                run.reverse();
                            }
                            run
                        })
                        .collect()
                })
                .filter(|row: &Vec<Dart>| !row.is_empty())
                .collect();
            let across: Vec<usize> = inner[side][face].iter().copied().collect();
            dec.charge_work(1 + 4 * across.len() as u64)?;
            let shift = if side == 0 { 0 } else { work.starts[0] };
            let points: Vec<usize> = f.points.iter().map(|p| work.stand(p + shift)).collect();
            all.extend(regions(
                &work.reads[side],
                side,
                face,
                &rows,
                &across,
                &work.pieces,
                &work.vertices,
                &points,
            )?);
        }
    }
    let classes = classify(&work, &all, &partners, &shared, dec)?;
    // Bodies with nothing in each other stay as they are, whether or not
    // they touch. A union also joins them where they share part of a face.
    let meet = classes.iter().any(|class| match kind {
        Kind::Unite => *class != Class::Out,
        Kind::Subtract | Kind::Intersect => matches!(class, Class::In | Class::Along),
    });
    if !meet {
        // Surfaces that share a curve go through each other there, so a piece
        // of one inside both faces means that a part of the cut is missing.
        if work.pieces.len() > work.of_edges {
            return Err(refuse(
                "tolerant.section",
                "the curves two faces share do not cut either of them",
            ));
        }
        return Ok(if kind == Kind::Intersect {
            Outcome::Empty
        } else {
            Outcome::Apart
        });
    }
    // Keep what the operation keeps.
    let mut out = Solid {
        vertices: work.vertices.clone(),
        edges: work
            .pieces
            .iter()
            .map(|p| Edge {
                curve: Arc::clone(&p.curve),
                range: p.range,
                ends: p.ends,
                tol: p.tol,
            })
            .collect(),
        ..Solid::default()
    };
    for (region, class) in all.iter().zip(&classes) {
        let keep = match (kind, region.side, class) {
            (Kind::Unite, _, Class::Out)
            | (Kind::Unite | Kind::Intersect, 0, Class::Along)
            | (Kind::Subtract, 0, Class::Out | Class::Against)
            | (Kind::Intersect, _, Class::In) => Some(true),
            (Kind::Subtract, 1, Class::In) => Some(false),
            _ => None,
        };
        let Some(as_is) = keep else { continue };
        let source = &work.reads[region.side].solid.faces[region.face];
        let mut face = Face {
            loops: region
                .loops
                .iter()
                .flat_map(|row| simple_loops(row, &work.pieces))
                .map(|row| {
                    row.iter()
                        .map(|d| Use {
                            edge: d.piece,
                            forward: d.forward,
                        })
                        .collect()
                })
                .collect(),
            points: region.points.clone(),
            ..source.clone()
        };
        if !as_is {
            face.same = !face.same;
            for row in &mut face.loops {
                row.reverse();
                for u in row {
                    u.forward = !u.forward;
                }
            }
        }
        out.faces.push(face);
    }
    if out.faces.is_empty() {
        return Ok(Outcome::Empty);
    }
    out.part_edges();
    out.part_vertices();
    out.check_closed().map_err(|why| {
        refuse(
            "tolerant.section",
            format!("the parts of the two bodies do not close into a solid: {why}"),
        )
    })?;
    out.join_edges();
    out.compact();
    out.measure(&|_| true, dec)?;
    // The rule for the corners of the two bodies holds for the new ones too.
    out.join_corners(JOIN);
    seams(&mut out, dec)?;
    out.compact();
    // A Boolean moves nothing and fits its new edges closely, so its result
    // is about as tight as the bodies were. A wider gap is a mistake here.
    let (before, after) = (target.tolerance().max(tool.tolerance()), out.tolerance());
    if after > 4.0 * before + 10.0 * JOIN {
        return Err(refuse(
            "tolerant.section",
            format!("an edge of the result leaves its face by {after:.1e} mm"),
        ));
    }
    Ok(Outcome::Joined(out))
}

/// Cuts a boundary that comes back to a corner into boundaries that touch
/// there, as OpenCASCADE's `BOPAlgo_WireSplitter` does. A boundary with a seam
/// goes along it both ways and is one.
fn simple_loops(row: &[Dart], pieces: &[Piece]) -> Vec<Vec<Dart>> {
    let ways: BTreeSet<Dart> = row.iter().copied().collect();
    let seam = |d: &Dart| {
        ways.contains(&Dart {
            piece: d.piece,
            forward: !d.forward,
        })
    };
    if row.iter().any(seam) {
        return vec![row.to_vec()];
    }
    let mut out = Vec::new();
    let mut path: Vec<Dart> = Vec::new();
    for d in row {
        path.push(*d);
        let end = ends(pieces, *d)[1];
        if let Some(start) = path.iter().position(|d| ends(pieces, *d)[0] == end) {
            out.push(path.split_off(start));
        }
    }
    out
}

/// Whether a piece runs along another from end to end, and if so whether both
/// go the same way.
fn runs_with(p: &Piece, q: &Piece) -> Option<bool> {
    if p.ends != q.ends && p.ends != [q.ends[1], q.ends[0]] {
        return None;
    }
    let reach = JOIN * 4.0 + p.tol + q.tol;
    let near = [0.3, 0.5, 0.7].into_iter().all(|s| {
        let at = p.curve.point(p.range[0] + s * (p.range[1] - p.range[0]));
        let t = q.curve.project(at, 0.5 * (q.range[0] + q.range[1]));
        let t = t.clamp(q.range[0], q.range[1]);
        dist(q.curve.point(t), at) <= reach
    });
    near.then(|| {
        if p.ends[0] == p.ends[1] {
            let (a, b) = (
                p.curve.tangent(p.range[0]).unwrap_or([0.0; 3]),
                q.curve
                    .tangent(q.curve.project(p.curve.point(p.range[0]), q.range[0]))
                    .unwrap_or([0.0; 3]),
            );
            dot(a, b) > 0.0
        } else {
            p.ends == q.ends
        }
    })
}

/// Adds one piece of a shared curve to both faces, where it is inside both.
/// Where an edge already runs there, such as the seam of a drill in a wall it
/// halves, the edge's own piece is the shared one: two pieces in one place
/// have no order round their ends.
fn add_section(
    work: &mut Work<'_>,
    parts: &[Vec<Vec<usize>>; 2],
    inner: &mut [Vec<BTreeSet<usize>>; 2],
    [a, b]: [usize; 2],
    curve: &Arc<Curve>,
    range: [f64; 2],
    ends: [usize; 2],
) {
    if range[1] - range[0] <= 0.0 {
        return;
    }
    let piece = Piece {
        curve: Arc::clone(curve),
        range,
        ends,
        tol: 0.0,
    };
    if piece.length() <= 2.0 * JOIN {
        return;
    }
    let middle = piece.middle();
    let reach = CONTACT;
    if work.reads[0].place(a, middle, reach) == Place::In
        && work.reads[1].place(b, middle, reach) == Place::In
    {
        let there = inner[0][a]
            .iter()
            .chain(&inner[1][b])
            .copied()
            .find(|i| runs_with(&piece, &work.pieces[*i]).is_some());
        let own = there.unwrap_or(work.pieces.len());
        if there.is_none() {
            work.pieces.push(piece);
        }
        for (side, face) in [(0, a), (1, b)] {
            // A face's own boundary, a seam too, cuts it as it is.
            let bounds = work.reads[side].solid.faces[face]
                .loops
                .iter()
                .flatten()
                .any(|u| parts[side][u.edge].contains(&own));
            if !bounds {
                inner[side][face].insert(own);
            }
        }
    }
}

/// Whether a point is on a solid's boundary, within the distance of a contact.
fn on_boundary(read: &Read<'_>, p: V) -> bool {
    (0..read.solid.faces.len()).any(|face| {
        read.boxes[face].grown(CONTACT).holds(p)
            && read.solid.faces[face].surface.foot(p, None).signed.abs() <= CONTACT
            && read.place(face, p, CONTACT) != Place::Out
    })
}

/// The side of the other solid each region is on. Regions that share an edge
/// the other solid's boundary does not reach are on one side.
fn classify(
    work: &Work<'_>,
    all: &[Region],
    partners: &BTreeMap<(usize, usize), Vec<usize>>,
    shared: &BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<Vec<Class>, Refusal> {
    let mut classes: Vec<Option<Class>> = vec![None; all.len()];
    for (i, region) in all.iter().enumerate() {
        let Some(others) = partners.get(&(region.side, region.face)) else {
            continue;
        };
        let read = &work.reads[region.side];
        let Some((p, n)) = inside_region(read, region) else {
            return Err(refuse(
                "tolerant.side",
                "a part of a face is too thin to place",
            ));
        };
        for &other in others {
            if work.reads[1 - region.side].place(other, p, 0.0) == Place::In {
                let m = work.reads[1 - region.side].normal(other, p);
                classes[i] = Some(if dot(n, m) > 0.0 {
                    Class::Along
                } else {
                    Class::Against
                });
                break;
            }
        }
    }
    let mut group: Vec<usize> = (0..all.len()).collect();
    fn root(group: &mut [usize], mut i: usize) -> usize {
        while group[i] != i {
            group[i] = group[group[i]];
            i = group[i];
        }
        i
    }
    let mut first: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let cut: BTreeSet<usize> = work
        .pieces
        .iter()
        .enumerate()
        .filter(|(i, _)| shared.contains(i) || *i >= work.of_edges)
        .map(|(i, _)| i)
        .collect();
    for (i, region) in all.iter().enumerate() {
        if classes[i].is_some() {
            continue;
        }
        for d in region.loops.iter().flatten() {
            if cut.contains(&d.piece) {
                continue;
            }
            match first.get(&(region.side, d.piece)) {
                Some(&other) => {
                    let (a, b) = (root(&mut group, other), root(&mut group, i));
                    group[a.max(b)] = a.min(b);
                }
                None => {
                    first.insert((region.side, d.piece), i);
                }
            }
        }
    }
    let mut known: BTreeMap<usize, Class> = BTreeMap::new();
    for i in 0..all.len() {
        if classes[i].is_some() {
            continue;
        }
        let r = root(&mut group, i);
        let class = match known.get(&r) {
            Some(class) => *class,
            None => {
                let mut found = None;
                let mut last = None;
                for j in i..all.len() {
                    if classes[j].is_some() || root(&mut group, j) != r {
                        continue;
                    }
                    let region = &all[j];
                    let read = &work.reads[region.side];
                    let other = &work.reads[1 - region.side];
                    // Two walls that touch share a line, and a point of it
                    // says nothing of the rest.
                    let Some(p) = points_in(read, region)
                        .into_iter()
                        .find(|p| !on_boundary(other, *p))
                    else {
                        continue;
                    };
                    if !other.bounds.grown(1e-6).holds(p) {
                        found = Some(Class::Out);
                        break;
                    }
                    match other.contains(p, dec) {
                        Ok(inside) => {
                            found = Some(if inside { Class::In } else { Class::Out });
                            break;
                        }
                        Err(error) if error.code == "tolerant.side" => last = Some(error),
                        Err(error) => return Err(error),
                    }
                }
                let class = found.ok_or_else(|| {
                    last.unwrap_or_else(|| {
                        refuse("tolerant.side", "a part of a face is too thin to place")
                    })
                })?;
                known.insert(r, class);
                class
            }
        };
        classes[i] = Some(class);
    }
    Ok(classes.into_iter().map(|c| c.expect("a class")).collect())
}
