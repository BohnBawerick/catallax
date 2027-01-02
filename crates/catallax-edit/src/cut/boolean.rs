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

use crate::close::{
    CONTACT, CORNER_LEAN, CORNER_RUNS_ON, FIT_STRAY, JOIN, KNOWN_TO, ROUND_JOINT, SECTION_APART,
    STRIP_SLACK,
};
use catallax_numbers::{Decider, Refusal};

use crate::chart::{Chart, Side};
use crate::check;
use crate::geom::{
    Bounds, Curve, Frame, Surface, V, along, cross, dist, dot, mul, norm, sub, unit,
};
use crate::meet::apart::{Border, meeting};
use crate::meet::bound::agree;
use crate::meet::roots;
use crate::meet::section::{Held, Section, Shared, lies_in, sections, sections_known_to};
use crate::seam::seams;
use crate::solid::{Chords, Edge, Face, Place, Read, Solid, Use, Vertex, refuse, tangential, turn};

use super::paving::Paving;

mod arrange;
pub mod halves;
mod lines;
pub(crate) use arrange::{Arranged, Known, Stay, arrange};
pub use halves::halves;
pub(crate) use lines::{Line, Parted, Stretch, Whole, parted};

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

/// The widest contact that one corner may stand for, on bodies of a size. Two
/// faces that bend from each other by a radius `r` keep within a touch over a
/// width of `sqrt(8 * r * CONTACT)`. Faces that agree over more than that for
/// the size of the bodies share an area, and an area is no corner.
fn widest_corner(size: f64) -> f64 {
    (8.0 * size * CONTACT).sqrt()
}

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
        self.curve.length(self.range)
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

/// A face of the other solid whose surface an edge lies in, and the stretch of
/// the edge that does.
type Lie = (usize, [f64; 2]);

struct Work<'a> {
    reads: [Read<'a>; 2],
    /// The corners of both solids, then the ones made here.
    paving: Paving,
    /// The first vertex of the tool, and the first one made here.
    starts: [usize; 2],
    /// Points on each edge: the parameter and the vertex.
    paves: [Vec<Vec<(f64, usize)>>; 2],
    /// Vertices inside each face of either solid.
    held: [Vec<BTreeSet<usize>>; 2],
    /// Faces of the other solid whose surface each edge lies in, and the
    /// stretch of the edge that does.
    lies: [Vec<Vec<Lie>>; 2],
    /// Edges that were not asked whether they meet a face of the other solid,
    /// since a sheet rests on a face beside them: by the edge's side, the edge
    /// and that face.
    unasked: BTreeSet<[usize; 3]>,
    /// Whether an edge that crosses another beside one of its faces goes
    /// through that face at the same corner. See [`as_loose`].
    loose: bool,
    /// Where an edge of each solid cross, if `loose`: the two edges, the
    /// corner there, and how far beside it either may go through the faces of
    /// the other.
    crossed: Vec<([usize; 2], usize, f64)>,
    /// Where an edge goes through a face of the other solid: the edge's
    /// side, the edge and that face, and the corner there.
    through: BTreeSet<([usize; 3], usize)>,
    /// How deep a face of one body goes into the other before it goes
    /// through it: what the two bodies' edges and faces are off by, and no
    /// less than any file is known to.
    least: f64,
    pieces: Vec<Piece>,
    /// How many of the pieces are pieces of edges; the rest are of curves
    /// two faces share.
    of_edges: usize,
    /// The faces of the other solid that go through a face along a piece of
    /// a shared curve: by the face's side, the face and the piece.
    passes: BTreeMap<[usize; 3], BTreeSet<usize>>,
    /// The pieces along which two faces only touch.
    touching: BTreeSet<usize>,
}

/// How deep a face of one solid goes into a face of another before it goes
/// through it: what the two solids' edges and faces are off by, and no less
/// than any file is known to. Under it the two touch, and have one corner
/// there; over it they cross, and have two.
fn known_to(target: &Solid, tool: &Solid) -> f64 {
    let loose = |s: &Solid| {
        let edges = s.edges().iter().map(|e| e.tol);
        edges
            .chain(s.faces().iter().map(|f| f.tol))
            .fold(0.0, f64::max)
    };
    (loose(target) + loose(tool)).clamp(KNOWN_TO, CONTACT)
}

impl<'a> Work<'a> {
    fn new(
        target: &'a Solid,
        tool: &'a Solid,
        corners: Corners,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let reads = [Read::new(target, dec)?, Read::new(tool, dec)?];
        let mut vertices = zones(target, corners);
        let start = vertices.len();
        vertices.extend(zones(tool, corners));
        let made = vertices.len();
        let solids = [target, tool];
        let shift = [0, start];
        Ok(Self {
            paves: std::array::from_fn(|s| {
                solids[s]
                    .edges()
                    .iter()
                    .map(|e| {
                        vec![
                            (e.range[0], e.ends[0] + shift[s]),
                            (e.range[1], e.ends[1] + shift[s]),
                        ]
                    })
                    .collect()
            }),
            held: std::array::from_fn(|s| vec![BTreeSet::new(); solids[s].faces().len()]),
            lies: std::array::from_fn(|s| vec![Vec::new(); solids[s].edges().len()]),
            unasked: BTreeSet::new(),
            loose: false,
            crossed: Vec::new(),
            through: BTreeSet::new(),
            least: known_to(target, tool),
            starts: [start, made],
            pieces: Vec::new(),
            of_edges: 0,
            passes: BTreeMap::new(),
            touching: BTreeSet::new(),
            reads,
            paving: Paving::of(vertices),
        })
    }

    /// How deep an edge that is found within `reach` goes into a face before
    /// it goes through it: what the two bodies are known to, and for a loose
    /// edge what it is off by.
    fn known_to(&self, reach: f64) -> f64 {
        self.least.max(2.0 * (reach - JOIN))
    }

    /// Puts a vertex on an edge, unless it is on it already.
    fn pave(&mut self, side: usize, edge: usize, t: f64, v: usize) {
        let e = &self.reads[side].solid.edges()[edge];
        self.paving
            .pave(&mut self.paves[side][edge], t, v, || e.curve.point(t));
    }

    fn edge_tol(&self, side: usize, edge: usize) -> f64 {
        self.reads[side].solid.edges()[edge].tol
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
            let loose = self.reads[other].solid.tolerance();
            for v in self.vertices_of(side) {
                let p = self.paving.vertices[v].p;
                let own = self.paving.vertices[v].tol;
                if !self.reads[other].bounds.grown(JOIN + own + loose).holds(p) {
                    continue;
                }
                dec.charge_work(2)?;
                if side == 1 {
                    for w in self.vertices_of(0) {
                        let q = self.paving.vertices[w];
                        if dist(q.p, p) <= JOIN + own + q.tol {
                            self.paving.join(w, v);
                            break;
                        }
                    }
                }
                for edge in 0..self.reads[other].solid.edges().len() {
                    let reach = JOIN + own + self.edge_tol(other, edge);
                    if !self.reads[other].chords[edge].bounds.grown(reach).holds(p) {
                        continue;
                    }
                    let near = self.reads[other].nearest_on(edge, p);
                    if near.gap > reach {
                        continue;
                    }
                    let ends = self.reads[other].solid.edges()[edge].ends;
                    let shift = if other == 0 { 0 } else { self.starts[0] };
                    let closed = ends[0] == ends[1];
                    let by_end = near.end.map(|k| ends[k] + shift);
                    match by_end {
                        Some(w) if closed || dist(self.paving.vertices[w].p, p) <= reach => {
                            self.paving.join(w, v);
                        }
                        _ => {
                            let near_end = (0..2).find(|k| {
                                dist(self.paving.vertices[ends[*k] + shift].p, p) <= reach
                            });
                            match near_end {
                                Some(k) => self.paving.join(ends[k] + shift, v),
                                None => self.pave(other, edge, near.t, v),
                            }
                        }
                    }
                }
                for face in 0..self.reads[other].solid.faces().len() {
                    let reach = JOIN + own;
                    if !self.reads[other].boxes[face].grown(reach).holds(p) {
                        continue;
                    }
                    let foot = self.reads[other].solid.faces()[face].surface.foot(p, None);
                    if foot.signed.abs() <= reach
                        && self.reads[other].place(face, p, reach) == Place::In
                    {
                        let v = self.paving.stand(v);
                        self.held[other][face].insert(v);
                    }
                }
            }
        }
        Ok(())
    }

    /// Edges that cross edges of the other solid.
    fn cross_edges(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        for a in 0..self.reads[0].solid.edges().len() {
            for b in 0..self.reads[1].solid.edges().len() {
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
                            &self.reads[0].solid.edges()[a],
                            &self.reads[1].solid.edges()[b],
                            start,
                            reach,
                        ) {
                            found.push(at);
                        }
                    }
                }
                let edges = [
                    &self.reads[0].solid.edges()[a],
                    &self.reads[1].solid.edges()[b],
                ];
                // The points of both so far, and the closest crossing first.
                let mut met: Vec<f64> = self.paves[0][a]
                    .iter()
                    .filter(|(_, v)| {
                        let v = self.paving.stand(*v);
                        self.paves[1][b]
                            .iter()
                            .any(|(_, w)| self.paving.stand(*w) == v)
                    })
                    .map(|(s, _)| *s)
                    .collect();
                let gap =
                    |at: &[f64; 2]| dist(edges[0].curve.point(at[0]), edges[1].curve.point(at[1]));
                found.sort_by(|x, y| gap(x).total_cmp(&gap(y)));
                found.retain(|[s, _]| {
                    let turn = edges[0].curve.period();
                    let turn = turn.filter(|_| edges[0].ends[0] == edges[0].ends[1]);
                    let beside = |range| {
                        along_edge(
                            &edges[0].curve,
                            range,
                            &self.reads[1],
                            b,
                            reach.max(CONTACT),
                        )
                    };
                    let new = !met.iter().any(|m| one_contact(*s, *m, turn, beside));
                    if new {
                        met.push(*s);
                    }
                    new
                });
                for [s, t] in found {
                    let p = self.reads[0].solid.edges()[a].curve.point(s);
                    let q = self.reads[1].solid.edges()[b].curve.point(t);
                    let v = self
                        .paving
                        .vertex_at(crate::geom::mid(p, q), 0.5 * dist(p, q));
                    self.pave(0, a, s, v);
                    self.pave(1, b, t, v);
                    if !self.loose {
                        continue;
                    }
                    // Each edge is off its own faces by its tolerance, so the
                    // other goes through those faces that far beside the
                    // corner, and farther the more it runs along the edge.
                    let sine = match (edges[0].curve.tangent(s), edges[1].curve.tangent(t)) {
                        (Some(u), Some(w)) => norm(cross(u, w)),
                        _ => 1.0,
                    };
                    let loose = edges[0].tol.max(edges[1].tol) / sine.max(CORNER_LEAN);
                    self.crossed.push(([a, b], v, loose));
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
    ///
    /// A strip meets a face it is `settled` with only along edges that are `on`
    /// the body. So no edge of that face meets it anywhere else, and neither
    /// does another edge of the strip meet the face. Both only come near it,
    /// and where, no reading could tell.
    fn cross_faces(&mut self, sheet: Option<&Sheet>, dec: &mut Decider) -> Result<(), Refusal> {
        let mut found: Vec<(f64, [usize; 3], roots::Hit)> = Vec::new();
        for side in 0..2 {
            let other = 1 - side;
            for edge in 0..self.reads[side].solid.edges().len() {
                let reach = JOIN + self.edge_tol(side, edge);
                let bounds = self.reads[side].chords[edge].bounds.grown(reach);
                if !bounds.meets(&self.reads[other].bounds) {
                    continue;
                }
                for face in 0..self.reads[other].solid.faces().len() {
                    if !bounds.meets(&self.reads[other].boxes[face]) {
                        continue;
                    }
                    let known = self.reads[side].users[edge].iter().any(|(own, _)| {
                        let [a, b] = if side == 0 {
                            [*own, face]
                        } else {
                            [face, *own]
                        };
                        sheet.is_some_and(|sheet| {
                            sheet.known(self.reads[0].solid, a, b)
                                && (side == 0 || !sheet.on.contains(&edge))
                        })
                    });
                    let gone = sheet.is_some_and(|sheet| {
                        if side == 0 {
                            let mut users = self.reads[0].users[edge].iter();
                            users.all(|(own, _)| sheet.replaces(*own))
                        } else {
                            sheet.replaces(face) && !sheet.on.contains(&edge)
                        }
                    });
                    if known {
                        self.unasked.insert([side, edge, face]);
                    }
                    if known || gone {
                        continue;
                    }
                    dec.charge_work(1)?;
                    // An edge of a face lies in the same surface carried on, all
                    // of it. No search is needed to say so.
                    let same = self.reads[side].users[edge].iter().any(|(own, _)| {
                        let [a, b] = if side == 0 {
                            [*own, face]
                        } else {
                            [face, *own]
                        };
                        sheet.is_some_and(|sheet| {
                            !sheet.faces.is_empty() && sheet.continues(self.reads[0].solid, a, b)
                        })
                    });
                    if same {
                        let range = self.reads[side].solid.edges()[edge].range;
                        self.lies[side][edge].push((face, range));
                        continue;
                    }
                    let e = &self.reads[side].solid.edges()[edge];
                    let surface = &self.reads[other].solid.faces()[face].surface;
                    let known = self.known_to(reach);
                    let hits =
                        roots::crossings_known_to(&e.curve, e.range, surface, reach, known, dec)?;
                    // An edge lies in a face where one stretch covers all of it.
                    // One no longer than the reach keeps within it of any face
                    // it has an end on, and that says nothing: of such an edge
                    // its own middle is asked.
                    let small = e.ends[0] != e.ends[1] && short(&e.curve, e.range, reach);
                    let all = |hit: &roots::Hit| {
                        hit.covers(e.range) && (!small || lying(&e.curve, e.range, surface, reach))
                    };
                    if hits.iter().any(all) {
                        self.lies[side][edge].push((face, e.range));
                        continue;
                    }
                    for hit in hits {
                        // It may lie there over a part. Both ends of the part
                        // are points of it.
                        if lying(&e.curve, hit.over, surface, reach) {
                            self.lies[side][edge].push((face, hit.over));
                            for t in hit.over {
                                let end = roots::Hit {
                                    t,
                                    through: true,
                                    over: hit.over,
                                };
                                found.push((f64::INFINITY, [side, edge, face], end));
                            }
                            continue;
                        }
                        let normal = surface.foot(e.curve.point(hit.t), None).normal;
                        let steep = e.curve.tangent(hit.t).map_or(0.0, |t| dot(t, normal).abs());
                        found.push((steep, [side, edge, face], hit));
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        for (steep, [side, edge, face], hit) in found {
            let other = 1 - side;
            let reach = JOIN + self.edge_tol(side, edge);
            let e = &self.reads[side].solid.edges()[edge];
            let curve = Arc::clone(&e.curve);
            let turn = curve.period().filter(|_| e.ends[0] == e.ends[1]);
            let surface = Arc::clone(&self.reads[other].solid.faces()[face].surface);
            // An edge that touches is within its tolerance over a stretch, and
            // the corner is where it is nearest: two rims that touch must not
            // meet again beside their corner.
            let mut hit = hit;
            if steep.is_finite()
                && !hit.through
                && let Some(t) = roots::turn_in(&curve, hit.over, e.range, &surface)
            {
                hit.t = t;
            }
            let p = curve.point(hit.t);
            let known = self.known_to(reach);
            let mut near = None;
            for (t, v) in &self.paves[side][edge] {
                let v = self.paving.stand(*v);
                let mut failed = None;
                // An edge that goes through a face twice, at places far enough
                // apart for the two curves the faces share there, has two
                // corners where it leaves the face between them by more than
                // the two are known to. Any other two meetings are one
                // contact where the edge keeps within a touch between them.
                let twice = hit.through
                    && self
                        .through
                        .iter()
                        .any(|(key, w)| *key == [side, edge, face] && self.paving.stand(*w) == v)
                    && dist(self.paving.vertices[v].p, p)
                        > 2.0 * SECTION_APART + self.paving.vertices[v].tol;
                let within = if twice {
                    known.min(reach.max(CONTACT))
                } else {
                    reach.max(CONTACT)
                };
                let gap = dist(self.paving.vertices[v].p, p);
                // One corner (`BOPTools_AlgoTools::MakeNewVertex`).
                let beside = self.crossed.iter().any(|(edges, w, loose)| {
                    let users = &self.reads[other].users[edges[other]];
                    edges[side] == edge
                        && self.paving.stand(*w) == v
                        && gap <= reach + loose
                        && users.iter().any(|(own, _)| *own == face)
                });
                if beside {
                    self.paving.widen(v, gap);
                }
                if gap <= reach + self.paving.vertices[v].tol
                    || steep.is_finite()
                        && one_contact(hit.t, *t, turn, |range| {
                            along_surface(&curve, range, &surface, within, dec).unwrap_or_else(
                                |refusal| {
                                    failed = Some(refusal);
                                    false
                                },
                            )
                        })
                {
                    near = Some(v);
                    break;
                }
                if let Some(refusal) = failed {
                    return Err(refusal);
                }
            }
            let place = self.reads[other].place(face, p, reach);
            // An edge that touches a face from one side is a point of both:
            // the faces beside the edge cross the other one along curves that
            // end or turn there. Where it touches the face's own edge, two
            // edges touch, and the point is a corner of both: a boundary that
            // passes one point twice has a corner there, and two boundaries of
            // one face that touch share one (Hoffmann, "Geometric and Solid
            // Modeling", 1989, chapter 2).
            if place == Place::Out {
                continue;
            }
            let v = match near {
                Some(v) => v,
                None => {
                    let v = self.paving.vertex_at(p, 0.0);
                    self.pave(side, edge, hit.t, v);
                    // The edge may be this far off the curve the faces share.
                    let loose = self.edge_tol(side, edge);
                    self.paving.widen(v, loose);
                    v
                }
            };
            if hit.through && steep.is_finite() {
                self.through.insert(([side, edge, face], v));
            }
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

    /// Cuts an edge that a sheet has from the body in the same places on both.
    /// Each was read against the faces of the other side only, and a face of the
    /// sheet may go through the edge that the sheet itself starts from.
    fn share_edges(&mut self) {
        let mut own: BTreeMap<*const Curve, Vec<usize>> = BTreeMap::new();
        for (i, e) in self.reads[0].solid.edges().iter().enumerate() {
            own.entry(Arc::as_ptr(&e.curve)).or_default().push(i);
        }
        for b in 0..self.reads[1].solid.edges().len() {
            let e = &self.reads[1].solid.edges()[b];
            for &a in own.get(&Arc::as_ptr(&e.curve)).into_iter().flatten() {
                for [from, to] in [[(0, a), (1, b)], [(1, b), (0, a)]] {
                    let [low, high] = self.reads[to.0].solid.edges()[to.1].range;
                    for (t, v) in self.paves[from.0][from.1].clone() {
                        if t > low && t < high {
                            self.pave(to.0, to.1, t, v);
                        }
                    }
                }
            }
        }
    }

    /// Cuts an edge at its paves: its pieces in the order of its parameter.
    fn cut(&mut self, side: usize, edge: usize) -> Vec<usize> {
        let mut paves: Vec<(f64, usize)> = self.paves[side][edge]
            .iter()
            .map(|(t, v)| (*t, self.paving.stand(*v)))
            .collect();
        paves.sort_by(|a, b| a.0.total_cmp(&b.0));
        let e = &self.reads[side].solid.edges()[edge];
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

/// The corners of a solid, each with a tolerance that also covers the point at
/// which its own faces meet.
///
/// A corner's tolerance reaches the ends of its edges. Where a corner is loose,
/// its faces and the lines they share still go on to meet at one point, beside
/// the corner and possibly farther from it than any edge ends: three square
/// walls that are each 1 off a corner leave edges that end 1.41 from it, and
/// meet 1.73 from it. An edge of another body that lies in two of the faces
/// goes through the third there, and that is the corner and no second one.
///
/// Surfaces that touch come together anywhere along their contact, so a point far
/// along it says nothing of the corner, and held corners do not go there. Surfaces
/// that cross at a shallow angle meet as far off, and that is their corner. Which
/// of the two it is shows in what can be built: a judged Boolean holds its corners
/// back first, and takes the meeting point where that is refused.
fn zones(solid: &Solid, corners: Corners) -> Vec<Vertex> {
    let mut out = solid.vertices().to_vec();
    if out.iter().all(|v| v.tol <= JOIN) {
        return out;
    }
    let mut faces: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); out.len()];
    let mut beside: Vec<f64> = vec![f64::INFINITY; out.len()];
    for (i, face) in solid.faces().iter().enumerate() {
        for u in face.loops.iter().flatten() {
            let [a, b] = solid.edges()[u.edge].ends;
            faces[a].insert(i);
            faces[b].insert(i);
            if a != b {
                let long = dist(solid.vertices()[a].p, solid.vertices()[b].p);
                beside[a] = beside[a].min(long);
                beside[b] = beside[b].min(long);
            }
        }
    }
    let mut bounds = Bounds::EMPTY;
    for v in solid.vertices() {
        bounds.take(v.p);
    }
    let widest = widest_corner(bounds.size());
    for (i, v) in out.iter_mut().enumerate().filter(|(_, v)| v.tol > JOIN) {
        let surfaces = faces[i].iter().map(|face| &*solid.faces()[*face].surface);
        // Not half way to the next corner: that one is another place.
        if let Some(p) = common_point(surfaces.collect(), v.p, corners == Corners::Smooth)
            && dist(p, v.p) < 0.5 * beside[i]
            && (corners == Corners::Met || dist(p, v.p) <= v.tol + widest)
        {
            v.tol = v.tol.max(dist(p, v.p));
        }
    }
    out
}

/// The point nearest another at which surfaces meet: Gauss-Newton steps on
/// their distances, each the shortest that does. `None` where they come to no
/// common point.
///
/// With `smooth`, surfaces that run on into each other fix only the height over
/// them. Where two of them cross is an accident of their last digits, and may be
/// millimetres away.
fn common_point(surfaces: Vec<&Surface>, start: V, smooth: bool) -> Option<V> {
    let mut p = start;
    for _ in 0..20 {
        let mut rows = [[0.0; 3]; 3];
        let mut rhs = [0.0; 3];
        let mut apart: Vec<V> = Vec::new();
        for surface in &surfaces {
            let foot = surface.foot(p, None);
            if foot.border {
                return None;
            }
            let own = apart.iter().fold(foot.normal, |rest, n| {
                along(rest, *n, -dot(foot.normal, *n))
            });
            if norm(own) > CORNER_RUNS_ON {
                apart.extend(unit(own));
            }
            for i in 0..3 {
                rhs[i] -= foot.normal[i] * foot.signed;
                for (j, x) in rows[i].iter_mut().enumerate() {
                    *x += foot.normal[i] * foot.normal[j];
                }
            }
        }
        // Along what the surfaces share there is nothing to say.
        for (i, row) in rows.iter_mut().enumerate() {
            row[i] += 1e-9;
            for (j, x) in row.iter_mut().enumerate().filter(|_| smooth) {
                let shared = f64::from(i == j) - apart.iter().map(|n| n[i] * n[j]).sum::<f64>();
                *x += shared;
            }
        }
        let step = solve(rows, rhs)?;
        p = crate::geom::add(p, step);
        if norm(step) <= 1e-3 * JOIN {
            let far = |s: &&Surface| s.foot(p, None).signed.abs();
            return (surfaces.iter().map(far).fold(0.0, f64::max) <= JOIN).then_some(p);
        }
    }
    None
}

/// Three equations in three unknowns.
fn solve(m: [[f64; 3]; 3], rhs: V) -> Option<V> {
    let columns = [
        crate::geom::cross(m[1], m[2]),
        crate::geom::cross(m[2], m[0]),
        crate::geom::cross(m[0], m[1]),
    ];
    let det = dot(m[0], columns[0]);
    (det.abs() > 0.0)
        .then(|| std::array::from_fn(|i| (0..3).map(|k| columns[k][i] * rhs[k]).sum::<f64>() / det))
}

/// Whether a stretch of a curve that keeps near a surface lies in it. A curve
/// that only touches the surface leaves the middle of the stretch at least as
/// fast as a cube does.
fn lying(curve: &Curve, [from, to]: [f64; 2], surface: &Surface, reach: f64) -> bool {
    to > from
        && [0.25, 0.375, 0.5, 0.625, 0.75].into_iter().all(|s| {
            let foot = surface.foot(curve.point(from + s * (to - from)), None);
            foot.signed.abs() <= reach / 16.0
        })
}

/// Whether a stretch of a curve is no longer than a distance: every point of it
/// is within that of its start.
fn short(curve: &Curve, [from, to]: [f64; 2], reach: f64) -> bool {
    let start = curve.point(from);
    (1..=8).all(|k| dist(curve.point(from + f64::from(k) / 8.0 * (to - from)), start) <= reach)
}

/// Whether a curve stays near something from one parameter to another. A curve
/// that touches at an angle of nothing is within the tolerance over a stretch,
/// and the whole stretch is one contact. `turn` is the period of a closed edge.
fn one_contact(
    from: f64,
    to: f64,
    turn: Option<f64>,
    mut near: impl FnMut([f64; 2]) -> bool,
) -> bool {
    let mut all = |to: f64| near([from.min(to), from.max(to)]);
    all(to) || turn.is_some_and(|turn| all(to + turn) || all(to - turn))
}

/// Whether a stretch of a curve keeps within a distance of an edge, read at
/// steps a few times that distance long, the coarsest first.
fn along_edge(curve: &Curve, [from, to]: [f64; 2], read: &Read<'_>, edge: usize, tol: f64) -> bool {
    let long = curve.length([from, to]);
    let depth = (long / (32.0 * tol)).log2().ceil().clamp(2.0, 9.0) as u32;
    let near = |s: f64| {
        read.nearest_on(edge, curve.point(from + s * (to - from)))
            .gap
            <= tol
    };
    near(0.0)
        && near(1.0)
        && (1..=depth).all(|depth| {
            let n = 1 << depth;
            (1..n).step_by(2).all(|k| near(f64::from(k) / f64::from(n)))
        })
}

/// Whether a stretch of a curve keeps within a distance of a surface.
fn along_surface(
    curve: &Curve,
    range: [f64; 2],
    surface: &Surface,
    tol: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    // What a crossing search takes as one stretch is less than twice its
    // tolerance off, and may be.
    let hits = roots::crossings(curve, range, surface, tol, dec)?;
    if range[0] >= range[1] {
        return Ok(true);
    }
    if !hits.iter().any(|hit| hit.covers(range)) {
        return Ok(false);
    }
    // The surfaces are told apart at the same distance, so the greatest one
    // has to be just right. It is where the distance turns, or at an end.
    dec.charge_work(4)?;
    let off = |t: f64| surface.foot(curve.point(t), None).signed.abs();
    let at = curve.samples(range);
    let far: Vec<f64> = at.iter().map(|t| off(*t)).collect();
    let most = (0..at.len())
        .max_by(|a, b| far[*a].total_cmp(&far[*b]))
        .expect("the ends of a range");
    let (mut low, mut high) = (at[most.saturating_sub(1)], at[(most + 1).min(at.len() - 1)]);
    for _ in 0..40 {
        let (a, b) = (low + (high - low) / 3.0, high - (high - low) / 3.0);
        if off(a) > off(b) {
            high = b;
        } else {
            low = a;
        }
    }
    Ok(off(0.5 * (low + high)).max(far[most]) <= tol)
}

/// The least distance of two chords and where on each it is.
pub(crate) fn chord_gap(a: [V; 2], b: [V; 2]) -> (f64, f64, f64) {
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
/// have no such point, and neither have edges that touch.
pub(crate) fn meet(a: &Edge, b: &Edge, [mut s, mut t]: [f64; 2], reach: f64) -> Option<[f64; 2]> {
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
    // Where two edges touch, steps like these stop beside the place, as soon
    // as the edges are within reach. Such a meeting is found where the one
    // edge's distance from the faces of the other turns, to the last digit.
    let ((p, u), (q, v)) = (a.curve.at(s), b.curve.at(t));
    let (uu, uv, vv) = (dot(u, u), dot(u, v), dot(v, v));
    (uu * vv - uv * uv > 1e-4 * uu * vv && dist(p, q) <= reach).then_some([s, t])
}

/// Whether two faces lie in one surface, over the box they share: one of them
/// lies in the surface of the other, as far as that one goes.
fn one_surface(
    reads: [&Read<'_>; 2],
    a: usize,
    b: usize,
    bounds: &Bounds,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let surfaces = [
        &*reads[0].solid.faces()[a].surface,
        &*reads[1].solid.faces()[b].surface,
    ];
    if Arc::ptr_eq(
        &reads[0].solid.faces()[a].surface,
        &reads[1].solid.faces()[b].surface,
    ) {
        return Ok(true);
    }
    if let Some(same) = surfaces[0].same_over(surfaces[1], bounds, CONTACT) {
        return Ok(same);
    }
    // The first face is asked the same first of all below.
    if agree(surfaces[1], surfaces[0], CONTACT) {
        return Ok(true);
    }
    for (side, face) in [(0, a), (1, b)] {
        let (read, surface) = (reads[side], surfaces[1 - side]);
        let edges = || {
            let uses = read.solid.faces()[face].loops.iter().flatten();
            uses.map(|u| u.edge)
        };
        // A point of the boundary that is off the surface settles it. A face
        // past the border of the other says nothing of it there.
        let off = edges().any(|edge| {
            let e = &read.solid.edges()[edge];
            e.curve.samples(e.range).into_iter().any(|t| {
                let foot = surface.foot(e.curve.point(t), None);
                !foot.border && foot.signed.abs() > JOIN + e.tol
            })
        });
        if off {
            continue;
        }
        let place = |p: V, reach: f64| {
            if read.place(face, p, CONTACT) != Place::Out {
                return Held::In;
            }
            let near = |edge| read.nearest_on(edge, p).gap <= reach;
            if edges().any(near) {
                Held::Beside
            } else {
                Held::Out
            }
        };
        let own = read.boxes[face].overlap(bounds);
        if lies_in(surfaces[side], surface, &own, &place, dec)? {
            return Ok(true);
        }
    }
    Ok(false)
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

/// The closed boundaries a cut face is split into, and which each dart is in.
type Split = (Vec<Vec<Dart>>, BTreeMap<Dart, usize>);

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

fn stops_at(p: V) -> Refusal {
    refuse(
        "tolerant.section",
        format!(
            "a curve two faces share stops inside a face near ({:.4}, {:.4}, {:.4})",
            p[0], p[1], p[2]
        ),
    )
}

/// Cuts a face along the pieces inside it. From `of_edges` on, the pieces are
/// of curves two faces share. Where the other is an `open` sheet, such a curve
/// may end where the sheet does, and then it cuts nothing.
#[allow(clippy::too_many_arguments)]
fn regions(
    read: &Read<'_>,
    side: usize,
    face: usize,
    rows: &[Vec<Dart>],
    inner: &[usize],
    pieces: &[Piece],
    of_edges: usize,
    vertices: &[Vertex],
    points: &[usize],
    open: bool,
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
    let of_faces = inner.iter().copied().filter(|piece| *piece >= of_edges);
    let shared: Vec<usize> = of_faces.collect();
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
    // Two faces go through each other along the curve they share, so it cuts
    // both all the way.
    let loose = shared.iter().find(|piece| !inner.contains(piece));
    if let Some(piece) = loose.filter(|_| !open) {
        return Err(stops_at(pieces[*piece].middle()));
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
    // The pieces round a corner follow each other in their order round it,
    // at every corner that more than one leaves: one that a curve across the
    // face ends at, and one where two boundaries of the face touch. There the
    // face lies between a boundary and the other, and not along each of them
    // as it was traced before it was cut (Hoffmann, "Geometric and Solid
    // Modeling", 1989, chapter 4).
    let one_line = |a: Dart, b: Dart| {
        a.piece == b.piece || runs_with(&pieces[a.piece], &pieces[b.piece], 0.0).is_some()
    };
    // The side the curves are counted from is that of the face's normal at the
    // corner. A spline surface of a file may fold back over itself by a few
    // micrometres right at its border, and the normal at the corner then points
    // the other way from the face, so the curves do not close there. Only then
    // is the side read again where the directions are, on a curve across the
    // face, which is past the fold a little way out.
    let closed = |past_fold: bool| -> Result<Split, Refusal> {
        let mut next = next.clone();
        for (v, out) in &leave {
            let p = vertices[*v].p;
            if out.len() < 2 {
                if crossed.contains(v) {
                    return Err(stops_at(p));
                }
                continue;
            }
            // Read every direction the same small way out from the vertex, and
            // farther out where two leave together: a fitted curve may be off by
            // FIT_STRAY, so curves that touch are told apart only where they have
            // parted by more.
            let least = out
                .iter()
                .map(|d| pieces[d.piece].length())
                .fold(f64::INFINITY, f64::min);
            let from_corner = |d: Dart, share: f64| {
                let share = (share * least / pieces[d.piece].length()).max(1e-6);
                leaving(pieces, d, share)
            };
            let at_corner = read.normal(face, p);
            let side_at = |share: f64| {
                if !past_fold {
                    return at_corner;
                }
                let across = out.iter().filter(|d| inner.contains(&d.piece));
                let mut there = across.filter_map(|d| {
                    // A curve that has turned back by here is still on the fold.
                    let [a, b] = from_corner(*d, share);
                    let [_, on] = from_corner(*d, 1.01 * share);
                    let away = dot(sub(on, b), sub(b, a)) > 0.0;
                    away.then(|| read.normal(face, b))
                });
                there
                    .find(|n| dot(*n, at_corner) < 0.0)
                    .unwrap_or(at_corner)
            };
            let way = |d: Dart, share: f64, n: V| {
                let [a, b] = from_corner(d, share);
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
            // direction and may stray by FIT_STRAY farther on, so it is told from its
            // neighbour by a clear angle, or by a gap wider than it strays.
            let stray = |d: &Dart| match &*pieces[d.piece].curve {
                Curve::Spline(_) => 2.0 * FIT_STRAY,
                _ => 1e-12,
            };
            // Where `clear`, by more than the two starts are apart as well: the
            // ends at a corner are not quite in one place, and curves that touch
            // there may part by less than that close in, which turns them past
            // each other.
            let parted = |share: f64, clear: bool| {
                let n = side_at(share);
                let ways: Vec<(Dart, V, f64, V)> = all
                    .iter()
                    .map(|d| (*d, way(*d, share, n), stray(d), from_corner(*d, share)[0]))
                    .collect();
                ways.iter().enumerate().all(|(i, (d, a, x, from))| {
                    ways[i + 1..].iter().all(|(e, b, y, other)| {
                        let angle = turn(n, *a, *b).abs();
                        // How far apart they are, and not how far along each was
                        // read.
                        let gap = angle.sin().abs() * norm(*a).min(norm(*b));
                        // A line travelled both ways is one way out and back.
                        let apart = if clear { dist(*from, *other) } else { 0.0 };
                        angle > 1e-3 || gap > x + y + apart || one_line(*d, *e)
                    })
                })
            };
            // No two cross between the corner and where the shortest ends, so the
            // order is the same all the way to it.
            let shares = (0..8).map(|k| 0.004 * f64::from(1 << k));
            let told = |clear: bool| shares.clone().find(|s| parted(*s, clear));
            // Where no one distance parts them all, a short piece at the corner
            // has kept every reading too close in for two curves that touch
            // there. Those two do not cross before the shorter of them ends
            // either, so they are read as far out as the two of them go, and the
            // rest stay read close in.
            let farther = || -> Option<BTreeMap<Dart, f64>> {
                let base = 0.004;
                let n = side_at(base);
                let told = |d: Dart, e: Dart, at: [f64; 2]| {
                    let (a, b) = (way(d, at[0], n), way(e, at[1], n));
                    let angle = turn(n, a, b).abs();
                    let gap = angle.sin().abs() * norm(a).min(norm(b));
                    let apart = dist(from_corner(d, at[0])[0], from_corner(e, at[1])[0]);
                    angle > 1e-3 || gap > stray(&d) + stray(&e) + apart || one_line(d, e)
                };
                let list: Vec<Dart> = all.iter().copied().collect();
                // The curves that leave together, in groups.
                let mut group: Vec<usize> = (0..list.len()).collect();
                for i in 0..list.len() {
                    for j in i + 1..list.len() {
                        if !told(list[i], list[j], [base; 2]) {
                            let (keep, gone) = (group[i], group[j]);
                            for g in &mut group {
                                if *g == gone {
                                    *g = keep;
                                }
                            }
                        }
                    }
                }
                let mut own: BTreeMap<Dart, f64> = list.iter().map(|d| (*d, base)).collect();
                for g in 0..list.len() {
                    let together: Vec<Dart> = (0..list.len())
                        .filter(|i| group[*i] == g)
                        .map(|i| list[i])
                        .collect();
                    if together.len() < 2 {
                        continue;
                    }
                    let short = together
                        .iter()
                        .map(|d| pieces[d.piece].length())
                        .fold(f64::INFINITY, f64::min);
                    let parts = |share: &f64| {
                        together.iter().enumerate().all(|(i, d)| {
                            together[i + 1..].iter().all(|e| told(*d, *e, [*share; 2]))
                        })
                    };
                    let share = shares.clone().map(|s| s * short / least).find(parts)?;
                    for d in together {
                        own.insert(d, share);
                    }
                }
                // Read so, every two have to be told apart.
                let all_told = list
                    .iter()
                    .enumerate()
                    .all(|(i, d)| list[i + 1..].iter().all(|e| told(*d, *e, [own[d], own[e]])));
                all_told.then_some(own)
            };
            let own: BTreeMap<Dart, f64> = match told(true).or_else(|| told(false)) {
                Some(share) => all.iter().map(|d| (*d, share)).collect(),
                None => farther().ok_or_else(|| {
                    refuse(
                        "tolerant.section",
                        format!(
                            "two curves leave a corner too close together near ({:.4}, {:.4}, {:.4})",
                            p[0], p[1], p[2]
                        ),
                    )
                })?,
            };
            let n = side_at(own.values().copied().fold(f64::INFINITY, f64::min));
            let way = |d: Dart| way(d, own[&d], n);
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
                    if *d == twin || one_line(*d, twin) && angle.abs() <= 1e-3 {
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
                    let p = vertices[ends(pieces, at)[0]].p;
                    return Err(refuse(
                        "tolerant.section",
                        format!(
                            "the curves across a face do not cut it into closed parts near ({:.4}, {:.4}, {:.4})",
                            p[0], p[1], p[2]
                        ),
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
        Ok((cycles, cycle_of))
    };
    let (cycles, cycle_of) = match closed(false) {
        Ok(found) => found,
        Err(why) => closed(true).map_err(|_| why)?,
    };
    let used = darts.iter().map(|d| {
        let p = &pieces[d.piece];
        (d.piece, Arc::clone(&p.curve), p.range)
    });
    let sides = darts.iter().map(|d| d.side()).collect();
    let corners = |piece: usize| pieces[piece].ends.map(|v| (v, vertices[v].tol));
    let chart = Arc::new(Chart::new(
        &read.solid.faces()[face],
        used,
        sides,
        &corners,
        &|piece| pieces[piece].tol,
        false,
        &read.visits,
    ));
    let bounds: Vec<Vec<Side>> = cycles
        .iter()
        .map(|cycle| cycle.iter().map(|d| d.side()).collect())
        .collect();
    let group = chart.groups(&bounds).ok_or_else(|| {
        refuse(
            "tolerant.section",
            "two boundaries of a face are too close to tell apart",
        )
    })?;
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

/// Points inside a region, those with the most room first.
fn points_in(read: &Read<'_>, region: &Region) -> Vec<V> {
    if region.chart.is_none() {
        return read.points_in(region.face);
    }
    chart_points(region)
}

/// [`points_in`] of a part of a face that was cut.
fn chart_points(region: &Region) -> Vec<V> {
    let Some(chart) = &region.chart else {
        return Vec::new();
    };
    let sides: Vec<Side> = region.loops.iter().flatten().map(|d| d.side()).collect();
    chart.interiors(&sides)
}

/// The Boolean of two solids. Faces keep their origins.
///
/// Each lump of a body is taken by itself, because the lumps of one part may
/// touch each other. Lumps the tool does not join stay lumps.
pub fn boolean(
    target: &Solid,
    tool: &Solid,
    kind: Kind,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    boolean_by([target, tool], kind, Corners::Met, dec)
}

/// How far a loose corner is taken in where the faces at it meet. See [`zones`].
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Corners {
    /// To the point where they meet.
    Met,
    /// No farther than one corner may stand for, on faces that touch.
    Held,
    /// The same, and nowhere for the sake of faces that run on into each other.
    Smooth,
}

/// Whether [`Corners::Held`] leaves a corner of either body narrower than
/// [`Corners::Met`] does, so that the Boolean by the one is another than by the
/// other.
pub fn corners_differ(solids: [&Solid; 2]) -> bool {
    narrower(solids, Corners::Held)
}

fn narrower(solids: [&Solid; 2], corners: Corners) -> bool {
    solids.into_iter().any(|solid| {
        let met = zones(solid, Corners::Met);
        let held = zones(solid, corners);
        met.iter().zip(&held).any(|(met, held)| met.tol > held.tol)
    })
}

/// [`boolean`] with loose corners taken one way or the other.
pub fn boolean_by(
    [target, tool]: [&Solid; 2],
    kind: Kind,
    corners: Corners,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let (targets, tools) = (
        crate::lumps::parts(target, dec)?,
        crate::lumps::parts(tool, dec)?,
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
                        match pair(&lump, tool, kind, corners, &mut near, dec)? {
                            Outcome::Apart => next.push(lump),
                            Outcome::Empty => {}
                            Outcome::Joined(solid) => {
                                next.extend(crate::lumps::parts(&solid, dec)?)
                            }
                        }
                    }
                    rest = next;
                }
                out.extend(rest);
            }
        }
        Kind::Unite => out = unite(targets, tools, corners, &mut near, dec)?,
        Kind::Intersect => {
            for lump in &targets {
                for tool in &tools {
                    if let Outcome::Joined(solid) = pair(lump, tool, kind, corners, &mut near, dec)?
                    {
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
    if all.faces().is_empty() {
        return Err(refuse("tolerant.empty", "nothing is left of the body"));
    }
    touching(&mut all, near, dec)?;
    Ok(all)
}

/// A face that an imprint is to cut, by its surface and its names.
pub type Marked = (*const Surface, Vec<catallax_recipe::Origin>);

/// The first solid with its faces cut where the faces of the second cross them, and
/// nothing added or taken away. Each lump is taken by itself. `None` where the second
/// cuts no face of it.
pub fn imprinted(
    target: &Solid,
    tool: &Solid,
    only: Option<&[Marked]>,
    dec: &mut Decider,
) -> Result<Option<Solid>, Refusal> {
    let mut all = Solid::default();
    let mut near: Vec<Vec<V>> = target.touches.iter().map(|p| vec![*p]).collect();
    let mut any = false;
    for lump in crate::lumps::parts(target, dec)? {
        let made = as_loose(
            [&lump, tool],
            |_| true,
            &mut near,
            dec,
            |loose, near, dec| {
                let along = (&[][..], &[][..]);
                let how = (loose, Corners::Met);
                let Some(cuts) = cuts(&lump, tool, None, along, how, near, dec)? else {
                    return Ok(None);
                };
                let mut regions = Vec::new();
                for (face, across) in cuts.inner[0].iter().enumerate() {
                    let own = &lump.faces()[face];
                    let marked = only.is_none_or(|only| {
                        only.iter().any(|(surface, origins)| {
                            std::ptr::eq(*surface, Arc::as_ptr(&own.surface))
                                && *origins == own.origins
                        })
                    });
                    let across: Vec<usize> = if marked {
                        across.iter().copied().collect()
                    } else {
                        Vec::new()
                    };
                    regions.extend(cuts.regions(0, face, &across, dec)?);
                }
                if regions.len() == lump.faces().len() {
                    return Ok(None);
                }
                let mut out = cuts.edges();
                out.faces_mut()
                    .extend(regions.iter().map(|region| cuts.face(region)));
                finish(&mut out, &[&lump, tool], dec)?;
                Ok(Some(out))
            },
        )?;
        any |= made.is_some();
        all.append(made.as_ref().unwrap_or(&lump));
    }
    if !any {
        return Ok(None);
    }
    touching(&mut all, near, dec)?;
    Ok(Some(all))
}

/// Sets where a finished body touches itself: of the places where it may, a
/// few points for each contact, and of those it had before, the ones at which
/// separate sheets of its boundary still meet. A step may take a contact away
/// with the wall it was on, so none is carried over unread.
pub(crate) fn touching(
    all: &mut Solid,
    mut near: Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    near.extend(all.touches.drain(..).map(|p| vec![p]));
    if !near.is_empty() {
        let read = Read::new(all, dec)?;
        let mut touches: Vec<V> = Vec::new();
        for points in near {
            dec.charge_work(4 * points.len() as u64)?;
            let found = points.into_iter().find(|p| read.touches_itself(*p));
            touches.extend(found.filter(|p| touches.iter().all(|q| dist(*p, *q) > 1e-5)));
        }
        all.touches = touches;
    }
    Ok(())
}

/// The union of the lumps of two bodies.
///
/// The lumps of one body may run into each other, and stay as they are. So the
/// lumps that become one are those linked by a lump of the other body that each
/// of them meets, and the count does not depend on the order they are taken in.
fn unite(
    targets: Vec<Solid>,
    tools: Vec<Solid>,
    corners: Corners,
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Vec<Solid>, Refusal> {
    let first = targets.len();
    let lumps: Vec<Solid> = targets.into_iter().chain(tools).collect();
    // Every pair that meets, with what it makes.
    let mut links: Vec<[usize; 2]> = Vec::new();
    let mut made: BTreeMap<[usize; 2], Solid> = BTreeMap::new();
    for a in 0..first {
        for b in first..lumps.len() {
            let made_of = pair(&lumps[a], &lumps[b], Kind::Unite, corners, near, dec)?;
            if let Outcome::Joined(solid) = made_of {
                links.push([a, b]);
                made.insert([a, b], solid);
            }
        }
    }
    let mut done = vec![false; lumps.len()];
    let mut out = Vec::new();
    for start in 0..lumps.len() {
        if done[start] {
            continue;
        }
        done[start] = true;
        let mut own = vec![start];
        let mut whole = None;
        // The next lump that meets one of those already in.
        while let Some((link, next)) = links.iter().find_map(|link| {
            let [a, b] = link.map(|i| own.contains(&i));
            (a != b).then(|| (*link, link[usize::from(a)]))
        }) {
            done[next] = true;
            own.push(next);
            whole = Some(match whole {
                None => made.remove(&link).expect("what the pair makes"),
                Some(whole) => match pair(&whole, &lumps[next], Kind::Unite, corners, near, dec)? {
                    Outcome::Joined(solid) => solid,
                    Outcome::Apart | Outcome::Empty => {
                        return Err(refuse(
                            "tolerant.check",
                            "two bodies meet, and do not when a third has joined one of them",
                        ));
                    }
                },
            });
        }
        out.push(whole.unwrap_or_else(|| lumps[start].clone()));
    }
    Ok(out)
}

/// What two lumps make.
enum Outcome {
    /// They share no more than edges and points, so neither changes.
    Apart,
    /// Nothing is left.
    Empty,
    Joined(Solid),
}

/// Two solids, or a solid and an open sheet, with every place found where the
/// boundary of one meets the other's.
struct Cuts<'a> {
    work: Work<'a>,
    /// The pieces of each edge of either.
    parts: [Vec<Vec<usize>>; 2],
    /// The piece each piece stands for, and whether both go the same way.
    stands: Vec<(usize, bool)>,
    /// The pieces that cut each face of either.
    inner: [Vec<BTreeSet<usize>>; 2],
    /// Faces of the other that lie in one surface with a face.
    partners: BTreeMap<(usize, usize), Vec<usize>>,
    /// Pieces of edges that lie on the other's boundary.
    shared: BTreeSet<usize>,
    /// Lines and circles along which two faces only touch.
    contacts: Vec<Contact>,
    /// Whether the second is an open sheet.
    open: bool,
}

/// A curve along which a face of each solid touches the other's.
type Contact = ([usize; 2], Section);

/// A curve along which two faces of one of the solids touch: its number, the
/// faces and the curve.
type OwnContact = (usize, [usize; 2], Section);

impl Cuts<'_> {
    /// The parts that some pieces cut a face into.
    /// The loops of a face by the pieces of its edges.
    fn rows(&self, side: usize, face: usize) -> Vec<Vec<Dart>> {
        let f = &self.work.reads[side].solid.faces()[face];
        f.loops
            .iter()
            .map(|row| {
                row.iter()
                    .flat_map(|u| {
                        let mut run: Vec<Dart> = self.parts[side][u.edge]
                            .iter()
                            .map(|p| {
                                let (piece, same) = self.stands[*p];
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
            .collect()
    }

    fn regions(
        &self,
        side: usize,
        face: usize,
        across: &[usize],
        dec: &mut Decider,
    ) -> Result<Vec<Region>, Refusal> {
        let work = &self.work;
        let f = &work.reads[side].solid.faces()[face];
        let rows = self.rows(side, face);
        dec.charge_work(1 + 4 * across.len() as u64)?;
        // Each face of the other body that goes through this one along a
        // piece has the other body's inside on one hand of the piece and its
        // outside on the other. Where two of them do, as two walls that touch
        // along a line and a face through that line, both hands are on one
        // side of the other body, and the piece parts nothing of this face.
        // It is still an edge of the faces it does part.
        let across: Vec<usize> = across
            .iter()
            .copied()
            .filter(|piece| {
                let through = work.passes.get(&[side, face, *piece]);
                through.is_none_or(|faces| faces.len() % 2 == 1)
            })
            .collect();
        let across = &across[..];
        let shift = if side == 0 { 0 } else { work.starts[0] };
        let points: Vec<usize> = f
            .points
            .iter()
            .map(|p| work.paving.stand(p + shift))
            .collect();
        let parts = regions(
            &work.reads[side],
            side,
            face,
            &rows,
            across,
            &work.pieces,
            work.of_edges,
            &work.paving.vertices,
            &points,
            self.open && side == 0,
        )?;
        // Telling which boundaries bound one part reads every chord of the
        // face for each of them.
        work.reads[side].charge(dec)?;
        Ok(parts)
    }

    /// The pieces as edges, with the vertices they end at.
    fn edges(&self) -> Solid {
        Solid::of(
            self.work.paving.vertices.clone(),
            self.work
                .pieces
                .iter()
                .map(|p| Edge {
                    curve: Arc::clone(&p.curve),
                    range: p.range,
                    ends: p.ends,
                    tol: p.tol,
                })
                .collect(),
            Vec::new(),
        )
    }

    /// The points that a part of a face has of its face. On a ball one bounds
    /// nothing, since its poles can stand anywhere: it is there for the boundary of
    /// the whole ball, and a part with a boundary of its own does without.
    fn points(&self, region: &Region) -> Vec<usize> {
        let surface = &self.work.reads[region.side].solid.faces()[region.face].surface;
        if matches!(**surface, Surface::Sphere { .. }) && !region.loops.is_empty() {
            Vec::new()
        } else {
            region.points.clone()
        }
    }

    /// A part of a face as a face.
    fn face(&self, region: &Region) -> Face {
        // A face that no curve crosses keeps its loops as they are. One may pass
        // a corner twice, as one round a pole of its surface does, and parting
        // it there would leave two rings that a reader takes for other faces.
        let as_it_was = region.loops == self.rows(region.side, region.face);
        Face {
            loops: region
                .loops
                .iter()
                .flat_map(|row| {
                    if as_it_was {
                        vec![row.clone()]
                    } else {
                        simple_loops(row, &self.work.pieces)
                    }
                })
                .map(|row| {
                    row.iter()
                        .map(|d| Use {
                            edge: d.piece,
                            forward: d.forward,
                        })
                        .collect()
                })
                .collect(),
            points: self.points(region),
            ..self.work.reads[region.side].solid.faces()[region.face].clone()
        }
    }
}

/// Finds where two boundaries meet. `None` where their boxes do not.
///
/// Where the second is an open sheet, it tells which pairs of faces share
/// nothing but edges it has already, and which lie in one surface. The faces are
/// cut along the contacts in `along` too. `loose` is told in [`as_loose`], and
/// `corners` in [`zones`].
fn cuts<'a>(
    target: &'a Solid,
    tool: &'a Solid,
    sheet: Option<&Sheet>,
    (along_contacts, own_contacts): (&[Contact], &[OwnContact]),
    (loose, corners): (bool, Corners),
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Option<Cuts<'a>>, Refusal> {
    let mut work = Work::new(target, tool, corners, dec)?;
    work.loose = loose;
    if !work.reads[0]
        .bounds
        .grown(JOIN)
        .meets(&work.reads[1].bounds)
    {
        return Ok(None);
    }
    work.touch_vertices(dec)?;
    work.cross_edges(dec)?;
    work.cross_faces(sheet, dec)?;
    if sheet.is_some_and(|sheet| !sheet.faces.is_empty()) {
        work.share_edges();
    }
    // The vertices on each face: on its boundary and inside it.
    let mut on: [Vec<BTreeSet<usize>>; 2] = std::array::from_fn(|side| {
        (0..work.reads[side].solid.faces().len())
            .map(|face| {
                let mut all: BTreeSet<usize> = work.held[side][face]
                    .iter()
                    .map(|v| work.paving.stand(*v))
                    .collect();
                let f = &work.reads[side].solid.faces()[face];
                for u in f.loops.iter().flatten() {
                    all.extend(
                        work.paves[side][u.edge]
                            .iter()
                            .map(|(_, v)| work.paving.stand(*v)),
                    );
                }
                let shift = if side == 0 { 0 } else { work.starts[0] };
                all.extend(f.points.iter().map(|p| work.paving.stand(p + shift)));
                // An edge laid across the face is as much on it as its own.
                let laid = sheet.into_iter().flat_map(|sheet| &sheet.laid);
                for laid in laid.filter(|laid| side == 1 && laid.face == face) {
                    let paves = work.paves[1][laid.edge].iter();
                    all.extend(paves.map(|(_, v)| work.paving.stand(*v)));
                }
                all
            })
            .collect()
    });
    let mut partners: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    // The curves that pairs of faces share, each with the corners on both.
    let mut found: Vec<([usize; 2], Section, Vec<usize>, bool)> = Vec::new();
    let mut contacts: Vec<Contact> = Vec::new();
    let [size, other] = work.reads.each_ref().map(|read| read.bounds.size());
    let widest = widest_corner(size.max(other));
    for a in 0..target.faces().len() {
        for b in 0..tool.faces().len() {
            if !work.reads[0].boxes[a]
                .grown(JOIN)
                .meets(&work.reads[1].boxes[b])
                || sheet.is_some_and(|sheet| sheet.known(target, a, b) || sheet.replaces(a))
            {
                continue;
            }
            dec.charge_work(10)?;
            let common = work.reads[0].boxes[a].overlap(&work.reads[1].boxes[b]);
            if sheet.is_some_and(|sheet| sheet.continues(target, a, b))
                || one_surface(
                    [&work.reads[0], &work.reads[1]],
                    a,
                    b,
                    &common.grown(JOIN),
                    dec,
                )?
            {
                partners.entry((0, a)).or_default().push(b);
                partners.entry((1, b)).or_default().push(a);
                continue;
            }
            let mut both: Vec<usize> = on[0][a].intersection(&on[1][b]).copied().collect();
            let known: Vec<V> = both.iter().map(|v| work.paving.vertices[*v].p).collect();
            let bounds = common.grown(1e-3 + 1e-3 * work.reads[1].bounds.size());
            let surfaces = [&*target.faces()[a].surface, &*tool.faces()[b].surface];
            let Shared {
                mut curves,
                corners,
                touch,
            } = sections_known_to(surfaces[0], surfaces[1], &bounds, &known, work.least, dec)?;
            let on_both = |p: &V| {
                work.reads[0].place(a, *p, JOIN) != Place::Out
                    && work.reads[1].place(b, *p, JOIN) != Place::Out
            };
            let touch: Vec<V> = touch.into_iter().filter(on_both).collect();
            if sheet.is_none() {
                for p in &touch {
                    let known = contacts.iter().filter(|(faces, _)| *faces == [a, b]);
                    if known
                        .into_iter()
                        .all(|(_, curve)| dist(curve.near(*p), *p) > CONTACT)
                        && let Some(curve) = contact(surfaces, *p, &bounds)
                    {
                        contacts.push(([a, b], curve));
                    }
                }
            }
            let crossing = curves.len();
            let cut = along_contacts.iter().filter(|(faces, _)| *faces == [a, b]);
            curves.extend(cut.map(|(_, curve)| curve.clone()));
            if !touch.is_empty() {
                near.push(touch);
            }
            let corners: Vec<V> = corners.into_iter().filter(on_both).collect();
            for p in corners {
                // The surfaces keep within a touch of each other round such a
                // point, and a corner already found there is the same one. A
                // straight line that both contain is no touch: they go through
                // each other along it. Faces that agree over an area do so from
                // one end of it to the other, so what is farther than a corner
                // can be is another place.
                let far = |v: &usize| dist(work.paving.vertices[*v].p, p);
                let held = on[0][a]
                    .union(&on[1][b])
                    .copied()
                    .filter(|v| {
                        let q = work.paving.vertices[*v].p;
                        far(v) <= JOIN
                            || far(v) <= widest
                                && (0..=4).all(|k| {
                                    let p = along(p, sub(q, p), f64::from(k) / 4.0);
                                    let feet = [0, 1].map(|s: usize| surfaces[s].foot(p, None));
                                    let [m, n] = feet.map(|foot| foot.normal);
                                    feet.iter().all(|foot| foot.signed.abs() <= CONTACT)
                                        && norm(crate::geom::cross(m, n)) <= 0.1
                                })
                    })
                    .min_by(|v, w| far(v).total_cmp(&far(w)));
                let v = match held {
                    Some(v) => {
                        let v = work.paving.stand(v);
                        let gap = dist(work.paving.vertices[v].p, p);
                        work.paving.widen(v, gap);
                        v
                    }
                    None => work.paving.vertex_at(p, 0.0),
                };
                if !both.contains(&v) {
                    both.push(v);
                }
            }
            // A curve is compared with the edges of its two faces before any
            // edge is cut, and where it crosses one at no corner, that is one.
            for curve in &curves {
                stake(&mut work, &mut on, [a, b], curve, &mut both, dec)?;
            }
            found.extend(
                curves
                    .into_iter()
                    .enumerate()
                    .map(|(k, curve)| ([a, b], curve, both.clone(), k >= crossing)),
            );
        }
    }
    // The pieces of every edge, then of every curve two faces share.
    let mut parts: [Vec<Vec<usize>>; 2] = [Vec::new(), Vec::new()];
    for side in 0..2 {
        for edge in 0..work.reads[side].solid.edges().len() {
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
            if let Some(same) = runs_with(p, q, 0.0) {
                stands[*piece] = (*other, same);
                shared.extend([*piece, *other]);
                break;
            }
        }
    }
    for v in work.starts[0]..work.starts[1] {
        let own = work.paving.stand(v);
        if own < work.starts[0] || work.held[0].iter().any(|held| held.contains(&own)) {
            near.push(vec![work.paving.vertices[own].p]);
        }
    }
    let mut inner: [Vec<BTreeSet<usize>>; 2] =
        std::array::from_fn(|s| vec![BTreeSet::new(); work.reads[s].solid.faces().len()]);
    for side in 0..2 {
        let other = 1 - side;
        for edge in 0..parts[side].len() {
            for &(face, [from, to]) in &work.lies[side][edge] {
                for &piece in &parts[side][edge] {
                    let [a, b] = work.pieces[piece].range;
                    if shared.contains(&piece) || !(from..=to).contains(&(0.5 * (a + b))) {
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
    // A strip follows one surface from corner to corner, and at a corner it may
    // go a little past where that surface's face ends. There it lies along the
    // face that goes on from it, off it by as much as strips may miss each
    // other, and it cuts that face.
    for &edge in sheet.into_iter().flat_map(|sheet| &sheet.on) {
        for &piece in &parts[1][edge] {
            if shared.contains(&piece) {
                continue;
            }
            let p = &work.pieces[piece];
            let [a, b] = p.range;
            let row: Vec<V> = (0..=8)
                .map(|k| p.curve.point(a + (b - a) * f64::from(k) / 8.0))
                .collect();
            let of: Vec<usize> = work.reads[1].users[edge].iter().map(|u| u.0).collect();
            let near = (0..target.faces().len())
                .filter(|face| {
                    let settles =
                        |own: &usize| sheet.is_some_and(|s| s.settles(target, *face, *own));
                    of.iter().any(settles)
                })
                .filter_map(|face| {
                    let surface = &target.faces()[face].surface;
                    let gap = row.iter().map(|q| surface.foot(*q, None).signed.abs());
                    let gap = gap.fold(0.0, f64::max);
                    (gap <= STRIP_SLACK
                        && work.reads[0].place(face, row[4], JOIN + gap) == Place::In)
                        .then_some((gap, face))
                })
                .min_by(|x, y| x.0.total_cmp(&y.0));
            if let Some((gap, face)) = near {
                inner[0][face].insert(piece);
                shared.insert(piece);
                let tol = &mut work.pieces[piece].tol;
                *tol = tol.max(1.1 * gap);
            }
        }
    }
    for laid in sheet.into_iter().flat_map(|sheet| &sheet.laid) {
        for piece in &parts[1][laid.edge] {
            inner[1][laid.face].insert(stands[*piece].0);
        }
    }
    near.extend(
        shared
            .iter()
            .map(|piece| vec![work.pieces[*piece].middle()]),
    );
    // Every corner is on its edges by now. The curves are cut at them.
    for ([a, b], curve, mut both, touches) in found {
        for v in on[0][a].intersection(&on[1][b]) {
            let v = work.paving.stand(*v);
            if !both.contains(&v) {
                both.push(v);
            }
        }
        let first = work.pieces.len();
        add_curve(
            &mut work,
            &parts,
            &stands,
            &mut shared,
            &mut inner,
            [a, b],
            curve,
            &both,
            dec,
        )?;
        if touches {
            work.touching.extend(first..work.pieces.len());
        }
    }
    for (side, faces, curve) in own_contacts {
        add_own(
            &mut work,
            &on[*side],
            &mut inner[*side],
            *side,
            *faces,
            curve,
        );
    }
    stands.extend((stands.len()..work.pieces.len()).map(|i| (i, true)));
    Ok(Some(Cuts {
        work,
        parts,
        stands,
        inner,
        partners,
        shared,
        contacts,
        open: false,
    }))
}

/// The line or the circle through a point along which two surfaces that touch
/// there keep touching, across a box. `None` where they touch at the point only,
/// or along another curve.
fn contact(surfaces: [&Surface; 2], p: V, bounds: &Bounds) -> Option<Section> {
    let both = |q: V| {
        let gap = |s: &Surface| s.foot(q, None).signed.abs();
        surfaces.iter().all(|s| gap(s) <= CONTACT)
    };
    surfaces.iter().find_map(|s| {
        let straight = match s {
            Surface::Cylinder { f, .. } => Some(f.z),
            Surface::Cone { f, r, slope } => unit(sub(p, along(f.o, f.z, -r / slope))),
            _ => None,
        };
        if let Some(line) = straight.and_then(|d| Section::line(p, d, bounds)) {
            let [from, to] = line.range;
            let at = |k: i32| line.curve.point(from + (to - from) * f64::from(k) / 16.0);
            if (0..=16).all(|k| both(at(k))) {
                return Some(line);
            }
        }
        let (o, z) = s.axis()?;
        let o = along(o, z, dot(sub(p, o), z));
        let r = dist(o, p);
        let f = Frame::new(o, z, Some(sub(p, o)))?;
        let ring = Section::round(f, r, r);
        let at = |k: i32| {
            ring.curve
                .point(f64::from(k) * std::f64::consts::TAU / 16.0)
        };
        (r > JOIN && (0..16).all(|k| both(at(k)))).then_some(ring)
    })
}

/// The Boolean of two lumps.
///
/// Where a face of the tool only touches a face of the target from inside, no
/// face is cut there, and the body is one piece with a wall of no thickness
/// along the contact. Where that wall is all that holds two pieces together,
/// as beside a bore as wide as its block, there are two pieces and no wall. So
/// the faces are then cut along the contacts too, and the cut stands where
/// the body falls apart by it.
fn pair(
    target: &Solid,
    tool: &Solid,
    kind: Kind,
    corners: Corners,
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    as_loose(
        [target, tool],
        |_| true,
        near,
        dec,
        |loose, near, dec| pair_with(target, tool, kind, (loose, corners), near, dec),
    )
}

/// Does a cut of two solids, and does it once more where that refuses or is not
/// `good`, and one of them has an edge that is off its faces.
///
/// An edge that crosses such an edge goes through its faces beside the corner
/// of the two. The first time those are places of their own, which is right
/// where the other edge runs level with a face. The second time they are the
/// corner.
fn as_loose<T>(
    solids: [&Solid; 2],
    good: impl Fn(&T) -> bool,
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
    cut: impl Fn(bool, &mut Vec<Vec<V>>, &mut Decider) -> Result<T, Refusal>,
) -> Result<T, Refusal> {
    let before = near.len();
    let first = cut(false, near, dec);
    let again = match &first {
        Ok(made) => !good(made),
        Err(refusal) => {
            refusal.undecided().is_none()
                && matches!(refusal.code, "tolerant.section" | "tolerant.check")
        }
    };
    let mut edges = solids.into_iter().flat_map(|solid| solid.edges());
    if !again || edges.all(|edge| edge.tol <= JOIN) {
        return first;
    }
    let found = near.split_off(before);
    match cut(true, near, dec) {
        Ok(made) if good(&made) => Ok(made),
        Err(refusal) if refusal.undecided().is_some() => Err(refusal),
        _ => {
            near.truncate(before);
            near.extend(found);
            first
        }
    }
}

fn pair_with(
    target: &Solid,
    tool: &Solid,
    kind: Kind,
    how: (bool, Corners),
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    let (made, contacts) = pair_along([target, tool], kind, (&[], &[]), how, near, dec)?;
    let Outcome::Joined(whole) = &made else {
        return Ok(made);
    };
    if kind == Kind::Unite {
        return Ok(made);
    }
    let mut own = own_contacts(0, target, dec)?;
    own.extend(own_contacts(1, tool, dec)?);
    if contacts.is_empty() && own.is_empty() {
        return Ok(made);
    }
    let mut close = Vec::new();
    let along = (&*contacts, &*own);
    match pair_along([target, tool], kind, along, how, &mut close, dec) {
        Ok((Outcome::Joined(parted), _)) if parted.shells().len() > whole.shells().len() => {
            near.extend(close);
            Ok(Outcome::Joined(parted))
        }
        // A contact that ends inside a face holds nothing together.
        Err(refusal) if refusal.undecided().is_some() => Err(refusal),
        _ => Ok(made),
    }
}

/// The lines and circles along which a solid touches itself already.
fn own_contacts(side: usize, solid: &Solid, dec: &mut Decider) -> Result<Vec<OwnContact>, Refusal> {
    let mut out: Vec<OwnContact> = Vec::new();
    if solid.touches.is_empty() {
        return Ok(out);
    }
    let read = Read::new(solid, dec)?;
    for p in &solid.touches {
        dec.charge_work(4)?;
        let here: Vec<usize> = (0..solid.faces().len())
            .filter(|face| {
                read.boxes[*face].grown(CONTACT).holds(*p)
                    && solid.faces()[*face].surface.foot(*p, None).signed.abs() <= CONTACT
                    && read.place(*face, *p, CONTACT) != Place::Out
            })
            .collect();
        for (i, a) in here.iter().enumerate() {
            for b in &here[i + 1..] {
                let level = norm(cross(read.normal(*a, *p), read.normal(*b, *p))) < 1e-3;
                let known = out.iter().any(|(_, faces, curve)| {
                    *faces == [*a, *b] && dist(curve.near(*p), *p) <= CONTACT
                });
                let bounds = read.boxes[*a].overlap(&read.boxes[*b]).grown(1e-3);
                let surfaces = [a, b].map(|face| &*solid.faces()[*face].surface);
                if level
                    && !known
                    && let Some(curve) = contact(surfaces, *p, &bounds)
                {
                    out.push((side, [*a, *b], curve));
                }
            }
        }
    }
    Ok(out)
}

/// Cuts two faces of one solid along a curve on which they touch, from corner
/// to corner. The rims of walls that touch share a corner there.
fn add_own(
    work: &mut Work<'_>,
    on: &[BTreeSet<usize>],
    inner: &mut [BTreeSet<usize>],
    side: usize,
    faces: [usize; 2],
    section: &Section,
) {
    let curve = Arc::new(section.curve.clone());
    let mut at: Vec<(f64, usize)> = Vec::new();
    for v in on[faces[0]].union(&on[faces[1]]) {
        let (v, p) = (
            work.paving.stand(*v),
            work.paving.vertices[work.paving.stand(*v)],
        );
        let t = curve.project(p.p, 0.5 * (section.range[0] + section.range[1]));
        let known = at.iter().any(|(_, w)| *w == v);
        if !known && dist(curve.point(t), p.p) <= CONTACT + p.tol {
            at.push((t, v));
        }
    }
    at.sort_by(|x, y| x.0.total_cmp(&y.0));
    if section.closed
        && let Some(first) = at.first().copied()
    {
        at.push((first.0 + section.range[1] - section.range[0], first.1));
    }
    for pair in at.windows(2) {
        let [(from, a), (to, b)] = [pair[0], pair[1]];
        let piece = Piece {
            curve: Arc::clone(&curve),
            range: [from, to],
            ends: [a, b],
            tol: CONTACT,
        };
        let middle = piece.middle();
        let within = |face: usize| work.reads[side].place(face, middle, CONTACT) == Place::In;
        if piece.length() > CONTACT && faces.into_iter().all(within) {
            work.pieces.push(piece);
            let piece = work.pieces.len() - 1;
            work.touching.insert(piece);
            for face in faces {
                inner[face].insert(piece);
            }
        }
    }
}

/// [`pair`], with the faces cut along some contacts between the two solids
/// and in each. Returns the contacts found between them, too.
fn pair_along(
    [target, tool]: [&Solid; 2],
    kind: Kind,
    along: (&[Contact], &[OwnContact]),
    how: (bool, Corners),
    near: &mut Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<(Outcome, Vec<Contact>), Refusal> {
    let Some(mut cuts) = cuts(target, tool, None, along, how, near, dec)? else {
        let outcome = if kind == Kind::Intersect {
            Outcome::Empty
        } else {
            Outcome::Apart
        };
        return Ok((outcome, Vec::new()));
    };
    let contacts = std::mem::take(&mut cuts.contacts);
    Ok((made(&cuts, [target, tool], kind, dec)?, contacts))
}

/// What two lumps make, once their faces are cut.
fn made(
    cuts: &Cuts<'_>,
    [target, tool]: [&Solid; 2],
    kind: Kind,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    let work = &cuts.work;
    // Cut the faces.
    let mut all: Vec<Region> = Vec::new();
    for side in 0..2 {
        for (face, across) in cuts.inner[side].iter().enumerate() {
            let across: Vec<usize> = across.iter().copied().collect();
            all.extend(cuts.regions(side, face, &across, dec)?);
        }
    }
    let classes = classify(work, &all, &cuts.partners, &cuts.shared, dec)?;
    // Bodies with nothing in each other stay as they are, whether or not
    // they touch. A union also joins them where they share part of a face.
    let meet = classes.iter().any(|class| match kind {
        Kind::Unite => *class != Class::Out,
        Kind::Subtract | Kind::Intersect => matches!(class, Class::In | Class::Along),
    });
    // A point of every part of a face that is near the other body. The result is
    // checked along a line through each.
    let mut points: Vec<check::Mark<'_>> = Vec::new();
    for region in &all {
        let near = work.reads[1 - region.side].bounds.grown(JOIN);
        if near.meets(&work.reads[region.side].boxes[region.face]) {
            let read = &work.reads[region.side];
            let whole = region.chart.is_none();
            let face = whole.then_some([region.side, region.face]);
            points.push((Box::new(move || points_in(read, region)), face));
        }
    }
    if !meet {
        let [a, b] = &work.reads;
        let kept: &[&Read<'_>] = match kind {
            Kind::Unite => &[a, b],
            Kind::Subtract => &[a],
            Kind::Intersect => &[],
        };
        check::agrees([a, b], kind, kept, &points, dec)?;
        return Ok(if kind == Kind::Intersect {
            Outcome::Empty
        } else {
            Outcome::Apart
        });
    }
    // Keep what the operation keeps.
    let mut out = cuts.edges();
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
        let mut face = cuts.face(region);
        if !as_is {
            face.turn_over();
        }
        out.faces_mut().push(face);
    }
    if out.faces().is_empty() {
        let [a, b] = &work.reads;
        check::agrees([a, b], kind, &[], &points, dec)?;
        return Ok(Outcome::Empty);
    }
    finish(&mut out, &[target, tool], dec)?;
    tight(&out, [target, tool], work)?;
    let [a, b] = &work.reads;
    check::agrees([a, b], kind, &[&Read::new(&out, dec)?], &points, dec)?;
    for face in out.faces_mut() {
        face.body = 0;
    }
    Ok(Outcome::Joined(out))
}

/// Refuses a body whose edges or corners are looser than those of the two that it
/// was made of allow.
fn tight(out: &Solid, bodies: [&Solid; 2], work: &Work<'_>) -> Result<(), Refusal> {
    // A Boolean moves nothing and fits its new edges closely, so its result
    // is about as tight as the bodies were. A wider gap is a mistake here.
    // Where two surfaces touch, a corner may stand for the whole contact.
    let before = bodies.map(Solid::tolerance).into_iter().fold(0.0, f64::max);
    let after = out.edges().iter().map(|e| e.tol).fold(0.0, f64::max);
    if after > 4.0 * before + 10.0 * JOIN {
        return Err(refuse(
            "tolerant.section",
            format!("an edge of the result leaves its face by {after:.1e} mm"),
        ));
    }
    // A corner wider than that has taken in what is beside it.
    let corner = out.vertices().iter().map(|v| v.tol).fold(0.0, f64::max);
    let [size, other] = work.reads.each_ref().map(|read| read.bounds.size());
    let widest = widest_corner(size.max(other));
    if corner > 4.0 * before + 10.0 * JOIN + 2.0 * widest {
        return Err(refuse(
            "tolerant.section",
            format!("a corner of the result is {corner:.1e} mm wide"),
        ));
    }
    Ok(())
}

/// Makes a solid of the parts that are kept of the bodies `before`.
pub(crate) fn finish(out: &mut Solid, before: &[&Solid], dec: &mut Decider) -> Result<(), Refusal> {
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
    out.part_closed();
    // A cut at the very end of a curve may miss it by a rounding.
    for e in out.edges_mut() {
        if let Curve::Spline(s) = &*e.curve {
            let [low, high] = s.domain();
            let near = 1e-9 * (high - low);
            for t in &mut e.range {
                if *t > low - near && *t < high + near {
                    *t = t.clamp(low, high);
                }
            }
        }
    }
    out.measure(&|_| true, dec)?;
    // The rule for the corners of the two bodies holds for the new ones too.
    out.join_corners(JOIN, before);
    seams(out, dec)?;
    out.compact();
    Ok(())
}

/// An open sheet that takes the place of part of a body's boundary.
pub(crate) struct Sheet {
    /// The sheet's faces, turned the way they are in the result.
    pub solid: Solid,
    /// Whether the result has more material than the body, and not less.
    pub adds: bool,
    /// The size of the blend, in mm.
    pub reach: f64,
    /// Pairs of a body's surface and a sheet's that share nothing but edges of
    /// the sheet.
    pub settled: Vec<[Arc<Surface>; 2]>,
    /// Pairs of a body's surface and the same one carried on past its borders,
    /// which the sheet has pieces of.
    pub carried: Vec<[Arc<Surface>; 2]>,
    /// The sheet's edges that run on the body's faces.
    pub on: BTreeSet<usize>,
    /// Stretches of the body's edges that the sheet takes the place of.
    pub gone: Vec<(Arc<Curve>, [f64; 2])>,
    /// Faces of the body that the sheet takes the place of. What stands on them
    /// is not carried on: the sheet does so itself, or the part goes.
    pub faces: Vec<usize>,
    /// Edges of the sheet that end a face of it which goes on past them.
    pub laid: Vec<Laid>,
    /// Borders of the sheet that hang over: a part that reaches one is no part
    /// of the result.
    pub loose: BTreeSet<usize>,
    /// Faces of the body and of the sheet that touch at the corners they share
    /// and are proved to meet nowhere else.
    pub touching: Vec<[Arc<Surface>; 2]>,
    /// Whether the sheet closes the body where those `faces` did, along edges
    /// it has from it. Then nothing of them is left, and where the sheet meets
    /// their old place says nothing.
    pub whole: bool,
}

/// An edge of a sheet that lies across a face of it. The face is wanted on the
/// left of the edge, travelled this way, and hangs over on its right.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Laid {
    pub edge: usize,
    pub face: usize,
    pub forward: bool,
}

impl Sheet {
    /// Whether a face of the body and one of the sheet share only edges that
    /// the sheet has already.
    fn settles(&self, body: &Solid, a: usize, b: usize) -> bool {
        self.pairs(&self.settled, body, a, b)
    }

    /// Whether nothing has to be looked for between a face of the body and one
    /// of the sheet.
    fn known(&self, body: &Solid, a: usize, b: usize) -> bool {
        self.settles(body, a, b) || self.pairs(&self.touching, body, a, b)
    }

    /// Whether a face of the body goes whole, so that no face of the sheet need
    /// be cut along it.
    fn replaces(&self, face: usize) -> bool {
        self.whole && self.faces.contains(&face)
    }

    /// Whether a face of the sheet goes on in the surface of one of the body.
    fn continues(&self, body: &Solid, a: usize, b: usize) -> bool {
        self.pairs(&self.carried, body, a, b)
    }

    fn pairs(&self, all: &[[Arc<Surface>; 2]], body: &Solid, a: usize, b: usize) -> bool {
        let (a, b) = (&body.faces()[a].surface, &self.solid.faces()[b].surface);
        all.iter()
            .any(|[x, y]| Arc::ptr_eq(x, a) && Arc::ptr_eq(y, b))
    }
}

/// What a sheet makes of a body.
pub(crate) enum Glued {
    /// The body, which of its faces are parts of the sheet's faces, what
    /// stands where the sheet took a face away, and where the sheet may touch
    /// the body without a shared edge: a few points for each contact.
    Done(Box<Solid>, Vec<(usize, usize)>, Vec<Stand>, Vec<Vec<V>>),
    /// A border of the sheet stops inside the body, near a point.
    Short(V),
    /// The sheet meets a face beside it off their common border, or no proof
    /// was found that it does not.
    Crossed(V),
    /// The sheet touches the body along none of its borders.
    Wide,
    /// The body has none of the edges that the sheet is for.
    Lost,
}

/// Something that stands on a face where a sheet took the face away from under
/// it: a boss on the face beside a rounded edge, or a hole in the floor under a
/// hollow round. The body is closed there by the piece of the face under its
/// foot, until its walls are carried on to the sheet.
pub(crate) struct Stand {
    /// The surface of the face it stands on.
    pub surface: Arc<Surface>,
    /// A curve of its foot, and a parameter of the foot on it.
    pub curve: Arc<Curve>,
    pub at: f64,
    /// Whether the sheet added material over the face, and took none from
    /// under it.
    pub adds: bool,
}

/// Puts a sheet into a body's boundary in place of the part it cuts off.
///
/// The sheet and the boundary are cut along each other as two bodies are. The
/// part that holds the edges that go is dropped, from curve to curve of the
/// sheet, and the parts of the sheet that border it take its place. Each curve
/// tells by the way the sheet goes along it which side of it is dropped. So
/// nothing depends on how many faces or corners the sheet runs over, and where
/// the curves do not close round the dropped part, no solid comes out.
///
/// What is dropped is the wedge between the sheet and the faces beside the
/// edges that go, and those faces are its other sides. The curves of the sheet
/// do not say so: the foot of a boss on such a face is no curve of the sheet.
/// So the part of those faces that goes is the floor, and a border of the
/// floor where the next face leaves it on the far side from the wedge is never
/// crossed. What stands beyond a boundary of such borders stays, and is
/// returned. Such a border in a boundary of other borders too refuses.
///
/// Corners of faces that run on into each other meet anywhere along them. Where that
/// refuses the sheet or leaves a far looser body than there was, it is put in once
/// more with the corners held back.
pub(crate) fn glue(body: &Solid, sheet: &Sheet, dec: &mut Decider) -> Result<Glued, Refusal> {
    let done = |made: &Glued| matches!(made, Glued::Done(..));
    let mut by = |corners| {
        as_loose(
            [body, &sheet.solid],
            done,
            &mut Vec::new(),
            dec,
            |loose, _, dec| glue_with(body, sheet, (loose, corners), dec),
        )
    };
    let met = by(Corners::Met);
    let width = |made: &Result<Glued, Refusal>| match made {
        Ok(Glued::Done(solid, ..)) => solid.tolerance(),
        _ => f64::INFINITY,
    };
    let again = match &met {
        Ok(made) => done(made) && width(&met) > loosest(body.tolerance()),
        Err(refusal) => refusal.undecided().is_none(),
    };
    if again && narrower([body, &sheet.solid], Corners::Smooth) {
        let held = by(Corners::Smooth);
        if width(&held) < width(&met) {
            return held;
        }
    }
    met
}

/// How loose a body of this tolerance may be once a sheet is in it. Strips of one run may miss each
/// other by a joint, and a loose part stays as loose as it was. A wider gap is a
/// mistake.
pub(crate) fn loosest(tolerance: f64) -> f64 {
    4.0 * tolerance + 1.1 * ROUND_JOINT
}

fn glue_with(
    body: &Solid,
    sheet: &Sheet,
    how: (bool, Corners),
    dec: &mut Decider,
) -> Result<Glued, Refusal> {
    let mut near = Vec::new();
    let none: (&[Contact], &[OwnContact]) = (&[], &[]);
    let cuts = cuts(body, &sheet.solid, Some(sheet), none, how, &mut near, dec)?;
    let Some(mut cuts) = cuts else {
        return Ok(Glued::Lost);
    };
    cuts.open = true;
    let made = fitted(body, sheet, &mut cuts, near, dec);
    // A sheet that does not take the place of anything is none, whatever it
    // meets, and the proof that it meets nothing costs far more than its cuts.
    if matches!(made, Ok(Glued::Short(_) | Glued::Wide | Glued::Lost)) {
        return made;
    }
    Ok(match crossed(body, sheet, &cuts, dec)? {
        Some(p) => Glued::Crossed(p),
        None => made?,
    })
}

/// Where a sheet meets a face beside it off their common border, or no proof was
/// found that it does not. Nothing looked for a crossing of the two, so there must
/// be none.
fn crossed(
    body: &Solid,
    sheet: &Sheet,
    cuts: &Cuts<'_>,
    dec: &mut Decider,
) -> Result<Option<V>, Refusal> {
    let [own, strips] = &cuts.work.reads;
    for a in 0..body.faces().len() {
        for b in 0..sheet.solid.faces().len() {
            if !sheet.settles(body, a, b) || !own.boxes[a].meets(&strips.boxes[b]) {
                continue;
            }
            // A border that runs on past the face it is on is as loose there.
            let uses = sheet.solid.faces()[b].loops.iter().flatten();
            let parts = uses.flat_map(|u| &cuts.parts[1][u.edge]);
            let loose = parts.map(|piece| cuts.work.pieces[*piece].tol);
            let border = Border {
                wide: ROUND_JOINT.max(0.25 * sheet.reach),
                give: 1e-4 + loose.fold(0.0, f64::max),
            };
            let met = meeting([own, strips], [a, b], Some(border), dec)?;
            if met.is_some() {
                return Ok(met);
            }
        }
    }
    Ok(None)
}

/// [`glue`] with the body and the sheet cut along each other. What the sheet
/// meets beside its borders is left to [`crossed`].
fn fitted(
    body: &Solid,
    sheet: &Sheet,
    cuts: &mut Cuts<'_>,
    near: Vec<Vec<V>>,
    dec: &mut Decider,
) -> Result<Glued, Refusal> {
    let of = |cuts: &Cuts<'_>, side: usize, dec: &mut Decider| {
        let mut all = Vec::new();
        for (face, across) in cuts.inner[side].iter().enumerate() {
            let across: Vec<usize> = across.iter().copied().collect();
            all.extend(cuts.regions(side, face, &across, dec)?);
        }
        Ok::<_, Refusal>(all)
    };
    let mut new = of(cuts, 1, dec)?;
    // A part on the wrong side of an edge laid across its face is none.
    let wrong: BTreeSet<(usize, Dart)> = sheet
        .laid
        .iter()
        .flat_map(|laid| {
            let pieces = cuts.parts[1][laid.edge].iter();
            pieces.map(|piece| {
                let (piece, same) = cuts.stands[*piece];
                let forward = laid.forward != same;
                (laid.face, Dart { piece, forward })
            })
        })
        .collect();
    new.retain(|region| {
        let mut darts = region.loops.iter().flatten();
        !darts.any(|d| wrong.contains(&(region.face, *d)))
    });
    let over: BTreeSet<usize> = sheet
        .loose
        .iter()
        .flat_map(|edge| cuts.parts[1][*edge].iter().map(|p| cuts.stands[*p].0))
        .collect();
    let hangs: Vec<bool> = new
        .iter()
        .map(|region| {
            let mut darts = region.loops.iter().flatten();
            darts.any(|d| over.contains(&d.piece))
        })
        .collect();
    // The parts of the sheet in the material, or out of it where the sheet
    // adds some. The rest hangs over.
    let mut used = vec![false; new.len()];
    for (i, region) in new.iter().enumerate() {
        if hangs[i] {
            continue;
        }
        let [there, own] = &cuts.work.reads;
        let points = points_in(own, region);
        let on = cuts.partners.get(&(1, region.face)).is_some_and(|others| {
            others.iter().any(|other| {
                points
                    .iter()
                    .map(|p| there.beside(*other, *p, CONTACT))
                    .find(|place| !matches!(place, Place::On(_)))
                    == Some(Place::In)
            })
        });
        if on {
            continue;
        }
        let mut last = None;
        for p in points.iter().filter(|p| !on_boundary(there, **p)) {
            if !there.bounds.grown(1e-6).holds(*p) {
                last = Some(Ok(false));
                break;
            }
            match there.contains(*p, dec) {
                Err(error) if error.code == "tolerant.side" => last = Some(Err(error)),
                told => {
                    last = Some(told);
                    break;
                }
            }
        }
        // What is too thin to place is left out of a moved face. If it is
        // needed, the parts do not close without it.
        if last.is_none() && !sheet.faces.is_empty() {
            continue;
        }
        let inside = last.unwrap_or_else(|| {
            Err(refuse(
                "tolerant.side",
                "a part of a face is too thin to place",
            ))
        })?;
        used[i] = inside != sheet.adds;
    }
    let borders = |all: &[Region]| {
        let mut at: BTreeMap<Dart, usize> = BTreeMap::new();
        for (i, region) in all.iter().enumerate() {
            at.extend(region.loops.iter().flatten().map(|d| (*d, i)));
        }
        at
    };
    let back = |d: Dart| Dart {
        piece: d.piece,
        forward: !d.forward,
    };
    let of_new = borders(&new);
    // A cut is a curve along which a part of the sheet that counts ends.
    let mut cut: BTreeSet<usize> = BTreeSet::new();
    for (region, _) in new.iter().zip(&used).filter(|(_, used)| **used) {
        cut.extend(region.loops.iter().flatten().map(|d| d.piece));
    }
    let old = of(cuts, 0, dec)?;
    let of_old = borders(&old);
    let mut gone = vec![false; old.len()];
    let mut kept = vec![false; old.len()];
    let mut placed = vec![false; new.len()];
    let mut stack: Vec<usize> = (0..old.len())
        .filter(|i| sheet.faces.contains(&old[*i].face))
        .collect();
    for (d, region) in &of_old {
        let piece = &cuts.work.pieces[d.piece];
        let middle = 0.5 * (piece.range[0] + piece.range[1]);
        if sheet.gone.iter().any(|(curve, range)| {
            Arc::ptr_eq(curve, &piece.curve) && (range[0]..=range[1]).contains(&middle)
        }) {
            stack.push(*region);
        }
    }
    if stack.is_empty() {
        return Ok(Glued::Lost);
    }
    let clash = |p: V| {
        refuse(
            "tolerant.section",
            format!(
                "the strip does not part the body near ({:.4}, {:.4}, {:.4})",
                p[0], p[1], p[2]
            ),
        )
    };
    // The part beyond a border that is no cut, how it leaves the part before
    // it, above 0 where it rises on the side that part faces, and whether the
    // two go on into each other without a crease.
    let rise = |i: usize, d: Dart| -> Option<(usize, f64, bool)> {
        if cut.contains(&d.piece) {
            return None;
        }
        let j = *of_old.get(&back(d))?;
        let piece = &cuts.work.pieces[d.piece];
        let (p, way) = piece.curve.at(0.5 * (piece.range[0] + piece.range[1]));
        let way = unit(if d.forward { way } else { mul(way, -1.0) })?;
        let [a, b] = [i, j].map(|r| cuts.work.reads[0].normal(old[r].face, p));
        let rise = dot(cross(way, b), a);
        Some((j, rise, dot(a, b) > 0.0 && rise.abs() < 2e-3))
    };
    // The floor: the parts beside the edges that go, and those they go on into.
    let mut floor = vec![false; old.len()];
    let mut next = stack.clone();
    while let Some(i) = next.pop() {
        if std::mem::replace(&mut floor[i], true) {
            continue;
        }
        for d in old[i].loops.iter().flatten() {
            if let Some((j, _, true)) = rise(i, *d) {
                next.push(j);
            }
        }
    }
    let wedge = if sheet.adds { 1.0 } else { -1.0 };
    let stands = |i: usize, d: Dart| {
        sheet.faces.is_empty()
            && floor[i]
            && rise(i, d).is_some_and(|(j, rise, level)| !floor[j] && !level && rise * wedge < 0.0)
    };
    while let Some(i) = stack.pop() {
        if std::mem::replace(&mut gone[i], true) {
            continue;
        }
        for d in old[i].loops.iter().flatten() {
            if !cut.contains(&d.piece) {
                if !stands(i, *d) {
                    stack.extend(of_old.get(&back(*d)));
                }
                continue;
            }
            // The sheet takes over the dropped part's side of the curve.
            let next = of_new.get(d).filter(|r| used[**r]);
            let Some(&next) = next else {
                let p = cuts.work.pieces[d.piece].middle();
                if of_new.get(d).is_some_and(|r| hangs[*r]) {
                    return Ok(Glued::Short(p));
                }
                return Err(clash(p));
            };
            let mut sheets = vec![next];
            while let Some(r) = sheets.pop() {
                if std::mem::replace(&mut placed[r], true) {
                    continue;
                }
                for d in new[r].loops.iter().flatten() {
                    let own = of_new.get(&back(*d)).filter(|r| used[**r]);
                    if let Some(own) = own {
                        sheets.push(*own);
                        continue;
                    }
                    match (of_old.get(d), of_old.get(&back(*d))) {
                        (None, None) => {
                            return Ok(Glued::Short(cuts.work.pieces[d.piece].middle()));
                        }
                        (own, other) => {
                            stack.extend(own);
                            if let Some(other) = other {
                                kept[*other] = true;
                            }
                        }
                    }
                }
            }
        }
    }
    if let Some(i) = (0..old.len()).find(|i| gone[*i] && kept[*i]) {
        let d = old[i].loops[0][0];
        return Err(clash(cuts.work.pieces[d.piece].middle()));
    }
    // What stands on the floor. A boundary of the floor that is its foot all
    // round is closed by the piece of the floor's surface inside it.
    let mut feet: Vec<Stand> = Vec::new();
    let mut discs: Vec<Face> = Vec::new();
    for i in (0..old.len()).filter(|i| gone[*i] && floor[*i]) {
        for row in &old[i].loops {
            let Some(first) = row.iter().find(|d| stands(i, **d)) else {
                continue;
            };
            let whole = row
                .iter()
                .all(|d| stands(i, *d) && of_old.get(&back(*d)).is_some_and(|j| !gone[*j]));
            if !whole {
                let p = cuts.work.pieces[first.piece].middle();
                return Err(refuse(
                    "tolerant.section",
                    format!(
                        "a wall that stands where the strip goes, near ({:.4}, {:.4}, {:.4}), \
                         runs on past the strip or into another wall",
                        p[0], p[1], p[2]
                    ),
                ));
            }
            let face = &body.faces()[old[i].face];
            for row in simple_loops(row, &cuts.work.pieces) {
                let piece = &cuts.work.pieces[row[0].piece];
                feet.push(Stand {
                    surface: Arc::clone(&face.surface),
                    curve: Arc::clone(&piece.curve),
                    at: 0.5 * (piece.range[0] + piece.range[1]),
                    adds: sheet.adds,
                });
                let uses = row.iter().map(|d| Use {
                    edge: d.piece,
                    forward: d.forward,
                });
                discs.push(Face {
                    same: !face.same,
                    loops: vec![uses.collect()],
                    points: Vec::new(),
                    ..face.clone()
                });
            }
        }
    }
    // A strip wider than one face of its edge takes that face away. One that
    // rests on neither is a cut and no round.
    let rests = (0..new.len()).filter(|r| placed[*r]).any(|r| {
        let darts = new[r].loops.iter().flatten();
        darts.map(|d| d.piece).any(|piece| {
            let own = |edge: &usize| {
                cuts.parts[1][*edge]
                    .iter()
                    .any(|p| cuts.stands[*p].0 == piece)
            };
            sheet.on.iter().any(own)
        })
    });
    if !rests && sheet.faces.is_empty() {
        return Ok(Glued::Wide);
    }
    if !placed.contains(&true) {
        return Ok(Glued::Lost);
    }
    // A curve that no part of the sheet took part in cuts nothing.
    let real: BTreeSet<usize> = (0..new.len())
        .filter(|r| placed[*r])
        .flat_map(|r| new[r].loops.iter().flatten().map(|d| d.piece))
        .collect();
    let mut out = cuts.edges();
    let mut lost: Vec<Region> = Vec::new();
    let mut stays: Vec<Region> = Vec::new();
    let mut old: Vec<(Region, bool)> = old.into_iter().zip(gone).collect();
    for face in 0..body.faces().len() {
        let (own, rest): (Vec<_>, Vec<_>) = old.into_iter().partition(|(r, _)| r.face == face);
        old = rest;
        if cuts.inner[0][face].is_subset(&real) {
            for (region, gone) in own {
                if gone {
                    lost.push(region);
                } else {
                    stays.push(region);
                }
            }
            continue;
        }
        let dropped: BTreeSet<Dart> = own
            .iter()
            .filter(|(_, gone)| *gone)
            .flat_map(|(r, _)| r.loops.iter().flatten().copied())
            .collect();
        cuts.inner[0][face].retain(|piece| real.contains(piece));
        let across: Vec<usize> = cuts.inner[0][face].iter().copied().collect();
        for region in cuts.regions(0, face, &across, dec)? {
            if region.loops.iter().flatten().any(|d| dropped.contains(d)) {
                lost.push(region);
            } else {
                stays.push(region);
            }
        }
    }
    // A hollow that the dropped part holds goes with it. No curve reaches it,
    // so one point tells.
    let shells = body.shells();
    if shells.len() > 1 && !sheet.adds {
        let mut part = cuts.edges();
        part.faces_mut().extend(lost.iter().map(|r| cuts.face(r)));
        for r in (0..new.len()).filter(|r| placed[*r]) {
            let mut face = cuts.face(&new[r]);
            face.turn_over();
            part.faces_mut().push(face);
        }
        for disc in &discs {
            let mut face = disc.clone();
            face.turn_over();
            part.faces_mut().push(face);
        }
        part.compact();
        let part = Read::new(&part, dec)?;
        for faces in &shells {
            let whole = faces.iter().all(|face| {
                cuts.inner[0][*face].is_empty() && lost.iter().all(|r| r.face != *face)
            });
            let read = &cuts.work.reads[0];
            let first = faces
                .iter()
                .find_map(|f| read.points_in(*f).first().copied());
            if let (true, Some(p)) = (whole, first)
                && part.bounds.holds(p)
                && part.contains(p, dec)?
            {
                stays.retain(|region| !faces.contains(&region.face));
            }
        }
    }
    let own = body.faces().first().map_or(0, |face| face.body);
    out.faces_mut()
        .extend(stays.iter().map(|region| cuts.face(region)));
    let first = out.faces().len();
    let mut made = Vec::new();
    for r in (0..new.len()).filter(|r| placed[*r]) {
        made.push((out.faces().len(), new[r].face));
        out.faces_mut().push(Face {
            body: own,
            ..cuts.face(&new[r])
        });
    }
    debug_assert_eq!(first + made.len(), out.faces().len());
    out.faces_mut()
        .extend(discs.into_iter().map(|disc| Face { body: own, ..disc }));
    finish(&mut out, &[body], dec)?;
    Ok(Glued::Done(Box::new(out), made, feet, near))
}

/// How far a curve two faces share may be from a corner on it. Off the
/// surfaces by the error of its fit, it is off to the side by that over the
/// sine of their angle. A line or a circle that the two surfaces share is not
/// fitted, and is where it is: two of them a hair apart each keep their corners.
fn aside(curve: &Curve, surfaces: &[Arc<Surface>; 2], p: V) -> f64 {
    if !matches!(curve, Curve::Spline(_)) {
        return 0.0;
    }
    let [m, n] = [0, 1].map(|side| surfaces[side].foot(p, None).normal);
    2.0 * FIT_STRAY / norm(crate::geom::cross(m, n)).max(1e-3)
}

/// The corners among `both` that a curve two faces share passes, in the order
/// of its parameter.
fn corners_on(
    work: &Work<'_>,
    curve: &Curve,
    range: [f64; 2],
    closed: bool,
    both: &[usize],
    reach_of: &dyn Fn(&Vertex) -> f64,
) -> Vec<(f64, usize)> {
    let period = curve.period();
    let speed = |t: f64| norm(curve.at(t).1);
    let mut at: Vec<(f64, usize)> = Vec::new();
    for &v in both {
        let p = work.paving.vertices[v].p;
        let reach = reach_of(&work.paving.vertices[v]);
        let mut t = curve.project(p, 0.5 * (range[0] + range[1]));
        if closed && period.is_none() && t >= range[1] - 1e-9 {
            t = range[0];
        }
        let mut meets = Vec::new();
        if dist(curve.point(t), p) <= reach && (closed || (range[0]..=range[1]).contains(&t)) {
            meets.push(t);
        }
        // A curve may come back to the corner it left, and meets it at both
        // ends.
        for end in range.into_iter().filter(|_| !closed) {
            if dist(curve.point(end), p) <= reach {
                meets.retain(|t| (t - end).abs() * speed(end) > 4.0 * reach);
                meets.push(end);
            }
        }
        at.extend(meets.into_iter().map(|t| (t, v)));
    }
    at.sort_by(|a, b| a.0.total_cmp(&b.0));
    at.dedup_by(|b, a| {
        let reach = reach_of(&work.paving.vertices[a.1]);
        a.1 == b.1 && (b.0 - a.0) * speed(a.0) <= 4.0 * reach
    });
    at
}

/// Makes a corner wherever a curve two faces share crosses an edge of one of
/// them inside the other and the search of edges against faces left none.
///
/// The search of an edge against a face and the search of two faces for
/// their curve read the same place by different means, and within a few
/// tolerances of a contact one may find what the other does not. A crossing
/// that only the curve shows is still a contact of the edge and the face. It
/// is recorded on the edge, in the face and on the curve before anything is
/// cut, so that every later step reads the one record (Jackson, "Boundary
/// representation modelling with local tolerances", 1995, section 5: new
/// edges are compared again; OpenCASCADE's "BOPAlgo_PaveFiller::PostTreatFF").
fn stake(
    work: &mut Work<'_>,
    on: &mut [Vec<BTreeSet<usize>>; 2],
    faces: [usize; 2],
    section: &Section,
    both: &mut Vec<usize>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let curve = Arc::new(section.curve.clone());
    let surfaces: [Arc<Surface>; 2] = std::array::from_fn(|side| {
        Arc::clone(&work.reads[side].solid.faces()[faces[side]].surface)
    });
    let reach_of = |v: &Vertex| 10.0 * JOIN + 2.0 * v.tol + aside(&curve, &surfaces, v.p);
    // Each corner made may be the one another crossing was missing.
    for _ in 0..64 {
        let at = corners_on(work, &curve, section.range, section.closed, both, &reach_of);
        let all = missed(work, faces, &curve, section.range, &at, &reach_of, dec)?;
        let Some(&(side, edge, t, p)) = all.first() else {
            return Ok(());
        };
        dec.charge_work(4)?;
        let v = work.paving.vertex_at(p, 0.0);
        work.pave(side, edge, t, v);
        // The edge may be this far off the curve the faces share.
        let loose = work.edge_tol(side, edge);
        work.paving.widen(v, loose);
        let other = faces[1 - side];
        work.through.insert(([side, edge, other], v));
        work.held[1 - side][other].insert(v);
        on[1 - side][other].insert(v);
        for (face, _) in &work.reads[side].users[edge] {
            on[side][*face].insert(v);
        }
        if both.contains(&v) {
            // The corner was known and the curve still misses it: no
            // further corner brings the two together.
            return Ok(());
        }
        both.push(v);
    }
    Ok(())
}

/// Adds the parts of a curve two faces share that are inside both.
///
/// Every place where the curve crosses a boundary of either face is a corner
/// found before. So between two corners it is inside a face or outside it from
/// end to end, and one point clear of the boundary tells which. A part is added,
/// or is outside one face, or runs along an edge that lies in the other face.
/// Any other is refused: no part of a curve that was found is dropped.
#[allow(clippy::too_many_arguments)]
fn add_curve(
    work: &mut Work<'_>,
    parts: &[Vec<Vec<usize>>; 2],
    stands: &[(usize, bool)],
    shared: &mut BTreeSet<usize>,
    inner: &mut [Vec<BTreeSet<usize>>; 2],
    faces: [usize; 2],
    section: Section,
    both: &[usize],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let Section {
        curve,
        range,
        closed,
    } = section;
    let curve = Arc::new(curve);
    let period = curve.period();
    let span = range[1] - range[0];
    let surfaces: [Arc<Surface>; 2] = std::array::from_fn(|side| {
        Arc::clone(&work.reads[side].solid.faces()[faces[side]].surface)
    });
    let aside = |p: V| aside(&curve, &surfaces, p);
    let reach_of = |v: &Vertex| 10.0 * JOIN + 2.0 * v.tol + aside(v.p);
    let at = corners_on(work, &curve, range, closed, both, &reach_of);
    dec.charge_work(4)?;
    // Every such place was made a corner before the edges were cut.
    if let Some(&(_, _, _, p)) = missed(work, faces, &curve, range, &at, &reach_of, dec)?.first() {
        return Err(refuse(
            "tolerant.section",
            format!(
                "a curve two faces share crosses an edge near ({:.4}, {:.4}, {:.4}) where no corner was found",
                p[0], p[1], p[2]
            ),
        ));
    }
    // The parts between corners, with the corner at each end that has one.
    let mut stops: Vec<(f64, Option<usize>)> = at.iter().map(|(t, v)| (*t, Some(*v))).collect();
    if closed {
        let first = stops.first().copied().unwrap_or((range[0], None));
        stops.push((first.0 + span, first.1));
        if at.is_empty() {
            stops.insert(0, first);
        }
    } else {
        if at.first().is_none_or(|first| first.0 > range[0]) {
            stops.insert(0, (range[0], None));
        }
        if at.last().is_none_or(|last| last.0 < range[1]) {
            stops.push((range[1], None));
        }
    }
    let twice = !closed && at.len() > 1 && at[0].1 == at[at.len() - 1].1;
    // Which side of each face every part is on, where a point of it is clear
    // of the face's boundary.
    let place_at = |t: f64| {
        curve.point(if closed && period.is_none() && t > range[1] {
            t - span
        } else {
            t
        })
    };
    let mut told: Vec<[Option<bool>; 2]> = stops
        .windows(2)
        .map(|pair| {
            let (from, to) = (pair[0].0, pair[1].0);
            std::array::from_fn(|side| {
                // The middle first, then ever finer.
                (1..=4).find_map(|depth: i32| {
                    let n = 1 << depth;
                    (1..n).step_by(2).find_map(|k| {
                        let p = place_at(from + (to - from) * f64::from(k) / f64::from(n));
                        match work.reads[side].beside(faces[side], p, CONTACT) {
                            Place::In => Some(true),
                            Place::Out => Some(false),
                            Place::On(_) => None,
                        }
                    })
                })
            })
        })
        .collect();
    // A corner where an edge of a face goes through the other face is where
    // the curve goes through that edge: the curve is in the face on one side
    // of the corner and out of it on the other. So a part too near the
    // boundary for a point to tell is told by the part beyond its corner,
    // however little it leaves the boundary: an edge that goes through a
    // face twice leaves two corners and the curve between them.
    let goes = |work: &Work<'_>, side: usize, v: usize| {
        let uses = work.reads[side].solid.faces()[faces[side]].loops.iter();
        uses.flatten().any(|u| {
            work.through.iter().any(|(key, w)| {
                *key == [side, u.edge, faces[1 - side]]
                    && work.paving.stand(*w) == work.paving.stand(v)
            })
        })
    };
    // A part that runs along an edge of the face which lies in the other
    // face is on the boundary, and stays untold. So does one along an edge that
    // was not asked if it does.
    let along = |work: &Work<'_>, side: usize, k: usize| {
        let p = place_at(0.5 * (stops[k].0 + stops[k + 1].0));
        let read = &work.reads[side];
        let uses = read.solid.faces()[faces[side]].loops.iter();
        uses.flatten().any(|u| {
            let other = faces[1 - side];
            read.nearest_on(u.edge, p).gap <= CONTACT + read.solid.edges()[u.edge].tol
                && (work.unasked.contains(&[side, u.edge, other])
                    || work.lies[side][u.edge]
                        .iter()
                        .any(|(face, _)| *face == other))
        })
    };
    for side in 0..2 {
        let n = told.len();
        for _ in 0..n {
            let mut changed = false;
            for k in 0..n {
                if told[k][side].is_some() || along(work, side, k) {
                    continue;
                }
                let before = if k > 0 {
                    Some(k - 1)
                } else {
                    (closed && n > 1).then_some(n - 1)
                };
                let after = if k + 1 < n {
                    Some(k + 1)
                } else {
                    (closed && n > 1).then_some(0)
                };
                for (other, corner) in [(before, stops[k].1), (after, stops[k + 1].1)] {
                    if let (Some(other), Some(v)) = (other, corner)
                        && let Some(there) = told[other][side]
                        && goes(work, side, v)
                    {
                        told[k][side] = Some(!there);
                        changed = true;
                        break;
                    }
                }
            }
            if !changed {
                break;
            }
        }
    }
    for (part, pair) in stops.windows(2).enumerate() {
        let ([from, to], known) = ([pair[0].0, pair[1].0], [pair[0].1, pair[1].1]);
        // A closed spline has no parameters past its end.
        let on = |t: f64| {
            if closed && period.is_none() && t > range[1] {
                t - span
            } else {
                t
            }
        };
        let point = |t: f64| curve.point(on(t));
        let long: f64 = (0..8)
            .map(|k| {
                let at = |k: i32| point(from + (to - from) * f64::from(k) / 8.0);
                dist(at(k), at(k + 1))
            })
            .sum();
        if long <= CONTACT {
            continue;
        }
        let sides = told[part];
        match sides {
            [Some(false), _] | [_, Some(false)] | [None, None] => continue,
            [None, _] | [_, None] => {
                // Along an edge of one face, which was added where it lies in
                // the other.
                let side = usize::from(sides[1].is_none());
                let p = point(0.5 * (from + to));
                let read = &work.reads[side];
                let added = read.solid.faces()[faces[side]]
                    .loops
                    .iter()
                    .flatten()
                    .any(|u| {
                        read.nearest_on(u.edge, p).gap <= CONTACT + read.solid.edges()[u.edge].tol
                            && work.lies[side][u.edge]
                                .iter()
                                .any(|(face, _)| *face == faces[1 - side])
                    });
                // An edge that was not asked whether it lies in the other face,
                // as one of the face a strip rests on is not, may still keep
                // within a touch of it from corner to corner. The curve and the
                // edge are one there, and the edge's own piece is what the two
                // faces share.
                let run = match known {
                    [Some(a), Some(b)] if !added && on(from) < on(to) => {
                        // A closed spline read by itself has one place for its
                        // joint and two for its ends.
                        let part = match &*curve {
                            Curve::Spline(whole) => {
                                Arc::new(Curve::Spline(whole.part([on(from), on(to)])))
                            }
                            _ => Arc::clone(&curve),
                        };
                        let piece = Piece {
                            curve: part,
                            range: [on(from), on(to)],
                            ends: [a, b],
                            tol: 0.0,
                        };
                        let off = aside(piece.middle());
                        let uses = read.solid.faces()[faces[side]].loops.iter().flatten();
                        uses.flat_map(|u| &parts[side][u.edge])
                            .map(|own| stands[*own].0)
                            .find(|own| runs_with(&piece, &work.pieces[*own], off).is_some())
                    }
                    _ => None,
                };
                if let Some(own) = run {
                    let other = 1 - side;
                    let uses = work.reads[other].solid.faces()[faces[other]].loops.iter();
                    let bounds = uses
                        .flatten()
                        .flat_map(|u| &parts[other][u.edge])
                        .any(|piece| stands[*piece].0 == own);
                    if !bounds {
                        inner[other][faces[other]].insert(own);
                        shared.insert(own);
                    }
                    continue;
                }
                if !added {
                    return Err(refuse(
                        "tolerant.section",
                        format!(
                            "two faces run along each other near ({:.4}, {:.4}, {:.4}), too close to tell apart",
                            p[0], p[1], p[2]
                        ),
                    ));
                }
                continue;
            }
            [Some(true), Some(true)] => {}
        }
        let ends = match known {
            [Some(a), Some(b)] => [a, b],
            // A closed curve inside both faces has its one corner anywhere.
            [None, None] if closed => [work.paving.vertex_at(point(from), 0.0); 2],
            _ => {
                return Err(stops_at(point(if known[0].is_none() { from } else { to })));
            }
        };
        // Both ends of a curve at one corner would leave a reader to guess which
        // end an edge from there starts at.
        let curve = match &*curve {
            Curve::Spline(whole) if twice => Arc::new(Curve::Spline(whole.part([from, to]))),
            _ => Arc::clone(&curve),
        };
        let joint = range[1];
        let mut add = |work: &mut Work<'_>, range: [f64; 2], ends| {
            let off = aside(curve.point(0.5 * (range[0] + range[1])));
            add_section(work, parts, inner, faces, &curve, range, ends, off);
        };
        if !closed || period.is_some() || to <= joint + 1e-9 {
            add(work, [from, to], ends);
        } else if from >= joint - 1e-9 {
            add(work, [from - span, to - span], ends);
        } else {
            let v = work.paving.vertex_at(curve.point(joint), 0.0);
            add(work, [from, joint], [ends[0], v]);
            add(work, [range[0], to - span], [v, ends[1]]);
        }
    }
    Ok(())
}

/// Where a curve meets an edge of a face: on the curve, on the edge, which edge
/// it is, and the sine of the angle between them.
struct Meeting {
    at: f64,
    on: f64,
    edge: usize,
    sine: f64,
}

/// The meetings of a curve with the edges of a face.
fn meetings(
    read: &Read<'_>,
    face: usize,
    curve: &Arc<Curve>,
    range: [f64; 2],
    skip: &dyn Fn(usize) -> bool,
) -> Vec<Meeting> {
    let whole = Edge {
        curve: Arc::clone(curve),
        range,
        ends: [0, 0],
        tol: 0.0,
    };
    let chords = Chords::of(&whole, read.chords.first().map_or(1e-3, |c| c.sag));
    let mut out = Vec::new();
    for u in read.solid.faces()[face].loops.iter().flatten() {
        if skip(u.edge) {
            continue;
        }
        let e = &read.solid.edges()[u.edge];
        let reach = JOIN + e.tol;
        let own = &read.chords[u.edge];
        if !own.bounds.grown(reach).meets(&chords.bounds) {
            continue;
        }
        let slack = reach + 2.0 * (own.sag + chords.sag);
        for i in 0..chords.p.len() - 1 {
            for j in 0..own.p.len() - 1 {
                let (gap, s, t) =
                    chord_gap([chords.p[i], chords.p[i + 1]], [own.p[j], own.p[j + 1]]);
                if gap > slack {
                    continue;
                }
                let start = [
                    chords.t[i] + s * (chords.t[i + 1] - chords.t[i]),
                    own.t[j] + t * (own.t[j + 1] - own.t[j]),
                ];
                if let Some([s, t]) = meet(&whole, e, start, reach) {
                    let sine = curve
                        .tangent(s)
                        .zip(e.curve.tangent(t))
                        .map_or(0.0, |(a, b)| norm(crate::geom::cross(a, b)));
                    out.push(Meeting {
                        at: s,
                        on: t,
                        edge: u.edge,
                        sine,
                    });
                }
            }
        }
    }
    out
}

/// Where a curve two faces share crosses an edge of one of them inside the
/// other, away from every corner on the curve: the edge's side, the edge, the
/// place on it and the point.
fn missed(
    work: &Work<'_>,
    faces: [usize; 2],
    curve: &Arc<Curve>,
    range: [f64; 2],
    at: &[(f64, usize)],
    reach_of: &dyn Fn(&Vertex) -> f64,
    dec: &mut Decider,
) -> Result<Vec<(usize, usize, f64, V)>, Refusal> {
    let mut out = Vec::new();
    let turn = Some(range[1] - range[0]);
    for side in 0..2 {
        let read = &work.reads[side];
        let other = faces[1 - side];
        let surface = &work.reads[1 - side].solid.faces()[other].surface;
        let lies = |edge: usize| work.lies[side][edge].iter().any(|(face, _)| *face == other);
        for Meeting {
            at: s,
            on,
            edge,
            sine,
        } in meetings(read, faces[side], curve, range, &lies)
        {
            let p = curve.point(s);
            let reach = JOIN + read.solid.edges()[edge].tol;
            let known = at.iter().any(|(t, v)| {
                let v = &work.paving.vertices[*v];
                dist(v.p, p) <= reach_of(v) + (reach + 2.0 * FIT_STRAY) / sine.max(1e-3)
                    || one_contact(s, *t, turn, |range| {
                        along_edge(curve, range, read, edge, reach.max(CONTACT))
                    })
            });
            // Two curves that only touch do not cross.
            if sine <= 1e-3 || known || work.reads[1 - side].beside(other, p, reach) != Place::In {
                continue;
            }
            // The edge has one corner for all of a stretch over which it keeps
            // to the other surface, and this is where that was decided.
            let e = &read.solid.edges()[edge];
            let turn = e.curve.period().filter(|_| e.ends[0] == e.ends[1]);
            let mut same = false;
            for (t, v) in &work.paves[side][edge] {
                let v = work.paving.stand(*v);
                if same || !at.iter().any(|(_, w)| *w == v) {
                    continue;
                }
                let mut failed = None;
                same = one_contact(on, *t, turn, |range| {
                    along_surface(&e.curve, range, surface, reach.max(CONTACT), dec).unwrap_or_else(
                        |refusal| {
                            failed = Some(refusal);
                            false
                        },
                    )
                });
                if let Some(refusal) = failed {
                    return Err(refusal);
                }
            }
            if !same {
                out.push((side, edge, on, p));
            }
        }
    }
    Ok(out)
}

/// A point at which two faces of one solid go through each other, if they do.
/// Between two meetings with the edges of either face, a curve their surfaces
/// share is inside a face or outside it, so one point of each part tells.
/// Only `within` a box is asked.
pub(crate) fn through(
    read: &Read<'_>,
    faces: [usize; 2],
    within: &Bounds,
    dec: &mut Decider,
) -> Result<Option<V>, Refusal> {
    let common = read.boxes[faces[0]]
        .overlap(&read.boxes[faces[1]])
        .overlap(within);
    if (0..3).any(|i| common.low[i] > common.high[i]) {
        return Ok(None);
    }
    let surfaces = faces.map(|face| &*read.solid.faces()[face].surface);
    dec.charge_work(4)?;
    let place = common.grown(1e-3 * (1.0 + common.size()));
    // Two faces of one surface share no curve: they lie in each other or
    // apart, and neither goes through the other. Surfaces of two kinds that
    // lie in each other are told as a Boolean tells them.
    if surfaces[0] == surfaces[1] || one_surface([read, read], faces[0], faces[1], &place, dec)? {
        return Ok(None);
    }
    // An edge of the one that goes through the other, inside it. A curve the
    // two share that reaches a boundary of either ends at such a place.
    for (own, other) in [(0, 1), (1, 0)] {
        for u in read.solid.faces()[faces[own]].loops.iter().flatten() {
            let e = &read.solid.edges()[u.edge];
            let reach = JOIN + e.tol;
            if !read.chords[u.edge].bounds.grown(reach).meets(&place) {
                continue;
            }
            dec.charge_work(1)?;
            for hit in roots::crossings(&e.curve, e.range, surfaces[other], reach, dec)? {
                let p = e.curve.point(hit.t);
                if place.holds(p)
                    && read.beside(faces[other], p, CONTACT) == Place::In
                    && roots::goes_through(&e.curve, hit.t, e.range, surfaces[other], reach)
                {
                    return Ok(Some(p));
                }
            }
        }
    }
    for section in sections(surfaces[0], surfaces[1], &place, &[], dec)?.curves {
        let curve = Arc::new(section.curve);
        let mut stops = section.range.to_vec();
        for face in faces {
            let found = meetings(read, face, &curve, section.range, &|_| false);
            stops.extend(found.into_iter().map(|m| m.at));
        }
        stops.sort_by(f64::total_cmp);
        for pair in stops.windows(2) {
            let p = curve.point(0.5 * (pair[0] + pair[1]));
            if curve.length([pair[0], pair[1]]) > CONTACT
                && faces
                    .iter()
                    .all(|face| read.beside(*face, p, CONTACT) == Place::In)
            {
                return Ok(Some(p));
            }
        }
    }
    Ok(None)
}

/// Cuts a boundary that comes back to a corner into boundaries that touch
/// there, as OpenCASCADE's `BOPAlgo_WireSplitter` does. A seam is travelled
/// both ways, and so are the two edges of a line where the face touches
/// another: a boundary is not cut at a corner that it passes along either, nor
/// so that a part of the line goes with each side of the cut.
fn simple_loops(row: &[Dart], pieces: &[Piece]) -> Vec<Vec<Dart>> {
    // A face that another touches along its seam has the seam as two edges,
    // one for the material on either side ([`Solid::part_edges`]). The two run
    // along each other, one each way, as the two uses of a seam do.
    let seam = |d: &Dart| {
        row.iter().any(|other| {
            if other.piece == d.piece {
                return other.forward != d.forward;
            }
            runs_with(&pieces[d.piece], &pieces[other.piece], 0.0)
                .is_some_and(|same| same == (other.forward != d.forward))
        })
    };
    let along: Vec<bool> = row.iter().map(seam).collect();
    let mut out = Vec::new();
    // Places in the row of the boundary that is still open.
    let mut path: Vec<usize> = Vec::new();
    for (i, d) in row.iter().enumerate() {
        path.push(i);
        let end = ends(pieces, *d)[1];
        let Some(start) = path.iter().rposition(|k| ends(pieces, row[*k])[0] == end) else {
            continue;
        };
        // The darts that pass the corner beside the part that would go.
        let before = match start.checked_sub(1) {
            Some(k) => path[k],
            None => (path[0] + row.len() - 1) % row.len(),
        };
        let after = (i + 1) % row.len();
        if !along[before] && !along[after] && path[start..].iter().all(|k| !along[*k]) {
            out.push(path.split_off(start).iter().map(|k| row[*k]).collect());
        }
    }
    if !path.is_empty() {
        out.push(path.iter().map(|k| row[*k]).collect());
    }
    out
}

/// Whether a piece runs along another from end to end, and if so whether both
/// go the same way. `off` is how far to the side a fitted curve may be.
fn runs_with(p: &Piece, q: &Piece, off: f64) -> Option<bool> {
    if p.ends != q.ends && p.ends != [q.ends[1], q.ends[0]] {
        return None;
    }
    let reach = JOIN * 4.0 + p.tol + q.tol + off;
    // Every smooth piece of either is read against the other.
    let along = |p: &Piece, q: &Piece| {
        p.curve.samples(p.range).into_iter().all(|s| {
            let at = p.curve.point(s);
            let t = q.curve.project(at, 0.5 * (q.range[0] + q.range[1]));
            let t = t.clamp(q.range[0], q.range[1]);
            dist(q.curve.point(t), at) <= reach
        })
    };
    (along(p, q) && along(q, p)).then(|| {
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

/// Adds one piece of a shared curve to both faces, `off` to the side at most. Where an edge already runs there, such as the seam of a drill in a wall it
/// halves, the edge's own piece is the shared one: two pieces in one place
/// have no order round their ends.
#[allow(clippy::too_many_arguments)]
fn add_section(
    work: &mut Work<'_>,
    parts: &[Vec<Vec<usize>>; 2],
    inner: &mut [Vec<BTreeSet<usize>>; 2],
    [a, b]: [usize; 2],
    curve: &Arc<Curve>,
    range: [f64; 2],
    ends: [usize; 2],
    off: f64,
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
    let there = inner[0][a]
        .iter()
        .chain(&inner[1][b])
        .copied()
        .find(|i| runs_with(&piece, &work.pieces[*i], off).is_some());
    let own = there.unwrap_or(work.pieces.len());
    if there.is_none() {
        work.pieces.push(piece);
    }
    for (side, face, other) in [(0, a, b), (1, b, a)] {
        // A face's own boundary, a seam too, cuts it as it is.
        let bounds = work.reads[side].solid.faces()[face]
            .loops
            .iter()
            .flatten()
            .any(|u| parts[side][u.edge].contains(&own));
        if !bounds {
            inner[side][face].insert(own);
            if own >= work.of_edges {
                work.passes
                    .entry([side, face, own])
                    .or_default()
                    .insert(other);
            }
        }
    }
}

/// Whether a point is on a solid's boundary, within the distance of a contact.
fn on_boundary(read: &Read<'_>, p: V) -> bool {
    (0..read.solid.faces().len()).any(|face| {
        read.boxes[face].grown(CONTACT).holds(p)
            && read.solid.faces()[face].surface.foot(p, None).signed.abs() <= CONTACT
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
        let inside = points_in(read, region);
        if inside.is_empty() {
            return Err(refuse(
                "tolerant.side",
                "a part of a face is too thin to place",
            ));
        }
        let there = &work.reads[1 - region.side];
        for &other in others {
            // The other face's boundary cuts this one, so a point clear of it
            // tells for the whole part.
            let told = inside
                .iter()
                .map(|p| (*p, there.beside(other, *p, CONTACT)))
                .find(|(_, place)| !matches!(place, Place::On(_)));
            if let Some((p, Place::In)) = told {
                let (n, m) = (read.normal(region.face, p), there.normal(other, p));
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
    // Groups that no point places, and why the first of them is not placed.
    let mut unplaced: BTreeSet<usize> = BTreeSet::new();
    let mut why: Option<Refusal> = None;
    for i in 0..all.len() {
        if classes[i].is_some() {
            continue;
        }
        let r = root(&mut group, i);
        if unplaced.contains(&r) {
            continue;
        }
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
                let Some(class) = found else {
                    unplaced.insert(r);
                    why = why.or(last);
                    continue;
                };
                known.insert(r, class);
                class
            }
        };
        classes[i] = Some(class);
    }
    // A part that no point places lies along the other body's boundary, as a
    // strip of a wall that a bore breaks through by next to nothing. Along a
    // curve the faces share they go through each other, so the part is on
    // the other side of the other body from the part beside it there.
    while !unplaced.is_empty() {
        let mut placed: Option<(usize, Class)> = None;
        'search: for i in 0..all.len() {
            if classes[i].is_some() {
                continue;
            }
            let region = &all[i];
            for d in region.loops.iter().flatten() {
                if d.piece < work.of_edges || work.touching.contains(&d.piece) {
                    continue;
                }
                let beside = all.iter().enumerate().find_map(|(j, other)| {
                    let shares = j != i
                        && other.side == region.side
                        && other.loops.iter().flatten().any(|e| e.piece == d.piece);
                    match classes[j].filter(|_| shares) {
                        Some(Class::In) => Some(Class::Out),
                        Some(Class::Out) => Some(Class::In),
                        _ => None,
                    }
                });
                if let Some(class) = beside {
                    placed = Some((root(&mut group, i), class));
                    break 'search;
                }
            }
        }
        let Some((r, class)) = placed else {
            return Err(why.unwrap_or_else(|| {
                refuse("tolerant.side", "a part of a face is too thin to place")
            }));
        };
        for i in 0..all.len() {
            if classes[i].is_none() && root(&mut group, i) == r {
                classes[i] = Some(class);
            }
        }
        unplaced.remove(&r);
    }
    let classes: Vec<Class> = classes.into_iter().map(|c| c.expect("a class")).collect();
    // Two faces go through each other along the curve they share, so of each
    // face one side of it is in the other body and one is out.
    // A piece may part two faces of one body, where they touch along it. And
    // where a face of each only touches the other's, both sides are alike.
    let mut sides: BTreeMap<[usize; 3], Vec<Class>> = BTreeMap::new();
    for (region, class) in all.iter().zip(&classes) {
        for d in region.loops.iter().flatten() {
            if d.piece >= work.of_edges {
                sides
                    .entry([region.side, region.face, d.piece])
                    .or_default()
                    .push(*class);
            }
        }
    }
    for ([_, _, piece], found) in sides {
        let good = if work.touching.contains(&piece) {
            found.windows(2).all(|pair| pair[0] == pair[1])
        } else {
            matches!(found[..], [Class::In, Class::Out] | [Class::Out, Class::In])
        };
        if !good {
            let p = work.pieces[piece].middle();
            return Err(refuse(
                "tolerant.section",
                format!(
                    "the two bodies are too close to tell apart near ({:.4}, {:.4}, {:.4})",
                    p[0], p[1], p[2]
                ),
            ));
        }
    }
    Ok(classes)
}

#[cfg(test)]
mod zone_tests {
    use super::*;

    /// A cylinder, the plane that touches it along a line and a plane tilted a little
    /// against that line meet exactly only some way along it. A corner that is within
    /// its tolerance of all three already stays as wide as it was.
    #[test]
    fn a_corner_on_faces_that_touch_is_not_carried_along_the_contact() {
        let frame = |o: V, z: V| Frame::new(o, z, None).expect("a direction");
        let surfaces = [
            Surface::Cylinder {
                f: frame([0.0; 3], [1.0, 0.0, 0.0]),
                r: 1.0,
            },
            Surface::Plane(frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0])),
            Surface::Plane(frame([0.0, 0.0, 1.0 - 0.000_84], [-0.004_6, 0.0, 1.0])),
        ];
        let vertex = |p, tol| Vertex { p, tol };
        let solid = Solid::of(
            vec![
                vertex([0.0, 0.0, 1.0], 0.006_5),
                vertex([0.0, 0.0, 3.0], 0.0),
            ],
            vec![Edge {
                curve: Arc::new(Curve::Line {
                    o: [0.0, 0.0, 1.0],
                    d: [0.0, 0.0, 1.0],
                }),
                range: [0.0, 2.0],
                ends: [0, 1],
                tol: 0.0,
            }],
            surfaces
                .into_iter()
                .map(|surface| Face {
                    surface: Arc::new(surface),
                    same: true,
                    loops: vec![vec![Use {
                        edge: 0,
                        forward: true,
                    }]],
                    points: Vec::new(),
                    origins: Vec::new(),
                    tol: 0.0,
                    moved: 0.0,
                    body: 0,
                })
                .collect(),
        );
        let together = common_point(
            solid.faces().iter().map(|f| &*f.surface).collect(),
            solid.vertices()[0].p,
            false,
        );
        assert!(
            together.is_some_and(|p| (p[0] - 0.1826).abs() < 1e-3),
            "{together:?}"
        );
        assert!(zones(&solid, Corners::Held)[0].tol < 0.012);
        assert!(zones(&solid, Corners::Met)[0].tol > 0.1);
    }

    #[test]
    fn faces_that_run_on_into_each_other_leave_a_corner_where_it_is() {
        let plane = |o: V, z: V| Surface::Plane(Frame::new(o, z, None).expect("a direction"));
        let side = plane([0.0; 3], [0.0, 1.0, 0.0]);
        let low = plane([0.0; 3], [0.0, 0.0, 1.0]);
        // A millionth of a millimetre higher, and so flat to the first that the two
        // cross a thousand times as far away.
        let high = plane([0.0, 0.0, 1e-6], [-1e-3, 0.0, 1.0]);
        let corner = |third: &Surface, smooth| {
            let start = [0.0, 1e-3, 1e-3];
            common_point(vec![&side, &low, third], start, smooth).expect("a corner")
        };
        assert!(norm(corner(&high, true)) < 1e-5);
        assert!((corner(&high, false)[0] + 1e-3).abs() < 1e-5);
        // Faces that cross at an angle still fix it.
        let steep = plane([0.2, 0.0, 0.0], [1.0, 0.0, 1.0]);
        assert!((corner(&steep, true)[0] - 0.2).abs() < 1e-5);
    }
}

#[cfg(test)]
mod corner_tests {
    use super::*;

    /// A circle that touches a straight cut from below, at a corner a little beside
    /// its highest point and that little under the line, as a fitted corner may be.
    /// Read close in, the circle leaves upward, past the line it stays under.
    #[test]
    fn a_circle_that_touches_a_cut_beside_its_top_parts_the_face() {
        // The corner is this far before the top, on the circle and under the line.
        let beside = 7.7e-4_f64;
        let centre = [5.0 + beside, 3.0, 0.0];
        let touch = [5.0, 3.0 + (4.0 - beside * beside).sqrt(), 0.0];
        let turn = (touch[1] - centre[1]).atan2(touch[0] - centre[0]);
        let points = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 5.0, 0.0],
            [10.0, 10.0, 0.0],
            [5.2, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 5.0, 0.0],
            touch,
            [5.2, 5.0, 0.0],
            [centre[0], 1.0, 0.0],
        ];
        let line = |a: usize, b: usize| {
            let from: V = if a == 7 { [5.0, 5.0, 0.0] } else { points[a] };
            let to: V = if b == 7 { [5.0, 5.0, 0.0] } else { points[b] };
            let long = dist(from, to);
            Piece {
                curve: Arc::new(Curve::Line {
                    o: from,
                    d: sub(to, from).map(|x| x / long),
                }),
                range: [0.0, long],
                ends: [a, b],
                tol: 0.0,
            }
        };
        let circle = Arc::new(Curve::Ellipse {
            f: Frame::new(centre, [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).expect("a frame"),
            a: 2.0,
            b: 2.0,
        });
        let arc = |range: [f64; 2], ends: [usize; 2]| Piece {
            curve: Arc::clone(&circle),
            range,
            ends,
            tol: 0.0,
        };
        let low = 1.5 * std::f64::consts::PI;
        // The boundary, then the cuts.
        let mut pieces: Vec<Piece> = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 0)]
            .map(|(a, b)| line(a, b))
            .into();
        let boundary = pieces.len();
        pieces.extend([line(6, 7), line(7, 8), line(8, 2), line(8, 4)]);
        pieces.extend([
            arc([turn, low], [7, 9]),
            arc([low, turn + std::f64::consts::TAU], [9, 7]),
        ]);
        let vertices: Vec<Vertex> = points.map(|p| Vertex { p, tol: 1e-9 }).into();
        let edges = pieces[..boundary]
            .iter()
            .map(|p| Edge {
                curve: Arc::clone(&p.curve),
                range: p.range,
                ends: p.ends,
                tol: 0.0,
            })
            .collect();
        let solid = Solid::of(
            vertices.clone(),
            edges,
            vec![Face {
                surface: Arc::new(Surface::Plane(
                    Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).expect("a frame"),
                )),
                same: true,
                loops: vec![
                    (0..boundary)
                        .map(|edge| Use {
                            edge,
                            forward: true,
                        })
                        .collect(),
                ],
                points: Vec::new(),
                origins: Vec::new(),
                tol: 0.0,
                moved: 0.0,
                body: 0,
            }],
        );
        let read = Read::new(&solid, &mut Decider::default()).expect("a face");
        let row = (0..boundary).map(|piece| Dart {
            piece,
            forward: true,
        });
        let cuts: Vec<usize> = (boundary..pieces.len()).collect();
        let parts = regions(
            &read,
            0,
            0,
            &[row.collect()],
            &cuts,
            &pieces,
            boundary,
            &vertices,
            &[],
            false,
        )
        .expect("the face is cut");
        // Above the line on either hand of the upright, the disc, and round it.
        assert_eq!(parts.len(), 4);
    }

    /// A line and a circle that touch at a corner, both fitted curves, with a
    /// piece of the circle 5.67e-5 mm long on the corner's other side. Read no
    /// farther out than that piece goes, the two are 2e-10 mm apart and cannot
    /// be told from each other; they run on for millimetres, and are.
    #[test]
    fn curves_that_touch_at_a_corner_beside_a_short_piece_are_read_as_far_as_they_go() {
        use std::f64::consts::FRAC_PI_2;
        // How far round the circle the short piece goes, in radians.
        let slip: f64 = 0.5 * 5.67e-5;
        let beside = 5.0 + 2.0 * slip.sin();
        let points = [
            [0.0, 0.0, 0.0],
            [beside, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 10.0, 0.0],
            [beside, 10.0, 0.0],
            [5.0, 10.0, 0.0],
            [0.0, 10.0, 0.0],
            [0.0, 7.0, 0.0],
            [5.0, 7.0, 0.0],
            [beside, 5.0 + 2.0 * slip.cos(), 0.0],
            [beside, 5.0 - 2.0 * slip.cos(), 0.0],
        ];
        let line = |a: usize, b: usize| {
            let long = dist(points[a], points[b]);
            Piece {
                curve: Arc::new(Curve::Line {
                    o: points[a],
                    d: sub(points[b], points[a]).map(|x| x / long),
                }),
                range: [0.0, long],
                ends: [a, b],
                tol: 0.0,
            }
        };
        // The same line and the same arc as splines, as fitted curves are.
        let straight = |a: usize, b: usize| {
            let long = dist(points[a], points[b]);
            let spline = crate::geom::Spline {
                degree: 1,
                knots: vec![0.0, 0.0, long, long],
                controls: vec![points[a], points[b]],
                weights: None,
                kept: Default::default(),
            };
            Piece {
                curve: Arc::new(Curve::Spline(spline)),
                range: [0.0, long],
                ends: [a, b],
                tol: 0.0,
            }
        };
        let fitted = |piece: Piece| {
            let spline = piece.curve.as_spline(piece.range).expect("a spline");
            Piece {
                range: spline.domain(),
                curve: Arc::new(Curve::Spline(spline)),
                ..piece
            }
        };
        let frame = Frame::new([5.0, 5.0, 0.0], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0]));
        let circle = Arc::new(Curve::circle(frame.expect("a frame"), 2.0));
        let arc = |range: [f64; 2], ends: [usize; 2]| Piece {
            curve: Arc::clone(&circle),
            range,
            ends,
            tol: 0.0,
        };
        // The boundary, then the cuts: the line to the corner, a line down to
        // it, a line across the circle beside it, and the circle in three.
        let mut pieces: Vec<Piece> = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 4),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 0),
        ]
        .map(|(a, b)| line(a, b))
        .into();
        let boundary = pieces.len();
        pieces.extend([
            straight(7, 8),
            line(5, 8),
            line(4, 9),
            line(9, 10),
            line(10, 1),
            arc([FRAC_PI_2 - slip, FRAC_PI_2], [9, 8]),
            arc([slip - FRAC_PI_2, FRAC_PI_2 - slip], [10, 9]),
            fitted(arc([FRAC_PI_2, 3.0 * FRAC_PI_2 + slip], [8, 10])),
        ]);
        let vertices: Vec<Vertex> = points.map(|p| Vertex { p, tol: 1e-9 }).into();
        let edges = pieces[..boundary]
            .iter()
            .map(|p| Edge {
                curve: Arc::clone(&p.curve),
                range: p.range,
                ends: p.ends,
                tol: 0.0,
            })
            .collect();
        let solid = Solid::of(
            vertices.clone(),
            edges,
            vec![Face {
                surface: Arc::new(Surface::Plane(
                    Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).expect("a frame"),
                )),
                same: true,
                loops: vec![
                    (0..boundary)
                        .map(|edge| Use {
                            edge,
                            forward: true,
                        })
                        .collect(),
                ],
                points: Vec::new(),
                origins: Vec::new(),
                tol: 0.0,
                moved: 0.0,
                body: 0,
            }],
        );
        let read = Read::new(&solid, &mut Decider::default()).expect("a face");
        let row = (0..boundary).map(|piece| Dart {
            piece,
            forward: true,
        });
        let cuts: Vec<usize> = (boundary..pieces.len()).collect();
        let parts = regions(
            &read,
            0,
            0,
            &[row.collect()],
            &cuts,
            &pieces,
            boundary,
            &vertices,
            &[],
            false,
        )
        .expect("the face is cut");
        // Left of the line down and above the line to the corner, the sliver
        // between the two lines down, right of them, under the line to the
        // corner, and the two halves of the disc.
        assert_eq!(parts.len(), 6);
    }
}
