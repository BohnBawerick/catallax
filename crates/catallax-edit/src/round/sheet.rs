//! The sheet that a run of strips makes, joined and ended.
//!
//! Strips that follow each other share a section where they go on smoothly, and
//! end on the curve their surfaces share where they meet at a corner (a mitre).
//! At the end of a run a strip hangs over past the body, and the body cuts it.
//! Where the run ends at a wall instead, the strip ends on the wall's surface,
//! and a piece of that surface closes the gap beside it (Braid, "Non-local
//! blending of boundary models", 1997, sections 3 and 5).

use std::collections::BTreeSet;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::{EdgeName, Origin, Role, StepId};

use crate::cut::boolean::{self, Sheet, chord_gap};
use crate::geom::{
    Bounds, Curve, Frame, Node, Patch, Spline, Surface, V, add, cross, dist, dot, mid, mul, norm,
    sub, unit,
};
use crate::meet::roots;
use crate::meet::section::{between, has_closed_form, sections};
use crate::round::blend::Blend;
use crate::round::corner;
use crate::round::roll::{Halt, Piece, Pieces, pieces};
use crate::round::strip::{FIT, Lost, NEXT, Section, Side, Strip, Support, Supports, solve, spine};
use crate::solid::{Chords, Edge, Face, Place, Read, Solid, Use, Vertex, refuse};

/// How far two strips that go on smoothly may miss each other where they meet,
/// in millimetres: half of what an imported edge may stray. The gap is stored.
pub(crate) const JOINT: f64 = 5e-3;

/// Two places no farther apart than this differ by their last digits, in
/// millimetres.
const LEVEL: f64 = 1e-8;

/// Two corners of a mitre no farther apart than this are one, in millimetres.
/// The gap is stored.
const STEP: f64 = 1e-3;

/// An edge of a run, with its faces to the left and the right of the way the
/// run goes, and whether that way is the edge's own.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Link {
    pub edge: usize,
    pub faces: [usize; 2],
    pub forward: bool,
}

/// A sheet, and which of its faces are pieces of the body's walls.
pub(crate) struct Made {
    pub sheet: Sheet,
    pub walls: Vec<usize>,
}

/// Where a strip ends: the place on each rail with its vertex, and the way
/// across from the first rail to the second.
#[derive(Clone, Default)]
struct End {
    at: [(f64, usize); 2],
    path: Vec<Use>,
}

/// How a strip ends, before it is made.
#[derive(Clone)]
enum Stop {
    /// It closes in a point at the edge's end, where its radius is zero.
    Point,
    /// It hangs over by this much of the edge's parameter.
    Free(f64),
    /// Square to the edge, on a flat piece, where the strip carried on would
    /// not leave the body. The strip is made longer by this much of the edge's parameter, since a
    /// ball need not touch its faces square to the edge.
    Square(f64),
    /// On walls: the edges from the end of the run that part them, and the
    /// walls between those.
    Walls(Vec<usize>, Vec<usize>, f64),
    /// With the strip after or before it.
    Joint,
    /// On the strip after or before it, at a corner.
    Mitre(f64),
    /// With the strip after or before it, where the ball rests on one place of a
    /// face and on another at once, this far away. The ball may roll no farther on
    /// the first, so the strip's surface is carried on over the way between.
    Rest(f64),
}

impl Stop {
    fn over(&self) -> f64 {
        match self {
            Self::Free(l) | Self::Walls(_, _, l) | Self::Mitre(l) | Self::Square(l) => *l,
            Self::Point | Self::Joint | Self::Rest(_) => 0.0,
        }
    }
}

/// A way round walls: the piece and the side it is on, where it leaves and
/// comes back to the contact curve, and the edges between.
type Round = (usize, usize, [(f64, usize); 2], Vec<Use>);

struct Builder<'a> {
    read: &'a Read<'a>,
    supports: &'a Supports<'a>,
    blend: Blend,
    step: &'a StepId,
    /// Whether the strips add material.
    adds: bool,
    solid: Solid,
    settled: Vec<[Arc<Surface>; 2]>,
    /// The edges that run on the body's faces: contact curves, and the lines
    /// that a wall's piece leaves on the faces beside it.
    on: BTreeSet<usize>,
    /// Faces of the sheet that belong to a wall.
    walls: Vec<usize>,
    /// Corners inside a rail: the piece, the side, the place and the vertex.
    stops: Vec<(usize, usize, f64, usize)>,
    /// Stretches of a rail that a way round walls takes the place of: the
    /// piece, the side, both places with their vertices, and the way.
    rounds: Vec<Round>,
}

/// Where a contact curve crosses an edge of its face: its own place, the
/// loop and the use there, and the place on the edge.
#[derive(Clone, Copy)]
struct Crossing {
    at: f64,
    row: usize,
    k: usize,
    on: f64,
}

/// The faces round a vertex from one beside an edge up to a face or edge that
/// `done` tells, with the edges crossed on the way. Where a round face borders
/// itself along a seam, the way goes on in that face.
pub(crate) fn fan(
    read: &Read<'_>,
    edge: usize,
    first: usize,
    v: usize,
    done: &dyn Fn(usize, usize) -> bool,
) -> Option<(Vec<usize>, Vec<usize>)> {
    // Where an edge ends at the vertex in the boundary of a face.
    let place = |face: usize, edge: usize, but: Option<[usize; 2]>| -> Option<[usize; 2]> {
        let loops = read.solid.faces()[face].loops.iter().enumerate();
        let mut all = loops.flat_map(|(i, row)| (0..row.len()).map(move |k| [i, k]));
        all.find(|at| {
            let u = read.solid.faces()[face].loops[at[0]][at[1]];
            u.edge == edge && Some(*at) != but && read.solid.run(u).contains(&v)
        })
    };
    let (mut edges, mut faces) = (Vec::new(), Vec::new());
    let mut face = first;
    let mut at = place(face, edge, None)?;
    for _ in 0..64 {
        let row = &read.solid.faces()[face].loops[at[0]];
        let [from, to] = read.solid.run(row[at[1]]);
        let step = if to == v { 1 } else { row.len() - 1 };
        let k = (at[1] + step) % row.len();
        let next = row[k].edge;
        if from == to && next == edge {
            return None;
        }
        if done(face, next) {
            return Some((edges, faces));
        }
        let [(a, _), (b, _)] = read.users[next][..] else {
            return None;
        };
        if a == b {
            at = place(face, next, Some([at[0], k]))?;
            continue;
        }
        edges.push(next);
        face = if a == face { b } else { a };
        faces.push(face);
        at = place(face, next, None)?;
    }
    None
}

/// The point three surfaces share next to a start.
fn corner(surfaces: [&Surface; 3], start: V, far: f64) -> Option<V> {
    let mut p = start;
    for _ in 0..40 {
        let feet = surfaces.map(|s| s.foot(p, None));
        let step = solve(feet.map(|f| f.normal), feet.map(|f| -f.signed))?;
        let long = norm(step);
        p = add(p, mul(step, (0.5 * far / long).min(1.0)));
        if long < 1e-13 {
            break;
        }
    }
    let fits = surfaces.iter().all(|s| s.foot(p, None).signed.abs() < 1e-8);
    (fits && dist(p, start) <= far).then_some(p)
}

/// Goes along a curve to where a distance along it is zero. Where the curve
/// runs nearly along the zero, the place next to the start is as good.
pub(crate) fn slide(
    curve: &Curve,
    start: f64,
    far: f64,
    off: &dyn Fn(V) -> (f64, V),
) -> Option<f64> {
    let mut t = start;
    for _ in 0..80 {
        let (p, d) = spine(curve, t);
        let (f, n) = off(p);
        let speed = norm(d);
        let g = dot(n, d) / speed;
        let step = f * g / (g * g + 1e-10);
        let step = step.clamp(-0.5 * far, 0.5 * far) / speed;
        t -= step;
        if step.abs() * speed < 1e-13 * (1.0 + far) {
            break;
        }
    }
    let p = spine(curve, t).0;
    (off(p).0.abs() < 1e-6 && dist(p, spine(curve, start).0) <= 4.0 * far).then_some(t)
}

/// Where two curves of one surface cross.
fn meet(a: &Curve, b: &Curve, [mut s, mut t]: [f64; 2], far: f64) -> Option<[f64; 2]> {
    let from = spine(a, s).0;
    for _ in 0..80 {
        let ((p, u), (q, v)) = (spine(a, s), spine(b, t));
        let (x, y) = (norm(u), norm(v));
        let (u, v, w) = (mul(u, 1.0 / x), mul(v, 1.0 / y), sub(p, q));
        let c = dot(u, v);
        let (uw, vw) = (dot(u, w), dot(v, w));
        // As in `slide`, a little is added where the two run along each other.
        let own = 1.0 + 1e-10;
        let det = own * own - c * c;
        let ds = ((c * vw - own * uw) / det).clamp(-0.5 * far, 0.5 * far);
        let dt = ((own * vw - c * uw) / det).clamp(-0.5 * far, 0.5 * far);
        s += ds / x;
        t += dt / y;
        if ds.abs() + dt.abs() < 1e-13 * (1.0 + far) {
            break;
        }
    }
    let (p, q) = (spine(a, s).0, spine(b, t).0);
    (dist(p, q) < 2e-5 && dist(p, from) <= 4.0 * far).then_some([s, t])
}

impl Builder<'_> {
    fn vertex(&mut self, p: V, tol: f64) -> usize {
        self.solid.vertices_mut().push(Vertex { p, tol });
        self.solid.vertices().len() - 1
    }

    /// Adds an edge from one vertex to another along a curve, whichever way
    /// the curve runs.
    fn edge(&mut self, curve: Arc<Curve>, [a, b]: [f64; 2], ends: [usize; 2], tol: f64) -> Use {
        for (t, v) in [(a, ends[0]), (b, ends[1])] {
            let gap = dist(spine(&curve, t).0, self.solid.vertices()[v].p);
            let tol = &mut self.solid.vertices_mut()[v].tol;
            *tol = tol.max(1.1 * gap);
        }
        let forward = a <= b;
        // Two short strips may meet a little past the ends of their curves.
        let curve = match &*curve {
            Curve::Spline(s) if a.min(b) < s.domain()[0] || a.max(b) > s.domain()[1] => {
                Arc::new(Curve::Spline(s.carried_to([a.min(b), a.max(b)])))
            }
            _ => curve,
        };
        self.solid.edges_mut().push(Edge {
            curve,
            range: if forward { [a, b] } else { [b, a] },
            ends: if forward { ends } else { [ends[1], ends[0]] },
            tol,
        });
        Use {
            edge: self.solid.edges().len() - 1,
            forward,
        }
    }

    /// How a run ends at the end of a piece where nothing goes on.
    fn stop(&self, piece: &Piece<'_>, k: usize, dec: &mut Decider) -> Result<Stop, Refusal> {
        let adds = piece.side.ball > 0.0;
        let e = &self.read.solid.edges()[piece.side.edge];
        let (v, t) = (e.ends[k], e.range[k]);
        let kind = &self.blend;
        let (p, w) = spine(&e.curve, t);
        let speed = norm(w);
        let d = mul(w, if k == 1 { 1.0 } else { -1.0 } / speed);
        let section = piece
            .side
            .section(t)
            .ok_or_else(|| kind.large("the strip does not reach the end of the edge"))?;
        let wide = section.q.iter().map(|q| dist(*q, p)).fold(0.0, f64::max);
        if wide <= 1e-5 {
            return Ok(Stop::Point);
        }
        let last = piece.side.own[1].face;
        let done = |face: usize, _: usize| face == last;
        let (edges, mut faces) = fan(self.read, piece.side.edge, piece.side.own[0].face, v, &done)
            .ok_or_else(|| kind.end("the edge stops inside a face"))?;
        // The last face is the second beside the edge.
        faces.pop();
        let lean: Vec<f64> = faces
            .iter()
            .map(|face| dot(self.supports.of(*face).off(p).1, d) * piece.side.ball)
            .collect();
        let wall = |lean: &f64| *lean > 0.02;
        if !lean.is_empty() && lean.iter().all(wall) {
            let least = lean.iter().copied().fold(1.0, f64::min);
            let over = wide * (1.0 / least) + 0.5 * wide;
            return Ok(Stop::Walls(edges, faces, over / speed));
        }
        if lean.iter().any(wall) {
            return Err(kind.end("walls and open faces meet at the end of the strip"));
        }
        // As far as it takes to leave the body. A strip on a bend turns back
        // into it, and one beside a face that goes on never leaves it.
        let way = if k == 1 { 1.0 } else { -1.0 };
        // The first place that is clear, since other parts may stand close.
        let loose = e.tol.max(self.read.solid.vertices()[v].tol);
        let mut over = (1e-3 * wide).max(1e-4 + 4.0 * loose);
        // What is left of the body past the end lies behind the faces across
        // it. Once the strip is well past them all, whatever it meets is
        // another part of the body.
        let across: Vec<Support> = faces.iter().map(|face| self.supports.of(*face)).collect();
        // Whether both contacts have left their faces, and the way between them
        // the body.
        let clear = |to: f64, dec: &mut Decider| -> Result<bool, Refusal> {
            let left = piece.side.section(to).is_some_and(|s| {
                (0..2).all(|i| {
                    let on = &piece.side.on[i];
                    let foot = self.read.solid.faces()[on.face].surface.foot(s.q[i], None);
                    foot.border || self.read.place(on.face, s.q[i], 1e-6) == Place::Out
                })
            });
            if !left {
                return Ok(false);
            }
            for n in 0..=16 {
                let share = 0.02 + 0.06 * f64::from(n);
                let Some(p) = piece.side.point(to, share) else {
                    return Ok(false);
                };
                let inside = match self.read.contains(p, dec) {
                    Err(refusal) if refusal.code == "tolerant.side" => !adds,
                    told => told?,
                };
                if inside != adds {
                    return Ok(false);
                }
            }
            Ok(true)
        };
        let mut gone = None;
        while over <= 16.0 * wide {
            let to = t + way * over / speed;
            let there = unit(spine(&e.curve, to).1).map_or(1.0, |u| way * dot(u, d));
            if there < 0.5 {
                break;
            }
            if clear(to, dec)? {
                // With a little room to spare, where there is some.
                let more = over + (0.5 * over).min(0.1 * wide);
                let over = if clear(t + way * more / speed, dec)? {
                    more
                } else {
                    1.05 * over
                };
                return Ok(Stop::Free(over / speed));
            }
            let past = [0.0, 0.25, 0.5, 0.75, 1.0].iter().all(|share| {
                let p = piece.side.point(to, *share);
                p.is_none_or(|p| {
                    across
                        .iter()
                        .any(|on| on.off(p).0 * piece.side.ball < -1e-3 * wide)
                })
            });
            if past && over > *gone.get_or_insert(over) + 0.4 * wide {
                break;
            }
            over *= 1.5;
        }
        Ok(Stop::Square(0.5 * wide / speed))
    }

    /// A piece of a surface that closes the gap beside a strip.
    fn wall(&mut self, own: usize, uses: Vec<Use>, settled: &[usize]) -> Result<(), Refusal> {
        let g = self.supports.of(own);
        let face = &self.read.solid.faces()[own];
        let points: Vec<V> = uses
            .iter()
            .flat_map(|u| {
                let e = &self.solid.edges()[u.edge];
                let at = |s: f64| {
                    let s = if u.forward { s } else { 1.0 - s };
                    e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]))
                };
                [at(0.0), at(0.25), at(0.5), at(0.75)]
            })
            .collect();
        let inside = points.iter().all(|p| !face.surface.foot(*p, None).border);
        let surface = if inside {
            Arc::clone(&face.surface)
        } else {
            Arc::clone(&g.surface)
        };
        let mut around = [0.0; 3];
        for (a, b) in points.iter().zip(points.iter().cycle().skip(1)) {
            around = add(around, cross(sub(*a, points[0]), sub(*b, points[0])));
        }
        let middle = mul(
            points.iter().fold([0.0; 3], |s, p| add(s, *p)),
            1.0 / points.len() as f64,
        );
        let mut row = uses;
        if dot(around, g.off(middle).1) < 0.0 {
            row.reverse();
            for u in &mut row {
                u.forward = !u.forward;
            }
        }
        for other in settled {
            let own = &self.read.solid.faces()[*other].surface;
            self.settled.push([Arc::clone(own), Arc::clone(&surface)]);
        }
        self.walls.push(self.solid.faces().len());
        self.solid.faces_mut().push(Face {
            surface,
            same: face.same,
            loops: vec![row],
            points: Vec::new(),
            origins: face.origins.clone(),
            tol: 0.0,
            moved: face.moved,
            body: 0,
        });
        Ok(())
    }

    /// The line from a corner of the body to a point where a strip meets the
    /// line of two faces: along the edge that is there, as far as it goes, or
    /// along the curve the faces share when they are carried on.
    fn line(
        &mut self,
        v: usize,
        edge: usize,
        faces: [usize; 2],
        from: usize,
        to: usize,
        dec: &mut Decider,
    ) -> Result<Use, Refusal> {
        let e = &self.read.solid.edges()[edge];
        let q = self.solid.vertices()[to].p;
        let near = self.read.nearest_on(edge, q);
        let slack = 1e-5 + 2.0 * (e.tol + self.read.solid.vertices()[v].tol).min(0.01);
        let k = usize::from(e.ends[0] != v);
        if near.gap <= slack {
            let curve = Arc::clone(&e.curve);
            return Ok(self.edge(curve, [e.range[k], near.t], [from, to], e.tol));
        }
        let [a, b] = faces.map(|face| self.supports.of(face).surface);
        let p = self.solid.vertices()[from].p;
        let place = {
            let mut place = Bounds::EMPTY;
            place.take(p);
            place.take(q);
            place.grown(0.5 * dist(p, q))
        };
        let lost = || {
            self.blend
                .end("the edge beside the strip cannot be lengthened")
        };
        let (curve, range) = if has_closed_form(&a, &b, &place) {
            shared(&a, &b, [p, q], mid(p, q), dec)?.map(|(curve, range, turned)| {
                (curve, if turned { [range[1], range[0]] } else { range })
            })
        } else {
            between(&a, &b, [p, q], mid(p, q), dec)?.map(|s| (s.curve, s.range))
        }
        .ok_or_else(lost)?;
        Ok(self.edge(Arc::new(curve), range, [from, to], 2.0 * FIT))
    }

    /// Ends a strip on the walls at the end of a run.
    fn on_walls(
        &mut self,
        piece: &Piece<'_>,
        strip: &Strip,
        k: usize,
        edges: &[usize],
        walls: &[usize],
        dec: &mut Decider,
    ) -> Result<End, Refusal> {
        let kind = self.blend;
        let solid = self.read.solid;
        let e = &solid.edges()[piece.side.edge];
        let (v, t) = (e.ends[k], e.range[k]);
        let p = solid.vertices()[v].p;
        let missed = || kind.end("the strip does not reach the wall at its end");
        let far = piece
            .side
            .section(t)
            .map_or(kind.reach(), |s| dist(s.q[0], p).max(dist(s.q[1], p)));
        let mut end = End::default();
        let mut corners = Vec::new();
        for i in 0..2 {
            let wall = self.supports.of(if i == 0 {
                walls[0]
            } else {
                walls[walls.len() - 1]
            });
            let lean = dot(wall.off(p).1, spine(&e.curve, t).1).abs() / norm(spine(&e.curve, t).1);
            let far = far / lean.max(0.02);
            let at = slide(&strip.rails[i], t, 2.0 * far, &|q| wall.off(q)).ok_or_else(missed)?;
            let made = self.vertex(strip.rails[i].point(at), 0.0);
            end.at[i] = (at, made);
        }
        corners.push(end.at[0].1);
        for (pair, edge) in walls.windows(2).zip(&edges[1..]) {
            let [a, b] = [0, 1].map(|i: usize| self.supports.of(pair[i]).surface);
            // From a little way along the edge between the two: at the corner
            // itself the three may lie alike to either side.
            let e = &solid.edges()[*edge];
            let j = usize::from(e.ends[0] != v);
            let speed = norm(e.curve.at(e.range[j]).1);
            let long = (e.range[1] - e.range[0]) * speed;
            let starts = [0.5 * far, 0.1 * far, 0.0].map(|l| {
                let l = l.min(0.5 * long) / speed.max(1e-12);
                e.curve.point(e.range[j] + if j == 0 { l } else { -l })
            });
            let q = starts
                .into_iter()
                .find_map(|start| corner([&a, &b, &strip.surface], start, 40.0 * far))
                .ok_or_else(missed)?;
            let made = self.vertex(q, 0.0);
            corners.push(made);
        }
        corners.push(end.at[1].1);
        let start = self.vertex(p, solid.vertices()[v].tol);
        let own = [piece.side.own[0].face, piece.side.own[1].face];
        let mut row: Vec<usize> = vec![own[0]];
        row.extend(walls);
        row.push(own[1]);
        let mut lines = Vec::new();
        for (j, corner) in corners.iter().enumerate() {
            let line = self.line(v, edges[j], [row[j], row[j + 1]], start, *corner, dec)?;
            self.on.insert(line.edge);
            lines.push(line);
        }
        for (j, wall) in walls.iter().enumerate() {
            let ends = [corners[j], corners[j + 1]];
            let at = ends.map(|v| self.solid.vertices()[v].p);
            let surface = self.supports.of(*wall).surface;
            let foot = strip.surface.foot(mid(at[0], at[1]), None);
            let near = strip.surface.point(foot.uv);
            let (curve, range, turned) = cap_on(&strip.surface, &surface, at, near, &kind, dec)?;
            let range = if turned { [range[1], range[0]] } else { range };
            let cap = self.edge(Arc::new(curve), range, ends, 2.0 * FIT);
            end.path.push(cap);
            let back = Use {
                edge: lines[j + 1].edge,
                forward: !lines[j + 1].forward,
            };
            let others: Vec<usize> = row.iter().copied().filter(|face| face != wall).collect();
            self.wall(*wall, vec![lines[j], cap, back], &others)?;
            let wall = &solid.faces()[*wall].surface;
            self.settled
                .push([Arc::clone(wall), Arc::clone(&strip.surface)]);
        }
        Ok(end)
    }

    /// Where a ball that rests on two places of a side passes from the one to the
    /// other: the point of the edge between the two faces it rests on there. The
    /// outer `None` is for faces that share no edge, and the inner one for a
    /// single face.
    #[allow(clippy::option_option)]
    fn between_rests(&self, faces: [usize; 2], q: [V; 2]) -> Option<Option<V>> {
        if faces[0] == faces[1] {
            return Some(None);
        }
        let middle = mid(q[0], q[1]);
        let near = self.read.solid.faces()[faces[0]]
            .loops
            .iter()
            .flatten()
            .filter(|u| self.read.users[u.edge].iter().any(|(f, _)| *f == faces[1]))
            .map(|u| (self.read.nearest_on(u.edge, middle), u.edge))
            .min_by(|a, b| a.0.gap.total_cmp(&b.0.gap))?;
        let p = self.read.solid.edges()[near.1].curve.point(near.0.t);
        (near.0.gap <= dist(q[0], q[1])).then_some(Some(p))
    }

    /// Whether the ball that ends one strip and begins the next touches the
    /// faces all the way between its two places on a side, but for a joint.
    ///
    /// A face that bends as tightly as the ball does touches it along a stretch.
    /// Where it bends a little tighter on the way, the ball rests on both sides
    /// of that place and on none between. Never for a bevel, which has no ball.
    fn rests(&self, own: [&Piece<'_>; 2], [a, b]: [&Section; 2]) -> bool {
        matches!(self.blend, Blend::Round(_))
            && (0..2).all(|i| {
                let q = [a.q[i], b.q[i]];
                if dist(q[0], q[1]) <= NEXT {
                    return true;
                }
                let on = own.map(|piece| &piece.side.on[i]);
                if self.between_rests([on[0].face, on[1].face], q).is_none() {
                    return false;
                }
                let radius = dist(a.c, q[0]);
                (1..8).all(|k| {
                    let way = sub(add(q[0], mul(sub(q[1], q[0]), f64::from(k) / 8.0)), a.c);
                    let x = add(a.c, mul(way, radius / norm(way)));
                    on.iter()
                        .map(|on| on.own.foot(x, None).signed.abs())
                        .fold(f64::MAX, f64::min)
                        <= 0.5 * JOINT
                })
            })
    }

    /// Ends two strips on one arc of a ball that rests on two places of a side at
    /// once. The arc comes down between the two, on the edge of the faces that
    /// they are on, and a short way along the ball leads from there to each
    /// contact. `None` where those lines leave the strips or the faces by more
    /// than a joint may.
    fn rest(
        &mut self,
        [i, j]: [usize; 2],
        pieces: &[Piece<'_>],
        strips: &[Strip],
        dec: &mut Decider,
    ) -> Result<Option<[End; 2]>, Refusal> {
        let own = [&pieces[i], &pieces[j]];
        let strip = [&strips[i], &strips[j]];
        let t = [
            own[0].range[own[0].end(true)],
            own[1].range[own[1].end(false)],
        ];
        let [Some(a), Some(b)] = [0, 1].map(|n: usize| own[n].side.section(t[n])) else {
            return Ok(None);
        };
        dec.charge_work(256)?;
        let radius = dist(a.c, a.q[0]);
        // The arc of the ball from one point near it to another.
        let arc = |p: V, q: V| -> Option<(Curve, [f64; 2])> {
            let (x, y) = (sub(p, a.c), sub(q, a.c));
            let f = Frame::new(a.c, cross(x, y), Some(x))?;
            Some((
                Curve::circle(f, radius),
                [0.0, norm(cross(x, y)).atan2(dot(x, y))],
            ))
        };
        let off = |curve: &Curve, range: [f64; 2], on: &[&Surface]| {
            (0..=16)
                .map(|k| curve.point(range[0] + (range[1] - range[0]) * f64::from(k) / 16.0))
                .flat_map(|p| on.iter().map(move |s| s.foot(p, None).signed.abs()))
                .fold(0.0, f64::max)
        };
        let mut ends = [End::default(), End::default()];
        let mut feet = [0usize; 2];
        let mut ways: [[Option<Use>; 2]; 2] = Default::default();
        for side in 0..2 {
            let q = [0, 1].map(|n: usize| strip[n].rails[side].point(t[n]));
            let gap = dist(q[0], q[1]);
            if gap <= NEXT {
                let made = self.vertex(q[0], 1.1 * gap);
                feet[side] = made;
                for n in 0..2 {
                    ends[n].at[side] = (t[n], made);
                }
                continue;
            }
            let on = own.map(|piece| &piece.side.on[side]);
            let Some(between) =
                self.between_rests([on[0].face, on[1].face], [a.q[side], b.q[side]])
            else {
                return Ok(None);
            };
            let first = self.vertex(q[0], 0.0);
            let last = self.vertex(q[1], 0.0);
            ends[0].at[side] = (t[0], first);
            ends[1].at[side] = (t[1], last);
            let foot = between.map_or(first, |p| self.vertex(p, 0.0));
            feet[side] = foot;
            for (n, from) in [first, last].into_iter().enumerate() {
                if from == foot {
                    continue;
                }
                let [p, x] = [from, foot].map(|v| self.solid.vertices()[v].p);
                let Some((curve, range)) = arc(p, x) else {
                    return Ok(None);
                };
                let far = off(&curve, range, &[&on[n].own, &strip[n].surface]);
                if far > JOINT {
                    return Ok(None);
                }
                let way = self.edge(Arc::new(curve), range, [from, foot], far + 2.0 * FIT);
                self.on.insert(way.edge);
                ways[n][side] = Some(way);
            }
        }
        let [p, q] = feet.map(|v| self.solid.vertices()[v].p);
        let Some((curve, range)) = arc(p, q) else {
            return Ok(None);
        };
        let far = off(&curve, range, &[&strip[0].surface, &strip[1].surface]);
        if far > JOINT {
            return Ok(None);
        }
        let across = self.edge(Arc::new(curve), range, feet, far + 2.0 * FIT);
        for n in 0..2 {
            let [first, second] = ways[n];
            ends[n].path.extend(first);
            ends[n].path.push(across);
            ends[n].path.extend(second.map(|u| Use {
                edge: u.edge,
                forward: !u.forward,
            }));
        }
        Ok(Some(ends))
    }

    /// Ends two strips on each other at a corner of a run. `None` where their
    /// surfaces share no curve there.
    fn mitre(
        &mut self,
        [i, j]: [usize; 2],
        pieces: &[Piece<'_>],
        strips: &[Strip],
        dec: &mut Decider,
    ) -> Result<Option<[End; 2]>, Refusal> {
        let own = [&pieces[i], &pieces[j]];
        let strip = [&strips[i], &strips[j]];
        // The end of each in its own parameter.
        let k = [usize::from(own[0].forward), usize::from(!own[1].forward)];
        let t: [f64; 2] = std::array::from_fn(|n| own[n].range[k[n]]);
        let (p, w) = spine(own[0].side.curve(), t[0]);
        let ahead = unit(mul(w, if own[0].forward { 1.0 } else { -1.0 })).unwrap_or([0.0; 3]);
        let ball = own[0].side.ball;
        let Some(section) = own[0].side.section(t[0]) else {
            return Ok(None);
        };
        let far = dist(section.q[0], p).max(dist(section.q[1], p))
            + dist(p, spine(own[1].side.curve(), t[1]).0);
        let mut ends = [End::default(), End::default()];
        // The way each strip's boundary goes from its rail to the mitre.
        let mut ways: [[Vec<Use>; 2]; 2] = Default::default();
        let mut joints = [0usize; 2];
        for side in 0..2 {
            let on = [0, 1].map(|n: usize| own[n].side.on[side].clone());
            let rails = strip.map(|s| Arc::clone(&s.rails[side]));
            if on[0].face == on[1].face {
                let Some(at) = meet(&rails[0], &rails[1], t, far) else {
                    return Ok(None);
                };
                let q = [0, 1].map(|n: usize| rails[n].point(at[n]));
                let made = self.vertex(mid(q[0], q[1]), 0.6 * dist(q[0], q[1]));
                joints[side] = made;
                for n in 0..2 {
                    ends[n].at[side] = (at[n], made);
                }
                continue;
            }
            // Each rail up to the other strip's face.
            let mut at = [0.0; 2];
            for n in 0..2 {
                let Some(found) = slide(&rails[n], t[n], 2.0 * far, &|q| on[1 - n].off(q)) else {
                    return Ok(None);
                };
                at[n] = found;
            }
            let q = [0, 1].map(|n: usize| rails[n].point(at[n]));
            if dist(q[0], q[1]) <= STEP {
                let made = self.vertex(mid(q[0], q[1]), 0.6 * dist(q[0], q[1]));
                joints[side] = made;
                for n in 0..2 {
                    ends[n].at[side] = (at[n], made);
                }
                continue;
            }
            // One strip goes deeper down the edge between the two faces. It
            // cuts the other's face from there to the other's rail.
            let deep = usize::from(dist(q[1], p) > dist(q[0], p));
            let high = 1 - deep;
            let over = |q: V| {
                let foot = strip[deep].surface.foot(q, None);
                (foot.signed, foot.normal)
            };
            let Some(s) = slide(&rails[high], at[high], 4.0 * far, &over) else {
                return Ok(None);
            };
            let x = rails[high].point(s);
            let low = self.vertex(q[deep], 0.0);
            let made = self.vertex(x, 0.0);
            joints[side] = made;
            ends[deep].at[side] = (at[deep], low);
            ends[high].at[side] = (s, made);
            let Some(cut) = pulled(&strip[deep].surface, &on[high].surface, [q[deep], x]) else {
                return Ok(None);
            };
            let cut = self.edge(Arc::new(cut), [0.0, 1.0], [low, made], 4.0 * FIT);
            self.on.insert(cut.edge);
            ways[deep][side].push(cut);
            // Where the faces open towards the strips, the other's face goes on
            // past the edge between them, up to the cut.
            if dot(on[1].off(p).1, ahead) * ball > 0.0 {
                let v = self.read.solid.edges()[own[0].side.edge].ends[k[0]];
                let (from, to) = (own[0].side.edge, own[1].side.edge);
                let first = own[0].side.own[side].face;
                let round = fan(self.read, from, first, v, &|_, edge| edge == to);
                let Some(&edge) = round.as_ref().and_then(|(edges, _)| edges.first()) else {
                    return Ok(None);
                };
                let e = &self.read.solid.edges()[edge];
                let near = [q[deep], q[high]].map(|q| self.read.nearest_on(edge, q));
                let top = self.vertex(q[high], 0.0);
                let along = if near.iter().all(|near| near.gap <= 1e-5 + 2.0 * e.tol) {
                    let curve = Arc::clone(&e.curve);
                    self.edge(curve, [near[0].t, near[1].t], [low, top], e.tol)
                } else {
                    // The strips reach farther down than the edge does.
                    let Some(curve) =
                        pulled(&on[deep].surface, &on[high].surface, [q[deep], q[high]])
                    else {
                        return Ok(None);
                    };
                    self.edge(Arc::new(curve), [0.0, 1.0], [low, top], 4.0 * FIT)
                };
                self.on.insert(along.edge);
                let n = [i, j][high];
                self.stops.push((n, side, at[high], top));
                let off = strip[high].off;
                let rail = self.edge(Arc::clone(&rails[high]), [at[high], s], [top, made], off);
                self.on.insert(rail.edge);
                let back = Use {
                    edge: cut.edge,
                    forward: !cut.forward,
                };
                let settled = [on[deep].face, own[deep].side.on[1 - side].face];
                self.wall(on[high].face, vec![along, rail, back], &settled)?;
            }
        }
        let [a, b] = joints.map(|v| self.solid.vertices()[v].p);
        let Some((curve, range, off)) = shared_edge(own, strip, t, [a, b], dec)? else {
            return Ok(None);
        };
        dec.charge_work(256)?;
        let across = self.edge(Arc::new(curve), range, joints, off);
        for n in 0..2 {
            let [first, second] = std::mem::take(&mut ways[n]);
            ends[n].path.extend(first);
            ends[n].path.push(across);
            ends[n].path.extend(second.iter().rev().map(|u| Use {
                edge: u.edge,
                forward: !u.forward,
            }));
        }
        Ok(Some(ends))
    }
}

/// The point on both of two surfaces that the shortest steps from a start lead
/// to. Where the two are nearly level with each other, a start that is on both
/// but for a little stays, and none goes farther than `far` in one step.
fn onto(a: &Surface, b: &Surface, start: V, far: f64) -> V {
    let mut p = start;
    for _ in 0..60 {
        let [f, g] = [a, b].map(|s| s.foot(p, None));
        let c = dot(f.normal, g.normal);
        let own = 1.0 + 1e-10;
        let det = own * own - c * c;
        let x = (own * f.signed - c * g.signed) / det;
        let y = (own * g.signed - c * f.signed) / det;
        let step = add(mul(f.normal, x), mul(g.normal, y));
        let long = norm(step);
        p = sub(p, mul(step, (far / long).min(1.0)));
        if long < 1e-14 * (1.0 + far) {
            break;
        }
    }
    p
}

/// The curve two surfaces share from one point to another close by. Points of
/// the way straight across are moved the least that puts them on both, which
/// holds however flat the two cross.
fn pulled(a: &Surface, b: &Surface, ends: [V; 2]) -> Option<Curve> {
    let whole = dist(ends[0], ends[1]);
    let at = |s: f64| onto(a, b, add(ends[0], mul(sub(ends[1], ends[0]), s)), whole);
    fit(ends, &|s| Some(at(s)), &|p| {
        [a, b]
            .map(|s| s.foot(p, None).signed.abs())
            .into_iter()
            .fold(0.0, f64::max)
    })
}

/// The curve two strips share from one point to another, by its share of the
/// way across the first. With it goes how far it is off them.
fn shared_edge(
    own: [&Piece<'_>; 2],
    strip: [&Strip; 2],
    t: [f64; 2],
    ends: [V; 2],
    dec: &mut Decider,
) -> Result<Option<(Curve, [f64; 2], f64)>, Refusal> {
    // What a fitted curve strays by.
    const CLOSE: f64 = 4.0 * FIT;
    let side = &own[0].side;
    // Next to a rail the curve may be a little past either strip's own.
    let wide: [Arc<Surface>; 2] = std::array::from_fn(|n| match &*strip[n].surface {
        Surface::Patch(patch) => {
            let q = [0, 1].map(|i: usize| strip[n].rails[i].point(t[n]));
            Arc::new(Surface::Patch(patch.carried_on(0.5 * dist(q[0], q[1]))))
        }
        _ => Arc::clone(&strip[n].surface),
    });
    let off = |p: V| {
        let off = [0, 1].map(|n: usize| wide[n].foot(p, None).signed.abs());
        off[0].max(off[1])
    };
    let [Some((ta, a)), Some((tb, b))] = ends.map(|p| side.place(p, t[0])) else {
        return Ok(None);
    };
    let whole = dist(ends[0], ends[1]);
    let at = |s: f64| -> Option<V> {
        let start = side.point(ta + s * (tb - ta), a + s * (b - a))?;
        let p = onto(&wide[0], &wide[1], start, whole);
        (off(p) < 1e-5).then_some(p)
    };
    // A joint may stand for two corners a little apart. The curve ends on it.
    let near_joints = |p: V, q: V| dist(p, ends[0]).max(dist(q, ends[1])) <= 2.0 * STEP;
    if let (Some(p), Some(q)) = (at(0.0), at(1.0))
        && near_joints(p, q)
        && let Some(curve) = fit([p, q], &at, &off)
    {
        return Ok(Some((curve, [0.0, 1.0], CLOSE)));
    }
    // Strips that are nearly level with each other cross far off, or nowhere,
    // and yet keep close where they meet. Then both end on a curve across the
    // first, and the edge stores how far that is from the second.
    let straight = |s: f64| {
        side.point(ta + s * (tb - ta), a + s * (b - a))
            .map(|p| wide[0].point(wide[0].foot(p, None).uv))
    };
    let across = || -> Option<(Curve, f64)> {
        let (p, q) = (straight(0.0)?, straight(1.0)?);
        if !near_joints(p, q) {
            return None;
        }
        let curve = fit([p, q], &straight, &|p| wide[0].foot(p, None).signed.abs())?;
        let most = (0..=32)
            .map(|k| off(curve.point(f64::from(k) / 32.0)))
            .fold(0.0, f64::max);
        Some((curve, most))
    };
    let level = across();
    if let Some((curve, most)) = &level
        && *most <= STEP
    {
        return Ok(Some((curve.clone(), [0.0, 1.0], CLOSE.max(1.1 * most))));
    }
    // Where the two leave a rail nearly level with each other, steps to the
    // nearest point on both wander. The search for shared curves follows them
    // from a point of contact on.
    let mut place = Bounds::EMPTY;
    for p in ends {
        place.take(p);
    }
    if let Some(p) = side.point(0.5 * (ta + tb), 0.5 * (a + b)) {
        place.take(p);
    }
    let place = place.grown(0.3 * whole);
    if let Ok(found) = sections(&wide[0], &wide[1], &place, &ends, dec) {
        for s in found.curves {
            let middle = 0.5 * (s.range[0] + s.range[1]);
            let [x, y] = ends.map(|p| s.curve.project(p, middle));
            if near_joints(s.curve.point(x), s.curve.point(y)) && (x - y).abs() > 1e-9 {
                return Ok(Some((s.curve, [x, y], CLOSE)));
            }
        }
    }
    Ok(level
        .filter(|(_, most)| *most <= JOINT)
        .map(|(curve, most)| (curve, [0.0, 1.0], CLOSE.max(1.1 * most))))
}

/// A cubic from one point to another through the points that a share of the way
/// gives, with more of them until it keeps close by its own measure.
fn fit(ends: [V; 2], at: &dyn Fn(f64) -> Option<V>, off: &dyn Fn(V) -> f64) -> Option<Curve> {
    let node = |s: f64| -> Option<Node<3>> {
        let h = 1e-4;
        let p = if s <= 0.0 {
            ends[0]
        } else if s >= 1.0 {
            ends[1]
        } else {
            at(s)?
        };
        let d = if s < h {
            let (x, y) = (at(h)?, at(2.0 * h)?);
            std::array::from_fn(|k| (4.0 * x[k] - 3.0 * p[k] - y[k]) / (2.0 * h))
        } else if s > 1.0 - h {
            let (x, y) = (at(1.0 - h)?, at(1.0 - 2.0 * h)?);
            std::array::from_fn(|k| (y[k] + 3.0 * p[k] - 4.0 * x[k]) / (2.0 * h))
        } else {
            mul(sub(at(s + h)?, at(s - h)?), 0.5 / h)
        };
        Some(Node { t: s, p, d: [d, d] })
    };
    let mut nodes = (0..=4)
        .map(|k| node(f64::from(k) / 4.0))
        .collect::<Option<Vec<_>>>()?;
    for _ in 0..8 {
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for pair in nodes.windows(2) {
            more.push(pair[0]);
            let middle = 0.5 * (pair[0].t + pair[1].t);
            if off(fit.at(middle).0) > 2.0 * FIT {
                more.push(node(middle)?);
                grown = true;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        if !grown {
            return Some(Curve::Spline(fit));
        }
        nodes = more;
    }
    None
}

/// A point as a refusal names it.
fn place(p: V) -> String {
    format!("({:.4}, {:.4}, {:.4})", p[0], p[1], p[2])
}

/// The angle between the ways of two links where they meet.
pub(crate) fn turn_at(read: &Read<'_>, a: &Link, b: &Link) -> f64 {
    let way = |link: &Link, start: bool| {
        let e = &read.solid.edges()[link.edge];
        let k = usize::from(link.forward != start);
        let d = spine(&e.curve, e.range[k]).1;
        unit(mul(d, if link.forward { 1.0 } else { -1.0 })).unwrap_or([0.0; 3])
    };
    let (u, v) = (way(a, false), way(b, true));
    norm(cross(u, v)).atan2(dot(u, v))
}

/// A run of edges: each link's faces to one side and the other, all the way.
pub(crate) struct Run {
    pub links: Vec<Link>,
    pub closed: bool,
}

/// A corner where three rounded edges meet, with the ball that touches all
/// three faces. The strips end on each other there. The ball rolls no farther
/// into the corner than this, so what the strips leave past it goes too.
pub(crate) struct Ball {
    centre: V,
    faces: [Support; 3],
    ball: f64,
    /// The radius of the ball at this corner.
    radius: f64,
    /// The fullness of the patch that closes the corner where it is not the
    /// ball's own sphere.
    smooth: Option<f64>,
    /// The sections of the three strips round the ball.
    sections: [(Section, [usize; 2]); 3],
    origins: Vec<Origin>,
}

impl Ball {
    /// The ball at the corner of three edges with their faces. `None` where one
    /// ball does not touch all three faces and end all three strips.
    pub fn at(
        supports: &Supports<'_>,
        vertex: usize,
        edges: [(usize, [usize; 2]); 3],
        blend: Blend,
        step: &StepId,
    ) -> Option<Self> {
        blend.ball()?;
        let solid = supports.read.solid;
        let mut faces: Vec<usize> = edges.iter().flat_map(|(_, faces)| *faces).collect();
        faces.sort_unstable();
        faces.dedup();
        let faces = <[usize; 3]>::try_from(faces).ok()?;
        let mut sides = Vec::new();
        for (edge, faces) in edges {
            sides.push(Side::new(supports, edge, faces, blend)?);
        }
        let ball = sides[0].ball;
        if sides.iter().any(|side| side.ball * ball < 0.0) {
            return None;
        }
        let p = solid.vertices()[vertex].p;
        // The radius that the rounds have at this corner.
        let radius = sides[0].radius_at(p)?;
        let on = faces.map(|face| supports.of(face));
        let mut c = p;
        for _ in 0..60 {
            let feet = [0, 1, 2].map(|i: usize| on[i].off(c));
            let step = solve(feet.map(|f| f.1), feet.map(|f| ball * radius - f.0))?;
            c = add(c, step);
            if norm(step) < 1e-13 * (1.0 + radius) {
                break;
            }
        }
        let touches = on
            .iter()
            .all(|on| (on.off(c).0 - ball * radius).abs() < 1e-8);
        if !touches || dist(c, p) > 20.0 * radius {
            return None;
        }
        // Each strip has its section round the ball before the edge ends.
        let mut sections = Vec::new();
        for side in &sides {
            let e = &solid.edges()[side.edge];
            let mut t = e.range[usize::from(e.ends[0] != vertex)];
            for _ in 0..40 {
                let (p, d) = spine(&e.curve, t);
                let step = dot(sub(c, p), d) / dot(d, d);
                t += step;
                if step.abs() * norm(d) < 1e-13 {
                    break;
                }
            }
            let section = side.section(t)?;
            if (t - e.range[0]) * (t - e.range[1]) >= 0.0 || dist(section.c, c) > 1e-6 {
                return None;
            }
            sections.push((section, side.own.each_ref().map(|own| own.face)));
        }
        let mut origins = Vec::new();
        for side in &sides {
            origins.extend(named(supports.read, side, blend, step));
        }
        let smooth = match blend {
            Blend::Curvature { fullness, .. } => Some(fullness),
            _ => (!supports.ramps.is_empty()).then_some(1.0),
        };
        Some(Self {
            centre: c,
            faces: on,
            ball,
            radius,
            smooth,
            sections: <[_; 3]>::try_from(sections).ok()?,
            origins,
        })
    }

    /// The piece that closes the three strips, for a body that has them: the
    /// ball's own, or the patch that the recipe defines for strips of
    /// continuous curvature.
    pub fn sheet(&self, body: &Solid, blend: Blend) -> Option<Sheet> {
        let radius = self.radius;
        let mut solid = Solid::default();
        // The ball touches each face in one point.
        for on in &self.faces {
            let (_, n) = on.off(self.centre);
            solid.vertices_mut().push(Vertex {
                p: sub(self.centre, mul(n, self.ball * radius)),
                tol: 1e-9,
            });
        }
        let at = |face: usize| self.faces.iter().position(|on| on.face == face);
        // Round the corner: from the first face to the second, the third and
        // back.
        let mut row = Vec::new();
        for i in 0..3 {
            let ends = [i, (i + 1) % 3];
            let (section, _) = self.sections.iter().find(|(_, faces)| {
                ends.iter()
                    .all(|k| faces.iter().any(|face| at(*face) == Some(*k)))
            })?;
            let q = ends.map(|k| solid.vertices()[k].p);
            let turned = Section { q, ..*section };
            let (curve, range) = square(&turned, q, &blend)?;
            solid.edges_mut().push(Edge {
                curve: Arc::new(curve),
                range,
                ends,
                tol: 2.0 * FIT,
            });
            row.push(Use {
                edge: i,
                forward: true,
            });
        }
        let p = [0, 1, 2].map(|k: usize| solid.vertices()[k].p);
        let middle = p.iter().fold([0.0; 3], |s, p| add(s, sub(*p, self.centre)));
        // Out of the material: from the centre of a ball inside it.
        let out = -self.ball;
        if dot(cross(sub(p[1], p[0]), sub(p[2], p[0])), middle) * out < 0.0 {
            row.reverse();
            for u in &mut row {
                u.forward = !u.forward;
            }
        }
        let (surface, same) = match self.smooth {
            Some(fullness) => {
                let axes = [0, 1, 2].map(|k: usize| mul(sub(p[k], self.centre), 1.0 / radius));
                let surface = corner::square(self.centre, axes, radius, fullness)?;
                let at = surface.foot(add(self.centre, mul(unit(middle)?, radius)), None);
                let away = dot(at.normal, unit(middle)?) * out > 0.0;
                (Arc::new(surface), away)
            }
            None => {
                let axis = crate::geom::square_to(unit(middle)?);
                let f = Frame::new(self.centre, axis, None)?;
                (Arc::new(Surface::Sphere { f, r: radius }), out > 0.0)
            }
        };
        // The strips are the faces that hold the arcs. They and the three
        // faces touch the ball and no more.
        let holds = |face: &Face, i: usize| {
            let e = &solid.edges()[i];
            (0..=4).all(|k| {
                let t = e.range[0] + (e.range[1] - e.range[0]) * f64::from(k) / 4.0;
                let foot = face.surface.foot(e.curve.point(t), None);
                // A sphere's normal is along the radius too.
                let round = matches!(*surface, Surface::Sphere { .. });
                foot.signed.abs() < 1e-5
                    && (!round
                        || norm(cross(foot.normal, sub(e.curve.point(t), self.centre)))
                            < 1e-3 * radius)
            })
        };
        let strips: Vec<usize> = (0..body.faces().len())
            .filter(|f| {
                (0..3).any(|i| holds(&body.faces()[*f], i))
                    && !self.faces.iter().any(|on| {
                        let own = &body.faces()[*f].surface;
                        Arc::ptr_eq(own, &on.own)
                    })
            })
            .collect();
        let mut settled: Vec<[Arc<Surface>; 2]> = strips
            .iter()
            .map(|f| [Arc::clone(&body.faces()[*f].surface), Arc::clone(&surface)])
            .collect();
        settled.extend(
            self.faces
                .iter()
                .map(|on| [Arc::clone(&on.own), Arc::clone(&surface)]),
        );
        // What goes is round the edges between two strips.
        let mut users: Vec<Vec<usize>> = vec![Vec::new(); body.edges().len()];
        for (f, face) in body.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(f);
            }
        }
        let reach = 4.0 * dist(self.centre, p[0]).max(radius);
        let gone: Vec<_> = body
            .edges()
            .iter()
            .zip(&users)
            .filter(|(e, users)| {
                users.len() == 2
                    && users[0] != users[1]
                    && users.iter().all(|f| strips.contains(f))
                    && dist(e.curve.point(e.middle()), self.centre) < reach
            })
            .map(|(e, _)| (Arc::clone(&e.curve), e.range))
            .collect();
        solid.faces_mut().push(Face {
            surface,
            same,
            loops: vec![row],
            points: Vec::new(),
            origins: self.origins.clone(),
            tol: 0.0,
            moved: body.moved(),
            body: 0,
        });
        (!gone.is_empty()).then_some(Sheet {
            solid,
            adds: self.ball > 0.0,
            reach: radius,
            settled,
            carried: Vec::new(),
            on: (0..3).collect(),
            gone,
            faces: Vec::new(),
            laid: Vec::new(),
            loose: BTreeSet::new(),
            touching: Vec::new(),
            whole: false,
        })
    }
}

/// The name that the strip of an edge takes: the edge between its two faces.
fn named(read: &Read<'_>, side: &Side<'_>, blend: Blend, step: &StepId) -> Option<Origin> {
    let [a, b] = side
        .own
        .each_ref()
        .map(|on| &read.solid.faces()[on.face].origins);
    a.iter()
        .flat_map(|a| b.iter().map(move |b| (a, b)))
        .find_map(|(a, b)| EdgeName::new(a.clone(), b.clone()).ok())
        .map(|edge| Origin {
            step: step.clone(),
            role: match blend {
                Blend::Round(_) | Blend::Curvature { .. } => Role::Blend { edge },
                Blend::Bevel(_) => Role::Bevel { edge },
            },
        })
}

/// Makes the sheet of a run.
pub(crate) fn sheet<'a>(
    supports: &'a Supports<'a>,
    run: &Run,
    blend: Blend,
    step: &'a StepId,
    dec: &mut Decider,
) -> Result<Made, Refusal> {
    // A link whose strip folds over itself has no strip: the ball is too large
    // for a face or a bend there and never touches it. The strips before and
    // after it meet each other over it.
    let mut folded = BTreeSet::new();
    let mut halt: Option<Halt> = None;
    loop {
        let mut make = Builder {
            read: supports.read,
            supports,
            blend,
            step,
            adds: false,
            solid: Solid::default(),
            settled: Vec::new(),
            on: BTreeSet::new(),
            walls: Vec::new(),
            stops: Vec::new(),
            rounds: Vec::new(),
        };
        // Where the ball stopped, that is why the strips beside it do not meet.
        let stopped = |halt: &Option<Halt>, refusal: Refusal| match halt {
            Some(Halt { at, why }) if blend.misses(&refusal) => {
                blend.large(format!("near {} {why}", place(*at)))
            }
            _ => refusal,
        };
        let more = make
            .run(run, &folded, &mut halt, dec)
            .map_err(|refusal| stopped(&halt, refusal))?;
        if !more.is_empty() {
            folded.extend(more);
            if folded.len() == run.links.len() {
                let refusal = blend.large("the strip does not fit between the edge's two faces");
                return Err(stopped(&halt, refusal));
            }
            continue;
        }
        let gone = run
            .links
            .iter()
            .map(|link| {
                let e = &supports.read.solid.edges()[link.edge];
                (Arc::clone(&e.curve), e.range)
            })
            .collect();
        return Ok(Made {
            sheet: Sheet {
                solid: make.solid,
                adds: make.adds,
                reach: blend.reach(),
                settled: make.settled,
                carried: supports.carried(),
                on: make.on,
                gone,
                faces: Vec::new(),
                laid: Vec::new(),
                loose: BTreeSet::new(),
                touching: Vec::new(),
                whole: false,
            },
            walls: make.walls,
        });
    }
}

impl<'a> Builder<'a> {
    /// Adds a run without the strips of some links. Returns the links whose
    /// strips cannot be.
    fn run(
        &mut self,
        run: &Run,
        gone: &BTreeSet<usize>,
        halt: &mut Option<Halt>,
        dec: &mut Decider,
    ) -> Result<Vec<usize>, Refusal> {
        let make = self;
        let (supports, blend) = (make.supports, make.blend);
        let (links, closed) = (&run.links, run.closed);
        let read = supports.read;
        let Pieces {
            all: mut pieces,
            lost: mut folded,
            halt: stopped,
        } = pieces(supports, run, gone, blend, dec)?;
        if halt.is_none() {
            *halt = stopped;
        }
        if !folded.is_empty() {
            return Ok(folded);
        }
        let count = pieces.len();
        // One edge that closes on itself, on the same faces all round.
        let ring = closed && count == 1 && gone.is_empty();
        // How each piece ends: before and after, the way the run goes.
        let next = |n: usize| (n + 1 < count || closed && count > 1).then(|| (n + 1) % count);
        let mut stops: Vec<[Stop; 2]> = vec![[Stop::Joint, Stop::Joint]; count];
        for n in 0..count {
            if ring {
                break;
            }
            let Some(m) = next(n) else {
                let k = pieces[n].end(true);
                stops[n][k] = make.stop(&pieces[n], k, dec)?;
                continue;
            };
            if n == 0 && !closed {
                let k = pieces[0].end(false);
                stops[0][k] = make.stop(&pieces[0], k, dec)?;
            }
            let k = [pieces[n].end(true), pieces[m].end(false)];
            let at =
                [(n, k[0]), (m, k[1])].map(|(n, k)| pieces[n].side.section(pieces[n].range[k]));
            let [Some(a), Some(b)] = at else {
                return Err(blend.large("the strip does not reach the end of the edge"));
            };
            let gap = (0..2).map(|i| dist(a.q[i], b.q[i])).fold(0.0, f64::max);
            // The next link of a closed run after its last is its first.
            let [from, to] = [n, m].map(|n: usize| pieces[n].link);
            let beside = from == to || (from + 1) % links.len() == to;
            if beside && gap <= NEXT {
                // Where one of the two starts at the border that its contact goes
                // over, the other comes up to there, however little that is.
                let cut = |n: usize, k: usize| {
                    let side = &pieces[n].side;
                    let e = &read.solid.edges()[side.edge];
                    side.on_path() || (pieces[n].range[k] - e.range[k]).abs() > 0.0
                };
                let moved = match (cut(n, k[0]), cut(m, k[1])) {
                    (false, true) => Some((n, k[0], b.c)),
                    (true, false) => Some((m, k[1], a.c)),
                    _ => None,
                };
                if let Some((n, k, c)) = moved.filter(|_| gap > LEVEL)
                    && let Some((t, s)) = pieces[n].side.about(c, pieces[n].range[k])
                    && dist(s.c, c) <= LEVEL
                {
                    pieces[n].range[k] = t;
                }
                continue;
            }
            // Two edges that go on smoothly may still end on planes that lean
            // from each other, or a little apart. The ball rolls on over both
            // all the same, so the strips meet in the section they have about
            // one centre.
            if beside
                && let Some((t, b)) = pieces[m].side.about(a.c, pieces[m].range[k[1]])
                && (0..2).all(|i| dist(a.q[i], b.q[i]) <= NEXT)
                && (t - pieces[m].range[1 - k[1]])
                    * (pieces[m].range[k[1]] - pieces[m].range[1 - k[1]])
                    > 0.0
            {
                pieces[m].range[k[1]] = t;
                continue;
            }
            let ends = [(n, k[0]), (m, k[1])];
            let speed =
                |(n, k): (usize, usize)| norm(spine(pieces[n].side.curve(), pieces[n].range[k]).1);
            // One ball that touches a face at two places rests on both. Two that
            // are near enough for one corner are one.
            if gap > JOINT
                && dist(a.c, b.c) <= NEXT
                && make.rests([&pieces[n], &pieces[m]], [&a, &b])
            {
                for (n, k) in ends {
                    stops[n][k] = Stop::Rest(gap);
                }
                continue;
            }
            let [p, q] = ends.map(|(n, k)| spine(pieces[n].side.curve(), pieces[n].range[k]).0);
            let turn = if from == to {
                0.0
            } else {
                turn_at(read, &links[from], &links[to])
            };
            let apart = dist(p, q);
            let wide = a.q.iter().map(|q| dist(*q, p)).fold(0.0, f64::max);
            for (n, k) in ends {
                let half = (0.5 * turn.min(3.0)).tan();
                // Strips that differ at the corner and turn little meet farther on,
                // and those on either side of a folded one over all of it.
                let more = (1.5 * gap / turn.max(1e-3)).min(6.0 * wide) + 1.5 * apart;
                stops[n][k] = Stop::Mitre((wide * (2.0 * half + 0.1) + more) / speed((n, k)));
            }
        }
        if count == 1 && !closed {
            let k = pieces[0].end(false);
            stops[0][k] = make.stop(&pieces[0], k, dec)?;
        }
        let mut strips: Vec<Strip> = Vec::with_capacity(count);
        for (piece, stops) in pieces.iter().zip(&stops) {
            let mut range = [
                piece.range[0] - stops[0].over(),
                piece.range[1] + stops[1].over(),
            ];
            // A round strip stops short of its own other end.
            if let Some(period) = piece.side.curve().period()
                && !ring
            {
                let spare = (0.98 * period - (piece.range[1] - piece.range[0])).max(0.0);
                let over = range[1] - range[0] - (piece.range[1] - piece.range[0]);
                if over > spare {
                    let share = spare / over;
                    range = [
                        piece.range[0] - share * stops[0].over(),
                        piece.range[1] + share * stops[1].over(),
                    ];
                }
            }
            // The faces may end, or bend, close past the edge.
            let mut made = Strip::of(&piece.side, range, dec);
            for share in [0.5, 0.25, 0.0] {
                if !matches!(made, Err(Lost::Folds | Lost::Loose)) {
                    break;
                }
                let part =
                    [0, 1].map(|k: usize| piece.range[k] + share * (range[k] - piece.range[k]));
                made = Strip::of(&piece.side, part, dec);
            }
            match made {
                Ok(mut strip) => {
                    let by = stops.iter().map(|stop| match stop {
                        Stop::Rest(gap) => *gap,
                        _ => 0.0,
                    });
                    let by = by.fold(0.0, f64::max);
                    if by > 0.0
                        && let Surface::Patch(patch) = &*strip.surface
                    {
                        strip.surface = Arc::new(Surface::Patch(patch.carried_on(by)));
                    }
                    strips.push(strip);
                }
                Err(Lost::Folds) => {
                    halt.get_or_insert_with(|| Halt {
                        at: piece.middle(),
                        why: "the strip folds over itself: the ball or bevel is too large there",
                    });
                    folded.push(piece.link);
                }
                Err(Lost::Loose) => {
                    return Err(refuse(
                        blend.code("fillet.tolerant-support", "chamfer.tolerant-support"),
                        format!(
                            "the strip could not be followed closely enough near {}",
                            place(piece.middle())
                        ),
                    ));
                }
                Err(Lost::Refused(refusal)) => return Err(refusal),
            }
        }
        if !folded.is_empty() {
            folded.dedup();
            return Ok(folded);
        }
        // The strips and the faces they are tangent to, with those of the strips
        // beside them.
        for n in 0..count {
            let mut near = vec![n];
            near.extend(next(n));
            near.extend((0..count).filter(|m| next(*m) == Some(n)));
            for m in near {
                let side = &pieces[m].side;
                for on in side.on.iter().chain(&side.own) {
                    let surface = Arc::clone(&read.solid.faces()[on.face].surface);
                    make.settled.push([surface, Arc::clone(&strips[n].surface)]);
                }
            }
        }
        let mut ends: Vec<[End; 2]> = vec![Default::default(); count];
        for n in 0..count {
            for k in 0..2 {
                let piece = &pieces[n];
                match &stops[n][k] {
                    Stop::Walls(edges, walls, _) => {
                        ends[n][k] = make.on_walls(piece, &strips[n], k, edges, walls, dec)?;
                    }
                    Stop::Square(_) => ends[n][k] = make.squared(piece, &strips[n], k, dec)?,
                    Stop::Point => {
                        let (t, edge) = (piece.range[k], &read.solid.edges()[piece.side.edge]);
                        let p = strips[n].rails[0].point(t);
                        let v = make.vertex(p, read.solid.vertices()[edge.ends[k]].tol.max(1e-6));
                        ends[n][k] = End {
                            at: [(t, v); 2],
                            path: Vec::new(),
                        };
                    }
                    Stop::Free(over) => {
                        let t = piece.range[k] + if k == 1 { *over } else { -over };
                        ends[n][k] = make.across(piece, &strips[n], t)?;
                    }
                    Stop::Joint | Stop::Mitre(_) | Stop::Rest(_) => {}
                }
            }
            let Some(m) = next(n).filter(|_| !ring) else {
                continue;
            };
            let k = [pieces[n].end(true), pieces[m].end(false)];
            let mut made = None;
            if matches!(stops[n][k[0]], Stop::Mitre(_) | Stop::Rest(_)) {
                // Everything a mitre writes, so that one given up half way
                // leaves nothing behind: the edges it marked as lying on the
                // body's faces would be the numbers of the next edges made.
                let before = (
                    make.solid.clone(),
                    make.settled.len(),
                    make.stops.len(),
                    make.walls.len(),
                    make.on.clone(),
                    make.rounds.len(),
                );
                made = match stops[n][k[0]] {
                    Stop::Rest(_) => make.rest([n, m], &pieces, &strips, dec)?,
                    _ => make.mitre([n, m], &pieces, &strips, dec)?,
                };
                if made.is_none() {
                    make.solid = before.0;
                    make.settled.truncate(before.1);
                    make.stops.truncate(before.2);
                    make.walls.truncate(before.3);
                    make.on = before.4;
                    make.rounds.truncate(before.5);
                }
            }
            let [a, b] = match made {
                Some(ends) => ends,
                None => {
                    let own = make.across(&pieces[n], &strips[n], pieces[n].range[k[0]])?;
                    let t = pieces[m].range[k[1]];
                    let mut other = own.clone();
                    let gaps = [0, 1].map(|i: usize| {
                        let end = make.solid.vertices()[own.at[i].1].p;
                        (dist(strips[m].rails[i].point(t), end), end)
                    });
                    let (gap, at) = if gaps[0].0 > gaps[1].0 {
                        gaps[0]
                    } else {
                        gaps[1]
                    };
                    if gap > JOINT {
                        let c = [(n, k[0]), (m, k[1])]
                            .map(|(n, k)| pieces[n].side.section(pieces[n].range[k]))
                            .map(|s| s.map_or([f64::MAX; 3], |s| s.c));
                        let round = matches!(blend, Blend::Round(_));
                        let why = if round && dist(c[0], c[1]) <= JOINT {
                            "the ball there rests on two places of a face at once, with too \
                             much of the face between them"
                        } else {
                            "the faces beside the edge turn there, and the two strips do not \
                             cross in one curve"
                        };
                        return Err(blend.end(format!(
                            "near {} one strip ends {gap:.1e} mm from where the next begins: {why}",
                            place(at)
                        )));
                    }
                    for i in 0..2 {
                        let v = own.at[i].1;
                        let gap = gaps[i].0;
                        let tol = &mut make.solid.vertices_mut()[v].tol;
                        *tol = tol.max(1.1 * gap);
                        other.at[i].0 = t;
                    }
                    let cap = own.path[0].edge;
                    let gap = make.solid.vertices()[own.at[0].1]
                        .tol
                        .max(make.solid.vertices()[own.at[1].1].tol);
                    let tol = &mut make.solid.edges_mut()[cap].tol;
                    *tol = tol.max(gap);
                    [own, other]
                }
            };
            ends[n][k[0]] = a;
            ends[m][k[1]] = b;
        }
        let own: BTreeSet<usize> = links.iter().map(|link| link.edge).collect();
        for n in 0..count {
            for side in 0..2 {
                let free = [0, 1].map(|k: usize| matches!(stops[n][k], Stop::Free(_)));
                make.round_walls(
                    &pieces[n],
                    &strips[n],
                    n,
                    side,
                    &mut ends[n],
                    free,
                    ring,
                    &own,
                    dec,
                )?;
            }
        }
        // A strip whose two ends cross is used up by those beside it, which then
        // meet each other instead.
        if !ring {
            for (n, piece) in pieces.iter().enumerate() {
                if make.crossed(piece, &ends[n]) {
                    folded.push(piece.link);
                }
            }
            if !folded.is_empty() && count > 1 {
                folded.dedup();
                return Ok(folded);
            }
        }
        for (n, piece) in pieces.iter().enumerate() {
            make.strip(piece, &strips[n], (!ring).then_some(&ends[n]), n)?;
        }
        make.adds = pieces[0].side.ball > 0.0;
        Ok(Vec::new())
    }
}

impl Builder<'_> {
    /// Whether the two ends of a strip meet or pass each other anywhere across
    /// it.
    fn crossed(&self, piece: &Piece<'_>, ends: &[End; 2]) -> bool {
        // Each end as places along the strip by their share of the way across.
        let along = |end: &End, start: f64| -> Vec<(f64, f64)> {
            let mut out = Vec::new();
            for u in &end.path {
                let e = &self.solid.edges()[u.edge];
                for k in 0..=12 {
                    let s = f64::from(k) / 12.0;
                    let s = if u.forward { s } else { 1.0 - s };
                    let p = e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]));
                    out.extend(piece.side.place(p, start).map(|(t, share)| (share, t)));
                }
            }
            out
        };
        let [low, high] = [0, 1].map(|k: usize| along(&ends[k], piece.range[k]));
        let at = |row: &[(f64, f64)], share: f64| -> Option<f64> {
            row.windows(2).find_map(|w| {
                let [(a, s), (b, t)] = [w[0], w[1]];
                let inside = (share - a) * (share - b) <= 0.0 && (b - a).abs() > 1e-12;
                inside.then(|| s + (t - s) * (share - a) / (b - a))
            })
        };
        let speed = norm(spine(piece.side.curve(), piece.range[0]).1);
        (0..=32).any(|k| {
            let share = f64::from(k) / 32.0;
            match (at(&low, share), at(&high, share)) {
                (Some(a), Some(b)) => (b - a) * speed <= 1e-6,
                _ => false,
            }
        })
    }

    /// Where a contact curve crosses the boundary of the face it is on.
    fn crossings(
        &self,
        piece: &Piece<'_>,
        strip: &Strip,
        side: usize,
        range: [f64; 2],
        own: &BTreeSet<usize>,
    ) -> Vec<Crossing> {
        let face = piece.side.on[side].face;
        let rail = Edge {
            curve: Arc::clone(&strip.rails[side]),
            range,
            ends: [0, 1],
            tol: strip.off,
        };
        let chords = Chords::of(&rail, 1e-3);
        let mut out: Vec<Crossing> = Vec::new();
        for (row, uses) in self.read.solid.faces()[face].loops.iter().enumerate() {
            for (k, u) in uses.iter().enumerate() {
                if own.contains(&u.edge) || self.read.is_seam(face, u.edge) {
                    continue;
                }
                let e = &self.read.solid.edges()[u.edge];
                let other = &self.read.chords[u.edge];
                if !chords.bounds.grown(1e-6 + e.tol).meets(&other.bounds) {
                    continue;
                }
                let slack = 2.0 * (chords.sag + other.sag) + 1e-6 + e.tol;
                for a in 0..chords.p.len() - 1 {
                    for b in 0..other.p.len() - 1 {
                        let (gap, s, t) =
                            chord_gap([chords.p[a], chords.p[a + 1]], [other.p[b], other.p[b + 1]]);
                        if gap > slack {
                            continue;
                        }
                        let start = [
                            chords.t[a] + s * (chords.t[a + 1] - chords.t[a]),
                            other.t[b] + t * (other.t[b + 1] - other.t[b]),
                        ];
                        let Some([at, on]) = boolean::meet(&rail, e, start, 1e-5 + e.tol) else {
                            continue;
                        };
                        let p = rail.curve.point(at);
                        if out.iter().all(|c| dist(rail.curve.point(c.at), p) > 1e-5) {
                            out.push(Crossing { at, row, k, on });
                        }
                    }
                }
            }
        }
        out.sort_by(|a, b| a.at.total_cmp(&b.at));
        out
    }

    /// Leads a contact curve round walls that stand on its face.
    ///
    /// Where a wall stands closer to the edge than the strip is wide, the
    /// contact would lie under it. The strip stops at the wall's surface carried
    /// on, and a piece of that surface closes the gap up to the wall's foot.
    #[allow(clippy::too_many_arguments)]
    fn round_walls(
        &mut self,
        piece: &Piece<'_>,
        strip: &Strip,
        n: usize,
        side: usize,
        ends: &mut [End; 2],
        free: [bool; 2],
        ring: bool,
        own: &BTreeSet<usize>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let face = piece.side.on[side].face;
        let rail = Arc::clone(&strip.rails[side]);
        let range = if ring {
            piece.range
        } else {
            [ends[0].at[side].0, ends[1].at[side].0]
        };
        if range[1] <= range[0] {
            return Ok(());
        }
        let found = self.crossings(piece, strip, side, range, own);
        dec.charge_work(4 * (1 + found.len()) as u64)?;
        let span = range[1] - range[0];
        let near_end = |t: f64, k: usize| (t - range[k]).abs() <= 1e-6 * span;
        let inner: Vec<Crossing> = found
            .into_iter()
            .filter(|c| !near_end(c.at, 0) && !near_end(c.at, 1))
            .collect();
        let out = |a: f64, b: f64| {
            let p = rail.point(0.5 * (a + b));
            self.read.place(face, p, 1e-7) == Place::Out
        };
        // The stretches off the face: between two crossings, or up to an end.
        let mut gaps: Vec<[Option<Crossing>; 2]> = Vec::new();
        if let (Some(first), Some(last)) = (inner.first(), inner.last()) {
            if out(range[0], first.at) && !ring {
                gaps.push([None, Some(*first)]);
            }
            for pair in inner.windows(2) {
                if out(pair[0].at, pair[1].at) {
                    gaps.push([Some(pair[0]), Some(pair[1])]);
                }
            }
            if out(last.at, range[1]) && !ring {
                gaps.push([Some(*last), None]);
            }
        }
        for [a, b] in gaps {
            // Walk the foot of the walls from the crossing there is.
            let (start, stop, k) = match (a, b) {
                (Some(a), Some(b)) => (a, Some(b), None),
                (Some(a), None) if free[1] => (a, None, Some(1)),
                (None, Some(b)) if free[0] => (b, None, Some(0)),
                _ => continue,
            };
            if stop.is_some_and(|stop| stop.row != start.row) {
                continue;
            }
            let Some(walls) = self.foot(piece, strip, side, start, stop) else {
                continue;
            };
            let backwards = k == Some(0);
            let from = self.vertex(rail.point(start.at), 0.0);
            let last = match stop {
                Some(stop) => {
                    let p = rail.point(stop.at);
                    let v = self.vertex(p, 0.0);
                    (stop.at, v)
                }
                None => {
                    let k = k.unwrap_or(1);
                    (range[k], usize::MAX)
                }
            };
            let Some((path, end)) = self.skirt(
                piece,
                strip,
                side,
                &walls,
                from,
                last,
                k.map(|k| &mut ends[k]),
                dec,
            )?
            else {
                continue;
            };
            let at = [(start.at, from), (last.0, end)];
            if backwards {
                let path = path
                    .iter()
                    .rev()
                    .map(|u| Use {
                        edge: u.edge,
                        forward: !u.forward,
                    })
                    .collect();
                self.rounds.push((n, side, [at[1], at[0]], path));
            } else {
                self.rounds.push((n, side, at, path));
            }
        }
        Ok(())
    }

    /// The walls along a face's boundary from one crossing towards the edge
    /// and on to another, each with the stretches of its foot in order. `None`
    /// where the boundary drops off instead.
    #[allow(clippy::type_complexity)]
    fn foot(
        &self,
        piece: &Piece<'_>,
        strip: &Strip,
        side: usize,
        start: Crossing,
        stop: Option<Crossing>,
    ) -> Option<Vec<(usize, Vec<(usize, [f64; 2])>)>> {
        let solid = self.read.solid;
        let face = piece.side.on[side].face;
        let row = &solid.faces()[face].loops[start.row];
        let q = strip.rails[side].point(start.at);
        let edge = if piece.side.on_path() {
            piece.side.section(start.at)?.m
        } else {
            spine(piece.side.curve(), start.at).0
        };
        let towards = sub(edge, q);
        let ways = |u: Use| {
            let e = &solid.edges()[u.edge];
            if u.forward {
                e.range
            } else {
                [e.range[1], e.range[0]]
            }
        };
        let first = row[start.k];
        let way = solid.edges()[first.edge].curve.tangent(start.on)?;
        let way = if first.forward { way } else { mul(way, -1.0) };
        let on = dot(way, towards) > 0.0;
        let mut out: Vec<(usize, Vec<(usize, [f64; 2])>)> = Vec::new();
        let mut k = start.k;
        let mut from = start.on;
        for _ in 0..=row.len() {
            let u = row[k];
            let [a, b] = ways(u);
            let far = if on { b } else { a };
            // The other crossing, if it is on the way along this edge.
            let done = stop.filter(|stop| stop.k == k && (stop.on - from) * (far - from) > 0.0);
            let to = done.map_or(far, |stop| stop.on);
            let e = &solid.edges()[u.edge];
            let t = 0.5 * (from + to);
            let (p, d) = e.curve.at(t);
            let wall = self.read.users[u.edge]
                .iter()
                .map(|(f, _)| *f)
                .find(|f| *f != face)?;
            let ahead = unit(if u.forward { d } else { mul(d, -1.0) })?;
            let away = cross(ahead, self.read.normal(face, p));
            let stands = dot(self.read.normal(wall, p), away) * piece.side.ball > 0.02;
            if !stands {
                return (stop.is_none() && !out.is_empty()).then_some(out);
            }
            match out.last_mut() {
                Some((own, feet)) if *own == wall => feet.push((u.edge, [from, to])),
                _ => out.push((wall, vec![(u.edge, [from, to])])),
            }
            if done.is_some() {
                return Some(out);
            }
            k = if on {
                (k + 1) % row.len()
            } else {
                (k + row.len() - 1) % row.len()
            };
            let [a, b] = ways(row[k]);
            from = if on { a } else { b };
        }
        None
    }

    /// The pieces of walls between their foot and a strip, with the way along
    /// the strip from the first corner to the last. Where the walls go on past a
    /// free end of the strip, so do the pieces, and the end stops at them.
    #[allow(clippy::too_many_arguments, clippy::type_complexity)]
    fn skirt(
        &mut self,
        piece: &Piece<'_>,
        strip: &Strip,
        side: usize,
        walls: &[(usize, Vec<(usize, [f64; 2])>)],
        from: usize,
        (last_at, last): (f64, usize),
        end: Option<&mut End>,
        dec: &mut Decider,
    ) -> Result<Option<(Vec<Use>, usize)>, Refusal> {
        let kind = self.blend;
        let solid = self.read.solid;
        let face = piece.side.on[side].face;
        let floor = self.supports.of(face);
        let back = |u: Use| Use {
            edge: u.edge,
            forward: !u.forward,
        };
        let far = 4.0 * kind.reach();
        // The plane of a free end.
        let flat = match &end {
            Some(_) => {
                let Some(s) = piece.side.section(last_at) else {
                    return Ok(None);
                };
                let (_, d) = spine(piece.side.curve(), last_at);
                let n = match kind {
                    Blend::Round(_) | Blend::Curvature { .. } => {
                        cross(sub(s.q[0], s.c), sub(s.q[1], s.c))
                    }
                    Blend::Bevel(_) => d,
                };
                let Some(f) = Frame::new(s.q[0], n, None) else {
                    return Ok(None);
                };
                Some(Surface::Plane(f))
            }
            None => None,
        };
        let surfaces: Vec<Arc<Surface>> = walls
            .iter()
            .map(|(wall, _)| self.supports.of(*wall).surface)
            .collect();
        let mut path = Vec::new();
        // The foot's corner and the strip's corner that a wall starts from, and
        // the line between them.
        let (mut top, mut low, mut line) = (from, from, None::<Use>);
        let mut tip = last;
        for (j, (wall, feet)) in walls.iter().enumerate() {
            let mut row: Vec<Use> = Vec::new();
            let mut at = top;
            for (m, (edge, [a, b])) in feet.iter().enumerate() {
                let e = &solid.edges()[*edge];
                let ends_all = j + 1 == walls.len() && m + 1 == feet.len() && flat.is_none();
                let next = if ends_all {
                    last
                } else {
                    self.vertex(e.curve.point(*b), e.tol)
                };
                let foot = self.edge(Arc::clone(&e.curve), [*a, *b], [at, next], e.tol);
                self.on.insert(foot.edge);
                row.push(foot);
                at = next;
            }
            let p = self.solid.vertices()[at].p;
            // Where this wall's piece ends.
            let (bottom, side_line) = if j + 1 < walls.len() {
                let Some(q) = corner([&surfaces[j], &surfaces[j + 1], &strip.surface], p, far)
                else {
                    return Ok(None);
                };
                let made = self.vertex(q, 0.0);
                let Some(curve) = pulled(&surfaces[j], &surfaces[j + 1], [p, q]) else {
                    return Ok(None);
                };
                let down = self.edge(Arc::new(curve), [0.0, 1.0], [at, made], 4.0 * FIT);
                (made, Some(down))
            } else if let Some(flat) = &flat {
                let (Some(x), Some(q)) = (
                    corner([&surfaces[j], &floor.surface, flat], p, far),
                    corner([&surfaces[j], &strip.surface, flat], p, far),
                ) else {
                    return Ok(None);
                };
                let (out, made) = (self.vertex(x, 0.0), self.vertex(q, 0.0));
                let (Some(on), Some(down)) = (
                    pulled(&surfaces[j], &floor.surface, [p, x]),
                    pulled(&surfaces[j], flat, [x, q]),
                ) else {
                    return Ok(None);
                };
                let on = self.edge(Arc::new(on), [0.0, 1.0], [at, out], 4.0 * FIT);
                self.on.insert(on.edge);
                row.push(on);
                let down = self.edge(Arc::new(down), [0.0, 1.0], [out, made], 4.0 * FIT);
                tip = made;
                (made, Some(down))
            } else {
                (at, None)
            };
            let [p, q] = [low, bottom].map(|v| self.solid.vertices()[v].p);
            // The curve goes round the wall on the side of its foot: by way of the
            // strip's point nearest the middle of that.
            let mut along: Vec<V> = Vec::new();
            for (edge, [a, b]) in feet {
                let curve = &solid.edges()[*edge].curve;
                along.extend((0..=16).map(|k| curve.point(a + (b - a) * f64::from(k) / 16.0)));
            }
            let steps: Vec<f64> = along.windows(2).map(|w| dist(w[0], w[1])).collect();
            let half = 0.5 * steps.iter().sum::<f64>();
            let mut gone = 0.0;
            let k = steps.iter().position(|step| {
                gone += step;
                gone >= half
            });
            let on = along[k.unwrap_or(0)];
            let foot = strip.surface.foot(on, None);
            let near = strip.surface.point(foot.uv);
            let (curve, range, turned) =
                cap_on(&strip.surface, &surfaces[j], [p, q], near, &kind, dec)?;
            let range = if turned { [range[1], range[0]] } else { range };
            let cap = self.edge(Arc::new(curve), range, [low, bottom], 4.0 * FIT);
            path.push(cap);
            row.extend(side_line);
            row.push(back(cap));
            row.extend(line.map(back));
            let mut others = vec![face];
            others.extend(walls.iter().map(|(w, _)| *w).filter(|w| w != wall));
            self.wall(*wall, row, &others)?;
            let own = Arc::clone(&solid.faces()[*wall].surface);
            self.settled.push([own, Arc::clone(&strip.surface)]);
            (top, low, line) = (at, bottom, side_line);
        }
        if let Some(end) = end {
            // The end's way across starts, or stops, at the wall.
            let [arc] = end.path[..] else { return Ok(None) };
            let e = self.solid.edges()[arc.edge].clone();
            let p = self.solid.vertices()[tip].p;
            let t = e
                .curve
                .refine(p, e.curve.project(p, e.middle()), Some(e.range));
            if dist(e.curve.point(t), p) > 1e-5 {
                return Ok(None);
            }
            let ends = [end.at[0].1, end.at[1].1];
            let (a, b) = if arc.forward {
                (e.range[0], e.range[1])
            } else {
                (e.range[1], e.range[0])
            };
            let (range, ends) = if side == 0 {
                ([t, b], [tip, ends[1]])
            } else {
                ([a, t], [ends[0], tip])
            };
            end.path = vec![self.edge(Arc::clone(&e.curve), range, ends, 4.0 * FIT)];
            end.at[side].1 = tip;
        }
        Ok(Some((path, tip)))
    }

    /// Ends a strip square to its edge.
    fn across(&mut self, piece: &Piece<'_>, strip: &Strip, t: f64) -> Result<End, Refusal> {
        let kind = self.blend;
        let section = piece
            .side
            .section(t)
            .ok_or_else(|| kind.large("the strip does not reach the end of the edge"))?;
        let q = [0, 1].map(|i: usize| strip.rails[i].point(t));
        let ends = q.map(|q| self.vertex(q, 0.0));
        let (curve, range) =
            square(&section, q, &kind).ok_or_else(|| kind.end("the strip has no width"))?;
        let cap = self.edge(Arc::new(curve), range, ends, 2.0 * FIT);
        Ok(End {
            at: ends.map(|v| (t, v)),
            path: vec![cap],
        })
    }

    /// Ends a strip square to its edge on a flat piece between the strip and
    /// the two faces.
    fn squared(
        &mut self,
        piece: &Piece<'_>,
        strip: &Strip,
        k: usize,
        dec: &mut Decider,
    ) -> Result<End, Refusal> {
        let kind = self.blend;
        let e = &self.read.solid.edges()[piece.side.edge];
        let v = e.ends[k];
        let way = if k == 1 { 1.0 } else { -1.0 };
        let lost = || kind.end("the strip cannot end square to its edge");
        let (p, _) = spine(&e.curve, e.range[k]);
        // A ball touches its faces on a circle that need not be square to the
        // edge. The one whose plane holds the edge's end is the last.
        let mut t = e.range[k];
        let mut d = spine(&e.curve, t).1;
        if kind.ball().is_some() {
            for _ in 0..40 {
                let s = piece.side.section(t).ok_or_else(lost)?;
                let w = spine(&e.curve, t).1;
                let n = unit(cross(sub(s.q[0], s.c), sub(s.q[1], s.c))).ok_or_else(lost)?;
                d = if dot(n, w) < 0.0 { mul(n, -1.0) } else { n };
                let step = dot(d, sub(p, s.c)) / dot(d, w);
                t += step;
                if step.abs() * norm(w) < 1e-12 {
                    break;
                }
            }
        }
        let [low, high] = strip.range;
        if !(low..=high).contains(&t) {
            return Err(lost());
        }
        let flat = Surface::Plane(Frame::new(p, d, None).ok_or_else(lost)?);
        let end = self.across(piece, strip, t)?;
        let corner = self.vertex(p, self.read.solid.vertices()[v].tol);
        let mut lines: [Vec<Use>; 2] = Default::default();
        for i in 0..2 {
            let (own, on) = (&piece.side.own[i], &piece.side.on[i]);
            let mut from = corner;
            let to = end.at[i].1;
            // The contact may be on the next face, past the edge between.
            if own.face != on.face {
                let faces = [own.face, on.face];
                let uses = self.read.solid.faces()[own.face].loops.iter().flatten();
                let mut best: Option<(f64, V)> = None;
                for u in uses {
                    let users = &self.read.users[u.edge];
                    if !faces.iter().all(|f| users.iter().any(|(g, _)| g == f)) {
                        continue;
                    }
                    let h = &self.read.solid.edges()[u.edge];
                    for hit in roots::crossings(&h.curve, h.range, &flat, 1e-7, dec)? {
                        let x = h.curve.point(hit.t);
                        let far = dist(x, p) + dist(x, self.solid.vertices()[to].p);
                        if best.is_none_or(|b| far < b.0) {
                            best = Some((far, x));
                        }
                    }
                }
                let x = best.ok_or_else(lost)?.1;
                let made = self.vertex(x, 0.0);
                let curve = pulled(&own.surface, &flat, [p, x]).ok_or_else(lost)?;
                let line = self.edge(Arc::new(curve), [0.0, 1.0], [from, made], 4.0 * FIT);
                self.on.insert(line.edge);
                lines[i].push(line);
                from = made;
            }
            let ends = [from, to].map(|v| self.solid.vertices()[v].p);
            let curve = pulled(&on.surface, &flat, ends).ok_or_else(lost)?;
            let line = self.edge(Arc::new(curve), [0.0, 1.0], [from, to], 4.0 * FIT);
            self.on.insert(line.edge);
            lines[i].push(line);
        }
        // The flat piece faces the way the strip came from where material was
        // taken, and away from it where some was added.
        let out = way * piece.side.ball;
        let [a, b] = [0, 1].map(|i: usize| self.solid.vertices()[end.at[i].1].p);
        let mut row = lines[0].clone();
        row.push(end.path[0]);
        row.extend(lines[1].iter().rev().map(|u| Use {
            edge: u.edge,
            forward: !u.forward,
        }));
        if dot(cross(sub(a, p), sub(b, p)), d) * out < 0.0 {
            row.reverse();
            for u in &mut row {
                u.forward = !u.forward;
            }
        }
        let surface = Arc::new(flat);
        for on in piece.side.on.iter().chain(&piece.side.own) {
            let own = &self.read.solid.faces()[on.face].surface;
            self.settled.push([Arc::clone(own), Arc::clone(&surface)]);
        }
        let origins = named(self.read, &piece.side, self.blend, self.step)
            .into_iter()
            .collect();
        self.solid.faces_mut().push(Face {
            surface,
            same: out > 0.0,
            loops: vec![row],
            points: Vec::new(),
            origins,
            tol: 0.0,
            moved: self.read.solid.moved(),
            body: 0,
        });
        Ok(end)
    }

    /// Adds a strip's face.
    fn strip(
        &mut self,
        piece: &Piece<'_>,
        strip: &Strip,
        ends: Option<&[End; 2]>,
        n: usize,
    ) -> Result<(), Refusal> {
        let kind = self.blend;
        let back = |u: Use| Use {
            edge: u.edge,
            forward: !u.forward,
        };
        let mut rows: Vec<Vec<Use>> = Vec::new();
        for i in 0..2 {
            let mut at: Vec<(f64, usize)> = match ends {
                Some(ends) => vec![ends[0].at[i], ends[1].at[i]],
                None => {
                    let v = self.vertex(strip.rails[i].point(piece.range[0]), 0.0);
                    vec![(piece.range[0], v), (piece.range[1], v)]
                }
            };
            if at[1].0 <= at[0].0 {
                return Err(kind.large("the strip is longer at its ends than the edge"));
            }
            let inner = self
                .stops
                .iter()
                .filter(|(m, side, ..)| (*m, *side) == (n, i));
            at.extend(inner.map(|(_, _, t, v)| (*t, *v)));
            let rounds: Vec<_> = self
                .rounds
                .iter()
                .filter(|(m, side, ..)| (*m, *side) == (n, i))
                .cloned()
                .collect();
            for (_, _, ends, _) in &rounds {
                for end in ends {
                    if at.iter().all(|(_, v)| *v != end.1) {
                        at.push(*end);
                    }
                }
            }
            at.sort_by(|a, b| a.0.total_cmp(&b.0));
            let mut row = Vec::new();
            for pair in at.windows(2) {
                let [(a, v), (b, w)] = [pair[0], pair[1]];
                let round = rounds
                    .iter()
                    .find(|(_, _, ends, _)| ends[0].1 == v && ends[1].1 == w);
                if let Some((.., way)) = round {
                    row.extend(way);
                    continue;
                }
                // The rail beside a wall is there already.
                let there = self.solid.edges().iter().position(|e| {
                    Arc::ptr_eq(&e.curve, &strip.rails[i])
                        && (e.ends == [v, w] || e.ends == [w, v])
                        && v != w
                });
                let rail = match there {
                    Some(edge) => Use {
                        edge,
                        forward: self.solid.edges()[edge].ends[0] == v,
                    },
                    None => self.edge(Arc::clone(&strip.rails[i]), [a, b], [v, w], strip.off),
                };
                self.on.insert(rail.edge);
                row.push(rail);
            }
            rows.push(row);
        }
        // The first rail on, across, the second back, and across again.
        let t = 0.5 * (piece.range[0] + piece.range[1]);
        let (_, d) = strip.rails[0].at(t);
        let q = strip.rails[0].point(t);
        let foot = strip.surface.foot(q, None);
        let out = if strip.same {
            foot.normal
        } else {
            mul(foot.normal, -1.0)
        };
        let middle = piece.side.section(t).map_or(q, |s| s.m);
        let left = dot(cross(out, d), sub(middle, q)) > 0.0;
        let turned = |row: Vec<Use>| -> Vec<Use> {
            if left {
                row
            } else {
                row.into_iter().rev().map(back).collect()
            }
        };
        let second: Vec<Use> = rows[1].iter().rev().map(|u| back(*u)).collect();
        let loops = match ends {
            Some(ends) => {
                let mut row = rows[0].clone();
                row.extend(&ends[1].path);
                row.extend(second);
                row.extend(ends[0].path.iter().rev().map(|u| back(*u)));
                vec![turned(row)]
            }
            None => vec![turned(rows[0].clone()), turned(second)],
        };
        let origins = named(self.read, &piece.side, self.blend, self.step)
            .into_iter()
            .collect();
        self.solid.faces_mut().push(Face {
            surface: Arc::clone(&strip.surface),
            same: strip.same,
            loops,
            points: Vec::new(),
            origins,
            tol: 0.0,
            moved: self.read.solid.moved(),
            body: 0,
        });
        Ok(())
    }
}

/// Joins a face to another of the same surface along every edge they share.
pub(crate) fn unite(solid: &mut Solid, one: usize, other: usize) {
    use std::collections::BTreeMap;
    let back = |u: Use| Use {
        edge: u.edge,
        forward: !u.forward,
    };
    let mut next: BTreeMap<Use, Use> = BTreeMap::new();
    let mut last: BTreeMap<Use, Use> = BTreeMap::new();
    for face in [one, other] {
        for row in &solid.faces()[face].loops {
            for (k, u) in row.iter().enumerate() {
                let after = row[(k + 1) % row.len()];
                next.insert(*u, after);
                last.insert(after, *u);
            }
        }
    }
    let both: Vec<Use> = solid.faces()[one]
        .loops
        .iter()
        .flatten()
        .copied()
        .filter(|u| {
            solid.faces()[other]
                .loops
                .iter()
                .flatten()
                .any(|w| *w == back(*u))
        })
        .collect();
    for u in both {
        let w = back(u);
        let (before, after) = (last[&u], next[&u]);
        let (first, then) = (last[&w], next[&w]);
        if before != w {
            next.insert(before, then);
            last.insert(then, before);
        }
        if first != u {
            next.insert(first, after);
            last.insert(after, first);
        }
        for u in [u, w] {
            next.remove(&u);
            last.remove(&u);
        }
    }
    let mut loops = Vec::new();
    while let Some((&start, _)) = next.iter().next() {
        let mut row = Vec::new();
        let mut at = start;
        while let Some(after) = next.remove(&at) {
            row.push(at);
            at = after;
        }
        loops.push(row);
    }
    let points = std::mem::take(&mut solid.faces_mut()[one].points);
    solid.faces_mut()[other].loops = loops;
    solid.faces_mut()[other].points.extend(points);
    let gone = solid.faces()[one].moved;
    solid.faces_mut()[other].moved = solid.faces()[other].moved.max(gone);
    solid.faces_mut().remove(one);
}

/// The section's own arc or line from its first point to its second.
fn square(section: &Section, ends: [V; 2], kind: &Blend) -> Option<(Curve, [f64; 2])> {
    if let Some(rim) = section.rim {
        let weights: Vec<f64> = rim.iter().map(|c| c[3]).collect();
        let mut controls: Vec<V> = rim
            .iter()
            .map(|c| mul([c[0], c[1], c[2]], 1.0 / c[3]))
            .collect();
        let mut weights = weights;
        // A corner goes round its sections either way.
        if dist(ends[0], controls[5]) < dist(ends[0], controls[0]) {
            controls.reverse();
            weights.reverse();
        }
        (controls[0], controls[5]) = (ends[0], ends[1]);
        let mut knots = vec![0.0; 6];
        knots.extend([1.0; 6]);
        let rational = weights.iter().any(|w| (w - 1.0).abs() > 1e-12);
        let curve = Curve::Spline(Spline {
            degree: 5,
            knots,
            controls,
            weights: rational.then_some(weights),
            kept: Default::default(),
        });
        return Some((curve, [0.0, 1.0]));
    }
    match kind {
        Blend::Curvature { .. } => None,
        Blend::Bevel(_) => {
            let d = unit(sub(ends[1], ends[0]))?;
            Some((Curve::Line { o: ends[0], d }, [0.0, dist(ends[0], ends[1])]))
        }
        Blend::Round(_) => {
            // The radius of this section, which a law changes along its edge.
            let r = &dist(section.c, section.q[0]);
            let x = sub(section.q[0], section.c);
            let z = cross(x, sub(section.q[1], section.c));
            let f = Frame::new(section.c, z, Some(x))?;
            let curve = Curve::circle(f, *r);
            let t = curve.project(ends[1], 1.0);
            let t = t.rem_euclid(std::f64::consts::TAU);
            Some((curve, [0.0, t]))
        }
    }
}

/// The curve a strip shares with the face at its end, between two points, and
/// whether it runs from the second to the first.
fn cap_on(
    strip: &Surface,
    end: &Surface,
    ends: [V; 2],
    near: V,
    kind: &Blend,
    dec: &mut Decider,
) -> Result<(Curve, [f64; 2], bool), Refusal> {
    let lost = || kind.end("the strip does not meet the face at its end along one curve");
    if let Surface::Patch(patch) = strip {
        return across(patch, end, ends)
            .map(|(curve, range)| (curve, range, false))
            .ok_or_else(lost);
    }
    let mut place = Bounds::EMPTY;
    for p in ends {
        place.take(p);
    }
    place.take(near);
    let place = place.grown(0.5 * place.size() + 0.1 * kind.reach());
    if !has_closed_form(strip, end, &place) {
        return between(strip, end, ends, near, dec)?
            .map(|s| (s.curve, s.range, false))
            .ok_or_else(lost);
    }
    shared(strip, end, ends, near, dec)?.ok_or_else(lost)
}

/// The curve with a closed form that two surfaces share between two points, by
/// way of a third, and whether it runs from the second to the first.
pub(crate) fn shared(
    a: &Surface,
    b: &Surface,
    ends: [V; 2],
    near: V,
    dec: &mut Decider,
) -> Result<Option<(Curve, [f64; 2], bool)>, Refusal> {
    let mut place = Bounds::EMPTY;
    for p in ends {
        place.take(p);
    }
    place.take(near);
    let place = place.grown(0.5 * place.size() + 1e-3);
    let found = sections(a, b, &place, &ends, dec)?.curves;
    let mut best: Option<(f64, Curve, [f64; 2], bool)> = None;
    for s in found {
        let at = ends.map(|p| s.curve.project(p, 0.5 * (s.range[0] + s.range[1])));
        if (0..2).any(|i| dist(s.curve.point(at[i]), ends[i]) > 1e-5) {
            continue;
        }
        let turned = at[1] < at[0];
        let (low, high) = if turned {
            (at[1], at[0])
        } else {
            (at[0], at[1])
        };
        let mut spans = vec![([low, high], turned)];
        if let (true, Some(period)) = (s.closed, s.curve.period()) {
            spans.push(([high, low + period], !turned));
        }
        for (range, turned) in spans {
            if range[1] - range[0] <= 0.0 {
                continue;
            }
            let gap = dist(s.curve.point(0.5 * (range[0] + range[1])), near);
            if best.as_ref().is_none_or(|b| gap < b.0) {
                best = Some((gap, s.curve.clone(), range, turned));
            }
        }
    }
    Ok(best.map(|(_, curve, range, turned)| (curve, range, turned)))
}

/// The curve a fitted strip shares with the face at its end, from one point to
/// another, read along the strip at each place across it between them. A strip
/// that ends on two faces has such a curve on each, over a part of its width.
fn across(strip: &Patch, end: &Surface, ends: [V; 2]) -> Option<(Curve, [f64; 2])> {
    let [[low, high], _] = strip.domain();
    let surface = Surface::Patch(strip.clone());
    let [[first, from], [last, to]] = ends.map(|p| surface.foot(p, None).uv);
    let at = |s: f64| -> Option<Node<3>> {
        let v = from + s * (to - from);
        let mut t = first + s * (last - first);
        for _ in 0..40 {
            let (p, dt, _) = strip.at([t, v]);
            let foot = end.foot(p, None);
            let slope = dot(foot.normal, dt);
            if slope.abs() < 1e-9 {
                return None;
            }
            let next = (t - foot.signed / slope).clamp(low, high);
            let moved = (next - t).abs();
            t = next;
            if moved < 1e-14 * (1.0 + t.abs()) {
                break;
            }
        }
        let (p, dt, dv) = strip.at([t, v]);
        let foot = end.foot(p, None);
        if foot.signed.abs() > 1e-7 {
            return None;
        }
        let run = -dot(foot.normal, dv) / dot(foot.normal, dt);
        let d = mul(add(mul(dt, run), dv), to - from);
        Some(Node { t: s, p, d: [d, d] })
    };
    let mut nodes = (0..=4)
        .map(|k| at(f64::from(k) / 4.0))
        .collect::<Option<Vec<_>>>()?;
    for _ in 0..7 {
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for pair in nodes.windows(2) {
            more.push(pair[0]);
            let middle = 0.5 * (pair[0].t + pair[1].t);
            let want = at(middle)?;
            if dist(fit.at(middle).0, want.p) > FIT {
                more.push(want);
                grown = true;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        if !grown {
            return Some((Curve::Spline(fit), [0.0, 1.0]));
        }
        nodes = more;
    }
    None
}
