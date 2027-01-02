//! A closed solid in binary64, and where a point is on its faces and in it.

use std::cell::OnceCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Origin;

use crate::chart::{Chart, Side, Visits};
use crate::close::{FAR_MM, PATH_SEAM, SELF_TOUCH};
use crate::geom::{
    Bounds, Curve, Frame, Patch, Surface, V, add, along, cross, dist, dot, mul, norm, sub, unit,
};
pub use crate::lists::Solid;

/// A gap and where it is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Gap {
    /// The distance, with what binary64 loses in it.
    pub gap_mm: f64,
    /// A point of the body where it is that wide.
    pub at_mm: [f64; 3],
}

impl Gap {
    /// The wider of two, and of two alike the first.
    pub fn wider(self, other: Self) -> Self {
        if other.gap_mm > self.gap_mm {
            other
        } else {
            self
        }
    }
}

/// A corner of the solid.
#[derive(Clone, Copy, Debug)]
pub struct Vertex {
    /// The place of the corner.
    pub p: V,
    /// How far the corner may be from what ends at it.
    pub tol: f64,
}

/// A finite edge. Its range ascends, and `ends` are the vertices at the range's
/// two ends; a closed edge has one vertex twice.
#[derive(Clone, Debug)]
pub struct Edge {
    /// The curve that the edge is a stretch of.
    pub curve: Arc<Curve>,
    /// The parameters of the ends on the curve.
    pub range: [f64; 2],
    /// The vertices at the two ends.
    pub ends: [usize; 2],
    /// How far the edge may be from its faces.
    pub tol: f64,
}
impl Edge {
    /// The parameter at the middle of the range.
    pub fn middle(&self) -> f64 {
        0.5 * (self.range[0] + self.range[1])
    }

    /// Whether the two are one stretch of one curve, for edges between the same
    /// corners. Two arcs of a circle have its curve and their corners in common
    /// and are not: the middle of the one is off the other.
    pub fn one_stretch(&self, other: &Self) -> bool {
        let [low, high] = other.range;
        let from_low = self.middle() - low;
        let from_low = match other.curve.period() {
            Some(turn) => from_low.rem_euclid(turn),
            None => from_low,
        };
        *self.curve == *other.curve && (0.0..=high - low).contains(&from_low)
    }
}

/// One pass of a loop along an edge.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Use {
    /// The edge, by its place in the solid.
    pub edge: usize,
    /// Whether the loop goes the way of the edge's parameter.
    pub forward: bool,
}

/// A face. Travelling along a loop with the face's normal up, the material of
/// the face is on the left.
#[derive(Clone, Debug)]
pub struct Face {
    /// The surface that the face lies on.
    pub surface: Arc<Surface>,
    /// Whether the face's outward normal is the surface's own.
    pub same: bool,
    /// The loops that bound the face, each a run of edge uses.
    pub loops: Vec<Vec<Use>>,
    /// Loops of one point: the apex of a cone.
    pub points: Vec<usize>,
    /// The steps and roles that the face comes from.
    pub origins: Vec<Origin>,
    /// How far the face may be from what it stands for.
    pub tol: f64,
    /// How far repair moved a corner of it, or of the face it was made from. The face
    /// may be that far from the part's own, and its edges are as close to it as "tol"
    /// says: what is told of the shape holds it, and no question of what meets what does.
    pub moved: f64,
    /// Which body of the solid it belongs to. The bodies of a file may run into
    /// each other, and only the file says whose a hollow is.
    pub body: usize,
}

impl Face {
    /// The same face seen from its other side.
    pub fn turn_over(&mut self) {
        self.same = !self.same;
        for row in &mut self.loops {
            row.reverse();
            for u in row {
                u.forward = !u.forward;
            }
        }
    }
}

/// A face's outward normal at a point of it.
pub(crate) fn outward(face: &Face, p: V) -> V {
    let n = face.surface.foot(p, None).normal;
    if face.same { n } else { mul(n, -1.0) }
}

/// What a body is called. Its solid and its product may have names of their own.
/// Either is empty where nothing gives it one.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Name {
    /// The name of the solid.
    pub solid: String,
    /// The name of the product.
    pub product: String,
}

impl Name {
    /// One name for the solid and its product.
    pub fn both(name: &str) -> Self {
        Self {
            solid: name.to_owned(),
            product: name.to_owned(),
        }
    }

    /// Whether neither name is given.
    pub fn is_empty(&self) -> bool {
        self.solid.is_empty() && self.product.is_empty()
    }
}

/// Where a point is on a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Place {
    /// Inside the face.
    In,
    /// Outside the face.
    Out,
    /// On the boundary, next to this edge.
    On(usize),
}

/// A refusal with a code and what it says.
pub fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// The nearest points of an edge.
#[derive(Clone, Copy, Debug)]
pub struct Near {
    /// The parameter of the nearest point on the edge.
    pub t: f64,
    /// The distance to it.
    pub gap: f64,
    /// Whether the nearest point is an end of the edge's range.
    pub end: Option<usize>,
}

/// An edge's chords.
#[derive(Clone, Debug)]
pub struct Chords {
    /// The parameters of the chords' ends.
    pub t: Vec<f64>,
    /// The points of the chords' ends.
    pub p: Vec<V>,
    /// The box of those points.
    pub bounds: Bounds,
    /// The sag that the chords were made to.
    pub sag: f64,
    /// The box of each stretch of [`Self::STRETCH`] chords: a point that is
    /// farther from a box than from a chord already read is no nearer to
    /// any chord in it, and they are not read.
    stretches: Vec<Bounds>,
}

impl Chords {
    /// How many chords have one box.
    const STRETCH: usize = 8;

    /// The chords of an edge to a sag.
    pub fn of(edge: &Edge, sag: f64) -> Self {
        let t = edge.curve.stations(edge.range, sag);
        let p: Vec<V> = t.iter().map(|t| edge.curve.point(*t)).collect();
        let boxed = |points: &[V]| {
            let mut bounds = Bounds::EMPTY;
            for q in points {
                bounds.take(*q);
            }
            bounds
        };
        let last = p.len() - 1;
        let stretches = (0..last.max(1))
            .step_by(Self::STRETCH)
            .map(|k| boxed(&p[k..=(k + Self::STRETCH).min(last)]))
            .collect();
        Self {
            bounds: boxed(&p).grown(2.0 * sag),
            t,
            p,
            sag,
            stretches,
        }
    }
    /// The nearest point of the edge itself.
    pub fn near_point(&self, edge: &Edge, q: V) -> V {
        let (_, t) = self.nearest(q);
        edge.curve.point(edge.curve.refine(q, t, Some(edge.range)))
    }
    /// The nearest chord point: its distance and parameter.
    pub fn nearest(&self, q: V) -> (f64, f64) {
        self.nearest_read(q).0
    }
    /// The nearest chord point, and how many chords and boxes were read to
    /// find it.
    pub fn nearest_read(&self, q: V) -> ((f64, f64), u64) {
        let mut best = (f64::INFINITY, self.t[0]);
        let last = self.p.len() - 1;
        let mut read = 0;
        for (n, held) in self.stretches.iter().enumerate() {
            read += 1;
            if held.away(q) > best.0 * (1.0 + 1e-9) {
                continue;
            }
            let (from, to) = (n * Self::STRETCH, ((n + 1) * Self::STRETCH).min(last));
            read += (to - from) as u64;
            for i in from..to {
                let (a, b) = (self.p[i], self.p[i + 1]);
                let d = sub(b, a);
                let l = dot(d, d);
                let s = if l > 0.0 {
                    (dot(sub(q, a), d) / l).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                let gap = dist(q, along(a, d, s));
                if gap < best.0 {
                    best = (gap, self.t[i] + (self.t[i + 1] - self.t[i]) * s);
                }
            }
        }
        (best, read)
    }
}

/// A solid with the tables its decisions read.
pub struct Read<'a> {
    /// The solid that is read.
    pub solid: &'a Solid,
    /// The chords of each edge.
    pub chords: Vec<Chords>,
    /// Each face's box.
    pub boxes: Vec<Bounds>,
    /// The faces that use each edge, once for each use.
    pub users: Vec<Vec<(usize, bool)>>,
    /// The box of the whole solid.
    pub bounds: Bounds,
    charts: Vec<OnceCell<Chart>>,
    /// The chords of boundaries read by questions that have no budget at
    /// hand, until a step pays for them ([`Self::charge`]).
    pub visits: Visits,
}

impl<'a> Read<'a> {
    /// Makes the tables of a solid's chords, boxes and edge users.
    pub fn new(solid: &'a Solid, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut bounds = Bounds::EMPTY;
        for v in solid.vertices() {
            bounds.take(v.p);
        }
        for e in solid.edges() {
            for t in e.curve.samples(e.range) {
                bounds.take(e.curve.point(t));
            }
        }
        let sag = (bounds.size() * 1e-4).clamp(1e-4, 0.02);
        dec.charge_work(8 * solid.edges().len() as u64 + 4 * solid.faces().len() as u64)?;
        let chords: Vec<Chords> = solid.edges().iter().map(|e| Chords::of(e, sag)).collect();
        let mut users = vec![Vec::new(); solid.edges().len()];
        for (i, face) in solid.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push((i, u.forward));
            }
        }
        let boxes: Vec<Bounds> = solid
            .faces()
            .iter()
            .map(|face| face_box(solid, &chords, face))
            .collect();
        for (b, face) in boxes.iter().zip(solid.faces()) {
            bounds.join(&b.grown(loose(solid, face)));
        }
        Ok(Self {
            solid,
            chords,
            boxes,
            users,
            bounds,
            charts: vec![OnceCell::new(); solid.faces().len()],
            visits: Visits::default(),
        })
    }

    /// Charges what was read of the faces' boundaries since the last time:
    /// one unit for every 256 chords that a point or a path was held against.
    /// Where a point is on a face is asked without a budget, and a face with
    /// many edges is read all round for every point, so this cost grows with
    /// the square of a part. Every search along a line pays it, and so does
    /// each step that asks without one.
    ///
    /// The rate is what a unit of work is worth elsewhere, by time: over the
    /// steps of the public files a unit takes between a quarter of a
    /// microsecond and three, and a chord a few nanoseconds. At 64 chords a
    /// unit, a round on a long rim cost twice the work for the same time.
    pub fn charge(&self, dec: &mut Decider) -> Result<(), Refusal> {
        const CHORDS: u64 = 256;
        let order = std::sync::atomic::Ordering::Relaxed;
        let read = self.visits.swap(0, order);
        self.visits.fetch_add(read % CHORDS, order);
        if read >= CHORDS {
            dec.charge_work(read / CHORDS)?;
        }
        Ok(())
    }

    /// Whether a face uses an edge twice: a cut of its own chart, and no
    /// boundary.
    pub fn is_seam(&self, face: usize, edge: usize) -> bool {
        self.users[edge].iter().filter(|(f, _)| *f == face).count() > 1
    }

    /// The point of an edge that is nearest to a point.
    pub fn nearest_on(&self, edge: usize, q: V) -> Near {
        let e = &self.solid.edges()[edge];
        let (_, start) = self.chords[edge].nearest(q);
        let t = e.curve.refine(q, start, Some(e.range));
        let gap = dist(e.curve.point(t), q);
        let reach = 1e-9 * (e.range[1] - e.range[0]);
        Near {
            t,
            gap,
            end: if t - e.range[0] <= reach {
                Some(0)
            } else if e.range[1] - t <= reach {
                Some(1)
            } else {
                None
            },
        }
    }

    /// The outward normal of a face at a point of it.
    pub fn normal(&self, face: usize, q: V) -> V {
        let f = &self.solid.faces()[face];
        let n = f.surface.foot(q, None).normal;
        if f.same { n } else { mul(n, -1.0) }
    }

    /// A face's boundary in the parameters of its surface.
    pub(crate) fn chart(&self, face: usize) -> &Chart {
        self.charts[face].get_or_init(|| {
            let uses = || self.solid.faces()[face].loops.iter().flatten();
            let pieces = uses().map(|u| {
                let e = &self.solid.edges()[u.edge];
                (u.edge, Arc::clone(&e.curve), e.range)
            });
            let sides = uses().map(|u| (u.edge, u.forward)).collect();
            let corners = |edge: usize| {
                let ends = self.solid.edges()[edge].ends;
                ends.map(|v| (v, self.solid.vertices()[v].tol))
            };
            Chart::new(
                &self.solid.faces()[face],
                pieces,
                sides,
                &corners,
                &|edge| self.solid.edges()[edge].tol,
                true,
                &self.visits,
            )
        })
    }

    /// Where a point of a face's surface is against the face's boundary, with
    /// the tolerance stored on each edge beside the one given.
    pub fn beside(&self, face: usize, q: V, tol: f64) -> Place {
        self.place_by(face, q, tol, &|edge| self.solid.edges()[edge].tol)
    }

    /// Where a point of a face's surface is against the face's boundary.
    pub fn place(&self, face: usize, q: V, tol: f64) -> Place {
        self.place_by(face, q, tol, &|_| 0.0)
    }

    fn place_by(&self, face: usize, q: V, tol: f64, own: &dyn Fn(usize) -> f64) -> Place {
        let f = &self.solid.faces()[face];
        // The apex of a cone is a corner of its face.
        let corner = |p: &usize| {
            let v = &self.solid.vertices()[*p];
            dist(v.p, q) <= tol + v.tol
        };
        if f.points.iter().any(corner) {
            return Place::In;
        }
        // The edges of the face by how far the point is from the box of
        // each: it is no nearer to the edge's chords. They are read from
        // the nearest box on, and those whose box alone is farther off than
        // the edges to be kept are not read.
        let slack = 4.0 * self.chords.first().map_or(0.0, |c| c.sag) + tol;
        let mut read = 0u64;
        // No edge is nearer than its box, so what is farther than the nearest box's edge
        // is left out before the rest is put in order.
        let (mut first, mut nearest) = (f64::INFINITY, f64::INFINITY);
        let mut boxes: Vec<(f64, usize, Use)> = Vec::new();
        for (order, u) in f.loops.iter().flatten().enumerate() {
            read += 1;
            let away = self.chords[u.edge].bounds.away(q);
            if away > (first + slack) * (1.0 + 1e-9) || self.is_seam(face, u.edge) {
                continue;
            }
            boxes.push((away, order, *u));
            if away < nearest {
                let ((gap, _), more) = self.chords[u.edge].nearest_read(q);
                read += more;
                (first, nearest) = (first.min(gap), away);
            }
        }
        let bound = (first + slack) * (1.0 + 1e-9);
        boxes.retain(|(away, ..)| *away <= bound);
        boxes.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let mut least = f64::INFINITY;
        let mut uses: Vec<(f64, usize, Use)> = Vec::new();
        for (away, order, u) in boxes {
            if away > (least + slack) * (1.0 + 1e-9) {
                break;
            }
            let ((gap, _), more) = self.chords[u.edge].nearest_read(q);
            read += more;
            least = least.min(gap);
            uses.push((gap, order, u));
        }
        self.visits
            .fetch_add(read, std::sync::atomic::Ordering::Relaxed);
        if uses.is_empty() {
            return Place::In;
        }
        // In the order the face lists them, as edges equally near are told
        // apart by it below.
        uses.retain(|(gap, ..)| *gap <= least + slack);
        uses.sort_by_key(|(_, order, _)| *order);
        let mut found: Vec<(Near, Use)> = uses
            .into_iter()
            .map(|(_, _, u)| (self.nearest_on(u.edge, q), u))
            .collect();
        found.sort_by(|a, b| a.0.gap.total_cmp(&b.0.gap));
        let (near, first) = found[0];
        if near.gap <= tol + own(first.edge) {
            return Place::On(first.edge);
        }
        // A seam bounds nothing, so a point on one is on the face. Every path from
        // there starts on a line of the chart, and none would tell.
        let on_seam = |u: &Use| {
            let chords = &self.chords[u.edge];
            chords.bounds.away(q) <= PATH_SEAM
                && self.is_seam(face, u.edge)
                && chords.nearest(q).0 <= PATH_SEAM + 2.0 * chords.sag
                && {
                    let near = self.nearest_on(u.edge, q);
                    near.gap <= PATH_SEAM && near.end.is_none()
                }
        };
        if f.loops.iter().flatten().any(on_seam) {
            return Place::In;
        }
        // Farther out than the chart's chords leave the boundary, a path tells.
        let chart = self.chart(face);
        if near.gap > 4.0 * chart.off(first.edge) + 1e-9
            && let Some(seen) = chart.seen(q)
        {
            return if seen.is_some() {
                Place::In
            } else {
                Place::Out
            };
        }
        let foot = self.solid.edges()[first.edge].curve.point(near.t);
        // This close, the point is on the left of the nearest edge or on its
        // right. Two edges that meet at the nearest vertex count together,
        // however loosely they meet there.
        let corner = |near: &Near, u: &Use| near.end.map(|k| self.solid.edges()[u.edge].ends[k]);
        let own = corner(&near, &first);
        let mut left = [0.0; 3];
        for (other, u) in &found {
            let meets = own.is_some() && corner(other, u) == own;
            let same = meets || other.gap - near.gap <= 1e-9 + 1e-7 * near.gap;
            if !same || (near.end.is_none() && other.end.is_some()) {
                continue;
            }
            let e = &self.solid.edges()[u.edge];
            let Some(mut t) = e.curve.tangent(other.t) else {
                continue;
            };
            if !u.forward {
                t = mul(t, -1.0);
            }
            let at = e.curve.point(other.t);
            if !meets && dist(at, foot) > 1e-6 {
                continue;
            }
            let side = f.surface.foot(at, None).normal;
            let side = if f.same { side } else { mul(side, -1.0) };
            if let Some(l) = unit(cross(side, t)) {
                left = add(left, l);
            }
            if near.end.is_none() {
                break;
            }
        }
        if dot(sub(q, foot), left) > 0.0 {
            Place::In
        } else {
            Place::Out
        }
    }

    /// Points inside a face, those with the most room first.
    pub fn points_in(&self, face: usize) -> Vec<V> {
        self.points_by(face, Chart::interiors)
    }

    /// The first so many of [`Self::points_in`], for less where they are few.
    pub fn first_in(&self, face: usize, count: usize) -> Vec<V> {
        let mut out = self.points_by(face, |chart, sides| chart.first_interiors(sides, count));
        out.truncate(count);
        out
    }

    fn points_by(&self, face: usize, open: impl Fn(&Chart, &[Side]) -> Vec<V>) -> Vec<V> {
        let f = &self.solid.faces()[face];
        let mut uses = f.loops.iter().flatten();
        if uses.all(|u| self.is_seam(face, u.edge)) {
            // A closed face, cut only along seams or not at all.
            let turn = std::f64::consts::TAU;
            let quarter = std::f64::consts::FRAC_PI_2;
            let wide = match &*f.surface {
                Surface::Patch(p) => p.domain(),
                Surface::Revolution { range, .. } => [[0.0, turn], *range],
                Surface::Sphere { .. } => [[0.0, turn], [-quarter, quarter]],
                Surface::Torus { .. } => [[0.0, turn]; 2],
                // The others have no closed face.
                _ => return Vec::new(),
            };
            // Points all over it, in no line with each other.
            return (1..=8)
                .map(|k| {
                    let k = f64::from(k);
                    let [s, t] = [0.754_878, 0.569_840].map(|step| (k * step).fract());
                    let at = |[low, high]: [f64; 2], s: f64| low + (high - low) * s;
                    f.surface.point([at(wide[0], s), at(wide[1], t)])
                })
                .collect();
        }
        let sides: Vec<Side> = f
            .loops
            .iter()
            .flatten()
            .map(|u| (u.edge, u.forward))
            .collect();
        open(self.chart(face), &sides)
    }

    /// Whether separate sheets of the boundary meet at a point.
    ///
    /// A sheet is what is joined there: the two faces along an edge, and the
    /// edges of a face that follow each other round a corner. A face may have
    /// a part in each of two sheets. The wall of a bore does, where another bore
    /// touches it along the wall's own seam: the seam is then an edge of
    /// two wedges of material, one on each side, and the wall goes away from the
    /// contact both ways.
    pub fn touches_itself(&self, q: V) -> bool {
        // The edges and the vertices that each part of a face there has.
        let mut parts: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
        for face in 0..self.solid.faces().len() {
            let f = &self.solid.faces()[face];
            if !self.boxes[face].grown(SELF_TOUCH).holds(q)
                || f.surface.foot(q, None).signed.abs() > SELF_TOUCH
                || self.place(face, q, SELF_TOUCH) == Place::Out
            {
                continue;
            }
            let near = |edge: usize| {
                self.chords[edge].bounds.grown(SELF_TOUCH).holds(q)
                    && self.nearest_on(edge, q).gap <= SELF_TOUCH + self.solid.edges()[edge].tol
            };
            let mut own: Vec<(Vec<usize>, Vec<usize>)> = Vec::new();
            for u in f.loops.iter().flatten().filter(|u| near(u.edge)) {
                // The ends of the edge at the place are corners of the face.
                let ends = self.solid.edges()[u.edge].ends;
                let mut corners: Vec<usize> = ends
                    .into_iter()
                    .filter(|v| {
                        let v = &self.solid.vertices()[*v];
                        dist(v.p, q) <= SELF_TOUCH + v.tol
                    })
                    .collect();
                let mut edges = vec![u.edge];
                own.retain(|(others, shared)| {
                    let apart = shared.iter().all(|v| !corners.contains(v));
                    if !apart {
                        edges.extend(others);
                        corners.extend(shared);
                    }
                    apart
                });
                own.push((edges, corners));
            }
            if own.is_empty() {
                // The place is inside the face.
                own.push((Vec::new(), Vec::new()));
            }
            parts.extend(own);
        }
        // Parts with an edge in common are one sheet.
        let mut sheets: Vec<Vec<usize>> = Vec::new();
        for (mut edges, _) in parts {
            sheets.retain(|own| {
                let apart = own.iter().all(|e| !edges.contains(e));
                if !apart {
                    edges.extend(own);
                }
                apart
            });
            sheets.push(edges);
        }
        sheets.len() > 1
    }

    /// Where a line goes through the boundary after a parameter, in order.
    /// `None` where it grazes a face or comes within an edge's tolerance of
    /// the edge, where nothing says which face it meets.
    pub fn passes(
        &self,
        o: V,
        dir: V,
        after: f64,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Pass>>, Refusal> {
        self.passes_of(0..self.solid.faces().len(), o, dir, after, dec)
    }

    /// [`Self::passes`] through some of the faces.
    pub fn passes_of(
        &self,
        faces: impl Iterator<Item = usize>,
        o: V,
        dir: V,
        after: f64,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Pass>>, Refusal> {
        let path = Curve::Line { o, d: dir };
        let mut out: Vec<Pass> = Vec::new();
        self.charge(dec)?;
        for face in faces {
            let f = &self.solid.faces()[face];
            // A block whose top was healed 0.02 mm over its walls read every
            // point in it as outside: a line up never met the top, which lies
            // that far off the box of its boundary.
            let reach = self.boxes[face].grown(1e-6 + loose(self.solid, f));
            let Some([low, high]) = reach.clip(o, dir) else {
                continue;
            };
            if high < after {
                continue;
            }
            dec.charge_work(4)?;
            let range = [low.max(after) - 1e-6, high + 1e-6];
            // Only where the line comes to a box that holds some of the surface.
            let mut hits = Vec::new();
            for part in f.surface.along_line((o, dir), range, 1e-5) {
                hits.extend(crate::meet::roots::crossings(
                    &path, part, &f.surface, 1e-7, dec,
                )?);
            }
            for hit in hits {
                if hit.t < after {
                    continue;
                }
                let p = path.point(hit.t);
                match self.beside(face, p, 1e-6) {
                    Place::Out => {}
                    Place::In if hit.through => {
                        let lean = dot(self.normal(face, p), dir);
                        out.push(Pass {
                            t: hit.t,
                            face,
                            lean,
                        });
                    }
                    _ => return Ok(None),
                }
            }
        }
        out.sort_by(|a, b| a.t.total_cmp(&b.t));
        self.charge(dec)?;
        Ok(Some(out))
    }

    /// The parts of a line inside the solid, in order. `None` where the line
    /// grazes a face or meets an edge.
    pub fn spans_inside(
        &self,
        o: V,
        dir: V,
        dec: &mut Decider,
    ) -> Result<Option<Vec<[f64; 2]>>, Refusal> {
        let Some(dir) = unit(dir) else {
            return Ok(None);
        };
        let at = self.passes(o, dir, f64::NEG_INFINITY, dec)?;
        Ok(at
            .filter(|at| at.len().is_multiple_of(2))
            .map(|at| at.chunks(2).map(|pair| [pair[0].t, pair[1].t]).collect()))
    }

    /// Whether a point is inside the solid, from the faces a ray crosses.
    pub fn contains(&self, q: V, dec: &mut Decider) -> Result<bool, Refusal> {
        for dir in rays() {
            // A point this near a face is on neither side of it.
            if let Some(passes) = self.passes(q, dir, -1e-7, dec)?
                && passes.first().is_none_or(|first| first.t > 1e-7)
            {
                return Ok(depth(&passes, 0.0) > 0);
            }
        }
        Err(refuse(
            "tolerant.side",
            "no line from a point of one body crosses the other body cleanly",
        ))
    }
}

/// A line going through a face.
#[derive(Clone, Copy, Debug)]
pub struct Pass {
    /// The parameter of the line where it goes through.
    pub t: f64,
    /// The face, by its place in the solid.
    pub face: usize,
    /// The cosine between the line and the outward normal: positive where the
    /// line leaves the material.
    pub lean: f64,
}

/// How many bodies deep a place on a line is, from the passes after it. A
/// boundary the right way out gives one inside and none outside, and any other
/// number where it runs through itself or is inside out.
pub fn depth(passes: &[Pass], t: f64) -> i32 {
    passes
        .iter()
        .filter(|pass| pass.t > t)
        .map(|pass| if pass.lean > 0.0 { 1 } else { -1 })
        .sum()
}

/// Directions that are square to nothing in particular.
pub(crate) fn rays() -> impl Iterator<Item = V> {
    [
        [0.537_7, 0.291_3, 0.791_1],
        [-0.301_9, 0.863_1, 0.404_9],
        [0.713_9, -0.604_2, 0.353_6],
        [-0.433_8, -0.250_1, -0.865_6],
        [0.127_1, 0.441_9, -0.888_0],
        [-0.811_3, 0.377_7, 0.446_1],
        [0.061_7, -0.947_3, -0.314_1],
    ]
    .into_iter()
    .filter_map(unit)
}

/// The parameters of a patch that a face on it can reach.
pub(crate) fn patch_range(
    solid: &Solid,
    chords: &[Chords],
    face: &Face,
    p: &Patch,
) -> [[f64; 2]; 2] {
    // Between borders, a face lies within the parameters of its
    // boundary. Where the patch closes on itself it may go round.
    let (closed, domain) = (p.closed(), p.domain());
    let mut range = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
    for u in face.loops.iter().flatten() {
        let mut seed = None;
        for q in &chords[u.edge].p {
            // The last foot leads to the next along one edge.
            let tol = solid.edges()[u.edge].tol;
            let uv = face.surface.foot_on(*q, seed, tol).uv;
            seed = Some(uv);
            for i in 0..2 {
                range[i] = [range[i][0].min(uv[i]), range[i][1].max(uv[i])];
            }
        }
    }
    // A face that goes all the way round one parameter may go on over a pole, where the
    // surface comes to a point and no edge has to be.
    if closed.contains(&true) {
        for (_, i, value) in crate::outline::collapsed(p) {
            if closed[1 - i] && range[i][0] <= range[i][1] {
                range[i] = [range[i][0].min(value), range[i][1].max(value)];
            }
        }
    }
    for i in 0..2 {
        let slack = 0.01 * (domain[i][1] - domain[i][0]);
        range[i] = if closed[i] || range[i][0] > range[i][1] {
            domain[i]
        } else {
            [range[i][0] - slack, range[i][1] + slack]
        };
    }
    range
}

/// How far a face's surface may lie from its boundary: as far as its edges are
/// loose.
fn loose(solid: &Solid, face: &Face) -> f64 {
    let uses = face.loops.iter().flatten();
    uses.map(|u| solid.edges()[u.edge].tol).fold(0.0, f64::max)
}

/// A box round a face: its boundary, and for a curved surface the parts that
/// bulge past the boundary.
fn face_box(solid: &Solid, chords: &[Chords], face: &Face) -> Bounds {
    let mut bounds = Bounds::EMPTY;
    for u in face.loops.iter().flatten() {
        bounds.join(&chords[u.edge].bounds);
    }
    for p in &face.points {
        bounds.take(solid.vertices()[*p].p);
    }
    let whole = |o: V, r: f64| Bounds {
        low: o.map(|x| x - r),
        high: o.map(|x| x + r),
    };
    let extra = match &*face.surface {
        Surface::Plane(_) => return bounds,
        // A cylinder or cone face reaches no farther along its axis than its
        // boundary, and round it no farther than its radius.
        Surface::Cylinder { f, r } => ring_box(solid, chords, face, f.o, f.z, |_| *r),
        Surface::Cone { f, r, slope } => {
            ring_box(solid, chords, face, f.o, f.z, |h| (r + h * slope).abs())
        }
        Surface::Sphere { f, r } => whole(f.o, *r),
        Surface::Torus { f, major, minor } => {
            let mut b = Bounds::EMPTY;
            for i in 0..3 {
                let flat = (1.0 - f.z[i] * f.z[i]).max(0.0).sqrt() * major + minor;
                b.low[i] = f.o[i] - flat;
                b.high[i] = f.o[i] + flat;
            }
            b
        }
        Surface::Patch(p) => p.bounds_over(patch_range(solid, chords, face, p)),
        Surface::Revolution { curve, f, range } => {
            // The curve leaves its chords by no more than their sagitta.
            let sag = 1e-3 * curve.length(*range);
            let mut b = Bounds::EMPTY;
            for t in curve.stations(*range, sag) {
                let p = f.local(curve.point(t));
                let r = p[0].hypot(p[1]);
                let c = along(f.o, f.z, p[2]);
                b.join(&whole(c, r + 2.0 * sag));
            }
            b
        }
    };
    // A face may be all of its surface but a small window, so its boundary
    // alone never bounds it.
    bounds.join(&extra);
    bounds
}

fn ring_box(
    solid: &Solid,
    chords: &[Chords],
    face: &Face,
    o: V,
    z: V,
    radius: impl Fn(f64) -> f64,
) -> Bounds {
    let mut range = [f64::INFINITY, f64::NEG_INFINITY];
    let mut take = |p: V| {
        let h = dot(sub(p, o), z);
        range = [range[0].min(h), range[1].max(h)];
    };
    for u in face.loops.iter().flatten() {
        for p in &chords[u.edge].p {
            take(*p);
        }
    }
    for p in &face.points {
        take(solid.vertices()[*p].p);
    }
    let mut out = Bounds::EMPTY;
    for h in range {
        if h.is_finite() {
            let (c, r) = (along(o, z, h), radius(h));
            let flat = z.map(|z| (1.0 - z * z).max(0.0).sqrt() * r);
            out.take(sub(c, flat));
            out.take(add(c, flat));
        }
    }
    out
}

impl Solid {
    /// The vertex a use starts from and the one it ends at.
    pub fn run(&self, u: Use) -> [usize; 2] {
        let [a, b] = self.edges()[u.edge].ends;
        if u.forward { [a, b] } else { [b, a] }
    }

    /// The area that a boundary holds in a plane: positive where it goes
    /// round anticlockwise, seen with the plane's normal up.
    ///
    /// Each edge gives the share that its own curve sweeps
    /// ([`Curve::swept`]), so the sum is the same however the boundary is
    /// cut into edges. Where an edge ends at the corner the next one starts
    /// from, the two curves end as far apart as the corner is loose, and the
    /// straight way between them is part of the boundary too: left out, it
    /// would cost the corner's width times its distance from the plane's
    /// origin, which on a part far from that origin is more than a thin face
    /// holds.
    pub fn held(&self, row: &[Use], f: &Frame) -> f64 {
        // The points a use starts from and ends at, on its curve.
        let ends = |u: Use| {
            let e = &self.edges()[u.edge];
            let [a, b] = e.range.map(|t| e.curve.point(t));
            if u.forward { [a, b] } else { [b, a] }
        };
        let mut area = 0.0;
        for (k, u) in row.iter().enumerate() {
            let e = &self.edges()[u.edge];
            let own = dot(e.curve.swept(e.range, f.o), f.z);
            area += if u.forward { own } else { -own };
            let next = row[(k + 1) % row.len()];
            if self.run(*u)[1] == self.run(next)[0] {
                let (from, to) = (ends(*u)[1], ends(next)[0]);
                area += 0.5 * dot(cross(sub(from, f.o), sub(to, f.o)), f.z);
            }
        }
        area
    }

    /// The largest stored tolerance.
    pub fn tolerance(&self) -> f64 {
        self.vertices()
            .iter()
            .map(|v| v.tol)
            .chain(self.edges().iter().map(|e| e.tol))
            .chain(self.faces().iter().map(|f| f.tol))
            .fold(0.0, f64::max)
    }

    /// How far repair moved a corner of the solid.
    pub fn moved(&self) -> f64 {
        self.faces()
            .iter()
            .map(|face| face.moved)
            .fold(0.0, f64::max)
    }

    /// How far the solid may be from the part it stands for: what it is told to be
    /// known to.
    pub fn known_to(&self) -> f64 {
        self.tolerance().max(self.moved())
    }

    /// Drops the vertices and edges no face uses.
    pub fn compact(&mut self) {
        let (all_vertices, all_edges, faces) = self.lists_mut();
        let mut edge_map = vec![usize::MAX; all_edges.len()];
        let mut vertex_map = vec![usize::MAX; all_vertices.len()];
        let mut edges = Vec::new();
        let mut vertices = Vec::new();
        for face in faces {
            for u in face.loops.iter_mut().flatten() {
                if edge_map[u.edge] == usize::MAX {
                    edge_map[u.edge] = edges.len();
                    let mut e = all_edges[u.edge].clone();
                    for end in &mut e.ends {
                        if vertex_map[*end] == usize::MAX {
                            vertex_map[*end] = vertices.len();
                            vertices.push(all_vertices[*end]);
                        }
                        *end = vertex_map[*end];
                    }
                    edges.push(e);
                }
                u.edge = edge_map[u.edge];
            }
            for p in &mut face.points {
                if vertex_map[*p] == usize::MAX {
                    vertex_map[*p] = vertices.len();
                    vertices.push(all_vertices[*p]);
                }
                *p = vertex_map[*p];
            }
        }
        *all_edges = edges;
        *all_vertices = vertices;
    }

    /// Makes one corner of the two ends of an edge that is no longer than their
    /// tolerances and `join` together, and drops the edge. An edge that one of
    /// the bodies `before` had, whole, is no such edge, however short: where a
    /// file has a loose corner its own short edges are as short as that, and a
    /// hole that all but closes has edges shorter than `join` all round it.
    /// Dropping some of those left the rest between corners they did not end
    /// at, and their faces could not be drawn.
    pub fn join_corners(&mut self, join: f64, before: &[&Self]) {
        let had = |e: &Edge| {
            let range = |e: &Edge| e.range.map(f64::to_bits);
            let mut known = before.iter().flat_map(|solid| solid.edges());
            known.any(|own| range(own) == range(e) && own.curve == e.curve)
        };
        for i in 0..self.edges().len() {
            let e = &self.edges()[i];
            let [a, b] = e.ends;
            let reach = self.vertices()[a].tol + self.vertices()[b].tol + join;
            let p = self.vertices()[a].p;
            let far = (1..=4)
                .map(|k| {
                    let s = f64::from(k) / 4.0;
                    dist(e.curve.point(e.range[0] + s * (e.range[1] - e.range[0])), p)
                })
                .fold(0.0, f64::max);
            // A loop of its own is an edge round something, however small.
            let alone = self
                .faces()
                .iter()
                .flat_map(|f| &f.loops)
                .any(|row| row.len() < 2 && row.iter().any(|u| u.edge == i));
            if a == b || far > reach || alone || had(e) {
                continue;
            }
            self.vertices_mut()[a].tol = self.vertices()[a].tol.max(far + self.vertices()[b].tol);
            for edge in self.edges_mut() {
                for end in &mut edge.ends {
                    if *end == b {
                        *end = a;
                    }
                }
            }
            for face in self.faces_mut() {
                for p in &mut face.points {
                    if *p == b {
                        *p = a;
                    }
                }
                for row in &mut face.loops {
                    row.retain(|u| u.edge != i);
                }
            }
        }
    }

    /// Joins the pieces of a cut edge again where nothing else meets them.
    /// The later piece loses its uses and is dropped by [`Self::compact`].
    pub fn join_edges(&mut self) {
        let mut at: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); self.vertices().len()];
        let mut users = vec![Vec::new(); self.edges().len()];
        for (i, face) in self.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(i);
                for v in self.edges()[u.edge].ends {
                    at[v].insert(u.edge);
                }
            }
        }
        for v in 0..self.vertices().len() {
            let pair: Vec<usize> = at[v].iter().copied().collect();
            let [a, b] = pair[..] else { continue };
            let (one, two) = (&self.edges()[a], &self.edges()[b]);
            // A path on a closed patch stops at the patch's borders, so an edge
            // that crosses one stays in two pieces.
            let borders = users[a].iter().any(|f| {
                let surface = &self.faces()[*f].surface;
                let Surface::Patch(patch) = &**surface else {
                    return false;
                };
                let closed = patch.closed();
                (closed[0] || closed[1]) && {
                    let uv = surface.foot(self.vertices()[v].p, None).uv;
                    (0..2).any(|i| {
                        let [low, high] = patch.domain()[i];
                        closed[i] && (uv[i] - low).min(high - uv[i]) < 1e-6 * (high - low)
                    })
                }
            });
            if borders {
                continue;
            }
            if one.curve != two.curve || {
                let (mut x, mut y) = (users[a].clone(), users[b].clone());
                x.sort_unstable();
                y.sort_unstable();
                x != y
            } {
                continue;
            }
            // The piece that ends at the vertex, then the one that starts.
            let (first, second) = if one.ends[1] == v && two.ends[0] == v {
                (a, b)
            } else if two.ends[1] == v && one.ends[0] == v {
                (b, a)
            } else {
                continue;
            };
            let (p, q) = (self.edges()[first].clone(), self.edges()[second].clone());
            let mut shift = p.range[1] - q.range[0];
            if let Some(period) = p.curve.period() {
                shift = (shift / period).round() * period;
            } else {
                shift = 0.0;
            }
            if (p.range[1] - q.range[0] - shift).abs() > 1e-6 * (1.0 + p.range[1].abs())
                || p.ends[0] == q.ends[1]
            {
                continue;
            }
            self.edges_mut()[first].range = [p.range[0], q.range[1] + shift];
            self.edges_mut()[first].ends = [p.ends[0], q.ends[1]];
            self.edges_mut()[first].tol = p.tol.max(q.tol);
            for face in self.faces_mut() {
                for row in &mut face.loops {
                    if row.len() > 1 {
                        row.retain(|u| u.edge != second);
                    }
                }
            }
            at[v].clear();
            for w in q.ends {
                if at[w].remove(&second) {
                    at[w].insert(first);
                }
            }
        }
    }

    /// The faces of each connected shell.
    pub fn shells(&self) -> Vec<Vec<usize>> {
        let mut group: Vec<usize> = (0..self.faces().len()).collect();
        fn root(group: &mut [usize], mut i: usize) -> usize {
            while group[i] != i {
                group[i] = group[group[i]];
                i = group[i];
            }
            i
        }
        let mut first = vec![usize::MAX; self.edges().len()];
        for (i, face) in self.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                if first[u.edge] == usize::MAX {
                    first[u.edge] = i;
                } else {
                    let (a, b) = (root(&mut group, first[u.edge]), root(&mut group, i));
                    group[a.max(b)] = a.min(b);
                }
            }
        }
        let mut shells: Vec<Vec<usize>> = Vec::new();
        let mut at = vec![usize::MAX; self.faces().len()];
        for i in 0..self.faces().len() {
            let r = root(&mut group, i);
            if at[r] == usize::MAX {
                at[r] = shells.len();
                shells.push(Vec::new());
            }
            shells[at[r]].push(i);
        }
        shells
    }

    /// Gives each pair of faces round one wedge of material its own copy of an
    /// edge that more than two faces use.
    ///
    /// A body that touches itself along an edge has no manifold boundary
    /// there. Its material on either side of the edge has, so the boundary of
    /// each wedge is closed by itself (Hoffmann, "Geometric and Solid
    /// Modeling", 1989, chapter 2).
    pub fn part_edges(&mut self) {
        let mut users: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); self.edges().len()];
        for (i, face) in self.faces().iter().enumerate() {
            for (j, row) in face.loops.iter().enumerate() {
                for (k, u) in row.iter().enumerate() {
                    users[u.edge].push((i, j, k));
                }
            }
        }
        for edge in 0..users.len() {
            let uses = users[edge].clone();
            if uses.len() < 4 || !uses.len().is_multiple_of(2) {
                continue;
            }
            let e = self.edges()[edge].clone();
            let t = e.range[0] + 0.437 * (e.range[1] - e.range[0]);
            let (at, Some(axis)) = (e.curve.point(t), e.curve.tangent(t)) else {
                continue;
            };
            let reach = 0.02 * dist(at, self.vertices()[e.ends[0]].p).max(1e-3);
            // The way into each face from the edge, and whether its material
            // is met turning on or back about the edge.
            let ways: Vec<(V, bool)> = uses
                .iter()
                .map(|&(i, j, k)| {
                    let face = &self.faces()[i];
                    let n = face.surface.foot(at, None).normal;
                    let n = if face.same { n } else { mul(n, -1.0) };
                    let forward = face.loops[j][k].forward;
                    let side = mul(cross(n, axis), if forward { 1.0 } else { -1.0 });
                    let on = face.surface.foot(along(at, side, reach), None).uv;
                    // The surface bends, so faces that leave the edge the
                    // same way are told apart a little way out.
                    let way = sub(face.surface.point(on), at);
                    (way, dot(cross(axis, side), n) < 0.0)
                })
                .collect();
            let first = ways[0].0;
            let angle: Vec<f64> = ways
                .iter()
                .map(|(way, _)| turn(axis, first, *way).rem_euclid(std::f64::consts::TAU))
                .collect();
            let mut left: Vec<usize> = (0..uses.len()).filter(|k| ways[*k].1).collect();
            // One wedge keeps the edge.
            left.remove(0);
            for a in left {
                let Some(b) = (0..uses.len()).filter(|k| !ways[*k].1).min_by(|x, y| {
                    let gap = |k: usize| (angle[k] - angle[a]).rem_euclid(std::f64::consts::TAU);
                    gap(*x).total_cmp(&gap(*y))
                }) else {
                    continue;
                };
                self.edges_mut().push(e.clone());
                self.touches.push(at);
                for k in [a, b] {
                    let (i, j, k) = uses[k];
                    self.faces_mut()[i].loops[j][k].edge = self.edges().len() - 1;
                }
            }
        }
    }

    /// Gives each sheet of the boundary at a vertex its own copy of it.
    ///
    /// Faces that meet at a vertex and share no edge there are separate
    /// sheets that touch, as two edges of [`Self::part_edges`] are. A face with
    /// two corners there, such as one with a round window that touches its
    /// edge, belongs to one sheet, and its two boundaries share the vertex.
    pub fn part_vertices(&mut self) {
        self.part_corners(true);
    }

    /// Gives each round of faces at a vertex its own copy of it, as the one solid has
    /// it: the two boundaries of a face that touch there have one each too.
    pub fn part_rounds(&mut self) {
        self.part_corners(false);
    }

    /// The above, with the corners of one face at a vertex `joined` or not.
    fn part_corners(&mut self, joined: bool) {
        // The ends of edges that meet at each vertex, joined where a face
        // goes from one to the next.
        let end = |edge: usize, end: usize| 2 * edge + end;
        let mut group: Vec<usize> = (0..2 * self.edges().len()).collect();
        fn root(group: &mut [usize], mut i: usize) -> usize {
            while group[i] != i {
                group[i] = group[group[i]];
                i = group[i];
            }
            i
        }
        let mut used = vec![false; self.edges().len()];
        for face in self.faces() {
            let mut corner: BTreeMap<usize, usize> = BTreeMap::new();
            for row in &face.loops {
                for (k, u) in row.iter().enumerate() {
                    let next = row[(k + 1) % row.len()];
                    used[u.edge] = true;
                    let last = end(u.edge, usize::from(u.forward));
                    let at = self.edges()[u.edge].ends[usize::from(u.forward)];
                    let first = if joined {
                        *corner.entry(at).or_insert(last)
                    } else {
                        last
                    };
                    for other in [end(next.edge, usize::from(!next.forward)), first] {
                        let (a, b) = (root(&mut group, last), root(&mut group, other));
                        group[a.max(b)] = a.min(b);
                    }
                }
            }
        }
        let mut sheets: Vec<Vec<(usize, usize)>> = vec![Vec::new(); self.vertices().len()];
        for edge in (0..self.edges().len()).filter(|edge| used[*edge]) {
            for k in 0..2 {
                let sheet = root(&mut group, end(edge, k));
                let v = self.edges()[edge].ends[k];
                let own = match sheets[v].iter().position(|(s, _)| *s == sheet) {
                    Some(i) => sheets[v][i].1,
                    None => {
                        let own = if sheets[v].is_empty() {
                            v
                        } else {
                            self.touches.push(self.vertices()[v].p);
                            let again = self.vertices()[v];
                            self.vertices_mut().push(again);
                            self.vertices().len() - 1
                        };
                        sheets[v].push((sheet, own));
                        own
                    }
                };
                self.edges_mut()[edge].ends[k] = own;
            }
        }
    }

    /// Gives a closed edge a second corner where its one corner is a point at
    /// which it touches another edge.
    ///
    /// A closed edge begins and ends at its corner. Where another boundary
    /// only touches it there, a reader that looks for the place the two meet
    /// finds it at both ends of the edge's range at once, and OpenCASCADE then
    /// reports boundaries that cross. With a second corner on the far side
    /// the touch is the plain end of two edges. OpenCASCADE's own results have
    /// that form.
    pub fn part_closed(&mut self) {
        let mut at: Vec<Vec<(usize, usize)>> = vec![Vec::new(); self.vertices().len()];
        let mut used = vec![false; self.edges().len()];
        for u in self.faces().iter().flat_map(|f| f.loops.iter().flatten()) {
            used[u.edge] = true;
        }
        for (i, e) in self.edges().iter().enumerate().filter(|(i, _)| used[*i]) {
            for k in 0..2 {
                at[e.ends[k]].push((i, k));
            }
        }
        for i in 0..self.edges().len() {
            let e = self.edges()[i].clone();
            let v = e.ends[0];
            if !used[i] || v != e.ends[1] {
                continue;
            }
            let Some(way) = e.curve.tangent(e.range[0]) else {
                continue;
            };
            let touches = at[v].iter().any(|&(other, k)| {
                let g = &self.edges()[other];
                other != i
                    && g.curve
                        .tangent(g.range[k])
                        .is_some_and(|t| norm(cross(t, way)) <= 1e-3)
            });
            if !touches {
                continue;
            }
            let middle = e.middle();
            self.vertices_mut().push(Vertex {
                p: e.curve.point(middle),
                tol: e.tol,
            });
            let w = self.vertices().len() - 1;
            self.edges_mut()[i].range = [e.range[0], middle];
            self.edges_mut()[i].ends = [v, w];
            self.edges_mut().push(Edge {
                range: [middle, e.range[1]],
                ends: [w, v],
                ..e
            });
            let second = self.edges().len() - 1;
            for row in self.faces_mut().iter_mut().flat_map(|f| &mut f.loops) {
                let mut next = Vec::with_capacity(row.len() + 1);
                for u in row.iter() {
                    if u.edge != i {
                        next.push(*u);
                        continue;
                    }
                    let far = Use {
                        edge: second,
                        forward: u.forward,
                    };
                    next.extend(if u.forward { [*u, far] } else { [far, *u] });
                }
                *row = next;
            }
        }
    }

    /// Every edge is used twice, once each way, and every loop closes.
    pub fn check_closed(&self) -> Result<(), String> {
        let mut uses = vec![[0usize; 2]; self.edges().len()];
        for (i, face) in self.faces().iter().enumerate() {
            for row in &face.loops {
                for (k, u) in row.iter().enumerate() {
                    uses[u.edge][usize::from(u.forward)] += 1;
                    let next = row[(k + 1) % row.len()];
                    if self.run(*u)[1] != self.run(next)[0] {
                        return Err(format!("a boundary of face {i} does not close"));
                    }
                }
            }
        }
        match uses.iter().position(|u| *u != [1, 1] && *u != [0, 0]) {
            Some(edge) => {
                let e = &self.edges()[edge];
                Err(format!(
                    "the edge at {:?} has {} faces on it",
                    e.curve.point(e.middle()).map(|x| (x * 1e4).round() / 1e4),
                    uses[edge][0] + uses[edge][1]
                ))
            }
            None => Ok(()),
        }
    }

    /// Measures the edges and vertices that `fresh` names against their faces
    /// and stores the largest gap of each with a tenth more. Returns the
    /// largest value stored for them.
    ///
    /// The gap from a plane, cylinder, cone, sphere or torus is a bound over
    /// the whole edge. From a spline patch or a turned curve it is the largest
    /// of samples, four in every smooth piece of the edge; it is no proved bound.
    pub fn measure(
        &mut self,
        fresh: &dyn Fn(usize) -> bool,
        dec: &mut Decider,
    ) -> Result<f64, Refusal> {
        self.measure_told(fresh, &mut |_, _, _| (), dec)
    }

    /// [`Self::measure`], which also tells each gap it finds: the edge, the face it
    /// is from, or `None` for a corner at its end, and where it is widest.
    pub fn measure_told(
        &mut self,
        fresh: &dyn Fn(usize) -> bool,
        told: &mut dyn FnMut(usize, Option<usize>, Gap),
        dec: &mut Decider,
    ) -> Result<f64, Refusal> {
        let mut users = vec![Vec::new(); self.edges().len()];
        for (i, face) in self.faces().iter().enumerate() {
            for u in face.loops.iter().flatten() {
                users[u.edge].push(i);
            }
        }
        let mut largest = 0.0f64;
        for (i, faces) in users.iter().enumerate() {
            if faces.is_empty() || !fresh(i) {
                continue;
            }
            let e = &self.edges()[i];
            let stations = e.curve.samples(e.range);
            dec.charge_work(4 + stations.len() as u64)?;
            let mut gap = 0.0f64;
            for &face in faces {
                let surface = &self.faces()[face].surface;
                if let Some((gap_mm, at_mm)) =
                    crate::meet::bound::whole_gap_at(&e.curve, e.range, surface)
                {
                    told(i, Some(face), Gap { gap_mm, at_mm });
                    gap = gap.max(gap_mm);
                    continue;
                }
                let mut seed = None;
                let mut widest = (0.0, e.range[0]);
                for &t in &stations {
                    let foot = surface.foot_on(e.curve.point(t), seed, e.tol);
                    if matches!(**surface, Surface::Patch(_)) {
                        seed = Some(foot.uv);
                    }
                    if foot.signed.abs() > widest.0 {
                        widest = (foot.signed.abs(), t);
                    }
                }
                gap = gap.max(widest.0);
                let at_mm = e.curve.point(widest.1);
                told(
                    i,
                    Some(face),
                    Gap {
                        gap_mm: widest.0,
                        at_mm,
                    },
                );
            }
            let ends: [f64; 2] = std::array::from_fn(|k| {
                dist(e.curve.point(e.range[k]), self.vertices()[e.ends[k]].p)
            });
            for (gap_mm, end) in ends.into_iter().zip(e.ends) {
                let at_mm = self.vertices()[end].p;
                told(i, None, Gap { gap_mm, at_mm });
            }
            let tol = (1.1 * gap + 1e-12).max(1e-9);
            let ends_at = e.ends;
            self.edges_mut()[i].tol = tol.max(if gap <= self.edges()[i].tol {
                self.edges()[i].tol
            } else {
                0.0
            });
            largest = largest.max(self.edges()[i].tol);
            let own = self.edges()[i].tol;
            for k in 0..2 {
                let v = &mut self.vertices_mut()[ends_at[k]];
                v.tol = v.tol.max(1.1 * ends[k]).max(own);
                largest = largest.max(v.tol);
            }
        }
        Ok(largest)
    }

    /// Adds another solid's shells beside this one's.
    pub fn append(&mut self, other: &Self) {
        let (v, e) = (self.vertices().len(), self.edges().len());
        let body = self
            .faces()
            .iter()
            .map(|face| face.body + 1)
            .max()
            .unwrap_or(0);
        self.touches.extend(&other.touches);
        if self.unsure.is_none() {
            self.unsure.clone_from(&other.unsure);
        }
        if self.name.is_empty() {
            self.name.clone_from(&other.name);
        }
        self.vertices_mut().extend(other.vertices().iter().copied());
        self.edges_mut()
            .extend(other.edges().iter().map(|edge| Edge {
                ends: edge.ends.map(|end| end + v),
                ..edge.clone()
            }));
        self.faces_mut().extend(other.faces().iter().map(|face| {
            Face {
                loops: face
                    .loops
                    .iter()
                    .map(|row| {
                        row.iter()
                            .map(|u| Use {
                                edge: u.edge + e,
                                forward: u.forward,
                            })
                            .collect()
                    })
                    .collect(),
                points: face.points.iter().map(|p| p + v).collect(),
                body: face.body + body,
                ..face.clone()
            }
        }));
    }

    /// Where a solid that stands far from the origin is read and weighed from: a whole
    /// number of millimetres near its middle, so that taking it off loses nothing.
    /// `None` for a solid near the origin, which is left where it is.
    pub fn home(&self) -> Option<V> {
        let mut ends = [[f64::INFINITY; 3], [f64::NEG_INFINITY; 3]];
        let mut take = |p: V| {
            for i in 0..3 {
                ends[0][i] = ends[0][i].min(p[i]);
                ends[1][i] = ends[1][i].max(p[i]);
            }
        };
        for edge in self.edges() {
            take(edge.curve.point(edge.range[0]));
            take(edge.curve.point(edge.range[1]));
        }
        for face in self.faces().iter().filter(|face| face.loops.is_empty()) {
            if let Some((frame, _)) = face.surface.formula() {
                take(frame.o);
            }
        }
        let middle: V = std::array::from_fn(|i| (0.5 * (ends[0][i] + ends[1][i])).round());
        let far = middle.iter().any(|x| x.abs() > FAR_MM);
        (far && middle.iter().all(|x| x.is_finite())).then_some(middle)
    }

    /// The solid as it is read and weighed: brought home where it stands far off, and
    /// the place it was brought from.
    pub fn at_home(&self) -> (std::borrow::Cow<'_, Self>, V) {
        let Some(home) = self.home() else {
            return (std::borrow::Cow::Borrowed(self), [0.0; 3]);
        };
        (
            std::borrow::Cow::Owned(self.shifted(home.map(|x| -x))),
            home,
        )
    }

    /// The solid moved by so many millimetres along each axis.
    pub fn shifted(&self, by: V) -> Self {
        self.placed(&crate::geom::Map {
            rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            shift: by,
        })
    }

    /// The placed image of a solid.
    pub fn placed(&self, map: &crate::geom::Map) -> Self {
        let mirrors = map.mirrors();
        let vertices = self
            .vertices()
            .iter()
            .map(|v| Vertex {
                p: map.point(v.p),
                tol: v.tol,
            })
            .collect();
        let edges = self
            .edges()
            .iter()
            .map(|e| Edge {
                curve: Arc::new(map.curve(&e.curve)),
                ..e.clone()
            })
            .collect();
        let faces = self
            .faces()
            .iter()
            .map(|f| {
                let (surface, image) = map.surface(&f.surface);
                Face {
                    surface: Arc::new(surface),
                    same: f.same == image,
                    loops: f
                        .loops
                        .iter()
                        .map(|row| {
                            if mirrors {
                                let mut out: Vec<Use> = row
                                    .iter()
                                    .rev()
                                    .map(|u| Use {
                                        edge: u.edge,
                                        forward: !u.forward,
                                    })
                                    .collect();
                                // Turn every loop over, as the surface is, and start it
                                // where it started before, so a face taken as written
                                // still reads so.
                                if out.len() > 1 {
                                    out.rotate_right(1);
                                }
                                out
                            } else {
                                row.clone()
                            }
                        })
                        .collect(),
                    ..f.clone()
                }
            })
            .collect();
        let mut out = Self::of(vertices, edges, faces);
        out.touches = self.touches.iter().map(|p| map.point(*p)).collect();
        out.unsure.clone_from(&self.unsure);
        out.sheet = self.sheet;
        out.name = self.name.clone();
        out
    }
}

/// The angle of a direction about a normal, from another direction.
pub(crate) fn turn(normal: V, from: V, to: V) -> f64 {
    libm::atan2(dot(cross(from, to), normal), dot(from, to))
}

pub(crate) fn tangential(d: V, n: V) -> V {
    let t = along(d, n, -dot(d, n));
    if norm(t) > 0.0 { t } else { d }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A flat face round four corners, each 1 loose, with a side of 1.5.
    fn loose() -> Solid {
        let corners = [
            [0.0, 0.0, 0.0],
            [10.0, 0.0, 0.0],
            [10.0, 1.5, 0.0],
            [0.0, 1.5, 0.0],
        ];
        let mut out = Solid::of(
            corners.map(|p| Vertex { p, tol: 1.0 }).to_vec(),
            Vec::new(),
            Vec::new(),
        );
        for i in 0..4 {
            let ends = [i, (i + 1) % 4];
            let [a, b] = ends.map(|v| corners[v]);
            out.edges_mut().push(Edge {
                curve: Arc::new(Curve::Line {
                    o: a,
                    d: unit(sub(b, a)).unwrap(),
                }),
                range: [0.0, dist(a, b)],
                ends,
                tol: 0.0,
            });
        }
        let row = (0..4).map(|edge| Use {
            edge,
            forward: true,
        });
        out.faces_mut().push(Face {
            surface: Arc::new(Surface::Plane(
                Frame::new(corners[0], [0.0, 0.0, 1.0], None).unwrap(),
            )),
            same: true,
            loops: vec![row.collect()],
            points: Vec::new(),
            origins: Vec::new(),
            tol: 0.0,
            moved: 0.0,
            body: 0,
        });
        out
    }

    #[test]
    fn a_body_keeps_its_own_short_edges_between_loose_corners() {
        let before = loose();
        let mut kept = before.clone();
        kept.join_corners(1e-6, &[&before]);
        assert_eq!(kept.faces()[0].loops[0].len(), 4);
        assert!(kept.vertices().iter().all(|v| v.tol <= 1.0));
        // The same edges are slivers where the operation made them.
        let mut made = before;
        made.join_corners(1e-6, &[]);
        assert_eq!(made.faces()[0].loops[0].len(), 2);
    }

    /// Its own edges stay also where they are shorter than corners are joined
    /// at, as the edges round a hole that all but closes are.
    #[test]
    fn a_body_keeps_its_own_edges_shorter_than_corners_are_joined_at() {
        let before = loose();
        let mut kept = before.clone();
        kept.join_corners(2.0, &[&before]);
        assert_eq!(kept.faces()[0].loops[0].len(), 4);
        let mut made = before;
        made.join_corners(2.0, &[]);
        assert_eq!(made.faces()[0].loops[0].len(), 2);
    }
}
