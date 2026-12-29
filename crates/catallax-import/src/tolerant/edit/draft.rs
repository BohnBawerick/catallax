//! Walls tilted about a neutral plane (RECIPE.md section 4.10).
//!
//! Where a chosen wall's surface crosses the neutral plane it stays. From each
//! point of that curve a line leaves at the draft angle to the pull, and the
//! lines are the wall's new surface: a plane for a plane, a cone for a round wall
//! about the pull, and a ruled surface for any other. All other faces stay on
//! their surfaces, carried on or cut back to where the tilted walls meet them.
//!
//! So the new boundary is known but for its edges and corners, and each of those
//! is where the same faces meet as before. A corner is followed from its old
//! place onto the new surfaces, and an edge is the curve that its two surfaces
//! share between its new corners, found as for a moved face ([super::push]).
//! Four or more faces that met in one point do not after a tilt: that corner parts
//! into corners of three, with new edges between them.
//!
//! The boundary made so closes always, but it may run through itself: a bevel
//! that the tilt has swallowed is there from its other side, and a wall may have
//! gone through a hole behind it. What it goes round once is the body (section
//! 4.10.1). Then its faces are cut along each other
//! ([super::boolean::arrange]) and a part stays where one side of it is one deep
//! and the other is not.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::FaceRef;

use super::boolean::{Known, Stay, arrange, finish, through, touching};
use super::gate::{self, Kept};
use super::geom::{
    Bounds, Curve, Frame, Patch, Surface, Uv, V, add, along, cross, dist, dot, mid, mul, norm, sub,
    unit,
};
use super::level::{self, FIT};
use super::push::{Hold, Old, Run, STEPS, anew, settle, share};
use super::roots::crossings;
use super::section::{Section, sections};
use super::sheet::{JOINT, shared, slide};
use super::solid::{Chords, Edge, Face, Read, Solid, Use, Vertex, rays, refuse};
use super::strip::spine;

/// Refusal code of a draft that has no result.
pub(super) const CODE: &str = "tolerant.draft";

/// The sine under which two faces go on into each other at an edge.
const SMOOTH: f64 = 2e-2;

fn at(p: V) -> String {
    format!("({:.2}, {:.2}, {:.2})", p[0], p[1], p[2])
}

fn stop(why: impl Into<String>) -> Refusal {
    refuse(CODE, why)
}

/// How walls are tilted: the way the part leaves its mould, the plane at which
/// they stay in place, by a point and its normal, and the angle in degrees. Above
/// zero the walls lean into the material on the side the pull goes to.
#[derive(Clone, Copy, Debug)]
pub struct Draft {
    /// The pull direction, of any length.
    pub pull: [f64; 3],
    /// A point of the neutral plane and its normal, of any length.
    pub neutral: [[f64; 3]; 2],
    /// The angle in degrees, within ninety either way.
    pub degrees: f64,
}

struct Law {
    pull: V,
    on: V,
    normal: V,
    sine: f64,
    cosine: f64,
}

/// A surface and whether the face's outward normal is its own.
type Side = (Arc<Surface>, bool);

impl Law {
    fn new(draft: &Draft) -> Result<Self, Refusal> {
        if draft.degrees.is_nan() || draft.degrees.abs() >= 90.0 {
            return Err(refuse(
                "draft.angle",
                "the draft angle must lie between -90 and 90 degrees",
            ));
        }
        let pull = unit(draft.pull)
            .ok_or_else(|| refuse("draft.zero-pull", "the pull direction has no length"))?;
        let normal = unit(draft.neutral[1]).ok_or_else(|| {
            refuse(
                "draft.zero-neutral-normal",
                "the neutral plane's normal has no length",
            )
        })?;
        let (sine, cosine) = libm::sincos(draft.degrees.to_radians());
        Ok(Self {
            pull,
            on: draft.neutral[0],
            normal,
            sine,
            cosine,
        })
    }

    fn height(&self, p: V) -> f64 {
        dot(sub(p, self.on), self.normal)
    }

    /// The line that a wall with an outward normal is made of at a point.
    fn line(&self, out: V, p: V) -> Result<V, Refusal> {
        let aside = along(out, self.pull, -dot(out, self.pull));
        let out = unit(aside).filter(|_| norm(aside) > 1e-7).ok_or_else(|| {
            refuse(
                "draft.parallel-face-normal",
                format!("a chosen face lies square to the pull near {}", at(p)),
            )
        })?;
        Ok(along(mul(self.pull, self.cosine), out, -self.sine))
    }

    /// The tilted surface of a face.
    fn surface(&self, read: &Read<'_>, face: usize, dec: &mut Decider) -> Result<Side, Refusal> {
        let own = &read.solid.faces[face].surface;
        let axis = match &**own {
            Surface::Plane(frame) => return self.flat(read, face, frame),
            Surface::Sphere { f, .. } => Some((f.o, self.pull)),
            other => other.axis(),
        };
        let level = norm(cross(self.normal, self.pull)) <= 1e-9;
        match axis {
            Some((o, z)) if level && norm(cross(z, self.pull)) <= 1e-7 => {
                self.round(read, face, (o, z), dec)
            }
            _ => self.ruled(read, face, dec),
        }
    }

    /// The new surfaces of the faces that some references name, but for those that
    /// stay where they are.
    fn sides(
        &self,
        solid: &Solid,
        faces: &[FaceRef],
        dec: &mut Decider,
    ) -> Result<BTreeMap<usize, Side>, Refusal> {
        let read = Read::new(solid, dec)?;
        let mut new = BTreeMap::new();
        for face in level::chosen(&read, faces)? {
            let side = self.surface(&read, face, dec)?;
            if !Arc::ptr_eq(&side.0, &solid.faces[face].surface) {
                new.insert(face, side);
            }
        }
        Ok(new)
    }

    fn missing(&self, read: &Read<'_>, face: usize) -> Refusal {
        let b = read.boxes[face];
        refuse(
            "draft.missing-neutral",
            format!(
                "the chosen face near {} does not come to the neutral plane, however far it is \
                 carried on",
                at(mid(b.low, b.high))
            ),
        )
    }

    fn flat(&self, read: &Read<'_>, face: usize, frame: &Frame) -> Result<Side, Refusal> {
        let f = &read.solid.faces[face];
        let b = read.boxes[face];
        let foot = f.surface.foot(mid(b.low, b.high), None);
        let p = f.surface.point(foot.uv);
        let out = if f.same { frame.z } else { mul(frame.z, -1.0) };
        let line = self.line(out, p)?;
        let Some(trace) =
            unit(cross(out, self.normal)).filter(|_| norm(cross(out, self.normal)) > 1e-9)
        else {
            if self.height(p).abs() > 1e-6 {
                return Err(self.missing(read, face));
            }
            if dot(out, line).abs() <= 1e-12 {
                return Ok((Arc::clone(&f.surface), f.same));
            }
            return Err(refuse(
                "draft.degenerate-neutral",
                format!(
                    "the chosen face near {} lies in the neutral plane, so nothing says where it \
                     turns",
                    at(p)
                ),
            ));
        };
        let square = cross(line, trace);
        let lean = dot(square, along(out, self.pull, -dot(out, self.pull)));
        if norm(square) <= 1e-9 || lean.abs() <= 1e-12 {
            return Err(refuse(
                "draft.degenerate-support",
                format!(
                    "the chosen face near {} meets the neutral plane along the pull itself",
                    at(p)
                ),
            ));
        }
        let new = mul(square, lean.signum() / norm(square));
        if norm(cross(new, out)) <= 1e-12 && dot(new, out) > 0.0 {
            return Ok((Arc::clone(&f.surface), f.same));
        }
        let across = along(self.normal, out, -dot(self.normal, out));
        let o = along(p, across, -self.height(p) / dot(across, self.normal));
        let frame = Frame::new(o, new, Some(trace)).ok_or_else(|| self.missing(read, face))?;
        Ok((Arc::new(Surface::Plane(frame)), true))
    }

    /// Points of a face: those of its edges and some inside.
    fn points(read: &Read<'_>, face: usize) -> Vec<V> {
        let uses = read.solid.faces[face].loops.iter().flatten();
        let mut all: Vec<V> = uses
            .flat_map(|u| read.chords[u.edge].p.iter().copied())
            .collect();
        all.extend(read.points_in(face));
        all
    }

    /// A wall that goes round the pull: the neutral curve is a circle, and the
    /// lines from it make a cone.
    fn round(
        &self,
        read: &Read<'_>,
        face: usize,
        (o, z): (V, V),
        dec: &mut Decider,
    ) -> Result<Side, Refusal> {
        let f = &read.solid.faces[face];
        let up = if dot(z, self.pull) > 0.0 {
            z
        } else {
            mul(z, -1.0)
        };
        let centre = along(o, up, -self.height(o) / dot(up, self.normal));
        let points = Self::points(read, face);
        let radii: Vec<f64> = match &*f.surface {
            Surface::Cylinder { r, .. } => vec![*r],
            Surface::Cone { f, r, slope } => {
                vec![r + slope * dot(sub(centre, f.o), f.z)]
            }
            _ => {
                let mut place = read.boxes[face];
                place.take(centre);
                let place = place.grown(0.5 * place.size() + 1.0);
                let plane = Frame::new(centre, up, None).ok_or_else(|| self.missing(read, face))?;
                let found = sections(&f.surface, &Surface::Plane(plane), &place, &[], dec)?;
                let radius = |s: Section| s.curve.radius();
                found.curves.into_iter().filter_map(radius).collect()
            }
        };
        // Of two circles, as a ring has, the one the face comes to.
        let off = |r: f64| {
            let gap = |p: &V| {
                let d = sub(*p, centre);
                let h = dot(d, up);
                (norm(along(d, up, -h)) - r).hypot(h)
            };
            points.iter().map(gap).fold(f64::INFINITY, f64::min)
        };
        let r = radii
            .into_iter()
            .filter(|r| *r > 1e-9)
            .min_by(|a, b| off(*a).total_cmp(&off(*b)))
            .ok_or_else(|| self.missing(read, face))?;
        let out = points.iter().find_map(|p| {
            let d = sub(*p, centre);
            let d = along(d, up, -dot(d, up));
            unit(d).filter(|_| norm(d) > 1e-9)
        });
        let out = out.ok_or_else(|| self.missing(read, face))?;
        let q = along(centre, out, r);
        let own = f.surface.foot(q, None).normal;
        let lean = dot(own, out) * if f.same { 1.0 } else { -1.0 };
        if lean.abs() <= 1e-7 {
            self.line(up, q)?;
        }
        let slope = -lean.signum() * self.sine / self.cosine;
        let frame = Frame::new(centre, up, Some(out)).ok_or_else(|| self.missing(read, face))?;
        let new = if slope.abs() <= 1e-15 {
            Surface::Cylinder { f: frame, r }
        } else {
            Surface::Cone { f: frame, r, slope }
        };
        let same = dot(new.foot(q, None).normal, out) * lean > 0.0;
        Ok((Arc::new(new), same))
    }

    /// The lines from a neutral curve of any kind.
    fn ruled(&self, read: &Read<'_>, face: usize, dec: &mut Decider) -> Result<Side, Refusal> {
        let f = &read.solid.faces[face];
        let size = read.bounds.size();
        let wide = f.surface.carried_on(0.1 * size);
        let wide = wide.map_or_else(|| Arc::clone(&f.surface), Arc::new);
        let middle = mid(read.bounds.low, read.bounds.high);
        let on = along(middle, self.normal, -self.height(middle));
        let mut place = read.bounds;
        place.take(on);
        let place = place.grown(0.1 * size + 1.0);
        let plane = Frame::new(on, self.normal, None).ok_or_else(|| self.missing(read, face))?;
        let found = sections(&wide, &Surface::Plane(plane), &place, &[], dec)?.curves;
        let points = Self::points(read, face);
        let nearest = found.into_iter().min_by(|a, b| {
            let off = |s: &Section| {
                let gap = |p: &V| dist(s.near(*p), *p);
                points
                    .iter()
                    .step_by(1 + points.len() / 64)
                    .map(gap)
                    .fold(f64::INFINITY, f64::min)
            };
            off(a).total_cmp(&off(b))
        });
        let trace = nearest.ok_or_else(|| self.missing(read, face))?;
        let [low, high] = trace.range;
        let stops: Vec<f64> = match &trace.curve {
            Curve::Spline(s) => s.breaks(trace.range),
            Curve::Line { .. } => vec![low, high],
            _ => (0..=8)
                .map(|k| low + (high - low) * f64::from(k) / 8.0)
                .collect(),
        };
        // Far enough along the lines to pass all of the body.
        let rises = |p: V| dot(p, self.pull);
        let body = read.bounds.corners().map(rises);
        let span = |all: &mut dyn Iterator<Item = f64>| {
            all.fold([f64::INFINITY, f64::NEG_INFINITY], |s, x| {
                [s[0].min(x), s[1].max(x)]
            })
        };
        let body = span(&mut body.into_iter());
        let own = span(
            &mut trace
                .curve
                .samples(trace.range)
                .into_iter()
                .map(|t| rises(trace.curve.point(t))),
        );
        let past = 0.05 * size;
        let rows = [
            (body[0] - own[1] - past).min(-past) / self.cosine,
            (body[1] - own[0] + past).max(past) / self.cosine,
        ];
        let out = |t: f64| {
            let n = wide.foot(trace.curve.point(t), None).normal;
            if f.same { n } else { mul(n, -1.0) }
        };
        for t in trace.curve.samples(trace.range) {
            self.line(out(t), trace.curve.point(t))?;
        }
        let of = |t: f64| -> Option<[f64; 6]> {
            let p = trace.curve.point(t);
            let line = self.line(out(t), p).ok()?;
            let [a, b] = rows.map(|s| along(p, line, s));
            Some([a[0], a[1], a[2], b[0], b[1], b[2]])
        };
        let rails = level::fit::<6>(&of, &stops, FIT, 14).ok_or_else(|| {
            stop(format!(
                "the chosen face near {} bends too sharply where it meets the neutral plane",
                at(trace.curve.point(0.5 * (low + high)))
            ))
        })?;
        let mut controls: Vec<Vec<V>> = rails
            .controls
            .iter()
            .map(|c| vec![[c[0], c[1], c[2]], [c[3], c[4], c[5]]])
            .collect();
        if trace.closed {
            let first = controls[0].clone();
            if let Some(last) = controls.last_mut() {
                *last = first;
            }
        }
        let [from, to] = rows;
        let new = Surface::Patch(Patch {
            degree: [rails.degree, 1],
            knots: [rails.knots, vec![from, from, to, to]],
            controls,
            weights: None,
            samples: Default::default(),
        });
        let t = 0.5 * (low + high);
        let normal = new.normal_at([t, 0.0]).unwrap_or([0.0; 3]);
        Ok((Arc::new(new), dot(normal, out(t)) > 0.0))
    }
}

/// The refusal of a wall that comes clear of a face that it was joined to.
fn left(p: V) -> Refusal {
    stop(format!(
        "the tilted wall leaves the face that it goes on into near {}; tilt that face too",
        at(p)
    ))
}

/// An end of an edge: the edge, and which end.
type Tip = (usize, usize);

/// A new edge between two corners that one corner has parted into.
struct Parting {
    faces: [usize; 2],
    ends: [usize; 2],
}

/// The faces round a corner in their order, with the edge end between each and
/// the next. A new edge has no old end.
struct Fan {
    faces: Vec<usize>,
    tips: Vec<Result<Tip, usize>>,
}

/// The body with some walls tilted, before it is known whether its boundary runs
/// through itself.
struct Tilted<'a> {
    read: &'a Read<'a>,
    new: BTreeMap<usize, Side>,
    /// The faces that stay, carried on past their borders.
    longer: RefCell<BTreeMap<usize, Arc<Surface>>>,
    /// How far any corner of a tilted wall is off its new surface.
    reach: f64,
}

/// The boundary with the walls tilted.
struct Cycle {
    solid: Solid,
    /// The faces that are not as they were.
    changed: BTreeSet<usize>,
    /// The edges that run the other way now.
    folded: Vec<usize>,
}

impl<'a> Tilted<'a> {
    fn new(read: &'a Read<'a>, new: BTreeMap<usize, Side>) -> Self {
        let mut reach = 0.0f64;
        for (face, (surface, _)) in &new {
            for u in read.solid.faces[*face].loops.iter().flatten() {
                for p in &read.chords[u.edge].p {
                    reach = reach.max(surface.foot(*p, None).signed.abs());
                }
            }
        }
        Self {
            read,
            new,
            longer: RefCell::default(),
            reach,
        }
    }

    fn surface(&self, face: usize) -> Arc<Surface> {
        if let Some((surface, _)) = self.new.get(&face) {
            return Arc::clone(surface);
        }
        let own = &self.read.solid.faces[face].surface;
        let mut all = self.longer.borrow_mut();
        if let Some(long) = all.get(&face) {
            return Arc::clone(long);
        }
        let by = (4.0 * self.reach).max(0.05 * self.read.bounds.size());
        let long = own.carried_on(by).map_or_else(|| Arc::clone(own), Arc::new);
        all.insert(face, Arc::clone(&long));
        long
    }

    /// The outward normal of a face in its new place.
    fn normal(&self, face: usize, p: V) -> V {
        let same = match self.new.get(&face) {
            Some((_, same)) => *same,
            None => self.read.solid.faces[face].same,
        };
        let n = self.surface(face).foot(p, None).normal;
        if same { n } else { mul(n, -1.0) }
    }

    fn far(&self) -> f64 {
        (200.0 * self.reach).max(self.read.bounds.size())
    }

    /// How far a corner may be off the faces that meet in it.
    fn give(&self, tol: f64) -> f64 {
        1e-6 + 2.0 * tol
    }

    /// Whether two faces go on into each other all along an edge.
    fn smooth(&self, edge: usize, a: usize, b: usize) -> bool {
        let e = &self.read.solid.edges[edge];
        let [low, high] = e.range;
        [0.1, 0.3, 0.5, 0.7, 0.9].iter().all(|s| {
            let p = e.curve.point(low + s * (high - low));
            let (n, m) = (self.read.normal(a, p), self.read.normal(b, p));
            norm(cross(n, m)) < SMOOTH && dot(n, m) > 0.0
        })
    }

    /// Where a tilted wall comes down on a face that it went on into without a
    /// crease, from a place on their edge: some way into that face, and not beside
    /// the edge, where the two surfaces lean the same way. "None" where the wall
    /// has left that face.
    fn onto(&self, edge: usize, t: f64, other: usize) -> Option<V> {
        let read = self.read;
        let e = &read.solid.edges[edge];
        let p = e.curve.point(t);
        let (wall, forward) = read.users[edge].iter().copied().find(|u| u.0 != other)?;
        let new = &self.new.get(&wall)?.0;
        let off = |q: V| new.foot(q, None).signed;
        let start = off(p);
        if start.abs() <= 1e-9 + e.tol.min(1e-6) {
            return Some(p);
        }
        let way = e.curve.tangent(t)?;
        let way = if forward { way } else { mul(way, -1.0) };
        let into = unit(cross(read.normal(other, p), mul(way, -1.0)))?;
        let surface = self.surface(other);
        let place = |s: f64| surface.point(surface.foot(along(p, into, s), None).uv);
        let (mut low, size) = (0.0, read.boxes[other].size().max(self.reach));
        for k in (0..24).rev() {
            let high = size * libm::exp2(-f64::from(k));
            if off(place(high)) * start > 0.0 {
                low = high;
                continue;
            }
            let mut high = high;
            for _ in 0..60 {
                let s = 0.5 * (low + high);
                if off(place(s)) * start > 0.0 {
                    low = s;
                } else {
                    high = s;
                }
            }
            return Some(place(0.5 * (low + high)));
        }
        None
    }

    /// A point followed from beside its old place onto the new surfaces of some
    /// faces, and how far it stays off them.
    fn followed(&self, start: V, faces: &[usize]) -> (V, f64) {
        let mut all: Vec<Arc<Surface>> = Vec::new();
        for face in faces {
            let surface = self.surface(*face);
            if !all.iter().any(|own| Arc::ptr_eq(own, &surface)) {
                all.push(surface);
            }
        }
        let rests: Vec<f64> = all.iter().map(|s| s.foot(start, None).signed).collect();
        let (mut p, mut off) = (start, f64::INFINITY);
        for k in 1..=STEPS {
            let left = 1.0 - share(k);
            let holds: Vec<Hold> = all
                .iter()
                .zip(&rests)
                .map(|(s, rest)| Hold::beside(s, left * rest))
                .collect();
            (p, off) = settle(p, &holds, self.far());
        }
        (p, off)
    }

    /// Where some faces meet round a corner, looked for from a place beside it, and
    /// how far that is off them.
    ///
    /// Where an edge between two faces that stay ends at the corner, the corner is
    /// on that edge's curve, and goes along it to the tilted wall: two rounded
    /// faces that go on into each other say little of where along them it is.
    /// Otherwise it is followed, and where that leads nowhere it is looked for on
    /// the curves that two of the faces share.
    ///
    /// A corner of a tilted wall and a face that it went on into is looked for from
    /// where the wall comes down on that face now. "None" where it does not.
    fn met(
        &self,
        v: usize,
        faces: &[usize],
        dec: &mut Decider,
    ) -> Result<Option<(V, f64)>, Refusal> {
        let old = self.read.solid.vertices[v];
        let mut best: Option<(V, f64)> = None;
        for start in self.beginnings(v, faces) {
            let Some(start) = start else {
                continue;
            };
            let found = self.met_from(v, start, faces, dec)?;
            let good = |off: f64| off <= self.give(old.tol);
            let better = best.is_none_or(|(p, off)| match (good(found.1), good(off)) {
                (true, true) => dist(found.0, old.p) < dist(p, old.p),
                (new, own) => new && !own || new == own && found.1 < off,
            });
            if better {
                best = Some(found);
            }
        }
        Ok(best)
    }

    fn met_from(
        &self,
        v: usize,
        start: V,
        faces: &[usize],
        dec: &mut Decider,
    ) -> Result<(V, f64), Refusal> {
        let solid = self.read.solid;
        let give = self.give(solid.vertices[v].tol);
        let all: Vec<Arc<Surface>> = faces.iter().map(|f| self.surface(*f)).collect();
        let off = |p: V| {
            let gaps = all.iter().map(|s| s.foot(p, None).signed.abs());
            gaps.fold(0.0, f64::max)
        };
        let stays = |f: &usize| faces.contains(f) && !self.new.contains_key(f);
        let walls = faces.iter().filter_map(|f| self.new.get(f));
        let walls: Vec<&Arc<Surface>> = walls.map(|side| &side.0).collect();
        for (edge, e) in solid.edges.iter().enumerate() {
            let Some(k) = e.ends.iter().position(|own| *own == v) else {
                continue;
            };
            let users = &self.read.users[edge];
            if users.len() != 2 || users[0].0 == users[1].0 || !users.iter().all(|u| stays(&u.0)) {
                continue;
            }
            for wall in &walls {
                let hold = |q: V| {
                    let foot = wall.foot(q, None);
                    (foot.signed, foot.normal)
                };
                let near = if dist(start, solid.vertices[v].p) > 0.0 {
                    e.curve.project(start, e.range[k])
                } else {
                    e.range[k]
                };
                let far = (20.0 * self.reach).max(1e-2);
                let Some(t) = slide(&e.curve, near, far, &hold) else {
                    continue;
                };
                let p = spine(&e.curve, t).0;
                let gap = off(p);
                if gap <= give {
                    return Ok((p, gap));
                }
            }
        }
        let followed = self.followed(start, faces);
        if followed.1 <= give {
            return Ok(followed);
        }
        let mut best = followed;
        let mut near = f64::INFINITY;
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate().skip(i + 1) {
                for s in self.curves(a, b, start, dec)? {
                    let mut places = vec![s.near(start)];
                    for (k, c) in all.iter().enumerate() {
                        if k == i || k == j {
                            continue;
                        }
                        let hits = crossings(&s.curve, s.range, c, give, dec)?;
                        places.extend(hits.iter().map(|hit| s.curve.point(hit.t)));
                    }
                    for p in places {
                        let gap = off(p);
                        if gap <= give && dist(p, start) < near {
                            near = dist(p, start);
                            best = (p, gap);
                        }
                    }
                }
            }
            if near.is_finite() {
                break;
            }
        }
        Ok(best)
    }

    /// The curves that two surfaces share round a place, as far from it as a corner
    /// may go.
    fn curves(
        &self,
        a: &Surface,
        b: &Surface,
        round: V,
        dec: &mut Decider,
    ) -> Result<Vec<Section>, Refusal> {
        let mut place = Bounds::EMPTY;
        place.take(round);
        let place = place.grown(8.0 * self.reach + 0.02 * self.read.bounds.size());
        Ok(sections(a, b, &place, &[], dec)?.curves)
    }

    /// Where the search for a corner of some faces starts: beside the old one, or
    /// where a tilted wall comes down on a face that it went on into, for each such
    /// face. "None" where it does not come down on one.
    fn beginnings(&self, v: usize, faces: &[usize]) -> Vec<Option<V>> {
        let read = self.read;
        let mut out = Vec::new();
        for (edge, e) in read.solid.edges.iter().enumerate() {
            let Some(k) = e.ends.iter().position(|own| *own == v) else {
                continue;
            };
            let [(a, _), (b, _)] = read.users[edge][..] else {
                continue;
            };
            if ![a, b].iter().all(|f| faces.contains(f))
                || self.new.contains_key(&a) == self.new.contains_key(&b)
                || !self.smooth(edge, a, b)
            {
                continue;
            }
            let stays = if self.new.contains_key(&a) { b } else { a };
            out.push(self.onto(edge, e.range[k], stays));
        }
        if out.is_empty() {
            out.push(Some(read.solid.vertices[v].p));
        }
        out
    }

    /// The faces round each corner of a vertex. A vertex at which the body touches
    /// itself has more than one row.
    fn fans(&self, v: usize) -> Vec<Fan> {
        let solid = self.read.solid;
        // By the edge end a face comes in by: the face, and the end it leaves by.
        let mut next: BTreeMap<(Tip, bool), (usize, Tip)> = BTreeMap::new();
        for (f, face) in solid.faces.iter().enumerate() {
            for row in &face.loops {
                for (k, u) in row.iter().enumerate() {
                    if solid.run(*u)[1] != v {
                        continue;
                    }
                    let w = row[(k + 1) % row.len()];
                    let come = (u.edge, usize::from(u.forward));
                    let go = (w.edge, usize::from(!w.forward));
                    next.insert((come, u.forward), (f, go));
                }
            }
        }
        let mut out = Vec::new();
        while let Some((&first, _)) = next.iter().next() {
            let mut fan = Fan {
                faces: Vec::new(),
                tips: Vec::new(),
            };
            let mut key = first;
            while let Some((face, go)) = next.remove(&key) {
                fan.faces.push(face);
                fan.tips.push(Ok(go));
                // The next face comes in by the end this one leaves by.
                key = (go, go.1 == 1);
            }
            out.push(fan);
        }
        out
    }

    /// The boundary with the same faces between new edges and corners.
    #[allow(clippy::too_many_lines)]
    fn cycle(&self, dec: &mut Decider) -> Result<Cycle, Refusal> {
        let read = self.read;
        let solid = read.solid;
        let mut out = Solid {
            vertices: solid.vertices.clone(),
            edges: solid.edges.clone(),
            faces: solid.faces.clone(),
            ..Solid::default()
        };
        let mut moved: BTreeSet<usize> = BTreeSet::new();
        for face in self.new.keys() {
            let f = &solid.faces[*face];
            moved.extend(
                f.loops
                    .iter()
                    .flatten()
                    .flat_map(|u| solid.edges[u.edge].ends),
            );
            for v in &f.points {
                let (surface, _) = &self.new[face];
                let Surface::Cone { f, r, slope } = &**surface else {
                    return Err(stop(format!(
                        "the tip of the chosen face at {} opens",
                        at(solid.vertices[*v].p)
                    )));
                };
                out.vertices[*v] = Vertex {
                    p: along(f.o, f.z, -r / slope),
                    tol: 0.0,
                };
            }
        }
        // The new corners, and which of them each edge ends at.
        let mut stands: BTreeMap<Tip, usize> = BTreeMap::new();
        let mut partings: BTreeMap<usize, Vec<Parting>> = BTreeMap::new();
        for &v in &moved {
            dec.charge_work(64)?;
            for (k, fan) in self.fans(v).into_iter().enumerate() {
                let own = if k == 0 { Some(v) } else { None };
                let mut parted = Vec::new();
                self.corner(v, fan, own, &mut out, &mut stands, &mut parted, dec)?;
                partings.entry(v).or_default().extend(parted);
            }
        }
        let mut changed: BTreeSet<usize> = self.new.keys().copied().collect();
        let mut folded = Vec::new();
        for (edge, e) in solid.edges.iter().enumerate() {
            let users = &read.users[edge];
            let ends = [0, 1].map(|k| stands.get(&(edge, k)).copied().unwrap_or(e.ends[k]));
            let tilts = users.iter().any(|(face, _)| self.new.contains_key(face));
            if users.is_empty()
                || !tilts
                    && !ends
                        .iter()
                        .zip(e.ends)
                        .any(|(v, old)| *v != old || moved.contains(v))
            {
                continue;
            }
            // TRACE "edge {edge} {:?} mid {} ends {} {} faces {:?}", e.ends, at(e.curve.point(e.middle())), at(out.vertices[ends[0]].p), at(out.vertices[ends[1]].p), users.iter().map(|u| u.0).collect::<Vec<_>>()
            dec.charge_work(16)?;
            changed.extend(users.iter().map(|u| u.0));
            let (run, turned) = self.edge(edge, ends.map(|v| out.vertices[v].p), dec)?;
            if turned {
                folded.push(edge);
            }
            lay(&mut out, edge, &run, ends);
            if run.from > run.to {
                for face in &mut out.faces {
                    for u in face.loops.iter_mut().flatten().filter(|u| u.edge == edge) {
                        u.forward = !u.forward;
                    }
                }
            }
        }
        self.join(&mut out, partings, dec)?;
        for (face, (surface, _)) in &self.new {
            let Surface::Cone { f, r, slope } = &**surface else {
                continue;
            };
            for u in out.faces[*face].loops.iter().flatten() {
                let e = &out.edges[u.edge];
                let mut points = e
                    .curve
                    .samples(e.range)
                    .into_iter()
                    .map(|t| e.curve.point(t));
                if let Some(p) = points.find(|p| r + slope * dot(sub(*p, f.o), f.z) <= 1e-9) {
                    return Err(stop(format!(
                        "the round wall closes to a tip before it comes to the face near {}",
                        at(p)
                    )));
                }
            }
        }
        for (face, f) in out.faces.iter_mut().enumerate() {
            if let Some((surface, same)) = self.new.get(&face) {
                f.surface = Arc::clone(surface);
                f.same = *same;
            }
        }
        // A face keeps its own surface where that goes as far as it does now.
        let longer = self.longer.borrow();
        for face in &changed {
            let Some(long) = longer.get(face) else {
                continue;
            };
            let own = &solid.faces[*face].surface;
            let past = out.faces[*face].loops.iter().flatten().any(|u| {
                let e = &out.edges[u.edge];
                let near = e.tol.max(1e-6);
                e.curve
                    .samples(e.range)
                    .into_iter()
                    .any(|t| own.foot(e.curve.point(t), None).signed.abs() > near)
            });
            if past {
                out.faces[*face].surface = Arc::clone(long);
            }
        }
        let fresh: BTreeSet<usize> = changed
            .iter()
            .flat_map(|face| out.faces[*face].loops.iter().flatten().map(|u| u.edge))
            .collect();
        let widest = out.measure(&|edge| fresh.contains(&edge), dec)?;
        if widest > JOINT + 4.0 * solid.tolerance() {
            return Err(stop(format!(
                "the faces beside a tilted wall miss it by {widest:.1e} mm"
            )));
        }
        Ok(Cycle {
            solid: out,
            changed,
            folded,
        })
    }

    /// Places the corner of some faces. Where all of them do not meet in one point
    /// any more, two neighbours of one face meet beside it, and a new edge between
    /// those two parts the corner.
    #[allow(clippy::too_many_arguments)]
    fn corner(
        &self,
        v: usize,
        mut fan: Fan,
        mut own: Option<usize>,
        out: &mut Solid,
        stands: &mut BTreeMap<Tip, usize>,
        partings: &mut Vec<Parting>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let old = self.read.solid.vertices[v];
        let give = self.give(old.tol);
        let mut vertex = |p: V, out: &mut Solid| match own.take() {
            Some(v) => {
                out.vertices[v] = Vertex { p, tol: 0.0 };
                v
            }
            None => {
                out.vertices.push(Vertex { p, tol: 0.0 });
                out.vertices.len() - 1
            }
        };
        let mut stand = |tip: Result<Tip, usize>, at: usize, partings: &mut Vec<Parting>| match tip
        {
            Ok(tip) => {
                stands.insert(tip, at);
            }
            Err(k) => partings[k].ends[1] = at,
        };
        loop {
            let met = self.met(v, &fan.faces, dec)?;
            // TRACE "corner {v} {} -> {:?} faces {:?}", at(old.p), met, fan.faces
            let (p, off) = met.unwrap_or((old.p, f64::INFINITY));
            let n = fan.faces.len();
            if off <= give || n <= 3 {
                if off > give {
                    // The curves that two of them share were gone along, and none
                    // comes to the third.
                    return Err(left(old.p));
                }
                let new = vertex(p, out);
                for tip in fan.tips {
                    stand(tip, new, partings);
                }
                return Ok(());
            }
            // A corner of four parts in two ways. The boundary of a face with the new
            // edge must not cross itself there.
            let mut ear: Option<((usize, f64), usize, V)> = None;
            for i in 0..n {
                let [a, b, c] = [(i + n - 1) % n, i, (i + 1) % n].map(|k| fan.faces[k]);
                if a == c {
                    continue;
                }
                let Some((p, off)) = self.met(v, &[a, b, c], dec)? else {
                    continue;
                };
                let lean = norm(cross(self.normal(a, p), self.normal(c, p)));
                if off > give || lean <= SMOOTH {
                    continue;
                }
                let mut crossings = 0;
                if n == 4 {
                    let left = fan.faces[(i + 2) % n];
                    let Some((q, off)) = self.met(v, &[c, left, a], dec)? else {
                        continue;
                    };
                    if off > give {
                        continue;
                    }
                    let tip = |k: usize| fan.tips[(i + k) % n].ok();
                    // Into each of the two faces, and out of it.
                    let ways = [
                        (a, (tip(n - 2), q), (tip(n - 1), p)),
                        (c, (tip(0), p), (tip(1), q)),
                    ];
                    crossings = ways
                        .into_iter()
                        .filter(|(face, come, go)| self.crossed_at(*face, *come, *go))
                        .count();
                }
                let rank = (crossings, dist(p, old.p));
                let better =
                    ear.is_none_or(|(own, ..)| rank.0 < own.0 || rank.0 == own.0 && rank.1 < own.1);
                if better {
                    ear = Some((rank, i, p));
                }
            }
            let Some((_, i, p)) = ear else {
                return Err(stop(format!(
                    "the faces round the corner {} do not meet again, two and two ({off:.1e} mm \
                     apart)",
                    at(old.p)
                )));
            };
            let new = vertex(p, out);
            let before = (i + n - 1) % n;
            stand(fan.tips[before], new, partings);
            stand(fan.tips[i], new, partings);
            partings.push(Parting {
                faces: [fan.faces[before], fan.faces[(i + 1) % n]],
                ends: [new, new],
            });
            fan.tips[before] = Err(partings.len() - 1);
            fan.faces.remove(i);
            let _ = fan.tips.remove(i);
        }
    }

    /// Whether the boundary of a face crosses itself where it comes in by one edge
    /// to a corner and goes out by another edge from a second one: whether the two
    /// edges cross on their way.
    fn crossed_at(
        &self,
        face: usize,
        (come, q): (Option<Tip>, V),
        (go, p): (Option<Tip>, V),
    ) -> bool {
        let away = |tip: Option<Tip>| {
            let (edge, end) = tip?;
            let e = &self.read.solid.edges[edge];
            let way = e.curve.tangent(e.range[end])?;
            Some(if end == 0 { way } else { mul(way, -1.0) })
        };
        let (Some(u), Some(w)) = (away(come), away(go)) else {
            return false;
        };
        let n = self.normal(face, p);
        let turn = dot(cross(u, w), n);
        if turn.abs() < 1e-6 {
            return false;
        }
        let by = sub(p, q);
        let s = dot(cross(by, w), n) / turn;
        let t = dot(cross(by, u), n) / turn;
        s > 1e-9 && t > 1e-9
    }

    /// Puts the new edges between the corners that one corner has parted into, and
    /// takes the boundaries that passed it along them.
    fn join(
        &self,
        out: &mut Solid,
        partings: BTreeMap<usize, Vec<Parting>>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        // By face: the new edges it has, each with its corners.
        let mut own: BTreeMap<usize, Vec<(usize, [usize; 2])>> = BTreeMap::new();
        for parting in partings.into_values().flatten() {
            let Parting { faces, ends } = parting;
            let points = ends.map(|v| out.vertices[v].p);
            let start = mid(points[0], points[1]);
            let (near, _) = self.followed(start, &faces);
            let surfaces = faces.map(|f| self.surface(f));
            let line = Curve::Line {
                o: points[0],
                d: unit(sub(points[1], points[0])).unwrap_or(self.read.normal(faces[0], start)),
            };
            let old = Old {
                run: Run {
                    curve: Arc::new(line),
                    from: 0.0,
                    to: dist(points[0], points[1]),
                },
                tol: 0.0,
                closed: false,
            };
            let run = if old.run.to <= 1e-6 {
                old.run
            } else {
                let [a, b] = &surfaces;
                anew(a, b, &old, points, near, [self.reach, 1e-6], dec)?.ok_or_else(|| {
                    stop(format!(
                        "the faces round the corner {} do not meet again",
                        at(start)
                    ))
                })?
            };
            let edge = out.edges.len();
            out.edges.push(Edge {
                curve: Arc::clone(&run.curve),
                range: [0.0, 1.0],
                ends,
                tol: 0.0,
            });
            lay(out, edge, &run, ends);
            for face in faces {
                own.entry(face).or_default().push((edge, ends));
            }
        }
        for (face, edges) in own {
            let rows = std::mem::take(&mut out.faces[face].loops);
            let rows = rows.into_iter().map(|row| {
                let mut next = Vec::with_capacity(row.len() + 1);
                for (k, u) in row.iter().enumerate() {
                    next.push(*u);
                    let (from, to) = (out.run(*u)[1], out.run(row[(k + 1) % row.len()])[0]);
                    next.extend(path(out, &edges, from, to));
                }
                next
            });
            out.faces[face].loops = rows.collect();
        }
        Ok(())
    }

    /// The new place of an edge between its new corners, and whether it runs the
    /// other way now.
    fn edge(&self, edge: usize, ends: [V; 2], dec: &mut Decider) -> Result<(Run, bool), Refusal> {
        let read = self.read;
        let e = &read.solid.edges[edge];
        let old = Old {
            run: Run::of(e, true),
            tol: e.tol,
            closed: e.ends[0] == e.ends[1],
        };
        let middle = e.curve.point(e.middle());
        let way = e.curve.tangent(e.middle()).unwrap_or([0.0; 3]);
        let (a, b) = match read.users[edge][..] {
            [(a, _), (b, _)] => (a, b),
            _ => {
                return Err(stop(format!(
                    "the edge near {} has no two faces",
                    at(middle)
                )));
            }
        };
        let tilts = [a, b].map(|f| self.new.contains_key(&f));
        let smooth = self.smooth(edge, a, b);
        if tilts == [false, false]
            && let Some(run) = along_itself(e, ends, smooth)
        {
            let turned = (run.to - run.from) <= 0.0;
            return Ok((run, turned));
        }
        let missed = || {
            stop(format!(
                "the tilted wall does not meet the face next to it near {}",
                at(middle)
            ))
        };
        let turned = |run: &Run, p: V| {
            if old.closed {
                return false;
            }
            let now = run.curve.tangent(0.5 * (run.from + run.to));
            let now = mul(now.unwrap_or([0.0; 3]), (run.to - run.from).signum());
            let before = dot(cross(read.normal(a, middle), read.normal(b, middle)), way);
            if before.abs() < SMOOTH {
                return dot(now, way) <= 0.0;
            }
            dot(cross(self.normal(a, p), self.normal(b, p)), now) * before <= 0.0
        };
        if smooth && tilts == [true, true] {
            // Two tilted walls that go on into each other still do, along the line
            // that both have from one point of the neutral plane.
            let run = self.shared_line(&old, [a, b], ends)?;
            let turned = turned(&run, middle);
            return Ok((run, turned));
        }
        let start = if smooth && tilts != [false, false] {
            let stays = if tilts[0] { b } else { a };
            self.onto(edge, e.middle(), stays).ok_or_else(missed)?
        } else {
            middle
        };
        let surfaces = [a, b].map(|f| self.surface(f));
        let (mut near, off) = self.followed(start, &[a, b]);
        if off > self.give(e.tol) {
            let found = self.curves(&surfaces[0], &surfaces[1], start, dec)?;
            let places = found.iter().map(|s| s.near(start));
            near = places
                .min_by(|p, q| dist(*p, start).total_cmp(&dist(*q, start)))
                .ok_or_else(missed)?;
        }
        if !old.closed && dist(ends[0], ends[1]) <= 1e-6 {
            // Its two corners are one, so nothing of it is left.
            let line = Curve::Line { o: ends[0], d: way };
            let run = Run {
                curve: Arc::new(line),
                from: 0.0,
                to: dist(ends[0], ends[1]),
            };
            return Ok((run, true));
        }
        // The middle of an edge whose corners went as far as it is long is no place
        // on the way between them.
        let starts = [old.run.from, old.run.to].map(|t| e.curve.point(t));
        let far = dist(starts[0], ends[0]).max(dist(starts[1], ends[1]));
        let near = if old.closed || far <= 0.5 * e.curve.length(e.range) {
            near
        } else {
            self.followed(mid(ends[0], ends[1]), &[a, b]).0
        };
        let limits = [2.0 * self.reach, JOINT + 4.0 * e.tol];
        let [s, w] = &surfaces;
        let mut run = anew(s, w, &old, ends, near, limits, dec)?;
        if run.is_none() && !old.closed {
            let found = shared(s, w, ends, near, dec)?;
            run = found.map(|(curve, range, turned)| Run {
                curve: Arc::new(curve),
                from: range[usize::from(turned)],
                to: range[usize::from(!turned)],
            });
        }
        let run = run.ok_or_else(missed)?;
        let turned = turned(&run, near);
        Ok((run, turned))
    }

    fn shared_line(&self, old: &Old, faces: [usize; 2], ends: [V; 2]) -> Result<Run, Refusal> {
        let long = dist(ends[0], ends[1]);
        if let (Curve::Line { .. }, Some(d)) = (&*old.run.curve, unit(sub(ends[1], ends[0]))) {
            return Ok(Run {
                curve: Arc::new(Curve::Line { o: ends[0], d }),
                from: 0.0,
                to: long,
            });
        }
        let [from, to] = [old.run.from, old.run.to];
        let starts = [from, to].map(|t| old.run.curve.point(t));
        let of = |t: f64| {
            // The corners say how the ends go, along the walls too.
            let s = (t - from) / (to - from);
            let by = add(
                mul(sub(ends[0], starts[0]), 1.0 - s),
                mul(sub(ends[1], starts[1]), s),
            );
            let (p, _) = self.followed(add(old.run.curve.point(t), by), &faces);
            Some(p)
        };
        let stops: Vec<f64> = match &*old.run.curve {
            Curve::Spline(s) => s.breaks([from, to]),
            _ => (0..=4)
                .map(|k| from + (to - from) * f64::from(k) / 4.0)
                .collect(),
        };
        let curve = level::fit::<3>(&of, &stops, FIT, 14).ok_or_else(|| {
            stop(format!(
                "the edge between two chosen faces near {} could not be followed",
                at(starts[0])
            ))
        })?;
        Ok(Run {
            curve: Arc::new(Curve::Spline(curve)),
            from,
            to,
        })
    }
}

/// An edge on its own curve between other ends, where those are on it. Past the
/// end of a spline it goes on straight: between two faces that go on into each
/// other nothing says more of where it is.
fn along_itself(e: &Edge, ends: [V; 2], smooth: bool) -> Option<Run> {
    let mut at = e.range;
    for (k, p) in ends.into_iter().enumerate() {
        let t = e.curve.project(p, e.range[k]);
        let t = match e.curve.period() {
            Some(turn) => t + ((e.range[k] - t) / turn).round() * turn,
            None => t,
        };
        let past = matches!(*e.curve, Curve::Spline(_)) && !(e.range[0]..=e.range[1]).contains(&t);
        let (t, give) = if smooth && matches!(*e.curve, Curve::Spline(_)) {
            let (q, d) = spine(&e.curve, t);
            (t + dot(sub(p, q), d) / dot(d, d).max(1e-300), JOINT)
        } else if past {
            return None;
        } else {
            (t, 1e-6 + 2.0 * e.tol)
        };
        if dist(spine(&e.curve, t).0, p) > give {
            return None;
        }
        at[k] = t;
    }
    Some(Run {
        curve: Arc::clone(&e.curve),
        from: at[0],
        to: at[1],
    })
}

/// Stores a run as an edge, whose range ascends.
fn lay(out: &mut Solid, edge: usize, run: &Run, ends: [usize; 2]) {
    let forward = run.from <= run.to;
    let range = [run.from.min(run.to), run.from.max(run.to)];
    let curve = match &*run.curve {
        Curve::Spline(s) if range[0] < s.domain()[0] || range[1] > s.domain()[1] => {
            Arc::new(Curve::Spline(s.carried_to(range)))
        }
        _ => Arc::clone(&run.curve),
    };
    out.edges[edge] = Edge {
        curve,
        range,
        ends: if forward { ends } else { [ends[1], ends[0]] },
        tol: 0.0,
    };
}

/// The way between two corners along some edges.
fn path(out: &Solid, edges: &[(usize, [usize; 2])], from: usize, to: usize) -> Vec<Use> {
    let mut ways: Vec<(usize, Vec<Use>)> = vec![(from, Vec::new())];
    let mut seen = BTreeSet::from([from]);
    while !ways.is_empty() {
        let mut next = Vec::new();
        for (v, way) in ways {
            if v == to {
                return way;
            }
            for (edge, [a, b]) in edges {
                let w = if *a == v {
                    *b
                } else if *b == v {
                    *a
                } else {
                    continue;
                };
                if seen.insert(w) {
                    let mut way = way.clone();
                    way.push(Use {
                        edge: *edge,
                        forward: out.edges[*edge].ends[0] == v,
                    });
                    next.push((w, way));
                }
            }
        }
        ways = next;
    }
    Vec::new()
}

/// Where a boundary runs through itself.
struct Breaks {
    /// The faces that are cut there or turned over.
    faces: BTreeSet<usize>,
    /// Those that go through each other, the first the lower.
    pairs: BTreeSet<(usize, usize)>,
}

/// Finds where the tilted boundary runs through itself. Two faces that did so in
/// the body as it was given are left as they are: no tilt made them.
fn breaks(
    cycle: &Cycle,
    [before, read]: [&Read<'_>; 2],
    dec: &mut Decider,
) -> Result<Breaks, Refusal> {
    let mut out = Breaks {
        faces: BTreeSet::new(),
        pairs: BTreeSet::new(),
    };
    for edge in &cycle.folded {
        out.faces.extend(read.users[*edge].iter().map(|u| u.0));
    }
    let pair = |out: &mut Breaks, a: usize, b: usize| {
        if a != b {
            out.faces.extend([a, b]);
            out.pairs.insert((a.min(b), a.max(b)));
        }
    };
    for &a in &cycle.changed {
        for b in 0..read.solid.faces.len() {
            if b == a
                || b < a && cycle.changed.contains(&b)
                || !read.boxes[a].meets(&read.boxes[b])
                || goes_on(read, a, b)
            {
                continue;
            }
            if through(read, [a, b], &read.boxes[a], dec)?.is_some()
                && through(before, [a, b], &before.boxes[a], dec)?.is_none()
            {
                pair(&mut out, a, b);
            }
        }
        // Where two edges of a face cross, the faces beyond them do too.
        for [e, g] in crossed(read, a) {
            out.faces.insert(a);
            let beyond = |edge: usize| {
                let mut users = read.users[edge].iter().map(|u| u.0);
                users.find(|f| *f != a)
            };
            if let (Some(b), Some(c)) = (beyond(e), beyond(g)) {
                pair(&mut out, b, c);
            }
        }
    }
    Ok(out)
}

/// Whether two faces go on into each other along an edge. Beside it they do not go
/// through each other, however near they stay.
fn goes_on(read: &Read<'_>, a: usize, b: usize) -> bool {
    let mut uses = read.solid.faces[a].loops.iter().flatten();
    uses.any(|u| {
        let e = &read.solid.edges[u.edge];
        let p = e.curve.point(e.middle());
        read.users[u.edge].iter().any(|user| user.0 == b)
            && norm(cross(read.normal(a, p), read.normal(b, p))) < SMOOTH
    })
}

/// The edges of a face that cross each other away from their corners.
fn crossed(read: &Read<'_>, face: usize) -> Vec<[usize; 2]> {
    let Some(plan) = Plan::of(read, face) else {
        return Vec::new();
    };
    let edges: Vec<usize> = read.solid.faces[face]
        .loops
        .iter()
        .flatten()
        .map(|u| u.edge)
        .collect();
    let side = |a: Uv, b: Uv, p: Uv| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    let mut out = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        for &g in &edges[i + 1..] {
            let [c, d] = [e, g].map(|edge| &read.chords[edge]);
            if e == g || !c.bounds.meets(&d.bounds) {
                continue;
            }
            let ends = read.solid.edges[e].ends;
            let common = ends.iter().filter(|v| read.solid.edges[g].ends.contains(v));
            let common: Vec<V> = common.map(|v| read.solid.vertices[*v].p).collect();
            let near = 1e-5 + 4.0 * (c.sag + d.sag);
            let crosses = c.p.windows(2).any(|s| {
                let a = plan.flat(s[0], plan.seed);
                let b = plan.flat(s[1], a);
                d.p.windows(2).any(|w| {
                    let p = plan.flat(w[0], a);
                    let q = plan.flat(w[1], p);
                    side(a, b, p) * side(a, b, q) < 0.0
                        && side(p, q, a) * side(p, q, b) < 0.0
                        && !common.iter().any(|v| {
                            let own = [s[0], s[1], w[0], w[1]];
                            own.iter().any(|x| dist(*x, *v) <= near)
                        })
                })
            });
            if crosses {
                out.push([e, g]);
            }
        }
    }
    out
}

/// A face's surface laid flat: a plane as it is, any other by its parameters, each
/// in the length it has at the middle of the face.
struct Plan {
    surface: Arc<Surface>,
    /// Whether the face looks the way of the surface's own normal.
    same: bool,
    scale: Uv,
    /// How far the first goes in one turn.
    turn: Option<f64>,
    /// A place of the face, for the turn to count from.
    seed: Uv,
}

impl Plan {
    /// "None" where a parameter has no length, as at a tip.
    fn of(read: &Read<'_>, face: usize) -> Option<Self> {
        let f = &read.solid.faces[face];
        let u = f.loops.first()?.first()?;
        let e = &read.solid.edges[u.edge];
        let uv = f.surface.foot(e.curve.point(e.middle()), None).uv;
        let (_, du, dv) = f.surface.at(uv);
        let scale = [norm(du), norm(dv)];
        let turn = f.surface.periods()[0].map(|turn| turn * scale[0]);
        scale.iter().all(|s| *s > 1e-6).then(|| Self {
            surface: Arc::clone(&f.surface),
            same: f.same,
            scale,
            turn,
            seed: [uv[0] * scale[0], uv[1] * scale[1]],
        })
    }

    /// The place of a point, on the turn that is nearest another place.
    fn flat(&self, p: V, near: Uv) -> Uv {
        let seed = [near[0] / self.scale[0], near[1] / self.scale[1]];
        let uv = self.surface.foot(p, Some(seed)).uv;
        [uv[0] * self.scale[0], uv[1] * self.scale[1]]
    }

    /// The way the face looks at a point of it.
    fn normal(&self, p: V) -> V {
        let n = self.surface.foot(p, None).normal;
        if self.same { n } else { mul(n, -1.0) }
    }
}

/// How often each place of a face's surface is in the face, by its outline alone:
/// an outline that crosses itself has places it goes round the other way.
struct Outline {
    plan: Plan,
    /// The chords of the boundaries, and how near to each nothing is told.
    chords: Vec<([Uv; 2], f64)>,
    /// The least and the greatest of each parameter.
    span: [Uv; 2],
}

impl Outline {
    fn of(read: &Read<'_>, face: usize) -> Option<Self> {
        let plan = Plan::of(read, face)?;
        let mut chords = Vec::new();
        let mut span = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
        for row in &read.solid.faces[face].loops {
            let mut last = plan.seed;
            for u in row {
                let e = &read.solid.edges[u.edge];
                let straight = matches!(*plan.surface, Surface::Plane(_))
                    && matches!(*e.curve, Curve::Line { .. });
                let (mut points, sag) = if straight {
                    (e.range.map(|t| e.curve.point(t)).to_vec(), 0.0)
                } else {
                    let fine = Chords::of(e, 1e-4);
                    (fine.p, 2.0 * fine.sag)
                };
                if !u.forward {
                    points.reverse();
                }
                let near = 1e-6 + e.tol + sag;
                let mut from = plan.flat(points[0], last);
                for p in &points[1..] {
                    let to = plan.flat(*p, from);
                    chords.push(([from, to], near));
                    for i in 0..2 {
                        span[0][i] = span[0][i].min(from[i].min(to[i]));
                        span[1][i] = span[1][i].max(from[i].max(to[i]));
                    }
                    from = to;
                }
                last = from;
            }
        }
        // A face all the way round has its boundaries on any turn.
        if let Some(turn) = plan.turn
            && span[1][0] - span[0][0] > 0.9 * turn
        {
            let middle = 0.5 * (span[0][0] + span[1][0]);
            span[0][0] = middle - 0.5 * turn;
            span[1][0] = middle + 0.5 * turn;
        }
        Some(Self { plan, chords, span })
    }

    fn whole_turn(&self) -> bool {
        let long = self.span[1][0] - self.span[0][0];
        self.plan
            .turn
            .is_some_and(|turn| long >= turn * (1.0 - 1e-9))
    }

    /// How often the outline goes round a point of the surface, anticlockwise seen
    /// from outside. "None" beside the outline.
    ///
    /// Counted along the second parameter, up from the point: a boundary passed
    /// that runs back along the first one has the point on its left. So two rims
    /// that go all the way round have what is between them.
    fn round(&self, p: V) -> Option<i32> {
        let l = self.plan.flat(p, self.plan.seed);
        let mut count = 0;
        for ([a, b], near) in &self.chords {
            let turns = match self.plan.turn {
                Some(turn) => {
                    let first = ((a[0].min(b[0]) - near - l[0]) / turn).ceil();
                    let last = ((a[0].max(b[0]) + near - l[0]) / turn).floor();
                    (first as i32..=last as i32)
                        .map(|k| f64::from(k) * turn)
                        .collect()
                }
                None => vec![0.0],
            };
            for turn in turns {
                let q = [l[0] + turn, l[1]];
                let (d, e) = ([b[0] - a[0], b[1] - a[1]], [q[0] - a[0], q[1] - a[1]]);
                let long = d[0] * d[0] + d[1] * d[1];
                let s = if long > 0.0 {
                    ((e[0] * d[0] + e[1] * d[1]) / long).clamp(0.0, 1.0)
                } else {
                    0.0
                };
                if (e[0] - s * d[0]).hypot(e[1] - s * d[1]) <= *near {
                    return None;
                }
                let left = d[0] * e[1] - d[1] * e[0] > 0.0;
                if a[0] > q[0] && b[0] <= q[0] && left {
                    count += 1;
                } else if a[0] <= q[0] && b[0] > q[0] && !left {
                    count -= 1;
                }
            }
        }
        Some(if self.plan.same { count } else { -count })
    }

    /// Where a line goes through the face's surface near its outline: how far
    /// along, how often the outline goes round the place, and whether the line
    /// leaves the material there. "None" where it grazes one or passes beside the
    /// outline.
    fn passes(
        &self,
        [o, way]: [V; 2],
        far: f64,
        dec: &mut Decider,
    ) -> Result<Option<Vec<(f64, i32, bool)>>, Refusal> {
        let line = Curve::Line { o, d: way };
        let mut out = Vec::new();
        for hit in crossings(&line, [-far, far], &self.plan.surface, 1e-9, dec)? {
            let p = line.point(hit.t);
            let lean = dot(self.plan.normal(p), way);
            let Some(round) = self.round(p) else {
                return Ok(None);
            };
            if round == 0 {
                continue;
            }
            if lean.abs() < 1e-3 {
                return Ok(None);
            }
            out.push((hit.t, round, lean > 0.0));
        }
        Ok(Some(out))
    }

    /// The part of the surface that holds the outline, with some room: its corners
    /// and edges go to a solid, and its boundaries are returned. "None" where a
    /// side of it is a point.
    fn sheet(&self, room: f64, out: &mut Solid) -> Option<Vec<Vec<Use>>> {
        let Plan {
            surface,
            same,
            scale,
            ..
        } = &self.plan;
        let limits = match &**surface {
            Surface::Patch(patch) => patch.domain(),
            Surface::Revolution { range, .. } => [[f64::NEG_INFINITY, f64::INFINITY], *range],
            Surface::Sphere { .. } => [[f64::NEG_INFINITY, f64::INFINITY], [-1.5, 1.5]],
            _ => [[f64::NEG_INFINITY, f64::INFINITY]; 2],
        };
        let whole = self.whole_turn();
        let [low, high] = [0, 1].map(|k| -> Uv {
            std::array::from_fn(|i| {
                let room = match (i, k) {
                    (0, _) if whole => 0.0,
                    (_, 0) => -room,
                    _ => room,
                };
                ((self.span[k][i] + room) / scale[i]).clamp(limits[i][0], limits[i][1])
            })
        });
        let mut edge = |out: &mut Solid, curve: Curve, range: Uv, ends: [usize; 2]| {
            out.edges.push(Edge {
                curve: Arc::new(curve),
                range,
                ends,
                tol: 0.0,
            });
            out.edges.len() - 1
        };
        let mut vertex = |out: &mut Solid, uv: Uv| {
            let p = surface.point(uv);
            out.vertices.push(Vertex { p, tol: 1e-9 });
            out.vertices.len() - 1
        };
        let along = [low[1], high[1]].map(|v| surface.iso(0, v));
        let [Some(below), Some(above)] = along else {
            return None;
        };
        let forward = |edge: usize, forward: bool| Use { edge, forward };
        let mut rows = if whole {
            let [a, b] = [low[1], high[1]].map(|v| vertex(out, [low[0], v]));
            let below = edge(out, below, [low[0], high[0]], [a, a]);
            let above = edge(out, above, [low[0], high[0]], [b, b]);
            vec![vec![forward(below, true)], vec![forward(above, false)]]
        } else {
            let sides = [low[0], high[0]].map(|u| surface.iso(1, u));
            let [Some(left), Some(right)] = sides else {
                return None;
            };
            let [a, b, c, d] =
                [low, [high[0], low[1]], high, [low[0], high[1]]].map(|uv| vertex(out, uv));
            let below = edge(out, below, [low[0], high[0]], [a, b]);
            let right = edge(out, right, [low[1], high[1]], [b, c]);
            let above = edge(out, above, [low[0], high[0]], [d, c]);
            let left = edge(out, left, [low[1], high[1]], [a, d]);
            vec![vec![
                forward(below, true),
                forward(right, true),
                forward(above, false),
                forward(left, false),
            ]]
        };
        if !same {
            for row in &mut rows {
                row.reverse();
                for u in row {
                    u.forward = !u.forward;
                }
            }
        }
        Some(rows)
    }
}

/// What a boundary has on both sides of a place on one of its faces.
struct Sides {
    /// How deep it is on the inner side and on the outer.
    deep: [i32; 2],
    /// Whether the way in from the place ends at a part of a face that the tilt
    /// has turned over, such as a wall past the tip that it closes with others at.
    /// What such parts go round has its material on their outer side, so it is none.
    turned: bool,
}

/// Directions to read both sides of a place along.
fn ways() -> impl Iterator<Item = V> {
    let own: Vec<V> = rays().collect();
    let more: Vec<V> = (0..own.len())
        .flat_map(|i| {
            let next = own[(i + 2) % own.len()];
            let own = own[i];
            [0.61, -1.37].map(move |s| along(own, next, s))
        })
        .filter_map(unit)
        .collect();
    own.into_iter().chain(more)
}

/// Reads both sides of a place on a face along a line. "None" where no line tells.
fn sides(
    read: &Read<'_>,
    sheets: &BTreeMap<usize, Outline>,
    face: usize,
    p: V,
    dec: &mut Decider,
) -> Result<Option<Sides>, Refusal> {
    let near = 1e-5;
    let far = 2.0 * read.bounds.size() + 1.0;
    let mut told: Option<Sides> = None;
    let mut asked = 0;
    'ways: for way in ways() {
        // Every line is asked for a part that is turned over, as only some of them
        // come to one, but no more than this many that tell.
        if asked == 7 {
            break;
        }
        let tame = (0..read.solid.faces.len()).filter(|f| !sheets.contains_key(f));
        let Some(passes) = read.passes_of(tame, p, way, f64::NEG_INFINITY, dec)? else {
            continue;
        };
        // How far along, the face, how often it is there, and whether the line
        // leaves the material there.
        let mut all: Vec<(f64, usize, i32, bool)> = passes
            .iter()
            .map(|pass| (pass.t, pass.face, 1, pass.lean > 0.0))
            .collect();
        for (f, outline) in sheets {
            let Some(passes) = outline.passes([p, way], far, dec)? else {
                continue 'ways;
            };
            all.extend(
                passes
                    .into_iter()
                    .map(|(t, round, leaves)| (t, *f, round, leaves)),
            );
        }
        let here: Vec<_> = all.iter().filter(|pass| pass.0.abs() <= near).collect();
        let [&(_, own, _, leaves)] = here[..] else {
            continue;
        };
        if own != face {
            continue;
        }
        let deep = |from: f64| -> i32 {
            let after = all.iter().filter(|q| q.0 > from);
            after.map(|q| if q.3 { q.2 } else { -q.2 }).sum()
        };
        let (before, after) = (deep(-near), deep(near));
        let deep = if leaves {
            [before, after]
        } else {
            [after, before]
        };
        // The next face on the inner side.
        let inward = if leaves { -1.0 } else { 1.0 };
        let next = all
            .iter()
            .filter(|q| q.0 * inward > near)
            .min_by(|a, b| a.0.abs().total_cmp(&b.0.abs()));
        let turned = next.is_some_and(|q| q.2 < 0);
        asked += 1;
        match &mut told {
            Some(told) => told.turned |= turned,
            None => told = Some(Sides { deep, turned }),
        }
        if turned {
            break;
        }
    }
    Ok(told)
}

/// What a boundary that runs through itself goes round once.
///
/// A tilt may leave a face with an outline that crosses itself: the side of a box
/// whose bevel is swallowed. So a face that is cut or turned over is cut out of its
/// surface by all that meets it there, and its outline only says how often each
/// part is in it.
fn once_round(read: &Read<'_>, breaks: &Breaks, dec: &mut Decider) -> Result<Solid, Refusal> {
    let whole = read.solid;
    let mut sheets = whole.clone();
    let mut outlines: BTreeMap<usize, Outline> = BTreeMap::new();
    for &face in &breaks.faces {
        let Some(outline) = Outline::of(read, face) else {
            continue;
        };
        let room = 0.05 + 1e-2 * read.boxes[face].size();
        if let Some(rows) = outline.sheet(room, &mut sheets) {
            sheets.faces[face].loops = rows;
            sheets.faces[face].points.clear();
            outlines.insert(face, outline);
        }
    }
    // An edge between a sheet and a face that is none lies in the sheet. Two sheets
    // cross in the edge between them, but for two that go on into each other: they
    // share no curve that a search would find.
    let mut laid = Vec::new();
    let mut linked: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut beside: BTreeMap<(usize, usize), Known> = BTreeMap::new();
    let corners = |face: usize| -> BTreeSet<usize> {
        let uses = whole.faces[face].loops.iter().flatten();
        uses.flat_map(|u| whole.edges[u.edge].ends).collect()
    };
    for &a in &breaks.faces {
        let own = corners(a);
        for b in (0..whole.faces.len()).filter(|b| *b != a) {
            let pair = (a.min(b), a.max(b));
            if beside.contains_key(&pair) {
                continue;
            }
            let both: Vec<V> = corners(b)
                .intersection(&own)
                .map(|v| whole.vertices[*v].p)
                .collect();
            if both.is_empty() {
                continue;
            }
            let edges = whole.faces[a].loops.iter().flatten().map(|u| u.edge);
            let edges = edges.filter(|edge| read.users[*edge].iter().any(|u| u.0 == b));
            let edges: Vec<usize> = edges.collect();
            if !edges.is_empty() {
                linked.insert(pair);
            }
            let sheet = [a, b].map(|f| outlines.contains_key(&f));
            if sheet == [true, true] && !goes_on(read, a, b)
                || edges.is_empty() && sheet != [false, false]
            {
                continue;
            }
            for sheet in [a, b].into_iter().filter(|f| outlines.contains_key(f)) {
                laid.extend(edges.iter().map(|edge| (*edge, sheet)));
            }
            let known = Known {
                edges,
                corners: both,
                open: None,
            };
            beside.insert(pair, known);
        }
    }
    // The others only share a corner, or nothing.
    let apart = |a: usize, b: usize| {
        let pair = (a.min(b), a.max(b));
        !breaks.pairs.contains(&pair)
            && !linked.contains(&pair)
            && !(breaks.faces.contains(&a) && breaks.faces.contains(&b))
    };
    let mut keep = |face: usize, inside: &[V], dec: &mut Decider| -> Result<Stay, Refusal> {
        for p in inside.iter().take(12) {
            // A part of a sheet that its outline goes round as often as not is no
            // part of the face.
            match outlines.get(&face).map(|outline| outline.round(*p)) {
                Some(None) => continue,
                Some(Some(0)) => return Ok(Stay::Gone),
                _ => {}
            }
            if let Some(Sides { deep, turned }) = sides(read, &outlines, face, *p, dec)? {
                let stays = deep[0] >= 1 && deep[1] <= 0 && !turned;
                // TRACE "part of {face} at {} deep {deep:?} turned {turned}", at(*p)
                return Ok(if stays { Stay::Kept } else { Stay::Gone });
            }
        }
        Err(refuse(
            "tolerant.side",
            format!(
                "nothing tells whether a part of the body stays near {}",
                at(inside[0])
            ),
        ))
    };
    let made = arrange(&sheets, &apart, &beside, &laid, &[], &mut keep, dec)?;
    made.map(|made| made.solid).ok_or_else(|| {
        refuse(
            "draft.reversed-solid",
            "the tilted walls close over the body and nothing is left of it",
        )
    })
}

/// The lumps of a drafted body that stay: those the neutral plane goes through or
/// that stand on it, or those that hold one of some points (section 4.10.1).
fn kept(solid: Solid, law: &Law, keep: Option<&[V]>, dec: &mut Decider) -> Result<Solid, Refusal> {
    let shells = solid.shells();
    let lumps = super::write::lumps(&solid, &shells, dec)?;
    let mut out = Solid::default();
    let mut told = vec![false; keep.map_or(0, <[V]>::len)];
    let mut whole = true;
    for (outer, voids) in lumps {
        let faces = std::iter::once(outer)
            .chain(voids)
            .flat_map(|shell| shells[shell].iter().copied());
        let mut lump = Solid {
            vertices: solid.vertices.clone(),
            edges: solid.edges.clone(),
            faces: faces.map(|f| solid.faces[f].clone()).collect(),
            ..Solid::default()
        };
        lump.compact();
        let read = Read::new(&lump, dec)?;
        let stays = match keep {
            Some(points) => {
                let mut any = false;
                for (p, told) in points.iter().zip(&mut told) {
                    if read.bounds.holds(*p) && read.contains(*p, dec)? {
                        any = true;
                        *told = true;
                    }
                }
                any
            }
            None => {
                let mut span = [0.0f64; 2];
                for face in 0..lump.faces.len() {
                    for p in Law::points(&read, face) {
                        let h = law.height(p);
                        span = [span[0].min(h), span[1].max(h)];
                    }
                }
                let level = |frame: &Frame| {
                    norm(cross(frame.z, law.normal)) <= 1e-9 && law.height(frame.o).abs() <= 1e-6
                };
                span[0] < -1e-6 && span[1] > 1e-6
                    || lump
                        .faces
                        .iter()
                        .any(|f| f.surface.plane_frame().is_some_and(level))
            }
        };
        drop(read);
        whole &= stays;
        if stays {
            out.append(&lump);
        }
    }
    if let Some(k) = told.iter().position(|told| !told) {
        return Err(refuse(
            "draft.invalid-keep-region",
            format!("point {} to keep is not inside the drafted body", k + 1),
        ));
    }
    if whole {
        return Ok(solid);
    }
    if out.faces.is_empty() {
        return Err(refuse(
            "tolerant.empty",
            "no part of the drafted body comes to the neutral plane, so nothing is left; name \
             the part to keep",
        ));
    }
    Ok(out)
}

/// The body with no seam on the chosen faces and on those they touch. A seam bounds
/// nothing, and would have to be moved with them. The other faces keep theirs, so
/// that they are written as they were.
fn opened(given: &Solid, faces: &[FaceRef], dec: &mut Decider) -> Result<Solid, Refusal> {
    let mut out = given.clone();
    let corners = |face: usize| -> BTreeSet<usize> {
        let f = &given.faces[face];
        let uses = f.loops.iter().flatten();
        let ends = uses.flat_map(|u| given.edges[u.edge].ends);
        ends.chain(f.points.iter().copied()).collect()
    };
    let chosen = level::chosen(&Read::new(given, dec)?, faces)?;
    let near: BTreeSet<usize> = chosen.iter().flat_map(|f| corners(*f)).collect();
    let open = level::unseamed(given);
    for (face, open) in open.faces.into_iter().enumerate() {
        if !corners(face).is_disjoint(&near) {
            out.faces[face] = open;
        }
    }
    Ok(out)
}

/// The flat caps that round walls close over before they come to them, and the body
/// with a tip in place of each. The rim that such a cap ends a wall with would be
/// past the tip, where the wall's surface goes on as another cone.
fn tips(solid: &Solid, new: &BTreeMap<usize, Side>) -> (Vec<Face>, Solid) {
    let mut out = solid.clone();
    let mut gone = BTreeSet::new();
    for (face, (surface, _)) in new {
        let Surface::Cone { f, r, slope } = &**surface else {
            continue;
        };
        let radius = |p: V| r + slope * dot(sub(p, f.o), f.z);
        let rows = &solid.faces[*face].loops;
        for (k, row) in rows.iter().enumerate() {
            let edges = || row.iter().map(|u| u.edge);
            let past = edges().all(|edge| {
                let e = &solid.edges[edge];
                let at = [e.range[0], e.middle(), e.range[1]];
                at.iter().all(|t| radius(e.curve.point(*t)) <= 1e-9)
            });
            let cap = (0..solid.faces.len()).find(|g| {
                let other = &solid.faces[*g];
                let [own] = &other.loops[..] else {
                    return false;
                };
                g != face
                    && other.surface.plane_frame().is_some()
                    && own.len() == row.len()
                    && own.iter().all(|u| edges().any(|edge| edge == u.edge))
            });
            let (true, Some(cap), Some(first)) = (past, cap, row.first()) else {
                continue;
            };
            gone.insert(cap);
            out.faces[*face].points.push(solid.run(*first)[0]);
            // Taken out below, when no later boundary is counted any more.
            out.faces[*face].loops[k].clear();
        }
        out.faces[*face].loops.retain(|row| !row.is_empty());
    }
    let caps = gone.iter().map(|cap| solid.faces[*cap].clone()).collect();
    let mut k = 0;
    out.faces.retain(|_| {
        k += 1;
        !gone.contains(&(k - 1))
    });
    (caps, out)
}

/// Tilts the faces that some references name.
pub(super) fn draft(
    source: &Solid,
    faces: &[FaceRef],
    draft: &Draft,
    keep: Option<&[V]>,
    dec: &mut Decider,
) -> Result<(Solid, Kept), Refusal> {
    let law = Law::new(draft)?;
    let mut given = source.clone();
    level::joined(&mut given);
    let whole = opened(&given, faces, dec)?;
    let mut own = whole.clone();
    let mut new = law.sides(&own, faces, dec)?;
    let (gone, tipped) = tips(&own, &new);
    if !gone.is_empty() {
        own = tipped;
        new = law.sides(&own, faces, dec)?;
    }
    let read = Read::new(&own, dec)?;
    if new.is_empty() {
        let same = kept(source.clone(), &law, keep, dec)?;
        let judged = gate::written(&same, dec)?;
        return Ok((same, judged));
    }
    let tilted = Tilted::new(&read, new);
    let cycle = tilted.cycle(dec)?;
    let after = Read::new(&cycle.solid, dec)?;
    // Nothing differs but beside a chosen face, between its old place and its new.
    let beside: Vec<_> = tilted
        .new
        .iter()
        .map(|(face, (surface, _))| {
            let mut room = read.boxes[*face];
            room.join(&after.boxes[*face]);
            let room = room.grown(2.0 * tilted.reach + JOINT);
            (&own.faces[*face].surface, surface, room)
        })
        .collect();
    // TRACE "folded {:?}", cycle.folded.iter().map(|e| (*e, at(cycle.solid.edges[*e].curve.point(cycle.solid.edges[*e].middle())), read.users[*e].iter().map(|u| u.0).collect::<Vec<_>>())).collect::<Vec<_>>()
    // What is written of the body as it was, so that only the tilt tells the two
    // apart.
    let mut before = whole.clone();
    if finish(&mut before, dec).is_err() {
        before = whole.clone();
    }
    let within = |x: V| {
        // A cap that a round wall has closed over is gone.
        gone.iter()
            .any(|cap| cap.surface.foot(x, None).signed.abs() <= JOINT)
            || beside.iter().any(|(old, new, room)| {
                let [a, b] = [old, new].map(|s| s.foot(x, None).signed.abs());
                room.holds(x) && a.max(b) <= dist_of(old, new, x) + JOINT
            })
    };
    let done = |mut made: Solid, dec: &mut Decider| {
        if let Some((_, x)) = super::wedge::differs(&before, &made, &within, dec)? {
            return Err(stop(format!(
                "the body would change away from the tilted walls, near {}",
                at(x)
            )));
        }
        made = kept(made, &law, keep, dec)?;
        let near = source.touches.iter().map(|p| vec![*p]).collect();
        touching(&mut made, near, dec)?;
        let judged = gate::written(&made, dec)?;
        Ok((made, judged))
    };
    let breaks = breaks(&cycle, [&read, &after], dec)?;
    // TRACE "breaks {:?} {:?}", breaks.faces, breaks.pairs
    let made = if breaks.faces.is_empty() {
        let mut made = cycle.solid.clone();
        finish(&mut made, dec)?;
        made
    } else {
        once_round(&after, &breaks, dec)?
    };
    done(made, dec)
}

/// How far the new place of a wall is from its old one at a point's foot.
fn dist_of(old: &Surface, new: &Surface, x: V) -> f64 {
    let p = old.point(old.foot(x, None).uv);
    let q = new.point(new.foot(x, None).uv);
    dist(p, q)
}
