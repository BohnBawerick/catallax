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
//! share between its new corners, found as for a moved face ([crate::face::push]).
//! Four or more faces that met in one point do not after a tilt: that corner parts
//! into corners of three, with new edges between them.
//!
//! The boundary made so closes always, but it may run through itself: a bevel
//! that the tilt has swallowed is there from its other side, and a wall may have
//! gone through a hole behind it. What it goes round once is the body (section
//! 4.10.1). Then its faces are cut along each other
//! ([crate::cut::boolean::arrange]) and a part stays where one side of it is one deep
//! and the other is not.

pub(crate) mod check;

use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use crate::close::{DRAFT_SMOOTH, HOLLOW_FIT, ROUND_JOINT};
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::FaceRef;

use crate::cut::boolean::{Known, Stay, arrange, finish, through, touching};
use crate::draft::check::{Wall, missed};
use crate::face::push::{Hold, Old, Run, STEPS, anew, settle, share};
use crate::geom::{
    Bounds, Curve, Frame, Patch, Surface, Uv, V, add, along, cross, dist, dot, mid, mul, norm, sub,
    unit,
};
use crate::hollow::level;
use crate::meet::roots::crossings;
use crate::meet::section::{Section, sections};
use crate::round::sheet::{shared, slide, unite};
use crate::round::strip::spine;
use crate::solid::{Chords, Edge, Read, Solid, Use, Vertex, rays, refuse};

/// Refusal code of a draft that has no result.
pub(crate) const CODE: &str = "tolerant.draft";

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
        let own = &read.solid.faces()[face].surface;
        let axis = match &**own {
            Surface::Plane(frame) => return self.flat(read, face, frame),
            Surface::Sphere { f, .. } => Some((f.o, self.pull)),
            other => other.axis(),
        };
        let level = norm(cross(self.normal, self.pull)) <= 1e-9;
        // Every line of the wall leans the same way from the pull, and starts on the curve
        // in the neutral plane. Where a cylinder leans from the pull by a small angle, as
        // one whose file has few digits, that curve is a circle but for the square of the
        // angle, and the lines make a cone about the pull.
        let lean = match &**own {
            Surface::Cylinder { r, .. } => (1e-7 / r.max(1.0)).sqrt(),
            _ => 1e-7,
        };
        match axis {
            Some((o, z)) if level && norm(cross(z, self.pull)) <= lean => {
                self.round(read, face, (o, z), dec)
            }
            _ => self.ruled(read, face, dec),
        }
    }

    /// The new surfaces of some faces, but for those that stay where they are.
    fn sides(
        &self,
        solid: &Solid,
        chosen: &BTreeSet<usize>,
        dec: &mut Decider,
    ) -> Result<BTreeMap<usize, Side>, Refusal> {
        let read = Read::new(solid, dec)?;
        let mut new = BTreeMap::new();
        for face in chosen {
            let side = self.surface(&read, *face, dec)?;
            if !Arc::ptr_eq(&side.0, &solid.faces()[*face].surface) {
                new.insert(*face, side);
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
        let f = &read.solid.faces()[face];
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
        let uses = read.solid.faces()[face].loops.iter().flatten();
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
        let f = &read.solid.faces()[face];
        let centre = along(o, z, -self.height(o) / dot(z, self.normal));
        let up = self.pull;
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
        let f = &read.solid.faces()[face];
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
        let rails = level::fit::<6>(&of, &stops, HOLLOW_FIT, 14).ok_or_else(|| {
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

/// Whether a new curve goes round as the closed edge did that it replaces.
fn goes_round(e: &Edge, run: &Run) -> bool {
    let turn = e.range[1] - e.range[0];
    let mut last = e.range[0];
    let mut sum = 0.0;
    for k in 0..=64 {
        let p = run
            .curve
            .point(run.from + (run.to - run.from) * f64::from(k) / 64.0);
        let t = e.curve.project(p, last);
        if k > 0 {
            sum += (t - last + 0.5 * turn).rem_euclid(turn) - 0.5 * turn;
        }
        last = t;
    }
    sum.abs() > 0.5 * turn
}

/// The refusal of a wall that comes clear of a face that it was joined to.
fn left(p: V) -> Refusal {
    stop(format!(
        "the tilted wall leaves the face that it goes on into near {}; tilt that face too",
        at(p)
    ))
}

/// What a search found. One that came to no answer found nothing, and one that ran
/// out of work or time is no answer at all.
fn found<T>(result: Result<T, Refusal>) -> Result<Option<T>, Refusal> {
    match result {
        Ok(found) => Ok(Some(found)),
        Err(why) if why.undecided().is_some() => Err(why),
        Err(_) => Ok(None),
    }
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
    /// Whether faces beside a passed one were brought together.
    met: Cell<bool>,
}

/// The boundary with the walls tilted.
struct Cycle {
    solid: Solid,
    /// The faces that are not as they were.
    changed: BTreeSet<usize>,
    /// The faces beside an edge that runs the other way now.
    folded: BTreeSet<usize>,
    /// The face of the body that each face is.
    of: Vec<usize>,
}

impl<'a> Tilted<'a> {
    fn new(read: &'a Read<'a>, new: BTreeMap<usize, Side>) -> Self {
        let mut reach = 0.0f64;
        for (face, (surface, _)) in &new {
            for u in read.solid.faces()[*face].loops.iter().flatten() {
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
            met: Cell::new(false),
        }
    }

    fn surface(&self, face: usize) -> Arc<Surface> {
        if let Some((surface, _)) = self.new.get(&face) {
            return Arc::clone(surface);
        }
        let own = &self.read.solid.faces()[face].surface;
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
            None => self.read.solid.faces()[face].same,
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
        let e = &self.read.solid.edges()[edge];
        let [low, high] = e.range;
        [0.1, 0.3, 0.5, 0.7, 0.9].iter().all(|s| {
            let p = e.curve.point(low + s * (high - low));
            let (n, m) = (self.read.normal(a, p), self.read.normal(b, p));
            norm(cross(n, m)) < DRAFT_SMOOTH && dot(n, m) > 0.0
        })
    }

    /// Where a tilted wall comes down on a face that it went on into without a
    /// crease, from a place on their edge: some way into that face, and not beside
    /// the edge, where the two surfaces lean the same way. "None" where the wall
    /// has left that face.
    fn onto(&self, edge: usize, t: f64, other: usize) -> Option<V> {
        let read = self.read;
        let e = &read.solid.edges()[edge];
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
        let old = self.read.solid.vertices()[v];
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
        let give = self.give(solid.vertices()[v].tol);
        let all: Vec<Arc<Surface>> = faces.iter().map(|f| self.surface(*f)).collect();
        let off = |p: V| {
            let gaps = all.iter().map(|s| s.foot(p, None).signed.abs());
            gaps.fold(0.0, f64::max)
        };
        // The edges that end here between two of the faces, both of which stay.
        let stays = |f: usize| faces.contains(&f) && !self.new.contains_key(&f);
        let held = (0..solid.edges().len()).filter(|edge| {
            solid.edges()[*edge].ends.contains(&v)
                && matches!(self.read.users[*edge][..],
                    [(a, _), (b, _)] if a != b && stays(a) && stays(b))
        });
        let held: Vec<usize> = held.collect();
        let old = solid.vertices()[v].p;
        let mut best: Option<(f64, V)> = None;
        for edge in &held {
            for wall in faces.iter().filter_map(|f| self.new.get(f)) {
                for p in self.on_edge(&solid.edges()[*edge], &wall.0, start, dec)? {
                    let far = dist(p, start).min(dist(p, old));
                    // The edge itself may be a little off its faces.
                    let own = give + 2.0 * solid.edges()[*edge].tol;
                    if off(p) <= own && best.is_none_or(|best| far < best.0) {
                        best = Some((far, p));
                    }
                }
            }
        }
        if let Some((_, p)) = best {
            return Ok((p, off(p).min(give)));
        }
        let (p, gap) = self.common(start, faces, give, dec)?;
        // Two faces that go on into each other are as good as one surface beside
        // their edge, and do not say that a point is on it.
        let beside = held.iter().any(|edge| {
            let e = &solid.edges()[*edge];
            let [(a, _), (b, _)] = self.read.users[*edge][..] else {
                return false;
            };
            let t = e.curve.project(p, e.middle());
            let (q, d) = spine(&e.curve, t);
            let on = t + dot(sub(p, q), d) / dot(d, d).max(1e-300);
            // Past the end of a spline little is known of where it goes on.
            let past = (e.range[0] - on).max(on - e.range[1]).max(0.0) * norm(d);
            let room = ROUND_JOINT + give + 0.3 * past;
            self.smooth(*edge, a, b) && dist(spine(&e.curve, on).0, p) > room
        });
        Ok((p, if beside { f64::INFINITY } else { gap }))
    }

    /// Where the curve of an edge comes to a surface: all along the edge, and beside
    /// a place past its end.
    fn on_edge(
        &self,
        e: &Edge,
        surface: &Surface,
        start: V,
        dec: &mut Decider,
    ) -> Result<Vec<V>, Refusal> {
        let hits = found(crossings(&e.curve, e.range, surface, 1e-9, dec))?;
        let hits = hits.into_iter().flatten();
        let mut out: Vec<V> = hits.map(|hit| e.curve.point(hit.t)).collect();
        let hold = |q: V| {
            let foot = surface.foot(q, None);
            (foot.signed, foot.normal)
        };
        let near = e.curve.project(start, e.middle());
        let far = (20.0 * self.reach).max(1e-2);
        out.extend(slide(&e.curve, near, far, &hold).map(|t| spine(&e.curve, t).0));
        Ok(out)
    }

    /// The point beside a place at which an edge between two of some faces that both
    /// stay comes to the others, on the edge's own curve.
    fn on_edges(&self, start: V, faces: &[usize], dec: &mut Decider) -> Result<Option<V>, Refusal> {
        let solid = self.read.solid;
        let all: Vec<Arc<Surface>> = faces.iter().map(|f| self.surface(*f)).collect();
        let mut best: Option<(f64, V)> = None;
        for (edge, e) in solid.edges().iter().enumerate() {
            let [(a, _), (b, _)] = self.read.users[edge][..] else {
                continue;
            };
            let stays = |f: usize| faces.contains(&f) && !self.new.contains_key(&f);
            if a == b || !stays(a) || !stays(b) {
                continue;
            }
            for (_, surface) in faces.iter().zip(&all).filter(|(f, _)| **f != a && **f != b) {
                for p in self.on_edge(e, surface, start, dec)? {
                    let mut gaps = all.iter().map(|s| s.foot(p, None).signed.abs());
                    if gaps.all(|gap| gap <= self.give(e.tol))
                        && best.is_none_or(|best| dist(p, start) < best.0)
                    {
                        best = Some((dist(p, start), p));
                    }
                }
            }
        }
        Ok(best.map(|best| best.1))
    }

    /// Whether two of some faces that stay where they are were of one smooth
    /// surface: one goes into the other over smooth edges by way of these faces.
    fn flows(&self, from: usize, to: usize, faces: &[usize]) -> bool {
        if self.new.contains_key(&from) || self.new.contains_key(&to) {
            return false;
        }
        let mut reached = vec![from];
        let mut next = 0;
        while let Some(&face) = reached.get(next) {
            next += 1;
            for (edge, users) in self.read.users.iter().enumerate() {
                let [(a, _), (b, _)] = users[..] else {
                    continue;
                };
                let other = if a == face { b } else { a };
                if (a == face || b == face)
                    && faces.contains(&other)
                    && !reached.contains(&other)
                    && self.smooth(edge, a, b)
                {
                    reached.push(other);
                }
            }
        }
        reached.contains(&to)
    }

    /// A point that some faces have in common, looked for from a place beside it,
    /// and how far that is off them.
    fn common(
        &self,
        start: V,
        faces: &[usize],
        give: f64,
        dec: &mut Decider,
    ) -> Result<(V, f64), Refusal> {
        let all: Vec<Arc<Surface>> = faces.iter().map(|f| self.surface(*f)).collect();
        let off = |p: V| {
            let gaps = all.iter().map(|s| s.foot(p, None).signed.abs());
            gaps.fold(0.0, f64::max)
        };
        let followed = self.followed(start, faces);
        if followed.1 <= give {
            return Ok(followed);
        }
        let mut best = followed;
        let mut near = f64::INFINITY;
        for (i, a) in all.iter().enumerate() {
            for (j, b) in all.iter().enumerate().skip(i + 1) {
                // Two spline faces that stay and go smoothly into each other share the
                // edges and corners between them and nothing that a search can tell
                // from those: it halves all over their contact and does not end.
                let spline = matches!(**a, Surface::Patch(_)) && matches!(**b, Surface::Patch(_));
                if spline && self.flows(faces[i], faces[j], faces) {
                    continue;
                }
                for s in found(self.curves(a, b, start, dec))?.unwrap_or_default() {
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
        for (edge, e) in read.solid.edges().iter().enumerate() {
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
            out.push(Some(read.solid.vertices()[v].p));
        }
        out
    }

    /// The faces round each corner of a vertex. A vertex at which the body touches
    /// itself has more than one row.
    fn fans(&self, v: usize) -> Vec<Fan> {
        let solid = self.read.solid;
        // By the edge end a face comes in by: the face, and the end it leaves by.
        let mut next: BTreeMap<(Tip, bool), (usize, Tip)> = BTreeMap::new();
        for (f, face) in solid.faces().iter().enumerate() {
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
    fn cycle(&self, meet: bool, dec: &mut Decider) -> Result<Cycle, Refusal> {
        let read = self.read;
        let solid = read.solid;
        let mut out = Solid::of(
            solid.vertices().to_vec(),
            solid.edges().to_vec(),
            solid.faces().to_vec(),
        );
        let mut moved: BTreeSet<usize> = BTreeSet::new();
        for face in self.new.keys() {
            let f = &solid.faces()[*face];
            moved.extend(
                f.loops
                    .iter()
                    .flatten()
                    .flat_map(|u| solid.edges()[u.edge].ends),
            );
            for v in &f.points {
                let (surface, _) = &self.new[face];
                let Surface::Cone { f, r, slope } = &**surface else {
                    return Err(stop(format!(
                        "the tip of the chosen face at {} opens",
                        at(solid.vertices()[*v].p)
                    )));
                };
                out.vertices_mut()[*v] = Vertex {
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
        let mut folded = BTreeSet::new();
        let mut turned_over = BTreeSet::new();
        for (edge, e) in solid.edges().iter().enumerate() {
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
            dec.charge_work(16)?;
            changed.extend(users.iter().map(|u| u.0));
            let (run, turned) = self.edge(edge, ends.map(|v| out.vertices()[v].p), dec)?;
            if turned {
                folded.insert(edge);
            }
            if relay(&mut out, edge, &run, ends) {
                turned_over.insert(edge);
            }
        }
        self.join(&mut out, partings, dec)?;
        let mut events = Events {
            of: self,
            now: State {
                out,
                folded,
                turned_over,
                fresh: BTreeSet::new(),
                touched: BTreeSet::new(),
                gone: BTreeSet::new(),
            },
        };
        if meet {
            events.run(dec)?;
            self.met
                .set(!events.now.touched.is_empty() || !events.now.gone.is_empty());
        }
        let State {
            mut out,
            folded,
            touched,
            gone,
            ..
        } = events.now;
        for (face, f) in out.faces().iter().enumerate() {
            if f.loops.iter().flatten().any(|u| touched.contains(&u.edge)) {
                changed.insert(face);
            }
        }
        for (face, (surface, _)) in &self.new {
            // Where the lines of a wall come together it closes, and past there it is
            // turned over.
            let past = |p: V| match &**surface {
                Surface::Cone { f, r, slope } => r + slope * dot(sub(p, f.o), f.z) <= 1e-9,
                Surface::Patch(_) => {
                    let [u, v] = surface.foot(p, None).uv;
                    let [here, start] = [v, 0.0].map(|v| surface.normal_at([u, v]));
                    here.zip(start).is_none_or(|(a, b)| dot(a, b) <= 0.0)
                }
                _ => false,
            };
            if matches!(**surface, Surface::Plane(_)) {
                continue;
            }
            for u in out.faces()[*face].loops.iter().flatten() {
                let e = &out.edges()[u.edge];
                let mut points = e
                    .curve
                    .samples(e.range)
                    .into_iter()
                    .map(|t| e.curve.point(t));
                if let Some(p) = points.find(|p| past(*p)) {
                    return Err(stop(format!(
                        "the round wall closes to a tip before it comes to the face near {}",
                        at(p)
                    )));
                }
            }
        }
        for (face, f) in out.faces_mut().iter_mut().enumerate() {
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
            if goes_past(&out, *face, &solid.faces()[*face].surface) {
                out.faces_mut()[*face].surface = Arc::clone(long);
            }
        }
        let fresh: BTreeSet<usize> = changed
            .iter()
            .flat_map(|face| out.faces()[*face].loops.iter().flatten().map(|u| u.edge))
            .collect();
        let widest = out.measure(&|edge| fresh.contains(&edge), dec)?;
        if widest > ROUND_JOINT + 4.0 * solid.tolerance() {
            return Err(stop(format!(
                "the faces beside a tilted wall miss it by {widest:.1e} mm"
            )));
        }
        without_short(&mut out);
        let of: Vec<usize> = (0..out.faces().len())
            .filter(|f| !gone.contains(f))
            .collect();
        *out.faces_mut() = of.iter().map(|f| out.faces()[*f].clone()).collect();
        let changed = (0..of.len()).filter(|k| changed.contains(&of[*k]));
        let beside = out.faces().iter().enumerate().filter(|(_, f)| {
            let mut uses = f.loops.iter().flatten();
            uses.any(|u| folded.contains(&u.edge))
        });
        let folded = beside.map(|(k, _)| k).collect();
        out.compact();
        Ok(Cycle {
            changed: changed.collect(),
            solid: out,
            folded,
            of,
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
        let old = self.read.solid.vertices()[v];
        let give = self.give(old.tol);
        let mut vertex = |p: V, out: &mut Solid| match own.take() {
            Some(v) => {
                out.vertices_mut()[v] = Vertex { p, tol: 0.0 };
                v
            }
            None => {
                out.vertices_mut().push(Vertex { p, tol: 0.0 });
                out.vertices().len() - 1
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
                let met = self.met(v, &[a, b, c], dec)?;
                let Some((p, off)) = met else {
                    continue;
                };
                let lean = norm(cross(self.normal(a, p), self.normal(c, p)));
                if off > give || lean <= DRAFT_SMOOTH && !one_surface(self.read, a, c) {
                    continue;
                }
                let crossings = {
                    let rest: Vec<usize> = (1..n).map(|k| fan.faces[(i + k) % n]).collect();
                    let met = self.met(v, &rest, dec)?;
                    let q = match met {
                        Some((q, off)) if off <= give => q,
                        // They part once more, somewhere beside the old corner.
                        _ if n > 4 => old.p,
                        _ => continue,
                    };
                    let tip = |k: usize| fan.tips[(i + k) % n].ok();
                    // Into each of the two faces, and out of it.
                    let ways = [
                        (a, (tip(n - 2), q), (tip(n - 1), p)),
                        (c, (tip(0), p), (tip(1), q)),
                    ];
                    ways.into_iter()
                        .filter(|(face, come, go)| self.crossed_at(*face, *come, *go))
                        .count()
                };
                let rank = (crossings, dist(p, old.p));
                let better =
                    ear.is_none_or(|(own, ..)| rank.0 < own.0 || rank.0 == own.0 && rank.1 < own.1);
                if better {
                    ear = Some((rank, i, p));
                }
            }
            let Some((_, i, p)) = ear else {
                // Where the wall has left one of the faces that it went on into, there
                // is no corner with it.
                if self.beginnings(v, &fan.faces).iter().any(Option::is_none) {
                    return Err(left(old.p));
                }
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
            let e = &self.read.solid.edges()[edge];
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
            let run = self.between(faces, ends.map(|v| out.vertices()[v].p), dec)?;
            let edge = out.edges().len();
            out.edges_mut().push(Edge {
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
            let rows = std::mem::take(&mut out.faces_mut()[face].loops);
            let rows = rows.into_iter().map(|row| {
                let mut next = Vec::with_capacity(row.len() + 1);
                for (k, u) in row.iter().enumerate() {
                    next.push(*u);
                    let (from, to) = (out.run(*u)[1], out.run(row[(k + 1) % row.len()])[0]);
                    next.extend(path(out, &edges, from, to));
                }
                next
            });
            out.faces_mut()[face].loops = rows.collect();
        }
        Ok(())
    }

    /// The edge between two faces that shared none before, from one corner to
    /// another.
    fn between(
        &self,
        faces: [usize; 2],
        points: [V; 2],
        dec: &mut Decider,
    ) -> Result<Run, Refusal> {
        let start = mid(points[0], points[1]);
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
        if old.run.to <= 1e-6 {
            return Ok(old.run);
        }
        if one_surface(self.read, faces[0], faces[1]) {
            // Two parts of one surface, which any line on it parts.
            let of = |s: f64| {
                Some(
                    self.followed(along(points[0], sub(points[1], points[0]), s), &faces)
                        .0,
                )
            };
            let curve = level::fit::<3>(&of, &[0.0, 0.5, 1.0], HOLLOW_FIT, 10);
            return curve
                .map(|curve| Run {
                    curve: Arc::new(Curve::Spline(curve)),
                    from: 0.0,
                    to: 1.0,
                })
                .ok_or_else(|| stop(format!("a face could not be parted near {}", at(start))));
        }
        let (near, _) = self.followed(start, &faces);
        let [a, b] = faces.map(|f| self.surface(f));
        let mut run = anew(&a, &b, &old, points, near, [self.reach, 1e-6], dec)?;
        if run.is_none() {
            run = in_order(shared(&a, &b, points, near, dec)?);
        }
        run.ok_or_else(|| {
            stop(format!(
                "the faces round the corner {} do not meet again",
                at(start)
            ))
        })
    }

    /// The new place of an edge between its new corners, and whether it runs the
    /// other way now.
    fn edge(&self, edge: usize, ends: [V; 2], dec: &mut Decider) -> Result<(Run, bool), Refusal> {
        let read = self.read;
        let e = &read.solid.edges()[edge];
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
        if tilts == [false, false]
            && !old.closed
            && let Some(run) = self.longer(e, [a, b], ends, dec)?
        {
            return Ok((run, false));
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
            if before.abs() < DRAFT_SMOOTH {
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
        let limits = [2.0 * self.reach, ROUND_JOINT + 4.0 * e.tol];
        let [s, w] = &surfaces;
        let mut run = anew(s, w, &old, ends, near, limits, dec)?;
        if run.is_none() && !old.closed {
            run = in_order(shared(s, w, ends, near, dec)?);
        }
        let run = run.ok_or_else(missed)?;
        // A rim that a face comes off on one side is still met by the other, along
        // a curve that goes there and back rather than round.
        if old.closed && !goes_round(e, &run) {
            return Err(left(middle));
        }
        let turned = turned(&run, near);
        Ok((run, turned))
    }

    /// An edge between two faces that stay, carried on along the curve they share to
    /// new corners past its ends. "None" where no end is past it.
    fn longer(
        &self,
        e: &Edge,
        faces: [usize; 2],
        ends: [V; 2],
        dec: &mut Decider,
    ) -> Result<Option<Run>, Refusal> {
        let mut own = e.range;
        let mut more: [Option<Run>; 2] = [None, None];
        for k in 0..2 {
            let t = e.curve.project(ends[k], e.range[k]);
            let t = t.clamp(e.range[0], e.range[1]);
            if dist(e.curve.point(t), ends[k]) <= 1e-6 + 2.0 * e.tol {
                own[k] = t;
                continue;
            }
            let [from, other] = [k, 1 - k].map(|k| e.curve.point(e.range[k]));
            if dist(ends[k], other) < dist(ends[k], from) {
                // It has gone past the other end.
                return Ok(None);
            }
            let run = match found(self.between(faces, [from, ends[k]], dec))? {
                Some(run) => run,
                // Between two faces that are nearly level with each other there the
                // way is as good as any near the straight one on both.
                None => {
                    let of = |s: f64| {
                        let p = along(from, sub(ends[k], from), s);
                        Some(self.followed(p, &faces).0)
                    };
                    let Some(curve) = level::fit::<3>(&of, &[0.0, 0.5, 1.0], HOLLOW_FIT, 8) else {
                        return Ok(None);
                    };
                    Run {
                        curve: Arc::new(Curve::Spline(curve)),
                        from: 0.0,
                        to: 1.0,
                    }
                }
            };
            more[k] = Some(run);
        }
        if own[0] >= own[1] || more.iter().all(Option::is_none) {
            return Ok(None);
        }
        let [before, after] = more;
        let before = before.map(|run| Run {
            from: run.to,
            to: run.from,
            ..run
        });
        let middle = Run {
            curve: Arc::clone(&e.curve),
            from: own[0],
            to: own[1],
        };
        let parts: Vec<Run> = before.into_iter().chain([middle]).chain(after).collect();
        // One curve through all of them, each as long as it is.
        let mut stops = vec![0.0];
        let mut starts = Vec::new();
        for run in &parts {
            let range = [run.from.min(run.to), run.from.max(run.to)];
            let long = run.curve.length(range).max(1e-9);
            let start = stops[stops.len() - 1];
            starts.push((start, long));
            let mut inner: Vec<f64> = match &*run.curve {
                Curve::Spline(s) => s.breaks(range),
                _ => vec![range[0], range[1]],
            };
            if run.from > run.to {
                inner.reverse();
            }
            let place = |t: &f64| start + long * (t - run.from) / (run.to - run.from);
            stops.extend(inner[1..].iter().map(place));
        }
        let of = |x: f64| {
            let k = starts
                .iter()
                .rposition(|(start, _)| x >= *start)
                .unwrap_or(0);
            let (start, long) = starts[k];
            let s = ((x - start) / long).clamp(0.0, 1.0);
            Some(
                parts[k]
                    .curve
                    .point(parts[k].from + s * (parts[k].to - parts[k].from)),
            )
        };
        let end = stops[stops.len() - 1];
        stops.dedup_by(|b, a| *b - *a <= 1e-9 * end);
        let curve = level::fit::<3>(&of, &stops, HOLLOW_FIT, 14);
        Ok(curve.map(|curve| Run {
            curve: Arc::new(Curve::Spline(curve)),
            from: 0.0,
            to: stops[stops.len() - 1],
        }))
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
        let curve = level::fit::<3>(&of, &stops, HOLLOW_FIT, 14).ok_or_else(|| {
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
            (t + dot(sub(p, q), d) / dot(d, d).max(1e-300), ROUND_JOINT)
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

/// A stretch of a curve as a run, from its first end to its last.
fn in_order(found: Option<(Curve, [f64; 2], bool)>) -> Option<Run> {
    found.map(|(curve, range, turned)| Run {
        curve: Arc::new(curve),
        from: range[usize::from(turned)],
        to: range[usize::from(!turned)],
    })
}

/// Stores a run in place of an edge whose ends are in the run's order, and turns
/// the uses of the edge with it. Whether it is stored the other way round now.
fn relay(out: &mut Solid, edge: usize, run: &Run, ends: [usize; 2]) -> bool {
    lay(out, edge, run, ends);
    let turned = run.from > run.to;
    if turned {
        turn_uses(out, edge);
    }
    turned
}

fn turn_uses(out: &mut Solid, edge: usize) {
    for u in out
        .faces_mut()
        .iter_mut()
        .flat_map(|f| f.loops.iter_mut().flatten())
    {
        if u.edge == edge {
            u.forward = !u.forward;
        }
    }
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
    out.edges_mut()[edge] = Edge {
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
                        forward: out.edges()[*edge].ends[0] == v,
                    });
                    next.push((w, way));
                }
            }
        }
        ways = next;
    }
    Vec::new()
}

/// A tilted boundary while faces that the walls have passed are taken out of it.
#[derive(Clone)]
struct State {
    out: Solid,
    /// The edges that run the other way now.
    folded: BTreeSet<usize>,
    /// The edges of the body that are stored the other way round.
    turned_over: BTreeSet<usize>,
    /// The edges between two faces that shared none before.
    fresh: BTreeSet<usize>,
    /// The edges that were placed again.
    touched: BTreeSet<usize>,
    /// The faces that are gone.
    gone: BTreeSet<usize>,
}

/// What happens to a boundary as walls tilt.
///
/// An edge that has come to nothing and runs the other way means that its two
/// faces have parted, and the faces at its two ends meet instead: the edge events
/// of a straight skeleton (Aichholzer and Aurenhammer, "Straight skeletons for
/// general polygonal figures in the plane", 1996). Where that is so at both ends of
/// a narrow face, as a bevel or a rounding, or all the way round a ring, the face is
/// gone and the faces on its two sides share an edge.
///
/// An event may lead to the next one: a wall that has passed one rounding may have
/// passed the face behind it too. So an event is kept where no more edges run the
/// other way after it, and what is given out is the boundary with the fewest.
struct Events<'e, 'a> {
    of: &'e Tilted<'a>,
    now: State,
}

/// Something that happens to a boundary.
enum Event {
    /// A ring is gone.
    Ring(usize),
    /// Narrow faces are gone.
    Narrow(BTreeSet<usize>),
    /// The two faces of an edge part.
    Edge(usize),
}

impl Events<'_, '_> {
    fn run(&mut self, dec: &mut Decider) -> Result<(), Refusal> {
        let mut best = self.now.clone();
        for _ in 0..256 {
            if !self.next(dec)? {
                break;
            }
            if self.now.folded.len() < best.folded.len() || self.now.folded.is_empty() {
                best = self.now.clone();
            }
        }
        self.now = best;
        Ok(())
    }

    /// Takes the next event. False where none is left that does good.
    fn next(&mut self, dec: &mut Decider) -> Result<bool, Refusal> {
        let before = self.now.clone();
        let rings = self.rings().into_iter().map(Event::Ring);
        let narrow = self.narrow().into_iter().map(Event::Narrow);
        let edges = before.folded.iter().copied().map(Event::Edge);
        let all: Vec<Event> = rings.chain(narrow).chain(edges).collect();
        for event in all {
            dec.charge_work(64)?;
            let done = match &event {
                Event::Ring(face) => self.close_ring(*face, dec),
                Event::Narrow(faces) => self.close(faces, dec),
                Event::Edge(edge) => self.flip(*edge, dec),
            };
            if found(done)? == Some(true) && self.now.folded.len() <= before.folded.len() {
                return Ok(true);
            }
            self.now = before.clone();
        }
        Ok(false)
    }

    /// The faces that use an edge.
    fn users(&self, edge: usize) -> Vec<usize> {
        let faces = self.now.out.faces().iter().enumerate();
        faces
            .flat_map(|(f, face)| {
                let uses = face.loops.iter().flatten();
                uses.filter(|u| u.edge == edge).map(move |_| f)
            })
            .collect()
    }

    fn faces_at(&self, v: usize) -> BTreeSet<usize> {
        let out = &self.now.out;
        let has = |f: &usize| {
            let mut uses = out.faces()[*f].loops.iter().flatten();
            uses.any(|u| out.edges()[u.edge].ends.contains(&v))
        };
        (0..out.faces().len()).filter(has).collect()
    }

    /// A new corner of some faces beside a place. "None" where they have no common
    /// point.
    fn corner(
        &mut self,
        start: V,
        faces: &BTreeSet<usize>,
        dec: &mut Decider,
    ) -> Result<Option<usize>, Refusal> {
        let faces: Vec<usize> = faces.iter().copied().collect();
        let found = match self.of.on_edges(start, &faces, dec)? {
            Some(p) => Some(p),
            None => {
                let (p, off) = self.of.common(start, &faces, 1e-6, dec)?;
                (off <= 1e-6).then_some(p)
            }
        };
        Ok(found.map(|p| {
            self.now.out.vertices_mut().push(Vertex { p, tol: 0.0 });
            self.now.out.vertices().len() - 1
        }))
    }

    /// Places an edge between its corners again.
    fn place(&mut self, edge: usize, dec: &mut Decider) -> Result<(), Refusal> {
        let now = &mut self.now;
        now.touched.insert(edge);
        let own = edge < self.of.read.solid.edges().len() && !now.fresh.contains(&edge);
        if own && now.turned_over.remove(&edge) {
            now.out.edges_mut()[edge].ends.reverse();
            turn_uses(&mut now.out, edge);
        }
        let ends = now.out.edges()[edge].ends;
        let points = ends.map(|v| now.out.vertices()[v].p);
        let (run, turned) = if own {
            self.of.edge(edge, points, dec)?
        } else {
            let [a, b] = self.users(edge)[..] else {
                return Err(stop("an edge has no two faces"));
            };
            (self.of.between([a, b], points, dec)?, false)
        };
        let now = &mut self.now;
        if relay(&mut now.out, edge, &run, ends) && own {
            now.turned_over.insert(edge);
        }
        if turned {
            now.folded.insert(edge);
        } else {
            now.folded.remove(&edge);
        }
        Ok(())
    }

    /// The other face at an edge.
    fn beyond(&self, edge: usize, face: usize) -> Option<usize> {
        match self.users(edge)[..] {
            [a, b] if a != b => Some(if a == face { b } else { a }),
            _ => None,
        }
    }

    /// Parts the two faces of an edge, and lets the faces at its two ends meet.
    fn flip(&mut self, edge: usize, dec: &mut Decider) -> Result<bool, Refusal> {
        let [a, b] = self.users(edge)[..] else {
            return Ok(false);
        };
        let ends = self.now.out.edges()[edge].ends;
        let [c, d] = ends.map(|v| {
            let mut faces = self.faces_at(v);
            faces.remove(&a);
            faces.remove(&b);
            (faces.len() == 1).then(|| faces.first().copied()).flatten()
        });
        let (Some(c), Some(d)) = (c, d) else {
            return Ok(false);
        };
        if a == b || c == d {
            return Ok(false);
        }
        // The four edges that end where this one does.
        let mut arms = Vec::new();
        for (v, end) in [(ends[0], c), (ends[1], d)] {
            for side in [a, b] {
                let found = (0..self.now.out.edges().len()).find(|e| {
                    *e != edge && self.now.out.edges()[*e].ends.contains(&v) && {
                        let users = self.users(*e);
                        users.contains(&side) && users.contains(&end)
                    }
                });
                let Some(found) = found else {
                    return Ok(false);
                };
                arms.push((found, v, side));
            }
        }
        let points = ends.map(|v| self.now.out.vertices()[v].p);
        let start = mid(points[0], points[1]);
        let p = self.corner(start, &BTreeSet::from([a, c, d]), dec)?;
        let q = self.corner(start, &BTreeSet::from([b, c, d]), dec)?;
        let (Some(p), Some(q)) = (p, q) else {
            return Ok(false);
        };
        let out = &mut self.now.out;
        for (arm, v, side) in &arms {
            let to = if *side == a { p } else { q };
            for end in &mut out.edges_mut()[*arm].ends {
                if end == v {
                    *end = to;
                }
            }
        }
        for face in [a, b] {
            for row in &mut out.faces_mut()[face].loops {
                row.retain(|u| u.edge != edge);
            }
            if out.faces()[face].loops.iter().any(Vec::is_empty) {
                return Ok(false);
            }
        }
        let new = out.edges().len();
        let line = Curve::Line {
            o: start,
            d: [0.0, 0.0, 1.0],
        };
        out.edges_mut().push(Edge {
            curve: Arc::new(line),
            range: [0.0, 1.0],
            ends: [p, q],
            tol: 0.0,
        });
        for face in [c, d] {
            let rows = std::mem::take(&mut out.faces_mut()[face].loops);
            let rows = rows.into_iter().map(|row| {
                let mut next = Vec::with_capacity(row.len() + 1);
                for (k, u) in row.iter().enumerate() {
                    next.push(*u);
                    let (from, to) = (out.run(*u)[1], out.run(row[(k + 1) % row.len()])[0]);
                    next.extend(path(out, &[(new, [p, q])], from, to));
                }
                next
            });
            out.faces_mut()[face].loops = rows.collect();
        }
        self.now.fresh.insert(new);
        self.now.folded.remove(&edge);
        self.place(new, dec)?;
        for (arm, ..) in arms {
            self.place(arm, dec)?;
        }
        Ok(true)
    }

    /// Groups of narrow faces that the walls have passed: each has two edges along
    /// it, and those at both of its ends run the other way.
    fn narrow(&self) -> Vec<BTreeSet<usize>> {
        let now = &self.now;
        let is_narrow = |f: &usize| {
            let face = &now.out.faces()[*f];
            let [row] = &face.loops[..] else {
                return false;
            };
            let folded = row.iter().filter(|u| now.folded.contains(&u.edge)).count();
            folded > 1 && row.len() == folded + 2
        };
        let mut left: BTreeSet<usize> = (0..now.out.faces().len()).filter(is_narrow).collect();
        let mut out = Vec::new();
        while let Some(first) = left.pop_first() {
            let mut group = BTreeSet::from([first]);
            let mut next = vec![first];
            while let Some(face) = next.pop() {
                for u in now.out.faces()[face].loops.iter().flatten() {
                    if let Some(other) = self.beyond(u.edge, face)
                        && now.folded.contains(&u.edge)
                        && left.remove(&other)
                    {
                        group.insert(other);
                        next.push(other);
                    }
                }
            }
            out.push(group);
        }
        out
    }

    /// Takes narrow faces out, and lets the faces on their two sides meet.
    fn close(&mut self, group: &BTreeSet<usize>, dec: &mut Decider) -> Result<bool, Refusal> {
        let mut across = BTreeSet::new();
        let mut along = Vec::new();
        for face in group {
            let row = self.now.out.faces()[*face].loops[0].clone();
            let mut sides = Vec::new();
            for u in row {
                if self.now.folded.contains(&u.edge) {
                    across.insert(u.edge);
                    continue;
                }
                let Some(other) = self.beyond(u.edge, *face) else {
                    return Ok(false);
                };
                sides.push((u.edge, other));
            }
            let [(x, a), (y, b)] = sides[..] else {
                return Ok(false);
            };
            if a == b || group.contains(&a) || group.contains(&b) {
                return Ok(false);
            }
            along.push((x, y, b));
        }
        let mut moved = BTreeSet::new();
        for edge in &across {
            let ends = self.now.out.edges()[*edge].ends;
            let mut faces = self.faces_at(ends[0]);
            faces.append(&mut self.faces_at(ends[1]));
            faces.retain(|f| !group.contains(f));
            let points = ends.map(|v| self.now.out.vertices()[v].p);
            let new = self.corner(mid(points[0], points[1]), &faces, dec)?;
            let Some(new) = new else {
                return Ok(false);
            };
            for (k, e) in self.now.out.edges_mut().iter_mut().enumerate() {
                for end in &mut e.ends {
                    if ends.contains(end) && !across.contains(&k) {
                        *end = new;
                        moved.insert(k);
                    }
                }
            }
        }
        let out = &mut self.now.out;
        for face in out.faces_mut() {
            for row in &mut face.loops {
                row.retain(|u| !across.contains(&u.edge));
            }
        }
        for (x, y, b) in &along {
            let start = {
                let mut uses = out.faces()[*b].loops.iter().flatten();
                let Some(u) = uses.find(|u| u.edge == *y) else {
                    return Ok(false);
                };
                out.run(*u)[0]
            };
            let forward = out.edges()[*x].ends[0] == start;
            for u in out.faces_mut()[*b].loops.iter_mut().flatten() {
                if u.edge == *y {
                    *u = Use { edge: *x, forward };
                }
            }
            moved.remove(y);
            moved.insert(*x);
        }
        for face in group {
            out.faces_mut()[*face].loops.clear();
        }
        if out
            .faces()
            .iter()
            .any(|f| f.loops.iter().any(Vec::is_empty))
        {
            return Ok(false);
        }
        self.now.gone.extend(group);
        for edge in &across {
            self.now.folded.remove(edge);
        }
        self.now.fresh.extend(along.iter().map(|side| side.0));
        for edge in moved {
            if !self.users(edge).is_empty() {
                self.place(edge, dec)?;
            }
        }
        Ok(true)
    }

    /// The rings, each between two edges that close on themselves, whose two edges
    /// have passed each other.
    fn rings(&self) -> Vec<usize> {
        let out = &self.now.out;
        let passed = |f: &usize| -> Option<bool> {
            let [a, b] = &out.faces()[*f].loops[..] else {
                return None;
            };
            let ([a], [b]) = (&a[..], &b[..]) else {
                return None;
            };
            let surface = self.of.surface(*f);
            surface.periods()[0]?;
            let same = match self.of.new.get(f) {
                Some((_, same)) => *same,
                None => out.faces()[*f].same,
            };
            // How far along the axis each is, and whether it goes round forward.
            let read = |u: &Use| {
                let e = &out.edges()[u.edge];
                let closed = e.ends[0] == e.ends[1];
                let t = e.middle();
                let step = 1e-3 * (e.range[1] - e.range[0]);
                let [p, q] = [t - step, t + step].map(|t| surface.foot(e.curve.point(t), None).uv);
                let turn = libm::sin(q[0] - p[0]);
                (p[1], (turn > 0.0) == u.forward, closed)
            };
            let [(v, up, closed), (w, other, closes)] = [read(a), read(b)];
            if !closed || !closes || up == other {
                return None;
            }
            // Seen from outside the face is on the left.
            let low = if up { v } else { w };
            let high = if up { w } else { v };
            Some((low > high) == same)
        };
        let faces = (0..out.faces().len()).filter(|f| !self.now.gone.contains(f));
        faces.filter(|f| passed(f) == Some(true)).collect()
    }

    /// Takes a ring out, and lets the faces on its two sides meet all the way round.
    fn close_ring(&mut self, face: usize, dec: &mut Decider) -> Result<bool, Refusal> {
        let uses: Vec<Use> = self.now.out.faces()[face]
            .loops
            .iter()
            .flatten()
            .copied()
            .collect();
        let [x, y] = uses[..] else {
            return Ok(false);
        };
        let (Some(a), Some(b)) = (self.beyond(x.edge, face), self.beyond(y.edge, face)) else {
            return Ok(false);
        };
        if a == b {
            return Ok(false);
        }
        let e = self.now.out.edges()[x.edge].clone();
        let start = self.now.out.vertices()[e.ends[0]].p;
        let Some(v) = self.corner(start, &BTreeSet::from([a, b]), dec)? else {
            return Ok(false);
        };
        let old = Old {
            run: Run::of(&e, true),
            tol: 0.0,
            closed: true,
        };
        let p = self.now.out.vertices()[v].p;
        let (near, _) = self.of.followed(e.curve.point(old.middle()), &[a, b]);
        let [s, w] = [a, b].map(|f| self.of.surface(f));
        let limits = [2.0 * self.of.reach, ROUND_JOINT];
        let Some(run) = anew(&s, &w, &old, [p, p], near, limits, dec)? else {
            return Ok(false);
        };
        let out = &mut self.now.out;
        for u in out.faces_mut()[b].loops.iter_mut().flatten() {
            if u.edge == y.edge {
                *u = x;
            }
        }
        out.faces_mut()[face].loops.clear();
        relay(out, x.edge, &run, [v, v]);
        self.now.gone.insert(face);
        self.now.fresh.insert(x.edge);
        self.now.touched.insert(x.edge);
        Ok(true)
    }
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
        faces: cycle.folded.clone(),
        pairs: BTreeSet::new(),
    };
    let pair = |out: &mut Breaks, a: usize, b: usize| {
        if a != b {
            out.faces.extend([a, b]);
            out.pairs.insert((a.min(b), a.max(b)));
        }
    };
    for &a in &cycle.changed {
        for b in 0..read.solid.faces().len() {
            if b == a
                || b < a && cycle.changed.contains(&b)
                || !read.boxes[a].meets(&read.boxes[b])
                || goes_on(read, a, b)
            {
                continue;
            }
            if through(read, [a, b], &read.boxes[a], dec)?.is_some() && {
                let was = [a, b].map(|f| cycle.of[f]);
                through(before, was, &before.boxes[was[0]], dec)?.is_none()
            } {
                pair(&mut out, a, b);
            }
        }
        let surface = &read.solid.faces()[a].surface;
        if Outline::of(read, a, surface).is_some_and(|outline| outline.turned())
            && !Outline::of(
                before,
                cycle.of[a],
                &before.solid.faces()[cycle.of[a]].surface,
            )
            .is_some_and(|outline| outline.turned())
        {
            out.faces.insert(a);
        }
        // Where two edges of a face cross, the faces beyond them do too.
        let was = crossed(before, cycle.of[a]);
        for [e, g] in crossed(read, a)
            .into_iter()
            .filter(|pair| !was.contains(pair))
        {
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
    let mut uses = read.solid.faces()[a].loops.iter().flatten();
    uses.any(|u| {
        let e = &read.solid.edges()[u.edge];
        let p = e.curve.point(e.middle());
        read.users[u.edge].iter().any(|user| user.0 == b)
            && norm(cross(read.normal(a, p), read.normal(b, p))) < DRAFT_SMOOTH
    })
}

/// The edges of a face that cross each other away from their corners.
fn crossed(read: &Read<'_>, face: usize) -> Vec<[usize; 2]> {
    let Some(plan) = Plan::of(read, face, &read.solid.faces()[face].surface) else {
        return Vec::new();
    };
    let edges: Vec<usize> = read.solid.faces()[face]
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
            let ends = read.solid.edges()[e].ends;
            let common = ends
                .iter()
                .filter(|v| read.solid.edges()[g].ends.contains(v));
            let common: Vec<V> = common.map(|v| read.solid.vertices()[*v].p).collect();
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
    fn of(read: &Read<'_>, face: usize, surface: &Arc<Surface>) -> Option<Self> {
        let f = &read.solid.faces()[face];
        let u = f.loops.first()?.first()?;
        let e = &read.solid.edges()[u.edge];
        let uv = surface.foot(e.curve.point(e.middle()), None).uv;
        let (_, du, dv) = surface.at(uv);
        let scale = [norm(du), norm(dv)];
        // A spline surface that closes comes back to its start as a round one does.
        let turn = match &**surface {
            Surface::Patch(patch) if patch.closed()[0] => {
                let [from, to] = patch.domain()[0];
                Some(to - from)
            }
            _ => surface.periods()[0],
        };
        let turn = turn.map(|turn| turn * scale[0]);
        scale.iter().all(|s| *s > 1e-6).then(|| Self {
            surface: Arc::clone(surface),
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
        let [u, v] = [uv[0] * self.scale[0], uv[1] * self.scale[1]];
        let whole = self
            .turn
            .map_or(0.0, |turn| ((near[0] - u) / turn).round() * turn);
        [u + whole, v]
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

/// Where a line goes through a face's surface: how far along, how often the outline
/// goes round the place, and whether the line leaves the material there.
type Pass = (f64, i32, bool);

impl Outline {
    fn of(read: &Read<'_>, face: usize, surface: &Arc<Surface>) -> Option<Self> {
        let plan = Plan::of(read, face, surface)?;
        let mut chords = Vec::new();
        let mut span = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
        for row in &read.solid.faces()[face].loops {
            let mut last = plan.seed;
            for u in row {
                let e = &read.solid.edges()[u.edge];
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
            // A spline surface has its border where it is.
            let start = match &*plan.surface {
                Surface::Patch(patch) => patch.domain()[0][0] * plan.scale[0],
                _ => 0.5 * (span[0][0] + span[1][0] - turn),
            };
            span[0][0] = start;
            span[1][0] = start + turn;
        }
        Some(Self { plan, chords, span })
    }

    /// The surface with its border opposite the outline, where a spline surface that
    /// closes has it across the outline.
    fn rolled(&self) -> Option<Surface> {
        let Surface::Patch(patch) = &*self.plan.surface else {
            return None;
        };
        let [from, to] = patch.domain()[0];
        let [low, high] = [0, 1].map(|k| self.span[k][0] / self.plan.scale[0]);
        let near = 1e-9 * (to - from);
        if self.plan.turn.is_none() || self.whole_turn() || low >= from + near && high <= to - near
        {
            return None;
        }
        let cut = 0.5 * (low + high - (to - from));
        let cut = from + (cut - from).rem_euclid(to - from);
        Some(Surface::Patch(patch.rolled(0, cut)))
    }

    /// Whether the outline goes round less than nothing: the two rims of a narrow face
    /// that has been passed have changed places, and none of its edges runs back.
    fn turned(&self) -> bool {
        // By the first parameter alone, as rims all the way round do not close.
        let part = |[a, b]: &[Uv; 2]| 0.5 * (a[1] + b[1]) * (a[0] - b[0]);
        // One rim alone goes round a tip, and says nothing.
        let round: f64 = self.chords.iter().map(|([a, b], _)| b[0] - a[0]).sum();
        if self.plan.turn.is_some_and(|turn| round.abs() > 0.5 * turn) {
            return false;
        }
        let area: f64 = self.chords.iter().map(|(chord, _)| part(chord)).sum();
        if self.plan.same {
            area < 0.0
        } else {
            area > 0.0
        }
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

    /// Where a line goes through the face's surface near its outline. "None" where it
    /// grazes the surface or passes beside the outline.
    fn passes(
        &self,
        [o, way]: [V; 2],
        far: f64,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Pass>>, Refusal> {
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
        let edge = |out: &mut Solid, curve: Curve, range: Uv, ends: [usize; 2]| {
            out.edges_mut().push(Edge {
                curve: Arc::new(curve),
                range,
                ends,
                tol: 0.0,
            });
            out.edges().len() - 1
        };
        let vertex = |out: &mut Solid, uv: Uv| {
            let p = surface.point(uv);
            out.vertices_mut().push(Vertex { p, tol: 1e-9 });
            out.vertices().len() - 1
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

/// How deep a boundary is on the inner side of a place on one of its faces and on the
/// outer, read along a line. "None" where no line tells.
fn sides(
    read: &Read<'_>,
    sheets: &BTreeMap<usize, Outline>,
    face: usize,
    p: V,
    dec: &mut Decider,
) -> Result<Option<[i32; 2]>, Refusal> {
    let near = 1e-5;
    let far = 2.0 * read.bounds.size() + 1.0;
    'ways: for way in ways() {
        let tame = (0..read.solid.faces().len()).filter(|f| !sheets.contains_key(f));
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
        // A line comes out of a closed boundary as often as it goes in. One for which
        // that does not add up was misread at some face.
        if all
            .iter()
            .map(|q| if q.3 { q.2 } else { -q.2 })
            .sum::<i32>()
            != 0
        {
            continue;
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
        return Ok(Some(if leaves {
            [before, after]
        } else {
            [after, before]
        }));
    }
    Ok(None)
}

/// What a boundary that runs through itself goes round once.
///
/// A tilt may leave a face with an outline that crosses itself: the side of a box
/// whose bevel is swallowed. So a face that is cut or turned over is cut out of its
/// surface by all that meets it there, and its outline only says how often each
/// part is in it.
fn once_round(
    read: &Read<'_>,
    breaks: &Breaks,
    walls: &BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let whole = read.solid;
    let mut sheets = whole.clone();
    let mut outlines: BTreeMap<usize, Outline> = BTreeMap::new();
    for &face in &breaks.faces {
        let room = 0.05 + 1e-2 * read.boxes[face].size();
        // A face of a file often ends where its surface does. The sheet goes on past
        // that, so that no edge of the face is on its border.
        let own = &Arc::clone(&sheets.faces()[face].surface);
        let long = if Arc::ptr_eq(own, &whole.faces()[face].surface) {
            own.carried_on(4.0 * room).map(Arc::new)
        } else {
            None
        };
        let mut long = long.unwrap_or_else(|| Arc::clone(own));
        let Some(mut outline) = Outline::of(read, face, &long) else {
            continue;
        };
        if let Some(rolled) = outline.rolled() {
            long = Arc::new(rolled);
            let Some(again) = Outline::of(read, face, &long) else {
                continue;
            };
            outline = again;
        }
        if let Some(rows) = outline.sheet(room, &mut sheets) {
            // Faces of one surface still have one.
            for f in sheets.faces_mut() {
                if Arc::ptr_eq(&f.surface, own) {
                    f.surface = Arc::clone(&long);
                }
            }
            sheets.faces_mut()[face].loops = rows;
            sheets.faces_mut()[face].points.clear();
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
        let uses = whole.faces()[face].loops.iter().flatten();
        uses.flat_map(|u| whole.edges()[u.edge].ends).collect()
    };
    for &a in &breaks.faces {
        let own = corners(a);
        for b in (0..whole.faces().len()).filter(|b| *b != a) {
            let pair = (a.min(b), a.max(b));
            if beside.contains_key(&pair) {
                continue;
            }
            let both: Vec<V> = corners(b)
                .intersection(&own)
                .map(|v| whole.vertices()[*v].p)
                .collect();
            if both.is_empty() {
                continue;
            }
            let edges = whole.faces()[a].loops.iter().flatten().map(|u| u.edge);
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
            if let Some([inner, outer]) = sides(read, &outlines, face, *p, dec)? {
                return Ok(match (inner >= 1, outer >= 1) {
                    (true, false) => Stay::Kept,
                    (false, true) => Stay::Turned,
                    _ => Stay::Gone,
                });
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
    let nothing = || {
        refuse(
            "draft.reversed-solid",
            "the tilted walls close over the body and nothing is left of it",
        )
    };
    let made = arrange(&sheets, &apart, &beside, &laid, &[], &mut keep, dec)?;
    let made = made.ok_or_else(nothing)?;
    let mut made = made;
    for (face, from) in made.sources.iter().enumerate() {
        let own = &whole.faces()[*from].surface;
        if !Arc::ptr_eq(own, &made.solid.faces()[face].surface)
            && !goes_past(&made.solid, face, own)
        {
            made.solid.faces_mut()[face].surface = Arc::clone(own);
        }
    }
    // Past the line or the tip that walls meet at they go round a part once more, with
    // each of them turned over. That is no part of the body, and past the walls of a
    // hole it is none of the hole.
    let mut out = Solid::default();
    for (lump, faces) in lumps(&made.solid, dec)? {
        let turned = |f: usize| made.solid.faces()[f].same != sheets.faces()[made.sources[f]].same;
        let past = (0..faces.len())
            .filter(|k| walls.contains(&made.sources[faces[*k]]) && turned(faces[*k]));
        let mut past: BTreeSet<usize> = past.collect();
        // What such walls go round may have a face on it that stays where it was, as one
        // side of a hole whose other sides have met. That part of it is turned over too.
        loop {
            let edges: BTreeSet<usize> = past
                .iter()
                .flat_map(|f| lump.faces()[*f].loops.iter().flatten().map(|u| u.edge))
                .collect();
            let more: Vec<usize> = (0..faces.len())
                .filter(|k| !past.contains(k) && turned(faces[*k]))
                .filter(|k| {
                    let mut uses = lump.faces()[*k].loops.iter().flatten();
                    uses.any(|u| edges.contains(&u.edge))
                })
                .collect();
            if more.is_empty() {
                break;
            }
            past.extend(more);
        }
        out.append(&if past.is_empty() {
            lump
        } else {
            without_past(lump, &past, dec)?
        });
    }
    if out.faces().is_empty() {
        return Err(nothing());
    }
    Ok(out)
}

/// The lumps of a body, each by itself with the number of each of its faces in it.
fn lumps(solid: &Solid, dec: &mut Decider) -> Result<Vec<(Solid, Vec<usize>)>, Refusal> {
    let shells = solid.shells();
    let all = crate::lumps::lumps(solid, &shells, dec)?;
    let lump = |(outer, voids): (usize, Vec<usize>)| {
        let faces: Vec<usize> = std::iter::once(outer)
            .chain(voids)
            .flat_map(|shell| shells[shell].iter().copied())
            .collect();
        let mut own = Solid::of(
            solid.vertices().to_vec(),
            solid.edges().to_vec(),
            faces.iter().map(|f| solid.faces()[*f].clone()).collect(),
        );
        own.compact();
        (own, faces)
    };
    Ok(all.into_iter().map(lump).collect())
}

/// Whether the neutral plane goes through a lump, or the lump stands on it.
fn comes_to_neutral(lump: &Solid, law: &Law, dec: &mut Decider) -> Result<bool, Refusal> {
    let read = Read::new(lump, dec)?;
    let mut span = [0.0f64; 2];
    for face in 0..lump.faces().len() {
        for p in Law::points(&read, face) {
            let h = law.height(p);
            span = [span[0].min(h), span[1].max(h)];
        }
    }
    let level = |frame: &Frame| {
        norm(cross(frame.z, law.normal)) <= 1e-9 && law.height(frame.o).abs() <= 1e-6
    };
    let mut flats = lump.faces().iter().filter_map(|f| f.surface.plane_frame());
    Ok(span[0] < -1e-6 && span[1] > 1e-6 || flats.any(level))
}

/// What is left of a drafted lump: its parts that the neutral plane goes through or
/// that stand on it, or those that hold one of some points (section 4.10.1).
/// "told" is set for each point that one holds. A lump that did not come to the plane
/// "before" the draft has no such part to tell by, and stays while it is in one.
fn kept(
    solid: Solid,
    before: &Solid,
    law: &Law,
    keep: Option<&[V]>,
    told: &mut [bool],
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let parts = lumps(&solid, dec)?;
    let count = parts.len();
    if keep.is_none() && !comes_to_neutral(before, law, dec)? {
        if count == 1 {
            return Ok(solid);
        }
        return Err(refuse(
            "draft.missing-keep-region",
            format!(
                "the draft parts a solid in {count}, and the neutral plane goes through none of \
                 it; name the part to keep"
            ),
        ));
    }
    let mut left = Vec::new();
    for (lump, _) in parts {
        let stays = match keep {
            Some(points) => {
                let read = Read::new(&lump, dec)?;
                let mut any = false;
                for (p, told) in points.iter().zip(&mut *told) {
                    if read.bounds.holds(*p) && read.contains(*p, dec)? {
                        any = true;
                        *told = true;
                    }
                }
                any
            }
            None => comes_to_neutral(&lump, law, dec)?,
        };
        if stays {
            left.push(lump);
        }
    }
    if left.len() == count {
        return Ok(solid);
    }
    let mut out = Solid::default();
    for lump in &left {
        out.append(lump);
    }
    if left.is_empty() {
        return Err(refuse(
            "tolerant.empty",
            "no part of a drafted solid comes to the neutral plane, so nothing of it is left; \
             name the part to keep",
        ));
    }
    Ok(out)
}

/// The body with no seam on the chosen faces and on those they touch. A seam bounds
/// nothing, and would have to be moved with them. The other faces keep theirs, so
/// that they are written as they were.
fn opened(given: &Solid, chosen: &BTreeSet<usize>) -> Solid {
    let mut out = given.clone();
    let corners = |face: usize| -> BTreeSet<usize> {
        let f = &given.faces()[face];
        let uses = f.loops.iter().flatten();
        let ends = uses.flat_map(|u| given.edges()[u.edge].ends);
        ends.chain(f.points.iter().copied()).collect()
    };
    let near: BTreeSet<usize> = chosen.iter().flat_map(|f| corners(*f)).collect();
    let open = level::unseamed(given);
    for (face, open) in open.faces().iter().enumerate() {
        if !corners(face).is_disjoint(&near) {
            out.faces_mut()[face] = open.clone();
        }
    }
    out
}

/// A body without what some faces, which the tilt has turned over, go round past the
/// place where walls meet: a hollow past the walls of a hole, and a piece past those of a
/// boss. Where such a part opens to the rest, or has a cap, its mouth is a boundary of
/// another face, and goes with it. A face with no other boundary goes too.
fn without_past(
    mut solid: Solid,
    past: &BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let met = |solid: &Solid| {
        let first = past
            .iter()
            .next()
            .and_then(|f| solid.faces()[*f].loops.first()?.first());
        let p = first.map_or([f64::NAN; 3], |u| {
            solid.edges()[u.edge]
                .curve
                .point(solid.edges()[u.edge].middle())
        });
        stop(format!(
            "tilted walls meet before they come to the face that they ended at, near {}",
            at(p)
        ))
    };
    let uses = past
        .iter()
        .flat_map(|f| solid.faces()[*f].loops.iter().flatten());
    let edges: BTreeSet<usize> = uses.map(|u| u.edge).collect();
    let mut left = Vec::new();
    for face in (0..solid.faces().len()).filter(|f| !past.contains(f)) {
        let mouth = |row: &Vec<Use>| row.iter().all(|u| edges.contains(&u.edge));
        let rows = &solid.faces()[face].loops;
        let mouths = rows.iter().filter(|row| mouth(row)).count();
        if mouths > 0 && mouths < rows.len() {
            let outer = crate::lumps::outer_loop(&solid, face);
            if outer.is_none_or(|outer| mouth(&rows[outer])) {
                return Err(met(&solid));
            }
        }
        if mouths < rows.len() || rows.is_empty() {
            let mut own = solid.faces()[face].clone();
            own.loops.retain(|row| !mouth(row));
            left.push(own);
        }
    }
    let why = met(&solid);
    *solid.faces_mut() = left;
    solid.compact();
    if solid.faces().is_empty() {
        return Ok(solid);
    }
    if solid.check_closed().is_err() {
        return Err(why);
    }
    finish(&mut solid, &[], dec)?;
    Ok(solid)
}

/// Whether the boundary of a face goes past the end of a surface.
fn goes_past(solid: &Solid, face: usize, surface: &Surface) -> bool {
    solid.faces()[face].loops.iter().flatten().any(|u| {
        let e = &solid.edges()[u.edge];
        let near = e.tol.max(1e-6);
        let mut places = e.curve.samples(e.range).into_iter();
        places.any(|t| surface.foot(e.curve.point(t), None).signed.abs() > near)
    })
}

/// Takes out edges that corners which have come together leave no length to.
fn without_short(solid: &mut Solid) {
    for edge in 0..solid.edges().len() {
        let e = &solid.edges()[edge];
        let [a, b] = e.ends;
        let off = dist(solid.vertices()[a].p, solid.vertices()[b].p);
        let alone = |row: &Vec<Use>| row.len() < 3 && row.iter().any(|u| u.edge == edge);
        if a == b
            || off > 1e-6
            || e.curve.length(e.range) > 1e-5
            || solid.faces().iter().any(|f| f.loops.iter().any(alone))
        {
            continue;
        }
        let tol = solid.vertices()[a].tol.max(solid.vertices()[b].tol + off);
        solid.vertices_mut()[a].tol = tol;
        for face in solid.faces_mut() {
            for row in &mut face.loops {
                row.retain(|u| u.edge != edge);
            }
            for v in face.points.iter_mut().filter(|v| **v == b) {
                *v = a;
            }
        }
        for v in solid.edges_mut().iter_mut().flat_map(|e| &mut e.ends) {
            if *v == b {
                *v = a;
            }
        }
    }
}

/// Whether two faces of a body lie on one surface.
fn one_surface(read: &Read<'_>, a: usize, b: usize) -> bool {
    let mut place = read.boxes[a];
    place.join(&read.boxes[b]);
    let [s, w] = [a, b].map(|f| &read.solid.faces()[f].surface);
    Arc::ptr_eq(s, w)
        || s.same_over(w, &place, 1e-7).unwrap_or_else(|| {
            [(a, w), (b, s)].iter().all(|(f, other)| {
                let on = |p: &V| other.foot(*p, None).signed.abs() <= 1e-6;
                Law::points(read, *f).iter().all(on)
            })
        })
}

/// Makes one face of two beside a chosen one that lie on one surface and share an
/// edge, as the halves of a round wall in many files do. The edge between them
/// bounds nothing. A face with both names is what comes of them.
fn whole_faces(
    solid: &mut Solid,
    chosen: &mut BTreeSet<usize>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    loop {
        let read = Read::new(solid, dec)?;
        // The faces beside a chosen one, and those beside them: a wall may pass the
        // first and meet the second.
        let corners = |faces: &BTreeSet<usize>| -> BTreeSet<usize> {
            let uses = faces
                .iter()
                .flat_map(|f| solid.faces()[*f].loops.iter().flatten());
            uses.flat_map(|u| solid.edges()[u.edge].ends).collect()
        };
        let first = corners(chosen);
        let next = (0..solid.faces().len()).filter(|f| {
            let mut uses = solid.faces()[*f].loops.iter().flatten();
            uses.any(|u| solid.edges()[u.edge].ends.iter().any(|v| first.contains(v)))
        });
        let near = corners(&next.collect());
        let pair = solid.edges().iter().enumerate().find_map(|(edge, e)| {
            let [(a, _), (b, _)] = read.users[edge][..] else {
                return None;
            };
            let beside = |f: usize| {
                let mut uses = solid.faces()[f].loops.iter().flatten();
                uses.any(|u| solid.edges()[u.edge].ends.iter().any(|v| near.contains(v)))
            };
            if a == b || chosen.contains(&a) != chosen.contains(&b) || !beside(a) && !beside(b) {
                return None;
            }
            let p = e.curve.point(e.middle());
            (one_surface(&read, a, b) && dot(read.normal(a, p), read.normal(b, p)) > 0.0)
                .then(|| (a.max(b), a.min(b)))
        });
        drop(read);
        let Some((gone, stays)) = pair else {
            break;
        };
        for origin in solid.faces()[gone].origins.clone() {
            if !solid.faces()[stays].origins.contains(&origin) {
                solid.faces_mut()[stays].origins.push(origin);
            }
        }
        unite(solid, gone, stays);
        *chosen = chosen
            .iter()
            .filter(|f| **f != gone)
            .map(|f| if *f > gone { f - 1 } else { *f })
            .collect();
    }
    solid.join_edges();
    solid.compact();
    Ok(())
}

/// The body with a tip in place of each rim that a round wall closes before: the flat
/// cap that it closes over is gone, and so is the mouth of a hole in a flat face. Past
/// the tip the wall's surface goes on as another cone, which is no part of the wall.
/// The caps and the walls that close are given by their numbers.
fn tips(solid: &Solid, new: &BTreeMap<usize, Side>) -> ([BTreeSet<usize>; 2], Solid) {
    let mut out = solid.clone();
    let mut gone = BTreeSet::new();
    let mut closed = BTreeSet::new();
    for (face, (surface, _)) in new {
        let Surface::Cone { f, r, slope } = &**surface else {
            continue;
        };
        let radius = |p: V| r + slope * dot(sub(p, f.o), f.z);
        for (k, row) in solid.faces()[*face].loops.iter().enumerate() {
            let past = row.iter().all(|u| {
                let e = &solid.edges()[u.edge];
                let at = [e.range[0], e.middle(), e.range[1]];
                at.iter().all(|t| radius(e.curve.point(*t)) <= 1e-9)
            });
            let same = |own: &Vec<Use>| {
                own.len() == row.len() && own.iter().all(|u| row.iter().any(|w| w.edge == u.edge))
            };
            let end = (0..solid.faces().len()).find_map(|g| {
                let other = &solid.faces()[g];
                let flat = g != *face && other.surface.plane_frame().is_some();
                let own = other.loops.iter().position(same).filter(|_| flat)?;
                Some((g, own))
            });
            let (true, Some((end, own)), Some(first)) = (past, end, row.first()) else {
                continue;
            };
            if solid.faces()[end].loops.len() == 1 {
                gone.insert(end);
            } else if crate::lumps::outer_loop(solid, end) == Some(own) {
                continue;
            } else {
                out.faces_mut()[end].loops[own].clear();
            }
            closed.insert(*face);
            out.faces_mut()[*face].points.push(solid.run(*first)[0]);
            if out.faces()[*face]
                .loops
                .iter()
                .enumerate()
                .all(|(i, row)| i == k || row.is_empty())
            {
                // It has closed before it begins, so there is nothing of it.
                gone.insert(*face);
            }
            // Taken out below, when no later boundary is counted any more.
            out.faces_mut()[*face].loops[k].clear();
        }
    }
    for f in out.faces_mut() {
        f.loops.retain(|row| !row.is_empty());
    }
    let mut k = 0;
    out.faces_mut().retain(|_| {
        k += 1;
        !gone.contains(&(k - 1))
    });
    ([gone, closed], out)
}

/// Tilts the faces that some references name. Each lump is drafted by itself, and one
/// with no such face stays as it is.
pub fn draft(
    source: &Solid,
    faces: &[FaceRef],
    draft: &Draft,
    keep: Option<&[V]>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let law = Law::new(draft)?;
    let mut given = source.clone();
    level::joined(&mut given);
    let chosen = level::chosen(&Read::new(&given, dec)?, faces)?;
    let mut told = vec![false; keep.map_or(0, <[V]>::len)];
    let mut rest = Vec::new();
    let mut out: Option<Solid> = None;
    let mut rooms: Vec<Bounds> = Vec::new();
    for (lump, own) in lumps(&given, dec)? {
        let chosen = (0..own.len()).filter(|k| chosen.contains(&own[*k]));
        let chosen: BTreeSet<usize> = chosen.collect();
        if chosen.is_empty() {
            rest.push(lump);
            continue;
        }
        let (made, room) = lump_drafted(&lump, &chosen, &law, dec)?;
        let made = kept(made, &lump, &law, keep, &mut told, dec)?;
        out = Some(match out {
            Some(all) => joined(all, &made, &rooms, dec)?,
            None => made,
        });
        rooms.extend(room);
    }
    let mut out = out.ok_or_else(|| stop("the chosen faces are of no closed solid"))?;
    for lump in &rest {
        for (p, told) in keep.unwrap_or_default().iter().zip(&mut told) {
            if !*told {
                let read = Read::new(lump, dec)?;
                *told = read.bounds.holds(*p) && read.contains(*p, dec)?;
            }
        }
        out = joined(out, lump, &rooms, dec)?;
    }
    if let Some(k) = told.iter().position(|told| !told) {
        return Err(refuse(
            "draft.invalid-keep-region",
            format!("point {} to keep is not inside the drafted body", k + 1),
        ));
    }
    let mut near: Vec<Vec<V>> = source.touches.iter().map(|p| vec![*p]).collect();
    near.extend(out.touches.drain(..).map(|p| vec![p]));
    touching(&mut out, near, dec)?;
    out.name.clone_from(&source.name);
    Ok(out)
}

/// A body and a lump that stood beside it: one body where a tilted wall has come to
/// it, and beside each other everywhere else.
fn joined(
    mut all: Solid,
    lump: &Solid,
    rooms: &[Bounds],
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let bounds = Read::new(lump, dec)?.bounds.grown(1e-6);
    if rooms.iter().any(|room| room.meets(&bounds)) {
        return crate::cut::boolean::boolean(&all, lump, crate::cut::boolean::Kind::Unite, dec);
    }
    all.append(lump);
    Ok(all)
}

/// One lump with some of its faces tilted, and the boxes in which it may differ.
fn lump_drafted(
    given: &Solid,
    chosen: &BTreeSet<usize>,
    law: &Law,
    dec: &mut Decider,
) -> Result<(Solid, Vec<Bounds>), Refusal> {
    let mut chosen = chosen.clone();
    let mut whole = opened(given, &chosen);
    whole_faces(&mut whole, &mut chosen, dec)?;
    let mut own = whole.clone();
    let mut new = law.sides(&own, &chosen, dec)?;
    if new.is_empty() {
        return Ok((given.clone(), Vec::new()));
    }
    let ([gone, closed], tipped) = tips(&own, &new);
    // Where each face was, however much of it a tip has taken.
    let mut places = Read::new(&whole, dec)?.boxes.clone();
    let vanished: Vec<(usize, Side, Bounds)> = closed
        .intersection(&gone)
        .map(|f| (*f, new[f].clone(), places[*f]))
        .collect();
    let mut numbers: Vec<usize> = (0..own.faces().len()).collect();
    if !closed.is_empty() {
        let left: Vec<usize> = (0..own.faces().len())
            .filter(|f| !gone.contains(f))
            .collect();
        let chosen = (0..left.len()).filter(|k| chosen.contains(&left[*k]));
        places = left.iter().map(|f| places[*f]).collect();
        numbers.clone_from(&left);
        own = tipped;
        new = law.sides(&own, &chosen.collect(), dec)?;
    }
    let read = Read::new(&own, dec)?;
    let tilted = Tilted::new(&read, new);
    // What is written of the lump as it was, so that only the tilt tells the two
    // apart.
    let mut before = whole.clone();
    if finish(&mut before, &[], dec).is_err() {
        before = whole.clone();
    }
    let given = Given {
        tilted: &tilted,
        whole: &whole,
        before: &before,
        places: &places,
        numbers: &numbers,
        closed: !closed.is_empty(),
        vanished: &vanished,
        normal: law.normal,
    };
    // Where faces are passed one after the other, those beside them meet. Walls that
    // have all met each other leave no such order, and then the boundary as it is says
    // more. Each result is held to what the walls have swept.
    let made = given.made(true, dec);
    match made {
        Err(why) if why.undecided().is_none() && tilted.met.get() => {
            given.made(false, dec).map_err(|_| why)
        }
        made => made,
    }
}

/// A lump with its walls tilted, and what a result is held to.
struct Given<'a> {
    tilted: &'a Tilted<'a>,
    /// The lump as it was, with no seams beside the walls, and as it is written.
    whole: &'a Solid,
    before: &'a Solid,
    /// Where each face was, and its number in the lump.
    places: &'a [Bounds],
    numbers: &'a [usize],
    /// Whether a round wall has closed to a tip.
    closed: bool,
    /// The round walls that have closed before they begin: the number of each in the
    /// lump, where it would be, and where it was.
    vanished: &'a [(usize, Side, Bounds)],
    /// The way that the neutral plane looks.
    normal: V,
}

impl Given<'_> {
    /// The lump with its walls tilted, and the boxes in which it may differ. "meet" lets
    /// the faces beside a passed one meet before the boundary is cut.
    fn made(&self, meet: bool, dec: &mut Decider) -> Result<(Solid, Vec<Bounds>), Refusal> {
        let Self {
            tilted,
            before,
            places,
            ..
        } = *self;
        let read = tilted.read;
        let own = read.solid;
        let cycle = tilted.cycle(meet, dec)?;
        let after = Read::new(&cycle.solid, dec)?;
        // Nothing differs but beside a chosen face, between its old place and its new.
        let beside: Vec<_> = tilted
            .new
            .iter()
            .map(|(face, (surface, _))| {
                let mut room = places[*face];
                if let Some(k) = cycle.of.iter().position(|f| f == face) {
                    room.join(&after.boxes[k]);
                }
                let room = room.grown(2.0 * tilted.reach + ROUND_JOINT);
                (&own.faces()[*face].surface, surface, room)
            })
            .chain(self.vanished.iter().map(|(face, (surface, _), room)| {
                let old = &self.whole.faces()[*face].surface;
                (old, surface, room.grown(ROUND_JOINT))
            }))
            .collect();
        let within = |x: V| {
            beside.iter().any(|(old, new, room)| {
                if !room.holds(x) {
                    return false;
                }
                // Past the tip that a round wall closes in, all that it went round.
                if let Surface::Cone { f, r, slope } = &***new
                    && self.closed
                    && r + slope * dot(sub(x, f.o), f.z) <= ROUND_JOINT
                {
                    let off = |p: V| {
                        let d = sub(p, f.o);
                        norm(along(d, f.z, -dot(d, f.z)))
                    };
                    return off(x) <= off(old.point(old.foot(x, None).uv)) + ROUND_JOINT;
                }
                let [a, b] = [old, new].map(|s| s.foot(x, None).signed.abs());
                a.max(b) <= dist_of(old, new, x) + ROUND_JOINT
            })
        };
        let breaks = breaks(&cycle, [read, &after], dec)?;
        let made = if breaks.faces.is_empty() {
            let mut made = cycle.solid.clone();
            finish(&mut made, &[], dec)?;
            made
        } else {
            let walls = (0..cycle.of.len()).filter(|k| tilted.new.contains_key(&cycle.of[*k]));
            once_round(&after, &breaks, &walls.collect(), dec)?
        };
        if let Some((_, x)) = crate::round::wedge::differs(before, &made, &within, dec)? {
            return Err(stop(format!(
                "the body would change away from the tilted walls, near {}",
                at(x)
            )));
        }
        let walls = tilted.new.iter().map(|(face, (surface, same))| {
            let old = &own.faces()[*face];
            Wall {
                face: self.numbers[*face],
                places: [(&*old.surface, old.same), (&**surface, *same)],
            }
        });
        let vanished = self.vanished.iter().map(|(face, (surface, same), _)| {
            let old = &self.whole.faces()[*face];
            Wall {
                face: *face,
                places: [(&*old.surface, old.same), (&**surface, *same)],
            }
        });
        let walls: Vec<Wall<'_>> = walls.chain(vanished).collect();
        if let Some(x) = missed(self.whole, &made, &walls, self.normal, dec)? {
            return Err(stop(format!(
                "no body was found in which only what the tilted walls pass has changed, near {}",
                at(x)
            )));
        }
        let rooms = beside.iter().map(|(_, _, room)| *room).collect();
        Ok((made, rooms))
    }
}

/// How far the new place of a wall is from its old one at a point's foot.
fn dist_of(old: &Surface, new: &Surface, x: V) -> f64 {
    let p = old.point(old.foot(x, None).uv);
    let q = new.point(new.foot(x, None).uv);
    dist(p, q)
}

#[cfg(test)]
mod tests {
    use super::*;

    // A plane just under the top of a ring meets it along a curve that goes along
    // one side and back along the other, over the lowered half alone.
    #[test]
    fn a_curve_that_goes_there_and_back_does_not_replace_a_rim() {
        let frame = Frame::new([0.0; 3], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
        let turn = std::f64::consts::TAU;
        let rim = Edge {
            curve: Arc::new(Curve::circle(frame, 8.0)),
            range: [0.0, turn],
            ends: [0, 0],
            tol: 0.0,
        };
        let fitted = |angle: &dyn Fn(f64) -> f64| {
            let of = |s: f64| {
                let a = angle(s);
                Some([8.0 * a.cos(), 8.0 * a.sin(), 0.0])
            };
            let curve = level::fit::<3>(&of, &[0.0, 0.5, 1.0], HOLLOW_FIT, 10).unwrap();
            Run {
                curve: Arc::new(Curve::Spline(curve)),
                from: 0.0,
                to: 1.0,
            }
        };
        assert!(goes_round(&rim, &fitted(&|s| turn * s)));
        assert!(goes_round(&rim, &fitted(&|s| turn * (1.0 - s))));
        assert!(!goes_round(
            &rim,
            &fitted(&|s| 0.25 * turn * (1.0 - (turn * s).cos()))
        ));
    }
}
