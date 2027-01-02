//! Moves a flat face of a binary64 solid along its normal.
//!
//! The face goes to its new plane and its neighbours stay on the surfaces they
//! have. Where the move opens a gap beside a neighbour, the neighbour's own
//! surface is carried on over it as a strip. Where the neighbour stands in the
//! way, the new plane cuts it, and whatever else the new plane meets, where they
//! really are. So a neighbour that the move uses up is no case of its own, and
//! neither is a hole, a pocket or a boss that ends before the move does. The
//! moved face and the strips are one open sheet, and it takes the place of the
//! part of the boundary that holds the face ([`super::boolean::glue`]). This is
//! the face offset of boundary models with its borders found again by
//! intersection (Rossignac and Requicha, "Offsetting operations in solid
//! modelling", 1986; Stroud, "Boundary Representation Modelling Techniques",
//! 2006, on moving the faces of a body, the "tweak").
//!
//! A rounding beside the face touches its plane along a line, so carried on it
//! never reaches the new plane. A rolling ball that touches the moved plane and
//! the other side of the rounding, which stays, is the same ball moved: along
//! the one shift that goes the way of the move and leaves every plane it touches
//! on the other side in place. So the rounding goes along with the face by that
//! shift, with its radius. Roundings that meet at a corner have shifts that
//! differ only along the rounding they share. Where no shift does it, as for a
//! rounding that ends on the opposite face, the rounding stays, and the move is
//! refused unless the new plane cuts it.

use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal, current_operation_work};
use catallax_recipe::{EdgeName, Origin, Role, StepId};

use super::blend::{join_walls, wall_of};
use super::boolean::{Glued, Laid, Sheet, glue, touching};
use super::geom::{
    Curve, Frame, Map, NEAR_AXIS, Node, Patch, Spline, Surface, Uv, V, add, along, cross, dist,
    dot, mul, norm, sub, unit,
};
use super::roots::crossings;
use super::section::{between, has_closed_form, sections};
use super::sheet::{JOINT, shared, slide, unite};
use super::solid::{Edge, Face, Pass, Place, Read, Solid, Use, Vertex, refuse};

/// Refusal code of a move that has no result.
pub(super) const CODE: &str = "direct.move-face";

/// What is said of a face that its sides have closed over.
const CLOSED: &str = "the faces round it close over it and nothing of it is left";

/// Two faces whose normals differ by less than this at an edge go on into each
/// other there: the sine of the angle.
const SMOOTH: f64 = 4e-3;

/// How many times farther than the move a rounding may slide along what it
/// rests on: the two sides meet at six degrees then. A very large arc that
/// goes on from the face at less is no rounding of it, and the face would leave
/// its place sideways.
const SLIDE: f64 = 10.0;

fn at(p: V) -> String {
    format!("({:.2}, {:.2}, {:.2})", p[0], p[1], p[2])
}

fn stop(why: impl Into<String>) -> Refusal {
    refuse(CODE, why)
}

/// What two faces do at an edge, seen from the first.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Contact {
    Smooth,
    /// The second rises on the side the first looks to.
    Hollow,
    /// It falls away from it.
    Sharp,
}

/// What happens beside an edge that the moved part ends at.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Beside {
    /// The neighbour is carried on from the old edge to the new one.
    Carried,
    /// The same with a new wall square to the face, where the neighbour is
    /// another piece of the same flat or goes on from it without a crease and
    /// away from the new plane.
    Wall,
    /// The new face cuts the neighbour.
    Cut,
    /// The new edge lies on the neighbour, which touches the moved rounding.
    On,
}

/// An edge between a face that moves and one that stays.
#[derive(Clone, Copy, Debug)]
struct Rim {
    edge: usize,
    /// The way the moving face goes along it.
    forward: bool,
    own: usize,
    other: usize,
    beside: Beside,
    /// Whether the two faces go on into each other there.
    smooth: bool,
}

/// A surface that a corner stays on, and how far it has been moved.
pub(super) struct Hold {
    surface: Arc<Surface>,
    shift: V,
    /// How far from the surface the corner stays, on the side of its normal.
    rest: f64,
    /// Where the last foot was: the next one is beside it.
    seed: Cell<Option<Uv>>,
}

impl Hold {
    fn new(surface: &Arc<Surface>, shift: V) -> Self {
        Self {
            surface: Arc::clone(surface),
            shift,
            rest: 0.0,
            seed: Cell::new(None),
        }
    }
    /// A surface that a corner stays a distance from.
    pub fn beside(surface: &Arc<Surface>, rest: f64) -> Self {
        Self {
            rest,
            ..Self::new(surface, [0.0; 3])
        }
    }
    fn off(&self, p: V) -> (f64, V) {
        let foot = self.surface.foot(sub(p, self.shift), self.seed.get());
        if matches!(*self.surface, Surface::Patch(_)) {
            self.seed.set(Some(foot.uv));
        }
        (foot.signed - self.rest, foot.normal)
    }
}

/// The point next to a start that is nearest to all of some surfaces, and how
/// far it is off them. Along what they share the point stays where it is, and
/// so it does between two that are nearly level with each other, as long as it
/// can be on both without going far.
pub(super) fn settle(start: V, holds: &[Hold], far: f64) -> (V, f64) {
    let off = |p: V| {
        let all = holds.iter().map(|hold| hold.off(p).0.abs());
        all.fold(0.0, f64::max)
    };
    let mut best = (start, off(start));
    for still in [1e-5, 1e-7, 1e-9] {
        if best.1 <= 1e-10 {
            break;
        }
        let mut p = best.0;
        for _ in 0..40 {
            let mut rows = [[0.0; 3]; 3];
            let mut rhs = [0.0; 3];
            for hold in holds {
                catallax_numbers::tick();
                let (off, n) = hold.off(p);
                for i in 0..3 {
                    rhs[i] -= n[i] * off;
                    for j in 0..3 {
                        rows[i][j] += n[i] * n[j];
                    }
                }
            }
            for (i, row) in rows.iter_mut().enumerate() {
                catallax_numbers::tick();
                row[i] += still;
            }
            let columns = [
                cross(rows[1], rows[2]),
                cross(rows[2], rows[0]),
                cross(rows[0], rows[1]),
            ];
            let det = dot(rows[0], columns[0]);
            if det.abs() <= 0.0 {
                break;
            }
            let step: V =
                std::array::from_fn(|i| (0..3).map(|k| columns[k][i] * rhs[k]).sum::<f64>() / det);
            let long = norm(step);
            p = add(p, mul(step, (far / long.max(1e-300)).min(1.0)));
            if long < 1e-12 {
                break;
            }
        }
        let gap = off(p);
        if gap < 0.1 * best.1 && dist(p, start) <= far {
            best = (p, gap);
        }
    }
    best
}

/// Why a way up a surface goes no farther.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum End {
    /// The surface is level there.
    Level,
    /// It ends there: at its border or at a tip.
    Border,
}

/// A point taken up a surface the steepest way to a height along `up`, and why it ended
/// before that, if it did.
fn rise(surface: &Surface, from: V, up: V, to: f64, wide: f64) -> (V, Option<End>) {
    let mut p = from;
    for _ in 0..64 {
        let left = to - dot(p, up);
        // Much more than the least step below, or the last of the way looks like an end.
        if left <= 1e-6 * wide {
            return (p, None);
        }
        let foot = surface.foot(p, None);
        let along_it = sub(up, mul(foot.normal, dot(foot.normal, up)));
        let slope = norm(along_it);
        let end = if slope < SMOOTH {
            End::Level
        } else {
            End::Border
        };
        if slope < 1e-9 {
            return (p, Some(end));
        }
        let way = mul(along_it, 1.0 / slope);
        // As far as it goes on rising about as it does here.
        let mut step = left / slope;
        loop {
            catallax_numbers::tick();
            if step < 1e-9 * wide {
                return (p, Some(end));
            }
            let q = surface.point(surface.foot(along(p, way, step), Some(foot.uv)).uv);
            if dot(sub(q, p), up) >= 0.5 * step * slope {
                p = q;
                break;
            }
            step *= 0.5;
        }
    }
    (p, Some(End::Level))
}

/// The shortest shift with a given part along each of some directions. `None`
/// where two of them ask for different things.
fn shift(asked: &[(V, f64)], give: f64) -> Option<V> {
    let mut base: Vec<(V, f64)> = Vec::new();
    let told = |base: &[(V, f64)], w: V| -> f64 { base.iter().map(|(q, c)| dot(w, *q) * c).sum() };
    for (w, by) in asked {
        let mut rest = *w;
        for (q, _) in &base {
            rest = along(rest, *q, -dot(rest, *q));
        }
        let long = norm(rest);
        let missing = by - told(&base, *w);
        if long < 2e-2 {
            if missing.abs() > give {
                return None;
            }
            continue;
        }
        base.push((mul(rest, 1.0 / long), missing / long));
    }
    let sum = base.iter().fold([0.0; 3], |sum, (q, c)| along(sum, *q, *c));
    Some(sum)
}

/// The centre of the ball that touches a round surface at a point from inside.
fn centre(surface: &Surface, p: V) -> Option<V> {
    match surface {
        Surface::Sphere { f, .. } => Some(f.o),
        Surface::Cylinder { f, .. } => Some(along(f.o, f.z, dot(sub(p, f.o), f.z))),
        Surface::Torus { f, major, .. } => {
            let l = f.local(p);
            let far = l[0].hypot(l[1]);
            (far > 1e-9).then(|| f.point([l[0] * major / far, l[1] * major / far, 0.0]))
        }
        _ => None,
    }
}

/// The same where the ball touches another surface at the point and nowhere
/// nearer. Along an arc that both share, or beside a tighter one, how far the
/// centre is from the surface does not say that they stay tangent.
fn touch_centre(surface: &Surface, on: &Surface, p: V) -> Option<V> {
    let c = centre(surface, p)?;
    // A file's two faces are off tangent there by up to a degree.
    let off = 5.0 * SMOOTH * dist(c, p) + 1e-6;
    (dist(on.point(on.foot(c, None).uv), p) <= off).then_some(c)
}

/// The axis of a surface that goes round one.
fn axis(surface: &Surface) -> Option<Frame> {
    match surface {
        Surface::Cylinder { f, .. }
        | Surface::Cone { f, .. }
        | Surface::Torus { f, .. }
        | Surface::Revolution { f, .. } => Some(*f),
        _ => None,
    }
}

/// A curve moved without turning.
fn moved_curve(curve: &Curve, by: V) -> Curve {
    still(by).curve(curve)
}

fn still(shift: V) -> Map {
    Map {
        rows: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        shift,
    }
}

/// A cubic through points of a function of the way from 0 to 1.
fn threaded(of: &dyn Fn(f64) -> V, count: usize) -> Curve {
    let step = 1.0 / count as f64;
    let nodes: Vec<Node<3>> = (0..=count)
        .map(|k| {
            let t = k as f64 * step;
            let (a, b) = ((t - 1e-3 * step).max(0.0), (t + 1e-3 * step).min(1.0));
            let d = mul(sub(of(b), of(a)), 1.0 / (b - a));
            Node {
                t,
                p: of(t),
                d: [d, d],
            }
        })
        .collect();
    Curve::Spline(Spline::hermite(&nodes))
}

/// The body with no seam on the faces that go round their surface. A seam
/// bounds nothing, and a strip that carries such a face on has none.
fn unseamed(solid: &Solid) -> Solid {
    let mut out = solid.clone();
    for face in &mut out.faces {
        let round = match &*face.surface {
            Surface::Plane(_) => false,
            Surface::Patch(p) => p.closed().contains(&true),
            _ => true,
        };
        if !round {
            continue;
        }
        super::level::open_seams(solid, face);
    }
    out
}

/// The corners of the least convex outline round some points, against the clock.
fn hull(mut points: Vec<Uv>) -> Vec<Uv> {
    points.sort_by(|a, b| a[0].total_cmp(&b[0]).then(a[1].total_cmp(&b[1])));
    points.dedup();
    let side = |points: &mut dyn Iterator<Item = Uv>| {
        let mut row: Vec<Uv> = Vec::new();
        for p in points {
            while let [.., a, b] = row[..]
                && turns([a, b], p) <= 0.0
            {
                catallax_numbers::tick();
                row.pop();
            }
            row.push(p);
        }
        row.pop();
        row
    };
    let mut out = side(&mut points.iter().copied());
    out.extend(side(&mut points.iter().rev().copied()));
    out
}

/// How far to the left of a line from one point to another a third one is, times
/// the length of the line.
fn turns([a, b]: [Uv; 2], p: Uv) -> f64 {
    (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
}

/// Whether a convex outline holds a point, or passes no farther than `off` by it.
fn holds(outline: &[Uv], p: Uv, off: f64) -> bool {
    let next = outline.iter().cycle().skip(1);
    outline.len() > 2
        && outline
            .iter()
            .zip(next)
            .all(|(a, b)| turns([*a, *b], p) >= -off * (b[0] - a[0]).hypot(b[1] - a[1]))
}

/// What is taken to go along with a face.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Way {
    /// The roundings beside it: faces that go on from it without a crease, a
    /// degree or so counting as none.
    Rounded,
    /// Only what is as close to tangent as it can be.
    Creased,
    /// The rest of the bevel it is a flat of.
    Strip,
}

/// A move of one flat face of a lump.
struct Move<'a> {
    read: &'a Read<'a>,
    face: usize,
    /// The step that names what the move makes.
    step: &'a StepId,
    /// How far, along the outward normal.
    by: f64,
    n: V,
    /// The pieces of the flat that move together: a rounding that touches two of
    /// them cannot follow one alone.
    flats: BTreeSet<usize>,
    /// The faces that move, each with its shift.
    moves: BTreeMap<usize, V>,
    /// The faces that stay, carried on past their borders.
    longer: RefCell<BTreeMap<usize, Arc<Surface>>>,
    /// The faces that move, moved.
    moved: BTreeMap<usize, (Arc<Surface>, bool)>,
    /// The new walls beside other pieces of the same flat, by their edge.
    walls: BTreeMap<usize, Arc<Surface>>,
    as_taken: Way,
    /// Whether that was asked of any edge.
    asked: Cell<bool>,
}

impl<'a> Move<'a> {
    fn new(
        read: &'a Read<'a>,
        (face, step): (usize, &'a StepId),
        by: f64,
        way: Way,
    ) -> Result<Self, Refusal> {
        let Surface::Plane(frame) = &*read.solid.faces[face].surface else {
            return Err(stop("only a flat face can be moved this way"));
        };
        let n = if read.solid.faces[face].same {
            frame.z
        } else {
            mul(frame.z, -1.0)
        };
        let mut own = Self {
            read,
            face,
            step,
            by,
            n,
            flats: BTreeSet::from([face]),
            moves: BTreeMap::from([(face, mul(n, by))]),
            longer: RefCell::default(),
            moved: BTreeMap::new(),
            walls: BTreeMap::new(),
            as_taken: way,
            asked: Cell::new(false),
        };
        match (way, own.strip()) {
            (Way::Strip, Some(strip)) => own.moves = strip,
            (Way::Strip, None) => return Err(stop("the face is no part of a bevel")),
            _ => own.roundings(),
        }
        for (f, by) in &own.moves {
            let surface = still(*by).surface(&read.solid.faces[*f].surface);
            own.moved.insert(*f, (Arc::new(surface.0), surface.1));
        }
        Ok(own)
    }

    fn way(&self, edge: usize, forward: bool, t: f64) -> Option<V> {
        let way = self.read.solid.edges[edge].curve.tangent(t)?;
        Some(if forward { way } else { mul(way, -1.0) })
    }

    fn samples(&self, edge: usize) -> Vec<f64> {
        let e = &self.read.solid.edges[edge];
        let [low, high] = e.range;
        let mut at: Vec<f64> = (0..8)
            .map(|k| low + (high - low) * (f64::from(k) + 0.5) / 8.0)
            .collect();
        // Not at its ends: a corner patch often narrows to a point there, and
        // has no normal.
        let aside = 0.02 * (high - low);
        let inner = e.curve.samples(e.range).into_iter();
        at.extend(inner.filter(|t| *t > low + aside && *t < high - aside));
        at
    }

    /// The other face at an edge and the way this one goes along it. `None` at
    /// a seam.
    fn across(&self, edge: usize, face: usize) -> Option<usize> {
        match self.read.users[edge][..] {
            [(a, _), (b, _)] if a != b => Some(if a == face { b } else { a }),
            _ => None,
        }
    }

    /// What two faces do at an edge. `None` where that changes along it.
    fn contact(&self, edge: usize, forward: bool, a: usize, b: usize) -> Option<Contact> {
        let flat = |f: usize| self.read.solid.faces[f].surface.plane_frame().is_some();
        // Two flats meet at the angle they have. A file's round faces are
        // tangent to what its writer took for that, up to a degree or so.
        let round = !(flat(a) && flat(b));
        let least = if round && self.as_taken != Way::Creased {
            5.0 * SMOOTH
        } else {
            SMOOTH
        };
        let mut seen = [0usize; 3];
        let mut most = 0.0f64;
        for t in self.samples(edge) {
            let p = self.read.solid.edges[edge].curve.point(t);
            let Some(way) = self.way(edge, forward, t) else {
                continue;
            };
            let (m, k) = (self.read.normal(a, p), self.read.normal(b, p));
            let rise = dot(cross(way, k), m);
            most = most.max(rise.abs());
            if round && (SMOOTH..25.0 * SMOOTH).contains(&rise.abs()) {
                self.asked.set(true);
            }
            if rise.abs() >= least {
                seen[if rise > 0.0 { 1 } else { 2 }] += 1;
            } else if dot(m, k) > 0.0 {
                seen[0] += 1;
            } else {
                // The body has no thickness here, or the gap has none.
                return None;
            }
        }
        match seen {
            [_, 0, 0] => Some(Contact::Smooth),
            [some, more, 0] if more > some => Some(Contact::Hollow),
            [some, 0, more] if more > some => Some(Contact::Sharp),
            // To one side and the other of tangent, and never far.
            _ if round && self.as_taken != Way::Creased && most < 25.0 * SMOOTH => {
                Some(Contact::Smooth)
            }
            _ => None,
        }
    }

    /// Whether another face touches the plane of the moved one at an edge or a
    /// corner they share.
    fn touches(&self, other: usize) -> bool {
        let solid = self.read.solid;
        let ends = |face: usize| -> BTreeSet<usize> {
            let uses = solid.faces[face].loops.iter().flatten();
            uses.flat_map(|u| solid.edges[u.edge].ends).collect()
        };
        let own: BTreeSet<usize> = self.flats.iter().flat_map(|f| ends(*f)).collect();
        let mut both = ends(other).into_iter().filter(|v| own.contains(v));
        both.any(|v| {
            let m = self.read.normal(other, solid.vertices[v].p);
            dot(m, self.n) > 0.0 && norm(cross(m, self.n)) < 1e-2
        })
    }

    /// Every use of an edge by a face whose other face goes on from it without
    /// a crease: the edge and that face.
    fn smooth(&self, face: usize) -> Vec<(usize, usize)> {
        let uses = self.read.solid.faces[face].loops.iter().flatten();
        uses.filter_map(|u| {
            let other = self.across(u.edge, face)?;
            let contact = self.contact(u.edge, u.forward, face, other)?;
            (contact == Contact::Smooth).then_some((u.edge, other))
        })
        .collect()
    }

    /// Whether a face lies in the plane of the moved one and looks its way.
    fn level_with(&self, other: usize) -> bool {
        let solid = self.read.solid;
        let planes = [self.face, other].map(|f| solid.faces[f].surface.plane_frame());
        let [Some(own), Some(frame)] = planes else {
            return false;
        };
        dot(self.read.normal(other, frame.o), self.n) > 1.0 - 1e-9
            && dot(sub(frame.o, own.o), self.n).abs() <= 1e-6
    }

    /// Finds the roundings beside the face that go along with it, and the other
    /// pieces of the flat that those roundings touch.
    fn roundings(&mut self) {
        // One that cannot go along stays, and then those beside it have one
        // more face to stay on.
        let mut fixed: BTreeSet<usize> = BTreeSet::new();
        loop {
            catallax_numbers::tick();
            self.flats = BTreeSet::from([self.face]);
            let mut beside: BTreeMap<usize, Vec<(usize, usize)>> = BTreeMap::new();
            let mut next: Vec<usize> = self.smooth(self.face).iter().map(|s| s.1).collect();
            while let Some(face) = next.pop() {
                catallax_numbers::tick();
                let plane = self.read.solid.faces[face].surface.plane_frame();
                if plane.is_some()
                    || fixed.contains(&face)
                    || beside.contains_key(&face)
                    || !self.touches(face)
                {
                    continue;
                }
                let smooth = self.smooth(face);
                for (_, other) in &smooth {
                    catallax_numbers::tick();
                    if self.level_with(*other) && self.flats.insert(*other) {
                        next.extend(self.smooth(*other).iter().map(|s| s.1));
                    }
                }
                next.extend(smooth.iter().map(|s| s.1));
                beside.insert(face, smooth);
            }
            let all = mul(self.n, self.by);
            let mut moves: BTreeMap<usize, V> = self.flats.iter().map(|f| (*f, all)).collect();
            let mut lost = None;
            for (&face, smooth) in &beside {
                // The places where it rests on a face that stays.
                let mut rest: Vec<(usize, V)> = Vec::new();
                for (edge, other) in smooth {
                    catallax_numbers::tick();
                    if self.flats.contains(other) || beside.contains_key(other) {
                        continue;
                    }
                    let e = &self.read.solid.edges[*edge];
                    let at = self.samples(*edge).into_iter();
                    rest.extend(at.map(|t| (*other, e.curve.point(t))));
                }
                let rests = !rest.is_empty();
                let own = self.rolled(face, &rest);
                match own.filter(|own| rests && norm(*own) < SLIDE * self.by.abs()) {
                    Some(own) => {
                        moves.insert(face, own);
                    }
                    None => {
                        lost = Some(face);
                        break;
                    }
                }
            }
            match lost {
                Some(face) => {
                    fixed.insert(face);
                }
                None => {
                    self.moves = moves;
                    self.bevels();
                    return;
                }
            }
        }
    }

    /// The shift of a rounding that keeps it on the moved plane and on what it
    /// rests on, as a ball that rolls does: its centre stays as far from every
    /// such face as it was (Rossignac and Requicha, "Constant-radius blending in
    /// solid modeling", 1984). `None` where no shift does.
    fn rolled(&self, face: usize, rest: &[(usize, V)]) -> Option<V> {
        let solid = self.read.solid;
        let give = 1e-3 * self.by.abs();
        let surface = &solid.faces[face].surface;
        let mut own = [0.0; 3];
        for _ in 0..20 {
            let mut asked = vec![(self.n, self.by)];
            for (other, p) in rest {
                let on = &solid.faces[*other].surface;
                let Some(c) = touch_centre(surface, on, *p) else {
                    asked.push((self.read.normal(*other, *p), 0.0));
                    continue;
                };
                let foot = on.foot(add(c, own), None);
                let gap = on.foot(c, None).signed - foot.signed;
                asked.push((foot.normal, dot(foot.normal, own) + gap));
            }
            let next = shift(&asked, give)?;
            let still = dist(next, own);
            own = next;
            if still <= 1e-12 * (1.0 + norm(own)) {
                break;
            }
            if norm(own) > 100.0 * self.by.abs() {
                return None;
            }
        }
        // It has to rest on all of them, and not only nearly.
        let rests = rest.iter().all(|(other, p)| {
            let on = &solid.faces[*other].surface;
            touch_centre(surface, on, *p).is_none_or(|c| {
                let gap = on.foot(add(c, own), None).signed - on.foot(c, None).signed;
                gap.abs() <= 1e-7 + 1e-9 * self.read.bounds.size()
            })
        });
        rests.then_some(own)
    }

    /// How far the line goes along which a moved rounding rests on a face that
    /// stays: to the foot of its new centre. On a flat that is as far as the
    /// rounding itself.
    fn slid(&self, own: usize, edge: usize, other: usize) -> V {
        let solid = self.read.solid;
        let by = self.moves[&own];
        let e = &solid.edges[edge];
        let p = e.curve.point(e.middle());
        let on = &solid.faces[other].surface;
        let Some(c) = touch_centre(&solid.faces[own].surface, on, p) else {
            return by;
        };
        if on.plane_frame().is_some() {
            return by;
        }
        let place = |c: V| on.point(on.foot(c, None).uv);
        sub(place(add(c, by)), place(c))
    }

    /// A bevel under a rounded corner turns the corner as a cone on the
    /// rounding's axis. The cone goes where the rounding does, and the flat of
    /// the bevel beside the moved face goes with its cones.
    fn bevels(&mut self) {
        let solid = self.read.solid;
        let round: Vec<usize> = self.moves.keys().copied().collect();
        for face in round {
            let by = self.moves[&face];
            let Some(own) = axis(&solid.faces[face].surface) else {
                continue;
            };
            if norm(cross(own.z, by)) <= 0.1 * norm(by) {
                continue;
            }
            for u in solid.faces[face].loops.iter().flatten() {
                let Some(cone) = self.across(u.edge, face) else {
                    continue;
                };
                let same = axis(&solid.faces[cone].surface).is_some_and(|other| {
                    let d = sub(other.o, own.o);
                    norm(cross(other.z, own.z)) <= 1e-6
                        && norm(cross(d, own.z)) <= 1e-5 + 2.0 * solid.edges[u.edge].tol
                });
                if !same || self.moves.contains_key(&cone) {
                    continue;
                }
                self.moves.insert(cone, by);
                for (_, flat) in self.smooth(cone) {
                    catallax_numbers::tick();
                    let Some(frame) = solid.faces[flat].surface.plane_frame() else {
                        continue;
                    };
                    // Along itself it goes nowhere: each end of it does as the
                    // cone there does.
                    let across = dot(frame.z, by);
                    if across.abs() > 1e-6 * norm(by) {
                        self.moves.entry(flat).or_insert(mul(frame.z, across));
                    }
                }
            }
        }
    }

    /// The whole strip of a bevel that the face is a flat of: at a rounded
    /// corner it turns as a cone, and the flats that touch the cone lean as it
    /// does. The offset of a cone is a shift along its axis, and the same shift
    /// is the offset of every such flat. `None` where the face is no part of
    /// one.
    fn strip(&self) -> Option<BTreeMap<usize, V>> {
        let solid = self.read.solid;
        let mut turn: Option<V> = None;
        let mut all = BTreeSet::from([self.face]);
        let mut next = vec![self.face];
        while let Some(face) = next.pop() {
            catallax_numbers::tick();
            for (_, other) in self.smooth(face) {
                if !all.insert(other) {
                    continue;
                }
                match &*solid.faces[other].surface {
                    Surface::Plane(_) => {}
                    Surface::Cone { f, .. } => {
                        if turn.is_some_and(|z| norm(cross(z, f.z)) > 1e-6) {
                            return None;
                        }
                        turn = Some(f.z);
                    }
                    _ => return None,
                }
                next.push(other);
            }
        }
        let z = turn?;
        let lean = dot(self.n, z);
        // A wall with a little draft is no bevel.
        if !(0.2..0.98).contains(&lean.abs()) {
            return None;
        }
        let same = all.iter().all(|f| {
            let p = self.read.points_in(*f);
            p.first()
                .is_some_and(|p| (dot(self.read.normal(*f, *p), z) - lean).abs() <= 1e-3)
        });
        let by = mul(z, self.by / lean);
        same.then(|| all.into_iter().map(|f| (f, by)).collect())
    }

    /// A face that stays, carried on past its borders.
    fn stays(&self, face: usize) -> Arc<Surface> {
        let own = &self.read.solid.faces[face].surface;
        let mut all = self.longer.borrow_mut();
        if let Some(long) = all.get(&face) {
            return Arc::clone(long);
        }
        let by = (4.0 * self.by.abs()).max(0.05 * self.read.bounds.size());
        let Some(long) = own.carried_on(by) else {
            return Arc::clone(own);
        };
        let long = Arc::new(long);
        all.insert(face, Arc::clone(&long));
        long
    }

    fn carried(&self) -> Vec<[Arc<Surface>; 2]> {
        let all = self.longer.borrow();
        let pair = |(face, long): (&usize, &Arc<Surface>)| {
            [
                Arc::clone(&self.read.solid.faces[*face].surface),
                Arc::clone(long),
            ]
        };
        all.iter().map(pair).collect()
    }

    /// The surface beside a rim that stays.
    fn next_to(&self, rim: &Rim) -> Arc<Surface> {
        match self.walls.get(&rim.edge) {
            Some(wall) if rim.beside == Beside::Wall => Arc::clone(wall),
            _ => self.stays(rim.other),
        }
    }

    /// The name of a new wall: the wall along the edge between two faces. It is
    /// no part of the moved face, so it does not take that face's name. It has
    /// none where the two faces have no names to tell them apart.
    fn wall_name(&self, rim: &Rim) -> Vec<Origin> {
        let [a, b] = [rim.own, rim.other].map(|f| &self.read.solid.faces[f].origins);
        let pairs = a.iter().flat_map(|a| b.iter().map(move |b| (a, b)));
        let edge = |(a, b): (&Origin, &Origin)| EdgeName::new(a.clone(), b.clone()).ok();
        let name = |edge| Origin {
            step: self.step.clone(),
            role: Role::Rim { edge },
        };
        pairs.filter_map(edge).map(name).take(1).collect()
    }

    /// The surface square to the face along one of its edges.
    fn upright(&self, edge: usize) -> Option<Surface> {
        let e = &self.read.solid.edges[edge];
        let long = 2.0 * self.by.abs() + 1.0;
        match &*e.curve {
            Curve::Line { o, d } => Frame::new(*o, cross(*d, self.n), Some(*d)).map(Surface::Plane),
            curve if curve.radius().is_some() => {
                let Curve::Ellipse { f, a, .. } = curve else {
                    return None;
                };
                Some(Surface::Cylinder {
                    f: Frame::new(f.o, self.n, Some(f.x))?,
                    r: *a,
                })
            }
            curve => {
                let s = curve.as_spline(e.range)?;
                let row = |by: f64| -> Vec<V> {
                    s.controls.iter().map(|p| along(*p, self.n, by)).collect()
                };
                let (low, high) = (row(-long), row(long));
                let controls = low.into_iter().zip(high).map(|(a, b)| vec![a, b]);
                Some(Surface::Patch(Patch {
                    degree: [s.degree, 1],
                    knots: [s.knots.clone(), vec![-long, -long, long, long]],
                    controls: controls.collect(),
                    weights: s
                        .weights
                        .as_ref()
                        .map(|w| w.iter().map(|w| vec![*w; 2]).collect()),
                    samples: Default::default(),
                }))
            }
        }
    }

    /// What happens beside an edge of a face that moves.
    fn rim(&mut self, own: usize, u: Use) -> Result<Rim, Refusal> {
        let e = self.read.solid.edges[u.edge].clone();
        let middle = e.curve.point(e.middle());
        let other = self
            .across(u.edge, own)
            .ok_or_else(|| stop(format!("the face meets itself near {}", at(middle))))?;
        let contact = self.contact(u.edge, u.forward, own, other).ok_or_else(|| {
            stop(format!(
                "the face runs out into the face next to it near {}",
                at(middle)
            ))
        })?;
        let shift = self.moves[&own];
        // The way from the edge into the other face.
        let into = |t: f64| -> Option<V> {
            let p = e.curve.point(t);
            unit(cross(
                self.read.normal(other, p),
                mul(self.way(u.edge, u.forward, t)?, -1.0),
            ))
        };
        let flat = matches!(*self.read.solid.faces[other].surface, Surface::Plane(_));
        let beside = if contact == Contact::Smooth {
            // A step into the other face tells which side of the plane it goes
            // on to, or which way the moved rounding goes on it.
            let long = e.curve.length(e.range).max(1e-6);
            let flats = self.flats.contains(&own);
            let mut side = 0.0f64;
            for t in self.samples(u.edge) {
                let (p, Some(into)) = (e.curve.point(t), into(t)) else {
                    continue;
                };
                side += if flats {
                    let step = (0.05 * long).min(0.5 * self.by.abs()).max(1e-3);
                    let surface = &self.read.solid.faces[other].surface;
                    let q = surface.point(surface.foot(along(p, into, step), None).uv);
                    dot(sub(q, p), self.n) * self.by
                } else {
                    dot(shift, into)
                };
            }
            if flats && (flat || side <= 0.0) {
                // Its surface never comes to the new plane, so the face takes a
                // wall of its own with it.
                let wall = self.upright(u.edge).ok_or_else(|| {
                    stop(format!(
                        "no wall can be put along the edge near {}",
                        at(middle)
                    ))
                })?;
                self.walls.insert(u.edge, Arc::new(wall));
                Beside::Wall
            } else {
                match (flats, side > 0.0) {
                    (true, _) => Beside::Cut,
                    (false, true) => Beside::On,
                    (false, false) => Beside::Carried,
                }
            }
        } else {
            // How far the moving face goes along its own normal.
            let far = self.samples(u.edge).into_iter().map(|t| {
                let p = e.curve.point(t);
                dot(shift, self.read.normal(own, p))
            });
            let far = far.fold(0.0f64, |a, b| if b.abs() > a.abs() { b } else { a });
            if (contact == Contact::Hollow) == (far > 0.0) {
                Beside::Cut
            } else if self.flats.contains(&own) && !self.reaches(&e, other) {
                if self.closes(u, own, other) {
                    return Err(stop(CLOSED));
                }
                // It bends away before it comes to the new plane.
                let wall = self.upright(u.edge).ok_or_else(|| {
                    stop(format!(
                        "no wall can be put along the edge near {}",
                        at(middle)
                    ))
                })?;
                self.walls.insert(u.edge, Arc::new(wall));
                Beside::Wall
            } else {
                Beside::Carried
            }
        };
        Ok(Rim {
            smooth: contact == Contact::Smooth,
            edge: u.edge,
            forward: u.forward,
            own,
            other,
            beside,
        })
    }

    /// The borders of what moves, each a row of rims one after another.
    fn borders(&mut self) -> Result<Vec<Vec<Rim>>, Refusal> {
        let solid = self.read.solid;
        // Each place in a boundary of a face that moves, by its use.
        let mut place: BTreeMap<(usize, bool), [usize; 3]> = BTreeMap::new();
        for face in self.moves.keys() {
            for (i, row) in solid.faces[*face].loops.iter().enumerate() {
                for (k, u) in row.iter().enumerate() {
                    catallax_numbers::tick();
                    place.insert((u.edge, u.forward), [*face, i, k]);
                }
            }
        }
        let mut left: BTreeSet<(usize, bool)> = place
            .keys()
            .filter(|(edge, forward)| !place.contains_key(&(*edge, !forward)))
            .copied()
            .collect();
        let mut out = Vec::new();
        while let Some(&first) = left.iter().next() {
            catallax_numbers::tick();
            let mut row = Vec::new();
            let mut now = first;
            loop {
                catallax_numbers::tick();
                left.remove(&now);
                let [face, i, k] = place[&now];
                let u = Use {
                    edge: now.0,
                    forward: now.1,
                };
                row.push(self.rim(face, u)?);
                // The next one in the same boundary, or past the edges that
                // two moving faces share.
                let step = |[face, i, k]: [usize; 3]| {
                    let row = &solid.faces[face].loops[i];
                    let u = row[(k + 1) % row.len()];
                    (u.edge, u.forward)
                };
                let mut on = step([face, i, k]);
                for _ in 0..64 {
                    let Some(twin) = place.get(&(on.0, !on.1)) else {
                        break;
                    };
                    on = step(*twin);
                }
                now = on;
                if now == first {
                    break;
                }
                if !left.contains(&now) {
                    return Err(stop("the edges round the face do not follow each other"));
                }
            }
            out.push(row);
        }
        Ok(out)
    }

    /// The border of a face that stays, from a corner of the moved face up to
    /// the new plane. The face is there already on its side of that border, so
    /// what is to be carried on ends at it, however many edges it has and
    /// whatever stands along them. `None` where the border goes the other way,
    /// or never comes to the plane.
    fn chain(
        &self,
        v: usize,
        rim: &Rim,
        last: bool,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Step>>, Refusal> {
        let solid = self.read.solid;
        if rim.beside != Beside::Carried {
            return Ok(None);
        }
        let mut rows = solid.faces[rim.other].loops.iter();
        let found = rows.find_map(|row| {
            let at = row
                .iter()
                .position(|u| u.edge == rim.edge && u.forward != rim.forward)?;
            Some((row, at))
        });
        let Some((row, at)) = found else {
            return Ok(None);
        };
        let start = solid.vertices[v].p;
        let up = |p: V| dot(sub(p, start), self.n) / self.by;
        let plane = &self.moved[&self.face].0;
        let mut out = Vec::new();
        for k in 1..row.len().min(64) {
            // The other face goes along the rim against the moved one.
            let u = if last {
                back(row[(at + row.len() - k) % row.len()])
            } else {
                row[(at + k) % row.len()]
            };
            let e = &solid.edges[u.edge];
            let run = Run::of(e, u.forward);
            let loose = 1e-7 + e.tol;
            let found = crossings(&e.curve, e.range, plane, loose, dec)?;
            let first = found
                .iter()
                .map(|hit| hit.t)
                .min_by(|a, b| (a - run.from).abs().total_cmp(&(b - run.from).abs()));
            let to = first.unwrap_or(run.to);
            let middle = up(e.curve.point(0.5 * (run.from + to)));
            if middle * self.by.abs() < -10.0 * loose
                || k == 1 && middle * self.by.abs() <= 10.0 * loose
            {
                return Ok(None);
            }
            out.push(Step {
                edge: u.edge,
                from: run.from,
                to,
                end: first.is_none().then(|| solid.run(u)[1]),
            });
            if first.is_some() {
                return Ok(Some(out));
            }
        }
        Ok(None)
    }

    /// How loose an imported edge or corner may be and still be followed.
    fn give(&self) -> f64 {
        JOINT + 4.0 * self.read.solid.tolerance()
    }

    /// How far a corner may go in all.
    fn far(&self) -> f64 {
        (200.0 * self.by.abs()).max(self.read.bounds.size())
    }

    /// The moved plane at a share of the way, as a surface that holds a corner.
    fn plane_at(&self, share: f64) -> Hold {
        let surface = &self.read.solid.faces[self.face].surface;
        Hold::new(surface, mul(self.n, share * self.by))
    }

    /// Whether a face that stays, carried on, comes to the new plane all along
    /// an edge.
    fn reaches(&self, e: &Edge, other: usize) -> bool {
        let surface = self.stays(other);
        [0.02, 0.5, 0.98].into_iter().all(|s| {
            let mut p = e.curve.point(e.range[0] + s * (e.range[1] - e.range[0]));
            let mut off = f64::INFINITY;
            for k in 1..=STEPS {
                let holds = [
                    self.plane_at(f64::from(k) / f64::from(STEPS)),
                    Hold::new(&surface, [0.0; 3]),
                ];
                (p, off) = settle(p, &holds, self.far());
            }
            off <= 1e-6 + e.tol && !surface.foot(p, None).border
        })
    }

    /// Whether a side of a flat, followed up its own surface, draws together to a point
    /// before it comes to the new plane. Then the side has closed over the face, and no
    /// wall can stand in for it. A hole in the face that ends in a round top is
    /// left out: it closes over no face, and may go on as a wall.
    ///
    /// Some points of the edge go up the steepest way. The side has closed where all of
    /// them have changed places, as on a cone past its tip, or where all have come to an
    /// end next to each other. One that bends away ends as wide as it is there.
    fn closes(&self, u: Use, own: usize, other: usize) -> bool {
        if self.read.solid.faces[other].surface.plane_frame().is_some() {
            return false;
        }
        const RISES: i32 = 16;
        let surface = self.stays(other);
        let e = &self.read.solid.edges[u.edge];
        let up = mul(self.n, self.by.signum());
        let ts = [1.0, 5.0, 9.0, 13.0].map(|k| e.range[0] + (e.range[1] - e.range[0]) * k / 16.0);
        let starts = ts.map(|t| e.curve.point(t));
        let middle = mul(starts.into_iter().fold([0.0; 3], add), 0.25);
        let around: f64 = (ts.iter().zip(starts))
            .filter_map(|(t, p)| {
                let into = cross(self.read.normal(own, p), self.way(u.edge, u.forward, *t)?);
                Some(dot(into, sub(middle, p)))
            })
            .sum();
        let pairs = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
        let apart = |at: &[V; 4]| pairs.map(|(a, b)| sub(at[a], at[b]));
        let widest = |all: &[V; 6]| all.iter().map(|v| norm(*v)).fold(0.0, f64::max);
        let first = apart(&starts);
        let mut at = starts;
        let mut ends = [None; 4];
        for k in 1..=RISES {
            let height = self.by.abs() * f64::from(k) / f64::from(RISES);
            for i in 0..4 {
                if ends[i].is_none() {
                    let to = height + dot(starts[i], up);
                    (at[i], ends[i]) = rise(&surface, at[i], up, to, widest(&first));
                }
            }
            let now = apart(&at);
            let turned = now.iter().zip(&first).all(|(a, b)| dot(*a, *b) <= 0.0);
            let together = ends.iter().all(Option::is_some)
                && widest(&now) <= 2.0 * NEAR_AXIS * widest(&first);
            if turned || together {
                let level = ends.iter().all(|end| *end == Some(End::Level));
                return around > 0.0 || !level;
            }
        }
        false
    }

    /// Whether a side of what moves closes before the new plane.
    fn closed(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        for own in &self.flats {
            for u in self.read.solid.faces[*own].loops.iter().flatten() {
                let Some(other) = self.across(u.edge, *own) else {
                    continue;
                };
                if self.moves.contains_key(&other) {
                    continue;
                }
                dec.charge_work(256)?;
                // One that the new plane cuts goes the other way.
                let contact = self.contact(u.edge, u.forward, *own, other);
                let carried = if self.by > 0.0 {
                    Contact::Sharp
                } else {
                    Contact::Hollow
                };
                if contact == Some(carried) && self.closes(*u, *own, other) {
                    return Ok(true);
                }
            }
        }
        Ok(false)
    }

    /// The faces that move and have a corner.
    fn members(&self, v: usize) -> Vec<usize> {
        let solid = self.read.solid;
        let has = |face: &usize| {
            let mut uses = solid.faces[*face].loops.iter().flatten();
            uses.any(|u| solid.edges[u.edge].ends.contains(&v))
        };
        self.moves.keys().copied().filter(has).collect()
    }

    /// The shift of a corner. Where a rounding ends at it, that is the
    /// rounding's own: at the corner it is level with the flat, and its normal
    /// there does not show that it also goes along the face it rests on. A
    /// rounding between others has the longest, and theirs differ from it only
    /// along themselves.
    fn lead(&self, v: usize) -> V {
        let longest = self
            .members(v)
            .into_iter()
            .filter(|face| !self.flats.contains(face))
            .map(|face| self.moves[&face])
            .max_by(|a, b| norm(*a).total_cmp(&norm(*b)));
        longest.unwrap_or(mul(self.n, self.by))
    }

    /// Where a corner of the border goes, as shares of the way with the place.
    fn track(
        &self,
        v: usize,
        rims: [&Rim; 2],
        dec: &mut Decider,
    ) -> Result<Vec<(f64, V)>, Refusal> {
        let solid = self.read.solid;
        let start = solid.vertices[v].p;
        let lost = || {
            stop(format!(
                "the faces round the corner {} do not meet again",
                at(start)
            ))
        };
        // The border of a rounding on the face it touches goes where the
        // rounding does, and the corner is on it. Beside it the two faces are
        // level with each other, and say nothing of where along them it is.
        let round = |rim: &&Rim| rim.smooth && !self.flats.contains(&rim.own);
        if let Some(k) = rims.iter().position(round) {
            let (rim, other) = (rims[k], rims[1 - k]);
            let old = Run::of(&solid.edges[rim.edge], rim.forward);
            let by = self.slid(rim.own, rim.edge, rim.other);
            let curve = moved_curve(&old.curve, by);
            let t = if k == 0 { old.to } else { old.from };
            let p = curve.point(t);
            let hold = Hold::new(&self.next_to(other), [0.0; 3]);
            let loose = 1e-7 + 2.0 * solid.edges[other.edge].tol;
            if hold.off(p).0.abs() <= loose || round(&other) {
                return Ok(vec![(0.0, start), (1.0, p)]);
            }
            let far = 4.0 * norm(self.moves[&rim.own]);
            let t = slide(&curve, t, far, &|q| hold.off(q)).ok_or_else(lost)?;
            return Ok(vec![(0.0, start), (1.0, curve.point(t))]);
        }
        // Beside a face that cuts, a face that is carried on may already go up
        // to the new plane, and the corner is where its border comes there.
        for k in 0..2 {
            if carries(rims[k])
                && rims[1 - k].beside == Beside::Cut
                && let Some(steps) = self.chain(v, rims[k], k == 0, dec)?
                && let Some(step) = steps.last()
            {
                let end = solid.edges[step.edge].curve.point(step.to);
                return Ok(vec![(0.0, start), (1.0, end)]);
            }
        }
        self.climb(start, 0.0, Some(v), rims)
    }

    /// The way of a corner between two faces that stay, from a place on it at a
    /// share of the way to the end.
    fn climb(
        &self,
        start: V,
        from: f64,
        v: Option<usize>,
        rims: [&Rim; 2],
    ) -> Result<Vec<(f64, V)>, Refusal> {
        let solid = self.read.solid;
        let members = v.map_or_else(Vec::new, |v| self.members(v));
        let lead = v.map_or(mul(self.n, self.by), |v| self.lead(v));
        let sides = rims.map(|rim| self.next_to(rim));
        let mut out = vec![(from, start)];
        let mut p = start;
        for k in 1..=STEPS {
            let part = from + (1.0 - from) * share(k);
            let round = members.iter().filter(|f| !self.flats.contains(f));
            let mut holds: Vec<Hold> = round
                .map(|f| Hold::new(&solid.faces[*f].surface, mul(self.moves[f], part)))
                .collect();
            if v.is_none() || members.iter().any(|f| self.flats.contains(f)) {
                holds.push(self.plane_at(part));
            }
            holds.extend(sides.iter().map(|s| Hold::new(s, [0.0; 3])));
            let next = add(p, mul(lead, (1.0 - from) * share(1)));
            let (q, off) = settle(next, &holds, self.far());
            if off > self.give() {
                return Err(stop(format!(
                    "the faces round the corner {} do not meet again",
                    at(start)
                )));
            }
            p = q;
            out.push((part, p));
        }
        Ok(out)
    }
}

/// A part of an edge of the body, gone along one way.
struct Step {
    edge: usize,
    from: f64,
    to: f64,
    /// The corner it ends at, where it is not the new plane that ends it.
    end: Option<usize>,
}

/// In how many steps a corner is followed.
pub(super) const STEPS: i32 = 8;

pub(super) fn share(k: i32) -> f64 {
    f64::from(k) / f64::from(STEPS)
}

/// An edge where it is now: its curve and the parameters at the start and the
/// end of the way the moved face goes along it.
#[derive(Clone)]
pub(super) struct Run {
    pub curve: Arc<Curve>,
    pub from: f64,
    pub to: f64,
}

impl Run {
    pub fn of(e: &Edge, forward: bool) -> Self {
        let [from, to] = if forward {
            e.range
        } else {
            [e.range[1], e.range[0]]
        };
        Self {
            curve: Arc::clone(&e.curve),
            from,
            to,
        }
    }
    fn turned(&self) -> Self {
        Self {
            curve: Arc::clone(&self.curve),
            from: self.to,
            to: self.from,
        }
    }
    fn way(&self) -> f64 {
        (self.to - self.from).signum()
    }
    /// The parameter a length past the end, or before the start.
    fn past(&self, end: bool, by: f64) -> f64 {
        let t = if end { self.to } else { self.from };
        let speed = norm(self.curve.at(t).1).max(1e-12);
        t + self.way() * by / speed * if end { 1.0 } else { -1.0 }
    }
}

/// The face on the other side of an edge that is placed anew.
enum Other {
    Stays(Arc<Surface>),
    Moves(usize),
}

/// An edge, or some one after another on one curve, that is placed anew.
pub(super) struct Old {
    pub run: Run,
    pub tol: f64,
    pub closed: bool,
}

impl Old {
    pub fn middle(&self) -> f64 {
        0.5 * (self.run.from + self.run.to)
    }
    fn samples(&self) -> Vec<f64> {
        let [from, to] = [self.run.from, self.run.to];
        let mut at: Vec<f64> = (0..8)
            .map(|k| from + (to - from) * (f64::from(k) + 0.5) / 8.0)
            .collect();
        at.extend(self.run.curve.samples([from.min(to), from.max(to)]));
        at
    }
}

/// The curve that two surfaces share in the new place of an old edge, from one of
/// its new ends to the other, by way of a point beside the middle. A closed one
/// is looked for as far round the old one as `room` says and starts within
/// `give` of its corner. `None` where they share none.
pub(super) fn anew(
    own: &Surface,
    other: &Surface,
    old: &Old,
    ends: [V; 2],
    near: V,
    [room, give]: [f64; 2],
    dec: &mut Decider,
) -> Result<Option<Run>, Refusal> {
    let mut place = super::geom::Bounds::EMPTY;
    if old.closed {
        for t in &old.samples() {
            place.take(old.run.curve.point(*t));
        }
        place.take(near);
        place.take(ends[0]);
        let place = place.grown(room + 0.5 * place.size());
        let found = sections(own, other, &place, &[], dec)?.curves;
        let best = found
            .into_iter()
            .filter(|s| s.closed)
            .map(|s| {
                let t = s.curve.project(ends[0], 0.5 * (s.range[0] + s.range[1]));
                (dist(s.curve.point(t), ends[0]), t, s)
            })
            .min_by(|a, b| a.0.total_cmp(&b.0));
        let Some((_, t, s)) = best.filter(|best| best.0 <= give) else {
            return Ok(None);
        };
        let turn = s.range[1] - s.range[0];
        let (next, start) = match s.curve {
            Curve::Spline(c) => {
                let [low, high] = c.domain();
                let inside = t > low + 1e-9 * turn && t < high - 1e-9 * turn;
                let c = if inside { c.rolled(t) } else { c };
                let start = c.domain()[0];
                (Curve::Spline(c), start)
            }
            next => (next, t),
        };
        let same = next
            .tangent(next.project(near, start))
            .zip(old.run.curve.tangent(old.middle()))
            .is_none_or(|(a, b)| dot(a, b) > 0.0);
        let run = if same == (old.run.to > old.run.from) {
            [start, start + turn]
        } else {
            [start + turn, start]
        };
        return Ok(Some(Run {
            curve: Arc::new(next),
            from: run[0],
            to: run[1],
        }));
    }
    for p in [ends[0], ends[1], near] {
        place.take(p);
    }
    let place = place.grown(0.5 * place.size() + 1e-3);
    let mut found = None;
    if has_closed_form(own, other, &place) {
        found = shared(own, other, ends, near, dec)?.map(|(curve, range, turned)| {
            let [a, b] = if turned { [range[1], range[0]] } else { range };
            (curve, a, b)
        });
    }
    if found.is_none() {
        found = between(own, other, ends, near, dec)?.map(|s| (s.curve, s.range[0], s.range[1]));
    }
    Ok(found.map(|(curve, from, to)| Run {
        curve: Arc::new(curve),
        from,
        to,
    }))
}

/// Rims one after another beside one face, with one new edge.
struct Span {
    rims: Vec<Rim>,
    /// The new edge, or none where it is cut by the body or has shrunk away.
    top: Option<(Use, Run)>,
}

/// A line between two spans, from a corner of the sheet to the next one up.
struct Rail {
    /// The span before it and the span after it.
    between: [usize; 2],
    ends: [usize; 2],
    path: Vec<(f64, V)>,
    /// The corner of the body it starts at, if it does.
    from: Option<usize>,
    /// Whether an edge that shrank away ends it.
    met: bool,
    made: Option<Use>,
}

/// A border of what moves, as it goes from the old place to the new one.
struct Ring {
    spans: Vec<Span>,
    rails: Vec<Rail>,
    /// Whether one face is beside all of it.
    one: bool,
}

/// Where a corner between two spans stands while the border goes up.
struct Corner {
    at: usize,
    from: Option<usize>,
    path: Vec<(f64, V)>,
    met: bool,
}

impl Corner {
    fn end(&self) -> V {
        self.path[self.path.len() - 1].1
    }
    fn place(&self, h: f64) -> V {
        let k = self.path.iter().position(|(own, _)| *own >= h);
        match k {
            Some(0) => self.path[0].1,
            Some(k) => {
                let ((a, p), (b, q)) = (self.path[k - 1], self.path[k]);
                add(p, mul(sub(q, p), (h - a) / (b - a).max(1e-12)))
            }
            None => self.end(),
        }
    }
}

/// The sheet as it is made.
struct Build<'a, 'b> {
    of: &'a Move<'b>,
    out: Solid,
    /// The corners of the body that the sheet has too.
    old: BTreeMap<usize, usize>,
    /// Where the corners inside the moved part went.
    inner: BTreeMap<usize, usize>,
    /// The new edges by the old ones.
    edges: BTreeMap<usize, (usize, Run)>,
    laid: Vec<Laid>,
    /// The old edge that each of those is the new place of.
    laid_for: Vec<usize>,
    /// Edges that carry a moved rounding's border on past a face that cuts it,
    /// each with the old edge it goes on from.
    tails: Vec<(usize, Use)>,
    /// The same by the old edge and the corner, each going away from it, with
    /// its end.
    shared: BTreeMap<(usize, usize), (Use, usize)>,
    /// Borders that hang over past what cuts the sheet.
    loose: BTreeSet<usize>,
    /// How many times farther out a hanging border goes between its ends than
    /// at them.
    more: f64,
    on: BTreeSet<usize>,
    settled: Vec<[Arc<Surface>; 2]>,
    /// Strips of faces that stay.
    strips: Vec<usize>,
}

fn back(u: Use) -> Use {
    Use {
        edge: u.edge,
        forward: !u.forward,
    }
}

fn carries(rim: &Rim) -> bool {
    matches!(rim.beside, Beside::Carried | Beside::Wall)
}

impl Move<'_> {
    /// The sheet that takes the place of what moves. `wide` is how far the new
    /// plane goes on past the face where the body cuts it.
    fn sheet(
        &mut self,
        wide: f64,
        more: f64,
        dec: &mut Decider,
    ) -> Result<(Sheet, Vec<usize>), Refusal> {
        let borders = self.borders()?;
        let whole = borders
            .iter()
            .flatten()
            .all(|rim| rim.beside != Beside::Cut);
        let solid = self.read.solid;
        let own = &*self;
        let mut build = Build {
            of: own,
            out: Solid::default(),
            old: BTreeMap::new(),
            inner: BTreeMap::new(),
            edges: BTreeMap::new(),
            laid: Vec::new(),
            laid_for: Vec::new(),
            tails: Vec::new(),
            shared: BTreeMap::new(),
            loose: BTreeSet::new(),
            more,
            on: BTreeSet::new(),
            settled: Vec::new(),
            strips: Vec::new(),
        };
        let mut rings = Vec::with_capacity(borders.len());
        for rims in borders {
            rings.push(build.ring(rims, dec)?);
        }
        // The edges between two faces that move.
        for face in own.moves.keys() {
            for u in solid.faces[*face].loops.iter().flatten() {
                let Some(other) = own.across(u.edge, *face) else {
                    return Err(stop("a rounded face next to it closes on itself"));
                };
                if !own.moves.contains_key(&other) || build.edges.contains_key(&u.edge) {
                    continue;
                }
                let e = &solid.edges[u.edge];
                let ends = e.ends.map(|v| {
                    if let Some(at) = build.inner.get(&v) {
                        return *at;
                    }
                    let at = build.vertex(add(solid.vertices[v].p, own.lead(v)), 0.0);
                    build.inner.insert(v, at);
                    at
                });
                let points = ends.map(|v| build.out.vertices[v].p);
                let old = Old {
                    run: Run::of(e, true),
                    tol: e.tol,
                    closed: e.ends[0] == e.ends[1],
                };
                let run = build.placed(&old, *face, Other::Moves(other), points, dec)?;
                let new = build.edge(&run, ends, 0.0);
                build.edges.insert(u.edge, (new.edge, run));
            }
        }
        for ring in &mut rings {
            build.strips(ring, dec)?;
        }
        for face in own.moves.keys() {
            build.moved_face(*face, &rings, wide)?;
        }
        // A flat and a rounding end on each other as far as either goes: what
        // cuts them both off cuts their border too.
        for k in 0..build.laid.len() {
            let Laid { face, .. } = build.laid[k];
            let old = build.laid_for[k];
            for (_, u) in build.tails.iter().filter(|(edge, _)| *edge == old) {
                build.laid.push(Laid {
                    edge: u.edge,
                    face,
                    forward: !u.forward,
                });
            }
        }
        let sheet = Sheet {
            solid: build.out,
            adds: own.by > 0.0,
            reach: own.by.abs(),
            settled: build.settled,
            carried: own.carried(),
            on: build.on,
            gone: Vec::new(),
            faces: own.moves.keys().copied().collect(),
            laid: build.laid,
            loose: build.loose,
            touching: own.touching(),
            whole,
        };
        Ok((sheet, build.strips))
    }

    /// The heights that the move passes, counted the way back to the old face:
    /// how high a point is over it, below zero on the way, and the two ends.
    fn way_back(&self) -> (impl Fn(V) -> f64 + '_, [f64; 2]) {
        let start = match &*self.read.solid.faces[self.face].surface {
            Surface::Plane(frame) => frame.o,
            _ => [0.0; 3],
        };
        let back = -self.by.signum();
        let [low, high] = self.heights();
        let ends = if back > 0.0 {
            [low, high]
        } else {
            [-high, -low]
        };
        (move |p: V| back * dot(sub(p, start), self.n), ends)
    }

    /// The least that a face looks the way of the moved one, from a point of it
    /// up the steepest way as far as the face goes.
    fn least_up(&self, face: usize, from: V) -> f64 {
        let surface = &self.read.solid.faces[face].surface;
        let back = mul(self.n, -self.by.signum());
        let step = self.read.boxes[face].size() / 32.0;
        let (mut p, mut least) = (from, f64::INFINITY);
        for _ in 0..48 {
            let m = self.read.normal(face, p);
            least = least.min(dot(m, self.n));
            let Some(up) = unit(sub(back, mul(m, dot(m, back)))) else {
                break;
            };
            let q = surface.point(surface.foot(along(p, up, step), None).uv);
            if dot(sub(q, p), back) <= 1e-6 * step || self.read.beside(face, q, 1e-6) == Place::Out
            {
                break;
            }
            p = q;
        }
        least
    }

    /// The faces that the way down from the moved face leads over, and those
    /// next to what moves.
    ///
    /// From the face the boundary of what stands apart falls away: over its top
    /// edge to a bevel, from there to a wall, and it never turns out again. Where
    /// it does, over a hollow edge or on to a face that looks more the way of the
    /// move than what led there, the ground begins that all of it stands on. Two
    /// faces are compared where they meet: one rounding is level at its top and
    /// upright at its foot, and so is the next one round a corner. A hollow
    /// rounding at the foot is still part of the wall it goes on from. As the
    /// face goes out the same is asked of the gap over it, where hollow and sharp
    /// change places.
    fn flanks(&self, dec: &mut Decider) -> Result<[BTreeSet<usize>; 2], Refusal> {
        let solid = self.read.solid;
        let falls = if self.by < 0.0 {
            Contact::Sharp
        } else {
            Contact::Hollow
        };
        let looks = |face: usize, p: V| dot(self.read.normal(face, p), self.n);
        let (height, [low, _]) = self.way_back();
        let mut own: BTreeSet<usize> = self.moves.keys().copied().collect();
        let mut beside = own.clone();
        // The most that each may still look the way of the move.
        let mut most: BTreeMap<usize, f64> = own.iter().map(|face| (*face, 1.0)).collect();
        let mut next: Vec<usize> = own.iter().copied().collect();
        while let Some(face) = next.pop() {
            let limit = most[&face];
            let first = self.moves.contains_key(&face);
            for u in solid.faces[face].loops.iter().flatten() {
                let Some(other) = self.across(u.edge, face) else {
                    continue;
                };
                let flat = solid.faces[other].surface.plane_frame();
                if self.moves.contains_key(&other)
                    || flat.is_some_and(|frame| looks(other, frame.o) > 1.0 - 1e-6)
                {
                    continue;
                }
                if first {
                    own.insert(other);
                    beside.insert(other);
                }
                // Where the move comes to the edge.
                let e = &solid.edges[u.edge];
                let mut at = self.samples(u.edge);
                let long = e.range[1] - e.range[0];
                at.extend([0.002, 0.02, 0.98, 0.998].map(|s| e.range[0] + s * long));
                let edge: Vec<V> = at.into_iter().map(|t| e.curve.point(t)).collect();
                let edge: Vec<V> = edge.into_iter().filter(|p| height(*p) >= low).collect();
                if edge.is_empty() {
                    continue;
                }
                let contact = self.contact(u.edge, u.forward, face, other);
                let give = match contact {
                    // Two faces that go on into each other do so to a degree.
                    Some(Contact::Smooth) => 5.0 * SMOOTH,
                    Some(own) if own == falls => 1e-3,
                    _ => continue,
                };
                dec.charge_work(4 * edge.len() as u64)?;
                let mut all: Vec<(f64, V)> = edge.iter().map(|p| (looks(other, *p), *p)).collect();
                all.sort_by(|a, b| b.0.total_cmp(&a.0));
                // The places where the other one looks out the most tell.
                let turns_out = all
                    .iter()
                    .take(4)
                    .any(|(m, p)| *m > give && *m > limit.min(self.least_up(face, *p)) + give);
                if turns_out {
                    continue;
                }
                let least = all[0].0.min(limit);
                if !first {
                    // The foot of a wall starts at the wall and goes down from it.
                    let mut points = self.read.points_in(other);
                    for u in solid.faces[other].loops.iter().flatten() {
                        catallax_numbers::tick();
                        let e = &solid.edges[u.edge];
                        points.extend(self.samples(u.edge).into_iter().map(|t| e.curve.point(t)));
                    }
                    let top = edge.iter().map(|p| height(*p)).fold(f64::MIN, f64::max);
                    let room = 1e-3 * (1.0 + e.curve.length(e.range));
                    let rises = |p: &V| looks(other, *p) > least + give && height(*p) > top + room;
                    if points.iter().any(rises) {
                        continue;
                    }
                }
                own.insert(other);
                if most.get(&other).is_none_or(|known| least > known + 1e-9) {
                    most.insert(other, least);
                    next.push(other);
                }
            }
        }
        Ok([own, beside])
    }

    /// A face with nothing but its border: a hole in it is no end of it.
    fn filled(&self, face: usize) -> Face {
        let solid = self.read.solid;
        let own = &solid.faces[face];
        let whole = |loops: Vec<Vec<Use>>| Face {
            loops,
            ..own.clone()
        };
        if own.loops.len() < 2 {
            return own.clone();
        }
        if own.surface.plane_frame().is_some() {
            let outer = super::write::outer_loop(solid, face);
            return whole(outer.map_or_else(Vec::new, |k| vec![own.loops[k].clone()]));
        }
        // In the parameters a border that goes round the surface does not come
        // back to where it began, and a hole does.
        let periods = own.surface.periods();
        let mut round = Vec::new();
        let mut best: Option<(f64, usize)> = None;
        for (k, row) in own.loops.iter().enumerate() {
            let mut seed: Option<Uv> = None;
            let (mut total, mut area) = ([0.0f64; 2], 0.0f64);
            let first = row.first().map(|u| solid.run(*u)[0]);
            let ends = first.map(|v| solid.vertices[v].p);
            let mut points: Vec<V> = Vec::new();
            for u in row {
                let own = &self.read.chords[u.edge].p;
                if u.forward {
                    points.extend(own);
                } else {
                    points.extend(own.iter().rev());
                }
            }
            points.extend(ends);
            for p in points {
                let uv = own.surface.foot(p, seed).uv;
                if let Some(old) = seed {
                    let step: [f64; 2] = std::array::from_fn(|i| {
                        let d = uv[i] - old[i];
                        periods[i].map_or(d, |turn| d - turn * (d / turn).round())
                    });
                    area += total[0] * step[1] - total[1] * step[0];
                    total = [total[0] + step[0], total[1] + step[1]];
                }
                seed = Some(uv);
            }
            let turns = |i: usize| periods[i].is_some_and(|turn| total[i].abs() > 0.5 * turn);
            if turns(0) || turns(1) {
                round.push(k);
            } else if best.is_none_or(|b| area.abs() > b.0) {
                best = Some((area.abs(), k));
            }
        }
        if round.is_empty() {
            round.extend(best.map(|b| b.1));
        }
        whole(round.into_iter().map(|k| own.loops[k].clone()).collect())
    }

    /// A point of a face that the move has taken away though it was neither
    /// under the moved face nor part of what falls away from it: the ground a
    /// boss stands on, flat, sloped or round, or the land beside a groove. The
    /// move has come to the end of what stands apart from it, and would take all
    /// of it down too.
    fn ledge(&self, after: &Read<'_>, dec: &mut Decider) -> Result<Option<V>, Refusal> {
        let solid = self.read.solid;
        let Surface::Plane(frame) = &*solid.faces[self.face].surface else {
            return Ok(None);
        };
        let [own, beside] = self.flanks(dec)?;
        let kept: BTreeSet<_> = (0..after.solid.faces.len())
            .map(|f| super::wedge::mark(after.solid, f))
            .collect();
        let others: Vec<usize> = (0..solid.faces.len())
            .filter(|f| !own.contains(f) && !kept.contains(&super::wedge::mark(solid, *f)))
            .collect();
        if others.is_empty() {
            return Ok(None);
        }
        // What moves of the flat, and then the faces it may take from, all
        // without their holes.
        let flats = self.flats.len();
        let sides = own.iter().filter(|f| !self.flats.contains(f));
        let mut whole = solid.clone();
        whole.faces = self
            .flats
            .iter()
            .chain(sides)
            .map(|f| self.filled(*f))
            .collect();
        let outline = Read::new(&whole, dec)?;
        let height = |p: V| dot(sub(p, frame.o), self.n);
        let [low, high] = self.heights();
        // Back to where the face was.
        let back = mul(self.n, -self.by.signum());
        let on = |read: &Read<'_>, f: usize, p: V| {
            read.boxes[f].grown(1e-5).holds(p)
                && read.solid.faces[f].surface.foot(p, None).signed.abs() <= 1e-5
                && read.beside(f, p, 1e-5) != Place::Out
        };
        // Whether the way back from a place comes out through a face that the
        // move may take from, or through one that it carries on.
        let covered = |p: V, dec: &mut Decider| -> Result<bool, Refusal> {
            let far = if self.by < 0.0 {
                high - height(p)
            } else {
                height(p) - low
            };
            let out = -self.by.signum();
            let through = |pass: &Pass| pass.t <= far + 1e-6 && pass.lean * out > 0.0;
            let nudge = 1e-4 * (1.0 + 1e-2 * self.read.bounds.size());
            // A line that runs along a face or an edge tells nothing.
            for (a, b) in [(0.0, 0.0), (1.0, 0.31), (-0.47, 0.9), (-0.6, -0.8)] {
                let q = along(along(p, frame.x, a * nudge), frame.y, b * nudge);
                let all = 0..whole.faces.len();
                let old = outline.passes_of(all, q, back, 1e-6, dec)?;
                if old.is_some_and(|old| old.iter().any(through)) {
                    return Ok(true);
                }
                let carried = |pass: &Pass| {
                    let x = along(q, back, pass.t);
                    pass.t <= far + 1e-6
                        && pass.lean * out < 0.0
                        && beside.iter().any(|f| {
                            let on = |s: &Surface| s.foot(x, None).signed.abs() <= 1e-5;
                            match self.moved.get(f) {
                                Some((moved, _)) => on(moved),
                                None => on(&self.stays(*f)),
                            }
                        })
                };
                let all = 0..after.solid.faces.len();
                let new = after.passes_of(all, q, back, 1e-6, dec)?;
                if new.is_some_and(|new| new.iter().any(carried)) {
                    return Ok(true);
                }
            }
            Ok(false)
        };
        // A flat side that leans out covers what is under all of it: also what a
        // hole or a groove in it leaves open, where it goes on in the same plane
        // behind the groove.
        let looks_out = |f: usize| {
            let face = &solid.faces[f];
            let side = face.surface.plane_frame()?;
            let n = if face.same { side.z } else { mul(side.z, -1.0) };
            let lean = dot(n, self.n);
            (1e-4..1.0 - 1e-6).contains(&lean).then_some((*side, n))
        };
        let mut leaning: Vec<(Frame, V, Vec<Uv>)> = Vec::new();
        for (side, n) in own.iter().filter_map(|f| looks_out(*f)) {
            let level = |o: V, m: V| dot(m, n) > 1.0 - 1e-9 && dot(sub(o, side.o), n).abs() <= 1e-6;
            if leaning.iter().any(|(old, m, _)| level(old.o, *m)) {
                continue;
            }
            let mut points = Vec::new();
            for f in 0..solid.faces.len() {
                if looks_out(f).is_some_and(|(other, m)| level(other.o, m)) {
                    let uses = solid.faces[f].loops.iter().flatten();
                    points.extend(uses.flat_map(|u| &self.read.chords[u.edge].p).map(|p| {
                        let l = side.local(*p);
                        [l[0], l[1]]
                    }));
                }
            }
            leaning.push((side, n, hull(points)));
        }
        let under_a_side = |p: V| {
            let far = if self.by < 0.0 {
                high - height(p)
            } else {
                height(p) - low
            };
            leaning.iter().any(|(side, n, outline)| {
                // The way back comes out of the material through it, or into it.
                let t = dot(sub(side.o, p), *n) / dot(back, *n);
                let l = side.local(along(p, back, t));
                (-1e-6..=far + 1e-6).contains(&t) && holds(outline, [l[0], l[1]], 1e-6)
            })
        };
        let is_lost = |f: usize, p: V, dec: &mut Decider| -> Result<bool, Refusal> {
            let h = height(p);
            if h < low - 1e-6
                || h > high + 1e-6
                || (h - self.by).abs() <= 1e-6
                || dot(self.read.normal(f, p), self.n) <= 1e-4
            {
                return Ok(false);
            }
            dec.charge_work(4)?;
            if (0..after.solid.faces.len()).any(|g| on(after, g, p)) {
                return Ok(false);
            }
            let q = along(p, self.n, -h);
            let under = (0..flats).any(|k| outline.place(k, q, 1e-5) != Place::Out);
            Ok(!under && !under_a_side(p) && !covered(p, dec)?)
        };
        // The border of the new face: beside it a face may be gone in part.
        let mut borders: Vec<V> = Vec::new();
        for (g, face) in after.solid.faces.iter().enumerate() {
            let Some(new) = face.surface.plane_frame() else {
                continue;
            };
            if (height(new.o) - self.by).abs() > 1e-6
                || dot(after.normal(g, new.o), self.n) < 1.0 - 1e-9
            {
                continue;
            }
            for u in face.loops.iter().flatten() {
                let e = &after.solid.edges[u.edge];
                let at = [0.17, 0.5, 0.83].map(|s| e.range[0] + s * (e.range[1] - e.range[0]));
                borders.extend(at.map(|t| e.curve.point(t)));
            }
        }
        for f in others {
            let mut all = self.read.points_in(f);
            all.truncate(32);
            for u in solid.faces[f].loops.iter().flatten() {
                let e = &solid.edges[u.edge];
                all.push(e.curve.point(e.middle()));
            }
            let surface = &solid.faces[f].surface;
            for x in borders.iter().filter(|x| on(self.read, f, **x)) {
                let m = self.read.normal(f, *x);
                // Up the face from the border, as far as the face goes.
                let Some(up) = unit(sub(back, mul(m, dot(m, back)))) else {
                    continue;
                };
                let steps = [0.3, 0.05, 0.005].map(|s| (s * self.by.abs()).max(1e-3));
                let places = steps.map(|s| surface.point(surface.foot(along(*x, up, s), None).uv));
                all.extend(places.iter().find(|q| on(self.read, f, **q)));
            }
            for p in all {
                if is_lost(f, p, dec)? {
                    return Ok(Some(p));
                }
            }
        }
        Ok(None)
    }

    /// The flats that stay and touch a moved rounding at a corner alone, such as
    /// the top of a box beside the patch at a rounded corner. The rounding goes
    /// along such a flat, so the two meet after the move where they met before
    /// it. That is at the corner alone where all the controls of the patch are
    /// on one side of the flat, because it lies in their hull.
    fn touching(&self) -> Vec<[Arc<Surface>; 2]> {
        let solid = self.read.solid;
        let corners = |face: usize| -> BTreeSet<usize> {
            let uses = solid.faces[face].loops.iter().flatten();
            uses.flat_map(|u| solid.edges[u.edge].ends).collect()
        };
        let mut out = Vec::new();
        for (face, by) in &self.moves {
            let Surface::Patch(patch) = &*solid.faces[*face].surface else {
                continue;
            };
            let own = corners(*face);
            for (other, flat) in solid.faces.iter().enumerate() {
                let Surface::Plane(frame) = &*flat.surface else {
                    continue;
                };
                let beside = |u: &Use| self.across(u.edge, *face) == Some(other);
                if self.moves.contains_key(&other)
                    || dot(*by, frame.z).abs() > 1e-9 * norm(*by)
                    || corners(other).is_disjoint(&own)
                    || solid.faces[*face].loops.iter().flatten().any(beside)
                {
                    continue;
                }
                let mut span = [0.0f64; 2];
                for p in patch.controls.iter().flatten() {
                    catallax_numbers::tick();
                    let h = dot(sub(*p, frame.o), frame.z);
                    span = [span[0].min(h), span[1].max(h)];
                }
                if span[0] >= -1e-9 || span[1] <= 1e-9 {
                    out.push([Arc::clone(&flat.surface), Arc::clone(&self.moved[face].0)]);
                }
            }
        }
        out
    }

    /// Whether the whole body lies in front of the new plane, so that a move
    /// in leaves nothing of it.
    fn takes_all(&self) -> bool {
        let Surface::Plane(frame) = &*self.read.solid.faces[self.face].surface else {
            return false;
        };
        let mut all = self.read.chords.iter().flat_map(|chords| &chords.p);
        self.by < 0.0 && all.all(|p| dot(sub(*p, frame.o), self.n) >= self.by - 1e-6)
    }

    /// The heights over the old plane between which the move may change the
    /// body.
    fn heights(&self) -> [f64; 2] {
        let solid = self.read.solid;
        let start = match &*solid.faces[self.face].surface {
            Surface::Plane(frame) => frame.o,
            _ => [0.0; 3],
        };
        let mut span = [self.by.min(0.0), self.by.max(0.0)];
        for (face, by) in &self.moves {
            for u in solid.faces[*face].loops.iter().flatten() {
                let e = &solid.edges[u.edge];
                for t in e.curve.samples(e.range) {
                    catallax_numbers::tick();
                    let p = e.curve.point(t);
                    for p in [p, add(p, *by)] {
                        let h = dot(sub(p, start), self.n);
                        span = [span[0].min(h), span[1].max(h)];
                    }
                }
            }
        }
        span
    }
}

impl Build<'_, '_> {
    fn vertex(&mut self, p: V, tol: f64) -> usize {
        self.out.vertices.push(Vertex { p, tol });
        self.out.vertices.len() - 1
    }

    fn old_corner(&mut self, v: usize) -> usize {
        if let Some(own) = self.old.get(&v) {
            return *own;
        }
        let Vertex { p, tol } = self.of.read.solid.vertices[v];
        let own = self.vertex(p, tol);
        self.old.insert(v, own);
        own
    }

    /// Adds an edge from one corner to another and gives its use that way.
    fn edge(&mut self, run: &Run, ends: [usize; 2], tol: f64) -> Use {
        for (t, v) in [(run.from, ends[0]), (run.to, ends[1])] {
            let gap = dist(run.curve.point(t), self.out.vertices[v].p);
            let own = &mut self.out.vertices[v].tol;
            *own = own.max(1.1 * gap);
        }
        let forward = run.from <= run.to;
        let (low, high) = (run.from.min(run.to), run.from.max(run.to));
        let curve = match &*run.curve {
            Curve::Spline(s) if low < s.domain()[0] || high > s.domain()[1] => {
                Arc::new(Curve::Spline(s.carried_to([low, high])))
            }
            _ => Arc::clone(&run.curve),
        };
        self.out.edges.push(Edge {
            curve,
            range: [low, high],
            ends: if forward { ends } else { [ends[1], ends[0]] },
            tol,
        });
        Use {
            edge: self.out.edges.len() - 1,
            forward,
        }
    }

    /// The new place of an edge of what moves, between its corners' new ones.
    fn placed(
        &self,
        old: &Old,
        own: usize,
        other: Other,
        ends: [V; 2],
        dec: &mut Decider,
    ) -> Result<Run, Refusal> {
        let solid = self.of.read.solid;
        let curve = &old.run.curve;
        let [from, to] = [old.run.from, old.run.to];
        let starts = [curve.point(from), curve.point(to)];
        let middle = curve.point(old.middle());
        let holds = [
            Hold::new(&solid.faces[own].surface, self.of.moves[&own]),
            match &other {
                Other::Stays(surface) => Hold::new(surface, [0.0; 3]),
                Other::Moves(face) => Hold::new(&solid.faces[*face].surface, self.of.moves[face]),
            },
        ];
        let closes = || stop(format!("the edge near {} shrinks to nothing", at(middle)));
        let missed = || {
            stop(format!(
                "the moved face does not meet the face next to it near {}",
                at(middle)
            ))
        };
        // The same curve moved, where it lies on both faces there.
        let ways = [
            holds[0].shift,
            holds[1].shift,
            sub(ends[0], starts[0]),
            sub(ends[1], starts[1]),
        ];
        let samples = old.samples();
        for by in ways {
            let fits = samples.iter().all(|t| {
                let p = add(curve.point(*t), by);
                holds
                    .iter()
                    .all(|h| h.off(p).0.abs() <= 1e-7 + 1.5 * old.tol)
            });
            if !fits {
                continue;
            }
            let next = moved_curve(curve, by);
            let near = 2e-6 + 2.0 * old.tol;
            let mut at = [from, to];
            let mut good = true;
            for k in 0..2 {
                if dist(add(starts[k], by), ends[k]) <= near {
                    continue;
                }
                let t = next.project(ends[k], at[k]);
                let turn = next.period().unwrap_or(0.0);
                let t = [t, t + turn, t - turn]
                    .into_iter()
                    .min_by(|x, y| (x - at[k]).abs().total_cmp(&(y - at[k]).abs()))
                    .unwrap_or(t);
                good &= dist(next.point(t), ends[k]) <= 1e-5 + near;
                at[k] = t;
            }
            if !good {
                continue;
            }
            if old.closed {
                // One corner, and once round from it.
                at[1] = at[0] + (to - from);
            } else if (at[1] - at[0]) * (to - from) <= 0.0 {
                return Err(closes());
            }
            return Ok(Run {
                curve: Arc::new(next),
                from: at[0],
                to: at[1],
            });
        }
        let Other::Stays(other) = other else {
            return Err(missed());
        };
        let own = &self.of.moved[&own].0;
        // A point of the new edge beside the middle of the old one.
        let mut near = middle;
        for k in 1..=STEPS {
            let holds = [
                Hold::new(&holds[0].surface, mul(holds[0].shift, share(k))),
                Hold::new(&other, [0.0; 3]),
            ];
            near = settle(near, &holds, self.of.far()).0;
        }
        // An edge that has gone through one point is the other way round.
        if old.closed && dot(sub(near, ends[0]), sub(middle, starts[0])) <= 0.0 {
            return Err(closes());
        }
        let room = 2.0 * self.of.by.abs();
        anew(own, &other, old, ends, near, [room, self.of.give()], dec)?.ok_or_else(missed)
    }

    /// The edges of some rims as one, where they lie on one curve.
    fn old_of(&self, rims: &[Rim]) -> Old {
        let solid = self.of.read.solid;
        let of = |rim: &Rim| &solid.edges[rim.edge];
        let first = &rims[0];
        let mut run = Run::of(of(first), first.forward);
        let mut tol = of(first).tol;
        for rim in &rims[1..] {
            let e = of(rim);
            let next = Run::of(e, rim.forward);
            tol = tol.max(e.tol);
            if *e.curve == *run.curve {
                let turn = run.curve.period().unwrap_or(0.0);
                let by = if turn > 0.0 {
                    ((run.to - next.from) / turn).round() * turn
                } else {
                    0.0
                };
                run.to = next.to + by;
            }
        }
        let ends = of(first).ends;
        Old {
            run,
            tol,
            closed: rims.len() == 1 && ends[0] == ends[1],
        }
    }

    /// Follows a border from the old place to the new one.
    ///
    /// Each corner goes along the line its two neighbours share. An edge that
    /// comes to nothing before the end leaves its two neighbours to meet each
    /// other, and a new corner goes on from there. These are the edge events of
    /// a straight skeleton (Aichholzer and Aurenhammer, "Straight skeletons for
    /// general polygonal figures in the plane", 1996), taken on the surfaces
    /// themselves.
    fn ring(&mut self, rims: Vec<Rim>, dec: &mut Decider) -> Result<Ring, Refusal> {
        let own = self.of;
        let solid = own.read.solid;
        let count = rims.len();
        let joins = |a: &Rim, b: &Rim| {
            a.beside == Beside::Carried
                && b.beside == Beside::Carried
                && a.own == b.own
                && a.other == b.other
                && a.smooth == b.smooth
        };
        let one = rims
            .iter()
            .all(|rim| carries(rim) && rim.other == rims[0].other)
            && (count == 1 || rims.iter().all(|rim| rim.beside == Beside::Carried));
        // Spans begin where two rims do not join.
        let first = (0..count).find(|k| one || !joins(&rims[(k + count - 1) % count], &rims[*k]));
        let first = first.unwrap_or(0);
        let mut spans: Vec<Span> = Vec::new();
        for k in 0..count {
            let rim = rims[(first + k) % count];
            match spans.last_mut() {
                Some(span) if !one && joins(&span.rims[span.rims.len() - 1], &rim) => {
                    span.rims.push(rim);
                }
                _ => spans.push(Span {
                    rims: vec![rim],
                    top: None,
                }),
            }
        }
        let n = spans.len();
        let last = |s: &Span| s.rims[s.rims.len() - 1];
        // The corner before each span.
        let mut corners: BTreeMap<usize, Corner> = BTreeMap::new();
        for k in 0..n {
            let (a, b) = (last(&spans[(k + n - 1) % n]), spans[k].rims[0]);
            // Nothing is made beside a corner that the body cuts off.
            if a.beside == Beside::Cut && b.beside == Beside::Cut {
                continue;
            }
            let v = solid.run(Use {
                edge: b.edge,
                forward: b.forward,
            })[0];
            dec.charge_work(64)?;
            let path = own.track(v, [&a, &b], dec)?;
            let at = self.old_corner(v);
            corners.insert(
                k,
                Corner {
                    at,
                    from: Some(v),
                    path,
                    met: false,
                },
            );
        }
        let mut rails: Vec<Rail> = Vec::new();
        let mut alive: Vec<usize> = (0..n).collect();
        // A border of a flat alone, or a part of one, may lose edges.
        let flat = |s: &Span| own.flats.contains(&s.rims[0].own);
        loop {
            if one {
                break;
            }
            let m = alive.len();
            let mut next: Option<(f64, usize, V)> = None;
            for i in 0..m {
                let [a, s, c] = [(i + m - 1) % m, i, (i + 1) % m].map(|i| alive[i]);
                if !carries(&spans[s].rims[0]) || ![a, s, c].iter().all(|k| flat(&spans[*k])) {
                    continue;
                }
                let (Some(low), Some(high)) = (corners.get(&s), corners.get(&c)) else {
                    continue;
                };
                let old = self.old_of(&spans[s].rims);
                let surface = own.next_to(&spans[s].rims[0]);
                let start = old.run.curve.point(old.middle());
                let way = old.run.curve.tangent(old.middle()).unwrap_or(own.n);
                let way = if old.run.to >= old.run.from {
                    way
                } else {
                    mul(way, -1.0)
                };
                let turn = dot(cross(own.n, surface.foot(start, None).normal), way).signum();
                // Which way the edge would run at a height, against its way.
                let mut p = start;
                let mut gone = None;
                let floor = low.path[0].0.max(high.path[0].0);
                for k in 0..=STEPS {
                    let h = floor + (1.0 - floor) * share(k);
                    let holds = [own.plane_at(h), Hold::new(&surface, [0.0; 3])];
                    p = settle(p, &holds, own.far()).0;
                    let way = mul(cross(own.n, surface.foot(p, None).normal), turn);
                    let long = dot(sub(high.place(h), low.place(h)), way);
                    if k > 0 && long <= 2e-6 * norm(way) {
                        gone = Some(h);
                        break;
                    }
                }
                dec.charge_work(32)?;
                let Some(h) = gone else { continue };
                if m <= 2 {
                    return Err(stop(CLOSED));
                }
                let holds = [a, s, c].map(|k| {
                    let rims = &spans[k].rims;
                    let rim = if k == a {
                        &rims[rims.len() - 1]
                    } else {
                        &rims[0]
                    };
                    Hold::new(&own.next_to(rim), [0.0; 3])
                });
                let middle = mul(add(low.place(h), high.place(h)), 0.5);
                let (tip, off) = settle(middle, &holds, own.far());
                let at_share = dot(sub(tip, start), own.n) / own.by;
                if off > own.give() || !(floor - 1e-6..=1.0 + 1e-6).contains(&at_share) {
                    return Err(stop(format!(
                        "the edge near {} shrinks to nothing",
                        at(start)
                    )));
                }
                if next.is_none_or(|best| at_share < best.0) {
                    next = Some((at_share, i, tip));
                }
            }
            let Some((h, i, tip)) = next else { break };
            let m = alive.len();
            let [a, s, c] = [(i + m - 1) % m, i, (i + 1) % m].map(|i| alive[i]);
            let made = self.vertex(tip, 0.0);
            for (left, right) in [(a, s), (s, c)] {
                let corner = corners
                    .remove(&right)
                    .ok_or_else(|| stop("a corner is lost"))?;
                let mut path: Vec<(f64, V)> = corner.path;
                path.retain(|(own, _)| *own < h - 1e-9);
                path.push((h, tip));
                rails.push(Rail {
                    between: [left, right],
                    ends: [corner.at, made],
                    path,
                    from: corner.from,
                    met: true,
                    made: None,
                });
            }
            let sides = [&last(&spans[a]), &spans[c].rims[0]];
            let path = own
                .climb(tip, h.min(1.0 - 1e-9), None, sides)
                .map_err(|_| stop(CLOSED))?;
            corners.insert(
                c,
                Corner {
                    at: made,
                    from: None,
                    path,
                    met: true,
                },
            );
            alive.remove(i);
        }
        // The new corners, and the last line to each.
        let mut tops: BTreeMap<usize, usize> = BTreeMap::new();
        for (k, corner) in corners {
            let q = corner.end();
            let to = self.vertex(q, 0.0);
            tops.insert(k, to);
            if let Some(v) = corner.from {
                self.inner.entry(v).or_insert(to);
            }
            let i = alive.iter().position(|s| *s == k).unwrap_or(0);
            let before = alive[(i + alive.len() - 1) % alive.len()];
            rails.push(Rail {
                between: [before, k],
                ends: [corner.at, to],
                path: corner.path,
                from: corner.from,
                met: corner.met,
                made: None,
            });
        }
        for (i, k) in alive.iter().enumerate() {
            let rims = spans[*k].rims.clone();
            let rim = rims[0];
            if rim.beside == Beside::Cut {
                continue;
            }
            let next = alive[(i + 1) % alive.len()];
            let ends = [tops[k], tops[&next]];
            let points = ends.map(|v| self.out.vertices[v].p);
            let old = self.old_of(&rims);
            let run = self.placed(&old, rim.own, Other::Stays(own.next_to(&rim)), points, dec)?;
            let u = self.edge(&run, ends, 0.0);
            if rim.beside == Beside::On {
                self.on.insert(u.edge);
                self.settled.push([
                    Arc::clone(&solid.faces[rim.other].surface),
                    Arc::clone(&own.moved[&rim.own].0),
                ]);
            }
            // As the edge itself runs, whichever way it was gone along.
            let way = if rim.forward {
                run.clone()
            } else {
                run.turned()
            };
            self.edges.insert(rim.edge, (u.edge, way));
            spans[*k].top = Some((u, run));
        }
        Ok(Ring { spans, rails, one })
    }

    /// The line a corner of the border runs along between two faces that stay.
    fn line(&mut self, rail: &Rail, rims: [&Rim; 2], dec: &mut Decider) -> Result<Use, Refusal> {
        let read = self.of.read;
        let solid = read.solid;
        let points: Vec<V> = rail.path.iter().map(|(_, p)| *p).collect();
        let [p, q] = [points[0], points[points.len() - 1]];
        // The body's own edge between the two, carried on.
        let near = rail.from.and_then(|v| {
            (0..solid.edges.len())
                .find(|edge| {
                    solid.edges[*edge].ends.contains(&v)
                        && rims
                            .iter()
                            .all(|rim| rim.edge != *edge && rim.beside != Beside::Wall)
                        && self.of.across(*edge, rims[0].other) == Some(rims[1].other)
                })
                .map(|edge| (v, edge))
        });
        if let Some((v, edge)) = near {
            let e = &solid.edges[edge];
            let k = usize::from(e.ends[0] != v);
            let t = e.curve.project(q, e.range[k]);
            let t = match e.curve.period() {
                Some(turn) => t + ((e.range[k] - t) / turn).round() * turn,
                None => t,
            };
            let own =
                !matches!(*e.curve, Curve::Spline(_)) || (e.range[0]..=e.range[1]).contains(&t);
            if own && dist(e.curve.point(t), q) <= 1e-6 + 2.0 * e.tol {
                let run = Run {
                    curve: Arc::clone(&e.curve),
                    from: e.range[k],
                    to: t,
                };
                return Ok(self.edge(&run, rail.ends, e.tol));
            }
        }
        let [a, b] = rims.map(|rim| self.of.next_to(rim));
        let middle = points[points.len() / 2];
        let mut place = super::geom::Bounds::EMPTY;
        for p in &points {
            place.take(*p);
        }
        let place = place.grown(0.5 * place.size() + 1e-3);
        let level = norm(cross(a.foot(q, None).normal, b.foot(q, None).normal)) < SMOOTH;
        let mut found = None;
        if !level && dist(p, q) > 1e-5 {
            if has_closed_form(&a, &b, &place) {
                found = shared(&a, &b, [p, q], middle, dec)?.map(|(curve, range, turned)| {
                    let [x, y] = if turned { [range[1], range[0]] } else { range };
                    (curve, x, y)
                });
            } else {
                found = between(&a, &b, [p, q], middle, dec)?
                    .map(|s| (s.curve, s.range[0], s.range[1]));
            }
        }
        // Two faces that touch along the line, or a loose corner that is on
        // neither: the way the corner went.
        let (curve, from, to) = found.unwrap_or_else(|| {
            let line = Curve::Line {
                o: p,
                d: unit(sub(q, p)).unwrap_or(self.of.n),
            };
            let straight = points
                .iter()
                .all(|r| dist(line.point(line.project(*r, 0.0)), *r) <= 1e-7);
            if straight {
                return (line, 0.0, dist(p, q));
            }
            let steps = points.len() - 1;
            let of = |s: f64| {
                let at = (s * steps as f64).clamp(0.0, steps as f64);
                let k = (at.floor() as usize).min(steps - 1);
                let start = add(points[k], mul(sub(points[k + 1], points[k]), at - k as f64));
                let holds = [Hold::new(&a, [0.0; 3]), Hold::new(&b, [0.0; 3])];
                settle(start, &holds, self.of.far()).0
            };
            (threaded(&of, steps), 0.0, 1.0)
        });
        let run = Run {
            curve: Arc::new(curve),
            from,
            to,
        };
        Ok(self.edge(&run, rail.ends, 0.0))
    }

    /// How far a strip goes on past a face that will cut it.
    fn over(&self, way: V, other: V) -> f64 {
        let lean = dot(way, other).abs().max(0.1);
        let least = 0.01 + 0.05 * self.of.by.abs() + 20.0 * self.of.read.solid.tolerance();
        least / lean
    }

    /// A border across a surface between two points of it.
    fn side(&mut self, surface: &Surface, ends: [usize; 2]) -> Use {
        let [a, b] = ends.map(|v| self.out.vertices[v].p);
        let onto = |p: V| surface.point(surface.foot(p, None).uv);
        let straight = (1..8).all(|k| {
            let p = add(a, mul(sub(b, a), f64::from(k) / 8.0));
            surface.foot(p, None).signed.abs() <= 1e-7
        });
        let run = if straight {
            Run {
                curve: Arc::new(Curve::Line {
                    o: a,
                    d: unit(sub(b, a)).unwrap_or(self.of.n),
                }),
                from: 0.0,
                to: dist(a, b),
            }
        } else {
            let of = |s: f64| onto(add(a, mul(sub(b, a), s)));
            Run {
                curve: Arc::new(threaded(&of, 8)),
                from: 0.0,
                to: 1.0,
            }
        };
        self.edge(&run, ends, 0.0)
    }

    /// The border of a moved face outside some edges that cut it, between the
    /// places past their ends. On a round surface it goes round as they do.
    fn outside(&mut self, face: usize, surface: &Surface, gap: &[Use], ends: [usize; 2]) -> Use {
        if matches!(surface, Surface::Plane(_) | Surface::Patch(_)) {
            return self.side(surface, ends);
        }
        let solid = self.of.read.solid;
        let shift = self.of.moves[&face];
        let turn = std::f64::consts::TAU;
        let near = |to: [f64; 2], from: [f64; 2]| -> [f64; 2] {
            let round = [true, matches!(surface, Surface::Torus { .. })];
            std::array::from_fn(|i| {
                let turns = if round[i] {
                    ((to[i] - from[i]) / turn).round()
                } else {
                    0.0
                };
                to[i] - turns * turn
            })
        };
        let place = |p: V| surface.foot(p, None).uv;
        let mut all: Vec<[f64; 2]> = Vec::new();
        for u in gap {
            let run = Run::of(&solid.edges[u.edge], u.forward);
            for k in 0..=16 {
                let t = run.from + (run.to - run.from) * f64::from(k) / 16.0;
                let uv = place(add(run.curve.point(t), shift));
                all.push(all.last().map_or(uv, |last| near(uv, *last)));
            }
        }
        let (Some(&first), Some(&last)) = (all.first(), all.last()) else {
            return self.side(surface, ends);
        };
        let [a, b] = ends.map(|v| place(self.out.vertices[v].p));
        let off = [(a, first), (b, last)].map(|(uv, from)| {
            let uv = near(uv, from);
            [uv[0] - from[0], uv[1] - from[1]]
        });
        // Cut edges with a notch need more between the ends.
        let out: [f64; 2] = std::array::from_fn(|i| {
            let by = 0.5 * self.more * (off[0][i] + off[1][i]);
            if i == 0 { by.clamp(-1.0, 1.0) } else { by }
        });
        let of = |s: f64| {
            let x = s * (all.len() - 1) as f64;
            let k = (x as usize).min(all.len() - 2);
            let part = x - k as f64;
            let uv = std::array::from_fn(|i| {
                all[k][i]
                    + part * (all[k + 1][i] - all[k][i])
                    + (1.0 - s) * off[0][i]
                    + s * off[1][i]
                    + 4.0 * s * (1.0 - s) * out[i]
            });
            surface.point(uv)
        };
        let run = Run {
            curve: Arc::new(threaded(&of, 16 * gap.len())),
            from: 0.0,
            to: 1.0,
        };
        self.edge(&run, ends, 0.0)
    }

    /// An edge carried on past one of its ends, away from the corner there, and
    /// its new end.
    fn beyond(&mut self, run: &Run, end: bool, by: f64, corner: usize) -> (Use, usize) {
        let t = run.past(end, by);
        let far = self.vertex(run.curve.point(t), 0.0);
        let on = Run {
            curve: Arc::clone(&run.curve),
            from: if end { run.to } else { t },
            to: if end { t } else { run.from },
        };
        let ends = if end { [corner, far] } else { [far, corner] };
        (self.edge(&on, ends, 0.0), far)
    }

    /// The strips that carry the faces beside a border on to it.
    fn strips(&mut self, ring: &mut Ring, dec: &mut Decider) -> Result<(), Refusal> {
        let solid = self.of.read.solid;
        let n = ring.spans.len();
        let strip = |ring: &Ring, k: usize| carries(&ring.spans[k].rims[0]);
        // Two spans one after another on one face are one strip.
        let goes_on = |ring: &Ring, k: usize| {
            let (a, b) = (&ring.spans[k].rims[0], &ring.spans[(k + 1) % n].rims[0]);
            n > 1
                && a.beside == Beside::Carried
                && b.beside == Beside::Carried
                && a.other == b.other
        };
        for start in 0..n {
            let first = if ring.one {
                start == 0
            } else {
                strip(ring, start) && !goes_on(ring, (start + n - 1) % n)
            };
            if !first {
                continue;
            }
            let mut all = vec![start];
            while all.len() < n && goes_on(ring, all[all.len() - 1]) {
                catallax_numbers::tick();
                all.push((all[all.len() - 1] + 1) % n);
            }
            let rim = ring.spans[start].rims[0];
            let surface = self.of.next_to(&rim);
            let (mut low, mut high) = (Vec::new(), Vec::new());
            for k in &all {
                for rim in ring.spans[*k].rims.clone() {
                    catallax_numbers::tick();
                    let e = &solid.edges[rim.edge];
                    let u = Use {
                        edge: rim.edge,
                        forward: rim.forward,
                    };
                    let ends = solid.run(u).map(|v| self.old_corner(v));
                    low.push(self.edge(&Run::of(e, rim.forward), ends, e.tol));
                }
                high.extend(ring.spans[*k].top.as_ref().map(|top| top.0));
            }
            let turned: Vec<Use> = high.iter().rev().map(|u| back(*u)).collect();
            let loops = if ring.one {
                vec![low, turned]
            } else {
                let mut row = low;
                row.extend(self.end(ring, all[all.len() - 1], true, &surface, dec)?);
                row.extend(turned);
                let up = self.end(ring, start, false, &surface, dec)?;
                row.extend(up.iter().rev().map(|u| back(*u)));
                vec![row]
            };
            let (same, origins) = if rim.beside == Beside::Wall {
                let e = &solid.edges[rim.edge];
                let p = e.curve.point(e.middle());
                let way = self.of.way(rim.edge, rim.forward, e.middle());
                let out = cross(way.unwrap_or([0.0; 3]), mul(self.of.n, self.of.by.signum()));
                (
                    dot(surface.foot(p, None).normal, out) > 0.0,
                    self.of.wall_name(&rim),
                )
            } else {
                let face = &solid.faces[rim.other];
                self.strips.push(self.out.faces.len());
                (face.same, face.origins.clone())
            };
            self.out.faces.push(Face {
                surface,
                same,
                loops,
                points: Vec::new(),
                origins,
                tol: 0.0,
                moved: solid.moved(),
                body: 0,
            });
        }
        Ok(())
    }

    /// How a strip ends beside its last span, or its first: from the old border
    /// up to the new one.
    fn end(
        &mut self,
        ring: &mut Ring,
        k: usize,
        last: bool,
        surface: &Arc<Surface>,
        dec: &mut Decider,
    ) -> Result<Vec<Use>, Refusal> {
        let solid = self.of.read.solid;
        let side = usize::from(!last);
        let mine: Vec<usize> = (0..ring.rails.len())
            .filter(|i| ring.rails[*i].between[side] == k)
            .collect();
        let own = if last {
            ring.spans[k].rims[ring.spans[k].rims.len() - 1]
        } else {
            ring.spans[k].rims[0]
        };
        let mut out = Vec::new();
        for i in mine {
            if let Some(made) = ring.rails[i].made {
                out.push(made);
                continue;
            }
            let o = ring.rails[i].between[1 - side];
            let other = if last {
                ring.spans[o].rims[0]
            } else {
                ring.spans[o].rims[ring.spans[o].rims.len() - 1]
            };
            let rail = &ring.rails[i];
            let q = rail.path[rail.path.len() - 1].1;
            let [m, n] = [surface, &self.of.next_to(&other)].map(|s| s.foot(q, None).normal);
            let level = norm(cross(m, n)) < 20.0 * SMOOTH;
            let cut = other.beside == Beside::Cut;
            // Where the face that is carried on already goes up beside the face
            // that cuts, the strip ends on its border.
            let steps = match rail.from {
                Some(v) if cut && !rail.met => self.of.chain(v, &own, last, dec)?,
                _ => None,
            };
            if let Some(steps) = steps {
                let [mut from, top] = rail.ends;
                for step in steps {
                    let e = &solid.edges[step.edge];
                    let run = Run {
                        curve: Arc::clone(&e.curve),
                        from: step.from,
                        to: step.to,
                    };
                    let to = step.end.map_or(top, |v| self.old_corner(v));
                    out.push(self.edge(&run, [from, to], e.tol));
                    from = to;
                }
                continue;
            }
            if !cut || level || rail.met {
                let rims = if last { [&own, &other] } else { [&other, &own] };
                let u = self.line(&ring.rails[i], rims, dec)?;
                if carries(&other) {
                    ring.rails[i].made = Some(u);
                } else {
                    self.on.insert(u.edge);
                    self.settled.push([
                        Arc::clone(&solid.faces[other.other].surface),
                        Arc::clone(surface),
                    ]);
                }
                out.push(u);
                continue;
            }
            // The body cuts the strip off there, so it goes on a little past.
            let ends = rail.ends;
            let old = Run::of(&solid.edges[own.edge], own.forward);
            let Some((_, new)) = ring.spans[k].top.clone() else {
                return Err(stop("an edge beside the face shrinks to nothing"));
            };
            let t = if last {
                [old.to, new.to]
            } else {
                [old.from, new.from]
            };
            let by = [(&old, t[0]), (&new, t[1])].map(|(run, t)| {
                let way = run.curve.tangent(t).unwrap_or([0.0; 3]);
                self.over(way, n)
            });
            let (low, a) = self.beyond(&old, last, by[0], ends[0]);
            let (high, b) = self.beyond(&new, last, by[1], ends[1]);
            let side = self.side(surface, [a, b]);
            self.loose.insert(side.edge);
            out.extend(if last {
                [low, side, back(high)]
            } else {
                [back(low), side, high]
            });
        }
        Ok(out)
    }

    /// A face that moves, in its new place.
    fn moved_face(&mut self, face: usize, rings: &[Ring], wide: f64) -> Result<(), Refusal> {
        let solid = self.of.read.solid;
        let f = &solid.faces[face];
        let (surface, kept) = self.of.moved[&face].clone();
        let cut: BTreeSet<usize> = rings
            .iter()
            .flat_map(|ring| ring.spans.iter().flat_map(|span| &span.rims))
            .filter(|rim| rim.beside == Beside::Cut)
            .map(|rim| rim.edge)
            .collect();
        let outer = super::write::outer_loop(solid, face);
        // None for an edge that has shrunk away or is one with the edge before.
        let new = |build: &Self, u: &Use| {
            let (edge, run) = build.edges.get(&u.edge)?;
            // The new edge runs the way the old one did, or was stored turned.
            let same = run.from <= run.to;
            Some(Use {
                edge: *edge,
                forward: u.forward == same,
            })
        };
        let flat = surface.plane_frame().is_some();
        let mut loops = Vec::new();
        let mut laid = Vec::new();
        let mut open = false;
        for (k, row) in f.loops.iter().enumerate() {
            let cuts = row.iter().filter(|u| cut.contains(&u.edge)).count();
            if cuts == 0 {
                loops.push(row.iter().filter_map(|u| new(self, u)).collect());
                continue;
            }
            open |= Some(k) == outer || outer.is_none();
            if cuts == row.len() {
                // The body bounds the face there by itself.
                if !flat && Some(k) == outer {
                    return Err(stop("a rounded face next to it is cut all round"));
                }
                continue;
            }
            if flat {
                laid.extend(
                    row.iter()
                        .filter(|u| !cut.contains(&u.edge))
                        .filter_map(|u| Some((u.edge, new(self, u)?))),
                );
                continue;
            }
            loops.push(self.hanging(face, &surface, row, &cut)?);
        }
        let own = self.out.faces.len();
        if flat && open {
            // A rectangle in the new plane round all of the face.
            let frame = surface
                .plane_frame()
                .copied()
                .ok_or_else(|| stop("only a flat face can be moved this way"))?;
            let mut span = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for face in self.of.moves.keys() {
                for u in solid.faces[*face].loops.iter().flatten() {
                    for p in &self.of.read.chords[u.edge].p {
                        catallax_numbers::tick();
                        let l = frame.local(*p);
                        for i in 0..2 {
                            span[i] = [span[i][0].min(l[i]), span[i][1].max(l[i])];
                        }
                    }
                }
            }
            let corners = [[0, 0], [1, 0], [1, 1], [0, 1]].map(|[i, j]: [usize; 2]| {
                let x = span[0][i] + if i == 0 { -wide } else { wide };
                let y = span[1][j] + if j == 0 { -wide } else { wide };
                self.vertex(frame.point([x, y, 0.0]), 0.0)
            });
            let mut row: Vec<Use> = (0..4)
                .map(|k| self.side(&surface, [corners[k], corners[(k + 1) % 4]]))
                .collect();
            self.loose.extend(row.iter().map(|u| u.edge));
            if f.same != kept {
                row.reverse();
                for u in &mut row {
                    *u = back(*u);
                }
            }
            loops.insert(0, row);
        }
        for (old, u) in laid {
            self.laid_for.push(old);
            self.laid.push(Laid {
                edge: u.edge,
                face: own,
                forward: u.forward,
            });
        }
        self.out.faces.push(Face {
            surface,
            same: f.same == kept,
            loops,
            points: Vec::new(),
            origins: f.origins.clone(),
            tol: 0.0,
            moved: f.moved,
            body: 0,
        });
        Ok(())
    }

    /// The boundary of a moved rounding that hangs over past the faces that will
    /// cut it.
    fn hanging(
        &mut self,
        face: usize,
        surface: &Arc<Surface>,
        row: &[Use],
        cut: &BTreeSet<usize>,
    ) -> Result<Vec<Use>, Refusal> {
        // An edge that has shrunk away has no new place.
        let row: Vec<Use> = row
            .iter()
            .filter(|u| cut.contains(&u.edge) || self.edges.contains_key(&u.edge))
            .copied()
            .collect();
        let count = row.len();
        let stays = |k: usize| !cut.contains(&row[k % count].edge);
        let first = (0..count)
            .find(|k| stays(*k) && !stays(k + count - 1))
            .ok_or_else(|| stop("a rounded face next to it is cut all round"))?;
        let mut out = Vec::new();
        let mut k = first;
        while k < first + count {
            catallax_numbers::tick();
            // A run of edges that stay, then one of edges that are cut.
            let start = k;
            while k < first + count && stays(k) {
                catallax_numbers::tick();
                k += 1;
            }
            let last = k - 1;
            while k < first + count && !stays(k) {
                catallax_numbers::tick();
                k += 1;
            }
            let gap: Vec<Use> = (last + 1..k).map(|k| row[k % count]).collect();
            let ends = [start, last].map(|k| {
                let u = row[k % count];
                let run = &self.edges[&u.edge].1;
                if u.forward { run.clone() } else { run.turned() }
            });
            let own = |build: &Self, k: usize| {
                let u = row[k % count];
                let (edge, run) = &build.edges[&u.edge];
                Use {
                    edge: *edge,
                    forward: u.forward == (run.from <= run.to),
                }
            };
            let mut parts = Vec::new();
            for (end, at) in [(false, start), (true, last)] {
                let u = own(self, at);
                let corner = self.out.run(u)[usize::from(end)];
                // The face that cuts it there.
                let next = row[if end { at + 1 } else { at + count - 1 } % count];
                let p = self.out.vertices[corner].p;
                // It may still be some way to that face: one that leans is
                // farther out at the new height.
                let (n, gap) = self
                    .of
                    .across(next.edge, face)
                    .map_or(([0.0; 3], 0.0), |g| {
                        let foot = self.of.stays(g).foot(p, None);
                        (foot.normal, foot.signed.abs())
                    });
                let run = &ends[usize::from(end)];
                let t = if end { run.to } else { run.from };
                let way = run.curve.tangent(t).unwrap_or([0.0; 3]);
                let by = self.over(way, n) + 2.0 * gap / dot(way, n).abs().max(0.1);
                // Two of these beside each other go on along one line.
                let old = row[at % count].edge;
                let tail = match self.shared.get(&(old, corner)) {
                    Some((on, far)) => (if end { *on } else { back(*on) }, *far),
                    None => {
                        let tail = self.beyond(run, end, by, corner);
                        self.tails.push((old, tail.0));
                        let on = if end { tail.0 } else { back(tail.0) };
                        self.shared.insert((old, corner), (on, tail.1));
                        tail
                    }
                };
                parts.push(tail);
            }
            let [(before, from), (after, to)] = [parts[0], parts[1]];
            let kept: Vec<Use> = (start..=last).map(|k| own(self, k)).collect();
            out.push((from, before, kept, after, to, gap));
        }
        let mut all = Vec::new();
        for (k, (_, before, own, after, far, gap)) in out.iter().enumerate() {
            all.push(*before);
            all.extend(own);
            all.push(*after);
            let next = out[(k + 1) % out.len()].0;
            let side = self.outside(face, surface, gap, [*far, next]);
            self.loose.insert(side.edge);
            all.push(side);
        }
        Ok(all)
    }
}

/// Moves a flat face along its outward normal, by the first way of taking its
/// neighbours along whose result `accept` takes. The result has its faces in
/// their names.
fn once<T>(
    lump: &Solid,
    face: (usize, &StepId),
    by: f64,
    accept: &dyn Fn(Solid, &mut Decider) -> Result<T, Refusal>,
    dec: &mut Decider,
) -> Result<T, Refusal> {
    let read = Read::new(lump, dec)?;
    let own = Move::new(&read, face, by, Way::Rounded)?;
    let mut ways = Vec::new();
    // A file's roundings are off tangent by up to a degree, and some of its
    // creases are no sharper. One that cannot go along as a rounding is taken
    // for the crease it is.
    if own.asked.get() {
        ways.push(Way::Creased);
    }
    // One flat of a bevel that turns rounded corners cannot leave the rest of
    // it, and takes it along.
    if own.strip().is_some() {
        ways.push(Way::Strip);
    }
    let first = match tried(lump, &read, own, dec).and_then(|made| accept(made, dec)) {
        Err(first) => first,
        made => return made,
    };
    for way in ways {
        if current_operation_work().exhausted {
            break;
        }
        let own = Move::new(&read, face, by, way)?;
        if let Ok(made) = tried(lump, &read, own, dec).and_then(|made| accept(made, dec)) {
            return Ok(made);
        }
    }
    Err(first)
}

fn tried(
    lump: &Solid,
    read: &Read<'_>,
    mut own: Move<'_>,
    dec: &mut Decider,
) -> Result<Solid, Refusal> {
    let (face, by, named) = (own.face, own.by, (own.face, own.step));
    let size = read.bounds.size();
    let gone = |p: V| stop(format!("the body beside the face ends near {}", at(p)));
    // A face that goes on level beside the border is cut this much farther out.
    let first = 0.02 * size + 2.0 * by.abs() + (2.0 * size * by.abs()).sqrt();
    let mut wide = first;
    let (mut solid, made, strips, near) = loop {
        catallax_numbers::tick();
        let (mut sheet, strips) = own.sheet(wide, wide / first - 1.0, dec)?;
        let mut put = glue(lump, &sheet, dec);
        // A sheet that passes through the old place of what it replaces may be
        // partly in the material and partly out of it.
        if sheet.whole && !matches!(put, Ok(Glued::Done(..))) {
            sheet.whole = false;
            put = glue(lump, &sheet, dec);
        }
        match put? {
            Glued::Done(solid, made, _, near) => break (*solid, made, strips, near),
            Glued::Short(p) if wide > size => return Err(gone(p)),
            Glued::Short(_) => wide *= 6.0,
            Glued::Lost if wide <= size => wide *= 6.0,
            Glued::Crossed(p) => {
                return Err(stop(format!(
                    "the moved face runs into a face next to it near {}",
                    at(p)
                )));
            }
            Glued::Wide | Glued::Lost if own.takes_all() => {
                return Err(stop("nothing is left of the body"));
            }
            Glued::Wide | Glued::Lost => {
                return Err(stop("the faces round it end before it comes that far"));
            }
        }
    };
    // A face that is not there any more has gone through to the other side of
    // the body, or into another part of it. Where neither is so, the faces
    // beside it have closed over it.
    let plane = &own.moved[&face].0;
    if !made
        .iter()
        .any(|(f, _)| Arc::ptr_eq(&solid.faces[*f].surface, plane))
    {
        for p in read.points_in(face).into_iter().take(8) {
            let q = along(p, own.n, by);
            let inside = read.bounds.holds(q) && read.contains(q, dec)?;
            if inside != (by > 0.0) {
                return Err(stop(CLOSED));
            }
        }
    }
    // A strip is part of the face it carries on.
    let mut pieces: Vec<usize> = made
        .iter()
        .filter(|(_, face)| strips.contains(face))
        .map(|(face, _)| *face)
        .collect();
    let fresh: Vec<Arc<Surface>> = made
        .iter()
        .map(|(face, _)| Arc::clone(&solid.faces[*face].surface))
        .collect();
    pieces.sort_unstable();
    for piece in pieces.into_iter().rev() {
        if let Some(wall) = wall_of(&solid, piece) {
            unite(&mut solid, piece, wall);
        }
    }
    join_walls(&mut solid, &own.carried());
    flush(&mut solid, &own);
    solid.join_edges();
    solid.compact();
    let after = Read::new(&solid, dec)?;
    let shells = solid.shells();
    if shells.len() > 1 && super::write::lumps(&solid, &shells, dec)?.len() > 1 {
        return Err(stop("the body would come apart"));
    }
    let mut new: BTreeSet<usize> = (0..solid.faces.len())
        .filter(|f| {
            fresh
                .iter()
                .any(|surface| Arc::ptr_eq(surface, &solid.faces[*f].surface))
        })
        .collect();
    for f in new.clone() {
        for u in solid.faces[f].loops.iter().flatten() {
            new.extend(after.users[u.edge].iter().map(|(face, _)| *face));
        }
    }
    super::check::sound(&after, new.into_iter(), dec)?;
    // Sides that lean may leave part of what is under a face as it goes out on
    // the other side. Then the face is still there just before that.
    if let Came::Under(deep) = judge(&own, &after, dec)? {
        let short = once(lump, named, 0.97 * deep * by, &|made, _| Ok(made), dec)?;
        let near = Move::new(read, named, 0.97 * deep * by, Way::Rounded)?;
        if !matches!(came(&near, &Read::new(&short, dec)?, dec)?, Came::There) {
            return Err(stop(CLOSED));
        }
    }
    drop(after);
    touching(&mut solid, near, dec)?;
    Ok(solid)
}

/// Makes one face of the moved face and those it has come level with.
fn flush(solid: &mut Solid, own: &Move<'_>) {
    let (plane, _) = &own.moved[&own.face];
    let Some(frame) = plane.plane_frame() else {
        return;
    };
    let next = |solid: &Solid| {
        let of = |f: &Face, frame: &Frame| {
            if f.same { frame.z } else { mul(frame.z, -1.0) }
        };
        let faces = || solid.faces.iter().enumerate();
        let mut all = faces().filter(|(_, f)| Arc::ptr_eq(&f.surface, plane));
        all.find_map(|(a, f)| {
            let edges: BTreeSet<usize> = f.loops.iter().flatten().map(|u| u.edge).collect();
            let n = of(f, frame);
            faces().find_map(|(b, g)| {
                let other = g.surface.plane_frame()?;
                let m = of(g, other);
                let level = dot(m, n) > 0.0
                    && norm(cross(m, n)) < 1e-9
                    && dot(sub(other.o, frame.o), n).abs() < 1e-6;
                let beside = g.loops.iter().flatten().any(|u| edges.contains(&u.edge));
                (a != b && level && beside).then_some((a, b))
            })
        })
    };
    while let Some((a, b)) = next(solid) {
        catallax_numbers::tick();
        let gone = solid.faces[b].clone();
        if !Arc::ptr_eq(&gone.surface, plane) {
            solid.faces[b].surface = Arc::clone(plane);
            solid.faces[b].same = solid.faces[a].same;
        }
        for origin in gone.origins {
            if !solid.faces[a].origins.contains(&origin) {
                solid.faces[a].origins.push(origin);
            }
        }
        unite(solid, b, a);
    }
}

/// Refuses a body that differs from the one before outside the layer between
/// the old place of what moved and the new one.
/// Where the face of a changed body is after a move.
enum Came {
    /// In its new place.
    There,
    Not,
    /// Gone, and all that a point of it passes with it: it has come through to
    /// the other side or into other material.
    Through,
    /// Gone, with some of what its points pass still there, because sides that
    /// lean go on over it. The material, or the gap, under it ends this far on.
    Under(f64),
}

/// Whether the face of a changed body is where the move takes it: the material
/// that a point of it passes on the way is there now, or gone.
fn came(own: &Move<'_>, read: &Read<'_>, dec: &mut Decider) -> Result<Came, Refusal> {
    let Surface::Plane(frame) = &*own.read.solid.faces[own.face].surface else {
        return Ok(Came::Not);
    };
    let faces = &read.solid.faces;
    let level = (0..faces.len()).any(|f| {
        faces[f].surface.plane_frame().is_some_and(|new| {
            (dot(sub(new.o, frame.o), own.n) - own.by).abs() <= JOINT
                && dot(read.normal(f, new.o), own.n) > 1.0 - 1e-9
        })
    });
    let points = own.read.points_in(own.face);
    // Too near a wall there is nothing to tell.
    let inside = |read: &Read<'_>, q: V, dec: &mut Decider| match read.contains(q, dec) {
        Err(refusal) if refusal.code == "tolerant.side" => Ok(None),
        told => told.map(Some),
    };
    if level {
        // Sides that lean may leave little of the face at the end of the way.
        let mut told = false;
        for p in points.iter().take(32) {
            match inside(read, along(*p, own.n, 0.5 * own.by), dec)? {
                Some(is) if is == (own.by > 0.0) => return Ok(Came::There),
                Some(_) => told = true,
                None => {}
            }
        }
        return Ok(if told { Came::Not } else { Came::There });
    }
    let (mut passed, mut left, mut deep) = (false, false, 0.0f64);
    for p in points.iter().take(32) {
        for k in 1..=16 {
            let share = if k == 16 { 0.999 } else { f64::from(k) / 16.0 };
            let q = along(*p, own.n, share * own.by);
            let (Some(was), Some(is)) = (inside(own.read, q, dec)?, inside(read, q, dec)?) else {
                continue;
            };
            if was == (own.by > 0.0) {
                break;
            }
            deep = deep.max(share);
            passed |= was != is;
            left |= was == is;
        }
    }
    Ok(match (passed, left) {
        (true, false) => Came::Through,
        // It is still there at the new plane, where the face should be.
        (true, true) if deep < 0.99 => Came::Under(deep),
        _ => Came::Not,
    })
}

fn judge(own: &Move<'_>, after: &Read<'_>, dec: &mut Decider) -> Result<Came, Refusal> {
    let start = match &*own.read.solid.faces[own.face].surface {
        Surface::Plane(frame) => frame.o,
        _ => [0.0; 3],
    };
    let [low, high] = own.heights();
    let within = |x: V| {
        let h = dot(sub(x, start), own.n);
        h >= low - JOINT && h <= high + JOINT
    };
    if let Some(p) = own.ledge(after, dec)? {
        return Err(stop(format!("it would take the face at {} with it", at(p))));
    }
    match super::wedge::differs(own.read.solid, after.solid, &within, dec)? {
        None => match came(own, after, dec)? {
            Came::Not => Err(stop(CLOSED)),
            // Whatever made the body: a side that has closed on the way leaves no face
            // there.
            Came::There if own.closed(dec)? => Err(stop(CLOSED)),
            came => Ok(came),
        },
        Some((_, x)) => Err(stop(format!(
            "the body would change away from the face, near {}",
            at(x)
        ))),
    }
}

/// The lump of a body that a face is of, by itself, with the face's number in
/// it, and the others.
fn lump_of(
    source: &Solid,
    face: usize,
    dec: &mut Decider,
) -> Result<(Solid, usize, Vec<Solid>), Refusal> {
    let shells = source.shells();
    let lumps = super::write::lumps(source, &shells, dec)?;
    let mut own = None;
    let mut rest = Vec::new();
    for (outer, voids) in lumps {
        let faces: Vec<usize> = std::iter::once(outer)
            .chain(voids)
            .flat_map(|shell| shells[shell].iter().copied())
            .collect();
        let mut lump = Solid {
            vertices: source.vertices.clone(),
            edges: source.edges.clone(),
            faces: faces.iter().map(|f| source.faces[*f].clone()).collect(),
            ..Solid::default()
        };
        lump.compact();
        match faces.iter().position(|f| *f == face) {
            Some(at) => own = Some((lump, at)),
            None => rest.push(lump),
        }
    }
    let (lump, at) = own.ok_or_else(|| stop("the face is not of a closed body"))?;
    Ok((lump, at, rest))
}

/// A body whose flat face is to be moved: the lump the face is of, and the
/// others.
pub(super) struct Given<'a> {
    source: &'a Solid,
    lump: Solid,
    face: (usize, &'a StepId),
    rest: Vec<Solid>,
}

impl<'a> Given<'a> {
    pub fn new(
        source: &'a Solid,
        face: usize,
        step: &'a StepId,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut given = unseamed(source);
        given.join_edges();
        given.compact();
        let (lump, own, rest) = lump_of(&given, face, dec)?;
        Ok(Self {
            source,
            lump,
            face: (own, step),
            rest,
        })
    }

    /// The body with the face moved by a distance along its outward normal, as
    /// `accept` takes it. What that refuses is tried another way where there is
    /// one.
    pub fn moved<T>(
        &self,
        by: f64,
        accept: &dyn Fn(Solid, &mut Decider) -> Result<T, Refusal>,
        dec: &mut Decider,
    ) -> Result<T, Refusal> {
        if !by.is_finite() || by == 0.0 {
            return Err(refuse("direct.no-change", "the distance is zero"));
        }
        let accept = |made, dec: &mut Decider| accept(self.with_the_others(made, dec)?, dec);
        once(&self.lump, self.face, by, &accept, dec)
    }

    /// The moved lump and the other lumps as one body.
    fn with_the_others(&self, mut whole: Solid, dec: &mut Decider) -> Result<Solid, Refusal> {
        let bounds = Read::new(&whole, dec)?.bounds;
        for other in &self.rest {
            if bounds.grown(1e-6).meets(&Read::new(other, dec)?.bounds) {
                // Two lumps of one body that stood apart and now meet.
                whole = super::boolean::boolean(&whole, other, super::boolean::Kind::Unite, dec)?;
            } else {
                whole.append(other);
            }
        }
        let mut near: Vec<Vec<V>> = self.source.touches.iter().map(|p| vec![*p]).collect();
        near.extend(whole.touches.drain(..).map(|p| vec![p]));
        touching(&mut whole, near, dec)?;
        Ok(whole)
    }

    /// The heights at which corners of the body lie on the way of the face, from
    /// the nearest on. What a move cannot pass mostly starts or ends at one: the
    /// ground under a boss, or the place where two sides meet.
    fn stops(&self, by: f64) -> Vec<f64> {
        let (face, _) = self.face;
        let Surface::Plane(frame) = &*self.lump.faces[face].surface else {
            return Vec::new();
        };
        let out = if self.lump.faces[face].same {
            by.signum()
        } else {
            -by.signum()
        };
        let heights = self.lump.vertices.iter();
        let mut all: Vec<f64> = heights
            .map(|v| out * dot(sub(v.p, frame.o), frame.z))
            .filter(|h| *h > 1e-3 * by.abs() && *h < by.abs() - 1e-6)
            .collect();
        all.sort_by(f64::total_cmp);
        all.dedup_by(|a, b| (*a - *b).abs() <= 1e-6);
        all
    }

    /// The refusal of a move that has no result, with how far the face can go.
    /// `spent` is the work that the move itself took. The distance is one that
    /// `made` was asked for and gave: the whole move, with every check of what it
    /// makes.
    pub fn limited(
        &self,
        by: f64,
        why: Refusal,
        spent: u64,
        made: &dyn Fn(f64, &mut Decider) -> bool,
        dec: &mut Decider,
    ) -> Refusal {
        let (way, instead) = if by > 0.0 {
            ("out", "; extrude from the face instead")
        } else {
            ("in", "; cut into the face instead")
        };
        // What a step inside says is no answer to a person.
        let detail = if why.code == CODE {
            why.detail
        } else {
            "the faces round it could not be joined up again".into()
        };
        let told = |more: String| {
            refuse(
                CODE,
                format!(
                    "the face cannot move {way} by {} mm: {detail}{more}",
                    by.abs()
                ),
            )
        };
        let search = std::cell::Cell::new(current_operation_work().used);
        let over = |tries: usize| {
            let work = current_operation_work();
            // No more than the move itself took, or little.
            work.exhausted || (tries > 0 && work.used - search.get() > spent.max(500_000))
        };
        // The search asks for the shape alone, which tells most of it.
        let (mut good, mut bad) = (0.0, by.abs());
        let mut stops = self.stops(by);
        // A corner that cannot be reached is mostly the end itself.
        let mut close = false;
        for k in 0..12 {
            if over(k) || bad - good <= 1.2e-2 * bad {
                break;
            }
            // The first step says whether it can move at all.
            let next = if k == 0 {
                1e-2 * bad
            } else if close {
                good + 0.99 * (bad - good)
            } else if stops.is_empty() {
                0.5 * (good + bad)
            } else {
                stops[stops.len() / 2]
            };
            let works = if k == 0 {
                // A move that the whole check refuses even here has no distance
                // to report; do not search the shape for one.  The search's own
                // allowance is counted after this first whole check.
                let works = made(next * by.signum(), dec);
                search.set(current_operation_work().used);
                works
            } else {
                once(
                    &self.lump,
                    self.face,
                    next * by.signum(),
                    &|_, _| Ok(()),
                    dec,
                )
                .is_ok()
            };
            if current_operation_work().exhausted {
                break;
            }
            if works {
                good = next;
            } else if k == 0 {
                return told(instead.into());
            } else {
                bad = next;
            }
            close = !works && stops.contains(&next);
            stops.retain(|h| *h > good + 1e-6 && *h < bad - 1e-6);
        }
        // What is said has to be so: that very distance is asked for.
        let mut most = good;
        for share in [1.0, 0.98, 0.9, 0.5, 0.1] {
            most = rounded(share * good);
            if most <= 1e-4 || current_operation_work().exhausted {
                break;
            }
            if made(most * by.signum(), dec) {
                return told(format!("; it can move {way} by {most} mm"));
            }
        }
        told(if most <= 1e-4 {
            instead.into()
        } else {
            String::new()
        })
    }
}

/// A distance in three digits, and no larger.
fn rounded(far: f64) -> f64 {
    if far <= 0.0 {
        return 0.0;
    }
    let scale = 10f64.powi(2 - far.log10().floor() as i32);
    (far * scale * (1.0 + 1e-12)).floor() / scale
}

/// Refuses a body that is not another with one flat face moved, by what such a
/// move may change.
pub(super) fn within(
    source: &Solid,
    face: usize,
    by: f64,
    result: &Solid,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let given = unseamed(source);
    let read = Read::new(&given, dec)?;
    let result = Read::new(result, dec)?;
    let step = StepId::new("move").map_err(|_| stop("no name for the step"))?;
    let own = Move::new(&read, (face, &step), by, Way::Rounded)?;
    let mut ways = Vec::new();
    if own.asked.get() {
        ways.push(Way::Creased);
    }
    if own.strip().is_some() {
        ways.push(Way::Strip);
    }
    let first = match judge(&own, &result, dec) {
        Err(first) => first,
        Ok(_) => return Ok(()),
    };
    for way in ways {
        let own = Move::new(&read, (face, &step), by, way)?;
        if judge(&own, &result, dec).is_ok() {
            return Ok(());
        }
    }
    Err(first)
}

/// The faces of a moved body that are not, edge for edge, those of the body it
/// was made from.
pub(super) fn changed(source: &Solid, result: &Solid) -> Vec<usize> {
    let mut given = unseamed(source);
    given.join_edges();
    let old: BTreeSet<_> = (0..given.faces.len())
        .map(|f| super::wedge::mark(&given, f))
        .collect();
    (0..result.faces.len())
        .filter(|f| !old.contains(&super::wedge::mark(result, *f)))
        .collect()
}
