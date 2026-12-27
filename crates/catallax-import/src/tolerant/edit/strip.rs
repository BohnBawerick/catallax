//! The strip that a ball rolling along an edge leaves, or a bevel cut along it.
//!
//! A strip is made of sections square to the edge. A section's two contact
//! points are on the faces beside the edge, or on the faces those go on into
//! without a crease: as the ball rolls, each contact passes from face to face
//! by itself (Vida, Martin and Varady, "A survey of blending methods that use
//! parametric surfaces", 1994, section 4). Where a face stops at a crease it is
//! carried on past it, so that a strip is whole however far it reaches, and
//! what it meets there cuts it ([`super::boolean::glue`]).

use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use super::blend::Blend;
use super::geom::{
    Curve, Foot, Frame, Node, Patch, Spline, Surface, V, add, along, cross, dot, mid, mul, norm,
    sub, unit,
};
use super::solid::{Place, Read};

/// How far a fitted strip may stray from its sections, in millimetres.
pub(super) const FIT: f64 = 2e-6;

/// Two strips whose sections are no farther apart than this where they meet are
/// one strip that goes on, in millimetres.
pub(super) const NEXT: f64 = 2e-5;

/// A face that carries one side of a strip.
#[derive(Clone, Debug)]
pub(super) struct Support {
    pub face: usize,
    /// The face's own surface.
    pub own: Arc<Surface>,
    /// The same, carried on past its borders.
    pub surface: Arc<Surface>,
    same: bool,
}

impl Support {
    /// The nearest point of the face's own surface, or, where that is on its
    /// border, the one that steps from there lead to on the surface carried on.
    /// A bent face carried on may come back past itself, and what is nearest
    /// there is no part of it.
    fn foot(&self, p: V) -> Foot {
        let own = self.own.foot(p, None);
        // From the border itself on, though the foot may still be under the
        // point: held there it would jump once it no longer is.
        if self.own.at_border(own.uv) && !Arc::ptr_eq(&self.own, &self.surface) {
            return self.surface.foot_from(p, own.uv);
        }
        own
    }

    /// The signed distance from the face, outward positive, and its gradient.
    pub fn off(&self, p: V) -> (f64, V) {
        let foot = self.foot(p);
        if self.same {
            (foot.signed, foot.normal)
        } else {
            (-foot.signed, mul(foot.normal, -1.0))
        }
    }
}

/// The faces of a body as supports, each carried on once.
pub(super) struct Supports<'a> {
    pub read: &'a Read<'a>,
    by: f64,
    made: RefCell<BTreeMap<usize, Support>>,
    /// The edges read so far, each with its own two faces in some order.
    read_edges: RefCell<BTreeMap<(usize, [usize; 2]), EdgeRead>>,
}

impl<'a> Supports<'a> {
    pub fn new(read: &'a Read<'a>, blend: &Blend) -> Self {
        Self {
            read,
            by: 8.0 * blend.reach(),
            made: RefCell::default(),
            read_edges: RefCell::default(),
        }
    }

    /// The surfaces carried on so far, each with the face's own.
    pub fn carried(&self) -> Vec<[Arc<Surface>; 2]> {
        let made = self.made.borrow();
        made.values()
            .filter(|on| !Arc::ptr_eq(&on.own, &on.surface))
            .map(|on| [Arc::clone(&on.own), Arc::clone(&on.surface)])
            .collect()
    }

    /// A face carried on past its borders.
    pub fn of(&self, face: usize) -> Support {
        let mut made = self.made.borrow_mut();
        made.entry(face)
            .or_insert_with(|| {
                let f = &self.read.solid.faces[face];
                Support {
                    face,
                    own: Arc::clone(&f.surface),
                    surface: match &*f.surface {
                        Surface::Patch(patch) => {
                            Arc::new(Surface::Patch(patch.carried_on(self.by)))
                        }
                        _ => Arc::clone(&f.surface),
                    },
                    same: f.same,
                }
            })
            .clone()
    }
}

/// A point of a curve and its derivative. Past a spline's end it goes on
/// straight.
pub(super) fn spine(curve: &Curve, t: f64) -> (V, V) {
    let Curve::Spline(s) = curve else {
        return curve.at(t);
    };
    let [low, high] = s.domain();
    let end = t.clamp(low, high);
    let (p, d) = s.at(end);
    (along(p, d, t - end), d)
}

/// Where the search for a section starts: a place on the edge, and from the
/// edge's point there the ball's centre, or both contacts of a bevel.
type Start = (f64, [V; 2]);

/// An edge with the faces its strip rests on.
#[derive(Clone)]
pub(super) struct Side<'a> {
    pub supports: &'a Supports<'a>,
    pub edge: usize,
    /// The edge's own faces, the first taking the first setback.
    pub own: [Support; 2],
    /// The faces the contacts are on.
    pub on: [Support; 2],
    /// 1 where the first or second face lies to the left of the edge.
    into: [f64; 2],
    pub blend: Blend,
    /// The side of both faces the ball is on: -1 inside the material.
    pub ball: f64,
    /// Sections that were found already. On a face away from the edge a search
    /// starts from the one nearest, since the face carried on to the edge need
    /// not hold a ball there.
    known: Arc<Vec<Start>>,
}

/// What the sections of an edge are made from: the edge's curve, its own two
/// faces, the faces the contacts are on, and the size.
#[derive(Clone, Copy)]
pub(super) struct Bed<'a> {
    curve: &'a Curve,
    own: &'a [Support; 2],
    on: &'a [Support; 2],
    into: [f64; 2],
    blend: Blend,
    ball: f64,
    known: &'a [Start],
}

/// The wedge of a stretch of an edge: what its sections are made from, kept by
/// itself for as long as the body is judged.
#[derive(Clone)]
pub(super) struct Wedge {
    curve: Arc<Curve>,
    range: [f64; 2],
    own: [Support; 2],
    on: [Support; 2],
    into: [f64; 2],
    blend: Blend,
    ball: f64,
    known: Arc<Vec<Start>>,
}

impl Wedge {
    pub fn of(stretch: &Stretch<'_>) -> Self {
        let side = &stretch.side;
        Self {
            curve: Arc::clone(side.curve()),
            range: stretch.range,
            own: side.own.clone(),
            on: side.on.clone(),
            into: side.into,
            blend: side.blend,
            ball: side.ball,
            known: Arc::clone(&side.known),
        }
    }

    fn bed(&self) -> Bed<'_> {
        Bed {
            curve: &self.curve,
            own: &self.own,
            on: &self.on,
            into: self.into,
            blend: self.blend,
            ball: self.ball,
            known: &self.known,
        }
    }

    /// Whether a point is where the strip of this stretch may change the body:
    /// between the strip and the two faces, as near as `tol`.
    ///
    /// The point is in the section nearest it. It is no farther from the edge
    /// than the contacts are, and on the side of both faces that the wedge is
    /// on: in the material under a round that takes some away, outside it
    /// under one that adds. Away from the ends of the stretch it is also beyond
    /// the strip. Near an end, strips of other edges, a ball or a flat piece
    /// end this one. Past an end the strip goes on along the edge's curve
    /// carried on, as far as it takes to leave the body or to meet the next
    /// strip. There the strip's own section says nothing.
    pub fn holds(&self, x: V, tol: f64) -> bool {
        let bed = self.bed();
        let [a, b] = self.range;
        let speed = norm(spine(&self.curve, 0.5 * (a + b)).1).max(1e-12);
        let size = self.blend.reach();
        let mut best = (f64::MAX, a);
        for k in 0..=4 {
            let mut t = a + (b - a) * f64::from(k) / 4.0;
            for _ in 0..30 {
                let (o, d) = spine(&self.curve, t);
                let step = dot(sub(x, o), d) / dot(d, d);
                t += step;
                if step.abs() * norm(d) < 1e-12 {
                    break;
                }
            }
            let gap = norm(sub(x, spine(&self.curve, t).0));
            if gap < best.0 {
                best = (gap, t);
            }
        }
        let (gap, t) = best;
        let Some(s) = bed.section(t).or_else(|| bed.section(t.clamp(a, b))) else {
            return false;
        };
        let p = spine(&self.curve, t).0;
        let wide = s.q.iter().map(|q| norm(sub(*q, p))).fold(0.0, f64::max);
        if gap > 1.1 * wide + tol {
            return false;
        }
        let side = |i: usize| {
            [&self.own[i], &self.on[i]]
                .iter()
                .any(|face| self.ball * face.off(x).0 >= -tol)
        };
        if !side(0) || !side(1) {
            return false;
        }
        let inner = size / speed;
        if t < a + inner || t > b - inner {
            return true;
        }
        match self.blend {
            Blend::Round(r) => norm(sub(x, s.c)) >= r - tol,
            Blend::Bevel(_) => {
                let across = sub(s.q[1], s.q[0]);
                let to = sub(p, s.q[0]);
                let up = sub(to, mul(across, dot(to, across) / dot(across, across)));
                unit(up).is_none_or(|up| dot(sub(x, s.q[0]), up) >= -tol)
            }
        }
    }
}

impl Bed<'_> {
    /// The direction from the edge into one of its faces.
    fn inward(&self, i: usize, p: V, w: V) -> Option<V> {
        unit(mul(cross(self.own[i].off(p).1, w), self.into[i]))
    }

    pub fn section(&self, t: f64) -> Option<Section> {
        let near = |a: &&Start, b: &&Start| (a.0 - t).abs().total_cmp(&(b.0 - t).abs());
        let known = || self.known.iter().min_by(near).map(|(_, start)| *start);
        let from = |start| self.found(t, start, &mut self.on.clone(), &|_, _, _| None);
        // On the edge's own faces the search starts at the edge itself. A
        // section farther along may stand in quite another direction.
        let own = (0..2).all(|i| self.on[i].face == self.own[i].face);
        if own {
            from(None).or_else(|| from(Some(known()?)))
        } else {
            known()
                .and_then(|start| from(Some(start)))
                .or_else(|| from(None))
        }
    }

    /// The section at a place on the edge, with each contact on the face that
    /// it is on. `start` is where the search starts from the edge's point, or
    /// `None` for the section of the two faces as they are at the edge.
    ///
    /// `over` gives the face that a point of a face's surface is on once it has
    /// left the face over an edge without a crease. The faces that go on into
    /// each other so are one smooth skin, and the distance from it has a
    /// gradient everywhere on the way. So the search steps from face to face
    /// as the ball does, and no face has to hold it past its own borders.
    fn found(
        &self,
        t: f64,
        start: Option<[V; 2]>,
        on: &mut [Support; 2],
        over: &dyn Fn(usize, &Support, V) -> Option<Support>,
    ) -> Option<Section> {
        // The distance of a point from the skin on one side.
        let off = |i: usize, on: &mut Support, x: V| -> (f64, V) {
            let mut been = Vec::new();
            loop {
                let (far, n) = on.off(x);
                match over(i, on, along(x, n, -far)) {
                    // At an edge that is not quite tight, each face may send
                    // the contact to the other. Either is as good.
                    Some(next) if !been.contains(&next.face) && been.len() < 16 => {
                        been.push(on.face);
                        *on = next;
                    }
                    _ => return (far, n),
                }
            }
        };
        let (p, d) = spine(self.curve, t);
        let w = unit(d)?;
        match self.blend {
            Blend::Round(r) => {
                let s = self.ball * r;
                let mut c = match start {
                    Some([start, _]) => add(p, start),
                    None => {
                        let n = [self.own[0].off(p).1, self.own[1].off(p).1];
                        along(p, add(n[0], n[1]), s / (1.0 + dot(n[0], n[1])).max(0.05))
                    }
                };
                for _ in 0..40 {
                    let (a, b) = (off(0, &mut on[0], c), off(1, &mut on[1], c));
                    let step = solve([a.1, b.1, w], [s - a.0, s - b.0, dot(w, sub(p, c))])?;
                    c = add(c, step);
                    if norm(step) < 1e-13 * (1.0 + r) {
                        break;
                    }
                }
                let (a, b) = (on[0].off(c), on[1].off(c));
                if (a.0 - s).abs() > 1e-8 || (b.0 - s).abs() > 1e-8 {
                    return None;
                }
                let q = [along(c, a.1, -s), along(c, b.1, -s)];
                let toward = unit(sub(mid(q[0], q[1]), c))?;
                Some(Section {
                    q,
                    c,
                    m: along(c, toward, r),
                })
            }
            Blend::Bevel(distances) => {
                let mut q = [p; 2];
                for i in 0..2 {
                    let into = self.inward(i, p, w)?;
                    let mut x = match start {
                        Some(start) => add(p, start[i]),
                        None => along(p, into, distances[i]),
                    };
                    for _ in 0..40 {
                        let (far, m) = off(i, &mut on[i], x);
                        let from = sub(x, p);
                        let size = norm(from);
                        let step = solve(
                            [m, w, mul(from, 1.0 / size)],
                            [-far, -dot(w, from), distances[i] - size],
                        )?;
                        x = add(x, step);
                        if norm(step) < 1e-13 * (1.0 + distances[i]) {
                            break;
                        }
                    }
                    if on[i].off(x).0.abs() > 1e-8 || dot(sub(x, p), into) <= 0.0 {
                        return None;
                    }
                    q[i] = x;
                }
                Some(Section {
                    q,
                    c: p,
                    m: mid(q[0], q[1]),
                })
            }
        }
    }
}

/// A section square to the edge.
#[derive(Clone, Copy, Debug)]
pub(super) struct Section {
    /// Contact points on the two faces.
    pub q: [V; 2],
    /// The ball's centre; for a bevel, the edge's own point.
    pub c: V,
    /// The strip's middle.
    pub m: V,
}

pub(super) fn solve(rows: [V; 3], rhs: [f64; 3]) -> Option<V> {
    let det = dot(rows[0], cross(rows[1], rows[2]));
    if det.abs() < 1e-9 {
        return None;
    }
    Some(mul(
        add(
            add(
                mul(cross(rows[1], rows[2]), rhs[0]),
                mul(cross(rows[2], rows[0]), rhs[1]),
            ),
            mul(cross(rows[0], rows[1]), rhs[2]),
        ),
        1.0 / det,
    ))
}

impl<'a> Side<'a> {
    /// The side of an edge between two faces. The ball is on the side of them
    /// where the material is less than half the space round the edge. `None`
    /// where the two run on smoothly anywhere along it.
    pub fn new(
        supports: &'a Supports<'a>,
        edge: usize,
        faces: [usize; 2],
        blend: Blend,
    ) -> Option<Self> {
        let solid = supports.read.solid;
        let mut into = [0.0; 2];
        for i in 0..2 {
            let u = solid.faces[faces[i]]
                .loops
                .iter()
                .flatten()
                .find(|u| u.edge == edge)?;
            into[i] = if u.forward { 1.0 } else { -1.0 };
        }
        let own = faces.map(|face| supports.of(face));
        let mut side = Self {
            supports,
            edge,
            on: own.clone(),
            own,
            into,
            blend,
            ball: 0.0,
            known: Arc::default(),
        };
        let e = &solid.edges[edge];
        let mut ball = None;
        for t in e.curve.samples(e.range) {
            let (p, d) = e.curve.at(t);
            let w = unit(d)?;
            let [x, y] = [0, 1].map(|i| {
                side.inward(i, p, w)
                    .map(|into| dot(into, side.own[1 - i].off(p).1))
            });
            let (x, y) = (x?, y?);
            if (x > 0.0) != (y > 0.0) || x.abs().min(y.abs()) <= 1e-6 {
                return None;
            }
            if *ball.get_or_insert(x > 0.0) != (x > 0.0) {
                return None;
            }
        }
        side.ball = if ball? { 1.0 } else { -1.0 };
        Some(side)
    }

    pub fn curve(&self) -> &Arc<Curve> {
        &self.supports.read.solid.edges[self.edge].curve
    }

    /// The direction from the edge into one of its faces.
    fn inward(&self, i: usize, p: V, w: V) -> Option<V> {
        self.bed().inward(i, p, w)
    }

    pub fn section(&self, t: f64) -> Option<Section> {
        self.bed().section(t)
    }

    /// The section of a round whose ball has a centre near `c`, from a place
    /// close by. A bevel has no ball.
    pub fn about(&self, c: V, start: f64) -> Option<(f64, Section)> {
        if !matches!(self.blend, Blend::Round(_)) {
            return None;
        }
        let (t, _) = self.place(c, start)?;
        Some((t, self.section(t)?))
    }

    /// What the sections of the edge are made from.
    pub fn bed(&self) -> Bed<'_> {
        Bed {
            curve: self.curve(),
            own: &self.own,
            on: &self.on,
            into: self.into,
            blend: self.blend,
            ball: self.ball,
            known: &self.known,
        }
    }

    /// The point of the section at `t`, by its share of the way from the first
    /// contact to the second.
    pub fn point(&self, t: f64, share: f64) -> Option<V> {
        let s = self.section(t)?;
        Some(match self.blend {
            Blend::Round(_) => {
                let [a, b] = s.q.map(|q| sub(q, s.c));
                let whole = norm(cross(a, b)).atan2(dot(a, b));
                let f = |x: f64| libm::sin(x * whole) / libm::sin(whole);
                add(s.c, add(mul(a, f(1.0 - share)), mul(b, f(share))))
            }
            Blend::Bevel(_) => along(s.q[0], sub(s.q[1], s.q[0]), share),
        })
    }

    /// The section a point of the strip is in and its share of the way across.
    pub fn place(&self, p: V, start: f64) -> Option<(f64, f64)> {
        let mut t = start;
        for _ in 0..30 {
            let (o, d) = spine(self.curve(), t);
            let step = dot(sub(p, o), d) / dot(d, d);
            // Past the middle of a bend the way back may be longer.
            t += step;
            if step.abs() * norm(d) < 1e-12 {
                break;
            }
        }
        let mut s = self.section(t)?;
        // That is the section's plane but for a lean: a ball need not touch its
        // faces square to the edge. The point is in the section whose contacts
        // and centre are in one plane with it.
        if matches!(self.blend, Blend::Round(_)) {
            let mut last: Option<(f64, f64)> = None;
            for _ in 0..12 {
                let n = unit(cross(sub(s.q[0], s.c), sub(s.q[1], s.c)))?;
                let d = spine(self.curve(), t).1;
                let off = dot(n, sub(p, s.c));
                let slope = match last {
                    Some((at, was)) if at != t && was != off => (off - was) / (t - at),
                    _ => -dot(n, d),
                };
                let step = -off / slope;
                if !step.is_finite() || step.abs() * norm(d) < 1e-10 {
                    break;
                }
                let Some(next) = self.section(t + step) else {
                    break;
                };
                last = Some((t, off));
                t += step;
                s = next;
            }
        }
        let share = match self.blend {
            Blend::Round(_) => {
                let [a, b, x] = [s.q[0], s.q[1], p].map(|q| sub(q, s.c));
                let n = cross(a, b);
                let whole = norm(n).atan2(dot(a, b));
                let turn = dot(cross(a, x), unit(n)?).atan2(dot(a, x));
                turn / whole
            }
            Blend::Bevel(_) => {
                let d = sub(s.q[1], s.q[0]);
                dot(sub(p, s.q[0]), d) / dot(d, d)
            }
        };
        Some((t, share))
    }

    /// The faces the contacts of the section at `t` are on, with the section. A
    /// contact that has left its face over an edge without a crease is on the
    /// face beyond. Over a crease it stays with the face, carried on. The search
    /// goes on from a section close by, as the ball does, or starts at the edge.
    fn rests(&self, t: f64, from: Option<([usize; 2], Start)>) -> Option<([usize; 2], Start)> {
        let read = self.supports.read;
        let over = |_: usize, on: &Support, q: V| {
            beyond(read, on.face, q, self.edge).map(|face| self.supports.of(face))
        };
        let rolled = from.and_then(|(faces, (_, start))| {
            let mut on = faces.map(|face| self.supports.of(face));
            let s = self.bed().found(t, Some(start), &mut on, &over)?;
            Some((s, on))
        });
        let (s, on) = rolled.or_else(|| {
            let mut on = self.own.clone();
            let s = self.bed().found(t, None, &mut on, &over)?;
            Some((s, on))
        })?;
        let p = spine(self.curve(), t).0;
        let start = match self.blend {
            Blend::Round(_) => [sub(s.c, p); 2],
            Blend::Bevel(_) => s.q.map(|q| sub(q, p)),
        };
        Some((on.map(|on| on.face), (t, start)))
    }
}

/// The face beyond the edge of a face that a point of its surface is past,
/// where the two go on without a crease there.
fn beyond(read: &Read<'_>, face: usize, q: V, own: usize) -> Option<usize> {
    let f = &read.solid.faces[face];
    if f.loops.is_empty()
        || !f.surface.foot(q, None).border && read.place(face, q, 1e-7) != Place::Out
    {
        return None;
    }
    let (near, edge) = f
        .loops
        .iter()
        .flatten()
        .filter(|u| u.edge != own && !read.is_seam(face, u.edge))
        .map(|u| (read.nearest_on(u.edge, q), u.edge))
        .min_by(|a, b| a.0.gap.total_cmp(&b.0.gap))?;
    let next = read.users[edge]
        .iter()
        .map(|(f, _)| *f)
        .find(|f| *f != face)?;
    let p = read.solid.edges[edge].curve.point(near.t);
    let (a, b) = (read.normal(face, p), read.normal(next, p));
    (dot(a, b) > 0.0 && norm(cross(a, b)) < 2e-3).then_some(next)
}

/// A stretch of an edge whose strip rests on the same two faces.
#[derive(Clone)]
pub(super) struct Stretch<'a> {
    pub side: Side<'a>,
    pub range: [f64; 2],
}

/// A stretch as it is kept: the faces its contacts are on, and its range.
type Kept = ([usize; 2], [f64; 2]);

/// The stretches of an edge with the sections found on the way.
type EdgeRead = Option<(Vec<Kept>, Arc<Vec<Start>>)>;

/// An edge in stretches, by the faces the contacts are on. `None` where a
/// section does not exist: the ball is too large for a face it would rest on.
/// An edge is read once, whoever asks and whichever of its faces is first.
pub(super) fn stretches<'a>(
    side: &Side<'a>,
    dec: &mut Decider,
) -> Result<Option<Vec<Stretch<'a>>>, Refusal> {
    let supports = side.supports;
    let own = side.own.each_ref().map(|on| on.face);
    let find = |own: [usize; 2]| supports.read_edges.borrow().get(&(side.edge, own)).cloned();
    let turned = |all: EdgeRead| -> EdgeRead {
        let (all, known) = all?;
        let all = all.into_iter().map(|([a, b], range)| ([b, a], range));
        let known = known.iter().map(|(t, [a, b])| (*t, [*b, *a]));
        Some((all.collect(), Arc::new(known.collect())))
    };
    let found = match find(own).or_else(|| find([own[1], own[0]]).map(turned)) {
        Some(found) => found,
        None => {
            let found = read_edge(side, dec)?;
            let mut all = supports.read_edges.borrow_mut();
            all.insert((side.edge, own), found.clone());
            found
        }
    };
    Ok(found.map(|(all, known)| {
        let stretch = |(on, range): Kept| Stretch {
            side: Side {
                on: on.map(|face| supports.of(face)),
                known: Arc::clone(&known),
                ..side.clone()
            },
            range,
        };
        all.into_iter().map(stretch).collect()
    }))
}

fn read_edge(side: &Side<'_>, dec: &mut Decider) -> Result<EdgeRead, Refusal> {
    let e = &side.supports.read.solid.edges[side.edge];
    let [from, to] = e.range;
    let mut at = e.curve.samples(e.range);
    at.extend((1..12).map(|k| from + (to - from) * f64::from(k) / 12.0));
    // A contact on a border is on neither side of it.
    let inset = 1e-7 * (to - from);
    at.extend([from + inset, to - inset]);
    at.retain(|t| *t > from && *t < to);
    at.sort_by(f64::total_cmp);
    at.dedup();
    dec.charge_work(16 * at.len() as u64)?;
    let mut out: Vec<Kept> = Vec::new();
    let mut known: Vec<Start> = Vec::new();
    // The last reading, and where the stretch it is in starts.
    let mut last: Option<([usize; 2], Start)> = None;
    let mut start = from;
    for t in at {
        let Some(next) = side.rests(t, last) else {
            return Ok(None);
        };
        known.push(next.1);
        while let Some(own) = last.filter(|own| own.0 != next.0) {
            // The first change after the last reading.
            let (mut low, mut high) = (own, next);
            while high.1.0 - low.1.0 > 1e-10 * (to - from) {
                dec.charge_work(16)?;
                let middle = 0.5 * (low.1.0 + high.1.0);
                let Some(there) = side.rests(middle, Some(low)) else {
                    return Ok(None);
                };
                if there.0 == own.0 {
                    low = there;
                } else {
                    high = there;
                }
            }
            known.extend([low.1, high.1]);
            out.push((own.0, [start, high.1.0]));
            start = high.1.0;
            last = Some(high);
            if out.len() > 64 {
                return Ok(None);
            }
        }
        last = Some(next);
    }
    let Some((own, _)) = last else {
        return Ok(None);
    };
    out.push((own, [start, to]));
    // A corner of the edge may be on the border that its contact goes over, but
    // for the last digits. What is left between the two is no stretch.
    let short = |range: [f64; 2]| e.curve.length(range) < NEXT;
    while out.len() > 1
        && let Some(k) = out.iter().position(|(_, range)| short(*range))
    {
        let (_, range) = out.remove(k);
        if k > 0 {
            out[k - 1].1[1] = range[1];
        } else {
            out[0].1[0] = range[0];
        }
    }
    let known = Arc::new(known);
    // At its ends an edge may have no section though it has some all along: the
    // ball is as much too large there.
    for (at, t) in [(0, from), (out.len() - 1, to)] {
        let there = Side {
            on: out[at].0.map(|face| side.supports.of(face)),
            known: Arc::clone(&known),
            ..side.clone()
        };
        if there.section(t).is_none() {
            return Ok(None);
        }
    }
    Ok(Some((out, known)))
}

/// A strip with its two contact curves, all at the edge's parameter.
pub(super) struct Strip {
    pub surface: Arc<Surface>,
    /// Whether the strip's outward normal is the surface's own.
    pub same: bool,
    pub rails: [Arc<Curve>; 2],
    /// How far the contact curves may be off the faces.
    pub off: f64,
    /// The edge's parameters that it is made for.
    pub range: [f64; 2],
}

/// Why a strip cannot be made.
pub(super) enum Lost {
    /// The ball is too large: its strip folds over itself, or a contact has no
    /// place.
    Folds,
    /// Its sections could not be followed closely enough.
    Loose,
    Refused(Refusal),
}
impl From<Refusal> for Lost {
    fn from(refusal: Refusal) -> Self {
        Self::Refused(refusal)
    }
}

impl Strip {
    pub fn of(side: &Side<'_>, range: [f64; 2], dec: &mut Decider) -> Result<Self, Lost> {
        let lost = || Lost::Folds;
        let [a, b] = range;
        let curve = side.curve();
        let first = side.section(a).ok_or_else(lost)?;
        let middle = side.section(0.5 * (a + b)).ok_or_else(lost)?;
        side.section(b).ok_or_else(lost)?;
        // A contact that goes back where the edge goes on has passed the
        // middle of the edge's bend.
        let h = 1e-4 * (b - a);
        for k in 0..=16 {
            let t = a + (b - a - h) * f64::from(k) / 16.0;
            let (_, d) = spine(curve, t);
            let (s, u) = (
                side.section(t).ok_or_else(lost)?,
                side.section(t + h).ok_or_else(lost)?,
            );
            if (0..2).any(|i| dot(sub(u.q[i], s.q[i]), d) <= 1e-6 * h * dot(d, d)) {
                return Err(lost());
            }
        }
        // One section is every section where both faces run along the edge.
        let long = curve.length(range);
        let even = side.on.iter().all(|on| on.surface.runs_along(curve, long));
        let surface = match &**curve {
            Curve::Line { d, .. } if even => {
                let d = unit(*d).ok_or_else(lost)?;
                match side.blend {
                    Blend::Round(r) => {
                        let x = unit(sub(first.m, first.c)).ok_or_else(lost)?;
                        Frame::new(first.c, d, Some(x)).map(|f| Surface::Cylinder { f, r })
                    }
                    Blend::Bevel(_) => {
                        let across = sub(first.q[1], first.q[0]);
                        Frame::new(first.q[0], cross(d, across), Some(d)).map(Surface::Plane)
                    }
                }
            }
            Curve::Ellipse { f, .. } if even && curve.radius().is_some() => {
                let at = |p: V| {
                    let l = f.local(p);
                    [l[0].hypot(l[1]), l[2]]
                };
                match side.blend {
                    Blend::Round(r) => {
                        let [major, h] = at(first.c);
                        let g = Frame {
                            o: along(f.o, f.z, h),
                            ..*f
                        };
                        // The ball's centre may be past the axis.
                        let (l, m) = (f.local(first.c), f.local(first.m));
                        if major < 1e-9 {
                            Some(Surface::Sphere { f: g, r })
                        } else if l[0] * m[0] + l[1] * m[1] > 0.0 {
                            Some(Surface::Torus {
                                f: g,
                                major,
                                minor: r,
                            })
                        } else {
                            None
                        }
                    }
                    Blend::Bevel(_) => {
                        let ([r, h], [s, k]) = (at(first.q[0]), at(first.q[1]));
                        let g = Frame {
                            o: along(f.o, f.z, h),
                            ..*f
                        };
                        Some(if (k - h).abs() < 1e-9 {
                            Surface::Plane(g)
                        } else if (r - s).abs() < 1e-9 {
                            Surface::Cylinder { f: g, r }
                        } else {
                            Surface::Cone {
                                f: g,
                                r,
                                slope: (s - r) / (k - h),
                            }
                        })
                    }
                }
            }
            _ => None,
        };
        let (surface, rails, off) = match surface {
            Some(surface) => {
                let rails = [0, 1].map(|i| {
                    let q = first.q[i];
                    Arc::new(match &**curve {
                        Curve::Ellipse { f, .. } => {
                            let l = f.local(q);
                            Curve::circle(
                                Frame {
                                    o: along(f.o, f.z, l[2]),
                                    ..*f
                                },
                                l[0].hypot(l[1]),
                            )
                        }
                        // At the edge's own parameter.
                        other => {
                            let (p, d) = other.at(a);
                            Curve::Line {
                                o: add(q, sub(other.point(0.0), p)),
                                d,
                            }
                        }
                    })
                });
                (surface, rails, 1e-9)
            }
            None => {
                let (surface, rails) = fitted(side, range, dec)?;
                (surface, rails, 2.0 * FIT)
            }
        };
        // Outward is away from the ball where the material is round it.
        let foot = surface.foot(middle.m, None);
        let out = match side.blend {
            Blend::Round(_) => mul(sub(middle.m, middle.c), -side.ball),
            Blend::Bevel(_) => {
                let e = curve.point(0.5 * (a + b));
                mul(sub(e, middle.m), -side.ball)
            }
        };
        Ok(Self {
            same: dot(foot.normal, out) > 0.0,
            surface: Arc::new(surface),
            rails,
            off,
            range,
        })
    }
}

/// A strip as a spline through sections.
fn fitted(
    side: &Side<'_>,
    range: [f64; 2],
    dec: &mut Decider,
) -> Result<(Surface, [Arc<Curve>; 2]), Lost> {
    // What one section across the edge costs beside the exact decisions.
    const SECTION: u64 = 32;
    let lost = || Lost::Folds;
    let [a, b] = range;
    let span = b - a;
    // The section as control points: contact, corner and contact, with the
    // corner's weight, as homogeneous coordinates.
    let round = matches!(side.blend, Blend::Round(_));
    let row = |t: f64| -> Option<[f64; 10]> {
        let s = side.section(t)?;
        let mut out = [0.0; 10];
        out[..3].copy_from_slice(&s.q[0]);
        out[3..6].copy_from_slice(&s.q[1]);
        if let Blend::Round(r) = side.blend {
            let toward = unit(sub(s.m, s.c))?;
            let w = dot(toward, sub(s.q[0], s.c)) / r;
            let corner = along(s.c, toward, r / w);
            for k in 0..3 {
                out[6 + k] = corner[k] * w;
            }
            out[9] = w;
        }
        Some(out)
    };
    let stops: Vec<f64> = match &**side.curve() {
        Curve::Spline(s) => s.breaks(range),
        _ => (0..=4).map(|k| a + (b - a) * f64::from(k) / 4.0).collect(),
    };
    // Derivatives are read this far to one side. Nearer stops are one: a curve
    // that was followed from its end has the shortest spans there, and what is
    // read over so little is the last digits. The fit is measured either way.
    let h = 1e-5 * span;
    let mut stops = stops;
    let end = stops.pop().unwrap_or(b);
    stops.dedup_by(|next, last| *next - *last < 4.0 * h);
    while stops.len() > 1 && end - stops[stops.len() - 1] < 4.0 * h {
        stops.pop();
    }
    stops.push(end);
    let node = |t: f64, stops: &[f64]| -> Option<Node<10>> {
        let m = row(t)?;
        let slope = |h: f64| -> Option<[f64; 10]> {
            let (p, q) = (row(t + h)?, row(t + 2.0 * h)?);
            Some(std::array::from_fn(|k| {
                (4.0 * p[k] - 3.0 * m[k] - q[k]) / (2.0 * h)
            }))
        };
        // Read on each side alone, as far as the next stop: the edge's curve
        // may bend differently before and after a knot or its own end.
        let room = [
            stops.iter().rev().find(|s| **s < t).map(|s| t - s),
            stops.iter().find(|s| **s > t).map(|s| s - t),
        ];
        let clear = room.map(|room| room.is_none_or(|room| room >= 2.0 * h));
        let (before, after) = if clear == [false; 2] {
            let h = 0.5 * room.into_iter().flatten().fold(2.0 * h, f64::min);
            (slope(-h), slope(h))
        } else {
            (
                clear[0].then(|| slope(-h)).flatten(),
                clear[1].then(|| slope(h)).flatten(),
            )
        };
        let d = [before.or(after)?, after.or(before)?];
        Some(Node { t, p: m, d })
    };
    dec.charge_work(5 * SECTION * stops.len() as u64)?;
    let mut nodes = stops
        .iter()
        .map(|t| node(*t, &stops))
        .collect::<Option<Vec<_>>>()
        .ok_or_else(lost)?;
    // The smooth pieces of the two faces that the contacts are on at a place.
    // From one piece to the next a face may bend otherwise, as where it is
    // carried on past its border, and a contact turns a corner there.
    let joints = side.on.each_ref().map(|on| on.surface.joints());
    let pieces = |t: f64| -> Option<[[usize; 2]; 2]> {
        let q = side.section(t)?.q;
        Some(std::array::from_fn(|i| {
            let uv = side.on[i].foot(q[i]).uv;
            std::array::from_fn(|k| joints[i][k].partition_point(|joint| *joint < uv[k]))
        }))
    };
    let turned = joints.iter().flatten().any(|joints| !joints.is_empty());
    // Where the first contact goes over to another piece between two places.
    let corner = |[mut low, mut high]: [f64; 2]| -> Option<f64> {
        let (ends, inset) = ([low, high], 1e-3 * (high - low).min(h));
        (low, high) = (low + inset, high - inset);
        let own = pieces(low)?;
        if own == pieces(high)? {
            return None;
        }
        while high - low > 1e-12 * span {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
                break;
            }
            if pieces(middle)? == own {
                low = middle;
            } else {
                high = middle;
            }
        }
        let least = 1e-7 * span;
        (high - ends[0] > least && ends[1] - high > least).then_some(high)
    };
    // A span depends on its own two nodes alone, so one that fits stays.
    let mut fits = vec![false; nodes.len()];
    for _ in 0..16 {
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(nodes.len());
        let mut kept = Vec::with_capacity(nodes.len());
        let mut grown = false;
        for (pair, fitted) in nodes.windows(2).zip(&fits) {
            more.push(pair[0]);
            kept.push(true);
            if *fitted {
                continue;
            }
            dec.charge_work(8 * SECTION)?;
            let mut off = 0.0f64;
            for s in [0.3, 0.5, 0.7] {
                let t = pair[0].t + s * (pair[1].t - pair[0].t);
                let (have, want) = (fit.at(t).0, row(t).ok_or_else(lost)?);
                for k in 0..10 {
                    off = off.max((have[k] - want[k]).abs());
                }
            }
            if off > FIT {
                // No number of halves comes to a corner, so it is found.
                let ends = [pair[0].t, pair[1].t];
                let at = if turned { corner(ends) } else { None };
                if let Some(at) = at {
                    dec.charge_work(8 * SECTION)?;
                    let k = stops.partition_point(|stop| *stop < at);
                    stops.insert(k, at);
                }
                let at = at.unwrap_or(0.5 * (ends[0] + ends[1]));
                more.push(node(at, &stops).ok_or_else(lost)?);
                kept.pop();
                kept.extend([false, false]);
                grown = true;
            }
        }
        more.push(nodes[nodes.len() - 1]);
        kept.push(true);
        if !grown {
            let rail = |at: usize| {
                Arc::new(Curve::Spline(Spline {
                    degree: 3,
                    knots: fit.knots.clone(),
                    controls: fit
                        .controls
                        .iter()
                        .map(|c| [c[at], c[at + 1], c[at + 2]])
                        .collect(),
                    weights: None,
                }))
            };
            let controls = fit
                .controls
                .iter()
                .map(|c| {
                    let (p, q) = ([c[0], c[1], c[2]], [c[3], c[4], c[5]]);
                    if round {
                        vec![p, [c[6] / c[9], c[7] / c[9], c[8] / c[9]], q]
                    } else {
                        vec![p, q]
                    }
                })
                .collect();
            let surface = Surface::Patch(Patch {
                degree: [3, if round { 2 } else { 1 }],
                knots: [
                    fit.knots.clone(),
                    if round {
                        vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0]
                    } else {
                        vec![0.0, 0.0, 1.0, 1.0]
                    },
                ],
                controls,
                weights: round.then(|| fit.controls.iter().map(|c| vec![1.0, c[9], 1.0]).collect()),
                samples: Default::default(),
            });
            return Ok((surface, [rail(0), rail(3)]));
        }
        nodes = more;
        fits = kept;
        if nodes.len() > 600 {
            break;
        }
    }
    Err(Lost::Loose)
}
