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
    Curve, Foot, Frame, Node, Patch, Spline, Surface, V, add, along, cross, dist, dot, mid, mul,
    norm, sub, unit,
};
use super::solid::{Place, Read};

/// How far a fitted strip may stray from its sections, in millimetres.
pub(super) const FIT: f64 = 2e-6;

/// Two strips whose sections are no farther apart than this where they meet are
/// one strip that goes on, in millimetres.
pub(super) const NEXT: f64 = 2e-5;

/// Two directions that turn from each other by less than this go on smoothly.
pub(super) const SMOOTH: f64 = 2e-3;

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
    ///
    /// Beside it is the place that this foot has on the face or past it.
    fn foot(&self, p: V) -> (Foot, V) {
        let below = |foot: Foot| (foot, along(p, foot.normal, -foot.signed));
        let own = self.own.foot(p, None);
        // From the border itself on, though the foot may still be under the
        // point: held there it would jump once it no longer is.
        if self.own.at_border(own.uv) && !Arc::ptr_eq(&self.own, &self.surface) {
            let on = self.surface.foot_from(p, own.uv);
            // A bent face carried on may fold over. Past the fold it shows its
            // other side, and is no part of the face: the border is the end,
            // and the distance grows straight away from the place on it. What
            // rests there has left the face by as far as it is to the side of it.
            if dot(on.normal, own.normal) > 0.0 {
                return below(on);
            }
            let end = self.own.point(own.uv);
            let way = sub(p, end);
            let (gap, side) = (norm(way), 1.0_f64.copysign(own.signed));
            if gap > 1e-9 {
                let foot = Foot {
                    signed: side * gap,
                    normal: mul(way, side / gap),
                    ..own
                };
                let aside = along(way, own.normal, -dot(way, own.normal));
                return (foot, add(end, aside));
            }
        }
        below(own)
    }

    /// The second derivative, at a point of the face, of the curve on it through
    /// there with the given velocity whose surface parameters run in a straight
    /// line. `None` where the parameters give out.
    fn bend(&self, q: V, way: V) -> Option<V> {
        let surface = &self.surface;
        let uv = surface.foot_from(q, self.foot(q).0.uv).uv;
        let (_, u, v) = surface.at(uv);
        let (uu, uv_, vv) = (dot(u, u), dot(u, v), dot(v, v));
        let det = uu * vv - uv_ * uv_;
        if det <= 1e-12 * uu * vv {
            return None;
        }
        let (x, y) = (dot(way, u), dot(way, v));
        let velocity = [(x * vv - y * uv_) / det, (y * uu - x * uv_) / det];
        // The change of the velocity along the face over a thousandth of a
        // millimetre either way. It is taken from the first derivatives, which
        // do not hold where the surface's origin is: on a plane stored 500 m
        // from it, differences of points read a bend of 6e-5 for none.
        let h = 1e-3;
        let along = |s: f64| {
            let (_, u, v) = surface.at([uv[0] + s * velocity[0], uv[1] + s * velocity[1]]);
            add(mul(u, velocity[0]), mul(v, velocity[1]))
        };
        Some(mul(sub(along(h), along(-h)), 0.5 / h))
    }

    /// The signed distance from the face, outward positive, and its gradient.
    pub fn off(&self, p: V) -> (f64, V) {
        let (far, n, _) = self.rest(p);
        (far, n)
    }

    /// The same, and where a contact there is, on the face or past it.
    fn rest(&self, p: V) -> (f64, V, V) {
        let (foot, at) = self.foot(p);
        if self.same {
            (foot.signed, foot.normal, at)
        } else {
            (-foot.signed, mul(foot.normal, -1.0), at)
        }
    }
}

/// The faces of a body as supports, each carried on once.
pub(super) struct Supports<'a> {
    pub read: &'a Read<'a>,
    pub blend: Blend,
    /// The corners that each edge's round runs into.
    pub ramps: BTreeMap<usize, Vec<Ramp>>,
    /// The radius laws of the chosen edges, where their radii change.
    pub laws: Vec<Arc<Law>>,
    by: f64,
    made: RefCell<BTreeMap<usize, Support>>,
    /// The edges read so far, each with its own two faces in some order.
    read_edges: RefCell<BTreeMap<(usize, [usize; 2]), EdgeRead>>,
}

impl<'a> Supports<'a> {
    pub fn new(read: &'a Read<'a>, blend: &Blend) -> Self {
        Self {
            read,
            blend: *blend,
            ramps: BTreeMap::new(),
            laws: Vec::new(),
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
                let f = &self.read.solid.faces()[face];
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

/// A section that was found, for the search of the next to go on from: its place
/// on the edge, and from the edge's point there both contacts of a bevel. For a
/// ball it is the centre from that point, and the way that the centre goes.
pub(super) type Start = (f64, [V; 2]);

/// The face that a point of a face's surface is on once it has left the face,
/// from the side it is on, the face and the point. `None` where it has not, or
/// where a crease is in the way.
pub(super) type Over<'o> = &'o dyn Fn(usize, &Support, V) -> Option<Support>;

/// The distance of a point from the skin on one side.
///
/// The faces that go on into each other without a crease are one smooth skin,
/// and the distance from it has a gradient everywhere on the way. So a search
/// steps from face to face as the ball does, and no face has to hold it past
/// its own borders.
fn skin(i: usize, on: &mut Support, x: V, over: Over<'_>) -> (f64, V) {
    let mut been = Vec::new();
    loop {
        let (far, n, at) = on.rest(x);
        match over(i, on, at) {
            // At an edge that is not quite tight, each face may send the
            // contact to the other. Either is as good.
            Some(next) if !been.contains(&next.face) && been.len() < 16 => {
                been.push(on.face);
                *on = next;
            }
            _ => return (far, n),
        }
    }
}

/// The ball that touches both skins with its centre on a plane, given by a
/// point and its normal: the two contacts and the centre. `far` is its signed
/// distance from both.
pub(super) fn settle(
    (o, w): (V, V),
    start: V,
    far: f64,
    on: &mut [Support; 2],
    over: Over<'_>,
) -> Option<([V; 2], V)> {
    let mut c = start;
    for _ in 0..40 {
        let (a, b) = (skin(0, &mut on[0], c, over), skin(1, &mut on[1], c, over));
        let step = solve([a.1, b.1, w], [far - a.0, far - b.0, dot(w, sub(o, c))])?;
        c = add(c, step);
        if norm(step) < 1e-13 * (1.0 + far.abs()) {
            break;
        }
    }
    let (a, b) = (on[0].off(c), on[1].off(c));
    if (a.0 - far).abs() > 1e-8 || (b.0 - far).abs() > 1e-8 {
        return None;
    }
    Some(([along(c, a.1, -far), along(c, b.1, -far)], c))
}

/// Whether a ball that rolled one way at one centre rolls on to another centre
/// and way without a break.
///
/// The centre goes along a smooth curve whose direction at each place is known:
/// it is square to both contacts. The line between two places of one such curve
/// that lie close together leaves the first and reaches the second along the
/// curve. Another ball, on the other side of the part or past a bend that the
/// ball cannot follow, rolls another way or lies in another direction. So a step
/// that fails is made shorter, and where none is short enough the ball stops
/// (Allgower and Georg, "Introduction to Numerical Continuation Methods",
/// 2003, chapter 6).
pub(super) fn rolls_on([c, way]: [V; 2], [next, then]: [V; 2], radius: f64) -> bool {
    const KEEPS: f64 = 0.7;
    let step = sub(next, c);
    let long = norm(step);
    // An edge may turn at a point by as much as counts for smooth. The plane
    // square to it turns with it, and the centre steps to and fro by no more than
    // this. No other ball lies as near.
    dot(way, then) > KEEPS
        && (long < 4.0 * SMOOTH * radius
            || dot(step, way) > KEEPS * long && dot(step, then) > KEEPS * long)
}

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
    /// 1 where the first face's normal, the second's and the edge's way are a
    /// right-handed three, and -1 where they are not.
    pub hand: f64,
    /// The corners that the edge's round runs into.
    ramps: Arc<Vec<Ramp>>,
    /// The radius beside the edge, where it changes.
    law: Option<Arc<Law>>,
    /// Sections that were found already. A search goes on from the one nearest.
    known: Arc<Vec<Start>>,
    /// The curve that the sections are square to, where it is not the edge's.
    path: Option<Path>,
}

/// The way of a ball's centre, for sections square to it.
///
/// Beside a tight bend the planes square to the edge cross each other before
/// they reach the centre, though the ball goes round the bend with room to
/// spare. Planes square to the centre's own way never do.
#[derive(Clone)]
pub(super) struct Path {
    pub curve: Arc<Curve>,
    /// The farthest that the edges it stands for are from it.
    pub wide: f64,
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
    hand: f64,
    known: &'a [Start],
    ramps: &'a [Ramp],
    law: Option<&'a Law>,
    /// The radius of the whole step, the widest of its laws. A ball is grown
    /// from nothing to its radius through the sizes up to this one.
    full: f64,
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
    hand: f64,
    known: Arc<Vec<Start>>,
    ramps: Arc<Vec<Ramp>>,
    law: Option<Arc<Law>>,
    /// The farthest that an edge is from the curve that stands for it.
    wide: f64,
    /// No section is wider than this by much.
    most: f64,
}

impl Wedge {
    pub fn of(side: &Side<'_>, range: [f64; 2]) -> Self {
        let wide = side.path.as_ref().map_or(0.0, |path| path.wide);
        let size = side.blend.ball().unwrap_or(0.0);
        let offs = side.known.iter().map(|(_, off)| match side.blend.ball() {
            Some(_) => norm(off[0]),
            None => norm(off[0]).max(norm(off[1])),
        });
        Self {
            most: (offs.fold(0.0, f64::max) + size).max(wide),
            curve: Arc::clone(side.curve()),
            range,
            own: side.own.clone(),
            on: side.on.clone(),
            into: side.into,
            blend: side.blend,
            ball: side.ball,
            hand: side.hand,
            known: Arc::clone(&side.known),
            ramps: Arc::clone(&side.ramps),
            law: side.law.clone(),
            wide,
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
            hand: self.hand,
            known: &self.known,
            ramps: &self.ramps,
            law: self.law.as_deref(),
            full: self.blend.reach(),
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
        // Most points asked about are far off, and a section there is a search
        // for nothing.
        if gap > 2.0 * self.most + tol {
            return false;
        }
        // A section is a search, and the sides of the faces are one look each.
        let side = |i: usize| {
            [&self.own[i], &self.on[i]]
                .iter()
                .any(|face| self.ball * face.off(x).0 >= -tol)
        };
        if !side(0) || !side(1) {
            return false;
        }
        let Some(s) = bed.section(t).or_else(|| bed.section(t.clamp(a, b))) else {
            return false;
        };
        let p = spine(&self.curve, t).0;
        let wide =
            s.q.iter()
                .map(|q| norm(sub(*q, p)))
                .fold(self.wide, f64::max);
        if gap > 1.1 * wide + tol {
            return false;
        }
        let inner = size / speed;
        if t < a + inner || t > b - inner {
            return true;
        }
        match self.blend {
            Blend::Round(r) => norm(sub(x, s.c)) >= bed.local(p, r) - tol,
            // A section with continuous curvature lies between the chord and
            // the edge.
            Blend::Bevel(_) | Blend::Curvature { .. } => {
                let across = sub(s.q[1], s.q[0]);
                let to = sub(p, s.q[0]);
                let up = sub(to, mul(across, dot(to, across) / dot(across, across)));
                unit(up).is_none_or(|up| dot(sub(x, s.q[0]), up) >= -tol)
            }
        }
    }
}

impl Bed<'_> {
    /// The ball's radius beside a point of the edge, where the ball of the
    /// whole step has been grown to `radius`.
    fn local(&self, p: V, radius: f64) -> f64 {
        self.law
            .map_or(radius, |law| law.radius(p) * (radius / self.full))
    }

    /// The direction from the edge into one of its faces.
    fn inward(&self, i: usize, p: V, w: V) -> Option<V> {
        unit(mul(cross(self.own[i].off(p).1, w), self.into[i]))
    }

    /// The section at a place, on the faces that the contacts are on. The search
    /// goes on from the nearest section that was found already. Where there is
    /// none, or the way from there breaks off, it starts at the edge.
    pub fn section(&self, t: f64) -> Option<Section> {
        let near = |a: &&Start, b: &&Start| (a.0 - t).abs().total_cmp(&(b.0 - t).abs());
        let stay: Over<'_> = &|_, _, _| None;
        self.known
            .iter()
            .min_by(near)
            .and_then(|start| self.rolled(*start, t, &mut self.on.clone(), stay))
            .or_else(|| self.grown(t, &mut self.on.clone(), stay))
    }

    /// What a later search goes on from. `None` where the two contacts of a
    /// ball lie opposite each other, and it rolls no one way.
    fn start(&self, t: f64, s: &Section) -> Option<Start> {
        let p = spine(self.curve, t).0;
        Some(match self.blend.ball() {
            Some(_) => (t, [sub(s.c, p), s.way(self.hand)?]),
            None => (t, s.q.map(|q| sub(q, p))),
        })
    }

    /// The section at a place that the section at another leads to. The step
    /// between them is halved until each section goes on from the one before.
    fn rolled(
        &self,
        from: Start,
        t: f64,
        on: &mut [Support; 2],
        over: Over<'_>,
    ) -> Option<Section> {
        let least = 1e-2 * (t - from.0).abs();
        let (mut last, mut to) = (from, t);
        for _ in 0..256 {
            let mut next = on.clone();
            let found = self
                .found(to, last.1, &mut next, over)
                .and_then(|s| Some((s, self.start(to, &s)?)))
                .filter(|(_, start)| self.goes_on(last, *start));
            if let Some((s, start)) = found {
                *on = next;
                if (to - t).abs() <= 0.0 {
                    return Some(s);
                }
                (last, to) = (start, t);
            } else {
                let half = 0.5 * (last.0 + to);
                if (to - last.0).abs() <= least {
                    return None;
                }
                to = half;
            }
        }
        None
    }

    /// Whether one section goes on from another without a break.
    fn goes_on(&self, a: Start, b: Start) -> bool {
        match self.blend.ball() {
            Some(r) => {
                let [from, to] =
                    [a, b].map(|(t, [off, way])| [add(spine(self.curve, t).0, off), way]);
                if a.0 <= b.0 {
                    rolls_on(from, to, r)
                } else {
                    rolls_on(to, from, r)
                }
            }
            // Each contact stays on its own side of the edge.
            None => (0..2).all(|i| {
                let (x, y) = (a.1[i], b.1[i]);
                dot(x, y) > 0.7 * norm(x) * norm(y)
            }),
        }
    }

    /// The section of a ball that has grown from the edge, or of a bevel that
    /// has widened from it.
    ///
    /// The smallest ball lies in the corner between the two faces. It grows with
    /// both contacts held, by steps that the ball before foretells to within
    /// half of itself.
    fn grown(&self, t: f64, on: &mut [Support; 2], over: Over<'_>) -> Option<Section> {
        let (p, d) = spine(self.curve, t);
        let w = unit(d)?;
        let (mut size, mut to) = (0.0, 1.0);
        let mut last: Option<[V; 2]> = None;
        while size < 1.0 {
            let bed = Bed {
                blend: self.blend.sized(to),
                ..*self
            };
            let start = match last {
                Some(last) => last.map(|x| mul(x, to / size)),
                None => bed.straight(p, w)?,
            };
            let mut next = on.clone();
            let found = bed.found(t, start, &mut next, over).filter(|s| {
                let off = match self.blend.ball() {
                    Some(_) => [sub(s.c, p); 2],
                    None => s.q.map(|q| sub(q, p)),
                };
                let round = self.blend.ball().is_some();
                (0..2).all(|i| norm(sub(off[i], start[i])) <= 0.5 * norm(start[i]))
                    && (!round || s.way(self.hand).is_some_and(|way| dot(way, w) > 0.0))
            });
            if let Some(s) = found {
                *on = next;
                if to >= 1.0 {
                    return Some(s);
                }
                last = Some(match self.blend.ball() {
                    Some(_) => [sub(s.c, p); 2],
                    None => s.q.map(|q| sub(q, p)),
                });
                (size, to) = (to, 1.0);
            } else {
                to = 0.5 * (size + to);
                if to - size < 1e-3 {
                    return None;
                }
            }
        }
        None
    }

    /// The section of the two faces as they are at the edge, from its point.
    fn straight(&self, p: V, w: V) -> Option<[V; 2]> {
        Some(match self.blend {
            Blend::Round(r) | Blend::Curvature { radius: r, .. } => {
                let r = self.local(p, r);
                let n = [self.own[0].off(p).1, self.own[1].off(p).1];
                let far = self.ball * r / (1.0 + dot(n[0], n[1])).max(0.05);
                [mul(add(n[0], n[1]), far); 2]
            }
            Blend::Bevel(distances) => {
                let mut out = [[0.0; 3]; 2];
                for i in 0..2 {
                    out[i] = mul(self.inward(i, p, w)?, distances[i]);
                }
                out
            }
        })
    }

    /// The section at a place on the edge, with each contact on the face that
    /// it is on. `start` is where the search starts from the edge's point.
    fn found(
        &self,
        t: f64,
        start: [V; 2],
        on: &mut [Support; 2],
        over: Over<'_>,
    ) -> Option<Section> {
        let (p, d) = spine(self.curve, t);
        let w = unit(d)?;
        match self.blend {
            Blend::Round(r) => {
                let r = self.local(p, r);
                let (q, c) = settle((p, w), add(p, start[0]), self.ball * r, on, over)?;
                let arc = Section::round(q, c, r)?;
                if self.ramps.is_empty() {
                    return Some(arc);
                }
                let share = self.ramps.iter().fold(0.0f64, |share, ramp| {
                    share.max(ramp.share(r, dist(p, ramp.vertex)))
                });
                let smooth = Section::curvature(q, c, 1.0, |i, way| on[i].bend(q[i], way))?;
                arc.toward(r, &smooth, share)
            }
            Blend::Curvature { radius, fullness } => {
                let (q, c) = settle((p, w), add(p, start[0]), self.ball * radius, on, over)?;
                Section::curvature(q, c, fullness, |i, way| on[i].bend(q[i], way))
            }
            Blend::Bevel(distances) => {
                let mut q = [p; 2];
                for i in 0..2 {
                    let into = self.inward(i, p, w)?;
                    let mut x = add(p, start[i]);
                    for _ in 0..40 {
                        let (far, m) = skin(i, &mut on[i], x, over);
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
                    rim: None,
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
    /// The controls of the quintic from the first contact to the second, as
    /// weighted points and their weights, where the section is not an arc or a
    /// line.
    pub rim: Option<[[f64; 4]; 6]>,
}

/// A point of a rational quintic and its first two derivatives.
fn quintic(rim: &[[f64; 4]; 6], share: f64) -> [V; 3] {
    let mut rows = [*rim; 3];
    for (order, row) in rows.iter_mut().enumerate() {
        // The differences of the controls, then de Casteljau on them.
        for (done, by) in [5.0, 4.0].into_iter().take(order).enumerate() {
            for i in 0..5 - done {
                row[i] = std::array::from_fn(|k| by * (row[i + 1][k] - row[i][k]));
            }
        }
        for size in (1..6 - order).rev() {
            for i in 0..size {
                row[i] = std::array::from_fn(|k| row[i][k] + share * (row[i + 1][k] - row[i][k]));
            }
        }
    }
    let [h, d, e] = rows.map(|row| row[0]);
    let part = |x: [f64; 4]| [x[0], x[1], x[2]];
    let over = 1.0 / h[3];
    let point = mul(part(h), over);
    let first = mul(sub(part(d), mul(point, d[3])), over);
    let second = sub(sub(part(e), mul(first, 2.0 * d[3])), mul(point, e[3]));
    [point, first, mul(second, over)]
}

/// The step of the recipe from 0 to 1, three cubics that meet a quarter and
/// three quarters of the way along with their first two derivatives.
fn step(x: f64) -> f64 {
    const K: f64 = 16.0 / 3.0;
    match x {
        x if x <= 0.0 => 0.0,
        x if x >= 1.0 => 1.0,
        x if x <= 0.25 => K * x * x * x,
        x if x >= 0.75 => 1.0 - K * (1.0 - x) * (1.0 - x) * (1.0 - x),
        x => 0.5 + 2.0 * (x - 0.5) - K * (x - 0.5) * (x - 0.5) * (x - 0.5),
    }
}

/// A radius that changes along an edge: linear in the length along the input
/// edge from the end that the law starts at (RECIPE.md section 4.5.2). Past an
/// end it goes on with its slope there.
pub(super) struct Law {
    curve: Arc<Curve>,
    /// Whether the law starts at the first end of the edge's range.
    forward: bool,
    radii: [f64; 2],
    /// Places along the edge, each with the length up to it.
    table: Vec<(f64, f64)>,
}

impl Law {
    pub fn new(curve: Arc<Curve>, range: [f64; 2], forward: bool, radii: [f64; 2]) -> Self {
        const SPANS: u32 = 128;
        let speed = |t: f64| norm(spine(&curve, t).1);
        let width = (range[1] - range[0]) / f64::from(SPANS);
        let mut table = vec![(range[0], 0.0)];
        let mut total = 0.0;
        for i in 0..SPANS {
            let t = range[0] + width * f64::from(i);
            total += (speed(t) + 4.0 * speed(t + 0.5 * width) + speed(t + width)) * width / 6.0;
            table.push((t + width, total));
        }
        Self {
            curve,
            forward,
            radii,
            table,
        }
    }

    /// The place on the edge nearest a point, and how far off it is.
    fn place(&self, p: V) -> (f64, f64) {
        let mut best = (self.table[0].0, f64::MAX);
        for &(t, _) in self.table.iter().step_by(8) {
            let far = dist(spine(&self.curve, t).0, p);
            if far < best.1 {
                best = (t, far);
            }
        }
        let mut t = best.0;
        for _ in 0..40 {
            let (o, d) = spine(&self.curve, t);
            let step = dot(sub(p, o), d) / dot(d, d);
            t += step;
            if step.is_nan() || step.abs() * norm(d) < 1e-13 {
                break;
            }
        }
        (t, dist(spine(&self.curve, t).0, p))
    }

    /// The radius, where it is the same all along.
    fn constant(&self) -> Option<f64> {
        let [start, end] = self.radii;
        (start.total_cmp(&end).is_eq()).then_some(start)
    }

    /// Whether the law's edge passes through a point.
    pub fn through(&self, p: V, tol: f64) -> bool {
        let (t, far) = self.place(p);
        let (from, to) = (self.table[0].0, self.table[self.table.len() - 1].0);
        let slack = 1e-6 * (to - from);
        far <= tol && t >= from - slack && t <= to + slack
    }

    /// The radius beside a point of the edge.
    pub fn radius(&self, p: V) -> f64 {
        let (t, _) = self.place(p);
        let last = self.table.len() - 1;
        let (from, to) = (self.table[0].0, self.table[last].0);
        let long = self.table[last].1;
        let speed = |t: f64| norm(spine(&self.curve, t).1);
        let along = if t <= from {
            (t - from) * speed(from)
        } else if t >= to {
            long + (t - to) * speed(to)
        } else {
            let (a, s) = self.table[self.table.partition_point(|row| row.0 <= t) - 1];
            let width = t - a;
            s + (speed(a) + 4.0 * speed(a + 0.5 * width) + speed(t)) * width / 6.0
        };
        let mut share = along / long;
        if !self.forward {
            share = 1.0 - share;
        }
        let [start, end] = self.radii;
        (start + (end - start) * share).max(1e-7)
    }
}

/// A corner that an edge's round runs into: the edge's vertex there, and how far
/// from it the section is still not the ball's arc.
#[derive(Clone, Copy)]
pub(super) struct Ramp {
    pub vertex: V,
    pub setback: f64,
}

impl Ramp {
    /// Where the step starts and ends, as distances from the vertex.
    pub fn span(&self, radius: f64) -> [f64; 2] {
        [radius + (self.setback - radius) / 3.0, self.setback]
    }

    /// The share of the corner's section at a distance from the vertex.
    fn share(&self, radius: f64, far: f64) -> f64 {
        let [from, to] = self.span(radius);
        1.0 - step((far - from) / (to - from))
    }
}

impl Section {
    /// The section of a ball with its two contacts.
    pub fn round(q: [V; 2], c: V, radius: f64) -> Option<Self> {
        let toward = unit(sub(mid(q[0], q[1]), c))?;
        Some(Self {
            q,
            c,
            m: along(c, toward, radius),
            rim: None,
        })
    }

    /// The section of continuous curvature between a ball's contacts
    /// (RECIPE.md section 4.5.3). `bend` gives a face's second derivative at
    /// its contact for a velocity there.
    pub fn curvature(
        q: [V; 2],
        c: V,
        fullness: f64,
        bend: impl Fn(usize, V) -> Option<V>,
    ) -> Option<Self> {
        let [ra, rb] = q.map(|q| sub(q, c));
        let across = |v: V, from: V| unit(sub(v, mul(from, dot(v, from) / dot(from, from))));
        // The arc's unit tangents at both contacts, from the first to the second.
        let ta = across(rb, ra)?;
        let tb = mul(across(ra, rb)?, -1.0);
        // The length that makes the three legs of the cubic's polygon equal.
        let d = sub(q[0], q[1]);
        let sum = add(ta, tb);
        let (a2, a1, a0) = (dot(sum, sum) - 1.0, 2.0 * dot(d, sum), dot(d, d));
        let t = if a2.abs() < 1e-12 {
            -a0 / a1
        } else {
            let root = (a1 * a1 - 4.0 * a2 * a0).max(0.0).sqrt();
            let roots = [(-a1 - root) / (2.0 * a2), (-a1 + root) / (2.0 * a2)];
            roots
                .into_iter()
                .filter(|t| *t > 0.0)
                .fold(f64::MAX, f64::min)
        };
        if !(t > 0.0 && t < f64::MAX) {
            return None;
        }
        let m = 3.0 * t * fullness;
        let (ta, tb) = (mul(ta, m), mul(tb, m));
        let p1 = along(q[0], ta, 0.2);
        let p4 = along(q[1], tb, -0.2);
        let second = |next: V, end: V, bend: V| along(sub(mul(next, 2.0), end), bend, 0.05);
        let p2 = second(p1, q[0], bend(0, ta)?);
        let p3 = second(p4, q[1], bend(1, tb)?);
        let rim = [q[0], p1, p2, p3, p4, q[1]].map(|p| [p[0], p[1], p[2], 1.0]);
        Some(Self {
            q,
            c,
            m: quintic(&rim, 0.5)[0],
            rim: Some(rim),
        })
    }

    /// The same ball's arc as a rational quintic, with `share` of a section of
    /// continuous curvature in it.
    pub fn toward(&self, radius: f64, smooth: &Self, share: f64) -> Option<Self> {
        let [a, b] = self.q;
        let toward = unit(sub(self.m, self.c))?;
        let w = dot(toward, sub(a, self.c)) / radius;
        let corner = along(self.c, toward, radius / w);
        let (a, b) = ([a[0], a[1], a[2], 1.0], [b[0], b[1], b[2], 1.0]);
        let corner = [corner[0] * w, corner[1] * w, corner[2] * w, w];
        let arc: [[f64; 4]; 6] = [
            [1.0, 0.0, 0.0],
            [0.6, 0.4, 0.0],
            [0.3, 0.6, 0.1],
            [0.1, 0.6, 0.3],
            [0.0, 0.4, 0.6],
            [0.0, 0.0, 1.0],
        ]
        .map(|[x, y, z]| std::array::from_fn(|k| x * a[k] + y * corner[k] + z * b[k]));
        let full = smooth.rim?;
        let rim = std::array::from_fn(|i| {
            std::array::from_fn(|k| (1.0 - share) * arc[i][k] + share * full[i][k])
        });
        Some(Self {
            m: quintic(&rim, 0.5)[0],
            rim: Some(rim),
            ..*self
        })
    }

    /// The way that a ball rolls on: square to both contacts.
    pub fn way(&self, hand: f64) -> Option<V> {
        let [a, b] = self.q.map(|q| sub(self.c, q));
        unit(mul(cross(a, b), hand))
    }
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

/// The place on a straight edge nearest a point, and the edge's derivative.
fn nearest_place(curve: &Curve, p: V, [a, b]: [f64; 2]) -> Option<(f64, V)> {
    let mut t = 0.5 * (a + b);
    for _ in 0..30 {
        let (o, d) = spine(curve, t);
        t += dot(sub(p, o), d) / dot(d, d);
    }
    let (_, d) = spine(curve, t);
    (norm(d) > 0.0).then_some((t, d))
}

impl<'a> Side<'a> {
    /// Whether the sections are quintics.
    fn quintic(&self) -> bool {
        matches!(self.blend, Blend::Curvature { .. }) || !self.ramps.is_empty()
    }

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
            let u = solid.faces()[faces[i]]
                .loops
                .iter()
                .flatten()
                .find(|u| u.edge == edge)?;
            into[i] = if u.forward { 1.0 } else { -1.0 };
        }
        let own = faces.map(|face| supports.of(face));
        let law = {
            let e = &supports.read.solid.edges()[edge];
            let (p, within) = (e.curve.point(e.middle()), e.tol.max(1e-6));
            let mut laws = supports.laws.iter();
            laws.find(|law| law.through(p, within)).cloned()
        };
        // A radius that does not change along an edge is an ordinary round
        // there, with its exact strips.
        let (blend, law) = match law.as_deref().and_then(Law::constant) {
            Some(radius) => (Blend::Round(radius), None),
            None => (blend, law),
        };
        let mut side = Self {
            supports,
            edge,
            on: own.clone(),
            own,
            into,
            blend,
            ball: 0.0,
            hand: 1.0,
            known: Arc::default(),
            ramps: Arc::new(supports.ramps.get(&edge).cloned().unwrap_or_default()),
            law,
            path: None,
        };
        let e = &solid.edges()[edge];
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
        // The two faces meet at an angle all along, so one place tells.
        let (p, w) = e.curve.at(e.middle());
        let [a, b] = side.own.each_ref().map(|own| own.off(p).1);
        side.hand = 1f64.copysign(dot(cross(a, b), w));
        Some(side)
    }

    /// The side of a stretch of the way of a ball's centre, from the sections it
    /// was found by. It is square to that way, which goes the way `hand` says.
    pub fn along(self, on: [Support; 2], path: Path, known: Vec<Start>, hand: f64) -> Self {
        Self {
            on,
            hand,
            known: Arc::new(known),
            path: Some(path),
            ..self
        }
    }

    /// The curve that the sections are square to: the edge's, or the way of the
    /// ball's centre.
    pub fn curve(&self) -> &Arc<Curve> {
        match &self.path {
            Some(path) => &path.curve,
            None => &self.supports.read.solid.edges()[self.edge].curve,
        }
    }

    /// Whether the sections are square to the way of the ball's centre.
    pub fn on_path(&self) -> bool {
        self.path.is_some()
    }

    /// Whether one section is every section of a stretch.
    fn even(&self, range: [f64; 2]) -> bool {
        if !self.ramps.is_empty() || self.law.is_some() {
            return false;
        }
        let curve = self.curve();
        let long = curve.length(range);
        self.on.iter().all(|on| on.surface.runs_along(curve, long))
    }

    /// The direction from the edge into one of its faces.
    fn inward(&self, i: usize, p: V, w: V) -> Option<V> {
        self.bed().inward(i, p, w)
    }

    /// The radius of the ball that the round has beside a point of its edge.
    pub fn radius_at(&self, p: V) -> Option<f64> {
        match &self.law {
            Some(law) => Some(law.radius(p)),
            None => self.blend.ball(),
        }
    }

    pub fn section(&self, t: f64) -> Option<Section> {
        self.bed().section(t)
    }

    /// The section of a round whose ball has a centre near `c`, from a place
    /// close by. A bevel has no ball.
    pub fn about(&self, c: V, start: f64) -> Option<(f64, Section)> {
        self.blend.ball()?;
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
            hand: self.hand,
            known: &self.known,
            ramps: &self.ramps,
            law: self.law.as_deref(),
            full: self.blend.reach(),
        }
    }

    /// The point of the section at `t`, by its share of the way from the first
    /// contact to the second.
    pub fn point(&self, t: f64, share: f64) -> Option<V> {
        let s = self.section(t)?;
        if let Some(rim) = s.rim {
            return Some(quintic(&rim, share)[0]);
        }
        Some(match self.blend {
            Blend::Curvature { .. } => return None,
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
        if self.blend.ball().is_some() {
            let mut last: Option<(f64, f64)> = None;
            for _ in 0..12 {
                let n = unit(cross(sub(s.q[0], s.c), sub(s.q[1], s.c)))?;
                let d = spine(self.curve(), t).1;
                let off = dot(n, sub(p, s.c));
                let secant = last.map(|(at, was)| (off - was) / (t - at));
                let slope = secant.filter(|slope| slope.is_normal());
                let step = -off / slope.unwrap_or(-dot(n, d));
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
        if let Some(rim) = s.rim {
            let d = sub(s.q[1], s.q[0]);
            let mut share = dot(sub(p, s.q[0]), d) / dot(d, d);
            for _ in 0..30 {
                let [at, first, second] = quintic(&rim, share);
                let from = sub(at, p);
                let slope = dot(first, first) + dot(from, second).max(0.0);
                let step = dot(from, first) / slope;
                share -= step;
                if step.is_nan() || step.abs() < 1e-14 {
                    break;
                }
            }
            return Some((t, share));
        }
        let share = match self.blend {
            Blend::Curvature { .. } => return None,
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
    pub fn rests(&self, t: f64, from: Option<([usize; 2], Start)>) -> Option<([usize; 2], Start)> {
        let over = |_: usize, on: &Support, q: V| {
            beyond(self.supports.read, on.face, q, &|edge| edge == self.edge)
                .map(|face| self.supports.of(face))
        };
        let bed = self.bed();
        let (on, s) = if let Some((faces, start)) = from {
            let mut on = faces.map(|face| self.supports.of(face));
            let s = bed.rolled(start, t, &mut on, &over)?;
            (on, s)
        } else {
            let mut on = self.own.clone();
            let s = bed.grown(t, &mut on, &over)?;
            (on, s)
        };
        Some((on.map(|on| on.face), bed.start(t, &s)?))
    }
}

/// The face beyond the edge of a face that a point of its surface is past,
/// where the two go on without a crease there.
///
/// The edges that are being replaced are no way to another face. `own` tells
/// them.
pub(super) fn beyond(
    read: &Read<'_>,
    face: usize,
    q: V,
    own: &dyn Fn(usize) -> bool,
) -> Option<usize> {
    let f = &read.solid.faces()[face];
    if f.loops.is_empty()
        || !f.surface.foot(q, None).border && read.place(face, q, 1e-7) != Place::Out
    {
        return None;
    }
    let (near, edge) = f
        .loops
        .iter()
        .flatten()
        .filter(|u| !own(u.edge) && !read.is_seam(face, u.edge))
        .map(|u| (read.nearest_on(u.edge, q), u.edge))
        .min_by(|a, b| a.0.gap.total_cmp(&b.0.gap))?;
    let next = read.users[edge]
        .iter()
        .map(|(f, _)| *f)
        .find(|f| *f != face)?;
    let p = read.solid.edges()[edge].curve.point(near.t);
    let (a, b) = (read.normal(face, p), read.normal(next, p));
    (dot(a, b) > 0.0 && norm(cross(a, b)) < SMOOTH).then_some(next)
}

/// A stretch of an edge whose strip rests on the same two faces.
#[derive(Clone)]
pub(super) struct Stretch<'a> {
    pub side: Side<'a>,
    pub range: [f64; 2],
    /// Whether sections square to the edge make a good strip here. They do not
    /// where they crowd together at the ball's centre, or where the stretch is
    /// so short that the last digits of the edge's direction show in it.
    pub clear: bool,
}

/// How the strip of an edge rests on the faces beside it.
pub(super) enum Rests<'a> {
    On(Vec<Stretch<'a>>),
    /// The ball, or the bevel, does not come past this place on the edge.
    Off(V),
}

/// A stretch as it is kept: the faces its contacts are on, and its range.
type Kept = ([usize; 2], [f64; 2]);

/// An edge as it was read: its stretches with the sections found on the way, and
/// whether the ball's centre goes much slower than the edge anywhere.
#[derive(Clone)]
enum EdgeRead {
    On(Vec<Kept>, Arc<Vec<Start>>, bool),
    Off(V),
}

/// A centre that goes less than this share of the edge's own way has sections
/// that crowd together.
const CROWDED: f64 = 0.25;

/// A stretch shorter than this share of the ball's radius is short.
const SHORT: f64 = 0.1;

/// An edge in stretches, by the faces the contacts are on. An edge is read once,
/// whoever asks and whichever of its faces is first.
pub(super) fn stretches<'a>(side: &Side<'a>, dec: &mut Decider) -> Result<Rests<'a>, Refusal> {
    let supports = side.supports;
    let own = side.own.each_ref().map(|on| on.face);
    let find = |own: [usize; 2]| supports.read_edges.borrow().get(&(side.edge, own)).cloned();
    let round = side.blend.ball().is_some();
    let turned = |read: EdgeRead| -> EdgeRead {
        let EdgeRead::On(all, known, crowded) = read else {
            return read;
        };
        let all = all.into_iter().map(|([a, b], range)| ([b, a], range));
        // The ball's centre and its way are the same from both sides.
        let known = if round {
            known
        } else {
            Arc::new(known.iter().map(|(t, [a, b])| (*t, [*b, *a])).collect())
        };
        EdgeRead::On(all.collect(), known, crowded)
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
    let (all, known, crowded) = match found {
        EdgeRead::On(all, known, crowded) => (all, known, crowded),
        EdgeRead::Off(p) => return Ok(Rests::Off(p)),
    };
    let stretch = |(on, range): Kept| {
        let side = Side {
            on: on.map(|face| supports.of(face)),
            known: Arc::clone(&known),
            ..side.clone()
        };
        let short = side.curve().length(range) < SHORT * side.blend.reach();
        Stretch {
            // A ball that changes keeps to the planes square to its edge.
            clear: !(round && (crowded || short)) || side.even(range) || side.law.is_some(),
            side,
            range,
        }
    };
    Ok(Rests::On(all.into_iter().map(stretch).collect()))
}

fn read_edge(side: &Side<'_>, dec: &mut Decider) -> Result<EdgeRead, Refusal> {
    let e = &side.supports.read.solid.edges()[side.edge];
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
    let off = |t: f64| Ok(EdgeRead::Off(e.curve.point(t)));
    let mut out: Vec<Kept> = Vec::new();
    let mut known: Vec<Start> = Vec::new();
    let mut crowded = false;
    let least = 1e-3 * e.curve.length(e.range);
    // The last reading, and where the stretch it is in starts.
    let mut last: Option<([usize; 2], Start)> = None;
    let mut start = from;
    for t in at {
        let Some(next) = side.rests(t, last) else {
            return off(t);
        };
        if let Some((_, (s, [c, _]))) = last {
            let step = sub(e.curve.point(t), e.curve.point(s));
            let long = norm(step);
            crowded |= long > least && norm(add(step, sub(next.1.1[0], c))) < CROWDED * long;
        }
        known.push(next.1);
        while let Some(own) = last.filter(|own| own.0 != next.0) {
            // The first change after the last reading.
            let (mut low, mut high) = (own, next);
            while high.1.0 - low.1.0 > 1e-10 * (to - from) {
                dec.charge_work(16)?;
                let middle = 0.5 * (low.1.0 + high.1.0);
                let Some(there) = side.rests(middle, Some(low)) else {
                    return off(middle);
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
                return off(start);
            }
        }
        last = Some(next);
    }
    let Some((own, _)) = last else {
        return off(from);
    };
    out.push((own, [start, to]));
    // A corner of the edge may be on the border that its contact goes over, but
    // for the last digits. What is left between the two is no stretch. At an end
    // of the edge the next one starts at the border all the same, where the two
    // faces change over, and the strip beside it comes up to there.
    let short = |range: [f64; 2]| e.curve.length(range) < NEXT;
    let closed = e.ends[0] == e.ends[1];
    while out.len() > 1
        && let Some(k) = out.iter().position(|(_, range)| short(*range))
    {
        let (_, range) = out.remove(k);
        if k > 0 && (k < out.len() || closed) {
            out[k - 1].1[1] = range[1];
        } else if k == 0 && closed {
            out[0].1[0] = range[0];
        }
    }
    let known = Arc::new(known);
    // At its ends an edge may have no section though it has some all along: the
    // ball is as much too large there.
    let last = out.len() - 1;
    for (at, t) in [(0, out[0].1[0]), (last, out[last].1[1])] {
        let there = Side {
            on: out[at].0.map(|face| side.supports.of(face)),
            known: Arc::clone(&known),
            ..side.clone()
        };
        if there.section(t).is_none() {
            return off(t);
        }
    }
    Ok(EdgeRead::On(out, known, crowded))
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
        let even = side.even(range);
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
                    Blend::Curvature { .. } => None,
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
                    Blend::Curvature { .. } => None,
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
                let (surface, rails) = if side.quintic() {
                    fitted::<24>(side, range, dec)?
                } else {
                    fitted::<10>(side, range, dec)?
                };
                (surface, rails, 2.0 * FIT)
            }
        };
        // Outward is away from the ball where the material is round it.
        let foot = surface.foot(middle.m, None);
        let out = match side.blend {
            Blend::Round(_) | Blend::Curvature { .. } => mul(sub(middle.m, middle.c), -side.ball),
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
fn fitted<const N: usize>(
    side: &Side<'_>,
    range: [f64; 2],
    dec: &mut Decider,
) -> Result<(Surface, [Arc<Curve>; 2]), Lost> {
    // What one section across the edge costs beside the exact decisions.
    const SECTION: u64 = 32;
    let lost = || Lost::Folds;
    let [a, b] = range;
    let span = b - a;
    // The section as control points: for a ball the two contacts, then the
    // corner with its weight as homogeneous coordinates; for a quintic its six
    // controls, each a weighted point and its weight.
    let round = matches!(side.blend, Blend::Round(_));
    let quintic = side.quintic();
    let row = |t: f64| -> Option<[f64; N]> {
        let s = side.section(t)?;
        let mut out = [0.0; N];
        if quintic {
            for (k, control) in s.rim?.iter().enumerate() {
                out[4 * k..4 * k + 4].copy_from_slice(control);
            }
            return Some(out);
        }
        out[..3].copy_from_slice(&s.q[0]);
        out[3..6].copy_from_slice(&s.q[1]);
        if let Blend::Round(_) = side.blend {
            // The ball's radius here, which a law changes along the edge.
            let r = dist(s.c, s.q[0]);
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
    // A run into a corner bends otherwise where its step passes from one cubic
    // to the next.
    if let Some(radius) = side.blend.ball() {
        for ramp in side.ramps.iter() {
            let [from, to] = ramp.span(radius);
            let Some((t, d)) = nearest_place(side.curve(), ramp.vertex, [a, b]) else {
                continue;
            };
            let speed = norm(d);
            for share in [0.0, 0.25, 0.75, 1.0] {
                let far = from + share * (to - from);
                for at in [t - far / speed, t + far / speed] {
                    if at > a && at < b {
                        stops.push(at);
                    }
                }
            }
        }
        stops.sort_by(f64::total_cmp);
    }
    let end = stops.pop().unwrap_or(b);
    stops.dedup_by(|next, last| *next - *last < 4.0 * h);
    while stops.len() > 1 && end - stops[stops.len() - 1] < 4.0 * h {
        stops.pop();
    }
    stops.push(end);
    let node = |t: f64, stops: &[f64]| -> Option<Node<N>> {
        let m = row(t)?;
        let slope = |h: f64| -> Option<[f64; N]> {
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
            let uv = side.on[i].foot(q[i]).0.uv;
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
                for k in 0..N {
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
                    kept: Default::default(),
                }))
            };
            let point = |c: &[f64; N], at: usize| [c[at], c[at + 1], c[at + 2]];
            if quintic {
                let mut v = vec![0.0; 6];
                v.extend([1.0; 6]);
                let weights: Vec<Vec<f64>> = fit
                    .controls
                    .iter()
                    .map(|c| (0..6).map(|j| c[4 * j + 3]).collect())
                    .collect();
                let rational = weights.iter().flatten().any(|w| (w - 1.0).abs() > 1e-12);
                let surface = Surface::Patch(Patch {
                    degree: [3, 5],
                    knots: [fit.knots.clone(), v],
                    controls: fit
                        .controls
                        .iter()
                        .map(|c| {
                            (0..6)
                                .map(|j| mul(point(c, 4 * j), 1.0 / c[4 * j + 3]))
                                .collect()
                        })
                        .collect(),
                    weights: rational.then_some(weights),
                    samples: Default::default(),
                });
                return Ok((surface, [rail(0), rail(20)]));
            }
            let controls = fit
                .controls
                .iter()
                .map(|c| {
                    let (p, q) = (point(c, 0), point(c, 3));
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::{geom::dist, iges::turned};

    /// An arc of the half plane of a turned face, at most half a turn.
    fn arc(centre: [f64; 2], r: f64, from: f64, to: f64) -> Spline<3> {
        let (from, to) = (from.to_radians(), to.to_radians());
        let (half, mid) = (0.5 * (to - from), 0.5 * (to + from));
        let at = |angle: f64, far: f64| {
            let (s, c) = libm::sincos(angle);
            [centre[0] + far * c, 0.0, centre[1] + far * s]
        };
        let w = libm::cos(half);
        Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            controls: vec![at(from, r), at(mid, r / w), at(to, r)],
            weights: Some(vec![1.0, w, 1.0]),
            kept: Default::default(),
        }
    }

    /// A public part has a plane whose origin is 500 m from its face. The bend of
    /// a face, which a smooth section is made from, does not depend on it.
    #[test]
    fn the_bend_of_a_face_does_not_depend_on_where_its_origin_is() {
        let z = unit([-0.356, 0.912, 0.202]).unwrap();
        let f = Frame::new([16.4, -110_835.5, 499_999.6], z, None).unwrap();
        let far = [400_000.0, 300_000.0, 0.0];
        let support = |surface: Surface| {
            let surface = Arc::new(surface);
            Support {
                face: 0,
                own: Arc::clone(&surface),
                surface,
                same: true,
            }
        };
        let way = unit(add(f.x, mul(f.y, 0.7))).unwrap();
        for k in 0..20 {
            let q = f.point(add(far, [0.0137 * f64::from(k), 0.0, 0.0]));
            let bend = support(Surface::Plane(f)).bend(q, way).unwrap();
            assert!(norm(bend) < 1e-9, "plane {bend:?}");
        }
        // Round a cylinder of radius 5, 500 m along its axis, the bend is a fifth.
        let round = Surface::Cylinder { f, r: 5.0 };
        for k in 0..20 {
            let q = f.point([5.0, 0.0, 500_000.0 + 0.0137 * f64::from(k)]);
            let bend = support(round.clone()).bend(q, f.y).unwrap();
            assert!((norm(bend) - 0.2).abs() < 1e-6, "cylinder {}", norm(bend));
        }
    }

    /// A ring, a dome and a turned spline, each with borders that lean toward
    /// the axis. Carried on straight they pass through it and show their other
    /// side from there on. Up to the fold the foot is the one on the face
    /// carried on. Past it the foot is on the border, and never on the back.
    #[test]
    fn a_face_carried_on_ends_where_it_folds_over() {
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let vase = [[6.0, 0.0], [7.5, 3.0], [5.0, 8.0], [2.5, 12.0], [2.0, 14.0]];
        let vase = Spline {
            degree: 3,
            knots,
            controls: vase.map(|[x, z]| [x, 0.0, z]).to_vec(),
            weights: None,
            kept: Default::default(),
        };
        let shapes = [
            ("ring", arc([9.0, 0.0], 4.0, -60.0, 100.0)),
            ("dome", arc([0.0, 0.0], 8.0, -40.0, 60.0)),
            ("vase", vase),
        ];
        let straight = Frame {
            o: [0.0; 3],
            x: [1.0, 0.0, 0.0],
            y: [0.0, 1.0, 0.0],
            z: [0.0, 0.0, 1.0],
        };
        let leaning = {
            let z = unit([0.3, 0.5, 0.8]).unwrap();
            let x = unit(cross([0.0, 1.0, 0.0], z)).unwrap();
            let y = cross(z, x);
            let o = [30.0, 30.0, 20.0];
            Frame { o, x, y, z }
        };
        const BY: f64 = 60.0;
        for (name, profile) in shapes {
            for f in [straight, leaning] {
                let placed = Spline {
                    controls: profile.controls.iter().map(|c| f.point(*c)).collect(),
                    ..profile.clone()
                };
                let own = turned(&placed, &f);
                let [from, to] = own.domain()[1];
                let wide = own.carried_on(BY);
                let [low, high] = wide.domain()[1];
                let on = Support {
                    face: 0,
                    own: Arc::new(Surface::Patch(own)),
                    surface: Arc::new(Surface::Patch(wide)),
                    same: true,
                };
                let mut folded = 0;
                for [border, far] in [[from, low], [to, high]] {
                    if border.total_cmp(&far).is_eq() {
                        continue;
                    }
                    let edge = f.local(on.own.point([0.0, border]));
                    let next = f.local(on.surface.point([0.0, border + 0.01 * (far - border)]));
                    // The way along the face to the axis, where it leans to it.
                    let lean = (edge[0] - next[0]) / dist(edge, next);
                    if lean < 0.05 {
                        continue;
                    }
                    let axis = edge[0] / lean;
                    for k in 0..40 {
                        let u = 6.2 * f64::from(k) / 40.0;
                        for share in [0.02, 0.2, 0.5, 0.8, 1.2, 1.7, 2.5] {
                            let v = border + (far - border) * share * axis / BY;
                            if (v - border).abs() > (far - border).abs() {
                                continue;
                            }
                            let q = on.surface.point([u, v]);
                            let n = on.surface.normal_at([u, v]).unwrap();
                            for reach in [-0.3, -0.1, 0.1, 0.3] {
                                let reach = reach * (1.0 - share).abs() * edge[0];
                                let p = along(q, n, reach);
                                let start = on.own.foot(p, None);
                                if !on.own.at_border(start.uv) {
                                    continue;
                                }
                                let raw = on.surface.foot_from(p, start.uv);
                                folded += usize::from(dot(raw.normal, start.normal) <= 0.0);
                                let (off, way) = on.off(p);
                                assert!(
                                    dot(way, start.normal) > 0.0,
                                    "{name}: the back of the face at {u}, {share} of the way, {reach} off"
                                );
                                assert!(off.abs() <= dist(p, on.own.point(start.uv)) + 1e-9);
                                if share < 1.0 {
                                    assert!(
                                        (off - reach).abs() < 1e-7,
                                        "{name}: {off} for {reach} at {u}, {share} of the way"
                                    );
                                }
                            }
                        }
                    }
                }
                assert!(folded > 0, "{name}: nothing here goes past the fold");
            }
        }
    }
}
