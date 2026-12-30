//! The share of one face: an integral round its boundary.
//!
//! In the parameters of its surface a face is a region `D`, and each property is the
//! integral over `D` of a density `g`. Green's theorem makes it one round the
//! boundary of `D`: of `H du`, where `H` is the integral of `g` across, along the
//! second parameter, from a fixed line up to the boundary. The two parameters change
//! places where that suits the face.
//!
//! **Where the boundary is** in the parameters comes from the edge in space: the
//! nearest point of the surface, followed along the edge so that a parameter that
//! closes runs on past its turn. A boundary that goes once round such a parameter
//! has the face between it and a point, such as the pole of a ball or the tip of a
//! cone, or between it and another boundary.
//!
//! **Beside a pole** the parameter that goes round says nothing of where a point is: an
//! edge that misses the pole by a rounding goes half round it all the same. So an edge
//! that comes to a pole, or as near as its tolerance, is followed only to where the
//! surface is many times wider than that. From there the boundary goes to the pole with
//! that parameter standing still, and the strip between this way and the edge is added.
//!
//! **Across** a face, whole stretches between two knots are the same for every edge.
//! Each is summed once, at some places along it, and read between them. Only the last
//! stretch, which the boundary cuts, is summed for each point.
//!
//! **Along** an edge the rule of Kronrod is halved where it is worst, until the whole
//! edge is good enough (QUADPACK's QAG). Where a face ends with its surface the sums have
//! a kink, and that costs a few halvings and not a few thousand. A
//! stretch ends where the boundary crosses a knot, so every rule sees a function
//! that is smooth.

use super::rules::{MOST, Rule, kronrod, rules};
use super::{Carrier, Edge, Face, Way, refuse};
use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{V, add, along, cross, dot, length, scaled, sub};
use catallax_shapes::binary64::{Jet, Uv};
use std::cmp::Ordering;
use std::collections::{BinaryHeap, HashMap};
use std::f64::consts::TAU;
use std::rc::Rc;

/// Where each property is among the sums: the area with its three first moments.
pub(super) const AREA: usize = 0;
/// The volume.
pub(super) const VOLUME: usize = 4;
/// The three first moments of the volume.
pub(super) const FIRST: usize = 5;
/// The six second moments, in the order of [`crate::saddle::PAIRS`].
pub(super) const SECOND: usize = 8;
/// The outward area as a vector.
pub(super) const NORMAL: usize = 14;
/// How much the area grows for each millimetre that the surface is set off: the
/// integral of the size of the sum of its two curvatures (Steiner's formula).
const GROWTH: usize = 17;
/// The area in the parameters, which tells a face from what it leaves of its surface.
const PLACE: usize = 18;
const COUNT: usize = 19;
type Sums = [f64; COUNT];

/// How the size of each property grows with the size of the solid.
const POWERS: [i32; COUNT] = [2, 3, 3, 3, 3, 4, 4, 4, 5, 5, 5, 5, 5, 5, 2, 2, 2, 1, 0];

/// Stretches of one edge that are halved at most. One that would need more keeps the
/// error it has.
const HALVED: usize = 4096;
/// How often one stretch is halved at most. It is down to its rounding long before.
const DEEP: u32 = 40;
/// The share of an edge's tolerance under which a stretch of it is halved no more.
const FINE: f64 = 0.1;
/// Places at which one edge is cut because it leaves a stretch of the parameters, besides
/// four for each stretch there is. An edge that would need more runs along a knot and to
/// and fro over it. From there on each of its places is read in the stretch it is in, and
/// the kinks cost halvings as any other.
const CUTS: usize = 64;
/// How often the way along an edge is refined to follow its turns. Where the nearest place
/// jumps to and fro between two sheets of a surface no refining makes it smooth.
const REFINED: usize = 4096;
/// The share of a stretch between knots that counts as being at its end.
const AT_KNOT: f64 = 1e-9;
/// Values of a parameter are one where they are no farther apart than this share of its
/// whole range. Rounding moves the nearest place on a face by less.
const ONE_PLACE: f64 = 1e-13;
/// The angle at which two sides of a knot make a ridge. A flatter one holds the nearest
/// place for less than a thousandth of the way that the edge is off.
const RIDGE: f64 = 1e-3;
/// How near a ridge the search for the nearest place may end when that is the ridge itself,
/// in millimetres.
const BESIDE_RIDGE: f64 = 1e-6;
/// An edge no farther off its face than this share of the size of the solid is on it.
const OFF: f64 = 1e-9;
/// Points no farther apart than this share of the size of the solid are one. The search for
/// the nearest place ends within less.
const ONE_POINT: f64 = 1e-11;
/// How wide a surface is beside a pole where an edge is no longer followed to it, in
/// shares of the size of the solid.
const BESIDE_POLE: f64 = 1e-5;
/// The same in shares of the distance at which an edge counts as coming to the pole. The
/// way it goes there is told at this place, so it has to be many times the other.
const WELL_AWAY: f64 = 16.0;
/// How far from a pole a corner can be, or how wide an end of a surface, and still stand
/// for one point, in shares of the size of the solid.
const LOOSE: f64 = 1e-3;
/// How many times further from the pole than such a corner its edges come from.
const FROM_AFAR: f64 = 4.0;
/// How far apart the ends of two edges are that do not meet at such a corner, in shares of
/// how far it is from the pole.
const APART: f64 = 0.25;
/// How much longer each stretch of an edge is than the one before it, away from a pole.
const GROWS: f64 = 6.0;

/// The sums over a face, and how far off they may be.
#[derive(Clone, Copy, Default)]
pub(super) struct Share {
    pub value: Sums,
    pub error: Sums,
}

impl Share {
    pub fn area(&self) -> f64 {
        self.value[AREA]
    }
    pub fn add(&mut self, other: &Self) {
        for k in 0..COUNT {
            self.value[k] += other.value[k];
            self.error[k] += other.error[k];
        }
    }
}

/// Adds what an outward area `n` at `p` gives to every property of the volume. The
/// divergence of each field is the property's own density.
fn flux(p: V, n: V, out: &mut Sums) {
    let through = dot(p, n);
    out[VOLUME] += through / 3.0;
    for i in 0..3 {
        out[FIRST + i] += 0.5 * p[i] * p[i] * n[i];
        out[NORMAL + i] += n[i];
    }
    for (k, (i, j)) in crate::saddle::PAIRS.into_iter().enumerate() {
        out[SECOND + k] += p[i] * p[j] * through / 5.0;
    }
}

/// One parameter cut into stretches.
struct Grid {
    /// The ends of the stretches, or none where the parameter goes on for ever.
    ends: Vec<f64>,
    closes: bool,
}

impl Grid {
    fn new(way: &Way, halved: u32) -> Self {
        let Some([low, high]) = way.limits else {
            return Self {
                ends: Vec::new(),
                closes: false,
            };
        };
        let mut ends = vec![low];
        let inner = way.breaks.iter().copied().filter(|x| *x > low && *x < high);
        for next in inner.chain([high]) {
            let last = ends[ends.len() - 1];
            if next - last <= ONE_PLACE * (high - low) {
                continue;
            }
            let parts = 1_u32 << halved;
            ends.extend((1..parts).map(|k| last + (next - last) * f64::from(k) / f64::from(parts)));
            ends.push(next);
        }
        // The last end is the end itself.
        let count = ends.len();
        ends[count - 1] = high;
        Self {
            ends,
            closes: way.closes,
        }
    }
    fn count(&self) -> usize {
        self.ends.len().saturating_sub(1)
    }
    fn turn(&self) -> f64 {
        self.ends[self.count()] - self.ends[0]
    }
    /// The stretch a value is in, counted on past the turns of a parameter that closes.
    fn cell(&self, x: f64) -> i64 {
        if self.ends.is_empty() {
            return 0;
        }
        let count = self.count();
        let turns = if self.closes {
            ((x - self.ends[0]) / self.turn()).floor()
        } else {
            0.0
        };
        let own = x - turns * self.turn();
        let at = self.ends.partition_point(|end| *end <= own).clamp(1, count) - 1;
        turns as i64 * count as i64 + at as i64
    }
    /// How far past an end of a stretch still counts as at it. Where a ridge begins to hold
    /// the nearest place or lets it go, rounding puts it to this side of the knot or to that.
    fn slack(&self, [low, high]: [f64; 2]) -> f64 {
        let wide = high - low;
        (AT_KNOT * wide).max((ONE_PLACE * self.turn()).min(1e-3 * wide))
    }
    /// The stretch in the first turn, and how far that is from the counted one.
    fn own(&self, cell: i64) -> (usize, f64) {
        if self.ends.is_empty() {
            return (0, 0.0);
        }
        let count = self.count() as i64;
        let turns = cell.div_euclid(count);
        (cell.rem_euclid(count) as usize, turns as f64 * self.turn())
    }
    fn range(&self, cell: i64) -> Option<[f64; 2]> {
        if self.ends.is_empty() {
            return None;
        }
        let (own, shift) = self.own(cell);
        Some([self.ends[own] + shift, self.ends[own + 1] + shift])
    }
    /// The counted end nearest to a value.
    fn end(&self, x: f64) -> i64 {
        let cell = self.cell(x);
        let Some([low, high]) = self.range(cell) else {
            return 0;
        };
        if x - low <= high - x { cell } else { cell + 1 }
    }
}

/// The integrals across a face, from a fixed line.
struct Inner<'a> {
    surface: &'a dyn Carrier,
    about: V,
    /// The parameter that runs across.
    across: usize,
    grids: [Grid; 2],
    /// Where every integral starts.
    base: f64,
    rule: &'a Rule,
    tables: HashMap<(usize, usize), Rc<Vec<Sums>>>,
    columns: HashMap<(usize, i64), Rc<Vec<Sums>>>,
    /// Points of the surface worked out.
    read: u64,
}

impl<'a> Inner<'a> {
    fn new(
        surface: &'a dyn Carrier,
        ways: &[Way; 2],
        about: V,
        plan: &Plan,
        rule: &'a Rule,
    ) -> Self {
        let grids = ways.each_ref().map(|way| Grid::new(way, rule.halved));
        Self {
            surface,
            about,
            across: plan.across,
            grids,
            base: plan.base,
            rule,
            tables: HashMap::new(),
            columns: HashMap::new(),
            read: 0,
        }
    }
    /// The densities at a place.
    fn density(&self, jet: &Jet) -> Sums {
        let (p, n) = (sub(jet.p, self.about), cross(jet.d[0], jet.d[1]));
        let mut out = [0.0; COUNT];
        let size = length(n);
        out[AREA] = size;
        for i in 0..3 {
            out[AREA + 1 + i] = size * p[i];
        }
        if size > 0.0 {
            // The first and second forms of the surface, the second times `size`.
            let [e, f, g] = [(0, 0), (0, 1), (1, 1)].map(|(i, j)| dot(jet.d[i], jet.d[j]));
            let [l, m, k] = jet.dd.map(|dd| dot(dd, n));
            out[GROWTH] = ((e * k - 2.0 * f * m + g * l) / (size * size)).abs();
        }
        flux(p, n, &mut out);
        out
    }
    /// The integral across from one value to another, inside one stretch.
    fn stretch(&mut self, along: f64, [from, to]: [f64; 2]) -> Sums {
        let (middle, half) = (0.5 * (from + to), 0.5 * (to - from));
        let mut out = [0.0; COUNT];
        let gauss = &self.rule.gauss;
        let mut places = [0.0; MOST];
        for (place, [x, _]) in places.iter_mut().zip(gauss) {
            *place = middle + half * x;
        }
        let mut weights = gauss.iter().map(|[_, w]| half * w);
        let mut each = |jet: Jet| {
            let weight = weights.next().expect("a weight for each place");
            for (sum, value) in out.iter_mut().zip(self.density(&jet)) {
                *sum += weight * value;
            }
        };
        let places = &places[..gauss.len()];
        self.surface.jets(self.across, along, places, &mut each);
        self.read += gauss.len() as u64;
        out
    }
    /// A whole stretch across at the places along one stretch.
    fn table(&mut self, along: usize, across: usize) -> Rc<Vec<Sums>> {
        if let Some(made) = self.tables.get(&(along, across)) {
            return Rc::clone(made);
        }
        let [low, high] = [0, 1].map(|end| self.grids[1 - self.across].ends[along + end]);
        let range = [0, 1].map(|end| self.grids[self.across].ends[across + end]);
        let rule = self.rule;
        let made = rule.nodes.points().map(|x| {
            let at = 0.5 * (low + high) + 0.5 * (high - low) * x;
            self.stretch(at, range)
        });
        let made: Rc<Vec<Sums>> = Rc::new(made.collect());
        self.tables.insert((along, across), Rc::clone(&made));
        made
    }
    /// All whole stretches between the base and a counted end, at the places along one
    /// stretch.
    fn column(&mut self, along: usize, to: i64) -> Option<Rc<Vec<Sums>>> {
        let from = self.grids[self.across].end(self.base);
        if from == to {
            return None;
        }
        if let Some(made) = self.columns.get(&(along, to)) {
            return Some(Rc::clone(made));
        }
        let mut sums = vec![[0.0; COUNT]; self.rule.nodes.points().count()];
        let side = if from < to { 1.0 } else { -1.0 };
        for cell in from.min(to)..from.max(to) {
            let (own, _) = self.grids[self.across].own(cell);
            let table = self.table(along, own);
            for (sum, part) in sums.iter_mut().zip(table.iter()) {
                for k in 0..COUNT {
                    sum[k] += side * part[k];
                }
            }
        }
        let made = Rc::new(sums);
        self.columns.insert((along, to), Rc::clone(&made));
        Some(made)
    }
    /// Values at the places along a stretch, read at one of its values.
    fn between(&self, table: &[Sums], [low, high]: [f64; 2], at: f64) -> Sums {
        let shares = self
            .rule
            .nodes
            .shares((2.0 * at - low - high) / (high - low));
        let mut out = [0.0; COUNT];
        for (share, row) in shares.iter().zip(table) {
            for k in 0..COUNT {
                out[k] += share * row[k];
            }
        }
        out
    }
    /// The stretches that a place is in.
    fn cells(&self, uv: Uv) -> [i64; 2] {
        [0, 1].map(|i| self.grids[i].cell(uv[i]))
    }
    /// The integral across from the base to a place in counted stretches.
    fn up_to(&mut self, cells: [i64; 2], uv: Uv) -> Sums {
        let (i, j) = (1 - self.across, self.across);
        let (own, shift) = self.grids[i].own(cells[i]);
        let at = uv[i] - shift;
        let Some([low, _]) = self.grids[j].range(cells[j]) else {
            return self.stretch(at, [self.base, uv[j]]);
        };
        let (_, back) = self.grids[j].own(cells[j]);
        let mut out = self.stretch(at, [low - back, uv[j] - back]);
        if self.grids[i].ends.is_empty() {
            // Such a parameter has no places to keep a stretch at.
            let from = self.grids[j].end(self.base);
            let side = if from < cells[j] { 1.0 } else { -1.0 };
            for cell in from.min(cells[j])..from.max(cells[j]) {
                let (own, _) = self.grids[j].own(cell);
                let range = [0, 1].map(|end| self.grids[j].ends[own + end]);
                let part = self.stretch(at, range);
                for k in 0..COUNT {
                    out[k] += side * part[k];
                }
            }
        } else if let Some(column) = self.column(own, cells[j]) {
            let range = [0, 1].map(|end| self.grids[i].ends[own + end]);
            let part = self.between(&column, range, at);
            for k in 0..COUNT {
                out[k] += part[k];
            }
        }
        out
    }
    /// The whole surface.
    fn whole(&mut self) -> Sums {
        let mut out = [0.0; COUNT];
        let counts = [1 - self.across, self.across].map(|i| self.grids[i].count());
        for own in 0..counts[0] {
            let range = [0, 1].map(|end| self.grids[1 - self.across].ends[own + end]);
            let [low, high] = range;
            for across in 0..counts[1] {
                let table = self.table(own, across);
                for k in 0..self.rule.gauss.len() {
                    let [x, w] = self.rule.gauss[k];
                    let at = 0.5 * (low + high) + 0.5 * (high - low) * x;
                    let part = self.between(&table, range, at);
                    for (sum, value) in out.iter_mut().zip(part) {
                        *sum += 0.5 * (high - low) * w * value;
                    }
                }
            }
        }
        out
    }
}

/// A point of a face's boundary.
#[derive(Clone, Copy)]
struct Node {
    uv: Uv,
    rate: Uv,
    /// What the strip from the face to the edge gives here.
    strip: Sums,
    gap: f64,
    speed: f64,
    /// The share by which rounding may turn the rate. Beside a pole a small step goes far
    /// round.
    noise: f64,
}

/// A side of the parameters that is one point of the surface.
#[derive(Clone, Copy, Debug)]
struct Pole {
    p: V,
    axis: usize,
    value: f64,
    /// How far the line of parameters that it is strays from its point. An end that is
    /// only nearly closed is a small ring.
    wide: f64,
}

/// Where an edge is nearest to a pole, and how far it is from it there.
type Pass = (f64, Pole, f64);

/// The end of a part of an edge that comes to a pole.
#[derive(Clone, Copy, Debug)]
struct Held {
    pole: Pole,
    /// How near the pole counts as at it, for the edges that meet here.
    close: f64,
}

/// The last way of an edge to a pole.
#[derive(Clone, Copy, Debug)]
struct Leg {
    pole: Pole,
    /// Where on the edge it starts.
    from: f64,
    /// Where it ends: at the pole, on the line that it keeps to.
    uv: Uv,
}

/// Adds the strip from a face to an edge, on the outside of the face: `to` is the way
/// from the place `p` on the face to the edge, and `own` and `dc` are how fast the two
/// ends move. `up` is given where the strip is a part of the face, and is its normal.
fn strip([p, to]: [V; 2], [own, dc]: [V; 2], up: Option<V>, out: &mut Sums) {
    let root = 0.5 * (0.6_f64).sqrt();
    for (s, w) in [
        (0.5 - root, 5.0 / 18.0),
        (0.5, 8.0 / 18.0),
        (0.5 + root, 5.0 / 18.0),
    ] {
        let at = along(p, to, s);
        let swept = scaled(cross(to, along(own, sub(dc, own), s)), w);
        flux(at, swept, out);
        if let Some(up) = up {
            let area = dot(swept, up);
            out[AREA] += area;
            for i in 0..3 {
                out[AREA + 1 + i] += area * at[i];
            }
        }
    }
}

/// Follows edges on a surface.
struct Follower<'a> {
    surface: &'a dyn Carrier,
    ways: &'a [Way; 2],
    about: V,
    reach: f64,
    poles: Vec<Pole>,
}

impl Follower<'_> {
    fn turn(&self, i: usize) -> Option<f64> {
        let way = &self.ways[i];
        way.limits
            .filter(|_| way.closes)
            .map(|[low, high]| high - low)
    }
    /// The same place in the first turn.
    fn own(&self, uv: Uv) -> Uv {
        std::array::from_fn(|i| match (self.turn(i), self.ways[i].limits) {
            (Some(turn), Some([low, _])) => low + (uv[i] - low).rem_euclid(turn),
            _ => uv[i],
        })
    }
    /// The place itself, or where the surface ends before it.
    fn held(&self, uv: Uv) -> Uv {
        std::array::from_fn(|i| match self.ways[i].limits {
            Some([low, high]) if !self.ways[i].closes => uv[i].max(low).min(high),
            _ => uv[i],
        })
    }
    /// The same place on the turn nearest to another.
    fn onto(&self, uv: Uv, near: Uv) -> Uv {
        std::array::from_fn(|i| match self.turn(i) {
            Some(turn) => uv[i] + ((near[i] - uv[i]) / turn).round() * turn,
            None => uv[i],
        })
    }
    /// How the nearest place moves while the edge goes by `dc`: the derivative of the
    /// condition that the way to the edge is square to the surface.
    fn rate(&self, jet: &Jet, c: V, dc: V, uv: Uv, ridge: [bool; 2]) -> Uv {
        let off = sub(c, jet.p);
        let held: [bool; 2] = std::array::from_fn(|i| {
            let way = &self.ways[i];
            let ends = way.limits.filter(|_| !way.closes);
            ridge[i] || ends.is_some_and(|[low, high]| uv[i] <= low || uv[i] >= high)
        });
        let pull = jet.d.map(|d| dot(d, dc));
        let first = dot(jet.d[0], jet.d[0]) - dot(off, jet.dd[0]);
        let mixed = dot(jet.d[0], jet.d[1]) - dot(off, jet.dd[1]);
        let last = dot(jet.d[1], jet.d[1]) - dot(off, jet.dd[2]);
        let over = |a: f64, b: f64| if b > 0.0 { a / b } else { 0.0 };
        match held {
            [true, true] => [0.0; 2],
            [true, false] => [0.0, over(pull[1], last)],
            [false, true] => [over(pull[0], first), 0.0],
            [false, false] => {
                let whole = first * last - mixed * mixed;
                if whole > 0.0 {
                    [
                        (pull[0] * last - pull[1] * mixed) / whole,
                        (pull[1] * first - pull[0] * mixed) / whole,
                    ]
                } else {
                    [0.0, over(pull[1], last)]
                }
            }
        }
    }
    /// The knots that hold the nearest place of a point: the surface has a ridge there, and
    /// on both sides of it the way to the point leads back to the ridge. While an edge goes
    /// by, the place stays where it is, as it does at the end of the surface.
    fn ridge(&self, c: V, uv: Uv) -> [Option<f64>; 2] {
        std::array::from_fn(|i| {
            let [low, high] = self.ways[i].limits?;
            let one = ONE_PLACE * (high - low);
            let room = (BESIDE_RIDGE / length(self.surface.jet(uv).d[i])).max(one);
            let breaks = &self.ways[i].breaks;
            let at = breaks.partition_point(|knot| *knot < uv[i]);
            let away = |knot: f64| (knot - uv[i]).abs();
            let knot = breaks[at.saturating_sub(1)..(at + 1).min(breaks.len())]
                .iter()
                .copied()
                .filter(|knot| away(*knot) <= room)
                .min_by(|a, b| away(*a).total_cmp(&away(*b)))?;
            let beside = |by: f64| {
                let mut uv = uv;
                uv[i] = knot + by;
                self.surface.jet(uv)
            };
            let off = sub(c, beside(0.0).p);
            let [before, after] = [-2.0 * one, 2.0 * one].map(|by| {
                let along = beside(by).d[i];
                dot(off, along) / (length(off) * length(along))
            });
            (before > 0.0 && after < 0.0 && before - after > RIDGE).then_some(knot)
        })
    }
    /// Whether a point so far off the surface may have another place on it as near: where
    /// the surface bends as closely as that, or has a crease that near. Anywhere else the
    /// place that the search found is the only one on its sheet, and the search over all of
    /// the surface is saved.
    fn forks(&self, uv: Uv, jet: &Jet, gap: f64) -> bool {
        // How far the surface bends out of its own plane, and not how its parameters run:
        // beside a pole they crowd together on a face that is nearly flat.
        let square = cross(jet.d[0], jet.d[1]);
        let bends = |k: usize, i: usize, j: usize| {
            let flat = length(jet.d[i]) * length(jet.d[j]) * length(square);
            10.0 * gap * dot(jet.dd[k], square).abs() > flat
        };
        if bends(0, 0, 0) || bends(1, 0, 1) || bends(2, 1, 1) {
            return true;
        }
        (0..2).any(|i| {
            let slope = length(jet.d[i]);
            let Some([low, high]) = self.ways[i].limits else {
                return false;
            };
            let (near, one) = (4.0 * gap / slope, ONE_PLACE * (high - low));
            let breaks = &self.ways[i].breaks;
            let from = breaks.partition_point(|knot| *knot < uv[i] - near);
            let mut knots = breaks[from..]
                .iter()
                .take_while(|knot| **knot <= uv[i] + near);
            knots.any(|knot| {
                let [before, after] = [-2.0 * one, 2.0 * one].map(|by| {
                    let mut uv = uv;
                    uv[i] = knot + by;
                    self.surface.jet(self.held(uv)).d[i]
                });
                length(cross(before, after)) > RIDGE * length(before) * length(after)
            })
        })
    }
    /// If the surface stays beside a point all the way from one place to another. Over a
    /// crease it does, and from one sheet of it to another it does not.
    fn beside_all_along(&self, c: V, from: Uv, to: Uv, gap: f64) -> bool {
        let to = self.onto(to, from);
        [0.25, 0.5, 0.75].into_iter().all(|s| {
            let uv = std::array::from_fn(|i| from[i] + s * (to[i] - from[i]));
            length(sub(c, self.surface.jet(self.held(self.own(uv))).p)) <= 4.0 * gap
        })
    }
    fn node(&self, edge: &Edge<'_>, t: f64, near: Option<Uv>) -> Result<Node, Refusal> {
        let [c, dc] = edge.path.at(t);
        let read = |uv: Uv| {
            let uv = self.held(uv);
            let jet = self.surface.jet(uv);
            (uv, jet, length(sub(c, jet.p)))
        };
        let (mut uv, mut jet, mut gap) = read(self.surface.foot(c, near.map(|uv| self.own(uv))));
        if near.is_some() && gap > OFF * self.reach {
            // The start may have led to another sheet of the surface. Beside a crease two
            // places are nearly as near, and the start leads to the one or the other from
            // one point of the edge to the next: only the nearer of them changes once.
            let lost = gap > 4.0 * edge.tolerance + 1e-7 * self.reach;
            if lost || self.forks(uv, &jet, gap) {
                let other = read(self.surface.nearest(c, uv));
                if lost && other.2 < 0.5 * gap
                    || other.2 < gap && self.beside_all_along(c, uv, other.0, gap)
                {
                    (uv, jet, gap) = other;
                }
            }
        }
        if !gap.is_finite() || !uv[0].is_finite() || !uv[1].is_finite() {
            return Err(refuse(
                "measure.edge-off-face",
                "an edge has a point that is not on its face",
            ));
        }
        let mut ridge = [false; 2];
        if gap > OFF * self.reach {
            let held = self.ridge(c, uv);
            for i in 0..2 {
                if let Some(knot) = held[i] {
                    (uv[i], ridge[i]) = (knot, true);
                    jet = self.surface.jet(uv);
                }
            }
        }
        let rate = self.rate(&jet, c, dc, uv, ridge);
        let mut beside = [0.0; COUNT];
        if gap > 0.0 {
            let own = add(scaled(jet.d[0], rate[0]), scaled(jet.d[1], rate[1]));
            let ends = [sub(jet.p, self.about), sub(c, jet.p)];
            strip(ends, [own, dc], None, &mut beside);
        }
        if let Some(near) = near {
            uv = self.onto(uv, near);
        }
        let flat = length(jet.d[0]) * length(jet.d[1]);
        let noise = if flat > 0.0 {
            4.0 * f64::EPSILON * (length(c) + self.reach) * length(jet.dd[1]) / flat
        } else {
            0.0
        };
        Ok(Node {
            uv,
            rate,
            strip: beside,
            gap,
            speed: length(dc),
            noise,
        })
    }
    /// What an edge gives beside a pole: the strip from the line that the boundary keeps
    /// to there.
    fn beside(&self, edge: &Edge<'_>, t: f64, leg: &Leg) -> Result<Node, Refusal> {
        let [c, dc] = edge.path.at(t);
        let mut node = self.node(edge, t, None)?;
        let axis = leg.pole.axis;
        node.uv[1 - axis] = leg.uv[1 - axis];
        node.rate[1 - axis] = 0.0;
        // The boundary may have come to the pole on another turn than the surface has.
        let jet = self.surface.jet(self.own(node.uv));
        let up = cross(jet.d[0], jet.d[1]);
        let size = length(up);
        let up = scaled(up, if size > 0.0 { 1.0 / size } else { 0.0 });
        let ends = [sub(jet.p, self.about), sub(c, jet.p)];
        node.strip = [0.0; COUNT];
        let own = scaled(jet.d[axis], node.rate[axis]);
        strip(ends, [own, dc], Some(up), &mut node.strip);
        node.noise = 0.0;
        Ok(node)
    }
    /// How near a pole an edge counts as at it.
    fn close(&self, edge: &Edge<'_>) -> f64 {
        (2.0 * edge.tolerance).max(1e-7 * self.reach)
    }
    /// How near a pole each edge of a boundary counts as at it. `passes` is where each is
    /// nearest to a pole.
    ///
    /// An edge that ends at a pole goes on through it, so a corner that a file has moved
    /// along the edge is a little beside the pole and lies on the edge still. Such a corner
    /// stands for the pole: its edges come from much further away, and they cross at the
    /// pole or end apart by about as much as the corner is off it. What lies between the two
    /// is weighed with the strips. A corner beside a pole where the edges do meet is where
    /// it is.
    fn closes(&self, row: &[super::Use], edges: &[Edge<'_>], passes: &[Vec<Pass>]) -> Vec<f64> {
        let own: Vec<f64> = row
            .iter()
            .map(|used| self.close(&edges[used.edge]))
            .collect();
        let mut out = own.clone();
        let ends = |used: &super::Use| {
            let edge = &edges[used.edge];
            let [from, to] = edge.range.map(|t| edge.path.at(t)[0]);
            if used.forward { [from, to] } else { [to, from] }
        };
        for k in 0..row.len() {
            let next = (k + 1) % row.len();
            let ([before, end], [start, after]) = (ends(&row[k]), ends(&row[next]));
            for pole in &self.poles {
                let far = |p: V| length(sub(p, pole.p));
                let away = far(end).max(far(start));
                if away > LOOSE * self.reach || far(before).min(far(after)) < FROM_AFAR * away {
                    continue;
                }
                let reaches = |at: usize| {
                    let same = |other: &Pole| length(sub(other.p, pole.p)) <= 0.0;
                    let near = own[at].max(pole.wide);
                    passes[at]
                        .iter()
                        .any(|(_, other, far)| same(other) && *far <= near)
                };
                let apart = length(sub(end, start)) > APART * away;
                if apart || (reaches(k) && reaches(next)) {
                    for at in [k, next] {
                        out[at] = out[at].max(away * (1.0 + 1e-9));
                    }
                }
            }
        }
        out
    }
    /// The pole at a point of an edge.
    fn pole_at(&self, p: V, close: f64) -> Option<Held> {
        self.poles
            .iter()
            .find(|pole| length(sub(pole.p, p)) <= close)
            .map(|pole| Held { pole: *pole, close })
    }
    /// The places where an edge is nearest to a pole, with how far it is there.
    fn passes(&self, edge: &Edge<'_>) -> Vec<Pass> {
        let [from, to] = edge.range;
        let mut ends = vec![from];
        ends.extend(edge.breaks.iter().copied().filter(|t| *t > from && *t < to));
        ends.push(to);
        let times: Vec<f64> = ends
            .windows(2)
            .flat_map(|pair| {
                let [a, b] = [pair[0], pair[1]];
                (0..16).map(move |k| a + (b - a) * f64::from(k) / 16.0)
            })
            .chain([to])
            .collect();
        let mut out = Vec::new();
        for pole in &self.poles {
            let far = |t: f64| length(sub(edge.path.at(t)[0], pole.p));
            let seen: Vec<f64> = times.iter().map(|t| far(*t)).collect();
            let count = times.len();
            for k in 0..count {
                let [before, after] = [k.saturating_sub(1), (k + 1).min(count - 1)];
                if seen[k] > seen[before] || seen[k] > seen[after] {
                    continue;
                }
                // Thirds, since the distance has a corner at the pole.
                let [mut low, mut high] = [times[before], times[after]];
                for _ in 0..90 {
                    let third = (high - low) / 3.0;
                    if far(low + third) < far(high - third) {
                        high -= third;
                    } else {
                        low += third;
                    }
                }
                let t = 0.5 * (low + high);
                out.push((t, *pole, far(t)));
            }
        }
        out
    }
    /// The places where an edge goes through a pole, its two ends always among them.
    fn cuts(&self, edge: &Edge<'_>, passes: &[Pass], close: f64) -> Vec<(f64, Option<Held>)> {
        let [from, to] = edge.range;
        let mut out = vec![(from, self.pole_at(edge.path.at(from)[0], close))];
        for (t, pole, far) in passes {
            // An end is among them already.
            let inside = (t - from).min(to - t) > 1e-9 * (to - from);
            if inside && *far <= close {
                out.push((*t, Some(Held { pole: *pole, close })));
            }
        }
        out.push((to, self.pole_at(edge.path.at(to)[0], close)));
        out.sort_by(|a, b| a.0.total_cmp(&b.0));
        out.dedup_by(|b, a| b.0 - a.0 <= 1e-9 * (to - from));
        out
    }
    /// The last way of a part of an edge to the pole at one of its ends.
    fn leg(&self, run: &Run<'_>, end: usize) -> Result<Option<Leg>, Refusal> {
        let Some(Held { pole, close }) = run.held[end] else {
            return Ok(None);
        };
        let [own, other] = [run.ends[end], run.ends[1 - end]];
        // The radius of the line round the pole that a place of the edge is on.
        let round = 1 - pole.axis;
        let turn = self.ways[round]
            .limits
            .map_or(TAU, |[low, high]| high - low);
        let wide = |t: f64| {
            let c = run.edge.path.at(t)[0];
            let place = self.held(self.surface.foot(c, None));
            length(self.surface.jet(place).d[round]) * turn / TAU
        };
        // Never past the middle, so that two poles leave each other room.
        let middle = 0.5 * (own + other);
        let room = (WELL_AWAY * close)
            .max(BESIDE_POLE * self.reach)
            .min(0.5 * wide(middle));
        let (mut near, mut from) = (own, middle);
        if wide(own) < 0.5 * room {
            for _ in 0..60 {
                let t = 0.5 * (near + from);
                if wide(t) < room {
                    near = t;
                } else {
                    from = t;
                }
            }
        }
        let mut uv = self.node(run.edge, from, None)?.uv;
        // A ring that just touches its axis has both its ends at one point. The edge is at
        // the one that it comes from.
        let there = |other: &&Pole| length(sub(other.p, pole.p)) <= close;
        let apart = |other: &&Pole| (uv[other.axis] - other.value).abs();
        let pole = self
            .poles
            .iter()
            .filter(there)
            .min_by(|a, b| apart(a).total_cmp(&apart(b)))
            .copied()
            .unwrap_or(pole);
        uv[pole.axis] = pole.value;
        Ok(Some(Leg { pole, from, uv }))
    }
    /// Reads where a part of an edge runs, close enough to follow every turn.
    fn walk(&self, run: &mut Run<'_>, near: Option<Uv>) -> Result<(), Refusal> {
        let [from, to] = run.ends;
        run.legs = [self.leg(run, 0)?, self.leg(run, 1)?];
        for (held, leg) in run.held.iter_mut().zip(&run.legs) {
            if let (Some(held), Some(leg)) = (held, leg) {
                held.pole = leg.pole;
            }
        }
        let mut last;
        if let Some(leg) = run.legs[0] {
            run.stations.push((from, leg.uv));
            last = (leg.from, self.node(run.edge, leg.from, Some(leg.uv))?);
        } else {
            last = (from, self.node(run.edge, from, near)?);
        }
        run.stations.push((last.0, last.1.uv));
        let ends = run.stretches();
        let mut goals: Vec<f64> = ends
            .windows(2)
            .flat_map(|pair| {
                let [a, b] = [pair[0], pair[1]];
                (1..=4).map(move |k| {
                    if k == 4 {
                        b
                    } else {
                        a + (b - a) * f64::from(k) / 4.0
                    }
                })
            })
            .collect();
        // Beside a pole there is nothing to follow.
        let ends = [0, 1].map(|end| run.legs[end].map_or(run.ends[end], |leg| leg.from));
        let ahead = (to - from).signum();
        goals.retain(|t| ahead * (t - ends[0]) > 0.0 && ahead * (ends[1] - t) >= 0.0);
        let mut refined = 0;
        for goal in goals {
            let mut steps = vec![goal];
            while let Some(t) = steps.last().copied() {
                let node = self.node(run.edge, t, Some(last.1.uv))?;
                let smooth = (0..2).all(|i| {
                    let Some(turn) = self.turn(i) else {
                        return true;
                    };
                    let went = node.uv[i] - last.1.uv[i];
                    let told = 0.5 * (node.rate[i] + last.1.rate[i]) * (t - last.0);
                    went.abs() <= 0.2 * turn && (went - told).abs() <= 0.2 * turn
                });
                refined += usize::from(!smooth);
                if smooth || steps.len() > 40 || refined > REFINED {
                    run.stations.push((t, node.uv));
                    last = (t, node);
                    steps.pop();
                } else {
                    steps.push(0.5 * (last.0 + t));
                }
            }
        }
        if let Some(leg) = &mut run.legs[1] {
            // It is told on the turn that the edge has come to.
            leg.uv = self.onto(leg.uv, last.1.uv);
            leg.uv[leg.pole.axis] = leg.pole.value;
            run.stations.push((to, leg.uv));
        }
        Ok(())
    }
}

/// A part of an edge, as a boundary travels it.
struct Run<'a> {
    edge: &'a Edge<'a>,
    index: usize,
    /// Its first and last parameter on the way.
    ends: [f64; 2],
    held: [Option<Held>; 2],
    /// Its last way to the pole at either end.
    legs: [Option<Leg>; 2],
    /// Where it passes beside a pole, and how far it goes on there until it is as far
    /// again.
    beside: Rc<[[f64; 2]]>,
    /// Where it runs in the parameters of the surface, in the order of travel.
    stations: Vec<(f64, Uv)>,
    seen: HashMap<u64, Node>,
}

impl Run<'_> {
    /// The way to a pole that a parameter is on.
    fn leg(&self, t: f64) -> Option<&Leg> {
        (0..2).find_map(|end| {
            let leg = self.legs[end].as_ref()?;
            let own = self.ends[end];
            ((t - own).abs() < (leg.from - own).abs()).then_some(leg)
        })
    }
    /// Its ends and the places between them where the curve may bend, in order.
    fn stretches(&self) -> Vec<f64> {
        let [from, to] = self.ends;
        let (low, high) = (from.min(to), from.max(to));
        let least = 1e-12 * (high - low);
        let mut out = vec![low];
        let mut inner = self.edge.breaks.clone();
        // Beside a pole an edge turns by the inverse of the distance, which no rule sums
        // from close by to far away at once.
        let own = self.ends.iter().zip(&self.legs);
        let legs = own.filter_map(|(own, leg)| Some([*own, leg.as_ref()?.from - own]));
        let inside = self
            .beside
            .iter()
            .filter(|[at, _]| *at >= low && *at <= high);
        let beside = inside.flat_map(|[at, step]| [[*at, *step], [*at, -step]]);
        for [at, mut step] in legs.chain(beside) {
            inner.push(at);
            while step.abs() > least && step.abs() < high - low {
                inner.push(at + step);
                step *= GROWS;
            }
        }
        inner.sort_by(f64::total_cmp);
        for t in inner.into_iter().chain([high]) {
            if t - out[out.len() - 1] > least && t <= high {
                out.push(t);
            }
        }
        let count = out.len();
        out[count - 1] = high;
        if from > to {
            out.reverse();
        }
        out
    }
    /// About where it is at a parameter.
    fn near(&self, t: f64) -> Uv {
        let side = if self.ends[0] <= self.ends[1] {
            1.0
        } else {
            -1.0
        };
        let after = self
            .stations
            .partition_point(|(at, _)| side * at <= side * t)
            .clamp(1, self.stations.len() - 1);
        let ((a, p), (b, q)) = (self.stations[after - 1], self.stations[after]);
        let share = if (b - a).abs() > 0.0 {
            (t - a) / (b - a)
        } else {
            0.0
        };
        std::array::from_fn(|i| p[i] + (q[i] - p[i]) * share)
    }
}

/// A part of a boundary in the parameters.
enum Piece<'a> {
    Run(Box<Run<'a>>),
    /// A straight line: along the side at a pole, or over the slip between two edges.
    Line(Uv, Uv),
}

impl Piece<'_> {
    fn at(&mut self, t: f64, by: &Follower<'_>) -> Result<Node, Refusal> {
        match self {
            Self::Run(run) => {
                if let Some(node) = run.seen.get(&t.to_bits()) {
                    return Ok(*node);
                }
                let node = match run.leg(t) {
                    Some(leg) => by.beside(run.edge, t, leg)?,
                    None => by.node(run.edge, t, Some(run.near(t)))?,
                };
                run.seen.insert(t.to_bits(), node);
                Ok(node)
            }
            Self::Line(from, to) => {
                let rate = [to[0] - from[0], to[1] - from[1]];
                Ok(Node {
                    uv: [from[0] + rate[0] * t, from[1] + rate[1] * t],
                    rate,
                    strip: [0.0; COUNT],
                    gap: 0.0,
                    speed: 0.0,
                    noise: 0.0,
                })
            }
        }
    }
    fn shift(&mut self, by: Uv) {
        let moved = |uv: &mut Uv| *uv = [uv[0] + by[0], uv[1] + by[1]];
        match self {
            Self::Run(run) => {
                run.stations.iter_mut().for_each(|(_, uv)| moved(uv));
                run.legs
                    .iter_mut()
                    .flatten()
                    .for_each(|leg| moved(&mut leg.uv));
            }
            Self::Line(from, to) => [from, to].into_iter().for_each(moved),
        }
    }
    /// About how long it is in space.
    fn long(&self) -> f64 {
        match self {
            Self::Run(run) => {
                let at = |t: f64| run.edge.path.at(t)[0];
                let pairs = run.stations.windows(2);
                pairs
                    .map(|pair| length(sub(at(pair[1].0), at(pair[0].0))))
                    .sum()
            }
            Self::Line(..) => 0.0,
        }
    }
    fn places(&self) -> Vec<Uv> {
        match self {
            Self::Run(run) => run.stations.iter().map(|(_, uv)| *uv).collect(),
            Self::Line(from, to) => vec![*from, *to],
        }
    }
}

/// One closed boundary, and how often it goes round each parameter.
struct Outline<'a> {
    pieces: Vec<Piece<'a>>,
    wound: [i64; 2],
}

/// Which way a face is summed.
struct Plan {
    across: usize,
    base: f64,
    /// Whether the base may be anywhere, as no turn is left open and no pole is met.
    free: bool,
    /// The whole surface in the parameters, where the face may be what its boundary leaves
    /// of it.
    all: Option<f64>,
}

/// What some of a boundary gives.
#[derive(Clone, Copy, Default)]
struct Part {
    value: Sums,
    error: Sums,
    /// The sum of the sizes, for the rounding.
    size: Sums,
    long: f64,
    gap: f64,
}

/// A stretch of a boundary with what it gives.
#[derive(Clone, Copy, Default)]
struct Stretch {
    ends: [f64; 2],
    depth: u32,
    part: Part,
    /// The error that halving it may still take away.
    left: Sums,
}

/// How bad a stretch is, and which one it is.
struct Worst(f64, usize);

impl Ord for Worst {
    fn cmp(&self, other: &Self) -> Ordering {
        self.0.total_cmp(&other.0).then(other.1.cmp(&self.1))
    }
}
impl PartialOrd for Worst {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Worst {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Worst {}

/// The share of what the tolerances leave open that the sums may be off besides.
const MEANT: f64 = 1e-2;

/// How well the area in the parameters is known, in shares of the box round the boundary.
const TELLS: f64 = 1e-6;

/// The share of a face.
pub(super) fn share(
    face: &Face<'_>,
    edges: &[Edge<'_>],
    about: V,
    reach: f64,
    within: f64,
    dec: &mut Decider,
) -> Result<Share, Refusal> {
    let mut on = |same: bool| on_side(face, same, edges, about, reach, within, dec);
    match on(face.same) {
        // On its other side the boundary goes round it the right way.
        Err(refusal) if face.loops_tell && refusal.code == OPEN => on(!face.same),
        share => share,
    }
}

/// The share of a face whose outward side is that of its derivatives' product or not.
fn on_side(
    face: &Face<'_>,
    same: bool,
    edges: &[Edge<'_>],
    about: V,
    reach: f64,
    within: f64,
    dec: &mut Decider,
) -> Result<Share, Refusal> {
    let surface = &*face.surface;
    let mut ways = surface.ways();
    let closed = close_ends(face, edges, &mut ways, reach);
    let follower = Follower {
        surface,
        ways: &ways,
        about,
        reach,
        poles: poles(surface, &ways),
    };
    let side = if same { 1.0 } else { -1.0 };
    let mut outlines = Vec::with_capacity(face.loops.len());
    for row in &face.loops {
        let outline = outline(row, edges, side, &follower)?;
        let read: usize = outline
            .pieces
            .iter()
            .map(|piece| piece.places().len())
            .sum();
        dec.charge_work(1 + read as u64)?;
        outlines.push(outline);
    }
    let mut plan = plan(&mut outlines, &ways, side)?;
    let wide = extent(&outlines, &plan);
    let cut = close_in(&ways, wide, &mut plan);
    // What the tolerances leave open of the area, as in [`stated`]: the rim is not known
    // any better, so there is no use in summing along it as if it were.
    let runs = outlines.iter().flat_map(|own| &own.pieces);
    let long: f64 = runs.map(|piece| piece.long()).sum();
    let swept = long * tolerance(face, edges);
    let whole: f64 = closed.iter().map(|end| end.open).sum();
    let left_open: f64 = closed
        .iter()
        .filter(|end| end.is_reached(&outlines, &plan))
        .map(|end| end.open)
        .sum();
    // Every piece of the boundary has the same part of what the face is allowed.
    let count: usize = outlines.iter().map(|own| own.pieces.len()).sum();
    let part_of = 1.0 / count.max(1) as f64;
    let allowed: Sums = std::array::from_fn(|k| match k {
        // It only weighs a tolerance, and has a corner where the curvatures cancel.
        GROWTH => f64::INFINITY,
        // Its sign tells a face from the rest of its surface, and that is all it is for.
        // Where an edge runs along the end of the surface it has a kink wherever the edge
        // is just over it, and following each to the last digit costs all the time.
        PLACE if plan.all.is_some() && !outlines.is_empty() => {
            let [u, v] = wide.map(|[low, high]| high - low);
            TELLS * u * v
        }
        PLACE => f64::INFINITY,
        _ => (within * reach.powi(POWERS[k])).max(match k {
            AREA => MEANT * swept,
            _ if k < VOLUME => MEANT * swept * reach,
            // It has to show whether the faces close.
            _ if (NORMAL..GROWTH).contains(&k) => 0.1 * MEANT * swept,
            _ => 0.0,
        }),
    });
    let mut last: Option<Part> = None;
    for (at, rule) in rules().iter().enumerate() {
        let mut inner = Inner::new(surface, &cut, about, &plan, rule);
        let mut part = Part::default();
        for piece in outlines.iter_mut().flat_map(|own| &mut own.pieces) {
            round(
                piece,
                &follower,
                &mut inner,
                &allowed.map(|own| own * part_of),
                &mut part,
            )?;
            dec.charge_work(1 + inner.read / 8)?;
            inner.read = 0;
        }
        // A boundary round a face that looks the other way than its surface runs the
        // other way round in the parameters. The fluxes turn twice.
        for k in [AREA, AREA + 1, AREA + 2, AREA + 3, GROWTH, PLACE] {
            part.value[k] *= side;
        }
        // A face is no less than nothing and no more than its whole surface. Where the angle
        // at a pole leaves a turn open, this tells.
        let place = part.value[PLACE];
        let turns = match plan.all {
            Some(_) if outlines.is_empty() || place < 0.0 => 1.0,
            Some(all) if place > all * (1.0 + 2.0 * TELLS) => -1.0,
            _ => 0.0,
        };
        let left_open = if turns == 0.0 { left_open } else { whole };
        if turns != 0.0 {
            let whole = inner.whole();
            for k in 0..PLACE {
                part.value[k] += turns
                    * if k < VOLUME || k == GROWTH {
                        whole[k]
                    } else {
                        side * whole[k]
                    };
                part.size[k] += whole[k].abs();
            }
            dec.charge_work(1 + inner.read / 8)?;
        }
        if !part.value.iter().chain(&part.error).all(|x| x.is_finite()) {
            return Err(refuse(
                "measure.edge-off-face",
                "a boundary has a place that has no number on its face",
            ));
        }
        if let Some(before) = last {
            let apart: Sums = std::array::from_fn(|k| (part.value[k] - before.value[k]).abs());
            let settled = (0..GROWTH).all(|k| apart[k] <= allowed[k].max(1e-13 * part.size[k]));
            if settled || at + 1 == rules().len() {
                let mut share = stated(face, edges, reach, &part, &apart);
                // The disc in an end that is only nearly closed is no part of any face.
                for k in (0..GROWTH).filter(|k| POWERS[*k] >= 2) {
                    share.error[k] += left_open * reach.powi(POWERS[k] - 2);
                }
                if share.area() < -share.error[AREA] {
                    return Err(open("its boundary runs the wrong way round it"));
                }
                return Ok(share);
            }
        }
        last = Some(part);
    }
    unreachable!("the last rule gives an answer")
}

/// How far a face or its edges may be off.
fn tolerance(face: &Face<'_>, edges: &[Edge<'_>]) -> f64 {
    let uses = face.loops.iter().flatten();
    uses.map(|used| edges[used.edge].tolerance)
        .fold(face.tolerance, f64::max)
}

/// The sums of a face with their errors.
fn stated(face: &Face<'_>, edges: &[Edge<'_>], reach: f64, part: &Part, apart: &Sums) -> Share {
    let mut out = Share {
        value: part.value,
        error: std::array::from_fn(|k| {
            apart[k] + part.error[k] + 8.0 * f64::EPSILON * part.size[k]
        }),
    };
    let uses = || face.loops.iter().flatten();
    // Where two edges do not end at one point, the boundary is open by as much.
    let corner = openings(face, edges).fold(0.0, f64::max);
    let corner = corner * corner * uses().count() as f64;
    let own = tolerance(face, edges);
    // A gap that is only rounding is no tolerance.
    let gap = if part.gap > 1e-12 * reach {
        part.gap
    } else {
        0.0
    };
    let off = own.max(gap);
    // A surface set off sweeps its area, and that area changes along its rim and, where
    // it is curved, all over.
    let volume = part.value[AREA] * off;
    let area = (part.long + part.value[GROWTH].abs()) * off;
    for k in 0..COUNT {
        out.error[k] += match k {
            AREA => area,
            _ if k < VOLUME => area * reach + volume,
            VOLUME => volume,
            _ if k < SECOND => volume * reach,
            _ if k < NORMAL => volume * reach * reach,
            // The strips close the boundary but for the corners.
            _ => off * off * face.loops.iter().flatten().count() as f64,
        };
        let arm = match k {
            AREA => 1.0,
            _ if k < VOLUME => reach,
            VOLUME => reach,
            _ if k < SECOND => reach * reach,
            _ if k < NORMAL => reach * reach * reach,
            _ => 1.0,
        };
        out.error[k] += corner * arm;
    }
    out
}

/// The two points at which an edge is used to begin and to end.
fn ends_of(edges: &[Edge<'_>], used: &super::Use) -> [V; 2] {
    let edge = &edges[used.edge];
    let [from, to] = edge.range.map(|t| edge.path.at(t)[0]);
    if used.forward { [from, to] } else { [to, from] }
}

/// How far apart each edge of a face ends and the next one begins.
fn openings<'a>(face: &'a Face<'_>, edges: &'a [Edge<'_>]) -> impl Iterator<Item = f64> + 'a {
    face.loops.iter().flat_map(move |row| {
        let next = row.iter().cycle().skip(1);
        row.iter()
            .zip(next)
            .map(move |(a, b)| length(sub(ends_of(edges, a)[1], ends_of(edges, b)[0])))
    })
}

/// An end of a surface that is nearly closed and stands for a point.
struct Closed {
    axis: usize,
    value: f64,
    /// The area that is left open there.
    open: f64,
}

impl Closed {
    /// Whether a face goes to it: its boundary comes there, or goes round the surface with
    /// the face on this side. A part that was cut off below it has nothing to do with it.
    fn is_reached(&self, outlines: &[Outline<'_>], plan: &Plan) -> bool {
        let here = |axis: usize, value: f64| axis == self.axis && (value - self.value).abs() <= 0.0;
        let wound: i64 = outlines.iter().map(|own| own.wound[1 - self.axis]).sum();
        let pieces = outlines.iter().flat_map(|own| &own.pieces);
        let mut held = pieces.filter_map(|piece| match piece {
            Piece::Run(run) => Some(run.held.iter().flatten()),
            Piece::Line(..) => None,
        });
        outlines.is_empty()
            || (wound != 0 && here(plan.across, plan.base))
            || held.any(|mut held| held.any(|own| here(own.pole.axis, own.pole.value)))
    }
}

/// Takes each end of a surface that is nearly closed for the point it stands for.
///
/// A line turned about an axis that it ends a little beside leaves a ring there, as wide
/// as the digits of the file leave out. No edge runs round it, so the boundary of the face
/// says that there is nothing to close: the face goes on to a point.
fn close_ends(face: &Face<'_>, edges: &[Edge<'_>], ways: &mut [Way; 2], reach: f64) -> Vec<Closed> {
    const PLACES: u32 = 8;
    let mut closed = Vec::new();
    for axis in 0..2 {
        let (Some(ends), Some([low, high])) = (ways[axis].limits, ways[1 - axis].limits) else {
            continue;
        };
        if ways[axis].closes || !ways[1 - axis].closes {
            continue;
        }
        for end in ends {
            if ways[axis].points.contains(&end) {
                continue;
            }
            let ring: Vec<V> = (0..PLACES)
                .map(|k| {
                    let mut uv = [low + (high - low) * f64::from(k) / f64::from(PLACES); 2];
                    uv[axis] = end;
                    face.surface.jet(uv).p
                })
                .collect();
            let middle = ring.iter().fold([0.0; 3], |sum, p| add(sum, *p));
            let middle = scaled(middle, 1.0 / f64::from(PLACES));
            let far = |p: V| length(sub(p, middle));
            let wide = ring.iter().map(|p| far(*p)).fold(0.0, f64::max);
            let round = |edge: &Edge<'_>| {
                let [from, to] = edge.range;
                (0..=PLACES).all(|k| {
                    let t = from + (to - from) * f64::from(k) / f64::from(PLACES);
                    far(edge.path.at(t)[0]) <= FROM_AFAR * wide
                })
            };
            let mut uses = face.loops.iter().flatten();
            if wide <= LOOSE * reach && !uses.any(|used| round(&edges[used.edge])) {
                ways[axis].points.push(end);
                closed.push(Closed {
                    axis,
                    value: end,
                    open: std::f64::consts::PI * wide * wide,
                });
            }
        }
        ways[axis].points.sort_by(f64::total_cmp);
    }
    closed
}

fn poles(surface: &dyn Carrier, ways: &[Way; 2]) -> Vec<Pole> {
    let mut out = Vec::new();
    for axis in 0..2 {
        let [low, high] = ways[1 - axis].limits.unwrap_or([0.0; 2]);
        for value in &ways[axis].points {
            let at = |share: f64| {
                let mut uv = [low + share * (high - low); 2];
                uv[axis] = *value;
                surface.jet(uv).p
            };
            let p = at(0.5);
            let around = [0.0, 0.25, 0.75].map(|share| length(sub(at(share), p)));
            out.push(Pole {
                p,
                axis,
                value: *value,
                wide: around.into_iter().fold(0.0, f64::max),
            });
        }
    }
    out
}

/// Where a boundary is, the pole it is at with whether it came from below, and the edge
/// it came by.
type Reached = (Uv, Option<(Pole, bool)>, usize);

/// Follows a boundary once round.
fn outline<'a>(
    row: &[super::Use],
    edges: &'a [Edge<'a>],
    side: f64,
    by: &Follower<'_>,
) -> Result<Outline<'a>, Refusal> {
    let mut runs: Vec<Run<'a>> = Vec::with_capacity(row.len());
    let passes: Vec<Vec<Pass>> = row
        .iter()
        .map(|used| by.passes(&edges[used.edge]))
        .collect();
    let closes = by.closes(row, edges, &passes);
    for ((used, passes), close) in row.iter().zip(&passes).zip(closes) {
        let edge = &edges[used.edge];
        let mut cuts = by.cuts(edge, passes, close);
        let beside: Rc<[[f64; 2]]> = passes
            .iter()
            .filter(|(.., far)| *far > close)
            .map(|(t, _, far)| [*t, far / length(edge.path.at(*t)[1])])
            .collect();
        if !used.forward {
            cuts.reverse();
        }
        runs.extend(cuts.windows(2).map(|pair| Run {
            edge,
            index: used.edge,
            ends: [pair[0].0, pair[1].0],
            held: [pair[0].1, pair[1].1],
            legs: [None; 2],
            beside: beside.clone(),
            stations: Vec::new(),
            seen: HashMap::new(),
        }));
    }
    if runs.is_empty() {
        return Err(refuse("measure.open-boundary", "a boundary has no edges"));
    }
    // Two edges that meet are both at the pole, or neither is, whatever their tolerances.
    for k in 0..runs.len() {
        let next = (k + 1) % runs.len();
        let mut both = [runs[k].held[1], runs[next].held[0]];
        // A pole between their ends is at the corner too, however sure the edges are.
        let ends = [(k, 1), (next, 0)].map(|(k, end)| runs[k].edge.path.at(runs[k].ends[end])[0]);
        let open = 2.0 * length(sub(ends[0], ends[1]));
        for (held, end) in both.iter_mut().zip(ends) {
            *held = held.or_else(|| by.pole_at(end, open));
        }
        let widest = both
            .into_iter()
            .flatten()
            .max_by(|a, b| a.close.total_cmp(&b.close));
        runs[k].held[1] = widest;
        runs[next].held[0] = widest;
    }
    settle(&mut runs);
    // It starts away from a pole, where both parameters have a value.
    if let Some(start) = runs.iter().position(|run| run.held[0].is_none()) {
        runs.rotate_left(start);
    } else {
        let first = &mut runs[0];
        let [from, to] = first.ends;
        let middle = 0.5 * (from + to);
        let (edge, index, held) = (first.edge, first.index, first.held);
        let beside = first.beside.clone();
        first.ends = [middle, to];
        first.held[0] = None;
        runs.push(Run {
            edge,
            index,
            ends: [from, middle],
            held: [held[0], None],
            legs: [None; 2],
            beside,
            stations: Vec::new(),
            seen: HashMap::new(),
        });
    }
    let mut pieces: Vec<Piece<'a>> = Vec::with_capacity(runs.len() + 1);
    let mut last: Option<Reached> = None;
    let mut start = [0.0; 2];
    for mut run in runs {
        let near = last.filter(|at| at.1.is_none()).map(|at| at.0);
        by.walk(&mut run, near)?;
        let first = run.stations[0].1;
        let (end, before) = {
            let count = run.stations.len();
            (run.stations[count - 1].1, run.stations[count - 2].1)
        };
        let mut shift = [0.0; 2];
        if let Some(at) = last {
            let onto = joint(at, first, run.index, side, by);
            shift = [onto[0] - first[0], onto[1] - first[1]];
            pieces.push(Piece::Line(at.0, onto));
        } else {
            start = first;
        }
        let pole = run.held[1].map(|own| (own.pole, before[own.pole.axis] < own.pole.value));
        let index = run.index;
        let mut piece = Piece::Run(Box::new(run));
        piece.shift(shift);
        pieces.push(piece);
        last = Some(([end[0] + shift[0], end[1] + shift[1]], pole, index));
    }
    let at = last.expect("a boundary has an edge");
    let onto = joint(at, start, usize::MAX, side, by);
    pieces.push(Piece::Line(at.0, onto));
    let wound = std::array::from_fn(|i| {
        by.turn(i)
            .map_or(0, |turn| ((onto[i] - start[i]) / turn).round() as i64)
    });
    Ok(Outline { pieces, wound })
}

/// Makes one visit to a pole of the parts that never leave it: their ends are two places
/// near it, and no way round it goes between them.
fn settle(runs: &mut Vec<Run<'_>>) {
    let mut k = 0;
    while k < runs.len() && runs.len() > 1 {
        let run = &runs[k];
        let [from, to] = run.ends;
        let stays = matches!(run.held, [Some(a), Some(b)] if length(sub(a.pole.p, b.pole.p)) <= a.close)
            && run.held[0].is_some_and(|held| {
                (0..=16).all(|i| {
                    let t = from + (to - from) * f64::from(i) / 16.0;
                    length(sub(run.edge.path.at(t)[0], held.pole.p)) <= held.close * (1.0 + 1e-9)
                })
            });
        if !stays {
            k += 1;
            continue;
        }
        let gone = runs.remove(k);
        // The rest of the same edge takes it over. A whole edge that stays is no larger
        // than its tolerance.
        if let Some(next) = runs.get_mut(k)
            && next.index == gone.index
            && (next.ends[0] - to).abs() <= 0.0
        {
            (next.ends[0], next.held[0]) = (from, gone.held[0]);
        } else if let Some(last) = k.checked_sub(1).map(|k| &mut runs[k])
            && last.index == gone.index
            && (last.ends[1] - from).abs() <= 0.0
        {
            (last.ends[1], last.held[1]) = (to, gone.held[1]);
        }
    }
}

/// Where the next edge starts, on the turn that the boundary goes on to.
///
/// At a pole the parameter that goes round has no value, and the boundary goes along
/// that side of the parameters with the face on its left. An edge that reaches a pole
/// and is travelled back from it goes all the way round.
fn joint((at, pole, came): Reached, first: Uv, next: usize, side: f64, by: &Follower<'_>) -> Uv {
    let mut onto = by.onto(first, at);
    let Some((pole, top)) = pole else {
        return onto;
    };
    let i = 1 - pole.axis;
    onto[pole.axis] = pole.value;
    if let Some(turn) = by.turn(i) {
        let way = side * if (pole.axis == 1) == top { -1.0 } else { 1.0 };
        let slack = 1e-6 * turn;
        let ahead = way * (first[i] - at[i]);
        let mut ahead = ahead.rem_euclid(turn);
        if turn - ahead <= slack {
            ahead -= turn;
        }
        if ahead.abs() <= slack && came == next {
            ahead += turn;
        }
        onto[i] = at[i] + way * ahead;
    }
    onto
}

/// The code of a boundary that does not close.
const OPEN: &str = "measure.open-boundary";

fn open(detail: &str) -> Refusal {
    refuse(OPEN, detail)
}

/// Chooses the parameter that runs across and where its integrals start.
fn plan(outlines: &mut [Outline<'_>], ways: &[Way; 2], side: f64) -> Result<Plan, Refusal> {
    let shut = |way: &Way| {
        way.closes
            || way
                .limits
                .is_some_and(|ends| ends.iter().all(|end| way.points.contains(end)))
    };
    let shut = ways.iter().all(shut) && ways.iter().any(|way| way.closes);
    let all = ways
        .iter()
        .map(|way| way.limits.map_or(f64::INFINITY, |[low, high]| high - low))
        .product();
    if outlines.is_empty() {
        return if shut {
            Ok(Plan {
                across: 1,
                base: ways[1].limits.map_or(0.0, |[low, _]| low),
                free: false,
                all: Some(all),
            })
        } else {
            Err(open("a face without edges is no closed surface"))
        };
    }
    let mut held: Vec<Pole> = Vec::new();
    for piece in outlines.iter().flat_map(|own| &own.pieces) {
        if let Piece::Run(run) = piece {
            held.extend(run.held.iter().flatten().map(|own| own.pole));
        }
    }
    let round = [0, 1].map(|i| outlines.iter().any(|own| own.wound[i] != 0));
    let short = ways.each_ref().map(|way| match way.limits {
        Some(_) => way.breaks.len(),
        None => 0,
    });
    let across = match held.first() {
        Some(pole) => pole.axis,
        None if round[0] => 1,
        None if round[1] => 0,
        None => usize::from(short[1] <= short[0]),
    };
    if held.iter().any(|pole| pole.axis != across) {
        return Err(open("a face has poles on two sides"));
    }
    let along = 1 - across;
    let turns: i64 = outlines.iter().map(|own| own.wound[along]).sum();
    let ends = |outlines: &[Outline<'_>]| {
        outlines
            .iter()
            .flat_map(|own| &own.pieces)
            .flat_map(Piece::places)
            .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], uv| {
                [low.min(uv[across]), high.max(uv[across])]
            })
    };
    let way = &ways[across];
    // Whether the face is on the side where the parameter across grows, for a boundary
    // that goes round forwards.
    let up = |wound: f64| (wound * side > 0.0) == (across == 1);
    let base = match turns {
        0 => {
            if way.closes && round[along] {
                pair(outlines, ways, across, &up)?;
            }
            match held.first() {
                Some(pole) => pole.value,
                None => {
                    let low = ends(outlines)[0];
                    let grid = Grid::new(way, 0);
                    grid.range(grid.cell(low)).map_or(low, |[from, _]| from)
                }
            }
        }
        // Where a tube touches its axis its section closes, and a face can end there too.
        1 | -1 if !way.closes || !way.points.is_empty() => {
            let [low, high] = ends(outlines);
            let slack = 1e-6 * (high - low);
            let mut points = way.points.iter().copied();
            let found = if up(turns as f64) {
                points.filter(|x| *x >= high - slack).min_by(f64::total_cmp)
            } else {
                points.rfind(|x| *x <= low + slack)
            };
            // Along a pole a turn more or less adds nothing.
            found
                .or(held.first().map(|pole| pole.value))
                .ok_or_else(|| open("a boundary goes round a face that has no end there"))?
        }
        _ => return Err(open("the boundaries of a face do not go round it once")),
    };
    Ok(Plan {
        across,
        base,
        free: turns == 0 && held.is_empty(),
        all: (shut && (!way.closes || !(round[0] || round[1]))).then_some(all),
    })
}

/// How many times longer than a face a stretch of its surface is before it is cut.
const LONG: f64 = 8.0;

/// Cuts the stretches of the parameters that are far longer than the face, a little
/// outside of it, and puts the start of the sums there. Writers give a small face any
/// length of the surface it is on. Summed from the far end of kilometres, a face is the
/// difference of two numbers that have no digit of it left. `wide` is what the boundary
/// takes of each parameter.
fn close_in(ways: &[Way; 2], wide: [[f64; 2]; 2], plan: &mut Plan) -> [Way; 2] {
    let mut ways = ways.clone();
    for (way, [low, high]) in ways.iter_mut().zip(wide) {
        let Some([from, to]) = way.limits else {
            continue;
        };
        let room = (high - low) / LONG;
        if room.is_nan() || room <= 0.0 {
            continue;
        }
        let grid = Grid::new(way, 0);
        let ends = [low - room, high + room].map(|x| {
            if way.closes {
                from + (x - from).rem_euclid(to - from)
            } else {
                x
            }
        });
        let far = ends.into_iter().filter(|x| {
            *x > from
                && *x < to
                && grid
                    .range(grid.cell(*x))
                    .is_some_and(|[a, b]| b - a > LONG * (high - low))
        });
        let far: Vec<f64> = far.collect();
        way.breaks.extend(far);
        way.breaks.sort_by(f64::total_cmp);
    }
    if plan.free {
        let low = wide[plan.across][0];
        let grid = Grid::new(&ways[plan.across], 0);
        plan.base = grid.range(grid.cell(low)).map_or(low, |[from, _]| from);
    }
    ways
}

/// What the boundaries and the base take of each parameter.
fn extent(outlines: &[Outline<'_>], plan: &Plan) -> [[f64; 2]; 2] {
    let places = outlines.iter().flat_map(|own| &own.pieces);
    let mut wide = places
        .flat_map(Piece::places)
        .fold([[f64::INFINITY, f64::NEG_INFINITY]; 2], |wide, uv| {
            std::array::from_fn(|i| [wide[i][0].min(uv[i]), wide[i][1].max(uv[i])])
        });
    if !plan.free {
        let [low, high] = wide[plan.across];
        wide[plan.across] = [low.min(plan.base), high.max(plan.base)];
    }
    wide
}

/// Puts the boundaries that go round a ring on turns that follow each other, so that
/// the face is between them and not the rest of the ring.
fn pair(
    outlines: &mut [Outline<'_>],
    ways: &[Way; 2],
    across: usize,
    up: &dyn Fn(f64) -> bool,
) -> Result<(), Refusal> {
    let along = 1 - across;
    let turn = |i: usize| ways[i].limits.map_or(1.0, |[low, high]| high - low);
    let (long, wide) = (turn(along), turn(across));
    let rows: Vec<usize> = (0..outlines.len())
        .filter(|k| outlines[*k].wound[along] != 0)
        .collect();
    let at = outlines[rows[0]].pieces[0].places()[0][along];
    // Where each crosses one line.
    let crossing = |own: &Outline<'_>| -> Option<f64> {
        let places: Vec<Uv> = own.pieces.iter().flat_map(Piece::places).collect();
        places.windows(2).find_map(|pair| {
            let [a, b] = [pair[0], pair[1]].map(|uv| (uv[along] - at) / long);
            let line = a.max(b).floor();
            (line >= a.min(b)).then(|| {
                let share = if (b - a).abs() > 0.0 {
                    (line - a) / (b - a)
                } else {
                    0.0
                };
                pair[0][across] + (pair[1][across] - pair[0][across]) * share
            })
        })
    };
    let mut lower = Vec::new();
    let mut upper = Vec::new();
    for k in rows {
        let value = crossing(&outlines[k])
            .ok_or_else(|| open("a boundary round a ring crosses no line of it"))?;
        if up(outlines[k].wound[along] as f64) {
            lower.push(value);
        } else {
            upper.push((k, value));
        }
    }
    if lower.len() != upper.len() {
        return Err(open("a boundary round a ring has no other to end at"));
    }
    for from in lower {
        let ahead = |value: f64| {
            let step = (value - from).rem_euclid(wide);
            if step > 0.0 { step } else { wide }
        };
        let (nearest, _) = upper
            .iter()
            .enumerate()
            .min_by(|a, b| ahead(a.1.1).total_cmp(&ahead(b.1.1)))
            .expect("as many as there are");
        let (k, value) = upper.swap_remove(nearest);
        let mut by = [0.0; 2];
        by[across] = from + ahead(value) - value;
        for piece in &mut outlines[k].pieces {
            piece.shift(by);
        }
    }
    Ok(())
}

/// Adds the integral along one part of a boundary.
fn round(
    piece: &mut Piece<'_>,
    by: &Follower<'_>,
    inner: &mut Inner<'_>,
    allowed: &Sums,
    out: &mut Part,
) -> Result<(), Refusal> {
    let ends = match piece {
        Piece::Run(run) => run.stretches(),
        Piece::Line(from, to) => {
            // A line across adds nothing, and one of no length neither.
            if (from[1 - inner.across] - to[1 - inner.across]).abs() <= 0.0 {
                return Ok(());
            }
            vec![0.0, 1.0]
        }
    };
    let loose = match piece {
        Piece::Run(run) => run.edge.tolerance,
        Piece::Line(..) => 0.0,
    };
    let mut stack: Vec<([f64; 2], u32)> = ends
        .windows(2)
        .rev()
        .map(|pair| ([pair[0], pair[1]], 0))
        .collect();
    let most = CUTS + 4 * (inner.grids[0].count() + inner.grids[1].count());
    let rule = kronrod();
    let (mut halved, mut cuts) = (0, 0);
    // The stretches so far, those that may still be halved with the worst first, and what
    // halving may still take away from all of them.
    let mut done: Vec<Stretch> = Vec::new();
    let mut worst: BinaryHeap<Worst> = BinaryHeap::new();
    let (mut left, mut size) = ([0.0; COUNT], [0.0; COUNT]);
    loop {
        let Some(([from, to], depth)) = stack.pop() else {
            let settled = (0..COUNT).all(|k| left[k] <= allowed[k].max(1e-14 * size[k]));
            if settled || halved >= HALVED {
                break;
            }
            let Some(Worst(_, at)) = worst.pop() else {
                break;
            };
            halved += 1;
            let gone = std::mem::take(&mut done[at]);
            for k in 0..COUNT {
                left[k] -= gone.left[k];
                size[k] -= gone.part.size[k];
            }
            let [from, to] = gone.ends;
            let middle = 0.5 * (from + to);
            stack.push(([middle, to], gone.depth + 1));
            stack.push(([from, middle], gone.depth + 1));
            continue;
        };
        let (middle, half) = (0.5 * (from + to), 0.5 * (to - from));
        let mut nodes = Vec::with_capacity(rule.len());
        for [x, ..] in &rule {
            nodes.push((middle + half * x, piece.at(middle + half * x, by)?));
        }
        let (i, j) = (1 - inner.across, inner.across);
        let cells = inner.cells(nodes[7].1.uv);
        let cut = if cuts < most {
            // Between two jumps an edge may be in a stretch no node falls in, but its end does.
            let ends = [(from, piece.at(from, by)?), (to, piece.at(to, by)?)];
            leaves(piece, by, &inner.grids, cells, &nodes, &ends)?
        } else {
            None
        };
        if let Some(cut) = cut {
            cuts += 1;
            // Where all of a stretch is one point, rounding takes the nearest place to and
            // fro over the knot, and it would be cut for ever: it is one step. So is one
            // that is cut at its own end. A boundary may go down its parameter as well.
            let [mut low, mut high] = cut;
            let ended = (low - high).abs() <= 0.0 && (low <= from.min(to) || low >= from.max(to));
            if ended || one_point(piece, by, [from, middle, to]) {
                (low, high) = (from, to);
            }
            step(piece, by, inner, [low, high], out)?;
            stack.push(([high, to], depth));
            stack.push(([from, low], depth));
            continue;
        }
        let turn = if j == 1 { -1.0 } else { 1.0 };
        let mut values = Vec::with_capacity(rule.len());
        // The integrals across, before they are taken along.
        let mut across = [[0.0; COUNT]; 3];
        for (place, (_, node)) in nodes.iter().enumerate() {
            let own = if cuts < most {
                cells
            } else {
                inner.cells(node.uv)
            };
            let mut value = inner.up_to(own, node.uv);
            value[PLACE] = node.uv[j] - inner.base;
            if place % 7 == 0 {
                across[place / 7] = value;
            }
            for k in 0..COUNT {
                value[k] = turn * node.rate[i] * value[k] + node.strip[k];
            }
            values.push(value);
        }
        // A place without a number, as right at a pole, is stepped round.
        let sound = values.iter().flatten().all(|value| value.is_finite());
        if !sound && depth < DEEP && halved < HALVED {
            halved += 1;
            let middle = 0.5 * (from + to);
            stack.push(([middle, to], depth + 1));
            stack.push(([from, middle], depth + 1));
            continue;
        }
        let mut own = Stretch {
            ends: [from, to],
            depth,
            ..Stretch::default()
        };
        // Where the edge goes over the end of its surface, or its nearest place jumps from
        // one sheet to another, the speed is wrong on a piece that no place of the rule
        // may be in. So each stretch is held to where it does end. What it misses that by
        // counts with what is across it there, and is as sure as that is the same all
        // along the stretch.
        let missed = {
            let ends = [piece.at(from, by)?.uv[i], piece.at(to, by)?.uv[i]];
            let went = rule.iter().zip(&nodes);
            let went: f64 = went.map(|([_, w, _], (_, node))| w * node.rate[i]).sum();
            let missed = ends[1] - ends[0] - half * went;
            if missed.is_finite() { missed } else { 0.0 }
        };
        for ([_, w, _], (_, node)) in rule.iter().zip(&nodes) {
            own.part.long += half.abs() * w * node.speed;
            own.part.gap = own.part.gap.max(node.gap);
        }
        // A piece of an edge that is shorter than the edge is loose says nothing more.
        let short = own.part.long <= FINE * loose;
        let mut bad = 0.0_f64;
        for k in 0..COUNT {
            let sum = |at: usize| -> f64 {
                rule.iter()
                    .zip(&values)
                    .map(|(own, value)| own[at] * value[k])
                    .sum()
            };
            let (fine, coarse) = (sum(1), sum(2));
            let mean = 0.5 * fine;
            let (mut whole, mut spread, mut noise) = (0.0, 0.0, 0.0);
            for (([_, w, _], value), (_, node)) in rule.iter().zip(&values).zip(&nodes) {
                whole += w * value[k].abs();
                spread += w * (value[k] - mean).abs();
                noise += w * value[k].abs() * node.noise;
            }
            let noise = half.abs() * noise;
            // The estimate of QUADPACK, section 3.4.1. It holds on one smooth piece, so no
            // stretch goes over a knot of the edge or of its surface.
            let apart = (fine - coarse).abs();
            let error = if spread > 0.0 {
                spread * (200.0 * apart / spread).powf(1.5).min(1.0)
            } else {
                0.0
            };
            let [first, middle, end] = across.map(|own| own[k]);
            let unsure = (first - middle).abs().max((end - middle).abs());
            let error = half.abs() * error + (missed * unsure).abs();
            own.part.value[k] = half * fine + turn * missed * middle;
            own.part.error[k] = error + noise;
            own.part.size[k] = half.abs() * whole;
            size[k] += own.part.size[k];
            // What is down to its rounding gets no better, so nothing waits for it.
            if depth < DEEP && !short && error > noise.max(1e-14 * own.part.size[k]) {
                own.left[k] = error;
                left[k] += error;
                bad = bad.max(error / allowed[k]);
            }
        }
        if bad > 0.0 {
            worst.push(Worst(bad, done.len()));
        }
        done.push(own);
    }
    for Stretch { part, .. } in &done {
        for k in 0..COUNT {
            out.value[k] += part.value[k];
            out.error[k] += part.error[k];
            out.size[k] += part.size[k];
        }
        out.long += part.long;
        out.gap = out.gap.max(part.gap);
    }
    Ok(())
}

/// Whether an edge is at one point from one value to another, as far as numbers tell.
fn one_point(piece: &Piece<'_>, by: &Follower<'_>, [from, middle, to]: [f64; 3]) -> bool {
    let Piece::Run(run) = piece else {
        return false;
    };
    let [a, m, b] = [from, middle, to].map(|t| run.edge.path.at(t)[0]);
    length(sub(a, m)).max(length(sub(b, m))) <= ONE_POINT * by.reach
}

/// Adds what a boundary goes over between two places of an edge that no number parts, in
/// a straight line. Beside a crease of the face the nearest place on it jumps, and what
/// is under the jump belongs to the face too.
fn step(
    piece: &mut Piece<'_>,
    by: &Follower<'_>,
    inner: &mut Inner<'_>,
    [from, to]: [f64; 2],
    out: &mut Part,
) -> Result<(), Refusal> {
    let ends = [piece.at(from, by)?.uv, piece.at(to, by)?.uv];
    let way: Uv = std::array::from_fn(|i| ends[1][i] - ends[0][i]);
    let uv: Uv = std::array::from_fn(|i| ends[0][i] + 0.5 * way[i]);
    let cells = [0, 1].map(|i| inner.grids[i].cell(uv[i]));
    let (i, j) = (1 - inner.across, inner.across);
    let turn = if j == 1 { -1.0 } else { 1.0 };
    let mut value = inner.up_to(cells, uv);
    value[PLACE] = uv[j] - inner.base;
    // The edge stays where it is, and the strip to it turns about that place.
    let mut beside = [0.0; COUNT];
    if let Piece::Run(run) = piece {
        let [a, b] = ends.map(|uv| by.surface.jet(by.own(uv)).p);
        let middle = scaled(add(a, b), 0.5);
        let c = run.edge.path.at(from)[0];
        let own = [sub(b, a), [0.0; 3]];
        strip(
            [sub(middle, by.about), sub(c, middle)],
            own,
            None,
            &mut beside,
        );
    }
    for k in 0..COUNT {
        let own = turn * way[i] * value[k] + beside[k];
        out.value[k] += own;
        out.size[k] += own.abs();
        // A straight line stands for a way that is not known.
        out.error[k] += own.abs();
    }
    Ok(())
}

/// Where a stretch of a boundary first leaves the stretches of the parameters that its
/// middle is in, seen from the middle: the places before and after, which are one but for
/// where the nearest place on the face jumps.
fn leaves(
    piece: &mut Piece<'_>,
    by: &Follower<'_>,
    grids: &[Grid; 2],
    cells: [i64; 2],
    nodes: &[(f64, Node)],
    ends: &[(f64, Node); 2],
) -> Result<Option<[f64; 2]>, Refusal> {
    let ranges = [0, 1].map(|i| grids[i].range(cells[i]));
    let past = |uv: Uv| -> Option<(usize, f64)> {
        (0..2).find_map(|i| {
            let [low, high] = ranges[i]?;
            let slack = grids[i].slack([low, high]);
            if uv[i] < low - slack {
                Some((i, low))
            } else if uv[i] > high + slack {
                Some((i, high))
            } else {
                None
            }
        })
    };
    // From the middle outwards, each with the one before it.
    let row = |k: usize| match k {
        0 => &ends[0],
        16 => &ends[1],
        k => &nodes[k - 1],
    };
    let found = (1..=8).find_map(|k| {
        [(8 - k, 9 - k), (8 + k, 7 + k)]
            .into_iter()
            .find_map(|(out, before)| past(row(out).1.uv).map(|knot| (row(before), row(out), knot)))
    });
    let Some((before, out, (i, knot))) = found else {
        return Ok(None);
    };
    let (mut a, mut b) = (before.0, out.0);
    let (mut fa, mut fb) = (before.1.uv[i] - knot, out.1.uv[i] - knot);
    let slack = ranges[i].map_or(0.0, |range| grids[i].slack(range));
    // It is at the knot already, a place inside the stretch.
    if fa.abs() <= slack || (fa < 0.0) == (fb < 0.0) {
        return Ok(Some([a; 2]));
    }
    // False position, with the kept end's value halved (the rule of Illinois).
    for round in 0..80 {
        let t = (a * fb - b * fa) / (fb - fa);
        let t = if round < 30 && (t - a) * (t - b) < 0.0 {
            t
        } else {
            0.5 * (a + b)
        };
        let f = piece.at(t, by)?.uv[i] - knot;
        if f.abs() <= 0.25 * slack {
            return Ok(Some([t; 2]));
        }
        if (b - a).abs() <= 1e-15 * (a.abs() + b.abs()) {
            break;
        }
        if (f < 0.0) == (fb < 0.0) {
            fa *= 0.5;
        } else {
            (a, fa) = (b, fb);
        }
        (b, fb) = (t, f);
    }
    // The way the boundary goes.
    let ahead = (b - a) * (ends[1].0 - ends[0].0) > 0.0;
    Ok(Some(if ahead { [a, b] } else { [b, a] }))
}
