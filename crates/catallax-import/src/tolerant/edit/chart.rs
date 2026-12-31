//! Where paths across a face cross its boundary.
//!
//! A point is in a face when a path from it first meets the boundary from the
//! side the face is on. Nothing else about the surface is asked, so the same
//! rule serves every surface, and a boundary across a tube or a thread cannot
//! be taken for the near one, as it can when the nearest boundary decides.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use super::geom::{Curve, Surface, Uv, V, dist, norm, on_axis};
use super::outline::Shape;
use super::solid::Face;

/// A piece of boundary travelled one way, with the face on its left.
pub(crate) type Side = (usize, bool);

/// How many chords of faces' boundaries, and boxes of chords, were read. The
/// questions asked of a face have no budget at hand, and a face with many
/// holes is read for each of them. So the count is kept here, and the step
/// that asked pays it where it has a budget ([`super::solid::Read::charge`]).
pub(crate) type Visits = Arc<std::sync::atomic::AtomicU64>;

/// A face's boundary in the parameters of its surface, as chords.
#[derive(Clone, Debug)]
pub(crate) struct Chart {
    surface: Arc<Surface>,
    /// Whether the surface's own normal is the face's.
    same: bool,
    periods: [Option<f64>; 2],
    /// Lengths of the two parameters, so that both count as millimetres.
    scale: [f64; 2],
    rows: BTreeMap<usize, Row>,
    sides: BTreeSet<Side>,
    /// What the rows were read from.
    pieces: BTreeMap<usize, Arc<Curve>>,
    /// Where reading the rows counts.
    visits: Visits,
}

#[derive(Clone, Debug)]
struct Row {
    /// The piece's parameters at the ends of its chords, and the points there.
    t: Vec<f64>,
    at: Vec<Uv>,
    /// How far the chords leave the piece, in millimetres.
    off: f64,
    /// How far the piece may be off the surface.
    loose: f64,
    /// The parameters that all its points lie within, and those of each
    /// stretch of [`STRETCH`] chords: a path or a point that is clear of a
    /// box is clear of every chord in it, and none of them is read.
    span: [Uv; 2],
    stretches: Vec<[Uv; 2]>,
}

/// How many chords of a row have one box.
const STRETCH: usize = 8;

/// How many times farther to one side of a path's line than a row's chords
/// may be off, beyond which the row is not read. What lies there cannot
/// cross the path, and could only add that the path is told eight times
/// over, where every reader of a path takes four times for as good as any.
const CLEAR: f64 = 8.0;

/// How far two chords may leave the piece between two of its stations, in shares of its
/// length, before eight are read.
const FLAT: f64 = 1e-6;

/// How near a pole or an apex a place counts as at it, in millimetres, as in
/// [`Shape::pole_at`]. A corner that misses the tip by a rounding has any angle at all.
const AT_POLE: f64 = 1e-6;

/// So many paths that find the face on both sides of one boundary are no accident of
/// two edges that cross by a hair: the boundary goes round one part here and round the
/// other there.
const TORN: usize = 8;

/// The parameters that points lie within.
fn boxed(points: &[Uv]) -> [Uv; 2] {
    let mut held = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
    for p in points {
        for i in 0..2 {
            held[0][i] = held[0][i].min(p[i]);
            held[1][i] = held[1][i].max(p[i]);
        }
    }
    held
}

impl Row {
    /// Boxes its points, once they are where they stay.
    fn boxes(&mut self) {
        self.span = boxed(&self.at);
        let last = self.at.len() - 1;
        self.stretches = (0..last.max(1))
            .step_by(STRETCH)
            .map(|k| boxed(&self.at[k..=(k + STRETCH).min(last)]))
            .collect();
    }
}

/// Where a path crosses a piece: how far along the path, and the sides it
/// comes from and goes to.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Crossing {
    at: f64,
    pub from: Side,
    pub to: Side,
}

/// A path with its crossings in order.
struct Path {
    crossings: Vec<Crossing>,
    /// How clearly each stretch of the path is told: the one before the first
    /// crossing, those between two, and the one after the last. At 1 and
    /// above, by more than the chords may be off. A stretch says nothing of
    /// another, so a path that is unclear at one place still tells the rest.
    clear: Vec<f64>,
    /// The same without the distance between the two crossings: whether those
    /// at one place are all there, though their order is not told.
    sure: Vec<f64>,
}

impl Path {
    /// The side of the boundary that the path starts on, with how clearly it
    /// is told, and `Some(None)` off the face.
    ///
    /// Crossings at one place have no order: two edges along which a face
    /// touches itself, or two boundaries that touch at a point. Whether the
    /// face is there before the place then follows from what is past it.
    fn start(&self, sides: &BTreeSet<Side>) -> Option<(f64, Option<Side>)> {
        let first = self.crossings.first()?;
        let more = (1..self.crossings.len()).take_while(|k| self.clear[*k] < 1.0);
        let n = 1 + more.count();
        let clear = self.sure[..n].iter().copied().fold(f64::INFINITY, f64::min);
        if n == 1 {
            return Some((clear, Some(first.from).filter(|side| sides.contains(side))));
        }
        let past = self.crossings.get(n)?;
        let on = |side: &Side| i32::from(sides.contains(side));
        let place = &self.crossings[..n];
        let change: i32 = place.iter().map(|c| on(&c.to) - on(&c.from)).sum();
        let own = place
            .iter()
            .map(|c| c.from)
            .find(|side| sides.contains(side));
        match on(&past.from) - change {
            0 => Some((clear.min(self.clear[n]), None)),
            1 => Some((clear.min(self.clear[n]), Some(own?))),
            _ => None,
        }
    }
}

impl Path {
    /// For each stretch of the path, the one before the first crossing first, whether it
    /// is on some sides of the boundary at both its ends.
    ///
    /// Crossings at one place have no order, so the last of them says nothing of what is
    /// past the place: an edge that ends on another is crossed there with it. What all of
    /// them change together says it, and where they change nothing, the stretch on the
    /// other side of the place. Where a crossing may be missing among them, nothing adds up
    /// and they are taken as they are listed.
    fn inside(&self, sides: &BTreeSet<Side>) -> Vec<bool> {
        let on = |side: &Side| sides.contains(side);
        let all = &self.crossings;
        // What the place before each stretch and the place after it say.
        let mut told: Vec<[Option<bool>; 2]> = vec![[None; 2]; all.len() + 1];
        let mut level: Vec<[usize; 2]> = Vec::new();
        let mut first = 0;
        while first < all.len() {
            let more = (first + 1..all.len()).take_while(|k| self.clear[*k] < 1.0);
            let past = first + 1 + more.count();
            let place = &all[first..past];
            let change: i32 = place
                .iter()
                .map(|c| i32::from(on(&c.to)) - i32::from(on(&c.from)))
                .sum();
            if self.sure[first + 1..past].iter().any(|sure| *sure < 1.0) {
                for k in first..past {
                    told[k][1] = Some(on(&all[k].from));
                    told[k + 1][0] = Some(on(&all[k].to));
                }
            } else if place.len() == 1 {
                told[first][1] = Some(on(&place[0].from));
                told[past][0] = Some(on(&place[0].to));
            } else if change == 0 {
                level.push([first, past]);
            } else {
                told[first][1] = Some(change < 0);
                told[past][0] = Some(change > 0);
            }
            first = past;
        }
        let known = |[before, after]: [Option<bool>; 2]| match (before, after) {
            (Some(x), Some(y)) => Some(x && y),
            (x, y) => x.or(y),
        };
        for [before, past] in &level {
            told[*past][0] = known(told[*before]);
        }
        for [before, past] in level.iter().rev() {
            told[*before][1] = known(told[*past]);
        }
        // Where nothing else says it, the crossings do as they are listed.
        (0..told.len())
            .map(|k| {
                known(told[k]).unwrap_or_else(|| {
                    k.checked_sub(1).is_none_or(|k| on(&all[k].to))
                        && all.get(k).is_none_or(|c| on(&c.from))
                })
            })
            .collect()
    }

    /// Counts two crossings as at one place that are nearer each other than their pieces
    /// may be off.
    fn loosen(&mut self, loose: &dyn Fn(usize) -> f64) {
        for (pair, clear) in self.crossings.windows(2).zip(&mut self.clear[1..]) {
            let off = loose(pair[0].to.0) + loose(pair[1].to.0);
            if off > 0.0 {
                *clear = clear.min((pair[1].at - pair[0].at) / off);
            }
        }
    }

    /// For each strand that the path crosses, whether the face is on its left as listed,
    /// with how clearly that is told. It starts from a place where it is known if the
    /// path is in the face: `outside`, on a seam, or at a strand that is told already.
    fn parts(
        &self,
        strand_of: &BTreeMap<usize, (usize, bool)>,
        seams: &BTreeSet<usize>,
        told: &[Option<bool>],
        outside: bool,
        main: bool,
    ) -> Option<(f64, Vec<(usize, bool)>)> {
        let all = &self.crossings;
        // Where it is known, and whether the path is in the face before and after.
        let known = |c: &Crossing| {
            if seams.contains(&c.to.0) {
                return Some([true; 2]);
            }
            let (strand, listed) = strand_of.get(&c.to.0)?;
            let inside = (c.to.1 == *listed) == told[*strand]?;
            Some([!inside, inside])
        };
        let (from, sides) = if outside {
            (0, [false; 2])
        } else {
            let (at, sides) = all
                .iter()
                .enumerate()
                .find_map(|(k, c)| Some((k, known(c)?)))?;
            (at + 1, sides)
        };
        let (mut clear, mut out) = (4.0f64, Vec::new());
        let mut take = |k: usize, inside: &mut bool, onward: bool| -> Option<bool> {
            let c = &all[k];
            if seams.contains(&c.to.0) {
                return inside.then_some(true);
            }
            let (strand, listed) = strand_of.get(&c.to.0)?;
            *inside = !*inside;
            // The side of the piece that is in the face.
            let side = if *inside == onward { c.to } else { c.from };
            out.push((*strand, side.1 == *listed));
            Some(true)
        };
        let mut inside = sides[1];
        // Two crossings at one place have no order, and neither tells anything.
        for k in from..all.len() {
            if (!main && self.clear[k].min(self.clear[k + 1]) < 1.0)
                || (main && self.clear[k] < 1.0)
            {
                break;
            }
            clear = clear.min(self.clear[k]);
            if !main {
                clear = clear.min(self.clear[k + 1]);
            }
            take(k, &mut inside, true)?;
        }
        let mut inside = sides[0];
        for k in (0..from.saturating_sub(1)).rev() {
            if (!main && self.clear[k].min(self.clear[k + 1]) < 1.0)
                || (main && self.clear[k + 1] < 1.0)
            {
                break;
            }
            clear = clear.min(self.clear[k + 1]);
            if !main {
                clear = clear.min(self.clear[k]);
            }
            take(k, &mut inside, false)?;
        }
        Some((clear, out))
    }
}

/// The `k`th pair of `m` things and `n` others: every thing comes early, with
/// another partner each time round.
fn pick(k: usize, m: usize, n: usize) -> (usize, usize) {
    (k % m, (k + k / m + n / 2) % n)
}

fn turn(a: Uv, b: Uv) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn less(a: Uv, b: Uv) -> Uv {
    [a[0] - b[0], a[1] - b[1]]
}

impl Chart {
    pub fn new(
        face: &Face,
        pieces: impl Iterator<Item = (usize, Arc<Curve>, [f64; 2])>,
        sides: BTreeSet<Side>,
        corners: &dyn Fn(usize) -> [(usize, f64); 2],
        loose: &dyn Fn(usize) -> f64,
        led: bool,
        visits: &Visits,
    ) -> Self {
        let pieces: Vec<(usize, Arc<Curve>, [f64; 2])> = pieces.collect();
        let points: Vec<V> = pieces
            .iter()
            .flat_map(|(_, curve, [a, b])| {
                (0..=48).map(move |k| curve.point(a + (b - a) * f64::from(k) / 48.0))
            })
            .collect();
        let surface = &Arc::new(face.surface.away_from(&points));
        let periods = surface.turns();
        let mut out = Self {
            surface: Arc::clone(surface),
            same: face.same,
            periods,
            scale: [0.0; 2],
            rows: BTreeMap::new(),
            sides,
            pieces: BTreeMap::new(),
            visits: Arc::clone(visits),
        };
        for (id, curve, range) in &pieces {
            let (id, range) = (*id, *range);
            if out.rows.contains_key(&id) {
                continue;
            }
            let length: f64 = (0..8)
                .map(|k| {
                    let at =
                        |k: i32| curve.point(range[0] + (range[1] - range[0]) * f64::from(k) / 8.0);
                    dist(at(k), at(k + 1))
                })
                .sum();
            let mut t = vec![range[0]];
            // Near its own tolerance a piece is as near as it gets to the surface, and no
            // other place of the surface is looked for.
            let tol = loose(id);
            let mut at = vec![out.uv(curve.point(range[0]), None, tol)];
            let mut off = 0.0f64;
            for pair in curve.stations(range, 1e-3 * length).windows(2) {
                let own = |s: f64| pair[0] + (pair[1] - pair[0]) * s;
                let read = |s: f64, near: Uv| out.uv(curve.point(own(s)), Some(near), tol);
                let far = |a: Uv, b: Uv, there: Uv| {
                    let middle = std::array::from_fn(|i| 0.5 * (a[i] + b[i]));
                    dist(surface.point(middle), surface.point(there))
                };
                let middle = read(0.5, at[at.len() - 1]);
                // A pole has every angle, and a piece from there leaves it at its own.
                let tip = at.len() == 1 && out.at_pole(at[0]);
                if tip {
                    at[0][0] = middle[0];
                }
                let from = at[at.len() - 1];
                let end = read(1.0, middle);
                // Halved chords are four times closer. A writer's curve has a knot at
                // every point it was fitted to, and hardly bends between two. Beside a
                // tip little says how far the angle turns.
                let near = far(from, end, middle) / 4.0;
                if near <= FLAT * length && !tip {
                    off = off.max(near);
                    t.extend([own(0.5), own(1.0)]);
                    at.extend([middle, end]);
                    continue;
                }
                // Every other point against the chord past it, then the chords
                // through all of them are four times closer.
                let first = at.len() - 1;
                for k in 1..=8 {
                    let s = f64::from(k) / 8.0;
                    t.push(if k == 8 { pair[1] } else { own(s) });
                    at.push(read(s, at[at.len() - 1]));
                }
                if tip {
                    at[0][0] = at[1][0];
                }
                for k in (first..first + 8).step_by(2) {
                    off = off.max(far(at[k], at[k + 2], at[k + 1]) / 4.0);
                }
            }
            let (_, du, dv) = surface.at(at[at.len() / 2]);
            out.scale[0] = out.scale[0].max(norm(du));
            out.scale[1] = out.scale[1].max(norm(dv));
            let (span, stretches) = ([[0.0; 2]; 2], Vec::new());
            let row = Row {
                t,
                at,
                off,
                loose: tol,
                span,
                stretches,
            };
            out.rows.insert(id, row);
        }
        out.scale = out.scale.map(|s| if s > 0.0 { s } else { 1.0 });
        out.pieces = pieces
            .into_iter()
            .map(|(id, curve, _)| (id, curve))
            .collect();
        out.close(corners, led);
        for row in out.rows.values_mut() {
            row.boxes();
        }
        out
    }

    /// Counts chords and boxes read.
    fn visit(&self, read: u64) {
        self.visits
            .fetch_add(read, std::sync::atomic::Ordering::Relaxed);
    }

    /// Brings the ends of pieces that share a corner together, or a path would slip through
    /// between them. They may miss each other by as much as the corner is loose, and then
    /// each ends at the corner, as sure as that is. In a careless file they miss it by
    /// more: a file says that they meet, and no more. There, and beside a pole, a chord leads
    /// from each to the corner, and the pieces stay where they are, as sure as they were.
    ///
    /// `led` is whether wider gaps are closed at all. The parts that a cut leaves of a face
    /// have edges as short as a rounding, and a chord as long as the edge is only in the way.
    fn close(&mut self, corners: &dyn Fn(usize) -> [(usize, f64); 2], led: bool) {
        let mut held: BTreeMap<usize, (f64, Vec<(usize, usize)>)> = BTreeMap::new();
        for id in self.rows.keys() {
            for (end, (corner, tol)) in corners(*id).into_iter().enumerate() {
                let own = held.entry(corner).or_default();
                own.0 = own.0.max(tol);
                own.1.push((*id, end));
            }
        }
        for (tol, ends) in held.into_values() {
            let at = |(id, end): (usize, usize)| {
                let row = &self.rows[&id].at;
                if end == 0 { row[0] } else { row[row.len() - 1] }
            };
            let first = at(ends[0]);
            let all: Vec<Uv> = ends.iter().map(|end| self.onto(at(*end), first)).collect();
            let shared: Uv =
                std::array::from_fn(|i| all.iter().map(|uv| uv[i]).sum::<f64>() / all.len() as f64);
            let p = self.surface.point(shared);
            let off = all.iter().map(|uv| dist(self.surface.point(*uv), p));
            let off = off.fold(0.0, f64::max);
            let near = off <= 2.0 * tol + 1e-6;
            if off <= 1e-9 || self.at_pole(shared) || !near && !led {
                continue;
            }
            let ends: Vec<_> = ends
                .iter()
                .map(|end| (*end, self.onto(shared, at(*end))))
                .collect();
            for ((id, end), uv) in ends {
                let row = self.rows.get_mut(&id).expect("a piece of the chart");
                let k = if end == 0 { 0 } else { row.at.len() - 1 };
                // Beside a pole a hair is a long way round, and the last chord would swing
                // with its end, by more than the paths take it to be off.
                let way = less(uv, row.at[k]);
                let swings = (way[0] * self.scale[0]).hypot(way[1] * self.scale[1]) > 4.0 * off;
                if near && !swings {
                    row.at[k] = uv;
                    row.off = row.off.max(off);
                    continue;
                }
                // The chord has no length in the piece's own parameter.
                let k = if end == 0 { 0 } else { row.at.len() };
                let t = row.t[k.min(row.t.len() - 1)];
                row.at.insert(k, uv);
                row.t.insert(k, t);
            }
        }
    }

    /// The parameters of a point, on the turn nearest another's.
    fn uv(&self, p: V, near: Option<Uv>, tol: f64) -> Uv {
        // On a spline the point before leads to the next.
        let seed = near.filter(|_| matches!(*self.surface, Surface::Patch(_)));
        let uv = self.surface.foot_on(p, seed, tol).uv;
        near.map_or(uv, |near| {
            let uv = self.onto(uv, near);
            // An apex or a pole has every angle, and a curve that ends there
            // comes in along its own.
            if self.at_pole(uv) {
                [near[0], uv[1]]
            } else {
                uv
            }
        })
    }

    /// Whether the first parameter goes round a point here.
    fn at_pole(&self, uv: Uv) -> bool {
        let round = !matches!(*self.surface, Surface::Plane(_) | Surface::Patch(_));
        round && norm(self.surface.at(uv).1) <= AT_POLE
    }

    fn onto(&self, uv: Uv, near: Uv) -> Uv {
        std::array::from_fn(|i| match self.periods[i] {
            Some(turn) => uv[i] + ((near[i] - uv[i]) / turn).round() * turn,
            None => uv[i],
        })
    }

    /// How far the chords of a piece leave it.
    pub fn off(&self, piece: usize) -> f64 {
        self.rows.get(&piece).map_or(0.0, |row| row.off)
    }

    /// The point of a piece for the `k`th try.
    fn spot(&self, piece: usize, k: usize) -> Uv {
        let Row { t, at, .. } = &self.rows[&piece];
        // By the piece's own parameter, in which a chord that leads to a corner has no
        // length: beside a corner no path tells anything.
        let share = 0.05 + 0.9 * (0.381_966 + 0.618_034 * k as f64).fract();
        let x = t[0] + share * (t[t.len() - 1] - t[0]);
        let i = t.partition_point(|t| *t <= x).clamp(1, t.len() - 1) - 1;
        let s = (x - t[i]) / (t[i + 1] - t[i]);
        std::array::from_fn(|c| at[i][c] + s * (at[i + 1][c] - at[i][c]))
    }

    /// The answer that the chords give, or the pieces themselves where the
    /// chords are too far off them to tell.
    fn told<T>(&self, answer: impl Fn(bool) -> Option<T>) -> Option<T> {
        answer(false).or_else(|| answer(true))
    }

    /// The crossings of a straight path in the parameters. The chords say where
    /// it crosses a piece. With `exact`, the piece's own curve then says just
    /// where.
    fn crossings(&self, from: Uv, to: Uv, exact: bool) -> Path {
        self.crossings_within(from, to, exact, CLEAR)
    }

    /// The crossings of a path, read from the chords within `clear` times
    /// what they may be off of the path's line.
    fn crossings_within(&self, from: Uv, to: Uv, exact: bool, clear: f64) -> Path {
        // What is left of a curve's distance from itself, in millimetres.
        const LAST: f64 = 1e-9;
        let mut read = 0u64;
        let flat = |p: Uv| [p[0] * self.scale[0], p[1] * self.scale[1]];
        let (a, b) = (flat(from), flat(to));
        let way = less(b, a);
        let whole = way[0].hypot(way[1]);
        if whole <= 0.0 {
            return Path {
                crossings: Vec::new(),
                clear: vec![0.0],
                sure: vec![0.0],
            };
        }
        // The turns of a row that the path can meet.
        let shifts = |i: usize, span: &[Uv; 2]| -> Vec<f64> {
            let Some(period) = self.periods[i] else {
                return vec![0.0];
            };
            let (low, high) = (span[0][i], span[1][i]);
            let first = ((from[i].min(to[i]) - high) / period).ceil() as i64;
            let last = ((from[i].max(to[i]) - low) / period).floor() as i64;
            (first..=last).map(|k| k as f64 * period).collect()
        };
        // Along the path and across it.
        let split = |p: Uv| -> [f64; 2] {
            let off = less(p, a);
            [
                (off[0] * way[0] + off[1] * way[1]) / whole,
                turn(way, off) / whole,
            ]
        };
        // How far a box of a row lies to one side of the path's line, with
        // the row a whole turn on: nothing where the line goes through the
        // box. The height over the line is a sum of what each parameter
        // gives, so its least and its most over a box are sums of theirs.
        let aside = |[low, high]: &[Uv; 2], [su, sv]: Uv| -> f64 {
            let u = [low[0] + su, high[0] + su].map(|u| -way[1] * (u * self.scale[0] - a[0]));
            let v = [low[1] + sv, high[1] + sv].map(|v| way[0] * (v * self.scale[1] - a[1]));
            let least = (u[0].min(u[1]) + v[0].min(v[1])) / whole;
            let most = (u[0].max(u[1]) + v[0].max(v[1])) / whole;
            least.max(-most).max(0.0)
        };
        // Places where the path is told by too little: where, how far to
        // either side, and how clearly.
        let mut doubts: Vec<[f64; 3]> = Vec::new();
        let mut found: Vec<(Crossing, f64)> = Vec::new();
        for (&piece, own) in &self.rows {
            let Row {
                t,
                at: row,
                off,
                span,
                loose: _,
                stretches,
            } = own;
            let reach = 4.0 * off + LAST;
            let last = row.len() - 1;
            for (su, sv) in shifts(0, span)
                .into_iter()
                .flat_map(|su| shifts(1, span).into_iter().map(move |sv| (su, sv)))
            {
                read += 1;
                if aside(span, [su, sv]) > clear * reach {
                    continue;
                }
                // The stretches that the path's line comes near, as runs of
                // chords from one point of the row to another.
                let mut runs: Vec<[usize; 2]> = Vec::new();
                for (n, held) in stretches.iter().enumerate() {
                    read += 1;
                    if aside(held, [su, sv]) > clear * reach {
                        continue;
                    }
                    let (from, to) = (n * STRETCH, ((n + 1) * STRETCH).min(last));
                    match runs.last_mut() {
                        Some(run) if run[1] == from => run[1] = to,
                        _ => runs.push([from, to]),
                    }
                }
                // Their points along the path and across it, with the point
                // before each run and the one after it: whether a piece
                // turns back at a point is read from the points beside it.
                let mapped: Vec<(usize, Vec<[f64; 2]>)> = runs
                    .iter()
                    .map(|[from, to]| {
                        let (low, high) = (from.saturating_sub(1), (to + 1).min(last));
                        let points = row[low..=high]
                            .iter()
                            .map(|p| split(flat([p[0] + su, p[1] + sv])))
                            .collect();
                        (low, points)
                    })
                    .collect();
                read += mapped.iter().map(|run| run.1.len() as u64).sum::<u64>();
                let point = |k: usize| -> [f64; 2] {
                    let run = mapped.iter().rev().find(|run| run.0 <= k);
                    let (low, points) = run.expect("a point of a run");
                    points[k - low]
                };
                // A point of the piece itself, near one of its chords' ends.
                let on = |t: f64, near: usize| {
                    let p = self.uv(self.pieces[&piece].point(t), Some(row[near]), own.loose);
                    split(flat([p[0] + su, p[1] + sv]))
                };
                // Two parameters between which the piece crosses the path.
                let mut spans: Vec<([f64; 2], [[f64; 2]; 2], usize)> = Vec::new();
                for k in runs.iter().flat_map(|[from, to]| *from..=*to) {
                    let [x, h] = point(k);
                    // A path near an end, or near where a piece turns back,
                    // is told by too little.
                    let ends = k == 0 || k == last;
                    let turns = !ends && (point(k - 1)[1] - h) * (point(k + 1)[1] - h) > 0.0;
                    if !(ends || turns) || !(-reach..=whole + reach).contains(&x) {
                        continue;
                    }
                    // A chord that leads to a corner is no part of a curve that could turn.
                    let led = !ends && (t[k - 1] >= t[k] || t[k] >= t[k + 1]);
                    if !exact || ends || led || h.abs() > reach {
                        let reach = if exact { LAST } else { reach };
                        doubts.push([x, reach, h.abs() / reach]);
                        continue;
                    }
                    // Where the piece itself turns back, and the two crossings
                    // that no chord has if it goes over the path there.
                    let up = if point(k - 1)[1] < h { 1.0 } else { -1.0 };
                    const SHARE: f64 = 0.618_034;
                    let (mut low, mut high) = (t[k - 1], t[k + 1]);
                    let (mut c, mut d) = (high - SHARE * (high - low), low + SHARE * (high - low));
                    let (mut at_c, mut at_d) = (on(c, k), on(d, k));
                    // The height turns as a square, so a share of 1e-6 is past
                    // the last digit of it.
                    for _ in 0..28 {
                        if up * at_c[1] > up * at_d[1] {
                            (high, d, at_d) = (d, c, at_c);
                            c = high - SHARE * (high - low);
                            at_c = on(c, k);
                        } else {
                            (low, c, at_c) = (c, d, at_d);
                            d = low + SHARE * (high - low);
                            at_d = on(d, k);
                        }
                    }
                    let (top, there) = if up * at_c[1] > up * at_d[1] {
                        (c, at_c)
                    } else {
                        (d, at_d)
                    };
                    doubts.push([there[0], LAST, there[1].abs() / LAST]);
                    if (there[1] > 0.0) != (h > 0.0) && (point(k - 1)[1] > 0.0) == (h > 0.0) {
                        spans.push(([t[k - 1], top], [point(k - 1), there], k));
                        spans.push(([top, t[k + 1]], [there, point(k + 1)], k));
                    }
                }
                for k in runs.iter().flat_map(|[from, to]| *from..*to) {
                    let pair = [point(k), point(k + 1)];
                    // A chord that keeps to the path says nothing of it over
                    // all its length.
                    let far = pair[0][1].abs().max(pair[1][1].abs());
                    let least = if exact { LAST } else { reach };
                    if far <= least {
                        let middle = 0.5 * (pair[0][0] + pair[1][0]);
                        let half = 0.5 * (pair[1][0] - pair[0][0]).abs();
                        doubts.push([middle, half, far / least]);
                    }
                    if (pair[0][1] > 0.0) != (pair[1][1] > 0.0) {
                        spans.push(([t[k], t[k + 1]], [pair[0], pair[1]], k));
                    }
                }
                for ([mut low, mut high], [mut p, mut q], near) in spans {
                    let mut reach = reach;
                    let down = q[1] < p[1];
                    let long = (q[0] - p[0]).hypot(q[1] - p[1]);
                    let steep = if long > 0.0 {
                        (q[1] - p[1]).abs() / long
                    } else {
                        1.0
                    };
                    if exact && low >= high {
                        reach = LAST;
                    } else if exact {
                        // False position, with a halving where it stalls.
                        for step in 0..48 {
                            let share = if step % 3 == 2 {
                                0.5
                            } else {
                                p[1] / (p[1] - q[1])
                            };
                            let middle = low + share * (high - low);
                            let m = on(middle, near);
                            if (m[1] > 0.0) == (p[1] > 0.0) {
                                (low, p) = (middle, m);
                            } else {
                                (high, q) = (middle, m);
                            }
                            let long = (q[0] - p[0]).hypot(q[1] - p[1]);
                            if long < 0.1 * LAST || m[1].abs() < 1e-3 * LAST {
                                if m[1].abs() < 1e-3 * LAST {
                                    (p, q) = (m, m);
                                }
                                break;
                            }
                        }
                        reach = LAST;
                    }
                    let at = if exact && low < high {
                        0.5 * (p[0] + q[0])
                    } else {
                        p[0] + p[1] / (p[1] - q[1]) * (q[0] - p[0])
                    };
                    // Flat crossings are placed as badly as they are flat.
                    let reach = reach / steep.max(1e-9);
                    // Whether a crossing at an end of the path is on it.
                    for end in [0.0, whole] {
                        doubts.push([end, 0.0, (end - at).abs() / reach]);
                    }
                    if !(0.0..=whole).contains(&at) {
                        continue;
                    }
                    // The path goes to the left of a chord that goes down
                    // across it.
                    let forward = down == self.same;
                    let crossing = Crossing {
                        at,
                        from: (piece, !forward),
                        to: (piece, forward),
                    };
                    found.push((crossing, reach));
                }
            }
        }
        self.visit(read);
        found.sort_by(|a, b| a.0.at.total_cmp(&b.0.at));
        let (clear, sure) = (0..=found.len())
            .map(|i| {
                let before = i.checked_sub(1).map(|k| &found[k]);
                let after = found.get(i);
                let gap = match (before, after) {
                    (Some(x), Some(y)) => (y.0.at - x.0.at) / (x.1 + y.1),
                    _ => f64::INFINITY,
                };
                let low = before.map_or(0.0, |x| x.0.at);
                let high = after.map_or(whole, |x| x.0.at);
                let sure = doubts
                    .iter()
                    .filter(|[at, reach, _]| *at >= low - reach && *at <= high + reach)
                    .map(|doubt| doubt[2])
                    .fold(f64::INFINITY, f64::min);
                (sure.min(gap), sure)
            })
            .unzip();
        Path {
            crossings: found.into_iter().map(|f| f.0).collect(),
            clear,
            sure,
        }
    }

    /// The answer of the clearest of several paths. Each gives an answer and
    /// how clearly it is told.
    fn clearest<T>(
        &self,
        exact: bool,
        paths: impl Iterator<Item = [Uv; 2]>,
        answer: impl Fn(Path) -> Option<(f64, T)>,
    ) -> Option<T> {
        let mut best: Option<(f64, T)> = None;
        for [a, b] in paths {
            let Some(found) = answer(self.crossings(a, b, exact)) else {
                continue;
            };
            let clear = found.0;
            if best.as_ref().is_none_or(|b| clear > b.0) {
                best = Some(found);
            }
            if clear >= 4.0 {
                break;
            }
        }
        best.filter(|b| b.0 >= 1.0).map(|b| b.1)
    }

    /// The side of the boundary that a point off it sees: `Some(None)` where
    /// the face is not on that side, and `None` where no path tells.
    pub fn seen(&self, p: V) -> Option<Option<Side>> {
        self.told(|exact| self.seen_by(p, &self.sides, exact))
    }

    /// Whether a point is in the part of the surface that is on some sides of the
    /// boundary. `None` where it is no farther than `near` from the boundary or off the
    /// surface, and where no path tells.
    pub fn within(&self, p: V, sides: &BTreeSet<Side>, near: f64) -> Option<bool> {
        let foot = self.surface.foot(p, None);
        if foot.signed.abs() > near || self.room(foot.uv) <= near {
            return None;
        }
        // Where a profile touches its axis with both its ends, the place is on either side
        // of every boundary.
        if self.surface.ends_meet(p, near) {
            return None;
        }
        let seen = self.told(|exact| self.seen_by(p, sides, exact))?;
        Some(seen.is_some())
    }

    fn seen_by(&self, p: V, sides: &BTreeSet<Side>, exact: bool) -> Option<Option<Side>> {
        let pieces: Vec<usize> = self.rows.keys().copied().collect();
        let own = self.uv(p, None, 0.0);
        // Past the apex is the other half of a cone, which no face is on.
        let limits = self.limits();
        if (0..2).any(|i| own[i] < limits[i][0] - 1e-9 || own[i] > limits[i][1] + 1e-9) {
            return Some(None);
        }
        self.clearest(
            exact,
            (0..64).map(|k| {
                let b = self.onto(self.spot(pieces[k % pieces.len()], k), own);
                // Past the boundary, so that it is crossed.
                [own, std::array::from_fn(|i| b[i] + 0.05 * (b[i] - own[i]))]
            }),
            |path| path.start(sides),
        )
    }

    /// Paths from one row of boundary to another, each way round a surface
    /// that has two ways.
    pub fn between(&self, a: &[Side], b: &[Side]) -> Option<Vec<Vec<Crossing>>> {
        self.told(|exact| self.joined(a, b, exact))
    }

    fn joined(&self, a: &[Side], b: &[Side], exact: bool) -> Option<Vec<Vec<Crossing>>> {
        let ways: &[Uv] = if self.periods.iter().all(Option::is_some) {
            &[[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1.0, 1.0]]
        } else {
            &[[0.0, 0.0]]
        };
        let limits = self.limits();
        let poles = match &*self.surface {
            Surface::Sphere { .. } | Surface::Cone { .. } => [true; 2],
            Surface::Revolution { curve, f, range } => range.map(|v| on_axis(curve, f, v)),
            _ => [false; 2],
        };
        // Two spots on one line of the parameters, as on a circle of
        // latitude, have a path along it and none across, so some paths
        // start on one side of the line and end on the other.
        let aside = [0.0, 0.25, -0.25, 1.0, -1.0];
        // The longest part of a path that goes from one row to the other. Sent
        // round a ring, a path may also cross both close together past its end.
        let joins = |path: Path| {
            let on = |row: &[Side], c: &Crossing| row.contains(&c.from) || row.contains(&c.to);
            let all = &path.crossings;
            let ends = |a: &[Side], b: &[Side]| -> Option<[usize; 2]> {
                let i = all.iter().position(|c| on(a, c))?;
                let j = all.iter().rposition(|c| on(b, c))?;
                (i <= j).then_some([i, j])
            };
            let long = |[i, j]: &[usize; 2]| all[*j].at - all[*i].at;
            let [i, j] = ends(a, b)
                .into_iter()
                .chain(ends(b, a))
                .max_by(|x, y| long(x).total_cmp(&long(y)))?;
            let clear = path.clear[i + 1..=j].iter().copied().fold(4.0, f64::min);
            Some((clear, all[i..=j].to_vec()))
        };
        ways.iter()
            .map(|way| {
                let paths = (0..64).map(|k| {
                    let from = self.spot(a[pick(k, a.len(), b.len()).0].0, k);
                    let mut to =
                        self.onto(self.spot(b[pick(k, a.len(), b.len()).1].0, 3 * k + 1), from);
                    for i in 0..2 {
                        if let Some(turn) = self.periods[i] {
                            to[i] += if to[i] > from[i] { -turn } else { turn } * way[i];
                        }
                    }
                    let way = less(to, from);
                    let off = aside[(k + k / 5) % 5];
                    // Aside on a closed parameter is no more than part of a
                    // turn: a path along a thin drill would go round it as
                    // often as it is longer than wide.
                    let aside: Uv = [
                        off * way[1] * self.scale[1] / self.scale[0],
                        -off * way[0] * self.scale[0] / self.scale[1],
                    ];
                    let more: Uv = std::array::from_fn(|i| {
                        let most = self.periods[i].map_or(f64::INFINITY, |turn| 0.3 * turn);
                        0.05 * way[i] + aside[i].clamp(-most, most)
                    });
                    // Past a pole there is nothing to cross. Past a border
                    // there is the edge that lies on it.
                    let held = |p: Uv| -> Uv {
                        let low = if poles[0] { limits[1][0] } else { p[1] };
                        let high = if poles[1] { limits[1][1] } else { p[1] };
                        [p[0], p[1].max(low).min(high)]
                    };
                    [
                        held(less(from, more)),
                        held([to[0] + more[0], to[1] + more[1]]),
                    ]
                });
                self.clearest(exact, paths, joins)
            })
            .collect()
    }

    /// Which cycles of boundary bound one part of the face. `None` where two are
    /// too close to tell.
    ///
    /// A path across the face stays in one part from one crossing to the next,
    /// so the sides that face each other over that stretch bound the same one.
    /// A path from one cycle to another finds all it needs: on a surface
    /// without a handle, a path that leaves a part through a cycle comes back
    /// through the same one. A torus has two ways round, and a path is sent
    /// each way.
    pub fn groups(&self, cycles: &[Vec<Side>]) -> Option<Vec<usize>> {
        fn root(group: &mut [usize], mut i: usize) -> usize {
            while group[i] != i {
                i = group[i];
            }
            i
        }
        let mut group: Vec<usize> = (0..cycles.len()).collect();
        let cycle_of: BTreeMap<Side, usize> = cycles
            .iter()
            .enumerate()
            .flat_map(|(i, cycle)| cycle.iter().map(move |side| (*side, i)))
            .collect();
        for row in cycles.iter().skip(1) {
            for path in self.between(&cycles[0], row)? {
                for pair in path.windows(2) {
                    let (Some(&x), Some(&y)) =
                        (cycle_of.get(&pair[0].to), cycle_of.get(&pair[1].from))
                    else {
                        continue;
                    };
                    let (x, y) = (root(&mut group, x), root(&mut group, y));
                    group[x.max(y)] = x.min(y);
                }
            }
        }
        Some((0..cycles.len()).map(|i| root(&mut group, i)).collect())
    }

    /// The part of the surface that a boundary parts off, whatever way the boundary is
    /// written: for each strand whether the face is on the left of it as listed.
    /// `true` beside them where the other part could be the face as well. `None` where
    /// no path tells.
    ///
    /// A closed curve parts the surface in two (Jordan), and a path changes from one
    /// part to the other at every crossing. A surface that goes on for ever or ends at a
    /// border has an outside, which no bounded face holds, so a path from there says
    /// which part is the face. One that closes has none. There a seam says it: an edge
    /// that the face has on both sides lies in the face. Without a seam nothing does.
    ///
    /// `loose` is how far a piece may be from where it is drawn. Two that are nearer each
    /// other than that may lie the other way round, and a face often ends in a spike
    /// between two such edges. Only where no path is clear of them are they taken as they
    /// are drawn.
    pub fn parted(
        &self,
        strands: &[Vec<Side>],
        seams: &BTreeSet<usize>,
        loose: &dyn Fn(usize) -> f64,
    ) -> Option<(Vec<bool>, bool, bool)> {
        if strands.is_empty() {
            return Some((Vec::new(), false, false));
        }
        self.told(|exact| self.parted_by(strands, seams, loose, exact))
            .or_else(|| self.told(|exact| self.parted_by(strands, seams, &|_| 0.0, exact)))
    }

    fn parted_by(
        &self,
        strands: &[Vec<Side>],
        seams: &BTreeSet<usize>,
        loose: &dyn Fn(usize) -> f64,
        exact: bool,
    ) -> Option<(Vec<bool>, bool, bool)> {
        let strand_of: BTreeMap<usize, (usize, bool)> = strands
            .iter()
            .enumerate()
            .flat_map(|(s, row)| {
                row.iter()
                    .map(move |(piece, forward)| (*piece, (s, *forward)))
            })
            .collect();
        let open = self.open();
        let mut held = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
        for row in self.rows.values() {
            for i in 0..2 {
                held[0][i] = held[0][i].min(row.span[0][i]);
                held[1][i] = held[1][i].max(row.span[1][i]);
            }
        }
        let seam: Vec<usize> = seams.iter().copied().collect();
        let either = open.is_empty() && seam.is_empty();
        let mut told: Vec<Option<bool>> = vec![None; strands.len()];
        if either {
            told[0] = Some(true);
        }
        let mut contradicted = false;
        let share = |k: usize, by: f64| (0.5 + by * k as f64).fract();
        for s in 0..strands.len() {
            if told[s].is_some() {
                continue;
            }
            let mut best: Option<(f64, Vec<(usize, bool)>)> = None;
            let mut raw: Option<(f64, Vec<(usize, bool)>)> = None;
            let mut torn = 0;
            for k in 0..64 {
                let to = self.spot(strands[s][k % strands[s].len()].0, k);
                let from = if open.is_empty() {
                    let start = if either {
                        strands[0][k % strands[0].len()].0
                    } else {
                        seam[k % seam.len()]
                    };
                    let mut from = self.onto(self.spot(start, 3 * k + 1), to);
                    // Each way round a surface that has two.
                    for (i, way) in [k / 2 % 2, k / 4 % 2].into_iter().enumerate() {
                        if let (Some(turn), 1) = (self.periods[i], way) {
                            from[i] += if from[i] > to[i] { -turn } else { turn };
                        }
                    }
                    from
                } else {
                    let (i, up) = open[k % open.len()];
                    let past = 0.07 * (held[1][i] - held[0][i]) + 1.0 / self.scale[i];
                    let mut from = [0.0; 2];
                    from[i] = if up {
                        held[1][i] + past
                    } else {
                        held[0][i] - past
                    };
                    let (o, aside) = (1 - i, share(k, 0.618_034));
                    from[o] = match self.periods[o] {
                        Some(turn) => to[o] + 0.4 * turn * (aside - 0.5),
                        None => held[0][o] + aside * (held[1][o] - held[0][o]),
                    };
                    from
                };
                // Past the boundary at both ends, so that it is crossed there.
                let more: Uv = std::array::from_fn(|i| 0.05 * (to[i] - from[i]));
                let start = if open.is_empty() {
                    less(from, more)
                } else {
                    from
                };
                let mut path = self.crossings(start, [to[0] + more[0], to[1] + more[1]], exact);
                if std::env::var_os("CX_NO_LOOSEN").is_none() {
                    path.loosen(loose);
                }
                let Some(found) = path.parts(&strand_of, seams, &told, !open.is_empty(), false)
                else {
                    continue;
                };
                if !found.1.iter().any(|(strand, _)| *strand == s) {
                    continue;
                }
                let clear = found.0;
                if raw.as_ref().is_none_or(|best| clear > best.0) {
                    raw = Some(found.clone());
                }
                // Two edges that run beside each other cross by a hair here and there,
                // and a path through such a place finds the face on the left of one
                // and on the right of the other. It says nothing of the rest.
                let same = |(strand, left): &(usize, bool)| {
                    let first = found.1.iter().find(|own| own.0 == *strand);
                    told[*strand].is_none_or(|told| told == *left)
                        && first.is_none_or(|own| own.1 == *left)
                };
                if !found.1.iter().all(same) {
                    torn += 1;
                    if torn == TORN {
                        return None;
                    }
                    continue;
                }
                if best.as_ref().is_none_or(|best| clear > best.0) {
                    best = Some(found);
                }
                if clear >= 4.0 {
                    break;
                }
            }
            let use_best = if torn > 0 { raw.or(best)? } else { best? };
            for (strand, left) in use_best.1 {
                told[strand] = Some(left);
            }
            contradicted |= torn > 0;
        }
        Some((
            told.into_iter().collect::<Option<_>>()?,
            either,
            contradicted,
        ))
    }

    /// The borders of the surface that no bounded face reaches: along which parameter each
    /// is, and whether it is at the high end. One that closes has none.
    /// The division of the loops as the older reading took it.
    pub fn parted_main(
        &self,
        strands: &[Vec<Side>],
        seams: &BTreeSet<usize>,
    ) -> Option<(Vec<bool>, bool)> {
        if strands.is_empty() {
            return Some((Vec::new(), false));
        }
        self.told(|exact| self.parted_main_by(strands, seams, exact))
    }

    fn parted_main_by(
        &self,
        strands: &[Vec<Side>],
        seams: &BTreeSet<usize>,
        exact: bool,
    ) -> Option<(Vec<bool>, bool)> {
        let strand_of: BTreeMap<usize, (usize, bool)> = strands
            .iter()
            .enumerate()
            .flat_map(|(s, row)| {
                row.iter()
                    .map(move |(piece, forward)| (*piece, (s, *forward)))
            })
            .collect();
        let open = self.open();
        let mut held = [[f64::INFINITY; 2], [f64::NEG_INFINITY; 2]];
        for row in self.rows.values() {
            for i in 0..2 {
                held[0][i] = held[0][i].min(row.span[0][i]);
                held[1][i] = held[1][i].max(row.span[1][i]);
            }
        }
        let seam: Vec<usize> = seams.iter().copied().collect();
        let either = open.is_empty() && seams.is_empty();
        let mut told: Vec<Option<bool>> = vec![None; strands.len()];
        if either {
            told[0] = Some(true);
        }
        let share = |k: usize, by: f64| (0.5 + by * k as f64).fract();
        for s in 0..strands.len() {
            if told[s].is_some() {
                continue;
            }
            let mut best: Option<(f64, Vec<(usize, bool)>)> = None;
            for k in 0..64 {
                let to = self.spot(strands[s][k % strands[s].len()].0, k);
                let from = if open.is_empty() {
                    let start = if either {
                        strands[0][k % strands[0].len()].0
                    } else {
                        seam[k % seam.len()]
                    };
                    let mut from = self.onto(self.spot(start, 3 * k + 1), to);
                    for (i, way) in [k / 2 % 2, k / 4 % 2].into_iter().enumerate() {
                        if let (Some(turn), 1) = (self.periods[i], way) {
                            from[i] += if from[i] > to[i] { -turn } else { turn };
                        }
                    }
                    from
                } else {
                    let (i, up) = open[k % open.len()];
                    let past = 0.07 * (held[1][i] - held[0][i]) + 1.0 / self.scale[i];
                    let mut from = [0.0; 2];
                    from[i] = if up {
                        held[1][i] + past
                    } else {
                        held[0][i] - past
                    };
                    let (o, aside) = (1 - i, share(k, 0.618_034));
                    from[o] = match self.periods[o] {
                        Some(turn) => to[o] + 0.4 * turn * (aside - 0.5),
                        None => held[0][o] + aside * (held[1][o] - held[0][o]),
                    };
                    from
                };
                let more: Uv = std::array::from_fn(|i| 0.05 * (to[i] - from[i]));
                let start = if open.is_empty() {
                    less(from, more)
                } else {
                    from
                };
                let path = self.crossings(start, [to[0] + more[0], to[1] + more[1]], exact);
                let Some(found) = path.parts(&strand_of, seams, &told, !open.is_empty(), true)
                else {
                    continue;
                };
                if !found.1.iter().any(|(strand, _)| *strand == s) {
                    continue;
                }
                let clear = found.0;
                if best.as_ref().is_none_or(|best| clear > best.0) {
                    best = Some(found);
                }
                if clear >= 4.0 {
                    break;
                }
            }
            for (strand, left) in best?.1 {
                if told[strand].is_some_and(|other| other != left) {
                    return None;
                }
                told[strand] = Some(left);
            }
        }
        Some((told.into_iter().collect::<Option<_>>()?, either))
    }

    pub fn open(&self) -> Vec<(usize, bool)> {
        let limits = self.limits();
        let poles = Shape::of(&self.surface).poles;
        let mut open: Vec<(usize, bool)> = Vec::new();
        for i in (0..2).filter(|i| self.periods[*i].is_none()) {
            for (value, up) in limits[i].into_iter().zip([false, true]) {
                let pole = |(_, axis, at): &(V, usize, f64)| {
                    *axis == i && (at - value).abs() <= 1e-9 * (1.0 + value.abs())
                };
                if value.is_infinite() || !poles.iter().any(pole) {
                    open.push((i, up));
                }
            }
        }
        open
    }

    /// Whether a boundary of seams alone goes round the parameters anticlockwise. The
    /// face is all of a surface that closes both ways. `None` where the way it goes says
    /// nothing, as for a seam between two poles.
    pub fn round_seams(&self, row: &[Side]) -> Option<bool> {
        let [Some(a), Some(b)] = self.periods else {
            return None;
        };
        let (mut area, mut at) = (0.0, [0.0; 2]);
        for (piece, forward) in row {
            let own = &self.rows[piece].at;
            let place = |k: usize| own[if *forward { k } else { own.len() - 1 - k }];
            let shift = less(at, place(0));
            for k in 1..own.len() {
                let next = [place(k)[0] + shift[0], place(k)[1] + shift[1]];
                area += 0.5 * (at[0] * next[1] - at[1] * next[0]);
                at = next;
            }
        }
        (area.abs() > 0.5 * a * b).then_some(area > 0.0)
    }

    /// How far a face may reach along each parameter past its boundary.
    fn limits(&self) -> [[f64; 2]; 2] {
        const FAR: [f64; 2] = [f64::NEG_INFINITY, f64::INFINITY];
        let quarter = std::f64::consts::FRAC_PI_2;
        match &*self.surface {
            Surface::Plane(_) | Surface::Cylinder { .. } | Surface::Torus { .. } => [FAR; 2],
            Surface::Cone { r, slope, .. } => {
                let apex = -r / slope;
                // The boundary may start at the apex itself.
                let far = self.rows.values().flat_map(|row| &row.at);
                let far = far.map(|uv| uv[1] - apex);
                let up = far
                    .max_by(|a, b| a.abs().total_cmp(&b.abs()))
                    .is_some_and(|far| far > 0.0);
                [
                    FAR,
                    if up {
                        [apex, f64::INFINITY]
                    } else {
                        [f64::NEG_INFINITY, apex]
                    },
                ]
            }
            Surface::Sphere { .. } => [FAR, [-quarter, quarter]],
            Surface::Patch(p) => p.domain(),
            Surface::Revolution { range, .. } => [FAR, *range],
        }
    }

    /// How far a point is from the chords of the boundary, in millimetres.
    fn room(&self, uv: Uv) -> f64 {
        self.room_past(uv, 1.0 + 1e-9)
    }

    /// How far a point is from the chords, read from the boxes that are no
    /// more than `past` times farther off than the nearest chord so far.
    fn room_past(&self, uv: Uv, past: f64) -> f64 {
        let flat = |p: Uv| [p[0] * self.scale[0], p[1] * self.scale[1]];
        let q = flat(uv);
        // No chord in a box is nearer the point than this, on whatever turn
        // each of them is taken.
        let clear = |[low, high]: &[Uv; 2]| -> f64 {
            let gap: Uv = std::array::from_fn(|i| {
                let apart = |by: f64| (low[i] + by - uv[i]).max(uv[i] - high[i] - by).max(0.0);
                match self.periods[i] {
                    Some(turn) if high[i] - low[i] >= turn => 0.0,
                    Some(turn) => {
                        let by = ((uv[i] - 0.5 * (low[i] + high[i])) / turn).round() * turn;
                        apart(by - turn).min(apart(by)).min(apart(by + turn))
                    }
                    None => apart(0.0),
                }
            });
            (gap[0] * self.scale[0]).hypot(gap[1] * self.scale[1])
        };
        let (mut least, mut read) = (f64::INFINITY, 0u64);
        for row in self.rows.values() {
            let last = row.at.len() - 1;
            for (n, held) in row.stretches.iter().enumerate() {
                read += 1;
                // A box that is farther off than the nearest chord so far
                // holds none nearer.
                if clear(held) > least * past {
                    continue;
                }
                let chords = &row.at[n * STRETCH..=((n + 1) * STRETCH).min(last)];
                read += chords.len() as u64;
                for pair in chords.windows(2) {
                    let middle = std::array::from_fn(|i| 0.5 * (pair[0][i] + pair[1][i]));
                    let shift = less(self.onto(middle, uv), middle);
                    let [a, b] =
                        [pair[0], pair[1]].map(|p| flat([p[0] + shift[0], p[1] + shift[1]]));
                    let (way, off) = (less(b, a), less(q, a));
                    let long = way[0] * way[0] + way[1] * way[1];
                    let s = if long > 0.0 {
                        ((off[0] * way[0] + off[1] * way[1]) / long).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    least = least.min((off[0] - s * way[0]).hypot(off[1] - s * way[1]));
                }
            }
        }
        self.visit(read);
        least
    }

    /// Points inside the part of the face on the left of some sides, those
    /// with the most room first.
    pub fn interiors(&self, mine: &[Side]) -> Vec<V> {
        const FIRST: usize = 8;
        self.interiors_by(mine, FIRST)
    }

    /// The first so many of [`Self::interiors`].
    pub fn first_interiors(&self, mine: &[Side], count: usize) -> Vec<V> {
        let mut out = self.interiors_by(mine, count);
        out.truncate(count);
        out
    }

    fn interiors_by(&self, mine: &[Side], first: usize) -> Vec<V> {
        self.told(|exact| Some(self.inside(mine, exact, first)).filter(|found| !found.is_empty()))
            .unwrap_or_default()
    }

    /// The points, so many of them in the order of their room and the others in that
    /// of their paths.
    fn inside(&self, mine: &[Side], exact: bool, first: usize) -> Vec<V> {
        let own: BTreeSet<Side> = mine.iter().copied().collect();
        let limits = self.limits();
        let n = mine.len();
        let mut found: Vec<(f64, Uv)> = Vec::new();
        let take = |found: &mut Vec<(f64, Uv)>, a: Uv, b: Uv, open: bool| {
            let path = self.crossings(a, b, exact);
            let (crossings, clear) = (&path.crossings, &path.clear);
            let way = less(b, a);
            let whole = (way[0] * self.scale[0]).hypot(way[1] * self.scale[1]);
            let mut consider = |from: f64, to: f64| {
                // The middle has the most room. Of a face that is the same on
                // both sides of a line of contact, every middle is on the line.
                for (room, share) in [(1.0, 0.5), (0.5, 0.25), (0.5, 0.75)] {
                    let s = (from + share * (to - from)) / whole;
                    let room = room * (to - from);
                    found.push((room, [a[0] + s * way[0], a[1] + s * way[1]]));
                }
            };
            let inside = path.inside(&own);
            for (k, pair) in crossings.windows(2).enumerate() {
                if clear[k + 1] >= 1.0 && inside[k + 1] {
                    consider(pair[0].at, pair[1].at);
                }
            }
            // Past the last crossing, up to a pole or a border.
            if open
                && let Some(last) = crossings.last()
                && clear[crossings.len()] >= 1.0
                && inside[crossings.len()]
            {
                consider(last.at, whole);
            }
        };
        for k in 0..24 {
            let a = self.spot(mine[pick(k, n, n).0].0, k);
            let b = self.onto(self.spot(mine[pick(k, n, n).1].0, 3 * k + 1), a);
            let more: Uv = std::array::from_fn(|i| 0.05 * (b[i] - a[i]));
            let end = [b[0] + more[0], b[1] + more[1]];
            take(&mut found, less(a, more), end, false);
        }
        // Straight along each parameter: to its limit, or all the way round.
        for k in 0..8 {
            let a = self.spot(mine[k % n].0, 2 * k);
            for i in 0..2 {
                for (end, sign) in [(0, -1.0), (1, 1.0)] {
                    let mut b = a;
                    b[i] = match self.periods[i] {
                        Some(turn) => a[i] + sign * 1.05 * turn,
                        None if limits[i][end].is_finite() => limits[i][end],
                        None => continue,
                    };
                    let mut start = a;
                    start[i] -= 0.02 * (b[i] - a[i]);
                    take(&mut found, start, b, self.periods[i].is_none());
                }
            }
        }
        // Those tries end near the pieces they are drawn between. A ring whose
        // one boundary has many pieces has them all there, and the paths run on
        // the other side of it. From any piece a path that goes on past the
        // whole boundary is in the face on one side, up to the next piece.
        if found.is_empty() {
            let mut far = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for uv in self.rows.values().flat_map(|row| &row.at) {
                for (far, x) in far.iter_mut().zip(uv) {
                    *far = [far[0].min(*x), far[1].max(*x)];
                }
            }
            for k in 0..n.min(24) {
                let a = self.spot(mine[k].0, 2 * k);
                for i in (0..2).filter(|i| self.periods[*i].is_none()) {
                    for end in (0..2).filter(|end| limits[i][*end].is_infinite()) {
                        let mut b = a;
                        b[i] = far[i][end] + 0.05 * (far[i][end] - far[i][1 - end]);
                        let mut start = a;
                        start[i] -= 0.02 * (b[i] - a[i]);
                        take(&mut found, start, b, false);
                    }
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        // A path that runs beside a piece has a long way on it and no room, so
        // the distance to the boundary decides. It is no more than the way is
        // long, so only those that may be the best are measured.
        let mut best: Vec<(f64, Uv)> = Vec::new();
        let mut ready: Vec<(f64, Uv)> = Vec::new();
        let mut rest = found.into_iter().peekable();
        while best.len() < first {
            let top = (0..ready.len()).max_by(|i, j| ready[*i].0.total_cmp(&ready[*j].0));
            let room = top.map_or(0.0, |i| ready[i].0);
            if let Some((_, uv)) = rest.next_if(|next| top.is_none() || next.0 > room) {
                ready.push((self.room(uv), uv));
            } else if let Some(i) = top {
                best.push(ready.swap_remove(i));
            } else {
                break;
            }
        }
        ready.extend(rest);
        ready.sort_by(|a, b| b.0.total_cmp(&a.0));
        // A path may go on round a closed patch, whose parameters do not.
        let held = |uv: Uv| -> Uv {
            std::array::from_fn(|i| match (&*self.surface, self.periods[i]) {
                (Surface::Patch(_), Some(turn)) => {
                    limits[i][0] + (uv[i] - limits[i][0]).rem_euclid(turn)
                }
                _ => uv[i],
            })
        };
        best.into_iter()
            .chain(ready)
            .map(|(_, uv)| self.surface.point(held(uv)))
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use catallax_numbers::Decider;

    use super::*;
    use crate::tolerant::edit::boolean::{Kind, boolean};
    use crate::tolerant::edit::drill::{DrillBand, solid};
    use crate::tolerant::edit::solid::{Solid, Use};

    /// A rod about an axis.
    fn rod(o: V, z: V, radius: f64, long: f64) -> Solid {
        let band = DrillBand {
            depth: [0.0, long],
            radius: [radius; 2],
            wall: Vec::new(),
            end: Vec::new(),
        };
        solid(o, z, &[band]).expect("a rod")
    }

    /// A disc with nine bores and a slanted blind bore into its wall: flat
    /// faces with many holes, and a round one with a hole in it.
    fn drilled() -> Solid {
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let mut disc = rod([0.0; 3], up, 30.0, 10.0);
        for k in 0..9 {
            let (sine, cosine) = (0.7 * f64::from(k)).sin_cos();
            let far = 6.0 + 2.2 * f64::from(k);
            let bore = rod(
                [far * cosine, far * sine, -5.0],
                up,
                1.0 + 0.1 * f64::from(k),
                20.0,
            );
            disc = boolean(&disc, &bore, Kind::Subtract, dec).expect("a bore");
        }
        let side = rod([40.0, -2.0, 4.0], [-1.0, 0.2, 0.1], 2.0, 12.0);
        boolean(&disc, &side, Kind::Subtract, dec).expect("a bore into the wall")
    }

    fn chart_of(solid: &Solid, face: usize, visits: &Visits) -> Chart {
        let uses = || solid.faces[face].loops.iter().flatten();
        let pieces = uses().map(|u| {
            let e = &solid.edges[u.edge];
            (u.edge, Arc::clone(&e.curve), e.range)
        });
        let sides = uses().map(|u| (u.edge, u.forward)).collect();
        let corners = |edge: usize| solid.edges[edge].ends.map(|v| (v, solid.vertices[v].tol));
        let loose = |edge: usize| solid.edges[edge].tol;
        Chart::new(
            &solid.faces[face],
            pieces,
            sides,
            &corners,
            &loose,
            true,
            visits,
        )
    }

    /// A path reads the chords its line comes near and tells what it tells
    /// when it reads every chord of the face, and the room of a point is
    /// the same read either way. Read near, a face with many holes costs a
    /// path a fraction of its chords.
    #[test]
    fn a_path_reads_the_chords_near_it_and_tells_the_same() {
        let body = drilled();
        let (near, all) = (Visits::default(), Visits::default());
        let order = std::sync::atomic::Ordering::Relaxed;
        let mut paths = 0;
        for face in 0..body.faces.len() {
            if body.faces[face].loops.is_empty() {
                continue;
            }
            let charts = [chart_of(&body, face, &near), chart_of(&body, face, &all)];
            let pieces: Vec<usize> = charts[0].rows.keys().copied().collect();
            for k in 0..200 {
                // From a spot on one piece to past a spot on another, and
                // from beside the first across the face.
                let a = charts[0].spot(pieces[k % pieces.len()], k);
                let b =
                    charts[0].onto(charts[0].spot(pieces[(7 * k + 3) % pieces.len()], 5 * k), a);
                let s = 0.3 + 0.1 * (k % 5) as f64;
                let from: Uv = std::array::from_fn(|i| a[i] + s * (b[i] - a[i]));
                let to: Uv = std::array::from_fn(|i| b[i] + 0.05 * (b[i] - a[i]));
                for exact in [false, true] {
                    let one = charts[0].crossings_within(from, to, exact, CLEAR);
                    let two = charts[1].crossings_within(from, to, exact, f64::INFINITY);
                    let told = |path: &Path| -> Vec<(u64, Side, Side)> {
                        let all = path.crossings.iter();
                        all.map(|c| (c.at.to_bits(), c.from, c.to)).collect()
                    };
                    assert_eq!(told(&one), told(&two), "face {face}, path {k}");
                    let capped = |clear: &[f64]| -> Vec<u64> {
                        clear.iter().map(|x| x.min(4.0).to_bits()).collect()
                    };
                    assert_eq!(
                        capped(&one.clear),
                        capped(&two.clear),
                        "face {face}, path {k}"
                    );
                    assert_eq!(
                        capped(&one.sure),
                        capped(&two.sure),
                        "face {face}, path {k}"
                    );
                    paths += 1;
                }
                let room = [
                    charts[0].room_past(from, 1.0 + 1e-9),
                    charts[1].room_past(from, f64::INFINITY),
                ];
                assert_eq!(
                    room[0].to_bits(),
                    room[1].to_bits(),
                    "face {face}, point {k}"
                );
            }
        }
        assert!(paths > 1000, "{paths}");
        let (near, all) = (near.load(order), all.load(order));
        assert!(2 * near < all, "{near} of {all} chords read");
    }

    /// A face between two boundaries has points in it with either of them cut
    /// into many pieces and listed first: the flat rings of a tube and its two
    /// walls.
    #[test]
    fn a_ring_has_points_however_its_boundaries_are_cut() {
        const CUTS: usize = 80;
        let dec = &mut Decider::default();
        let up = [0.0, 0.0, 1.0];
        let bore = rod([0.0, 0.0, -5.0], up, 27.0, 20.0);
        let tube = boolean(&rod([0.0; 3], up, 30.0, 10.0), &bore, Kind::Subtract, dec);
        let tube = tube.expect("a tube");
        assert_eq!(tube.faces.len(), 4);
        for (face, first) in (0..4).flat_map(|face| [(face, 0), (face, 1)]) {
            let f = &tube.faces[face];
            // A wall is cut open along a line, which is no boundary of it.
            let whole = |u: &&Use| tube.edges[u.edge].ends[0] == tube.edges[u.edge].ends[1];
            let rims: Vec<Use> = f.loops.iter().flatten().filter(whole).copied().collect();
            assert_eq!(rims.len(), 2, "face {face}");
            let mut pieces = Vec::new();
            let mut mine: Vec<Side> = Vec::new();
            for u in [rims[first], rims[1 - first]] {
                let e = &tube.edges[u.edge];
                let cuts = if u == rims[first] { CUTS } else { 1 };
                for k in 0..cuts {
                    let at =
                        |k: usize| e.range[0] + (e.range[1] - e.range[0]) * k as f64 / cuts as f64;
                    let piece = CUTS * u.edge + k;
                    pieces.push((piece, Arc::clone(&e.curve), [at(k), at(k + 1)]));
                    mine.push((piece, u.forward));
                }
            }
            let corners = |piece: usize| {
                let (edge, k) = (piece / CUTS, piece % CUTS);
                [k, (k + 1) % CUTS].map(|k| (CUTS * edge + k, 1e-9))
            };
            let sides = mine.iter().copied().collect();
            let visits = Visits::default();
            let chart = Chart::new(
                f,
                pieces.into_iter(),
                sides,
                &corners,
                &|_| 0.0,
                true,
                &visits,
            );
            let found = chart.interiors(&mine);
            assert!(!found.is_empty(), "face {face}, boundary {first} cut");
            for [x, y, z] in found {
                let r = x.hypot(y);
                assert!(
                    (27.01..29.99).contains(&r) || (0.01..9.99).contains(&z),
                    "face {face}, boundary {first} cut: {r} {z}"
                );
            }
        }
    }

    /// The nearest chord of an edge is the same read from the nearest box
    /// on as read chord by chord, to the last digit and at the same place.
    #[test]
    fn the_nearest_chord_is_found_without_reading_every_one() {
        use crate::tolerant::edit::geom::{add, along, dist, dot, sub};
        use crate::tolerant::edit::solid::Chords;
        let body = drilled();
        let mut asked = 0;
        for (k, edge) in body.edges.iter().enumerate() {
            let chords = Chords::of(edge, 1e-3);
            for n in 0..40 {
                // Points on the edge, beside it and far from it.
                let s = (0.381_966 + 0.618_034 * f64::from(n)).fract();
                let on = edge
                    .curve
                    .point(edge.range[0] + s * (edge.range[1] - edge.range[0]));
                let off = [0.0, 0.3, 7.0, 90.0][(n % 4) as usize];
                let q = add(on, [off, -0.5 * off, 0.25 * off]);
                let mut best = (f64::INFINITY, chords.t[0]);
                for i in 0..chords.p.len() - 1 {
                    let (a, b) = (chords.p[i], chords.p[i + 1]);
                    let d = sub(b, a);
                    let l = dot(d, d);
                    let s = if l > 0.0 {
                        (dot(sub(q, a), d) / l).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    let gap = dist(q, along(a, d, s));
                    if gap < best.0 {
                        best = (gap, chords.t[i] + (chords.t[i + 1] - chords.t[i]) * s);
                    }
                }
                let found = chords.nearest(q);
                assert_eq!(
                    (found.0.to_bits(), found.1.to_bits()),
                    (best.0.to_bits(), best.1.to_bits()),
                    "edge {k}, point {n}"
                );
                asked += 1;
            }
        }
        assert!(asked > 400, "{asked}");
    }
}
