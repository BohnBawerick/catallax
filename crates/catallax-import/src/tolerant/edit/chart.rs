//! Where paths across a face cross its boundary.
//!
//! A point is in a face when a path from it first meets the boundary from the
//! side the face is on. Nothing else about the surface is asked, so the same
//! rule serves every surface, and a boundary across a tube or a thread cannot
//! be taken for the near one, as it can when the nearest boundary decides.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

use super::geom::{Curve, Surface, Uv, V, dist, norm, on_axis};
use super::solid::Face;

/// A piece of boundary travelled one way, with the face on its left.
pub(crate) type Side = (usize, bool);

/// How many chords of faces' boundaries were read. The questions asked of a
/// face have no budget at hand, and a face with many holes is read over all
/// its chords for each of them. So the count is kept here, and the step that
/// asked pays it where it has a budget ([`super::solid::Read::charge`]).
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
    /// How many chords the rows have in all, and where reading them counts.
    chords: u64,
    visits: Visits,
}

#[derive(Clone, Debug)]
struct Row {
    /// The piece's parameters at the ends of its chords, and the points there.
    t: Vec<f64>,
    at: Vec<Uv>,
    /// How far the chords leave the piece, in millimetres.
    off: f64,
    /// The box of each run of [`RUN`] chords.
    runs: Vec<Box2>,
}

/// The least and the greatest of each parameter.
type Box2 = [[f64; 2]; 2];

/// A path that is told this clearly is told as well as any.
const CLEAR: f64 = 4.0;

/// How many chords one box holds.
const RUN: usize = 16;

impl Row {
    fn new(t: Vec<f64>, at: Vec<Uv>, off: f64) -> Self {
        let mut out = Self {
            t,
            at,
            off,
            runs: Vec::new(),
        };
        out.bound();
        out
    }
    /// Reads the boxes again after a point was moved.
    fn bound(&mut self) {
        let chords = self.at.len() - 1;
        let run = |first: usize| {
            let last = (first + RUN).min(chords);
            let mut out = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for p in &self.at[first..=last] {
                for i in 0..2 {
                    out[i] = [out[i][0].min(p[i]), out[i][1].max(p[i])];
                }
            }
            out
        };
        self.runs = (0..chords).step_by(RUN).map(run).collect();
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
        let mut periods = surface.periods();
        if let Surface::Patch(p) = &**surface {
            let (closed, d) = (p.closed(), p.domain());
            periods = std::array::from_fn(|i| closed[i].then(|| d[i][1] - d[i][0]));
        }
        let mut out = Self {
            surface: Arc::clone(surface),
            same: face.same,
            periods,
            scale: [0.0; 2],
            rows: BTreeMap::new(),
            sides,
            pieces: BTreeMap::new(),
            chords: 0,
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
            let mut t: Vec<f64> = Vec::new();
            for pair in curve.stations(range, 1e-3 * length).windows(2) {
                t.extend((0..8).map(|k| pair[0] + (pair[1] - pair[0]) * f64::from(k) / 8.0));
            }
            t.push(range[1]);
            let mut at: Vec<Uv> = Vec::with_capacity(t.len());
            for t in &t {
                at.push(out.uv(curve.point(*t), at.last().copied()));
            }
            if out.at_pole(at[0]) {
                at[0][0] = at[1][0];
            }
            let (_, du, dv) = surface.at(at[at.len() / 2]);
            out.scale[0] = out.scale[0].max(norm(du));
            out.scale[1] = out.scale[1].max(norm(dv));
            // Every other point against the chord past it, then the chords
            // through all of them are four times closer.
            let off = (2..at.len())
                .step_by(2)
                .map(|k| {
                    let middle = std::array::from_fn(|i| 0.5 * (at[k - 2][i] + at[k][i]));
                    dist(surface.point(middle), surface.point(at[k - 1])) / 4.0
                })
                .fold(0.0, f64::max);
            out.rows.insert(id, Row::new(t, at, off));
        }
        out.scale = out.scale.map(|s| if s > 0.0 { s } else { 1.0 });
        out.pieces = pieces
            .into_iter()
            .map(|(id, curve, _)| (id, curve))
            .collect();
        out.chords = out.rows.values().map(|row| row.at.len() as u64).sum();
        out.close(corners);
        out
    }

    /// Counts one reading of every chord.
    fn visit(&self) {
        self.visits
            .fetch_add(self.chords, std::sync::atomic::Ordering::Relaxed);
    }

    /// Brings the ends of pieces that share a corner together. They may miss
    /// each other by as much as the corner is loose, and a path must not slip
    /// through between them.
    fn close(&mut self, corners: &dyn Fn(usize) -> [(usize, f64); 2]) {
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
            if off <= 1e-9 || off > 2.0 * tol + 1e-6 || self.at_pole(shared) {
                continue;
            }
            let ends: Vec<_> = ends
                .iter()
                .map(|end| (*end, self.onto(shared, at(*end))))
                .collect();
            for ((id, end), uv) in ends {
                let row = self.rows.get_mut(&id).expect("a piece of the chart");
                let k = if end == 0 { 0 } else { row.at.len() - 1 };
                row.at[k] = uv;
                row.off = row.off.max(off);
                row.bound();
            }
        }
    }

    /// The parameters of a point, on the turn nearest another's.
    fn uv(&self, p: V, near: Option<Uv>) -> Uv {
        // On a spline the point before leads to the next.
        let seed = near.filter(|_| matches!(*self.surface, Surface::Patch(_)));
        let uv = self.surface.foot_on(p, seed, 0.0).uv;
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
        round && norm(self.surface.at(uv).1) <= 1e-9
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
        let row = &self.rows[&piece].at;
        let x = (0.05 + 0.9 * (0.381_966 + 0.618_034 * k as f64).fract()) * (row.len() - 1) as f64;
        let i = (x as usize).min(row.len() - 2);
        let s = x - i as f64;
        std::array::from_fn(|c| row[i][c] + s * (row[i + 1][c] - row[i][c]))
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
        // What is left of a curve's distance from itself, in millimetres.
        const LAST: f64 = 1e-9;
        self.visit();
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
        let shifts = |i: usize, runs: &[Box2]| -> Vec<f64> {
            let Some(period) = self.periods[i] else {
                return vec![0.0];
            };
            let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
            for run in runs {
                (low, high) = (low.min(run[i][0]), high.max(run[i][1]));
            }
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
        // Places where the path is told by too little: where, how far to
        // either side, and how clearly.
        let mut doubts: Vec<[f64; 3]> = Vec::new();
        let mut found: Vec<(Crossing, f64)> = Vec::new();
        let mut points: Vec<[f64; 2]> = Vec::new();
        for (
            &piece,
            Row {
                t,
                at: row,
                off,
                runs,
            },
        ) in &self.rows
        {
            let reach = 4.0 * off + LAST;
            let turned = shifts(1, runs);
            for (first, su, sv) in shifts(0, runs)
                .into_iter()
                .flat_map(|su| turned.iter().map(move |sv| (su, *sv)))
                .flat_map(|(su, sv)| (0..runs.len()).map(move |run| (run, su, sv)))
            {
                // Chords that all keep to one side of the path's line, by
                // more than makes a path clear, say nothing of it.
                let part = runs[first];
                let middle = split(flat([
                    0.5 * (part[0][0] + part[0][1]) + su,
                    0.5 * (part[1][0] + part[1][1]) + sv,
                ]));
                let half = [0, 1].map(|i| 0.5 * (part[i][1] - part[i][0]) * self.scale[i]);
                let wide = (half[0] * way[1].abs() + half[1] * way[0].abs()) / whole;
                if middle[1].abs() - wide > CLEAR * reach * (1.0 + 1e-9) {
                    continue;
                }
                // The run's own points, with the one before and the one after
                // for where the piece turns back.
                let end = row.len() - 1;
                let own = first * RUN..=((first + 1) * RUN).min(end);
                let from_here = own.start().saturating_sub(1);
                let to_here = (own.end() + 1).min(end);
                points.clear();
                points.extend(
                    row[from_here..=to_here]
                        .iter()
                        .map(|p| split(flat([p[0] + su, p[1] + sv]))),
                );
                let points = |k: usize| points[k - from_here];
                // A point of the piece itself, near one of its chords' ends.
                let on = |t: f64, near: usize| {
                    let p = self.uv(self.pieces[&piece].point(t), Some(row[near]));
                    split(flat([p[0] + su, p[1] + sv]))
                };
                // Two parameters between which the piece crosses the path.
                let mut spans: Vec<([f64; 2], [[f64; 2]; 2], usize)> = Vec::new();
                // A point that two runs share is read with the later one.
                let last = if *own.end() == end {
                    end
                } else {
                    own.end() - 1
                };
                for k in *own.start()..=last {
                    let [x, h] = points(k);
                    // A path near an end, or near where a piece turns back,
                    // is told by too little.
                    let ends = k == 0 || k == end;
                    let turns = !ends && (points(k - 1)[1] - h) * (points(k + 1)[1] - h) > 0.0;
                    if !(ends || turns) || !(-reach..=whole + reach).contains(&x) {
                        continue;
                    }
                    if !exact || ends || h.abs() > reach {
                        let reach = if exact { LAST } else { reach };
                        doubts.push([x, reach, h.abs() / reach]);
                        continue;
                    }
                    // Where the piece itself turns back, and the two crossings
                    // that no chord has if it goes over the path there.
                    let up = if points(k - 1)[1] < h { 1.0 } else { -1.0 };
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
                    if (there[1] > 0.0) != (h > 0.0) && (points(k - 1)[1] > 0.0) == (h > 0.0) {
                        spans.push(([t[k - 1], top], [points(k - 1), there], k));
                        spans.push(([top, t[k + 1]], [there, points(k + 1)], k));
                    }
                }
                for k in *own.start()..*own.end() {
                    let pair = [points(k), points(k + 1)];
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
                    if exact {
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
                    let at = if exact {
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
            if clear >= CLEAR {
                break;
            }
        }
        best.filter(|b| b.0 >= 1.0).map(|b| b.1)
    }

    /// The side of the boundary that a point off it sees: `Some(None)` where
    /// the face is not on that side, and `None` where no path tells.
    pub fn seen(&self, p: V) -> Option<Option<Side>> {
        self.told(|exact| self.seen_by(p, exact))
    }

    fn seen_by(&self, p: V, exact: bool) -> Option<Option<Side>> {
        let pieces: Vec<usize> = self.rows.keys().copied().collect();
        let own = self.uv(p, None);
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
            |path| path.start(&self.sides),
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
            let clear = path.clear[i + 1..=j].iter().copied().fold(CLEAR, f64::min);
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
        self.visit();
        let flat = |p: Uv| [p[0] * self.scale[0], p[1] * self.scale[1]];
        let q = flat(uv);
        let mut least = f64::INFINITY;
        for pair in self.rows.values().flat_map(|row| row.at.windows(2)) {
            let middle = std::array::from_fn(|i| 0.5 * (pair[0][i] + pair[1][i]));
            let shift = less(self.onto(middle, uv), middle);
            let [a, b] = [pair[0], pair[1]].map(|p| flat([p[0] + shift[0], p[1] + shift[1]]));
            let (way, off) = (less(b, a), less(q, a));
            let long = way[0] * way[0] + way[1] * way[1];
            let s = if long > 0.0 {
                ((off[0] * way[0] + off[1] * way[1]) / long).clamp(0.0, 1.0)
            } else {
                0.0
            };
            least = least.min((off[0] - s * way[0]).hypot(off[1] - s * way[1]));
        }
        least
    }

    /// Points inside the part of the face on the left of some sides, those
    /// with the most room first.
    pub fn interiors(&self, mine: &[Side]) -> Vec<V> {
        self.told(|exact| Some(self.inside(mine, exact)).filter(|found| !found.is_empty()))
            .unwrap_or_default()
    }

    fn inside(&self, mine: &[Side], exact: bool) -> Vec<V> {
        let own: BTreeSet<Side> = mine.iter().copied().collect();
        let limits = self.limits();
        let n = mine.len();
        let mut found: Vec<(f64, Uv)> = Vec::new();
        let mut take = |a: Uv, b: Uv, open: bool| {
            let Path {
                crossings, clear, ..
            } = self.crossings(a, b, exact);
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
            for (pair, clear) in crossings.windows(2).zip(&clear[1..]) {
                if *clear >= 1.0 && own.contains(&pair[0].to) && own.contains(&pair[1].from) {
                    consider(pair[0].at, pair[1].at);
                }
            }
            // Past the last crossing, up to a pole or a border.
            if open
                && let Some(last) = crossings.last()
                && clear[crossings.len()] >= 1.0
                && own.contains(&last.to)
            {
                consider(last.at, whole);
            }
        };
        for k in 0..24 {
            let a = self.spot(mine[pick(k, n, n).0].0, k);
            let b = self.onto(self.spot(mine[pick(k, n, n).1].0, 3 * k + 1), a);
            let more: Uv = std::array::from_fn(|i| 0.05 * (b[i] - a[i]));
            take(less(a, more), [b[0] + more[0], b[1] + more[1]], false);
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
                    take(start, b, self.periods[i].is_none());
                }
            }
        }
        found.sort_by(|a, b| b.0.total_cmp(&a.0));
        // A path that runs beside a piece has a long way on it and no room, so
        // the distance to the boundary decides. It is no more than the way is
        // long, so only those that may be the best are measured.
        const FIRST: usize = 8;
        let mut best: Vec<(f64, Uv)> = Vec::new();
        let mut ready: Vec<(f64, Uv)> = Vec::new();
        let mut rest = found.into_iter().peekable();
        while best.len() < FIRST {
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
