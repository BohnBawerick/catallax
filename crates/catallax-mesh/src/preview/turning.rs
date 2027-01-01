//! Which part of a turning surface a face covers.
//!
//! A chart of a cylinder, ball or ring repeats every turn, and draws a pole as
//! a line. A boundary on it parts the surface in two, and one rule says which
//! part the face is: the one the boundary keeps on its left, seen against the
//! face's normal. The sense flag gives that normal. Where the surface has no
//! such part, because it runs on without end or falls in two pieces, the flag is
//! wrong and the face is the other part. Where it has both, the flag decides,
//! and the whole shell checks it: see [`super::shell`].
//!
//! Everything here is a property of the surface and of the boundary. The chord
//! target has no say in it.
use std::{
    cell::OnceCell,
    collections::{BTreeMap, BTreeSet},
};

use catallax_numbers::{Decider, Refusal};

use super::{
    chart::SAME_MM,
    imported::{Node, SurfaceSamples},
    region::{Limits, POLE_CHORDS, distance, failure, optional, pole_stations},
};
use crate::PreviewOptions;

type P = [f64; 3];
type Uv = [f64; 2];

/// Steps along the axis across a turning one, between which a pole is looked
/// for.
const STATIONS: usize = 8;

/// How close to nothing, against the widest place of a surface, its turning
/// circle shrinks at a pole that a file's rounding has left open.
const ROUNDING: f64 = 1e-5;

/// How far from a pole, against the widest place of its surface, a corner can be and
/// still stand for it, where its edges come from much further away.
const LOOSE: f64 = 1e-3;

/// How many times further from the pole than such a corner its edges come from.
const FROM_AFAR: f64 = 4.0;

/// How far apart edges end that do not meet at such a corner, in shares of how far it is
/// from the pole.
const APART: f64 = 0.05;

/// How far from a pole, against the widest place of its surface, a point's own
/// coordinates no longer say on which side of it the point lies.
const NO_SIDE: f64 = 1e-11;

/// The part of a turn past which a chord may have gone round a pole the other way.
/// A drawn edge bends by a quarter turn between two samples at most, so one that
/// passes a pole goes round it by three quarters at most, or a quarter the short
/// way.
const ASKS_FOR_POLES: f64 = 0.125;

/// What a carrier's chart joins up, found once for a face. Its poles are looked
/// for when a boundary gives cause to: most turning faces have none, and the
/// search reads the surface far from the face.
#[derive(Clone)]
pub(super) struct Closure {
    pub periods: [Option<f64>; 2],
    limits: Limits,
    /// What the body records for the face's edges and vertices, in millimetres.
    tolerance: f64,
    /// A place of the face.
    near: Uv,
    /// The stretches of the boundary that come back to where they began, each by that
    /// place and how far it gets from it.
    rims: Vec<(P, f64)>,
    /// The two ends of each edge that goes from one corner to another.
    sides: Vec<[P; 2]>,
    poles: [OnceCell<Poles>; 2],
    closed: OnceCell<bool>,
}

/// A carrier with what its chart joins up.
#[derive(Clone, Copy)]
pub(super) struct Turning<'a, C> {
    pub carrier: &'a C,
    pub closure: &'a Closure,
}

/// A place across a turning axis where its circle has no length.
#[derive(Clone, Copy)]
struct Pole {
    at: f64,
    point: P,
    /// How far the circle there strays from that point.
    spread: f64,
}

/// The poles of a turning axis, and the width of its widest circle.
#[derive(Clone, Default)]
struct Poles {
    at: Vec<Pole>,
    /// Ends of the surface that a file's rounding has left open by more than a pole's
    /// own rounding: a line turned about an axis that it ends a little beside. Each is
    /// a pole for a boundary that comes there and has no edge round it.
    open: Vec<Pole>,
    widest: f64,
}
impl Poles {
    /// How far from a pole a point of a boundary can be and still be the pole. A
    /// corner is, where its edges end no nearer to it than that: each then comes
    /// from its own side. Every other point has a side of its own, as far as its
    /// digits say.
    fn meant(&self, pole: &Pole, slack: f64) -> f64 {
        let digits = (self.widest * NO_SIDE).max(pole.spread * 2.0);
        slack.min(self.widest * LOOSE).max(digits)
    }

    /// Whether a corner that lies `away` from a pole stands for it.
    ///
    /// An edge that ends at a pole goes on through it, so a corner that a file has moved
    /// along the edge lies on it still, past the pole or short of it. Two such edges cross
    /// at the pole, and the boundary has no left side between there and the corner. The
    /// corner is then off the other edge by about as much as it is off the pole. Where all
    /// its edges meet it, it is where it is, however near the pole that may be.
    ///
    /// They also come from far away: seen from there, the corner and the pole are one
    /// place. The edge of a small hole round the pole comes from no further than its
    /// corner, and a rim that passes beside the pole has a short edge from there to it.
    fn stands(&self, pole: &Pole, away: f64, corner: Corner) -> bool {
        let reach = away.max(pole.spread);
        reach <= self.widest * LOOSE
            && corner.long >= reach * FROM_AFAR
            && (corner.apart >= away * APART || away <= pole.spread * 2.0)
    }

    fn all(&self) -> impl Iterator<Item = &Pole> {
        self.at.iter().chain(&self.open)
    }
}

/// A corner of a body, as its edges have it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Corner {
    /// How far the edges that meet there can end from it.
    pub slack: f64,
    /// How far from it that one of them goes which goes least far.
    pub long: f64,
    /// How far it is off the edges that meet there, straight ones too.
    pub apart: f64,
}

/// The corners of a body by their mesh points.
pub(super) type Corners = BTreeMap<usize, Corner>;

/// Notes how far an edge goes from its two ends, and how far off them it can end.
pub(super) fn note_edge(corners: &mut Corners, row: &[usize], positions: &[P], slack: f64) {
    let (Some(first), Some(last)) = (row.first(), row.last()) else {
        return;
    };
    for end in [*first, *last] {
        let far = row
            .iter()
            .map(|at| distance(positions[*at], positions[end]))
            .fold(0.0, f64::max);
        let corner = corners.entry(end).or_insert(Corner {
            slack,
            long: far,
            apart: slack,
        });
        corner.slack = corner.slack.max(slack);
        corner.apart = corner.apart.max(slack);
        corner.long = corner.long.min(far);
    }
}

/// One chord of a boundary, with the piece of its edge that it stands for.
pub(super) struct Chord {
    pub uv: [Uv; 2],
    pub points: [P; 2],
    /// Each end that is a corner.
    pub corners: [Option<Corner>; 2],
    /// The edge's own parameters at the ends.
    pub range: [f64; 2],
}

/// The points of an edge in the order that a loop comes to them.
pub(super) fn travelled(points: impl Iterator<Item = P>, forward: bool) -> Vec<P> {
    let mut points: Vec<P> = points.collect();
    if !forward {
        points.reverse();
    }
    points
}

/// Turns of a chart counted along a rim and across it.
///
/// A rim runs round its surface in some whole number of turns along each axis.
/// Counted in `s` along such a rim and in `t` across it, every band looks alike:
/// its rims run one turn along `s`, and with the face on the left of a boundary
/// the one that runs forward has the face above it.
#[derive(Clone, Copy, Debug)]
pub(super) struct Frame {
    along: [i64; 2],
    across: [i64; 2],
    scale: Uv,
    /// Whether the surface turns across the rims as well.
    pub ring: bool,
}

impl Frame {
    /// The frame whose rims run the given turns along the two axes.
    pub(super) fn along(turns: [i64; 2], periods: [Option<f64>; 2]) -> Option<Self> {
        let [a, b] = turns;
        // a * z1 - b * z0 = 1, by Euclid.
        let (mut r, mut x, mut y) = ([a, b], [1, 0], [0, 1]);
        while r[1] != 0 {
            let q = r[0].div_euclid(r[1]);
            r = [r[1], r[0] - q * r[1]];
            x = [x[1], x[0] - q * x[1]];
            y = [y[1], y[0] - q * y[1]];
        }
        if r[0].abs() != 1 || (0..2).any(|i| turns[i] != 0 && periods[i].is_none()) {
            return None;
        }
        Some(Self {
            along: turns,
            across: [-y[0] * r[0], x[0] * r[0]],
            scale: periods.map(|period| period.unwrap_or(1.0)),
            ring: periods[0].is_some() && periods[1].is_some(),
        })
    }
    pub(super) fn to(&self, uv: Uv) -> Uv {
        let [x, y] = [uv[0] / self.scale[0], uv[1] / self.scale[1]];
        let ([a, b], [c, d]) = (self.along.map(count), self.across.map(count));
        [d * x - c * y, a * y - b * x]
    }
    pub(super) fn back(&self, [s, t]: Uv) -> Uv {
        std::array::from_fn(|i| {
            (count(self.along[i]) * s + count(self.across[i]) * t) * self.scale[i]
        })
    }
    /// How far whole turns along and across move a place of the chart.
    pub(super) fn shift(&self, [s, t]: [i64; 2]) -> Uv {
        std::array::from_fn(|i| count(self.along[i] * s + self.across[i] * t) * self.scale[i])
    }
    /// The axis its rims turn along, where they turn along only one.
    fn axis(&self) -> Option<usize> {
        (0..2).find(|&i| self.along[1 - i] == 0)
    }
}

#[expect(clippy::cast_precision_loss)]
fn count(turns: i64) -> f64 {
    turns as f64
}

/// One end of a band.
#[derive(Clone, Copy, Debug)]
pub(super) enum Rim {
    /// A boundary of the face, by its number.
    Boundary(usize),
    /// A pole of the surface, by its place across the rims, and its point.
    Pole(f64, P),
}

/// How a face lies on its surface.
#[derive(Clone, Copy, Debug)]
pub(super) enum Part {
    /// Inside one boundary, less the others.
    Inside,
    /// Between two rims, less the other boundaries.
    Band { frame: Frame, low: Rim, high: Rim },
    /// All of a ring but the insides of its boundaries.
    Ring,
}

/// A face's boundaries, each from a node back to the same one, and the part of
/// the surface they leave.
pub(super) struct Reading {
    pub boundaries: Vec<Vec<Node>>,
    pub part: Part,
}

impl Closure {
    /// `near` is a place of the face.
    pub(super) fn of(
        (periods, limits): ([Option<f64>; 2], Limits),
        tolerance: f64,
        near: Uv,
    ) -> Self {
        Self {
            periods,
            limits,
            tolerance,
            near,
            rims: Vec::new(),
            sides: Vec::new(),
            poles: Default::default(),
            closed: OnceCell::new(),
        }
    }
    /// The same for a face with these loops: each edge as it is travelled, by its place
    /// in the body and the points it is drawn through.
    ///
    /// A stretch of a loop that comes back to where it began goes round something, be it
    /// one edge or many. One that goes out along an edge and back does not.
    pub(super) fn with_loops(mut self, loops: impl Iterator<Item = Vec<(usize, Vec<P>)>>) -> Self {
        let key = |point: &P| point.map(|x| (x + 0.0).to_bits());
        for own in loops {
            // Where each corner was last come to, by the edge that leaves it there.
            let mut left = BTreeMap::new();
            // Twice round, for a stretch over the place where the loop is cut.
            for at in 0..2 * own.len() {
                let (_, points) = &own[at % own.len()];
                let [Some(first), Some(last)] = [points.first(), points.last()] else {
                    continue;
                };
                if at < own.len() && key(first) != key(last) {
                    self.sides.push([*first, *last]);
                }
                left.insert(key(first), at);
                let Some(from) = left.get(&key(last)).copied() else {
                    continue;
                };
                let run = (from..=at).map(|at| &own[at % own.len()]);
                let edges: BTreeSet<usize> = run.clone().map(|(edge, _)| *edge).collect();
                if edges.len() == at - from + 1 {
                    let away = run.flat_map(|(_, points)| points);
                    let away = away.map(|point| distance(*point, *last));
                    self.rims.push((*last, away.fold(0.0, f64::max)));
                }
            }
        }
        self
    }
    /// Whether the boundary of the face goes round a circle this narrow. The circle is
    /// then as wide as the boundary is there, and no pole that rounding has left open. A
    /// boundary no wider than the body allows for says nothing.
    fn goes_round(&self, pole: &Pole) -> bool {
        self.rims.iter().any(|(at, width)| {
            *width > self.tolerance * 2.0
                && pole.spread >= width * 0.5
                && distance(*at, pole.point) <= width + pole.spread
        })
    }
    /// Whether the face has an edge along a side this narrow of a patch that does not turn.
    /// The two ends of the edge are two corners, however near, so the side is no pole.
    fn has_side(&self, pole: &Pole) -> bool {
        self.sides.iter().any(|ends| {
            let [from, to] = ends.map(|end| distance(end, pole.point));
            from.max(to) <= pole.spread * 1.5 && distance(ends[0], ends[1]) >= pole.spread * 0.5
        })
    }
    /// How near to nothing a circle comes at a pole, by the widest one.
    fn reach(&self, widest: f64) -> f64 {
        self.tolerance.min(widest * 1e-3).max(widest * ROUNDING)
    }
}

impl<C: SurfaceSamples> Turning<'_, C> {
    /// From one side of a turning circle to the other.
    fn across(
        &self,
        (axis, period): (usize, f64),
        mut uv: Uv,
        dec: &mut Decider,
    ) -> Result<Option<[P; 2]>, Refusal> {
        let from = optional(self.carrier.position(uv, dec))?;
        uv[axis] += period * 0.5;
        let to = optional(self.carrier.position(uv, dec))?;
        Ok(from.zip(to).map(|(from, to)| [from, to]))
    }

    /// How wide the turning circle through a place is, on two of its meridians.
    fn width(&self, axis: usize, uv: Uv, dec: &mut Decider) -> Result<f64, Refusal> {
        let Some(period) = self.closure.periods[axis] else {
            return Ok(f64::INFINITY);
        };
        let ends = self.across((axis, period), uv, dec)?;
        Ok(ends.map_or(f64::INFINITY, |[a, b]| distance(a, b)))
    }

    /// Places along the line across a patch that does not turn.
    fn row(
        &self,
        (axis, [low, high]): (usize, [f64; 2]),
        at: f64,
        dec: &mut Decider,
    ) -> Result<Option<Vec<P>>, Refusal> {
        const PLACES: u32 = 2;
        (0..=PLACES)
            .map(|i| {
                let mut uv = [at; 2];
                uv[axis] = low + (high - low) * f64::from(i) / f64::from(PLACES);
                optional(self.carrier.position(uv, dec))
            })
            .collect()
    }

    /// How far one axis runs before it is back where it was, or to its end.
    fn span(&self, axis: usize) -> Option<f64> {
        let across = self.closure.limits[axis].map(|[low, high]| high - low);
        self.closure.periods[axis].or(across)
    }

    /// A place along an axis, held to the ends of a patch that does not turn.
    fn within(&self, axis: usize, at: f64) -> f64 {
        let ends = self.closure.limits[axis].filter(|_| self.closure.periods[axis].is_none());
        ends.map_or(at, |[low, high]| at.clamp(low, high))
    }

    /// The poles of one axis.
    fn poles(&self, axis: usize, dec: &mut Decider) -> Result<&Poles, Refusal> {
        let cell = &self.closure.poles[axis];
        if let Some(poles) = cell.get() {
            return Ok(poles);
        }
        let mut poles = match self.closure.periods[axis] {
            Some(period) => self.find_poles((axis, period), self.closure.near, dec)?,
            None => self.collapsed(axis, dec)?,
        };
        poles.at.retain(|pole| !self.closure.goes_round(pole));
        poles.open.retain(|pole| !self.closure.goes_round(pole));
        Ok(cell.get_or_init(|| poles))
    }

    /// The sides of a patch that does not turn which are one point, as the point of a
    /// quarter of a cone is. A patch has them at its ends.
    fn collapsed(&self, axis: usize, dec: &mut Decider) -> Result<Poles, Refusal> {
        let [Some(along), Some([low, high])] = [axis, 1 - axis].map(|i| self.closure.limits[i])
        else {
            return Ok(Poles::default());
        };
        if self.closure.periods[1 - axis].is_some() {
            return Ok(Poles::default());
        }
        // Most patches have none, which their corners show.
        let mut corners = [[[0.0; 3]; 2]; 2];
        for (side, at) in corners.iter_mut().zip([low, high]) {
            for (corner, end) in side.iter_mut().zip(along) {
                let mut uv = [at; 2];
                uv[axis] = end;
                let Some(point) = optional(self.carrier.position(uv, dec))? else {
                    return Ok(Poles::default());
                };
                *corner = point;
            }
        }
        let sides = corners.map(|[from, to]| distance(from, to));
        let across = distance(corners[0][0], corners[1][0]);
        let wide = sides[0].max(sides[1]).max(across);
        if sides[0].min(sides[1]) > self.closure.reach(wide) {
            return Ok(Poles::default());
        }
        let mut found = Vec::new();
        let mut widest = 0.0f64;
        for at in [low, (low + high) * 0.5, high] {
            let Some(row) = self.row((axis, along), at, dec)? else {
                return Ok(Poles::default());
            };
            let spread = row.iter().map(|point| distance(*point, row[0]));
            let spread = spread.fold(0.0, f64::max);
            widest = widest.max(spread);
            found.push(Pole {
                at,
                point: row[0],
                spread,
            });
        }
        found.retain(|pole| !self.closure.has_side(pole));
        let reach = self.closure.reach(widest);
        let (at, mut open): (Vec<Pole>, Vec<Pole>) =
            found.into_iter().partition(|pole| pole.spread <= reach);
        open.retain(|pole| pole.spread <= widest * LOOSE);
        Ok(Poles { at, open, widest })
    }

    /// Finds where the circle along one turning axis has no length.
    ///
    /// The diameter from one meridian to the opposite one keeps its direction
    /// along a surface of revolution and changes sign at a pole, so poles are its
    /// zeros. Between stations they are found by halving. Where the diameter
    /// comes near nothing and turns back, the place it comes nearest is tried:
    /// a ring a little wider than its tube has two poles close together there.
    fn find_poles(
        &self,
        (axis, period): (usize, f64),
        near: Uv,
        dec: &mut Decider,
    ) -> Result<Poles, Refusal> {
        let other = 1 - axis;
        let turns = self.closure.periods[other];
        let place = |at: f64| {
            let mut uv = near;
            uv[other] = at;
            uv
        };
        let wide = |at: f64, dec: &mut Decider| self.across((axis, period), place(at), dec);
        let range = match (self.closure.limits[other], turns) {
            (Some([low, _]), Some(turn)) => Some([low, low + turn]),
            (Some(range), None) => Some(range),
            (None, Some(turn)) => Some([near[other], near[other] + turn]),
            (None, None) => None,
        };
        let mut found = Vec::new();
        let widest;
        if let Some([low, high]) = range {
            let step = (high - low) / STATIONS as f64;
            let mut rows = Vec::with_capacity(STATIONS + 1);
            for station in 0..=STATIONS {
                let at = if station == STATIONS {
                    high
                } else {
                    low + step * station as f64
                };
                let Some(ends) = wide(at, dec)? else {
                    return Ok(Poles::default());
                };
                rows.push((at, ends));
            }
            let widths = rows.iter().map(|(_, [a, b])| distance(*a, *b));
            let (most, width) = widths
                .enumerate()
                .max_by(|a, b| a.1.total_cmp(&b.1))
                .unwrap_or((0, 0.0));
            widest = width;
            let direction: P = std::array::from_fn(|i| rows[most].1[1][i] - rows[most].1[0][i]);
            let signed = |[a, b]: [P; 2]| -> f64 {
                (0..3).map(|i| (b[i] - a[i]) * direction[i]).sum::<f64>() / widest
            };
            let read = |at: f64, dec: &mut Decider| -> Result<f64, Refusal> {
                Ok(wide(at, dec)?.map_or(f64::NAN, signed))
            };
            let values: Vec<f64> = rows.iter().map(|(_, ends)| signed(*ends)).collect();
            let zero = widest * ROUNDING;
            if turns.is_none() {
                found.extend([low, high]);
            }
            let halve = |mut a: (f64, f64), mut b: (f64, f64), dec: &mut Decider| {
                for _ in 0..60 {
                    let middle = (a.0 + b.0) * 0.5;
                    let value = read(middle, dec)?;
                    if (value < 0.0) == (a.1 < 0.0) {
                        a = (middle, value);
                    } else {
                        b = (middle, value);
                    }
                }
                Ok::<f64, Refusal>((a.0 + b.0) * 0.5)
            };
            for i in 0..STATIONS {
                let [a, b] = [i, i + 1].map(|i| (rows[i].0, values[i]));
                if a.1 * b.1 < 0.0 && a.1.abs() > zero && b.1.abs() > zero {
                    found.push(halve(a, b, dec)?);
                }
                // A place nearer to nothing than those on both sides of it.
                let before = match (i, turns) {
                    (0, None) => continue,
                    (0, Some(_)) => (a.0 - step, values[STATIONS - 1]),
                    _ => (rows[i - 1].0, values[i - 1]),
                };
                let flat = a.1.abs() <= zero;
                if flat && before.1 * b.1 < 0.0 {
                    found.push(halve(before, b, dec)?);
                    continue;
                }
                let sign = if flat { before.1 + b.1 } else { a.1 }.signum();
                let dips = [before.1, b.1].iter().all(|v| v * sign >= a.1.abs());
                if !dips && !flat || a.1.abs() > widest * 0.25 {
                    continue;
                }
                // Where the slope changes sign: the values are all alike beside
                // the least one, and tell its place to half their digits.
                let (mut lo, mut hi) = (before.0, b.0);
                let beside = step * 1e-5;
                for _ in 0..60 {
                    let middle = (lo + hi) * 0.5;
                    let [down, up] = [middle - beside, middle + beside];
                    if read(up, dec)? * sign >= read(down, dec)? * sign {
                        hi = middle;
                    } else {
                        lo = middle;
                    }
                }
                let least = (lo + hi) * 0.5;
                let value = read(least, dec)?;
                if value * sign < -zero {
                    found.push(halve(before, (least, value), dec)?);
                    found.push(halve((least, value), b, dec)?);
                } else {
                    found.push(least);
                }
            }
        } else {
            // A chart without end, as a cone's is: the zero of a straight line,
            // or by secants where the outline is curved.
            let start = near[other];
            let step = start.abs().max(1.0);
            let (Some(a), Some(b)) = (wide(start, dec)?, wide(start + step, dec)?) else {
                return Ok(Poles::default());
            };
            let [first, second] =
                [a, b].map(|[a, b]| -> P { std::array::from_fn(|i| b[i] - a[i]) });
            widest = distance(a[0], a[1]).max(distance(b[0], b[1]));
            let i = (0..3)
                .max_by(|&i, &j| {
                    let change = |i: usize| (second[i] - first[i]).abs();
                    change(i).total_cmp(&change(j))
                })
                .unwrap_or(0);
            let (mut a, mut b) = ((start, first[i]), (start + step, second[i]));
            for _ in 0..64 {
                let next = b.0 - b.1 * (b.0 - a.0) / (b.1 - a.1);
                if !next.is_finite() || next.to_bits() == b.0.to_bits() {
                    break;
                }
                let Some(ends) = wide(next, dec)? else { break };
                (a, b) = (b, (next, ends[1][i] - ends[0][i]));
            }
            if b.0.is_finite() {
                found.push(b.0);
            }
        }
        // A pole is one point whichever meridian it is reached on, and next to
        // nothing beside the rest of its surface: a thin tube has none.
        let reach = self.closure.reach(widest);
        let apart = range.map_or(0.0, |[low, high]| (high - low) / STATIONS as f64);
        let mut poles: Vec<Pole> = Vec::new();
        let mut open: Vec<Pole> = Vec::new();
        for at in found {
            let mut uv = place(at);
            let Some([point, opposite]) = self.across((axis, period), uv, dec)? else {
                continue;
            };
            uv[axis] += period * 0.25;
            let beside = self.across((axis, period), uv, dec)?;
            let Some([a, b]) = beside else { continue };
            let spread = [a, b, opposite]
                .into_iter()
                .fold(0.0, |most: f64, other| most.max(distance(other, point)));
            if spread <= reach
                && poles
                    .iter()
                    .all(|pole| distance(pole.point, point) > reach || (at - pole.at).abs() > apart)
            {
                poles.push(Pole { at, point, spread });
            } else if spread > reach
                && spread <= widest * LOOSE
                && turns.is_none()
                && range.is_some_and(|[low, high]| at <= low || at >= high)
            {
                open.push(Pole { at, point, spread });
            }
        }
        poles.sort_unstable_by(|a, b| a.at.total_cmp(&b.at));
        Ok(Poles {
            at: poles,
            open,
            widest,
        })
    }

    /// Which pole of one turning axis a boundary's point is, if any, and how far from
    /// there it is where only the length of its edges tells: see [`Poles::stands`].
    ///
    /// The circle through it is then next to nothing against the one through the
    /// middle of the boundary's reach, which is looked at first: the boundary's own
    /// points can all lie by poles.
    fn pole_at(
        &self,
        axis: usize,
        [uv, middle]: [Uv; 2],
        (slack, corner): (f64, Option<Corner>),
        dec: &mut Decider,
    ) -> Result<Option<(usize, f64)>, Refusal> {
        if self.span(axis).is_none() {
            return Ok(None);
        }
        let mut other = uv;
        other[1 - axis] = middle[1 - axis];
        if self.width(axis, uv, dec)? > self.width(axis, other, dec)? * 0.1 {
            return Ok(None);
        }
        let poles = self.poles(axis, dec)?;
        if poles.all().next().is_none() {
            return Ok(None);
        }
        let point = self.carrier.position(uv, dec)?;
        let away = |pole: &Pole| distance(pole.point, point);
        let meant = |pole: &Pole| away(pole) <= poles.meant(pole, slack);
        if let Some(found) = poles.at.iter().position(meant) {
            return Ok(Some((found, 0.0)));
        }
        let Some(corner) = corner else {
            return Ok(None);
        };
        let mut all = poles.all().enumerate();
        Ok(all.find_map(|(i, pole)| {
            let away = away(pole);
            poles.stands(pole, away, corner).then_some((i, away))
        }))
    }

    /// Whether an end of a chord is a pole, given its other end or the middle of the
    /// boundary, and of which axis. It can be a `corner` of the face.
    pub(super) fn at_pole(
        &self,
        ends: [Uv; 2],
        corner: Option<Corner>,
        dec: &mut Decider,
    ) -> Result<Option<usize>, Refusal> {
        for axis in 0..2 {
            let known = (self.closure.tolerance, corner);
            if self.pole_at(axis, ends, known, dec)?.is_some() {
                return Ok(Some(axis));
            }
        }
        Ok(None)
    }

    /// Whether a boundary begins at a pole.
    fn begins_at_pole(
        &self,
        ring: &[Node],
        corners: &Corners,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let ends = [ring[0].uv, middle_of(ring)];
        let corner = corners.get(&ring[0].mesh).copied();
        Ok(self.at_pole(ends, corner, dec)?.is_some())
    }

    /// Looks for the poles of a face whose boundary, at stations in order, turns so
    /// far between two of them that it may pass one.
    pub(super) fn look_past(
        &self,
        mut stations: impl Iterator<Item = Uv>,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let Some(mut last) = stations.next() else {
            return Ok(());
        };
        let mut far = [false; 2];
        for next in stations {
            for (axis, period) in self.closure.periods.iter().enumerate() {
                if let Some(period) = period {
                    let turn = (next[axis] - last[axis]) / period;
                    far[axis] |= (turn - turn.round()).abs() > ASKS_FOR_POLES;
                }
            }
            last = next;
        }
        for axis in (0..2).filter(|axis| far[*axis]) {
            self.poles(axis, dec)?;
        }
        Ok(())
    }

    /// Looks for the poles that a placed boundary shows it went to: it comes back to
    /// its start at another place. Whether it found one that was not known, so that
    /// the boundary has to be placed again.
    pub(super) fn look_back(
        &self,
        boundaries: &[Vec<Node>],
        corners: &Corners,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if self.known_pole() {
            return Ok(false);
        }
        for ring in boundaries {
            if !self.comes_back(ring, corners, dec)? {
                self.look(dec)?;
                return Ok(self.known_pole());
            }
        }
        Ok(false)
    }

    /// Looks for the poles of both axes.
    pub(super) fn look(&self, dec: &mut Decider) -> Result<(), Refusal> {
        self.poles(0, dec)?;
        self.poles(1, dec)?;
        Ok(())
    }

    /// Whether a pole of the surface has been found, by whoever asked.
    pub(super) fn known_pole(&self) -> bool {
        let known = self.closure.poles.iter().filter_map(OnceCell::get);
        known.into_iter().any(|poles| !poles.at.is_empty())
    }

    /// Whether the turning circle through a place is so narrow that a search, which
    /// is right to a ten-millionth of a millimetre, does not tell the way round it.
    pub(super) fn narrow(&self, uv: Uv, dec: &mut Decider) -> Result<bool, Refusal> {
        const NARROW_MM: f64 = 1e-2;
        Ok(self.width(0, uv, dec)?.min(self.width(1, uv, dec)?) <= NARROW_MM)
    }

    /// The place of a point beside a pole, and how far off it is.
    ///
    /// Beside a pole the parameters are polar: one is the way out from it and the
    /// other the way round. A search that goes by steps along both has to start on
    /// the right side of the pole, and stops while the way round is still open: a
    /// micrometre off is any side at all, a micrometre from the pole. So the way
    /// out is found from the point's distance, then the way round by a look all
    /// round at that distance, and steps from there keep every digit the point has.
    /// `None` for a point that lies away from every pole. One that is a pole gets
    /// its place, with any way round.
    ///
    /// Where a surface runs on past its pole over the same ground, as a line turned
    /// about an axis it crosses does, the point has a place on either side. A
    /// boundary keeps to the side it came along, so that it runs on in the chart
    /// as it does in space: `nodes` is what there is of it, and `near` a place
    /// to begin from.
    pub(super) fn beside_pole(
        &self,
        point: P,
        (nodes, near): (&[Node], Uv),
        dec: &mut Decider,
    ) -> Result<Option<(Uv, f64)>, Refusal> {
        // Past this part of the widest circle a search's own accuracy will do.
        const BESIDE: f64 = 0.02;
        const AROUND: u32 = 16;
        let last = nodes.last().map_or(near, |node| node.uv);
        let mut best: Option<(Uv, f64)> = None;
        for axis in 0..2 {
            let Some(span) = self.span(axis) else {
                continue;
            };
            let across = 1 - axis;
            let ends = self.closure.limits[axis].filter(|_| self.closure.periods[axis].is_none());
            let first = ends.map_or(last[axis], |[low, _]| low);
            let poles = self.poles(axis, dec)?;
            for pole in &poles.at {
                let away = distance(point, pole.point);
                if away > poles.widest * BESIDE {
                    continue;
                }
                if away <= poles.meant(pole, 0.0) {
                    let mut uv = last;
                    uv[across] = pole.at;
                    return Ok(Some((uv, away)));
                }
                let limits =
                    self.closure.limits[across].filter(|_| self.closure.periods[across].is_none());
                // From the pole itself the boundary goes on along the side it had.
                let past = nodes.iter().rev().map(|node| node.uv).chain([near]);
                let mut past = past.map(|uv| self.past((pole.at, uv), across));
                let own = past.find(|past| past.abs() > 0.0).map_or(1.0, f64::signum);
                let digits = poles.widest * NO_SIDE;
                for side in [own, -own] {
                    if best.is_some_and(|(_, off)| off <= digits) {
                        break;
                    }
                    // Half a turn on, a surface that turns both ways comes back.
                    let turn = self.closure.periods[across];
                    let endless = turn.map_or(f64::INFINITY, |turn| turn * 0.5);
                    let room = limits.map_or(endless, |[low, high]| {
                        (if side > 0.0 { high } else { low } - pole.at) * side
                    });
                    if room <= 0.0 {
                        continue;
                    }
                    dec.charge_work(1)?;
                    let place = |round: f64, out: f64| {
                        let mut uv = last;
                        (uv[axis], uv[across]) = (round, pole.at + side * out);
                        uv
                    };
                    let reached = |out: f64, dec: &mut Decider| {
                        let there = optional(self.carrier.position(place(last[axis], out), dec))?;
                        Ok::<_, Refusal>(there.is_none_or(|at| distance(at, pole.point) >= away))
                    };
                    let whole = if room.is_finite() { room } else { 1.0 };
                    let (mut low, mut high) = (0.0, whole);
                    while !reached(high, dec)? && high < room && high < whole * 1e6 {
                        (low, high) = (high, (high * 2.0).min(room));
                    }
                    for _ in 0..60 {
                        let middle = (low + high) * 0.5;
                        if reached(middle, dec)? {
                            high = middle;
                        } else {
                            low = middle;
                        }
                    }
                    let mut start: Option<(Uv, f64)> = None;
                    for i in 0..=AROUND {
                        let round = first + span * f64::from(i) / f64::from(AROUND);
                        let uv = place(round, high);
                        if let Some(at) = optional(self.carrier.position(uv, dec))? {
                            let off = distance(at, point);
                            if start.is_none_or(|(_, least)| off < least) {
                                start = Some((uv, off));
                            }
                        }
                    }
                    let Some(start) = start else { continue };
                    let found = self.stepped(point, start, (axis, pole.at, room * side), dec)?;
                    if best.is_none_or(|(_, least)| found.1 < least - digits) {
                        best = Some(found);
                    }
                }
            }
        }
        Ok(best)
    }

    /// The place of a point on the side of a pole that its boundary has kept to so
    /// far, where the surface has the point on both. See [`Self::beside_pole`].
    pub(super) fn same_side(
        &self,
        uv: Uv,
        nodes: &[Node],
        dec: &mut Decider,
    ) -> Result<Uv, Refusal> {
        for axis in 0..2 {
            let across = 1 - axis;
            let known = self.closure.poles[axis].get();
            let Some((poles, period)) = known.zip(self.closure.periods[axis]) else {
                continue;
            };
            let Some(pole) = poles.at.first() else {
                continue;
            };
            let side = |uv: Uv| self.past((pole.at, uv), across);
            let mut kept = nodes.iter().rev().map(|node| side(node.uv));
            let kept = kept.find(|side| side.abs() > 0.0).unwrap_or(0.0);
            if kept * side(uv) >= 0.0 {
                continue;
            }
            let mut twin = uv;
            twin[axis] += period * 0.5;
            twin[across] = pole.at - side(uv);
            let here = self.carrier.position(uv, dec)?;
            let there = optional(self.carrier.position(twin, dec))?;
            if there.is_some_and(|there| distance(here, there) <= poles.widest * NO_SIDE) {
                return Ok(twin);
            }
        }
        Ok(uv)
    }

    /// How far past a place across the turns a point lies, by the shorter way where
    /// the surface turns across them too. Nothing where it is that place, to its
    /// digits.
    fn past(&self, (from, uv): (f64, Uv), across: usize) -> f64 {
        let past = uv[across] - from;
        let past = self.closure.periods[across].map_or(past, |turn| {
            (past + turn * 0.5).rem_euclid(turn) - turn * 0.5
        });
        if past.abs() > 1e-12 * (1.0 + from.abs()) {
            past
        } else {
            0.0
        }
    }

    /// Goes from a start to the nearest place of a point beside the pole of an
    /// axis, for as long as a step comes nearer. The steps along the two parameters
    /// are measured by the distance from the pole, so neither vanishes there.
    fn stepped(
        &self,
        point: P,
        (mut uv, mut off): (Uv, f64),
        (axis, pole, room): (usize, f64, f64),
        dec: &mut Decider,
    ) -> Result<(Uv, f64), Refusal> {
        let across = 1 - axis;
        let span = self.span(axis).unwrap_or(1.0);
        let held = |out: f64| {
            if room > 0.0 {
                out.clamp(0.0, room)
            } else {
                out.clamp(room, 0.0)
            }
        };
        for _ in 0..32 {
            let mut widths = [0.0; 2];
            widths[axis] = span * 1e-4;
            widths[across] = (uv[across] - pole) * 1e-4;
            let mut slopes = [[0.0; 3]; 2];
            for (slope, i) in slopes.iter_mut().zip(0..2) {
                let mut ends = [uv; 2];
                ends[0][i] -= widths[i];
                ends[1][i] += widths[i];
                if i == across {
                    ends[1][i] = pole + held(ends[1][i] - pole);
                } else {
                    ends = ends.map(|mut uv| {
                        uv[i] = self.within(i, uv[i]);
                        uv
                    });
                }
                let width = ends[1][i] - ends[0][i];
                let [Some(a), Some(b)] = [
                    optional(self.carrier.position(ends[0], dec))?,
                    optional(self.carrier.position(ends[1], dec))?,
                ] else {
                    return Ok((uv, off));
                };
                *slope = std::array::from_fn(|k| (b[k] - a[k]) / width);
            }
            let here = self.carrier.position(uv, dec)?;
            let miss: P = std::array::from_fn(|k| point[k] - here[k]);
            let dot = |a: P, b: P| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let [u, v] = slopes;
            let (a, b, d) = (dot(u, u), dot(u, v), dot(v, v));
            let whole = a * d - b * b;
            let step = [
                (d * dot(u, miss) - b * dot(v, miss)) / whole,
                (a * dot(v, miss) - b * dot(u, miss)) / whole,
            ];
            if !step.iter().all(|step| step.is_finite()) {
                break;
            }
            let mut nearer = false;
            for halving in 0..8 {
                let part = 0.5f64.powi(halving);
                let mut next = [uv[0] + step[0] * part, uv[1] + step[1] * part];
                next[across] = pole + held(next[across] - pole);
                next[axis] = self.within(axis, next[axis]);
                let there = optional(self.carrier.position(next, dec))?;
                if let Some(there) = there.map(|at| distance(at, point))
                    && there < off
                {
                    (uv, off) = (next, there);
                    nearer = true;
                    break;
                }
            }
            if !nearer {
                break;
            }
        }
        Ok((uv, off))
    }

    /// Where an edge needs points of its own for a chord of it to go round a pole
    /// the way the edge does.
    ///
    /// The nodes of a boundary are joined the short way round. That is the edge's
    /// own way while the piece between them is shorter than its distance from the
    /// pole: a ball round the piece then leaves the pole outside, and is seen from
    /// there under less than half a turn. An edge that passes close by a pole can
    /// go round it by more than half a turn between two samples. It then gets its
    /// point nearest the pole, and from there others as far apart as the pole is
    /// away, which are few: each step nearly doubles the distance. One that goes
    /// through the pole has a side of it before and one after, and needs that
    /// point alone.
    pub(super) fn round_poles(
        &self,
        chord: &Chord,
        curve: &mut dyn FnMut(f64, &mut Decider) -> Result<P, Refusal>,
        dec: &mut Decider,
    ) -> Result<Vec<f64>, Refusal> {
        // How much further than its length a piece may be from the pole.
        const CLEAR: f64 = 1.05;
        // Each step nearly doubles the distance, so this is far more than the way
        // out takes. An edge that turns back to the pole would take ever shorter
        // ones: it crosses itself there, and its face is left out for that.
        const STEPS: u32 = 256;
        let mut places = Vec::new();
        for axis in 0..2 {
            let turns = self.span(axis).is_some_and(|span| {
                (chord.uv[1][axis] - chord.uv[0][axis]).abs() > span * ASKS_FOR_POLES
            });
            if !turns {
                continue;
            }
            let poles = self.poles(axis, dec)?;
            for pole in &poles.at {
                let [first, last] = chord.points;
                let away = chord.points.map(|point| distance(point, pole.point));
                let ends_there = |end: usize| {
                    let corner = chord.corners[end];
                    let slack = corner.map_or(0.0, |corner| corner.slack);
                    away[end] <= poles.meant(pole, slack)
                        || corner.is_some_and(|own| poles.stands(pole, away[end], own))
                };
                if (0..2).any(ends_there) || away[0].max(away[1]) > distance(first, last) * CLEAR {
                    continue;
                }
                let nearest = nearest(pole.point, chord.range, curve, dec)?;
                let mut from = (nearest, curve(nearest, dec)?);
                let least = distance(from.1, pole.point);
                // An end about as near the pole stands for that point. Another
                // beside it would be the same place twice, but for its digits.
                let mut end = None;
                for at in chord.range {
                    let point = curve(at, dec)?;
                    if distance(point, from.1) <= least * 0.5 {
                        end = Some((at, point));
                    }
                }
                match end {
                    Some(end) => from = end,
                    None => places.push(nearest),
                }
                if least <= poles.meant(pole, 0.0) {
                    continue;
                }
                for end in chord.range {
                    let (mut at, mut point) = from;
                    let goal = curve(end, dec)?;
                    for _ in 0..STEPS {
                        dec.charge_work(1)?;
                        let away = distance(point, pole.point);
                        let rest = distance(point, goal);
                        if rest * CLEAR <= away {
                            break;
                        }
                        let mut step = (end - at) * (0.9 * away / rest).min(0.5);
                        let mut next = curve(at + step, dec)?;
                        while distance(point, next) * CLEAR > away {
                            step *= 0.5;
                            next = curve(at + step, dec)?;
                        }
                        if (at + step).to_bits() == at.to_bits() {
                            break;
                        }
                        (at, point) = (at + step, next);
                        places.push(at);
                    }
                }
            }
        }
        let inside = |at: &f64| chord.range.iter().all(|end| end.to_bits() != at.to_bits());
        places.retain(inside);
        Ok(places)
    }

    /// Whether the surface closes on itself all round, so that a boundary leaves
    /// a finite part on either side: it turns along both axes, or along one from
    /// pole to pole.
    pub(super) fn closed(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        if let Some(closed) = self.closure.closed.get() {
            return Ok(*closed);
        }
        let closed = match self.closure.periods {
            [Some(_), Some(_)] => true,
            [None, None] => false,
            periods => {
                let axis = usize::from(periods[0].is_none());
                match self.closure.limits[1 - axis] {
                    None => false,
                    Some([low, high]) => {
                        let mut width = |at: f64| {
                            let mut uv = self.closure.near;
                            uv[1 - axis] = at;
                            self.width(axis, uv, dec)
                        };
                        let reach = self.closure.reach(width((low + high) * 0.5)?);
                        width(low)? <= reach && width(high)? <= reach
                    }
                }
            }
        };
        Ok(*self.closure.closed.get_or_init(|| closed))
    }

    /// Reads a face's boundaries with the face on their left for one sense, or
    /// `None` where the surface has no such part in one finite piece.
    pub(super) fn read(
        &self,
        boundaries: &[Vec<Node>],
        sense: bool,
        (vertex, corners): (Option<(P, f64)>, &Corners),
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Option<Reading>, Refusal> {
        let mut rings = Vec::with_capacity(boundaries.len());
        for nodes in boundaries {
            rings.push(self.past_poles(nodes, (sense, corners), options, dec)?);
        }
        for ring in &rings {
            if !self.comes_back(ring, corners, dec)? {
                return Err(failure(
                    "a boundary comes back to its start at another place",
                ));
            }
        }
        let turns: Vec<[i64; 2]> = rings.iter().map(|ring| self.turns(ring)).collect();
        let around: Vec<usize> = (0..rings.len()).filter(|&i| turns[i] != [0; 2]).collect();
        let part = if around.is_empty() {
            self.read_holes(&rings, sense, dec)?
        } else {
            self.read_rims(&rings, (&turns, &around), sense, vertex, dec)?
        };
        Ok(part.map(|part| Reading {
            boundaries: rings,
            part,
        }))
    }

    /// Ends each boundary on the place it started from, some whole turns on.
    ///
    /// Its first and last nodes are one point, each found on the surface from its
    /// own side, so their places can differ by a little more than whole turns.
    /// Only at a pole does one point have places that have nothing to do with
    /// each other.
    pub(super) fn close(
        &self,
        boundaries: &[Vec<Node>],
        corners: &Corners,
        dec: &mut Decider,
    ) -> Result<Vec<Vec<Node>>, Refusal> {
        let mut closed = boundaries.to_vec();
        for ring in &mut closed {
            let (first, end) = (ring[0].uv, ring.len() - 1);
            let last = ring[end].uv;
            if self.begins_at_pole(ring, corners, dec)? {
                continue;
            }
            let whole: Uv = std::array::from_fn(|axis| {
                self.closure.periods[axis].map_or(0.0, |period| {
                    ((last[axis] - first[axis]) / period).round() * period
                })
            });
            let place = [first[0] + whole[0], first[1] + whole[1]];
            let near = |axis: usize| {
                self.span(axis)
                    .is_none_or(|span| (last[axis] - place[axis]).abs() <= span * 0.05)
            };
            if near(0) && near(1) {
                ring[end].uv = place;
            } else if ring[0].mesh == ring[end].mesh {
                // A side too short for an edge of its own has its two ends in one
                // corner, each within its reach. The boundary is closed along it,
                // across the chart.
                let reach = corners
                    .get(&ring[0].mesh)
                    .map_or(0.0, |corner| corner.apart);
                let from = self.carrier.position(last, dec)?;
                if distance(from, self.carrier.position(first, dec)?) <= 2.0 * reach + SAME_MM {
                    ring.push(ring[0]);
                }
            }
        }
        Ok(closed)
    }

    /// Whether a boundary ends where it began, some whole turns on. One that does not
    /// bounds no part of the chart, but for one that begins at a pole.
    fn comes_back(
        &self,
        ring: &[Node],
        corners: &Corners,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let [first, last] = [ring[0].uv, ring[ring.len() - 1].uv];
        let back = (0..2).all(|axis| {
            self.span(axis).is_none_or(|span| {
                let turn = (last[axis] - first[axis]) / span;
                let whole = self.closure.periods[axis].map_or(0.0, |_| turn.round());
                (turn - whole).abs() <= 0.05
            })
        });
        Ok(back || self.begins_at_pole(ring, corners, dec)?)
    }

    /// The whole turns a boundary makes along each axis before it is back.
    #[expect(clippy::cast_possible_truncation)]
    fn turns(&self, ring: &[Node]) -> [i64; 2] {
        let [first, last] = [ring[0].uv, ring[ring.len() - 1].uv];
        std::array::from_fn(|axis| {
            self.closure.periods[axis].map_or(0, |period| {
                let turns = (last[axis] - first[axis]) / period;
                let whole = turns.round();
                if (turns - whole).abs() <= 1e-6 {
                    whole as i64
                } else {
                    0
                }
            })
        })
    }

    /// The part of the surface between rims.
    fn read_rims(
        &self,
        rings: &[Vec<Node>],
        (turns, around): (&[[i64; 2]], &[usize]),
        sense: bool,
        vertex: Option<(P, f64)>,
        dec: &mut Decider,
    ) -> Result<Option<Part>, Refusal> {
        let forward = |[a, b]: [i64; 2]| a > 0 || (a == 0 && b > 0);
        let first = turns[around[0]];
        let class = if forward(first) {
            first
        } else {
            first.map(|turn| -turn)
        };
        let Some(frame) = Frame::along(class, self.closure.periods) else {
            return Ok(None);
        };
        let (mut below, mut above) = (Vec::new(), Vec::new());
        for &i in around {
            let along = turns[i] == class;
            if !along && turns[i] != class.map(|turn| -turn) {
                return Ok(None);
            }
            // Run forward with the face on its left, it has the face above it.
            if along == sense {
                below.push(i);
            } else {
                above.push(i);
            }
        }
        let heights = |i: usize| {
            let mean = mean_height(&rings[i], &frame);
            (extent(&rings[i], &frame), mean)
        };
        let (low, high) = match (below.as_slice(), above.as_slice()) {
            (&[low], &[high]) => {
                let [(_, from), (_, to)] = [low, high].map(heights);
                if frame.ring {
                    let to = from + turn_above(to - from);
                    // Past a pole lies another sheet of the surface.
                    let next = self.pole_beyond(&frame, ([from; 2], from), true, vertex, dec)?;
                    if next.is_some_and(|(at, _)| at < to) {
                        return Ok(None);
                    }
                } else if from >= to {
                    return Ok(None);
                }
                (Rim::Boundary(low), Rim::Boundary(high))
            }
            (&[low], []) => {
                let pole = self.pole_beyond(&frame, heights(low), true, vertex, dec)?;
                let Some((at, point)) = pole else {
                    return Ok(None);
                };
                (Rim::Boundary(low), Rim::Pole(at, point))
            }
            ([], &[high]) => {
                let pole = self.pole_beyond(&frame, heights(high), false, vertex, dec)?;
                let Some((at, point)) = pole else {
                    return Ok(None);
                };
                (Rim::Pole(at, point), Rim::Boundary(high))
            }
            _ => return Ok(None),
        };
        Ok(Some(Part::Band { frame, low, high }))
    }

    /// Whether a vertex the file names, with its tolerance, is the pole at a point.
    pub(super) fn names(&self, (vertex, tolerance): (P, f64), pole: P) -> bool {
        let known = self.closure.poles.iter().filter_map(OnceCell::get);
        let widest = known.fold(0.0, |most, poles| poles.widest.max(most));
        let reach = tolerance.max(self.closure.tolerance).max(widest * ROUNDING);
        distance(pole, vertex) <= reach
    }

    /// The nearest pole above or below a boundary, on any turn of a ring. Where
    /// the face names a vertex that lies at a pole, only that one counts.
    fn pole_beyond(
        &self,
        frame: &Frame,
        ([least, most], mean): ([f64; 2], f64),
        up: bool,
        vertex: Option<(P, f64)>,
        dec: &mut Decider,
    ) -> Result<Option<(f64, P)>, Refusal> {
        let Some(axis) = frame.axis() else {
            return Ok(None);
        };
        let poles = self.poles(axis, dec)?;
        // An end that is only nearly closed is one where there is no other.
        let poles = [&poles.at, &poles.open]
            .into_iter()
            .find(|poles| !poles.is_empty());
        let poles = poles.map_or(&[][..], Vec::as_slice);
        let declared =
            vertex.and_then(|vertex| poles.iter().position(|pole| self.names(vertex, pole.point)));
        let found = poles.iter().enumerate().filter_map(|(i, pole)| {
            if declared.is_some_and(|declared| declared != i) {
                return None;
            }
            let mut uv = [0.0; 2];
            uv[1 - axis] = pole.at;
            let mut at = frame.to(uv)[1];
            if frame.ring {
                at += if up {
                    (most - at).ceil()
                } else {
                    (least - at).floor()
                };
            }
            let away = if up { at - mean } else { mean - at };
            let past = if up { at >= most } else { at <= least };
            (away > 0.0 && past).then_some((away, at, pole.point))
        });
        Ok(found
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, at, point)| (at, point)))
    }

    /// The part of the surface a face without rims covers.
    fn read_holes(
        &self,
        rings: &[Vec<Node>],
        sense: bool,
        dec: &mut Decider,
    ) -> Result<Option<Part>, Refusal> {
        if !self.closed(dec)? {
            return Ok(Some(Part::Inside));
        }
        let areas: Vec<f64> = rings.iter().map(|ring| area(ring)).collect();
        let widest = areas.iter().fold(0.0f64, |most, area| most.max(area.abs()));
        let mut outlines = areas.iter().filter(|area| (**area > 0.0) == sense);
        match (outlines.next(), outlines.next()) {
            // The one that goes round the face goes round its holes.
            (Some(outline), None) => {
                return Ok((outline.abs() >= widest).then_some(Part::Inside));
            }
            (Some(_), Some(_)) => return Ok(None),
            (None, _) => {}
        }
        // From pole to pole, or all round where there is none.
        for axis in 0..2 {
            if self.poles(axis, dec)?.all().next().is_none() {
                continue;
            }
            let mut class = [0; 2];
            class[axis] = 1;
            let Some(frame) = Frame::along(class, self.closure.periods) else {
                continue;
            };
            let [least, most] = extent(&rings[0], &frame);
            let heights = ([least, most], (least + most) * 0.5);
            let low = self.pole_beyond(&frame, heights, false, None, dec)?;
            let high = self.pole_beyond(&frame, heights, true, None, dec)?;
            return Ok(low.zip(high).map(|(low, high)| Part::Band {
                frame,
                low: Rim::Pole(low.0, low.1),
                high: Rim::Pole(high.0, high.1),
            }));
        }
        Ok(Some(Part::Ring))
    }

    /// Runs a boundary along the line a chart draws for a pole, wherever it
    /// passes one.
    ///
    /// A boundary that reaches a pole on one meridian and leaves it on another
    /// runs along that line in between, the way that keeps the face on its left.
    /// The nearest turn of the second meridian does not say which way that is,
    /// least of all for the edges of half a ball, half a turn apart either way.
    fn past_poles(
        &self,
        nodes: &[Node],
        (sense, corners): (bool, &Corners),
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Vec<Node>, Refusal> {
        for axis in 0..2 {
            if self.span(axis).is_some()
                && let Some(ring) =
                    self.past_poles_of(nodes, (sense, corners), axis, options, dec)?
            {
                return Ok(ring);
            }
        }
        Ok(nodes.to_vec())
    }

    #[expect(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
    fn past_poles_of(
        &self,
        nodes: &[Node],
        (sense, corners): (bool, &Corners),
        axis: usize,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Node>>, Refusal> {
        let across = 1 - axis;
        dec.charge_traversal(nodes.len() as u64)?;
        // A pole can come as one node or as several, from an edge with no length.
        let mut stops = nodes.to_vec();
        stops.dedup_by_key(|node| node.mesh);
        let count = stops.len() - 1;
        if count < 2 {
            return Ok(None);
        }
        let middle = middle_of(&stops);
        // How far the boundary turns at each node on a pole, from the node
        // before to the one after, and where the pole is across.
        let mut turns: Vec<Option<(f64, f64)>> = vec![None; count];
        // How far it goes round each pole in all, by the pole, and where it runs
        // out to one and back the same way.
        let mut spent: BTreeMap<usize, (f64, Option<usize>)> = BTreeMap::new();
        for i in 0..count {
            let [before, at, after] = [stops[(i + count - 1) % count], stops[i], stops[i + 1]];
            let rise = [before, after].map(|node| at.uv[across] - node.uv[across]);
            let corner = corners.get(&at.mesh).copied();
            let known = (corner.map_or(0.0, |corner| corner.slack), corner);
            if rise[0] * rise[1] > 0.0
                && let Some((pole, away)) = self.pole_at(axis, [at.uv, middle], known, dec)?
            {
                let own = self
                    .poles(axis, dec)?
                    .all()
                    .nth(pole)
                    .map_or(at.uv[across], |pole| {
                        let past = self.past((pole.at, at.uv), across);
                        at.uv[across] - past
                    });
                let way = if (rise[0] > 0.0) == (sense == (axis == 0)) {
                    -1.0
                } else {
                    1.0
                };
                let straight = after.uv[axis] - before.uv[axis];
                let Some(period) = self.closure.periods[axis] else {
                    // A patch that does not turn has one way along its side.
                    let span = self.span(axis).unwrap_or(1.0);
                    turns[i] = (straight.abs() > span * 1e-6).then_some((straight, own));
                    continue;
                };
                let turn = (straight * way).rem_euclid(period);
                // Out and back along one meridian is a whole turn.
                let whole = before.mesh == after.mesh
                    || turn <= period * 1e-6
                    || turn >= period * (1.0 - 1e-6);
                let turn = if whole { period } else { turn };
                // Seen from a corner beside the pole, its edges come from a little
                // elsewhere. Two that leave less than that between them could as well
                // be the other way about.
                let mut unsure = 0.0;
                if away > 0.0 && before.mesh != after.mesh {
                    let here = self.carrier.position(at.uv, dec)?;
                    for other in [before, after] {
                        let far = distance(self.carrier.position(other.uv, dec)?, here);
                        unsure += period * (away / far).min(1.0).asin() / std::f64::consts::TAU;
                    }
                }
                if turn < unsure || turn > period - unsure {
                    continue;
                }
                turns[i] = Some((way * turn, own));
                let (all, back) = spent.entry(pole).or_default();
                *all += turn;
                if before.mesh == after.mesh {
                    *back = Some(i);
                }
            }
        }
        // A face goes round a pole once at most. Where an edge that only cuts it
        // open ends at the same corner as edges that bound it there, the turn is
        // theirs, and the cut is left out.
        for (all, back) in spent.into_values() {
            if let Some(cut) = back
                && let Some(period) = self.closure.periods[axis]
                && all > period * (1.0 + 1e-6)
                && let Some(rest) = without_cut(&stops, cut, self.closure.periods)
            {
                return self.past_poles_of(&rest, (sense, corners), axis, options, dec);
            }
        }
        let at_pole = |mesh: usize| (0..count).any(|i| turns[i].is_some() && stops[i].mesh == mesh);
        if turns.iter().all(Option::is_none)
            || nodes
                .windows(2)
                .any(|pair| pair[0].mesh == pair[1].mesh && !at_pole(pair[0].mesh))
        {
            return Ok(None);
        }
        let first = (0..count)
            .find(|&i| turns[i].is_none())
            .ok_or_else(|| failure("a boundary lies in one point of its face"))?;
        let mut ring = vec![stops[first]];
        let mut uv = stops[first].uv;
        for i in (0..count).map(|step| (first + step) % count) {
            let node = stops[i + 1];
            uv[across] = node.uv[across];
            if let Some((turn, own)) = turns[(i + 1) % count] {
                uv[across] = own;
                let end = farthest(&stops, across, uv[across]);
                let along = (axis, [uv[axis], self.within(axis, uv[axis] + turn)]);
                uv[axis] = 0.0;
                let turns = turn / self.closure.periods[axis].unwrap_or(f64::INFINITY);
                let fewest = (f64::from(POLE_CHORDS) * turns.abs()).ceil() as u32;
                for station in pole_stations(uv, (end, fewest), along, self.carrier, options, dec)?
                {
                    uv[axis] = station;
                    ring.push(Node { uv, ..node });
                }
                continue;
            } else if self.closure.periods[axis].is_none() {
                uv[axis] = node.uv[axis];
            } else if turns[i].is_none() {
                uv[axis] += stops[i + 1].uv[axis] - stops[i].uv[axis];
            }
            ring.push(Node { uv, ..node });
        }
        Ok(Some(ring))
    }
}

/// The two ends of an axis.
pub(super) struct Ends {
    /// How far apart they are at most.
    pub gap: f64,
    /// How far the middle between them is from one of them at most.
    size: f64,
}

impl Ends {
    /// Whether the surface [`closes`] there.
    pub fn meet(&self, tolerance: f64) -> bool {
        let Self { gap, size } = *self;
        gap <= tolerance.min(size * 1e-3).max(size * ROUNDING) && size > 0.0
    }
}

/// The two ends of an axis, where they are nearer to each other than to what lies between.
pub(super) fn ends_apart(
    carrier: &impl SurfaceSamples,
    (axis, limits): (usize, Limits),
    dec: &mut Decider,
) -> Result<Option<Ends>, Refusal> {
    let Some([low, high]) = limits[axis] else {
        return Ok(None);
    };
    // A sweep has no limits along its lines, and closes on every one of them if
    // it does on one.
    let [from, to] = limits[1 - axis].unwrap_or([0.0, 1.0]);
    let (mut gap, mut size) = (0.0f64, 0.0f64);
    for station in 0..=8 {
        let at = |along: f64| {
            let mut uv = [from + (to - from) * f64::from(station) / 8.0; 2];
            uv[axis] = along;
            uv
        };
        let mut row = [[0.0; 3]; 3];
        for (point, along) in row.iter_mut().zip([low, (low + high) * 0.5, high]) {
            match optional(carrier.position(at(along), dec))? {
                Some(position) => *point = position,
                None => return Ok(None),
            }
        }
        gap = gap.max(distance(row[0], row[2]));
        size = size.max(distance(row[0], row[1]));
        // One pair of ends well apart will do. At a pole both are rounding, and
        // say nothing.
        let rounding = row
            .iter()
            .flatten()
            .fold(0.0f64, |most, at| most.max(at.abs()))
            * ROUNDING;
        if gap > size.max(rounding) {
            return Ok(None);
        }
    }
    Ok(Some(Ends { gap, size }))
}

/// A boundary without the edges it runs out along to one of its nodes and straight
/// back. `None` where it does nothing else.
fn without_cut(nodes: &[Node], end: usize, periods: [Option<f64>; 2]) -> Option<Vec<Node>> {
    let count = nodes.len() - 1;
    // In whole turns, as a boundary that begins at a pole ends there with any way
    // round.
    let round: Uv = std::array::from_fn(|axis| {
        let away = nodes[count].uv[axis] - nodes[0].uv[axis];
        periods[axis].map_or(0.0, |period| (away / period).round() * period)
    });
    let mesh = |at: usize| nodes[at % count].mesh;
    let mut long = 0;
    while 2 * (long + 1) < count && mesh(end + count - long - 1) == mesh(end + long + 1) {
        long += 1;
    }
    (2 * long + 3 < count).then(|| {
        (end + long..=end + count - long)
            .map(|at| {
                let mut node = nodes[at % count];
                if at >= count {
                    node.uv = [node.uv[0] + round[0], node.uv[1] + round[1]];
                }
                node
            })
            .collect()
    })
}

/// The place on a piece of an edge that comes nearest a point beside it, or runs
/// through it. A piece turns too little to come near twice: where it passes, it
/// goes from before the point to after it along its own direction, and the
/// halving keeps every digit of a piece that runs through.
fn nearest(
    to: P,
    [first, last]: [f64; 2],
    curve: &mut dyn FnMut(f64, &mut Decider) -> Result<P, Refusal>,
    dec: &mut Decider,
) -> Result<f64, Refusal> {
    const PIECES: u32 = 16;
    let place = |i: u32| {
        if i == PIECES {
            last
        } else {
            first + (last - first) * f64::from(i) / f64::from(PIECES)
        }
    };
    let mut best = (f64::INFINITY, 0);
    for i in 0..=PIECES {
        let away = distance(curve(place(i), dec)?, to);
        if away < best.0 {
            best = (away, i);
        }
    }
    let near = best.1;
    let [mut low, mut high] = [near.saturating_sub(1), (near + 1).min(PIECES)].map(place);
    let [from, onto] = [curve(low, dec)?, curve(high, dec)?];
    let past = |point: P| -> f64 {
        (0..3)
            .map(|i| (point[i] - to[i]) * (onto[i] - from[i]))
            .sum()
    };
    if past(from) >= 0.0 || past(onto) <= 0.0 {
        return Ok(place(near));
    }
    dec.charge_work(1)?;
    for _ in 0..64 {
        let middle = (low + high) * 0.5;
        if past(curve(middle, dec)?) < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
    let ends = [low, high];
    let away = [curve(low, dec)?, curve(high, dec)?].map(|point| distance(point, to));
    Ok(ends[usize::from(away[1] < away[0])])
}

/// The middle of a boundary's reach along each axis.
fn middle_of(ring: &[Node]) -> Uv {
    std::array::from_fn(|axis| {
        let places = ring.iter().map(|node| node.uv[axis]);
        let low = places.clone().fold(f64::INFINITY, f64::min);
        (low + places.fold(f64::NEG_INFINITY, f64::max)) * 0.5
    })
}

/// The boundary's place farthest from another along one axis.
fn farthest(nodes: &[Node], axis: usize, from: f64) -> f64 {
    nodes
        .iter()
        .map(|node| node.uv[axis])
        .max_by(|a, b| (a - from).abs().total_cmp(&(b - from).abs()))
        .unwrap_or(from)
}

/// Twice the area a closed boundary goes round in its chart, below zero where it
/// goes round clockwise.
pub(super) fn area(ring: &[Node]) -> f64 {
    let from = ring[0].uv;
    let at = |node: &Node| [node.uv[0] - from[0], node.uv[1] - from[1]];
    ring.windows(2)
        .map(|pair| {
            let [a, b] = [at(&pair[0]), at(&pair[1])];
            a[0] * b[1] - b[0] * a[1]
        })
        .sum()
}

/// How far up a ring one turn or less puts a height that lies some way above
/// another. Two rims at one height, as the two sides of a closed cut are, have a
/// whole turn between them.
pub(super) fn turn_above(away: f64) -> f64 {
    let turn = away.rem_euclid(1.0);
    if turn <= 1e-9 { turn + 1.0 } else { turn }
}

/// The lowest and the highest place of a boundary across its frame.
fn extent(ring: &[Node], frame: &Frame) -> [f64; 2] {
    ring.iter()
        .map(|node| frame.to(node.uv)[1])
        .fold([f64::INFINITY, f64::NEG_INFINITY], |[low, high], t| {
            [low.min(t), high.max(t)]
        })
}

/// How high a rim runs across its frame, on the whole.
pub(super) fn mean_height(rim: &[Node], frame: &Frame) -> f64 {
    let base = frame.to(rim[0].uv)[1];
    let (mut sum, mut run) = (0.0, 0.0);
    for pair in rim.windows(2) {
        let [a, b] = [&pair[0], &pair[1]].map(|node| frame.to(node.uv));
        sum += (b[0] - a[0]) * ((a[1] - base) + (b[1] - base)) * 0.5;
        run += b[0] - a[0];
    }
    base + sum / run
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A patch that narrows to a side 5 µm long, which the file gives as one
    /// corner midway across it. Each side's search ends on its own side.
    #[test]
    fn a_boundary_is_closed_across_a_side_that_is_one_corner() {
        struct Tip;
        impl SurfaceSamples for Tip {
            fn position(&self, [u, v]: Uv, _: &mut Decider) -> Result<P, Refusal> {
                Ok([u * (1.0 - 0.995 * v) + 0.4975 * v, v, 0.0])
            }
            fn normal(&self, _: Uv, _: &mut Decider) -> Result<P, Refusal> {
                Ok([0.0, 0.0, 1.0])
            }
        }
        let closure = Closure::of(([None; 2], [Some([0.0, 1.0]); 2]), 1e-7, [0.5; 2]);
        let surface = Turning {
            carrier: &Tip,
            closure: &closure,
        };
        let node = |u, v, mesh| Node { uv: [u, v], mesh };
        let ring = vec![
            node(1.0, 1.0, 0),
            node(1.0, 0.0, 1),
            node(0.0, 0.0, 2),
            node(0.0, 1.0, 0),
        ];
        let corner = Corner {
            slack: 0.0025,
            long: 1.0,
            apart: 0.0025,
        };
        let corners = Corners::from([(0, corner)]);
        let closed = surface
            .close(&[ring], &corners, &mut Decider::default())
            .unwrap();
        let [first, last] = [closed[0][0], closed[0][closed[0].len() - 1]];
        assert_eq!((closed[0].len(), last.uv), (5, first.uv));
    }

    /// Turns there and back, for rims along either axis and slantwise.
    #[test]
    fn a_frame_counts_turns_along_and_across_its_rims() {
        let periods = [Some(2.0), Some(3.0)];
        for turns in [
            [1, 0],
            [0, 1],
            [-1, 0],
            [0, -1],
            [1, 1],
            [2, 3],
            [-3, 5],
            [1, -4],
        ] {
            let frame = Frame::along(turns, periods).unwrap();
            let run = [2.0 * count(turns[0]), 3.0 * count(turns[1])];
            let [s, t] = frame.to(run);
            assert!(
                (s - 1.0).abs() < 1e-12 && t.abs() < 1e-12,
                "{turns:?}: {s} {t}"
            );
            let uv = frame.back(frame.to([0.3, -7.1]));
            assert!((uv[0] - 0.3).abs() < 1e-12 && (uv[1] + 7.1).abs() < 1e-12);
            // It keeps left on the left.
            let [a, b] = [frame.shift([1, 0]), frame.shift([0, 1])];
            assert!((a[0] * b[1] - a[1] * b[0] - 6.0).abs() < 1e-9, "{turns:?}");
        }
        assert!(Frame::along([2, 0], periods).is_none());
        assert!(Frame::along([0, 1], [Some(1.0), None]).is_none());
    }
}
