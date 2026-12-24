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
use catallax_numbers::{Decider, Refusal};

use super::{
    imported::{Node, SurfaceSamples},
    region::{Limits, distance, failure, optional},
};
use crate::PreviewOptions;

type P = [f64; 3];
type Uv = [f64; 2];

/// Steps along the axis across a turning one, between which a pole is looked
/// for.
const STATIONS: usize = 8;

/// How close to nothing, against the widest place of a surface, its turning
/// circle shrinks at a pole, and how far from the pole a file's rounding can
/// leave a point that is meant to lie there.
const ROUNDING: f64 = 1e-5;

/// What a carrier's chart joins up, found once for a face.
#[derive(Clone)]
pub(super) struct Closure {
    pub periods: [Option<f64>; 2],
    limits: Limits,
    /// What the body records for the face's edges and vertices, in millimetres.
    tolerance: f64,
    poles: [Poles; 2],
}

/// A carrier with what its chart joins up.
#[derive(Clone, Copy)]
pub(super) struct Turning<'a, C> {
    pub carrier: &'a C,
    pub closure: &'a Closure,
}

/// The places across a turning axis where its circle has no length, with the
/// point each one is, and the width of the widest circle.
#[derive(Clone, Default)]
struct Poles {
    at: Vec<(f64, P)>,
    widest: f64,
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
        carrier: &impl SurfaceSamples,
        (periods, limits): ([Option<f64>; 2], Limits),
        tolerance: f64,
        near: Uv,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut closure = Self {
            periods,
            limits,
            tolerance,
            poles: Default::default(),
        };
        for axis in 0..2 {
            if let Some(period) = periods[axis] {
                let turning = Turning {
                    carrier,
                    closure: &closure,
                };
                closure.poles[axis] = turning.find_poles((axis, period), near, dec)?;
            }
        }
        Ok(closure)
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
                } else if a.1.abs() <= zero && (i > 0 || turns.is_some()) {
                    found.push(a.0);
                }
                // A place nearer to nothing than those on both sides of it.
                let before = match (i, turns) {
                    (0, None) => continue,
                    (0, Some(_)) => (a.0 - step, values[STATIONS - 1]),
                    _ => (rows[i - 1].0, values[i - 1]),
                };
                let sign = a.1.signum();
                let dips = [before.1, b.1].iter().all(|v| v * sign >= a.1.abs());
                if !dips || a.1.abs() <= zero || a.1.abs() > widest * 0.25 {
                    continue;
                }
                let (mut lo, mut hi) = (before.0, b.0);
                for _ in 0..60 {
                    let [p, q] = [lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0];
                    if read(p, dec)? * sign <= read(q, dec)? * sign {
                        hi = q;
                    } else {
                        lo = p;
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
        let reach = self
            .closure
            .tolerance
            .min(widest * 1e-3)
            .max(widest * ROUNDING);
        let apart = range.map_or(0.0, |[low, high]| (high - low) / STATIONS as f64);
        let mut poles: Vec<(f64, P)> = Vec::new();
        for at in found {
            let mut uv = place(at);
            let Some([point, opposite]) = self.across((axis, period), uv, dec)? else {
                continue;
            };
            uv[axis] += period * 0.25;
            let beside = self.across((axis, period), uv, dec)?;
            let beside = beside.map(|[a, b]| distance(a, point).max(distance(b, point)));
            if beside.is_some_and(|beside| beside.max(distance(point, opposite)) <= reach)
                && poles.iter().all(|(other, pole)| {
                    distance(*pole, point) > reach || (at - other).abs() > apart
                })
            {
                poles.push((at, point));
            }
        }
        poles.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        Ok(Poles { at: poles, widest })
    }

    /// The pole of one turning axis a boundary's point lies at.
    fn pole_at(&self, axis: usize, uv: Uv, dec: &mut Decider) -> Result<Option<f64>, Refusal> {
        let poles = &self.closure.poles[axis];
        if poles.at.is_empty() {
            return Ok(None);
        }
        let reach = self
            .closure
            .tolerance
            .min(poles.widest * 1e-3)
            .max(poles.widest * ROUNDING);
        let point = self.carrier.position(uv, dec)?;
        let mut at = poles.at.iter();
        Ok(at
            .find(|(_, pole)| distance(*pole, point) <= reach)
            .map(|(at, _)| *at))
    }

    /// Whether a boundary's point lies at a pole, and of which axis.
    pub(super) fn at_pole(&self, uv: Uv, dec: &mut Decider) -> Result<Option<usize>, Refusal> {
        for axis in 0..2 {
            if self.pole_at(axis, uv, dec)?.is_some() {
                return Ok(Some(axis));
            }
        }
        Ok(None)
    }

    /// Whether the surface closes on itself all round, so that a boundary leaves
    /// a finite part on either side: it turns along both axes, or along one from
    /// pole to pole.
    pub(super) fn closed(&self) -> bool {
        match self.closure.periods {
            [Some(_), Some(_)] => true,
            [None, None] => false,
            periods => {
                let axis = usize::from(periods[0].is_none());
                self.closure.limits[1 - axis].is_some_and(|ends| {
                    let [low, high] = ends.map(f64::to_bits);
                    let poles = &self.closure.poles[axis].at;
                    let ends = poles.first().zip(poles.last());
                    ends.is_some_and(|(first, last)| {
                        poles.len() >= 2 && [first.0, last.0].map(f64::to_bits) == [low, high]
                    })
                })
            }
        }
    }

    /// Reads a face's boundaries with the face on their left for one sense, or
    /// `None` where the surface has no such part in one finite piece.
    pub(super) fn read(
        &self,
        boundaries: &[Vec<Node>],
        sense: bool,
        vertex: Option<(P, f64)>,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Option<Reading>, Refusal> {
        let mut rings = Vec::with_capacity(boundaries.len());
        for nodes in boundaries {
            rings.push(self.past_poles(nodes, sense, options, dec)?);
        }
        let turns: Vec<[i64; 2]> = rings.iter().map(|ring| self.turns(ring)).collect();
        let around: Vec<usize> = (0..rings.len()).filter(|&i| turns[i] != [0; 2]).collect();
        let part = if around.is_empty() {
            self.read_holes(&rings, sense)
        } else {
            self.read_rims(&rings, (&turns, &around), sense, vertex)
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
        dec: &mut Decider,
    ) -> Result<Vec<Vec<Node>>, Refusal> {
        let mut closed = boundaries.to_vec();
        for ring in &mut closed {
            let (first, end) = (ring[0].uv, ring.len() - 1);
            let last = ring[end].uv;
            if self.at_pole(first, dec)?.is_some() {
                continue;
            }
            let whole: Uv = std::array::from_fn(|axis| {
                self.closure.periods[axis].map_or(0.0, |period| {
                    ((last[axis] - first[axis]) / period).round() * period
                })
            });
            let place = [first[0] + whole[0], first[1] + whole[1]];
            let near = |axis: usize| {
                self.closure.periods[axis]
                    .is_none_or(|period| (last[axis] - place[axis]).abs() <= period * 0.05)
            };
            if near(0) && near(1) {
                ring[end].uv = place;
            }
        }
        Ok(closed)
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
    ) -> Option<Part> {
        let forward = |[a, b]: [i64; 2]| a > 0 || (a == 0 && b > 0);
        let first = turns[around[0]];
        let class = if forward(first) {
            first
        } else {
            first.map(|turn| -turn)
        };
        let frame = Frame::along(class, self.closure.periods)?;
        let (mut below, mut above) = (Vec::new(), Vec::new());
        for &i in around {
            let along = turns[i] == class;
            if !along && turns[i] != class.map(|turn| -turn) {
                return None;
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
                let [(_, from), (_, mut to)] = [low, high].map(heights);
                if frame.ring {
                    to = from + turn_above(to - from);
                } else if from >= to {
                    return None;
                }
                // Past a pole lies another sheet of the surface.
                let next = self.pole_beyond(&frame, ([from; 2], from), true, vertex);
                if frame.ring && next.is_some_and(|(at, _)| at < to) {
                    return None;
                }
                (Rim::Boundary(low), Rim::Boundary(high))
            }
            (&[low], []) => {
                let (at, point) = self.pole_beyond(&frame, heights(low), true, vertex)?;
                (Rim::Boundary(low), Rim::Pole(at, point))
            }
            ([], &[high]) => {
                let (at, point) = self.pole_beyond(&frame, heights(high), false, vertex)?;
                (Rim::Pole(at, point), Rim::Boundary(high))
            }
            _ => return None,
        };
        Some(Part::Band { frame, low, high })
    }

    /// Whether a vertex the file names, with its tolerance, is the pole at a point.
    pub(super) fn names(&self, (vertex, tolerance): (P, f64), pole: P) -> bool {
        let widest = self
            .closure
            .poles
            .iter()
            .fold(0.0, |most, poles| poles.widest.max(most));
        distance(pole, vertex) <= tolerance.max(self.closure.tolerance).max(widest * ROUNDING)
    }

    /// The nearest pole above or below a boundary, on any turn of a ring. Where
    /// the face names a vertex that lies at a pole, only that one counts.
    fn pole_beyond(
        &self,
        frame: &Frame,
        ([least, most], mean): ([f64; 2], f64),
        up: bool,
        vertex: Option<(P, f64)>,
    ) -> Option<(f64, P)> {
        let axis = frame.axis()?;
        let poles = &self.closure.poles[axis].at;
        let declared =
            vertex.and_then(|vertex| poles.iter().position(|(_, pole)| self.names(vertex, *pole)));
        let found = poles.iter().enumerate().filter_map(|(i, &(at, point))| {
            if declared.is_some_and(|declared| declared != i) {
                return None;
            }
            let mut uv = [0.0; 2];
            uv[1 - axis] = at;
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
            (away > 0.0 && past).then_some((away, at, point))
        });
        found
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .map(|(_, at, point)| (at, point))
    }

    /// The part of the surface a face without rims covers.
    fn read_holes(&self, rings: &[Vec<Node>], sense: bool) -> Option<Part> {
        if !self.closed() {
            return Some(Part::Inside);
        }
        let outlines = rings.iter().filter(|ring| (area(ring) > 0.0) == sense);
        match (outlines.count(), self.closure.periods) {
            (1, _) => Some(Part::Inside),
            (0, periods) => {
                // From pole to pole, or all round where there is none.
                let turning = (0..2).filter(|&axis| periods[axis].is_some());
                let Some(axis) = turning
                    .into_iter()
                    .find(|&axis| !self.closure.poles[axis].at.is_empty())
                else {
                    return Some(Part::Ring);
                };
                let mut class = [0; 2];
                class[axis] = 1;
                let frame = Frame::along(class, periods)?;
                let [least, most] = extent(&rings[0], &frame);
                let heights = ([least, most], (least + most) * 0.5);
                let end = |up| {
                    let (at, point) = self.pole_beyond(&frame, heights, up, None)?;
                    Some(Rim::Pole(at, point))
                };
                Some(Part::Band {
                    frame,
                    low: end(false)?,
                    high: end(true)?,
                })
            }
            _ => None,
        }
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
        sense: bool,
        options: &PreviewOptions,
        dec: &mut Decider,
    ) -> Result<Vec<Node>, Refusal> {
        for axis in 0..2 {
            if let Some(period) = self.closure.periods[axis]
                && !self.closure.poles[axis].at.is_empty()
                && let Some(ring) =
                    self.past_poles_of(nodes, sense, (axis, period), options, dec)?
            {
                return Ok(ring);
            }
        }
        Ok(nodes.to_vec())
    }

    fn past_poles_of(
        &self,
        nodes: &[Node],
        sense: bool,
        (axis, period): (usize, f64),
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
        // How far the boundary turns at each node on a pole, from the node
        // before to the one after.
        let mut turns: Vec<Option<f64>> = vec![None; count];
        for i in 0..count {
            let [before, at, after] = [stops[(i + count - 1) % count], stops[i], stops[i + 1]];
            let rise = [before, after].map(|node| at.uv[across] - node.uv[across]);
            if rise[0] * rise[1] > 0.0 && self.pole_at(axis, at.uv, dec)?.is_some() {
                let way = if (rise[0] > 0.0) == (sense == (axis == 0)) {
                    -1.0
                } else {
                    1.0
                };
                let turn = ((after.uv[axis] - before.uv[axis]) * way).rem_euclid(period);
                // Out and back along one meridian is a whole turn.
                let whole = turn <= period * 1e-6 || turn >= period * (1.0 - 1e-6);
                turns[i] = Some(way * if whole { period } else { turn });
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
            if let Some(turn) = turns[(i + 1) % count] {
                let end = farthest(&stops, across, uv[across]);
                let along = (axis, [0.0, turn]);
                for station in
                    super::region::pole_stations(uv, end, along, self.carrier, options, dec)?
                {
                    uv[axis] = station;
                    ring.push(Node { uv, ..node });
                }
                continue;
            } else if turns[i].is_none() {
                uv[axis] += stops[i + 1].uv[axis] - stops[i].uv[axis];
            }
            ring.push(Node { uv, ..node });
        }
        Ok(Some(ring))
    }
}

/// Whether a surface that declares no turn along an axis closes on itself there,
/// as a spline whose first and last control rows coincide does: nine points
/// along the two ends agree within what the file's rounding, or the body's own
/// record of its edges, allows. Trims on such a surface cross the seam between
/// those ends, and are read on one turn of the axis.
pub(super) fn closes(
    carrier: &impl SurfaceSamples,
    (axis, limits): (usize, Limits),
    tolerance: f64,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Some([low, high]) = limits[axis] else {
        return Ok(false);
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
                None => return Ok(false),
            }
        }
        gap = gap.max(distance(row[0], row[2]));
        size = size.max(distance(row[0], row[1]));
        // One pair of ends well apart will do.
        if gap > size {
            return Ok(false);
        }
    }
    Ok(gap <= tolerance.min(size * 1e-3).max(size * ROUNDING) && size > 0.0)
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
