//! Lines across a chart where its surface breaks off and goes on somewhere else.
//!
//! What is set off from a surface with a corner in it does so: either side of the
//! corner is moved along a normal of its own. Here the chart gets a strip in place of the
//! line, and the surface goes straight from one side to the other over it. It then goes
//! on everywhere, and is drawn as any other.
use catallax_numbers::{Decider, Refusal};

use super::{
    imported::{Node, SurfaceSamples, cross, dot, norm, sub},
    region::{distance, failure, turns_over},
};

type P = [f64; 3];
type Uv = [f64; 2];

/// One strip across an axis.
#[derive(Clone, Copy, Debug)]
struct Way {
    /// The part of the surface's own parameter that it stands for: none for a line.
    own: [f64; 2],
    /// Where it lies in the chart.
    at: [f64; 2],
}

/// The side of a strip that a node is on.
#[derive(Clone, Copy, PartialEq)]
enum Side {
    Low,
    High,
    /// The two sides are one there.
    Both,
}

/// A surface with a strip over each line where it breaks off.
pub(super) struct Bridged<'a, C> {
    carrier: &'a C,
    /// In order along each axis.
    ways: [Vec<Way>; 2],
    /// Where the surface is read, of its own parameters: inside of a line that the part
    /// of it ends at.
    held: [[f64; 2]; 2],
    /// Its corners that are no such lines, along each axis.
    corners: [Vec<f64>; 2],
    /// How far beside a line a place is that is no longer on it.
    beside: Uv,
    /// How near a line a place is that is on it.
    near: Uv,
    /// Two sides no farther apart than this are one.
    same: f64,
}

/// A share of a chart that shows nothing of a drawing.
const BESIDE: f64 = 1.0 / (1u64 << 30) as f64;
/// How much of a chart a foot can be off its place, with room.
const NEAR: f64 = 1e-6;
/// The least share of its chart that a strip gets.
const NARROW: f64 = 1.0 / 1024.0;

/// The part of a surface that is drawn, between two corners of its own parameters, and
/// what each parameter repeats by.
type Part = ([Uv; 2], [Option<f64>; 2]);

impl<'a, C: SurfaceSamples> Bridged<'a, C> {
    pub(super) fn new(
        carrier: &'a C,
        ([low, high], periods): Part,
        chord: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let wide: Uv = std::array::from_fn(|axis| high[axis] - low[axis]);
        let mut all = Self {
            carrier,
            ways: [Vec::new(), Vec::new()],
            held: [[f64::NEG_INFINITY, f64::INFINITY]; 2],
            corners: [Vec::new(), Vec::new()],
            beside: wide.map(|wide| wide * BESIDE),
            near: wide.map(|wide| wide * NEAR),
            same: chord / 8.0,
        };
        for axis in 0..2 {
            let onto = [low[axis], high[axis]];
            let within = |places: Vec<f64>, near: f64| {
                let onto = [onto[0] - near, onto[1] + near];
                let period = periods[axis];
                let turned = places.into_iter().flat_map(|place| {
                    turns_over([place; 2], onto, period)
                        .map(move |turn| place + turn as f64 * period.unwrap_or(0.0))
                });
                let mut turned: Vec<f64> = turned
                    .filter(|at| onto[0] <= *at && *at <= onto[1])
                    .collect();
                turned.sort_by(f64::total_cmp);
                turned.dedup();
                turned
            };
            let near = all.near[axis];
            let inner = |at: &f64| onto[0] + near < *at && *at < onto[1] - near;
            let mut corners = within(carrier.corners(axis), 0.0);
            corners.retain(inner);
            all.corners[axis] = corners;
            let across = [low[1 - axis], high[1 - axis]];
            let stations: Vec<f64> = carrier
                .pieces(1 - axis, across)
                .windows(2)
                .flat_map(|piece| [0.1, 0.5, 0.9].map(|t| piece[0] + (piece[1] - piece[0]) * t))
                .collect();
            let beside = all.beside[axis];
            let apart = |own: [f64; 2], dec: &mut Decider| {
                let mut most = 0.0f64;
                for station in &stations {
                    dec.charge_traversal(1)?;
                    let mut ends = [[*station; 2]; 2];
                    ends[0][axis] = own[0] - beside;
                    ends[1][axis] = own[1] + beside;
                    let [a, b] = ends.map(|uv| carrier.position(uv, dec));
                    most = most.max(distance(a?, b?));
                }
                Ok::<_, Refusal>(most)
            };
            let mut lines = Vec::new();
            for at in within(carrier.breaks(axis), near) {
                if inner(&at) {
                    let gap = apart([at; 2], dec)?;
                    if gap > chord / 2.0 {
                        lines.push(([at; 2], gap));
                    }
                } else if at < onto[0] + near {
                    all.held[axis][0] = at + beside;
                } else {
                    all.held[axis][1] = at - beside;
                }
            }
            if lines.is_empty() {
                continue;
            }
            let mut joined: Vec<([f64; 2], f64)> = Vec::new();
            for (own, gap) in lines {
                if let Some((last, wide)) = joined.last_mut()
                    && carrier.bridge(axis, [last[1], own[0]], across)
                {
                    last[1] = own[1];
                    *wide = apart(*last, dec)?;
                } else {
                    joined.push((own, gap));
                }
            }
            // A strip gets as much of the chart as it is of the surface's length.
            const STEPS: u32 = 32;
            let mut length = 0.0;
            let mut last: Option<P> = None;
            for step in 0..=STEPS {
                let mut uv = [across[0] * 0.5 + across[1] * 0.5; 2];
                uv[axis] = onto[0] + wide[axis] * f64::from(step) / f64::from(STEPS);
                let point = carrier.position(uv, dec)?;
                length += last.map_or(0.0, |last| distance(last, point));
                last = Some(point);
            }
            let mut moved = 0.0;
            for (own, gap) in joined {
                let width = wide[axis] * (gap / length.max(gap)).max(NARROW);
                let start = own[0] + moved;
                all.ways[axis].push(Way {
                    own,
                    at: [start, start + width],
                });
                moved += width - (own[1] - own[0]);
            }
            let ways = &all.ways[axis];
            let free = |at: &f64| {
                !ways
                    .iter()
                    .any(|way| (way.own[0]..=way.own[1]).contains(at))
            };
            all.corners[axis].retain(free);
        }
        Ok(all)
    }

    /// Where the strips begin and end along an axis.
    pub(super) fn ends(&self, axis: usize) -> impl Iterator<Item = f64> + '_ {
        self.ways[axis].iter().flat_map(|way| way.at)
    }

    /// The place in the chart of a parameter of the surface that is on no line.
    pub(super) fn moved(&self, axis: usize, own: f64) -> f64 {
        let before = self.ways[axis].iter().rev().find(|way| way.own[1] <= own);
        before.map_or(own, |way| way.at[1] + (own - way.own[1]))
    }

    /// The surface's own parameters at a place along an axis: on a strip those of its two
    /// sides, with how far the place is from one to the other.
    fn read(&self, axis: usize, at: f64) -> ([f64; 2], Option<f64>) {
        let ways = &self.ways[axis];
        let next = ways.partition_point(|way| way.at[1] < at);
        let hold = |own: f64| own.max(self.held[axis][0]).min(self.held[axis][1]);
        if let Some(way) = ways.get(next).filter(|way| way.at[0] <= at) {
            let part = (at - way.at[0]) / (way.at[1] - way.at[0]);
            return (self.hands(axis, way), Some(part));
        }
        let before = next.checked_sub(1).map(|before| ways[before]);
        let own = before.map_or(at, |way| way.own[1] + (at - way.at[1]));
        ([hold(own); 2], None)
    }

    /// The two sides of a strip in the surface's own parameter.
    fn hands(&self, axis: usize, way: &Way) -> [f64; 2] {
        let beside = self.beside[axis];
        [way.own[0] - beside, way.own[1] + beside]
    }

    /// The nodes of a boundary with their places in the chart.
    ///
    /// One on a line is where its own point is between the two sides. Where these are one,
    /// the boundary goes over the whole strip at that point.
    pub(super) fn boundary(
        &self,
        nodes: &[Node],
        positions: &[P],
        dec: &mut Decider,
    ) -> Result<Vec<Node>, Refusal> {
        if self.ways.iter().all(Vec::is_empty) {
            return Ok(nodes.to_vec());
        }
        let count = nodes.len();
        // For each node its place on the way in and on the way out.
        let mut placed: Vec<[Uv; 2]> = nodes.iter().map(|node| [node.uv; 2]).collect();
        for axis in 0..2 {
            let near = self.near[axis];
            let mut on = Vec::with_capacity(count);
            for node in nodes {
                dec.charge_traversal(1)?;
                let own = node.uv[axis];
                let within = |way: &&Way| way.own[0] - near <= own && own <= way.own[1] + near;
                let Some(way) = self.ways[axis].iter().find(within) else {
                    on.push((self.moved(axis, own), None));
                    continue;
                };
                let mut ends = [node.uv; 2];
                for (end, hand) in ends.iter_mut().zip(self.hands(axis, way)) {
                    end[axis] = hand;
                }
                let [a, b] = ends.map(|uv| self.carrier.position(uv, dec));
                let (a, b) = (a?, b?);
                let (go, own) = (sub(b, a), sub(positions[node.mesh], a));
                let (part, side) = if norm(go) <= self.same {
                    (0.5, Side::Both)
                } else {
                    let part = (dot(own, go) / dot(go, go)).clamp(0.0, 1.0);
                    (part, if part < 0.5 { Side::Low } else { Side::High })
                };
                let at = way.at[0] + (way.at[1] - way.at[0]) * part;
                on.push((at, Some((*way, side))));
            }
            // The side of a strip that a node is on, if it is on one.
            let side = |at: usize, way: &Way| {
                let (at, on) = on[at % count];
                match on {
                    Some((other, side)) if other.at[0].total_cmp(&way.at[0]).is_eq() => side,
                    _ if at < way.at[0] => Side::Low,
                    _ => Side::High,
                }
            };
            for (i, (at, on)) in on.iter().enumerate() {
                let mut both = [*at; 2];
                if let Some((way, Side::Both)) = on {
                    let one = |side: Option<Side>| usize::from(side == Some(Side::High));
                    let sides = |steps: &mut dyn Iterator<Item = usize>| {
                        steps
                            .map(|at| side(at, way))
                            .find(|side| *side != Side::Both)
                    };
                    let from = one(sides(&mut (1..count).map(|step| i + count - step)));
                    let to = one(sides(&mut (1..count).map(|step| i + step)));
                    // The first of a row of them goes over.
                    let first = side(i + count - 1, way) != Side::Both;
                    both = [way.at[if first { from } else { to }], way.at[to]];
                }
                for (place, at) in placed[i].iter_mut().zip(both) {
                    place[axis] = at;
                }
            }
        }
        let mut out: Vec<Node> = Vec::with_capacity(count);
        for (node, places) in nodes.iter().zip(placed) {
            let same = (0..2).all(|axis| places[0][axis].total_cmp(&places[1][axis]).is_eq());
            let places = &places[usize::from(same)..];
            out.extend(places.iter().map(|uv| Node { uv: *uv, ..*node }));
        }
        Ok(out)
    }
}

/// The place part of the way from one point to another.
fn between(a: P, b: P, part: f64) -> P {
    std::array::from_fn(|i| a[i] + (b[i] - a[i]) * part)
}

impl<C: SurfaceSamples> SurfaceSamples for Bridged<'_, C> {
    fn corners(&self, axis: usize) -> Vec<f64> {
        let corners = self.corners[axis].iter();
        corners.map(|own| self.moved(axis, *own)).collect()
    }
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let [(u, along), (v, up)] = [0, 1].map(|axis| self.read(axis, uv[axis]));
        let mut row = |v: f64| {
            let start = self.carrier.position([u[0], v], dec)?;
            Ok::<_, Refusal>(match along {
                Some(part) => between(start, self.carrier.position([u[1], v], dec)?, part),
                None => start,
            })
        };
        let start = row(v[0])?;
        Ok(match up {
            Some(part) => between(start, row(v[1])?, part),
            None => start,
        })
    }
    fn normal(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        let own = [0, 1].map(|axis| self.read(axis, uv[axis]));
        if own.iter().all(|(_, part)| part.is_none()) {
            return self.carrier.normal(own.map(|(own, _)| own[0]), dec);
        }
        let mut slopes = [[0.0; 3]; 2];
        for (axis, slope) in slopes.iter_mut().enumerate() {
            let step = self.beside[axis] * 1024.0;
            let mut ends = [uv; 2];
            ends[0][axis] -= step;
            ends[1][axis] += step;
            // On a strip it is straight all the way.
            let on = own[axis].1.and_then(|_| {
                let mut ways = self.ways[axis].iter();
                ways.find(|way| (way.at[0]..=way.at[1]).contains(&uv[axis]))
            });
            if let Some(way) = on {
                ends[0][axis] = way.at[0];
                ends[1][axis] = way.at[1];
            }
            let [a, b] = ends.map(|uv| self.position(uv, dec));
            *slope = sub(b?, a?);
        }
        let normal = cross(slopes[0], slopes[1]);
        let size = norm(normal);
        if size > 0.0 && size.is_finite() {
            Ok(normal.map(|value| value / size))
        } else {
            Err(failure("a sampled normal collapsed"))
        }
    }
}
