//! Moves a plane, or a face turned about an axis, along its own normal.
//!
//! All of a turned face that matters is in the half plane its profile lies in.
//! Moved, the profile may do three things there that part the face:
//!
//! - It comes to the axis. A place moved past it has a nearer point of the face
//!   across the axis, so the face ends on the axis in a point.
//! - It turns back, where it is curved more tightly than the distance. A place
//!   on the way back has a nearer point of the face beside its own foot.
//! - It runs into itself. Both sides count there, and what is left of each is
//!   told by the cuts, so the face is parted between the two places and its
//!   parts are cut along each other like any two.
//!
//! So nothing here has a largest distance. What a distance leaves of a face is
//! some of its parts, or none.
//!
//! That a profile keeps clear of itself is proved. It is halved into bits until
//! each turns little, by the directions of its Bezier controls. A run of bits
//! whose directions all lie within less than half a turn goes on one way and
//! does not come back. Any other two bits are apart where their boxes are, and
//! are halved where not.

use std::f64::consts::TAU;
use std::sync::Arc;

use catallax_numbers::Refusal;

use super::boolean::Line;
use super::bound::pieces;
use super::geom::{Curve, Frame, Profile, Surface, V, along, cross, dot, norm, sub, unit};
use super::level::{FIT, shifted};
use super::parts::{Strip, Strips, between};
use super::solid::Edge;

/// Directions within this of each other, in radians, are of a curve that goes
/// on one way. A little less than half a turn.
const ONE_WAY: f64 = 2.8;

/// A strip between two values of the profile's parameter, all round the axis.
fn all_round(range: [f64; 2], surface: Surface) -> Strip {
    Strip {
        range: [[f64::NEG_INFINITY, f64::INFINITY], range],
        surface: Arc::new(surface),
    }
}

/// A ring of a turned face.
fn at_ring((at, pole): (f64, Option<V>)) -> (Line, Option<V>) {
    (Line { way: 0, at }, pole)
}

/// The least that is left of a length along a profile before it counts as
/// turned back.
const LEFT: f64 = 1e-3;

/// What a face is moved to.
#[derive(Debug)]
pub(super) enum Moved {
    /// All of it stays.
    To(Surface),
    Parts(Strips),
    Gone,
}

/// A face's surface moved by a distance along its own normal. `None` for a
/// spline, and for a turned face whose profile is in no plane with the axis.
pub(super) fn moved(
    face: &super::solid::Face,
    rows: &[Vec<V>],
    s: f64,
    beyond: f64,
) -> Result<Option<Moved>, Refusal> {
    Ok(Some(match &*face.surface {
        Surface::Plane(f) => Moved::To(Surface::Plane(Frame {
            o: along(f.o, f.z, s),
            ..*f
        })),
        Surface::Cylinder { f, r } if r + s > FIT => {
            Moved::To(Surface::Cylinder { f: *f, r: r + s })
        }
        Surface::Sphere { f, r } if r + s > FIT => Moved::To(Surface::Sphere { f: *f, r: r + s }),
        Surface::Torus { f, major, minor } if minor + s > FIT => ring(f, *major, minor + s),
        Surface::Cylinder { .. } | Surface::Sphere { .. } | Surface::Torus { .. } => Moved::Gone,
        Surface::Cone { f, r, slope } => {
            let long = slope.hypot(1.0);
            // The face is on one side of the tip.
            let reach = |p: &V| r + slope * f.local(*p)[2];
            let side = rows.iter().flatten().map(reach).sum::<f64>().signum();
            let r = r + side * s * long;
            let to = Surface::Cone {
                f: *f,
                r,
                slope: *slope,
            };
            // Moved to the axis, it comes to its tip before it reaches some of
            // its boundary.
            if s >= 0.0 {
                return Ok(Some(Moved::To(to)));
            }
            let tip = -r / slope;
            let range = if side * slope > 0.0 {
                [tip, f64::INFINITY]
            } else {
                [f64::NEG_INFINITY, tip]
            };
            Moved::Parts(Strips {
                lines: vec![at_ring((tip, Some(along(f.o, f.z, tip))))],
                strips: vec![all_round(range, to)],
            })
        }
        Surface::Revolution { .. } => return profile(face, rows, s, beyond),
        Surface::Patch(_) => return Ok(None),
    }))
}

/// A circle of a radius turned about an axis, as far as it is on its own side.
fn ring(f: &Frame, major: f64, minor: f64) -> Moved {
    if minor < major - FIT {
        return Moved::To(Surface::Torus {
            f: *f,
            major,
            minor,
        });
    }
    let stop = libm::acos((-major / minor).max(1e-12 - 1.0));
    let range = [-stop, stop];
    let strip = all_round(range, arc(f, major, minor, range));
    let point = |v: f64| Some(along(f.o, f.z, minor * libm::sin(v)));
    Moved::Parts(Strips {
        lines: range.map(|v| at_ring((v, point(v)))).to_vec(),
        strips: vec![strip],
    })
}

/// A part of a circle turned about an axis, by the angle from the way out.
pub(super) fn arc(f: &Frame, major: f64, minor: f64, range: [f64; 2]) -> Surface {
    let g = Frame {
        o: along(f.o, f.x, major),
        x: f.x,
        y: f.z,
        z: cross(f.x, f.z),
    };
    Surface::Revolution {
        curve: Profile::from(Curve::circle(g, minor)),
        f: *f,
        range,
    }
}

/// The parts of an arc about a ring of an axis that are on the arc's own side of
/// the axis, by the angle from the way out, and whether each ends on the axis.
pub(super) fn sides(big: f64, r: f64, [from, to]: [f64; 2]) -> Vec<([f64; 2], [bool; 2])> {
    if r <= big - FIT {
        return vec![([from, to], [false; 2])];
    }
    let stop = libm::acos((-big / r).max(1e-12 - 1.0));
    let turns = (-3..=3).map(|k| TAU * f64::from(k));
    let all = turns.map(|turn| {
        let (low, high) = (turn - stop, turn + stop);
        ([low.max(from), high.min(to)], [low > from, high < to])
    });
    all.filter(|([low, high], _)| high - low > 1e-9).collect()
}

/// Where a function changes its sign over some places in order, also where it
/// does so twice between two of them.
fn changes(of: &dyn Fn(f64) -> f64, at: &[f64]) -> Vec<f64> {
    let cross = |mut a: f64, mut b: f64| {
        let up = of(a) > 0.0;
        for _ in 0..80 {
            let m = 0.5 * (a + b);
            if (of(m) > 0.0) == up {
                a = m;
            } else {
                b = m;
            }
        }
        0.5 * (a + b)
    };
    let all: Vec<f64> = at.iter().map(|t| of(*t)).collect();
    let mut out = Vec::new();
    for i in 1..at.len() {
        if (all[i - 1] > 0.0) != (all[i] > 0.0) {
            out.push(cross(at[i - 1], at[i]));
        }
    }
    for i in 1..at.len().saturating_sub(1) {
        let side = if all[i] > 0.0 { 1.0 } else { -1.0 };
        let own = all[i] * side;
        let near = [all[i - 1] * side, all[i + 1] * side];
        if !near.iter().all(|x| *x >= own) {
            continue;
        }
        let (mut a, mut b) = (at[i - 1], at[i + 1]);
        for _ in 0..50 {
            let (c, d) = (b - 0.618_034 * (b - a), a + 0.618_034 * (b - a));
            if of(c) * side < of(d) * side {
                b = d;
            } else {
                a = c;
            }
        }
        let low = 0.5 * (a + b);
        if of(low) * side < 0.0 {
            out.extend([cross(at[i - 1], low), cross(low, at[i + 1])]);
        }
    }
    out.sort_by(f64::total_cmp);
    out
}

/// A face turned about an axis from any other profile. `beyond` is how far past
/// the face the moved one goes on.
fn profile(
    face: &super::solid::Face,
    rows: &[Vec<V>],
    s: f64,
    beyond: f64,
) -> Result<Option<Moved>, Refusal> {
    let Surface::Revolution { curve, f, range } = &*face.surface else {
        return Ok(None);
    };
    let local = |t: f64| f.local(curve.point(t));
    let steps =
        |[low, high]: [f64; 2]| (0..=64).map(move |k| low + (high - low) * f64::from(k) / 64.0);
    // The plane of the profile, by its point farthest from the axis.
    let wide = |l: V| l[0].hypot(l[1]);
    let far = steps(*range).map(local);
    let far = far.max_by(|a, b| wide(*a).total_cmp(&wide(*b)));
    let far = far.expect("a point of the profile");
    let Some(x) = unit([far[0], far[1], 0.0]) else {
        return Ok(None);
    };
    let flat =
        |l: V| (l[1] * x[0] - l[0] * x[1]).abs() <= 1e-7 && l[0] * x[0] + l[1] * x[1] >= -1e-7;
    if !steps(*range).all(|t| flat(local(t))) {
        return Ok(None);
    }
    // The part of the profile that the face is on.
    let mut own = [f64::INFINITY, f64::NEG_INFINITY];
    for p in rows.iter().flatten() {
        let v = face.surface.foot(*p, None).uv[1];
        own = [own[0].min(v), own[1].max(v)];
    }
    if own[0] > own[1] {
        return Ok(None);
    }
    let whole = curve
        .period()
        .is_some_and(|turn| range[1] - range[0] >= turn * (1.0 - 1e-9))
        || norm(sub(curve.point(range[0]), curve.point(range[1]))) <= 1e-7;
    // A boundary that goes round a face with a pole leaves the pole out.
    for (end, at) in range.iter().enumerate() {
        if wide(local(*at)) <= 1e-6 && !face.points.is_empty() {
            own[end] = *at;
        }
    }
    if whole {
        own = *range;
    }
    let out = f.vector([x[0], x[1], 0.0]);
    // Square to the profile in its plane, on the side of the surface's own
    // normal: the way round crossed with the way along.
    let normal = |t: f64| unit(cross(cross(f.z, out), curve.at(t).1)).unwrap_or(out);
    let to = |t: f64| along(curve.point(t), normal(t), s);
    // What is left of a length along the profile, below zero where it turns
    // back, and how far the moved profile is from the axis, below zero past it.
    let h = 1e-5 * (own[1] - own[0]).max(1e-9);
    let left = |t: f64| {
        let t = t.clamp(own[0] + h, own[1] - h);
        let d = curve.at(t).1;
        dot(sub(to(t + h), to(t - h)), d) / (2.0 * h * dot(d, d)) - LEFT
    };
    let clear = |t: f64| {
        if wide(local(t)) > 1e-3 {
            dot(sub(to(t), f.o), out)
        } else {
            // About a pole a length round the axis shrinks as one along the
            // profile does.
            left(t)
        }
    };
    let mut at = match &**curve {
        Curve::Spline(s) => s.breaks(own),
        _ => own.to_vec(),
    };
    let parts = (96 / at.len()).max(12);
    at = at
        .windows(2)
        .flat_map(|w| {
            let step = (w[1] - w[0]) / parts as f64;
            (0..parts).map(move |k| w[0] + step * k as f64)
        })
        .chain([own[1]])
        .collect();
    let mut stops: Vec<(f64, Option<V>)> = Vec::new();
    for t in changes(&clear, &at) {
        let p = f.local(to(t));
        stops.push((t, Some(along(f.o, f.z, p[2]))));
    }
    stops.extend(changes(&left, &at).into_iter().map(|t| (t, None)));
    stops.sort_by(|a, b| a.0.total_cmp(&b.0));
    let ends: Vec<f64> = std::iter::once(own[0])
        .chain(stops.iter().map(|stop| stop.0))
        .chain([own[1]])
        .collect();
    let least = 1e-7 * (own[1] - own[0]);
    let good: Vec<[f64; 2]> = ends
        .windows(2)
        .map(|w| [w[0], w[1]])
        .filter(|[a, b]| {
            let m = 0.5 * (a + b);
            b - a > least && clear(m) > 0.0 && left(m) > 0.0
        })
        .collect();
    if good.is_empty() {
        return Ok(Some(Moved::Gone));
    }
    let mut rings: Vec<(f64, Option<V>)> = stops
        .into_iter()
        .filter(|(t, _)| (0..2).any(|k| good.iter().any(|own| own[k].total_cmp(t).is_eq())))
        .collect();
    let mut strips = Vec::new();
    let one = good.len() == 1 && good[0].iter().zip(own).all(|(a, b)| (a - b).abs() <= least);
    for own_part in good {
        let edge = Edge {
            curve: Arc::new((**curve).clone()),
            range: own_part,
            ends: [0, 0],
            tol: 0.0,
        };
        let moved = shifted(&edge, &[], &|t| {
            let n = normal(t);
            std::array::from_fn(|k| n[k] * s)
        })?;
        let flat = |p: V| {
            let p = sub(p, f.o);
            [dot(p, out), dot(p, f.z)]
        };
        // On past the face, as far as it keeps off the axis and off itself.
        let free: [bool; 2] = std::array::from_fn(|k| {
            !whole && (own_part[k] - own[k]).abs() <= least && wide(local(own[k])) > 1e-6
        });
        let mut carried = (moved.clone(), own_part);
        let mut meets = Vec::new();
        for share in [1.0, 0.5, 0.25, 0.125, 0.0] {
            let mut long = own_part;
            for k in 0..2 {
                let speed = norm(moved.at(own_part[k]).1).max(1e-12);
                let by = if free[k] { beyond * share / speed } else { 0.0 };
                long[k] += if k == 0 { -by } else { by };
            }
            let longer = match &moved {
                Curve::Spline(s) => Curve::Spline(s.carried_to(long)),
                other => other.clone(),
            };
            let off = (0..=32).all(|i| {
                let t = long[0] + (long[1] - long[0]) * f64::from(i) / 32.0;
                (own_part[0]..=own_part[1]).contains(&t) || flat(longer.point(t))[0] > FIT
            });
            meets = meets_itself(&longer, long, whole && one, &flat);
            let inside = |t: &f64| *t >= own_part[0] && *t <= own_part[1];
            carried = (longer, long);
            if off && meets.iter().flatten().all(inside) {
                break;
            }
        }
        let (moved, long) = carried;
        // Between every two places that run into each other there is a ring.
        let breaks = between(&mut meets);
        rings.extend(breaks.iter().map(|t| (*t, None)));
        let mut stops = vec![long[0]];
        stops.extend(&breaks);
        stops.push(long[1]);
        for (k, pair) in stops.windows(2).enumerate() {
            // A little past a ring that parts it, so that the ring is inside.
            let mut range = [pair[0], pair[1]];
            for share in [0.1, 0.05, 0.02, 0.0] {
                let more = share * (pair[1] - pair[0]);
                range = [
                    if k > 0 { pair[0] - more } else { pair[0] },
                    if k + 2 < stops.len() {
                        pair[1] + more
                    } else {
                        pair[1]
                    },
                ];
                range = [range[0].max(long[0]), range[1].min(long[1])];
                let both = |m: &[f64; 2]| m.iter().all(|t| *t >= range[0] && *t <= range[1]);
                if !meets.iter().any(both) {
                    break;
                }
            }
            // Each has its own piece of the profile and no more: a reader of the
            // file would find the other piece as well where the two meet.
            let own = match &moved {
                Curve::Spline(s) if stops.len() > 2 => Curve::Spline(s.stretch(range)),
                other => other.clone(),
            };
            let surface = Surface::Revolution {
                curve: Profile::from(own),
                f: *f,
                range,
            };
            strips.push(all_round([pair[0], pair[1]], surface));
        }
    }
    if rings.is_empty() {
        let only = strips.pop().expect("one strip");
        let surface = Arc::try_unwrap(only.surface).expect("a surface of its own");
        return Ok(Some(Moved::To(surface)));
    }
    if whole {
        // The first and the last strip end where the profile closes.
        rings.push((own[0], None));
    }
    let lines = rings.into_iter().map(at_ring).collect();
    Ok(Some(Moved::Parts(Strips { lines, strips })))
}

/// A bit of a flat curve: its range, its box and its directions, as angles.
#[derive(Clone, Copy, Debug)]
struct Bit {
    range: [f64; 2],
    low: [f64; 2],
    high: [f64; 2],
    ways: [f64; 2],
}

impl Bit {
    /// A bit from the points that hold it, the first and the last its ends. Its
    /// directions are between those from each point to the next.
    fn of(range: [f64; 2], points: &[[f64; 2]]) -> Self {
        let (first, last) = (points[0], points[points.len() - 1]);
        let main = libm::atan2(last[1] - first[1], last[0] - first[0]);
        let mut ways = [main, main];
        for w in points.windows(2) {
            let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
            if d[0].hypot(d[1]) > 1e-13 {
                let way = main + libm::remainder(libm::atan2(d[1], d[0]) - main, TAU);
                ways = [ways[0].min(way), ways[1].max(way)];
            }
        }
        let over = |k: usize, pick: fn(f64, f64) -> f64| {
            let all = points.iter().map(|p| p[k]);
            all.reduce(pick).expect("a point")
        };
        Self {
            range,
            low: [over(0, f64::min), over(1, f64::min)],
            high: [over(0, f64::max), over(1, f64::max)],
            ways,
        }
    }

    fn size(&self) -> f64 {
        (self.high[0] - self.low[0]).hypot(self.high[1] - self.low[1])
    }

    fn meets(&self, other: &Self) -> bool {
        (0..2).all(|k| self.low[k] <= other.high[k] && other.low[k] <= self.high[k])
    }
}

/// The pairs of places at which a curve in a plane runs into itself. `flat`
/// gives a point's coordinates in the plane, and a `closed` curve ends where it
/// starts. Only a spline can: what is left of a circle or a line is one arc.
fn meets_itself(
    curve: &Curve,
    range: [f64; 2],
    closed: bool,
    flat: &dyn Fn(V) -> [f64; 2],
) -> Vec<[f64; 2]> {
    /// Pairs of bits to look at before what is left counts as a meeting.
    const MOST: usize = 40_000;
    /// The most that a bit turns, in radians, and the most bits.
    const TURN: f64 = 0.6;
    const BITS: usize = 4_000;
    let Curve::Spline(spline) = curve else {
        return Vec::new();
    };
    let whole = range[1] - range[0];
    let read = |own: [f64; 2]| {
        let net = pieces(curve, own).unwrap_or_default();
        let held = net.iter().flatten();
        let held = held.map(|c| flat([c[0] / c[3], c[1] / c[3], c[2] / c[3]]));
        let mut points: Vec<[f64; 2]> = held.collect();
        if points.is_empty() {
            points = own.map(|t| flat(curve.point(t))).to_vec();
        }
        Bit::of(own, &points)
    };
    let halves = |own: [f64; 2]| {
        let m = 0.5 * (own[0] + own[1]);
        [[own[0], m], [m, own[1]]].map(read)
    };
    let spans = spline.breaks(range);
    let mut stack: Vec<Bit> = spans.windows(2).map(|w| read([w[0], w[1]])).collect();
    stack.reverse();
    let mut bits: Vec<Bit> = Vec::new();
    while let Some(bit) = stack.pop() {
        let long = bit.range[1] - bit.range[0];
        if bit.ways[1] - bit.ways[0] > TURN && long > 1e-9 * whole && bits.len() < BITS {
            let [a, b] = halves(bit.range);
            stack.extend([b, a]);
        } else {
            bits.push(bit);
        }
    }
    let tiny = 1e-5 * bits.iter().map(Bit::size).sum::<f64>();
    let mut out: Vec<[f64; 2]> = Vec::new();
    let mut seen = 0;
    for i in 0..bits.len() {
        // The run from this bit on that goes one way.
        let (mut ways, mut last) = (bits[i].ways, i);
        for (j, bit) in bits.iter().enumerate().skip(i + 1) {
            let by = 0.5 * (ways[0] + ways[1] - bit.ways[0] - bit.ways[1]);
            let by = (by / TAU).round() * TAU;
            let next = [ways[0].min(bit.ways[0] + by), ways[1].max(bit.ways[1] + by)];
            if next[1] - next[0] > ONE_WAY {
                break;
            }
            (ways, last) = (next, j);
        }
        for other in &bits[last + 1..] {
            let mut pairs = vec![(bits[i], *other)];
            while let Some((a, b)) = pairs.pop() {
                if !a.meets(&b) {
                    continue;
                }
                seen += 1;
                if a.size().max(b.size()) > tiny && seen <= MOST {
                    if a.size() > b.size() {
                        pairs.extend(halves(a.range).map(|half| (half, b)));
                    } else {
                        pairs.extend(halves(b.range).map(|half| (a, half)));
                    }
                    continue;
                }
                // Neighbours share a point and nothing else.
                let joint = b.range[0] - a.range[1] <= 1e-9 * whole
                    || closed && a.range[0] - range[0] + range[1] - b.range[1] <= 1e-9 * whole;
                let at = [a, b].map(|bit| 0.5 * (bit.range[0] + bit.range[1]));
                let known = |m: &[f64; 2]| (0..2).all(|k| (m[k] - at[k]).abs() <= 1e-3 * whole);
                if !joint && !out.iter().any(known) {
                    out.push(at);
                }
            }
        }
    }
    out
}
