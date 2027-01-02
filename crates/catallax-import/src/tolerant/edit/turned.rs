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

/// The most that a profile leans from square to the axis at a pole, as a sine, for
/// the surface to be smooth there.
pub(super) const SMOOTH: f64 = 1e-4;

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
        Surface::Cone { .. } | Surface::Revolution { .. } => {
            return profile(face, rows, s, beyond);
        }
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

/// The line a cone is turned from, by the height, over what a face needs of it.
fn generator(
    face: &super::solid::Face,
    rows: &[Vec<V>],
    (f, r, slope): (&Frame, f64, f64),
) -> (Profile, [f64; 2]) {
    let line = Curve::Line {
        o: f.point([r, 0.0, 0.0]),
        d: f.vector([slope, 0.0, 1.0]),
    };
    // A face with the tip has it for the corner inside.
    let tip = (!face.points.is_empty()).then_some(-r / slope);
    let heights = rows.iter().flatten().map(|p| f.local(*p)[2]).chain(tip);
    let range = heights.fold([f64::INFINITY, f64::NEG_INFINITY], |[a, b], h| {
        [a.min(h), b.max(h)]
    });
    (Profile::from(line), range)
}

/// A curve turned about an axis, at the curve's own parameters: a cone where it
/// is a line that a cone was turned from ([`generator`]).
fn turned(curve: Curve, f: &Frame, out: V, range: [f64; 2]) -> Surface {
    if let Curve::Line { o, d } = &curve {
        let off = sub(*o, f.o);
        return Surface::Cone {
            f: Frame {
                o: along(f.o, f.z, dot(off, f.z)),
                x: out,
                y: cross(f.z, out),
                z: f.z,
            },
            r: dot(off, out),
            slope: dot(*d, out) / dot(*d, f.z),
        };
    }
    Surface::Revolution {
        curve: Profile::from(curve),
        f: *f,
        range,
    }
}

/// A face turned about an axis, a cone or from any other profile. `beyond` is
/// how far past the face the moved one goes on. What it is moved to has the
/// parameters of the face, so a place on the one names a place on the other.
fn profile(
    face: &super::solid::Face,
    rows: &[Vec<V>],
    s: f64,
    beyond: f64,
) -> Result<Option<Moved>, Refusal> {
    let line;
    let (curve, f, range) = match &*face.surface {
        Surface::Revolution { curve, f, range } => (curve, f, *range),
        Surface::Cone { f, r, slope } => {
            line = generator(face, rows, (f, *r, *slope));
            (&line.0, f, line.1)
        }
        _ => return Ok(None),
    };
    let local = |t: f64| f.local(curve.point(t));
    let steps =
        |[low, high]: [f64; 2]| (0..=64).map(move |k| low + (high - low) * f64::from(k) / 64.0);
    // The plane of the profile, by its point farthest from the axis.
    let wide = |l: V| l[0].hypot(l[1]);
    let far = steps(range).map(local);
    let far = far.max_by(|a, b| wide(*a).total_cmp(&wide(*b)));
    let far = far.expect("a point of the profile");
    let Some(x) = unit([far[0], far[1], 0.0]) else {
        return Ok(None);
    };
    let flat =
        |l: V| (l[1] * x[0] - l[0] * x[1]).abs() <= 1e-7 && l[0] * x[0] + l[1] * x[1] >= -1e-7;
    if !steps(range).all(|t| flat(local(t))) {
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
        own = range;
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
    // It is told by the share that is left of a length round the axis. At a pole
    // that is what it is beside it: a smooth one stays as far as the profile does
    // not turn back, and a sharp one is past the axis at once or never.
    let clear = |t: f64| {
        let t = if wide(local(t)) > 1e-6 {
            t
        } else {
            t.clamp(own[0] + h, own[1] - h)
        };
        dot(sub(to(t), f.o), out) / wide(local(t)).max(1e-12)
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
    // Whether the profile is not square to the axis where it ends on it. Moved
    // away from it, such an end is a ring.
    let sharp = |t: f64| unit(curve.at(t).1).is_none_or(|way| dot(way, f.z).abs() > SMOOTH);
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
            !whole
                && (own_part[k] - own[k]).abs() <= least
                && (wide(local(own[k])) > 1e-6 || sharp(own[k]))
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
            let surface = turned(own, f, out, range);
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
        catallax_numbers::tick();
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
                catallax_numbers::tick();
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

#[cfg(test)]
mod tests {
    use super::super::geom::Spline;
    use super::super::solid::Face;
    use super::*;

    /// A cone is the surface its line is turned to. Stated so, and with the line
    /// as a spline, it is parted at the same heights and moved to the same place.
    #[test]
    fn a_cone_is_moved_as_the_line_it_is_turned_from() {
        let f = Frame::new([3.0, -1.0, 2.0], [1.0, 2.0, -2.0], None).unwrap();
        let (r, slope) = (1.05, 1.0);
        let heights = [0.0, 0.3];
        let at = |h: f64| f.point([r + slope * h, 0.0, h]);
        let line = Spline {
            degree: 1,
            knots: vec![0.0, 0.0, 0.3, 0.3],
            controls: heights.map(at).to_vec(),
            weights: None,
            kept: Default::default(),
        };
        let stated = [
            Surface::Cone { f, r, slope },
            Surface::Revolution {
                curve: Profile::from(Curve::Spline(line)),
                f,
                range: heights,
            },
        ];
        let ring = |h: f64| {
            let turn = (0..12).map(|k| f64::from(k) * TAU / 12.0);
            let all = turn.map(|u| {
                let (s, c) = libm::sincos(u);
                f.point([(r + slope * h) * c, (r + slope * h) * s, h])
            });
            all.collect::<Vec<V>>()
        };
        let rows = heights.map(ring);
        for s in [0.4, -0.4, -1.0, -1.6, -2.5] {
            let told = stated.clone().map(|surface| {
                let face = Face {
                    surface: Arc::new(surface),
                    same: true,
                    loops: Vec::new(),
                    points: Vec::new(),
                    origins: Vec::new(),
                    tol: 0.0,
                    moved: 0.0,
                    body: 0,
                };
                let strip = |surface: &Surface, t: f64| surface.point([0.7, t]);
                match moved(&face, &rows, s, 1.0).unwrap().unwrap() {
                    Moved::To(surface) => vec![strip(&surface, 0.1), strip(&surface, 0.3)],
                    Moved::Gone => Vec::new(),
                    Moved::Parts(Strips { lines, strips }) => {
                        assert_eq!((lines.len(), strips.len()), (1, 1));
                        let (line, pole) = lines[0];
                        let pole = pole.expect("a point of the axis");
                        let end = strips[0].surface.point([0.7, line.at]);
                        assert!(norm(sub(end, pole)) < 1e-6, "{end:?} for {pole:?}");
                        vec![
                            pole,
                            f.point([0.0, 0.0, line.at]),
                            strip(&strips[0].surface, 0.3),
                        ]
                    }
                }
            });
            let [cone, spline] = &told;
            assert_eq!(cone.len(), spline.len(), "moved by {s}");
            for (p, q) in cone.iter().zip(spline) {
                assert!(norm(sub(*p, *q)) < 1e-6, "moved by {s}: {p:?} for {q:?}");
            }
        }
    }
}
