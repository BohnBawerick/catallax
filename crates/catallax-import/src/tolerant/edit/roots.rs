//! Where a curve goes through a surface.

use catallax_numbers::{Decider, Refusal};

use super::geom::{Curve, Surface, dist, dot, mul, norm, sub, unit};
use super::section::APART;

/// The work of one part read of a fitted surface while a stretch is bounded against it.
const PER_TRY: u64 = 32;

/// One meeting of a curve with a surface.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Hit {
    pub t: f64,
    /// Whether the curve changes sides there.
    pub through: bool,
    /// The stretch over which it stays within the tolerance, for a touch that
    /// was found as one. Both ends are `t` for any other meeting.
    pub over: [f64; 2],
}
impl Hit {
    fn at(t: f64, through: bool) -> Self {
        Self {
            t,
            through,
            over: [t; 2],
        }
    }
    fn along(over: [f64; 2]) -> Self {
        Self {
            t: 0.5 * (over[0] + over[1]),
            through: false,
            over,
        }
    }
    /// Whether the curve keeps to the surface over all of a range.
    pub fn covers(&self, range: [f64; 2]) -> bool {
        let slack = 1e-9 * (range[1] - range[0]);
        self.over[0] <= range[0] + slack && self.over[1] >= range[1] - slack
    }
}

/// What a curve reads of a surface at one parameter.
#[derive(Clone, Copy, Debug)]
struct Reading {
    t: f64,
    /// The signed distance and its slope over the parameter. A point on a
    /// border of the surface has no slope.
    signed: f64,
    slope: Option<f64>,
    speed: f64,
    /// How far the parameter may go before the distance can turn in a way that
    /// its value and slope here do not show.
    smooth: f64,
}

/// The meetings of a curve with a surface's whole extent, in order. A curve
/// that stays within `tol` of the surface over a stretch gives the stretch's
/// middle, as a touch, and so does one that comes no nearer than `tol` and
/// turns away, or goes through and comes back within the width of a corner.
///
/// A signed distance changes no faster than the length of the path, so a
/// stretch is clear when its ends are farther from the surface than its
/// length reaches (Hart, "Sphere tracing", 1996, uses the same bound for a
/// ray). The length is taken from above, by a bound on the curve's speed
/// ([`fastest`]) or on the length of its controls ([`longest`]): a speed
/// read at a few points says nothing of a curve of high degree between
/// them.
/// What is left is halved until the distance is smooth over it, which the
/// surface says ([`Surface::smooth_way`]), and the cubic through its ends, with
/// their slopes, also gives its middle; the cubic then says where the distance
/// turns. No size of a feature is assumed, so none is too small to find.
pub(crate) fn crossings(
    curve: &Curve,
    range: [f64; 2],
    surface: &Surface,
    tol: f64,
    dec: &mut Decider,
) -> Result<Vec<Hit>, Refusal> {
    crossings_known_to(curve, range, surface, tol, f64::INFINITY, dec)
}

/// [`crossings`] of an edge and a face of two bodies that are known to
/// `least`. A curve that goes into the surface by more than that and comes
/// back goes through it twice, where the two places are far enough apart for
/// two corners ([`APART`]): the faces beside the curve share two curves with
/// the surface there.
pub(crate) fn crossings_known_to(
    curve: &Curve,
    range: [f64; 2],
    surface: &Surface,
    tol: f64,
    least: f64,
    dec: &mut Decider,
) -> Result<Vec<Hit>, Refusal> {
    dec.charge_work(1)?;
    let mut hits: Vec<Hit> = Vec::new();
    if range[0] >= range[1] {
        return Ok(hits);
    }
    if let (Curve::Line { o, d }, Surface::Plane(f)) = (curve, surface) {
        let speed = dot(*d, f.z);
        let height = f.local(*o)[2];
        if speed.abs() > 1e-9 {
            // The part of the line within the tolerance.
            let (mid, half) = (-height / speed, (tol / speed).abs());
            if mid - half <= range[0] && mid + half >= range[1] {
                hits.push(Hit::along(range));
            } else if mid >= range[0] && mid <= range[1] {
                hits.push(Hit::at(mid, true));
            }
            return Ok(hits);
        }
        if height.abs() <= tol {
            hits.push(Hit::along(range));
        }
        return Ok(hits);
    }
    // The nearest point of the whole surface each time: a search that goes on
    // from the last foot stays on one turn of a thread.
    let mut last = None;
    let mut read = |t: f64| -> Reading {
        let (p, d) = curve.at(t);
        let foot = surface.foot_after(p, last);
        last = Some(foot.uv);
        // Beside a border the distance grows straight away from it.
        let normal = if foot.border {
            unit(sub(p, surface.point(foot.uv))).map(|n| mul(n, foot.signed.signum()))
        } else {
            Some(foot.normal)
        };
        Reading {
            t,
            signed: foot.signed,
            slope: normal.map(|n| dot(n, d)),
            speed: norm(d),
            smooth: surface.smooth_way(p, d, foot.uv),
        }
    };
    let starts = match curve {
        Curve::Spline(s) => s.breaks(range),
        Curve::Line { .. } => range.to_vec(),
        _ => (0..=4)
            .map(|k| range[0] + (range[1] - range[0]) * f64::from(k) / 4.0)
            .collect(),
    };
    let ends: Vec<Reading> = starts.into_iter().map(&mut read).collect();
    // Each stretch with the most its curve's speed is over it, where that
    // is known once for all its parts.
    let mut stack: Vec<([Reading; 2], Option<f64>)> = ends
        .windows(2)
        .map(|w| ([w[0], w[1]], fastest(curve, [w[0].t, w[1].t])))
        .collect();
    stack.reverse();
    let mut flat: Vec<[f64; 2]> = Vec::new();
    let whole = range[1] - range[0];
    while let Some(([a, b], fast)) = stack.pop() {
        dec.charge_work(1)?;
        let m = read(0.5 * (a.t + b.t));
        let step = b.t - a.t;
        // The length of each half, from above, and of the longer.
        let halves = match fast {
            Some(fast) => [0.5 * step * fast; 2],
            None => [longest(curve, [a.t, m.t]), longest(curve, [m.t, b.t])],
        };
        let half = halves[0].max(halves[1]);
        // The sign says nothing here: past the border of a surface, and in its
        // tangent plane there, it is no more than rounding.
        let clear = |x: &Reading, y: &Reading, long: f64| {
            0.5 * (x.signed.abs() + y.signed.abs() - long) > tol
        };
        if clear(&a, &m, halves[0]) && clear(&m, &b, halves[1]) {
            continue;
        }
        // The same bound says when all of a stretch is near.
        if m.signed.abs() + half <= 2.0 * tol {
            lie(&mut flat, a.t, b.t);
            continue;
        }
        // A short stretch that keeps to the surface lies on it. Along a border
        // of the surface the distance has no slope to say so. The stretch is
        // bounded all along, and the bound is no more than a tenth above what
        // the stretch reaches.
        let on = |x: &Reading| x.signed.abs() <= 2.0 * tol;
        if 16.0 * step <= whole && [&a, &m, &b].into_iter().all(on) {
            let enough = 2.2 * tol + 2e-9;
            let mut tries = 0;
            let gap = super::bound::curve_gap(curve, [a.t, b.t], surface, enough, &mut tries);
            dec.charge_work(PER_TRY * tries)?;
            if gap.is_some_and(|gap| gap <= enough) {
                lie(&mut flat, a.t, b.t);
                continue;
            }
        }
        // Shorter than the tolerance, a stretch has one side or none.
        let small = half.is_nan() || half <= 0.5 * tol;
        // Three readings speak for no more than the way over which the distance
        // is smooth: past the tip of a cone it may dip and come back.
        let smooth = step <= 2.0 * a.smooth.min(m.smooth).min(b.smooth);
        if let ([Some(da), Some(dm), Some(db)], true) = ([a.slope, m.slope, b.slope], smooth) {
            // The cubic's controls, and how far the middle is off it.
            let c = [
                a.signed,
                a.signed + da * step / 3.0,
                b.signed - db * step / 3.0,
                b.signed,
            ];
            let middle = (c[0] + 3.0 * c[1] + 3.0 * c[2] + c[3]) / 8.0;
            let lean = 1.5 * (b.signed - a.signed) - 0.25 * (da + db) * step;
            let off = 4.0 * (middle - m.signed).abs() + 0.5 * (lean - dm * step).abs();
            let least = c.iter().map(|x| x.abs()).fold(f64::INFINITY, f64::min);
            let most = c.iter().map(|x| x.abs()).fold(0.0, f64::max);
            if c.iter().all(|x| (*x > 0.0) == (c[0] > 0.0)) && least - off > tol {
                continue;
            }
            // Between one tolerance and two, near and clear are both right,
            // so a stretch at just the tolerance is decided too.
            if most + off <= 2.0 * tol {
                lie(&mut flat, a.t, b.t);
                continue;
            }
            let turns = [da, dm, db]
                .windows(2)
                .filter(|w| (w[0] > 0.0) != (w[1] > 0.0))
                .count();
            // The slope's own controls: it turns nowhere when all agree.
            let slopes = [c[1] - c[0], c[2] - c[1], c[3] - c[2]];
            let even = slopes.iter().all(|x| (*x > 0.0) == (da > 0.0));
            let fits = off <= 0.1 * slopes.iter().map(|x| x.abs()).fold(f64::INFINITY, f64::min);
            if turns == 0 && even && fits {
                hits.extend(change(&mut |t| read(t).signed, [a, b], tol));
                continue;
            }
            if turns == 1 && off <= 0.1 * tol.max(0.1 * (most - least)) {
                // One turn: the distance is steady on either side of it.
                let (mut low, mut high) = if (da > 0.0) == (dm > 0.0) {
                    (m, b)
                } else {
                    (a, m)
                };
                let rising = low.slope.is_some_and(|d| d > 0.0);
                let speed = a.speed.max(m.speed).max(b.speed);
                for _ in 0..60 {
                    if (high.t - low.t) * speed <= 1e-3 * tol {
                        break;
                    }
                    let next = read(0.5 * (low.t + high.t));
                    if next.slope.is_some_and(|d| d > 0.0) == rising {
                        low = next;
                    } else {
                        high = next;
                    }
                }
                let turn = read(0.5 * (low.t + high.t));
                let through = |x: &Reading| (x.signed > 0.0) != (turn.signed > 0.0);
                if turn.signed.abs() <= tol && through(&a) == through(&b) {
                    let twice = if through(&a) && turn.signed.abs() > least {
                        let first = change(&mut |t| read(t).signed, [a, turn], tol);
                        let second = change(&mut |t| read(t).signed, [turn, b], tol);
                        first
                            .zip(second)
                            .filter(|(x, y)| dist(curve.point(x.t), curve.point(y.t)) > 2.0 * APART)
                    } else {
                        None
                    };
                    match twice {
                        Some((first, second)) => hits.extend([first, second]),
                        None => hits.push(Hit::at(turn.t, false)),
                    }
                } else {
                    hits.extend(change(&mut |t| read(t).signed, [a, turn], tol));
                    hits.extend(change(&mut |t| read(t).signed, [turn, b], tol));
                }
                continue;
            }
        }
        if small {
            let changed = change(&mut |t| read(t).signed, [a, b], tol);
            if changed.is_none() && m.signed.abs() <= tol {
                lie(&mut flat, a.t, b.t);
            }
            hits.extend(changed);
            continue;
        }
        stack.push(([m, b], fast));
        stack.push(([a, m], fast));
    }
    for [from, to] in flat {
        // A stretch that keeps near the surface may still go through it, as
        // an edge does where a wall breaks through a bore by next to nothing.
        // Where it does, clear of rounding and at places far enough apart for
        // corners, those are the meetings, and the edge does not lie there.
        let whole = (from <= range[0] && to >= range[1]) || !least.is_finite();
        let told: Vec<Reading> = (0..=8)
            .filter(|_| !whole)
            .map(|k| read(from + (to - from) * f64::from(k) / 8.0))
            .filter(|reading| reading.signed.abs() > least)
            .collect();
        let through: Vec<Hit> = told
            .windows(2)
            .filter_map(|w| change(&mut |t| read(t).signed, [w[0], w[1]], tol))
            .collect();
        let apart = through
            .windows(2)
            .all(|w| dist(curve.point(w[0].t), curve.point(w[1].t)) > 2.0 * APART);
        if whole || through.is_empty() || !apart {
            hits.push(Hit::along([from, to]));
        } else {
            hits.extend(through);
        }
    }
    hits.sort_by(|a, b| a.t.total_cmp(&b.t));
    let speed = ends.iter().map(|r| r.speed).fold(0.0, f64::max);
    hits.dedup_by(|b, a| {
        let one = |hit: &Hit| hit.over[0] >= hit.over[1];
        let same = one(a) && one(b) && (b.t - a.t) * speed <= 1e-9;
        if same {
            // Two changes of side at one point are a touch.
            a.through ^= b.through;
        }
        same
    });
    Ok(hits)
}

/// The most the speed of a curve is over a part of it, from above, which
/// bounds the length of every piece of the part by its span of the parameter.
///
/// A line's speed is one value. A circle or an ellipse is never faster than
/// its longer half axis, and a hyperbola or a parabola is fastest at the end
/// farther from its vertex. A spline without weights, between two of its
/// knots, has a derivative that is a Bezier curve too, and stays in the hull
/// of that curve's controls: the differences of its own, times its degree
/// over the span. Past its ends a spline runs on straight at its end speed.
/// "None" for a spline with weights, whose pieces are bounded one by one
/// ([`longest`]).
fn fastest(curve: &Curve, [low, high]: [f64; 2]) -> Option<f64> {
    let ends = || norm(curve.at(low).1).max(norm(curve.at(high).1));
    Some(match curve {
        Curve::Line { d, .. } => norm(*d),
        Curve::Ellipse { a, b, .. } => a.abs().max(b.abs()),
        Curve::Hyperbola { .. } | Curve::Parabola { .. } => ends(),
        Curve::Spline(s) => {
            if s.weights.is_some() {
                return None;
            }
            let [from, to] = s.domain();
            let inside = [low.clamp(from, to), high.clamp(from, to)];
            if inside[0] >= inside[1] {
                return Some(ends());
            }
            let controls = s.piece(inside);
            let steps = controls
                .windows(2)
                .map(|w| dist([w[0][0], w[0][1], w[0][2]], [w[1][0], w[1][1], w[1][2]]));
            let hull = steps.fold(0.0, f64::max) * s.degree as f64 / (inside[1] - inside[0]);
            hull.max(ends())
        }
    })
}

/// The length of a part of a curve, from above.
///
/// A Bezier curve is no longer than its controls joined by straight lines. A
/// plane cuts the curve no more often than it cuts that polygon, and the
/// length of a path is the mean number of times the planes of space cut it
/// (the Cauchy-Crofton formula), so the polygon is the longer. Weights change
/// neither while they are positive. A line's length is exact, a conic is
/// taken as its rational pieces, and a spline's part must lie between two of
/// its knots; past its ends a spline runs on straight.
fn longest(curve: &Curve, [low, high]: [f64; 2]) -> f64 {
    let polygon = |piece: &[[f64; 4]]| -> f64 {
        // Without positive weights nothing holds the curve to its controls.
        if piece
            .iter()
            .any(|p| p[3].partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater))
        {
            return f64::INFINITY;
        }
        let at = |p: &[f64; 4]| [p[0] / p[3], p[1] / p[3], p[2] / p[3]];
        piece.windows(2).map(|w| dist(at(&w[0]), at(&w[1]))).sum()
    };
    match curve {
        Curve::Line { d, .. } => norm(*d) * (high - low),
        Curve::Spline(s) => {
            let [from, to] = s.domain();
            let inside = [low.clamp(from, to), high.clamp(from, to)];
            let before = norm(curve.at(low).1) * (inside[0] - low);
            let after = norm(curve.at(high).1) * (high - inside[1]);
            let own = if inside[0] < inside[1] {
                polygon(&s.piece(inside))
            } else {
                0.0
            };
            before + own + after
        }
        _ => super::bound::pieces(curve, [low, high]).map_or(f64::INFINITY, |pieces| {
            pieces.iter().map(|piece| polygon(piece)).sum()
        }),
    }
}

/// Adds a stretch that lies on the surface to the one before it.
fn lie(flat: &mut Vec<[f64; 2]>, from: f64, to: f64) {
    match flat.last_mut() {
        Some(last) if (from - last[1]).abs() <= 1e-12 * (1.0 + from.abs()) => last[1] = to,
        _ => flat.push([from, to]),
    }
}

/// The change of side between two readings with none or one between them.
fn change(value: &mut dyn FnMut(f64) -> f64, [a, b]: [Reading; 2], tol: f64) -> Option<Hit> {
    if (a.signed > 0.0) == (b.signed > 0.0) {
        return None;
    }
    cross_at(value, [a.t, b.t], [a.signed, b.signed], tol).map(|t| Hit::at(t, true))
}

/// A root between two values of opposite sign, by the Illinois rule with a
/// halving when it stalls. A change of side at a surface's border, where the
/// curve does not reach the surface, is none.
fn cross_at(
    value: &mut dyn FnMut(f64) -> f64,
    [mut a, mut b]: [f64; 2],
    [mut fa, mut fb]: [f64; 2],
    tol: f64,
) -> Option<f64> {
    if fa.abs() <= 0.0 {
        return Some(a);
    }
    if fb.abs() <= 0.0 {
        return Some(b);
    }
    let mut t = 0.5 * (a + b);
    for k in 0..80 {
        t = if k % 4 == 3 {
            0.5 * (a + b)
        } else {
            (a * fb - b * fa) / (fb - fa)
        };
        if !(t > a && t < b) {
            t = 0.5 * (a + b);
        }
        let ft = value(t);
        if ft.abs() < 1e-5 * tol || (b - a) <= 1e-15 * (1.0 + a.abs() + b.abs()) {
            break;
        }
        if (ft > 0.0) == (fa > 0.0) {
            a = t;
            fa = ft;
            fb *= 0.5;
        } else {
            b = t;
            fb = ft;
            fa *= 0.5;
        }
    }
    (value(t).abs() <= tol.max(1e-9)).then_some(t)
}

/// Where a curve that touches a surface is nearest to it: where its distance
/// turns, to the last digit. `over` is a stretch that a search found within
/// its tolerance. Such a stretch is as long as the tolerance lets it be, so its
/// middle is not the place, and it may lie wholly to one side of the place:
/// the search then goes on from the end that is nearer the surface, within the
/// curve's `range`. `None` where the distance turns nowhere near, or turns
/// farther from the surface than the stretch is.
pub(crate) fn turn_in(
    curve: &Curve,
    [mut a, mut b]: [f64; 2],
    range: [f64; 2],
    surface: &Surface,
) -> Option<f64> {
    // The distance and its slope along the curve.
    let read = |t: f64| {
        let (p, d) = curve.at(t);
        let foot = surface.foot(p, None);
        (foot.signed, dot(foot.normal, d))
    };
    let (mut first, mut last) = (read(a), read(b));
    // A touch is no farther from the surface than the stretch that found it.
    // An edge that goes through the surface at its end is within the tolerance
    // over a stretch too, and its distance turns only far from there.
    let most = first.0.abs().max(last.0.abs());
    let mut step = (b - a).max(1e-9 * (1.0 + a.abs()));
    for _ in 0..40 {
        if (first.1 > 0.0) != (last.1 > 0.0) {
            break;
        }
        // Towards where the curve comes nearer.
        let nearer = (last.0 > 0.0) != (last.1 > 0.0);
        if nearer && b < range[1] {
            (a, first) = (b, last);
            b = (b + step).min(range[1]);
            last = read(b);
        } else if !nearer && a > range[0] {
            (b, last) = (a, first);
            a = (a - step).max(range[0]);
            first = read(a);
        } else {
            return None;
        }
        step *= 2.0;
    }
    if (first.1 > 0.0) == (last.1 > 0.0) {
        return None;
    }
    for _ in 0..64 {
        let m = 0.5 * (a + b);
        if (read(m).1 > 0.0) == (first.1 > 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    let t = 0.5 * (a + b);
    (read(t).0.abs() <= most).then_some(t)
}

/// Whether a curve that meets a surface at `t` goes through it: before and
/// after, where it first leaves the tolerance, it is on different sides. A
/// curve that touches comes back to the side it came from, and one that lies
/// in the surface leaves on neither side, however a search reported the
/// meeting.
pub(crate) fn goes_through(
    curve: &Curve,
    t: f64,
    range: [f64; 2],
    surface: &Surface,
    tol: f64,
) -> bool {
    let speed = norm(curve.at(t).1).max(1e-12);
    let side = |way: f64| {
        let end = if way > 0.0 { range[1] } else { range[0] };
        let mut step = tol / speed;
        for _ in 0..80 {
            let at = t + way * step;
            let last = (at - end) * way >= 0.0;
            let signed = surface
                .foot(curve.point(if last { end } else { at }), None)
                .signed;
            if signed.abs() > tol {
                return Some(signed > 0.0);
            }
            if last {
                return None;
            }
            step *= 2.0;
        }
        None
    };
    matches!((side(-1.0), side(1.0)), (Some(before), Some(after)) if before != after)
}

/// A root of any function between two values of opposite sign.
pub(crate) fn bisect(
    value: &mut dyn FnMut(f64) -> Option<f64>,
    [mut a, mut b]: [f64; 2],
) -> Option<f64> {
    let (fa, fb) = (value(a)?, value(b)?);
    if (fa > 0.0) == (fb > 0.0) {
        return None;
    }
    for _ in 0..64 {
        let m = 0.5 * (a + b);
        if (value(m)? > 0.0) == (fa > 0.0) {
            a = m;
        } else {
            b = m;
        }
    }
    Some(0.5 * (a + b))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tolerant::edit::geom::{Frame, V};

    /// A straight edge that goes into a round wall by more than the two bodies
    /// are known to goes through it twice, however little that is: a few
    /// thousandths apart for a depth of a ten millionth.
    #[test]
    fn an_edge_that_dips_into_a_wall_goes_through_it_twice() {
        let dec = &mut Decider::default();
        let wall = Surface::Cylinder {
            f: Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap(),
            r: 3.0,
        };
        let edge = |deep: f64| Curve::Line {
            o: [3.0 - deep, -1.0, 0.0],
            d: [0.0, 1.0, 0.0],
        };
        for deep in [1e-4, 1e-6, 1e-7] {
            let hits = crossings_known_to(&edge(deep), [0.0, 2.0], &wall, 1e-6, 5e-8, dec).unwrap();
            let through: Vec<f64> = hits.iter().filter(|h| h.through).map(|h| h.t).collect();
            assert_eq!(through.len(), 2, "{deep:e}: {hits:?}");
            // Half the way between them is where the edge leaves the wall, as
            // near as corners are joined.
            let half = (9.0 - (3.0 - deep) * (3.0 - deep)).sqrt();
            assert!(
                (through[0] - (1.0 - half)).abs() < 1e-6,
                "{deep:e}: {through:?}"
            );
            assert!(
                (through[1] - (1.0 + half)).abs() < 1e-6,
                "{deep:e}: {through:?}"
            );
        }
    }

    /// A curve of high degree may run fast between the places it is read at.
    /// One span of degree five that starts and ends two millimetres over a
    /// wall, and dips a twentieth under it in between, goes through it twice.
    #[test]
    fn a_dip_between_readings_of_a_curve_of_high_degree_is_found() {
        let dec = &mut Decider::default();
        let wall = Surface::Plane(Frame::new([0.0; 3], [0.0, 1.0, 0.0], None).unwrap());
        let heights = [2.281, 2.247, 1.138, -3.126, 1.65, 1.856];
        let mut knots = vec![0.0; 6];
        knots.extend([1.0; 6]);
        let edge = Curve::Spline(crate::tolerant::edit::geom::Spline {
            degree: 5,
            knots,
            controls: (0..6).map(|i| [0.01 * i as f64, heights[i], 0.0]).collect(),
            weights: None,
            kept: Default::default(),
        });
        let hits = crossings(&edge, [0.0, 1.0], &wall, 1e-6, dec).unwrap();
        let through: Vec<f64> = hits.iter().filter(|h| h.through).map(|h| h.t).collect();
        assert_eq!(through.len(), 2, "{hits:?}");
        assert!((through[0] - 0.544).abs() < 2e-3, "{through:?}");
        assert!((through[1] - 0.647).abs() < 2e-3, "{through:?}");
        // The bound is no shorter than the curve, and exact for a line.
        let chords: f64 = (0..1000)
            .map(|k| {
                let at = |k: i32| edge.point(f64::from(k) / 1000.0);
                dist(at(k), at(k + 1))
            })
            .sum();
        assert!(longest(&edge, [0.0, 1.0]) >= chords);
        assert!(fastest(&edge, [0.0, 1.0]).unwrap() >= chords);
        assert!(longest(&edge, [0.25, 0.5]) + longest(&edge, [0.5, 1.0]) >= 0.75 * chords);
    }

    /// A circle that touches a wall, or lies in it, does not go through it,
    /// and one that dips a little under it does, at both places.
    #[test]
    fn a_touch_does_not_go_through() {
        let wall = Surface::Plane(Frame::new([0.0; 3], [0.0, 1.0, 0.0], None).unwrap());
        let circle = |height: f64, axis: V| {
            Curve::circle(
                Frame::new([0.0, height, 0.0], axis, Some([1.0, 0.0, 0.0])).unwrap(),
                3.0,
            )
        };
        let whole = [0.0, 2.0 * std::f64::consts::PI];
        let low = 1.5 * std::f64::consts::PI;
        let tol = 1e-6;
        let upright = [0.0, 0.0, 1.0];
        for near in [low - 5e-4, low, low + 5e-4] {
            assert!(!goes_through(
                &circle(3.0, upright),
                near,
                whole,
                &wall,
                tol
            ));
        }
        assert!(!goes_through(
            &circle(0.0, [0.0, 1.0, 0.0]),
            1.0,
            whole,
            &wall,
            tol
        ));
        let dipped = circle(3.0 - 1e-4, upright);
        let hits = crossings(&dipped, whole, &wall, tol, &mut Decider::default()).unwrap();
        assert_eq!(hits.len(), 2, "{hits:?}");
        for hit in hits {
            assert!(goes_through(&dipped, hit.t, whole, &wall, tol), "{hit:?}");
        }
    }

    /// The corner of a rim that touches a wall is where the rim is nearest,
    /// wherever in the stretch the search stopped. An edge that goes through a
    /// wall at its end has no such place: its distance turns far away, and the
    /// corner stays where the edge meets the wall.
    #[test]
    fn a_touch_is_where_the_edge_is_nearest() {
        let wall = Surface::Plane(Frame::new([0.0; 3], [0.0, 1.0, 0.0], None).unwrap());
        // A circle of radius 3 in the plane z = 0 that touches the wall y = 0
        // at x = 0, at the parameter where its y is least.
        let frame = Frame::new([0.0, 3.0, 0.0], [0.0, 0.0, 1.0], Some([1.0, 0.0, 0.0])).unwrap();
        let rim = Curve::circle(frame, 3.0);
        let low = 1.5 * std::f64::consts::PI;
        let whole = [0.0, 2.0 * std::f64::consts::PI];
        // Stretches a search could report: round the place, and to one side.
        for over in [[low - 1e-3, low + 2e-3], [low + 4e-4, low + 1e-3]] {
            let t = turn_in(&rim, over, whole, &wall).unwrap();
            assert!((t - low).abs() < 1e-7, "{over:?}: {t}");
        }
        // A lobe that starts just under a wall and goes through it: its
        // distance turns only at the top of the lobe, far from the wall.
        let lobe = Curve::Spline(crate::tolerant::edit::geom::Spline {
            degree: 2,
            knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            controls: vec![[0.0, 0.0, 0.0], [1.0, 0.4, 0.0], [2.0, 0.0, 0.0]],
            weights: None,
            kept: Default::default(),
        });
        let above = Surface::Plane(Frame::new([0.0, 1e-9, 0.0], [0.0, 1.0, 0.0], None).unwrap());
        assert_eq!(turn_in(&lobe, [0.0, 1e-9], [0.0, 1.0], &above), None);
    }

    /// An edge that leaves a wall between every two places a search reads it at
    /// does not lie in the wall: sixteen spans, each on the wall at its ends,
    /// its middle and its quarters, and ten tolerances off in between.
    #[test]
    fn an_edge_that_leaves_a_wall_between_readings_does_not_lie_in_it() {
        use crate::tolerant::edit::geom::Spline;
        // s (s - 1/4) (s - 1/2) (s - 3/4) (s - 1), in powers of s.
        let mut powers = vec![1.0];
        for root in [0.0, 0.25, 0.5, 0.75, 1.0] {
            let mut next = vec![0.0; powers.len() + 1];
            for (k, c) in powers.iter().enumerate() {
                next[k + 1] += c;
                next[k] -= root * c;
            }
            powers = next;
        }
        let choose =
            |n: usize, k: usize| (0..k).fold(1.0, |c, i| c * (n - i) as f64 / (i + 1) as f64);
        // The same as the controls of one Bezier piece.
        let heights: Vec<f64> = (0..=5)
            .map(|i| {
                (0..=i)
                    .map(|k| choose(i, k) / choose(5, k) * powers[k])
                    .sum::<f64>()
            })
            .collect();
        let tol = 1e-7;
        // The polynomial reaches 0.0035, so this is ten tolerances.
        let scale = 10.0 * tol / 0.003_5;
        let (mut knots, mut controls) = (vec![0.0; 6], Vec::new());
        for span in 0..16 {
            for (i, h) in heights.iter().enumerate().skip(usize::from(span > 0)) {
                controls.push([f64::from(span) + i as f64 / 5.0, scale * h, 3.0]);
            }
            knots.extend([f64::from(span) + 1.0; 5]);
        }
        knots.push(16.0);
        let edge = Curve::Spline(Spline {
            degree: 5,
            knots,
            controls,
            weights: None,
            kept: Default::default(),
        });
        let wall = Surface::Plane(Frame::new([0.0; 3], [0.0, 1.0, 0.0], None).unwrap());
        let range = [0.0, 16.0];
        let far = (0..=1600)
            .map(|k| {
                wall.foot(edge.point(f64::from(k) / 100.0), None)
                    .signed
                    .abs()
            })
            .fold(0.0, f64::max);
        assert!(far > 9.0 * tol, "{far}");
        // The same wall written as a spline.
        let flat = Surface::Patch(crate::tolerant::edit::geom::Patch {
            degree: [1, 1],
            knots: [vec![0.0, 0.0, 1.0, 1.0], vec![0.0, 0.0, 1.0, 1.0]],
            controls: vec![
                vec![[-1.0, 0.0, 9.0], [17.0, 0.0, 9.0]],
                vec![[-1.0, 0.0, -9.0], [17.0, 0.0, -9.0]],
            ],
            weights: None,
            samples: Default::default(),
        });
        for wall in [wall, flat] {
            let hits = crossings(&edge, range, &wall, tol, &mut Decider::default()).unwrap();
            assert!(hits.iter().all(|hit| !hit.covers(range)), "{hits:?}");
            assert!(
                hits.iter().filter(|hit| hit.through).count() >= 16,
                "{hits:?}"
            );
        }
    }

    /// A line that dips into a cone for a seventh of a millimetre just below
    /// its tip, in a stretch of five millimetres.
    #[test]
    fn a_dip_beside_a_tip_is_found() {
        let f = Frame {
            o: [
                5.001_859_523_017_512_5,
                -1.685_493_670_320_277_2,
                3.000_000_000_220_685_7,
            ],
            x: [1.0, 0.0, 0.0],
            y: [0.0, -1.0, 0.0],
            z: [0.0, 0.0, -1.0],
        };
        let cone = Surface::Cone {
            f,
            r: 0.0,
            slope: 0.739_971_688_275_608_8,
        };
        let d = [
            -0.602_993_007_832_783_4,
            0.789_964_914_270_822_3,
            -0.959_014_150_624_267_5,
        ];
        let line = Curve::Line {
            o: [
                4.626_863_070_846_252,
                -1.369_296_087_318_877_3,
                2.431_546_121_535_716_6,
            ],
            d: unit(d).unwrap(),
        };
        let dec = &mut Decider::default();
        let near = [-0.818_628_919_595_503_8, 4.348_581_396_453_603];
        for range in [near, [-0.818_6, 40.0], [-9.0, 4.0]] {
            let hits = crossings(&line, range, &cone, 1e-7, dec).unwrap();
            let below = hits.iter().filter(|hit| hit.t > -0.8);
            assert_eq!(below.filter(|hit| hit.through).count(), 2, "{hits:?}");
        }
    }
}
