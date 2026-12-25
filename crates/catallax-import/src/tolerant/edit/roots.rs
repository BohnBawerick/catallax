//! Where a curve goes through a surface.

use catallax_numbers::{Decider, Refusal};

use super::geom::{Curve, Surface, dot, mul, norm, sub, unit};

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
/// middle, as a touch, and so does one that goes no deeper than `tol` and
/// comes back.
///
/// A signed distance changes no faster than the length of the path, so a
/// stretch is clear when its ends are farther from the surface than its
/// length reaches (Hart, "Sphere tracing", 1996, uses the same bound for a
/// ray). What is left is halved until the distance is smooth over it, which the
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
    let mut read = |t: f64| -> Reading {
        let (p, d) = curve.at(t);
        let foot = surface.foot(p, None);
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
    let mut stack: Vec<[Reading; 2]> = ends.windows(2).map(|w| [w[0], w[1]]).collect();
    stack.reverse();
    let mut flat: Vec<[f64; 2]> = Vec::new();
    let whole = range[1] - range[0];
    while let Some([a, b]) = stack.pop() {
        dec.charge_work(1)?;
        let m = read(0.5 * (a.t + b.t));
        let step = b.t - a.t;
        // The length of either half, with room for a speed that changes.
        let half = 0.55 * step * a.speed.max(m.speed).max(b.speed);
        // The sign says nothing here: past the border of a surface, and in its
        // tangent plane there, it is no more than rounding.
        let clear = |x: &Reading, y: &Reading| 0.5 * (x.signed.abs() + y.signed.abs() - half) > tol;
        if clear(&a, &m) && clear(&m, &b) {
            continue;
        }
        // The same bound says when all of a stretch is near.
        if m.signed.abs() + half <= 2.0 * tol {
            lie(&mut flat, a.t, b.t);
            continue;
        }
        // A short stretch that keeps to the surface lies on it. Along a border
        // of the surface the distance has no slope to say so.
        let on = |x: &Reading| x.signed.abs() <= 2.0 * tol;
        if 16.0 * step <= whole
            && on(&a)
            && on(&m)
            && on(&b)
            && on(&read(0.5 * (a.t + m.t)))
            && on(&read(0.5 * (m.t + b.t)))
        {
            lie(&mut flat, a.t, b.t);
            continue;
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
                    hits.push(Hit::at(turn.t, false));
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
        stack.push([m, b]);
        stack.push([a, m]);
    }
    hits.extend(flat.into_iter().map(Hit::along));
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
    use crate::tolerant::edit::geom::Frame;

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
