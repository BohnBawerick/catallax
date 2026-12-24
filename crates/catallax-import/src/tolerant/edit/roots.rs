//! Where a curve goes through a surface.

use super::geom::{Curve, Surface, V, dist, dot};

/// One meeting of a curve with a surface.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Hit {
    pub t: f64,
    /// Whether the curve changes sides there.
    pub through: bool,
}

/// The meetings of a curve with a surface's whole extent, in order. A curve
/// that stays within `tol` of the surface over a stretch gives the stretch's
/// middle, as a touch.
pub(crate) fn crossings(curve: &Curve, range: [f64; 2], surface: &Surface, tol: f64) -> Vec<Hit> {
    let mut hits: Vec<Hit> = Vec::new();
    if range[0] >= range[1] {
        return hits;
    }
    if let (Curve::Line { o, d }, Surface::Plane(f)) = (curve, surface) {
        let speed = dot(*d, f.z);
        let height = f.local(*o)[2];
        if speed.abs() > 1e-9 {
            let t = -height / speed;
            if t >= range[0] && t <= range[1] {
                hits.push(Hit { t, through: true });
            }
            return hits;
        }
        if height.abs() <= tol {
            hits.push(Hit {
                t: 0.5 * (range[0] + range[1]),
                through: false,
            });
        }
        return hits;
    }
    let mut seed = None;
    let patch = matches!(surface, Surface::Patch(_));
    let mut signed = |t: f64| -> (f64, V) {
        let p = curve.point(t);
        let foot = surface.foot(p, if patch { seed } else { None });
        if patch && !foot.border {
            seed = Some(foot.uv);
        } else {
            seed = None;
        }
        (foot.signed, p)
    };
    let whole = {
        let mut length = 0.0;
        let mut last = curve.point(range[0]);
        for k in 1..=16 {
            let p = curve.point(range[0] + (range[1] - range[0]) * f64::from(k) / 16.0);
            length += dist(p, last);
            last = p;
        }
        length
    };
    // Leaves as small as this are read for a change of side; a stretch whose
    // middle is farther from the surface than its length reaches is clear.
    let leaf = (whole / 64.0).max(1e-9);
    let mut leaves: Vec<([f64; 2], [f64; 2])> = Vec::new();
    let first = signed(range[0]).0;
    let last = signed(range[1]).0;
    let mut stack = vec![(range, [first, last], whole)];
    while let Some((span, ends, length)) = stack.pop() {
        let m = 0.5 * (span[0] + span[1]);
        let (at, _) = signed(m);
        let reach = 0.75 * length + tol;
        if at.abs() > reach
            && ends[0].abs() > 0.0
            && ends[1].abs() > 0.0
            && at.signum().total_cmp(&ends[0].signum()).is_eq()
            && at.signum().total_cmp(&ends[1].signum()).is_eq()
        {
            continue;
        }
        if length <= leaf {
            leaves.push((span, ends));
            continue;
        }
        stack.push(([m, span[1]], [at, ends[1]], 0.5 * length));
        stack.push(([span[0], m], [ends[0], at], 0.5 * length));
    }
    let mut flat: Option<[f64; 2]> = None;
    for (span, ends) in leaves {
        let m = 0.5 * (span[0] + span[1]);
        let (at, _) = signed(m);
        if at.abs() <= tol && ends[0].abs() <= tol && ends[1].abs() <= tol {
            flat = Some(match flat {
                Some([a, b]) if span[0] - b <= 1e-12 * (1.0 + b.abs()) => [a, span[1]],
                Some([a, b]) => {
                    hits.push(Hit {
                        t: 0.5 * (a + b),
                        through: false,
                    });
                    span
                }
                None => span,
            });
            continue;
        }
        let sides = [ends[0], at, ends[1]];
        let points = [span[0], m, span[1]];
        let mut changed = false;
        for k in 0..2 {
            if (sides[k] > 0.0) != (sides[k + 1] > 0.0) {
                changed = true;
                if let Some(t) = cross_at(
                    &mut |t| signed(t).0,
                    [points[k], points[k + 1]],
                    [sides[k], sides[k + 1]],
                    tol,
                ) {
                    hits.push(Hit { t, through: true });
                }
            }
        }
        if changed {
            continue;
        }
        // No change of side: the nearest approach may still touch, or go
        // through and back.
        let sign = if at > 0.0 { 1.0 } else { -1.0 };
        if at.abs() <= ends[0].abs() && at.abs() <= ends[1].abs() {
            let (mut a, mut b) = (span[0], span[1]);
            for _ in 0..44 {
                let (c, d) = (b - 0.618_034 * (b - a), a + 0.618_034 * (b - a));
                if sign * signed(c).0 < sign * signed(d).0 {
                    b = d;
                } else {
                    a = c;
                }
            }
            let t = 0.5 * (a + b);
            let low = signed(t).0;
            if sign * low < -1e-9 {
                for (a, b, fa, fb) in [(span[0], t, ends[0], low), (t, span[1], low, ends[1])] {
                    if let Some(t) = cross_at(&mut |t| signed(t).0, [a, b], [fa, fb], tol) {
                        hits.push(Hit { t, through: true });
                    }
                }
            } else if low.abs() <= tol {
                hits.push(Hit { t, through: false });
            }
        }
    }
    if let Some([a, b]) = flat {
        hits.push(Hit {
            t: 0.5 * (a + b),
            through: false,
        });
    }
    hits.sort_by(|a, b| a.t.total_cmp(&b.t));
    let speed = whole / (range[1] - range[0]);
    hits.dedup_by(|b, a| {
        let same = (b.t - a.t) * speed <= 1e-9;
        if same {
            // Two readings of one crossing at a leaf's end.
            a.through |= b.through;
        }
        same
    });
    hits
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
        if ft.abs() < 1e-14 || (b - a) <= 1e-15 * (1.0 + a.abs() + b.abs()) {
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
