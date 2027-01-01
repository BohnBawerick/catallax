//! The patch that closes three strips of continuous curvature at a corner
//! between three planes square to each other (RECIPE.md section 4.5.3).
//!
//! With the ball's centre as origin, its radius as unit and the directions to
//! its three touches as axes, each strip ends on a quintic from one touch to
//! the next. Sliding one of two such sections along the other from their shared
//! touch gives a surface for each touch. All three are graphs over the plane
//! square to (1, 1, 1), and the patch is the graph of their mean, each height
//! weighted by the fourth power of how far the other two surfaces there lie
//! along that touch's axis. It is fitted by a spline and checked against this.

use super::geom::{Patch, Surface, V, add, dot, mul};
use super::strip::FIT;

const DEGREE: usize = 5;

/// The part of a section's setback in its middle controls, at a right angle and
/// a fullness of one.
fn step(fullness: f64) -> f64 {
    let sine = 0.5f64.sqrt();
    6.0 * fullness * sine / (5.0 * (1.0 + 2.0 * sine))
}

/// The value and slope of the quintic with controls 0, l, 2l, 1, 1, 1.
fn beta(l: f64, s: f64) -> [f64; 2] {
    let controls = [0.0, l, 2.0 * l, 1.0, 1.0, 1.0];
    let at = |mut row: Vec<f64>| {
        while row.len() > 1 {
            row = row.windows(2).map(|w| w[0] + (w[1] - w[0]) * s).collect();
        }
        row[0]
    };
    let slopes = controls.windows(2).map(|w| 5.0 * (w[1] - w[0])).collect();
    [at(controls.to_vec()), at(slopes)]
}

/// The plane square to (1, 1, 1): its two directions and the way out of it.
fn frame() -> [V; 3] {
    let (a, b, c) = (0.5f64.sqrt(), (1.0f64 / 6.0).sqrt(), (1.0f64 / 3.0).sqrt());
    [[a, -a, 0.0], [b, b, -2.0 * b], [c, c, c]]
}

/// A point of the surface of the touch on one axis, with its slopes. The
/// surface is the sum of the sections to the two other touches less the touch.
fn sweep(l: f64, axis: usize, [s, t]: [f64; 2]) -> [V; 3] {
    let (next, last) = ((axis + 1) % 3, (axis + 2) % 3);
    let ([a, da], [b, db]) = (beta(l, 1.0 - s), beta(l, s));
    let ([c, dc], [d, dd]) = (beta(l, 1.0 - t), beta(l, t));
    let mut point = [0.0; 3];
    let mut by_s = [0.0; 3];
    let mut by_t = [0.0; 3];
    point[axis] = a + c - 1.0;
    point[next] = b;
    point[last] = d;
    by_s[axis] = -da;
    by_s[next] = db;
    by_t[axis] = -dc;
    by_t[last] = dd;
    [point, by_s, by_t]
}

/// The point of a touch's surface over a place of the plane.
fn over(l: f64, axis: usize, at: [f64; 2]) -> Option<V> {
    let [u, w, _] = frame();
    for start in [[0.5, 0.5], [0.15, 0.15], [0.85, 0.15], [0.15, 0.85]] {
        let mut x: [f64; 2] = start;
        for _ in 0..60 {
            let [p, ds, dt] = sweep(l, axis, x);
            let off = [dot(u, p) - at[0], dot(w, p) - at[1]];
            let [a, b, c, d] = [dot(u, ds), dot(u, dt), dot(w, ds), dot(w, dt)];
            if off[0].hypot(off[1]) < 1e-12 {
                return Some(p);
            }
            let det = a * d - b * c;
            if det.abs() < 1e-14 {
                break;
            }
            let step = [
                (off[0] * d - off[1] * b) / det,
                (off[1] * a - off[0] * c) / det,
            ];
            // No step longer than a quarter of a section.
            let long = step[0].abs().max(step[1].abs());
            let share = (0.25 / long).min(1.0);
            x = [x[0] - share * step[0], x[1] - share * step[1]];
        }
    }
    None
}

/// The patch's height over a place of the plane.
fn height(l: f64, at: [f64; 2]) -> Option<f64> {
    let [_, _, n] = frame();
    let points = [over(l, 0, at)?, over(l, 1, at)?, over(l, 2, at)?];
    let (mut sum, mut all) = (0.0, 0.0);
    for (axis, point) in points.iter().enumerate() {
        let (b, c) = ((axis + 1) % 3, (axis + 2) % 3);
        let m = 0.5 * (points[b][axis] + points[c][axis]);
        let weight = m * m * m * m;
        sum += weight * dot(n, *point);
        all += weight;
    }
    (all > 0.0).then(|| sum / all)
}

/// A point of the section from one axis's touch to the next.
fn section(l: f64, axis: usize, s: f64) -> V {
    let mut p = [0.0; 3];
    p[axis] = beta(l, 1.0 - s)[0];
    p[(axis + 1) % 3] = beta(l, s)[0];
    p
}

/// The B-splines of degree five that are not zero at a place, and the first's
/// index, on even knots from `low` to `high`.
fn basis(low: f64, high: f64, spans: usize, x: f64) -> (usize, [f64; DEGREE + 1]) {
    let width = (high - low) / spans as f64;
    let span = (((x - low) / width).floor().max(0.0) as usize).min(spans - 1);
    let knot = |i: isize| low + width * i.clamp(0, spans as isize) as f64;
    let mut values = [0.0; DEGREE + 1];
    let (mut left, mut right) = ([0.0; DEGREE + 1], [0.0; DEGREE + 1]);
    values[0] = 1.0;
    for j in 1..=DEGREE {
        left[j] = x - knot(span as isize + 1 - j as isize);
        right[j] = knot(span as isize + j as isize) - x;
        let mut saved = 0.0;
        for r in 0..j {
            let share = values[r] / (right[r + 1] + left[j - r]);
            values[r] = saved + right[r + 1] * share;
            saved = left[j - r] * share;
        }
        values[j] = saved;
    }
    (span, values)
}

fn knots(low: f64, high: f64, spans: usize) -> Vec<f64> {
    let mut out = vec![low; DEGREE];
    out.extend((0..=spans).map(|i| low + (high - low) * i as f64 / spans as f64));
    out.extend([high; DEGREE]);
    out
}

/// Solves a symmetric positive system in place, by Cholesky's factor.
fn solve(matrix: &mut [f64], rhs: &mut [f64]) -> Option<()> {
    let n = rhs.len();
    for j in 0..n {
        let mut pivot = matrix[j * n + j];
        for k in 0..j {
            pivot -= matrix[j * n + k] * matrix[j * n + k];
        }
        if pivot <= 0.0 {
            return None;
        }
        let pivot = pivot.sqrt();
        matrix[j * n + j] = pivot;
        for i in j + 1..n {
            let mut value = matrix[i * n + j];
            for k in 0..j {
                value -= matrix[i * n + k] * matrix[j * n + k];
            }
            matrix[i * n + j] = value / pivot;
        }
    }
    for i in 0..n {
        for k in 0..i {
            rhs[i] -= matrix[i * n + k] * rhs[k];
        }
        rhs[i] /= matrix[i * n + i];
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            rhs[i] -= matrix[k * n + i] * rhs[k];
        }
        rhs[i] /= matrix[i * n + i];
    }
    Some(())
}

/// The patch for a ball whose touches lie along three unit directions square to
/// each other from its centre. `None` where they are not square, or the fit
/// misses the definition.
pub(super) fn square(centre: V, axes: [V; 3], radius: f64, fullness: f64) -> Option<Surface> {
    for i in 0..3 {
        if dot(axes[i], axes[(i + 1) % 3]).abs() > 1e-9 {
            return None;
        }
    }
    let l = step(fullness);
    let [u, w, n] = frame();
    let flat = |p: V| [dot(u, p), dot(w, p)];
    // The sections as they lie over the plane, and the box round them.
    let outline: Vec<[f64; 2]> = (0..3)
        .flat_map(|axis| (0..120).map(move |i| flat(section(l, axis, f64::from(i) / 120.0))))
        .collect();
    let bound = |k: usize, pick: fn(f64, f64) -> f64, from: f64| {
        outline.iter().map(|p| p[k]).fold(from, pick)
    };
    let low = [0, 1].map(|k| bound(k, f64::min, f64::MAX) - 0.03);
    let high = [0, 1].map(|k| bound(k, f64::max, f64::MIN) + 0.03);
    // Whether a place is inside the outline or close to it.
    let near = |at: [f64; 2]| {
        let mut inside = false;
        let mut close = false;
        for i in 0..outline.len() {
            let (a, b) = (outline[i], outline[(i + 1) % outline.len()]);
            if (a[1] > at[1]) != (b[1] > at[1])
                && at[0] < a[0] + (at[1] - a[1]) / (b[1] - a[1]) * (b[0] - a[0])
            {
                inside = !inside;
            }
            close |= (a[0] - at[0]).hypot(a[1] - at[1]) < 0.04;
        }
        inside || close
    };
    let mut samples: Vec<([f64; 2], f64, f64)> = Vec::new();
    for axis in 0..3 {
        for i in 0..=160 {
            let p = section(l, axis, f64::from(i) / 160.0);
            samples.push((flat(p), dot(n, p), 300.0));
        }
    }
    for i in 0..=56 {
        for j in 0..=56 {
            let at = [
                low[0] + (high[0] - low[0]) * f64::from(i) / 56.0,
                low[1] + (high[1] - low[1]) * f64::from(j) / 56.0,
            ];
            if near(at)
                && let Some(h) = height(l, at)
            {
                samples.push((at, h, 1.0));
            }
        }
    }
    for spans in [10usize, 18, 28] {
        let side = spans + DEGREE;
        let size = side * side;
        let mut matrix = vec![0.0; size * size];
        let mut rhs = vec![0.0; size];
        for (at, h, weight) in &samples {
            let (i, x) = basis(low[0], high[0], spans, at[0]);
            let (j, y) = basis(low[1], high[1], spans, at[1]);
            let row: Vec<(usize, f64)> = (0..=DEGREE)
                .flat_map(|a| (0..=DEGREE).map(move |b| (a, b)))
                .map(|(a, b)| ((i + a) * side + j + b, x[a] * y[b]))
                .collect();
            let square = weight * weight;
            for (p, value) in &row {
                rhs[*p] += square * value * h;
                for (q, other) in &row {
                    matrix[p * size + q] += square * value * other;
                }
            }
        }
        // Controls that no sample holds go on smoothly from those beside them.
        const EASE: f64 = 1e-7;
        for i in 0..side {
            for j in 0..side {
                for (di, dj) in [(1, 0), (0, 1)] {
                    if i + 2 * di >= side || j + 2 * dj >= side {
                        continue;
                    }
                    let row = [0, 1, 2].map(|k| (i + k * di) * side + j + k * dj);
                    for (p, a) in row.iter().zip([1.0, -2.0, 1.0]) {
                        for (q, b) in row.iter().zip([1.0, -2.0, 1.0]) {
                            matrix[p * size + q] += EASE * a * b;
                        }
                    }
                }
            }
        }
        solve(&mut matrix, &mut rhs)?;
        let value = |at: [f64; 2]| {
            let (i, x) = basis(low[0], high[0], spans, at[0]);
            let (j, y) = basis(low[1], high[1], spans, at[1]);
            let mut sum = 0.0;
            for a in 0..=DEGREE {
                for b in 0..=DEGREE {
                    sum += x[a] * y[b] * rhs[(i + a) * side + j + b];
                }
            }
            sum
        };
        // Along the sections, which the strips share, and loosely elsewhere:
        // nothing else meets the patch there.
        let holds = (0..3).all(|axis| {
            (0..=397).all(|i| {
                let p = section(l, axis, f64::from(i) / 397.0);
                radius * (value(flat(p)) - dot(n, p)).abs() <= FIT
            })
        }) && samples
            .iter()
            .all(|(at, h, _)| radius * (value(*at) - h).abs() <= 500.0 * FIT);
        if !holds {
            continue;
        }
        let knots = [knots(low[0], high[0], spans), knots(low[1], high[1], spans)];
        // A control's place in the plane is the mean of its knots.
        let place = |k: usize, i: usize| {
            knots[k][i + 1..i + 1 + DEGREE].iter().sum::<f64>() / DEGREE as f64
        };
        let world = |p: V| {
            let out = (0..3).fold([0.0; 3], |sum, k| add(sum, mul(axes[k], p[k])));
            add(centre, mul(out, radius))
        };
        let controls = (0..side)
            .map(|i| {
                (0..side)
                    .map(|j| {
                        let flat = add(mul(u, place(0, i)), mul(w, place(1, j)));
                        world(add(flat, mul(n, rhs[i * side + j])))
                    })
                    .collect()
            })
            .collect();
        return Some(Surface::Patch(Patch {
            degree: [DEGREE; 2],
            knots,
            controls,
            weights: None,
            samples: Default::default(),
        }));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_patch_ends_on_the_three_sections() {
        let axes = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        for fullness in [0.6, 1.0, 1.25] {
            let surface = square([0.0; 3], axes, 2.0, fullness);
            let surface = surface.unwrap_or_else(|| panic!("no patch at {fullness}"));
            for axis in 0..3 {
                for i in 0..=50 {
                    let p = mul(section(step(fullness), axis, f64::from(i) / 50.0), 2.0);
                    let foot = surface.foot(p, None);
                    assert!(foot.signed.abs() < 2.0 * FIT, "{fullness}: {}", foot.signed);
                }
            }
        }
    }
}
