//! The moved faces of a skin as splines, and the edges they share.
//!
//! A moved face goes through the true moved points at the Greville nodes of a
//! bicubic spline (de Boor, "A practical guide to splines", chapter XIII). A
//! normal is one order less smooth than its surface, so the spline's knots
//! follow the surface's: where the surface keeps two derivatives across a knot
//! the moved one keeps one, and so on.
//!
//! The error is bounded over the whole face. With `V` the way from a point to
//! its image and `n` along the normal, the image is right exactly where
//! `V x n = 0` and `|V|^2 = d^2`. Both are polynomials, and both bound the
//! error.

use super::carrier::{Break, Carrier, Uv, middle};
use super::net::{
    Bezier, Net, V, VNet, add, along, choose, crosses, dot, mul, norm, point, sub, unit, vector,
};
use super::reach::middle as centre;
use super::trim::Trims;
use super::{Skin, SkinCurve, SkinSurface, malformed};
use crate::numerical::surface::failure;
use catallax_numbers::{Decider, Refusal};

const ROUNDS: usize = 14;
const CELLS: usize = 16_384;

/// The knots a cubic needs at a break of a source of a degree.
fn needed(degree: usize, count: usize) -> usize {
    (4 + count).saturating_sub(degree).clamp(1, 3)
}

/// The value of every cubic of a knot row at a point.
fn cubics(knots: &[f64], t: f64) -> (usize, [f64; 4]) {
    let count = knots.len() - 4;
    let span = knots[4..count].partition_point(|k| *k <= t) + 3;
    let mut row = [1.0, 0.0, 0.0, 0.0];
    for n in 1..4 {
        let mut last = 0.0;
        for i in 0..n {
            let (low, high) = (knots[span + 1 + i - n], knots[span + 1 + i]);
            let share = row[i] / (high - low);
            row[i] = last + (high - t) * share;
            last = (t - low) * share;
        }
        row[n] = last;
    }
    (span - 3, row)
}

/// A knot row with its nodes, factored for solving.
struct Row {
    knots: Vec<f64>,
    nodes: Vec<f64>,
    /// The factors of the matrix of the cubics at the nodes, by rows, with
    /// the order the rows were taken in.
    matrix: Vec<Band>,
    order: Vec<usize>,
}

/// The part of a matrix row about its diagonal: all that is not zero.
#[derive(Clone)]
struct Band {
    from: usize,
    row: [f64; 2 * REACH],
}

/// A row is moved by six places at most and filled up to twelve past it.
const REACH: usize = 24;

impl Band {
    fn at(&self, column: usize) -> f64 {
        let k = (column + REACH).wrapping_sub(self.from);
        self.row.get(k).copied().unwrap_or(0.0)
    }
    fn put(&mut self, column: usize, value: f64) {
        self.row[column + REACH - self.from] = value;
    }
}

impl Row {
    fn new(breaks: &[Break]) -> Option<Self> {
        let mut knots = Vec::new();
        for (k, b) in breaks.iter().enumerate() {
            let count = if k == 0 || k == breaks.len() - 1 {
                4
            } else {
                b.count
            };
            knots.extend(std::iter::repeat_n(b.at, count));
        }
        let count = knots.len() - 4;
        let nodes: Vec<f64> = (0..count)
            .map(|i| {
                let [a, b, c] = [knots[i + 1], knots[i + 2], knots[i + 3]];
                // Three equal knots are their own mean, to the last digit.
                if c <= a { a } else { (a + b + c) / 3.0 }
            })
            .collect();
        let mut matrix = Vec::with_capacity(count);
        for (from, t) in nodes.iter().enumerate() {
            let mut band = Band {
                from,
                row: [0.0; 2 * REACH],
            };
            let (first, values) = cubics(&knots, *t);
            for (k, value) in values.into_iter().enumerate() {
                band.put(first + k, value);
            }
            matrix.push(band);
        }
        let mut order: Vec<usize> = (0..count).collect();
        for k in 0..count {
            let end = (k + 7).min(count);
            let best = (k..end)
                .max_by(|a, b| matrix[*a].at(k).abs().total_cmp(&matrix[*b].at(k).abs()))?;
            if matrix[best].at(k).abs() < 1e-12 {
                return None;
            }
            matrix.swap(k, best);
            order.swap(k, best);
            let (above, below) = matrix.split_at_mut(k + 1);
            let pivot = &above[k];
            for row in &mut below[..end - k - 1] {
                let s = row.at(k) / pivot.at(k);
                if s.abs() > 0.0 {
                    let last = (k + 12).min(count);
                    for j in k + 1..last {
                        row.put(j, row.at(j) - s * pivot.at(j));
                    }
                }
                row.put(k, s);
            }
        }
        Some(Self {
            knots,
            nodes,
            matrix,
            order,
        })
    }
    /// The controls of the spline through the values.
    fn solve(&self, values: &[V]) -> Vec<V> {
        let count = values.len();
        let mut out: Vec<V> = self.order.iter().map(|i| values[*i]).collect();
        for k in 0..count {
            for j in k.saturating_sub(12)..k {
                out[k] = sub(out[k], mul(out[j], self.matrix[k].at(j)));
            }
        }
        for k in (0..count).rev() {
            for j in k + 1..(k + 12).min(count) {
                out[k] = sub(out[k], mul(out[j], self.matrix[k].at(j)));
            }
            out[k] = mul(out[k], 1.0 / self.matrix[k].at(k));
        }
        out
    }
}

/// How far a function strays from a cubic over a piece, by its fourth
/// difference.
fn strays(at: impl Fn(f64) -> V) -> f64 {
    let p: [V; 5] = std::array::from_fn(|k| at(k as f64 / 4.0));
    let sum = |i: usize| p[0][i] - 4.0 * p[1][i] + 6.0 * p[2][i] - 4.0 * p[3][i] + p[4][i];
    norm([sum(0), sum(1), sum(2)])
}

fn halved(breaks: &[Break], flags: &[bool]) -> Vec<Break> {
    let mut out = Vec::new();
    for (k, b) in breaks.iter().enumerate() {
        out.push(*b);
        if flags.get(k) == Some(&true) {
            out.push(Break {
                at: 0.5 * (b.at + breaks[k + 1].at),
                count: 1,
            });
        }
    }
    out
}

/// A line inside a face along which its normal jumps a little: the parameter
/// that is constant, where, and how far the moved face would part there. What
/// is built stays whole and is off by no more than that beside the line.
pub(super) struct Kink {
    pub axis: usize,
    pub at: f64,
    pub parts: f64,
}

/// A moved face and the bound on its error.
pub(super) struct MovedFace {
    pub surface: SkinSurface,
    pub carrier: Carrier,
    pub error: f64,
}

/// Moves a face by `d` along its surface's own normal.
pub(super) fn face(
    trims: &Trims,
    (f, same): (usize, bool),
    source: &Carrier,
    d: f64,
    fit: f64,
    kinks: &[Kink],
    dec: &mut Decider,
) -> Result<MovedFace, Refusal> {
    // The spans of the surface that the face is on.
    let [m, n] = source.counts();
    let mut whole = true;
    let mut range = [[usize::MAX, 0]; 2];
    for i in 0..m {
        for j in 0..n {
            let part = source.span([i, j]);
            let (_, through) = trims.touching(part, trims.chords(f));
            if through || trims.holds(f, same, centre(part)) {
                for (k, at) in [i, j].into_iter().enumerate() {
                    range[k] = [range[k][0].min(at), range[k][1].max(at)];
                }
                whole &= !through;
            } else {
                whole = false;
            }
        }
    }
    if range[0][0] > range[0][1] {
        return Err(malformed("a face covers nothing of its surface"));
    }
    let mut rows: [Vec<Break>; 2] = std::array::from_fn(|k| {
        source.breaks[k][range[k][0]..=range[k][1] + 1]
            .iter()
            .map(|b| Break {
                at: b.at,
                count: needed(source.degree[k], b.count),
            })
            .collect()
    });
    let last = std::cell::Cell::new([0.0, 0.0, 1.0]);
    let image = |uv: Uv| {
        // Off the face the surface may have no normal; what stands there
        // does not matter.
        let n = source.normal(uv).unwrap_or(last.get());
        last.set(n);
        add(source.at(uv), mul(n, d))
    };
    for _ in 0..ROUNDS {
        let counts = [rows[0].len() - 1, rows[1].len() - 1];
        if counts[0] * counts[1] > CELLS {
            break;
        }
        let (Some(u), Some(v)) = (Row::new(&rows[0]), Row::new(&rows[1])) else {
            break;
        };
        dec.charge_work((u.nodes.len() * v.nodes.len()) as u64 / 2 + 1)?;
        let chords = trims.chords(f).count() as u64;
        // Along the first parameter for each node of the second, then along
        // the second.
        let columns: Vec<Vec<V>> = v
            .nodes
            .iter()
            .map(|t| u.solve(&u.nodes.iter().map(|s| image([*s, *t])).collect::<Vec<_>>()))
            .collect();
        let controls: Vec<Vec<V>> = (0..u.nodes.len())
            .map(|i| v.solve(&columns.iter().map(|c| c[i]).collect::<Vec<_>>()))
            .collect();
        let surface = SkinSurface {
            degrees: [3; 2],
            knots: [u.knots, v.knots],
            controls,
            weights: None,
        };
        let carrier = Carrier::new(&surface)?;
        let mut flags = [vec![false; counts[0]], vec![false; counts[1]]];
        let mut error = 0.0f64;
        for i in 0..counts[0] {
            for j in 0..counts[1] {
                let part = carrier.span([i, j]);
                if !whole
                    && !trims.touching(part, trims.chords(f)).1
                    && !trims.holds(f, same, centre(part))
                {
                    continue;
                }
                dec.charge_work(if whole { 2 } else { 2 + chords / 16 })?;
                let made = &carrier.pieces[i * counts[1] + j].net;
                let beside = kinks
                    .iter()
                    .filter(|kink| part[kink.axis].contains(&kink.at));
                let fit = fit + beside.map(|kink| 1.5 * kink.parts).sum::<f64>();
                let found = bound(source, part, &made.x, d, fit);
                match found {
                    Some(e) if e <= fit => error = error.max(e),
                    _ => {
                        let c = centre(part);
                        let along = |k: usize| {
                            strays(|s| {
                                let mut uv = c;
                                uv[k] = part[k][0] + s * (part[k][1] - part[k][0]);
                                image(uv)
                            })
                        };
                        let off = [along(0), along(1)];
                        let most = off[0].max(off[1]);
                        flags[0][i] |= off[0] >= 0.2 * most;
                        flags[1][j] |= off[1] >= 0.2 * most;
                    }
                }
            }
        }
        if !flags.iter().flatten().any(|f| *f) {
            return Ok(MovedFace {
                surface,
                carrier,
                error,
            });
        }
        rows = std::array::from_fn(|k| halved(&rows[k], &flags[k]));
    }
    Err(failure(format!(
        "a moved face could not be fitted within {fit} mm"
    )))
}

/// The highest degree a piece of a source keeps for the bound.
const PLAIN: usize = 5;

/// The nodes of a degree, and what the value at each gives each control of
/// the polynomial through them.
fn through(degree: usize) -> (Vec<f64>, Vec<Vec<f64>>) {
    let count = degree + 1;
    let turn = std::f64::consts::PI / degree.max(1) as f64;
    let nodes: Vec<f64> = (0..count)
        .map(|i| 0.5 - 0.5 * (turn * i as f64).cos())
        .collect();
    // Gauss and Jordan on the matrix of the polynomials at the nodes.
    let weights = choose(degree);
    let mut rows: Vec<Vec<f64>> = nodes
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let value =
                |j: usize| weights[j] * t.powi(j as i32) * (1.0 - t).powi((degree - j) as i32);
            let mut row: Vec<f64> = (0..count).map(value).collect();
            row.extend((0..count).map(|k| if k == i { 1.0 } else { 0.0 }));
            row
        })
        .collect();
    for k in 0..count {
        let best = (k..count)
            .max_by(|a, b| rows[*a][k].abs().total_cmp(&rows[*b][k].abs()))
            .expect("a row is left");
        rows.swap(k, best);
        let pivot: Vec<f64> = rows[k].iter().map(|x| x / rows[k][k]).collect();
        for (i, row) in rows.iter_mut().enumerate() {
            let s = row[k];
            for (x, p) in row.iter_mut().zip(&pivot) {
                *x = if i == k { *p } else { *x - s * p };
            }
        }
    }
    let rows = rows.into_iter().map(|r| r[count..].to_vec()).collect();
    (nodes, rows)
}

/// A piece as a polynomial of a low degree, how far that is off, and how far
/// its two derivatives are.
fn plain(net: &Bezier) -> Option<(VNet, f64, [f64; 2])> {
    let deg = net.x[0].deg;
    if net.w.plain() && deg.iter().all(|d| *d <= PLAIN) {
        let by = 1.0 / net.w.c[0];
        return Some((net.x.each_ref().map(|x| x.scaled(by)), 0.0, [0.0; 2]));
    }
    let deg = deg.map(|d| if net.w.plain() { d.min(PLAIN) } else { PLAIN });
    let [(us, rows), (vs, columns)] = deg.map(through);
    let values: Vec<Vec<V>> = us
        .iter()
        .map(|u| vs.iter().map(|v| net.at([*u, *v])).collect())
        .collect();
    let made = vector(|d| {
        let mut c = Vec::with_capacity(rows.len() * columns.len());
        for row in &rows {
            for column in &columns {
                let mut sum = 0.0;
                for (x, line) in row.iter().zip(&values) {
                    for (y, p) in column.iter().zip(line) {
                        sum += x * y * p[d];
                    }
                }
                c.push(sum);
            }
        }
        Net { deg, c }
    });
    let left = vector(|d| net.x[d].plus(&net.w.times(&made[d]), -1.0));
    let size = |a: &VNet| -> Option<f64> {
        a.iter()
            .try_fold(0.0f64, |sum, x| Some(sum.hypot(x.over(&net.w)?)))
    };
    let off = size(&left)?;
    let mut slopes = [0.0; 2];
    for (k, slope) in slopes.iter_mut().enumerate() {
        let own = size(&left.each_ref().map(|x| x.derivative(k)))?;
        *slope = own + off * net.w.derivative(k).over(&net.w)?;
    }
    Some((made, off, slopes))
}

fn squared(a: &VNet) -> Net {
    a[0].times(&a[0])
        .plus(&a[1].times(&a[1]), 1.0)
        .plus(&a[2].times(&a[2]), 1.0)
}

/// The largest error of an image over a part of one piece of its source.
fn bound(source: &Carrier, part: [[f64; 2]; 2], made: &VNet, d: f64, fit: f64) -> Option<f64> {
    let [m, n] = source.counts();
    let c = centre(part);
    let at = |k: usize, count: usize| {
        (1..count)
            .filter(|i| source.breaks[k][*i].at <= c[k])
            .count()
    };
    let (i, j) = (at(0, m), at(1, n));
    let whole = source.span([i, j]);
    let own: [[f64; 2]; 2] = std::array::from_fn(|k| {
        part[k].map(|t| ((t - whole[k][0]) / (whole[k][1] - whole[k][0])).clamp(0.0, 1.0))
    });
    let piece = &source.pieces[i * n + j].net;
    let net = piece.part(0, own[0]).part(1, own[1]);
    // The piece and its tangents. At a side that is one point the tangent
    // along it is divided by the way from the side.
    let slopes = |x: &VNet| [0, 1].map(|k| x.each_ref().map(|n| n.derivative(k)));
    let poles = net.poles();
    let (at, off, tangents, slack) = match poles.as_slice() {
        [] => {
            let (at, off, slack) = plain(&net)?;
            let tangents = slopes(&at);
            (at, off, tangents, slack)
        }
        [pole] => {
            let (rest, off, mut slack) = plain(&pole.rest)?;
            let way = Net::way(pole.axis, pole.end);
            let sign = if pole.end == 0 { 1.0 } else { -1.0 };
            let mut tangents = slopes(&rest);
            let own = &mut tangents[pole.axis];
            *own = vector(|k| own[k].times(&way).plus(&rest[k], sign));
            slack[pole.axis] += off;
            let at = vector(|k| rest[k].times(&way).plus(&Net::constant(pole.at[k]), 1.0));
            (at, off, tangents, slack)
        }
        _ => return None,
    };
    let normal = crosses(&tangents[0], &tangents[1]);
    let half = [0.5; 2];
    let up = unit(point(&normal, half))?;
    let low = along(&normal, up);
    let least = low.c.iter().copied().fold(f64::INFINITY, f64::min);
    let way = vector(|k| made[k].plus(&at[k], -1.0));
    if least <= 0.0 || dot(point(&way, half), up) * d <= 0.0 {
        return None;
    }
    // What the lower degree may turn the normal by.
    let long = |t: &VNet| t.iter().fold(0.0f64, |s, n| s.hypot(n.size()));
    let turned =
        slack[0] * long(&tangents[1]) + slack[1] * long(&tangents[0]) + slack[0] * slack[1];
    let given = off + 2.0 * d.abs() * turned / least;
    if given > 0.5 * fit {
        return None;
    }
    let far = squared(&way).plus(&Net::constant(1.0), -d * d);
    let [a, b, c] = crosses(&way, &normal);
    settle(&[far, a, b, c], &low, d.abs(), fit - given, 0).map(|e| e + given)
}

/// Bounds the error from its polynomials, on halves where the coefficients
/// are far from the values.
fn settle(up: &[Net; 4], low: &Net, d: f64, fit: f64, depth: usize) -> Option<f64> {
    let error = |h: f64, b: f64| b.hypot((h + b * b) / d);
    let h = up[0].size();
    let b = up[1..]
        .iter()
        .try_fold(0.0f64, |b, net| Some(b.hypot(net.over(low)?)));
    let found = b.filter(|_| h < 0.5 * d * d).map(|b| error(h, b) + 1e-12);
    if found.is_some_and(|e| e <= fit) || depth >= 3 {
        return found;
    }
    // Halving helps only where the values themselves are good.
    let looks = [
        [0.5, 0.5],
        [0.15, 0.5],
        [0.85, 0.5],
        [0.5, 0.15],
        [0.5, 0.85],
        [0.1, 0.1],
        [0.9, 0.9],
    ];
    for uv in looks {
        let y = low.at(uv).abs().max(1e-300);
        let b = up[1..]
            .iter()
            .fold(0.0f64, |b, net| b.hypot(net.at(uv) / y));
        if error(up[0].at(uv).abs(), b) > fit {
            return None;
        }
    }
    let mut most = 0.0f64;
    for u in [[0.0, 0.5], [0.5, 1.0]] {
        for v in [[0.0, 0.5], [0.5, 1.0]] {
            let cut = |net: &Net| net.part(0, u).part(1, v);
            let own = settle(&up.each_ref().map(cut), &cut(low), d, fit, depth + 1)?;
            most = most.max(own);
        }
    }
    Some(most)
}

/// A moved edge and the largest gap to a face it is on.
pub(super) struct MovedEdge {
    pub curve: SkinCurve,
    pub gap: f64,
}

/// The curve that the moved faces at an edge share, in the edge's own
/// parameter.
pub(super) fn edge(
    skin: &Skin,
    e: usize,
    carriers: &[Carrier],
    moved: &[MovedFace],
    trims: &Trims,
    fit: f64,
    dec: &mut Decider,
) -> Result<MovedEdge, Refusal> {
    let rail = &trims.rails[e];
    let [a, b] = skin.edges[e].range;
    let images = |t: f64| -> Vec<V> {
        let k = trims.at[e][1..trims.at[e].len() - 1].partition_point(|s| *s <= t);
        let (low, high) = (trims.at[e][k], trims.at[e][k + 1]);
        let s = ((t - low) / (high - low)).clamp(0.0, 1.0);
        let p = rail.at(t);
        trims.of_edge[e]
            .iter()
            .map(|path| {
                let path = &trims.paths[*path];
                let start = std::array::from_fn(|i| {
                    path.uv[k][i] + s * (path.uv[k + 1][i] - path.uv[k][i])
                });
                let (uv, _) = carriers[path.face].foot(p, Some(start));
                moved[path.face].carrier.at(uv)
            })
            .collect()
    };
    let mut breaks = vec![Break { at: a, count: 4 }];
    breaks.extend(
        rail.breaks[1..rail.breaks.len() - 1]
            .iter()
            .filter(|k| k.at > a && k.at < b)
            .map(|k| Break {
                at: k.at,
                count: needed(rail.degree, k.count),
            }),
    );
    breaks.push(Break { at: b, count: 4 });
    let most = 600.max(16 * breaks.len());
    let mut best: Option<(f64, MovedEdge)> = None;
    for _ in 0..ROUNDS {
        if breaks.len() > most {
            break;
        }
        let Some(row) = Row::new(&breaks) else { break };
        dec.charge_work(4 * row.nodes.len() as u64)?;
        let through: Vec<V> = row.nodes.iter().map(|t| middle(&images(*t))).collect();
        let curve = SkinCurve {
            degree: 3,
            controls: row.solve(&through),
            knots: row.knots,
            weights: None,
        };
        let made = super::carrier::Rail::new(&curve)?;
        let mut flags = vec![false; breaks.len() - 1];
        let (mut off, mut gap) = (0.0f64, 0.0f64);
        for (k, flag) in flags.iter_mut().enumerate() {
            for s in 0..=6 {
                let t = breaks[k].at + (breaks[k + 1].at - breaks[k].at) * f64::from(s) / 6.0;
                let own = made.at(t);
                let points = images(t);
                let far = norm(sub(own, middle(&points)));
                *flag |= far > fit;
                off = off.max(far);
                gap = points.iter().fold(gap, |g, p| g.max(norm(sub(own, *p))));
            }
        }
        let done = !flags.iter().any(|f| *f);
        if best.as_ref().is_none_or(|(least, _)| off < *least) {
            best = Some((off, MovedEdge { curve, gap }));
        }
        if done {
            break;
        }
        breaks = halved(&breaks, &flags);
    }
    best.filter(|(off, _)| *off <= 20.0 * fit)
        .map(|(_, edge)| edge)
        .ok_or_else(|| failure("a moved edge could not be fitted"))
}
