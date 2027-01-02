//! Free-form faces and the edges they share.
//!
//! Each piece is fitted once by itself, a little past its borders. Where two
//! faces meet, those first fits fix the corner and the edge: where they cross
//! sharply, the edge is where they cross, and where the mesh runs on smoothly it
//! is a smooth line halfway between them. Then every face is fitted again
//! through its edges, and along smooth ones with the normal both sides share.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use super::curves::{Spline, onto};
use super::linalg::{V, add, cross, dot, mul, norm, perpendicular, solve, sub, unit};
use super::patch::{FreeFormSurface, Goal, Sample, Spans, Tie};
use super::pieces::{Areas, Piece, STEEP};
use super::segment::{Region, Shape};
use super::surface::FittedSurface;
use catallax_shapes::binary64::{Axis, Knot};

/// How far a free-form face may miss its edges. The importer takes 0.01 mm.
const TIED: f64 = 0.002;
/// Faces that meet at less than this angle (as a sine) run on smoothly.
const SMOOTH: f64 = 0.17;

/// How near a face is to come to the mesh's corners at first, as a share of the tolerance.
const NEAR: f64 = 0.3;

/// What a free-form face is fitted to.
#[derive(Debug)]
pub(super) struct Soft {
    /// The area the face belongs to. Its faces stay or go together.
    pub area: usize,
    /// How often the piece has been cut in two.
    pub halved: u32,
    /// The length of a usual edge of the mesh there.
    pub edge: f64,
    samples: Vec<Sample>,
    /// The triangles of the piece and of a little past it, over its plane.
    cover: Vec<[[f64; 2]; 3]>,
    goal: Goal,
}

/// How far the mesh's triangles reach across their longest sides, as most of its area has
/// it. Long strips along a part that bends across them say where it is that closely.
fn across(shape: &Shape, triangles: &[u32], total: f64) -> f64 {
    let mut heights: Vec<(f64, f64)> = triangles
        .iter()
        .map(|&t| {
            let [a, b, c] = shape.corners(t);
            let long = norm(sub(b, a)).max(norm(sub(c, b))).max(norm(sub(a, c)));
            let area = shape.areas[t as usize];
            (2.0 * area / long, area)
        })
        .collect();
    heights.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut sum = 0.0;
    let half = heights.iter().find(|(_, area)| {
        sum += area;
        sum >= 0.5 * total
    });
    half.map_or(f64::INFINITY, |h| h.0)
}

/// How much higher each of these corners of the mesh should count for a surface halfway
/// between the corners and the middles of the triangles, where a surface through the
/// corners leaves one of them by more than `most`: the mesh is that coarse there.
fn sags(
    shape: &Shape,
    piece: &Piece,
    surface: &FreeFormSurface,
    beyond: &[u32],
    corners: &[u32],
    most: f64,
) -> Option<Vec<f64>> {
    let mut worst = 0.0f64;
    let mut at: BTreeMap<u32, (f64, f64)> = BTreeMap::new();
    for (k, &t) in piece.triangles.iter().chain(beyond).enumerate() {
        let off = shape
            .grid(t)
            .map(|p| surface.distance(p))
            .fold(0.0, |m: f64, d| if d.abs() > m.abs() { d } else { m });
        if k < piece.triangles.len() {
            worst = worst.max(off.abs());
        }
        let up = dot(shape.normals[t as usize], piece.frame.axes[2]).max(STEEP);
        for v in shape.mesh.triangles()[t as usize] {
            let slot = at.entry(v).or_default();
            slot.0 += 0.5 * off / up;
            slot.1 += 1.0;
        }
    }
    let shift = |v: &u32| at.get(v).map_or(0.0, |(sum, count)| sum / count);
    (worst > most).then(|| corners.iter().map(shift).collect())
}

/// Fits a piece by itself. The inner error is how far off it stays.
pub(super) fn soften(
    shape: &Shape,
    areas: &Areas,
    piece: &Piece,
    whole: f64,
    (area, halved): (usize, u32),
    dec: &mut Decider,
) -> Result<Result<Region, f64>, Refusal> {
    let n = piece.frame.axes[2];
    let total: f64 = piece
        .triangles
        .iter()
        .map(|&t| shape.areas[t as usize])
        .sum();
    let side = (2.0 * total / piece.triangles.len() as f64).sqrt();
    let edge = side.min(1.5 * across(shape, &piece.triangles, total));
    let reach = (4.0 * side).max(0.06 * total.sqrt());
    let beyond = areas.beyond(piece, reach);
    dec.charge_work((piece.triangles.len() + beyond.len()) as u64)?;
    let mut weights: std::collections::BTreeMap<u32, (f64, bool)> = Default::default();
    for (list, past) in [(&piece.triangles, false), (&beyond, true)] {
        let share = if past { 0.3 } else { 1.0 };
        for &t in list {
            let up = dot(shape.normals[t as usize], n).max(0.0);
            for v in shape.mesh.triangles()[t as usize] {
                let slot = weights.entry(v).or_insert((0.0, past));
                slot.0 += share * shape.areas[t as usize] * up / 3.0;
            }
        }
    }
    // The mesh has small triangles where it bends. Their corners count too.
    let least = 0.2 * weights.values().map(|w| w.0).sum::<f64>() / weights.len() as f64;
    weights.retain(|_, (w, _)| *w > 0.0);
    let corners: Vec<u32> = weights.keys().copied().collect();
    let mut samples: Vec<Sample> = weights
        .into_iter()
        .map(|(v, (weight, beyond))| Sample {
            at: piece.frame.local(shape.points[v as usize]),
            weight: weight.max(least),
            beyond,
        })
        .collect();
    // A long triangle says where the surface is between its corners too, though
    // a little short of it.
    let weight = 0.3 * samples.iter().map(|s| s.weight).sum::<f64>() / samples.len().max(1) as f64;
    for &t in &piece.triangles {
        let corners = shape.corners(t).map(|p| piece.frame.local(p));
        for slot in 0..3 {
            let (a, b) = (corners[slot], corners[(slot + 1) % 3]);
            let count = ((norm(sub(b, a)) / (2.0 * edge)) as usize).min(32);
            if count > 1 && t < shape.mesh.twin(t, slot) {
                samples.extend((1..count).map(|k| Sample {
                    at: add(a, mul(sub(b, a), k as f64 / count as f64)),
                    weight,
                    beyond: true,
                }));
            }
        }
    }
    let cover: Vec<[[f64; 2]; 3]> = piece
        .triangles
        .iter()
        .chain(&beyond)
        .map(|&t| {
            shape.corners(t).map(|p| {
                let [x, y, _] = piece.frame.local(p);
                [x, y]
            })
        })
        .collect();
    dec.charge_work(cover.len() as u64 / 8)?;
    let goal = Goal {
        near: NEAR * whole,
        enough: 0.7 * whole,
        tied: (whole / 40.0).clamp(TIED, 4.0 * TIED).min(whole / 10.0),
        edge,
        turn: 1e-3,
        usual: 0.02 * whole,
    };
    let mut fitted = FreeFormSurface::fit(piece.frame, [&samples; 2], &[], None, goal, dec)?;
    if let Ok(surface) = &fitted
        && let Some(shift) = sags(shape, piece, surface, &beyond, &corners, 0.7 * whole)
    {
        for (s, by) in samples.iter_mut().zip(shift) {
            s.at[2] += by;
        }
        let between = FreeFormSurface::fit(piece.frame, [&samples; 2], &[], None, goal, dec)?;
        if between.is_ok() {
            fitted = between;
        }
    }
    Ok(fitted.map(|surface| Region {
        triangles: piece.triangles.clone(),
        surface: FittedSurface::FreeForm(Arc::new(surface)),
        facet: false,
        soft: Some(Arc::new(Soft {
            area,
            halved,
            samples,
            cover,
            goal,
            edge,
        })),
    }))
}

/// The point near `raw` on all the surfaces that fix it; surfaces that run on
/// into each other fix only its height.
pub(super) fn corner(surfaces: &[&FittedSurface], raw: V) -> V {
    let mut p = raw;
    for _ in 0..40 {
        let mut m = vec![vec![0.0; 3]; 3];
        let mut b = vec![0.0; 3];
        for s in surfaces {
            let (g, d) = (s.gradient(p), s.distance(p));
            for i in 0..3 {
                b[i] -= g[i] * d;
                for j in 0..3 {
                    m[i][j] += g[i] * g[j];
                }
            }
        }
        // Two that run on into each other would let it slide far along them.
        for (i, row) in m.iter_mut().enumerate() {
            row[i] += 0.002;
            b[i] += 0.002 * (raw[i] - p[i]);
        }
        let Some(step) = solve(m, b) else { break };
        let step = [step[0], step[1], step[2]];
        p = add(p, step);
        if norm(step) < 1e-9 {
            break;
        }
    }
    p
}

/// A place near `raw` on the simple surfaces and halfway between the free ones.
pub(super) fn between(surfaces: &[&FittedSurface], raw: V) -> V {
    let free = |s: &&FittedSurface| matches!(s, FittedSurface::FreeForm(_));
    let (soft, hard): (Vec<&FittedSurface>, Vec<&FittedSurface>) =
        surfaces.iter().copied().partition(free);
    let share = 1.0 / soft.len().max(1) as f64;
    let mut p = raw;
    for _ in 0..20 {
        let step = soft.iter().fold([0.0; 3], |sum, s| {
            sub(sum, mul(s.gradient(p), share * s.distance(p)))
        });
        p = add(p, step);
        if !hard.is_empty() {
            p = onto(&hard, p);
        }
    }
    p
}

/// The one normal of the free-form faces at a corner, where they all run on into
/// each other there, and into a simple face if one does.
pub(super) fn square(surfaces: &[&FittedSurface], p: V) -> Option<V> {
    let free = |s: &&&FittedSurface| matches!(s, FittedSurface::FreeForm(_));
    let normals: Vec<V> = surfaces
        .iter()
        .filter(free)
        .map(|s| s.gradient(p))
        .collect();
    let sum = normals.iter().fold([0.0; 3], |s, n| add(s, *n));
    let n = unit(sum)?;
    let apart = |m: V| norm(cross(n, m));
    // A crease lies half its turn from the normal between its sides.
    let turned = |(i, a): (usize, &V)| {
        normals[i + 1..]
            .iter()
            .any(|b| dot(*a, *b) < 0.0 || norm(cross(*a, *b)) > SMOOTH)
    };
    if normals.iter().enumerate().any(turned) {
        return None;
    }
    let simple = surfaces.iter().filter(|s| !free(s)).map(|s| s.gradient(p));
    let held = simple.filter(|m| apart(*m) < SMOOTH).collect::<Vec<V>>();
    Some(held.first().map_or(n, |m| mul(*m, dot(n, *m).signum())))
}

/// Whether two faces run on into each other along a chain.
pub(super) fn runs_on(a: &FittedSurface, b: &FittedSurface, chain: &[V]) -> bool {
    let mut turns: Vec<f64> = chain
        .iter()
        .map(|&p| {
            let (n, m) = (a.gradient(p), b.gradient(p));
            norm(super::linalg::cross(n, m))
        })
        .collect();
    turns.sort_by(f64::total_cmp);
    turns[turns.len() / 2] < SMOOTH
}

fn along(points: &[V]) -> Vec<f64> {
    let mut at = vec![0.0];
    for w in points.windows(2) {
        at.push(at[at.len() - 1] + norm(sub(w[1], w[0])));
    }
    at
}

/// Points evenly along a line of points, its ends kept.
fn even(points: &[V], count: usize) -> Vec<V> {
    let at = along(points);
    let whole = at[at.len() - 1];
    let mut k = 0;
    (0..=count)
        .map(|i| {
            if i == count {
                return points[points.len() - 1];
            }
            let s = whole * i as f64 / count as f64;
            while k + 2 < at.len() && at[k + 1] < s {
                k += 1;
            }
            let w = at[k + 1] - at[k];
            let t = if w > 0.0 { (s - at[k]) / w } else { 0.0 };
            add(points[k], mul(sub(points[k + 1], points[k]), t))
        })
        .collect()
}

fn length(line: &[V]) -> f64 {
    line.windows(2).map(|w| norm(sub(w[1], w[0]))).sum()
}

/// The smooth line with the fewest spans that stays within `reach` of the chain
/// and keeps its ends.
fn calmed(chain: &[V], reach: f64) -> Vec<V> {
    let fine = even(chain, (4 * chain.len()).clamp(16, 400));
    let at = along(&fine);
    let whole = at[at.len() - 1];
    // No tighter than the faces either side can tell.
    let most = ((whole / (5.0 * reach)) as usize).clamp(1, 60);
    let mut spans = 1;
    loop {
        let mut knots = vec![0.0; 3];
        knots.extend((0..spans).map(|i| whole * i as f64 / spans as f64));
        knots.extend([whole; 4]);
        let n = spans + 3;
        let line = Axis::new(3, &knots, n).and_then(|axis| {
            let rows: Vec<Vec<f64>> = at
                .iter()
                .map(|&u| {
                    let s = axis.span(u, Knot::Starts);
                    let [shares] = axis.rows::<1>(s, u);
                    let mut row = vec![0.0; n];
                    row[s - 3..=s].copy_from_slice(&shares[..4]);
                    row
                })
                .collect();
            let (first, last) = (fine[0], fine[fine.len() - 1]);
            let mut m = vec![vec![0.0; n]; n];
            for row in &rows {
                for i in 0..n {
                    if row[i] != 0.0 {
                        for j in 0..n {
                            m[i][j] += row[i] * row[j];
                        }
                    }
                }
            }
            // Steady where a short chain says little.
            for i in 1..n - 1 {
                for (a, x) in [(i - 1, 1.0), (i, -2.0), (i + 1, 1.0)] {
                    for (b, y) in [(i - 1, 1.0), (i, -2.0), (i + 1, 1.0)] {
                        m[a][b] += 1e-3 * x * y;
                    }
                }
            }
            m[0][0] += 1e8;
            m[n - 1][n - 1] += 1e8;
            let mut poles = vec![[0.0; 3]; n];
            for x in 0..3 {
                let mut b = vec![0.0; n];
                for (row, p) in rows.iter().zip(&fine) {
                    for i in 0..n {
                        b[i] += row[i] * p[x];
                    }
                }
                b[0] += 1e8 * first[x];
                b[n - 1] += 1e8 * last[x];
                for (pole, value) in poles.iter_mut().zip(solve(m.clone(), b)?) {
                    pole[x] = value;
                }
            }
            let point = |row: &Vec<f64>| {
                row.iter()
                    .zip(&poles)
                    .fold([0.0; 3], |s, (w, p)| add(s, mul(*p, *w)))
            };
            let mut line: Vec<V> = rows.iter().map(point).collect();
            let end = line.len() - 1;
            line[0] = first;
            line[end] = last;
            Some(line)
        });
        let Some(line) = line else { return fine };
        let off = line
            .iter()
            .zip(&fine)
            .map(|(a, b)| norm(sub(*a, *b)))
            .fold(0.0, f64::max);
        if off <= reach || spans >= most {
            return line;
        }
        spans += spans.div_ceil(2);
    }
}

/// An edge with a free-form face on one side or both.
#[derive(Clone)]
pub(super) struct Seam {
    pub spline: Spline,
    /// Points along it for its faces to go through, on the simple face beside it if
    /// there is one.
    pub points: Vec<V>,
}

/// How far a face may pass from a side of a flat facet. The facets have a kink at each
/// corner, which no smooth face follows. What a reader takes for closed is a little more.
const FACET: f64 = 7e-3;

/// The straight side of a flat facet.
pub(super) fn straight(from: V, to: V, edge: f64) -> Option<Seam> {
    // Closer together than the knots of a face may get.
    let long = norm(sub(to, from));
    let parts = ((5.0 * long / edge).ceil() as usize).clamp(6, 400);
    let points: Vec<V> = (0..=parts)
        .map(|i| add(from, mul(sub(to, from), i as f64 / parts as f64)))
        .collect();
    let (spline, _) = Spline::through(&points)?;
    Some(Seam { spline, points })
}

/// The curve of an edge with a free-form face on one side or both, from corner
/// to corner.
pub(super) fn seam(
    sides: [&FittedSurface; 2],
    chain: &[V],
    smooth: bool,
    (edge, within): (f64, f64),
    square: [Option<V>; 2],
) -> Option<Seam> {
    // A coarse conversion may have coarser edges, still far within what a reader
    // takes for closed.
    let slack = (0.02 * within).clamp(1e-3, 4e-3);
    // A free-form face is fitted again through its edges, so an edge need only lie
    // near its first fit. Where the mesh is rough the edge does not follow all of it.
    let loose = 0.1 * within;
    let tight = 0.02 * within;
    let hard: Vec<&FittedSurface> = sides
        .into_iter()
        .filter(|s| !matches!(s, FittedSurface::FreeForm(_)))
        .collect();
    let settle = |p: V| -> V {
        if !smooth {
            return onto(&sides, p);
        }
        let mut p = p;
        for _ in 0..4 {
            let step = sides.iter().fold([0.0; 3], |s, side| {
                sub(s, mul(side.gradient(p), 0.5 * side.distance(p)))
            });
            p = add(p, step);
        }
        // A plane or a cylinder is where it is. The free face comes to it.
        if hard.is_empty() { p } else { onto(&hard, p) }
    };
    let (first, last) = (chain[0], chain[chain.len() - 1]);
    let line = if smooth {
        calmed(chain, 1.5 * edge)
    } else {
        let mut on: Vec<V> = even(chain, (2 * chain.len()).clamp(8, 400))
            .into_iter()
            .map(settle)
            .collect();
        let end = on.len() - 1;
        on[0] = first;
        on[end] = last;
        // Points that overtook each other on the way to the edge.
        let mut line = vec![first];
        for k in 1..end {
            let (a, b) = (line[line.len() - 1], on[k]);
            let way = sub(on[(k + 1).min(end)], on[k - 1]);
            if dot(sub(b, a), way) > 0.0 && dot(sub(last, b), sub(last, a)) > 0.0 {
                line.push(b);
            }
        }
        line.push(last);
        line
    };
    let long = length(&line);
    // Within a few of the mesh's edges, before the faces turn much.
    let part = (8.0 * edge / long).clamp(0.05, 0.5);
    // The corner answers to more than these two faces. What it is off their line
    // fades out along the edge, and so does what the line leaves the plane that all
    // smooth faces have there.
    let fine = even(&line, 400);
    let bend = |k: usize| -> (V, V) {
        let of = |i: usize| settle(fine[if k == 0 { i } else { 400 - i }]);
        let (a, b, c) = (of(0), of(1), of(2));
        let by = sub(if k == 0 { first } else { last }, a);
        let Some(n) = square[k] else {
            return (by, [0.0; 3]);
        };
        let way = sub(sub(mul(b, 4.0), c), mul(a, 3.0));
        let way = mul(way, 0.5 * 400.0);
        // A simple face holds the edge, so the edge turns inside that face.
        let free = hard.first().map_or(n, |h| {
            let g = h.gradient(if k == 0 { first } else { last });
            sub(n, mul(g, dot(n, g)))
        });
        let lift = dot(free, n);
        if lift < 0.05 {
            return (by, [0.0; 3]);
        }
        (by, mul(free, -dot(way, n) / lift))
    };
    let ends = [bend(0), bend(1)];
    let place = |p: V, share: f64| -> V {
        let mut q = settle(p);
        for (k, (by, turn)) in ends.iter().enumerate() {
            let s = if k == 0 { share } else { 1.0 - share };
            let x = (s / part).min(1.0);
            q = add(q, mul(*by, (1.0 - x).powi(2) * (1.0 + 2.0 * x)));
            // A turn shifts the edge the more the longer it takes.
            let x = (2.0 * s / part).min(1.0);
            q = add(q, mul(*turn, s * (1.0 - x).powi(2)));
        }
        if hard.is_empty() { q } else { onto(&hard, q) }
    };
    let mut count = 6;
    let mut rough = None;
    loop {
        let mut points: Vec<V> = even(&line, count)
            .into_iter()
            .enumerate()
            .map(|(i, p)| place(p, i as f64 / count as f64))
            .collect();
        points[0] = first;
        points[count] = last;
        let Some((spline, at)) = Spline::through(&points) else {
            break;
        };
        let whole = at[count];
        let along = |share: f64| {
            let p = spline.at(whole * share);
            if hard.is_empty() { p } else { onto(&hard, p) }
        };
        let off = at
            .windows(2)
            .map(|w| {
                let t = (w[0] + w[1]) / 2.0;
                let p = spline.at(t);
                // Settling takes the fading part away and placing adds it again.
                // Only what is off the faces is a gap.
                let miss = sub(place(p, t / whole), p);
                sides.map(|side| dot(miss, side.gradient(p)).abs())
            })
            .fold([0.0; 2], |m, x| {
                [f64::max(m[0], x[0]), f64::max(m[1], x[1])]
            });
        let free = sides.map(|s| matches!(s, FittedSurface::FreeForm(_)));
        let may = |far: f64| (0..2).all(|i| off[i] <= if free[i] { far } else { slack });
        // A line that wandered off is no edge.
        let short = hard.len() == 2 || whole <= 1.5 * length(chain) + edge;
        let close = short && (off.iter().all(|x| *x <= tight) || count >= 96 && may(slack));
        if close || short && rough.is_none() && may(loose) {
            // Closer together than the knots of a face may get.
            let fine = ((5.0 * whole / edge).ceil() as usize).clamp(8, 5_000);
            let mut points: Vec<V> = (0..=fine).map(|i| along(i as f64 / fine as f64)).collect();
            points[0] = first;
            points[fine] = last;
            let seam = Seam { spline, points };
            if close {
                return Some(seam);
            }
            rough = Some(seam);
            count *= 2;
            continue;
        }
        count *= 2;
        if count > 400 {
            break;
        }
    }
    if rough.is_some() || hard.len() == 2 {
        return rough;
    }
    // The faces cross nowhere near, or all too flatly. Both are fitted again through the
    // edge, so the mesh's own line serves.
    let own = calmed(chain, 1.5 * edge);
    let lay = |p: V| if hard.is_empty() { p } else { onto(&hard, p) };
    let mut count = ((length(&own) / (2.0 * edge)).ceil() as usize).clamp(3, 200);
    let (spline, at) = loop {
        let mut points: Vec<V> = even(&own, count).into_iter().map(lay).collect();
        points[0] = first;
        points[count] = last;
        let (spline, at) = Spline::through(&points)?;
        let off = |w: &[f64]| {
            let p = spline.at((w[0] + w[1]) / 2.0);
            hard.iter().map(|s| s.distance(p).abs()).fold(0.0, f64::max)
        };
        if at.windows(2).map(off).fold(0.0, f64::max) <= slack {
            break (spline, at);
        }
        count *= 2;
        if count > 400 {
            return None;
        }
    };
    let fine = ((5.0 * at[count] / edge).ceil() as usize).clamp(8, 5_000);
    let mut points: Vec<V> = (0..=fine)
        .map(|i| lay(spline.at(at[count] * i as f64 / fine as f64)))
        .collect();
    points[0] = first;
    points[fine] = last;
    Some(Seam { spline, points })
}

/// An edge as the face beside it has to hold it.
pub(super) struct Held<'a> {
    pub seam: &'a Seam,
    /// The face across, where the two run on into each other.
    pub beside: Option<&'a FittedSurface>,
    /// The normal that all smooth faces have at each of its ends.
    pub square: [Option<V>; 2],
    /// It is a side of a flat facet.
    pub facet: bool,
}

/// What an edge asks of a face at one of its points.
struct Asked {
    at: [f64; 2],
    off: f64,
    /// How much steeper the face is to be there.
    turn: [f64; 2],
    /// How far in that reaches.
    reach: f64,
}

/// How far a face gives way to its edges: at an edge by what the edge is off the
/// first fit, with the turn its normal needs there, and by nothing further in than
/// `reach`. Between the points of the edges it is the weighted mean of what each
/// asks for (Shepard's method with slopes; Franke and Nielson, 1980).
struct Give {
    reach: f64,
    /// By squares as wide as the reach.
    asked: BTreeMap<[i64; 2], Vec<Asked>>,
}

/// A turn of one over a reach of one lifts the face by this at most.
const LIFT: f64 = 2.0 / 27.0;

impl Give {
    /// Asks less of the face where the normal at an edge would have to turn so far that
    /// the face left the mesh beside it by more than `most`: that turn is done closer to
    /// the edge, and no closer than `edge` as a whole.
    fn new(first: &FreeFormSurface, ties: &mut [Tie], [reach, edge, most]: [f64; 3]) -> Self {
        let mut asked: BTreeMap<_, Vec<Asked>> = BTreeMap::new();
        for t in ties {
            let at = [t.at[0], t.at[1]];
            let own = first.slope(at);
            let mut turn = t.slope.map_or([0.0; 2], |s| [s[0] - own[0], s[1] - own[1]]);
            let steep = (1.0 + own[0].powi(2) + own[1].powi(2)).sqrt();
            let mut near = most * steep / (LIFT * turn[0].hypot(turn[1])).max(1e-12);
            if near < edge {
                turn = turn.map(|x| x * near / edge);
                t.slope = Some([0, 1].map(|i| own[i] + turn[i]));
                near = edge;
            }
            let square = at.map(|x| (x / reach).floor() as i64);
            let off = t.at[2] - first.height(at);
            asked.entry(square).or_default().push(Asked {
                at,
                off,
                turn,
                reach: near.min(reach),
            });
        }
        Self { reach, asked }
    }

    fn at(&self, p: [f64; 2]) -> f64 {
        let [x, y] = p.map(|x| (x / self.reach).floor() as i64);
        let (mut shift, mut lift, mut weights, mut nearest) = (0.0, 0.0, 0.0, f64::INFINITY);
        for square in (-1..=1).flat_map(|i| (-1..=1).map(move |j| [x + i, y + j])) {
            for Asked {
                at,
                off,
                turn,
                reach,
            } in self.asked.get(&square).into_iter().flatten()
            {
                let d = [p[0] - at[0], p[1] - at[1]];
                let far = d[0].hypot(d[1]).max(1e-9);
                if far >= self.reach {
                    continue;
                }
                let weight = ((self.reach - far) / (self.reach * far)).powi(4);
                shift += weight * off;
                let short = (1.0 - 2.0 * far / reach).max(0.0).powi(2);
                lift += weight * short * (turn[0] * d[0] + turn[1] * d[1]);
                weights += weight;
                nearest = nearest.min(far);
            }
        }
        if weights == 0.0 {
            return 0.0;
        }
        // What a turn lifts the face by grows with the way in, so it ends sooner.
        let x = nearest / self.reach;
        let calm = (1.0 - x).powi(2) * (1.0 + 2.0 * x);
        (shift * calm + lift) / weights
    }
}

/// Places all over some triangles, close enough together that each span of a surface has
/// some of them: one without any would follow nothing.
fn places(span: Spans, triangles: &[[[f64; 2]; 3]]) -> Vec<[f64; 2]> {
    const STEP: f64 = 0.4;
    let mut out = Vec::new();
    for p in triangles {
        let low = [0, 1].map(|i| p[0][i].min(p[1][i]).min(p[2][i]));
        let high = [0, 1].map(|i| p[0][i].max(p[1][i]).max(p[2][i]));
        let span = span([low, high]);
        let sides = [0, 1, 2].map(|k| {
            let (a, b) = (p[k], p[(k + 1) % 3]);
            ((b[0] - a[0]) / span[0]).hypot((b[1] - a[1]) / span[1])
        });
        let slot = (0..3).max_by(|&i, &j| sides[i].total_cmp(&sides[j]));
        let slot = slot.expect("a triangle has three sides");
        let [a, b, c] = [0, 1, 2].map(|i| p[(slot + i) % 3]);
        let twice = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])).abs();
        let high = twice / (span[0] * span[1] * sides[slot]).max(1e-12);
        let count = |long: f64| ((long / STEP).ceil() as usize).clamp(1, 2_000);
        // In rows along its longest side.
        let rows = count(high);
        for i in 0..rows {
            let r = (i as f64 + 1.0 / 3.0) / rows as f64;
            let along = count((1.0 - r) * sides[slot]);
            for j in 0..along {
                let s = (1.0 - r) * (j as f64 + 0.5) / along as f64;
                out.push([0, 1].map(|k| a[k] + s * (b[k] - a[k]) + r * (c[k] - a[k])));
            }
        }
    }
    out
}

/// The largest distance of some triangles from a free-form face, looked for in every one
/// of its spans: a few points of a long triangle say nothing of what is between them.
pub(super) fn off(shape: &Shape, triangles: &[u32], surface: &FreeFormSurface) -> f64 {
    let frame = surface.frame();
    let span = |range| surface.narrowest(range);
    let mut most = 0.0f64;
    for &t in triangles {
        let corners = shape.corners(t).map(|p| frame.local(p));
        let [a, b, c] = corners.map(|[x, y, _]| [x, y]);
        let [u, v] = [b, c].map(|p| [p[0] - a[0], p[1] - a[1]]);
        let twice = u[0] * v[1] - u[1] * v[0];
        for at in places(&span, &[[a, b, c]]) {
            let d = [at[0] - a[0], at[1] - a[1]];
            let s = (d[0] * v[1] - d[1] * v[0]) / twice;
            let r = (u[0] * d[1] - u[1] * d[0]) / twice;
            let z = corners[0][2]
                + s * (corners[1][2] - corners[0][2])
                + r * (corners[2][2] - corners[0][2]);
            // One that stands upright has no place over the plane.
            if z.is_finite() {
                let p = frame.world([at[0], at[1], z]);
                most = most.max(surface.distance(p).abs());
            }
        }
    }
    most
}

/// Fits a free-form face again through all of its edges.
pub(super) fn tie(
    region: &Region,
    edges: &[Held],
    dec: &mut Decider,
) -> Result<Result<Region, String>, Refusal> {
    let (Some(soft), FittedSurface::FreeForm(first)) = (&region.soft, &region.surface) else {
        return Ok(Ok(region.clone()));
    };
    let frame = first.frame();
    let mut ties = Vec::new();
    for edge in edges {
        let line = &edge.seam.points;
        for (i, &p) in line.iter().enumerate() {
            // The normal is square to the edge, or the points and the normals along
            // it would ask for two things.
            let way = sub(line[(i + 1).min(line.len() - 1)], line[i.saturating_sub(1)]);
            let inner = i > 0 && i + 1 < line.len();
            let way = unit(way).filter(|_| inner).unwrap_or([0.0; 3]);
            let ends = [line[0], line[line.len() - 1]].map(|q| norm(sub(p, q)));
            let near = usize::from(ends[1] < ends[0]);
            let x = ends[near] / (2.0 * soft.edge);
            let own = region.surface.gradient(p);
            let same = |m: V| if dot(own, m) < 0.0 { mul(m, -1.0) } else { m };
            let middle = edge.beside.map(|other| {
                let m = same(other.gradient(p));
                match other {
                    // A plane or a cylinder has its normal. Two free faces share one.
                    FittedSurface::FreeForm(_) => unit(add(own, m)).unwrap_or(own),
                    _ => m,
                }
            });
            let slope = match (middle, edge.square[near].map(same)) {
                (Some(m), Some(n)) if x < 1.0 => {
                    let calm = (1.0 - x).powi(2) * (1.0 + 2.0 * x);
                    unit(add(mul(m, 1.0 - calm), mul(n, calm)))
                }
                (Some(m), _) if x > 1.0 => Some(m),
                // On a sharp edge the corner itself is all that is known.
                (None, Some(n)) if ends[near] < 1e-9 => Some(n),
                _ => None,
            };
            let slope = slope.and_then(|n| {
                let n = unit(sub(n, mul(way, dot(n, way))))?;
                let [x, y, z] = frame.axes.map(|a| dot(a, n));
                (z > STEEP).then(|| [-x / z, -y / z])
            });
            ties.push(Tie {
                at: frame.local(p),
                slope,
                within: edge.facet.then_some(FACET),
            });
        }
    }
    // The first fit keeps well inside the tolerance, so that giving way to the
    // neighbours has room.
    let goal = Goal {
        near: 2.7 * soft.goal.near,
        enough: 0.0,
        usual: f64::INFINITY,
        ..soft.goal
    };
    // It follows the first fit, which says where the surface is between the mesh's
    // corners too, moved by what the edges ask for. The mesh is there to judge it.
    let whole = soft.goal.near / NEAR;
    let give = Give::new(
        first,
        &mut ties,
        [6.0 * soft.edge, 1.5 * soft.edge, 0.3 * whole],
    );
    let cover = |span: Spans| -> Vec<Sample> {
        let all = places(span, &soft.cover).into_iter();
        all.map(|at| Sample {
            at: [at[0], at[1], first.height(at) + give.at(at)],
            weight: 1.0,
            beyond: true,
        })
        .collect()
    };
    let fitted = FreeFormSurface::fit(
        frame,
        [&soft.samples; 2],
        &ties,
        Some((first, &cover)),
        goal,
        dec,
    )?;
    Ok(match fitted {
        Ok(surface) => Ok(Region {
            surface: FittedSurface::FreeForm(Arc::new(surface)),
            ..region.clone()
        }),
        Err(off) => Err(format!(
            "its free-form face would leave the mesh or its edges by {off:.3} mm"
        )),
    })
}

/// Whether the edges of a face, given by points along them, cross themselves or
/// each other, seen square to its surface.
pub(super) fn tangled(surface: &FittedSurface, edges: &[&[V]], edge: f64) -> bool {
    let mut sides: Vec<[V; 2]> = edges
        .iter()
        .flat_map(|line| line.windows(2).map(|w| [w[0], w[1]]))
        .collect();
    let low = |s: &[V; 2], i: usize| s[0][i].min(s[1][i]);
    let high = |s: &[V; 2], i: usize| s[0][i].max(s[1][i]);
    sides.sort_by(|a, b| low(a, 0).total_cmp(&low(b, 0)));
    // Two sheets of a thin wall pass each other at some distance.
    let near = 0.1 * edge;
    for (i, one) in sides.iter().enumerate() {
        let [a, b] = *one;
        let n = surface.gradient(a);
        let e = perpendicular(n);
        let f = cross(n, e);
        let flat = |p: V| {
            let d = sub(p, a);
            [dot(d, e), dot(d, f)]
        };
        let side = |a: [f64; 2], b: [f64; 2], p: [f64; 2]| {
            (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0])
        };
        for other in &sides[i + 1..] {
            if low(other, 0) > high(one, 0) {
                break;
            }
            if (1..3)
                .any(|k| low(other, k) > high(one, k) + near || low(one, k) > high(other, k) + near)
            {
                continue;
            }
            let [c, d] = *other;
            let same = |p: V, q: V| norm(sub(p, q)) < 1e-7;
            if same(a, c) || same(a, d) || same(b, c) || same(b, d) {
                continue;
            }
            let [p, q, r, s] = [a, b, c, d].map(flat);
            if side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0 {
                return true;
            }
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use catallax_numbers::Rational;

    use super::super::patch::Frame;
    use super::*;
    use crate::mesh::ClosedMesh;

    /// A wave that is nought at each of the few points that a long triangle used to be
    /// measured at.
    #[test]
    fn a_ripple_between_the_ends_of_a_long_triangle_is_found() {
        let mut text = String::new();
        for z in [-10, 0] {
            for [x, y] in [[0, 0], [80, 0], [80, 10], [0, 10]] {
                text += &format!("v {x} {y} {z}\n");
            }
        }
        for [a, b, c, d] in [
            [5, 6, 7, 8],
            [4, 3, 2, 1],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 4, 8, 7],
            [4, 1, 5, 8],
        ] {
            text += &format!("f {a} {b} {c}\nf {a} {c} {d}\n");
        }
        let dec = &mut Decider::default();
        let mesh = ClosedMesh::read(text.as_bytes(), &Rational::one(), dec).unwrap();
        let shape = Shape::new(&mesh, 0.5).unwrap();
        let frame = Frame {
            origin: [0.0; 3],
            axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        };
        let ripple = |x: f64| 0.1 * libm::sin(x * std::f64::consts::PI / 5.0);
        let samples: Vec<Sample> = (0..=160)
            .flat_map(|i| (0..=20).map(move |j| [f64::from(i) / 2.0, f64::from(j) / 2.0]))
            .map(|[x, y]| Sample {
                at: [x, y, ripple(x)],
                weight: 1.0,
                beyond: false,
            })
            .collect();
        let goal = Goal {
            near: 1e-3,
            enough: 0.0,
            tied: 1e-4,
            edge: 0.5,
            turn: 1e-3,
            usual: f64::INFINITY,
        };
        let surface = FreeFormSurface::fit(frame, [&samples; 2], &[], None, goal, dec)
            .unwrap()
            .unwrap();
        let top: Vec<u32> = (0..12)
            .filter(|&t| shape.normals[t as usize][2] > 0.5)
            .collect();
        let most = off(&shape, &top, &surface);
        assert!((0.09..0.105).contains(&most), "{most}");
        let whole = FittedSurface::FreeForm(Arc::new(surface));
        for t in top {
            assert!(shape.triangle_deviation(t, &whole) < 0.01);
        }
    }
}
