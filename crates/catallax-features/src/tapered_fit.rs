//! Tapered extrusions of outlines with ellipses or Bezier curves, fitted
//! under the numerical evaluator's stated tolerance.
//!
//! An ellipse or a spline has no exact tapered wall: its offset is not a
//! rational curve. Each wall is the true draft surface of its segment, the
//! segment moved into the material by the height times the angle's tangent,
//! fitted as a bicubic patch over the wall's own face. A wall's side rows are
//! the seams where it meets its neighbours: a shared straight generator at a
//! tangent junction, and at a sharp corner the curve along which the two
//! drafted walls meet, solved at each height. Neighbours share these rows, and
//! the caps share the bottom and top rows, so the walls close exactly; every
//! fitted point is checked against the true draft surface.

use crate::{Profile, profile::Arc};
use catallax_numbers::{Decider, MarkLog, Rational, Refusal, Sign};
use catallax_recipe::{Origin, Role, StepId, Turn};
use catallax_shapes::{
    BSplineSurface, Curve, Plane, Point3, PointDef, RPoint3, RVector3, RationalPatch,
    SplineBoundary, SplineSupport, Surface,
};
use catallax_topology::{
    Body, BodyId, BodyKind, Edge, EdgeId, Lump, Model, Sense, Shell, Vertex, VertexId,
};

type V2 = [f64; 2];
type V3 = [f64; 3];

fn refused(detail: &'static str) -> Refusal {
    Refusal::new("draft.unsupported-arrangement", detail)
}

/// Whether the fitted taper, not the exact one, is the construction for this
/// outline: it has an ellipse or a Bezier curve.
pub(crate) fn applies(profile: &Profile) -> bool {
    profile.ellipse_frame.is_some() || profile.has_bezier()
}

fn f(r: &Rational) -> f64 {
    r.to_f64_nearest()
}

fn p2(p: &[Rational; 2]) -> V2 {
    [f(&p[0]), f(&p[1])]
}

/// The outline's linear map from profile coordinates to sketch coordinates.
struct Frame {
    columns: [V2; 2],
}

impl Frame {
    fn apply(&self, p: V2) -> V2 {
        [
            self.columns[0][0] * p[0] + self.columns[1][0] * p[1],
            self.columns[0][1] * p[0] + self.columns[1][1] * p[1],
        ]
    }
}

/// One segment, or one part of a closed segment, in binary64.
struct Piece {
    /// Profile segment ids, for the wall's origins.
    ids: Vec<catallax_recipe::ElementId>,
    kind: Kind,
    /// Parameter range of the source segment this piece covers.
    range: [f64; 2],
}

enum Kind {
    Line(V2, V2),
    Arc {
        centre: V2,
        radius: f64,
        from: f64,
        turn: f64,
    },
    Bezier(Vec<V2>),
}

impl Piece {
    /// Point and derivative in profile coordinates at piece parameter `t`,
    /// which may run a little past 0 and 1.
    fn local(&self, t: f64) -> (V2, V2) {
        let u = self.range[0] + t * (self.range[1] - self.range[0]);
        let scale = self.range[1] - self.range[0];
        let (p, d) = match &self.kind {
            Kind::Line(a, b) => (
                [a[0] + u * (b[0] - a[0]), a[1] + u * (b[1] - a[1])],
                [b[0] - a[0], b[1] - a[1]],
            ),
            Kind::Arc {
                centre,
                radius,
                from,
                turn,
            } => {
                let angle = from + u * turn;
                (
                    [
                        centre[0] + radius * angle.cos(),
                        centre[1] + radius * angle.sin(),
                    ],
                    [-radius * turn * angle.sin(), radius * turn * angle.cos()],
                )
            }
            Kind::Bezier(controls) => {
                let n = controls.len() - 1;
                let mut row = controls.clone();
                let mut derivative = [0.0, 0.0];
                for level in (1..=n).rev() {
                    if level == 1 {
                        derivative = [
                            n as f64 * (row[1][0] - row[0][0]),
                            n as f64 * (row[1][1] - row[0][1]),
                        ];
                    }
                    for i in 0..level {
                        row[i] = [
                            row[i][0] + u * (row[i + 1][0] - row[i][0]),
                            row[i][1] + u * (row[i + 1][1] - row[i][1]),
                        ];
                    }
                }
                (row[0], derivative)
            }
        };
        (p, [d[0] * scale, d[1] * scale])
    }
}

/// The drafted outline: sketch coordinates, inward offset at a height.
struct Outline<'a> {
    pieces: &'a [Piece],
    frame: &'a Frame,
    /// Inward offset per unit height: the angle's tangent.
    slope: f64,
}

impl Outline<'_> {
    /// The true draft wall of piece `k` at parameter `t` and height `z`,
    /// in sketch coordinates.
    fn wall(&self, k: usize, t: f64, z: f64) -> V2 {
        let (p, d) = self.pieces[k].local(t);
        let (p, d) = (self.frame.apply(p), self.frame.apply(d));
        let length = d[0].hypot(d[1]);
        let offset = z * self.slope / length;
        [p[0] - d[1] * offset, p[1] + d[0] * offset]
    }

    /// Where piece `k - 1` and piece `k` meet at height `z`, as their parameters,
    /// by Newton's method from `guess`.
    fn corner(&self, k: usize, z: f64, guess: [f64; 2]) -> Result<[f64; 2], Refusal> {
        let before = (k + self.pieces.len() - 1) % self.pieces.len();
        let residual = |x: [f64; 2]| {
            let a = self.wall(before, x[0], z);
            let b = self.wall(k, x[1], z);
            [a[0] - b[0], a[1] - b[1]]
        };
        let mut x = guess;
        for _ in 0..60 {
            let r = residual(x);
            if r[0].hypot(r[1]) < 1e-13 {
                return Ok(x);
            }
            let h = 1e-7;
            let ra = residual([x[0] + h, x[1]]);
            let rb = residual([x[0], x[1] + h]);
            let j = [
                [(ra[0] - r[0]) / h, (rb[0] - r[0]) / h],
                [(ra[1] - r[1]) / h, (rb[1] - r[1]) / h],
            ];
            let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
            if !det.is_finite() || det.abs() < 1e-14 {
                return Err(refused("a tapered sharp corner has no regular seam"));
            }
            x = [
                x[0] - (j[1][1] * r[0] - j[0][1] * r[1]) / det,
                x[1] - (j[0][0] * r[1] - j[1][0] * r[0]) / det,
            ];
            if !(x[0].is_finite() && x[1].is_finite()) || x[0] < 0.0 || x[1] > 1.0 {
                return Err(refused("the taper moves a sharp corner off its segments"));
            }
        }
        Err(refused("a tapered sharp corner did not converge"))
    }
}

fn round(x: f64) -> Result<Rational, Refusal> {
    let scaled = (x * 4_294_967_296.0).round();
    if !scaled.is_finite() || scaled.abs() > 9.0e18 {
        return Err(refused("a fitted control is out of range"));
    }
    Ok(Rational::from_ratio(scaled as i64, 4_294_967_296).expect("power of two"))
}

/// Bicubic Hermite data at a grid node: value, s-, w- and mixed derivatives.
#[derive(Clone, Copy)]
struct Node {
    p: V3,
    s: V3,
    w: V3,
    sw: V3,
}

/// The Bezier net of a grid of Hermite nodes: `3 n + 1` controls each way.
/// Each node's value and scaled derivatives are rounded once and every
/// control is built from them exactly, so neighbouring cells join with
/// exactly matching tangents. `fixed` gives exact values for some nodes.
fn net(
    nodes: &[Vec<Node>],
    hs: f64,
    hw: f64,
    fixed: &dyn Fn(usize, usize) -> Option<[Rational; 3]>,
) -> Result<Vec<Vec<[Rational; 3]>>, Refusal> {
    let ns = nodes.len() - 1;
    let nw = nodes[0].len() - 1;
    let zero = || std::array::from_fn(|_| Rational::zero());
    let mut out: Vec<Vec<[Rational; 3]>> = (0..=3 * ns)
        .map(|_| (0..=3 * nw).map(|_| zero()).collect())
        .collect();
    let rounded = |v: V3, c: f64| -> Result<[Rational; 3], Refusal> {
        Ok([round(v[0] * c)?, round(v[1] * c)?, round(v[2] * c)?])
    };
    for i in 0..=ns {
        for j in 0..=nw {
            let n = nodes[i][j];
            let p = match fixed(i, j) {
                Some(p) => p,
                None => rounded(n.p, 1.0)?,
            };
            let s = rounded(n.s, hs / 3.0)?;
            let w = rounded(n.w, hw / 3.0)?;
            let sw = rounded(n.sw, hs * hw / 9.0)?;
            for di in [-1i64, 0, 1] {
                for dj in [-1i64, 0, 1] {
                    let (a, b) = (3 * i as i64 + di, 3 * j as i64 + dj);
                    if a < 0 || b < 0 || a > 3 * ns as i64 || b > 3 * nw as i64 {
                        continue;
                    }
                    let (ci, cj) = (Rational::from_i64(di), Rational::from_i64(dj));
                    let cij = Rational::from_i64(di * dj);
                    out[a as usize][b as usize] = std::array::from_fn(|k| {
                        &(&(&p[k] + &(&ci * &s[k])) + &(&cj * &w[k])) + &(&cij * &sw[k])
                    });
                }
            }
        }
    }
    Ok(out)
}

fn to_f64(net: &[Vec<[Rational; 3]>]) -> Vec<Vec<V3>> {
    net.iter()
        .map(|row| row.iter().map(|p| [f(&p[0]), f(&p[1]), f(&p[2])]).collect())
        .collect()
}

fn bernstein(t: f64) -> [f64; 4] {
    let s = 1.0 - t;
    [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t]
}

/// The fitted net's point at (s, w), in its piecewise Bezier cells.
fn evaluate(net: &[Vec<V3>], s: f64, w: f64) -> V3 {
    let ns = (net.len() - 1) / 3;
    let nw = (net[0].len() - 1) / 3;
    let (ci, ti) = cell(s, ns);
    let (cj, tj) = cell(w, nw);
    let (bs, bw) = (bernstein(ti), bernstein(tj));
    let mut out = [0.0; 3];
    for a in 0..4 {
        for b in 0..4 {
            let c = net[3 * ci + a][3 * cj + b];
            for k in 0..3 {
                out[k] += bs[a] * bw[b] * c[k];
            }
        }
    }
    out
}

fn cell(t: f64, n: usize) -> (usize, f64) {
    let x = (t * n as f64).clamp(0.0, n as f64);
    let i = (x.floor() as usize).min(n - 1);
    (i, x - i as f64)
}

fn distance(a: V3, b: V3) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

/// One wall's face map, its fitted net and the largest checked residual.
struct Wall {
    net: Vec<Vec<[Rational; 3]>>,
}

/// Fits the walls of one loop to within `target` mm at every checked sample.
#[allow(clippy::too_many_arguments)]
fn fit_loop(
    outline: &Outline,
    corners_sharp: &[bool],
    height: f64,
    lift: &dyn Fn(V2, f64) -> V3,
    exact_bottom: &[Option<RPoint3>],
    bands: usize,
    target: f64,
    checks: &mut crate::general_sweep::SweepChecks,
    dec: &mut Decider,
) -> Result<Vec<Wall>, Refusal> {
    let n = outline.pieces.len();
    // An offset past a wall's centre of curvature folds the wall back.
    for k in 0..n {
        for i in 0..=64 {
            let t = i as f64 / 64.0;
            let h = 1e-6;
            let (lo, hi) = ((t - h).max(0.0), (t + h).min(1.0));
            let bottom = [outline.wall(k, hi, 0.0), outline.wall(k, lo, 0.0)];
            let top = [outline.wall(k, hi, height), outline.wall(k, lo, height)];
            let along = [bottom[0][0] - bottom[1][0], bottom[0][1] - bottom[1][1]];
            let moved = [top[0][0] - top[1][0], top[0][1] - top[1][1]];
            if along[0] * moved[0] + along[1] * moved[1] <= 0.0 {
                return Err(refused(
                    "the taper moves a curved wall past its centre of curvature",
                ));
            }
        }
    }
    let mut nw = bands;
    let mut ns = vec![2usize; n];
    for _round in 0..8 {
        dec.charge_work(1)?;
        // Corner parameters at every w node and at half steps, for derivatives.
        let corner_at = |k: usize, z: f64| -> Result<[f64; 2], Refusal> {
            if !corners_sharp[k] {
                return Ok([1.0, 0.0]);
            }
            let mut guess = [1.0, 0.0];
            let steps = 8;
            for i in 1..=steps {
                guess = outline.corner(k, z * i as f64 / steps as f64, guess)?;
            }
            Ok(guess)
        };
        let map = |k: usize, s: f64, w: f64| -> Result<V3, Refusal> {
            let z = w * height;
            let lo = corner_at(k, z)?[1];
            let hi = corner_at((k + 1) % n, z)?[0];
            Ok(lift(outline.wall(k, lo + s * (hi - lo), z), z))
        };
        let mut walls = Vec::with_capacity(n);
        let mut worst_s: f64 = 0.0;
        let mut worst_w: f64 = 0.0;
        let mut seams: Vec<Vec<(V3, V3)>> = Vec::with_capacity(n);
        let h = 1e-5;
        for k in 0..n {
            let mut row = Vec::with_capacity(nw + 1);
            for j in 0..=nw {
                catallax_numbers::tick();
                let w = j as f64 / nw as f64;
                let p = map(k, 0.0, w)?;
                let up = map(k, 0.0, (w + h).min(1.0))?;
                let down = map(k, 0.0, (w - h).max(0.0))?;
                let span = (w + h).min(1.0) - (w - h).max(0.0);
                row.push((p, std::array::from_fn(|c| (up[c] - down[c]) / span)));
            }
            seams.push(row);
        }
        for k in 0..n {
            let (cs, cw) = (ns[k], nw);
            let mut nodes = vec![vec![]; cs + 1];
            for (i, column) in nodes.iter_mut().enumerate() {
                let s = i as f64 / cs as f64;
                for j in 0..=cw {
                    catallax_numbers::tick();
                    let w = j as f64 / cw as f64;
                    let at = |ds: f64, dw: f64| {
                        map(k, (s + ds).clamp(0.0, 1.0), (w + dw).clamp(0.0, 1.0))
                    };
                    let ss = (s + h).min(1.0) - (s - h).max(0.0);
                    let ww = (w + h).min(1.0) - (w - h).max(0.0);
                    let (sp, sm) = (at(h, 0.0)?, at(-h, 0.0)?);
                    let (wp, wm) = (at(0.0, h)?, at(0.0, -h)?);
                    let (pp, pm, mp, mm) = (at(h, h)?, at(h, -h)?, at(-h, h)?, at(-h, -h)?);
                    let mut node = Node {
                        p: map(k, s, w)?,
                        s: std::array::from_fn(|c| (sp[c] - sm[c]) / ss),
                        w: std::array::from_fn(|c| (wp[c] - wm[c]) / ww),
                        sw: std::array::from_fn(|c| (pp[c] - pm[c] - mp[c] + mm[c]) / (ss * ww)),
                    };
                    // Side rows are shared with the neighbours: the seam data
                    // of corner k at s = 0, of corner k + 1 at s = 1.
                    if i == 0 {
                        (node.p, node.w) = seams[k][j];
                    } else if i == cs {
                        (node.p, node.w) = seams[(k + 1) % n][j];
                    }
                    column.push(node);
                }
            }
            // Shared corners: an exact profile vertex at the bottom where
            // there is one, otherwise the seam's rounded end, the same for
            // both walls that meet there.
            let corner = |c: usize, j: usize| -> Option<[Rational; 3]> {
                let (p, _) = seams[c % n][j];
                match (j, &exact_bottom[c % n]) {
                    (0, Some(e)) => Some([e.x.clone(), e.y.clone(), e.z.clone()]),
                    _ => round(p[0])
                        .and_then(|x| Ok([x, round(p[1])?, round(p[2])?]))
                        .ok(),
                }
            };
            let fixed = |i: usize, j: usize| -> Option<[Rational; 3]> {
                if j != 0 && j != cw {
                    return None;
                }
                if i == 0 {
                    corner(k, j)
                } else if i == cs {
                    corner(k + 1, j)
                } else {
                    None
                }
            };
            let fitted = net(&nodes, 1.0 / cs as f64, 1.0 / cw as f64, &fixed)?;
            let approximate = to_f64(&fitted);
            for i in 0..cs {
                for j in 0..cw {
                    // A 4 by 4 grid inside the cell, and 4 points along each
                    // of its sides.
                    let mut samples = Vec::with_capacity(32);
                    for x in [0.125, 0.375, 0.625, 0.875] {
                        for y in [0.125, 0.375, 0.625, 0.875] {
                            samples.push((x, y, None));
                        }
                        samples.push((x, 0.0, Some(true)));
                        samples.push((x, 1.0, Some(true)));
                        samples.push((0.0, x, Some(false)));
                        samples.push((1.0, x, Some(false)));
                    }
                    for (a, b, along) in samples {
                        catallax_numbers::tick();
                        let (s, w) = ((i as f64 + a) / cs as f64, (j as f64 + b) / cw as f64);
                        let error = distance(evaluate(&approximate, s, w), map(k, s, w)?);
                        checks.checked_points += 1;
                        match along {
                            Some(true) => worst_s = worst_s.max(error),
                            Some(false) => worst_w = worst_w.max(error),
                            None => {
                                worst_s = worst_s.max(error);
                                worst_w = worst_w.max(error);
                            }
                        }
                    }
                }
            }
            walls.push(Wall { net: fitted });
        }
        let worst = worst_s.max(worst_w);
        if worst <= target {
            checks.max_sample_error_mm = checks.max_sample_error_mm.max(worst);
            return Ok(walls);
        }
        if worst_s > target {
            for x in &mut ns {
                *x *= 2;
            }
        }
        if worst_w > target {
            nw *= 2;
        }
    }
    Err(refused(
        "the fitted taper did not reach the stated tolerance",
    ))
}

fn pieces_of(segments: &[Arc]) -> Vec<Piece> {
    let mut out = Vec::new();
    for s in segments {
        let kind = kind_of(s);
        // Each wall turns through at most an eighth of a turn, so that its
        // patch projects one to one; a closed segment alone in its loop
        // always splits, so that no wall meets itself.
        let parts = parts_of(&kind, s.full);
        for part in 0..parts {
            out.push(Piece {
                ids: s.ids.clone(),
                kind: match &kind {
                    Kind::Line(a, b) => Kind::Line(*a, *b),
                    Kind::Arc {
                        centre,
                        radius,
                        from,
                        turn,
                    } => Kind::Arc {
                        centre: *centre,
                        radius: *radius,
                        from: *from,
                        turn: *turn,
                    },
                    Kind::Bezier(c) => Kind::Bezier(c.clone()),
                },
                range: [part as f64 / parts as f64, (part + 1) as f64 / parts as f64],
            });
        }
    }
    out
}

/// A segment's shape in profile coordinates.
fn kind_of(s: &Arc) -> Kind {
    if let Some(controls) = &s.bezier {
        let mut points: Vec<V2> = controls.iter().map(p2).collect();
        if points.first() != Some(&p2(&s.start)) {
            points.insert(0, p2(&s.start));
        }
        if points.last() != Some(&p2(&s.end)) {
            points.push(p2(&s.end));
        }
        Kind::Bezier(points)
    } else if let Some((c, radius_sq, turn)) = &s.circle {
        let centre = p2(c);
        let start = p2(&s.start);
        let end = p2(&s.end);
        let from = (start[1] - centre[1]).atan2(start[0] - centre[0]);
        let to = (end[1] - centre[1]).atan2(end[0] - centre[0]);
        let tau = std::f64::consts::TAU;
        let sweep = if s.full {
            tau
        } else {
            let mut d = if *turn == Turn::Ccw {
                to - from
            } else {
                from - to
            };
            d = d.rem_euclid(tau);
            if d == 0.0 { tau } else { d }
        };
        Kind::Arc {
            centre,
            radius: f(radius_sq).sqrt(),
            from,
            turn: if *turn == Turn::Ccw { sweep } else { -sweep },
        }
    } else {
        Kind::Line(p2(&s.start), p2(&s.end))
    }
}

/// How many walls a segment's turning needs, at most an eighth of a turn each.
fn parts_of(kind: &Kind, full: bool) -> usize {
    let turning = match kind {
        Kind::Line(..) => 0.0,
        Kind::Arc { turn, .. } => turn.abs(),
        Kind::Bezier(_) => {
            let piece = Piece {
                ids: Vec::new(),
                kind: match kind {
                    Kind::Bezier(c) => Kind::Bezier(c.clone()),
                    _ => unreachable!("a Bezier kind"),
                },
                range: [0.0, 1.0],
            };
            let samples = 256;
            let mut total = 0.0;
            let mut last: Option<f64> = None;
            for i in 0..=samples {
                let d = piece.local(i as f64 / samples as f64).1;
                let angle = d[1].atan2(d[0]);
                if let Some(previous) = last {
                    let mut step = angle - previous;
                    while step > std::f64::consts::PI {
                        catallax_numbers::tick();
                        step -= std::f64::consts::TAU;
                    }
                    while step < -std::f64::consts::PI {
                        catallax_numbers::tick();
                        step += std::f64::consts::TAU;
                    }
                    total += step.abs();
                }
                last = Some(angle);
            }
            total
        }
    };
    let parts = (turning / std::f64::consts::FRAC_PI_4).ceil() as usize;
    parts.max(if full { 4 } else { 1 })
}

/// Whether consecutive segments meet tangentially, from their exact end tangents.
fn tangent_junction(before: &Arc, after: &Arc) -> Result<bool, Refusal> {
    let end_tangent = |s: &Arc| -> [Rational; 2] {
        if let Some(controls) = &s.bezier {
            let n = controls.len();
            let last = &s.end;
            let prev = if controls.last() == Some(last) {
                &controls[n - 2]
            } else {
                &controls[n - 1]
            };
            [&last[0] - &prev[0], &last[1] - &prev[1]]
        } else if let Some((c, _, turn)) = &s.circle {
            let r = [&s.end[0] - &c[0], &s.end[1] - &c[1]];
            if *turn == Turn::Ccw {
                [-r[1].clone(), r[0].clone()]
            } else {
                [r[1].clone(), -r[0].clone()]
            }
        } else {
            [&s.end[0] - &s.start[0], &s.end[1] - &s.start[1]]
        }
    };
    let start_tangent = |s: &Arc| -> [Rational; 2] {
        if let Some(controls) = &s.bezier {
            let first = &s.start;
            let next = if controls.first() == Some(first) {
                &controls[1]
            } else {
                &controls[0]
            };
            [&next[0] - &first[0], &next[1] - &first[1]]
        } else if let Some((c, _, turn)) = &s.circle {
            let r = [&s.start[0] - &c[0], &s.start[1] - &c[1]];
            if *turn == Turn::Ccw {
                [-r[1].clone(), r[0].clone()]
            } else {
                [r[1].clone(), -r[0].clone()]
            }
        } else {
            [&s.end[0] - &s.start[0], &s.end[1] - &s.start[1]]
        }
    };
    let a = end_tangent(before);
    let b = start_tangent(after);
    let cross = &a[0] * &b[1] - &a[1] * &b[0];
    let dot = &a[0] * &b[0] + &a[1] * &b[1];
    if !cross.is_zero() {
        return Ok(false);
    }
    if dot.sign() != Sign::Positive {
        return Err(refused(
            "an outline that turns back on itself has no tapered corner",
        ));
    }
    Ok(true)
}

/// Builds the fitted tapered prism and its sampled fitting record.
pub(crate) fn build(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    distance: &Rational,
    sine_over_cosine: f64,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(BodyId, Rational, crate::general_sweep::SweepChecks), Refusal> {
    let mut checks = crate::general_sweep::SweepChecks {
        sections: 0,
        checked_points: 0,
        max_sample_error_mm: 0.0,
        max_profile_sample_error_mm: 0.0,
        max_motion_endpoint_error_mm: None,
        proved_wall_bound_mm: None,
        rail_bounds_mm: Vec::new(),
    };
    let target = f(tolerance) / 4.0;
    let frame = match &profile.ellipse_frame {
        Some(e) => {
            let x = e.forward(&[Rational::one(), Rational::zero()]);
            let y = e.forward(&[Rational::zero(), Rational::one()]);
            Frame {
                columns: [p2(&x), p2(&y)],
            }
        }
        None => Frame {
            columns: [[1.0, 0.0], [0.0, 1.0]],
        },
    };
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let positive = distance.sign() == Sign::Positive;
    let height = f(&distance.abs());
    let along = if positive { 1.0 } else { -1.0 };
    // The pose is rigid with rational entries: its image of local x, y and z.
    let origin = profile.world(&[Rational::zero(), Rational::zero()], &RVector3::zero());
    let ex = profile
        .world(&[Rational::one(), Rational::zero()], &RVector3::zero())
        .minus(&origin);
    let ey = profile
        .world(&[Rational::zero(), Rational::one()], &RVector3::zero())
        .minus(&origin);
    // With an ellipse frame, world() maps profile coordinates; undo it for
    // the sketch axes.
    let (ex, ey) = match &profile.ellipse_frame {
        Some(_) => {
            let base = crate::profile::rational_point(
                &profile.pose,
                &RPoint3::new(Rational::zero(), Rational::zero(), Rational::zero()),
            );
            let x = crate::profile::rational_point(
                &profile.pose,
                &RPoint3::new(Rational::one(), Rational::zero(), Rational::zero()),
            )
            .minus(&base);
            let y = crate::profile::rational_point(
                &profile.pose,
                &RPoint3::new(Rational::zero(), Rational::one(), Rational::zero()),
            )
            .minus(&base);
            (x, y)
        }
        None => (ex, ey),
    };
    let o = [f(&origin.x), f(&origin.y), f(&origin.z)];
    let (ax, ay, az) = (
        [f(&ex.x), f(&ex.y), f(&ex.z)],
        [f(&ey.x), f(&ey.y), f(&ey.z)],
        [f(&normal.x), f(&normal.y), f(&normal.z)],
    );
    let lift = move |q: V2, z: f64| -> V3 {
        std::array::from_fn(|c| o[c] + ax[c] * q[0] + ay[c] * q[1] + az[c] * z * along)
    };
    let mut lumps = Vec::new();
    let mut radius = Rational::zero();
    for (outer, boundary) in profile
        .loops
        .iter()
        .enumerate()
        .filter(|(_, b)| b.depth % 2 == 0)
    {
        let indices: Vec<_> = std::iter::once(outer)
            .chain(profile.loops.iter().enumerate().filter_map(|(i, b)| {
                (b.parent == Some(outer) && b.depth == boundary.depth + 1).then_some(i)
            }))
            .collect();
        let mut bottom_paths = Vec::new();
        let mut top_paths = Vec::new();
        let mut faces = Vec::new();
        for index in indices {
            let segments = &profile.loops[index].segments;
            // Each attempt splits the curved walls finer, until every patch
            // has a proved one-to-one projection.
            let mut attempt = 0u32;
            let LoopFit {
                pieces,
                levels,
                patches,
            } = loop {
                catallax_numbers::tick();
                match fit_patches(
                    profile,
                    segments,
                    attempt,
                    &frame,
                    sine_over_cosine,
                    height,
                    &lift,
                    target,
                    &mut checks,
                    dec,
                ) {
                    Err(refusal)
                        if refusal.code == "shapes.rational-patch-unproven" && attempt < 4 =>
                    {
                        attempt += 1;
                    }
                    other => break other?,
                }
            };
            let n = pieces.len();
            let bands = patches[0].len();
            for patch in patches.iter().flatten() {
                for p in patch.carrier().controls() {
                    catallax_numbers::tick();
                    if let Some(p) = p.as_rational() {
                        radius = radius.max(p.x.abs() + p.y.abs() + p.z.abs());
                    }
                }
            }
            // Corner k's vertices from the bottom up, one per band level.
            let vertices: Vec<Vec<VertexId>> = levels
                .iter()
                .map(|corner| corner.iter().map(|p| vertex(model, p)).collect())
                .collect();
            // Seam k, band b: the side row at s = 0 of wall k and at s = 1 of
            // wall k - 1.
            let seams: Vec<Vec<EdgeId>> = (0..n)
                .map(|k| {
                    (0..bands)
                        .map(|b| {
                            edge(
                                model,
                                Curve::BSpline(patches[k][b].boundary(SplineBoundary::UMin)),
                                [vertices[k][b], vertices[k][b + 1]],
                            )
                        })
                        .collect()
                })
                .collect();
            let forward = if positive {
                Sense::Same
            } else {
                Sense::Reversed
            };
            let mut start_path = Vec::with_capacity(n);
            let mut end_path = Vec::with_capacity(n);
            for k in 0..n {
                let next = (k + 1) % n;
                // Row b of wall k: the bottom row of band b, and the top row
                // of the last band.
                let rows: Vec<EdgeId> = (0..=bands)
                    .map(|b| {
                        let curve = if b < bands {
                            patches[k][b].boundary(SplineBoundary::VMin)
                        } else {
                            patches[k][bands - 1].boundary(SplineBoundary::VMax)
                        };
                        edge(
                            model,
                            Curve::BSpline(curve),
                            [vertices[k][b], vertices[next][b]],
                        )
                    })
                    .collect();
                start_path.push((rows[0], crate::extrude::reverse(forward)));
                end_path.push((rows[bands], forward));
                for b in 0..bands {
                    catallax_numbers::tick();
                    let mut path = vec![
                        (rows[b], Sense::Same),
                        (seams[next][b], Sense::Same),
                        (rows[b + 1], Sense::Reversed),
                        (seams[k][b], Sense::Reversed),
                    ];
                    if !positive {
                        path = path
                            .into_iter()
                            .rev()
                            .map(|(e, s)| (e, crate::extrude::reverse(s)))
                            .collect();
                    }
                    let origins = pieces[k]
                        .ids
                        .iter()
                        .map(|segment| Origin {
                            step: step.clone(),
                            role: Role::Side {
                                segment: segment.clone(),
                                path: None,
                            },
                        })
                        .collect();
                    faces.push(crate::extrude::face(
                        model,
                        Surface::BSpline(SplineSupport::RationalPatch(patches[k][b].clone())),
                        forward,
                        vec![path],
                        None,
                        origins,
                    ));
                }
            }
            if positive {
                start_path.reverse();
            } else {
                end_path.reverse();
            }
            bottom_paths.push(start_path);
            top_paths.push(end_path);
            checks.sections += n * bands;
        }
        let reference = profile.pose.apply_vector(
            &RVector3::new(Rational::one(), Rational::zero(), Rational::zero()).to_real(),
        );
        let origin = profile.pose.apply_point(&RPoint3::origin().to_real());
        let forward = if positive {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let cap = |role: Role| {
            vec![Origin {
                step: step.clone(),
                role,
            }]
        };
        let start = crate::extrude::face(
            model,
            Surface::Plane(Plane {
                origin: origin.clone(),
                normal: normal.clone().into(),
                ref_dir: reference.clone(),
            }),
            crate::extrude::reverse(forward),
            bottom_paths,
            None,
            cap(Role::Start),
        );
        let end = crate::extrude::face(
            model,
            Surface::Plane(Plane {
                origin: origin.plus(&normal.scaled(distance).to_real()),
                normal: normal.clone().into(),
                ref_dir: reference,
            }),
            forward,
            top_paths,
            None,
            cap(Role::End),
        );
        let mut all = vec![start, end];
        all.extend(faces);
        let shell = model.add_shell(Shell { faces: all });
        lumps.push(model.add_lump(Lump {
            shells: vec![shell],
        }));
    }
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    Ok((body, radius, checks))
}

/// A loop's fit: its pieces, the corner points at every band level, and
/// each wall's band patches from the bottom up.
struct LoopFit {
    pieces: Vec<Piece>,
    levels: Vec<Vec<RPoint3>>,
    patches: Vec<Vec<RationalPatch>>,
}

/// The fitted walls of one loop as exact patches. Each wall is cut into
/// `2^attempt` bands of equal height, so that every band patch keeps a
/// one-to-one projection where the offset nears a centre of curvature.
#[allow(clippy::too_many_arguments)]
fn fit_patches(
    profile: &Profile,
    segments: &[Arc],
    attempt: u32,
    frame: &Frame,
    slope: f64,
    height: f64,
    lift: &dyn Fn(V2, f64) -> V3,
    target: f64,
    checks: &mut crate::general_sweep::SweepChecks,
    dec: &mut Decider,
) -> Result<LoopFit, Refusal> {
    let bands = 1usize << attempt;
    let pieces = pieces_of(segments);
    let n = pieces.len();
    // Junction k is the start of piece k: sharp only where a segment starts
    // and meets the previous one at an angle.
    let mut sharp = Vec::with_capacity(n);
    let mut exact_bottom = Vec::with_capacity(n);
    let mut owner = Vec::with_capacity(n);
    for (i, s) in segments.iter().enumerate() {
        for part in 0..parts_of(&kind_of(s), s.full) {
            owner.push((i, part));
        }
    }
    for &(i, part) in &owner {
        if part > 0 {
            sharp.push(false);
            exact_bottom.push(None);
        } else {
            let before = &segments[(i + segments.len() - 1) % segments.len()];
            sharp.push(!tangent_junction(before, &segments[i])?);
            exact_bottom.push(Some(profile.world(&segments[i].start, &RVector3::zero())));
        }
    }
    let outline = Outline {
        pieces: &pieces,
        frame,
        slope,
    };
    let walls = fit_loop(
        &outline,
        &sharp,
        height,
        lift,
        &exact_bottom,
        bands,
        target,
        checks,
        dec,
    )?;
    let point = |p: &[Rational; 3]| RPoint3::new(p[0].clone(), p[1].clone(), p[2].clone());
    let columns = walls[0].net[0].len();
    let per_band = (columns - 1) / bands;
    let levels = walls
        .iter()
        .map(|w| {
            (0..=bands)
                .map(|b| point(&w.net[0][b * per_band]))
                .collect()
        })
        .collect();
    let knots = |count: usize| {
        let spans = (count - 1) / 3;
        let mut k = vec![Rational::zero(); 4];
        for i in 1..spans {
            let t = Rational::from_ratio(i as i64, spans as i64).expect("span");
            k.extend(std::iter::repeat_n(t, 3));
        }
        k.extend(std::iter::repeat_n(Rational::one(), 4));
        k
    };
    let mut patches = Vec::with_capacity(n);
    for wall in &walls {
        let rows = wall.net.len();
        let mut stack = Vec::with_capacity(bands);
        for b in 0..bands {
            let controls = wall
                .net
                .iter()
                .flat_map(|row| row[b * per_band..=(b + 1) * per_band].iter())
                .map(|p| Point3::from(point(p)))
                .collect();
            let carrier = BSplineSurface::new(
                [3, 3],
                [knots(rows), knots(per_band + 1)],
                [rows, per_band + 1],
                controls,
                vec![catallax_numbers::Real::one(); rows * (per_band + 1)],
                dec,
            )?;
            stack.push(RationalPatch::new(carrier, dec)?);
        }
        patches.push(stack);
    }
    Ok(LoopFit {
        pieces,
        levels,
        patches,
    })
}

fn vertex(model: &mut Model, p: &RPoint3) -> VertexId {
    let point = model
        .geom_mut()
        .add_point(PointDef::Explicit(p.clone().into()));
    model.add_vertex(Vertex {
        point,
        tolerance: None,
    })
}

fn edge(model: &mut Model, curve: Curve, ends: [VertexId; 2]) -> EdgeId {
    let curve = model.geom_mut().add_curve(curve);
    model.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: Some(ends[0]),
        end: Some(ends[1]),
        tolerance: None,
    })
}
