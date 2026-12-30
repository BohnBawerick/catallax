//! Binary64 crossings of two strokes on the sheet, for the pairs the exact
//! cuts do not cover, and the folds and cusps of spline strokes.
//!
//! Crossings follow OpenCASCADE's `IntCurve_IntPolyPolyGen`: localise by
//! polygons, then refine each candidate with Newton's method on the two
//! curves (`IntCurve_ExactIntersectionPoint`). The polygons here are the
//! Bezier control polygons of the strokes' rational pieces, halved until each
//! is flat within rule T1's floor (Lane and Riesenfeld, "A theoretical
//! development for the computer generation and display of piecewise
//! polynomial surfaces", IEEE PAMI 2, 1980; the convex hull property bounds
//! each half, Farin, section 15.3). SMLib's curve intersector subdivides the
//! same way.

use super::super::float::above;
use super::geo::{Geo, Sheet, distance, split};
use catallax_shapes::binary64::{Jet, climb};

/// Source: judgement, as in `spline.rs`. Newton's method converges
/// quadratically from a flat leaf; sixteen steps only end one that stalls.
pub(super) const SOLVE_STEPS: usize = 16;

/// Source: the binary64 significand. After 52 halvings a piece's parameter
/// interval is below the resolution of its parameter, so halving further
/// changes nothing.
const DEPTH: usize = 52;

/// A crossing of two strokes on the sheet: the parameters on each and the
/// sheet distance left between the two points.
#[derive(Clone, Copy, Debug)]
pub(super) struct Crossing {
    pub t: f64,
    pub u: f64,
    pub residual: f64,
}

type H2 = [f64; 3];

fn project(sheet: &Sheet, ctrl: &[[f64; 4]]) -> Vec<H2> {
    ctrl.iter()
        .map(|h| {
            let p = [h[0], h[1], h[2]];
            [
                super::super::float::dot(p, sheet.e1),
                super::super::float::dot(p, sheet.e2),
                h[3],
            ]
        })
        .collect()
}

fn cartesian(h: &H2) -> [f64; 2] {
    [h[0] / h[2], h[1] / h[2]]
}

fn bounds(ctrl: &[H2]) -> [f64; 4] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    for h in ctrl {
        let [x, y] = cartesian(h);
        b = [b[0].min(x), b[1].min(y), b[2].max(x), b[3].max(y)];
    }
    b
}

fn sub2(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

fn cross2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}

fn dot2(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// Whether the piece is its chord within `tol`: every control point lies that
/// near the chord's line, and none goes back along it, or past its end, by
/// more. A curve seen edge on turns back on its own line, so its piece round
/// the turn lies on the chord's line but reaches past the chord's end.
fn flat(ctrl: &[H2], tol: f64) -> bool {
    let (p0, p1) = (cartesian(&ctrl[0]), cartesian(&ctrl[ctrl.len() - 1]));
    let chord = sub2(p1, p0);
    let length = dot2(chord, chord).sqrt();
    let mut reached = 0.0_f64;
    ctrl[1..].iter().all(|h| {
        let q = sub2(cartesian(h), p0);
        if length > 0.0 {
            let along = dot2(chord, q) / length;
            reached = reached.max(along);
            cross2(chord, q).abs() / length <= tol && reached - along <= tol
        } else {
            dot2(q, q).sqrt() <= tol
        }
    })
}

/// How two flat pieces' chords meet.
enum Meet {
    /// They cross at these local parameters.
    Cross(f64, f64),
    /// They run together over this local stretch of the first, and this
    /// one of the second, end matching end.
    Run([f64; 2], [f64; 2]),
}

/// Where two flat pieces' chords meet, as local parameters.
fn chords(a: &[H2], b: &[H2], tol: f64) -> Option<Meet> {
    let (p0, p1) = (cartesian(&a[0]), cartesian(&a[a.len() - 1]));
    let (q0, q1) = (cartesian(&b[0]), cartesian(&b[b.len() - 1]));
    let (dp, dq) = (sub2(p1, p0), sub2(q1, q0));
    let (lp, lq) = (dot2(dp, dp).sqrt(), dot2(dq, dq).sqrt());
    let den = cross2(dp, dq);
    let r = sub2(q0, p0);
    if den.abs() <= tol * (lp + lq) {
        // Parallel within the floor: a crossing only where they run
        // together, and then at both ends of the common stretch.
        if lp == 0.0 || lq == 0.0 {
            return (dot2(r, r).sqrt() <= 2.0 * tol).then_some(Meet::Cross(0.0, 0.0));
        }
        if cross2(dp, r).abs() / lp > 2.0 * tol {
            return None;
        }
        let s0 = dot2(r, dp) / (lp * lp);
        let s1 = dot2(sub2(q1, p0), dp) / (lp * lp);
        let (lo, hi) = (s0.min(s1).max(0.0), s0.max(s1).min(1.0));
        // The same stretch on the second chord.
        let on_b = |s: f64| {
            let p = [p0[0] + s * dp[0], p0[1] + s * dp[1]];
            (dot2(sub2(p, q0), dq) / (lq * lq)).clamp(0.0, 1.0)
        };
        return (lo <= hi).then_some(Meet::Run([lo, hi], [on_b(lo), on_b(hi)]));
    }
    let s = cross2(r, dq) / den;
    let t = cross2(r, dp) / den;
    let (ea, eb) = (
        if lp > 0.0 { tol / lp } else { 1.0 },
        if lq > 0.0 { tol / lq } else { 1.0 },
    );
    if s < -ea || s > 1.0 + ea || t < -eb || t > 1.0 + eb {
        return None;
    }
    Some(Meet::Cross(s.clamp(0.0, 1.0), t.clamp(0.0, 1.0)))
}

/// What the search found on one pair of pieces, in local parameters: the
/// common stretches on the first piece in `runs`, on the second in
/// `runs_b`.
#[derive(Default)]
struct Found {
    crossings: Vec<(f64, f64)>,
    runs: Vec<[f64; 2]>,
    runs_b: Vec<[f64; 2]>,
}

#[allow(clippy::too_many_arguments)]
fn search(
    a: &[H2],
    ra: [f64; 2],
    b: &[H2],
    rb: [f64; 2],
    depth: usize,
    tol: f64,
    out: &mut Found,
    work: &mut u64,
) {
    *work += 1;
    let (ba, bb) = (bounds(a), bounds(b));
    if ba[0] > bb[2] + tol || bb[0] > ba[2] + tol || ba[1] > bb[3] + tol || bb[1] > ba[3] + tol {
        return;
    }
    let fa = depth >= DEPTH || flat(a, tol);
    let fb = depth >= DEPTH || flat(b, tol);
    if fa && fb {
        match chords(a, b, tol) {
            Some(Meet::Cross(s, t)) => out
                .crossings
                .push((ra[0] + s * (ra[1] - ra[0]), rb[0] + t * (rb[1] - rb[0]))),
            Some(Meet::Run([lo, hi], [u0, u1])) => {
                out.runs
                    .push([ra[0] + lo * (ra[1] - ra[0]), ra[0] + hi * (ra[1] - ra[0])]);
                out.runs_b
                    .push([rb[0] + u0 * (rb[1] - rb[0]), rb[0] + u1 * (rb[1] - rb[0])]);
            }
            None => {}
        }
        return;
    }
    let size = |x: [f64; 4]| (x[2] - x[0]).max(x[3] - x[1]);
    if !fa && (fb || size(ba) >= size(bb)) {
        let (left, right) = split(a, 0.5);
        let mid = (ra[0] + ra[1]) / 2.0;
        search(&left, [ra[0], mid], b, rb, depth + 1, tol, out, work);
        search(&right, [mid, ra[1]], b, rb, depth + 1, tol, out, work);
    } else {
        let (left, right) = split(b, 0.5);
        let mid = (rb[0] + rb[1]) / 2.0;
        search(a, ra, &left, [rb[0], mid], depth + 1, tol, out, work);
        search(a, ra, &right, [mid, rb[1]], depth + 1, tol, out, work);
    }
}

/// Whether the steps between consecutive control points of a piece on the
/// sheet all lie in one open half-plane, so that the piece moves strictly
/// forward along some sheet direction and cannot cross itself.
///
/// Source: the quotient rule on the rational Bezier form
/// `C = sum w_i B_i P_i / W` gives
/// `C' = sum_{i > j} w_i w_j (B_i' B_j - B_i B_j') (P_i - P_j) / W^2`, and
/// `B_i' B_j - B_i B_j'` is nonnegative for `i > j` because `B_k' / B_k =
/// k / t - (n - k) / (1 - t)` grows with `k` (Floater, "Derivatives of
/// rational Bezier curves", CAGD 9, 1992, derives the same nonnegative
/// form). So with positive weights the sheet derivative lies in the cone of
/// the forward differences `P_i - P_j`, each a sum of consecutive steps.
/// Sederberg and Meyers ("Loop detection in surface patch intersections",
/// CAGD 5, 1988) rule out loops with the same cone test.
fn monotone(ctrl: &[H2]) -> bool {
    let mut angles: Vec<f64> = ctrl
        .windows(2)
        .filter_map(|w| {
            let d = sub2(cartesian(&w[1]), cartesian(&w[0]));
            above(dot2(d, d), 0.0).then(|| d[1].atan2(d[0]))
        })
        .collect();
    if angles.is_empty() {
        return true;
    }
    angles.sort_by(f64::total_cmp);
    let n = angles.len();
    // The steps lie in an open half-plane exactly when some gap between
    // their directions, taken round the circle, exceeds a half turn.
    let widest = (0..n)
        .map(|i| {
            if i + 1 < n {
                angles[i + 1] - angles[i]
            } else {
                angles[0] + std::f64::consts::TAU - angles[n - 1]
            }
        })
        .fold(0.0, f64::max);
    above(widest, std::f64::consts::PI)
}

/// Crossings of one piece with itself on the sheet: a piece that is not
/// [`monotone`] is halved, the halves searched against each other, and each
/// half against itself. A crossing found where the halves meet is their
/// shared joint, which the caller drops. A piece flat within `tol` holds no
/// crossing the floor can resolve.
fn self_search(a: &[H2], ra: [f64; 2], depth: usize, tol: f64, out: &mut Found, work: &mut u64) {
    *work += 1;
    if depth >= DEPTH || flat(a, tol) || monotone(a) {
        return;
    }
    let (left, right) = split(a, 0.5);
    let mid = (ra[0] + ra[1]) / 2.0;
    search(
        &left,
        [ra[0], mid],
        &right,
        [mid, ra[1]],
        depth + 1,
        tol,
        out,
        work,
    );
    self_search(&left, [ra[0], mid], depth + 1, tol, out, work);
    self_search(&right, [mid, ra[1]], depth + 1, tol, out, work);
}

/// The unit roundoff of a parameter range's largest end, doubled, as in
/// `trace.rs`.
fn resolution(range: [f64; 2]) -> f64 {
    2.0 * f64::EPSILON * range[0].abs().max(range[1].abs()).max(1.0)
}

/// Newton's method on `P_a(t) - P_b(u) = 0` on the sheet, kept inside both
/// ranges. Returns the better of the start and the result.
fn polish(
    sheet: &Sheet,
    a: &Geo,
    ra: [f64; 2],
    b: &Geo,
    rb: [f64; 2],
    start: (f64, f64),
    work: &mut u64,
) -> Crossing {
    let gap = |t: f64, u: f64| {
        let (p, q) = (sheet.project(a.point(t)), sheet.project(b.point(u)));
        let d = sub2(p, q);
        dot2(d, d).sqrt()
    };
    let (mut t, mut u) = start;
    let first = Crossing {
        t,
        u,
        residual: gap(t, u),
    };
    let (res_a, res_b) = (resolution(ra), resolution(rb));
    for _ in 0..SOLVE_STEPS {
        *work += 1;
        let ((pa, da), (pb, db)) = (a.jet(t), b.jet(u));
        let f = sub2(sheet.project(pa), sheet.project(pb));
        let (ja, jb) = (sheet.project(da), sheet.project(db));
        // Columns J = [P_a', -P_b'].
        let det = ja[0] * -jb[1] - -jb[0] * ja[1];
        if det == 0.0 || !det.is_finite() {
            break;
        }
        let dt = (f[0] * -jb[1] - -jb[0] * f[1]) / det;
        let du = (ja[0] * f[1] - ja[1] * f[0]) / det;
        let next = ((t - dt).clamp(ra[0], ra[1]), (u - du).clamp(rb[0], rb[1]));
        let done = (next.0 - t).abs() <= res_a && (next.1 - u).abs() <= res_b;
        (t, u) = next;
        if done {
            break;
        }
    }
    let last = Crossing {
        t,
        u,
        residual: gap(t, u),
    };
    if last.residual <= first.residual {
        last
    } else {
        first
    }
}

/// Crossings of `a` over `ra` with `b` over `rb` on the sheet, within twice
/// `tol`: rule T1's floor, widened by the fits of fitted carriers. With
/// `itself`, the stroke against itself: each pair of distinct pieces, and each
/// piece against itself through [`self_search`], with both parameters cuts.
/// `itself` holds the stroke's cuts at its own cusps, from [`slow_points`],
/// and whether it is drawn all the way round, so that `ra`'s ends are one
/// point and its crossings are read round the loop.
/// Where the two run together on the sheet, only the ends of each common
/// stretch count, with the matching end of the other as `u`; against itself
/// a fold that lies along itself counts, as a curve symmetric about a plane
/// through the view does.
#[allow(clippy::too_many_arguments)]
pub(super) fn crossings(
    sheet: &Sheet,
    a: &Geo,
    ra: [f64; 2],
    b: &Geo,
    rb: [f64; 2],
    itself: Option<(&[f64], bool)>,
    tol: f64,
    work: &mut u64,
) -> Vec<Crossing> {
    let same = itself.is_some();
    let turns = itself.map_or(&[][..], |x| x.0);
    let period = itself.filter(|x| x.1).map(|_| ra[1] - ra[0]);
    // Round a closed stroke, a parameter a turn off `ra` is the same point.
    let home = |t: f64| match period {
        Some(p) if t < ra[0] => t + p,
        Some(p) if t > ra[1] => t - p,
        _ => t,
    };
    let pa = a.pieces(ra[0], ra[1]);
    let pb = b.pieces(rb[0], rb[1]);
    let mut starts = Vec::new();
    // Stretches that run together on the sheet: on `a`, and the same
    // stretch on `b`, matching end to end.
    let mut pairs: Vec<([f64; 2], [f64; 2])> = Vec::new();
    for (i, x) in pa.iter().enumerate() {
        let xa = project(sheet, &x.ctrl);
        if same {
            let mut local = Found::default();
            self_search(&xa, [0.0, 1.0], 0, tol, &mut local, work);
            starts.extend(
                local
                    .crossings
                    .into_iter()
                    .map(|(s, t)| (x.map.native(s), x.map.native(t))),
            );
            pairs.extend(local.runs.into_iter().zip(local.runs_b).map(|(r, q)| {
                (
                    [x.map.native(r[0]), x.map.native(r[1])],
                    [x.map.native(q[0]), x.map.native(q[1])],
                )
            }));
        }
        for (j, y) in pb.iter().enumerate() {
            if same && j <= i {
                continue;
            }
            let yb = project(sheet, &y.ctrl);
            let mut local = Found::default();
            search(&xa, [0.0, 1.0], &yb, [0.0, 1.0], 0, tol, &mut local, work);
            starts.extend(
                local
                    .crossings
                    .into_iter()
                    .map(|(s, t)| (x.map.native(s), y.map.native(t))),
            );
            pairs.extend(local.runs.into_iter().zip(local.runs_b).map(|(r, q)| {
                (
                    [x.map.native(r[0]), x.map.native(r[1])],
                    [y.map.native(q[0]), y.map.native(q[1])],
                )
            }));
        }
    }
    // Against itself, neighbouring leaves meet end to end at one point in
    // space: only two stretches at different depths lie along each other.
    if same {
        let middle = |x: [f64; 2]| a.point((x[0] + x[1]) / 2.0);
        pairs.retain(|(r, q)| distance(middle(*r), middle(*q)) > tol);
    }
    // Leaves of one common stretch touch end to end; merge them. Against
    // itself both stretches lie on `a`.
    let mut runs: Vec<[f64; 2]> = pairs
        .iter()
        .flat_map(|(r, q)| if same { vec![*r, *q] } else { vec![*r] })
        .map(|r| [r[0].min(r[1]), r[0].max(r[1])])
        .collect();
    runs.sort_by(|x, y| x[0].total_cmp(&y[0]));
    let slack = resolution(ra);
    let mut merged: Vec<[f64; 2]> = Vec::new();
    for run in runs {
        match merged.last_mut() {
            Some(last) if run[0] <= last[1] + slack => last[1] = last[1].max(run[1]),
            _ => merged.push(run),
        }
    }
    let within = |t: f64| merged.iter().any(|r| t > r[0] + slack && t < r[1] - slack);
    // The ends of the merged stretches, each with the matching end of the
    // stretch beside it as its partner, then the crossings.
    let mut found: Vec<Crossing> = Vec::new();
    let add = |mut c: Crossing, found: &mut Vec<Crossing>| {
        // Against itself a crossing and its swap are one; keep `t <= u`.
        if same && c.u < c.t {
            (c.t, c.u) = (c.u, c.t);
        }
        // Against itself, neighbouring pieces share their joint: one point
        // in space, not a crossing of two points at different depths.
        if same && distance(a.point(c.t), a.point(c.u)) <= tol {
            return;
        }
        let p = a.point(c.t);
        match found.iter_mut().find(|f| distance(a.point(f.t), p) <= tol) {
            Some(f) if f.residual > c.residual => *f = c,
            Some(_) => {}
            None => found.push(c),
        }
    };
    for (r, q) in &pairs {
        for k in 0..2 {
            let (t, u) = (r[k], q[k]);
            if within(t) && (!same || within(u)) {
                continue;
            }
            add(
                Crossing {
                    t,
                    u,
                    residual: tol,
                },
                &mut found,
            );
        }
    }
    for start in starts {
        if within(start.0) || (same && within(start.1)) {
            continue;
        }
        // Neighbouring pieces show their joint.
        let joint = |t: f64, u: f64| same && distance(a.point(t), a.point(u)) <= tol;
        if joint(start.0, start.1) {
            continue;
        }
        let mut c = polish(sheet, a, ra, b, rb, start, work);
        if c.residual > 2.0 * tol || joint(c.t, c.u) {
            // Where the two only touch they run parallel, and Newton's method
            // loses the crossing the leaves show.
            let (u, residual) = foot(sheet, b, rb, a.point(start.0), start.1, work);
            if residual > 2.0 * tol {
                continue;
            }
            c = Crossing {
                t: start.0,
                u,
                residual,
            };
        }
        add(c, &mut found);
    }
    found.sort_by(|x, y| x.t.total_cmp(&y.t));
    // A chain of crossings whose lenses are no wider than the reach is one
    // common stretch at this tolerance, such as two fitted copies of curves
    // that run together, or stretches the leaves above found in parts: only
    // its ends count. Against itself, `a` between two crossings is compared
    // only with what comes after it, up to `end`, since `a` always lies on
    // the whole of itself.
    let link = |c: &Crossing, e: &Crossing, end: f64, work: &mut u64| {
        let rest = if same { [e.t.max(ra[0]), end] } else { rb };
        (!same || c.u.min(e.u) >= e.t) && {
            let p = a.point(home((c.t + e.t) / 2.0));
            foot(sheet, b, rest, p, (c.u + e.u) / 2.0, work).1 <= 2.0 * tol
        }
    };
    // A closed stroke has no first crossing. One whose later point, near the
    // stroke's end, runs together with the first crossing comes before it,
    // read from that point, a turn back.
    let mut end = rb[1];
    if let Some(period) = period {
        for moved in 0..found.len().saturating_sub(1) {
            let latest =
                (moved.max(1)..found.len()).max_by(|&i, &j| found[i].u.total_cmp(&found[j].u));
            let Some(k) = latest else { break };
            let c = found[k];
            let before = Crossing {
                t: c.u - period,
                u: c.t,
                residual: c.residual,
            };
            if !link(&before, &found[0], c.u, work) {
                break;
            }
            found.remove(k);
            found.insert(0, before);
            end = c.u;
        }
    }
    let mut links: Vec<bool> = found
        .windows(2)
        .map(|w| link(&w[0], &w[1], end, work))
        .collect();
    links.push(false);
    let [x0, y0, x1, y1] = sheet.bounds(a, ra[0], ra[1]);
    let near = (tol * (x1 - x0).max(y1 - y0)).sqrt();
    let apart = |s: f64, t: f64| {
        let d = sub2(
            sheet.project(a.point(home(s))),
            sheet.project(a.point(home(t))),
        );
        dot2(d, d).sqrt()
    };
    // The two sides of one turn of `a` pass within reach of each other next to
    // it, and the turn is a cut already. A real crossing that close closes a
    // loop with two turns (a swallowtail).
    let turning = |c: &Crossing| {
        // Round a closed stroke, the two sides of a turn are the shorter way
        // apart, and the turn may lie a turn of the parameter away.
        let (from, to, shifts) = match period {
            Some(p) if c.u - c.t > p / 2.0 => (c.u - p, c.t, [0.0, -p, p]),
            Some(p) => (c.t, c.u, [0.0, -p, p]),
            None => (c.t, c.u, [0.0; 3]),
        };
        let span = to - from;
        let mut inside = turns.iter().filter_map(|&s| {
            shifts
                .iter()
                .map(|k| s + k)
                .find(|&s| from - span < s && s < to + span)
        });
        match (inside.next(), inside.next()) {
            (Some(turn), None) => [from, (from + turn) / 2.0, (turn + to) / 2.0, to]
                .iter()
                .all(|&t| apart(t, turn) <= near),
            _ => false,
        }
    };
    let mut cuts = Vec::new();
    let mut first = 0;
    for last in 0..found.len() {
        if links[last] {
            continue;
        }
        let (c, e) = (found[first], found[last]);
        first = last + 1;
        // Where `a` only touches itself, it is within reach on a stretch about
        // the touch too short to tell from it: one cut.
        if same && c.t < e.t && !turning(&c) && !turning(&e) && apart(c.t, e.t) <= 4.0 * near {
            cuts.push(Crossing {
                t: (c.t + e.t) / 2.0,
                u: (c.u + e.u) / 2.0,
                residual: c.residual.max(e.residual),
            });
            continue;
        }
        cuts.push(c);
        if c.t < e.t {
            cuts.push(e);
        }
    }
    cuts.retain(|c| !turning(c));
    for cut in &mut cuts {
        cut.t = home(cut.t);
    }
    cuts
}

/// The point of `b` over `rb` nearest `p` on the sheet that steps from `u` lead
/// to: its parameter and its sheet distance from `p`. Curves that cross
/// transversally part between consecutive crossings, and the lens between them
/// is widest near its middle. A common stretch's end has its partner from a flat
/// chord, right across the curve but not along it, so between two curves the
/// search runs on all of `rb`.
fn foot(sheet: &Sheet, b: &Geo, rb: [f64; 2], p: [f64; 3], u: f64, work: &mut u64) -> (f64, f64) {
    let flat = |d: [f64; 3]| {
        let [x, y] = sheet.project(d);
        [x, y, 0.0]
    };
    let limits = [rb[0].min(rb[1]), rb[0].max(rb[1])];
    let target = flat(p);
    let grain = 16.0 * f64::EPSILON * target[0].hypot(target[1]);
    let jet = |uv: [f64; 2]| {
        *work += 1;
        let (q, dq) = b.jet(uv[0]);
        Some(Jet {
            p: flat(q),
            d: [flat(dq), [0.0; 3]],
            ..Jet::default()
        })
    };
    let limits = [Some(limits), None];
    let found = climb(jet, target, [u, 0.0], limits, [false; 2], grain);
    let found = found.expect("a curve has a point at every parameter");
    (found.uv[0], found.gap)
}

fn binomial(n: usize, k: usize) -> f64 {
    let mut value = 1.0;
    for i in 0..k {
        value = value * (n - i) as f64 / (i + 1) as f64;
    }
    value
}

/// The product of two Bernstein polynomials (Farouki and Rajan, "Algorithms
/// for polynomials in Bernstein form", CAGD 5, 1988, section 2.4).
fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let (m, n) = (a.len() - 1, b.len() - 1);
    (0..=m + n)
        .map(|k| {
            let lo = k.saturating_sub(n);
            (lo..=m.min(k))
                .map(|i| binomial(m, i) * binomial(n, k - i) / binomial(m + n, k) * a[i] * b[k - i])
                .sum()
        })
        .collect()
}

/// The derivative of a Bernstein polynomial (Farouki and Rajan, section 2.5).
fn derivative(a: &[f64]) -> Vec<f64> {
    let n = a.len() - 1;
    if n == 0 {
        return vec![0.0];
    }
    (0..n).map(|i| n as f64 * (a[i + 1] - a[i])).collect()
}

/// Local minima of a polynomial on `[0, 1]`: where its derivative `g`
/// crosses from negative to positive, isolated by halving while the
/// Bernstein coefficients change sign (Descartes' rule of signs in Bernstein
/// form, Farouki and Rajan, section 3.2). Near a root the halves'
/// coefficients shrink with the interval, so only the caller judges binary64
/// noise, once, on the whole piece.
fn minima(g: &[f64], range: [f64; 2], depth: usize, out: &mut Vec<f64>, work: &mut u64) {
    *work += 1;
    if g.iter().all(|&c| c >= 0.0) || g.iter().all(|&c| c <= 0.0) {
        return;
    }
    if depth >= DEPTH {
        if g[0] < 0.0 && g[g.len() - 1] > 0.0 {
            out.push((range[0] + range[1]) / 2.0);
        }
        return;
    }
    let as_rows: Vec<[f64; 1]> = g.iter().map(|&c| [c]).collect();
    let (left, right) = split(&as_rows, 0.5);
    let mid = (range[0] + range[1]) / 2.0;
    let flat = |v: Vec<[f64; 1]>| v.into_iter().map(|c| c[0]).collect::<Vec<_>>();
    let (left, right) = (flat(left), flat(right));
    // A root on the halving point itself is in neither half's interior.
    let n = left.len();
    if n >= 2 && !above(left[n - 1].abs(), 0.0) && left[n - 2] < 0.0 && right[1] > 0.0 {
        out.push(mid);
    }
    minima(&left, [range[0], mid], depth + 1, out, work);
    minima(&right, [mid, range[1]], depth + 1, out, work);
}

/// Where a spline stroke's sheet speed has a local minimum at which the
/// sheet direction reverses: the cusps of its projection, where the sheet
/// derivative vanishes (Koenderink, "What does the occluding contour tell
/// us about solid shape?", Perception 13, 1984: the apparent contour ends
/// or cusps only there). A fitted carrier passes near such a point rather
/// than through it, so its speed only dips; the reversal ([`cusp`]) tells a
/// cusp from an ordinary slow stretch.
pub(super) fn slow_points(
    sheet: &Sheet,
    geo: &Geo,
    range: [f64; 2],
    closed: bool,
    work: &mut u64,
) -> Vec<f64> {
    if !matches!(geo, Geo::Spline { .. }) {
        return Vec::new();
    }
    let pieces = geo.pieces(range[0], range[1]);
    let bounds: Vec<[f64; 2]> = pieces
        .iter()
        .map(|p| [p.map.native(0.0), p.map.native(1.0)])
        .collect();
    let mut out = Vec::new();
    // The slope of the squared sheet speed at the end of the previous piece.
    let mut falling = false;
    for (k, piece) in pieces.iter().enumerate() {
        let ctrl = project(sheet, &piece.ctrl);
        let column = |k: usize| ctrl.iter().map(|h| h[k]).collect::<Vec<_>>();
        let (x, y, w) = (column(0), column(1), column(2));
        let (dx, dy, dw) = (derivative(&x), derivative(&y), derivative(&w));
        // The numerator of the sheet derivative of (x / w, y / w).
        let minus =
            |a: Vec<f64>, b: Vec<f64>| a.iter().zip(&b).map(|(p, q)| p - q).collect::<Vec<_>>();
        let nx = minus(times(&dx, &w), times(&x, &dw));
        let ny = minus(times(&dy, &w), times(&y, &dw));
        let speed: Vec<f64> = times(&nx, &nx)
            .iter()
            .zip(times(&ny, &ny))
            .map(|(p, q)| p + q)
            .collect();
        let scale = speed.iter().fold(0.0_f64, |m, c| m.max(c.abs()));
        let g = derivative(&speed);
        let noise = 4.0 * g.len() as f64 * f64::EPSILON * scale;
        let mut local = Vec::new();
        // A slowest point on the joint with the previous piece, where the
        // speed's slope may jump, is in neither piece's interior.
        if k > 0 && falling && g[0] > noise {
            local.push(0.0);
        }
        falling = g[g.len() - 1] < -noise;
        // Where every coefficient is binary64 noise the speed is flat: no
        // isolated minimum.
        if g.iter().any(|c| c.abs() > noise) {
            minima(&g, [0.0, 1.0], 0, &mut local, work);
        }
        if local.is_empty() {
            continue;
        }
        // The window reaches into both neighbouring pieces, so a cusp near a
        // joint is judged on its whole turn.
        let window = [
            bounds[k.saturating_sub(1)][0],
            bounds[(k + 1).min(bounds.len() - 1)][1],
        ];
        for s in local {
            let t = piece.map.native(s);
            if cusp(sheet, geo, t, window, work) {
                out.push(t);
            }
        }
    }
    // A fitted carrier may also turn back at a joint where only its point is
    // shared (a triple knot, or a closed carrier's own ends): the one-sided
    // sheet directions there point apart.
    let ends: Vec<[[f64; 2]; 2]> = pieces
        .iter()
        .map(|piece| {
            let ctrl = project(sheet, &piece.ctrl);
            [ends_direction(&ctrl, 0.0), ends_direction(&ctrl, 1.0)]
        })
        .collect();
    let joints = if closed {
        pieces.len()
    } else {
        pieces.len().saturating_sub(1)
    };
    for k in 0..joints {
        *work += 1;
        let next = (k + 1) % pieces.len();
        if dot2(ends[k][1], ends[next][0]) < 0.0 {
            out.push(if next == 0 { range[0] } else { bounds[next][0] });
        }
    }
    out
}

/// The sheet direction of homogeneous sheet controls at local `s`.
fn ends_direction(ctrl: &[H2], s: f64) -> [f64; 2] {
    let rows: Vec<[f64; 4]> = ctrl.iter().map(|h| [h[0], h[1], 0.0, h[2]]).collect();
    let [h, dh] = catallax_shapes::binary64::bezier(&rows, s);
    [
        (dh[0] * h[3] - h[0] * dh[3]) / (h[3] * h[3]),
        (dh[1] * h[3] - h[1] * dh[3]) / (h[3] * h[3]),
    ]
}

/// Whether the slow point `t` is a cusp of the projection: whether the
/// sheet direction has reversed by where the sheet speed has doubled on
/// either side. Near a cusp the sheet derivative is `m e + c (s - t) f`
/// (Whitney's cusp, with `m` zero on the true curve and small on a fitted
/// one); the speed doubles at `|s - t| = sqrt(3) m / c`, where each side has
/// turned by sixty degrees from the slowest direction, so the two
/// directions there are opposite to within sixty degrees. An ordinary slow
/// stretch keeps its direction.
fn cusp(sheet: &Sheet, geo: &Geo, t: f64, window: [f64; 2], work: &mut u64) -> bool {
    let speed = |x: f64| {
        let v = sheet.project(geo.jet(x).1);
        dot2(v, v).sqrt()
    };
    let slowest = speed(t);
    // The nearest parameter on one side where the speed reaches twice the
    // slowest, by halving the distance to the window's end.
    let mut reach = |end: f64| {
        let mut far = end;
        for _ in 0..DEPTH {
            *work += 1;
            let near = t + (far - t) / 2.0;
            if speed(near) >= 2.0 * slowest && above((near - t).abs(), 0.0) {
                far = near;
            } else {
                break;
            }
        }
        far
    };
    let (before, after) = (reach(window[0]), reach(window[1]));
    let (u, v) = (
        sheet.project(geo.jet(before).1),
        sheet.project(geo.jet(after).1),
    );
    dot2(u, v) < 0.0
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sheet() -> Sheet {
        Sheet {
            e1: [1.0, 0.0, 0.0],
            e2: [0.0, 1.0, 0.0],
        }
    }

    #[test]
    fn a_line_crosses_a_circle_twice_where_the_closed_form_says() {
        let line = Geo::Line {
            o: [-3.0, 0.5, 0.0],
            v: [1.0, 0.0, 0.0],
        };
        let circle = Geo::Conic {
            c: [0.0, 0.0, 5.0],
            u: [1.0, 0.0, 0.0],
            w: [0.0, 1.0, 0.0],
        };
        let mut work = 0;
        let found = crossings(
            &sheet(),
            &line,
            [0.0, 6.0],
            &circle,
            [0.0, std::f64::consts::TAU],
            None,
            1e-7,
            &mut work,
        );
        assert_eq!(found.len(), 2);
        let x = 0.75_f64.sqrt();
        assert!((found[0].t - (3.0 - x)).abs() < 1e-14 && (found[1].t - (3.0 + x)).abs() < 1e-14);
        for c in &found {
            assert!(c.residual < 1e-14);
        }
    }

    #[test]
    fn a_circle_seen_edge_on_is_cut_on_both_sides_of_its_turn() {
        // The arc runs out to x = 1 and back to x = 0.955, past both crossings.
        let circle = Geo::Conic {
            c: [0.0, 0.0, 0.0],
            u: [1.0, 0.0, 0.0],
            w: [0.0, 0.0, 1.0],
        };
        let line = Geo::Line {
            o: [0.98, -1.0, 0.0],
            v: [0.0, 1.0, 0.0],
        };
        let found = crossings(
            &sheet(),
            &circle,
            [-0.7, 0.3],
            &line,
            [0.0, 2.0],
            None,
            1e-7,
            &mut 0,
        );
        let at: Vec<f64> = found.iter().map(|c| c.t).collect();
        let turn = 0.98_f64.acos();
        assert_eq!(at.len(), 2, "{at:?}");
        assert!(
            (at[0] + turn).abs() < 1e-12 && (at[1] - turn).abs() < 1e-12,
            "{at:?}"
        );
    }

    /// The reviewer's control for PR 726: `S(t) = (u^2, u^3 - u / 16, t)`
    /// with `u = t - 1/2` is one cubic span. Seen down z, `t = 1/4` and
    /// `t = 3/4` both land on `(1/16, 0)` at different depths, with
    /// nonparallel sheet tangents: a crossing inside a single span.
    #[test]
    fn a_single_span_that_crosses_itself_is_cut_at_both_points() {
        // Bernstein controls of a cubic `f` on `[0, 1]`: `f(0)`,
        // `f(0) + f'(0) / 3`, `f(1) - f'(1) / 3`, `f(1)`.
        let ctrl = vec![
            [0.25, -3.0 / 32.0, 0.0, 1.0],
            [-1.0 / 12.0, 13.0 / 96.0, 1.0 / 3.0, 1.0],
            [-1.0 / 12.0, -13.0 / 96.0, 2.0 / 3.0, 1.0],
            [0.25, 3.0 / 32.0, 1.0, 1.0],
        ];
        let geo = Geo::Spline {
            spans: vec![super::super::geo::Span {
                lo: 0.0,
                hi: 1.0,
                ctrl,
            }],
            whole: Default::default(),
        };
        let mut work = 0;
        let found = crossings(
            &sheet(),
            &geo,
            [0.0, 1.0],
            &geo,
            [0.0, 1.0],
            Some((&[], false)),
            1e-7,
            &mut work,
        );
        assert_eq!(found.len(), 1, "{found:?}");
        assert!((found[0].t - 0.25).abs() < 1e-12, "{found:?}");
        assert!((found[0].u - 0.75).abs() < 1e-12, "{found:?}");
        assert!(found[0].residual < 1e-14);
        // A span that only bends does not cross itself.
        let arc = Geo::Spline {
            spans: vec![super::super::geo::Span {
                lo: 0.0,
                hi: 1.0,
                ctrl: vec![
                    [0.0, 0.0, 0.0, 1.0],
                    [1.0, 2.0, 0.0, 1.0],
                    [2.0, 2.0, 0.0, 1.0],
                    [3.0, 0.0, 0.0, 1.0],
                ],
            }],
            whole: Default::default(),
        };
        let found = crossings(
            &sheet(),
            &arc,
            [0.0, 1.0],
            &arc,
            [0.0, 1.0],
            Some((&[], false)),
            1e-7,
            &mut work,
        );
        assert!(found.is_empty(), "{found:?}");
    }

    #[test]
    fn a_cusped_cubic_has_its_cusp_among_its_slow_points() {
        // (t^2, t^3) about t = 0, over [-1, 1]: Bezier controls of x = t^2
        // and y = t^3 on s in [0, 1] with t = 2 s - 1.
        let ctrl = vec![
            [1.0, -1.0, 0.0, 1.0],
            [-1.0 / 3.0, 1.0, 0.0, 1.0],
            [-1.0 / 3.0, -1.0, 0.0, 1.0],
            [1.0, 1.0, 0.0, 1.0],
        ];
        let geo = Geo::Spline {
            spans: vec![super::super::geo::Span {
                lo: 0.0,
                hi: 1.0,
                ctrl,
            }],
            whole: Default::default(),
        };
        let mut work = 0;
        let slow = slow_points(&sheet(), &geo, [0.0, 1.0], false, &mut work);
        assert!(slow.iter().any(|&s| (s - 0.5).abs() < 1e-9), "{slow:?}");
    }
}
