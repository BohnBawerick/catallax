//! Lofts guided by rails (RECIPE.md section 4.12.1), admitted only as
//! numerical B-reps.
//!
//! Stations between the sections are the plain loft moved so that each rail's
//! guided point lands on its rail. Each span between two stations is one cubic
//! through four placed stations. A span is split at its middle until an exact
//! Bernstein bound proves the guided edge within the stated tolerance of its
//! rail and sampled checks find the fit within a quarter of it. The station
//! maps and the refinement loop adapt solidcore's
//! `solidcore-sweep/src/sweep/loft_rails.rs` (Apache-2.0), whose station maps
//! come from SolidCraft's `loft_rails.rs`, and the warp for three to sixteen
//! rails adapts its `loft_rails/warp.rs`; see docs/THIRD-PARTY.md. The bound
//! is new: solidcore bounds the rail in binary64, this one in exact rationals.
//!
//! Station maps adapted from solidcore (tangency-labs/solidcraft at
//! 5c447c9e), Copyright (c) 2026 The solidcore contributors, licensed under
//! the Apache License, Version 2.0. Changed for Catallax's rational-chart
//! correspondence as RECIPE.md section 4.12.1 states.

use super::*;
use catallax_recipe::{LoftShape, Operation, PathSegment, Recipe, Step, StepId};
use catallax_shapes::RPoint3;

/// The most spans one guided loft is fitted through: a resource bound.
const MAX_SPANS: usize = 4096;
/// The most rails one loft takes, as in solidcore's guided loft.
const MAX_RAILS: usize = 16;
/// The fewest equal parts every chart is split into before stations of
/// three or more rails are warped, as solidcore's `WARP_SPANS`.
const WARP_PIECES: i64 = 8;
/// Samples per chart when a rail's start is found on the first section.
const PROJECTION_SAMPLES: usize = 64;
/// Samples along a rail when its crossing of a section's plane is found.
const CROSSING_SAMPLES: usize = 256;

fn refusal(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

/// Exact rail geometry for the certificate.
enum ExactRail {
    /// `start + t delta` for `t` in `[0, 1]`.
    Line {
        start: Box<RPoint3>,
        delta: Box<RVector3>,
    },
    /// The authored spline, `t` mapping linearly onto its domain, or an
    /// arc as an exact rational quadratic with its parameter map.
    Spline {
        curve: BSplineCurve,
        arc: Option<ArcMap>,
    },
}

/// Maps an arc rail's angle fraction to the parameter of its exact rational
/// quadratic with weights `(1, k, k)`, `k = cos^2(half)`: the symmetric
/// form with weights `(1, cos(half), 1)` reaches angle `phi` at
/// `u = (1 + tan((phi - half) / 2) / tan(half / 2)) / 2`, and the common
/// Mobius change of weights (RECIPE.md section 4.12) maps `u` to
/// `u / (cos(half) (1 - u) + u)`.
struct ArcMap {
    half: f64,
}

impl ArcMap {
    fn parameter(&self, t: f64) -> f64 {
        let phi = 2.0 * self.half * t;
        let u = 0.5 * (1.0 + libm::tan((phi - self.half) / 2.0) / libm::tan(self.half / 2.0));
        u / (libm::cos(self.half) * (1.0 - u) + u)
    }
}

/// An arc of less than a half turn from `start` to `to` about `centre`,
/// counterclockwise about `axis`, as an exact rational quadratic.
fn arc_rail(
    start: &RecipePoint,
    centre: &RecipePoint,
    to: &RecipePoint,
    axis: &catallax_recipe::Vector3,
    dec: &mut Decider,
) -> Result<Option<(BSplineCurve, ArcMap)>, Refusal> {
    let (a, c, b) = (rpoint(start), rpoint(centre), rpoint(to));
    let (ra, rb) = (a.minus(&c), b.minus(&c));
    let normal = RVector3::new(
        axis.0[0].value().clone(),
        axis.0[1].value().clone(),
        axis.0[2].value().clone(),
    );
    let radius = ra.norm_squared();
    if radius.is_zero() || ra.cross(&rb).dot(&normal).sign() != Sign::Positive {
        return Ok(None);
    }
    let cosine = &ra.dot(&rb) / &radius;
    let sum = &q(1) + &cosine;
    let k = sum.mul_pow2(-1);
    let middle = c.plus(&ra.plus(&rb).scaled(&(&q(1) / &sum)));
    let curve = BSplineCurve::new(
        2,
        [0, 0, 0, 1, 1, 1].map(q).to_vec(),
        [a, middle, b].map(Point3::from).to_vec(),
        [q(1), k.clone(), k].map(Real::from).to_vec(),
        dec,
    )?;
    Ok(Some((
        curve,
        ArcMap {
            half: libm::acos(cosine.to_f64_nearest()) / 2.0,
        },
    )))
}

struct Rail {
    path: Path,
    exact: ExactRail,
    /// The loop, common interval and parameter the rail guides.
    lp: usize,
    interval: usize,
    u: Rational,
    /// The rail's parameter where it crosses each section's plane.
    crossings: Vec<f64>,
}

/// Every section's Euclidean controls, flattened over loops and intervals.
struct Layout {
    /// `offsets[lp][interval]` is the first control of that interval.
    offsets: Vec<Vec<usize>>,
    degrees: Vec<Vec<usize>>,
    weights: Vec<Vec<Vec<f64>>>,
    exact_weights: Vec<Vec<Vec<Rational>>>,
    bounds: Vec<Vec<[Rational; 2]>>,
}

impl Layout {
    fn controls(&self, wire: &[V], lp: usize, interval: usize) -> Vec<V> {
        let start = self.offsets[lp][interval];
        wire[start..=start + self.degrees[lp][interval]].to_vec()
    }
    fn point(&self, wire: &[V], lp: usize, interval: usize, local: f64) -> V {
        bezier(
            &self.controls(wire, lp, interval),
            &self.weights[lp][interval],
            local,
        )
    }
    fn centre(&self, wire: &[V]) -> V {
        let mut sum = [0.0; 3];
        let mut count = 0.0;
        for starts in &self.offsets {
            for &start in starts {
                sum = add(sum, wire[start]);
                count += 1.0;
            }
        }
        mul(sum, 1.0 / count)
    }
}

/// A rational Bezier curve in binary64.
fn bezier(points: &[V], weights: &[f64], t: f64) -> V {
    let mut h: Vec<[f64; 4]> = points
        .iter()
        .zip(weights)
        .map(|(p, w)| [p[0] * w, p[1] * w, p[2] * w, *w])
        .collect();
    for level in 1..h.len() {
        for i in 0..h.len() - level {
            h[i] = std::array::from_fn(|axis| (1.0 - t) * h[i][axis] + t * h[i + 1][axis]);
        }
    }
    [h[0][0] / h[0][3], h[0][1] / h[0][3], h[0][2] / h[0][3]]
}

/// The plain loft (RECIPE.md section 4.12) in binary64: each control
/// interpolated across the sections in station parameter `s`.
struct Plain {
    sections: Vec<Vec<V>>,
    /// Natural-spline second derivatives at each section; zero when ruled.
    second: Vec<Vec<V>>,
}

impl Plain {
    fn new(sections: Vec<Vec<V>>, shape: LoftShape) -> Self {
        let n = sections.len();
        let size = sections[0].len();
        let mut second = vec![vec![[0.0; 3]; size]; n];
        if shape == LoftShape::Smooth && n > 2 {
            // M[i-1] + 4 M[i] + M[i+1] = 6 (X[i+1] - 2 X[i] + X[i-1]),
            // M[0] = M[n-1] = 0, by the Thomas algorithm.
            let mut upper = vec![0.0; n];
            for i in 1..n - 1 {
                let pivot = 4.0 - upper[i - 1];
                upper[i] = 1.0 / pivot;
                for c in 0..size {
                    let change = sub(
                        add(sections[i + 1][c], sections[i - 1][c]),
                        mul(sections[i][c], 2.0),
                    );
                    second[i][c] = mul(sub(mul(change, 6.0), second[i - 1][c]), 1.0 / pivot);
                }
            }
            for i in (1..n - 1).rev() {
                for c in 0..size {
                    second[i][c] = sub(second[i][c], mul(second[i + 1][c], upper[i]));
                }
            }
        }
        Self { sections, second }
    }

    /// The span holding `s` and the weights of its four data rows.
    fn weights(&self, s: f64) -> (usize, [f64; 4], [f64; 4]) {
        let last = self.sections.len() - 2;
        let i = (s.floor().max(0.0) as usize).min(last);
        let f = s - i as f64;
        let g = 1.0 - f;
        (
            i,
            [g, f, (g * g * g - g) / 6.0, (f * f * f - f) / 6.0],
            [
                -1.0,
                1.0,
                (1.0 - 3.0 * g * g) / 6.0,
                (3.0 * f * f - 1.0) / 6.0,
            ],
        )
    }

    fn combine(&self, i: usize, w: [f64; 4]) -> Vec<V> {
        (0..self.sections[0].len())
            .map(|c| {
                add(
                    add(
                        mul(self.sections[i][c], w[0]),
                        mul(self.sections[i + 1][c], w[1]),
                    ),
                    add(
                        mul(self.second[i][c], w[2]),
                        mul(self.second[i + 1][c], w[3]),
                    ),
                )
            })
            .collect()
    }
}

/// A sketch's plane as a cap frame.
fn sketch_frame(profile: &crate::Profile, dec: &mut Decider) -> Result<Frame, Refusal> {
    let mut coordinate = |x: &Real| -> Result<f64, Refusal> {
        Ok(dec.enclose_budgeted_at(x, 128)?.mid().to_f64_nearest())
    };
    let mut axes = [[0.0; 3]; 2];
    for (i, axis) in axes.iter_mut().enumerate() {
        let mut input = [0; 3];
        input[i] = 1;
        let v = profile.pose.rotation.apply(&Vector3::new(
            input[0].into(),
            input[1].into(),
            input[2].into(),
        ));
        *axis = [coordinate(&v.x)?, coordinate(&v.y)?, coordinate(&v.z)?];
    }
    let origin = [
        coordinate(&profile.pose.translation.x)?,
        coordinate(&profile.pose.translation.y)?,
        coordinate(&profile.pose.translation.z)?,
    ];
    Ok(Frame {
        origin,
        x: axes[0],
        y: axes[1],
        scale: 1.0,
    })
}

/// The parameters where `phi` changes sign or vanishes on `[lo, hi]`.
fn roots(
    lo: f64,
    hi: f64,
    samples: usize,
    zero: f64,
    phi: &mut impl FnMut(f64) -> Result<f64, Refusal>,
) -> Result<Vec<f64>, Refusal> {
    let mut found: Vec<f64> = Vec::new();
    let at = |k: usize| lo + (hi - lo) * k as f64 / samples as f64;
    let mut previous = (at(0), phi(at(0))?);
    let mut near = previous.1.abs() <= zero;
    if near {
        found.push(previous.0);
    }
    for k in 1..=samples {
        let t = at(k);
        let value = phi(t)?;
        if value.abs() <= zero {
            if !near {
                found.push(t);
            }
            near = true;
        } else {
            if !near && value.signum() != previous.1.signum() {
                found.push(bisect(previous.0, t, previous.1, phi)?);
            }
            near = false;
        }
        previous = (t, value);
    }
    Ok(found)
}

/// Bisection on a bracket whose ends differ in sign.
fn bisect(
    mut lo: f64,
    mut hi: f64,
    mut at_lo: f64,
    phi: &mut impl FnMut(f64) -> Result<f64, Refusal>,
) -> Result<f64, Refusal> {
    for _ in 0..80 {
        let mid = 0.5 * (lo + hi);
        if mid <= lo || mid >= hi {
            break;
        }
        let value = phi(mid)?;
        if value == 0.0 {
            return Ok(mid);
        }
        if value.signum() == at_lo.signum() {
            lo = mid;
            at_lo = value;
        } else {
            hi = mid;
        }
    }
    Ok(0.5 * (lo + hi))
}

/// Interpolating cubic Bezier controls through values at 0, 1/3, 2/3 and 1,
/// in exact rationals.
fn exact_cubic(rows: [&[Rational; 3]; 4]) -> [[Rational; 3]; 4] {
    let middle = |c: [i64; 4]| -> [Rational; 3] {
        std::array::from_fn(|axis| {
            (0..4).fold(q(0), |sum, i| sum + &q(c[i]) * &rows[i][axis]) / q(6)
        })
    };
    [
        rows[0].clone(),
        middle([-5, 18, -9, 2]),
        middle([2, -9, 18, -5]),
        rows[3].clone(),
    ]
}

fn choose(n: usize, k: usize) -> Rational {
    (0..k).fold(q(1), |c, i| {
        &c * &Rational::from_ratio((n - i) as i64, (i + 1) as i64).expect("nonzero")
    })
}

/// The Bernstein coefficients of the product of two Bernstein polynomials,
/// a scalar `w` and a vector `g`, on one interval.
fn product(w: &[Rational], g: &[[Rational; 3]]) -> Vec<[Rational; 3]> {
    let (n, m) = (w.len() - 1, g.len() - 1);
    let mut result = vec![std::array::from_fn(|_| q(0)); n + m + 1];
    for (i, wi) in w.iter().enumerate() {
        for (j, gj) in g.iter().enumerate() {
            let factor = &(&choose(n, i) * &choose(m, j)) / &choose(n + m, i + j);
            let scale = wi * &factor;
            for axis in 0..3 {
                result[i + j][axis] = &result[i + j][axis] + &(&gj[axis] * &scale);
            }
        }
    }
    result
}

fn elevate(mut c: Vec<[Rational; 3]>, degree: usize) -> Vec<[Rational; 3]> {
    while c.len() <= degree {
        catallax_numbers::tick();
        let n = c.len();
        let mut next = Vec::with_capacity(n + 1);
        next.push(c[0].clone());
        for k in 1..n {
            let alpha = Rational::from_ratio(k as i64, n as i64).expect("positive degree");
            let beta = &q(1) - &alpha;
            next.push(std::array::from_fn(|i| {
                &(&c[k - 1][i] * &alpha) + &(&c[k][i] * &beta)
            }));
        }
        next.push(c[n - 1].clone());
        c = next;
    }
    c
}

/// De Casteljau at `t`: the controls of the parts before and after it.
fn split(c: &[[Rational; 3]], t: &Rational) -> (Vec<[Rational; 3]>, Vec<[Rational; 3]>) {
    let s = &q(1) - t;
    let mut rows = c.to_vec();
    let mut left = vec![rows[0].clone()];
    let mut right = vec![rows[rows.len() - 1].clone()];
    for level in 1..c.len() {
        for i in 0..c.len() - level {
            rows[i] =
                std::array::from_fn(|axis| &(&rows[i][axis] * &s) + &(&rows[i + 1][axis] * t));
        }
        left.push(rows[0].clone());
        right.push(rows[c.len() - level - 1].clone());
    }
    right.reverse();
    (left, right)
}

/// The controls of the part of a Bezier curve on `[a, b]` within `[0, 1]`.
fn restrict(c: &[[Rational; 3]], a: &Rational, b: &Rational) -> Vec<[Rational; 3]> {
    let upper = if *b == q(1) {
        c.to_vec()
    } else {
        split(c, b).0
    };
    if a.is_zero() {
        upper
    } else {
        split(&upper, &(a / b)).1
    }
}

fn rational_of(x: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    if let Some(value) = x.rational_ref() {
        return Ok(value.clone());
    }
    dec.rational_value(x)?
        .ok_or_else(|| bad("a rail's controls must be rational"))
}

impl Rail {
    /// The squared distance bound between the rail's arc from `t[0]` to
    /// `t[3]` and the guided curve `g` of one span: every point of either
    /// lies within the bound of the other.
    fn bound(
        &self,
        g: &[[Rational; 3]; 4],
        t: [&Rational; 4],
        dec: &mut Decider,
    ) -> Result<Rational, Refusal> {
        match &self.exact {
            ExactRail::Line { start, delta } => {
                // Rail parameters carried by the cubic through the four
                // stations' crossings, or linearly when that cubic leaves
                // the rail.
                let rows = t.map(|x| [x.clone(), q(0), q(0)]);
                let ts =
                    exact_cubic([&rows[0], &rows[1], &rows[2], &rows[3]]).map(|row| row[0].clone());
                let ts = if ts.iter().all(|x| x.sign() != Sign::Negative && *x <= q(1)) {
                    ts
                } else {
                    let third = Rational::from_ratio(1, 3).expect("nonzero");
                    [
                        t[0].clone(),
                        t[0] + &(&(t[3] - t[0]) * &third),
                        t[3] - &(&(t[3] - t[0]) * &third),
                        t[3].clone(),
                    ]
                };
                let d: Vec<[Rational; 3]> = g
                    .iter()
                    .zip(&ts)
                    .map(|(p, s)| {
                        let r = start.plus(&delta.scaled(s));
                        [&p[0] - &r.x, &p[1] - &r.y, &p[2] - &r.z]
                    })
                    .collect();
                Ok(largest(&d))
            }
            ExactRail::Spline { curve, arc } => {
                let mapped = arc
                    .as_ref()
                    .map(|map| {
                        t.iter()
                            .map(|x| rational(map.parameter(x.to_f64_nearest())))
                            .collect::<Result<Vec<_>, Refusal>>()
                    })
                    .transpose()?;
                let t: [&Rational; 4] = match &mapped {
                    Some(m) => [&m[0], &m[1], &m[2], &m[3]],
                    None => t,
                };
                let [lo, hi] = curve.domain();
                let at = |x: &Rational| lo + &(&(hi - lo) * x);
                let (a, b) = (at(t[0]), at(t[3]));
                if b <= a {
                    return Err(refusal(
                        "loft.rail-crossing",
                        "a rail does not advance between two stations",
                    ));
                }
                let spans: Vec<(usize, [Rational; 2])> = curve
                    .spans()
                    .map(|(i, [x, y])| (i, [x.clone(), y.clone()]))
                    .collect();
                // Within one knot span, carry the rail's parameter by the
                // cubic through the four stations' crossings, composed
                // exactly with the span's Bezier form.
                if let [(span, _)] = spans
                    .iter()
                    .filter(|(_, [x, y])| *x < b && *y > a)
                    .collect::<Vec<_>>()
                    .as_slice()
                {
                    let rows = t.map(|x| [at(x), q(0), q(0)]);
                    let width = &b - &a;
                    let tau = exact_cubic([&rows[0], &rows[1], &rows[2], &rows[3]])
                        .map(|row| &(&row[0] - &a) / &width);
                    if tau.iter().all(|x| x.sign() != Sign::Negative && *x <= q(1)) {
                        let h = homogeneous(curve, *span, &a, &b, dec)?;
                        if let Some(bound) = composed(&h, &tau, g) {
                            return Ok(bound);
                        }
                    }
                }
                let mut worst = q(0);
                for (span, [x, y]) in spans {
                    let (x, y) = (x.max(a.clone()), y.min(b.clone()));
                    if x >= y {
                        continue;
                    }
                    let h = homogeneous(curve, span, &x, &y, dec)?;
                    let weights: Vec<Rational> = h.iter().map(|p| p[3].clone()).collect();
                    let least = weights.iter().min().expect("controls").clone();
                    if least.sign() != Sign::Positive {
                        return Err(bad("a rail needs positive weights"));
                    }
                    let numerators: Vec<[Rational; 3]> = h
                        .iter()
                        .map(|p| [p[0].clone(), p[1].clone(), p[2].clone()])
                        .collect();
                    let width = &b - &a;
                    let piece = restrict(g, &(&(&x - &a) / &width), &(&(&y - &a) / &width));
                    let weighted = product(&weights, &piece);
                    let rail = elevate(numerators, weighted.len() - 1);
                    let d: Vec<[Rational; 3]> = weighted
                        .iter()
                        .zip(&rail)
                        .map(|(p, r)| std::array::from_fn(|axis| &p[axis] - &r[axis]))
                        .collect();
                    worst = worst.max(&largest(&d) / &(&least * &least));
                }
                Ok(worst)
            }
        }
    }
}

/// The largest squared length among vector Bernstein coefficients.
fn largest(d: &[[Rational; 3]]) -> Rational {
    d.iter()
        .map(|p| p.iter().fold(q(0), |s, x| s + x * x))
        .max()
        .expect("controls")
}

fn scalar_product(a: &[Rational], b: &[Rational]) -> Vec<Rational> {
    let (n, m) = (a.len() - 1, b.len() - 1);
    let mut result = vec![q(0); n + m + 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            let factor = &(&choose(n, i) * &choose(m, j)) / &choose(n + m, i + j);
            result[i + j] = &result[i + j] + &(&(x * y) * &factor);
        }
    }
    result
}

/// A rail's exact homogeneous Bezier controls on `[x, y]` within one span.
fn homogeneous(
    curve: &BSplineCurve,
    span: usize,
    x: &Rational,
    y: &Rational,
    dec: &mut Decider,
) -> Result<Vec<[Rational; 4]>, Refusal> {
    curve
        .span_bezier_controls_on(span, [x, y], dec)?
        .iter()
        .map(|p| {
            Ok([
                rational_of(&p[0], dec)?,
                rational_of(&p[1], dec)?,
                rational_of(&p[2], dec)?,
                rational_of(&p[3], dec)?,
            ])
        })
        .collect()
}

/// The squared bound between the guided curve `g` and a rail piece in
/// homogeneous Bezier form whose local parameter is the cubic `tau` of the
/// span parameter, or `None` when the composed weight is not proved
/// positive by its Bernstein coefficients.
fn composed(h: &[[Rational; 4]], tau: &[Rational; 4], g: &[[Rational; 3]; 4]) -> Option<Rational> {
    let d = h.len() - 1;
    let rest: Vec<Rational> = tau.iter().map(|x| &q(1) - x).collect();
    let mut up = vec![vec![q(1)]];
    let mut down = vec![vec![q(1)]];
    for k in 1..=d {
        up.push(scalar_product(&up[k - 1], tau));
        down.push(scalar_product(&down[k - 1], &rest));
    }
    let mut numerator = vec![[q(0), q(0), q(0)]; 3 * d + 1];
    let mut weight = vec![q(0); 3 * d + 1];
    for (k, control) in h.iter().enumerate() {
        let basis = scalar_product(&up[k], &down[d - k]);
        let c = choose(d, k);
        for (i, b) in basis.iter().enumerate() {
            let f = &c * b;
            for axis in 0..3 {
                numerator[i][axis] = &numerator[i][axis] + &(&control[axis] * &f);
            }
            weight[i] = &weight[i] + &(&control[3] * &f);
        }
    }
    let least = weight.iter().min()?.clone();
    if least.sign() != Sign::Positive {
        return None;
    }
    let weighted = product(&weight, g);
    let rail = elevate(numerator, weighted.len() - 1);
    let d: Vec<[Rational; 3]> = weighted
        .iter()
        .zip(&rail)
        .map(|(p, r)| std::array::from_fn(|axis| &p[axis] - &r[axis]))
        .collect();
    Some(&largest(&d) / &(&least * &least))
}

fn rpoint(p: &RecipePoint) -> RPoint3 {
    RPoint3::new(
        p.0[0].value().clone(),
        p.0[1].value().clone(),
        p.0[2].value().clone(),
    )
}

fn norm(v: V) -> f64 {
    libm::sqrt(dot(v, v))
}

/// The guided curve of one span: the four columns of its cubic net at the
/// rail's parameter, from exact homogeneous de Casteljau.
fn guided_column(
    rows: &[[[Rational; 3]; 4]],
    weights: &[Rational],
    lambda: &Rational,
) -> [[Rational; 3]; 4] {
    let s = &q(1) - lambda;
    std::array::from_fn(|m| {
        let mut h: Vec<[Rational; 4]> = rows
            .iter()
            .zip(weights)
            .map(|(row, w)| [&row[m][0] * w, &row[m][1] * w, &row[m][2] * w, w.clone()])
            .collect();
        for level in 1..h.len() {
            for i in 0..h.len() - level {
                h[i] =
                    std::array::from_fn(|axis| &(&h[i][axis] * &s) + &(&h[i + 1][axis] * lambda));
            }
        }
        std::array::from_fn(|axis| &h[0][axis] / &h[0][3])
    })
}

/// One fitted span between two stations.
struct Fit {
    /// Per control, the exact cubic Bezier controls across the span.
    rows: Vec<[[Rational; 3]; 4]>,
    /// Largest sampled distance between the fit and the placed stations.
    sample_error: f64,
    /// Per rail, the exact squared distance bound to its guided curve.
    bounds: Vec<Rational>,
    checked: usize,
}

struct Guided<'a> {
    layout: Layout,
    plain: Plain,
    wires: Vec<Vec<V>>,
    normals: Vec<V>,
    rails: Vec<Rail>,
    ids: &'a [StepId],
    size: f64,
    /// Two crossing planes the plain loft keeps, each holding one of two
    /// rails, when there are such planes.
    kept: Option<Kept>,
}

/// Two crossing planes that every section keeps a column of charts in,
/// each holding one of the two rails (RECIPE.md section 4.12.1). The planes
/// meet in the line through `origin` along `d`; `e[j]` lies in plane `j`
/// across `d`, and `dual` reads a point's offset from `origin` in the
/// basis `d, e[0], e[1]`. `plane[r]` is the plane rail `r` lies in.
struct Kept {
    origin: V,
    d: V,
    e: [V; 2],
    dual: [V; 3],
    plane: [usize; 2],
}

impl Kept {
    /// The planes the plain loft keeps: a column of charts lies in one plane
    /// in every section, so every plain station keeps it too, being an
    /// affine combination of the sections. Two of them are kept when they
    /// cross and each holds one rail.
    fn find(
        layout: &Layout,
        wires: &[Vec<V>],
        rails: &[Rail],
        size: f64,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let flat = 1e-9 * size;
        let mut planes: Vec<(V, f64)> = Vec::new();
        for (lp, offsets) in layout.offsets.iter().enumerate() {
            for (k, &start) in offsets.iter().enumerate() {
                let points: Vec<V> = wires
                    .iter()
                    .flat_map(|wire| wire[start..=start + layout.degrees[lp][k]].iter().copied())
                    .collect();
                let Some(plane) = plane_of(&points, flat) else {
                    continue;
                };
                if !planes.iter().any(|(n, h)| {
                    norm(cross(*n, plane.0)) <= 1e-9
                        && (h - plane.1 * dot(*n, plane.0)).abs() <= flat
                }) {
                    planes.push(plane);
                }
            }
        }
        if rails.len() != 2 || planes.len() < 2 {
            return Ok(None);
        }
        let mut holding: [Vec<usize>; 2] = [Vec::new(), Vec::new()];
        for (r, rail) in rails.iter().enumerate() {
            let (lo, hi) = (rail.crossings[0], rail.crossings[rail.crossings.len() - 1]);
            let mut samples = Vec::with_capacity(17);
            for j in 0..=16 {
                samples.push(rail.path.at(lo + (hi - lo) * j as f64 / 16.0, dec)?.0);
            }
            for (p, (n, h)) in planes.iter().enumerate() {
                if samples.iter().all(|x| (dot(*n, *x) - h).abs() <= flat) {
                    holding[r].push(p);
                }
            }
        }
        for &a in &holding[0] {
            for &b in &holding[1] {
                let ((n1, h1), (n2, h2)) = (planes[a], planes[b]);
                let line = cross(n1, n2);
                if norm(line) <= 1e-6 {
                    continue;
                }
                let d = mul(line, 1.0 / norm(line));
                let origin = mul(
                    add(mul(cross(n2, d), h1), mul(cross(d, n1), h2)),
                    1.0 / dot(n1, cross(n2, d)),
                );
                let e = [unit(cross(d, n1))?, unit(cross(d, n2))?];
                let det = dot(d, cross(e[0], e[1]));
                if det.abs() <= 1e-6 {
                    continue;
                }
                let dual = [
                    mul(cross(e[0], e[1]), 1.0 / det),
                    mul(cross(e[1], d), 1.0 / det),
                    mul(cross(d, e[0]), 1.0 / det),
                ];
                return Ok(Some(Self {
                    origin,
                    d,
                    e,
                    dual,
                    plane: [0, 1],
                }));
            }
        }
        Ok(None)
    }

    fn coordinates(&self, x: V) -> V {
        let v = sub(x, self.origin);
        self.dual.map(|w| dot(w, v))
    }

    /// The station sized along each kept plane and sheared along their
    /// line so each guided point lands on its target: offsets across the
    /// line in plane `j` scale by the rail in it. Both planes, and the line,
    /// stay where they are. `None` when a rail's target leaves its plane or
    /// the sizes are not positive, so the station is turned instead.
    fn map(&self, wire: &[V], pairs: &[(V, V)], tiny: f64) -> Option<Vec<V>> {
        let mut size = [1.0; 2];
        let mut shear = [0.0; 2];
        for (r, (g, target)) in pairs.iter().enumerate() {
            let j = self.plane[r];
            let (g, t) = (self.coordinates(*g), self.coordinates(*target));
            if g[2 - j].abs() > tiny || t[2 - j].abs() > tiny || g[1 + j].abs() <= tiny {
                return None;
            }
            size[j] = t[1 + j] / g[1 + j];
            shear[j] = (t[0] - g[0]) / g[1 + j];
            if !(size[j] > 0.0 && size[j].is_finite()) {
                return None;
            }
        }
        Some(
            wire.iter()
                .map(|x| {
                    let [a, b, c] = self.coordinates(*x);
                    let along = a + shear[0] * b + shear[1] * c;
                    add(
                        self.origin,
                        add(
                            mul(self.d, along),
                            add(mul(self.e[0], size[0] * b), mul(self.e[1], size[1] * c)),
                        ),
                    )
                })
                .collect(),
        )
    }
}

/// The plane `(n, h)`, `n . x = h` with a unit `n`, through `points` when
/// they span one within `flat`; `None` when they lie on a line or leave it.
fn plane_of(points: &[V], flat: f64) -> Option<(V, f64)> {
    let p0 = *points.first()?;
    let far = points
        .iter()
        .copied()
        .max_by(|a, b| norm(sub(*a, p0)).total_cmp(&norm(sub(*b, p0))))?;
    let axis = sub(far, p0);
    let normal = points
        .iter()
        .map(|p| cross(axis, sub(*p, p0)))
        .max_by(|a, b| norm(*a).total_cmp(&norm(*b)))?;
    if norm(normal) <= flat * norm(axis) {
        return None;
    }
    let n = mul(normal, 1.0 / norm(normal));
    let h = dot(n, p0);
    points
        .iter()
        .all(|p| (dot(n, *p) - h).abs() <= flat)
        .then_some((n, h))
}

impl Guided<'_> {
    /// The station at loft parameter `s`: the plain loft there, moved by
    /// the station map, and each rail's parameter at its guided point.
    fn station(&self, s: &Rational, dec: &mut Decider) -> Result<(Vec<V>, Vec<f64>), Refusal> {
        dec.charge_work(self.wires[0].len() as u64)?;
        let whole = s.to_f64_nearest().round();
        if Rational::from_i64(whole as i64) == *s {
            let i = whole as usize;
            return Ok((
                self.wires[i].clone(),
                self.rails.iter().map(|r| r.crossings[i]).collect(),
            ));
        }
        let at = s.to_f64_nearest();
        let (i, value, slope) = self.plain.weights(at);
        let wire = self.plain.combine(i, value);
        let centre = self.layout.centre(&wire);
        let direction = unit(self.layout.centre(&self.plain.combine(i, slope)))?;
        let f = at - i as f64;
        let normal = unit(add(
            mul(self.normals[i], 1.0 - f),
            mul(self.normals[i + 1], f),
        ))?;
        let mut pairs = Vec::with_capacity(self.rails.len());
        let mut params = Vec::with_capacity(self.rails.len());
        for (rail, id) in self.rails.iter().zip(self.ids) {
            let local = rail_local(&self.layout, rail);
            let g = self.layout.point(&wire, rail.lp, rail.interval, local);
            let (lo, hi) = (rail.crossings[i], rail.crossings[i + 1]);
            let mut phi = |t: f64| -> Result<f64, Refusal> {
                Ok(dot(sub(rail.path.at(t, dec)?.0, g), normal))
            };
            let (a, b) = (phi(lo)?, phi(hi)?);
            let t = if a == 0.0 {
                lo
            } else if b == 0.0 {
                hi
            } else if a.signum() != b.signum() {
                bisect(lo, hi, a, &mut phi)?
            } else {
                return Err(refusal(
                    "loft.rail-crossing",
                    format!(
                        "rail {id} does not cross the station plane between sections {i} and {}",
                        i + 1
                    ),
                ));
            };
            pairs.push((g, rail.path.at(t, dec)?.0));
            params.push(t);
        }
        let tiny = 1e-9 * self.size;
        let kept = match pairs.as_slice() {
            [_, _] => self
                .kept
                .as_ref()
                .and_then(|kept| kept.map(&wire, &pairs, tiny)),
            _ => None,
        };
        let moved: Vec<V> = if let Some(moved) = kept {
            moved
        } else {
            match pairs.as_slice() {
                [] => wire,
                [(g, target)] => {
                    let a = sub(*g, centre);
                    let b = sub(*target, centre);
                    let across = |v: V| sub(v, mul(direction, dot(v, direction)));
                    let (ap, bp) = (across(a), across(b));
                    let (la, lb) = (norm(ap), norm(bp));
                    if la <= tiny || lb <= tiny {
                        return Err(refusal(
                            "loft.rail-centre",
                            format!("rail {} passes through the loft's middle", self.ids[0]),
                        ));
                    }
                    let k = lb / la;
                    let (ah, bh) = (mul(ap, 1.0 / la), mul(bp, 1.0 / lb));
                    let (cos, sin) = (dot(ah, bh), dot(cross(ah, bh), direction));
                    let shift = dot(sub(b, a), direction);
                    wire.iter()
                        .map(|x| {
                            let v = sub(*x, centre);
                            let along = dot(v, direction);
                            let side = across(v);
                            let turned = add(mul(side, cos), mul(cross(direction, side), sin));
                            add(centre, add(mul(direction, along + shift), mul(turned, k)))
                        })
                        .collect()
                }
                [(g1, r1), (g2, r2)] => {
                    let e = sub(*g2, *g1);
                    let f = sub(*r2, *r1);
                    let (le, lf) = (norm(e), norm(f));
                    if le <= tiny || lf <= tiny {
                        return Err(refusal(
                            "loft.rails-meet",
                            "the two rails meet, so a station shrinks to nothing",
                        ));
                    }
                    let k = lf / le;
                    let (eh, fh) = (mul(e, 1.0 / le), mul(f, 1.0 / lf));
                    let axis = cross(eh, fh);
                    let (sin, cos) = (norm(axis), dot(eh, fh));
                    if sin <= 1e-15 && cos < 0.0 {
                        return Err(refusal(
                            "loft.rail-crossing",
                            "the two rails swap sides at a station",
                        ));
                    }
                    let turn = |v: V| {
                        if sin <= 1e-15 {
                            return v;
                        }
                        let w = mul(axis, 1.0 / sin);
                        add(
                            add(mul(v, cos), mul(cross(w, v), sin)),
                            mul(w, dot(w, v) * (1.0 - cos)),
                        )
                    };
                    wire.iter()
                        .map(|x| add(*r1, mul(turn(sub(*x, *g1)), k)))
                        .collect()
                }
                _ => self.warp(&wire, &pairs, normal, tiny)?,
            }
        };
        Ok((moved, params))
    }

    /// Moves a station so that the points three or more rails guide land on
    /// their targets (RECIPE.md section 4.12.1). First the affine move
    /// across the station's plane that fits the rails best in least squares,
    /// exact for three rails. What is left is taken up by a field of inverse
    /// multiquadrics about the guided points. The field moves controls, and a
    /// curve's point is linear in its controls for fixed weights, so the field
    /// is solved through the curves and moves every point of the station the
    /// same way wherever it is: charts that meet still meet. A control beside
    /// a smooth joint takes the field's first-order part about the joint, so
    /// the joint stays smooth. This adapts solidcore's `warp_station`.
    fn warp(&self, wire: &[V], pairs: &[(V, V)], normal: V, tiny: f64) -> Result<Vec<V>, Refusal> {
        let n = pairs.len() as f64;
        let (mut a_mid, mut q_mid) = ([0.0; 3], [0.0; 3]);
        for (g, r) in pairs {
            a_mid = add(a_mid, *g);
            q_mid = add(q_mid, *r);
        }
        let (a_mid, q_mid) = (mul(a_mid, 1.0 / n), mul(q_mid, 1.0 / n));
        let seed = if normal[0].abs() < 0.9 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let e1 = unit(sub(seed, mul(normal, dot(seed, normal))))?;
        let e2 = cross(normal, e1);
        // Least squares for the images u, v of e1, e2: r - q_mid ~ s u + t v.
        let (mut ss, mut st, mut tt) = (0.0, 0.0, 0.0);
        let (mut bs, mut bt) = ([0.0; 3], [0.0; 3]);
        for (g, r) in pairs {
            let d = sub(*g, a_mid);
            let (s, t) = (dot(d, e1), dot(d, e2));
            ss += s * s;
            st += s * t;
            tt += t * t;
            let q = sub(*r, q_mid);
            bs = add(bs, mul(q, s));
            bt = add(bt, mul(q, t));
        }
        let det = ss * tt - st * st;
        let scale = ss + tt;
        if det.is_nan() || det <= 1e-10 * scale * scale {
            return Err(refusal(
                "loft.rails-in-line",
                "three or more rails meet a station along one line; they have to surround the loft",
            ));
        }
        let u = mul(sub(mul(bs, tt), mul(bt, st)), 1.0 / det);
        let v = mul(sub(mul(bt, ss), mul(bs, st)), 1.0 / det);
        let affine = |x: V| {
            let d = sub(x, a_mid);
            add(
                add(q_mid, add(mul(u, dot(d, e1)), mul(v, dot(d, e2)))),
                mul(normal, dot(d, normal)),
            )
        };
        let mut moved: Vec<V> = wire.iter().map(|x| affine(*x)).collect();
        let at = |controls: &[V]| -> Vec<V> {
            self.rails
                .iter()
                .map(|rail| {
                    self.layout.point(
                        controls,
                        rail.lp,
                        rail.interval,
                        rail_local(&self.layout, rail),
                    )
                })
                .collect()
        };
        let guided = at(&moved);
        let rest: Vec<V> = pairs
            .iter()
            .zip(&guided)
            .map(|((_, target), point)| sub(*target, *point))
            .collect();
        if rest.iter().all(|r| norm(*r) <= tiny) {
            return Ok(moved);
        }
        // The field's width: the mean distance from each guided point to its
        // nearest other.
        let width = guided
            .iter()
            .enumerate()
            .map(|(i, p)| {
                guided
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| *j != i)
                    .map(|(_, q)| norm(sub(*p, *q)))
                    .fold(f64::INFINITY, f64::min)
            })
            .sum::<f64>()
            / n;
        let c2 = width.max(tiny) * width.max(tiny);
        let anchors = self.anchors(&moved, tiny);
        let phi = |x: V, centre: V, anchor: Option<V>| match anchor {
            None => {
                let d = sub(x, centre);
                1.0 / libm::sqrt(dot(d, d) + c2)
            }
            Some(a) => {
                let d = sub(a, centre);
                let r2 = dot(d, d) + c2;
                (1.0 - dot(d, sub(x, a)) / r2) / libm::sqrt(r2)
            }
        };
        let count = pairs.len();
        let mut matrix = vec![vec![0.0; count]; count];
        for (column, centre) in guided.iter().enumerate() {
            let field: Vec<V> = moved
                .iter()
                .zip(&anchors)
                .map(|(x, anchor)| [phi(*x, *centre, *anchor), 0.0, 0.0])
                .collect();
            for (row, value) in at(&field).iter().enumerate() {
                matrix[row][column] = value[0];
            }
        }
        let weights = solve(matrix, rest).ok_or_else(|| {
            refusal(
                "loft.rails-too-close",
                "the station's controls cannot move its guided points onto their rails independently",
            )
        })?;
        for (x, anchor) in moved.iter_mut().zip(&anchors) {
            let shift = guided
                .iter()
                .zip(&weights)
                .fold([0.0; 3], |sum, (centre, w)| {
                    add(sum, mul(*w, phi(*x, *centre, *anchor)))
                });
            *x = add(*x, shift);
        }
        Ok(moved)
    }

    /// For each control, the smooth joint it stands beside, if any: the
    /// shared end of two neighbouring charts of a loop where they are
    /// tangent. A chart's end, or a control beside two joints, has none.
    fn anchors(&self, wire: &[V], tiny: f64) -> Vec<Option<V>> {
        let mut ends = vec![false; wire.len()];
        for (lp, offsets) in self.layout.offsets.iter().enumerate() {
            for (k, &start) in offsets.iter().enumerate() {
                ends[start] = true;
                ends[start + self.layout.degrees[lp][k]] = true;
            }
        }
        let mut joints = Vec::new();
        for (lp, offsets) in self.layout.offsets.iter().enumerate() {
            for (k, &start) in offsets.iter().enumerate() {
                let next = (k + 1) % offsets.len();
                let degree = self.layout.degrees[lp][k];
                if degree < 2 || self.layout.degrees[lp][next] < 2 {
                    continue;
                }
                let (left, joint, right) = (start + degree - 1, start + degree, offsets[next] + 1);
                let (a, b) = (sub(wire[joint], wire[left]), sub(wire[right], wire[joint]));
                let (la, lb) = (norm(a), norm(b));
                if la <= tiny
                    || lb <= tiny
                    || dot(a, b) <= 0.0
                    || norm(cross(a, b)) > 1e-6 * la * lb
                {
                    continue;
                }
                joints.push((left, joint, right));
            }
        }
        let mut uses = vec![0u8; wire.len()];
        for &(left, _, right) in &joints {
            uses[left] += 1;
            uses[right] += 1;
        }
        let mut anchors = vec![None; wire.len()];
        for &(left, joint, right) in &joints {
            for side in [left, right] {
                if uses[side] == 1 && !ends[side] {
                    anchors[side] = Some(wire[joint]);
                }
            }
        }
        anchors
    }

    fn fit(&self, a: &Rational, b: &Rational, dec: &mut Decider) -> Result<Fit, Refusal> {
        let h = b - a;
        let at = |k: i64, n: i64| a + &(&h * &Rational::from_ratio(k, n).expect("nonzero"));
        let mut placed = Vec::with_capacity(4);
        for m in 0..4 {
            placed.push(self.station(&at(m, 3), dec)?);
        }
        let mut rows = Vec::with_capacity(placed[0].0.len());
        for c in 0..placed[0].0.len() {
            let exact = placed
                .iter()
                .map(|(wire, _)| {
                    Ok([
                        rational(wire[c][0])?,
                        rational(wire[c][1])?,
                        rational(wire[c][2])?,
                    ])
                })
                .collect::<Result<Vec<_>, Refusal>>()?;
            rows.push(exact_cubic([&exact[0], &exact[1], &exact[2], &exact[3]]));
        }
        let mut sample_error = 0.0_f64;
        let mut checked = 0;
        for j in 1..8 {
            let (target, _) = self.station(&at(j, 8), dec)?;
            let local = j as f64 / 8.0;
            for (c, x) in target.iter().enumerate() {
                let fit = controls([0, 1, 2, 3].map(|m| placed[m].0[c]));
                let error = norm(sub(cubic(&fit, local), *x));
                if !error.is_finite() {
                    return Err(bad("nonfinite sampled fitting error"));
                }
                sample_error = sample_error.max(error);
                checked += 1;
            }
        }
        let mut bounds = Vec::with_capacity(self.rails.len());
        for (r, rail) in self.rails.iter().enumerate() {
            let start = self.layout.offsets[rail.lp][rail.interval];
            let degree = self.layout.degrees[rail.lp][rail.interval];
            let [lo, hi] = &self.layout.bounds[rail.lp][rail.interval];
            let lambda = &(&rail.u - lo) / &(hi - lo);
            let g = guided_column(
                &rows[start..=start + degree],
                &self.layout.exact_weights[rail.lp][rail.interval],
                &lambda,
            );
            let t = placed
                .iter()
                .map(|(_, params)| rational(params[r]))
                .collect::<Result<Vec<_>, Refusal>>()?;
            bounds.push(rail.bound(&g, [&t[0], &t[1], &t[2], &t[3]], dec)?);
            checked += 1;
        }
        Ok(Fit {
            rows,
            sample_error,
            bounds,
            checked,
        })
    }
}

/// `m x = b` for a square system, each `b` a vector, by elimination with
/// partial pivoting; `None` when `m` is singular.
fn solve(mut m: Vec<Vec<f64>>, mut b: Vec<V>) -> Option<Vec<V>> {
    let n = b.len();
    let scale = m.iter().flatten().fold(0.0_f64, |a, v| a.max(v.abs()));
    for c in 0..n {
        let p = (c..n).max_by(|&i, &j| m[i][c].abs().total_cmp(&m[j][c].abs()))?;
        m.swap(c, p);
        b.swap(c, p);
        let pivot = m[c][c];
        if pivot.is_nan() || pivot.abs() <= 1e-12 * scale {
            return None;
        }
        for r in c + 1..n {
            let f = m[r][c] / pivot;
            if f != 0.0 {
                for k in c..n {
                    catallax_numbers::tick();
                    m[r][k] -= f * m[c][k];
                }
                b[r] = sub(b[r], mul(b[c], f));
            }
        }
    }
    let mut x = vec![[0.0; 3]; n];
    for r in (0..n).rev() {
        let mut acc = b[r];
        for k in r + 1..n {
            acc = sub(acc, mul(x[k], m[r][k]));
        }
        x[r] = mul(acc, 1.0 / m[r][r]);
    }
    Some(x)
}

type Controls = Vec<crate::loft::math::H>;

/// De Casteljau at `t` on exact homogeneous controls.
fn split_controls(c: &[crate::loft::math::H], t: &Rational) -> (Controls, Controls) {
    let t = Real::from(t.clone());
    let s = &Real::one() - &t;
    let mut rows = c.to_vec();
    let mut left = vec![rows[0].clone()];
    let mut right = vec![rows[rows.len() - 1].clone()];
    for level in 1..c.len() {
        for i in 0..c.len() - level {
            rows[i] =
                std::array::from_fn(|axis| &(&rows[i][axis] * &s) + &(&rows[i + 1][axis] * &t));
        }
        left.push(rows[0].clone());
        right.push(rows[c.len() - level - 1].clone());
    }
    right.reverse();
    (left, right)
}

/// Raises straight charts to cubics and splits every chart into `pieces`
/// equal parts, exactly, so that stations of three or more rails have
/// controls between the guided points to move. Every section's
/// curves and their correspondence are unchanged.
fn refine(
    common: Vec<Vec<crate::loft::math::Interval>>,
    pieces: i64,
) -> Vec<Vec<crate::loft::math::Interval>> {
    let third = Real::from(Rational::from_ratio(1, 3).expect("nonzero"));
    common
        .into_iter()
        .map(|intervals| {
            intervals
                .into_iter()
                .flat_map(|interval| {
                    let raise = |controls: Vec<Controls>| -> Vec<Controls> {
                        controls
                            .into_iter()
                            .map(|c| match c.as_slice() {
                                [a, b] => vec![
                                    a.clone(),
                                    std::array::from_fn(|i| &(&(&a[i] + &a[i]) + &b[i]) * &third),
                                    std::array::from_fn(|i| &(&(&b[i] + &b[i]) + &a[i]) * &third),
                                    b.clone(),
                                ],
                                _ => c,
                            })
                            .collect()
                    };
                    let sections = raise(interval.sections);
                    let own = raise(interval.own);
                    let [lo, hi] = interval.bounds;
                    let width = &hi - &lo;
                    (0..pieces)
                        .map(|k| {
                            let a = Rational::from_ratio(k, pieces).expect("nonzero");
                            let b = Rational::from_ratio(k + 1, pieces).expect("nonzero");
                            let piece = |c: &Controls| {
                                let upper = if b == q(1) {
                                    c.clone()
                                } else {
                                    split_controls(c, &b).0
                                };
                                if a.is_zero() {
                                    upper
                                } else {
                                    split_controls(&upper, &(&a / &b)).1
                                }
                            };
                            crate::loft::math::Interval {
                                bounds: [&lo + &(&width * &a), &lo + &(&width * &b)],
                                sections: sections.iter().map(piece).collect(),
                                own: own.iter().map(piece).collect(),
                            }
                        })
                        .collect::<Vec<_>>()
                })
                .collect()
        })
        .collect()
}

fn rail_local(layout: &Layout, rail: &Rail) -> f64 {
    let [lo, hi] = &layout.bounds[rail.lp][rail.interval];
    (&(&rail.u - lo) / &(hi - lo)).to_f64_nearest()
}

/// The common interval and local parameter of the section point nearest `p`.
fn nearest(layout: &Layout, wire: &[V], p: V) -> (usize, usize, f64, f64) {
    let mut best = (0, 0, 0.0, f64::INFINITY);
    for (lp, starts) in layout.offsets.iter().enumerate() {
        for interval in 0..starts.len() {
            let distance = |t: f64| {
                let d = sub(layout.point(wire, lp, interval, t), p);
                dot(d, d)
            };
            let mut local = (0.0, f64::INFINITY);
            for k in 0..=PROJECTION_SAMPLES {
                let t = k as f64 / PROJECTION_SAMPLES as f64;
                let d = distance(t);
                if d < local.1 {
                    local = (t, d);
                }
            }
            let step = 1.0 / PROJECTION_SAMPLES as f64;
            let (mut lo, mut hi) = ((local.0 - step).max(0.0), (local.0 + step).min(1.0));
            let ratio = (libm::sqrt(5.0) - 1.0) / 2.0;
            for _ in 0..100 {
                let x1 = hi - ratio * (hi - lo);
                let x2 = lo + ratio * (hi - lo);
                if distance(x1) <= distance(x2) {
                    hi = x2;
                } else {
                    lo = x1;
                }
            }
            let refined = 0.5 * (lo + hi);
            let at = distance(refined);
            let (t, d) = if at <= local.1 { (refined, at) } else { local };
            if d < best.3 {
                best = (lp, interval, t, d);
            }
        }
    }
    (best.0, best.1, best.2, libm::sqrt(best.3))
}

/// The fitted walls and caps of a loft with rails, before anything is measured.
pub(super) fn laid_out(
    recipe: &Recipe,
    step: &Step,
    profiles: &im::OrdMap<StepId, crate::Profile>,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(BodyEdit, SweepChecks, Vec<catallax_recipe::Role>), Refusal> {
    let Operation::Loft {
        sections,
        shape,
        rails,
    } = &step.op
    else {
        return Err(bad("the guided loft context needs a loft step"));
    };
    if tolerance.sign() != Sign::Positive {
        return Err(bad("a guided loft needs a positive tolerance"));
    }
    // No rails: the plain loft fitted numerically, where the exact loft has
    // no certificate.
    if rails.len() > MAX_RAILS {
        return Err(refusal(
            "loft.rails-unsupported",
            "a guided loft takes at most sixteen rails",
        ));
    }
    let crate::loft::Sections::Corresponding(crate::loft::Correspondence {
        validated,
        infos,
        common,
    }) = crate::loft::correspond(recipe, sections, profiles, dec)?
    else {
        return Err(refusal(
            "loft.rails-empty",
            "a loft with rails needs nonempty sections",
        ));
    };
    let common = if rails.len() >= 3 {
        // Two pieces a rail at least, so the controls stay denser than the
        // guided points and follow the field closely.
        refine(common, WARP_PIECES.max(2 * rails.len() as i64))
    } else {
        common
    };
    let n = sections.len();
    let tol = tolerance.to_f64_nearest();
    let allowance = tolerance / &q(4);
    let allowance_squared = &allowance * &allowance;

    // Each section's controls in binary64, and its authored charts checked
    // against their rounded copies, as the sweep checks its profile.
    let mut layout = Layout {
        offsets: Vec::new(),
        degrees: Vec::new(),
        weights: Vec::new(),
        exact_weights: Vec::new(),
        bounds: Vec::new(),
    };
    let mut wires: Vec<Vec<V>> = vec![Vec::new(); n];
    let mut profile_squared = q(0);
    let mut profile_samples = 0;
    for intervals in &common {
        let mut offsets = Vec::new();
        let mut degrees = Vec::new();
        let mut weights = Vec::new();
        let mut exact_weights = Vec::new();
        let mut bounds = Vec::new();
        for interval in intervals {
            let degree = interval.sections[0].len() - 1;
            offsets.push(wires[0].len());
            degrees.push(degree);
            let exact = interval.sections[0]
                .iter()
                .map(|p| Ok(dec.enclose_budgeted_at(&p[3], 128)?.mid()))
                .collect::<Result<Vec<_>, Refusal>>()?;
            weights.push(exact.iter().map(Rational::to_f64_nearest).collect());
            let knots: Vec<Rational> = std::iter::repeat_n(interval.bounds[0].clone(), degree + 1)
                .chain(std::iter::repeat_n(interval.bounds[1].clone(), degree + 1))
                .collect();
            for (station, controls) in interval.sections.iter().enumerate() {
                let mut points = Vec::with_capacity(controls.len());
                for p in controls {
                    catallax_numbers::tick();
                    let coordinate = |axis: usize, dec: &mut Decider| -> Result<f64, Refusal> {
                        Ok(dec
                            .enclose_budgeted_at(&(&p[axis] / &p[3]), 128)?
                            .mid()
                            .to_f64_nearest())
                    };
                    let x = [
                        coordinate(0, dec)?,
                        coordinate(1, dec)?,
                        coordinate(2, dec)?,
                    ];
                    wires[station].push(x);
                    points.push(point(x)?);
                }
                let source =
                    BSplineCurve::from_homogeneous(degree, knots.clone(), controls.clone(), dec)?;
                let fitted = BSplineCurve::new(
                    degree,
                    knots.clone(),
                    points,
                    exact.iter().cloned().map(Real::from).collect(),
                    dec,
                )?;
                for i in 0..=8 {
                    let t = &interval.bounds[0]
                        + &((&interval.bounds[1] - &interval.bounds[0])
                            * Rational::from_ratio(i, 8).expect("fixed samples"));
                    let at = Real::from(t);
                    let delta = source
                        .point_at(&at, dec)?
                        .minus(&fitted.point_at(&at, dec)?);
                    let upper = dec.enclose_budgeted_at(&delta.norm_squared(), 128)?.hi();
                    profile_squared = profile_squared.max(upper);
                    profile_samples += 1;
                }
            }
            exact_weights.push(exact);
            bounds.push(interval.bounds.clone());
        }
        layout.offsets.push(offsets);
        layout.degrees.push(degrees);
        layout.weights.push(weights);
        layout.exact_weights.push(exact_weights);
        layout.bounds.push(bounds);
    }
    if profile_squared > allowance_squared {
        return Err(bad(
            "the numerical section proposal does not meet the stated sample tolerance",
        ));
    }
    let profile_error = sample_error_bound(&profile_squared)?;

    let frames = validated
        .iter()
        .map(|profile| sketch_frame(profile, dec))
        .collect::<Result<Vec<_>, Refusal>>()?;
    let mut normals = frames
        .iter()
        .map(|f| unit(cross(f.x, f.y)))
        .collect::<Result<Vec<_>, Refusal>>()?;
    let first = normals[0];
    for normal in normals.iter_mut().skip(1) {
        if dot(*normal, first) < 0.0 {
            *normal = mul(*normal, -1.0);
        }
    }
    let size = {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for x in wires.iter().flatten() {
            lo = std::array::from_fn(|a| lo[a].min(x[a]));
            hi = std::array::from_fn(|a| hi[a].max(x[a]));
        }
        norm(sub(hi, lo))
    };
    let plain = Plain::new(wires.clone(), *shape);

    // Each rail meets every section's plane once, at the point of the
    // section with the parameter where it meets the first.
    let mut guided_rails = Vec::with_capacity(rails.len());
    let mut checked = profile_samples;
    for id in rails {
        let (_, motion) = super::recipe::recipe_path(recipe, id)?;
        let path = Path::new(&motion, dec)?;
        let arc = match recipe.step(id).map(|s| &s.op) {
            Some(Operation::Path { start, segments }) => match segments.as_slice() {
                [
                    PathSegment::Arc {
                        centre, to, axis, ..
                    },
                ] => arc_rail(start, centre, to, axis, dec)?,
                _ => None,
            },
            _ => None,
        };
        let exact = match (&motion, &path, arc) {
            (SweepPath::Line { start, end }, _, _) => ExactRail::Line {
                start: Box::new(rpoint(start)),
                delta: Box::new(rpoint(end).minus(&rpoint(start))),
            },
            (SweepPath::Spline { .. }, Path::Spline(curve), _) => ExactRail::Spline {
                curve: curve.clone(),
                arc: None,
            },
            (_, _, Some((curve, map))) => ExactRail::Spline {
                curve,
                arc: Some(map),
            },
            _ => {
                return Err(refusal(
                    "loft.rail-kind",
                    format!(
                        "rail {id} must be one line, spline or arc of less than a half turn; helix rails are not certified yet"
                    ),
                ));
            }
        };
        let samples = match &path {
            Path::Spline(curve) => CROSSING_SAMPLES.max(curve.knots().len() * 16),
            _ => CROSSING_SAMPLES,
        };
        let mut crossings: Vec<f64> = Vec::with_capacity(n);
        for (i, frame) in frames.iter().enumerate() {
            let normal = normals[i];
            let mut phi = |t: f64| -> Result<f64, Refusal> {
                Ok(dot(sub(path.at(t, dec)?.0, frame.origin), normal))
            };
            let found = roots(0.0, 1.0, samples, 1e-12 * size, &mut phi)?;
            let [t] = found.as_slice() else {
                return Err(refusal(
                    "loft.rail-crossing",
                    format!(
                        "rail {id} meets the plane of section {i} {} times; it must cross each section's plane once",
                        found.len()
                    ),
                ));
            };
            if crossings.last().is_some_and(|last| t <= last) {
                return Err(refusal(
                    "loft.rail-crossing",
                    format!("rail {id} does not run through the sections in order"),
                ));
            }
            crossings.push(*t);
        }
        let start = path.at(crossings[0], dec)?.0;
        let (lp, interval, local, _) = nearest(&layout, &wires[0], start);
        let [lo, hi] = &layout.bounds[lp][interval];
        let u = lo + &((hi - lo) * rational(local)?);
        let rail = Rail {
            path,
            exact,
            lp,
            interval,
            u,
            crossings,
        };
        let local = rail_local(&layout, &rail);
        for (i, wire) in wires.iter().enumerate() {
            let on = rail.path.at(rail.crossings[i], dec)?.0;
            let off = norm(sub(layout.point(wire, lp, interval, local), on));
            if off.is_nan() || off > tol / 4.0 {
                return Err(refusal(
                    "loft.rail-off-section",
                    format!(
                        "rail {id} meets section {i} {off:e} mm from the point that corresponds to its start; the tolerance allows {:e}",
                        tol / 4.0
                    ),
                ));
            }
            checked += 1;
        }
        guided_rails.push(rail);
    }
    for (i, a) in guided_rails.iter().enumerate() {
        let pa = a.path.at(a.crossings[0], dec)?.0;
        for b in &guided_rails[i + 1..] {
            let pb = b.path.at(b.crossings[0], dec)?.0;
            if norm(sub(pa, pb)) <= 1e-9 * size {
                return Err(refusal(
                    "loft.rails-meet",
                    "two rails start at one point of the first section",
                ));
            }
        }
    }
    let kept = Kept::find(&layout, &wires, &guided_rails, size, dec)?;
    let guided = Guided {
        layout,
        plain,
        wires,
        normals,
        rails: guided_rails,
        ids: rails,
        size,
        kept,
    };

    // Certified station refinement: split every span whose rail bound
    // exceeds the tolerance or whose sampled fit exceeds a quarter of it.
    let limit = tolerance * tolerance;
    let mut stations: Vec<Rational> = (0..n as i64).map(q).collect();
    let mut fits: BTreeMap<(Rational, Rational), Fit> = BTreeMap::new();
    loop {
        let spans = stations.len() - 1;
        dec.charge_work(spans as u64)?;
        let mut splits = Vec::new();
        let mut worst = q(0);
        let mut worst_fit = 0.0_f64;
        for pair in stations.windows(2) {
            let key = (pair[0].clone(), pair[1].clone());
            if !fits.contains_key(&key) {
                let fit = guided.fit(&pair[0], &pair[1], dec)?;
                fits.insert(key.clone(), fit);
            }
            let fit = &fits[&key];
            let bound = fit.bounds.iter().max().cloned().unwrap_or_else(|| q(0));
            if fit.sample_error > tol / 4.0 || bound > limit {
                splits.push((&pair[0] + &pair[1]).mul_pow2(-1));
            }
            worst = worst.max(bound);
            worst_fit = worst_fit.max(fit.sample_error);
        }
        if splits.is_empty() {
            break;
        }
        if spans + splits.len() > MAX_SPANS {
            return Err(refusal(
                "loft.rail-station-cap",
                format!(
                    "{spans} spans reach a rail bound of {:e} mm against a tolerance of {tol:e} mm and a sampled fit error of {worst_fit:e} mm against {:e} mm; no tolerance was enlarged",
                    sample_error_bound(&worst)?,
                    tol / 4.0
                ),
            ));
        }
        stations.extend(splits);
        stations.sort();
    }

    let mut checks = SweepChecks {
        sections: stations.len() - 1,
        checked_points: checked,
        max_sample_error_mm: 0.0,
        max_profile_sample_error_mm: profile_error,
        max_motion_endpoint_error_mm: None,
        proved_wall_bound_mm: None,
        rail_bounds_mm: Vec::new(),
    };
    let mut rail_squared = vec![q(0); guided.rails.len()];
    for pair in stations.windows(2) {
        let fit = &fits[&(pair[0].clone(), pair[1].clone())];
        checks.checked_points += fit.checked;
        checks.max_sample_error_mm = checks.max_sample_error_mm.max(fit.sample_error);
        for (worst, bound) in rail_squared.iter_mut().zip(&fit.bounds) {
            *worst = worst.clone().max(bound.clone());
        }
    }
    checks.rail_bounds_mm = rail_squared
        .iter()
        .map(sample_error_bound)
        .collect::<Result<_, _>>()?;

    // Orientation: the first cap faces against the loft's direction.
    let start_frame = frames[0];
    let mut end_frame = frames[n - 1];
    let slope = |s: f64| {
        let (i, _, weights) = guided.plain.weights(s);
        guided.layout.centre(&guided.plain.combine(i, weights))
    };
    let orientation = dot(cross(start_frame.x, start_frame.y), slope(0.0));
    if orientation == 0.0 {
        return Err(refusal(
            "loft.admissibility-unproven",
            "the loft runs along its first section's plane",
        ));
    }
    let positive = orientation > 0.0;
    if (dot(cross(end_frame.x, end_frame.y), slope((n - 1) as f64)) > 0.0) != positive {
        end_frame.y = mul(end_frame.y, -1.0);
    }
    let last = Rational::from_i64((n - 1) as i64);
    let mut assembly = Assembly::new(common.len(), positive);
    for (lp, intervals) in common.iter().enumerate() {
        for (k, interval) in intervals.iter().enumerate() {
            let segment = authored_segment(&interval.bounds, &infos[lp].ids).clone();
            let start = guided.layout.offsets[lp][k];
            let degree = guided.layout.degrees[lp][k];
            let uknots: Vec<Rational> = std::iter::repeat_n(interval.bounds[0].clone(), degree + 1)
                .chain(std::iter::repeat_n(interval.bounds[1].clone(), degree + 1))
                .collect();
            for (span, pair) in stations.windows(2).enumerate() {
                dec.charge_work(1)?;
                let fit = &fits[&(pair[0].clone(), pair[1].clone())];
                let v = [&pair[0] / &last, &pair[1] / &last];
                let mut points = Vec::with_capacity((degree + 1) * 4);
                let mut weights = Vec::with_capacity((degree + 1) * 4);
                for (j, row) in fit.rows[start..=start + degree].iter().enumerate() {
                    for p in row {
                        catallax_numbers::tick();
                        points.push(Point3::new(
                            p[0].clone().into(),
                            p[1].clone().into(),
                            p[2].clone().into(),
                        ));
                        weights.push(Real::from(guided.layout.exact_weights[lp][k][j].clone()));
                    }
                }
                let vknots: Vec<Rational> = std::iter::repeat_n(v[0].clone(), 4)
                    .chain(std::iter::repeat_n(v[1].clone(), 4))
                    .collect();
                let carrier = BSplineSurface::new(
                    [degree, 3],
                    [uknots.clone(), vknots],
                    [degree + 1, 4],
                    points,
                    weights,
                    dec,
                )?;
                let operation = catallax_numbers::OperationSpan::begin(
                    "brep",
                    &step.id,
                    "guided-loft-patch",
                    dec,
                );
                let patch = RationalPatch::new(carrier, dec);
                operation.finish(dec, patch.as_ref().err(), None);
                let patch = patch?;
                let ends = Section {
                    t: v,
                    frames: [start_frame, start_frame, end_frame, end_frame],
                };
                assembly.side(
                    lp,
                    &segment,
                    span,
                    &patch,
                    infos[lp].material_forward,
                    &ends,
                )?;
            }
        }
    }
    assembly.caps(start_frame, end_frame, dec)?;
    Ok((assembly.edit, checks, assembly.roles))
}
