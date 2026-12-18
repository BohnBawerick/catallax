//! Certified offsets of curves along a direction (RECIPE.md section 4.27).
//!
//! A curve `c(t)`, a nonzero direction `d` and a signed distance `s` define
//! the offset `o(t) = c(t) + s N(t)`, with `N = (c' x d) / |c' x d|`. For a
//! curve in a plane square to `d` this is its offset in that plane, to the
//! right of the way it runs when seen from the side `d` points to for a
//! positive `s`. For any curve it is the curve on the offset of the sheet the
//! curve sweeps along `d` (RECIPE.md section 4.23).
//!
//! The offset of a spline or an arc is not rational in general. Each source
//! span here is an exact rational Bezier span, and its offset is fitted by
//! cubic Hermite pieces whose controls lie on a dyadic grid. Each piece is then
//! proved within the tolerance `e` of the true offset at matching parameters.
//! With the span `X / W` written in homogeneous form, `M = (X' W - X W') x d`
//! a positive multiple of `c' x d`, the fit `f` and `R = f W - X`, the
//! squared error is `|R|^2 / W^2 - 2 s (R . M) / (W |M|) + s^2`. So the error is
//! at most `e` exactly when `s (R . M) > 0` and
//! `4 s^2 (R . M)^2 W^2 - (|R|^2 + (s^2 - e^2) W^2)^2 |M|^2 >= 0`. Both sides
//! are polynomials in the piece's parameter, and their Bernstein coefficients,
//! computed exactly and halved where needed, prove the signs.
//!
//! A second proof shows the offset does not fold: `1 + s k > 0` along the
//! span, with `k` the curvature of the curve's projection square to `d`,
//! signed so that a positive `k` turns towards `-N`. A refusal names the
//! span that does not offset: its tangent runs along `d` or vanishes
//! (`offset.direction-along-tangent`), or the offset passes the tightest bend
//! (`offset.curve-folds`).

use catallax_numbers::{Decider, Rational, Refusal, Sign};

/// The direction along a tangent, or a vanishing tangent.
pub const OFFSET_ALONG_DIRECTION: &str = "offset.direction-along-tangent";
/// The offset passes the tightest bend of the curve's projection.
pub const OFFSET_FOLDS: &str = "offset.curve-folds";
/// No fit of the offset was proved within the tolerance.
pub const OFFSET_NOT_CERTIFIED: &str = "offset.not-certified";

/// The deepest halving of a fitted piece, and of a proof, before a refusal.
const FIT_DEPTH: u32 = 16;
const PROOF_DEPTH: u32 = 8;
/// Points per piece at which the binary64 fit check samples the offset.
const SAMPLES: usize = 8;

type Poly = Vec<Rational>;
type VPoly = [Poly; 3];
type Point = [Rational; 3];

/// One exact rational Bezier span over `u` in `[0, 1]`, in homogeneous form:
/// each control is `(w x, w y, w z, w)` with a positive weight `w`.
#[derive(Clone, Debug, PartialEq)]
pub struct OffsetSpan {
    controls: Vec<[Rational; 4]>,
}

/// The fitted offset of one span over a range of its parameter.
#[derive(Clone, Debug)]
pub struct FittedOffset {
    /// The node parameters, increasing, in the span's own parameter.
    pub nodes: Vec<Rational>,
    /// Each piece's cubic Bezier controls; a piece ends where the next starts.
    pub pieces: Vec<[Point; 4]>,
    /// The largest distance from the true offset found at the binary64 check
    /// points, in millimetres. The proved bound is the tolerance.
    pub max_sample_error_mm: f64,
}

fn refuse(code: &'static str, detail: impl Into<String>) -> Refusal {
    Refusal::new(code, detail)
}

fn charge(dec: &mut Decider, operations: usize, values: &[&Rational]) -> Result<(), Refusal> {
    let size = values.iter().map(|v| v.limbs()).max().unwrap_or(1);
    dec.charge_work(
        (operations as u64)
            .saturating_mul(size.saturating_mul(size))
            .max(1),
    )
}

impl OffsetSpan {
    /// A span from homogeneous controls. Every weight must be positive.
    pub fn new(controls: Vec<[Rational; 4]>) -> Result<Self, Refusal> {
        if controls.len() < 2 || controls.iter().any(|c| c[3].sign() != Sign::Positive) {
            return Err(refuse(
                "offset.span",
                "an offset span needs two or more controls with positive weights",
            ));
        }
        Ok(Self { controls })
    }

    /// The straight span from `from` to `to`.
    pub fn line(from: &Point, to: &Point) -> Self {
        let lift = |p: &Point| [p[0].clone(), p[1].clone(), p[2].clone(), Rational::one()];
        Self {
            controls: vec![lift(from), lift(to)],
        }
    }

    /// The homogeneous controls.
    pub fn controls(&self) -> &[[Rational; 4]] {
        &self.controls
    }

    /// The polynomial degree.
    pub fn degree(&self) -> usize {
        self.controls.len() - 1
    }

    /// The exact point at `u`.
    pub fn point(&self, u: &Rational) -> Point {
        let h = de_casteljau(&self.controls, u);
        let w = &h[3];
        std::array::from_fn(|i| h[i].checked_div(w).expect("positive weight"))
    }

    /// A positive multiple of the tangent at the start (`end = false`) or at
    /// the end, or `None` where every control repeats the end point.
    pub fn end_tangent(&self, end: bool) -> Option<Point> {
        let euclid = |c: &[Rational; 4]| -> Point {
            std::array::from_fn(|i| c[i].checked_div(&c[3]).expect("positive weight"))
        };
        let points: Vec<Point> = self.controls.iter().map(euclid).collect();
        let n = points.len();
        let base = if end { &points[n - 1] } else { &points[0] };
        let order: Vec<usize> = if end {
            (0..n - 1).rev().collect()
        } else {
            (1..n).collect()
        };
        for i in order {
            let v: Point = std::array::from_fn(|k| &points[i][k] - &base[k]);
            if v.iter().any(|x| !x.is_zero()) {
                return Some(if end { v.map(|x| -x) } else { v });
            }
        }
        None
    }

    /// The same curve over `[a, b]` of this span's parameter, again over
    /// `[0, 1]`.
    pub fn restricted(&self, a: &Rational, b: &Rational) -> Self {
        Self {
            controls: restrict(&self.controls, a, b),
        }
    }

    fn polys(&self) -> (VPoly, Poly) {
        let column = |i: usize| self.controls.iter().map(|c| c[i].clone()).collect();
        ([column(0), column(1), column(2)], column(3))
    }

    fn approx(&self) -> Vec<[f64; 4]> {
        self.controls
            .iter()
            .map(|c| c.each_ref().map(Rational::to_f64_nearest))
            .collect()
    }
}

/// De Casteljau's point of homogeneous controls at `u`.
fn de_casteljau(controls: &[[Rational; 4]], u: &Rational) -> [Rational; 4] {
    let mut row: Vec<[Rational; 4]> = controls.to_vec();
    let v = &Rational::one() - u;
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| std::array::from_fn(|k| &(&w[0][k] * &v) + &(&w[1][k] * u)))
            .collect();
    }
    row.pop().expect("nonempty")
}

/// The controls of the same polynomial curve over `[a, b]`.
fn restrict<const N: usize>(
    controls: &[[Rational; N]],
    a: &Rational,
    b: &Rational,
) -> Vec<[Rational; N]> {
    // Split at b, keep the left part, then split that at a / b.
    let left = split_at(controls, b).0;
    if a.is_zero() {
        return left;
    }
    let at = a.checked_div(b).expect("b > a >= 0");
    split_at(&left, &at).1
}

#[allow(clippy::type_complexity)]
fn split_at<const N: usize>(
    controls: &[[Rational; N]],
    u: &Rational,
) -> (Vec<[Rational; N]>, Vec<[Rational; N]>) {
    let v = &Rational::one() - u;
    let mut left = Vec::with_capacity(controls.len());
    let mut right = Vec::with_capacity(controls.len());
    let mut row: Vec<[Rational; N]> = controls.to_vec();
    left.push(row[0].clone());
    right.push(row[row.len() - 1].clone());
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| std::array::from_fn(|k| &(&w[0][k] * &v) + &(&w[1][k] * u)))
            .collect();
        left.push(row[0].clone());
        right.push(row[row.len() - 1].clone());
    }
    right.reverse();
    (left, right)
}

/// Exact Bernstein polynomials on `[0, 1]`.
mod poly {
    use super::{Poly, VPoly};
    use catallax_numbers::Rational;

    fn binomials(n: usize) -> Vec<Rational> {
        let mut out = Vec::with_capacity(n + 1);
        let mut c = Rational::one();
        out.push(c.clone());
        for k in 1..=n {
            c = (&c * &Rational::from_i64((n + 1 - k) as i64))
                .checked_div(&Rational::from_i64(k as i64))
                .expect("k > 0");
            out.push(c.clone());
        }
        out
    }

    pub(super) fn constant(value: Rational) -> Poly {
        vec![value]
    }

    pub(super) fn mul(a: &Poly, b: &Poly) -> Poly {
        let (m, n) = (a.len() - 1, b.len() - 1);
        let (bm, bn, bmn) = (binomials(m), binomials(n), binomials(m + n));
        let sa: Vec<Rational> = a.iter().zip(&bm).map(|(x, c)| x * c).collect();
        let sb: Vec<Rational> = b.iter().zip(&bn).map(|(x, c)| x * c).collect();
        let mut out = vec![Rational::zero(); m + n + 1];
        for (i, x) in sa.iter().enumerate() {
            if x.is_zero() {
                continue;
            }
            for (j, y) in sb.iter().enumerate() {
                out[i + j] = &out[i + j] + &(x * y);
            }
        }
        out.iter()
            .zip(&bmn)
            .map(|(x, c)| x.checked_div(c).expect("binomial is positive"))
            .collect()
    }

    pub(super) fn elevate(a: &Poly, degree: usize) -> Poly {
        let mut out = a.clone();
        while out.len() - 1 < degree {
            let n = out.len();
            let mut next = Vec::with_capacity(n + 1);
            next.push(out[0].clone());
            for i in 1..n {
                let t = Rational::from_ratio(i as i64, n as i64).expect("n > 0");
                next.push(&(&out[i - 1] * &t) + &(&out[i] * &(&Rational::one() - &t)));
            }
            next.push(out[n - 1].clone());
            out = next;
        }
        out
    }

    pub(super) fn add(a: &Poly, b: &Poly) -> Poly {
        let degree = (a.len().max(b.len())) - 1;
        let (a, b) = (elevate(a, degree), elevate(b, degree));
        a.iter().zip(&b).map(|(x, y)| x + y).collect()
    }

    pub(super) fn sub(a: &Poly, b: &Poly) -> Poly {
        let degree = (a.len().max(b.len())) - 1;
        let (a, b) = (elevate(a, degree), elevate(b, degree));
        a.iter().zip(&b).map(|(x, y)| x - y).collect()
    }

    pub(super) fn scale(a: &Poly, k: &Rational) -> Poly {
        a.iter().map(|x| x * k).collect()
    }

    pub(super) fn derivative(a: &Poly) -> Poly {
        let n = a.len() - 1;
        if n == 0 {
            return vec![Rational::zero()];
        }
        let k = Rational::from_i64(n as i64);
        a.windows(2).map(|w| &(&w[1] - &w[0]) * &k).collect()
    }

    pub(super) fn halves(a: &Poly) -> (Poly, Poly) {
        let half = Rational::from_ratio(1, 2).expect("two");
        let mut left = Vec::with_capacity(a.len());
        let mut right = Vec::with_capacity(a.len());
        let mut row = a.clone();
        left.push(row[0].clone());
        right.push(row[row.len() - 1].clone());
        while row.len() > 1 {
            row = row.windows(2).map(|w| &(&w[0] + &w[1]) * &half).collect();
            left.push(row[0].clone());
            right.push(row[row.len() - 1].clone());
        }
        right.reverse();
        (left, right)
    }

    pub(super) fn dot(a: &VPoly, b: &VPoly) -> Poly {
        add(
            &add(&mul(&a[0], &b[0]), &mul(&a[1], &b[1])),
            &mul(&a[2], &b[2]),
        )
    }

    /// `a x d` for a constant vector `d`.
    pub(super) fn cross_const(a: &VPoly, d: &[Rational; 3]) -> VPoly {
        [
            sub(&scale(&a[1], &d[2]), &scale(&a[2], &d[1])),
            sub(&scale(&a[2], &d[0]), &scale(&a[0], &d[2])),
            sub(&scale(&a[0], &d[1]), &scale(&a[1], &d[0])),
        ]
    }

    pub(super) fn cross(a: &VPoly, b: &VPoly) -> VPoly {
        [
            sub(&mul(&a[1], &b[2]), &mul(&a[2], &b[1])),
            sub(&mul(&a[2], &b[0]), &mul(&a[0], &b[2])),
            sub(&mul(&a[0], &b[1]), &mul(&a[1], &b[0])),
        ]
    }

    pub(super) fn dot_const(a: &VPoly, d: &[Rational; 3]) -> Poly {
        add(
            &add(&scale(&a[0], &d[0]), &scale(&a[1], &d[1])),
            &scale(&a[2], &d[2]),
        )
    }

    pub(super) fn size(a: &Poly) -> u64 {
        a.iter().map(Rational::limbs).max().unwrap_or(1)
    }
}

/// Whether `p` is positive (`strict`) or nonnegative on `[0, 1]`, proved
/// by the signs of its Bernstein coefficients after up to `depth` halvings.
/// `Ok(false)` means not proved.
fn proves(p: &Poly, strict: bool, depth: u32, dec: &mut Decider) -> Result<bool, Refusal> {
    let size = poly::size(p);
    dec.charge_work(
        (p.len() as u64 * p.len() as u64)
            .saturating_mul(size * size)
            .max(1),
    )?;
    let good = |x: &Rational| match x.sign() {
        Sign::Positive => true,
        Sign::Zero => !strict,
        Sign::Negative => false,
    };
    if p.iter().all(good) {
        return Ok(true);
    }
    // The end coefficients are the values at the ends.
    if !good(&p[0]) || !good(&p[p.len() - 1]) || depth == 0 {
        return Ok(false);
    }
    dec.check_deadline()?;
    let (left, right) = poly::halves(p);
    Ok(proves(&left, strict, depth - 1, dec)? && proves(&right, strict, depth - 1, dec)?)
}

/// Whether, on every part of `[0, 1]` after up to `depth` halvings, `a` is
/// nonnegative or `b` is positive.
fn either(a: &Poly, b: &Poly, depth: u32, dec: &mut Decider) -> Result<bool, Refusal> {
    let (sa, sb) = (poly::size(a), poly::size(b));
    let n = (a.len() * a.len() + b.len() * b.len()) as u64;
    dec.charge_work(n.saturating_mul(sa.max(sb).pow(2)).max(1))?;
    if a.iter().all(|x| x.sign() != Sign::Negative) || b.iter().all(|x| x.sign() == Sign::Positive)
    {
        return Ok(true);
    }
    if depth == 0 {
        return Ok(false);
    }
    dec.check_deadline()?;
    let (al, ar) = poly::halves(a);
    let (bl, br) = poly::halves(b);
    Ok(either(&al, &bl, depth - 1, dec)? && either(&ar, &br, depth - 1, dec)?)
}

/// The span's numerator and weight, and `M = (X' W - X W') x d`, a positive
/// multiple of `c' x d`. Polynomial spans keep their own degree.
fn tangent_normal(span: &OffsetSpan, d: &Point) -> (VPoly, Poly, VPoly, bool) {
    let (x, w) = span.polys();
    let polynomial = w.iter().all(|v| *v == w[0]);
    let m = if polynomial {
        let xd: VPoly = x.each_ref().map(poly::derivative);
        poly::cross_const(&xd, d)
    } else {
        let xd: VPoly = x.each_ref().map(poly::derivative);
        let wd = poly::derivative(&w);
        let v: VPoly =
            std::array::from_fn(|i| poly::sub(&poly::mul(&xd[i], &w), &poly::mul(&x[i], &wd)));
        poly::cross_const(&v, d)
    };
    (x, w, m, polynomial)
}

/// Proves that the offset of the span over `[a, b]` neither meets a tangent
/// along `d` nor folds: `|M| > 0`, and `1 + s k > 0` throughout.
pub fn certify_regular(
    span: &OffsetSpan,
    range: [&Rational; 2],
    direction: &Point,
    distance: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let span = span.restricted(range[0], range[1]);
    let (x, w, m, polynomial) = tangent_normal(&span, direction);
    let q = poly::dot(&m, &m);
    charge(dec, q.len() * q.len(), &[&q[0]])?;
    if !proves(&q, true, PROOF_DEPTH, dec)? {
        return Err(refuse(
            OFFSET_ALONG_DIRECTION,
            "the curve's tangent runs along the offset direction, or vanishes",
        ));
    }
    // c' x c'' . d is H . d / W^3, with H = W (X' x X'') - W' (X x X'') + W'' (X x X').
    let xd: VPoly = x.each_ref().map(poly::derivative);
    let xdd: VPoly = xd.each_ref().map(poly::derivative);
    // With a constant weight w0, c = X / w0, M = w0 (c' x d) and
    // c' x c'' = X' x X'' / w0^2, so the test is |M|^3 + s |d|^2 (X' x X'' . d) w0 > 0.
    let h = if polynomial {
        poly::cross(&xd, &xdd)
    } else {
        let wd = poly::derivative(&w);
        let wdd = poly::derivative(&wd);
        let t1 = poly::cross(&xd, &xdd).map(|p| poly::mul(&p, &w));
        let t2 = poly::cross(&x, &xdd).map(|p| poly::mul(&p, &wd));
        let t3 = poly::cross(&x, &xd).map(|p| poly::mul(&p, &wdd));
        std::array::from_fn(|i| poly::add(&poly::sub(&t1[i], &t2[i]), &t3[i]))
    };
    // 1 + s k > 0 is |M|^3 + s |d|^2 (H . d) W^3 > 0 for a rational span.
    let d2 = &(&(&direction[0] * &direction[0]) + &(&direction[1] * &direction[1]))
        + &(&direction[2] * &direction[2]);
    let w3 = if polynomial {
        poly::constant(w[0].clone())
    } else {
        poly::mul(&poly::mul(&w, &w), &w)
    };
    let k = poly::scale(
        &poly::mul(&poly::dot_const(&h, direction), &w3),
        &(distance * &d2),
    );
    let q3 = poly::mul(&poly::mul(&q, &q), &q);
    let gap = poly::sub(&q3, &poly::mul(&k, &k));
    if either(&k, &gap, PROOF_DEPTH, dec)? {
        Ok(())
    } else {
        Err(refuse(
            OFFSET_FOLDS,
            "the offset distance reaches past the curve's tightest bend, so the offset folds",
        ))
    }
}

/// Proves the cubic `fit` within `tolerance` of the span's offset over the
/// whole of `[0, 1]` at matching parameters. `Ok(false)` means not proved.
pub fn certify_fit(
    span: &OffsetSpan,
    fit: &[Point; 4],
    direction: &Point,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (x, w, m, polynomial) = tangent_normal(span, direction);
    let f: VPoly = std::array::from_fn(|i| fit.iter().map(|p| p[i].clone()).collect());
    let r: VPoly = if polynomial {
        let inverse = w[0].recip().expect("positive weight");
        std::array::from_fn(|i| poly::sub(&f[i], &poly::scale(&x[i], &inverse)))
    } else {
        std::array::from_fn(|i| poly::sub(&poly::mul(&f[i], &w), &x[i]))
    };
    let g = poly::dot(&r, &m);
    charge(dec, g.len() * g.len(), &[&g[0]])?;
    if !proves(&poly::scale(&g, distance), true, PROOF_DEPTH, dec)? {
        return Ok(false);
    }
    let q = poly::dot(&m, &m);
    let s2 = distance * distance;
    let gap = &s2 - &(tolerance * tolerance);
    let four_s2 = &Rational::from_i64(4) * &s2;
    let (left, e) = if polynomial {
        (
            poly::scale(&poly::mul(&g, &g), &four_s2),
            poly::add(&poly::dot(&r, &r), &poly::constant(gap)),
        )
    } else {
        let w2 = poly::mul(&w, &w);
        (
            poly::scale(&poly::mul(&poly::mul(&g, &g), &w2), &four_s2),
            poly::add(&poly::dot(&r, &r), &poly::scale(&w2, &gap)),
        )
    };
    let p = poly::sub(&left, &poly::mul(&poly::mul(&e, &e), &q));
    charge(dec, p.len() * p.len(), &[&p[0]])?;
    proves(&p, false, PROOF_DEPTH, dec)
}

/// Proves the point `at` within `tolerance` of the span's offset at `u`.
/// The tolerance must be less than the distance.
pub fn certify_point(
    span: &OffsetSpan,
    u: &Rational,
    at: &Point,
    direction: &Point,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (_, _, m_poly, _) = tangent_normal(span, direction);
    let m: Point = std::array::from_fn(|i| poly_value(&m_poly[i], u));
    let c = span.point(u);
    let r: Point = std::array::from_fn(|i| &at[i] - &c[i]);
    let dot = |a: &Point, b: &Point| &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2]);
    let g = dot(&r, &m);
    charge(dec, 40, &[&g, &c[0]])?;
    if (distance * &g).sign() != Sign::Positive {
        return Ok(false);
    }
    // |r - s m / |m||^2 <= e^2 exactly when 2 s (r . m) >= (|r|^2 + s^2 - e^2) |m|.
    let s2 = distance * distance;
    let e = &(&dot(&r, &r) + &s2) - &(tolerance * tolerance);
    if e.sign() != Sign::Positive {
        return Ok(true);
    }
    let left = &(&(&Rational::from_i64(4) * &s2) * &g) * &g;
    let right = &(&e * &e) * &dot(&m, &m);
    Ok(left >= right)
}

fn poly_value(p: &Poly, u: &Rational) -> Rational {
    let rows: Vec<[Rational; 1]> = p.iter().map(|x| [x.clone()]).collect();
    let v = &Rational::one() - u;
    let mut row = rows;
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| [&(&w[0][0] * &v) + &(&w[1][0] * u)])
            .collect();
    }
    row[0][0].clone()
}

/// The binary64 offset of the span at `u` and its derivative in `u`.
pub fn offset_at(
    span: &OffsetSpan,
    u: f64,
    direction: &[f64; 3],
    distance: f64,
) -> ([f64; 3], [f64; 3]) {
    offset_at_approx(&span.approx(), u, direction, distance)
}

fn bernstein(h: &[[f64; 4]], u: f64) -> [f64; 4] {
    let mut row = h.to_vec();
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| std::array::from_fn(|k| w[0][k] * (1.0 - u) + w[1][k] * u))
            .collect();
    }
    row[0]
}

fn derivative64(h: &[[f64; 4]]) -> Vec<[f64; 4]> {
    let n = (h.len() - 1) as f64;
    if h.len() == 1 {
        return vec![[0.0; 4]];
    }
    h.windows(2)
        .map(|w| std::array::from_fn(|k| n * (w[1][k] - w[0][k])))
        .collect()
}

fn cross64(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn dot64(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn offset_at_approx(h: &[[f64; 4]], u: f64, d: &[f64; 3], s: f64) -> ([f64; 3], [f64; 3]) {
    let h1 = derivative64(h);
    let h2 = derivative64(&h1);
    let (p, p1, p2) = (bernstein(h, u), bernstein(&h1, u), bernstein(&h2, u));
    let w = p[3];
    let c: [f64; 3] = std::array::from_fn(|i| p[i] / w);
    // c' = (X' W - X W') / W^2, c'' = (X'' - 2 W' c' - W'' c) / W.
    let c1: [f64; 3] = std::array::from_fn(|i| (p1[i] * w - p[i] * p1[3]) / (w * w));
    let c2: [f64; 3] = std::array::from_fn(|i| (p2[i] - 2.0 * p1[3] * c1[i] - p2[3] * c[i]) / w);
    let n = cross64(c1, *d);
    let n1 = cross64(c2, *d);
    let len = dot64(n, n).sqrt();
    let big_n: [f64; 3] = n.map(|x| x / len);
    let along = dot64(n, n1) / (len * len * len);
    let dn: [f64; 3] = std::array::from_fn(|i| n1[i] / len - n[i] * along);
    (
        std::array::from_fn(|i| c[i] + s * big_n[i]),
        std::array::from_fn(|i| c1[i] + s * dn[i]),
    )
}

/// The grid exponent `k`: fitted controls are multiples of `2^-k`, at most a
/// thousandth of the tolerance.
pub fn grid_exponent(tolerance: &Rational) -> i64 {
    let mut k = 0i64;
    let limit = tolerance
        .checked_div(&Rational::from_i64(1024))
        .expect("1024");
    while Rational::one().mul_pow2(-k) > limit && k < 200 {
        k += 1;
    }
    k
}

/// `v` rounded to the nearest multiple of `2^-k`.
pub fn round_to_grid(v: f64, k: i64) -> Rational {
    let scaled = v * 2f64.powi(k as i32);
    if scaled.abs() < 9.0e15 {
        Rational::from_f64_exact(scaled.round())
            .expect("finite")
            .mul_pow2(-k)
    } else {
        Rational::from_f64_exact(v).expect("finite")
    }
}

/// The point `p` rounded to the grid.
pub fn round_point(p: [f64; 3], k: i64) -> Point {
    p.map(|x| round_to_grid(x, k))
}

struct Node {
    u: Rational,
    value: Point,
    slope: [f64; 3],
}

/// Fits the offset of `span` over `[a, b]`, from `start` at `a` to `end`
/// at `b`, and proves every piece within `tolerance`. The two end points
/// must each lie within the tolerance of the offset; callers prove them with
/// [`certify_point`] at a tighter tolerance.
#[allow(clippy::too_many_arguments)]
pub fn fit_span(
    span: &OffsetSpan,
    range: [&Rational; 2],
    start: &Point,
    end: &Point,
    direction: &Point,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<FittedOffset, Refusal> {
    let approx = span.approx();
    let d64 = direction.each_ref().map(Rational::to_f64_nearest);
    let s64 = distance.to_f64_nearest();
    let target = tolerance.to_f64_nearest() / 4.0;
    let k = grid_exponent(tolerance);
    let node = |u: &Rational, value: Option<&Point>| -> Node {
        let (o, slope) = offset_at_approx(&approx, u.to_f64_nearest(), &d64, s64);
        Node {
            u: u.clone(),
            value: value.cloned().unwrap_or_else(|| round_point(o, k)),
            slope,
        }
    };
    let mut done: Vec<(Node, [Point; 4])> = Vec::new();
    // Pieces still to fit, as (start node, end node, depth), last first.
    let mut stack = vec![(node(range[0], Some(start)), node(range[1], Some(end)), 0u32)];
    let mut worst = 0.0f64;
    while let Some((a, b, depth)) = stack.pop() {
        dec.check_deadline()?;
        let du = &b.u - &a.u;
        let third = du.to_f64_nearest() / 3.0;
        let fit: [Point; 4] = [
            a.value.clone(),
            std::array::from_fn(|i| &a.value[i] + &round_to_grid(third * a.slope[i], k)),
            std::array::from_fn(|i| &b.value[i] - &round_to_grid(third * b.slope[i], k)),
            b.value.clone(),
        ];
        // The binary64 check at interior points.
        let fit64: Vec<[f64; 4]> = fit
            .iter()
            .map(|p| {
                [
                    p[0].to_f64_nearest(),
                    p[1].to_f64_nearest(),
                    p[2].to_f64_nearest(),
                    1.0,
                ]
            })
            .collect();
        let (u0, u1) = (a.u.to_f64_nearest(), b.u.to_f64_nearest());
        let mut error = 0.0f64;
        for j in 0..=SAMPLES {
            let v = j as f64 / SAMPLES as f64;
            let p = bernstein(&fit64, v);
            let (o, _) = offset_at_approx(&approx, u0 + v * (u1 - u0), &d64, s64);
            let e = ((p[0] - o[0]).powi(2) + (p[1] - o[1]).powi(2) + (p[2] - o[2]).powi(2)).sqrt();
            error = error.max(e);
        }
        let split = |a: Node, b: Node, stack: &mut Vec<(Node, Node, u32)>| {
            let middle = (&a.u + &b.u)
                .checked_div(&Rational::from_i64(2))
                .expect("two");
            let m = node(&middle, None);
            let m2 = Node {
                u: m.u.clone(),
                value: m.value.clone(),
                slope: m.slope,
            };
            // Right half first, so the left half is fitted next.
            stack.push((m2, b, depth + 1));
            stack.push((a, m, depth + 1));
        };
        if !error.is_finite() || error > target {
            if depth >= FIT_DEPTH {
                return Err(refuse(
                    OFFSET_NOT_CERTIFIED,
                    format!(
                        "the offset fit did not come within the tolerance after {FIT_DEPTH} halvings"
                    ),
                ));
            }
            split(a, b, &mut stack);
            continue;
        }
        let piece = span.restricted(&a.u, &b.u);
        if !certify_fit(&piece, &fit, direction, distance, tolerance, dec)? {
            if depth >= FIT_DEPTH {
                return Err(refuse(
                    OFFSET_NOT_CERTIFIED,
                    "no fitted offset piece was proved within the tolerance",
                ));
            }
            split(a, b, &mut stack);
            continue;
        }
        worst = worst.max(error);
        done.push((a, fit));
    }
    let mut nodes: Vec<Rational> = done.iter().map(|(n, _)| n.u.clone()).collect();
    nodes.push(range[1].clone());
    Ok(FittedOffset {
        nodes,
        pieces: done.into_iter().map(|(_, fit)| fit).collect(),
        max_sample_error_mm: worst,
    })
}
