//! Whether a signed normal offset folds.
//!
//! With `I` and `II` the source's first and second fundamental forms and
//! `N` the unit normal of the u tangent crossed with the v tangent, the
//! offset `S + s N` has Jacobian `det(Id - s I^-1 II)` times the source's.
//! Its principal factors are `1 - s k` for the principal curvatures `k`.
//! Every offset between 0 and `d` is regular exactly when `I - d II` is
//! positive definite: the matrix is positive definite at 0, and positive
//! definite matrices form a convex cone.
//!
//! On a rational cell `S = X / w` with tangents `T_a = X_a w - X w_a` and
//! `n = T_u x T_v`, `E = T_u.T_u / w^4` and `L = R_uu / (w^2 |n|)` with
//! `R_ab = (w X_ab - w_ab X) . n`. Multiplying by `w^4 |n|` leaves the
//! condition `|n| [T_a.T_b] - d w^2 [R_ab]` positive definite. For `|n|`
//! between two rational bounds, positive definiteness at both bounds is
//! positive definiteness at `|n|`, by the same convexity.

use super::{
    Dense, Grid, cross, difference, offset_nets, offset_polynomials, product, range, split_net,
    three,
};
use crate::BSplineSurface;
use catallax_numbers::{Decider, Rational, Refusal, Sign};

/// Cell splits one knot span may use before the proof gives up.
const SPLITS: usize = 63;

fn scaled(p: &Dense, factor: &Rational, dec: &mut Decider) -> Result<Dense, Refusal> {
    let mut out = Dense::offset_zero(p.deg, dec)?;
    for (target, value) in out.c.iter_mut().zip(&p.c) {
        *target = dec.exact_mul(value, factor)?;
    }
    Ok(out)
}

fn sum(a: &Dense, b: &Dense, dec: &mut Decider) -> Result<Dense, Refusal> {
    a.sub_offset(&scaled(b, &Rational::from_i64(-1), dec)?, dec)
}

fn dot(a: &[Dense; 3], b: &[Dense; 3], dec: &mut Decider) -> Result<Dense, Refusal> {
    let mut total = product(&a[0], &b[0], dec)?;
    for (p, q) in a.iter().zip(b).skip(1) {
        total = sum(&total, &product(p, q, dec)?, dec)?;
    }
    Ok(total)
}

/// Rational bounds on the square root of a positive rational.
fn root(value: &Rational, dec: &mut Decider) -> Result<Option<[Rational; 2]>, Refusal> {
    let ball = dec.exact_ball(value, 96)?;
    let Some(root) = dec.exact_ball_sqrt(&ball)? else {
        return Ok(None);
    };
    let lo = root.lo();
    Ok((lo.sign() == Sign::Positive).then(|| [lo, root.hi()]))
}

/// Whether the 2 x 2 polynomial matrix `[a b; b c]` is proved positive
/// definite over the whole cell.
fn definite(a: &Dense, b: &Dense, c: &Dense, dec: &mut Decider) -> Result<bool, Refusal> {
    if range(a, dec)?[0].sign() != Sign::Positive {
        return Ok(false);
    }
    let determinant = difference(a, c, b, b, dec)?;
    Ok(range(&determinant, dec)?[0].sign() == Sign::Positive)
}

/// Whether the offsets of one cell up to `distance` are proved regular.
fn cell(net: &[Grid; 4], distance: &Rational, dec: &mut Decider) -> Result<bool, Refusal> {
    dec.check_deadline()?;
    let s = offset_polynomials(net, dec)?;
    let w = &s[3];
    let x = [&s[0], &s[1], &s[2]];
    let first = |p: &Dense, axis: usize, dec: &mut Decider| p.derivative_with(axis, true, dec);
    let xa = [
        three(|i| first(x[i], 0, dec))?,
        three(|i| first(x[i], 1, dec))?,
    ];
    let wa = [first(w, 0, dec)?, first(w, 1, dec)?];
    let tangent = |axis: usize, dec: &mut Decider| {
        three(|i| difference(&xa[axis][i], w, x[i], &wa[axis], dec))
    };
    let t = [tangent(0, dec)?, tangent(1, dec)?];
    let n = cross(&t[0], &t[1], dec)?;
    let [squared_lo, squared_hi] = range(&dot(&n, &n, dec)?, dec)?;
    if squared_lo.sign() != Sign::Positive {
        return Ok(false);
    }
    let (Some([length_lo, _]), Some([_, length_hi])) =
        (root(&squared_lo, dec)?, root(&squared_hi, dec)?)
    else {
        return Ok(false);
    };
    let metric = [
        dot(&t[0], &t[0], dec)?,
        dot(&t[0], &t[1], dec)?,
        dot(&t[1], &t[1], dec)?,
    ];
    let w_squared = product(w, w, dec)?;
    // d w^2 R_ab for ab = uu, uv, vv.
    let mut bending = Vec::with_capacity(3);
    for (axis, other) in [(0, 0), (0, 1), (1, 1)] {
        let x_ab = three(|i| first(&xa[axis][i], other, dec))?;
        let w_ab = first(&wa[axis], other, dec)?;
        let along = three(|i| difference(&x_ab[i], w, x[i], &w_ab, dec))?;
        let r = dot(&along, &n, dec)?;
        bending.push(scaled(&product(&w_squared, &r, dec)?, distance, dec)?);
    }
    for length in [&length_lo, &length_hi] {
        let entry = |k: usize, dec: &mut Decider| {
            scaled(&metric[k], length, dec)?.sub_offset(&bending[k], dec)
        };
        let a = entry(0, dec)?;
        let b = entry(1, dec)?;
        let c = entry(2, dec)?;
        if !definite(&a, &b, &c, dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

fn prove(
    net: [Grid; 4],
    depth: usize,
    splits_left: &mut usize,
    distance: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if cell(&net, distance, dec)? {
        return Ok(true);
    }
    if *splits_left == 0 {
        return Ok(false);
    }
    *splits_left -= 1;
    for child in split_net(&net, depth % 2, dec)? {
        if !prove(child, depth + 1, splits_left, distance, dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

impl BSplineSurface {
    /// Proves that every signed normal offset `S + s N` with `s` between 0
    /// and `distance` is regular over the closed rectangle of `span`,
    /// including one-sided values at its knots. `N` is the unit normal of the
    /// u tangent crossed with the v tangent. Regular means that no principal
    /// factor `1 - s k` vanishes, so the offset neither folds nor cusps there.
    /// This is a local test: two distant parts of the offset can still meet.
    ///
    /// `Ok(false)` means the proof did not close within its cell splits. The
    /// offset may fold, or the normal may vanish in the span.
    pub fn normal_offset_span_fold_free(
        &self,
        span: [usize; 2],
        distance: &Rational,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let net = self.value_net();
        let bounds = net.span_domain_budgeted(span, dec)?;
        let cell = offset_nets(net, span, bounds, dec)?;
        let mut splits = SPLITS;
        prove(cell, 0, &mut splits, distance, dec)
    }
}
