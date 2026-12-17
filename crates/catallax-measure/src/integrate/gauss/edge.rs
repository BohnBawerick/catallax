//! Product Gauss integration along one boundary piece of a trimmed patch.
//!
//! On a patch domain bounded by rows and sections, Green's theorem turns the
//! area integral of a form `f(u, v)` into `∮ F dv` around the boundary, with
//! `F(u, v)` the integral of `f(s, v)` for `s` from a fixed base `b` to `u`.
//! Along a piece `(u(t), v(t))`, substituting `s = b + P τ` with
//! `P = u(t) - b` gives `F = ∫_0^1 P f(b + P τ, v) dτ`. The piece then
//! adds the integral over `(t, τ)` of `P f(b + P τ, v(t)) v'(t)`, which a
//! product rule bounds exactly as a rectangle panel: Gauss nodes give the
//! quadrature, and complete-box pure partial remainders bound its error.

use super::*;

use super::super::REMAINDER_PARTS;

/// Taylor jets of a boundary piece's patch coordinates in its own parameter
/// `t`. Coefficient `k` is the `k`th derivative divided by `k!`. Jets at a
/// ball hold at every parameter in it.
pub(crate) trait BoundaryJets {
    fn jets(&self, t: &Ball, order: usize, work: &mut Work) -> Checked<[Vec<Ball>; 2]>;
}

fn jets(
    piece: &dyn BoundaryJets,
    t: &Ball,
    order: usize,
    work: &mut Work,
) -> Checked<[Vec<Ball>; 2]> {
    // A jet is one solve per coefficient. Charge it like the Ball steps
    // that would compute it.
    for _ in 0..=order {
        work.charge()?;
    }
    let jets = piece.jets(t, order, work)?;
    if jets.iter().any(|jet| jet.len() <= order) {
        return Err(certificate());
    }
    Ok(jets)
}

impl Program {
    /// One panel of the boundary integral over `t` and `τ`. The program
    /// reads `(U, V, P, Q)`, the point `(b + P τ, v)`, the reach `P` and
    /// `Q = v'`, and returns each form already multiplied by `P Q`. With no
    /// rule the panel is the box enclosure times the panel's area.
    pub(crate) fn boundary_panel(
        &self,
        t: [&Rational; 2],
        tau: [&Rational; 2],
        base: &Ball,
        piece: &dyn BoundaryJets,
        rule: Option<&Rule>,
        errors: &mut [f64; 2],
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        if t[0] >= t[1] || tau[0] >= tau[1] {
            return Err(certificate());
        }
        let widths = [t[1] - t[0], tau[1] - tau[0]];
        let ranges = [work.interval(t[0], t[1])?, work.interval(tau[0], tau[1])?];
        let Some(rule) = rule else {
            let [u, v] = jets(piece, &ranges[0], 1, work)?;
            let reach = work.sub(&u[0], base)?;
            let along = work.mul(&reach, &ranges[1])?;
            let point = work.add(base, &along)?;
            let input = [[point], [v[0].clone()], [reach], [v[1].clone()]];
            let area = work.rational(&(&widths[0] * &widths[1]))?;
            return self
                .evaluate(&input, Coefficients::All, work)?
                .into_iter()
                .map(|[value]| work.mul(&value, &area))
                .collect();
        };
        let centers = [
            work.rational(&(t[0] + t[1]).mul_pow2(-1))?,
            work.rational(&(tau[0] + tau[1]).mul_pow2(-1))?,
        ];
        let halves = [
            work.rational(&widths[0].mul_pow2(-1))?,
            work.rational(&widths[1].mul_pow2(-1))?,
        ];
        let mut nodes = [Vec::with_capacity(8), Vec::with_capacity(8)];
        for axis in 0..2 {
            for (point, weight) in &rule.points {
                let offset = work.mul(&halves[axis], point)?;
                nodes[axis].push((work.add(&centers[axis], &offset)?, weight));
            }
        }
        let zero = work.rational(&Rational::zero())?;
        let mut sums = vec![zero; self.outputs.len()];
        for (t, wt) in &nodes[0] {
            let [u, v] = jets(piece, t, 1, work)?;
            let reach = work.sub(&u[0], base)?;
            for (tau, wtau) in &nodes[1] {
                let along = work.mul(&reach, tau)?;
                let point = work.add(base, &along)?;
                let input = [[point], [v[0].clone()], [reach.clone()], [v[1].clone()]];
                let weight = work.mul(wt, wtau)?;
                for (sum, [value]) in
                    sums.iter_mut()
                        .zip(self.evaluate(&input, Coefficients::All, work)?)
                {
                    let value = work.mul(&value, &weight)?;
                    *sum = work.add(sum, &value)?;
                }
            }
        }
        let scale = work.mul(&halves[0], &halves[1])?;
        for sum in &mut sums {
            *sum = work.mul(sum, &scale)?;
        }
        // Remainder along t: every input is a jet in t, and the coefficient
        // must hold over the whole panel. An implicit section's jets over a
        // range widen much faster than the range, so where the bound over
        // the whole panel outweighs the panel's quadrature, it is taken
        // again as the hull of its bounds on equal parts of the panel.
        let mut along_t = self.remainder_along(t, 1, base, &ranges[1], piece, work)?;
        let factor = work.rational(&super::tensor::remainder_factor(&widths, 0))?;
        let mut wide = false;
        for (sum, remainder) in sums.iter().zip(&along_t) {
            wide |= work.mul(remainder, &factor)?.rad() > sum.rad();
        }
        if wide {
            along_t = self.remainder_along(t, REMAINDER_PARTS, base, &ranges[1], piece, work)?;
        }
        // Remainder along τ: only the point moves, at rate P.
        let [u, v] = jets(piece, &ranges[0], 1, work)?;
        let reach = work.sub(&u[0], base)?;
        let mut input: [[Ball; SIZE]; 4] = std::array::from_fn(|_| work.zeros());
        let along = work.mul(&reach, &ranges[1])?;
        input[0][0] = work.add(base, &along)?;
        input[0][1] = reach.clone();
        input[1][0] = v[0].clone();
        input[2][0] = reach;
        input[3][0] = v[1].clone();
        let along_tau = self.evaluate(&input, Coefficients::GaussRemainder, work)?;
        let along_tau: Vec<Ball> = along_tau.into_iter().map(|b| b[ORDER].clone()).collect();
        for (axis, remainder) in [along_t, along_tau].into_iter().enumerate() {
            let factor = work.rational(&super::tensor::remainder_factor(&widths, axis))?;
            for (sum, remainder) in sums.iter_mut().zip(remainder) {
                let error = work.mul(&remainder, &factor)?;
                errors[axis] += (&error.hi() - &error.lo()).to_f64_nearest();
                if error.rad() > sum.rad() {
                    work.quadrature_dominates = true;
                }
                *sum = work.add(sum, &error)?;
            }
        }
        Ok(sums)
    }
}

impl Program {
    /// The whole-panel coefficient of order 16 along the piece, for each
    /// output, as the hull of its bounds on `parts` equal parts of `t`.
    fn remainder_along(
        &self,
        t: [&Rational; 2],
        parts: u32,
        base: &Ball,
        tau: &Ball,
        piece: &dyn BoundaryJets,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        let mut hull: Option<Vec<(Rational, Rational)>> = None;
        let part = (t[1] - t[0]) / Rational::from_i64(i64::from(parts));
        for index in 0..parts {
            let start = t[0] + &(&part * &Rational::from_i64(i64::from(index)));
            let end = &start + &part;
            let range = work.interval(&start, &end)?;
            let [u, v] = jets(piece, &range, ORDER + 1, work)?;
            let mut input: [[Ball; SIZE]; 4] = std::array::from_fn(|_| work.zeros());
            for k in 0..SIZE {
                let reach = if k == 0 {
                    work.sub(&u[0], base)?
                } else {
                    u[k].clone()
                };
                let along = work.mul(&reach, tau)?;
                input[0][k] = if k == 0 {
                    work.add(base, &along)?
                } else {
                    along
                };
                input[1][k] = v[k].clone();
                input[2][k] = reach;
                let order = work.rational(&Rational::from_i64(k as i64 + 1))?;
                input[3][k] = work.mul(&v[k + 1], &order)?;
            }
            let bounds = self.evaluate(&input, Coefficients::GaussRemainder, work)?;
            hull = Some(match hull {
                None => bounds
                    .iter()
                    .map(|b| (b[ORDER].lo(), b[ORDER].hi()))
                    .collect(),
                Some(hull) => hull
                    .into_iter()
                    .zip(&bounds)
                    .map(|((lo, hi), b)| (lo.min(b[ORDER].lo()), hi.max(b[ORDER].hi())))
                    .collect(),
            });
        }
        hull.expect("at least one part")
            .iter()
            .map(|(lo, hi)| work.interval(lo, hi))
            .collect()
    }
}
