//! Box enclosures along one boundary piece of a trimmed patch.
//!
//! On a patch domain bounded by rows and sections, Green's theorem turns the
//! area integral of a form `f(u, v)` into `∮ F dv` around the boundary, with
//! `F(u, v)` the integral of `f(s, v)` for `s` from a fixed base `b` to `u`.
//! Along a piece `(u(t), v(t))`, substituting `s = b + P τ` with
//! `P = u(t) - b` gives `F = ∫_0^1 P f(b + P τ, v) dτ`. The piece then
//! adds the integral over `(t, τ)` of `P f(b + P τ, v(t)) v'(t)`. The first
//! rounds take it as the box enclosure of that integrand times the box.

use super::*;

/// Taylor jets of a boundary piece's patch coordinates in its own parameter
/// `t`. Coefficient `k` is the `k`th derivative divided by `k!`. Jets at a
/// ball hold at every parameter in it.
pub(crate) trait BoundaryJets {
    fn jets(&self, t: &Ball, order: usize, work: &mut Work) -> Checked<[Vec<Ball>; 2]>;
}

impl Program {
    /// The enclosure of one box of the boundary integral over `t` and `τ`.
    /// The program reads `(U, V, P, Q)`, the point `(b + P τ, v)`, the reach
    /// `P` and `Q = v'`, and returns each form already multiplied by `P Q`.
    pub(crate) fn boundary_box(
        &self,
        t: [&Rational; 2],
        tau: [&Rational; 2],
        base: &Ball,
        piece: &dyn BoundaryJets,
        work: &mut Work,
    ) -> Checked<Vec<Ball>> {
        if t[0] >= t[1] || tau[0] >= tau[1] {
            return Err(certificate());
        }
        let area = work.rational(&(&(t[1] - t[0]) * &(tau[1] - tau[0])))?;
        let ranges = [work.interval(t[0], t[1])?, work.interval(tau[0], tau[1])?];
        // A jet is one solve per coefficient. Charge it like the Ball steps
        // that would compute it.
        for _ in 0..2 {
            work.charge()?;
        }
        let [u, v] = piece.jets(&ranges[0], 1, work)?;
        if u.len() < 2 || v.len() < 2 {
            return Err(certificate());
        }
        let reach = work.sub(&u[0], base)?;
        let along = work.mul(&reach, &ranges[1])?;
        let point = work.add(base, &along)?;
        let input = [[point], [v[0].clone()], [reach], [v[1].clone()]];
        self.evaluate(&input, Coefficients::All, work)?
            .into_iter()
            .map(|[value]| work.mul(&value, &area))
            .collect()
    }
}
