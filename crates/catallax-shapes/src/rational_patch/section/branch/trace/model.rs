//! Taylor models of a section piece on complex disks round a parameter.
//!
//! A Gauss rule's error on a panel follows from a bound on the integrand
//! over a Bernstein ellipse round the panel, so quadrature along a section
//! needs the cell root's analytic continuation off the real interval. About
//! a centre `c` the free chart coordinate is affine, `X(s) = x + x' s`, and
//! the solved one is the root `y(c + s)` of the cut `G`. Its Taylor
//! polynomial `P` comes from the implicit recurrence at the centre, a point,
//! where ball enclosures stay tight; no derivative is ever bounded over a
//! range.
//!
//! On a disk `|s| <= r` let `eps` bound `|G(X(s), P(s))|` and `V` bound
//! `|G_y(X(s), P(s) + e) - L|` for `|e| <= delta`, with `L` the transverse
//! derivative at the centre. Where `eps + V delta < |L| delta`, Rouché's
//! theorem gives `G(X(s), P(s) + e)` exactly one zero in `|e| < delta`, as
//! `L e` has. That zero is analytic in `s`. At the centre the cell's root
//! lies within `delta` of `P(0)`, so it is that zero; along the real panel
//! both move continuously and the zero is the only root within `delta` of
//! `P`, so they stay the same root: the zero is the piece's analytic
//! continuation.

use super::*;

/// A section piece's Taylor model about one parameter, certified on the
/// real panel round it.
#[derive(Clone, Debug)]
pub struct SectionModel {
    solved: usize,
    free: [Ball; 2],
    coefficients: Vec<Ball>,
    /// Every coefficient of `G(X(s), P(s))`.
    residual: Vec<Ball>,
    /// Every coefficient of `D_j(X(s), P(s))`, `D_j = (d/dy)^j G_y / j!`.
    transverse: Vec<Vec<Ball>>,
    /// The rational the transverse derivative is compared with.
    pivot: Rational,
    real_rest: Rational,
    bits: u32,
}

/// The cut's terms as powers of the free and solved coordinates.
type Terms = Vec<(usize, usize, Ball)>;

fn terms(poly: &RealPoly, free: usize, bits: u32, dec: &Decider) -> Result<Terms, Refusal> {
    let mut found = Vec::new();
    for (monomial, coefficient) in poly.terms() {
        dec.check_deadline()?;
        let exponents = monomial.exponents();
        found.push((
            exponents[free] as usize,
            exponents[1 - free] as usize,
            dec.enclose_at(&coefficient, bits)?,
        ));
    }
    Ok(found)
}

/// The full product of two coefficient lists.
fn product(a: &[Ball], b: &[Ball], zero: &Ball, dec: &Decider) -> Result<Vec<Ball>, Refusal> {
    if a.is_empty() || b.is_empty() {
        return Ok(Vec::new());
    }
    let mut out = vec![zero.clone(); a.len() + b.len() - 1];
    for (i, a) in a.iter().enumerate() {
        if a.is_exact_zero() {
            continue;
        }
        for (j, b) in b.iter().enumerate() {
            if !b.is_exact_zero() {
                dec.check_deadline()?;
                out[i + j] = &out[i + j] + &(a * b);
            }
        }
    }
    Ok(out)
}

/// Powers `0..=degree` of a coefficient list, in full.
fn powers(
    base: &[Ball],
    degree: usize,
    bits: u32,
    dec: &Decider,
) -> Result<Vec<Vec<Ball>>, Refusal> {
    let zero = Ball::from_rational(&Rational::zero(), bits);
    let mut found = vec![vec![Ball::from_rational(&Rational::one(), bits)]];
    for _ in 0..degree {
        let next = product(found.last().unwrap(), base, &zero, dec)?;
        found.push(next);
    }
    Ok(found)
}

/// Every coefficient of `sum c X^i Y^j` for the affine `X` and polynomial `Y`.
fn compose(
    terms: &Terms,
    x: &[Ball; 2],
    y: &[Ball],
    bits: u32,
    dec: &Decider,
) -> Result<Vec<Ball>, Refusal> {
    let zero = Ball::from_rational(&Rational::zero(), bits);
    let dx = terms.iter().map(|t| t.0).max().unwrap_or(0);
    let dy = terms.iter().map(|t| t.1).max().unwrap_or(0);
    let xs = powers(x, dx, bits, dec)?;
    let ys = powers(y, dy, bits, dec)?;
    let mut out = vec![zero.clone(); dx + dy * (y.len() - 1) + 1];
    for (i, j, c) in terms {
        for (k, value) in product(&xs[*i], &ys[*j], &zero, dec)?.iter().enumerate() {
            dec.check_deadline()?;
            out[k] = &out[k] + &(c * value);
        }
    }
    Ok(out)
}

/// Upper bound of `sum |a_k| r^k` over `k >= from`.
fn norm(
    coefficients: &[Ball],
    radius: &Rational,
    from: usize,
    bits: u32,
    dec: &Decider,
) -> Result<Rational, Refusal> {
    let radius = Ball::from_rational(radius, bits);
    let mut power = Ball::from_rational(&Rational::one(), bits);
    let mut sum = Ball::from_rational(&Rational::zero(), bits);
    for (k, coefficient) in coefficients.iter().enumerate() {
        if k > 0 {
            dec.check_deadline()?;
            power = &power * &radius;
        }
        if k < from || coefficient.is_exact_zero() {
            continue;
        }
        dec.check_deadline()?;
        let size = coefficient.lo().abs().max(coefficient.hi().abs());
        sum = &sum + &(&Ball::from_rational(&size, bits) * &power);
    }
    Ok(sum.hi())
}

/// Taylor coefficients of the root `Y` of `sum c X^i Y^j` through `order`,
/// from `Y(0) = y` and the transverse derivative `slope` there. Each power
/// of `Y` keeps its coefficients; the one not yet known enters each power's
/// newest coefficient linearly, through `j y^(j-1)`, so it is solved after
/// the rest of the residual is summed.
fn jets(
    terms: &Terms,
    x: &[Ball; 2],
    y: &Ball,
    slope: &Ball,
    order: usize,
    bits: u32,
    dec: &Decider,
) -> Result<Option<Vec<Ball>>, Refusal> {
    let zero = Ball::from_rational(&Rational::zero(), bits);
    let dx = terms.iter().map(|t| t.0).max().unwrap_or(0);
    let dy = terms.iter().map(|t| t.1).max().unwrap_or(0);
    let xs = powers(x, dx, bits, dec)?;
    let mut root = vec![zero.clone(); order + 1];
    root[0] = y.clone();
    let mut ys: Vec<Vec<Ball>> = Vec::with_capacity(dy + 1);
    let mut rates = Vec::with_capacity(dy + 1);
    let mut power = Ball::from_rational(&Rational::one(), bits);
    for j in 0..=dy {
        let mut coefficients = vec![zero.clone(); order + 1];
        coefficients[0] = power.clone();
        ys.push(coefficients);
        rates.push(if j == 0 {
            zero.clone()
        } else {
            // j y^(j-1), from the previous power.
            &Ball::from_rational(&Rational::from_i64(j as i64), bits) * &ys[j - 1][0]
        });
        power = &power * y;
    }
    for n in 1..=order {
        for j in 1..=dy {
            let mut sum = zero.clone();
            for k in 1..=n {
                if !ys[j - 1][k].is_exact_zero() && !root[n - k].is_exact_zero() {
                    dec.check_deadline()?;
                    sum = &sum + &(&ys[j - 1][k] * &root[n - k]);
                }
            }
            ys[j][n] = sum;
        }
        let mut residual = zero.clone();
        for (i, j, c) in terms {
            let mut sum = zero.clone();
            for a in 0..=(*i).min(n) {
                if !xs[*i][a].is_exact_zero() && !ys[*j][n - a].is_exact_zero() {
                    dec.check_deadline()?;
                    sum = &sum + &(&xs[*i][a] * &ys[*j][n - a]);
                }
            }
            dec.check_deadline()?;
            residual = &residual + &(c * &sum);
        }
        let Some(value) = (-&residual).checked_div(slope) else {
            return Ok(None);
        };
        root[n] = value;
        for j in 1..=dy {
            dec.check_deadline()?;
            ys[j][n] = &ys[j][n] + &(&rates[j] * &root[n]);
        }
    }
    Ok(Some(root))
}

impl SectionTracePiece {
    /// The chart axis the cut solves for; the other is affine in the
    /// piece's parameter.
    pub fn solved_axis(&self) -> usize {
        self.cell().solved
    }

    /// The cut in the chart's knot parameters.
    pub fn equation(&self) -> &RealPoly {
        &self.equation
    }

    /// The cut's derivative in the solved coordinate.
    pub fn transverse(&self) -> &RealPoly {
        &self.transverse
    }

    /// The cut's derivative in the free coordinate.
    pub fn along(&self) -> &RealPoly {
        &self.along
    }

    /// Homogeneous coordinates of the piece's patch span, in the chart's knot
    /// parameters: x, y, z and the weight.
    pub fn coordinates(&self) -> &[RealPoly; 4] {
        &self.branch.span(self.cell()).coordinates
    }

    /// The Taylor model of order `order` about `centre` for the panel of
    /// half-width `half` round it, inside `[0, 1]`. `None` where the model
    /// cannot be certified on that panel; a shorter one may be.
    pub fn model(
        &self,
        centre: &Rational,
        half: &Rational,
        order: usize,
        bits: u32,
        dec: &Decider,
    ) -> Result<Option<SectionModel>, Refusal> {
        if half.sign() != Sign::Positive
            || order == 0
            || centre - half < Rational::zero()
            || centre + half > Rational::one()
        {
            return Err(failure("section model panel is outside [0, 1]"));
        }
        let cell = self.cell();
        let solved = cell.solved;
        let free = 1 - solved;
        let mut at = match self.parameters(&Ball::from_rational(centre, bits), true, dec) {
            Ok(at) => at,
            Err(refusal) if refusal.code == SECTION_REFUSAL => {
                return Ok(None);
            }
            Err(refusal) => return Err(refusal),
        };
        // The contraction can stop short of the precision; interval Newton
        // steps from it narrow the root at the centre to the working
        // precision, and every coefficient and node rests on it.
        for _ in 0..12 {
            dec.check_deadline()?;
            let root = at[solved].clone();
            let middle = Ball::from_rational(&root.mid(), bits);
            let mut point = at.clone();
            point[solved] = middle.clone();
            let value = self.equation.eval_ball(&point, dec)?;
            let slope = self.transverse.eval_ball(&at, dec)?;
            let Some(step) = value.checked_div(&slope) else {
                break;
            };
            let image = &middle - &step;
            let low = root.lo().max(image.lo());
            let high = root.hi().min(image.hi());
            if low > high {
                return Ok(None);
            }
            let narrowed = Ball::from_rational(&low, bits).hull(&Ball::from_rational(&high, bits));
            let progress = narrowed.rad().mul_pow2(1) < root.rad();
            at[solved] = narrowed;
            if !progress {
                break;
            }
        }
        let rate = dec.enclose_at(&(&self.ends[1][free] - &self.ends[0][free]), bits)?;
        let x = [at[free].clone(), rate];
        let slope = self.transverse.eval_ball(&at, dec)?;
        if slope.contains_zero() {
            return Ok(None);
        }
        let equation = terms(&self.equation, free, bits, dec)?;
        let Some(coefficients) = jets(&equation, &x, &at[solved], &slope, order, bits, dec)? else {
            return Ok(None);
        };
        let residual = compose(&equation, &x, &coefficients, bits, dec)?;
        let mut transverse = Vec::new();
        let mut derivative = self.transverse.clone();
        let mut factorial = Rational::one();
        for j in 1.. {
            let scaled =
                derivative.scale(&Real::from_rational(Rational::one() / factorial.clone()));
            let found = terms(&scaled, free, bits, dec)?;
            if found.iter().all(|(_, _, c)| c.is_exact_zero()) {
                break;
            }
            transverse.push(compose(&found, &x, &coefficients, bits, dec)?);
            derivative = derivative.partial(solved);
            factorial = &factorial * &Rational::from_i64(j);
        }
        let pivot = transverse[0][0].mid();
        let mut model = SectionModel {
            solved,
            free: x,
            coefficients,
            residual,
            transverse,
            pivot,
            real_rest: Rational::zero(),
            bits,
        };
        let Some(rest) = model.rest(half, dec)? else {
            return Ok(None);
        };
        // The centre's own enclosure of the cell root lies within `rest` of
        // the polynomial's middle, so there the model's root is the cell's.
        // Both roots move continuously along the real panel and the model's
        // is the only root within `rest` of the polynomial, so where they
        // agree they keep agreeing: they agree on the whole panel.
        if model.coefficients[0].rad() >= rest {
            return Ok(None);
        }
        model.real_rest = rest;
        Ok(Some(model))
    }
}

impl SectionModel {
    /// The chart axis the cut solves for; the other is affine.
    pub fn solved_axis(&self) -> usize {
        self.solved
    }

    /// The free coordinate at the centre and its constant rate.
    pub fn free(&self) -> &[Ball; 2] {
        &self.free
    }

    /// The solved coordinate's Taylor coefficients at the centre.
    pub fn coefficients(&self) -> &[Ball] {
        &self.coefficients
    }

    /// How far the cell root can lie from the polynomial on the real panel.
    pub fn real_rest(&self) -> &Rational {
        &self.real_rest
    }

    /// How far the root's analytic continuation can lie from the polynomial
    /// anywhere on the complex disk `|s| <= radius`, or `None` where Rouché's
    /// bound does not close on that disk.
    pub fn rest(&self, radius: &Rational, dec: &Decider) -> Result<Option<Rational>, Refusal> {
        let bits = self.bits;
        let size = self.pivot.abs();
        if size.is_zero() {
            return Ok(None);
        }
        let error = norm(&self.residual, radius, 0, bits, dec)?;
        let delta = if error.is_zero() {
            Rational::one().mul_pow2(-i64::from(bits))
        } else {
            Ball::from_rational(&(&error.mul_pow2(1) / &size), bits).hi()
        };
        let centre = &self.transverse[0][0] - &Ball::from_rational(&self.pivot, bits);
        let mut shifted = self.transverse[0].clone();
        shifted[0] = centre;
        let mut variation = norm(&shifted, radius, 0, bits, dec)?;
        let mut power = Rational::one();
        for terms in &self.transverse[1..] {
            dec.check_deadline()?;
            power = &power * &delta;
            variation = &variation + &(&norm(terms, radius, 0, bits, dec)? * &power);
        }
        Ok((variation.mul_pow2(1) < size).then_some(delta))
    }
}
