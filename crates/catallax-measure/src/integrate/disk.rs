//! Bounds on a program's modulus over a complex disk.
//!
//! A Gauss rule's error on a panel follows from a bound on the integrand
//! over a Bernstein ellipse round the panel: with `n` points on `[-1, 1]`,
//! `|E| <= (64/15) M rho^(-2n) / (rho^2 - 1)` where `M` bounds the
//! integrand's modulus inside the ellipse `E_rho` (Trefethen, "Is Gauss
//! quadrature better than Clenshaw-Curtis?", SIAM Review 50 (2008),
//! Theorem 4.5). No derivative is bounded over a range, so nothing wraps.
//!
//! The ellipse lies inside the disk of radius `(rho + 1/rho) / 2` round the
//! panel's middle. Over that disk each value is a short polynomial in the
//! complex offset `s`, with real ball coefficients, plus a bound on the
//! modulus of the rest. Sums and products carry the rest through the
//! polynomials' sizes `sum |c_k| r^k`. A quotient or a square root first
//! proves its operand away from zero, or inside the right half-plane, on the
//! whole disk, so each value is analytic there; its truncated series then
//! leaves a residual whose size bounds the rest.

use super::{Ball, Checked, Node, Program, Rational, Stop, Work};

/// Degree of the polynomial part of each value.
pub(crate) const DEGREE: usize = 2;
const FULL: usize = 2 * DEGREE + 1;

/// A function on the disk: `sum coefficients[k] s^k` plus a part whose
/// modulus is at most `rest` anywhere on it.
#[derive(Clone, Debug)]
pub(crate) struct Model {
    pub(crate) coefficients: [Ball; DEGREE + 1],
    pub(crate) rest: Rational,
}

/// The disk `|s| <= radius`.
#[derive(Clone)]
pub(crate) struct Disk {
    powers: [Ball; FULL],
    zero: Ball,
}

impl Disk {
    pub(crate) fn new(radius: &Rational, work: &mut Work) -> Checked<Self> {
        let r = work.rational(radius)?;
        let mut powers: [Ball; FULL] = std::array::from_fn(|_| r.clone());
        powers[0] = work.rational(&Rational::one())?;
        for k in 2..FULL {
            powers[k] = work.mul(&powers[k - 1], &r)?;
        }
        Ok(Self {
            powers,
            zero: work.rational(&Rational::zero())?,
        })
    }

    pub(crate) fn constant(&self, value: Ball) -> Model {
        let mut coefficients: [Ball; DEGREE + 1] = std::array::from_fn(|_| self.zero.clone());
        coefficients[0] = value;
        Model {
            coefficients,
            rest: Rational::zero(),
        }
    }

    /// `value + rate s`.
    pub(crate) fn affine(&self, value: Ball, rate: Ball) -> Model {
        let mut model = self.constant(value);
        model.coefficients[1] = rate;
        model
    }

    /// A polynomial in `s` of any degree, with an added bound `rest`: the
    /// terms past [`DEGREE`] join the rest.
    pub(crate) fn truncate(
        &self,
        coefficients: &[Ball],
        rest: &Rational,
        work: &mut Work,
    ) -> Checked<Model> {
        let mut model = self.constant(self.zero.clone());
        for (k, c) in coefficients.iter().take(DEGREE + 1).enumerate() {
            model.coefficients[k] = c.clone();
        }
        let mut tail = rest.clone();
        if coefficients.len() > DEGREE + 1 {
            let radius = &self.powers[1];
            let mut power = self.powers[DEGREE].clone();
            let mut sum = self.zero.clone();
            for c in &coefficients[DEGREE + 1..] {
                power = work.mul(&power, radius)?;
                if c.is_exact_zero() {
                    continue;
                }
                let size = magnitude(c, work)?;
                let term = work.mul(&size, &power)?;
                sum = work.add(&sum, &term)?;
            }
            tail = up(&(&tail + &sum.hi()), work)?;
        }
        model.rest = tail;
        Ok(model)
    }

    /// Upper bound of `sum |c_k| r^k` over `k >= from`.
    fn norm(&self, coefficients: &[Ball], from: usize, work: &mut Work) -> Checked<Rational> {
        let mut sum = self.zero.clone();
        for (k, c) in coefficients.iter().enumerate().skip(from) {
            if c.is_exact_zero() {
                continue;
            }
            let size = magnitude(c, work)?;
            let term = work.mul(&size, &self.powers[k])?;
            sum = work.add(&sum, &term)?;
        }
        Ok(sum.hi())
    }

    /// Upper bound of the modulus anywhere on the disk.
    pub(crate) fn bound(&self, value: &Model, work: &mut Work) -> Checked<Rational> {
        let size = self.norm(&value.coefficients, 0, work)?;
        up(&(&size + &value.rest), work)
    }

    pub(crate) fn add(&self, a: &Model, b: &Model, work: &mut Work) -> Checked<Model> {
        let mut coefficients = a.coefficients.clone();
        for (c, d) in coefficients.iter_mut().zip(&b.coefficients) {
            *c = work.add(c, d)?;
        }
        Ok(Model {
            coefficients,
            rest: up(&(&a.rest + &b.rest), work)?,
        })
    }

    pub(crate) fn neg(&self, a: &Model, work: &mut Work) -> Checked<Model> {
        let mut coefficients = a.coefficients.clone();
        for c in &mut coefficients {
            if !c.is_exact_zero() {
                *c = work.sub(&self.zero, c)?;
            }
        }
        Ok(Model {
            coefficients,
            rest: a.rest.clone(),
        })
    }

    /// The full product of two polynomial parts.
    fn product(&self, a: &[Ball], b: &[Ball], work: &mut Work) -> Checked<[Ball; FULL]> {
        let mut full: [Ball; FULL] = std::array::from_fn(|_| self.zero.clone());
        for (i, x) in a.iter().enumerate() {
            if x.is_exact_zero() {
                continue;
            }
            for (j, y) in b.iter().enumerate() {
                if y.is_exact_zero() {
                    continue;
                }
                let term = work.mul(x, y)?;
                full[i + j] = work.add(&full[i + j], &term)?;
            }
        }
        Ok(full)
    }

    pub(crate) fn mul(&self, a: &Model, b: &Model, work: &mut Work) -> Checked<Model> {
        let full = self.product(&a.coefficients, &b.coefficients, work)?;
        let mut rest = self.norm(&full, DEGREE + 1, work)?;
        if !b.rest.is_zero() {
            let size = self.norm(&a.coefficients, 0, work)?;
            rest = &rest + &(&size * &b.rest);
        }
        if !a.rest.is_zero() {
            let size = self.norm(&b.coefficients, 0, work)?;
            rest = &rest + &(&size * &a.rest);
        }
        if !a.rest.is_zero() && !b.rest.is_zero() {
            rest = &rest + &(&a.rest * &b.rest);
        }
        Ok(Model {
            coefficients: std::array::from_fn(|k| full[k].clone()),
            rest: up(&rest, work)?,
        })
    }

    /// The quotient, analytic where the divisor is proved away from zero on
    /// the whole disk: `a/b - q = (a - b q) / b`.
    pub(crate) fn div(&self, a: &Model, b: &Model, work: &mut Work) -> Checked<Model> {
        let lead = &b.coefficients[0];
        if lead.contains_zero() {
            return Err(Stop::Split);
        }
        let spread = &self.norm(&b.coefficients, 1, work)? + &b.rest;
        let low = &lead.lo().abs().min(lead.hi().abs()) - &spread;
        if low.sign() != catallax_numbers::Sign::Positive {
            return Err(Stop::Split);
        }
        let one = work.rational(&Rational::one())?;
        let inverse = work.div(&one, lead)?;
        let mut quotient: [Ball; DEGREE + 1] = std::array::from_fn(|_| self.zero.clone());
        for k in 0..=DEGREE {
            let mut numerator = a.coefficients[k].clone();
            for j in 1..=k {
                if !b.coefficients[j].is_exact_zero() && !quotient[k - j].is_exact_zero() {
                    let term = work.mul(&b.coefficients[j], &quotient[k - j])?;
                    numerator = work.sub(&numerator, &term)?;
                }
            }
            quotient[k] = work.mul(&numerator, &inverse)?;
        }
        let product = self.product(&b.coefficients, &quotient, work)?;
        let mut residual = product;
        for (k, value) in residual.iter_mut().enumerate() {
            *value = if k <= DEGREE {
                work.sub(&a.coefficients[k], value)?
            } else {
                work.sub(&self.zero, value)?
            };
        }
        let mut numerator = &self.norm(&residual, 0, work)? + &a.rest;
        if !b.rest.is_zero() {
            numerator = &numerator + &(&self.norm(&quotient, 0, work)? * &b.rest);
        }
        Ok(Model {
            coefficients: quotient,
            rest: quotient_bound(&numerator, &low, work)?,
        })
    }

    /// The principal square root, analytic where the operand is proved inside
    /// the right half-plane on the whole disk: `sqrt a - q = (a - q^2) /
    /// (sqrt a + q)`, and the real part of `sqrt w` is at least
    /// `sqrt(Re w)`.
    pub(crate) fn sqrt(&self, a: &Model, work: &mut Work) -> Checked<Model> {
        let lead = &a.coefficients[0];
        let spread = &self.norm(&a.coefficients, 1, work)? + &a.rest;
        let low = &lead.lo() - &spread;
        if low.sign() != catallax_numbers::Sign::Positive {
            return Err(Stop::Split);
        }
        let mut root: [Ball; DEGREE + 1] = std::array::from_fn(|_| self.zero.clone());
        root[0] = work.sqrt(lead)?;
        if root[0].contains_zero() {
            return Err(Stop::Split);
        }
        let two = work.rational(&Rational::from_i64(2))?;
        let twice = work.mul(&two, &root[0])?;
        let one = work.rational(&Rational::one())?;
        let inverse = work.div(&one, &twice)?;
        for k in 1..=DEGREE {
            let mut numerator = a.coefficients[k].clone();
            for j in 1..k {
                if !root[j].is_exact_zero() && !root[k - j].is_exact_zero() {
                    let term = work.mul(&root[j], &root[k - j])?;
                    numerator = work.sub(&numerator, &term)?;
                }
            }
            root[k] = work.mul(&numerator, &inverse)?;
        }
        let square = self.product(&root, &root, work)?;
        let mut residual = square;
        for (k, value) in residual.iter_mut().enumerate() {
            *value = if k <= DEGREE {
                work.sub(&a.coefficients[k], value)?
            } else {
                work.sub(&self.zero, value)?
            };
        }
        let numerator = &self.norm(&residual, 0, work)? + &a.rest;
        let floor = work.rational(&low)?;
        let floor = work.sqrt(&floor)?.lo();
        let lowest = &root[0].lo() - &self.norm(&root, 1, work)?;
        let denominator = &floor + &lowest;
        if denominator.sign() != catallax_numbers::Sign::Positive {
            return Err(Stop::Split);
        }
        Ok(Model {
            coefficients: root,
            rest: quotient_bound(&numerator, &denominator, work)?,
        })
    }
}

/// The ball's largest modulus, as a ball.
fn magnitude(value: &Ball, work: &mut Work) -> Checked<Ball> {
    work.rational(&value.lo().abs().max(value.hi().abs()))
}

/// A bound rounded up to the working precision, so bounds stay short.
fn up(value: &Rational, work: &mut Work) -> Checked<Rational> {
    if value.is_zero() {
        return Ok(Rational::zero());
    }
    Ok(work.rational(value)?.hi())
}

/// An upper bound of `numerator / denominator` for a positive denominator.
fn quotient_bound(
    numerator: &Rational,
    denominator: &Rational,
    work: &mut Work,
) -> Checked<Rational> {
    if numerator.is_zero() {
        return Ok(Rational::zero());
    }
    let n = work.rational(numerator)?;
    let d = work.rational(denominator)?;
    if d.lo().sign() != catallax_numbers::Sign::Positive {
        return Err(Stop::Split);
    }
    Ok(work.div(&n, &d)?.hi())
}

impl Program {
    /// Upper bounds of each output's modulus over the disk, for inputs given
    /// as models on it. A division or root that the models cannot keep
    /// analytic on the whole disk asks for a smaller one.
    pub(crate) fn disk_bounds(
        &self,
        inputs: &[Model],
        disk: &Disk,
        work: &mut Work,
    ) -> Checked<Vec<Rational>> {
        let mut values: Vec<Model> = Vec::with_capacity(self.nodes.len());
        for node in self.nodes.iter() {
            work.dec.check_deadline()?;
            let value = match node {
                Node::Constant(r) => disk.constant(work.rational(r)?),
                Node::Exact(index) => disk.constant(self.enclosure(*index, work)?),
                Node::Input(i) => inputs[*i].clone(),
                Node::Add(a, b) => disk.add(&values[*a], &values[*b], work)?,
                Node::Mul(a, b) => disk.mul(&values[*a], &values[*b], work)?,
                Node::Div(a, b) | Node::GaugeDiv(a, b) => {
                    disk.div(&values[*a], &values[*b], work)?
                }
                Node::Neg(a) => disk.neg(&values[*a], work)?,
                Node::Sqrt(a) => disk.sqrt(&values[*a], work)?,
                Node::Angle(..) => return Err(Stop::Split),
            };
            values.push(value);
        }
        self.outputs
            .iter()
            .map(|output| disk.bound(&values[*output], work))
            .collect()
    }
}

#[cfg(test)]
mod tests;
