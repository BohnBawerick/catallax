//! Exact roots of a polynomial between zero and one.
//!
//! Descartes' rule of signs on Bernstein coefficients bounds the roots in an
//! open interval: no sign change means none and one means exactly one. Halving
//! ends for a square-free polynomial (Collins and Akritas, "Polynomial real root
//! isolation using Descartes' rule of signs", 1976).

use crate::{
    Decider, GEOMETRIC_GAP_UNPROVEN, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign,
    UPoly, ZeroProof,
};

/// One simple root: the only one of `polynomial` in the open interval, or the
/// interval's single point.
#[derive(Clone, Debug)]
pub struct UnitRoot {
    polynomial: UPoly,
    interval: [Rational; 2],
}

/// Bernstein coefficients over an interval, in the polynomial's own degree.
fn bernstein(polynomial: &UPoly, [lo, hi]: &[Rational; 2]) -> Vec<Rational> {
    let local = polynomial.compose(&UPoly::new(vec![lo.clone(), hi - lo]));
    let mut row = local.coefficients().to_vec();
    let degree = row.len().saturating_sub(1);
    // Scale to the Bernstein differences at zero, then sum them back up.
    let mut binomial = Rational::one();
    for (i, value) in row.iter_mut().enumerate() {
        *value = &*value / &binomial;
        binomial =
            binomial * Rational::from_ratio((degree - i) as i64, i as i64 + 1).expect("positive");
    }
    for order in (0..degree).rev() {
        for i in order..degree {
            row[i + 1] = &row[i + 1] + &row[i];
        }
    }
    row
}

fn signs(row: &[Rational]) -> impl Iterator<Item = Sign> {
    row.iter().map(Rational::sign).filter(|s| *s != Sign::Zero)
}

fn changes(row: &[Rational]) -> usize {
    let signs: Vec<_> = signs(row).collect();
    signs.windows(2).filter(|pair| pair[0] != pair[1]).count()
}

fn middle([lo, hi]: &[Rational; 2]) -> Rational {
    (lo + hi) / Rational::from_i64(2)
}

impl UPoly {
    /// The distinct roots of a nonzero polynomial strictly between zero and one.
    pub fn roots_inside_unit(&self, dec: &Decider) -> Result<Vec<UnitRoot>, Refusal> {
        let unit = [Rational::zero(), Rational::one()];
        let mut roots = Vec::new();
        if changes(&bernstein(self, &unit)) == 0 {
            return Ok(roots);
        }
        let repeated = self.gcd(&self.derivative());
        let simple = self
            .div_rem(&repeated)
            .expect("the divisor of a nonzero polynomial is not zero")
            .0;
        let mut pending = vec![unit];
        while let Some(interval) = pending.pop() {
            dec.check_deadline()?;
            match changes(&bernstein(&simple, &interval)) {
                0 => {}
                1 => roots.push(UnitRoot {
                    polynomial: simple.clone(),
                    interval,
                }),
                _ => {
                    let mid = middle(&interval);
                    if simple.eval(&mid).is_zero() {
                        roots.push(UnitRoot {
                            polynomial: simple.clone(),
                            interval: [mid.clone(), mid.clone()],
                        });
                    }
                    let [lo, hi] = interval;
                    pending.extend([[lo, mid.clone()], [mid, hi]]);
                }
            }
        }
        Ok(roots)
    }
}

/// A point at a root is told apart from others by its hardware box, and that
/// box is no narrower than the root's own bracket. Halving a rational bracket
/// to a double's precision is plain arithmetic.
fn narrow() -> Rational {
    Rational::one().mul_pow2(-60)
}

impl RealPoly {
    /// [`Self::real_roots`] with every root of a rational polynomial in a
    /// bracket as narrow as a double's own.
    pub fn narrow_roots(&self, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
        let Some(polynomial) = self.as_rational().and_then(|p| p.to_upoly(0)) else {
            return self.real_roots(dec);
        };
        match dec.real_roots(&polynomial) {
            Outcome::Proven(roots) => roots
                .into_iter()
                .map(|root| dec.narrowed(&root.value, &narrow()).map(Real::from))
                .collect(),
            Outcome::ProvenCoincident(_) => Err(Refusal::new(
                "numbers.root-isolation",
                "root isolation answered a coincidence instead of a root list",
            )),
            Outcome::NotExact(undecided) => Err(Refusal::from(undecided)),
            Outcome::Refused(refusal) => Err(refusal),
        }
    }

    /// Every root of a nonzero univariate polynomial in the closed unit
    /// interval, in increasing order. Rational coefficients whose Bernstein
    /// form keeps one sign settle it without isolating a root.
    pub fn unit_roots(&self, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
        if let Some(polynomial) = self.as_rational().and_then(|p| p.to_upoly(0)) {
            let row = bernstein(&polynomial, &[Rational::zero(), Rational::one()]);
            if signs(&row).next().is_some() && changes(&row) == 0 {
                let mut ends = Vec::new();
                if row[0].is_zero() {
                    ends.push(Real::zero());
                }
                if row[row.len() - 1].is_zero() {
                    ends.push(Real::one());
                }
                return Ok(ends);
            }
        }
        let mut inside = Vec::new();
        for root in self.narrow_roots(dec)? {
            if side(&root, dec)? != Sign::Negative
                && side(&(&Real::one() - &root), dec)? != Sign::Negative
            {
                inside.push(root);
            }
        }
        Ok(inside)
    }
}

fn side(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => {
            Ok(Sign::Zero)
        }
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            GEOMETRIC_GAP_UNPROVEN,
            "a root at an end of its interval needs an exact incidence decision",
        )),
        Outcome::NotExact(undecided) => Err(Refusal::from(undecided)),
        Outcome::Refused(refusal) => Err(refusal),
    }
}

impl UnitRoot {
    /// The exact sign of another polynomial at this root.
    pub fn sign_of(&mut self, other: &UPoly, dec: &Decider) -> Result<Sign, Refusal> {
        let mut common_checked = false;
        loop {
            dec.check_deadline()?;
            if self.interval[0] == self.interval[1] {
                return Ok(other.eval(&self.interval[0]).sign());
            }
            let row = bernstein(other, &self.interval);
            if changes(&row) == 0 {
                return Ok(signs(&row).next().unwrap_or(Sign::Zero));
            }
            if !common_checked {
                // A common factor vanishes here exactly when it has this root,
                // its only possible one in the interval.
                let common = self.polynomial.gcd(other);
                if changes(&bernstein(&common, &self.interval)) == 1 {
                    return Ok(Sign::Zero);
                }
                common_checked = true;
            }
            let start = signs(&bernstein(&self.polynomial, &self.interval))
                .next()
                .expect("a polynomial with a simple root is not zero");
            let mid = middle(&self.interval);
            let sign = self.polynomial.eval(&mid).sign();
            if sign == Sign::Zero {
                self.interval = [mid.clone(), mid];
            } else {
                self.interval[usize::from(sign != start)] = mid;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn roots_and_signs_match_known_factors() {
        let q = |a, b| Rational::from_ratio(a, b).unwrap();
        let dec = Decider::default();
        // A double root at 1/3, simple ones at 1/2 and 5/7, and none counted
        // at the ends or outside. x^2 - 1/2 adds an irrational one.
        let rational = UPoly::from_roots(&[
            q(0, 1),
            q(1, 3),
            q(1, 3),
            q(1, 2),
            q(5, 7),
            q(1, 1),
            q(4, 1),
        ]);
        let half_square = UPoly::new(vec![q(-1, 2), q(0, 1), q(1, 1)]);
        let mut found = (&rational * &half_square).roots_inside_unit(&dec).unwrap();
        assert_eq!(found.len(), 4);
        for value in [q(1, 3), q(1, 2), q(5, 7)] {
            let line = UPoly::from_roots(&[value]);
            let zeros = found
                .iter_mut()
                .filter_map(|root| (root.sign_of(&line, &dec).unwrap() == Sign::Zero).then_some(()))
                .count();
            assert_eq!(zeros, 1);
        }
        let irrational: Vec<_> = found
            .iter_mut()
            .filter_map(|root| {
                (root.sign_of(&half_square, &dec).unwrap() == Sign::Zero).then(|| {
                    root.sign_of(&UPoly::from_roots(&[q(707, 1000)]), &dec)
                        .unwrap()
                })
            })
            .collect();
        assert_eq!(irrational, [Sign::Positive]);
    }

    #[test]
    fn narrow_roots_refuse_at_every_allowance_that_is_too_small() {
        // x^3 - 2, whose one real root is irrational.
        let x = RealPoly::var(1, 0);
        let cubic = &(&(&x * &x) * &x) - &RealPoly::constant(1, Real::from_i64(2));
        let run = |allowance| {
            crate::with_operation_budget(allowance, || cubic.narrow_roots(&mut Decider::default()))
        };
        let (roots, work) = run(1_000_000);
        let [root] = &roots.unwrap()[..] else {
            panic!("one real root");
        };
        let at = root.approx();
        assert!(at.lo() <= 2_f64.cbrt() && at.hi() >= 2_f64.cbrt());
        assert!(at.hi() - at.lo() < 1e-15);
        for allowance in 0..work.used {
            assert!(run(allowance).0.is_err(), "{allowance}");
        }
    }
}
