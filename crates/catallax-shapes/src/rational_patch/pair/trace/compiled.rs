//! Trace polynomials prepared for many ball evaluations at one precision.

use catallax_numbers::{Ball, Interval, Rational, RealPoly};

/// Rational polynomials in the five trace variables, kept as exponent rows
/// with coefficient balls, and evaluated from one table of variable powers
/// per point that every polynomial shares.
#[derive(Debug)]
pub(super) struct Compiled {
    bits: u32,
    degrees: [u32; 5],
    polynomials: Vec<Vec<([u32; 5], Ball)>>,
}

impl Compiled {
    /// `None` when a polynomial has an algebraic coefficient.
    pub(super) fn new(polynomials: &[&RealPoly], bits: u32) -> Option<Self> {
        let mut degrees = [0; 5];
        let mut rows = Vec::with_capacity(polynomials.len());
        for polynomial in polynomials {
            let rational = polynomial.rational()?;
            let mut row = Vec::new();
            for (monomial, coefficient) in rational.terms() {
                let mut exponents = [0; 5];
                for (axis, &value) in monomial.exponents().iter().enumerate() {
                    exponents[axis] = value;
                    degrees[axis] = degrees[axis].max(value);
                }
                row.push((exponents, Ball::from_rational(&coefficient, bits)));
            }
            rows.push(row);
        }
        Some(Self {
            bits,
            degrees,
            polynomials: rows,
        })
    }

    /// The powers of each variable up to its degree.
    pub(super) fn powers(&self, x: &[Ball; 5]) -> [Vec<Ball>; 5] {
        std::array::from_fn(|axis| {
            (0..=self.degrees[axis])
                .map(|power| match power {
                    0 => Ball::from_rational(&Rational::one(), self.bits),
                    1 => x[axis].clone(),
                    _ => x[axis].pow_u32(power),
                })
                .collect()
        })
    }

    /// The polynomial at `index`, enclosed at the point whose powers are
    /// given.
    pub(super) fn eval(&self, index: usize, powers: &[Vec<Ball>; 5]) -> Ball {
        let mut sum = Ball::from_rational(&Rational::zero(), self.bits);
        for (exponents, coefficient) in &self.polynomials[index] {
            let mut term = coefficient.clone();
            for (axis, &power) in exponents.iter().enumerate() {
                if power != 0 {
                    term = &term * &powers[axis][power as usize];
                }
            }
            sum = &sum + &term;
        }
        sum
    }
}

/// The same rational polynomials with outward-rounded double coefficients,
/// for box searches that need enclosures, not digits. Every evaluation
/// encloses the exact value over its boxes.
#[derive(Debug)]
pub(super) struct Intervals {
    degrees: [u32; 5],
    polynomials: Vec<Vec<([u32; 5], Interval)>>,
}

impl Intervals {
    /// `None` when a polynomial has an algebraic coefficient.
    pub(super) fn new(polynomials: &[&RealPoly]) -> Option<Self> {
        let mut degrees = [0; 5];
        let mut rows = Vec::with_capacity(polynomials.len());
        for polynomial in polynomials {
            let rational = polynomial.rational()?;
            let mut row = Vec::new();
            for (monomial, coefficient) in rational.terms() {
                let mut exponents = [0; 5];
                for (axis, &value) in monomial.exponents().iter().enumerate() {
                    exponents[axis] = value;
                    degrees[axis] = degrees[axis].max(value);
                }
                row.push((exponents, Interval::from_rational(&coefficient)));
            }
            rows.push(row);
        }
        Some(Self {
            degrees,
            polynomials: rows,
        })
    }

    /// The powers of each variable up to its degree; even powers square a
    /// half power, so they never dip below zero.
    pub(super) fn powers(&self, x: &[Interval; 5]) -> [Vec<Interval>; 5] {
        std::array::from_fn(|axis| {
            let degree = self.degrees[axis] as usize;
            let mut powers = Vec::with_capacity(degree + 1);
            powers.push(Interval::point(1.0).expect("finite"));
            for power in 1..=degree {
                let next = match power {
                    1 => x[axis],
                    _ if power % 2 == 0 => powers[power / 2].square(),
                    _ => powers[power - 1] * x[axis],
                };
                powers.push(next);
            }
            powers
        })
    }

    /// The polynomial at `index`, enclosed over the box whose powers are
    /// given.
    pub(super) fn eval(&self, index: usize, powers: &[Vec<Interval>; 5]) -> Interval {
        let mut sum = Interval::point(0.0).expect("finite");
        for (exponents, coefficient) in &self.polynomials[index] {
            let mut term = *coefficient;
            for (axis, &power) in exponents.iter().enumerate() {
                if power != 0 {
                    term = term * powers[axis][power as usize];
                }
            }
            sum = sum + term;
        }
        sum
    }
}
