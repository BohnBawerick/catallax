//! A chart's coordinates as exact polynomials of a box's local coordinates.
//!
//! A spline span's expression is a polynomial in the span's own parameter.
//! When the span is short and far from zero its coefficients cancel past what
//! binary64 holds, and an enclosure made from the expression says nothing.
//! Read as a polynomial of `middle + half * s` with rational arithmetic, the
//! same span has coefficients its own size, and binary64 holds those.

use super::{Expr, Node, Triple};
use catallax_numbers::{Decider, Rational, Refusal};
use std::collections::BTreeMap;
use std::sync::Arc;

/// The highest power of a local coordinate the reading keeps.
const MOST: usize = 12;

/// The coefficient of `s^i t^j` at `i * (powers[1] + 1) + j`.
#[derive(Clone)]
struct Polynomial {
    powers: [usize; 2],
    terms: Vec<Rational>,
}

impl Polynomial {
    fn constant(value: Rational) -> Self {
        Self {
            powers: [0, 0],
            terms: vec![value],
        }
    }

    fn is_zero(&self) -> bool {
        self.terms.iter().all(Rational::is_zero)
    }

    fn term(&self, i: usize, j: usize) -> Option<&Rational> {
        (i <= self.powers[0] && j <= self.powers[1])
            .then(|| &self.terms[i * (self.powers[1] + 1) + j])
    }

    fn sized(powers: [usize; 2]) -> Self {
        Self {
            powers,
            terms: vec![Rational::zero(); (powers[0] + 1) * (powers[1] + 1)],
        }
    }

    fn add(&self, other: &Self, dec: &Decider) -> Result<Self, Refusal> {
        let mut sum = Self::sized([0, 1].map(|axis| self.powers[axis].max(other.powers[axis])));
        let width = sum.powers[1] + 1;
        for i in 0..=sum.powers[0] {
            for j in 0..=sum.powers[1] {
                dec.check_deadline_if_set()?;
                for part in [self, other] {
                    if let Some(term) = part.term(i, j) {
                        sum.terms[i * width + j] = &sum.terms[i * width + j] + term;
                    }
                }
            }
        }
        Ok(sum)
    }

    fn mul(&self, other: &Self, dec: &Decider) -> Result<Option<Self>, Refusal> {
        let powers = [0, 1].map(|axis| self.powers[axis] + other.powers[axis]);
        if powers.iter().any(|power| *power > MOST) {
            return Ok(None);
        }
        let mut product = Self::sized(powers);
        let width = powers[1] + 1;
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                let left = &self.terms[i * (self.powers[1] + 1) + j];
                if left.is_zero() {
                    continue;
                }
                for k in 0..=other.powers[0] {
                    for l in 0..=other.powers[1] {
                        dec.check_deadline_if_set()?;
                        let right = &other.terms[k * (other.powers[1] + 1) + l];
                        let at = (i + k) * width + j + l;
                        product.terms[at] = &product.terms[at] + &(left * right);
                    }
                }
            }
        }
        Ok(Some(product))
    }

    fn listed(&self) -> Vec<([usize; 2], Rational)> {
        let mut terms = Vec::new();
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                let term = &self.terms[i * (self.powers[1] + 1) + j];
                if !term.is_zero() {
                    terms.push(([i, j], term.clone()));
                }
            }
        }
        terms
    }
}

#[derive(Clone)]
enum Read {
    Polynomial(Polynomial),
    /// A polynomial over a polynomial.
    Quotient(Polynomial, Polynomial),
}

/// `frames[axis]` is the middle and half-width a parameter runs over, so the
/// parameter reads `middle + half * s`. A parameter with none cannot be read.
fn read(
    expression: &Expr,
    frames: &[Option<(Rational, Rational)>; 2],
    seen: &mut BTreeMap<usize, Option<Read>>,
    dec: &Decider,
) -> Result<Option<Read>, Refusal> {
    dec.check_deadline_if_set()?;
    let node = Arc::as_ptr(&expression.0) as usize;
    if let Some(found) = seen.get(&node) {
        return Ok(found.clone());
    }
    let found = match expression.0.as_ref() {
        Node::Constant(value) => value
            .as_rational()
            .map(|value| Read::Polynomial(Polynomial::constant(value))),
        Node::Parameter(axis) => frames.get(*axis).and_then(Option::as_ref).map(|frame| {
            let mut line = Polynomial::sized(if *axis == 0 { [1, 0] } else { [0, 1] });
            line.terms[0] = frame.0.clone();
            line.terms[1] = frame.1.clone();
            Read::Polynomial(line)
        }),
        Node::Add(a, b) => match (read(a, frames, seen, dec)?, read(b, frames, seen, dec)?) {
            (Some(Read::Polynomial(a)), Some(Read::Polynomial(b))) => {
                Some(Read::Polynomial(a.add(&b, dec)?))
            }
            (Some(Read::Polynomial(zero)), Some(quotient @ Read::Quotient(..)))
            | (Some(quotient @ Read::Quotient(..)), Some(Read::Polynomial(zero)))
                if zero.is_zero() =>
            {
                Some(quotient)
            }
            _ => None,
        },
        Node::Mul(a, b) => match (read(a, frames, seen, dec)?, read(b, frames, seen, dec)?) {
            // Nothing times zero is zero, whatever the other factor is: a
            // ruled chart's sweep where its parameter is held at zero.
            (Some(Read::Polynomial(zero)), _) | (_, Some(Read::Polynomial(zero)))
                if zero.is_zero() =>
            {
                Some(Read::Polynomial(zero))
            }
            (Some(Read::Polynomial(a)), Some(Read::Polynomial(b))) => {
                a.mul(&b, dec)?.map(Read::Polynomial)
            }
            _ => None,
        },
        Node::Div(a, b) => match (read(a, frames, seen, dec)?, read(b, frames, seen, dec)?) {
            (Some(Read::Polynomial(a)), Some(Read::Polynomial(b))) => Some(Read::Quotient(a, b)),
            _ => None,
        },
        Node::Pi | Node::Sqrt(_) | Node::Sin(_) | Node::Cos(_) | Node::Exp(_) => None,
    };
    seen.insert(node, found.clone());
    Ok(found)
}

/// One coordinate's numerator and, where it has one, its divisor: each a
/// list of terms by their powers of the two local coordinates.
pub(in crate::geometry_source) type Span = (
    Vec<([usize; 2], Rational)>,
    Option<Vec<([usize; 2], Rational)>>,
);

/// The three coordinates as polynomials, or quotients of polynomials, of the
/// local coordinates of `frames`. `None` where a coordinate is anything
/// else.
pub(in crate::geometry_source) fn spans(
    coordinates: &Triple,
    frames: &[Option<(Rational, Rational)>; 2],
    dec: &Decider,
) -> Result<Option<[Span; 3]>, Refusal> {
    let mut seen = BTreeMap::new();
    let mut found = Vec::with_capacity(3);
    for coordinate in coordinates {
        let Some(value) = read(coordinate, frames, &mut seen, dec)? else {
            return Ok(None);
        };
        found.push(match value {
            Read::Polynomial(value) => (value.listed(), None),
            Read::Quotient(value, divisor) => (value.listed(), Some(divisor.listed())),
        });
    }
    Ok(found.try_into().ok())
}
