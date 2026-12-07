//! Canonical rational polynomials and fraction-free Sylvester determinants.
// Checked and unbounded entry points share each exact algorithm. Checkpoints
// do not charge work; callers keep their existing deterministic reservations.

use crate::{Ball, Decider, Integer, Interval, Rational, Real, Refusal, Sign};
use std::{
    cmp::Ordering,
    collections::{BTreeMap, btree_map::Entry},
};

/// Univariate polynomial, lowest degree first, with trailing zeros removed.
#[derive(Clone, PartialEq, Eq, Hash, Debug, Default, catallax_numbers::Transfer)]
pub struct UPoly {
    coefficients: Vec<Rational>,
}
impl UPoly {
    /// Constructs a polynomial, removing trailing zero coefficients.
    pub fn new(mut coefficients: Vec<Rational>) -> Self {
        while coefficients.last().is_some_and(Rational::is_zero) {
            coefficients.pop();
        }
        Self { coefficients }
    }
    /// Zero polynomial.
    pub fn zero() -> Self {
        Self::default()
    }
    /// Constant polynomial.
    pub fn constant(c: Rational) -> Self {
        Self::new(vec![c])
    }
    /// The polynomial `x`.
    pub fn x() -> Self {
        Self::new(vec![Rational::zero(), Rational::one()])
    }
    /// Monic product of the specified linear factors.
    pub fn from_roots(roots: &[Rational]) -> Self {
        roots.iter().fold(Self::constant(Rational::one()), |p, r| {
            &p * &Self::new(vec![-r, Rational::one()])
        })
    }
    /// Canonical coefficients, lowest degree first.
    pub fn coefficients(&self) -> &[Rational] {
        &self.coefficients
    }
    /// Degree, or `None` for zero.
    pub fn degree(&self) -> Option<usize> {
        self.coefficients.len().checked_sub(1)
    }
    /// Whether this is zero.
    pub fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }
    /// Leading coefficient.
    pub fn leading(&self) -> Option<&Rational> {
        self.coefficients.last()
    }
    /// Exact evaluation by Horner's rule.
    pub fn eval(&self, x: &Rational) -> Rational {
        self.coefficients
            .iter()
            .rev()
            .fold(Rational::zero(), |a, c| &(&a * x) + c)
    }
    /// Interval evaluation.
    pub fn eval_interval(&self, x: Interval) -> Interval {
        self.coefficients
            .iter()
            .rev()
            .fold(Interval::point(0.0).unwrap(), |a, c| {
                a * x + Interval::from_rational(c)
            })
    }
    /// Ball evaluation at the argument's working precision.
    pub fn eval_ball(&self, x: &Ball) -> Ball {
        self.coefficients.iter().rev().fold(
            Ball::from_rational(&Rational::zero(), x.precision()),
            |a, c| &(&a * x) + &Ball::from_rational(c, x.precision()),
        )
    }
    /// Exact expression evaluation.
    pub fn eval_real(&self, x: &Real) -> Real {
        let Some((leading, rest)) = self.coefficients.split_last() else {
            return Real::zero();
        };
        rest.iter()
            .rev()
            .fold(Real::from_rational(leading.clone()), |a, c| {
                &(&a * x) + &Real::from_rational(c.clone())
            })
    }
    /// Formal derivative.
    pub fn derivative(&self) -> Self {
        Self::new(
            self.coefficients
                .iter()
                .enumerate()
                .skip(1)
                .map(|(i, c)| c * &Rational::from_integer(Integer::from_u64(i as u64)))
                .collect(),
        )
    }
    /// Polynomial division; `None` for a zero divisor.
    pub fn div_rem(&self, divisor: &Self) -> Option<(Self, Self)> {
        self.div_rem_checked(divisor, &|| Ok(()))
            .expect("unbounded polynomial division")
    }
    pub(crate) fn div_rem_checked(
        &self,
        divisor: &Self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Option<(Self, Self)>, &'static str> {
        self.divide_with(divisor, |a, b, subtract| {
            check()?;
            Ok(if let Some(current) = subtract {
                current - &(a * b)
            } else {
                a / b
            })
        })
    }

    /// Exact polynomial division within the current work allowance.
    pub fn div_rem_budgeted(
        &self,
        divisor: &Self,
        dec: &mut Decider,
    ) -> Result<Option<(Self, Self)>, Refusal> {
        let Some(degree) = divisor.degree() else {
            return Ok(None);
        };
        let slots = self.coefficients.len() as u64;
        let quotient = self.coefficients.len().saturating_sub(degree) as u64;
        dec.reserve_exact_steps(slots.saturating_add(quotient))?;
        dec.reserve_rational_copies(&self.coefficients)?;
        self.divide_with(divisor, |a, b, subtract| {
            if let Some(current) = subtract {
                let product = dec.exact_mul(a, b)?;
                dec.exact_sub(current, &product)
            } else {
                dec.reserve_exact_steps(divisor.coefficients.len() as u64)?;
                dec.exact_div(a, b)
            }
        })
    }

    fn divide_with<E>(
        &self,
        divisor: &Self,
        mut operation: impl FnMut(&Rational, &Rational, Option<&Rational>) -> Result<Rational, E>,
    ) -> Result<Option<(Self, Self)>, E> {
        let Some(d) = divisor.degree() else {
            return Ok(None);
        };
        let mut r = self.clone();
        let mut q = vec![Rational::zero(); self.coefficients.len().saturating_sub(d)];
        while let Some(n) = r.degree().filter(|n| *n >= d) {
            let c = operation(r.leading().unwrap(), divisor.leading().unwrap(), None)?;
            let k = n - d;
            for i in 0..=d {
                let current = &r.coefficients[i + k];
                r.coefficients[i + k] = operation(&c, &divisor.coefficients[i], Some(current))?;
            }
            q[k] = c;
            r = Self::new(r.coefficients);
        }
        Ok(Some((Self::new(q), r)))
    }
    /// Monic greatest common divisor.
    pub fn gcd(&self, other: &Self) -> Self {
        self.gcd_checked(other, &|| Ok(()))
            .expect("unbounded polynomial gcd")
    }
    fn coprime_mod_prime(
        &self,
        other: &Self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<bool, &'static str> {
        // A preserved-degree coprime image proves coprimality over Q.
        // Missing inverses, degree loss and unlucky images prove nothing.
        // This prime's residue products fit in u64.
        const P: u64 = 2_147_483_647;
        if self.is_zero() || other.is_zero() {
            return Ok(false);
        }
        let modulo = |n: &Integer| {
            let value = Integer(&n.0 % (P as u32)).to_i64().unwrap();
            value.rem_euclid(P as i64) as u64
        };
        let inverse = |mut base: u64| {
            let mut power = P - 2;
            let mut result = 1;
            while power != 0 {
                if power & 1 != 0 {
                    result = result * base % P;
                }
                power >>= 1;
                base = base * base % P;
            }
            result
        };
        let reduce = |polynomial: &Self| -> Result<Option<Vec<u64>>, &'static str> {
            let mut values = Vec::with_capacity(polynomial.coefficients.len());
            for coefficient in &polynomial.coefficients {
                check()?;
                let denominator = modulo(&coefficient.d);
                if denominator == 0 {
                    return Ok(None);
                }
                let numerator = modulo(&coefficient.n);
                values.push(if denominator == 1 {
                    numerator
                } else {
                    numerator * inverse(denominator) % P
                });
            }
            if values.last() == Some(&0) {
                return Ok(None);
            }
            Ok(Some(values))
        };
        let Some(mut a) = reduce(self)? else {
            return Ok(false);
        };
        let Some(mut b) = reduce(other)? else {
            return Ok(false);
        };
        while !b.is_empty() {
            check()?;
            let leading_inverse = inverse(*b.last().unwrap());
            while a.len() >= b.len() {
                let shift = a.len() - b.len();
                let factor = a.last().unwrap() * leading_inverse % P;
                for (i, coefficient) in b.iter().enumerate() {
                    check()?;
                    let index = i + shift;
                    a[index] = (a[index] + P - factor * coefficient % P) % P;
                }
                while a.last() == Some(&0) {
                    a.pop();
                }
            }
            std::mem::swap(&mut a, &mut b);
        }
        Ok(a.len() == 1)
    }
    pub(crate) fn gcd_checked(
        &self,
        other: &Self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Self, &'static str> {
        if self.coprime_mod_prime(other, check)? {
            return Ok(Self::constant(Rational::one()));
        }
        let primitive = |p: Self| -> Result<Self, &'static str> {
            Ok(Self::new(
                p.primitive_integer_checked(check)?
                    .into_iter()
                    .map(Rational::from_integer)
                    .collect(),
            ))
        };
        let mut a = primitive(self.clone())?;
        let mut b = primitive(other.clone())?;
        while let Some(d) = b.degree() {
            let mut r = a;
            while let Some(n) = r.degree().filter(|n| *n >= d) {
                check()?;
                let c = r.leading().unwrap().clone();
                let leading = b.leading().unwrap();
                // A pseudo-division step differs from ordinary division only
                // by a nonzero rational factor. Removing its integer content
                // after each cancellation preserves the GCD over Q while
                // avoiding enormous rational denominators inside a remainder.
                for coefficient in &mut r.coefficients {
                    check()?;
                    *coefficient = &*coefficient * leading;
                }
                for i in 0..=d {
                    check()?;
                    r.coefficients[i + n - d] =
                        &r.coefficients[i + n - d] - &(&c * &b.coefficients[i]);
                }
                r = primitive(Self::new(r.coefficients))?;
            }
            a = b;
            b = r;
        }
        check()?;
        Ok(a.monic())
    }
    /// Monic square-free factors, in increasing multiplicity.
    pub fn square_free_factors(&self) -> Vec<(UPoly, u32)> {
        self.square_free_factors_checked(&|| Ok(()))
            .expect("unbounded square-free factorization")
    }
    pub(crate) fn square_free_factors_checked(
        &self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Vec<(UPoly, u32)>, &'static str> {
        if self.degree().is_none_or(|d| d == 0) {
            return Ok(Vec::new());
        }
        let f = self.monic();
        let mut c = f.gcd_checked(&f.derivative(), check)?;
        let mut w = f.div_rem_checked(&c, check)?.unwrap().0;
        let mut result = Vec::new();
        let mut i = 1u32;
        while w.degree().is_some_and(|d| d > 0) {
            check()?;
            let y = w.gcd_checked(&c, check)?;
            let z = w.div_rem_checked(&y, check)?.unwrap().0;
            if z.degree().is_some_and(|d| d > 0) {
                result.push((z.monic(), i));
            }
            w = y;
            c = c.div_rem_checked(&w, check)?.unwrap().0;
            i += 1;
        }
        Ok(result)
    }
    /// Polynomial composition.
    pub fn compose(&self, inner: &Self) -> Self {
        self.coefficients.iter().rev().fold(Self::zero(), |a, c| {
            &(&a * inner) + &Self::constant(c.clone())
        })
    }
    /// Coprime integer coefficients with positive leading coefficient.
    pub fn primitive_integer(&self) -> Vec<Integer> {
        self.primitive_integer_checked(&|| Ok(()))
            .expect("unbounded primitive integer coefficients")
    }
    pub(crate) fn primitive_integer_checked(
        &self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Vec<Integer>, &'static str> {
        let mut lcm = Integer::one();
        for c in &self.coefficients {
            check()?;
            lcm = (&lcm * c.denominator())
                .div_rem_floor(&lcm.gcd(c.denominator()))
                .unwrap()
                .0;
        }
        let mut result: Vec<_> = self
            .coefficients
            .iter()
            .map(|c| {
                check()?;
                Ok((&c.n * &lcm).div_rem_floor(&c.d).unwrap().0)
            })
            .collect::<Result<_, &'static str>>()?;
        let Some(seed) = result
            .iter()
            .filter(|n| !n.is_zero())
            .min_by_key(|n| n.bit_length())
        else {
            return Ok(Vec::new());
        };
        // Start with the smallest coefficient, not an arbitrarily large
        // constant term. A unit already certifies primitive content.
        let mut g = seed.abs();
        let one = Integer::one();
        for n in &result {
            check()?;
            if g == one {
                break;
            }
            g = g.gcd(n);
        }
        if result.last().unwrap().sign() == Sign::Negative {
            g = -g;
        }
        if g == one {
            return Ok(result);
        }
        for n in &mut result {
            check()?;
            *n = n.div_rem_floor(&g).unwrap().0;
        }
        Ok(result)
    }
    pub(crate) fn monic(&self) -> Self {
        match self.leading() {
            None => Self::zero(),
            Some(c) => self.scale(&c.recip().unwrap()),
        }
    }
    pub(crate) fn scale(&self, c: &Rational) -> Self {
        Self::new(self.coefficients.iter().map(|a| a * c).collect())
    }
    fn add(&self, rhs: &Self) -> Self {
        let mut c = vec![Rational::zero(); self.coefficients.len().max(rhs.coefficients.len())];
        for (i, a) in self.coefficients.iter().enumerate() {
            c[i] = a.clone();
        }
        for (i, a) in rhs.coefficients.iter().enumerate() {
            c[i] = &c[i] + a;
        }
        Self::new(c)
    }
    fn sub(&self, rhs: &Self) -> Self {
        self + &(-rhs)
    }
    fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut c = vec![Rational::zero(); self.coefficients.len() + rhs.coefficients.len() - 1];
        for (i, a) in self.coefficients.iter().enumerate() {
            for (j, b) in rhs.coefficients.iter().enumerate() {
                c[i + j] = &c[i + j] + &(a * b);
            }
        }
        Self::new(c)
    }
    fn neg(&self) -> Self {
        self.scale(&Rational::from_i64(-1))
    }
}

/// A monomial, ordered by total degree and then lexicographic exponents.
#[derive(Clone, PartialEq, Eq, Hash, Debug, catallax_numbers::Transfer)]
pub struct Monomial {
    exponents: Vec<u32>,
}
impl Monomial {
    /// Constructs a monomial.
    pub fn new(exponents: Vec<u32>) -> Self {
        Self { exponents }
    }
    /// Exponent vector.
    pub fn exponents(&self) -> &[u32] {
        &self.exponents
    }
    /// Total degree.
    pub fn degree(&self) -> u32 {
        self.exponents
            .iter()
            .try_fold(0u32, |a, b| a.checked_add(*b))
            .expect("monomial degree overflow")
    }
}
impl Ord for Monomial {
    fn cmp(&self, other: &Self) -> Ordering {
        self.degree()
            .cmp(&other.degree())
            .then_with(|| self.exponents.cmp(&other.exponents))
    }
}
impl PartialOrd for Monomial {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

/// Canonical multivariate polynomial in a fixed number of variables.
#[derive(Clone, PartialEq, Eq, Hash, Debug, catallax_numbers::Transfer)]
pub struct MPoly {
    nvars: usize,
    terms: BTreeMap<Monomial, Rational>,
}
impl MPoly {
    /// Zero polynomial.
    pub fn zero(nvars: usize) -> Self {
        Self {
            nvars,
            terms: BTreeMap::new(),
        }
    }
    /// Constant polynomial.
    pub fn constant(nvars: usize, c: Rational) -> Self {
        Self::from_terms(nvars, vec![(vec![0; nvars], c)])
    }
    /// A variable; panics for an out-of-range index.
    pub fn var(nvars: usize, index: usize) -> Self {
        assert!(index < nvars);
        let mut e = vec![0; nvars];
        e[index] = 1;
        Self::from_terms(nvars, vec![(e, Rational::one())])
    }
    /// Sums like terms and removes zero coefficients.
    pub fn from_terms(nvars: usize, terms: Vec<(Vec<u32>, Rational)>) -> Self {
        let mut p = Self::zero(nvars);
        for (e, c) in terms {
            assert_eq!(e.len(), nvars);
            p.accumulate(Monomial::new(e), c);
        }
        p
    }
    /// Number of variables.
    pub fn nvars(&self) -> usize {
        self.nvars
    }
    /// Total numerator and denominator limbs in the stored coefficients.
    pub fn coefficient_limbs(&self) -> u64 {
        self.terms
            .values()
            .map(Rational::limbs)
            .fold(0, u64::saturating_add)
    }
    /// Whether the polynomial is zero.
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }
    /// Total degree, or `None` for zero.
    pub fn total_degree(&self) -> Option<u32> {
        self.terms.last_key_value().map(|(m, _)| m.degree())
    }
    /// Highest exponent of the given variable, or `None` for zero.
    pub fn degree_in(&self, axis: usize) -> Option<u32> {
        self.terms.keys().map(|m| m.exponents()[axis]).max()
    }

    /// Tests polynomial equality with reservations for wide coefficients.
    /// The caller reserves the term visits and monomial comparisons.
    pub fn eq_budgeted(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        if self.nvars != other.nvars || self.terms.len() != other.terms.len() {
            return Ok(false);
        }
        for ((a, x), (b, y)) in self.terms.iter().zip(&other.terms) {
            if a != b || !dec.exact_eq(x, y)? {
                return Ok(false);
            }
        }
        Ok(true)
    }

    /// Terms in graded lexicographic order.
    pub fn terms(&self) -> Vec<(Monomial, Rational)> {
        self.terms
            .iter()
            .map(|(m, c)| (m.clone(), c.clone()))
            .collect()
    }

    pub(crate) fn definition_terms(&self) -> impl Iterator<Item = (&Monomial, &Rational)> {
        self.terms.iter()
    }

    pub(crate) fn into_terms(self) -> impl ExactSizeIterator<Item = (Monomial, Rational)> {
        self.terms.into_iter()
    }

    pub(crate) fn univariate_degree_in_prefix(&self, axis: usize, prefix: usize) -> Option<u32> {
        assert!(axis < prefix && prefix <= self.nvars);
        let mut degree: Option<u32> = None;
        for monomial in self.terms.keys() {
            if monomial
                .exponents()
                .iter()
                .take(prefix)
                .enumerate()
                .any(|(index, power)| index != axis && *power != 0)
            {
                return None;
            }
            let power = monomial.exponents()[axis];
            degree = Some(degree.map_or(power, |previous| previous.max(power)));
        }
        degree
    }

    pub(crate) fn is_constant_linear_in(&self, var: usize) -> bool {
        let mut found = false;
        for monomial in self.terms.keys() {
            if monomial.exponents()[var] != 0 {
                if monomial.degree() != 1 {
                    return false;
                }
                found = true;
            }
        }
        found
    }
    /// Scalar multiplication.
    pub fn scale(&self, c: &Rational) -> Self {
        Self::from_terms(
            self.nvars,
            self.terms
                .iter()
                .map(|(m, a)| (m.exponents.clone(), a * c))
                .collect(),
        )
    }
    /// Multiplies coefficients within the current work allowance.
    /// The caller reserves term traversal, including when the scalar is zero.
    pub fn scale_budgeted(&self, c: &Rational, dec: &mut Decider) -> Result<Self, Refusal> {
        let mut p = Self::zero(self.nvars);
        for (m, a) in &self.terms {
            p.accumulate(m.clone(), dec.exact_mul(a, c)?);
        }
        Ok(p)
    }

    /// Differentiates with budgeted coefficient arithmetic.
    /// The caller reserves traversal of all terms, including zero exponents.
    pub fn partial_budgeted(&self, axis: usize, dec: &mut Decider) -> Result<Self, Refusal> {
        assert!(axis < self.nvars);
        let mut p = Self::zero(self.nvars);
        for (m, a) in &self.terms {
            let power = m.exponents[axis];
            if power != 0 {
                let mut e = m.exponents.clone();
                e[axis] -= 1;
                p.accumulate(
                    Monomial::new(e),
                    dec.exact_mul(a, &Rational::from_i64(power.into()))?,
                );
            }
        }
        Ok(p)
    }

    /// Substitutes a rational coordinate within the current work allowance.
    pub fn at_coordinate(
        &self,
        axis: usize,
        value: &Rational,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        assert!(axis < self.nvars);
        let mut p = Self::zero(self.nvars);
        let one = Rational::one();
        let mut squares = Vec::new(); // x², x⁴, ..., shared by all terms
        dec.reserve_exact_steps(self.terms.len() as u64)?;
        for (m, a) in &self.terms {
            let exponent = m.exponents[axis];
            if value.is_zero() && exponent != 0 {
                continue;
            }
            let mut scaled = None;
            if exponent != 0 && value != &one {
                let bits = u32::BITS - exponent.leading_zeros();
                dec.reserve_exact_steps(u64::from(bits))?;
                while squares.len() + 1 < bits as usize {
                    let previous = squares.last().unwrap_or(value);
                    squares.push(dec.exact_mul(previous, previous)?);
                }
                let mut remaining = exponent;
                while remaining != 0 {
                    let bit = remaining.trailing_zeros() as usize;
                    let power = if bit == 0 { value } else { &squares[bit - 1] };
                    scaled = Some(dec.exact_mul(scaled.as_ref().unwrap_or(a), power)?);
                    remaining &= remaining - 1;
                }
            }
            let c = match scaled {
                Some(c) => c,
                None => dec.exact_clone(a)?,
            };
            let mut e = m.exponents.clone();
            e[axis] = 0;
            p.accumulate_with(Monomial::new(e), c, |a, b| dec.exact_add(a, b))?;
        }
        Ok(p)
    }

    /// Copies the polynomial with reservations for wide coefficients.
    /// The caller reserves traversal and structural copying of the terms.
    pub fn clone_budgeted(&self, dec: &mut Decider) -> Result<Self, Refusal> {
        dec.reserve_rational_copies(self.terms.values())?;
        Ok(self.clone())
    }

    /// Adds polynomials with budgeted coefficient arithmetic and copies.
    /// The caller reserves term traversal and output term construction.
    pub fn add_budgeted(&self, rhs: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        assert_eq!(self.nvars, rhs.nvars);
        let mut p = self.clone_budgeted(dec)?;
        for (m, c) in &rhs.terms {
            p.accumulate_with(m.clone(), dec.exact_clone(c)?, |a, b| dec.exact_add(a, b))?;
        }
        Ok(p)
    }

    /// Subtracts polynomials with budgeted coefficient arithmetic and copies.
    /// The caller reserves term traversal and output term construction.
    pub fn sub_budgeted(&self, rhs: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        assert_eq!(self.nvars, rhs.nvars);
        let mut p = self.clone_budgeted(dec)?;
        for (m, c) in &rhs.terms {
            p.accumulate_with(m.clone(), dec.exact_sub(&Rational::zero(), c)?, |a, b| {
                dec.exact_add(a, b)
            })?;
        }
        Ok(p)
    }

    /// Multiplies polynomials with budgeted coefficient arithmetic.
    /// The caller reserves term-pair traversal and output term construction.
    pub fn mul_budgeted(&self, rhs: &Self, dec: &mut Decider) -> Result<Self, Refusal> {
        let degree = |p: &Self| {
            p.terms.last_key_value().map_or(Some(0), |(m, _)| {
                m.exponents()
                    .iter()
                    .try_fold(0u32, |sum, &power| sum.checked_add(power))
            })
        };
        if !self.is_zero()
            && !rhs.is_zero()
            && degree(self)
                .and_then(|left| left.checked_add(degree(rhs)?))
                .is_none()
        {
            return Err(Refusal::new(
                "numbers.polynomial-degree-overflow",
                "product total degree exceeds u32",
            ));
        }
        self.product_with(rhs, |p, m, a, b| {
            let c = dec.exact_mul(a, b)?;
            p.accumulate_with(m, c, |a, b| dec.exact_add(a, b))
        })
    }

    /// Exact rational evaluation.
    pub fn eval(&self, x: &[Rational]) -> Rational {
        assert_eq!(x.len(), self.nvars);
        self.terms.iter().fold(Rational::zero(), |a, (m, c)| {
            &a + &m
                .exponents
                .iter()
                .zip(x)
                .filter(|(e, _)| **e != 0)
                .fold(c.clone(), |b, (e, v)| &b * &pow_rational(v, *e))
        })
    }
    /// Interval evaluation on a box.
    pub fn eval_interval(&self, x: &[Interval]) -> Interval {
        assert_eq!(x.len(), self.nvars);
        self.terms
            .iter()
            .fold(Interval::point(0.0).unwrap(), |a, (m, c)| {
                a + m
                    .exponents
                    .iter()
                    .zip(x)
                    .filter(|(e, _)| **e != 0)
                    .fold(Interval::from_rational(c), |b, (e, v)| {
                        b * pow_interval(*v, *e)
                    })
            })
    }
    /// Ball evaluation on a box.
    pub fn eval_ball(&self, x: &[Ball]) -> Ball {
        assert_eq!(x.len(), self.nvars);
        let p = x.iter().map(Ball::precision).max().unwrap_or(1);
        self.terms
            .iter()
            .fold(Ball::from_rational(&Rational::zero(), p), |a, (m, c)| {
                &a + &m
                    .exponents
                    .iter()
                    .zip(x)
                    .filter(|(e, _)| **e != 0)
                    .fold(Ball::from_rational(c, p), |b, (e, v)| &b * &v.pow_u32(*e))
            })
    }
    /// Exact real expression evaluation.
    pub fn eval_real(&self, x: &[Real]) -> Real {
        assert_eq!(x.len(), self.nvars);
        self.terms.iter().fold(Real::zero(), |a, (m, c)| {
            &a + &m
                .exponents
                .iter()
                .zip(x)
                .filter(|(e, _)| **e != 0)
                .fold(Real::from_rational(c.clone()), |b, (e, v)| {
                    &b * &v.pow_u32(*e)
                })
        })
    }
    /// Partial derivative.
    pub fn partial(&self, var: usize) -> Self {
        assert!(var < self.nvars);
        Self::from_terms(
            self.nvars,
            self.terms
                .iter()
                .filter(|(m, _)| m.exponents[var] != 0)
                .map(|(m, c)| {
                    let mut e = m.exponents.clone();
                    let n = e[var];
                    e[var] -= 1;
                    (
                        e,
                        c * &Rational::from_integer(Integer::from_u64(u64::from(n))),
                    )
                })
                .collect(),
        )
    }
    /// Substitution of a polynomial for one variable.
    pub fn substitute(&self, var: usize, value: &MPoly) -> Self {
        assert!(var < self.nvars);
        assert_eq!(self.nvars, value.nvars);
        self.terms.iter().fold(Self::zero(self.nvars), |a, (m, c)| {
            let mut e = m.exponents.clone();
            let n = e[var];
            e[var] = 0;
            &a + &(&Self::from_terms(self.nvars, vec![(e, c.clone())]) * &value.power(n))
        })
    }
    /// Sylvester resultant, retaining the original variable count.
    pub fn resultant(&self, other: &Self, var: usize) -> Self {
        self.resultant_checked(other, var, &|| Ok(()))
            .expect("unbounded polynomial resultant")
    }
    pub(crate) fn resultant_checked(
        &self,
        other: &Self,
        var: usize,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Self, &'static str> {
        check()?;
        assert!(var < self.nvars);
        assert_eq!(self.nvars, other.nvars);
        if self.is_zero() || other.is_zero() {
            return Ok(Self::zero(self.nvars));
        }
        let a = self.coefficients_in(var);
        let b = other.coefficients_in(var);
        let m = a.len() - 1;
        let n = b.len() - 1;
        if m == 0 {
            return a[0].power_checked(n.try_into().expect("polynomial degree fits u32"), check);
        }
        if n == 0 {
            return b[0].power_checked(m.try_into().expect("polynomial degree fits u32"), check);
        }
        let size = m + n;
        let zero = Self::zero(self.nvars);
        let mut matrix = vec![vec![zero.clone(); size]; size];
        for i in 0..n {
            check()?;
            for j in 0..=m {
                matrix[i][i + j] = a[m - j].clone();
            }
        }
        for i in 0..m {
            check()?;
            for j in 0..=n {
                matrix[n + i][i + j] = b[n - j].clone();
            }
        }
        let mut prev = Self::constant(self.nvars, Rational::one());
        let mut negative = false;
        for k in 0..size - 1 {
            check()?;
            let Some(pivot_row) = (k..size).find(|i| !matrix[*i][k].is_zero()) else {
                return Ok(zero);
            };
            if pivot_row != k {
                matrix.swap(k, pivot_row);
                negative = !negative;
            }
            let pivot = matrix[k][k].clone();
            for i in k + 1..size {
                for j in k + 1..size {
                    check()?;
                    let numerator = &pivot.mul_checked(&matrix[i][j], check)?
                        - &matrix[i][k].mul_checked(&matrix[k][j], check)?;
                    matrix[i][j] = numerator
                        .exact_div_checked(&prev, check)?
                        .expect("Bareiss exact division");
                }
            }
            for row in matrix.iter_mut().skip(k + 1) {
                row[k] = zero.clone();
            }
            prev = pivot;
        }
        let det = matrix[size - 1][size - 1].clone();
        Ok(if negative { -det } else { det })
    }
    /// Converts to a univariate polynomial if all other variables are absent.
    pub fn to_upoly(&self, var: usize) -> Option<UPoly> {
        self.to_upoly_with(var, None)
            .expect("unmetered coefficient conversion")
    }

    /// Copies the coefficients into a univariate polynomial within the allowance.
    pub fn to_upoly_budgeted(
        &self,
        var: usize,
        dec: &mut Decider,
    ) -> Result<Option<UPoly>, Refusal> {
        self.to_upoly_with(var, Some(dec))
    }

    fn to_upoly_with(
        &self,
        var: usize,
        mut dec: Option<&mut Decider>,
    ) -> Result<Option<UPoly>, Refusal> {
        assert!(var < self.nvars);
        if self.is_zero() {
            return Ok(Some(UPoly::zero()));
        }
        if let Some(dec) = dec.as_deref_mut() {
            dec.reserve_exact_steps((self.terms.len() as u64).saturating_mul(self.nvars as u64))?;
        }
        if self.terms.keys().any(|m| {
            m.exponents
                .iter()
                .enumerate()
                .any(|(i, e)| i != var && *e != 0)
        }) {
            return Ok(None);
        }
        let degree = self
            .terms
            .keys()
            .map(|m| m.exponents[var] as usize)
            .max()
            .unwrap_or(0);
        if let Some(dec) = dec.as_deref_mut() {
            dec.reserve_exact_steps(degree as u64 + 1)?;
        }
        let mut c = vec![Rational::zero(); degree + 1];
        for (m, a) in &self.terms {
            c[m.exponents[var] as usize] = match dec.as_deref_mut() {
                Some(dec) => dec.exact_clone(a)?,
                None => a.clone(),
            };
        }
        Ok(Some(UPoly::new(c)))
    }
    pub(crate) fn coefficients_in(&self, var: usize) -> Vec<Self> {
        let degree = self
            .terms
            .keys()
            .map(|m| m.exponents[var] as usize)
            .max()
            .unwrap_or(0);
        let mut c = vec![Self::zero(self.nvars); degree + 1];
        for (m, a) in &self.terms {
            let mut e = m.exponents.clone();
            let i = e[var] as usize;
            e[var] = 0;
            c[i].accumulate(Monomial::new(e), a.clone());
        }
        c
    }
    pub(crate) fn power(&self, n: u32) -> Self {
        self.power_checked(n, &|| Ok(()))
            .expect("unbounded polynomial power")
    }
    fn power_checked(
        &self,
        mut n: u32,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Self, &'static str> {
        let mut a = self.clone();
        let mut r = Self::constant(self.nvars, Rational::one());
        while n != 0 {
            check()?;
            if n & 1 != 0 {
                r = r.mul_checked(&a, check)?;
            }
            n >>= 1;
            if n != 0 {
                a = a.mul_checked(&a, check)?;
            }
        }
        Ok(r)
    }
    fn exact_div_checked(
        &self,
        rhs: &Self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Option<Self>, &'static str> {
        if rhs.is_zero() {
            return Ok(None);
        }
        let mut r = self.clone();
        let mut q = Self::zero(self.nvars);
        let (m, c) = rhs.terms.last_key_value().unwrap();
        while let Some((n, d)) = r.terms.last_key_value() {
            check()?;
            let e: Option<Vec<_>> = n
                .exponents
                .iter()
                .zip(&m.exponents)
                .map(|(a, b)| a.checked_sub(*b))
                .collect();
            let Some(e) = e else {
                return Ok(None);
            };
            let term = Self::from_terms(self.nvars, vec![(e, d / c)]);
            q = &q + &term;
            r = &r - &term.mul_checked(rhs, check)?;
        }
        Ok(Some(q))
    }
    pub(crate) fn construction_cmp(&self, other: &Self) -> Ordering {
        self.nvars
            .cmp(&other.nvars)
            .then_with(|| self.terms.cmp(&other.terms))
    }
    /// Number of stored nonzero terms.
    pub fn term_count(&self) -> usize {
        self.terms.len()
    }
    fn accumulate(&mut self, m: Monomial, c: Rational) {
        self.accumulate_with(m, c, |a, b| Ok::<_, std::convert::Infallible>(a + b))
            .unwrap();
    }

    fn accumulate_with<E>(
        &mut self,
        m: Monomial,
        c: Rational,
        add: impl FnOnce(&Rational, &Rational) -> Result<Rational, E>,
    ) -> Result<(), E> {
        if c.is_zero() {
            return Ok(());
        }
        match self.terms.entry(m) {
            Entry::Vacant(entry) => {
                entry.insert(c);
            }
            Entry::Occupied(mut entry) => {
                let value = add(entry.get(), &c)?;
                if value.is_zero() {
                    entry.remove();
                } else {
                    *entry.get_mut() = value;
                }
            }
        }
        Ok(())
    }
    fn add(&self, rhs: &Self) -> Self {
        assert_eq!(self.nvars, rhs.nvars);
        let mut p = self.clone();
        for (m, c) in &rhs.terms {
            p.accumulate(m.clone(), c.clone());
        }
        p
    }
    fn sub(&self, rhs: &Self) -> Self {
        self + &(-rhs)
    }
    fn mul(&self, rhs: &Self) -> Self {
        self.mul_checked(rhs, &|| Ok(()))
            .expect("unbounded polynomial product")
    }
    fn mul_checked(
        &self,
        rhs: &Self,
        check: &impl Fn() -> Result<(), &'static str>,
    ) -> Result<Self, &'static str> {
        self.product_with(rhs, |p, m, a, b| {
            check()?;
            p.accumulate(m, a * b);
            Ok(())
        })
    }

    fn product_with<E>(
        &self,
        rhs: &Self,
        mut term: impl FnMut(&mut Self, Monomial, &Rational, &Rational) -> Result<(), E>,
    ) -> Result<Self, E> {
        assert_eq!(self.nvars, rhs.nvars);
        let mut p = Self::zero(self.nvars);
        for (m, c) in &self.terms {
            for (n, d) in &rhs.terms {
                let e = m
                    .exponents
                    .iter()
                    .zip(&n.exponents)
                    .map(|(a, b)| a.checked_add(*b).expect("monomial exponent overflow"))
                    .collect();
                term(&mut p, Monomial::new(e), c, d)?;
            }
        }
        Ok(p)
    }
    fn neg(&self) -> Self {
        self.scale(&Rational::from_i64(-1))
    }
}
fn pow_rational(x: &Rational, mut e: u32) -> Rational {
    let mut a = x.clone();
    let mut r = Rational::one();
    while e != 0 {
        if e & 1 != 0 {
            r = &r * &a;
        }
        e >>= 1;
        if e != 0 {
            a = &a * &a;
        }
    }
    r
}
fn pow_interval(x: Interval, mut e: u32) -> Interval {
    let mut a = x;
    let mut r = Interval::point(1.0).unwrap();
    while e != 0 {
        if e & 1 != 0 {
            r = r * a;
        }
        e >>= 1;
        if e != 0 {
            a = a.square();
        }
    }
    r
}
binops!(UPoly; Add::add, Sub::sub, Mul::mul);
negop!(UPoly);
// Owned sums retain their accumulated term tree; borrowed sums must copy it.
impl std::ops::Add for MPoly {
    type Output = Self;
    fn add(mut self, rhs: Self) -> Self {
        assert_eq!(self.nvars, rhs.nvars);
        for (monomial, coefficient) in rhs.terms {
            self.accumulate(monomial, coefficient);
        }
        self
    }
}
impl std::ops::Add for &MPoly {
    type Output = MPoly;
    fn add(self, rhs: Self) -> MPoly {
        MPoly::add(self, rhs)
    }
}
binops!(MPoly; Sub::sub, Mul::mul);
negop!(MPoly);
