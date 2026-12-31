//! Exact signs in real quadratic towers. Every generator is positive and its
//! radicand is positive and nonsquare in the preceding field. Consequently
//! a + b*sqrt(r) is zero exactly when both coefficients are zero.
//!
//! [`field_sign`] also allows one algebraic generator of any degree under the
//! first level, so the base field is Q[t]/(P) for its defining polynomial P.
//! A radicand there may be a square of the base field, so a nonzero pair can
//! have zero value. Signs never assume otherwise: the sign of a + b*sqrt(r)
//! comes from the signs of a, b and the norm a^2 - b^2 r, down to base
//! elements, whose zero test is exact (see `Tower::base_sign`).
use crate::{
    Algebraic, Ball, Integer, MPoly, Rational, Real, RealPoly, Sign, StrictSign, UPoly,
    decider::Work, real::Expr,
};
use std::{collections::HashMap, sync::Arc};

const MAX_LEVELS: usize = 8;
const MAX_STEPS: usize = 100_000;
const MAX_WORK: u64 = 1_000_000;
// The field method runs only where the other exact methods declined and an
// annihilator of a high-degree leaf is the alternative, so it gets more room.
const FIELD_WORK: u64 = 16_000_000;
const LIMIT: &str = "quadratic-tower-limit";

// Lower-level elements need no padding when a later generator is added. Shared
// coefficient pairs make expression-cache hits and field embeddings cheap.
#[derive(Clone)]
enum Element {
    Rational(Rational),
    /// A quotient of polynomials in the base generator. Only [`field_sign`]
    /// makes these.
    Field(Arc<Quotient>),
    Pair {
        level: usize,
        coefficients: Arc<(Element, Element)>,
    },
}
impl Element {
    fn level(&self) -> usize {
        match self {
            Self::Rational(_) | Self::Field(_) => 0,
            Self::Pair { level, .. } => *level,
        }
    }
    fn is_zero(&self) -> bool {
        matches!(self, Self::Rational(r) if r.is_zero())
    }
    fn pair(level: usize, a: Self, b: Self) -> Self {
        if b.is_zero() {
            a
        } else {
            Self::Pair {
                level,
                coefficients: Arc::new((a, b)),
            }
        }
    }
    fn split<'a>(&'a self, level: usize, zero: &'a Self) -> (&'a Self, &'a Self) {
        match self {
            Self::Pair {
                level: k,
                coefficients,
            } if *k == level => (&coefficients.0, &coefficients.1),
            _ => (self, zero),
        }
    }
    // The generator at level k is variable `base + k`, after the caller's variables.
    fn polynomial(
        &self,
        base: usize,
        nvars: usize,
        w: &mut Cost<'_>,
    ) -> Result<MPoly, &'static str> {
        w.step()?;
        Ok(match self {
            Self::Rational(r) => MPoly::constant(nvars, r.clone()),
            // Root systems are built without a base generator.
            Self::Field(_) => return Err(LIMIT),
            Self::Pair {
                level,
                coefficients,
            } => {
                let a = coefficients.0.polynomial(base, nvars, w)?;
                let b = coefficients.1.polynomial(base, nvars, w)?;
                let generator = MPoly::var(nvars, base + level);
                w.work.mpoly(&b, &generator)?;
                &a + &(&b * &generator)
            }
        })
    }
    fn enclosure(&self, generators: &[Ball], precision: u32) -> Ball {
        match self {
            Self::Rational(r) => Ball::from_rational(r, precision),
            Self::Field(_) => unreachable!("root systems are built without a base generator"),
            Self::Pair {
                level,
                coefficients,
            } => {
                let a = coefficients.0.enclosure(generators, precision);
                let b = coefficients.1.enclosure(generators, precision);
                a + &b * &generators[level - 1]
            }
        }
    }
}

struct Cost<'a> {
    work: &'a mut Work,
    steps: usize,
    limit: usize,
}
impl Cost<'_> {
    fn check(&self) -> Result<(), &'static str> {
        if self.steps >= self.limit {
            Err(LIMIT)
        } else {
            Ok(())
        }
    }
    fn step(&mut self) -> Result<(), &'static str> {
        self.check()?;
        self.steps += 1;
        self.work.charge(1)
    }
    fn exact(&mut self, a: &Rational, b: &Rational, mul: bool) -> Result<(), &'static str> {
        self.step()?;
        self.work.exact(a, b, mul)?;
        self.check()
    }
}

/// The one algebraic generator `g` under the first level. Base elements are
/// polynomials in `y = scale g`, whose defining polynomial `monic` has integer
/// coefficients and leading coefficient one, so a reduction adds no
/// denominator.
struct Base {
    generator: Algebraic,
    scale: Rational,
    monic: UPoly,
}

/// The least scale `c`, over the small primes of the leading coefficient,
/// for which `c x` is an algebraic integer at each root `x` of the primitive
/// integer polynomial `p`: every `p_i c^(d-i) / p_d` is an integer. A part of
/// the leading coefficient left after trial division keeps its whole power,
/// which always suffices. A cosine's real cyclotomic polynomial gets 2.
fn integral_scale(p: &[Integer], w: &mut Cost<'_>) -> Result<Integer, &'static str> {
    let degree = p.len() - 1;
    let leading = p[degree].abs();
    let valuation = |n: &Integer, q: &Integer| -> Option<u64> {
        if n.is_zero() {
            return None;
        }
        let (mut n, mut k) = (n.abs(), 0);
        loop {
            let (quotient, remainder) = n.div_rem_floor(q)?;
            if !remainder.is_zero() {
                return Some(k);
            }
            n = quotient;
            k += 1;
        }
    };
    let one = Integer::one();
    let mut rest = leading.clone();
    let mut scale = Integer::one();
    let mut q = 2i64;
    while q <= 997 && rest != one {
        w.step()?;
        let prime = Integer::from_i64(q);
        q += 1;
        let Some(top) = valuation(&rest, &prime).filter(|v| *v > 0) else {
            continue;
        };
        for _ in 0..top {
            rest = rest.div_rem_floor(&prime).ok_or(LIMIT)?.0;
        }
        let mut need = 0u64;
        for (i, coefficient) in p[..degree].iter().enumerate() {
            if let Some(v) = valuation(coefficient, &prime).filter(|v| *v < top) {
                need = need.max((top - v).div_ceil((degree - i) as u64));
            }
        }
        scale = scale.mul(&prime.pow(u32::try_from(need).map_err(|_| LIMIT)?));
    }
    Ok(scale.mul(&rest))
}

/// A base element `scalar num(y) / den(y)`. `num` and `den` are primitive
/// integer polynomials with positive leading coefficients, reduced modulo
/// the defining polynomial and not both constant. Contents gathered into
/// `scalar` and quotients in place of inverses keep the coefficients small.
struct Quotient {
    scalar: Rational,
    num: UPoly,
    den: UPoly,
}

struct Tower {
    radicands: Vec<Element>,
    zero: Element,
    /// Whether an algebraic leaf of degree three or more may become the base
    /// generator.
    field: bool,
    base: Option<Base>,
}
impl Tower {
    fn new(field: bool) -> Self {
        Self {
            radicands: Vec::new(),
            zero: Element::Rational(Rational::zero()),
            field,
            base: None,
        }
    }
    fn base(&self) -> Result<&Base, &'static str> {
        self.base.as_ref().ok_or(LIMIT)
    }
    fn base_parts(x: &Element) -> (Rational, UPoly, UPoly) {
        let one = || UPoly::constant(Rational::one());
        match x {
            Element::Rational(r) => (r.clone(), one(), one()),
            Element::Field(q) => (q.scalar.clone(), q.num.clone(), q.den.clone()),
            Element::Pair { .. } => unreachable!("a base element has level zero"),
        }
    }
    /// The content of `p` and its primitive integer part with a positive
    /// leading coefficient.
    fn primitive(p: &UPoly, w: &mut Cost<'_>) -> Result<(Rational, UPoly), &'static str> {
        for c in p.coefficients() {
            w.work.exact(c, c, false)?;
        }
        w.check()?;
        let integers = p.primitive_integer_checked(&|| w.work.check_deadline())?;
        let (index, integer) = integers
            .iter()
            .enumerate()
            .find(|(_, n)| !n.is_zero())
            .ok_or(LIMIT)?;
        let content = &p.coefficients()[index] / &Rational::from_integer(integer.clone());
        let primitive = UPoly::new(integers.into_iter().map(Rational::from_integer).collect());
        Ok((content, primitive))
    }
    /// The base element `scalar num / den`; `den` must be nonzero at the
    /// generator.
    fn base_element(
        &self,
        scalar: Rational,
        num: UPoly,
        den: UPoly,
        w: &mut Cost<'_>,
    ) -> Result<Element, &'static str> {
        let monic = &self.base()?.monic;
        let num = crate::generator::remainder(num, monic, w.work)?;
        if num.is_zero() || scalar.is_zero() {
            return Ok(self.zero.clone());
        }
        let den = crate::generator::remainder(den, monic, w.work)?;
        let (top, num) = Self::primitive(&num, w)?;
        let (bottom, den) = Self::primitive(&den, w)?;
        w.exact(&top, &bottom, true)?;
        let scalar = &scalar * &(&top / &bottom);
        Ok(if num.degree() == Some(0) && den.degree() == Some(0) {
            Element::Rational(scalar)
        } else {
            Element::Field(Arc::new(Quotient { scalar, num, den }))
        })
    }
    fn base_combine(
        &self,
        x: &Element,
        y: &Element,
        product: bool,
        w: &mut Cost<'_>,
    ) -> Result<Element, &'static str> {
        let ((s, a, b), (t, c, d)) = (Self::base_parts(x), Self::base_parts(y));
        if product {
            w.work.poly(&a, &c)?;
            w.work.poly(&b, &d)?;
            w.exact(&s, &t, true)?;
            return self.base_element(&s * &t, &a * &c, &b * &d, w);
        }
        // s a / b + t c / d = (s a d + t c b) / (b d), the scalars put on
        // the numerator; the primitive parts take their contents back out.
        let (ad, cb, bd) = if b == d {
            (a, c, b)
        } else {
            w.work.poly(&a, &d)?;
            w.work.poly(&c, &b)?;
            w.work.poly(&b, &d)?;
            (&a * &d, &c * &b, &b * &d)
        };
        w.work.poly(&ad, &cb)?;
        self.base_element(Rational::one(), &ad.scale(&s) + &cb.scale(&t), bd, w)
    }
    /// Whether `p` vanishes at `y`. The defining polynomial is square-free,
    /// so its divisor `gcd(p, monic)` has simple roots, and the scaled open
    /// isolating interval of the generator holds no other root of it. So `p`
    /// vanishes there exactly when that divisor changes sign across it.
    fn base_zero(&self, p: &UPoly, w: &mut Cost<'_>) -> Result<bool, &'static str> {
        if p.degree().is_none_or(|degree| degree == 0) {
            return Ok(p.is_zero());
        }
        let base = self.base()?;
        w.work.poly(p, &base.monic)?;
        let common = p.gcd_checked(&base.monic, &|| w.work.check_deadline())?;
        w.check()?;
        if common.degree().is_none_or(|degree| degree == 0) {
            return Ok(false);
        }
        let (lo, hi) = base.generator.isolating_interval();
        let below = w.work.eval_poly(&common, &(&lo * &base.scale))?.sign();
        let above = w.work.eval_poly(&common, &(&hi * &base.scale))?.sign();
        if below == Sign::Zero || above == Sign::Zero {
            return Err(LIMIT);
        }
        Ok(below != above)
    }
    /// The sign of `p(y)`: exact zero by [`Self::base_zero`], and a nonzero
    /// value's sign from a fine enough enclosure of the generator.
    fn base_sign(&self, p: &UPoly, w: &mut Cost<'_>) -> Result<Sign, &'static str> {
        if p.degree().is_none_or(|degree| degree == 0) {
            return Ok(p.coefficients().first().map_or(Sign::Zero, Rational::sign));
        }
        if self.base_zero(p, w)? {
            return Ok(Sign::Zero);
        }
        let base = self.base()?;
        let terms = p.coefficients().len() as u64;
        let mut precision = 64u32.min(w.work.policy.max_precision_bits);
        loop {
            w.step()?;
            let generator = crate::decider::enclose_algebraic(&base.generator, precision, w.work)?;
            for _ in 0..=terms {
                w.work.ball(precision, true)?;
            }
            w.check()?;
            let y = &generator * &Ball::from_rational(&base.scale, precision);
            match p.eval_ball(&y).sign() {
                Some(StrictSign::Positive) => return Ok(Sign::Positive),
                Some(StrictSign::Negative) => return Ok(Sign::Negative),
                None => {}
            }
            if precision >= w.work.policy.max_precision_bits {
                return Err(LIMIT);
            }
            precision = precision
                .saturating_mul(2)
                .min(w.work.policy.max_precision_bits);
        }
    }
    /// The base element of the algebraic leaf `a`, adopting it as the base
    /// generator when there is none yet. `None` for a second generator.
    fn generator(
        &mut self,
        a: &Algebraic,
        w: &mut Cost<'_>,
    ) -> Result<Option<Element>, &'static str> {
        w.step()?;
        let polynomial = a.defining_polynomial();
        let Some(degree) = polynomial.degree().filter(|degree| *degree >= 3) else {
            return Ok(None);
        };
        if let Some(base) = &self.base {
            if !crate::generator::same(&base.generator, a) {
                return Ok(None);
            }
        } else {
            // P(x) = sum p_i x^i: y = c x has the monic integer polynomial
            // y^d + sum_(i<d) p_i c^(d-i) / p_d y^i.
            let integers: Vec<Integer> = polynomial
                .coefficients()
                .iter()
                .map(|c| c.numerator().clone())
                .collect();
            let scale = integral_scale(&integers, w)?;
            let leading = Rational::from_integer(integers[degree].clone());
            let mut monic = vec![Rational::zero(); degree + 1];
            let mut factor = Rational::from_integer(scale.clone());
            for i in (0..degree).rev() {
                w.exact(&polynomial.coefficients()[i], &factor, true)?;
                monic[i] = &(&polynomial.coefficients()[i] * &factor) / &leading;
                factor = &factor * &Rational::from_integer(scale.clone());
            }
            monic[degree] = Rational::one();
            self.base = Some(Base {
                generator: a.clone(),
                scale: Rational::from_integer(scale),
                monic: UPoly::new(monic),
            });
        }
        let scale = self.base()?.scale.clone();
        Ok(Some(Element::Field(Arc::new(Quotient {
            scalar: scale.recip().ok_or(LIMIT)?,
            num: UPoly::x(),
            den: UPoly::constant(Rational::one()),
        }))))
    }
    fn add(&self, x: &Element, y: &Element, w: &mut Cost<'_>) -> Result<Element, &'static str> {
        w.step()?;
        if x.is_zero() {
            return Ok(y.clone());
        }
        if y.is_zero() {
            return Ok(x.clone());
        }
        if let (Element::Rational(a), Element::Rational(b)) = (x, y) {
            w.exact(a, b, false)?;
            return Ok(Element::Rational(a + b));
        }
        let level = x.level().max(y.level());
        if level == 0 {
            return self.base_combine(x, y, false, w);
        }
        let (a, b) = x.split(level, &self.zero);
        let (c, d) = y.split(level, &self.zero);
        Ok(Element::pair(level, self.add(a, c, w)?, self.add(b, d, w)?))
    }
    fn neg(x: &Element, w: &mut Cost<'_>) -> Result<Element, &'static str> {
        w.step()?;
        Ok(match x {
            Element::Rational(r) => {
                w.exact(r, r, false)?;
                Element::Rational(-r)
            }
            Element::Field(q) => {
                w.exact(&q.scalar, &q.scalar, false)?;
                Element::Field(Arc::new(Quotient {
                    scalar: -&q.scalar,
                    num: q.num.clone(),
                    den: q.den.clone(),
                }))
            }
            Element::Pair {
                level,
                coefficients,
            } => Element::pair(
                *level,
                Self::neg(&coefficients.0, w)?,
                Self::neg(&coefficients.1, w)?,
            ),
        })
    }
    fn sub(&self, x: &Element, y: &Element, w: &mut Cost<'_>) -> Result<Element, &'static str> {
        self.add(x, &Self::neg(y, w)?, w)
    }
    fn mul(&self, x: &Element, y: &Element, w: &mut Cost<'_>) -> Result<Element, &'static str> {
        w.step()?;
        if x.is_zero() || y.is_zero() {
            return Ok(self.zero.clone());
        }
        if let (Element::Rational(a), Element::Rational(b)) = (x, y) {
            w.exact(a, b, true)?;
            return Ok(Element::Rational(a * b));
        }
        let level = x.level().max(y.level());
        if level == 0 {
            return self.base_combine(x, y, true, w);
        }
        let (a, b) = x.split(level, &self.zero);
        let (c, d) = y.split(level, &self.zero);
        let ac = self.mul(a, c, w)?;
        let bd = self.mul(b, d, w)?;
        let bdr = self.mul(&bd, &self.radicands[level - 1], w)?;
        let ad = self.mul(a, d, w)?;
        let bc = self.mul(b, c, w)?;
        Ok(Element::pair(
            level,
            self.add(&ac, &bdr, w)?,
            self.add(&ad, &bc, w)?,
        ))
    }
    fn norm(
        &self,
        level: usize,
        a: &Element,
        b: &Element,
        w: &mut Cost<'_>,
    ) -> Result<Element, &'static str> {
        let aa = self.mul(a, a, w)?;
        let bb = self.mul(b, b, w)?;
        let bbr = self.mul(&bb, &self.radicands[level - 1], w)?;
        self.sub(&aa, &bbr, w)
    }
    fn inv(&self, x: &Element, w: &mut Cost<'_>) -> Result<Option<Element>, &'static str> {
        w.step()?;
        match x {
            Element::Rational(r) => {
                w.exact(r, r, true)?;
                Ok(r.recip().map(Element::Rational))
            }
            Element::Field(q) => {
                if self.base_zero(&q.num, w)? {
                    return Ok(None);
                }
                let scalar = q.scalar.recip().ok_or(LIMIT)?;
                Ok(Some(self.base_element(
                    scalar,
                    q.den.clone(),
                    q.num.clone(),
                    w,
                )?))
            }
            Element::Pair {
                level,
                coefficients,
            } => {
                let (a, b) = &**coefficients;
                let norm = self.norm(*level, a, b, w)?;
                let Some(inv) = self.inv(&norm, w)? else {
                    return Ok(None);
                };
                Ok(Some(Element::pair(
                    *level,
                    self.mul(a, &inv, w)?,
                    Self::neg(&self.mul(b, &inv, w)?, w)?,
                )))
            }
        }
    }
    fn sign(&self, x: &Element, w: &mut Cost<'_>) -> Result<Sign, &'static str> {
        w.step()?;
        match x {
            Element::Rational(r) => Ok(r.sign()),
            Element::Field(q) => {
                let den = self.base_sign(&q.den, w)?;
                if den == Sign::Zero {
                    return Err(LIMIT);
                }
                let num = self.base_sign(&q.num, w)?;
                let scalar = q.scalar.sign();
                Ok(if num == Sign::Zero || scalar == Sign::Zero {
                    Sign::Zero
                } else if (num == den) == (scalar == Sign::Positive) {
                    Sign::Positive
                } else {
                    Sign::Negative
                })
            }
            Element::Pair {
                level,
                coefficients,
            } => {
                let (a, b) = &**coefficients;
                let sa = self.sign(a, w)?;
                let sb = self.sign(b, w)?;
                if sa == Sign::Zero || sa == sb {
                    return Ok(sb);
                }
                let norm = self.norm(*level, a, b, w)?;
                Ok(match self.sign(&norm, w)? {
                    Sign::Positive => sa,
                    Sign::Negative => sb,
                    Sign::Zero => Sign::Zero,
                })
            }
        }
    }
    // Solve (p+q√r)^2=a+b√r in the preceding field. When b=0,
    // either q=0 or p=0. Otherwise (p²-q²r)²=a²-b²r and
    // p²=(a ± sqrt(a²-b²r))/2. Both choices must be tested.
    fn sqrt_in(
        &self,
        x: &Element,
        level: usize,
        w: &mut Cost<'_>,
    ) -> Result<Option<Element>, &'static str> {
        w.step()?;
        if level == 0 {
            // A square root in the base field is not searched for; the
            // radicand then becomes a new level, which signs allow.
            let Element::Rational(r) = x else {
                return Ok(None);
            };
            let root = crate::quadratic::rational_sqrt(r, w.work)?;
            w.check()?;
            return Ok(root.map(Element::Rational));
        }
        let (a, b) = x.split(level, &self.zero);
        let r = &self.radicands[level - 1];
        if b.is_zero() {
            if let Some(root) = self.sqrt_in(a, level - 1, w)? {
                return Ok(Some(root));
            }
            // A base radicand need not be a unit of a reducible base.
            let Some(inv) = self.inv(r, w)? else {
                return Ok(None);
            };
            let quotient = self.mul(a, &inv, w)?;
            return Ok(self
                .sqrt_in(&quotient, level - 1, w)?
                .map(|q| Element::pair(level, self.zero.clone(), q)));
        }
        let norm = self.norm(level, a, b, w)?;
        let Some(n) = self.sqrt_in(&norm, level - 1, w)? else {
            return Ok(None);
        };
        for positive in [true, false] {
            let sum = if positive {
                self.add(a, &n, w)?
            } else {
                self.sub(a, &n, w)?
            };
            let half = Element::Rational(Rational::one().mul_pow2(-1));
            let p2 = self.mul(&sum, &half, w)?;
            let Some(p) = self.sqrt_in(&p2, level - 1, w)? else {
                continue;
            };
            if p.is_zero() {
                continue;
            }
            let two_p = self.add(&p, &p, w)?;
            let Some(inv) = self.inv(&two_p, w)? else {
                continue;
            };
            let q = self.mul(b, &inv, w)?;
            let candidate = Element::pair(level, p, q);
            // Check the reconstructed square before choosing the real embedding.
            let square = self.mul(&candidate, &candidate, w)?;
            if !self.sub(&square, x, w)?.is_zero() {
                continue;
            }
            return Ok(Some(if self.sign(&candidate, w)? == Sign::Negative {
                Self::neg(&candidate, w)?
            } else {
                candidate
            }));
        }
        Ok(None)
    }
    fn sqrt(&mut self, x: Element, w: &mut Cost<'_>) -> Result<Option<Element>, &'static str> {
        match self.sign(&x, w)? {
            Sign::Negative => return Ok(None),
            Sign::Zero => return Ok(Some(self.zero.clone())),
            Sign::Positive => {}
        }
        let level = self.radicands.len();
        if let Some(root) = self.sqrt_in(&x, level, w)? {
            return Ok(Some(root));
        }
        if level == MAX_LEVELS {
            return Ok(None);
        }
        self.radicands.push(x);
        Ok(Some(Element::pair(
            level + 1,
            self.zero.clone(),
            Element::Rational(Rational::one()),
        )))
    }
    // Constructible quartics split into quadratics over a real quadratic
    // extension. The even depressed form is immediate; otherwise a positive
    // rational root of the cubic resolvent supplies that extension. Select
    // the real embedding through the certified open isolating interval.
    fn quartic(
        &mut self,
        root: &crate::Algebraic,
        polynomial: &crate::UPoly,
        w: &mut Cost<'_>,
    ) -> Result<Option<Element>, &'static str> {
        let coefficients = polynomial.coefficients();
        let limbs = coefficients
            .iter()
            .map(|r| {
                r.numerator()
                    .bit_length()
                    .max(r.denominator().bit_length())
                    .div_ceil(64)
                    .max(1)
            })
            .max()
            .unwrap();
        // The fixed-degree depression uses fewer than 64 rational operations;
        // intermediate coefficient lengths are at most eight input lengths.
        w.work
            .charge(8192u64.saturating_mul(limbs).saturating_mul(limbs))?;
        let leading = &coefficients[4];
        let a = &coefficients[3] / leading;
        let b = &coefficients[2] / leading;
        let c = &coefficients[1] / leading;
        let d = &coefficients[0] / leading;
        let a2 = &a * &a;
        let a3 = &a2 * &a;
        let linear = &(&c - &(&a * &b).mul_pow2(-1)) + &a3.mul_pow2(-3);
        let p = &b - &(&a2 * &Rational::from_i64(3)).mul_pow2(-3);
        let constant = &(&(&d - &(&a * &c).mul_pow2(-2)) + &(&a2 * &b).mul_pow2(-4))
            - &(&(&a2 * &a2) * &Rational::from_i64(3)).mul_pow2(-8);
        let shift = Element::Rational(a.mul_pow2(-2));
        let half = Element::Rational(Rational::one().mul_pow2(-1));
        let discriminant = &(&p * &p) - &constant.mul_pow2(2);
        if !linear.is_zero() {
            // (y²+s*y+t)(y²-s*y+u), z=s²:
            // z³+2p*z²+(p²-4r)*z-q²=0, t,u=(p+z ∓ q/s)/2.
            let resolvent = crate::UPoly::new(vec![
                -(&linear * &linear),
                discriminant,
                p.mul_pow2(1),
                Rational::one(),
            ]);
            if !crate::algebraic::rational_root_possible(&resolvent, w.work)? {
                return Ok(None);
            }
            for candidate in crate::algebraic::isolate(&resolvent, false, w.work)? {
                let Some(z) = candidate
                    .value
                    .as_rational()
                    .filter(|z| z.sign() == Sign::Positive)
                else {
                    continue;
                };
                let Some(s) = self.sqrt(Element::Rational(z.clone()), w)? else {
                    continue;
                };
                for reverse in [false, true] {
                    let s = if reverse {
                        Self::neg(&s, w)?
                    } else {
                        s.clone()
                    };
                    let inverse = self.inv(&s, w)?.expect("positive resolvent root");
                    let quotient = self.mul(&Element::Rational(linear.clone()), &inverse, w)?;
                    let sum = self.sub(&Element::Rational(&p + z), &quotient, w)?;
                    let t = self.mul(&sum, &half, w)?;
                    let four_t = self.mul(&t, &Element::Rational(Rational::from_i64(4)), w)?;
                    let disc = self.sub(&Element::Rational(z.clone()), &four_t, w)?;
                    let Some(delta) = self.sqrt(disc, w)? else {
                        continue;
                    };
                    for negative in [true, false] {
                        let delta = if negative {
                            Self::neg(&delta, w)?
                        } else {
                            delta.clone()
                        };
                        let numerator = self.sub(&delta, &s, w)?;
                        let value = self.mul(&numerator, &half, w)?;
                        let value = self.sub(&value, &shift, w)?;
                        if self.matches_root(&value, root, polynomial, w)? {
                            return Ok(Some(value));
                        }
                    }
                }
            }
            return Ok(None);
        }
        let Some(delta) = self.sqrt(Element::Rational(discriminant), w)? else {
            return Ok(None);
        };
        for lower in [true, false] {
            let negative_p = Element::Rational(-&p);
            let numerator = if lower {
                self.sub(&negative_p, &delta, w)?
            } else {
                self.add(&negative_p, &delta, w)?
            };
            let square = self.mul(&numerator, &half, w)?;
            let Some(magnitude) = self.sqrt(square, w)? else {
                continue;
            };
            for negative in [true, false] {
                let value = if negative {
                    Self::neg(&magnitude, w)?
                } else {
                    magnitude.clone()
                };
                let value = self.sub(&value, &shift, w)?;
                if self.matches_root(&value, root, polynomial, w)? {
                    return Ok(Some(value));
                }
            }
        }
        Ok(None)
    }
    fn matches_root(
        &self,
        value: &Element,
        root: &crate::Algebraic,
        polynomial: &crate::UPoly,
        w: &mut Cost<'_>,
    ) -> Result<bool, &'static str> {
        let (lo, hi) = root.isolating_interval();
        let above = self.sub(value, &Element::Rational(lo), w)?;
        let below = self.sub(&Element::Rational(hi), value, w)?;
        if self.sign(&above, w)? != Sign::Positive || self.sign(&below, w)? != Sign::Positive {
            return Ok(false);
        }
        let mut residual = self.zero.clone();
        for coefficient in polynomial.coefficients().iter().rev() {
            residual = self.mul(&residual, value, w)?;
            residual = self.add(&residual, &Element::Rational(coefficient.clone()), w)?;
        }
        Ok(residual.is_zero())
    }
    fn visit(
        &mut self,
        x: &Real,
        w: &mut Cost<'_>,
        cache: &mut HashMap<*const crate::real::Node, Option<Element>>,
    ) -> Result<Option<Element>, &'static str> {
        w.step()?;
        let key = Arc::as_ptr(&x.node);
        if let Some(v) = cache.get(&key) {
            return Ok(v.clone());
        }
        // Only a defined rational cache may hide an expression subtree.
        let result = if x.node.fast_defined
            && let Some(r) = x.rational_ref()
        {
            w.exact(r, r, false)?;
            Some(Element::Rational(r.clone()))
        } else {
            match &x.node.expr {
                Expr::Rational(r) => Some(Element::Rational(r.value().into_owned())),
                Expr::Algebraic(a) => {
                    let p = a.defining_polynomial();
                    if p.degree() == Some(4) {
                        let result = match self.quartic(a, &p, w)? {
                            None if self.field => self.generator(a, w)?,
                            result => result,
                        };
                        cache.insert(key, result.clone());
                        return Ok(result);
                    }
                    if p.degree() != Some(2) {
                        if !self.field {
                            return Ok(None);
                        }
                        let result = self.generator(a, w)?;
                        cache.insert(key, result.clone());
                        return Ok(result);
                    }
                    w.work.poly(&p, &p)?;
                    w.check()?;
                    let c = p.coefficients();
                    let disc = &(&c[1] * &c[1]) - &(&(&c[0] * &c[2]) * &Rational::from_i64(4));
                    let (lo, _) = a.isolating_interval();
                    // At the lower endpoint the polynomial has the opposite
                    // sign to its derivative at the isolated simple root.
                    let lower_sign = w.work.eval_poly(&p, &lo)?.sign();
                    w.check()?;
                    let denominator = c[2].mul_pow2(1);
                    let factor = if lower_sign == Sign::Negative {
                        Rational::one()
                    } else {
                        -Rational::one()
                    };
                    let Some(root) = self.sqrt(Element::Rational(disc), w)? else {
                        return Ok(None);
                    };
                    let scaled = self.mul(&root, &Element::Rational(&factor / &denominator), w)?;
                    Some(self.add(&scaled, &Element::Rational(-&c[1] / denominator), w)?)
                }
                Expr::Coordinate(..) => None,
                Expr::Neg(a) => match self.visit(a, w, cache)? {
                    Some(a) => Some(Self::neg(&a, w)?),
                    None => None,
                },
                Expr::Sqrt(a) => match self.visit(a, w, cache)? {
                    Some(a) => self.sqrt(a, w)?,
                    None => None,
                },
                Expr::Square(a) | Expr::Pow(a, _) => {
                    let Some(mut a) = self.visit(a, w, cache)? else {
                        return Ok(None);
                    };
                    let mut n = match &x.node.expr {
                        Expr::Pow(_, n) => *n,
                        _ => 2,
                    };
                    let mut result = Element::Rational(Rational::one());
                    while n != 0 {
                        if n & 1 != 0 {
                            result = self.mul(&result, &a, w)?;
                        }
                        n >>= 1;
                        if n != 0 {
                            a = self.mul(&a, &a, w)?;
                        }
                    }
                    Some(result)
                }
                Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                    let Some(a) = self.visit(a, w, cache)? else {
                        return Ok(None);
                    };
                    let Some(b) = self.visit(b, w, cache)? else {
                        return Ok(None);
                    };
                    match &x.node.expr {
                        Expr::Add(..) => Some(self.add(&a, &b, w)?),
                        Expr::Sub(..) => Some(self.sub(&a, &b, w)?),
                        Expr::Mul(..) => Some(self.mul(&a, &b, w)?),
                        _ => match self.inv(&b, w)? {
                            Some(inv) => Some(self.mul(&a, &inv, w)?),
                            None => None,
                        },
                    }
                }
            }
        };
        cache.insert(key, result.clone());
        Ok(result)
    }
}

fn has_quartic(x: &Real, w: &mut Cost<'_>) -> Result<bool, &'static str> {
    let mut pending = vec![x];
    let mut seen = std::collections::HashSet::new();
    while let Some(x) = pending.pop() {
        w.step()?;
        if !seen.insert(Arc::as_ptr(&x.node)) || (x.node.fast_defined && x.rational_ref().is_some())
        {
            continue;
        }
        match &x.node.expr {
            Expr::Algebraic(a) if matches!(&a.repr, crate::algebraic::AlgebraicRepr::Root(root) if root.polynomial.degree() == Some(4)) =>
            {
                return Ok(true);
            }
            Expr::Neg(a) | Expr::Sqrt(a) | Expr::Square(a) | Expr::Pow(a, _) => pending.push(a),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                pending.extend([a, b])
            }
            _ => {}
        }
    }
    Ok(false)
}

pub(crate) fn sign(x: &Real, work: &mut Work) -> Result<Option<Sign>, &'static str> {
    // Temporarily narrow the work limit, so every reservation is checked before
    // arithmetic. Restore it even when this attempt declines or hits a deadline.
    let decision_limit = work.policy.max_work;
    let allowance = MAX_WORK.min(decision_limit.saturating_sub(work.used) / 8);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: MAX_STEPS,
    };
    let mut tower = Tower::new(false);
    let attempt = (|| {
        // Polynomial reduction in one quartic generator avoids reconstructing
        // that generator just to evaluate its own defining identities. Pure
        // quadratic-tower inputs still go directly to tower arithmetic.
        if has_quartic(x, &mut cost)?
            && let Some(value) = crate::generator::rational(x, cost.work)?
        {
            return Ok(Some(value.sign()));
        }
        let value = tower.visit(x, &mut cost, &mut HashMap::new())?;
        value.map(|value| tower.sign(&value, &mut cost)).transpose()
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}

/// [`sign`] in a tower over one algebraic generator of any degree, the base
/// field of the module docs. The decider tries this only after its other
/// exact methods decline.
pub(crate) fn field_sign(x: &Real, work: &mut Work) -> Result<Option<Sign>, &'static str> {
    let decision_limit = work.policy.max_work;
    let allowance = FIELD_WORK.min(decision_limit.saturating_sub(work.used) / 2);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: MAX_STEPS,
    };
    let mut tower = Tower::new(true);
    let attempt = (|| {
        let value = tower.visit(x, &mut cost, &mut HashMap::new())?;
        value.map(|value| tower.sign(&value, &mut cost)).transpose()
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}

/// Exact normal forms of `values` in one real quadratic tower, each rebuilt
/// as `a + b * g` over shared generators `g`, every generator the positive
/// square root of a lower radicand. `None` when a value leaves every such
/// tower or the reduction meets its step or work limit. Every result equals
/// its input; later questions walk the small normal form instead of the
/// definition that built the value.
pub(crate) fn normal_forms(
    values: &[Real],
    work: &mut Work,
) -> Result<Option<Vec<Real>>, &'static str> {
    let decision_limit = work.policy.max_work;
    let count = values.len().max(1);
    let allowance = MAX_WORK
        .saturating_mul(count as u64)
        .min(decision_limit.saturating_sub(work.used) / 4);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: MAX_STEPS.saturating_mul(count),
    };
    let mut tower = Tower::new(false);
    let attempt = (|| {
        let mut cache = HashMap::new();
        let mut elements = Vec::with_capacity(values.len());
        for value in values {
            if has_quartic(value, &mut cost)? {
                return Ok(None);
            }
            match tower.visit(value, &mut cost, &mut cache)? {
                Some(element) => elements.push(element),
                None => return Ok(None),
            }
        }
        let mut rebuilt = HashMap::new();
        let mut generators: Vec<Real> = Vec::with_capacity(tower.radicands.len());
        for radicand in &tower.radicands {
            let radicand = expression(radicand, &generators, &mut rebuilt, &mut cost)?;
            generators.push(radicand.sqrt());
        }
        elements
            .iter()
            .map(|element| expression(element, &generators, &mut rebuilt, &mut cost))
            .collect::<Result<Vec<_>, _>>()
            .map(Some)
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}

/// One tower element as an expression over `generators`, sharing the
/// expression of every coefficient pair already rebuilt.
fn expression(
    element: &Element,
    generators: &[Real],
    rebuilt: &mut HashMap<*const (Element, Element), Real>,
    w: &mut Cost<'_>,
) -> Result<Real, &'static str> {
    w.step()?;
    Ok(match element {
        Element::Rational(value) => Real::from_rational(value.clone()),
        // A tower without a base field has no such element.
        Element::Field(_) => return Err(LIMIT),
        Element::Pair {
            level,
            coefficients,
        } => {
            let key = Arc::as_ptr(coefficients);
            if let Some(value) = rebuilt.get(&key) {
                return Ok(value.clone());
            }
            let (a, b) = &**coefficients;
            let generator = &generators[level - 1];
            let term = match b {
                Element::Rational(one) if *one == Rational::one() => generator.clone(),
                _ => &expression(b, generators, rebuilt, w)? * generator,
            };
            let value = if a.is_zero() {
                term
            } else {
                &expression(a, generators, rebuilt, w)? + &term
            };
            rebuilt.insert(key, value.clone());
            value
        }
    })
}

/// Optional rational projection of a defined expression, not a nonrationality test.
pub(crate) fn rational(x: &Real, work: &mut Work) -> Result<Option<Rational>, &'static str> {
    let decision_limit = work.policy.max_work;
    let allowance = MAX_WORK.min(decision_limit.saturating_sub(work.used) / 8);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: MAX_STEPS,
    };
    let mut tower = Tower::new(false);
    let attempt = (|| {
        if has_quartic(x, &mut cost)?
            && let Some(value) = crate::generator::rational(x, cost.work)?
        {
            return Ok(Some(value));
        }
        Ok(match tower.visit(x, &mut cost, &mut HashMap::new())? {
            Some(Element::Rational(value)) => Some(value),
            _ => None,
        })
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}

/// One square rational system, with an enclosure of each tower generator.
pub(crate) type RootSystem = (Vec<MPoly>, Vec<Ball>);

/// Polynomials as one square rational system: their own variables first, then
/// each tower generator fixed by its square, with the enclosures that pick the
/// positive values. `None` means a coefficient leaves one quadratic tower.
pub(crate) fn root_system(
    polynomials: &[RealPoly],
    precision: u32,
    work: &mut Work,
) -> Result<Option<RootSystem>, &'static str> {
    let decision_limit = work.policy.max_work;
    let allowance = MAX_WORK.min(decision_limit.saturating_sub(work.used) / 8);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: MAX_STEPS,
    };
    let mut tower = Tower::new(false);
    let attempt = (|| {
        let mut cache = HashMap::new();
        let mut lowered = Vec::with_capacity(polynomials.len());
        for polynomial in polynomials {
            let mut terms = Vec::new();
            for (monomial, coefficient) in polynomial.terms() {
                let Some(value) = tower.visit(&coefficient, &mut cost, &mut cache)? else {
                    return Ok(None);
                };
                terms.push((monomial, value));
            }
            lowered.push(terms);
        }
        // Level one is the first generator, so the base is one short of it.
        let base = polynomials.len() - 1;
        let nvars = polynomials.len() + tower.radicands.len();
        let mut equations = Vec::with_capacity(nvars);
        for terms in lowered {
            let mut equation = MPoly::zero(nvars);
            for (monomial, value) in terms {
                let mut exponents = monomial.exponents().to_vec();
                exponents.resize(nvars, 0);
                let power = MPoly::from_terms(nvars, vec![(exponents, Rational::one())]);
                let value = value.polynomial(base, nvars, &mut cost)?;
                cost.work.mpoly(&value, &power)?;
                equation = &equation + &(&value * &power);
            }
            equations.push(equation);
        }
        let mut generators: Vec<Ball> = Vec::with_capacity(tower.radicands.len());
        for (index, radicand) in tower.radicands.iter().enumerate() {
            let generator = MPoly::var(nvars, base + index + 1);
            let radicand_polynomial = radicand.polynomial(base, nvars, &mut cost)?;
            equations.push(&(&generator * &generator) - &radicand_polynomial);
            let Some(value) = radicand.enclosure(&generators, precision).sqrt() else {
                return Ok(None);
            };
            generators.push(value);
        }
        Ok(Some((equations, generators)))
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}

/// A univariate polynomial over one real quadratic tower, ready for exact root
/// tests.
pub(crate) struct PolySplit {
    /// The rational norm. It is a multiple of the polynomial, so its real
    /// roots hold every real root of the polynomial.
    pub(crate) norm: crate::UPoly,
    /// Decides the polynomial's sign at any real number.
    pub(crate) sign: SignTree,
}

/// The sign of `A + sqrt(r) B` from the signs of `A`, `B` and `A^2 - r B^2`,
/// one generator at a time, down to rational polynomials. Every generator is
/// positive, so the sign is exact: when `A` and `B` differ in sign, the norm
/// says which part is larger.
pub(crate) enum SignTree {
    Rational(crate::UPoly),
    Pair(Box<[SignTree; 3]>),
}

impl Tower {
    fn poly_mul(
        &self,
        x: &[Element],
        y: &[Element],
        w: &mut Cost<'_>,
    ) -> Result<Vec<Element>, &'static str> {
        if x.is_empty() || y.is_empty() {
            return Ok(Vec::new());
        }
        let mut product = vec![self.zero.clone(); x.len() + y.len() - 1];
        for (i, a) in x.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in y.iter().enumerate() {
                let term = self.mul(a, b, w)?;
                product[i + j] = self.add(&product[i + j], &term, w)?;
            }
        }
        Ok(product)
    }
    // The coefficients of `A` and `B` in `A + sqrt(r) B` for the generator at `level`.
    fn poly_parts(&self, poly: &[Element], level: usize) -> [Vec<Element>; 2] {
        let mut a = Vec::with_capacity(poly.len());
        let mut b = Vec::with_capacity(poly.len());
        for coefficient in poly {
            let (x, y) = coefficient.split(level, &self.zero);
            a.push(x.clone());
            b.push(y.clone());
        }
        [trimmed(a), trimmed(b)]
    }
    fn poly_norm(
        &self,
        level: usize,
        a: &[Element],
        b: &[Element],
        w: &mut Cost<'_>,
    ) -> Result<Vec<Element>, &'static str> {
        let aa = self.poly_mul(a, a, w)?;
        let bb = self.poly_mul(b, b, w)?;
        let mut norm = vec![self.zero.clone(); aa.len().max(bb.len())];
        for (i, value) in aa.into_iter().enumerate() {
            norm[i] = value;
        }
        for (i, value) in bb.iter().enumerate() {
            let scaled = self.mul(value, &self.radicands[level - 1], w)?;
            norm[i] = self.sub(&norm[i], &scaled, w)?;
        }
        Ok(trimmed(norm))
    }
    fn rational_poly(poly: &[Element]) -> crate::UPoly {
        crate::UPoly::new(
            poly.iter()
                .map(|value| match value {
                    Element::Rational(r) => r.clone(),
                    Element::Field(_) | Element::Pair { .. } => {
                        unreachable!("a rational level holds rationals")
                    }
                })
                .collect(),
        )
    }
    fn sign_tree(
        &self,
        poly: &[Element],
        level: usize,
        w: &mut Cost<'_>,
    ) -> Result<SignTree, &'static str> {
        w.step()?;
        if level == 0 {
            return Ok(SignTree::Rational(Self::rational_poly(poly)));
        }
        let [a, b] = self.poly_parts(poly, level);
        if b.is_empty() {
            return self.sign_tree(&a, level - 1, w);
        }
        let norm = self.poly_norm(level, &a, &b, w)?;
        Ok(SignTree::Pair(Box::new([
            self.sign_tree(&a, level - 1, w)?,
            self.sign_tree(&b, level - 1, w)?,
            self.sign_tree(&norm, level - 1, w)?,
        ])))
    }
    fn rational_norm(
        &self,
        poly: &[Element],
        level: usize,
        w: &mut Cost<'_>,
    ) -> Result<crate::UPoly, &'static str> {
        let mut poly = poly.to_vec();
        for level in (1..=level).rev() {
            w.step()?;
            let [a, b] = self.poly_parts(&poly, level);
            poly = if b.is_empty() {
                a
            } else {
                self.poly_norm(level, &a, &b, w)?
            };
        }
        Ok(Self::rational_poly(&poly))
    }
}

fn trimmed(mut poly: Vec<Element>) -> Vec<Element> {
    while poly.last().is_some_and(Element::is_zero) {
        poly.pop();
    }
    poly
}

// The norm's degree doubles with each generator, so a split gets more room than
// one sign decision.
const SPLIT_STEPS: usize = 4_000_000;
const SPLIT_WORK: u64 = 40_000_000;

/// The [`PolySplit`] of a univariate polynomial whose coefficients all lie in
/// one real quadratic tower, or `None` when one leaves every such tower. The
/// caller must establish the coefficients' definedness first, as for [`sign`].
pub(crate) fn poly_split(
    polynomial: &RealPoly,
    work: &mut Work,
) -> Result<Option<PolySplit>, &'static str> {
    let decision_limit = work.policy.max_work;
    let allowance = SPLIT_WORK.min(decision_limit.saturating_sub(work.used) / 8);
    work.policy.max_work = work.used + allowance;
    let mut cost = Cost {
        work,
        steps: 0,
        limit: SPLIT_STEPS,
    };
    let mut tower = Tower::new(false);
    let attempt = (|| {
        let mut cache = HashMap::new();
        let mut poly = Vec::new();
        for (monomial, coefficient) in polynomial.terms() {
            let Some(value) = tower.visit(&coefficient, &mut cost, &mut cache)? else {
                return Ok(None);
            };
            let power = monomial.exponents()[0] as usize;
            if poly.len() <= power {
                poly.resize(power + 1, tower.zero.clone());
            }
            poly[power] = value;
        }
        let poly = trimmed(poly);
        let level = tower.radicands.len();
        let norm = tower.rational_norm(&poly, level, &mut cost)?;
        let sign = tower.sign_tree(&poly, level, &mut cost)?;
        Ok(Some(PolySplit { norm, sign }))
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Err(LIMIT | "numbers.budget-exhausted") => Ok(None),
        other => other,
    }
}
