//! Exact signs over algebraic number fields, with modular zero tests.
//!
//! An expression over rationals, real algebraic roots of any degree and
//! square roots is computed in a tower of quadratic extensions over the base
//! ring `B = Q[t_1, ..., t_m]/(P_1(t_1), ..., P_m(t_m))`, one generator per
//! distinct algebraic leaf with its defining polynomial. As in `tower.rs`,
//! the sign of `a + b sqrt(r)` comes from the signs of `a`, `b` and the norm
//! `a^2 - b^2 r`, so every sign is the sign at the real square roots, even
//! when a radicand is a square of the field below. When every base
//! coefficient of a tower element is zero, the element is zero for every
//! choice of square roots, and no norm is needed.
//!
//! Base elements are never expanded into coefficients, whose size grows with
//! every product. Each is a node of a straight-line program over the
//! generators and rationals. A ball enclosure at 64 bits settles most signs.
//! Otherwise the zero test reduces the program modulo primes below 2^62
//! (`modular.rs`), and a height bound says how many primes prove a zero.
//!
//! Reduction modulo a prime `p` that divides no leading coefficient and no
//! denominator, and leaves every divisor a unit, is a ring homomorphism from
//! `B (x) Z_(p)`; a unit modulo `p` is a unit there, by Nakayama's lemma. So
//! a zero residue puts the value in `p (B (x) Z_(p))`: in every residue field
//! `K` of `B` it has `|x|_v <= |p|_v = 1/p` at every place `v` over `p`. Their
//! local degrees add up to `[K:Q]`, so by the product formula a nonzero `x`
//! has `[K:Q] h(x) >= [K:Q] sum log2 p` over the primes whose residue is zero,
//! `h` being the absolute logarithmic Weil height in bits (Bombieri and
//! Gubler, Heights in Diophantine Geometry, 1.5). Zero residues modulo
//! distinct primes with `sum floor(log2 p) > h(x)` therefore make `x` zero in
//! every residue field, and so at the real roots, which map into one of
//! them. The degree cancels because the whole prime `p` divides the value,
//! not one prime ideal over it. Any upper bound on `h` serves; each node
//! takes the smallest of three, each for the node's value or numerator
//! divided by an exact rational scale `s`, with `p` dividing no part of `s`:
//!
//! - The height rules of `height.rs`: `h(x +- y) <= h(x) + h(y) + 1` and
//!   `h(xy), h(x/y) <= h(x) + h(y)`, with rational scales taken out first and
//!   `h(theta) <= L_l` for every root `theta` of `P_l` (`leaf_height`).
//! - The same rules for the node's numerator `N`, the value times the
//!   numerators of the divisors it went through, which are units wherever the
//!   program reduces, so `N` and the value have the same zero residues. A
//!   shared denominator then counts once, not at every use.
//! - An archimedean bound for `N`, which has no divisions: with integral
//!   scales `s_l` (each `s_l theta` an algebraic integer), a common
//!   denominator `delta` and degrees `e_l`, `delta prod s_l^(e_l) N / s` is an
//!   algebraic integer, whose height is at most the logarithm of its largest
//!   conjugate. That is bounded with every root inside the disc of radius
//!   `R_l`, where sums cost one bit over the larger term.
//!
//! A residue that is a unit modulo `p` is a unit of `B (x) Z_(p)`, so the
//! value is nonzero in every residue field; with one generator this is
//! `gcd(residue, P mod p) = 1`. A nonzero value's sign then comes from ball
//! refinement of its program. A defining polynomial that is not irreducible
//! can leave a value zero at the real root but nonzero at another root; the
//! method then finds no unit and declines, as it does at any limit.

use crate::{
    Ball, Integer, Rational, Real, Sign, StrictSign,
    algebraic::{Algebraic, AlgebraicRepr},
    decider::Work,
    modular::{Algebra, Field},
    real::Expr,
};
use std::{collections::HashMap, rc::Rc};

const LIMIT: &str = "number-field-limit";
/// Largest residue ring, the product of the generators' degrees.
const MAX_SIZE: usize = 64;
const MAX_LEVELS: usize = 8;
const MAX_OPS: usize = 100_000;
/// Primes a single zero test may use, about 62,000 bits of height bound.
const MAX_PRIMES: usize = 1024;
/// Unusable primes, or residues that are neither zero nor units, tolerated
/// in one test before the method declines.
const MAX_SKIPPED: usize = 8;
// The decider tries this method only after its other exact methods declined,
// where refinement of a high-degree root is the alternative.
const MAX_WORK: u64 = 16_000_000;
/// Every prime is above 2^61.
const PRIME_BITS: u64 = 61;
/// Precision at which the sign of a proven nonzero base element is left to
/// the decider's own refinement of the whole expression.
const MAX_BALL_BITS: u32 = 1024;
/// Graeffe root-squaring rounds before Fujiwara's bound in `radius`.
const GRAEFFE_ROUNDS: u32 = 4;

#[derive(Clone)]
enum Op {
    Rational(Rational),
    Generator(usize),
    Add(usize, usize),
    Sub(usize, usize),
    Mul(usize, usize),
    Div(usize, usize),
    Neg(usize),
}

/// A height summary of a value `beta = scale gamma`:
/// `h(gamma) <= sum_l leaves[l] h(alpha_l) + bits`.
#[derive(Clone)]
struct Summary {
    leaves: Vec<u64>,
    bits: u64,
    scale: Rational,
}

/// A node's value as `N / prod_f N_f^e` over the numerators `N_f` of the
/// divisors it went through, which are nonzero at the real roots, with
/// common factors cancelled. A zero residue of the node, with every divisor
/// a unit, is a zero residue of `N`, so the numerator's summary bounds the
/// zero test too: shared denominators are counted once, not at every use.
#[derive(Clone)]
struct Fraction {
    numerator: Summary,
    size: Size,
    /// Sorted divisor nodes and their exponents.
    factors: Vec<(usize, u32)>,
}

/// An archimedean summary of a division-free numerator `N = scale gamma`:
/// `delta prod_l s_l^(degrees[l]) gamma` is an algebraic integer, with `s_l`
/// the generators' integral scales, and each of its conjugates has modulus at
/// most `delta prod_l s_l^(degrees[l]) 2^(magnitude / 64)`. Its height is at
/// most the logarithm of that, because only the archimedean places of an
/// algebraic integer count. Sums cost one bit over the larger term rather
/// than both terms' heights.
#[derive(Clone)]
struct Size {
    delta: Integer,
    degrees: Vec<u32>,
    magnitude: i64,
}

/// An upper bound on `log2 |r|` in 64ths of a bit, for a nonzero rational.
fn log_magnitude(r: &Rational) -> i64 {
    // |r| < 2^bitlen(num) / 2^(bitlen(den) - 1).
    (r.numerator().bit_length() as i64 - r.denominator().bit_length() as i64 + 1) * 64
}

fn rational_bits(r: &Rational) -> u64 {
    if r.is_zero() || (r.numerator().bit_length() == 1 && r.denominator().bit_length() == 1) {
        return 0;
    }
    r.numerator().bit_length().max(r.denominator().bit_length())
}

struct Generator {
    value: Algebraic,
    /// Primitive integer coefficients, lowest first.
    polynomial: Vec<Integer>,
    /// An upper bound on the height of each root, in 64ths of a bit.
    height: u64,
    /// `log2 s` for a scale `s` that makes `s theta` an algebraic integer at
    /// every root `theta`, rounded up, in 64ths of a bit.
    scale: i64,
    /// `log2 R` for a bound `R` on the modulus of every root, rounded up, in
    /// 64ths of a bit.
    radius: i64,
}

/// A base element's residues modulo one prime, computed on demand.
struct Reduction {
    algebra: Algebra,
    /// Inverses of divisor nodes, which several quotients may share.
    inverses: HashMap<usize, Option<Rc<Vec<u64>>>>,
    /// `None` until computed; `Some(None)` where this prime cannot reduce
    /// the node (a denominator or a non-unit divisor).
    residues: Vec<Option<Option<Rc<Vec<u64>>>>>,
}

/// The `b` of a radicand `b^2`, through added or subtracted exact zeros
/// and factors of exactly one.
fn square_base(mut a: &Real) -> Option<&Real> {
    let is = |r: &Real, value: i64| {
        r.rational_ref()
            .is_some_and(|q| *q == Rational::from_i64(value))
    };
    loop {
        a = match &a.node.expr {
            Expr::Square(b) | Expr::Pow(b, 2) => return Some(b),
            Expr::Mul(b, c) if std::sync::Arc::ptr_eq(&b.node, &c.node) => return Some(b),
            Expr::Add(u, v) | Expr::Sub(u, v) if is(v, 0) => u,
            Expr::Add(u, v) if is(u, 0) => v,
            Expr::Mul(u, v) | Expr::Div(u, v) if is(v, 1) => u,
            Expr::Mul(u, v) if is(u, 1) => v,
            _ => return None,
        };
    }
}

/// Combines two sorted factor lists entry by entry, dropping zero exponents;
/// a factor missing from one list has exponent zero there.
fn merge(x: &[(usize, u32)], y: &[(usize, u32)], f: impl Fn(u32, u32) -> u32) -> Vec<(usize, u32)> {
    let (mut i, mut j) = (0, 0);
    let mut out = Vec::with_capacity(x.len().max(y.len()));
    while i < x.len() || j < y.len() {
        let (key, p, q) = match (x.get(i), y.get(j)) {
            (Some(a), Some(b)) if a.0 == b.0 => {
                i += 1;
                j += 1;
                (a.0, a.1, b.1)
            }
            (Some(a), Some(b)) if a.0 < b.0 => {
                i += 1;
                (a.0, a.1, 0)
            }
            (Some(a), None) => {
                i += 1;
                (a.0, a.1, 0)
            }
            (_, Some(b)) => {
                j += 1;
                (b.0, 0, b.1)
            }
            (None, None) => unreachable!(),
        };
        let e = f(p, q);
        if e != 0 {
            out.push((key, e));
        }
    }
    out
}

fn strict(s: StrictSign) -> Sign {
    if s == StrictSign::Positive {
        Sign::Positive
    } else {
        Sign::Negative
    }
}

fn operands(op: &Op) -> Vec<usize> {
    match op {
        Op::Rational(_) | Op::Generator(_) => Vec::new(),
        Op::Neg(a) => vec![*a],
        Op::Add(a, b) | Op::Sub(a, b) | Op::Mul(a, b) | Op::Div(a, b) => vec![*a, *b],
    }
}

/// The base ring's straight-line program and what is known about its nodes.
struct Program {
    generators: Vec<Generator>,
    ops: Vec<Op>,
    /// Existing nodes by operation and operands, so a repeated operation
    /// reuses its node.
    known: HashMap<(u8, usize, usize), usize>,
    summaries: Vec<Summary>,
    fractions: Vec<Fraction>,
    /// Per prime index; `None` until made, `Some(None)` for a prime that
    /// divides a leading coefficient.
    reductions: Vec<Option<Option<Reduction>>>,
    /// Ball enclosures per working precision.
    balls: HashMap<u32, Vec<Option<Option<Ball>>>>,
    signs: HashMap<usize, Sign>,
}

#[derive(Clone)]
enum E {
    Zero,
    Base(usize),
    /// `a + b z_level`, with `a` and `b` below `level`.
    Pair(usize, Rc<(E, E)>),
}

impl E {
    fn level(&self) -> usize {
        match self {
            Self::Zero | Self::Base(_) => 0,
            Self::Pair(level, _) => *level,
        }
    }
    fn split(&self, level: usize) -> (E, E) {
        match self {
            Self::Pair(l, pair) if *l == level => (pair.0.clone(), pair.1.clone()),
            _ => (self.clone(), Self::Zero),
        }
    }
    fn pair(level: usize, a: E, b: E) -> E {
        if matches!(b, Self::Zero) {
            a
        } else {
            Self::Pair(level, Rc::new((a, b)))
        }
    }
}

struct Tower {
    program: Program,
    radicands: Vec<E>,
    radicand_zero: Vec<Option<bool>>,
    signs: HashMap<*const (E, E), Sign>,
    /// Enclosures at the real square roots, at 64 bits.
    balls: HashMap<*const (E, E), Option<Ball>>,
}

impl Program {
    fn push(&mut self, op: Op, summary: Summary, w: &mut Work) -> Result<E, &'static str> {
        let key = match op {
            Op::Add(a, b) => Some((0, a.min(b), a.max(b))),
            Op::Sub(a, b) => Some((1, a, b)),
            Op::Mul(a, b) => Some((2, a.min(b), a.max(b))),
            Op::Div(a, b) => Some((3, a, b)),
            Op::Neg(a) => Some((4, a, a)),
            Op::Rational(_) | Op::Generator(_) => None,
        };
        if let Some(key) = key
            && let Some(i) = self.known.get(&key)
        {
            return Ok(E::Base(*i));
        }
        if self.ops.len() >= MAX_OPS {
            return Err(LIMIT);
        }
        w.charge(1)?;
        if let Some(key) = key {
            self.known.insert(key, self.ops.len());
        }
        let fraction = self.fraction(&op, &summary, w)?;
        self.ops.push(op);
        self.summaries.push(summary);
        self.fractions.push(fraction);
        Ok(E::Base(self.ops.len() - 1))
    }
    /// `N` times the numerators of `factors`.
    fn times(
        &self,
        n: &Summary,
        factors: &[(usize, u32)],
        w: &mut Work,
    ) -> Result<Summary, &'static str> {
        let mut out = n.clone();
        for (f, e) in factors {
            let g = &self.fractions[*f].numerator;
            for (l, slot) in g.leaves.iter().enumerate() {
                if out.leaves.len() <= l {
                    out.leaves.resize(l + 1, 0);
                }
                out.leaves[l] = out.leaves[l].saturating_add(slot.saturating_mul(u64::from(*e)));
            }
            out.bits = out
                .bits
                .saturating_add(g.bits.saturating_mul(u64::from(*e)));
            for _ in 0..*e {
                w.exact(&out.scale, &g.scale, true)?;
                out.scale = &out.scale * &g.scale;
            }
        }
        Ok(out)
    }
    fn size_mul(&self, a: &Size, b: &Size, w: &mut Work) -> Result<Size, &'static str> {
        let limbs = Field::integer_limbs(&a.delta) * Field::integer_limbs(&b.delta);
        w.charge(limbs)?;
        let mut degrees = vec![0; a.degrees.len().max(b.degrees.len())];
        for (l, slot) in degrees.iter_mut().enumerate() {
            *slot = a.degrees.get(l).copied().unwrap_or(0) + b.degrees.get(l).copied().unwrap_or(0);
        }
        Ok(Size {
            delta: a.delta.mul(&b.delta),
            degrees,
            magnitude: a.magnitude.saturating_add(b.magnitude),
        })
    }
    /// The size of `gamma_a + ratio gamma_b`.
    fn size_add(
        &self,
        a: &Size,
        b: &Size,
        ratio: &Rational,
        w: &mut Work,
    ) -> Result<Size, &'static str> {
        // lcm(delta_a, den(ratio) delta_b) clears both terms' denominators.
        let other = ratio.denominator().mul(&b.delta);
        let limbs = Field::integer_limbs(&a.delta).max(Field::integer_limbs(&other));
        w.charge(limbs * limbs * 4)?;
        let gcd = a.delta.gcd(&other);
        let delta = a
            .delta
            .mul(&other)
            .div_rem_floor(&gcd)
            .ok_or(LIMIT)?
            .0
            .abs();
        let mut degrees = vec![0; a.degrees.len().max(b.degrees.len())];
        for (l, slot) in degrees.iter_mut().enumerate() {
            *slot = a
                .degrees
                .get(l)
                .copied()
                .unwrap_or(0)
                .max(b.degrees.get(l).copied().unwrap_or(0));
        }
        let second = if ratio.is_zero() {
            i64::MIN / 4
        } else {
            log_magnitude(ratio).saturating_add(b.magnitude)
        };
        Ok(Size {
            delta,
            degrees,
            magnitude: a.magnitude.max(second).saturating_add(64),
        })
    }
    /// `N`'s size times the numerators of `factors`.
    fn size_times(
        &self,
        n: &Size,
        factors: &[(usize, u32)],
        w: &mut Work,
    ) -> Result<Size, &'static str> {
        let mut out = n.clone();
        for (f, e) in factors {
            for _ in 0..*e {
                out = self.size_mul(&out, &self.fractions[*f].size, w)?;
            }
        }
        Ok(out)
    }
    fn fraction(&self, op: &Op, summary: &Summary, w: &mut Work) -> Result<Fraction, &'static str> {
        let unit = Size {
            delta: Integer::one(),
            degrees: Vec::new(),
            magnitude: 0,
        };
        Ok(match op {
            Op::Rational(_) => Fraction {
                numerator: summary.clone(),
                size: unit,
                factors: Vec::new(),
            },
            Op::Generator(g) => {
                let mut degrees = vec![0; self.generators.len()];
                degrees[*g] = 1;
                Fraction {
                    numerator: summary.clone(),
                    size: Size {
                        delta: Integer::one(),
                        degrees,
                        magnitude: self.generators[*g].radius,
                    },
                    factors: Vec::new(),
                }
            }
            Op::Neg(a) => {
                let mut f = self.fractions[*a].clone();
                f.numerator.scale = -&f.numerator.scale;
                f
            }
            Op::Mul(a, b) => {
                let (x, y) = (&self.fractions[*a], &self.fractions[*b]);
                w.exact(&x.numerator.scale, &y.numerator.scale, true)?;
                let numerator = Summary {
                    leaves: self.leaves(&x.numerator, &y.numerator),
                    bits: x.numerator.bits.saturating_add(y.numerator.bits),
                    scale: &x.numerator.scale * &y.numerator.scale,
                };
                Fraction {
                    numerator,
                    size: self.size_mul(&x.size, &y.size, w)?,
                    factors: merge(&x.factors, &y.factors, |p, q| p + q),
                }
            }
            Op::Div(a, b) => {
                // (N_a / D_a) / (N_b / D_b) = N_a (D_b / C) / ((D_a / C) N_b).
                let (x, y) = (&self.fractions[*a], &self.fractions[*b]);
                let common = merge(&x.factors, &y.factors, u32::min);
                let extra = merge(&y.factors, &common, |p, q| p - q);
                let numerator = self.times(&x.numerator, &extra, w)?;
                let size = self.size_times(&x.size, &extra, w)?;
                let rest = merge(&x.factors, &common, |p, q| p - q);
                Fraction {
                    numerator,
                    size,
                    factors: merge(&rest, &[(*b, 1)], |p, q| p + q),
                }
            }
            Op::Add(a, b) | Op::Sub(a, b) => {
                let (x, y) = (&self.fractions[*a], &self.fractions[*b]);
                let all = merge(&x.factors, &y.factors, u32::max);
                let (more_x, more_y) = (
                    merge(&all, &x.factors, |p, q| p - q),
                    merge(&all, &y.factors, |p, q| p - q),
                );
                let first = self.times(&x.numerator, &more_x, w)?;
                let second = self.times(&y.numerator, &more_y, w)?;
                w.exact(&first.scale, &second.scale, true)?;
                let ratio = &second.scale / &first.scale;
                let size = self.size_add(
                    &self.size_times(&x.size, &more_x, w)?,
                    &self.size_times(&y.size, &more_y, w)?,
                    &ratio,
                    w,
                )?;
                let numerator = Summary {
                    leaves: self.leaves(&first, &second),
                    bits: first
                        .bits
                        .saturating_add(second.bits)
                        .saturating_add(rational_bits(&ratio))
                        .saturating_add(1),
                    scale: first.scale,
                };
                Fraction {
                    numerator,
                    size,
                    factors: all,
                }
            }
        })
    }
    /// The archimedean bound of a `Size` in bits, rounded up.
    fn size_bound(&self, s: &Size) -> u64 {
        let mut total = s.delta.bit_length() as i64 * 64;
        for (l, g) in self.generators.iter().enumerate() {
            total = total.saturating_add(
                i64::from(s.degrees.get(l).copied().unwrap_or(0)).saturating_mul(g.scale),
            );
        }
        total = total.saturating_add(s.magnitude);
        u64::try_from(total.max(0)).unwrap_or(u64::MAX).div_ceil(64)
    }
    fn rational(&mut self, r: Rational, w: &mut Work) -> Result<E, &'static str> {
        if r.is_zero() {
            return Ok(E::Zero);
        }
        let summary = Summary {
            leaves: vec![0; self.generators.len()],
            bits: 0,
            scale: r.clone(),
        };
        self.push(Op::Rational(r), summary, w)
    }
    fn constant(&self, i: usize) -> Option<&Rational> {
        match &self.ops[i] {
            Op::Rational(r) => Some(r),
            _ => None,
        }
    }
    fn leaves(&self, a: &Summary, b: &Summary) -> Vec<u64> {
        let mut leaves = vec![0; self.generators.len()];
        for (l, slot) in leaves.iter_mut().enumerate() {
            *slot = a.leaves.get(l).copied().unwrap_or(0) + b.leaves.get(l).copied().unwrap_or(0);
        }
        leaves
    }
    fn add(&mut self, i: usize, j: usize, subtract: bool, w: &mut Work) -> Result<E, &'static str> {
        if subtract && i == j {
            return Ok(E::Zero);
        }
        if let (Some(a), Some(b)) = (self.constant(i), self.constant(j)) {
            w.exact(a, b, false)?;
            let r = if subtract { a - b } else { a + b };
            return self.rational(r, w);
        }
        let (a, b) = (&self.summaries[i], &self.summaries[j]);
        w.exact(&a.scale, &b.scale, true)?;
        let ratio = &b.scale / &a.scale;
        let summary = Summary {
            leaves: self.leaves(a, b),
            bits: a.bits + b.bits + rational_bits(&ratio) + 1,
            scale: a.scale.clone(),
        };
        let op = if subtract {
            Op::Sub(i, j)
        } else {
            Op::Add(i, j)
        };
        self.push(op, summary, w)
    }
    fn mul(&mut self, i: usize, j: usize, w: &mut Work) -> Result<E, &'static str> {
        if let (Some(a), Some(b)) = (self.constant(i), self.constant(j)) {
            w.exact(a, b, true)?;
            let r = a * b;
            return self.rational(r, w);
        }
        let one = Rational::one();
        if self.constant(i) == Some(&one) {
            return Ok(E::Base(j));
        }
        if self.constant(j) == Some(&one) {
            return Ok(E::Base(i));
        }
        let (a, b) = (&self.summaries[i], &self.summaries[j]);
        w.exact(&a.scale, &b.scale, true)?;
        let summary = Summary {
            leaves: self.leaves(a, b),
            bits: a.bits + b.bits,
            scale: &a.scale * &b.scale,
        };
        self.push(Op::Mul(i, j), summary, w)
    }
    fn div(&mut self, i: usize, j: usize, w: &mut Work) -> Result<E, &'static str> {
        if let (Some(a), Some(b)) = (self.constant(i), self.constant(j)) {
            w.exact(a, b, true)?;
            let r = a / b;
            return self.rational(r, w);
        }
        if self.constant(j) == Some(&Rational::one()) {
            return Ok(E::Base(i));
        }
        let (a, b) = (&self.summaries[i], &self.summaries[j]);
        w.exact(&a.scale, &b.scale, true)?;
        let summary = Summary {
            leaves: self.leaves(a, b),
            bits: a.bits + b.bits,
            scale: &a.scale / &b.scale,
        };
        self.push(Op::Div(i, j), summary, w)
    }
    fn neg(&mut self, i: usize, w: &mut Work) -> Result<E, &'static str> {
        if let Some(r) = self.constant(i) {
            let r = -r;
            return self.rational(r, w);
        }
        let a = &self.summaries[i];
        let summary = Summary {
            leaves: a.leaves.clone(),
            bits: a.bits,
            scale: -&a.scale,
        };
        self.push(Op::Neg(i), summary, w)
    }

    /// The base element for an algebraic root, adopting it as a generator
    /// unless it is the root of one already: the same polynomial with one
    /// isolating interval inside the other, which holds a single root.
    fn generator(&mut self, a: &Algebraic, w: &mut Work) -> Result<E, &'static str> {
        let AlgebraicRepr::Root(root) = &a.repr else {
            unreachable!("rational leaves are rational constants");
        };
        for (index, g) in self.generators.iter().enumerate() {
            let AlgebraicRepr::Root(known) = &g.value.repr else {
                continue;
            };
            if crate::generator::same(&g.value, a)
                || (known.polynomial == root.polynomial
                    && ((known.lo <= root.lo && root.hi <= known.hi)
                        || (root.lo <= known.lo && known.hi <= root.hi)))
            {
                return self.generator_node(index, w);
            }
        }
        let p = &root.polynomial;
        let degree = p.degree().ok_or(LIMIT)?;
        if degree == 0 {
            return Err(LIMIT);
        }
        let size: usize = self
            .generators
            .iter()
            .map(|g| g.polynomial.len() - 1)
            .product();
        if size.saturating_mul(degree) > MAX_SIZE {
            return Err(LIMIT);
        }
        w.poly(p, p)?;
        let polynomial = p.primitive_integer_checked(&|| w.check_deadline())?;
        let (height, scale, radius) = leaf_height(&polynomial, w)?;
        self.generators.push(Generator {
            value: a.clone(),
            polynomial,
            height,
            scale,
            radius,
        });
        // Earlier summaries have no entry for the new generator; `leaves`
        // reads a missing entry as zero.
        self.reductions.clear();
        self.generator_node(self.generators.len() - 1, w)
    }
    fn generator_node(&mut self, index: usize, w: &mut Work) -> Result<E, &'static str> {
        if let Some(i) = self
            .ops
            .iter()
            .position(|op| matches!(op, Op::Generator(g) if *g == index))
        {
            return Ok(E::Base(i));
        }
        let mut leaves = vec![0; self.generators.len()];
        leaves[index] = 1;
        let summary = Summary {
            leaves,
            bits: 0,
            scale: Rational::one(),
        };
        self.push(Op::Generator(index), summary, w)
    }

    /// The bound `H` of the module docs for a summary, rounded up.
    fn bound(&self, s: &Summary) -> u64 {
        let mut total = u128::from(s.bits) << 6;
        for (l, g) in self.generators.iter().enumerate() {
            let n = u128::from(s.leaves.get(l).copied().unwrap_or(0));
            total = total.saturating_add(n.saturating_mul(u128::from(g.height)));
        }
        u64::try_from(total.div_ceil(64)).unwrap_or(u64::MAX)
    }

    fn reduction(&mut self, k: usize, w: &mut Work) -> Result<(), &'static str> {
        if self.reductions.len() <= k {
            self.reductions.resize_with(k + 1, || None);
        }
        if self.reductions[k].is_none() {
            let field = Field::new(crate::modular::prime(k));
            let polynomials: Vec<Vec<Integer>> = self
                .generators
                .iter()
                .map(|g| g.polynomial.clone())
                .collect();
            let limbs: u64 = polynomials.iter().flatten().map(Field::integer_limbs).sum();
            w.charge(limbs + 128 * polynomials.len() as u64)?;
            self.reductions[k] = Some(Algebra::new(field, &polynomials).map(|algebra| Reduction {
                algebra,
                inverses: HashMap::new(),
                residues: Vec::new(),
            }));
        }
        Ok(())
    }

    /// Node `i`'s residue modulo the `k`-th prime; `None` when that prime
    /// cannot reduce it.
    fn residue(
        &mut self,
        k: usize,
        i: usize,
        w: &mut Work,
    ) -> Result<Option<Rc<Vec<u64>>>, &'static str> {
        self.reduction(k, w)?;
        let ops = &self.ops;
        let Some(Some(Some(reduction))) = self.reductions.get_mut(k) else {
            return Ok(None);
        };
        if reduction.residues.len() < ops.len() {
            reduction.residues.resize(ops.len(), None);
        }
        let mut stack = vec![i];
        while let Some(&n) = stack.last() {
            if reduction.residues[n].is_some() {
                stack.pop();
                continue;
            }
            let pending: Vec<usize> = operands(&ops[n])
                .into_iter()
                .filter(|o| reduction.residues[*o].is_none())
                .collect();
            if !pending.is_empty() {
                stack.extend(pending);
                continue;
            }
            stack.pop();
            if let Op::Div(_, b) = &ops[n]
                && !reduction.inverses.contains_key(b)
            {
                w.charge(reduction.algebra.inverse_cost())?;
                let inverse = reduction.residues[*b]
                    .clone()
                    .flatten()
                    .and_then(|y| reduction.algebra.inverse(&y))
                    .map(Rc::new);
                reduction.inverses.insert(*b, inverse);
            }
            let algebra = &reduction.algebra;
            let residues = &reduction.residues;
            let inverses = &reduction.inverses;
            let get = |o: usize| residues[o].clone().flatten();
            let size = algebra.size() as u64;
            let value: Option<Vec<u64>> = match &ops[n] {
                Op::Rational(r) => {
                    w.charge(
                        Field::integer_limbs(r.numerator())
                            + Field::integer_limbs(r.denominator())
                            + 128,
                    )?;
                    algebra.field().rational(r).map(|c| algebra.constant(c))
                }
                Op::Generator(g) => {
                    w.charge(size)?;
                    Some(algebra.generator(*g))
                }
                Op::Neg(a) => {
                    w.charge(size)?;
                    get(*a).map(|x| algebra.neg(&x))
                }
                Op::Add(a, b) | Op::Sub(a, b) => {
                    w.charge(size)?;
                    match (get(*a), get(*b)) {
                        (Some(x), Some(y)) => Some(if matches!(&ops[n], Op::Add(..)) {
                            algebra.add(&x, &y)
                        } else {
                            algebra.sub(&x, &y)
                        }),
                        _ => None,
                    }
                }
                Op::Mul(a, b) => {
                    w.charge(algebra.product_cost())?;
                    match (get(*a), get(*b)) {
                        (Some(x), Some(y)) => Some(algebra.mul(&x, &y)),
                        _ => None,
                    }
                }
                Op::Div(a, b) => {
                    w.charge(algebra.product_cost())?;
                    match (get(*a), inverses[b].clone()) {
                        (Some(x), Some(inverse)) => Some(algebra.mul(&x, &inverse)),
                        _ => None,
                    }
                }
            };
            reduction.residues[n] = Some(value.map(Rc::new));
        }
        Ok(reduction.residues[i].clone().flatten())
    }

    /// Whether node `i` is proven zero; `false` when it is proven nonzero or
    /// the test cannot decide.
    fn zero_test(&mut self, i: usize, w: &mut Work) -> Result<bool, &'static str> {
        match self.zero(i, w) {
            Err(LIMIT) => Ok(false),
            other => other,
        }
    }
    /// `true` for a proven zero, `false` for a proven nonzero.
    fn zero(&mut self, i: usize, w: &mut Work) -> Result<bool, &'static str> {
        // The value and its numerator have the same zero residues; take the
        // smaller bound, with the scale that bound describes.
        let (plain, numerator) = (&self.summaries[i], &self.fractions[i].numerator);
        let (need, scale) = {
            let a = self.bound(plain);
            let b = self
                .bound(numerator)
                .min(self.size_bound(&self.fractions[i].size));
            if b < a {
                (b, numerator.scale.clone())
            } else {
                (a, plain.scale.clone())
            }
        };
        let (mut have, mut skipped, mut nonzero) = (0u64, 0usize, false);
        for k in 0..MAX_PRIMES {
            if skipped > MAX_SKIPPED {
                break;
            }
            let Some(residue) = self.residue(k, i, w)? else {
                skipped += 1;
                continue;
            };
            let reduction = self.reductions[k].as_ref().unwrap().as_ref().unwrap();
            let algebra = &reduction.algebra;
            if residue.iter().any(|c| *c != 0) {
                // Nonzero in B: zero is ruled out. A unit residue proves the
                // value nonzero at every root.
                nonzero = true;
                w.charge(algebra.inverse_cost())?;
                if algebra.is_unit(&residue) {
                    return Ok(false);
                }
                skipped += 1;
                continue;
            }
            if nonzero {
                skipped += 1;
                continue;
            }
            let field = algebra.field();
            w.charge(
                Field::integer_limbs(scale.numerator()) + Field::integer_limbs(scale.denominator()),
            )?;
            if field.integer(scale.numerator()) == 0 || field.integer(scale.denominator()) == 0 {
                skipped += 1;
                continue;
            }
            have += PRIME_BITS;
            if have > need {
                return Ok(true);
            }
        }
        Err(LIMIT)
    }

    fn ball(
        &mut self,
        i: usize,
        precision: u32,
        w: &mut Work,
    ) -> Result<Option<Ball>, &'static str> {
        let ops = &self.ops;
        let generators = &self.generators;
        let balls = self.balls.entry(precision).or_default();
        if balls.len() < ops.len() {
            balls.resize(ops.len(), None);
        }
        let mut stack = vec![i];
        while let Some(&n) = stack.last() {
            if balls[n].is_some() {
                stack.pop();
                continue;
            }
            let pending: Vec<usize> = operands(&ops[n])
                .into_iter()
                .filter(|o| balls[*o].is_none())
                .collect();
            if !pending.is_empty() {
                stack.extend(pending);
                continue;
            }
            stack.pop();
            let get = |o: usize| balls[o].clone().flatten();
            let value = match &ops[n] {
                Op::Rational(r) => {
                    w.ball(precision, true)?;
                    w.exact(r, r, true)?;
                    Some(Ball::from_rational(r, precision))
                }
                Op::Generator(g) => Some(crate::decider::enclose_algebraic(
                    &generators[*g].value,
                    precision,
                    w,
                )?),
                Op::Neg(a) => {
                    w.ball(precision, false)?;
                    get(*a).map(|x| -&x)
                }
                Op::Add(a, b) | Op::Sub(a, b) => {
                    w.ball(precision, false)?;
                    match (get(*a), get(*b)) {
                        (Some(x), Some(y)) => Some(if matches!(&ops[n], Op::Add(..)) {
                            &x + &y
                        } else {
                            &x - &y
                        }),
                        _ => None,
                    }
                }
                Op::Mul(a, b) => {
                    w.ball(precision, true)?;
                    match (get(*a), get(*b)) {
                        (Some(x), Some(y)) => Some(&x * &y),
                        _ => None,
                    }
                }
                Op::Div(a, b) => {
                    w.ball(precision, true)?;
                    match (get(*a), get(*b)) {
                        (Some(x), Some(y)) => x.checked_div(&y),
                        _ => None,
                    }
                }
            };
            balls[n] = Some(value);
        }
        Ok(balls[i].clone().flatten())
    }

    fn sign(&mut self, i: usize, w: &mut Work) -> Result<Sign, &'static str> {
        if let Some(s) = self.signs.get(&i) {
            return Ok(*s);
        }
        let first = 64u32.min(w.policy.max_precision_bits);
        let sign = if let Some(r) = self.constant(i) {
            r.sign()
        } else if let Some(ball) = self.ball(i, first, w)?
            && let Some(s) = ball.sign()
        {
            // A ball clear of zero settles the sign without a zero test.
            strict(s)
        } else if self.zero(i, w)? {
            Sign::Zero
        } else {
            let mut precision = first;
            loop {
                if let Some(ball) = self.ball(i, precision, w)?
                    && let Some(s) = ball.sign()
                {
                    break strict(s);
                }
                let top = w.policy.max_precision_bits.min(MAX_BALL_BITS);
                if precision >= top {
                    return Err(LIMIT);
                }
                precision = precision.saturating_mul(2).min(top);
            }
        };
        self.signs.insert(i, sign);
        Ok(sign)
    }
}

/// An upper bound, in 64ths of a bit, on `h(theta)` for every root `theta`
/// of the primitive integer polynomial `p`: the smaller of
///
/// - Landau's bound `log2 M(P) <= log2 ||P||_2` on the Mahler measure, which
///   bounds `log2 M(Q) / deg Q` for the minimal polynomial `Q` dividing `P`;
/// - `log2 s + log2 max(1, s R)`, where `s theta` is an algebraic integer for
///   every root and `R` bounds the roots' moduli: an algebraic integer `y`
///   has `h(y) <= log2 max(1, max |y_i|)` over its conjugates, and
///   `h(y / s) <= h(y) + log2 s`.
///
/// `R` comes from `radius`; `s` is the least
/// scale over the primes of the leading coefficient below 1000 for which
/// every `a_i s^(d-i) / a_d` is an integer, the part of the leading
/// coefficient left after trial division keeping its whole power.
fn leaf_height(p: &[Integer], w: &mut Work) -> Result<(u64, i64, i64), &'static str> {
    let limbs: u64 = p.iter().map(Field::integer_limbs).sum();
    w.charge(limbs * limbs)?;
    let mut squares = Integer::zero();
    for c in p {
        squares = squares.add(&c.mul(c));
    }
    // log2 ||P||_2 <= bitlen(sum a_i^2) / 2.
    let landau = squares.bit_length() * 32;
    let root = radius(p, w)?;
    let scale = integral_scale(p, w)?;
    // log2 s = bitlen(s) - 1 for a power of two, and below bitlen(s) otherwise.
    let length = scale.bit_length() as i64;
    let log_scale = if Integer::one().mul_pow2(scale.bit_length().saturating_sub(1)) == scale {
        (length - 1) * 64
    } else {
        length * 64
    };
    let scaled = (log_scale + root).max(0);
    let integral = u64::try_from(log_scale + scaled).unwrap_or(u64::MAX);
    Ok((landau.min(integral), log_scale, root))
}

/// An upper bound on `log2 R`, in 64ths of a bit, for the largest root
/// modulus `R` of `p`. Each Graeffe round `G(x^2) = +-P(x) P(-x)` squares
/// every root, so Fujiwara's bound `2 max_i |g_(d-i) / g_d|^(1/i)` on the
/// `k`-th transform bounds `R^(2^k)`, and its `2^k`-th root tends to `R`.
fn radius(p: &[Integer], w: &mut Work) -> Result<i64, &'static str> {
    let mut g: Vec<Integer> = p.to_vec();
    for _ in 0..GRAEFFE_ROUNDS {
        let even: Vec<Integer> = g.iter().step_by(2).cloned().collect();
        let odd: Vec<Integer> = g.iter().skip(1).step_by(2).cloned().collect();
        let limbs = g.iter().map(Field::integer_limbs).max().unwrap_or(1);
        w.charge(((even.len() * even.len() + odd.len() * odd.len()) as u64) * limbs * limbs)?;
        let mut next = vec![Integer::zero(); g.len()];
        for (i, a) in even.iter().enumerate() {
            for (j, b) in even.iter().enumerate() {
                next[i + j] = next[i + j].add(&a.mul(b));
            }
        }
        // Minus x times the odd part squared, as a polynomial in x^2.
        for (i, a) in odd.iter().enumerate() {
            for (j, b) in odd.iter().enumerate() {
                next[i + j + 1] = next[i + j + 1].sub(&a.mul(b));
            }
        }
        g = next;
    }
    let degree = g.len() - 1;
    let bits = |n: &Integer| n.bit_length() as i64;
    // log2 |g_(d-i) / g_d| < bitlen(g_(d-i)) - (bitlen(g_d) - 1).
    let mut largest = i64::MIN;
    for i in 1..=degree {
        let c = &g[degree - i];
        if c.is_zero() {
            continue;
        }
        let ratio = (bits(c) - bits(&g[degree]) + 1) * 64;
        largest =
            largest.max(ratio.div_euclid(i as i64) + i64::from(ratio.rem_euclid(i as i64) != 0));
    }
    if largest == i64::MIN {
        // Only zero roots.
        return Ok(-64 * 64);
    }
    // log2 R^(2^k) <= 1 + largest; divide by 2^k, rounding up.
    let total = 64 + largest;
    let rounds = 1i64 << GRAEFFE_ROUNDS;
    Ok(total.div_euclid(rounds) + i64::from(total.rem_euclid(rounds) != 0))
}

/// The least `c`, over the primes of the leading coefficient below 1000, for
/// which `c x` is an algebraic integer at each root `x` of the primitive
/// integer polynomial `p`: every `p_i c^(d-i) / p_d` is an integer. A part of
/// the leading coefficient left after trial division keeps its whole power,
/// which always suffices.
fn integral_scale(p: &[Integer], w: &mut Work) -> Result<Integer, &'static str> {
    let degree = p.len() - 1;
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
    let mut rest = p[degree].abs();
    let mut scale = Integer::one();
    let mut q = 2i64;
    while q < 1000 && rest != one {
        w.charge(1 + Field::integer_limbs(&rest))?;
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
            match valuation(coefficient, &prime) {
                Some(v) if v < top => {
                    need = need.max((top - v).div_ceil((degree - i) as u64));
                }
                _ => {}
            }
        }
        scale = scale.mul(&prime.pow(u32::try_from(need).map_err(|_| LIMIT)?));
    }
    Ok(scale.mul(&rest))
}

impl Tower {
    fn add(&mut self, x: &E, y: &E, w: &mut Work) -> Result<E, &'static str> {
        match (x, y) {
            (E::Zero, _) => Ok(y.clone()),
            (_, E::Zero) => Ok(x.clone()),
            (E::Base(i), E::Base(j)) => self.program.add(*i, *j, false, w),
            _ => {
                let level = x.level().max(y.level());
                let (a, b) = x.split(level);
                let (c, d) = y.split(level);
                let first = self.add(&a, &c, w)?;
                let second = self.add(&b, &d, w)?;
                Ok(E::pair(level, first, second))
            }
        }
    }
    fn neg(&mut self, x: &E, w: &mut Work) -> Result<E, &'static str> {
        match x {
            E::Zero => Ok(E::Zero),
            E::Base(i) => self.program.neg(*i, w),
            E::Pair(level, pair) => {
                let (a, b) = (pair.0.clone(), pair.1.clone());
                let first = self.neg(&a, w)?;
                let second = self.neg(&b, w)?;
                Ok(E::pair(*level, first, second))
            }
        }
    }
    fn sub(&mut self, x: &E, y: &E, w: &mut Work) -> Result<E, &'static str> {
        match (x, y) {
            (E::Base(i), E::Base(j)) => self.program.add(*i, *j, true, w),
            _ => {
                let negated = self.neg(y, w)?;
                self.add(x, &negated, w)
            }
        }
    }
    fn mul(&mut self, x: &E, y: &E, w: &mut Work) -> Result<E, &'static str> {
        match (x, y) {
            (E::Zero, _) | (_, E::Zero) => Ok(E::Zero),
            (E::Base(i), E::Base(j)) => self.program.mul(*i, *j, w),
            _ => {
                let level = x.level().max(y.level());
                let (a, b) = x.split(level);
                let (c, d) = y.split(level);
                // (a + b z)(c + d z) = (ac + bd r) + (ad + bc) z.
                let ac = self.mul(&a, &c, w)?;
                let bd = self.mul(&b, &d, w)?;
                let radicand = self.radicands[level - 1].clone();
                let bdr = self.mul(&bd, &radicand, w)?;
                let first = self.add(&ac, &bdr, w)?;
                let ad = self.mul(&a, &d, w)?;
                let bc = self.mul(&b, &c, w)?;
                let second = self.add(&ad, &bc, w)?;
                Ok(E::pair(level, first, second))
            }
        }
    }
    /// `x / y`. The quotient of tower elements multiplies by the conjugate
    /// over the norm `a^2 - b^2 r`, down to base quotients.
    fn div(&mut self, x: &E, y: &E, w: &mut Work) -> Result<E, &'static str> {
        match (x, y) {
            (_, E::Zero) => Err(LIMIT),
            (E::Zero, _) => Ok(E::Zero),
            (E::Base(i), E::Base(j)) => self.program.div(*i, *j, w),
            (E::Pair(level, pair), E::Base(_)) => {
                let (a, b) = (pair.0.clone(), pair.1.clone());
                let first = self.div(&a, y, w)?;
                let second = self.div(&b, y, w)?;
                Ok(E::pair(*level, first, second))
            }
            (_, E::Pair(level, pair)) => {
                let (a, b) = (pair.0.clone(), pair.1.clone());
                let norm = self.norm(&a, &b, *level, w)?;
                let negated = self.neg(&b, w)?;
                let conjugate = E::pair(*level, a, negated);
                let numerator = self.mul(x, &conjugate, w)?;
                self.div(&numerator, &norm, w)
            }
        }
    }
    fn norm(&mut self, a: &E, b: &E, level: usize, w: &mut Work) -> Result<E, &'static str> {
        let aa = self.mul(a, a, w)?;
        let bb = self.mul(b, b, w)?;
        let radicand = self.radicands[level - 1].clone();
        let bbr = self.mul(&bb, &radicand, w)?;
        self.sub(&aa, &bbr, w)
    }

    fn visit(
        &mut self,
        x: &Real,
        w: &mut Work,
        memo: &mut HashMap<*const crate::real::Node, E>,
    ) -> Result<E, &'static str> {
        w.charge(1)?;
        let key = std::sync::Arc::as_ptr(&x.node);
        if let Some(e) = memo.get(&key) {
            return Ok(e.clone());
        }
        let value = if let Some(r) = x.rational_ref() {
            w.exact(r, r, false)?;
            self.program.rational(r.clone(), w)?
        } else {
            match &x.node.expr {
                Expr::Rational(_) => unreachable!("rational leaves have rational values"),
                Expr::Algebraic(a) => match &a.repr {
                    AlgebraicRepr::Rational(r) => self.program.rational(r.clone(), w)?,
                    AlgebraicRepr::Root(_) => self.program.generator(a, w)?,
                },
                Expr::Coordinate(..) => return Err(LIMIT),
                Expr::Neg(a) => {
                    let a = self.visit(a, w, memo)?;
                    self.neg(&a, w)?
                }
                Expr::Square(a) => {
                    let a = self.visit(a, w, memo)?;
                    self.mul(&a, &a, w)?
                }
                Expr::Pow(a, n) => {
                    let mut base = self.visit(a, w, memo)?;
                    let mut result = self.program.rational(Rational::one(), w)?;
                    let mut n = *n;
                    while n != 0 {
                        if n & 1 == 1 {
                            result = self.mul(&result, &base, w)?;
                        }
                        n >>= 1;
                        if n != 0 {
                            base = self.mul(&base, &base, w)?;
                        }
                    }
                    result
                }
                Expr::Sqrt(a) => {
                    if let Some(b) = square_base(a) {
                        // sqrt(b^2) = |b|: no new level.
                        let b = self.visit(b, w, memo)?;
                        if self.sign(&b, w)? == Sign::Negative {
                            self.neg(&b, w)?
                        } else {
                            b
                        }
                    } else {
                        let radicand = self.visit(a, w, memo)?;
                        self.sqrt(radicand, w)?
                    }
                }
                Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) => {
                    let a = self.visit(a, w, memo)?;
                    let b = self.visit(b, w, memo)?;
                    match &x.node.expr {
                        Expr::Add(..) => self.add(&a, &b, w)?,
                        Expr::Sub(..) => self.sub(&a, &b, w)?,
                        Expr::Mul(..) => self.mul(&a, &b, w)?,
                        _ => self.div(&a, &b, w)?,
                    }
                }
            }
        };
        memo.insert(key, value.clone());
        Ok(value)
    }
    fn sqrt(&mut self, radicand: E, w: &mut Work) -> Result<E, &'static str> {
        match &radicand {
            E::Zero => return Ok(E::Zero),
            E::Base(i) => {
                if let Some(r) = self.program.constant(*i).cloned()
                    && let Some(root) = crate::quadratic::rational_sqrt(&r, w)?
                {
                    return self.program.rational(root, w);
                }
            }
            E::Pair(..) => {}
        }
        if self.radicands.len() >= MAX_LEVELS {
            return Err(LIMIT);
        }
        self.radicands.push(radicand);
        self.radicand_zero.push(None);
        let one = self.program.rational(Rational::one(), w)?;
        Ok(E::pair(self.radicands.len(), E::Zero, one))
    }

    /// An enclosure of the value at the real square roots.
    fn ball(&mut self, x: &E, precision: u32, w: &mut Work) -> Result<Option<Ball>, &'static str> {
        let (level, pair) = match x {
            E::Zero => return Ok(Some(Ball::from_rational(&Rational::zero(), precision))),
            E::Base(i) => return self.program.ball(*i, precision, w),
            E::Pair(level, pair) => (*level, pair.clone()),
        };
        let key = Rc::as_ptr(&pair);
        if let Some(b) = self.balls.get(&key) {
            return Ok(b.clone());
        }
        let radicand = self.radicands[level - 1].clone();
        let (a, b, r) = (
            self.ball(&pair.0, precision, w)?,
            self.ball(&pair.1, precision, w)?,
            self.ball(&radicand, precision, w)?,
        );
        w.ball(precision, true)?;
        w.ball(precision, true)?;
        w.ball(precision, false)?;
        let value = match (a, b, r) {
            (Some(a), Some(b), Some(r)) => r.sqrt().map(|root| &a + &(&b * &root)),
            _ => None,
        };
        self.balls.insert(key, value.clone());
        Ok(value)
    }

    /// The sign at the real roots and square roots.
    fn sign(&mut self, x: &E, w: &mut Work) -> Result<Sign, &'static str> {
        let (level, pair) = match x {
            E::Zero => return Ok(Sign::Zero),
            E::Base(i) => return self.program.sign(*i, w),
            E::Pair(level, pair) => (*level, pair.clone()),
        };
        let key = Rc::as_ptr(&pair);
        if let Some(s) = self.signs.get(&key) {
            return Ok(*s);
        }
        if let Some(ball) = self.ball(x, 64u32.min(w.policy.max_precision_bits), w)?
            && let Some(s) = ball.sign()
        {
            let s = strict(s);
            self.signs.insert(key, s);
            return Ok(s);
        }
        // Zero for every choice of square roots: every base coefficient is
        // zero. This needs no norms, whose heights double at each level.
        if self.coefficients_zero(x, w)? {
            self.signs.insert(key, Sign::Zero);
            return Ok(Sign::Zero);
        }
        let (a, b) = (&pair.0, &pair.1);
        let sb = self.sign(b, w)?;
        let sign = if sb == Sign::Zero || self.radicand_is_zero(level, w)? {
            self.sign(a, w)?
        } else {
            let sa = self.sign(a, w)?;
            if sa == Sign::Zero || sa == sb {
                sb
            } else {
                // a + b sqrt(r) has the sign of a when a^2 > b^2 r.
                let norm = self.norm(a, b, level, w)?;
                match self.sign(&norm, w)? {
                    Sign::Zero => Sign::Zero,
                    Sign::Positive => sa,
                    Sign::Negative => sb,
                }
            }
        };
        self.signs.insert(key, sign);
        Ok(sign)
    }
    /// Whether every base coefficient of `x` is zero. One nonzero residue
    /// ends the test.
    fn coefficients_zero(&mut self, x: &E, w: &mut Work) -> Result<bool, &'static str> {
        let mut stack = vec![x.clone()];
        let mut bases = Vec::new();
        while let Some(e) = stack.pop() {
            match e {
                E::Zero => {}
                E::Base(i) => bases.push(i),
                E::Pair(_, pair) => {
                    stack.push(pair.0.clone());
                    stack.push(pair.1.clone());
                }
            }
        }
        // Cheap evidence first: a nonzero residue modulo the first prime.
        for &i in &bases {
            if self.program.constant(i).is_some() {
                return Ok(false);
            }
            if let Some(residue) = self.program.residue(0, i, w)?
                && residue.iter().any(|c| *c != 0)
            {
                return Ok(false);
            }
        }
        for i in bases {
            if !self.program.zero_test(i, w)? {
                return Ok(false);
            }
        }
        Ok(true)
    }
    fn radicand_is_zero(&mut self, level: usize, w: &mut Work) -> Result<bool, &'static str> {
        if let Some(zero) = self.radicand_zero[level - 1] {
            return Ok(zero);
        }
        let radicand = self.radicands[level - 1].clone();
        let zero = match self.sign(&radicand, w)? {
            Sign::Zero => true,
            Sign::Positive => false,
            // The expression is defined, so no radicand is negative.
            Sign::Negative => return Err(LIMIT),
        };
        self.radicand_zero[level - 1] = Some(zero);
        Ok(zero)
    }
}

/// The exact sign of a defined expression whose leaves are rationals and
/// real algebraic roots, through square roots and the four operations;
/// `None` when the method declines. The decider tries it only after its
/// other exact methods declined.
pub(crate) fn sign(x: &Real, work: &mut Work) -> Result<Option<Sign>, &'static str> {
    let decision_limit = work.policy.max_work;
    let allowance = MAX_WORK.min(decision_limit.saturating_sub(work.used) / 2);
    work.policy.max_work = work.used + allowance;
    let mut tower = Tower {
        program: Program {
            generators: Vec::new(),
            ops: Vec::new(),
            known: HashMap::new(),
            summaries: Vec::new(),
            fractions: Vec::new(),
            reductions: Vec::new(),
            balls: HashMap::new(),
            signs: HashMap::new(),
        },
        radicands: Vec::new(),
        radicand_zero: Vec::new(),
        signs: HashMap::new(),
        balls: HashMap::new(),
    };
    let attempt = (|| {
        let value = tower.visit(x, work, &mut HashMap::new())?;
        tower.sign(&value, work)
    })();
    work.policy.max_work = decision_limit;
    match attempt {
        Ok(sign) => Ok(Some(sign)),
        Err(LIMIT | "numbers.budget-exhausted" | "numbers.precision-limit") => Ok(None),
        Err(other) => Err(other),
    }
}

#[cfg(test)]
mod tests {
    use super::sign;
    use crate::{
        BudgetPolicy, Coincidence, Decider, Outcome, Rational, Real, Sign, UPoly, ZeroProof,
        algebraic::Algebraic, decider::Work,
    };

    fn decide(x: &Real) -> (Option<Sign>, u64) {
        let mut work = Work::new(BudgetPolicy::default(), None);
        let sign = sign(x, &mut work).unwrap();
        (sign, work.used)
    }
    fn degrees(angle: i64) -> [Real; 2] {
        crate::sin_cos_degrees(&Rational::from_i64(angle), &mut Decider::default()).unwrap()
    }
    fn q(numerator: i64, denominator: i64) -> Real {
        Real::from(Rational::from_ratio(numerator, denominator).unwrap())
    }
    fn root(coefficients: &[i64], lo: (i64, i64), hi: (i64, i64)) -> Real {
        let p = UPoly::new(
            coefficients
                .iter()
                .map(|c| Rational::from_i64(*c))
                .collect(),
        );
        Real::from_algebraic(Algebraic::isolated(
            p,
            Rational::from_ratio(lo.0, lo.1).unwrap(),
            Rational::from_ratio(hi.0, hi.1).unwrap(),
        ))
    }
    fn tiny() -> Real {
        Real::from(Rational::one().mul_pow2(-120))
    }

    #[test]
    fn a_tangent_times_its_cosine_is_its_sine() {
        let [s, c] = degrees(5);
        let x = &(&(&s / &c) * &c) - &s;
        assert_eq!(decide(&x).0, Some(Sign::Zero));
        assert_eq!(decide(&(&x + &tiny())).0, Some(Sign::Positive));
        assert_eq!(decide(&(&x - &tiny())).0, Some(Sign::Negative));
    }

    #[test]
    fn the_triple_angle_of_five_degrees_is_fifteen_degrees() {
        let [_, c] = degrees(5);
        let [_, c15] = degrees(15);
        let x = &(&(&q(4, 1) * &c.pow_u32(3)) - &(&q(3, 1) * &c)) - &c15;
        assert_eq!(decide(&x).0, Some(Sign::Zero));
        assert_eq!(decide(&(&x - &tiny())).0, Some(Sign::Negative));
    }

    #[test]
    fn a_zero_that_holds_only_at_the_real_square_roots_is_found() {
        // sqrt(2 c^2) = c sqrt(2) with both roots positive, but not for every
        // choice of signs, so every base coefficient is not zero.
        let [_, c] = degrees(5);
        let left = (&q(2, 1) * &c.square()).sqrt();
        let right = &c * &q(2, 1).sqrt();
        assert_eq!(decide(&(&left - &right)).0, Some(Sign::Zero));
        assert_eq!(decide(&(&left + &right)).0, Some(Sign::Positive));
        assert_eq!(
            decide(&(&(&right - &left) - &tiny())).0,
            Some(Sign::Negative)
        );
    }

    #[test]
    fn a_point_found_on_a_tapered_cone_is_on_it() {
        // The cone r = 10 + 7/2 tan 5 at x = 2: y^2 = r^2 - 4.
        let [s, c] = degrees(5);
        let radius = &q(10, 1) + &(&q(7, 2) * &(&s / &c));
        let y = (&radius.square() - &q(4, 1)).sqrt();
        let on_cone = &(&q(4, 1) + &y.square()) - &radius.square();
        assert_eq!(decide(&on_cone).0, Some(Sign::Zero));
        let twice = (&q(4, 1) * &(&radius.square() - &q(4, 1))).sqrt();
        assert_eq!(decide(&(&y - &(&twice / &q(2, 1)))).0, Some(Sign::Zero));
        assert_eq!(decide(&(&y - &(&twice / &q(3, 1)))).0, Some(Sign::Positive));
    }

    #[test]
    fn large_rational_coefficients_cost_no_more_primes() {
        let [_, c] = degrees(5);
        let big = Real::from(
            Rational::new(
                crate::Integer::from_i64(3).pow(300),
                crate::Integer::from_i64(7).pow(200),
            )
            .unwrap(),
        );
        let x = &(&(&big * &c) + &(&big * &c.square())) - &(&(&big * &c) * &(&q(1, 1) + &c));
        let (sign, used) = decide(&x);
        assert_eq!(sign, Some(Sign::Zero));
        assert!(used < 1_000_000, "{used}");
    }

    #[test]
    fn the_root_of_a_square_adds_no_level() {
        let [_, c] = degrees(5);
        let x = &(&c - &q(1, 1)).square().sqrt() - &(&q(1, 1) - &c);
        assert_eq!(decide(&x).0, Some(Sign::Zero));
    }

    #[test]
    fn a_reducible_polynomial_is_decided_only_where_that_is_safe() {
        // (t^2 - 2)(t^3 - 3) = t^5 - 2t^3 - 3t^2 + 6 at its root 3^(1/3).
        let a = root(&[6, 0, -3, -2, 0, 1], (143, 100), (145, 100));
        // Zero at this root but not at the roots +-sqrt 2: no unit residue, so
        // the method declines rather than report it nonzero.
        assert_eq!(decide(&(&a.pow_u32(3) - &q(3, 1))).0, None);
        // Prime to the polynomial: proven nonzero, the sign from refinement.
        assert_eq!(decide(&(&a - &q(1442, 1000))).0, Some(Sign::Positive));
        assert_eq!(decide(&(&a - &q(1443, 1000))).0, Some(Sign::Negative));
    }

    #[test]
    fn several_generators_share_one_residue_ring() {
        let a = root(&[-2, 0, 0, 1], (5, 4), (13, 10));
        let b = root(&[-3, 0, 0, 1], (143, 100), (145, 100));
        assert_eq!(
            decide(&(&(&a * &b).pow_u32(3) - &q(6, 1))).0,
            Some(Sign::Zero)
        );
        // a b = 6^(1/3) only for the real cube roots: declined, never wrong.
        let c = root(&[-6, 0, 0, 1], (181, 100), (182, 100));
        assert_eq!(decide(&(&(&a * &b) - &c)).0, None);
        assert_eq!(decide(&(&(&a * &b) - &q(18, 10))).0, Some(Sign::Positive));
    }

    #[test]
    fn work_is_the_same_on_every_run() {
        let [s, c] = degrees(5);
        let x = &(&(&s / &c) * &c) - &s;
        assert_eq!(decide(&x).1, decide(&x).1);
    }

    #[test]
    fn the_decider_proves_such_zeros_algebraically() {
        // Coefficients of 950 bits leave the height bound past the precision
        // limit, where refinement alone could never prove the zero.
        let [s, c] = degrees(5);
        let big = Real::from(
            Rational::new(
                crate::Integer::from_i64(3).pow(300),
                crate::Integer::from_i64(7).pow(200),
            )
            .unwrap(),
        );
        let x = &(&(&(&big * &s) / &c) * &c) - &(&big * &s);
        let mut dec = Decider::default();
        assert!(matches!(
            dec.sign(&x),
            Outcome::ProvenCoincident(Coincidence {
                proof: ZeroProof::Algebraic
            })
        ));
        assert_eq!(dec.stats().coincident_exact, 1);
        assert_eq!(dec.stats().not_exact, 0);
    }

    #[test]
    fn a_sign_past_the_method_s_precision_is_left_to_refinement() {
        // 2^-300 below zero needs base enclosures past the method's own
        // precision; it declines, and the decider's refinement decides.
        let [_, c] = degrees(5);
        let left = (&q(2, 1) * &c.square()).sqrt();
        let right = &c * &q(2, 1).sqrt();
        let x = &(&right - &left) - &Real::from(Rational::one().mul_pow2(-300));
        assert_eq!(decide(&x).0, None);
        assert!(matches!(
            Decider::default().sign(&x),
            Outcome::Proven(crate::StrictSign::Negative)
        ));
    }
}
