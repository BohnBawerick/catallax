//! Arithmetic modulo word-size primes, for exact zero tests by reduction.
//!
//! Every prime is odd and below 2^62. Residues are kept in Montgomery form
//! with R = 2^64, so a product costs two word multiplications and no
//! division, and zero is zero in both forms. [`Algebra`] is the residue ring
//! of Q[t_1, ..., t_m]/(P_1(t_1), ..., P_m(t_m)) modulo a prime that divides
//! no leading coefficient: each generator's polynomial is made monic there.

use crate::{Integer, Rational};
use num_traits::Signed;
use std::sync::{Mutex, PoisonError};

/// The `index`-th prime below 2^62, counting down from the largest. The list
/// is a fixed mathematical table filled on first use; filling it charges no
/// work and changes no answer.
pub(crate) fn prime(index: usize) -> u64 {
    static PRIMES: Mutex<Vec<u64>> = Mutex::new(Vec::new());
    let mut primes = PRIMES.lock().unwrap_or_else(PoisonError::into_inner);
    while primes.len() <= index {
        let mut candidate = primes.last().map_or(1 << 62, |p| *p);
        loop {
            candidate -= 1;
            if is_prime(candidate) {
                break;
            }
        }
        primes.push(candidate);
    }
    primes[index]
}

/// Deterministic Miller-Rabin; these bases decide every n below 3.3 * 10^24.
fn is_prime(n: u64) -> bool {
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    if n < 2 {
        return false;
    }
    for p in SMALL {
        if n.is_multiple_of(p) {
            return n == p;
        }
    }
    let mul = |a: u64, b: u64| ((u128::from(a) * u128::from(b)) % u128::from(n)) as u64;
    let pow = |mut a: u64, mut e: u64| {
        let mut r = 1u64;
        while e != 0 {
            if e & 1 == 1 {
                r = mul(r, a);
            }
            a = mul(a, a);
            e >>= 1;
        }
        r
    };
    let shift = (n - 1).trailing_zeros();
    let odd = (n - 1) >> shift;
    'bases: for a in SMALL {
        let mut x = pow(a, odd);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..shift {
            x = mul(x, x);
            if x == n - 1 {
                continue 'bases;
            }
        }
        return false;
    }
    true
}

/// The integers modulo an odd prime `p < 2^62`, in Montgomery form.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Field {
    p: u64,
    /// `-p^-1 mod 2^64`.
    inverse: u64,
    /// `2^128 mod p`, which takes a plain residue into Montgomery form.
    r2: u64,
    /// One in Montgomery form, `2^64 mod p`.
    one: u64,
}

impl Field {
    pub(crate) fn new(p: u64) -> Self {
        debug_assert!(p % 2 == 1 && p < 1 << 62);
        // Newton's iteration doubles the correct low bits of p^-1 each step.
        let mut x = 1u64;
        for _ in 0..6 {
            x = x.wrapping_mul(2u64.wrapping_sub(p.wrapping_mul(x)));
        }
        let one = ((1u128 << 64) % u128::from(p)) as u64;
        let r2 = ((u128::from(one) * u128::from(one)) % u128::from(p)) as u64;
        Self {
            p,
            inverse: x.wrapping_neg(),
            r2,
            one,
        }
    }
    pub(crate) fn one(&self) -> u64 {
        self.one
    }
    // Both factors are below p < 2^62, so t + m p < 2^127 never overflows,
    // and (t + m p) / 2^64 < 2p.
    #[inline]
    fn reduce(&self, t: u128) -> u64 {
        let m = (t as u64).wrapping_mul(self.inverse);
        let u = ((t + u128::from(m) * u128::from(self.p)) >> 64) as u64;
        if u >= self.p { u - self.p } else { u }
    }
    #[inline]
    pub(crate) fn mul(&self, a: u64, b: u64) -> u64 {
        self.reduce(u128::from(a) * u128::from(b))
    }
    #[inline]
    pub(crate) fn add(&self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p { s - self.p } else { s }
    }
    #[inline]
    pub(crate) fn sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { a + self.p - b }
    }
    #[inline]
    pub(crate) fn neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.p - a }
    }
    pub(crate) fn pow(&self, mut a: u64, mut e: u64) -> u64 {
        let mut r = self.one;
        while e != 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }
    /// The inverse by Fermat's little theorem; `None` for zero.
    pub(crate) fn inv(&self, a: u64) -> Option<u64> {
        (a != 0).then(|| self.pow(a, self.p - 2))
    }
    /// An integer's residue in Montgomery form.
    pub(crate) fn integer(&self, n: &Integer) -> u64 {
        let modulus = u128::from(self.p);
        let mut plain = 0u64;
        for limb in n.0.magnitude().to_u64_digits().iter().rev() {
            plain = (((u128::from(plain) << 64) | u128::from(*limb)) % modulus) as u64;
        }
        let residue = self.mul(plain, self.r2);
        if n.0.is_negative() {
            self.neg(residue)
        } else {
            residue
        }
    }
    /// A rational's residue, or `None` when the prime divides its denominator.
    pub(crate) fn rational(&self, r: &Rational) -> Option<u64> {
        let denominator = self.inv(self.integer(r.denominator()))?;
        Some(self.mul(self.integer(r.numerator()), denominator))
    }
    /// Number of limbs an integer's reduction reads, for work accounting.
    pub(crate) fn integer_limbs(n: &Integer) -> u64 {
        n.bit_length().div_ceil(64).max(1)
    }
}

/// Polynomials over a [`Field`], least significant coefficient first, with no
/// trailing zeros. The zero polynomial is empty.
fn trim(mut a: Vec<u64>) -> Vec<u64> {
    while a.last() == Some(&0) {
        a.pop();
    }
    a
}

/// `(gcd, s)` with `s a = gcd (mod m)`, the gcd monic; `m` is monic of degree
/// at least one and `a` is reduced below it.
fn extended_gcd(f: &Field, a: &[u64], m: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let (mut r0, mut r1) = (m.to_vec(), trim(a.to_vec()));
    let (mut s0, mut s1): (Vec<u64>, Vec<u64>) = (Vec::new(), vec![f.one()]);
    while !r1.is_empty() {
        // r0 = q r1 + r, s = s0 - q s1.
        let lead = f.inv(*r1.last().unwrap()).unwrap();
        let mut q = vec![0u64; r0.len().saturating_sub(r1.len()) + 1];
        let mut r = r0.clone();
        while r.len() >= r1.len() && !r.is_empty() {
            let shift = r.len() - r1.len();
            let c = f.mul(*r.last().unwrap(), lead);
            q[shift] = c;
            for (i, b) in r1.iter().enumerate() {
                r[shift + i] = f.sub(r[shift + i], f.mul(c, *b));
            }
            r = trim(r);
        }
        let q = trim(q);
        let mut s = s0.clone();
        if s.len() < q.len() + s1.len() {
            s.resize(q.len() + s1.len(), 0);
        }
        for (i, qi) in q.iter().enumerate() {
            for (j, sj) in s1.iter().enumerate() {
                s[i + j] = f.sub(s[i + j], f.mul(*qi, *sj));
            }
        }
        (r0, r1) = (r1, r);
        (s0, s1) = (s1, trim(s));
    }
    // r0 is the gcd; make it monic.
    let Some(lead) = r0.last().and_then(|c| f.inv(*c)) else {
        return (Vec::new(), Vec::new());
    };
    (
        r0.iter().map(|c| f.mul(*c, lead)).collect(),
        s0.iter().map(|c| f.mul(*c, lead)).collect(),
    )
}

/// The residue ring of `B = Q[t_1, ..., t_m]/(P_1(t_1), ..., P_m(t_m))` modulo
/// one prime. An element is a flat array of `size` residues, the coefficient
/// of `t_1^e_1 ... t_m^e_m` at `sum e_i stride_i` with `t_1` innermost.
pub(crate) struct Algebra {
    field: Field,
    /// Low coefficients of each monic reduced polynomial: `t^d = -(c_0 + ... +
    /// c_(d-1) t^(d-1))`.
    moduli: Vec<Vec<u64>>,
    /// `stride[i]` is the size of the ring below generator `i`.
    strides: Vec<usize>,
    size: usize,
}

impl Algebra {
    /// `None` when the prime divides a leading coefficient.
    pub(crate) fn new(field: Field, polynomials: &[Vec<Integer>]) -> Option<Self> {
        let mut moduli = Vec::with_capacity(polynomials.len());
        let mut strides = Vec::with_capacity(polynomials.len());
        let mut size = 1usize;
        for p in polynomials {
            let degree = p.len() - 1;
            let lead = field.inv(field.integer(&p[degree]))?;
            moduli.push(
                p[..degree]
                    .iter()
                    .map(|c| field.mul(field.integer(c), lead))
                    .collect(),
            );
            strides.push(size);
            size *= degree;
        }
        Some(Self {
            field,
            moduli,
            strides,
            size,
        })
    }
    pub(crate) fn field(&self) -> &Field {
        &self.field
    }
    pub(crate) fn size(&self) -> usize {
        self.size
    }
    /// Residues for one multiplication, for work accounting.
    pub(crate) fn product_cost(&self) -> u64 {
        // Each level multiplies d^2 lower products and reduces d - 1 of
        // them, d scalars each.
        let mut cost = 1u64;
        for (level, m) in self.moduli.iter().enumerate() {
            let d = m.len() as u64;
            cost = d * d * cost + (d - 1) * d * self.strides[level] as u64;
        }
        cost
    }
    pub(crate) fn inverse_cost(&self) -> u64 {
        if self.moduli.len() <= 1 {
            let d = self.size as u64;
            4 * d * d + 128
        } else {
            let n = self.size as u64;
            n * n * n + n * self.product_cost()
        }
    }
    pub(crate) fn constant(&self, c: u64) -> Vec<u64> {
        let mut e = vec![0; self.size];
        e[0] = c;
        e
    }
    pub(crate) fn generator(&self, i: usize) -> Vec<u64> {
        let mut e = vec![0; self.size];
        if self.moduli[i].len() == 1 {
            // A linear polynomial: the generator is its root.
            e[0] = self.field.neg(self.moduli[i][0]);
        } else {
            e[self.strides[i]] = self.field.one();
        }
        e
    }
    pub(crate) fn add(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        a.iter()
            .zip(b)
            .map(|(x, y)| self.field.add(*x, *y))
            .collect()
    }
    pub(crate) fn sub(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        a.iter()
            .zip(b)
            .map(|(x, y)| self.field.sub(*x, *y))
            .collect()
    }
    pub(crate) fn neg(&self, a: &[u64]) -> Vec<u64> {
        a.iter().map(|x| self.field.neg(*x)).collect()
    }
    pub(crate) fn mul(&self, a: &[u64], b: &[u64]) -> Vec<u64> {
        self.mul_level(a, b, self.moduli.len())
    }
    /// The product of two elements of the ring generated by the first
    /// `level` generators.
    fn mul_level(&self, a: &[u64], b: &[u64], level: usize) -> Vec<u64> {
        let f = &self.field;
        if level == 0 {
            return vec![f.mul(a[0], b[0])];
        }
        let m = &self.moduli[level - 1];
        let (d, s) = (m.len(), self.strides[level - 1]);
        let mut product = vec![0u64; (2 * d - 1) * s];
        for i in 0..d {
            let ai = &a[i * s..(i + 1) * s];
            if ai.iter().all(|c| *c == 0) {
                continue;
            }
            for j in 0..d {
                let bj = &b[j * s..(j + 1) * s];
                if bj.iter().all(|c| *c == 0) {
                    continue;
                }
                let term = if level == 1 {
                    vec![f.mul(ai[0], bj[0])]
                } else {
                    self.mul_level(ai, bj, level - 1)
                };
                let out = &mut product[(i + j) * s..(i + j + 1) * s];
                for (o, t) in out.iter_mut().zip(term) {
                    *o = f.add(*o, t);
                }
            }
        }
        // t^k = t^(k-d) t^d = -t^(k-d) (c_0 + ... + c_(d-1) t^(d-1)).
        for k in (d..2 * d - 1).rev() {
            let high: Vec<u64> = product[k * s..(k + 1) * s].to_vec();
            if high.iter().all(|c| *c == 0) {
                continue;
            }
            for (j, c) in m.iter().enumerate() {
                if *c == 0 {
                    continue;
                }
                let out = &mut product[(k - d + j) * s..(k - d + j + 1) * s];
                for (o, h) in out.iter_mut().zip(&high) {
                    *o = f.sub(*o, f.mul(*h, *c));
                }
            }
        }
        product.truncate(d * s);
        product
    }
    /// The monic defining polynomial of the single generator, with its
    /// leading one.
    fn single_modulus(&self) -> Vec<u64> {
        let mut m = self.moduli[0].clone();
        m.push(self.field.one());
        m
    }
    /// The inverse, or `None` when `a` is not a unit of this ring.
    pub(crate) fn inverse(&self, a: &[u64]) -> Option<Vec<u64>> {
        let f = &self.field;
        match self.moduli.len() {
            0 => f.inv(a[0]).map(|c| vec![c]),
            1 if self.size == 1 => f.inv(a[0]).map(|c| vec![c]),
            1 => {
                let (gcd, s) = extended_gcd(f, a, &self.single_modulus());
                if gcd.len() != 1 {
                    return None;
                }
                let mut s = s;
                s.resize(self.size, 0);
                Some(s)
            }
            _ => self.inverse_by_elimination(a),
        }
    }
    /// Solves `a x = 1` by Gaussian elimination on the matrix of
    /// multiplication by `a`; it is invertible exactly when `a` is a unit.
    fn inverse_by_elimination(&self, a: &[u64]) -> Option<Vec<u64>> {
        let f = &self.field;
        let n = self.size;
        // Column j is a times the j-th basis element.
        let mut rows = vec![vec![0u64; n + 1]; n];
        for j in 0..n {
            let mut basis = vec![0u64; n];
            basis[j] = f.one();
            let column = self.mul(a, &basis);
            for (i, c) in column.into_iter().enumerate() {
                rows[i][j] = c;
            }
        }
        rows[0][n] = f.one();
        for col in 0..n {
            let pivot = (col..n).find(|r| rows[*r][col] != 0)?;
            rows.swap(col, pivot);
            let scale = f.inv(rows[col][col])?;
            for c in col..=n {
                rows[col][c] = f.mul(rows[col][c], scale);
            }
            for r in 0..n {
                if r != col && rows[r][col] != 0 {
                    let factor = rows[r][col];
                    for c in col..=n {
                        let v = f.mul(factor, rows[col][c]);
                        rows[r][c] = f.sub(rows[r][c], v);
                    }
                }
            }
        }
        Some(rows.into_iter().map(|row| row[n]).collect())
    }
    /// Whether `a` is a unit: for one generator, whether it is prime to the
    /// generator's polynomial modulo this prime.
    pub(crate) fn is_unit(&self, a: &[u64]) -> bool {
        match self.moduli.len() {
            0 => a[0] != 0,
            1 if self.size == 1 => a[0] != 0,
            1 => extended_gcd(&self.field, a, &self.single_modulus()).0.len() == 1,
            _ => self.inverse_by_elimination(a).is_some(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_descend_below_two_to_the_sixty_two() {
        let p0 = prime(0);
        assert_eq!(p0, (1u64 << 62) - 57);
        assert!(prime(1) < p0 && is_prime(prime(1)));
        assert!((prime(1)..p0).skip(1).all(|n| !is_prime(n)));
    }

    #[test]
    fn montgomery_arithmetic_matches_plain_residues() {
        let p = prime(3);
        let f = Field::new(p);
        let a = f.integer(&Integer::from_i64(-123_456_789));
        let b = f.integer(&Integer::from_i64(987_654_321));
        let ab = f.mul(a, b);
        let expected =
            f.integer(&Integer::from_i64(-123_456_789).mul(&Integer::from_i64(987_654_321)));
        assert_eq!(ab, expected);
        assert_eq!(f.mul(a, f.inv(a).unwrap()), f.one());
        let half = f.rational(&Rational::from_ratio(1, 2).unwrap()).unwrap();
        assert_eq!(f.add(half, half), f.one());
        let big = Integer::from_i64(3).pow(200);
        let reduced = (0..200).fold(f.one(), |acc, _| {
            f.mul(acc, f.integer(&Integer::from_i64(3)))
        });
        assert_eq!(f.integer(&big), reduced);
    }

    #[test]
    fn one_generator_algebra_inverts_units_only() {
        let f = Field::new(prime(0));
        // t^2 - 2 and t^2 - 1 = (t - 1)(t + 1).
        let two = Algebra::new(
            f,
            &[vec![Integer::from_i64(-2), Integer::zero(), Integer::one()]],
        )
        .unwrap();
        let t = two.generator(0);
        let square = two.mul(&t, &t);
        assert_eq!(square, two.constant(f.integer(&Integer::from_i64(2))));
        let u = two.add(&t, &two.constant(f.one()));
        let inverse = two.inverse(&u).unwrap();
        assert_eq!(two.mul(&u, &inverse), two.constant(f.one()));
        let split = Algebra::new(
            f,
            &[vec![Integer::from_i64(-1), Integer::zero(), Integer::one()]],
        )
        .unwrap();
        let t = split.generator(0);
        let divisor = split.sub(&t, &split.constant(f.one()));
        assert!(split.inverse(&divisor).is_none());
        assert!(!split.is_unit(&divisor));
    }

    #[test]
    fn two_generator_algebra_multiplies_and_inverts() {
        let f = Field::new(prime(1));
        let polys = [
            vec![Integer::from_i64(-2), Integer::zero(), Integer::one()],
            vec![Integer::from_i64(-3), Integer::zero(), Integer::one()],
        ];
        let alg = Algebra::new(f, &polys).unwrap();
        let (s, t) = (alg.generator(0), alg.generator(1));
        let st = alg.mul(&s, &t);
        let six = alg.mul(&st, &st);
        assert_eq!(six, alg.constant(f.integer(&Integer::from_i64(6))));
        let u = alg.add(&s, &t);
        let inverse = alg.inverse(&u).unwrap();
        assert_eq!(alg.mul(&u, &inverse), alg.constant(f.one()));
    }
}
