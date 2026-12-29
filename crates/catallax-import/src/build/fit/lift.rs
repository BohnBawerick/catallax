//! Exact fractions that solve a square system, without long numbers on the way.
//!
//! Elimination over fractions makes numbers far longer than the answer's. Dixon
//! ("Exact solution of linear equations using p-adic expansions", Numerische
//! Mathematik 40, 1982) factors the system once modulo a prime of one word and
//! then finds the answer digit by digit in that prime, each digit from what the
//! ones before it left over. A fraction is read back from its digits by the
//! Euclidean algorithm once there are enough of them.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Integer, Rational, Refusal};

/// The prime 2^61 - 1.
const PRIME: u64 = (1 << 61) - 1;

fn times(a: u64, b: u64) -> u64 {
    let product = u128::from(a) * u128::from(b) % u128::from(PRIME);
    u64::try_from(product).expect("below the prime")
}

fn plus(a: u64, b: u64) -> u64 {
    (a + b) % PRIME
}

fn minus(a: u64, b: u64) -> u64 {
    (a + PRIME - b) % PRIME
}

fn inverse(a: u64) -> u64 {
    // Fermat: a to the power of the prime less two.
    let (mut result, mut square, mut power) = (1, a, PRIME - 2);
    while power > 0 {
        if power & 1 == 1 {
            result = times(result, square);
        }
        square = times(square, square);
        power >>= 1;
    }
    result
}

fn remainder(value: &Integer) -> u64 {
    let (_, rest) = value
        .div_rem_floor(&Integer::from_u64(PRIME))
        .expect("a nonzero prime");
    u64::try_from(rest.to_i64().expect("below the prime")).expect("not negative")
}

/// A number modulo the prime, which tells zero from rounding, beside its value
/// in binary64, which tells its size. A nonzero fraction passes for zero once in
/// 10^18 times, and the exact build finds out if one does.
#[derive(Clone, Copy, Debug)]
pub(super) struct Residue {
    modulo: u64,
    pub near: f64,
}

impl Residue {
    pub const ZERO: Self = Self {
        modulo: 0,
        near: 0.0,
    };
    pub const ONE: Self = Self {
        modulo: 1,
        near: 1.0,
    };

    pub fn of(value: &Rational) -> Self {
        Self {
            modulo: times(
                remainder(value.numerator()),
                inverse(remainder(value.denominator())),
            ),
            near: value.to_f64_nearest(),
        }
    }

    pub fn is_zero(self) -> bool {
        self.modulo == 0
    }

    pub fn plus(self, other: Self) -> Self {
        let modulo = plus(self.modulo, other.modulo);
        Self {
            modulo,
            near: if modulo == 0 {
                0.0
            } else {
                self.near + other.near
            },
        }
    }

    pub fn times(self, other: Self) -> Self {
        Self {
            modulo: times(self.modulo, other.modulo),
            near: self.near * other.near,
        }
    }

    pub fn negative(self) -> Self {
        Self {
            modulo: minus(0, self.modulo),
            near: -self.near,
        }
    }

    pub fn inverse(self) -> Self {
        Self {
            modulo: inverse(self.modulo),
            near: 1.0 / self.near,
        }
    }
}

/// A sparse system factored modulo the prime.
struct Factored {
    /// Row, the row taken from it, and how many times.
    steps: Vec<(usize, usize, u64)>,
    pivots: Vec<Pivot>,
}

/// Row, column, the inverse of its entry, and the row's later entries.
type Pivot = (usize, usize, u64, Vec<(usize, u64)>);

impl Factored {
    /// Eliminates the column the fewest rows read at each step, with its
    /// shortest row (Markowitz 1957). `None` for a singular system.
    fn new(mut rows: Vec<BTreeMap<usize, u64>>) -> Option<Self> {
        let count = rows.len();
        let mut readers: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); count];
        for (at, row) in rows.iter().enumerate() {
            for &column in row.keys() {
                readers[column].insert(at);
            }
        }
        let mut waiting: BTreeSet<(usize, usize)> = readers
            .iter()
            .enumerate()
            .map(|(column, rows)| (rows.len(), column))
            .collect();
        let mut found = Self {
            steps: Vec::new(),
            pivots: Vec::with_capacity(count),
        };
        while let Some((_, column)) = waiting.pop_first() {
            let pivot = readers[column]
                .iter()
                .copied()
                .min_by_key(|row| rows[*row].len())?;
            let mut row = std::mem::take(&mut rows[pivot]);
            let across = inverse(row.remove(&column)?);
            let recount = |waiting: &mut BTreeSet<(usize, usize)>, column, was: usize, now| {
                if was != now && waiting.remove(&(was, column)) {
                    waiting.insert((now, column));
                }
            };
            for &other in row.keys() {
                let was = readers[other].len();
                readers[other].remove(&pivot);
                recount(&mut waiting, other, was, was - 1);
            }
            let mut below = std::mem::take(&mut readers[column]);
            below.remove(&pivot);
            for target in below {
                let by = times(rows[target].remove(&column)?, across);
                for (&other, &value) in &row {
                    let held = rows[target].get(&other).copied();
                    let next = minus(held.unwrap_or(0), times(by, value));
                    let was = readers[other].len();
                    if next == 0 {
                        rows[target].remove(&other);
                        readers[other].remove(&target);
                    } else {
                        rows[target].insert(other, next);
                        readers[other].insert(target);
                    }
                    recount(&mut waiting, other, was, readers[other].len());
                }
                found.steps.push((target, pivot, by));
            }
            found
                .pivots
                .push((pivot, column, across, row.into_iter().collect()));
        }
        Some(found)
    }

    fn solve(&self, mut right: Vec<u64>) -> Vec<u64> {
        for &(target, source, by) in &self.steps {
            right[target] = minus(right[target], times(by, right[source]));
        }
        let mut found = vec![0; right.len()];
        for (row, column, across, later) in self.pivots.iter().rev() {
            let known = later.iter().fold(0, |sum, (other, value)| {
                plus(sum, times(*value, found[*other]))
            });
            found[*column] = times(minus(right[*row], known), *across);
        }
        found
    }

    fn size(&self) -> usize {
        self.steps.len()
            + self
                .pivots
                .iter()
                .map(|pivot| pivot.3.len() + 1)
                .sum::<usize>()
    }
}

/// The values that solve a square system of rows, each its entries by column and
/// its right side. `None` for a singular one, and when a value needs more than
/// `limbs` words.
pub(super) fn solve(
    rows: Vec<(Vec<(usize, Rational)>, Rational)>,
    limbs: u64,
    dec: &mut Decider,
) -> Result<Option<Vec<Rational>>, Refusal> {
    let count = rows.len();
    let mut whole: Vec<Vec<(usize, Integer)>> = Vec::with_capacity(count);
    let mut left: Vec<Integer> = Vec::with_capacity(count);
    for (row, right) in &rows {
        // The row times the least number that makes it whole.
        let mut all = right.denominator().clone();
        for (_, value) in row {
            let shared = all.gcd(value.denominator());
            let (more, _) = value
                .denominator()
                .div_rem_floor(&shared)
                .expect("a positive divisor");
            all = &all * &more;
        }
        let whole_of = |value: &Rational| {
            let (by, _) = all
                .div_rem_floor(value.denominator())
                .expect("a positive denominator");
            value.numerator() * &by
        };
        whole.push(
            row.iter()
                .map(|(at, value)| (*at, whole_of(value)))
                .collect(),
        );
        left.push(whole_of(right));
    }
    let entries: usize = whole.iter().map(Vec::len).sum();
    let factored = Factored::new(
        whole
            .iter()
            .map(|row| {
                row.iter()
                    .map(|(at, value)| (*at, remainder(value)))
                    .filter(|(_, value)| *value != 0)
                    .collect()
            })
            .collect(),
    );
    let Some(factored) = factored else {
        return Ok(None);
    };
    dec.charge_work((entries + factored.size()) as u64)?;
    let prime = Integer::from_u64(PRIME);
    let mut digits: Vec<Vec<u64>> = vec![Vec::new(); count];
    let mut values: Vec<Option<Rational>> = vec![None; count];
    // The answers of one system share most of their denominators. A value that is
    // whole over one already found costs a product and a remainder to read, where
    // the Euclidean algorithm takes a division for each bit or two.
    let mut shared = Integer::one();
    let mut stage = 4;
    loop {
        while digits.first().is_some_and(|digits| digits.len() < stage) {
            dec.charge_work(1 + ((entries + factored.size()) / 6) as u64)?;
            let next = factored.solve(left.iter().map(remainder).collect());
            for (left, row) in left.iter_mut().zip(&whole) {
                let mut rest = left.clone();
                for (at, value) in row {
                    if next[*at] != 0 {
                        rest = &rest - &(value * &Integer::from_u64(next[*at]));
                    }
                }
                let (quotient, _) = rest.div_rem_floor(&prime).expect("a nonzero prime");
                *left = quotient;
            }
            for (digits, next) in digits.iter_mut().zip(next) {
                digits.push(next);
            }
        }
        let modulus = (0..stage).fold(Integer::one(), |power, _| &power * &prime);
        // Every value is needed, so once one lacks digits the others can wait too.
        let mut open = false;
        for (value, digits) in values.iter_mut().zip(&digits) {
            if value.is_some() {
                continue;
            }
            let whole = digits.iter().rev().fold(Integer::zero(), |sum, digit| {
                &(&sum * &prime) + &Integer::from_u64(*digit)
            });
            *value = over(&whole, &shared, &modulus);
            if value.is_none() && !open {
                *value = read(whole, &modulus);
                if let Some(value) = value {
                    let more = &shared * &over_gcd(value.denominator(), &shared);
                    shared = if more.bit_length() < modulus.bit_length() / 4 {
                        more
                    } else {
                        value.denominator().clone()
                    };
                }
            }
            open |= value.is_none();
        }
        dec.charge_work(1 + (count * stage * stage) as u64 / 48)?;
        if !open {
            return Ok(values.into_iter().collect());
        }
        if stage as u64 > limbs + 4 {
            return Ok(None);
        }
        stage *= 2;
    }
}

/// `value` without what it shares with `other`.
fn over_gcd(value: &Integer, other: &Integer) -> Integer {
    let (rest, _) = value
        .div_rem_floor(&value.gcd(other))
        .expect("a positive divisor");
    rest
}

/// Whether a fraction is so short that it is the only one with its remainder.
/// Chance would give one of about the modulus's own length.
fn settled(above: &Integer, below: &Integer, modulus: &Integer) -> bool {
    above.bit_length() + below.bit_length() + 60 < modulus.bit_length()
}

/// The fraction over `below` with this remainder, if it is short enough to be the
/// only one.
fn over(whole: &Integer, below: &Integer, modulus: &Integer) -> Option<Rational> {
    let (_, rest) = (whole * below).div_rem_floor(modulus)?;
    let negative = &rest - modulus;
    let above = if negative.bit_length() < rest.bit_length() {
        negative
    } else {
        rest
    };
    if settled(&above, below, modulus) {
        Rational::new(above, below.clone())
    } else {
        None
    }
}

/// The fraction with this remainder, if it is short enough to be the only one.
fn read(whole: Integer, modulus: &Integer) -> Option<Rational> {
    let half = modulus.bit_length() / 2;
    let (mut above, mut below) = (modulus.clone(), whole);
    let (mut last, mut this) = (Integer::zero(), Integer::one());
    while below.bit_length() > half {
        let (times, rest) = above.div_rem_floor(&below)?;
        (above, below) = (below, rest);
        let next = &last - &(&times * &this);
        (last, this) = (this, next);
    }
    if settled(&below, &this, modulus) {
        Rational::new(below, this)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_chain_of_awkward_fractions_is_solved_exactly() {
        // x0 = 1/7, and each next one is 3/11 of the last plus 1/13: the answers
        // grow by a digit or two a step.
        let q = |a: i64, b: i64| Rational::from_ratio(a, b).unwrap();
        let rows: Vec<(Vec<(usize, Rational)>, Rational)> = (0..40)
            .map(|at| {
                if at == 0 {
                    (vec![(0, q(1, 1))], q(1, 7))
                } else {
                    (vec![(at - 1, q(-3, 11)), (at, q(1, 1))], q(1, 13))
                }
            })
            .collect();
        let found = solve(rows, 100, &mut Decider::default()).unwrap().unwrap();
        let mut expected = q(1, 7);
        for value in &found {
            assert_eq!(*value, expected);
            expected = &(&expected * &q(3, 11)) + &q(1, 13);
        }
        assert!(found[39].denominator().bit_length() > 130);
    }

    #[test]
    fn a_singular_system_and_a_long_answer_have_no_solution() {
        let q = |a: i64, b: i64| Rational::from_ratio(a, b).unwrap();
        let twice = vec![(vec![(0, q(1, 1)), (1, q(1, 1))], q(1, 1)); 2];
        assert!(
            solve(twice, 100, &mut Decider::default())
                .unwrap()
                .is_none()
        );
        let long = Rational::new(
            Integer::one(),
            &Integer::from_i64(10).pow(400) + &Integer::one(),
        )
        .unwrap();
        let rows = vec![(vec![(0, q(1, 1))], long.clone())];
        assert!(
            solve(rows.clone(), 4, &mut Decider::default())
                .unwrap()
                .is_none()
        );
        assert_eq!(
            solve(rows, 40, &mut Decider::default()).unwrap(),
            Some(vec![long])
        );
    }
}
