//! The least change that meets linear conditions exactly.
//!
//! Least squares in binary64 finds how far each unknown should move, and puts
//! each at a short number beside that. What the conditions still ask for is
//! rounding. [`Echelon`] picks the unknowns that make them hold exactly, the rest
//! stay at their short numbers, and [`super::lift`] gives the picked ones as
//! fractions. So every condition holds exactly, however the least squares
//! rounded.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Integer, Rational, Refusal};

use super::lift::{self, Residue};

/// A linear form over the unknowns.
#[derive(Clone, Debug)]
pub(super) struct Lin {
    terms: BTreeMap<usize, Rational>,
    constant: Rational,
}

impl Lin {
    pub fn constant(value: Rational) -> Self {
        Self {
            terms: BTreeMap::new(),
            constant: value,
        }
    }

    pub fn unknown(index: usize) -> Self {
        Self {
            terms: BTreeMap::from([(index, Rational::one())]),
            constant: Rational::zero(),
        }
    }

    /// This form with `by` times another added.
    pub fn plus(mut self, other: &Self, by: &Rational) -> Self {
        self.add(other, by);
        self
    }

    pub fn minus(self, other: &Self) -> Self {
        self.plus(other, &-Rational::one())
    }

    fn add(&mut self, other: &Self, by: &Rational) {
        if by.is_zero() {
            return;
        }
        self.constant = &self.constant + &(&other.constant * by);
        for (index, coefficient) in &other.terms {
            let term = coefficient * by;
            let sum = match self.terms.get(index) {
                Some(held) => held + &term,
                None => term,
            };
            if sum.is_zero() {
                self.terms.remove(index);
            } else {
                self.terms.insert(*index, sum);
            }
        }
    }

    pub fn at(&self, values: &[Rational]) -> Rational {
        self.terms
            .iter()
            .fold(self.constant.clone(), |sum, (index, coefficient)| {
                &sum + &(coefficient * &values[*index])
            })
    }

    /// The form's value where the unknowns are these binary64 numbers.
    pub fn near(&self, value: impl Fn(usize) -> f64) -> f64 {
        self.terms.iter().fold(
            self.constant.to_f64_nearest(),
            |sum, (index, coefficient)| sum + coefficient.to_f64_nearest() * value(*index),
        )
    }
}

/// One number the fit may move.
#[derive(Clone, Debug)]
pub(super) struct Unknown {
    /// The file's own number, where it writes this one.
    pub written: Option<Rational>,
    /// Where it starts.
    pub start: f64,
    /// Whether it belongs to a surface. Moving any other one moves nothing.
    pub wall: bool,
}

/// Whether a condition must hold.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub(super) enum Need {
    /// The surfaces do not fit together without it.
    Always,
    /// It only makes a meeting a rational one, so it gives way to the others.
    IfItFits,
    /// The file states it to its last digits, though no edge does.
    Held,
}

#[derive(Clone, Debug)]
pub(super) struct Condition {
    pub need: Need,
    pub form: Lin,
}

/// How much freer an unknown that moves nothing is.
const LOOSE: f64 = 32.0;
/// A coefficient this far below the condition's own is what rounding left of a
/// condition that others already meet.
const SPENT: f64 = 1e-8;
/// The part of a millimetre a free unknown is written to.
const PLACES: i64 = 1_000_000_000_000;
/// A written number this near the least change stays as it is.
const STAYS: f64 = 5e-13;
/// How far from the least change meeting a condition may put an unknown, in
/// millimetres.
const SLACK: f64 = 1e-7;
/// Numbers of this many words need no more shortening.
const SHORT: u64 = 16;
/// How often the longest number is cut down.
const ROUNDS: usize = 6;
/// What moving an unknown costs beside missing a condition. It holds back only
/// moves that a condition feels ten thousand times less than they are long:
/// those that two conditions ask for by saying the same up to rounding.
const DAMPING: f64 = 1e-4;

/// The unknowns' values. `pins` lists choices of unknowns to write short where
/// the conditions leave room, so that the numbers do not grow along a chain of
/// walls. The one with the shortest numbers is kept and cut down further. `None` when only numbers
/// of more than `limbs` would do.
pub(super) fn solve(
    unknowns: &[Unknown],
    conditions: &[Condition],
    pins: &[Vec<usize>],
    limbs: u64,
    dec: &mut Decider,
) -> Result<Option<Vec<Rational>>, Refusal> {
    let start: Vec<Rational> = unknowns
        .iter()
        .map(|unknown| {
            unknown.written.clone().unwrap_or_else(|| {
                Rational::from_f64_exact(unknown.start).unwrap_or_else(Rational::zero)
            })
        })
        .collect();
    let change = least_change(unknowns, conditions, &start, dec)?;
    let targets: Vec<Rational> = unknowns
        .iter()
        .zip(&start)
        .zip(&change)
        .map(|((unknown, start), change)| {
            if change.abs() < STAYS && unknown.written.is_some() {
                return start.clone();
            }
            let change = Rational::from_f64_exact(*change).unwrap_or_else(Rational::zero);
            let places = Rational::from_i64(PLACES);
            let half = Rational::from_ratio(1, 2).expect("nonzero");
            &Rational::from_integer((&(&(start + &change) * &places) + &half).floor()) / &places
        })
        .collect();
    // From here on every unknown is measured from its short number.
    let rest: Vec<Rational> = conditions
        .iter()
        .map(|condition| condition.form.at(&targets))
        .collect();
    let mut met = Echelon {
        unknowns,
        forms: BTreeMap::new(),
        picked: Vec::new(),
    };
    let mut order = Order::new(unknowns.len(), conditions);
    while let Some(next) = order.next(&met.forms) {
        let mut row = Row {
            terms: BTreeMap::new(),
            rest: Residue::of(&rest[next]),
        };
        for (index, value) in &conditions[next].form.terms {
            row.terms.insert(*index, Residue::of(value));
        }
        met.take(row, next, &order.left, dec)?;
    }
    let found = Found {
        met,
        order,
        conditions,
        targets,
        rest,
    };
    let mut best: Option<Choice> = None;
    let mut choices: Vec<Vec<usize>> = pins.to_vec();
    choices.push(Vec::new());
    choices.dedup();
    for pins in choices {
        // A choice whose numbers grow longer than the best one's is dropped as soon
        // as they do.
        let limbs = best.as_ref().map_or(limbs, |best| best.longest);
        if let Some(choice) = found.with(pins, limbs, dec)?
            && best
                .as_ref()
                .is_none_or(|best| choice.longest < best.longest)
        {
            best = Some(choice);
        }
    }
    // Numbers grow from one end of a chain to the other. Fixing the unknowns
    // half way along at short numbers halves the longest.
    for _ in 0..ROUNDS {
        let Some(held) = best.as_ref().filter(|best| best.longest > SHORT) else {
            break;
        };
        let middle = held.longest * 2 / 5..held.longest * 7 / 10;
        let halves: Vec<usize> = (0..unknowns.len())
            .filter(|&index| middle.contains(&held.values[index].limbs()))
            .collect();
        let mut shorter = None;
        for order in [
            [halves.as_slice(), held.pins.as_slice()],
            [held.pins.as_slice(), halves.as_slice()],
        ] {
            let choice = found.with(order.concat(), held.longest, dec)?;
            if let Some(choice) = choice.filter(|choice| choice.longest < held.longest) {
                shorter = Some(choice);
                break;
            }
        }
        match shorter {
            Some(choice) => best = Some(choice),
            None => break,
        }
    }
    Ok(best.map(|best| best.values))
}

/// The conditions with the unknowns picked to meet them, before any choice of
/// short numbers.
struct Found<'c> {
    met: Echelon<'c>,
    order: Order<'c>,
    conditions: &'c [Condition],
    targets: Vec<Rational>,
    rest: Vec<Rational>,
}

/// The unknowns' values with these ones at their short numbers, where the
/// conditions leave room.
struct Choice {
    pins: Vec<usize>,
    longest: u64,
    values: Vec<Rational>,
}

impl Found<'_> {
    fn with(
        &self,
        pins: Vec<usize>,
        limbs: u64,
        dec: &mut Decider,
    ) -> Result<Option<Choice>, Refusal> {
        let mut met = self.met.clone();
        for &pin in &pins {
            let row = Row {
                terms: BTreeMap::from([(pin, Residue::ONE)]),
                rest: Residue::ZERO,
            };
            met.take(row, self.conditions.len() + pin, &self.order.left, dec)?;
        }
        let columns: BTreeMap<usize, usize> = met
            .picked
            .iter()
            .enumerate()
            .map(|(at, (_, pivot))| (*pivot, at))
            .collect();
        let rows = met
            .picked
            .iter()
            .map(|(row, _)| match self.conditions.get(*row) {
                Some(condition) => (
                    condition
                        .form
                        .terms
                        .iter()
                        .filter_map(|(index, value)| Some((*columns.get(index)?, value.clone())))
                        .collect(),
                    -&self.rest[*row],
                ),
                None => (
                    vec![(columns[&(row - self.conditions.len())], Rational::one())],
                    Rational::zero(),
                ),
            })
            .collect();
        let Some(found) = lift::solve(rows, limbs, dec)? else {
            return Ok(None);
        };
        let mut values = self.targets.clone();
        for ((_, pivot), by) in met.picked.iter().zip(found) {
            values[*pivot] = &values[*pivot] + &by;
        }
        let longest = values.iter().map(Rational::limbs).max().unwrap_or(0);
        Ok((longest <= limbs).then_some(Choice {
            pins,
            longest,
            values,
        }))
    }
}

/// The order conditions are met in: those that must hold first, and of those the
/// one with an unknown the fewest others read. Its number then reaches the
/// fewest of them, as in Markowitz's rule for sparse elimination (1957), so that
/// the numbers stay short and near where they arise.
struct Order<'c> {
    conditions: &'c [Condition],
    /// How many conditions still to be met read each unknown.
    left: Vec<usize>,
    readers: Vec<Vec<usize>>,
    waiting: BTreeSet<Place>,
    held: Vec<Option<Place>>,
}

/// Need, fewest readers of one of its unknowns, length and index.
type Place = (Need, usize, usize, usize);

impl<'c> Order<'c> {
    fn new(unknowns: usize, conditions: &'c [Condition]) -> Self {
        let mut readers = vec![Vec::new(); unknowns];
        for (at, condition) in conditions.iter().enumerate() {
            for &index in condition.form.terms.keys() {
                readers[index].push(at);
            }
        }
        let left: Vec<usize> = readers.iter().map(Vec::len).collect();
        let held: Vec<Option<Place>> = conditions
            .iter()
            .enumerate()
            .map(|(at, condition)| {
                let fewest = condition.form.terms.keys().map(|index| left[*index]).min();
                Some((
                    condition.need,
                    fewest.unwrap_or(0),
                    condition.form.terms.len(),
                    at,
                ))
            })
            .collect();
        Self {
            conditions,
            left,
            readers,
            waiting: held.iter().flatten().copied().collect(),
            held,
        }
    }

    fn next<T>(&mut self, solved: &BTreeMap<usize, T>) -> Option<usize> {
        let place = self.waiting.pop_first()?;
        let next = place.3;
        self.held[next] = None;
        let mut touched = BTreeSet::new();
        for &index in self.conditions[next].form.terms.keys() {
            self.left[index] -= 1;
            touched.extend(self.readers[index].iter().copied());
        }
        for at in touched {
            let Some(place) = self.held[at] else { continue };
            let fewest = self.conditions[at]
                .form
                .terms
                .keys()
                .filter(|index| !solved.contains_key(index))
                .map(|index| self.left[*index])
                .min()
                .unwrap_or(usize::MAX);
            if fewest != place.1 {
                self.waiting.remove(&place);
                let place = (place.0, fewest, place.2, at);
                self.waiting.insert(place);
                self.held[at] = Some(place);
            }
        }
        Some(next)
    }
}

/// A condition as numbers to one word: enough to tell which others it repeats
/// and how far it is from holding.
#[derive(Clone)]
struct Row {
    terms: BTreeMap<usize, Residue>,
    rest: Residue,
}

impl Row {
    fn add(&mut self, other: &Self, by: Residue) {
        self.rest = self.rest.plus(other.rest.times(by));
        for (index, value) in &other.terms {
            let held = self.terms.get(index).copied().unwrap_or(Residue::ZERO);
            let sum = held.plus(value.times(by));
            if sum.is_zero() {
                self.terms.remove(index);
            } else {
                self.terms.insert(*index, sum);
            }
        }
    }
}

/// The unknowns that make the conditions hold, each written over ones that were
/// still free when it was picked.
#[derive(Clone)]
struct Echelon<'u> {
    unknowns: &'u [Unknown],
    /// Each picked unknown's place in the order they were picked, and its form.
    forms: BTreeMap<usize, (usize, Row)>,
    /// Which condition gave which unknown.
    picked: Vec<(usize, usize)>,
}

impl Echelon<'_> {
    /// Picks an unknown to make one more condition hold. A condition that others
    /// repeat needs none. One they contradict is left unmet: the exact build,
    /// which trusts nothing here, then refuses the solid.
    fn take(
        &mut self,
        mut row: Row,
        id: usize,
        left: &[usize],
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let largest = |row: &Row| {
            row.terms
                .values()
                .map(|value| value.near.abs())
                .fold(0.0, f64::max)
        };
        let scale = largest(&row);
        // A form only reads unknowns picked after its own, so writing out the
        // earliest first meets each once.
        let mut known: BTreeSet<(usize, usize)> = row
            .terms
            .keys()
            .filter_map(|index| Some((self.forms.get(index)?.0, *index)))
            .collect();
        let mut work = 1 + row.terms.len() as u64;
        while let Some((_, index)) = known.pop_first() {
            let Some(by) = row.terms.remove(&index) else {
                continue;
            };
            let form = &self.forms[&index].1;
            work += form.terms.len() as u64;
            row.add(form, by);
            known.extend(
                form.terms
                    .keys()
                    .filter_map(|index| Some((self.forms.get(index)?.0, *index))),
            );
        }
        dec.charge_work(work)?;
        let most = largest(&row);
        if most <= SPENT * scale {
            return Ok(());
        }
        // One no other condition reads goes first, then one no surface reads,
        // then one the fewest read. Of equal ones a number that is long already
        // goes, so that short ones stay as the file writes them.
        let long_from = Integer::from_i64(10_000_000);
        let near = |value: &Residue| (row.rest.near / value.near).abs() <= SLACK;
        let pivot = row
            .terms
            .iter()
            .filter(|(_, value)| value.near.abs() * 4.0 >= most && near(value))
            .max_by(|(a, x), (b, y)| {
                let rank = |index: usize| {
                    let unknown = &self.unknowns[index];
                    let long = unknown
                        .written
                        .as_ref()
                        .is_none_or(|value| value.denominator() > &long_from);
                    (
                        left[index] == 0,
                        !unknown.wall,
                        std::cmp::Reverse(left[index]),
                        long,
                    )
                };
                rank(**a)
                    .cmp(&rank(**b))
                    .then(x.near.abs().total_cmp(&y.near.abs()))
            })
            .map(|(index, _)| *index);
        let Some(pivot) = pivot else {
            return Ok(());
        };
        let by = row.terms.remove(&pivot).expect("the pivot");
        let mut form = Row {
            terms: BTreeMap::new(),
            rest: Residue::ZERO,
        };
        form.add(&row, by.inverse().times(Residue::ONE.negative()));
        self.forms.insert(pivot, (self.picked.len(), form));
        self.picked.push((id, pivot));
        Ok(())
    }
}

/// The smallest change that meets the conditions, by conjugate gradients on
/// the normal equations (Hestenes and Stiefel 1952). Started from no change it
/// ends at the smallest one, whether or not the conditions are independent. It
/// stops once they hold to a fraction of what a written number is off by.
/// Damping (Levenberg 1944) keeps it from chasing the difference between two
/// conditions that say the same up to rounding.
fn least_change(
    unknowns: &[Unknown],
    conditions: &[Condition],
    start: &[Rational],
    dec: &mut Decider,
) -> Result<Vec<f64>, Refusal> {
    let weight: Vec<f64> = unknowns
        .iter()
        .map(|unknown| if unknown.wall { 1.0 } else { LOOSE })
        .collect();
    let mut rows: Vec<Vec<(usize, f64)>> = Vec::with_capacity(conditions.len());
    let mut rest: Vec<f64> = Vec::with_capacity(conditions.len());
    for condition in conditions {
        let form = &condition.form;
        dec.charge_work(1 + form.terms.len() as u64)?;
        let row: Vec<(usize, f64)> = form
            .terms
            .iter()
            .map(|(index, value)| (*index, value.to_f64_nearest() * weight[*index]))
            .collect();
        let size = row
            .iter()
            .map(|(_, value)| value * value)
            .sum::<f64>()
            .sqrt();
        if size == 0.0 {
            continue;
        }
        rest.push(-form.at(start).to_f64_nearest() / size);
        rows.push(
            row.into_iter()
                .map(|(index, value)| (index, value / size))
                .collect(),
        );
    }
    let entries: usize = rows.iter().map(Vec::len).sum();
    let back = |of: &[f64]| {
        let mut sum = vec![0.0; unknowns.len()];
        for (row, by) in rows.iter().zip(of) {
            for (index, value) in row {
                sum[*index] += value * by;
            }
        }
        sum
    };
    let square = |of: &[f64]| of.iter().map(|value| value * value).sum::<f64>();
    let mut found = vec![0.0; unknowns.len()];
    let mut slope = back(&rest);
    let mut along = slope.clone();
    let mut size = square(&slope);
    let end = size * 1e-28;
    for _ in 0..(2 * unknowns.len()).clamp(50, 4000) {
        let met = rest.iter().all(|value| value.abs() < STAYS / 4.0);
        if met || size <= end || size == 0.0 {
            break;
        }
        dec.charge_work(1 + entries as u64 / 64)?;
        let step: Vec<f64> = rows
            .iter()
            .map(|row| row.iter().map(|(index, value)| value * along[*index]).sum())
            .collect();
        let by = size / (square(&step) + DAMPING * DAMPING * square(&along));
        if !by.is_finite() {
            break;
        }
        for (value, along) in found.iter_mut().zip(&along) {
            *value += by * along;
        }
        for (value, step) in rest.iter_mut().zip(&step) {
            *value -= by * step;
        }
        slope = back(&rest);
        for (slope, value) in slope.iter_mut().zip(&found) {
            *slope -= DAMPING * DAMPING * value;
        }
        let now = square(&slope);
        let keep = now / size;
        for (along, slope) in along.iter_mut().zip(&slope) {
            *along = slope + keep * *along;
        }
        size = now;
    }
    Ok(found
        .into_iter()
        .zip(weight)
        .map(|(value, weight)| value * weight)
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn q(text: &str) -> Rational {
        Rational::parse(text).unwrap()
    }

    fn wall(value: &str) -> Unknown {
        Unknown {
            written: Some(q(value)),
            start: q(value).to_f64_nearest(),
            wall: true,
        }
    }

    /// Two conditions that agree only up to rounding: the second leaves nothing
    /// to choose, so it must not move an unknown by the whole of its rounding
    /// divided by a coefficient near zero.
    #[test]
    fn what_rounding_leaves_of_a_condition_moves_nothing() {
        let unknowns = [wall("1.0000000000001"), wall("2")];
        let form = |a: &str, b: &str, c: &str| {
            Lin::constant(q(c))
                .plus(&Lin::unknown(0), &q(a))
                .plus(&Lin::unknown(1), &q(b))
        };
        let conditions = [
            form("1", "1", "-3"),
            form("1", "1.000000000000001", "-3.000000000001"),
        ]
        .map(|form| Condition {
            need: Need::Always,
            form,
        });
        let values = solve(&unknowns, &conditions, &[], 100, &mut Decider::default())
            .unwrap()
            .unwrap();
        assert_eq!(&values[0] + &values[1], q("3"));
        for (value, written) in values.iter().zip(["1", "2"]) {
            assert!((value - &q(written)).abs() < q("0.000000001"), "{value}");
        }
    }
}
