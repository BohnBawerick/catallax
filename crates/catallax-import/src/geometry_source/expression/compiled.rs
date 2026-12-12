//! A chart's three expressions as one program of enclosing steps.
//!
//! [`Expr::evaluate`] walks its tree. A node several terms share is visited
//! once for each of them, and every constant is enclosed again at each visit,
//! which was most of a sample's time and nearly all of its charge. This
//! program runs each distinct step once, on constants enclosed once per working
//! precision, and returns the balls the walk returns, bit for bit.
//!
//! A sample is charged for what it does: a unit a step, and a sine or a
//! cosine at [`TURN`]. The chart encloses its constants at the first sample
//! at each precision and charges them to no request ([`Kept`]).
//!
//! The program declines, and the caller walks, at a singularity, at a
//! failed constant enclosure, and while the number types would not enclose
//! a value the same way every time
//! (`enclosure_price_is_fixed`).

use super::{Expr, MappingError, Node, Triple};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, SmallBall, SmallBalls};
use std::borrow::Cow;
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex};

/// What a sine or a cosine is tallied at: about the ball operations of its
/// series at the working precision of a sample.
pub(in crate::geometry_source) const TURN: u64 = 64;

/// Chart constants enclosed once per working precision and charged to no request.
#[derive(Debug)]
pub(in crate::geometry_source) struct Kept<T>(Mutex<BTreeMap<u32, Arc<T>>>);

impl<T> Default for Kept<T> {
    fn default() -> Self {
        Self(Mutex::default())
    }
}

impl<T> Kept<T> {
    /// The constants at `bits`, or `None` when the caller must enclose them.
    pub(in crate::geometry_source) fn at(
        &self,
        bits: u32,
        dec: &Decider,
        enclose: impl FnOnce(&mut Decider) -> Result<T, MappingError>,
    ) -> Result<Option<Arc<T>>, MappingError> {
        if let Some(found) = self.0.lock().unwrap().get(&bits).cloned() {
            return Ok(Some(found));
        }
        let found = match catallax_numbers::uncharged_memo(|| {
            let mut own = Decider::new(*dec.policy());
            own.set_deadline(dec.deadline());
            enclose(&mut own)
        }) {
            Ok(found) => Some(found),
            Err(MappingError::Geometry(refusal)) if refusal.code == "numbers.deadline" => {
                return Err(refusal.into());
            }
            Err(_) => None,
        };
        dec.check_deadline_if_set()?;
        let Some(found) = found else {
            return Ok(None);
        };
        Ok(Some(Arc::clone(
            self.0
                .lock()
                .unwrap()
                .entry(bits)
                .or_insert_with(|| Arc::new(found)),
        )))
    }
}

#[derive(Clone, Copy, Debug)]
enum Step {
    /// The constant at this place among the program's constants.
    Constant(usize),
    Parameter(usize),
    Add(usize, usize),
    Mul(usize, usize),
    Reciprocal(usize),
    Sqrt(usize),
    Sin(usize),
    Cos(usize),
    Exp(usize),
}

impl Step {
    fn price(&self) -> u64 {
        match self {
            Self::Sin(_) | Self::Cos(_) => TURN,
            _ => 1,
        }
    }

    fn unary(self, value: &Ball) -> Option<Ball> {
        match self {
            Self::Reciprocal(_) => value.recip(),
            Self::Sqrt(_) => {
                if value.lo() < Rational::zero() {
                    return None;
                }
                value.sqrt()
            }
            Self::Sin(_) => Some(value.sin()),
            Self::Cos(_) => Some(value.cos()),
            Self::Exp(_) => Some(value.exp()),
            _ => unreachable!(),
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Pi,
    Parameter(usize),
    Add(usize, usize),
    Mul(usize, usize),
    Reciprocal(usize),
    Sqrt(usize),
    Sin(usize),
    Cos(usize),
    Exp(usize),
}

/// What a constant of the program encloses.
#[derive(Debug)]
enum Constant {
    Value(Real),
    Pi,
}

#[derive(Debug)]
pub(in crate::geometry_source) struct Compiled {
    steps: Vec<Step>,
    outputs: [usize; 3],
    constants: Vec<Constant>,
    /// What one sample is charged: a unit a step, and a sine or a cosine
    /// at [`TURN`].
    tally: u64,
    kept: Kept<Constants>,
}

#[derive(Debug)]
struct Constants {
    balls: Vec<Ball>,
    small: Option<Vec<SmallBall>>,
}

#[derive(Debug)]
enum Stopped {
    Incomplete(usize),
    Deadline(usize, Refusal),
}

struct Compiler {
    steps: Vec<Step>,
    constants: Vec<Constant>,
    by_value: BTreeMap<Rational, usize>,
    by_key: BTreeMap<Key, usize>,
    /// The step of each node, by its address.
    seen: BTreeMap<usize, usize>,
}

impl Compiler {
    fn keyed(&mut self, key: Key, step: Step) -> usize {
        *self.by_key.entry(key).or_insert_with(|| {
            self.steps.push(step);
            self.steps.len() - 1
        })
    }

    fn constant(&mut self, constant: Constant) -> usize {
        self.constants.push(constant);
        self.steps.push(Step::Constant(self.constants.len() - 1));
        self.steps.len() - 1
    }

    fn step(&mut self, expression: &Expr) -> usize {
        // A shared node is one allocation, so its address names it.
        let node = Arc::as_ptr(&expression.0) as usize;
        if let Some(found) = self.seen.get(&node) {
            return *found;
        }
        let found = match expression.0.as_ref() {
            Node::Constant(value) => {
                // The decider encloses a rational it knows is defined from
                // the rational alone, so equal ones are one constant. Any
                // other constant is its own node's.
                match value.as_rational().filter(|_| value.is_known_defined()) {
                    Some(rational) => match self.by_value.get(&rational) {
                        Some(step) => *step,
                        None => {
                            let step = self.constant(Constant::Value(value.clone()));
                            self.by_value.insert(rational, step);
                            step
                        }
                    },
                    None => self.constant(Constant::Value(value.clone())),
                }
            }
            Node::Pi => match self.by_key.get(&Key::Pi) {
                Some(step) => *step,
                None => {
                    let step = self.constant(Constant::Pi);
                    self.by_key.insert(Key::Pi, step);
                    step
                }
            },
            Node::Parameter(axis) => self.keyed(Key::Parameter(*axis), Step::Parameter(*axis)),
            Node::Add(a, b) => {
                let (a, b) = (self.step(a), self.step(b));
                self.keyed(Key::Add(a, b), Step::Add(a, b))
            }
            Node::Mul(a, b) => {
                let (a, b) = (self.step(a), self.step(b));
                self.keyed(Key::Mul(a, b), Step::Mul(a, b))
            }
            // The walk divides by multiplying with the reciprocal.
            Node::Div(a, b) => {
                let (a, b) = (self.step(a), self.step(b));
                let reciprocal = self.keyed(Key::Reciprocal(b), Step::Reciprocal(b));
                self.keyed(Key::Mul(a, reciprocal), Step::Mul(a, reciprocal))
            }
            Node::Sqrt(a) => {
                let a = self.step(a);
                self.keyed(Key::Sqrt(a), Step::Sqrt(a))
            }
            Node::Sin(a) => {
                let a = self.step(a);
                self.keyed(Key::Sin(a), Step::Sin(a))
            }
            Node::Cos(a) => {
                let a = self.step(a);
                self.keyed(Key::Cos(a), Step::Cos(a))
            }
            Node::Exp(a) => {
                let a = self.step(a);
                self.keyed(Key::Exp(a), Step::Exp(a))
            }
        };
        self.seen.insert(node, found);
        found
    }
}

impl Compiled {
    /// The program of `coordinates`.
    pub(in crate::geometry_source) fn new(coordinates: &Triple) -> Self {
        let mut compiler = Compiler {
            steps: Vec::new(),
            constants: Vec::new(),
            by_value: BTreeMap::new(),
            by_key: BTreeMap::new(),
            seen: BTreeMap::new(),
        };
        let outputs = [0, 1, 2].map(|axis| compiler.step(&coordinates[axis]));
        let tally = compiler.steps.iter().map(Step::price).sum();
        Self {
            tally,
            steps: compiler.steps,
            outputs,
            constants: compiler.constants,
            kept: Kept::default(),
        }
    }

    /// Returns the walk's balls, or `None` if the caller must walk. Charges
    /// through the last step attempted, including a failed reciprocal or root.
    pub(in crate::geometry_source) fn evaluate(
        &self,
        parameters: &[Ball],
        bits: u32,
        dec: &mut Decider,
    ) -> Result<Option<[Ball; 3]>, MappingError> {
        if !catallax_numbers::enclosure_price_is_fixed() {
            return Ok(None);
        }
        dec.check_deadline_if_set()?;
        // Most samples can run every step. Near the limit, leave room for
        // the one checkpoint on the actual debit and never execute a step
        // whose price would exceed the allowance.
        let steps = if dec.can_charge_work(self.tally) {
            &self.steps[..]
        } else {
            let mut price = 0;
            let count = self
                .steps
                .iter()
                .take_while(|step| {
                    price += step.price();
                    dec.can_charge_work(price)
                })
                .count();
            if count == 0 {
                return Ok(None);
            }
            &self.steps[..count]
        };
        let constants = self.kept.at(bits, dec, |own| {
            let balls = self
                .constants
                .iter()
                .map(|constant| {
                    Ok(match constant {
                        Constant::Value(value) => own.enclose_at(value, bits)?,
                        Constant::Pi => Ball::pi_checked(bits, own)?,
                    })
                })
                .collect::<Result<Vec<_>, MappingError>>()?;
            let small = balls
                .iter()
                .map(|ball| SmallBall::of(ball).filter(|_| ball.precision() == bits))
                .collect();
            Ok(Constants { balls, small })
        })?;
        let Some(constants) = constants else {
            return Ok(None);
        };
        let point = match &constants.small {
            Some(small) => self.run_small(parameters, &constants.balls, small, bits, steps, dec),
            None => self.run(parameters, &constants.balls, Vec::new(), steps, dec),
        };
        let (attempted, sample) = match point {
            Ok(point) => (self.steps.len(), Ok(Some(point))),
            Err(Stopped::Incomplete(attempted)) => (attempted, Ok(None)),
            Err(Stopped::Deadline(attempted, refusal)) => (attempted, Err(refusal.into())),
        };
        if attempted != 0 {
            let charge = if attempted == self.steps.len() {
                self.tally
            } else {
                steps[..attempted].iter().map(Step::price).sum()
            };
            dec.charge_work(charge)?;
        }
        sample
    }

    fn run_small(
        &self,
        parameters: &[Ball],
        constants: &[Ball],
        small: &[SmallBall],
        bits: u32,
        steps: &[Step],
        dec: &Decider,
    ) -> Result<[Ball; 3], Stopped> {
        let mut balls = SmallBalls::new(bits);
        let mut values: Vec<SmallBall> = Vec::with_capacity(steps.len());
        let timed = dec.deadline().is_some();
        for &step in steps {
            if timed && let Err(refusal) = dec.check_deadline_if_set() {
                balls.counted();
                return Err(Stopped::Deadline(values.len(), refusal));
            }
            let mut completed = None;
            let value = match step {
                Step::Constant(index) => Some(small[index]),
                Step::Parameter(axis) => {
                    let Some(parameter) = parameters.get(axis) else {
                        balls.counted();
                        return Err(Stopped::Incomplete(values.len() + 1));
                    };
                    SmallBall::of(parameter).filter(|_| parameter.precision() == bits)
                }
                Step::Add(a, b) => balls.add(&values[a], &values[b]),
                Step::Mul(a, b) => balls.mul(&values[a], &values[b]),
                Step::Reciprocal(a)
                | Step::Sqrt(a)
                | Step::Sin(a)
                | Step::Cos(a)
                | Step::Exp(a) => {
                    let Some(ball) = step.unary(&values[a].ball(bits)) else {
                        balls.counted();
                        return Err(Stopped::Incomplete(values.len() + 1));
                    };
                    let value = SmallBall::of(&ball);
                    completed = Some(ball);
                    value
                }
            };
            let Some(value) = value else {
                balls.counted();
                let mut wide = Vec::with_capacity(steps.len());
                wide.extend(values.iter().map(|value| Cow::Owned(value.ball(bits))));
                wide.extend(completed.map(Cow::Owned));
                let attempted = values.len() + 1;
                return self.run(parameters, constants, wide, steps, dec).map_err(
                    |stop| match stop {
                        Stopped::Deadline(count, refusal) => {
                            Stopped::Deadline(count.max(attempted), refusal)
                        }
                        stop => stop,
                    },
                );
            };
            values.push(value);
        }
        balls.counted();
        if values.len() != self.steps.len() {
            return Err(Stopped::Incomplete(values.len()));
        }
        Ok(self.outputs.map(|output| values[output].ball(bits)))
    }

    fn run<'a>(
        &self,
        parameters: &'a [Ball],
        constants: &'a [Ball],
        mut values: Vec<Cow<'a, Ball>>,
        steps: &[Step],
        dec: &Decider,
    ) -> Result<[Ball; 3], Stopped> {
        values.reserve(steps.len() - values.len());
        let timed = dec.deadline().is_some();
        for &step in &steps[values.len()..] {
            if timed && let Err(refusal) = dec.check_deadline_if_set() {
                return Err(Stopped::Deadline(values.len(), refusal));
            }
            let value = match step {
                Step::Constant(index) => Cow::Borrowed(&constants[index]),
                Step::Parameter(axis) => Cow::Borrowed(
                    parameters
                        .get(axis)
                        .ok_or(Stopped::Incomplete(values.len() + 1))?,
                ),
                Step::Add(a, b) => Cow::Owned(values[a].as_ref() + values[b].as_ref()),
                Step::Mul(a, b) => Cow::Owned(values[a].as_ref() * values[b].as_ref()),
                Step::Reciprocal(a)
                | Step::Sqrt(a)
                | Step::Sin(a)
                | Step::Cos(a)
                | Step::Exp(a) => Cow::Owned(
                    step.unary(&values[a])
                        .ok_or(Stopped::Incomplete(values.len() + 1))?,
                ),
            };
            values.push(value);
        }
        if values.len() != self.steps.len() {
            return Err(Stopped::Incomplete(values.len()));
        }
        Ok(self.outputs.map(|output| values[output].as_ref().clone()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{TestDeadline, TestDeadlinePoint, with_operation_budget};

    fn rational(text: &str) -> Expr {
        Expr::rational(Rational::parse(text).unwrap())
    }

    /// A rational span as the chart compiler writes one: each term its own
    /// chain of powers, and one weight under all three coordinates. With
    /// `turned` it is swept by an angle in degrees about an axis of
    /// irrational components.
    fn span(turned: bool) -> Triple {
        let (u, v) = (Expr::parameter(0), Expr::parameter(1));
        let polynomial = |seed: i64| {
            let mut sum = Expr::integer(0);
            for i in 0..4u32 {
                for j in 0..4u32 {
                    let coefficient = rational(&format!(
                        "{}.{}",
                        (seed * 37 + i64::from(i) * 11 - i64::from(j) * 29) % 500,
                        137 + 91 * i + 7 * j
                    ));
                    sum = sum.add(&coefficient.mul(&u.pow(i)).mul(&v.pow(j)));
                }
            }
            sum
        };
        let weight = rational("2").add(&rational("0.25").mul(&u)).add(&v.pow(2));
        let point = [1, 2, 3].map(|seed| polynomial(seed).div(&weight));
        if !turned {
            return point;
        }
        let third = Expr::constant(&Real::from_i64(1) / &Real::from_i64(3).sqrt());
        let angle = v.mul(&Expr::pi()).mul(&rational("0.0625"));
        [
            point[0].mul(&angle.cos()).add(&third.mul(&point[1])),
            point[0].mul(&angle.sin()).add(&third.mul(&point[2])),
            point[2].add(&third.mul(&point[0])).add(&third.sqrt()),
        ]
    }

    fn balls(at: [f64; 2]) -> [Ball; 2] {
        at.map(|value| Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), 96))
    }

    fn walk(chart: &Triple, at: [f64; 2], dec: &mut Decider) -> Option<[Ball; 3]> {
        let parameters = balls(at);
        let mut point = Vec::new();
        for coordinate in chart {
            point.push(coordinate.evaluate(&parameters, 96, dec).ok()?);
        }
        point.try_into().ok()
    }

    fn bits(point: &[Ball; 3]) -> [(Rational, Rational, u32); 3] {
        point
            .each_ref()
            .map(|ball| (ball.mid(), ball.rad(), ball.precision()))
    }

    #[test]
    fn the_program_returns_the_walks_balls() {
        for turned in [false, true] {
            let chart = span(turned);
            let compiled = Compiled::new(&chart);
            for place in [[0.25, 0.5], [0.3, -1.75], [5.0, 0.001]] {
                let mut walking = Decider::default();
                let (expected, walked) =
                    with_operation_budget(u64::MAX, || walk(&chart, place, &mut walking).unwrap());
                let mut running = Decider::default();
                let (found, ran) = with_operation_budget(u64::MAX, || {
                    compiled.evaluate(&balls(place), 96, &mut running).unwrap()
                });
                assert_eq!(bits(&found.unwrap()), bits(&expected), "{turned} {place:?}");
                // The walk encloses every constant at every visit.
                assert!(walked.used > 10 * ran.used, "{turned} {place:?}");
                // Machine words and big integers make the same balls, and
                // this chart fits the words.
                let constants = Arc::clone(&compiled.kept.0.lock().unwrap()[&96]);
                let small = constants.small.as_deref().unwrap();
                let words = compiled
                    .run_small(
                        &balls(place),
                        &constants.balls,
                        small,
                        96,
                        &compiled.steps,
                        &running,
                    )
                    .unwrap();
                let big = compiled
                    .run(
                        &balls(place),
                        &constants.balls,
                        Vec::new(),
                        &compiled.steps,
                        &running,
                    )
                    .unwrap();
                assert_eq!(bits(&words), bits(&big), "{turned} {place:?}");
            }
        }
    }

    #[test]
    fn every_sample_pays_for_distinct_steps_at_the_specified_tariff() {
        let shifted = || Expr::parameter(0).add(&rational("0.125"));
        let chart = [shifted().sin(), shifted().cos(), shifted().mul(&shifted())];
        let compiled = Compiled::new(&chart);
        let parameter_constant_add_and_multiply = 4;
        let sine_and_cosine = 2 * 64;
        let tally = parameter_constant_add_and_multiply + sine_and_cosine;
        let parameters = balls([0.25, 0.5]);
        let sample = |limit| {
            let mut dec = Decider::default();
            let (point, work) =
                with_operation_budget(limit, || compiled.evaluate(&parameters, 96, &mut dec));
            (point, work, dec.stats().work)
        };
        let (cold, cold_work, cold_charge) = sample(tally + 1);
        let (warm, warm_work, warm_charge) = sample(tally + 1);
        assert_eq!(bits(&cold.unwrap().unwrap()), bits(&warm.unwrap().unwrap()));
        for (work, charge) in [(cold_work, cold_charge), (warm_work, warm_charge)] {
            assert_eq!(charge, tally);
            assert_eq!(work.used, tally + 1);
            assert!(!work.exhausted);
        }
        assert_eq!(cold_work.uncharged, warm_work.uncharged);
        assert_eq!(cold_work.refunded, warm_work.refunded);
        let (short, work) = with_operation_budget(tally - 1, || {
            Compiled::new(&chart).evaluate(&parameters, 96, &mut Decider::default())
        });
        // The sine fits; the following cosine does not. Its 64 units are
        // neither executed nor debited, and the caller can still walk.
        assert!(short.unwrap().is_none());
        assert_eq!(work.used, 3 + TURN + 1);
        assert!(!work.exhausted);
    }

    #[test]
    fn compiled_deadline_charges_only_the_attempted_prefix() {
        let u = Expr::parameter(0);
        let compiled = Compiled::new(&[u.exp(), Expr::parameter(1).exp(), rational("1/3")]);
        for (bits, input_bits, checkpoint, prefix) in
            [(96, 96, 4, 2), (256, 256, 4, 2), (96, 128, 3, 1)]
        {
            let input =
                [1, 2].map(|value| Ball::from_rational(&Rational::from_i64(value), input_bits));
            compiled
                .evaluate(&input, bits, &mut Decider::default())
                .unwrap()
                .unwrap();

            let clock = TestDeadline::after(TestDeadlinePoint::Enclosure, checkpoint);
            let mut dec = Decider::default();
            dec.set_deadline(Some(clock.instant()));
            let (result, work) =
                with_operation_budget(u64::MAX, || compiled.evaluate(&input, bits, &mut dec));
            assert!(
                matches!(result, Err(MappingError::Geometry(e)) if e.code == "numbers.deadline")
            );
            clock.assert_expired();
            assert_eq!((dec.stats().work, work.used), (prefix, prefix + 1));
        }
    }

    #[test]
    fn switching_to_wide_balls_does_not_repeat_a_completed_turn() {
        let inputs = balls([0.25, 0.0]);
        let turn = Expr::parameter(0).sin();
        let large = Expr::rational(Rational::one().mul_pow2(900));
        let compiled = Compiled::new(&[turn.add(&large), turn.clone(), large]);
        let large = Ball::from_rational(&Rational::one().mul_pow2(900), 96);
        let (expected, expected_work) = with_operation_budget(u64::MAX, || {
            let turn = inputs[0].sin();
            [&turn + &large, turn, large]
        });
        let (actual, work) = with_operation_budget(u64::MAX, || {
            compiled.evaluate(&inputs, 96, &mut Decider::default())
        });
        assert_eq!(bits(&actual.unwrap().unwrap()), bits(&expected));
        assert_eq!(work.uncharged, expected_work.uncharged);
    }

    #[test]
    fn the_program_leaves_to_the_walk_what_it_cannot_match() {
        let chart = span(false);
        let compiled = Compiled::new(&chart);
        // A request that reuses enclosures has the decider enclose.
        let (reusing, _) = with_operation_budget(u64::MAX, || {
            catallax_numbers::reuse_operation_enclosures();
            compiled
                .evaluate(&balls([0.25, 0.5]), 96, &mut Decider::default())
                .unwrap()
        });
        assert!(reusing.is_none());
    }

    #[test]
    fn singular_offset_pays_for_the_prefix_before_the_walk() {
        // A unit offset of P=(u²,v,0) has normal (0,0,2u)/sqrt((2u)²).
        let u = Expr::parameter(0);
        let du = u.add(&u);
        let chart = [u.mul(&u), Expr::parameter(1), du.div(&du.mul(&du).sqrt())];
        let compiled = Compiled::new(&chart);
        // u, u², v, 2u, (2u)², sqrt, failed reciprocal; no final multiply.
        let prefix = 7;
        let sample = |v_precision, limit| {
            let mut dec = Decider::default();
            let input = [
                Ball::from_rational(&Rational::zero(), 96),
                Ball::from_rational(&Rational::one(), v_precision),
            ];
            let (point, work) =
                with_operation_budget(limit, || compiled.evaluate(&input, 96, &mut dec));
            assert!(point.unwrap().is_none());
            assert_eq!(dec.stats().work, prefix);
            assert_eq!(work.used, prefix + 1); // includes the deadline checkpoint
            work.uncharged
        };
        for limit in [prefix + 1, u64::MAX] {
            let compact = sample(96, limit);
            let wide = sample(128, limit); // unequal parameter precision uses wide balls
            assert!(compact > 0);
            assert_eq!(compact, wide);
        }
        assert!(walk(&chart, [0.0, 1.0], &mut Decider::default()).is_none());
    }
}
