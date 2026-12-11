//! A chart's three expressions as one program of enclosing steps.
//!
//! [`Expr::evaluate`] walks its tree. A node several terms share is visited
//! once for each of them, and every constant is enclosed again at each visit,
//! which was most of a sample's time and nearly all of its charge. This
//! program runs each distinct step once, on constants enclosed once for the
//! chart, and returns the balls the walk returns, bit for bit.
//!
//! A sample is charged for what it does: a unit a step, and a sine or a
//! cosine at [`TURN`]. The constants are a memo on the chart, enclosed at
//! its first sample and charged to no request ([`Kept`]), so the first
//! sample of a chart costs what every other does, in any request.
//!
//! The program declines, and the caller walks, at a singularity, at a
//! working precision other than the one its constants are kept at, and
//! while the number types would not enclose a value the same way every time
//! (`enclosure_price_is_fixed`).

use super::{Expr, MappingError, Node, Triple};
use catallax_numbers::{Ball, Decider, Rational, Real, SmallBall, SmallBalls};
use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

/// What a sine or a cosine is tallied at: about the ball operations of its
/// series at the working precision of a sample.
pub(in crate::geometry_source) const TURN: u64 = 64;

/// Enclosures that every enclosing sample of one chart shares, at one
/// working precision: its constants', enclosed once and charged to no
/// request ([`catallax_numbers::uncharged_memo`]). A sample pays for the
/// arithmetic it does with them.
#[derive(Debug, Default)]
pub(in crate::geometry_source) struct Kept(OnceLock<(u32, Vec<Ball>)>);

impl Kept {
    /// The enclosures at `bits`, made by `enclose` at the first sample with
    /// a decider of its own under `dec`'s policy and deadline.
    ///
    /// `None` where they are kept at another precision, where `enclose`
    /// refuses, and while a kept enclosure could not stand in for the
    /// decider's: the caller then samples the long way.
    pub(in crate::geometry_source) fn at(
        &self,
        bits: u32,
        dec: &Decider,
        enclose: impl FnOnce(&mut Decider) -> Result<Vec<Ball>, MappingError>,
    ) -> Option<&[Ball]> {
        if !catallax_numbers::enclosure_price_is_fixed() {
            return None;
        }
        if self.0.get().is_none() {
            let found = catallax_numbers::uncharged_memo(|| {
                let mut own = Decider::new(*dec.policy());
                own.set_deadline(dec.deadline());
                enclose(&mut own)
            });
            // A refusal is not kept: a deadline that passed says nothing of
            // the next request.
            if let Ok(balls) = found {
                let _ = self.0.set((bits, balls));
            }
        }
        self.0
            .get()
            .filter(|(kept, _)| *kept == bits)
            .map(|(_, balls)| balls.as_slice())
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
    kept: Kept,
    /// The kept constants in machine words, where each fits them.
    small: OnceLock<Option<Vec<SmallBall>>>,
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
        let tally = compiler
            .steps
            .iter()
            .map(|step| match step {
                Step::Sin(_) | Step::Cos(_) => TURN,
                _ => 1,
            })
            .sum();
        Self {
            tally,
            steps: compiler.steps,
            outputs,
            constants: compiler.constants,
            kept: Kept::default(),
            small: OnceLock::new(),
        }
    }

    /// What [`Expr::evaluate`] returns for the three expressions, charged
    /// the program's tally, or `None` with nothing charged where only the
    /// walk can say.
    pub(in crate::geometry_source) fn evaluate(
        &self,
        parameters: &[Ball],
        bits: u32,
        dec: &mut Decider,
    ) -> Result<Option<[Ball; 3]>, MappingError> {
        let constants = self.kept.at(bits, dec, |own| {
            self.constants
                .iter()
                .map(|constant| {
                    Ok(match constant {
                        Constant::Value(value) => own.enclose_at(value, bits)?,
                        Constant::Pi => Ball::pi_checked(bits, own)?,
                    })
                })
                .collect()
        });
        let Some(constants) = constants else {
            return Ok(None);
        };
        // In machine words where every step fits them, and else in big
        // integers: the same balls either way.
        let small = self
            .small(constants, bits)
            .and_then(|small| self.run_small(parameters, small, bits));
        let Some(point) = small.or_else(|| self.run(parameters, constants)) else {
            return Ok(None);
        };
        dec.charge_work(self.tally)?;
        Ok(Some(point))
    }

    /// The kept constants at `bits` in machine words.
    fn small(&self, constants: &[Ball], bits: u32) -> Option<&[SmallBall]> {
        self.small
            .get_or_init(|| {
                constants
                    .iter()
                    .map(|ball| SmallBall::of(ball).filter(|_| ball.precision() == bits))
                    .collect()
            })
            .as_deref()
    }

    /// [`Self::run`] with its sums and products in machine words. `None`
    /// where one does not fit them, and where [`Self::run`] returns `None`.
    fn run_small(
        &self,
        parameters: &[Ball],
        constants: &[SmallBall],
        bits: u32,
    ) -> Option<[Ball; 3]> {
        let mut balls = SmallBalls::new(bits);
        let mut values: Vec<SmallBall> = Vec::with_capacity(self.steps.len());
        for step in &self.steps {
            let value = match *step {
                Step::Constant(index) => *constants.get(index)?,
                Step::Parameter(axis) => {
                    let parameter = parameters
                        .get(axis)
                        .filter(|ball| ball.precision() == bits)?;
                    SmallBall::of(parameter)?
                }
                Step::Add(a, b) => balls.add(&values[a], &values[b])?,
                Step::Mul(a, b) => balls.mul(&values[a], &values[b])?,
                // The rest are few in a chart, and [`Ball`] works them out.
                Step::Reciprocal(a) => SmallBall::of(&values[a].ball(bits).recip()?)?,
                Step::Sqrt(a) => {
                    let value = values[a].ball(bits);
                    if value.lo() < Rational::zero() {
                        return None;
                    }
                    SmallBall::of(&value.sqrt()?)?
                }
                Step::Sin(a) => SmallBall::of(&values[a].ball(bits).sin())?,
                Step::Cos(a) => SmallBall::of(&values[a].ball(bits).cos())?,
                Step::Exp(a) => SmallBall::of(&values[a].ball(bits).exp())?,
            };
            values.push(value);
        }
        balls.counted();
        Some(self.outputs.map(|output| values[output].ball(bits)))
    }

    /// The three values, or `None` at a singularity or a missing parameter.
    fn run(&self, parameters: &[Ball], constants: &[Ball]) -> Option<[Ball; 3]> {
        enum Value<'a> {
            Held(&'a Ball),
            Made(Ball),
        }
        impl Value<'_> {
            fn ball(&self) -> &Ball {
                match self {
                    Self::Held(ball) => ball,
                    Self::Made(ball) => ball,
                }
            }
        }
        let mut values: Vec<Value> = Vec::with_capacity(self.steps.len());
        for step in &self.steps {
            let value = match *step {
                Step::Constant(index) => Value::Held(constants.get(index)?),
                Step::Parameter(axis) => Value::Held(parameters.get(axis)?),
                Step::Add(a, b) => Value::Made(values[a].ball() + values[b].ball()),
                Step::Mul(a, b) => Value::Made(values[a].ball() * values[b].ball()),
                Step::Reciprocal(a) => Value::Made(values[a].ball().recip()?),
                Step::Sqrt(a) => {
                    let value = values[a].ball();
                    if value.lo() < Rational::zero() {
                        return None;
                    }
                    Value::Made(value.sqrt()?)
                }
                Step::Sin(a) => Value::Made(values[a].ball().sin()),
                Step::Cos(a) => Value::Made(values[a].ball().cos()),
                Step::Exp(a) => Value::Made(values[a].ball().exp()),
            };
            values.push(value);
        }
        Some(self.outputs.map(|output| values[output].ball().clone()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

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
    fn the_program_returns_the_walks_balls_for_a_unit_a_step() {
        for turned in [false, true] {
            let chart = span(turned);
            let compiled = Compiled::new(&chart);
            let tally = compiled.tally;
            assert_eq!(
                tally,
                compiled.steps.len() as u64 + if turned { 2 * (TURN - 1) } else { 0 }
            );
            for place in [[0.25, 0.5], [0.3, -1.75], [5.0, 0.001]] {
                let mut walking = Decider::default();
                let (expected, walked) =
                    with_operation_budget(u64::MAX, || walk(&chart, place, &mut walking).unwrap());
                let mut running = Decider::default();
                let (found, ran) = with_operation_budget(u64::MAX, || {
                    compiled.evaluate(&balls(place), 96, &mut running).unwrap()
                });
                assert_eq!(bits(&found.unwrap()), bits(&expected), "{turned} {place:?}");
                // A charge ends in a deadline check, which is a unit more.
                assert_eq!(ran.used, tally + 1, "{turned} {place:?}");
                assert_eq!(running.stats().work, tally, "{turned} {place:?}");
                // The walk encloses every constant at every visit.
                assert!(walked.used > 10 * ran.used, "{turned} {place:?}");
                // Machine words and big integers make the same balls, and
                // this chart fits the words.
                let constants = &compiled.kept.0.get().unwrap().1;
                let small = compiled.small(constants, 96).unwrap();
                let words = compiled.run_small(&balls(place), small, 96).unwrap();
                let big = compiled.run(&balls(place), constants).unwrap();
                assert_eq!(bits(&words), bits(&big), "{turned} {place:?}");
            }
        }
    }

    #[test]
    fn the_first_sample_of_a_chart_costs_what_every_other_does() {
        for turned in [false, true] {
            let chart = span(turned);
            let sample = |compiled: &Compiled| {
                with_operation_budget(u64::MAX, || {
                    let mut dec = Decider::default();
                    let point = compiled.evaluate(&balls([0.25, 0.5]), 96, &mut dec);
                    (point.unwrap().unwrap(), dec.stats().work)
                })
            };
            let compiled = Compiled::new(&chart);
            // The first encloses the constants, pi among them. The second
            // finds them kept. A third request starts from a chart another
            // filled.
            let ((first, tallied), cold) = sample(&compiled);
            let ((second, again), warm) = sample(&compiled);
            assert_eq!(bits(&first), bits(&second));
            assert_eq!(tallied, again);
            assert_eq!(
                (cold.used, cold.refunded, cold.uncharged),
                (warm.used, warm.refunded, warm.uncharged)
            );
            assert_eq!(cold.used, compiled.tally + 1);
        }
    }

    #[test]
    fn the_program_leaves_to_the_walk_what_it_cannot_match() {
        let chart = span(false);
        let compiled = Compiled::new(&chart);
        let run = |limit: u64, at: [f64; 2], bits: u32| {
            with_operation_budget(limit, || {
                compiled.evaluate(
                    &at.map(|value| {
                        Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), bits)
                    }),
                    bits,
                    &mut Decider::default(),
                )
            })
        };
        let (whole, work) = run(u64::MAX, [0.25, 0.5], 96);
        assert!(whole.unwrap().is_some() && work.used == compiled.tally + 1);
        // A request without a sample's charge left is refused the sample.
        let (short, work) = run(compiled.tally - 1, [0.25, 0.5], 96);
        assert!(short.is_err() && work.exhausted);
        // The constants are kept at one precision. Another is walked.
        let (other, work) = run(u64::MAX, [0.25, 0.5], 64);
        assert!(other.unwrap().is_none() && work.used == 0);
        // A request that reuses enclosures has the decider enclose.
        let (reusing, _) = with_operation_budget(u64::MAX, || {
            catallax_numbers::reuse_operation_enclosures();
            compiled
                .evaluate(&balls([0.25, 0.5]), 96, &mut Decider::default())
                .unwrap()
        });
        assert!(reusing.is_none());
        // The weight is zero at u = -8, v = 0: the walk refuses, at its charge.
        let (singular, work) = run(u64::MAX, [-8.0, 0.0], 96);
        assert!(singular.unwrap().is_none() && work.used == 0);
        assert!(walk(&chart, [-8.0, 0.0], &mut Decider::default()).is_none());
    }
}
