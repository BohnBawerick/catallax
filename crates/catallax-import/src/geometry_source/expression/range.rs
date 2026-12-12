//! Binary64 enclosures of chart expressions.
//!
//! A projection that finds no converged seed scans every chart of its carrier
//! and keeps the nearest sample. Each sample is an enclosing evaluation at 96
//! bits. The enclosures here cost a small fraction of one and never choose an
//! answer. They only show that a chart, or one sample, lies too far from the
//! target to be the nearest, so the scan can leave it out and still return
//! what it returned before.
//!
//! Every bound is outward rounded: the arithmetic is [`Interval`]'s, and each
//! series carries its tail.

use super::{Expr, MappingError, Node, Triple};
use catallax_numbers::{Decider, Interval, Rational};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Highest power of each local coordinate a [`Model`] keeps. A span of this
/// degree or less is held term for term; above it the terms left out lose
/// their cancellation and the model is wide. Nearly every spline in the
/// census is of degree five or less.
const DEGREE: usize = 5;
const SIDE: usize = DEGREE + 1;
/// Past what the sine and cosine of the math library miss by. They are
/// accurate to under one unit in the last place of a value no larger than 1.
const TRIG_MISS: f64 = 1.0 / (1u64 << 50) as f64;
/// A series stops when its tail is this small beside 1.
const TAIL: f64 = 1.0 / (1u128 << 64) as f64;

/// `a <= b`, and false where either is not a number: a bound that is not
/// shown is not relied on.
pub(in crate::geometry_source) fn at_most(a: f64, b: f64) -> bool {
    a <= b
}

/// `a > b`, and false where either is not a number.
pub(in crate::geometry_source) fn above(a: f64, b: f64) -> bool {
    a > b
}

fn point(value: f64) -> Interval {
    Interval::point(value).unwrap_or(Interval::entire())
}

fn between(low: f64, high: f64) -> Interval {
    Interval::new(low, high).unwrap_or(Interval::entire())
}

/// Every value within `radius` of zero. A radius that is not a number is
/// every value.
fn within(radius: f64) -> Interval {
    between(-radius, radius)
}

fn magnitude(value: &Interval) -> f64 {
    value.lo().abs().max(value.hi().abs())
}

fn is_zero(value: &Interval) -> bool {
    value.lo() == 0.0 && value.hi() == 0.0
}

/// The sine or cosine of every value in `angle`. Both move by at most what
/// their angle moves by.
fn trig(angle: Interval, cosine: bool) -> Interval {
    let unit = between(-1.0, 1.0);
    if !angle.is_finite() {
        return unit;
    }
    let middle = angle.mid();
    let spread = magnitude(&(angle - point(middle)));
    let value = if cosine {
        libm::cos(middle)
    } else {
        libm::sin(middle)
    };
    let wide = point(value) + within(spread) + within(TRIG_MISS);
    if !wide.is_finite() {
        return unit;
    }
    between(wide.lo().max(-1.0), wide.hi().min(1.0))
}

/// The exponential of every value in `power`.
fn exponential(power: Interval) -> Interval {
    if !power.is_finite() {
        return Interval::entire();
    }
    // The math library's exponential is accurate to under one unit in the
    // last place; a millionth of a millionth each way is far past that.
    let slack = between(1.0 - 1e-12, 1.0 + 1e-12);
    let low = point(libm::exp(power.lo())) * slack;
    let high = point(libm::exp(power.hi())) * slack;
    between(low.lo().max(0.0), high.hi())
}

/// One step of an [`Enclosing`] program; operands are earlier steps.
#[derive(Clone, Copy, Debug)]
enum Step {
    Constant(Interval),
    Parameter(usize),
    Add(usize, usize),
    Mul(usize, usize),
    Div(usize, usize),
    Sqrt(usize),
    Sin(usize),
    Cos(usize),
    Exp(usize),
}

/// Three expressions as one straight-line program over binary64 intervals.
/// It evaluates each shared node once, as [`super::Program`] does, and what
/// it returns contains the expressions' value at every parameter it is given.
#[derive(Clone, Debug)]
pub(in crate::geometry_source) struct Enclosing {
    steps: Vec<Step>,
    outputs: [usize; 3],
}

impl Enclosing {
    /// Charges one unit for each node, like the binary64 program.
    pub(in crate::geometry_source) fn compile(
        coordinates: &Triple,
        dec: &mut Decider,
    ) -> Result<Self, MappingError> {
        let mut steps = Vec::new();
        let mut seen = BTreeMap::new();
        let mut outputs = [0; 3];
        for (output, expression) in outputs.iter_mut().zip(coordinates) {
            *output = Self::step(expression, &mut steps, &mut seen, dec)?;
        }
        Ok(Self { steps, outputs })
    }

    fn step(
        expression: &Expr,
        steps: &mut Vec<Step>,
        seen: &mut BTreeMap<usize, usize>,
        dec: &mut Decider,
    ) -> Result<usize, MappingError> {
        // A shared node is one allocation, so its address names it.
        let node = Arc::as_ptr(&expression.0) as usize;
        if let Some(index) = seen.get(&node) {
            return Ok(*index);
        }
        dec.charge_work(1)?;
        let mut operand = |a: &Expr, dec: &mut Decider| Self::step(a, steps, seen, dec);
        let step = match expression.0.as_ref() {
            Node::Constant(value) => Step::Constant(match value.as_rational() {
                Some(value) => Interval::from_rational(&value),
                // A constant this precision cannot enclose is unknown here.
                // The enclosing sample still decides at its own precision.
                None => match dec.enclose_at(value, 64) {
                    Ok(ball) => ball.to_interval(),
                    Err(refusal) if refusal.code.contains("deadline") => {
                        return Err(refusal.into());
                    }
                    Err(_) => Interval::entire(),
                },
            }),
            Node::Pi => {
                let pi = std::f64::consts::PI;
                Step::Constant(between(pi.next_down(), pi.next_up()))
            }
            Node::Parameter(axis) => Step::Parameter(*axis),
            Node::Add(a, b) => Step::Add(operand(a, dec)?, operand(b, dec)?),
            Node::Mul(a, b) => Step::Mul(operand(a, dec)?, operand(b, dec)?),
            Node::Div(a, b) => Step::Div(operand(a, dec)?, operand(b, dec)?),
            Node::Sqrt(a) => Step::Sqrt(operand(a, dec)?),
            Node::Sin(a) => Step::Sin(operand(a, dec)?),
            Node::Cos(a) => Step::Cos(operand(a, dec)?),
            Node::Exp(a) => Step::Exp(operand(a, dec)?),
        };
        steps.push(step);
        seen.insert(node, steps.len() - 1);
        Ok(steps.len() - 1)
    }

    /// Steps one evaluation runs.
    pub(in crate::geometry_source) fn len(&self) -> usize {
        self.steps.len()
    }

    /// The three values over a box of parameters. A missing parameter, a
    /// division by what may be zero and a root of what is negative everywhere
    /// give every value.
    pub(in crate::geometry_source) fn over(&self, parameters: &[Interval]) -> [Interval; 3] {
        let mut values: Vec<Interval> = Vec::with_capacity(self.steps.len());
        for step in &self.steps {
            values.push(match *step {
                Step::Constant(value) => value,
                Step::Parameter(axis) => {
                    parameters.get(axis).copied().unwrap_or(Interval::entire())
                }
                Step::Add(a, b) => values[a] + values[b],
                Step::Mul(a, b) => values[a] * values[b],
                Step::Div(a, b) => values[a] / values[b],
                Step::Sqrt(a) => values[a].sqrt().unwrap_or(Interval::entire()),
                Step::Sin(a) => trig(values[a], false),
                Step::Cos(a) => trig(values[a], true),
                Step::Exp(a) => exponential(values[a]),
            });
        }
        self.outputs.map(|output| values[output])
    }

    /// The three values as polynomials of the parameters each `variables`
    /// entry stands for.
    pub(in crate::geometry_source) fn models(&self, variables: &[Model]) -> [Model; 3] {
        let mut values: Vec<Model> = Vec::with_capacity(self.steps.len());
        // A chart divides its three coordinates by one weight, and takes the
        // sine and the cosine of one angle.
        let mut reciprocals: BTreeMap<usize, Model> = BTreeMap::new();
        let mut turns: BTreeMap<usize, (Model, Model)> = BTreeMap::new();
        for step in &self.steps {
            let value = match *step {
                Step::Constant(value) => Model::constant(value),
                Step::Parameter(axis) => variables.get(axis).copied().unwrap_or(Model::unknown()),
                Step::Add(a, b) => values[a].add(&values[b]),
                Step::Mul(a, b) => values[a].mul(&values[b]),
                Step::Div(a, b) => {
                    let reciprocal = *reciprocals
                        .entry(b)
                        .or_insert_with(|| values[b].reciprocal());
                    values[a].quotient(&values[b], &reciprocal)
                }
                Step::Sqrt(a) => values[a].root(),
                Step::Sin(a) => turns.entry(a).or_insert_with(|| values[a].turn()).0,
                Step::Cos(a) => turns.entry(a).or_insert_with(|| values[a].turn()).1,
                Step::Exp(a) => Model::constant(exponential(values[a].range())),
            };
            values.push(value);
        }
        self.outputs.map(|output| values[output])
    }
}

/// A function of up to two local coordinates, each running over [-1, 1]: a
/// polynomial with interval coefficients, and an interval holding everything
/// the polynomial leaves out. The function's value at any point of the box
/// is the polynomial's value plus some member of that interval.
///
/// Interval arithmetic on a spline span's polynomial loses the cancellation
/// between its terms, which is most of their size away from the origin. A
/// model keeps the polynomial instead, written around the middle of the box,
/// where its terms are as small as the span.
#[derive(Clone, Copy, Debug)]
pub(in crate::geometry_source) struct Model {
    /// The coefficient of `s^i t^j` at `i * SIDE + j`.
    terms: [Interval; SIDE * SIDE],
    /// The highest power of each coordinate with a coefficient.
    powers: [usize; 2],
    rest: Interval,
}

/// Every value `s^i t^j` takes on the box.
fn span(i: usize, j: usize) -> Interval {
    if i == 0 && j == 0 {
        point(1.0)
    } else if i.is_multiple_of(2) && j.is_multiple_of(2) {
        between(0.0, 1.0)
    } else {
        between(-1.0, 1.0)
    }
}

/// How a model over a box reads on a box inside it: each row holds a power of
/// `centre + half * s` as a polynomial in `s`.
#[derive(Clone, Copy, Debug)]
pub(in crate::geometry_source) struct Inside([[[Interval; SIDE]; SIDE]; 2]);

impl Inside {
    /// The box of half-widths `half` about `centre`, in the outer box's
    /// local coordinates. It has to lie inside the outer box.
    pub(in crate::geometry_source) fn new(centre: [f64; 2], half: [f64; 2]) -> Self {
        let mut rows = [[[point(0.0); SIDE]; SIDE]; 2];
        for axis in 0..2 {
            rows[axis][0][0] = point(1.0);
            for power in 1..SIDE {
                for k in 0..power {
                    let below = rows[axis][power - 1][k];
                    rows[axis][power][k] = rows[axis][power][k] + below * point(centre[axis]);
                    rows[axis][power][k + 1] = rows[axis][power][k + 1] + below * point(half[axis]);
                }
            }
        }
        Self(rows)
    }
}

impl Model {
    /// A function nothing is known about.
    pub(in crate::geometry_source) fn unknown() -> Self {
        Self {
            terms: [point(0.0); SIDE * SIDE],
            powers: [0; 2],
            rest: Interval::entire(),
        }
    }

    pub(in crate::geometry_source) fn constant(value: Interval) -> Self {
        let mut model = Self::unknown();
        if value.is_finite() {
            model.terms[0] = value;
            model.rest = point(0.0);
        }
        model
    }

    /// The parameter of `axis` over `[low, high]`.
    pub(in crate::geometry_source) fn parameter(axis: usize, low: f64, high: f64) -> Self {
        let mut model = Self::unknown();
        if axis >= 2 || !low.is_finite() || !high.is_finite() || low > high {
            return model;
        }
        let middle = low / 2.0 + high / 2.0;
        let half = magnitude(&(between(low, high) - point(middle)));
        if !half.is_finite() {
            return model;
        }
        model.terms[0] = point(middle);
        model.rest = point(0.0);
        if half > 0.0 {
            model.terms[if axis == 0 { SIDE } else { 1 }] = point(half);
            model.powers[axis] = 1;
        }
        model
    }

    /// A polynomial of the local coordinates from its exact terms, each
    /// coefficient enclosed.
    pub(in crate::geometry_source) fn of_terms(terms: &[([usize; 2], Rational)]) -> Self {
        let mut model = Self::constant(point(0.0));
        for ([i, j], coefficient) in terms {
            let enclosed = Interval::from_rational(coefficient);
            if *i > DEGREE || *j > DEGREE {
                model.rest = model.rest + enclosed * span(*i, *j);
            } else {
                model.terms[i * SIDE + j] = model.terms[i * SIDE + j] + enclosed;
                model.powers = [model.powers[0].max(*i), model.powers[1].max(*j)];
            }
        }
        model.checked()
    }

    /// How much of the function's range is what the model does not know:
    /// the widths of its coefficients and of what it leaves out.
    pub(in crate::geometry_source) fn slack(&self) -> f64 {
        if !self.known() {
            return f64::INFINITY;
        }
        let mut slack = self.rest.width();
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                slack += self.terms[i * SIDE + j].width();
            }
        }
        slack
    }

    /// The function at local coordinates inside the box.
    pub(in crate::geometry_source) fn at(&self, local: &[Interval; 2]) -> Interval {
        if !self.known() {
            return Interval::entire();
        }
        let mut value = self.rest;
        let mut first = point(1.0);
        for i in 0..=self.powers[0] {
            let mut power = first;
            for j in 0..=self.powers[1] {
                value = value + self.terms[i * SIDE + j] * power;
                power = power * local[1];
            }
            first = first * local[0];
        }
        value
    }

    /// `self / divisor`.
    pub(in crate::geometry_source) fn divided(&self, divisor: &Self) -> Self {
        self.quotient(divisor, &divisor.reciprocal())
    }

    fn known(&self) -> bool {
        self.rest.is_finite()
    }

    fn checked(self) -> Self {
        if self.rest.is_finite() && self.terms.iter().all(Interval::is_finite) {
            self
        } else {
            Self::unknown()
        }
    }

    /// Every value the polynomial takes on the box, without the rest.
    fn polynomial_range(&self) -> Interval {
        let mut range = point(0.0);
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                range = range + self.terms[i * SIDE + j] * span(i, j);
            }
        }
        range
    }

    /// Every value the function takes on the box.
    pub(in crate::geometry_source) fn range(&self) -> Interval {
        if !self.known() {
            return Interval::entire();
        }
        self.polynomial_range() + self.rest
    }

    /// How far the first power of each coordinate moves the function.
    pub(in crate::geometry_source) fn slopes(&self) -> [f64; 2] {
        [magnitude(&self.terms[SIDE]), magnitude(&self.terms[1])]
    }

    pub(in crate::geometry_source) fn add(&self, other: &Self) -> Self {
        if !self.known() || !other.known() {
            return Self::unknown();
        }
        let mut sum = *self;
        sum.powers = [0, 1].map(|axis| self.powers[axis].max(other.powers[axis]));
        for i in 0..=other.powers[0] {
            for j in 0..=other.powers[1] {
                sum.terms[i * SIDE + j] = sum.terms[i * SIDE + j] + other.terms[i * SIDE + j];
            }
        }
        sum.rest = self.rest + other.rest;
        sum.checked()
    }

    pub(in crate::geometry_source) fn scaled(&self, by: Interval) -> Self {
        self.mul(&Self::constant(by))
    }

    fn less(&self, value: f64) -> Self {
        let mut moved = *self;
        moved.terms[0] = moved.terms[0] - point(value);
        moved.checked()
    }

    pub(in crate::geometry_source) fn mul(&self, other: &Self) -> Self {
        if !self.known() || !other.known() {
            return Self::unknown();
        }
        let mut product = Self::constant(point(0.0));
        // (p + a)(q + b) = pq + p b + a (q + b)
        product.rest = self.polynomial_range() * other.rest + self.rest * other.range();
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                let left = self.terms[i * SIDE + j];
                if is_zero(&left) {
                    continue;
                }
                for k in 0..=other.powers[0] {
                    for l in 0..=other.powers[1] {
                        let right = other.terms[k * SIDE + l];
                        if is_zero(&right) {
                            continue;
                        }
                        let (s, t) = (i + k, j + l);
                        if s > DEGREE || t > DEGREE {
                            product.rest = product.rest + left * right * span(s, t);
                        } else {
                            product.terms[s * SIDE + t] =
                                product.terms[s * SIDE + t] + left * right;
                            product.powers = [product.powers[0].max(s), product.powers[1].max(t)];
                        }
                    }
                }
            }
        }
        product.checked()
    }

    /// `self / divisor`, given the divisor's reciprocal, as
    /// `c + (self - c * divisor) / divisor` with `c` the quotient at the
    /// middle of the box. A rational span's numerator is its weight times a
    /// point that hardly moves over the span, so a plain product with the
    /// reciprocal carries the reciprocal's error times the point's distance
    /// from the origin. Here it multiplies only what the point moves by.
    fn quotient(&self, divisor: &Self, reciprocal: &Self) -> Self {
        let centre = self.terms[0].mid() / divisor.terms[0].mid();
        if !self.known() || !divisor.known() || !reciprocal.known() || !centre.is_finite() {
            return self.mul(reciprocal);
        }
        let centre = Self::constant(point(centre));
        let moved = self.add(&divisor.mul(&centre).scaled(point(-1.0)));
        centre.add(&moved.mul(reciprocal))
    }

    /// `1 / self`, as the geometric series about the middle of its range
    /// where that converges fast, and as one interval elsewhere.
    fn reciprocal(&self) -> Self {
        let whole = self.range();
        if !whole.is_finite() || whole.contains_zero() {
            return Self::unknown();
        }
        let centre = self.terms[0].mid();
        let inverse = point(1.0) / point(centre);
        let moved = self.less(centre).scaled(inverse);
        let ratio = magnitude(&moved.range());
        if !inverse.is_finite() || !at_most(ratio, 0.5) {
            return Self::constant(point(1.0) / whole);
        }
        if ratio == 0.0 {
            return Self::constant(inverse);
        }
        // 1 / (1 + w) = 1 - w + w^2 - ... and what is left after the power n
        // is at most ratio^(n + 1) / (1 - ratio).
        let one = Self::constant(point(1.0));
        let negative = moved.scaled(point(-1.0));
        let mut sum = one;
        let mut power = point(ratio);
        for _ in 0..80 {
            sum = one.add(&negative.mul(&sum));
            power = power * point(ratio);
            if power.hi() <= TAIL {
                break;
            }
        }
        sum.rest = sum.rest + within((power / (point(1.0) - point(ratio))).hi());
        sum.scaled(inverse)
    }

    /// The square root, as the binomial series about the middle of the range
    /// where that converges fast, and as one interval elsewhere. Like the
    /// enclosing evaluation it takes the root of the part that is not
    /// negative.
    fn root(&self) -> Self {
        let whole = self.range();
        if !whole.is_finite() {
            return Self::unknown();
        }
        let plain = || Self::constant(whole.sqrt().unwrap_or(Interval::entire()));
        let centre = self.terms[0].mid();
        if !above(whole.lo(), 0.0) || !above(centre, 0.0) {
            return plain();
        }
        let inverse = point(1.0) / point(centre);
        let moved = self.less(centre).scaled(inverse);
        let ratio = magnitude(&moved.range());
        let Some(scale) = point(centre).sqrt() else {
            return plain();
        };
        if !inverse.is_finite() || !at_most(ratio, 0.25) {
            return plain();
        }
        if ratio == 0.0 {
            return Self::constant(scale);
        }
        // sqrt(1 + w) = sum of c_k w^k with c_0 = 1 and, from k = 1,
        // c_k = (-1)^(k - 1) C_(k - 1) / 2^(2k - 1), C the Catalan numbers.
        // No c_k from k = 1 is over a half, so what is left after the power
        // n is at most (ratio / (1 - ratio))^(n + 1) / 2.
        let step = point(ratio) / (point(1.0) - point(ratio));
        let mut coefficients = vec![point(1.0)];
        let mut catalan: u64 = 1;
        let mut tail = step * point(0.5);
        while coefficients.len() <= 30 {
            let k = coefficients.len() as u64;
            let size = catalan as f64 / (1u128 << (2 * k - 1)) as f64;
            coefficients.push(point(if k % 2 == 1 { size } else { -size }));
            catalan = catalan * 2 * (2 * k - 1) / (k + 1);
            tail = tail * step;
            if tail.hi() <= TAIL {
                break;
            }
        }
        let mut sum = Self::constant(point(0.0));
        for coefficient in coefficients.iter().rev() {
            sum = Self::constant(*coefficient).add(&moved.mul(&sum));
        }
        sum.rest = sum.rest + within(tail.hi());
        sum.scaled(scale)
    }

    /// The sine and the cosine, from their series about the middle of the
    /// range. An angle known no better than a radian gives [-1, 1].
    fn turn(&self) -> (Self, Self) {
        let unit = Self::constant(between(-1.0, 1.0));
        let whole = self.range();
        if !whole.is_finite() {
            return (unit, unit);
        }
        let centre = self.terms[0].mid();
        let moved = self.less(centre);
        let reach = magnitude(&moved.range());
        if !at_most(reach, 1.0) {
            return (unit, unit);
        }
        let at = |cosine: bool| trig(point(centre), cosine);
        if reach == 0.0 {
            return (Self::constant(at(false)), Self::constant(at(true)));
        }
        // cos x and sin x / x as polynomials in x^2 to the power 2 * LAST.
        // What each series leaves out is under its first missing term.
        const LAST: usize = 10;
        let square = moved.mul(&moved);
        let mut factorial = [point(1.0); 2 * LAST + 4];
        for n in 1..factorial.len() {
            factorial[n] = factorial[n - 1] * point(n as f64);
        }
        let series = |shift: usize| {
            let mut sum = Self::constant(point(0.0));
            for k in (0..=LAST).rev() {
                let sign = if k % 2 == 0 { 1.0 } else { -1.0 };
                let coefficient = point(sign) / factorial[2 * k + shift];
                sum = Self::constant(coefficient).add(&square.mul(&sum));
            }
            let missing = 2 * LAST + 2;
            let mut tail = point(1.0) / factorial[missing + shift];
            for _ in 0..missing {
                tail = tail * point(reach);
            }
            sum.rest = sum.rest + within(tail.hi());
            sum
        };
        let cosine = series(0);
        let sine = moved.mul(&series(1));
        (
            cosine.scaled(at(false)).add(&sine.scaled(at(true))),
            cosine
                .scaled(at(true))
                .add(&sine.scaled(at(false)).scaled(point(-1.0))),
        )
    }

    /// This function on a box inside its own.
    pub(in crate::geometry_source) fn inside(&self, inner: &Inside) -> Self {
        if !self.known() {
            return Self::unknown();
        }
        let mut first = [point(0.0); SIDE * SIDE];
        for i in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                let term = self.terms[i * SIDE + j];
                if is_zero(&term) {
                    continue;
                }
                for k in 0..=i {
                    first[k * SIDE + j] = first[k * SIDE + j] + term * inner.0[0][i][k];
                }
            }
        }
        let mut model = Self::constant(point(0.0));
        model.powers = self.powers;
        model.rest = self.rest;
        for k in 0..=self.powers[0] {
            for j in 0..=self.powers[1] {
                let term = first[k * SIDE + j];
                if is_zero(&term) {
                    continue;
                }
                for l in 0..=j {
                    model.terms[k * SIDE + l] = model.terms[k * SIDE + l] + term * inner.0[1][j][l];
                }
            }
        }
        model.checked()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Ball, Rational};

    fn rational(text: &str) -> Expr {
        Expr::rational(Rational::parse(text).unwrap())
    }

    /// Charts of the kinds a carrier holds: a span polynomial far from the
    /// origin, a rational patch, an offset's unit normal, and a revolution.
    fn charts() -> Vec<Triple> {
        let (u, v) = (Expr::parameter(0), Expr::parameter(1));
        let cubic = |a: &str, b: &str, c: &str, d: &str| {
            rational(a)
                .add(&rational(b).mul(&u))
                .add(&rational(c).mul(&u.pow(2)).mul(&v))
                .add(&rational(d).mul(&u.pow(3)).mul(&v.pow(3)))
        };
        // 1000 (u - 1/2)^3 + 3 v, written out in powers of u as a span is.
        let cancelling = rational("-125")
            .add(&rational("750").mul(&u))
            .add(&rational("-1500").mul(&u.pow(2)))
            .add(&rational("1000").mul(&u.pow(3)))
            .add(&rational("3").mul(&v));
        let polynomial = [
            cancelling,
            cubic("-3", "1250", "-2210.75", "1203.0625"),
            cubic("0.1", "44", "81", "-17"),
        ];
        let weight = rational("1").add(&rational("0.3").mul(&u)).add(&v.pow(2));
        let weighted = polynomial.each_ref().map(|value| value.div(&weight));
        let length = polynomial[0]
            .mul(&polynomial[0])
            .add(&polynomial[1].mul(&polynomial[1]))
            .add(&rational("1"))
            .sqrt();
        let normal = [
            polynomial[0].div(&length),
            polynomial[1].div(&length),
            polynomial[2].add(&rational("2").div(&length)),
        ];
        let angle = u.mul(&Expr::pi().div(&Expr::integer(180)));
        let radius = rational("40").add(&rational("3").mul(&v.pow(2)));
        let turned = [
            radius.mul(&angle.cos()),
            radius.mul(&angle.sin()),
            rational("5").mul(&v).add(&v.exp()),
        ];
        vec![polynomial, weighted, normal, turned]
    }

    fn inside(interval: &Interval, value: &Ball) -> bool {
        Interval::from_rational(&value.lo()).lo() >= interval.lo()
            && Interval::from_rational(&value.hi()).hi() <= interval.hi()
    }

    #[test]
    fn a_box_of_parameters_encloses_every_enclosing_sample_in_it() {
        let mut dec = Decider::default();
        for (index, chart) in charts().iter().enumerate() {
            let program = Enclosing::compile(chart, &mut dec).unwrap();
            for (low, high) in [([0.5, 0.25], [0.5625, 0.375]), ([0.9, -0.5], [0.9, -0.5])] {
                let boxes = [between(low[0], high[0]), between(low[1], high[1])];
                let plain = program.over(&boxes);
                let models = program.models(&[
                    Model::parameter(0, low[0], high[0]),
                    Model::parameter(1, low[1], high[1]),
                ]);
                for step in 0..=4 {
                    let at = [0, 1].map(|axis| {
                        let fraction = [step, 4 - step][axis] as f64 / 4.0;
                        low[axis] + (high[axis] - low[axis]) * fraction
                    });
                    let balls = at.map(|value| {
                        Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), 96)
                    });
                    for axis in 0..3 {
                        let exact = chart[axis].evaluate(&balls, 96, &mut dec).unwrap();
                        assert!(inside(&plain[axis], &exact), "chart {index}, plain {axis}");
                        let range = models[axis].range();
                        assert!(range.is_finite(), "chart {index}, model {axis}");
                        assert!(inside(&range, &exact), "chart {index}, model {axis}");
                    }
                }
            }
        }
    }

    // A span polynomial's coefficients are hundreds of millimetres and
    // cancel: over a sixteenth of the parameter its point moves under a
    // millimetre. A model has to say so; plain intervals cannot.
    #[test]
    fn a_model_keeps_the_cancellation_plain_intervals_lose() {
        let mut dec = Decider::default();
        let (u, v) = (Expr::parameter(0), Expr::parameter(1));
        // 1000 (u - 1/2)^5 + 3 v, written out in powers of u.
        let quintic = ["-31.25", "312.5", "-1250", "2500", "-2500", "1000"]
            .iter()
            .enumerate()
            .fold(rational("3").mul(&v), |sum, (power, coefficient)| {
                sum.add(&rational(coefficient).mul(&u.pow(power as u32)))
            });
        let cubic = charts()[0][0].clone();
        // What each moves by over the box.
        for (name, expression, moved) in [("cubic", cubic, 0.62), ("quintic", quintic, 0.376)] {
            let chart = [expression.clone(), expression.clone(), expression];
            let program = Enclosing::compile(&chart, &mut dec).unwrap();
            let (low, high) = ([0.5, 0.25], [0.5625, 0.375]);
            let plain = program.over(&[between(low[0], high[0]), between(low[1], high[1])]);
            let models = program.models(&[
                Model::parameter(0, low[0], high[0]),
                Model::parameter(1, low[1], high[1]),
            ]);
            let width = |range: Interval| range.hi() - range.lo();
            let model = width(models[0].range());
            assert!(model >= moved && model < 3.0 * moved, "{name}: {model}");
            assert!(width(plain[0]) > 100.0, "{name}: {:?}", plain[0]);
        }
    }

    // A rational span far from the origin: the weight varies by a fifth over
    // the box and the point moves about 3 mm, 5 m from the origin.
    #[test]
    fn a_rational_model_is_as_narrow_as_its_point_moves() {
        let mut dec = Decider::default();
        let (u, v) = (Expr::parameter(0), Expr::parameter(1));
        let weight = rational("1").add(&rational("0.8").mul(&u.pow(2))).add(&v);
        let point = rational("5000").add(&rational("12").mul(&u)).add(&v.pow(2));
        let chart = [
            point.mul(&weight).div(&weight),
            point.mul(&weight).div(&weight),
            point.mul(&weight).div(&weight),
        ];
        let program = Enclosing::compile(&chart, &mut dec).unwrap();
        let models = program.models(&[
            Model::parameter(0, 0.25, 0.5),
            Model::parameter(1, 0.0, 0.125),
        ]);
        let range = models[0].range();
        assert!(
            range.lo() <= 5003.0 && range.hi() >= 5006.015625,
            "{range:?}"
        );
        assert!(range.hi() - range.lo() < 4.0, "{range:?}");
    }

    // A quintic span a ten-thousandth of the parameter wide, at 0.7: in powers
    // of the parameter its coefficients pass 1e20 and cancel to millimetres.
    // Binary64 loses the point altogether. Read exactly about the span's
    // middle, the same expression keeps it.
    #[test]
    fn an_exact_local_reading_survives_coefficients_binary64_cannot_cancel() {
        let mut dec = Decider::default();
        let (low, high) = (
            Rational::parse("0.7").unwrap(),
            Rational::parse("0.7001").unwrap(),
        );
        // 40 + 3 w + 2 w^5 with w = (u - 0.7) / 0.0001, written out in u.
        let scale = Rational::parse("10000").unwrap();
        let shift = &Rational::parse("-0.7").unwrap() * &scale;
        let mut local = vec![Rational::zero(); 6];
        local[0] = Rational::parse("40").unwrap();
        local[1] = Rational::parse("3").unwrap();
        local[5] = Rational::parse("2").unwrap();
        let binomial = [
            vec![1u32],
            vec![1, 1],
            vec![1, 2, 1],
            vec![1, 3, 3, 1],
            vec![1, 4, 6, 4, 1],
            vec![1, 5, 10, 10, 5, 1],
        ];
        let mut global = vec![Rational::zero(); 6];
        for (power, coefficient) in local.iter().enumerate() {
            for (k, choose) in binomial[power].iter().enumerate() {
                // (scale u + shift)^power has choose scale^k shift^(power - k) at u^k.
                let mut term = coefficient * &Rational::from_i64(i64::from(*choose));
                for _ in 0..k {
                    term = &term * &scale;
                }
                for _ in k..power {
                    term = &term * &shift;
                }
                global[k] = &global[k] + &term;
            }
        }
        let u = Expr::parameter(0);
        let written =
            global
                .iter()
                .enumerate()
                .fold(Expr::integer(0), |sum, (power, coefficient)| {
                    sum.add(&Expr::rational(coefficient.clone()).mul(&u.pow(power as u32)))
                });
        // Over a weight of one, as a spline span without weights is written.
        let chart = [0, 1, 2].map(|_| written.div(&Expr::integer(1)));
        let program = Enclosing::compile(&chart, &mut dec).unwrap();
        let plain = program.models(&[Model::parameter(
            0,
            low.to_f64_nearest(),
            high.to_f64_nearest(),
        )]);
        let plain_width = plain[0].range().hi() - plain[0].range().lo();
        assert!(plain_width > 1000.0, "{plain_width}");
        assert!(plain[0].slack() > 0.25 * plain_width);
        let two = Rational::from_i64(2);
        let frames = [Some((&(&low + &high) / &two, &(&high - &low) / &two)), None];
        let [(terms, divisor), ..] = super::super::spans(&chart, &frames, &dec).unwrap().unwrap();
        let model = Model::of_terms(&terms).divided(&Model::of_terms(&divisor.unwrap()));
        // Over the span w runs from 0 to 1: the value from 40 to 45.
        let range = model.range();
        assert!(range.lo() <= 40.0 && range.hi() >= 45.0, "{range:?}");
        assert!(range.hi() - range.lo() < 12.0, "{range:?}");
        assert!(model.slack() < 1e-9);
        // At the middle, w = 1/2: 40 + 1.5 + 2 / 32.
        let at = model.at(&[point(0.0), point(0.0)]);
        assert!(
            at.lo() <= 41.5625 && at.hi() >= 41.5625 && at.hi() - at.lo() < 1e-9,
            "{at:?}"
        );
        // The enclosing walk agrees, to the 1e-9 its own cancellation leaves it.
        let middle = frames[0].as_ref().unwrap().0.clone();
        let balls = [
            Ball::from_rational(&middle, 96),
            Ball::from_rational(&Rational::zero(), 96),
        ];
        let exact = chart[0].evaluate(&balls, 96, &mut dec).unwrap();
        assert!(exact.contains(&Rational::parse("41.5625").unwrap()));
        // A sine is no polynomial.
        let turned = [0, 1, 2].map(|_| u.sin());
        assert!(
            super::super::spans(&turned, &frames, &dec)
                .unwrap()
                .is_none()
        );

        let clock = catallax_numbers::TestDeadline::after(
            catallax_numbers::TestDeadlinePoint::Enclosure,
            8,
        );
        dec.set_deadline(Some(clock.instant()));
        let refusal = super::super::spans(&chart, &frames, &dec).unwrap_err();
        assert_eq!(refusal.code, "numbers.deadline");
        clock.assert_expired();
    }

    #[test]
    fn a_model_on_a_box_inside_its_own_still_encloses_and_narrows() {
        let mut dec = Decider::default();
        for (index, chart) in charts().iter().enumerate() {
            let program = Enclosing::compile(chart, &mut dec).unwrap();
            let (low, high) = ([0.5, 0.25], [0.5625, 0.375]);
            let models = program.models(&[
                Model::parameter(0, low[0], high[0]),
                Model::parameter(1, low[1], high[1]),
            ]);
            // The quarter of the box at its high corner.
            let inner = Inside::new([0.5, 0.5], [0.5, 0.5]);
            let at = [0, 1].map(|axis| low[axis] + (high[axis] - low[axis]) * 0.875);
            let balls =
                at.map(|value| Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), 96));
            for axis in 0..3 {
                let part = models[axis].inside(&inner).range();
                let whole = models[axis].range();
                let exact = chart[axis].evaluate(&balls, 96, &mut dec).unwrap();
                assert!(inside(&part, &exact), "chart {index}, coordinate {axis}");
                assert!(part.lo() >= whole.lo() - 1e-9 && part.hi() <= whole.hi() + 1e-9);
            }
        }
    }

    #[test]
    fn what_cannot_be_enclosed_is_every_value() {
        let mut dec = Decider::default();
        let pole = Expr::integer(1).div(&Expr::parameter(0));
        let root = Expr::parameter(0).sub(&Expr::integer(2)).sqrt();
        let program = Enclosing::compile(&[pole.clone(), root, pole], &mut dec).unwrap();
        for value in program.over(&[between(-0.5, 0.5)]) {
            assert!(!value.is_finite());
        }
        for model in program.models(&[Model::parameter(0, -0.5, 0.5)]) {
            assert!(!model.range().is_finite());
        }
        // A parameter with no limit is unknown, and its sine is still in [-1, 1].
        let sine = Expr::parameter(0).sin();
        let free = Enclosing::compile(&[sine.clone(), sine.clone(), sine], &mut dec).unwrap();
        let [range, ..] = free.models(&[Model::unknown()]).map(|model| model.range());
        assert!(
            range.lo() >= -1.000001 && range.hi() <= 1.000001,
            "{range:?}"
        );
    }
}
