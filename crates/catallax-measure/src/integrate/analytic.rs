//! Integrate polynomial boundary forms on rationally framed analytic arcs.
//!
//! Substitution and antiderivatives are exact. Only the swept angle needs Ball
//! arithmetic. Unsupported radicals or variable divisors keep Taylor quadrature.

use catallax_shapes::{Curve, RPoint3, RVector3};

use super::{Checked, Node, Program, Work};
use crate::planar::{components, direction, sqrt};
use catallax_numbers::{Ball, Integer, Rational, Real, Sign};

mod endpoints;
mod reduced;
pub(crate) use reduced::Reduced;

// A circle permits any oriented basis in its plane. A raw construction
// reference can have an irrational length even when a rational unit frame
// exists. The fallback is the rational rotation carrying +z to the unit normal.
fn circle_basis(
    normal: &RVector3,
    reference: &RVector3,
    radius_sq: &Rational,
) -> Option<(RVector3, RVector3)> {
    let second = normal.cross(reference);
    if reference.norm_squared().is_zero() || second.norm_squared().is_zero() {
        return None;
    }
    if let (Some(a), Some(b)) = (
        sqrt(&(radius_sq / &reference.norm_squared())),
        sqrt(&(radius_sq / &second.norm_squared())),
    ) {
        return Some((scale(reference, &a), scale(&second, &b)));
    }
    let radius = sqrt(radius_sq)?;
    let length = sqrt(&normal.norm_squared())?;
    let n = scale(normal, &length.recip()?);
    let denominator = &Rational::one() + &n.z;
    let u = if denominator.is_zero() {
        RVector3::new(Rational::one(), Rational::zero(), Rational::zero())
    } else {
        RVector3::new(
            &Rational::one() - &(&(&n.x * &n.x) / &denominator),
            -(&(&n.x * &n.y) / &denominator),
            -n.x.clone(),
        )
    };
    let v = n.cross(&u);
    Some((scale(&u, &radius), scale(&v, &radius)))
}

/// A polynomial in the cosine and the sine of a sweep, or in one parameter,
/// which then stands in for the sine. cos(theta)^2 = 1 - sin(theta)^2, so the
/// cosine's degree is at most one, and each has a row of the sine's powers.
///
/// All coefficients are over one denominator. The exact integrals of a face add
/// thousands of products, and a fraction in lowest terms would pay for a
/// greatest common divisor at each. Here a sum over one denominator is a sum of
/// integers, and the finished integral is reduced once.
#[derive(Clone)]
pub(crate) struct Polynomial {
    rows: [Vec<Integer>; 2],
    denominator: Integer,
}

impl Default for Polynomial {
    fn default() -> Self {
        Self {
            rows: [Vec::new(), Vec::new()],
            denominator: Integer::one(),
        }
    }
}

/// A denominator longer than this is first cleared of what its coefficients
/// share with it.
const LONG_DENOMINATOR: u64 = 512;

fn is_one(value: &Integer) -> bool {
    value.bit_length() == 1 && value.sign() == Sign::Positive
}

fn times(value: &Integer, factor: &Integer) -> Integer {
    if is_one(factor) {
        value.clone()
    } else {
        value * factor
    }
}

fn add_at(row: &mut Vec<Integer>, power: usize, value: &Integer) {
    if row.len() <= power {
        row.resize(power + 1, Integer::zero());
    }
    row[power] = &row[power] + value;
}

impl Polynomial {
    pub(crate) fn constant(value: Rational) -> Self {
        let mut result = Self::default();
        result.add_term((0, 0), &value);
        result
    }

    /// The coefficients in increasing order of their powers, without zeros.
    fn terms(&self) -> impl Iterator<Item = ((u32, u32), Rational)> + '_ {
        self.rows.iter().enumerate().flat_map(move |(cosine, row)| {
            row.iter()
                .enumerate()
                .filter(|(_, value)| !value.is_zero())
                .map(move |(sine, value)| {
                    let value = Rational::new(value.clone(), self.denominator.clone())
                        .expect("a positive denominator");
                    ((cosine as u32, sine as u32), value)
                })
        })
    }

    fn coefficient(&self, (cosine, sine): (u32, u32)) -> Rational {
        self.rows[cosine as usize]
            .get(sine as usize)
            .map_or_else(Rational::zero, |value| {
                Rational::new(value.clone(), self.denominator.clone())
                    .expect("a positive denominator")
            })
    }

    pub(crate) fn is_zero(&self) -> bool {
        self.rows.iter().flatten().all(Integer::is_zero)
    }

    fn add_term(&mut self, (cosine, sine): (u32, u32), value: &Rational) {
        let (own, new) = self.denominator.cofactors(value.denominator());
        if !is_one(&own) {
            for old in self.rows.iter_mut().flatten() {
                *old = &*old * &own;
            }
            self.denominator = &self.denominator * &own;
        }
        add_at(
            &mut self.rows[cosine as usize],
            sine as usize,
            &times(value.numerator(), &new),
        );
    }

    pub(crate) fn add(&self, other: &Self) -> Self {
        let (own, new) = self.denominator.cofactors(&other.denominator);
        let mut result = Self {
            rows: self
                .rows
                .each_ref()
                .map(|row| row.iter().map(|value| times(value, &own)).collect()),
            denominator: times(&self.denominator, &own),
        };
        for (row, other) in result.rows.iter_mut().zip(&other.rows) {
            for (power, value) in other.iter().enumerate() {
                add_at(row, power, &times(value, &new));
            }
        }
        result
    }

    pub(crate) fn scale(&self, factor: &Rational) -> Self {
        Self {
            rows: self.rows.each_ref().map(|row| {
                row.iter()
                    .map(|value| times(value, factor.numerator()))
                    .collect()
            }),
            denominator: times(&self.denominator, factor.denominator()),
        }
        .shortened()
    }

    pub(crate) fn mul(&self, other: &Self) -> Self {
        let mut rows = [Vec::new(), Vec::new()];
        for (c, own) in self.rows.iter().enumerate() {
            for (d, others) in other.rows.iter().enumerate() {
                for (s, a) in own.iter().enumerate().filter(|(_, a)| !a.is_zero()) {
                    for (t, b) in others.iter().enumerate().filter(|(_, b)| !b.is_zero()) {
                        let value = a * b;
                        if c + d == 2 {
                            add_at(&mut rows[0], s + t, &value);
                            add_at(&mut rows[0], s + t + 2, &-value);
                        } else {
                            add_at(&mut rows[c + d], s + t, &value);
                        }
                    }
                }
            }
        }
        Self {
            rows,
            denominator: &self.denominator * &other.denominator,
        }
        .shortened()
    }

    fn shortened(mut self) -> Self {
        if self.denominator.bit_length() <= LONG_DENOMINATOR {
            return self;
        }
        let mut shared = self.denominator.clone();
        for value in self.rows.iter().flatten() {
            shared = shared.gcd(value);
            if is_one(&shared) {
                return self;
            }
        }
        for value in self.rows.iter_mut().flatten() {
            *value = value.divided_by_factor(&shared);
        }
        self.denominator = self.denominator.divided_by_factor(&shared);
        self
    }

    /// The polynomial with these Bernstein coefficients, in the parameter.
    pub(crate) fn bernstein(mut row: Vec<Rational>) -> Self {
        let mut result = Self::default();
        let mut binomial = Rational::one();
        for power in 0..row.len() {
            result.add_term((0, power as u32), &(&row[0] * &binomial));
            let left = row.len() - 1;
            binomial =
                binomial * Rational::from_i64(left as i64) / Rational::from_i64(power as i64 + 1);
            row = row.windows(2).map(|pair| &pair[1] - &pair[0]).collect();
            if row.is_empty() {
                break;
            }
        }
        result
    }

    pub(crate) fn derivative(&self) -> Self {
        Self {
            rows: self.rows.each_ref().map(|row| {
                row.iter()
                    .enumerate()
                    .skip(1)
                    .map(|(power, value)| value * &Integer::from_u64(power as u64))
                    .collect()
            }),
            denominator: self.denominator.clone(),
        }
    }

    /// The coefficients of a polynomial in one parameter, lowest power first.
    pub(crate) fn into_row(self) -> Vec<Rational> {
        let [row, _] = self.rows;
        let count = row
            .iter()
            .rposition(|value| !value.is_zero())
            .map_or(0, |last| last + 1);
        row.into_iter()
            .take(count)
            .map(|value| {
                Rational::new(value, self.denominator.clone()).expect("a positive denominator")
            })
            .collect()
    }

    /// The integral over the unit interval of a polynomial in one parameter. It
    /// is a sum over one denominator, and only an enclosure of it is read, so it
    /// is not brought to lowest terms.
    pub(crate) fn unit_integral(&self) -> (Integer, Integer) {
        let [row, _] = &self.rows;
        // A common multiple of every power's divisor.
        let mut multiple = Integer::one();
        for power in 1..=row.len() as u64 {
            let (more, _) = multiple.cofactors(&Integer::from_u64(power));
            multiple = &multiple * &more;
        }
        let sum = row
            .iter()
            .enumerate()
            .filter(|(_, value)| !value.is_zero())
            .fold(Integer::zero(), |sum, (power, value)| {
                let share = multiple.divided_by_factor(&Integer::from_u64(power as u64 + 1));
                &sum + &(value * &share)
            });
        (sum, &self.denominator * &multiple)
    }

    fn as_constant(&self) -> Option<Rational> {
        let [even, odd] = &self.rows;
        even.iter()
            .skip(1)
            .chain(odd)
            .all(Integer::is_zero)
            .then(|| self.coefficient((0, 0)))
    }
}

#[derive(Clone)]
struct Sweep {
    from: [Rational; 2],
    to: [Rational; 2],
    /// The integrals of the products of a cosine's power, none or one, and the
    /// low powers of a sine, by the sine's power.
    monomials: Vec<[[Rational; 2]; 2]>,
}

/// Moments of second order have powers up to this one on a plane's arcs.
const TABLED_POWERS: u32 = 6;

impl Sweep {
    fn contains(&self, point: &[Rational; 2]) -> bool {
        fn ordered(a: &[Rational; 2], b: &[Rational; 2]) -> bool {
            let half = |p: &[Rational; 2]| {
                p[1] > Rational::zero() || (p[1].is_zero() && p[0] >= Rational::zero())
            };
            if half(a) != half(b) {
                half(a)
            } else {
                &a[0] * &b[1] - &a[1] * &b[0] >= Rational::zero()
            }
        }
        if ordered(&self.from, &self.to) {
            ordered(&self.from, point) && ordered(point, &self.to)
        } else {
            ordered(&self.from, point) || ordered(point, &self.to)
        }
    }

    fn positive(&self, polynomial: &Polynomial) -> bool {
        // The sphere gauge denominator is A + B cos(theta) + C sin(theta).
        // A >= sqrt(B^2+C^2) proves nonnegativity on the whole carrier. At
        // equality its sole zero must lie outside the closed integration arc.
        if polynomial
            .terms()
            .any(|(power, _)| !matches!(power, (0, 0) | (1, 0) | (0, 1)))
        {
            return false;
        }
        let a = polynomial.coefficient((0, 0));
        let b = polynomial.coefficient((1, 0));
        let c = polynomial.coefficient((0, 1));
        if a <= Rational::zero() {
            return false;
        }
        let square = &a * &a;
        let radial = &b * &b + &c * &c;
        square > radial || (square == radial && !self.contains(&[-b / a.clone(), -c / a]))
    }

    fn angle(&self) -> Angle {
        let dot = &self.from[0] * &self.to[0] + &self.from[1] * &self.to[1];
        let cross = &self.from[0] * &self.to[1] - &self.from[1] * &self.to[0];
        let wrap = dot >= Rational::zero() && cross.sign() == Sign::Negative;
        Angle {
            cosine: Value::Rational(dot),
            sine: Value::Rational(cross),
            wrap,
        }
    }

    fn monomial(&self, cosine: u32, sine: u32) -> [Rational; 2] {
        match self.monomials.get(sine as usize) {
            Some(known) => known[cosine as usize].clone(),
            None => self.integrated(cosine, sine),
        }
    }

    /// The integral of a polynomial: what multiplies the swept angle, and the rest.
    /// Both are sums over one denominator, and only enclosures of them are read,
    /// so neither is brought to lowest terms.
    fn integral(&self, row: &Polynomial) -> (Value, Value) {
        let mut denominator = Integer::one();
        let mut parts = Vec::new();
        for (cosine, own) in row.rows.iter().enumerate() {
            for (sine, coefficient) in own.iter().enumerate().filter(|(_, x)| !x.is_zero()) {
                let monomial = self.monomial(cosine as u32, sine as u32);
                for value in &monomial {
                    let (more, _) = denominator.cofactors(value.denominator());
                    denominator = times(&denominator, &more);
                }
                parts.push((coefficient, monomial));
            }
        }
        let mut sums = [Integer::zero(), Integer::zero()];
        for (coefficient, monomial) in parts {
            for (sum, value) in sums.iter_mut().zip(&monomial) {
                if !value.is_zero() {
                    let share = denominator.divided_by_factor(value.denominator());
                    *sum = &*sum + &(coefficient * &(value.numerator() * &share));
                }
            }
        }
        let denominator = &denominator * &row.denominator;
        let [angle, endpoint] = sums;
        (
            Value::Ratio(angle, denominator.clone()),
            Value::Ratio(endpoint, denominator),
        )
    }

    // Integral = coefficient * swept_angle + rational endpoint term.
    fn integrated(&self, cosine: u32, sine: u32) -> [Rational; 2] {
        let [c0, s0] = &self.from;
        let [c1, s1] = &self.to;
        if cosine == 1 {
            let power = i32::try_from(sine + 1).unwrap();
            return [
                Rational::zero(),
                (s1.pow(power).unwrap() - s0.pow(power).unwrap())
                    / Rational::from_i64(i64::from(power)),
            ];
        }
        match sine {
            0 => [Rational::one(), Rational::zero()],
            1 => [Rational::zero(), c0 - c1],
            k => {
                let divisor = Rational::from_i64(i64::from(k));
                let factor = Rational::from_i64(i64::from(k - 1)) / divisor.clone();
                let [angle, endpoint] = self.monomial(0, k - 2);
                let power = i32::try_from(k - 1).unwrap();
                [
                    angle * factor.clone(),
                    endpoint * factor
                        - (&s1.pow(power).unwrap() * c1 - &s0.pow(power).unwrap() * c0) / divisor,
                ]
            }
        }
    }
}

pub(crate) struct Analytic {
    angle: Option<Angle>,
    integrals: Vec<(Value, Value)>,
    /// An irrational constant that multiplies each integral, or none at all.
    scales: Vec<Option<Real>>,
}

enum Value {
    Rational(Rational),
    /// A numerator over a positive denominator, not in lowest terms.
    Ratio(Integer, Integer),
    Algebraic(Real),
}

impl Value {
    fn is_zero(&self) -> bool {
        match self {
            Self::Rational(value) => value.is_zero(),
            Self::Ratio(numerator, _) => numerator.is_zero(),
            Self::Algebraic(_) => false,
        }
    }

    fn evaluate(&self, work: &mut Work) -> Checked<Ball> {
        match self {
            Self::Rational(value) => work.rational(value),
            Self::Ratio(numerator, denominator) => work.ratio(numerator, denominator),
            Self::Algebraic(value) => work.real(value),
        }
    }
}

struct Angle {
    cosine: Value,
    sine: Value,
    wrap: bool,
}

impl Angle {
    fn evaluate(&self, work: &mut Work) -> Checked<Ball> {
        let cosine = self.cosine.evaluate(work)?;
        let sine = self.sine.evaluate(work)?;
        let angle = super::angle(&cosine, &sine, work)?;
        if self.wrap {
            let pi = work.pi()?;
            let two = work.rational(&Rational::from_i64(2))?;
            let period = work.mul(&pi, &two)?;
            work.add(&angle, &period)
        } else {
            Ok(angle)
        }
    }
}

impl Analytic {
    pub(crate) fn evaluate(&self, work: &mut Work) -> Checked<Vec<Ball>> {
        let angle = if self
            .integrals
            .iter()
            .any(|(coefficient, _)| !coefficient.is_zero())
        {
            Some(self.angle.as_ref().unwrap().evaluate(work)?)
        } else {
            None
        };
        let mut values = Vec::with_capacity(self.integrals.len());
        for (index, (coefficient, endpoint)) in self.integrals.iter().enumerate() {
            let mut value = endpoint.evaluate(work)?;
            if !coefficient.is_zero() {
                let coefficient = coefficient.evaluate(work)?;
                let term = work.mul(&coefficient, angle.as_ref().unwrap())?;
                value = work.add(&term, &value)?;
            }
            if let Some(Some(scale)) = self.scales.get(index) {
                let scale = work.real(scale)?;
                value = work.mul(&value, &scale)?;
            }
            values.push(value);
        }
        Ok(values)
    }
}

/// The position along an arc and its derivative, as polynomials of a parameter
/// in `[0, 1]` or of a swept angle's cosine and sine. Every property of a body
/// asks for them, and they are the same for all.
#[derive(Clone)]
pub(crate) struct ArcInputs {
    inputs: Vec<Polynomial>,
    sweep: Option<Sweep>,
}

impl ArcInputs {
    /// `None` for an arc that has no such form in plain numbers.
    pub(crate) fn new(curve: &Curve, from: &RPoint3, to: &RPoint3) -> Option<Self> {
        if from == to {
            return None;
        }
        let mut inputs = Vec::with_capacity(6);
        let sweep = match curve {
            Curve::Line(line) => {
                let origin = line.origin.as_rational()?;
                let line_direction = line.dir.as_rational()?;
                if [from, to].iter().any(|point| {
                    !point
                        .minus(&origin)
                        .cross(&line_direction)
                        .norm_squared()
                        .is_zero()
                }) {
                    return None;
                }
                let delta = to.minus(from);
                for (origin, delta) in components(from).into_iter().zip(direction(&delta)) {
                    let mut polynomial = Polynomial::constant(origin.clone());
                    polynomial.add_term((0, 1), delta);
                    inputs.push(polynomial);
                }
                inputs.extend(direction(&delta).map(|d| Polynomial::constant(d.clone())));
                None
            }
            Curve::Circle(circle) => {
                let center = circle.center.as_rational()?;
                let normal = circle.normal.as_rational()?;
                let reference = circle.ref_dir.as_rational()?;
                let radius_sq = circle.radius_sq.as_rational()?;
                let (u, v) = circle_basis(&normal, &reference, &radius_sq)?;
                Some(trigonometric_inputs(
                    &center,
                    &u,
                    &v,
                    from,
                    to,
                    &mut inputs,
                )?)
            }
            Curve::Ellipse(ellipse) => {
                let center = ellipse.center.as_rational()?;
                let normal = ellipse.normal.as_rational()?;
                let major_dir = ellipse.major_dir.as_rational()?;
                let major_sq = ellipse.major_sq.as_rational()?;
                let minor_sq = ellipse.minor_sq.as_rational()?;
                let u = scale(&major_dir, &sqrt(&(&major_sq / &major_dir.norm_squared()))?);
                let second = normal.cross(&major_dir);
                let v = scale(&second, &sqrt(&(&minor_sq / &second.norm_squared()))?);
                Some(trigonometric_inputs(
                    &center,
                    &u,
                    &v,
                    from,
                    to,
                    &mut inputs,
                )?)
            }
            // One polynomial span between its two ends, as a line is.
            Curve::BSpline(spline) => {
                let ends = [0, spline.control_count() - 1]
                    .map(|index| spline.control(index).as_rational());
                let forward = match ends.each_ref().map(Option::as_ref) {
                    [Some(first), Some(last)] if first == from && last == to => true,
                    [Some(first), Some(last)] if first == to && last == from => false,
                    _ => return None,
                };
                let position = span_polynomials(spline, forward)?;
                let derivative = position.each_ref().map(Polynomial::derivative);
                inputs.extend(position);
                inputs.extend(derivative);
                None
            }
            _ => return None,
        };
        Some(Self { inputs, sweep })
    }
}

impl Program {
    /// The outputs as rational coefficients of a parameter in `[0, 1]`, lowest
    /// power first, where each is a polynomial in it.
    pub(crate) fn unit_polynomials(&self) -> Option<Vec<Vec<Rational>>> {
        let mut parameter = Polynomial::default();
        parameter.add_term((0, 1), &Rational::one());
        let values = self.substitute(&[parameter], &[], None);
        self.outputs
            .iter()
            .map(|output| Some(values[*output].clone()?.into_row()))
            .collect()
    }

    #[cfg(test)]
    pub(crate) fn analytic(&self, curve: &Curve, from: &RPoint3, to: &RPoint3) -> Option<Analytic> {
        self.analytic_along(&ArcInputs::new(curve, from, to)?, &[])
    }

    /// The integrals along an arc, where every output is a polynomial on it.
    pub(crate) fn analytic_along(
        &self,
        arc: &ArcInputs,
        constants: &[Option<Rational>],
    ) -> Option<Analytic> {
        let ArcInputs { inputs, sweep } = arc;
        let values = self.substitute(inputs, constants, sweep.as_ref());
        let (outputs, scales): (Vec<_>, Vec<_>) = self
            .outputs
            .iter()
            .map(|output| self.factored(*output, constants))
            .unzip();
        let rows = outputs
            .iter()
            .map(|output| values[*output].as_ref())
            .collect::<Option<Vec<_>>>()?;
        let integrals: Vec<_> = rows
            .into_iter()
            .map(|row| match sweep {
                Some(sweep) => sweep.integral(row),
                None => {
                    let (numerator, denominator) = row.unit_integral();
                    (
                        Value::Rational(Rational::zero()),
                        Value::Ratio(numerator, denominator),
                    )
                }
            })
            .collect();
        let angle = if integrals
            .iter()
            .any(|(coefficient, _)| !coefficient.is_zero())
        {
            sweep.as_ref().map(Sweep::angle)
        } else {
            None
        };
        Some(Analytic {
            angle,
            integrals,
            scales,
        })
    }

    /// An output that is an irrational constant times another value, such as a
    /// cylinder's area and its radius: that value, and the constant.
    fn factored(&self, output: usize, constants: &[Option<Rational>]) -> (usize, Option<Real>) {
        let irrational = |index: usize| match &self.nodes[index] {
            Node::Exact(i) if !matches!(constants.get(*i), Some(Some(_))) => {
                Some(self.exact[*i].clone())
            }
            _ => None,
        };
        if let Node::Mul(a, b) = self.nodes[output] {
            if let Some(scale) = irrational(a) {
                return (b, Some(scale));
            }
            if let Some(scale) = irrational(b) {
                return (a, Some(scale));
            }
        }
        (output, None)
    }

    /// Each node as a polynomial, or `None` for one that is not.
    fn substitute(
        &self,
        inputs: &[Polynomial],
        constants: &[Option<Rational>],
        sweep: Option<&Sweep>,
    ) -> Vec<Option<Polynomial>> {
        let mut values: Vec<Option<Polynomial>> = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            values.push(polynomial_node(node, &values, inputs, constants, sweep));
        }
        values
    }
}

/// A single polynomial span's coordinates in its parameter, or in one less it
/// when it is run backwards. `None` for a curve of several or rational spans.
fn span_polynomials(
    spline: &catallax_shapes::BSplineCurve,
    forward: bool,
) -> Option<[Polynomial; 3]> {
    if spline.control_count() != spline.degree() + 1
        || spline
            .weights()
            .any(|w| w.rational_ref() != Some(&Rational::one()))
    {
        return None;
    }
    let mut controls = spline
        .controls()
        .map(catallax_shapes::Point3::as_rational)
        .collect::<Option<Vec<_>>>()?;
    if !forward {
        controls.reverse();
    }
    Some(std::array::from_fn(|axis| {
        Polynomial::bernstein(
            controls
                .iter()
                .map(|p| components(p)[axis].clone())
                .collect(),
        )
    }))
}

fn polynomial_node(
    node: &Node,
    values: &[Option<Polynomial>],
    inputs: &[Polynomial],
    constants: &[Option<Rational>],
    sweep: Option<&Sweep>,
) -> Option<Polynomial> {
    let value = |index: usize| values[index].as_ref();
    Some(match node {
        Node::Constant(r) => Polynomial::constant(r.clone()),
        Node::Exact(i) => Polynomial::constant(constants.get(*i)?.as_ref()?.clone()),
        Node::Input(i) => inputs.get(*i)?.clone(),
        Node::Add(a, b) => value(*a)?.add(value(*b)?),
        Node::Mul(a, b) => value(*a)?.mul(value(*b)?),
        Node::Neg(a) => value(*a)?.scale(&Rational::from_i64(-1)),
        Node::Div(a, b) | Node::GaugeDiv(a, b) => {
            let divisor = value(*b)?;
            if let Some(divisor) = divisor.as_constant() {
                value(*a)?.scale(&divisor.recip()?)
            } else if value(*a)?.is_zero() && sweep.is_some_and(|s| s.positive(divisor)) {
                Polynomial::default()
            } else {
                return None;
            }
        }
        Node::Sqrt(a) => Polynomial::constant(sqrt(&value(*a)?.as_constant()?)?),
        Node::Angle(..) => return None,
    })
}

fn scale(vector: &RVector3, factor: &Rational) -> RVector3 {
    RVector3::new(&vector.x * factor, &vector.y * factor, &vector.z * factor)
}

fn trigonometric_inputs(
    center: &RPoint3,
    u: &RVector3,
    v: &RVector3,
    from: &RPoint3,
    to: &RPoint3,
    inputs: &mut Vec<Polynomial>,
) -> Option<Sweep> {
    let coordinates = |point: &RPoint3| {
        let delta = point.minus(center);
        [
            delta.dot(u) / u.norm_squared(),
            delta.dot(v) / v.norm_squared(),
        ]
    };
    let mut sweep = Sweep {
        from: coordinates(from),
        to: coordinates(to),
        monomials: Vec::new(),
    };
    if [from, to]
        .iter()
        .any(|point| !point.minus(center).dot(&u.cross(v)).is_zero())
    {
        return None;
    }
    if [&sweep.from, &sweep.to]
        .iter()
        .any(|p| &p[0] * &p[0] + &p[1] * &p[1] != Rational::one())
    {
        return None;
    }
    for ((center, u), v) in components(center)
        .into_iter()
        .zip(direction(u))
        .zip(direction(v))
    {
        let mut position = Polynomial::constant(center.clone());
        position.add_term((1, 0), u);
        position.add_term((0, 1), v);
        inputs.push(position);
    }
    for power in 0..=TABLED_POWERS {
        let found = [0, 1].map(|cosine| sweep.integrated(cosine, power));
        sweep.monomials.push(found);
    }
    for (u, v) in direction(u).into_iter().zip(direction(v)) {
        let mut derivative = Polynomial::default();
        derivative.add_term((0, 1), &-u);
        derivative.add_term((1, 0), v);
        inputs.push(derivative);
    }
    Some(sweep)
}

#[cfg(test)]
mod tests {
    #[test]
    fn circle_basis_can_replace_an_irrational_length_reference() {
        for (normal, reference) in [
            (vector(0, 0, -12), vector(1, 1, 0)),
            (vector(3, 4, 12), vector(48, 39, -25)),
        ] {
            let (u, v) = circle_basis(&normal, &reference, &Rational::one()).unwrap();
            assert_eq!(u.norm_squared(), Rational::one());
            assert_eq!(v.norm_squared(), Rational::one());
            assert!(u.dot(&v).is_zero());
            assert!(u.cross(&v).cross(&normal).norm_squared().is_zero());
            assert_eq!(u.cross(&v).dot(&normal).sign(), Sign::Positive);
        }
    }

    use super::*;
    use crate::surface::{self, Property};
    use catallax_numbers::{BudgetPolicy, Decider};
    use catallax_shapes::{Circle, Plane, Sphere, Surface};

    fn r(value: i64) -> Rational {
        Rational::from_i64(value)
    }

    fn point(x: i64, y: i64, z: i64) -> RPoint3 {
        RPoint3::new(r(x), r(y), r(z))
    }

    fn vector(x: i64, y: i64, z: i64) -> RVector3 {
        RVector3::new(r(x), r(y), r(z))
    }

    #[test]
    fn circular_sweeps_preserve_long_arcs_across_reference_seams() {
        let surface = Surface::Plane(
            Plane::new(
                (point(0, 0, 0)).into(),
                (vector(0, 0, 1)).into(),
                (vector(1, 0, 0)).into(),
                &mut catallax_numbers::Decider::default(),
            )
            .unwrap(),
        );
        let program = surface::compile(
            &surface,
            &point(0, 0, 0),
            Property::Area,
            false,
            &vector(0, 0, 1).to_real(),
        )
        .unwrap()
        .boundary;
        for reference in [
            vector(1, 0, 0),
            vector(3, 4, 0),
            vector(-3, -4, 0),
            vector(1, 1, 0),
        ] {
            let curve = Curve::Circle(
                Circle::new(
                    (point(0, 0, 0)).into(),
                    (vector(0, 0, 1)).into(),
                    (r(4)).into(),
                    (reference).into(),
                    &mut catallax_numbers::Decider::default(),
                )
                .unwrap(),
            );
            for (from, to, multiple) in [
                (point(2, 0, 0), point(0, 2, 0), 1),
                (point(0, 2, 0), point(2, 0, 0), 3),
            ] {
                let integral = program.analytic(&curve, &from, &to).unwrap();
                let policy = BudgetPolicy::default();
                let dec = Decider::default();
                let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
                let value = integral.evaluate(&mut work).unwrap().remove(0);
                let expected = &Ball::pi(512) * &Ball::from_rational(&r(multiple), 512);
                assert!(value.lo() <= expected.lo() && value.hi() >= expected.hi());
                assert!(value.hi() - value.lo() <= Rational::parse("1e-30").unwrap());
            }
        }
    }

    #[test]
    fn zero_meridian_form_never_erases_a_gauge_pole_on_the_arc() {
        let surface = Surface::Sphere(
            Sphere::new(
                (point(0, 0, 0)).into(),
                (r(2)).into(),
                (vector(0, 0, 1)).into(),
                (vector(1, 0, 0)).into(),
                &mut catallax_numbers::Decider::default(),
            )
            .unwrap(),
        );
        let program = surface::compile(
            &surface,
            &point(0, 0, 0),
            Property::Area,
            false,
            &vector(0, 0, 1).to_real(),
        )
        .unwrap()
        .boundary;
        let curve = Curve::Circle(
            Circle::new(
                (point(0, 0, 0)).into(),
                (vector(1, 0, 0)).into(),
                (r(4)).into(),
                (vector(0, 1, 0)).into(),
                &mut catallax_numbers::Decider::default(),
            )
            .unwrap(),
        );
        // +y to +z is a quarter turn away from the south gauge pole.
        let integral = program
            .analytic(&curve, &point(0, 2, 0), &point(0, 0, 2))
            .unwrap();
        let policy = BudgetPolicy::default();
        let dec = Decider::default();
        let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
        let value = integral.evaluate(&mut work).unwrap().remove(0);
        assert!(value.lo().is_zero() && value.hi().is_zero());
        // The complementary three-quarter turn passes through the pole.
        assert!(
            program
                .analytic(&curve, &point(0, 0, 2), &point(0, 2, 0))
                .is_none()
        );
        // A pole at either closed endpoint also requires the existing fallback.
        assert!(
            program
                .analytic(&curve, &point(0, 2, 0), &point(0, 0, -2))
                .is_none()
        );
    }
}
