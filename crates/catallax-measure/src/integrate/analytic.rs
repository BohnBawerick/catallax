//! Integrate polynomial boundary forms on rationally framed analytic arcs.
//!
//! Substitution and antiderivatives are exact. Only the swept angle needs Ball
//! arithmetic. Unsupported radicals or variable divisors keep Taylor quadrature.

use std::collections::BTreeMap;

use catallax_shapes::{Curve, RPoint3, RVector3};

use super::{Checked, Node, Program, Work};
use crate::planar::{components, direction, sqrt};
use catallax_numbers::{Ball, Rational, Real, Sign};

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

// cos(theta)^2 = 1 - sin(theta)^2, so the cosine degree is at most one.
#[derive(Clone, Default)]
struct Polynomial(BTreeMap<(u32, u32), Rational>);

impl Polynomial {
    fn constant(value: Rational) -> Self {
        let mut result = Self::default();
        result.add_term((0, 0), value);
        result
    }

    fn add_term(&mut self, power: (u32, u32), value: Rational) {
        let sum = self.0.entry(power).or_insert_with(Rational::zero);
        *sum = &*sum + &value;
        if sum.is_zero() {
            self.0.remove(&power);
        }
    }

    fn add(&self, other: &Self) -> Self {
        let mut result = self.clone();
        for (power, value) in &other.0 {
            result.add_term(*power, value.clone());
        }
        result
    }

    fn scale(&self, factor: &Rational) -> Self {
        let mut result = Self::default();
        for (power, value) in &self.0 {
            result.add_term(*power, value * factor);
        }
        result
    }

    fn mul(&self, other: &Self) -> Self {
        let mut result = Self::default();
        for ((c, s), a) in &self.0 {
            for ((d, t), b) in &other.0 {
                let value = a * b;
                if c + d == 2 {
                    result.add_term((0, s + t), value.clone());
                    result.add_term((0, s + t + 2), -value);
                } else {
                    result.add_term((c + d, s + t), value);
                }
            }
        }
        result
    }

    // The polynomial with these Bernstein coefficients, in the sine's powers.
    fn bernstein(mut row: Vec<Rational>) -> Self {
        let mut result = Self::default();
        let mut binomial = Rational::one();
        for power in 0..row.len() {
            result.add_term((0, power as u32), &row[0] * &binomial);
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

    fn derivative(&self) -> Self {
        let mut result = Self::default();
        for ((cosine, power), value) in &self.0 {
            if *power > 0 {
                result.add_term(
                    (*cosine, power - 1),
                    value * &Rational::from_i64(i64::from(*power)),
                );
            }
        }
        result
    }

    fn as_constant(&self) -> Option<Rational> {
        if self.0.is_empty() {
            Some(Rational::zero())
        } else if self.0.len() == 1 {
            self.0.get(&(0, 0)).cloned()
        } else {
            None
        }
    }
}

struct Sweep {
    from: [Rational; 2],
    to: [Rational; 2],
}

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
            .0
            .keys()
            .any(|p| !matches!(p, (0, 0) | (1, 0) | (0, 1)))
        {
            return false;
        }
        let get = |power| {
            polynomial
                .0
                .get(&power)
                .cloned()
                .unwrap_or_else(Rational::zero)
        };
        let a = get((0, 0));
        let b = get((1, 0));
        let c = get((0, 1));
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

    // Integral = coefficient * swept_angle + rational endpoint term.
    fn monomial(&self, cosine: u32, sine: u32) -> [Rational; 2] {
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
    integrals: Vec<(Rational, Value)>,
    /// An irrational constant that multiplies each integral, or none at all.
    scales: Vec<Option<Real>>,
}

enum Value {
    Rational(Rational),
    Algebraic(Real),
}

impl Value {
    fn evaluate(&self, work: &mut Work) -> Checked<Ball> {
        match self {
            Self::Rational(value) => work.rational(value),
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
                let coefficient = work.rational(coefficient)?;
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

// The integral of a parameter's power over the unit interval.
fn unit_monomial(power: u32) -> Rational {
    Rational::one() / Rational::from_i64(i64::from(power) + 1)
}

impl Program {
    /// The outputs as rational coefficients of a parameter in `[0, 1]`, lowest
    /// power first, where each is a polynomial in it.
    pub(crate) fn unit_polynomials(&self) -> Option<Vec<Vec<Rational>>> {
        let mut parameter = Polynomial::default();
        parameter.add_term((0, 1), Rational::one());
        let values = self.substitute(&[parameter], &[], None);
        self.outputs
            .iter()
            .map(|output| {
                let terms = &values[*output].as_ref()?.0;
                let count = terms.keys().map(|(_, power)| power + 1).max().unwrap_or(0);
                let mut row = vec![Rational::zero(); count as usize];
                for ((_, power), value) in terms {
                    row[*power as usize] = value.clone();
                }
                Some(row)
            })
            .collect()
    }

    pub(crate) fn analytic(&self, curve: &Curve, from: &RPoint3, to: &RPoint3) -> Option<Analytic> {
        self.analytic_rational(curve, from, to, &[])
    }

    fn analytic_rational(
        &self,
        curve: &Curve,
        from: &RPoint3,
        to: &RPoint3,
        constants: &[Option<Rational>],
    ) -> Option<Analytic> {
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
                    polynomial.add_term((0, 1), delta.clone());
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
        let values = self.substitute(&inputs, constants, sweep.as_ref());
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
            .map(|row| {
                let mut result = [Rational::zero(), Rational::zero()];
                for ((cosine, sine), coefficient) in &row.0 {
                    let integral = if let Some(sweep) = &sweep {
                        sweep.monomial(*cosine, *sine)
                    } else {
                        [Rational::zero(), unit_monomial(*sine)]
                    };
                    for (sum, value) in result.iter_mut().zip(integral) {
                        *sum = &*sum + &(coefficient * &value);
                    }
                }
                let [coefficient, endpoint] = result;
                (coefficient, Value::Rational(endpoint))
            })
            .collect();
        let angle = if integrals
            .iter()
            .any(|(coefficient, _)| !coefficient.is_zero())
        {
            sweep.map(|sweep| sweep.angle())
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
            } else if value(*a)?.0.is_empty() && sweep.is_some_and(|s| s.positive(divisor)) {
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
    let sweep = Sweep {
        from: coordinates(from),
        to: coordinates(to),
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
        position.add_term((1, 0), u.clone());
        position.add_term((0, 1), v.clone());
        inputs.push(position);
    }
    for (u, v) in direction(u).into_iter().zip(direction(v)) {
        let mut derivative = Polynomial::default();
        derivative.add_term((0, 1), -u);
        derivative.add_term((1, 0), v.clone());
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
