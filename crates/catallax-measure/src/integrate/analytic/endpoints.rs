//! Polynomial carrier integrals with exact, possibly algebraic, trim endpoints.

use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, Sign, StrictSign};
use catallax_shapes::{Curve, Point3};

use super::{
    Analytic, Angle, Polynomial, Program, Value, circle_basis, scale, sqrt, trigonometric_inputs,
};
use crate::planar::{components, direction};

fn sign(value: &Real, dec: &mut Decider) -> Result<Option<Sign>, Refusal> {
    Ok(match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Some(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Some(Sign::Negative),
        Outcome::ProvenCoincident(_) => Some(Sign::Zero),
        Outcome::NotExact(_) => None,
        Outcome::Refused(error) => return Err(error),
    })
}

fn monomial(from: &[Real; 2], to: &[Real; 2], cosine: u32, sine: u32) -> (Rational, Real) {
    let [c0, s0] = from;
    let [c1, s1] = to;
    if cosine == 1 {
        let power = sine + 1;
        return (
            Rational::zero(),
            (s1.pow_u32(power) - s0.pow_u32(power)) / Real::from_i64(i64::from(power)),
        );
    }
    match sine {
        0 => (Rational::one(), Real::zero()),
        1 => (Rational::zero(), c0 - c1),
        k => {
            let divisor = Rational::from_i64(i64::from(k));
            let factor = Rational::from_i64(i64::from(k - 1)) / divisor.clone();
            let (angle, endpoint) = monomial(from, to, 0, k - 2);
            (
                angle * factor.clone(),
                endpoint * Real::from(factor)
                    - (&s1.pow_u32(k - 1) * c1 - &s0.pow_u32(k - 1) * c0) / Real::from(divisor),
            )
        }
    }
}

/// An arc whose ends are proved to lie on its rational carrier: position and
/// derivative as polynomials of the carrier's parameter, the parameter at each
/// end, and the angle it sweeps where the carrier turns.
#[derive(Clone)]
pub(super) struct Placed {
    inputs: Vec<Polynomial>,
    ends: [[Real; 2]; 2],
    angle: Option<(Real, Real, bool)>,
}

impl Placed {
    pub(super) fn new(
        curve: &Curve,
        [from, to]: [&Point3; 2],
        held: bool,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let mut inputs = Vec::with_capacity(6);
        let mut angle = None;
        let (start, end) = match curve {
            Curve::Line(line) => {
                let origin = line.origin.as_rational().unwrap();
                let delta = line.dir.as_rational().unwrap();
                let offset = [from, to].map(|p| p.minus(&line.origin));
                for offset in &offset {
                    if !held
                        && sign(&offset.cross(&line.dir).norm_squared(), dec)? != Some(Sign::Zero)
                    {
                        return Ok(None);
                    }
                }
                for (origin, delta) in components(&origin).into_iter().zip(direction(&delta)) {
                    let mut polynomial = Polynomial::constant(origin.clone());
                    polynomial.add_term((0, 1), delta);
                    inputs.push(polynomial);
                }
                inputs.extend(direction(&delta).map(|d| Polynomial::constant(d.clone())));
                let norm = Real::from(delta.norm_squared());
                let [start, end] = offset.map(|v| &v.dot(&line.dir) / &norm);
                ([Real::zero(), start], [Real::zero(), end])
            }
            Curve::Circle(_) | Curve::Ellipse(_) => {
                let (center, normal, reference, a2, b2) = match curve {
                    Curve::Circle(c) => {
                        (&c.center, &c.normal, &c.ref_dir, &c.radius_sq, &c.radius_sq)
                    }
                    Curve::Ellipse(c) => {
                        (&c.center, &c.normal, &c.major_dir, &c.major_sq, &c.minor_sq)
                    }
                    _ => unreachable!(),
                };
                let center_r = center.as_rational().unwrap();
                let normal_r = normal.as_rational().unwrap();
                let reference_r = reference.as_rational().unwrap();
                let basis = match curve {
                    Curve::Circle(_) => {
                        circle_basis(&normal_r, &reference_r, &a2.as_rational().unwrap())
                    }
                    _ => {
                        let a = sqrt(&(a2.as_rational().unwrap() / reference_r.norm_squared()));
                        let second = normal_r.cross(&reference_r);
                        let b = sqrt(&(b2.as_rational().unwrap() / second.norm_squared()));
                        a.zip(b)
                            .map(|(a, b)| (scale(&reference_r, &a), scale(&second, &b)))
                    }
                };
                let Some((u, v)) = basis else {
                    return Ok(None);
                };
                trigonometric_inputs(
                    &center_r,
                    &u,
                    &v,
                    &center_r.plus(&u),
                    &center_r.plus(&v),
                    &mut inputs,
                )
                .unwrap();
                let offset = [from, to].map(|p| p.minus(center));
                let uv = [u.to_real(), v.to_real()];
                let coordinates = offset.each_ref().map(|q| {
                    std::array::from_fn::<_, 2, _>(|i| q.dot(&uv[i]) / uv[i].norm_squared())
                });
                for (q, coordinates) in offset.iter().zip(&coordinates) {
                    if !held
                        && (sign(&q.dot(normal), dec)? != Some(Sign::Zero)
                            || sign(
                                &(coordinates[0].square() + coordinates[1].square() - Real::one()),
                                dec,
                            )? != Some(Sign::Zero))
                    {
                        return Ok(None);
                    }
                }
                let [start, end] = coordinates;
                let cosine = &start[0] * &end[0] + &start[1] * &end[1];
                let sine = &start[0] * &end[1] - &start[1] * &end[0];
                let Some(cosine_sign) = sign(&cosine, dec)? else {
                    return Ok(None);
                };
                let Some(sine_sign) = sign(&sine, dec)? else {
                    return Ok(None);
                };
                if cosine_sign == Sign::Positive && sine_sign == Sign::Zero {
                    return Ok(None);
                }
                let wrap = cosine_sign != Sign::Negative && sine_sign == Sign::Negative;
                angle = Some((cosine, sine, wrap));
                (start, end)
            }
            Curve::BSpline(spline) => {
                let Some(position) = super::span_polynomials(spline, true) else {
                    return Ok(None);
                };
                let derivative = position.each_ref().map(Polynomial::derivative);
                inputs.extend(position);
                inputs.extend(derivative);
                let mut ends = Vec::with_capacity(2);
                for point in [from, to] {
                    let Some(at) = spline.parameter_on(point, dec)? else {
                        return Ok(None);
                    };
                    ends.push([Real::zero(), at.value().clone()]);
                }
                let end = ends.pop().expect("two ends");
                (ends.remove(0), end)
            }
            _ => return Ok(None),
        };
        Ok(Some(Self {
            inputs,
            ends: [start, end],
            angle,
        }))
    }
}

impl Program {
    /// The outputs along a placed arc, or none where one of them is no
    /// polynomial there.
    pub(super) fn algebraic_endpoints(
        &self,
        arc: &Placed,
        constants: &[Option<Rational>],
    ) -> Option<Analytic> {
        let [start, end] = &arc.ends;
        // Variable divisors, including a sphere's gauge, do not become
        // polynomial merely because its endpoints are algebraic.
        let polynomials = self.substitute(&arc.inputs, constants, None);
        let (outputs, scales): (Vec<_>, Vec<_>) = self
            .outputs
            .iter()
            .map(|output| self.factored(*output, constants))
            .unzip();
        let rows = outputs
            .iter()
            .map(|output| polynomials[*output].as_ref())
            .collect::<Option<Vec<_>>>()?;
        let values = rows
            .into_iter()
            .map(|row| {
                let mut swept = Rational::zero();
                let mut endpoint = Real::zero();
                for ((c, s), coefficient) in row.terms() {
                    let (a, e) = if arc.angle.is_some() {
                        monomial(start, end, c, s)
                    } else {
                        let power = s + 1;
                        (
                            Rational::zero(),
                            (end[1].pow_u32(power) - start[1].pow_u32(power))
                                / Real::from_i64(i64::from(power)),
                        )
                    };
                    swept = swept + &coefficient * &a;
                    endpoint = endpoint + Real::from(coefficient) * e;
                }
                (Value::Rational(swept), Value::Algebraic(endpoint))
            })
            .collect();
        Some(Analytic {
            angle: arc.angle.as_ref().map(|(cosine, sine, wrap)| Angle {
                cosine: Value::Algebraic(cosine.clone()),
                sine: Value::Algebraic(sine.clone()),
                wrap: *wrap,
            }),
            integrals: values,
            scales,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::integrate::Work;
    use crate::surface::{self, Property};
    use catallax_numbers::{Ball, BudgetPolicy};
    use catallax_shapes::{Circle, Plane, RPoint3, RVector3, Surface};

    #[test]
    fn algebraic_circle_endpoints_keep_the_complementary_long_sweep() {
        let point = |x: i64, y: i64, z: i64| RPoint3::new(x.into(), y.into(), z.into());
        let vector = |x: i64, y: i64, z: i64| RVector3::new(x.into(), y.into(), z.into());
        let mut dec = Decider::default();
        let plane = Surface::Plane(
            Plane::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                vector(1, 0, 0).into(),
                &mut dec,
            )
            .unwrap(),
        );
        let circle = Curve::Circle(
            Circle::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                Real::from_i64(2),
                vector(1, 1, 0).into(),
                &mut dec,
            )
            .unwrap(),
        );
        let program = surface::compile(
            &plane,
            &point(0, 0, 0),
            Property::Area,
            false,
            &vector(0, 0, 1).to_real(),
        )
        .unwrap()
        .boundary;
        let root = Real::from_i64(2).sqrt();
        let a = Point3::new(root.clone(), Real::zero(), Real::zero());
        let b = Point3::new(Real::zero(), root, Real::zero());
        for (from, to, multiple) in [(&a, &b, 1), (&b, &a, 3)] {
            let integral = program
                .analytic_reduced(
                    &mut super::super::reduced::Reduced::new(&circle, from, to, false, &mut dec)
                        .unwrap(),
                    &mut dec,
                )
                .unwrap()
                .unwrap();
            let policy = BudgetPolicy::default();
            let mut work = Work::new(&policy, 128, policy.max_work, &dec).unwrap();
            let actual = integral.evaluate(&mut work).unwrap().remove(0);
            let expected = &Ball::pi(512)
                * &Ball::from_rational(&Rational::from_ratio(multiple, 2).unwrap(), 512);
            assert!(actual.lo() <= expected.lo() && actual.hi() >= expected.hi());
            assert!(actual.hi() - actual.lo() <= Rational::parse("1e-30").unwrap());
        }
    }
}
