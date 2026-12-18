//! Complete zeros of an analytic cutting equation on finite spline spans.

use super::*;
use catallax_numbers::Rational;
use std::collections::{BTreeMap, btree_map::Entry};

fn nonnegative(value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
    match dec.sign(value) {
        Outcome::Proven(catallax_numbers::StrictSign::Positive) => Ok(true),
        Outcome::Proven(catallax_numbers::StrictSign::Negative) => Ok(false),
        Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound => Ok(true),
        Outcome::ProvenCoincident(_) => Err(unresolved(
            "a spline meeting needs exact knot-span membership",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}

// Polynomial operators do not reserve work for their eager rational arithmetic.
pub(super) fn exact(
    a: &Real,
    b: &Real,
    multiply: bool,
    dec: &mut Decider,
) -> Result<Real, Refusal> {
    if let (Some(a), Some(b)) = (a.rational_ref(), b.rational_ref()) {
        dec.reserve_uncounted_arithmetic(a, b, multiply)?;
    } else {
        dec.charge_work(1)?;
    }
    Ok(if multiply { a * b } else { a + b })
}

fn accumulate(
    coefficients: &mut BTreeMap<Vec<u32>, Real>,
    exponents: Vec<u32>,
    coefficient: Real,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if coefficient.rational_ref().is_some_and(Rational::is_zero) {
        return Ok(());
    }
    match coefficients.entry(exponents) {
        Entry::Vacant(entry) => {
            entry.insert(coefficient);
        }
        Entry::Occupied(mut entry) => {
            let sum = exact(entry.get(), &coefficient, false, dec)?;
            if sum.rational_ref().is_some_and(Rational::is_zero) {
                entry.remove();
            } else {
                entry.insert(sum);
            }
        }
    }
    Ok(())
}

fn product(a: &RealPoly, b: &RealPoly, dec: &mut Decider) -> Result<RealPoly, Refusal> {
    let mut coefficients = BTreeMap::new();
    let right = b.terms();
    for (m, x) in a.terms() {
        for (n, y) in &right {
            let exponents = m
                .exponents()
                .iter()
                .zip(n.exponents())
                .map(|(a, b)| a.checked_add(*b).expect("polynomial exponent overflow"))
                .collect();
            let coefficient = exact(&x, y, true, dec)?;
            accumulate(&mut coefficients, exponents, coefficient, dec)?;
        }
    }
    Ok(RealPoly::from_terms(
        a.nvars(),
        coefficients.into_iter().collect(),
    ))
}

fn sum(a: &RealPoly, b: &RealPoly, dec: &mut Decider) -> Result<RealPoly, Refusal> {
    let mut coefficients = a
        .terms()
        .into_iter()
        .map(|(m, x)| (m.exponents().to_vec(), x))
        .collect();
    for (m, x) in b.terms() {
        accumulate(&mut coefficients, m.exponents().to_vec(), x, dec)?;
    }
    Ok(RealPoly::from_terms(
        a.nvars(),
        coefficients.into_iter().collect(),
    ))
}

fn substitute(
    equation: &RealPoly,
    coordinates: &[RealPoly; 4],
    dec: &mut Decider,
) -> Result<RealPoly, Refusal> {
    let terms = equation.terms();
    let degree = terms.iter().map(|(m, _)| m.degree()).max().unwrap_or(0);
    let mut result = RealPoly::zero(1);
    for (monomial, coefficient) in terms {
        let mut term = RealPoly::constant(1, coefficient);
        for (axis, &power) in monomial.exponents().iter().enumerate() {
            for _ in 0..power {
                term = product(&term, &coordinates[axis], dec)?;
            }
        }
        for _ in 0..degree - monomial.degree() {
            term = product(&term, &coordinates[3], dec)?;
        }
        result = sum(&result, &term, dec)?;
    }
    Ok(result)
}

// None means every span satisfies the implicit cutting equation. No surface
// incidence fact is published here: a cone may also have an excluded nappe.
pub(super) fn hits(
    curve: &BSplineCurve,
    equation: &RealPoly,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    let mut contained = 0;
    let mut spans = 0;
    let mut points = Vec::new();
    for (span, [lo, hi]) in curve.spans() {
        dec.check_deadline()?;
        spans += 1;
        let coordinates = curve.query_span_polynomials(span, dec)?;
        // Positive weights clear the denominator without losing a root.
        let equation = substitute(equation, &coordinates, dec)?;
        let zero = if let Some(rational) = equation.rational() {
            rational.is_zero()
        } else {
            match equation.total_degree(dec)? {
                None => true,
                Some(0) => continue,
                Some(_) => false,
            }
        };
        if zero {
            contained += 1;
            continue;
        }
        // Coefficients in one quadratic tower have complete roots through
        // their rational norm; closed forms keep degrees one and two.
        let roots = if equation.rational().is_some() {
            equation.real_roots(dec)?
        } else {
            equation.real_roots_in_tower(dec)?.ok_or_else(|| {
                unresolved(
                    "higher-degree finite spline/cutter meetings need cut coefficients in one quadratic tower",
                )
            })?
        };
        for parameter in roots {
            if nonnegative(&(&parameter - &Real::from_rational(lo.clone())), dec)?
                && nonnegative(&(&Real::from_rational(hi.clone()) - &parameter), dec)?
            {
                let point = curve.point_at(&parameter, dec)?;
                curve.place_on_rows(&point, &parameter, dec);
                points.push(point);
            }
        }
    }
    if contained == spans {
        Ok(None)
    } else if contained != 0 {
        Err(unresolved(
            "a spline lies on the cutting equation over only some spans; a partial-overlap solver is missing",
        ))
    } else {
        Ok(Some(points))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn low_degree_algebraic_cut_coefficients_keep_exact_finite_roots() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let root = Real::from_i64(2).sqrt();
            let curve = BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                [-&root, Real::zero(), root]
                    .into_iter()
                    .enumerate()
                    .map(|(i, z)| {
                        Point3::new(
                            Rational::from_ratio(i as i64, 2).unwrap().into(),
                            Real::zero(),
                            z,
                        )
                    })
                    .collect(),
                vec![Real::one(); 3],
                &mut dec,
            )
            .unwrap();
            let points = hits(&curve, &RealPoly::var(3, 2), &mut dec)
                .unwrap()
                .unwrap();
            assert_eq!(points.len(), 1);
            assert!(dec.sign(&points[0].z).is_coincident());
            assert!(
                dec.sign(
                    &(&points[0].x - &Real::from_rational(Rational::from_ratio(1, 2).unwrap()))
                )
                .is_coincident()
            );
        });
        assert!(!work.exhausted, "{} units", work.used);
    }

    #[test]
    fn finite_point_queries_include_endpoint_and_even_order_roots() {
        for heights in [[0, 1, 1], [1, -1, 1]] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                let curve = BSplineCurve::new(
                    2,
                    [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                    heights
                        .into_iter()
                        .enumerate()
                        .map(|(i, z)| {
                            Point3::new(
                                Rational::from_ratio(i as i64, 2).unwrap().into(),
                                Real::zero(),
                                Real::from_i64(z),
                            )
                        })
                        .collect(),
                    vec![Real::one(); 3],
                    &mut dec,
                )
                .unwrap();
                let points = hits(&curve, &RealPoly::var(3, 2), &mut dec)
                    .unwrap()
                    .unwrap();
                assert_eq!(points.len(), 1);
                assert!(dec.sign(&points[0].z).is_coincident());
                let expected = if heights[0] == 0 {
                    Real::zero()
                } else {
                    Rational::from_ratio(1, 2).unwrap().into()
                };
                assert!(dec.sign(&(&points[0].x - &expected)).is_coincident());
            });
            assert!(!work.exhausted, "{} units", work.used);
        }
    }

    fn cut(scale: i64, contained: bool) -> (RealPoly, [RealPoly; 4]) {
        let factor = Real::from_rational(Rational::one().mul_pow2(scale));
        let dense = RealPoly::from_terms(
            1,
            (0..=6)
                .map(|power| (vec![power], Real::from_i64(i64::from(power) + 1)))
                .collect(),
        )
        .scale(&factor);
        let coordinates = [
            dense.clone(),
            dense.clone(),
            &(&dense * &dense) + &RealPoly::constant(1, Real::from_i64(i64::from(!contained))),
            RealPoly::constant(1, Real::one()),
        ];
        let x = RealPoly::var(3, 0);
        let z = RealPoly::var(3, 2);
        (&(&x * &x) - &z, coordinates)
    }

    #[test]
    fn zero_cut_expansion_cannot_bypass_a_zero_work_allowance() {
        let (cutter, coordinates) = cut(0, true);
        let (answer, work) = with_operation_budget(0, || {
            substitute(&cutter, &coordinates, &mut Decider::default())
        });
        assert_eq!(answer.unwrap_err().code, "numbers.operation-budget");
        assert!(
            work.exhausted,
            "coefficient expansion escaped its allowance"
        );
    }

    #[test]
    fn dense_cut_expansion_reserves_coefficient_work_and_keeps_exact_answers() {
        for contained in [false, true] {
            let mut costs = Vec::new();
            for scale in [0, 256] {
                let (cutter, coordinates) = cut(scale, contained);
                let (answer, work) = with_operation_budget(20_000_000, || {
                    substitute(&cutter, &coordinates, &mut Decider::default())
                });
                let expected = RealPoly::constant(1, Real::from_i64(-i64::from(!contained)));
                assert_eq!(answer.unwrap().rational(), expected.rational());
                assert!(!work.exhausted);
                assert!(work.used > 1);
                for limit in [1, work.used - 1] {
                    let (answer, stopped) = with_operation_budget(limit, || {
                        substitute(&cutter, &coordinates, &mut Decider::default())
                    });
                    assert_eq!(answer.unwrap_err().code, "numbers.operation-budget");
                    assert!(stopped.exhausted);
                    assert!(stopped.used <= limit);
                }
                println!("contained={contained} scale={scale}: {} units", work.used);
                costs.push(work.used);
            }
            assert!(
                costs[1] > costs[0],
                "large coefficients need more reserved work"
            );
        }
    }
}
