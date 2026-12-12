//! Native spline definitions with the actual written coordinates and parameters.

use super::*;

fn knots(
    source: &[Rational],
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<Vec<Rational>, Refusal> {
    let values = source
        .iter()
        .map(|q| parameter(q, errors, options, dec))
        .collect::<Result<Vec<_>, _>>()?;
    for (old, new) in source.windows(2).zip(values.windows(2)) {
        if old[0] < old[1] && new[0] >= new[1] {
            return Err(bad("rounding-topology", "distinct spline knots collapsed"));
        }
    }
    Ok(values)
}

fn weight(
    value: &Real,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<Real, Refusal> {
    let result = rounded(
        value,
        &mut errors.spline.max_weight_error,
        options,
        false,
        dec,
    )?;
    if result.sign() != Sign::Positive {
        return Err(bad("rounding-topology", "positive spline weight vanished"));
    }
    Ok(result.into())
}

pub(super) fn curve(
    source: &BSplineCurve,
    parameters: &[Rational; 2],
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let source = finite_curve(source, parameters, false, dec)?;
    let knots = knots(source.knots(), errors, options, dec)?;
    let controls = source
        .controls()
        .map(|p| point(p, errors, options, dec).map(|p| point_from(&p)))
        .collect::<Result<Vec<_>, _>>()?;
    let weights = source
        .weights()
        .map(|w| weight(w, errors, options, dec))
        .collect::<Result<Vec<_>, _>>()?;
    BSplineCurve::new(source.degree(), knots, controls, weights, dec)
}

fn finite_curve(
    source: &BSplineCurve,
    parameters: &[Rational; 2],
    uv: bool,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let mut interval = parameters.clone();
    interval.sort();
    if source.domain() == interval.each_ref() {
        return Ok(source.clone());
    }
    let degree = source.degree();
    let mut knots = Vec::new();
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for (span, domain) in source.spans() {
        dec.charge_work(1)?;
        let lo = domain[0].clone().max(interval[0].clone());
        let hi = domain[1].clone().min(interval[1].clone());
        if lo >= hi {
            continue;
        }
        let net = source.span_bezier_controls_on(span, [&lo, &hi], dec)?;
        let first = controls.is_empty();
        knots.extend(std::iter::repeat_n(
            lo,
            if first { degree + 1 } else { degree },
        ));
        for [x, y, z, w] in net.into_iter().skip(usize::from(!first)) {
            dec.charge_work(1)?;
            controls.push(Point3::new(
                &x / &w,
                &y / &w,
                if uv { 0.into() } else { &z / &w },
            ));
            weights.push(w);
        }
    }
    if controls.is_empty() {
        return Err(bad(
            "rounding-topology",
            "finite UV interval has no retained span",
        ));
    }
    knots.extend(std::iter::repeat_n(interval[1].clone(), degree + 1));
    BSplineCurve::new(degree, knots, controls, weights, dec)
}

/// The written u/v curve of an edge use over the edge's written parameters.
///
/// For a full circular rim on a rational carrier, both written end knots
/// must cover the target interval even if rounding would move one inward.
pub(super) fn uv_curve(
    source: &BSplineCurve,
    parameters: &[Rational; 2],
    target_parameters: &[Rational; 2],
    cover: bool,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let source = finite_curve(source, parameters, true, dec)?;
    let mut knots = if parameters == target_parameters {
        knots(source.knots(), errors, options, dec)?
    } else {
        let scale =
            (&target_parameters[1] - &target_parameters[0]) / (&parameters[1] - &parameters[0]);
        if scale.sign() != Sign::Positive {
            return Err(bad(
                "rounding-topology",
                "a fitted pcurve cannot reverse or collapse its native parameter domain",
            ));
        }
        let mut knots = Vec::with_capacity(source.knots().len());
        for knot in source.knots() {
            let mapped = &target_parameters[0] + &(&scale * &(knot - &parameters[0]));
            knots.push(rounded(
                &Real::from(mapped),
                &mut errors.spline.max_parameter_error,
                options,
                false,
                dec,
            )?);
        }
        knots
    };
    if cover {
        for (side, end) in target_parameters.iter().enumerate() {
            let last = knots.len() - 1;
            let old = &knots[if side == 0 { 0 } else { last }];
            if (side == 0 && old <= end) || (side == 1 && old >= end) {
                continue;
            }
            // A step at least one unit of the last written digit, outward.
            let mut step = end.abs();
            for _ in 1..options.significant_digits {
                step = &step / &Rational::from_i64(10);
            }
            let outward = written(&if side == 0 { end - &step } else { end + &step }, options)?;
            let error = (&outward - end).abs();
            errors.spline.max_parameter_error =
                errors.spline.max_parameter_error.clone().max(error);
            let old = old.clone();
            for offset in 0..knots.len() {
                let knot = &mut knots[if side == 0 { offset } else { last - offset }];
                if *knot != old {
                    break;
                }
                *knot = outward.clone();
            }
        }
    }
    let controls = source
        .controls()
        .map(|p| {
            let x = rounded(
                &p.x,
                &mut errors.spline.max_parameter_error,
                options,
                false,
                dec,
            )?;
            let y = rounded(
                &p.y,
                &mut errors.spline.max_parameter_error,
                options,
                false,
                dec,
            )?;
            Ok(Point3::new(x.into(), y.into(), 0.into()))
        })
        .collect::<Result<Vec<_>, Refusal>>()?;
    let weights = source
        .weights()
        .map(|w| weight(w, errors, options, dec))
        .collect::<Result<Vec<_>, _>>()?;
    BSplineCurve::new(source.degree(), knots, controls, weights, dec)
}

pub(super) fn surface(
    source: &BSplineSurface,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<BSplineSurface, Refusal> {
    let knots = source
        .knots()
        .map(|row| knots(row, errors, options, dec))
        .into_iter()
        .collect::<Result<Vec<_>, _>>()?
        .try_into()
        .expect("two knot axes");
    let controls = source
        .controls()
        .iter()
        .map(|p| point(p, errors, options, dec).map(|p| point_from(&p)))
        .collect::<Result<Vec<_>, _>>()?;
    let weights = source
        .weights()
        .iter()
        .map(|w| weight(w, errors, options, dec))
        .collect::<Result<Vec<_>, _>>()?;
    BSplineSurface::new(
        source.degrees(),
        knots,
        source.control_count(),
        controls,
        weights,
        dec,
    )
}

fn rational_homogeneous(source: &BSplineSurface, index: usize) -> Option<[Rational; 4]> {
    let p = source.controls()[index].as_rational()?;
    let w = source.weights()[index].as_rational()?;
    Some([&p.x * &w, &p.y * &w, &p.z * &w, w])
}

/// Encode exact C1 joins in the knot multiplicity before decimal rounding.
/// At a degree-fold knot, inverse knot insertion removes just the redundant
/// pole strip. The homogeneous equality is exact; non-removable joins stay.
fn continuity_basis<'a>(
    source: &'a BSplineSurface,
    dec: &mut Decider,
) -> Result<std::borrow::Cow<'a, BSplineSurface>, Refusal> {
    let mut carrier = std::borrow::Cow::Borrowed(source);
    for axis in 0..2 {
        let degree = carrier.degrees()[axis];
        if degree < 2 {
            continue;
        }
        let counts = carrier.control_count();
        let knots = carrier.knots()[axis];
        let mut dropped = Vec::new();
        let mut begin = degree + 1;
        while begin < counts[axis] {
            dec.charge_work(1)?;
            let mut end = begin + 1;
            while end < knots.len() && knots[end] == knots[begin] {
                end += 1;
            }
            if knots[begin] > knots[degree] && end - begin == degree {
                let strip = begin - 1;
                let alpha = &(&knots[begin] - &knots[strip]) / &(&knots[end] - &knots[strip]);
                let beta = &Rational::one() - &alpha;
                let mut redundant = true;
                for cross in 0..counts[1 - axis] {
                    let indices = [strip - 1, strip, strip + 1].map(|at| {
                        if axis == 0 {
                            at * counts[1] + cross
                        } else {
                            cross * counts[1] + at
                        }
                    });
                    let [Some(a), Some(b), Some(c)] =
                        indices.map(|i| rational_homogeneous(&carrier, i))
                    else {
                        redundant = false;
                        break;
                    };
                    for k in 0..4 {
                        dec.charge_work(1)?;
                        if b[k] != &(&beta * &a[k]) + &(&alpha * &c[k]) {
                            redundant = false;
                            break;
                        }
                    }
                    if !redundant {
                        break;
                    }
                }
                if redundant {
                    dropped.push((end - 1, strip));
                }
            }
            begin = end;
        }
        if dropped.is_empty() {
            continue;
        }
        let output_knots = std::array::from_fn(|other| {
            let row = carrier.knots()[other];
            if other != axis {
                return row.to_vec();
            }
            row.iter()
                .enumerate()
                .filter(|(i, _)| dropped.binary_search_by_key(i, |d| d.0).is_err())
                .map(|(_, q)| q.clone())
                .collect()
        });
        let retained = |index: &usize| {
            let strip = if axis == 0 {
                index / counts[1]
            } else {
                index % counts[1]
            };
            dropped.binary_search_by_key(&strip, |d| d.1).is_err()
        };
        let controls = carrier
            .controls()
            .iter()
            .enumerate()
            .filter(|(i, _)| retained(i))
            .map(|(_, p)| p.clone())
            .collect();
        let weights = carrier
            .weights()
            .iter()
            .enumerate()
            .filter(|(i, _)| retained(i))
            .map(|(_, w)| w.clone())
            .collect();
        let mut output_counts = counts;
        output_counts[axis] -= dropped.len();
        carrier = std::borrow::Cow::Owned(BSplineSurface::new(
            carrier.degrees(),
            output_knots,
            output_counts,
            controls,
            weights,
            dec,
        )?);
    }
    Ok(carrier)
}

/// The rounded source, re-admitted with its original finite-cover method.
/// Keep only the component whose chart domains survive decimal rounding.
pub(super) fn atlas(
    source: &RationalAtlas,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<RationalAtlas, Refusal> {
    let basis = continuity_basis(source.source(), dec)?;
    let carrier = surface(&basis, errors, options, dec)?;
    let mut wanted = Vec::with_capacity(source.charts().len());
    for chart in source.charts() {
        let mut domain = chart.patch().domain().clone();
        for value in domain.iter_mut().flatten() {
            dec.charge_work(1)?;
            *value = written(value, options)?;
        }
        wanted.push(domain);
    }
    let mut candidates = source.repartition(carrier, dec)?;
    for (index, candidate) in candidates.iter().enumerate() {
        dec.charge_work(1)?;
        if candidate
            .charts()
            .iter()
            .map(|chart| chart.patch().domain())
            .eq(wanted.iter())
        {
            return Ok(candidates.swap_remove(index));
        }
    }

    // STEP writes the knots, not the atlas's internal cuts. Repartition bisects
    // the written spans exactly. Rounding a midpoint as if it were a STEP token
    // need not give the midpoint of the rounded knots.
    if let Some(candidate) = candidates.first() {
        let written_knots = candidate.source().knots();
        for (domain, chart) in wanted.iter_mut().zip(source.charts()) {
            for axis in 0..2 {
                let knots = basis.knots()[axis];
                let written = written_knots[axis];
                for (target, cut) in domain[axis].iter_mut().zip(&chart.patch().domain()[axis]) {
                    dec.charge_work(1)?;
                    let hi = knots.partition_point(|k| k < cut);
                    if knots[hi] != *cut {
                        let lo = hi - 1;
                        let share = (cut - &knots[lo]) / (&knots[hi] - &knots[lo]);
                        *target = &written[lo] + &((&written[hi] - &written[lo]) * share);
                    }
                }
            }
        }
        use catallax_shapes::SplineBoundary::{UMax, UMin, VMax, VMin};
        for (index, candidate) in candidates.iter().enumerate() {
            if candidate.charts().len() != wanted.len() {
                continue;
            }
            let mut same = true;
            for ((old, new), domain) in source.charts().iter().zip(candidate.charts()).zip(&wanted)
            {
                dec.charge_work(1)?;
                if new.patch().domain() != domain
                    || [UMin, UMax, VMin, VMax]
                        .into_iter()
                        .any(|side| old.neighbor(side) != new.neighbor(side))
                {
                    same = false;
                    break;
                }
            }
            if same {
                return Ok(candidates.swap_remove(index));
            }
        }
    }
    Err(bad(
        "rounding-topology",
        "the written atlas source no longer has the original charts",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn decimal_export_keeps_an_exact_c1_join_as_one_face() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let controls = (0..2)
                .flat_map(|x| {
                    (0..5).map(move |j| {
                        Point3::new(
                            x.into(),
                            Rational::from_ratio(j as i64, 3).unwrap().into(),
                            Rational::from_ratio([0, 1, 0, -1, 0][j], 3).unwrap().into(),
                        )
                    })
                })
                .collect();
            let source = BSplineSurface::new(
                [1, 2],
                [
                    [0, 0, 1, 1].map(Rational::from_i64).to_vec(),
                    [0, 0, 0, 1, 1, 2, 2, 2].map(Rational::from_i64).to_vec(),
                ],
                [2, 5],
                controls,
                vec![Real::one(); 10],
                &mut dec,
            )
            .unwrap();
            let [source]: [_; 1] = RationalAtlas::partition(source, [false; 2], &mut dec)
                .unwrap()
                .try_into()
                .unwrap();
            let written = atlas(
                &source,
                &mut Errors::default(),
                &NumericalStepOptions::default(),
                &mut dec,
            )
            .unwrap();
            let tolerance = Rational::from_ratio(1, 10_000_000).unwrap();
            for u in [Rational::zero(), Rational::one()] {
                for i in 0..=8 {
                    let v = Rational::from_ratio(i, 4).unwrap();
                    let a = source
                        .source()
                        .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                        .unwrap();
                    let b = written
                        .source()
                        .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                        .unwrap();
                    for k in 0..3 {
                        let error = &a[k] - &b[k];
                        assert!(error.lo().abs() <= tolerance);
                        assert!(error.hi().abs() <= tolerance);
                    }
                }
            }
        });
        assert!(!work.exhausted, "{work:?}");
    }

    #[test]
    fn a_polynomial_atlas_exports_without_changing_exact_decimal_geometry() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let carrier = BSplineSurface::new(
                [1, 1],
                std::array::from_fn(|_| [0, 0, 1, 1].map(Rational::from_i64).to_vec()),
                [2, 2],
                [
                    Point3::new(10.into(), 0.into(), 0.into()),
                    Point3::new(10.into(), 20.into(), 0.into()),
                    Point3::new(
                        Rational::from_ratio(21, 2).unwrap().into(),
                        0.into(),
                        0.into(),
                    ),
                    Point3::new(
                        Rational::from_ratio(21, 2).unwrap().into(),
                        20.into(),
                        0.into(),
                    ),
                ]
                .to_vec(),
                [1, 1, 2, 2].map(Real::from).to_vec(),
                &mut dec,
            )
            .unwrap();
            let [source]: [_; 1] =
                RationalAtlas::partition_with_polynomial_bounds(carrier, [false; 2], &mut dec)
                    .unwrap()
                    .try_into()
                    .unwrap();
            let mut errors = Errors::default();
            let written = atlas(
                &source,
                &mut errors,
                &NumericalStepOptions::default(),
                &mut dec,
            )
            .unwrap();
            assert_eq!(errors.scalar, Rational::zero());
            assert_eq!(errors.spline.max_parameter_error, Rational::zero());
            assert_eq!(errors.spline.max_weight_error, Rational::zero());
            for i in 0..=4 {
                let u = Rational::from_ratio(i, 4).unwrap();
                for j in 0..=4 {
                    let v = Rational::from_ratio(j, 4).unwrap();
                    let point = written
                        .source()
                        .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                        .unwrap();
                    let expected = [
                        &Rational::from_i64(10) + &(&u / &(&Rational::one() + &u)),
                        &Rational::from_i64(20) * &v,
                        Rational::zero(),
                    ];
                    for axis in 0..3 {
                        assert!(point[axis].lo() <= expected[axis]);
                        assert!(expected[axis] <= point[axis].hi());
                    }
                }
            }
        });
        assert!(!work.exhausted, "{work:?}");
    }

    #[test]
    fn a_finite_uv_basis_keeps_native_parameters_across_partial_spans() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let source = BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 2, 2, 2].map(Rational::from_i64).to_vec(),
                [[0, 0], [1, 1], [2, -1], [3, 2], [4, 0]]
                    .map(|[x, y]| Point3::new(x.into(), y.into(), Real::from(2).sqrt()))
                    .to_vec(),
                [1, 2, 3, 2, 1].map(Real::from).to_vec(),
                &mut dec,
            )
            .unwrap();
            let interval = [
                Rational::from_ratio(1, 4).unwrap(),
                Rational::from_ratio(7, 4).unwrap(),
            ];
            for reversed in [false, true] {
                let mut authored = interval.clone();
                if reversed {
                    authored.reverse();
                }
                let finite = finite_curve(&source, &authored, true, &mut dec).unwrap();
                assert_eq!(finite.domain(), interval.each_ref());
                assert_eq!(finite.degree(), source.degree());
                assert_eq!(
                    finite
                        .knots()
                        .iter()
                        .filter(|t| **t == Rational::one())
                        .count(),
                    2
                );
                for i in 0..=8 {
                    let share = Rational::from_ratio(i, 8).unwrap();
                    let t = Real::from(&interval[0] + &(&share * &(&interval[1] - &interval[0])));
                    let a = source.point_at(&t, &mut dec).unwrap();
                    let b = finite.point_at(&t, &mut dec).unwrap();
                    assert_eq!(a.x.as_rational(), b.x.as_rational());
                    assert_eq!(a.y.as_rational(), b.y.as_rational());
                    assert_eq!(b.z.as_rational(), Some(Rational::zero()));
                }
                assert!(finite.point_at(&Real::zero(), &mut dec).is_err());
                assert!(finite.point_at(&Real::from(2), &mut dec).is_err());
            }
        });
        assert!(!work.exhausted, "{work:?}");
    }
}
