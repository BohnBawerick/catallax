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
            return Err(unrepresentable(
                "rounding-topology",
                "distinct spline knots collapsed",
            ));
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
        return Err(unrepresentable(
            "rounding-topology",
            "positive spline weight vanished",
        ));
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
    BSplineCurve::new(source.degree(), knots, controls, weights, dec).map_err(written_spline_data)
}

// The source supplied degree, dimensions and positive weights. Only the
// decimal knots/weights can now invalidate the same constructor's data.
fn written_spline_data(error: Refusal) -> Refusal {
    if matches!(error.code, "shapes.bspline-data" | "shapes.bspline-weight") {
        error.at_representation_limit()
    } else {
        error
    }
}

fn finite_curve<'a>(
    source: &'a BSplineCurve,
    parameters: &[Rational; 2],
    uv: bool,
    dec: &mut Decider,
) -> Result<std::borrow::Cow<'a, BSplineCurve>, Refusal> {
    let mut interval = parameters.each_ref();
    interval.sort();
    if source.domain() == interval {
        return Ok(std::borrow::Cow::Borrowed(source));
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
    BSplineCurve::new(degree, knots, controls, weights, dec).map(std::borrow::Cow::Owned)
}

fn closed_seam(surface: &BSplineSurface, axis: usize, dec: &mut Decider) -> Result<bool, Refusal> {
    let [nu, nv] = surface.control_count();
    let (count, step, across) = if axis == 0 {
        (nv, 1, (nu - 1) * nv)
    } else {
        (nu, nv, nv - 1)
    };
    let controls = surface.controls();
    let weights = surface.weights();
    let exact_weights =
        |a: usize, b: usize| weights[a].rational_ref().zip(weights[b].rational_ref());
    let Some((first, last)) = exact_weights(0, across) else {
        return Ok(false);
    };
    for i in (0..count).map(|i| i * step) {
        dec.charge_work(1)?;
        let Some((low, high)) = controls[i]
            .rational_components()
            .zip(controls[i + across].rational_components())
        else {
            return Ok(false);
        };
        let Some((a, b)) = exact_weights(i, i + across) else {
            return Ok(false);
        };
        if low != high || a * last != b * first {
            return Ok(false);
        }
    }
    Ok(true)
}

const WINDING_WORK: u64 = 100_000;

pub(super) struct SourceWinding<'a> {
    finite: std::borrow::Cow<'a, BSplineCurve>,
    written_work: u64,
}

/// Use the admitted face and its own finite coedge, never the rounded chart.
/// Keep the clipped curve and the unspent share of this rim's proof allowance.
pub(super) fn source_winding<'a>(
    curve: &'a BSplineCurve,
    parameters: &[Rational; 2],
    surface: &BSplineSurface,
    dec: &mut Decider,
) -> Result<Option<SourceWinding<'a>>, Refusal> {
    let finite = finite_curve(curve, parameters, true, dec)?;
    let before = catallax_numbers::current_operation_work().used;
    let proved = catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(WINDING_WORK);
        if native::full_turn_selectors(finite.knots()) != finite.domain() {
            return Ok(Ok(false));
        }
        // Keep an inherited exhaustion charged; only the local cap is refundable.
        Ok(
            catallax_shapes::spline_tools::curve_full_turn_axis(&finite, surface.domain(), dec)
                .and_then(|axis| match axis {
                    Some(axis) => closed_seam(surface, axis, dec),
                    None => Ok(false),
                }),
        )
    })??;
    Ok(proved.then(|| SourceWinding {
        finite,
        written_work: WINDING_WORK - (catallax_numbers::current_operation_work().used - before),
    }))
}

fn winding_on(
    controls: &[Point3],
    surface: &BSplineSurface,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    match catallax_shapes::spline_tools::full_turn_axis(controls, surface.domain(), dec)? {
        Some(axis) => closed_seam(surface, axis, dec),
        None => Ok(false),
    }
}

fn prove_winding(
    controls: &[Point3],
    knots: &[Rational],
    degree: usize,
    chart: (&BSplineSurface, &SourceWinding<'_>),
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    #[cfg(feature = "test-winding-work")]
    crate::numerical::winding_work_test::at_proof(dec)?;
    catallax_numbers::capped_attempt(|| {
        catallax_numbers::cap_attempt(chart.1.written_work);
        let proof = (|| {
            // The control proof covers exactly the clamped active span. Check the
            // decimal values of the selectors used by native_pcurve against it.
            let [lo, hi] = native::full_turn_selectors(knots);
            if written(lo, options)? == knots[degree]
                && written(hi, options)? == knots[controls.len()]
                && winding_on(controls, chart.0, dec)?
            {
                return Ok(());
            }
            Err(unproved_winding().at_representation_limit())
        })();
        // A genuine proof refusal is refundable. Leave exhaustion to the
        // owner of the tighter allowance: capped_attempt handles its local
        // cap; an inherited writer or caller must see its own exhausted flag.
        match proof {
            Err(error) if !catallax_numbers::current_operation_work().exhausted => Err(error),
            result => Ok(result),
        }
    })?
}

/// The written u/v curve of an edge use over the edge's written parameters.
///
/// For a full circular rim on a rational carrier, both written end knots
/// must cover the target interval even if rounding would move one inward.
pub(super) fn uv_curve(
    source: &BSplineCurve,
    parameters: &[Rational; 2],
    target_parameters: &[Rational; 2],
    winding_surface: Option<(&BSplineSurface, &SourceWinding<'_>)>,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let clipped;
    let source = if let Some((_, proof)) = winding_surface {
        proof.finite.as_ref()
    } else {
        clipped = finite_curve(source, parameters, true, dec)?;
        clipped.as_ref()
    };
    let mut knots = if parameters == target_parameters {
        knots(source.knots(), errors, options, dec)?
    } else {
        let scale =
            (&target_parameters[1] - &target_parameters[0]) / (&parameters[1] - &parameters[0]);
        if scale.sign() != Sign::Positive {
            return Err(unrepresentable(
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
    if let Some(surface) = winding_surface {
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
        prove_winding(&controls, &knots, source.degree(), surface, options, dec)?;
    }
    BSplineCurve::new(source.degree(), knots, controls, weights, dec).map_err(written_spline_data)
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
    .map_err(written_spline_data)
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
    has_winding_rim: impl FnOnce(&mut Decider) -> Result<bool, Refusal>,
    mode: WriteMode,
    errors: &mut Errors,
    options: &NumericalStepOptions,
    dec: &mut Decider,
) -> Result<RationalAtlas, Refusal> {
    let basis = continuity_basis(source.source(), dec)?;
    let carrier = surface(&basis, errors, options, dec)?;
    let mut wanted = Vec::with_capacity(source.charts().len());
    // The charts of a row or a column share their limits.
    let mut limits = std::collections::BTreeMap::new();
    for chart in source.charts() {
        let mut domain = chart.patch().domain().clone();
        for value in domain.iter_mut().flatten() {
            let written = match limits.entry(value.clone()) {
                std::collections::btree_map::Entry::Occupied(known) => known.into_mut(),
                std::collections::btree_map::Entry::Vacant(new) => {
                    dec.charge_work(1)?;
                    new.insert(written(value, options)?)
                }
            };
            *value = written.clone();
        }
        wanted.push(domain);
    }
    let source_layout = |dec: &mut Decider| -> Result<bool, Refusal> {
        let candidates = source.repartition(basis.as_ref().clone(), dec)?;
        Ok(candidates.iter().any(|c| {
            c.charts()
                .iter()
                .map(|v| v.patch().domain())
                .eq(source.charts().iter().map(|v| v.patch().domain()))
        }))
    };
    let mut candidates = mode.checked_form(
        source.repartition(carrier, dec),
        |e| {
            matches!(
                e.code,
                "shapes.rational-atlas-unproven"
                    | "shapes.rational-atlas-open"
                    | "shapes.rational-atlas-folded"
                    | "shapes.rational-patch-unproven"
                    | "shapes.graph-unproven"
            )
        },
        || source_layout(dec),
    )?;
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
    if let Some(candidate) = candidates.first()
        && has_winding_rim(dec)?
    {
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
    mode.checked_form(
        Err(bad(
            "rounding-topology",
            "the written atlas source no longer has the original charts",
        )),
        |_| true,
        || source_layout(dec),
    )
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
                |_| Ok(false),
                WriteMode::Standalone,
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
                |_| Ok(false),
                WriteMode::Standalone,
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
