//! Complete finite spline-line meetings and exact support nonidentity.

use crate::spline_arithmetic::{arithmetic, cut, difference, quotient, value};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{BSplineCurve, Curve, CurveId, GeomStore, Line, Point3};

mod numerical;
pub use numerical::{
    NumericalSplineLineMeetings, NumericalSplineLinePoint, numerical_spline_line_points,
};

fn missing(detail: &str) -> Refusal {
    Refusal::new("intersect.spline-line", detail)
}

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    crate::spline_arithmetic::sign(value, dec, "intersect.spline-line")
}

fn pair(geom: &GeomStore, a: CurveId, b: CurveId) -> Option<(&BSplineCurve, &Line)> {
    match (geom.curve(a), geom.curve(b)) {
        (Curve::BSpline(curve), Curve::Line(line)) | (Curve::Line(line), Curve::BSpline(curve)) => {
            Some((curve, line))
        }
        _ => None,
    }
}

/// Whether a projection onto two coordinate axes puts every control of one
/// span strictly on one side of the line. Positive weights keep the span in
/// the hull of its controls, so the line then misses it. Hardware intervals
/// rounded outward only; no work is charged and no meeting is claimed.
fn span_misses_line(
    curve: &BSplineCurve,
    span: usize,
    line: &Line,
    dec: &Decider,
) -> Result<bool, Refusal> {
    let controls = curve.span_bezier_controls(span, dec)?;
    let mut points = Vec::with_capacity(controls.len());
    for [x, y, z, w] in &controls {
        let w = w.approx();
        if w.lo() <= 0.0 || !w.lo().is_finite() || !w.hi().is_finite() {
            return Ok(false);
        }
        let mut point = [catallax_numbers::Interval::entire(); 3];
        for (axis, value) in [x, y, z].into_iter().enumerate() {
            let value = value.approx();
            let quotients = [
                value.lo() / w.lo(),
                value.lo() / w.hi(),
                value.hi() / w.lo(),
                value.hi() / w.hi(),
            ];
            let lo = quotients.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = quotients.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let Some(bound) = catallax_numbers::Interval::new(lo.next_down(), hi.next_up()) else {
                return Ok(false);
            };
            point[axis] = bound;
        }
        points.push(point);
    }
    let origin = [&line.origin.x, &line.origin.y, &line.origin.z].map(|v| v.approx());
    let direction = [&line.dir.x, &line.dir.y, &line.dir.z].map(|v| v.approx());
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        // The projected line's normal, (-d_j, d_i), and each control's offset.
        let mut above = true;
        let mut below = true;
        for point in &points {
            let offset =
                (point[j] - origin[j]) * direction[i] - (point[i] - origin[i]) * direction[j];
            above &= offset.lo() > 0.0;
            below &= offset.hi() < 0.0;
        }
        if above || below {
            return Ok(true);
        }
    }
    Ok(false)
}

fn line_axis(line: &Line, dec: &mut Decider) -> Result<usize, Refusal> {
    dec.charge_work(1)?;
    let origin = [&line.origin.x, &line.origin.y, &line.origin.z];
    let direction = [&line.dir.x, &line.dir.y, &line.dir.z];
    for value in origin.into_iter().chain(direction) {
        dec.enclose(value, &Rational::one())?;
    }
    for (axis, value) in direction.into_iter().enumerate() {
        if sign(value, dec)? != Sign::Zero {
            return Ok(axis);
        }
    }
    Err(missing("a line direction must be nonzero"))
}

// For nonzero d[k], the two equations
// d[k](X[j] - O[j]W) - d[j](X[k] - O[k]W) = 0 characterize the line.
fn constraints(line: &Line, dec: &mut Decider) -> Result<[[Real; 4]; 2], Refusal> {
    let axis = line_axis(line, dec)?;
    constraints_on_axis(line, axis, dec)
}

fn constraints_on_axis(
    line: &Line,
    axis: usize,
    dec: &mut Decider,
) -> Result<[[Real; 4]; 2], Refusal> {
    let origin = [&line.origin.x, &line.origin.y, &line.origin.z];
    let direction = [&line.dir.x, &line.dir.y, &line.dir.z];
    let mut result = Vec::new();
    for other in (0..3).filter(|&other| other != axis) {
        let mut coefficients = std::array::from_fn(|_| Real::zero());
        coefficients[other] = direction[axis].clone();
        coefficients[axis] = -direction[other];
        let first = arithmetic(direction[other], origin[axis], true, dec)?;
        let second = arithmetic(direction[axis], origin[other], true, dec)?;
        coefficients[3] = difference(&first, &second, dec)?;
        result.push(coefficients);
    }
    Ok(result.try_into().expect("two transverse line constraints"))
}

pub(super) fn different(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Some((_, line)) = pair(geom, a, b) else {
        return Ok(false);
    };
    line_axis(line, dec)?;
    // The closed finite knot domain and positive weights bound the spline.
    // A valid nonzero line is unbounded, even on the same straight support.
    Ok(true)
}

fn same_position(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    for (a, b) in [(&a.x, &b.x), (&a.y, &b.y), (&a.z, &b.z)] {
        if sign(&difference(a, b, dec)?, dec)? != Sign::Zero {
            return Ok(false);
        }
    }
    Ok(true)
}

/// Whether one of the line's two planes has every homogeneous Bezier control
/// of the span strictly on one side. Positive weights keep each span point in
/// the hull of those controls, so the span then misses the plane and the line.
fn span_clears(
    curve: &BSplineCurve,
    span: usize,
    constraints: &[[Real; 4]; 2],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let controls = curve.span_bezier_controls(span, dec)?;
    for plane in constraints {
        let mut side = None;
        let mut strict = true;
        for control in &controls {
            let mut value = Real::zero();
            for (coefficient, coordinate) in plane.iter().zip(control) {
                value = &value + &(coefficient * coordinate);
            }
            let next = sign(&value, dec)?;
            if next == Sign::Zero || side.is_some_and(|previous| previous != next) {
                strict = false;
                break;
            }
            side = Some(next);
        }
        if strict {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Complete isolated meetings of a finite native B-spline and an exact line,
/// in either input order. Other curve pairs return None. An overlap interval
/// refuses; it is never replaced by a finite selection of points.
/// No incidence facts are published by this query.
pub fn native_spline_line_points(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    let Some((curve, line)) = pair(geom, a, b) else {
        return Ok(None);
    };
    let constraints = constraints(line, dec)?;
    // Each distinct meeting, the span and parameter that found it, and
    // whether no other parameter gave the same position.
    let mut found: Vec<(Point3, usize, Real, bool)> = Vec::new();
    for (span, [lo, hi]) in curve.spans() {
        if span_misses_line(curve, span, line, dec)? {
            continue;
        }
        let coordinates = curve.query_span_polynomials(span, dec)?;
        let equations = [
            cut(&coordinates, &constraints[0], dec)?,
            cut(&coordinates, &constraints[1], dec)?,
        ];
        let mut selected = None;
        let mut unsupported = None;
        let mut identically_zero = [false; 2];
        for (index, equation) in equations.iter().enumerate() {
            let Some(degree) = equation.total_degree(dec)? else {
                identically_zero[index] = true;
                continue;
            };
            if degree > 2 && equation.rational().is_none() {
                if unsupported.is_none_or(|(_, old_degree)| degree < old_degree) {
                    unsupported = Some((index, degree));
                }
                continue;
            }
            if selected.is_none_or(|(_, old_degree)| degree < old_degree) {
                selected = Some((index, degree));
            }
        }
        let solved = selected.or(unsupported).map(|(index, _)| index);
        let parameters = match (selected, unsupported) {
            (Some((selected, _)), _) => equations[selected].real_roots(dec)?,
            // A span whose Bezier controls clear one of the line's planes
            // meets it nowhere, whatever the equation's degree.
            (None, Some(_)) if span_clears(curve, span, &constraints, dec)? => continue,
            // A higher-degree algebraic equation has a complete root list
            // only through the rational norm of one quadratic tower.
            (None, Some((index, _))) => {
                equations[index].real_roots_in_tower(dec)?.ok_or_else(|| {
                    missing(
                        "higher-degree algebraic spline-line meetings need a complete root solver",
                    )
                })?
            }
            (None, None) => {
                return Err(Refusal::new(
                    "intersect.spline-line-overlap",
                    format!(
                        "knot span {span} [{lo}, {hi}] lies on the line; finite overlap endpoints and ownership need a proof"
                    ),
                ));
            }
        };
        for parameter in parameters {
            if sign(
                &difference(&parameter, &Real::from_rational(lo.clone()), dec)?,
                dec,
            )? == Sign::Negative
                || sign(
                    &difference(&Real::from_rational(hi.clone()), &parameter, dec)?,
                    dec,
                )? == Sign::Negative
            {
                continue;
            }
            // The solved equation vanishes at its own exact roots, and an
            // identically zero one everywhere; only the others need a test.
            let mut on_line = true;
            for (index, equation) in equations.iter().enumerate() {
                if Some(index) == solved || identically_zero[index] {
                    continue;
                }
                on_line &= sign(&value(equation, &parameter, false, dec)?, dec)? == Sign::Zero;
            }
            if !on_line {
                continue;
            }
            let mut position = Vec::new();
            for coordinate in &coordinates {
                position.push(value(coordinate, &parameter, false, dec)?);
            }
            // Admitted splines are continuous at internal knots. Positive
            // weights prove W nonzero on every retained closed span.
            let point = Point3::new(
                quotient(&position[0], &position[3], dec)?,
                quotient(&position[1], &position[3], dec)?,
                quotient(&position[2], &position[3], dec)?,
            );
            let mut duplicate = false;
            for (previous, _, earlier, unique) in &mut found {
                if same_position(&point, previous, dec)? {
                    // The same position from an equal parameter is a knot
                    // shared by two spans; any other is a second preimage.
                    let equal = matches!(
                        (earlier.rational_ref(), parameter.rational_ref()),
                        (Some(a), Some(b)) if a == b
                    ) || earlier.same_node(&parameter);
                    *unique &= equal;
                    duplicate = true;
                    break;
                }
            }
            if !duplicate {
                found.push((point, span, parameter, true));
            }
        }
    }
    // Every parameter where the curve passes through a meeting meets the
    // line there too, so the complete root lists hold all of them. A meeting
    // found once has one preimage, which later inverses need not solve for.
    for (point, span, parameter, unique) in &found {
        if *unique {
            curve.keep_unique_parameter(point, *span, parameter, dec);
        }
    }
    Ok(Some(found.into_iter().map(|(point, ..)| point).collect()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Outcome, Rational, with_operation_budget};

    fn point(x: i64, y: i64, z: i64) -> Point3 {
        Point3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
    }

    fn roof(weight: i64, dec: &mut Decider) -> (GeomStore, CurveId) {
        let mut geom = GeomStore::new();
        let curve = BSplineCurve::new(
            2,
            [0, 0, 0, 1, 1, 2, 2, 2].map(Rational::from_i64).to_vec(),
            vec![
                point(0, 0, 0),
                point(1, 2, 0),
                point(2, 2, 0),
                point(3, 2, 0),
                point(4, 0, 0),
            ],
            vec![
                Real::one(),
                Real::from_i64(weight),
                Real::one(),
                Real::from_i64(weight),
                Real::one(),
            ],
            dec,
        )
        .unwrap();
        let curve = geom.add_curve(Curve::BSpline(curve));
        (geom, curve)
    }

    fn line(geom: &mut GeomStore, y: i64, z: i64) -> CurveId {
        geom.add_curve(Curve::Line(Line {
            origin: point(0, y, z),
            dir: catallax_shapes::Vector3::new(Real::one(), Real::zero(), Real::zero()),
        }))
    }

    #[test]
    fn algebraic_line_coefficients_keep_exact_finite_meetings_and_separation() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let mut geom = GeomStore::new();
            let half = Real::from_rational(Rational::from_ratio(1, 2).unwrap());
            let root = half.sqrt();
            let curve = BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                vec![
                    point(0, 0, 0),
                    Point3::new(half.clone(), Real::zero(), Real::zero()),
                    point(1, 1, 0),
                ],
                vec![Real::one(); 3],
                &mut dec,
            )
            .unwrap();
            let curve = geom.add_curve(Curve::BSpline(curve));
            for (x, expected) in [(root.clone(), 1), (&root * &Real::from_i64(3), 0)] {
                let line = geom.add_curve(Curve::Line(Line {
                    origin: Point3::new(x, half.clone(), Real::zero()),
                    dir: catallax_shapes::Vector3::new(
                        Real::from_i64(2).sqrt(),
                        Real::zero(),
                        Real::one(),
                    ),
                }));
                for (a, b) in [(curve, line), (line, curve)] {
                    assert!(matches!(
                        crate::same_curve(&geom, a, b, &mut dec),
                        Outcome::Proven(_)
                    ));
                    let points = native_spline_line_points(&geom, a, b, &mut dec)
                        .unwrap()
                        .unwrap();
                    assert_eq!(points.len(), expected);
                    for p in points {
                        assert_eq!(sign(&(&p.x - &root), &mut dec).unwrap(), Sign::Zero);
                        assert_eq!(sign(&(&p.y - &half), &mut dec).unwrap(), Sign::Zero);
                        assert_eq!(sign(&p.z, &mut dec).unwrap(), Sign::Zero);
                    }
                }
            }
        });
        assert!(!work.exhausted, "{} units", work.used);
    }

    #[test]
    fn a_straight_native_spline_is_not_its_unbounded_line() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let mut geom = GeomStore::new();
            // Neither a Bezier-extrusion section nor a registered patch row.
            let spline = BSplineCurve::new(
                1,
                [-2, -2, 1, 3, 3].map(Rational::from_i64).to_vec(),
                vec![point(0, 0, 0), point(1, 0, 0), point(4, 0, 0)],
                [1, 2, 3].map(Real::from_i64).to_vec(),
                &mut dec,
            )
            .unwrap();
            let spline = geom.add_curve(Curve::BSpline(spline));
            let line = line(&mut geom, 0, 0);
            for (a, b) in [(spline, line), (line, spline)] {
                assert!(matches!(
                    crate::same_curve(&geom, a, b, &mut dec),
                    Outcome::Proven(_)
                ));
                assert_eq!(
                    native_spline_line_points(&geom, a, b, &mut dec)
                        .unwrap_err()
                        .code,
                    "intersect.spline-line-overlap"
                );
            }
        });
        assert!(!work.exhausted, "{} units", work.used);
    }

    #[test]
    fn equal_endpoints_do_not_make_a_quadratic_spline_the_floor_line() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let (mut geom, curve) = roof(1, &mut dec);
            let line = line(&mut geom, 0, 0);
            for (a, b) in [(curve, line), (line, curve)] {
                assert!(matches!(
                    crate::same_curve(&geom, a, b, &mut dec),
                    Outcome::Proven(_)
                ));
                let points = native_spline_line_points(&geom, a, b, &mut dec)
                    .unwrap()
                    .unwrap();
                assert_eq!(points.len(), 2);
                for point in points {
                    assert_eq!(sign(&point.y, &mut dec).unwrap(), Sign::Zero);
                    assert!(
                        sign(&point.x, &mut dec).unwrap() == Sign::Zero
                            || sign(&(&point.x - &Real::from_i64(4)), &mut dec).unwrap()
                                == Sign::Zero
                    );
                }
            }
        });
        assert!(!work.exhausted, "{} units", work.used);
    }

    #[test]
    fn complete_meetings_cover_roots_knots_tangency_and_the_other_line_constraint() {
        for weight in [1, 2] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                let (mut geom, curve) = roof(weight, &mut dec);
                for (height, z, count) in [(1, 0, 2), (2, 0, 1), (1, 1, 0)] {
                    let line = line(&mut geom, height, z);
                    for (a, b) in [(curve, line), (line, curve)] {
                        let points = native_spline_line_points(&geom, a, b, &mut dec)
                            .unwrap()
                            .unwrap();
                        assert_eq!(points.len(), count);
                        for point in points {
                            assert_eq!(
                                sign(&(&point.y - &Real::from_i64(height)), &mut dec).unwrap(),
                                Sign::Zero
                            );
                            assert_eq!(
                                sign(&(&point.z - &Real::from_i64(z)), &mut dec).unwrap(),
                                Sign::Zero
                            );
                            if weight == 1 && height == 1 {
                                assert_eq!(
                                    sign(
                                        &((&point.x - &Real::from_i64(2)).square()
                                            - Real::from_i64(2)),
                                        &mut dec
                                    )
                                    .unwrap(),
                                    Sign::Zero
                                );
                            }
                        }
                    }
                }
            });
            assert!(!work.exhausted, "{} units", work.used);
        }
    }

    #[test]
    fn line_constraints_cover_each_pivot_axis_and_skew_directions() {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let half = Real::from_rational(Rational::from_ratio(1, 2).unwrap());
            let quarter = Real::from_rational(Rational::from_ratio(1, 4).unwrap());
            let spline = BSplineCurve::new(
                2,
                [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
                vec![
                    point(0, 0, 0),
                    Point3::new(half.clone(), Real::zero(), Real::zero()),
                    point(1, 1, 0),
                ],
                vec![Real::one(); 3],
                &mut dec,
            )
            .unwrap();
            let mut geom = GeomStore::new();
            let curve = geom.add_curve(Curve::BSpline(spline));
            for [x, y, z] in [[0, 2, 0], [0, 0, -3], [1, 2, 3]] {
                let line = geom.add_curve(Curve::Line(Line {
                    origin: Point3::new(half.clone(), quarter.clone(), Real::zero()),
                    dir: catallax_shapes::Vector3::new(
                        Real::from_i64(x),
                        Real::from_i64(y),
                        Real::from_i64(z),
                    ),
                }));
                let points = native_spline_line_points(&geom, curve, line, &mut dec)
                    .unwrap()
                    .unwrap();
                assert_eq!(points.len(), 1);
                let point = &points[0];
                assert_eq!(sign(&(&point.x - &half), &mut dec).unwrap(), Sign::Zero);
                assert_eq!(sign(&(&point.y - &quarter), &mut dec).unwrap(), Sign::Zero);
                assert_eq!(sign(&point.z, &mut dec).unwrap(), Sign::Zero);
            }
        });
        assert!(!work.exhausted, "{} units", work.used);
    }

    #[test]
    fn overlap_remains_unproved_and_zero_budget_cannot_skip_its_arithmetic() {
        let mut dec = Decider::default();
        for controls in [
            vec![point(0, 0, 0), point(1, 0, 0)],
            vec![point(0, 0, 0), point(1, 0, 0), point(2, 1, 0)],
        ] {
            let knots = if controls.len() == 2 {
                vec![0, 0, 1, 1]
            } else {
                vec![0, 0, 1, 2, 2]
            };
            let weights = vec![Real::one(); controls.len()];
            let curve = BSplineCurve::new(
                1,
                knots.into_iter().map(Rational::from_i64).collect(),
                controls,
                weights,
                &mut dec,
            )
            .unwrap();
            let mut geom = GeomStore::new();
            let curve = geom.add_curve(Curve::BSpline(curve));
            let line = line(&mut geom, 0, 0);
            let (result, work) =
                with_operation_budget(0, || different(&geom, curve, line, &mut dec));
            assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
            assert!(work.exhausted);
            let (result, work) = with_operation_budget(0, || {
                native_spline_line_points(&geom, curve, line, &mut dec)
            });
            assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
            assert!(work.exhausted);
            assert_eq!(
                native_spline_line_points(&geom, curve, line, &mut dec)
                    .unwrap_err()
                    .code,
                "intersect.spline-line-overlap"
            );
        }
    }
}
