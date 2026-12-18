//! Interior witnesses along exact finite rational-chart paths.

use super::*;
use catallax_shapes::{BSplineCurve, RationalPatch, SplineBoundary, SplineSupport};

fn compose(polynomial: &RealPoly, parameters: &[P; 2], dec: &Decider) -> Result<P, Refusal> {
    let mut value = P::constant(Real::zero());
    for (monomial, coefficient) in polynomial.terms() {
        dec.check_deadline()?;
        let mut term = P::constant(coefficient);
        for (parameter, &power) in parameters.iter().zip(monomial.exponents()) {
            term = term.mul(&parameter.pow(power));
        }
        value = value.add(&term);
    }
    Ok(value)
}

fn inside(
    at: &[Real; 2],
    domain: &[[Rational; 2]; 2],
    strict: [bool; 4],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for (axis, (value, [lo, hi])) in at.iter().zip(domain).enumerate() {
        for (boundary, margin) in [
            value - &Real::from(lo.clone()),
            &Real::from(hi.clone()) - value,
        ]
        .into_iter()
        .enumerate()
        {
            let side = coefficient_sign(&margin, dec)?;
            if side == Sign::Negative || (strict[2 * axis + boundary] && side == Sign::Zero) {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

fn leaves_left(path: &Path, left: &Vector3, dec: &mut Decider) -> Result<bool, Refusal> {
    let w = path.denominator.coefficient(0);
    let dw = path.denominator.coefficient(1);
    let [x, y, z] = path
        .numerators
        .each_ref()
        .map(|coordinate| &coordinate.coefficient(1) * &w - &coordinate.coefficient(0) * &dw);
    Ok(coefficient_sign(&left.dot(&Vector3::new(x, y, z)), dec)? == Sign::Positive)
}

/// Positive spline weights put the complete curve in its control hull.
/// Separation from one hull coordinate interval excludes the whole curve,
/// including an allowed contact at the path's initial point.
fn clears_native(
    path: &Path,
    q: &Point3,
    curve: &BSplineCurve,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for axis in 0..3 {
        let mut controls = curve.controls();
        let first = controls.next().expect("a native spline has controls");
        let mut lo = point(first)[axis].clone();
        let mut hi = lo.clone();
        for control in controls {
            let value = point(control)[axis];
            if coefficient_sign(&(value - &lo), dec)? == Sign::Negative {
                lo = value.clone();
            }
            if coefficient_sign(&(value - &hi), dec)? == Sign::Positive {
                hi = value.clone();
            }
        }
        for (bound, outside) in [(lo, Sign::Negative), (hi, Sign::Positive)] {
            if coefficient_sign(&(point(q)[axis] - &bound), dec)? != outside {
                continue;
            }
            let separation = path.numerators[axis].sub(&path.denominator.scale(bound));
            if separation.excludes_zero(dec)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

fn clears(
    model: &Model,
    path: &Path,
    q: &Point3,
    edge: EdgeId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let curve_id = model.edge(edge).curve;
    match model.geom().curve(curve_id) {
        Curve::BSpline(curve) => clears_native(path, q, curve, dec),
        Curve::PatchPair(branch) => {
            let spline = path_curve(path, dec)?;
            branch.clears_spline_sources(&spline, true, dec)
        }
        Curve::PatchSection(branch) => {
            let equation = branch.surface().surface().implicit().ok_or_else(|| {
                crate::geometry::refusal(
                    "boolean.spline-face-probe",
                    "a retained section needs an exact cutting equation for path clearance",
                )
            })?;
            numerator(&equation, path, dec)?.excludes_zero(dec)
        }
        _ => {
            let Some(equations) = model.geom().curve_equations(curve_id) else {
                return Ok(false);
            };
            for equation in equations {
                if numerator(equation, path, dec)?.excludes_zero(dec)? {
                    return Ok(true);
                }
            }
            Ok(false)
        }
    }
}

fn path_curve(path: &Path, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let coordinates = [
        &path.numerators[0],
        &path.numerators[1],
        &path.numerators[2],
        &path.denominator,
    ];
    let degree = coordinates
        .iter()
        .map(|p| p.0.len() - 1)
        .max()
        .unwrap_or(0)
        .max(1);
    let coefficient_work = (degree as u64 + 1).checked_mul(4).ok_or_else(|| {
        crate::geometry::refusal(
            "boolean.spline-face-probe",
            "path coefficient work bound overflowed",
        )
    })?;
    dec.charge_work(coefficient_work)?;
    let coefficients =
        coordinates.map(|p| (0..=degree).map(|i| p.coefficient(i)).collect::<Vec<_>>());
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for i in 0..=degree {
        dec.charge_work((degree as u64 + 1).checked_mul(4).ok_or_else(|| {
            crate::geometry::refusal(
                "boolean.spline-face-probe",
                "path coefficient work bound overflowed",
            )
        })?)?;
        let at = coefficients.each_ref().map(|p| bernstein(p, i));
        if coefficient_sign(&at[3], dec)? != Sign::Positive {
            return Err(crate::geometry::refusal(
                "boolean.spline-face-probe",
                "exact retained path requires positive Bernstein weights",
            ));
        }
        controls.push(Point3::new(
            &at[0] / &at[3],
            &at[1] / &at[3],
            &at[2] / &at[3],
        ));
        weights.push(at[3].clone());
    }
    let knots = std::iter::repeat_n(Rational::zero(), degree + 1)
        .chain(std::iter::repeat_n(Rational::one(), degree + 1))
        .collect();
    BSplineCurve::new(degree, knots, controls, weights, dec)
}

/// Whether a chart's carrier has a control or weight that is not rational.
fn algebraic(patch: &RationalPatch) -> bool {
    let carrier = patch.carrier();
    carrier
        .controls()
        .iter()
        .any(|control| control.as_rational().is_none())
        || carrier
            .weights()
            .iter()
            .any(|weight: &Real| weight.rational_ref().is_none())
}

/// A dyadic point within a sixty-fourth of the step's reach of `to`, the end
/// of a step `velocity` times `step`. `None` when no grid within the
/// working precision is fine enough, or the step has no reach.
fn dyadic_end(
    to: &[Real; 2],
    velocity: &[Real; 2],
    step: &Real,
    dec: &mut Decider,
) -> Result<Option<[Real; 2]>, Refusal> {
    let bits = dec.policy().max_precision_bits.min(128);
    if bits == 0 {
        return Ok(None);
    }
    let mut reach = Rational::zero();
    for rate in velocity {
        let moved = dec.enclose_budgeted_at(&(rate * step), bits)?.mid().abs();
        reach = reach.max(moved);
    }
    if reach.is_zero() {
        return Ok(None);
    }
    let mut digits = 8_i64;
    while Rational::one().mul_pow2(-digits) > reach.mul_pow2(-6) {
        digits += 4;
        if digits > i64::from(bits) {
            return Ok(None);
        }
    }
    let mut end = [Real::zero(), Real::zero()];
    for (value, target) in end.iter_mut().zip(to) {
        let middle = dec.enclose_budgeted_at(target, bits)?.mid();
        *value = Real::from_rational(
            Rational::from_integer(middle.mul_pow2(digits).floor()).mul_pow2(-digits),
        );
    }
    Ok(Some(end))
}

fn on_patch(
    model: &Model,
    (patch, physical): (&RationalPatch, [bool; 4]),
    p: &Point3,
    (left, step, round): (&Vector3, &Real, bool),
    barriers: &mut [EdgeId],
    dec: &mut Decider,
) -> Result<Option<(Point3, [Real; 2])>, Refusal> {
    let Some(at) = patch.parameters_at(p, dec)? else {
        return Ok(None);
    };
    let [du, dv] = patch.derivatives_at(&at, dec)?;
    let a = du.norm_squared();
    let b = du.dot(&dv);
    let c = dv.norm_squared();
    let determinant = &a * &c - b.square();
    if coefficient_sign(&determinant, dec)? != Sign::Positive {
        return Ok(None);
    }
    let u = du.dot(left);
    let v = dv.dot(left);
    let velocity = [
        &(&c * &u - &b * &v) / &determinant,
        &(&a * &v - &b * &u) / &determinant,
    ];
    let mut to: [Real; 2] = std::array::from_fn(|axis| &at[axis] + &(&velocity[axis] * step));
    // A rounded end is a dyadic rational near the stepped one, fine enough
    // for the step: the checks below prove the path it ends, and a rational
    // end makes a witness whose later queries are cheap.
    if round {
        let size = step.approx().hi().abs();
        if !size.is_normal() {
            return Ok(None);
        }
        let bits = (24.0 - size.log2()).ceil().clamp(64.0, 512.0) as u32;
        for value in &mut to {
            *value = Real::from(dec.enclose_at(value, bits)?.mid());
        }
    } else if algebraic(patch)
        // On a chart with algebraic coefficients, a dyadic end near the
        // step's own keeps the witness's parameters rational, and the
        // arithmetic on its point small. The path to it is checked as for
        // any end.
        && let Some(end) = dyadic_end(&to, &velocity, step, dec)?
    {
        to = end;
    }
    // The segment stays in one closed chart and knot span. Only a certified
    // atlas join may hold an interior witness on a chart's boundary.
    if !inside(&to, patch.domain(), physical, dec)? {
        return Ok(None);
    }
    let carrier = patch.carrier();
    let knots = carrier.knots();
    for span in carrier.span_indices() {
        let domain = std::array::from_fn(|axis| {
            [
                knots[axis][span[axis]].clone(),
                knots[axis][span[axis] + 1].clone(),
            ]
        });
        if !inside(&at, &domain, [false; 4], dec)? || !inside(&to, &domain, [false; 4], dec)? {
            continue;
        }
        let parameters = std::array::from_fn(|axis| P::line(at[axis].clone(), to[axis].clone()));
        let homogeneous = carrier.span_polynomials(span, dec)?;
        let path = Path {
            numerators: [
                compose(&homogeneous[0], &parameters, dec)?,
                compose(&homogeneous[1], &parameters, dec)?,
                compose(&homogeneous[2], &parameters, dec)?,
            ],
            denominator: compose(&homogeneous[3], &parameters, dec)?,
            axial: None,
            cylindrical: None,
        };
        if !leaves_left(&path, left, dec)? {
            continue;
        }
        // The end is the patch's point at `to`, kept so its later preimages
        // and normals need no solve.
        let q = patch.point_placed(&to, dec)?;
        let mut blocked = None;
        for (index, &edge) in barriers.iter().enumerate() {
            // A straight parameter path that ends strictly inside the domain
            // leaves a side of the domain at most at its start, so it never
            // meets a boundary row of this patch again.
            if let Curve::BSpline(row) = model.geom().curve(model.edge(edge).curve)
                && [
                    SplineBoundary::UMin,
                    SplineBoundary::UMax,
                    SplineBoundary::VMin,
                    SplineBoundary::VMax,
                ]
                .into_iter()
                .zip(physical)
                .any(|(side, strict)| strict && row.is_boundary_of(carrier, side))
            {
                continue;
            }
            // A path leaving a pair-curve edge is cleared in the parameters
            // of the chart it runs on.
            if let Curve::PatchPair(branch) = model.geom().curve(model.edge(edge).curve)
                && branch.clears_chart_segment(patch, p, &at, &to, dec)?
            {
                continue;
            }
            if !clears(model, &path, &q, edge, dec)? {
                blocked = Some(index);
                break;
            }
        }
        match blocked {
            None => return Ok(Some((q, to))),
            Some(index) => barriers[..=index].rotate_right(1),
        }
    }
    Ok(None)
}

/// A point on the finite carrier, reached strictly left of the source arc by
/// a complete exact path avoiding every boundary edge for 0 < t <= 1.
pub(crate) fn probe(
    model: &Model,
    surface: &Surface,
    p: &Point3,
    left: &Vector3,
    step: &Real,
    barriers: &mut [EdgeId],
    dec: &mut Decider,
) -> Result<Option<Point3>, Refusal> {
    let before_separation = dec.stats().coincident_separation;
    let result = match surface {
        Surface::BSpline(SplineSupport::RationalPatch(patch)) => on_patch(
            model,
            (patch, [true; 4]),
            p,
            (left, step, false),
            barriers,
            dec,
        )?
        .map(|(q, _)| q),
        Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => {
            // A start on a refined pair curve has its parameters placed on
            // the charts that hold it; its enclosure can be too wide to rule
            // out the others, so the probe tries the placed charts alone.
            let placed = refined_pair_barrier(model, barriers);
            on_atlas(
                model,
                atlas,
                p,
                (left, step, false),
                (barriers, placed),
                dec,
            )?
            .map(|(q, _)| q)
        }
        // A face of an extrusion cut by a pair curve probes on the atlas the
        // curve was traced on: the curve's clearance works in its charts'
        // parameters, and the atlas covers the extrusion's whole carrier.
        Surface::BSpline(SplineSupport::BezierExtrusion(extrusion)) => {
            let atlas = barriers.iter().find_map(|&edge| {
                match model.geom().curve(model.edge(edge).curve) {
                    Curve::PatchPair(branch) => branch.source_atlas_of(extrusion.carrier()),
                    _ => None,
                }
            });
            // The witness is the extrusion's own point at the parameters the
            // path ends at, which it keeps for later queries.
            match atlas {
                Some(atlas) => {
                    match on_atlas(model, &atlas, p, (left, step, true), (barriers, true), dec)? {
                        Some((_, to)) => Some(extrusion.point_at_parameters(&to, dec)?),
                        None => None,
                    }
                }
                None => None,
            }
        }
        _ => None,
    };
    if result.is_some() && dec.stats().coincident_separation != before_separation {
        return Err(crate::geometry::refusal(
            "boolean.spline-face-probe",
            "a spline interior path needs exact identities, not separation-bound coincidences",
        ));
    }
    Ok(result)
}

/// Whether a barrier is a pair curve refined on whole source spans.
fn refined_pair_barrier(model: &Model, barriers: &[EdgeId]) -> bool {
    barriers.iter().any(|&edge| {
        matches!(
            model.geom().curve(model.edge(edge).curve),
            Curve::PatchPair(branch) if branch.is_refined()
        )
    })
}

/// A probe on the first chart of an atlas that certifies one, with the
/// parameters its path ends at.
fn on_atlas(
    model: &Model,
    atlas: &catallax_shapes::RationalAtlas,
    p: &Point3,
    path: (&Vector3, &Real, bool),
    (barriers, placed_only): (&mut [EdgeId], bool),
    dec: &mut Decider,
) -> Result<Option<(Point3, [Real; 2])>, Refusal> {
    let mut placed = Vec::new();
    if placed_only {
        for (index, chart) in atlas.charts().iter().enumerate() {
            if chart.patch().holds_placed(p, dec)? {
                placed.push(index);
            }
        }
    }
    let mut found = None;
    for (index, chart) in atlas.charts().iter().enumerate() {
        if !placed.is_empty() && !placed.contains(&index) {
            continue;
        }
        // A control net clear of the start proves it off this chart.
        if crate::carrier_bounds::point_misses_chart(chart.patch(), p) {
            continue;
        }
        let physical = [
            SplineBoundary::UMin,
            SplineBoundary::UMax,
            SplineBoundary::VMin,
            SplineBoundary::VMax,
        ]
        .map(|side| chart.neighbor(side).is_none());
        if let Some(candidate) = on_patch(model, (chart.patch(), physical), p, path, barriers, dec)?
        {
            found = Some(candidate);
            break;
        }
    }
    Ok(found)
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{BSplineSurface, SplineBoundary};
    use catallax_topology::{Edge, Sense};

    fn fixture(dec: &mut Decider) -> (Model, Surface, Point3, Vec<EdgeId>) {
        let half = Rational::from_ratio(1, 2).unwrap();
        let mut controls = Vec::new();
        for (x, z) in [(r(0), r(0)), (half.clone(), r(0)), (r(1), r(1))] {
            for y in [0, 1] {
                controls.push(Point3::new(
                    x.clone().into(),
                    Real::from_i64(y),
                    z.clone().into(),
                ));
            }
        }
        let patch = RationalPatch::new(
            BSplineSurface::new(
                [2, 1],
                [
                    vec![r(0), r(0), r(0), r(1), r(1), r(1)],
                    vec![r(0), r(0), r(1), r(1)],
                ],
                [3, 2],
                controls,
                vec![Real::one(); 6],
                dec,
            )
            .unwrap(),
            dec,
        )
        .unwrap();
        let p = patch.point_at(&[Real::zero(), half.into()], dec).unwrap();
        let mut model = Model::new();
        let edges = [
            SplineBoundary::UMin,
            SplineBoundary::UMax,
            SplineBoundary::VMin,
            SplineBoundary::VMax,
        ]
        .map(|side| {
            let curve = model
                .geom_mut()
                .add_curve(Curve::BSpline(patch.boundary(side)));
            model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start: None,
                end: None,
                tolerance: None,
            })
        })
        .to_vec();
        (
            model,
            Surface::BSpline(SplineSupport::RationalPatch(patch)),
            p,
            edges,
        )
    }

    #[test]
    fn spline_probe_stays_in_the_finite_chart_and_leaves_its_native_boundary() {
        let mut dec = Decider::default();
        let (model, surface, p, mut edges) = fixture(&mut dec);
        let left = unit(0);
        let quarter = Real::from(Rational::from_ratio(1, 4).unwrap());
        let q = probe(&model, &surface, &p, &left, &quarter, &mut edges, &mut dec)
            .unwrap()
            .unwrap();
        assert_eq!(
            coefficient_sign(&(&q.x - &quarter), &mut dec).unwrap(),
            Sign::Zero
        );
        assert_eq!(
            coefficient_sign(&(&q.z - &quarter.square()), &mut dec).unwrap(),
            Sign::Zero
        );
        for step in [Real::one(), Real::from_i64(2), -quarter] {
            assert!(
                probe(&model, &surface, &p, &left, &step, &mut edges, &mut dec)
                    .unwrap()
                    .is_none()
            );
        }
    }

    #[test]
    fn spline_probe_rejects_an_intermediate_native_boundary_hit() {
        let mut dec = Decider::default();
        let (mut model, surface, p, mut edges) = fixture(&mut dec);
        let x = Real::from(Rational::from_ratio(1, 8).unwrap());
        let curve = model.geom_mut().add_curve(Curve::BSpline(
            BSplineCurve::new(
                1,
                vec![r(0), r(0), r(1), r(1)],
                vec![
                    Point3::new(x.clone(), Real::zero(), x.square()),
                    Point3::new(x.clone(), Real::one(), x.square()),
                ],
                vec![Real::one(); 2],
                &mut dec,
            )
            .unwrap(),
        ));
        edges.push(model.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        }));
        for (denominator, clear) in [(16, true), (8, false), (4, false)] {
            let step = Real::from(Rational::from_ratio(1, denominator).unwrap());
            assert_eq!(
                probe(&model, &surface, &p, &unit(0), &step, &mut edges, &mut dec)
                    .unwrap()
                    .is_some(),
                clear
            );
        }
    }

    #[test]
    fn spline_probe_can_follow_a_certified_internal_chart_join() {
        use catallax_shapes::RationalAtlas;
        let mut dec = Decider::default();
        let (model, _, p, mut edges) = fixture(&mut dec);
        let half = Rational::from_ratio(1, 2).unwrap();
        let mut controls = Vec::new();
        for (x, z) in [(r(0), r(0)), (half.clone(), r(0)), (r(1), r(1))] {
            for y in [r(0), half.clone(), r(1)] {
                controls.push(Point3::new(x.clone().into(), y.into(), z.clone().into()));
            }
        }
        let source = catallax_shapes::BSplineSurface::new(
            [2, 1],
            [
                vec![r(0), r(0), r(0), r(1), r(1), r(1)],
                vec![r(0), r(0), half.clone(), r(1), r(1)],
            ],
            [3, 3],
            controls,
            vec![Real::one(); 9],
            &mut dec,
        )
        .unwrap();
        let patch = RationalPatch::new(source.clone(), &mut dec).unwrap();
        let atlas = RationalAtlas::partition(source, [false; 2], &mut dec)
            .unwrap()
            .remove(0);
        let quarter = Real::from(Rational::from_ratio(1, 4).unwrap());
        for support in [
            SplineSupport::RationalPatch(patch),
            SplineSupport::RationalAtlas(atlas),
        ] {
            let q = probe(
                &model,
                &Surface::BSpline(support),
                &p,
                &unit(0),
                &quarter,
                &mut edges,
                &mut dec,
            )
            .unwrap()
            .expect("an internal chart join is not a face boundary");
            for difference in [
                &q.x - &quarter,
                &q.y - &Real::from(half.clone()),
                &q.z - &quarter.square(),
            ] {
                assert_eq!(coefficient_sign(&difference, &mut dec).unwrap(), Sign::Zero);
            }
        }
    }
}
