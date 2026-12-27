//! Complete finite analytic sections with exact rational chart reductions.

use super::*;
use crate::Plane;
use catallax_numbers::Integer;

mod branch;
mod native_carrier;
mod rows;
pub(crate) use rows::boundary_rows;
mod surface;
pub(crate) use branch::{Cover, search_cover};
pub use branch::{
    PatchSectionBranch, RowCrossing, SectionBranchApproximation, SectionCandidate, SectionHits,
    SectionModel, SectionSearch, SectionTracePiece,
};
pub use surface::SectionSurface;

/// A complete checked finite section of one retained rational patch by an
/// admitted analytic surface. Constructors are private so raw curves cannot
/// claim this correspondence.
#[derive(Clone, Debug)]
pub struct RationalPatchSection {
    patch: RationalPatch,
    surface: SectionSurface,
    curves: Vec<(BSplineCurve, bool)>,
    /// Patch parameters of a curve's middle point, where the section knows them.
    middles: Vec<Option<[Real; 2]>>,
    /// Patch parameters of a curve's first and last points, where the section
    /// knows them.
    ends: Vec<Option<[[Real; 2]; 2]>>,
    points: Vec<Point3>,
    branches: Vec<PatchSectionBranch>,
    search: Option<SectionSearch>,
}

impl RationalPatchSection {
    pub(crate) fn boundary_inward_sign(
        &self,
        ends: &[[Real; 2]; 2],
        dec: &mut Decider,
    ) -> Result<Option<Sign>, Refusal> {
        rows::inward_sign(&self.patch, &self.surface, ends, dec)
    }

    /// The unchanged generating patch.
    pub fn patch(&self) -> &RationalPatch {
        &self.patch
    }
    /// The exact cutting surface.
    pub fn surface(&self) -> &SectionSurface {
        &self.surface
    }
    /// Exact rational spline components and whether they cross the surface.
    /// Algebraic components are retained separately in `branches`. `false`
    /// is a proved even-order tangency.
    pub fn curves(&self) -> impl Iterator<Item = (&BSplineCurve, bool)> {
        self.curves
            .iter()
            .map(|(curve, crossing)| (curve, *crossing))
    }
    /// For each curve of [`Self::curves`], the patch parameters of its middle
    /// point when the section found the curve as a parameter row.
    pub fn curve_middles(&self) -> &[Option<[Real; 2]>] {
        &self.middles
    }
    /// For each curve of [`Self::curves`], the patch parameters of its first
    /// and last points when the section found the curve as a parameter row.
    /// A row's ends need no point inverse, which for an algebraic row can
    /// cost far more than the section itself.
    pub fn curve_ends(&self) -> &[Option<[[Real; 2]; 2]>] {
        &self.ends
    }
    /// Isolated contacts not covered by the returned curve pieces.
    pub fn points(&self) -> &[Point3] {
        &self.points
    }
    /// Exact algebraic components with a complete parameter-cell cover.
    pub fn branches(&self) -> &[PatchSectionBranch] {
        &self.branches
    }
    /// Work and cell counts for a bivariate section search.
    pub fn search(&self) -> Option<&SectionSearch> {
        self.search.as_ref()
    }
}

fn crossing(
    polynomial: &RealPoly,
    root: &Real,
    span: &[Rational; 2],
    domain: &[Rational; 2],
    regular_contact_code: Option<&'static str>,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let degree = polynomial
        .total_degree(dec)?
        .ok_or_else(|| failure("a contact equation is identically zero"))?;
    let mut derivative = polynomial.clone();
    for order in 1..=degree {
        derivative = derivative.partial(0);
        if exact_sign(&derivative.eval_real(std::slice::from_ref(root)), dec)? == Sign::Zero {
            continue;
        }
        if order > 1 {
            if let Some(code) = regular_contact_code {
                return Err(Refusal::new(
                    code,
                    "a multiple section root needs a separate contact certificate",
                ));
            }
            let at = |bound: &Rational, dec: &mut Decider| {
                exact_sign(&(root - &Real::from_rational(bound.clone())), dec)
                    .map(|sign| sign == Sign::Zero)
            };
            if (at(&span[0], dec)? || at(&span[1], dec)?)
                && !(at(&domain[0], dec)? || at(&domain[1], dec)?)
            {
                return Err(failure(
                    "a higher-order knot contact needs a two-sided branch certificate",
                ));
            }
        }
        return Ok(order % 2 == 1);
    }
    Err(failure("the root has no certified finite contact order"))
}

const SECTION_REFUSAL: &str = "intersect.rational-patch-section";

fn failure(detail: &str) -> Refusal {
    Refusal::new(SECTION_REFUSAL, detail)
}

fn axis_polynomial(poly: &RealPoly, axis: usize, dec: &mut Decider) -> Result<RealPoly, Refusal> {
    let mut terms = Vec::new();
    for (monomial, coefficient) in poly.terms() {
        if monomial.exponents()[1 - axis] != 0 {
            if exact_sign(&coefficient, dec)? == Sign::Zero {
                continue;
            }
            return Err(failure(
                "section reduction retained a second free parameter",
            ));
        }
        terms.push((vec![monomial.exponents()[axis]], coefficient));
    }
    Ok(RealPoly::from_terms(1, terms))
}

fn degrees(poly: &RealPoly, dec: &mut Decider) -> Result<[u32; 2], Refusal> {
    let mut result = [0, 0];
    for (monomial, coefficient) in poly.terms() {
        if exact_sign(&coefficient, dec)? != Sign::Zero {
            for (degree, &exponent) in result.iter_mut().zip(monomial.exponents()) {
                *degree = (*degree).max(exponent);
            }
        }
    }
    Ok(result)
}

pub(crate) fn axis_section(
    patch: &RationalPatch,
    surface: &SectionSurface,
    boundary_rows: bool,
    dec: &mut Decider,
) -> Result<Option<RationalPatchSection>, Refusal> {
    for span in &patch.data.spans {
        let degree = degrees(&surface.equation(span), dec)?;
        if degree[0] != 0 && degree[1] != 0 {
            return if boundary_rows {
                rows::section(patch, surface, dec)
            } else {
                Ok(None)
            };
        }
    }
    patch.sections(surface, dec).map(Some)
}

fn in_range(value: &Real, domain: &[Rational; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(
        exact_sign(&(value - &Real::from_rational(domain[0].clone())), dec)? != Sign::Negative
            && exact_sign(&(&Real::from_rational(domain[1].clone()) - value), dec)?
                != Sign::Negative,
    )
}

fn parameter_curve(
    coordinates: [RealPoly; 4],
    interval: [Real; 2],
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    let scale = &interval[1] - &interval[0];
    let variable = RealPoly::var(1, 0).scale(&scale) + RealPoly::constant(1, interval[0].clone());
    let mut coordinates = coordinates.map(|p| p.substitute(0, &variable));
    let middle = coordinates[3].eval_real(&[Real::from_rational(
        Rational::from_ratio(1, 2).expect("nonzero"),
    )]);
    match exact_sign(&middle, dec)? {
        Sign::Zero => return Err(failure("a section has no positive rational denominator")),
        Sign::Negative => coordinates = coordinates.map(|p| p.scale(&Real::from_i64(-1))),
        Sign::Positive => (),
    }
    let mut degree = 1usize;
    for polynomial in &coordinates {
        degree = degree.max(polynomial.total_degree(dec)?.unwrap_or(0) as usize);
    }
    let mut powers = vec![std::array::from_fn::<_, 4, _>(|_| Real::zero()); degree + 1];
    for (axis, polynomial) in coordinates.iter().enumerate() {
        for (monomial, coefficient) in polynomial.terms() {
            let power = monomial.exponents()[0] as usize;
            // Algebraic coefficients can retain terms proved zero by total_degree.
            if power <= degree {
                powers[power][axis] = coefficient;
            }
        }
    }
    // A strictly positive polynomial has positive Bernstein coefficients after
    // enough degree elevation. Failure to prove them never changes the curve.
    for elevated in degree..=degree.saturating_add(64) {
        dec.check_deadline()?;
        let mut homogeneous: Vec<[Real; 4]> = Vec::with_capacity(elevated + 1);
        for k in 0..=elevated {
            let mut value = std::array::from_fn(|_| Real::zero());
            let mut factor = Rational::one();
            for (power, coefficients) in powers.iter().enumerate().take(k.min(degree) + 1) {
                if power > 0 {
                    factor = factor
                        * Rational::from_integer(Integer::from_u64((k - power + 1) as u64))
                        / Rational::from_integer(Integer::from_u64((elevated - power + 1) as u64));
                }
                let factor = Real::from_rational(factor.clone());
                for (value, coefficient) in value.iter_mut().zip(coefficients) {
                    *value = &*value + &(coefficient * &factor);
                }
            }
            homogeneous.push(value);
        }
        let mut positive = true;
        for control in &homogeneous {
            if exact_sign(&control[3], dec)? != Sign::Positive {
                positive = false;
                break;
            }
        }
        if !positive {
            continue;
        }
        let mut controls = Vec::with_capacity(homogeneous.len());
        let mut weights = Vec::with_capacity(homogeneous.len());
        for [x, y, z, w] in homogeneous {
            controls.push(Point3::new(&x / &w, &y / &w, &z / &w));
            weights.push(w);
        }
        let knots = std::iter::repeat_n(Rational::zero(), elevated + 1)
            .chain(std::iter::repeat_n(Rational::one(), elevated + 1))
            .collect();
        return BSplineCurve::new(elevated, knots, controls, weights, dec);
    }
    Err(failure(
        "the exact section denominator has no proved positive Bernstein net within the degree allowance",
    ))
}

/// The span parameters of the first point, the middle and the last point of
/// the row at `value` of `axis`, in the order [`iso`] runs it: the other
/// parameter from its low bound to its high one.
fn row_parameters(span: &Span, axis: usize, value: &Real) -> [[Real; 2]; 3] {
    let [lo, hi] = &span.domain[1 - axis];
    [lo.clone(), (lo + hi).mul_pow2(-1), hi.clone()].map(|other| {
        let mut at = [value.clone(), value.clone()];
        at[1 - axis] = Real::from_rational(other);
        at
    })
}

fn iso(span: &Span, axis: usize, value: &Real, dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let coordinates = span
        .coordinates
        .each_ref()
        .map(|p| p.substitute(axis, &RealPoly::constant(2, value.clone())));
    let mut reduced = Vec::with_capacity(4);
    for p in coordinates {
        reduced.push(axis_polynomial(&p, 1 - axis, dec)?);
    }
    let coordinates: [RealPoly; 4] = reduced.try_into().expect("four homogeneous coordinates");
    parameter_curve(
        coordinates,
        span.domain[1 - axis].clone().map(Real::from_rational),
        dec,
    )
}

fn graph_coordinates(
    span: &Span,
    axis: usize,
    numerator: &RealPoly,
    denominator: &RealPoly,
) -> [RealPoly; 4] {
    let power = span
        .coordinates
        .iter()
        .flat_map(RealPoly::terms)
        .map(|(monomial, _)| monomial.exponents()[axis])
        .max()
        .unwrap_or(0);
    let variable = RealPoly::var(1, 0);
    span.coordinates.each_ref().map(|p| {
        p.terms()
            .into_iter()
            .fold(RealPoly::zero(1), |sum, (monomial, coefficient)| {
                let exponents = monomial.exponents();
                sum + (&(&variable.pow_u32(exponents[1 - axis])
                    * &numerator.pow_u32(exponents[axis]))
                    * &denominator.pow_u32(power - exponents[axis]))
                    .scale(&coefficient)
            })
    })
}

fn graph(
    span: &Span,
    equation: &RealPoly,
    solved: usize,
    dec: &mut Decider,
) -> Result<(Vec<BSplineCurve>, Vec<Point3>), Refusal> {
    let free = 1 - solved;
    let mut coefficients = [RealPoly::zero(1), RealPoly::zero(1)];
    for (monomial, coefficient) in equation.terms() {
        let exponents = monomial.exponents();
        if exponents[solved] > 1 && exact_sign(&coefficient, dec)? != Sign::Zero {
            return Err(failure("a section is not affine in the selected parameter"));
        }
        if exponents[solved] <= 1 {
            coefficients[exponents[solved] as usize] = &coefficients[exponents[solved] as usize]
                + &RealPoly::from_terms(1, vec![(vec![exponents[free]], coefficient)]);
        }
    }
    let [a, b] = coefficients;
    if b.is_zero(dec)? {
        return Err(failure("a graph section has no solving coefficient"));
    }
    let numerator = a.scale(&Real::from_i64(-1));
    let mut breaks = span.domain[free].clone().map(Real::from_rational).to_vec();
    for root in b.real_roots(dec)? {
        if in_range(&root, &span.domain[free], dec)? {
            if exact_sign(&a.eval_real(std::slice::from_ref(&root)), dec)? == Sign::Zero {
                return Err(failure(
                    "the section contains an unresolved whole parameter row",
                ));
            }
            insert(&mut breaks, root, dec)?;
        }
    }
    for bound in &span.domain[solved] {
        let crossing = &a + &b.scale(&Real::from_rational(bound.clone()));
        if crossing.is_zero(dec)? {
            continue;
        }
        for root in crossing.real_roots(dec)? {
            if in_range(&root, &span.domain[free], dec)? {
                insert(&mut breaks, root, dec)?;
            }
        }
    }
    let graph_value = |value: &Real| -> Real {
        &numerator.eval_real(std::slice::from_ref(value))
            / &b.eval_real(std::slice::from_ref(value))
    };
    let mut curves = Vec::new();
    let mut covered = vec![false; breaks.len()];
    for i in 0..breaks.len() - 1 {
        let middle = (&breaks[i] + &breaks[i + 1]) / Real::from_i64(2);
        if !in_range(&graph_value(&middle), &span.domain[solved], dec)? {
            continue;
        }
        for endpoint in [&breaks[i], &breaks[i + 1]] {
            if exact_sign(&b.eval_real(std::slice::from_ref(endpoint)), dec)? == Sign::Zero {
                return Err(failure(
                    "a finite section branch ends at an unresolved rational pole",
                ));
            }
            if !in_range(&graph_value(endpoint), &span.domain[solved], dec)? {
                return Err(failure(
                    "a section endpoint leaves the retained parameter rectangle",
                ));
            }
        }
        curves.push(parameter_curve(
            graph_coordinates(span, solved, &numerator, &b),
            [breaks[i].clone(), breaks[i + 1].clone()],
            dec,
        )?);
        covered[i] = true;
        covered[i + 1] = true;
    }
    let mut points = Vec::new();
    for (value, covered) in breaks.iter().zip(covered) {
        if covered || exact_sign(&b.eval_real(std::slice::from_ref(value)), dec)? == Sign::Zero {
            continue;
        }
        let other = graph_value(value);
        if in_range(&other, &span.domain[solved], dec)? {
            let mut at = [value.clone(), value.clone()];
            at[solved] = other;
            points.push(span.point(&at));
        }
    }
    Ok((curves, points))
}

fn same_curve(a: &BSplineCurve, b: &BSplineCurve, dec: &mut Decider) -> Result<bool, Refusal> {
    if a.same_definition(b) {
        return Ok(true);
    }
    let a = a.span_polynomials(a.degree(), dec)?;
    let b = b.span_polynomials(b.degree(), dec)?;
    for axis in 0..3 {
        if !(&a[axis] * &b[3] - &b[axis] * &a[3]).is_zero(dec)? {
            return Ok(false);
        }
    }
    Ok(true)
}

/// A whole row of a span that a product-form cut equation selects: its curve,
/// whether the section crosses there, and the span parameters of its first
/// point, its middle and its last point.
type SideRow = (BSplineCurve, bool, [[Real; 2]; 3]);

/// The single-parameter factors a(u) and b(v) of a cut equation that is their
/// product, when it depends on both parameters.
fn product_factors(
    equation: &RealPoly,
    dec: &mut Decider,
) -> Result<Option<[RealPoly; 2]>, Refusal> {
    let mut terms: Vec<([u32; 2], Real)> = Vec::new();
    for (monomial, coefficient) in equation.terms() {
        if exact_sign(&coefficient, dec)? != Sign::Zero {
            let exponents = monomial.exponents();
            terms.push(([exponents[0], exponents[1]], coefficient));
        }
    }
    let Some((pivot_at, pivot)) = terms.first().cloned() else {
        return Ok(None);
    };
    let line = |axis: usize| -> Vec<(u32, Real)> {
        terms
            .iter()
            .filter(|(at, _)| at[1 - axis] == pivot_at[1 - axis])
            .map(|(at, coefficient)| (at[axis], coefficient.clone()))
            .collect()
    };
    let (first, second) = (line(0), line(1));
    // Every coefficient times the pivot is the product of its row's and its
    // column's entries, and the product has no other terms.
    if first.len() * second.len() != terms.len() {
        return Ok(None);
    }
    for (i, a) in &first {
        for (j, b) in &second {
            dec.check_deadline()?;
            let Some((_, actual)) = terms.iter().find(|(at, _)| at == &[*i, *j]) else {
                return Ok(None);
            };
            if exact_sign(&(&(actual * &pivot) - &(a * b)), dec)? != Sign::Zero {
                return Ok(None);
            }
        }
    }
    Ok(Some([
        RealPoly::from_terms(1, first.into_iter().map(|(i, a)| (vec![i], a)).collect()),
        RealPoly::from_terms(
            1,
            second
                .into_iter()
                .map(|(j, b)| (vec![j], &b / &pivot))
                .collect(),
        ),
    ]))
}

/// Whether the cut equation vanishes along a whole side of some span. Such a
/// row is a section component lying on a cell edge, which the cell search
/// cannot classify; callers refuse it by name before searching.
pub(crate) fn vanishing_side_row(
    patch: &RationalPatch,
    surface: &SectionSurface,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for span in &patch.data.spans {
        let equation = surface.equation(span);
        for side in 0..4 {
            let bound = Real::from_rational(span.domain[side / 2][side % 2].clone());
            let restricted = equation.substitute(side / 2, &RealPoly::constant(2, bound));
            // A coefficient whose cached enclosure excludes zero settles a
            // side that does not vanish without a decision.
            if restricted
                .terms()
                .iter()
                .any(|(_, coefficient)| !coefficient.approx().contains_zero())
            {
                continue;
            }
            if restricted.is_zero(dec)? {
                return Ok(true);
            }
        }
    }
    Ok(false)
}

/// Halvings of a parameter interval tried before a one-parameter factor is
/// left as possibly vanishing.
const SIGN_DEPTH: u32 = 6;

/// Whether a one-parameter polynomial keeps one strict sign on `interval`:
/// its Bernstein coefficients there, in balls, all share that sign, on the
/// whole interval or on de Casteljau halves. Power-form enclosures in the
/// global parameter cancel badly on a short interval; the Bernstein form of
/// a positive weight is positive.
fn keeps_sign(
    polynomial: &RealPoly,
    interval: &[Rational; 2],
    bits: u32,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [lo, hi] = interval;
    let map = RealPoly::var(1, 0).scale(&Real::from_rational(hi - lo))
        + RealPoly::constant(1, Real::from_rational(lo.clone()));
    let local = polynomial.substitute(0, &map);
    let terms = local.terms();
    let degree = terms
        .iter()
        .map(|(monomial, _)| monomial.exponents()[0] as usize)
        .max()
        .unwrap_or(0);
    let zero = Ball::from_rational(&Rational::zero(), bits);
    let mut power = vec![zero.clone(); degree + 1];
    for (monomial, coefficient) in terms {
        power[monomial.exponents()[0] as usize] = dec.enclose_budgeted_at(&coefficient, bits)?;
    }
    let choose = |n: usize, k: usize| {
        (0..k).fold(Rational::one(), |product, i| {
            product * Rational::from_ratio((n - i) as i64, (i + 1) as i64).expect("nonzero")
        })
    };
    let mut bernstein = Vec::with_capacity(degree + 1);
    for k in 0..=degree {
        let mut value = zero.clone();
        for (i, coefficient) in power.iter().enumerate().take(k + 1) {
            let factor = Ball::from_rational(&(choose(k, i) / choose(degree, i)), bits);
            value = &value + &(coefficient * &factor);
        }
        bernstein.push(value);
    }
    let half = Ball::from_rational(&Rational::from_ratio(1, 2).expect("nonzero"), bits);
    let mut pending = vec![(bernstein, 0u32)];
    let mut sign = None;
    while let Some((net, depth)) = pending.pop() {
        dec.check_deadline()?;
        let signs: Vec<_> = net.iter().map(Ball::sign).collect();
        if let Some(Some(first)) = signs.first()
            && signs.iter().all(|s| *s == Some(*first))
        {
            if sign.is_some_and(|old| old != *first) {
                return Ok(false);
            }
            sign = Some(*first);
            continue;
        }
        if depth == SIGN_DEPTH {
            return Ok(false);
        }
        let mut row = net;
        let (mut low, mut high) = (Vec::with_capacity(row.len()), Vec::with_capacity(row.len()));
        for level in 0..row.len() {
            low.push(row[0].clone());
            high.push(row[row.len() - 1 - level].clone());
            for i in 0..row.len() - 1 - level {
                row[i] = &(&row[i] + &row[i + 1]) * &half;
            }
        }
        high.reverse();
        pending.push((high, depth + 1));
        pending.push((low, depth + 1));
    }
    Ok(sign.is_some())
}

/// One whole row of a chart that a product-form cut equation selects: its
/// curve, whether the section crosses there, and its chart parameters at the
/// curve's two ends.
pub(crate) type ProductRow = (BSplineCurve, bool, [[Real; 2]; 2]);

/// The complete section of a one-span patch whose cut equation is a product
/// a(u) b(v) where one factor has no root on the span: the rows at the other
/// factor's roots. `None` when the equation has another form, both factors
/// may vanish there, or a row lies on a span side, which the existing paths
/// own.
pub(crate) fn interior_product_rows(
    patch: &RationalPatch,
    surface: &SectionSurface,
    dec: &mut Decider,
) -> Result<Option<Vec<ProductRow>>, Refusal> {
    let [span] = patch.data.spans.as_slice() else {
        return Ok(None);
    };
    let mut equation = surface.equation(span);
    // Normal forms keep the rank-one zero tests on small expressions.
    if equation.rational().is_none() {
        let terms = equation.terms();
        let values: Vec<Real> = terms.iter().map(|(_, value)| value.clone()).collect();
        if let Some(forms) = dec.quadratic_normal_forms(&values)? {
            equation = RealPoly::from_terms(
                2,
                terms
                    .into_iter()
                    .zip(forms)
                    .map(|((monomial, _), form)| (monomial.exponents().to_vec(), form))
                    .collect(),
            );
        }
    }
    let Some(factors) = product_factors(&equation, dec)? else {
        return Ok(None);
    };
    let bits = dec.policy().max_precision_bits.min(128);
    if bits == 0 {
        return Ok(None);
    }
    let mut rootless = [false; 2];
    for (axis, factor) in factors.iter().enumerate() {
        rootless[axis] = keeps_sign(factor, &span.domain[axis], bits, dec)?;
    }
    let axis = match rootless {
        [true, true] => return Ok(Some(Vec::new())),
        [true, false] => 1,
        [false, true] => 0,
        [false, false] => return Ok(None),
    };
    let mut rows = Vec::new();
    for root in factors[axis].real_roots(dec)? {
        if !in_range(&root, &span.domain[axis], dec)? {
            continue;
        }
        for bound in &span.domain[axis] {
            if exact_sign(&(&root - &Real::from_rational(bound.clone())), dec)? == Sign::Zero {
                return Ok(None);
            }
        }
        let crossing = crossing(
            &factors[axis],
            &root,
            &span.domain[axis],
            &patch.data.domain[axis],
            surface.regular_contact_code(),
            dec,
        )?;
        let ends = span.domain[1 - axis].clone().map(|along| {
            let mut at = [root.clone(), root.clone()];
            at[1 - axis] = Real::from_rational(along);
            at
        });
        rows.push((row_of(patch, span, axis, &root, dec)?, crossing, ends));
    }
    Ok(Some(rows))
}

/// The row of one span of `patch` where the parameter on `axis` is
/// `value`, recording that it is that row.
fn row_of(
    patch: &RationalPatch,
    span: &Span,
    axis: usize,
    value: &Real,
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
    // The row's parameter t runs over [0, 1] for lo + (hi - lo) t.
    let [lo, hi] = &span.domain[1 - axis];
    Ok(
        iso(span, axis, value, dec)?.with_rows(vec![crate::bspline::PatchRow::mapped(
            patch.clone(),
            1 - axis,
            value.clone(),
            [Rational::zero(), Rational::one()],
            [hi - lo, lo.clone()],
        )]),
    )
}

impl RationalPatch {
    /// The complete section of one span whose cut equation is a product
    /// a(u) b(v) with a root on a side of the span: the rows at the roots.
    /// The cell search cannot classify a row on a cell edge, so only this
    /// case leaves it; any other equation keeps its former path.
    fn side_rows(
        &self,
        span: &Span,
        equation: &RealPoly,
        surface: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<SideRow>>, Refusal> {
        let Some(factors) = product_factors(equation, dec)? else {
            return Ok(None);
        };
        let mut found = Vec::new();
        let mut on_side = false;
        for (axis, polynomial) in factors.iter().enumerate() {
            for root in polynomial.real_roots(dec)? {
                if !in_range(&root, &span.domain[axis], dec)? {
                    continue;
                }
                for bound in &span.domain[axis] {
                    on_side |= exact_sign(&(&root - &Real::from_rational(bound.clone())), dec)?
                        == Sign::Zero;
                }
                found.push((axis, root));
            }
        }
        if !on_side {
            return Ok(None);
        }
        let mut rows = Vec::with_capacity(found.len());
        for (axis, root) in found {
            let crossing = crossing(
                &factors[axis],
                &root,
                &span.domain[axis],
                &self.data.domain[axis],
                surface.regular_contact_code(),
                dec,
            )?;
            // The row runs the whole other parameter, so its ends and middle
            // are there.
            let row = row_parameters(span, axis, &root);
            rows.push((row_of(self, span, axis, &root, dec)?, crossing, row));
        }
        Ok(Some(rows))
    }

    /// Complete finite sections by an admitted analytic surface, with rational
    /// splines for reducible equations and exact parameter-cell branches for
    /// regular bivariate cuts. Unresolved contacts and exhausted proof
    /// allowances return typed refusals.
    pub fn sections(
        &self,
        surface: &SectionSurface,
        dec: &mut Decider,
    ) -> Result<RationalPatchSection, Refusal> {
        surface.validate(dec)?;
        let mut section = RationalPatchSection {
            patch: self.clone(),
            surface: surface.clone(),
            curves: Vec::new(),
            middles: Vec::new(),
            ends: Vec::new(),
            points: Vec::new(),
            branches: Vec::new(),
            search: None,
        };
        for span in &self.data.spans {
            if matches!(surface, SectionSurface::Cone(_)) {
                let h = self.carrier().span_bezier_controls(span.indices, dec)?;
                if !surface.retains_span(&h, dec)? {
                    continue;
                }
            }
            let equation = surface.equation(span);
            if equation.is_zero(dec)? {
                return Err(
                    surface.unresolved("the cutting surface contains an entire finite patch span")
                );
            }
            let bits = dec.policy().max_precision_bits.min(128);
            if bits == 0 {
                return Err(failure("no section enclosure precision is available"));
            }
            if !equation
                .eval_ball(&box_balls(&span.domain, bits), dec)?
                .contains_zero()
            {
                continue;
            }
            let degree = degrees(&equation, dec)?;
            let mut curves = Vec::new();
            // The parameters of each row's first point, middle and last point.
            let mut rows: Vec<[[Real; 2]; 3]> = Vec::new();
            let mut points = Vec::new();
            if degree[0] == 0 || degree[1] == 0 {
                let axis = usize::from(degree[0] == 0);
                let polynomial = axis_polynomial(&equation, axis, dec)?;
                for root in polynomial.real_roots(dec)? {
                    if in_range(&root, &span.domain[axis], dec)? {
                        let crossing = crossing(
                            &polynomial,
                            &root,
                            &span.domain[axis],
                            &self.data.domain[axis],
                            surface.regular_contact_code(),
                            dec,
                        )?;
                        curves.push((iso(span, axis, &root, dec)?, crossing));
                        rows.push(row_parameters(span, axis, &root));
                    }
                }
            } else if degree[0] != 1
                && degree[1] != 1
                && let Some(side) = self.side_rows(span, &equation, surface, dec)?
            {
                for (curve, crossing, row) in side {
                    curves.push((curve, crossing));
                    rows.push(row);
                }
            } else {
                let axis = if degree[1] == 1 {
                    1
                } else if degree[0] == 1 {
                    0
                } else {
                    return branch::search(self, surface, dec);
                };
                let (pieces, contacts) = graph(span, &equation, axis, dec)?;
                if !contacts.is_empty()
                    && let Some(code) = surface.regular_contact_code()
                {
                    return Err(Refusal::new(
                        code,
                        "an isolated boundary contact needs a separate contact certificate",
                    ));
                }
                curves = pieces.into_iter().map(|curve| (curve, true)).collect();
                points = contacts;
            }
            for (index, (curve, crossing)) in curves.into_iter().enumerate() {
                let mut duplicate = false;
                for (old, old_crossing) in &section.curves {
                    if same_curve(old, &curve, dec)? {
                        if *old_crossing != crossing {
                            return Err(failure(
                                "one-sided section contact classifications disagree",
                            ));
                        }
                        duplicate = true;
                        break;
                    }
                }
                if !duplicate {
                    let row = rows.get(index);
                    section.curves.push((curve, crossing));
                    section.middles.push(row.map(|row| row[1].clone()));
                    section
                        .ends
                        .push(row.map(|row| [row[0].clone(), row[2].clone()]));
                }
            }
            for point in points {
                let mut duplicate = false;
                for old in &section.points {
                    if exact_sign(&old.minus(&point).norm_squared(), dec)? == Sign::Zero {
                        duplicate = true;
                        break;
                    }
                }
                if !duplicate {
                    section.points.push(point);
                }
            }
        }
        let mut points = Vec::new();
        for point in section.points {
            let mut covered = false;
            for (curve, _) in &section.curves {
                if curve.unique_parameter_of(&point, dec)?.is_some() {
                    covered = true;
                    break;
                }
            }
            if !covered {
                points.push(point);
            }
        }
        section.points = points;
        Ok(section)
    }
}
