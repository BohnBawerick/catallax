//! Finite spline points on graphs with a proved affine projection inverse.

use super::*;
use crate::{BSplineCurve, SectionHits};

struct Pullback {
    parameters: [RealPoly; 2],
    denominator: RealPoly,
    equation: RealPoly,
    domain: Domain,
    contained: bool,
}

impl Pullback {
    fn new(span: &Span, curve: &[RealPoly; 4], dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let Some(frame) = affine::frame(span, dec)? else {
            return Ok(None);
        };
        let rhs: [RealPoly; 2] = std::array::from_fn(|row| {
            curve[frame.axes[row]].scale(&frame.weight) - curve[3].scale(&frame.coordinates[row][0])
        });
        let [a, b] = &frame.coordinates;
        let parameters = [
            rhs[0].scale(&b[2]) - rhs[1].scale(&a[2]),
            rhs[1].scale(&a[1]) - rhs[0].scale(&b[1]),
        ];
        let denominator = curve[3].scale(&frame.determinant);
        let remaining = (0..3).find(|axis| !frame.axes.contains(axis)).unwrap();
        let terms = span.coordinates[remaining].terms();
        let degree = terms
            .iter()
            .map(|(m, _)| m.exponents().iter().sum::<u32>())
            .max()
            .unwrap_or(0);
        let mut value = RealPoly::zero(1);
        for (m, c) in terms {
            let [u, v] = [m.exponents()[0], m.exponents()[1]];
            let term = &parameters[0].pow_u32(u) * &parameters[1].pow_u32(v);
            value = value + (&term * &denominator.pow_u32(degree - u - v)).scale(&c);
        }
        let equation = &value * &curve[3]
            - (&curve[remaining] * &denominator.pow_u32(degree)).scale(&frame.weight);
        let contained = equation.is_zero(dec)?;
        Ok(Some(Self {
            parameters,
            denominator,
            equation,
            domain: span.domain.clone(),
            contained,
        }))
    }

    fn inside(&self, parameter: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
        let denominator = self.denominator.eval_real(std::slice::from_ref(parameter));
        for (value, [lo, hi]) in self.parameters.iter().zip(&self.domain) {
            let at = &value.eval_real(std::slice::from_ref(parameter)) / &denominator;
            if exact_sign(&(&at - &Real::from(lo.clone())), dec)? == Sign::Negative
                || exact_sign(&(&Real::from(hi.clone()) - &at), dec)? == Sign::Negative
            {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// A span swept straight along one parameter: `profile(u) + v direction` over
/// one weight, for a profile of any degree.
struct Sweep {
    /// The parameter along the sweep.
    along: usize,
    /// A coordinate in which the sweep moves.
    pivot: usize,
    direction: [Real; 3],
    /// Each coordinate of the profile, by power.
    profile: [Vec<(u32, Real)>; 3],
    weight: Real,
}

impl Sweep {
    fn of(span: &Span, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let weight = match span.coordinates[3].terms().as_slice() {
            [(monomial, weight)] if monomial.exponents().iter().all(|e| *e == 0) => weight.clone(),
            _ => return Ok(None),
        };
        'sweep: for along in 0..2 {
            let mut direction: [Real; 3] = std::array::from_fn(|_| Real::zero());
            let mut profile: [Vec<(u32, Real)>; 3] = Default::default();
            for axis in 0..3 {
                for (monomial, coefficient) in span.coordinates[axis].terms() {
                    let exponents = monomial.exponents();
                    match (exponents[along], exponents[1 - along]) {
                        (0, power) => profile[axis].push((power, coefficient)),
                        (1, 0) => direction[axis] = coefficient,
                        _ => continue 'sweep,
                    }
                }
            }
            for (pivot, value) in direction.iter().enumerate() {
                if exact_sign(value, dec)? != Sign::Zero {
                    return Ok(Some(Self {
                        along,
                        pivot,
                        direction,
                        profile,
                        weight,
                    }));
                }
            }
        }
        Ok(None)
    }

    /// The two coordinates that, less their share of the pivot's, the sweep
    /// does not change.
    fn across(&self) -> [usize; 2] {
        [[1, 2], [0, 2], [0, 1]][self.pivot]
    }

    /// The unmoved coordinate `axis` of a point times the weight, less the
    /// profile's: zero at the profile parameter of a point of the span. Lowest
    /// power first.
    fn shadow(&self, axis: usize, point: [&Real; 3]) -> Vec<Real> {
        let (d, e) = (&self.direction[self.pivot], &self.direction[axis]);
        let degree = self.profile[axis]
            .iter()
            .chain(&self.profile[self.pivot])
            .map(|(power, _)| *power)
            .max()
            .unwrap_or(0);
        let mut terms = vec![Real::zero(); degree as usize + 1];
        for (power, value) in &self.profile[axis] {
            terms[*power as usize] = &terms[*power as usize] + &(value * d);
        }
        for (power, value) in &self.profile[self.pivot] {
            terms[*power as usize] = &terms[*power as usize] - &(value * e);
        }
        let moved = &(point[axis] * d) - &(point[self.pivot] * e);
        terms[0] = &terms[0] - &(&moved * &self.weight);
        terms
    }
}

/// Drops leading coefficients that are zero.
fn trimmed(mut terms: Vec<Real>, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
    while let Some(last) = terms.last() {
        if exact_sign(last, dec)? != Sign::Zero {
            break;
        }
        terms.pop();
    }
    Ok(terms)
}

/// A nonzero multiple of `a` less a multiple of `b`, of a degree below `b`'s.
fn remainder(mut a: Vec<Real>, b: &[Real], dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
    let lead = b.last().expect("a nonzero divisor");
    while a.len() >= b.len() {
        let top = a.pop().expect("a nonzero dividend");
        let shift = a.len() + 1 - b.len();
        for value in &mut a {
            *value = &*value * lead;
        }
        for (index, value) in b[..b.len() - 1].iter().enumerate() {
            a[index + shift] = &a[index + shift] - &(&top * value);
        }
        a = trimmed(a, dec)?;
    }
    Ok(a)
}

/// The parameters at which a patch of straight swept spans holds a point,
/// without solving for a root: the profile's two equations have the one
/// parameter in common, and their remainders lead to it by field operations.
/// The outer `None` is for other patches and for a point where the profile
/// may meet itself.
pub(super) fn swept_parameters(
    patch: &RationalPatch,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<Option<[Real; 2]>>, Refusal> {
    let coordinates = [&point.x, &point.y, &point.z];
    for span in &patch.data.spans {
        let Some(sweep) = Sweep::of(span, dec)? else {
            return Ok(None);
        };
        let [a, b] = sweep.across();
        let mut high = trimmed(sweep.shadow(a, coordinates), dec)?;
        let mut low = trimmed(sweep.shadow(b, coordinates), dec)?;
        if high.len() < low.len() {
            std::mem::swap(&mut high, &mut low);
        }
        if low.len() < 2 {
            return Ok(None);
        }
        while low.len() > 2 {
            let next = remainder(high, &low, dec)?;
            if next.is_empty() {
                return Ok(None);
            }
            high = low;
            low = next;
        }
        // A constant that is left means no common parameter.
        if low.len() < 2 {
            continue;
        }
        let u = -(&low[0] / &low[1]);
        let mut value = Real::zero();
        for coefficient in high.iter().rev() {
            value = &(&value * &u) + coefficient;
        }
        if exact_sign(&value, dec)? != Sign::Zero {
            continue;
        }
        let mut start = Real::zero();
        for (power, coefficient) in &sweep.profile[sweep.pivot] {
            let mut term = coefficient.clone();
            for _ in 0..*power {
                term = &term * &u;
            }
            start = &start + &term;
        }
        let v =
            &(&(coordinates[sweep.pivot] * &sweep.weight) - &start) / &sweep.direction[sweep.pivot];
        let at = if sweep.along == 1 { [u, v] } else { [v, u] };
        if contains(&span.domain, &at, dec)? {
            return Ok(Some(Some(at)));
        }
    }
    Ok(Some(None))
}

/// The equation of a curve against a span swept straight along one parameter.
/// Seen along the sweep, the span is its profile, a plane curve. The eliminant
/// of the profile's parameter is zero wherever the curve's shadow meets it. It
/// can be zero elsewhere too, where the two agree at a complex parameter.
/// `None` for any other span.
fn swept_equation(
    span: &Span,
    curve: &[RealPoly; 4],
    dec: &mut Decider,
) -> Result<Option<RealPoly>, Refusal> {
    let Some(sweep) = Sweep::of(span, dec)? else {
        return Ok(None);
    };
    // The curve's parameter is the first variable and the profile's the second.
    let lifted = |poly: &RealPoly| {
        RealPoly::from_terms(
            2,
            poly.terms()
                .into_iter()
                .map(|(m, c)| (vec![m.exponents()[0], 0], c))
                .collect(),
        )
    };
    let weight = lifted(&curve[3]);
    let shadow = |axis: usize| {
        let across = |a: RealPoly, b: RealPoly| {
            a.scale(&sweep.direction[sweep.pivot]) - b.scale(&sweep.direction[axis])
        };
        let profile = |axis: usize| {
            RealPoly::from_terms(
                2,
                sweep.profile[axis]
                    .iter()
                    .map(|(power, value)| (vec![0, *power], value.clone()))
                    .collect(),
            )
        };
        let mine = across(profile(axis), profile(sweep.pivot));
        let other = across(lifted(&curve[axis]), lifted(&curve[sweep.pivot]));
        &mine * &weight - other.scale(&sweep.weight)
    };
    let [a, b] = sweep.across();
    let eliminant = shadow(a).resultant(&shadow(b), 1, dec)?;
    univariate(&eliminant, 0, dec).map(Some)
}

impl RationalPatch {
    /// Whether a line along the sweep of a patch of one straight swept span
    /// lies in it or passes it by. `None` for any other patch or direction.
    pub fn holds_swept_line(
        &self,
        origin: &Point3,
        direction: &Vector3,
        dec: &mut Decider,
    ) -> Result<Option<bool>, Refusal> {
        let [span] = self.data.spans.as_slice() else {
            return Ok(None);
        };
        let Some(sweep) = Sweep::of(span, dec)? else {
            return Ok(None);
        };
        let [x, y, z] = sweep.direction.clone();
        let along = Vector3::new(x, y, z);
        if exact_sign(&direction.cross(&along).norm_squared(), dec)? != Sign::Zero {
            return Ok(None);
        }
        let coordinates = [&origin.x, &origin.y, &origin.z];
        let equations = sweep.across().map(|axis| {
            RealPoly::from_terms(
                1,
                sweep
                    .shadow(axis, coordinates)
                    .into_iter()
                    .enumerate()
                    .map(|(power, value)| (vec![power as u32], value))
                    .collect(),
            )
        });
        let common = equations[0].gcd(&equations[1], dec)?;
        for root in common.real_roots(dec)? {
            let [lo, hi] = &span.domain[1 - sweep.along];
            if exact_sign(&(&root - &Real::from(lo.clone())), dec)? != Sign::Negative
                && exact_sign(&(&Real::from(hi.clone()) - &root), dec)? != Sign::Negative
            {
                return Ok(Some(true));
            }
        }
        Ok(Some(false))
    }
}

fn insert(parameters: &mut Vec<Real>, value: Real, dec: &mut Decider) -> Result<(), Refusal> {
    for index in 0..parameters.len() {
        match exact_sign(&(&value - &parameters[index]), dec)? {
            Sign::Zero => return Ok(()),
            Sign::Negative => {
                parameters.insert(index, value);
                return Ok(());
            }
            Sign::Positive => (),
        }
    }
    parameters.push(value);
    Ok(())
}

fn roots(
    poly: &RealPoly,
    domain: [&Rational; 2],
    parameters: &mut Vec<Real>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if poly.is_zero(dec)? {
        return Ok(());
    }
    let precision = dec.policy().max_precision_bits.min(128);
    let local = if precision == 0 {
        CellRoots::Unknown
    } else {
        monotone_root(&mut CellPolynomial::new(poly, precision, dec)?, domain, dec)?
    };
    let roots = match local {
        CellRoots::Empty => return Ok(()),
        CellRoots::One(root) => vec![root],
        CellRoots::Unknown | CellRoots::Split => poly.real_roots(dec)?,
    };
    for parameter in roots {
        if exact_sign(&(&parameter - &Real::from(domain[0].clone())), dec)? != Sign::Negative
            && exact_sign(&(&Real::from(domain[1].clone()) - &parameter), dec)? != Sign::Negative
        {
            insert(parameters, parameter, dec)?;
        }
    }
    Ok(())
}

pub(crate) enum SplineParameterHits {
    Contained,
    Points(Vec<Real>),
}

pub(crate) fn spline_parameters(
    patches: &[&RationalPatch],
    spline: &BSplineCurve,
    dec: &mut Decider,
) -> Result<Option<SplineParameterHits>, Refusal> {
    let mut unique: Vec<&RationalPatch> = Vec::new();
    for &patch in patches {
        let mut duplicate = false;
        for &previous in &unique {
            dec.charge_work(1)?;
            if std::ptr::eq(patch, previous) {
                duplicate = true;
                break;
            }
        }
        if !duplicate {
            unique.push(patch);
        }
    }
    let mut parameters = Vec::new();
    let (mut any_contained, mut all_contained) = (false, true);
    for (index, domain) in spline.spans() {
        let curve = spline.query_span_polynomials(index, dec)?;
        let mut pullbacks = Vec::new();
        for patch in &unique {
            for span in &patch.data.spans {
                let Some(pullback) = Pullback::new(span, &curve, dec)? else {
                    return Ok(None);
                };
                pullbacks.push(pullback);
            }
        }
        let mut partition = vec![Real::from(domain[0].clone()), Real::from(domain[1].clone())];
        for pullback in &pullbacks {
            if pullback.contained {
                for (value, bounds) in pullback.parameters.iter().zip(&pullback.domain) {
                    for bound in bounds {
                        roots(
                            &(value - &pullback.denominator.scale(&Real::from(bound.clone()))),
                            domain,
                            &mut partition,
                            dec,
                        )?;
                    }
                }
            } else {
                let mut candidates = Vec::new();
                roots(&pullback.equation, domain, &mut candidates, dec)?;
                // Each root already belongs to this equation. Keep that
                // ownership while checking its finite source domain.
                for parameter in candidates {
                    if pullback.inside(&parameter, dec)? {
                        insert(&mut parameters, parameter, dec)?;
                    }
                }
            }
        }
        // Complete domain-boundary roots make membership constant inside
        // each open interval; the midpoint selects that proved interval.
        for interval in partition.windows(2) {
            let middle = (&interval[0] + &interval[1]) / Real::from_i64(2);
            let mut contained = false;
            for pullback in pullbacks.iter().filter(|p| p.contained) {
                contained |= pullback.inside(&middle, dec)?;
            }
            any_contained |= contained;
            all_contained &= contained;
        }
        for parameter in partition {
            for pullback in pullbacks.iter().filter(|p| p.contained) {
                if pullback.inside(&parameter, dec)? {
                    insert(&mut parameters, parameter, dec)?;
                    break;
                }
            }
        }
    }
    if all_contained {
        return Ok(Some(SplineParameterHits::Contained));
    }
    if any_contained {
        return Err(unproven(
            "partial spline containment needs finite interval ownership",
        ));
    }
    Ok(Some(SplineParameterHits::Points(parameters)))
}

pub(crate) fn spline_points(
    patches: &[&RationalPatch],
    spline: &BSplineCurve,
    dec: &mut Decider,
) -> Result<Option<SectionHits>, Refusal> {
    let Some(answer) = spline_parameters(patches, spline, dec)? else {
        return Ok(None);
    };
    let SplineParameterHits::Points(parameters) = answer else {
        return Ok(Some(SectionHits::Contained));
    };
    // Each point with the parameter that gave it, and whether no other
    // parameter of the complete list reaches it.
    let mut points: Vec<(Point3, Real, bool)> = Vec::new();
    for parameter in parameters {
        let point = spline.point_at(&parameter, dec)?;
        spline.place_on_rows(&point, &parameter, dec);
        let mut duplicate = false;
        for previous in &mut points {
            if exact_sign(&point.minus(&previous.0).norm_squared(), dec)? == Sign::Zero {
                duplicate = true;
                previous.2 = false;
            }
        }
        if !duplicate {
            points.push((point, parameter, true))
        }
    }
    for (point, parameter, unique) in &points {
        if *unique {
            spline.keep_unique_point(point, parameter, dec);
        }
    }
    Ok(Some(SectionHits::Points(
        points.into_iter().map(|(point, _, _)| point).collect(),
    )))
}

/// One knot span of a patch along a curve: see
/// [`RationalPatch::span_equations_along`].
#[derive(Clone, Debug)]
pub struct SpanEquation {
    /// The span's closed parameter rectangle.
    pub domain: [[Rational; 2]; 2],
    /// Zero where the curve meets the span's surface continued over its
    /// whole parameter plane.
    pub equation: RealPoly,
}

impl RationalPatch {
    /// For each knot span, its parameter rectangle and a polynomial in the
    /// parameter of the homogeneous
    /// curve `[x, y, z, w]` that is zero exactly where the curve meets the
    /// span's surface continued over its whole parameter plane, at points
    /// with a nonzero `w`. A point where such a curve meets the patch
    /// zeroes at least one of them. For a span swept straight from a profile
    /// of a higher degree the polynomial can have further zeros. `None` when
    /// a span is no such sweep and has no affine coordinate pair.
    pub fn span_equations_along(
        &self,
        curve: &[RealPoly; 4],
        dec: &mut Decider,
    ) -> Result<Option<Vec<SpanEquation>>, Refusal> {
        let mut equations = Vec::new();
        for span in &self.data.spans {
            let equation = match Pullback::new(span, curve, dec)? {
                Some(pullback) => pullback.equation,
                None => match swept_equation(span, curve, dec)? {
                    Some(equation) => equation,
                    None => return Ok(None),
                },
            };
            equations.push(SpanEquation {
                domain: span.domain.clone(),
                equation,
            });
        }
        Ok(Some(equations))
    }

    /// Complete finite points through a proved affine projection. No contact
    /// label is inferred. Unsupported projections return `None`.
    pub fn spline_hits(
        &self,
        spline: &BSplineCurve,
        dec: &mut Decider,
    ) -> Result<Option<SectionHits>, Refusal> {
        spline_points(&[self], spline, dec)
    }
}
