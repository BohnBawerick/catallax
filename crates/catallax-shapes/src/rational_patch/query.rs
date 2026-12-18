//! Exact eliminants enumerate finite preimages; original equations keep branches.

use super::*;

mod affine;
mod plane;
mod spline;
pub use spline::SpanEquation;
pub(crate) use spline::{SplineParameterHits, spline_parameters, spline_points};

#[cfg(test)]
mod linear_tests;

enum CellRoots {
    Unknown,
    Split,
    Empty,
    One(Real),
}

/// Fixed coefficient enclosures paid once for every cell of this root proof.
struct CellPolynomial<'a> {
    exact: &'a RealPoly,
    terms: Vec<(u32, Ball)>,
    derivative: Option<Vec<(u32, Ball)>>,
    precision: u32,
}

impl<'a> CellPolynomial<'a> {
    fn new(exact: &'a RealPoly, precision: u32, dec: &Decider) -> Result<Self, Refusal> {
        Ok(Self {
            exact,
            terms: Self::enclose(exact, precision, dec)?,
            derivative: None,
            precision,
        })
    }

    fn enclose(
        polynomial: &RealPoly,
        precision: u32,
        dec: &Decider,
    ) -> Result<Vec<(u32, Ball)>, Refusal> {
        assert_eq!(polynomial.nvars(), 1);
        polynomial
            .terms()
            .into_iter()
            .map(|(monomial, coefficient)| {
                Ok((
                    monomial.exponents()[0],
                    dec.enclose_at(&coefficient, precision)?,
                ))
            })
            .collect()
    }

    fn evaluate(terms: &[(u32, Ball)], interval: &Ball, dec: &Decider) -> Result<Ball, Refusal> {
        dec.check_deadline()?;
        let mut sum = Ball::from_rational(&Rational::zero(), interval.precision());
        for (power, coefficient) in terms {
            sum = if *power == 0 {
                &sum + coefficient
            } else {
                &sum + &(coefficient * &interval.pow_u32(*power))
            };
        }
        Ok(sum)
    }

    fn value(&self, interval: &Ball, dec: &Decider) -> Result<Ball, Refusal> {
        Self::evaluate(&self.terms, interval, dec)
    }

    fn sign_at(&self, at: &Rational, dec: &mut Decider) -> Result<Sign, Refusal> {
        // A strict interval sign is already an exact proof. Zero and unknown
        // still require the original expression and its coefficient definitions.
        if let Some(sign) = self
            .value(&Ball::from_rational(at, self.precision), dec)?
            .sign()
        {
            return Ok(match sign {
                catallax_numbers::StrictSign::Negative => Sign::Negative,
                catallax_numbers::StrictSign::Positive => Sign::Positive,
            });
        }
        exact_sign(
            &self.exact.eval_real(&[Real::from_rational(at.clone())]),
            dec,
        )
    }

    fn derivative(&mut self, interval: &Ball, dec: &Decider) -> Result<Ball, Refusal> {
        if let Some(terms) = &self.derivative {
            return Self::evaluate(terms, interval, dec);
        }
        let terms = Self::enclose(&self.exact.partial(0), self.precision, dec)?;
        let bound = Self::evaluate(&terms, interval, dec)?;
        self.derivative = Some(terms);
        Ok(bound)
    }
}

/// A local completeness proof avoids isolating conjugate roots outside the cell.
fn monotone_root(
    polynomial: &mut CellPolynomial<'_>,
    domain: [&Rational; 2],
    dec: &mut Decider,
) -> Result<CellRoots, Refusal> {
    let bits = polynomial.precision;
    let interval = Ball::from_rational(domain[0], bits).hull(&Ball::from_rational(domain[1], bits));
    if !polynomial.value(&interval, dec)?.contains_zero() {
        return Ok(CellRoots::Empty);
    }
    if polynomial.derivative(&interval, dec)?.contains_zero() {
        return Ok(CellRoots::Split);
    }
    let mut bracket = domain.map(Clone::clone);
    let low = polynomial.sign_at(&bracket[0], dec)?;
    let high = polynomial.sign_at(&bracket[1], dec)?;
    if low == Sign::Zero {
        return Ok(CellRoots::One(Real::from_rational(bracket[0].clone())));
    }
    if high == Sign::Zero {
        return Ok(CellRoots::One(Real::from_rational(bracket[1].clone())));
    }
    if low == high {
        return Ok(CellRoots::Empty);
    }
    // Strict monotonicity and opposite endpoint signs prove exactly one root.
    // Bisection only conditions the candidate; the root-system proof accepts it.
    for _ in 0..8 {
        let middle = (&bracket[0] + &bracket[1]).mul_pow2(-1);
        let sign = polynomial.sign_at(&middle, dec)?;
        if sign == Sign::Zero {
            return Ok(CellRoots::One(Real::from_rational(middle)));
        }
        bracket[usize::from(sign != low)] = middle;
    }
    let margin = (&bracket[1] - &bracket[0]).mul_pow2(-1);
    let candidate = [&bracket[0] - &margin, &bracket[1] + &margin];
    // The sign bracket supplies existence for the actual coefficient values,
    // as required by joint algebraic-system certification.
    match RealPoly::simple_algebraic_root_in(
        std::slice::from_ref(polynomial.exact),
        &[candidate],
        bits,
        dec,
    ) {
        Ok(mut coordinates) => Ok(CellRoots::One(coordinates.remove(0))),
        // A failed candidate proves no absence. Preserve the complete solver.
        Err(error) if error.code == "numbers.root-not-certified" => Ok(CellRoots::Unknown),
        Err(error) => Err(error),
    }
}

fn bounded_roots(
    polynomial: &RealPoly,
    domain: &[Rational; 2],
    degree: u32,
    dec: &mut Decider,
) -> Result<Option<Vec<Real>>, Refusal> {
    fn visit(
        polynomial: &mut CellPolynomial<'_>,
        domain: [&Rational; 2],
        degree: u32,
        depth: u32,
        visited: &mut usize,
        roots: &mut Vec<Real>,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if *visited >= MAX_PROOF_CELLS {
            return Ok(false);
        }
        dec.check_deadline()?;
        *visited += 1;
        match monotone_root(polynomial, domain, dec)? {
            CellRoots::Empty => Ok(true),
            CellRoots::One(root) => {
                // Only a rational subdivision end can belong to both neighbours.
                if !roots.last().is_some_and(|old| old.same_definition(&root)) {
                    if roots.is_empty() {
                        roots.reserve_exact((degree as usize).min(MAX_PROOF_CELLS));
                    }
                    roots.push(root);
                }
                Ok(true)
            }
            CellRoots::Split if depth < polynomial.precision && domain[0] < domain[1] => {
                let middle = (domain[0] + domain[1]).mul_pow2(-1);
                Ok(visit(
                    polynomial,
                    [domain[0], &middle],
                    degree,
                    depth + 1,
                    visited,
                    roots,
                    dec,
                )? && visit(
                    polynomial,
                    [&middle, domain[1]],
                    degree,
                    depth + 1,
                    visited,
                    roots,
                    dec,
                )?)
            }
            // Never return a partial root set as a complete meeting answer.
            CellRoots::Unknown | CellRoots::Split => Ok(false),
        }
    }
    let precision = dec.policy().max_precision_bits.min(128);
    if precision == 0 {
        dec.check_deadline()?;
        return Ok(None);
    }
    let mut polynomial = CellPolynomial::new(polynomial, precision, dec)?;
    let mut roots = Vec::new();
    let mut visited = 0;
    let complete = visit(
        &mut polynomial,
        domain.each_ref(),
        degree,
        0,
        &mut visited,
        &mut roots,
        dec,
    )?;
    Ok(complete.then_some(roots))
}

fn univariate(poly: &RealPoly, axis: usize, dec: &mut Decider) -> Result<RealPoly, Refusal> {
    let mut terms = Vec::new();
    for (monomial, coefficient) in poly.terms() {
        let exponents = monomial.exponents();
        if exponents
            .iter()
            .enumerate()
            .any(|(i, &power)| i != axis && power != 0)
        {
            if exact_sign(&coefficient, dec)? == Sign::Zero {
                continue;
            }
            return Err(unproven("an eliminant retained another parameter"));
        }
        terms.push((vec![exponents[axis]], coefficient));
    }
    Ok(RealPoly::from_terms(1, terms))
}

fn within(value: &Real, bounds: &[Rational; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(
        exact_sign(&(value - &Real::from_rational(bounds[0].clone())), dec)? != Sign::Negative
            && exact_sign(&(&Real::from_rational(bounds[1].clone()) - value), dec)?
                != Sign::Negative,
    )
}

fn restrict(poly: &RealPoly, value: &Real, dec: &mut Decider) -> Result<RealPoly, Refusal> {
    univariate(
        &poly.substitute(0, &RealPoly::constant(2, value.clone())),
        1,
        dec,
    )
}

/// Complete roots when the second constraint is a line in chart parameters.
/// Eliminate its solved coordinate directly, clearing only a proved nonzero
/// constant denominator, rather than forming a bivariate resultant and GCDs.
pub(super) fn linear_roots(
    equations: &[RealPoly; 2],
    domain: &Domain,
    dec: &mut Decider,
) -> Result<Option<Vec<[Real; 2]>>, Refusal> {
    if equations[1].total_degree(dec)? != Some(1) {
        return Ok(None);
    }
    let mut constant = Real::zero();
    let mut coefficients = [Real::zero(), Real::zero()];
    for (monomial, coefficient) in equations[1].terms() {
        match monomial.exponents() {
            [0, 0] => constant = coefficient,
            [1, 0] => coefficients[0] = coefficient,
            [0, 1] => coefficients[1] = coefficient,
            _ => {
                if exact_sign(&coefficient, dec)? != Sign::Zero {
                    return Ok(None);
                }
            }
        }
    }
    let solved = if exact_sign(&coefficients[1], dec)? != Sign::Zero {
        1
    } else {
        0
    };
    let free = 1 - solved;
    let denominator = &coefficients[solved];
    if exact_sign(denominator, dec)? == Sign::Zero {
        return Err(unproven(
            "a linear finite root constraint has no nonzero coefficient",
        ));
    }
    let numerator = RealPoly::from_terms(
        1,
        vec![(vec![0], -constant), (vec![1], -&coefficients[free])],
    );
    let terms = equations[0].terms();
    let degree = terms
        .iter()
        .map(|(monomial, _)| monomial.exponents()[solved])
        .max()
        .unwrap_or(0);
    let mut polynomial = RealPoly::zero(1);
    for (monomial, coefficient) in terms {
        dec.check_deadline()?;
        let exponents = monomial.exponents();
        let scale = coefficient * denominator.pow_u32(degree - exponents[solved]);
        let term =
            RealPoly::var(1, 0).pow_u32(exponents[free]) * numerator.pow_u32(exponents[solved]);
        polynomial = polynomial + term.scale(&scale);
    }
    if polynomial.is_zero(dec)? {
        return Err(unproven(
            "a linear finite root constraint contains a whole component",
        ));
    }
    // Keep the rational solver's existing dispatch and charged zero check.
    let local = if polynomial.rational().is_none() {
        match polynomial.total_degree(dec)? {
            Some(degree) if degree > 2 => bounded_roots(&polynomial, &domain[free], degree, dec)?,
            _ => None,
        }
    } else {
        None
    };
    let roots = match local {
        Some(roots) => roots,
        None => polynomial.real_roots(dec)?,
    };
    let mut found = Vec::new();
    for value in roots {
        if !within(&value, &domain[free], dec)? {
            continue;
        }
        let other = numerator.eval_real(std::slice::from_ref(&value)) / denominator.clone();
        if !within(&other, &domain[solved], dec)? {
            continue;
        }
        let mut at = [value.clone(), value];
        at[solved] = other;
        if equations.iter().try_fold(true, |equal, equation| {
            Ok::<_, Refusal>(equal && exact_sign(&equation.eval_real(&at), dec)? == Sign::Zero)
        })? {
            found.push(at);
        }
    }
    Ok(Some(found))
}

#[cfg_attr(feature = "work-span", track_caller)]
pub(super) fn roots(
    equations: &[RealPoly; 2],
    domain: &Domain,
    dec: &mut Decider,
) -> Result<Vec<[Real; 2]>, Refusal> {
    dec.check_deadline()?;
    let bits = dec.policy().max_precision_bits.min(128);
    if bits == 0 {
        return Err(unproven(
            "no precision is available for a finite root query",
        ));
    }
    let enclosure = box_balls(domain, bits);
    for equation in equations {
        if !equation.eval_ball(&enclosure, dec)?.contains_zero() {
            return Ok(Vec::new());
        }
        if equation.total_degree(dec)? == Some(0) {
            return Ok(Vec::new());
        }
    }
    let [f, g] = equations;
    let degree_v = |poly: &RealPoly, dec: &mut Decider| -> Result<u32, Refusal> {
        let mut degree = 0;
        for (monomial, coefficient) in poly.terms() {
            if monomial.exponents()[1] > degree && exact_sign(&coefficient, dec)? != Sign::Zero {
                degree = monomial.exponents()[1];
            }
        }
        Ok(degree)
    };
    if degree_v(f, dec)? == 0 && degree_v(g, dec)? == 0 {
        let common = univariate(f, 0, dec)?.gcd(&univariate(g, 0, dec)?, dec)?;
        if common.is_zero(dec)? {
            return Err(unproven(
                "the finite root query has a nonisolated parameter family",
            ));
        }
        for value in common.real_roots(dec)? {
            if within(&value, &domain[0], dec)? {
                return Err(unproven(
                    "the finite root query contains a whole parameter row",
                ));
            }
        }
        return Ok(Vec::new());
    }
    let resultant = f.resultant(g, 1, dec)?;
    if resultant.is_zero(dec)? {
        return Err(unproven(
            "the finite root query has no nonzero completeness eliminant",
        ));
    }
    let eliminant = univariate(&resultant, 0, dec)?;
    let mut found = Vec::new();
    for u in eliminant.real_roots(dec)? {
        if !within(&u, &domain[0], dec)? {
            continue;
        }
        let a = restrict(f, &u, dec)?;
        let b = restrict(g, &u, dec)?;
        let common = a.gcd(&b, dec)?;
        if common.is_zero(dec)? {
            return Err(unproven(
                "an eliminant root contains a nonisolated parameter row",
            ));
        }
        for v in common.real_roots(dec)? {
            if !within(&v, &domain[1], dec)? {
                continue;
            }
            let at = [u.clone(), v];
            if equations.iter().try_fold(true, |equal, equation| {
                Ok::<_, Refusal>(equal && exact_sign(&equation.eval_real(&at), dec)? == Sign::Zero)
            })? {
                found.push(at);
            }
        }
    }
    Ok(found)
}

/// The roots of two equations in the span whose parameter `axis` is a root of
/// `eliminant`. The caller proves that the eliminant vanishes at every root
/// it needs; roots elsewhere are not looked for.
fn roots_over(
    equations: &[RealPoly; 2],
    domain: &Domain,
    eliminant: &RealPoly,
    axis: usize,
    dec: &mut Decider,
) -> Result<Vec<[Real; 2]>, Refusal> {
    let other = 1 - axis;
    let mut found = Vec::new();
    for value in eliminant.real_roots(dec)? {
        if !within(&value, &domain[axis], dec)? {
            continue;
        }
        let fixed = RealPoly::constant(2, value.clone());
        let a = univariate(&equations[0].substitute(axis, &fixed), other, dec)?;
        let b = univariate(&equations[1].substitute(axis, &fixed), other, dec)?;
        let common = a.gcd(&b, dec)?;
        if common.is_zero(dec)? {
            return Err(unproven(
                "an eliminant root contains a nonisolated parameter row",
            ));
        }
        for free in common.real_roots(dec)? {
            if !within(&free, &domain[other], dec)? {
                continue;
            }
            let mut at = [value.clone(), value.clone()];
            at[other] = free;
            if equations.iter().try_fold(true, |equal, equation| {
                Ok::<_, Refusal>(equal && exact_sign(&equation.eval_real(&at), dec)? == Sign::Zero)
            })? {
                found.push(at);
            }
        }
    }
    Ok(found)
}

/// For a span that is a profile turned about an axis, with any rise along
/// it, a polynomial in the turning parameter that vanishes at every preimage
/// of `point`, and which parameter turns.
///
/// The planes of the profile at the two ends of the turn both hold the axis.
/// When each plane's equation, put through the span, is a product of a
/// factor in the turning parameter and one shared factor in the other, the
/// two products scaled by the point's own values in the plane equations
/// cancel the shared factor and the weight. What is left has the turning
/// parameter alone. Rational arithmetic only: no decision is made here.
fn turned_eliminant(
    carrier: &crate::BSplineSurface,
    span: &Span,
    point: &Point3,
) -> Option<(RealPoly, usize)> {
    let count = carrier.control_count();
    let controls = carrier.controls();
    let at = |index: [usize; 2]| controls[index[0] * count[1] + index[1]].as_rational();
    let minus = |a: &crate::RPoint3, b: &crate::RPoint3| {
        [
            a.x.clone() - b.x.clone(),
            a.y.clone() - b.y.clone(),
            a.z.clone() - b.z.clone(),
        ]
    };
    let cross = |a: &[Rational; 3], b: &[Rational; 3]| {
        [
            a[1].clone() * b[2].clone() - a[2].clone() * b[1].clone(),
            a[2].clone() * b[0].clone() - a[0].clone() * b[2].clone(),
            a[0].clone() * b[1].clone() - a[1].clone() * b[0].clone(),
        ]
    };
    'axis: for axis in 0..2 {
        let other = 1 - axis;
        if count[axis] < 2 || count[other] < 3 {
            continue;
        }
        // The plane of the profile's controls at each end of the turn.
        let mut planes = Vec::with_capacity(2);
        for end in [0, count[axis] - 1] {
            let place = |along: usize| {
                let mut index = [0; 2];
                index[axis] = end;
                index[other] = along;
                at(index)
            };
            let (Some(a), Some(b), Some(c)) = (place(0), place(1), place(count[other] - 1)) else {
                return None;
            };
            let normal = cross(&minus(&b, &a), &minus(&c, &a));
            if normal.iter().all(Rational::is_zero) {
                continue 'axis;
            }
            let offset = -(normal[0].clone() * a.x.clone()
                + normal[1].clone() * a.y.clone()
                + normal[2].clone() * a.z.clone());
            planes.push((normal, offset));
        }
        if cross(&planes[0].0, &planes[1].0)
            .iter()
            .all(Rational::is_zero)
        {
            continue;
        }
        // Each plane's equation through the span, as a grid of coefficients
        // by the powers of the turning and the other parameter.
        let mut factors: Vec<(Vec<Rational>, Vec<Rational>)> = Vec::with_capacity(2);
        for (normal, offset) in &planes {
            let mut through = span.coordinates[3].scale(&Real::from_rational(offset.clone()));
            for (coordinate, scale) in span.coordinates.iter().zip(normal) {
                through = through + coordinate.scale(&Real::from_rational(scale.clone()));
            }
            let mut grid: Vec<Vec<Rational>> = Vec::new();
            for (monomial, coefficient) in through.terms() {
                let coefficient = coefficient.rational_ref()?.clone();
                let exponents = monomial.exponents();
                let (i, j) = (exponents[axis] as usize, exponents[other] as usize);
                if grid.len() <= i {
                    grid.resize(i + 1, Vec::new());
                }
                if grid[i].len() <= j {
                    grid[i].resize(j + 1, Rational::zero());
                }
                grid[i][j] = coefficient;
            }
            let width = grid.iter().map(Vec::len).max().unwrap_or(0);
            for row in &mut grid {
                row.resize(width, Rational::zero());
            }
            let Some((pi, pj)) = (0..grid.len())
                .flat_map(|i| (0..width).map(move |j| (i, j)))
                .find(|&(i, j)| !grid[i][j].is_zero())
            else {
                continue 'axis;
            };
            let pivot = grid[pi][pj].clone();
            for i in 0..grid.len() {
                for j in 0..width {
                    if grid[i][j].clone() * pivot.clone()
                        != grid[i][pj].clone() * grid[pi][j].clone()
                    {
                        continue 'axis;
                    }
                }
            }
            factors.push((
                (0..grid.len()).map(|i| grid[i][pj].clone()).collect(),
                (0..width)
                    .map(|j| grid[pi][j].clone() / pivot.clone())
                    .collect(),
            ));
        }
        // The two factors in the other parameter must be one up to scale.
        let (first, second) = (&factors[0], &factors[1]);
        if first.1.len() != second.1.len() {
            continue;
        }
        let Some(lead) = first.1.iter().position(|value| !value.is_zero()) else {
            continue;
        };
        let ratio = second.1[lead].clone() / first.1[lead].clone();
        if first
            .1
            .iter()
            .zip(&second.1)
            .any(|(a, b)| a.clone() * ratio.clone() != *b)
        {
            continue;
        }
        let value = |(normal, offset): &([Rational; 3], Rational)| {
            &(&(&point.x * &Real::from_rational(normal[0].clone()))
                + &(&point.y * &Real::from_rational(normal[1].clone())))
                + &(&(&point.z * &Real::from_rational(normal[2].clone()))
                    + &Real::from_rational(offset.clone()))
        };
        let (here, there) = (value(&planes[0]), value(&planes[1]));
        let degree = first.0.len().max(second.0.len());
        let terms = (0..degree)
            .map(|power| {
                let a = first.0.get(power).cloned().unwrap_or_else(Rational::zero);
                let b = second.0.get(power).cloned().unwrap_or_else(Rational::zero) * ratio.clone();
                (
                    vec![power as u32],
                    &(&there * &Real::from_rational(a)) - &(&here * &Real::from_rational(b)),
                )
            })
            .collect();
        return Some((RealPoly::from_terms(1, terms), axis));
    }
    None
}

fn projected(span: &Span, point: &Point3, projection: &[Vector3; 2]) -> [RealPoly; 2] {
    let values = [&point.x, &point.y, &point.z];
    let residuals: [RealPoly; 3] =
        std::array::from_fn(|i| &span.coordinates[i] - &span.coordinates[3].scale(values[i]));
    projection.each_ref().map(|direction| {
        let coefficients = [&direction.x, &direction.y, &direction.z];
        (0..3).fold(RealPoly::zero(2), |sum, i| {
            sum + residuals[i].scale(coefficients[i])
        })
    })
}

impl RationalPatch {
    #[cfg_attr(feature = "work-span", track_caller)]
    fn projected_parameter(
        &self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<[Real; 2]>, Refusal> {
        math::validate_point(point, dec)?;
        let mut found: Option<[Real; 2]> = None;
        for span in &self.data.spans {
            let equations = projected(span, point, &self.data.projection);
            for at in roots(&equations, &span.domain, dec)? {
                if let Some(previous) = &found {
                    for axis in 0..2 {
                        if exact_sign(&(&at[axis] - &previous[axis]), dec)? != Sign::Zero {
                            return Err(unproven(
                                "a checked embedding acquired distinct projected preimages",
                            ));
                        }
                    }
                } else {
                    found = Some(at);
                }
            }
        }
        Ok(found)
    }

    /// The exact point at rational parameters in the selected closed knot span.
    /// The request's writer can reuse the placement in [`Self::parameters_at`]
    /// while it is cached.
    pub fn point_kept(
        &self,
        span: [usize; 2],
        at: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<Point3, Refusal> {
        // Rational coordinates: the point is known again by their values.
        let [x, y, z] = self
            .carrier()
            .rational_point_on_span(span, [&at[0], &at[1]], dec)?;
        let point = Point3::new(x.into(), y.into(), z.into());
        self.data
            .placed
            .keep(&point, &at.clone().map(Real::from_rational), dec);
        Ok(point)
    }

    /// Whether the point's parameters on this patch are already known: the
    /// construction that made the point placed it here.
    pub fn holds_placed(&self, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(self.data.placed.get(point, dec)?.is_some())
    }

    /// Whether the line through `origin` along `direction` misses this
    /// patch: of the three planes through the line normal to the direction
    /// crossed with an axis, one has every control strictly on one side.
    /// With every weight positive the patch lies in the hull of its controls.
    /// `false` claims nothing. The test reads floating enclosures and decides
    /// nothing.
    pub fn controls_miss_line(&self, origin: &Point3, direction: &Vector3) -> bool {
        use catallax_numbers::Interval;
        let carrier = self.carrier();
        if !carrier
            .weights()
            .iter()
            .all(|weight| weight.approx().lo() > 0.0)
        {
            return false;
        }
        let o = [origin.x.approx(), origin.y.approx(), origin.z.approx()];
        let d = [
            direction.x.approx(),
            direction.y.approx(),
            direction.z.approx(),
        ];
        if !o.iter().chain(&d).all(Interval::is_finite) {
            return false;
        }
        let zero = Interval::point(0.0).expect("finite");
        let normals = [
            [zero, d[2], -d[1]],
            [-d[2], zero, d[0]],
            [d[1], -d[0], zero],
        ];
        let offsets: Vec<[Interval; 3]> = carrier
            .controls()
            .iter()
            .map(|control| {
                [
                    control.x.approx() - o[0],
                    control.y.approx() - o[1],
                    control.z.approx() - o[2],
                ]
            })
            .collect();
        normals.iter().any(|normal| {
            let (mut above, mut below) = (true, true);
            for offset in &offsets {
                let side = offset[0] * normal[0] + offset[1] * normal[1] + offset[2] * normal[2];
                above &= side.lo() > 0.0;
                below &= side.hi() < 0.0;
            }
            above || below
        })
    }

    /// Whether the point lies outside the box of this patch's controls in
    /// some coordinate. With every weight positive the patch lies in the hull
    /// of its controls, so the point is then off the patch. `false` claims
    /// nothing. The test reads floating enclosures and decides nothing.
    pub fn controls_miss(&self, point: &Point3) -> bool {
        self.controls_miss_box(&[point.x.approx(), point.y.approx(), point.z.approx()])
    }

    /// [`Self::controls_miss`] for every point of a box.
    pub fn controls_miss_box(&self, at: &[catallax_numbers::Interval; 3]) -> bool {
        let carrier = self.carrier();
        if !carrier
            .weights()
            .iter()
            .all(|weight| weight.approx().lo() > 0.0)
        {
            return false;
        }
        (0..3).any(|axis| {
            let (lo, hi) = carrier.controls().iter().fold(
                (f64::INFINITY, f64::NEG_INFINITY),
                |(lo, hi), control| {
                    let value = [&control.x, &control.y, &control.z][axis].approx();
                    (lo.min(value.lo()), hi.max(value.hi()))
                },
            );
            at[axis].hi() < lo || hi < at[axis].lo()
        })
    }

    /// The unique exact finite preimage, or proven absence. Projection roots are
    /// checked against all three world coordinates, never accepted by distance.
    #[cfg_attr(feature = "work-span", track_caller)]
    pub fn parameters_at(
        &self,
        point: &Point3,
        dec: &mut Decider,
    ) -> Result<Option<[Real; 2]>, Refusal> {
        // A rational point equal to a corner control is that corner. The
        // embedding makes the preimage unique, so no solve is needed.
        if let Some(rational) = point.as_rational() {
            let carrier = self.carrier();
            let [nu, nv] = carrier.control_count();
            let controls = carrier.controls();
            let domain = self.domain();
            for (index, u, v) in [
                (0, 0, 0),
                ((nu - 1) * nv, 1, 0),
                (nu * nv - 1, 1, 1),
                (nv - 1, 0, 1),
            ] {
                if controls[index]
                    .as_rational()
                    .is_some_and(|corner| corner == rational)
                {
                    return Ok(Some([
                        Real::from_rational(domain[0][u].clone()),
                        Real::from_rational(domain[1][v].clone()),
                    ]));
                }
            }
        }
        if let Some(at) = self.data.placed.get(point, dec)? {
            return Ok(Some(at));
        }
        match affine::parameters(self, point, dec)? {
            affine::Preimage::Point(at) => return Ok(Some(at)),
            affine::Preimage::Absent => return Ok(None),
            affine::Preimage::Unsupported => {}
        }
        // A turned profile gives its preimages one parameter at a time.
        if let [span] = self.data.spans.as_slice()
            && let Some((eliminant, axis)) = turned_eliminant(self.carrier(), span, point)
            && !eliminant.is_zero(dec)?
        {
            math::validate_point(point, dec)?;
            let equations = projected(span, point, &self.data.projection);
            for at in roots_over(&equations, &span.domain, &eliminant, axis, dec)? {
                let actual = self.point_at(&at, dec)?;
                if exact_sign(&actual.minus(point).norm_squared(), dec)? == Sign::Zero {
                    return Ok(Some(at));
                }
            }
            return Ok(None);
        }
        let Some(at) = self.projected_parameter(point, dec)? else {
            return Ok(None);
        };
        let actual = self.point_at(&at, dec)?;
        Ok((exact_sign(&actual.minus(point).norm_squared(), dec)? == Sign::Zero).then_some(at))
    }

    /// Natural chart normal at a genuine finite point. At a crease, incompatible
    /// one-sided normals refuse rather than choosing an arbitrary knot branch.
    #[cfg_attr(feature = "work-span", track_caller)]
    pub fn normal_at(&self, point: &Point3, dec: &mut Decider) -> Result<Vector3, Refusal> {
        let at = self
            .parameters_at(point, dec)?
            .ok_or_else(|| domain_error("normal point is not on the finite patch"))?;
        self.normal_at_parameters(&at, dec)
    }

    /// Natural chart normal at parameters already known to lie in the
    /// patch's domain, with the same refusal at a crease.
    pub fn normal_at_parameters(
        &self,
        at: &[Real; 2],
        dec: &mut Decider,
    ) -> Result<Vector3, Refusal> {
        let mut normal: Option<Vector3> = None;
        for span in &self.data.spans {
            if !contains(&span.domain, at, dec)? {
                continue;
            }
            let [u, v] = span.derivatives(at);
            let next = u.cross(&v);
            if let Some(previous) = &normal {
                if exact_sign(&previous.cross(&next).norm_squared(), dec)? != Sign::Zero
                    || exact_sign(&previous.dot(&next), dec)? != Sign::Positive
                {
                    return Err(domain_error(
                        "the finite knot join has incompatible one-sided normals",
                    ));
                }
            } else {
                normal = Some(next);
            }
        }
        normal.ok_or_else(|| domain_error("normal has no finite span"))
    }

    /// Oriented side only over the checked finite projection image. An outside
    /// projection has no side and returns a domain refusal, not a global sign.
    #[cfg_attr(feature = "work-span", track_caller)]
    pub fn side_at(&self, point: &Point3, dec: &mut Decider) -> Result<Sign, Refusal> {
        let at = self.projected_parameter(point, dec)?.ok_or_else(|| {
            domain_error("the side point lies outside the finite projection image")
        })?;
        let actual = self.point_at(&at, dec)?;
        let normal = self.data.projection[0].cross(&self.data.projection[1]);
        exact_sign(&point.minus(&actual).dot(&normal), dec)
    }

    /// Complete transverse intersections of a whole line with every finite span.
    /// Eliminant candidates are checked in the original equations. Tangencies
    /// and contained curve families retain a refusal, never a false miss.
    pub fn line_hits(
        &self,
        origin: &Point3,
        direction: &Vector3,
        dec: &mut Decider,
    ) -> Result<Vec<Point3>, Refusal> {
        let mut hits: Vec<(Real, Point3)> = Vec::new();
        self.visit_line_roots(origin, direction, dec, |station, point, at, _, dec| {
            // The hit was solved in this patch's parameters: a later preimage
            // of the very point needs no solve.
            self.data.placed.keep(&point, &at, dec);
            let mut index = hits.len();
            for (i, (previous, _)) in hits.iter().enumerate() {
                match exact_sign(&(&station - previous), dec)? {
                    Sign::Negative => {
                        index = i;
                        break;
                    }
                    Sign::Zero => return Ok(()),
                    Sign::Positive => (),
                }
            }
            hits.insert(index, (station, point));
            Ok(())
        })?;
        Ok(hits.into_iter().map(|(_, point)| point).collect())
    }

    /// Keep the source preimage and one-sided normal until the caller has
    /// checked incidence. A root on a span boundary can be visited twice.
    pub(crate) fn visit_line_roots(
        &self,
        origin: &Point3,
        direction: &Vector3,
        dec: &mut Decider,
        mut visit: impl FnMut(Real, Point3, [Real; 2], Vector3, &mut Decider) -> Result<(), Refusal>,
    ) -> Result<(), Refusal> {
        math::validate_point(origin, dec)?;
        math::validate_vector(direction, dec)?;
        let coordinates = [&direction.x, &direction.y, &direction.z];
        let mut pivot = None;
        for (axis, value) in coordinates.iter().enumerate() {
            if exact_sign(value, dec)? != Sign::Zero {
                pivot = Some(axis);
                break;
            }
        }
        let pivot = pivot.ok_or_else(|| domain_error("a line direction must be nonzero"))?;
        let others = [[1, 2], [0, 2], [0, 1]][pivot];
        let values = [&origin.x, &origin.y, &origin.z];
        for span in &self.data.spans {
            let residuals: [RealPoly; 3] = std::array::from_fn(|i| {
                &span.coordinates[i] - &span.coordinates[3].scale(values[i])
            });
            let equations = std::array::from_fn(|i| {
                &residuals[others[i]].scale(coordinates[pivot])
                    - &residuals[pivot].scale(coordinates[others[i]])
            });
            for at in roots(&equations, &span.domain, dec)? {
                let point = span.point(&at);
                let [u, v] = span.derivatives(&at);
                let normal = u.cross(&v);
                if exact_sign(&normal.dot(direction), dec)? == Sign::Zero {
                    return Err(unproven("the line is tangent to the finite rational patch"));
                }
                let xyz = [&point.x, &point.y, &point.z];
                let station = &(xyz[pivot] - values[pivot]) / coordinates[pivot];
                let expected = origin.plus(&direction.scaled(&station));
                if exact_sign(&expected.minus(&point).norm_squared(), dec)? != Sign::Zero {
                    return Err(unproven(
                        "a projected line root failed its original three-dimensional equations",
                    ));
                }
                visit(station, point, at, normal, dec)?;
            }
        }
        Ok(())
    }

    /// Conservative parameter cover of every preimage of a spatial box. A cover
    /// is not incidence. `None` proves the whole finite patch misses the box.
    pub fn parameters_of_box(
        &self,
        point: &[Ball; 3],
        dec: &Decider,
    ) -> Result<Option<[Ball; 2]>, Refusal> {
        let bits = point.iter().map(Ball::precision).max().unwrap_or(1);
        if bits > dec.policy().max_precision_bits {
            return Err(unproven("inverse box precision exceeds caller policy"));
        }
        let mut pending: Vec<_> = self
            .data
            .spans
            .iter()
            .map(|span| (span.domain.clone(), 0u32))
            .collect();
        let mut cover: Option<Domain> = None;
        let mut visited = 0usize;
        while let Some((cell, depth)) = pending.pop() {
            dec.check_deadline()?;
            visited += 1;
            let image =
                self.carrier()
                    .evaluate_box(cell[0].each_ref(), cell[1].each_ref(), bits, dec)?;
            if (0..3).any(|i| image[i].hi() < point[i].lo() || image[i].lo() > point[i].hi()) {
                continue;
            }
            if depth >= 12 || visited >= MAX_PROOF_CELLS {
                match &mut cover {
                    Some(cover) => {
                        for axis in 0..2 {
                            cover[axis][0] = cover[axis][0].clone().min(cell[axis][0].clone());
                            cover[axis][1] = cover[axis][1].clone().max(cell[axis][1].clone());
                        }
                    }
                    None => cover = Some(cell),
                }
            } else {
                let [low, high] = split(&cell, &self.data.widths);
                pending.push((high, depth + 1));
                pending.push((low, depth + 1));
            }
        }
        Ok(cover.map(|cover| box_balls(&cover, bits)))
    }
}
