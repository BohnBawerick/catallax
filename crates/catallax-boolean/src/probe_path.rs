//! A probe is adjacent to a boundary arc only after its whole chart path
//! is certified free of other boundary arcs; displacement alone proves nothing.

use crate::geometry::{equation_is_source_contact, natural_ends, on_arc, r, sign, unit};
use catallax_numbers::{
    Decider, FactKind, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign,
};
use catallax_shapes::{
    Circle, Curve, CurveId, Cylinder, GeomKey, Line, Point3, PointId, Rotation, Surface, SurfaceId,
    Vector3,
};
use catallax_topology::{EdgeId, Model};

mod bezier;
pub(crate) use bezier::ends_search;
mod chart;
pub(crate) use chart::{ChartProbe, order_starts, probe as chart_probe};
mod spline;
pub(crate) use spline::probe as spline_probe;

fn coefficient_sign(x: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    if x.approx().sign().is_none() && x.rational_ref().is_none() {
        // Refining a formally zero shared expression cannot separate its sign.
        // Establish its domain and try that bounded identity before requesting
        // a tiny interval. Failure to reduce leaves both existing filters intact.
        if let Some(value) = dec.rational_identity(x)? {
            return Ok(value.sign());
        }
        // Refine toward the pre-elimination target width, but stop at the
        // first working precision whose ball excludes zero: a separated sign
        // needs no narrower ball. This is a filter; a ball containing zero
        // proves nothing.
        let coarse_width = Rational::from_f64_exact(x.approx().width());
        let bits = dec.policy().max_precision_bits.min(256);
        let mut width = Rational::one().mul_pow2(-i64::from(bits));
        if let Some(coarse_width) = &coarse_width {
            width = width.max(coarse_width.mul_pow2(-i64::from(bits.saturating_sub(64))));
        }
        if let Some(value) = dec.enclose_sign(x, &width)?.sign() {
            return Ok(match value {
                StrictSign::Negative => Sign::Negative,
                StrictSign::Positive => Sign::Positive,
            });
        }
    }
    sign(x, dec, "boolean.imprint-ambiguous")
}

#[derive(Clone)]
struct P(Vec<Real>);
impl P {
    fn constant(x: Real) -> Self {
        Self(vec![x])
    }
    fn line(a: Real, b: Real) -> Self {
        Self(vec![a.clone(), b - a])
    }
    fn coefficient(&self, i: usize) -> Real {
        self.0.get(i).cloned().unwrap_or_else(Real::zero)
    }
    fn add(&self, b: &Self) -> Self {
        Self(
            (0..self.0.len().max(b.0.len()))
                .map(|i| self.coefficient(i) + b.coefficient(i))
                .collect(),
        )
    }
    fn neg(&self) -> Self {
        Self(self.0.iter().map(|v| -v).collect())
    }
    fn sub(&self, b: &Self) -> Self {
        self.add(&b.neg())
    }
    fn scale(&self, k: Real) -> Self {
        Self(self.0.iter().map(|x| x * &k).collect())
    }
    fn mul(&self, b: &Self) -> Self {
        let mut result = vec![Real::zero(); self.0.len() + b.0.len() - 1];
        for (i, x) in self.0.iter().enumerate() {
            for (j, y) in b.0.iter().enumerate() {
                result[i + j] = &result[i + j] + &(x * y);
            }
        }
        Self(result)
    }
    fn pow(&self, n: u32) -> Self {
        (0..n).fold(Self::constant(Real::one()), |p, _| p.mul(self))
    }
    fn excludes_zero(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        let mut first = 0;
        let expected = loop {
            let Some(coefficient) = self.0.get(first) else {
                return Ok(false);
            };
            let value = coefficient_sign(coefficient, dec)?;
            if value != Sign::Zero {
                break value;
            }
            first += 1;
        };
        // Factor the permitted contact at t=0. On [0,1], Bernstein basis
        // functions are nonnegative. Coefficients of one weak sign, with
        // strict endpoint coefficients, therefore exclude every later hit.
        // This avoids repeatedly enclosing a deep expression tree merely
        // to prove a low-degree polynomial has a sign.
        let coefficients = &self.0[first..];
        let degree = coefficients.len() - 1;
        // Each Bernstein coefficient's sign is its own proof; workers prove
        // later ones ahead.
        #[cfg(feature = "work-span")]
        let span_tasks = catallax_numbers::work_span::search("Bernstein signs");
        let mut ahead = catallax_numbers::run_ahead!(dec, degree);
        for k in 1..=degree {
            #[cfg(feature = "work-span")]
            let _span_task = span_tasks.task();
            ahead.at(k - 1, || {
                let coefficients = coefficients.to_vec();
                move |index: usize, dec: &mut Decider| {
                    let _ = coefficient_sign(&bernstein(&coefficients, index + 1), dec);
                }
            });
            let value = coefficient_sign(&bernstein(coefficients, k), dec)?;
            if value != expected && (value != Sign::Zero || k == degree) {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

/// Bernstein coefficient `k` of the polynomial with these power coefficients.
fn bernstein(coefficients: &[Real], k: usize) -> Real {
    let degree = coefficients.len() - 1;
    let mut value = coefficients[0].clone();
    let mut ratio = Rational::one();
    for (i, coefficient) in coefficients.iter().enumerate().take(k + 1).skip(1) {
        // C(k,i)/C(degree,i); the identity applies at every path degree.
        ratio = ratio * (r((k + 1 - i) as i64) / r((degree + 1 - i) as i64));
        value = &value + &(coefficient * &Real::from(ratio.clone()));
    }
    value
}

#[derive(Clone)]
enum BarrierPolynomial {
    Power(P),
    Bernstein([Real; 3]),
}

impl BarrierPolynomial {
    fn coefficients(&self) -> &[Real] {
        match self {
            Self::Power(polynomial) => &polynomial.0,
            Self::Bernstein(coefficients) => coefficients,
        }
    }

    fn is_zero(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        for coefficient in self.coefficients() {
            if coefficient_sign(coefficient, dec)? != Sign::Zero {
                return Ok(false);
            }
        }
        Ok(true)
    }

    fn excludes_zero(&self, dec: &mut Decider) -> Result<bool, Refusal> {
        match self {
            Self::Power(polynomial) => polynomial.excludes_zero(dec),
            Self::Bernstein(coefficients) => {
                let mut expected = Sign::Zero;
                for (index, coefficient) in coefficients.iter().enumerate() {
                    let value = coefficient_sign(coefficient, dec)?;
                    if expected == Sign::Zero {
                        // Leading zero controls factor a permitted source contact.
                        expected = value;
                    } else if value != expected
                        && (value != Sign::Zero || index == coefficients.len() - 1)
                    {
                        return Ok(false);
                    }
                }
                Ok(expected != Sign::Zero)
            }
        }
    }
}

#[derive(Clone)]
struct CylindricalPath {
    angle: P,
    reference: Vector3,
}

fn cylinder_generator(
    model: &Model,
    surface_id: SurfaceId,
    cylinder: &Cylinder,
    curve_id: CurveId,
    dec: &mut Decider,
) -> Result<Option<Line>, Refusal> {
    match model.geom().curve(curve_id) {
        Curve::Line(line)
            if model.geom().facts().holds(
                FactKind::Incident,
                GeomKey::Curve(curve_id),
                GeomKey::Surface(surface_id),
            ) =>
        {
            Ok(Some(line.clone()))
        }
        Curve::Intersection(section) => {
            for index in 0..2 {
                let support = section.surfaces[index];
                if support != surface_id
                    && !model.geom().facts().holds(
                        FactKind::Coincident,
                        GeomKey::Surface(support),
                        GeomKey::Surface(surface_id),
                    )
                {
                    continue;
                }
                let other =
                    crate::geometry::chart(model.geom().surface(section.surfaces[1 - index]));
                match &*other {
                    Surface::Plane(plane) => match dec.sign(&plane.normal.dot(&cylinder.axis)) {
                        Outcome::ProvenCoincident(_) => {}
                        Outcome::Refused(error) => return Err(error),
                        _ => return Ok(None),
                    },
                    Surface::Cylinder(other) => {
                        let parallel = other.axis.cross(&cylinder.axis).norm_squared();
                        if parallel.approx().sign().is_some() {
                            return Ok(None);
                        }
                        match dec.sign(&parallel) {
                            Outcome::ProvenCoincident(_) => {}
                            Outcome::Refused(error) => return Err(error),
                            _ => return Ok(None),
                        }
                        let offset = other.origin.minus(&cylinder.origin);
                        match dec.sign(&offset.cross(&cylinder.axis).norm_squared()) {
                            Outcome::Proven(StrictSign::Positive) => {}
                            Outcome::Refused(error) => return Err(error),
                            _ => return Ok(None),
                        }
                    }
                    _ => return Ok(None),
                }
                // The radial sections meet in isolated points. This witness
                // selects one generator along the supports' common axis.
                return Ok(Some(Line {
                    origin: model.geom().position(section.witness),
                    dir: cylinder.axis.clone(),
                }));
            }
            Ok(None)
        }
        _ => Ok(None),
    }
}

impl CylindricalPath {
    // Incidence and parallel direction make the line a complete generator.
    // Its stereographic coordinate is constant, so one linear exclusion suffices.
    fn clears_generator(
        &self,
        cylinder: &Cylinder,
        line: &Line,
        source_contact: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        match dec.sign(&line.dir.cross(&cylinder.axis).norm_squared()) {
            Outcome::ProvenCoincident(_) => {}
            Outcome::Refused(error) => return Err(error),
            _ => return Ok(false),
        }
        let tangent = cylinder.axis.cross(&self.reference);
        let squared = self.reference.norm_squared();
        let displacement = line.origin.minus(&cylinder.origin);
        let denominator = &squared + &displacement.dot(&self.reference);
        match dec.sign(&denominator) {
            // A finite chart path cannot reach its omitted generator.
            Outcome::ProvenCoincident(_) => return Ok(true),
            Outcome::Proven(_) => {}
            Outcome::Refused(error) => return Err(error),
            Outcome::NotExact(_) => return Ok(false),
        }
        let level =
            (displacement.dot(&tangent) / denominator) * (&squared / &tangent.norm_squared());
        let mut separation = self.angle.sub(&P::constant(level));
        if source_contact {
            separation.0[0] = Real::zero();
        }
        separation.excludes_zero(dec)
    }
}

#[derive(Clone)]
struct Path {
    numerators: [P; 3],
    denominator: P,
    axial: Option<P>,
    cylindrical: Option<CylindricalPath>,
}
fn vector(v: &Vector3) -> [&Real; 3] {
    [&v.x, &v.y, &v.z]
}
fn point(p: &Point3) -> [&Real; 3] {
    [&p.x, &p.y, &p.z]
}
fn linear_map(origin: &Point3, terms: &[(&Vector3, P)], denominator: P) -> Path {
    let o = point(origin);
    let numerators = std::array::from_fn(|i| {
        terms
            .iter()
            .fold(denominator.scale(o[i].clone()), |p, (v, t)| {
                p.add(&t.scale(vector(v)[i].clone()))
            })
    });
    Path {
        numerators,
        denominator,
        axial: None,
        cylindrical: None,
    }
}
fn parameter(point: &Point3, origin: &Point3, direction: &Vector3) -> Real {
    point.minus(origin).dot(direction) / direction.norm_squared()
}

fn paths(
    surface: &Surface,
    p: &Point3,
    q: &Point3,
    dec: &mut Decider,
) -> Result<Vec<Path>, Refusal> {
    let one = P::constant(Real::one());
    let result = match surface {
        Surface::Plane(s) => {
            let u = s.ref_dir.clone();
            let v = s.normal.cross(&u);
            let a = P::line(parameter(p, &s.origin, &u), parameter(q, &s.origin, &u));
            let b = P::line(parameter(p, &s.origin, &v), parameter(q, &s.origin, &v));
            vec![linear_map(&s.origin, &[(&u, a), (&v, b)], one)]
        }
        Surface::Sphere(s) => {
            let mut result = Vec::new();
            for k in 0..3 {
                let rotation = Rotation::from_quaternion(r(1), r(k), r(k * k), r(k * k * k))?;
                let u = rotation.apply(&unit(0));
                let v = rotation.apply(&unit(1));
                let pole = rotation.apply(&unit(2));
                let coordinates =
                    |point: &Point3, dec: &mut Decider| -> Result<Option<(Real, Real)>, Refusal> {
                        let d = point.minus(&s.center);
                        let denominator = &s.radius - &d.dot(&pole);
                        if sign(&denominator, dec, "boolean.imprint-ambiguous")? == Sign::Zero {
                            return Ok(None);
                        }
                        Ok(Some((&d.dot(&u) / &denominator, &d.dot(&v) / &denominator)))
                    };
                let (Some((a, b)), Some((c, d))) = (coordinates(p, dec)?, coordinates(q, dec)?)
                else {
                    continue;
                };
                let a = P::line(a, c);
                let b = P::line(b, d);
                let norm = a.mul(&a).add(&b.mul(&b));
                let denominator = one.add(&norm);
                let rr = s.radius.clone();
                result.push(linear_map(
                    &s.center,
                    &[
                        (&u, a.scale(Real::from_i64(2) * rr.clone())),
                        (&v, b.scale(Real::from_i64(2) * rr.clone())),
                        (&pole, norm.sub(&one).scale(rr)),
                    ],
                    denominator,
                ));
            }
            result
        }
        Surface::Cylinder(s) => {
            let base = s.radial_reference();
            let mut result = Vec::new();
            for b in [base.clone(), base.scaled(&Real::from_i64(-1))] {
                let v = s.axis.cross(&b);
                let rr = b.norm_squared();
                let vv = v.norm_squared();
                let coordinates =
                    |point: &Point3, dec: &mut Decider| -> Result<Option<(Real, Real)>, Refusal> {
                        let d = point.minus(&s.origin);
                        let denominator = &rr + &d.dot(&b);
                        if sign(&denominator, dec, "boolean.imprint-ambiguous")? == Sign::Zero {
                            return Ok(None);
                        }
                        Ok(Some((
                            &d.dot(&v) / &denominator * (&rr / &vv),
                            parameter(point, &s.origin, &s.axis),
                        )))
                    };
                let (Some((a, h)), Some((c, j))) = (coordinates(p, dec)?, coordinates(q, dec)?)
                else {
                    continue;
                };
                let a = P::line(a, c);
                let h = P::line(h, j);
                let square = a.mul(&a).scale(vv);
                let denominator = P::constant(rr.clone()).add(&square);
                let radial = P::constant(rr.clone()).sub(&square);
                let cross = a.scale(rr * Real::from_i64(2));
                let mut path = linear_map(
                    &s.origin,
                    &[(&b, radial), (&v, cross), (&s.axis, h.mul(&denominator))],
                    denominator,
                );
                path.axial = Some(h);
                path.cylindrical = Some(CylindricalPath {
                    angle: a,
                    reference: b,
                });
                result.push(path);
            }
            result
        }
        Surface::Cone(s) => {
            let [u, v, axis] = crate::points::cone_frame(s);
            let coordinates = |point: &Point3| {
                let d = point.minus(&s.apex);
                [d.dot(&u), d.dot(&v), d.dot(&axis)]
            };
            let a = coordinates(p);
            let b = coordinates(q);
            if sign(&a[2], dec, "boolean.imprint-ambiguous")? != Sign::Positive
                || sign(&b[2], dec, "boolean.imprint-ambiguous")? != Sign::Positive
            {
                return Ok(Vec::new());
            }
            let radius_a = &s.slope * &a[2];
            let radius_b = &s.slope * &b[2];
            let h = P::line(a[2].clone(), b[2].clone());
            let mut result = Vec::new();
            for side in [1, -1] {
                let (Some(from), Some(to)) = (
                    crate::points::stereographic(&a[0], &a[1], &radius_a, side, dec)?,
                    crate::points::stereographic(&b[0], &b[1], &radius_b, side, dec)?,
                ) else {
                    continue;
                };
                let angular = P::line(from, to);
                let square = angular.mul(&angular);
                let denominator = one.add(&square);
                let radial = h.mul(&one.sub(&square)).scale(s.slope.clone());
                let cross = h.mul(&angular).scale(&Real::from_i64(2) * &s.slope);
                let mut path = linear_map(
                    &s.apex,
                    &[
                        (&u.scaled(&Real::from_i64(side)), radial),
                        (&v.scaled(&Real::from_i64(side)), cross),
                        (&axis, h.mul(&denominator)),
                    ],
                    denominator,
                );
                path.axial = Some(h.clone());
                result.push(path);
            }
            result
        }
        Surface::EllipticCylinder(s) => {
            let first = s
                .major_dir
                .scaled(&(&Real::one() / &crate::points::root(&s.major_dir.norm_squared())));
            let axis = s
                .axis
                .scaled(&(&Real::one() / &crate::points::root(&s.axis.norm_squared())));
            let second = axis.cross(&first);
            let major = crate::points::root(&s.major_sq);
            let minor = crate::points::root(&s.minor_sq);
            let mut result = Vec::new();
            for sense in [1, -1] {
                let first = first.scaled(&Real::from_i64(sense));
                let second = second.scaled(&Real::from_i64(sense));
                let coordinates =
                    |point: &Point3, dec: &mut Decider| -> Result<Option<(Real, Real)>, Refusal> {
                        let d = point.minus(&s.origin);
                        let denominator = &Real::one() + &(&d.dot(&first) / &major);
                        if sign(&denominator, dec, "boolean.imprint-ambiguous")? == Sign::Zero {
                            return Ok(None);
                        }
                        Ok(Some((
                            (&d.dot(&second) / &minor) / denominator,
                            parameter(point, &s.origin, &s.axis),
                        )))
                    };
                let (Some((a, h)), Some((c, j))) = (coordinates(p, dec)?, coordinates(q, dec)?)
                else {
                    continue;
                };
                let t = P::line(a, c);
                let h = P::line(h, j);
                let square = t.mul(&t);
                let denominator = one.add(&square);
                result.push(linear_map(
                    &s.origin,
                    &[
                        (&first, one.sub(&square).scale(major.clone())),
                        (&second, t.scale(Real::from_i64(2) * minor.clone())),
                        (&s.axis, h.mul(&denominator)),
                    ],
                    denominator,
                ));
            }
            result
        }
        Surface::Torus(s) => {
            let Some([u, v, axis]) = crate::points::analytic_frame(&s.axis, &s.ref_dir) else {
                return Ok(Vec::new());
            };
            let coordinates = |point: &Point3| {
                let d = point.minus(&s.center);
                let x = d.dot(&u);
                let y = d.dot(&v);
                let radius = (x.square() + y.square()).sqrt();
                [x, y, d.dot(&axis), radius]
            };
            let a = coordinates(p);
            let b = coordinates(q);
            let major = &s.major;
            let minor = &s.minor;
            let tube_a = &a[3] - major;
            let tube_b = &b[3] - major;
            let mut result = Vec::new();
            for radial_side in [1, -1] {
                let (Some(from), Some(to)) = (
                    crate::points::stereographic(&a[0], &a[1], &a[3], radial_side, dec)?,
                    crate::points::stereographic(&b[0], &b[1], &b[3], radial_side, dec)?,
                ) else {
                    continue;
                };
                let angular = P::line(from, to);
                let square = angular.mul(&angular);
                let du = one.add(&square);
                let cos_u = one.sub(&square);
                let sin_u = angular.scale(Real::from_i64(2));
                for tube_side in [1, -1] {
                    let (Some(from), Some(to)) = (
                        crate::points::stereographic(&tube_a, &a[2], minor, tube_side, dec)?,
                        crate::points::stereographic(&tube_b, &b[2], minor, tube_side, dec)?,
                    ) else {
                        continue;
                    };
                    let tube = P::line(from, to);
                    let square = tube.mul(&tube);
                    let dv = one.add(&square);
                    let signed_minor = &Real::from_i64(tube_side) * minor;
                    let radius = dv
                        .scale(major.clone())
                        .add(&one.sub(&square).scale(signed_minor.clone()));
                    let height = tube.scale(Real::from_i64(2) * signed_minor).mul(&du);
                    result.push(linear_map(
                        &s.center,
                        &[
                            (&u.scaled(&Real::from_i64(radial_side)), radius.mul(&cos_u)),
                            (&v.scaled(&Real::from_i64(radial_side)), radius.mul(&sin_u)),
                            (&axis, height),
                        ],
                        du.mul(&dv),
                    ));
                }
            }
            result
        }
        _ => Vec::new(),
    };
    Ok(result)
}

/// Whether a closed parameter rectangle holds the parameters.
fn holds(domain: &[[Rational; 2]; 2], at: &[Real; 2], dec: &mut Decider) -> Result<bool, Refusal> {
    for (value, [lo, hi]) in at.iter().zip(domain) {
        for margin in [
            value - &Real::from(lo.clone()),
            &Real::from(hi.clone()) - value,
        ] {
            if sign(&margin, dec, "boolean.imprint-ambiguous")? == Sign::Negative {
                return Ok(false);
            }
        }
    }
    Ok(true)
}

/// A path coordinate as a polynomial in the path parameter.
fn univariate(polynomial: &P) -> RealPoly {
    RealPoly::from_terms(
        1,
        polynomial
            .0
            .iter()
            .enumerate()
            .map(|(power, coefficient)| {
                (
                    vec![u32::try_from(power).expect("a path has a small degree")],
                    coefficient.clone(),
                )
            })
            .collect(),
    )
}

/// Power coefficients of a polynomial in the path parameter.
fn power(polynomial: &RealPoly) -> P {
    let mut coefficients = Vec::new();
    for (monomial, coefficient) in polynomial.terms() {
        let index = usize::try_from(monomial.exponents()[0]).expect("a path has a small degree");
        if coefficients.len() <= index {
            coefficients.resize(index + 1, Real::zero());
        }
        coefficients[index] = &coefficients[index] + &coefficient;
    }
    if coefficients.is_empty() {
        coefficients.push(Real::zero());
    }
    P(coefficients)
}

fn numerator(equation: &RealPoly, path: &Path, dec: &mut Decider) -> Result<P, Refusal> {
    let degree = equation.total_degree(dec)?.unwrap_or(0);
    let mut sum = P::constant(Real::zero());
    for (monomial, coefficient) in equation.terms() {
        let zero = if let Some(value) = coefficient.rational_ref() {
            value.is_zero()
        } else {
            coefficient_sign(&coefficient, dec)? == Sign::Zero
        };
        if zero {
            continue;
        }
        let mut term = P::constant(coefficient);
        for (i, &power) in monomial.exponents().iter().enumerate() {
            term = term.mul(&path.numerators[i].pow(power));
        }
        term = term.mul(&path.denominator.pow(degree - monomial.degree()));
        sum = sum.add(&term);
    }
    Ok(sum)
}

/// Restrict a quadric to p + t(q-p), using the proven contact f(p) = 0.
fn straight_contact(equation: &RealPoly, p: &Point3, q: &Point3, degree: u32) -> P {
    let q = [q.x.clone(), q.y.clone(), q.z.clone()];
    let end = equation.eval_real(&q);
    if degree < 2 {
        return P(vec![Real::zero(), end]);
    }
    // f(t) = t*c1 + t²*(f(q)-c1), where
    // c1 = grad(f)(q)·p + 2*f(q) - grad(f)(q)·q.
    // Every coefficient is affine in p; no p_i*p_j needs reconstruction.
    let gradient: [Real; 3] = std::array::from_fn(|i| equation.partial(i).eval_real(&q));
    let constant = &end * &Real::from_i64(2)
        - gradient
            .iter()
            .zip(&q)
            .fold(Real::zero(), |sum, (g, x)| &sum + &(g * x));
    let first = gradient
        .into_iter()
        .zip([&p.x, &p.y, &p.z])
        .fold(constant, |sum, (g, x)| &sum + &(x * &g));
    P(vec![Real::zero(), first.clone(), end - first])
}

/// Restrict a circle's sphere equation to a straight path from another circle.
/// Subtracting the source sphere eliminates every quadratic source coordinate.
fn straight_circles(
    source: &Circle,
    barrier: &Circle,
    p: &Point3,
    q: &Point3,
) -> BarrierPolynomial {
    let shift = source.center.minus(&barrier.center);
    let start = Real::from_i64(2) * shift.dot(&p.minus(&source.center))
        + shift.norm_squared()
        + (&source.radius_sq - &barrier.radius_sq);
    let end_offset = q.minus(&barrier.center);
    let end = &end_offset.norm_squared() - &barrier.radius_sq;
    let middle = &end_offset.dot(&p.minus(&barrier.center)) - &barrier.radius_sq;
    BarrierPolynomial::Bernstein([start, middle, end])
}

/// The source curve's stored equations. A patch section has none; a barrier
/// check against it uses its patches.
fn source_curve_equations(model: &Model, source_curve: CurveId) -> Result<&[RealPoly], Refusal> {
    match model.geom().curve_equations(source_curve) {
        Some(equations) => Ok(equations),
        None if matches!(model.geom().curve(source_curve), Curve::PatchSection(_)) => Ok(&[]),
        None => Err(catallax_numbers::Refusal::new(
            "boolean.parametric-query",
            "curve equation unavailable; this boolean path needs a finite parametric solver",
        )),
    }
}

/// The source position is an exact arc probe on the supplied source curve.
pub(crate) fn adjacent(
    model: &Model,
    surface_id: SurfaceId,
    source: (PointId, &Point3, CurveId),
    q: &Point3,
    left: &Vector3,
    barriers: &mut [EdgeId],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if let Some(clear) = bezier::adjacent(model, surface_id, source, q, left, barriers, dec)? {
        return Ok(clear);
    }
    let (source, p, source_curve) = source;
    let surface = &*crate::geometry::chart(model.geom().surface(surface_id));
    let carrier = surface.implicit().ok_or_else(|| {
        catallax_numbers::Refusal::new(
            "boolean.parametric-query",
            "surface equation unavailable; this boolean path needs a finite parametric solver",
        )
    })?;
    let opposite_carrier = -&carrier;
    let source_equations = source_curve_equations(model, source_curve)?;
    // A plane's chart interpolation is the straight segment exactly when
    // both endpoints lie on the carrier. The source arc supplies its proof.
    let straight = matches!(surface, Surface::Plane(_))
        && source_equations
            .iter()
            .any(|e| e.same_definition(&carrier) || e.same_definition(&opposite_carrier))
        && sign(
            &carrier.eval_real(&[q.x.clone(), q.y.clone(), q.z.clone()]),
            dec,
            "boolean.imprint-ambiguous",
        )? == Sign::Zero;
    for path in paths(surface, p, q, dec)? {
        let d0 = path.denominator.coefficient(0);
        let d1 = path.denominator.coefficient(1);
        let derivatives: [Real; 3] = std::array::from_fn(|i| {
            path.numerators[i].coefficient(1) * d0.clone()
                - path.numerators[i].coefficient(0) * d1.clone()
        });
        let [x, y, z] = derivatives;
        if sign(
            &left.dot(&Vector3::new(x, y, z)),
            dec,
            "boolean.imprint-ambiguous",
        )? != Sign::Positive
        {
            continue;
        }
        // Clearance is a conjunction over barriers, so their order changes
        // only cost. A blocking barrier moves first: nearby probes from the
        // same source usually meet it again.
        let clearance = Clearance {
            model,
            surface_id,
            surface,
            carrier: &carrier,
            opposite_carrier: &opposite_carrier,
            source,
            p,
            q,
            source_curve,
            source_equations,
            straight,
            path: &path,
        };
        let mut blocked = None;
        // A barrier's clearance is a value of what every thread shares, so
        // other threads compute later barriers whole and this one adopts
        // them in order.
        #[cfg(feature = "work-span")]
        let span_tasks = catallax_numbers::work_span::search("probe barriers");
        let mut ahead = catallax_numbers::values_ahead!(dec, barriers.len());
        for (index, &edge_id) in barriers.iter().enumerate() {
            #[cfg(feature = "work-span")]
            let _span_task = span_tasks.task();
            let adopted = ahead.take(index, dec, || {
                let (model, surface, carrier, opposite_carrier) = (
                    model.clone(),
                    surface.clone(),
                    carrier.clone(),
                    opposite_carrier.clone(),
                );
                let (p, q, path, barriers) =
                    (p.clone(), q.clone(), path.clone(), barriers.to_vec());
                move |index: usize, dec: &mut Decider| -> Result<bool, Refusal> {
                    let source_equations = source_curve_equations(&model, source_curve)?;
                    let clearance = Clearance {
                        model: &model,
                        surface_id,
                        surface: &surface,
                        carrier: &carrier,
                        opposite_carrier: &opposite_carrier,
                        source,
                        p: &p,
                        q: &q,
                        source_curve,
                        source_equations,
                        straight,
                        path: &path,
                    };
                    clearance.clears(barriers[index], dec)
                }
            });
            let clear = match adopted {
                Some(clear) => clear,
                None => clearance.clears(edge_id, dec),
            }?;
            if !clear {
                blocked = Some(index);
                break;
            }
        }
        drop(ahead);
        #[cfg(feature = "work-span")]
        drop(span_tasks);
        match blocked {
            None => return Ok(true),
            Some(index) => barriers[..=index].rotate_right(1),
        }
    }
    Ok(false)
}

/// One chart path from an arc probe, and what its barrier checks share.
struct Clearance<'a> {
    model: &'a Model,
    surface_id: SurfaceId,
    surface: &'a Surface,
    carrier: &'a RealPoly,
    opposite_carrier: &'a RealPoly,
    source: PointId,
    p: &'a Point3,
    q: &'a Point3,
    source_curve: CurveId,
    source_equations: &'a [RealPoly],
    straight: bool,
    path: &'a Path,
}

impl Clearance<'_> {
    /// Whether the path is certified clear of the barrier edge.
    fn clears(&self, edge_id: EdgeId, dec: &mut Decider) -> Result<bool, Refusal> {
        let Clearance {
            model,
            surface_id,
            surface,
            carrier,
            opposite_carrier,
            source,
            p,
            q,
            source_curve,
            source_equations,
            straight,
            path,
        } = *self;
        let edge = model.edge(edge_id);
        let curve = model.geom().curve(edge.curve);
        // A straight path does not meet an edge whose box is clear of its own.
        // These are hardware intervals and cost no work.
        if straight
            && crate::graph::edge_box(model, edge_id).is_some_and(|bounds| {
                [(&p.x, &q.x), (&p.y, &q.y), (&p.z, &q.z)]
                    .into_iter()
                    .zip(&bounds)
                    .any(|((from, to), bounds)| {
                        let path = crate::carrier_bounds::segment_axis(from, to);
                        path.hi() < bounds.lo() || bounds.hi() < path.lo()
                    })
            })
        {
            return Ok(true);
        }
        if let (Surface::Cylinder(cylinder), Some(chart)) = (surface, &path.cylindrical)
            && let Some(line) = cylinder_generator(model, surface_id, cylinder, edge.curve, dec)?
            && chart.clears_generator(cylinder, &line, edge.curve == source_curve, dec)?
        {
            dec.note_fact_decision();
            return Ok(true);
        }
        // On a rotational carrier, a complete incident coaxial circle is
        // an axial level set. Preserve the chart's defining height rather
        // than expand its world-coordinate circle equations and rediscover
        // their cancellations. A failed exclusion proves nothing.
        if let (Some(axial), Curve::Circle(circle)) = (&path.axial, curve)
            && [FactKind::Incident, FactKind::Coaxial]
                .into_iter()
                .all(|kind| {
                    model.geom().facts().holds(
                        kind,
                        GeomKey::Curve(edge.curve),
                        GeomKey::Surface(surface_id),
                    )
                })
        {
            let height = match surface {
                Surface::Cylinder(s) => parameter(&circle.center, &s.origin, &s.axis),
                Surface::Cone(s) => {
                    let axis = &s.axis;
                    circle.center.minus(&s.apex).dot(axis)
                        / crate::points::root(&axis.norm_squared())
                }
                _ => unreachable!("only rotational paths retain axial coordinates"),
            };
            let mut separation = axial.sub(&P::constant(height));
            if edge.curve == source_curve {
                separation.0[0] = Real::zero();
            }
            if separation.excludes_zero(dec)? {
                dec.note_fact_decision();
                return Ok(true);
            }
        }
        // A section of finite patches lies on its patches, which have no
        // equation. A path that meets no span's surface, continued over its
        // whole parameter plane, after its start meets no part of the
        // section. A path from the section itself starts on the spans whose
        // closed rectangles hold the source's parameters.
        if let Curve::PatchSection(branch) = curve {
            let start = if edge.curve == source_curve
                || curve.same_definition(model.geom().curve(source_curve))
            {
                let Some(found) = branch.parameters_of(p, dec)? else {
                    return Ok(false);
                };
                Some(found)
            } else {
                None
            };
            let homogeneous = [
                univariate(&path.numerators[0]),
                univariate(&path.numerators[1]),
                univariate(&path.numerators[2]),
                univariate(&path.denominator),
            ];
            for (index, chart) in branch.charts().iter().enumerate() {
                let Some(spans) = chart.span_equations_along(&homogeneous, dec)? else {
                    return Err(catallax_numbers::Refusal::new(
                        "boolean.parametric-query",
                        "curve equation unavailable; this boolean path needs a finite parametric solver",
                    ));
                };
                for span in &spans {
                    let mut polynomial = power(&span.equation);
                    if let Some((chart, at)) = &start
                        && *chart == index
                        && holds(&span.domain, at, dec)?
                    {
                        polynomial.0[0] = Real::zero();
                    }
                    if !polynomial.excludes_zero(dec)? {
                        return Ok(false);
                    }
                }
            }
            return Ok(true);
        }
        let conic_contact = model.geom().has_conic_incidence(edge.curve, source);
        // A spline edge that is one rational conic has a plane and a quadric
        // for equations. They are formed only where none are stored.
        let conic;
        let stored = match model.geom().curve_equations(edge.curve) {
            Some(stored) => stored,
            None => {
                conic = crate::geometry::conic_equations(curve, dec)?.ok_or_else(|| catallax_numbers::Refusal::new("boolean.parametric-query", "curve equation unavailable; this boolean path needs a finite parametric solver"))?;
                conic.as_slice()
            }
        };
        let mut equations: Vec<_> = stored
            .iter()
            .enumerate()
            .map(|(index, e)| -> Result<BarrierPolynomial, Refusal> {
                let contact = equation_is_source_contact(
                    model,
                    source,
                    source_curve,
                    edge.curve,
                    index,
                    e,
                    source_equations,
                );
                let contact = if !contact && conic_contact {
                    dec.note_fact_decision();
                    true
                } else {
                    contact
                };
                // Every path parametrises this carrier, so its defining
                // equation is identically zero without reconstruction.
                let mut polynomial =
                    if e.same_definition(carrier) || e.same_definition(opposite_carrier) {
                        P::constant(Real::zero())
                    } else if straight && contact {
                        let degree = e.total_degree(dec)?.unwrap_or(0);
                        if degree <= 2 {
                            straight_contact(e, p, q, degree)
                        } else {
                            numerator(e, path, dec)?
                        }
                    } else if straight
                        && index == 1
                        && let (Curve::Circle(source), Curve::Circle(barrier)) =
                            (model.geom().curve(source_curve), curve)
                    {
                        return Ok(straight_circles(source, barrier, p, q));
                    } else {
                        numerator(e, path, dec)?
                    };
                if contact {
                    // An exact arc probe also lies on every construction-
                    // proven support of its source curve. Preserve that
                    // zero without inferring another branch's membership.
                    polynomial.0[0] = Real::zero();
                }
                Ok(BarrierPolynomial::Power(polynomial))
            })
            .collect::<Result<_, _>>()?;
        // Separation is existential. Try coefficients whose cached bounds
        // already exclude zero before asking for exact contact proofs.
        equations.sort_by_key(|p| p.coefficients().iter().all(|c| c.approx().sign().is_none()));
        let mut separated = false;
        // Each equation's exclusion is its own proof; workers try later ones
        // ahead.
        #[cfg(feature = "work-span")]
        let span_tasks = catallax_numbers::work_span::search("barrier equations");
        let mut ahead = catallax_numbers::run_ahead!(dec, equations.len());
        for (index, equation) in equations.iter().enumerate() {
            #[cfg(feature = "work-span")]
            let _span_task = span_tasks.task();
            ahead.at(index, || {
                let equations = equations.clone();
                move |index: usize, dec: &mut Decider| {
                    let _ = equations[index].excludes_zero(dec);
                }
            });
            if equation.excludes_zero(dec)? {
                separated = true;
                break;
            }
        }
        drop(ahead);
        #[cfg(feature = "work-span")]
        drop(span_tasks);
        if separated {
            return Ok(true);
        }
        let mut contained = true;
        for equation in &equations {
            if !equation.is_zero(dec)? {
                contained = false;
                break;
            }
        }
        let (from, to) = natural_ends(model, edge_id);
        if !contained
            || from.is_none()
            || on_arc(
                model,
                edge.curve,
                from,
                to,
                source,
                dec,
                "boolean.imprint-ambiguous",
            )?
        {
            return Ok(false);
        }
        for endpoint in [from, to].into_iter().flatten() {
            let position = model.geom().position(endpoint);
            let mut coordinates = [(0, position.x), (1, position.y), (2, position.z)];
            let mut avoids = false;
            let starts = [&p.x, &p.y, &p.z];
            coordinates.sort_by_key(|(axis, coordinate)| {
                let a = starts[*axis].approx();
                let b = coordinate.approx();
                !(a.hi() < b.lo() || b.hi() < a.lo())
            });
            for (axis, coordinate) in coordinates {
                if path.numerators[axis]
                    .sub(&path.denominator.scale(coordinate))
                    .excludes_zero(dec)?
                {
                    avoids = true;
                    break;
                }
            }
            if !avoids {
                return Ok(false);
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::MPoly;
    use catallax_shapes::{IntersectionCurve, Plane, PointDef, RPoint3};

    #[test]
    fn parallel_cylinder_generators_keep_the_witness_branch() {
        for quaternion in [[1, 0, 0, 0], [1, 2, 3, 4]] {
            let [w, x, y, z] = quaternion.map(r);
            let rotation = Rotation::from_quaternion(w, x, y, z).unwrap();
            let origin = RPoint3::new(r(3), r(-4), r(5)).to_real();
            let point = |x, y, z| origin.plus(&rotation.apply(&Vector3::new(x, y, z)));
            let cylinder = Cylinder {
                origin: origin.clone(),
                axis: rotation.apply(&unit(2)).scaled(&Real::from_i64(3)),
                radius_sq: Real::from_i64(4),
                ref_dir: rotation.apply(&unit(0)),
            };
            let surface = Surface::Cylinder(cylinder.clone());
            let mut dec = Decider::default();
            let chart = paths(
                &surface,
                &point(2.into(), 0.into(), 0.into()),
                &point(0.into(), 2.into(), 3.into()),
                &mut dec,
            )
            .unwrap()
            .remove(0)
            .cylindrical
            .unwrap();
            let mut model = Model::new();
            let surface_id = model.geom_mut().add_surface(surface);
            let other = model.geom_mut().add_surface(Surface::Cylinder(Cylinder {
                origin: point(2.into(), 0.into(), 11.into()),
                axis: rotation.apply(&unit(2)).scaled(&Real::from_i64(-2)),
                radius_sq: Real::from_i64(4),
                ref_dir: rotation.apply(&unit(0)),
            }));
            for (sign, clear) in [(1, false), (-1, true)] {
                let witness = point(
                    1.into(),
                    Real::from_i64(sign) * Real::from_i64(3).sqrt(),
                    7.into(),
                );
                for support in [surface_id, other] {
                    let equation = model.geom().surface(support).implicit().unwrap();
                    assert!(
                        dec.sign(&equation.eval_real(&[
                            witness.x.clone(),
                            witness.y.clone(),
                            witness.z.clone(),
                        ]))
                        .is_coincident()
                    );
                }
                let witness = model.geom_mut().add_point(PointDef::Explicit(witness));
                let curve = model
                    .geom_mut()
                    .add_curve(Curve::Intersection(IntersectionCurve {
                        surfaces: [other, surface_id],
                        witness,
                    }));
                let line = cylinder_generator(&model, surface_id, &cylinder, curve, &mut dec)
                    .unwrap()
                    .expect("parallel cylinders have a generator through this witness");
                assert_eq!(
                    chart
                        .clears_generator(&cylinder, &line, false, &mut dec)
                        .unwrap(),
                    clear
                );
            }
            for (axis, offset) in [
                (rotation.apply(&unit(0)), origin.clone()),
                (cylinder.axis.clone(), point(0.into(), 0.into(), 11.into())),
            ] {
                let other = model.geom_mut().add_surface(Surface::Cylinder(Cylinder {
                    origin: offset,
                    axis,
                    radius_sq: Real::from_i64(4),
                    ref_dir: rotation.apply(&unit(1)),
                }));
                let position = point(1.into(), Real::from_i64(3).sqrt(), 1.into());
                for support in [surface_id, other] {
                    let equation = model.geom().surface(support).implicit().unwrap();
                    assert!(
                        dec.sign(&equation.eval_real(&[
                            position.x.clone(),
                            position.y.clone(),
                            position.z.clone(),
                        ]))
                        .is_coincident()
                    );
                }
                let witness = model.geom_mut().add_point(PointDef::Explicit(position));
                let curve = model
                    .geom_mut()
                    .add_curve(Curve::Intersection(IntersectionCurve {
                        surfaces: [surface_id, other],
                        witness,
                    }));
                assert!(
                    cylinder_generator(&model, surface_id, &cylinder, curve, &mut dec)
                        .unwrap()
                        .is_none()
                );
            }
        }
    }

    #[test]
    fn cylinder_generator_clearance_keeps_crossings_endpoints_and_containment() {
        for quaternion in [[1, 0, 0, 0], [1, 2, 3, 4]] {
            let [w, x, y, z] = quaternion.map(r);
            let rotation = Rotation::from_quaternion(w, x, y, z).unwrap();
            let origin = RPoint3::new(r(3), r(-4), r(5)).to_real();
            let point = |coordinates: [Rational; 3]| {
                let [x, y, z] = coordinates.map(Real::from);
                origin.plus(&rotation.apply(&Vector3::new(x, y, z)))
            };
            let cylinder = Cylinder {
                origin: origin.clone(),
                axis: rotation.apply(&unit(2)).scaled(&Real::from_i64(3)),
                radius_sq: Real::from_i64(4),
                ref_dir: rotation.apply(&unit(0)),
            };
            let surface = Surface::Cylinder(cylinder.clone());
            let p = point([r(2), r(0), r(0)]);
            let q = point([r(0), r(2), r(3)]);
            let mut dec = Decider::default();
            let chart = paths(&surface, &p, &q, &mut dec)
                .unwrap()
                .remove(0)
                .cylindrical
                .unwrap();
            let fraction = |n| Rational::from_ratio(n, 5).unwrap();
            let mut model = Model::new();
            let surface_id = model.geom_mut().add_surface(surface.clone());
            let plane = Plane {
                origin: point([fraction(6), r(0), r(0)]),
                normal: rotation.apply(&unit(0)),
                ref_dir: rotation.apply(&unit(1)),
            };
            let plane_id = model.geom_mut().add_surface(Surface::Plane(plane));
            for (height, clear) in [(fraction(8), false), (fraction(-8), true)] {
                let witness = point([fraction(6), height, r(7)]);
                for support in [surface_id, plane_id] {
                    let equation = model.geom().surface(support).implicit().unwrap();
                    assert!(
                        dec.sign(&equation.eval_real(&[
                            witness.x.clone(),
                            witness.y.clone(),
                            witness.z.clone(),
                        ]))
                        .is_coincident()
                    );
                }
                let witness = model.geom_mut().add_point(PointDef::Explicit(witness));
                let curve = model
                    .geom_mut()
                    .add_curve(Curve::Intersection(IntersectionCurve {
                        surfaces: [plane_id, surface_id],
                        witness,
                    }));
                let line = cylinder_generator(&model, surface_id, &cylinder, curve, &mut dec)
                    .unwrap()
                    .unwrap();
                assert_eq!(
                    chart
                        .clears_generator(&cylinder, &line, false, &mut dec)
                        .unwrap(),
                    clear,
                );
            }
            let plane_id = model.geom_mut().add_surface(Surface::Plane(Plane {
                origin: origin.clone(),
                normal: rotation.apply(&unit(2)),
                ref_dir: rotation.apply(&unit(0)),
            }));
            let witness = model.geom_mut().add_point(PointDef::Explicit(p.clone()));
            let circle = model
                .geom_mut()
                .add_curve(Curve::Intersection(IntersectionCurve {
                    surfaces: [plane_id, surface_id],
                    witness,
                }));
            assert!(
                cylinder_generator(&model, surface_id, &cylinder, circle, &mut dec)
                    .unwrap()
                    .is_none()
            );
            for (radial, source_contact, clear) in [
                ([r(2), r(0)], true, true),
                ([r(-2), r(0)], false, true),
                ([r(0), r(2)], false, false),
                ([fraction(6), fraction(8)], false, false),
                ([fraction(6), fraction(-8)], false, true),
            ] {
                let [x, y] = radial;
                let line = Line {
                    origin: point([x, y, r(0)]),
                    dir: cylinder.axis.clone(),
                };
                assert_eq!(
                    chart
                        .clears_generator(&cylinder, &line, source_contact, &mut dec)
                        .unwrap(),
                    clear
                );
            }
            let line = Line {
                origin: p.clone(),
                dir: rotation.apply(&unit(0)),
            };
            assert!(
                !chart
                    .clears_generator(&cylinder, &line, false, &mut dec)
                    .unwrap()
            );
            let q = point([r(2), r(0), r(3)]);
            let chart = paths(&surface, &p, &q, &mut dec)
                .unwrap()
                .remove(0)
                .cylindrical
                .unwrap();
            let line = Line {
                origin: p,
                dir: cylinder.axis.clone(),
            };
            assert!(
                !chart
                    .clears_generator(&cylinder, &line, true, &mut dec)
                    .unwrap()
            );
        }
    }

    #[test]
    fn straight_contacts_keep_simple_double_and_contained_roots() {
        let sphere = MPoly::from_terms(
            3,
            vec![
                (vec![2, 0, 0], r(1)),
                (vec![0, 2, 0], r(1)),
                (vec![0, 0, 2], r(1)),
                (vec![0, 0, 0], r(-6)),
            ],
        );
        let cylinder = MPoly::from_terms(
            3,
            vec![
                (vec![2, 0, 0], r(1)),
                (vec![0, 2, 0], r(1)),
                (vec![1, 1, 0], r(-2)),
                (vec![0, 0, 2], r(2)),
                (vec![0, 0, 1], r(-4)),
            ],
        );
        let plane = MPoly::from_terms(3, vec![(vec![1, 0, 0], r(1)), (vec![0, 1, 0], r(-1))]);
        let sqrt2 = Real::from(r(2)).sqrt();
        let sqrt3 = Real::from(r(3)).sqrt();
        let first = &(&sqrt2 * &Real::from(r(3)))
            + &(&sqrt3 * &Real::from(Rational::from_ratio(7, 2).unwrap()))
            - Real::from(r(10));
        let cases = [
            (
                sphere,
                Point3::new(sqrt2.clone(), sqrt3, Real::from(r(1))),
                RPoint3::new(
                    Rational::from_ratio(3, 2).unwrap(),
                    Rational::from_ratio(7, 4).unwrap(),
                    r(1),
                ),
                [
                    Real::zero(),
                    first.clone(),
                    Real::from(Rational::from_ratio(5, 16).unwrap()) - first,
                ],
                true,
            ),
            (
                cylinder,
                Point3::new(sqrt2.clone(), sqrt2.clone(), Real::from(r(2))),
                RPoint3::new(r(1), r(0), r(2)),
                [Real::zero(), Real::zero(), Real::one()],
                true,
            ),
            (
                plane,
                Point3::new(sqrt2.clone(), sqrt2, Real::from(r(2))),
                RPoint3::new(r(1), r(1), r(0)),
                [Real::zero(), Real::zero(), Real::zero()],
                false,
            ),
        ];
        let mut dec = Decider::default();
        for (equation, p, q, expected, separates) in cases {
            assert!(
                dec.sign(&equation.eval_real(&[p.x.clone(), p.y.clone(), p.z.clone()]))
                    .is_coincident()
            );
            let equation = RealPoly::from(equation);
            let degree = equation.total_degree(&mut dec).unwrap().unwrap_or(0);
            let polynomial = straight_contact(&equation, &p, &q.to_real(), degree);
            for (i, expected) in expected.iter().enumerate() {
                assert!(
                    dec.sign(&(&polynomial.coefficient(i) - expected))
                        .is_coincident()
                );
            }
            assert_eq!(polynomial.excludes_zero(&mut dec).unwrap(), separates);
        }
    }

    #[test]
    fn algebraic_quadric_coefficients_keep_contact_and_interior_roots() {
        let root = Real::from_i64(2).sqrt();
        let equation = RealPoly::from_terms(
            3,
            vec![
                (vec![2, 0, 0], Real::one()),
                (vec![0, 2, 0], root.clone()),
                (vec![0, 0, 0], -(&Real::one() + &root)),
            ],
        );
        let p = Point3::new(Real::one(), Real::one(), Real::zero());
        let q = Point3::new(Real::from_i64(2), Real::zero(), Real::zero());
        let mut dec = Decider::default();
        assert!(
            dec.sign(&equation.eval_real(&[p.x.clone(), p.y.clone(), p.z.clone()]))
                .is_coincident()
        );
        let degree = equation.total_degree(&mut dec).unwrap().unwrap();
        let polynomial = straight_contact(&equation, &p, &q, degree);
        let expected = [
            Real::zero(),
            Real::from_i64(2) - &Real::from_i64(2) * &root,
            Real::one() + root,
        ];
        for (i, expected) in expected.iter().enumerate() {
            assert!(
                dec.sign(&(&polynomial.coefficient(i) - expected))
                    .is_coincident()
            );
        }
        assert!(!polynomial.excludes_zero(&mut dec).unwrap());
    }

    #[test]
    fn circle_source_reduction_keeps_crossings_tangencies_and_endpoint_hits() {
        let root2 = Real::from_i64(2).sqrt();
        let root3 = Real::from_i64(3).sqrt();
        let source = Circle {
            center: RPoint3::new(r(0), r(0), r(0)).to_real(),
            normal: unit(2),
            radius_sq: Real::from_i64(5),
            ref_dir: unit(0),
        };
        let p = Point3::new(root2.clone(), root3.clone(), Real::zero());
        let barrier = Circle {
            center: RPoint3::new(r(4), r(0), r(0)).to_real(),
            radius_sq: Real::one(),
            ..source.clone()
        };
        let tangent_barrier = Circle {
            center: Point3::new(
                &root2 + &Real::from_i64(2),
                &root3 + &Real::one(),
                Real::zero(),
            ),
            ..barrier.clone()
        };
        let mut dec = Decider::default();
        assert!(
            dec.sign(&(&p.minus(&source.center).norm_squared() - &source.radius_sq))
                .is_coincident()
        );
        for (barrier, q, clear) in [
            (&barrier, RPoint3::new(r(1), r(1), r(0)).to_real(), true),
            (&barrier, RPoint3::new(r(6), r(0), r(0)).to_real(), false),
            (&barrier, RPoint3::new(r(4), r(0), r(0)).to_real(), false),
            (&barrier, RPoint3::new(r(5), r(0), r(0)).to_real(), false),
            (
                &tangent_barrier,
                Point3::new(&root2 + &Real::one(), root3.clone(), Real::zero()),
                true,
            ),
            (
                &tangent_barrier,
                Point3::new(&root2 + &Real::from_i64(4), root3.clone(), Real::zero()),
                false,
            ),
        ] {
            assert_eq!(
                straight_circles(&source, barrier, &p, &q)
                    .excludes_zero(&mut dec)
                    .unwrap(),
                clear,
            );
        }
    }

    #[test]
    fn bernstein_clearance_keeps_source_contacts_and_later_hits() {
        let mut dec = Decider::default();
        for (coefficients, clear) in [
            ([0, 0, 2], true),
            ([0, 2, 1], true),
            ([0, -1, -2], true),
            ([1, 0, 1], true),
            ([0, 0, 0], false),
            ([0, 1, 0], false),
            ([0, 1, -1], false),
            ([1, -1, 1], false),
        ] {
            assert_eq!(
                BarrierPolynomial::Bernstein(coefficients.map(Real::from_i64))
                    .excludes_zero(&mut dec)
                    .unwrap(),
                clear,
            );
        }
    }
}
