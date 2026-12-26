//! Checked finite-curve coincidence and polynomial-extrusion section queries.

use crate::{Contact, CurveHit, CurveSurface};
use catallax_numbers::{
    Decider, FactKind, Outcome, Rational, Real, RealPoly, Refusal, Sign, StrictSign, ZeroProof,
};
use catallax_shapes::{
    BSplineCurve, BezierExtrusion, Curve, CurveId, Cylinder, EllipticCylinder, GeomKey, GeomStore,
    Meet, MeetOf, Point3, PointDef, Position, SplineSupport, Surface, SurfaceId, Vector3,
};

pub(super) mod pair;

fn sign(value: &Real, dec: &mut Decider) -> Result<Sign, Refusal> {
    if let Some(value) = value.rational_ref() {
        return Ok(value.sign());
    }
    match dec.sign(value) {
        Outcome::Proven(StrictSign::Positive) => Ok(Sign::Positive),
        Outcome::Proven(StrictSign::Negative) => Ok(Sign::Negative),
        Outcome::ProvenCoincident(p) if p.proof != ZeroProof::SeparationBound => Ok(Sign::Zero),
        Outcome::ProvenCoincident(_) => Err(Refusal::new(
            "numbers.geometric-gap-unproven",
            "a polynomial curve query needs an exact incidence decision",
        )),
        Outcome::NotExact(error) => Err(Refusal::from(error)),
        Outcome::Refused(error) => Err(error),
    }
}
fn equal(a: &Point3, b: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(sign(&a.minus(b).norm_squared(), dec)? == Sign::Zero)
}
fn polynomial(curve: &BSplineCurve, dec: &mut Decider) -> Result<bool, Refusal> {
    let n = curve.control_count();
    if !(3..=4).contains(&n) || curve.degree() + 1 != n || curve.knots().len() != 2 * n {
        return Ok(false);
    }
    if curve.knots()[..n].iter().any(|k| !k.is_zero())
        || curve.knots()[n..].iter().any(|k| *k != Rational::one())
    {
        return Ok(false);
    }
    for weight in curve.weights() {
        if sign(&(weight - &Real::one()), dec)? != Sign::Zero {
            return Ok(false);
        }
    }
    Ok(true)
}
/// A complete section of a wall: its curve, its height on the wall, and whether
/// it runs with the wall's profile.
pub(super) struct Section {
    curve: BSplineCurve,
    support: BezierExtrusion,
    height: Real,
    forward: bool,
}

impl Section {
    /// Leaves a point of the section with its wall, by its parameter here.
    fn keep(&self, point: &Point3, at: &Real, dec: &Decider) {
        let u = if self.forward {
            at.clone()
        } else {
            &Real::one() - at
        };
        self.support
            .keep_place(point, &(u, self.height.clone()), dec);
    }
}

/// One point where a section meets something else.
pub(super) struct Found {
    position: Point3,
    contact: Contact,
    /// The parameter on the section.
    at: Real,
}

// Incidence narrows the search. Matching the retained controls supplies the
// complete finite-span proof; incidence alone does not authorize the query.
fn section_data(
    geom: &GeomStore,
    id: CurveId,
    dec: &mut Decider,
) -> Result<Option<Section>, Refusal> {
    let Curve::BSpline(curve) = geom.curve(id) else {
        return Ok(None);
    };
    for fact in geom.facts().facts_about(GeomKey::Curve(id)) {
        if fact.kind != FactKind::Incident {
            continue;
        }
        let surface = match (fact.a, fact.b) {
            (GeomKey::Curve(c), GeomKey::Surface(s)) | (GeomKey::Surface(s), GeomKey::Curve(c))
                if c == id =>
            {
                s
            }
            _ => continue,
        };
        if let Surface::BSpline(SplineSupport::BezierExtrusion(support)) = geom.surface(surface)
            && let Some((height, forward)) = support.section_parameter(curve, dec)?
        {
            return Ok(Some(Section {
                curve: curve.clone(),
                support: support.clone(),
                height,
                forward,
            }));
        }
    }
    Ok(None)
}

pub(super) fn section(
    geom: &GeomStore,
    id: CurveId,
    dec: &mut Decider,
) -> Result<Option<BSplineCurve>, Refusal> {
    Ok(section_data(geom, id, dec)?.map(|section| section.curve))
}

pub(super) use pair::meetings;

fn rational_boundary(geom: &GeomStore, id: CurveId) -> Option<&BSplineCurve> {
    let Curve::BSpline(curve) = geom.curve(id) else {
        return None;
    };
    for fact in geom.facts().facts_about(GeomKey::Curve(id)) {
        if fact.kind != FactKind::Incident {
            continue;
        }
        let surface = match (fact.a, fact.b) {
            (GeomKey::Curve(c), GeomKey::Surface(s)) | (GeomKey::Surface(s), GeomKey::Curve(c))
                if c == id =>
            {
                s
            }
            _ => continue,
        };
        let Surface::BSpline(SplineSupport::RationalPatch(patch)) = geom.surface(surface) else {
            continue;
        };
        if [
            catallax_shapes::SplineBoundary::UMin,
            catallax_shapes::SplineBoundary::UMax,
            catallax_shapes::SplineBoundary::VMin,
            catallax_shapes::SplineBoundary::VMax,
        ]
        .into_iter()
        .any(|side| curve.is_boundary_of(patch.carrier(), side))
        {
            return Some(curve);
        }
    }
    None
}

fn rational_boundary_same(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let first = rational_boundary(geom, a);
    let second = rational_boundary(geom, b);
    // A boundary of a globally embedded rectangle is a bounded embedded open
    // arc: it cannot equal an unbounded line or a complete circle/ellipse.
    if first.is_some()
        && matches!(
            geom.curve(b),
            Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
        )
        || second.is_some()
            && matches!(
                geom.curve(a),
                Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
            )
    {
        return Ok(Some(false));
    }
    let (Some(a), Some(b)) = (first, second) else {
        return Ok(None);
    };
    let endpoints_a = [a.control(0), a.control(a.control_count() - 1)];
    let endpoints_b = [b.control(0), b.control(b.control_count() - 1)];
    let forward =
        equal(endpoints_a[0], endpoints_b[0], dec)? && equal(endpoints_a[1], endpoints_b[1], dec)?;
    let reverse =
        equal(endpoints_a[0], endpoints_b[1], dec)? && equal(endpoints_a[1], endpoints_b[0], dec)?;
    Ok((!forward && !reverse).then_some(false))
}

pub(super) fn same(
    geom: &GeomStore,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let first = section(geom, a, dec)?;
    let second = section(geom, b, dec)?;
    let (curve, other, both) = match (first, second) {
        (Some(a), b_section) => (a, geom.curve(b), b_section.is_some()),
        (None, Some(b)) => (b, geom.curve(a), false),
        (None, None) => return rational_boundary_same(geom, a, b, dec),
    };
    let Curve::BSpline(other) = other else {
        // The section has two ends. A complete analytic curve, or a complete
        // component of two analytic surfaces' meeting, is closed or unbounded.
        let complete = match other {
            Curve::Line(_) | Curve::Ray(_) | Curve::Circle(_) | Curve::Ellipse(_) => true,
            Curve::Intersection(meeting) => meeting
                .surfaces
                .iter()
                .all(|surface| !matches!(geom.surface(*surface), Surface::BSpline(_))),
            _ => false,
        };
        return Ok(complete.then_some(false));
    };
    if polynomial(other, dec)? && curve.control_count() == other.control_count() {
        for reverse in [false, true] {
            let mut same = true;
            for i in 0..curve.control_count() {
                let j = if reverse {
                    curve.control_count() - 1 - i
                } else {
                    i
                };
                if !equal(curve.control(i), other.control(j), dec)? {
                    same = false;
                    break;
                }
            }
            if same {
                return Ok(Some(true));
            }
        }
    }
    if both {
        let a = [curve.control(0), curve.control(curve.control_count() - 1)];
        let b = [other.control(0), other.control(other.control_count() - 1)];
        let forward = equal(a[0], b[0], dec)? && equal(a[1], b[1], dec)?;
        let reverse = equal(a[0], b[1], dec)? && equal(a[1], b[0], dec)?;
        if !forward && !reverse {
            return Ok(Some(false));
        }
    }
    rational_boundary_same(geom, a, b, dec)
}

/// The chord of a single polynomial span with rational controls, when every
/// step of its controls goes along the chord or square to it. The place along
/// the chord then has a derivative with nonnegative Bernstein coefficients, not
/// all zero, so it rises strictly over the span.
pub(super) fn advancing_chord(curve: &BSplineCurve) -> Option<Vector3> {
    let count = curve.control_count();
    if curve.degree() + 1 != count {
        return None;
    }
    let first_weight = curve.weights().next()?.rational_ref()?;
    if curve
        .weights()
        .any(|weight| weight.rational_ref() != Some(first_weight))
    {
        return None;
    }
    let chord = curve.control(count - 1).minus(curve.control(0));
    let mut rises = false;
    for i in 1..count {
        let step = curve.control(i).minus(curve.control(i - 1)).dot(&chord);
        match step.rational_ref()?.sign() {
            Sign::Negative => return None,
            Sign::Zero => {}
            Sign::Positive => rises = true,
        }
    }
    rises.then_some(chord)
}

/// A surface's global equation along the whole finite curve, as a polynomial
/// in the curve's parameter.
pub(super) fn along(
    implicit: &RealPoly,
    curve: &BSplineCurve,
    dec: &mut Decider,
) -> Result<RealPoly, Refusal> {
    // A section has unit weights, so its coordinates are polynomials.
    let coordinates = curve.query_span_polynomials(curve.degree(), dec)?;
    let mut sum = RealPoly::zero(1);
    for (monomial, coefficient) in implicit.terms() {
        let mut term = RealPoly::constant(1, coefficient);
        for (coordinate, exponent) in coordinates.iter().zip(monomial.exponents()) {
            for _ in 0..*exponent {
                term = &term * coordinate;
            }
        }
        sum = sum + term;
    }
    Ok(sum)
}

/// A point of a surface with the coordinate that a plane square to an axis
/// fixes written as the plane's own number, not as a root's polynomial.
fn restated(surface: &Surface, mut point: Point3) -> Point3 {
    let Surface::Plane(plane) = surface else {
        return point;
    };
    let zero = [&plane.normal.x, &plane.normal.y, &plane.normal.z]
        .map(|value| value.rational_ref().is_some_and(Rational::is_zero));
    let origin = &plane.origin;
    match zero {
        [false, true, true] => point.x = origin.x.clone(),
        [true, false, true] => point.y = origin.y.clone(),
        [true, true, false] => point.z = origin.z.clone(),
        _ => {}
    }
    point
}

/// Where the equation of a surface vanishes along a finite curve: each point
/// and whether the curve crosses or touches there. `None` for a curve that
/// lies on the surface.
fn meetings_along(
    surface: &Surface,
    equation: &RealPoly,
    curve: &BSplineCurve,
    dec: &mut Decider,
) -> Result<Option<Vec<Found>>, Refusal> {
    let Some(degree) = equation.total_degree(dec)? else {
        return Ok(None);
    };
    let mut found = Vec::new();
    let parameters = equation.unit_roots(dec)?;
    for parameter in &parameters {
        let mut derivative = equation.clone();
        let mut multiplicity = None;
        for order in 1..=degree {
            derivative = derivative.partial(0);
            if sign(&derivative.eval_real(std::slice::from_ref(parameter)), dec)? != Sign::Zero {
                multiplicity = Some(order);
                break;
            }
        }
        let order = multiplicity.ok_or_else(|| {
            Refusal::new(
                "intersect.bezier-root-multiplicity",
                "the finite section root multiplicity was not proved",
            )
        })?;
        found.push(Found {
            position: restated(surface, curve.point_at(parameter, dec)?),
            contact: if order % 2 == 0 {
                Contact::Tangent
            } else {
                Contact::Crossing
            },
            at: parameter.clone(),
        });
    }
    // Every parameter where the curve meets the surface is here, so a point
    // that no other one reaches has one parameter.
    for (
        index,
        Found {
            position: point, ..
        },
    ) in found.iter().enumerate()
    {
        let apart = |other: &Point3| {
            [
                (&point.x, &other.x),
                (&point.y, &other.y),
                (&point.z, &other.z),
            ]
            .iter()
            .any(|(a, b)| (a.approx() - b.approx()).sign().is_some())
        };
        if found
            .iter()
            .enumerate()
            .all(|(other, at)| other == index || apart(&at.position))
        {
            curve.keep_unique_point(point, &parameters[index], dec);
        }
    }
    Ok(Some(found))
}

fn publish(
    geom: &mut GeomStore,
    id: CurveId,
    surface: SurfaceId,
    found: Option<Vec<Found>>,
) -> CurveSurface {
    let Some(found) = found else {
        return CurveSurface::Contained;
    };
    let hits: Vec<_> = found
        .into_iter()
        .map(
            |Found {
                 position, contact, ..
             }| CurveHit {
                point: geom.add_point(PointDef::Meet(Meet {
                    of: MeetOf::CurveSurface(id, surface),
                    position: Position::Closed(position),
                })),
                contact,
            },
        )
        .collect();
    if hits.is_empty() {
        CurveSurface::Disjoint
    } else {
        CurveSurface::Meets(hits)
    }
}

/// A circle or an ellipse in a plane normal to a polynomial extrusion's
/// generators. In that plane the wall is one finite section, and the conic is
/// where the cylinder that stands on it cuts the plane.
pub(super) fn conic_hits(
    geom: &mut GeomStore,
    id: CurveId,
    surface: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<CurveSurface>, Refusal> {
    let Surface::BSpline(SplineSupport::BezierExtrusion(support)) = geom.surface(surface) else {
        return Ok(None);
    };
    let (center, normal, wall) = match geom.curve(id) {
        Curve::Circle(circle) => (
            &circle.center,
            &circle.normal,
            Surface::Cylinder(Cylinder {
                origin: circle.center.clone(),
                axis: circle.normal.clone(),
                radius_sq: circle.radius_sq.clone(),
                ref_dir: circle.ref_dir.clone(),
            }),
        ),
        Curve::Ellipse(ellipse) => (
            &ellipse.center,
            &ellipse.normal,
            Surface::EllipticCylinder(EllipticCylinder {
                origin: ellipse.center.clone(),
                axis: ellipse.normal.clone(),
                major_dir: ellipse.major_dir.clone(),
                major_sq: ellipse.major_sq.clone(),
                minor_sq: ellipse.minor_sq.clone(),
            }),
        ),
        _ => return Ok(None),
    };
    if sign(&normal.cross(support.direction()).norm_squared(), dec)? != Sign::Zero {
        return Ok(None);
    }
    let Some(section) = level_section(support, center, dec)? else {
        return Ok(Some(CurveSurface::Disjoint));
    };
    let implicit = wall.implicit().expect("a cylinder has an equation");
    let equation = along(&implicit, &section, dec)?;
    let found = meetings_along(&wall, &equation, &section, dec)?;
    Ok(Some(publish(geom, id, surface, found)))
}

/// The extrusion's complete section in the normal plane through `point`, or
/// `None` for a plane beyond its ends.
fn level_section(
    support: &BezierExtrusion,
    point: &Point3,
    dec: &mut Decider,
) -> Result<Option<BSplineCurve>, Refusal> {
    let direction = support.direction();
    let height = point.minus(&support.controls()[0]).dot(direction) / direction.norm_squared();
    if sign(&height, dec)? == Sign::Negative
        || sign(&(&Real::one() - &height), dec)? == Sign::Negative
    {
        return Ok(None);
    }
    let lower = support.lower_edge();
    let offset = direction.scaled(&height);
    BSplineCurve::new(
        lower.degree(),
        lower.knots().to_vec(),
        support.controls().iter().map(|p| p.plus(&offset)).collect(),
        vec![Real::one(); lower.control_count()],
        dec,
    )
    .map(Some)
}

pub(super) fn hits(
    geom: &mut GeomStore,
    id: CurveId,
    surface: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<CurveSurface>, Refusal> {
    let Some(section) = section_data(geom, id, dec)? else {
        return Ok(None);
    };
    let (curve, normal) = (&section.curve, section.support.direction());
    match geom.surface(surface).clone() {
        // A curve lies on a global equation or meets it at its roots.
        Surface::Plane(_)
        | Surface::Cylinder(_)
        | Surface::EllipticCylinder(_)
        | Surface::Sphere(_) => {
            let implicit = geom.implicit(surface).expect("a global equation").clone();
            let equation = along(&implicit, curve, dec)?;
            let found = meetings_along(geom.surface(surface), &equation, curve, dec)?;
            for found in found.iter().flatten() {
                section.keep(&found.position, &found.at, dec);
            }
            Ok(Some(publish(geom, id, surface, found)))
        }
        Surface::BSpline(SplineSupport::BezierExtrusion(support)) => {
            if support.section_parameter(curve, dec)?.is_some() {
                return Ok(Some(CurveSurface::Contained));
            }
            if sign(&normal.cross(support.direction()).norm_squared(), dec)? != Sign::Zero {
                return Err(Refusal::new(
                    "intersect.bezier-curve-surface",
                    "finite section-to-wall queries require parallel extrusion directions",
                ));
            }
            let direction = support.direction();
            let Some(other) = level_section(&support, curve.control(0), dec)? else {
                return Ok(Some(CurveSurface::Disjoint));
            };
            let start = curve.control(0).minus(&support.controls()[0]);
            let height = start.dot(direction) / direction.norm_squared();
            let meetings = pair::prove(curve, &other, [normal, direction], dec)?;
            let found = meetings.map(|meetings| {
                meetings
                    .into_iter()
                    .map(|meeting| {
                        let [at, there] = meeting.at;
                        section.keep(&meeting.position, &at, dec);
                        support.keep_place(&meeting.position, &(there, height.clone()), dec);
                        Found {
                            position: meeting.position,
                            contact: meeting.contact,
                            at,
                        }
                    })
                    .collect()
            });
            Ok(Some(publish(geom, id, surface, found)))
        }
        _ => Err(Refusal::new(
            "intersect.bezier-curve-surface",
            "this surface has no checked finite Bezier section solver",
        )),
    }
}

/// Leaves the walls that hold a meeting of `curve` and `surface` with its
/// parameters under another point that is proved to be the same.
pub(super) fn share_place(
    geom: &GeomStore,
    (curve, surface): (CurveId, SurfaceId),
    [known, other]: [&Point3; 2],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let owners = geom
        .facts()
        .facts_about(GeomKey::Curve(curve))
        .into_iter()
        .filter_map(|fact| match (fact.kind, fact.a, fact.b) {
            (FactKind::Incident, GeomKey::Surface(s), _)
            | (FactKind::Incident, _, GeomKey::Surface(s)) => Some(s),
            _ => None,
        });
    for surface in owners.chain(std::iter::once(surface)) {
        if let Surface::BSpline(SplineSupport::BezierExtrusion(wall)) = geom.surface(surface)
            && let Some(place) = wall.kept_place(known, dec)?
        {
            wall.keep_place(other, &place, dec);
        }
    }
    Ok(())
}

pub(super) fn line_points(
    geom: &GeomStore,
    id: CurveId,
    line: CurveId,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    let Some(section) = section_data(geom, id, dec)? else {
        return Ok(None);
    };
    let (curve, normal) = (&section.curve, section.support.direction());
    let crate::CurveForm::Line { origin, dir } = crate::curve_form(geom, line, dec)? else {
        return Ok(None);
    };
    // The section lies in one plane. A line at an angle to it meets it once.
    let rise = curve.control(0).minus(&origin).dot(normal);
    let climb = dir.dot(normal);
    if sign(&climb, dec)? != Sign::Zero {
        let point = origin.plus(&dir.scaled(&(&rise / &climb)));
        let kept = match geom.curve(line) {
            Curve::Ray(ray) => ray.retains(&point, dec)?,
            _ => true,
        };
        let on = kept && curve.unique_parameter_of(&point, dec)?.is_some();
        return Ok(Some(if on { vec![point] } else { Vec::new() }));
    }
    if sign(&rise, dec)? != Sign::Zero {
        return Ok(Some(Vec::new()));
    }
    let coordinates = curve.query_span_polynomials(curve.degree(), dec)?;
    let origins = [&origin.x, &origin.y, &origin.z];
    let delta: Vec<_> = (0..3)
        .map(|i| &coordinates[i] - &coordinates[3].scale(origins[i]))
        .collect();
    // In the plane, the offset crossed with the line's direction runs along the
    // plane's normal, so one coordinate of it decides.
    let largest = [&normal.x, &normal.y, &normal.z]
        .map(|value| value.approx().mid().abs())
        .into_iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map_or(0, |(axis, _)| axis);
    let (i, j) = ((largest + 1) % 3, (largest + 2) % 3);
    let along = [&dir.x, &dir.y, &dir.z];
    let equation = delta[i].scale(along[j]) - delta[j].scale(along[i]);
    let mut selected = None;
    for (_, coefficient) in equation.terms() {
        if sign(&coefficient, dec)? != Sign::Zero {
            selected = Some(&equation);
            break;
        }
    }
    let Some(equation) = selected else {
        let overlap = || {
            Refusal::new(
                "intersect.bezier-line-overlap",
                "a collinear finite section needs a bounded-overlap result",
            )
        };
        if let Curve::Ray(ray) = geom.curve(line) {
            let mut points = Vec::new();
            for index in [0, curve.control_count() - 1] {
                let point = curve.control(index);
                match sign(
                    &point.minus(&ray.carrier().origin).dot(&ray.carrier().dir),
                    dec,
                )? {
                    Sign::Negative => {}
                    Sign::Zero => points.push(point.clone()),
                    Sign::Positive => return Err(overlap()),
                }
            }
            return Ok(Some(points));
        }
        return Err(overlap());
    };
    let mut result = Vec::new();
    for parameter in equation.unit_roots(dec)? {
        let point = curve.point_at(&parameter, dec)?;
        if let Curve::Ray(ray) = geom.curve(line)
            && !ray.retains(&point, dec)?
        {
            continue;
        }
        result.push(point);
    }
    Ok(Some(result))
}

pub(super) fn normal_acceleration(
    geom: &GeomStore,
    id: CurveId,
    position: &Point3,
    tangent: &catallax_shapes::Vector3,
    dec: &mut Decider,
) -> Result<Option<catallax_shapes::Vector3>, Refusal> {
    let Some(curve) = section(geom, id, dec)? else {
        return Ok(None);
    };
    let parameter = curve.parameter_on(position, dec)?.ok_or_else(|| {
        Refusal::new(
            "intersect.bezier-point-off-curve",
            "normal acceleration needs a point on the finite section",
        )
    })?;
    let first = parameter.first(dec)?;
    let speed_sq = first.norm_squared();
    let tangent_sq = tangent.norm_squared();
    if sign(&speed_sq, dec)? != Sign::Positive
        || sign(&tangent_sq, dec)? != Sign::Positive
        || sign(&first.cross(tangent).norm_squared(), dec)? != Sign::Zero
    {
        return Err(Refusal::new(
            "intersect.bezier-tangent-mismatch",
            "normal acceleration needs a nonzero tangent to the section",
        ));
    }
    let coordinates = curve.span_polynomials(parameter.span(), dec)?;
    let second = catallax_shapes::Vector3::new(
        coordinates[0]
            .partial(0)
            .partial(0)
            .eval_real(std::slice::from_ref(parameter.value())),
        coordinates[1]
            .partial(0)
            .partial(0)
            .eval_real(std::slice::from_ref(parameter.value())),
        coordinates[2]
            .partial(0)
            .partial(0)
            .eval_real(std::slice::from_ref(parameter.value())),
    );
    let projection = first.dot(&second) / speed_sq.clone();
    Ok(Some(
        second
            .minus(&first.scaled(&projection))
            .scaled(&(tangent_sq / speed_sq)),
    ))
}
