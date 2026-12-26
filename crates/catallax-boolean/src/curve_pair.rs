//! Curve meetings needed when a non-maximal operand has coplanar faces.
//! Rational elimination remains the fast path; algebraic coefficients use
//! shared certified operations and every candidate is checked before incidence.

use catallax_intersect::{
    Component, CurveForm, CurveSurface, SurfacePair, curve_form, intersect_branch_supports,
    intersect_curve_surface, on_curve, same_curve,
};
use catallax_numbers::{
    Decider, Fact, FactKind, FactOrigin, MPoly, Outcome, Real, RealPoly, Refusal, Sign,
};
use catallax_shapes::{
    Curve, CurveId, Ellipse, GeomKey, GeomStore, Line, Meet, MeetOf, Point3, PointDef, PointId,
    Position, Surface, Vector3,
};
use catallax_topology::Model;

use crate::geometry::{canonical_point, coincident, refusal, sign};

mod patch;
pub(crate) use patch::{
    FiniteSurfacePoints, PatchWalls, finite_surface_points, spline_implicit_points,
    translation_points,
};
#[cfg(test)]
mod patch_tests;

fn retain_incidence(
    model: &mut Model,
    curve: CurveId,
    point: PointId,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    match on_curve(model.geom(), curve, point, dec) {
        Outcome::ProvenCoincident(proof) => {
            model.geom_mut().record_fact(Fact {
                kind: FactKind::Incident,
                a: GeomKey::Point(point),
                b: GeomKey::Curve(curve),
                at: None,
                origin: FactOrigin::Proof(proof.proof),
            });
            Ok(true)
        }
        other => coincident(other, "boolean.imprint-ambiguous"),
    }
}

fn substitute(poly: &RealPoly, origin: &Point3, u: &Vector3, v: Option<&Vector3>) -> RealPoly {
    let n = if v.is_some() { 2 } else { 1 };
    let xs = [&origin.x, &origin.y, &origin.z];
    let us = [&u.x, &u.y, &u.z];
    let vs = v.map(|v| [&v.x, &v.y, &v.z]);
    let coordinates: Vec<_> = (0..3)
        .map(|i| {
            let mut p = RealPoly::constant(n, xs[i].clone()) + RealPoly::var(n, 0).scale(us[i]);
            if let Some(vs) = vs {
                p = p + RealPoly::var(n, 1).scale(vs[i]);
            }
            p
        })
        .collect();
    let mut result = RealPoly::zero(n);
    for (monomial, coefficient) in poly.terms() {
        let mut term = RealPoly::constant(n, coefficient);
        for (axis, &power) in monomial.exponents().iter().enumerate() {
            for _ in 0..power {
                term = &term * &coordinates[axis];
            }
        }
        result = result + term;
    }
    result
}

fn univariate(poly: &RealPoly, axis: usize) -> RealPoly {
    let mut result = Vec::new();
    for (monomial, coefficient) in poly.terms() {
        assert!(
            monomial
                .exponents()
                .iter()
                .enumerate()
                .all(|(i, &p)| i == axis || p == 0)
        );
        let power = monomial.exponents()[axis];
        result.push((vec![power], coefficient));
    }
    RealPoly::from_terms(1, result)
}

fn candidate(
    model: &mut Model,
    a: CurveId,
    b: CurveId,
    p: Point3,
    dec: &mut Decider,
) -> Result<Option<PointId>, Refusal> {
    if !retains_ray_domains(model, [a, b], &p, dec)? {
        return Ok(None);
    }
    for curve in [a, b] {
        for equation in model.geom().curve_equations(curve).ok_or_else(|| {
            catallax_numbers::Refusal::new(
                "boolean.parametric-query",
                "curve equation unavailable; this boolean path needs a finite parametric solver",
            )
        })? {
            if sign(
                &equation.eval_real(&[p.x.clone(), p.y.clone(), p.z.clone()]),
                dec,
                "boolean.imprint-ambiguous",
            )? != Sign::Zero
            {
                return Ok(None);
            }
        }
    }
    Ok(Some(model.geom_mut().add_point(PointDef::Meet(Meet {
        of: MeetOf::Curves(a, b),
        position: Position::Closed(p),
    }))))
}

fn retains_ray_domains(
    model: &Model,
    curves: [CurveId; 2],
    point: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    for curve in curves {
        if let Curve::Ray(ray) = model.geom().curve(curve)
            && !ray.retains(point, dec)?
        {
            return Ok(false);
        }
    }
    Ok(true)
}

fn line_carrier(curve: &Curve) -> Option<&Line> {
    match curve {
        Curve::Line(line) => Some(line),
        Curve::Ray(ray) => Some(ray.carrier()),
        _ => None,
    }
}

fn roots(poly: &RealPoly, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
    if poly.is_zero(dec)? {
        return Ok(Vec::new());
    }
    poly.real_roots(dec)
}

fn affine(origin: &Point3, u: &Vector3, v: Option<&Vector3>, x: &Real, y: Option<&Real>) -> Point3 {
    let p = origin.plus(&u.scaled(x));
    match (v, y) {
        (Some(v), Some(y)) => p.plus(&v.scaled(y)),
        _ => p,
    }
}

fn quadratic(poly: &RealPoly, x: &Real, dec: &mut Decider) -> Result<Vec<Real>, Refusal> {
    let mut c = [Real::zero(), Real::zero(), Real::zero()];
    for (m, k) in poly.terms() {
        let e = m.exponents();
        assert!(e[1] <= 2);
        c[e[1] as usize] = &c[e[1] as usize] + &(k * x.pow_u32(e[0]));
    }
    if sign(&c[2], dec, "boolean.imprint-ambiguous")? == Sign::Zero {
        if sign(&c[1], dec, "boolean.imprint-ambiguous")? == Sign::Zero {
            return Ok(Vec::new());
        }
        return Ok(vec![-(&c[0] / &c[1])]);
    }
    let discriminant = c[1].square() - (&c[2] * &c[0]) * Real::from_i64(4);
    let denominator = &Real::from_i64(2) * &c[2];
    match sign(&discriminant, dec, "boolean.imprint-ambiguous")? {
        Sign::Negative => Ok(Vec::new()),
        Sign::Zero => Ok(vec![-&c[1] / denominator]),
        Sign::Positive => Ok(vec![
            &(-&c[1] - discriminant.sqrt()) / &denominator,
            (-&c[1] + discriminant.sqrt()) / denominator,
        ]),
    }
}

pub(crate) enum Meetings {
    Coincident,
    Points(Vec<PointId>),
    Covered(FiniteLineCover),
}

/// One whole finite source domain covered by a maximal line carrier.
#[derive(Clone)]
pub(crate) struct FiniteLineCover {
    pub finite: CurveId,
    pub carrier: CurveId,
    pub ends: [PointId; 2],
}

pub(crate) fn finite_line_cover(
    model: &mut Model,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<FiniteLineCover>, Refusal> {
    patch::finite_line_cover(model, a, b, dec)
}

fn ray_ellipse_positions(
    geom: &GeomStore,
    ray: &Line,
    ellipse: Ellipse,
    dec: &mut Decider,
) -> Result<Vec<Point3>, Refusal> {
    let before = dec.stats().coincident_separation;
    let equations = Curve::Ellipse(ellipse).equations(geom).unwrap();
    let along_ray = |equation| univariate(&substitute(equation, &ray.origin, &ray.dir, None), 0);
    let plane = along_ray(&equations[0]);
    let conic = along_ray(&equations[1]);
    let coplanar = plane.is_zero(dec)?;
    let equation = if coplanar { &conic } else { &plane };
    let mut points = Vec::new();
    let code = "boolean.imprint-ambiguous";
    for station in equation.real_roots(dec)? {
        if sign(&station, dec, code)? != Sign::Negative
            && (coplanar
                || sign(&conic.eval_real(std::slice::from_ref(&station)), dec, code)? == Sign::Zero)
        {
            points.push(ray.origin.plus(&ray.dir.scaled(&station)));
        }
    }
    if dec.stats().coincident_separation != before {
        return Err(refusal(
            code,
            "ray and ellipse meetings require exact decisions",
        ));
    }
    Ok(points)
}

fn ray_analytic_meetings(
    model: &mut Model,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Option<Meetings>, Refusal> {
    let (ray, other_id) = match (model.geom().curve(a), model.geom().curve(b)) {
        (Curve::Ray(ray), _) => (ray.carrier(), b),
        (_, Curve::Ray(ray)) => (ray.carrier(), a),
        _ => return Ok(None),
    };
    let code = "boolean.imprint-ambiguous";
    let (other, half_line) = match model.geom().curve(other_id) {
        Curve::Line(line) => (line.clone(), false),
        Curve::Ray(ray) => (ray.carrier().clone(), true),
        Curve::Intersection(branch) => {
            let (origin, mut dir) = match curve_form(model.geom(), other_id, dec)? {
                CurveForm::Line { origin, dir } => (origin, dir),
                CurveForm::Ellipse {
                    center,
                    normal,
                    major_dir,
                    major_sq,
                    minor_sq,
                } if matches!(
                    branch.surfaces.map(|id| model.geom().surface(id)),
                    [Surface::Cone(_), Surface::Cylinder(_)]
                        | [Surface::Cylinder(_), Surface::Cone(_)]
                ) =>
                {
                    let ellipse = Ellipse {
                        center,
                        normal,
                        major_dir,
                        major_sq,
                        minor_sq,
                    };
                    let positions = ray_ellipse_positions(model.geom(), ray, ellipse, dec)?;
                    let points = positions
                        .into_iter()
                        .map(|position| {
                            model.geom_mut().add_point(PointDef::Meet(Meet {
                                of: MeetOf::Curves(a, b),
                                position: Position::Closed(position),
                            }))
                        })
                        .collect();
                    return Ok(Some(Meetings::Points(points)));
                }
                _ => return Ok(None),
            };
            let cone = branch.surfaces.iter().find_map(|&surface| {
                if let Surface::Cone(cone) = model.geom().surface(surface) {
                    Some(cone)
                } else {
                    None
                }
            });
            if let Some(cone) = cone {
                if sign(&dir.dot(&cone.axis), dec, code)? == Sign::Negative {
                    dir = dir.scaled(&(-Real::one()));
                }
                (
                    Line {
                        origin: cone.apex.clone(),
                        dir,
                    },
                    true,
                )
            } else {
                (Line { origin, dir }, false)
            }
        }
        _ => return Ok(None),
    };
    let offset = other.origin.minus(&ray.origin);
    let normal = ray.dir.cross(&other.dir);
    let normal_sq = normal.norm_squared();
    let position = if sign(&normal_sq, dec, code)? != Sign::Zero {
        if sign(&offset.dot(&normal), dec, code)? != Sign::Zero {
            return Ok(Some(Meetings::Points(vec![])));
        }
        let station = offset.cross(&other.dir).dot(&normal);
        if sign(&station, dec, code)? == Sign::Negative
            || (half_line
                && sign(&offset.cross(&ray.dir).dot(&normal), dec, code)? == Sign::Negative)
        {
            return Ok(Some(Meetings::Points(vec![])));
        }
        ray.origin.plus(&ray.dir.scaled(&(&station / &normal_sq)))
    } else {
        if sign(&offset.cross(&ray.dir).norm_squared(), dec, code)? != Sign::Zero {
            return Ok(Some(Meetings::Points(vec![])));
        }
        if !half_line || sign(&ray.dir.dot(&other.dir), dec, code)? != Sign::Negative {
            return Err(refusal(
                code,
                "collinear ray domains overlap in more than one point",
            ));
        }
        match sign(&offset.dot(&ray.dir), dec, code)? {
            Sign::Negative => return Ok(Some(Meetings::Points(vec![]))),
            Sign::Zero => ray.origin.clone(),
            Sign::Positive => {
                return Err(refusal(
                    code,
                    "collinear ray domains overlap in more than one point",
                ));
            }
        }
    };
    let point = model.geom_mut().add_point(PointDef::Meet(Meet {
        of: MeetOf::Curves(a, b),
        position: Position::Closed(position),
    }));
    Ok(Some(Meetings::Points(vec![point])))
}

pub(crate) fn meetings(
    model: &mut Model,
    a: CurveId,
    b: CurveId,
    dec: &mut Decider,
) -> Result<Meetings, Refusal> {
    if let Some(answer) = catallax_intersect::bezier_section_meetings(model.geom(), a, b, dec)? {
        return match answer {
            catallax_intersect::BezierSectionPair::Coincident => Ok(Meetings::Coincident),
            catallax_intersect::BezierSectionPair::Points(points) => {
                let mut result = Vec::new();
                for (position, _) in points {
                    let point = model.geom_mut().add_point(PointDef::Meet(Meet {
                        of: MeetOf::Curves(a, b),
                        position: Position::Closed(position),
                    }));
                    canonical_point(model, &mut result, point, dec, "boolean.imprint-ambiguous")?;
                }
                Ok(Meetings::Points(result))
            }
        };
    }
    if let Some(answer) = patch::meetings(model, a, b, dec)? {
        return Ok(answer);
    }
    if coincident(
        same_curve(model.geom(), a, b, dec),
        "boolean.imprint-ambiguous",
    )? {
        return Ok(Meetings::Coincident);
    }
    if let Some(answer) = ray_analytic_meetings(model, a, b, dec)? {
        return Ok(answer);
    }
    if let Some(answer) = patch::native_line_meetings(model, a, b, dec)? {
        return Ok(answer);
    }
    if let Some(cover) = finite_line_cover(model, a, b, dec)? {
        return Ok(Meetings::Covered(cover));
    }
    if let Some(points) = catallax_intersect::bezier_section_ray_points(model.geom(), a, b, dec)? {
        let points = points
            .into_iter()
            .map(|position| {
                model.geom_mut().add_point(PointDef::Meet(Meet {
                    of: MeetOf::Curves(a, b),
                    position: Position::Closed(position),
                }))
            })
            .collect();
        return Ok(Meetings::Points(points));
    }
    let mut result = Vec::new();
    let finite = match catallax_intersect::bezier_section_line_points(model.geom(), a, b, dec)? {
        Some(points) => Some(points),
        None => catallax_intersect::bezier_section_line_points(model.geom(), b, a, dec)?,
    };
    let finite = match finite {
        Some(points) => Some(points),
        None => catallax_intersect::native_spline_line_points(model.geom(), a, b, dec)?,
    };
    // Two splines that meet only at ends they share, as the segments of
    // one path do.
    let finite = match finite {
        Some(points) => Some(points),
        None => catallax_intersect::native_spline_end_meetings(model.geom(), a, b, dec)?,
    };
    if let Some(points) = finite {
        for position in points {
            let point = model.geom_mut().add_point(PointDef::Meet(Meet {
                of: MeetOf::Curves(a, b),
                position: Position::Closed(position),
            }));
            canonical_point(model, &mut result, point, dec, "boolean.imprint-ambiguous")?;
        }
        return Ok(Meetings::Points(result));
    }
    if let Curve::Intersection(branch) = model.geom().curve(b).clone() {
        for surface in branch.surfaces {
            let answer = intersect_curve_surface(model.geom_mut(), a, surface, dec)?;
            if !answer.marks.is_empty() {
                return Err(refusal(
                    "boolean.imprint-ambiguous",
                    "curve pair elimination required unresolved incidence",
                ));
            }
            let finite = !matches!(&answer.value, CurveSurface::Contained);
            if let CurveSurface::Meets(hits) = answer.value {
                for hit in hits {
                    if retain_incidence(model, b, hit.point, dec)? {
                        canonical_point(
                            model,
                            &mut result,
                            hit.point,
                            dec,
                            "boolean.imprint-ambiguous",
                        )?;
                    }
                }
            }
            // b lies on both supports. Any finite meeting with one support
            // exhausts a's possible meetings with b; the branch predicate
            // above still checks the other support and the component.
            if finite {
                break;
            }
        }
        let pair = intersect_branch_supports(
            model.geom_mut(),
            branch.surfaces[0],
            branch.surfaces[1],
            dec,
        )?;
        if let SurfacePair::Meets(parts) = pair.value {
            for part in parts {
                let points = match part {
                    Component::Curve { singular, .. } => singular,
                    Component::Point { point } => vec![point],
                };
                for point in points {
                    if retain_incidence(model, a, point, dec)?
                        && retain_incidence(model, b, point, dec)?
                    {
                        canonical_point(
                            model,
                            &mut result,
                            point,
                            dec,
                            "boolean.imprint-ambiguous",
                        )?;
                    }
                }
            }
        }
        return Ok(Meetings::Points(result));
    }
    if matches!(model.geom().curve(a), Curve::Intersection(_)) {
        return meetings(model, b, a, dec);
    }
    if let Some(line) = line_carrier(model.geom().curve(a)).cloned() {
        let mut common: Option<RealPoly> = None;
        let mut common_proven = true;
        for equation in model.geom().curve(b).equations(model.geom()).ok_or_else(|| catallax_numbers::Refusal::new("boolean.parametric-query", "curve equation unavailable; this boolean path needs a finite parametric solver"))? {
            let p = univariate(&substitute(&equation, &line.origin, &line.dir, None), 0);
            if !p.is_zero(dec)? {
                common = Some(match common {
                    None => p,
                    Some(q) => {
                        if let (Some(a), Some(b)) = (q.rational(), p.rational()) {
                            let gcd = a.to_upoly(0).unwrap().gcd(&b.to_upoly(0).unwrap());
                            RealPoly::from(MPoly::from_terms(
                                1,
                                gcd.coefficients()
                                    .iter()
                                    .enumerate()
                                    .map(|(i, c)| (vec![i as u32], c.clone()))
                                    .collect(),
                            ))
                        } else {
                            common_proven = false;
                            q
                        }
                    }
                });
            }
        }
        if let Some(poly) = common {
            for t in roots(&poly, dec)? {
                let position = affine(&line.origin, &line.dir, None, &t, None);
                if common_proven {
                    if !retains_ray_domains(model, [a, b], &position, dec)? {
                        continue;
                    }
                    // Every substituted equation is divisible by the retained
                    // GCD (or is the sole nonzero equation). Its certified root
                    // and the affine line definition prove both incidences.
                    result.push(model.geom_mut().add_point(PointDef::Meet(Meet {
                        of: MeetOf::Curves(a, b),
                        position: Position::Closed(position),
                    })));
                } else if let Some(point) = candidate(model, a, b, position, dec)? {
                    // A non-rational equation was not reduced into the GCD.
                    // Its membership must still be proved by shared predicates.
                    result.push(point);
                }
            }
        }
        return Ok(Meetings::Points(result));
    }
    if line_carrier(model.geom().curve(b)).is_some() {
        return meetings(model, b, a, dec);
    }
    let (origin, u, normal) = match model.geom().curve(a) {
        Curve::Circle(c) => (c.center.clone(), c.ref_dir.clone(), c.normal.clone()),
        Curve::Ellipse(c) => (c.center.clone(), c.major_dir.clone(), c.normal.clone()),
        _ => {
            return Err(refusal(
                "boolean.imprint-ambiguous",
                "curve does not provide a supported elimination chart",
            ));
        }
    };
    let v = normal.cross(&u);
    let mut first = None;
    for equation in model
        .geom()
        .curve(a)
        .equations(model.geom())
        .ok_or_else(|| {
            catallax_numbers::Refusal::new(
                "boolean.parametric-query",
                "curve equation unavailable; this boolean path needs a finite parametric solver",
            )
        })?
    {
        let polynomial = substitute(&equation, &origin, &u, Some(&v));
        if !polynomial.is_zero(dec)? {
            first = Some(polynomial);
            break;
        }
    }
    let first = first.ok_or_else(|| {
        refusal(
            "boolean.imprint-ambiguous",
            "analytic conic equation was not certified",
        )
    })?;
    for equation in model
        .geom()
        .curve(b)
        .equations(model.geom())
        .ok_or_else(|| {
            catallax_numbers::Refusal::new(
                "boolean.parametric-query",
                "curve equation unavailable; this boolean path needs a finite parametric solver",
            )
        })?
    {
        let second = substitute(&equation, &origin, &u, Some(&v));
        if second.is_zero(dec)? {
            continue;
        }
        let eliminated = first.resultant(&second, 1, dec)?;
        if eliminated.is_zero(dec)? {
            continue;
        }
        for x in roots(&univariate(&eliminated, 0), dec)? {
            let mut ys = quadratic(&first, &x, dec)?;
            if ys.is_empty() {
                ys = quadratic(&second, &x, dec)?;
            }
            for y in ys {
                if let Some(point) = candidate(
                    model,
                    a,
                    b,
                    affine(&origin, &u, Some(&v), &x, Some(&y)),
                    dec,
                )? {
                    canonical_point(model, &mut result, point, dec, "boolean.imprint-ambiguous")?;
                }
            }
        }
        return Ok(Meetings::Points(result));
    }
    // Distinct coplanar analytic conics cannot share a one-dimensional
    // component. A missing eliminant therefore needs a proof, not a guess.
    Err(refusal(
        "boolean.imprint-ambiguous",
        "curve equations did not separate distinct carriers",
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_intersect::intersect_surfaces;
    use catallax_numbers::{Rational, StrictSign};
    use catallax_shapes::{Circle, Cylinder, IntersectionCurve, Line, Plane, RPoint3, RVector3};

    fn r(n: i64) -> Rational {
        Rational::from_i64(n)
    }

    fn points(model: &mut Model, a: CurveId, b: CurveId) -> Vec<Point3> {
        let Meetings::Points(points) = meetings(model, a, b, &mut Decider::default()).unwrap()
        else {
            panic!("distinct carriers cannot coincide");
        };
        points
            .into_iter()
            .map(|p| model.geom().position(p))
            .collect()
    }

    #[test]
    fn ray_meetings_do_not_record_the_backward_root() {
        for reverse in [false, true] {
            let mut model = Model::new();
            let mut dec = Decider::default();
            let ray = model.geom_mut().add_curve(Curve::Ray(
                catallax_shapes::Ray::new(
                    Point3::origin(),
                    RVector3::new(r(1), r(0), r(0)).into(),
                    &mut dec,
                )
                .unwrap(),
            ));
            let circle = model.geom_mut().add_curve(Curve::Circle(
                Circle::new(
                    Point3::origin(),
                    RVector3::new(r(0), r(0), r(1)).into(),
                    r(4).into(),
                    RVector3::new(r(1), r(0), r(0)).into(),
                    &mut dec,
                )
                .unwrap(),
            ));
            let before = model.geom().point_count();
            let (a, b) = if reverse {
                (circle, ray)
            } else {
                (ray, circle)
            };
            let hits = points(&mut model, a, b);
            let [hit] = hits.as_slice() else {
                panic!("expected only the forward circle crossing");
            };
            assert_eq!(hit.as_rational(), Some(RPoint3::new(r(2), r(0), r(0))));
            assert_eq!(model.geom().point_count(), before + 1);
        }
    }

    #[test]
    fn collinear_ray_meetings_respect_both_domains() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let mut ray = |x, direction| {
            model.geom_mut().add_curve(Curve::Ray(
                catallax_shapes::Ray::new(
                    RPoint3::new(r(x), r(0), r(0)).into(),
                    RVector3::new(r(direction), r(0), r(0)).into(),
                    &mut dec,
                )
                .unwrap(),
            ))
        };
        let forward = ray(0, 1);
        let touches = ray(0, -2);
        let apart = ray(-1, -1);
        let interval = ray(1, -1);
        let half_line = ray(1, 2);
        let same = ray(0, 2);
        let line = model.geom_mut().add_curve(Curve::Line(
            Line::new(
                Point3::origin(),
                RVector3::new(r(1), r(0), r(0)).into(),
                &mut dec,
            )
            .unwrap(),
        ));

        for reverse in [false, true] {
            let pair = |other| {
                if reverse {
                    (other, forward)
                } else {
                    (forward, other)
                }
            };
            let (a, b) = pair(touches);
            let Meetings::Points(hits) = meetings(&mut model, a, b, &mut dec).unwrap() else {
                panic!("opposite rays meet only at their shared apex");
            };
            let [hit] = hits.as_slice() else {
                panic!("expected the shared apex");
            };
            assert_eq!(
                model.geom().position(*hit).as_rational(),
                Some(RPoint3::new(r(0), r(0), r(0)))
            );
            for curve in [a, b] {
                assert!(model.geom().facts().holds(
                    FactKind::Incident,
                    GeomKey::Point(*hit),
                    GeomKey::Curve(curve)
                ));
            }
            let before = (model.geom().point_count(), model.geom().facts().len());
            let (a, b) = pair(apart);
            assert!(points(&mut model, a, b).is_empty());
            let (a, b) = pair(same);
            assert!(matches!(
                meetings(&mut model, a, b, &mut dec).unwrap(),
                Meetings::Coincident
            ));
            for other in [interval, half_line, line] {
                let (a, b) = pair(other);
                let Err(error) = meetings(&mut model, a, b, &mut dec) else {
                    panic!("an overlap with infinitely many points needs a refusal");
                };
                assert_eq!(error.code, "boolean.imprint-ambiguous");
                assert!(error.undecided().is_none(), "{error:?}");
            }
            assert_eq!(
                (model.geom().point_count(), model.geom().facts().len()),
                before
            );
        }
    }

    #[test]
    fn native_ray_uses_the_cone_apex_of_a_witness_generator() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let apex = RPoint3::new(r(-3), r(0), r(-4)).to_real();
        let cone = model
            .geom_mut()
            .add_surface(Surface::Cone(catallax_shapes::Cone {
                apex: apex.clone(),
                axis: RVector3::new(r(0), r(0), r(1)).into(),
                slope: (r(3) / r(4)).into(),
                ref_dir: RVector3::new(r(1), r(0), r(0)).into(),
            }));
        let plane = model.geom_mut().add_surface(Surface::Plane(Plane {
            origin: Point3::origin(),
            normal: RVector3::new(r(0), r(1), r(0)).into(),
            ref_dir: RVector3::new(r(1), r(0), r(0)).into(),
        }));
        let witness = model.geom_mut().add_point(PointDef::Meet(Meet {
            of: MeetOf::Surfaces(vec![plane, cone]),
            position: Position::Closed(RPoint3::new(r(3), r(0), r(4)).into()),
        }));
        let generator = model
            .geom_mut()
            .add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: [plane, cone],
                witness,
            }));
        for (origin, direction, singleton) in [
            (Point3::origin(), 1, false),
            (Point3::origin(), -1, false),
            (apex.clone(), -1, true),
        ] {
            let ray = model.geom_mut().add_curve(Curve::Ray(
                catallax_shapes::Ray::new(
                    origin,
                    RVector3::new(r(3 * direction), r(0), r(4 * direction)).into(),
                    &mut dec,
                )
                .unwrap(),
            ));
            for (a, b) in [(ray, generator), (generator, ray)] {
                if singleton {
                    let hits = points(&mut model, a, b);
                    assert_eq!(hits.len(), 1);
                    assert_eq!(hits[0].as_rational(), apex.as_rational());
                } else {
                    let before = model.geom().point_count();
                    let Err(error) = meetings(&mut model, a, b, &mut dec) else {
                        panic!("expected refusal for an overlap interval");
                    };
                    assert_eq!(error.code, "boolean.imprint-ambiguous");
                    assert!(error.undecided().is_none(), "{error:?}");
                    assert_eq!(model.geom().point_count(), before);
                }
            }
        }
    }

    #[test]
    fn native_ray_and_witness_full_line_detect_algebraic_overlap() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let dir = RVector3::new(r(3), r(0), r(4)).to_real();
        let offset = Real::from_i64(2).sqrt();
        let apex = Point3::new(Real::zero(), offset, Real::zero());
        let plane = model.geom_mut().add_surface(Surface::Plane(Plane {
            origin: Point3::origin(),
            normal: RVector3::new(r(4), r(0), r(-3)).into(),
            ref_dir: dir.clone(),
        }));
        let cylinder = model.geom_mut().add_surface(Surface::Cylinder(Cylinder {
            origin: Point3::origin(),
            axis: dir.clone(),
            radius_sq: Real::from_i64(2),
            ref_dir: RVector3::new(r(0), r(1), r(0)).into(),
        }));
        let SurfacePair::Meets(parts) =
            intersect_surfaces(model.geom_mut(), plane, cylinder, &mut dec)
                .unwrap()
                .value
        else {
            panic!("expected the two axial cylinder sections");
        };
        assert_eq!(parts.len(), 2);
        let ray = model.geom_mut().add_curve(Curve::Ray(
            catallax_shapes::Ray::new(apex, dir, &mut dec).unwrap(),
        ));
        for part in parts {
            let Component::Curve { curve, .. } = part else {
                panic!("expected a line section");
            };
            let Curve::Intersection(branch) = model.geom().curve(curve) else {
                panic!("expected a witness-defined component");
            };
            let y = model.geom().position(branch.witness).y;
            let positive_line =
                sign(&y, &mut dec, "boolean.imprint-ambiguous").unwrap() == Sign::Positive;
            for (a, b) in [(ray, curve), (curve, ray)] {
                let before = (model.geom().point_count(), model.geom().facts().len());
                if positive_line {
                    let Err(error) = meetings(&mut model, a, b, &mut dec) else {
                        panic!("the positive line contains the ray");
                    };
                    assert_eq!(error.code, "boolean.imprint-ambiguous");
                    assert!(error.undecided().is_none(), "{error:?}");
                } else {
                    assert!(points(&mut model, a, b).is_empty());
                }
                assert_eq!(
                    (model.geom().point_count(), model.geom().facts().len()),
                    before
                );
            }
        }
    }

    #[test]
    fn native_ray_meets_the_opposite_witness_generator_at_the_cone_apex() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let cone = model
            .geom_mut()
            .add_surface(Surface::Cone(catallax_shapes::Cone {
                apex: Point3::origin(),
                axis: RVector3::new(r(0), r(0), r(1)).into(),
                slope: (r(3) / r(4)).into(),
                ref_dir: RVector3::new(r(1), r(0), r(0)).into(),
            }));
        let plane = model.geom_mut().add_surface(Surface::Plane(Plane {
            origin: Point3::origin(),
            normal: RVector3::new(r(0), r(1), r(0)).into(),
            ref_dir: RVector3::new(r(1), r(0), r(0)).into(),
        }));
        let witness = model.geom_mut().add_point(PointDef::Meet(Meet {
            of: MeetOf::Surfaces(vec![plane, cone]),
            position: Position::Closed(RPoint3::new(r(-3), r(0), r(4)).into()),
        }));
        let generator = model
            .geom_mut()
            .add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: [plane, cone],
                witness,
            }));
        let ray = model.geom_mut().add_curve(Curve::Ray(
            catallax_shapes::Ray::new(
                RPoint3::new(r(-3), r(0), r(-4)).into(),
                RVector3::new(r(3), r(0), r(4)).into(),
                &mut dec,
            )
            .unwrap(),
        ));
        for (a, b) in [(ray, generator), (generator, ray)] {
            let Meetings::Points(hits) = meetings(&mut model, a, b, &mut dec).unwrap() else {
                panic!("only the cone apex belongs to both domains");
            };
            let [hit] = hits.as_slice() else {
                panic!("expected exactly one hit");
            };
            assert_eq!(
                model.geom().position(*hit).as_rational(),
                Some(RPoint3::new(r(0), r(0), r(0)))
            );
            for curve in [a, b] {
                assert!(model.geom().facts().holds(
                    FactKind::Incident,
                    GeomKey::Point(*hit),
                    GeomKey::Curve(curve)
                ));
            }
        }
    }

    #[test]
    fn ray_meets_the_selected_shared_sphere_ellipse() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let p = |x, y, z| RPoint3::new(r(x), r(y), r(z)).to_real();
        let cone = |apex| {
            Surface::Cone(catallax_shapes::Cone {
                apex,
                axis: RVector3::new(r(0), r(0), r(1)).into(),
                slope: (r(3) / r(4)).into(),
                ref_dir: RVector3::new(r(1), r(0), r(0)).into(),
            })
        };
        let cylinder = model.geom_mut().add_surface(Surface::Cylinder(Cylinder {
            origin: p(0, 0, 5),
            axis: RVector3::new(r(3), r(0), r(4)).into(),
            radius_sq: r(9).into(),
            ref_dir: RVector3::new(r(0), r(1), r(0)).into(),
        }));
        let original = model.geom_mut().add_surface(cone(p(0, 0, 0)));
        let translated = model.geom_mut().add_surface(cone(p(-3, 0, -4)));
        let SurfacePair::Meets(parts) =
            intersect_surfaces(model.geom_mut(), translated, cylinder, &mut dec)
                .unwrap()
                .value
        else {
            panic!("expected a tangent generator and an ellipse");
        };
        let generator = parts
            .into_iter()
            .find_map(|part| match part {
                Component::Curve { curve, .. }
                    if matches!(model.geom().curve(curve), Curve::Ray(_)) =>
                {
                    Some(curve)
                }
                _ => None,
            })
            .unwrap();
        let Curve::Ray(ray) = model.geom().curve(generator) else {
            unreachable!();
        };
        let backwards = catallax_shapes::Ray::new(
            ray.carrier().origin.clone(),
            ray.carrier().dir.scaled(&(-Real::one())),
            &mut dec,
        )
        .unwrap();
        let backwards = model.geom_mut().add_curve(Curve::Ray(backwards));
        let witness = Point3::new((r(-15) / r(4)).into(), Real::zero(), r(5).into());
        let node = Point3::new((r(12) / r(5)).into(), Real::zero(), (r(16) / r(5)).into());
        let in_plane = model.geom_mut().add_curve(Curve::Ray(
            catallax_shapes::Ray::new(witness.clone(), node.minus(&witness), &mut dec).unwrap(),
        ));
        let witness_id = model
            .geom_mut()
            .add_point(PointDef::Explicit(witness.clone()));
        for surfaces in [[original, cylinder], [cylinder, original]] {
            let ellipse = model
                .geom_mut()
                .add_curve(Curve::Intersection(IntersectionCurve {
                    surfaces,
                    witness: witness_id,
                }));
            for (ray, expected) in [
                (generator, vec![&node]),
                (backwards, vec![]),
                (in_plane, vec![&witness, &node]),
            ] {
                for (a, b) in [(ray, ellipse), (ellipse, ray)] {
                    let before = model.geom().point_count();
                    let Meetings::Points(hits) = meetings(&mut model, a, b, &mut dec).unwrap()
                    else {
                        panic!("expected isolated ray-ellipse meetings");
                    };
                    assert_eq!(hits.len(), expected.len());
                    for (&hit, expected) in hits.iter().zip(&expected) {
                        assert_eq!(
                            model.geom().position(hit).as_rational(),
                            expected.as_rational()
                        );
                        for curve in [a, b] {
                            assert!(model.geom().facts().holds(
                                FactKind::Incident,
                                GeomKey::Point(hit),
                                GeomKey::Curve(curve)
                            ));
                        }
                    }
                    assert_eq!(model.geom().point_count(), before + expected.len());
                }
            }
        }
    }

    #[test]
    fn line_conic_gcd_keeps_every_carrier_constraint() {
        for reverse in [false, true] {
            let mut model = Model::new();
            let mut dec = Decider::default();
            let ellipse = model.geom_mut().add_curve(Curve::Ellipse(
                Ellipse::new(
                    RPoint3::new(r(1), r(-2), r(3)).into(),
                    RVector3::new(r(0), r(0), r(1)).into(),
                    RVector3::new(r(1), r(0), r(0)).into(),
                    r(5).into(),
                    r(2).into(),
                    &mut dec,
                )
                .unwrap(),
            ));
            for z in [3, 4] {
                let line = model.geom_mut().add_curve(Curve::Line(
                    Line::new(
                        RPoint3::new(r(0), r(-1), r(z)).into(),
                        RVector3::new(r(1), r(0), r(0)).into(),
                        &mut dec,
                    )
                    .unwrap(),
                ));
                let found = if reverse {
                    points(&mut model, ellipse, line)
                } else {
                    points(&mut model, line, ellipse)
                };
                if z == 4 {
                    assert!(found.is_empty(), "radial roots miss the ellipse plane");
                    continue;
                }
                assert_eq!(found.len(), 2);
                let mut dec = Decider::default();
                let mut signs = Vec::new();
                for p in found {
                    let x = p.x - Real::one();
                    assert!(
                        dec.sign(&(x.square() * Real::from_i64(2) - Real::from_i64(5)))
                            .is_coincident()
                    );
                    assert!(dec.sign(&(p.y + Real::one())).is_coincident());
                    assert!(dec.sign(&(p.z - Real::from_i64(3))).is_coincident());
                    signs.push(*dec.sign(&x).proven().unwrap());
                }
                signs.sort();
                assert_eq!(signs, [StrictSign::Negative, StrictSign::Positive]);
            }
        }
    }

    #[test]
    fn algebraic_line_candidates_keep_every_carrier_equation() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let z = Vector3::new(Real::zero(), Real::zero(), Real::one());
        let circle = model.geom_mut().add_curve(Curve::Circle(
            Circle::new(
                Point3::new(Real::zero(), Real::zero(), Real::from_i64(2).sqrt()),
                z.clone(),
                Real::one(),
                Vector3::new(Real::one(), Real::zero(), Real::zero()),
                &mut dec,
            )
            .unwrap(),
        ));
        let line = model.geom_mut().add_curve(Curve::Line(
            Line::new(
                Point3::new(Real::zero(), Real::zero(), Real::zero()),
                z,
                &mut dec,
            )
            .unwrap(),
        ));
        assert!(points(&mut model, line, circle).is_empty());
    }

    #[test]
    fn conic_candidates_reject_extraneous_resultant_roots() {
        let mut model = Model::new();
        let mut dec = Decider::default();
        let mut circles = Vec::new();
        for x in [0, 1] {
            circles.push(
                model.geom_mut().add_curve(Curve::Circle(
                    Circle::new(
                        RPoint3::new(r(x), r(x), r(0)).into(),
                        RVector3::new(r(0), r(0), r(1)).into(),
                        r(1).into(),
                        RVector3::new(r(1), r(0), r(0)).into(),
                        &mut dec,
                    )
                    .unwrap(),
                )),
            );
        }
        let found = points(&mut model, circles[0], circles[1]);
        assert_eq!(found.len(), 2);
        let mut x_zeroes = 0;
        for p in found {
            assert!(dec.sign(&(&p.x + &p.y - Real::one())).is_coincident());
            assert!(dec.sign(&(&p.x * &p.y)).is_coincident());
            assert!(dec.sign(&p.z).is_coincident());
            x_zeroes += usize::from(dec.sign(&p.x).is_coincident());
        }
        assert_eq!(x_zeroes, 1);
    }

    #[test]
    fn finite_support_meetings_still_check_the_other_support_and_branch() {
        for reverse in [false, true] {
            let mut model = Model::new();
            let mut dec = Decider::default();
            let origin: Point3 = RPoint3::new(r(0), r(0), r(0)).into();
            let x: Vector3 = RVector3::new(r(1), r(0), r(0)).into();
            let z: Vector3 = RVector3::new(r(0), r(0), r(1)).into();
            let cylinder = model.geom_mut().add_surface(Surface::Cylinder(
                Cylinder::new(origin.clone(), z.clone(), r(1).into(), x.clone(), &mut dec).unwrap(),
            ));
            let plane = model.geom_mut().add_surface(Surface::Plane(
                Plane::new(origin.clone(), x.clone(), z.clone(), &mut dec).unwrap(),
            ));
            let witness = model
                .geom_mut()
                .add_point(PointDef::Explicit(RPoint3::new(r(0), r(1), r(0)).into()));
            let surfaces = if reverse {
                [plane, cylinder]
            } else {
                [cylinder, plane]
            };
            let branch = model
                .geom_mut()
                .add_curve(Curve::Intersection(IntersectionCurve { surfaces, witness }));
            for (center, radius_sq, expected) in [
                (origin, r(1), 1),
                (RPoint3::new(r(1), r(0), r(0)).into(), r(4), 0),
            ] {
                let circle = model.geom_mut().add_curve(Curve::Circle(
                    Circle::new(center, z.clone(), radius_sq.into(), x.clone(), &mut dec).unwrap(),
                ));
                let found = points(&mut model, circle, branch);
                assert_eq!(found.len(), expected);
                for p in found {
                    let mut dec = Decider::default();
                    assert!(dec.sign(&p.x).is_coincident());
                    assert!(dec.sign(&(p.y - Real::one())).is_coincident());
                    assert!(dec.sign(&p.z).is_coincident());
                }
            }
        }
    }
}
