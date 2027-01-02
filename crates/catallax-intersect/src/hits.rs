use crate::{
    Contact, CurveForm, CurveHit, CurveSurface,
    chart::{self, Chart},
    math::*,
    pair::{CylinderTorusMode, Frame, Plan},
    query,
    solve::{self, Solutions},
};
use catallax_numbers::{
    Answer, Answered, Decider, Fact, FactKind, FactOrigin, Outcome, Rational, Real, RealPoly,
    Refusal, Sign, StrictSign,
};
use catallax_shapes::{
    Circle, Curve, CurveId, Cylinder, Ellipse, GeomKey, GeomStore, Line, Meet, MeetOf, Plane,
    Point3, PointDef, Position, Surface, SurfaceId, Vector3,
};
use std::sync::Arc;

mod circle_patch;
mod shared_axis;
mod spline_patch;

#[derive(Clone, Copy)]
enum PointConstruction {
    Canonical,
    Framed,
    LineParameter,
}

#[derive(Clone)]
struct Candidate {
    position: Point3,
    contact: Contact,
    proven_tangent: bool,
    location: Option<(usize, Real)>,
}
impl Candidate {
    fn location(
        &mut self,
        charts: &[Chart],
        reuse: bool,
        dec: &mut Decider,
    ) -> Result<(usize, Real), Failure> {
        if !reuse {
            return chart::locate(charts, &self.position, dec);
        }
        if let Some(location) = &self.location {
            dec.check_deadline()?;
            return Ok(location.clone());
        }
        let before = dec.stats().decisions;
        let location = chart::locate(charts, &self.position, dec)?;
        // Rational chart checks need no decision. Repeating them is cheaper
        // than the deadline check required when reusing a certified location.
        if dec.stats().decisions != before {
            self.location = Some(location.clone());
        }
        Ok(location)
    }
}
fn known_tangent(geom: &GeomStore, c: CurveId, s: SurfaceId, position: &Point3) -> bool {
    let a = GeomKey::Curve(c);
    let b = GeomKey::Surface(s);
    geom.facts().iter().any(|fact| {
        if fact.kind != FactKind::Tangent
            || !((fact.a == a && fact.b == b) || (fact.a == b && fact.b == a))
        {
            return false;
        }
        let Some(GeomKey::Point(at)) = fact.at else {
            return false;
        };
        let point = match geom.point(at) {
            PointDef::Explicit(point)
            | PointDef::Meet(Meet {
                position: Position::Closed(point),
                ..
            }) => point,
            _ => return false,
        };
        point.x.same_definition(&position.x)
            && point.y.same_definition(&position.y)
            && point.z.same_definition(&position.z)
    })
}
fn carrier_equations(
    geom: &GeomStore,
    c: CurveId,
    f: &CurveForm,
    plan: Option<&Plan>,
    dec: &mut Decider,
) -> Result<Vec<RealPoly>, Refusal> {
    let shared_sphere = plan.is_some_and(|plan| plan.shared_sphere);
    let curve = match f {
        CurveForm::Line { origin, dir } => {
            let mut rational_origin = origin.as_rational();
            if rational_origin.is_none()
                && let Some(plan) = plan
            {
                for spec in &plan.curves {
                    if let CurveForm::Line {
                        origin,
                        dir: canonical,
                    } = &spec.form
                        && sign(&canonical.dot(dir), dec)? == Sign::Positive
                    {
                        rational_origin = origin.as_rational();
                        if rational_origin.is_some() {
                            break;
                        }
                    }
                }
            }
            let origin = rational_origin.map(|origin| origin.to_real());
            origin.map(|origin| {
                Curve::Line(Line {
                    origin,
                    dir: dir.clone(),
                })
            })
        }
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } if center.as_rational().is_some() && radius_sq.rational_ref().is_some() => {
            Some(Curve::Circle(Circle {
                center: center.clone(),
                normal: normal.clone(),
                radius_sq: radius_sq.clone(),
                ref_dir: ref_dir.clone(),
            }))
        }
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } if shared_sphere
            || (center.as_rational().is_some()
                && major_sq.rational_ref().is_some()
                && minor_sq.rational_ref().is_some()) =>
        {
            Some(Curve::Ellipse(Ellipse {
                center: center.clone(),
                normal: normal.clone(),
                major_dir: major_dir.clone(),
                major_sq: major_sq.clone(),
                minor_sq: minor_sq.clone(),
            }))
        }
        _ => None,
    };
    curve
        .as_ref()
        .unwrap_or(geom.curve(c))
        .equations(geom)
        .ok_or_else(|| {
            Refusal::new(
                "intersect.parametric-curve",
                "this intersection needs a finite parametric curve solver",
            )
        })
}
// Whether a solution of the carrier system is a hit on the curve's own branch.
// An undecided branch side is a refusal: a bounded distance to the divider is
// not a distance to the branch, so it cannot keep a hit.
fn keep_branch(
    geom: &GeomStore,
    c: CurveId,
    s: SurfaceId,
    p: &Point3,
    plan: &Option<Arc<Plan>>,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let supports: &[SurfaceId] = match geom.curve(c) {
        Curve::Intersection(i) => &i.surfaces,
        _ => &[],
    };
    for surface in std::iter::once(s).chain(supports.iter().copied()) {
        match query::surface_domain(geom.surface(surface), p, dec) {
            Ok(true) => {}
            Ok(false) => return Ok(false),
            Err(e) => return Err(Refusal::from(e)),
        }
    }
    if let Curve::Ray(ray) = geom.curve(c)
        && !ray.retains(p, dec)?
    {
        return Ok(false);
    }
    if let Some(keep) = query::interval_component_contains(geom, c, p, plan.as_deref(), dec)? {
        return Ok(keep);
    }
    let Some(d) = plan.as_ref().and_then(|p| p.divider.as_ref()) else {
        return Ok(true);
    };
    let Curve::Intersection(i) = geom.curve(c) else {
        unreachable!()
    };
    let witness = d.value(&geom.position(i.witness));
    let value = d.value(p);
    let ps = match dec.sign(&value) {
        Outcome::Proven(s) => s,
        Outcome::ProvenCoincident(_) => return Ok(true),
        Outcome::Refused(e) => return Err(e),
        Outcome::NotExact(n) => return Err(Refusal::from(Failure::Uncertain(n))),
    };
    match dec.sign(&witness) {
        Outcome::Proven(s) => Ok(s == ps),
        Outcome::ProvenCoincident(_) => Err(query::witness_on_divider()),
        Outcome::Refused(e) => Err(e),
        Outcome::NotExact(n) => Err(Refusal::from(Failure::Uncertain(n))),
    }
}
fn convolution(a: &[Real], b: &[Real], n: usize) -> Vec<Real> {
    (0..=n)
        .map(|k| (0..=k).fold(Real::zero(), |v, i| v + &a[i] * &b[k - i]))
        .collect()
}
fn polynomial_jet(poly: &RealPoly, values: &[[Real; 3]], n: usize) -> Vec<Real> {
    let mut out = vec![Real::zero(); n + 1];
    for (m, c) in poly.terms() {
        let mut term = vec![Real::zero(); n + 1];
        term[0] = real(&c);
        for (axis, exp) in m.exponents().iter().enumerate() {
            let v: Vec<_> = values.iter().map(|v| v[axis].clone()).collect();
            for _ in 0..*exp {
                term = convolution(&term, &v, n);
            }
        }
        for k in 0..=n {
            out[k] = &out[k] + &term[k];
        }
    }
    out
}
fn local_sign(
    ch: &Chart,
    t: &Real,
    incoming: bool,
    poly: &RealPoly,
    dec: &mut Decider,
) -> Result<Sign, Failure> {
    // Higher Taylor coefficients cannot affect the first nonzero one. Most
    // contacts need only order one; construct later coefficients only if zero
    // has actually been proved, rather than expanding all eight in advance.
    for k in 1..=8 {
        let j = polynomial_jet(poly, &ch.exact_jets(t, k), k);
        let s = sign(&j[k], dec)?;
        if s != Sign::Zero {
            return Ok(if incoming && k % 2 == 1 {
                if s == Sign::Positive {
                    Sign::Negative
                } else {
                    Sign::Positive
                }
            } else {
                s
            });
        }
    }
    // A quartic that does not contain a conic meets it at most eight times.
    Err(Refusal::new(
        "intersect.contact-order",
        "the curve and the surface agree to every order that a separate contact can have",
    )
    .into())
}
fn contact(
    charts: &[Chart],
    p: &Point3,
    poly: &RealPoly,
    mut location: Option<&mut Option<(usize, Real)>>,
    dec: &mut Decider,
) -> Result<Contact, Failure> {
    let mut incoming = None;
    let mut leaving = None;
    let before = dec.stats().decisions;
    let mut located = false;
    for (index, ch) in charts.iter().enumerate() {
        if let Some(t) = ch.locate(p, dec)? {
            if !located {
                located = true;
                if let Some(location) = location.as_deref_mut()
                    && dec.stats().decisions != before
                {
                    *location = Some((index, t.clone()));
                }
            }
            if sign(&t, dec)? != Sign::Zero && incoming.is_none() {
                incoming = Some(local_sign(ch, &t, true, poly, dec)?);
            }
            if sign(&(&Real::one() - &t), dec)? != Sign::Zero && leaving.is_none() {
                leaving = Some(local_sign(ch, &t, false, poly, dec)?);
            }
            if incoming.is_some() && leaving.is_some() {
                break;
            }
        }
    }
    let (Some(incoming), Some(leaving)) = (incoming, leaving) else {
        return Err(chart::off_the_curve().into());
    };
    Ok(if incoming == leaving {
        Contact::Tangent
    } else {
        Contact::Crossing
    })
}
fn compare_locations(
    a: &(usize, Real),
    b: &(usize, Real),
    dec: &mut Decider,
) -> Result<std::cmp::Ordering, Failure> {
    if a.0 != b.0 {
        return Ok(a.0.cmp(&b.0));
    }
    Ok(match sign(&(&a.1 - &b.1), dec)? {
        Sign::Negative => std::cmp::Ordering::Less,
        Sign::Positive => std::cmp::Ordering::Greater,
        Sign::Zero => std::cmp::Ordering::Equal,
    })
}
fn compare(
    a: &mut Candidate,
    b: &mut Candidate,
    form: &CurveForm,
    charts: &[Chart],
    origin: &Option<(usize, Real)>,
    reuse: bool,
    dec: &mut Decider,
) -> Result<std::cmp::Ordering, Failure> {
    if let CurveForm::Line { dir, .. } = form {
        return Ok(match sign(&a.position.minus(&b.position).dot(dir), dec)? {
            Sign::Negative => std::cmp::Ordering::Less,
            Sign::Positive => std::cmp::Ordering::Greater,
            Sign::Zero => std::cmp::Ordering::Equal,
        });
    }
    if let CurveForm::Parabola {
        normal, axis_dir, ..
    }
    | CurveForm::Hyperbola {
        normal, axis_dir, ..
    } = form
    {
        return Ok(
            match sign(
                &a.position.minus(&b.position).dot(&normal.cross(axis_dir)),
                dec,
            )? {
                Sign::Negative => std::cmp::Ordering::Less,
                Sign::Positive => std::cmp::Ordering::Greater,
                Sign::Zero => std::cmp::Ordering::Equal,
            },
        );
    }
    let la = a.location(charts, reuse, dec)?;
    let lb = b.location(charts, reuse, dec)?;
    let o = origin.as_ref().unwrap();
    let wrap_a = compare_locations(&la, o, dec)? == std::cmp::Ordering::Less;
    let wrap_b = compare_locations(&lb, o, dec)? == std::cmp::Ordering::Less;
    if wrap_a != wrap_b {
        return Ok(wrap_a.cmp(&wrap_b));
    }
    compare_locations(&la, &lb, dec)
}
// These residuals are constant around the complete circle. Keeping squared
// radii avoids adjoining an unnecessary square root to the coefficient field.
fn circular_section(
    geom: &GeomStore,
    c: CurveId,
    s: SurfaceId,
    form: &CurveForm,
    dec: &mut Decider,
) -> Result<Option<CurveSurface>, Refusal> {
    let CurveForm::Circle {
        center,
        normal,
        radius_sq,
        ..
    } = form
    else {
        return Ok(None);
    };
    let surface = geom.surface(s);
    if center.as_rational().is_some()
        && normal.as_rational().is_some()
        && radius_sq.rational_ref().is_some()
        && surface.has_rational_definition()
    {
        // Rational sections use the closed-form or general solver below.
        return Ok(None);
    }
    let residual = if let Surface::Plane(plane) = surface {
        if sign(&normal.cross(&plane.normal).norm_squared(), dec)? != Sign::Zero {
            return Ok(None);
        }
        center.minus(&plane.origin).dot(&plane.normal)
    } else {
        if !matches!(surface, Surface::Cylinder(_) | Surface::Cone(_))
            || !geom
                .facts()
                .holds(FactKind::Coaxial, GeomKey::Curve(c), GeomKey::Surface(s))
        {
            return Ok(None);
        }
        dec.note_fact_decision();
        match surface {
            Surface::Cylinder(cylinder) => radius_sq - &cylinder.radius_sq,
            Surface::Cone(cone) => {
                let height = center.minus(&cone.apex).dot(&cone.axis);
                if sign(&height, dec)? == Sign::Negative {
                    return Ok(Some(CurveSurface::Disjoint));
                }
                radius_sq
                    - &(&cone.slope.square() * &(&height.square() / &cone.axis.norm_squared()))
            }
            _ => unreachable!("circular carrier checked above"),
        }
    };
    Ok(Some(if sign(&residual, dec)? == Sign::Zero {
        CurveSurface::Contained
    } else {
        CurveSurface::Disjoint
    }))
}

// Solve the chord offset instead of eliminating algebraic world coordinates.
fn algebraic_circle_plane(
    form: &CurveForm,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<Solutions>, Refusal> {
    let (
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        },
        Surface::Plane(plane),
    ) = (form, surface)
    else {
        return Ok(None);
    };
    if center.as_rational().is_some()
        && normal.as_rational().is_some()
        && radius_sq.rational_ref().is_some()
        && surface.has_rational_definition()
    {
        return Ok(None);
    }
    let line = normal.cross(&plane.normal);
    let line_sq = line.norm_squared();
    if sign(&line_sq, dec)? == Sign::Zero {
        return Ok(None);
    }
    let offset = plane.origin.minus(center).dot(&plane.normal);
    let reach = &(radius_sq * &line_sq) - &(&offset.square() * &normal.norm_squared());
    let side = sign(&reach, dec)?;
    if side == Sign::Negative {
        return Ok(Some(Solutions::Points(Vec::new())));
    }
    let midpoint = center.plus(&line.cross(normal).scaled(&(&offset / &line_sq)));
    let points = if side == Sign::Zero {
        vec![midpoint]
    } else {
        let delta = line.scaled(&(&reach.sqrt() / &line_sq));
        vec![
            midpoint.plus(&delta.scaled(&(-Real::one()))),
            midpoint.plus(&delta),
        ]
    };
    Ok(Some(Solutions::Points(points)))
}

/// The contact and the order of a closed conic's hits with a plane that does
/// not hold it, from the plane and the conic alone.
///
/// The conic's plane meets the cutting plane in one line, and `candidates` are
/// all the points where that line meets the conic. A line that touches a
/// circle or an ellipse has no other point on it, so a single hit is a
/// tangency. A line through two of its points crosses it at both, once towards
/// the plane's positive side and once away from it. The hit reached first from
/// the curve's parameter origin is therefore the one that leaves the side the
/// origin lies on. None of this depends on where the hits lie in the conic's
/// charts, so no hit is located there.
///
/// `None` for another curve, or for hits this does not separate.
fn conic_crossings(
    geom: &GeomStore,
    c: CurveId,
    form: &CurveForm,
    plane: &Plane,
    candidates: &[Candidate],
    dec: &mut Decider,
) -> Result<Option<Vec<(Point3, Contact)>>, Refusal> {
    // The height over the plane changes along the curve at `p` with the sign
    // of this. An ellipse `u²/a² + v²/b² = 1` moves along
    // `(-a² v, b² u)`, and a circle along `normal x (p - center)`.
    let climb = |p: &Point3| match form {
        CurveForm::Circle { center, normal, .. } => {
            Some(normal.cross(&p.minus(center)).dot(&plane.normal))
        }
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => {
            let second = normal.cross(major_dir);
            let radial = p.minus(center);
            let along = minor_sq * &(&radial.dot(major_dir) * &second.dot(&plane.normal));
            let back = major_sq * &(&radial.dot(&second) * &major_dir.dot(&plane.normal));
            Some(&along - &back)
        }
        _ => None,
    };
    let Some(first) = climb(&candidates[0].position) else {
        return Ok(None);
    };
    let [a, b] = candidates else {
        return Ok(match candidates {
            [only] => Some(vec![(only.position.clone(), Contact::Tangent)]),
            _ => None,
        });
    };
    let first = sign(&first, dec)?;
    if first == Sign::Zero {
        return Ok(None);
    }
    let origin = geom.curve(c).parameter_origin(geom);
    let leaving = match sign(&origin.minus(&plane.origin).dot(&plane.normal), dec)? {
        Sign::Positive => Sign::Negative,
        Sign::Negative => Sign::Positive,
        // The origin is one of the hits, and comes first.
        Sign::Zero => sign(&climb(&origin).expect("a closed conic"), dec)?,
    };
    let (a, b) = if first == leaving { (a, b) } else { (b, a) };
    Ok(Some(
        [a, b]
            .map(|hit| (hit.position.clone(), Contact::Crossing))
            .into(),
    ))
}

fn conic_section_plane(
    geom: &GeomStore,
    curve: CurveId,
    surface: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<Solutions>, Refusal> {
    let (Curve::Intersection(curve), Surface::Plane(target)) =
        (geom.curve(curve), geom.surface(surface))
    else {
        return Ok(None);
    };
    let [a, b] = curve.surfaces;
    let (section, other) = match (geom.surface(a), geom.surface(b)) {
        (Surface::Plane(section), _) => (section, b),
        (_, Surface::Plane(section)) => (section, a),
        _ => return Ok(None),
    };
    // Exclude sections with two generator components; the original branch
    // machinery retains those. A nondegenerate retained section is connected.
    match geom.surface(other) {
        Surface::Cylinder(cylinder) => {
            if sign(&section.normal.dot(&cylinder.axis), dec)? == Sign::Zero {
                return Ok(None);
            }
        }
        Surface::Cone(cone) => {
            if sign(&section.origin.minus(&cone.apex).dot(&section.normal), dec)? == Sign::Zero {
                return Ok(None);
            }
        }
        _ => return Ok(None),
    }
    let direction = section.normal.cross(&target.normal);
    let norm = direction.norm_squared();
    let offset = target.origin.minus(&section.origin).dot(&target.normal);
    if sign(&norm, dec)? == Sign::Zero {
        return Ok(Some(if sign(&offset, dec)? == Sign::Zero {
            Solutions::Contained
        } else {
            Solutions::Points(Vec::new())
        }));
    }
    let origin = section
        .origin
        .plus(&direction.cross(&section.normal).scaled(&(&offset / &norm)));
    let Some(implicit) = geom.implicit(other) else {
        return Ok(None);
    };
    Ok(Some(algebraic_line(
        &origin,
        &direction,
        geom.surface(other),
        implicit,
        dec,
    )?))
}

fn ellipse_plane(
    form: &CurveForm,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<Solutions>, Refusal> {
    let (
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        },
        Surface::Plane(plane),
    ) = (form, surface)
    else {
        return Ok(None);
    };
    let second = normal.cross(major_dir);
    let a = major_dir.dot(&plane.normal);
    let b = second.dot(&plane.normal);
    let offset = plane.origin.minus(center).dot(&plane.normal);
    // In the raw frame the ellipse is u²/major + v²/minor = 1.
    let major = major_sq / &major_dir.norm_squared();
    let minor = minor_sq / &second.norm_squared();
    let norm = &(&a.square() * &major) + &(&b.square() * &minor);
    if sign(&norm, dec)? == Sign::Zero {
        return Ok(Some(if sign(&offset, dec)? == Sign::Zero {
            Solutions::Contained
        } else {
            Solutions::Points(Vec::new())
        }));
    }
    let reach = &norm - &offset.square();
    let side = sign(&reach, dec)?;
    if side == Sign::Negative {
        return Ok(Some(Solutions::Points(Vec::new())));
    }
    let along_major = &(&(&offset * &a) * &major) / &norm;
    let along_minor = &(&(&offset * &b) * &minor) / &norm;
    let midpoint = center
        .plus(&major_dir.scaled(&along_major))
        .plus(&second.scaled(&along_minor));
    if side == Sign::Zero {
        return Ok(Some(Solutions::Points(vec![midpoint])));
    }
    // The chord direction is perpendicular to (a,b) in ellipse coordinates.
    let scale = &(&(&reach * &major) * &minor).sqrt() / &norm;
    let delta = major_dir
        .scaled(&b)
        .minus(&second.scaled(&a))
        .scaled(&scale);
    Ok(Some(Solutions::Points(vec![
        midpoint.plus(&delta.scaled(&-Real::one())),
        midpoint.plus(&delta),
    ])))
}

// A line along a torus's axis keeps one distance from that axis, so it meets
// the tube only where the tube circle reaches that distance: at most two
// heights, with no quartic in algebraic coefficients to eliminate.
fn axial_torus(
    origin: &Point3,
    direction: &Vector3,
    torus: &catallax_shapes::Torus,
    dec: &mut Decider,
) -> Result<Option<Vec<Point3>>, Refusal> {
    if sign(&direction.cross(&torus.axis).norm_squared(), dec)? != Sign::Zero {
        return Ok(None);
    }
    let length = torus.axis.norm_squared().sqrt();
    let offset = origin.minus(&torus.center);
    let height = &offset.dot(&torus.axis) / &length;
    let rate = &direction.dot(&torus.axis) / &length;
    let distance = (&offset.norm_squared() - &height.square()).sqrt();
    let reach = &torus.minor.square() - &(&distance - &torus.major).square();
    let heights = match sign(&reach, dec)? {
        Sign::Negative => vec![],
        Sign::Zero => vec![Real::zero()],
        Sign::Positive => {
            let half = reach.sqrt();
            vec![-&half, half]
        }
    };
    Ok(Some(
        heights
            .into_iter()
            .map(|h| origin.plus(&direction.scaled(&(&(&h - &height) / &rate))))
            .collect(),
    ))
}

/// A plane's section of a torus meets another plane where the two planes'
/// line meets the torus: one quartic in the line's parameter, where the
/// general solver would eliminate three equations. `None` unless `c` is
/// such a section and `s` a plane across its plane; the torus's points
/// still pass the branch's own component test.
fn plane_torus_line(
    geom: &GeomStore,
    c: CurveId,
    s: SurfaceId,
    dec: &mut Decider,
) -> Result<Option<(Point3, Vector3, SurfaceId)>, Refusal> {
    let (Curve::Intersection(section), Surface::Plane(cut)) = (geom.curve(c), geom.surface(s))
    else {
        return Ok(None);
    };
    let [a, b] = section.surfaces;
    let (plane, torus) = match (geom.surface(a), geom.surface(b)) {
        (Surface::Plane(plane), Surface::Torus(_)) => (plane, b),
        (Surface::Torus(_), Surface::Plane(plane)) => (plane, a),
        _ => return Ok(None),
    };
    let direction = plane.normal.cross(&cut.normal);
    let length = direction.norm_squared();
    if sign(&length, dec)? == Sign::Zero {
        return Ok(None);
    }
    // n1.x = h1 and n2.x = h2 at h1 (n2 x d) + h2 (d x n1), over |d|².
    let first = plane.normal.dot(&plane.origin.minus(&Point3::origin()));
    let second = cut.normal.dot(&cut.origin.minus(&Point3::origin()));
    let offset = cut
        .normal
        .cross(&direction)
        .scaled(&first)
        .plus(&direction.cross(&plane.normal).scaled(&second))
        .scaled(&(&Real::one() / &length));
    Ok(Some((Point3::origin().plus(&offset), direction, torus)))
}

/// A line that moves along one model axis only, from where that coordinate is
/// zero and at unit rate. An edge along an axis often starts at an irrational
/// point and runs an irrational length, and its meeting points would carry
/// both through every later comparison.
fn single_axis_line(
    origin: &Point3,
    direction: &catallax_shapes::Vector3,
) -> Option<(Point3, catallax_shapes::Vector3)> {
    let mut start = [&origin.x, &origin.y, &origin.z].map(Real::clone);
    let mut rate = [Real::zero(), Real::zero(), Real::zero()];
    let mut moving = [&direction.x, &direction.y, &direction.z]
        .into_iter()
        .enumerate()
        .filter(|(_, rate)| !rate.rational_ref().is_some_and(Rational::is_zero))
        .map(|(axis, _)| axis);
    let (axis, None) = (moving.next()?, moving.next()) else {
        return None;
    };
    start[axis] = Real::zero();
    rate[axis] = Real::one();
    let ([x, y, z], [u, v, w]) = (start, rate);
    Some((Point3::new(x, y, z), Vector3::new(u, v, w)))
}

fn rational_line(origin: &Point3, direction: &catallax_shapes::Vector3) -> bool {
    [
        &origin.x,
        &origin.y,
        &origin.z,
        &direction.x,
        &direction.y,
        &direction.z,
    ]
    .iter()
    .all(|value| value.rational_ref().is_some())
}

// A line already supplies a separating parameter. Eliminating x, y and z
// independently loses that correlation and needlessly eliminates coefficients.
fn algebraic_line(
    origin: &Point3,
    direction: &catallax_shapes::Vector3,
    surface: &Surface,
    implicit: &RealPoly,
    dec: &mut Decider,
) -> Result<Solutions, Refusal> {
    let restated = single_axis_line(origin, direction);
    let (origin, direction) = restated
        .as_ref()
        .map_or((origin, direction), |(origin, direction)| {
            (origin, direction)
        });
    if let Surface::Torus(torus) = surface
        && let Some(points) = axial_torus(origin, direction, torus, dec)?
    {
        return Ok(Solutions::Points(points));
    }
    // Substitute into a rotational carrier in its defining frame. Expanding a
    // translated cone in world coordinates first obscures its shared axial
    // expressions and then requires eliminating the same identities again.
    let rotational = match surface {
        Surface::Cone(cone) => Some((&cone.apex, &cone.axis, Some(&cone.slope), None)),
        Surface::Cylinder(cylinder) => Some((
            &cylinder.origin,
            &cylinder.axis,
            None,
            Some(&cylinder.radius_sq),
        )),
        _ => None,
    };
    let polynomial = if let Some((center, axis, slope, radius_sq)) = rotational {
        let offset = origin.minus(center);
        let perpendicular = offset.cross(axis);
        let velocity = direction.cross(axis);
        let mut a = velocity.norm_squared();
        let mut b = &Real::from_i64(2) * &perpendicular.dot(&velocity);
        let mut c = perpendicular.norm_squared();
        if let Some(slope) = slope {
            let height = offset.dot(axis);
            let rate = direction.dot(axis);
            let squared = slope.square();
            a = &a - &(&squared * &rate.square());
            b = &b - &(&Real::from_i64(2) * &(&squared * &(&height * &rate)));
            c = &c - &(&squared * &height.square());
        } else if let Some(radius_sq) = radius_sq {
            c = &c - &(radius_sq * &axis.norm_squared());
        }
        RealPoly::from_terms(1, vec![(vec![0], c), (vec![1], b), (vec![2], a)])
    } else {
        let coordinates: [RealPoly; 3] = std::array::from_fn(|axis| {
            let origin = [&origin.x, &origin.y, &origin.z];
            let direction = [&direction.x, &direction.y, &direction.z];
            RealPoly::from_terms(
                1,
                vec![
                    (vec![0], origin[axis].clone()),
                    (vec![1], direction[axis].clone()),
                ],
            )
        });
        let mut polynomial = RealPoly::zero(1);
        for (monomial, coefficient) in implicit.terms() {
            dec.check_deadline()?;
            let mut term = RealPoly::constant(1, coefficient);
            for (axis, power) in monomial.exponents().iter().enumerate() {
                if *power != 0 {
                    term = &term * &coordinates[axis].pow_u32(*power);
                }
            }
            polynomial = &polynomial + &term;
        }
        polynomial
    };
    if polynomial.is_zero(dec)? {
        return Ok(Solutions::Contained);
    }
    let roots = polynomial.real_roots(dec)?;
    let mut points = Vec::with_capacity(roots.len());
    for root in roots {
        dec.check_deadline()?;
        // A coordinate the line does not move in stays as the line states it.
        // Adding zero times an irrational parameter would hide that value
        // from every later comparison.
        let at = |from: &Real, rate: &Real| match rate.rational_ref() {
            Some(rate) if rate.is_zero() => from.clone(),
            _ => from + &(rate * &root),
        };
        points.push(Point3::new(
            at(&origin.x, &direction.x),
            at(&origin.y, &direction.y),
            at(&origin.z, &direction.z),
        ));
    }
    Ok(Solutions::Points(points))
}

fn cylinder_excludes_plane(
    cylinder: &Cylinder,
    origin: &Point3,
    normal: &Vector3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if !normal
        .dot(&cylinder.axis)
        .rational_ref()
        .is_some_and(Rational::is_zero)
    {
        return Ok(false);
    }
    let height = cylinder.origin.minus(origin).dot(normal);
    let separation = &height.square() - &(&cylinder.radius_sq * &normal.norm_squared());
    Ok(sign(&separation, dec)? == Sign::Positive)
}

fn cylinder_torus_excludes_plane(
    witness: &Point3,
    plane: &Plane,
    plan: &Plan,
    dec: &Decider,
) -> Result<bool, Refusal> {
    let Some(Frame::CylinderTorus {
        origin,
        e1,
        e2,
        e3,
        radius,
        radial_shift,
        radial_slope,
        lo,
        span,
        lower_radius,
        upper_radius,
        mode,
        ..
    }) = &plan.frame
    else {
        return Ok(false);
    };
    // Bound the complete component in its orthonormal frame, then project the
    // plane into that frame. Bounding world coordinates first loses correlations
    // under a rigid placement. Strict exclusion keeps endpoints and tangencies.
    let attempt = || -> Result<bool, Refusal> {
        let enclose = |value: &Real| dec.enclose_at(value, 128);
        let x = enclose(lo)?.hull(&enclose(&(lo + span))?);
        let Some(mut y) = (&enclose(radius)?.square() - &x.square()).sqrt() else {
            return Ok(false);
        };
        let Some(radial) = (&enclose(radial_shift)? + &(&enclose(radial_slope)? * &x)).sqrt()
        else {
            return Ok(false);
        };
        let Some(mut z) =
            (&(&enclose(upper_radius)? - &radial) * &(&radial - &enclose(lower_radius)?)).sqrt()
        else {
            return Ok(false);
        };
        match mode {
            CylinderTorusMode::Single => {
                y = y.hull(&(-&y));
                z = z.hull(&(-&z));
            }
            CylinderTorusMode::Axial | CylinderTorusMode::Transverse => {
                let (selected, both, axis) = if *mode == CylinderTorusMode::Axial {
                    (&mut z, &mut y, e3)
                } else {
                    (&mut y, &mut z, e2)
                };
                match enclose(&witness.minus(origin).dot(axis))?.sign() {
                    Some(StrictSign::Positive) => {}
                    Some(StrictSign::Negative) => *selected = -&*selected,
                    None => return Ok(false),
                }
                *both = both.hull(&(-&*both));
            }
        }
        let mut distance = enclose(&origin.minus(&plane.origin).dot(&plane.normal))?;
        for (axis, bound) in [e1, e2, e3].into_iter().zip([x, y, z]) {
            distance = &distance + &(&enclose(&axis.dot(&plane.normal))? * &bound);
        }
        Ok(!distance.contains_zero())
    };
    match attempt() {
        Err(refusal) if refusal.code != "numbers.deadline" => Ok(false),
        answer => answer,
    }
}

fn torus_excludes_plane(
    torus: &catallax_shapes::Torus,
    plane: &Plane,
    dec: &Decider,
) -> Result<bool, Refusal> {
    // The complete ring torus projects onto [-h,h], where
    // h = R |normal_radial| + r |normal|. Strict separation preserves contacts.
    let radial_sq = plane.normal.cross(&torus.axis).norm_squared() / torus.axis.norm_squared();
    let extent = &torus.major * &root_real(&radial_sq)
        + &torus.minor * &root_real(&plane.normal.norm_squared());
    let separation = torus
        .center
        .minus(&plane.origin)
        .dot(&plane.normal)
        .square()
        - extent.square();
    match dec.enclose_at(&separation, 128) {
        Ok(bound) => Ok(bound.sign() == Some(StrictSign::Positive)),
        Err(refusal) if refusal.code == "numbers.deadline" => Err(refusal),
        Err(_) => Ok(false),
    }
}

fn branch_plane_disjoint(
    geom: &GeomStore,
    curve: CurveId,
    surface: SurfaceId,
    plan: Option<&Plan>,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (Curve::Intersection(branch), Surface::Plane(plane)) =
        (geom.curve(curve), geom.surface(surface))
    else {
        return Ok(false);
    };
    // The entire carrier lies on each support. This excludes no point at
    // tangency and asserts nothing about trim membership or orientation.
    for support in &branch.surfaces {
        let excluded = match geom.surface(*support) {
            Surface::Cylinder(cylinder) => {
                cylinder_excludes_plane(cylinder, &plane.origin, &plane.normal, dec)?
            }
            Surface::Torus(torus) => torus_excludes_plane(torus, plane, dec)?,
            _ => false,
        };
        if excluded {
            return Ok(true);
        }
    }
    if let Some(plan) = plan {
        return cylinder_torus_excludes_plane(&geom.position(branch.witness), plane, plan, dec);
    }
    Ok(false)
}

/// A circle on a cylinder or a cone whose axis is square to the circle's plane.
/// The plane cuts the support in a second circle, so the meeting is that of two
/// circles in one plane: at most one square root over the coefficients.
fn circle_square_to_axis(
    form: &CurveForm,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Option<Solutions>, Refusal> {
    let (
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        },
        _,
    ) = (form, surface)
    else {
        return Ok(None);
    };
    let rational = center.as_rational().is_some()
        && normal.as_rational().is_some()
        && radius_sq.rational_ref().is_some()
        && surface.has_rational_definition();
    let (origin, axis) = match surface {
        Surface::Cylinder(cylinder) => (&cylinder.origin, &cylinder.axis),
        // A rational cone keeps its rational elimination.
        Surface::Cone(cone) if !rational => (&cone.apex, &cone.axis),
        _ => return Ok(None),
    };
    // Parallel normals use the circular section below. A circle plane parallel
    // to the cylinder axis can first be excluded by its distance from that axis.
    if !normal
        .cross(axis)
        .norm_squared()
        .rational_ref()
        .is_some_and(Rational::is_zero)
    {
        if let Surface::Cylinder(cylinder) = surface
            && cylinder_excludes_plane(cylinder, center, normal, dec)?
        {
            return Ok(Some(Solutions::Points(Vec::new())));
        }
        return Ok(None);
    }
    let offset = origin.minus(center);
    let section_sq = match surface {
        Surface::Cone(cone) => {
            &cone.slope.square() * &(&offset.dot(axis).square() / &axis.norm_squared())
        }
        Surface::Cylinder(cylinder) => cylinder.radius_sq.clone(),
        _ => unreachable!("matched above"),
    };
    let radial = offset.minus(&normal.scaled(&(offset.dot(normal) / normal.norm_squared())));
    let distance_sq = radial.norm_squared();
    if sign(&distance_sq, dec)? == Sign::Zero {
        return Ok(Some(
            if sign(&(radius_sq - &section_sq), dec)? == Sign::Zero {
                Solutions::Contained
            } else {
                Solutions::Points(Vec::new())
            },
        ));
    }
    // The radical plane proves separation without eliminating world coordinates.
    // Nonempty rational intersections retain the original solver's RUR witnesses.
    let fraction =
        (&(&distance_sq + radius_sq) - &section_sq) / (&Real::from_i64(2) * &distance_sq);
    let height_numerator = radius_sq - &(&fraction.square() * &distance_sq);
    let height = sign(&height_numerator, dec)?;
    if height == Sign::Negative {
        return Ok(Some(Solutions::Points(Vec::new())));
    }
    if rational || !matches!(surface, Surface::Cone(_)) {
        return Ok(None);
    }
    let middle = center.plus(&radial.scaled(&fraction));
    if height == Sign::Zero {
        return Ok(Some(Solutions::Points(vec![middle])));
    }
    let side = normal.cross(&radial);
    let reach = (&height_numerator / &side.norm_squared()).sqrt();
    let side = side.scaled(&reach);
    Ok(Some(Solutions::Points(vec![
        middle.plus(&side),
        middle.plus(&side.scaled(&Real::from_i64(-1))),
    ])))
}

// Encloses the circle's axis-aligned box relative to the apex and evaluates
// the double cone's equation there. A strictly signed value proves that no
// point of the circle meets either nappe; zero in the enclosure proves nothing.
// Rational pairs keep the direct solver and its accounting. An algebraic pair
// far from the cone would otherwise eliminate its coefficients first.
fn circle_misses_cone(
    form: &CurveForm,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        },
        Surface::Cone(cone),
    ) = (form, surface)
    else {
        return Ok(false);
    };
    if center.as_rational().is_some()
        && normal.as_rational().is_some()
        && radius_sq.rational_ref().is_some()
        && surface.has_rational_definition()
    {
        return Ok(false);
    }
    let mut local = cone.clone();
    local.apex = Point3::origin();
    let Some(implicit) = Surface::Cone(local).implicit() else {
        return Ok(false);
    };
    let enclosed = (|| {
        let radius_sq = dec.enclose_at(radius_sq, 128)?;
        let normal_sq = normal.norm_squared();
        let offset = center.minus(&cone.apex);
        let mut bounds = Vec::with_capacity(3);
        for (n, x) in [
            (&normal.x, &offset.x),
            (&normal.y, &offset.y),
            (&normal.z, &offset.z),
        ] {
            let factor = dec.enclose_at(&(&Real::one() - &(&n.square() / &normal_sq)), 128)?;
            let Some(width) = (&radius_sq * &factor).sqrt() else {
                return Ok(None);
            };
            let x = dec.enclose_at(x, 128)?;
            bounds.push((&x - &width).hull(&(&x + &width)));
        }
        implicit.eval_ball(&bounds, dec).map(Some)
    })();
    // The exclusion is optional. An unsettled enclosure keeps the solver.
    match enclosed {
        Ok(value) => Ok(value.is_some_and(|value| !value.contains_zero())),
        Err(refusal) if refusal.code == "numbers.deadline" => Err(refusal),
        Err(_) => Ok(false),
    }
}

/// Meets an outer torus sheet through its complete quartic carrier, keeping
/// only hits on the outer sheet. A hit on the axis is the carrier's
/// self-intersection, and a contained curve must be a whole coaxial circle.
fn outer_sheet(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    sheet: &catallax_shapes::TorusSheet,
    construction: PointConstruction,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    let carrier = geom.add_surface(Surface::Torus(catallax_shapes::Torus {
        center: sheet.center.clone(),
        axis: sheet.axis.clone(),
        major: sheet.major.clone(),
        minor: sheet.minor.clone(),
        ref_dir: sheet.ref_dir.clone(),
    }));
    let contact_surface = if matches!(geom.curve(c), Curve::Ray(_)) {
        s
    } else {
        carrier
    };
    let answer = intersect_with(geom, c, carrier, contact_surface, construction, dec)?;
    let hits = match answer.value {
        CurveSurface::Disjoint => return Ok(answer),
        CurveSurface::Contained => {
            let coaxial = match query::form(geom, c, dec)? {
                CurveForm::Circle { center, normal, .. } => {
                    sign(&normal.cross(&sheet.axis).norm_squared(), dec)? == Sign::Zero
                        && sign(
                            &center
                                .minus(&sheet.center)
                                .cross(&sheet.axis)
                                .norm_squared(),
                            dec,
                        )? == Sign::Zero
                }
                _ => false,
            };
            if !coaxial {
                return Err(Refusal::new(
                    "intersect.partial-containment-required",
                    "a curve on a spindle carrier may leave its outer sheet",
                ));
            }
            // A coaxial circle on the carrier lies on one sheet; test one point.
            let point = geom.curve(c).parameter_origin(geom);
            return match geom.side_of(s, &point, dec) {
                Outcome::ProvenCoincident(_) => {
                    Ok(Answer::with_marks(CurveSurface::Contained, answer.marks))
                }
                Outcome::Proven(_) => Ok(Answer::with_marks(CurveSurface::Disjoint, answer.marks)),
                Outcome::Refused(e) => Err(e),
                Outcome::NotExact(n) => Err(Refusal::from(n)),
            };
        }
        CurveSurface::Meets(hits) => hits,
    };
    let mut kept = Vec::with_capacity(hits.len());
    for hit in hits {
        let position = geom.position(hit.point);
        let d = position.minus(&sheet.center);
        let height = d.dot(&sheet.axis);
        let radial = d.minus(&sheet.axis.scaled(&(&height / &sheet.axis.norm_squared())));
        if sign(&radial.norm_squared(), dec)? == Sign::Zero {
            // TorusSheet requires positive radial distance. These axis nodes
            // belong only to its quartic carrier, not to the regular support.
            continue;
        }
        match geom.side_of(s, &position, dec) {
            Outcome::ProvenCoincident(_) => kept.push(hit),
            Outcome::Proven(_) => {}
            Outcome::Refused(e) => return Err(e),
            Outcome::NotExact(n) => return Err(Refusal::from(n)),
        }
    }
    Ok(Answer::with_marks(
        if kept.is_empty() {
            CurveSurface::Disjoint
        } else {
            CurveSurface::Meets(kept)
        },
        answer.marks,
    ))
}

fn ray_endpoint(
    geom: &GeomStore,
    c: CurveId,
    position: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let Curve::Ray(ray) = geom.curve(c) else {
        return Ok(false);
    };
    let line = ray.carrier();
    Ok(sign(&position.minus(&line.origin).dot(&line.dir), dec)? == Sign::Zero)
}

fn ray_hit_is_tangent(
    geom: &GeomStore,
    c: CurveId,
    s: SurfaceId,
    position: &Point3,
    proved_tangent: bool,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if !matches!(geom.curve(c), Curve::Ray(_)) {
        return Ok(false);
    }
    if geom
        .facts()
        .holds(FactKind::Tangent, GeomKey::Curve(c), GeomKey::Surface(s))
        && known_tangent(geom, c, s, position)
    {
        dec.note_fact_decision();
        return Ok(true);
    }
    Ok(proved_tangent || ray_endpoint(geom, c, position, dec)?)
}

fn record_tangent(geom: &mut GeomStore, c: CurveId, s: SurfaceId, point: catallax_shapes::PointId) {
    geom.record_fact(Fact {
        kind: FactKind::Tangent,
        a: GeomKey::Curve(c),
        b: GeomKey::Surface(s),
        at: Some(GeomKey::Point(point)),
        origin: FactOrigin::Construction("intersect.curve-surface"),
    });
}

fn publish_finite_hit(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    position: Point3,
    tangent: bool,
) -> CurveHit {
    let point = geom.add_point(PointDef::Meet(Meet {
        of: MeetOf::CurveSurface(c, s),
        position: Position::Closed(position),
    }));
    let contact = if tangent {
        record_tangent(geom, c, s, point);
        Contact::Tangent
    } else {
        Contact::Crossing
    };
    CurveHit { point, contact }
}

// A finite support's proved crossings with a curve's whole supporting line. The
// curve may keep less of that line: a cone generator is one ray. Meeting points
// record their incidence, which ties each to this support and its closed chart,
// so a crossing off the curve is dropped before it gets one.
fn finite_hits(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    positions: Vec<Point3>,
    bezier_coplanar_touch: Option<bool>,
    plan: &Option<Arc<Plan>>,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    let mut candidates = vec![];
    for position in positions {
        if keep_branch(geom, c, s, &position, plan, dec)? {
            let tangent = if let Some(coplanar_touch) = bezier_coplanar_touch {
                ray_hit_is_tangent(geom, c, s, &position, coplanar_touch, dec)?
            } else {
                false
            };
            candidates.push((position, tangent));
        }
    }
    if candidates.is_empty() {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    let hits = candidates
        .into_iter()
        .map(|(position, tangent)| publish_finite_hit(geom, c, s, position, tangent))
        .collect();
    Ok(Answer::exact(CurveSurface::Meets(hits)))
}

pub(super) fn intersect(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    framed: bool,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    intersect_with(
        geom,
        c,
        s,
        s,
        if framed {
            PointConstruction::Framed
        } else {
            PointConstruction::Canonical
        },
        dec,
    )
}

pub(super) fn with_line_parameter(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    intersect_with(geom, c, s, s, PointConstruction::LineParameter, dec)
}

pub(super) fn plane_points(
    geom: &mut GeomStore,
    curve: CurveId,
    plane: Plane,
    dec: &mut Decider,
) -> Answered<Option<Vec<catallax_shapes::PointId>>> {
    dec.check_deadline()?;
    let surface = geom.add_surface(Surface::Plane(plane));
    if matches!(geom.curve(curve), Curve::Circle(_))
        && let Some(Solutions::Points(points)) =
            algebraic_circle_plane(&query::form(geom, curve, dec)?, geom.surface(surface), dec)?
    {
        // The chord formula gives all the points. The drawing orders cuts
        // after clipping them to the stroke.
        return Ok(Answer::exact(Some(
            points
                .into_iter()
                .map(|point| {
                    geom.add_point(PointDef::Meet(Meet {
                        of: MeetOf::CurveSurface(curve, surface),
                        position: Position::Closed(point),
                    }))
                })
                .collect(),
        )));
    }
    let construction = match geom.curve(curve) {
        Curve::Line(_) | Curve::Ray(_) => PointConstruction::LineParameter,
        _ => PointConstruction::Framed,
    };
    let hits = intersect_with(geom, curve, surface, surface, construction, dec)?;
    let points = match hits.value {
        CurveSurface::Disjoint => Some(Vec::new()),
        CurveSurface::Contained => None,
        CurveSurface::Meets(hits) => Some(hits.into_iter().map(|hit| hit.point).collect()),
    };
    Ok(Answer::with_marks(points, hits.marks))
}

fn contained_carrier(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    form: &CurveForm,
    shared_sphere: bool,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    let Surface::Cone(target) = geom.surface(s) else {
        return Ok(Answer::exact(CurveSurface::Contained));
    };
    match form {
        CurveForm::Ellipse { center, .. } if shared_sphere || geom.is_shared_sphere_ellipse(c) => {
            let inside = query::surface_domain(geom.surface(s), center, dec)?;
            return Ok(Answer::exact(if inside {
                CurveSurface::Contained
            } else {
                CurveSurface::Disjoint
            }));
        }
        CurveForm::Line { dir, .. } => {
            if let Curve::Ray(ray) = geom.curve(c) {
                let apex = &ray.carrier().origin;
                let height = sign(&apex.minus(&target.apex).dot(&target.axis), dec)?;
                let rate = sign(&dir.dot(&target.axis), dec)?;
                match (rate == Sign::Positive, height) {
                    (true, Sign::Zero | Sign::Positive) => {
                        return Ok(Answer::exact(CurveSurface::Contained));
                    }
                    (false, Sign::Negative) => return Ok(Answer::exact(CurveSurface::Disjoint)),
                    (false, Sign::Zero) => {
                        let position = apex.clone();
                        let tangent = ray_hit_is_tangent(geom, c, s, &position, true, dec)?;
                        let hit = publish_finite_hit(geom, c, s, position, tangent);
                        return Ok(Answer::exact(CurveSurface::Meets(vec![hit])));
                    }
                    _ => {}
                }
                return Err(Refusal::new(
                    "intersect.partial-containment-required",
                    "the cone's retained nappe contains only part of the generator ray",
                ));
            }
            return Err(Refusal::new(
                "intersect.partial-containment-required",
                "a complete generator line is only partly on the cone's retained nappe",
            ));
        }
        _ => {}
    }
    Ok(Answer::exact(CurveSurface::Contained))
}

fn intersect_with(
    geom: &mut GeomStore,
    c: CurveId,
    s: SurfaceId,
    contact_surface: SurfaceId,
    construction: PointConstruction,
    dec: &mut Decider,
) -> Answered<CurveSurface> {
    let framed = matches!(construction, PointConstruction::Framed);
    if let Surface::TorusSheet(sheet) = geom.surface(s) {
        let sheet = sheet.clone();
        if matches!(geom.curve(c), Curve::Ray(_)) {
            let mut staged = geom.clone();
            let mut answer = outer_sheet(&mut staged, c, s, &sheet, construction, dec)?;
            if let CurveSurface::Meets(hits) = &mut answer.value {
                for hit in hits {
                    let PointDef::Meet(Meet {
                        of: MeetOf::CurveSurface(_, carrier),
                        position: Position::Closed(position),
                    }) = staged.point(hit.point)
                    else {
                        unreachable!("ray hit on the torus carrier must be closed");
                    };
                    hit.point = geom.add_point(PointDef::Meet(Meet {
                        of: MeetOf::CurveSurface(c, s),
                        position: Position::Closed(position.clone()),
                    }));
                    if hit.contact == Contact::Tangent
                        && known_tangent(&staged, c, *carrier, position)
                    {
                        record_tangent(geom, c, s, hit.point);
                    }
                }
            }
            return Ok(answer);
        }
        return outer_sheet(geom, c, s, &sheet, construction, dec);
    }
    let plan = query::validate(geom, c, dec)?;
    if geom
        .facts()
        .holds(FactKind::Incident, GeomKey::Curve(c), GeomKey::Surface(s))
    {
        dec.note_fact_decision();
        return Ok(Answer::exact(CurveSurface::Contained));
    }
    let form = query::form(geom, c, dec)?;
    let shared_sphere = plan.as_ref().is_some_and(|plan| plan.shared_sphere);
    if matches!(construction, PointConstruction::LineParameter)
        && let CurveForm::Line { dir, .. } = &form
        && sign(&dir.norm_squared(), dec)? == Sign::Zero
    {
        return Err(Refusal::new(
            "shapes.zero-vector",
            "a line parameter requires a nonzero direction",
        ));
    }
    if let Some(answer) = crate::bezier_curve::hits(geom, c, s, dec)? {
        return Ok(Answer::exact(answer));
    }
    if let Some(answer) = crate::bezier_curve::conic_hits(geom, c, s, dec)? {
        return Ok(Answer::exact(answer));
    }
    if let Some(answer) = crate::spline_plane::hits(geom, c, s, dec)? {
        return Ok(Answer::exact(answer));
    }
    if spline_patch::disjoint(geom, c, s, dec)? {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    if let Some(answer) = spline_patch::meetings(geom, c, s, dec)? {
        return Ok(Answer::exact(answer));
    }
    if matches!(form, CurveForm::Branch) && branch_plane_disjoint(geom, c, s, plan.as_deref(), dec)?
    {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    if let Some(answer) = circular_section(geom, c, s, &form, dec)? {
        return Ok(Answer::exact(answer));
    }
    if circle_misses_cone(&form, geom.surface(s), dec)? {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    if let (CurveForm::Line { origin, dir }, Surface::BSpline(support)) = (&form, geom.surface(s)) {
        if support.misses_line(origin, dir, dec)? {
            return Ok(Answer::exact(CurveSurface::Disjoint));
        }
        if let (Curve::Ray(ray), catallax_shapes::SplineSupport::BezierExtrusion(patch)) =
            (geom.curve(c), support)
        {
            let (positions, coplanar_touch) = patch.ray_hits_with_contact(ray, dec)?;
            return finite_hits(geom, c, s, positions, Some(coplanar_touch), &plan, dec);
        }
        let hits = match support.line_hits(origin, dir, dec) {
            // A line along a swept wall lies in the wall or passes it by.
            Err(refusal)
                if refusal.code == "shapes.rational-patch-unproven"
                    && let catallax_shapes::SplineSupport::RationalPatch(patch) = support =>
            {
                match patch.holds_swept_line(origin, dir, dec)? {
                    Some(true) => return Ok(Answer::exact(CurveSurface::Contained)),
                    Some(false) => return Ok(Answer::exact(CurveSurface::Disjoint)),
                    None => return Err(refusal),
                }
            }
            answer => answer?,
        };
        if let Some(positions) = hits {
            return finite_hits(geom, c, s, positions, None, &plan, dec);
        }
    }
    if let Curve::PatchSection(branch) = geom.curve(c)
        && let Some(surface) = catallax_shapes::SectionSurface::of(geom.surface(s))
    {
        if surface
            .surface()
            .same_definition(&branch.surface().surface())
        {
            return Ok(Answer::exact(CurveSurface::Contained));
        }
        let Some(contacts) = branch.surface_contacts(&surface, dec)? else {
            return Ok(Answer::exact(CurveSurface::Contained));
        };
        let mut hits = Vec::with_capacity(contacts.len());
        for (position, touches) in contacts {
            if keep_branch(geom, c, s, &position, &plan, dec)? {
                hits.push(publish_finite_hit(geom, c, s, position, touches));
            }
        }
        return Ok(Answer::exact(if hits.is_empty() {
            CurveSurface::Disjoint
        } else {
            CurveSurface::Meets(hits)
        }));
    }
    let on_wall = match geom.curve(c) {
        Curve::PatchSection(branch) => {
            let branch = branch.clone();
            crate::wall_section::meetings(&branch, geom.surface(s), dec)?
        }
        _ => crate::wall_section::conic_meetings(geom, c, s, dec)?
            .map(crate::wall_section::Meetings::Points),
    };
    if let Some(found) = on_wall {
        let contacts = match found {
            crate::wall_section::Meetings::Contained => {
                return Ok(Answer::exact(CurveSurface::Contained));
            }
            crate::wall_section::Meetings::Points(contacts) => contacts,
        };
        let mut hits = Vec::with_capacity(contacts.len());
        for (position, touches) in contacts {
            if keep_branch(geom, c, s, &position, &plan, dec)? {
                hits.push(publish_finite_hit(geom, c, s, position, touches));
            }
        }
        return Ok(Answer::exact(if hits.is_empty() {
            CurveSurface::Disjoint
        } else {
            CurveSurface::Meets(hits)
        }));
    }
    // No exact solver meets a spline curve with an atlas; a proved separation
    // of the curve's spans from the atlas's charts settles a disjoint pair.
    if let (
        Curve::BSpline(spline),
        Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(atlas)),
    ) = (geom.curve(c), geom.surface(s))
        && atlas.proves_apart_from_curve(spline, dec)?
    {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    if let Some(answer) = circle_patch::hits(geom, c, s, &plan, dec)? {
        return Ok(answer);
    }
    let implicit = geom.implicit(s).ok_or_else(|| {
        Refusal::new(
            "intersect.parametric-surface",
            "this intersection needs a finite parametric surface solver",
        )
    })?;
    // Framed callers opt into direct conic points; canonical callers retain
    // their original implicit witnesses and file bounds.
    // A plane's section of a torus at an angle to its axis is a branch rather
    // than a circle. It meets a plane on the two planes' line below, and a
    // torus through the general elimination. Any other surface would take that
    // elimination too, which runs for minutes on these quartics, so it
    // refuses as a pair without a closed form does.
    if matches!(form, CurveForm::Branch)
        && let Curve::Intersection(section) = geom.curve(c)
        && let [a, b] = section.surfaces.map(|id| geom.surface(id))
        && matches!(
            (a, b),
            (Surface::Plane(_), Surface::Torus(_)) | (Surface::Torus(_), Surface::Plane(_))
        )
        && !section.surfaces.contains(&s)
        && !matches!(geom.surface(s), Surface::Plane(_) | Surface::Torus(_))
    {
        return Err(Refusal::new(
            "intersect.traced-pair-required",
            "a plane's section of a torus meets only planes and tori",
        ));
    }
    let solutions = if framed && let Some(solutions) = conic_section_plane(geom, c, s, dec)? {
        solutions
    } else if let Some(solutions) = circle_square_to_axis(&form, geom.surface(s), dec)? {
        solutions
    } else if (framed || matches!(geom.curve(c), Curve::Circle(_)))
        && let Some(solutions) = algebraic_circle_plane(&form, geom.surface(s), dec)?
    {
        solutions
    } else if framed && let Some(solutions) = ellipse_plane(&form, geom.surface(s), dec)? {
        solutions
    } else if let CurveForm::Line { origin, dir } = &form
        && (matches!(construction, PointConstruction::LineParameter)
            || !geom.surface(s).has_rational_definition()
            || !rational_line(origin, dir))
    {
        // A line meets a surface in the roots of one polynomial in its own
        // parameter. Only a rational line on a rational surface keeps its
        // eliminated world coordinates, whose arithmetic is all rational.
        algebraic_line(origin, dir, geom.surface(s), implicit, dec)?
    } else if let Some((origin, direction, torus)) = plane_torus_line(geom, c, s, dec)? {
        let equation = geom.implicit(torus).expect("a torus has an equation");
        algebraic_line(&origin, &direction, geom.surface(torus), equation, dec)?
    } else if matches!(form, CurveForm::Branch)
        && let Some(solutions) = shared_axis::meetings(geom, c, s, dec)?
    {
        solutions
    } else {
        let equations = carrier_equations(geom, c, &form, plan.as_deref(), dec)?;
        solve::intersections(&equations, implicit, dec)?
    };
    let Solutions::Points(points) = solutions else {
        return contained_carrier(geom, c, s, &form, shared_sphere, dec);
    };
    let mut candidates = vec![];
    for position in points {
        if keep_branch(geom, c, s, &position, &plan, dec)? {
            candidates.push(Candidate {
                position,
                contact: Contact::Crossing,
                proven_tangent: false,
                location: None,
            });
        }
    }
    if candidates.is_empty() {
        return Ok(Answer::exact(CurveSurface::Disjoint));
    }
    let open_conic = matches!(
        form,
        CurveForm::Parabola { .. } | CurveForm::Hyperbola { .. }
    );
    if let Surface::Plane(plane) = geom.surface(s)
        && let Some(hits) = conic_crossings(geom, c, &form, plane, &candidates, dec)?
    {
        let hits = hits
            .into_iter()
            .map(|(position, contact)| {
                let point = geom.add_point(PointDef::Meet(Meet {
                    of: MeetOf::CurveSurface(c, s),
                    position: Position::Closed(position),
                }));
                if contact == Contact::Tangent {
                    record_tangent(geom, c, s, point);
                }
                CurveHit { point, contact }
            })
            .collect();
        return Ok(Answer::exact(CurveSurface::Meets(hits)));
    }
    let charts = if matches!(form, CurveForm::Line { .. }) || open_conic {
        vec![]
    } else {
        query::charts(geom, c, dec).map_err(Refusal::from)?
    };
    let recorded_contact = geom.facts().holds(
        FactKind::Tangent,
        GeomKey::Curve(c),
        GeomKey::Surface(contact_surface),
    );
    for candidate in &mut candidates {
        if recorded_contact && known_tangent(geom, c, contact_surface, &candidate.position) {
            dec.note_fact_decision();
            candidate.contact = Contact::Tangent;
            candidate.proven_tangent = true;
            continue;
        }
        if ray_endpoint(geom, c, &candidate.position, dec)? {
            candidate.contact = Contact::Tangent;
            candidate.proven_tangent = true;
            continue;
        }
        let answer = if let CurveForm::Line { dir, .. } = &form {
            match sign(
                &geom
                    .surface(s)
                    .normal_at(&candidate.position, dec)?
                    .dot(dir),
                dec,
            ) {
                Ok(Sign::Zero) if matches!(geom.surface(s), catallax_shapes::Surface::Torus(_)) => {
                    match chart::line_local(&candidate.position, dir, dec) {
                        Ok(local) => contact(
                            std::slice::from_ref(&local),
                            &candidate.position,
                            implicit,
                            None,
                            dec,
                        ),
                        Err(e) => Err(Failure::Refused(e)),
                    }
                }
                Ok(Sign::Zero) => Ok(Contact::Tangent),
                Ok(_) => Ok(Contact::Crossing),
                Err(e) => Err(e),
            }
        } else if open_conic {
            match chart::conic_local(&form, &candidate.position, dec) {
                Ok(local) => contact(
                    std::slice::from_ref(&local),
                    &candidate.position,
                    implicit,
                    None,
                    dec,
                ),
                Err(e) => Err(Failure::Refused(e)),
            }
        } else {
            contact(
                &charts,
                &candidate.position,
                implicit,
                framed.then_some(&mut candidate.location),
                dec,
            )
        };
        // An undecided contact refuses: calling it a tangency would change
        // the crossing parity that later stages count.
        candidate.contact = answer.map_err(Refusal::from)?;
        candidate.proven_tangent = candidate.contact == Contact::Tangent;
    }
    let origin = if charts.is_empty() {
        None
    } else {
        Some(
            chart::locate(&charts, &geom.curve(c).parameter_origin(geom), dec)
                .map_err(Refusal::from)?,
        )
    };
    let mut sorted: Vec<Candidate> = vec![];
    for mut candidate in candidates {
        let mut i = 0;
        loop {
            if i == sorted.len() {
                sorted.push(candidate);
                break;
            }
            match compare(
                &mut candidate,
                &mut sorted[i],
                &form,
                &charts,
                &origin,
                framed,
                dec,
            ) {
                Ok(std::cmp::Ordering::Less) => {
                    sorted.insert(i, candidate);
                    break;
                }
                Ok(std::cmp::Ordering::Greater) => i += 1,
                Ok(std::cmp::Ordering::Equal) => {
                    sorted[i].contact = Contact::Tangent;
                    sorted[i].proven_tangent &= candidate.proven_tangent;
                    break;
                }
                // An undecided order refuses: merging two hits into one
                // tangent hit would drop a crossing without a proof.
                Err(e) => return Err(Refusal::from(e)),
            }
        }
    }
    let hits = sorted
        .into_iter()
        .map(|candidate| {
            let point = geom.add_point(PointDef::Meet(Meet {
                of: MeetOf::CurveSurface(c, s),
                position: Position::Closed(candidate.position),
            }));
            if candidate.proven_tangent {
                record_tangent(geom, c, s, point);
            }
            CurveHit {
                point,
                contact: candidate.contact,
            }
        })
        .collect();
    Ok(Answer::exact(CurveSurface::Meets(hits)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};
    use catallax_shapes::{Cone, Line, RPoint3, RVector3, Surface, Torus};

    fn point(x: i64, y: i64, z: i64) -> RPoint3 {
        RPoint3::new(r(x), r(y), r(z))
    }
    fn vector(x: i64, y: i64, z: i64) -> RVector3 {
        RVector3::new(r(x), r(y), r(z))
    }

    #[test]
    fn line_parameters_keep_inner_and_outer_torus_tangencies() {
        let (_, work) = with_operation_budget(20_000_000, || {
            for speed in [1, -3] {
                for (x_squared, expected) in [(139, 0), (140, 1), (141, 2), (252, 1), (253, 0)] {
                    let mut geom = GeomStore::new();
                    let surface = geom.add_surface(Surface::Torus(Torus {
                        center: point(0, 7, 0).into(),
                        axis: vector(0, 1, 0).into(),
                        major: Real::from_i64(14),
                        minor: Real::from_i64(2),
                        ref_dir: vector(1, 0, 0).into(),
                    }));
                    let curve = geom.add_curve(Curve::Line(Line {
                        origin: Point3::new(
                            Real::from_i64(x_squared).sqrt(),
                            Real::zero(),
                            Real::from_i64(2),
                        ),
                        dir: vector(0, speed, 0).into(),
                    }));
                    let mut dec = Decider::default();
                    let answer = crate::intersect_curve_surface_with_line_parameter(
                        &mut geom, curve, surface, &mut dec,
                    )
                    .unwrap();
                    assert!(answer.marks.is_empty());
                    let hits = match answer.value {
                        CurveSurface::Disjoint => vec![],
                        CurveSurface::Meets(hits) => hits,
                        CurveSurface::Contained => panic!("a line is not contained in this torus"),
                    };
                    assert_eq!(hits.len(), expected, "x^2={x_squared}, speed={speed}");
                    for hit in hits {
                        assert_eq!(
                            hit.contact,
                            if expected == 1 {
                                Contact::Tangent
                            } else {
                                Contact::Crossing
                            },
                        );
                        if expected == 1 {
                            assert_eq!(
                                sign(
                                    &(&geom.position(hit.point).y - &Real::from_i64(7)),
                                    &mut dec,
                                )
                                .unwrap(),
                                Sign::Zero,
                            );
                        }
                    }
                }
            }
        });
        assert!(!work.exhausted);
    }

    // The charts locate each hit on the curve and read its contact and its
    // place there. The plane alone gives the same answer.
    #[test]
    fn a_plane_alone_orders_a_conics_hits_as_its_charts_do() {
        let root = |n: i64| Real::from_i64(n).sqrt();
        let whole = Real::from_i64;
        let mut geom = GeomStore::new();
        let mut curves = vec![
            geom.add_curve(Curve::Circle(Circle {
                center: point(1, 0, 3).into(),
                normal: vector(0, 0, 2).into(),
                radius_sq: whole(2),
                ref_dir: vector(1, 1, 0).into(),
            })),
            geom.add_curve(Curve::Circle(Circle {
                center: Point3::new(root(3), whole(0), whole(3)),
                normal: vector(0, 0, -1).into(),
                radius_sq: root(5),
                ref_dir: vector(0, 1, 0).into(),
            })),
            geom.add_curve(Curve::Ellipse(Ellipse {
                center: point(1, 0, 3).into(),
                normal: vector(0, 0, -3).into(),
                major_dir: vector(2, 1, 0).into(),
                major_sq: whole(4),
                minor_sq: whole(1),
            })),
        ];
        // The same circle's two natural directions, from a witness.
        let cylinder = geom.add_surface(Surface::Cylinder(Cylinder {
            origin: point(1, 0, 0).into(),
            axis: vector(0, 0, 1).into(),
            radius_sq: whole(2),
            ref_dir: vector(1, 0, 0).into(),
        }));
        let floor = geom.add_surface(Surface::Plane(Plane {
            origin: point(0, 0, 3).into(),
            normal: vector(0, 0, 1).into(),
            ref_dir: vector(1, 0, 0).into(),
        }));
        let witness = geom.add_point(PointDef::Explicit(point(0, 1, 3).into()));
        for surfaces in [[cylinder, floor], [floor, cylinder]] {
            curves.push(
                geom.add_curve(Curve::Intersection(catallax_shapes::IntersectionCurve {
                    surfaces,
                    witness,
                })),
            );
        }
        let mut dec = Decider::default();
        let (mut crossings, mut tangencies, mut from_origin) = (0, 0, 0);
        for curve in curves {
            let origin = geom.curve(curve).parameter_origin(&geom);
            let form = query::form(&geom, curve, &mut dec).unwrap();
            let charts = query::charts(&geom, curve, &mut dec).unwrap();
            let at = chart::locate(&charts, &origin, &mut dec).unwrap();
            let mut planes: Vec<(Point3, Vector3)> = Vec::new();
            for normal in [vector(1, 2, 0), vector(-1, 1, 5), vector(1, 1, 0)] {
                for normal in [
                    normal.clone(),
                    RVector3::new(-&normal.x, -&normal.y, -&normal.z),
                ] {
                    planes.push((point(1, 0, 3).into(), normal.clone().into()));
                    planes.push((
                        Point3::new(root(2), whole(0), whole(3)),
                        normal.clone().into(),
                    ));
                    // Through the curve's own origin, and touching the circle.
                    planes.push((origin.clone(), normal.clone().into()));
                    planes.push((point(2, 1, 3).into(), normal.into()));
                }
            }
            for (through, normal) in planes {
                let surface = geom.add_surface(Surface::Plane(Plane {
                    origin: through,
                    normal,
                    ref_dir: vector(0, 0, 1).into(),
                }));
                let CurveSurface::Meets(hits) =
                    crate::intersect_curve_surface(&mut geom, curve, surface, &mut dec)
                        .unwrap()
                        .value
                else {
                    continue;
                };
                let implicit = geom.implicit(surface).unwrap().clone();
                let mut placed: Vec<_> = hits
                    .iter()
                    .map(|hit| {
                        let position = geom.position(hit.point);
                        assert_eq!(
                            contact(&charts, &position, &implicit, None, &mut dec).unwrap(),
                            hit.contact
                        );
                        match hit.contact {
                            Contact::Tangent => tangencies += 1,
                            Contact::Crossing => crossings += 1,
                        }
                        Candidate {
                            position,
                            contact: hit.contact,
                            proven_tangent: false,
                            location: None,
                        }
                    })
                    .collect();
                if let [a, b] = placed.as_mut_slice() {
                    let start = sign(&a.position.minus(&origin).norm_squared(), &mut dec).unwrap();
                    from_origin += usize::from(start == Sign::Zero);
                    assert_eq!(
                        compare(a, b, &form, &charts, &Some(at.clone()), false, &mut dec).unwrap(),
                        std::cmp::Ordering::Less
                    );
                }
            }
        }
        // Every kind occurs: two hits, one touch, and a cut through the origin.
        assert!(
            crossings > 100 && tangencies > 3 && from_origin > 10,
            "{crossings} {tangencies} {from_origin}"
        );
    }

    #[test]
    fn a_line_parameter_refuses_a_zero_direction() {
        let mut geom = GeomStore::new();
        let surface = geom.add_surface(Surface::Plane(Plane {
            origin: point(0, 0, 0).into(),
            normal: vector(0, 1, 0).into(),
            ref_dir: vector(1, 0, 0).into(),
        }));
        let curve = geom.add_curve(Curve::Line(Line {
            origin: point(0, 0, 0).into(),
            dir: vector(0, 0, 0).into(),
        }));
        let (answer, work) = with_operation_budget(0, || {
            crate::intersect_curve_surface_with_line_parameter(
                &mut geom,
                curve,
                surface,
                &mut Decider::default(),
            )
        });
        assert_eq!(answer.unwrap_err().code, "shapes.zero-vector");
        assert!(!work.exhausted);
    }

    fn assert_never_kept(geom: &GeomStore, curve: CurveId, surface: SurfaceId, position: Point3) {
        assert_never_kept_within(geom, curve, surface, position, [0]);
    }
    fn assert_never_kept_within(
        geom: &GeomStore,
        curve: CurveId,
        surface: SurfaceId,
        position: Point3,
        allowances: impl IntoIterator<Item = u64>,
    ) {
        let plan = query::validate(geom, curve, &mut Decider::default()).unwrap();
        let limited = allowances.into_iter().map(|max_work| {
            Decider::new(BudgetPolicy {
                max_precision_bits: 64,
                max_work,
            })
        });
        for (mut decider, limited) in std::iter::once((Decider::default(), false))
            .chain(limited.map(|decider| (decider, true)))
        {
            let answer = keep_branch(geom, curve, surface, &position, &plan, &mut decider);
            assert!(
                matches!(&answer, Ok(false))
                    || (limited
                        && answer
                            .as_ref()
                            .is_err_and(|e| e.code.starts_with("numbers."))),
                "a budget cannot select a candidate on the wrong component: {answer:?}"
            );
        }
    }

    // Viviani's curve: the unit cylinder about z and the radius-two sphere
    // about (1, 0, 0). Its two loops meet at the node (-1, 0, 0), on the
    // divider z = 0 of this legacy quartic plan.
    fn viviani(geom: &mut GeomStore, witness: Point3) -> (CurveId, SurfaceId, SurfaceId) {
        use catallax_shapes::{IntersectionCurve, Sphere};
        let cylinder = geom.add_surface(Surface::Cylinder(
            Cylinder::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                r(1).into(),
                vector(1, 0, 0).into(),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        let sphere = geom.add_surface(Surface::Sphere(Sphere {
            center: point(1, 0, 0).into(),
            axis: vector(0, 0, 1).into(),
            ref_dir: vector(1, 0, 0).into(),
            radius: Real::from_i64(2),
        }));
        let witness = geom.add_point(PointDef::Meet(Meet {
            of: MeetOf::Surfaces(vec![cylinder, sphere]),
            position: Position::Closed(witness),
        }));
        let curve = geom.add_curve(Curve::Intersection(IntersectionCurve {
            surfaces: [cylinder, sphere],
            witness,
        }));
        (curve, cylinder, sphere)
    }
    // The point of Viviani's curve at signed height `z` next to the node.
    fn viviani_near_node(z: &Real) -> Point3 {
        let x = &(&z.square() / &Real::from_i64(2)) - &Real::one();
        let y = (&Real::one() - &x.square()).sqrt();
        Point3::new(x, y, z.clone())
    }

    #[test]
    fn undecided_viviani_loop_sides_never_keep_a_hit() {
        // sqrt(2) less a lower convergent: about 2.8e-62, positive.
        let tiny = &Real::from_i64(2).sqrt()
            - &Real::from_rational(
                Rational::parse("5055923762956339922096065927393").unwrap()
                    / Rational::parse("3575077977948634627394046618865").unwrap(),
            );
        let allowances = (0..400).step_by(5).chain([1_000, 10_000, 100_000]);
        // An undecided candidate side: the candidate lies on the lower loop.
        let mut geom = GeomStore::new();
        let (curve, cylinder, sphere) = viviani(&mut geom, point(1, 0, 2).to_real());
        let plan = query::validate(&geom, curve, &mut Decider::default()).unwrap();
        assert!(plan.unwrap().divider.as_ref().unwrap().canonical_direction);
        for surface in [cylinder, sphere] {
            let lower = viviani_near_node(&-&tiny);
            assert_never_kept_within(&geom, curve, surface, lower, allowances.clone());
        }
        // An undecided witness side: the witness is on the upper loop next to
        // the node and the candidate lies plainly on the lower loop.
        let mut geom = GeomStore::new();
        let (curve, cylinder, sphere) = viviani(&mut geom, viviani_near_node(&tiny));
        for surface in [cylinder, sphere] {
            let lower = point(1, 0, -2).to_real();
            assert_never_kept_within(&geom, curve, surface, lower, allowances.clone());
        }
    }

    // A limited answer either refuses with a numbers code or is the exact answer.
    fn assert_exact_or_refused(
        mut build: impl FnMut(&mut GeomStore) -> (CurveId, SurfaceId),
        limited: BudgetPolicy,
    ) {
        let mut geom = GeomStore::new();
        let (curve, surface) = build(&mut geom);
        let exact = intersect(&mut geom, curve, surface, false, &mut Decider::default()).unwrap();
        assert!(exact.marks.is_empty());
        let contacts = |value: &CurveSurface| match value {
            CurveSurface::Meets(hits) => hits.iter().map(|hit| hit.contact).collect(),
            _ => vec![],
        };
        for framed in [false, true] {
            let mut geom = GeomStore::new();
            let (curve, surface) = build(&mut geom);
            let before = format!("{geom:?}");
            match intersect(
                &mut geom,
                curve,
                surface,
                framed,
                &mut Decider::new(limited),
            ) {
                Ok(answer) => {
                    assert!(answer.marks.is_empty(), "marked answer {:?}", answer.marks);
                    assert_eq!(contacts(&answer.value), contacts(&exact.value));
                }
                Err(e) => {
                    assert!(e.code.starts_with("numbers."), "{e:?}");
                    assert_eq!(format!("{geom:?}"), before, "a refusal adds nothing");
                }
            }
        }
    }

    #[test]
    fn undecided_contacts_refuse_instead_of_becoming_tangent() {
        let three = Real::from_i64(3).sqrt();
        let touching = (&Real::from_i64(3) - &three).square();
        // Two crossings 2^-60 outside a tangency: once marked one tangent and one crossing.
        let crossing =
            (&(&Real::from_i64(3) - &three) + &Real::from(Rational::one().mul_pow2(-60))).square();
        for (offset, radius_sq, bits, work) in [
            (0, &touching, 64, 10_000),
            (1_000_000, &touching, 16, 1_000_000),
            (1_000_000, &crossing, 128, 100_000),
        ] {
            assert_exact_or_refused(
                |geom| {
                    let (built, curve, surface) =
                        circle_and_cone(offset, Real::from_i64(3), 1, radius_sq.clone());
                    *geom = built;
                    (curve, surface)
                },
                BudgetPolicy {
                    max_precision_bits: bits,
                    max_work: work,
                },
            );
        }
    }

    #[test]
    fn undecided_hit_order_refuses_instead_of_merging_two_crossings() {
        // The plane z = 2^-88 crosses Viviani's upper loop twice beside the
        // node. This allowance once merged them into one marked tangent hit.
        for k in [88, 92] {
            assert_exact_or_refused(
                |geom| {
                    let (curve, ..) = viviani(geom, point(1, 0, 2).to_real());
                    let plane = geom.add_surface(Surface::Plane(Plane {
                        origin: Point3::new(
                            Real::zero(),
                            Real::zero(),
                            Real::from(Rational::one().mul_pow2(-k)),
                        ),
                        normal: vector(0, 0, 1).into(),
                        ref_dir: vector(0, 1, 0).into(),
                    }));
                    (curve, plane)
                },
                BudgetPolicy {
                    max_precision_bits: 4096,
                    max_work: 65_536,
                },
            );
        }
    }

    #[test]
    fn uncertain_nappe_cannot_keep_a_negative_cone_hit() {
        let mut geom = GeomStore::new();
        let curve = geom.add_curve(Curve::Line(
            Line::new(
                point(1, 0, 0).into(),
                vector(0, 0, 1).into(),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        let surface = geom.add_surface(Surface::Cone(
            Cone::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                r(1).into(),
                vector(1, 0, 0).into(),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        assert_never_kept(&geom, curve, surface, point(1, 0, -1).to_real());
    }

    // A cone with slope sqrt(3) and apex at the offset, and a horizontal circle
    // of the given squared radius centred at (x, 0, z) from that apex.
    fn circle_and_cone(
        offset: i64,
        x: Real,
        z: i64,
        radius_sq: Real,
    ) -> (GeomStore, CurveId, SurfaceId) {
        let mut dec = Decider::default();
        let shift = |p: [Real; 3]| {
            let [x, y, z] = p;
            Point3::new(
                &x + &Real::from_i64(offset),
                &y - &Real::from_i64(offset),
                &z + &Real::from_i64(offset),
            )
        };
        let mut geom = GeomStore::new();
        let surface = geom.add_surface(Surface::Cone(
            Cone::new(
                shift([Real::zero(), Real::zero(), Real::zero()]),
                vector(0, 0, 1).into(),
                Real::from_i64(3).sqrt(),
                vector(1, 0, 0).into(),
                &mut dec,
            )
            .unwrap(),
        ));
        let curve = geom.add_curve(Curve::Circle(
            Circle::new(
                shift([x, Real::zero(), Real::from_i64(z)]),
                vector(0, 0, 1).into(),
                radius_sq,
                vector(1, 0, 0).into(),
                &mut dec,
            )
            .unwrap(),
        ));
        (geom, curve, surface)
    }

    #[test]
    fn a_circle_away_from_both_nappes_of_an_algebraic_cone_is_excluded_exactly() {
        for offset in [0, 1_000_000] {
            // At height one the cone has radius sqrt(3); the unit circle spans x in [9, 11].
            // The lower nappe is the same distance away at height minus one.
            for z in [1, -1] {
                let (mut geom, curve, surface) =
                    circle_and_cone(offset, Real::from_i64(10), z, Real::one());
                let mut dec = Decider::default();
                let form = query::form(&geom, curve, &mut dec).unwrap();
                assert!(circle_misses_cone(&form, geom.surface(surface), &mut dec).unwrap());
                let answer = intersect(&mut geom, curve, surface, false, &mut dec).unwrap();
                assert!(answer.marks.is_empty());
                assert!(
                    matches!(answer.value, CurveSurface::Disjoint),
                    "offset {offset}, z {z}"
                );
            }
        }
    }

    #[test]
    fn circles_touching_or_crossing_an_algebraic_cone_keep_the_solver() {
        let three = Real::from_i64(3).sqrt();
        for offset in [0, 1_000_000] {
            // Crossing: the unit circle about x = 2 meets the radius sqrt(3) section twice.
            // Touching: the circle about x = 3 has radius 3 - sqrt(3) and touches at x = sqrt(3).
            for (x, radius_sq, expected) in [
                (Real::from_i64(2), Real::one(), 2),
                (Real::from_i64(3), (&Real::from_i64(3) - &three).square(), 1),
            ] {
                let (mut geom, curve, surface) = circle_and_cone(offset, x, 1, radius_sq);
                let mut dec = Decider::default();
                let form = query::form(&geom, curve, &mut dec).unwrap();
                assert!(!circle_misses_cone(&form, geom.surface(surface), &mut dec).unwrap());
                let answer = intersect(&mut geom, curve, surface, false, &mut dec).unwrap();
                let CurveSurface::Meets(hits) = answer.value else {
                    panic!("offset {offset}: expected {expected} hits")
                };
                assert_eq!(hits.len(), expected, "offset {offset}");
                if expected == 1 {
                    assert_eq!(hits[0].contact, Contact::Tangent);
                }
            }
        }
    }

    #[test]
    fn algebraic_circle_plane_chords_keep_hits_on_both_carriers() {
        let root = Real::from_i64(2).sqrt();
        for scale in [1, 3, -2] {
            for plane_scale in [1, -3] {
                for offset in [-4_i64, -2, -1, 0, 1, 2, 4] {
                    let distance = match offset {
                        -2 => -Real::from_i64(13).sqrt(),
                        2 => Real::from_i64(13).sqrt(),
                        _ => Real::from_i64(offset),
                    };
                    let center = Point3 {
                        x: root.clone(),
                        y: Real::zero(),
                        z: Real::zero(),
                    };
                    let normal: Vector3 = vector(scale, 2 * scale, 3 * scale).into();
                    let form = CurveForm::Circle {
                        center: center.clone(),
                        normal: normal.clone(),
                        radius_sq: r(14).into(),
                        ref_dir: vector(2, -1, 0).into(),
                    };
                    let origin = Point3 {
                        x: &root + &distance,
                        y: Real::zero(),
                        z: Real::zero(),
                    };
                    let plane = Surface::Plane(Plane {
                        origin: origin.clone(),
                        normal: vector(plane_scale, 0, 0).into(),
                        ref_dir: vector(0, 1, 0).into(),
                    });
                    let mut dec = Decider::default();
                    let Some(Solutions::Points(points)) =
                        algebraic_circle_plane(&form, &plane, &mut dec).unwrap()
                    else {
                        panic!("algebraic chord was not selected");
                    };
                    let expected = match offset.abs() {
                        4 => 0,
                        2 => 1,
                        _ => 2,
                    };
                    assert_eq!(points.len(), expected);
                    for hit in points {
                        assert_eq!(
                            sign(
                                &(&hit.minus(&center).norm_squared() - &Real::from_i64(14)),
                                &mut dec
                            )
                            .unwrap(),
                            Sign::Zero
                        );
                        assert_eq!(sign(&(&hit.x - &origin.x), &mut dec).unwrap(), Sign::Zero);
                        assert_eq!(
                            sign(&hit.minus(&center).dot(&normal), &mut dec).unwrap(),
                            Sign::Zero
                        );
                    }
                }
            }
        }
        let rational = CurveForm::Circle {
            center: point(0, 0, 0).into(),
            normal: vector(0, 0, 1).into(),
            radius_sq: r(4).into(),
            ref_dir: vector(1, 0, 0).into(),
        };
        let plane = Surface::Plane(Plane {
            origin: point(1, 0, 0).into(),
            normal: vector(1, 0, 0).into(),
            ref_dir: vector(0, 1, 0).into(),
        });
        assert!(
            algebraic_circle_plane(&rational, &plane, &mut Decider::default())
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn a_cone_section_keeps_only_its_retained_nappe_when_cut_by_a_plane() {
        use catallax_numbers::with_operation_budget;
        use catallax_shapes::IntersectionCurve;
        let ((), work) = with_operation_budget(1_000_000, || {
            for reversed in [false, true] {
                let mut geom = GeomStore::new();
                let cone = geom.add_surface(Surface::Cone(Cone {
                    apex: point(0, 0, 0).into(),
                    axis: vector(0, 0, 2).into(),
                    ref_dir: vector(1, 0, 0).into(),
                    slope: Real::one(),
                }));
                let plane = geom.add_surface(Surface::Plane(Plane {
                    origin: point(1, 0, 0).into(),
                    normal: vector(2, 0, 0).into(),
                    ref_dir: vector(0, 1, 0).into(),
                }));
                let witness = geom.add_point(PointDef::Explicit(point(1, 0, 1).into()));
                let curve = geom.add_curve(Curve::Intersection(IntersectionCurve {
                    surfaces: if reversed {
                        [plane, cone]
                    } else {
                        [cone, plane]
                    },
                    witness,
                }));
                let mut dec = Decider::default();
                for height in [-2, 0, 1, 2] {
                    let cut = geom.add_surface(Surface::Plane(Plane {
                        origin: point(0, 0, height).into(),
                        normal: vector(0, 0, -3).into(),
                        ref_dir: vector(1, 0, 0).into(),
                    }));
                    let answer =
                        crate::intersect_curve_surface_framed(&mut geom, curve, cut, &mut dec)
                            .unwrap();
                    assert!(answer.marks.is_empty());
                    let count = match answer.value {
                        CurveSurface::Disjoint => 0,
                        CurveSurface::Meets(hits) => {
                            for hit in &hits {
                                let p = geom.position(hit.point);
                                assert_eq!(
                                    sign(&(&p.x - &Real::one()), &mut dec).unwrap(),
                                    Sign::Zero
                                );
                                assert_eq!(
                                    sign(&(&p.z - &Real::from_i64(height)), &mut dec).unwrap(),
                                    Sign::Zero
                                );
                                assert_eq!(
                                    sign(
                                        &(&p.y.square() - &Real::from_i64(height * height - 1)),
                                        &mut dec
                                    )
                                    .unwrap(),
                                    Sign::Zero
                                );
                            }
                            hits.len()
                        }
                        CurveSurface::Contained => panic!("a transverse section is finite"),
                    };
                    assert_eq!(
                        count,
                        match height {
                            1 => 1,
                            2 => 2,
                            _ => 0,
                        }
                    );
                }
            }
        });
        assert!(!work.exhausted);
    }

    #[test]
    fn ellipse_plane_chords_respect_nonunit_frames_and_tangency() {
        for scale in [1, -3] {
            for distance in [-4, -2, -1, 0, 1, 2, 4] {
                let root = Real::from_i64(2).sqrt();
                let center = Point3::new(root.clone(), Real::zero(), Real::zero());
                let normal: Vector3 = vector(-2, 0, 2).into();
                let major: Vector3 = vector(scale, 0, scale).into();
                let second = normal.cross(&major);
                let form = CurveForm::Ellipse {
                    center: center.clone(),
                    normal: normal.clone(),
                    major_dir: major.clone(),
                    major_sq: Real::from_i64(8),
                    minor_sq: Real::one(),
                };
                let plane = Surface::Plane(Plane {
                    origin: Point3::new(
                        root + Real::from_i64(distance),
                        Real::zero(),
                        Real::zero(),
                    ),
                    normal: vector(-3, 0, 0).into(),
                    ref_dir: vector(0, 1, 0).into(),
                });
                let mut dec = Decider::default();
                let Some(Solutions::Points(points)) =
                    ellipse_plane(&form, &plane, &mut dec).unwrap()
                else {
                    panic!("ellipse chord expected")
                };
                assert_eq!(
                    points.len(),
                    match distance.abs() {
                        4 => 0,
                        2 => 1,
                        _ => 2,
                    }
                );
                for point in points {
                    let delta = point.minus(&center);
                    let metric = &delta.dot(&major).square()
                        / &(&Real::from_i64(8) * &major.norm_squared())
                        + &delta.dot(&second).square() / &second.norm_squared();
                    assert_eq!(
                        sign(&(&metric - &Real::one()), &mut dec).unwrap(),
                        Sign::Zero
                    );
                    assert_eq!(sign(&delta.dot(&normal), &mut dec).unwrap(), Sign::Zero);
                    assert_eq!(
                        sign(&(&delta.x - &Real::from_i64(distance)), &mut dec).unwrap(),
                        Sign::Zero
                    );
                }
            }
        }
    }

    #[test]
    fn implicit_algebraic_circle_uses_its_chord_instead_of_elimination() {
        use catallax_numbers::with_operation_budget;
        use catallax_shapes::{IntersectionCurve, Sphere};

        let ((), work) = with_operation_budget(1_000_000, || {
            let mut geom = GeomStore::new();
            let root = Real::from_i64(2).sqrt();
            let center = Point3::new(root.clone(), Real::zero(), Real::zero());
            let sphere = geom.add_surface(Surface::Sphere(Sphere {
                center: center.clone(),
                axis: vector(0, 0, 1).into(),
                ref_dir: vector(1, 0, 0).into(),
                radius: Real::one(),
            }));
            let equator = geom.add_surface(Surface::Plane(Plane {
                origin: center.clone(),
                normal: vector(0, 0, 1).into(),
                ref_dir: vector(1, 0, 0).into(),
            }));
            let witness = geom.add_point(PointDef::Explicit(Point3::new(
                root + Real::one(),
                Real::zero(),
                Real::zero(),
            )));
            let curve = geom.add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: [sphere, equator],
                witness,
            }));
            let plane = geom.add_surface(Surface::Plane(Plane {
                origin: center.clone(),
                normal: vector(1, 0, 0).into(),
                ref_dir: vector(0, 1, 0).into(),
            }));
            let mut dec = Decider::default();
            let answer =
                crate::intersect_curve_surface_framed(&mut geom, curve, plane, &mut dec).unwrap();
            assert!(answer.marks.is_empty());
            let CurveSurface::Meets(hits) = answer.value else {
                panic!("two chord endpoints required")
            };
            assert_eq!(hits.len(), 2);
            for hit in hits {
                let p = geom.position(hit.point);
                assert_eq!(
                    sign(&(&p.minus(&center).norm_squared() - &Real::one()), &mut dec).unwrap(),
                    Sign::Zero
                );
                assert_eq!(sign(&p.minus(&center).x, &mut dec).unwrap(), Sign::Zero);
                assert_eq!(sign(&p.z, &mut dec).unwrap(), Sign::Zero);
            }
        });
        assert!(!work.exhausted);
    }

    #[test]
    fn rational_circle_and_cone_pairs_keep_the_direct_solver() {
        let mut dec = Decider::default();
        let cone = Surface::Cone(
            Cone::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                r(1).into(),
                vector(1, 0, 0).into(),
                &mut dec,
            )
            .unwrap(),
        );
        let form = CurveForm::Circle {
            center: point(10, 0, 1).into(),
            normal: vector(0, 0, 1).into(),
            radius_sq: r(1).into(),
            ref_dir: vector(1, 0, 0).into(),
        };
        assert!(!circle_misses_cone(&form, &cone, &mut dec).unwrap());
    }

    #[test]
    fn uncertain_radius_cannot_keep_a_hit_on_the_other_torus_circle() {
        let mut geom = GeomStore::new();
        let plane = geom.add_surface(Surface::Plane(
            catallax_shapes::Plane::new(
                RPoint3::new(r(0), r(0), &r(1) / &r(2)).into(),
                vector(0, 0, 1).into(),
                vector(1, 0, 0).into(),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        let torus = geom.add_surface(Surface::Torus(
            Torus::new(
                point(0, 0, 0).into(),
                vector(0, 0, 1).into(),
                r(3).into(),
                r(1).into(),
                vector(1, 0, 0).into(),
                &mut Decider::default(),
            )
            .unwrap(),
        ));
        let answer =
            crate::intersect_surfaces(&mut geom, plane, torus, &mut Decider::default()).unwrap();
        let crate::SurfacePair::Meets(components) = answer.value else {
            panic!("expected two circular sections")
        };
        let [
            crate::Component::Curve { curve: first, .. },
            crate::Component::Curve { curve: other, .. },
        ] = components.as_slice()
        else {
            panic!("expected two circular sections")
        };
        let position = geom.curve(*other).parameter_origin(&geom);
        assert_never_kept(&geom, *first, plane, position);
    }
    #[test]
    fn framed_hit_order_reuses_locations_without_changing_wrap_or_equal_points() {
        use catallax_numbers::with_operation_budget;
        let mut geom = GeomStore::new();
        let circle = geom.add_curve(Curve::Circle(Circle {
            center: point(0, 0, 0).into(),
            normal: vector(0, 0, 1).into(),
            radius_sq: Real::one(),
            ref_dir: vector(1, 0, 0).into(),
        }));
        let mut dec = Decider::default();
        let form = query::form(&geom, circle, &mut dec).unwrap();
        let charts = query::charts(&geom, circle, &mut dec).unwrap();
        let root = Real::from(catallax_numbers::Rational::from_ratio(1, 2).unwrap()).sqrt();
        let points = [(1, 1), (-1, 1), (-1, -1), (1, -1)];
        let candidates: Vec<_> = points
            .into_iter()
            .map(|(x, y)| Candidate {
                position: Point3::new(
                    &root * &Real::from_i64(x),
                    &root * &Real::from_i64(y),
                    Real::zero(),
                ),
                contact: Contact::Crossing,
                proven_tangent: false,
                location: None,
            })
            .collect();
        let origin = Some(chart::locate(&charts, &candidates[1].position, &mut dec).unwrap());
        let run = |reuse| {
            with_operation_budget(1_000_000, || {
                let mut candidates = candidates.clone();
                let mut answers = vec![];
                let mut dec = Decider::default();
                for _ in 0..3 {
                    for i in 0..candidates.len() {
                        for j in 0..candidates.len() {
                            let mut other = candidates[j].clone();
                            answers.push(
                                compare(
                                    &mut candidates[i],
                                    &mut other,
                                    &form,
                                    &charts,
                                    &origin,
                                    reuse,
                                    &mut dec,
                                )
                                .unwrap(),
                            );
                            candidates[j].location = other.location;
                        }
                    }
                }
                assert!(candidates.iter().all(|c| c.location.is_some() == reuse));
                (answers, candidates)
            })
        };
        let ((cold, _), cold_work) = run(false);
        let ((warm, mut candidates), warm_work) = run(true);
        assert_eq!(cold, warm);
        assert!(!cold_work.exhausted && !warm_work.exhausted);
        assert!(warm_work.used < cold_work.used);
        for (at, exponents) in [
            (point(0, 1, 0), vec![1, 0, 0]),
            (point(0, -1, 0), vec![1, 0, 0]),
            (point(1, 0, 0), vec![0, 1, 0]),
            (point(-1, 0, 0), vec![0, 1, 0]),
        ] {
            let at = at.to_real();
            let polynomial = RealPoly::from_terms(3, vec![(exponents, Real::one())]);
            let mut location = None;
            let cold = contact(&charts, &at, &polynomial, None, &mut dec).unwrap();
            let warm = contact(&charts, &at, &polynomial, Some(&mut location), &mut dec).unwrap();
            assert_eq!(cold, warm);
            // Every chart check at these rational cardinal points is free.
            assert!(location.is_none());
            let mut candidate = Candidate {
                position: at.clone(),
                contact: warm,
                proven_tangent: false,
                location: None,
            };
            let (actual, work) = with_operation_budget(1_000_000, || {
                candidate.location(&charts, true, &mut dec).unwrap()
            });
            assert_eq!(work.used, 0);
            assert!(candidate.location.is_none());
            let expected = chart::locate(&charts, &at, &mut dec).unwrap();
            assert_eq!(actual.0, expected.0);
            assert_eq!(
                sign(&(&actual.1 - &expected.1), &mut dec).unwrap(),
                Sign::Zero
            );
        }
        let mut expired = Decider::default();
        expired.set_deadline(Some(
            std::time::Instant::now() - std::time::Duration::from_secs(1),
        ));
        assert!(
            matches!(candidates[0].location(&charts, true, &mut expired), Err(Failure::Refused(ref e)) if e.code == "numbers.deadline")
        );
        let (result, work) = with_operation_budget(0, || {
            candidates[0].location(&charts, true, &mut Decider::default())
        });
        assert!(matches!(result, Err(Failure::Refused(_))));
        assert!(work.exhausted);
    }
}
