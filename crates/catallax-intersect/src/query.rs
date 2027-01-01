use crate::{
    CurveForm, Cyclic,
    chart::{self, Chart},
    math::*,
    pair::{self, Frame, Plan},
};
use catallax_numbers::{
    Ball, Decider, FactKind, Outcome, Rational, Real, Refusal, Sign, StrictOrder, StrictSign,
};
use catallax_shapes::{
    Apart, BSplineCurve, Curve, CurveId, GeomKey, GeomStore, Point3, PointId, SplineCurveParameter,
    Surface, Vector3,
};
use std::sync::Arc;

mod finite_line;
mod finite_spline;

/// Endpoints only when the complete finite spline point set is their segment.
/// Positive weights, C0 continuity and the exact control hull prove coverage.
pub fn native_spline_line_segment(
    geom: &GeomStore,
    curve: CurveId,
    dec: &mut Decider,
) -> Result<Option<[Point3; 2]>, Refusal> {
    let Curve::BSpline(curve) = geom.curve(curve) else {
        return Ok(None);
    };
    finite_line::endpoints(curve, dec)
}

pub(super) fn validate(
    geom: &GeomStore,
    c: CurveId,
    dec: &mut Decider,
) -> Result<Option<Arc<Plan>>, Refusal> {
    match geom.curve(c) {
        Curve::Line(_)
        | Curve::Ray(_)
        | Curve::Circle(_)
        | Curve::Ellipse(_)
        | Curve::BSpline(_)
        | Curve::PatchSection(_)
        | Curve::PatchPair(_) => Ok(None),
        Curve::Intersection(i) => {
            if !crate::supports(geom.surface(i.surfaces[0]), geom.surface(i.surfaces[1])) {
                return Err(refused_curve());
            }
            let p = match pair::plan(geom, i.surfaces, pair::Reach::Plain, dec) {
                Ok(plan) => plan,
                // A branch only the traced path builds keeps its plan there.
                Err(refusal) if refusal.code == "intersect.traced-pair-required" => {
                    pair::traced_branches(geom, i.surfaces, dec)?.ok_or(refusal)?
                }
                Err(refusal) => return Err(refusal),
            };
            if p.shared_sphere
                && let Some(divider) = &p.divider
                && sign(&divider.value(&geom.position(i.witness)), dec)? != Sign::Negative
            {
                return Err(refused_curve());
            }
            if let Some(branch) = p.curves.iter().find_map(|spec| match &spec.form {
                CurveForm::PatchSection(branch) => Some(branch),
                _ => None,
            }) {
                return Err(Refusal::new(
                    match branch.surface() {
                        catallax_shapes::SectionSurface::Plane(_) => {
                            "intersect.patch-plane-selector"
                        }
                        catallax_shapes::SectionSurface::Cylinder(_) => {
                            "intersect.patch-cylinder-selector"
                        }
                        catallax_shapes::SectionSurface::Sphere(_) => {
                            "intersect.patch-sphere-selector"
                        }
                        catallax_shapes::SectionSurface::Cone(_) => "intersect.patch-cone-selector",
                        catallax_shapes::SectionSurface::EllipticCylinder(_) => {
                            "intersect.patch-elliptic-cylinder-selector"
                        }
                        catallax_shapes::SectionSurface::Torus(_) => {
                            "intersect.patch-torus-selector"
                        }
                    },
                    "a raw intersection witness has no checked patch-parameter component binding",
                ));
            }
            if p.shared_sphere
                && p.divider.is_none()
                && let [first, second] = p.curves.as_slice()
                && matches!(first.form, CurveForm::Ellipse { .. })
                && matches!(second.form, CurveForm::Ellipse { .. })
            {
                return Err(refused_curve());
            }
            if let (Surface::Cylinder(a), Surface::Cylinder(b)) =
                (geom.surface(i.surfaces[0]), geom.surface(i.surfaces[1]))
                && p.frame.is_none()
                && sign(&a.axis.cross(&b.axis).norm_squared(), dec)? != Sign::Zero
                && sign(&(&a.radius_sq - &b.radius_sq), dec)? == Sign::Zero
            {
                return Err(refused_curve());
            }
            Ok(Some(p))
        }
        _ => Err(refused_curve()),
    }
}
pub(super) fn form(geom: &GeomStore, c: CurveId, dec: &mut Decider) -> Result<CurveForm, Refusal> {
    let p = validate(geom, c, dec)?;
    Ok(match geom.curve(c) {
        Curve::Line(l) => CurveForm::Line {
            origin: l.origin.clone(),
            dir: l.dir.clone(),
        },
        Curve::Ray(ray) => CurveForm::Line {
            origin: ray.carrier().origin.clone(),
            dir: ray.carrier().dir.clone(),
        },
        Curve::Circle(l) => CurveForm::Circle {
            center: l.center.clone(),
            normal: l.normal.clone(),
            radius_sq: real(&l.radius_sq),
            ref_dir: l.ref_dir.clone(),
        },
        Curve::Ellipse(l) => CurveForm::Ellipse {
            center: l.center.clone(),
            normal: l.normal.clone(),
            major_dir: l.major_dir.clone(),
            major_sq: real(&l.major_sq),
            minor_sq: real(&l.minor_sq),
        },
        Curve::BSpline(curve) => CurveForm::BSpline(curve.clone()),
        Curve::PatchSection(curve) => CurveForm::PatchSection(curve.clone()),
        Curve::PatchPair(curve) => CurveForm::PatchPair(curve.clone()),
        Curve::Intersection(i) => {
            let plan = p.unwrap();
            if plan.frame.is_some() {
                return Ok(CurveForm::Branch);
            }
            let point = plan.divider.as_ref().map(|_| geom.position(i.witness));
            let index = if let Some(d) = &plan.divider {
                if sign(&d.value(point.as_ref().unwrap()), dec)? == Sign::Negative {
                    1
                } else {
                    0
                }
            } else {
                0
            };
            let mut form = plan.curves[index].form.clone();
            if let CurveForm::Line { origin, .. } = &mut form {
                *origin = point.unwrap_or_else(|| geom.position(i.witness));
            }
            form
        }
        _ => return Err(refused_curve()),
    })
}
// Comparing point sets does not require choosing a natural orientation.
fn carrier(geom: &GeomStore, c: CurveId, dec: &mut Decider) -> Result<CurveForm, Refusal> {
    let Some(plan) = validate(geom, c, dec)? else {
        return form(geom, c, dec);
    };
    if plan.frame.is_some() {
        return Ok(CurveForm::Branch);
    }
    if plan
        .divider
        .as_ref()
        .is_some_and(|d| !d.canonical_direction)
    {
        return form(geom, c, dec);
    }
    let Curve::Intersection(i) = geom.curve(c) else {
        unreachable!()
    };
    let witness = geom.position(i.witness);
    let mut shape = plan.curves[0].form.clone();
    match &mut shape {
        CurveForm::Line { origin, .. } => *origin = witness,
        CurveForm::Circle { center, normal, .. } if plan.divider.is_some() => {
            let sphere = i
                .surfaces
                .iter()
                .find_map(|s| {
                    if let Surface::Sphere(s) = geom.surface(*s) {
                        Some(s)
                    } else {
                        None
                    }
                })
                .expect("CS1 sphere");
            let base = sphere.center.clone();
            let z = witness.minus(&base).dot(&normal.clone()) / real(&normal.norm_squared());
            *center = base.plus(&normal.clone().scaled(&z));
        }
        _ => {}
    }
    Ok(shape)
}
fn orientation(geom: &GeomStore, c: CurveId, dec: &mut Decider) -> Result<Real, Refusal> {
    let Some(plan) = validate(geom, c, dec)? else {
        return Ok(Real::one());
    };
    let Some(divider) = &plan.divider else {
        return Ok(Real::one());
    };
    if !divider.canonical_direction {
        return Ok(Real::one());
    }
    let Curve::Intersection(i) = geom.curve(c) else {
        unreachable!()
    };
    let value = divider.value(&geom.position(i.witness));
    Ok(&value / &value.square().sqrt())
}
pub(super) fn surface_domain(
    surface: &Surface,
    point: &Point3,
    dec: &mut Decider,
) -> Result<bool, Failure> {
    let Surface::Cone(cone) = surface else {
        return Ok(true);
    };
    let normalized;
    let (axis, lower) = if let Some([x, y, z]) = cone.axis.rational_components() {
        (&cone.axis, x.abs().max(y.abs()).max(z.abs()))
    } else {
        normalized = unit(&cone.axis);
        (&normalized, r(1))
    };
    match sign(&point.minus(&cone.apex).dot(axis), dec) {
        Ok(value) => Ok(value != Sign::Negative),
        Err(Failure::Uncertain(mut n)) => {
            n.bound = n.bound / lower;
            Err(Failure::Uncertain(n))
        }
        Err(e) => Err(e),
    }
}
pub(super) fn curve_domain(
    geom: &GeomStore,
    curve: CurveId,
    point: &Point3,
    dec: &mut Decider,
) -> Result<bool, Failure> {
    if let Curve::Intersection(i) = geom.curve(curve) {
        for &surface in &i.surfaces {
            if !surface_domain(geom.surface(surface), point, dec)? {
                return Ok(false);
            }
        }
    }
    Ok(true)
}
pub(super) fn interval_component_contains(
    geom: &GeomStore,
    curve: CurveId,
    point: &Point3,
    plan: Option<&Plan>,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let Some(Frame::ConeTorus(frame)) = plan.and_then(|plan| plan.frame.as_ref()) else {
        return Ok(None);
    };
    let Curve::Intersection(branch) = geom.curve(curve) else {
        unreachable!("interval-set branch");
    };
    let component = frame
        .component(&geom.position(branch.witness), dec)
        .map_err(Refusal::from)?;
    frame
        .contains(component, point, dec)
        .map(Some)
        .map_err(Refusal::from)
}

/// A branch's witness selects its side of the divider, so one on the divider
/// selects nothing.
pub(super) fn witness_on_divider() -> Refusal {
    Refusal::new(
        "intersect.branch-witness",
        "the branch witness lies where two branches meet, so it selects neither",
    )
}

pub(super) fn on(geom: &GeomStore, c: CurveId, p: PointId, dec: &mut Decider) -> Outcome<Apart> {
    match crate::fillet_cut::of_curve(geom, c, dec) {
        Ok(Some(_)) => return crate::fillet_cut::on(geom, c, p, dec),
        Ok(None) => {}
        Err(error) => return Outcome::Refused(error),
    }
    let plan = match validate(geom, c, dec) {
        Ok(p) => p,
        Err(e) => return Outcome::Refused(e),
    };
    if geom
        .facts()
        .holds(FactKind::Incident, GeomKey::Point(p), GeomKey::Curve(c))
    {
        return fact(dec);
    }
    let carrier = geom.point_on_curve(c, p, dec);
    let Outcome::ProvenCoincident(proof) = carrier else {
        return carrier;
    };
    if cone_support(geom, c).is_some() {
        match curve_domain(geom, c, &geom.position(p), dec) {
            Ok(true) => {}
            Ok(false) => return Outcome::Proven(Apart),
            Err(e) => return e.outcome(),
        }
    }
    match interval_component_contains(geom, c, &geom.position(p), plan.as_deref(), dec) {
        Ok(Some(true)) => return Outcome::ProvenCoincident(proof),
        Ok(Some(false)) => return Outcome::Proven(Apart),
        Ok(None) => {}
        Err(refusal) => return Outcome::Refused(refusal),
    }
    let Some((plan, divider)) = plan
        .as_deref()
        .and_then(|plan| plan.divider.as_ref().map(|divider| (plan, divider)))
    else {
        return Outcome::ProvenCoincident(proof);
    };
    let Curve::Intersection(i) = geom.curve(c) else {
        unreachable!()
    };
    let point = geom.position(p);
    let value = divider.value(&point);
    let point_sign = match dec.sign(&value) {
        Outcome::Proven(s) => s,
        Outcome::ProvenCoincident(_) if plan.shared_sphere => {
            // A valid witness selects the ellipse. The divider contains the
            // entire sibling generator, so zero alone does not prove membership.
            // On the two supports, the selected section plane isolates the node.
            let CurveForm::Ellipse { center, normal, .. } = &plan.curves[1].form else {
                unreachable!("the shared-sphere divider separates a ray and an ellipse")
            };
            return match sign(&point.minus(center).dot(normal), dec) {
                Ok(Sign::Zero) => Outcome::ProvenCoincident(proof),
                Ok(_) => Outcome::Proven(Apart),
                Err(error) => Outcome::Refused(error.into()),
            };
        }
        Outcome::ProvenCoincident(c) => return Outcome::ProvenCoincident(c),
        Outcome::Refused(e) => return Outcome::Refused(e),
        Outcome::NotExact(mut n) => {
            n.bound = &n.bound / &divider.length_lower;
            return Outcome::NotExact(n);
        }
    };
    match dec.sign(&divider.value(&geom.position(i.witness))) {
        Outcome::Proven(s) if s == point_sign => Outcome::ProvenCoincident(proof),
        Outcome::Proven(_) => Outcome::Proven(Apart),
        Outcome::ProvenCoincident(_) => Outcome::Refused(witness_on_divider()),
        Outcome::Refused(e) => Outcome::Refused(e),
        Outcome::NotExact(mut n) => match dec.enclose(&value, &r(1)) {
            Ok(b) => {
                n.bound = &b.lo().abs().max(b.hi().abs()) / &divider.length_lower;
                Outcome::NotExact(n)
            }
            Err(e) => Outcome::Refused(e),
        },
    }
}
fn sqrt_upper(r: &Rational) -> Rational {
    Ball::from_rational(r, 64).sqrt().unwrap().hi()
}
fn equal_dimensions(a: &Real, b: &Real, dec: &mut Decider) -> Outcome<Apart> {
    if let (Some(a), Some(b)) = (a.as_rational(), b.as_rational()) {
        return if a == b {
            zero()
        } else {
            Outcome::Proven(Apart)
        };
    }
    match dec.sign(&(a - b)).map(|_| Apart) {
        Outcome::NotExact(mut n) => {
            // |sqrt(a) - sqrt(b)| <= sqrt(|a - b|) for nonnegative a, b.
            n.bound = sqrt_upper(&n.bound);
            Outcome::NotExact(n)
        }
        other => other,
    }
}
fn equal_points(a: &Point3, b: &Point3, dec: &mut Decider) -> Outcome<Apart> {
    if let Some(value) = a.minus(b).norm_squared().as_rational() {
        return if value.is_zero() {
            zero()
        } else {
            Outcome::Proven(Apart)
        };
    }
    match dec.sign(&a.minus(b).norm_squared()).map(|_| Apart) {
        Outcome::NotExact(mut n) => {
            n.bound = sqrt_upper(&n.bound);
            Outcome::NotExact(n)
        }
        other => other,
    }
}
fn equal_lines(a: &Point3, b: &Point3, d: &Vector3, dec: &mut Decider) -> Outcome<Apart> {
    match dec.sign(&a.minus(b).cross(d).norm_squared()).map(|_| Apart) {
        Outcome::NotExact(mut n) => {
            if let Some(d) = d.as_rational() {
                let lower = d.x.abs().max(d.y.abs()).max(d.z.abs());
                n.bound = sqrt_upper(&n.bound) / lower;
                Outcome::NotExact(n)
            } else {
                let value = (&Real::from(n.bound.clone()) / &d.norm_squared()).sqrt();
                match dec.enclose_at(&value, 64) {
                    Ok(bound) => {
                        n.bound = bound.hi();
                        Outcome::NotExact(n)
                    }
                    Err(refusal) => Outcome::Refused(refusal),
                }
            }
        }
        other => other,
    }
}
pub(super) fn cone_support(geom: &GeomStore, curve: CurveId) -> Option<&catallax_shapes::Cone> {
    let Curve::Intersection(i) = geom.curve(curve) else {
        return None;
    };
    i.surfaces.iter().find_map(|s| match geom.surface(*s) {
        Surface::Cone(cone) => Some(cone),
        _ => None,
    })
}
fn control_hull<'a>(
    controls: impl Iterator<Item = &'a Point3>,
    bits: u32,
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    let mut hull: Option<[Ball; 3]> = None;
    for point in controls {
        dec.charge_work(1)?;
        let value = [
            dec.enclose_budgeted_at(&point.x, bits)?,
            dec.enclose_budgeted_at(&point.y, bits)?,
            dec.enclose_budgeted_at(&point.z, bits)?,
        ];
        hull = Some(match hull {
            None => value,
            Some(old) => std::array::from_fn(|axis| old[axis].hull(&value[axis])),
        });
    }
    Ok(hull.expect("validated finite spline carriers have Cartesian controls"))
}

// One certified off-curve point disproves equality. Matching witnesses do not.
fn witness_separation<I: Iterator<Item = Point3>>(
    geom: &GeomStore,
    other: &Curve,
    witnesses: impl Fn() -> I,
    dec: &mut Decider,
) -> Option<Outcome<Apart>> {
    let bits = dec.policy().max_precision_bits.min(128);
    if bits > 0 {
        let hull = match other {
            Curve::BSpline(curve) => Some(control_hull(curve.controls(), bits, dec)),
            Curve::PatchSection(branch) => Some(control_hull(
                branch
                    .charts()
                    .iter()
                    .flat_map(|chart| chart.carrier().controls().iter()),
                bits,
                dec,
            )),
            _ => None,
        };
        if let Some(hull) = hull {
            let hull = match hull {
                Ok(hull) => hull,
                Err(error) => return Some(Outcome::Refused(error)),
            };
            // Scan all candidates before trying exact membership: the first
            // endpoint can be shared even when an interior witness is apart.
            // Positive weights keep every finite curve in its control hull.
            for point in witnesses() {
                for (axis, coordinate) in [&point.x, &point.y, &point.z].into_iter().enumerate() {
                    let value = match dec.enclose_budgeted_at(coordinate, bits) {
                        Ok(value) => value,
                        Err(error) => return Some(Outcome::Refused(error)),
                    };
                    if value.hi() < hull[axis].lo() || value.lo() > hull[axis].hi() {
                        return Some(Outcome::Proven(Apart));
                    }
                }
            }
        }
    }
    let equations = other.equations(geom);
    if equations.is_none()
        && !matches!(
            other,
            Curve::PatchPair(_) | Curve::PatchSection(_) | Curve::BSpline(_)
        )
    {
        return None;
    }
    for point in witnesses() {
        let off = match other {
            Curve::PatchPair(branch) => branch.contains(&point, dec).map(|on| !on),
            Curve::PatchSection(branch) => branch.contains(&point, dec).map(|on| !on),
            Curve::BSpline(curve) => curve
                .unique_parameter_of(&point, dec)
                .map(|at| at.is_none()),
            _ => {
                let coordinates = [point.x, point.y, point.z];
                let mut off = false;
                for equation in equations.as_ref().unwrap() {
                    match sign(&equation.eval_real(&coordinates), dec) {
                        Ok(Sign::Zero) => (),
                        Ok(_) => {
                            off = true;
                            break;
                        }
                        Err(error) => return Some(error.outcome()),
                    }
                }
                Ok(off)
            }
        };
        match off {
            Ok(true) => return Some(Outcome::Proven(Apart)),
            Ok(false) => (),
            Err(error) => return Some(Outcome::Refused(error)),
        }
    }
    None
}

pub(super) fn same(geom: &GeomStore, a: CurveId, b: CurveId, dec: &mut Decider) -> Outcome<Apart> {
    let (pa, pb) =
        match validate(geom, a, dec).and_then(|pa| validate(geom, b, dec).map(|pb| (pa, pb))) {
            Ok(plans) => plans,
            Err(e) => return Outcome::Refused(e),
        };
    let shared_sphere = [pa, pb].into_iter().flatten().any(|p| p.shared_sphere);
    let shared_sphere_proof = Outcome::ProvenCoincident(catallax_numbers::Coincidence {
        proof: catallax_numbers::ZeroProof::SharedSphereEllipse,
    });
    if geom
        .facts()
        .holds(FactKind::Coincident, GeomKey::Curve(a), GeomKey::Curve(b))
    {
        let result = fact(dec);
        return if a != b && shared_sphere {
            shared_sphere_proof
        } else {
            result
        };
    }
    if geom.curve(a).same_definition(geom.curve(b)) {
        if shared_sphere {
            return shared_sphere_proof;
        }
        if geom.curve(a).has_rational_definition() {
            return zero();
        }
        return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
            proof: catallax_numbers::ZeroProof::Algebraic,
        });
    }
    for (x, y) in [(a, b), (b, a)] {
        if let (Curve::PatchSection(branch), Curve::BSpline(curve)) = (geom.curve(x), geom.curve(y))
        {
            match branch.surface().proves_curve_not_contained(curve, dec) {
                Ok(true) => return Outcome::Proven(Apart),
                Ok(false) => (),
                Err(error) => return Outcome::Refused(error),
            }
        }
    }
    if let (Curve::PatchSection(x), Curve::PatchSection(y)) = (geom.curve(a), geom.curve(b)) {
        let same = crate::section_on_one_wall(x, y, dec)
            .and_then(|on_one| x.same_component(on_one.as_ref().unwrap_or(y), dec));
        match same {
            Ok(Some(true)) => {
                return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
                    proof: catallax_numbers::ZeroProof::Algebraic,
                });
            }
            Ok(Some(false)) => return Outcome::Proven(Apart),
            Ok(None) => (),
            Err(error) => return Outcome::Refused(error),
        }
    }
    if let (Curve::PatchPair(x), Curve::PatchPair(y)) = (geom.curve(a), geom.curve(b)) {
        match x.same_component(y, dec) {
            Ok(Some(true)) => {
                return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
                    proof: catallax_numbers::ZeroProof::Algebraic,
                });
            }
            Ok(Some(false)) => return Outcome::Proven(Apart),
            Ok(None) => (),
            Err(error) => return Outcome::Refused(error),
        }
    }
    for (x, y) in [(a, b), (b, a)] {
        let other = geom.curve(y);
        let separation = match geom.curve(x) {
            Curve::PatchPair(branch) => witness_separation(
                geom,
                other,
                || {
                    branch
                        .witnesses()
                        .chain(std::iter::once(branch.endpoints()[1].clone()))
                },
                dec,
            ),
            Curve::PatchSection(branch) => {
                // A bounded component cannot equal a whole unbounded line.
                if matches!(other, Curve::Line(_)) {
                    return Outcome::Proven(Apart);
                }
                // A single embedded chart gives an open component distinct
                // endpoints. Its point set cannot be a whole closed conic,
                // even when the conic contains every section witness.
                if !branch.is_closed()
                    && branch.charts().len() == 1
                    && matches!(other, Curve::Circle(_) | Curve::Ellipse(_))
                {
                    return Outcome::Proven(Apart);
                }
                witness_separation(
                    geom,
                    other,
                    || {
                        branch
                            .witnesses()
                            .chain(std::iter::once(branch.endpoints()[1].clone()))
                    },
                    dec,
                )
            }
            _ => continue,
        };
        if let Some(outcome) = separation {
            return outcome;
        }
    }
    if matches!(geom.curve(a), Curve::PatchPair(_)) || matches!(geom.curve(b), Curve::PatchPair(_))
    {
        return Outcome::Refused(Refusal::new(
            "intersect.patch-pair-equivalence",
            "the retained source lifts and exact witnesses do not prove component equivalence",
        ));
    }
    if matches!(geom.curve(a), Curve::PatchSection(_))
        || matches!(geom.curve(b), Curve::PatchSection(_))
    {
        return Outcome::Refused(Refusal::new(
            "intersect.parametric-coincidence",
            format!(
                "different patch branch definitions require an exact component-equivalence proof ({:?}, {:?})",
                geom.curve(a).kind(),
                geom.curve(b).kind()
            ),
        ));
    }
    if matches!(geom.curve(a), Curve::BSpline(_)) || matches!(geom.curve(b), Curve::BSpline(_)) {
        match crate::bezier_curve::same(geom, a, b, dec) {
            Ok(Some(true)) => {
                return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
                    proof: catallax_numbers::ZeroProof::Algebraic,
                });
            }
            Ok(Some(false)) => return Outcome::Proven(Apart),
            Ok(None) => {}
            Err(error) => return Outcome::Refused(error),
        }
        if let (Curve::BSpline(first), Curve::BSpline(second)) = (geom.curve(a), geom.curve(b)) {
            match finite_line::same(first, second, dec) {
                Ok(Some(true)) => {
                    return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
                        proof: catallax_numbers::ZeroProof::Algebraic,
                    });
                }
                Ok(Some(false)) => return Outcome::Proven(Apart),
                Ok(None) => (),
                Err(error) => return Outcome::Refused(error),
            }
            match first.proves_control_hull_separation(second, dec) {
                Ok(true) => return Outcome::Proven(Apart),
                Ok(false) => (),
                Err(error) => return Outcome::Refused(error),
            }
            match finite_spline::same(first, second, dec) {
                Ok(Some(true)) => {
                    return Outcome::ProvenCoincident(catallax_numbers::Coincidence {
                        proof: catallax_numbers::ZeroProof::Algebraic,
                    });
                }
                Ok(Some(false)) => return Outcome::Proven(Apart),
                Ok(None) => (),
                Err(error) => return Outcome::Refused(error),
            }
        }
        match crate::spline_line::different(geom, a, b, dec) {
            Ok(true) => return Outcome::Proven(Apart),
            Ok(false) => (),
            Err(error) => return Outcome::Refused(error),
        }
        // A finite spline with two separate ends is no whole conic or line.
        for (x, y) in [(a, b), (b, a)] {
            if matches!(geom.curve(x), Curve::BSpline(_))
                && matches!(
                    geom.curve(y),
                    Curve::Line(_) | Curve::Circle(_) | Curve::Ellipse(_)
                )
            {
                match crate::curve_is_closed(geom, x, dec) {
                    Ok(false) => return Outcome::Proven(Apart),
                    Ok(true) => (),
                    Err(error) => return Outcome::Refused(error),
                }
            }
        }
        return Outcome::Refused(Refusal::new(
            "intersect.parametric-coincidence",
            format!(
                "different spline definitions require a finite curve-equivalence proof ({:?}, {:?})",
                geom.curve(a).kind(),
                geom.curve(b).kind()
            ),
        ));
    }
    let fa = match carrier(geom, a, dec) {
        Ok(f) => f,
        Err(e) => return Outcome::Refused(e),
    };
    let fb = match carrier(geom, b, dec) {
        Ok(f) => f,
        Err(e) => return Outcome::Refused(e),
    };
    let known = |kind, dec: &mut Decider| {
        let holds = geom
            .facts()
            .holds(kind, GeomKey::Curve(a), GeomKey::Curve(b));
        if holds {
            dec.note_fact_decision();
        }
        holds
    };
    match (fa, fb) {
        (
            CurveForm::Line {
                origin: pa,
                dir: da,
            },
            CurveForm::Line {
                origin: pb,
                dir: db,
            },
        ) => {
            match sign(&da.cross(&db).norm_squared(), dec) {
                Ok(Sign::Zero) => {}
                Ok(_) => return Outcome::Proven(Apart),
                Err(error) => return error.outcome(),
            }
            if matches!(geom.curve(a), Curve::Ray(_)) || matches!(geom.curve(b), Curve::Ray(_)) {
                let domain = |c, dir: &Vector3, dec: &mut Decider| -> Result<_, Failure> {
                    if let Curve::Ray(ray) = geom.curve(c) {
                        return Ok(Some((ray.carrier().origin.clone(), Sign::Positive)));
                    }
                    cone_support(geom, c)
                        .map(|cone| Ok((cone.apex.clone(), sign(&dir.dot(&cone.axis), dec)?)))
                        .transpose()
                };
                return match (|| {
                    let (Some((a, fa)), Some((b, fb))) =
                        (domain(a, &da, dec)?, domain(b, &db, dec)?)
                    else {
                        return Ok(Outcome::Proven(Apart));
                    };
                    let aligned = sign(&da.dot(&db), dec)? == Sign::Positive;
                    Ok(if aligned == (fa == fb) {
                        equal_points(&a, &b, dec)
                    } else {
                        Outcome::Proven(Apart)
                    })
                })() {
                    Ok(result) => result,
                    Err(error) => Failure::outcome(error),
                };
            }
            match (cone_support(geom, a), cone_support(geom, b)) {
                (None, None) => equal_lines(&pa, &pb, &da, dec),
                (Some(ca), Some(cb)) => {
                    let first = match sign(&da.dot(&ca.axis), dec) {
                        Ok(value) => value,
                        Err(error) => return error.outcome(),
                    };
                    let second = match sign(&da.dot(&cb.axis), dec) {
                        Ok(value) => value,
                        Err(error) => return error.outcome(),
                    };
                    if first != second {
                        return Outcome::Proven(Apart);
                    }
                    match equal_points(&ca.apex, &cb.apex, dec) {
                        Outcome::ProvenCoincident(_) => equal_lines(&pa, &pb, &da, dec),
                        other => other,
                    }
                }
                _ => Outcome::Proven(Apart),
            }
        }
        (
            CurveForm::Circle {
                center: a,
                normal: na,
                radius_sq: ra,
                ..
            },
            CurveForm::Circle {
                center: b,
                normal: nb,
                radius_sq: rb,
                ..
            },
        ) => {
            if !known(FactKind::Coaxial, dec) {
                match sign(&na.cross(&nb).norm_squared(), dec) {
                    Ok(Sign::Zero) => {}
                    Ok(_) => return Outcome::Proven(Apart),
                    Err(error) => return error.outcome(),
                }
            }
            // Equal circles share a centre. Ask that before the radii: proving
            // those of far copies equal is the dear part.
            if a.plainly_apart(&b) {
                return Outcome::Proven(Apart);
            }
            match equal_dimensions(&ra, &rb, dec) {
                Outcome::ProvenCoincident(_) if known(FactKind::Concentric, dec) => zero(),
                Outcome::ProvenCoincident(_) => equal_points(&a, &b, dec),
                other => other,
            }
        }
        (
            CurveForm::Ellipse {
                center: a,
                normal: na,
                major_dir: da,
                major_sq: ma,
                minor_sq: sa,
            },
            CurveForm::Ellipse {
                center: b,
                normal: nb,
                major_dir: db,
                major_sq: mb,
                minor_sq: sb,
            },
        ) => {
            for cross in [na.cross(&nb), da.cross(&db)] {
                match sign(&cross.norm_squared(), dec) {
                    Ok(Sign::Zero) => {}
                    Ok(_) => return Outcome::Proven(Apart),
                    Err(error) => return error.outcome(),
                }
            }
            for (a, b) in [(&ma, &mb), (&sa, &sb)] {
                match equal_dimensions(a, b, dec) {
                    Outcome::ProvenCoincident(_) => {}
                    other => return other,
                }
            }
            let result = equal_points(&a, &b, dec);
            if result.is_coincident() && shared_sphere {
                return shared_sphere_proof;
            }
            result
        }
        (
            CurveForm::Parabola {
                vertex: a,
                normal: na,
                axis_dir: da,
                focal: fa,
            },
            CurveForm::Parabola {
                vertex: b,
                normal: nb,
                axis_dir: db,
                focal: fb,
            },
        ) => {
            for cross in [na.cross(&nb), da.cross(&db)] {
                match sign(&cross.norm_squared(), dec) {
                    Ok(Sign::Zero) => {}
                    Ok(_) => return Outcome::Proven(Apart),
                    Err(error) => return error.outcome(),
                }
            }
            match sign(&da.dot(&db), dec) {
                Ok(Sign::Positive) => {}
                Ok(_) => return Outcome::Proven(Apart),
                Err(error) => return error.outcome(),
            }
            match dec.sign(&(&fa - &fb)).map(|_| Apart) {
                Outcome::ProvenCoincident(_) => equal_points(&a, &b, dec),
                other => other,
            }
        }
        (
            CurveForm::Hyperbola {
                center: a,
                normal: na,
                axis_dir: da,
                transverse_sq: ta,
                conjugate_sq: ca,
                branch: ba,
            },
            CurveForm::Hyperbola {
                center: b,
                normal: nb,
                axis_dir: db,
                transverse_sq: tb,
                conjugate_sq: cb,
                branch: bb,
            },
        ) => {
            for cross in [na.cross(&nb), da.cross(&db)] {
                match sign(&cross.norm_squared(), dec) {
                    Ok(Sign::Zero) => {}
                    Ok(_) => return Outcome::Proven(Apart),
                    Err(error) => return error.outcome(),
                }
            }
            match sign(&da.dot(&db), dec) {
                Ok(value) if (value == Sign::Positive) == (ba == bb) => {}
                Ok(_) => return Outcome::Proven(Apart),
                Err(error) => return error.outcome(),
            }
            for (a, b) in [(&ta, &tb), (&ca, &cb)] {
                match equal_dimensions(a, b, dec) {
                    Outcome::ProvenCoincident(_) => {}
                    other => return other,
                }
            }
            equal_points(&a, &b, dec)
        }
        (CurveForm::Branch, CurveForm::Branch) => {
            let (Curve::Intersection(ia), Curve::Intersection(ib)) = (geom.curve(a), geom.curve(b))
            else {
                unreachable!()
            };
            for permutation in [[0, 1], [1, 0]] {
                let mut matched = true;
                for (j, &other) in permutation.iter().enumerate() {
                    match geom.same_surface(ia.surfaces[j], ib.surfaces[other], dec) {
                        Outcome::Proven(_) => {
                            matched = false;
                            break;
                        }
                        Outcome::ProvenCoincident(_) => {}
                        Outcome::NotExact(n) => return Outcome::NotExact(n),
                        Outcome::Refused(e) => return Outcome::Refused(e),
                    }
                }
                if matched {
                    return on(geom, a, ib.witness, dec);
                }
            }
            Outcome::Proven(Apart)
        }
        _ => Outcome::Proven(Apart),
    }
}
pub(super) fn spline_parameter<'a>(
    curve: &'a BSplineCurve,
    point: &Point3,
    dec: &mut Decider,
) -> Result<SplineCurveParameter<'a>, Refusal> {
    curve.parameter_on(point, dec)?.ok_or_else(|| {
        Refusal::new(
            "intersect.spline-parameter",
            "point is not on the finite spline curve",
        )
    })
}
pub(super) fn order(
    geom: &GeomStore,
    c: CurveId,
    p: PointId,
    q: PointId,
    dec: &mut Decider,
) -> Outcome<StrictOrder> {
    if let Curve::PatchSection(branch) = geom.curve(c) {
        return match branch.compare(&geom.position(p), &geom.position(q), dec) {
            Ok(Sign::Positive) => Outcome::Proven(StrictOrder::Less),
            Ok(Sign::Negative) => Outcome::Proven(StrictOrder::Greater),
            Ok(Sign::Zero) => dec.sign(&Real::zero()).map(|_| unreachable!()),
            Err(error) => Outcome::Refused(error),
        };
    }
    if let Curve::PatchPair(branch) = geom.curve(c) {
        return match branch.compare(&geom.position(p), &geom.position(q), dec) {
            Ok(Sign::Positive) => Outcome::Proven(StrictOrder::Less),
            Ok(Sign::Negative) => Outcome::Proven(StrictOrder::Greater),
            Ok(Sign::Zero) => dec.sign(&Real::zero()).map(|_| unreachable!()),
            Err(error) => Outcome::Refused(error),
        };
    }
    if let Curve::BSpline(curve) = geom.curve(c) {
        // Two points of a span that advances along its chord have the order of
        // their places along it, and neither needs its parameter.
        if let Some(chord) = crate::bezier_curve::advancing_chord(curve)
            && let Outcome::ProvenCoincident(_) = on(geom, c, p, dec)
            && let Outcome::ProvenCoincident(_) = on(geom, c, q, dec)
        {
            let ahead = geom.position(q).minus(&geom.position(p)).dot(&chord);
            return dec.sign(&ahead).map(|sign| match sign {
                StrictSign::Positive => StrictOrder::Less,
                StrictSign::Negative => StrictOrder::Greater,
            });
        }
        let parameters = (|| -> Result<(Real, Real), Refusal> {
            if crate::curve_is_closed(geom, c, dec)? {
                return Err(Refusal::new(
                    "intersect.spline-parameter",
                    "linear order requires an open spline curve",
                ));
            }
            Ok((
                spline_parameter(curve, &geom.position(p), dec)?
                    .value()
                    .clone(),
                spline_parameter(curve, &geom.position(q), dec)?
                    .value()
                    .clone(),
            ))
        })();
        return match parameters {
            Ok((a, b)) => dec.sign(&(b - a)).map(|sign| match sign {
                StrictSign::Positive => StrictOrder::Less,
                StrictSign::Negative => StrictOrder::Greater,
            }),
            Err(error) => Outcome::Refused(error),
        };
    }
    let dir = match carrier(geom, c, dec) {
        Ok(CurveForm::Line { dir, .. }) => dir,
        Ok(
            CurveForm::Parabola {
                normal, axis_dir, ..
            }
            | CurveForm::Hyperbola {
                normal, axis_dir, ..
            },
        ) => normal.cross(&axis_dir),
        Ok(_) => {
            return Outcome::Refused(Refusal::new(
                "intersect.linear-order",
                "two points have a linear order on an open conic or line only",
            ));
        }
        Err(e) => return Outcome::Refused(e),
    };
    let sense = match orientation(geom, c, dec) {
        Ok(s) => s,
        Err(e) => return Outcome::Refused(e),
    };
    dec.sign(&(geom.position(q).minus(&geom.position(p)).dot(&dir.clone()) * sense))
        .map(|s| {
            if s == StrictSign::Positive {
                StrictOrder::Less
            } else {
                StrictOrder::Greater
            }
        })
}
pub(super) fn charts(
    geom: &GeomStore,
    c: CurveId,
    dec: &mut Decider,
) -> Result<Vec<Chart>, Failure> {
    let plan = validate(geom, c, dec)?;
    let f = form(geom, c, dec)?;
    if matches!(f, CurveForm::Branch) {
        chart::branch_charts(geom, c, &plan.unwrap(), dec)
    } else if matches!(
        f,
        CurveForm::BSpline(_) | CurveForm::PatchSection(_) | CurveForm::PatchPair(_)
    ) {
        Err(Refusal::new(
            "intersect.spline-chart",
            "finite spline tracing requires explicit knot-span ranges",
        )
        .into())
    } else {
        Ok(chart::form_charts(&f))
    }
}
pub(super) fn cyclic(
    geom: &GeomStore,
    c: CurveId,
    ids: [PointId; 3],
    dec: &mut Decider,
) -> Outcome<Cyclic> {
    let f = match carrier(geom, c, dec) {
        Ok(f) => f,
        Err(e) => return Outcome::Refused(e),
    };
    let [p, q, rp] = ids.map(|p| geom.position(p));
    match f {
        CurveForm::Circle { normal, .. } | CurveForm::Ellipse { normal, .. } => {
            let sense = match orientation(geom, c, dec) {
                Ok(s) => s,
                Err(e) => return Outcome::Refused(e),
            };
            dec.sign(&(q.minus(&p).cross(&rp.minus(&p)).dot(&normal.clone()) * sense))
                .map(|s| {
                    if s == StrictSign::Positive {
                        Cyclic::Forward
                    } else {
                        Cyclic::Backward
                    }
                })
        }
        CurveForm::Line { .. } | CurveForm::Parabola { .. } | CurveForm::Hyperbola { .. } => {
            Outcome::Refused(Refusal::new(
                "intersect.cyclic-order",
                "three points have a cyclic order on a closed curve only",
            ))
        }
        CurveForm::BSpline(curve) => {
            let result = (|| -> Result<Real, Refusal> {
                if !crate::curve_is_closed(geom, c, dec)? {
                    return Err(Refusal::new(
                        "intersect.spline-parameter",
                        "cyclic order requires a closed spline curve",
                    ));
                }
                let a = spline_parameter(&curve, &p, dec)?.value().clone();
                let b = spline_parameter(&curve, &q, dec)?.value().clone();
                let d = spline_parameter(&curve, &rp, dec)?.value().clone();
                Ok((&b - &a) * ((&d - &a) * (&d - &b)))
            })();
            match result {
                Ok(value) => dec.sign(&value).map(|sign| match sign {
                    StrictSign::Positive => Cyclic::Forward,
                    StrictSign::Negative => Cyclic::Backward,
                }),
                Err(error) => Outcome::Refused(error),
            }
        }
        CurveForm::PatchSection(branch) => match branch.cyclic_sign(&[p, q, rp], dec) {
            Ok(Sign::Positive) => Outcome::Proven(Cyclic::Forward),
            Ok(Sign::Negative) => Outcome::Proven(Cyclic::Backward),
            Ok(Sign::Zero) => zero(),
            Err(error) => Outcome::Refused(error),
        },
        CurveForm::PatchPair(branch) => match branch.cyclic_sign(&[p, q, rp], dec) {
            Ok(Sign::Positive) => Outcome::Proven(Cyclic::Forward),
            Ok(Sign::Negative) => Outcome::Proven(Cyclic::Backward),
            Ok(Sign::Zero) => zero(),
            Err(error) => Outcome::Refused(error),
        },
        CurveForm::Branch => {
            let result = (|| -> Result<Outcome<Cyclic>, Failure> {
                let charts = charts(geom, c, dec)?;
                let positions = [p, q, rp];
                let mut locations = vec![];
                for p in &positions {
                    locations.push(chart::locate(&charts, p, dec)?);
                }
                let mut comparisons = [[std::cmp::Ordering::Equal; 3]; 3];
                for i in 0..3 {
                    for j in i + 1..3 {
                        let cmp = if locations[i].0 == locations[j].0 {
                            match sign(&(&locations[j].1 - &locations[i].1), dec)? {
                                Sign::Positive => std::cmp::Ordering::Less,
                                Sign::Negative => std::cmp::Ordering::Greater,
                                Sign::Zero => return Ok(zero()),
                            }
                        } else {
                            locations[i].0.cmp(&locations[j].0)
                        };
                        comparisons[i][j] = cmp;
                        comparisons[j][i] = cmp.reverse();
                    }
                }
                let less = |i: usize, j: usize| comparisons[i][j] == std::cmp::Ordering::Less;
                let forward = (less(0, 1) && less(1, 2))
                    || (less(1, 2) && less(2, 0))
                    || (less(2, 0) && less(0, 1));
                Ok(Outcome::Proven(if forward {
                    Cyclic::Forward
                } else {
                    Cyclic::Backward
                }))
            })();
            match result {
                Ok(o) => o,
                Err(e) => e.outcome(),
            }
        }
    }
}
pub(super) fn tangent(
    geom: &GeomStore,
    c: CurveId,
    p: PointId,
    dec: &mut Decider,
) -> Result<[Vector3; 2], Refusal> {
    validate(geom, c, dec)?;
    let position = geom.position(p);
    if let Curve::PatchSection(branch) = geom.curve(c) {
        return branch.tangents(&position, dec);
    }
    if let Curve::PatchPair(branch) = geom.curve(c) {
        return branch.tangents(&position, dec);
    }
    if let Curve::BSpline(curve) = geom.curve(c) {
        return spline_parameter(curve, &position, dec)?.tangents(dec);
    }
    if let Curve::Intersection(i) = geom.curve(c) {
        // Tangency is local to its recorded component, not the entire pair.
        let tangent = geom.facts().iter().any(|f| {
            f.kind == FactKind::Tangent
                && ((f.a == GeomKey::Surface(i.surfaces[0])
                    && f.b == GeomKey::Surface(i.surfaces[1]))
                    || (f.b == GeomKey::Surface(i.surfaces[0])
                        && f.a == GeomKey::Surface(i.surfaces[1])))
                && match f.at {
                    Some(GeomKey::Point(at)) => at == p,
                    Some(GeomKey::Curve(at)) => {
                        at == c
                            || geom.facts().holds(
                                FactKind::Incident,
                                GeomKey::Point(p),
                                GeomKey::Curve(at),
                            )
                    }
                    _ => false,
                }
        });
        let mut regular = false;
        let cross = if tangent {
            dec.note_fact_decision();
            None
        } else {
            let cross = geom
                .surface(i.surfaces[0])
                .normal_at(&position, dec)?
                .cross(&geom.surface(i.surfaces[1]).normal_at(&position, dec)?);
            for component in [&cross.x, &cross.y, &cross.z] {
                if sign(component, dec)? != Sign::Zero {
                    regular = true;
                    break;
                }
            }
            Some(cross)
        };
        if regular {
            let cross = cross.expect("regular gradient cross product");
            return Ok([cross.clone(), cross]);
        }
        let closed_form = form(geom, c, dec)?;
        if !matches!(closed_form, CurveForm::Branch) {
            let t = analytic_tangent(closed_form, &position);
            return Ok([t.clone(), t]);
        }
        let charts = charts(geom, c, dec)?;
        let mut arriving = None;
        let mut leaving = None;
        for ch in charts {
            for (t, is_end) in [(Real::zero(), false), (Real::one(), true)] {
                let here = ch.position(&t);
                if sign(&here.minus(&position).norm_squared(), dec)? == Sign::Zero {
                    let v = ch.endpoint_tangent(is_end);
                    if is_end {
                        arriving = Some(v);
                    } else {
                        leaving = Some(v);
                    }
                }
            }
        }
        return Ok([
            arriving.expect("singular end of branch"),
            leaving.expect("singular start of branch"),
        ]);
    }
    let t = analytic_tangent(form(geom, c, dec)?, &position);
    Ok([t.clone(), t])
}
fn analytic_tangent(form: CurveForm, position: &Point3) -> Vector3 {
    match form {
        CurveForm::Line { dir, .. } => dir,
        CurveForm::Circle { center, normal, .. } => normal.cross(&position.minus(&center)),
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => {
            let d = position.minus(&center);
            let v = normal.cross(&major_dir);
            let u = major_dir.clone().scaled(
                &(d.dot(&major_dir.clone()) / (real(&major_dir.norm_squared()) * major_sq)),
            );
            let v = v
                .clone()
                .scaled(&(d.dot(&v.clone()) / (real(&v.norm_squared()) * minor_sq)));
            normal.clone().cross(&u.plus(&v))
        }
        CurveForm::Parabola {
            vertex,
            normal,
            axis_dir,
            focal,
        } => {
            let u = unit(&axis_dir);
            let v = unit(&normal.cross(&axis_dir));
            let y = position.minus(&vertex).dot(&v);
            u.scaled(&(y / (Real::from_i64(2) * focal))).plus(&v)
        }
        CurveForm::Hyperbola {
            center,
            normal,
            axis_dir,
            transverse_sq,
            conjugate_sq,
            ..
        } => {
            let u = unit(&axis_dir);
            let v = unit(&normal.cross(&axis_dir));
            let d = position.minus(&center);
            let derivative = transverse_sq * d.dot(&v) / (conjugate_sq * d.dot(&u));
            u.scaled(&derivative).plus(&v)
        }
        CurveForm::Branch => unreachable!("traced branch tangent"),
        CurveForm::BSpline(_) | CurveForm::PatchSection(_) | CurveForm::PatchPair(_) => {
            unreachable!("finite parametric tangent dispatched by preimage")
        }
    }
}
