//! Finite analytic numerical admission. No exact incidence is inferred.

use super::*;
use catallax_numbers::Real;

mod periodic;
#[cfg(test)]
mod tests;

pub(super) fn validate_circle(
    circle: &catallax_shapes::Circle,
    parameters: &[Rational; 2],
    closed: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    catallax_shapes::Circle::new(
        circle.center.clone(),
        circle.normal.clone(),
        circle.radius_sq.clone(),
        circle.ref_dir.clone(),
        dec,
    )?;
    validate_conic_interval(parameters, closed, "a circle")
}

pub(super) fn validate_ellipse(
    ellipse: &catallax_shapes::Ellipse,
    parameters: &[Rational; 2],
    closed: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if !closed {
        return Err(bad("trim", "an ellipse edge must be a complete rim"));
    }
    catallax_shapes::Ellipse::new(
        ellipse.center.clone(),
        ellipse.normal.clone(),
        ellipse.major_dir.clone(),
        ellipse.major_sq.clone(),
        ellipse.minor_sq.clone(),
        dec,
    )?;
    validate_conic_interval(parameters, closed, "an ellipse")
}

fn validate_conic_interval(
    parameters: &[Rational; 2],
    closed: bool,
    curve: &str,
) -> Result<(), Refusal> {
    let span = (&parameters[1] - &parameters[0]).abs();
    // A closed edge carries one explicit rational approximation of a full
    // period. Coincident positions with different vertex IDs do not close it.
    let valid = if closed {
        span == period()
    } else {
        span < Ball::pi(BITS).lo() * Rational::from_i64(2)
    };
    if !valid {
        return Err(bad(
            "unsupported",
            format!(
                "{curve} needs an open arc below one turn or an explicitly closed single period"
            ),
        ));
    }
    Ok(())
}

pub(super) fn supports(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::EllipticCylinder(_)
            | Surface::Cone(_)
            | Surface::Sphere(_)
            | Surface::Torus(_)
            | Surface::BSpline(_)
    )
}

pub(super) fn validate_surface(surface: &Surface, dec: &mut Decider) -> Result<(), Refusal> {
    if let Surface::Cone(cone) = surface {
        catallax_shapes::Cone::new(
            cone.apex.clone(),
            cone.axis.clone(),
            cone.slope.clone(),
            cone.ref_dir.clone(),
            dec,
        )?;
    }
    if let Surface::Cylinder(cylinder) = surface {
        catallax_shapes::Cylinder::from_radius_sq(
            cylinder.origin.clone(),
            cylinder.axis.clone(),
            cylinder.radius_sq.clone(),
            cylinder.ref_dir.clone(),
            dec,
        )?;
    }
    if let Surface::EllipticCylinder(cylinder) = surface {
        catallax_shapes::EllipticCylinder::new(
            cylinder.origin.clone(),
            cylinder.axis.clone(),
            cylinder.major_dir.clone(),
            cylinder.major_sq.clone(),
            cylinder.minor_sq.clone(),
            dec,
        )?;
    }
    if let Surface::Sphere(sphere) = surface {
        catallax_shapes::Sphere::new(
            sphere.center.clone(),
            sphere.radius.clone(),
            sphere.axis.clone(),
            sphere.ref_dir.clone(),
            dec,
        )?;
    }
    if let Surface::Torus(torus) = surface {
        catallax_shapes::Torus::new(
            torus.center.clone(),
            torus.axis.clone(),
            torus.major.clone(),
            torus.minor.clone(),
            torus.ref_dir.clone(),
            dec,
        )?;
    }
    Ok(())
}

pub(super) fn projected(face: &NumericalFace, edges: &[NumericalEdge]) -> bool {
    curved::projected(face, edges)
        || (matches!(face.surface, Surface::Plane(_))
            && face.loops.iter().flatten().any(|trim| {
                edges
                    .get(trim.edge)
                    .is_some_and(|edge| is_conic(&edge.curve))
            }))
}

pub(super) fn projected_edge(face: &NumericalFace, edge: &NumericalEdge) -> bool {
    matches!(face.surface, Surface::Plane(_))
        && (is_conic(&edge.curve) || matches!(edge.curve, Curve::BSpline(_)))
}

pub(super) fn check_loops(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if matches!(face.surface, Surface::Sphere(_) | Surface::Torus(_)) {
        check_periodic_domain(face, edges, dec)?;
        return super::check_loops(face, None, dec);
    }
    if matches!(face.surface, Surface::Cone(_)) {
        for uv in face.loops.iter().flatten().flat_map(|trim| &trim.uv) {
            dec.charge_work(1)?;
            if uv[1].sign() != Sign::Positive {
                return Err(bad(
                    "trim",
                    "a finite cone chart must remain strictly above its apex",
                ));
            }
        }
    }
    if matches!(
        face.surface,
        Surface::Cylinder(_) | Surface::EllipticCylinder(_) | Surface::Cone(_)
    ) {
        // Ordinary contractible charts remain below one turn. A full band
        // must instead provide one shared seam with two translated UV uses.
        if periodic_cell(face, edges, dec)?.is_none() {
            let mut seen = BTreeSet::new();
            for trim in face.loops.iter().flatten() {
                dec.charge_work(1)?;
                if !seen.insert(trim.edge) {
                    return Err(bad(
                        "trim",
                        "a paired seam must establish one complete angular period",
                    ));
                }
            }
            let mut range: Option<[Rational; 2]> = None;
            for uv in face.loops.iter().flatten().flat_map(|trim| &trim.uv) {
                dec.charge_work(1)?;
                range = Some(match range {
                    None => [uv[0].clone(), uv[0].clone()],
                    Some([lo, hi]) => [lo.min(uv[0].clone()), hi.max(uv[0].clone())],
                });
            }
            if let Some([lo, hi]) = range
                && hi - lo >= Ball::pi(BITS).lo() * Rational::from_i64(2)
            {
                return Err(bad(
                    "trim",
                    "a complete periodic band requires a paired seam",
                ));
            }
        }
        return super::check_loops(face, None, dec);
    }
    if !projected(face, edges)
        || !face.loops.iter().flatten().any(|trim| {
            edges
                .get(trim.edge)
                .is_some_and(|edge| is_conic(&edge.curve))
        })
    {
        return curved::check_loops(face, edges, dec);
    }
    // Chord polygons omit conic bulges. Complete rims additionally require
    // continuous projected-disk containment and separation under the stated cap.
    let mut complete = false;
    for boundary in &face.loops {
        for trim in boundary {
            dec.charge_work(1)?;
            if let Some(edge) = edges.get(trim.edge)
                && edge.vertices[0] == edge.vertices[1]
                && is_conic(&edge.curve)
            {
                if boundary.len() != 1 {
                    return Err(bad("trim", "a complete planar conic must own its boundary"));
                }
                complete = true;
            }
        }
    }
    if face.loops.len() > 1 && (complete || has_ellipse(face, edges)) {
        circle_clearance(face, edges, tolerance, dec)?;
    }
    let mut sampled = face.clone();
    sampled.loops.clear();
    for boundary in &face.loops {
        let mut polygon = Vec::new();
        for trim in boundary {
            let edge = edges
                .get(trim.edge)
                .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
            let [a, b] = if trim.sense == Sense::Same {
                edge.parameters.each_ref()
            } else {
                [&edge.parameters[1], &edge.parameters[0]]
            };
            let mut previous = trim.uv[0].clone();
            for i in 1..=SUBDIVISIONS {
                dec.charge_work(1)?;
                let uv = if i == SUBDIVISIONS {
                    trim.uv[1].clone()
                } else {
                    let s = Rational::from_ratio(i, SUBDIVISIONS).unwrap();
                    let t = a + &(&s * &(b - a));
                    let point = crate::numerical::curve_at(&edge.curve, &t, dec)?
                        .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
                    curved::parameters(&face.surface, &point, dec)?
                };
                polygon.push(NumericalTrim {
                    tag: crate::numerical::CopyTag::Independent,
                    edge: trim.edge,
                    sense: trim.sense,
                    uv: [previous, uv.clone()],
                });
                previous = uv;
            }
        }
        sampled.loops.push(polygon);
    }
    super::check_loops(&sampled, Some((face, edges)), dec)
}

fn period() -> Rational {
    Ball::pi(BITS).mid() * Rational::from_i64(2)
}

/// A single-period fundamental cell with opposite translated seam uses.
/// Its rims may contain several retained arcs and need not have constant height.
pub(super) fn periodic_cell(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    dec: &mut Decider,
) -> Result<Option<periodic::Cell>, Refusal> {
    periodic::paired_seam(face, edges, 0, dec)
}

pub(super) fn is_conic(curve: &Curve) -> bool {
    matches!(curve, Curve::Circle(_) | Curve::Ellipse(_))
}

pub(super) struct Conic<'a> {
    center: &'a catallax_shapes::Point3,
    normal: &'a catallax_shapes::Vector3,
    enclosing_squared: &'a Real,
    inscribed_squared: Option<&'a Real>,
}

impl<'a> Conic<'a> {
    pub(super) fn is_ellipse(&self) -> bool {
        self.inscribed_squared.is_some()
    }

    fn from_curve(curve: &'a Curve) -> Option<Self> {
        match curve {
            Curve::Circle(c) => Some(Self {
                center: &c.center,
                normal: &c.normal,
                enclosing_squared: &c.radius_sq,
                inscribed_squared: None,
            }),
            Curve::Ellipse(e) => Some(Self {
                center: &e.center,
                normal: &e.normal,
                enclosing_squared: &e.major_sq,
                inscribed_squared: Some(&e.minor_sq),
            }),
            _ => None,
        }
    }
}

pub(super) fn complete_conic<'a>(
    boundary: &[NumericalTrim],
    edges: &'a [NumericalEdge],
) -> Option<Conic<'a>> {
    let [trim] = boundary else { return None };
    let edge = edges.get(trim.edge)?;
    (edge.vertices[0] == edge.vertices[1])
        .then(|| Conic::from_curve(&edge.curve))
        .flatten()
}

pub(super) fn has_ellipse(face: &NumericalFace, edges: &[NumericalEdge]) -> bool {
    face.loops.iter().flatten().any(|trim| {
        edges
            .get(trim.edge)
            .is_some_and(|edge| matches!(edge.curve, Curve::Ellipse(_)))
    })
}

struct ProjectedCircle {
    center: [Ball; 2],
    enclosing_radius: Rational,
    interior_radius: Option<Rational>,
}

fn projected_circle(
    face: &NumericalFace,
    circle: Conic<'_>,
    outer: bool,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<ProjectedCircle, Refusal> {
    let center = [
        dec.enclose_budgeted_at(&circle.center.x, BITS)?,
        dec.enclose_budgeted_at(&circle.center.y, BITS)?,
        dec.enclose_budgeted_at(&circle.center.z, BITS)?,
    ];
    let center = face
        .surface
        .parameters_of(&center, dec)?
        .ok_or_else(|| bad("trim", "circular boundary has no finite planar projection"))?;
    let radius = dec
        .enclose_budgeted_at(circle.enclosing_squared, BITS)?
        .sqrt()
        .ok_or_else(|| bad("trim", "circular boundary radius is unresolved"))?;
    let interior_radius = if outer {
        let Surface::Plane(plane) = &face.surface else {
            return Err(bad("trim", "circular boundary needs a planar support"));
        };
        let normal = [
            dec.enclose_budgeted_at(&circle.normal.x, BITS)?,
            dec.enclose_budgeted_at(&circle.normal.y, BITS)?,
            dec.enclose_budgeted_at(&circle.normal.z, BITS)?,
        ];
        let plane_normal = [
            dec.enclose_budgeted_at(&plane.normal.x, BITS)?,
            dec.enclose_budgeted_at(&plane.normal.y, BITS)?,
            dec.enclose_budgeted_at(&plane.normal.z, BITS)?,
        ];
        let dot = &normal[0] * &plane_normal[0]
            + &normal[1] * &plane_normal[1]
            + &normal[2] * &plane_normal[2];
        let normal_sq = normal[0].square() + normal[1].square() + normal[2].square();
        let plane_sq =
            plane_normal[0].square() + plane_normal[1].square() + plane_normal[2].square();
        let cosine = dot
            .square()
            .checked_div(&(normal_sq * plane_sq))
            .and_then(|value| value.sqrt())
            .ok_or_else(|| bad("trim", "circular outer projection is unresolved"))?;
        // Project the inscribed disk. Orthogonal projection shrinks its
        // shortest axis by the absolute cosine of the inclination.
        let minor = if let Some(squared) = circle.inscribed_squared {
            dec.enclose_budgeted_at(squared, BITS)?
                .sqrt()
                .ok_or_else(|| bad("trim", "conic minor radius is unresolved"))?
                .lo()
        } else {
            radius.lo()
        };
        Some(&(&minor * &cosine.lo()) - tolerance)
    } else {
        None
    };
    Ok(ProjectedCircle {
        center,
        enclosing_radius: &radius.hi() + tolerance,
        interior_radius,
    })
}

fn segment_distance_squared(
    center: &[Ball; 2],
    trim: &NumericalTrim,
    dec: &mut Decider,
) -> Result<Ball, Refusal> {
    dec.charge_work(1)?;
    let [a, b] = &trim.uv;
    let v = [&b[0] - &a[0], &b[1] - &a[1]];
    let length = &v[0] * &v[0] + &v[1] * &v[1];
    if length.is_zero() {
        return Err(bad("trim", "empty boundary segment"));
    }
    let delta: [Ball; 2] = std::array::from_fn(|i| &center[i] - &Ball::from_rational(&a[i], BITS));
    let parameter = (&delta[0] * &Ball::from_rational(&v[0], BITS)
        + &delta[1] * &Ball::from_rational(&v[1], BITS))
        .checked_div(&Ball::from_rational(&length, BITS))
        .ok_or_else(|| bad("trim", "boundary segment projection is unresolved"))?;
    let zero = Rational::zero();
    let one = Rational::one();
    let lo = Ball::from_rational(&parameter.lo().max(zero.clone()).min(one.clone()), BITS);
    let hi = Ball::from_rational(&parameter.hi().max(zero).min(one), BITS);
    let parameter = lo.hull(&hi);
    let residual: [Ball; 2] =
        std::array::from_fn(|i| &delta[i] - &(&parameter * &Ball::from_rational(&v[i], BITS)));
    Ok(residual[0].square() + residual[1].square())
}

fn circle_clearance(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let elliptic = has_ellipse(face, edges);
    if elliptic
        && face.loops.iter().any(|boundary| {
            complete_conic(boundary, edges).is_none()
                && boundary.iter().any(|trim| {
                    !edges
                        .get(trim.edge)
                        .is_some_and(|edge| matches!(edge.curve, Curve::Line(_)))
                })
        })
    {
        return Err(bad(
            "trim",
            "elliptic clearance needs complete conics or straight boundaries",
        ));
    }
    let mut circles = Vec::with_capacity(face.loops.len());
    for (index, boundary) in face.loops.iter().enumerate() {
        circles.push(
            complete_conic(boundary, edges)
                .map(|circle| projected_circle(face, circle, index == 0, tolerance, dec))
                .transpose()?,
        );
    }
    for (i, circle) in circles.iter().enumerate() {
        let Some(circle) = circle else { continue };
        for (j, boundary) in face.loops.iter().enumerate() {
            if i == j {
                continue;
            }
            dec.charge_work(1)?;
            if let Some(other) = &circles[j] {
                if i > j {
                    continue;
                }
                let distance = ((&circle.center[0] - &other.center[0]).square()
                    + (&circle.center[1] - &other.center[1]).square())
                .sqrt()
                .ok_or_else(|| bad("trim", "circle separation is unresolved"))?;
                let clear = if let Some(radius) = &circle.interior_radius {
                    &distance.hi() + &other.enclosing_radius < *radius
                } else {
                    distance.lo() > &circle.enclosing_radius + &other.enclosing_radius
                };
                if !clear {
                    return Err(bad(
                        "trim",
                        format!(
                            "face {} circular boundaries {i}/{j} lack continuous clearance: center distance {}, enclosing radii {}/{}, first interior radius {:?}",
                            face.key,
                            distance.mid().to_f64_nearest(),
                            circle.enclosing_radius.to_f64_nearest(),
                            other.enclosing_radius.to_f64_nearest(),
                            circle
                                .interior_radius
                                .as_ref()
                                .map(Rational::to_f64_nearest),
                        ),
                    ));
                }
                continue;
            }
            for trim in boundary {
                let edge = edges
                    .get(trim.edge)
                    .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
                if let Curve::Circle(arc) = &edge.curve {
                    // The complete projected ellipse bounds every retained arc.
                    // Its enclosing and inscribed disks certify both nesting
                    // directions without trusting the arc's endpoint chords.
                    let other = projected_circle(
                        face,
                        Conic {
                            center: &arc.center,
                            normal: &arc.normal,
                            enclosing_squared: &arc.radius_sq,
                            inscribed_squared: None,
                        },
                        true,
                        tolerance,
                        dec,
                    )?;
                    let distance = ((&circle.center[0] - &other.center[0]).square()
                        + (&circle.center[1] - &other.center[1]).square())
                    .sqrt()
                    .ok_or_else(|| bad("trim", "circle/arc separation is unresolved"))?;
                    let clear = if let Some(radius) = &circle.interior_radius {
                        &distance.hi() + &other.enclosing_radius < *radius
                    } else {
                        distance.lo() > &circle.enclosing_radius + &other.enclosing_radius
                            || other.interior_radius.as_ref().is_some_and(|radius| {
                                &distance.hi() + &circle.enclosing_radius < *radius
                            })
                    };
                    if !clear {
                        return Err(bad("trim", "circular arc lacks continuous rim clearance"));
                    }
                    continue;
                }
                if !matches!(edge.curve, Curve::Line(_)) {
                    return Err(bad(
                        "trim",
                        "complete circular boundaries need finite-line, circular-arc or complete-circle neighbours",
                    ));
                }
                if let Some(radius) = &circle.interior_radius {
                    dec.charge_work(1)?;
                    let delta: [Ball; 2] = std::array::from_fn(|axis| {
                        &circle.center[axis] - &Ball::from_rational(&trim.uv[0][axis], BITS)
                    });
                    if radius.sign() != Sign::Positive
                        || (delta[0].square() + delta[1].square()).hi() >= radius * radius
                    {
                        return Err(bad("trim", "hole leaves the circular outer boundary"));
                    }
                } else if segment_distance_squared(&circle.center, trim, dec)?.lo()
                    <= &circle.enclosing_radius * &circle.enclosing_radius
                {
                    return Err(bad(
                        "trim",
                        "complete circular hole lacks continuous clearance above the requested tolerance",
                    ));
                }
            }
        }
    }
    Ok(())
}

// A regular longitude/latitude chart excludes both poles. SMLib's analytic
// sphere and OCCT's spherical surface use the same latitude convention
// (degrees in SMLib, radians here and in STEP).
fn latitude_domain(lo: &Rational, hi: &Rational) -> Result<(), Refusal> {
    let half_pi = Ball::pi(BITS).lo().mul_pow2(-1);
    if lo <= &(-&half_pi) || hi >= &half_pi {
        return Err(Refusal::new(
            "numerical.sphere-pole-domain-unverified",
            "a regular sphere chart must stay strictly between both latitude poles",
        ));
    }
    Ok(())
}

/// Complete control-hull bounds for a native parameter curve, not samples.
/// Wrapped native seams retain their separate refusal until certified.
pub(super) fn check_native_domain(
    surface: &Surface,
    bounds: &[[Rational; 2]; 2],
) -> Result<(), Refusal> {
    let (axes, code) = match surface {
        Surface::Sphere(_) => (1, "numerical.native-sphere-domain-unverified"),
        Surface::Torus(_) => (2, "numerical.native-torus-domain-unverified"),
        _ => {
            return Err(bad(
                "unsupported",
                "native angular bounds require a sphere or ring torus",
            ));
        }
    };
    let turn = Ball::pi(BITS).lo() * Rational::from_i64(2);
    for range in &bounds[..axes] {
        if &range[1] - &range[0] >= turn {
            return Err(Refusal::new(
                code,
                "the complete native-curve hull needs a single regular angular chart; a wrapped native seam has no complete certificate",
            ));
        }
    }
    if matches!(surface, Surface::Sphere(_)) {
        latitude_domain(&bounds[1][0], &bounds[1][1])?;
    }
    Ok(())
}

pub(super) fn check_periodic_domain(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    if matches!(face.surface, Surface::Sphere(_)) {
        let mut values = face
            .loops
            .iter()
            .flatten()
            .flat_map(|trim| &trim.uv)
            .map(|uv| &uv[1]);
        let first = values
            .next()
            .ok_or_else(|| bad("trim", "a sphere needs a finite chart boundary"))?;
        let (lo, hi) = values.fold((first, first), |(lo, hi), value| {
            (lo.min(value), hi.max(value))
        });
        latitude_domain(lo, hi)?;
    }
    periodic::check_loops(face, edges, dec)
}
