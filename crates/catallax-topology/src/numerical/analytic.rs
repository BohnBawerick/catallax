//! Finite analytic numerical admission. No exact incidence is inferred.

use std::collections::BTreeMap;

use catallax_numbers::refund_on_refusal;

use super::*;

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
            "a circle needs an open arc below one turn or an explicitly closed single period",
        ));
    }
    Ok(())
}

pub(super) fn supports(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Plane(_)
            | Surface::Cylinder(_)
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
                    .is_some_and(|edge| matches!(edge.curve, Curve::Circle(_)))
            }))
}

pub(super) fn projected_edge(face: &NumericalFace, edge: &NumericalEdge) -> bool {
    matches!(face.surface, Surface::Plane(_))
        && matches!(edge.curve, Curve::Circle(_) | Curve::BSpline(_))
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
    if matches!(face.surface, Surface::Cylinder(_) | Surface::Cone(_)) {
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
                .is_some_and(|edge| matches!(edge.curve, Curve::Circle(_)))
        })
    {
        return curved::check_loops(face, edges, dec);
    }
    // Chord polygons omit circular bulges. Complete rims additionally require
    // continuous projected-disk containment and separation under the stated cap.
    let mut complete = false;
    for boundary in &face.loops {
        for trim in boundary {
            dec.charge_work(1)?;
            if let Some(edge) = edges.get(trim.edge)
                && edge.vertices[0] == edge.vertices[1]
                && matches!(edge.curve, Curve::Circle(_))
            {
                if boundary.len() != 1 {
                    return Err(bad(
                        "trim",
                        "a complete planar circle must own its boundary",
                    ));
                }
                complete = true;
            }
        }
    }
    let cleared = if complete && face.loops.len() > 1 {
        circle_clearance(face, edges, tolerance, dec)?
    } else {
        BTreeMap::new()
    };
    let sampled = sample_planar_loops(face, edges, dec)?;
    super::check_loops(
        &sampled,
        Some(ClearedCircles {
            face,
            edges,
            cleared,
        }),
        dec,
    )
}

fn sample_planar_loops(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    dec: &mut Decider,
) -> Result<NumericalFace, Refusal> {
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
    Ok(sampled)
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

/// A complete finite circular boundary, independently of its material role.
pub(super) fn complete_circle<'a>(
    boundary: &[NumericalTrim],
    edges: &'a [NumericalEdge],
) -> Option<&'a catallax_shapes::Circle> {
    let [trim] = boundary else { return None };
    let edge = edges.get(trim.edge)?;
    if edge.vertices[0] != edge.vertices[1] {
        return None;
    }
    match &edge.curve {
        Curve::Circle(circle) => Some(circle),
        _ => None,
    }
}

struct ProjectedCircle {
    center: [Ball; 2],
    enclosing_radius: Rational,
    interior_radius: Option<Rational>,
}

fn projected_circle(
    face: &NumericalFace,
    circle: &catallax_shapes::Circle,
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
        .enclose_budgeted_at(&circle.radius_sq, BITS)?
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
        // A tilted circle projects to an ellipse. Its inscribed disk uses
        // r*|cos(angle)|, not the enclosing radius used for holes.
        Some(&(&radius.lo() * &cosine.lo()) - tolerance)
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

type ClearedArcPairs = BTreeMap<(usize, usize), Vec<ClearedArc>>;

pub(super) struct ClearedCircles<'a> {
    face: &'a NumericalFace,
    edges: &'a [NumericalEdge],
    cleared: ClearedArcPairs,
}

#[derive(Debug)]
struct ClearedArc {
    trim: usize,
    center: [Rational; 2],
}

impl<'a> ClearedCircles<'a> {
    pub(super) fn for_native_polygon(face: &'a NumericalFace, edges: &'a [NumericalEdge]) -> Self {
        Self {
            face,
            edges,
            cleared: BTreeMap::new(),
        }
    }

    pub(super) fn is_complete(&self, index: usize) -> bool {
        complete_circle(&self.face.loops[index], self.edges).is_some()
    }

    pub(super) fn nests(
        &self,
        circle: usize,
        boundary: usize,
        sampled: &[NumericalTrim],
        point: &[Rational; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(arcs) = self.cleared.get(&(circle, boundary)) else {
            return Ok(false);
        };
        match refund_on_refusal(|| -> Result<(), Option<Refusal>> {
            let nested = self
                .arc_nesting_parity(boundary, sampled, point, arcs, dec)
                .map_err(Some)?;
            nested.then_some(()).ok_or(None)
        }) {
            Ok(()) => Ok(true),
            Err(None) => Ok(false),
            Err(Some(refusal)) if refusal.code == "numbers.operation-budget" => Ok(false),
            Err(Some(refusal)) => Err(refusal),
        }
    }

    fn arc_nesting_parity(
        &self,
        boundary: usize,
        sampled: &[NumericalTrim],
        point: &[Rational; 2],
        arcs: &[ClearedArc],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut inside = false;
        let subdivisions = SUBDIVISIONS as usize;
        for arc in arcs {
            let trim = &self.face.loops[boundary][arc.trim];
            let edge = &self.edges[trim.edge];
            let [a, b] = if trim.sense == Sense::Same {
                edge.parameters.each_ref()
            } else {
                [&edge.parameters[1], &edge.parameters[0]]
            };
            let chords = &sampled[arc.trim * subdivisions..(arc.trim + 1) * subdivisions];
            for (index, chord) in (0..SUBDIVISIONS).zip(chords) {
                let [start, end] = chord.uv.each_ref();
                let side = super::orient(start, end, point).sign();
                if side != Sign::Zero && side == super::orient(start, end, &arc.center).sign() {
                    continue;
                }
                let step = (b - a) * Rational::from_ratio(1, SUBDIVISIONS).unwrap();
                let lo = a + &(&step * &Rational::from_i64(index));
                let hi = &lo + &step;
                inside ^= super::crosses_right_ray(point, start, end)
                    ^ arc_ray_parity(
                        &self.face.surface,
                        &edge.curve,
                        point,
                        [&lo, &hi],
                        [start, end],
                        0,
                        dec,
                    )?;
            }
        }
        Ok(inside)
    }
}

// A box missing the witness lets us deform the arc to its chord without
// crossing the witness. Bisect only the spans whose boxes cannot prove this.
fn arc_ray_parity(
    surface: &Surface,
    curve: &Curve,
    point: &[Rational; 2],
    range: [&Rational; 2],
    ends: [&[Rational; 2]; 2],
    depth: u32,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    dec.charge_work(1)?;
    let at = |parameter: &Ball| {
        let xyz = curve
            .evaluate(parameter, dec)?
            .expect("circular arc evaluates");
        surface
            .parameters_of(&xyz, dec)?
            .ok_or_else(|| bad("trim", "planar arc projection is unresolved"))
    };
    let [a, b] = range;
    let interval = Ball::from_rational(a, BITS).hull(&Ball::from_rational(b, BITS));
    let bounds = at(&interval)?;
    let [start, end] = ends;
    if (0..2).any(|axis| {
        let p = &point[axis];
        (bounds[axis].hi() < *p && start[axis] < *p && end[axis] < *p)
            || (bounds[axis].lo() > *p && start[axis] > *p && end[axis] > *p)
    }) {
        return Ok(super::crosses_right_ray(point, start, end));
    }
    if depth == BITS {
        return Err(bad("trim", "circular arc nesting is unresolved"));
    }
    let mid = (a + b) * Rational::from_ratio(1, 2).unwrap();
    let uv = at(&Ball::from_rational(&mid, BITS))?
        .each_ref()
        .map(Ball::mid);
    Ok(arc_ray_parity(
        surface,
        curve,
        point,
        [a, &mid],
        [start, &uv],
        depth + 1,
        dec,
    )? ^ arc_ray_parity(surface, curve, point, [&mid, b], [&uv, end], depth + 1, dec)?)
}

fn circle_clearance(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<ClearedArcPairs, Refusal> {
    let mut circles = Vec::with_capacity(face.loops.len());
    for (index, boundary) in face.loops.iter().enumerate() {
        circles.push(
            complete_circle(boundary, edges)
                .map(|circle| projected_circle(face, circle, index == 0, tolerance, dec))
                .transpose()?,
        );
    }
    let mut cleared = BTreeMap::new();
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
            let mut arcs = Vec::new();
            for (index, trim) in boundary.iter().enumerate() {
                let edge = edges
                    .get(trim.edge)
                    .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
                if let Curve::Circle(arc) = &edge.curve {
                    // The complete projected ellipse bounds every retained arc.
                    // Its enclosing and inscribed disks certify both nesting
                    // directions without trusting the arc's endpoint chords.
                    let other = projected_circle(face, arc, true, tolerance, dec)?;
                    let distance = ((&circle.center[0] - &other.center[0]).square()
                        + (&circle.center[1] - &other.center[1]).square())
                    .sqrt()
                    .ok_or_else(|| bad("trim", "circle/arc separation is unresolved"))?;
                    let inside_arc = circle.interior_radius.is_none()
                        && other.interior_radius.as_ref().is_some_and(|radius| {
                            &distance.hi() + &circle.enclosing_radius < *radius
                        });
                    let clear = if let Some(radius) = &circle.interior_radius {
                        &distance.hi() + &other.enclosing_radius < *radius
                    } else {
                        inside_arc
                            || distance.lo() > &circle.enclosing_radius + &other.enclosing_radius
                    };
                    if !clear {
                        return Err(bad("trim", "circular arc lacks continuous rim clearance"));
                    }
                    // A separated carrier cannot change the witness's winding.
                    // Only arcs on carriers enclosing a complete interior rim can.
                    if j != 0 && inside_arc {
                        arcs.push(ClearedArc {
                            trim: index,
                            center: other.center.each_ref().map(Ball::mid),
                        });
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
            if !arcs.is_empty() {
                cleared.insert((i, j), arcs);
            }
        }
    }
    Ok(cleared)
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
