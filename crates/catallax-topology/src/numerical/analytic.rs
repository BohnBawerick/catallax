//! Finite analytic numerical admission. No exact incidence is inferred.

use std::{cmp::Ordering, collections::BTreeMap};

use catallax_numbers::count_uncharged_work;

use super::*;
use catallax_numbers::{Outcome, Real};
use catallax_shapes::EllipticCylinder;

mod nesting;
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

/// Checks a face's boundaries. `tolerance` is the clearance a complete rim
/// keeps from its neighbours. `ends` bounds each of the two gaps between an
/// arc's own end and its trim's declared end: the tolerance a file recorded
/// in recorded admission, the admission tolerance otherwise.
pub(super) fn check_loops(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    tolerance: &Rational,
    ends: &Rational,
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
    if matches!(face.surface, Surface::EllipticCylinder(_)) {
        return super::check_loops(face, None, dec);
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
    let enclosed = if complete && face.loops.len() > 1 {
        circle_clearance(face, edges, tolerance, ends, dec)?
    } else {
        BTreeMap::new()
    };
    let mut winding = nesting::FiniteLoops::for_face(face, edges);
    let sampled = sample_planar_loops(face, edges, winding.as_mut(), dec)?;
    super::check_loops(
        &sampled,
        Some(ClearedCircles {
            face,
            edges,
            enclosed,
        }),
        dec,
    )?;
    winding.map_or(Ok(()), |loops| loops.check(dec))
}

fn sample_planar_loops(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    mut winding: Option<&mut nesting::FiniteLoops<'_>>,
    dec: &mut Decider,
) -> Result<NumericalFace, Refusal> {
    let mut sampled = face.clone();
    sampled.loops.clear();
    for (loop_index, boundary) in face.loops.iter().enumerate() {
        let mut polygon = Vec::new();
        for (index, trim) in boundary.iter().enumerate() {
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
                    if i == 1
                        && let Some(loops) = winding.as_deref_mut()
                        && let Some(uv) = loops.sample(loop_index, index, &t, dec)?
                    {
                        uv
                    } else {
                        let point = crate::numerical::curve_at(&edge.curve, &t, dec)?
                            .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
                        let at = face
                            .surface
                            .parameters_of(&point, dec)?
                            .ok_or_else(|| bad("trim", "planar curve projection is unresolved"))?;
                        if let Some(loops) = winding.as_deref_mut() {
                            loops.record(loop_index, index, i, &at);
                        }
                        at.each_ref().map(Ball::mid)
                    }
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

pub(super) fn check_elliptic_wall(
    face: &NumericalFace,
    cylinder: &EllipticCylinder,
    edges: &[NumericalEdge],
    vertices: &[NumericalVertex],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let incomplete = || {
        bad(
            "trim",
            "an elliptic wall requires two complete rims and a paired seam",
        )
    };
    let [boundary] = face.loops.as_slice() else {
        return Err(incomplete());
    };
    if boundary.len() != 4 {
        return Err(incomplete());
    }
    let mut rims = boundary.iter().filter(|trim| {
        edges.get(trim.edge).is_some_and(|edge| {
            matches!(edge.curve, Curve::Ellipse(_)) && edge.vertices[0] == edge.vertices[1]
        })
    });
    let (Some(first), Some(second), None) = (rims.next(), rims.next(), rims.next()) else {
        return Err(incomplete());
    };
    if first.edge == second.edge || periodic_cell(face, edges, dec)?.is_none() {
        return Err(incomplete());
    }

    let [start, end] = [first, second].map(|rim| &vertices[edges[rim.edge].vertices[0]].position);
    check_generator(start, end, &cylinder.axis, false, dec)
}

/// Recheck the two admitted rim anchors against the extrusion axis as written.
/// A proved loss of collinearity is an encoding refusal, not a source defect.
pub fn check_written_elliptic_generator(
    start: &[Rational; 3],
    end: &[Rational; 3],
    axis: &catallax_shapes::Vector3,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    check_generator(start, end, axis, true, dec)
}

fn check_generator(
    start: &[Rational; 3],
    end: &[Rational; 3],
    axis: &catallax_shapes::Vector3,
    written: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let delta = catallax_shapes::Vector3::new(
        (&end[0] - &start[0]).into(),
        (&end[1] - &start[1]).into(),
        (&end[2] - &start[2]).into(),
    );
    let cross = delta.cross(axis);
    let invalid = || bad("trim", "elliptic rim anchors must share one generatrix");
    match dec.sign(&cross.dot(&cross)) {
        Outcome::ProvenCoincident(_) if start != end => Ok(()),
        Outcome::Refused(refusal) => Err(refusal),
        Outcome::NotExact(reason) => Err(invalid().keeping(reason)),
        _ if written => Err(invalid().at_representation_limit()),
        _ => Err(invalid()),
    }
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

fn closed_rim_curve<'a>(
    boundary: &[NumericalTrim],
    edges: &'a [NumericalEdge],
) -> Option<&'a Curve> {
    let [trim] = boundary else { return None };
    let edge = edges.get(trim.edge)?;
    (edge.vertices[0] == edge.vertices[1]).then_some(&edge.curve)
}

fn complete_circle<'a>(
    boundary: &[NumericalTrim],
    edges: &'a [NumericalEdge],
) -> Option<Conic<'a>> {
    let curve = closed_rim_curve(boundary, edges)?;
    match curve {
        Curve::Circle(_) => Conic::from_curve(curve),
        _ => None,
    }
}

pub(super) fn complete_conic<'a>(
    boundary: &[NumericalTrim],
    edges: &'a [NumericalEdge],
) -> Option<Conic<'a>> {
    Conic::from_curve(closed_rim_curve(boundary, edges)?)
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
    // With the interior radius: the circle's normal along the plane's, as
    // their dot product and as the cosine of the angle between them. The dot
    // product is not zero where that radius is positive.
    along: Option<[Ball; 2]>,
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
    let mut along = None;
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
        let interior = &(&minor * &cosine.lo()) - tolerance;
        along = Some([dot, cosine]);
        Some(interior)
    } else {
        None
    };
    Ok(ProjectedCircle {
        center,
        enclosing_radius: &radius.hi() + tolerance,
        interior_radius,
        along,
    })
}

// How far a circle leans out of its face's plane: (1 - c) / (1 + c) for the
// least cosine c of the angle between the two normals, and zero for a circle
// in the plane.
//
// The cosine's enclosure cannot say that a circle is in the plane: its lower
// end stays under one. Rational normals are compared exactly. Others are
// along the plane's when the enclosure reaches one.
fn lean(face: &NumericalFace, circle: &catallax_shapes::Circle, cosine: &Ball) -> Rational {
    let level = match &face.surface {
        Surface::Plane(plane) => match (rationals(&circle.normal), rationals(&plane.normal)) {
            (Some(own), Some(support)) => (0..3).all(|axis| {
                let (next, last) = ((axis + 1) % 3, (axis + 2) % 3);
                own[next] * support[last] == own[last] * support[next]
            }),
            _ => cosine.hi() >= Rational::one(),
        },
        _ => false,
    };
    if level {
        Rational::zero()
    } else {
        (Rational::one() - cosine.lo()) / (Rational::one() + cosine.lo())
    }
}

// A vector's components where all three are rational.
fn rationals(vector: &catallax_shapes::Vector3) -> Option<[&Rational; 3]> {
    Some([
        vector.x.rational_ref()?,
        vector.y.rational_ref()?,
        vector.z.rational_ref()?,
    ])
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

/// A complete rim, by its loop and another boundary's, whose cleared disk
/// lies in the carrier disk of at least one of that boundary's arcs.
type EnclosedRims = BTreeMap<(usize, usize), EnclosedRim>;

#[derive(Debug)]
struct EnclosedRim {
    // The rim's projected centre, a point of its cleared disk.
    center: [Rational; 2],
    // The arcs whose carrier disk holds that disk, by trim in the boundary.
    arcs: BTreeMap<usize, HoldingArc>,
    // Points between a curved trim's ends, by trim, in its order. The chords
    // through them pass that disk on the same side as the curve does.
    joints: BTreeMap<usize, Vec<[Rational; 2]>>,
}

#[derive(Debug)]
struct HoldingArc {
    // The carrier's projected centre.
    center: [Rational; 2],
    // The way the trim turns round that centre in the face's parameters:
    // positive is counter-clockwise.
    turn: Sign,
    // The size of the trim's parameter span, which is under a whole turn.
    span: Rational,
}

impl HoldingArc {
    /// Whether the region between this arc and the chord from `a` to `b`,
    /// its trim's declared ends, holds `point`, a point of the carrier disk.
    ///
    /// The ray from `point` straight away from the carrier's centre leaves
    /// the carrier once. It meets the arc when its direction lies in the
    /// angle the arc turns through at that centre, from `a` to `b`. The
    /// region holds the point when that ray meets exactly one of the arc
    /// and the chord.
    fn segment_holds(&self, a: &[Rational; 2], b: &[Rational; 2], point: &[Rational; 2]) -> bool {
        let center = &self.center;
        let from = side(center, a, point);
        let to = side(center, b, point);
        let against = opposite(self.turn);
        // The wedge from `a` round to `b` the way the arc turns, as the two
        // ends sit: under a half turn when `b` is on the turning side of
        // `a`, over when it is on the other.
        let [across, along] = self.about(a, b);
        let wide = self.span > Ball::pi(BITS).mid();
        let meets_arc = match (across.sign(), along.sign()) {
            // Both ends on one ray from the centre: no turn or a whole one.
            (Sign::Zero, Sign::Positive) => wide,
            (Sign::Zero, _) => from == self.turn,
            (sign, _) => {
                let wedge = if sign == self.turn {
                    from == self.turn && to == against
                } else {
                    !(to == self.turn && from == against)
                };
                wedge != self.passes_start(&across, &along, wide)
            }
        };
        // The chord's ends lie either side of the ray's line, and the point
        // moves towards the chord's line as it moves away from the centre.
        let ahead = super::orient(a, b, point);
        let nearing = moved(&(&ahead - &super::orient(a, b, center)), a, b);
        let meets_chord = from != to && nearing == opposite(moved(&ahead, a, b));
        meets_arc != meets_chord
    }

    // The cross and dot products of the two ends' offsets from the centre.
    fn about(&self, a: &[Rational; 2], b: &[Rational; 2]) -> [Rational; 2] {
        let center = &self.center;
        let along = (0..2)
            .map(|axis| (&a[axis] - &center[axis]) * (&b[axis] - &center[axis]))
            .fold(Rational::zero(), |sum, product| sum + product);
        [super::orient(center, a, b), along]
    }

    /// Whether the declared ends `a` and `b` settle how far the arc turns.
    ///
    /// `offset` bounds the sine of the angle at the centre between a
    /// declared end and the arc's own end, and clearance keeps it under
    /// one. `lean` bounds the sine of the angle by which a leaning circle's
    /// image runs ahead of the circle or behind it. So the arc's turn is
    /// within twice both angles of its span, and it ends at the second
    /// declared end. The turns that end there are whole turns apart.
    /// `passes_start` takes the one nearest the span, and that is the arc's
    /// turn unless the next nearest is within those bounds too. Then two
    /// turns fit, and the ends do not place the arc.
    ///
    /// A circle in the plane does not lean, and clearance kept both its
    /// offsets under a quarter turn, so its ends always settle the turn.
    fn placed(&self, [a, b]: &[[Rational; 2]; 2], lean: &Rational, offset: &Rational) -> bool {
        let one = Rational::one();
        let (lean_sq, offset_sq) = (lean * lean, offset * offset);
        // Both angles together under a quarter turn: the next nearest turn
        // is over a half turn from the span, beyond the bounds.
        if lean.sign() == Sign::Zero || &lean_sq + &offset_sq < one {
            return true;
        }
        let ball = |value: &Rational| Ball::from_rational(value, BITS);
        // The cosine of twice both angles together.
        let Some(root) = ball(&((&one - &lean_sq) * (&one - &offset_sq))).sqrt() else {
            return false;
        };
        let two = Rational::from_i64(2);
        let bound = &ball(&((&one - &(&two * &lean_sq)) * (&one - &(&two * &offset_sq))))
            - &(&ball(&(&(lean * offset) * &Rational::from_i64(4))) * &root);
        // The cosine of the short way from the first end, turned by the
        // span, to the second end, times both ends' distances from the
        // centre.
        let [across, along] = self.about(a, b);
        let span = ball(&self.span);
        let sine = if self.turn == Sign::Positive {
            span.sin()
        } else {
            -span.sin()
        };
        let short_way = &(&span.cos() * &ball(&along)) + &(&sine * &ball(&across));
        let center = &self.center;
        let far = [a, b]
            .map(|end| {
                let (x, y) = (&end[0] - &center[0], &end[1] - &center[1]);
                &x * &x + &y * &y
            })
            .into_iter()
            .fold(one, |product, length| product * length);
        let Some(far) = ball(&far).sqrt() else {
            return false;
        };
        // The next nearest turn is out of bounds when the short way is under
        // a whole turn less twice both angles.
        certain(&(&short_way - &(&bound * &far))) == Sign::Positive
    }

    /// Whether the arc's angle is a whole turn away from the wedge its ends
    /// show. `across` and `along` are the cross and dot products of the
    /// ends' offsets from the centre.
    ///
    /// The arc turns from the first end by its parameter span and then the
    /// short way to the second end. A declared end can sit off the arc's own
    /// end, and that short way makes up for both offsets. `placed` has
    /// shown that no other turn fits them. The wedge is a whole turn out
    /// when the short way passes the first end's direction.
    fn passes_start(&self, across: &Rational, along: &Rational, wide: bool) -> bool {
        let against = opposite(self.turn);
        let span = Ball::from_rational(&self.span, BITS);
        let sine = span.sin();
        // The side of the turned end that holds the first end.
        let back = match certain(&sine) {
            Sign::Positive => against,
            Sign::Negative => self.turn,
            Sign::Zero => return false,
        };
        // The first end turned by the span, crossed with the second end.
        let turned = if self.turn == Sign::Positive {
            sine
        } else {
            -sine
        };
        let short_way = certain(
            &(&(&span.cos() * &Ball::from_rational(across, BITS))
                - &(&turned * &Ball::from_rational(along, BITS))),
        );
        match short_way {
            // The turned end and the second end point the same way to
            // within rounding. Only ends on almost one ray can then be a
            // whole turn out, and their exact order says so.
            Sign::Zero => along.sign() == Sign::Positive && (across.sign() == against) != wide,
            sign => sign == back && sign == across.sign(),
        }
    }
}

/// The complete rims of a planar face and what their disk clearance found.
pub(super) struct ClearedCircles<'a> {
    face: &'a NumericalFace,
    edges: &'a [NumericalEdge],
    enclosed: EnclosedRims,
}

impl<'a> ClearedCircles<'a> {
    /// Names the complete rims only. A native polygon keeps its sampled
    /// witnesses, and the analytic pass before it has decided the arcs.
    pub(super) fn for_native_polygon(face: &'a NumericalFace, edges: &'a [NumericalEdge]) -> Self {
        Self {
            face,
            edges,
            enclosed: BTreeMap::new(),
        }
    }

    pub(super) fn is_complete(&self, index: usize) -> bool {
        complete_conic(&self.face.loops[index], self.edges).is_some()
    }

    /// Whether the complete rim `circle` lies inside `boundary`, decided
    /// against that boundary's lines and arcs. `witness` is the rim's point
    /// that the polygon check tests, and `sampled` is the boundary's polygon
    /// from that check, with `SUBDIVISIONS` chords for each trim. The answer
    /// is `None` when no arc's carrier holds the rim, and the polygon witness
    /// then stands.
    ///
    /// This is the polygon check with each arc's chords replaced by the arc.
    /// A line keeps the witness, the sampled chords and the crossing rule of
    /// `inside_loop`, so a line is judged exactly as there. Its first and
    /// last chords run to the trim's declared ends and can pass through the
    /// rim, which clearance does not rule out.
    ///
    /// An arc is judged at the rim's centre, because clearance left the
    /// rim's whole disk on one side of it. The arc runs from one declared
    /// end to the other, as its declared chord does, and it winds round the
    /// centre once more than that chord when the region between arc and
    /// chord holds the centre. A carrier clear of the rim holds its arc and
    /// chord, so it adds nothing. `HoldingArc::segment_holds` decides the
    /// others. The chord is counted as the witness sees it, so its count is
    /// carried from the centre to the witness when the chord parts the two.
    ///
    /// No sampled point of an arc is read. An arc is placed by its trim's
    /// declared ends, by its parameter span and by the way it turns.
    /// `moved` settles exact orientation ties. The angular comparisons use
    /// the same working precision as clearance. The chords this check reads
    /// and its arithmetic count as uncharged work.
    pub(super) fn inside(
        &self,
        circle: usize,
        boundary: usize,
        witness: &[Rational; 2],
        sampled: &[NumericalTrim],
    ) -> Option<bool> {
        let rim = self.enclosed.get(&(circle, boundary))?;
        let center = &rim.center;
        let mut inside = false;
        for (index, trim) in self.face.loops[boundary].iter().enumerate() {
            let line = self
                .edges
                .get(trim.edge)
                .is_some_and(|edge| matches!(edge.curve, Curve::Line(_)));
            if line {
                // The sampler gives each trim its chords, in order.
                let first = index * SUBDIVISIONS as usize;
                for chord in &sampled[first..first + SUBDIVISIONS as usize] {
                    count_uncharged_work(1);
                    inside ^= super::crosses_ray(&chord.uv, witness);
                }
                continue;
            }
            let [first, last] = &trim.uv;
            let joints = rim.joints.get(&index).map_or(&[][..], Vec::as_slice);
            for (a, b) in std::iter::once(first)
                .chain(joints)
                .zip(joints.iter().chain([last]))
            {
                count_uncharged_work(1);
                // The chord's crossing of the ray to the right of the
                // witness, with ties broken as for the centre.
                let crosses = (a[1] > witness[1]) != (b[1] > witness[1])
                    && (side(a, b, witness) == Sign::Positive) == (b[1] > a[1]);
                inside ^= crosses != parts(a, b, witness, center);
            }
            if let Some(arc) = rim.arcs.get(&index) {
                inside ^= arc.segment_holds(first, last, center);
            }
        }
        Some(inside)
    }
}

// Whether the chord from `a` to `b` parts `first` from `second`, with
// both points moved by (e, e^2) for a small positive e.
fn parts(
    a: &[Rational; 2],
    b: &[Rational; 2],
    first: &[Rational; 2],
    second: &[Rational; 2],
) -> bool {
    // The side of the line through the two moved points that holds an end
    // of the chord.
    let beside = |end: &[Rational; 2]| match super::orient(first, second, end).sign() {
        Sign::Zero => opposite(moved(&Rational::zero(), first, second)),
        sign => sign,
    };
    side(a, b, first) != side(a, b, second) && beside(a) != beside(b)
}

// The side of the line from `a` to `b` that holds `point` after a move by
// (e, e^2), for every small enough positive e. The move keeps a point of an
// open disk inside it and takes it off every line through two distinct
// points, so a centre on a chord or in line with a trim's end has a side.
fn side(a: &[Rational; 2], b: &[Rational; 2], point: &[Rational; 2]) -> Sign {
    moved(&super::orient(a, b, point), a, b)
}

// The sign after that move of `value`, which is the orientation of `a`, `b`
// and the point, or that orientation less a fixed one. Either gains
// e^2 (b.x - a.x) - e (b.y - a.y).
fn moved(value: &Rational, a: &[Rational; 2], b: &[Rational; 2]) -> Sign {
    let sign = |order| match order {
        Ordering::Less => Sign::Negative,
        Ordering::Equal => Sign::Zero,
        Ordering::Greater => Sign::Positive,
    };
    match value.sign() {
        Sign::Zero => match a[1].cmp(&b[1]) {
            Ordering::Equal => sign(b[0].cmp(&a[0])),
            order => sign(order),
        },
        decided => decided,
    }
}

// The sign every value in the ball has, or zero when they differ.
fn certain(value: &Ball) -> Sign {
    if value.lo().sign() == Sign::Positive {
        Sign::Positive
    } else if value.hi().sign() == Sign::Negative {
        Sign::Negative
    } else {
        Sign::Zero
    }
}

fn opposite(sign: Sign) -> Sign {
    match sign {
        Sign::Negative => Sign::Positive,
        Sign::Zero => Sign::Zero,
        Sign::Positive => Sign::Negative,
    }
}

/// Source: judgement. A piece this small lies within a millionth of its curve's
/// length of its chord, so one still not clear touches the rim for any use.
const CLEARANCE_HALVINGS: usize = 20;

fn unclear() -> Refusal {
    bad(
        "trim",
        "a curved boundary lacks continuous clearance from a complete rim",
    )
}

/// The homogeneous controls u w, v w, w of one piece of a rational curve in a
/// planar face's parameters, about a complete rim's centre.
type Piece = Vec<[Ball; 3]>;

fn spline_pieces(
    face: &NumericalFace,
    edge: &NumericalEdge,
    curve: &catallax_shapes::BSplineCurve,
    circle: &ProjectedCircle,
    dec: &mut Decider,
) -> Result<Vec<Piece>, Refusal> {
    let [from, to] = if edge.parameters[0] < edge.parameters[1] {
        edge.parameters.each_ref()
    } else {
        [&edge.parameters[1], &edge.parameters[0]]
    };
    let mut pieces = Vec::new();
    for (span, domain) in curve.spans() {
        let (lo, hi) = (domain[0].max(from), domain[1].min(to));
        if lo >= hi {
            continue;
        }
        let mut piece = Vec::new();
        for control in curve.span_bezier_controls_on(span, [lo, hi], dec)? {
            let [x, y, z, weight] = control.each_ref().map(|value| dec.ball_at(value, BITS));
            let weight = weight?;
            let divide = |value: Ball| value.checked_div(&weight).ok_or_else(unclear);
            let at = face
                .surface
                .parameters_of(&[divide(x?)?, divide(y?)?, divide(z?)?], dec)?
                .ok_or_else(unclear)?;
            piece.push([
                &(&at[0] - &circle.center[0]) * &weight,
                &(&at[1] - &circle.center[1]) * &weight,
                weight,
            ]);
        }
        pieces.push(piece);
    }
    Ok(pieces)
}

/// A circle's arc as rational quadratics of under a quarter turn each. The
/// middle control is where the end tangents meet, and its weight is the cosine
/// of half the piece's angle (Piegl and Tiller, "The NURBS Book", section 7.3).
fn arc_pieces(
    face: &NumericalFace,
    edge: &NumericalEdge,
    center: &[Ball; 2],
    circle: &ProjectedCircle,
    dec: &mut Decider,
) -> Result<Vec<Piece>, Refusal> {
    let from = edge.parameters.iter().min().expect("two parameters");
    let span = (&edge.parameters[1] - &edge.parameters[0]).abs();
    let quarter = Ball::pi(BITS).lo().mul_pow2(-1);
    let count = (1..=4)
        .map(Rational::from_i64)
        .find(|count| &span / count < quarter)
        .unwrap_or_else(|| Rational::from_i64(5));
    let half = &span / &(&count * &Rational::from_i64(2));
    let weight = Ball::from_rational(&half, BITS).cos();
    let one = Ball::from_rational(&Rational::one(), BITS);
    let at = |index: i64, dec: &mut Decider| -> Result<[Ball; 2], Refusal> {
        let t = from + &(&half * &Rational::from_i64(index));
        let point = crate::numerical::curve_at(&edge.curve, &t, dec)?.ok_or_else(unclear)?;
        let uv = face
            .surface
            .parameters_of(&point, dec)?
            .ok_or_else(unclear)?;
        Ok(std::array::from_fn(|axis| &uv[axis] - &circle.center[axis]))
    };
    let mut pieces = Vec::new();
    let mut start = at(0, dec)?;
    let mut index = 0;
    while Rational::from_i64(index) < count {
        let (middle, end) = (at(2 * index + 1, dec)?, at(2 * index + 2, dec)?);
        let [u, v] = std::array::from_fn(|axis| {
            let center = &center[axis] - &circle.center[axis];
            &middle[axis] - &(&center * &(&one - &weight))
        });
        let [a, b] = std::mem::replace(&mut start, end.clone());
        let [c, d] = end;
        pieces.push(vec![
            [a, b, one.clone()],
            [u, v, weight.clone()],
            [c, d, one.clone()],
        ]);
        index += 1;
    }
    Ok(pieces)
}

/// Proves an edge of a planar face, cut into `pieces`, clear of a complete rim:
/// outside a hole's enclosing disk, or inside a round outer boundary's
/// inscribed one. Positive weights keep each piece in the hull of its controls,
/// so it is halved (de Casteljau) until every hull is clear. The hulls at the
/// two ends take in the trim's declared ends. Gives the points between the
/// pieces, in the trim's order: a piece and its chord share a hull, so the
/// chords from one declared end to the other through those points pass a hole
/// on the edge's side.
fn rim_clearance(
    pieces: Vec<Piece>,
    edge: &NumericalEdge,
    trim: &NumericalTrim,
    circle: &ProjectedCircle,
    dec: &mut Decider,
) -> Result<Vec<[Rational; 2]>, Refusal> {
    let backwards = (edge.parameters[0] > edge.parameters[1]) != (trim.sense == Sense::Reversed);
    let mut ends = trim.uv.each_ref().map(|end| {
        std::array::from_fn::<Ball, 2, _>(|axis| {
            &Ball::from_rational(&end[axis], BITS) - &circle.center[axis]
        })
    });
    if backwards {
        ends.reverse();
    }
    let mut pieces: Vec<(Piece, usize)> = pieces.into_iter().rev().map(|p| (p, 0)).collect();
    let half = Ball::from_rational(&Rational::one().mul_pow2(-1), BITS);
    let mut joints = Vec::new();
    while let Some((piece, depth)) = pieces.pop() {
        dec.charge_work(1)?;
        let mut points = piece
            .iter()
            .map(|[u, v, weight]| Some([u.checked_div(weight)?, v.checked_div(weight)?]))
            .collect::<Option<Vec<[Ball; 2]>>>()
            .ok_or_else(unclear)?;
        let last = points.len() - 1;
        let clear = |points: &[[Ball; 2]]| match &circle.interior_radius {
            Some(radius) => {
                radius.sign() == Sign::Positive
                    && points
                        .iter()
                        .all(|[u, v]| (u.square() + v.square()).hi() < radius * radius)
            }
            None => leaves_disk(points, &circle.enclosing_radius),
        };
        // An end of the piece is a point of the edge.
        if !clear(&points[..1]) || !clear(&points[last..]) {
            return Err(unclear());
        }
        if joints.is_empty() {
            points.push(ends[0].clone());
        }
        if pieces.is_empty() {
            points.push(ends[1].clone());
        }
        if clear(&points) {
            if !pieces.is_empty() {
                let end = &points[last];
                joints.push(std::array::from_fn(|axis| {
                    (&end[axis] + &circle.center[axis]).mid()
                }));
            }
            continue;
        }
        if depth == CLEARANCE_HALVINGS {
            return Err(unclear());
        }
        let mut row = piece;
        let (mut first, mut second) = (Vec::new(), Vec::new());
        for count in (0..row.len()).rev() {
            first.push(row[0].clone());
            second.push(row[count].clone());
            for i in 0..count {
                row[i] = std::array::from_fn(|k| &(&row[i][k] + &row[i + 1][k]) * &half);
            }
        }
        second.reverse();
        pieces.push((second, depth + 1));
        pieces.push((first, depth + 1));
    }
    if backwards {
        joints.reverse();
    }
    Ok(joints)
}

/// Whether the hull of these points is strictly outside the disk of `radius`
/// about the origin. The nearest point of a hull that is, a corner or a point
/// of a side, has the hull beyond the line through it square to its direction.
fn leaves_disk(points: &[[Ball; 2]], radius: &Rational) -> bool {
    let squared = Ball::from_rational(&(radius * radius), BITS);
    let beyond = |way: &[Ball; 2]| {
        let reach = &squared * &(way[0].square() + way[1].square());
        points.iter().all(|point| {
            let along = &(&point[0] * &way[0]) + &(&point[1] * &way[1]);
            along.lo().sign() == Sign::Positive && along.square().lo() > reach.hi()
        })
    };
    points.iter().enumerate().any(|(index, a)| {
        beyond(a)
            || points[index + 1..].iter().any(|b| {
                let side = [&a[1] - &b[1], &b[0] - &a[0]];
                beyond(&side) || beyond(&side.map(|value| -value))
            })
    })
}

fn circle_clearance(
    face: &NumericalFace,
    edges: &[NumericalEdge],
    tolerance: &Rational,
    ends: &Rational,
    dec: &mut Decider,
) -> Result<EnclosedRims, Refusal> {
    let elliptic = has_ellipse(face, edges);
    if elliptic
        && face.loops.iter().any(|boundary| {
            complete_conic(boundary, edges).is_none()
                && boundary.iter().any(|trim| {
                    !edges.get(trim.edge).is_some_and(|edge| {
                        matches!(edge.curve, Curve::Line(_) | Curve::BSpline(_))
                    })
                })
        })
    {
        return Err(bad(
            "trim",
            "elliptic clearance needs complete conics, straight or spline boundaries",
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
    let mut enclosed = BTreeMap::new();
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
            let mut arcs = BTreeMap::new();
            let mut joints = BTreeMap::new();
            for (index, trim) in boundary.iter().enumerate() {
                let edge = edges
                    .get(trim.edge)
                    .ok_or_else(|| bad("trim", "trim names an unknown edge"))?;
                if let Curve::Circle(arc) = &edge.curve {
                    // The complete projected ellipse bounds every retained arc.
                    // Its enclosing and inscribed disks certify both nesting
                    // directions without trusting the arc's endpoint chords.
                    let other = projected_circle(
                        face,
                        Conic::from_curve(&edge.curve).expect("circle has a conic projection"),
                        true,
                        tolerance,
                        dec,
                    )?;
                    let distance = ((&circle.center[0] - &other.center[0]).square()
                        + (&circle.center[1] - &other.center[1]).square())
                    .sqrt()
                    .ok_or_else(|| bad("trim", "circle/arc separation is unresolved"))?;
                    let holds_rim = circle.interior_radius.is_none()
                        && other.interior_radius.as_ref().is_some_and(|radius| {
                            &distance.hi() + &circle.enclosing_radius < *radius
                        });
                    let clear = if let Some(radius) = &circle.interior_radius {
                        &distance.hi() + &other.enclosing_radius < *radius
                    } else {
                        holds_rim
                            || distance.lo() > &circle.enclosing_radius + &other.enclosing_radius
                    };
                    if !clear {
                        // The rim meets the arc's whole circle, perhaps past
                        // the arc's own ends.
                        let pieces = arc_pieces(face, edge, &other.center, circle, dec)?;
                        let between = rim_clearance(pieces, edge, trim, circle, dec)?;
                        if !between.is_empty() {
                            joints.insert(index, between);
                        }
                        continue;
                    }
                    if let (true, Some(radius), Some([dot, cosine])) =
                        (holds_rim, &other.interior_radius, &other.along)
                    {
                        let span = &edge.parameters[1] - &edge.parameters[0];
                        let forward =
                            (span.sign() == Sign::Positive) == (trim.sense == Sense::Same);
                        let facing = certain(dot);
                        let holding = HoldingArc {
                            center: other.center.each_ref().map(Ball::mid),
                            turn: if forward { facing } else { opposite(facing) },
                            span: span.abs(),
                        };
                        // The rim's side of this arc is read from the trim's
                        // declared ends. Each may sit up to twice `ends`
                        // from the arc's own end, which is no nearer to the
                        // centre than the inscribed radius.
                        let offset = ends.mul_pow2(1) / (radius + tolerance);
                        if !holding.placed(&trim.uv, &lean(face, arc, cosine), &offset) {
                            return Err(bad(
                                "trim",
                                "a leaning circular arc cannot place a complete rim at this tolerance",
                            ));
                        }
                        arcs.insert(index, holding);
                    }
                    continue;
                }
                if let Curve::BSpline(curve) = &edge.curve {
                    let pieces = spline_pieces(face, edge, curve, circle, dec)?;
                    let between = rim_clearance(pieces, edge, trim, circle, dec)?;
                    if !between.is_empty() {
                        joints.insert(index, between);
                    }
                    continue;
                }
                if !matches!(edge.curve, Curve::Line(_)) {
                    return Err(bad(
                        "trim",
                        "complete circular boundaries need finite-line, circular-arc, spline or complete-circle neighbours",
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
            if !arcs.is_empty() || !joints.is_empty() {
                let center = circle.center.each_ref().map(Ball::mid);
                enclosed.insert(
                    (i, j),
                    EnclosedRim {
                        center,
                        arcs,
                        joints,
                    },
                );
            }
        }
    }
    Ok(enclosed)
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
