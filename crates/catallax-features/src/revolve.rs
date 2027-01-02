//! Revolutions of planar line and circle boundaries about in-plane axes.

use catallax_numbers::{Angle, Decider, MarkLog, Rational, Real, Refusal, Sign, sin_cos_degrees};
use catallax_recipe::{Axis, Origin, Role, StepId, Turn};
use catallax_shapes::{
    Circle, Cone, Curve, Cylinder, Line, Plane, Point3, PointDef, RPoint3, RVector3, Sphere,
    SplineRevolution, SplineSupport, Surface, Torus, Vector3,
};
use catallax_topology::{Body, BodyId, BodyKind, Edge, Lump, Model, Sense, Shell, Vertex};

use crate::{
    Profile,
    extrude::{face, reverse, sqrt},
    profile::{Arc, sign},
};

fn bad(code: &'static str, detail: &str) -> Refusal {
    Refusal::new(code, detail)
}
fn vector(v: &catallax_recipe::Vector3) -> RVector3 {
    RVector3::new(
        v.0[0].value().clone(),
        v.0[1].value().clone(),
        v.0[2].value().clone(),
    )
}
fn qpoint(p: &[Rational; 2]) -> RPoint3 {
    RPoint3::new(p[0].clone(), p[1].clone(), Rational::zero())
}
fn unit_z() -> RVector3 {
    RVector3::new(Rational::zero(), Rational::zero(), Rational::one())
}
fn radius(radius_sq: &Rational) -> Real {
    // Keep rational dimensions rational, preserving the existing full/cardinal
    // representations and exchange bytes. Other roots remain exact definitions.
    sqrt(radius_sq)
        .map(Real::from)
        .unwrap_or_else(|| Real::from(radius_sq.clone()).sqrt())
}

struct Frame {
    origin: RPoint3,
    axis: RVector3,
    norm: Rational,
}
impl Frame {
    fn project(&self, p: &RPoint3) -> RPoint3 {
        self.origin.plus(
            &self
                .axis
                .scaled(&(p.minus(&self.origin).dot(&self.axis) / self.norm.clone())),
        )
    }
    fn signed(&self, p: &RPoint3) -> Rational {
        self.axis.cross(&p.minus(&self.origin)).z
    }
    fn rotate(&self, p: &RPoint3, cosine: &Real, sine: &Real) -> Point3 {
        let projection = self.project(p);
        let radial = p.minus(&projection);
        if let (Some(cosine), Some(sine)) = (cosine.rational_ref(), sine.rational_ref()) {
            let length = if sine.is_zero() {
                Some(Rational::one())
            } else {
                sqrt(&self.norm)
            };
            if let Some(length) = length {
                return projection
                    .plus(&radial.scaled(cosine))
                    .plus(&self.axis.cross(&radial).scaled(&(sine / &length)))
                    .to_real();
            }
        }
        let transverse = if sine.rational_ref().is_some_and(Rational::is_zero) {
            Vector3::zero()
        } else {
            self.axis
                .cross(&radial)
                .to_real()
                .scaled(&(sine / &radius(&self.norm)))
        };
        projection
            .to_real()
            .plus(&radial.to_real().scaled(cosine))
            .plus(&transverse)
    }
}

/// The full turn of a Bezier span: its meridian in the axis frame, with the
/// radial direction on the span's side of the axis.
fn bezier_carrier(
    controls: &[[Rational; 2]],
    frame: &Frame,
    dec: &mut Decider,
) -> Result<Surface, Refusal> {
    let length = sqrt(&frame.norm).ok_or_else(|| {
        bad(
            "features.bezier-profile",
            "a Bezier profile revolves about an axis of rational length",
        )
    })?;
    let signed: Vec<Rational> = controls.iter().map(|p| frame.signed(&qpoint(p))).collect();
    let side = if signed.iter().all(|s| s.sign() != Sign::Negative) {
        Rational::one()
    } else if signed.iter().all(|s| s.sign() != Sign::Positive) {
        -Rational::one()
    } else {
        return Err(bad(
            "revolve.axis-interior",
            "a Bezier span's controls lie on both sides of the revolution axis",
        ));
    };
    let unit = frame.axis.scaled(&(Rational::one() / length.clone()));
    let radial = RVector3::new(-unit.y.clone(), unit.x.clone(), Rational::zero()).scaled(&side);
    let meridian = controls
        .iter()
        .zip(&signed)
        .map(|(p, s)| {
            [
                &(s * &side) / &length,
                qpoint(p).minus(&frame.origin).dot(&unit),
            ]
        })
        .collect();
    let degree = controls.len() - 1;
    let knots = std::iter::repeat_n(Rational::zero(), degree + 1)
        .chain(std::iter::repeat_n(Rational::one(), degree + 1))
        .collect();
    let surface = SplineRevolution::new(
        degree,
        knots,
        meridian,
        frame.origin.clone(),
        unit,
        radial,
        dec,
    )?
    .with_atlas(dec)?;
    Ok(Surface::BSpline(SplineSupport::SplineRevolution(surface)))
}

fn carrier(segment: &Arc, frame: &Frame, dec: &mut Decider) -> Result<Option<Surface>, Refusal> {
    if let Some(controls) = &segment.bezier {
        return bezier_carrier(controls, frame, dec).map(Some);
    }
    let start = qpoint(&segment.start);
    let end = qpoint(&segment.end);
    let radial = start.minus(&frame.project(&start));
    if let Some((centre, radius_sq, _)) = &segment.circle {
        let centre = qpoint(centre);
        let projection = frame.project(&centre);
        let offset = centre.minus(&projection);
        let radius = radius(radius_sq);
        return Ok(Some(if offset.is_zero() {
            Surface::Sphere(Sphere {
                center: centre.into(),
                radius,
                axis: frame.axis.clone().into(),
                ref_dir: frame.axis.cross(&unit_z()).into(),
            })
        } else {
            let major_sq = offset.norm_squared();
            // Positive radii can be ordered by their rational squares, without
            // introducing an algebraic comparison or widening the ring domain.
            if major_sq <= *radius_sq {
                return Err(bad(
                    "features.unsupported-spindle-torus",
                    "revolving this arc needs a horn or spindle torus sheet, not the ring-torus representation",
                ));
            }
            Surface::Torus(Torus {
                center: projection.into(),
                axis: frame.axis.clone().into(),
                major: self::radius(&major_sq),
                minor: radius,
                ref_dir: offset.into(),
            })
        }));
    }
    let tangent = end.minus(&start);
    if radial.is_zero() && end.minus(&frame.project(&end)).is_zero() {
        return Ok(None);
    }
    let axial = tangent.dot(&frame.axis);
    if axial.is_zero() {
        let reference = if radial.is_zero() {
            end.minus(&frame.project(&end))
        } else {
            radial
        };
        return Ok(Some(Surface::Plane(Plane {
            origin: frame.project(&start).into(),
            normal: frame.axis.clone().into(),
            ref_dir: reference.into(),
        })));
    }
    if tangent.cross(&frame.axis).is_zero() {
        return Ok(Some(Surface::Cylinder(Cylinder {
            origin: frame.project(&start).into(),
            axis: frame.axis.clone().into(),
            radius_sq: radial.norm_squared().into(),
            ref_dir: radial.into(),
        })));
    }
    let initial = frame.signed(&start);
    let change = frame.axis.cross(&tangent).z;
    let apex = start.plus(&tangent.scaled(&(-initial / change.clone())));
    let direction = if start.minus(&apex).dot(&frame.axis).sign() == Sign::Positive
        || (start == apex && end.minus(&apex).dot(&frame.axis).sign() == Sign::Positive)
    {
        frame.axis.clone()
    } else {
        frame.axis.scaled(&Rational::from_i64(-1))
    };
    Ok(Some(Surface::Cone(Cone {
        apex: apex.into(),
        axis: direction.into(),
        slope: (change / axial).abs().into(),
        ref_dir: if radial.is_zero() {
            end.minus(&frame.project(&end)).into()
        } else {
            radial.into()
        },
    })))
}

fn full_turn_axis_contacts(
    boundary: &[Arc],
    frame: &Frame,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let on_axis = |s: &Arc| {
        s.circle.is_none()
            && frame.signed(&qpoint(&s.start)).is_zero()
            && frame.signed(&qpoint(&s.end)).is_zero()
    };
    for (i, segment) in boundary.iter().enumerate() {
        let previous = &boundary[(i + boundary.len() - 1) % boundary.len()];
        if !segment.full
            && frame.signed(&qpoint(&segment.start)).is_zero()
            && !on_axis(segment)
            && !on_axis(previous)
        {
            return Err(bad(
                "boolean.self-touching-shell",
                "an isolated profile vertex on the axis pinches the full-turn shell",
            ));
        }
        if let Some((centre, radius_sq, _)) = &segment.circle {
            let distance = frame.signed(&qpoint(centre));
            if &distance * &distance == radius_sq * &frame.norm {
                let touch = frame.project(&qpoint(centre));
                let point = [touch.x, touch.y];
                if (segment.full || (point != segment.start && point != segment.end))
                    && segment.contains(&point.each_ref().map(|r| Real::from(r.clone())), dec)?
                {
                    return Err(bad(
                        "boolean.self-touching-shell",
                        "an interior arc tangency to the axis pinches the full-turn shell",
                    ));
                }
            }
        }
    }
    Ok(())
}

fn material_side(boundary: &[Arc], frame: &Frame, dec: &mut Decider) -> Result<Sign, Refusal> {
    let mut positive = false;
    let mut negative = false;
    for segment in boundary {
        let mut values = vec![
            Real::from(frame.signed(&qpoint(&segment.start))),
            Real::from(frame.signed(&qpoint(&segment.end))),
        ];
        // A Bezier span lies in the hull of its controls.
        for p in segment.bezier.iter().flatten() {
            values.push(Real::from(frame.signed(&qpoint(p))));
        }
        if let Some((centre, radius_sq, _)) = &segment.circle {
            let radius = (Real::from(radius_sq.clone()) / Real::from(frame.norm.clone())).sqrt();
            for flip in [-1, 1] {
                let scale = &Real::from_i64(flip) * &radius;
                let point = [
                    Real::from(centre[0].clone()) - &Real::from(frame.axis.y.clone()) * &scale,
                    Real::from(centre[1].clone()) + &Real::from(frame.axis.x.clone()) * &scale,
                ];
                if segment.contains(&point, dec)? {
                    let x = &point[0] - &Real::from(frame.origin.x.clone());
                    let y = &point[1] - &Real::from(frame.origin.y.clone());
                    values.push(
                        &Real::from(frame.axis.x.clone()) * &y
                            - &Real::from(frame.axis.y.clone()) * &x,
                    );
                }
            }
        }
        for value in values {
            match sign(&value, dec)? {
                Sign::Positive => positive = true,
                Sign::Negative => negative = true,
                Sign::Zero => {}
            }
        }
    }
    match (positive, negative) {
        (true, true) => Err(bad(
            "revolve.axis-interior",
            "revolution axis meets the interior of the profile",
        )),
        (true, false) => Ok(Sign::Positive),
        (false, true) => Ok(Sign::Negative),
        _ => Err(bad(
            "revolve.axis-interior",
            "profile has no area away from the revolution axis",
        )),
    }
}

/// Turns a profile about an in-plane model-space axis, preserving segment origins.
pub fn revolve(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    axis: &Axis,
    angle: &Rational,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    revolve_angle(model, profile, step, axis, &Angle::exact(angle), dec)
}

/// [`revolve`] by an angle of the recipe's plan.
pub(crate) fn revolve_angle(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    axis: &Axis,
    turn: &Angle,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let angle = turn.asked_degrees();
    // A Bezier profile turns through a whole turn, where the circle has a
    // rational form.
    if !(profile.has_bezier()
        && profile.ellipse_frame.is_none()
        && *angle == Rational::from_i64(360))
    {
        profile.require_circular("revolve.ellipse-profile")?;
    }
    if angle.sign() != Sign::Positive || *angle > Rational::from_i64(360) {
        return Err(bad(
            "revolve.angle",
            "revolution angle must be in (0, 360] degrees",
        ));
    }
    let turning = if turn.is_exact() {
        Turning::Degrees(angle)
    } else {
        let [sine, cosine] = turn.sin_cos(dec)?;
        Turning::Exact { cosine, sine }
    };
    revolve_by(model, profile, step, axis, turning, dec)
}

/// How far a revolution turns.
pub(crate) enum Turning<'a> {
    /// Degrees in `(0, 360]`.
    Degrees(&'a Rational),
    /// A partial turn by its exact cosine and sine, the sine signed about the
    /// axis direction. The pair is not a whole turn.
    Exact { cosine: Real, sine: Real },
}

/// Revolves a line, arc and circle profile; the caller has checked the
/// profile kind and the angle.
pub(crate) fn revolve_by(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    axis: &Axis,
    turning: Turning<'_>,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let world_axis = vector(&axis.direction);
    if world_axis.is_zero() {
        return Err(bad(
            "revolve.zero-axis",
            "revolution axis direction is zero",
        ));
    }
    let inverse = profile.pose.inverse();
    let origin = crate::profile::rational_point(
        &inverse,
        &RPoint3::new(
            axis.point.0[0].value().clone(),
            axis.point.0[1].value().clone(),
            axis.point.0[2].value().clone(),
        ),
    );
    let direction = crate::profile::rational_vector(&inverse, &world_axis);
    if !origin.z.is_zero() || !direction.z.is_zero() {
        return Err(bad(
            "revolve.axis-plane",
            "revolution axis must lie in the sketch plane",
        ));
    }
    let frame = Frame {
        origin,
        norm: direction.norm_squared(),
        axis: direction,
    };
    if profile.is_empty() {
        return Ok(catallax_topology::empty(model));
    }
    let full = matches!(turning, Turning::Degrees(angle) if *angle == Rational::from_i64(360));
    if !full && profile.has_bezier() {
        return Err(bad(
            "features.bezier-profile",
            "a Bezier profile revolves only through a whole turn",
        ));
    }
    let outer_sides: Vec<_> = profile
        .loops
        .iter()
        .filter(|b| b.depth % 2 == 0)
        .map(|b| {
            let side = material_side(&b.segments, &frame, dec)?;
            if full {
                full_turn_axis_contacts(&b.segments, &frame, dec)?;
            }
            Ok(side)
        })
        .collect::<Result<_, Refusal>>()?;
    let (cosine, sine) = match &turning {
        Turning::Exact { cosine, sine } => (cosine.clone(), sine.clone()),
        Turning::Degrees(angle) if **angle == Rational::from_i64(90) => (Real::zero(), Real::one()),
        Turning::Degrees(angle) if **angle == Rational::from_i64(180) => {
            (-Real::one(), Real::zero())
        }
        Turning::Degrees(angle) if **angle == Rational::from_i64(270) => {
            (Real::zero(), -Real::one())
        }
        Turning::Degrees(_) if full => (Real::one(), Real::zero()),
        Turning::Degrees(angle) => {
            let [sine, cosine] = sin_cos_degrees(angle, dec)?;
            (cosine, sine)
        }
    };
    let half_turn = matches!(turning, Turning::Degrees(angle) if *angle == Rational::from_i64(180));
    let normal = profile.pose.apply_vector(&unit_z().to_real());
    let mut bodies = Vec::new();
    for ((outer, boundary), side) in profile
        .loops
        .iter()
        .enumerate()
        .filter(|(_, b)| b.depth % 2 == 0)
        .zip(outer_sides)
    {
        let forward = if side == Sign::Positive {
            Sense::Same
        } else {
            Sense::Reversed
        };
        let indices: Vec<_> = std::iter::once(outer)
            .chain(profile.loops.iter().enumerate().filter_map(|(i, b)| {
                (b.parent == Some(outer) && b.depth == boundary.depth + 1).then_some(i)
            }))
            .collect();
        let mut faces = Vec::new();
        let mut shells = Vec::new();
        let mut start_paths = Vec::new();
        let mut end_paths = Vec::new();
        let mut merge_caps = false;
        for index in indices {
            let segments = &profile.loops[index].segments;
            let mut vertices = Vec::new();
            let mut orbit = Vec::new();
            for s in segments {
                catallax_numbers::tick();
                let p = qpoint(&s.start);
                let on_axis = frame.signed(&p).is_zero();
                let first = if s.full || full {
                    None
                } else {
                    let point = model
                        .geom_mut()
                        .add_point(PointDef::Explicit(profile.pose.apply_point(&p.to_real())));
                    Some(model.add_vertex(Vertex {
                        point,
                        tolerance: None,
                    }))
                };
                let second = if s.full || on_axis || full {
                    first
                } else {
                    let point = model.geom_mut().add_point(PointDef::Explicit(
                        profile.pose.apply_point(&frame.rotate(&p, &cosine, &sine)),
                    ));
                    Some(model.add_vertex(Vertex {
                        point,
                        tolerance: None,
                    }))
                };
                vertices.push([first, second]);
                orbit.push(if on_axis || s.full {
                    None
                } else {
                    let centre = frame.project(&p);
                    let radial = p.minus(&centre);
                    let curve = model.geom_mut().add_curve(Curve::Circle(Circle {
                        center: profile.pose.apply_point(&centre.to_real()),
                        normal: world_axis.clone().into(),
                        radius_sq: radial.norm_squared().into(),
                        ref_dir: profile.pose.apply_vector(&radial.to_real()),
                    }));
                    Some(model.add_edge(Edge {
                        curve,
                        sense: Sense::Same,
                        start: first,
                        end: second,
                        tolerance: None,
                    }))
                });
            }
            let mut start_path = Vec::new();
            let mut end_path = Vec::new();
            for (i, s) in segments.iter().enumerate() {
                let next = (i + 1) % segments.len();
                let surface = carrier(s, &frame, dec)?;
                merge_caps |= half_turn && surface.is_none();
                let mut profile_edges = Vec::new();
                if !full {
                    for (layer, start_vertex) in vertices[i].iter().copied().enumerate() {
                        catallax_numbers::tick();
                        if layer == 1 && surface.is_none() {
                            profile_edges.push(profile_edges[0]);
                            continue;
                        }
                        let curve = if let Some((c, radius_sq, _)) = &s.circle {
                            let centre = qpoint(c);
                            let centre = if layer == 0 {
                                centre.to_real()
                            } else {
                                frame.rotate(&centre, &cosine, &sine)
                            };
                            let start = if layer == 0 {
                                qpoint(&s.start).to_real()
                            } else {
                                frame.rotate(&qpoint(&s.start), &cosine, &sine)
                            };
                            let rotated_normal = if layer == 0 {
                                unit_z().to_real()
                            } else {
                                frame
                                    .rotate(&frame.origin.plus(&unit_z()), &cosine, &sine)
                                    .minus(&frame.origin.to_real())
                            };
                            Curve::Circle(Circle {
                                center: profile.pose.apply_point(&centre),
                                normal: profile.pose.apply_vector(&rotated_normal),
                                radius_sq: radius_sq.clone().into(),
                                ref_dir: profile.pose.apply_vector(&start.minus(&centre)),
                            })
                        } else {
                            let start = if layer == 0 {
                                qpoint(&s.start).to_real()
                            } else {
                                frame.rotate(&qpoint(&s.start), &cosine, &sine)
                            };
                            let end = if layer == 0 {
                                qpoint(&s.end).to_real()
                            } else {
                                frame.rotate(&qpoint(&s.end), &cosine, &sine)
                            };
                            Curve::Line(Line {
                                origin: profile.pose.apply_point(&start),
                                dir: profile.pose.apply_vector(&end.minus(&start)),
                            })
                        };
                        let curve = model.geom_mut().add_curve(curve);
                        let edge_sense = if matches!(s.circle, Some((_, _, Turn::Cw))) {
                            Sense::Reversed
                        } else {
                            Sense::Same
                        };
                        profile_edges.push(model.add_edge(Edge {
                            curve,
                            sense: edge_sense,
                            start: start_vertex,
                            end: vertices[next][layer],
                            tolerance: None,
                        }));
                    }
                    start_path.push((profile_edges[0], reverse(forward)));
                    end_path.push((profile_edges[1], forward));
                }
                let Some(local_surface) = surface else {
                    continue;
                };
                let surface = local_surface.transformed(&profile.pose);
                let mid = s.midpoint();
                let point = profile.pose.apply_real_point(&Point3::new(
                    mid[0].clone(),
                    mid[1].clone(),
                    Real::zero(),
                ));
                let outward = if let Some(controls) = &s.bezier {
                    // The tangent halfway along, turned outwards like a line's.
                    let mut row: Vec<RVector3> = controls
                        .windows(2)
                        .map(|w| qpoint(&w[1]).minus(&qpoint(&w[0])))
                        .collect();
                    let half = Rational::from_ratio(1, 2).expect("nonzero");
                    while row.len() > 1 {
                        catallax_numbers::tick();
                        row = row
                            .windows(2)
                            .map(|w| w[0].scaled(&half).plus(&w[1].scaled(&half)))
                            .collect();
                    }
                    profile
                        .pose
                        .apply_vector(&row[0].cross(&unit_z()).to_real())
                } else if let Some((c, _, turn)) = &s.circle {
                    let radial = Point3::new(mid[0].clone(), mid[1].clone(), Real::zero())
                        .minus(&qpoint(c).to_real());
                    profile.pose.rotation.apply_real(
                        &radial.scaled(&Real::from_i64(if *turn == Turn::Ccw { 1 } else { -1 })),
                    )
                } else {
                    profile.pose.apply_vector(
                        &qpoint(&s.end)
                            .minus(&qpoint(&s.start))
                            .cross(&unit_z())
                            .to_real(),
                    )
                };
                let sense = match sign(&surface.normal_at(&point, dec)?.dot(&outward), dec)? {
                    Sign::Positive => Sense::Same,
                    Sign::Negative => Sense::Reversed,
                    Sign::Zero => {
                        return Err(bad(
                            "features.singular-face",
                            "revolved boundary has a singular normal",
                        ));
                    }
                };
                let mut paths = Vec::new();
                if full {
                    if let Some(edge) = orbit[next] {
                        paths.push(vec![(edge, forward)]);
                    }
                    if let Some(edge) = orbit[i] {
                        paths.push(vec![(edge, reverse(forward))]);
                    }
                } else if s.full {
                    paths.push(vec![(profile_edges[0], forward)]);
                    paths.push(vec![(profile_edges[1], reverse(forward))]);
                } else {
                    let mut path = vec![(profile_edges[0], Sense::Same)];
                    if let Some(edge) = orbit[next] {
                        path.push((edge, Sense::Same));
                    }
                    path.push((profile_edges[1], Sense::Reversed));
                    if let Some(edge) = orbit[i] {
                        path.push((edge, Sense::Reversed));
                    }
                    if forward == Sense::Reversed {
                        path.reverse();
                        for (_, s) in &mut path {
                            catallax_numbers::tick();
                            *s = reverse(*s);
                        }
                    }
                    paths.push(path);
                }
                let origins = s
                    .ids
                    .iter()
                    .map(|segment| Origin {
                        step: step.clone(),
                        role: Role::Side {
                            segment: segment.clone(),
                            path: None,
                        },
                    })
                    .collect();
                let apex = if full {
                    if let Surface::Cone(cone) = &local_surface
                        && {
                            let [x, y, z] = cone.apex.rational_components()
                                .expect("the local meridian is constructed from rational profile coordinates");
                            z.is_zero()
                                && [&s.start, &s.end]
                                    .into_iter()
                                    .any(|p| x == &p[0] && y == &p[1])
                        }
                    {
                        let point = model
                            .geom_mut()
                            .add_point(PointDef::Explicit(profile.pose.apply_point(&cone.apex)));
                        Some(model.add_vertex(Vertex {
                            point,
                            tolerance: None,
                        }))
                    } else if let Surface::BSpline(SplineSupport::SplineRevolution(span)) =
                        &local_surface
                        && let Some(end) = span
                            .poles()
                            .iter()
                            .zip([&s.start, &s.end])
                            .find_map(|(pole, end)| pole.then_some(end))
                    {
                        // A span that ends on the axis has its pole there.
                        let point = model.geom_mut().add_point(PointDef::Explicit(
                            profile.pose.apply_point(&qpoint(end).to_real()),
                        ));
                        Some(model.add_vertex(Vertex {
                            point,
                            tolerance: None,
                        }))
                    } else {
                        None
                    }
                } else {
                    None
                };
                let stored = face(model, surface, sense, paths, apex, origins);
                faces.push(stored);
            }
            if forward == Sense::Same {
                start_path.reverse();
            } else {
                end_path.reverse();
            }
            start_paths.push(start_path);
            end_paths.push(end_path);
            if full {
                shells.push(model.add_shell(Shell {
                    faces: std::mem::take(&mut faces),
                }));
            }
        }
        if !full {
            let origin = profile.pose.apply_point(&RPoint3::origin().to_real());
            let reference = profile.pose.apply_vector(&frame.axis.to_real());
            faces.push(face(
                model,
                Surface::Plane(Plane {
                    origin,
                    normal: normal.clone(),
                    ref_dir: reference.clone(),
                }),
                reverse(forward),
                start_paths,
                None,
                vec![Origin {
                    step: step.clone(),
                    role: Role::Start,
                }],
            ));
            let origin =
                profile
                    .pose
                    .apply_point(&frame.rotate(&RPoint3::origin(), &cosine, &sine));
            let end_normal = frame
                .rotate(&frame.origin.plus(&unit_z()), &cosine, &sine)
                .minus(&frame.origin.to_real());
            faces.push(face(
                model,
                Surface::Plane(Plane {
                    origin,
                    normal: profile.pose.apply_vector(&end_normal),
                    ref_dir: reference,
                }),
                forward,
                end_paths,
                None,
                vec![Origin {
                    step: step.clone(),
                    role: Role::End,
                }],
            ));
        }
        if !full {
            shells.push(model.add_shell(Shell { faces }));
        }
        let lump = model.add_lump(Lump { shells });
        let body = model.add_body(Body {
            kind: BodyKind::Solid,
            lumps: vec![lump],
            wires: Vec::new(),
            marks: MarkLog::new(),
        });
        let body = if merge_caps {
            catallax_boolean::make_maximal(model, body, dec)?.value
        } else {
            body
        };
        bodies.push(body);
    }
    let mut bodies = bodies.into_iter();
    let Some(mut result) = bodies.next() else {
        return Ok(catallax_topology::empty(model));
    };
    for body in bodies {
        result =
            catallax_boolean::boolean(model, result, body, catallax_boolean::BoolOp::Unite, dec)
                .map_err(|e| e.refusal)?
                .body;
    }
    Ok(result)
}
