//! Exact line/arc motions, fixed spline translations and checked regularised unions.

use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{
    Axis, ElementId, Origin, PathSegment, Point3, Role, StepId, SweepOrientation,
};
use catallax_shapes::{Pose, RPoint3, RVector3, Rotation};
use catallax_topology::{BodyId, BodyKind, Model};

use crate::Profile;

mod glue;
mod spline;

use glue::{Piece, caps, normal};

#[derive(Clone, Debug)]
pub(crate) struct Path(Arc<Definition>);

/// The exact curve of one path segment, for tools that read a path's curves
/// rather than sweep a profile along it.
pub(crate) enum PathCurve<'a> {
    /// A straight segment.
    Line,
    /// An arc about `centre`, counterclockwise about `axis`.
    Arc {
        centre: &'a RPoint3,
        axis: &'a RVector3,
    },
    /// A clamped rational spline segment as the recipe wrote it.
    Spline(&'a PathSegment),
}

impl Path {
    /// Each segment's id, start, end and curve, in path order.
    pub(crate) fn curves(&self) -> Vec<(&ElementId, &RPoint3, &RPoint3, PathCurve<'_>)> {
        let mut from = &self.0.start;
        self.0
            .segments
            .iter()
            .map(|segment| {
                let curve = match &segment.motion {
                    Motion::Line => PathCurve::Line,
                    Motion::Arc(turn) => PathCurve::Arc {
                        centre: &turn.centre,
                        axis: &turn.axis,
                    },
                    Motion::Spline(spline) => PathCurve::Spline(spline),
                };
                let item = (&segment.id, from, &segment.end, curve);
                from = &segment.end;
                item
            })
            .collect()
    }
}

#[derive(Debug)]
struct Definition {
    start: RPoint3,
    segments: Vec<Segment>,
    extent: Rational,
}

#[derive(Debug)]
struct Segment {
    id: ElementId,
    end: RPoint3,
    incoming: RVector3,
    outgoing: RVector3,
    motion: Motion,
    corner_axis: Option<RVector3>,
}

#[derive(Debug)]
enum Motion {
    Line,
    Arc(Box<Turn>),
    Spline(Box<PathSegment>),
}

#[derive(Debug)]
struct Turn {
    centre: RPoint3,
    axis: RVector3,
    angle: Angle,
}

#[derive(Debug)]
enum Angle {
    /// 90, 180 or 270 degrees about the axis.
    Cardinal(i64),
    /// Any other turn with a rational rotation: its cosine and `sin(t) a`,
    /// with `a` the unit axis, which is rational even when `a` alone is not.
    Rational {
        cos: Rational,
        sine_axis: Box<RVector3>,
    },
}

fn unsupported(detail: &str) -> Refusal {
    Refusal::new("features.unsupported-path", detail)
}
fn point(p: &Point3) -> RPoint3 {
    RPoint3::new(
        p.0[0].value().clone(),
        p.0[1].value().clone(),
        p.0[2].value().clone(),
    )
}
fn vector(v: &catallax_recipe::Vector3) -> RVector3 {
    RVector3::new(
        v.0[0].value().clone(),
        v.0[1].value().clone(),
        v.0[2].value().clone(),
    )
}
fn length_bound(v: &RVector3) -> Rational {
    v.x.abs() + v.y.abs() + v.z.abs()
}

impl Turn {
    fn cardinal(centre: RPoint3, axis: RVector3, angle: i64) -> Self {
        Self {
            centre,
            axis,
            angle: Angle::Cardinal(angle),
        }
    }

    fn unit_axis(&self) -> Option<RVector3> {
        let length = crate::extrude::sqrt(&self.axis.norm_squared())?;
        Some(self.axis.scaled(&(Rational::one() / length)))
    }

    fn rotation(&self) -> Result<Rotation, Refusal> {
        let (w, axis) = match &self.angle {
            Angle::Cardinal(180) => (Rational::zero(), self.axis.clone()),
            Angle::Cardinal(angle) => {
                let axis = self.unit_axis().ok_or_else(|| {
                    unsupported("quarter-turn transport needs a rational unit rotation axis")
                })?;
                let w = match angle {
                    90 => 1,
                    270 => -1,
                    _ => unreachable!("checked cardinal turn"),
                };
                (Rational::from_i64(w), axis)
            }
            // (1 + cos t, sin t a) is twice cos(t/2) times the unit quaternion.
            Angle::Rational { cos, sine_axis } => (&Rational::one() + cos, (**sine_axis).clone()),
        };
        Rotation::from_quaternion(w, axis.x, axis.y, axis.z)
    }

    /// The signed sine about the axis direction.
    fn sine(&self, sine_axis: &RVector3) -> Real {
        let square = sine_axis.norm_squared();
        let size =
            crate::extrude::sqrt(&square).map_or_else(|| Real::from(square).sqrt(), Real::from);
        if self.axis.dot(sine_axis).sign() == Sign::Negative {
            -size
        } else {
            size
        }
    }

    /// Whether the turn is less than a half turn, a half turn or more.
    fn compare_half(&self) -> std::cmp::Ordering {
        use std::cmp::Ordering;
        match &self.angle {
            Angle::Cardinal(90) => Ordering::Less,
            Angle::Cardinal(180) => Ordering::Equal,
            Angle::Cardinal(_) => Ordering::Greater,
            Angle::Rational { sine_axis, .. } => {
                if self.axis.dot(sine_axis).sign() == Sign::Positive {
                    Ordering::Less
                } else {
                    Ordering::Greater
                }
            }
        }
    }

    fn pose(&self) -> Result<Pose, Refusal> {
        let rotation = self.rotation()?;
        let centre = self.centre.minus(&RPoint3::origin());
        let rotated = rotation
            .apply(&centre.to_real())
            .as_rational()
            .ok_or_else(|| {
                unsupported("analytic sweep continuation needs a rational transported frame")
            })?;
        Ok(Pose::from_rational(
            rotation,
            RVector3::new(
                centre.x - rotated.x,
                centre.y - rotated.y,
                centre.z - rotated.z,
            ),
        ))
    }

    fn build(
        &self,
        model: &mut Model,
        profile: &Profile,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<BodyId, Refusal> {
        let normal = profile.pose.apply_vector(
            &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()).to_real(),
        );
        if crate::profile::sign(&normal.cross(&self.axis.to_real()).norm_squared(), dec)?
            == Sign::Zero
        {
            // Rotation about the profile normal stays in one plane.
            return Ok(catallax_topology::empty(model));
        }
        let axis = Axis {
            point: Point3([
                self.centre.x.clone().into(),
                self.centre.y.clone().into(),
                self.centre.z.clone().into(),
            ]),
            direction: catallax_recipe::Vector3([
                self.axis.x.clone().into(),
                self.axis.y.clone().into(),
                self.axis.z.clone().into(),
            ]),
        };
        match &self.angle {
            Angle::Cardinal(angle) => crate::revolve::revolve(
                model,
                profile,
                step,
                &axis,
                &Rational::from_i64(*angle),
                dec,
            ),
            Angle::Rational { cos, sine_axis } => {
                profile.require_circular("revolve.ellipse-profile")?;
                crate::revolve::revolve_by(
                    model,
                    profile,
                    step,
                    &axis,
                    crate::revolve::Turning::Exact {
                        cosine: Real::from(cos.clone()),
                        sine: self.sine(sine_axis),
                    },
                    dec,
                )
            }
        }
        .map_err(|e| match e.code {
            "revolve.axis-plane" | "revolve.axis-interior" => {
                unsupported("this rotating profile needs folded or non-meridional sweep carriers")
            }
            _ => e,
        })
    }
}

impl Path {
    pub(crate) fn new(start: &Point3, segments: &[PathSegment]) -> Result<Self, Refusal> {
        let start = point(start);
        let mut previous = start.clone();
        let mut checked: Vec<Segment> = Vec::with_capacity(segments.len());
        let mut extent = Rational::zero();
        let mut rotates = false;
        for segment in segments {
            let (end, incoming, outgoing, motion) = match segment {
                PathSegment::Line { to, .. } => {
                    let end = point(to);
                    let delta = end.minus(&previous);
                    if delta.is_zero() {
                        return Err(Refusal::new(
                            "path.zero-length",
                            "a line path segment must have distinct endpoints",
                        ));
                    }
                    extent = extent + length_bound(&delta);
                    (end, delta.clone(), delta, Motion::Line)
                }
                PathSegment::Arc {
                    centre, to, axis, ..
                } => {
                    let centre = point(centre);
                    let end = point(to);
                    let axis = vector(axis);
                    let a = previous.minus(&centre);
                    let b = end.minus(&centre);
                    if axis.is_zero()
                        || a.is_zero()
                        || a == b
                        || a.norm_squared() != b.norm_squared()
                        || !a.dot(&axis).is_zero()
                        || !b.dot(&axis).is_zero()
                    {
                        return Err(Refusal::new(
                            "path.arc",
                            "an arc needs distinct endpoints, a nonzero axis and equal nonzero perpendicular radii",
                        ));
                    }
                    let dot = a.dot(&b);
                    let cross = a.cross(&b);
                    let angle = if cross.is_zero() {
                        Angle::Cardinal(180)
                    } else if dot.is_zero() {
                        Angle::Cardinal(if axis.dot(&cross).sign() == Sign::Positive {
                            90
                        } else {
                            270
                        })
                    } else {
                        // Equal rational radii make cos t and sin t a rational.
                        let square = a.norm_squared();
                        Angle::Rational {
                            cos: dot / square.clone(),
                            sine_axis: Box::new(cross.scaled(&(Rational::one() / square))),
                        }
                    };
                    extent = extent + Rational::from_i64(2) * length_bound(&a);
                    rotates = true;
                    let incoming = axis.cross(&a);
                    let outgoing = axis.cross(&b);
                    (
                        end,
                        incoming,
                        outgoing,
                        Motion::Arc(Box::new(Turn {
                            centre,
                            axis,
                            angle,
                        })),
                    )
                }
                PathSegment::Helix { .. } => {
                    return Err(Refusal::new(
                        "sweep.requires-numerical-evaluation",
                        "a nonalgebraic helix requires the numerical sweep evaluator and a stated tolerance",
                    ));
                }
                PathSegment::Spline { control_points, .. } => {
                    let controls: Vec<_> = control_points.iter().map(point).collect();
                    let first = controls
                        .first()
                        .ok_or_else(|| unsupported("a spline needs controls"))?;
                    let end = controls.last().expect("nonempty controls").clone();
                    if controls.len() < 2 || first != &previous {
                        return Err(unsupported("a spline must begin at the preceding endpoint"));
                    }
                    extent = extent
                        + controls
                            .iter()
                            .map(|p| length_bound(&p.minus(first)))
                            .max()
                            .expect("nonempty controls");
                    let incoming = controls[1].minus(first);
                    let outgoing = end.minus(&controls[controls.len() - 2]);
                    (
                        end,
                        incoming,
                        outgoing,
                        Motion::Spline(Box::new(segment.clone())),
                    )
                }
            };
            let corner_axis = segment.corner_axis().map(vector);
            if let Some(axis) = &corner_axis {
                let reversing = checked.last().is_some_and(|s| {
                    s.outgoing.cross(&incoming).is_zero()
                        && s.outgoing.dot(&incoming).sign() == Sign::Negative
                });
                if !reversing || axis.is_zero() || !axis.dot(&incoming).is_zero() {
                    return Err(Refusal::new(
                        "path.corner-axis",
                        "corner_axis requires a reversing join and a nonzero perpendicular axis",
                    ));
                }
            }
            checked.push(Segment {
                id: segment.id().clone(),
                end: end.clone(),
                incoming,
                outgoing,
                motion,
                corner_axis,
            });
            previous = end;
        }
        // |gamma(s)-Q gamma(0)| <= path displacement + 2 |gamma(0)|.
        // Include this bound for turns at line joins as well as circular spans.
        if rotates || checked.len() > 1 {
            extent =
                extent + Rational::from_i64(2) * length_bound(&start.minus(&RPoint3::origin()));
        }
        Ok(Self(Arc::new(Definition {
            start,
            segments: checked,
            extent,
        })))
    }

    pub(crate) fn extent(&self) -> Rational {
        self.0.extent.clone()
    }

    pub(crate) fn build(
        &self,
        model: &mut Model,
        profile: &Profile,
        step: &StepId,
        orientation: SweepOrientation,
        dec: &mut Decider,
    ) -> Result<BodyId, Refusal> {
        if orientation == SweepOrientation::Screw {
            return Err(Refusal::new(
                "sweep.screw-path",
                "a screw sweep needs a path of one helix segment",
            ));
        }
        if self
            .0
            .segments
            .iter()
            .any(|s| matches!(s.motion, Motion::Spline(_)))
        {
            let [
                Segment {
                    id,
                    motion: Motion::Spline(path),
                    ..
                },
            ] = self.0.segments.as_slice()
            else {
                return Err(unsupported(
                    "spline sweeps currently need one complete spline segment",
                ));
            };
            if orientation != SweepOrientation::Fixed {
                return Err(unsupported("spline sweeps currently need a fixed frame"));
            }
            return spline::build(model, profile, path, step, id, dec);
        }
        if profile.is_empty() || self.0.segments.is_empty() {
            profile.require_circular("sweep.ellipse-profile")?;
            return Ok(catallax_topology::empty(model));
        }
        if let [
            Segment {
                id,
                incoming: delta,
                motion: Motion::Line,
                ..
            },
        ] = self.0.segments.as_slice()
        {
            // A straight sweep is an extrusion, which owns its profile checks.
            return line(model, profile, step, id, delta, dec);
        }
        let mut carried = profile.clone();
        let mut previous = self.0.start.clone();
        let mut tangent: Option<&RVector3> = None;
        let mut pieces = Vec::new();
        for (i, segment) in self.0.segments.iter().enumerate() {
            if orientation == SweepOrientation::RotationMinimising
                && let Some(incoming) = tangent
            {
                let cross = incoming.cross(&segment.incoming);
                let dot = incoming.dot(&segment.incoming);
                let turn = if cross.is_zero() {
                    if dot.sign() == Sign::Negative {
                        let axis = segment.corner_axis.as_ref().ok_or_else(|| Refusal::new(
                                "sweep.missing-corner-axis", "a reversing rotation-minimising path needs the outgoing corner_axis",
                            ))?;
                        Some(Turn::cardinal(previous.clone(), axis.clone(), 180))
                    } else {
                        None
                    }
                } else if dot.is_zero() {
                    Some(Turn::cardinal(previous.clone(), cross, 90))
                } else {
                    // The turn through the angle between the tangents is a
                    // rational rotation when the product of their lengths is
                    // rational: (|a||b| + a.b, a x b) is then its quaternion.
                    let length = crate::extrude::sqrt(
                        &(incoming.norm_squared() * segment.incoming.norm_squared()),
                    )
                    .ok_or_else(|| {
                        unsupported(
                            "stationary turns need agreeing or reversing tangents, or a rational rotation between them",
                        )
                    })?;
                    let scale = Rational::one() / length;
                    Some(Turn {
                        centre: previous.clone(),
                        angle: Angle::Rational {
                            cos: dot * scale.clone(),
                            sine_axis: Box::new(cross.scaled(&scale)),
                        },
                        axis: cross,
                    })
                };
                if let Some(turn) = turn {
                    profile.require_circular("sweep.ellipse-profile")?;
                    let body = turn.build(model, &carried, step, dec)?;
                    let caps = caps(model, body);
                    remap(model, body, step, &segment.id, false, false, &segment.id);
                    let mut piece = Piece::turn(model, body, caps, &carried, &turn);
                    carried.pose = carried.pose.then(&turn.pose()?);
                    piece.end_normal = normal(&carried);
                    pieces.push(piece);
                }
            }
            let start = carried.clone();
            let (body, piece_turn) = match &segment.motion {
                Motion::Spline(_) => unreachable!("spline paths use the fixed-frame builder"),
                Motion::Line => {
                    let delta = &segment.incoming;
                    let body = line(model, &carried, step, &segment.id, delta, dec)?;
                    carried.pose = carried
                        .pose
                        .then(&Pose::from_rational(Rotation::identity(), delta.clone()));
                    (body, None)
                }
                Motion::Arc(turn) => {
                    if orientation == SweepOrientation::Fixed {
                        return Err(unsupported(
                            "fixed-orientation circular motion needs its translated-profile envelope carriers",
                        ));
                    }
                    profile.require_circular("sweep.ellipse-profile")?;
                    let body = turn.build(model, &carried, step, dec)?;
                    carried.pose = carried.pose.then(&turn.pose()?);
                    (body, Some(turn))
                }
            };
            let caps = caps(model, body);
            let next = self.0.segments.get(i + 1).map_or(&segment.id, |s| &s.id);
            remap(
                model,
                body,
                step,
                &segment.id,
                i == 0,
                i + 1 == self.0.segments.len(),
                next,
            );
            let mut piece = match piece_turn {
                Some(turn) => Piece::turn(model, body, caps, &start, turn),
                None => Piece::line(model, body, caps, &start, &segment.incoming),
            };
            piece.end_normal = normal(&carried);
            pieces.push(piece);
            tangent = Some(&segment.outgoing);
            previous = segment.end.clone();
        }
        if glue::certified(&pieces) {
            let bodies: Vec<_> = pieces.iter().map(|p| p.body).collect();
            let joins: Vec<_> = pieces
                .windows(2)
                .map(|pair| [pair[0].caps[1].clone(), pair[1].caps[0].clone()])
                .collect();
            // A boundary the exact match cannot pair falls back to unions,
            // with the attempt's work returned to the allowance.
            if let Ok(glued) = catallax_numbers::refund_on_refusal(|| {
                catallax_boolean::glue(model, &bodies, &joins, dec)
            }) {
                return Ok(glued.value);
            }
        }
        let mut result = catallax_topology::empty(model);
        for piece in pieces {
            result = unite(model, result, piece.body, dec)?;
        }
        Ok(result)
    }
}

fn remap(
    model: &mut Model,
    body: BodyId,
    step: &StepId,
    path: &ElementId,
    start: bool,
    end: bool,
    next: &ElementId,
) {
    model.map_face_origins(body, |origin| Origin {
        step: step.clone(),
        role: match &origin.role {
            Role::Side { segment, .. } => Role::Side {
                segment: segment.clone(),
                path: Some(path.clone()),
            },
            Role::Start if !start => Role::Envelope { path: path.clone() },
            Role::End if !end => Role::Envelope { path: next.clone() },
            role => role.clone(),
        },
    });
}

fn unite(model: &mut Model, a: BodyId, b: BodyId, dec: &mut Decider) -> Result<BodyId, Refusal> {
    if model.body(a).kind == BodyKind::Empty {
        return Ok(b);
    }
    if model.body(b).kind == BodyKind::Empty {
        return Ok(a);
    }
    Ok(
        catallax_boolean::boolean(model, a, b, catallax_boolean::BoolOp::Unite, dec)
            .map_err(|e| e.refusal)?
            .body,
    )
}

fn line(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    id: &ElementId,
    delta: &RVector3,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    if delta.dot(&normal).is_zero() {
        return Ok(catallax_topology::empty(model));
    }
    crate::extrude::extrude_vector(
        model,
        profile,
        step,
        delta,
        [Some(Role::Start), Some(Role::End)],
        Some(id),
        dec,
    )
}
