//! One closed side of an analytic surface, and whether a point, a segment, a
//! circle or a whole carrier keeps to it. Every answer is exact at equality.

use super::{CODE, zero};
use crate::geometry::sign;
use crate::trim_bounds::Box3;
use catallax_intersect::CurveForm;
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::{Cone, Cylinder, Plane, Point3, Sphere, SplineSupport, Surface, Vector3};

/// The side of `surface` its normal points to, or the other one. `give` is how
/// far a point may lie beyond it: zero for exact entities, and below zero how far
/// it must stay off. A `strict` side is without the surface itself.
pub(super) struct Side<'s> {
    pub(super) surface: &'s Surface,
    pub(super) positive: bool,
    pub(super) give: &'s Rational,
    pub(super) strict: bool,
}

/// How a circle lies to a side.
#[derive(Default)]
pub(super) enum Round {
    Kept,
    /// It leaves the side round this point, its farthest one beyond.
    Leaves(Box<Point3>),
    #[default]
    Unknown,
}

fn unit(v: &Vector3) -> Vector3 {
    v.scaled(&(Real::one() / v.norm_squared().sqrt()))
}

/// A torus or the outer sheet of one: centre, axis, core radius, tube radius
/// and a direction across the axis.
fn ring(surface: &Surface) -> Option<(&Point3, &Vector3, &Real, &Real, &Vector3)> {
    match surface {
        Surface::Torus(t) => Some((&t.center, &t.axis, &t.major, &t.minor, &t.ref_dir)),
        Surface::TorusSheet(t) => Some((&t.center, &t.axis, &t.major, &t.minor, &t.ref_dir)),
        _ => None,
    }
}

/// The part of `v` across `axis`.
fn across(v: &Vector3, axis: &Vector3) -> Vector3 {
    v.minus(&axis.scaled(&(&v.dot(axis) / &axis.norm_squared())))
}

/// Whether `point` lies on the line through `origin` along `axis`.
fn on_axis(
    point: &Point3,
    origin: &Point3,
    axis: &Vector3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    zero(&point.minus(origin).cross(axis).norm_squared(), dec)
}

fn parallel(a: &Vector3, b: &Vector3, dec: &mut Decider) -> Result<bool, Refusal> {
    zero(&a.cross(b).norm_squared(), dec)
}

/// Whether every straight line of the surface that fills it ends on the
/// boundary of a bounded face: heights and distances then have no other
/// largest value.
fn ruled(surface: &Surface) -> bool {
    matches!(
        surface,
        Surface::Plane(_)
            | Surface::Cylinder(_)
            | Surface::Cone(_)
            | Surface::EllipticCylinder(_)
            | Surface::BSpline(SplineSupport::BezierExtrusion(_) | SplineSupport::ObliqueDraft(_))
    )
}

/// Whether a carrier crosses the plane at every point where it reaches it.
pub(super) fn crosses(plane: &Plane, other: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
    Ok(match other {
        Surface::Plane(o) => !parallel(&plane.normal, &o.normal, dec)?,
        // Its lines would have to lie in the plane where they only touch it.
        Surface::Cylinder(o) => !zero(&plane.normal.dot(&o.axis), dec)?,
        Surface::EllipticCylinder(o) => !zero(&plane.normal.dot(&o.axis), dec)?,
        Surface::BSpline(SplineSupport::BezierExtrusion(o)) => {
            !zero(&plane.normal.dot(o.direction()), dec)?
        }
        // Every line of the cone climbs at the same rate along its axis.
        Surface::Cone(o) => parallel(&plane.normal, &o.axis, dec)?,
        _ => false,
    })
}

/// The two points of an ellipse, or a circle, whose heights over a plane are
/// the least and the largest. None where it lies level.
pub(super) fn farthest(
    plane: &Plane,
    center: &Point3,
    normal: &Vector3,
    major: &Vector3,
    [major_sq, minor_sq]: [&Real; 2],
    dec: &mut Decider,
) -> Result<Vec<Point3>, Refusal> {
    let [major, minor] = [unit(major), unit(&normal.cross(major))];
    let climb = [plane.normal.dot(&major), plane.normal.dot(&minor)];
    let square = &(major_sq * &climb[0].square()) + &(minor_sq * &climb[1].square());
    if zero(&square, dec)? {
        return Ok(Vec::new());
    }
    let share = Real::one() / square.sqrt();
    let step = major
        .scaled(&(&(major_sq * &climb[0]) * &share))
        .plus(&minor.scaled(&(&(minor_sq * &climb[1]) * &share)));
    Ok(vec![
        center.plus(&step),
        center.plus(&step.scaled(&Real::from_i64(-1))),
    ])
}

/// The plane a spline surface with flat controls is, facing as the surface does.
pub(super) fn flat(surface: &Surface, dec: &mut Decider) -> Result<Option<Plane>, Refusal> {
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface else {
        return Ok(None);
    };
    let carrier = patch.carrier();
    let (controls, [_, across]) = (carrier.controls(), carrier.control_count());
    let origin = &controls[0];
    // The two directions in which the surface leaves its first corner.
    let along = controls[across].minus(origin);
    let normal = along.cross(&controls[1].minus(origin));
    if zero(&normal.norm_squared(), dec)? {
        return Ok(None);
    }
    for control in controls {
        if !zero(&normal.dot(&control.minus(origin)), dec)? {
            return Ok(None);
        }
    }
    Ok(Some(Plane {
        origin: origin.clone(),
        normal,
        ref_dir: along,
    }))
}

/// The distance of a point from a whole line or circle.
pub(super) fn curve_distance(form: &CurveForm, p: &Point3) -> Option<Real> {
    match form {
        CurveForm::Line { origin, dir } => {
            Some(across(&p.minus(origin), dir).norm_squared().sqrt())
        }
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        } => {
            let w = p.minus(center);
            let out = across(&w, normal).norm_squared();
            let height = &w.norm_squared() - &out;
            Some((&(&out.sqrt() - &radius_sq.sqrt()).square() + &height).sqrt())
        }
        _ => None,
    }
}

/// Whether a point is on a segment.
pub(super) fn on_segment(
    p: &Point3,
    from: &Point3,
    to: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let (w, long) = (p.minus(from), to.minus(from));
    if !zero(&w.cross(&long).norm_squared(), dec)? {
        return Ok(false);
    }
    let along = w.dot(&long);
    Ok(sign(&along, dec, CODE)? != Sign::Negative
        && sign(&(&along - &long.norm_squared()), dec, CODE)? != Sign::Positive)
}

impl Side<'_> {
    /// Whether a value that is positive beyond doubt on this side allows it.
    fn clear(&self, value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(match sign(value, dec, CODE)? {
            Sign::Positive => true,
            Sign::Zero => !self.strict,
            Sign::Negative => false,
        })
    }

    /// Whether points have to stay off the surface by some length.
    pub(super) fn demands(&self) -> bool {
        *self.give < Rational::zero()
    }

    /// Whether every comparison with the surface can take such a length.
    pub(super) fn measures(&self) -> bool {
        matches!(self.surface, Surface::Plane(_) | Surface::Cylinder(_))
    }

    /// The same as [`Self::clear`] for a length.
    fn clear_length(&self, value: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
        if self.demands() {
            return self.clear(&(value + &Real::from(self.give.clone())), dec);
        }
        self.clear(value, dec)
    }

    /// Whether `value`, positive on the surface's outward side, is on this
    /// one. `scale` turns the length `give` into the value's own measure.
    fn holds(
        &self,
        value: &Real,
        scale: impl FnOnce() -> Real,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let value = if self.positive {
            value.clone()
        } else {
            -value.clone()
        };
        if self.give.is_zero() {
            return self.clear(&value, dec);
        }
        self.clear(
            &(&value + &(&Real::from(self.give.clone()) * &scale())),
            dec,
        )
    }

    pub(super) fn point(&self, p: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        match self.surface {
            Surface::Plane(s) => self.holds(
                &s.normal.dot(&p.minus(&s.origin)),
                || length(&s.normal),
                dec,
            ),
            Surface::Cone(s) => self.cone_point(s, p, dec),
            Surface::Cylinder(_) | Surface::Sphere(_) => {
                let value = self.square(p).expect("a quadric with a radius");
                self.holds(&value, || self.square_scale(), dec)
            }
            _ => {
                let Some((center, axis, major, minor, _)) = ring(self.surface) else {
                    return Ok(false);
                };
                let w = p.minus(center);
                let rho = across(&w, axis).norm_squared().sqrt();
                let two = Real::from_i64(2);
                let value = &(&w.norm_squared() + &(&major.square() - &minor.square()))
                    - &(&(&two * major) * &rho);
                self.holds(&value, || &two * minor, dec)
            }
        }
    }

    /// The cone's inside is the part of its nappe round the axis; everything
    /// behind the apex is outside.
    fn cone_point(&self, s: &Cone, p: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        let ahead = sign(&p.minus(&s.apex).dot(&s.axis), dec, CODE)?;
        if ahead == Sign::Negative {
            return Ok(self.positive);
        }
        let value = cone_square(s, p);
        self.clear(&if self.positive { value } else { -value }, dec)
    }

    /// Squared distance from the axis or centre less the squared radius.
    fn square(&self, p: &Point3) -> Option<Real> {
        match self.surface {
            Surface::Cylinder(s) => {
                Some(&across(&p.minus(&s.origin), &s.axis).norm_squared() - &s.radius_sq)
            }
            Surface::Sphere(s) => Some(&p.minus(&s.center).norm_squared() - &s.radius.square()),
            _ => None,
        }
    }

    /// The least rate at which [`Self::square`] grows with distance outside.
    fn square_scale(&self) -> Real {
        let radius = match self.surface {
            Surface::Cylinder(s) => s.radius_sq.sqrt(),
            Surface::Sphere(s) => s.radius.clone(),
            _ => Real::zero(),
        };
        &Real::from_i64(2) * &radius
    }

    /// Whether the segment keeps to this side. The equation is a quadratic
    /// along it, so its ends and its one turning point decide.
    pub(super) fn segment(
        &self,
        from: &Point3,
        to: &Point3,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        for end in [from, to] {
            if !self.point(end, dec)? {
                return Ok(false);
            }
        }
        let value = |p: &Point3| match self.surface {
            Surface::Cone(s) => Some(cone_square(s, p)),
            _ => self.square(p),
        };
        match self.surface {
            Surface::Plane(_) => return Ok(true),
            // The inside of each is convex.
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_) if !self.positive => {
                return Ok(true);
            }
            Surface::Cylinder(_) | Surface::Sphere(_) => {}
            Surface::Cone(s) => {
                let mut behind = true;
                for end in [from, to] {
                    let ahead = sign(&end.minus(&s.apex).dot(&s.axis), dec, CODE)?;
                    behind = behind && ahead != Sign::Positive;
                }
                if behind {
                    return Ok(true);
                }
            }
            _ => return Ok(false),
        }
        let half = Real::from(Rational::from_ratio(1, 2).expect("fixed ratio"));
        let middle = from.plus(&to.minus(from).scaled(&half));
        let (Some(c), Some(m), Some(e)) = (value(from), value(&middle), value(to)) else {
            return Ok(false);
        };
        let two = Real::from_i64(2);
        // a t^2 + b t + c through the values at 0, 1/2 and 1.
        let a = &two * &(&(&c + &e) - &(&two * &m));
        let b = &(&e - &c) - &a;
        if sign(&a, dec, CODE)? != Sign::Positive
            || sign(&b, dec, CODE)? != Sign::Negative
            || sign(&(&(&two * &a) + &b), dec, CODE)? != Sign::Positive
        {
            return Ok(true);
        }
        let c = if self.demands() {
            &c + &(&Real::from(self.give.clone()) * &self.square_scale())
        } else {
            c
        };
        let least = &(&(&Real::from_i64(4) * &a) * &c) - &b.square();
        self.clear(&least, dec)
    }

    /// How the circle lies to this side; `on` is some point of it.
    pub(super) fn circle(
        &self,
        center: &Point3,
        normal: &Vector3,
        radius_sq: &Real,
        on: &Point3,
        dec: &mut Decider,
    ) -> Result<Round, Refusal> {
        let level = match self.surface {
            Surface::Plane(s) => parallel(&s.normal, normal, dec)?,
            Surface::Sphere(s) => on_axis(&s.center, center, normal, dec)?,
            Surface::Cylinder(s) => {
                parallel(&s.axis, normal, dec)? && on_axis(center, &s.origin, &s.axis, dec)?
            }
            Surface::Cone(s) => {
                parallel(&s.axis, normal, dec)? && on_axis(center, &s.apex, &s.axis, dec)?
            }
            _ => match ring(self.surface) {
                Some((c, axis, ..)) => {
                    parallel(axis, normal, dec)? && on_axis(center, c, axis, dec)?
                }
                None => return Ok(Round::Unknown),
            },
        };
        if level {
            return Ok(if self.point(on, dec)? {
                Round::Kept
            } else {
                Round::Unknown
            });
        }
        // On these the equation is a constant and one harmonic of the angle.
        let two = Real::from_i64(2);
        let (mean, slope) = match self.surface {
            Surface::Plane(s) => (s.normal.dot(&center.minus(&s.origin)), s.normal.clone()),
            Surface::Sphere(s) => (
                &self.square(center).expect("a sphere") + radius_sq,
                center.minus(&s.center).scaled(&two),
            ),
            Surface::Cylinder(s) if parallel(&s.axis, normal, dec)? => (
                &self.square(center).expect("a cylinder") + radius_sq,
                across(&center.minus(&s.origin), &s.axis).scaled(&two),
            ),
            _ => return Ok(Round::Unknown),
        };
        let slope = across(&slope, normal);
        let reach = (radius_sq * &slope.norm_squared()).sqrt();
        let worst = if self.positive {
            &mean - &reach
        } else {
            &mean + &reach
        };
        let scale = || match self.surface {
            Surface::Plane(s) => length(&s.normal),
            _ => self.square_scale(),
        };
        if self.holds(&worst, scale, dec)? {
            return Ok(Round::Kept);
        }
        let step = unit(&slope).scaled(&radius_sq.sqrt());
        Ok(Round::Leaves(Box::new(if self.positive {
            center.plus(&step.scaled(&Real::from_i64(-1)))
        } else {
            center.plus(&step)
        })))
    }

    /// Whether the surface's equation keeps this side's strict sign on a box.
    pub(super) fn strictly(&self, bounds: &Box3, dec: &mut Decider) -> Result<bool, Refusal> {
        // The equation of a cone holds on both nappes, so a negative value
        // may lie behind the apex.
        if !self.positive && matches!(self.surface, Surface::Cone(_)) {
            return Ok(false);
        }
        Ok(
            crate::bounds::support_box(self.surface, bounds, dec)?.is_some_and(|value| {
                if self.positive {
                    value.lo() > Rational::zero()
                } else {
                    value.hi() < Rational::zero()
                }
            }),
        )
    }

    /// Whether a whole carrier keeps to this side.
    pub(super) fn carrier(&self, other: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
        // These lie in the hull of their control points, and so do they in
        // any convex set that holds the points.
        if let Surface::BSpline(
            support @ (SplineSupport::RollingEnvelope(_)
            | SplineSupport::RollingSaddle(_)
            | SplineSupport::RollingSphere(_)
            | SplineSupport::RationalPatch(_)),
        ) = other
        {
            let convex = matches!(self.surface, Surface::Plane(_))
                || (!self.positive
                    && matches!(
                        self.surface,
                        Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
                    ));
            if !convex {
                return Ok(false);
            }
            for control in support.carrier().controls() {
                if !self.point(control, dec)? {
                    return Ok(false);
                }
            }
            return Ok(true);
        }
        match self.surface {
            Surface::Plane(s) => self.beside_plane(s, other, dec),
            Surface::Sphere(s) => self.round_sphere(s, other, dec),
            Surface::Cylinder(s) => self.round_cylinder(s, other, dec),
            Surface::Cone(s) => self.round_cone(s, other, dec),
            _ => self.round_ring(other, dec),
        }
    }

    fn beside_plane(&self, s: &Plane, other: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
        let (center, reach) = match other {
            Surface::Plane(o) if parallel(&s.normal, &o.normal, dec)? => (&o.origin, Real::zero()),
            Surface::Cylinder(o) if zero(&s.normal.dot(&o.axis), dec)? => {
                (&o.origin, (&o.radius_sq * &s.normal.norm_squared()).sqrt())
            }
            Surface::Sphere(o) => (&o.center, &o.radius * &length(&s.normal)),
            _ => match ring(other) {
                Some((center, axis, major, minor, _)) => (
                    center,
                    &(major * &across(&s.normal, axis).norm_squared().sqrt())
                        + &(minor * &length(&s.normal)),
                ),
                None => return Ok(false),
            },
        };
        let middle = s.normal.dot(&center.minus(&s.origin));
        let worst = if self.positive {
            &middle - &reach
        } else {
            &middle + &reach
        };
        self.holds(&worst, || length(&s.normal), dec)
    }

    fn round_sphere(
        &self,
        s: &Sphere,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let (distance, tube) = match other {
            Surface::Plane(o) => {
                let d = o.normal.dot(&s.center.minus(&o.origin));
                (&d.square() / &o.normal.norm_squared(), Real::zero())
            }
            Surface::Cylinder(o) => (
                across(&s.center.minus(&o.origin), &o.axis).norm_squared(),
                o.radius_sq.sqrt(),
            ),
            Surface::Sphere(o) => (o.center.minus(&s.center).norm_squared(), o.radius.clone()),
            _ => match ring(other) {
                Some((center, axis, major, minor, _)) => {
                    let w = s.center.minus(center);
                    let far = across(&w, axis).norm_squared().sqrt();
                    let along = &w.norm_squared() - &far.square();
                    let core = if self.positive {
                        &far - major
                    } else {
                        &far + major
                    };
                    (&core.square() + &along, minor.clone())
                }
                None => return Ok(false),
            },
        };
        let whole = matches!(other, Surface::Sphere(_)) || ring(other).is_some();
        self.round(&distance.sqrt(), &tube, &s.radius, whole, dec)
    }

    /// Points at `tube` from a place `distance` away, against a radius: all
    /// outside it, or, where they are bounded, all inside.
    fn round(
        &self,
        distance: &Real,
        tube: &Real,
        radius: &Real,
        bounded: bool,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        if !self.positive {
            return Ok(bounded && self.clear_length(&(radius - &(distance + tube)), dec)?);
        }
        let apart = distance - tube;
        Ok(self.clear_length(&(&apart - radius), dec)?
            || self.clear_length(&-(&apart + radius), dec)?)
    }

    fn round_cylinder(
        &self,
        s: &Cylinder,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let radius = s.radius_sq.sqrt();
        match other {
            Surface::Plane(o)
                if self.positive && !self.demands() && zero(&o.normal.dot(&s.axis), dec)? =>
            {
                let d = o.normal.dot(&s.origin.minus(&o.origin));
                let far = &d.square() - &(&s.radius_sq * &o.normal.norm_squared());
                self.clear(&far, dec)
            }
            Surface::Cylinder(o) => {
                let w = o.origin.minus(&s.origin);
                let tube = o.radius_sq.sqrt();
                let common = s.axis.cross(&o.axis);
                let turned = common.norm_squared();
                if zero(&turned, dec)? {
                    let distance = across(&w, &s.axis).norm_squared().sqrt();
                    return self.round(&distance, &tube, &radius, true, dec);
                }
                if !self.positive {
                    return Ok(false);
                }
                let distance = (&w.dot(&common).square() / &turned).sqrt();
                let far = &(&distance - &tube) - &radius;
                self.clear_length(&far, dec)
            }
            Surface::Sphere(o) => {
                let distance = across(&o.center.minus(&s.origin), &s.axis)
                    .norm_squared()
                    .sqrt();
                let far = if self.positive {
                    &(&distance - &o.radius) - &radius
                } else {
                    &radius - &(&distance + &o.radius)
                };
                self.clear_length(&far, dec)
            }
            _ => {
                let Some((center, axis, major, minor, _)) = ring(other) else {
                    return Ok(false);
                };
                if !parallel(axis, &s.axis, dec)? || !on_axis(center, &s.origin, &s.axis, dec)? {
                    return Ok(false);
                }
                let far = if self.positive {
                    &(major - minor) - &radius
                } else {
                    &radius - &(major + minor)
                };
                self.clear_length(&far, dec)
            }
        }
    }

    fn round_cone(&self, s: &Cone, other: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
        let (center, core, tube) = match other {
            Surface::Sphere(o) => (&o.center, None, &o.radius),
            _ => match ring(other) {
                Some((center, axis, major, minor, _)) if parallel(axis, &s.axis, dec)? => {
                    (center, Some(major), minor)
                }
                _ => return Ok(false),
            },
        };
        if !on_axis(center, &s.apex, &s.axis, dec)? {
            return Ok(false);
        }
        let ahead = &center.minus(&s.apex).dot(&s.axis) / &length(&s.axis);
        if core.is_none() && self.positive {
            // A ball round the axis is outside only where it is all behind
            // the apex.
            return self.clear(&-(&ahead + tube), dec);
        }
        let middle = &core.cloned().unwrap_or_else(Real::zero) - &(&s.slope * &ahead);
        let reach = tube * &(&Real::one() + &s.slope.square()).sqrt();
        let worst = if self.positive {
            &middle - &reach
        } else {
            &middle + &reach
        };
        self.holds(&worst, Real::zero, dec)
    }

    fn round_ring(&self, other: &Surface, dec: &mut Decider) -> Result<bool, Refusal> {
        let Some((center, axis, major, minor, _)) = ring(self.surface) else {
            return Ok(false);
        };
        // The profile of a surface round the same axis, or the plane's side.
        let (distance, tube) = match other {
            Surface::Plane(o) if self.positive => {
                let d = o.normal.dot(&center.minus(&o.origin));
                let reach = &(major * &across(&o.normal, axis).norm_squared().sqrt())
                    + &(minor * &length(&o.normal));
                return self.clear(&(&d.square() - &reach.square()), dec);
            }
            Surface::Cylinder(o)
                if self.positive
                    && parallel(&o.axis, axis, dec)?
                    && on_axis(&o.origin, center, axis, dec)? =>
            {
                ((&o.radius_sq.sqrt() - major).square().sqrt(), Real::zero())
            }
            Surface::Sphere(o) => {
                let w = o.center.minus(center);
                let far = across(&w, axis).norm_squared().sqrt();
                let along = &w.norm_squared() - &far.square();
                let core = if self.positive {
                    &far - major
                } else {
                    &far + major
                };
                let distance = (&core.square() + &along).sqrt();
                if self.positive {
                    // A ball round one point of the core circle still meets
                    // the tube elsewhere, so only a ball beside it is outside.
                    let far = &(&distance - &o.radius) - minor;
                    return self.clear(&far, dec);
                }
                (distance, o.radius.clone())
            }
            _ => match ring(other) {
                Some((c, a, core, tube, _))
                    if parallel(a, axis, dec)? && on_axis(c, center, axis, dec)? =>
                {
                    let along = c.minus(center).norm_squared();
                    ((&(core - major).square() + &along).sqrt(), tube.clone())
                }
                _ => return Ok(false),
            },
        };
        let bounded = matches!(other, Surface::Sphere(_)) || ring(other).is_some();
        self.round(&distance, &tube, minor, bounded, dec)
    }

    /// Points of a carrier that between them lie in every piece of it beyond
    /// this side which has no boundary there, or `None` where the pair has no
    /// closed form. A bounded face whose edges keep to this side keeps to it
    /// too unless it holds one of them.
    pub(super) fn extrema(
        &self,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Point3>>, Refusal> {
        // Heights along a line are linear, and the inside of a cylinder, a
        // cone or a sphere is convex, so a line ends at its farthest point.
        let convex = matches!(
            self.surface,
            Surface::Cylinder(_) | Surface::Cone(_) | Surface::Sphere(_)
        );
        if ruled(other) && (matches!(self.surface, Surface::Plane(_)) || (convex && !self.positive))
        {
            return Ok(Some(Vec::new()));
        }
        match self.surface {
            Surface::Plane(s) => self.above_plane(s, other, dec),
            Surface::Cylinder(s) => self.near_cylinder(s, other, dec),
            Surface::Cone(s) => self.near_cone(s, other, dec),
            Surface::Sphere(s) if self.positive => Ok(match other {
                Surface::Plane(o) => {
                    let along =
                        &o.normal.dot(&o.origin.minus(&s.center)) / &o.normal.norm_squared();
                    Some(vec![s.center.plus(&o.normal.scaled(&along))])
                }
                Surface::Cylinder(o) => {
                    let w = s.center.minus(&o.origin);
                    let out = across(&w, &o.axis);
                    let foot = s.center.plus(&out.scaled(&Real::from_i64(-1)));
                    let out = if zero(&out.norm_squared(), dec)? {
                        o.ref_dir.clone()
                    } else {
                        out
                    };
                    Some(vec![foot.plus(&unit(&out).scaled(&o.radius_sq.sqrt()))])
                }
                _ => None,
            }),
            _ => self.near_ring(other, dec),
        }
    }

    fn above_plane(
        &self,
        s: &Plane,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Point3>>, Refusal> {
        let beyond = unit(&s.normal).scaled(&Real::from_i64(if self.positive { -1 } else { 1 }));
        if let Surface::Sphere(o) = other {
            return Ok(Some(vec![o.center.plus(&beyond.scaled(&o.radius))]));
        }
        let Some((center, axis, major, minor, ref_dir)) = ring(other) else {
            return Ok(None);
        };
        let out = across(&beyond, axis);
        let out = if zero(&out.norm_squared(), dec)? {
            ref_dir.clone()
        } else {
            out
        };
        Ok(Some(vec![
            center
                .plus(&unit(&out).scaled(major))
                .plus(&beyond.scaled(minor)),
        ]))
    }

    fn near_cylinder(
        &self,
        s: &Cylinder,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Point3>>, Refusal> {
        Ok(match other {
            Surface::Plane(o) => {
                let steep = s.axis.dot(&o.normal);
                if zero(&steep, dec)? {
                    // What lies inside is an endless strip.
                    return Ok(Some(Vec::new()));
                }
                let along = &o.normal.dot(&o.origin.minus(&s.origin)) / &steep;
                Some(vec![s.origin.plus(&s.axis.scaled(&along))])
            }
            Surface::Cylinder(o) => {
                if parallel(&s.axis, &o.axis, dec)? {
                    return Ok(Some(Vec::new()));
                }
                Some(self.crossing_cylinder(s, o, dec)?)
            }
            Surface::Cone(o)
                if parallel(&s.axis, &o.axis, dec)?
                    && on_axis(&o.apex, &s.origin, &s.axis, dec)? =>
            {
                Some(Vec::new())
            }
            Surface::Sphere(o) if !self.positive => {
                let out = across(&o.center.minus(&s.origin), &s.axis);
                let out = if zero(&out.norm_squared(), dec)? {
                    s.ref_dir.clone()
                } else {
                    out
                };
                Some(vec![o.center.plus(&unit(&out).scaled(&o.radius))])
            }
            Surface::Sphere(o) if on_axis(&o.center, &s.origin, &s.axis, dec)? => {
                let pole = unit(&s.axis).scaled(&o.radius);
                Some(vec![
                    o.center.plus(&pole),
                    o.center.plus(&pole.scaled(&Real::from_i64(-1))),
                ])
            }
            _ => match ring(other) {
                Some((center, axis, major, minor, ref_dir))
                    if matches!(other, Surface::Torus(_))
                        && parallel(axis, &s.axis, dec)?
                        && on_axis(center, &s.origin, &s.axis, dec)? =>
                {
                    let radius = if self.positive {
                        major - minor
                    } else {
                        major + minor
                    };
                    Some(vec![center.plus(&unit(ref_dir).scaled(&radius))])
                }
                _ => None,
            },
        })
    }

    /// On a cylinder across this one's axis, the lines nearest to the axis:
    /// the two that cross it, or the one that comes closest.
    fn crossing_cylinder(
        &self,
        s: &Cylinder,
        o: &Cylinder,
        dec: &mut Decider,
    ) -> Result<Vec<Point3>, Refusal> {
        let common = s.axis.cross(&o.axis);
        let turned = common.norm_squared();
        let w = o.origin.minus(&s.origin);
        let foot = o
            .origin
            .plus(&o.axis.scaled(&(&w.cross(&s.axis).dot(&common) / &turned)));
        let normal = unit(&common);
        let offset = w.dot(&normal);
        let radius = o.radius_sq.sqrt();
        let rest = &o.radius_sq - &offset.square();
        if sign(&rest, dec, CODE)? != Sign::Positive {
            let toward = if sign(&offset, dec, CODE)? == Sign::Positive {
                -radius
            } else {
                radius
            };
            return Ok(vec![foot.plus(&normal.scaled(&toward))]);
        }
        let side = unit(&o.axis.cross(&common));
        let level = s.axis.cross(&common);
        // Slide along the line until it lies over this cylinder's axis.
        let slide = &side.dot(&level) / &o.axis.dot(&level);
        let step = side.minus(&o.axis.scaled(&slide));
        let half = rest.sqrt();
        let at = foot.plus(&normal.scaled(&-offset));
        Ok(vec![
            at.plus(&step.scaled(&half)),
            at.plus(&step.scaled(&-half)),
        ])
    }

    fn near_cone(
        &self,
        s: &Cone,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Point3>>, Refusal> {
        if let Surface::Plane(o) = other {
            let steep = s.axis.dot(&o.normal);
            if zero(&steep, dec)? {
                return Ok(Some(Vec::new()));
            }
            let along = &o.normal.dot(&o.origin.minus(&s.apex)) / &steep;
            return Ok(Some(vec![s.apex.plus(&s.axis.scaled(&along))]));
        }
        let coaxial = |origin: &Point3, axis: &Vector3, dec: &mut Decider| {
            Ok::<bool, Refusal>(
                parallel(&s.axis, axis, dec)? && on_axis(origin, &s.apex, &s.axis, dec)?,
            )
        };
        Ok(match other {
            Surface::Cylinder(o) if coaxial(&o.origin, &o.axis, dec)? => Some(Vec::new()),
            Surface::Cone(o) if coaxial(&o.apex, &o.axis, dec)? => Some(Vec::new()),
            _ => match ring(other) {
                Some((center, axis, major, minor, ref_dir)) if coaxial(center, axis, dec)? => {
                    // The tube's point farthest along the cone's normal.
                    let flat = Real::one() / (&Real::one() + &s.slope.square()).sqrt();
                    let turn = Real::from_i64(if self.positive { -1 } else { 1 });
                    let step = &(minor * &flat) * &turn;
                    Some(vec![
                        center
                            .plus(&unit(ref_dir).scaled(&(major + &step)))
                            .plus(&unit(&s.axis).scaled(&-(&step * &s.slope))),
                    ])
                }
                _ => None,
            },
        })
    }

    fn near_ring(
        &self,
        other: &Surface,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Point3>>, Refusal> {
        let Some((center, axis, major, _, ref_dir)) = ring(self.surface) else {
            return Ok(None);
        };
        if !self.positive {
            return Ok(None);
        }
        Ok(match other {
            Surface::Plane(o) if parallel(axis, &o.normal, dec)? => {
                let along = &o.normal.dot(&o.origin.minus(center)) / &o.normal.norm_squared();
                Some(vec![
                    center
                        .plus(&o.normal.scaled(&along))
                        .plus(&unit(ref_dir).scaled(major)),
                ])
            }
            Surface::Cylinder(o)
                if parallel(axis, &o.axis, dec)? && on_axis(&o.origin, center, axis, dec)? =>
            {
                Some(vec![
                    center.plus(&unit(ref_dir).scaled(&o.radius_sq.sqrt())),
                ])
            }
            _ => None,
        })
    }
}

fn length(v: &Vector3) -> Real {
    v.norm_squared().sqrt()
}

/// `rho^2 - (slope h)^2` at a point, for distance `rho` from the axis and
/// height `h` along it.
fn cone_square(s: &Cone, p: &Point3) -> Real {
    let w = p.minus(&s.apex);
    let along = w.dot(&s.axis);
    let height = &along.square() / &s.axis.norm_squared();
    &(&w.norm_squared() - &height) - &(&s.slope.square() * &height)
}

/// Whether `point`, on the circle round `center`, is off the arc that runs
/// counter-clockwise about `normal` from `from` to `to`.
pub(super) fn misses_arc(
    center: &Point3,
    normal: &Vector3,
    from: &Point3,
    to: &Point3,
    point: &Point3,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let [a, b, p] = [from, to, point].map(|x| x.minus(center));
    let mut turn = |x: &Vector3, y: &Vector3| sign(&normal.dot(&x.cross(y)), dec, CODE);
    let whole = turn(&a, &b)?;
    if whole == Sign::Zero && sign_of(&a, &b, dec)? == Sign::Positive {
        // Both ends are one point: the arc is the whole circle.
        return Ok(false);
    }
    let mut turn = |x: &Vector3, y: &Vector3| sign(&normal.dot(&x.cross(y)), dec, CODE);
    let (after, before) = (turn(&a, &p)?, turn(&p, &b)?);
    Ok(if whole == Sign::Positive {
        after == Sign::Negative || before == Sign::Negative
    } else {
        after == Sign::Negative && before == Sign::Negative
    })
}

fn sign_of(a: &Vector3, b: &Vector3, dec: &mut Decider) -> Result<Sign, Refusal> {
    sign(&a.dot(b), dec, CODE)
}
