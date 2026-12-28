//! Whether a solid's written surfaces already fit together.
//!
//! A file can hold surfaces that meet just as its edges say and still have no
//! number for the edges: a flat 7 mm from the axis of a cylinder of radius 10 is
//! exact, the lines where they meet are not. Then no surface may move. Only
//! surfaces that should touch, or be one, can fail to: any others meet wherever
//! they are.

use catallax_numbers::Rational;

use super::relations::Body;
use crate::build::check_on_surface;
use crate::exact::{cross, dot, is_zero, sub};
use crate::{Curve, Face, Surface};

/// Whether every two surfaces that should touch do so exactly, and every one the
/// file writes twice is written the same.
pub(crate) fn stands(faces: &[Face]) -> bool {
    let Some(body) = Body::read(faces) else {
        return false;
    };
    body.joints.values().all(|joint| {
        let walls = joint.faces.map(|face| body.of[face]);
        let [a, b] = joint.faces.map(|face| &faces[face]);
        let pair = [walls[0].min(walls[1]), walls[0].max(walls[1])];
        let mitre = matches!(joint.edge.curve, Curve::Ellipse(..));
        if walls[0] == walls[1] || !(body.touching.contains(&pair) || mitre) {
            return true;
        }
        match (&a.surface, &b.surface) {
            (Surface::Cylinder(..), Surface::Cylinder(..)) if mitre => {
                crossing(&a.surface, &b.surface)
            }
            _ if mitre => true,
            _ => {
                one(&a.surface, &b.surface)
                    || touch(&a.surface, &b.surface)
                    || touch(&b.surface, &a.surface)
                    || [a, b]
                        .iter()
                        .all(|face| check_on_surface(face, joint.edge).is_ok())
            }
        }
    })
}

/// Whether every surface is stated in plain numbers, as someone chooses them and
/// rounding does not leave them: a radius of 10, a flat 7 from the axis. The
/// numbers are those that say where the surface is. Where on a flat its origin
/// lies says nothing, nor does the direction a round is measured from.
pub(crate) fn plain(faces: &[Face]) -> bool {
    let step = Rational::from_i64(1_000_000_000);
    let short = |number: &Rational| (number * &step).is_integer();
    faces.iter().all(|face| match &face.surface {
        Surface::Plane(at) => at.axis.iter().all(short) && short(&dot(&at.origin, &at.axis)),
        Surface::Cylinder(at, radius) => {
            let line = cross(&at.origin, &at.axis);
            at.axis.iter().chain(&line).chain([radius]).all(short)
        }
        Surface::Cone45(at, radius) => at.axis.iter().chain(&at.origin).chain([radius]).all(short),
        Surface::Cone(at, radius, angle) => {
            let numbers = [radius, &angle.value];
            at.axis.iter().chain(&at.origin).chain(numbers).all(short)
        }
        Surface::Sphere(at, radius) => at.origin.iter().chain([radius]).all(short),
        Surface::Torus(at, major, minor) | Surface::TorusSheet(at, major, minor) => {
            let numbers = [major, minor];
            at.axis.iter().chain(&at.origin).chain(numbers).all(short)
        }
        Surface::Retained(_) | Surface::BSpline(_) => false,
    })
}

/// Whether two flats or cylinders are the same one.
fn one(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Plane(p), Surface::Plane(q)) => {
            is_zero(&cross(&p.axis, &q.axis)) && dot(&sub(&q.origin, &p.origin), &p.axis).is_zero()
        }
        (Surface::Cylinder(p, r), Surface::Cylinder(q, s)) => {
            r == s
                && is_zero(&cross(&p.axis, &q.axis))
                && is_zero(&cross(&sub(&q.origin, &p.origin), &p.axis))
        }
        _ => false,
    }
}

/// Whether a cylinder touches a flat or a parallel cylinder along a line.
fn touch(a: &Surface, b: &Surface) -> bool {
    let Surface::Cylinder(p, r) = a else {
        return false;
    };
    match b {
        Surface::Plane(q) => {
            let off = dot(&sub(&p.origin, &q.origin), &q.axis);
            dot(&p.axis, &q.axis).is_zero() && &off * &off == &(r * r) * &dot(&q.axis, &q.axis)
        }
        Surface::Cylinder(q, s) => {
            let arm = cross(&sub(&q.origin, &p.origin), &p.axis);
            let (far, near) = (r + s, r - s);
            let reach = &dot(&arm, &arm) / &dot(&p.axis, &p.axis);
            is_zero(&cross(&p.axis, &q.axis)) && (reach == &far * &far || reach == &near * &near)
        }
        _ => false,
    }
}

/// Whether two cylinders of one radius have axes that meet, so that they cross
/// in ellipses. Any other two that cross do so in a curve of another kind.
fn crossing(a: &Surface, b: &Surface) -> bool {
    match (a, b) {
        (Surface::Cylinder(p, r), Surface::Cylinder(q, s)) => {
            r == s && dot(&sub(&q.origin, &p.origin), &cross(&p.axis, &q.axis)).is_zero()
        }
        _ => false,
    }
}
