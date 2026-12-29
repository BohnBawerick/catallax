//! What a curve gives when it is swept along a line or turned about an axis,
//! where that is a surface of a simpler kind.

use super::geom::{
    Bounds, Curve, Frame, Patch, Spline, Surface, V, add, along as beside, cross, dot, norm, sub,
    unit,
};

/// A profile swept along a direction, over a place.
pub(super) fn along(profile: &Curve, d: V, run: [f64; 2], place: &Bounds) -> Option<Surface> {
    if let Curve::Line { o, d: way } = profile {
        return Some(Surface::Plane(Frame::new(*o, cross(*way, d), Some(*way))?));
    }
    if let (Curve::Ellipse { f, a, .. }, Some(_)) = (profile, profile.radius())
        && norm(cross(f.z, d)) < 1e-12
    {
        return Some(Surface::Cylinder {
            f: Frame::new(f.o, d, Some(f.x))?,
            r: *a,
        });
    }
    let Spline {
        degree,
        knots,
        controls,
        weights,
        ..
    } = profile.as_spline(run)?;
    // From the profile to the ends of the place, whichever way they are.
    let heights = place.corners().into_iter().flat_map(|corner| {
        controls
            .iter()
            .map(move |c| dot(sub(corner, *c), d))
            .collect::<Vec<_>>()
    });
    let mut reach = [f64::INFINITY, f64::NEG_INFINITY];
    for h in heights {
        reach = [reach[0].min(h), reach[1].max(h)];
    }
    let [low, high] = reach;
    (high > low).then(|| {
        Surface::Patch(Patch {
            degree: [degree, 1],
            knots: [knots, vec![low, low, high, high]],
            controls: controls
                .iter()
                .map(|c| vec![beside(*c, d, low), beside(*c, d, high)])
                .collect(),
            weights: weights.map(|w| w.iter().map(|w| vec![*w, *w]).collect()),
            samples: Default::default(),
        })
    })
}

/// A line turned about an axis it is in one plane with: a plane, a cylinder or
/// a cone.
pub(super) fn turned_line(f: &Frame, o: V, d: V) -> Option<Surface> {
    let d = unit(d)?;
    let (p, q) = (f.local(o), f.local(add(f.o, d)));
    let flat = libm::hypot(q[0], q[1]);
    if flat < 1e-12 {
        return Some(Surface::Cylinder {
            f: *f,
            r: libm::hypot(p[0], p[1]),
        });
    }
    // How far the line passes the axis.
    if (p[0] * q[1] - p[1] * q[0]).abs() / flat > 1e-9 {
        return None;
    }
    if q[2].abs() < 1e-12 {
        return Some(Surface::Plane(Frame {
            o: beside(f.o, f.z, p[2]),
            ..*f
        }));
    }
    let slope = flat / q[2];
    let out = (p[0] * q[0] + p[1] * q[1]) / flat;
    Some(Surface::Cone {
        f: *f,
        r: out - slope * p[2],
        slope,
    })
}

/// A circle turned about an axis in its own plane: a ball, or a ring where it
/// keeps clear of the axis.
pub(super) fn turned_circle(f: &Frame, circle: &Curve) -> Option<Surface> {
    let (Curve::Ellipse { f: own, .. }, Some(r)) = (circle, circle.radius()) else {
        return None;
    };
    if dot(own.z, f.z).abs() > 1e-12 || dot(sub(own.o, f.o), own.z).abs() > 1e-9 {
        return None;
    }
    let [x, y, height] = f.local(own.o);
    let major = libm::hypot(x, y);
    let f = Frame {
        o: beside(f.o, f.z, height),
        ..*f
    };
    if major <= 1e-9 {
        return Some(Surface::Sphere { f, r });
    }
    (r < major - 1e-9).then_some(Surface::Torus { f, major, minor: r })
}
