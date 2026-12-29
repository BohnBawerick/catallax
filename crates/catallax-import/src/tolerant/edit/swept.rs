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

/// A circle turned about an axis in its own plane: a ball, or a ring where it does
/// not go over the axis. One that only touches the axis is a ring too, but for a
/// face with a `tip` there: that point is one end of the turned circle, and a ring
/// has none.
pub(super) fn turned_circle(f: &Frame, circle: &Curve, tip: bool) -> Option<Surface> {
    let (Curve::Ellipse { f: own, .. }, Some(r)) = (circle, circle.radius()) else {
        return None;
    };
    if dot(own.z, f.z).abs() > 1e-9 || dot(sub(own.o, f.o), own.z).abs() > 1e-9 {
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
    let most = if tip { major - 1e-9 } else { major + 1e-9 };
    (r < most).then_some(Surface::Torus { f, major, minor: r })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A file may write a ring whose tube is as wide as the ring, the two a last
    /// digit apart. As a turned circle it touches its axis there and is still a
    /// ring, for a face that keeps clear of the axis. One that goes over the axis is
    /// not.
    #[test]
    fn a_circle_that_touches_its_axis_is_a_ring() {
        let f = Frame::new([0.0; 3], [0.0, 0.0, 1.0], None).unwrap();
        let turned = |major: f64, tip: bool| {
            let across = Frame::new([major, 0.0, 7.0], [0.0, 1.0, 0.0], None).unwrap();
            turned_circle(&f, &Curve::circle(across, 2.5), tip)
        };
        for major in [2.5, 2.499_999_999_999_985, 2.6] {
            let ring = turned(major, false);
            assert!(matches!(ring, Some(Surface::Torus { .. })), "{ring:?}");
        }
        assert!(turned(2.4, false).is_none());
        assert!(turned(2.5, true).is_none() && turned(2.6, true).is_some());
    }
}
