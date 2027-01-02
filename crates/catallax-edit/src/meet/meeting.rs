//! How well a place is known along a curve: rule T8, read where a curve comes
//! to a surface.
//!
//! A curve that comes within a distance `tol` of a surface cannot be told from
//! it over a length that their angle and their bends give ([`along`]). So a
//! point of the curve that near the surface is on it, and the place where the
//! curve meets the surface is known along the curve to that length and no
//! better.

use catallax_shapes::binary64::carried_along;
use catallax_topology::numerical::tolerance::along_mm;

use crate::geom::{Curve, Surface, V, dot, mul, norm, sub, unit};

/// Rule T8: the length along a curve over which a distance `tol` across cannot
/// be told, for a crossing at the sine `sine` between two things that bend from
/// each other by `bend`, in 1/mm.
pub(crate) fn along(tol: f64, sine: f64, bend: f64) -> f64 {
    along_mm(tol, sine, bend)
}

/// The way a curve goes at a parameter and how it bends there: its unit
/// tangent, and its second derivative by arc length, which is square to the
/// tangent and as long as the curve's curvature. `None` where the curve has no
/// direction.
fn bent(curve: &Curve, t: f64) -> Option<[V; 2]> {
    let [_, d, second] = curve.jet(t);
    let way = curve.tangent(t)?;
    let speed = dot(d, d);
    let bend = if speed > 0.0 {
        mul(sub(second, mul(way, dot(second, way))), 1.0 / speed)
    } else {
        [0.0; 3]
    };
    Some([way, bend])
}

/// How a curve comes to a surface at a point near both: the sine of the angle
/// between them, and how fast they bend from each other along the curve, in
/// 1/mm. By a length `s` along the curve its distance from the surface changes
/// by `sine * s + bend * s * s / 2`. `None` where the curve has no direction
/// there, or the surface ends or has a pole at the foot of the point.
pub(crate) fn crossing(curve: &Curve, t: f64, surface: &Surface) -> Option<[f64; 2]> {
    let [way, bend] = bent(curve, t)?;
    let foot = surface.foot(curve.point(t), None);
    if foot.border {
        return None;
    }
    let normal = foot.normal;
    let sine = dot(way, normal).abs();
    // The curve's way laid into the surface. A curve that stands square on the
    // surface has none, and its bend says nothing of the distance.
    let Some(flat) = unit(sub(way, mul(normal, dot(way, normal)))) else {
        return Some([sine, 0.0]);
    };
    let jet = surface.jet(foot.uv);
    let [a, b] = carried_along(jet.d, flat)?;
    let [first, mixed, second] = jet.dd.map(|d| dot(d, normal));
    let its = first * a * a + 2.0 * mixed * a * b + second * b * b;
    Some([sine, (dot(bend, normal) - its).abs()])
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::geom::Frame;

    fn frame(o: V, z: V) -> Frame {
        Frame::new(o, z, None).expect("an axis")
    }

    #[test]
    fn a_line_comes_to_a_wall_by_the_sine_of_its_angle() {
        // The wall y = 5 and a line in the plane z = 0 that meets it at 30 degrees.
        let wall = Surface::Plane(frame([0.0, 5.0, 0.0], [0.0, 1.0, 0.0]));
        let line = Curve::Line {
            o: [0.0, 4.99, 0.0],
            d: [0.75_f64.sqrt(), 0.5, 0.0],
        };
        let [sine, bend] = crossing(&line, 0.0, &wall).unwrap();
        assert!((sine - 0.5).abs() < 1e-15 && bend == 0.0, "{sine} {bend}");
        // A point of it a hundredth of a millimetre off the wall is on the
        // wall over two hundredths along the line.
        assert!((along(0.01, sine, bend) - 0.02).abs() < 1e-17);
    }

    #[test]
    fn a_line_along_a_rod_leaves_it_by_the_rod_s_bend() {
        // A rod of radius 4 about the z axis and a line that touches it at
        // (4, 0, 0), square to its axis.
        let rod = Surface::Cylinder {
            f: frame([0.0; 3], [0.0, 0.0, 1.0]),
            r: 4.0,
        };
        let line = Curve::Line {
            o: [4.0, 0.0, 0.0],
            d: [0.0, 1.0, 0.0],
        };
        let [sine, bend] = crossing(&line, 0.0, &rod).unwrap();
        assert!(
            sine.abs() < 1e-15 && (bend - 0.25).abs() < 1e-15,
            "{sine} {bend}"
        );
        // Along the rod's axis the line stays on it.
        let along_axis = Curve::Line {
            o: [4.0, 0.0, 0.0],
            d: [0.0, 0.0, 1.0],
        };
        let [sine, bend] = crossing(&along_axis, 0.0, &rod).unwrap();
        assert!(sine.abs() < 1e-15 && bend.abs() < 1e-15, "{sine} {bend}");
        assert_eq!(along(2e-6, sine, bend), f64::INFINITY);
        // A circle of radius 4 round the rod lies on it too.
        let round = Curve::circle(frame([0.0, 0.0, 1.0], [0.0, 0.0, 1.0]), 4.0);
        let [sine, bend] = crossing(&round, 0.3, &rod).unwrap();
        assert!(sine.abs() < 1e-15 && bend.abs() < 1e-14, "{sine} {bend}");
    }
}
