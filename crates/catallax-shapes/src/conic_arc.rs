//! The part of a conic between two of its points, told from those points.
//!
//! A plane that all but holds the axis of a cylinder cuts an ellipse with a
//! half axis as long as the tilt is small: 1e16 mm for a tilt of 1e-15. The
//! ellipse is right, but no number of fixed length says where a part of it
//! runs, because everything is measured from a centre and with axes that are
//! far larger than the part. A cone has such ellipses, and parabolas and
//! hyperbolas, near a plane along one of its lines.
//!
//! A part of any conic is also a rational curve of the second degree: its two
//! ends, the corner where the tangents at the ends meet, and one weight
//! (Piegl and Tiller, "The NURBS Book", section 7.3). All of these are as
//! small as the part is, and a part that is all but straight has its corner
//! all but on its chord.

use crate::{Curve, Point3, Vector3, math};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};

/// A part of a conic of less than half a turn, from its first end to its second.
#[derive(Clone, Debug)]
pub struct ConicArc {
    ends: [Point3; 2],
    /// From the middle of the chord to the corner.
    rise: Vector3,
    weight_sq: Real,
}

fn half() -> Real {
    Rational::from_i64(1).mul_pow2(-1).into()
}

fn middle([a, b]: [&Point3; 2]) -> Point3 {
    a.plus(&b.minus(a).scaled(&half()))
}

/// The square of the part of `along` in the direction `axis`.
fn part_sq(along: &Vector3, axis: &Vector3) -> Real {
    along.dot(axis).square() / axis.norm_squared()
}

impl ConicArc {
    /// `share` is the square of the sine of half the parameter between the ends,
    /// and minus that of the hyperbolic sine on a hyperbola. The tangents at
    /// `p` and `q`, taken from the centre, meet at `(p + q) / (2 (1 - share))`.
    fn central(center: &Point3, share: &Real, ends: [&Point3; 2]) -> Self {
        let rest = &Real::one() - share;
        Self {
            rise: middle(ends).minus(center).scaled(&(share / &rest)),
            weight_sq: rest,
            ends: ends.map(Clone::clone),
        }
    }

    /// A part of an ellipse, or of a circle with equal squares, that is less
    /// than half a turn.
    pub fn ellipse(
        center: &Point3,
        normal: &Vector3,
        major_dir: &Vector3,
        [major_sq, minor_sq]: [&Real; 2],
        ends: [&Point3; 2],
    ) -> Self {
        let chord = ends[1].minus(ends[0]);
        let share = &part_sq(&chord, major_dir) / major_sq
            + &part_sq(&chord, &normal.cross(major_dir)) / minor_sq;
        Self::central(center, &(share * half().square()), ends)
    }

    /// A part of one branch of a hyperbola.
    pub fn hyperbola(
        center: &Point3,
        normal: &Vector3,
        axis_dir: &Vector3,
        [transverse_sq, conjugate_sq]: [&Real; 2],
        ends: [&Point3; 2],
    ) -> Self {
        let chord = ends[1].minus(ends[0]);
        let share = &part_sq(&chord, axis_dir) / transverse_sq
            - &part_sq(&chord, &normal.cross(axis_dir)) / conjugate_sq;
        Self::central(center, &(share * half().square()), ends)
    }

    /// A part of a parabola.
    pub fn parabola(
        normal: &Vector3,
        axis_dir: &Vector3,
        focal: &Real,
        ends: [&Point3; 2],
    ) -> Self {
        let chord = ends[1].minus(ends[0]);
        let across = part_sq(&chord, &normal.cross(axis_dir));
        let back =
            across / (&Real::from_i64(8) * focal * math::exact_sqrt(&axis_dir.norm_squared()));
        Self {
            rise: axis_dir.scaled(&-back),
            weight_sq: Real::one(),
            ends: ends.map(Clone::clone),
        }
    }

    /// Whether a part of an ellipse that runs from one end to the other as
    /// seen from the tip of the normal, counter-clockwise, is less than half a
    /// turn.
    pub fn less_than_half(
        center: &Point3,
        normal: &Vector3,
        ends: [&Point3; 2],
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let turn = ends[0]
            .minus(center)
            .cross(&ends[1].minus(ends[0]))
            .dot(normal);
        Ok(math::sign(&turn, dec)? == Sign::Positive)
    }

    /// The part of a circle or an ellipse between two ends, where numbers of
    /// binary64 cannot follow the whole of it to `within`: its centre and axes,
    /// with a few roundings, are off by more. `None` where they can.
    pub fn beyond_binary64(
        curve: &Curve,
        ends: [&Point3; 2],
        within: f64,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let (center, normal, major_dir, squares) = match curve {
            Curve::Circle(c) => (&c.center, &c.normal, &c.ref_dir, [&c.radius_sq; 2]),
            Curve::Ellipse(c) => (
                &c.center,
                &c.normal,
                &c.major_dir,
                [&c.major_sq, &c.minor_sq],
            ),
            _ => return Ok(None),
        };
        let size = |value: &Real| value.display_value().map_or(f64::INFINITY, f64::abs);
        let far = size(&center.x) + size(&center.y) + size(&center.z) + size(squares[0]).sqrt();
        if far * 4.0 * f64::EPSILON <= within || !Self::less_than_half(center, normal, ends, dec)? {
            return Ok(None);
        }
        Ok(Some(Self::ellipse(
            center, normal, major_dir, squares, ends,
        )))
    }

    /// The corner where the tangents at the two ends meet.
    pub fn corner(&self) -> Point3 {
        middle([&self.ends[0], &self.ends[1]]).plus(&self.rise)
    }

    /// The square of [`Self::weight`], nothing for half a turn, whose tangents
    /// do not meet. The corner is defined where this is positive.
    pub fn weight_sq(&self) -> &Real {
        &self.weight_sq
    }

    /// The weight of the corner, where both ends weigh one.
    pub fn weight(&self) -> Real {
        math::exact_sqrt(&self.weight_sq)
    }

    /// The square of the distance of the corner from the line through the ends.
    /// No point of the part is farther from the line.
    pub fn bend_sq(&self) -> Real {
        let chord = self.ends[1].minus(&self.ends[0]);
        self.rise.cross(&chord).norm_squared() / chord.norm_squared()
    }

    /// Positive where the corner is beside the chord and not past an end of it,
    /// so that the part runs along the chord and does not turn back.
    pub fn beside_chord(&self) -> Real {
        let chord = self.ends[1].minus(&self.ends[0]);
        (chord.norm_squared() * half()).square() - self.rise.dot(&chord).square()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn real(text: &str) -> Real {
        Rational::parse(text).unwrap().into()
    }
    fn p(x: &str, y: &str) -> Point3 {
        Point3::new(real(x), real(y), Real::zero())
    }
    fn v(x: &str, y: &str, z: &str) -> Vector3 {
        Vector3::new(real(x), real(y), real(z))
    }
    fn value(x: &Real) -> f64 {
        x.display_value().unwrap()
    }

    /// Corners and weights worked out by hand from the tangents.
    #[test]
    fn a_part_of_each_conic_has_the_corner_of_its_tangents() {
        let (o, up, along) = (p("0", "0"), v("0", "0", "2"), v("3", "0", "0"));
        let cases = [
            // A quarter of x^2/25 + y^2/9 = 1.
            (
                ConicArc::ellipse(
                    &o,
                    &up,
                    &along,
                    [&real("25"), &real("9")],
                    [&p("5", "0"), &p("0", "3")],
                ),
                [5.0, 3.0],
                0.5_f64.sqrt(),
            ),
            // x^2 - y^2 = 1 at (5/3, 4/3) and (5/3, -4/3).
            (
                ConicArc::hyperbola(
                    &o,
                    &up,
                    &along,
                    [&real("1"), &real("1")],
                    [&p("5/3", "-4/3"), &p("5/3", "4/3")],
                ),
                [0.6, 0.0],
                5.0 / 3.0,
            ),
            // y^2 = 4 x at (1, -2) and (4, 4).
            (
                ConicArc::parabola(&up, &along, &real("1"), [&p("1", "-2"), &p("4", "4")]),
                [-2.0, 1.0],
                1.0,
            ),
        ];
        for (arc, [x, y], weight) in cases {
            let corner = arc.corner();
            for (got, want) in [
                (value(&corner.x), x),
                (value(&corner.y), y),
                (value(&arc.weight()), weight),
            ] {
                assert!((got - want).abs() < 1e-12, "{got} for {want}");
            }
        }
    }

    /// A chord of 40 mm on an ellipse of 1e16 by 15 mm, right beside its middle,
    /// bends by 40^2 15 / (8 1e32) mm, and its corner is twice as far off.
    #[test]
    fn a_part_of_a_long_ellipse_is_a_line() {
        let long = real("100000000000000000000000000000000");
        let short = real("225");
        // Ends on the ellipse itself, 20 mm to either side.
        let y = (&short * &(Real::one() - &real("400") / &long)).sqrt();
        let at = |x: &str| Point3::new(real(x), y.clone(), Real::zero());
        let (o, up, along) = (p("0", "0"), v("0", "0", "1"), v("1", "0", "0"));
        let (a, b) = (at("20"), at("-20"));
        let dec = &mut Decider::default();
        assert!(ConicArc::less_than_half(&o, &up, [&a, &b], dec).unwrap());
        assert!(!ConicArc::less_than_half(&o, &up, [&b, &a], dec).unwrap());
        let arc = ConicArc::ellipse(&o, &up, &along, [&long, &short], [&a, &b]);
        let bend = dec
            .enclose_at(&arc.bend_sq().sqrt(), 256)
            .unwrap()
            .mid()
            .to_f64_nearest();
        assert!((bend / 6e-29 - 1.0).abs() < 1e-9, "{bend}");
    }
}
