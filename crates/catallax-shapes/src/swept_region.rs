//! Closed bounds of what a fillet or a chamfer changes on a body, and proofs
//! that two of them share no point.
//!
//! The surface of a strip runs on past the strip. The cylinder of a rounded
//! straight edge has no ends, and the torus of a rounded rim comes back on the
//! far side of its axis. Two strips are apart when what they change is apart,
//! whatever their surfaces do elsewhere.

use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};

use crate::{
    Circle, Plane, Point3, Vector3,
    float_vector::{V, add, dot, scaled, sub, unit},
    hulls::clear_of_origin,
    math::sign,
};

/// A closed set that holds everything one strip adds or removes, or one
/// trimmed face: the convex hull of points or coaxial circles, less an open
/// cylinder it stays out of.
#[derive(Clone, Debug)]
pub struct SweptRegion {
    outline: Outline,
    bore: Option<Bore>,
}

#[derive(Clone, Debug)]
enum Outline {
    Points(Vec<Point3>),
    /// The direction of the common axis, and each circle's centre and squared
    /// radius.
    Rims(Vector3, Vec<(Point3, Real)>),
}

/// An open cylinder about an axis through `foot`.
#[derive(Clone, Debug)]
struct Bore {
    foot: Point3,
    axis: Vector3,
    radius_sq: Real,
}

fn least(radii_sq: impl IntoIterator<Item = Real>, dec: &mut Decider) -> Result<Real, Refusal> {
    let mut radii_sq = radii_sq.into_iter();
    let mut least = radii_sq.next().expect("a turned region has circles");
    for radius_sq in radii_sq {
        if sign(&(&radius_sq - &least), dec)? == Sign::Negative {
            least = radius_sq;
        }
    }
    Ok(least)
}

/// The binary64 picture of a region that a search runs on. It proves nothing.
struct Shadow {
    axis: Option<V>,
    discs: Vec<(V, f64)>,
}

fn number(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    Ok(dec.enclose_at(value, 64)?.lo().to_f64_nearest())
}
fn numbers([x, y, z]: [&Real; 3], dec: &Decider) -> Result<V, Refusal> {
    Ok([number(x, dec)?, number(y, dec)?, number(z, dec)?])
}

impl Shadow {
    fn of(region: &SweptRegion, dec: &Decider) -> Result<Self, Refusal> {
        let at = |p: &Point3| numbers([&p.x, &p.y, &p.z], dec);
        Ok(match &region.outline {
            Outline::Points(points) => Self {
                axis: None,
                discs: points
                    .iter()
                    .map(|p| Ok((at(p)?, 0.0)))
                    .collect::<Result<_, Refusal>>()?,
            },
            Outline::Rims(axis, rims) => Self {
                axis: unit(numbers([&axis.x, &axis.y, &axis.z], dec)?),
                discs: rims
                    .iter()
                    .map(|(centre, square)| Ok((at(centre)?, number(square, dec)?.max(0.0).sqrt())))
                    .collect::<Result<_, Refusal>>()?,
            },
        })
    }

    /// The point farthest along `way`.
    fn farthest(&self, way: V) -> V {
        // Along the axis what is left across it is rounding, which points
        // anywhere, and every point of a circle is as far.
        let across = self
            .axis
            .map(|axis| sub(way, scaled(axis, dot(way, axis))))
            .filter(|across| dot(*across, *across) > 1e-24 * dot(way, way))
            .and_then(unit);
        self.discs
            .iter()
            .map(|(centre, radius)| match across {
                Some(across) => add(*centre, scaled(across, *radius)),
                None => *centre,
            })
            .max_by(|p, q| dot(*p, way).total_cmp(&dot(*q, way)))
            .expect("a region has points")
    }

    fn size(&self) -> f64 {
        self.discs
            .iter()
            .flat_map(|(centre, radius)| centre.iter().map(move |x| x.abs() + radius))
            .fold(0.0, f64::max)
    }
}

impl SweptRegion {
    /// The convex hull of `points`.
    pub fn hull(points: Vec<Point3>) -> Self {
        Self {
            outline: Outline::Points(points),
            bore: None,
        }
    }

    /// A section turned all round `axis`, each corner given by the centre and
    /// squared radius of its circle. It stays as far from the axis as its
    /// nearest corner.
    pub fn ring(
        axis: Vector3,
        rims: Vec<(Point3, Real)>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let radius_sq = least(rims.iter().map(|(_, radius_sq)| radius_sq.clone()), dec)?;
        Ok(Self {
            bore: Some(Bore {
                foot: rims[0].0.clone(),
                axis: axis.clone(),
                radius_sq,
            }),
            outline: Outline::Rims(axis, rims),
        })
    }

    /// A section turned through part of a turn, inside the hull of `points`,
    /// whose corners run on `circles` about one axis.
    pub fn arc(
        points: Vec<Point3>,
        circles: &[&Circle],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let radius_sq = least(circles.iter().map(|circle| circle.radius_sq.clone()), dec)?;
        Ok(Self {
            outline: Outline::Points(points),
            bore: Some(Bore {
                foot: circles[0].center.clone(),
                axis: circles[0].normal.clone(),
                radius_sq,
            }),
        })
    }

    /// Whether the two sets are proved to share no point. `false` says
    /// nothing. Gaps under a hundred millionth of the coordinates are left
    /// open.
    pub fn apart(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let (own, theirs) = (Shadow::of(self, dec)?, Shadow::of(other, dec)?);
        if own.discs.is_empty() || theirs.discs.is_empty() {
            return Ok(true);
        }
        // A plane between the convex hulls, found in binary64 and then proved
        // with the rational direction and level it is rounded to.
        let room = 1e-8 * own.size().max(theirs.size());
        let least = |way: V| sub(own.farthest(scaled(way, -1.0)), theirs.farthest(way));
        let guess = sub(own.discs[0].0, theirs.discs[0].0);
        // Turned sections stand apart along an axis as often as across it, and
        // the walk is slow between two flat rings.
        let along = [own.axis, theirs.axis]
            .into_iter()
            .flatten()
            .flat_map(|axis| [axis, scaled(axis, -1.0)])
            .find(|way| dot(least(*way), *way) > room);
        let found = match along {
            Some(way) => Some(way),
            None => clear_of_origin(least, guess, |_, reach| reach > room).ok(),
        };
        if let Some(way) = found {
            const GRID: f64 = (1_u64 << 32) as f64;
            let way = way.map(|x| (x * GRID).round() / GRID);
            let level = f64::midpoint(
                dot(own.farthest(scaled(way, -1.0)), way),
                dot(theirs.farthest(way), way),
            );
            let real = |x: f64| Rational::from_f64_exact(x).map(Real::from);
            if let (Some(x), Some(y), Some(z), Some(level)) =
                (real(way[0]), real(way[1]), real(way[2]), real(level))
            {
                let way = Vector3::new(x, y, z);
                if self.beyond(&way, &level, dec)?
                    && other.beyond(&way.scaled(&Real::from_i64(-1)), &-&level, dec)?
                {
                    return Ok(true);
                }
            }
        }
        Ok(self.in_bore_of(other, dec)? || other.in_bore_of(self, dec)?)
    }

    /// Whether the set lies strictly on one side of a plane.
    pub fn clear_of_plane(&self, plane: &Plane, dec: &mut Decider) -> Result<bool, Refusal> {
        let level = plane.origin.minus(&Point3::origin()).dot(&plane.normal);
        Ok(self.beyond(&plane.normal, &level, dec)?
            || self.beyond(&plane.normal.scaled(&Real::from_i64(-1)), &-&level, dec)?)
    }

    /// Whether every point `p` of the set has `p . way > level`. A circle's
    /// least product is its centre's less `radius * |way across the axis|`.
    fn beyond(&self, way: &Vector3, level: &Real, dec: &mut Decider) -> Result<bool, Refusal> {
        let ahead = |p: &Point3| p.minus(&Point3::origin()).dot(way) - level.clone();
        match &self.outline {
            Outline::Points(points) => {
                for p in points {
                    if sign(&ahead(p), dec)? != Sign::Positive {
                        return Ok(false);
                    }
                }
            }
            Outline::Rims(axis, rims) => {
                let across_sq = way.norm_squared() - way.dot(axis).square() / axis.norm_squared();
                for (centre, radius_sq) in rims {
                    let ahead = ahead(centre);
                    if sign(&ahead, dec)? != Sign::Positive
                        || sign(&(ahead.square() - radius_sq * &across_sq), dec)? != Sign::Positive
                    {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }

    /// Whether the set lies strictly inside the cylinder that `outer` leaves
    /// free about its axis.
    fn in_bore_of(&self, outer: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let Some(Bore {
            foot,
            axis,
            radius_sq: bore_sq,
        }) = &outer.bore
        else {
            return Ok(false);
        };
        let axis_sq = axis.norm_squared();
        let off_axis_sq = |p: &Point3| p.minus(foot).cross(axis).norm_squared() / axis_sq.clone();
        match &self.outline {
            Outline::Points(points) => {
                for p in points {
                    if sign(&(bore_sq - &off_axis_sq(p)), dec)? != Sign::Positive {
                        return Ok(false);
                    }
                }
            }
            Outline::Rims(own, rims) => {
                if sign(&own.cross(axis).norm_squared(), dec)? != Sign::Zero {
                    return Ok(false);
                }
                for (centre, radius_sq) in rims {
                    // off + radius < bore, without a root:
                    // bore^2 + radius^2 - off^2 > 2 bore radius.
                    let spare = &(bore_sq + radius_sq) - &off_axis_sq(centre);
                    let product = &(bore_sq * radius_sq) * &Real::from_i64(4);
                    if sign(&(bore_sq - radius_sq), dec)? != Sign::Positive
                        || sign(&spare, dec)? != Sign::Positive
                        || sign(&(spare.square() - product), dec)? != Sign::Positive
                    {
                        return Ok(false);
                    }
                }
            }
        }
        Ok(true)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(x: &str, y: &str, z: &str) -> Point3 {
        let [x, y, z] = [x, y, z].map(|v| Real::from(Rational::parse(v).unwrap()));
        Point3::new(x, y, z)
    }
    fn way(x: i64, y: i64, z: i64) -> Vector3 {
        Vector3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
    }
    /// A washer from `inner` to `outer`, 2 thick about `centre`.
    fn washer(centre: [i64; 3], axis: [i64; 3], [inner, outer]: [&str; 2]) -> SweptRegion {
        let square = |v: &str| Real::from(Rational::parse(v).unwrap()).square();
        let axis = way(axis[0], axis[1], axis[2]);
        let middle = Point3::new(
            Real::from_i64(centre[0]),
            Real::from_i64(centre[1]),
            Real::from_i64(centre[2]),
        );
        let half = axis.unit();
        let mut dec = Decider::default();
        let rims = [-1, 1].into_iter().flat_map(|side| {
            let centre = middle.plus(&half.scaled(&Real::from_i64(side)));
            [inner, outer].map(|radius| (centre.clone(), square(radius)))
        });
        SweptRegion::ring(axis, rims.collect(), &mut dec).unwrap()
    }
    fn segment(a: Point3, b: Point3) -> SweptRegion {
        SweptRegion::hull(vec![a, b])
    }

    #[test]
    fn regions_are_apart_up_to_where_they_touch() {
        let mut dec = Decider::default();
        let ring = washer([0, 0, 0], [0, 0, 1], ["3", "5"]);
        let far = |x: &str| segment(at(x, "-50", "0"), at(x, "50", "0"));
        // Slanted by 3-4-5: the line 4x + 3y = 25 k is 5 k from the axis.
        let slanted = |k: &str| {
            let c = Real::from(Rational::parse(k).unwrap());
            let foot = Point3::origin().plus(&way(4, 3, 0).scaled(&c));
            segment(foot.plus(&way(-30, 40, 0)), foot.plus(&way(30, -40, 0)))
        };
        for (what, other, want) in [
            ("line outside", far("5.001"), true),
            ("line touching", far("5"), false),
            ("line across the ring", far("4"), false),
            ("slanted line outside", slanted("1.001"), true),
            ("slanted line touching", slanted("1"), false),
            (
                "segment in the bore",
                segment(at("-2", "-2", "0"), at("2", "2", "0")),
                true,
            ),
            (
                "segment leaving the bore",
                segment(at("0", "0", "0"), at("3", "0", "0")),
                false,
            ),
            ("above", washer([0, 0, 3], [0, 0, 1], ["3", "5"]), true),
            ("stacked", washer([0, 0, 2], [0, 0, 1], ["3", "5"]), false),
            (
                "beside, 3-4-5",
                washer([6, 8, 0], [0, 0, 1], ["1", "4.999"]),
                true,
            ),
            (
                "beside, touching",
                washer([6, 8, 0], [0, 0, 1], ["1", "5"]),
                false,
            ),
            (
                "nested off centre",
                washer([1, 0, 0], [0, 0, 1], ["1", "1.999"]),
                true,
            ),
            (
                "nested, touching",
                washer([1, 0, 0], [0, 0, -1], ["1", "2"]),
                false,
            ),
            (
                "square to it",
                washer([0, 7, 0], [0, 1, 0], ["1", "3"]),
                true,
            ),
            (
                "square to it, crossing",
                washer([0, 5, 0], [0, 1, 0], ["1", "3"]),
                false,
            ),
        ] {
            assert_eq!(ring.apart(&other, &mut dec).unwrap(), want, "{what}");
            assert_eq!(
                other.apart(&ring, &mut dec).unwrap(),
                want,
                "{what}, swapped"
            );
        }
    }

    #[test]
    fn wide_flat_rings_are_apart_across_a_thin_gap() {
        let mut dec = Decider::default();
        let ring = |z: &str| {
            let square = |r: i64| Real::from_i64(r * r);
            let rims = vec![(at("0", "0", z), square(6)), (at("0", "0", z), square(14))];
            SweptRegion::ring(way(0, 0, 1), rims, &mut Decider::default()).unwrap()
        };
        assert!(ring("0").apart(&ring("0.01"), &mut dec).unwrap());
        assert!(!ring("0").apart(&ring("0"), &mut dec).unwrap());
        // About an axis with no short unit vector.
        let tilted = |z: i64| {
            let axis = way(13, -5, 12);
            let foot = Point3::origin().plus(&axis.scaled(&Real::from_i64(z)));
            let rims = [6, 14].map(|r| (foot.clone(), Real::from_i64(r * r)));
            SweptRegion::ring(axis, rims.into(), &mut Decider::default()).unwrap()
        };
        assert!(tilted(0).apart(&tilted(1), &mut dec).unwrap());
    }

    #[test]
    fn a_ring_clears_a_plane_its_box_crosses() {
        let mut dec = Decider::default();
        let ring = washer([0, 0, 0], [0, 0, 1], ["3", "5"]);
        // 3x + 4y = 26 is 5.2 from the axis; the ring's box reaches 35.
        let plane = |c: i64| Plane {
            origin: Point3::origin()
                .plus(&way(3, 4, 0).scaled(&Real::from(Rational::from_ratio(c, 25).unwrap()))),
            normal: way(3, 4, 0),
            ref_dir: way(4, -3, 0),
        };
        assert!(ring.clear_of_plane(&plane(26), &mut dec).unwrap());
        assert!(ring.clear_of_plane(&plane(-26), &mut dec).unwrap());
        assert!(!ring.clear_of_plane(&plane(25), &mut dec).unwrap());
    }
}
