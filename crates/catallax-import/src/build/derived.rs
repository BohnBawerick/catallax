//! Corners and edges placed where the faces of a solid meet.
//!
//! The fit writes every number it can. What is left has none: the ellipse where
//! two pipes meet, or the corner where a flat cuts a cylinder beside its axis.
//! [`place`] takes each such edge as the one component of its two faces'
//! intersection within 1 nm of the written one, and each such corner as the one
//! point there where its edges and faces meet, and proves that every one lies on
//! all of them. See [`meeting`].

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;

use catallax_numbers::{Ball, Decider, Rational, Refusal};
use catallax_shapes::{Curve as GeomCurve, Ellipse, Line, Point3, Vector3};

mod meeting;

pub(super) use meeting::derive as place;

use super::{point, vector};
use crate::exact as rational;
use crate::{Curve, Face as StepFace, Vec3};

/// Bits of the distance enclosures.
const BITS: u32 = 128;

/// 1 nm in millimetres.
pub(super) fn gap() -> Rational {
    Rational::from_ratio(1, 1_000_000).expect("nonzero")
}

/// The rebuilt geometry of one solid.
#[derive(Debug)]
pub(crate) struct Derived {
    /// Exact positions by written position.
    pub points: BTreeMap<Vec3, Point3>,
    /// Carriers by face name that must stand in the model before their
    /// neighbour's edges do.
    pub surfaces: BTreeMap<String, catallax_shapes::Surface>,
    /// Exact lines by edge name, running the way the written lines run.
    pub curves: BTreeMap<String, GeomCurve>,
    /// Edges held as one component of their two faces' intersection, by edge
    /// name.
    pub sections: BTreeMap<String, Section>,
    /// Names of the faces with a rebuilt vertex or edge. Their written
    /// boundaries lie within 1 nm of the built ones, not on them.
    pub faces: BTreeSet<String>,
}

impl Derived {
    /// Whether this edge's written curve is replaced.
    pub(crate) fn replaces(&self, edge: &str) -> bool {
        self.curves.contains_key(edge) || self.sections.contains_key(edge)
    }
}

/// The component of two faces' intersection through one of its points. It runs
/// the way the intersection of the first face with the second does.
#[derive(Clone, Debug)]
pub(crate) struct Section {
    /// Names of the two faces.
    pub faces: [String; 2],
    /// A point of the component.
    pub witness: Point3,
}

/// A box grown by 1 nm on every side, for a face whose written boundary may
/// lie up to 1 nm from its built one.
pub(crate) fn widen([low, high]: [Vec3; 2]) -> [Vec3; 2] {
    let gap = gap();
    [
        low.map(|value| &value - &gap),
        high.map(|value| &value + &gap),
    ]
}

/// One solid's faces and what was placed for them.
type Kept = (Vec<StepFace>, Rc<Derived>);

thread_local! {
    static KEPT: RefCell<Vec<Kept>> = const { RefCell::new(Vec::new()) };
}

/// Builds and checks faces with what was placed for them until it is dropped.
pub(super) struct Placed(());

impl Drop for Placed {
    fn drop(&mut self) {
        let _ = KEPT.try_with(|kept| kept.borrow_mut().pop());
    }
}

pub(super) fn keep(faces: &[StepFace], derived: Derived) -> Placed {
    KEPT.with(|kept| {
        kept.borrow_mut().push((faces.to_vec(), Rc::new(derived)));
    });
    Placed(())
}

/// What was placed for these faces, while they are being built.
pub(crate) fn for_faces(faces: &[StepFace]) -> Option<Rc<Derived>> {
    KEPT.with(|kept| {
        kept.borrow()
            .iter()
            .rev()
            .find(|(seen, _)| seen.as_slice() == faces)
            .map(|(_, derived)| Rc::clone(derived))
    })
}

/// A written line, circle or ellipse as built geometry.
fn written_geometry(curve: &Curve) -> Option<GeomCurve> {
    Some(match curve {
        Curve::Line(origin, direction) => GeomCurve::Line(Line {
            origin: point(origin),
            dir: vector(direction),
        }),
        Curve::Circle(p, r) => GeomCurve::Circle(catallax_shapes::Circle {
            center: point(&p.origin),
            normal: vector(&p.axis),
            radius_sq: (r * r).into(),
            ref_dir: vector(&p.ref_dir),
        }),
        Curve::Ellipse(p, a, b) if a >= b => GeomCurve::Ellipse(Ellipse {
            center: point(&p.origin),
            normal: vector(&p.axis),
            major_dir: vector(&p.ref_dir),
            major_sq: (a * a).into(),
            minor_sq: (b * b).into(),
        }),
        Curve::Ellipse(p, a, b) => GeomCurve::Ellipse(Ellipse {
            center: point(&p.origin),
            normal: vector(&p.axis),
            major_dir: vector(&rational::cross(&p.axis, &p.ref_dir)),
            major_sq: (b * b).into(),
            minor_sq: (a * a).into(),
        }),
        _ => return None,
    })
}

/// How a written point lies against exact geometry, at 1 nm.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Near {
    Within,
    Beyond,
    Unknown,
}

fn near(squared: Option<Ball>) -> Near {
    let Some(squared) = squared else {
        return Near::Unknown;
    };
    let gap = gap();
    let limit = &gap * &gap;
    if squared.hi() < limit {
        Near::Within
    } else if squared.lo() > limit {
        Near::Beyond
    } else {
        Near::Unknown
    }
}

fn exact(p: &Vec3) -> [Ball; 3] {
    std::array::from_fn(|i| Ball::from_rational(&p[i], BITS))
}

fn enclose(p: &Point3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&p.x, BITS)?,
        dec.enclose_at(&p.y, BITS)?,
        dec.enclose_at(&p.z, BITS)?,
    ])
}

fn enclose_vector(v: &Vector3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&v.x, BITS)?,
        dec.enclose_at(&v.y, BITS)?,
        dec.enclose_at(&v.z, BITS)?,
    ])
}

fn minus(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    std::array::from_fn(|i| &a[i] - &b[i])
}

fn dot(a: &[Ball; 3], b: &[Ball; 3]) -> Ball {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

fn cross(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

/// The square root of an enclosure, with any part below zero dropped.
fn root(value: &Ball) -> Option<Ball> {
    let high = value.hi();
    if high.sign() == catallax_numbers::Sign::Negative {
        return None;
    }
    let low = value.lo().max(Rational::zero());
    Ball::from_rational(&low, BITS)
        .hull(&Ball::from_rational(&high, BITS))
        .sqrt()
}

fn near_point(q: &Point3, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    let d = minus(&enclose(q, dec)?, &exact(p));
    Ok(near(Some(dot(&d, &d))))
}

/// The written point against an exact line, circle or ellipse. Other curves
/// are unknown.
fn near_curve(curve: &GeomCurve, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    match curve {
        GeomCurve::Line(line) => {
            let w = minus(&exact(p), &enclose(&line.origin, dec)?);
            let d = enclose_vector(&line.dir, dec)?;
            let c = cross(&w, &d);
            Ok(near(dot(&c, &c).checked_div(&dot(&d, &d))))
        }
        GeomCurve::Circle(circle) => {
            let w = minus(&exact(p), &enclose(&circle.center, dec)?);
            let n = enclose_vector(&circle.normal, dec)?;
            let Some(height) = dot(&w, &n).square().checked_div(&dot(&n, &n)) else {
                return Ok(Near::Unknown);
            };
            let spread = &dot(&w, &w) - &height;
            let radius = dec.enclose_at(&circle.radius_sq, BITS)?;
            let (Some(spread), Some(radius)) = (root(&spread), root(&radius)) else {
                return Ok(Near::Unknown);
            };
            Ok(near(Some(&height + &(&spread - &radius).square())))
        }
        GeomCurve::Ellipse(ellipse) => near_ellipse(ellipse, p, dec),
        _ => Ok(Near::Unknown),
    }
}

/// The written point against an exact ellipse. With x and y its coordinates
/// along the semi-axes a and b, h its height off the plane, and
/// F = x²/a² + y²/b² - 1: from below, the distance is at least h, and a point
/// of the ellipse within 1 nm in the plane would bound |F| by the largest
/// gradient of F on the segment to it, 2 (r + 1 nm) / b², where r is the
/// point's distance from the centre in the plane and b the smaller axis. From
/// above, the point of the ellipse on the ray through (x, y) bounds it.
fn near_ellipse(ellipse: &Ellipse, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    let w = minus(&exact(p), &enclose(&ellipse.center, dec)?);
    let n = enclose_vector(&ellipse.normal, dec)?;
    let major = enclose_vector(&ellipse.major_dir, dec)?;
    let minor = cross(&n, &major);
    let unit = |v: &[Ball; 3]| root(&dot(v, v));
    let (Some(n_len), Some(major_len), Some(minor_len)) = (unit(&n), unit(&major), unit(&minor))
    else {
        return Ok(Near::Unknown);
    };
    let (Some(height), Some(x), Some(y)) = (
        dot(&w, &n).checked_div(&n_len),
        dot(&w, &major).checked_div(&major_len),
        dot(&w, &minor).checked_div(&minor_len),
    ) else {
        return Ok(Near::Unknown);
    };
    if near(Some(height.square())) == Near::Beyond {
        return Ok(Near::Beyond);
    }
    let (Some(a), Some(b)) = (
        root(&dec.enclose_at(&ellipse.major_sq, BITS)?),
        root(&dec.enclose_at(&ellipse.minor_sq, BITS)?),
    ) else {
        return Ok(Near::Unknown);
    };
    let (Some(u), Some(v)) = (x.checked_div(&a), y.checked_div(&b)) else {
        return Ok(Near::Unknown);
    };
    let level = &(&u.square() + &v.square()) - &Ball::from_rational(&Rational::one(), BITS);
    // The smallest |F| can be.
    let least = if level.lo().sign() == catallax_numbers::Sign::Positive {
        level.lo()
    } else if level.hi().sign() == catallax_numbers::Sign::Negative {
        -level.hi()
    } else {
        Rational::zero()
    };
    let gap = Ball::from_rational(&gap(), BITS);
    let small = if b.hi() <= a.lo() {
        b.clone()
    } else {
        a.hull(&b)
    };
    let Some(spread) = root(&(&x.square() + &y.square())) else {
        return Ok(Near::Unknown);
    };
    let twice = Ball::from_rational(&Rational::from_i64(2), BITS);
    if (&(&spread + &gap) * &twice)
        .checked_div(&small.square())
        .is_some_and(|slope| least > (&slope * &gap).hi())
    {
        return Ok(Near::Beyond);
    }
    // The point of the ellipse on the ray through (x, y).
    let Some(length) = root(&(&u.square() + &v.square())) else {
        return Ok(Near::Unknown);
    };
    let (Some(cos), Some(sin)) = (u.checked_div(&length), v.checked_div(&length)) else {
        return Ok(Near::Unknown);
    };
    let along = [&x - &(&a * &cos), &y - &(&b * &sin)];
    Ok(
        match near(Some(
            &height.square() + &(&along[0].square() + &along[1].square()),
        )) {
            Near::Within => Near::Within,
            _ => Near::Unknown,
        },
    )
}

#[cfg(test)]
mod tests {
    use catallax_numbers::{Outcome, Real};

    use super::*;

    fn faces(text: &str) -> Vec<StepFace> {
        crate::read_step(text.as_bytes())
            .unwrap()
            .solids
            .remove(0)
            .faces
    }

    /// A radius 10 bar with a recess whose floor is 7 mm from the axis, as the
    /// exact writer writes it: the floor meets the bar at x = +-sqrt(51). The bar
    /// and the floor fit, so neither moves.
    #[test]
    fn a_floor_with_irrational_corners_is_placed_on_the_written_surfaces() {
        let faces = faces(include_str!(
            "../../tests/fixtures/rounded/bar-recess-irrational-floor.step"
        ));
        assert!(crate::build::fit::stands(&faces));
        let mut dec = Decider::default();
        let derived = place(&faces, &mut dec)
            .unwrap()
            .expect("the floor's corners have a place");
        assert_eq!(derived.points.len(), 4);
        for (written, exact) in &derived.points {
            assert_eq!(near_point(exact, written, &dec).unwrap(), Near::Within);
            let radius = &(&exact.x * &exact.x) + &(&exact.y * &exact.y);
            assert!(matches!(
                dec.sign(&(&radius - &Real::from_i64(100))),
                Outcome::ProvenCoincident(_)
            ));
        }
        assert!(for_faces(&faces).is_none());
        let kept = keep(&faces, derived);
        assert!(for_faces(&faces).is_some());
        drop(kept);
        assert!(for_faces(&faces).is_none());
    }

    /// The mitre where rounds of radius 2 on two edges of a block's top meet,
    /// in the plane x - 33 = y - 23: semi-axes 2√2 along (1, 1, 0) and 2
    /// along z.
    #[test]
    fn a_written_point_is_measured_against_an_exact_ellipse() {
        let int = |v: i64| Real::from_i64(v);
        let mitre = GeomCurve::Ellipse(Ellipse {
            center: Point3::new(int(33), int(23), int(23)),
            normal: Vector3::new(int(1), int(-1), int(0)),
            major_dir: Vector3::new(int(1), int(1), int(0)),
            major_sq: int(8),
            minor_sq: int(4),
        });
        let near = |p: [&str; 3]| {
            let p = p.map(|c| Rational::parse(c).unwrap());
            near_curve(&mitre, &p, &Decider::default()).unwrap()
        };
        // The ends of the arc, and its middle as the writer rounds it.
        assert_eq!(near(["35", "25", "23"]), Near::Within);
        assert_eq!(near(["33", "23", "25"]), Near::Within);
        let middle = "24.4142135623730951";
        assert_eq!(near(["34.4142135623730951", middle, middle]), Near::Within);
        // 0.1 nm off is within; 10 nm across the curve or off its plane is not.
        assert_eq!(near(["33", "23", "25.0000001"]), Near::Within);
        assert_eq!(near(["33", "23", "25.00001"]), Near::Beyond);
        assert_eq!(near(["33.00001", "23", "25"]), Near::Beyond);
        assert_eq!(near(["33", "23", "23"]), Near::Beyond);
    }
}
