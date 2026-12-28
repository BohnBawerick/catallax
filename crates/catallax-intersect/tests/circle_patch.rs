//! Circles in a plane along a straight swept patch.
use catallax_intersect::{Contact, CurveSurface, intersect_curve_surface};
use catallax_numbers::{Decider, Outcome, Real, StrictSign};
use catallax_shapes::{BSplineSurface, Circle, Curve, GeomStore, RationalPatch, Surface, Vector3};

#[allow(dead_code)]
mod patch_fixtures;
use patch_fixtures::{p, r};

/// The roof `z = 2 - (x - 2)^2 / 2` over `0 <= x, y <= 4`: quadratic in x
/// with control heights 0, 4 and 0, straight in y.
fn roof(dec: &mut Decider) -> RationalPatch {
    let mut controls = Vec::new();
    for (x, z) in [("0", "0"), ("2", "4"), ("4", "0")] {
        for y in ["0", "4"] {
            controls.push(p(x, y, z));
        }
    }
    let carrier = BSplineSurface::new(
        [2, 1],
        [
            ["0", "0", "0", "1", "1", "1"].map(r).to_vec(),
            ["0", "0", "1", "1"].map(r).to_vec(),
        ],
        [3, 2],
        controls,
        vec![Real::one(); 6],
        dec,
    )
    .unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

/// The circle about `(2, 2, height)` in its level plane, from its seam at
/// `+x`.
fn meet(height: &str, radius_sq: i64) -> (GeomStore, Result<CurveSurface, String>, Decider) {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let patch = roof(&mut dec);
    let surface = geom.add_surface(Surface::BSpline(patch.into()));
    let circle = geom.add_curve(Curve::Circle(Circle {
        center: p("2", "2", height),
        normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
        radius_sq: Real::from_i64(radius_sq),
        ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
    }));
    let answer = intersect_curve_surface(&mut geom, circle, surface, &mut dec).map(|answer| {
        assert!(answer.is_exact());
        answer.value
    });
    (
        geom,
        answer.map_err(|refusal| refusal.code.to_string()),
        dec,
    )
}

fn zero(value: &Real, dec: &mut Decider) -> bool {
    dec.sign(value).is_coincident()
}

fn positive(value: &Real, dec: &mut Decider) -> bool {
    matches!(dec.sign(value), Outcome::Proven(StrictSign::Positive))
}

/// At height 3/2 the roof is the two lines `x = 1` and `x = 3`, which
/// the circle of radius 2 crosses at `y = 2 +- sqrt 3`: angles 60, 120,
/// 240 and 300 degrees from the seam.
#[test]
fn a_level_circle_crosses_the_roof_at_four_exact_points_in_order() {
    let (geom, answer, mut dec) = meet("3/2", 4);
    let CurveSurface::Meets(hits) = answer.unwrap() else {
        panic!("the circle crosses the roof");
    };
    assert_eq!(hits.len(), 4);
    let int = Real::from_i64;
    for (hit, (x, above)) in hits
        .iter()
        .zip([(3, true), (1, true), (1, false), (3, false)])
    {
        assert_eq!(hit.contact, Contact::Crossing);
        let at = geom.position(hit.point);
        assert!(zero(&(&at.x - &int(x)), &mut dec));
        assert!(zero(&(&at.z - &Real::from(r("3/2"))), &mut dec));
        let y = &at.y - &int(2);
        assert!(zero(&(&(&y * &y) - &int(3)), &mut dec));
        assert_eq!(positive(&y, &mut dec), above);
    }
}

/// The circle of radius 1 touches both lines, at its seam and half a turn on.
#[test]
fn a_circle_touching_the_roof_is_told_from_a_crossing() {
    let (geom, answer, mut dec) = meet("3/2", 1);
    let CurveSurface::Meets(hits) = answer.unwrap() else {
        panic!("the circle touches the roof");
    };
    assert_eq!(hits.len(), 2);
    for (hit, x) in hits.iter().zip([3, 1]) {
        assert_eq!(hit.contact, Contact::Tangent);
        let at = geom.position(hit.point);
        assert!(zero(&(&at.x - &Real::from_i64(x)), &mut dec));
        assert!(zero(&(&at.y - &Real::from_i64(2)), &mut dec));
    }
}

/// Above the roof's top at height 2.
#[test]
fn a_circle_above_the_roof_misses_it() {
    let (_, answer, _) = meet("3", 1);
    assert_eq!(answer.unwrap(), CurveSurface::Disjoint);
}
