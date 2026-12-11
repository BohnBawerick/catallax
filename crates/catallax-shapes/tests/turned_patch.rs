//! A profile turned about an axis gives up its point preimages one
//! parameter at a time, without a two-parameter elimination.

use catallax_numbers::{Decider, Outcome, Rational, Real, with_operation_budget};
use catallax_shapes::{BSplineSurface, Point3, RationalPatch};

fn q(n: i64, d: i64) -> Real {
    Rational::from_ratio(n, d).unwrap().into()
}

/// An arc of a circular section, turned through an angle with rational sine
/// and cosine about the z axis and raised as it turns.
fn turned(dec: &mut Decider) -> RationalPatch {
    // Cosine, sine and weight of the turn's three controls, and their rise.
    let turn = [
        (q(1, 1), q(0, 1), q(1, 1), q(0, 1)),
        (q(1, 1), q(3, 4), q(4, 5), q(1, 10)),
        (q(7, 25), q(24, 25), q(1, 1), q(1, 5)),
    ];
    // Radius, height and weight of the section's three controls.
    let section = [
        (q(4, 1), q(0, 1), q(1, 1)),
        (q(4, 1), q(3, 4), q(4, 5)),
        (q(82, 25), q(24, 25), q(1, 1)),
    ];
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for (cosine, sine, along, rise) in &turn {
        for (radius, height, across) in &section {
            controls.push(Point3::new(radius * cosine, radius * sine, height + rise));
            weights.push(along * across);
        }
    }
    let knots = || [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
    let carrier =
        BSplineSurface::new([2, 2], [knots(), knots()], [3, 3], controls, weights, dec).unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

fn same(a: &Real, b: &Real, dec: &mut Decider) -> bool {
    matches!(dec.sign(&(a - b)), Outcome::ProvenCoincident(_))
}

#[test]
fn a_turned_profile_patch_finds_its_own_points_and_misses_others() {
    let (answer, work) = with_operation_budget(20_000_000, || {
        let mut dec = Decider::default();
        let patch = turned(&mut dec);
        let at = [q(1, 3), q(1, 4)];
        let point = patch.point_at(&at, &mut dec).unwrap();
        let found = patch
            .parameters_at(&point, &mut dec)
            .unwrap()
            .expect("the patch holds its own point");
        assert!(same(&found[0], &at[0], &mut dec) && same(&found[1], &at[1], &mut dec));
        let off = Point3::new(point.x.clone(), point.y.clone(), &point.z + &q(1, 7));
        patch.parameters_at(&off, &mut dec).unwrap()
    });
    assert!(!work.exhausted, "{work:?}");
    assert!(answer.is_none());
}
