//! Finite spline section geometry and pair orientation.

use catallax_intersect::{Component, Contact, SurfacePair, intersect_surfaces};
use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{BezierExtrusion, Curve, GeomStore, Plane, RPoint3, RVector3, Surface};

fn p(x: i64, y: i64, z: i64) -> RPoint3 {
    RPoint3::new(x.into(), y.into(), z.into())
}
fn v(x: i64, y: i64, z: i64) -> RVector3 {
    RVector3::new(x.into(), y.into(), z.into())
}

#[test]
fn normal_sections_keep_exact_controls_and_reverse_with_pair_order() {
    for height in [-2, 2] {
        for sign in [-1, 1] {
            for swap in [false, true] {
                for z in [-3, -2, -1, 0, 1, 2, 3] {
                    let mut dec = Decider::default();
                    let support = BezierExtrusion::new(
                        vec![p(0, 0, 0), p(0, 4, 0), p(4, 4, 0), p(4, 0, 0)],
                        v(0, 0, height),
                        &mut dec,
                    )
                    .unwrap();
                    let mut geom = GeomStore::new();
                    let wall = geom.add_surface(Surface::BSpline(support.into()));
                    let plane = geom.add_surface(Surface::Plane(
                        Plane::new(
                            p(0, 0, z).to_real(),
                            v(0, 0, sign).to_real(),
                            v(1, 0, 0).to_real(),
                            &mut dec,
                        )
                        .unwrap(),
                    ));
                    let (a, b) = if swap { (wall, plane) } else { (plane, wall) };
                    let answer = intersect_surfaces(&mut geom, a, b, &mut dec).unwrap();
                    assert!(answer.marks.is_empty());
                    if z < height.min(0) || z > height.max(0) {
                        assert_eq!(answer.value, SurfacePair::Disjoint);
                        continue;
                    }
                    let SurfacePair::Meets(parts) = answer.value else {
                        panic!("section expected")
                    };
                    let [
                        Component::Curve {
                            curve,
                            contact: Contact::Crossing,
                            singular,
                        },
                    ] = parts.as_slice()
                    else {
                        panic!("one transverse curve expected")
                    };
                    assert!(singular.is_empty());
                    let Curve::BSpline(curve) = geom.curve(*curve) else {
                        panic!("polynomial section expected")
                    };
                    let reverse = (sign * height < 0) != swap;
                    let expected = if reverse { p(4, 0, z) } else { p(0, 0, z) };
                    let first = curve.point_at(&Rational::zero().into(), &mut dec).unwrap();
                    assert!(
                        dec.sign(&first.minus(&expected.to_real()).norm_squared())
                            .is_coincident()
                    );
                    for point in curve.controls() {
                        assert!(dec.sign(&(&point.z - &z.into())).is_coincident());
                    }
                }
            }
        }
    }
}

#[test]
fn oblique_sections_keep_a_named_refusal() {
    let mut dec = Decider::default();
    let support = BezierExtrusion::new(
        vec![p(0, 0, 0), p(2, 4, 0), p(4, 0, 0)],
        v(0, 0, 2),
        &mut dec,
    )
    .unwrap();
    let mut geom = GeomStore::new();
    let wall = geom.add_surface(Surface::BSpline(support.into()));
    let plane = geom.add_surface(Surface::Plane(
        Plane::new(
            p(0, 0, 0).to_real(),
            v(1, 0, 1).to_real(),
            v(0, 1, 0).to_real(),
            &mut dec,
        )
        .unwrap(),
    ));
    assert_eq!(
        intersect_surfaces(&mut geom, plane, wall, &mut dec)
            .unwrap_err()
            .code,
        "intersect.bezier-plane-oblique"
    );
}

#[test]
fn strict_corner_coefficients_exclude_a_plane_touching_only_the_control_hull() {
    for y in [-4, 4] {
        let mut dec = Decider::default();
        let support = BezierExtrusion::new(
            vec![p(0, 0, 0), p(0, 4, 0), p(4, 4, 0), p(4, 0, 0)],
            v(0, 0, 2),
            &mut dec,
        )
        .unwrap();
        let mut geom = GeomStore::new();
        let wall = geom.add_surface(Surface::BSpline(support.into()));
        let plane = geom.add_surface(Surface::Plane(
            Plane::new(
                p(0, y, 0).to_real(),
                v(0, 1, 0).to_real(),
                v(1, 0, 0).to_real(),
                &mut dec,
            )
            .unwrap(),
        ));
        assert_eq!(
            intersect_surfaces(&mut geom, plane, wall, &mut dec)
                .unwrap()
                .value,
            SurfacePair::Disjoint
        );
    }
}

#[test]
fn subdivision_separates_a_plane_crossing_only_the_original_control_hull() {
    let mut dec = Decider::default();
    let support = BezierExtrusion::new(
        vec![p(0, 0, 0), p(0, 4, 0), p(4, 4, 0), p(4, 0, 0)],
        v(0, 0, 2),
        &mut dec,
    )
    .unwrap();
    let mut geom = GeomStore::new();
    let wall = geom.add_surface(Surface::BSpline(support.into()));
    let origin = RPoint3::new(0.into(), Rational::parse("7/2").unwrap(), 0.into());
    for normal in [v(0, 1, 0), v(0, -1, 0)] {
        let plane = geom.add_surface(Surface::Plane(
            Plane::new(
                origin.to_real(),
                normal.to_real(),
                v(1, 0, 0).to_real(),
                &mut dec,
            )
            .unwrap(),
        ));
        for (a, b) in [(wall, plane), (plane, wall)] {
            let answer = intersect_surfaces(&mut geom, a, b, &mut dec).unwrap();
            assert!(answer.marks.is_empty());
            assert_eq!(answer.value, SurfacePair::Disjoint);
        }
    }
    assert_eq!(dec.stats().coincident_separation, 0);
}

#[test]
fn subdivision_checks_both_axial_rows_and_answers_planes_that_hold_the_generators() {
    let mut dec = Decider::default();
    let support = BezierExtrusion::new(
        vec![p(0, 0, 0), p(0, 4, 0), p(4, 4, 0), p(4, 0, 0)],
        v(0, 0, 2),
        &mut dec,
    )
    .unwrap();
    let mut geom = GeomStore::new();
    let wall = geom.add_surface(Surface::BSpline(support.into()));
    // The profile is (4 t^2 (3 - 2 t), 12 t (1 - t)). A plane y = h holds the
    // generators at the roots of 12 t (1 - t) = h: one double root t = 1/2
    // for h = 3, and t = 1/2 -+ sqrt(1/24) for h = 5/2.
    let profile_x = |t: &Real| {
        let square = t * t;
        &(&square * &Real::from_i64(12)) - &(&(&square * t) * &Real::from_i64(8))
    };
    let half = Real::from_rational(Rational::from_ratio(1, 2).unwrap());
    let offset = Real::from_rational(Rational::from_ratio(1, 24).unwrap()).sqrt();
    let cases = [
        ("11/2", v(0, 1, 1), Vec::new(), Contact::Crossing),
        ("3", v(0, 1, 0), vec![half.clone()], Contact::Tangent),
        (
            "5/2",
            v(0, 1, 0),
            vec![&half - &offset, &half + &offset],
            Contact::Crossing,
        ),
    ];
    for (height, normal, roots, expected) in cases {
        let origin = RPoint3::new(0.into(), Rational::parse(height).unwrap(), 0.into());
        let plane = geom.add_surface(Surface::Plane(
            Plane::new(
                origin.to_real(),
                normal.to_real(),
                v(1, 0, 0).to_real(),
                &mut dec,
            )
            .unwrap(),
        ));
        let answer = intersect_surfaces(&mut geom, plane, wall, &mut dec).unwrap();
        assert!(answer.marks.is_empty());
        if roots.is_empty() {
            assert_eq!(answer.value, SurfacePair::Disjoint);
            continue;
        }
        let SurfacePair::Meets(parts) = answer.value else {
            panic!("generators expected")
        };
        assert_eq!(parts.len(), roots.len());
        let height = Real::from_rational(Rational::parse(height).unwrap());
        let mut matched = vec![false; roots.len()];
        for part in &parts {
            let Component::Curve {
                curve,
                contact,
                singular,
            } = part
            else {
                panic!("a generator line expected")
            };
            assert_eq!(contact, &expected);
            assert!(singular.is_empty());
            let Curve::Line(line) = geom.curve(*curve) else {
                panic!("a generator line expected")
            };
            let zero = |value: &Real, dec: &mut Decider| dec.sign(value).is_coincident();
            assert!(zero(&line.dir.x, &mut dec) && zero(&line.dir.y, &mut dec));
            assert!(!zero(&line.dir.z, &mut dec));
            assert!(zero(&(&line.origin.y - &height), &mut dec));
            assert!(zero(&line.origin.z, &mut dec));
            // The witness: the profile's own x at the root found by hand.
            let index = roots
                .iter()
                .position(|root| zero(&(&line.origin.x - &profile_x(root)), &mut dec))
                .expect("a generator at a root of the profile");
            assert!(!matched[index]);
            matched[index] = true;
        }
    }
    assert_eq!(dec.stats().coincident_separation, 0);
}
