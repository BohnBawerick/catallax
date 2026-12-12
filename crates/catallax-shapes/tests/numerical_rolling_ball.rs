//! Independent native-support rolling-ball geometry, under the request work cap.

use catallax_numbers::{Ball, Decider, Rational, Real, with_operation_budget};
use catallax_shapes::{
    BSplineCurve, Cone, Cylinder, NumericalFilletSpine, NumericalFilletSupport, Plane, Point3,
    Surface, Vector3,
};

fn point(x: i64, y: i64, z: i64) -> Point3 {
    Point3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
}

fn axis(x: i64, y: i64, z: i64) -> Vector3 {
    Vector3::new(Real::from_i64(x), Real::from_i64(y), Real::from_i64(z))
}

fn quarter_circle(height: i64, dec: &mut Decider) -> BSplineCurve {
    BSplineCurve::new(
        2,
        [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec(),
        vec![
            point(4, 0, height),
            point(4, 4, height),
            point(0, 4, height),
        ],
        vec![
            Real::one(),
            Real::from_rational(Rational::from_ratio(1, 2).unwrap()).sqrt(),
            Real::one(),
        ],
        dec,
    )
    .unwrap()
}

fn check_walk(
    build_surface: impl FnOnce(&mut Decider) -> Surface,
    height: i64,
    expected_radius: Real,
    seed: [[Rational; 2]; 2],
) {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let curved = build_surface(&mut dec);
        let plane = Surface::Plane(
            Plane::new(point(0, 0, height), axis(0, 0, 1), axis(1, 0, 0), &mut dec).unwrap(),
        );
        let surfaces = [plane, curved];
        let supports = surfaces.clone().map(|surface| {
            NumericalFilletSupport::new(surface, Rational::from_i64(-1), &mut dec).unwrap()
        });
        let tolerance = Rational::parse("0.0000001").unwrap();
        let walk = NumericalFilletSpine::walk(
            supports,
            quarter_circle(height, &mut dec),
            [Rational::zero(), Rational::one()],
            seed,
            tolerance.clone(),
            &mut dec,
        )
        .unwrap();
        let radius = dec.enclose_at(&expected_radius, 128).unwrap();
        let target_square = radius.square();
        for node in walk.nodes() {
            let centre = node
                .centre
                .each_ref()
                .map(|value| Ball::from_rational(value, 128));
            let radial_square = &centre[0].square() + &centre[1].square();
            let radial_error = &radial_square - &target_square;
            assert!(
                radial_error.lo().abs().max(radial_error.hi().abs())
                    <= &tolerance * &Rational::from_i64(8)
            );
            assert!((&node.centre[2] - &Rational::from_i64(height - 1)).abs() <= tolerance);
            for (surface, uv) in surfaces.iter().zip(&node.parameters) {
                let uv = uv.each_ref().map(|value| Ball::from_rational(value, 128));
                let contact = surface.evaluate(&uv[0], &uv[1], &dec).unwrap();
                let radius_square = (0..3)
                    .fold(Ball::from_rational(&Rational::zero(), 128), |sum, i| {
                        sum + (&contact[i] - &centre[i]).square()
                    });
                let error = &radius_square - &Ball::from_rational(&Rational::one(), 128);
                assert!(
                    error.lo().abs().max(error.hi().abs()) <= &tolerance * &Rational::from_i64(4)
                );
            }
        }
        let first = &walk.nodes().first().unwrap().centre;
        let last = &walk.nodes().last().unwrap().centre;
        assert!((&first[0] - &radius.mid()).abs() <= tolerance);
        assert!(first[1].abs() <= tolerance);
        assert!(last[0].abs() <= tolerance);
        assert!((&last[1] - &radius.mid()).abs() <= tolerance);
        println!("rolling-ball stations={}", walk.nodes().len());
    });
    assert!(!work.exhausted, "{work:?}");
    println!("rolling-ball request {work:?}");
}

#[test]
fn morphing_sections_require_an_open_strip_with_a_corner_run() {
    use catallax_shapes::{
        NumericalCornerRun, NumericalFilletSection, NumericalRadiusLaw, NumericalSplineFillet,
    };
    let mut dec = Decider::default();
    let one = Rational::one();
    let zero = Rational::zero();
    let guide = BSplineCurve::new(
        1,
        vec![zero.clone(), zero.clone(), one.clone(), one.clone()],
        vec![point(0, 0, 0), point(0, 0, 6)],
        vec![Real::one(); 2],
        &mut dec,
    )
    .unwrap();
    let run = NumericalCornerRun {
        corner: one.clone(),
        flat: Rational::from_i64(2),
        setback: Rational::from_i64(3),
    };
    let linear = NumericalRadiusLaw::linear(&guide, [&one, &one], &mut dec).unwrap();
    let corner = |dec: &mut Decider| {
        Some(NumericalRadiusLaw::into_corner(&guide, &one, 0, &run, dec).unwrap())
    };
    let walk = |curve: &BSplineCurve, law, [lo, hi]: [&str; 2], dec: &mut Decider| {
        let supports = [
            (axis(1, 0, 0), axis(0, 1, 0)),
            (axis(0, 1, 0), axis(1, 0, 0)),
        ]
        .map(|(n, r)| {
            let plane = Plane::new(point(0, 0, 0), n, r, dec).unwrap();
            NumericalFilletSupport::new(Surface::Plane(plane), Rational::from_i64(-1), dec).unwrap()
        });
        let range = [lo, hi].map(|s| Rational::parse(s).unwrap());
        let z = &range[0] * &Rational::from_i64(6);
        let seed = [[-&one, z.clone()], [-&one, -&z]];
        let tol = Rational::parse("1e-6").unwrap();
        match law {
            None => NumericalFilletSpine::walk(supports, curve.clone(), range, seed, tol, dec),
            Some(law) => NumericalFilletSpine::walk_with_law(
                supports,
                curve.clone(),
                range,
                seed,
                tol,
                law,
                dec,
            ),
        }
    };
    for (law, closed, lo, hi) in [
        (None, false, "0", "1"),
        (Some(linear), false, "0", "1"),
        (corner(&mut dec), true, "0", "1"),
        (corner(&mut dec), false, "3/4", "1"), // wholly past the setback
        (corner(&mut dec), false, "1/4", "1"), // misses the patch start
        (corner(&mut dec), false, "0", "3/8"), // misses the end of the run
    ] {
        let spine = walk(&guide, law, [lo, hi], &mut dec).unwrap();
        let result = if closed {
            NumericalSplineFillet::fit_closed_section(
                spine,
                &NumericalFilletSection::IntoCorner,
                &mut dec,
            )
        } else {
            NumericalSplineFillet::fit_section(spine, &NumericalFilletSection::IntoCorner, &mut dec)
        };
        let refusal = result.unwrap_err();
        assert!(
            refusal.detail.contains("an open strip with a corner run"),
            "{refusal:?}"
        );
    }

    for section in [
        NumericalFilletSection::Circular,
        NumericalFilletSection::Curvature {
            fullness: one.clone(),
        },
    ] {
        let spine = walk(&guide, corner(&mut dec), ["0", "1"], &mut dec).unwrap();
        let refusal = NumericalSplineFillet::fit_section(spine, &section, &mut dec).unwrap_err();
        assert!(
            refusal.detail.contains("a corner run requires"),
            "{refusal:?}"
        );
    }
    // The open fitting entry point must not hide a closed walk.
    let circle = BSplineCurve::new(
        2,
        [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4]
            .map(Rational::from_i64)
            .to_vec(),
        [
            (4, 0),
            (4, 4),
            (0, 4),
            (-4, 4),
            (-4, 0),
            (-4, -4),
            (0, -4),
            (4, -4),
            (4, 0),
        ]
        .map(|(x, y)| point(x, y, 0))
        .to_vec(),
        (0..9)
            .map(|i| {
                if i % 2 == 0 {
                    Real::one()
                } else {
                    Real::from_rational(Rational::from_ratio(1, 2).unwrap()).sqrt()
                }
            })
            .collect(),
        &mut dec,
    )
    .unwrap();
    let supports = [
        Surface::Plane(Plane::new(point(0, 0, 0), axis(0, 0, 1), axis(1, 0, 0), &mut dec).unwrap()),
        Surface::Cylinder(
            Cylinder::new(
                point(0, 0, 0),
                axis(0, 0, 1),
                Real::from_i64(4),
                axis(1, 0, 0),
                &mut dec,
            )
            .unwrap(),
        ),
    ]
    .map(|s| NumericalFilletSupport::new(s, -&one, &mut dec).unwrap());
    let law = NumericalRadiusLaw::into_corner(&circle, &one, 0, &run, &mut dec).unwrap();
    let closed = NumericalFilletSpine::walk_with_law(
        supports,
        circle,
        [zero.clone(), Rational::from_i64(4)],
        [[Rational::from_i64(3), zero.clone()], [zero, -&one]],
        Rational::parse("1e-6").unwrap(),
        law,
        &mut dec,
    )
    .unwrap();
    let refusal =
        NumericalSplineFillet::fit_section(closed, &NumericalFilletSection::IntoCorner, &mut dec)
            .unwrap_err();
    assert!(refusal.detail.contains("an open strip"), "{refusal:?}");
    let longer = BSplineCurve::new(
        1,
        guide.knots().to_vec(),
        vec![point(0, 0, 0), point(0, 0, 12)],
        vec![Real::one(); 2],
        &mut dec,
    )
    .unwrap();
    let law = corner(&mut dec);
    let Err(refusal) = walk(&longer, law, ["0", "1"], &mut dec) else {
        panic!("a corner run measured on the shorter guide must refuse");
    };
    assert_eq!(refusal.code, "fillet.numerical-spine");
    assert_eq!(
        refusal.detail,
        "a corner run must use the guide it was measured on"
    );

    let law = corner(&mut dec);
    let spine = walk(&guide, law, ["0", "1"], &mut dec).unwrap();
    NumericalSplineFillet::fit_section(spine, &NumericalFilletSection::IntoCorner, &mut dec)
        .unwrap();
}

#[test]
fn tangent_wall_crosses_the_circular_part_of_a_curved_corner_strip() {
    use catallax_shapes::{
        NumericalCornerRun, NumericalFilletSection, NumericalRadiusLaw, NumericalSplineFillet,
    };

    let mut dec = Decider::default();
    let cylinder = |x, radius, dec: &mut Decider| {
        Cylinder::new(
            point(x, 0, 0),
            axis(0, 0, 1),
            Real::from_i64(radius),
            axis(1, 0, 0),
            dec,
        )
        .unwrap()
    };
    let supports = [
        Surface::Plane(Plane::new(point(0, 0, 0), axis(0, 0, 1), axis(1, 0, 0), &mut dec).unwrap()),
        Surface::Cylinder(cylinder(0, 4, &mut dec)),
    ]
    .map(|surface| NumericalFilletSupport::new(surface, Rational::from_i64(-1), &mut dec).unwrap());
    let guide = quarter_circle(0, &mut dec);
    let run = NumericalCornerRun {
        corner: Rational::one(),
        flat: Rational::from_ratio(3, 2).unwrap(),
        setback: Rational::from_i64(2),
    };
    let law = NumericalRadiusLaw::into_corner(&guide, &Rational::one(), 1, &run, &mut dec).unwrap();
    let tolerance = Rational::parse("1e-6").unwrap();
    let zero = Rational::zero();
    let spine = NumericalFilletSpine::walk_with_law(
        supports,
        guide,
        [Rational::from_ratio(-1, 7).unwrap(), Rational::one()],
        [
            [Rational::from_i64(3), Rational::from_ratio(-3, 5).unwrap()],
            [Rational::from_ratio(-1, 5).unwrap(), Rational::from_i64(-1)],
        ],
        tolerance.clone(),
        law,
        &mut dec,
    )
    .unwrap();
    let strip =
        NumericalSplineFillet::fit_section(spine, &NumericalFilletSection::IntoCorner, &mut dec)
            .unwrap();
    let cut = strip
        .tangent_cylinder_cut(
            cylinder(2, 2, &mut dec),
            ["0.46", "1.45", "0"].map(|seed| Rational::parse(seed).unwrap()),
            &mut dec,
        )
        .unwrap();
    let [x, y, z] = cut.curve().evaluate_box([&zero, &zero], 128, &dec).unwrap();
    let intersection_x = Rational::from_ratio(9, 4).unwrap();
    assert!((x.mid() - intersection_x).abs() <= tolerance);
    assert!(y.lo() > zero);
    assert!(z.mid().abs() <= tolerance);
    let one = Rational::one();
    let [x, _, z] = cut.curve().evaluate_box([&one, &one], 128, &dec).unwrap();
    assert!((x.mid() - Rational::from_i64(4)).abs() <= tolerance);
    assert!((z.mid() + one).abs() <= tolerance);
}

#[test]
fn planar_tangent_cut_keeps_the_transverse_seed_branch() {
    use catallax_shapes::{
        NumericalCornerRun, NumericalFilletSection, NumericalRadiusLaw, NumericalSplineFillet,
    };
    let mut dec = Decider::default();
    let q = |value: &str| Rational::parse(value).unwrap();
    let run = NumericalCornerRun {
        corner: q("1"),
        flat: q("3/2"),
        setback: q("2"),
    };
    for (heights, start, seed, wall_z, angle, sign) in [
        (vec![-4, 4], "0", "0.72", 0, "1.047", 1),
        (vec![0, 3, 8], "0", "0", 0, "1.047", 1),
        // The lower crossing selected by the angle is off the strip.
        // The ordinary solver can still follow the positive crossing.
        (vec![0, 8], "0", "0", 0, "-1.047", 1),
        (vec![0, 8], "0", "0", 3, "-1.047", -1),
        (vec![0, 8], "0", "0", 3, "1.047", 1),
        (vec![0, 8], "-1/4", "0", 0, "0", 1),
    ] {
        let degree = heights.len() - 1;
        let first = Rational::from_i64(i64::from(heights[0])) + q(start) * q("8");
        let guide = BSplineCurve::new(
            degree,
            [vec![q("0"); degree + 1], vec![q("1"); degree + 1]].concat(),
            heights.into_iter().map(|z| point(0, 0, z.into())).collect(),
            vec![Real::one(); degree + 1],
            &mut dec,
        )
        .unwrap();
        let supports = [
            (axis(1, 0, 0), axis(0, 1, 0)),
            (axis(0, 1, 0), axis(1, 0, 0)),
        ]
        .map(|(normal, reference)| {
            let plane = Plane::new(point(0, 0, 0), normal, reference, &mut dec).unwrap();
            NumericalFilletSupport::new(Surface::Plane(plane), q("-1"), &mut dec).unwrap()
        });
        let law = NumericalRadiusLaw::into_corner(&guide, &q("1"), 1, &run, &mut dec).unwrap();
        let tolerance = q("1e-6");
        let spine = NumericalFilletSpine::walk_with_law(
            supports,
            guide,
            [q(start), q("1")],
            [[q("-1"), first.clone()], [q("-1"), -first]],
            tolerance.clone(),
            law,
            &mut dec,
        )
        .unwrap();
        let strip = NumericalSplineFillet::fit_section(
            spine,
            &NumericalFilletSection::IntoCorner,
            &mut dec,
        )
        .unwrap();
        let wall = Cylinder::new(
            point(0, -2, wall_z),
            axis(1, 0, 0),
            Real::from_i64(2),
            axis(0, 1, 0),
            &mut dec,
        )
        .unwrap();
        let seed = [q(seed), q(angle), q("0")];
        let cut = strip.tangent_cylinder_cut(wall.clone(), seed.clone(), &mut dec);
        if start == "-1/4" {
            let mut control_seed = seed;
            control_seed[0] = q("1e-400");
            let control = strip.tangent_cylinder_cut(wall, control_seed, &mut dec);
            assert_eq!(
                cut.as_ref()
                    .map(|cut| cut.tau_ends())
                    .map_err(|error| error.code),
                control
                    .as_ref()
                    .map(|cut| cut.tau_ends())
                    .map_err(|error| error.code),
            );
            if control.is_err() {
                continue;
            }
        }
        let cut = cut.unwrap();
        let [x, y, z] = cut
            .curve()
            .evaluate_box([&q("0"), &q("0")], 128, &dec)
            .unwrap();
        assert!(x.mid().abs() <= tolerance);
        assert!((y.mid() + q("1")).abs() <= tolerance);
        let root = Ball::from_rational(&q("3"), 128).sqrt().unwrap().mid();
        let expected = Rational::from_i64(wall_z) + root * Rational::from_i64(sign);
        assert!((z.mid() - expected).abs() <= tolerance, "{z:?}");
    }
}

#[test]
fn circular_cylinder_rim_keeps_the_selected_quarter_and_unit_ball_contacts() {
    check_walk(
        |dec| {
            Surface::Cylinder(
                Cylinder::new(
                    point(0, 0, 0),
                    axis(0, 0, 1),
                    Real::from_i64(4),
                    axis(1, 0, 0),
                    dec,
                )
                .unwrap(),
            )
        },
        0,
        Real::from_i64(3),
        [
            [Rational::from_i64(3), Rational::zero()],
            [Rational::zero(), Rational::from_i64(-1)],
        ],
    );
}

#[test]
fn conical_rim_uses_the_native_sloped_normal_not_a_cylinder_normal() {
    check_walk(
        |dec| {
            Surface::Cone(
                Cone::new(
                    point(0, 0, 0),
                    axis(0, 0, 1),
                    Real::one(),
                    axis(1, 0, 0),
                    dec,
                )
                .unwrap(),
            )
        },
        4,
        Real::from_i64(3) - Real::from_i64(2).sqrt(),
        [
            [Rational::from_ratio(8, 5).unwrap(), Rational::zero()],
            [Rational::zero(), Rational::from_ratio(23, 10).unwrap()],
        ],
    );
}

#[test]
fn three_scaled_plane_contacts_isolate_one_ball_but_parallel_contacts_do_not() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let planes = [
            (axis(-3, 0, 0), axis(0, 2, 0)),
            (axis(0, -4, 0), axis(0, 0, 7)),
            (axis(0, 0, -5), axis(11, 0, 0)),
        ];
        let supports = planes.map(|(normal, reference)| {
            NumericalFilletSupport::new(
                Surface::Plane(Plane::new(point(0, 0, 0), normal, reference, &mut dec).unwrap()),
                Rational::from_i64(-1),
                &mut dec,
            )
            .unwrap()
        });
        let tolerance = Rational::parse("0.0000001").unwrap();
        let seed = std::array::from_fn(|_| {
            [
                Rational::from_ratio(9, 10).unwrap(),
                Rational::from_ratio(-6, 5).unwrap(),
            ]
        });
        let corner = catallax_shapes::NumericalFilletCorner::solve(
            &supports,
            seed,
            tolerance.clone(),
            &mut dec,
        )
        .unwrap();
        for coordinate in corner.centre() {
            assert!((coordinate - &Rational::one()).abs() <= tolerance);
        }
        for (contact, expected) in corner
            .contacts()
            .iter()
            .zip([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
        {
            for (coordinate, value) in contact.iter().zip(expected) {
                assert!((coordinate - &Rational::from_i64(value)).abs() <= tolerance);
            }
        }
        let parallel = std::array::from_fn(|_| {
            NumericalFilletSupport::new(
                Surface::Plane(
                    Plane::new(point(0, 0, 0), axis(0, 0, -1), axis(1, 0, 0), &mut dec).unwrap(),
                ),
                Rational::from_i64(-1),
                &mut dec,
            )
            .unwrap()
        });
        let failure = catallax_shapes::NumericalFilletCorner::solve(
            &parallel,
            std::array::from_fn(|_| [Rational::one(), Rational::from_i64(-1)]),
            tolerance,
            &mut dec,
        )
        .unwrap_err();
        assert_eq!(failure.code, "fillet.numerical-spine");
    });
    assert!(!work.exhausted, "{work:?}");
    println!("corner request {work:?}");
}
