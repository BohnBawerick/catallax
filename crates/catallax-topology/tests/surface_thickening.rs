//! Signed normal offsets preserve geometry supported between global sample nodes.
use catallax_numbers::{Ball, Decider, Rational, Real, with_operation_budget};
use catallax_shapes::{
    BSplineSurface, OffsetFit, SplineSupport, Surface, spline_tools::RationalSplineSurface,
};
use catallax_topology::numerical::{
    NumericalBody, NumericalOptions,
    surface::{CertifiedSplineOffset, SplineSurfaceBody},
};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

fn assert_offset_point(
    offset: &CertifiedSplineOffset,
    uv: [&Rational; 2],
    expected: [Rational; 3],
    dec: &Decider,
) {
    let actual = offset.net().point_at(uv[0], uv[1], dec).unwrap();
    let squared_error = actual.iter().zip(expected).fold(q("0"), |sum, (a, b)| {
        let delta = a - &b;
        &sum + &(&delta * &delta)
    });
    let bound = offset.error_upper_mm();
    assert!(squared_error <= bound * bound);
}

fn cap_point(body: &NumericalBody, key: &str, dec: &mut Decider) -> [Rational; 3] {
    let face = body
        .definition()
        .faces
        .iter()
        .find(|face| face.key == key)
        .unwrap();
    let Surface::BSpline(SplineSupport::RationalPatch(patch)) = &face.surface else {
        panic!("expected the retained spline cap");
    };
    let point = patch
        .point_at(&[Real::from(q("34/125")), Real::from(q("1/2"))], dec)
        .unwrap();
    [&point.x, &point.y, &point.z]
        .map(|coordinate| dec.rational_value(coordinate).unwrap().unwrap())
}

#[test]
fn thickening_retains_a_bump_between_global_sample_nodes() {
    with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let knots = [
            "0", "0", "0", "0", "270/1000", "271/1000", "272/1000", "273/1000", "274/1000", "1",
            "1", "1", "1",
        ]
        .map(q)
        .to_vec();
        let mut controls = Vec::new();
        // Keep the ruled rims in the existing bounded-chart admission class.
        // Scaling x does not move the bump out of its compact parameter support.
        let scale = q("1000");
        for i in 0..9 {
            let x = &(&knots[i + 1] + &knots[i + 2]) + &knots[i + 3];
            let x = &x / &q("3");
            let x = &x * &scale;
            let z = if i == 4 { q("1/10000") } else { q("0") };
            for y in [q("0"), q("1")] {
                controls.push([x.clone(), y, z.clone()]);
            }
        }
        let source = RationalSplineSurface::new(
            [3, 1],
            [knots, ["0", "0", "1", "1"].map(q).to_vec()],
            [9, 2],
            controls,
            vec![q("1"); 18],
            &dec,
        )
        .unwrap();
        let tolerance = q("1/1000000");
        let sheet = SplineSurfaceBody::new(
            "local-bump",
            source,
            NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        let thickness = q("1/10");
        let solid = sheet.thicken(thickness.clone(), &mut dec).unwrap();
        // The cubic basis peaks at 2/3 here, with zero slope and an upward normal.
        let expected = [q("272"), q("1/2"), q("1/15000")];
        assert_eq!(cap_point(&solid, "local-bump", &mut dec), expected);
        let offset = cap_point(&solid, "local-bump/offset", &mut dec);
        let expected = [
            expected[0].clone(),
            expected[1].clone(),
            &expected[2] + &thickness,
        ];
        for (actual, target) in offset.iter().zip(&expected) {
            assert!(
                (actual - target).abs() <= tolerance,
                "offset cap erased the knot-local bump"
            );
        }
    });
}

#[test]
fn coordinate_plane_offsets_follow_the_corner_orientation() {
    let mut dec = Decider::default();
    for axis in 0..3 {
        for reversed in [false, true] {
            let mut points = Vec::new();
            for u in [q("0"), q("1")] {
                for v in [q("0"), q("1")] {
                    let mut point = [q("0"), q("0"), q("0")];
                    let [a, b] = if reversed {
                        [v, u.clone()]
                    } else {
                        [u.clone(), v]
                    };
                    point[(axis + 1) % 3] = a;
                    point[(axis + 2) % 3] = b;
                    points.push(point);
                }
            }
            let surface = RationalSplineSurface::new(
                [1, 1],
                [(); 2].map(|_| ["0", "0", "1", "1"].map(q).to_vec()),
                [2, 2],
                points,
                vec![q("1"); 4],
                &dec,
            )
            .unwrap();
            let sheet = SplineSurfaceBody::new(
                "plane",
                surface,
                NumericalOptions {
                    tolerance_mm: q("1/1000"),
                    vertex_tolerance_mm: None,
                },
                &mut dec,
            )
            .unwrap();
            for distance in [q("-1"), q("1")] {
                let fit = sheet.certified_offset(distance.clone(), &mut dec).unwrap();
                let mut expected = [q("1/2"), q("1/2"), q("1/2")];
                expected[axis] = if reversed { -distance } else { distance };
                assert_eq!(
                    fit.net().point_at(&q("1/2"), &q("1/2"), &dec).unwrap(),
                    expected,
                );
                assert!(fit.error_upper_mm().is_zero());
            }
        }
    }
}

#[test]
fn certified_offset_reduces_a_degree_elevated_affine_plane() {
    let mut dec = Decider::default();
    for degrees in [[400, 1], [1, 400]] {
        let count = degrees.map(|degree| degree + 1);
        let knots = count.map(|n| {
            let mut knots = vec![q("-1"); n];
            knots.resize(2 * n, q("2"));
            knots
        });
        let mut controls = Vec::new();
        for u in 0..count[0] {
            for v in 0..count[1] {
                controls.push([
                    Rational::from_ratio(u as i64, degrees[0] as i64).unwrap(),
                    Rational::from_ratio(v as i64, degrees[1] as i64).unwrap(),
                    q("0"),
                ]);
            }
        }
        let source = RationalSplineSurface::new(
            degrees,
            knots,
            count,
            controls,
            vec![q("1"); count[0] * count[1]],
            &dec,
        )
        .unwrap();
        let elevated = usize::from(degrees[0] < degrees[1]);
        let inserted = source.insert_knot(elevated, &q("1/2"), 1, &dec).unwrap();
        for source in [source, inserted] {
            let sheet = SplineSurfaceBody::new(
                "elevated affine plane",
                source,
                NumericalOptions {
                    tolerance_mm: q("1/1000"),
                    vertex_tolerance_mm: None,
                },
                &mut dec,
            )
            .unwrap();
            for distance in [q("-1"), q("1")] {
                let fit = sheet.certified_offset(distance.clone(), &mut dec).unwrap();
                assert!(fit.error_upper_mm().is_zero());
                assert_eq!(
                    fit.net().point_at(&q("0"), &q("1"), &dec).unwrap(),
                    [q("1/3"), q("2/3"), distance.clone()],
                );
                assert_eq!(
                    fit.net().point_at(&q("1"), &q("0"), &dec).unwrap(),
                    [q("2/3"), q("1/3"), distance],
                );
            }
        }
    }
}

#[test]
fn oblique_plane_offset_preserves_an_exact_normal_length() {
    let mut dec = Decider::default();
    let surface = RationalSplineSurface::new(
        [1, 1],
        [(); 2].map(|_| ["0", "0", "1", "1"].map(q).to_vec()),
        [2, 2],
        vec![
            ["0", "0", "0"].map(q),
            ["0", "3", "4"].map(q),
            ["1", "0", "0"].map(q),
            ["1", "3", "4"].map(q),
        ],
        vec![q("1"); 4],
        &dec,
    )
    .unwrap();
    let sheet = SplineSurfaceBody::new(
        "oblique plane",
        surface,
        NumericalOptions {
            tolerance_mm: q("1/1000"),
            vertex_tolerance_mm: None,
        },
        &mut dec,
    )
    .unwrap();

    let fit = sheet.certified_offset(q("1"), &mut dec).unwrap();
    assert_eq!(
        fit.net().point_at(&q("1/2"), &q("1/2"), &dec).unwrap(),
        ["1/2", "7/10", "13/5"].map(q),
    );
    assert!(fit.error_upper_mm().is_zero());
}

#[test]
fn certified_offsets_bound_both_sides_of_rational_saddles() {
    with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let knots = || ["0", "0", "1", "1"].map(q).to_vec();
        for k in [q("1/8"), q("-1/4")] {
            // S(u,v) = (u, y, k*u*y), y = 2v/(1+v).
            let source = RationalSplineSurface::new(
                [1, 1],
                [knots(), knots()],
                [2, 2],
                [
                    ["0", "0", "0"].map(q),
                    ["0", "1", "0"].map(q),
                    ["1", "0", "0"].map(q),
                    [q("1"), q("1"), k.clone()],
                ]
                .to_vec(),
                ["1", "2", "1", "2"].map(q).to_vec(),
                &dec,
            )
            .unwrap();
            let tolerance = q("1/50");
            let sheet = SplineSurfaceBody::new(
                "saddle",
                source,
                NumericalOptions {
                    tolerance_mm: tolerance.clone(),
                    vertex_tolerance_mm: None,
                },
                &mut dec,
            )
            .unwrap();
            assert!(sheet.certified_offset(q("0"), &mut dec).is_err());
            for d in [q("-1/4"), q("1/4")] {
                let result = sheet.certified_offset(d.clone(), &mut dec).unwrap();
                assert!(result.error_upper_mm() <= &tolerance);
                let fit = result.net().to_surface(&mut dec).unwrap();
                // Independent analytic normal (-k*y,-k*u,1), not the spline jet.
                let ball = |x: &Rational| Ball::from_rational(x, 128);
                for u in ["0", "3/7", "1"].map(q) {
                    for v in ["0", "2/5", "1"].map(q) {
                        let y = &(&q("2") * &v) / &(&q("1") + &v);
                        let n = [-(&k * &y), -(&k * &u), q("1")].each_ref().map(ball);
                        let length = (&n[0].square() + &n[1].square() + n[2].square())
                            .sqrt()
                            .unwrap();
                        let scale = ball(&d).checked_div(&length).unwrap();
                        let base = [u.clone(), y.clone(), &(&k * &u) * &y];
                        let actual = fit.evaluate(&ball(&u), &ball(&v), &dec).unwrap();
                        let e: [_; 3] = std::array::from_fn(|i| {
                            (&actual[i] - &(&ball(&base[i]) + &(&n[i] * &scale))).square()
                        });
                        assert!(
                            (&e[0] + &e[1] + e[2].clone()).sqrt().unwrap().hi()
                                <= *result.error_upper_mm()
                        );
                    }
                }
            }
        }
    });
}

#[test]
fn p22_imported_nonplanar_offset_bounds_signed_position_after_refinement() {
    let target = q("1/400");
    let ((fit, source), work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        // S_z = uv + max(u - 1/2, 0)^2. Across u = 1/2, the
        // source is C1 but its offset's cross derivative jumps.
        let u_nodes = ["0", "1/6", "1/3", "2/3", "5/6", "1"].map(q);
        let increments = ["0", "0", "0", "0", "1/12", "1/4"].map(q);
        let v_nodes = ["0", "1/3", "2/3", "1"].map(q);
        let points = u_nodes
            .iter()
            .zip(&increments)
            .flat_map(|(u, increment)| {
                v_nodes
                    .iter()
                    .map(move |v| [u.clone(), v.clone(), &(u * v) + increment])
            })
            .collect();
        let knots_u = ["0", "0", "0", "0", "1/2", "1/2", "1", "1", "1", "1"]
            .map(q)
            .to_vec();
        let knots_v = ["0", "0", "0", "0", "1", "1", "1", "1"].map(q).to_vec();
        let source = RationalSplineSurface::new(
            [3; 2],
            [knots_u, knots_v],
            [6, 4],
            points,
            vec![q("1"); 24],
            &dec,
        )
        .unwrap();
        let fit = catallax_topology::numerical::surface::certified_offset(
            &source,
            q("1/8"),
            &target,
            &mut dec,
        );
        (fit, source)
    });
    let fit = fit.unwrap();
    assert!(!work.exhausted && fit.error_upper_mm() <= &target);
    let mut dec = Decider::default();
    // The unit normal at (0, 3/4) is (-3/5, 0, 4/5).
    assert_offset_point(
        &fit,
        [&q("0"), &q("3/4")],
        ["-3/40", "3/4", "1/10"].map(q),
        &dec,
    );
    let atlas = catallax_shapes::RationalAtlas::partition_with_polynomial_bounds(
        fit.net().to_surface(&mut dec).unwrap(),
        [false; 2],
        &mut dec,
    )
    .unwrap();
    assert_eq!(atlas.len(), 1);

    // A retry must produce a certificate below the default 20M import allowance.
    let (retry, limited) = with_operation_budget(10_000_000, || {
        catallax_topology::numerical::surface::certified_adaptive_offset(
            &source,
            q("1/8"),
            &target,
            &mut Decider::default(),
        )
    });
    let retry = retry.unwrap();
    assert!(!limited.exhausted && retry.error_upper_mm() <= &target);
    assert_offset_point(
        &retry,
        [&q("1/2"), &q("1/8")],
        ["35/72", "5/72", "25/144"].map(q),
        &dec,
    );
}

#[test]
fn certified_offset_preserves_tiny_signed_steps_on_a_translated_saddle() {
    let mut dec = Decider::default();
    let knots = ["0", "0", "1", "1"].map(q).to_vec();
    let source = RationalSplineSurface::new(
        [1; 2],
        [knots.clone(), knots],
        [2; 2],
        [
            ["1", "1", "1"].map(q),
            ["1", "2", "1"].map(q),
            ["2", "1", "1"].map(q),
            ["2", "2", "9/8"].map(q),
        ]
        .to_vec(),
        vec![q("1"); 4],
        &dec,
    )
    .unwrap();
    let tolerance = q("1/50");
    let sheet = SplineSurfaceBody::new(
        "translated saddle",
        source,
        NumericalOptions {
            tolerance_mm: tolerance.clone(),
            vertex_tolerance_mm: None,
        },
        &mut dec,
    )
    .unwrap();
    let step = Rational::one().mul_pow2(-300);
    for distance in [step.clone(), -step] {
        let offset = sheet.certified_offset(distance.clone(), &mut dec).unwrap();
        assert!(offset.error_upper_mm() <= &tolerance);
        let one = q("1");
        let eighth = q("1/8");
        for u in ["0", "1"].map(q) {
            for v in ["0", "1"].map(q) {
                let exact = [&one + &u, &one + &v, &one + &(&(&u * &v) * &eighth)];
                let actual = offset.net().point_at(&u, &v, &dec).unwrap();
                let [dx, dy, dz] = std::array::from_fn(|i| &actual[i] - &exact[i]);
                let slope_x = &v * &eighth;
                let slope_y = &u * &eighth;
                let signed_projection = &dz - &(&(&dx * &slope_x) + &(&dy * &slope_y));
                assert!(&signed_projection * &distance > q("0"));
            }
        }
    }
}

fn linear_cubic() -> [Rational; 4] {
    ["0", "1/3", "2/3", "1"].map(q)
}

fn bicubic_plane(profiles: [[Rational; 4]; 2], height: &str, dec: &mut Decider) -> OffsetFit {
    let [xs, ys] = profiles;
    let height = &q(height);
    let controls = xs
        .iter()
        .flat_map(|x| {
            ys.iter()
                .map(move |y| [x.clone(), y.clone(), height.clone()])
        })
        .collect();
    RationalSplineSurface::bicubic_bezier([[&q("0"), &q("1")]; 2], controls, dec)
        .unwrap()
        .to_offset_fit(dec)
        .unwrap()
}

#[test]
fn offset_hull_sees_a_tangential_excursion_between_check_nodes() {
    let mut dec = Decider::default();
    let linear = ["0", "1"].map(q);
    let plane = polynomial_plane([&linear; 2], &dec)
        .to_surface(&mut dec)
        .unwrap();
    let wrong = bicubic_plane([linear_cubic(), linear_cubic()], "-1", &mut dec);
    let check = |fit: &OffsetFit, distance: &str, tolerance: &str, dec: &mut Decider| {
        fit.normal_offset_span_error(&plane, [1; 2], [3; 2], &q(distance), &q(tolerance), dec)
            .unwrap()
    };
    assert_eq!(check(&wrong, "1", "1", &mut dec), None);
    assert_eq!(check(&wrong, "-1", "0", &mut dec), Some(q("0")));

    let excursion = ["0", "1/2", "1/2", "1"].map(q);
    for profiles in [
        [excursion.clone(), linear_cubic()],
        [linear_cubic(), excursion],
    ] {
        let fit = bicubic_plane(profiles, "1", &mut dec);
        assert!(check(&fit, "1", "1", &mut dec).unwrap() >= q("3/64"));
    }
}

#[test]
fn offset_span_charges_for_the_tolerance_comparison() {
    let mut dec = Decider::default();
    let linear = ["0", "1"].map(q);
    let source = polynomial_plane([&linear; 2], &dec)
        .to_surface(&mut dec)
        .unwrap();
    let shift = q("1/3");
    let fit = bicubic_plane(
        [linear_cubic().map(|u| &u + &shift), linear_cubic()],
        "1",
        &mut dec,
    );
    let check = |tolerance: &Rational, dec: &mut Decider| {
        fit.normal_offset_span_error(&source, [1; 2], [3; 2], &q("1"), tolerance, dec)
    };
    assert_eq!(check(&q("1/2"), &mut dec).unwrap(), Some(shift.clone()));
    let (result, work) = with_operation_budget(100_000, || check(&q("1/2"), &mut dec));
    assert_eq!(result.unwrap(), Some(shift.clone()));
    let tight = &shift + &q("1").mul_pow2(-8192);
    let (result, _) = with_operation_budget(work.used, || check(&tight, &mut dec));
    assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
    let (result, _) = with_operation_budget(100_000, || check(&tight, &mut dec));
    assert_eq!(result.unwrap(), Some(shift));
}

#[test]
fn offset_span_bounds_the_rational_source_weight() {
    let mut dec = Decider::default();
    let shift = q("1/8");
    let tolerance = q("11/80");
    for axis in 0..2 {
        let mut degrees = [1, 1];
        degrees[axis] = 2;
        let count = degrees.map(|d| d + 1);
        let weights = ["1", "3/2", "2"].map(q);
        let along = ["0", "1/2", "2"].map(q);
        let knots = count.map(|n| [vec![q("0"); n], vec![q("1"); n]].concat());
        let mut controls = Vec::new();
        for u in 0..count[0] {
            for v in 0..count[1] {
                let ij = [u, v];
                let weight = &weights[ij[axis]];
                let mut point = [q("0"), q("0"), q("0"), weight.clone()];
                point[axis] = along[ij[axis]].clone();
                point[1 - axis] = &Rational::from_i64(ij[1 - axis] as i64) * weight;
                controls.push(point.map(Real::from));
            }
        }
        let source =
            BSplineSurface::from_homogeneous(degrees, knots, count, controls, &mut dec).unwrap();
        let mut profiles = [linear_cubic(), linear_cubic()];
        profiles[axis] = linear_cubic().map(|u| &u + &shift);
        let fit = bicubic_plane(profiles, "1", &mut dec);
        let bound = fit
            .normal_offset_span_error(&source, degrees, [3; 2], &q("1"), &tolerance, &mut dec)
            .unwrap()
            .unwrap();
        assert!(shift <= bound && bound <= tolerance, "{bound}");
    }
}

#[test]
fn offset_hull_uses_positive_weights_before_degree_reduction() {
    let mut dec = Decider::default();
    for axis in 0..2 {
        let mut degrees = [1, 1];
        degrees[axis] = 3;
        let count = degrees.map(|d| d + 1);
        let knots = count.map(|n| [vec![q("0"); n], vec![q("1"); n]].concat());
        let weights = ["1", "1/6", "1/6", "1"].map(q);
        let numerators = ["0", "1/3", "-1/6", "1"].map(q);
        let mut controls = Vec::new();
        for u in 0..count[0] {
            for v in 0..count[1] {
                let ij = [u, v];
                let w = &weights[ij[axis]];
                let mut point = [q("0"), q("0"), q("0"), w.clone()];
                point[axis] = numerators[ij[axis]].clone();
                point[1 - axis] = &Rational::from_i64(ij[1 - axis] as i64) * w;
                controls.push(point.map(Real::from));
            }
        }
        let source =
            BSplineSurface::from_homogeneous(degrees, knots, count, controls, &mut dec).unwrap();
        // The source is (u, v, 0). Its quadratic weight has Bernstein controls
        // [1, -1/4, 1], whereas the authored cubic controls are all positive.
        for shift in [q("0"), q("1/8")] {
            let fit = bicubic_plane(
                [linear_cubic().map(|u| &u + &shift), linear_cubic()],
                "1",
                &mut dec,
            );
            let bound = fit
                .normal_offset_span_error(&source, degrees, [3; 2], &q("1"), &q("1"), &mut dec)
                .unwrap()
                .unwrap();
            if shift.is_zero() {
                assert!(bound.is_zero());
            } else {
                assert!(bound >= shift);
            }
        }
    }
}

#[test]
fn offset_hull_certifies_a_high_degree_rational_plane() {
    let mut dec = Decider::default();
    let plane = |axis: usize, dec: &mut Decider| {
        let degree = 17;
        let mut degrees = [1, 1];
        degrees[axis] = degree;
        let count = degrees.map(|d| d + 1);
        let knots = count.map(|n| [vec![q("0"); n], vec![q("1"); n]].concat());
        let mut controls = Vec::new();
        for i in 0..count[0] {
            for j in 0..count[1] {
                let indices = [i, j];
                let k = indices[axis];
                let weight = &q("1")
                    + &match k {
                        16 => q("1/73014444032"),
                        17 => q("1/4294967296"),
                        _ => q("0"),
                    };
                let along = &Rational::from_ratio(k as i64, degree as i64).unwrap()
                    + &if k == 17 { q("1/4294967296") } else { q("0") };
                let mut xyz = [(); 3].map(|_| Rational::zero());
                xyz[axis] = along;
                xyz[1 - axis] = &Rational::from_i64(indices[1 - axis] as i64) * &weight;
                let [x, y, z] = xyz;
                controls.push([x, y, z, weight].map(Real::from));
            }
        }
        BSplineSurface::from_homogeneous(degrees, knots, count, controls, dec).unwrap()
    };
    let fit = bicubic_plane([linear_cubic(), linear_cubic()], "1", &mut dec);
    for axis in 0..2 {
        let source = plane(axis, &mut dec);
        let mut span = [1, 1];
        span[axis] = 17;
        assert_eq!(
            fit.normal_offset_span_error(&source, span, [3; 2], &q("1"), &q("1"), &mut dec)
                .unwrap(),
            Some(q("0"))
        );
    }
}

fn polynomial_plane(profiles: [&[Rational]; 2], dec: &Decider) -> RationalSplineSurface {
    let count = profiles.map(<[Rational]>::len);
    let points = profiles[0]
        .iter()
        .flat_map(|x| {
            profiles[1]
                .iter()
                .map(move |y| [x.clone(), y.clone(), q("0")])
        })
        .collect();
    RationalSplineSurface::new(
        count.map(|n| n - 1),
        count.map(|n| [vec![q("0"); n], vec![q("1"); n]].concat()),
        count,
        points,
        vec![q("1"); count[0] * count[1]],
        dec,
    )
    .unwrap()
}

#[test]
fn certified_offset_refines_only_the_quartic_axis() {
    let mut dec = Decider::default();
    let tolerance = q("1/10000000000");
    for (degrees, distance, elevated, weighted) in [
        ([4, 1], q("1"), false, false),
        ([1, 4], q("-1"), false, false),
        ([4, 2], q("1"), false, false),
        ([2, 4], q("-1"), false, false),
        ([4, 3], q("1"), false, false),
        ([3, 4], q("-1"), false, false),
        ([4, 2], q("1"), true, false),
        ([2, 4], q("-1"), true, false),
        ([4, 3], q("1"), false, true),
        ([3, 4], q("-1"), false, true),
    ] {
        let quartic = ["0", "1/4", "1/2", "3/4", "2"].map(q);
        let linear = ["0", "1"].map(q);
        let quadratic = ["0", "1/2", "2"].map(q);
        let cubic = ["0", "1", "1/2", "3/2"].map(q);
        let rational = ["0", "1/4", "4/5", "2"].map(q);
        let profiles = degrees.map(|d| match d {
            4 => &quartic[..],
            3 if weighted => &rational[..],
            3 => &cubic[..],
            2 => &quadratic[..],
            _ => &linear[..],
        });
        let mut source = polynomial_plane(profiles, &dec);
        let axis = usize::from(degrees[0] == 4);
        if elevated {
            source = source.raise_degree(axis, 4, &dec).unwrap();
        } else if weighted {
            let count = source.control_count();
            let profile_weights = ["1", "4/3", "5/3", "2"].map(q);
            let weights = (0..count[0] * count[1])
                .map(|i| profile_weights[[i / count[1], i % count[1]][axis]].clone())
                .collect();
            source = RationalSplineSurface::new(
                degrees,
                source.knots().map(<[Rational]>::to_vec),
                count,
                source.controls().to_vec(),
                weights,
                &dec,
            )
            .unwrap();
        } else if degrees[axis] == 2 {
            source = source.insert_knot(axis, &q("1/2"), 1, &dec).unwrap();
        }
        let sheet = SplineSurfaceBody::new(
            "quartic-plane",
            source,
            NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        let offset = sheet
            .certified_offset(distance.clone(), &mut dec)
            .unwrap_or_else(|error| {
                panic!("quartic offset {degrees:?}, elevated={elevated}, weighted={weighted}: {error:?}")
            });
        assert!(offset.error_upper_mm() <= &tolerance);
        let uv = [q("2/7"), q("3/11")];
        let position = |i: usize| {
            let t = &uv[i];
            let t2 = t * t;
            match degrees[i] {
                4 => t + &(&t2 * &t2),
                2 => t + &t2,
                3 if weighted => t + &t2,
                3 => t * &(&q("3") + &(t * &(&q("-9/2") + &(t * &q("3"))))),
                _ => t.clone(),
            }
        };
        assert_offset_point(
            &offset,
            [&uv[0], &uv[1]],
            [position(0), position(1), distance],
            &dec,
        );
        for (degree, knots) in degrees.into_iter().zip(offset.net().knots()) {
            let spans = knots.windows(2).filter(|pair| pair[0] < pair[1]).count();
            if degree != 4 {
                assert_eq!(spans, if degree == 2 { 2 } else { 1 });
            } else {
                assert!(spans >= 65);
            }
        }
    }
}

#[test]
fn certified_offset_subdivides_the_proof_without_refitting() {
    let mut dec = Decider::default();
    let quadratic = ["0", "1/4", "2/3", "5/4", "2"].map(q);
    let cubic = ["0", "1", "1", "2"].map(q);
    let tolerance = q("1/10000000000");
    for (profiles, expected_spans, distance) in [
        ([&quadratic[..], &cubic[..]], [2, 1], q("1")),
        ([&cubic[..], &quadratic[..]], [1, 2], q("-1")),
    ] {
        let source = polynomial_plane(profiles, &dec);
        let sheet = SplineSurfaceBody::new(
            "loose-normal-hull",
            source,
            NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        let offset = sheet.certified_offset(distance.clone(), &mut dec).unwrap();
        assert!(offset.error_upper_mm() <= &tolerance);
        let spans = offset
            .net()
            .knots()
            .map(|axis| axis.windows(2).filter(|k| k[0] < k[1]).count());
        assert_eq!(spans, expected_spans);
        let uv = [q("2/7"), q("3/11")];
        let position = |i: usize| {
            let t = &uv[i];
            if expected_spans[i] == 2 {
                t + &(t * t)
            } else {
                t * &(&q("3") + &(t * &(&q("-3") + &(t * &q("2")))))
            }
        };
        assert_offset_point(
            &offset,
            [&uv[0], &uv[1]],
            [position(0), position(1), distance],
            &dec,
        );
    }
}

#[test]
fn certified_offset_tightens_a_finite_bound_without_refitting() {
    let mut dec = Decider::default();
    let linear = ["0", "1"].map(q);
    let quartic = ["0", "1/4", "1/2", "3/4", "2"].map(q);
    let tolerance = q("3/1000");
    for (profiles, expected_spans, distance) in [
        ([&linear[..], &quartic[..]], [1, 2], q("1")),
        ([&quartic[..], &linear[..]], [2, 1], q("-1")),
    ] {
        let source = polynomial_plane(profiles, &dec);
        let sheet = SplineSurfaceBody::new(
            "finite-offset-bound",
            source,
            NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        let offset = sheet.certified_offset(distance.clone(), &mut dec).unwrap();
        assert!(offset.error_upper_mm() <= &tolerance);
        let spans = offset
            .net()
            .knots()
            .map(|axis| axis.windows(2).filter(|k| k[0] < k[1]).count());
        assert_eq!(spans, expected_spans);
        let uv = [q("2/7"), q("3/11")];
        let position = |i: usize| {
            let t = &uv[i];
            if expected_spans[i] == 2 {
                let t2 = t * t;
                t + &(&t2 * &t2)
            } else {
                t.clone()
            }
        };
        assert_offset_point(
            &offset,
            [&uv[0], &uv[1]],
            [position(0), position(1), distance],
            &dec,
        );
    }
}

#[test]
fn offset_proof_follows_a_narrow_normal_hull() {
    let mut dec = Decider::default();
    let eps = q("1/10000000");
    let third_eps = &eps / &q("3");
    let cubic = [
        q("0"),
        &q("1/27") + &third_eps,
        &q("-1/27") + &(&q("2") * &third_eps),
        &q("1/9") + &eps,
    ];
    let linear = ["0", "1"].map(q);
    for axis in 0..2 {
        let mut source_profiles: [&[Rational]; 2] = [&linear; 2];
        source_profiles[axis] = &cubic;
        let source = polynomial_plane(source_profiles, &dec);
        let mut fit_profiles = [linear_cubic(), linear_cubic()];
        fit_profiles[axis] = cubic.clone();
        let height = if axis == 0 { "1" } else { "-1" };
        let fit = bicubic_plane(fit_profiles, height, &mut dec);
        for degree in [3, 5] {
            let source = source.raise_degree(axis, degree, &dec).unwrap();
            assert_eq!(
                fit.normal_offset_span_error(
                    &source.to_surface(&mut dec).unwrap(),
                    source.degrees(),
                    [3; 2],
                    &q(height),
                    &q("0"),
                    &mut dec,
                )
                .unwrap(),
                Some(q("0"))
            );
        }
    }
}

#[test]
fn certified_offset_preserves_the_coupled_planar_direction() {
    let mut dec = Decider::default();
    let quartic = ["0", "1/4", "1/2", "3/4", "2"].map(q);
    let linear = ["0", "1"].map(q);
    let tolerance = q("1/10000000000");
    for (profiles, quartic_axis, distance) in [
        ([&linear[..], &quartic[..]], 1, q("1")),
        ([&quartic[..], &linear[..]], 0, q("-1")),
    ] {
        let plane = polynomial_plane(profiles, &dec);
        let count = plane.control_count();
        let controls = plane
            .controls()
            .iter()
            .enumerate()
            .map(|(i, p)| {
                let index = [i / count[1], i % count[1]][quartic_axis];
                let shear = &q("1") + &Rational::from_ratio(index as i64, 32).unwrap();
                [
                    &p[1 - quartic_axis] * &shear,
                    p[quartic_axis].clone(),
                    q("0"),
                ]
            })
            .collect();
        let source = RationalSplineSurface::new(
            plane.degrees(),
            plane.knots().map(<[Rational]>::to_vec),
            count,
            controls,
            plane.weights().to_vec(),
            &dec,
        )
        .unwrap();
        let sheet = SplineSurfaceBody::new(
            "coupled-planar-offset",
            source,
            NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )
        .unwrap();
        let offset = sheet.certified_offset(distance, &mut dec).unwrap();
        assert!(offset.error_upper_mm() <= &tolerance);
        let spans = offset
            .net()
            .knots()
            .map(|axis| axis.windows(2).filter(|k| k[0] < k[1]).count());
        assert_eq!(spans[1 - quartic_axis], 1);
        assert!(spans[quartic_axis] >= 65);
        let uv = [q("2/7"), q("3/11")];
        let t = &uv[quartic_axis];
        let t2 = t * t;
        assert_offset_point(
            &offset,
            [&uv[0], &uv[1]],
            [
                &uv[1 - quartic_axis] * &(&q("1") + &(t / &q("8"))),
                t + &(&t2 * &t2),
                q("1"),
            ],
            &dec,
        );
    }
}

#[test]
fn p22_one_span_offset_preserves_global_work_exhaustion() {
    use catallax_topology::numerical::surface::{certified_global_offset, certified_offset};

    let knots = ["0", "0", "1", "1"].map(q).to_vec();
    let source = RationalSplineSurface::new(
        [1, 1],
        [knots.clone(), knots],
        [2, 2],
        [
            ["0", "0", "0"],
            ["0", "1", "0"],
            ["1", "0", "0"],
            ["1", "1", "1"],
        ]
        .map(|point| point.map(q))
        .to_vec(),
        vec![q("1"); 4],
        &Decider::default(),
    )
    .unwrap();

    let mut eligible = true;
    let (global, global_work) = with_operation_budget(10_000, || {
        certified_global_offset(
            &source,
            q("1/8"),
            &q("1/1000000"),
            &mut eligible,
            &mut Decider::default(),
        )
    });
    let (combined, combined_work) = with_operation_budget(10_000, || {
        certified_offset(&source, q("1/8"), &q("1/1000000"), &mut Decider::default())
    });

    let global_refusal = global.err().unwrap();
    assert_eq!(global_refusal.code, "numbers.operation-budget");
    assert!(global_work.exhausted);
    assert!(!eligible);
    assert_eq!(combined.err().unwrap(), global_refusal);
    assert!(combined_work.exhausted);
    assert_eq!(combined_work.used, global_work.used);
    assert_eq!(combined_work.refunded, 0);
}

#[test]
fn p22_collapsed_ruled_offset_skips_adaptive_fit() {
    use catallax_topology::numerical::surface::{certified_global_offset, certified_offset};

    let mut dec = Decider::default();
    let controls = ["0"; 4]
        .into_iter()
        .map(|_| ["0"; 3].map(q))
        .chain(
            [
                ["1", "0", "0"],
                ["1", "1/4", "0"],
                ["1", "3/4", "1/2"],
                ["1", "1", "1"],
            ]
            .map(|point| point.map(q)),
        )
        .collect();
    let source = RationalSplineSurface::new(
        [1, 2],
        [
            ["0", "0", "1", "1"].map(q).to_vec(),
            ["0", "0", "0", "1/2", "1", "1", "1"].map(q).to_vec(),
        ],
        [2, 4],
        controls,
        vec![q("1"); 8],
        &dec,
    )
    .unwrap();

    let mut eligible = true;
    let (global, global_work) = with_operation_budget(20_000_000, || {
        certified_global_offset(&source, q("1/8"), &q("1/400"), &mut eligible, &mut dec)
    });
    let (combined, combined_work) = with_operation_budget(20_000_000, || {
        certified_offset(&source, q("1/8"), &q("1/400"), &mut Decider::default())
    });

    assert_eq!(global.err().unwrap(), combined.err().unwrap());
    assert!(!eligible, "S_v is identically zero along u = 0");
    assert_eq!(
        combined_work.used + combined_work.refunded,
        global_work.used + global_work.refunded,
    );
}
