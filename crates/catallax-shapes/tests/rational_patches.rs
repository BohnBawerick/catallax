//! Exact rational chart proofs and their complete finite consumers.

use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{BSplineSurface, Plane, Point3, RationalPatch, SectionSurface, Vector3};

fn r(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}
fn p(x: &str, y: &str, z: &str) -> Point3 {
    Point3::new(r(x).into(), r(y).into(), r(z).into())
}
fn linear_knots() -> Vec<Rational> {
    [r("0"), r("0"), r("1"), r("1")].to_vec()
}

#[test]
fn a_shared_knot_keeps_the_selected_rational_span() {
    let mut dec = Decider::default();
    let xs = [
        -&Real::from_rational(r("2")).sqrt(),
        Real::zero(),
        Real::one(),
    ];
    let controls = xs
        .into_iter()
        .flat_map(|x| [Real::zero(), Real::one()].map(|y| Point3::new(x.clone(), y, Real::zero())))
        .collect();
    let carrier = BSplineSurface::new(
        [1, 1],
        [["0", "0", "1/2", "1", "1"].map(r).to_vec(), linear_knots()],
        [3, 2],
        controls,
        vec![Real::one(); 6],
        &mut dec,
    )
    .unwrap();
    let patch = RationalPatch::new(carrier, &mut dec).unwrap();
    let knot = [r("1/2"), r("1/4")];
    let right = [2, 1];
    let point = patch.point_kept(right, &knot, &mut dec).unwrap();
    let exact = point.as_rational().unwrap();
    assert_eq!([exact.x, exact.y, exact.z], [r("0"), r("1/4"), r("0")]);
    assert!(
        patch
            .point_kept(right, &[r("1/4"), r("1/4")], &mut dec)
            .is_err()
    );
}

#[test]
fn display_stations_keep_exact_order_and_deduplicate_algebraic_values() {
    let mut dec = Decider::default();
    let patch = RationalPatch::new(
        BSplineSurface::new(
            [1, 1],
            [linear_knots(), linear_knots()],
            [2, 2],
            vec![
                p("0", "0", "0"),
                p("0", "1", "0"),
                p("1", "0", "0"),
                p("1", "1", "0"),
            ],
            vec![Real::one(); 4],
            &mut dec,
        )
        .unwrap(),
        &mut dec,
    )
    .unwrap();
    let algebraic = Real::from_rational(r("1/2")).sqrt();
    let required = [
        r("3/4").into(),
        algebraic.clone(),
        r("1/4").into(),
        algebraic.clone(),
        Real::one(),
        Real::zero(),
    ];
    let grid = patch
        .display_grid(&r("1e-6"), None, None, 16, [&required, &[]], &mut dec)
        .unwrap();
    let expected = [
        Real::zero(),
        r("1/4").into(),
        algebraic,
        r("3/4").into(),
        Real::one(),
    ];
    assert_eq!(grid.parameters[0].len(), expected.len());
    for (actual, expected) in grid.parameters[0].iter().zip(expected) {
        assert!(matches!(
            dec.sign(&(actual - &expected)),
            catallax_numbers::Outcome::ProvenCoincident(_)
        ));
    }
    assert!(grid.grid.chord <= r("1e-6"));
    assert!(grid.embedding.accepts_rounding(&r("1e-12")));
}

#[test]
fn a_g1_speed_jump_keeps_angular_mesh_control() {
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [1, 1],
        [["0", "0", "1/2", "1", "1"].map(r).to_vec(), linear_knots()],
        [3, 2],
        vec![
            p("0", "0", "0"),
            p("0", "1", "0"),
            p("1/4", "0", "0"),
            p("1/4", "1", "0"),
            p("1", "0", "0"),
            p("1", "1", "0"),
        ],
        vec![Real::one(); 6],
        &mut dec,
    )
    .unwrap();
    let patch = RationalPatch::new(carrier, &mut dec).unwrap();
    let grid = patch
        .display_grid(&r("1e-6"), Some(&r("1/10")), None, 64, [&[], &[]], &mut dec)
        .unwrap();
    assert!(grid.grid.chord <= r("1e-30"));
    assert!(grid.embedding.accepts_rounding(&r("1e-12")));
    for normal in grid.normal_boxes.as_ref().expect("requested angular proof") {
        assert!(normal[0].contains(&Rational::zero()));
        assert!(normal[1].contains(&Rational::zero()));
        assert!(normal[2].lo() > Rational::zero());
    }
}

fn saddle(weighted: bool, dec: &mut Decider) -> RationalPatch {
    RationalPatch::new(
        BSplineSurface::new(
            [1, 1],
            [linear_knots(), linear_knots()],
            [2, 2],
            vec![
                p("0", "0", "0"),
                p("0", "1", "0"),
                p("1", "0", "0"),
                p("1", "1", "1"),
            ],
            [
                "1",
                if weighted { "2" } else { "1" },
                "1",
                if weighted { "2" } else { "1" },
            ]
            .map(|q| Real::from_rational(r(q)))
            .to_vec(),
            dec,
        )
        .unwrap(),
        dec,
    )
    .unwrap()
}

fn assert_parameters(at: [Real; 2], expected: &[Rational; 2]) {
    for (value, coordinate) in at.into_iter().zip(expected) {
        assert!(matches!(
            Decider::default().sign(&(&value - &Real::from_rational(coordinate.clone()))),
            catallax_numbers::Outcome::ProvenCoincident(_)
        ));
    }
}

#[test]
fn another_requests_placement_cannot_override_its_limits() {
    use catallax_numbers::with_operation_budget;
    use std::time::Instant;

    let cold = saddle(false, &mut Decider::default());
    let warm = saddle(false, &mut Decider::default());
    let uv = [r("1/2"), r("1/2")];
    let (point, _) = with_operation_budget(1_000_000, || {
        warm.point_kept([1, 1], &uv, &mut Decider::default())
            .unwrap()
    });
    let solve_work = [&cold, &warm].map(|patch| {
        let (at, work) = with_operation_budget(1_000_000, || {
            patch
                .parameters_at(&point, &mut Decider::default())
                .unwrap()
                .unwrap()
        });
        assert_parameters(at, &uv);
        work.used
    });
    assert!(solve_work[0] > 0);
    assert_eq!(solve_work[0], solve_work[1]);

    for patch in [&cold, &warm] {
        for (limit, expired, expected) in [
            (0, false, "numbers.operation-budget"),
            (1_000_000, true, "numbers.deadline"),
        ] {
            let (refusal, _) = with_operation_budget(limit, || {
                let mut dec = Decider::default();
                if expired {
                    dec.set_deadline(Some(Instant::now()));
                }
                patch.parameters_at(&point, &mut dec).unwrap_err()
            });
            assert_eq!(refusal.code, expected);
        }
    }
}

#[test]
fn reusing_a_standalone_decider_does_not_reuse_a_placement() {
    let mut dec = Decider::default();
    let patch = saddle(false, &mut dec);
    let uv = [r("1/2"), r("1/2")];
    let point = patch.point_kept([1, 1], &uv, &mut dec).unwrap();
    let before = dec.stats().work;
    let at = patch.parameters_at(&point, &mut dec).unwrap().unwrap();
    assert!(dec.stats().work > before);
    assert_parameters(at, &uv);
}

#[test]
fn a_discarded_task_cannot_place_a_point_for_its_writer() {
    use catallax_numbers::{OperationTask, operation_work_left, with_operation_budget};

    let patch = saddle(false, &mut Decider::default());
    let uv = [r("1/2"), r("1/2")];
    let midpoint = p("1/2", "1/2", "1/4");
    let (refusal, work) = with_operation_budget(1_000_000, || {
        drop(OperationTask::capture().run(|| {
            patch
                .point_kept([1, 1], &uv, &mut Decider::default())
                .unwrap()
        }));
        let mut writer = Decider::default();
        writer
            .charge_traversal(operation_work_left().unwrap() - 1)
            .unwrap();
        patch.parameters_at(&midpoint, &mut writer).unwrap_err()
    });
    assert_eq!(refusal.code, "numbers.operation-budget");
    assert!(work.exhausted);
}

#[test]
fn a_kept_corner_does_not_exhaust_an_otherwise_complete_request() {
    use catallax_numbers::{operation_work_left, with_operation_budget};

    let uv = [r("0"), r("0")];
    for keep in [false, true] {
        let patch = saddle(false, &mut Decider::default());
        let (at, work) = with_operation_budget(1_000_000, || {
            let mut dec = Decider::default();
            if keep {
                patch.point_kept([1, 1], &uv, &mut dec).unwrap();
            }
            dec.charge_traversal(operation_work_left().unwrap())
                .unwrap();
            patch
                .parameters_at(&Point3::origin(), &mut dec)
                .unwrap()
                .unwrap()
        });
        assert_parameters(at, &uv);
        assert!(!work.exhausted);
    }
}

#[test]
fn a_request_reuses_its_placement_only_while_it_can_continue() {
    use catallax_numbers::{current_operation_work, operation_work_left, with_operation_budget};
    use std::time::Instant;

    let patch = saddle(false, &mut Decider::default());
    let uv = [r("1/2"), r("1/2")];
    with_operation_budget(1_000_000, || {
        let point = patch
            .point_kept([1, 1], &uv, &mut Decider::default())
            .unwrap();
        let mut dec = Decider::default();
        let before = current_operation_work().used;
        let at = patch.parameters_at(&point, &mut dec).unwrap().unwrap();
        assert_eq!(
            at.each_ref().map(Real::rational_ref),
            uv.each_ref().map(Some)
        );
        assert_eq!(current_operation_work().used, before);
        dec.set_deadline(Some(Instant::now()));
        assert_eq!(
            patch.parameters_at(&point, &mut dec).unwrap_err().code,
            "numbers.deadline"
        );
        dec.set_deadline(None);
        dec.charge_traversal(operation_work_left().unwrap())
            .unwrap();
        assert_eq!(
            patch.parameters_at(&point, &mut dec).unwrap_err().code,
            "numbers.operation-budget"
        );
    });
}

fn plane(z: &str) -> Plane {
    Plane {
        origin: p("0", "0", z),
        normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
        ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
    }
}

#[test]
fn positive_rational_weights_keep_exact_positions_and_finite_incidence() {
    let mut dec = Decider::default();
    let patch = saddle(true, &mut dec);
    let point = patch
        .point_at(&[r("1/2").into(), r("1/2").into()], &mut dec)
        .unwrap();
    assert_eq!(
        point.rational_components().unwrap().map(Clone::clone),
        [r("1/2"), r("2/3"), r("1/3")]
    );
    assert!(patch.parameters_at(&point, &mut dec).unwrap().is_some());
    assert!(
        patch
            .parameters_at(
                &p("1/2", "2/3", "0.333333333333333333333333333333"),
                &mut dec
            )
            .unwrap()
            .is_none()
    );
    assert!(
        patch
            .parameters_at(&p("2", "1/2", "1"), &mut dec)
            .unwrap()
            .is_none()
    );
    assert!(
        patch
            .point_at(&[r("-1/100").into(), r("1/2").into()], &mut dec)
            .is_err()
    );
}

#[test]
fn transverse_line_roots_are_complete_and_tangency_is_not_a_false_miss() {
    let mut dec = Decider::default();
    let patch = saddle(false, &mut dec);
    let z = Vector3::new(Real::zero(), Real::zero(), Real::one());
    let hits = patch
        .line_hits(&p("1/2", "1/2", "-1"), &z, &mut dec)
        .unwrap();
    assert_eq!(
        hits.iter()
            .map(|p| p.rational_components().unwrap().map(Clone::clone))
            .collect::<Vec<_>>(),
        vec![[r("1/2"), r("1/2"), r("1/4")]]
    );
    assert!(
        patch
            .line_hits(&p("2", "2", "-1"), &z, &mut dec)
            .unwrap()
            .is_empty()
    );
    let tangent = Vector3::new(Real::one(), Real::one(), Real::zero());
    assert_eq!(
        patch
            .line_hits(&p("0", "0", "0"), &tangent, &mut dec)
            .unwrap_err()
            .code,
        "shapes.rational-patch-unproven"
    );
    let contained = Vector3::new(Real::zero(), Real::one(), Real::zero());
    assert_eq!(
        patch
            .line_hits(&p("0", "0", "0"), &contained, &mut dec)
            .unwrap_err()
            .code,
        "shapes.rational-patch-unproven"
    );
}

#[test]
fn hyperbolic_plane_sections_retain_the_exact_curve_and_definition() {
    let mut dec = Decider::default();
    let patch = saddle(false, &mut dec);
    let section = patch
        .sections(&SectionSurface::Plane(plane("1/4")), &mut dec)
        .unwrap();
    assert!(section.patch().shares_definition_nodes(&patch));
    let pieces: Vec<_> = section.curves().collect();
    assert_eq!(pieces.len(), 1);
    let (curve, crossing) = pieces[0];
    assert!(crossing);
    assert!(section.points().is_empty());
    for parameter in curve.domain() {
        let point = curve
            .evaluate_box([parameter, parameter], 160, &dec)
            .unwrap();
        assert!(point[2].contains(&r("1/4")));
        assert!(
            point
                .iter()
                .all(|coordinate| coordinate.hi() - coordinate.lo() < r("1e-30"))
        );
        assert!(point[0].lo() >= r("1/4") - r("1e-30"));
        assert!(point[1].hi() <= r("1") + r("1e-30"));
    }
}

#[test]
fn folded_and_creased_definitions_cannot_acquire_an_embedding_certificate() {
    let mut dec = Decider::default();
    let folded = BSplineSurface::new(
        [2, 1],
        [
            ["0", "0", "0", "1", "1", "1"].map(r).to_vec(),
            linear_knots(),
        ],
        [3, 2],
        vec![
            p("0", "0", "0"),
            p("0", "1", "0"),
            p("1", "0", "0"),
            p("1", "1", "0"),
            p("0", "0", "0"),
            p("0", "1", "0"),
        ],
        vec![Real::one(); 6],
        &mut dec,
    )
    .unwrap();
    assert_eq!(
        RationalPatch::new(folded, &mut dec).unwrap_err().code,
        "shapes.rational-patch-unproven"
    );
    let creased = BSplineSurface::new(
        [1, 1],
        [["0", "0", "1/2", "1", "1"].map(r).to_vec(), linear_knots()],
        [3, 2],
        vec![
            p("0", "0", "0"),
            p("0", "1", "0"),
            p("1/2", "0", "0"),
            p("1/2", "1", "0"),
            p("1", "0", "1/2"),
            p("1", "1", "1/2"),
        ],
        vec![Real::one(); 6],
        &mut dec,
    )
    .unwrap();
    assert_eq!(
        RationalPatch::new(creased, &mut dec).unwrap_err().code,
        "shapes.rational-patch-unproven"
    );
}

#[test]
fn huge_translated_non_dyadic_knots_do_not_lose_the_chart() {
    let mut dec = Decider::default();
    let lo = r("1e100");
    let hi = &lo + &r("1/3");
    let patch = RationalPatch::new(
        BSplineSurface::new(
            [1, 1],
            [vec![lo.clone(), lo, hi.clone(), hi], linear_knots()],
            [2, 2],
            vec![
                p("0", "0", "0"),
                p("0", "1", "0"),
                p("1", "0", "0"),
                p("1", "1", "0"),
            ],
            vec![Real::one(); 4],
            &mut dec,
        )
        .unwrap(),
        &mut dec,
    )
    .unwrap();
    let grid = patch
        .display_grid(
            &r("1e-20"),
            Some(&r("1/10")),
            None,
            16,
            [&[], &[]],
            &mut dec,
        )
        .unwrap();
    assert!(grid.grid.chord < r("1e-30"));
    let corners = [
        [r("0"), r("0"), r("0")],
        [r("0"), r("1"), r("0")],
        [r("1"), r("0"), r("0")],
        [r("1"), r("1"), r("0")],
    ];
    for (actual, expected) in grid.grid.points.iter().zip(corners) {
        for axis in 0..3 {
            assert!(actual[axis].contains(&expected[axis]));
        }
    }
}

#[test]
fn exact_ranges_enclose_geometry_rather_than_the_control_polygon() {
    let mut dec = Decider::default();
    let patch = RationalPatch::new(
        BSplineSurface::new(
            [2, 1],
            [
                ["0", "0", "0", "1", "1", "1"].map(r).to_vec(),
                linear_knots(),
            ],
            [3, 2],
            vec![
                p("0", "0", "1"),
                p("0", "1", "1"),
                p("1/2", "0", "3/2"),
                p("1/2", "1", "3/2"),
                p("1", "0", "1"),
                p("1", "1", "1"),
            ],
            vec![Real::one(); 6],
            &mut dec,
        )
        .unwrap(),
        &mut dec,
    )
    .unwrap();
    let ranges = patch.ranges(&r("1e-7"), &mut dec).unwrap();
    for (axis, expected) in [[r("0"), r("1")], [r("0"), r("1")], [r("1"), r("5/4")]]
        .iter()
        .enumerate()
    {
        for end in 0..2 {
            assert!(ranges[axis][end][0] <= expected[end] && ranges[axis][end][1] >= expected[end]);
            assert!(&ranges[axis][end][1] - &ranges[axis][end][0] <= r("1e-7"));
        }
    }
}
