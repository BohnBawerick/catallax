//! Construction must stop at the caller's deterministic work allowance.

use catallax_numbers::{
    BudgetPolicy, Decider, MPoly, OperationTask, Rational, Real, with_operation_budget,
};
use catallax_shapes::spline_tools::{BicubicGrid, RationalPoint, RationalSplineSurface};
use catallax_shapes::{BSplineSurface, Point3};

#[path = "support/work.rs"]
mod work;

use work::first_allowance;

#[test]
fn weighted_span_refuses_before_realizing_a_large_control_product() {
    let corner = |scale: &Rational| {
        let zero = Rational::zero();
        let one = Rational::one();
        let knots = [zero.clone(), zero.clone(), one.clone(), one.clone()].to_vec();
        BSplineSurface::new(
            [1, 1],
            [knots.clone(), knots],
            [2, 2],
            vec![
                Point3::origin(),
                Point3::new(Real::zero(), Real::one(), Real::zero()),
                Point3::new(Real::one(), Real::zero(), Real::zero()),
                Point3::new(scale.clone().into(), Real::one(), Real::zero()),
            ],
            vec![Real::one(), Real::one(), Real::one(), scale.clone().into()],
            &mut Decider::default(),
        )
        .unwrap()
    };
    let point = |surface: &BSplineSurface| {
        let zero = Rational::zero();
        surface.rational_point_on_span([1, 1], [&zero; 2], &mut Decider::default())
    };
    let check =
        |surface: &BSplineSurface, allowance| with_operation_budget(allowance, || point(surface));
    let origin = [(); 3].map(|_| Rational::zero());
    let (result, baseline) = check(&corner(&Rational::one()), 100_000);
    assert_eq!(result.unwrap(), origin);

    let scale = Rational::one().mul_pow2(8192);
    let large = corner(&scale);
    let (refused, work) = check(&large, 512);
    assert_eq!(refused.unwrap_err().code, "numbers.operation-budget");
    assert!(work.uncharged < 130 * 130);

    let (result, full) = check(&large, 100_000);
    assert_eq!(result.unwrap(), origin);
    assert!(full.used > baseline.used);

    let warmed = corner(&scale);
    warmed
        .span_bezier_controls([1, 1], &Decider::default())
        .unwrap()
        .iter()
        .flatten()
        .for_each(|coefficient| {
            assert!(coefficient.as_rational().is_some());
        });
    let fresh = corner(&scale);
    for surface in [&large, &warmed, &fresh] {
        for _ in 0..2 {
            let (result, work) = check(surface, full.used - 1);
            assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
            assert!(work.exhausted);
        }
        let (result, work) = check(surface, full.used);
        assert_eq!(result.unwrap(), origin);
        assert_eq!(work.used, full.used);
    }

    let speculative = corner(&scale);
    let (result, work) = with_operation_budget(full.used, || {
        drop(OperationTask::capture().run(|| point(&speculative)));
        point(&speculative)
    });
    assert_eq!(result.unwrap(), origin);
    assert_eq!(work.used, full.used);
}

#[test]
fn symbolic_span_admits_the_active_tensor_before_gathering_controls() {
    let count = 7;
    let knots = [vec![Rational::zero(); count], vec![Rational::one(); count]].concat();
    let surface = BSplineSurface::new(
        [count - 1; 2],
        [knots.clone(), knots],
        [count; 2],
        vec![Point3::origin(); count * count],
        vec![Real::one(); count * count],
        &mut Decider::default(),
    )
    .unwrap();
    let mut dec = Decider::new(BudgetPolicy {
        max_work: 32,
        ..BudgetPolicy::default()
    });
    let result = surface.rational_span_polynomials([count - 1; 2], &mut dec);
    assert_eq!(result.unwrap_err().code, "numbers.budget-exhausted");
    assert_eq!(dec.stats().work, 2);
}

#[test]
fn degree_elevated_affine_span_keeps_sparse_equations() {
    let mut dec = Decider::default();
    for axis in 0..2 {
        let mut degrees = [1; 2];
        degrees[axis] = 400;
        let count = degrees.map(|d| d + 1);
        let knots = count.map(|n| [vec![Rational::zero(); n], vec![Rational::one(); n]].concat());
        let controls = (0..count[0])
            .flat_map(|i| {
                (0..count[1]).map(move |j| {
                    let x = Rational::from_ratio(i as i64, degrees[0] as i64).unwrap();
                    let y = Rational::from_ratio(j as i64, degrees[1] as i64).unwrap();
                    Point3::new(x.into(), y.into(), Real::zero())
                })
            })
            .collect();
        let surface = BSplineSurface::new(
            degrees,
            knots,
            count,
            controls,
            vec![Real::one(); count[0] * count[1]],
            &mut dec,
        )
        .unwrap();
        assert_eq!(
            surface
                .rational_span_polynomials(degrees, &mut dec)
                .unwrap(),
            [
                MPoly::var(2, 0),
                MPoly::var(2, 1),
                MPoly::zero(2),
                MPoly::constant(2, Rational::one()),
            ]
        );
    }
}

#[test]
fn bilinear_grid_preserves_baseline_work() {
    let nodes = [Rational::zero(), Rational::one()];
    let points = nodes
        .iter()
        .flat_map(|u| {
            nodes
                .iter()
                .map(move |v| [u.clone(), v.clone(), Rational::zero()])
        })
        .collect::<Vec<_>>();
    let (surface, work) = with_operation_budget(368, || {
        RationalSplineSurface::through_grid(
            [&nodes, &nodes],
            [1, 1],
            &points,
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    assert_eq!(work.used, 368);
    let middle = Rational::from_ratio(1, 2).unwrap();
    assert_eq!(
        surface
            .unwrap()
            .point_at(&middle, &middle, &Decider::default())
            .unwrap(),
        [middle.clone(), middle, Rational::zero()]
    );
}

#[test]
fn prescribed_bicubic_work_grows_with_sample_size() {
    let small = Rational::one();
    let large = small.mul_pow2(512);
    let fit = |scale: &Rational, allowance| {
        with_operation_budget(allowance, || {
            let knots = [vec![Rational::zero(); 4], vec![Rational::one(); 4]].concat();
            let mut dec = Decider::default();
            let grid = BicubicGrid::prepare([knots.clone(), knots], &mut dec)?;
            let [u, v] = grid.nodes();
            let samples = u
                .iter()
                .flat_map(|u| {
                    v.iter()
                        .map(move |v| [u * scale, v.clone(), Rational::zero()])
                })
                .collect();
            grid.interpolate(samples, &mut dec)
        })
    };
    let small_limit = first_allowance(|limit| fit(&small, limit).0.is_ok());
    let large_limit = first_allowance(|limit| fit(&large, limit).0.is_ok());
    let (small_fit, small_work) = fit(&small, small_limit);
    let (large_fit, large_work) = fit(&large, large_limit);
    let middle = Rational::from_ratio(1, 2).unwrap();
    for (surface, x) in [
        (small_fit, middle.clone()),
        (large_fit, small.mul_pow2(511)),
    ] {
        assert_eq!(
            surface
                .unwrap()
                .point_at(&middle, &middle, &Decider::default())
                .unwrap(),
            [x, middle.clone(), Rational::zero()]
        );
    }
    assert!(!small_work.exhausted);
    assert!(!large_work.exhausted);
    assert!(large_work.used > small_work.used);
    let (refused, work) = fit(&large, small_work.used);
    assert_eq!(refused.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

fn clamped_cubic_knots(count: i64) -> Vec<Rational> {
    let mut knots = vec![Rational::zero(); 4];
    knots.extend((1..=count - 4).map(Rational::from_i64));
    knots.extend(vec![Rational::from_i64(count - 3); 4]);
    knots
}

#[test]
fn prescribed_bicubic_obeys_the_decision_cap_before_sampling() {
    for (count, max_work) in [(1000, 1000), (4, 32)] {
        let mut dec = Decider::new(BudgetPolicy {
            max_work,
            ..BudgetPolicy::default()
        });
        let result = BicubicGrid::prepare([count; 2].map(clamped_cubic_knots), &mut dec);
        let refusal = result.unwrap_err();
        assert_eq!(refusal.code, "numbers.budget-exhausted");
    }
    let mut dec = Decider::new(BudgetPolicy {
        max_work: 4096,
        ..BudgetPolicy::default()
    });
    let grid = BicubicGrid::prepare([4; 2].map(clamped_cubic_knots), &mut dec).unwrap();
    let mut solve_dec = Decider::new(BudgetPolicy {
        max_work: 32,
        ..BudgetPolicy::default()
    });
    let samples = vec![[(); 3].map(|_| Rational::zero()); 16];
    assert_eq!(
        grid.interpolate(samples, &mut solve_dec).unwrap_err().code,
        "numbers.budget-exhausted"
    );
}

#[test]
fn prescribed_bicubic_refuses_grid_before_charging_axis_storage() {
    let count = 16;
    let mut dec = Decider::new(BudgetPolicy {
        max_work: 7 * count,
        ..BudgetPolicy::default()
    });
    let knots = clamped_cubic_knots(count as i64);
    let adjacent_pairs = knots.len() as u64 - 1;
    let simple_knot_pairs = count - 5;
    let domain_comparison = 1;
    let cross_sign_comparisons = 2;
    let clamped_ends = 2;
    let validation_work = 2
        * (adjacent_pairs
            + simple_knot_pairs
            + domain_comparison
            + cross_sign_comparisons
            + clamped_ends);

    let result = BicubicGrid::prepare([knots.clone(), knots], &mut dec);
    assert_eq!(result.unwrap_err().code, "numbers.budget-exhausted");
    assert_eq!(dec.stats().work, validation_work);
}

#[test]
fn prescribed_bicubic_prepares_both_axes_before_exposing_nodes() {
    for counts in [[1000, 4], [4, 1000], [128; 2], [4; 2]] {
        let prepare = |limit| {
            with_operation_budget(limit, || {
                BicubicGrid::prepare(counts.map(clamped_cubic_knots), &mut Decider::default())
            })
            .0
        };
        if counts.contains(&1000) {
            prepare(100_000).unwrap();
        }
        let allowance = first_allowance(|limit| prepare(limit).is_ok());
        let grid_slots = 2 * counts[0] * counts[1];
        let axis_setup = counts.map(|n| n + 7 * n + (n - 1));
        let preparation_floor = (grid_slots + axis_setup.into_iter().sum::<i64>()) as u64;
        assert!(allowance >= preparation_floor, "{counts:?}");
        assert_eq!(
            prepare(allowance - 1).unwrap_err().code,
            "numbers.operation-budget"
        );
        let ready = prepare(allowance).unwrap();
        assert_eq!(
            ready.nodes().map(<[Rational]>::len),
            counts.map(|n| n as usize)
        );
    }
}

#[test]
fn prepared_bicubic_interpolates_a_rectangular_grid_exactly() {
    let mut dec = Decider::default();
    let point = |u: &Rational, v: &Rational| [u * &(u * u), v * v, u * v];
    for count in [[9, 6], [6, 9]] {
        let grid = BicubicGrid::prepare(count.map(clamped_cubic_knots), &mut dec).unwrap();
        let [u, v] = grid.nodes();
        let samples = u
            .iter()
            .flat_map(|u| v.iter().map(move |v| point(u, v)))
            .collect();
        let surface = grid.interpolate(samples, &mut dec).unwrap();
        let interior = |n| (0..n - 3).map(|i| Rational::from_ratio(2 * i + 1, 2).unwrap());
        for u in interior(count[0]) {
            for v in interior(count[1]) {
                assert_eq!(surface.point_at(&u, &v, &dec).unwrap(), point(&u, &v));
            }
        }
    }
}

#[test]
fn prepared_bicubic_charges_zero_right_hand_side_visits() {
    for count in [[4, 4], [4, 9], [9, 4]] {
        let points = (count[0] * count[1]) as usize;
        let solve = |limit| {
            let grid =
                BicubicGrid::prepare(count.map(clamped_cubic_knots), &mut Decider::default())
                    .unwrap();
            let samples = vec![[(); 3].map(|_| Rational::zero()); points];
            with_operation_budget(limit, || grid.interpolate(samples, &mut Decider::default())).0
        };
        let allowance = first_allowance(|limit| solve(limit).is_ok());
        assert_eq!(
            solve(allowance - 1).unwrap_err().code,
            "numbers.operation-budget"
        );
        let axis_work = |rows: i64, across: i64| {
            let off_diagonal_factors = 2 * (rows - 1);
            let nonunit_diagonals = rows - 2;
            let band_visits = 2 * (1..=3).map(|offset| rows - offset).sum::<i64>();
            let band_checkpoints = (rows - 1) + rows;
            let rhs_scans = off_diagonal_factors + nonunit_diagonals;
            band_visits + band_checkpoints + rhs_scans * (3 * across + 1)
        };
        let solve_work = axis_work(count[0], count[1]) + axis_work(count[1], count[0]);
        assert_eq!(allowance, solve_work as u64, "{count:?}");
        assert!(
            solve(allowance)
                .unwrap()
                .controls()
                .iter()
                .flatten()
                .all(Rational::is_zero)
        );
    }
}

#[test]
fn prescribed_bicubic_rejects_invalid_knots_before_sampling() {
    let middle = Rational::from_ratio(1, 2).unwrap();
    let mut simple = vec![Rational::zero(); 4];
    simple.push(middle.clone());
    simple.extend(vec![Rational::one(); 4]);
    let mut repeated = simple.clone();
    repeated.insert(4, middle);
    let mut open_start = simple.clone();
    open_start[0] = Rational::from_i64(-1);
    let mut open_end = simple.clone();
    *open_end.last_mut().unwrap() = Rational::from_i64(2);
    for invalid in [repeated, open_start, open_end] {
        for knots in [[invalid.clone(), simple.clone()], [simple.clone(), invalid]] {
            let result = BicubicGrid::prepare(knots, &mut Decider::default());
            assert_eq!(result.unwrap_err().code, "shapes.spline-exchange-data");
        }
    }
    let mut decreasing = vec![Rational::one(); 4];
    decreasing.extend((2..=257).map(Rational::from_i64));
    decreasing.extend([256, 258, 258, 258, 258].map(Rational::from_i64));
    let validate = |limit| {
        with_operation_budget(limit, || {
            BicubicGrid::prepare(
                [decreasing.clone(), simple.clone()],
                &mut Decider::default(),
            )
        })
        .0
    };
    let validation_work =
        first_allowance(|limit| validate(limit).unwrap_err().code == "shapes.spline-exchange-data");
    assert_eq!(
        validate(validation_work - 1).unwrap_err().code,
        "numbers.operation-budget"
    );
    assert_eq!(
        validate(validation_work).unwrap_err().code,
        "shapes.spline-exchange-data"
    );

    let mut dec = Decider::default();
    let grid = BicubicGrid::prepare([simple.clone(), simple], &mut dec).unwrap();
    let [u, v] = grid.nodes();
    let samples = u
        .iter()
        .flat_map(|u| v.iter().map(move |v| [u.clone(), v.clone(), u * v]))
        .collect();
    let surface = grid.interpolate(samples, &mut dec).unwrap();
    let u = Rational::from_ratio(1, 4).unwrap();
    let v = Rational::from_ratio(3, 4).unwrap();
    assert_eq!(
        surface.point_at(&u, &v, &Decider::default()).unwrap(),
        [u, v, Rational::from_ratio(3, 16).unwrap()],
    );
    surface.to_offset_fit(&mut Decider::default()).unwrap();
}

#[test]
fn prepared_offset_fit_requires_the_prescribed_bicubic_basis() {
    let zero = Rational::zero();
    let one = Rational::one();
    let mut dec = Decider::default();
    for (degree, interior) in [(1, 0), (3, 2), (4, 0)] {
        let mut knots = vec![zero.clone(); degree + 1];
        knots.extend(std::iter::repeat_n(
            Rational::from_ratio(1, 2).unwrap(),
            interior,
        ));
        knots.extend(std::iter::repeat_n(one.clone(), degree + 1));
        let count = degree + 1 + interior;
        let spline = RationalSplineSurface::new(
            [degree; 2],
            [knots.clone(), knots],
            [count; 2],
            vec![[zero.clone(), zero.clone(), zero.clone()]; count * count],
            vec![one.clone(); count * count],
            &dec,
        )
        .unwrap();
        assert!(spline.to_offset_fit(&mut dec).is_err());
    }
}

#[test]
fn dense_grid_construction_refuses_when_its_rational_work_exhausts_the_allowance() {
    let nodes: Vec<_> = (0..4)
        .map(|i| Rational::from_ratio(i, 3).unwrap())
        .collect();
    let points: Vec<RationalPoint> = nodes
        .iter()
        .flat_map(|u| nodes.iter().map(move |v| [u.clone(), v.clone(), u * v]))
        .collect();
    // The smaller limit cannot admit even the dense matrix storage; the larger
    // one admits that storage but must stop the rational solve or tensor work.
    for allowance in [16, 512] {
        let (result, work) = with_operation_budget(allowance, || {
            RationalSplineSurface::through_grid(
                [&nodes, &nodes],
                [3, 3],
                &points,
                &mut Decider::default(),
            )
        });
        assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
        assert!(work.exhausted);
        assert!(work.used <= allowance);
    }
    let (surface, work) = with_operation_budget(100_000, || {
        RationalSplineSurface::through_grid(
            [&nodes, &nodes],
            [3, 3],
            &points,
            &mut Decider::default(),
        )
    });
    let surface = surface.unwrap();
    assert!(!work.exhausted);
    let middle = Rational::from_ratio(1, 2).unwrap();
    assert_eq!(
        surface
            .point_at(&middle, &middle, &Decider::default())
            .unwrap(),
        [middle.clone(), middle, Rational::from_ratio(1, 4).unwrap()]
    );
}

#[test]
fn prescribed_grid_basis_refuses_nonclamped_zero_width_endpoint_spans() {
    let q = |text: &str| Rational::parse(text).unwrap();
    let u = ["0", "1/3", "2/3", "1"].map(q);
    let v = ["0", "1"].map(q);
    let points: Vec<_> = u
        .iter()
        .flat_map(|u| v.iter().map(move |v| [u.clone(), v.clone(), u * v]))
        .collect();
    let result = RationalSplineSurface::through_grid_on_knots(
        [&u, &v],
        [2, 1],
        [
            ["0", "0", "0", "1", "1", "2", "2"].map(q).to_vec(),
            ["0", "0", "1", "1"].map(q).to_vec(),
        ],
        &points,
        &mut Decider::default(),
    );
    assert_eq!(result.unwrap_err().code, "shapes.spline-exchange-data");
    let surface = RationalSplineSurface::through_grid_on_knots(
        [&u, &v],
        [2, 1],
        [
            ["0", "0", "0", "1/2", "1", "1", "1"].map(q).to_vec(),
            ["0", "0", "1", "1"].map(q).to_vec(),
        ],
        &points,
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(
        surface
            .point_at(&q("1/2"), &q("1/2"), &Decider::default())
            .unwrap(),
        [q("1/2"), q("1/2"), q("1/4")]
    );
}

#[test]
fn ruled_surface_is_euclidean_linear_between_distinct_rational_bases() {
    use catallax_shapes::spline_tools::RationalSplineCurve;
    let q = |text: &str| Rational::parse(text).unwrap();
    let dec = &mut Decider::default();
    let a = RationalSplineCurve::new(
        2,
        ["0", "0", "0", "1/2", "1", "1", "1"].map(q).to_vec(),
        [[0, 0, 0], [1, 0, 1], [2, 0, 0], [3, 0, 1]]
            .map(|p| p.map(Rational::from_i64))
            .to_vec(),
        ["2", "3", "1", "2"].map(q).to_vec(),
        dec,
    )
    .unwrap();
    let b = RationalSplineCurve::new(
        3,
        ["0", "0", "0", "0", "1", "1", "1", "1"].map(q).to_vec(),
        [[0, 2, 1], [1, 3, 2], [2, 2, 3], [3, 2, 4]]
            .map(|p| p.map(Rational::from_i64))
            .to_vec(),
        ["4", "1", "2", "3"].map(q).to_vec(),
        dec,
    )
    .unwrap();
    let surface = RationalSplineSurface::ruled(&a, &b, dec).unwrap();
    for u in [q("0"), q("1/3"), q("1/2"), q("2/3"), q("1")] {
        let first = a.point_at(&u, dec).unwrap();
        let second = b.point_at(&u, dec).unwrap();
        for v in [q("0"), q("1/4"), q("1")] {
            let expected = std::array::from_fn(|axis| {
                &(&first[axis] * &(&q("1") - &v)) + &(&second[axis] * &v)
            });
            assert_eq!(surface.point_at(&u, &v, dec).unwrap(), expected);
        }
    }
}
