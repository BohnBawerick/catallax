use super::*;
use crate::numerical::test_fixture::{bowed_copy, quarter};
use crate::parts::within;
use catallax_numbers::Real;
use catallax_shapes::{Plane, Point3};

fn q(value: i64) -> Rational {
    Rational::from(value)
}

fn point(x: i64, y: i64, z: i64) -> Point3 {
    Point3 {
        x: Real::from(x),
        y: Real::from(y),
        z: Real::from(z),
    }
}

#[test]
fn a_gap_away_from_the_midpoint_is_not_admitted_as_a_certificate() {
    let mut dec = Decider::default();
    let spline = BSplineCurve::new(
        3,
        [0, 0, 0, 0, 1, 1, 1, 1].map(q).to_vec(),
        vec![
            point(0, 0, 0),
            point(1, 0, 0),
            point(2, 0, 1),
            point(3, 0, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let curve = Curve::BSpline(spline);
    let [x, zero, up] = [[1, 0, 0], [0, 0, 0], [0, 0, 1]].map(|[x, y, z]| point(x, y, z));
    let surface = Surface::Plane(Plane {
        normal: up.minus(&zero),
        ref_dir: x.minus(&zero),
        origin: zero,
    });
    let cancel = AtomicBool::new(false);
    let mut prove = |limit: &Rational, left| {
        prove_use_on(
            UseCopies {
                curve: &curve,
                surface: &surface,
                ends: [&q(1), &q(0)],
                copy: FaceCopyRef::Projected,
            },
            &(limit * limit),
            &mut Work {
                left,
                cancel: &cancel,
                charged: false,
            },
            &mut dec,
        )
    };
    // The gap is 3t²(1-t): zero at the endpoints, 3/8 at the midpoint,
    // and 4/9 at t=2/3. The midpoint and endpoints alone miss the violation.
    assert_eq!(
        prove(&(&q(2) / &q(5)), 256),
        Err(EdgeProofFailure::AboveLimit)
    );
    let limit = &q(9) / &q(20);
    assert_eq!(prove(&limit, 3), Err(EdgeProofFailure::WorkCap));
    let upper = prove(&limit, 256).unwrap();
    assert!(upper >= &q(16) / &q(81));
    assert!(upper <= &limit * &limit);
}

/// A cubic with a double knot keeps its slope, so the second-order bound
/// may span the knot. A triple knot is a corner, and the bound stops there.
#[test]
fn the_second_order_bound_spans_only_knots_that_keep_the_slope() {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};
    let mut dec = Decider::default();
    let half = || Rational::from_ratio(1, 2).unwrap();
    let carrier = BSplineSurface::new(
        [1, 1],
        [[0, 0, 1, 1].map(q).to_vec(), [0, 0, 1, 1].map(q).to_vec()],
        [2, 2],
        vec![
            point(0, 0, 0),
            point(0, 1, 0),
            point(1, 0, 0),
            point(1, 1, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let surface = Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(carrier, &mut dec).unwrap(),
    ));
    let pcurve = BSplineCurve::new(
        1,
        [0, 0, 1, 1].map(q).to_vec(),
        vec![point(0, 0, 0), point(1, 1, 0)],
        vec![Real::from(1); 2],
        &mut dec,
    )
    .unwrap();
    let cubic = |inner: usize, dec: &mut Decider| {
        let mut knots = vec![q(0); 4];
        knots.extend(std::iter::repeat_n(half(), inner));
        knots.extend([q(1), q(1), q(1), q(1)]);
        let controls = (0..knots.len() - 4)
            .map(|i| point(i as i64, i as i64, i64::from(i % 2 == 1)))
            .collect::<Vec<_>>();
        let weights = vec![Real::from(1); controls.len()];
        Curve::BSpline(BSplineCurve::new(3, knots, controls, weights, dec).unwrap())
    };
    let acceleration = |curve: &Curve, t: [&Rational; 2], dec: &Decider| {
        Copies {
            curve,
            surface: &surface,
            map: ParameterMap::Native(&pcurve),
        }
        .spline_residual_acceleration(t, dec)
    };
    let quarter = Rational::from_ratio(1, 4).unwrap();
    let smooth = cubic(2, &mut dec);
    assert!(acceleration(&smooth, [&q(0), &q(1)], &dec).is_some());
    let corner = cubic(3, &mut dec);
    assert!(acceleration(&corner, [&q(0), &q(1)], &dec).is_none());
    assert!(acceleration(&corner, [&q(0), &quarter], &dec).is_some());
    assert!(acceleration(&corner, [&half(), &q(1)], &dec).is_some());
}

/// A rail made from its blend carrier's end row has no gap by construction.
/// The proof recognises the identity and spends no work. A curve one
/// micrometre off the row is measured as before.
#[test]
fn a_carrier_end_row_is_its_own_face_copy() {
    use catallax_shapes::{BSplineSurface, RationalPatch, SplineSupport};
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [1, 1],
        [[0, 0, 1, 1].map(q).to_vec(), [0, 0, 1, 1].map(q).to_vec()],
        [2, 2],
        vec![
            point(0, 0, 0),
            point(0, 1, 1),
            point(2, 0, 1),
            point(2, 1, 0),
        ],
        vec![Real::from(1); 4],
        &mut dec,
    )
    .unwrap();
    let surface = Surface::BSpline(SplineSupport::RationalPatch(
        RationalPatch::new(carrier.clone(), &mut dec).unwrap(),
    ));
    let line = |controls: Vec<Point3>, dec: &mut Decider| {
        BSplineCurve::new(
            1,
            [0, 0, 1, 1].map(q).to_vec(),
            controls,
            vec![Real::from(1); 2],
            dec,
        )
        .unwrap()
    };
    let pcurve = line(vec![point(0, 0, 0), point(1, 0, 0)], &mut dec);
    let row = line(
        vec![carrier.controls()[0].clone(), carrier.controls()[2].clone()],
        &mut dec,
    );
    let mut lifted = carrier.controls()[2].clone();
    lifted.z = Real::from_rational(Rational::from_ratio(1_000_001, 1_000_000).unwrap());
    let off = line(vec![carrier.controls()[0].clone(), lifted], &mut dec);
    let cancel = AtomicBool::new(false);
    let mut prove = |curve: &BSplineCurve, left| {
        prove_use_on(
            UseCopies {
                curve: &Curve::BSpline(curve.clone()),
                surface: &surface,
                ends: [&q(0), &q(1)],
                copy: FaceCopyRef::Native(&pcurve),
            },
            &Rational::from_ratio(1, 100).unwrap(),
            &mut Work {
                left,
                cancel: &cancel,
                charged: false,
            },
            &mut dec,
        )
    };
    assert_eq!(prove(&row, 0), Ok(Rational::zero()));
    assert_eq!(prove(&off, 0), Err(EdgeProofFailure::WorkCap));
    assert!(prove(&off, 256).unwrap() > Rational::zero());
}

/// The gap along the cylinder is 3 * 0.006 * t^2 * (1 - t), largest at t = 2/3, between
/// the places that a check at eighths looks at.
#[test]
fn a_proved_bound_holds_between_places_and_stops_at_the_cap() {
    let parts = quarter();
    let (mut copy, key) = bowed_copy(&parts, "0.006");
    let mut controls: Vec<_> = copy.curve.controls().cloned().collect();
    controls[1].y = controls[0].y.clone();
    let weights = copy.curve.weights().cloned().collect();
    let mut dec = Decider::default();
    copy.curve =
        BSplineCurve::new(3, copy.curve.knots().to_vec(), controls, weights, &mut dec).unwrap();
    let edge = parts.edges.iter().find(|edge| edge.key == key).unwrap();
    let mut range = edge.parameters.each_ref();
    range.sort();
    let asked = [AskedEdge {
        name: key,
        curve: &edge.curve,
        range,
        copies: vec![(&parts.faces[4].surface, &copy.curve)],
    }];
    let share = |n, d| Rational::from_ratio(n, d).unwrap();
    let largest = share(1, 375);
    let refusal = proved_gaps(&asked, &share(265, 100_000), &mut dec).unwrap_err();
    assert_eq!(refusal.code, "numerical.edge-proof");
    let cap = share(268, 100_000);
    let bounds = proved_gaps(&asked, &cap, &mut dec).unwrap();
    assert!(bounds[0] >= largest && bounds[0] <= cap);
    let (limited, work) =
        catallax_numbers::with_operation_budget(1, || proved_gaps(&asked, &cap, &mut dec));
    assert_eq!(limited.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

#[test]
fn a_copy_off_an_exact_edge_is_proved_or_runs_out_of_work() {
    let parts = quarter();
    let (copy, key) = bowed_copy(&parts, "0.006");
    let body = parts
        .with(vec![copy])
        .solid(within("0.01"), &mut Decider::default())
        .unwrap();
    let (model, solid) = (&body.model, body.body);
    let limit = Tolerance::new(Rational::from_ratio(1, 100).unwrap()).unwrap();
    let mut edges = model.edges_of_body(solid).into_iter();
    let edge = edges.find(|e| model.edge_key(*e) == Some(&key)).unwrap();
    let outcome = |cap| {
        let report = prove_edges(model, solid, &limit, cap, &AtomicBool::new(false));
        // The edges between flat faces have no gap, whatever this one costs.
        let none = EdgeProofOutcome::Proved {
            upper_mm: Rational::zero(),
        };
        assert!(report.edges.iter().any(|edge| edge.outcome == none));
        let mut edges = report.edges.into_iter();
        let found = edges.find(|found| found.edge == EdgeProofKey::Model(edge));
        found.unwrap().outcome
    };
    let out = EdgeProofOutcome::CouldNotProve(EdgeProofFailure::WorkCap);
    assert_eq!(outcome(20), out);
    let EdgeProofOutcome::Proved { upper_mm } = outcome(100_000) else {
        panic!("the bow is within the limit");
    };
    let bow = Rational::from_ratio(45, 10_000).unwrap();
    assert!(upper_mm >= bow && upper_mm <= *limit.mm(), "{upper_mm}");
}
