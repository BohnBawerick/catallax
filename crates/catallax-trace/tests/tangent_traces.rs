#![allow(missing_docs)]
//! The tracer fixes adapted from solidcore's port of the SolidCraft SMLib
//! fork. The pinned SMLib fails every case here, so they have no fixture:
//! each test states the candidate the fixed tracer must return.

use catallax_trace::spline::{BSplineSurface, ControlPoint, NO_WEIGHT};
use catallax_trace::surface_curves::CurveKind;
use catallax_trace::surface_curves::IntersectionCurve;
use catallax_trace::surface_intersector::{Intersector, TraceFixes};
use catallax_trace::vector::Vector3;

/// The tolerance of the SSI corpus runs that showed both faults.
const TOLERANCE: f64 = 1e-6;

fn trace(
    first: &BSplineSurface,
    second: &BSplineSurface,
    fixes: TraceFixes,
) -> Vec<IntersectionCurve> {
    let mut intersector = Intersector::new(
        first,
        first.natural_domain(),
        second,
        second.natural_domain(),
    );
    intersector.approx_tolerance = TOLERANCE;
    intersector.fixes = fixes;
    intersector
        .do_intersection()
        .expect("the trace returns its candidates")
}

fn samples(curve: &IntersectionCurve) -> Vec<Vector3> {
    let natural = curve.curve.natural_interval();
    (0..=200)
        .map(|i| {
            let t = natural.min + (natural.max - natural.min) * f64::from(i) / 200.0;
            curve.curve.evaluate_point(t).expect("a curve sample")
        })
        .collect()
}

/// The plane `z = 0` over `[-3, 3]^2`.
fn floor() -> BSplineSurface {
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let points = [(-3.0, -3.0), (-3.0, 3.0), (3.0, -3.0), (3.0, 3.0)]
        .map(|(x, y)| ControlPoint {
            coordinates: [x, y, 0.0, NO_WEIGHT],
        })
        .to_vec();
    BSplineSurface::new([1, 1], [knots.clone(), knots], [2, 2], points).expect("plane")
}

/// The cylinder of radius 1 about the line `y = 0, z = 1`, for `x` in
/// `[-2, 2]`: a full rational circle whose seam is at the top.
fn lying_cylinder() -> BSplineSurface {
    let r = std::f64::consts::FRAC_1_SQRT_2;
    let circle = [
        (0.0, 2.0, 1.0),
        (1.0, 2.0, r),
        (1.0, 1.0, 1.0),
        (1.0, 0.0, r),
        (0.0, 0.0, 1.0),
        (-1.0, 0.0, r),
        (-1.0, 1.0, 1.0),
        (-1.0, 2.0, r),
        (0.0, 2.0, 1.0),
    ];
    let mut points = Vec::new();
    for (y, z, w) in circle {
        for x in [2.0, -2.0] {
            points.push(ControlPoint {
                coordinates: [x * w, y * w, z * w, w],
            });
        }
    }
    let around = vec![
        0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
    ];
    BSplineSurface::new([2, 1], [around, vec![0.0, 0.0, 1.0, 1.0]], [9, 2], points)
        .expect("cylinder")
}

/// A cylinder lying on a plane touches it along one line. SMLib starts a
/// trace from the tangent start points at both ends of the line and returns
/// the line twice, once in each direction (fix WR-76).
#[test]
fn a_tangent_line_is_traced_once() {
    let lines = |fixes| {
        trace(&floor(), &lying_cylinder(), fixes)
            .into_iter()
            .filter(|curve| !curve.curve.is_degenerate(1e-9))
            .collect::<Vec<_>>()
    };
    // Without the fix the candidates are the pinned SMLib's.
    assert_eq!(lines(TraceFixes::default()).len(), 2);
    let lines = lines(TraceFixes {
        tangent_curves_once: true,
        ..TraceFixes::default()
    });
    assert_eq!(lines.len(), 1, "one tangent line");
    let points = samples(&lines[0]);
    for p in &points {
        assert!(p.y.abs() < 1e-3 && p.z.abs() < 1e-5, "off the line: {p:?}");
    }
    let (first, last) = (points[0], points[points.len() - 1]);
    assert!((first.x - last.x).abs() > 4.0 - 1e-3, "the whole line");
}

/// `z = (w^3 - w) / 2 + u^2 / 5`, plus `lift * w^4`, over `[-1, 1]^2`, exact
/// as a degree (2, 4) Bezier net.
fn sheet(lift: f64) -> BSplineSurface {
    let along = [0.2, -0.2, 0.2];
    let across = [0.0, 0.5, 0.0, -0.5, 0.0];
    let quartic = [1.0, -1.0, 1.0, -1.0, 1.0];
    let mut points = Vec::new();
    for (i, a) in along.iter().enumerate() {
        for j in 0..5 {
            points.push(ControlPoint {
                coordinates: [
                    f64::from(i as u8) - 1.0,
                    f64::from(j as u8) / 2.0 - 1.0,
                    a + across[j] + lift * quartic[j],
                    NO_WEIGHT,
                ],
            });
        }
    }
    BSplineSurface::new(
        [2, 4],
        [
            vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
            vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0],
        ],
        [3, 5],
        points,
    )
    .expect("sheet")
}

/// Two sheets in fourth-order contact along `w = 0`. A start point of the
/// contact band already lies on a found curve, so its trace is empty. SMLib
/// reverses the empty trace, and `ReverseCurveDirection` fails the whole
/// intersection (fix WR-80).
#[test]
fn an_empty_trace_is_not_reversed() {
    let curves = trace(&sheet(1.0), &sheet(0.0), TraceFixes::default());
    assert!(!curves.is_empty(), "the contact is found");
    for curve in &curves {
        for p in samples(curve) {
            // The sheets are `w^4` apart, so the candidates lie in the band
            // where that is within the tolerance.
            assert!(p.y.powi(4) < 100.0 * TOLERANCE, "off the contact: {p:?}");
        }
    }
}

/// `z = x^2 + y^2` over `[-1, 1]^2`, exact as a degree (2, 2) Bezier net.
fn bowl() -> BSplineSurface {
    let square = [1.0, -1.0, 1.0];
    let mut points = Vec::new();
    for (i, a) in square.iter().enumerate() {
        for (j, b) in square.iter().enumerate() {
            points.push(ControlPoint {
                coordinates: [
                    f64::from(i as u8) - 1.0,
                    f64::from(j as u8) - 1.0,
                    a + b,
                    NO_WEIGHT,
                ],
            });
        }
    }
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    BSplineSurface::new([2, 2], [knots.clone(), knots], [3, 3], points).expect("bowl")
}

/// The plane `z = height` over `[-3, 3]^2`.
fn level(height: f64) -> BSplineSurface {
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let points = [(-3.0, -3.0), (-3.0, 3.0), (3.0, -3.0), (3.0, 3.0)]
        .map(|(x, y)| ControlPoint {
            coordinates: [x, y, height, NO_WEIGHT],
        })
        .to_vec();
    BSplineSurface::new([1, 1], [knots.clone(), knots], [2, 2], points).expect("plane")
}

/// A bowl standing on a plane touches it at one interior point. Every leaf
/// pair near it fails SMLib's normal-angle tests, so SMLib returns nothing.
/// The dropped pairs seed a Newton solve for the contact (fix WR-74).
#[test]
fn an_interior_touch_point_is_found() {
    let (bowl, plane) = (bowl(), level(0.0));
    assert!(trace(&bowl, &plane, TraceFixes::default()).is_empty());
    let curves = trace(
        &bowl,
        &plane,
        TraceFixes {
            contact_points: true,
            ..TraceFixes::default()
        },
    );
    assert_eq!(curves.len(), 1, "one contact");
    assert_eq!(curves[0].kind, CurveKind::Touching);
    let point = samples(&curves[0])[0];
    assert!(point.x.abs() < 1e-9 && point.y.abs() < 1e-9 && point.z.abs() < 1e-12);
}

/// A plane `1e-8` above the bowl's lowest point cuts a loop of radius
/// `1e-4`, a hundred tolerances. Its normals stay within a hundredth of a
/// degree, so SMLib skips every start point. On probation the loop is
/// traced and kept, because it closes and is larger than the tolerance
/// (fix WR-79).
#[test]
fn a_small_loop_between_nearly_tangent_surfaces_is_traced() {
    let (bowl, plane) = (bowl(), level(1e-8));
    assert!(trace(&bowl, &plane, TraceFixes::default()).is_empty());
    let curves = trace(
        &bowl,
        &plane,
        TraceFixes {
            probation_loops: true,
            ..TraceFixes::default()
        },
    );
    assert_eq!(curves.len(), 1, "one loop");
    for p in samples(&curves[0]) {
        let radius = p.x.hypot(p.y);
        assert!((radius - 1e-4).abs() < 1e-6, "off the loop: {p:?}");
    }
}

/// The saddle `z = x y` over `[-1, 1]^2`, a bilinear net.
fn saddle() -> BSplineSurface {
    let knots = vec![0.0, 0.0, 1.0, 1.0];
    let points = [(-1.0, -1.0), (-1.0, 1.0), (1.0, -1.0), (1.0, 1.0)]
        .map(|(x, y)| ControlPoint {
            coordinates: [x, y, x * y, NO_WEIGHT],
        })
        .to_vec();
    BSplineSurface::new([1, 1], [knots.clone(), knots], [2, 2], points).expect("saddle")
}

/// How close an end of a traced curve comes to the origin.
fn nearest_end(curves: &[IntersectionCurve]) -> f64 {
    curves
        .iter()
        .filter(|curve| !curve.curve.is_degenerate(1e-9))
        .flat_map(|curve| {
            let points = samples(curve);
            [points[0], points[points.len() - 1]]
        })
        .map(|p| (p.x * p.x + p.y * p.y + p.z * p.z).sqrt())
        .fold(f64::INFINITY, f64::min)
}

/// A saddle meets its tangent plane in two lines that cross at the origin.
/// SMLib's marcher steps straight through the crossing, so no curve ends
/// there. The split ends the curves at the singular point (fix WR-77).
#[test]
fn a_curve_is_split_at_the_singular_point_it_passes() {
    let (saddle, plane) = (saddle(), level(0.0));
    let whole = trace(&saddle, &plane, TraceFixes::default());
    assert!(
        nearest_end(&whole) > 0.5,
        "SMLib ends no curve at the crossing"
    );
    let split = trace(
        &saddle,
        &plane,
        TraceFixes {
            singular_splits: true,
            ..TraceFixes::default()
        },
    );
    assert!(split.len() > whole.len(), "the curves are split");
    assert!(nearest_end(&split) < 1e-3, "a piece ends at the crossing");
}

/// `z = (x^2 + y^2 - 1)^2` over `[-2, 2]^2`, a degree (4, 4) Bezier net.
fn quartic_ring() -> BSplineSurface {
    // The Bezier coefficients of `x^2` and `x^4` on `[-2, 2]`.
    let square = [4.0, 0.0, -4.0 / 3.0, 0.0, 4.0];
    let fourth = [16.0, -16.0, 16.0, -16.0, 16.0];
    let mut points = Vec::new();
    for i in 0..5 {
        for j in 0..5 {
            let z = fourth[i] + fourth[j] + 2.0 * square[i] * square[j]
                - 2.0 * square[i]
                - 2.0 * square[j]
                + 1.0;
            points.push(ControlPoint {
                coordinates: [
                    f64::from(i as u8) - 2.0,
                    f64::from(j as u8) - 2.0,
                    z,
                    NO_WEIGHT,
                ],
            });
        }
    }
    let knots = vec![0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0];
    BSplineSurface::new([4, 4], [knots.clone(), knots], [5, 5], points).expect("quartic")
}

/// The quartic touches the plane `z = 0` along the unit circle and crosses
/// it nowhere. The marcher's predictor steps along `n1 x n2`, which is
/// zero on the circle, so SMLib returns nothing. The tangential curve pass
/// solves the contact and marches along it (fix WR-75).
#[test]
fn a_closed_tangent_curve_is_traced() {
    let (ring, plane) = (quartic_ring(), level(0.0));
    assert!(trace(&ring, &plane, TraceFixes::default()).is_empty());
    let curves = trace(
        &ring,
        &plane,
        TraceFixes {
            tangent_curves: true,
            ..TraceFixes::default()
        },
    );
    assert_eq!(curves.len(), 1, "one tangent circle");
    assert_eq!(curves[0].kind, CurveKind::Tangent);
    for p in samples(&curves[0]) {
        assert!((p.x.hypot(p.y) - 1.0).abs() < 1e-5, "off the circle: {p:?}");
    }
}
