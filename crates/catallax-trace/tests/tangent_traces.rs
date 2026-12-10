#![allow(missing_docs)]
//! The tracer fixes adapted from solidcore's port of the SolidCraft SMLib
//! fork. The pinned SMLib fails both cases, so they have no fixture: each
//! test states the candidate the fixed tracer must return.

use catallax_trace::spline::{BSplineSurface, ControlPoint, NO_WEIGHT};
use catallax_trace::surface_curves::IntersectionCurve;
use catallax_trace::surface_intersector::Intersector;
use catallax_trace::vector::Vector3;

/// The tolerance of the SSI corpus runs that showed both faults.
const TOLERANCE: f64 = 1e-6;

fn trace(first: &BSplineSurface, second: &BSplineSurface) -> Vec<IntersectionCurve> {
    let mut intersector = Intersector::new(
        first,
        first.natural_domain(),
        second,
        second.natural_domain(),
    );
    intersector.approx_tolerance = TOLERANCE;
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
    let curves = trace(&floor(), &lying_cylinder());
    let lines: Vec<_> = curves
        .iter()
        .filter(|curve| !curve.curve.is_degenerate(1e-9))
        .collect();
    assert_eq!(lines.len(), 1, "one tangent line, got {}", curves.len());
    let points = samples(lines[0]);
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
    let curves = trace(&sheet(1.0), &sheet(0.0));
    assert!(!curves.is_empty(), "the contact is found");
    for curve in &curves {
        for p in samples(curve) {
            // The sheets are `w^4` apart, so the candidates lie in the band
            // where that is within the tolerance.
            assert!(p.y.powi(4) < 100.0 * TOLERANCE, "off the contact: {p:?}");
        }
    }
}
