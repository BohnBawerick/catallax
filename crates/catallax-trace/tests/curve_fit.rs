#![allow(missing_docs)]
//! Differential gate for `SmBSplineCurve::CreateInterpolatingCurve` through
//! points with a vector at each (`N_FitCrvFirstDeriv`) against saved outputs
//! of the pinned C++ SMLib.

mod common;

use catallax_trace::curve_fit::{
    Parameterization, approximate_within, approximate_within_at, fair_blend_curve_derivatives,
};
use catallax_trace::spline::{BSplineCurve, NO_Z};
use catallax_trace::vector::Vector3;
use common::{Input, Output, run_gate};

fn run(op: &str, input: &mut Input, out: &mut Output) {
    if op == "fair" {
        let points = [input.v3(), input.v3()];
        let tangents = [input.v3(), input.v3()];
        let higher: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
        let prevent = input.i() != 0;
        if let Some(faired) = out.status(fair_blend_curve_derivatives(
            points, tangents, &higher, prevent,
        )) {
            for tangent in faired.tangents {
                out.v3(tangent);
            }
            out.i(faired.higher.len() as i64);
            for vector in faired.higher {
                out.v3(vector);
            }
        }
        return;
    }
    if op == "approximate" {
        let controls = input.i() as usize;
        let parameterization = match input.i() {
            0 => Parameterization::Uniform,
            1 => Parameterization::ChordLength,
            _ => Parameterization::Centripetal,
        };
        let dimension = input.i() as usize;
        let degree = input.i() as usize;
        let points: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
        let vectors: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
        let has_more = input.i() != 0;
        let more: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
        let result = BSplineCurve::approximating_curve(
            controls,
            parameterization,
            dimension,
            degree,
            &points,
            &vectors,
            has_more.then_some(&more[..]),
        );
        if let Some(curve) = out.status(result) {
            out.i(curve.dimension() as i64);
            out.i(curve.degree() as i64);
            out.i(curve.control_points().len() as i64);
            out.i(curve.knots().len() as i64);
            for &knot in curve.knots() {
                out.d(knot);
            }
            for point in curve.control_points() {
                for value in point.coordinates {
                    out.d(value);
                }
            }
        }
        return;
    }
    assert!(matches!(op, "interpolate" | "interpolate-planar"));
    let parameterization = match input.i() {
        0 => Parameterization::Uniform,
        1 => Parameterization::ChordLength,
        _ => Parameterization::Centripetal,
    };
    let dimension = input.i() as usize;
    let degree = input.i() as usize;
    let points: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
    let vectors: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
    let ignore = input.i() != 0;
    let has_more = input.i() != 0;
    let more: Vec<_> = (0..input.i()).map(|_| input.v3()).collect();
    let result = BSplineCurve::interpolating_curve(
        parameterization,
        dimension,
        degree,
        &points,
        &vectors,
        has_more.then_some(&more[..]),
        ignore,
    );
    if let Some(result) = out.status(result) {
        let curve = &result.curve;
        out.i(curve.dimension() as i64);
        out.i(curve.degree() as i64);
        out.i(curve.control_points().len() as i64);
        out.i(curve.knots().len() as i64);
        for &knot in curve.knots() {
            out.d(knot);
        }
        for point in curve.control_points() {
            for value in point.coordinates {
                out.d(value);
            }
        }
        out.i(result.vectors.len() as i64);
        for vector in &result.vectors {
            out.v3(*vector);
        }
    }
}

const FIXTURE: &str = include_str!("fixtures/curve-fit/cases.txt");
const PINNED: [&str; 1] = ["interpolate-planar"];

fn is_pinned(line: &str) -> bool {
    PINNED.iter().any(|op| {
        line.strip_prefix(op)
            .is_some_and(|rest| rest.starts_with(' '))
    })
}

fn lines(pinned: bool) -> String {
    FIXTURE
        .lines()
        .filter(|line| line.starts_with('#') || is_pinned(line) == pinned)
        .collect::<Vec<_>>()
        .join("\n")
}

#[test]
fn curve_fit_matches_smlib() {
    // The fit is plain arithmetic and a banded solve: no budget.
    let report = run_gate(&lines(false), |_| 0, run);
    assert!(
        report.cases >= 1600,
        "the gate lost cases: {}",
        report.cases
    );
    report.assert_passed(&[
        "tangent",
        "touching",
        "singular",
        "near-singular",
        "boundary",
    ]);
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Tok {
    I(i64),
    D(f64),
}

fn pinned(op: &str, expected: usize) -> Vec<(Vec<Tok>, Vec<Tok>, String)> {
    let cases: Vec<_> = FIXTURE
        .lines()
        .filter(|line| {
            line.strip_prefix(op)
                .is_some_and(|rest| rest.starts_with(' '))
        })
        .map(|line| {
            let mut parts = line.splitn(3, '|');
            let _ = parts.next();
            let (inputs, outputs) = (parts.next().unwrap(), parts.next().unwrap());
            let report = run_gate(line, |_| u64::MAX, run);
            let port = report
                .candidate_bits
                .chunks(2)
                .map(|pair| match pair[0] {
                    0 => Tok::D(f64::from_bits(pair[1])),
                    _ => Tok::I(pair[1] as i64),
                })
                .collect();
            let oracle = outputs
                .split_whitespace()
                .map(|token| match token.split_at(1) {
                    ("d", hex) => Tok::D(f64::from_bits(u64::from_str_radix(hex, 16).unwrap())),
                    ("i", decimal) => Tok::I(decimal.parse().unwrap()),
                    _ => panic!("bad output token {token}"),
                })
                .collect();
            (port, oracle, inputs.to_owned())
        })
        .collect();
    assert_eq!(cases.len(), expected, "pinned {op} cases");
    cases
}

/// SMLib builds a two-dimensional curve from three-dimensional data and
/// labels it two-dimensional, keeping the points' z. The port stores the
/// planar marker. Every other value, and the vectors SMLib leaves, are
/// bit-identical.
#[test]
fn planar_curves_store_the_planar_marker() {
    for (port, oracle, inputs) in pinned("interpolate-planar", PLANAR_CASES) {
        assert_eq!(port.len(), oracle.len(), "{inputs}");
        assert_eq!(oracle[0], Tok::I(1000));
        let (Tok::I(points), Tok::I(knots)) = (oracle[3], oracle[4]) else {
            unreachable!()
        };
        let first_point = 5 + knots as usize;
        let z_slots: Vec<usize> = (0..points as usize)
            .map(|i| first_point + 4 * i + 2)
            .collect();
        for (index, (a, b)) in port.iter().zip(&oracle).enumerate() {
            if z_slots.contains(&index) {
                assert_eq!(*a, Tok::D(NO_Z), "{inputs}");
            } else if let (Tok::D(a), Tok::D(b)) = (a, b) {
                assert_eq!(a.to_bits(), b.to_bits(), "{inputs} output {index}");
            } else {
                assert_eq!(a, b, "{inputs} output {index}");
            }
        }
    }
}

const PLANAR_CASES: usize = 60;

/// A degree above NLib's limit of 17 reaches no fixed-size buffer: the
/// zero-vector and one-vector fits refuse it, with enough points that the
/// count test alone would let it through.
#[test]
fn degrees_above_the_nlib_limit_are_refused() {
    use catallax_trace::Fault;
    let points: Vec<Vector3> = (0..40)
        .map(|i| Vector3::new(f64::from(i), f64::from(i * i % 7), 0.5 * f64::from(i)))
        .collect();
    let start = [Vector3::new(1.0, 0.0, 0.0)];
    for degree in [18, 19, 31, 32] {
        for vectors in [&[][..], &start[..]] {
            let result = BSplineCurve::interpolating_curve(
                Parameterization::Uniform,
                3,
                degree,
                &points,
                vectors,
                None,
                false,
            );
            assert_eq!(result.err(), Some(Fault::Degenerate), "degree {degree}");
        }
    }
    // The limit itself still works.
    let result = BSplineCurve::interpolating_curve(
        Parameterization::Uniform,
        3,
        17,
        &points,
        &[],
        None,
        false,
    );
    assert!(result.is_ok());
}

/// A closed-form curve on `[0, 1]`.
type Source = fn(f64) -> [f64; 3];

fn sampled(source: Source, count: usize) -> Vec<Vector3> {
    (0..count)
        .map(|i| {
            let [x, y, z] = source(i as f64 / (count - 1) as f64);
            Vector3::new(x, y, z)
        })
        .collect()
}

/// Asserts that `curve` passes within `tolerance` of every point, without
/// the fit's own bound: a curve point found by sampling is an upper bound on
/// the closest distance. A coarse grid picks each point's nearest span and a
/// fine grid, narrowed until its step is a tenth of the tolerance, finds
/// the curve point; the slack is that step.
fn assert_passes_within(curve: &BSplineCurve, points: &[Vector3], tolerance: f64, case: &str) {
    let knots = curve.knots();
    let (low, high) = (knots[0], knots[knots.len() - 1]);
    let at = |i: usize, n: usize| low + (high - low) * i as f64 / n as f64;
    let coarse = 2000;
    let grid: Vec<_> = (0..=coarse)
        .map(|i| curve.evaluate_point(at(i, coarse)).unwrap())
        .collect();
    for (index, &point) in points.iter().enumerate() {
        let nearest = (0..=coarse)
            .min_by(|&a, &b| grid[a].distance(point).total_cmp(&grid[b].distance(point)))
            .unwrap();
        let (mut start, mut end) = (
            at(nearest.saturating_sub(1), coarse),
            at((nearest + 1).min(coarse), coarse),
        );
        let fine = 200;
        let (mut closest, mut step) = (f64::INFINITY, f64::INFINITY);
        for _ in 0..10 {
            let parameter = |i: usize| start + (end - start) * i as f64 / fine as f64;
            let samples: Vec<_> = (0..=fine)
                .map(|i| curve.evaluate_point(parameter(i)).unwrap())
                .collect();
            step = samples
                .windows(2)
                .map(|w| w[0].distance(w[1]))
                .fold(0.0, f64::max);
            let best = (0..=fine)
                .min_by(|&a, &b| {
                    samples[a]
                        .distance(point)
                        .total_cmp(&samples[b].distance(point))
                })
                .unwrap();
            closest = samples[best].distance(point);
            if step <= tolerance / 10.0 {
                break;
            }
            (start, end) = (
                parameter(best.saturating_sub(1)),
                parameter((best + 1).min(fine)),
            );
        }
        assert!(
            step <= tolerance / 10.0,
            "{case}: point {index} step {step}"
        );
        assert!(
            closest <= tolerance + step + 1e-12 * (1.0 + point.length()),
            "{case}: point {index} is {closest} from the curve"
        );
    }
}

/// Point sets sampled from closed-form curves, and one with a corner, fit
/// within every tolerance of a ladder at degrees 2, 3 and 5, through their
/// first and last points. None is refused: the search ends on a fit whose
/// bound meets the tolerance. Loose tolerances on smooth data need far fewer
/// control points than points.
#[test]
fn generated_point_sets_fit_within_each_tolerance() {
    let sources: [(&str, Source); 5] = [
        ("arc", |t| {
            let a = 4.7 * t;
            [3.0 * a.cos(), 3.0 * a.sin(), 0.0]
        }),
        ("helix", |t| {
            let a = 12.0 * t;
            [a.cos(), a.sin(), 0.4 * a]
        }),
        ("wave", |t| {
            [10.0 * t, (9.0 * t).sin(), 0.2 * (5.0 * t).cos()]
        }),
        ("involute", |t| {
            let a = 6.0 * t;
            [a.cos() + a * a.sin(), a.sin() - a * a.cos(), 0.0]
        }),
        ("corner", |t| [t, (t - 0.5).abs(), 0.0]),
    ];
    for (name, source) in sources {
        for count in [9, 50, 300] {
            let points = sampled(source, count);
            for degree in [2, 3, 5] {
                for (tolerance, parameterization) in [
                    (1e-1, Parameterization::ChordLength),
                    (1e-3, Parameterization::Centripetal),
                    (1e-6, Parameterization::ChordLength),
                    (1e-9, Parameterization::Uniform),
                ] {
                    let case =
                        format!("{name} {count} points degree {degree} tolerance {tolerance}");
                    let fit =
                        approximate_within(&points, degree, parameterization, tolerance, count)
                            .unwrap_or_else(|fault| panic!("{case}: {fault:?}"));
                    assert!(fit.bound <= tolerance, "{case}: bound {}", fit.bound);
                    if tolerance >= 1e-3 {
                        assert_passes_within(&fit.curve, &points, tolerance, &case);
                    }
                    let controls = fit.curve.control_points();
                    assert_eq!(controls[0].euclidean(), points[0], "{case}");
                    assert_eq!(
                        controls[controls.len() - 1].euclidean(),
                        points[count - 1],
                        "{case}"
                    );
                    assert!(controls.len() <= count, "{case}");
                    if name != "corner" && count == 300 && tolerance >= 1e-3 {
                        assert!(
                            controls.len() < count / 4,
                            "{case}: {} control points",
                            controls.len()
                        );
                    }
                }
            }
        }
    }
}

/// Inputs the fit cannot use are refused by type, a set with repeated or
/// nearly repeated points still fits, and a cap below what the tolerance
/// needs gives back the closest fit for the caller to judge. None panics.
#[test]
fn hostile_point_sets_are_refused_or_fitted() {
    use catallax_trace::Fault;
    let helix = sampled(
        |t| {
            let a = 12.0 * t;
            [a.cos(), a.sin(), 0.4 * a]
        },
        300,
    );
    let chord = Parameterization::ChordLength;
    let refused = |points: &[Vector3], degree, tolerance, most| {
        approximate_within(points, degree, chord, tolerance, most).err()
    };
    let invalid = Some(Fault::InvalidInput);
    assert_eq!(refused(&[], 3, 1e-3, 10), invalid);
    let mut broken = helix.clone();
    broken[7].y = f64::NAN;
    assert_eq!(refused(&broken, 3, 1e-3, 300), invalid);
    for tolerance in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(refused(&helix, 3, tolerance, 300), invalid, "{tolerance}");
    }
    for degree in [0, 18] {
        assert_eq!(
            refused(&helix, degree, 1e-3, 300),
            invalid,
            "degree {degree}"
        );
    }
    assert_eq!(refused(&helix, 3, 1e-3, 3), invalid);
    let one = [Vector3::new(1.0, 2.0, 3.0); 5];
    assert_eq!(refused(&one, 3, 1e-3, 5), Some(Fault::Degenerate));

    let two = [Vector3::new(0.0, 0.0, 0.0), Vector3::new(1.0, 2.0, 2.0)];
    let fit = approximate_within(&two, 3, chord, 1e-12, 2).unwrap();
    assert_eq!(fit.curve.degree(), 1);
    assert!(fit.bound <= 1e-12);
    assert_passes_within(&fit.curve, &two, 1e-12, "two");

    let mut repeated = helix.clone();
    repeated.insert(40, helix[40]);
    repeated.insert(41, helix[40]);
    let mut near = helix.clone();
    near[41] = Vector3::new(near[40].x + 1e-13, near[40].y, near[40].z);
    for (name, points) in [("repeated", &repeated), ("near", &near)] {
        for tolerance in [1e-3, 1e-7] {
            let fit = approximate_within(points, 3, chord, tolerance, points.len())
                .unwrap_or_else(|fault| panic!("{name} {tolerance}: {fault:?}"));
            assert!(fit.bound <= tolerance, "{name} {tolerance}: {}", fit.bound);
            assert_passes_within(&fit.curve, points, tolerance, name);
        }
    }

    let capped = approximate_within(&helix, 3, chord, 1e-9, 8).unwrap();
    assert!(capped.bound > 1e-9);
    assert!(capped.curve.control_points().len() <= 8);

    let far: Vec<_> = helix
        .iter()
        .map(|p| Vector3::new(1e8 * p.x, 1e8 * p.y, 1e8 * p.z))
        .collect();
    let fit = approximate_within(&far, 3, Parameterization::Uniform, 1e2, far.len()).unwrap();
    assert!(fit.bound <= 1e2);
    assert_passes_within(&fit.curve, &far, 1e2, "far");
}

/// A fit at given parameters follows the data's own parameter, on its own
/// domain: between the samples it stays on the source curve at the same
/// parameter, which a chord-length fit of the same points does not.
#[test]
fn points_fit_at_their_given_parameters() {
    use catallax_trace::Fault;
    let source = |t: f64| Vector3::new(t.cos(), (2.0 * t).sin(), 0.0);
    // Uneven parameters on a domain that is not [0, 1].
    let parameters: Vec<f64> = (0..=40)
        .map(|i| {
            let s = f64::from(i) / 40.0;
            0.3 + 1.8 * s * s
        })
        .collect();
    let points: Vec<Vector3> = parameters.iter().map(|&t| source(t)).collect();
    let fit = approximate_within_at(&points, &parameters, 3, 1e-8, points.len()).unwrap();
    assert!(fit.bound <= 1e-8, "{}", fit.bound);
    let interval = fit.curve.natural_interval();
    assert_eq!([interval.min, interval.max], [0.3, 2.1]);
    for pair in parameters.windows(2) {
        let t = 0.5 * (pair[0] + pair[1]);
        let error = fit.curve.evaluate_point(t).unwrap().distance(source(t));
        assert!(error < 1e-5, "t = {t}: {error}");
    }
    let chord = approximate_within(
        &points,
        3,
        Parameterization::ChordLength,
        1e-8,
        points.len(),
    )
    .unwrap();
    let domain = chord.curve.natural_interval();
    let at = |t: f64| domain.min + (domain.max - domain.min) * (t - 0.3) / 1.8;
    assert!(
        chord
            .curve
            .evaluate_point(at(1.2))
            .unwrap()
            .distance(source(1.2))
            > 1e-3,
        "a chord-length fit does not keep the given parameter"
    );

    let fault = |points: &[Vector3], parameters: &[f64]| {
        approximate_within_at(points, parameters, 3, 1e-8, 40).unwrap_err()
    };
    assert_eq!(fault(&points[..3], &parameters[..2]), Fault::InvalidInput);
    assert_eq!(
        fault(&points[..3], &[0.0, 1.0, 1.0]),
        Fault::InvalidInput,
        "repeated parameter"
    );
    assert_eq!(fault(&points[..1], &parameters[..1]), Fault::Degenerate);
}
