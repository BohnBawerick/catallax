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
        assert!(error < 1e-4, "t = {t}: {error}");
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

/// SplitMix64: a fixed seed freezes the generated set below.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn range(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * self.unit()
    }
    fn pick<T: Copy>(&mut self, items: &[T]) -> T {
        items[(self.next() % items.len() as u64) as usize]
    }
}

/// The families of the generated set. Each draws its shape and its
/// sampling from the seed; every set is a possible curve's points.
const FAMILIES: [&str; 11] = [
    "spline",
    "arc",
    "helix",
    "corners",
    "noisy",
    "closed",
    "eight",
    "cluster",
    "zigzag",
    "collinear",
    "repeats",
];

/// Increasing sample parameters on `[0, 1]`: even, random, or clustered so
/// that neighbouring gaps differ by up to nine orders of magnitude.
fn parameters(rng: &mut Seeded, count: usize, clustered: bool) -> Vec<f64> {
    let mut gaps: Vec<f64> = (1..count)
        .map(|_| {
            if clustered && rng.unit() < 0.5 {
                10f64.powf(-rng.range(3.0, 9.0))
            } else {
                rng.range(0.2, 1.0)
            }
        })
        .collect();
    if rng.unit() < 0.3 && !clustered {
        gaps.iter_mut().for_each(|gap| *gap = 1.0);
    }
    let total: f64 = gaps.iter().sum();
    let mut t = vec![0.0];
    let mut sum = 0.0;
    for gap in gaps {
        sum += gap;
        t.push((sum / total).min(1.0));
    }
    t
}

/// A clamped cubic through random controls, evaluated by de Casteljau
/// on each of its Bezier pieces.
fn random_spline(rng: &mut Seeded, t: f64, controls: &[[f64; 3]]) -> [f64; 3] {
    let _ = rng;
    let pieces = (controls.len() - 1) / 3;
    let s = (t * pieces as f64).min(pieces as f64 - 1e-15);
    let piece = s.floor() as usize;
    let u = s - piece as f64;
    let mut p: Vec<[f64; 3]> = controls[3 * piece..=3 * piece + 3].to_vec();
    for level in 1..4 {
        for i in 0..4 - level {
            for axis in 0..3 {
                p[i][axis] = (1.0 - u) * p[i][axis] + u * p[i + 1][axis];
            }
        }
    }
    p[0]
}

fn generated(rng: &mut Seeded, family: &str, count: usize) -> Vec<Vector3> {
    let clustered = family == "cluster";
    let t = parameters(rng, count, clustered);
    let a = rng.range(0.5, 3.0);
    let b = rng.range(0.5, 3.0);
    let turns = rng.range(0.5, 4.0);
    let controls: Vec<[f64; 3]> = (0..10)
        .map(|_| {
            [
                rng.range(-1.0, 1.0),
                rng.range(-1.0, 1.0),
                rng.range(-1.0, 1.0),
            ]
        })
        .collect();
    let corners: Vec<[f64; 3]> = (0..rng.pick(&[2usize, 3, 5, 8]))
        .map(|_| {
            [
                rng.range(-1.0, 1.0),
                rng.range(-1.0, 1.0),
                rng.range(-1.0, 1.0),
            ]
        })
        .collect();
    let noise = 10f64.powf(-rng.range(1.0, 8.0));
    let direction = [
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
    ];
    let mut points: Vec<[f64; 3]> = t
        .iter()
        .map(|&t| match family {
            "spline" | "cluster" => random_spline(rng, t, &controls),
            "arc" => {
                let angle = turns * std::f64::consts::PI * t;
                [a * angle.cos(), a * angle.sin(), 0.0]
            }
            "helix" => {
                let angle = 2.0 * turns * std::f64::consts::PI * t;
                [a * angle.cos(), a * angle.sin(), b * t]
            }
            "corners" => {
                let s = t * (corners.len() - 1) as f64;
                let i = (s.floor() as usize).min(corners.len() - 2);
                let u = s - i as f64;
                std::array::from_fn(|k| (1.0 - u) * corners[i][k] + u * corners[i + 1][k])
            }
            "noisy" => {
                let jitter = [
                    rng.range(-1.0, 1.0),
                    rng.range(-1.0, 1.0),
                    rng.range(-1.0, 1.0),
                ];
                std::array::from_fn(|k| direction[k] * t + noise * jitter[k])
            }
            "closed" => {
                let angle = 2.0 * std::f64::consts::PI * t;
                [a * angle.cos(), b * angle.sin(), 0.1 * (3.0 * angle).sin()]
            }
            "eight" => {
                let angle = 2.0 * std::f64::consts::PI * t;
                [a * angle.sin(), b * angle.sin() * angle.cos(), 0.0]
            }
            "zigzag" => [t, if rng.unit() < 0.5 { 0.0 } else { a * 0.01 }, 0.0],
            "collinear" => std::array::from_fn(|k| direction[k] * t),
            "repeats" => {
                let angle = turns * std::f64::consts::PI * t;
                [a * angle.cos(), a * angle.sin(), b * t]
            }
            _ => unreachable!("family"),
        })
        .collect();
    if family == "closed" {
        let first = points[0];
        *points.last_mut().unwrap() = first;
    }
    if family == "repeats" && count > 3 {
        // Repeat some neighbours exactly, and come back to earlier points.
        for _ in 0..count / 4 {
            let i = 1 + (rng.next() % (count as u64 - 2)) as usize;
            points[i] = points[i - 1];
        }
        let j = (rng.next() % count as u64) as usize;
        points.push(points[j]);
    }
    points
        .into_iter()
        .map(|[x, y, z]| Vector3::new(x, y, z))
        .collect()
}

/// ROADMAP 6.10 P12 and COVERAGE C7: least-squares fitting within a stated
/// tolerance builds on a generated set without refusing possible geometry.
///
/// The set is frozen by its seed: 11 families of point sets (random
/// splines, arcs, helices, polygons with corners, noisy lines, closed
/// loops, self-crossing loops, clustered samples, zigzags, collinear points
/// and sets with repeated points), each at 2 to 500 points, scaled from
/// 1e-3 to 1e4, moved up to 1e5 from the origin, at degrees 1 to 17, with
/// every parameterization, at tolerances from a tenth of the set's size
/// down to 1e-10 of it. A curve through the points exists for each, so
/// every tolerance the data's rounding allows is possible: one above
/// `2^12 (p + 2)` roundings of the largest coordinate. Each must fit with
/// its bound within the tolerance, and every point must lie within the
/// tolerance of the curve at the parameter the fit gives it, evaluated here.
#[test]
fn a_generated_set_fits_within_each_possible_tolerance() {
    let mut rng = Seeded(0x0006_0010_0012_c7c7);
    let mut cases = 0;
    let mut lowered = 0;
    let mut failures = Vec::new();
    for case in 0..3000 {
        let family = FAMILIES[case % FAMILIES.len()];
        let count = rng.pick(&[2usize, 3, 4, 7, 20, 60, 150, 500]);
        let degree = rng.pick(&[1usize, 2, 3, 3, 5, 7, 9, 17]);
        let parameterization = rng.pick(&[
            Parameterization::Uniform,
            Parameterization::ChordLength,
            Parameterization::Centripetal,
        ]);
        let scale = rng.pick(&[1e-3, 1.0, 1.0, 1e2, 1e4]);
        let offset = if rng.unit() < 0.3 {
            [
                rng.range(-1e5, 1e5),
                rng.range(-1e5, 1e5),
                rng.range(-1e5, 1e5),
            ]
        } else {
            [0.0; 3]
        };
        let relative = rng.pick(&[1e-1, 1e-3, 1e-6, 1e-8, 1e-10]);
        let points: Vec<Vector3> = generated(&mut rng, family, count)
            .into_iter()
            .map(|p| {
                Vector3::new(
                    offset[0] + scale * p.x,
                    offset[1] + scale * p.y,
                    offset[2] + scale * p.z,
                )
            })
            .collect();
        let largest = points.iter().map(|p| p.length()).fold(0.0, f64::max);
        let floor = 4096.0 * (degree as f64 + 2.0) * f64::EPSILON * largest;
        let tolerance = relative * scale;
        if tolerance <= floor {
            continue;
        }
        if points.windows(2).all(|w| w[0] == w[1]) {
            continue;
        }
        cases += 1;
        let name = format!(
            "case {case}: {family}, {count} points, degree {degree}, {parameterization:?}, scale {scale}, offset {}, tolerance {tolerance:e}",
            offset[0] != 0.0
        );
        match approximate_within(&points, degree, parameterization, tolerance, points.len()) {
            Ok(fit) if fit.bound <= tolerance => {
                if fit.curve.degree() > degree {
                    failures.push(format!("{name}: degree {}", fit.curve.degree()));
                    continue;
                }
                if fit.curve.degree() < degree.min(points.len() - 1) {
                    lowered += 1;
                }
                let knots = fit.curve.knots();
                let p = fit.curve.degree();
                let (low, high) = (knots[p], knots[knots.len() - 1 - p]);
                let order = fit.parameters.len() == points.len()
                    && fit.parameters.windows(2).all(|pair| pair[0] <= pair[1])
                    && fit.parameters.iter().all(|&u| low <= u && u <= high);
                if !order {
                    failures.push(format!("{name}: parameters out of order or domain"));
                    continue;
                }
                for (point, &u) in points.iter().zip(&fit.parameters) {
                    let distance = fit.curve.evaluate_point(u).unwrap().distance(*point);
                    if distance > tolerance + 64.0 * f64::EPSILON * largest {
                        failures.push(format!(
                            "{name}: a point is {distance:e} from the curve at its parameter"
                        ));
                        break;
                    }
                }
            }
            Ok(fit) => failures.push(format!("{name}: bound {:e}", fit.bound)),
            Err(fault) => failures.push(format!("{name}: {fault:?}")),
        }
    }
    assert!(cases >= 2000, "the generated set lost cases: {cases}");
    eprintln!("{cases} cases; {lowered} met the tolerance at a lower degree");
    assert!(
        failures.is_empty(),
        "{} of {cases} fits refused or missed the tolerance:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
