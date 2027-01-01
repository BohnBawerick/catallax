//! The shell of a vase turned from a Bezier profile (RECIPE.md section 7.15),
//! through the build the application calls, `evaluate_incremental_outcome`.
//! The vase is `fixtures/bezier-revolution/vase-shell.json`: six cubic spans
//! from the axis at (0, 0) to (6, 46), closed by a flat top that the shell
//! opens, turned about the y axis and shelled 2 mm.
//!
//! Set `CATALLAX_REVOLVED_SHELL_PROOF` to a directory to keep the STEP file
//! for the OpenCASCADE check in
//! `tools/step-regressions/slow_revolved_vase_shell.py`.
use catallax_features::{BuildError, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{SplineSupport, Surface};
use serde_json::Value;

fn recipe() -> Recipe {
    Recipe::parse(include_str!("fixtures/bezier-revolution/vase-shell.json")).unwrap()
}

/// The outer wall's cubic spans in (radius, height), read from the recipe.
fn wall() -> Vec<[[f64; 2]; 4]> {
    let text: Value =
        serde_json::from_str(include_str!("fixtures/bezier-revolution/vase-shell.json")).unwrap();
    let point = |p: &Value| [0, 1].map(|i| p[i].as_str().unwrap().parse::<f64>().unwrap());
    let mut from = [0.0, 0.0];
    let mut spans = Vec::new();
    for segment in text["steps"][0]["loops"][0].as_array().unwrap() {
        if segment["kind"] != "bezier" {
            continue;
        }
        let controls = segment["controls"].as_array().unwrap();
        let to = point(&segment["to"]);
        spans.push([from, point(&controls[0]), point(&controls[1]), to]);
        from = to;
    }
    spans
}

fn bezier(c: &[[f64; 2]; 4], s: f64) -> [f64; 2] {
    let t = 1.0 - s;
    let b = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
    let mut p = [0.0; 2];
    for (weight, control) in b.iter().zip(c) {
        p[0] += weight * control[0];
        p[1] += weight * control[1];
    }
    p
}

/// The distance from a meridian point to the outer wall, by dense sampling
/// refined by a ternary search; shares nothing with the kernel.
fn wall_distance(spans: &[[[f64; 2]; 4]], p: [f64; 2]) -> f64 {
    let mut best = f64::INFINITY;
    for span in spans {
        let distance = |s: f64| {
            let q = bezier(span, s);
            (q[0] - p[0]).hypot(q[1] - p[1])
        };
        let samples = 2000;
        let start = (0..=samples)
            .map(|i| i as f64 / samples as f64)
            .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))
            .unwrap();
        let (mut lo, mut hi) = (
            (start - 1.0 / samples as f64).max(0.0),
            (start + 1.0 / samples as f64).min(1.0),
        );
        for _ in 0..200 {
            let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if distance(a) < distance(b) {
                hi = b;
            } else {
                lo = a;
            }
        }
        best = best.min(distance((lo + hi) / 2.0));
    }
    best
}

/// A binary64 point of a clamped B-spline by de Boor's algorithm.
fn spline_at(degree: usize, knots: &[f64], controls: &[[f64; 2]], u: f64) -> [f64; 2] {
    let n = controls.len();
    let mut span = degree;
    while span + 1 < n && knots[span + 1] <= u {
        span += 1;
    }
    let mut d: Vec<[f64; 2]> = (0..=degree).map(|j| controls[span - degree + j]).collect();
    for r in 1..=degree {
        for j in (r..=degree).rev() {
            let i = span - degree + j;
            let alpha = (u - knots[i]) / (knots[i + degree + 1 - r] - knots[i]);
            d[j] = [
                (1.0 - alpha) * d[j - 1][0] + alpha * d[j][0],
                (1.0 - alpha) * d[j - 1][1] + alpha * d[j][1],
            ];
        }
    }
    d[degree]
}

#[test]
fn vase_shell_builds_a_fitted_cavity_within_its_bound() {
    let recipe = recipe();
    let (outcome, work) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(&recipe, None, &Default::default(), &mut Decider::default())
    });
    println!("build {work:?}");
    assert!(!work.exhausted);
    let EvaluationOutcome::Model(body) = outcome.unwrap();
    assert!(
        body.checkpoint().is_none() && body.opened().is_none(),
        "a fitted body"
    );
    let model = body.model().unwrap();
    let faces = model.faces_of_body(body.body().unwrap());
    // Six kept walls, the rim in the opened plane and six cavity walls.
    assert_eq!(faces.len(), 13);
    let bounds = body.offset_bounds().expect("offset bounds");
    assert_eq!(bounds.faces.len(), 6);
    let spans = wall();
    let mut largest = 0.0_f64;
    for face in faces {
        let origins = model.face_origins(face);
        let surface = model.geom().surface(model.face(face).surface);
        let Surface::BSpline(SplineSupport::SplineRevolution(surface)) = surface else {
            panic!("{face:?} is not a revolved span");
        };
        let Some(bound) = body.face_bound(face) else {
            assert!(!matches!(origins[0].role, Role::Inner { .. }), "{face:?}");
            continue;
        };
        assert!(matches!(origins[0].role, Role::Inner { .. }), "{face:?}");
        let bound = bound.to_f64_nearest();
        assert!(bound <= 1e-6, "{face:?}: bound {bound}");
        let (degree, knots, controls) = surface.meridian();
        let knots: Vec<f64> = knots.iter().map(|k| k.to_f64_nearest()).collect();
        let controls: Vec<[f64; 2]> = controls
            .iter()
            .map(|p| [p[0].to_f64_nearest(), p[1].to_f64_nearest()])
            .collect();
        let (lo, hi) = (knots[0], knots[knots.len() - 1]);
        for i in 0..=64 {
            let u = lo + (hi - lo) * i as f64 / 64.0;
            let p = spline_at(degree, &knots, &controls, u);
            let gap = (wall_distance(&spans, p) - 2.0).abs();
            largest = largest.max(gap);
            assert!(gap <= bound + 1e-9, "{face:?} at {u}: {gap} over {bound}");
        }
    }
    println!("largest cavity distance error {largest:e} mm");
    let mut dec = Decider::default();
    let written = body.publish(&mut dec).unwrap();
    if let Ok(dir) = std::env::var("CATALLAX_REVOLVED_SHELL_PROOF") {
        std::fs::write(format!("{dir}/vase-shell.step"), &written.bytes).unwrap();
    }
}

fn shell_of_the_vase(open: bool, thickness: &str) -> Result<EvaluationOutcome, BuildError> {
    let mut text: Value =
        serde_json::from_str(include_str!("fixtures/bezier-revolution/vase-shell.json")).unwrap();
    if !open {
        text["steps"][2]["open"] = serde_json::json!([]);
    }
    text["steps"][2]["thickness"] = serde_json::json!(thickness);
    let recipe = Recipe::parse(&text.to_string()).unwrap();
    let (outcome, _) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(&recipe, None, &Default::default(), &mut Decider::default())
    });
    outcome
}

/// A closed shell leaves a void, which the fit's body cannot hold, so it is
/// built within a tolerance. The figure is the turned profile less the turned
/// region two millimetres inside its faces, integrated.
#[test]
fn a_closed_shell_of_the_vase_is_built_within_a_tolerance() {
    let EvaluationOutcome::Model(made) = shell_of_the_vase(false, "2").unwrap();
    let part = made.opened().expect("a body within a tolerance");
    let volume = weigh_opened(part, 0, 1e-9, &mut Decider::default())
        .unwrap()
        .0
        .volume
        .value;
    assert!((volume - 11700.19).abs() < 0.02, "{volume}");
}

#[test]
fn shells_the_fit_cannot_build_keep_named_refusals() {
    // The profile's tightest radius of curvature towards the material is about
    // 13, so the offset by 14 is not proved free of folds.
    let outcome = shell_of_the_vase(true, "14");
    let Err(BuildError::Geometry { refusal, .. }) = outcome else {
        panic!("{outcome:?}")
    };
    assert_eq!(refusal.code, "distance.unsupported-envelope");
    let why = "surface-body.offset-may-fold";
    assert!(
        refusal.detail.contains("not proved free of folds") || refusal.detail.contains(why),
        "{}",
        refusal.detail
    );
}
