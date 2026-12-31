//! Shells and inward offsets of a convex spline prism (RECIPE.md section
//! 7.15) through the build the application calls,
//! `evaluate_incremental_outcome`. The prism is the arch of
//! `fixtures/spline-cap-shell.json`: a cubic Bezier from (0, 0) over (0, 4) and
//! (4, 4) to (4, 0), closed by its base and extruded 4 along z.
//!
//! Set `CATALLAX_SPLINE_SHELL_PROOF` to a directory to keep the STEP files for
//! the raw OpenCASCADE check in
//! `tools/step-regressions/test_spline_prism_shell.py`.
use catallax_features::model_body::ModelBody;
use catallax_features::{BuildError, EvaluationOutcome, evaluate, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_numbers::{Ball, Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{SplineSupport, Surface};
use catallax_topology::FaceId;
use serde_json::{Value, json};
use std::sync::Arc;

const ARCH: [[f64; 2]; 4] = [[0.0, 0.0], [0.0, 4.0], [4.0, 4.0], [4.0, 0.0]];

fn arch(last: Value) -> Recipe {
    let mut text: Value =
        serde_json::from_str(include_str!("fixtures/spline-cap-shell.json")).unwrap();
    text["steps"][2] = last;
    Recipe::parse(&text.to_string()).unwrap()
}

fn shell(open: &[&str], thickness: &str) -> Recipe {
    let open: Vec<Value> = open
        .iter()
        .map(|role| json!({"face": {"step": "stock", "role": role}}))
        .collect();
    arch(
        json!({"id": "shell", "op": "shell", "body": "stock", "open": open,
        "thickness": thickness}),
    )
}

fn inset(distance: &str) -> Recipe {
    arch(json!({"id": "shell", "op": "offset", "body": "stock", "distance": distance}))
}

/// The application's 100M allowance, as the ordinary no-display build gives.
fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

fn fitted_walls(recipe: &Recipe) -> Arc<ModelBody> {
    let (outcome, work) = build(recipe);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap() else {
        panic!("a spline prism shell builds only within a tolerance");
    };
    println!("{}: build {work:?}", recipe.name);
    result
}

fn faces(body: &ModelBody) -> Vec<FaceId> {
    body.model().faces_of_body(body.body())
}

fn inner(body: &ModelBody, face: FaceId) -> bool {
    let origins = body.model().face_origins(face);
    origins.iter().any(|o| matches!(o.role, Role::Inner { .. }))
}

fn arch_at(s: f64) -> [f64; 2] {
    let t = 1.0 - s;
    let b = [t * t * t, 3.0 * t * t * s, 3.0 * t * s * s, s * s * s];
    let mut p = [0.0; 2];
    for (weight, control) in b.iter().zip(ARCH) {
        p[0] += weight * control[0];
        p[1] += weight * control[1];
    }
    p
}

/// The distance from a section point to the arch, by dense sampling refined
/// by bisection on the parameter; shares nothing with the kernel.
fn arch_distance(p: [f64; 2]) -> f64 {
    let distance = |s: f64| {
        let q = arch_at(s);
        (q[0] - p[0]).hypot(q[1] - p[1])
    };
    let samples = 4000;
    let best = (0..=samples)
        .map(|i| i as f64 / samples as f64)
        .min_by(|a, b| distance(*a).total_cmp(&distance(*b)))
        .unwrap();
    let (mut lo, mut hi) = (
        (best - 1.0 / samples as f64).max(0.0),
        (best + 1.0 / samples as f64).min(1.0),
    );
    for _ in 0..200 {
        let (a, b) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
        if distance(a) < distance(b) {
            hi = b;
        } else {
            lo = a;
        }
    }
    distance((lo + hi) / 2.0)
}

fn ball(value: f64) -> Ball {
    Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), 128)
}

/// The admitted body exports, and every fitted wall is within its stated
/// bound, which is within rule T2's 1e-6 mm target. On a grid of each
/// fitted wall, the distance to the arch, found independently, is the
/// thickness within that bound.
fn check(name: &str, body: &ModelBody, count: usize, fitted: usize, thickness: f64) {
    assert_eq!(faces(body).len(), count, "{name}");
    let model = body.model();
    let bounds = body
        .offset_bounds()
        .expect("a fitted shell states its bounds");
    let target = Rational::from_f64_exact(1e-6).unwrap();
    let mut curved = 0;
    for face in faces(body) {
        assert!(!model.face_origins(face).is_empty());
        if let Some(bound) = body.face_bound(face) {
            assert!(*bound <= target, "{name}: {face:?} bound {bound}");
        }
        let surface = model.geom().surface(model.face(face).surface);
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = surface else {
            continue;
        };
        // A kept side lies on the arch; a fitted wall is the thickness from it.
        let (expected, bound) = match body.face_bound(face) {
            Some(bound) => {
                curved += 1;
                (thickness, bound.to_f64_nearest())
            }
            None => (0.0, 0.0),
        };
        let source = atlas.source();
        let [u, v] = source
            .domain()
            .map(|range| range.map(Rational::to_f64_nearest));
        for i in 0..=24 {
            for j in 0..=4 {
                let s = u[0] + (u[1] - u[0]) * i as f64 / 24.0;
                let t = v[0] + (v[1] - v[0]) * j as f64 / 4.0;
                let p = source
                    .evaluate(&ball(s), &ball(t), &Decider::default())
                    .unwrap();
                let p = [p[0].mid().to_f64_nearest(), p[1].mid().to_f64_nearest()];
                let error = (arch_distance(p) - expected).abs();
                assert!(
                    error <= bound + 1e-9,
                    "{name}: {error} at ({s}, {t}) over {bound}"
                );
            }
        }
    }
    assert_eq!(curved, fitted, "{name}");
    let (step, export) =
        with_operation_budget(100_000_000, || body.publish(&mut Decider::default()));
    assert!(!export.exhausted, "{export:?}");
    let step = step.unwrap();
    println!(
        "{name}: export {export:?}, tolerance {} mm, largest wall bound {} mm",
        body.tolerance_mm().to_f64_nearest(),
        bounds
            .faces
            .values()
            .max()
            .map_or(0.0, Rational::to_f64_nearest),
    );
    if let Ok(dir) = std::env::var("CATALLAX_SPLINE_SHELL_PROOF") {
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            std::path::Path::new(&dir).join(format!("{name}.step")),
            &step.bytes,
        )
        .unwrap();
    }
}

#[test]
fn an_arch_prism_shell_open_at_its_end_keeps_fitted_inner_walls() {
    let result = fitted_walls(&shell(&["end"], "1/2"));
    // Outside: arch, base, start cap and the rim at the end. Inside: the
    // fitted arch wall, the base wall and the floor.
    check("arch-shell-open-end", &result, 7, 1, 0.5);
    let walls = faces(&result).into_iter();
    assert_eq!(walls.filter(|face| inner(&result, *face)).count(), 3);
}

#[test]
fn an_arch_prism_open_at_both_caps_shells_to_a_tube() {
    let result = fitted_walls(&shell(&["start", "end"], "1/2"));
    check("arch-shell-open-caps", &result, 6, 1, 0.5);
}

#[test]
fn an_arch_prism_insets_with_a_fitted_arch() {
    let result = fitted_walls(&inset("-1/2"));
    check("arch-inset", &result, 4, 1, 0.5);
    // An offset keeps the names of the faces it moves.
    assert!(faces(&result).into_iter().all(|face| !inner(&result, face)));
}

#[test]
fn the_exact_evaluation_keeps_its_refusal() {
    let error = evaluate(&shell(&["end"], "1/2"), &mut Decider::default()).unwrap_err();
    let BuildError::Geometry { refusal, .. } = error else {
        panic!("{error:?}")
    };
    assert_eq!(refusal.code, "distance.unsupported-envelope");
}

#[test]
fn shells_the_fit_cannot_build_keep_named_refusals() {
    // The arch's tightest radius of curvature is 3/2, so the offset by 3/2 is not proved
    // free of folds.
    for (recipe, numerical) in [(shell(&["end"], "3/2"), "surface-body.offset-may-fold")] {
        let (outcome, _) = build(&recipe);
        let Err(BuildError::Geometry { refusal, .. }) = outcome else {
            panic!("{outcome:?}")
        };
        assert_eq!(refusal.code, "distance.unsupported-envelope");
        assert!(
            refusal.detail.contains(numerical)
                || refusal.causes().iter().any(|cause| cause.code == numerical),
            "{refusal:?}"
        );
    }
}

/// The volume of an answer within a tolerance.
fn volume(recipe: &Recipe) -> f64 {
    let (outcome, work) = build(recipe);
    let EvaluationOutcome::Tolerant(built) = outcome.unwrap() else {
        panic!("a body within a tolerance: {work:?}");
    };
    let dec = &mut Decider::default();
    weigh_opened(built.opened(), 0, 1e-9, dec)
        .unwrap()
        .0
        .volume
        .value
}

/// A closed shell has a void, which the fit cannot hold. It is built within a tolerance, and
/// it is what the prism has over itself moved in by the wall.
#[test]
fn a_closed_shell_of_the_arch_prism_is_what_lies_over_its_inset() {
    // The area under a cubic with these controls is 12 times 4 times 4 over 20.
    let prism = 4.0 * 48.0 / 5.0;
    let wall = volume(&shell(&[], "1/2"));
    let inner = prism - wall;
    // The inset lies inside a prism half a millimetre shorter at either end, and holds
    // the 1 by 1 by 3 box about the middle.
    assert!(inner > 3.0 && inner < 3.0 * 48.0 / 5.0, "{wall} of {prism}");
}
