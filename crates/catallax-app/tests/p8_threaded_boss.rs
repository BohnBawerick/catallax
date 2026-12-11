//! P8: a round thread swept as a screw and united with the boss it winds
//! round, then a spring swept the same way and united through the plate.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

const P8: &str = include_str!("../../../tools/checkpoint/phase2/P8-spring-threaded-boss.json");
const CASE: &str =
    include_str!("../../../tools/checkpoint/phase2/cases/P8-spring-threaded-boss.json");

/// The checkpoint recipe up to and including one step.
fn prefix(result: &str) -> Value {
    let mut input: Value = serde_json::from_str(P8).unwrap();
    let steps = input["steps"].as_array().unwrap().clone();
    let end = steps.iter().position(|step| step["id"] == result).unwrap();
    input["steps"] = steps[..=end].to_vec().into();
    input["result"] = result.into();
    input
}

fn build(
    recipe: Value,
    allowance: u64,
) -> (
    Result<numerical_sweeps::SweepBody, catallax_app::Error>,
    OperationWork,
) {
    let recipe: Recipe = serde_json::from_value(recipe).unwrap();
    with_operation_budget(allowance, || {
        numerical_sweeps::build(
            &recipe,
            NumericalOptions {
                tolerance_mm: Rational::from_ratio(1, 100).unwrap(),
                vertex_tolerance_mm: None,
            },
            &mut Decider::default(),
        )
    })
}

#[test]
fn the_thread_sweeps_with_a_proved_wall_bound() {
    let (built, work) = build(prefix("thread"), 20_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let checks = body.checks().values().next().unwrap();
    // Eight turns of nine spans, each a quarter of the round section.
    assert_eq!(checks.sections, 72);
    assert_eq!(body.body().counts().faces, 72 * 4 + 2);
    let bound = checks
        .proved_wall_bound_mm
        .expect("a screw sweep proves its wall bound");
    assert!(bound > 0.0 && bound <= 0.01 / 4.0, "{bound}");
}

#[test]
fn the_spring_sweeps_with_the_same_builder() {
    let mut recipe = prefix("spring");
    let steps = recipe["steps"].as_array().unwrap().clone();
    recipe["steps"] = steps[steps.len() - 3..].to_vec().into();
    let (built, work) = build(recipe, 20_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    // Five turns of nine spans.
    assert_eq!(body.body().counts().faces, 45 * 4 + 2);
}

#[test]
fn the_thread_unites_with_its_boss() {
    // On main this union refused with intersect.parametric-surface.
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let counts = body.body().counts();
    // Half of the thread's 288 wall faces lie outside the boss. The boss
    // wall is cut along two meridians, so no edge is left a whole ring.
    assert_eq!(counts.faces, 170, "{counts:?}");
    assert_eq!(counts.ring_edges, 0, "{counts:?}");
    let (file, step_work) = with_operation_budget(100_000_000, || {
        catallax_step::numerical::build(body.body(), &Default::default(), &mut Decider::default())
    });
    file.unwrap_or_else(|error| panic!("{step_work:?}: {error:?}"));
    assert!(!step_work.exhausted, "{step_work:?}");
}

#[test]
fn the_spring_unites_through_the_plate() {
    // On main this union refused with boolean.sampling-budget: the plate's
    // top face cuts 16 wall patches of the spring along curves that are not
    // rows, and the imprint could not sample the face they bound.
    let (built, work) = build(prefix("part"), 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let counts = body.body().counts();
    // The spring leaves the plate through one hole in its top face. Six of
    // its wall patches stay inside the plate and sixteen are cut in two.
    assert_eq!(counts.faces, 341, "{counts:?}");
    assert_eq!(counts.ring_edges, 0, "{counts:?}");
    let (file, step_work) = with_operation_budget(100_000_000, || {
        catallax_step::numerical::build(body.body(), &Default::default(), &mut Decider::default())
    });
    file.unwrap_or_else(|error| panic!("{step_work:?}: {error:?}"));
    assert!(!step_work.exhausted, "{step_work:?}");
}

#[test]
fn the_checkpoint_edit_builds() {
    // The head-to-head case's edit: spring rise 15 to 17.5.
    let case: Value = serde_json::from_str(CASE).unwrap();
    let edit = &case["edit"];
    let mut recipe = prefix("part");
    let step = recipe["steps"]
        .as_array()
        .unwrap()
        .iter()
        .position(|step| step["id"] == edit["step"])
        .unwrap();
    let mut target = &mut recipe["steps"][step];
    for key in edit["path"].as_array().unwrap() {
        target = match key.as_u64() {
            Some(index) => &mut target[index as usize],
            None => &mut target[key.as_str().unwrap()],
        };
    }
    assert_eq!(*target, json!("15"));
    *target = edit["value"].clone();
    let (built, work) = build(recipe, 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert_eq!(body.body().counts().faces, 343);
}

#[test]
fn screw_wall_properties_fit_a_request() {
    // On main either request exhausted 400M: a screw wall's weight depends
    // on both parameters, and only a weight in the profile parameter alone
    // had a path of one-variable integrals.
    let contains = |found: &catallax_measure::Enclosure, expected: f64| {
        found.lo.to_f64_nearest() <= expected + 1e-9 && found.hi.to_f64_nearest() >= expected - 1e-9
    };
    let pi = std::f64::consts::PI;
    // A round section of radius 0.6 turned 16 pi about the axis at radius 8.
    // The rise moves it in its own plane, so it adds no volume.
    let (built, work) = build(prefix("thread"), 20_000_000);
    let thread = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let (found, work) = with_operation_budget(100_000_000, || {
        thread.properties(&Accuracy::default(), &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(
        contains(&found.fitted.volume, 46.08 * pi * pi),
        "{:?}",
        found.fitted.volume
    );
    // The plate, the boss and the half of the section outside the boss wall.
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let threaded = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let accuracy = Accuracy {
        relative: Rational::parse("1e-9").unwrap(),
        absolute: Rational::parse("1e-9").unwrap(),
    };
    let (found, work) = with_operation_budget(100_000_000, || {
        threaded.properties(&accuracy, &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(
        contains(
            &found.fitted.volume,
            10_000.0 + 1282.304 * pi + 23.04 * pi * pi
        ),
        "{:?}",
        found.fitted.volume
    );
}

#[test]
fn a_screw_sweep_names_what_it_does_not_build() {
    let twisted = {
        let mut recipe = prefix("thread");
        recipe["steps"][5]["twist"] = json!("10");
        recipe
    };
    let touching = {
        // A pitch of one under a section 1.2 high: the turns would meet.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["rise"] = json!("8");
        recipe
    };
    let one_turn = {
        // At exactly one turn the end section sits one pitch above the start.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["angle"] = json!("360");
        recipe["steps"][4]["segments"][0]["rise"] = json!("1");
        recipe
    };
    let within_bound = {
        // 8.5 turns of pitch 1.201 under the section 1.2 high: the closing
        // part turn leaves less than twice the proved wall bound between turns.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["angle"] = json!("3060");
        recipe["steps"][4]["segments"][0]["rise"] = json!("20417/2000");
        recipe
    };
    let flat = {
        // A section in a plane square to the axis.
        let mut recipe = prefix("thread");
        recipe["steps"][3]["plane"]["rotation"] = json!(["1", "0", "0", "0"]);
        recipe
    };
    for (recipe, code) in [
        (twisted, "sweep.screw-path"),
        (touching, "sweep.screw-turns-meet"),
        (one_turn, "sweep.screw-turns-meet"),
        (within_bound, "sweep.screw-turns-meet"),
        (flat, "sweep.screw-section"),
    ] {
        let (built, _) = build(recipe, 20_000_000);
        let error = match built {
            Ok(_) => panic!("{code}: built"),
            Err(error) => format!("{error:?}"),
        };
        assert!(error.contains(code), "{code}: {error}");
    }
}
