//! A hole after a numerical fillet, through the build the application calls
//! (Checkpoint 2 decisions, section 4.5: "a hole after a numerical fillet
//! works").
//!
//! The part is the owner's pocket in a rounded profile, with the six edges
//! of the pocket's rim rounded at 1 mm. The exact builders refuse that
//! fillet and the rolling ball builds it, so the body has fitted faces and
//! tolerant edges beside its exact ones. The hole's tool is cut from it by
//! the Boolean of bodies with stored tolerances, so the result states one.
use catallax_features::{
    BuildError, EvaluationOutcome, NumericalFilletEvaluation, TolerantEvaluation,
    evaluate_incremental_outcome,
};
use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{Decider, OperationWork, with_operation_budget};
use catallax_recipe::{HolePart, Origin, Recipe, Role};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::Arc;

fn side(step: &str, segment: &str) -> Value {
    json!({"step": step, "role": {"side": {"segment": segment}}})
}

/// The pocket with its rim rounded, then `steps`.
fn rounded_pocket(steps: Vec<Value>) -> Recipe {
    rounded_on("pocket", Vec::new(), steps)
}

/// The pocket, then `first`, then its rim rounded on `body`, then `steps`.
fn rounded_on(body: &str, first: Vec<Value>, steps: Vec<Value>) -> Recipe {
    let mut recipe: Value =
        serde_json::from_str(include_str!("fixtures/owner-curved-pocket.json")).unwrap();
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| json!({"between": [side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    let all = recipe["steps"].as_array_mut().unwrap();
    all.extend(first);
    all.push(json!({"id": "round", "op": "fillet", "body": body, "radius": "1", "edges": rim}));
    let result = steps
        .last()
        .map_or(json!("round"), |step| step["id"].clone());
    all.extend(steps);
    recipe["result"] = result;
    Recipe::parse(&recipe.to_string()).unwrap()
}

/// The application's 100M allowance, as the ordinary no-display build gives.
fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

/// A drill along the part's length, from the end cap y = 0, 15 mm up and
/// 25 mm left of the middle: through both caps, away from the pocket.
fn lengthwise(depth: Value) -> Value {
    json!({"id": "drilled", "op": "hole", "target": "round",
        "at": [{"id": "a", "point": ["-25", "0", "15"], "direction": ["0", "-1", "0"]}],
        "diameter": "6", "depth": depth, "tip": "flat"})
}

fn rounded() -> Arc<NumericalFilletEvaluation> {
    match build(&rounded_pocket(Vec::new())).0 {
        Ok(EvaluationOutcome::Numerical(rounded)) => rounded,
        other => panic!("the rim fillet is built by the rolling ball: {other:?}"),
    }
}

fn drilled(steps: Vec<Value>) -> Arc<TolerantEvaluation> {
    let (outcome, work) = build(&rounded_pocket(steps));
    assert!(!work.exhausted, "{work:?}");
    match outcome {
        Ok(EvaluationOutcome::Tolerant(result)) => result,
        other => panic!("a hole in a body with tolerant entities states a tolerance: {other:?}"),
    }
}

/// How many faces carry each list of origins.
fn counted<'a>(origins: impl Iterator<Item = &'a Vec<Origin>>) -> BTreeMap<String, usize> {
    let mut out = BTreeMap::new();
    for origins in origins {
        *out.entry(format!("{origins:?}")).or_default() += 1;
    }
    out
}

/// The hole's parts among the faces' names.
fn parts(result: &TolerantEvaluation) -> Vec<HolePart> {
    result
        .face_origins()
        .values()
        .flatten()
        .filter_map(|origin| match &origin.role {
            Role::Hole { at, part } if at.to_string() == "a" => Some(*part),
            _ => None,
        })
        .collect()
}

#[test]
fn a_hole_after_a_numerical_fillet_builds() {
    let rounded = rounded();
    let result = drilled(vec![lengthwise(json!("through"))]);
    assert_eq!(result.opened().bodies().len(), 1);
    assert!(result.tolerance_mm() > &catallax_numbers::Rational::zero());
    assert!(result.step_bytes().is_some());
    // One wall is new, named as the hole's, and every other face keeps the
    // origins it had after the fillet: as many faces under each name as
    // before, and none besides.
    assert_eq!(parts(&result), [HolePart::Wall]);
    let before = counted(rounded.face_origins().values());
    let after = counted(result.face_origins().values().filter(|origins| {
        origins
            .iter()
            .all(|origin| origin.step.as_str() != "drilled")
    }));
    assert_eq!(after, before);
    // Every part of a drill, across the fitted rounds as well.
    let mut head = lengthwise(json!({"blind": "10"}));
    head["head"] = json!({"counterbore": {"diameter": "9", "depth": "3"}});
    head["tip"] = json!({"cone": "118"});
    let result = drilled(vec![head]);
    for part in [
        HolePart::CounterboreWall,
        HolePart::CounterboreFloor,
        HolePart::Wall,
        HolePart::Tip,
    ] {
        assert!(parts(&result).contains(&part), "{part:?}");
    }
}

/// A part with a countersunk hole has a cone. It is written with its fitted
/// rounds, and the file reads as the same solid.
#[test]
fn a_fitted_round_on_a_part_with_a_cone_is_written() {
    let mut sunk = lengthwise(json!("through"));
    sunk["id"] = json!("sunk");
    sunk["target"] = json!("pocket");
    sunk["head"] = json!({"countersink": {"diameter": "10", "angle": "90"}});
    let Ok(EvaluationOutcome::Numerical(rounded)) =
        build(&rounded_on("sunk", vec![sunk], Vec::new())).0
    else {
        panic!("the rim fillet is built by the rolling ball");
    };
    let dec = &mut Decider::default();
    let written = write_fitted(rounded.body(), None, dec);
    let written = written.unwrap();
    let text = std::str::from_utf8(&written.bytes).unwrap();
    assert_eq!(text.matches("CONICAL_SURFACE(").count(), 1);
    let opened = catallax_import::tolerant::opened::open_step(
        &written.bytes,
        &catallax_import::sha256_hex(&written.bytes),
        &catallax_recipe::StepId::new("part").unwrap(),
        Default::default(),
        dec,
    )
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    let tier = opened.bodies()[0].tier();
    assert_ne!(tier, catallax_import::tolerant::opened::Tier::SurfaceBody);
    let faces = rounded.body().definition().faces.len();
    assert_eq!(text.matches("ADVANCED_FACE(").count(), faces);
}

#[test]
fn a_bore_rim_is_rounded_after_the_hole() {
    let result = drilled(vec![
        lengthwise(json!("through")),
        json!({"id": "rim", "op": "fillet", "body": "drilled", "radius": "0.5",
            "edges": [{"between": [{"step": "blank"}, {"step": "drilled"}],
                "near": ["-23", "0", "17"]}]}),
    ]);
    let rims = result
        .face_origins()
        .values()
        .filter(|origins| origins.iter().any(|origin| origin.step.as_str() == "rim"))
        .count();
    assert!(rims > 0, "the rim nearest the point is rounded");
    // The whole of that rim and no other: a ring of the round's section,
    // about the bore's axis, is what the body has less than before. The
    // section is a square of side r less a quarter disc, and its middle is
    // 0.2234 r out from the bore's wall.
    let (bore, r) = (3.0, 0.5);
    let quarter = 1.0 - std::f64::consts::FRAC_PI_4;
    let out = (5.0 / 6.0 - std::f64::consts::FRAC_PI_4) / quarter;
    let ring = std::f64::consts::TAU * (bore + out * r) * quarter * r * r;
    let before = volume(&drilled(vec![lengthwise(json!("through"))]));
    let gone = before - volume(&result);
    assert!((gone - ring).abs() < 0.05 * ring, "{gone} for {ring}");
}

/// The volume inside the display mesh of a result, to a thousandth of a
/// millimetre of chord.
fn volume(result: &TolerantEvaluation) -> f64 {
    use catallax_import::tolerant::opened::BodyView;
    let opened = result.opened();
    let options = catallax_mesh::preview::PreviewOptions {
        chord_tolerance: catallax_numbers::Rational::parse("0.001").unwrap(),
        ..Default::default()
    };
    (0..opened.bodies().len())
        .map(|i| {
            let Some(BodyView::Tolerant { import, body }) = opened.body(i) else {
                panic!("a result is always a body with stored tolerances");
            };
            let mesh = catallax_mesh::preview::preview_tolerant_body(
                import,
                body,
                &options,
                &mut Decider::default(),
            )
            .unwrap();
            mesh.triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
                    (a[0] * (b[1] * c[2] - b[2] * c[1])
                        + a[1] * (b[2] * c[0] - b[0] * c[2])
                        + a[2] * (b[0] * c[1] - b[1] * c[0]))
                        / 6.0
                })
                .sum::<f64>()
        })
        .sum()
}

#[test]
fn a_rounded_body_is_repeated() {
    let result = drilled(vec![
        json!({"id": "again", "op": "pattern", "body": "round",
        "layout": {"linear": {"vector": ["100", "0", "0"], "count": 2}}}),
    ]);
    assert_eq!(result.opened().bodies().len(), 2);
}
