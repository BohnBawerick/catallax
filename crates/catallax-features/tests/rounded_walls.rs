//! Shell and offset on six kinds of part: exact ones with rounds thinner and thicker than
//! the wall, one opened from a file with a loose corner, one with a fitted round and one with
//! a spline side. Every weight is from a formula.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;

/// A 20 x 16 x 6 mm block with a 6 mm bore, one corner 0.003 mm off its faces.
const LOOSE: &[u8] = include_bytes!("fixtures/bored-block.step");

type Built = Result<EvaluationOutcome, catallax_features::BuildError>;

/// A recipe built within the application's allowance, its imports taken as opened.
fn built(steps: &[Value]) -> (Built, catallax_numbers::OperationWork) {
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "walls",
        "steps": steps, "result": steps.last().unwrap()["id"]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let sha = sha256_hex(LOOSE);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = Arc::new(open_step(LOOSE, &sha, &step, Default::default(), dec).unwrap());
    let files = ImportFiles::from([(sha.clone(), LOOSE)]);
    let opened = OpenedFiles::from([(sha, opened)]);
    with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    })
}

/// The volume and area of an answer.
fn weight(outcome: EvaluationOutcome) -> (f64, f64) {
    let dec = &mut Decider::default();
    let weight = match outcome {
        EvaluationOutcome::Model(checkpoint) if checkpoint.checkpoint().is_some() => {
            let checkpoint = checkpoint.checkpoint().expect("matched as exact").clone();
            let built = checkpoint.into_built();
            EditSolid::of_model(&built.model, built.result, dec)
                .unwrap()
                .weigh(1e-9, dec)
                .unwrap()
        }
        EvaluationOutcome::Model(built) if built.opened().is_some() => {
            weigh_opened(built.opened().unwrap(), 0, 1e-9, dec)
                .unwrap()
                .0
        }
        EvaluationOutcome::Model(built) => {
            EditSolid::of_model(built.model().unwrap(), built.body().unwrap(), dec)
                .unwrap()
                .weigh(1e-9, dec)
                .unwrap()
        }
    };
    (weight.volume.value, weight.area.value)
}

fn weighed(steps: &[Value]) -> (f64, f64) {
    let (result, work) = built(steps);
    weight(result.unwrap_or_else(|error| panic!("{error:?}, {work:?}")))
}

fn then(part: &[Value], step: Value) -> Vec<Value> {
    part.iter().cloned().chain([step]).collect()
}

fn hollowed(part: &[Value], wall: &str) -> f64 {
    let body = &part.last().unwrap()["id"];
    weighed(&then(
        part,
        json!({"id": "walls", "op": "shell", "body": body, "thickness": wall}),
    ))
    .0
}

fn shrunk(part: &[Value], by: &str) -> f64 {
    let body = &part.last().unwrap()["id"];
    let step = json!({"id": "small", "op": "offset", "body": body, "distance": format!("-{by}")});
    weighed(&then(part, step)).0
}

fn near(what: &str, got: f64, expected: f64, within: f64) {
    assert!(
        (got - expected).abs() <= within,
        "{what}: {got} for {expected}"
    );
}

fn block() -> Value {
    json!({"id": "block", "op": "block", "size": ["40", "30", "20"],
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})
}

/// The block with its four upright edges rounded at 2 mm.
fn rounded_prism() -> Vec<Value> {
    let side = |face: &str| json!({"step": "block", "role": {"side": {"segment": face}}});
    let edges: Vec<Value> = ["x_max", "x_min"]
        .iter()
        .flat_map(|x| ["y_max", "y_min"].map(|y| json!({"between": [side(x), side(y)]})))
        .collect();
    vec![
        block(),
        json!({"id": "rounded", "op": "fillet", "body": "block", "radius": "2", "edges": edges}),
    ]
}

/// The area of a rectangle with its corners rounded.
fn section(a: f64, b: f64, r: f64) -> f64 {
    a * b - (4.0 - PI) * r.max(0.0).powi(2)
}

/// Walls thinner and thicker than the rounds: the thicker ones leave sharp corners inside.
#[test]
fn a_rounded_prism_is_hollowed_and_shrunk() {
    let part = rounded_prism();
    let outer = 20.0 * section(40.0, 30.0, 2.0);
    for (wall, t) in [("1", 1.0), ("3", 3.0)] {
        let inner = (20.0 - 2.0 * t) * section(40.0 - 2.0 * t, 30.0 - 2.0 * t, 2.0 - t);
        near("walls", hollowed(&part, wall), outer - inner, 1e-3);
        near("shrunk", shrunk(&part, wall), inner, 1e-3);
    }
}

#[test]
fn a_box_rounded_all_over_is_hollowed_and_shrunk() {
    let part = [
        block(),
        json!({"id": "rounded", "op": "fillet", "body": "block", "radius": "1", "edges": "all"}),
    ];
    let [a, b, c] = [38.0, 28.0, 18.0];
    let outer = a * b * c + 2.0 * (a * b + b * c + a * c) + PI * (a + b + c) + 4.0 / 3.0 * PI;
    let inner = 36.0 * 26.0 * 16.0;
    near("walls", hollowed(&part, "2"), outer - inner, 1e-2);
    near("shrunk", shrunk(&part, "2"), inner, 1e-2);
}

#[test]
fn a_part_opened_with_a_loose_corner_is_hollowed_and_shrunk() {
    let part = [json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha256_hex(LOOSE)},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
    let outer = 6.0 * (320.0 - 9.0 * PI);
    let inner = 4.0 * (18.0 * 14.0 - 16.0 * PI);
    near("walls", hollowed(&part, "1"), outer - inner, 0.1);
    near("shrunk", shrunk(&part, "1"), inner, 0.1);
}

#[test]
fn a_drilled_rounded_prism_is_hollowed_and_shrunk() {
    let part = then(
        &then(
            &rounded_prism(),
            json!({"id": "rod", "op": "cylinder", "radius": "4", "height": "30",
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["20", "15", "-5"]}}),
        ),
        json!({"id": "drilled", "op": "boolean", "kind": "subtract",
            "target": "rounded", "tool": "rod"}),
    );
    let outer = 20.0 * (section(40.0, 30.0, 2.0) - 16.0 * PI);
    let inner = 18.0 * (section(38.0, 28.0, 1.0) - 25.0 * PI);
    near("walls", hollowed(&part, "1"), outer - inner, 1e-2);
    near("shrunk", shrunk(&part, "1"), inner, 1e-2);
}

/// A thin wall holds its thickness times the area of the part, to a part in a hundred.
fn thin(part: &[Value]) {
    let (volume, area) = weighed(part);
    let wall = 0.05 * area;
    near("walls", hollowed(part, "1/20"), wall, 0.01 * wall);
    near("shrunk", volume - shrunk(part, "1/20"), wall, 0.01 * wall);
}

/// The rim of the owner's pocket is rounded by a rolling ball, and the round runs out into
/// the faces it meets: the band between two moved faces there starts from nothing.
#[test]
fn a_pocket_with_a_rounded_rim_is_hollowed_and_shrunk() {
    let pocket: Value =
        serde_json::from_str(include_str!("fixtures/owner-curved-pocket.json")).unwrap();
    let side = |step: &str, face: &str| json!({"step": step, "role": {"side": {"segment": face}}});
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .iter()
    .map(|(blank, tool)| json!({"between": [side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    let part = then(
        pocket["steps"].as_array().unwrap(),
        json!({"id": "round", "op": "fillet", "body": "pocket", "radius": "1", "edges": rim}),
    );
    thin(&part);
    // With a wall of half a millimetre too, as a user would ask for it.
    let (_, area) = weighed(&part);
    let wall = 0.5 * area;
    near("walls", hollowed(&part, "1/2"), wall, 0.02 * wall);
}

/// A flat face of a part opened with a loose corner is thickened to either side: the bore
/// goes through the plate.
#[test]
fn a_flat_face_of_an_opened_part_is_thickened() {
    let part = json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha256_hex(LOOSE)},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}});
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(LOOSE, &sha256_hex(LOOSE), &step, Default::default(), dec).unwrap();
    // The face of the top: the one with a bore through it that is highest.
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let keys: Vec<Value> = solid
        .origins()
        .flatten()
        .filter_map(|origin| serde_json::to_value(origin).ok())
        .collect();
    let mut volumes = Vec::new();
    for origin in keys {
        for side in ["front", "back"] {
            let steps = [
                part.clone(),
                json!({"id": "plate", "op": "thicken", "body": "part",
                    "faces": [{"face": origin}], "thickness": "2", "side": side}),
            ];
            let (result, _) = built(&steps);
            if let Ok(outcome) = result {
                volumes.push(weight(outcome).0);
            }
        }
    }
    // Six flat faces, each to both sides: the two with the bore hold 2 mm of 20 x 16 less
    // the bore, the others 2 mm of their rectangles. The wall of the bore is not flat.
    let plate = 2.0 * (320.0 - 9.0 * PI);
    for (area, count) in [(plate, 4), (2.0 * 120.0, 4), (2.0 * 96.0, 4)] {
        let found = volumes.iter().filter(|v| (**v - area).abs() <= 0.1).count();
        assert_eq!(found, count, "{area}: {volumes:?}");
    }
}

#[test]
fn a_spline_prism_is_hollowed_and_shrunk() {
    let part: Value =
        serde_json::from_str(include_str!("fixtures/spline-face-offset.json")).unwrap();
    let steps = part["steps"].as_array().unwrap();
    let mut part = steps[..steps.len() - 1].to_vec();
    // The prism is small: its wall and the rule of thumb are taken finer.
    part.truncate(2);
    let (volume, area) = weighed(&part);
    let wall = 0.01 * area;
    near("walls", hollowed(&part, "1/100"), wall, 0.02 * wall);
    near("shrunk", volume - shrunk(&part, "1/100"), wall, 0.02 * wall);
}
