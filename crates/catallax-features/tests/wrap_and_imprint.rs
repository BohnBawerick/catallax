//! Wrap, imprint and rounds with one radius on a part opened with a loose corner: a 20 by
//! 16 by 6 plate with a bore of radius 3. Weights are from formulas; each answer opens
//! again with the same weight, and one more step is taken after it.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_incremental_outcome,
    evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{OriginPattern, Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;

const LOOSE: &[u8] = include_bytes!("fixtures/bored-block.step");

fn opened() -> (StepId, Arc<OpenedStep>) {
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let opened = open_step(LOOSE, &sha256_hex(LOOSE), &step, Default::default(), dec).unwrap();
    (step, Arc::new(opened))
}

/// The name of the flat face of the plate that looks along `way`.
fn face(way: [f64; 3]) -> Value {
    let (step, opened) = opened();
    let dec = &mut Decider::default();
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let named: Vec<Value> = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .collect();
    let looks = |name: &Value| {
        let pattern: OriginPattern = serde_json::from_value(name.clone()).unwrap();
        let found = solid.flat_face(&pattern).unwrap();
        found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
    };
    named.into_iter().find(looks).unwrap()
}

/// The volume of the plate after `steps`, which opens again with the same weight.
fn built(steps: &[Value]) -> Result<f64, String> {
    let mut all = vec![json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha256_hex(LOOSE)},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
    all.extend(steps.iter().cloned());
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "marked",
        "steps": all, "result": steps.last().unwrap()["id"]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let sha = sha256_hex(LOOSE);
    let files = ImportFiles::from([(sha.clone(), LOOSE)]);
    let (_, part) = opened();
    let parts = OpenedFiles::from([(sha, part)]);
    let (result, _) = with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &parts, &mut Decider::default())
    });
    let dec = &mut Decider::default();
    let EvaluationOutcome::Model(made) = result.map_err(|error| format!("{error:?}"))?;
    let part = made.opened().expect("a body within a tolerance");
    let volume = weigh_opened(part, 0, 1e-9, dec).unwrap().0.volume.value;
    let bytes = made.step_bytes().expect("a saved file");
    let step = StepId::new("again").unwrap();
    let again = open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec).unwrap();
    let reopened = weigh_opened(&again, 0, 1e-9, dec).unwrap().0.volume.value;
    assert!((volume - reopened).abs() < 1e-6, "{volume} {reopened}");
    Ok(volume)
}

fn near(what: &str, got: Result<f64, String>, expected: f64) {
    let got = got.unwrap_or_else(|why| panic!("{what}: {why}"));
    assert!(
        (got - expected).abs() < 0.05,
        "{what}: {got} for {expected}"
    );
}

/// A sketch of the rectangle from x 4 to 8 and y -3 to 3, and a corner cut of 2 by 2
/// through the plate to take after it.
fn sketch() -> Value {
    json!({"id": "sketch", "op": "sketch",
    "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
    "loops": [[
        {"kind": "line", "id": "a", "to": ["8", "-3"]},
        {"kind": "line", "id": "b", "to": ["8", "3"]},
        {"kind": "line", "id": "c", "to": ["4", "3"]},
        {"kind": "line", "id": "d", "to": ["4", "-3"]}
    ]]})
}

fn wrap(mode: &str, height: Option<&str>) -> Value {
    let mut step = json!({"id": "wrap", "op": "wrap", "profile": "sketch", "body": "part",
        "face": face([0.0, 0.0, 1.0]), "mode": mode});
    if let Some(height) = height {
        step["height"] = json!(height);
    }
    step
}

fn corner_off(body: &str) -> [Value; 2] {
    [
        json!({"id": "corner", "op": "block", "size": ["2", "2", "10"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-10", "-8", "-2"]}}),
        json!({"id": "cut", "op": "boolean", "kind": "subtract", "target": body,
            "tool": "corner"}),
    ]
}

#[test]
fn a_sketch_is_raised_sunk_and_scribed_on_the_top_of_an_opened_plate() {
    let plate = 6.0 * (320.0 - 9.0 * PI);
    for (mode, height, more) in [
        ("emboss", Some("1"), 24.0),
        ("deboss", Some("1"), -24.0),
        ("scribe", None, 0.0),
    ] {
        let steps = [sketch(), wrap(mode, height)];
        near(mode, built(&steps), plate + more);
        let mut then = steps.to_vec();
        then.extend(corner_off("wrap"));
        near(mode, built(&then), plate + more - 24.0);
    }
}

#[test]
fn a_body_imprints_an_opened_plate_and_one_that_misses_is_refused() {
    let plate = 6.0 * (320.0 - 9.0 * PI);
    let tool = |x: &str| {
        json!({"id": "tool", "op": "block", "size": ["4", "6", "4"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": [x, "-3", "4"]}})
    };
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "tool": "tool"});
    near("imprint", built(&[tool("4"), mark.clone()]), plate);
    let mut then = vec![tool("4"), mark.clone()];
    then.extend(corner_off("mark"));
    near("then", built(&then), plate - 24.0);
    let why = built(&[tool("40"), mark]).unwrap_err();
    assert!(why.contains("imprint.no-contact"), "{why}");
}

#[test]
fn a_radius_that_stays_the_same_rounds() {
    let [x, y] = [face([1.0, 0.0, 0.0]), face([0.0, 1.0, 0.0])];
    let top = face([0.0, 0.0, 1.0]);
    let round = |end: &str| {
        json!({"id": "round", "op": "fillet_variable", "body": "part", "edges": [{
            "edge": {"between": [x, y]}, "from": {"faces": [x, y, top]},
            "radius": {"kind": "linear", "start": "1", "end": end}}]})
    };
    let plate = 6.0 * (320.0 - 9.0 * PI);
    near(
        "round",
        built(&[round("1")]),
        plate - 6.0 * (1.0 - PI / 4.0),
    );
}

/// The volume that a round takes off a clean 20 by 16 by 6 block by the exact construction.
fn exactly_off(round: Value) -> f64 {
    let steps = [
        json!({"id": "block", "op": "block", "size": ["20", "16", "6"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-10", "-8", "0"]}}),
        round,
    ];
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "clean",
        "steps": steps, "result": "round"});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let EvaluationOutcome::Model(made) =
        evaluate_incremental_outcome(&recipe, None, &Default::default(), dec).unwrap();
    let solid = EditSolid::of_model(made.model(), made.body(), dec).unwrap();
    20.0 * 16.0 * 6.0 - solid.weigh(1e-9, dec).unwrap().volume.value
}

#[test]
fn a_changing_radius_takes_off_what_it_does_on_a_clean_block() {
    let [x, y] = [face([1.0, 0.0, 0.0]), face([0.0, 1.0, 0.0])];
    let top = face([0.0, 0.0, 1.0]);
    let side = |face: &str| json!({"step": "block", "role": {"side": {"segment": face}}});
    let variable = |body: &str, x: &Value, y: &Value, top: &Value| {
        json!({"id": "round", "op": "fillet_variable", "body": body, "edges": [{
            "edge": {"between": [x, y]}, "from": {"faces": [x, y, top]},
            "radius": {"kind": "linear", "start": "1", "end": "2"}}]})
    };
    let [east, north] = [side("x_max"), side("y_max")];
    let cap = json!({"step": "block", "role": "end"});
    let plate = 6.0 * (320.0 - 9.0 * PI);
    let off = exactly_off(variable("block", &east, &north, &cap));
    assert!(off > 1.0, "{off}");
    let loose = variable("part", &x, &y, &top);
    near("variable", built(std::slice::from_ref(&loose)), plate - off);
    let mut then = vec![loose];
    then.extend(corner_off("round"));
    near("then", built(&then), plate - off - 24.0);
    let smooth = json!({"id": "round", "op": "fillet_g2", "body": "part",
        "edges": [{"between": [x, y]}], "radius": "2"});
    let why = built(&[smooth]).unwrap_err();
    assert!(why.contains("fillet.tolerant-g2"), "{why}");
}

#[test]
fn a_path_imprints_the_top_of_an_opened_plate() {
    let plate = 6.0 * (320.0 - 9.0 * PI);
    // A line across the plate beside the bore, on the top face.
    let path = json!({"id": "line", "op": "path", "start": ["6", "-9", "6"],
        "segments": [{"kind": "line", "id": "across", "to": ["6", "9", "6"]}]});
    for direction in [Some(["0", "0", "1"]), None] {
        let mut mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
        if let Some(direction) = direction {
            mark["direction"] = json!(direction);
        }
        near("imprint", built(&[path.clone(), mark.clone()]), plate);
        let mut then = vec![path.clone(), mark];
        then.extend(corner_off("mark"));
        near("then", built(&then), plate - 24.0);
    }
}

const ROD: &[u8] =
    include_bytes!("../../catallax-app/tests/fixtures/counterbored-rod-as-splines.step");

/// The flat end of a turned part is a spline in its file and flat all the same.
#[test]
fn a_sketch_is_raised_on_the_spline_end_of_a_turned_part() {
    let sha = sha256_hex(ROD);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = Arc::new(open_step(ROD, &sha, &step, Default::default(), dec).unwrap());
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let end = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .find(|name| {
            let pattern: OriginPattern = serde_json::from_value(name.clone()).unwrap();
            let found = solid.flat_face(&pattern).unwrap();
            found.is_some_and(|(point, out)| out[2] > 0.999 && point[2] > 99.0)
        })
        .unwrap();
    let part = json!({"id": "part", "op": "import_step", "file": {"name": "rod.step", "sha256": sha},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}});
    let sketch = json!({"id": "sketch", "op": "sketch",
    "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
    "loops": [[
        {"kind": "line", "id": "a", "to": ["13", "-3"]},
        {"kind": "line", "id": "b", "to": ["13", "3"]},
        {"kind": "line", "id": "c", "to": ["9", "3"]},
        {"kind": "line", "id": "d", "to": ["9", "-3"]}
    ]]});
    let wrap = json!({"id": "wrap", "op": "wrap", "profile": "sketch", "body": "part",
        "face": end, "mode": "emboss", "height": "2"});
    let volume = |steps: &[Value]| {
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "rod",
            "steps": steps, "result": steps.last().unwrap()["id"]});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let files = ImportFiles::from([(sha.clone(), ROD)]);
        let parts = OpenedFiles::from([(sha.clone(), Arc::clone(&opened))]);
        let (built, _) = with_operation_budget(100_000_000, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &parts, &mut Decider::default())
        });
        let EvaluationOutcome::Model(made) = built.unwrap();
        let part = made.opened().unwrap();
        weigh_opened(part, 0, 1e-9, &mut Decider::default())
            .unwrap()
            .0
            .volume
            .value
    };
    let before = volume(std::slice::from_ref(&part));
    let after = volume(&[part, sketch, wrap]);
    assert!((after - before - 48.0).abs() < 0.05, "{before} {after}");
}

#[test]
fn a_path_that_stops_inside_a_face_is_refused() {
    let path = json!({"id": "line", "op": "path", "start": ["6", "-3", "6"],
        "segments": [{"kind": "line", "id": "short", "to": ["6", "3", "6"]}]});
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
    let why = built(&[path, mark]).unwrap_err();
    assert!(why.contains("imprint.path-end"), "{why}");
}

/// A sketch on a plane beside the bore wraps onto its wall, by arc length: 2 by 2 on a
/// radius of 3, raised or sunk by half a millimetre.
#[test]
fn a_sketch_wraps_onto_the_bore_of_an_opened_plate() {
    let (step, part) = opened();
    let dec = &mut Decider::default();
    let solid = EditSolid::of_opened(&part, &step, None, dec).unwrap();
    let bore = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .find(|name| {
            let pattern: OriginPattern = serde_json::from_value(name.clone()).unwrap();
            matches!(solid.round_face(&pattern), Ok(Some(_)))
        })
        .unwrap();
    // The plane x = 5, its sketch axes along y and z.
    let sketch = json!({"id": "sketch", "op": "sketch",
    "plane": {"rotation": ["1", "1", "1", "1"], "translation": ["5", "0", "0"]},
    "loops": [[
        {"kind": "line", "id": "a", "to": ["1", "2"]},
        {"kind": "line", "id": "b", "to": ["1", "4"]},
        {"kind": "line", "id": "c", "to": ["-1", "4"]},
        {"kind": "line", "id": "d", "to": ["-1", "2"]}
    ]]});
    let wrap = |mode: &str, height: Option<&str>| {
        let mut step = json!({"id": "wrap", "op": "wrap", "profile": "sketch", "body": "part",
            "face": bore, "mode": mode});
        if let Some(height) = height {
            step["height"] = json!(height);
        }
        step
    };
    let plate = 6.0 * (320.0 - 9.0 * PI);
    // A band of arc length 2 at radius 3 holds, over a depth of a half, that length at the
    // middle of the depth: inside the bore for a raised pad, outside it for a sunk one.
    let raised = 2.0 * 2.0 * 0.5 * (3.0 - 0.25) / 3.0;
    let sunk = 2.0 * 2.0 * 0.5 * (3.0 + 0.25) / 3.0;
    near(
        "emboss",
        built(&[sketch.clone(), wrap("emboss", Some("0.5"))]),
        plate + raised,
    );
    near(
        "deboss",
        built(&[sketch.clone(), wrap("deboss", Some("0.5"))]),
        plate - sunk,
    );
    near(
        "scribe",
        built(&[sketch.clone(), wrap("scribe", None)]),
        plate,
    );
    let mut then = vec![sketch, wrap("deboss", Some("0.5"))];
    then.extend(corner_off("wrap"));
    near("then", built(&then), plate - sunk - 24.0);
}
