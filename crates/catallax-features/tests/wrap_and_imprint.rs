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
    let solid = EditSolid::of_model(made.model().unwrap(), made.body().unwrap(), dec).unwrap();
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
    let smooth = |body: &str, x: &Value, y: &Value| {
        json!({"id": "round", "op": "fillet_g2", "body": body,
            "edges": [{"between": [x, y]}], "radius": "2"})
    };
    let off = exactly_off(smooth("block", &east, &north));
    assert!(off > 1.0, "{off}");
    let loose = smooth("part", &x, &y);
    near("smooth", built(std::slice::from_ref(&loose)), plate - off);
    let mut then = vec![loose];
    then.extend(corner_off("round"));
    near("smooth then", built(&then), plate - off - 24.0);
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
    // A path read off a part to four places is a little off a slanted face.
    let path = json!({"id": "line", "op": "path", "start": ["6", "-9", "6.00004"],
        "segments": [{"kind": "line", "id": "across", "to": ["6", "9", "6.00004"]}]});
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
    near("off the face", built(&[path, mark]), plate);
    // And its ends a little short of the border that they are meant to lie on.
    let path = json!({"id": "line", "op": "path", "start": ["6", "-7.9995", "6"],
        "segments": [{"kind": "line", "id": "across", "to": ["6", "7.999", "6"]}]});
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
    near(
        "short of the border",
        built(&[path.clone(), mark.clone()]),
        plate,
    );
    let mut then = vec![path, mark];
    then.extend(corner_off("mark"));
    near("then", built(&then), plate - 24.0);
}

/// A path that turns over a sharp edge onto a second face, its corners typed a little
/// short of the edge, turns on the edge.
#[test]
fn a_path_over_an_edge_typed_a_little_beside_it_imprints() {
    let plate = 6.0 * (320.0 - 9.0 * PI);
    let line = |id: &str, to: [&str; 3]| json!({"kind": "line", "id": id, "to": to});
    let path = json!({"id": "line", "op": "path", "start": ["6", "-4", "6"], "segments": [
        line("a", ["9.9997", "-4", "5.9999"]),
        line("b", ["9.9999", "-4", "3"]),
        line("c", ["9.9999", "4", "3"]),
        line("d", ["9.9997", "4", "5.9999"]),
        line("e", ["6", "4", "6"]),
        line("f", ["6", "-4", "6"]),
    ]});
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
    near("over an edge", built(&[path, mark]), plate);
}

/// A path typed to four places that ends a hundredth of a millimetre off a face
/// which slants away from the one it runs on is farther than that from the edge
/// between the two, measured along the path, and ends on that edge all the same
/// (rule T8).
#[test]
fn a_path_that_ends_a_hair_off_a_slanted_face_reaches_the_edge_before_it() {
    let [top, north] = [face([0.0, 0.0, 1.0]), face([0.0, 1.0, 0.0])];
    // A bevel that takes 3 off the top and the square root of 3 off the side.
    // Its face slants 30 degrees from the top and meets it at y = 5.
    let bevel = json!({"id": "bevel", "op": "chamfer", "body": "part", "distance": "3",
        "other_distance": "1.7320508075688772", "edges": [{"between": [top, north]}]});
    let left = 6.0 * (320.0 - 9.0 * PI) - 0.5 * 3.0 * 3.0_f64.sqrt() * 20.0;
    let path = |to: &str| {
        json!({"id": "line", "op": "path", "start": ["6", "-9", "6"],
            "segments": [{"kind": "line", "id": "across", "to": ["6", to, "6"]}]})
    };
    let mark = json!({"id": "mark", "op": "imprint", "target": "bevel", "path": "line"});
    // 0.0198 short of the edge along the top is 0.0099 off the slanted face.
    let steps = [bevel.clone(), path("4.9802"), mark.clone()];
    near("a hair off the slanted face", built(&steps), left);
    // 0.03 short of it is 0.015 off that face, and no longer on it: the path
    // stops inside the top.
    let why = built(&[bevel, path("4.97"), mark]).unwrap_err();
    assert!(why.contains("boolean.imprint-open-end"), "{why}");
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
    assert!(why.contains("boolean.imprint-open-end"), "{why}");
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
            solid.flat_face(&pattern).unwrap().is_none()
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

/// The arc of an extruded sketch takes a radius that grows from 1 to 2, on the part
/// written to a file and opened as on the part itself. The part's segment `flat` ends at
/// the arc, which is segment `arc`; `corner` is moved in the file, and a cube of side 1
/// cut out at `cube` comes off whole.
fn round_an_arc(loops: Value, [flat_side, arc]: [&str; 2], corner: [&str; 2], cube: [&str; 3]) {
    let steps = [
        json!({"id": "sketch", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
            "loops": [loops]}),
        json!({"id": "quarter", "op": "extrude", "profile": "sketch", "distance": "8"}),
    ];
    let recipe = |steps: &[Value]| {
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "quarter",
            "steps": steps, "result": steps.last().unwrap()["id"]});
        Recipe::parse(&recipe.to_string()).unwrap()
    };
    let round = |body: &str, faces: [Value; 3]| {
        let [a, b, cap] = faces;
        json!({"id": "round", "op": "fillet_variable", "body": body, "edges": [{
            "edge": {"between": [b, cap]}, "from": {"faces": [a, b, cap]},
            "radius": {"kind": "linear", "start": "1", "end": "2"}}]})
    };
    let own = |face: &str| json!({"step": "quarter", "role": {"side": {"segment": face}}});
    let dec = &mut Decider::default();
    let exact = |steps: &[Value], dec: &mut Decider| {
        let EvaluationOutcome::Model(made) =
            evaluate_incremental_outcome(&recipe(steps), None, &Default::default(), dec).unwrap();
        made
    };
    let plain = exact(&steps, dec);
    let weigh = |made: &catallax_features::model_body::ModelBody, dec: &mut Decider| {
        let solid = EditSolid::of_model(made.model().unwrap(), made.body().unwrap(), dec).unwrap();
        solid.weigh(1e-9, dec).unwrap().volume.value
    };
    let top = json!({"step": "quarter", "role": "end"});
    let mut rounded = steps.to_vec();
    rounded.push(round("quarter", [own(flat_side), own(arc), top]));
    let off = weigh(&plain, dec) - weigh(&exact(&rounded, dec), dec);
    assert!(off > 1.0, "{off}");
    let mut file = Vec::new();
    catallax_step::write_step(
        plain.model().unwrap(),
        &[plain.body().unwrap()],
        &Default::default(),
        dec,
        &mut file,
    )
    .unwrap();
    // One corner moved, so that the file opens as a part with tolerances.
    let file = String::from_utf8(file)
        .unwrap()
        .replacen(corner[0], corner[1], 1)
        .into_bytes();
    let sha = sha256_hex(&file);
    let step = StepId::new("part").unwrap();
    let part = Arc::new(open_step(&file, &sha, &step, Default::default(), dec).unwrap());
    let solid = EditSolid::of_opened(&part, &step, None, dec).unwrap();
    let names: Vec<Value> = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .collect();
    let pattern = |name: &Value| serde_json::from_value::<OriginPattern>(name.clone()).unwrap();
    let curved = names
        .iter()
        .find(|name| solid.flat_face(&pattern(name)).unwrap().is_none())
        .unwrap()
        .clone();
    let flat = |way: [f64; 3]| {
        names
            .iter()
            .find(|name| {
                let found = solid.flat_face(&pattern(name)).unwrap();
                found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
            })
            .unwrap()
            .clone()
    };
    let (cap, side) = (flat([0.0, 0.0, 1.0]), flat([0.0, -1.0, 0.0]));
    let import = json!({"id": "part", "op": "import_step",
        "file": {"name": "q.step", "sha256": sha},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}});
    let volume = |steps: &[Value]| {
        let files = ImportFiles::from([(sha.clone(), &file[..])]);
        let parts = OpenedFiles::from([(sha.clone(), Arc::clone(&part))]);
        let (built, _) = with_operation_budget(100_000_000, || {
            evaluate_outcome_with_opened(
                &recipe(steps),
                None,
                &files,
                &parts,
                &mut Decider::default(),
            )
        });
        let EvaluationOutcome::Model(made) = built.unwrap();
        let dec = &mut Decider::default();
        let part = made.opened().unwrap();
        let volume = weigh_opened(part, 0, 1e-9, dec).unwrap().0.volume.value;
        // A changed part is saved and opens again to the same.
        if let Some(saved) = made.step_bytes() {
            let sha = sha256_hex(saved);
            let again = open_step(saved, &sha, &step, Default::default(), dec).unwrap();
            let reread = weigh_opened(&again, 0, 1e-9, dec).unwrap().0.volume.value;
            assert!((reread - volume).abs() < 1e-3, "{volume} {reread}");
        } else {
            assert_eq!(steps.len(), 1, "a changed part has a saved file");
        }
        volume
    };
    let before = volume(std::slice::from_ref(&import));
    let mut steps = vec![import, round("part", [side, curved, cap])];
    let after = volume(&steps);
    assert!(
        (before - after - off).abs() < 0.05,
        "{before} {after} {off}"
    );
    // One more step on it: a cube of side 1 is cut out at the centre.
    steps.push(json!({"id": "cube", "op": "block", "size": ["1", "1", "1"],
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": cube}}));
    steps.push(json!({"id": "cut", "op": "boolean", "kind": "subtract",
        "target": "round", "tool": "cube"}));
    let last = volume(&steps);
    assert!((after - last - 1.0).abs() < 0.05, "{after} {last}");
}

#[test]
fn a_changing_radius_runs_along_the_arc_of_an_opened_quarter_disc() {
    let loops = json!([
        {"kind": "line", "id": "a", "to": ["10", "0"]},
        {"kind": "arc", "id": "b", "centre": ["0", "0"], "to": ["0", "10"], "turn": "ccw"},
        {"kind": "line", "id": "c", "to": ["0", "0"]}
    ]);
    let corner = ["(10.,0.,0.)", "(10.003,0.,0.)"];
    round_an_arc(loops, ["a", "b"], corner, ["0", "0", "0"]);
}

/// The same round a half bore in the side of a block, where the material is outside.
#[test]
fn a_changing_radius_runs_along_the_arc_of_an_opened_half_bore() {
    let loops = json!([
        {"kind": "line", "id": "a", "to": ["10", "0"]},
        {"kind": "line", "id": "b", "to": ["10", "10"]},
        {"kind": "line", "id": "c", "to": ["-10", "10"]},
        {"kind": "line", "id": "d", "to": ["-10", "0"]},
        {"kind": "line", "id": "e", "to": ["-3", "0"]},
        {"kind": "arc", "id": "n", "centre": ["0", "0"], "to": ["3", "0"], "turn": "cw"}
    ]);
    let corner = ["(10.,10.,0.)", "(10.003,10.,0.)"];
    round_an_arc(loops, ["e", "n"], corner, ["-10", "9", "0"]);
}

/// The names of the faces of an opened part, each with the way it looks where it is flat.
fn looks(solid: &EditSolid) -> Vec<(Value, Option<[f64; 3]>)> {
    solid
        .origins()
        .flatten()
        .map(|origin| {
            let name = serde_json::to_value(origin).unwrap();
            let pattern: OriginPattern = serde_json::from_value(name.clone()).unwrap();
            let flat = solid.flat_face(&pattern).unwrap();
            (name, flat.map(|(_, out)| out))
        })
        .collect()
}

/// A square of 12 with a corner rounded at 6, 8 high, whose file has a corner moved by
/// 3 micrometres. `edit` changes the file first.
struct Dee {
    file: Vec<u8>,
    part: Arc<OpenedStep>,
    sha: String,
}

impl Dee {
    fn new(edit: impl Fn(String) -> String) -> Self {
        let steps = [
            json!({"id": "sketch", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
            "loops": [[
                {"kind": "line", "id": "a", "to": ["12", "0"]},
                {"kind": "line", "id": "b", "to": ["12", "6"]},
                {"kind": "arc", "id": "c", "centre": ["6", "6"], "to": ["6", "12"], "turn": "ccw"},
                {"kind": "line", "id": "d", "to": ["0", "12"]},
                {"kind": "line", "id": "e", "to": ["0", "0"]}
            ]]}),
            json!({"id": "dee", "op": "extrude", "profile": "sketch", "distance": "8"}),
        ];
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "dee",
            "steps": steps, "result": "dee"});
        let dec = &mut Decider::default();
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let EvaluationOutcome::Model(plain) =
            evaluate_incremental_outcome(&recipe, None, &Default::default(), dec).unwrap();
        let mut file = Vec::new();
        catallax_step::write_step(
            plain.model().unwrap(),
            &[plain.body().unwrap()],
            &Default::default(),
            dec,
            &mut file,
        )
        .unwrap();
        let file = String::from_utf8(file).unwrap();
        let moved = file.replacen("(0.,0.,0.)", "(0.003,0.,0.)", 1);
        assert_ne!(file, moved);
        let file = edit(moved).into_bytes();
        let sha = sha256_hex(&file);
        let step = StepId::new("part").unwrap();
        let part = Arc::new(open_step(&file, &sha, &step, Default::default(), dec).unwrap());
        Self { file, part, sha }
    }

    /// The face that looks along `way`, or the curved one.
    fn face(&self, way: Option<[f64; 3]>) -> Value {
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let solid = EditSolid::of_opened(&self.part, &step, None, dec).unwrap();
        let close = |out: &[f64; 3], way: [f64; 3]| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3);
        let found = looks(&solid).into_iter().find(|(_, out)| match (out, way) {
            (Some(out), Some(way)) => close(out, way),
            (out, way) => out.is_none() && way.is_none(),
        });
        found.unwrap().0
    }

    fn volume(&self, steps: &[Value]) -> Result<f64, String> {
        let mut all = vec![json!({"id": "part", "op": "import_step",
            "file": {"name": "dee.step", "sha256": self.sha},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
        all.extend(steps.iter().cloned());
        let last = all.last().unwrap()["id"].clone();
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "dee",
            "steps": all, "result": last});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let files = ImportFiles::from([(self.sha.clone(), &self.file[..])]);
        let parts = OpenedFiles::from([(self.sha.clone(), Arc::clone(&self.part))]);
        let (built, _) = with_operation_budget(100_000_000, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &parts, &mut Decider::default())
        });
        let EvaluationOutcome::Model(made) = built.map_err(|error| format!("{error:?}"))?;
        let part = made.opened().expect("a body within a tolerance");
        let weighed = weigh_opened(part, 0, 1e-9, &mut Decider::default()).unwrap();
        Ok(weighed.0.volume.value)
    }
}

/// What a round of a radius running from `from` to `to` takes off a square edge: along a
/// straight edge of length 6, or along the quarter arc of radius 6.
fn taken([from, to]: [f64; 2], arc: bool) -> f64 {
    let section = 1.0 - PI / 4.0;
    // How far the middle of what is taken off lies inside the edge, for a radius of 1.
    let middle = (10.0 - 3.0 * PI) / (12.0 - 3.0 * PI);
    let parts = 1000;
    let each = |k: i32| {
        let r = from + (to - from) * (f64::from(k) + 0.5) / f64::from(parts);
        let long = if arc {
            (6.0 - middle * r) * PI / 2.0
        } else {
            6.0
        };
        section * r * r * long / f64::from(parts)
    };
    (0..parts).map(each).sum()
}

#[test]
fn a_chain_of_edges_takes_the_law_of_each() {
    let dee = Dee::new(|file| file);
    let [a, b, d, top] = [
        [0.0, -1.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ]
    .map(|way| dee.face(Some(way)));
    let c = dee.face(None);
    let plain = 8.0 * (108.0 + 9.0 * PI);
    let text =
        |r: [f64; 2]| json!({"kind": "linear", "start": r[0].to_string(), "end": r[1].to_string()});
    // A changing arc between two constant lines, and one slope all along.
    for laws in [
        [[0.5, 0.5], [0.5, 2.5], [2.5, 2.5]],
        [[1.0, 1.3], [1.3, 1.7], [1.7, 2.0]],
    ] {
        let edge = |face: &Value, before: &Value, radius: [f64; 2]| {
            json!({"edge": {"between": [face, top]}, "from": {"faces": [before, face, top]},
                "radius": text(radius)})
        };
        let round = json!({"id": "round", "op": "fillet_variable", "body": "part",
            "edges": [edge(&b, &a, laws[0]), edge(&c, &b, laws[1]), edge(&d, &c, laws[2])]});
        let off = taken(laws[0], false) + taken(laws[1], true) + taken(laws[2], false);
        near(&format!("{laws:?}"), dee.volume(&[round]), plain - off);
    }
}

#[test]
fn a_wrap_that_reaches_the_axis_of_a_bore_is_refused() {
    let (step, part) = opened();
    let solid = EditSolid::of_opened(&part, &step, None, &mut Decider::default()).unwrap();
    let bore = looks(&solid)
        .into_iter()
        .find(|(_, out)| out.is_none())
        .unwrap()
        .0;
    let sketch = json!({"id": "sketch", "op": "sketch",
    "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "5", "0"]},
    "loops": [[
        {"kind": "line", "id": "a", "to": ["1/2", "2"]},
        {"kind": "line", "id": "b", "to": ["1/2", "4"]},
        {"kind": "line", "id": "c", "to": ["-1/2", "4"]},
        {"kind": "line", "id": "d", "to": ["-1/2", "2"]}
    ]]});
    for height in ["3", "9/2"] {
        let wrap = json!({"id": "wrap", "op": "wrap", "profile": "sketch", "body": "part",
            "face": bore, "mode": "emboss", "height": height});
        let why = built(&[sketch.clone(), wrap]).unwrap_err();
        assert!(why.contains("wrap.height"), "{height}: {why}");
    }
}
