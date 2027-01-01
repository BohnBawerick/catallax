//! Later steps on smooth forms: cuts, a hole, a join and rounds on six parts.
//!
//! The volumes after cuts and joins are worked from the faces by an independent
//! program. Those with a hole or a round are OpenCASCADE 8.0.1's for the file
//! each part is written to (docs/evidence/cage-forms.md).

use catallax_features::form::form_surface;
use catallax_features::model_body::ModelBody;
use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::edit;
use catallax_measure::weigh::WITHIN;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Cage, FORMAT_V6, Recipe};
use catallax_shapes::form::FormFace;
use catallax_topology::numerical::DEFAULT_WORK;
use serde_json::{Value, json};
use std::sync::Arc;

#[allow(dead_code)]
mod form_cages;
use form_cages::fixture;

fn number(x: f64) -> String {
    format!("{x}")
}

fn block(id: &str, at: [f64; 3], size: [f64; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size.map(number),
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": at.map(number)}})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// Takes away all below a height, or all above it.
fn cut(id: &str, target: &str, height: f64, below: bool) -> [Value; 2] {
    let tool = format!("{id}-tool");
    let low = if below { height - 300.0 } else { height };
    [
        block(&tool, [-200.0, -200.0, low], [400.0, 400.0, 300.0]),
        boolean(id, "subtract", target, &tool),
    ]
}

/// A hole of 12 mm up from a height.
fn hole(id: &str, target: &str, at: [f64; 3], depth: Value) -> Value {
    json!({"id": id, "op": "hole", "target": target, "diameter": "12", "depth": depth, "tip": "flat",
        "at": [{"id": "h", "point": at.map(number), "direction": ["0", "0", "1"]}]})
}

/// The edge round a level cut: where a flat face meets each face of the form
/// that goes up from the height.
fn rim(cage: &Cage, height: f64, flat: &Value) -> Vec<Value> {
    let surface = form_surface(cage).unwrap();
    let crosses = |face: &&FormFace| {
        let heights: Vec<f64> = face.grid(40).iter().map(|(p, _)| p[2]).collect();
        let [low, high] = [f64::min, f64::max].map(|f| heights.iter().copied().reduce(f).unwrap());
        low < height + 1e-6 && height + 1e-6 < high
    };
    surface
        .faces
        .iter()
        .filter(crosses)
        .map(|face| json!({"between": [flat, {"step": "form", "role": {"form": {"face": face.id}}}]}))
        .collect()
}

fn round(id: &str, body: &str, radius: &str, edges: Vec<Value>) -> Value {
    json!({"id": id, "op": "fillet", "body": body, "radius": radius, "edges": edges})
}

fn flat(step: &str, role: &str) -> Value {
    json!({"step": step, "role": role})
}

fn mouth(step: &str, base: &str) -> Vec<Value> {
    vec![
        json!({"between": [flat(base, "end"), {"step": step, "role": {"hole": {"at": "h", "part": "wall"}}}]}),
    ]
}

fn build(name: &str, steps: &[Value]) -> Arc<ModelBody> {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": FORMAT_V6, "name": "part", "steps": steps, "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let (built, work) = with_operation_budget(DEFAULT_WORK, || {
        evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), &mut Decider::default())
    });
    match built {
        Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
        other => panic!("{name}: {other:?} {work:?}"),
    }
}

/// The volume over the result's own faces, and the error it states.
fn volume(result: &ModelBody) -> [f64; 2] {
    let opened = result.opened().unwrap();
    let mut sum = [0.0; 2];
    for i in 0..opened.bodies().len() {
        let dec = &mut Decider::default();
        let (weight, _) = edit::weigh_opened(opened, i, WITHIN, dec).unwrap();
        sum[0] += weight.volume.value;
        sum[1] += weight.volume.error;
    }
    sum
}

/// The volume is the expected one within the error it states and `digits`, what the
/// expected one itself is known to.
fn agrees(name: &str, result: &ModelBody, expected: f64, digits: f64) {
    let [found, error] = volume(result);
    let off = (found - expected).abs();
    println!(
        "{name}: off {:.1e}, stated {:.1e}",
        off / expected,
        error / expected
    );
    assert!(
        off <= error + digits * expected && error < 1e-4 * expected,
        "{name}: {found} give or take {error} for {expected}"
    );
}

/// Builds each stage on the steps before it and compares volumes.
fn check(part: &str, stages: Vec<(&str, Vec<Value>, f64)>) {
    let cage = serde_json::to_value(fixture(part)).unwrap();
    let mut steps = vec![json!({"id": "form", "op": "form", "cage": cage})];
    for (stage, more, expected) in stages {
        steps.extend(more);
        let name = format!("{part} {stage}");
        let result = build(&name, &steps);
        assert_eq!(result.opened().unwrap().bodies().len(), 1, "{name}");
        assert!(result.touches().is_empty(), "{name}");
        assert!(result.face_origins().values().all(|o| !o.is_empty()));
        agrees(&name, &result, expected, 1e-6);
    }
}

#[test]
fn the_palm_stone_is_cut_in_half() {
    let cut = cut("base", "form", 0.0, true).to_vec();
    check("palm-stone", vec![("cut", cut, 112_528.58)]);
}

#[test]
fn the_grip_takes_a_cut_a_hole_and_rounds() {
    let base = flat("base-tool", "end");
    let mut edges = rim(&fixture("grip"), 6.0, &base);
    edges.extend(mouth("bore", "base-tool"));
    let bore = hole("bore", "base", [0.0, 0.0, 6.0], json!({"blind": "80"}));
    check(
        "grip",
        vec![
            ("cut", cut("base", "form", 6.0, true).to_vec(), 98_195.14),
            ("hole", vec![bore], 89_147.36),
            ("round", vec![round("both", "bore", "2", edges)], 89_077.25),
        ],
    );
}

#[test]
fn the_pod_joins_a_plate() {
    let plate = block("plate", [-100.0, -45.0, -8.0], [200.0, 90.0, 8.0]);
    let half = cut("base", "form", 0.0, true).to_vec();
    check(
        "pod",
        vec![
            ("cut", half, 101_578.74),
            (
                "join",
                vec![plate.clone(), boolean("joined", "union", "plate", "base")],
                245_578.74,
            ),
        ],
    );
    // Sunk into the plate first, with what comes out below cut off after.
    let sunk = vec![plate, boolean("joined", "union", "form", "plate")];
    let [tool, trimmed] = cut("base", "joined", -8.0, true);
    check(
        "pod",
        vec![("sunk", [sunk, vec![tool, trimmed]].concat(), 245_578.74)],
    );
}

#[test]
fn the_joint_takes_a_cut_a_hole_and_a_round() {
    let bore = hole("bore", "base", [20.0, 20.0, 8.0], json!("through"));
    let round = round("mouth", "bore", "2", mouth("bore", "base-tool"));
    check(
        "joint",
        vec![
            ("cut", cut("base", "form", 8.0, true).to_vec(), 147_520.47),
            ("hole", vec![bore], 139_792.30),
            ("round", vec![round], 139_757.53),
        ],
    );
}

#[test]
fn the_mouse_and_the_bottle_are_cut_flat() {
    let base = cut("base", "form", 0.0, true).to_vec();
    check("mouse", vec![("cut", base, 143_154.25)]);
    let ends = [
        cut("base", "form", 5.0, true),
        cut("ends", "base", 200.0, false),
    ]
    .concat();
    check("bottle", vec![("cut", ends, 714_355.36)]);
}

/// The way on is for any body within a tolerance, not for forms. A twist keeps
/// the volume, and the bar's middle keeps its shape.
#[test]
fn a_twisted_bar_takes_a_cut_and_joins_a_plate() {
    let bar = [
        block("bar", [-10.0, -10.0, 0.0], [20.0, 20.0, 40.0]),
        json!({"id": "twisted", "op": "twist", "body": "bar",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "angle": "20", "length": "40"}),
    ];
    let cut = [
        block("tool", [-4.0, -3.0, 30.0], [8.0, 6.0, 20.0]),
        boolean("cut", "subtract", "twisted", "tool"),
    ];
    let plate = [
        block("plate", [-20.0, -20.0, -5.0], [40.0, 40.0, 10.0]),
        boolean("joined", "union", "twisted", "plate"),
    ];
    for (name, more, expected) in [
        ("cut", cut, 16_000.0 - 8.0 * 6.0 * 10.0),
        ("join", plate, 16_000.0 + 40.0 * 40.0 * 10.0 - 400.0 * 5.0),
    ] {
        let result = build(name, &[bar.as_slice(), &more].concat());
        assert_eq!(result.opened().unwrap().bodies().len(), 1, "{name}");
        agrees(name, &result, expected, 1e-9);
    }
}

/// A bend keeps the volume of a plate that lies evenly about its radius.
#[test]
fn a_bent_plate_is_cut_to_a_height() {
    let steps = [
        block("plate", [-15.0, 19.0, 0.0], [30.0, 2.0, 20.0]),
        json!({"id": "bent", "op": "bend", "body": "plate",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "toward": ["0", "1", "0"], "radius": "20"}),
        block("tool", [-50.0, -50.0, 15.0], [100.0, 100.0, 10.0]),
        boolean("cut", "subtract", "bent", "tool"),
    ];
    let result = build("bent plate", &steps);
    agrees("bent plate", &result, 30.0 * 2.0 * 15.0, 1e-9);
}
