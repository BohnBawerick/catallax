//! A hole whose numbers are a click's doubles has corners that lie halfway between two
//! of the file's decimals. The file is written all the same.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;

fn recipe(steps: &[Value]) -> Recipe {
    let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "p", "steps": steps,
        "result": steps.last().unwrap()["id"]});
    Recipe::parse(&text.to_string()).unwrap()
}

#[test]
fn a_changed_hole_through_an_opened_bored_block_is_saved() {
    let pose = |at: [&str; 3]| json!({"rotation": ["1", "0", "0", "0"], "translation": at});
    let bored = [
        json!({"id": "b", "op": "block", "size": ["40", "30", "15"], "pose": pose(["0", "0", "0"])}),
        json!({"id": "c", "op": "cylinder", "radius": "5", "height": "20",
            "pose": pose(["12", "15", "-1"])}),
        json!({"id": "d", "op": "boolean", "kind": "subtract", "target": "b", "tool": "c"}),
    ];
    let dec = &mut Decider::default();
    let EvaluationOutcome::Model(made) = evaluate_outcome_with_opened(
        &recipe(&bored),
        None,
        &ImportFiles::default(),
        &OpenedFiles::default(),
        dec,
    )
    .unwrap();
    let bytes = catallax_app::body_step(&made, dec).unwrap();
    let sha = sha256_hex(&bytes);
    let part = StepId::new("part").unwrap();
    let opened = Arc::new(open_step(&bytes, &sha, &part, Default::default(), dec).unwrap());
    // 13.333333333333334 + 4.800000000000001 / 2 is halfway at the 17th digit.
    let steps = [
        json!({"id": "part", "op": "import_step", "file": {"name": "p.step", "sha256": sha},
            "pose": pose(["0", "0", "0"])}),
        json!({"id": "h", "op": "hole", "target": "part", "diameter": "4.800000000000001",
            "tip": "flat", "depth": "through",
            "at": [{"id": "a", "point": ["13.333333333333334", "0", "7.499999999999999"],
                "direction": ["0", "1", "0"]}]}),
    ];
    let files = ImportFiles::from([(sha.clone(), &bytes[..])]);
    let parts = OpenedFiles::from([(sha.clone(), opened)]);
    let (built, _) = with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(
            &recipe(&steps),
            None,
            &files,
            &parts,
            &mut Decider::default(),
        )
    });
    let EvaluationOutcome::Model(made) = built.unwrap();
    let (file, work) = with_operation_budget(100_000_000, || {
        catallax_app::body_step(&made, &mut Decider::default())
    });
    assert!(file.is_ok(), "{:?}", file.err());
    assert!(work.used < 10_000_000, "{work:?}");
}
