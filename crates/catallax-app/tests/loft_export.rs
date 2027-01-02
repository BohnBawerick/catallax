//! A loft joined into a shelled box leaves spline faces with trims that are not rows of
//! their spline. Its file holds them on the same surface and reads back with its weight.

use catallax_app::{EvaluatedApplicationOutcome, build_incremental_with_files_without_display};
use catallax_features::loft_proposal;
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

fn recipe(steps: &[Value], result: &str) -> Recipe {
    let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "l", "steps": steps,
        "result": result});
    Recipe::parse(&text.to_string()).unwrap()
}

#[test]
fn a_loft_joined_to_the_floor_of_a_shelled_box_is_saved() {
    let pose = |at: [&str; 3]| json!({"rotation": ["1", "0", "0", "0"], "translation": at});
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    let mut steps = vec![
        json!({"id": "b", "op": "block", "size": ["40", "30", "20"],
            "pose": pose(["-20", "-15", "0"])}),
        json!({"id": "s", "op": "shell", "body": "b", "thickness": "2",
            "open": [{"face": {"step": "b", "role": "end"}}]}),
        json!({"id": "a", "op": "sketch", "plane": pose(["0", "0", "2"]), "loops": [[
            line("l0", ["18", "13"]), line("l1", ["-18", "13"]), line("l2", ["-18", "-13"]),
            line("l3", ["18", "-13"])]]}),
        json!({"id": "c", "op": "sketch", "plane": pose(["0", "0", "15"]), "loops": [[
            {"kind": "circle", "id": "o", "centre": ["0", "0"], "radius": "26/5"}]]}),
    ];
    let sections = [StepId::new("a").unwrap(), StepId::new("c").unwrap()];
    let dec = &mut Decider::default();
    let proposal = loft_proposal::propose(&recipe(&steps, "s"), &sections, dec).unwrap();
    steps.push(json!({"id": "x", "op": "loft", "shape": "ruled", "sections": proposal.sections}));
    steps.push(json!({"id": "u", "op": "boolean", "kind": "union", "target": "s", "tool": "x"}));
    let (built, _) = with_operation_budget(100_000_000, || {
        build_incremental_with_files_without_display(
            &recipe(&steps, "u"),
            None,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let EvaluatedApplicationOutcome::Model(made) = built.unwrap();
    let built = made.checkpoint().expect("an exact body").built();
    let mut file = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        dec,
        &mut file,
    )
    .unwrap();
    let sha = sha256_hex(&file);
    let again = StepId::new("again").unwrap();
    let again = open_step(&file, &sha, &again, Default::default(), dec).unwrap();
    let volume = weigh_opened(&again, 0, 1e-9, dec).unwrap().0.volume.value;
    // The box keeps 7152 mm3 and the loft adds the rest, as weighed on the exact body.
    assert!((volume - 12_461.364_620_7).abs() < 1e-3, "{volume}");
}
