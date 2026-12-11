//! The screw sweep orientation is a version 6 value.

use catallax_recipe::{FORMAT_V5, FORMAT_V6, Operation, Recipe, SweepOrientation};
use serde_json::json;

fn thread(format: &str) -> String {
    json!({"format": format, "name": "thread", "steps": [
        {"id": "profile", "op": "sketch", "plane": {
            "rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]
        }, "loops": [[{"kind": "circle", "id": "wire", "centre": ["8", "0"], "radius": "1/2"}]]},
        {"id": "path", "op": "path", "start": ["8", "0", "0"], "segments": [
            {"kind": "helix", "id": "turns", "centre": ["0", "0", "0"],
             "axis": ["0", "0", "1"], "angle": "720", "rise": "3"}
        ]},
        {"id": "thread", "op": "sweep", "profile": "profile", "path": "path",
         "orientation": "screw"}
    ], "result": "thread"})
    .to_string()
}

#[test]
fn a_screw_sweep_reads_in_version_6_only() {
    let recipe = Recipe::parse(&thread(FORMAT_V6)).unwrap();
    assert!(matches!(
        &recipe.steps[2].op,
        Operation::Sweep {
            orientation: SweepOrientation::Screw,
            ..
        }
    ));
    assert_eq!(Recipe::parse(&recipe.to_text()).unwrap(), recipe);
    let error = Recipe::parse(&thread(FORMAT_V5)).unwrap_err();
    assert!(
        format!("{error:?}").contains("screw sweeps require catallax-recipe/6"),
        "{error:?}"
    );
}
