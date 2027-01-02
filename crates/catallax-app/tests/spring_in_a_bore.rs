//! A coil spring through a bore of a plate joins it. The exact Boolean cannot prove the
//! helical wall apart from the bore, so the step goes on within a tolerance, as it does
//! anywhere, and the sweep build gives the body a file holds.

use catallax_app::numerical_sweeps;
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::Recipe;
use catallax_topology::numerical::NumericalOptions;
use serde_json::json;
use std::f64::consts::PI;

#[test]
fn a_spring_joins_the_plate_it_passes_through() {
    let pose =
        |rotation: [&str; 4], at: [&str; 3]| json!({"rotation": rotation, "translation": at});
    let level = ["1", "0", "0", "0"];
    let text = json!({"format": "catallax-recipe/5", "name": "spring plate", "result": "all", "steps": [
        {"id": "plate", "op": "block", "size": ["60", "60", "4"], "pose": pose(level, ["-30", "-30", "0"])},
        {"id": "tool", "op": "cylinder", "radius": "11", "height": "6", "pose": pose(level, ["0", "0", "-1"])},
        {"id": "hole", "op": "boolean", "kind": "subtract", "target": "plate", "tool": "tool"},
        {"id": "profile", "op": "sketch", "plane": pose(["1", "1", "0", "0"], ["0", "0", "0"]),
            "loops": [[{"kind": "circle", "id": "wire", "centre": ["8", "-6"], "radius": "3/2"}]]},
        {"id": "path", "op": "path", "start": ["8", "0", "-6"], "segments": [
            {"kind": "helix", "id": "coil", "centre": ["0", "0", "-6"], "axis": ["0", "0", "1"],
                "angle": "1440", "rise": "16"}]},
        {"id": "spring", "op": "sweep", "profile": "profile", "path": "path",
            "orientation": "rotation_minimising"},
        {"id": "all", "op": "boolean", "kind": "union", "target": "hole", "tool": "spring"},
    ]});
    let recipe = Recipe::parse(&text.to_string()).unwrap();
    let dec = &mut Decider::default();
    let (built, work) = catallax_numbers::with_operation_budget(100_000_000, || {
        numerical_sweeps::build(&recipe, NumericalOptions::default(), dec)
    });
    let body = built.unwrap_or_else(|why| panic!("{work:?}: {why}"));
    assert!(body.body().opened().is_some(), "a body within a tolerance");
    assert!(body.body().step_bytes().is_some(), "a file of it");
    let accuracy = Accuracy {
        relative: Rational::parse("1e-6").unwrap(),
        absolute: Rational::parse("1e-6").unwrap(),
    };
    let found = body.properties(&accuracy, &mut Decider::default()).unwrap();
    let found = found.fitted.volume.lo.to_f64_nearest();
    // The plate less its bore, and a wire of radius 1.5 along four turns.
    let plate = 60.0 * 60.0 * 4.0 - PI * 121.0 * 4.0;
    let spring = PI * 2.25 * 4.0 * (2.0 * PI * 8.0_f64).hypot(4.0);
    assert!((found - plate - spring).abs() < 0.01 * spring, "{found}");
}
