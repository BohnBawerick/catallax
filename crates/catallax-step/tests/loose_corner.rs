//! A corner of an opened part may lie off its spline edge by the file's accuracy.

use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::json;

fn written(model: &catallax_topology::Model, body: catallax_topology::BodyId) -> String {
    let mut text = Vec::new();
    catallax_step::write_step(
        model,
        &[body],
        &Default::default(),
        &mut Decider::default(),
        &mut text,
    )
    .unwrap();
    String::from_utf8(text).unwrap()
}

/// A corner moved by 1.5e-7 mm along the prism's straight side stays within what a body with
/// tolerances holds, and is no longer on the spline it ends.
#[test]
fn a_corner_just_off_its_spline_is_written_at_the_nearest_place() {
    let recipe = json!({"format": "catallax-recipe/6", "name": "bowed", "result": "prism", "steps": [
        {"id": "face", "op": "sketch",
         "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
         "loops": [[
            {"id": "a", "kind": "line", "to": ["10", "0"]},
            {"id": "b", "kind": "bezier", "controls": [["13", "3"], ["7", "7"]], "to": ["10", "10"]},
            {"id": "c", "kind": "line", "to": ["0", "10"]},
            {"id": "d", "kind": "line", "to": ["0", "0"]}
         ]]},
        {"id": "prism", "op": "extrude", "profile": "face", "distance": "4"}]});
    let dec = &mut Decider::default();
    let built =
        catallax_features::evaluate(&Recipe::parse(&recipe.to_string()).unwrap(), dec).unwrap();
    let text = written(&built.model, built.result);
    // The corner of the spline at the top: a vertex's own point, not a control of a curve.
    let corner = text
        .lines()
        .filter_map(|line| line.split_once("=VERTEX_POINT('',"))
        .map(|(_, rest)| rest.trim_end_matches(");").to_owned())
        .find(|point| {
            let start = format!("{point}=CARTESIAN_POINT('',(10.,10.,4.));");
            text.lines().any(|line| line == start)
        })
        .expect("the corner at the spline's top end");
    let moved = text.replace(
        &format!("{corner}=CARTESIAN_POINT('',(10.,10.,4.));"),
        &format!("{corner}=CARTESIAN_POINT('',(10.00000015,10.,4.));"),
    );
    assert_ne!(moved, text);
    let bytes = moved.into_bytes();
    let step = StepId::new("part").unwrap();
    let opened = open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), dec).unwrap();
    assert!(opened.exact(0).is_none(), "the body has tolerances");
    let solid = opened.solid(0, dec).unwrap();
    assert!(written(&solid.model, solid.body).contains("B_SPLINE"));
}
