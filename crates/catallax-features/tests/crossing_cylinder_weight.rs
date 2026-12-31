//! The weight of a crossing pair of cylinders rounded along their meeting.
//!
//! The same body is built by SolidDraft's `crossing_cylinder_loop` test from two
//! sketched circles, extruded along z and -y. The boundary of the rounded face is
//! drawn the right way round; weighing the solid must read it that way.

use catallax_features::evaluate;
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_numbers::{BudgetPolicy, Decider};
use catallax_recipe::Recipe;
use serde_json::json;

fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 100_000_000,
        ..Default::default()
    })
}

#[test]
fn a_rounded_crossing_of_two_cylinders_weighs() {
    let value = json!({
        "format": "catallax-recipe/6",
        "name": "crossing cylinders",
        "steps": [
            {"id": "sa", "op": "sketch",
             "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": [[{"id": "ca", "kind": "circle", "centre": ["0", "0"], "radius": "10"}]]},
            {"id": "a", "op": "extrude", "profile": "sa", "distance": "40"},
            {"id": "sb", "op": "sketch",
             "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "20", "0"]},
             "loops": [[{"id": "cb", "kind": "circle", "centre": ["8", "20"], "radius": "4"}]]},
            {"id": "b", "op": "extrude", "profile": "sb", "distance": "40"},
            {"id": "joined", "op": "boolean", "kind": "union", "target": "a", "tool": "b"},
            {"id": "round", "op": "fillet", "body": "joined", "radius": "1/2", "edges": [
                {"between": [{"step": "a", "role": {"side": {"segment": "ca"}}},
                             {"step": "b", "role": {"side": {"segment": "cb"}}}]}
            ]}
        ],
        "result": "round"
    });
    let recipe = Recipe::parse(&value.to_string()).unwrap();
    let mut dec = decider();
    let built = evaluate(&recipe, &mut dec).unwrap();
    let weight = weigh_body(&built.model, built.result, WITHIN, &mut dec).unwrap();
    assert!(weight.volume.value > weight.volume.error);
    assert!(weight.area.value > 0.0);
}
