//! The weight of an oblique rim fillet on a cylinder.
//!
//! The same bodies are built by SolidDraft's oblique fillet scenario and its
//! `fillet_contacts::oblique_rim_measures_and_exports` test: a cylinder of
//! diameter 10 and height 16 cut by an oblique prism, then rounded at radius 1
//! and 1/2 around the rim.

use catallax_features::evaluate;
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_numbers::{BudgetPolicy, Decider};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 100_000_000,
        ..Default::default()
    })
}

fn recipe(radius: &str) -> Value {
    json!({
        "format": "catallax-recipe/6",
        "name": "oblique cylinder fillet",
        "steps": [
            {"id": "sa", "op": "sketch",
             "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": [[{"id": "ca", "kind": "circle", "centre": ["0", "0"], "radius": "5"}]]},
            {"id": "a", "op": "extrude", "profile": "sa", "distance": "16"},
            {"id": "sb", "op": "sketch",
             "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "-30", "0"]},
             "loops": [[
                {"id": "e0", "kind": "line", "to": ["-30", "30.5"]},
                {"id": "e1", "kind": "line", "to": ["30", "-14.5"]},
                {"id": "e2", "kind": "line", "to": ["30", "40"]},
                {"id": "e3", "kind": "line", "to": ["-30", "40"]}
             ]]},
            {"id": "tool", "op": "extrude", "profile": "sb", "distance": "60", "direction": ["0", "1", "0"]},
            {"id": "cut", "op": "boolean", "kind": "subtract", "target": "a", "tool": "tool"},
            {"id": "round", "op": "fillet", "body": "cut", "radius": radius, "edges": [
                {"between": [{"step": "a", "role": {"side": {"segment": "ca"}}},
                             {"step": "tool", "role": {"side": {"segment": "e1"}}}]}
            ]}
        ],
        "result": "round"
    })
}

#[test]
fn an_oblique_rim_fillet_weighs_at_one_and_a_half() {
    for radius in ["1", "1/2"] {
        let value = recipe(radius);
        let recipe = Recipe::parse(&value.to_string()).unwrap();
        let mut dec = decider();
        let built = evaluate(&recipe, &mut dec).unwrap();
        let weight = weigh_body(&built.model, built.result, WITHIN, &mut dec).unwrap();
        assert!(weight.volume.value > weight.volume.error, "radius {radius}");
        assert!(weight.area.value > 0.0, "radius {radius}");
    }
}
