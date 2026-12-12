use catallax_recipe::Recipe;
use serde_json::{Value, json};

/// A quadratic roof over the floor from (4,0) to (0,0), peaking at y = 2,
/// 3 and 2 at heights 0, 1 and 2.
pub(super) fn loft_steps() -> Vec<Value> {
    let fixture: Value =
        serde_json::from_str(include_str!("../fixtures/m10-smooth-loft.json")).unwrap();
    fixture["steps"].as_array().unwrap().clone()
}

pub(super) fn recipe(steps: Vec<Value>, result: &str) -> Recipe {
    let value =
        json!({"format":"catallax-recipe/5","name":"m10 box loft","steps":steps,"result":result});
    Recipe::parse(&value.to_string()).unwrap()
}
