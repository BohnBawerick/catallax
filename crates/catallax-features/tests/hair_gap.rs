//! A union that leaves two bodies apart by less than the modelling tolerance says so.
//! Its faces and its volume are those of two bodies anywhere, so nothing else would.

use catallax_features::evaluate;
use catallax_numbers::Decider;
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn pose(at: [&str; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at})
}

/// The marks and the lumps of the union of the last two bodies of `steps`.
fn union(mut steps: Vec<Value>, [target, tool]: [&str; 2]) -> (usize, Vec<String>) {
    steps.push(json!({"id":"u","op":"boolean","kind":"union","target":target,"tool":tool}));
    let text = json!({"format":"catallax-recipe/6","name":"gap","steps":steps,"result":"u"});
    let recipe = Recipe::parse(&text.to_string()).unwrap();
    let built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let body = built.model.body(built.result);
    let marks = body
        .marks
        .iter()
        .map(|mark| mark.code.to_string())
        .collect();
    (built.model.counts(built.result).lumps, marks)
}

/// A rod of radius 5 in a bore of the given radius through a plate.
fn rod_in_bore(bore: &str) -> (usize, Vec<String>) {
    let steps = vec![
        json!({"id":"block","op":"block","size":["30","30","4"],"pose":pose(["-15","-15","0"])}),
        json!({"id":"drill","op":"cylinder","radius":bore,"height":"6","pose":pose(["0","0","-1"])}),
        json!({"id":"plate","op":"boolean","kind":"subtract","target":"block","tool":"drill"}),
        json!({"id":"rod","op":"cylinder","radius":"5","height":"10","pose":pose(["0","0","-3"])}),
    ];
    union(steps, ["plate", "rod"])
}

/// A ball of radius 5 with its centre at the given height over a plate 4 thick.
fn ball_over_plate(height: &str) -> (usize, Vec<String>) {
    let steps = vec![
        json!({"id":"plate","op":"block","size":["30","30","4"],"pose":pose(["-15","-15","0"])}),
        json!({"id":"ball","op":"sphere","radius":"5","pose":pose(["0","0",height])}),
    ];
    union(steps, ["plate", "ball"])
}

#[test]
fn a_union_kept_in_pieces_by_a_hair_says_so() {
    let gap = || vec!["boolean.hair-gap".to_owned()];
    // 4e-7 mm, under the 1e-6 mm tolerance: between cylinders and beside a plane.
    assert_eq!(rod_in_bore("5.0000004"), (2, gap()));
    assert_eq!(ball_over_plate("9.0000004"), (2, gap()));
    // A gap anybody can state, and a point of contact, are as they were meant.
    assert_eq!(rod_in_bore("5.001"), (2, Vec::new()));
    assert_eq!(ball_over_plate("9"), (2, Vec::new()));
    // A rod as wide as its bore is joined.
    assert_eq!(rod_in_bore("5"), (1, Vec::new()));
}
