//! Imprint and split as recipe operations (RECIPE.md sections 4.23 and 4.24),
//! through the build the application calls, `evaluate_incremental_outcome`:
//! build, then edit the plane and side and build again from the checkpoint.
use catallax_boolean::{Containment, classify_point};
use catallax_features::{EvaluationCheckpoint, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_numbers::{Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Origin, Recipe, Role, StepId};
use catallax_shapes::RPoint3;
use serde_json::{Value, json};

fn pose(z: &str) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", z]})
}

/// A 20 by 20 by 10 block split by the plane `z = height` keeping `keep`,
/// then a cylinder through what is left imprinted on both its caps.
fn recipe(height: &str, keep: &str) -> Recipe {
    let doc = json!({"format": "catallax-recipe/6", "name": "imprint and split",
        "result": "marked", "steps": [
        {"id": "b", "op": "block", "size": ["20", "20", "10"], "pose": pose("0")},
        {"id": "half", "op": "split", "target": "b", "plane": pose(height), "keep": keep},
        {"id": "c", "op": "cylinder", "radius": "4", "height": "30",
         "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["10", "10", "-10"]}},
        {"id": "marked", "op": "imprint", "target": "half", "tool": "c"}]});
    Recipe::parse(&doc.to_string()).unwrap()
}

fn build(recipe: &Recipe, prefix: Option<EvaluationCheckpoint>) -> EvaluationCheckpoint {
    let (outcome, work) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, prefix, &Default::default(), &mut Decider::default())
    });
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Exact(checkpoint) = outcome.unwrap() else {
        panic!("imprint and split of a block build exactly");
    };
    checkpoint
}

fn origin(step: &str, role: Role) -> Origin {
    Origin {
        step: StepId::new(step).unwrap(),
        role,
    }
}

fn located(checkpoint: &EvaluationCheckpoint, x: i64, y: i64, z: i64) -> Containment {
    let built = checkpoint.built();
    let mut model = built.model.clone();
    let point = RPoint3::new(
        Rational::from_i64(x),
        Rational::from_i64(y),
        Rational::from_i64(z),
    );
    match classify_point(&mut model, built.result, &point, &mut Decider::default()) {
        Outcome::Proven(containment) => containment,
        other => panic!("({x}, {y}, {z}): {other:?}"),
    }
}

#[test]
fn an_imprinted_block_splits_and_the_edited_split_rebuilds() {
    let first = build(&recipe("5", "above"), None);
    let built = first.built();
    assert!(built.model.check(built.result).is_empty());
    // The top and the cut are each a ring and a disk, named by the face
    // they came from.
    let faces = built.model.faces_of_body(built.result).len();
    let top = built
        .model
        .faces_with_origin(built.result, &origin("b", Role::End));
    let cut = built
        .model
        .faces_with_origin(built.result, &origin("half", Role::Cut));
    assert_eq!((faces, top.len(), cut.len()), (8, 2, 2));
    assert_eq!(located(&first, 1, 1, 6), Containment::Inside);
    assert_eq!(located(&first, 1, 1, 4), Containment::Outside);
    // Move the plane up and keep the other side.
    let second = build(&recipe("7", "below"), Some(first));
    let built = second.built();
    assert!(built.model.check(built.result).is_empty());
    let faces = built.model.faces_of_body(built.result).len();
    let bottom = built
        .model
        .faces_with_origin(built.result, &origin("b", Role::Start));
    let cut = built
        .model
        .faces_with_origin(built.result, &origin("half", Role::Cut));
    assert_eq!((faces, bottom.len(), cut.len()), (8, 2, 2));
    assert_eq!(located(&second, 1, 1, 6), Containment::Inside);
    assert_eq!(located(&second, 1, 1, 8), Containment::Outside);
}

#[test]
fn imprint_and_split_need_format_six() {
    let doc = json!({"format": "catallax-recipe/5", "name": "old", "result": "half", "steps": [
        {"id": "b", "op": "block", "size": ["1", "1", "1"], "pose": pose("0")},
        {"id": "half", "op": "split", "target": "b", "plane": pose("0"), "keep": "above"}]});
    let error = Recipe::parse(&doc.to_string()).unwrap_err();
    assert!(error.to_string().contains("catallax-recipe/6"), "{error}");
}

fn counts(steps: Value) -> (usize, usize, usize) {
    let doc = json!({"format": "catallax-recipe/6", "name": "gap", "result": "r",
        "steps": steps});
    let checkpoint = build(&Recipe::parse(&doc.to_string()).unwrap(), None);
    let built = checkpoint.built();
    assert!(built.model.check(built.result).is_empty());
    (
        built.model.faces_of_body(built.result).len(),
        built.model.edges_of_body(built.result).len(),
        built.model.vertices_of_body(built.result).len(),
    )
}

// The split keeps what the `boolean` step keeps for the same gap (RECIPE.md
// section 4.24). Both keep the 1e-10 mm slab today: the gap merge skips a
// tool whose faces are copies of a raw block's, as stock blocks and the split
// half-space are, because the copied edges still name the raw faces.
#[test]
fn a_split_plane_a_sub_tolerance_gap_below_the_top_builds_like_the_boolean() {
    let block = json!({"id": "b", "op": "block", "size": ["20", "20", "10"], "pose": pose("0")});
    let split = counts(json!([block,
        {"id": "r", "op": "split", "target": "b",
         "plane": pose("99999999999/10000000000"), "keep": "above"}]));
    let intersect = counts(json!([block,
        {"id": "t", "op": "block", "size": ["40", "40", "10"],
         "pose": {"rotation": ["1", "0", "0", "0"],
                  "translation": ["-10", "-10", "99999999999/10000000000"]}},
        {"id": "r", "op": "boolean", "kind": "intersect", "target": "b", "tool": "t"}]));
    assert_eq!(split, intersect);
}
