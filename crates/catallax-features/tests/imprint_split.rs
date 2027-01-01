//! Imprint and split as recipe operations (RECIPE.md sections 4.23 and 4.24),
//! through the build the application calls, `evaluate_incremental_outcome`:
//! build, then edit the plane and side and build again from the checkpoint.
use catallax_boolean::{Containment, SUB_TOLERANCE_MERGE, classify_point};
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
    let EvaluationOutcome::Model(checkpoint) = outcome.unwrap();
    let checkpoint = checkpoint.checkpoint().expect("an exact body").clone();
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

/// A path cuts along a sheet swept from it. The sheets here lie flush on faces
/// of the block, so each of their free edges is held by one face of the sheet
/// and one of the block, and still cuts.
#[test]
fn a_sheet_flush_on_a_face_imprints_its_edges() {
    for (points, direction, faces) in [
        (
            [["2", "0", "0"], ["6", "0", "0"]].as_slice(),
            ["0", "0", "1"],
            8,
        ),
        (&[["2", "2", "10"], ["6", "2", "10"]], ["0", "1", "0"], 8),
        (&[["0", "3", "0"], ["0", "7", "0"]], ["0", "0", "1"], 8),
        (
            &[["2", "0", "0"], ["6", "0", "0"], ["8", "0", "0"]],
            ["0", "0", "1"],
            9,
        ),
        (
            &[["2", "0", "0"], ["6", "0", "0"], ["6", "10", "0"]],
            ["0", "0", "1"],
            11,
        ),
        (
            &[["3", "0", "0"], ["0", "0", "0"], ["0", "4", "0"]],
            ["0", "0", "1"],
            8,
        ),
    ] {
        let segments: Vec<Value> = points[1..]
            .iter()
            .enumerate()
            .map(|(i, to)| json!({"kind": "line", "id": format!("l{i}"), "to": to}))
            .collect();
        let doc = json!({"format": "catallax-recipe/6", "name": "mark", "result": "m", "steps": [
            {"id": "b", "op": "block", "size": ["10", "10", "10"], "pose": pose("0")},
            {"id": "p", "op": "path", "start": points[0], "segments": segments},
            {"id": "m", "op": "imprint", "target": "b", "path": "p", "direction": direction}]});
        let marked = build(&Recipe::parse(&doc.to_string()).unwrap(), None);
        let built = marked.built();
        assert!(built.model.check(built.result).is_empty());
        assert_eq!(
            built.model.faces_of_body(built.result).len(),
            faces,
            "{points:?} along {direction:?}"
        );
    }
}

#[test]
fn imprint_and_split_need_format_six() {
    let doc = json!({"format": "catallax-recipe/5", "name": "old", "result": "half", "steps": [
        {"id": "b", "op": "block", "size": ["1", "1", "1"], "pose": pose("0")},
        {"id": "half", "op": "split", "target": "b", "plane": pose("0"), "keep": "above"}]});
    let error = Recipe::parse(&doc.to_string()).unwrap_err();
    assert!(error.to_string().contains("catallax-recipe/6"), "{error}");
}

fn check_slab(steps: Value, movement: Option<&Rational>) {
    let doc = json!({"format": "catallax-recipe/6", "name": "gap", "result": "r",
        "steps": steps});
    let checkpoint = build(&Recipe::parse(&doc.to_string()).unwrap(), None);
    let built = checkpoint.built();
    assert!(built.model.check(built.result).is_empty());
    let body = built.model.body(built.result);
    let mut marks = body.marks.iter();
    if let Some(gap) = movement {
        assert_eq!(body.kind, catallax_topology::BodyKind::Empty);
        let mark = marks
            .next()
            .expect("the empty intersection records the merge");
        assert_eq!(mark.code, SUB_TOLERANCE_MERGE);
        assert_eq!(&mark.bound, gap);
    } else {
        assert_eq!(built.model.faces_of_body(built.result).len(), 6);
    }
    assert!(marks.next().is_none());
}

#[test]
fn stacked_split_and_boolean_planes_merge_only_below_the_modelling_tolerance() {
    let block = json!({"id": "b", "op": "block", "size": ["20", "20", "10"], "pose": pose("0")});
    for (z, movement) in [
        ("99999999999/10000000000", Some("1e-10")),
        ("85899345919/8589934592", Some("1/8589934592")),
        ("9999999/1000000", None),
    ] {
        let movement = movement.map(|s| Rational::parse(s).unwrap());
        check_slab(
            json!([block,
            {"id": "r", "op": "split", "target": "b",
             "plane": pose(z), "keep": "above"}]),
            movement.as_ref(),
        );
        check_slab(
            json!([block,
            {"id": "t", "op": "block", "size": ["40", "40", "10"],
             "pose": {"rotation": ["1", "0", "0", "0"],
                      "translation": ["-10", "-10", z]}},
            {"id": "r", "op": "boolean", "kind": "intersect", "target": "b", "tool": "t"}]),
            movement.as_ref(),
        );
    }
}
