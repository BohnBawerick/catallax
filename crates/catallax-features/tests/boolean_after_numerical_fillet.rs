//! A cut, a boss and patterns of a cut after a numerical fillet, through the
//! build the application calls (Checkpoint 2 decisions, section 4.5:
//! "Tolerant entities never reach the exact intersector").
//!
//! The part is the owner's pocket in a rounded profile, with the six edges
//! of the pocket's rim rounded at 1 mm by the rolling ball. Its rim faces
//! are cylinders and tori, and the edges where they meet are fitted and
//! tolerant.
//!
//! With `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` set, every body built here is
//! also written there as STEP, for
//! `tools/step-regressions/check_tolerant_boolean.py` to read with
//! OpenCASCADE.
use catallax_features::{
    BuildError, EvaluationOutcome, NumericalFilletEvaluation, evaluate_incremental_outcome,
};
use catallax_numbers::{Decider, OperationWork, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_topology::numerical::{NumericalBody, tolerance::EntityKind};
use serde_json::{Value, json};
use std::sync::{Arc, OnceLock};

fn side(step: &str, segment: &str) -> Value {
    json!({"step": step, "role": {"side": {"segment": segment}}})
}

/// The pocket with its rim rounded, then `steps`.
fn rounded_pocket(steps: Vec<Value>) -> Recipe {
    let mut recipe: Value =
        serde_json::from_str(include_str!("fixtures/owner-curved-pocket.json")).unwrap();
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| json!({"between": [side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    let all = recipe["steps"].as_array_mut().unwrap();
    all.push(json!({"id": "round", "op": "fillet", "body": "pocket", "radius": "1", "edges": rim}));
    let result = steps
        .last()
        .map_or(json!("round"), |step| step["id"].clone());
    all.extend(steps);
    recipe["result"] = result;
    Recipe::parse(&recipe.to_string()).unwrap()
}

/// The application's 100M allowance, as the ordinary no-display build gives.
fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

/// The body as STEP, checked against the body. Written to the directory
/// `CATALLAX_TOLERANT_BOOLEAN_STEP_DIR` names, where it names one.
fn step(name: &str, body: &NumericalBody) -> usize {
    let (written, export) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let written = catallax_step::numerical::build(body, &Default::default(), &mut dec)?;
        written.check_written(written.bytes(), &mut dec)?;
        Ok::<_, catallax_numbers::Refusal>(written.bytes().to_vec())
    });
    assert!(!export.exhausted, "{name}: {export:?}");
    let bytes = written.unwrap();
    if let Some(directory) = std::env::var_os("CATALLAX_TOLERANT_BOOLEAN_STEP_DIR") {
        let file = std::path::Path::new(&directory).join(format!("{name}.step"));
        std::fs::write(file, &bytes).unwrap();
    }
    bytes.len()
}

/// The rounded pocket, built once for every test, and the work it used.
fn rounded() -> &'static (Arc<NumericalFilletEvaluation>, u64) {
    static ROUNDED: OnceLock<(Arc<NumericalFilletEvaluation>, u64)> = OnceLock::new();
    ROUNDED.get_or_init(|| {
        let (fillet, work) = build(&rounded_pocket(Vec::new()));
        let EvaluationOutcome::Numerical(rounded) = fillet.unwrap() else {
            panic!("the rim fillet is built by the rolling ball");
        };
        step("rounded", rounded.body());
        (rounded, work.used)
    })
}

fn block(id: &str, corner: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": corner}})
}

fn boolean(id: &str, kind: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": "round", "tool": tool})
}

/// Builds `steps` on the rounded pocket and holds what every Boolean with a
/// tolerant body has to: one checked body, the source's faces under their
/// keys with their origins, `made` faces from `tool` and `parts` further
/// parts of source faces the tool cut in two, no tolerance over the source's
/// cap or grown on an edge kept whole, and a STEP file that checks.
fn edited(
    name: &str,
    steps: Vec<Value>,
    tool: &str,
    [made, parts]: [usize; 2],
) -> Arc<NumericalFilletEvaluation> {
    let (rounded, fillet_work) = rounded();
    let (outcome, work) = build(&rounded_pocket(steps));
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Numerical(edited) = outcome.unwrap() else {
        panic!("{name}: an edit of a body with tolerant entities stays one");
    };
    let body = edited.body();
    assert_eq!(body.topology_faults(), Vec::new(), "{name}");
    // A copy of a pattern wraps the origin of the body it copies, so the
    // tool is looked for anywhere in an origin.
    let named = format!("StepId(\"{tool}\")");
    let from_tool = edited
        .face_origins()
        .values()
        .filter(|origins| {
            origins
                .iter()
                .any(|origin| format!("{origin:?}").contains(&named))
        })
        .count();
    assert_eq!(from_tool, made, "{name}: faces of the tool");
    for (key, origins) in rounded.face_origins() {
        assert_eq!(
            edited.face_origins().get(key),
            Some(origins),
            "{name}: {key}"
        );
    }
    assert_eq!(
        edited.face_origins().len(),
        rounded.face_origins().len() + made + parts,
        "{name}"
    );
    assert_eq!(body.counts().faces, edited.face_origins().len(), "{name}");
    let cap = rounded.body().options().tolerance_mm.clone();
    for edge in &body.definition().edges {
        let stored = body.stored_tolerance(EntityKind::Edge, &edge.key);
        if let Some(stored) = stored {
            assert!(
                stored.mm() <= &cap,
                "{name}: {} stores {}",
                edge.key,
                stored.mm()
            );
        }
        if let Some(old) = rounded.body().stored_tolerance(EntityKind::Edge, &edge.key) {
            assert!(
                stored.is_some_and(|stored| stored.mm() <= old.mm()),
                "{name}: {} grew",
                edge.key
            );
        }
    }
    for vertex in &body.definition().vertices {
        if let Some(stored) = body.stored_tolerance(EntityKind::Vertex, &vertex.key) {
            assert!(
                stored.mm() <= &cap,
                "{name}: {} stores {}",
                vertex.key,
                stored.mm()
            );
        }
    }
    let bytes = step(name, body);
    println!(
        "{name}: the fillet {fillet_work} used, with the edit {} used; {:?}; {bytes} bytes of STEP",
        work.used,
        body.counts(),
    );
    edited
}

/// A slot 6 mm wide through the rim where it runs round the R25 corner:
/// across the corner's cylinder, the torus the ball rolled there and the
/// pocket's near wall.
fn slot_tool(id: &str) -> Value {
    block(id, ["20", "-53", "40"], ["6", "7", "30"])
}

#[test]
fn a_cut_across_the_rolled_rim_builds() {
    // The slot's two sides, its back and its floor, and the torus in two
    // parts either side of the slot.
    let cut = edited(
        "cut",
        vec![
            slot_tool("slot-tool"),
            boolean("slot", "subtract", "slot-tool"),
        ],
        "slot-tool",
        [4, 1],
    );
    // The slot's sides meet the torus in curves no line or circle is: they
    // are walked on the torus and the side's plane and fitted, and the
    // fitted edges store what admission measured.
    let body = cut.body();
    let fitted: Vec<_> = body
        .definition()
        .edges
        .iter()
        .filter(|edge| {
            edge.key.starts_with("slot/c")
                && matches!(edge.curve, catallax_shapes::Curve::BSpline(_))
        })
        .collect();
    assert!(!fitted.is_empty());
    for edge in fitted {
        assert!(
            body.stored_tolerance(EntityKind::Edge, &edge.key).is_some(),
            "{}",
            edge.key
        );
    }
    // The rail of the torus on the near wall is tolerant, and the slot
    // cuts it: its two kept pieces are the same circle, under the rail's
    // key and the step's.
    let rail = "#118";
    assert!(
        rounded()
            .0
            .body()
            .stored_tolerance(EntityKind::Edge, rail)
            .is_some()
    );
    let pieces: Vec<_> = body
        .definition()
        .edges
        .iter()
        .filter(|edge| edge.key.starts_with(&format!("{rail}/slot/")))
        .collect();
    assert_eq!(pieces.len(), 2);
    let whole = rounded()
        .0
        .body()
        .definition()
        .edges
        .iter()
        .find(|edge| edge.key == rail)
        .unwrap();
    for piece in pieces {
        assert!(piece.curve.same_definition(&whole.curve), "{}", piece.key);
    }
}

#[test]
fn a_boss_and_patterns_of_a_cut_build() {
    // A boss over the straight rim: from inside the top, across the rolled
    // cylinder and the pocket's left wall, out over the pocket. Its six
    // faces outside the part are kept, and the rolled cylinder is in two
    // parts either side of it.
    edited(
        "boss",
        vec![
            block("boss-tool", ["-8", "-45", "55"], ["12", "5", "8"]),
            boolean("boss", "union", "boss-tool"),
        ],
        "boss-tool",
        [6, 1],
    );
    // A boss that stands on the flat top, and a cut that starts flush with
    // it: the tool's face in the top's plane is not in the result, the top
    // has the tool's outline as a hole, and the tool's other five faces are
    // kept.
    edited(
        "standing-boss",
        vec![
            block("boss-tool", ["-12", "-70", "60"], ["6", "10", "6"]),
            boolean("boss", "union", "boss-tool"),
        ],
        "boss-tool",
        [5, 0],
    );
    edited(
        "flush-cut",
        vec![
            block("cut-tool", ["-12", "-70", "54"], ["6", "10", "6"]),
            boolean("cut", "subtract", "cut-tool"),
        ],
        "cut-tool",
        [5, 0],
    );
    // A round boss on the flat top. The tool's wall goes all the way round
    // and is cut in two for the Boolean, so the boss has two half walls and
    // its top.
    edited(
        "round-boss",
        vec![
            json!({"id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9", "-65", "60"]}}),
            boolean("boss", "union", "boss-tool"),
        ],
        "boss-tool",
        [3, 0],
    );
    // Two slots 10 mm apart: the tool is a pattern of two lumps, subtracted
    // once (RECIPE.md section 4.13). The second slot runs across the line
    // where the rolled torus meets the rolled cylinder of the flat top, and
    // takes that end of the cylinder whole, so only the torus is left in
    // two parts.
    edited(
        "linear-pattern",
        vec![
            slot_tool("slot-tool"),
            json!({"id": "slots", "op": "pattern", "body": "slot-tool",
                "layout": {"linear": {"vector": ["-10", "0", "0"], "count": 2}}}),
            boolean("cut", "subtract", "slots"),
        ],
        "slot-tool",
        [8, 1],
    );
    // Two narrower slots 15 degrees apart round the corner's own axis, so
    // the second is cut by planes at an angle to every face it meets.
    edited(
        "circular-pattern",
        vec![
            block("slot-tool", ["18", "-53", "55"], ["3", "7", "8"]),
            json!({"id": "slots", "op": "pattern", "body": "slot-tool",
                "layout": {"circular": {
                    "axis": {"point": ["15", "0", "35"], "direction": ["0", "1", "0"]},
                    "angle": "15", "count": 2}}}),
            boolean("cut", "subtract", "slots"),
        ],
        "slot-tool",
        [8, 2],
    );
}

#[test]
fn a_cut_whose_outline_crosses_no_edge_builds() {
    // A plane square to the rolled torus's own normal half way round it,
    // 0.15 mm under its crest, with the tool on the outer side: the tool
    // takes a sliver off the round. The sliver's outline is one closed
    // curve on the torus that meets no edge of either body, so no crossing
    // finds it; the search of the two faces' common box does.
    let cut = edited(
        "sliver",
        vec![
            json!({"id": "cut-tool", "op": "block", "size": ["12", "8", "3"],
                "pose": {
                    "rotation": ["0.912267237", "-0.387554629", "0.132551490", "0"],
                    "translation": ["18.035857804", "-51.915919192", "62.396912170"]}}),
            boolean("cut", "subtract", "cut-tool"),
        ],
        "cut-tool",
        [1, 0],
    );
    // The torus has the outline as a hole, and the tool's face inside it is
    // the new face.
    let holed = cut
        .body()
        .definition()
        .faces
        .iter()
        .filter(|face| face.loops.len() == 2)
        .count();
    assert_eq!(holed, 1);
}

#[test]
fn what_the_construction_does_not_cut_refuses_by_name() {
    let refusal = |steps: Vec<Value>| {
        let (outcome, work) = build(&rounded_pocket(steps));
        assert!(!work.exhausted, "{work:?}");
        match outcome {
            Err(BuildError::Geometry { step, refusal }) => (step.as_str().to_owned(), refusal),
            other => panic!("expected a refusal, got {other:?}"),
        }
    };
    // A tool with a face in the plane of the pocket's near wall, half on
    // the wall and half off it: the two bodies touch there without
    // crossing.
    let (step, flush) = refusal(vec![
        block("flush-tool", ["20", "-49.335", "40"], ["6", "3", "30"]),
        boolean("flush", "subtract", "flush-tool"),
    ]);
    assert_eq!(
        (step.as_str(), flush.code),
        ("flush", "boolean.tolerant-contact")
    );
    // A tool inside the material would leave a void, which is a second
    // shell.
    let (step, void) = refusal(vec![
        block("void-tool", ["-30", "-30", "10"], ["2", "2", "2"]),
        boolean("void", "subtract", "void-tool"),
    ]);
    assert_eq!(
        (step.as_str(), void.code),
        ("void", "boolean.tolerant-shells")
    );
    // An intersection has no construction on such a body yet.
    let (step, common) = refusal(vec![
        slot_tool("slot-tool"),
        boolean("common", "intersect", "slot-tool"),
    ]);
    assert_eq!(
        (step.as_str(), common.code),
        ("common", "features.tolerant-input")
    );
    // A tool that misses the part leaves it as it is.
    let (outcome, _) = build(&rounded_pocket(vec![
        block("far-tool", ["100", "0", "0"], ["2", "2", "2"]),
        boolean("missed", "subtract", "far-tool"),
    ]));
    let EvaluationOutcome::Numerical(missed) = outcome.unwrap() else {
        panic!("a body with tolerant entities stays one");
    };
    assert_eq!(missed.body().counts(), rounded().0.body().counts());
    assert_eq!(missed.face_origins(), rounded().0.face_origins());
}
