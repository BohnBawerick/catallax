//! A cut, a boss and patterns of a cut after a numerical fillet, through the
//! build the application calls (Checkpoint 2 decisions, section 4.5:
//! "Tolerant entities never reach the exact intersector").
//!
//! The part is the owner's pocket in a rounded profile, with the six edges
//! of the pocket's rim rounded at 1 mm by the rolling ball. Its rim faces
//! are cylinders and tori, and the edges where they meet are fitted and
//! tolerant.
//!
//! Every body built here is written as STEP to a file, which holds the bytes
//! the writer opened and compared with the body. `tools/step-regressions/
//! test_tolerant_boolean.py` runs this test with an export directory and
//! reads each file with OpenCASCADE.
use catallax_features::{
    BuildError, EvaluationOutcome, evaluate_incremental_outcome, model_body::ModelBody,
};
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role, StepId};
use catallax_topology::numerical::{Admission, tolerance::EntityKind};
use serde_json::{Value, json};
use std::collections::BTreeMap;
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

fn has_edge_certificate(body: &Admission, key: &str) -> bool {
    body.evidence().checks().iter().any(|check| {
        matches!(check, catallax_numbers::NumericalCheck::Passed { name, scope }
            if name == "edge.whole-range-gap" && scope == key)
    })
}

/// The body as STEP, opened from its own bytes by the writer, then written to a
/// file and read back.
fn step(name: &str, body: &Admission) -> usize {
    let (written, export) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let written = write_fitted(body, None, &mut dec)?;
        let export = std::env::var_os("CATALLAX_TOLERANT_BOOLEAN_STEP_DIR");
        let directory = export.as_ref().map_or_else(
            || {
                let nonce = std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .unwrap()
                    .as_nanos();
                let path = std::env::temp_dir().join(format!(
                    "catallax-tolerant-boolean-{}-{nonce}-{name}",
                    std::process::id()
                ));
                let mut builder = std::fs::DirBuilder::new();
                #[cfg(unix)]
                {
                    use std::os::unix::fs::DirBuilderExt;
                    builder.mode(0o700);
                }
                builder.create(&path).unwrap();
                path
            },
            std::path::PathBuf::from,
        );
        let file = directory.join(format!("{name}.step"));
        std::fs::write(&file, &written.bytes).unwrap();
        let read = std::fs::read(&file).unwrap();
        if export.is_none() {
            std::fs::remove_file(&file).unwrap();
            std::fs::remove_dir(&directory).unwrap();
        }
        assert_eq!(read, written.bytes, "{name}");
        Ok::<_, catallax_numbers::Refusal>(read.len())
    });
    assert!(!export.exhausted, "{name}: {export:?}");
    written.unwrap()
}

/// The rounded pocket, built once for every test, and the work it used.
fn rounded() -> &'static (Arc<ModelBody>, u64) {
    static ROUNDED: OnceLock<(Arc<ModelBody>, u64)> = OnceLock::new();
    ROUNDED.get_or_init(|| {
        let (fillet, work) = build(&rounded_pocket(Vec::new()));
        let EvaluationOutcome::Model(rounded) = fillet.unwrap() else {
            panic!("the rim fillet is built by the rolling ball");
        };
        step("rounded", rounded.admission().unwrap());
        (rounded, work.used)
    })
}

/// The gap proved for each edge of the rounded pocket, as a Boolean reads
/// them.
fn rounded_bounds() -> &'static BTreeMap<String, Rational> {
    static BOUNDS: OnceLock<BTreeMap<String, Rational>> = OnceLock::new();
    BOUNDS.get_or_init(|| {
        rounded()
            .0
            .admission()
            .unwrap()
            .boolean_edge_bounds(&mut Decider::default())
            .unwrap()
            .as_map()
            .iter()
            .map(|(key, bound)| ((*key).to_owned(), bound.clone()))
            .collect()
    })
}

fn block(id: &str, corner: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": corner}})
}

/// Holds every face a patterned block left in the result to the copy its
/// origin names. The origin says which copy the face is of and which side of
/// the seed block, and the face's vertices, moved back by that copy's own
/// motion with `back`, lie on that side of the seed block and inside its
/// other two extents. So exchanging the origins of two copies, or of two
/// sides, fails here. `expected` is the
/// number of faces of each copy.
fn assert_pattern_origins(
    edited: &ModelBody,
    seed: &str,
    pattern: &str,
    expected: &[usize],
    [corner, size]: [[f64; 3]; 2],
    back: &dyn Fn(usize, [f64; 3]) -> [f64; 3],
) {
    let definition = edited.admission().unwrap().definition();
    let mut counts = vec![0; expected.len()];
    for (key, origins) in &edited.face_origins() {
        let mut named = None;
        for origin in origins {
            let found = match &origin.role {
                Role::Copy { instance, of } if origin.step.as_str() == pattern => {
                    assert_eq!(of.step.as_str(), seed);
                    assert_ne!(*instance, 0);
                    (*instance as usize, &of.role)
                }
                role if origin.step.as_str() == seed => (0, role),
                _ => continue,
            };
            assert!(named.is_none_or(|previous: (usize, &Role)| previous.0 == found.0));
            named = Some(found);
        }
        let Some((instance, role)) = named else {
            continue;
        };
        counts[instance] += 1;
        // The coordinate the seed block's side holds fixed, and its value.
        let (axis, value) = match role {
            Role::Start => (2, corner[2]),
            Role::End => (2, corner[2] + size[2]),
            Role::Side { segment, .. } => match segment.as_str() {
                "x_min" => (0, corner[0]),
                "x_max" => (0, corner[0] + size[0]),
                "y_min" => (1, corner[1]),
                "y_max" => (1, corner[1] + size[1]),
                other => panic!("{pattern}: {key} names side {other}"),
            },
            other => panic!("{pattern}: {key} has role {other:?}"),
        };
        let face = definition
            .faces
            .iter()
            .find(|face| face.key == *key)
            .unwrap_or_else(|| panic!("{pattern}: no face {key}"));
        for trim in face.loops.iter().flatten() {
            for vertex in definition.edges[trim.edge].vertices {
                let at = definition.vertices[vertex]
                    .position
                    .each_ref()
                    .map(|value| value.to_f64_nearest());
                // On the named side, and within the seed block the other
                // two ways, so a face of another copy fails even where the
                // copies share the side's plane.
                let home = back(instance, at);
                let within = (0..3)
                    .all(|i| home[i] > corner[i] - 1e-6 && home[i] < corner[i] + size[i] + 1e-6);
                assert!(
                    (home[axis] - value).abs() < 1e-6 && within,
                    "{pattern}: {key} is named copy {instance} of {role:?}, and its vertex {at:?} is not on that side of that copy"
                );
            }
        }
    }
    assert_eq!(counts, expected, "{pattern}");
}

fn boolean(id: &str, kind: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": "round", "tool": tool})
}

/// Builds `steps` on the rounded pocket and holds what every Boolean with a
/// tolerant body has to: one checked body, the source's faces under their
/// keys with their origins, `made` faces from `tool` and `parts` further
/// parts of source faces the tool cut in two, no tolerance over the source's
/// cap or grown on an edge kept whole, and a STEP file that checks.
fn edited(name: &str, steps: Vec<Value>, tool: &str, [made, parts]: [usize; 2]) -> Arc<ModelBody> {
    let (rounded, fillet_work) = rounded();
    let (outcome, work) = build(&rounded_pocket(steps));
    let outcome = outcome.unwrap_or_else(|error| panic!("{name}: {error:?}, {work:?}"));
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Model(edited) = outcome else {
        panic!("{name}: an edit of a body with tolerant entities stays one");
    };
    let body = edited.admission().unwrap();
    assert_eq!(body.topology_faults(), Vec::new(), "{name}");
    let from_tool = edited
        .face_origins()
        .values()
        .filter(|origins| {
            origins.iter().any(|origin| match &origin.role {
                Role::Copy { of, .. } => of.step.as_str() == tool,
                _ => origin.step.as_str() == tool,
            })
        })
        .count();
    assert_eq!(from_tool, made, "{name}: faces of the tool");
    for (key, origins) in rounded.face_origins() {
        assert_eq!(
            edited.face_origins().get(&key),
            Some(&origins),
            "{name}: {key}"
        );
    }
    assert_eq!(
        edited.face_origins().len(),
        rounded.face_origins().len() + made + parts,
        "{name}"
    );
    assert_eq!(body.counts().faces, edited.face_origins().len(), "{name}");
    let cap = rounded.admission().unwrap().options().tolerance_mm.clone();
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
        if let Some(old) = rounded
            .admission()
            .unwrap()
            .stored_tolerance(EntityKind::Edge, &edge.key)
        {
            assert!(
                stored.is_some_and(|stored| stored.mm() <= old.mm()),
                "{name}: {} grew",
                edge.key
            );
            // An edge the edit kept whole, with a proved gap over the
            // floor: the result holds the proof and stores no less.
            let proved = &rounded_bounds()[&edge.key];
            if proved > &rounded.admission().unwrap().tolerances().floor_mm {
                assert!(
                    has_edge_certificate(body, &edge.key),
                    "{name}: {} lost its proof",
                    edge.key
                );
                assert!(
                    stored.is_some_and(|stored| stored.mm() >= proved),
                    "{name}: {} stores less than was proved",
                    edge.key
                );
            }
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
    let body = cut.admission().unwrap();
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
        assert!(has_edge_certificate(body, &edge.key), "{}", edge.key);
    }
    // The rail of the torus on the near wall is tolerant, and the slot
    // cuts it: its two kept pieces are the same circle, under the rail's
    // key and the step's.
    let rail = "#118";
    assert!(
        rounded()
            .0
            .admission()
            .unwrap()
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
        .admission()
        .unwrap()
        .definition()
        .edges
        .iter()
        .find(|edge| edge.key == rail)
        .unwrap();
    for piece in pieces {
        assert!(piece.curve.same_definition(&whole.curve), "{}", piece.key);
        assert!(has_edge_certificate(body, &piece.key), "{}", piece.key);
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
    let round_boss = edited(
        "offset-round-boss",
        vec![
            json!({"id": "boss-tool", "op": "cylinder", "radius": "3.0001", "height": "5",
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9.001", "-65.002", "60"]}}),
            boolean("boss", "union", "boss-tool"),
        ],
        "boss-tool",
        [3, 0],
    );
    let ruling = round_boss
        .admission()
        .unwrap()
        .definition()
        .edges
        .iter()
        .find(|edge| edge.key.ends_with(":seam"))
        .expect("second cylinder ruling");
    assert!(has_edge_certificate(
        round_boss.admission().unwrap(),
        &ruling.key
    ));
    assert!(
        round_boss
            .admission()
            .unwrap()
            .stored_tolerance(EntityKind::Edge, &ruling.key)
            .is_some()
    );
    // Two slots 10 mm apart: the tool is a pattern of two lumps, subtracted
    // once (RECIPE.md section 4.13). The second slot runs across the line
    // where the rolled torus meets the rolled cylinder of the flat top, and
    // takes that end of the cylinder whole, so only the torus is left in
    // two parts.
    let result = edited(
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
    assert_pattern_origins(
        &result,
        "slot-tool",
        "slots",
        &[4, 4],
        [[20.0, -53.0, 40.0], [6.0, 7.0, 30.0]],
        &|copy, [x, y, z]| [x + 10.0 * copy as f64, y, z],
    );
    // Two narrower slots 15 degrees apart round the corner's own axis, so
    // the second is cut by planes at an angle to every face it meets.
    let result = edited(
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
    assert_pattern_origins(
        &result,
        "slot-tool",
        "slots",
        &[4, 4],
        [[18.0, -53.0, 55.0], [3.0, 7.0, 8.0]],
        // Back by 15 degrees a copy about the axis through (15, 0, 35)
        // along y.
        &|copy, [x, y, z]| {
            let (sin, cos) = (-(15.0f64 * copy as f64).to_radians()).sin_cos();
            let (dx, dz) = (x - 15.0, z - 35.0);
            [15.0 + dx * cos + dz * sin, y, 35.0 - dx * sin + dz * cos]
        },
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
        .admission()
        .unwrap()
        .definition()
        .faces
        .iter()
        .filter(|face| face.loops.len() == 2)
        .count();
    assert_eq!(holed, 1);
}

#[test]
fn an_enclosing_curved_tool_refuses_an_empty_cut() {
    let (outcome, _) = build(&rounded_pocket(vec![
        json!({
            "id": "enclosing-profile", "op": "sketch",
            "plane": {"rotation": ["25","-36","0","0"], "translation": ["0","-150","0"]},
            "loops": [[
                {"id": "round", "kind": "arc", "centre": ["10000","0"],
                    "to": ["-200","150"], "turn": "ccw"},
                {"id": "chord", "kind": "line", "to": ["-200","-150"]}
            ]]
        }),
        json!({"id": "tool", "op": "extrude", "profile": "enclosing-profile", "distance": "250"}),
        boolean("cut", "subtract", "tool"),
    ]));
    let Err(BuildError::Geometry { step, refusal }) = outcome else {
        panic!("subtracting an enclosing tool must refuse an empty result");
    };
    assert_eq!(step.as_str(), "cut");
    assert_eq!(refusal.code, "boolean.tolerant-empty");
}

#[test]
fn a_tool_inside_the_material_leaves_a_hollow() {
    let cut = edited(
        "hollow",
        vec![
            block("void-tool", ["-30", "-30", "10"], ["2", "2", "2"]),
            boolean("void", "subtract", "void-tool"),
        ],
        "void-tool",
        [6, 0],
    );
    let counts = cut.admission().unwrap().counts();
    assert_eq!((counts.lumps, counts.shells), (1, 2));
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
    let (step, sphere) = refusal(vec![
        json!({"id": "ball", "op": "sphere", "radius": "3",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9", "-65", "60"]}}),
        boolean("sphere-cut", "subtract", "ball"),
    ]);
    assert_eq!(
        (step.as_str(), sphere.code),
        ("sphere-cut", "boolean.tolerant-carrier")
    );
    let (step, separate) = refusal(vec![
        block("far-tool", ["100", "0", "0"], ["2", "2", "2"]),
        boolean("separate", "union", "far-tool"),
    ]);
    assert_eq!(
        (step.as_str(), separate.code),
        ("separate", "boolean.tolerant-shells")
    );
}

/// Holds a line through a body that states a tolerance to the lengths of it
/// that are inside.
fn assert_spans(outcome: &EvaluationOutcome, line: [[f64; 3]; 2], expected: &[[f64; 2]]) {
    let EvaluationOutcome::Tolerant(result) = outcome else {
        panic!("the step states a tolerance");
    };
    let dec = &mut Decider::default();
    let step = StepId::new("read").unwrap();
    let solid = EditSolid::of_opened(result.opened(), &step, None, dec).unwrap();
    let spans = solid.spans_inside(&[line], dec).unwrap().remove(0).unwrap();
    assert_eq!(spans.len(), expected.len(), "{spans:?}");
    for (have, want) in spans.iter().flatten().zip(expected.iter().flatten()) {
        assert!((have - want).abs() < 1e-5, "{spans:?} for {expected:?}");
    }
}

#[test]
fn an_intersection_and_a_union_with_a_row_build_within_a_tolerance() {
    let built = |steps| build(&rounded_pocket(steps)).0.unwrap();
    let common = built(vec![
        slot_tool("slot-tool"),
        boolean("common", "intersect", "slot-tool"),
    ]);
    // Up through the slot's tool, from its floor to the round of radius 25, and
    // up where the pocket is.
    let up = [0.0, 0.0, 1.0];
    let crest = 35.0 + (625.0f64 - 64.0).sqrt();
    assert_spans(&common, [[23.0, -51.5, 0.0], up], &[[40.0, crest]]);
    assert_spans(&common, [[23.0, -48.0, 0.0], up], &[]);
    let row = built(vec![
        block("boss-tool", ["-12", "-70", "60"], ["2", "10", "6"]),
        json!({"id": "bosses", "op": "pattern", "body": "boss-tool",
            "layout": {"linear": {"vector": ["2.005", "0", "0"], "count": 3}}}),
        boolean("patterned-union", "union", "bosses"),
    ]);
    assert_spans(
        &row,
        [[0.0, -65.0, 63.0], [1.0, 0.0, 0.0]],
        &[[-12.0, -10.0], [-9.995, -7.995], [-7.99, -5.99]],
    );
}

#[test]
fn empty_tools_do_not_edit_a_rounded_body() {
    for kind in ["subtract", "union"] {
        let (outcome, _) = build(&rounded_pocket(vec![
            block("tool", ["-25", "-55", "15"], ["2", "2", "2"]),
            json!({"id": "empty", "op": "boolean", "kind": "subtract", "target": "tool", "tool": "tool"}),
            boolean("edit", kind, "empty"),
        ]));
        let Err(BuildError::Geometry { step, refusal }) = outcome else {
            panic!("an empty {kind} tool must be refused, got {outcome:?}");
        };
        assert_eq!(step.as_str(), "edit");
        assert_eq!(refusal.code, "features.tolerant-input");
    }
}

#[test]
fn successful_no_ops_publish_the_proved_bounds() {
    for (name, kind, corner, size) in [
        (
            "far-subtraction",
            "subtract",
            ["100", "0", "0"],
            ["2", "2", "2"],
        ),
        (
            "contained-union",
            "union",
            ["-8", "-69", "57"],
            ["1", "59", "2"],
        ),
    ] {
        let (outcome, work) = build(&rounded_pocket(vec![
            block("tool", corner, size),
            boolean(name, kind, "tool"),
        ]));
        assert!(!work.exhausted, "{name}: {work:?}");
        let EvaluationOutcome::Model(result) = outcome.unwrap() else {
            panic!("a body with tolerant entities stays one");
        };
        assert_eq!(
            result.admission().unwrap().counts(),
            rounded().0.admission().unwrap().counts()
        );
        assert_eq!(result.face_origins(), rounded().0.face_origins());
        let floor = &result.admission().unwrap().tolerances().floor_mm;
        for (key, bound) in rounded_bounds() {
            if bound > floor {
                assert_eq!(
                    result
                        .admission()
                        .unwrap()
                        .stored_tolerance(EntityKind::Edge, key)
                        .unwrap()
                        .mm(),
                    bound,
                );
                assert!(has_edge_certificate(result.admission().unwrap(), key));
            }
        }
        assert!(rounded_bounds().values().any(|bound| bound > floor));
        step(name, result.admission().unwrap());
    }
}

#[test]
fn a_long_narrow_cylinder_cuts_the_side() {
    let tool = json!({
        "id": "tool", "op": "cylinder", "radius": "0.0005", "height": "60",
        "pose": {"rotation": ["1", "1", "0", "0"], "translation": ["-40", "-10", "15"]}
    });
    let (outcome, _) = build(&rounded_pocket(vec![
        tool,
        boolean("channel", "subtract", "tool"),
    ]));
    let EvaluationOutcome::Model(channel) = outcome.unwrap() else {
        panic!("the channel cut stays numerical");
    };
    assert!(
        channel
            .face_origins()
            .keys()
            .any(|key| key.starts_with("channel/"))
    );
    assert!(channel.admission().unwrap().topology_faults().is_empty());
    step("long-narrow-cylinder", channel.admission().unwrap());
}

#[test]
fn raised_boss_does_not_imprint_the_top() {
    for height in ["60.00000000005", "60.00000005"] {
        let (outcome, work) = build(&rounded_pocket(vec![
            block("boss-tool", ["-12", "-70", height], ["6", "10", "6"]),
            boolean("boss", "union", "boss-tool"),
        ]));
        assert!(!work.exhausted, "{height}: {work:?}");
        let Err(BuildError::Geometry { refusal, .. }) = outcome else {
            panic!("{height}: a gap within the floor cannot join the boss");
        };
        assert_eq!(refusal.code, "boolean.tolerant-contact", "{height}");
    }
}

#[test]
fn closely_spaced_flush_cuts_keep_each_footprint() {
    let result = edited(
        "close-flush-pattern",
        vec![
            block("cut-tool", ["-12", "-70", "54"], ["2", "10", "6"]),
            json!({"id": "cuts", "op": "pattern", "body": "cut-tool",
                "layout": {"linear": {"vector": ["2.005", "0", "0"], "count": 3}}}),
            boolean("cut", "subtract", "cuts"),
        ],
        "cut-tool",
        [15, 0],
    );
    assert_pattern_origins(
        &result,
        "cut-tool",
        "cuts",
        &[5, 5, 5],
        [[-12.0, -70.0, 54.0], [2.0, 10.0, 6.0]],
        &|copy, [x, y, z]| [x - 2.005 * copy as f64, y, z],
    );
}

#[test]
fn a_narrow_cut_joins_distinct_section_ends() {
    edited(
        "narrow-cut",
        vec![
            block("cut-tool", ["-12", "-70", "54"], ["0.0002", "10", "12"]),
            boolean("cut", "subtract", "cut-tool"),
        ],
        "cut-tool",
        [5, 0],
    );
}

#[test]
fn a_sliver_above_the_rolled_rim_refuses_near_contact() {
    // The support of the torus along the tool's base normal is
    // 24 times the radial component plus the 1 mm minor radius.
    // This puts the base plane 5e-8 mm beyond that support.
    let (outcome, work) = build(&rounded_pocket(vec![
        json!({"id": "cut-tool", "op": "block", "size": ["12", "8", "3"],
            "pose": {
                "rotation": ["0.912267237", "-0.387554629", "0.132551490", "0"],
                "translation": ["18.07213453184719", "-51.80985313569122", "62.49658166033488"]}}),
        boolean("cut", "subtract", "cut-tool"),
    ]));
    assert!(!work.exhausted, "{work:?}");
    let Err(BuildError::Geometry { step, refusal }) = outcome else {
        panic!("the base plane is within the floor of the rolled rim");
    };
    assert_eq!(step.as_str(), "cut");
    assert_eq!(refusal.code, "boolean.tolerant-contact");
}

#[test]
fn booleans_on_deformed_bodies_build_within_a_tolerance() {
    let bend = json!({"id": "warped", "op": "bend", "body": "stock",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "toward": ["0", "1", "0"], "radius": "20"});
    let twist = json!({"id": "warped", "op": "twist", "body": "stock",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "angle": "90", "length": "100"});
    let built = |stock: Value, warp: Value, kind: &str, tool: Value| {
        let mut edit = boolean("edit", kind, "tool");
        edit["target"] = json!("warped");
        let recipe = Recipe::parse(
            &json!({
                "format": "catallax-recipe/5", "name": "Boolean after deformation",
                "result": "edit", "steps": [stock, warp, tool, edit]
            })
            .to_string(),
        )
        .unwrap();
        build(&recipe).0.unwrap()
    };
    // A window through the middle of the bent plate.
    let plate = block("stock", ["-15", "19", "0"], ["30", "2", "20"]);
    let window = block("tool", ["-1", "18", "5"], ["2", "4", "2"]);
    let cut = built(plate, bend, "subtract", window);
    let across = [0.0, 1.0, 0.0];
    assert_spans(&cut, [[0.0, 0.0, 6.0], across], &[]);
    assert_spans(&cut, [[0.0, 0.0, 10.0], across], &[[19.0, 21.0]]);
    // A lug on the foot of the twisted bar, which has turned 0.9 degrees there.
    let bar = block("stock", ["-5", "-5", "0"], ["10", "10", "100"]);
    let lug = block("tool", ["4", "-1", "0"], ["4", "2", "2"]);
    let joined = built(bar, twist, "union", lug);
    let side = 5.0 / 0.9f64.to_radians().cos();
    assert_spans(&joined, [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], &[[-side, 8.0]]);
}

/// A hole leaves a body with a stated tolerance, and OpenCASCADE reads its file
/// with the others.
#[test]
fn a_hole_after_a_slot_states_a_tolerance() {
    let (drilled, _) = build(&rounded_pocket(vec![
        slot_tool("slot-tool"),
        boolean("slot", "subtract", "slot-tool"),
        json!({"id": "drilled", "op": "hole", "target": "slot",
            "at": [{"id": "a", "point": ["-25", "0", "15"], "direction": ["0", "-1", "0"]}],
            "diameter": "6", "depth": "through", "tip": "flat"}),
    ]));
    let EvaluationOutcome::Tolerant(drilled) = drilled.unwrap() else {
        panic!("a drilled body states a tolerance")
    };
    assert_eq!(drilled.opened().bodies().len(), 1);
    if let Some(directory) = std::env::var_os("CATALLAX_TOLERANT_BOOLEAN_STEP_DIR") {
        let file = std::path::Path::new(&directory).join("hole-after-slot.step");
        std::fs::write(file, drilled.step_bytes().unwrap()).unwrap();
    }
}

#[test]
fn a_later_boss_keeps_the_slot_certificates() {
    let slot_steps = || {
        vec![
            slot_tool("slot-tool"),
            boolean("slot", "subtract", "slot-tool"),
        ]
    };
    let mut add = boolean("boss", "union", "boss-tool");
    add["target"] = json!("slot");
    let (slot, _) = build(&rounded_pocket(slot_steps()));
    let EvaluationOutcome::Model(slot) = slot.unwrap() else {
        panic!("the slot stays numerical")
    };
    let certified: Vec<_> = slot
        .admission()
        .unwrap()
        .definition()
        .edges
        .iter()
        .filter(|edge| has_edge_certificate(slot.admission().unwrap(), &edge.key))
        .collect();
    assert!(!certified.is_empty());
    for (name, more) in [(
        "boss-after-slot",
        vec![
            block("boss-tool", ["-12", "-70", "60"], ["6", "10", "6"]),
            add,
        ],
    )] {
        let mut steps = slot_steps();
        steps.extend(more);
        let (edited, _) = build(&rounded_pocket(steps));
        let EvaluationOutcome::Model(edited) = edited.unwrap() else {
            panic!("the boss stays numerical")
        };
        step(name, edited.admission().unwrap());
        for edge in &certified {
            assert!(
                has_edge_certificate(edited.admission().unwrap(), &edge.key),
                "{}",
                edge.key
            );
            assert_eq!(
                edited
                    .admission()
                    .unwrap()
                    .stored_tolerance(EntityKind::Edge, &edge.key),
                slot.admission()
                    .unwrap()
                    .stored_tolerance(EntityKind::Edge, &edge.key),
            );
        }
    }
}

#[test]
fn a_second_cut_crosses_fitted_slot_edges() {
    let mut cut = boolean("widen", "subtract", "wide-tool");
    cut["target"] = json!("slot");
    let (outcome, work) = build(&rounded_pocket(vec![
        slot_tool("slot-tool"),
        boolean("slot", "subtract", "slot-tool"),
        block("wide-tool", ["19", "-52", "59"], ["2", "4", "5"]),
        cut,
    ]));
    let EvaluationOutcome::Model(wide) = outcome.unwrap() else {
        panic!("the wider slot stays numerical")
    };
    step(
        "a-second-cut-crosses-fitted-slot-edges",
        wide.admission().unwrap(),
    );
    assert!(!work.exhausted);
    let body = wide.admission().unwrap();
    let pieces: Vec<_> = body
        .definition()
        .edges
        .iter()
        .filter(|edge| edge.key.starts_with("slot/c") && edge.key.contains("/widen/"))
        .collect();
    assert!(!pieces.is_empty());
    assert!(
        pieces
            .iter()
            .all(|edge| has_edge_certificate(body, &edge.key))
    );
}

#[test]
fn a_flush_tool_clears_a_near_parallel_boundary() {
    let (outcome, _) = build(&rounded_pocket(vec![
        block("cut-tool", ["-14.9999", "-70", "54"], ["6", "10", "6"]),
        boolean("cut", "subtract", "cut-tool"),
    ]));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the flush cut stays numerical")
    };
    step(
        "a-flush-tool-clears-a-near-parallel-boundary",
        cut.admission().unwrap(),
    );
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 5
    );
}

#[test]
fn disjoint_coaxial_cylinders_stay_clear() {
    let round = |id: &str, z: &str| {
        json!({
            "id": id, "op": "cylinder", "radius": "3", "height": "5",
            "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65",z]},
        })
    };
    let mut cut = boolean("miss", "subtract", "clear-tool");
    cut["target"] = json!("boss");
    let (alone, before) = build(&rounded_pocket(vec![
        round("boss-tool", "60"),
        boolean("boss", "union", "boss-tool"),
    ]));
    let EvaluationOutcome::Model(alone) = alone.unwrap() else {
        panic!("the round boss stays numerical")
    };
    step("round-boss", alone.admission().unwrap());
    let (outcome, work) = build(&rounded_pocket(vec![
        round("boss-tool", "60"),
        boolean("boss", "union", "boss-tool"),
        round("clear-tool", "65.01"),
        cut,
    ]));
    let EvaluationOutcome::Model(boss) = outcome.unwrap() else {
        panic!("the boss stays numerical")
    };
    step(
        "disjoint-coaxial-cylinders-stay-clear",
        boss.admission().unwrap(),
    );
    assert_eq!(boss.face_origins(), alone.face_origins());
    assert_eq!(
        boss.admission().unwrap().tolerances().entities,
        alone.admission().unwrap().tolerances().entities
    );
    // What the miss adds to the boss: reading the two bodies, and no search
    // of the clear gap between them.
    assert!(
        work.used < before.used + 3_000_000,
        "{before:?} then {work:?}"
    );
    assert_eq!(
        boss.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 3
    );
    assert!(
        boss.face_origins()
            .keys()
            .all(|key| !key.starts_with("miss/"))
    );
}

#[test]
fn close_concentric_rims_and_walls_are_clear() {
    let cylinder = |id: &str, radius: &str, z: &str, height: &str| {
        json!({"id": id, "op": "cylinder", "radius": radius, "height": height,
            "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65",z]}})
    };
    for (kind, z, height) in [("union", "65", "2"), ("subtract", "62", "4")] {
        let mut edit = boolean("small", kind, "small-tool");
        edit["target"] = json!("boss");
        let (outcome, work) = build(&rounded_pocket(vec![
            cylinder("boss-tool", "3", "60", "5"),
            boolean("boss", "union", "boss-tool"),
            cylinder("small-tool", "2.9999", z, height),
            edit,
        ]));
        let EvaluationOutcome::Model(body) =
            outcome.unwrap_or_else(|err| panic!("{kind}: {err:?}"))
        else {
            panic!("{kind}: the edit stays numerical");
        };
        let name = if kind == "union" {
            "concentric-boss"
        } else {
            "concentric-cut"
        };
        step(name, body.admission().unwrap());
        assert!(work.used < 25_000_000, "{kind}: {work:?}");
        assert_eq!(
            body.admission().unwrap().counts().faces,
            rounded().0.admission().unwrap().counts().faces + 6,
            "{kind}"
        );
    }
}

#[test]
fn flush_cut_clears_the_round_boss_rim() {
    let boss = json!({
        "id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","60"]},
    });
    let drill = json!({
        "id": "drill", "op": "cylinder", "radius": "1", "height": "2",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-4.99995","-65","58"]},
    });
    let mut cut = boolean("cut", "subtract", "drill");
    cut["target"] = json!("boss");
    let (outcome, _) = build(&rounded_pocket(vec![
        boss,
        boolean("boss", "union", "boss-tool"),
        drill,
        cut,
    ]));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the flush cut stays numerical");
    };
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 6
    );
    step("flush-cut-clears-round-boss-rim", cut.admission().unwrap());
}

#[test]
fn a_circular_rim_just_clear_of_the_top_cuts() {
    let tool = json!({
        "id": "drill", "op": "cylinder", "radius": "3", "height": "2",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","58.00000011"]},
    });
    let (outcome, work) = build(&rounded_pocket(vec![
        tool,
        boolean("cut", "subtract", "drill"),
    ]));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the cylindrical cut stays numerical");
    };
    step(
        "a-circular-rim-just-clear-of-the-top-cuts",
        cut.admission().unwrap(),
    );
    assert!(!work.exhausted);
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 3
    );
}

#[test]
fn a_small_closed_circular_section_cuts() {
    let tool = json!({
        "id": "drill", "op": "cylinder", "radius": "0.0001", "height": "2",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","58.01"]},
    });
    let (outcome, _) = build(&rounded_pocket(vec![
        tool,
        boolean("cut", "subtract", "drill"),
    ]));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the cut stays numerical");
    };
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 3
    );
    step("small-closed-circular-section", cut.admission().unwrap());
}

#[test]
fn a_cut_along_a_cylinder_chart_ruling_builds() {
    let boss = json!({
        "id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","60"]},
    });
    let boss_steps = vec![boss, boolean("boss", "union", "boss-tool")];
    let (uncut, _) = build(&rounded_pocket(boss_steps.clone()));
    let EvaluationOutcome::Model(uncut) = uncut.unwrap() else {
        panic!("the standing boss stays numerical");
    };
    let mut cut = boolean("cut", "subtract", "slot-tool");
    cut["target"] = json!("boss");
    let (outcome, work) = build(&rounded_pocket(
        boss_steps
            .into_iter()
            .chain([
                block("slot-tool", ["-13", "-65", "62"], ["2", "1", "1"]),
                cut,
            ])
            .collect(),
    ));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the cut across the boss stays numerical");
    };
    step(
        "a-cut-along-a-cylinder-chart-ruling-builds",
        cut.admission().unwrap(),
    );
    assert!(!work.exhausted);
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 8
    );
    for rim in uncut
        .admission()
        .unwrap()
        .definition()
        .edges
        .iter()
        .filter(|edge| {
            edge.key.starts_with("boss/") && matches!(edge.curve, catallax_shapes::Curve::Circle(_))
        })
    {
        assert!(
            cut.admission()
                .unwrap()
                .definition()
                .edges
                .iter()
                .any(|edge| edge.key == rim.key && edge.curve.same_definition(&rim.curve)),
            "{}",
            rim.key
        );
        for old in uncut
            .admission()
            .unwrap()
            .native_trims()
            .iter()
            .filter(|trim| trim.edge == rim.key)
        {
            assert!(
                cut.admission().unwrap().native_trims().iter().any(|trim| {
                    trim.edge == old.edge
                        && trim.face == old.face
                        && trim.curve.same_definition(&old.curve)
                }),
                "{} on {}",
                old.edge,
                old.face
            );
        }
    }
}

#[test]
fn radial_notches_cross_fixed_cylinder_charts() {
    let boss = json!({
        "id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","60"]},
    });
    let notch = block(
        "notch",
        ["-11.05", "-62.951923789", "62"],
        ["1.1", "1.1", "1"],
    );
    let pattern = json!({"id": "notches", "op": "pattern", "body": "notch",
        "layout": {"circular": {"axis": {"point": ["-9","-65","60"],
            "direction": ["0","0","1"]}, "angle": "30", "count": 5}}});
    let mut cut = boolean("cut", "subtract", "notches");
    cut["target"] = json!("boss");
    let (outcome, work) = build(&rounded_pocket(vec![
        boss,
        boolean("boss", "union", "boss-tool"),
        notch,
        pattern,
        cut,
    ]));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the cut across the boss stays numerical");
    };
    step(
        "radial-notches-cross-fixed-cylinder-charts",
        cut.admission().unwrap(),
    );
    assert!(!work.exhausted);
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 28
    );
}

#[test]
fn cutter_crosses_the_boss_rim_at_a_chart_vertex() {
    let boss = json!({"id":"boss-tool", "op":"cylinder", "radius":"3", "height":"5",
        "pose":{"rotation":["1","0","0","0"], "translation":["-9","-65","60"]}});
    let mut cut = boolean("cut", "subtract", "notch");
    cut["target"] = json!("boss");
    let steps = vec![
        boss,
        boolean("boss", "union", "boss-tool"),
        block("notch", ["-13", "-65", "64"], ["2", "1", "2"]),
        cut,
    ];
    let (outcome, _) = build(&rounded_pocket(steps.clone()));
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the notch through the rim stays numerical");
    };
    step(
        "cutter-crosses-the-boss-rim-at-a-chart-vertex",
        cut.admission().unwrap(),
    );
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 7
    );
    let drill = json!({
        "id":"drill", "op":"cylinder", "radius":"0.249999", "height":"1",
        "pose":{"rotation":["1","0","0","0"], "translation":["-12","-64.75","65"]}
    });
    let mut clear = boolean("clear", "subtract", "drill");
    clear["target"] = json!("cut");
    for (name, tool) in [
        ("cutter-clears-finite-boss-rim", drill),
        (
            "block-clears-finite-boss-rim",
            block(
                "drill",
                ["-12.078427124746", "-64.100001", "65"],
                ["0.5", "0.1", "1"],
            ),
        ),
    ] {
        let mut steps = steps.clone();
        steps.extend([tool, clear.clone()]);
        let (outcome, _) = build(&rounded_pocket(steps));
        let EvaluationOutcome::Model(unchanged) = outcome.unwrap() else {
            panic!("the clear cut leaves the pocket numerical");
        };
        assert_eq!(
            unchanged.admission().unwrap().counts(),
            cut.admission().unwrap().counts()
        );
        assert_eq!(unchanged.face_origins(), cut.face_origins());
        step(name, unchanged.admission().unwrap());
    }
}

#[test]
fn a_parallel_cutter_can_contain_a_boss_chart_ruling() {
    let round = |id, radius, height, x, y, z| {
        json!({
            "id":id, "op":"cylinder", "radius":radius, "height":height,
            "pose":{"rotation":["1","0","0","0"], "translation":[x,y,z]}
        })
    };
    for (name, rotation) in [
        ("parallel-cutter", ["1", "0", "0", "0"]),
        ("parallel-cutter-coincident-rulings", ["1", "0", "0", "-1"]),
    ] {
        let mut cut = boolean("cut", "subtract", "drill");
        cut["target"] = json!("boss");
        let mut drill = round("drill", "2", "1", "-12", "-63", "62");
        drill["pose"]["rotation"] = json!(rotation);
        let (outcome, _) = build(&rounded_pocket(vec![
            round("boss-tool", "3", "5", "-9", "-65", "60"),
            boolean("boss", "union", "boss-tool"),
            drill,
            cut,
        ]));
        let EvaluationOutcome::Model(cut) =
            outcome.unwrap_or_else(|error| panic!("{name}: {error:?}"))
        else {
            panic!("{name}: the cut radial to the boss stays numerical");
        };
        step(name, cut.admission().unwrap());
        assert!(cut.face_origins().keys().any(|key| key.starts_with("cut/")));
        assert!(cut.admission().unwrap().topology_faults().is_empty());
    }
}

/// The same thin cutter 0.00014 mm clear of the top: the top's plane never
/// comes within the floor of the cutter's wall, so the pair shares nothing,
/// and the cut that misses leaves the pocket as it is.
#[test]
fn a_shallow_cutter_clear_of_the_top_misses() {
    let (outcome, work) = build(&rounded_pocket(vec![
        json!({"id": "tool", "op": "cylinder", "radius": "0.00001", "height": "54",
            "pose": {"rotation": ["1", "-1.0000008", "0", "0"],
                "translation": ["-10", "-74", "60.0002"]}}),
        boolean("cut", "subtract", "tool"),
    ]));
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(missed) = outcome.unwrap() else {
        panic!("a miss leaves a body with tolerant entities as one");
    };
    assert_eq!(
        missed.admission().unwrap().counts(),
        rounded().0.admission().unwrap().counts()
    );
    assert_eq!(missed.face_origins(), rounded().0.face_origins());
    step("shallow-cutter-miss", missed.admission().unwrap());
}

#[test]
fn a_shallow_closed_section_refuses_instead_of_dropping_the_cut() {
    let (outcome, _) = build(&rounded_pocket(vec![
        json!({"id": "tool", "op": "cylinder", "radius": "0.00001", "height": "54",
            "pose": {"rotation": ["1", "-1.0000008", "0", "0"],
                "translation": ["-10", "-74", "60.0000216"]}}),
        boolean("cut", "subtract", "tool"),
    ]));
    let Err(BuildError::Geometry { step, refusal }) = outcome else {
        panic!("the nonparallel section must refuse");
    };
    assert_eq!(step.as_str(), "cut");
    assert_eq!(refusal.code, "boolean.tolerant-contact");
}

#[test]
fn a_long_parallel_cutter_does_not_search_for_closed_sections() {
    let boss = vec![
        json!({"id": "boss-tool", "op": "cylinder", "radius": "3", "height": "8000",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9", "-65", "60"]}}),
        boolean("boss", "union", "boss-tool"),
    ];
    let (uncut, _) = build(&rounded_pocket(boss.clone()));
    let EvaluationOutcome::Model(uncut) = uncut.unwrap() else {
        panic!("the tall boss stays numerical");
    };
    step("tall-round-boss", uncut.admission().unwrap());

    let cut = |rotation: [&str; 4], translation: [&str; 3]| {
        let mut cut = boolean("channel", "subtract", "tool");
        cut["target"] = json!("boss");
        let mut steps = boss.clone();
        steps.extend([
            json!({"id": "tool", "op": "cylinder", "radius": "0.0005", "height": "7998",
                "pose": {"rotation": rotation, "translation": translation}}),
            cut,
        ]);
        build(&rounded_pocket(steps))
    };
    let parallel = ["1", "0", "0", "0"];
    let crossing = ["-7.2", "-62.6", "61"];
    let (outcome, work) = cut(parallel, crossing);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(channel) = outcome.unwrap() else {
        panic!("the parallel channel stays numerical");
    };
    assert!(
        channel
            .face_origins()
            .keys()
            .any(|key| key.starts_with("channel/"))
    );
    assert!(channel.admission().unwrap().topology_faults().is_empty());
    step("long-parallel-cylinder", channel.admission().unwrap());

    let (outcome, work) = cut(parallel, ["-7.1996994", "-62.5995992", "61"]);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(miss) = outcome.unwrap() else {
        panic!("the separated cylinders leave the boss numerical");
    };
    assert_eq!(miss.face_origins(), uncut.face_origins());
    step("long-parallel-miss", miss.admission().unwrap());

    let (outcome, work) = cut(["1", "0.000000005", "0", "0"], crossing);
    assert!(!work.exhausted, "{work:?}");
    let Err(BuildError::Geometry { step, refusal }) = outcome else {
        panic!("the long section of low curvature must refuse");
    };
    assert_eq!(step.as_str(), "channel");
    assert_eq!(refusal.code, "boolean.tolerant-section");
}

/// A disk round the boss. Its two flat faces meet the boss's wall in whole
/// circles that cross no edge of either body, so no rim crossing leads to
/// them: each is read on the wall as one face, and cut where it passes the
/// wall's chart rulings only when the result is put together.
#[test]
fn a_coaxial_disk_joins_the_boss_wall() {
    let round = |id: &str, radius: &str, height: &str, z: &str| {
        json!({"id": id, "op": "cylinder", "radius": radius, "height": height,
            "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65",z]}})
    };
    let mut join = boolean("collar", "union", "disk");
    join["target"] = json!("boss");
    let (outcome, work) = build(&rounded_pocket(vec![
        round("boss-tool", "3", "5", "60"),
        boolean("boss", "union", "boss-tool"),
        round("disk", "4", "1", "62"),
        join,
    ]));
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(collar) = outcome.unwrap() else {
        panic!("the boss with its collar stays numerical");
    };
    let body = collar.admission().unwrap();
    assert_eq!(body.topology_faults(), Vec::new());
    println!("coaxial-disk: {work:?}; {:?}", body.counts());
    // The boss: its top and its wall in two halves, below the disk and
    // above it. The disk: its wall in two halves and its two flat faces,
    // each with the boss's circle as a hole.
    assert_eq!(
        body.counts().faces,
        rounded().0.admission().unwrap().counts().faces + 9
    );
    let holed = body
        .definition()
        .faces
        .iter()
        .filter(|face| face.key.starts_with("collar/") && face.loops.len() == 2)
        .count();
    assert_eq!(holed, 2);
    step("coaxial-disk", body);
}

/// A flush cut 0.002 mm square, 0.015 mm inside the boss's round rim, half
/// way between two of the points the region builder draws the rim's
/// polygon through. It is inside the top's circle and outside that polygon,
/// so the hole it leaves is given to the top by the circle.
#[test]
fn a_small_flush_cut_next_to_a_round_rim_has_its_owner() {
    let boss = json!({"id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
        "pose": {"rotation": ["1","0","0","0"], "translation": ["-9","-65","60"]}});
    let mut cut = boolean("cut", "subtract", "pin");
    cut["target"] = json!("boss");
    let (outcome, work) = build(&rounded_pocket(vec![
        boss,
        boolean("boss", "union", "boss-tool"),
        block("pin", ["-6.243", "-63.859", "64"], ["0.002", "0.002", "1"]),
        cut,
    ]));
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(cut) = outcome.unwrap() else {
        panic!("the small flush cut stays numerical");
    };
    assert_eq!(cut.admission().unwrap().topology_faults(), Vec::new());
    // The boss's three faces, and the cut's four walls and floor.
    assert_eq!(
        cut.admission().unwrap().counts().faces,
        rounded().0.admission().unwrap().counts().faces + 8
    );
    step("pin-by-the-rim", cut.admission().unwrap());
}

/// The notch through the boss's rim with its wall 2e-9 mm to either side of
/// the point where the rim's two chart arcs join. The crossing is too far
/// from that point to be at it and too near to be a vertex of its own
/// (rule T5), so the cut refuses by name. It is never put on the other arc,
/// beyond that arc's end.
#[test]
fn a_crossing_next_to_a_chart_vertex_is_on_one_arc() {
    for y in ["-65.000000002", "-64.999999998"] {
        let boss = json!({"id":"boss-tool", "op":"cylinder", "radius":"3", "height":"5",
            "pose":{"rotation":["1","0","0","0"], "translation":["-9","-65","60"]}});
        let mut cut = boolean("cut", "subtract", "notch");
        cut["target"] = json!("boss");
        let (outcome, work) = build(&rounded_pocket(vec![
            boss,
            boolean("boss", "union", "boss-tool"),
            block("notch", ["-13", y, "64"], ["2", "1", "2"]),
            cut,
        ]));
        assert!(!work.exhausted, "{y}: {work:?}");
        match outcome {
            Err(BuildError::Geometry { refusal, .. }) => {
                assert_eq!(refusal.code, "boolean.tolerant-seam", "{y}: {refusal:?}");
            }
            other => panic!("{y}: {other:?}"),
        }
    }
}
