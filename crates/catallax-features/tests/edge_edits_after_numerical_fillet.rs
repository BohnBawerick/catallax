//! A second fillet and a chamfer after a numerical fillet, through the build
//! the application calls (Checkpoint 2 decisions, section 4.5: "Tolerant
//! entities never reach the exact intersector").
//!
//! The part is the owner's pocket in a rounded profile, with the six edges
//! of the pocket's rim rounded at 1 mm by the rolling ball, as in
//! `boolean_after_numerical_fillet.rs`. Each edit here rounds or bevels
//! further edges of that body.
//!
//! The tests check the emitted STEP seam syntax. With an export directory
//! they also check that the reread bytes match. The OpenCASCADE regression
//! reads those files and checks their solids and volumes.
use catallax_features::{
    BuildError, EvaluationOutcome, evaluate_incremental_outcome, model_body::ModelBody,
};
use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{Ball, Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_topology::numerical::{Admission, tolerance::EntityKind};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::{Arc, OnceLock};

fn side(step: &str, segment: &str) -> Value {
    json!({"step": step, "role": {"side": {"segment": segment}}})
}

fn end(step: &str) -> Value {
    json!({"step": step, "role": "end"})
}

fn between(a: Value, b: Value) -> Value {
    json!({"between": [a, b]})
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
    .map(|(blank, tool)| between(side("blank", blank), side("pocket-tool", tool)))
    .collect();
    // A curvature corner is an option of format 5.
    if steps.iter().any(|step| step["corner"] == "curvature") {
        recipe["format"] = json!("catallax-recipe/5");
    }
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

/// Checks the emitted seam syntax and any exported file's byte identity.
fn step(name: &str, body: &Admission) -> usize {
    let (written, work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let written = write_fitted(body, None, &mut dec)?;
        if let Some(directory) = std::env::var_os("CATALLAX_TOLERANT_EDGE_STEP_DIR") {
            let file = std::path::PathBuf::from(directory).join(format!("{name}.step"));
            std::fs::write(&file, &written.bytes).unwrap();
        } else {
            catallax_step::check_seams(&written.bytes)?;
        }
        Ok::<_, catallax_numbers::Refusal>(written.bytes.len())
    });
    assert!(!work.exhausted, "{name}: {work:?}");
    written.unwrap()
}

fn assert_new_edge_gap_is_covered(body: &Admission, step: &str) {
    const BITS: u32 = 128;
    let prefix = format!("{step}/");
    let definition = body.definition();
    let dec = Decider::default();
    let mut witnessed = false;
    for trim in body
        .native_trims()
        .iter()
        .filter(|trim| trim.edge.starts_with(&prefix))
    {
        let edge = definition
            .edges
            .iter()
            .find(|edge| edge.key == trim.edge)
            .unwrap();
        let face = definition
            .faces
            .iter()
            .find(|face| face.key == trim.face)
            .unwrap();
        let span = &edge.parameters[1] - &edge.parameters[0];
        for numerator in 1..4 {
            let t = &edge.parameters[0] + &(&span * &Rational::from_ratio(numerator, 4).unwrap());
            let t = Ball::from_rational(&t, BITS);
            let on_edge = edge.curve.evaluate(&t, &dec).unwrap().unwrap();
            let [u, v, _] = trim.curve.evaluate(&t, &dec).unwrap();
            let on_face = face.surface.evaluate(&u, &v, &dec).unwrap();
            let gap_sq = (0..3)
                .map(|axis| (&on_edge[axis] - &on_face[axis]).square())
                .reduce(|a, b| a + b)
                .unwrap()
                .lo();
            if gap_sq > Rational::zero() {
                let stored = body
                    .stored_tolerance(EntityKind::Edge, &edge.key)
                    .unwrap_or_else(|| panic!("{} omits a witnessed gap", edge.key));
                assert!(stored.mm() * stored.mm() >= gap_sq, "{}", edge.key);
                witnessed = true;
            }
        }
    }
    assert!(
        witnessed,
        "the fixture must exercise a nonzero new edge gap"
    );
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

/// The gap proved for each edge of the rounded pocket, as an edit reads
/// them.
fn rounded_bounds() -> &'static BTreeMap<String, Rational> {
    static BOUNDS: OnceLock<BTreeMap<String, Rational>> = OnceLock::new();
    BOUNDS.get_or_init(|| {
        rounded()
            .0
            .admission()
            .unwrap()
            .edge_edit_bounds(&mut Decider::default())
            .unwrap()
            .as_map()
            .iter()
            .map(|(key, bound)| ((*key).to_owned(), bound.clone()))
            .collect()
    })
}

/// Builds `steps` on the rounded pocket and holds what every edit of a body
/// with tolerant entities has to: one checked body, every face of the source
/// under its key with its origins, `made` new faces that the last step
/// names, no tolerance over the source's cap or grown on an edge kept whole,
/// a proof behind every tolerance an edge stores, and valid STEP seam syntax.
fn edited(name: &str, steps: Vec<Value>, made: usize) -> Arc<ModelBody> {
    let last = steps.last().unwrap()["id"].as_str().unwrap().to_owned();
    let (rounded, fillet_work) = rounded();
    let (outcome, work) = build(&rounded_pocket(steps));
    let outcome = outcome.unwrap_or_else(|error| panic!("{name}: {error:?}, {work:?}"));
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Model(edited) = outcome else {
        panic!("{name}: an edit of a body with tolerant entities stays one");
    };
    let body = edited.admission().unwrap();
    assert_eq!(body.topology_faults(), Vec::new(), "{name}");
    for (key, origins) in rounded.face_origins() {
        assert_eq!(
            edited.face_origins().get(&key),
            Some(&origins),
            "{name}: {key}"
        );
    }
    let named = edited
        .face_origins()
        .values()
        .filter(|origins| origins.iter().any(|origin| origin.step.as_str() == last))
        .count();
    assert_eq!(named, made, "{name}: faces of {last}");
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
            assert!(
                has_edge_certificate(body, &edge.key),
                "{name}: {} stores a tolerance with no proof",
                edge.key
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

#[derive(PartialEq)]
enum EditSite {
    Floor,
    Outer,
}

fn assert_untouched_faces(edited: &ModelBody, sites: &[EditSite]) {
    let source = &rounded().0;
    let before = source.admission().unwrap().definition();
    let after = edited.admission().unwrap().definition();
    let mut checked = 0;
    for (key, origins) in source.face_origins() {
        let changed = origins
            .iter()
            .any(|origin| match (origin.step.as_str(), &origin.role) {
                ("pocket-tool", Role::End) => sites.contains(&EditSite::Floor),
                ("pocket-tool", Role::Side { segment, .. }) => {
                    sites.contains(&EditSite::Floor)
                        && matches!(segment.as_str(), "near" | "left" | "right")
                }
                ("blank", Role::Start | Role::End) => sites.contains(&EditSite::Outer),
                ("blank", Role::Side { segment, .. }) => {
                    sites.contains(&EditSite::Outer)
                        && matches!(segment.as_str(), "bottom" | "right")
                }
                _ => false,
            });
        if changed {
            continue;
        }
        let original = before.faces.iter().find(|face| face.key == key).unwrap();
        let kept = after.faces.iter().find(|face| face.key == key).unwrap();
        assert!(
            original.surface.same_definition(&kept.surface),
            "{key}: carrier"
        );
        assert_eq!(original.sense, kept.sense, "{key}: face sense");
        assert_eq!(original.loops.len(), kept.loops.len(), "{key}: loop count");
        for (boundary, (old, new)) in original.loops.iter().zip(&kept.loops).enumerate() {
            assert_eq!(old.len(), new.len(), "{key}: uses in loop {boundary}");
            for (slot, (old, new)) in old.iter().zip(new).enumerate() {
                let location = format!("{key}, loop {boundary}, use {slot}");
                assert_eq!(old.sense, new.sense, "{location}: coedge sense");
                assert_eq!(old.uv, new.uv, "{location}: UV endpoints");
                let old = &before.edges[old.edge];
                let new = &after.edges[new.edge];
                assert_eq!(old.key, new.key, "{location}: edge key");
                assert!(
                    old.curve.same_definition(&new.curve),
                    "{location}: edge curve"
                );
                assert_eq!(
                    old.parameters, new.parameters,
                    "{location}: edge parameters"
                );
                for (a, b) in old.vertices.into_iter().zip(new.vertices) {
                    let a = &before.vertices[a];
                    let b = &after.vertices[b];
                    assert_eq!(a.key, b.key, "{location}: vertex key");
                    assert_eq!(a.position, b.position, "{location}: vertex position");
                }
                let native_at = |trim: &&catallax_topology::numerical::NumericalNativeTrim| {
                    trim.face == key && trim.boundary == boundary && trim.use_index == slot
                };
                let a = source
                    .admission()
                    .unwrap()
                    .native_trims()
                    .iter()
                    .find(native_at);
                let b = edited
                    .admission()
                    .unwrap()
                    .native_trims()
                    .iter()
                    .find(native_at);
                assert!(
                    match (a, b) {
                        (None, None) => true,
                        (Some(a), Some(b)) => a.edge == b.edge && a.curve.same_definition(&b.curve),
                        _ => false,
                    },
                    "{location}: native trim"
                );
            }
        }
        checked += 1;
    }
    assert!(checked > 0);
}

/// The faces of `edited` that `step` made, with the role each has.
fn made<'a>(edited: &'a ModelBody, step: &str) -> Vec<(&'a str, &'a Role)> {
    let model = edited.model();
    let mut found: Vec<_> = model
        .faces_of_body(edited.body())
        .into_iter()
        .flat_map(|face| {
            let key = edited.face_key(face).expect("a fitted face has a key");
            model
                .face_origins(face)
                .iter()
                .filter(|origin| origin.step.as_str() == step)
                .map(move |origin| (key, &origin.role))
        })
        .collect();
    found.sort_by_key(|(key, _)| *key);
    found
}

/// The pocket's floor edge under its near wall: concave, 34 mm long, and
/// both of its faces are faces the rim's round already bounds or shares an
/// edge with.
fn floor_edge() -> Value {
    between(end("pocket-tool"), side("pocket-tool", "near"))
}

/// The blank's long edge between its bottom and its right side: convex,
/// 76 mm long, ending on the two caps.
fn outer_edge() -> Value {
    between(side("blank", "bottom"), side("blank", "right"))
}

fn fillet(id: &str, body: &str, radius: &str, edges: Vec<Value>) -> Value {
    json!({"id": id, "op": "fillet", "body": body, "radius": radius, "edges": edges})
}

fn chamfer(id: &str, body: &str, distances: &[&str], edges: Vec<Value>) -> Value {
    let mut step = json!({"id": id, "op": "chamfer", "body": body, "distance": distances[0],
        "edges": edges});
    if let Some(other) = distances.get(1) {
        step["other_distance"] = json!(other);
    }
    step
}

/// The surface of the one face `step` made, and the corners of that face.
fn one_made<'a>(
    edited: &'a ModelBody,
    step: &str,
) -> (&'a Role, &'a catallax_shapes::Surface, Vec<[f64; 3]>) {
    let [(key, role)] = made(edited, step)[..] else {
        panic!("one face of {step}: {:?}", made(edited, step));
    };
    let definition = edited.admission().unwrap().definition();
    let face = definition
        .faces
        .iter()
        .find(|face| face.key == key)
        .unwrap();
    let corners = face
        .loops
        .iter()
        .flatten()
        .flat_map(|trim| definition.edges[trim.edge].vertices)
        .map(|vertex| {
            definition.vertices[vertex]
                .position
                .each_ref()
                .map(|value| value.to_f64_nearest())
        })
        .collect();
    (role, &face.surface, corners)
}

/// Whether one of `corners` is at `y` and `z`, whatever its `x`.
fn has_corner(corners: &[[f64; 3]], y: f64, z: f64) -> bool {
    corners
        .iter()
        .any(|at| (at[1] - y).abs() < 1e-6 && (at[2] - z).abs() < 1e-6)
}

#[test]
fn a_second_fillet_builds() {
    // The first step the application's user takes after rounding the rim:
    // another round, on an edge of the same body. This edge is concave, and
    // its wall is a face the rim's round bounds.
    let second = edited(
        "second-fillet",
        vec![fillet("second", "round", "2", vec![floor_edge()])],
        1,
    );
    assert_untouched_faces(&second, &[EditSite::Floor]);
    assert_new_edge_gap_is_covered(second.admission().unwrap(), "second");
    let (role, surface, corners) = one_made(&second, "second");
    assert!(matches!(role, Role::Blend { .. }), "{role:?}");
    // Two planes: the ball's face is a cylinder, its own definition. Its
    // rails are 2 mm from the edge, on the floor and up the wall.
    assert!(matches!(surface, catallax_shapes::Surface::Cylinder(_)));
    assert!(has_corner(&corners, -47.335, 25.0), "{corners:?}");
    assert!(has_corner(&corners, -49.335, 27.0), "{corners:?}");
    // A curvature corner closes three edges that end at one vertex. On one
    // edge the option changes nothing: the same round.
    let mut asked = fillet("second", "round", "2", vec![floor_edge()]);
    asked["corner"] = json!("curvature");
    let curved = edited("second-fillet-curvature-corner", vec![asked], 1);
    let (_, surface, corners) = one_made(&curved, "second");
    assert!(matches!(surface, catallax_shapes::Surface::Cylinder(_)));
    assert!(has_corner(&corners, -47.335, 25.0), "{corners:?}");
    assert!(has_corner(&corners, -49.335, 27.0), "{corners:?}");
    // A convex edge far from the round, and both edges in one step.
    let outer = edited(
        "outer-fillet",
        vec![fillet("second", "round", "3", vec![outer_edge()])],
        1,
    );
    assert_untouched_faces(&outer, &[EditSite::Outer]);
    let both = edited(
        "two-fillets",
        vec![fillet(
            "second",
            "round",
            "2",
            vec![floor_edge(), outer_edge()],
        )],
        2,
    );
    assert_untouched_faces(&both, &[EditSite::Floor, EditSite::Outer]);
}

#[test]
fn a_chamfer_builds() {
    let mut reversed = outer_edge();
    reversed["between"].as_array_mut().unwrap().reverse();
    let bevel = edited(
        "chamfer",
        vec![chamfer(
            "bevel",
            "round",
            &["2", "2"],
            vec![outer_edge(), reversed],
        )],
        1,
    );
    assert_untouched_faces(&bevel, &[EditSite::Outer]);
    let (role, surface, _) = one_made(&bevel, "bevel");
    assert!(matches!(role, Role::Bevel { .. }), "{role:?}");
    assert!(matches!(surface, catallax_shapes::Surface::Plane(_)));
    // Two setbacks: the first is on the face the reference names first, the
    // floor, and the second up the wall.
    let uneven = edited(
        "uneven-chamfer",
        vec![chamfer(
            "bevel",
            "round",
            &["1.5", "2.5"],
            vec![floor_edge()],
        )],
        1,
    );
    assert_untouched_faces(&uneven, &[EditSite::Floor]);
    let (_, surface, corners) = one_made(&uneven, "bevel");
    assert!(matches!(surface, catallax_shapes::Surface::Plane(_)));
    assert!(has_corner(&corners, -47.835, 25.0), "{corners:?}");
    assert!(has_corner(&corners, -49.335, 27.5), "{corners:?}");
}

fn oblique_end(name: &str, edit: Value) -> Arc<ModelBody> {
    edited(
        name,
        vec![
            json!({"id": "clip-profile", "op": "sketch",
            "plane": {"rotation": ["1", "1", "1", "1"], "translation": ["-50", "0", "0"]},
            "loops": [[
                {"kind": "line", "id": "lower", "to": ["-120", "-5"]},
                {"kind": "line", "id": "base", "to": ["17.4", "-5"]},
                {"kind": "line", "id": "wall", "to": ["-107.4", "5"]},
                {"kind": "line", "id": "upper", "to": ["-120", "5"]}
            ]]}),
            json!({"id": "clip-tool", "op": "extrude", "profile": "clip-profile",
                "distance": "100"}),
            json!({"id": "clip", "op": "boolean", "kind": "subtract",
                "target": "round", "tool": "clip-tool"}),
            edit,
        ],
        1,
    )
}

#[test]
fn a_round_reaches_an_oblique_end_beyond_ten_radii() {
    let round = oblique_end(
        "oblique-round-end",
        fillet("second", "clip", "2", vec![outer_edge()]),
    );
    let definition = round.admission().unwrap().definition();
    let [(key, _)] = made(&round, "second")[..] else {
        panic!("expected one round face");
    };
    let face = definition
        .faces
        .iter()
        .find(|face| face.key == key)
        .unwrap();
    assert!(face.loops.iter().flatten().any(|trim| {
        definition.edges[trim.edge].vertices.iter().any(|&id| {
            let [x, y, z] = definition.vertices[id]
                .position
                .each_ref()
                .map(Rational::to_f64_nearest);
            (x - 40.0).abs() < 1e-6 && (y + 69.96).abs() < 1e-6 && (z - 2.0).abs() < 1e-6
        })
    }));
}

#[test]
fn a_chamfer_reaches_an_oblique_end_plane() {
    let bevel = oblique_end(
        "oblique-bevel-end",
        chamfer("bevel", "clip", &["2"], vec![outer_edge()]),
    );
    let [(key, _)] = made(&bevel, "bevel")[..] else {
        panic!("expected one bevel face");
    };
    let definition = bevel.admission().unwrap().definition();
    let face = definition
        .faces
        .iter()
        .find(|face| face.key == key)
        .unwrap();
    let expected = [["38", "-45", "0"], ["40", "-1749/25", "2"]]
        .map(|point| point.map(|value| Rational::parse(value).unwrap()));
    let closure = face
        .loops
        .iter()
        .flatten()
        .map(|trim| &definition.edges[trim.edge])
        .find(|edge| {
            let ends = edge.vertices.map(|id| &definition.vertices[id].position);
            expected.iter().all(|point| ends.contains(&point))
        })
        .expect("the closure joins the two rail intersections with y = -45 - (312/25)z");
    assert!(matches!(closure.curve, catallax_shapes::Curve::Line(_)));
}

#[test]
fn a_fillet_rounds_the_end_of_a_bevel() {
    let rounded_end = edited(
        "rounded-bevel-end",
        vec![
            chamfer("bevel", "round", &["2"], vec![outer_edge()]),
            fillet(
                "round-end",
                "bevel",
                "0.25",
                vec![between(json!({"step": "bevel"}), end("blank"))],
            ),
        ],
        1,
    );
    let (role, surface, _) = one_made(&rounded_end, "round-end");
    assert!(matches!(role, Role::Blend { .. }), "{role:?}");
    assert!(matches!(surface, catallax_shapes::Surface::Cylinder(_)));
}

/// A round boss 3 mm in radius and 5 mm high, standing on the flat top.
fn boss() -> Vec<Value> {
    vec![
        json!({"id": "boss-tool", "op": "cylinder", "radius": "3", "height": "5",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9", "-65", "60"]}}),
        json!({"id": "boss", "op": "boolean", "kind": "union", "target": "round",
            "tool": "boss-tool"}),
    ]
}

#[test]
fn edits_follow_one_another_and_run_round_a_circle() {
    // A round, a bevel and a cut, each on the body the one before left.
    let mut steps = vec![
        fillet("second", "round", "2", vec![floor_edge()]),
        chamfer("bevel", "second", &["2"], vec![outer_edge()]),
        json!({"id": "slot-tool", "op": "block", "size": ["6", "7", "30"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["20", "-53", "40"]}}),
        json!({"id": "slot", "op": "boolean", "kind": "subtract", "target": "bevel",
            "tool": "slot-tool"}),
    ];
    // The cut's faces are the tool's, and the slot's four are kept.
    let chain = edited("fillet-chamfer-cut", steps, 0);
    assert_eq!(made(&chain, "slot-tool").len(), 4);
    assert_eq!(made(&chain, "second").len(), 1);
    assert_eq!(made(&chain, "bevel").len(), 1);
    // The boss's wall goes all the way round, in two charts, so each of its
    // circles is two edges that meet at the charts' rulings. A round at its
    // foot is two halves of a torus.
    steps = boss();
    let mut foot = between(side("blank", "top"), side("boss-tool", "wall"));
    foot["near"] = json!(["-9", "-62", "60"]);
    steps.push(fillet("foot", "boss", "1", vec![foot]));
    let foot = edited("boss-foot-fillet", steps.clone(), 2);
    for (key, role) in made(&foot, "foot") {
        assert!(matches!(role, Role::Blend { .. }), "{key}: {role:?}");
        let face = foot
            .admission()
            .unwrap()
            .definition()
            .faces
            .iter()
            .find(|face| face.key == key)
            .unwrap();
        assert!(matches!(face.surface, catallax_shapes::Surface::Torus(_)));
    }

    steps.extend([
        json!({"id": "seam-tool", "op": "block", "size": ["2", "0.5", "1.2"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-6.5", "-65.25", "60.9"]}}),
        json!({"id": "seam-cut", "op": "boolean", "kind": "subtract", "target": "foot",
            "tool": "seam-tool"}),
    ]);
    let (cut, work) = build(&rounded_pocket(steps));
    let EvaluationOutcome::Model(cut) = cut.unwrap_or_else(|error| panic!("{error:?}, {work:?}"))
    else {
        panic!("the cut across the torus join should build a numerical body");
    };
    assert!(cut.admission().unwrap().topology_faults().is_empty());
    let definition = cut.admission().unwrap().definition();
    let tool_edges: std::collections::BTreeSet<_> = definition
        .faces
        .iter()
        .filter(|face| {
            cut.face_origins()[&face.key]
                .iter()
                .any(|origin| origin.step.as_str() == "seam-tool")
        })
        .flat_map(|face| face.loops.iter().flatten().map(|trim| trim.edge))
        .collect();
    let torus_charts_cut = definition
        .faces
        .iter()
        .filter(|face| matches!(face.surface, catallax_shapes::Surface::Torus(_)))
        .filter(|face| {
            face.loops
                .iter()
                .flatten()
                .any(|trim| tool_edges.contains(&trim.edge))
        })
        .count();
    assert_eq!(torus_charts_cut, 2);
}

#[test]
fn an_edge_with_no_construction_refuses_by_name() {
    let refused = |name: &str, steps: Vec<Value>| {
        let (outcome, work) = build(&rounded_pocket(steps));
        assert!(!work.exhausted, "{name}: {work:?}");
        match outcome {
            Err(BuildError::Geometry { refusal, .. }) => refusal,
            other => panic!("{name}: {other:?}"),
        }
    };
    // The pocket's upright corner ends where two strips of the rim's round
    // meet: a vertex of four edges, one of them fitted.
    let corner = between(side("pocket-tool", "near"), side("pocket-tool", "left"));
    let corner_end = refused(
        "corner",
        vec![fillet("second", "round", "1", vec![corner.clone()])],
    );
    assert_eq!(
        corner_end.code, "fillet.tolerant-end",
        "{}",
        corner_end.detail
    );
    let corner_end = refused(
        "corner",
        vec![chamfer("bevel", "round", &["1"], vec![corner])],
    );
    assert_eq!(
        corner_end.code, "chamfer.tolerant-end",
        "{}",
        corner_end.detail
    );
    // A ball at the boss's foot wide enough to reach the line where the flat
    // top runs on into the rounded corner: it would roll on over that line,
    // and no strip here does.
    let mut steps = boss();
    steps.push(fillet(
        "foot",
        "boss",
        "4",
        vec![between(side("blank", "top"), side("boss-tool", "wall"))],
    ));
    let wide = refused("wide", steps);
    assert_eq!(wide.code, "fillet.tolerant-clearance", "{}", wide.detail);
    let mut steps = boss();
    steps.push(fillet(
        "foot",
        "boss",
        "1",
        vec![between(side("blank", "top"), side("boss-tool", "wall"))],
    ));
    steps.push(fillet(
        "seam",
        "foot",
        "0.25",
        vec![between(json!({"step": "foot"}), json!({"step": "foot"}))],
    ));
    let seam = refused("torus chart join", steps);
    assert_eq!(seam.code, "fillet.lost-edge", "{}", seam.detail);
    // A bevel round a circle is a cone, which no later edit of a body with
    // tolerant entities, and no numerical STEP file of one, holds yet.
    let mut steps = boss();
    steps.push(chamfer(
        "rim",
        "boss",
        &["0.5"],
        vec![between(end("boss-tool"), side("boss-tool", "wall"))],
    ));
    let cone = refused("rim", steps);
    assert_eq!(cone.code, "chamfer.tolerant-support", "{}", cone.detail);
    let mut steps = boss();
    steps.push(fillet(
        "rim",
        "boss",
        "100",
        vec![between(end("boss-tool"), side("boss-tool", "wall"))],
    ));
    let collapsed = refused("collapsed cylinder", steps);
    assert_eq!(
        collapsed.code, "fillet.tolerant-clearance",
        "{}",
        collapsed.detail
    );
    assert!(
        collapsed.detail.contains("offset cylinder"),
        "{}",
        collapsed.detail
    );
    // Every edge takes in the fitted edges where the rim's strips meet.
    let all = refused(
        "all",
        vec![
            json!({"id": "second", "op": "fillet", "body": "round", "radius": "1",
            "edges": "all"}),
        ],
    );
    assert_eq!(all.code, "fillet.tolerant-support", "{}", all.detail);
}
