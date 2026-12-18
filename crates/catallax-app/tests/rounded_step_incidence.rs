//! Parts whose faces meet at points no decimal can hold, built as SolidDraft
//! builds them, written by the exact STEP writer with SolidDraft's options and
//! read back exactly. The writer rounds such vertices and edges, so they miss
//! their curved faces; the reader rebuilds them on the exact carriers.
use catallax_import::ImportOptions;
use catallax_intersect::CurveForm;
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Circle, Curve, Ellipse, Line, PointDef};
use catallax_step::{StepOptions, write_step};
use catallax_topology::Model;
use serde_json::{Value, json};

fn rectangle(x: [&str; 2], y: [&str; 2]) -> Value {
    json!([
        {"kind": "line", "id": "a", "to": [x[1], y[0]]},
        {"kind": "line", "id": "b", "to": [x[1], y[1]]},
        {"kind": "line", "id": "c", "to": [x[0], y[1]]},
        {"kind": "line", "id": "d", "to": [x[0], y[0]]}
    ])
}

fn sketch(id: &str, z: &str, outline: Value) -> Value {
    json!({"id": id, "op": "sketch", "loops": [outline],
        "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", z]}})
}

fn circle(id: &str, z: &str, centre: [&str; 2]) -> Value {
    json!({"id": id, "op": "sketch",
        "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", z]},
        "loops": [[{"kind": "circle", "id": "rim", "centre": centre, "radius": "10"}]]})
}

fn extrude(id: &str, profile: &str, distance: &str) -> Value {
    json!({"id": id, "op": "extrude", "profile": profile, "distance": distance})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

fn recipe(steps: Vec<Value>) -> Recipe {
    let result = steps.last().unwrap()["id"].as_str().unwrap().to_owned();
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "app part", "steps": steps, "result": result})
            .to_string(),
    )
    .unwrap()
}

/// A radius 10, 40 mm bar on the z axis less a box cut from z0 for length.
fn bar_with_recess(x: [&str; 2], y: [&str; 2], z0: &str, length: &str) -> Recipe {
    recipe(vec![
        circle("stock", "0", ["0", "0"]),
        extrude("bar", "stock", "40"),
        sketch("outline", z0, rectangle(x, y)),
        extrude("tool", "outline", length),
        boolean("recess", "subtract", "bar", "tool"),
    ])
}

/// A 40 x 40 x 10 plate with a radius 10, 20 mm boss on top, and a pocket cut
/// into the boss's side whose floor is 7 mm from its axis.
fn boss_with_side_pocket() -> Recipe {
    recipe(vec![
        sketch("base", "0", rectangle(["0", "40"], ["0", "40"])),
        extrude("plate", "base", "10"),
        circle("round", "10", ["20", "20"]),
        extrude("boss", "round", "20"),
        boolean("joined", "union", "plate", "boss"),
        sketch("outline", "15", rectangle(["0", "40"], ["27", "40"])),
        extrude("tool", "outline", "10"),
        boolean("pocket", "subtract", "joined", "tool"),
    ])
}

/// A 35 x 25 x 25 block whose four top edges have rounds of radius 2. Each
/// pair of rounds meets in an elliptic mitre with semi-axes 2 and 2√2, which
/// the writer writes in decimals.
fn rounded_top() -> Recipe {
    let side = |segment: &str| {
        json!({"between": [{"step": "block", "role": "end"},
            {"step": "block", "role": {"side": {"segment": segment}}}]})
    };
    recipe(vec![
        sketch("base", "0", rectangle(["0", "35"], ["0", "25"])),
        extrude("block", "base", "25"),
        json!({"id": "round", "op": "fillet", "body": "block", "radius": "2",
            "edges": [side("a"), side("b"), side("c"), side("d")]}),
    ])
}

/// The original model and body, and the bytes SolidDraft's exporter writes.
fn written(recipe: &Recipe) -> (Model, catallax_topology::BodyId, Vec<u8>) {
    let built =
        catallax_app::build_incremental_without_display(recipe, None, &mut Decider::default())
            .unwrap();
    let built = built.checkpoint.built();
    let options = StepOptions {
        product_name: "part".into(),
        curve_tolerance: Rational::parse("0.0000001").unwrap(),
        ..StepOptions::default()
    };
    let mut bytes = Vec::new();
    write_step(
        &built.model,
        &[built.result],
        &options,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    (built.model.clone(), built.result, bytes)
}

/// Reads the file back through the exact path with no repair and proves every
/// original carrier, curve and point again, and the volume.
fn reopens_exactly(recipe: &Recipe) {
    let (original, body, bytes) = written(recipe);
    let mut model = Model::new();
    let imported = catallax_import::apply(
        &mut model,
        &bytes,
        "part.step",
        &ImportOptions::default(),
        &[],
        Some(&StepId::new("part").unwrap()),
    )
    .unwrap();
    assert!(imported.left_open.is_empty());
    assert!(imported.record.changes.is_empty());
    assert!(imported.derivative.is_none());
    let [(_, reopened)] = imported.bodies.as_slice() else {
        panic!("one body")
    };
    let reopened = *reopened;
    assert_eq!(
        model.faces_of_body(reopened).len(),
        original.faces_of_body(body).len()
    );
    let mut both = model.clone();
    for face in original.faces_of_body(body) {
        let carrier = both
            .geom_mut()
            .add_surface(original.geom().surface(original.face(face).surface).clone());
        let same = model.faces_of_body(reopened).into_iter().filter(|&f| {
            matches!(
                both.geom()
                    .same_surface(carrier, both.face(f).surface, &mut Decider::default()),
                Outcome::ProvenCoincident(_)
            )
        });
        assert_eq!(same.count(), 1);
    }
    // The original's irrational edges and vertices are intersections in its own
    // store; their closed forms carry across.
    for edge in original.edges_of_body(body) {
        let form = catallax_intersect::curve_form(
            original.geom(),
            original.edge(edge).curve,
            &mut Decider::default(),
        )
        .unwrap();
        let curve = both.geom_mut().add_curve(match form {
            CurveForm::Line { origin, dir } => Curve::Line(Line { origin, dir }),
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            } => Curve::Circle(Circle {
                center,
                normal,
                radius_sq,
                ref_dir,
            }),
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            } => Curve::Ellipse(Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            }),
            other => panic!("an edge of these parts is a line, circle or ellipse: {other:?}"),
        });
        assert!(model.edges_of_body(reopened).into_iter().any(|e| {
            matches!(
                catallax_intersect::same_curve(
                    both.geom(),
                    curve,
                    both.edge(e).curve,
                    &mut Decider::default()
                ),
                Outcome::ProvenCoincident(_)
            )
        }));
    }
    for vertex in original.vertices_of_body(body) {
        let point = both.geom_mut().add_point(PointDef::Explicit(
            original.geom().position(original.vertex(vertex).point),
        ));
        assert!(model.vertices_of_body(reopened).into_iter().any(|v| {
            matches!(
                both.geom()
                    .same_point(point, both.vertex(v).point, &mut Decider::default()),
                Outcome::ProvenCoincident(_)
            )
        }));
    }
    let measure = |model: &Model, body| {
        volume(model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap()
            .value
    };
    let (before, after) = (measure(&original, body), measure(&model, reopened));
    assert!(before.lo <= after.hi && after.lo <= before.hi);
}

#[test]
fn recesses_that_meet_a_bar_at_irrational_points_reopen_exactly() {
    let ((), work) = with_operation_budget(100_000_000, || {
        // A floor 7 mm from the axis meets the radius 10 bar at x = +-sqrt(51).
        reopens_exactly(&bar_with_recess(["-15", "15"], ["7", "17"], "10", "20"));
        // The same recess along the whole bar.
        reopens_exactly(&bar_with_recess(["-15", "15"], ["7", "17"], "-5", "50"));
        // A keyway: its walls meet the bar at y = sqrt(91), its floor at
        // rational points.
        reopens_exactly(&bar_with_recess(["-3", "3"], ["8", "16"], "10", "20"));
    });
    assert!(!work.exhausted);
}

#[test]
fn a_boss_with_a_side_pocket_reopens_exactly() {
    let ((), work) =
        with_operation_budget(100_000_000, || reopens_exactly(&boss_with_side_pocket()));
    assert!(!work.exhausted);
}

#[test]
fn a_block_with_mitred_rounds_reopens_exactly() {
    let ((), work) = with_operation_budget(100_000_000, || reopens_exactly(&rounded_top()));
    assert!(!work.exhausted);
}

/// `open_step` takes the same rebuild when its strict build refuses, so the
/// block opens as a certified solid.
#[test]
fn a_block_with_mitred_rounds_opens_as_a_valid_solid() {
    let ((), work) = with_operation_budget(100_000_000, || {
        let (_, _, bytes) = written(&rounded_top());
        let opened = catallax_import::tolerant::opened::open_step(
            &bytes,
            &catallax_import::sha256_hex(&bytes),
            &StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(
            opened.bodies()[0].tier(),
            catallax_import::tolerant::opened::Tier::ValidSolid
        );
        assert!(opened.bodies()[0].refusal().is_none());
    });
    assert!(!work.exhausted);
}
