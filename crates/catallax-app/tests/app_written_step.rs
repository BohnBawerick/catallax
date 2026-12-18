//! Parts built the way SolidDraft builds them, written by the exact STEP
//! writer with SolidDraft's options, read back exactly and edited directly.
//! SolidDraft's phase 6 work found that such files lost what Catallax's own
//! fixtures kept: a recess across a cylinder's seam did not reopen, and direct
//! edits refused every face because no bound is marked `FACE_OUTER_BOUND`.
use std::sync::Arc;

use catallax_import::{
    ImportOptions, Surface,
    direct::{DirectSolid, Edit},
    sha256_hex,
    tolerant::opened::{self, BodyView, Tier},
};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_step::{StepOptions, write_step};
use catallax_topology::Model;
use serde_json::{Value, json};

fn r(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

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

fn extrude(id: &str, profile: &str, distance: &str) -> Value {
    json!({"id": id, "op": "extrude", "profile": profile, "distance": distance})
}

fn subtract(id: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": "subtract", "target": target, "tool": tool})
}

fn recipe(steps: Vec<Value>) -> Recipe {
    let result = steps.last().unwrap()["id"].as_str().unwrap().to_owned();
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "app part", "steps": steps, "result": result})
            .to_string(),
    )
    .unwrap()
}

/// A round bar of radius 10 and length 40 on the z axis, as SolidDraft
/// extrudes a circle, with its seam at +x, less a box cut from z0 for length.
fn bar_with_recess(x: [&str; 2], y: [&str; 2], z0: &str, length: &str) -> Recipe {
    recipe(vec![
        json!({"id": "stock", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
            "loops": [[{"kind": "circle", "id": "rim", "centre": ["0", "0"], "radius": "10"}]]}),
        extrude("bar", "stock", "40"),
        sketch("outline", z0, rectangle(x, y)),
        extrude("tool", "outline", length),
        subtract("recess", "bar", "tool"),
    ])
}

/// SolidDraft's rounded top: a 35 x 25 x 25 block whose four top edges have
/// rounds of radius 2. The rounds meet in elliptic mitres, and the writer gives
/// their u/v curves as splines over the mitres' angles, in decimals.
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

/// SolidDraft's P13 pocket part: a 30 x 24 x 12 block with pockets 6 and 4 deep.
fn pockets() -> Recipe {
    recipe(vec![
        sketch("base", "0", rectangle(["-15", "15"], ["-12", "12"])),
        extrude("block", "base", "12"),
        sketch("deep", "6", rectangle(["-10", "-6"], ["-2", "2"])),
        extrude("deep_tool", "deep", "10"),
        subtract("first", "block", "deep_tool"),
        sketch("shallow", "8", rectangle(["6", "10"], ["-2", "2"])),
        extrude("shallow_tool", "shallow", "10"),
        subtract("second", "first", "shallow_tool"),
    ])
}

/// A 40 x 30 x 10 block with a boss whose north top edge has a 2 mm chamfer.
fn chamfered_boss() -> Recipe {
    recipe(vec![
        sketch("base", "0", rectangle(["0", "40"], ["0", "30"])),
        extrude("block", "base", "10"),
        sketch("top", "10", rectangle(["10", "30"], ["10", "20"])),
        extrude("boss", "top", "6"),
        json!({"id": "joined", "op": "boolean", "kind": "union", "target": "block", "tool": "boss"}),
        json!({"id": "bevel", "op": "chamfer", "body": "joined", "distance": "2",
            "edges": [{"between": [{"step": "boss", "role": "end"},
                {"step": "boss", "role": {"side": {"segment": "c"}}}]}]}),
    ])
}

/// SolidDraft's filleted boss: a 60 x 40 x 10 box with a boss of radius 10
/// and height 10 at (30, 20), and a fillet of radius 2 round the boss's root.
/// The writer closes the fillet's torus with a seam across its tube.
fn filleted_boss() -> Recipe {
    recipe(vec![
        sketch("base", "0", rectangle(["0", "60"], ["0", "40"])),
        extrude("block", "base", "10"),
        json!({"id": "top", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "10"]},
            "loops": [[{"kind": "circle", "id": "rim", "centre": ["30", "20"], "radius": "10"}]]}),
        extrude("boss", "top", "10"),
        json!({"id": "joined", "op": "boolean", "kind": "union", "target": "block", "tool": "boss"}),
        json!({"id": "round", "op": "fillet", "body": "joined", "radius": "2",
            "edges": [{"between": [{"step": "block", "role": "end"},
                {"step": "boss", "role": {"side": {"segment": "rim"}}}]}]}),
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
        curve_tolerance: r("0.0000001"),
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
    assert!(
        imported.derivative.is_none(),
        "an exact reopening moves nothing"
    );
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
    for edge in original.edges_of_body(body) {
        let curve = both
            .geom_mut()
            .add_curve(original.geom().curve(original.edge(edge).curve).clone());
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
        let point = both
            .geom_mut()
            .add_point(original.geom().point(original.vertex(vertex).point).clone());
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
    let opened = opened::open_step(
        &bytes,
        &sha256_hex(&bytes),
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(opened.bodies()[0].tier(), Tier::ValidSolid);
}

#[test]
fn recesses_across_the_cylinder_seam_reopen_exactly() {
    let ((), work) = with_operation_budget(100_000_000, || {
        // The bar's seam runs through each of these recesses: its bound walks
        // the seam's two pieces, so the recess is split around a rim.
        reopens_exactly(&bar_with_recess(["6", "16"], ["-15", "15"], "10", "20"));
        reopens_exactly(&bar_with_recess(["6", "16"], ["-6", "6"], "10", "20"));
        // Away from the seam, and along the whole bar, as before.
        reopens_exactly(&bar_with_recess(["-15", "15"], ["6", "16"], "10", "20"));
        reopens_exactly(&bar_with_recess(["-6", "6"], ["6", "16"], "-5", "50"));
    });
    assert!(!work.exhausted);
}

#[test]
fn a_block_with_mitred_rounds_reopens_and_takes_the_p13_edits() {
    let ((), work) = with_operation_budget(400_000_000, || {
        let (_, _, bytes) = written(&rounded_top());
        let sha = sha256_hex(&bytes);
        // The tolerant reader alone admits the block. Its mitres' u/v splines
        // start at the decimal 1.5707963267948966, whose nearest binary64
        // value lies below the spline's interval.
        let native = catallax_import::tolerant::admission::import_step(
            &bytes,
            &sha,
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(native.bodies().len(), 1);
        assert_eq!(native.body_failures().count(), 0);
        // The default opening rebuilds the mitres on the rounds' exact
        // carriers and certifies the block.
        let opened = opened::open_step(
            &bytes,
            &sha,
            &StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(opened.bodies()[0].tier(), Tier::ValidSolid);
        assert!(opened.bodies()[0].refusal().is_none());
        let part = DirectSolid::from_opened(Arc::new(opened), 0, &mut Decider::default()).unwrap();
        // The top rises with its rounds, and the walls grow under them.
        let (_, raised) = edit(
            &part,
            Edit::OffsetFace {
                face: plane(&part, 2, "25"),
                distance_mm: r("1"),
            },
        );
        assert_eq!(largest(&raised, 2), r("26"));
        // A wall moves out with its round, and the rounds along the top stretch.
        let (_, moved) = edit(
            &part,
            Edit::MoveFace {
                face: plane(&part, 0, "35"),
                translation_mm: [r("1"), r("0"), r("0")],
                turn: None,
            },
        );
        assert_eq!(largest(&moved, 0), r("36"));
        let (_, offset) = edit(
            &part,
            Edit::OffsetFace {
                face: plane(&part, 1, "0"),
                distance_mm: r("1"),
            },
        );
        assert_eq!(offset.iter().map(|p| p[1].clone()).min().unwrap(), r("-1"));
        // Deleting a round removes the chain and restores the sharp block.
        let round = part
            .faces()
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder(..)))
            .unwrap()
            .name
            .clone();
        let (sharp, corners) = edit(&part, Edit::DeleteFillet { face: round });
        assert_eq!(sharp.faces().len(), 6);
        assert!(corners.contains(&["35", "25", "25"].map(r)));
    });
    assert!(!work.exhausted);
}

fn editable(recipe: &Recipe) -> DirectSolid {
    let (_, _, bytes) = written(recipe);
    let opened = opened::open_step(
        &bytes,
        &sha256_hex(&bytes),
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(opened.bodies()[0].tier(), Tier::ValidSolid);
    DirectSolid::from_opened(Arc::new(opened), 0, &mut Decider::default()).unwrap()
}

/// The source key of the plane normal to `axis` at `value`.
fn plane(solid: &DirectSolid, axis: usize, value: &str) -> String {
    let found: Vec<_> = solid
        .faces()
        .iter()
        .filter(|f| {
            matches!(&f.surface, Surface::Plane(p)
                if (0..3).all(|i| (i == axis) != p.axis[i].is_zero()) && p.origin[axis] == r(value))
        })
        .collect();
    let [face] = found[..] else {
        panic!("one plane at {value} along axis {axis}")
    };
    face.name.clone()
}

/// Applies the edit, writes the numerical result and reads back its vertices.
fn edit(solid: &DirectSolid, edit: Edit) -> (DirectSolid, Vec<[Rational; 3]>) {
    let after = solid
        .apply(
            edit,
            Default::default(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
    let BodyView::Numerical(body) = after.body() else {
        panic!("an edited body is numerical")
    };
    let file = catallax_step::numerical::build(body, &Default::default(), &mut Decider::default())
        .unwrap();
    file.check_written(file.bytes(), &mut Decider::default())
        .unwrap();
    let read = catallax_import::read_step(file.bytes()).unwrap();
    let points = read.solids[0]
        .faces
        .iter()
        .flat_map(|f| &f.loops)
        .flat_map(|b| &b.edges)
        .flat_map(|e| [e.start.point.clone(), e.end.point.clone()])
        .collect();
    (after, points)
}

fn largest(points: &[[Rational; 3]], axis: usize) -> Rational {
    points.iter().map(|p| p[axis].clone()).max().unwrap()
}

#[test]
fn app_written_planar_parts_take_the_p13_edits() {
    let ((), work) = with_operation_budget(400_000_000, || {
        let part = editable(&pockets());
        let wall = plane(&part, 0, "15");
        let (_, moved) = edit(
            &part,
            Edit::MoveFace {
                face: wall.clone(),
                translation_mm: [r("1"), r("0"), r("0")],
                turn: None,
            },
        );
        assert_eq!(largest(&moved, 0), r("16"));
        let (_, offset) = edit(
            &part,
            Edit::OffsetFace {
                face: wall,
                distance_mm: r("1"),
            },
        );
        assert_eq!(largest(&offset, 0), r("16"));
        let (deep, shallow) = (plane(&part, 2, "6"), plane(&part, 2, "8"));
        let support = part
            .faces()
            .iter()
            .find(|f| f.name == shallow)
            .unwrap()
            .surface
            .clone();
        let (replaced, _) = edit(
            &part,
            Edit::ReplaceFace {
                face: deep.clone(),
                surface: Box::new(support),
            },
        );
        let floor = replaced.faces().iter().find(|f| f.name == deep).unwrap();
        assert!(matches!(&floor.surface, Surface::Plane(p) if p.origin[2] == r("8")));

        let part = editable(&chamfered_boss());
        let bevel = part
            .faces()
            .iter()
            .find(|f| {
                matches!(&f.surface, Surface::Plane(p)
                if !p.axis[1].is_zero() && !p.axis[2].is_zero())
            })
            .unwrap()
            .name
            .clone();
        let (sharp, corners) = edit(&part, Edit::DeleteFace { face: bevel });
        assert_eq!(sharp.faces().len() + 1, part.faces().len());
        for corner in [["10", "20", "16"], ["30", "20", "16"]] {
            assert!(corners.contains(&corner.map(r)), "{corner:?}");
        }
    });
    assert!(!work.exhausted);
}

#[test]
fn a_bar_with_a_recess_takes_end_edits() {
    let ((), work) = with_operation_budget(400_000_000, || {
        let bar = editable(&bar_with_recess(["-15", "15"], ["6", "16"], "10", "20"));
        let end = plane(&bar, 2, "40");
        for change in [
            Edit::OffsetFace {
                face: end.clone(),
                distance_mm: r("1"),
            },
            Edit::MoveFace {
                face: end.clone(),
                translation_mm: [r("0"), r("0"), r("1")],
                turn: None,
            },
        ] {
            let (_, points) = edit(&bar, change);
            assert_eq!(largest(&points, 2), r("41"));
        }
    });
    assert!(!work.exhausted);
}

#[test]
fn a_boss_wall_offset_carries_its_fillet_seam() {
    use catallax_import::{Curve, direct::Construction};
    let ((), work) = with_operation_budget(100_000_000, || {
        let part = editable(&filleted_boss());
        let wall = part
            .faces()
            .iter()
            .find(|f| matches!(f.surface, Surface::Cylinder(..)))
            .unwrap()
            .name
            .clone();
        let (after, points) = edit(
            &part,
            Edit::OffsetFace {
                face: wall,
                distance_mm: r("1"),
            },
        );
        let record = &after.history()[0];
        assert_eq!(record.construction, Construction::Rational);
        // The wall, the fillet, the boss's cap and the box's top change.
        assert_eq!(record.modified_faces.len(), 4);
        // The fillet keeps its tube and grows with the wall.
        assert!(after.faces().iter().any(|f| matches!(&f.surface,
            Surface::Torus(_, major, minor) if major == &r("13") && minor == &r("2"))));
        // Its seam across the tube moved out by 1 with the tube's centre
        // circle, and so did the seam's ends on the wall and on the box.
        let seams: Vec<_> = after
            .faces()
            .iter()
            .flat_map(|f| &f.loops)
            .flat_map(|b| &b.edges)
            .filter_map(|e| match &e.curve {
                Curve::Circle(frame, radius) if frame.axis[2].is_zero() => {
                    Some((frame.origin.clone(), radius.clone()))
                }
                _ => None,
            })
            .collect();
        assert!(!seams.is_empty());
        assert!(
            seams
                .iter()
                .all(|seam| *seam == (["43", "20", "12"].map(r), r("2")))
        );
        for end in [["41", "20", "12"], ["43", "20", "10"]] {
            assert!(points.contains(&end.map(r)), "{end:?}");
        }
    });
    assert!(!work.exhausted);
}
