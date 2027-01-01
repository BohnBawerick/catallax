//! N04 source -> sew -> dimension edit -> cut -> saved-definition replay.
#[path = "../../catallax-topology/tests/common/tube.rs"]
mod fixture;
#[path = "../../catallax-topology/tests/common/parts.rs"]
mod parts;
use catallax_features::{
    evaluate_numerical,
    numerical::{NumericalEdit, NumericalOperation, NumericalRecipe},
};
use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{BudgetPolicy, Decider, NumericalRepair, with_operation_budget};
use catallax_shapes::{Curve, Surface};
use catallax_topology::numerical::{FittedBody, NumericalOptions};
use fixture::{q, tube};
use parts::Parts;

/// The tube with one corner of an edge split off it, to be sewn.
fn split() -> (Parts, [usize; 2]) {
    let mut source = tube();
    let keeper = source.edges[0].vertices[0];
    let removed = source.vertices.len();
    let mut vertex = source.vertices[keeper].clone();
    vertex.key = "split-endpoint".into();
    vertex.position[0] = &vertex.position[0] + &q("0.005");
    source.vertices.push(vertex);
    source.edges[0].vertices[0] = removed;
    (source, [keeper, removed])
}
fn recipe() -> NumericalRecipe {
    recipe_of(&split().0)
}
fn recipe_of(source: &Parts) -> NumericalRecipe {
    NumericalRecipe {
        name: "square-through-hole".into(),
        source: source.laid(true).unwrap(),
        sew: vec![split().1],
        options: NumericalOptions::default(),
        edits: vec![],
    }
}
fn edit(id: &str, operation: NumericalOperation) -> NumericalEdit {
    NumericalEdit {
        id: id.into(),
        options: NumericalOptions {
            tolerance_mm: q("0.002"),
            vertex_tolerance_mm: None,
        },
        operation,
    }
}
fn resize(axis: usize) -> NumericalEdit {
    edit(
        "height",
        NumericalOperation::Resize {
            axis,
            length_mm: q("2"),
        },
    )
}
fn cut(axis: usize, at: &str, keep_lower: bool) -> NumericalEdit {
    edit(
        "trim",
        NumericalOperation::Cut {
            axis,
            at_mm: q(at),
            keep_lower,
        },
    )
}
fn step(body: &FittedBody) -> Vec<u8> {
    let within = &body.options.tolerance_mm;
    write_fitted(&body.model, body.body, "", within, &mut Decider::default())
        .unwrap()
        .bytes
}
/// The stored tolerance of every edge and vertex.
fn stored(body: &FittedBody) -> Vec<Option<catallax_numbers::Rational>> {
    let (model, solid) = (&body.model, body.body);
    let edges = model.edges_of_body(solid).into_iter();
    let vertices = model.vertices_of_body(solid).into_iter();
    edges
        .map(|edge| model.edge(edge).tolerance.as_ref())
        .chain(vertices.map(|vertex| model.vertex(vertex).tolerance.as_ref()))
        .map(|tolerance| tolerance.map(|tolerance| tolerance.mm().clone()))
        .collect()
}
fn volume(body: &FittedBody) -> catallax_numbers::Rational {
    // Independent oriented polygon tetrahedra, including the negative hole loops.
    let d = body.edit().unwrap();
    let mut six = q("0");
    for face in 0..d.faces().len() {
        for boundary in d.uses(face).unwrap() {
            let points: Vec<_> = boundary
                .iter()
                .map(|own| {
                    let ends = d.edge_ends(own.edge);
                    let from = ends[usize::from(own.sense == catallax_topology::Sense::Reversed)];
                    d.position(from).unwrap()
                })
                .collect();
            let a = &points[0];
            for i in 1..points.len() - 1 {
                let b = &points[i];
                let c = &points[i + 1];
                six = six
                    + a[0].clone() * (&b[1] * &c[2] - &b[2] * &c[1])
                    + a[1].clone() * (&b[2] * &c[0] - &b[0] * &c[2])
                    + a[2].clone() * (&b[0] * &c[1] - &b[1] * &c[0]);
            }
        }
    }
    six / q("6")
}

#[test]
fn dimension_then_cut_replays_origins_repairs_current_checks_and_step() {
    let original = evaluate_numerical(&recipe(), &mut Decider::default()).unwrap();
    assert_eq!(volume(original.body()), q("12"));
    let resized = original.edit(resize(2), &mut Decider::default()).unwrap();
    assert_eq!(volume(resized.body()), q("24"));
    let final_body = resized
        .edit(cut(2, "1.5", true), &mut Decider::default())
        .unwrap();
    assert_eq!(volume(final_body.body()), q("18"));
    let counts = |body: &FittedBody| body.model.counts(body.body);
    assert_eq!(counts(final_body.body()), counts(original.body()));
    assert_eq!(final_body.body().options.tolerance_mm, q("0.002"));
    assert_eq!(final_body.repairs(), original.repairs());
    assert!(
        matches!(original.repairs(), [NumericalRepair::VertexMoved { vertex, .. }] if vertex == "split-endpoint")
    );
    for (key, origins) in original.face_origins() {
        assert!(origins.is_subset(&final_body.face_origins()[key]));
    }
    assert!(final_body.face_origins()["f0"].contains("edit:trim/cap"));
    let saved = final_body.recipe().to_json().unwrap();
    let parsed = NumericalRecipe::parse(&saved, &mut Decider::default()).unwrap();
    assert_eq!(parsed.to_json().unwrap(), saved);
    let replay = evaluate_numerical(&parsed, &mut Decider::default()).unwrap();
    assert_eq!(replay.face_origins(), final_body.face_origins());
    assert_eq!(stored(replay.body()), stored(final_body.body()));
    assert_eq!(step(replay.body()), step(final_body.body()));
    let direct_replay =
        catallax_features::replay_numerical(&saved, &mut Decider::default()).unwrap();
    assert_eq!(stored(direct_replay.body()), stored(replay.body()));
    assert_eq!(volume(original.body()), q("12"));
    if let Ok(dir) = std::env::var("CATALLAX_N04_CAPTURE") {
        std::fs::write(std::path::Path::new(&dir).join("recipe.json"), saved).unwrap();
        std::fs::write(
            std::path::Path::new(&dir).join("edited.step"),
            step(replay.body()),
        )
        .unwrap();
    }
    let mut expected_work = None;
    for _ in 0..3 {
        let (answer, work) = with_operation_budget(20_000_000, || {
            evaluate_numerical(&parsed, &mut Decider::default())
        });
        assert_eq!(stored(answer.unwrap().body()), stored(replay.body()));
        assert!(!work.exhausted);
        if let Some(expected) = expected_work {
            assert_eq!(work.used, expected);
        } else {
            expected_work = Some(work.used);
        }
    }
    println!(
        "N04 volume=18 hole=retained origins=retained repairs=1 work={}",
        expected_work.unwrap()
    );
}

#[test]
fn refused_edits_and_replay_are_atomic_and_share_the_request_limit() {
    let original = evaluate_numerical(&recipe(), &mut Decider::default()).unwrap();
    let before = original.recipe().to_json().unwrap();
    let bytes = step(original.body());
    for operation in [
        resize(3),
        cut(2, "0", true),
        cut(2, "2", true),
        edit(
            "zero",
            NumericalOperation::Resize {
                axis: 2,
                length_mm: q("0"),
            },
        ),
    ] {
        assert!(original.edit(operation, &mut Decider::default()).is_err());
        assert_eq!(original.recipe().to_json().unwrap(), before);
        assert_eq!(step(original.body()), bytes);
    }
    let (mut raw, _) = split();
    let Surface::Plane(p) = &mut raw.faces[0].surface else {
        panic!("plane")
    };
    p.origin.z = p.origin.z.clone() + q("0.003").into();
    let noisy = evaluate_numerical(&recipe_of(&raw), &mut Decider::default()).unwrap();
    let error = noisy.edit(resize(2), &mut Decider::default()).unwrap_err();
    assert_eq!(error.code, "numbers.numerical-tolerance-exceeded");
    let mut raw = recipe();
    raw.edits = vec![resize(2), cut(2, "1.5", true)];
    let (answer, work) =
        with_operation_budget(1, || evaluate_numerical(&raw, &mut Decider::default()));
    assert!(answer.is_err());
    assert!(work.exhausted);
    let mut dec = Decider::new(BudgetPolicy {
        max_precision_bits: 64,
        ..BudgetPolicy::default()
    });
    assert!(evaluate_numerical(&raw, &mut dec).is_err());
    raw.edits.push(resize(2));
    assert_eq!(
        evaluate_numerical(&raw, &mut Decider::default())
            .unwrap_err()
            .code,
        "features.numerical-definition"
    );
    let mut saved: serde_json::Value = serde_json::from_str(&before).unwrap();
    saved["source"]["vertices"][16]["position"][0] = "0.02".into();
    let parsed = NumericalRecipe::parse(&saved.to_string(), &mut Decider::default()).unwrap();
    assert!(evaluate_numerical(&parsed, &mut Decider::default()).is_err());
    assert_eq!(original.recipe().to_json().unwrap(), before);
}

#[test]
fn lower_cut_and_cyclic_coordinate_frame_preserve_the_hole_and_material() {
    // Cycle x,y,z to y,z,x, a proper rotation, then translate all source carriers.
    let (mut source, _) = split();
    for v in &mut source.vertices {
        v.position.rotate_right(1);
        v.position[0] = &v.position[0] + &q("10");
    }
    for e in &mut source.edges {
        let Curve::Line(l) = &mut e.curve else {
            panic!("line")
        };
        (l.origin.x, l.origin.y, l.origin.z) = (
            l.origin.z.clone() + q("10").into(),
            l.origin.x.clone(),
            l.origin.y.clone(),
        );
        (l.dir.x, l.dir.y, l.dir.z) = (l.dir.z.clone(), l.dir.x.clone(), l.dir.y.clone());
    }
    for f in &mut source.faces {
        let Surface::Plane(p) = &mut f.surface else {
            panic!("plane")
        };
        (p.origin.x, p.origin.y, p.origin.z) = (
            p.origin.z.clone() + q("10").into(),
            p.origin.x.clone(),
            p.origin.y.clone(),
        );
        for v in [&mut p.normal, &mut p.ref_dir] {
            (v.x, v.y, v.z) = (v.z.clone(), v.x.clone(), v.y.clone());
        }
    }
    let mut r = recipe_of(&source);
    r.edits = vec![resize(0), cut(0, "10.5", false)];
    let body = evaluate_numerical(&r, &mut Decider::default()).unwrap();
    assert_eq!(volume(body.body()), q("18"));
    assert!(body.face_origins()["f1"].contains("edit:trim/cap"));
    let laid = body.body().edit().unwrap();
    assert_eq!(laid.uses(0).unwrap().len(), 2);
    assert_eq!(laid.uses(1).unwrap().len(), 2);
    let parsed = NumericalRecipe::parse(&r.to_json().unwrap(), &mut Decider::default()).unwrap();
    assert_eq!(
        step(
            evaluate_numerical(&parsed, &mut Decider::default())
                .unwrap()
                .body()
        ),
        step(body.body())
    );
}

#[test]
fn decoding_is_charged_before_json_parsing() {
    let (result, work) = with_operation_budget(1, || {
        catallax_features::replay_numerical(
            "this is deliberately invalid JSON",
            &mut Decider::default(),
        )
    });
    assert!(
        work.exhausted,
        "JSON decoding began before allowance accounting"
    );
    assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
}

#[test]
fn non_axial_retained_trace_refuses_literal_clip() {
    let (mut source, _) = split();
    let edge = source
        .edges
        .iter_mut()
        .find(|e| {
            source.vertices[e.vertices[0]].position[2] != source.vertices[e.vertices[1]].position[2]
        })
        .unwrap();
    let Curve::Line(line) = &mut edge.curve else {
        panic!("line")
    };
    line.dir.x = q("0.0001").into();
    let original = evaluate_numerical(&recipe_of(&source), &mut Decider::default()).unwrap();
    let resized = original.edit(resize(2), &mut Decider::default()).unwrap();
    assert!(
        resized
            .edit(cut(2, "1.5", true), &mut Decider::default())
            .is_err(),
        "nominal vertex alignment must not admit a non-axial retained trace"
    );
}
