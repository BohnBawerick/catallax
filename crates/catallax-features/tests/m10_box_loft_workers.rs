//! Box-loft Booleans with each kernel worker count, isolated from other tests.
#[path = "m10_box_loft/support.rs"]
mod support;
use catallax_numbers::{
    Decider, run_ahead_adopted, set_run_ahead_wait, set_threads, with_operation_budget,
};
use catallax_shapes::RPoint3;
use serde_json::json;
use std::{collections::BTreeSet, num::NonZeroUsize};
use support::{loft_steps, recipe};

/// The Boolean of the loft with a box and its charged work.
fn boolean(kind: &str, case: &str) -> ((usize, usize, usize), u64) {
    let (size, at) = match case {
        // Crosses the roof's sides and ridge between the end caps.
        "side" => (["2", "10", "1"], ["1", "1", "1/2"]),
        // Takes the top off the ridge in one closed loop.
        _ => (["10", "10", "1"], ["-3", "5/2", "1/2"]),
    };
    let mut steps = loft_steps();
    steps.push(json!({"id":"box","op":"block","size":size,
        "pose":{"rotation":["1","0","0","0"],"translation":at}}));
    steps.push(json!({"id":"cut","op":"boolean","kind":kind,"target":"loft","tool":"box"}));
    let recipe = recipe(steps, "cut");
    let (result, work) = with_operation_budget(20_000_000, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    let mut built = result.unwrap_or_else(|error| panic!("{kind} {case} {work:?}: {error:?}"));
    assert!(!work.exhausted, "{kind} {case}: {work:?}");
    let body = built.model.body(built.result);
    assert_eq!(
        body.kind,
        catallax_topology::BodyKind::Solid,
        "{kind} {case}"
    );
    assert_eq!(body.lumps.len(), 1, "{kind} {case}: connected material");
    assert!(body.wires.is_empty(), "{kind} {case}: stray wires");
    let faults = built.model.check(built.result);
    assert!(faults.is_empty(), "{kind} {case}: {faults:?}");
    let faces = built.model.faces_of_body(built.result);
    let edges = built.model.edges_of_body(built.result);
    let vertices: BTreeSet<_> = edges
        .iter()
        .flat_map(|&id| {
            let edge = built.model.edge(id);
            [edge.start, edge.end].into_iter().flatten()
        })
        .collect();
    if case == "side" {
        let above_roof_in_box = RPoint3::new(2.into(), 5.into(), 1.into());
        let expected = if kind == "union" {
            catallax_boolean::Containment::Inside
        } else {
            catallax_boolean::Containment::Outside
        };
        let actual = catallax_boolean::classify_point(
            &mut built.model,
            built.result,
            &above_roof_in_box,
            &mut Decider::default(),
        );
        assert!(
            matches!(actual, catallax_numbers::Outcome::Proven(found) if found == expected),
            "{kind} {case} at {above_roof_in_box:?}: expected {expected:?}, got {actual:?}"
        );
    }
    ((faces.len(), edges.len(), vertices.len()), work.used)
}

// The top cut fits the 20M proof allowance since the P15 third batch: its
// sections are read through certified boxes. Main refused it there.
#[test]
fn box_loft_booleans_build_with_same_answers_on_every_worker_count() {
    let jobs = [
        ("subtract", "side", (9, 18, 12)),
        ("subtract", "top", (7, 12, 8)),
        ("union", "side", (9, 18, 12)),
        ("union", "top", (11, 24, 16)),
        ("intersect", "side", (6, 12, 8)),
        ("intersect", "top", (4, 6, 4)),
    ];
    let mut serial = None;
    for workers in [1, 2, 4] {
        set_threads(NonZeroUsize::new(workers));
        set_run_ahead_wait(workers > 1);
        let adopted_before = run_ahead_adopted();
        let answers = jobs.map(|(kind, case, expected)| {
            let (answer, work) = boolean(kind, case);
            println!("WORK boolean workers={workers} {kind} {case}: {work} units; {answer:?}");
            assert_eq!(answer, expected, "{kind} {case}");
            (answer, work)
        });
        if workers > 1 {
            assert!(
                run_ahead_adopted() > adopted_before,
                "no worker decision adopted at {workers} threads"
            );
        }
        if let Some(baseline) = serial {
            assert_eq!(answers, baseline, "kernel workers={workers}");
        } else {
            serial = Some(answers);
        }
    }
    set_run_ahead_wait(false);
    set_threads(None);
}
