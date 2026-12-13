//! Box-loft Booleans with each kernel worker count, isolated from other tests.
#[path = "m10_box_loft/support.rs"]
mod support;
use catallax_numbers::{
    Decider, Rational, run_ahead_adopted, set_run_ahead_wait, set_threads, with_operation_budget,
};
use catallax_shapes::RPoint3;
use serde_json::json;
use std::{collections::BTreeSet, num::NonZeroUsize, sync::Mutex};
use support::{loft_steps, recipe};

/// The Boolean of the loft with a box and its charged work.
fn boolean(kind: &str, case: &str, replay: bool) -> ((usize, usize, usize), u64) {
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
    set_run_ahead_wait(replay);
    let (result, work) = with_operation_budget(20_000_000, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    set_run_ahead_wait(false);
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
    let (witness, retained) = match case {
        "side" => (RPoint3::new(2.into(), 5.into(), 1.into()), kind == "union"),
        _ => (
            RPoint3::new(2.into(), Rational::from_ratio(11, 4).unwrap(), 1.into()),
            kind != "subtract",
        ),
    };
    let expected = if retained {
        catallax_boolean::Containment::Inside
    } else {
        catallax_boolean::Containment::Outside
    };
    let actual = catallax_boolean::classify_point(
        &mut built.model,
        built.result,
        &witness,
        &mut Decider::default(),
    );
    assert!(
        matches!(actual, catallax_numbers::Outcome::Proven(found) if found == expected),
        "{kind} {case} at {witness:?}: expected {expected:?}, got {actual:?}"
    );
    ((faces.len(), edges.len(), vertices.len()), work.used)
}

const TOP: [(usize, usize, usize); 3] = [(7, 12, 8), (11, 24, 16), (4, 6, 4)];

// Kernel thread count and replay mode are process-wide.
static SETTINGS: Mutex<()> = Mutex::new(());

fn compare_workers(case: &str, topology: [(usize, usize, usize); 3], counts: &[usize], wait: bool) {
    let _settings = SETTINGS.lock().unwrap();
    let mut serial = None;
    for &workers in counts {
        set_threads(NonZeroUsize::new(workers));
        let replay = wait && workers > 1;
        let adopted_before = run_ahead_adopted();
        let answers = ["subtract", "union", "intersect"].map(|kind| boolean(kind, case, replay));
        assert_eq!(answers.map(|(shape, _)| shape), topology, "{case}");
        if replay {
            assert!(
                run_ahead_adopted() > adopted_before,
                "no worker decision adopted at {workers} threads"
            );
        }
        if let Some(baseline) = serial {
            assert_eq!(answers, baseline, "{case} at {workers} kernel threads");
        } else {
            serial = Some(answers);
        }
    }
    set_threads(None);
}

#[test]
fn box_loft_booleans_build_with_same_answers_on_every_worker_count() {
    compare_workers(
        "side",
        [(9, 18, 12), (9, 18, 12), (6, 12, 8)],
        &[1, 2, 4],
        false,
    );
}

#[test]
fn top_cuts_match_the_serial_answers_at_four_workers() {
    compare_workers("top", TOP, &[1, 4], false);
}

#[test]
#[ignore = "six forced top-cut replays run in step-regressions-slow"]
fn top_cuts_match_the_serial_answers_with_forced_replay() {
    compare_workers("top", TOP, &[1, 2, 4], true);
}
