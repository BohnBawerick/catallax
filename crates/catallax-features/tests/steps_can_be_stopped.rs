//! Every step ends when its deadline passes and when its user cancels it, and under the usual
//! allowance it answers or refuses in good time.

use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_numbers::{CANCELLED, Decider, Refusal, stoppable, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::{
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::{Duration, Instant},
};

/// What an application gives a build.
const USUAL: u64 = 100_000_000;
const LATE: Duration = Duration::from_secs(1);

fn recipe(steps: &[Value]) -> Recipe {
    Recipe::parse(
        &json!({"format": "catallax-recipe/6", "name": "part", "steps": steps,
            "result": steps.last().unwrap()["id"]})
        .to_string(),
    )
    .unwrap()
}

/// A bar of 30 mm with round rims, and a hole along it through the rims. It is a public part.
/// To meet the hole with the rims exactly takes hours of arithmetic that no decision asks for.
fn hole_through_the_rims() -> Recipe {
    recipe(&[
        json!({"id": "bar", "op": "cylinder", "radius": "15", "height": "60",
            "pose": {"rotation": ["1", "-1", "0", "0"], "translation": ["0", "-30", "0"]}}),
        json!({"id": "round", "op": "fillet", "body": "bar", "radius": "5", "edges": "all"}),
        json!({"id": "hole", "op": "hole", "target": "round", "diameter": "3.6125",
            "depth": "through", "tip": "flat",
            "at": [{"id": "h", "point": ["0.7827", "-59.4253", "-11.7173"],
                "direction": ["0", "1", "0"]}]}),
    ])
}

type Answer = Result<Result<EvaluationOutcome, BuildError>, Refusal>;

fn run(recipe: &Recipe, cancel: Option<Arc<AtomicBool>>, dec: &mut Decider) -> Answer {
    with_operation_budget(USUAL, || {
        stoppable(None, cancel, || {
            let (files, opened) = (ImportFiles::new(), OpenedFiles::new());
            evaluate_outcome_with_opened(recipe, None, &files, &opened, dec)
        })
    })
    .0
}

/// The code of what stopped a request, if anything did.
fn stopped(answer: &Answer) -> Option<&'static str> {
    match answer {
        Err(why) => Some(why.code),
        Ok(Err(BuildError::Geometry { refusal, .. })) => Some(refusal.code),
        Ok(_) => None,
    }
}

/// Stops a recipe after this time, once each way.
fn stop_after(recipe: &Recipe, time: Duration) -> [Option<&'static str>; 2] {
    let began = Instant::now();
    let mut dec = Decider::default();
    dec.set_deadline(Some(began + time));
    let at_deadline = run(recipe, None, &mut dec);
    assert!(began.elapsed() < time + LATE, "{:?}", began.elapsed());

    let (flag, began) = (Arc::new(AtomicBool::new(false)), Instant::now());
    let set = flag.clone();
    std::thread::spawn(move || {
        std::thread::sleep(time);
        set.store(true, Ordering::Relaxed);
    });
    let cancelled = run(recipe, Some(flag), &mut Decider::default());
    assert!(began.elapsed() < time + LATE, "{:?}", began.elapsed());
    [stopped(&at_deadline), stopped(&cancelled)]
}

#[test]
fn a_hole_that_takes_hours_ends_when_it_is_told_to() {
    let codes = stop_after(&hole_through_the_rims(), Duration::from_millis(1500));
    assert_eq!(codes, [Some("numbers.deadline"), Some(CANCELLED)]);
}

#[test]
fn a_hole_that_takes_hours_exactly_is_answered_in_good_time() {
    let began = Instant::now();
    let answer = run(&hole_through_the_rims(), None, &mut Decider::default());
    assert!(
        began.elapsed() < Duration::from_secs(60),
        "{:?}",
        began.elapsed()
    );
    assert!(matches!(answer, Ok(Ok(_))), "{:?}", stopped(&answer));
}
