//! Rounds and slots extruded from and up to an extruded spline wall, joined and
//! cut, and the resulting bodies moved. Every expected volume is worked out by
//! hand from the profile and the wall's own polynomial.

use catallax_features::evaluate;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

const FLAT: [&str; 4] = ["1", "0", "0", "0"];
const UPRIGHT: [&str; 4] = ["1", "1", "0", "0"];

fn pose(rotation: [&str; 4], at: [&str; 3]) -> Value {
    json!({"rotation": rotation, "translation": at})
}

/// The body under the wall `z = 2x - x^2/2` from `x = 0` to `4`, 4 long.
fn roof() -> (Vec<Value>, f64) {
    let section = json!([
        {"kind":"bezier","id":"wall","controls":[["2","4"]],"to":["4","0"]},
        {"kind":"line","id":"floor","to":["0","0"]}]);
    (target(section), 4.0 * 16.0 / 3.0)
}

/// The body under an uneven cubic wall, down to `z = -1`. The area under the
/// wall is 31/5.
fn uneven() -> (Vec<Value>, f64) {
    let section = json!([
        {"kind":"bezier","id":"wall","controls":[["1","2"],["3","3"]],"to":["4","1"]},
        {"kind":"line","id":"right","to":["4","-1"]},
        {"kind":"line","id":"floor","to":["0","-1"]},
        {"kind":"line","id":"left","to":["0","0"]}]);
    (target(section), 4.0 * (4.0 + 31.0 / 5.0))
}

fn target(section: Value) -> Vec<Value> {
    vec![
        json!({"id":"section","op":"sketch","plane":pose(UPRIGHT, ["0","0","0"]),"loops":[section]}),
        json!({"id":"target","op":"extrude","profile":"section","direction":["0","1","0"],"distance":"4"}),
    ]
}

fn sketch(at: [&str; 3], outline: Value) -> Value {
    json!({"id":"profile","op":"sketch","plane":pose(FLAT, at),"loops":[outline]})
}

fn circle() -> Value {
    json!([{"kind":"circle","id":"round","centre":["0","0"],"radius":"1/2"}])
}

fn wall() -> Value {
    json!({"face":{"step":"target","role":{"side":{"segment":"wall"}}}})
}

/// A boss of the profile that starts on the wall and ends `distance` along
/// `-direction` from it.
fn from_wall(outline: Value, direction: [&str; 3], distance: &str) -> [Value; 2] {
    [
        sketch(["21/10", "19/10", "2"], outline),
        json!({"id":"boss","op":"extrude_from","target":"target","profile":"profile",
            "start":wall(),"direction":direction,"distance":distance}),
    ]
}

fn combined(kind: &str) -> Value {
    json!({"id":"result","op":"boolean","kind":kind,"target":"target","tool":"boss"})
}

fn run(steps: Vec<Value>, result: &str) -> Result<catallax_features::Built, String> {
    let recipe = json!({"format":"catallax-recipe/6","name":"round-on-spline-wall",
        "steps":steps,"result":result});
    let recipe = Recipe::parse(&recipe.to_string()).expect("a valid recipe");
    let (built, _) =
        with_operation_budget(100_000_000, || evaluate(&recipe, &mut Decider::default()));
    built.map_err(|error| error.to_string())
}

/// The body builds sound, has the volume and can be written to a file.
fn holds(name: &str, steps: Vec<Value>, result: &str, expected: f64) {
    let built = run(steps, result).unwrap_or_else(|error| panic!("{name}: {error}"));
    let (model, body) = (&built.model, built.result);
    assert!(model.check(body).is_empty(), "{name}: topology");
    let mut dec = Decider::default();
    let faults = catallax_boolean::check_body(model, body, &mut dec).unwrap();
    assert!(faults.is_empty(), "{name}: {faults:?}");
    let volume = catallax_measure::volume(model, body, &Default::default(), &mut dec)
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .value;
    for bound in [volume.lo, volume.hi] {
        let bound = bound.to_f64_nearest();
        assert!(
            (bound - expected).abs() < 1e-9,
            "{name}: {bound} is not {expected}"
        );
    }
    catallax_step::write_step(
        model,
        &[body],
        &Default::default(),
        &mut dec,
        &mut Vec::new(),
    )
    .unwrap_or_else(|error| panic!("{name}: {error:?}"));
}

#[test]
fn a_round_from_the_wall_builds_joins_cuts_and_moves() {
    let area = PI / 4.0;
    for (name, (base, volume)) in [("roof", roof()), ("uneven", uneven())] {
        let with = |distance: &str, more: Vec<Value>| {
            let mut steps = base.clone();
            steps.extend(from_wall(circle(), ["0", "0", "-1"], distance));
            steps.extend(more);
            steps
        };
        holds(name, with("-2", vec![]), "boss", 2.0 * area);
        let joined = volume + 2.0 * area;
        holds(name, with("-2", vec![combined("union")]), "result", joined);
        holds(
            name,
            with("1", vec![combined("subtract")]),
            "result",
            volume - area,
        );
        // A moved copy moves the ring where the round meets the wall.
        let mirror = json!({"id":"moved","op":"mirror","body":"result",
            "plane":{"point":["30","0","0"],"normal":["2","1","0"]},"keep_original":true});
        let moved = with("-2", vec![combined("union"), mirror]);
        holds(name, moved, "moved", 2.0 * joined);
    }
}

/// A caller that requires a curve in the parameters of every curved face has a
/// second writer, which starts on this code.
#[test]
fn a_file_with_every_parameter_curve_keeps_its_own_refusal() {
    let mut steps = roof().0;
    steps.extend(from_wall(circle(), ["0", "0", "-1"], "-2"));
    let built = run(steps, "boss").unwrap();
    let options = catallax_step::StepOptions {
        seams: catallax_step::Seams::Required,
        ..Default::default()
    };
    let refusal = catallax_step::write_step(
        &built.model,
        &[built.result],
        &options,
        &mut Decider::default(),
        &mut Vec::new(),
    )
    .unwrap_err();
    assert_eq!(refusal.code, catallax_numbers::GEOMETRIC_GAP_UNPROVEN);
}

#[test]
fn a_leaning_round_from_the_wall_builds_and_joins() {
    // The sweep leans by 3 in 5, so its section square to itself is 4/5 of the
    // circle.
    let boss = PI / 4.0 * 2.0 * 0.8;
    let (base, volume) = roof();
    let mut steps = base;
    steps.extend(from_wall(circle(), ["0", "-3", "-4"], "-2"));
    holds("boss", steps.clone(), "boss", boss);
    steps.push(combined("union"));
    holds("joined", steps, "result", volume + boss);
}

#[test]
fn a_round_down_to_the_wall_builds_and_joins() {
    // From z = 6 over a circle about x = 2.1: the mean of x^2 is 2.1^2 + 1/16.
    let boss = PI / 4.0 * (6.0 - 2.0 * 2.1 + (2.1 * 2.1 + 1.0 / 16.0) / 2.0);
    let (base, volume) = roof();
    let mut steps = base;
    steps.push(sketch(["21/10", "19/10", "6"], circle()));
    steps.push(
        json!({"id":"boss","op":"extrude_to","target":"target","profile":"profile",
        "limit":wall(),"direction":["0","0","-1"]}),
    );
    holds("boss", steps.clone(), "boss", boss);
    steps.push(combined("union"));
    holds("joined", steps, "result", volume + boss);
}
