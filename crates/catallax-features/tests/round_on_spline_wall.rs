//! Rounds extruded from and up to an extruded spline wall, joined and cut, the
//! resulting bodies moved, and such walls cut by slanted planes. Every expected
//! volume is worked out by hand from the profile and the wall's own polynomial.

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
    near(name, steps, result, expected, 1e-9);
}

/// [`holds`] for a volume whose own sum is only this exact.
fn near(name: &str, steps: Vec<Value>, result: &str, expected: f64, within: f64) {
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
            (bound - expected).abs() < within,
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

/// The integral over the pieces of `[0, 4]` of the wall's height times a length
/// that is linear on each piece. Simpson's rule is exact for it.
fn under(height: impl Fn(f64) -> f64, pieces: &[[f64; 2]], length: impl Fn(f64) -> f64) -> f64 {
    pieces
        .iter()
        .map(|[a, b]| {
            let at = |x: f64| height(x) * length(x);
            // The length may jump between pieces, so each is read from inside.
            let (a, b) = (a + 1e-13, b - 1e-13);
            (b - a) / 6.0 * (at(a) + 4.0 * at(0.5 * (a + b)) + at(b))
        })
        .sum()
}

fn arch(x: f64) -> f64 {
    2.0 * x - 0.5 * x * x
}

/// The body over `z = -4` under the wall `z = x^2/4 - x`, 4 long.
fn dish() -> (Vec<Value>, f64) {
    let section = json!([
        {"kind":"bezier","id":"wall","controls":[["2","-2"]],"to":["4","0"]},
        {"kind":"line","id":"right","to":["4","-4"]},
        {"kind":"line","id":"floor","to":["0","-4"]},
        {"kind":"line","id":"left","to":["0","0"]}]);
    (target(section), 4.0 * (16.0 - 8.0 / 3.0))
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id":id,"op":"boolean","kind":kind,"target":target,"tool":tool})
}

/// A round of radius `radius` about `at`, from the wall of `target`.
fn round(id: &str, target: &str, radius: &str, at: [&str; 2], distance: &str) -> [Value; 2] {
    let profile = format!("{id}-profile");
    [
        json!({"id":profile,"op":"sketch","plane":pose(FLAT, [at[0], at[1], "6"]),
            "loops":[[{"kind":"circle","id":"round","centre":["0","0"],"radius":radius}]]}),
        json!({"id":id,"op":"extrude_from","target":target,"profile":profile,
            "start":wall(),"direction":["0","0","-1"],"distance":distance}),
    ]
}

/// The roof with one boss, 2 high, as step `one`.
fn bossed() -> (Vec<Value>, f64) {
    let (mut steps, volume) = roof();
    steps.extend(round("boss", "target", "1/2", ["21/10", "19/10"], "-2"));
    steps.push(boolean("one", "union", "target", "boss"));
    (steps, volume + PI / 2.0)
}

#[test]
fn a_wall_cut_by_planes_turned_about_the_vertical() {
    // The block's corner is at (2, 2), and its sides turn by 3-4-5 angles: the
    // block holds the points above both lines, for either turn.
    let left = |x: f64| {
        if x < 2.0 {
            2.0 + 4.0 / 3.0 * (x - 2.0)
        } else {
            2.0 - 0.75 * (x - 2.0)
        }
    };
    let right = |x: f64| {
        if x < 3.5 {
            25.0 / 12.0 * (x - 2.0)
        } else {
            2.0 + 0.75 * (x - 2.0)
        }
    };
    let trough = |x: f64| 4.0 - x + 0.25 * x * x;
    type Height = fn(f64) -> f64;
    let walls: [(&str, _, Height); 2] = [("roof", roof(), arch), ("dish", dish(), trough)];
    for (name, (base, volume), height) in walls {
        let turns = [
            ("1", under(height, &[[0.5, 2.0], [2.0, 4.0]], left)),
            ("-1", under(height, &[[2.0, 3.5], [3.5, 4.0]], right)),
        ];
        for (turn, shared) in turns {
            let mut steps = base.clone();
            steps.push(json!({"id":"tool","op":"block","size":["4","4","20"],
                "pose":pose(["3","0","0",turn], ["2","2","-10"])}));
            for (kind, expected) in [
                ("subtract", volume - shared),
                ("intersect", shared),
                ("union", volume + 320.0 - shared),
            ] {
                let mut steps = steps.clone();
                steps.push(boolean("result", kind, "target", "tool"));
                holds(&format!("{name} {turn} {kind}"), steps, "result", expected);
            }
        }
    }
}

#[test]
fn rounds_of_one_height_on_one_wall() {
    let (base, one) = bossed();
    let round_area = PI / 4.0;
    // A second boss from the joined part, and from the part before the first
    // boss, where the wall is still an extruded one.
    for (target, at) in [("one", ["34/10", "19/10"]), ("target", ["9/10", "9/10"])] {
        let mut steps = base.clone();
        steps.extend(round("second", target, "1/2", at, "-2"));
        steps.push(boolean("two", "union", "one", "second"));
        holds(target, steps, "two", one + 2.0 * round_area);
    }
    // A bore down the boss that ends where it does.
    let mut steps = base.clone();
    let bore = round("bore", "target", "1/4", ["21/10", "19/10"], "-2");
    steps.extend(bore);
    steps.push(boolean("bored", "subtract", "one", "bore"));
    holds("bored", steps, "bored", one - PI / 8.0);
    let mut steps = base;
    steps.push(
        json!({"id":"drilled","op":"hole","target":"one","diameter":"1/2","tip":"flat",
        "depth":{"blind":"5"},
        "at":[{"id":"c","point":["21/10","19/10","6"],"direction":["0","0","-1"]}]}),
    );
    // From z = 1 to the boss's end, 2 above the wall: the mean of x^2 over the
    // drill is 2.1^2 + 1/64.
    let mean = 2.0 * 2.1 - 0.5 * (2.1 * 2.1 + 1.0 / 64.0);
    holds("drilled", steps, "drilled", one - PI / 16.0 * (mean + 1.0));
}

#[test]
fn a_wall_that_loses_its_round_is_an_extruded_wall_again() {
    // The slab takes everything over z = 3/2 - 12/35 (x + 1), the whole boss
    // with it. The plane leaves the wall at `x = low` and the floor at 27/8.
    let (base, one) = bossed();
    let slab = |height: &str| {
        let mut steps = base.clone();
        steps.push(json!({"id":"slab","op":"block","size":["6","6","4"],
            "pose":pose(["6","0","1","0"], ["-1","-1",height])}));
        steps.push(boolean("result", "subtract", "one", "slab"));
        steps
    };
    let slope: f64 = 12.0 / 35.0;
    let rate = 2.0 + slope;
    let low = rate - (rate * rate - 2.0 * (1.5 - slope)).sqrt();
    let high = 27.0 / 8.0;
    let below = low * low - low.powi(3) / 6.0;
    let beside = 0.5 * slope * (high - low) * (high - low);
    let steps = slab("3/2");
    holds("slab", steps.clone(), "result", 4.0 * (below + beside));
    let built = run(steps, "result").unwrap();
    let model = &built.model;
    assert!(!catallax_boolean::has_cut_patch(model, built.result));
    // A higher slab leaves the wall and shortens the boss alone.
    let mean = 2.0 * 2.1 - 0.5 * (2.1 * 2.1 + 1.0 / 16.0);
    let left = PI / 4.0 * (4.0 - slope * 3.1 - mean);
    holds("shorter", slab("4"), "result", one - PI / 2.0 + left);
}

#[test]
fn a_round_that_breaks_out_of_the_floor() {
    // One deep from the wall about x = 9/10. The floor stops it where the wall
    // is lower than 1, for x under 2 - sqrt 2.
    let edge = ((0.9 - (2.0 - 2.0_f64.sqrt())) / 0.5).acos();
    let steps = 2000;
    let width = edge / f64::from(steps);
    let missing: f64 = (0..steps)
        .map(|i| {
            let turn = width * (f64::from(i) + 0.5);
            let x = 0.9 - 0.5 * turn.cos();
            (1.0 - arch(x)) * 0.5 * turn.sin().powi(2) * width
        })
        .sum();
    let removed = PI / 4.0 - missing;
    let (mut plain, volume) = roof();
    plain.extend(round("pit", "target", "1/2", ["9/10", "19/10"], "1"));
    plain.push(boolean("result", "subtract", "target", "pit"));
    near("pit", plain, "result", volume - removed, 1e-6);
    let (mut after, one) = bossed();
    after.extend(round("pit", "target", "1/2", ["9/10", "19/10"], "1"));
    after.push(boolean("result", "subtract", "one", "pit"));
    near("pit beside a boss", after, "result", one - removed, 1e-6);
}

#[test]
fn a_part_with_a_round_mirrored_about_its_own_faces() {
    let (base, one) = bossed();
    let mirrored = |point: [&str; 3], normal: [&str; 3]| {
        let mut steps = base.clone();
        steps.push(
            json!({"id":"both","op":"mirror","body":"one","keep_original":true,
            "plane":{"point":point,"normal":normal}}),
        );
        steps
    };
    for (name, point, normal) in [
        ("front", ["0", "0", "0"], ["0", "1", "0"]),
        ("back", ["0", "4", "0"], ["0", "1", "0"]),
        ("left", ["0", "0", "0"], ["1", "0", "0"]),
        ("right", ["4", "0", "0"], ["1", "0", "0"]),
    ] {
        holds(name, mirrored(point, normal), "both", 2.0 * one);
    }
    // About the boss's own axis the wall meets its image in the line under the
    // axis, and the higher of the two stays on either side.
    let half: f64 = 2.1 * 2.1 - 2.1_f64.powi(3) / 6.0;
    let steps = mirrored(["21/10", "0", "0"], ["1", "0", "0"]);
    holds("axis", steps, "both", 8.0 * half + PI / 2.0);
    let mut steps = base;
    steps.push(json!({"id":"both","op":"pattern","body":"one",
        "layout":{"linear":{"vector":["0","4","0"],"count":2}}}));
    holds("row", steps, "both", 2.0 * one);
}

/// Three copies a third of a turn apart have coordinates in the root of 3. The
/// equations of the ring where wall and round meet are those before the turn.
#[test]
fn three_copies_round_an_axis_are_measured_and_drawn() {
    let (mut steps, one) = bossed();
    steps.push(
        json!({"id":"three","op":"pattern","body":"one","layout":{"circular":{
        "axis":{"point":["20","0","0"],"direction":["0","0","1"]},"count":3,"angle":"120"}}}),
    );
    let built = run(steps.clone(), "three").unwrap();
    holds("three", steps, "three", 3.0 * one);
    let (drawn, work) = with_operation_budget(100_000_000, || {
        catallax_mesh::mesh_body(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    drawn.unwrap();
    assert!(work.used < 20_000_000, "{}", work.used);
}

#[test]
fn a_round_leaning_either_way_across_the_wall() {
    let boss = PI / 4.0 * 2.0 * 0.8;
    for across in ["3", "-3"] {
        let (mut steps, volume) = roof();
        steps.extend(from_wall(circle(), [across, "0", "-4"], "-2"));
        steps.push(combined("union"));
        holds(across, steps, "result", volume + boss);
    }
}

/// The volume of a body with a round on its spline wall is proven for a small
/// part of what all its mass properties cost, and is kept where the inertia
/// runs out of work.
#[test]
fn a_proven_volume_outlives_an_inertia_that_runs_out() {
    let boss = PI / 4.0 * 2.0;
    let (base, volume) = roof();
    let mut joined = base.clone();
    joined.extend(from_wall(circle(), ["0", "0", "-1"], "-2"));
    joined.push(combined("union"));
    let accuracy = catallax_measure::Accuracy::default();
    for (steps, result, expected, whole) in [
        (joined, "result", volume + boss, false),
        (base, "target", volume, true),
    ] {
        let built = run(steps, result).unwrap();
        let (found, work) = with_operation_budget(20_000_000, || {
            catallax_measure::properties_in_turn(
                &built.model,
                built.result,
                &accuracy,
                3_000_000,
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted && work.used <= 12_000_000, "{work:?}");
        let found = found.unwrap();
        let volume = found.volume.unwrap().value;
        for bound in [volume.lo, volume.hi] {
            assert!((bound.to_f64_nearest() - expected).abs() < 1e-9);
        }
        match found.inertia {
            Ok(_) => assert!(whole),
            Err(refusal) => {
                assert!(!whole, "{refusal:?}");
                assert_eq!(refusal.code, catallax_numbers::ATTEMPT_CAP);
            }
        }
    }
}
