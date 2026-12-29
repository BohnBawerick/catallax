//! Saved instances are ordinary replayable operations with independent names.
use catallax_app::pattern::{FeatureInstance, expand_feature};
use catallax_features::evaluate;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Recipe, Role, StepId};
use catallax_shapes::{Isometry, RPoint3, RVector3};
use serde_json::json;
use std::collections::BTreeMap;
fn id(s: &str) -> StepId {
    StepId::new(s).unwrap()
}
fn source() -> Recipe {
    Recipe::parse(&json!({"format":catallax_recipe::FORMAT,"name":"saved-cuts","steps":[
        {"id":"base","op":"block","size":["12","4","3"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
        {"id":"profile","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["1","1","0"]},"loops":[[
            {"kind":"line","id":"a","to":["1","0"]},{"kind":"line","id":"b","to":["1","1"]},{"kind":"line","id":"c","to":["0","1"]},{"kind":"line","id":"d","to":["0","0"]}
        ]]},
        {"id":"cut","op":"extrude_through","target":"base","profile":"profile"}
    ],"result":"cut"}).to_string()).unwrap()
}
fn instance(k: i64, previous: &str) -> FeatureInstance {
    FeatureInstance {
        placement: Isometry::translation(RVector3::new(
            Rational::from_i64(3 * k),
            0.into(),
            0.into(),
        )),
        steps: BTreeMap::from([
            (id("profile"), id(&format!("profile{k}"))),
            (id("cut"), id(&format!("cut{k}"))),
        ]),
        inputs: BTreeMap::from([(id("base"), id(previous))]),
        origins: BTreeMap::new(),
    }
}
#[test]
fn sequential_cuts_round_trip_with_stable_ids_and_independent_origins() {
    let r = source();
    let graph = [id("profile"), id("cut")];
    let one = expand_feature(
        &r,
        &graph,
        &id("cut"),
        &[instance(1, "cut")],
        &mut Decider::default(),
    )
    .unwrap();
    let two = expand_feature(
        &r,
        &graph,
        &id("cut"),
        &[instance(1, "cut"), instance(2, "cut1")],
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(one.steps, two.steps[..one.steps.len()]);
    let saved = Recipe::parse(&two.to_text()).unwrap();
    let built = evaluate(&saved, &mut Decider::default()).unwrap();
    assert!(built.model.check(built.result).is_empty());
    let mass = catallax_measure::mass_properties(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert!(mass.volume.contains(&Rational::from_i64(135)));
    assert!(mass.volume.width() <= Rational::parse("1e-9").unwrap());
    let origins = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .flat_map(|f| built.model.face_origins(f))
        .collect::<Vec<_>>();
    for name in ["cut", "cut1", "cut2"] {
        assert!(origins.iter().any(|o| o.step == id(name)));
    }
    assert!(origins.iter().all(|o| !matches!(o.role, Role::Copy { .. })));
}
#[test]
fn reflected_feature_keeps_its_original_extrusion_direction() {
    let mut r = source();
    r.steps[2].op = catallax_recipe::Operation::Extrude {
        profile: id("profile"),
        distance: 3.into(),
        direction: None,
    };
    let mut copy = instance(1, "base");
    copy.placement = Isometry::reflection(
        &RPoint3::origin(),
        &RVector3::new(0.into(), 0.into(), 1.into()),
    )
    .unwrap();
    let expanded = expand_feature(
        &r,
        &[id("profile"), id("cut")],
        &id("cut"),
        &[copy],
        &mut Decider::default(),
    )
    .unwrap();
    let built = evaluate(&expanded, &mut Decider::default()).unwrap();
    let mass = catallax_measure::mass_properties(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_eq!(mass.volume.lo, Rational::from_i64(3));
    assert!(mass.centroid.unwrap()[2].contains(&Rational::parse("-3/2").unwrap()));
}
#[test]
fn expansion_rejects_missing_bindings_and_algebraic_parameter_rounding_atomically() {
    let r = source();
    let saved = r.to_text();
    let mut copy = instance(1, "cut");
    copy.inputs.clear();
    assert_eq!(
        expand_feature(
            &r,
            &[id("profile"), id("cut")],
            &id("cut"),
            &[copy],
            &mut Decider::default()
        )
        .unwrap_err()
        .code,
        "pattern.expansion"
    );
    let mut copy = instance(1, "cut");
    copy.placement = Isometry::around_axis(
        &RPoint3::origin(),
        &RVector3::new(0.into(), 0.into(), 1.into()),
        &Rational::from_i64(45),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(
        expand_feature(
            &r,
            &[id("profile"), id("cut")],
            &id("cut"),
            &[copy],
            &mut Decider::default()
        )
        .unwrap_err()
        .code,
        "pattern.expansion-exact-parameter"
    );
    assert_eq!(r.to_text(), saved);
}

#[test]
fn a_rational_composite_of_algebraic_rotations_saves_without_rounding() {
    let quarter = Isometry::around_axis(
        &RPoint3::origin(),
        &RVector3::new(0.into(), 0.into(), 1.into()),
        &Rational::from_i64(45),
        &mut Decider::default(),
    )
    .unwrap();
    let mut copy = instance(1, "base");
    copy.placement = quarter.then(&quarter);
    let expanded = expand_feature(
        &source(),
        &[id("profile"), id("cut")],
        &id("cut"),
        &[copy],
        &mut Decider::default(),
    )
    .unwrap();
    let built = evaluate(&expanded, &mut Decider::default()).unwrap();
    let mass = catallax_measure::mass_properties(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert!(mass.volume.contains(&Rational::from_i64(144)));
}

#[test]
fn reflected_first_hit_features_preserve_direction_and_limit_bindings() {
    for operation in ["extrude_to", "extrude_next", "extrude_from"] {
        let mut value: serde_json::Value = serde_json::from_str(&source().to_text()).unwrap();
        value["format"] = json!("catallax-recipe/4");
        value["steps"][2] = json!({"id":"cut","op":operation,"target":"base","profile":"profile"});
        let centroid = if operation == "extrude_from" {
            value["format"] = json!(catallax_recipe::FORMAT_V6);
            value["steps"][2]["start"] = json!({"face":{"step":"base"},"near":["3/2","3/2","3"]});
            value["steps"][2]["distance"] = json!("3");
            "-9/2"
        } else {
            if operation == "extrude_to" {
                value["steps"][2]["limit"] = json!({"face":{"step":"base","role":"end"}});
            }
            "-3/2"
        };
        let recipe = Recipe::parse(&value.to_string()).unwrap();
        let copy = FeatureInstance {
            placement: Isometry::reflection(
                &RPoint3::origin(),
                &RVector3::new(0.into(), 0.into(), 1.into()),
            )
            .unwrap(),
            steps: BTreeMap::from([
                (id("base"), id("base1")),
                (id("profile"), id("profile1")),
                (id("cut"), id("cut1")),
            ]),
            inputs: BTreeMap::new(),
            origins: BTreeMap::new(),
        };
        let expanded = expand_feature(
            &recipe,
            &[id("base"), id("profile"), id("cut")],
            &id("cut"),
            &[copy],
            &mut Decider::default(),
        )
        .unwrap();
        let saved = Recipe::parse(&expanded.to_text()).unwrap();
        let built = evaluate(&saved, &mut Decider::default()).unwrap();
        let mass = catallax_measure::mass_properties(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
        .value;
        assert!(mass.volume.contains(&Rational::from_i64(3)));
        assert!(mass.centroid.unwrap()[2].contains(&Rational::parse(centroid).unwrap()));
    }
}

type P = [f64; 3];

/// The mean of some centres, each with its volume; a hole's volume is negative.
fn whole(parts: &[(f64, P)]) -> (f64, P) {
    let volume = parts.iter().map(|(volume, _)| volume).sum::<f64>();
    let moment = |i: usize| parts.iter().map(|(v, centre)| v * centre[i]).sum::<f64>();
    (volume, [0, 1, 2].map(|i| moment(i) / volume))
}

/// A group of steps for each operation that has a side or a sense of turning,
/// with its volume and centre by formula. None is its own mirror image in the
/// planes below.
fn lopsided_groups() -> Vec<(&'static str, serde_json::Value, (f64, P))> {
    use std::f64::consts::PI;
    let frame = |at: [&str; 3]| json!({"rotation":["1","0","0","0"],"translation":at});
    let sketch = |corners: &[[&str; 2]]| {
        let lines: Vec<_> = corners
            .iter()
            .enumerate()
            .map(|(i, to)| json!({"kind":"line","id":format!("l{i}"),"to":to}))
            .collect();
        json!({"id":"profile","op":"sketch","plane":frame(["0","0","0"]),"loops":[lines]})
    };
    let block =
        json!({"id":"stock","op":"block","size":["10","8","6"],"pose":frame(["0","0","0"])});
    let side = |role: serde_json::Value| json!({"step":"stock","role":role});
    let (x_min, x_max) = (
        side(json!({"side":{"segment":"x_min"}})),
        side(json!({"side":{"segment":"x_max"}})),
    );
    let small = json!({"id":"stock","op":"block","size":["2","3","1"],"pose":frame(["4","1","0"])});
    let bend = 152.0 / (15.0 * PI);
    vec![
        (
            "extrude",
            json!([
                sketch(&[["4", "0"], ["1", "6"], ["1", "0"]]),
                {"id":"made","op":"extrude","profile":"profile","distance":"3"}
            ]),
            (27.0, [2.0, 2.0, 1.5]),
        ),
        (
            "extrude_tapered",
            json!([
                sketch(&[["7", "2"], ["7", "8"], ["1", "8"], ["1", "2"]]),
                {"id":"made","op":"extrude_tapered","profile":"profile","distance":"2","angle":"45"}
            ]),
            (104.0 / 3.0, [4.0, 5.0, 9.0 / 13.0]),
        ),
        (
            "revolve",
            json!([
                sketch(&[["4", "0"], ["4", "3"], ["2", "3"], ["2", "0"]]),
                {"id":"made","op":"revolve","profile":"profile","angle":"90",
                    "axis":{"point":["0","0","0"],"direction":["0","1","0"]}}
            ]),
            (9.0 * PI, [56.0 / (9.0 * PI), 1.5, -56.0 / (9.0 * PI)]),
        ),
        (
            "cone",
            json!([{"id":"made","op":"cone","base_radius":"3","top_radius":"1","height":"4",
                "pose":frame(["5","1","2"])}]),
            (52.0 * PI / 3.0, [5.0, 1.0, 2.0 + 18.0 / 13.0]),
        ),
        (
            "hole",
            json!([block, {"id":"made","op":"hole","target":"stock","diameter":"2",
                "at":[{"id":"one","point":["3","2","6"],"direction":["0","0","-1"]}],
                "depth":{"blind":"3"},"tip":"flat"}]),
            whole(&[(480.0, [5.0, 4.0, 3.0]), (-3.0 * PI, [3.0, 2.0, 4.5])]),
        ),
        (
            "chamfer",
            json!([block, {"id":"made","op":"chamfer","body":"stock","distance":"1",
                "other_distance":"3","edges":[{"between":[x_min, side(json!("end"))]}]}]),
            whole(&[
                (480.0, [5.0, 4.0, 3.0]),
                (-12.0, [1.0, 4.0, 6.0 - 1.0 / 3.0]),
            ]),
        ),
        (
            "draft",
            json!([block, {"id":"made","op":"draft","body":"stock","faces":[{"face":x_max}],
                "pull":["0","0","1"],"angle":"45",
                "neutral":{"point":["0","0","0"],"normal":["0","0","1"]}}]),
            whole(&[(480.0, [5.0, 4.0, 3.0]), (-144.0, [8.0, 4.0, 4.0])]),
        ),
        (
            "sweep",
            json!([
                sketch(&[["2", "-1"], ["2", "1"], ["0", "1"], ["0", "-1"]]),
                {"id":"rail","op":"path","start":["0","0","0"],"segments":[
                    {"kind":"line","id":"rise","to":["0","0","4"]},
                    {"kind":"arc","id":"bend","centre":["0","5","4"],"to":["0","5","9"],
                        "axis":["-1","0","0"]}]},
                {"id":"made","op":"sweep","profile":"profile","path":"rail",
                    "orientation":"rotation_minimising"}
            ]),
            whole(&[
                (16.0, [1.0, 0.0, 2.0]),
                (10.0 * PI, [1.0, 5.0 - bend, 4.0 + bend]),
            ]),
        ),
        (
            "circular pattern",
            json!([small, {"id":"made","op":"pattern","body":"stock","layout":{"circular":{
                "axis":{"point":["0","0","0"],"direction":["0","0","1"]},
                "angle":"90","count":2}}}]),
            (12.0, [1.25, 3.75, 0.5]),
        ),
        (
            "linear pattern",
            json!([small, {"id":"made","op":"pattern","body":"stock","layout":{"linear":{
                "vector":["1","5","2"],"count":2}}}]),
            (12.0, [5.5, 5.0, 1.5]),
        ),
        (
            "mirror",
            json!([small, {"id":"made","op":"mirror","body":"stock","keep_original":true,
                "plane":{"point":["0","0","0"],"normal":["1","1","0"]}}]),
            (12.0, [1.25, -1.25, 0.5]),
        ),
    ]
}

/// A copy of a group is the group's own shape in its new place: turned over by
/// one plane, straight or slanted, and turned round by two.
#[test]
fn every_operation_of_a_group_is_copied_as_its_true_image() {
    type Plane = ([i64; 3], [i64; 3]);
    let flat: Plane = ([0, 0, -2], [0, 0, 1]);
    let slanted: Plane = ([-5, 2, 1], [1, 2, 2]);
    let whole_number = |[x, y, z]: [i64; 3]| [x, y, z].map(Rational::from_i64);
    let mut wrong = Vec::new();
    for (name, steps, (volume, centre)) in lopsided_groups() {
        let steps = steps.as_array().unwrap();
        let recipe = json!({"format":catallax_recipe::FORMAT_V6,"name":name,"steps":steps,
            "result":"made"});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let graph: Vec<StepId> = recipe.steps.iter().map(|step| step.id.clone()).collect();
        for planes in [&[][..], &[flat], &[slanted], &[flat, slanted]] {
            let mut map: Option<Isometry> = None;
            let mut expected = centre;
            for &(point, normal) in planes {
                let ([x, y, z], [i, j, k]) = (whole_number(point), whole_number(normal));
                let next =
                    Isometry::reflection(&RPoint3::new(x, y, z), &RVector3::new(i, j, k)).unwrap();
                map = Some(match map {
                    Some(map) => map.then(&next),
                    None => next,
                });
                let (point, normal) = (point.map(|c| c as f64), normal.map(|c| c as f64));
                let along = |a: P, b: P| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                let from = [0, 1, 2].map(|i| expected[i] - point[i]);
                let twice = 2.0 * along(from, normal) / along(normal, normal);
                expected = [0, 1, 2].map(|i| expected[i] - twice * normal[i]);
            }
            let dec = &mut Decider::default();
            let recipe = match map {
                None => recipe.clone(),
                Some(placement) => {
                    let copy = FeatureInstance {
                        placement,
                        steps: graph
                            .iter()
                            .map(|step| (step.clone(), id(&format!("{step}_copy"))))
                            .collect(),
                        inputs: BTreeMap::new(),
                        origins: BTreeMap::new(),
                    };
                    match expand_feature(&recipe, &graph, &id("made"), &[copy], dec) {
                        Ok(expanded) => Recipe::parse(&expanded.to_text()).unwrap(),
                        Err(refusal) => {
                            wrong.push(format!("{name} by {planes:?}: {refusal:?}"));
                            continue;
                        }
                    }
                }
            };
            let built = match evaluate(&recipe, dec) {
                Ok(built) => built,
                Err(error) => {
                    wrong.push(format!("{name} by {planes:?}: {error}"));
                    continue;
                }
            };
            let options = Default::default();
            let mass = catallax_measure::mass_properties(&built.model, built.result, &options, dec)
                .unwrap()
                .value;
            let found = mass.centroid.unwrap().map(|c| c.lo.to_f64_nearest());
            let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
            if !near(mass.volume.lo.to_f64_nearest(), volume)
                || !(0..3).all(|i| near(found[i], expected[i]))
            {
                wrong.push(format!(
                    "{name} by {planes:?}: {:?} at {found:?}, not {volume} at {expected:?}",
                    mass.volume
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
