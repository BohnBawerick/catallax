//! Exact shells and shrinks refuse a wall that leaves nothing inside, with
//! one shared sentence and the largest wall where it is known exactly.
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::{TOO_THICK, weigh_opened};
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn recipe(steps: Value) -> Recipe {
    let id = steps.as_array().unwrap().last().unwrap()["id"].clone();
    let value =
        json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": steps, "result": id});
    Recipe::parse(&value.to_string()).unwrap()
}
fn pose() -> Value {
    json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]})
}
fn block(id: &str, low: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id":id,"op":"block","size":size,"pose":{"rotation":["1","0","0","0"],"translation":low}})
}
fn shell(body: &str, thickness: &str) -> Value {
    json!({"id":"op","op":"shell","body":body,"thickness":thickness})
}
fn offset(body: &str, distance: &str) -> Value {
    json!({"id":"op","op":"offset","body":body,"distance":distance})
}
fn exact_refusal(recipe: &Recipe) -> Refusal {
    match evaluate(recipe, &mut Decider::default()) {
        Err(BuildError::Geometry { refusal, .. }) => refusal,
        other => panic!("expected refusal, got {other:?}"),
    }
}
fn outcome_refusal(recipe: &Recipe) -> Refusal {
    match evaluate_outcome_with_opened(
        recipe,
        None,
        &ImportFiles::new(),
        &OpenedFiles::new(),
        &mut Decider::default(),
    ) {
        Err(BuildError::Geometry { refusal, .. }) => refusal,
        other => panic!("expected refusal, got {other:?}"),
    }
}
fn outcome_volume(recipe: &Recipe) -> (f64, bool) {
    match evaluate_outcome_with_opened(
        recipe,
        None,
        &ImportFiles::new(),
        &OpenedFiles::new(),
        &mut Decider::default(),
    ) {
        Ok(EvaluationOutcome::Model(done)) if done.checkpoint().is_some() => {
            let built = done.checkpoint().expect("matched as exact").built();
            let mass = catallax_measure::mass_properties(
                &built.model,
                built.result,
                &Default::default(),
                &mut Decider::default(),
            )
            .unwrap()
            .value
            .volume;
            (
                0.5 * (mass.lo.to_f64_nearest() + mass.hi.to_f64_nearest()),
                false,
            )
        }
        Ok(EvaluationOutcome::Model(done)) if done.opened().is_some() => (
            weigh_opened(
                done.opened().expect("matched as filed"),
                0,
                1e-9,
                &mut Decider::default(),
            )
            .unwrap()
            .0
            .volume
            .value,
            true,
        ),
        Ok(EvaluationOutcome::Model(model)) => {
            let mass = catallax_measure::mass_properties(
                model.model().expect("no file holds it"),
                model.body().expect("no file holds it"),
                &Default::default(),
                &mut Decider::default(),
            )
            .unwrap()
            .value
            .volume;
            (
                0.5 * (mass.lo.to_f64_nearest() + mass.hi.to_f64_nearest()),
                true,
            )
        }
        Err(error) => panic!("expected a built body, got {error:?}"),
    }
}

fn cone() -> Value {
    json!({"id":"base","op":"cone","base_radius":"2","top_radius":"14","height":"40","pose":pose()})
}
fn drafted() -> Value {
    let base = json!({"id":"base","op":"block","size":["40","28","20"],"pose":pose()});
    let draft = json!({
        "id":"drafted","op":"draft","body":"base",
        "faces":[
            {"face":{"step":"base","role":{"side":{"segment":"x_max"}}}},
            {"face":{"step":"base","role":{"side":{"segment":"x_min"}}}},
            {"face":{"step":"base","role":{"side":{"segment":"y_max"}}}},
            {"face":{"step":"base","role":{"side":{"segment":"y_min"}}}}
        ],
        "pull":["0","0","1"],
        "neutral":{"point":["0","0","0"],"normal":["0","0","1"]},
        "angle":"2"
    });
    json!([base, draft])
}
fn pocket_rounds(thickness: &str) -> Value {
    json!([
        {"id":"base","op":"block","size":["40","30","20"],"pose":pose()},
        {"id":"tool","op":"block","size":["20","14","10"],"pose":{"rotation":["1","0","0","0"],"translation":["10","8","12"]}},
        {"id":"pocket","op":"boolean","kind":"subtract","target":"base","tool":"tool"},
        {"id":"round","op":"fillet","body":"pocket","radius":"2","edges":[
            {"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_min"}}}]},
            {"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_max"}}}]},
            {"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},
            {"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},
            {"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},
            {"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},
            {"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},
            {"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]}
        ]},
        {"id":"op","op":"shell","body":"round","thickness":thickness}
    ])
}

#[test]
fn too_thick_exact_walls_refuse_with_one_sentence_and_the_known_largest() {
    let block = json!([block("base", ["0", "0", "0"], ["40", "30", "20"])]);
    let cylinder = json!([{"id":"base","op":"cylinder","radius":"12","height":"40","pose":pose()}]);
    let sphere = json!([{"id":"base","op":"sphere","radius":"18","pose":pose()}]);
    let cone_base = json!([cone()]);
    let drafted_base = drafted();
    let cases: Vec<(&str, Recipe, &str)> = vec![
        (
            "block shell",
            recipe(json!([block[0].clone(), shell("base", "10.5")])),
            "10",
        ),
        (
            "cylinder shrink",
            recipe(json!([cylinder[0].clone(), offset("base", "-12.0000001")])),
            "12",
        ),
        (
            "sphere shell",
            recipe(json!([sphere[0].clone(), shell("base", "18.9")])),
            "18",
        ),
        (
            "cone shell",
            recipe(json!([cone_base[0].clone(), shell("base", "13.3")])),
            "10.4",
        ),
        (
            "cone shrink",
            recipe(json!([cone_base[0].clone(), offset("base", "-10.795476")])),
            "10.4",
        ),
        (
            "drafted walls shell",
            recipe(json!([
                drafted_base[0].clone(),
                drafted_base[1].clone(),
                shell("drafted", "10.5")
            ])),
            "10",
        ),
    ];
    for (name, recipe, largest) in cases {
        let expected =
            format!("too thick: nothing is left inside; the largest that works is {largest} mm");
        let exact = exact_refusal(&recipe);
        assert_eq!(exact.code, TOO_THICK, "{name}: {exact:?}");
        assert_eq!(exact.detail, expected, "{name}");
        let outcome = outcome_refusal(&recipe);
        assert_eq!(outcome.code, TOO_THICK, "{name}: {outcome:?}");
        assert_eq!(outcome.detail, expected, "{name}");
    }
}

#[test]
fn pocket_rounds_goes_on_within_a_tolerance_and_takes_its_answer() {
    let recipe = recipe(pocket_rounds("7.03833"));
    // The exact planar route cannot answer the rounded pocket; the normal
    // route goes on within a tolerance and keeps its answer.
    assert!(matches!(
        evaluate(&recipe, &mut Decider::default()),
        Err(BuildError::Geometry { .. })
    ));
    let (volume, approximate) = outcome_volume(&recipe);
    assert!(
        approximate,
        "the pocket shell must go on within a tolerance"
    );
    let base = 21_840.483_797_508_026;
    assert!(
        (volume - base).abs() < 1e-5,
        "wall 7.03833 weight {volume} against base {base}"
    );
}

#[test]
fn walls_just_below_the_largest_keep_their_weight() {
    let block_base = block("base", ["0", "0", "0"], ["40", "30", "20"]);
    let cylinder_base =
        json!({"id":"base","op":"cylinder","radius":"12","height":"40","pose":pose()});
    let sphere_base = json!({"id":"base","op":"sphere","radius":"18","pose":pose()});
    let drafted_base = drafted();
    let cases: Vec<(&str, Recipe, f64)> = vec![
        (
            "block shell",
            recipe(json!([block_base.clone(), shell("base", "9.99")])),
            23995.987992,
        ),
        (
            "block shrink",
            recipe(json!([block_base, offset("base", "-9.99")])),
            4.012008,
        ),
        (
            "cylinder shrink",
            recipe(json!([cylinder_base.clone(), offset("base", "-11.99")])),
            0.005032831431050831,
        ),
        (
            "cylinder shell",
            recipe(json!([cylinder_base, shell("base", "11.99")])),
            18095.568651845777,
        ),
        (
            "sphere shell",
            recipe(json!([sphere_base.clone(), shell("base", "17.99")])),
            24429.02447012544,
        ),
        (
            "sphere shrink",
            recipe(json!([sphere_base, offset("base", "-17.99")])),
            4.188790204786391e-6,
        ),
        (
            "cone shell",
            recipe(json!([cone(), shell("base", "10.3")])),
            9550.428291116774,
        ),
        (
            "cone shrink",
            recipe(json!([cone(), offset("base", "-10.3")])),
            0.013375796197898861,
        ),
        (
            "drafted shell",
            recipe(json!([
                drafted_base[0].clone(),
                drafted_base[1].clone(),
                shell("drafted", "9.99")
            ])),
            21460.339838951855,
        ),
        (
            "drafted shrink",
            recipe(json!([
                drafted_base[0].clone(),
                drafted_base[1].clone(),
                offset("drafted", "-9.99")
            ])),
            2.8228057194963414,
        ),
        (
            "pocket rounds shell",
            recipe(pocket_rounds("7.0")),
            21840.477158513262,
        ),
    ];
    for (name, recipe, expected) in cases {
        if name != "pocket rounds shell" {
            assert!(
                evaluate(&recipe, &mut Decider::default()).is_ok(),
                "{name}: exact build failed"
            );
        }
        let (volume, _) = outcome_volume(&recipe);
        let tolerance = expected.abs() * 1e-6 + 1e-9;
        assert!(
            (volume - expected).abs() <= tolerance,
            "{name}: weight {volume} against {expected}"
        );
    }
}

#[test]
fn neighbours_that_leave_nothing_refuse_with_the_same_answer() {
    // An open hollow whose kept faces cover the whole body.
    let open_block = json!([
        block("base", ["0","0","0"], ["40","30","20"]),
        {"id":"op","op":"shell","body":"base","open":[{"face":{"step":"base","role":"end"}}],"thickness":"25"}
    ]);
    let refusal = exact_refusal(&recipe(open_block));
    assert_eq!(refusal.code, TOO_THICK);
    assert_eq!(
        refusal.detail,
        "too thick: nothing is left inside; the largest that works is 15 mm"
    );

    // A planar shrink that leaves nothing gives the same refusal.
    let vanished = recipe(json!([
        block("base", ["0", "0", "0"], ["40", "30", "20"]),
        offset("base", "-10.5")
    ]));
    let refusal = exact_refusal(&vanished);
    assert_eq!(refusal.code, TOO_THICK);
    assert_eq!(
        refusal.detail,
        "too thick: nothing is left inside; the largest that works is 10 mm"
    );

    // Radial shells and shrinks share the radius as the largest wall.
    let torus = json!({"id":"base","op":"torus","major":"5","minor":"1","pose":pose()});
    for op in [shell("base", "1.5"), offset("base", "-1.5")] {
        let refusal = exact_refusal(&recipe(json!([torus.clone(), op])));
        assert_eq!(refusal.code, TOO_THICK);
        assert_eq!(
            refusal.detail,
            "too thick: nothing is left inside; the largest that works is 1 mm"
        );
    }

    // A through-bored shell whose outer cavity is consumed refuses too.
    let bored = json!([
        block("base", ["0","0","0"], ["20","20","10"]),
        {"id":"bore","op":"cylinder","radius":"3","height":"12",
         "pose":{"rotation":["1","0","0","0"],"translation":["10","10","-1"]}},
        {"id":"part","op":"boolean","kind":"subtract","target":"base","tool":"bore"},
        shell("part", "20")
    ]);
    let refusal = exact_refusal(&recipe(bored));
    assert_eq!(refusal.code, TOO_THICK);
    assert!(
        refusal.detail.contains("the largest that works is 5 mm"),
        "{refusal:?}"
    );

    // Nonconvex planar shells and erosions that leave nothing refuse.
    let mut nonconvex: Value =
        serde_json::from_str(include_str!("fixtures/nonconvex-shell.json")).unwrap();
    nonconvex["steps"][2]["thickness"] = json!("2");
    let refusal = exact_refusal(&Recipe::parse(&nonconvex.to_string()).unwrap());
    assert_eq!(refusal.code, TOO_THICK);
    assert_eq!(refusal.detail, "too thick: nothing is left inside");

    let mut erosion: Value =
        serde_json::from_str(include_str!("fixtures/trimmed-planar-offset.json")).unwrap();
    erosion["steps"][2]["distance"] = json!("-3");
    let refusal = exact_refusal(&Recipe::parse(&erosion.to_string()).unwrap());
    assert_eq!(refusal.code, TOO_THICK);
    assert_eq!(refusal.detail, "too thick: nothing is left inside");
}
