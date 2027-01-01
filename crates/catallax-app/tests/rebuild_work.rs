//! Certified display is requested separately from exact suffix rebuilding.
use catallax_app::{
    EvaluatedApplicationOutcome, build_incremental, build_incremental_with_files_without_display,
    build_incremental_without_display,
};
use catallax_mesh::{MeshOptions, mesh_body};
use catallax_numbers::{Decider, with_operation_budget, with_operation_log};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn bracket_calls() -> Vec<Recipe> {
    let question: Value =
        serde_json::from_str(include_str!("fixtures/bracket-width-140.question.json")).unwrap();
    let recipe = &question["problem"];
    let steps = recipe["steps"].as_array().unwrap();
    steps
        .iter()
        .enumerate()
        .filter_map(|(i, step)| {
            let selected = match step["op"].as_str().unwrap() {
                "extrude" => vec![steps[i - 1].clone(), step.clone()],
                "boolean" => steps[..=i].to_vec(),
                _ => return None,
            };
            let mut call = recipe.clone();
            call["result"] = step["id"].clone();
            call["steps"] = selected.into();
            Some(Recipe::parse(&call.to_string()).unwrap())
        })
        .collect()
}

#[test]
fn bracket_suffix_builds_do_not_spend_unrequested_display_work() {
    let mut done = Vec::<(Recipe, catallax_features::EvaluationCheckpoint)>::new();
    let mut final_body = None;
    let ((), work) = with_operation_budget(100_000_000, || {
        for recipe in bracket_calls() {
            let prefix = done
                .iter()
                .filter(|(prior, _)| recipe.steps.starts_with(&prior.steps))
                .max_by_key(|(prior, _)| prior.steps.len())
                .map(|(_, checkpoint)| checkpoint.clone());
            let body = build_incremental_without_display(&recipe, prefix, &mut Decider::default())
                .unwrap();
            done.push((recipe, body.checkpoint.clone()));
            final_body = Some(body);
        }
    });
    eprintln!("17 build calls without display: {work:?}");
    assert!(!work.exhausted);
    assert!(
        work.used <= 796_422,
        "unrequested certified display work: {work:?}"
    );
    let body = final_body.unwrap();
    let (display, work) = with_operation_budget(100_000_000, || {
        body.display(&MeshOptions::default(), &mut Decider::default())
            .unwrap()
    });
    eprintln!("requested final display: {work:?}");
    assert!(!work.exhausted);
    assert!(
        work.used <= 2_775_075,
        "requested certified display work: {work:?}"
    );
    assert_display_identity(&body, &display, &MeshOptions::default());
    assert_eq!(
        body.names,
        build_incremental(
            &done.last().unwrap().0,
            None,
            &MeshOptions::default(),
            &mut Decider::default()
        )
        .unwrap()
        .names
    );
}

#[test]
fn changing_an_extrusion_reuses_the_checkpoint_after_its_sketch() {
    let mut recipe = bracket_calls()
        .into_iter()
        .find(|r| r.steps.len() == 5)
        .unwrap();
    let build = |recipe: &Recipe, prefix| {
        let outcome = build_incremental_with_files_without_display(
            recipe,
            prefix,
            &Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let EvaluatedApplicationOutcome::Model(body) = outcome;
        catallax_app::EvaluatedApplicationBody::of(&body).expect("an exact body")
    };
    let previous = build(&recipe, None);
    let catallax_recipe::Operation::Extrude { distance, .. } = &mut recipe.steps[3].op else {
        panic!("flange extrusion");
    };
    *distance = catallax_recipe::Number::new(74.into());

    let (resumed, log) = with_operation_log(|| build(&recipe, Some(previous.checkpoint)));
    assert_eq!(
        log.iter()
            .map(|entry| entry.id.as_str())
            .collect::<Vec<_>>(),
        ["op_499", "op_527"]
    );
    let full = build(&recipe, None);
    assert_eq!(resumed.names, full.names);
    let export = |body: &catallax_app::EvaluatedApplicationBody| {
        let built = body.checkpoint.built();
        let mut bytes = Vec::new();
        catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut Decider::default(),
            &mut bytes,
        )
        .unwrap();
        bytes
    };
    assert!(export(&resumed) == export(&full), "STEP bytes differ");
}

fn assert_display_identity(
    body: &catallax_app::EvaluatedApplicationBody,
    display: &catallax_numbers::Answer<catallax_mesh::Mesh>,
    options: &MeshOptions,
) {
    let built = body.checkpoint.built();
    let expected = mesh_body(&built.model, built.result, options, &mut Decider::default()).unwrap();
    assert_eq!(display.value, expected.value);
    assert_eq!(display.marks, expected.marks);
    let mut actual_obj = Vec::new();
    let mut expected_obj = Vec::new();
    display.value.write_obj(&mut actual_obj).unwrap();
    expected.value.write_obj(&mut expected_obj).unwrap();
    assert_eq!(actual_obj, expected_obj);
}

#[test]
fn deferred_display_and_names_match_eager_fixture_bodies() {
    for source in [
        include_str!("fixtures/bracket.json"),
        include_str!("fixtures/rounded-base-flange.json"),
        include_str!("../../catallax-features/tests/fixtures/algebraic-extrusions/rectangle.json"),
        include_str!(
            "../../catallax-features/tests/fixtures/circular-sphere-limits/sphere-entry-next.json"
        ),
        include_str!("../../catallax-features/tests/fixtures/curved-limits/sphere-entry-to.json"),
        include_str!("../../catallax-features/tests/fixtures/open-spherical-cap/base-open.json"),
        include_str!("../../../parts/P3-filleted-boss.json"),
    ] {
        let value: Value = serde_json::from_str(source).unwrap();
        let recipe = if value["format"] == "soliddraft-recipe/1" {
            catallax_app::soliddraft::convert(source).unwrap().recipe
        } else {
            Recipe::parse(source).unwrap()
        };
        let options = MeshOptions::default();
        let eager = build_incremental(&recipe, None, &options, &mut Decider::default()).unwrap();
        let deferred =
            build_incremental_without_display(&recipe, None, &mut Decider::default()).unwrap();
        assert_eq!(deferred.names, eager.names);
        let display = deferred.display(&options, &mut Decider::default()).unwrap();
        assert_eq!(display.value, eager.display.value);
        assert_eq!(display.marks, eager.display.marks);
        assert_display_identity(&deferred, &display, &options);
    }
}

fn cylinder(radius: i64) -> Recipe {
    catallax_app::soliddraft::convert(&json!({
        "format":"soliddraft-recipe/1", "name":"display-refusal", "result":"body", "steps":[
            {"id":"profile","op":"profile","plane":"XY","circle":{"center":[0,0],"radius":radius}},
            {"id":"body","op":"extrude","profile":"profile","distance":10}
        ]
    }).to_string()).unwrap().recipe
}

#[test]
fn deferred_display_preserves_refusal_codes_and_caller_allowances() {
    let recipe = cylinder(5);
    let options = MeshOptions {
        max_vertices: 8,
        ..Default::default()
    };
    let eager = build_incremental(&recipe, None, &options, &mut Decider::default()).unwrap_err();
    assert!(eager.code().starts_with("mesh."), "{eager:?}");
    let deferred =
        build_incremental_without_display(&recipe, None, &mut Decider::default()).unwrap();
    assert_eq!(
        deferred
            .display(&options, &mut Decider::default())
            .unwrap_err()
            .code(),
        eager.code()
    );
    let (answer, work) = with_operation_budget(0, || {
        deferred.display(&MeshOptions::default(), &mut Decider::default())
    });
    assert_eq!(answer.unwrap_err().code(), "numbers.operation-budget");
    assert!(work.exhausted);
    assert_eq!(work.used, 0);
    let (answer, work) = with_operation_budget(0, || {
        build_incremental_without_display(&recipe, None, &mut Decider::default())
    });
    assert_eq!(answer.unwrap_err().code(), "numbers.operation-budget");
    assert!(work.exhausted);
    assert_eq!(work.used, 0);
    let display = deferred
        .display(&MeshOptions::default(), &mut Decider::default())
        .unwrap();
    assert_display_identity(&deferred, &display, &MeshOptions::default());
}

#[test]
fn deferred_display_keeps_the_default_application_guard() {
    let recipe = cylinder(5_000_000);
    let options = MeshOptions::default();
    let eager = build_incremental(&recipe, None, &options, &mut Decider::default()).unwrap_err();
    assert_eq!(eager.code(), "application.work-limit");
    let deferred =
        build_incremental_without_display(&recipe, None, &mut Decider::default()).unwrap();
    assert_eq!(
        deferred
            .display(&options, &mut Decider::default())
            .unwrap_err()
            .code(),
        eager.code()
    );
}

#[test]
fn large_display_above_target_completes_and_reports_stage_work() {
    use catallax_app::{
        DEFAULT_BUILD_WORK, TARGET_BUILD_WORK,
        lifecycle::{WorkAllocation, WorkReport},
    };
    use catallax_numbers::OperationWork;

    let recipe = cylinder(1_000_000);
    let options = MeshOptions::default();
    let eager = build_incremental(&recipe, None, &options, &mut Decider::default()).unwrap();
    let deferred =
        build_incremental_without_display(&recipe, None, &mut Decider::default()).unwrap();
    let (display, work) = with_operation_budget(DEFAULT_BUILD_WORK, || {
        deferred.display(&options, &mut Decider::default())
    });
    let display = display.unwrap();
    assert_eq!(display.value, eager.display.value);
    assert!(!work.exhausted);
    assert!(work.used > TARGET_BUILD_WORK);
    assert!(work.used < DEFAULT_BUILD_WORK);
    let report = WorkReport {
        allocation: WorkAllocation::application(0).unwrap(),
        preview: OperationWork {
            used: 0,
            exhausted: false,
            refunded: 0,
            uncharged: 0,
        },
        proof: Some(work),
    };
    assert!(report.over_target());
}

#[test]
fn approximate_loft_fillet_reaches_the_ordinary_application_result() {
    let polygon = |prefix: &str, points: [[&str; 2]; 4]| {
        points
            .into_iter()
            .enumerate()
            .map(|(i, point)| json!({"kind":"line","id":format!("{prefix}_{i}"),"to":point}))
            .collect::<Vec<_>>()
    };
    let section = |id: &str, z: &str, lines: Vec<Value>| {
        json!({"id":id,"op":"sketch","plane":{"rotation":["1","0","0","0"],
            "translation":["0","0",z]},"loops":[lines]})
    };
    let mut value = json!({"format":"catallax-recipe/5","name":"application spline fillet",
        "steps":[
            section("bottom","0",polygon("a",[["1","-1"],["1","1"],["-1","1"],["-1","-1"]])),
            section("middle","1",polygon("m",[["5/4","-1/2"],["1/2","3/2"],["-3/2","1/2"],["-1/2","-1"]])),
            section("top","2",polygon("b",[["1","0"],["0","2"],["-2","0"],["0","-1"]])),
            {"id":"loft","op":"loft","shape":"smooth","sections":[
                {"profile":"bottom","start":["a_0"]},{"profile":"middle","start":["m_0"]},
                {"profile":"top","start":["b_0"]}]}
        ],"result":"loft"});
    let prefix = Recipe::parse(&value.to_string()).unwrap();
    value["steps"].as_array_mut().unwrap().push(json!({
        "id":"round","op":"fillet","body":"loft","radius":"1/10",
        "edges":[{"between":[
            {"step":"loft","role":{"side":{"segment":"a_0"}}},
            {"step":"loft","role":{"side":{"segment":"a_1"}}}
        ]}]
    }));
    value["result"] = json!("round");
    let recipe = Recipe::parse(&value.to_string()).unwrap();
    let (answer, work) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let prefix = build_incremental_without_display(&prefix, None, &mut dec).unwrap();
        build_incremental_with_files_without_display(
            &recipe,
            Some(prefix.checkpoint),
            &Default::default(),
            &mut dec,
        )
    });
    println!("ordinary numerical fillet request {work:?}");
    assert!(!work.exhausted, "{work:?}");
    let EvaluatedApplicationOutcome::Model(result) = answer.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    let model = result.model().unwrap();
    assert_eq!(
        model.body(result.body().unwrap()).kind,
        catallax_topology::BodyKind::Solid
    );
    let faces = model.faces_of_body(result.body().unwrap());
    let band = faces
        .iter()
        .find(|face| {
            model.face_origins(**face).iter().any(|origin| {
                origin.step.as_str() == "round"
                    && matches!(origin.role, catallax_recipe::Role::Blend { .. })
            })
        })
        .unwrap();
    assert!(
        faces
            .iter()
            .all(|face| !model.face_origins(*face).is_empty())
    );
    // The loft's sharp edges, each with the part of its curve that it is.
    let loft = catallax_features::evaluate(&prefix, &mut Decider::default()).unwrap();
    let (sharp, _) = catallax_features::numerical_embedding::definition_from_exact_model(
        &loft.model,
        loft.result,
        "sharp loft".to_owned(),
        &catallax_numbers::Rational::from_ratio(1, 1_000_000).unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    let catallax_shapes::Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(atlas)) =
        model.geom().surface(model.face(*band).surface)
    else {
        panic!("the numerical blend retains its fitted carrier");
    };
    let (nearest_squared, control_work) = with_operation_budget(100_000_000, || {
        let dec = Decider::default();
        let carrier = atlas.source();
        let domain = carrier.domain();
        let u = (domain[0][0] + domain[0][1]).mul_pow2(-1);
        let v = (domain[1][0] + domain[1][1]).mul_pow2(-1);
        let p = carrier
            .jet_box([&u, &u], [&v, &v], 128, &dec)
            .unwrap()
            .value
            .map(|coordinate| coordinate.mid().to_f64_nearest());
        let mut nearest = f64::INFINITY;
        for edge in &sharp.edges {
            for i in 0..=32 {
                let t = &edge.parameters[0]
                    + &((&edge.parameters[1] - &edge.parameters[0])
                        * catallax_numbers::Rational::from_ratio(i, 32).unwrap());
                let q = match &edge.curve {
                    catallax_shapes::Curve::Line(line) => {
                        let q = line.origin.plus(&line.dir.scaled(&t.into()));
                        [&q.x, &q.y, &q.z]
                            .map(|coordinate| dec.enclose_at(coordinate, 128).unwrap())
                    }
                    catallax_shapes::Curve::BSpline(curve) => {
                        curve.evaluate_box([&t, &t], 128, &dec).unwrap()
                    }
                    _ => panic!("the source loft has line and spline boundaries"),
                };
                let distance = (0..3)
                    .map(|axis| (p[axis] - q[axis].mid().to_f64_nearest()).powi(2))
                    .sum::<f64>();
                nearest = nearest.min(distance);
            }
        }
        nearest
    });
    assert!(!control_work.exhausted, "{control_work:?}");
    assert!(
        nearest_squared.is_finite() && nearest_squared > 0.01_f64.powi(2),
        "the blend interior must move away from the original sharp boundaries: {nearest_squared}"
    );
}
