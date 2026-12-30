//! Real stream requests keep numerical STEP separate from exact answers.

mod support;

#[path = "../../catallax-topology/tests/common/tube.rs"]
mod tube_fixture;

use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_numbers::{Decider, with_operation_budget};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, io::Write, process::Stdio};

use support::bin_command;

fn recipe() -> Value {
    let mut recipe: Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/loft-spline-prism.json"
    ))
    .unwrap();
    let steps = recipe["steps"].as_array_mut().unwrap();
    steps.push(json!({"id":"box","op":"block","size":["2","4","1"],
        "pose":{"rotation":["1","0","0","0"],"translation":["1","1","1"]}}));
    steps.push(json!({"id":"cut","op":"boolean","kind":"subtract","target":"loft","tool":"box"}));
    recipe["result"] = json!("cut");
    recipe
}

fn assert_step_has_vertex(file: &[u8], expected: [f64; 3]) {
    let text = std::str::from_utf8(file).unwrap();
    let vertex_points: std::collections::HashSet<_> = text
        .lines()
        .filter_map(|line| {
            let (_, fields) = line.split_once("=VERTEX_POINT(")?;
            let (_, point) = fields.rsplit_once(',')?;
            point.strip_suffix(");")
        })
        .collect();
    let found = text.lines().any(|line| {
        let Some((id, fields)) = line.split_once("=CARTESIAN_POINT('',(") else {
            return false;
        };
        if !vertex_points.contains(id) {
            return false;
        }
        let mut coordinates = fields.strip_suffix("));").unwrap().split(',');
        expected.into_iter().all(|expected| {
            (coordinates.next().unwrap().parse::<f64>().unwrap() - expected).abs() < 1e-6
        }) && coordinates.next().is_none()
    });
    assert!(found, "STEP has no vertex at {expected:?}");
}

#[test]
fn bend_recipe_builds_through_catallax_verify() {
    let dir = std::env::temp_dir().join(format!("catallax-verify-bend-{}", std::process::id()));
    let problem = json!({
        "format": "catallax-recipe/5", "name": "Bent plate", "result": "bent",
        "steps": [
            {"id":"plate", "op":"block", "size":["30","2","20"],
                "pose":{"rotation":["1","0","0","0"], "translation":["-15","19","0"]}},
            {"id":"bent", "op":"bend", "body":"plate", "radius":"400",
                "axis":{"point":["0","0","0"], "direction":["0","0","1"]},
                "toward":["0","1","0"]}
        ]
    });
    let mut twist = problem.clone();
    twist["steps"][1] = json!({"id":"bent", "op":"twist", "body":"plate",
        "axis":{"point":["0","0","0"], "direction":["0","0","1"]},
        "angle":"5", "length":"20"});
    let mut outside = problem.clone();
    outside["steps"][1]["toward"] = json!(["0", "-1", "0"]);
    let wrapper = |tolerance: &str| {
        json!({"format":"catallax-numerical-step/1",
        "recipe":problem,"tolerance_mm":tolerance})
    };
    let expected = [&problem, &twist].map(|input| {
        let recipe = catallax_recipe::Recipe::parse(&input.to_string()).unwrap();
        std::thread::Builder::new()
            .stack_size(8 * 1024 * 1024)
            .spawn(move || {
                let (result, work) = with_operation_budget(100_000_000, || {
                    evaluate_incremental_outcome(
                        &recipe,
                        None,
                        &ImportFiles::new(),
                        &mut Decider::default(),
                    )
                });
                assert!(!work.exhausted);
                let EvaluationOutcome::Numerical(body) = result.unwrap() else {
                    panic!("deformation must produce an admitted body");
                };
                body.deform_bounds().unwrap().clone()
            })
            .unwrap()
            .join()
            .unwrap()
    });
    let mut lattice = problem.clone();
    lattice["steps"][1]["body"] = json!("infill");
    lattice["steps"].as_array_mut().unwrap().insert(
        1,
        json!({
            "id":"infill","op":"lattice","region":"plate","cell":"cubic","size":"2",
            "frame":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
            "radius":{"constant":"0.3"}
        }),
    );
    let requests = [
        ("bend", problem.clone(), 100_000_000),
        (
            "twist",
            json!({"format":"catallax-step/1","recipe":twist}),
            100_000_000,
        ),
        ("explicit", wrapper("1/100000"), 100_000_000),
        ("tight", wrapper("1/10000000"), 100_000_000),
        ("outside", outside, 100_000_000),
        ("budget", problem, 10_000),
        ("lattice", lattice, 100_000_000),
    ];
    let mut child = bin_command!("catallax-verify")
        .arg("stream")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    std::thread::scope(|scope| {
        let mut input = child.stdin.take().unwrap();
        let dir = &dir;
        scope.spawn(move || {
            for (name, problem, limit) in requests {
                let out = dir.join(name);
                fs::create_dir_all(&out).unwrap();
                fs::write(out.join("answer.step"), b"STALE").unwrap();
                writeln!(
                    input,
                    "{}",
                    json!({"format":"catallax-request/1","source":"recipe",
                    "problem":problem,"out":out,"max_work":limit})
                )
                .unwrap();
            }
        });
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        let rows: Vec<Value> = String::from_utf8(output.stdout)
            .unwrap()
            .lines()
            .map(|line| serde_json::from_str(line).unwrap())
            .collect();
        let files = [
            "bend", "twist", "explicit", "tight", "outside", "budget", "lattice",
        ]
        .map(|name| fs::read(dir.join(name).join("answer.step")));

        assert_eq!(rows.len(), files.len());
        // The authored corner (15, 19, 20) moves in both warps.
        let (sin, cos) = (15.0_f64 / 400.0).sin_cos();
        let bent_corner = [19.0 * sin, 19.0 * cos, 20.0];
        let (sin, cos) = 5.0_f64.to_radians().sin_cos();
        let twisted_corner = [15.0 * cos - 19.0 * sin, 15.0 * sin + 19.0 * cos, 20.0];
        for (((row, file), bounds), corner) in rows[..3]
            .iter()
            .zip(&files[..3])
            .zip([&expected[0], &expected[1], &expected[0]])
            .zip([bent_corner, twisted_corner, bent_corner])
        {
            let manifest = &row["manifest"];
            assert_eq!(manifest["status"], "answered", "{manifest}");
            assert_eq!(manifest["proof"], "numerical");
            assert_eq!(manifest["exact"], false);
            assert_eq!(manifest["result"]["faces"], 6);
            let numerical = &manifest["numerical"];
            assert_eq!(numerical["admission"]["verdict"], "admitted");
            assert_eq!(numerical["complete_body_bound"], "unestablished");
            let proof = &numerical["deformation"];
            assert_eq!(proof["scope"], "refit-to-warped-source");
            assert_eq!(proof["reference"], "warped-input-geometry");
            for (key, expected, count) in [
                ("face_upper_mm", &bounds.faces, 6),
                ("edge_upper_mm", &bounds.edges, 12),
            ] {
                let actual = proof[key].as_object().unwrap();
                assert_eq!(actual.len(), count, "{key}");
                assert_eq!(actual.len(), expected.len());
                for (key, bound) in expected {
                    let actual =
                        catallax_numbers::Rational::parse(actual[key].as_str().unwrap()).unwrap();
                    assert_eq!(&actual, bound, "{key}");
                }
            }
            let file = file.as_ref().unwrap();
            assert!(file.starts_with(b"ISO-10303-21;"));
            assert_eq!(
                manifest["step"]["sha256"],
                format!("{:x}", Sha256::digest(file))
            );
            assert!(catallax_step::check_seams(file).is_ok());
            assert_step_has_vertex(file, corner);
        }
        assert_eq!(files[0].as_ref().unwrap(), files[2].as_ref().unwrap());
        for ((row, file), code) in rows[3..].iter().zip(&files[3..]).zip([
            "numbers.numerical-tolerance-exceeded",
            "deform.bend-axis",
            "numbers.operation-budget",
            "field.stand-in-export",
        ]) {
            let manifest = &row["manifest"];
            assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
            assert_eq!(manifest["status"], "refused", "{code}: {manifest}");
            assert_eq!(manifest["refusal"]["code"], code, "{manifest}");
            assert!(manifest["step"].is_null());
            assert!(manifest["numerical"].is_null());
            assert_eq!(
                file.as_ref().unwrap_err().kind(),
                std::io::ErrorKind::NotFound
            );
        }
        assert_eq!(rows[4]["manifest"]["refusal"]["step"], "bent");
        assert_eq!(rows[5]["work"]["exhausted"], true);
        assert!(
            rows[6]["operation_log"]["operations"]
                .as_array()
                .unwrap()
                .iter()
                .any(
                    |operation| operation["operation"] == "numerical-step-preflight"
                        && operation["refusal"]["code"] == "field.stand-in-export"
                )
        );

        let blocked = dir.join("blocked");
        fs::create_dir_all(blocked.join("operations.json")).unwrap();
        let failed = bin_command!("catallax-verify")
            .arg("replay")
            .arg(dir.join("bend").join("question.json"))
            .arg("--out")
            .arg(&blocked)
            .output()
            .unwrap();
        assert!(!failed.status.success());
        assert!(failed.stdout.is_empty());
        assert!(!blocked.join("answer.step").exists());
        fs::remove_dir_all(dir).unwrap();
    });
}

#[test]
fn seamed_threaded_boss_uses_numerical_sweep_admission() {
    let dir = std::env::temp_dir().join(format!("catallax-verify-thread-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let mut recipe: Value = serde_json::from_str(include_str!(
        "../../../tools/checkpoint/phase2/P8-spring-threaded-boss.json"
    ))
    .unwrap();
    let steps = recipe["steps"].as_array_mut().unwrap();
    steps.truncate(
        steps
            .iter()
            .position(|step| step["id"] == "threaded")
            .unwrap()
            + 1,
    );
    let block = steps[0].clone();
    recipe["result"] = json!("threaded");
    let original = catallax_recipe::Recipe::parse(&recipe.to_string()).unwrap();
    let steps = recipe["steps"].as_array_mut().unwrap();
    let mut stock = block;
    stock["id"] = json!("unused-stock");
    steps.push(stock);
    steps.push(
        json!({"id":"unused-lattice","op":"lattice","region":"unused-stock",
        "cell":"cubic","size":"2","radius":{"constant":"0.3"},
        "frame":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}),
    );
    let edited = catallax_recipe::Recipe::parse(&recipe.to_string()).unwrap();

    let embedded = "ISO-10303-21;END-ISO-10303-21;";
    let hash = format!("{:x}", Sha256::digest(embedded.as_bytes()));
    let imported = json!({"format":"catallax-import-recipe/1","recipe":recipe,
        "files":{(hash):embedded}});

    let question = dir.join("input.json");
    fs::write(
        &question,
        json!({"format":"catallax-question/1","source":"recipe",
            "problem":{"format":"catallax-step/1","recipe":imported},"max_work":200_000_000
        })
        .to_string(),
    )
    .unwrap();
    let output = bin_command!("catallax-verify")
        .arg("replay")
        .arg(&question)
        .arg("--out")
        .arg(&dir)
        .output()
        .unwrap();
    let file = fs::read(dir.join("answer.step"));
    fs::remove_dir_all(dir).unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let row: Value = serde_json::from_slice(&output.stdout).unwrap();
    let manifest = &row["manifest"];
    assert_eq!(manifest["status"], "answered", "{manifest}");
    assert_eq!(manifest["result"]["faces"], 170);
    assert_eq!(manifest["numerical"]["admission"]["verdict"], "admitted");
    assert_eq!(manifest["step"]["seams"], "required");
    assert!(catallax_step::check_seams(&file.unwrap()).is_ok());

    std::thread::Builder::new()
        .stack_size(8 * 1024 * 1024)
        .spawn(move || {
            let mut dec = Decider::default();
            let (built, _) = with_operation_budget(100_000_000, || {
                catallax_app::numerical_sweeps::build(&original, Default::default(), &mut dec)
            });
            let built = built.unwrap();
            let (rebuilt, _) =
                with_operation_budget(100_000_000, || built.edit(&edited, &mut Decider::default()));
            let rebuilt = rebuilt.unwrap();
            assert_eq!(rebuilt.recipe(), &edited);
            assert_eq!(rebuilt.body().definition().faces.len(), 170);
            let face_origins = |body: &catallax_app::numerical_sweeps::SweepBody| {
                let mut faces: Vec<_> = body
                    .face_origins()
                    .values()
                    .map(|origins| {
                        origins
                            .iter()
                            .map(catallax_recipe::Origin::key)
                            .collect::<Vec<_>>()
                    })
                    .collect();
                faces.sort_unstable();
                faces
            };
            assert!(
                face_origins(&rebuilt) == face_origins(&built),
                "the edit changed the authored face origins"
            );
        })
        .unwrap()
        .join()
        .unwrap();
}

fn answer_recipe(problem: Value, out: &std::path::Path, max_work: u64) -> Value {
    catallax_cli::verification::answer(&catallax_cli::verification::Request {
        format: "catallax-request/1".into(),
        source: "recipe".into(),
        problem,
        out: out.to_path_buf(),
        max_work,
    })
    .unwrap()
}

/// A hole in a body with a fitted fillet leaves one that states a tolerance.
/// The command writes its file, in both forms of the request.
#[test]
fn a_hole_after_a_fitted_fillet_answers_with_a_stated_tolerance() {
    let mut recipe: Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/owner-curved-pocket.json"
    ))
    .unwrap();
    let side = |step: &str, segment: &str| json!({"step":step,"role":{"side":{"segment":segment}}});
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| json!({"between":[side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    recipe["steps"].as_array_mut().unwrap().extend([
        json!({"id":"round","op":"fillet","body":"pocket","radius":"1","edges":rim}),
        json!({"id":"drilled","op":"hole","target":"round",
            "at":[{"id":"a","point":["-25","0","15"],"direction":["0","-1","0"]}],
            "diameter":"6","depth":"through","tip":"flat"}),
    ]);
    recipe["result"] = json!("drilled");
    let dir = std::env::temp_dir().join(format!("catallax-verify-stated-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let explicit = |tolerance: &str| json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":tolerance});
    for problem in [
        json!({"format":"catallax-step/1","recipe":recipe}),
        explicit("0.01"),
    ] {
        let response = answer_recipe(problem, &dir, 200_000_000);
        let manifest = &response["manifest"];
        assert_eq!(manifest["status"], "answered", "{manifest}");
        assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
        assert_eq!(manifest["proof"], "numerical");
        assert_eq!(manifest["exact"], false);
        assert_eq!(manifest["result"]["lumps"], 1);
        // Measured at samples, so nothing claims a bound over the whole body.
        assert_eq!(
            manifest["numerical"]["complete_body_bound"],
            "unestablished"
        );
        assert_eq!(
            manifest["numerical"]["source"]["checks"][0]["kind"],
            "measured"
        );
        let stated =
            catallax_numbers::Rational::parse(manifest["step"]["tolerance_mm"].as_str().unwrap())
                .unwrap();
        assert!(stated > catallax_numbers::Rational::zero());
        let file = fs::read(dir.join("answer.step")).unwrap();
        assert_eq!(
            manifest["step"]["sha256"],
            format!("{:x}", Sha256::digest(&file))
        );
        assert!(catallax_step::check_seams(&file).is_ok());
        fs::remove_file(dir.join("answer.step")).unwrap();
    }
    // A tolerance asked for is a limit, and a file that misses it is not left.
    // The exact step's own refusal stands, and the log says why.
    let response = answer_recipe(explicit("1/10000000000"), &dir, 200_000_000);
    let manifest = &response["manifest"];
    assert_eq!(manifest["status"], "refused", "{manifest}");
    assert_eq!(manifest["refusal"]["code"], "fillet.unsupported-topology");
    let log = response["operation_log"]["operations"].as_array().unwrap();
    assert!(log.iter().any(|operation| {
        operation["operation"] == "numerical-step-preflight"
            && operation["refusal"]["code"] == "numbers.numerical-tolerance-exceeded"
    }));
    assert!(!dir.join("answer.step").exists());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn saved_numerical_recipe_replays_in_all_request_forms() {
    use catallax_features::numerical::{NumericalEdit, NumericalOperation, NumericalRecipe};
    use catallax_topology::numerical::NumericalOptions;
    use tube_fixture::{q, tube};

    let dir = std::env::temp_dir().join(format!("catallax-verify-saved-{}", std::process::id()));
    let recipe = NumericalRecipe {
        source: tube(),
        sew: vec![],
        options: NumericalOptions::default(),
        edits: vec![NumericalEdit {
            id: "resize".into(),
            options: NumericalOptions {
                tolerance_mm: q("0.002"),
                vertex_tolerance_mm: None,
            },
            operation: NumericalOperation::Resize {
                axis: 2,
                length_mm: q("2"),
            },
        }],
    };
    let expected = catallax_features::evaluate_numerical(&recipe, &mut Decider::default()).unwrap();
    let expected = catallax_step::numerical::build(
        expected.body(),
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let saved: Value = serde_json::from_str(&recipe.to_json().unwrap()).unwrap();
    for (name, problem) in [
        ("plain", saved.clone()),
        ("seamed", json!({"format":"catallax-step/1","recipe":saved})),
        (
            "explicit",
            json!({"format":"catallax-numerical-step/1","recipe":saved,
            "tolerance_mm":"0.002"}),
        ),
        // A looser wrapper tolerance does not replace the saved one.
        (
            "looser",
            json!({"format":"catallax-numerical-step/1","recipe":saved,
                "tolerance_mm":"0.01"}),
        ),
    ] {
        let out = dir.join(name);
        let response = answer_recipe(problem, &out, 20_000_000);
        let manifest = &response["manifest"];
        assert_eq!(manifest["status"], "answered", "{manifest}");
        assert_eq!(manifest["numerical"]["admission"]["verdict"], "admitted");
        let bytes = fs::read(out.join("answer.step")).unwrap();
        assert_eq!(bytes, expected.bytes());
        assert_step_has_vertex(&bytes, [0.0, 0.0, 2.0]);
        assert_eq!(manifest["step"]["tolerance_mm"], "1/500");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn a_form_builds_in_all_request_forms() {
    let dir = std::env::temp_dir().join(format!("catallax-form-{}", std::process::id()));
    let cage: Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/forms/palm-stone.json"
    ))
    .unwrap();
    let recipe = json!({"format":"catallax-recipe/6","name":"palm stone","result":"stone",
        "steps":[{"id":"stone","op":"form","cage":cage}]});
    for problem in [
        recipe.clone(),
        json!({"format":"catallax-step/1","recipe":recipe}),
        json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"0.001"}),
    ] {
        let response = answer_recipe(problem, &dir, 100_000_000);
        let manifest = &response["manifest"];
        assert_eq!(manifest["status"], "answered", "{manifest}");
        assert_eq!(manifest["result"]["faces"], 6);
        assert!(dir.join("answer.step").exists());
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn standalone_sweep_refuses_extra_envelope_controls() {
    let dir = std::env::temp_dir().join(format!("catallax-verify-sweep-{}", std::process::id()));
    let definition = json!({
        "name":"rectangular sweep",
        "loops":[[
            {"kind":"line","id":"a","to":["4","0"]},
            {"kind":"line","id":"b","to":["4","2"]},
            {"kind":"line","id":"c","to":["0","2"]},
            {"kind":"line","id":"d","to":["0","0"]}
        ]],
        "path":{"kind":"line","start":["0","0","0"],"end":["0","0","4"]},
        "reference":["1","0","0"],"twist_degrees":"0","end_scale":"1",
        "tolerance_mm":"0.001","max_sections":1
    });
    let sweep = json!({"format":"catallax-general-sweep/1","definition":definition});
    let answered = answer_recipe(sweep.clone(), &dir, 20_000_000);
    assert_eq!(answered["manifest"]["status"], "answered", "{answered}");
    assert_eq!(
        answered["manifest"]["numerical"]["admission"]["verdict"],
        "admitted"
    );
    let mut conflict = sweep;
    conflict["tolerance_mm"] = json!("1e-7");
    for request in [
        conflict.clone(),
        json!({"format":"catallax-step/1","recipe":conflict}),
    ] {
        let response = answer_recipe(request, &dir, 20_000_000);
        assert_eq!(
            response["manifest"]["status"], "invalid-question",
            "{response}"
        );
        assert!(!dir.join("answer.step").exists());
    }
    let explicit = answer_recipe(
        json!({"format":"catallax-numerical-step/1","recipe":conflict,"tolerance_mm":"0.001"}),
        &dir,
        20_000_000,
    );
    assert_eq!(explicit["manifest"]["status"], "answered", "{explicit}");
    assert!(
        !explicit["manifest"]["numerical"]
            .as_object()
            .unwrap()
            .contains_key("admission")
    );
    fs::remove_dir_all(dir).unwrap();
}

fn collar_with_skew_hole(diameter: &str) -> Value {
    let mut recipe: Value =
        serde_json::from_str(include_str!("../../../parts/P2-collar.json")).unwrap();
    recipe["steps"].as_array_mut().unwrap().push(json!({
        "id":"hole","op":"hole","target":"collar","diameter":diameter,"depth":"through","tip":"flat",
        "at":[{"id":"radial-0","point":["21/2","12","0"],"direction":["1","-1","1"]}]
    }));
    recipe["result"] = json!("hole");
    recipe
}

#[test]
fn numerical_routes_preserve_exact_refusals_and_app_sweeps() {
    let dir = std::env::temp_dir().join(format!("catallax-verify-route-{}", std::process::id()));
    let pose = json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]});
    let block = |id| json!({"id":id,"op":"block","size":["40","30","10"],"pose":pose});
    let lattice = |region| {
        json!({"id":"infill","op":"lattice","region":region,
        "cell":"cubic","size":"2","frame":pose,"radius":{"constant":"0.3"}})
    };
    let seamed = |recipe: &Value| json!({"format":"catallax-step/1","recipe":recipe});
    let explicit = |recipe: &Value| json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"0.01"});
    let forms = |recipe: &Value| [recipe.clone(), seamed(recipe), explicit(recipe)];
    let sweep_fixture: Value =
        serde_json::from_str(include_str!("fixtures/fitted-quarter-helix.json")).unwrap();
    for (region, result, accepted) in [("body", "infill", false), ("stock", "body", true)] {
        let mut recipe = sweep_fixture["recipe"].clone();
        recipe["steps"]
            .as_array_mut()
            .unwrap()
            .extend([block("stock"), lattice(region)]);
        recipe["result"] = json!(result);
        let app_recipe = catallax_recipe::Recipe::parse(&recipe.to_string()).unwrap();
        let faces = std::thread::Builder::new()
            .stack_size(8 * 1024 * 1024)
            .spawn(move || {
                let (app, _) = with_operation_budget(20_000_000, || {
                    catallax_app::numerical_sweeps::build(
                        &app_recipe,
                        Default::default(),
                        &mut Decider::default(),
                    )
                });
                app.unwrap().body().counts().faces
            })
            .unwrap()
            .join()
            .unwrap();
        assert_eq!(faces, 10);
        for (i, problem) in forms(&recipe).into_iter().enumerate() {
            let answer = answer_recipe(problem, &dir, 20_000_000);
            let manifest = &answer["manifest"];
            if accepted {
                assert_eq!(manifest["status"], "answered", "{manifest}");
                assert_eq!(manifest["result"]["faces"], 10);
                assert_eq!(
                    manifest["numerical"]
                        .as_object()
                        .unwrap()
                        .contains_key("admission"),
                    i != 2
                );
            } else {
                assert_eq!(
                    manifest["refusal"]["code"], "field.stand-in-export",
                    "{manifest}"
                );
            }
            assert_eq!(dir.join("answer.step").exists(), accepted);
        }
    }

    let exact = json!({"format":"catallax-recipe/5","name":"independent lattice","result":"a",
        "steps":[block("a"), block("stock"), lattice("stock")]});
    for problem in forms(&exact) {
        let response = answer_recipe(problem, &dir, 20_000_000);
        assert_eq!(
            response["manifest"]["refusal"]["code"],
            "field.stand-in-export"
        );
        assert!(!dir.join("answer.step").exists());
    }

    let fillet = json!({"format":"catallax-recipe/3","name":"oversized fillet","result":"round",
    "steps":[block("a"), {"id":"round","op":"fillet","body":"a","radius":"50","edges":[{
        "between":[{"step":"a","role":"end"},{"step":"a","role":{"side":{"segment":"x_min"}}}]
    }]}]});
    let plain = answer_recipe(fillet.clone(), &dir, 20_000_000);
    let explicit_fillet = answer_recipe(explicit(&fillet), &dir, 20_000_000);
    assert_eq!(plain["manifest"]["format"], "catallax-manifest/3");
    assert_eq!(
        plain["manifest"]["refusal"]["code"],
        "fillet.radius-too-large"
    );
    assert_eq!(
        plain["manifest"]["refusal"],
        explicit_fillet["manifest"]["refusal"]
    );
    assert_eq!(plain["work"]["used"], explicit_fillet["work"]["used"]);
    assert!(plain["work"]["used"].as_u64().unwrap() > 0);
    assert!(plain["work"]["refunded"].as_u64().unwrap() > 0);

    let source = include_str!("../../catallax-import/tests/fixtures/surface-square.step");
    let sha = format!("{:x}", Sha256::digest(source.as_bytes()));
    let unresolved_edge = json!({
        "format":"catallax-import-recipe/1", "files":{sha.as_str():source},
        "recipe":{"format":"catallax-recipe/5","name":"opposite faces","result":"round","steps":[
            {"id":"sheet","op":"import_step","file":{"name":"surface.step","sha256":sha},"pose":pose},
            block("a"),
            {"id":"round","op":"fillet","body":"a","radius":"1","edges":[{
                "between":[{"step":"a","role":{"side":{"segment":"x_min"}}},
                           {"step":"a","role":{"side":{"segment":"x_max"}}}]
            }]}
        ]}
    });
    let mut conflicting_laws = unresolved_edge.clone();
    let top = json!({"step":"a","role":"end"});
    let side = |segment: &str| json!({"step":"a","role":{"side":{"segment":segment}}});
    conflicting_laws["recipe"]["steps"][2] = json!({
        "id":"round","op":"fillet_variable","body":"a","edges":[
            {"edge":{"between":[top,side("x_max")]},
             "from":{"faces":[top,side("x_max"),side("y_min")]},
             "radius":{"kind":"linear","start":"1","end":"2"}},
            {"edge":{"between":[side("x_max"),top]},
             "from":{"faces":[top,side("x_max"),side("y_min")]},
             "radius":{"kind":"linear","start":"3","end":"5"}}
        ]
    });
    // Refusals of the selection or its radius laws, which the fitted
    // construction resolves alike. Each also stands before a bend.
    let law = |edge: Value, from: Value, radii: [&str; 2]| {
        json!({"edge":edge,"from":{"faces":from},
            "radius":{"kind":"linear","start":radii[0],"end":radii[1]}})
    };
    let corner = json!([top, side("x_max"), side("y_min")]);
    let laws = |edges: Value| {
        json!({"format":"catallax-recipe/5","name":"radius laws","result":"round","steps":[
            block("a"), {"id":"round","op":"fillet_variable","body":"a","edges":edges}]})
    };
    let wall = |step: &str| json!({"step":step,"role":{"side":{"segment":"wall"}}});
    let cylinders = |format: &str, round: Value| {
        let cylinder = |id: &str, x: &str| {
            json!({"id":id,"op":"cylinder","radius":"5","height":"12",
            "pose":{"rotation":["1","0","0","0"],"translation":[x,"0","0"]}})
        };
        json!({"format":format,"name":"generator pair","result":"round","steps":[
            cylinder("a", "-3"), cylinder("b", "3"),
            {"id":"joined","op":"boolean","kind":"intersect","target":"a","tool":"b"}, round]})
    };
    let generators = json!({"between":[wall("a"), wall("b")]});
    let bent = |mut recipe: Value| {
        let body = recipe["steps"].as_array().unwrap().last().unwrap()["body"].clone();
        recipe["steps"].as_array_mut().unwrap().push(json!({
            "id":"bent","op":"bend","body":body,"radius":"400",
            "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"toward":["0","1","0"]}));
        recipe["format"] = json!("catallax-recipe/5");
        recipe["result"] = json!("bent");
        recipe
    };
    let incompatible_laws = laws(json!([
        law(
            json!({"between":[top, side("x_max")]}),
            corner.clone(),
            ["1", "2"]
        ),
        law(json!({"between":[top, side("y_min")]}), corner, ["3", "4"]),
    ]));
    // The retained evaluator meets fillets the fitted construction cannot
    // build after the selected bend: the same laws, and a law with a zero
    // end on an edge the exact builders refuse.
    let behind_bend = |mut recipe: Value| {
        recipe["steps"].as_array_mut().unwrap().splice(
            0..0,
            [
                json!({"id":"plate","op":"block","size":["30","2","20"],
                    "pose":{"rotation":["1","0","0","0"],"translation":["-15","19","0"]}}),
                json!({"id":"bent","op":"bend","body":"plate","radius":"400",
                    "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"toward":["0","1","0"]}),
            ],
        );
        recipe["result"] = json!("bent");
        recipe
    };
    let after_bend = behind_bend(incompatible_laws.clone());
    let rim = json!({"step":"c","role":"end"});
    let zero_end = behind_bend(json!({"format":"catallax-recipe/5","name":"zero end",
    "result":"round","steps":[
    {"id":"c","op":"cylinder","radius":"5","height":"12","pose":pose},
    {"id":"round","op":"fillet_variable","body":"c","edges":[law(
        json!({"between":[rim, wall("c")]}),
        json!([rim, wall("c"), {"step":"c","role":"start"}]),
        ["0", "1"],
    )]}]}));
    let tied_reference = cylinders(
        "catallax-recipe/3",
        json!({"id":"round","op":"fillet","body":"joined","radius":"5/4",
            "edges":[{"between":[wall("a"), wall("b")],"near":["0","0","6"]}]}),
    );
    for (recipe, code) in [
        (unresolved_edge, "fillet.lost-edge"),
        (conflicting_laws, "fillet.conflicting-radius-laws"),
        (
            cylinders(
                "catallax-recipe/5",
                json!({"id":"round","op":"fillet_variable","body":"joined","edges":[
                    law(generators, json!([wall("a"), wall("b"), top]), ["1", "2"])]}),
            ),
            "fillet.ambiguous-edge",
        ),
        (
            laws(json!([law(
                json!({"between":[top, side("x_max")]}),
                json!([{"step":"a","role":"start"}, side("x_min"), side("y_min")]),
                ["1", "2"],
            )])),
            "fillet.invalid-law-endpoint",
        ),
        (
            bent(incompatible_laws.clone()),
            "fillet.incompatible-radius-laws",
        ),
        (incompatible_laws, "fillet.incompatible-radius-laws"),
        (bent(tied_reference.clone()), "recipe.ambiguous-reference"),
        (tied_reference, "recipe.ambiguous-reference"),
    ] {
        let high = answer_recipe(recipe.clone(), &dir, 100_000_000);
        assert_eq!(high["manifest"]["format"], "catallax-manifest/3", "{code}");
        assert_eq!(high["manifest"]["refusal"]["code"], code);
        let used = high["work"]["used"].as_u64().unwrap();
        for problem in forms(&recipe) {
            let low = answer_recipe(problem, &dir, used);
            assert_eq!(low["manifest"]["refusal"], high["manifest"]["refusal"]);
            assert_eq!(low["work"]["used"], used, "{code}");
            assert_eq!(low["work"]["refunded"], high["work"]["refunded"]);
            assert_eq!(low["work"]["exhausted"], false);
            assert!(!dir.join("answer.step").exists());
        }
    }
    let late = answer_recipe(after_bend, &dir, 100_000_000);
    let refusal = &late["manifest"]["refusal"];
    assert_eq!(refusal["code"], "fillet.incompatible-radius-laws");
    assert_eq!(refusal["step"], "round");
    assert!(!refusal["detail"].as_str().unwrap().contains("continuation"));
    let late = answer_recipe(zero_end, &dir, 100_000_000);
    let refusal = &late["manifest"]["refusal"];
    assert_eq!(refusal["code"], "fillet.unsupported-variable-contact");
    assert_eq!(refusal["step"], "round");
    let detail = refusal["detail"].as_str().unwrap();
    assert!(detail.contains("positive radii at both ends"), "{detail}");
    // A corner the fitted construction lacks is still named beside a
    // refusal of the selection.
    let smooth = behind_bend(
        json!({"format":"catallax-recipe/5","name":"smooth","result":"round",
        "steps":[block("a"), {"id":"round","op":"fillet","body":"a","radius":"1","corner":"smooth",
            "edges":[{"between":[side("x_min"), side("x_max")]}]}]}),
    );
    let late = answer_recipe(smooth, &dir, 100_000_000);
    let refusal = &late["manifest"]["refusal"];
    assert_eq!(refusal["code"], "fillet.lost-edge");
    let detail = refusal["detail"].as_str().unwrap();
    assert!(
        detail.contains("features.numerical-fillet-closure"),
        "{detail}"
    );

    let mut zero_direction = collar_with_skew_hole("2");
    zero_direction["steps"]
        .as_array_mut()
        .unwrap()
        .last_mut()
        .unwrap()["at"][0]["direction"] = json!(["0", "0", "0"]);
    for (invalid_hole, code) in [
        (collar_with_skew_hole("0"), "hole.non-positive-diameter"),
        (zero_direction, "hole.zero-direction"),
    ] {
        let used = answer_recipe(invalid_hole.clone(), &dir, 100_000_000)["work"]["used"]
            .as_u64()
            .unwrap();
        for problem in [invalid_hole.clone(), seamed(&invalid_hole)] {
            let response = answer_recipe(problem, &dir, used + 2);
            assert_eq!(response["manifest"]["refusal"]["code"], code);
            assert_eq!(response["work"]["used"], used);
            assert_eq!(response["work"]["refunded"], 0);
            assert_eq!(
                response["operation_log"]["operations"]
                    .as_array()
                    .unwrap()
                    .len(),
                4
            );
        }
    }

    let skew = collar_with_skew_hole("2");
    let mut with_lattice = skew.clone();
    let steps = with_lattice["steps"].as_array_mut().unwrap();
    steps.splice(
        steps.len() - 1..steps.len() - 1,
        [block("stock"), lattice("stock")],
    );
    // The exact refusal stands with no more allowance than the exact
    // evaluation needs, where no retry can start.
    let used = |response: &Value| response["work"]["used"].as_u64().unwrap();
    let trace_work = used(&answer_recipe(with_lattice.clone(), &dir, 100_000_000));
    assert!(trace_work < 30_000, "{trace_work}");
    for problem in [with_lattice.clone(), seamed(&with_lattice)] {
        let response = answer_recipe(problem, &dir, trace_work);
        assert_eq!(
            response["manifest"]["refusal"]["code"], "intersect.trace-native-cover",
            "{response}"
        );
        assert_eq!(response["work"]["used"], trace_work);
        assert_eq!(response["work"]["refunded"], 0);
        assert_eq!(response["work"]["exhausted"], false);
        assert!(!dir.join("answer.step").exists());
    }
    for problem in [skew.clone(), seamed(&skew)] {
        let response = answer_recipe(problem, &dir, 1_000_000);
        assert_eq!(
            response["manifest"]["format"],
            "catallax-numerical-manifest/1"
        );
        assert_eq!(
            response["manifest"]["refusal"]["code"],
            "numbers.operation-budget"
        );
        assert_eq!(response["work"]["exhausted"], true);
        assert!(!dir.join("answer.step").exists());
    }
    // The retry can build the stock but still cannot finish the hole.
    let response = answer_recipe(skew.clone(), &dir, trace_work + 5_000);
    assert_eq!(response["manifest"]["format"], "catallax-manifest/3");
    assert_eq!(
        response["manifest"]["refusal"]["code"], "intersect.trace-native-cover",
        "{response}"
    );
    assert_eq!(response["work"]["used"], trace_work);
    assert_eq!(response["work"]["exhausted"], false);
    // A collar without its lower bevel is stock the numerical Hole does not
    // build. The retry says so in the log and the exact refusal stands. It
    // also stands at the exact evaluation's work limit, where
    // the retry cannot start on the stock.
    let mut one_bevel = skew.clone();
    one_bevel["steps"][2]["edges"]
        .as_array_mut()
        .unwrap()
        .remove(0);
    let one_bevel_work = used(&answer_recipe(one_bevel.clone(), &dir, 100_000_000));
    assert!(one_bevel_work < 30_000, "{one_bevel_work}");
    for (allowance, retried, last) in [
        (100_000_000, true, "hole.numerical-stock"),
        (one_bevel_work, false, "numbers.operation-budget"),
    ] {
        for problem in [one_bevel.clone(), seamed(&one_bevel)] {
            let response = answer_recipe(problem, &dir, allowance);
            assert_eq!(response["manifest"]["format"], "catallax-manifest/3");
            assert_eq!(
                response["manifest"]["refusal"]["code"], "intersect.trace-native-cover",
                "{response}"
            );
            assert_eq!(response["work"]["used"], one_bevel_work);
            let refunded = response["work"]["refunded"].as_u64().unwrap();
            assert_eq!(refunded > 0, retried, "{refunded}");
            assert_eq!(response["work"]["exhausted"], false);
            let operations = response["operation_log"]["operations"].as_array().unwrap();
            assert_eq!(operations.last().unwrap()["refusal"]["code"], last);
            assert!(!dir.join("answer.step").exists());
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

/// The P21 follow-up: a sweep beside an embedded STEP source builds through
/// sweep admission in the plain, seamed and explicit request forms, whether
/// the selected result leaves the source aside or reads it.
#[test]
fn sweep_beside_an_embedded_source_builds_in_every_request_form() {
    let dir = std::env::temp_dir().join(format!(
        "catallax-verify-embedded-sweep-{}",
        std::process::id()
    ));
    fs::create_dir_all(&dir).unwrap();
    let pose = |z: &str| json!({"rotation":["1","0","0","0"],"translation":["0","0",z]});
    let seamed = |recipe: &Value| json!({"format":"catallax-step/1","recipe":recipe});
    let explicit = |recipe: &Value| json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"0.01"});
    let forms = |recipe: &Value| [recipe.clone(), seamed(recipe), explicit(recipe)];
    let embed = |recipe: Value, sha: &str, source: &str| json!({"format":"catallax-import-recipe/1","files":{sha:source},"recipe":recipe});
    // Every form answers through sweep admission. The explicit wrapper sends
    // a recipe with no attachment there by its text, and its manifest keeps
    // the fields it had before these routes, without `admission`.
    let answers = |recipe: &Value, embedded: bool, max_work: u64| -> Vec<Value> {
        forms(recipe)
            .into_iter()
            .enumerate()
            .map(|(form, problem)| {
                let manifest = answer_recipe(problem, &dir, max_work)["manifest"].clone();
                assert_eq!(
                    manifest["format"], "catallax-numerical-manifest/1",
                    "{manifest}"
                );
                assert_eq!(manifest["status"], "answered", "{manifest}");
                let admission = &manifest["numerical"]["admission"];
                if embedded || form != 2 {
                    assert_eq!(admission["verdict"], "admitted", "{manifest}");
                } else {
                    assert!(admission.is_null(), "{manifest}");
                }
                assert!(dir.join("answer.step").exists());
                manifest
            })
            .collect()
    };

    // Beside: the replay resolves the sheet as well as the helix, though
    // the selected body does not consume the sheet.
    let sheet = include_str!("../../catallax-import/tests/fixtures/surface-square.step");
    let sheet_sha = format!("{:x}", Sha256::digest(sheet.as_bytes()));
    let sweep_fixture: Value =
        serde_json::from_str(include_str!("fixtures/fitted-quarter-helix.json")).unwrap();
    let mut helix = sweep_fixture["recipe"].clone();
    helix["format"] = json!("catallax-recipe/5");
    helix["steps"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":"sheet","op":"import_step",
        "file":{"name":"surface.step","sha256":sheet_sha},"pose":pose("0")}));
    for manifest in answers(&embed(helix, &sheet_sha, sheet), true, 20_000_000) {
        assert_eq!(manifest["result"]["faces"], 10);
    }

    // Read: a thread swept onto a boss that only the embedded file defines.
    // The same thread on the authored boss is the witness for its topology.
    let boss = json!({"id":"boss","op":"cylinder","radius":"8","height":"20","pose":pose("4")});
    let exact = answer_recipe(
        json!({"format":"catallax-recipe/5","name":"boss","result":"boss","steps":[boss]}),
        &dir,
        20_000_000,
    );
    assert_eq!(exact["manifest"]["status"], "answered", "{exact}");
    let boss_step = fs::read_to_string(dir.join("answer.step")).unwrap();
    let boss_sha = format!("{:x}", Sha256::digest(boss_step.as_bytes()));
    let thread = |boss: Value| {
        json!({"format":"catallax-recipe/6","name":"threaded boss","result":"threaded","steps":[
            boss,
            {"id":"thread_profile","op":"sketch",
             "plane":{"rotation":["1","1","0","0"],"translation":["0","0","0"]},
             "loops":[[{"kind":"circle","id":"thread_section","centre":["8","7"],"radius":"0.6"}]]},
            {"id":"thread_path","op":"path","start":["8","0","7"],"segments":[
                {"kind":"helix","id":"thread_turns","centre":["0","0","7"],"axis":["0","0","1"],
                 "angle":"720","rise":"3"}]},
            {"id":"thread","op":"sweep","profile":"thread_profile","path":"thread_path",
             "orientation":"screw"},
            {"id":"threaded","op":"boolean","kind":"union","target":"boss","tool":"thread"}
        ]})
    };
    let authored = answers(&thread(boss), false, 200_000_000);
    let imported = answers(
        &embed(
            thread(json!({"id":"boss","op":"import_step",
                "file":{"name":"boss.step","sha256":boss_sha},"pose":pose("0")})),
            &boss_sha,
            &boss_step,
        ),
        true,
        200_000_000,
    );
    for (authored, imported) in authored.iter().zip(&imported) {
        assert_eq!(imported["result"], authored["result"], "{imported}");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn optional_fillet_preserves_work_and_refusal_until_step_answers() {
    let dir = std::env::temp_dir().join(format!(
        "catallax-verify-fillet-budget-{}",
        std::process::id()
    ));
    let side = |step, segment| json!({"step":step,"role":{"side":{"segment":segment}}});
    let mut recipe: Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/owner-curved-pocket.json"
    ))
    .unwrap();
    let edges: Vec<_> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| json!({"between":[side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    recipe["format"] = json!("catallax-recipe/5");
    recipe["result"] = json!("rim");
    recipe["steps"].as_array_mut().unwrap().push(json!({
        "id":"rim","op":"fillet","body":"pocket","radius":"1","edges":edges
    }));
    for problem in [
        recipe.clone(),
        json!({"format":"catallax-step/1","recipe":recipe}),
        json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"0.01"}),
    ] {
        let response = answer_recipe(problem, &dir, 250_000);
        assert_eq!(response["work"]["exhausted"], true, "{response}");
        assert_eq!(
            response["manifest"]["format"],
            "catallax-numerical-manifest/1"
        );
        assert_eq!(
            response["manifest"]["refusal"]["code"],
            "numbers.operation-budget"
        );
        assert!(!dir.join("answer.step").exists());
    }
    let strict = answer_recipe(
        json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"1e-30"}),
        &dir,
        100_000_000,
    );
    assert_eq!(
        strict["manifest"]["refusal"]["code"],
        "fillet.unsupported-topology"
    );
    assert_eq!(strict["manifest"]["refusal"]["step"], "rim");
    assert!(strict["work"]["used"].as_u64().unwrap() < 500_000);
    assert!(strict["work"]["refunded"].as_u64().unwrap() > 0);
    assert!(
        strict["operation_log"]["operations"]
            .as_array()
            .unwrap()
            .iter()
            .any(|operation| operation["id"] == "rim"
                && operation["refusal"]["code"] == "numbers.numerical-tolerance-exceeded")
    );
    assert!(!dir.join("answer.step").exists());

    // A selected bend on a separate plate needs the same evaluator. The
    // replay fits the rim it does not read and returns the bend.
    let mut beside = recipe.clone();
    beside["steps"].as_array_mut().unwrap().extend([
        json!({"id":"plate","op":"block","size":["30","2","20"],
            "pose":{"rotation":["1","0","0","0"],"translation":["-15","19","0"]}}),
        json!({"id":"bent","op":"bend","body":"plate","radius":"400",
            "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"toward":["0","1","0"]}),
    ]);
    beside["result"] = json!("bent");
    let response = answer_recipe(beside, &dir, 100_000_000);
    let manifest = &response["manifest"];
    assert_eq!(manifest["status"], "answered", "{manifest}");
    assert_eq!(manifest["result"]["faces"], 6);
    let (sin, cos) = (15.0_f64 / 400.0).sin_cos();
    assert_step_has_vertex(
        &fs::read(dir.join("answer.step")).unwrap(),
        [19.0 * sin, 19.0 * cos, 20.0],
    );

    // No fit starts where it could not be published: the selected result
    // does not read the rim, or reads it over a field envelope.
    let mut unread = recipe.clone();
    unread["result"] = json!("pocket");
    let mut enveloped = recipe.clone();
    let steps = enveloped["steps"].as_array_mut().unwrap();
    let rim = steps.len() - 1;
    steps[rim]["body"] = json!("infill");
    steps.insert(
        rim,
        json!({"id":"infill","op":"lattice","region":"pocket","cell":"cubic","size":"2",
            "frame":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
            "radius":{"constant":"0.3"}}),
    );
    for recipe in [unread, enveloped] {
        let high = answer_recipe(recipe.clone(), &dir, 100_000_000);
        let refusal = &high["manifest"]["refusal"];
        assert_eq!(refusal["code"], "fillet.unsupported-topology", "{high}");
        assert_eq!(high["work"]["refunded"], 0);
        let used = high["work"]["used"].as_u64().unwrap();
        for problem in [
            recipe.clone(),
            json!({"format":"catallax-step/1","recipe":recipe}),
            json!({"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"0.01"}),
        ] {
            let low = answer_recipe(problem, &dir, used);
            assert_eq!(low["manifest"]["refusal"], *refusal);
            assert_eq!(low["work"]["used"], used);
            assert_eq!(low["work"]["refunded"], 0);
            assert_eq!(low["work"]["exhausted"], false);
            assert!(!dir.join("answer.step").exists());
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn legacy_loft_refuses_an_unrelated_earlier_deformation() {
    let dir = std::env::temp_dir().join(format!(
        "catallax-verify-loft-prefix-{}",
        std::process::id()
    ));
    let mut recipe = recipe();
    let steps = recipe["steps"].as_array_mut().unwrap();
    steps.insert(
        steps.len() - 1,
        json!({
            "id":"unused-bend","op":"bend","body":"box","radius":"400",
            "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"toward":["0","1","0"]
        }),
    );
    let mut with_helix = recipe.clone();
    let sweep: Value =
        serde_json::from_str(include_str!("fixtures/fitted-quarter-helix.json")).unwrap();
    let steps = with_helix["steps"].as_array_mut().unwrap();
    steps.insert(steps.len() - 1, sweep["recipe"]["steps"][1].clone());
    for problem in [recipe, with_helix].into_iter().flat_map(|recipe| {
        [
            recipe.clone(),
            json!({"format":"catallax-step/1","recipe":recipe}),
        ]
    }) {
        let response = answer_recipe(problem, &dir, 20_000_000);
        let manifest = &response["manifest"];
        assert_eq!(manifest["format"], "catallax-manifest/5");
        assert_eq!(
            manifest["refusal"]["code"],
            "deform.requires-numerical-evaluation"
        );
        assert_eq!(manifest["refusal"]["step"], "unused-bend");
        assert_eq!(manifest["refusal"]["stage"], "source-build");
        assert!(!dir.join("answer.step").exists());
    }

    // A bend the selected result does not read keeps the exact refusal too,
    // where the numerical evaluator cannot build it. Where it can, the
    // selected bend answers.
    let two_bends = |first: &str| {
        let bend = |id: &str, radius: &str, toward: &str| {
            json!({"id":id,"op":"bend","body":"plate","radius":radius,
                "axis":{"point":["0","0","0"],"direction":["0","0","1"]},
                "toward":["0",toward,"0"]})
        };
        json!({"format":"catallax-recipe/5","name":"two bends","result":"bent","steps":[
            {"id":"plate","op":"block","size":["30","2","20"],
                "pose":{"rotation":["1","0","0","0"],"translation":["-15","19","0"]}},
            bend("across", "400", first), bend("bent", "300", "1")]})
    };
    let response = answer_recipe(two_bends("-1"), &dir, 20_000_000);
    assert_eq!(response["manifest"]["format"], "catallax-manifest/3");
    assert_eq!(
        response["manifest"]["refusal"]["code"],
        "deform.requires-numerical-evaluation"
    );
    assert_eq!(response["manifest"]["refusal"]["step"], "across");
    // The numerical evaluator was tried, and its refusal and work are kept.
    assert!(
        response["operation_log"]["operations"]
            .as_array()
            .unwrap()
            .iter()
            .any(|operation| operation["id"] == "across"
                && operation["refusal"]["code"] == "deform.bend-axis")
    );
    assert!(response["work"]["refunded"].as_u64().unwrap() > 0);
    assert!(!dir.join("answer.step").exists());
    let response = answer_recipe(two_bends("1"), &dir, 20_000_000);
    let manifest = &response["manifest"];
    assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
    assert_eq!(manifest["status"], "answered", "{manifest}");
    assert_eq!(manifest["result"]["faces"], 6);
    // The file holds the selected bend, of radius 300, at its own corner.
    let (sin, cos) = (15.0_f64 / 300.0).sin_cos();
    assert_step_has_vertex(
        &fs::read(dir.join("answer.step")).unwrap(),
        [19.0 * sin, 19.0 * cos, 20.0],
    );
    // With the selected bend first the exact evaluation stops at it, so the
    // request is a numerical one and reports the unread bend's own refusal.
    let mut late = two_bends("-1");
    late["steps"].as_array_mut().unwrap().swap(1, 2);
    let response = answer_recipe(late, &dir, 20_000_000);
    let manifest = &response["manifest"];
    assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
    assert_eq!(
        manifest["refusal"]["code"], "deform.bend-axis",
        "{manifest}"
    );
    assert_eq!(manifest["refusal"]["step"], "across");
    assert!(!dir.join("answer.step").exists());
    // A helix path after the selected bend: every form asks the retained
    // evaluator, which builds the bend and refuses the path.
    let path = sweep["recipe"]["steps"][1].clone();
    let mut with_path = two_bends("1");
    let steps = with_path["steps"].as_array_mut().unwrap();
    steps.remove(1);
    steps.push(path.clone());
    for problem in [
        with_path.clone(),
        json!({"format":"catallax-step/1","recipe":with_path}),
        json!({"format":"catallax-numerical-step/1","recipe":with_path,"tolerance_mm":"0.01"}),
    ] {
        let manifest = &answer_recipe(problem, &dir, 20_000_000)["manifest"];
        assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
        assert_eq!(
            manifest["refusal"]["code"], "sweep.requires-numerical-evaluation",
            "{manifest}"
        );
        assert_eq!(manifest["refusal"]["step"], path["id"]);
    }
    // A sweep ahead of the selected bend needs the sweep evaluator first.
    // Its preparation stops at the bend, and every form reports that.
    let mut swept = sweep["recipe"].clone();
    swept["format"] = json!("catallax-recipe/5");
    swept["result"] = json!("bent");
    let bends = two_bends("1");
    swept["steps"]
        .as_array_mut()
        .unwrap()
        .extend([bends["steps"][0].clone(), bends["steps"][2].clone()]);
    for problem in [
        swept.clone(),
        json!({"format":"catallax-step/1","recipe":swept}),
        json!({"format":"catallax-numerical-step/1","recipe":swept,"tolerance_mm":"0.01"}),
    ] {
        let manifest = &answer_recipe(problem, &dir, 100_000_000)["manifest"];
        assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
        assert_eq!(
            manifest["refusal"]["code"], "deform.requires-numerical-evaluation",
            "{manifest}"
        );
        assert_eq!(manifest["refusal"]["step"], "bent");
    }
    // The explicit form starts no replay there. The 145,941 units sweep
    // preparation charges are allowance enough, and the log holds one pass
    // over the sketch.
    let explicit =
        json!({"format":"catallax-numerical-step/1","recipe":swept,"tolerance_mm":"0.01"});
    let response = answer_recipe(explicit, &dir, 145_941);
    assert_eq!(
        response["manifest"]["refusal"]["code"], "deform.requires-numerical-evaluation",
        "{response}"
    );
    assert!(response["work"]["used"].as_u64().unwrap() < 1_000_000);
    assert_eq!(response["work"]["refunded"], 0);
    let passes = |response: &Value, id: &str| {
        response["operation_log"]["operations"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|operation| operation["id"] == id)
            .count()
    };
    assert_eq!(passes(&response, "profile"), 1);

    // The same cut of a loft guided by a rail stops its exact prefix at the
    // loft, for want of the sweep evaluator, and goes on to sweep admission.
    let square = |prefix: &str, half: &str, z: &str| {
        let minus = format!("-{half}");
        let line =
            |i: u8, to: [&str; 2]| json!({"kind":"line","id":format!("{prefix}_{i}"),"to":to});
        json!({"id":prefix,"op":"sketch",
            "plane":{"rotation":["1","0","0","0"],"translation":["0","0",z]},
            "loops":[[line(0, [half, &minus]), line(1, [half, half]),
                line(2, [&minus, half]), line(3, [&minus, &minus])]]})
    };
    let guided = json!({"format":"catallax-recipe/6","name":"guided loft cut","result":"cut","steps":[
        square("a", "1", "0"), square("b", "2", "10"),
        {"id":"rail","op":"path","start":["1","-1","0"],
            "segments":[{"kind":"line","id":"rail_line","to":["2","-2","10"]}]},
        {"id":"loft","op":"loft","shape":"ruled","rails":["rail"],"sections":[
            {"profile":"a","start":["a_0"]},{"profile":"b","start":["b_0"]}]},
        {"id":"far","op":"block","size":["1","1","1"],
            "pose":{"rotation":["1","0","0","0"],"translation":["100","100","100"]}},
        {"id":"cut","op":"boolean","kind":"subtract","target":"loft","tool":"far"}]});
    for (i, problem) in [
        guided.clone(),
        json!({"format":"catallax-step/1","recipe":guided}),
        json!({"format":"catallax-numerical-step/1","recipe":guided,"tolerance_mm":"0.01"}),
    ]
    .into_iter()
    .enumerate()
    {
        let response = answer_recipe(problem, &dir, 100_000_000);
        let manifest = &response["manifest"];
        assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
        assert_eq!(manifest["status"], "answered", "{manifest}");
        assert_eq!(manifest["result"]["faces"], 6);
        assert_eq!(
            manifest["numerical"]
                .as_object()
                .unwrap()
                .contains_key("admission"),
            i != 2
        );
        let file = fs::read(dir.join("answer.step")).unwrap();
        assert!(catallax_step::check_seams(&file).is_ok());
        // The file holds the loft, not the block that was cut away.
        assert_step_has_vertex(&file, [2.0, -2.0, 10.0]);
    }
    // A rail of no length ahead of the selected bend, for a loft after it.
    // Sweep preparation leaves the rail to the loft and stops at the bend.
    // The exact evaluator would refuse the rail first, so the explicit form
    // keeps preparation's refusal and starts no replay.
    let mut railed = two_bends("1");
    railed["format"] = json!("catallax-recipe/6");
    let steps = railed["steps"].as_array_mut().unwrap();
    steps.remove(1);
    steps.insert(
        1,
        json!({"id":"rail","op":"path","start":["1","-1","0"],
            "segments":[{"kind":"line","id":"rail_line","to":["1","-1","0"]}]}),
    );
    steps.insert(1, square("b", "2", "10"));
    steps.insert(1, square("a", "1", "0"));
    steps.push(guided["steps"][3].clone());
    let response = answer_recipe(
        json!({"format":"catallax-numerical-step/1","recipe":railed,"tolerance_mm":"0.01"}),
        &dir,
        20_000_000,
    );
    let manifest = &response["manifest"];
    assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
    assert_eq!(
        manifest["refusal"]["code"], "deform.requires-numerical-evaluation",
        "{manifest}"
    );
    assert_eq!(manifest["refusal"]["step"], "bent");
    assert_eq!(passes(&response, "rail"), 1);
    assert!(response["work"]["used"].as_u64().unwrap() < 5_000);
    assert_eq!(response["work"]["refunded"], 0);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn numerical_step_requests_keep_tolerance_evidence_and_refused_artifacts_separate() {
    let dir = std::env::temp_dir().join(format!("catallax-numerical-step-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let problem = json!({"format":"catallax-numerical-step/1","recipe":recipe(),
        "tolerance_mm":"1/10000000"});
    let mut extra = problem.clone();
    extra["precision"] = json!(17);
    let mut following: Vec<_> = ["0", "-1", "garbage"]
        .into_iter()
        .map(|tolerance| {
            let mut value = problem.clone();
            value["tolerance_mm"] = json!(tolerance);
            ("recipe", value, 20_000_000)
        })
        .collect();
    following.extend([
        ("recipe", extra, 20_000_000),
        ("compare", problem.clone(), 20_000_000),
        ("recipe", problem.clone(), 0),
        (
            "recipe",
            json!({"format":"catallax-step/1","recipe":recipe()}),
            20_000_000,
        ),
        ("recipe", problem.clone(), 20_000_000),
    ]);
    let requests: Vec<_> = std::iter::once(("recipe", problem, 20_000_000))
        .chain(following)
        .collect();
    let mut child = bin_command!("catallax-verify")
        .arg("stream")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    let input_dir = dir.clone();
    let writer = std::thread::spawn(move || {
        for (i, (source, problem, limit)) in requests.into_iter().enumerate() {
            let out = input_dir.join(i.to_string());
            fs::create_dir_all(&out).unwrap();
            fs::write(out.join("answer.step"), b"STALE").unwrap();
            writeln!(
                input,
                "{}",
                json!({"format":"catallax-request/1","source":source,
            "problem":problem,"max_work":limit,"out":out})
            )
            .unwrap();
        }
        drop(input);
    });
    let output = child.wait_with_output().unwrap();
    writer.join().unwrap();
    assert!(output.status.success());
    let rows: Vec<Value> = String::from_utf8(output.stdout)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect();
    assert_eq!(rows.len(), 9);
    for i in [0, 8] {
        let row = &rows[i];
        let manifest = &row["manifest"];
        assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
        assert_eq!(manifest["status"], "answered");
        assert_eq!(manifest["proof"], "numerical");
        assert_eq!(manifest["exact"], false);
        assert_eq!(manifest["category"], "approximate");
        assert!(
            !manifest["numerical"]
                .as_object()
                .unwrap()
                .contains_key("admission")
        );
        assert_eq!(manifest["result"]["faces"], 9);
        let source = &manifest["numerical"]["source"];
        assert_eq!(source["tolerance_mm"], "1/10000000");
        assert!(!source["checks"].as_array().unwrap().is_empty());
        assert_written_record(&manifest["numerical"], "1/10000000");
        assert_eq!(manifest["step"]["complete_body_bound"], "unestablished");
        assert_eq!(manifest["step"]["seams"], "required");
        let work = row["work"]["used"].as_u64().unwrap();
        assert_eq!(
            manifest["work_stages"]
                .as_object()
                .unwrap()
                .values()
                .map(|v| v.as_u64().unwrap())
                .sum::<u64>(),
            work
        );
        assert!(work < 20_000_000);
        let file = fs::read(dir.join(i.to_string()).join("answer.step")).unwrap();
        assert!(
            file.windows(b"numerical approximate".len())
                .any(|s| s == b"numerical approximate")
        );
        assert!(catallax_step::check_seams(&file).is_ok());
        let saved: Value = serde_json::from_slice(
            &fs::read(dir.join(i.to_string()).join("manifest.json")).unwrap(),
        )
        .unwrap();
        assert_eq!(saved, *manifest);
    }
    for (i, row) in rows.iter().enumerate().take(7).skip(1) {
        assert!(!dir.join(i.to_string()).join("answer.step").exists());
        assert!(row["manifest"]["step"].is_null());
        assert!(row["manifest"]["numerical"].is_null());
        assert_eq!(row["manifest"]["exact"], false);
        if i <= 5 {
            assert_eq!(row["manifest"]["status"], "invalid-question");
            assert_eq!(
                row["manifest"]["refusal"]["code"],
                "cli.numerical-step-wrapper"
            );
            assert_eq!(row["work"]["used"], 0);
        }
    }
    assert_eq!(
        rows[6]["manifest"]["format"],
        "catallax-numerical-manifest/1"
    );
    assert_eq!(
        rows[6]["manifest"]["refusal"]["code"],
        "numbers.operation-budget"
    );
    let ordinary = &rows[7];
    let manifest = &ordinary["manifest"];
    assert_eq!(manifest["format"], "catallax-manifest/5");
    assert_eq!(manifest["status"], "answered");
    assert!(manifest["refusal"].is_null());
    assert_eq!(manifest["exact"], false);
    assert_eq!(manifest["result"]["faces"], 9);
    assert!(manifest["numerical"].is_null());
    assert_eq!(manifest["marks"].as_array().unwrap().len(), 1);
    assert_eq!(manifest["marks"][0]["code"], "step.numerical-approximate");
    let step = &manifest["step"];
    assert_eq!(step["proof"], "numerical");
    assert_eq!(step["category"], "approximate");
    assert_eq!(step["approximate"], true);
    // Rule T2's cap for own fitted geometry, the embedded body's class cap.
    assert_eq!(step["tolerance_mm"], "1/100000");
    assert_eq!(step["complete_body_bound"], "unestablished");
    assert_eq!(step["seams"], "required");
    let source = &step["numerical"]["source"];
    assert_eq!(source["tolerance_mm"], "1/100000");
    assert!(!source["checks"].as_array().unwrap().is_empty());
    assert_written_record(&step["numerical"], "1/100000");
    assert_eq!(ordinary["work"]["limit"], 20_000_000);
    assert_eq!(ordinary["work"]["exhausted"], false);
    assert!(ordinary["work"]["used"].as_u64().unwrap() < 20_000_000);
    let file = fs::read(dir.join("7/answer.step")).unwrap();
    assert!(file.starts_with(b"ISO-10303-21;"));
    assert_eq!(step["sha256"], format!("{:x}", Sha256::digest(&file)));
    assert!(catallax_step::check_seams(&file).is_ok());
    let saved: Value =
        serde_json::from_slice(&fs::read(dir.join("7/manifest.json")).unwrap()).unwrap();
    assert_eq!(saved, *manifest);
    assert_eq!(rows[0]["manifest"], rows[8]["manifest"]);
    assert_eq!(rows[0]["work"], rows[8]["work"]);
    assert_eq!(
        fs::read(dir.join("0/answer.step")).unwrap(),
        fs::read(dir.join("8/answer.step")).unwrap()
    );
    let mut portable: Value =
        serde_json::from_slice(&fs::read(dir.join("0/question.json")).unwrap()).unwrap();
    portable["max_work"] = json!(rows[0]["work"]["used"].as_u64().unwrap() - 1);
    let question = dir.join("late-budget.json");
    fs::write(&question, serde_json::to_vec(&portable).unwrap()).unwrap();
    let late = dir.join("late-budget");
    let output = bin_command!("catallax-verify")
        .arg("replay")
        .arg(&question)
        .arg("--out")
        .arg(&late)
        .output()
        .unwrap();
    assert!(output.status.success());
    let row: Value = serde_json::from_slice(&output.stdout).unwrap();
    assert_eq!(row["manifest"]["format"], "catallax-numerical-manifest/1");
    assert_eq!(
        row["manifest"]["refusal"]["code"],
        "numbers.operation-budget"
    );
    assert_eq!(
        row["operation_log"]["operations"]
            .as_array()
            .unwrap()
            .last()
            .unwrap()["operation"],
        "numerical-step-reread"
    );
    assert!(!late.join("answer.step").exists());
    for (request, expected_step) in [("0/question.json", None), ("7/question.json", Some(file))] {
        let broken = dir.join("broken-metadata");
        fs::create_dir_all(broken.join("operations.json")).unwrap();
        let output = bin_command!("catallax-verify")
            .arg("replay")
            .arg(dir.join(request))
            .arg("--out")
            .arg(&broken)
            .output()
            .unwrap();
        assert!(!output.status.success());
        assert!(output.stdout.is_empty());
        let written = fs::read(broken.join("answer.step"));
        match expected_step {
            Some(file) => assert_eq!(written.unwrap(), file),
            None => assert_eq!(written.unwrap_err().kind(), std::io::ErrorKind::NotFound),
        }
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn skew_collar_numerical_request_exports_the_actual_hole_with_step_trace_spans() {
    let proof = std::env::var_os("CATALLAX_SKEW_CLI_PROOF");
    let dir = proof.as_ref().map_or_else(
        || std::env::temp_dir().join(format!("catallax-skew-hole-{}", std::process::id())),
        std::path::PathBuf::from,
    );
    fs::create_dir_all(&dir).unwrap();
    let mut recipe: Value =
        serde_json::from_str(include_str!("../../../parts/P2-collar.json")).unwrap();
    recipe["steps"].as_array_mut().unwrap().push(json!({
        "id":"hole","op":"hole","target":"collar","diameter":"2","depth":"through","tip":"flat",
        "at":[{"id":"radial-0","point":["21/2","12","0"],"direction":["1","-1","1"]}]
    }));
    recipe["result"] = json!("hole");
    let request = json!({"format":"catallax-request/1","source":"recipe",
        "problem":{"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"1e-7"},
        "max_work":20_000_000,"out":dir});
    let mut child = bin_command!("catallax-verify")
        .arg("stream")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    writeln!(child.stdin.take().unwrap(), "{request}").unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let row: Value = serde_json::from_slice(&output.stdout).unwrap();
    let manifest = &row["manifest"];
    assert_eq!(manifest["status"], "answered", "{row}");
    assert_eq!(manifest["proof"], "numerical");
    assert_eq!(manifest["exact"], false);
    assert_eq!(manifest["category"], "approximate");
    assert_eq!(manifest["result"]["faces"], 23);
    assert!(
        !manifest["numerical"]
            .as_object()
            .unwrap()
            .contains_key("admission")
    );
    assert_eq!(manifest["step"]["tolerance_mm"], "1/10000000");
    assert!(row["work"]["used"].as_u64().unwrap() < 20_000_000);
    assert_eq!(
        manifest["work_stages"]
            .as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum::<u64>(),
        row["work"]["used"].as_u64().unwrap()
    );
    let operations = row["operation_log"]["operations"].as_array().unwrap();
    for required in ["hole", "numerical-step", "numerical-step-reread"] {
        assert!(
            operations
                .iter()
                .any(|operation| operation["operation"] == required),
            "{required}"
        );
    }
    let file = fs::read(dir.join("answer.step")).unwrap();
    assert!(catallax_step::check_seams(&file).is_ok());
    fs::write(
        dir.join("test-response.json"),
        serde_json::to_vec_pretty(&row).unwrap(),
    )
    .unwrap();
    if proof.is_none() {
        fs::remove_dir_all(dir).unwrap();
    }
}

fn numerical_hole_review_request(recipe: Value, label: &str) -> (Value, std::path::PathBuf, bool) {
    let proof = std::env::var_os("CATALLAX_SKEW_REVIEW_PROOF");
    let root = proof.as_ref().map_or_else(
        || std::env::temp_dir().join(format!("catallax-hole-review-{}", std::process::id())),
        std::path::PathBuf::from,
    );
    let dir = root.join(label);
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("answer.step"), b"STALE").unwrap();
    let request = json!({"format":"catallax-request/1","source":"recipe","problem":{"format":"catallax-numerical-step/1","recipe":recipe,"tolerance_mm":"1e-7"},"max_work":20_000_000,"out":dir});
    let mut child = bin_command!("catallax-verify")
        .arg("stream")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    writeln!(child.stdin.take().unwrap(), "{request}").unwrap();
    let output = child.wait_with_output().unwrap();
    assert!(output.status.success());
    let row = serde_json::from_slice(&output.stdout).unwrap();
    fs::write(dir.join("test-response.json"), &output.stdout).unwrap();
    (row, dir, proof.is_none())
}
#[test]
fn numerical_hole_refuses_a_field_envelope() {
    let mut recipe: Value =
        serde_json::from_str(include_str!("../../../parts/P2-collar.json")).unwrap();
    let steps = recipe["steps"].as_array_mut().unwrap();
    steps.push(json!({"id":"infill","op":"lattice","region":"collar","cell":"cubic","size":"2","frame":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"radius":{"constant":"0.3"}}));
    steps.push(json!({"id":"hole","op":"hole","target":"infill","diameter":"2","depth":"through","tip":"flat","at":[{"id":"radial-0","point":["21/2","12","0"],"direction":["1","-1","1"]}]}));
    recipe["result"] = json!("hole");
    let (row, dir, temporary) = numerical_hole_review_request(recipe, "field-envelope");
    assert_eq!(row["manifest"]["status"], "refused", "{row}");
    assert_eq!(row["manifest"]["refusal"]["code"], "field.stand-in-export");
    assert!(!dir.join("answer.step").exists());
    if temporary {
        fs::remove_dir_all(dir).unwrap();
    }
}
#[test]
fn numerical_hole_fallback_reuses_the_prefix() {
    let recipe = json!({"format":"catallax-recipe/3","name":"unsupported collar continuation stock","steps":[
        {"id":"stock","op":"block","size":["8","8","6"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
        {"id":"hole","op":"hole","target":"stock","diameter":"2","depth":"through","tip":"flat","at":[{"id":"miss","point":["20","20","6"],"direction":["0","0","-1"]}]}
    ],"result":"hole"});
    let (row, dir, temporary) = numerical_hole_review_request(recipe.clone(), "unsupported-stock");
    assert_eq!(row["manifest"]["status"], "answered", "{row}");
    assert_eq!(row["manifest"]["result"]["faces"], 6);
    let operations = row["operation_log"]["operations"].as_array().unwrap();
    assert_eq!(
        operations
            .iter()
            .filter(|operation| operation["operation"] == "block")
            .count(),
        1,
        "{operations:?}"
    );
    assert!(dir.join("answer.step").exists());
    let mut stock = recipe.clone();
    stock["steps"].as_array_mut().unwrap().pop();
    stock["result"] = json!("stock");
    let attached_dir = dir.join("unused-attachment");
    let stock_answer = answer_recipe(stock, &attached_dir, 20_000_000);
    assert_eq!(stock_answer["manifest"]["status"], "answered");
    let source = fs::read_to_string(attached_dir.join("answer.step")).unwrap();
    let hash = format!("{:x}", Sha256::digest(source.as_bytes()));
    let attached = answer_recipe(
        json!({"format":"catallax-numerical-step/1","tolerance_mm":"1e-7",
            "recipe":{"format":"catallax-import-recipe/1","recipe":recipe,"files":{(hash):source}}}),
        &attached_dir,
        50_000,
    );
    assert_eq!(attached["manifest"]["status"], "answered", "{attached}");
    assert_eq!(attached["manifest"]["result"]["faces"], 6);
    assert!(
        catallax_step::check_seams(&fs::read(attached_dir.join("answer.step")).unwrap()).is_ok()
    );
    if temporary {
        fs::remove_dir_all(dir).unwrap();
    }
}

/// Check once (roadmap item 3.0A step 5): the manifest holds what the file
/// records of its own values, the body's largest entity tolerance plus the
/// rounding error of the written numbers, and no second set of samples.
fn assert_written_record(numerical: &Value, cap: &str) {
    use catallax_numbers::Rational;
    assert!(numerical["emitted"].is_null());
    let written = &numerical["written"];
    let read = |field: &str| Rational::parse(written[field].as_str().unwrap()).unwrap();
    let (recorded, rounding) = (read("recorded_tolerance_mm"), read("rounding_error_mm"));
    assert!(rounding < Rational::parse("1e-9").unwrap(), "{rounding}");
    assert!(recorded > rounding, "{recorded}");
    // The record is within the body's cap plus the rounding error, with the
    // last written digit rounded up.
    let cap = Rational::parse(cap).unwrap();
    assert!(
        recorded <= (&cap + &rounding) * Rational::parse("1.000000000000001").unwrap(),
        "{recorded}"
    );
    for field in [
        "length_mm",
        "direction",
        "parameter",
        "weight",
        "line_magnitude",
    ] {
        assert!(written["largest_errors"][field].is_string(), "{field}");
    }
    assert!(written["levers"]["reach_mm"].as_f64().unwrap() > 0.0);
}

/// A fitted answer names the angles it does not build as asked, like an exact
/// one. The skew hole makes the answer fitted; the post beside it is sloped.
#[test]
fn a_fitted_answer_states_the_angles_it_does_not_build_as_asked() {
    let dir = std::env::temp_dir().join(format!("catallax-verify-angles-{}", std::process::id()));
    let mut recipe = collar_with_skew_hole("2");
    let steps = recipe["steps"].as_array_mut().unwrap();
    let before = steps.len() - 1;
    steps.splice(
        before..before,
        [
            json!({"id":"foot","op":"sketch",
                "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
                "loops":[[{"kind":"circle","id":"c","centre":["0","0"],"radius":"6"}]]}),
            json!({"id":"post","op":"extrude_tapered","profile":"foot","distance":"4","angle":"3"}),
        ],
    );
    let manifest = answer_recipe(recipe, &dir, 100_000_000)["manifest"].clone();
    std::fs::remove_dir_all(&dir).unwrap();
    assert_eq!(manifest["format"], "catallax-numerical-manifest/1");
    assert_eq!(manifest["status"], "answered", "{manifest}");
    assert_eq!(manifest["built_angles"][0]["step"], "post", "{manifest}");
    assert_eq!(manifest["built_angles"][0]["asked_degrees"], "3");
}
