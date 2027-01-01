//! Temporary probe for exact too-thick cases.
use catallax_features::{BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate, evaluate_outcome_with_opened};
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_shapes::Surface;
use serde_json::{Value, json};

fn recipe(steps: Value) -> Recipe {
    let id = steps.as_array().unwrap().last().unwrap()["id"].clone();
    let v = json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": steps, "result": id});
    Recipe::parse(&v.to_string()).unwrap()
}
fn show_exact(name: &str, r: &Recipe) {
    let out = evaluate(r, &mut Decider::default());
    match out {
        Ok(b) => {
            let body=&b.model.body(b.result);
            println!("EXACT {name}: ok kind={:?} lumps={} faces={}", body.kind, body.lumps.len(), b.model.faces_of_body(b.result).len());
        }
        Err(BuildError::Geometry{refusal,..}) => println!("EXACT {name}: refused {} | {}", refusal.code, refusal.detail),
        Err(BuildError::Recipe(e)) => println!("EXACT {name}: recipe {e}"),
    }
}
fn show_outcome(name: &str, r: &Recipe) {
    let out = evaluate_outcome_with_opened(r, None, &ImportFiles::new(), &OpenedFiles::new(), &mut Decider::default());
    match out {
        Ok(EvaluationOutcome::Exact(cp)) => {
            let done=cp.built(); let body=&done.model.body(done.result);
            println!("OUTCOME {name}: Exact kind={:?} faces={}", body.kind, done.model.faces_of_body(done.result).len());
        }
        Ok(EvaluationOutcome::Tolerant(t)) => {
            let w = weigh_opened(t.opened(), 0, 1e-9, &mut Decider::default()).map(|(w, _)| w.volume.value);
            println!("OUTCOME {name}: Tolerant bodies={} vol={:?} tol={:?}", t.opened().bodies().len(), w, t.tolerance_mm());
        }
        Ok(EvaluationOutcome::Model(m)) => println!("OUTCOME {name}: Model faces={}", m.model().faces_of_body(m.body()).len()),
        Err(BuildError::Geometry{refusal,..}) => {
            let causes: Vec<_> = refusal.causes().iter().map(|c| c.code).collect();
            println!("OUTCOME {name}: refused {} causes={:?} | {}", refusal.code, causes, refusal.detail);
        }
        Err(BuildError::Recipe(e)) => println!("OUTCOME {name}: recipe {e}"),
    }
}

#[test]
fn probe_current_behavior() {
    let cases: &[(&str, &str)] = &[
        ("thick-block-shell-above", r#"[{"id":"base","op":"block","size":["40","30","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"op","op":"shell","body":"base","thickness":"10.5"}]"#),
        ("thick-cylinder-shrink-above", r#"[{"id":"base","op":"cylinder","radius":"12","height":"40","pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"op","op":"offset","body":"base","distance":"-12"}]"#),
        ("thick-sphere-shell-above", r#"[{"id":"base","op":"sphere","radius":"18","pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"op","op":"shell","body":"base","thickness":"18.9"}]"#),
        ("thick-cone-shell-near", r#"[{"id":"base","op":"cone","base_radius":"2","top_radius":"14","height":"40","pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"op","op":"shell","body":"base","thickness":"13.3"}]"#),
        ("thick-cone-shrink-above", r#"[{"id":"base","op":"cone","base_radius":"2","top_radius":"14","height":"40","pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"op","op":"offset","body":"base","distance":"-10.795476"}]"#),
        ("thick-pocket-rounds-shell-near", r#"[{"id":"base","op":"block","size":["40","30","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"tool","op":"block","size":["20","14","10"],"pose":{"rotation":["1","0","0","0"],"translation":["10","8","12"]}},{"id":"pocket","op":"boolean","kind":"subtract","target":"base","tool":"tool"},{"id":"round","op":"fillet","body":"pocket","radius":"2","edges":[{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_max"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]}]},{"id":"op","op":"shell","body":"round","thickness":"7.03833"}]"#),
        ("thick-drafted-walls-shell-above", r#"[{"id":"base","op":"block","size":["40","28","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"drafted","op":"draft","body":"base","faces":[{"face":{"step":"base","role":{"side":{"segment":"x_max"}}}},{"face":{"step":"base","role":{"side":{"segment":"x_min"}}}},{"face":{"step":"base","role":{"side":{"segment":"y_max"}}}},{"face":{"step":"base","role":{"side":{"segment":"y_min"}}}}],"pull":["0","0","1"],"neutral":{"point":["0","0","0"],"normal":["0","0","1"]},"angle":"2"},{"id":"op","op":"shell","body":"drafted","thickness":"10.5"}]"#),
    ];
    for (name, text) in cases {
        let steps: Value = serde_json::from_str(text).unwrap();
        let r = recipe(steps);
        show_exact(name, &r);
        show_outcome(name, &r);
    }

    let mut base_steps: Value = serde_json::from_str(r#"[{"id":"base","op":"block","size":["40","30","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"tool","op":"block","size":["20","14","10"],"pose":{"rotation":["1","0","0","0"],"translation":["10","8","12"]}},{"id":"pocket","op":"boolean","kind":"subtract","target":"base","tool":"tool"},{"id":"round","op":"fillet","body":"pocket","radius":"2","edges":[{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_max"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]}]}]"#).unwrap();
    let v = json!({"format": catallax_recipe::FORMAT, "name": "base", "steps": base_steps, "result": "round"});
    let r = Recipe::parse(&v.to_string()).unwrap();
    match evaluate(&r, &mut Decider::default()) {
        Ok(b) => {
            let mut kinds = std::collections::BTreeMap::new();
            for f in b.model.faces_of_body(b.result) {
                let k = match b.model.geom().surface(b.model.face(f).surface) {
                    Surface::Plane(_) => "Plane", Surface::Cylinder(_) => "Cylinder", Surface::Sphere(_) => "Sphere", Surface::Cone(_) => "Cone", Surface::Torus(_) => "Torus", _ => "Other"
                };
                *kinds.entry(k).or_insert(0) += 1;
            }
            println!("POCKET BASE exact faces={} kinds={:?}", b.model.faces_of_body(b.result).len(), kinds);
        }
        Err(BuildError::Geometry{refusal,..}) => println!("POCKET BASE exact refused {} | {}", refusal.code, refusal.detail),
        Err(BuildError::Recipe(e)) => println!("POCKET BASE recipe {e}"),
    }

    // Direct tolerant shell/offset on the exact pocket-rounds base.
    let base_v: Value = serde_json::from_str(r#"[{"id":"base","op":"block","size":["40","30","20"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},{"id":"tool","op":"block","size":["20","14","10"],"pose":{"rotation":["1","0","0","0"],"translation":["10","8","12"]}},{"id":"pocket","op":"boolean","kind":"subtract","target":"base","tool":"tool"},{"id":"round","op":"fillet","body":"pocket","radius":"2","edges":[{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"x_max"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":"start"},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_min"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_max"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]},{"between":[{"step":"tool","role":{"side":{"segment":"x_min"}}},{"step":"tool","role":{"side":{"segment":"y_max"}}}]}]}]"#).unwrap();
    let mut rv = json!({"format": catallax_recipe::FORMAT, "name": "base", "steps": base_v, "result": "round"});
    let _ = &mut rv;
    let base_recipe = Recipe::parse(&rv.to_string()).unwrap();
    let base = evaluate(&base_recipe, &mut Decider::default()).unwrap();
    let mut dec = Decider::default();
    let solid = EditSolid::of_model(&base.model, base.result, &mut dec).unwrap();
    let step = StepId::new("op").unwrap();
    match solid.shell(&[], 7.03833, &step, &mut dec) {
        Ok(r) => {
            let (m, b) = r.to_model(&mut Decider::default()).unwrap();
            let vol = catallax_measure::mass_properties(&m, b, &Default::default(), &mut Decider::default())
                .ok().map(|a| (a.value.volume.lo.to_f64_nearest(), a.value.volume.hi.to_f64_nearest()));
            println!("TOLERANT SHELL 7.03833: ok faces={} vol={:?}", m.faces_of_body(b).len(), vol);
        }
        Err(e) => println!("TOLERANT SHELL 7.03833: refused {} | {}", e.code, e.detail),
    }
    match solid.offset(-7.03833, &step, &mut dec) {
        Ok(r) => {
            let (m, b) = r.to_model(&mut Decider::default()).unwrap();
            let vol = catallax_measure::mass_properties(&m, b, &Default::default(), &mut Decider::default())
                .ok().map(|a| (a.value.volume.lo.to_f64_nearest(), a.value.volume.hi.to_f64_nearest()));
            println!("TOLERANT OFFSET -7.03833: ok faces={} vol={:?}", m.faces_of_body(b).len(), vol);
        }
        Err(e) => println!("TOLERANT OFFSET -7.03833: refused {} | {}", e.code, e.detail),
    }
    match solid.offset(-7.245, &step, &mut dec) {
        Ok(r) => {
            let (m, b) = r.to_model(&mut Decider::default()).unwrap();
            let vol = catallax_measure::mass_properties(&m, b, &Default::default(), &mut Decider::default())
                .ok().map(|a| (a.value.volume.lo.to_f64_nearest(), a.value.volume.hi.to_f64_nearest()));
            println!("TOLERANT OFFSET -7.245: ok faces={} vol={:?}", m.faces_of_body(b).len(), vol);
        }
        Err(e) => println!("TOLERANT OFFSET -7.245: refused {} | {}", e.code, e.detail),
    }
}
