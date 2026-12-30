"""Turn a checkout's guard_probe into a probe that builds recipes from a cage."""
import sys
from pathlib import Path

folder = Path("crates/catallax-features/examples")
text = (folder / "guard_probe.rs").read_text()
text = text[: text.index("fn main() {")]
head = "EvaluationOutcome::Model" in text
model_arm = """
        Ok(EvaluationOutcome::Model(done)) => {
            let dec = &mut Decider::default();
            let options = PreviewOptions {
                chord_tolerance: chord.clone(),
                angular_deviation: None,
                max_vertices: 1_000_000,
            };
            let mesh = with_operation_budget(LOOK, || {
                catallax_mesh::preview_body(done.model(), done.body(), &options, dec)
                    .map(|m| drawn(m, |f| format!("{f:?}")))
            })
            .0
            .map_err(|e| e.code.to_owned());
            let weight = with_operation_budget(LOOK, || {
                catallax_measure::weigh::weigh_body(done.model(), done.body(), WITHIN, &mut Decider::default())
            })
            .0
            .map(|w| (w.volume.value, w.volume.error))
            .map_err(|e| e.code.to_owned());
            let file = with_operation_budget(LOOK, || done.publish(&mut Decider::default()))
                .0
                .map(|p| p.bytes)
                .map_err(|e| e.code.to_owned());
            own(mesh, weight, file, chord, &keep)
        }
""" if head else ""
tail = """
fn own(
    mesh: Result<Drawn, String>,
    weight: Result<(f64, f64), String>,
    file: Result<Vec<u8>, String>,
    chord: &Rational,
    keep: &Path,
) -> Value {
    let seen = mesh.as_ref().ok().map(measured);
    let closed = match (&mesh, seen) {
        (Err(_), _) => "refused",
        (_, Some((_, _, false))) => "open",
        _ => "closed",
    };
    let answer = Answer {
        exact: false,
        solids: 1,
        others: 0,
        volume: weight.as_ref().ok().map(|w| w.0),
        within: weight.as_ref().map_or(0.0, |w| w.1),
        closed,
        area: seen.map_or(0.0, |s| s.1),
    };
    let mut map = answer.json();
    if let Err(code) = &weight {
        map.insert("weigh".into(), code.clone().into());
    }
    if let Err(code) = &mesh {
        map.insert("draw".into(), code.clone().into());
    }
    map.insert("drawn_volume".into(), seen.map(|s| s.0).into());
    let files = file.map(|f| vec![f]);
    if let Ok(files) = &files {
        let name = format!("{}.0.step", keep.display());
        std::fs::write(&name, &files[0]).expect("the saved file");
        map.insert("files".into(), vec![name].into());
    }
    map.insert("reopen".into(), reopened(files, &answer, chord).into());
    Value::Object(map)
}

fn formed(name: &str, steps: &[Value], saves: &Path, chord: &Rational) -> Value {
    let last = steps.last().expect("a step")["id"].clone();
    let text = json!({"format": catallax_recipe::FORMAT_V6, "name": "part", "steps": steps, "result": last});
    let recipe = match Recipe::parse(&text.to_string()) {
        Ok(recipe) => recipe,
        Err(error) => return refused(&format!("recipe: {error}")),
    };
    let keep = saves.join(name);
    let (built, work) = with_operation_budget(STEP, || {
        catallax_features::evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), &mut Decider::default())
    });
    let mut found = match &built {
        Ok(EvaluationOutcome::Exact(done)) => {
            let done = done.built();
            result(
                &[Body {
                    view: BodyView::Certified { model: &done.model, body: done.result },
                    solid: true,
                    of: None,
                }],
                None,
                chord,
                &keep,
            )
        }
        Ok(EvaluationOutcome::Numerical(done)) => {
            let mesh = draw(&BodyView::Numerical(done.body()), chord);
            let weight = with_operation_budget(LOOK, || weigh_numerical(done.body(), WITHIN, &mut Decider::default()))
                .0
                .map(|w| (w.volume.value, w.volume.error))
                .map_err(|e| e.code.to_owned());
            let file = with_operation_budget(LOOK, || {
                write_fitted(done.body(), None, &mut Decider::default())
            })
            .0
            .map(|f| f.bytes)
            .map_err(|e| e.code.to_owned());
            own(mesh, weight, file, chord, &keep)
        }
""" + model_arm + """
        Ok(EvaluationOutcome::Tolerant(done)) => result(
            &bodies(done.opened()),
            done.step_bytes().map(<[u8]>::to_vec),
            chord,
            &keep,
        ),
        Err(catallax_features::BuildError::Geometry { refusal, .. }) => refused(refusal.code),
        Err(catallax_features::BuildError::Recipe(_)) => refused("recipe"),
    };
    found["work"] = work.used.into();
    found
}

fn main() {
    let path = std::env::args().nth(1).expect("a job file");
    let job: Value = serde_json::from_slice(&std::fs::read(path).expect("the job")).expect("JSON");
    let saves = PathBuf::from(job["saves"].as_str().unwrap_or("."));
    let chord = Rational::parse(job["chord"].as_str().expect("chord")).expect("a chord");
    for (name, steps) in job["recipes"].as_object().expect("recipes") {
        let found = run(|| formed(name, steps.as_array().expect("steps"), &saves, &chord));
        println!("{}", json!({"step": name, "answer": found}));
    }
}
"""
(folder / "form_probe.rs").write_text("#![allow(dead_code, unused_imports)]\n" + text + tail)
print("form_probe", "head" if head else "main")
