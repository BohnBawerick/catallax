//! Scratch: runs a recipe file and writes what it makes. Not for the branch.
use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use std::sync::Arc;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let recipe = Recipe::parse(&std::fs::read_to_string(&args[0]).unwrap()).unwrap();
    let budget: u64 = args[2].parse().unwrap();
    let bytes: Vec<(String, Vec<u8>)> = args[3..]
        .iter()
        .map(|p| {
            let b = std::fs::read(p).unwrap();
            (catallax_import::sha256_hex(&b), b)
        })
        .collect();
    let mut opened = OpenedFiles::new();
    for (sha, b) in &bytes {
        let step = StepId::new("part").unwrap();
        let got = open_step(b, sha, &step, Default::default(), &mut Decider::default());
        match got {
            Ok(got) => {
                opened.insert(sha.clone(), Arc::new(got));
            }
            Err(error) => {
                println!("{}", serde_json::json!({"open": format!("{error:?}")}));
                return;
            }
        }
    }
    let files: ImportFiles = bytes.iter().map(|(s, b)| (s.clone(), &b[..])).collect();
    if let (Ok(mode), Some((sha, _))) = (std::env::var("DIRECT"), bytes.first()) {
        use catallax_import::tolerant::edit::EditSolid;
        use catallax_recipe::Operation;
        let mut dec = Decider::default();
        let start = std::time::Instant::now();
        let part = StepId::new("cut").unwrap();
        let solid = EditSolid::of_opened(&opened[sha], &part, None, &mut dec).unwrap();
        let last = recipe.steps.last().unwrap();
        let (built, work) = with_operation_budget(budget, || match &last.op {
            Operation::Shell { open, thickness, .. } => {
                solid.shell(open, thickness.value().to_f64_nearest(), &last.id, &mut dec)
            }
            Operation::Offset { distance, .. } => {
                solid.offset(distance.value().to_f64_nearest(), &last.id, &mut dec)
            }
            _ => panic!("{mode}"),
        });
        let secs = start.elapsed().as_secs_f64();
        let line = match built.and_then(|b| b.publish(&mut dec)) {
            Ok(done) => {
                std::fs::write(&args[1], &done.bytes).unwrap();
                serde_json::json!({"ok": true, "secs": secs, "work": work.used,
                    "tol": done.tolerance_mm.to_f64_nearest(), "touches": done.touches.len(),
                    "faces": done.origins.len()})
            }
            Err(error) => serde_json::json!({"ok": false, "secs": secs, "work": work.used,
                "error": format!("{error:?}").chars().take(600).collect::<String>()}),
        };
        println!("{line}");
        return;
    }
    let start = std::time::Instant::now();
    let (built, work) = with_operation_budget(budget, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    });
    let secs = start.elapsed().as_secs_f64();
    let line = match built {
        Ok(EvaluationOutcome::Tolerant(done)) => {
            if let Some(b) = done.step_bytes() {
                std::fs::write(&args[1], b).unwrap();
            }
            serde_json::json!({"ok": true, "secs": secs, "work": work.used,
                "tol": done.tolerance_mm().to_f64_nearest(), "touches": done.touches().len(),
                "faces": done.face_origins().len()})
        }
        Ok(EvaluationOutcome::Exact(_)) => serde_json::json!({"ok": "exact", "secs": secs, "work": work.used}),
        Ok(EvaluationOutcome::Numerical(done)) => {
            use catallax_import::tolerant::edit::EditSolid;
            let mut dec = Decider::default();
            let names = |_: &str| Vec::new();
            let solid = EditSolid::of_numerical(done.body(), &names, &mut dec).unwrap();
            std::fs::write(&args[1], solid.publish(&mut dec).unwrap().bytes).unwrap();
            serde_json::json!({"ok": "numerical", "secs": secs, "work": work.used})
        }
        Err(error) => serde_json::json!({"ok": false, "secs": secs, "work": work.used,
            "error": format!("{error:?}").chars().take(600).collect::<String>()}),
    };
    println!("{line}");
}
