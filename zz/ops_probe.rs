//! Scratch probe: runs each job of a jobs file as a recipe on an opened STEP
//! part, as the 422-file counting tools of the earlier round did. Not shipped.
//!
//! usage: ops_probe FILE.step JOBS.json OUT_DIR > rows.jsonl
use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened};
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Faces the display leaves out and mesh edges that no second triangle closes.
fn drawn(result: &catallax_features::TolerantEvaluation) -> (usize, usize) {
    let opened = result.opened();
    let (mut omitted, mut open) = (0, 0);
    for i in 0..opened.bodies().len() {
        let Some(BodyView::Tolerant { import, body }) = opened.body(i) else {
            continue;
        };
        let Ok(mesh) = catallax_mesh::preview::preview_tolerant_body(
            import,
            body,
            &Default::default(),
            &mut Decider::default(),
        ) else {
            omitted += 1_000_000;
            continue;
        };
        omitted += mesh.omitted.len();
        for o in mesh.omitted.iter().take(6) { eprintln!("OMIT {}: {}", o.reason().code, o.reason().detail); }
        let mut ids = BTreeMap::new();
        let weld: Vec<usize> = mesh
            .positions
            .iter()
            .map(|p| {
                let next = ids.len();
                *ids.entry(p.map(|x| (x * 1e7).round() as i64)).or_insert(next)
            })
            .collect();
        let mut uses: BTreeMap<[usize; 2], i32> = BTreeMap::new();
        for t in &mesh.triangles {
            let [a, b, c] = t.vertices.map(|v| weld[v]);
            if a == b || b == c || a == c {
                continue;
            }
            for (x, y) in [(a, b), (b, c), (c, a)] {
                let (key, way) = if x < y { ([x, y], 1) } else { ([y, x], -1) };
                *uses.entry(key).or_insert(0) += way;
            }
        }
        open += uses.values().filter(|sum| **sum != 0).count();
    }
    (omitted, open)
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&args[1]).unwrap();
    let jobs: Value = serde_json::from_str(&std::fs::read_to_string(&args[2]).unwrap()).unwrap();
    let out = &args[3];
    let mesh = args.get(4).is_some_and(|flag| flag == "mesh");
    let id = jobs["id"].as_str().unwrap().to_string();
    let sha256 = catallax_import::sha256_hex(&bytes);
    let started = std::time::Instant::now();
    let opened = match open_step(
        &bytes,
        &sha256,
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    ) {
        Ok(opened) => Arc::new(opened),
        Err(error) => {
            println!("{}", json!({"id": id, "unopened": format!("{error:?}")}));
            return;
        }
    };
    println!("{}", json!({"id": id, "open_s": started.elapsed().as_secs_f64()}));
    for job in jobs["jobs"].as_array().unwrap() {
        let name = job["name"].as_str().unwrap();
        let mut steps = vec![json!({
            "id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": sha256},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
        })];
        let mut rows = job["steps"].as_array().unwrap().clone();
        // An edge named by a point near it takes its faces' names from the part.
        for row in &mut rows {
            if let Some(near) = row.get("near_edge").cloned() {
                let p: Vec<f64> = near
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|x| x.as_str().unwrap().parse().unwrap())
                    .collect();
                let solid = catallax_import::tolerant::edit::EditSolid::of_opened(
                    &opened,
                    &StepId::new("part").unwrap(),
                    None,
                    &mut Decider::default(),
                );
                let pair = solid.ok().and_then(|s| s.edge_near([p[0], p[1], p[2]]));
                let row = row.as_object_mut().unwrap();
                row.remove("near_edge");
                let Some([a, b]) = pair else {
                    row.insert("edges".into(), json!([]));
                    continue;
                };
                row.insert("edges".into(), json!([{"between": [a, b], "near": near}]));
            }
        }
        steps.extend(rows);
        let result = steps.last().unwrap()["id"].clone();
        let text = json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": steps,
            "result": result})
        .to_string();
        let recipe = match Recipe::parse(&text) {
            Ok(recipe) => recipe,
            Err(error) => {
                println!("{}", json!({"id": id, "job": name, "refused": format!("recipe: {error}")}));
                continue;
            }
        };
        let files = ImportFiles::from([(sha256.clone(), &bytes[..])]);
        let all = OpenedFiles::from([(sha256.clone(), Arc::clone(&opened))]);
        let started = std::time::Instant::now();
        let built = std::panic::catch_unwind(|| {
            with_operation_budget(20_000_000, || {
                evaluate_outcome_with_opened(&recipe, None, &files, &all, &mut Decider::default())
            })
        });
        let s = started.elapsed().as_secs_f64();
        let row = match built {
            Err(_) => json!({"id": id, "job": name, "refused": "panic", "s": s}),
            Ok((Err(error), work)) => {
                json!({"id": id, "job": name, "refused": error.to_string(), "s": s, "work": work.used})
            }
            Ok((Ok(EvaluationOutcome::Tolerant(result)), work)) => {
                if let Some(bytes) = result.step_bytes() {
                    std::fs::write(format!("{out}/{id}.{name}.step"), bytes).unwrap();
                }
                let (omitted, open) = if mesh { drawn(&result) } else { (0, 0) };
                json!({"id": id, "job": name, "kind": "tolerant",
                    "lumps": result.opened().bodies().len(), "s": s,
                    "tol": result.tolerance_mm().to_f64_nearest(),
                    "touches": result.touches().len(), "work": work.used,
                    "omitted": omitted, "open": open})
            }
            Ok((Ok(_), work)) => json!({"id": id, "job": name, "kind": "exact", "s": s, "work": work.used}),
        };
        println!("{row}");
    }
}
