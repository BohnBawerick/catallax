//! Scratch probe: opens a STEP file, draws it, writes it and opens what was
//! written. Not shipped.
//!
//! usage: open_probe FILE.step ID OUT_DIR > row.jsonl
use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened};
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::sync::Arc;
use std::time::Instant;

fn open(bytes: &[u8]) -> Result<OpenedStep, String> {
    open_step(
        bytes,
        &catallax_import::sha256_hex(bytes),
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .map_err(|error| format!("{error:?}").chars().take(300).collect())
}

fn bodies(opened: &OpenedStep, draw: bool) -> Vec<Value> {
    let mut rows = Vec::new();
    for (i, body) in opened.bodies().iter().enumerate() {
        let mut row = json!({"tier": format!("{:?}", body.tier()), "approximate": body.approximate()});
        if let Some(error) = body.refusal() {
            row["refusal"] = format!("{error:?}").chars().take(200).collect::<String>().into();
        }
        if let Some(BodyView::Tolerant { import, body }) = opened.body(i) {
            if let Some(own) = import.bodies().get(body) {
                row["tol"] = own.definition().maximum_tolerance_mm().to_f64_nearest().into();
            }
            row["warnings"] = import.evidence().warnings.len().into();
            if draw {
                let started = Instant::now();
                let (mesh, work) = with_operation_budget(20_000_000, || {
                    catallax_mesh::preview::preview_tolerant_body(
                        import,
                        body,
                        &Default::default(),
                        &mut Decider::default(),
                    )
                });
                row["draw_s"] = started.elapsed().as_secs_f64().into();
                row["draw_work"] = work.used.into();
                match mesh {
                    Err(error) => row["undrawn"] = format!("{error:?}").chars().take(200).collect::<String>().into(),
                    Ok(mesh) => {
                        let mut volume = 0.0;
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
                            let [a, b, c] = t.vertices.map(|v| mesh.positions[v]);
                            volume += (a[0] * (b[1] * c[2] - b[2] * c[1])
                                + a[1] * (b[2] * c[0] - b[0] * c[2])
                                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                                / 6.0;
                            let [a, b, c] = t.vertices.map(|v| weld[v]);
                            if a == b || b == c || a == c {
                                continue;
                            }
                            for (x, y) in [(a, b), (b, c), (c, a)] {
                                let (key, way) = if x < y { ([x, y], 1) } else { ([y, x], -1) };
                                *uses.entry(key).or_insert(0) += way;
                            }
                        }
                        row["volume"] = volume.into();
                        row["triangles"] = mesh.triangles.len().into();
                        row["omitted"] = mesh.omitted.len().into();
                        row["open"] = uses.values().filter(|sum| **sum != 0).count().into();
                    }
                }
            }
        }
        rows.push(row);
    }
    rows
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&args[1]).unwrap();
    let (id, out) = (&args[2], &args[3]);
    let started = Instant::now();
    let (opened, work) = with_operation_budget(20_000_000, || open(&bytes));
    let mut row = json!({"id": id, "open_s": started.elapsed().as_secs_f64(), "open_work": work.used,
        "ran_out": work.exhausted});
    let opened = match opened {
        Ok(opened) => Arc::new(opened),
        Err(error) => {
            row["unopened"] = error.into();
            println!("{row}");
            return;
        }
    };
    row["bodies"] = bodies(&opened, true).into();
    let sha256 = catallax_import::sha256_hex(&bytes);
    let text = json!({"format": catallax_recipe::FORMAT, "name": "part", "result": "part", "steps": [{
        "id": "part", "op": "import_step", "file": {"name": "part.step", "sha256": sha256},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}]})
    .to_string();
    let recipe = Recipe::parse(&text).unwrap();
    let files = ImportFiles::from([(sha256.clone(), &bytes[..])]);
    let all = OpenedFiles::from([(sha256.clone(), Arc::clone(&opened))]);
    let started = Instant::now();
    let (saved, work) = with_operation_budget(20_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &all, &mut Decider::default())
    });
    row["save_s"] = started.elapsed().as_secs_f64().into();
    row["save_work"] = work.used.into();
    match saved {
        Err(error) => row["unsaved"] = error.to_string().chars().take(300).collect::<String>().into(),
        Ok(EvaluationOutcome::Tolerant(result)) => match result.step_bytes() {
            None => row["unsaved"] = "no file".into(),
            Some(own) => {
                std::fs::write(format!("{out}/{id}.saved.step"), own).unwrap();
                match open(own) {
                    Ok(again) => row["again"] = bodies(&again, false).into(),
                    Err(error) => row["not_again"] = error.into(),
                }
            }
        },
        Ok(_) => row["saved"] = "exact".into(),
    }
    println!("{row}");
}
