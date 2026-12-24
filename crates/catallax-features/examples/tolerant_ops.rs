//! Scratch: runs recipe steps on an opened file and writes the results.
use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened};
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&args[1]).unwrap();
    let jobs: Value = serde_json::from_slice(&std::fs::read(&args[2]).unwrap()).unwrap();
    let out = &args[3];
    let id = jobs["id"].as_str().unwrap().to_owned();
    let sha = catallax_import::sha256_hex(&bytes);
    let step = StepId::new("part").unwrap();
    let t = std::time::Instant::now();
    let read = || open_step(&bytes, &sha, &step, Default::default(), &mut Decider::default());
    let (first, work) = with_operation_budget(1_000_000_000, read);
    let opened = if work.exhausted { read() } else { first };
    let opened = match opened {
        Ok(o) => Arc::new(o),
        Err(e) => {
            println!("{}", json!({"id": id, "open": format!("{e:?}").chars().take(200).collect::<String>()}));
            return;
        }
    };
    let views: Vec<&str> = (0..opened.bodies().len())
        .map(|i| match opened.body(i) {
            Some(BodyView::Certified { .. }) => "certified",
            Some(BodyView::Numerical(_)) => "numerical",
            Some(BodyView::Tolerant { .. }) => "tolerant",
            _ => "none",
        })
        .collect();
    let upgrade: Vec<String> = opened.bodies().iter().filter_map(|b| b.upgrade_refusal()).map(|e| format!("{e:?}").chars().take(160).collect()).collect();
    let mut base = 0.0;
    let mut omitted = 0;
    if let Some(import) = opened.tolerant_admission().filter(|_| std::env::var("BASE").is_ok()) {
        for body in 0..import.bodies().len() {
            let mut dec = Decider::default();
            if let Ok(m) = catallax_mesh::preview::preview_tolerant_body(import, body, &catallax_mesh::preview::PreviewOptions { chord_tolerance: catallax_numbers::Rational::parse("0.002").unwrap(), ..Default::default() }, &mut dec) {
                base += m.triangles.iter().map(|t| { let [a, b, c] = t.vertices.map(|i| m.positions[i as usize]); (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2]) + a[2]*(b[0]*c[1]-b[1]*c[0])) / 6.0 }).sum::<f64>();
                omitted += import.bodies()[body].counts().faces - m.faces.len();
            } else { omitted += 1000; }
        }
    }
    println!("{}", json!({"id": id, "base_mesh": base, "omitted": omitted, "views": views, "upgrade": upgrade, "open_s": t.elapsed().as_secs_f64()}));
    if std::env::var("ROUND").is_ok() {
        let solid = catallax_import::tolerant::edit::EditSolid::of_opened(&opened, &step, None, &mut Decider::default()).unwrap();
        let again = solid.publish(&mut Decider::default()).unwrap();
        std::fs::write("/tmp/round.step", &again.bytes).unwrap();
        let areas = |o: &catallax_import::tolerant::opened::OpenedStep| { let import = o.tolerant_admission().unwrap(); let mut out = Vec::new(); for b in 0..import.bodies().len() {
            let m = catallax_mesh::preview::preview_tolerant_body(import, b, &catallax_mesh::preview::PreviewOptions { chord_tolerance: catallax_numbers::Rational::parse("0.002").unwrap(), ..Default::default() }, &mut Decider::default()).unwrap();
            for f in &m.faces { let a: f64 = m.triangles[f.triangles.clone()].iter().map(|t| { let [a, b, c] = t.vertices.map(|i| m.positions[i]); let u = [b[0]-a[0], b[1]-a[1], b[2]-a[2]]; let v = [c[0]-a[0], c[1]-a[1], c[2]-a[2]]; let x = [u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]]; 0.5 * (x[0]*x[0]+x[1]*x[1]+x[2]*x[2]).sqrt() }).sum(); out.push((f.face.clone(), a, f.triangles.len())); } } out };
        let (a, b) = (areas(&opened), areas(&again.opened));
        for (x, y) in a.iter().zip(&b) { println!("{} {:.4} {} | {} {:.4} {}{}", x.0, x.1, x.2, y.0, y.1, y.2, if (x.1 - y.1).abs() > 1e-2 * x.1 { "  <<<" } else { "" }); }
        return;
    }
    if std::env::var("DEBUG").is_ok() {
        catallax_import::tolerant::edit::EditSolid::of_opened(&opened, &step, None, &mut Decider::default()).unwrap().debug();
    }
    let mut files = ImportFiles::new();
    files.insert(sha.clone(), &bytes);
    let mut known = OpenedFiles::new();
    known.insert(sha.clone(), Arc::clone(&opened));
    let import = json!({"id": "part", "op": "import_step", "file": {"name": "part.step", "sha256": sha}, "pose": {"rotation": ["1","0","0","0"], "translation": ["0","0","0"]}});
    for job in jobs["jobs"].as_array().unwrap() {
        let name = job["name"].as_str().unwrap();
        let mut steps = vec![import.clone()];
        let mut rows = job["steps"].as_array().unwrap().clone();
        // An edge named by a point near it takes its faces' names from the part.
        for row in &mut rows {
            if let Some(near) = row.get("near_edge").cloned() {
                let p: Vec<f64> = near.as_array().unwrap().iter().map(|x| x.as_str().unwrap().parse().unwrap()).collect();
                let solid = catallax_import::tolerant::edit::EditSolid::of_opened(&opened, &step, None, &mut Decider::default());
                let pair = solid.ok().and_then(|s| s.edge_near([p[0], p[1], p[2]]));
                let row = row.as_object_mut().unwrap();
                row.remove("near_edge");
                let Some([a, b]) = pair else { row.insert("edges".into(), json!([])); continue };
                row.insert("edges".into(), json!([{"between": [a, b], "near": near}]));
            }
        }
        steps.extend(rows);
        let last = steps.last().unwrap()["id"].clone();
        let recipe = json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": steps, "result": last});
        let recipe = match Recipe::parse(&recipe.to_string()) {
            Ok(r) => r,
            Err(e) => { println!("{}", json!({"id": id, "job": name, "recipe": e.to_string()})); continue }
        };
        let t = std::time::Instant::now();
        let budget = std::env::var("BUDGET").ok().and_then(|b| b.parse().ok()).unwrap_or(20_000_000);
        let run = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| with_operation_budget(budget, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &known, &mut Decider::default())
        })));
        let s = t.elapsed().as_secs_f64();
        let row = match run {
            Err(_) => json!({"id": id, "job": name, "panic": true, "s": s}),
            Ok((Err(e), work)) => json!({"id": id, "job": name, "refused": e.to_string().chars().take(400).collect::<String>(), "s": s, "work": work.used}),
            Ok((Ok(outcome), work)) => match outcome {
                EvaluationOutcome::Exact(_) => json!({"id": id, "job": name, "kind": "exact", "s": s, "work": work.used}),
                EvaluationOutcome::Numerical(r) => {
                    let mut dec = Decider::default();
                    let r = catallax_step::numerical::build(r.body(), &Default::default(), &mut dec);
                    match r {
                        Ok(file) => { std::fs::write(format!("{out}/{id}.{name}.step"), file.bytes()).unwrap(); json!({"id": id, "job": name, "kind": "numerical", "s": s, "work": work.used}) }
                        Err(e) => json!({"id": id, "job": name, "kind": "numerical", "s": s, "work": work.used, "write": e.to_string()}),
                    }
                }
                EvaluationOutcome::Tolerant(r) => {
                    std::fs::write(format!("{out}/{id}.{name}.step"), r.step_bytes().unwrap_or(&bytes)).unwrap();
                    let mut dec = Decider::default();
                    let mut volume = 0.0;
                    let mut note = Vec::new();
                    for i in 0..r.opened().bodies().len() {
                        match r.opened().body(i) {
                            Some(BodyView::Tolerant { import, body }) => {
                                if import.bodies()[body].recorded_tolerance_mm().is_none() { note.push("measured"); }
                                match catallax_mesh::preview::preview_tolerant_body(import, body, &catallax_mesh::preview::PreviewOptions { chord_tolerance: catallax_numbers::Rational::parse("0.002").unwrap(), ..Default::default() }, &mut dec) {
                                    Ok(m) => volume += m.triangles.iter().map(|t| { let [a, b, c] = t.vertices.map(|i| m.positions[i as usize]); (a[0]*(b[1]*c[2]-b[2]*c[1]) + a[1]*(b[2]*c[0]-b[0]*c[2]) + a[2]*(b[0]*c[1]-b[1]*c[0])) / 6.0 }).sum::<f64>(),
                                    Err(_) => note.push("mesh"),
                                }
                            }
                            _ => note.push("view"),
                        }
                    }
                    json!({"id": id, "job": name, "kind": "tolerant", "tol": r.tolerance_mm().to_f64_nearest(), "s": s, "work": work.used, "mesh_volume": volume, "note": note, "lumps": r.opened().bodies().len()})
                }
            },
        };
        println!("{row}");
    }
}
