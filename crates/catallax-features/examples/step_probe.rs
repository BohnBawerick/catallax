//! Scratch: steps on an opened part. Usage: step_probe FILE OUTDIR
use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened};
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;
use std::time::Instant;

const LIMIT: u64 = 20_000_000;

fn f(x: f64) -> String { format!("{x:.6}") }

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let bytes = std::fs::read(&args[0]).unwrap();
    let stem = std::path::Path::new(&args[0]).file_stem().unwrap().to_string_lossy().to_string();
    let sha = catallax_import::sha256_hex(&bytes);
    let step = StepId::new("part").unwrap();
    let start = Instant::now();
    let (opened, _) = with_operation_budget(LIMIT, || open_step(&bytes, &sha, &step, Default::default(), &mut Decider::default()));
    let Ok(opened) = opened else { println!("{}", json!({"file": stem, "open": "refused"})); return };
    let ms = start.elapsed().as_millis() as u64;
    if opened.bodies().len() != 1 { println!("{}", json!({"file": stem, "open": "many"})); return }
    let kind = match opened.body(0) { Some(BodyView::Certified { .. }) => "exact", Some(BodyView::Numerical(_)) => "numerical", Some(BodyView::Tolerant { .. }) => "tolerant", _ => "surfaces" };
    let source = opened.source().bodies()[0].materialize(&mut Decider::default()).unwrap().into_owned();
    let points: Vec<[f64; 3]> = source.vertices().iter().map(|v| v.source.point.each_ref().map(|c| c.to_f64_nearest())).collect();
    println!("{}", json!({"file": stem, "open": kind, "ms": ms, "points": points.len()}));
    if points.is_empty() { return }
    let lo: [f64; 3] = std::array::from_fn(|k| points.iter().map(|p| p[k]).fold(f64::INFINITY, f64::min));
    let hi: [f64; 3] = std::array::from_fn(|k| points.iter().map(|p| p[k]).fold(f64::NEG_INFINITY, f64::max));
    let size: [f64; 3] = std::array::from_fn(|k| hi[k] - lo[k]);
    let largest = size.iter().copied().fold(0.0, f64::max);
    // Off the middle, so that no tool lies along a face.
    let block = |at: [f64; 3], size: [f64; 3]| json!({"id": "tool", "op": "block", "size": size.map(f), "pose": {"rotation": ["1", "0", "0", "0"], "translation": at.map(f)}});
    let boolean = |kind: &str| json!({"id": "made", "op": "boolean", "kind": kind, "target": "part", "tool": "tool"});
    let far = largest;
    let mut all: Vec<(&str, Vec<Value>)> = vec![
        ("half", vec![block([lo[0] - far, lo[1] - far, lo[2] - far], [far + 0.4871 * size[0], 2.0 * far + size[1], 2.0 * far + size[2]]), boolean("subtract")]),
        ("corner", vec![block([lo[0] - far, lo[1] - far, lo[2] - far], [far + 0.2371 * size[0], far + 0.2513 * size[1], far + 0.2689 * size[2]]), boolean("subtract")]),
        ("boss", vec![block([lo[0] + 0.4317 * size[0], lo[1] + 0.4419 * size[1], lo[2] + 0.4271 * size[2]], [0.1331 * size[0], 0.1273 * size[1], size[2]]), boolean("union")]),
        ("hole", vec![json!({"id": "made", "op": "hole", "target": "part", "diameter": f(0.0731 * largest), "depth": "through", "tip": "flat",
            "at": [{"id": "h", "point": [f(lo[0] + 0.3713 * size[0]), f(lo[1] + 0.4127 * size[1]), f(hi[2] + 1.0)], "direction": ["0", "0", "-1"]}]})]),
        ("mirror", vec![json!({"id": "made", "op": "mirror", "body": "part", "keep_original": false, "plane": {"point": [f(hi[0] + 1.0), "0", "0"], "normal": ["1", "0", "0"]}})]),
    ];
    // The longest edge between two faces.
    let mut longest: Option<(f64, [String; 2])> = None;
    for (index, edge) in source.edges().iter().enumerate() {
        let users: Vec<&str> = source.shells().iter().flat_map(|s| &s.faces).filter(|face| face.loops.iter().flat_map(|l| &l.edges).any(|u| u.edge == index)).map(|face| face.name.as_str()).collect();
        let [a, b] = users[..] else { continue };
        let [p, q] = edge.vertices.map(|v| points[v]);
        let length = (0..3).map(|k| (p[k] - q[k]).powi(2)).sum::<f64>().sqrt();
        if a != b && longest.as_ref().is_none_or(|(most, _)| length > *most + 1e-9) { longest = Some((length, [a.to_string(), b.to_string()])); }
    }
    if let Some((length, faces)) = longest {
        let edges = json!([{"between": faces.map(|key| json!({"step": "part", "role": {"imported": {"key": key}}}))}]);
        let r = f((0.02 * largest).min(0.2 * length));
        all.push(("round", vec![json!({"id": "made", "op": "fillet", "body": "part", "radius": r, "edges": edges})]));
        all.push(("bevel", vec![json!({"id": "made", "op": "chamfer", "body": "part", "distance": r, "edges": edges})]));
    }
    let opened = Arc::new(opened);
    for (name, steps) in all {
        let mut row = vec![json!({"id": "part", "op": "import_step", "file": {"name": "part.step", "sha256": sha}, "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
        row.extend(steps);
        let recipe = Recipe::parse(&json!({"format": catallax_recipe::FORMAT, "name": "part", "steps": row, "result": "made"}).to_string()).unwrap();
        let files = ImportFiles::from([(sha.clone(), &bytes[..])]);
        let held = OpenedFiles::from([(sha.clone(), Arc::clone(&opened))]);
        let start = Instant::now();
        let (built, work) = with_operation_budget(LIMIT, || evaluate_outcome_with_opened(&recipe, None, &files, &held, &mut Decider::default()));
        let ms = start.elapsed().as_millis() as u64;
        let path = format!("{}/{stem}-{name}.step", args[1]);
        let (kind, why) = match built {
            Ok(EvaluationOutcome::Exact(done)) => {
                let built = done.built();
                let mut out = Vec::new();
                match with_operation_budget(100_000_000, || catallax_step::write_step(&built.model, &[built.result], &Default::default(), &mut Decider::default(), &mut out)).0 {
                    Ok(_) => { std::fs::write(&path, &out).unwrap(); ("exact", String::new()) }
                    Err(e) => ("exact", format!("not written {e:?}").chars().take(160).collect()),
                }
            }
            Ok(EvaluationOutcome::Tolerant(done)) => { match done.step_bytes() { Some(b) => { std::fs::write(&path, b).unwrap(); ("tolerant", String::new()) } None => ("tolerant", "no bytes".into()) } }
            Ok(EvaluationOutcome::Numerical(_)) => ("numerical", String::new()),
            Err(e) => ("refused", e.to_string().chars().take(220).collect()),
        };
        println!("{}", json!({"file": stem, "step": name, "kind": kind, "why": why, "ms": ms, "work": work.used}));
    }
}
