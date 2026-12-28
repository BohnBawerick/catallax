//! Scratch probe: what each door makes of one file, one JSON line per door.
//! Usage: one_reading_probe FILE [--out DIR]
use catallax_import::{ImportOptions, SourceFormat, apply_source, sha256_hex};
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::{BodyId, BodyKind, Model};
use serde_json::{Value, json};
use std::time::Instant;

const LIMIT: u64 = 20_000_000;

fn measured(model: &Model, body: BodyId) -> Value {
    if model.body(body).kind != BodyKind::Solid {
        return json!("sheet");
    }
    let (value, work) = with_operation_budget(LIMIT, || {
        volume(model, body, &Accuracy::default(), &mut Decider::default())
    });
    match value {
        Ok(v) => json!({"lo": v.value.lo.to_f64_nearest(), "hi": v.value.hi.to_f64_nearest(), "work": work.used}),
        Err(e) => json!({"refused": format!("{e:?}").chars().take(200).collect::<String>()}),
    }
}

fn write(model: &Model, bodies: &[BodyId], path: &str) -> Value {
    let (result, work) = with_operation_budget(LIMIT, || {
        let mut bytes = Vec::new();
        catallax_step::write_step(model, bodies, &Default::default(), &mut Decider::default(), &mut bytes)
            .map(|_| bytes)
    });
    match result {
        Ok(bytes) => {
            std::fs::write(path, &bytes).unwrap();
            json!({"bytes": bytes.len(), "work": work.used})
        }
        Err(e) => json!({"refused": format!("{e:?}").chars().take(300).collect::<String>()}),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let path = &args[0];
    let out = args.iter().position(|a| a == "--out").map(|i| args[i + 1].clone());
    let stem = std::path::Path::new(path).file_stem().unwrap().to_string_lossy().chars().take(8).collect::<String>();
    let bytes = std::fs::read(path).unwrap();
    let step = StepId::new("probe").unwrap();

    let door = std::env::var("CX_DOOR").unwrap_or_default();
    if door != "open" {
    let mut model = Model::new();
    let start = Instant::now();
    let (applied, work) = with_operation_budget(LIMIT, || {
        apply_source(&mut model, SourceFormat::Step, &bytes, "probe", &ImportOptions::default(), &[], Some(&step))
    });
    let ms = start.elapsed().as_millis() as u64;
    let line = match applied {
        Ok(done) => {
            let bodies: Vec<BodyId> = done.bodies.iter().map(|(_, b)| *b).collect();
            let volumes: Vec<Value> = bodies.iter().map(|b| measured(&model, *b)).collect();
            let written = out.as_ref().map(|dir| write(&model, &bodies, &format!("{dir}/{stem}.step")));
            let faces: usize = bodies.iter().map(|b| model.faces_of_body(*b).len()).sum();
            json!({"file": stem, "door": "apply", "ok": done.left_open.is_empty(), "left_open": done.left_open, "bodies": bodies.len(),
                "faces": faces, "format": done.record.format, "moved": done.record.face_tolerances.iter().map(|t| t.deviation_upper_mm.parse::<f64>().unwrap_or(f64::NAN)).fold(0.0, f64::max),
                "volumes": volumes, "written": written, "work": work.used, "exhausted": work.exhausted, "ms": ms})
        }
        Err(e) => json!({"file": stem, "door": "apply", "ok": false, "refusal": serde_json::to_string(&e).unwrap().chars().take(400).collect::<String>(),
            "work": work.used, "exhausted": work.exhausted, "ms": ms}),
    };
    println!("{line}");
    }

    let start = Instant::now();
    let (opened, work) = with_operation_budget(LIMIT, || {
        open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), &mut Decider::default())
    });
    let ms = start.elapsed().as_millis() as u64;
    let line = match opened {
        Ok(opened) => {
            let mut bodies = Vec::new();
            for (index, outcome) in opened.bodies().iter().enumerate() {
                let (kind, volume) = match opened.body(index).unwrap() {
                    BodyView::Certified { model, body } => ("exact", measured(model, body)),
                    BodyView::Numerical(_) => ("numerical", Value::Null),
                    BodyView::Tolerant { .. } => ("tolerant", Value::Null),
                    BodyView::Surfaces { .. } => ("surfaces", Value::Null),
                };
                bodies.push(json!({"kind": kind, "tier": outcome.tier(), "approximate": outcome.approximate(), "volume": volume,
                    "repairs": outcome.source_repairs().iter().map(|r| format!("{r:?}").split([' ', '(', '{']).next().unwrap_or_default().to_owned()).collect::<Vec<_>>(), "declared": opened.source().bodies()[index].name().to_owned(), "blocker": outcome.first_blocker().map(|b| format!("{b:?}")), "faces": match opened.body(index).unwrap() { BodyView::Certified { model, body } => model.faces_of_body(body).len(), BodyView::Numerical(b) => b.counts().faces, _ => 0 },
                    "refusal": outcome.checked_refusal().or(outcome.refusal()).map(|e| format!("{e:?}").chars().take(300).collect::<String>())}));
            }
            json!({"door": "open", "bodies": bodies, "work": work.used, "exhausted": work.exhausted, "ms": ms,
                "file": stem, "admission": opened.file_admission_work_used(), "read": opened.read_work_used(), "native": opened.native_admission_work_used(), "checked": opened.checked_upgrade_work_used()})
        }
        Err(e) => json!({"file": stem, "door": "open", "refusal": format!("{e:?}").chars().take(400).collect::<String>(), "work": work.used, "ms": ms}),
    };
    println!("{line}");
}