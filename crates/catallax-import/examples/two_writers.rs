//! Writes each opened body with both writers, for the comparison of the two.
//!
//! Usage: two_writers LIST OUT, where LIST names a STEP file on each line.
use catallax_import::sha256_hex;
use catallax_import::tolerant::ToleranceOptions;
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use serde_json::json;
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

/// What one writing may spend.
const LOOK: u64 = 100_000_000;

fn one(path: &str, out: &Path) {
    let bytes = std::fs::read(path).expect("a file");
    let hash = sha256_hex(&bytes);
    let step = StepId::new("part").expect("a name");
    let (opened, _) = with_operation_budget(2 * LOOK, || {
        let dec = &mut Decider::default();
        open_step(&bytes, &hash, &step, ToleranceOptions::default(), dec)
    });
    let opened = match opened {
        Ok(opened) => opened,
        Err(error) => {
            println!("{}", json!({"file": path, "open": format!("{error:?}")}));
            return;
        }
    };
    for index in 0..opened.bodies().len() {
        let Some(BodyView::Tolerant { import, body }) = opened.body(index) else {
            println!(
                "{}",
                json!({"file": path, "index": index, "tolerant": false})
            );
            continue;
        };
        let base = format!("{}-{index}", &hash[..16]);
        let started = Instant::now();
        let (old, old_work) = with_operation_budget(LOOK, || {
            import
                .export_body(body, &mut Decider::default())
                .map(|file| file.bytes().to_vec())
        });
        let old_time = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let mut stage = "taken";
        let name = opened.source().bodies()[index].name().to_owned();
        let (new, new_work) = with_operation_budget(LOOK, || {
            let dec = &mut Decider::default();
            let solid = EditSolid::of_opened(&opened, &step, Some(&name), dec)?;
            stage = "publish";
            solid.publish(dec)
        });
        let new_time = started.elapsed().as_secs_f64();
        let solid = &import.bodies()[body];
        let counts = solid.counts();
        let mut row = json!({
            "file": path, "index": index, "body": base, "name": name,
            "faces": counts.faces, "edges": counts.edges, "kind": format!("{:?}", solid.kind()),
            "unsure": opened.unsure_side(index).is_some(),
            "mm": solid.definition().maximum_tolerance_mm().to_f64_nearest(),
            "unit": opened.source().mm_per_unit().to_f64_nearest(), "old_s": old_time, "new_s": new_time,
            "old_work": old_work.used, "new_work": new_work.used,
        });
        match old {
            Ok(bytes) => {
                row["old"] = "written".into();
                std::fs::write(out.join(format!("{base}.old.step")), bytes).expect("a file");
            }
            Err(error) => row["old"] = format!("{error:?}").into(),
        }
        match new {
            Ok(file) => {
                row["new"] = "written".into();
                row["new_mm"] = file.tolerance_mm.to_f64_nearest().into();
                std::fs::write(out.join(format!("{base}.new.step")), file.bytes).expect("a file");
            }
            Err(error) => row["new"] = format!("{stage}: {error}").into(),
        }
        println!("{row}");
    }
}

fn main() {
    let mut args = std::env::args().skip(1);
    let list = std::fs::read_to_string(args.next().expect("a list")).expect("the list");
    let out = args.next().expect("a folder");
    let files: Vec<&str> = list.lines().collect();
    let next = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for _ in 0..6 {
            std::thread::Builder::new()
                .stack_size(256 << 20)
                .spawn_scoped(scope, || {
                    while let Some(path) = files.get(next.fetch_add(1, Ordering::Relaxed)) {
                        one(path, Path::new(&out));
                    }
                })
                .expect("a thread");
        }
    });
}
