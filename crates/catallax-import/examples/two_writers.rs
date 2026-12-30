//! Writes each kept body with both writers, for the comparison of the two.
//!
//! Usage: two_writers FOLDER
use catallax_import::tolerant::edit::EditSolid;
use catallax_numbers::{Decider, transfer, with_operation_budget};
use catallax_topology::numerical::NumericalBody;
use serde_json::json;
use std::time::Instant;

/// What one writing may spend.
const LOOK: u64 = 100_000_000;

fn main() {
    let folder = std::env::args().nth(1).expect("a folder");
    let mut bodies: Vec<_> = std::fs::read_dir(&folder)
        .expect("the folder")
        .map(|entry| entry.expect("an entry").path())
        .filter(|path| path.extension().is_some_and(|e| e == "body"))
        .collect();
    bodies.sort();
    for path in bodies {
        let bytes = std::fs::read(&path).expect("a body");
        let read = with_operation_budget(u64::MAX / 4, || {
            transfer::decode::<NumericalBody>(&bytes, &mut Decider::default())
        })
        .0;
        let body = match read {
            Ok(body) => body,
            Err(error) => {
                println!(
                    "{}",
                    json!({"body": path.file_stem().unwrap().to_string_lossy(), "read": error.code})
                );
                continue;
            }
        };
        let started = Instant::now();
        let (old, old_work) = with_operation_budget(LOOK, || {
            catallax_step::numerical::build(&body, &Default::default(), &mut Decider::default())
                .map(|file| file.bytes().to_vec())
        });
        let old_time = started.elapsed().as_secs_f64();
        let started = Instant::now();
        let mut stage = "taken";
        let (new, new_work) = with_operation_budget(LOOK, || {
            let dec = &mut Decider::default();
            let solid = EditSolid::of_numerical(&body, &|_| Vec::new(), dec)?;
            stage = "publish";
            solid.publish(dec)
        });
        let new_time = started.elapsed().as_secs_f64();
        let counts = body.counts();
        let mut row = json!({
            "body": path.file_stem().unwrap().to_string_lossy(),
            "from": std::fs::read_to_string(path.with_extension("from")).unwrap_or_default(),
            "faces": counts.faces, "edges": counts.edges, "kind": format!("{:?}", body.kind()),
            "largest_mm": body.tolerances().largest_mm().to_f64_nearest(),
            "old_s": old_time, "new_s": new_time,
            "old_work": old_work.used, "new_work": new_work.used,
        });
        match old {
            Ok(bytes) => {
                row["old"] = "written".into();
                std::fs::write(path.with_extension("old.step"), bytes).expect("a file");
            }
            Err(error) => row["old"] = error.to_string().into(),
        }
        match new {
            Ok(file) => {
                row["new"] = "written".into();
                row["new_mm"] = file.tolerance_mm.to_f64_nearest().into();
                std::fs::write(path.with_extension("new.step"), file.bytes).expect("a file");
            }
            Err(error) => row["new"] = format!("{stage}: {error}").into(),
        }
        println!("{row}");
    }
}
