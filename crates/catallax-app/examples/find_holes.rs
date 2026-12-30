//! The round holes of STEP files, one JSON line for each file, for
//! `tools/hole-finder/judge.py`.
//!
//! Usage: find_holes FILE.step ...
//!
//! Each file opens as an application opens it, on 20 million units of work, and
//! its features are then read on as much again.
use std::time::Instant;

use catallax_app::{
    TARGET_BUILD_WORK,
    recognition::{Recognised, recognise},
};
use catallax_import::{sha256_hex, tolerant::opened::open_step};
use catallax_numbers::{Decider, Refusal, with_operation_budget};
use catallax_recipe::StepId;
use serde_json::{Value, json};

fn listed(found: Result<Recognised, Refusal>) -> Value {
    let found = match found {
        Ok(found) => found,
        Err(refusal) => return json!({"refused": format!("{refusal:?}")}),
    };
    let holes: Vec<Value> = found
        .holes
        .iter()
        .map(|hole| {
            json!({
                "origin": hole.origin, "direction": hole.direction, "diameter": hole.diameter,
                "through": hole.through, "depth": hole.depth, "tapered": hole.tapered,
            })
        })
        .collect();
    let bosses: Vec<Value> = (found.bosses.iter())
        .map(|boss| json!({"diameter": boss.diameter, "height": boss.height}))
        .collect();
    json!({
        "holes": holes, "patterns": found.hole_patterns.len(),
        "bosses": bosses, "slots": found.slots.len(),
        "unread": found.unread.len(),
    })
}

fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).expect("a readable file");
        let id = StepId::new("part").expect("a valid step id");
        let opened = with_operation_budget(TARGET_BUILD_WORK, || {
            open_step(
                &bytes,
                &sha256_hex(&bytes),
                &id,
                Default::default(),
                &mut Decider::default(),
            )
        })
        .0;
        let bodies: Vec<Value> = match &opened {
            Err(error) => {
                println!("{}", json!({"file": path, "refused": format!("{error:?}")}));
                continue;
            }
            Ok(opened) => (0..opened.bodies().len())
                .map(|index| {
                    let start = Instant::now();
                    let (mut found, work) = with_operation_budget(TARGET_BUILD_WORK, || {
                        let dec = &mut Decider::default();
                        match opened.solid(index, dec) {
                            Ok(solid) => listed(recognise(&solid.model, solid.body, dec)),
                            Err(error) => json!({"refused": format!("{error:?}")}),
                        }
                    });
                    found["seconds"] = start.elapsed().as_secs_f64().into();
                    found["work"] = work.used.into();
                    found
                })
                .collect(),
        };
        println!("{}", json!({"file": path, "bodies": bodies}));
    }
}
