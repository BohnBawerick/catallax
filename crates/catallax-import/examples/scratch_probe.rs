//! Scratch probe: open each STEP file, weigh every body, print times.
use std::time::Instant;

use catallax_import::{
    sha256_hex,
    tolerant::{edit::weigh_opened, opened},
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::numerical::DEFAULT_WORK;
use serde_json::{Value, json};

fn main() {
    let weigh = std::env::var_os("NO_WEIGH").is_none();
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap();
        let name = std::path::Path::new(&path)
            .file_stem()
            .unwrap()
            .to_string_lossy()
            .into_owned();
        let start = Instant::now();
        let (result, work) = with_operation_budget(DEFAULT_WORK, || {
            opened::open_step(
                &bytes,
                &sha256_hex(&bytes),
                &StepId::new("probe").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        });
        let open_ms = start.elapsed().as_secs_f64() * 1e3;
        let opened = match result {
            Ok(opened) => opened,
            Err(error) => {
                println!(
                    "{}",
                    json!({"file":name,"open_ms":open_ms,"work":work.used,"error":format!("{error:?}")})
                );
                continue;
            }
        };
        let mut bodies: Vec<Value> = Vec::new();
        let start = Instant::now();
        if weigh {
            for index in 0..opened.bodies().len() {
                let (weight, used) = with_operation_budget(DEFAULT_WORK, || {
                    weigh_opened(&opened, index, 1e-6, &mut Decider::default())
                });
                let tier = format!("{:?}", opened.bodies()[index].tier());
                if std::env::var_os("EDIT").is_some() {
                    let step = StepId::new("probe").unwrap();
                    let name = opened.source().bodies()[index].name().to_string();
                    let (edit, _) = with_operation_budget(DEFAULT_WORK, || {
                        let dec = &mut Decider::default();
                        catallax_import::tolerant::edit::EditSolid::of_opened(
                            &opened,
                            &step,
                            Some(&name),
                            dec,
                        )?
                        .weigh(1e-6, dec)
                    });
                    bodies.push(match edit {
                        Ok(w) => json!({"tier":format!("edit {tier}"),"volume":w.volume.value,"error":w.volume.error,"work":0}),
                        Err(r) => json!({"tier":format!("edit {tier}"),"refused":r.code,"why":r.detail,"work":0}),
                    });
                }
                bodies.push(match weight {
                    Ok((w, _)) => json!({"tier":tier,"volume":w.volume.value,"error":w.volume.error,"area":w.area.value,"c":[w.centroid[0].value,w.centroid[1].value,w.centroid[2].value],"work":used.used}),
                    Err(r) => json!({"tier":tier,"refused":r.code,"why":r.detail,"work":used.used}),
                });
            }
        }
        let weigh_ms = start.elapsed().as_secs_f64() * 1e3;
        println!(
            "{}",
            json!({"file":name,"open_ms":open_ms,"work":work.used,"weigh_ms":weigh_ms,"bodies":bodies})
        );
    }
}
