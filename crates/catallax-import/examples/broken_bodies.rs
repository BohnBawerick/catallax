//! Breaks sound bodies of STEP files one way at a time and asks the check of each.
//!
//! `broken_bodies [bodies] files...` reads files until it has so many sound bodies.
//! It ends with a fault where a broken body passed or a harmless change did not.
#[path = "../tests/common/broken.rs"]
mod broken;

use std::collections::BTreeMap;

use broken::{Chance, WAYS, broken, right};
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;

fn main() {
    let mut words = std::env::args().skip(1).peekable();
    let most: usize = match words.peek().and_then(|word| word.parse().ok()) {
        Some(most) => {
            words.next();
            most
        }
        None => 100,
    };
    let mut bodies = 0;
    let mut wrong = 0;
    let mut tally: BTreeMap<(usize, String), usize> = BTreeMap::new();
    'files: for name in words {
        let bytes = std::fs::read(&name).expect("a file");
        let short = name.rsplit('/').next().unwrap_or(&name).to_owned();
        let (read, _) = with_operation_budget(200_000_000, || {
            open_step(
                &bytes,
                &sha256_hex(&bytes),
                &StepId::new("file").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        });
        let Ok(read) = read else { continue };
        // One of each file, so that no assembly makes up the hundred.
        let Ok(filled) = read.followed(0, &mut Decider::default()) else {
            continue;
        };
        let mut filled = filled.clone();
        let check = filled
            .model
            .check_tolerances(filled.body, &mut Decider::default());
        let sound = check.as_ref().is_ok_and(|check| check.passed());
        if !sound {
            println!(
                "NOT SOUND {short} {:?}",
                check.map(|c| (c.faults, c.unread))
            );
            continue;
        }
        bodies += 1;
        let mut chance = Chance(bodies as u64);
        for way in 0..WAYS.len() {
            let Some((mut model, body, what)) = broken(&filled, way, &mut chance) else {
                *tally
                    .entry((way, "nothing to do it to".into()))
                    .or_default() += 1;
                continue;
            };
            let check = model.check_tolerances(body, &mut Decider::default());
            let said = match &check {
                Ok(check) if check.passed() => "passed".to_owned(),
                Ok(check) => check
                    .faults
                    .first()
                    .map_or("not checked", |fault| fault.code)
                    .to_owned(),
                Err(refusal) => refusal.code.to_string(),
            };
            if !right(way, &what, said == "passed") {
                wrong += 1;
                println!("WRONG {short}: {what}: {said} {check:?}");
            }
            *tally.entry((way, said)).or_default() += 1;
        }
        if bodies == most {
            break 'files;
        }
    }
    for ((way, said), count) in &tally {
        println!("{:<45} {said:<24} {count}", WAYS[*way]);
    }
    println!("{bodies} sound bodies, {wrong} wrong answers");
    assert!(wrong == 0 && bodies > 0, "{wrong} wrong answers");
}
