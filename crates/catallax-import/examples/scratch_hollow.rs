//! Scratch probe: hollow the first body of a STEP file and time the parts.
use std::time::Instant;

use catallax_import::{sha256_hex, tolerant::{edit::EditSolid, opened}};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::numerical::DEFAULT_WORK;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let wall: f64 = args[1].parse().unwrap();
    let bytes = std::fs::read(&args[0]).unwrap();
    let step = StepId::new("probe").unwrap();
    let t = Instant::now();
    let opened = opened::open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), &mut Decider::default()).unwrap();
    println!("open {:.2} s bodies {}", t.elapsed().as_secs_f64(), opened.bodies().len());
    let t = Instant::now();
    let (solid, _) = with_operation_budget(DEFAULT_WORK, || EditSolid::of_opened(&opened, &step, None, &mut Decider::default()));
    let solid = solid.unwrap();
    println!("of_opened {:.2} s", t.elapsed().as_secs_f64());
    let t = Instant::now();
    let (made, work) = with_operation_budget(10 * DEFAULT_WORK, || solid.shell(&[], wall, &step, &mut Decider::default()));
    println!("shell {:.2} s work {}", t.elapsed().as_secs_f64(), work.used);
    match made {
        Ok(made) => {
            let w = made.weigh(1e-6, &mut Decider::default()).unwrap();
            println!("volume {} +- {}", w.volume.value, w.volume.error);
        }
        Err(e) => println!("refused {} {}", e.code, e.detail),
    }
}
