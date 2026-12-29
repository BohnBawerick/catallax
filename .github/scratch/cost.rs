//! What reading a solid costs.
use catallax_import::sha256_hex;
use catallax_import::tolerant::{edit::EditSolid, opened::open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
fn main() {
    for name in std::env::args().skip(1) {
        let bytes = std::fs::read(&name).unwrap();
        let step = StepId::new("part").unwrap();
        let clock = std::time::Instant::now();
        let (opened, work) = with_operation_budget(2_000_000_000, || open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), &mut Decider::default()));
        let took = clock.elapsed();
        let Ok(opened) = opened else { println!("OBS {name} not open"); continue };
        println!("OBS {name} OPEN {} native {} checked {} in {took:?}", work.used, opened.native_admission_work_used(), opened.checked_upgrade_work_used());
        for round in 0..2 {
            let clock = std::time::Instant::now();
            let (solid, work) = with_operation_budget(2_000_000_000, || EditSolid::of_opened(&opened, &step, None, &mut Decider::default()));
            println!("OBS {name} READ {round} {} ok {} in {:?}", work.used, solid.is_ok(), clock.elapsed());
        }
    }
}
