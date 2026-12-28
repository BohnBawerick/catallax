//! SCRATCH REVIEW PROBE. Usage: review_probe SAMPLES FILE...
use catallax_import::{sha256_hex, tolerant};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let samples: u32 = args[0].parse().unwrap();
    for path in &args[1..] {
        let bytes = std::fs::read(path).unwrap();
        let (result, _) = with_operation_budget(400_000_000, || {
            tolerant::opened::open_step(
                &bytes,
                &sha256_hex(&bytes),
                &StepId::new("review").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
        });
        let name = std::path::Path::new(path).file_name().unwrap().to_string_lossy().into_owned();
        match result {
            Ok(opened) => {
                for line in tolerant::edit::EditSolid::review_probe(&opened, samples, &mut Decider::default()) {
                    println!("R {{\"file\":{name:?},\"r\":{line}}}");
                }
            }
            Err(_) => println!("R {{\"file\":{name:?},\"r\":{{\"stage\":\"open\"}}}}"),
        }
        use std::io::Write;
        std::io::stdout().flush().unwrap();
    }
}
