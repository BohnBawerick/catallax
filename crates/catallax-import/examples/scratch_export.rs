//! Scratch probe: open each STEP file and write the whole document beside it.
use catallax_import::{sha256_hex, tolerant::opened};
use catallax_numbers::Decider;
use catallax_recipe::StepId;

fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap();
        let dec = &mut Decider::default();
        let opened = match opened::open_step(
            &bytes,
            &sha256_hex(&bytes),
            &StepId::new("probe").unwrap(),
            Default::default(),
            dec,
        ) {
            Ok(opened) => opened,
            Err(error) => {
                println!("{path} {error:?}");
                continue;
            }
        };
        if std::env::var_os("PUBLISH").is_some() {
            let step = StepId::new("probe").unwrap();
            match catallax_import::tolerant::edit::EditSolid::of_opened(&opened, &step, None, dec)
                .and_then(|solid| solid.publish(dec))
            {
                Ok(done) => std::fs::write(format!("{path}.pub.step"), &done.bytes).unwrap(),
                Err(refusal) => println!("{path} publish {} {}", refusal.code, refusal.detail),
            }
        }
        match opened.export_step_document(dec) {
            Ok(file) => {
                std::fs::write(format!("{path}.out.step"), file.bytes()).unwrap();
                println!("{path} exported {}", file.bytes().len())
            }
            Err(refusal) => println!("{path} {} {}", refusal.code, refusal.detail),
        }
        for (i, b) in opened.bodies().iter().enumerate() {
            println!(
                "  body {i} {:?} turned {:?} unsure {:?}",
                b.tier(),
                opened.turned_faces(i),
                opened.unsure_side(i)
            );
        }
    }
}
