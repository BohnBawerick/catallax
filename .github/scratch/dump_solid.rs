//! Prints the working solids of files.
use catallax_import::sha256_hex;
use catallax_import::tolerant::{edit::EditSolid, opened::open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
fn main() {
    for name in std::env::args().skip(1) {
        let bytes = std::fs::read(&name).unwrap();
        let mut dec = Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), &mut dec);
        let opened = match opened { Ok(o) => o, Err(e) => { println!("{name} {e:?}"); continue } };
        let solid = EditSolid::of_opened(&opened, &step, None, &mut dec);
        println!("FILE {name}\n{solid:?}");
    }
}
