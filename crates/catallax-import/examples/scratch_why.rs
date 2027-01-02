//! Scratch probe: each body's tier, and the widest gap its reading measured.
use catallax_import::{sha256_hex, tolerant::opened};
use catallax_numbers::Decider;
use catallax_recipe::StepId;

fn main() {
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap();
        let Ok(opened) = opened::open_step(&bytes, &sha256_hex(&bytes), &StepId::new("probe").unwrap(), Default::default(), &mut Decider::default()) else { continue };
        let name = std::path::Path::new(&path).file_name().unwrap().to_string_lossy().into_owned();
        for (i, b) in opened.bodies().iter().enumerate() {
            let gap = opened.gaps(i).map(|g| g.iter().flat_map(|e| e.faces.iter().map(|f| f.widest).chain(e.corner)).map(|g| g.gap_mm).fold(0.0, f64::max));
            let why = b.checked_refusal().map(|e| format!("{e:?}").chars().take(80).collect::<String>());
            println!("{name} {i} {:?} {} {:?}", b.tier(), gap.map_or("none".into(), |g| format!("{g:e}")), why);
        }
    }
}
