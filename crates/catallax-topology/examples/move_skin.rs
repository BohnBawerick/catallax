//! Moves a skin written as plain numbers (see `tests/common/skin_text.rs`):
//! `move_skin in.txt distance [out.txt]`. A negative distance goes inwards.

#[path = "../tests/common/skin_text.rs"]
mod skin_text;

use catallax_numbers::{Decider, Refusal, with_operation_budget};
use catallax_topology::numerical::surface::skin::{SkinOptions, move_skin};

fn main() {
    let words: Vec<String> = std::env::args().skip(1).collect();
    let [input, distance, output @ ..] = words.as_slice() else {
        panic!("move_skin in.txt distance [out.txt]");
    };
    let skin = skin_text::read(&std::fs::read_to_string(input).expect("the skin's file"));
    let distance: f64 = distance.parse().expect("a distance");
    let start = std::time::Instant::now();
    let (moved, work) = with_operation_budget(1_000_000_000, || {
        move_skin(
            &skin,
            distance,
            SkinOptions::default(),
            &mut Decider::default(),
        )
    });
    let seconds = start.elapsed().as_secs_f64();
    match moved {
        Ok(moved) => {
            let error = moved.error_mm.iter().copied().fold(0.0, f64::max);
            let gap = moved
                .skin
                .edges
                .iter()
                .map(|e| e.tolerance_mm)
                .fold(0.0, f64::max);
            let controls: usize = moved
                .skin
                .faces
                .iter()
                .map(|f| f.surface.controls.len() * f.surface.controls[0].len())
                .sum();
            println!(
                "moved: face error {error:.2e}, edge tolerance {gap:.2e}, {controls} controls, {} work, {seconds:.2} s",
                work.used
            );
            if let [output, ..] = output {
                std::fs::write(output, skin_text::write(&moved.skin)).expect("the result's file");
            }
        }
        Err(refusal) => {
            println!(
                "{}, {} work, {seconds:.2} s",
                Refusal::from(refusal),
                work.used
            );
        }
    }
}
