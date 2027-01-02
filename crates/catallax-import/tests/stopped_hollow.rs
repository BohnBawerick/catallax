//! A hollow whose deadline passes returns at once, on one thread and on several.
#[path = "common/step_file.rs"]
mod step_file;

use std::num::NonZeroUsize;
use std::time::{Duration, Instant};

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, set_threads};
use catallax_recipe::StepId;
use step_file::{File, P};

/// A plate with a grid of small hollows in it, turned so that no number is exact.
fn plate(across: usize) -> Vec<u8> {
    let turned = |p: P| {
        let (s, c) = 0.7f64.sin_cos();
        [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]]
    };
    let side = 4.0 * across as f64;
    let mut f = File::default();
    let outer = f.block([[0.; 3], [side, side, 6.]], &turned, true);
    let mut holes = Vec::new();
    for i in 0..across {
        for j in 0..across {
            let [x, y] = [4.0 * i as f64 + 1.0, 4.0 * j as f64 + 1.0];
            holes.push(f.block([[x, y, 2.], [x + 2., y + 2., 4.]], &turned, true));
        }
    }
    f.hollowed(&outer, &holes)
}

/// The wall is thicker than the plate holds, so the whole of the work is cutting the
/// moved faces along each other and placing the parts: tens of thousands of pairs of
/// faces, and thousands of parts. A stop at any place of it is answered at once.
#[test]
fn a_hollow_that_is_stopped_returns_at_once() {
    let file = plate(12);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec).unwrap();
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    for threads in [1, 8] {
        set_threads(NonZeroUsize::new(threads));
        for after in [1.5, 4.0, 6.0, 8.0].map(Duration::from_secs_f64) {
            let mut dec = Decider::default();
            let started = Instant::now();
            dec.set_deadline(Some(started + after));
            let made = solid.shell(&[], 1.5, &step, &mut dec);
            let late = started.elapsed().saturating_sub(after);
            let Err(refused) = made else {
                panic!("a wall thicker than the plate holds");
            };
            assert_eq!(refused.code, "numbers.deadline", "{}", refused.detail);
            assert!(
                late < Duration::from_millis(500),
                "{threads} threads, stopped after {after:?}: {late:?} late"
            );
        }
    }
}
