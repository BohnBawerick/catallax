//! Parts that are saved, opened from what was saved and weighed there.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{weigh_opened, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::PI;

fn open(bytes: &[u8]) -> OpenedStep {
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec).unwrap()
}

/// A ring of one face, whose only edge is one vertex and whose profile is a closed
/// spline: a square of 2 by 3 mm turned about an axis 6 mm from its middle.
#[test]
fn a_ring_of_one_face_is_saved() {
    let source = include_bytes!("fixtures/careless/ring-of-one-face.step");
    let file = write_opened(&open(source), 0, &mut Decider::default()).unwrap();
    let again = open(&file.bytes);
    let (weighed, _) = weigh_opened(&again, 0, 1e-9, &mut Decider::default()).unwrap();
    let volume = weighed.volume;
    assert!(
        (volume.value - 72.0 * PI).abs() < 0.01 && volume.error < 1.0,
        "{volume:?}"
    );
}
