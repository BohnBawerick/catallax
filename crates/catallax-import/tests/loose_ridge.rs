//! A block under a shallow ridge whose corner at one end is moved a little across
//! the ridge. Its three faces meet some way beside it, farther than one corner
//! stands for where faces touch. Faces that cross meet there all the same, and that
//! point is the corner. Where the roof is so shallow that a hole cannot be built so,
//! the corner is held back and the hole is built by that.

use catallax_import::tolerant::edit::{BooleanKind, DrillBand, EditSolid};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::StepId;

/// Drills a hole of radius 0.16 and depth 1.36 down through the ridge's roof.
fn drilled(bytes: &[u8], from: [f64; 3]) {
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let dec = &mut Decider::default();
    let opened = open_step(bytes, &sha, &part, Default::default(), dec).unwrap();
    let solid = EditSolid::of_opened(&opened, &part, None, dec).unwrap();
    let band = DrillBand {
        depth: [0.0, 1.36],
        radius: [0.16, 0.16],
        wall: Vec::new(),
        end: Vec::new(),
    };
    let drill = EditSolid::drill(from, [0.0, 0.0, -1.0], &[band], &[]).unwrap();
    solid
        .boolean(&drill, BooleanKind::Subtract, dec)
        .expect("drilled");
}

#[test]
fn a_hole_beside_a_corner_off_two_faces_that_cross_is_drilled() {
    drilled(
        include_bytes!("fixtures/ridge-corner-off.step"),
        [9.6, 0.130_909_626_441_250_2, 4.739_745_962_155_614],
    );
}

#[test]
fn a_hole_is_drilled_with_the_corner_held_back_where_it_is_refused_without() {
    drilled(
        include_bytes!("fixtures/shallow-ridge-corner-off.step"),
        [9.9, -0.181_223_243_121_839_96, 3.618_304_714_542_56],
    );
}
