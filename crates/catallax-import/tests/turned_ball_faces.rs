//! Some files mark the round face of a ball's eighth inward and list the ball's far pole
//! beside it. Read as marked, the face is the other seven eighths, folded back on the round
//! faces that go on smoothly from it.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_measure::weigh::WITHIN;
use catallax_numbers::Decider;
use catallax_recipe::StepId;

/// The volume of the one body of `source`.
fn volume(source: &str) -> f64 {
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let bytes = source.as_bytes();
    let opened = open_step(bytes, &sha256_hex(bytes), &step, Default::default(), dec).unwrap();
    weigh_opened(&opened, 0, WITHIN, dec)
        .unwrap()
        .0
        .volume
        .value
}

#[test]
fn a_rounded_corner_marked_inward_beside_the_far_pole_of_its_ball_stays_round() {
    let turned = include_str!("fixtures/rounded-corner-face-turned.step");
    // A block of side 4 with the three edges at one corner rounded at 1: each loses a
    // strip of section 1 - pi / 4 over 3, and the corner a cube less an eighth of a ball.
    let pi = std::f64::consts::PI;
    let whole = 64.0 - 9.0 * (1.0 - pi / 4.0) - (1.0 - pi / 6.0);
    let found = volume(turned);
    assert!((found - whole).abs() < 1e-3, "{found} {whole}");
    // Marked outward and without the pole, it is the same part.
    let plain = turned.replace("(#253,#67),#204,.F.", "(#67),#204,.T.");
    assert_ne!(plain, turned);
    let found = volume(&plain);
    assert!((found - whole).abs() < 1e-3, "{found} {whole}");
}

/// A sliver left beside a round folds back on both faces it touches, as a face marked the
/// wrong way does. It is the smaller part of its ring, so the file's word stands.
#[test]
fn a_sliver_beside_a_round_of_a_ring_weighs_as_written() {
    // A quarter turn of the section between a square corner and its round: ring 2, round 1.
    let pi = std::f64::consts::PI;
    let whole = pi / 2.0 * (2.0 * (1.0 - pi / 4.0) + 1.0 / 6.0);
    let found = volume(include_str!("fixtures/ring-sliver.step"));
    assert!((found - whole).abs() < 1e-3, "{found} {whole}");
}
