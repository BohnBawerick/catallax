//! Parts that stand 300 km from the origin.
//!
//! Binary64 holds a point there to a ten-millionth of a millimetre, which is as large as
//! the tolerances these files state. Read and weighed where they stand, the side of a face
//! was judged wrongly and the other part of its surface was weighed.

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, weigh_opened, write_opened};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::StepId;

/// Where both files stand, in millimetres.
const OFF: [f64; 3] = [3e8, -1e8, 2e8];

fn weighs(file: &[u8], volume: f64, centre: [f64; 3]) {
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(file, &sha256_hex(file), &step, Default::default(), dec).unwrap();
    let (weight, _) = weigh_opened(&opened, 0, 1e-6, dec).unwrap();
    // An edit reads the body where it stands: it may refuse to weigh it, and gives no
    // other number.
    let edited = EditSolid::of_opened(&opened, &step, None, dec);
    let edited = edited.and_then(|solid| solid.weigh(1e-6, dec)).ok();
    for weight in std::iter::once(weight).chain(edited) {
        let found = weight.volume;
        assert!(
            (found.value - volume).abs() <= found.error + 1e-6 * volume,
            "{found:?} for {volume}"
        );
        for i in 0..3 {
            let found = weight.centroid[i];
            let centre = OFF[i] + centre[i];
            assert!(
                (found.value - centre).abs() <= 1e-4,
                "{found:?} for {centre}"
            );
        }
    }
}

#[test]
fn a_barrel_of_splines_far_off_weighs_what_it_does_at_home() {
    let file = include_bytes!("fixtures/far/spline-barrel.step");
    weighs(file, 1_743.206_93, [0.0; 3]);
}

#[test]
fn an_egg_turned_from_an_ellipse_far_off_weighs_what_it_does_at_home() {
    let file = include_bytes!("fixtures/far/turned-egg.step");
    weighs(file, 161.946_452, [0.0, 0.0, -1.904_717_5]);
}

/// Writing a far body works where its numbers hold it: the paths are fitted and judged
/// there, and the file's points are moved out.
#[test]
fn a_far_body_is_written_and_its_file_weighs_the_same() {
    for (file, volume, centre) in [
        (
            &include_bytes!("fixtures/far/spline-barrel.step")[..],
            1_743.206_93,
            [0.0; 3],
        ),
        (
            &include_bytes!("fixtures/far/turned-egg.step")[..],
            161.946_452,
            [0.0, 0.0, -1.904_717_5],
        ),
    ] {
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(file, &sha256_hex(file), &step, Default::default(), dec).unwrap();
        let written = write_opened(&opened, 0, dec).unwrap();
        weighs(&written.bytes, volume, centre);
    }
}

/// An egg at the origin beside a drilled plate 70 km away. Each body is read where its own
/// numbers hold it: the middle of the two is near neither.
#[test]
fn a_part_far_off_says_nothing_of_the_part_beside_it() {
    let file = include_bytes!("fixtures/far/egg-beside-a-far-plate.step");
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = open_step(file, &sha256_hex(file), &step, Default::default(), dec).unwrap();
    for (index, volume) in [213.347_65, 8_839.734_6].into_iter().enumerate() {
        let (weight, _) = weigh_opened(&opened, index, 1e-6, dec).unwrap();
        let found = weight.volume;
        assert!(
            (found.value - volume).abs() <= found.error + 1e-6 * volume,
            "{found:?} for {volume}"
        );
        assert!(opened.unsure_side(index).is_none());
    }
}
