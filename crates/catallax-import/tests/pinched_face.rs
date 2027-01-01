//! A face whose one boundary passes a corner twice, as one round a pole of its
//! surface does, is one boundary in a result too where no curve crosses it. Parted
//! there into two rings, each would close across the turn of the surface, where a
//! reader may take the face for another part of it.

use catallax_import::tolerant::edit::{BooleanKind, DrillBand, EditSolid};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::StepId;

#[test]
fn a_hole_leaves_a_face_through_one_corner_twice_as_it_was() {
    let bytes = include_bytes!("fixtures/bar-cut-on-a-slant-through-its-base.step");
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let dec = &mut Decider::default();
    let opened = open_step(bytes, &sha, &part, Default::default(), dec).unwrap();
    let solid = EditSolid::of_opened(&opened, &part, None, dec).unwrap();
    // Into the base, which leaves the round face as it was.
    let band = DrillBand {
        depth: [0.0, 1.0],
        radius: [0.5, 0.5],
        wall: Vec::new(),
        end: Vec::new(),
    };
    let drill = EditSolid::drill([-2.0, 0.0, 0.0], [0.0, 0.0, 1.0], &[band], &[]).unwrap();
    let drilled = solid.boolean(&drill, BooleanKind::Subtract, dec);
    // Three faces of the bar and two of the hole: the round face is still one.
    let (model, body) = drilled.expect("drilled").to_model(dec).unwrap();
    assert_eq!(model.faces_of_body(body).len(), 5);
}
