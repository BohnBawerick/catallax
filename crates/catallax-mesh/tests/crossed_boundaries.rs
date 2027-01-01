//! Faces whose boundaries cross by less than a drawing shows are drawn.
#[path = "common/drawing.rs"]
mod drawing;

use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;

fn whole(source: &[u8]) {
    let opened = drawing::unproved(source);
    let preview = drawing::of_opened(
        &opened,
        0,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(preview.omitted.is_empty(), "{:?}", preview.omitted);
    assert!(!preview.triangles.is_empty());
}

#[test]
fn a_hole_whose_sides_cross_beside_its_tip_is_drawn() {
    whole(include_bytes!(
        "fixtures/slot-sides-crossed-at-its-tip.step"
    ));
}
