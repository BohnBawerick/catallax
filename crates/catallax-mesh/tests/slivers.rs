//! A sheet of one face thinner than a gap that may be closed is drawn: its sides are
//! not sewn to each other, which would leave the face with no area.
#[path = "common/drawing.rs"]
mod drawing;

use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;

#[test]
fn a_sliver_sheet_keeps_its_three_sides_and_is_drawn() {
    let opened = drawing::unproved(include_bytes!("fixtures/sliver-sheet.step"));
    assert!(opened.bodies()[0].changes().is_empty());
    let preview = drawing::of_opened(
        &opened,
        0,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(preview.omitted.is_empty(), "{:?}", preview.omitted);
    assert!(!preview.triangles.is_empty());
    assert_eq!(preview.edges.len(), 3);
}
