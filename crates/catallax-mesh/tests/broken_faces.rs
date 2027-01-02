//! A surface body opens without the faces no one can read: one on an edge that does
//! not close, a speck shorter than any gap that is closed, and one on an edge that
//! the file writes with no curve and no sense.
#[path = "common/drawing.rs"]
mod drawing;

use catallax_import::tolerant::Change;
use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;

#[test]
fn a_surface_body_opens_without_its_broken_faces() {
    let opened = drawing::unproved(include_bytes!(
        "fixtures/sheet-with-a-broken-face-and-a-speck.step"
    ));
    let mut left: Vec<&str> = opened.bodies()[0]
        .changes()
        .iter()
        .filter_map(|change| match change {
            Change::FacesLeftOut { faces, .. } => Some(faces),
            _ => None,
        })
        .flatten()
        .map(|face| face.face.as_str())
        .collect();
    left.sort_unstable();
    assert_eq!(left, ["#48", "#63", "#68"]);
    let preview = drawing::of_opened(
        &opened,
        0,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(preview.omitted.is_empty(), "{:?}", preview.omitted);
    assert!(
        preview
            .triangles
            .iter()
            .all(|triangle| triangle.face == "#30")
    );
}
