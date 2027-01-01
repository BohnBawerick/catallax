//! A face whose two sides keep to one way has no width to draw. Its sides are
//! still joined, so the faces beside it meet.
#[path = "common/drawing.rs"]
mod drawing;

use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;
use std::collections::BTreeMap;

#[test]
fn a_face_without_width_closes_the_drawing() {
    let opened = drawing::unproved(include_bytes!(
        "fixtures/face-without-width-on-a-circle.step"
    ));
    let preview = drawing::of_opened(
        &opened,
        0,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(preview.omitted.is_empty(), "{:?}", preview.omitted);
    // Every side of a triangle is run as often one way as the other.
    let mut sides = BTreeMap::new();
    for triangle in &preview.triangles {
        let [a, b, c] = triangle.vertices;
        for (a, b) in [(a, b), (b, c), (c, a)] {
            *sides.entry((a.min(b), a.max(b))).or_insert(0) += if a < b { 1 } else { -1 };
        }
    }
    assert!(sides.values().all(|runs| *runs == 0));
}
