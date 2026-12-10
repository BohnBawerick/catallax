//! Exact source repairs tried after the strict build refuses a body: bounds
//! that touch at a vertex joined into one loop, a spline patch continued to
//! its face's corners, and a face on an unread surface left out of a surface
//! body. The fixtures come from tools/research/step_repair_fixtures.py.

use catallax_import::{
    sha256_hex,
    tolerant::opened::{self, BodyView, PatchSide, SourceRepair, Tier},
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::BodyKind;

fn open(name: &str) -> opened::OpenedStep {
    let path = format!(
        "{}/tests/fixtures/repairs/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    let bytes = std::fs::read(path).unwrap();
    // The native admission after a leave-out spends what it is given; the
    // checked repairs themselves need well under this.
    with_operation_budget(2_000_000, || {
        opened::open_step(
            &bytes,
            &sha256_hex(&bytes),
            &StepId::new("source").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    })
    .0
    .unwrap()
}

fn checked_kind(file: &opened::OpenedStep) -> (BodyKind, usize) {
    let Some(BodyView::Certified { model, body }) = file.body(0) else {
        panic!("a checked body is required");
    };
    (model.body(body).kind, model.faces_of_body(body).len())
}

#[test]
fn a_hole_touching_the_outer_rim_becomes_one_loop_through_the_vertex_twice() {
    let file = open("pocket-touching-top-rim.step");
    assert!(
        file.first_refusal().is_some(),
        "the bounds as written refuse"
    );
    let body = &file.bodies()[0];
    assert_eq!(body.tier(), Tier::RepairedSolid);
    assert!(!body.approximate(), "joining bounds moves no geometry");
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 9));
    assert_eq!(
        body.source_repairs(),
        [SourceRepair::JoinedTouchingLoops {
            face: "#112".into(),
            vertices: vec!["#48".into()],
        }]
    );
}

#[test]
fn a_patch_short_of_its_trims_is_continued_exactly_to_the_corners() {
    let file = open("twisted-roof-short-of-its-trims.step");
    assert!(
        file.first_refusal().is_some(),
        "the patch as written refuses"
    );
    let body = &file.bodies()[0];
    assert_eq!(body.tier(), Tier::RepairedSolid);
    assert!(
        body.approximate(),
        "the continued strip is not source geometry"
    );
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 6));
    // The written patch spans 62/64 of the roof: 1/62 of it reaches the low
    // corners, then 1/63 of the continued span reaches the high ones.
    let extended = |side, share: &str| SourceRepair::ExtendedPatch {
        face: "#148".into(),
        side,
        share_of_end_span: share.into(),
    };
    assert_eq!(
        body.source_repairs(),
        [
            extended(PatchSide::UMin, "1/62"),
            extended(PatchSide::UMax, "1/63"),
        ]
    );
}

#[test]
fn a_face_on_an_unread_surface_is_left_out_of_a_named_surface_body() {
    let file = open("box-face-on-unread-surface.step");
    let body = &file.bodies()[0];
    assert_eq!(body.tier(), Tier::SurfaceBody);
    assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
    let [SourceRepair::LeftOutFace { face, refusal }] = body.source_repairs() else {
        panic!("one left-out face is required: {:?}", body.source_repairs());
    };
    assert_eq!(face, "#152");
    assert!(refusal.starts_with("import.geometry-mapping-required"));
}
