//! Exact source repairs tried after the strict build refuses a body: bounds
//! that touch at a vertex joined into one loop, a spline patch continued to
//! its face's corners, and a face on an unread surface left out of a surface
//! body. The fixtures come from tools/research/step_repair_fixtures.py.

use catallax_import::{
    Surface,
    direct::DirectSolid,
    sha256_hex,
    tolerant::opened::{self, BodyView, PatchSide, SourceRepair, Tier},
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::BodyKind;
use std::sync::Arc;

fn open(name: &str) -> opened::OpenedStep {
    let path = format!(
        "{}/tests/fixtures/repairs/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    open_bytes(&std::fs::read(path).unwrap())
}

fn open_bytes(bytes: &[u8]) -> opened::OpenedStep {
    // The native admission after a leave-out spends what it is given; the
    // checked repairs themselves need well under this.
    with_operation_budget(2_000_000, || {
        opened::open_step(
            bytes,
            &sha256_hex(bytes),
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
    let direct = DirectSolid::from_opened(Arc::new(file), 0, &mut Decider::default()).unwrap();
    let loop_count = |faces: &[catallax_import::Face]| {
        faces
            .iter()
            .find(|face| face.name == "#112")
            .unwrap()
            .loops
            .len()
    };
    assert_eq!(loop_count(direct.source_faces()), 2);
    assert_eq!(loop_count(direct.faces()), 1);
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
    let extended = |side, share: &str| SourceRepair::ExtendedPatch {
        face: "#148".into(),
        side,
        share_of_end_span: share.into(),
    };
    assert_eq!(
        body.source_repairs(),
        [
            extended(PatchSide::UMin, "1/62"),
            extended(PatchSide::UMax, "1/62"),
        ]
    );
    let direct = DirectSolid::from_opened(Arc::new(file), 0, &mut Decider::default()).unwrap();
    let domain = |faces: &[catallax_import::Face]| {
        let face = faces.iter().find(|face| face.name == "#148").unwrap();
        let Surface::BSpline(patch) = &face.surface else {
            panic!("expected the spline roof");
        };
        patch.geometry.domain()[0].map(ToString::to_string)
    };
    assert_eq!(domain(direct.source_faces()), ["0", "1"]);
    assert_eq!(domain(direct.faces()), ["-1/62", "63/62"]);
}

#[test]
fn a_degree_one_patch_reaches_a_trim_less_than_a_nanometre_past_its_knot() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("9.84375,0.,10.", "9.99999999999,0.,10.")
        .replace("9.84375,10.,11.96875", "9.99999999999,10.,11.999999999998");
    let file = open_bytes(source.as_bytes());
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 6));
    assert!(
        file.bodies()[0]
            .source_repairs()
            .contains(&SourceRepair::ExtendedPatch {
                face: "#148".into(),
                side: PatchSide::UMax,
                share_of_end_span: "1/984374999999".into(),
            })
    );
}

#[test]
fn a_degree_one_patch_cannot_use_the_opposite_extension_to_raise_its_cap() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("9.84375,0.,10.", "9.525,0.,10.")
        .replace("9.84375,10.,11.96875", "9.525,10.,11.905");
    let file = open_bytes(source.as_bytes());
    assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
    let [SourceRepair::LeftOutFace { face, .. }] = file.bodies()[0].source_repairs() else {
        panic!("the roof beyond the extension cap must be left out");
    };
    assert_eq!(face, "#148");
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

#[test]
fn a_face_with_an_unsupported_carrier_entity_is_left_out_after_a_read_refusal() {
    let source = include_str!("fixtures/repairs/box-face-on-unread-surface.step")
        .replace("SURFACE_REPLICA", "USER_DEFINED_SURFACE");
    let file = open_bytes(source.as_bytes());
    assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
    let [SourceRepair::LeftOutFace { face, refusal }] = file.bodies()[0].source_repairs() else {
        panic!("expected one left-out face");
    };
    assert_eq!(face, "#152");
    assert!(refusal.contains("#145"));
}
