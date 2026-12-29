//! What the one reader makes of files that break a rule of STEP or lack a piece,
//! and that no later step is needed for it. The fixtures in `fixtures/reading`
//! come from tools/research/step_repair_fixtures.py.

use std::sync::Arc;

use catallax_import::{
    Face,
    direct::DirectSolid,
    sha256_hex,
    tolerant::{
        admission::TolerantSolid,
        healing::HealingChange,
        opened::{BodyView, OpenedStep, Tier, open_step},
    },
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::BodyKind;

fn open(bytes: &[u8]) -> OpenedStep {
    with_operation_budget(20_000_000, || {
        open_step(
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

/// The kind and the number of faces of an exact body.
fn exact(file: &OpenedStep) -> (BodyKind, usize) {
    let Some(BodyView::Certified { model, body }) = file.body(0) else {
        panic!("{:?}", file.bodies()[0]);
    };
    (model.body(body).kind, model.faces_of_body(body).len())
}

fn measured(file: &OpenedStep) -> &TolerantSolid {
    let Some(BodyView::Tolerant { import, body }) = file.body(0) else {
        panic!("{:?}", file.bodies()[0]);
    };
    &import.bodies()[body]
}

/// A face whose bounds meet at a corner is one loop that passes it twice. No
/// geometry moves, so the solid is exact, and an edit works on the joined face.
#[test]
fn bounds_that_touch_at_a_corner_are_one_loop() {
    let source = include_str!("fixtures/reading/pocket-touching-top-rim.step");
    let rotated = source.replace(
        "EDGE_LOOP('',(#100,#101,#102,#103,#104))",
        "EDGE_LOOP('',(#101,#102,#103,#104,#100))",
    );
    // The two bounds name the corner they share by two vertices.
    let aliased = rotated
        .replace("#82=EDGE_CURVE('',#48", "#82=EDGE_CURVE('',#300")
        .replace("#94=EDGE_CURVE('',#88,#48", "#94=EDGE_CURVE('',#88,#300")
        .replace("#188=EDGE_CURVE('',#48", "#188=EDGE_CURVE('',#300")
        .replace(
            "#48=VERTEX_POINT('',#47);",
            "#48=VERTEX_POINT('',#47);\n#300=VERTEX_POINT('',#47);",
        );
    for source in [source, &rotated, &aliased] {
        let file = open(source.as_bytes());
        assert_eq!(exact(&file), (BodyKind::Solid, 9));
        assert_eq!(file.bodies()[0].tier(), Tier::ValidSolid);
        let direct = DirectSolid::from_opened(Arc::new(file), 0, &mut Decider::default()).unwrap();
        let bounds = |faces: &[Face]| {
            let face = faces.iter().find(|face| face.name == "#112").unwrap();
            face.loops.len()
        };
        assert_eq!(bounds(direct.source_faces()), 2);
        assert_eq!(bounds(direct.faces()), 1);
    }
}

/// Whether a sheet is closed is what its edges say, not what its file says.
#[test]
fn an_open_sheet_declared_closed_is_an_exact_sheet() {
    let source =
        include_str!("fixtures/surface-square.step").replace("#31=OPEN_SHELL", "#31=CLOSED_SHELL");
    let file = open(source.as_bytes());
    assert_eq!(exact(&file), (BodyKind::Surface, 1));
    assert_eq!(file.bodies()[0].tier(), Tier::SurfaceBody);
}

/// A surface model whose shell has a boundary opens as a sheet that states its
/// gaps, is written as a sheet and opens again as one.
#[test]
fn a_sheet_with_gaps_opens_and_is_written_as_a_sheet() {
    let corner = include_str!("fixtures/sheet-vertex-off-its-plane.step");
    let declared_closed = corner.replace("#64=OPEN_SHELL", "#64=CLOSED_SHELL");
    for (source, faces) in [
        (corner, 2),
        (&declared_closed, 2),
        (
            include_str!("fixtures/half-cylinder-sheet-below-its-seam.step"),
            1,
        ),
        (include_str!("fixtures/tube-band-rim-off-its-axis.step"), 1),
    ] {
        let file = open(source.as_bytes());
        assert_eq!(file.bodies()[0].tier(), Tier::SurfaceBody);
        assert_eq!(measured(&file).kind(), BodyKind::Surface);
        assert_eq!(measured(&file).counts().faces, faces);
        let written = file.export_step_document(&mut Decider::default()).unwrap();
        let text = std::str::from_utf8(written.bytes()).unwrap();
        assert!(text.contains("OPEN_SHELL") && !text.contains("MANIFOLD_SOLID_BREP"));
        let again = open(written.bytes());
        assert_eq!(again.bodies()[0].tier(), Tier::SurfaceBody);
    }
}

/// The faces a body opened without, and why.
fn left_out(file: &OpenedStep) -> Vec<(&str, &str)> {
    let changes = file.bodies()[0].changes().iter();
    let faces = changes.filter_map(|change| match change {
        HealingChange::FacesLeftOut { faces, .. } => Some(faces),
        _ => None,
    });
    faces
        .flatten()
        .map(|left| (left.face.as_str(), left.why.as_str()))
        .collect()
}

/// A flange that hangs on one edge of a box is no part of its shell. The box opens
/// as the solid it is, exact but for the face that is missing from it.
#[test]
fn a_stray_face_does_not_cost_the_solid() {
    let file = open(include_bytes!("fixtures/reading/box-with-flange.step"));
    assert_eq!(exact(&file), (BodyKind::Solid, 6));
    assert_eq!(file.bodies()[0].tier(), Tier::RepairedSolid);
    assert!(file.bodies()[0].approximate());
    assert_eq!(
        left_out(&file),
        [("#179", "it is no part of a closed shell")]
    );
    let direct = DirectSolid::from_opened(Arc::new(file), 0, &mut Decider::default()).unwrap();
    assert!(direct.faces().iter().all(|face| face.name != "#179"));
}

/// A face on a surface nothing here reads, or on one shrunk to a point, is left
/// out by name, and the others open.
#[test]
fn an_unreadable_face_does_not_cost_the_others() {
    let source = include_str!("fixtures/reading/box-face-on-unread-surface.step");
    let shrunk = source.replace(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#142,$,#143,1.,$)",
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#142,$,#143,0.,$)",
    );
    let unknown = source.replace("SURFACE_REPLICA", "USER_DEFINED_SURFACE");
    for (source, kind) in [
        (&shrunk, "SURFACE_REPLICA"),
        (&unknown, "USER_DEFINED_SURFACE"),
    ] {
        let file = open(source.as_bytes());
        let [(face, why)] = left_out(&file)[..] else {
            panic!("{kind}: {:?}", file.bodies()[0]);
        };
        assert!(face == "#152" && why.contains(kind), "{face}: {why}");
        assert_eq!(exact(&file), (BodyKind::Surface, 5));
        assert_eq!(file.bodies()[0].tier(), Tier::SurfaceBody);
        assert!(file.bodies()[0].approximate());
    }
}

/// A spline that ends short of its face's corners, and one whose seam lies inside
/// a face, are read as they are, with the distance to the corners stated.
#[test]
fn a_spline_face_need_not_reach_its_corners() {
    for (source, faces) in [
        (
            &include_bytes!("fixtures/reading/twisted-roof-short-of-its-trims.step")[..],
            6,
        ),
        (
            &include_bytes!("fixtures/reading/tube-seam-inside-a-face.step")[..],
            5,
        ),
    ] {
        let file = open(source);
        assert_eq!(file.bodies()[0].tier(), Tier::TolerantSolid);
        assert_eq!(measured(&file).counts().faces, faces);
        assert!(left_out(&file).is_empty());
    }
}
