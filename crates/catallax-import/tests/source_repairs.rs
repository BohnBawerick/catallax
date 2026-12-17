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
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::BodyKind;
use std::sync::Arc;

type StepOpener = fn(
    &[u8],
    &str,
    &StepId,
    catallax_import::tolerant::ToleranceOptions,
    &mut Decider,
) -> Result<opened::OpenedStep, catallax_import::tolerant::Error>;

fn open(name: &str) -> opened::OpenedStep {
    let path = format!(
        "{}/tests/fixtures/repairs/{name}",
        env!("CARGO_MANIFEST_DIR")
    );
    open_bytes(&std::fs::read(path).unwrap())
}

fn open_bytes(bytes: &[u8]) -> opened::OpenedStep {
    open_using(bytes, opened::open_step)
}

fn open_using(bytes: &[u8], opener: StepOpener) -> opened::OpenedStep {
    with_operation_budget(20_000_000, || {
        opener(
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
        panic!(
            "a checked body is required: {:?}, native work {}",
            file.bodies()[0].refusal(),
            file.native_admission_work_used()
        );
    };
    (model.body(body).kind, model.faces_of_body(body).len())
}

#[test]
fn a_hole_touching_the_outer_rim_becomes_one_loop_through_the_vertex_twice() {
    let source = include_str!("fixtures/repairs/pocket-touching-top-rim.step");
    let rotated = source.replace(
        "EDGE_LOOP('',(#100,#101,#102,#103,#104))",
        "EDGE_LOOP('',(#101,#102,#103,#104,#100))",
    );
    let aliased = rotated
        .replace("#82=EDGE_CURVE('',#48", "#82=EDGE_CURVE('',#300")
        .replace("#94=EDGE_CURVE('',#88,#48", "#94=EDGE_CURVE('',#88,#300")
        .replace("#188=EDGE_CURVE('',#48", "#188=EDGE_CURVE('',#300")
        .replace(
            "#48=VERTEX_POINT('',#47);",
            "#48=VERTEX_POINT('',#47);\n#300=VERTEX_POINT('',#47);",
        );
    assert_joined_pocket(open_bytes(source.as_bytes()), &["#48"]);
    assert_joined_pocket(open_bytes(rotated.as_bytes()), &["#48"]);
    assert_joined_pocket(open_bytes(aliased.as_bytes()), &["#300", "#48"]);
}

fn assert_joined_pocket(file: opened::OpenedStep, vertices: &[&str]) {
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
            vertices: vertices.iter().map(ToString::to_string).collect(),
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
fn a_joined_pocket_keeps_its_projected_bottom_in_the_editor() {
    let source = include_str!("fixtures/repairs/pocket-touching-top-rim.step")
        .replace(
            "#4=LINE('',#3,#2);",
            "#4=B_SPLINE_CURVE_WITH_KNOTS('',1,(#5,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);",
        )
        .replace(
            "#29=CARTESIAN_POINT('',(0.,0.,0.));",
            "#29=CARTESIAN_POINT('',(0.,0.,0.000001));",
        );
    let file = open_using(source.as_bytes(), opened::open_checked_step);
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 9));
    assert!(matches!(
        file.bodies()[0].source_repairs(),
        [SourceRepair::JoinedTouchingLoops { face, .. }] if face == "#112"
    ));
    let mut dec = Decider::default();
    let direct = DirectSolid::from_opened(Arc::new(file), 0, &mut dec).unwrap();
    for (faces, z) in [(direct.source_faces(), "0"), (direct.faces(), "0.000001")] {
        let bottom = faces.iter().find(|face| face.name == "#40").unwrap();
        let expected = Rational::parse(z).unwrap();
        assert_eq!(bottom.loops[0].edges.len(), 4);
        for edge in &bottom.loops[0].edges {
            assert_eq!(edge.start.point[2], expected);
            assert_eq!(edge.end.point[2], expected);
        }
    }
}

#[test]
fn an_open_sheet_declared_closed_stays_a_surface_and_keeps_the_source_declaration() {
    let source =
        include_str!("fixtures/surface-square.step").replace("#31=OPEN_SHELL", "#31=CLOSED_SHELL");
    let file = open_bytes(source.as_bytes());
    assert_eq!(checked_kind(&file), (BodyKind::Surface, 1));
    let original = file
        .source()
        .body_definition(0, &mut Decider::default())
        .unwrap();
    assert!(original.surface_models[0].shells[0].closed);
    assert_eq!(
        file.bodies()[0].source_repairs(),
        [SourceRepair::OpenedSheet {
            shell: "#31".into()
        }]
    );
}

/// D5: a surface model whose rounded decimals keep the strict build from
/// proving its incidence opens as a numerical surface body. The vertex both
/// faces share is off both planes, so leaving a face out cannot rescue the
/// other. Both openers take the sheet, under either shell declaration, and
/// the selected document writes it under its source name.
#[test]
fn a_sheet_with_a_vertex_off_its_plane_opens_as_a_numerical_surface_body() {
    let open_sheet = include_str!("fixtures/sheet-vertex-off-its-plane.step");
    let declared_closed = open_sheet.replace("#64=OPEN_SHELL", "#64=CLOSED_SHELL");
    // A lone FACE_BOUND is the outer boundary; healing keeps its winding.
    let unmarked = open_sheet.replace("FACE_OUTER_BOUND", "FACE_BOUND");
    for source in [open_sheet.to_owned(), declared_closed, unmarked] {
        let strict = catallax_import::read_step(source.as_bytes()).unwrap();
        assert!(
            catallax_import::build_file(&mut catallax_topology::Model::new(), &strict, None)
                .is_err(),
            "the strict build must refuse the vertex off its plane"
        );
        let checked = open_using(source.as_bytes(), opened::open_checked_step);
        let file = open_bytes(source.as_bytes());
        for file in [&checked, &file] {
            let outcome = &file.bodies()[0];
            assert_eq!(outcome.tier(), Tier::SurfaceBody, "{outcome:?}");
            assert!(outcome.approximate());
            let Some(BodyView::Numerical(body)) = file.body(0) else {
                panic!("expected a numerical sheet, got {outcome:?}");
            };
            assert_eq!(body.kind(), BodyKind::Surface);
            assert_eq!(body.counts().faces, 2);
        }
        let selected = file.export_step_document(&mut Decider::default()).unwrap();
        let text = std::str::from_utf8(selected.bytes()).unwrap();
        assert!(text.contains("SHELL_BASED_SURFACE_MODEL('#65'"), "{text}");
        assert!(!text.contains("MANIFOLD_SOLID_BREP"));
        // The written sheet opens again as a two-face surface body.
        let reopened = open_bytes(selected.bytes());
        let outcome = &reopened.bodies()[0];
        assert_eq!(outcome.tier(), Tier::SurfaceBody, "{outcome:?}");
        let faces = match reopened.body(0) {
            Some(BodyView::Numerical(body)) if body.kind() == BodyKind::Surface => {
                body.counts().faces
            }
            Some(BodyView::Certified { model, body })
                if model.body(body).kind == BodyKind::Surface =>
            {
                model.faces_of_body(body).len()
            }
            _ => panic!("expected the written sheet to reopen, got {outcome:?}"),
        };
        assert_eq!(faces, 2);
    }
}

/// A loop traced from the seam of a cylinder backwards lies below u = 0. The
/// numerical sheet keeps its trims one turn up, in the chart's natural turn,
/// where OpenCASCADE's face check accepts the written face.
#[test]
fn a_half_cylinder_traced_below_its_seam_keeps_its_trims_in_the_natural_turn() {
    let source = include_str!("fixtures/half-cylinder-sheet-below-its-seam.step");
    let file = open_bytes(source.as_bytes());
    let outcome = &file.bodies()[0];
    let Some(BodyView::Numerical(body)) = file.body(0) else {
        panic!("expected a numerical sheet, got {outcome:?}");
    };
    assert_eq!(body.kind(), BodyKind::Surface);
    let [face] = body.definition().faces.as_slice() else {
        panic!("expected one face");
    };
    let u: Vec<_> = face
        .loops
        .iter()
        .flatten()
        .flat_map(|trim| &trim.uv)
        .map(|point| point[0].to_f64_nearest())
        .collect();
    let (low, high) = u
        .iter()
        .fold((f64::MAX, f64::MIN), |(l, h), &x| (l.min(x), h.max(x)));
    assert!(
        (low - std::f64::consts::PI).abs() < 1e-9 && (high - std::f64::consts::TAU).abs() < 1e-9,
        "{u:?}"
    );
}

/// Rounded decimals leave a tube's rim coaxial with its wall only within a
/// small distance. The band still joins its rims with a derived seam and
/// opens as a one-face numerical surface body.
#[test]
fn a_tube_band_with_a_rim_just_off_its_axis_opens_as_a_numerical_sheet() {
    let source = include_str!("fixtures/tube-band-rim-off-its-axis.step");
    let file = open_bytes(source.as_bytes());
    let outcome = &file.bodies()[0];
    let Some(BodyView::Numerical(body)) = file.body(0) else {
        panic!("expected a numerical sheet, got {outcome:?}");
    };
    assert_eq!(body.kind(), BodyKind::Surface);
    assert_eq!(body.counts().faces, 1);
    let [face] = body.definition().faces.as_slice() else {
        panic!("expected one face");
    };
    // Two rims and the derived seam, used once each way.
    assert_eq!(face.loops.iter().map(Vec::len).collect::<Vec<_>>(), [4]);
}

#[test]
fn a_three_use_edge_keeps_the_box_and_a_named_surface_in_one_prototype() {
    let source = include_bytes!("fixtures/repairs/box-with-flange.step");
    let checked = open_using(source, opened::open_checked_step);
    let file = open_bytes(source);
    for file in [&checked, &file] {
        assert_eq!(checked_kind(file), (BodyKind::Solid, 6));
        let [(name, id)] = file.bodies()[0].separated_surfaces() else {
            panic!("expected the flange as a separate surface");
        };
        assert_eq!(name, "#181 surface #179");
        let Some(BodyView::Certified { model, .. }) = file.body(0) else {
            unreachable!()
        };
        assert_eq!(model.body(*id).kind, BodyKind::Surface);
        assert_eq!(model.counts(*id).faces, 1);
    }
    let selected = file.export_step_document(&mut Decider::default()).unwrap();
    assert_eq!(selected.bodies()[0].roots.len(), 2);
    assert_eq!(selected.bodies()[0].counts[0], 7);
    assert!(
        std::str::from_utf8(selected.bytes())
            .unwrap()
            .contains("SHELL_BASED_SURFACE_MODEL('#181 surface #179'")
    );
}

#[test]
fn a_closed_patch_moves_its_seam_to_the_edge_of_the_crossing_face() {
    let file = open("tube-seam-inside-a-face.step");
    let Some(BodyView::Numerical(body)) = file.body(0) else {
        panic!("expected a checked tube, got {:?}", file.bodies()[0]);
    };
    assert_eq!(body.kind(), BodyKind::Solid);
    assert_eq!(body.definition().faces.len(), 5);
    assert_eq!(
        file.bodies()[0].source_repairs(),
        [SourceRepair::MovedSeam {
            face: "#137".into(),
            axis: 0,
            knot: "1".into(),
        }]
    );
    catallax_step::numerical::build(body, &Default::default(), &mut Decider::default()).unwrap();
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
fn a_roof_short_in_both_parameters_reaches_all_four_trim_corners() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("0.15625,0.,10.", "0.15625,0.15625,10.00048828125")
        .replace("0.15625,10.,10.03125", "0.15625,9.84375,10.03076171875")
        .replace("9.84375,0.,10.", "9.84375,0.15625,10.03076171875")
        .replace("9.84375,10.,11.96875", "9.84375,9.84375,11.93798828125");
    let file = open_bytes(source.as_bytes());
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 6));
    assert_eq!(
        file.bodies()[0].source_repairs(),
        [
            PatchSide::UMin,
            PatchSide::UMax,
            PatchSide::VMin,
            PatchSide::VMax
        ]
        .map(|side| SourceRepair::ExtendedPatch {
            face: "#148".into(),
            side,
            share_of_end_span: "1/62".into()
        })
    );
}

#[test]
fn a_linear_patch_reaches_a_trim_less_than_a_nanometre_past_its_knot() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("9.84375,0.,10.", "9.99999999999,0.,10.")
        .replace("9.84375,10.,11.96875", "9.99999999999,10.,11.999999999998");
    let quadratic = source
        .replace(
            "#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4))",
            "#201=CARTESIAN_POINT('',(5.078124999995,0.,10.));\n#202=CARTESIAN_POINT('',(5.078124999995,10.,11.015624999999));\n#5=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#1,#2),(#201,#202),(#3,#4))",
        )
        .replace(".F.,(2,2),(2,2),(0.,1.)", ".F.,(3,3),(2,2),(0.,1.)");
    for source in [source, quadratic] {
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
}

#[test]
fn a_nonlinear_patch_reaches_a_trim_at_a_small_exact_overrun() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("0.15625,0.,10.", "0.0000000009,0.,10.")
        .replace("0.15625,10.,10.03125", "0.0000000009,10.,10.00000000018")
        .replace("9.84375,0.,10.", "10.,0.,10.")
        .replace("9.84375,10.,11.96875", "10.,10.,12.")
        .replace(
            "#5=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#1,#2),(#3,#4))",
            "#201=CARTESIAN_POINT('',(4.5000000005,0.,10.));\n#202=CARTESIAN_POINT('',(4.5000000005,10.,10.9000000001));\n#5=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#1,#2),(#201,#202),(#3,#4))",
        )
        .replace(".F.,(2,2),(2,2),(0.,1.)", ".F.,(3,3),(2,2),(0.,1.)");
    let file = open_using(source.as_bytes(), opened::open_checked_step);
    assert_eq!(checked_kind(&file), (BodyKind::Solid, 6));
    assert!(file.bodies()[0].checked_refusal().is_some());
    assert!(file.bodies()[0].refusal().is_none());
    assert!(file.bodies()[0].upgrade_refusal().is_none());
    assert_eq!(
        file.bodies()[0].source_repairs(),
        [SourceRepair::ExtendedPatch {
            face: "#148".into(),
            side: PatchSide::UMin,
            share_of_end_span: "1/9999999999".into(),
        }]
    );
}

#[test]
fn a_degree_one_patch_cannot_use_the_opposite_extension_to_raise_its_cap() {
    let source = include_str!("fixtures/repairs/twisted-roof-short-of-its-trims.step")
        .replace("9.84375,0.,10.", "9.525,0.,10.")
        .replace("9.84375,10.,11.96875", "9.525,10.,11.905");
    let file = open_using(source.as_bytes(), opened::open_checked_step);
    assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
    let [SourceRepair::LeftOutFace { face, .. }] = file.bodies()[0].source_repairs() else {
        panic!("the roof beyond the extension cap must be left out");
    };
    assert_eq!(face, "#148");
}

#[test]
fn a_face_on_an_unread_surface_is_left_out_of_a_named_surface_body() {
    let source = include_str!("fixtures/repairs/box-face-on-unread-surface.step");
    let zero_scale = source.replace(
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#142,$,#143,1.,$)",
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D('','',$,#142,$,#143,0.,$)",
    );
    let checked = open_using(source.as_bytes(), opened::open_checked_step);
    let default = open_bytes(zero_scale.as_bytes());
    let failure = default
        .tolerant_admission()
        .unwrap()
        .body_failure(0)
        .unwrap();
    assert!(!failure.resource_limited());
    for file in [checked, default] {
        let body = &file.bodies()[0];
        assert_eq!(body.tier(), Tier::SurfaceBody);
        assert!(body.refusal().is_none());
        assert!(body.checked_refusal().is_some());
        assert!(body.upgrade_refusal().is_none());
        assert!(body.first_blocker().is_none());
        assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
        let [SourceRepair::LeftOutFace { face, refusal }] = body.source_repairs() else {
            panic!("one left-out face is required: {:?}", body.source_repairs());
        };
        assert_eq!(face, "#152");
        assert!(refusal.starts_with("import.geometry-mapping-required"));
    }
}

#[test]
fn strict_incidence_refusals_leave_out_each_named_face() {
    let source = include_str!("fixtures/repairs/box-face-on-unread-surface.step")
        .replace(
            "#137=CARTESIAN_POINT('',(10.,0.,0.));",
            "#137=CARTESIAN_POINT('',(1000.,0.,0.));",
        )
        .replace(
            "ADVANCED_FACE('right',(#151),#145",
            "ADVANCED_FACE('right',(#151),#141",
        );
    let twice = source.replace(
        "#69=CARTESIAN_POINT('',(0.,0.,30.));",
        "#69=CARTESIAN_POINT('',(0.,0.,1000.));",
    );
    for (source, removed) in [(source, &["#152"][..]), (twice, &["#80", "#152"][..])] {
        let file = open_using(source.as_bytes(), opened::open_checked_step);
        assert_eq!(checked_kind(&file), (BodyKind::Surface, 6 - removed.len()));
        let faces: Vec<_> = file.bodies()[0]
            .source_repairs()
            .iter()
            .map(|repair| {
                let SourceRepair::LeftOutFace { face, .. } = repair else {
                    panic!("expected a left-out face");
                };
                face.as_str()
            })
            .collect();
        assert_eq!(faces, removed);
    }
}

#[test]
fn a_face_with_an_unsupported_carrier_entity_is_left_out_after_a_read_refusal() {
    let source = include_str!("fixtures/repairs/box-face-on-unread-surface.step")
        .replace("SURFACE_REPLICA", "USER_DEFINED_SURFACE");
    for opener in [opened::open_step, opened::open_checked_step] {
        let file = open_using(source.as_bytes(), opener);
        assert_eq!(checked_kind(&file), (BodyKind::Surface, 5));
        let [SourceRepair::LeftOutFace { face, refusal }] = file.bodies()[0].source_repairs()
        else {
            panic!("expected one left-out face");
        };
        assert_eq!(face, "#152");
        assert!(refusal.contains("#145"));
    }
}

#[test]
fn checked_open_refuses_an_unsupported_shell() {
    use catallax_import::{ImportRefusal, tolerant::Error};

    let source = include_str!("fixtures/repairs/box-face-on-unread-surface.step")
        .replace("CLOSED_SHELL", "USER_DEFINED_SHELL");
    let result = opened::open_checked_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        &StepId::new("source").unwrap(),
        Default::default(),
        &mut Decider::default(),
    );
    let Err(error) = result else {
        panic!("an unsupported shell must refuse checked opening");
    };
    assert!(
        matches!(
            error,
            Error::Source(ImportRefusal::Unsupported { ref entity, .. }) if entity == "#153"
        ),
        "{error:?}"
    );
}
