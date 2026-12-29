//! A part placed more than once, opened and exported.

mod common;

use std::collections::BTreeSet;
use std::sync::Arc;

use catallax_import::{
    direct::DirectSolid, geometry_source::ParsedStep, sha256_hex, tolerant::opened,
};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use common::{BoxFixture, r};

struct RepeatedFixture {
    source: String,
    prototype: u64,
    base: u64,
}

fn repeated_fixture(unit: common::Unit, with_orphan: bool) -> RepeatedFixture {
    let mut prototype_box = BoxFixture::new(["2", "3", "4"]);
    prototype_box.unit = unit;
    let mut boxes = vec![prototype_box];
    if with_orphan {
        let mut orphan = BoxFixture::new(["2", "3", "4"]);
        orphan.unit = unit;
        orphan.origin = [r("20"), r("0"), r("0")];
        boxes.push(orphan);
    }
    let mut source = common::boxes_step(&boxes);
    let mut dec = Decider::default();
    let parsed = ParsedStep::read(source.as_bytes(), &mut dec).unwrap();
    let models = parsed.model_declarations(&mut dec).unwrap();
    let prototype = models[0].entity;
    let context = parsed
        .entities()
        .find(|&id| {
            parsed
                .entity_types(id)
                .unwrap()
                .contains(&"GEOMETRIC_REPRESENTATION_CONTEXT")
        })
        .unwrap();
    let base = parsed.entities().last().unwrap() + 1;
    let id = |offset| base + offset;
    let extra = format!(
        r#"
#{origin}=CARTESIAN_POINT('map origin',(0.,0.,0.));
#{x}=DIRECTION('x',(1.,0.,0.));
#{y}=DIRECTION('y',(0.,1.,0.));
#{z}=DIRECTION('z',(0.,0.,1.));
#{frame}=AXIS2_PLACEMENT_3D('map frame',#{origin},#{z},#{x});
#{part}=ADVANCED_BREP_SHAPE_REPRESENTATION('unit part',(#{prototype},#{frame}),#{context});
#{map}=REPRESENTATION_MAP(#{frame},#{part});
#{translated}=CARTESIAN_POINT('translated',(10.,0.,0.));
#{turned}=CARTESIAN_POINT('turned',(0.,20.,0.));
#{negative_x}=DIRECTION('negative x',(-1.,0.,0.));
#{identity}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','identity',#{x},#{y},#{origin},1.,#{z});
#{translation}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','translation',#{x},#{y},#{translated},1.,#{z});
#{rotation}=CARTESIAN_TRANSFORMATION_OPERATOR_3D('','','quarter turn',#{y},#{negative_x},#{turned},1.,#{z});
#{first}=MAPPED_ITEM('at origin',#{map},#{identity});
#{second}=MAPPED_ITEM('translated',#{map},#{translation});
#{third}=MAPPED_ITEM('turned',#{map},#{rotation});
#{assembly}=SHAPE_REPRESENTATION('three instances',(#{first},#{second},#{third}),#{context});
#{application}=APPLICATION_CONTEXT('automotive_design');
#{product_context}=PRODUCT_CONTEXT('',#{application},'mechanical');
#{product}=PRODUCT('repeated-control','repeated-control','',(#{product_context}));
#{formation}=PRODUCT_DEFINITION_FORMATION('','',#{product});
#{definition_context}=PRODUCT_DEFINITION_CONTEXT('part definition',#{application},'design');
#{definition}=PRODUCT_DEFINITION('design','',#{formation},#{definition_context});
#{shape}=PRODUCT_DEFINITION_SHAPE('','',#{definition});
#{binding}=SHAPE_DEFINITION_REPRESENTATION(#{shape},#{assembly});
"#,
        origin = id(0),
        x = id(1),
        y = id(2),
        z = id(3),
        frame = id(4),
        part = id(5),
        map = id(6),
        translated = id(7),
        turned = id(8),
        negative_x = id(9),
        identity = id(10),
        translation = id(11),
        rotation = id(12),
        first = id(13),
        second = id(14),
        third = id(15),
        assembly = id(16),
        application = id(17),
        product_context = id(18),
        product = id(19),
        formation = id(20),
        definition_context = id(21),
        definition = id(22),
        shape = id(23),
        binding = id(24)
    );
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &extra);
    if with_orphan {
        let orphan = format!(
            "#{}=ADVANCED_BREP_SHAPE_REPRESENTATION('detached',(#{}),#{context});\n",
            id(25),
            models[1].entity
        );
        source.insert_str(source.rfind("ENDSEC;").unwrap(), &orphan);
    }
    RepeatedFixture {
        source,
        prototype,
        base,
    }
}

/// The corners of each body, in millimetres.
fn corners(opened: &Arc<opened::OpenedStep>) -> Vec<BTreeSet<[Rational; 3]>> {
    let body = |index| {
        let solid = DirectSolid::from_opened(opened.clone(), index, &mut Decider::default());
        let solid = solid.unwrap();
        let edges = solid.faces().iter().flat_map(|face| &face.loops);
        let ends = edges
            .flat_map(|l| &l.edges)
            .flat_map(|e| [&e.start, &e.end]);
        ends.map(|end| end.point.clone()).collect()
    };
    (0..opened.bodies().len()).map(body).collect()
}

fn open(source: &[u8]) -> Arc<opened::OpenedStep> {
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source,
            &sha256_hex(source),
            &StepId::new("repeated-placement").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = result.unwrap();
    for index in 0..opened.bodies().len() {
        assert!(!matches!(
            opened.body(index),
            Some(opened::BodyView::Surfaces { .. }) | None
        ));
    }
    opened.into()
}

/// A part placed three times is three bodies. The first keeps the names of the
/// file, and the export has all three in place.
#[test]
fn every_instance_of_a_part_opens_and_is_exported_in_its_place() {
    for unit in [common::Unit::Millimetre, common::Unit::Metre] {
        let fixture = repeated_fixture(unit, false);
        let opened = open(fixture.source.as_bytes());
        let names: Vec<_> = opened.source().bodies().iter().map(|b| b.name()).collect();
        assert_eq!(names.len(), 3);
        assert_eq!(names[0], format!("#{}", fixture.prototype));
        assert!((0..3).all(|index| opened.turned_faces(index).is_empty()));

        let mm = match unit {
            common::Unit::Metre => r("1000"),
            _ => r("1"),
        };
        let at = |place: &dyn Fn([Rational; 3]) -> [Rational; 3]| -> BTreeSet<_> {
            let ends = ["2", "3", "4"];
            (0..8)
                .map(|i| [0, 1, 2].map(|k| r(if (i >> k) & 1 == 1 { ends[k] } else { "0" })))
                .map(|p| place(p).map(|c| c * mm.clone()))
                .collect()
        };
        let expected = [
            at(&|p| p),
            at(&|[x, y, z]| [x + r("10"), y, z]),
            at(&|[x, y, z]| [-&y, x + r("20"), z]),
        ];
        assert_eq!(corners(&opened), expected);

        let (result, work) = with_operation_budget(20_000_000, || {
            opened.export_step_document(&mut Decider::default())
        });
        assert!(!work.exhausted);
        let exported = result.unwrap();
        assert_eq!(exported.bodies().len(), 3);
        for body in exported.bodies() {
            assert_eq!(body.counts, [6, 12, 8]);
        }
        assert_eq!(corners(&open(exported.bytes())), expected);
    }
}

/// What is found of a part is said of each of its bodies.
#[test]
fn a_wrong_mark_of_a_part_is_put_right_in_every_instance() {
    let mut source = repeated_fixture(common::Unit::Millimetre, false).source;
    let right = open(source.as_bytes());
    let face = source
        .lines()
        .find(|line| line.contains("=ADVANCED_FACE("))
        .unwrap()
        .to_owned();
    let (rest, flag) = face.split_at(face.len() - 5);
    let other = if flag == ".T.);" { ".F.);" } else { ".T.);" };
    source = source.replacen(&face, &format!("{rest}{other}"), 1);
    let opened = open(source.as_bytes());
    assert_eq!(corners(&opened), corners(&right));
    let mut faces = BTreeSet::new();
    for index in 0..3 {
        let turned = opened.turned_faces(index);
        assert_eq!(turned.len(), 1, "body {index}");
        assert!(turned[0].normal && turned[0].bounds.is_empty());
        faces.insert(turned[0].face.clone());
    }
    assert_eq!(faces.len(), 3, "each body names its own face");
}

#[test]
fn incomplete_source_document_refuses_without_exporting_a_sibling() {
    let complete = BoxFixture::new(["2", "3", "4"]);
    let mut incomplete = BoxFixture::new(["2", "3", "4"]);
    incomplete.omit = Some(5);
    let source = common::boxes_step(&[complete, incomplete]);
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("incomplete-document").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = result.unwrap();
    assert!(!matches!(
        opened.body(0),
        Some(opened::BodyView::Surfaces { .. }) | None
    ));
    assert!(matches!(
        opened.body(1),
        Some(opened::BodyView::Surfaces { .. })
    ));
    let refusal = opened
        .export_step_document(&mut Decider::default())
        .unwrap_err();
    assert_eq!(refusal.code, "import.selected-document");
}

#[test]
fn an_orphan_representation_does_not_establish_source_document_coverage() {
    let fixture = repeated_fixture(common::Unit::Millimetre, true);
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            fixture.source.as_bytes(),
            &sha256_hex(fixture.source.as_bytes()),
            &StepId::new("orphan-document").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = result.unwrap();
    assert_eq!(opened.bodies().len(), 4);
    for index in 0..4 {
        assert!(!matches!(
            opened.body(index),
            Some(opened::BodyView::Surfaces { .. }) | None
        ));
    }
    let refusal = opened
        .export_step_document(&mut Decider::default())
        .unwrap_err();
    assert_eq!(refusal.code, "import.selected-document");
}

#[test]
fn a_prototype_bound_to_conflicting_length_contexts_still_refuses() {
    let fixture = repeated_fixture(common::Unit::Millimetre, false);
    let id = |offset| fixture.base + offset;
    let extra = format!(
        "#{}=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.));\n\
         #{}=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{}))REPRESENTATION_CONTEXT('',''));\n\
         #{}=ADVANCED_BREP_SHAPE_REPRESENTATION('conflicting units',(#{}),#{});\n\
         #{}=SHAPE_DEFINITION_REPRESENTATION(#{},#{});\n",
        id(25),
        id(26),
        id(25),
        id(27),
        fixture.prototype,
        id(26),
        id(28),
        id(23),
        id(27),
    );
    let mut source = fixture.source;
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &extra);
    let (result, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("conflicting-length-contexts").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    assert!(matches!(
        result,
        Err(catallax_import::tolerant::Error::Source(
            catallax_import::ImportRefusal::UnknownUnit { .. }
        ))
    ));
}
