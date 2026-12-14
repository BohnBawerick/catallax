use super::*;
use crate::{geometry_source, sha256_hex, tolerant::opened::open_step};
use catallax_numbers::with_operation_budget;
use catallax_recipe::StepId;

use crate::incidence_features::common::{self, BoxFixture, box_step, r};

#[path = "../../../../tests/common/selected_ellipse.rs"]
mod selected_ellipse;
use selected_ellipse::{assert_selected_ellipse, selected_faces};

fn two_ellipses_and_box() -> String {
    fn shifted(records: &str, offset: u64) -> String {
        use std::fmt::Write;
        let mut result = String::new();
        for record in records.split('#').skip(1) {
            let digits = record.bytes().take_while(u8::is_ascii_digit).count();
            let (id, rest) = record.split_at(digits);
            write!(result, "#{}{rest}", id.parse::<u64>().unwrap() + offset).unwrap();
        }
        result
    }

    let mut source = common::elliptical_extrusion::SOURCE
        .replace("(-2.,0.,", "(-1.,0.,")
        .replace(",2.,1.);", ",1.,0.5);");
    let mut sibling = BoxFixture::new(["2", "3", "4"]);
    sibling.origin = [r("10"), r("0"), r("0")];
    let sibling = box_step(sibling);
    let (_, records) = sibling.split_once("\nDATA;\n").unwrap();
    let (records, _) = records.split_once("ENDSEC;").unwrap();
    let sibling_root: u64 = records
        .lines()
        .find(|line| line.contains("=MANIFOLD_SOLID_BREP("))
        .unwrap()[1..]
        .split_once('=')
        .unwrap()
        .0
        .parse()
        .unwrap();
    let second = source
        .split_once("\nDATA;\n")
        .unwrap()
        .1
        .split_once("#42=")
        .unwrap()
        .0;
    let second = shifted(second, 60);
    source = source.replace(
        "(#41),#45",
        &format!("(#41,#101,#{}),#45", sibling_root + 200),
    );
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &second);
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &shifted(records, 200));
    source
}

#[test]
fn only_the_unfunded_prototype_falls_back() {
    let source = two_ellipses_and_box();
    let opened = open_for_selected_export(&source);
    let export = |unfunded: &[usize]| {
        let (file, work) = with_operation_budget(2_000_000, || {
            opened.compose_selected_step(&mut Decider::default(), unfunded)
        });
        assert!(!work.exhausted);
        file.unwrap()
    };
    let native = export(&[0, 1]);
    let promoted = export(&[]);
    for index in 0..2 {
        assert_eq!(native.bodies()[index].proof, "native_sampled");
        assert_eq!(promoted.bodies()[index].proof, "numerical");
        let mixed = export(&[index]);
        let bodies = mixed.bodies();
        assert_eq!(bodies.len(), 3);
        assert_eq!(
            (bodies[index].tier, bodies[index].proof),
            (Tier::TolerantSolid, "native_sampled")
        );
        assert_eq!(bodies[index].roots, native.bodies()[index].roots);
        assert_eq!(
            (bodies[1 - index].tier, bodies[1 - index].proof),
            (Tier::RepairedSolid, "numerical")
        );
        assert_eq!(bodies[2].proof, "certified");
        assert_eq!(bodies[2].roots, promoted.bodies()[2].roots);
        assert_mixed_prototypes(&source, &mixed, index);
        assert!(matches!(opened.body(index), Some(BodyView::Numerical(_))));
    }
}

fn open_for_selected_export(source: &str) -> OpenedStep {
    let (opened, work) = with_operation_budget(u64::MAX, || {
        open_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("ellipse-with-sibling").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    opened.unwrap()
}

fn assert_mixed_prototypes(source: &str, selected: &SelectedStepFile, native_index: usize) {
    let mut dec = Decider::default();
    let original = ParsedStep::read(source.as_bytes(), &mut dec).unwrap();
    let models = original.model_declarations(&mut dec).unwrap();
    assert_eq!(models.len(), 3);
    assert_eq!([models[0].entity, models[1].entity], [41, 101]);
    let box_occurrence = models[2].entity;
    let parsed = ParsedStep::read(selected.bytes(), &mut dec).unwrap();
    assert_eq!(
        parsed.representation(46).unwrap().items,
        [41, 101, box_occurrence]
    );
    for (index, occurrence) in [41, 101].into_iter().enumerate() {
        let root = assert_selected_ellipse(&parsed, occurrence, index != native_index);
        assert_eq!(selected.bodies()[index].roots, [root]);
    }
    let (box_root, faces) = selected_faces(&parsed, box_occurrence);
    assert_eq!(faces.len(), 6);
    assert_eq!(selected.bodies()[2].roots, [box_root]);
}

#[test]
fn selected_export_falls_back_after_private_numerical_work_exhaustion() {
    use crate::numerical::StepImport;
    use catallax_step::numerical::{PRIVATE_WORK_EXHAUSTED, build};
    use catallax_topology::numerical::DEFAULT_WORK;

    let source = two_ellipses_and_box();
    let mut opened = open_for_selected_export(&source);
    let Storage::PromotedNative(admitted, _) = &mut opened.bodies[0].storage else {
        panic!("the first ellipse needs an available native fallback");
    };
    let StepImport::Numerical(admitted) = admitted.as_mut() else {
        panic!("expected a numerical import");
    };
    let body = &mut admitted.bodies_mut()[0].1;
    let mut definition = body.definition().clone();
    definition.name = "x".repeat(DEFAULT_WORK as usize);
    let mut dec = Decider::default();
    let (rebuilt, work) = with_operation_budget(u64::MAX, || {
        body.rebuild(definition, body.options().clone(), &mut dec)
    });
    assert!(!work.exhausted);
    *body = rebuilt.unwrap();
    assert!(!catallax_numbers::operation_budget_active());
    assert_eq!(
        build(body, &Default::default(), &mut dec).unwrap_err().code,
        PRIVATE_WORK_EXHAUSTED
    );
    let selected = opened.export_step_document(&mut dec).unwrap();
    assert_mixed_prototypes(&source, &selected, 0);
}
