use super::*;
use crate::{sha256_hex, tolerant::opened::open_step};
use catallax_numbers::with_operation_budget;
use catallax_recipe::StepId;

#[path = "../../../../tests/common/mod.rs"]
mod common;
use common::{BoxFixture, box_step, r};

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
    let opened = opened.unwrap();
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
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(mixed.bytes(), &mut dec).unwrap();
        let roots: BTreeSet<_> = parsed
            .model_declarations(&mut dec)
            .unwrap()
            .into_iter()
            .map(|model| model.entity)
            .collect();
        assert_eq!(roots.len(), 3);
        assert_eq!(
            roots,
            bodies
                .iter()
                .flat_map(|body| body.roots.iter().copied())
                .collect()
        );
        assert!(matches!(opened.body(index), Some(BodyView::Numerical(_))));
    }
}
