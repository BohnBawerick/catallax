//! Several finished files as one part with several solids.

use catallax_import::tolerant::edit::{weigh_opened, write_fitted, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_import::{PartFile, join_step_solids, sha256_hex};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Pose, Rotation, Vector3};
use catallax_step::{StepOptions, write_step};
use catallax_topology::{Model, block, cylinder};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

fn at(x: &str) -> Pose {
    let way = Vector3::new(q(x).into(), q("0").into(), q("0").into());
    Pose::new(Rotation::identity(), way, &mut Decider::default()).unwrap()
}

/// A box as the exact writer has it, and a rod as the writer of bodies within a tolerance
/// has it, each in a model of its own.
fn files(dec: &mut Decider) -> [Vec<u8>; 2] {
    let mut model = Model::new();
    let body = block(&mut model, [q("2"), q("3"), q("4")], &at("0")).unwrap();
    let mut exact = Vec::new();
    write_step(&model, &[body], &StepOptions::default(), dec, &mut exact).unwrap();
    let mut model = Model::new();
    let body = cylinder(&mut model, q("1"), q("5"), &at("10")).unwrap();
    let fitted = write_fitted(&model, body, "rod", &q("1/1000000"), dec).unwrap();
    [exact, fitted.bytes.clone()]
}

fn open(file: &[u8], dec: &mut Decider) -> OpenedStep {
    let step = StepId::new("part").unwrap();
    open_step(file, &sha256_hex(file), &step, Default::default(), dec).unwrap()
}

/// What each solid weighs, and where its middle is.
fn weights(opened: &OpenedStep, dec: &mut Decider) -> Vec<(f64, f64)> {
    (0..opened.bodies().len())
        .map(|index| {
            let (own, _) = weigh_opened(opened, index, 1e-9, dec).unwrap();
            (own.volume.value, own.centroid[0].value)
        })
        .collect()
}

#[test]
fn an_exact_and_a_fitted_body_are_one_part_with_two_named_solids() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let dec = &mut Decider::default();
        let [case, rod] = files(dec);
        let named = [("the case's lid", &case), ("", &rod), ("foot", &case)];
        let solids = named.map(|(name, step)| PartFile { name, step });
        let part = join_step_solids("lamp", &solids, dec).unwrap();
        let text = std::str::from_utf8(&part).unwrap();
        let count = |what: &str| text.matches(what).count();
        assert_eq!(count("=PRODUCT("), 1);
        assert_eq!(count("=PRODUCT('lamp','lamp'"), 1);
        assert_eq!(count("SHAPE_DEFINITION_REPRESENTATION("), 1);
        for name in ["the case''s lid", "rod", "foot"] {
            assert_eq!(
                count(&format!("=MANIFOLD_SOLID_BREP('{name}'")),
                1,
                "{name}"
            );
        }
        // No unit and no context is left over from the files that were taken in.
        assert_eq!(count("GEOMETRIC_REPRESENTATION_CONTEXT(3)"), 1);
        assert_eq!(count(".STERADIAN."), 1);

        let opened = open(&part, dec);
        assert_eq!(opened.bodies().len(), 3);
        for index in 0..3 {
            let text = write_opened(&opened, index, dec).unwrap().bytes.clone();
            let text = String::from_utf8(text).unwrap();
            assert!(text.contains("=PRODUCT('lamp','lamp'"), "solid {index}");
        }
        let [one, other] = [&case, &rod].map(|file| weights(&open(file, dec), dec)[0]);
        let mut found = weights(&opened, dec);
        let mut expected = vec![one, other, one];
        found.sort_by(|a, b| a.0.total_cmp(&b.0));
        expected.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (found, expected) in found.iter().zip(&expected) {
            assert!(
                (found.0 - expected.0).abs() < 1e-9,
                "{found:?} {expected:?}"
            );
            assert!(
                (found.1 - expected.1).abs() < 1e-9,
                "{found:?} {expected:?}"
            );
        }
        // One file states one tolerance, and that is the widest.
        assert_eq!(
            catallax_import::recorded::recorded_tolerance(&part),
            catallax_import::recorded::recorded_tolerance(&rod)
        );
        // A part is joined again like any other.
        let twice = [&part, &rod].map(|step| PartFile { name: "", step });
        let more = join_step_solids("", &twice, dec).unwrap();
        assert_eq!(open(&more, dec).bodies().len(), 4);
    });
    assert!(!work.exhausted, "{} work units", work.used);
}

#[test]
fn what_is_no_one_part_is_refused() {
    let dec = &mut Decider::default();
    let [case, _] = files(dec);
    let refused = |step: &[&[u8]], dec: &mut Decider| {
        let solids: Vec<PartFile> = step
            .iter()
            .map(|step| PartFile { name: "", step })
            .collect();
        join_step_solids("part", &solids, dec).unwrap_err().code
    };
    assert_eq!(refused(&[], dec), "step.join-nothing");
    assert_eq!(refused(&[b"no file"], dec), "step.join-source");
    let text = String::from_utf8(case.clone()).unwrap();
    let inches = text.replace("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)");
    assert_ne!(text, inches);
    assert_eq!(refused(&[&case, inches.as_bytes()], dec), "step.join-units");
    let loose = text.replace(
        "SHAPE_DEFINITION_REPRESENTATION(",
        "PROPERTY_DEFINITION_REPRESENTATION(",
    );
    assert_eq!(refused(&[loose.as_bytes()], dec), "step.join-not-one-part");
}

/// A name is said in the letters of the file, whatever letters it has itself, and read back
/// it is the same.
#[test]
fn names_of_any_letters_come_back_as_they_were_given() {
    let dec = &mut Decider::default();
    let [case, rod] = files(dec);
    let names = ["Gehäuse d'été", "a\\X2\\00E9\\X0\\b", "蓋 😀"];
    let written = [
        "Geh\\X2\\00E4\\X0\\use d''\\X2\\00E9\\X0\\t\\X2\\00E9\\X0\\",
        "a\\\\X2\\\\00E9\\\\X0\\\\b",
        "\\X2\\84CB\\X0\\ \\X4\\0001F600\\X0\\",
    ];
    for (product, own) in names.into_iter().zip(written) {
        let solids = names.map(|name| PartFile { name, step: &case });
        let part = join_step_solids(product, &solids, dec).unwrap();
        let text = std::str::from_utf8(&part).unwrap();
        assert!(text.is_ascii());
        assert_eq!(
            text.matches(&format!("=PRODUCT('{own}','{own}'")).count(),
            1
        );
        for name in written {
            let solid = format!("=MANIFOLD_SOLID_BREP('{name}'");
            assert_eq!(text.matches(&solid).count(), 1, "{name}");
        }
        // The name that is read is what the next file is given.
        let bytes = write_opened(&open(&part, dec), 0, dec)
            .unwrap()
            .bytes
            .clone();
        let text = String::from_utf8(bytes).unwrap();
        assert!(text.contains(&format!("=PRODUCT('{own}','{own}'")), "{own}");
        // Joined again under no name, a solid keeps the one it has.
        let again = [&part, &rod].map(|step| PartFile { name: "", step });
        let again = join_step_solids("", &again, dec).unwrap();
        let text = std::str::from_utf8(&again).unwrap();
        for name in written {
            assert!(text.contains(&format!("=MANIFOLD_SOLID_BREP('{name}'")));
        }
    }
}
