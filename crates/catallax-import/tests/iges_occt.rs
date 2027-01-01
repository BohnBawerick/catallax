//! OpenCASCADE's trimmed-face IGES and STEP files open directly, with loose
//! faces sewn inside the file's tolerance and the moved faces recorded.

use std::f64::consts::PI;

use catallax_import::{SourceFormat, apply_source, read_iges};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_topology::{BodyKind, Model};

fn fixture(name: &str, extension: &str) -> Vec<u8> {
    std::fs::read(format!(
        "tests/fixtures/iges/occt-trimmed-{name}.{extension}"
    ))
    .unwrap()
}

fn measured(model: &Model, body: catallax_topology::BodyId) -> (f64, f64) {
    let value = volume(model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    (value.lo.to_f64_nearest(), value.hi.to_f64_nearest())
}

fn check_solid(name: &str, expected: f64) {
    for (format, extension) in [(SourceFormat::Iges, "igs"), (SourceFormat::Step, "step")] {
        let bytes = fixture(name, extension);
        let mut model = Model::new();
        let imported = apply_source(&mut model, format, &bytes, name, None)
            .unwrap_or_else(|error| panic!("{name}.{extension}: {error:?}"));
        assert_eq!(imported.bodies.len(), 1, "{name}.{extension}");
        let (_, body) = imported.bodies[0];
        assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}.{extension}");
        let (lo, hi) = measured(&model, body);
        assert!(
            lo <= expected * (1.0 + 1e-8) && hi >= expected * (1.0 - 1e-8),
            "{name}.{extension}: measured {lo} to {hi}, expected {expected}"
        );
        for tolerance in &imported.record.face_tolerances {
            let upper = Rational::parse(&tolerance.deviation_upper_mm).unwrap();
            let approved = Rational::parse(&tolerance.approved_tolerance_mm).unwrap();
            assert!(
                upper <= approved,
                "{name}.{extension}: moved {} by {} above the approved {}",
                tolerance.face,
                tolerance.deviation_upper_mm,
                tolerance.approved_tolerance_mm
            );
        }
    }
    let file = read_iges(&fixture(name, "igs")).unwrap();
    assert_eq!(file.solids.len(), 1, "{name}.igs");
    assert!(file.surface_models.is_empty(), "{name}.igs");
}

#[test]
fn opencascade_trimmed_solids_open_in_both_formats_and_weigh_their_formulas() {
    for (name, expected) in [
        ("box", 30.0 * 20.0 * 10.0),
        ("plate", 40.0 * 40.0 * 10.0 - PI * 8.0 * 8.0 * 10.0),
        ("cylinder", PI * 10.0 * 10.0 * 20.0),
        (
            "cone",
            PI * (10.0 * 10.0 + 10.0 * 5.0 + 5.0 * 5.0) * 20.0 / 3.0,
        ),
        ("sphere", 4.0 / 3.0 * PI * 10.0 * 10.0 * 10.0),
        ("ring", 2.0 * PI * PI * 15.0 * 5.0 * 5.0),
        ("inch-box", 25.4 * 25.4 * 25.4),
        ("metre-box", 1000.0 * 500.0 * 250.0),
    ] {
        check_solid(name, expected);
    }
    // Loose faces on a curved file meet only inside the stated resolution:
    // their joins are listed in the accuracy record.
    let mut model = Model::new();
    let imported = apply_source(
        &mut model,
        SourceFormat::Iges,
        &fixture("cylinder", "igs"),
        "cylinder",
        None,
    )
    .unwrap();
    assert!(
        !imported.record.face_tolerances.is_empty(),
        "the cylinder's loose faces were joined inside the file tolerance"
    );
    for tolerance in &imported.record.face_tolerances {
        assert_eq!(
            tolerance.approved_tolerance_mm, "0.0000001",
            "the cylinder's approved tolerance is its file resolution"
        );
    }
}

#[test]
fn a_turned_spline_body_opens_in_both_formats_and_weighs_its_formula() {
    check_solid("turned-spline", 2.0 * PI * PI * 15.0 * 5.0 * 5.0);
}

#[test]
fn a_loose_open_sheet_stays_a_sheet_of_several_faces() {
    for (format, extension) in [(SourceFormat::Iges, "igs"), (SourceFormat::Step, "step")] {
        let mut model = Model::new();
        let imported = apply_source(
            &mut model,
            format,
            &fixture("sheet", extension),
            "sheet",
            None,
        )
        .unwrap_or_else(|error| panic!("sheet.{extension}: {error:?}"));
        assert_eq!(imported.bodies.len(), 1, "sheet.{extension}");
        let (_, body) = imported.bodies[0];
        assert_eq!(
            model.body(body).kind,
            BodyKind::Surface,
            "sheet.{extension}"
        );
        assert_eq!(model.faces_of_body(body).len(), 5, "sheet.{extension}");
        assert!(
            volume(&model, body, &Accuracy::default(), &mut Decider::default()).is_err(),
            "sheet.{extension} has no weight"
        );
    }
}
