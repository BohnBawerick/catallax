//! The OpenCASCADE IGES check set from the SolidDraft comparison: loose faces
//! that must sew into one solid or two, with weights from the manifest.

use std::f64::consts::PI;

use catallax_import::{SourceFormat, apply_source};
use catallax_measure::{Accuracy, bounding_box, volume};
use catallax_numbers::{Decider, Rational};
use catallax_topology::{BodyId, BodyKind, Model};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/sd-occ_faces_{name}.igs")).unwrap()
}

fn measured(model: &Model, body: BodyId) -> (f64, f64) {
    let value = volume(model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    (value.lo.to_f64_nearest(), value.hi.to_f64_nearest())
}

fn check_solid(name: &str, expected: f64) {
    let bytes = fixture(name);
    let mut model = Model::new();
    let imported = apply_source(&mut model, SourceFormat::Iges, &bytes, name, None)
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert_eq!(imported.bodies.len(), 1, "{name}");
    let (_, body) = imported.bodies[0];
    assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}");
    let (lo, hi) = measured(&model, body);
    let error = 1e-7 * expected.max(1.0);
    assert!(
        lo <= expected + error && hi >= expected - error,
        "{name}: measured {lo} to {hi}, expected {expected}"
    );
}

#[test]
fn opencascade_loose_faces_open_and_weigh_their_manifest_values() {
    check_solid(
        "cone",
        PI * 20.0 * (12.0 * 12.0 + 12.0 * 5.0 + 5.0 * 5.0) / 3.0,
    );
    check_solid("tube", PI * (12.0 * 12.0 - 8.0 * 8.0) * 25.0);
    check_solid("ring", 2.0 * PI * PI * 20.0 * 5.0 * 5.0);
    check_solid("half_ball", 2.0 / 3.0 * PI * 10.0 * 10.0 * 10.0);
    check_solid(
        "cut_ball",
        4.0 / 3.0 * PI * 10.0 * 10.0 * 10.0 - PI * 25.0 * (10.0 - 5.0 / 3.0),
    );
    check_solid("plate_inch", 40.0 * 30.0 * 8.0 - PI * 25.0 * 8.0);
}

#[test]
fn the_turned_spline_body_opens_as_one_solid_of_three_faces() {
    for name in ["occ_faces_turned_spline", "occ_solids_turned_spline"] {
        let path = format!("tests/fixtures/iges/sd-{name}.igs");
        let bytes = std::fs::read(&path).unwrap();
        let mut model = Model::new();
        let imported = apply_source(&mut model, SourceFormat::Iges, &bytes, name, None)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(imported.bodies.len(), 1, "{name}");
        let (_, body) = imported.bodies[0];
        assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}");
        assert_eq!(model.faces_of_body(body).len(), 3, "{name}");
        let (lo, hi) = measured(&model, body);
        let expected = 6411.6535524;
        assert!(
            lo <= expected + 1e-5 && hi >= expected - 1e-5,
            "{name}: measured {lo} to {hi}, expected {expected}"
        );
        let bounds = bounding_box(&model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap()
            .value
            .unwrap();
        let close = |value: Rational, expected: &str| {
            let expected = Rational::parse(expected).unwrap();
            let gap = if value >= expected {
                value - expected
            } else {
                expected - value
            };
            gap < Rational::from_ratio(1, 1_000_000).unwrap()
        };
        assert!(close(bounds.min[0].clone(), "-12.010781121567"));
        assert!(close(bounds.max[0].clone(), "12.010781121567"));
        assert!(close(bounds.min[2].clone(), "0"));
        assert!(close(bounds.max[2].clone(), "20"));
    }
}

#[test]
fn the_filled_rounded_box_opens_weighs_and_is_bounded() {
    let bytes = std::fs::read("tests/fixtures/iges/occ_fill_round.igs").unwrap();
    let mut model = Model::new();
    let imported = apply_source(&mut model, SourceFormat::Iges, &bytes, "fill_round", None)
        .unwrap_or_else(|error| panic!("fill_round: {error:?}"));
    assert_eq!(imported.bodies.len(), 1);
    let (_, body) = imported.bodies[0];
    assert_eq!(model.body(body).kind, BodyKind::Solid);
    assert_eq!(model.faces_of_body(body).len(), 10);
    let (lo, hi) = measured(&model, body);
    let expected = 5862.654824683756;
    assert!(
        lo <= expected + 1e-6 && hi >= expected - 1e-6,
        "measured {lo} to {hi}, expected {expected}"
    );
    let bounds = bounding_box(&model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value
        .unwrap();
    assert_eq!(bounds.min.map(|v| v.to_f64_nearest()), [0.0, 0.0, 0.0]);
    assert_eq!(bounds.max.map(|v| v.to_f64_nearest()), [30.0, 20.0, 10.0]);
}

#[test]
fn two_loose_bodies_in_one_file_stay_two_solids() {
    for name in ["occ_faces_two_bodies", "occ_solids_two_bodies"] {
        let path = format!("tests/fixtures/iges/sd-{name}.igs");
        let bytes = std::fs::read(&path).unwrap();
        let mut model = Model::new();
        let imported = apply_source(&mut model, SourceFormat::Iges, &bytes, name, None)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert_eq!(imported.bodies.len(), 2, "{name}");
        let mut weights = Vec::new();
        for &(_, body) in &imported.bodies {
            assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}");
            let (lo, hi) = measured(&model, body);
            weights.push((lo, hi));
        }
        weights.sort_by(|a, b| a.0.total_cmp(&b.0));
        let expected = [PI * 4.0 * 4.0 * 12.0, 20.0 * 10.0 * 5.0];
        for ((lo, hi), expected) in weights.into_iter().zip(expected) {
            let error = 1e-7 * expected;
            assert!(
                lo <= expected + error && hi >= expected - error,
                "{name}: measured {lo} to {hi}, expected {expected}"
            );
        }
    }
}
