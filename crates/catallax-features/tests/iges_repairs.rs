//! Drilled bodies save to both exchange formats and reopen exactly, including
//! ring sections and trimmed surfaces of revolution. So do a cone with its
//! apex, half of a ring, and STEP solids opened within a tolerance.

use catallax_features::{ImportFiles, evaluate_with_files};
use catallax_iges::{IgesOptions, write_iges};
use catallax_import::tolerant::opened::open_step;
use catallax_import::{SourceFormat, apply_source, sha256_hex};
use catallax_measure::{Accuracy, bounding_box, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{FORMAT_V6, Recipe, StepId};
use catallax_step::{StepOptions, write_step};
use catallax_topology::{BodyId, Model};
use serde_json::json;

fn first_volume(model: &Model, body: BodyId) -> (Rational, Rational) {
    let value = volume(model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    (value.lo, value.hi)
}

fn assert_close(a: &(Rational, Rational), b: &(Rational, Rational), what: &str) {
    let scale = a.1.abs().max(Rational::one());
    let tolerance = &scale / &Rational::from_i64(100_000);
    let b_high = &b.1 + &tolerance;
    let a_high = &a.1 + &tolerance;
    assert!(
        a.0 <= b_high && b.0 <= a_high,
        "{what}: reopened {b:?} does not match built {a:?}"
    );
}

fn drilled(name: &str, bytes: &[u8], point: [&str; 3], diameter: &str) {
    let sha = sha256_hex(bytes);
    let recipe = json!({
        "format": FORMAT_V6,
        "name": name,
        "steps": [
            {
                "id": "part", "op": "import_iges",
                "file": {"name": "part.igs", "sha256": sha},
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
            },
            {
                "id": "hole", "op": "hole", "target": "part",
                "at": [{"id": "a", "point": point, "direction": ["0", "0", "-1"]}],
                "diameter": diameter, "depth": "through", "tip": "flat",
            },
        ],
        "result": "hole",
    })
    .to_string();
    let recipe = Recipe::parse(&recipe).unwrap();
    let files = ImportFiles::from([(sha, bytes)]);
    let built = catallax_numbers::with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        evaluate_with_files(&recipe, &files, &mut dec)
    })
    .0
    .unwrap_or_else(|error| panic!("{name}: exact build refused: {error:?}"));
    let built_volume = first_volume(&built.model, built.result);

    let mut step = Vec::new();
    write_step(
        &built.model,
        &[built.result],
        &StepOptions::default(),
        &mut Decider::default(),
        &mut step,
    )
    .unwrap_or_else(|error| panic!("{name}: STEP save refused: {error:?}"));
    let mut iges = Vec::new();
    write_iges(
        &built.model,
        &[built.result],
        &IgesOptions::default(),
        &mut Decider::default(),
        &mut iges,
    )
    .unwrap_or_else(|error| panic!("{name}: IGES save refused: {error:?}"));

    for (format, saved) in [(SourceFormat::Step, &step), (SourceFormat::Iges, &iges)] {
        let mut model = Model::new();
        let imported = apply_source(&mut model, format, saved, "saved", None)
            .unwrap_or_else(|error| panic!("{name}: {format:?} reopened refused: {error:?}"));
        assert_eq!(imported.bodies.len(), 1, "{name}: {format:?}");
        let (_, body) = imported.bodies[0];
        let reopened = first_volume(&model, body);
        assert_close(&built_volume, &reopened, &format!("{name}: {format:?}"));
    }
}

#[test]
fn drilled_ring_turned_spline_and_cone_save_and_reopen_exactly() {
    drilled(
        "ring",
        include_bytes!("../../catallax-import/tests/fixtures/iges/sd-occ_faces_ring.igs"),
        ["20", "0", "7"],
        "4",
    );
    drilled(
        "turned_spline",
        include_bytes!("../../catallax-import/tests/fixtures/iges/sd-occ_faces_turned_spline.igs"),
        ["3", "0", "25"],
        "2",
    );
    drilled(
        "cone",
        include_bytes!("../../catallax-import/tests/fixtures/iges/sd-occ_faces_cone.igs"),
        ["0", "0", "25"],
        "4",
    );
}

/// Saves one body as IGES and as STEP and reopens both with the same volume.
fn saves_and_reopens(name: &str, model: &Model, body: BodyId, formats: &[SourceFormat]) {
    let before = first_volume(model, body);
    for &format in formats {
        let mut saved = Vec::new();
        match format {
            SourceFormat::Iges => write_iges(
                model,
                &[body],
                &IgesOptions::default(),
                &mut Decider::default(),
                &mut saved,
            )
            .map(|_| ())
            .unwrap_or_else(|error| panic!("{name}: IGES save refused: {error:?}")),
            _ => write_step(
                model,
                &[body],
                &StepOptions::default(),
                &mut Decider::default(),
                &mut saved,
            )
            .map(|_| ())
            .unwrap_or_else(|error| panic!("{name}: STEP save refused: {error:?}")),
        }
        let mut again = Model::new();
        let imported = apply_source(&mut again, format, &saved, "saved", None)
            .unwrap_or_else(|error| panic!("{name}: {format:?} reopened refused: {error:?}"));
        assert_eq!(imported.bodies.len(), 1, "{name}: {format:?}");
        let reopened = first_volume(&again, imported.bodies[0].1);
        assert_close(&before, &reopened, &format!("{name}: {format:?}"));
    }
}

#[test]
fn a_cone_with_its_apex_and_half_a_ring_open_and_save() {
    let cases = [
        (
            "cone apex",
            &include_bytes!("../../catallax-import/tests/fixtures/iges/occ-cone-apex.igs")[..],
            // pi 12 12 20 / 3, and pi pi 20 5 5.
            3015.928947,
            [[-12.0, -12.0, 0.0], [12.0, 12.0, 20.0]],
        ),
        (
            "half ring",
            &include_bytes!("../../catallax-import/tests/fixtures/iges/occ-half-ring.igs")[..],
            4934.802201,
            [[-25.0, -25.0, -5.0], [0.0, 25.0, 5.0]],
        ),
    ];
    for (name, bytes, expected, corners) in cases {
        let mut model = Model::new();
        let imported = apply_source(&mut model, SourceFormat::Iges, bytes, "part", None)
            .unwrap_or_else(|error| panic!("{name}: refused: {error:?}"));
        let body = imported.bodies[0].1;
        let weight = first_volume(&model, body);
        assert!(
            (weight.0.to_f64_nearest() - expected).abs() < 1e-5,
            "{name}: volume {}",
            weight.0.to_f64_nearest()
        );
        let found = bounding_box(&model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap_or_else(|error| panic!("{name}: no box: {error:?}"))
            .value
            .unwrap();
        for axis in 0..3 {
            assert!(
                (found.min[axis].to_f64_nearest() - corners[0][axis]).abs() < 1e-5,
                "{name}"
            );
            assert!(
                (found.max[axis].to_f64_nearest() - corners[1][axis]).abs() < 1e-5,
                "{name}"
            );
        }
        saves_and_reopens(
            name,
            &model,
            body,
            &[SourceFormat::Step, SourceFormat::Iges],
        );
    }
}

#[test]
fn a_solid_opened_from_step_saves_as_iges() {
    for (name, bytes) in [
        (
            "cone",
            &include_bytes!("../../catallax-import/tests/fixtures/iges/occ-cone.step")[..],
        ),
        (
            "cylinder",
            &include_bytes!("../../catallax-import/tests/fixtures/iges/occ-cylinder.step")[..],
        ),
    ] {
        let mut dec = Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(
            bytes,
            &sha256_hex(bytes),
            &step,
            Default::default(),
            &mut dec,
        )
        .unwrap();
        let solid = opened.solid(0, &mut dec).unwrap();
        saves_and_reopens(name, &solid.model, solid.body, &[SourceFormat::Iges]);
    }
}
