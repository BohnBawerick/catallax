//! IGES exchange cases from SolidCraft's import kernel cases: trimmed
//! surfaces (type 144) on rational B-spline patches, read into the shared
//! exact builder. Each expected value is the case's closed-form answer.

use std::collections::BTreeMap;

use catallax_iges::{IgesOptions, write_iges, write_iges_styled};
use catallax_import::{
    ImportRefusal, Surface, build_file, import_iges_bodies, read_iges, read_iges_styles, sha256_hex,
};
use catallax_measure::{Accuracy, area, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_topology::{BodyId, BodyKind, FaceStyle, Model};

fn case(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/exchange/{name}.igs")).unwrap()
}

fn import(name: &str) -> Result<(Model, Vec<BodyId>), ImportRefusal> {
    let bytes = case(name);
    let mut model = Model::new();
    let bodies = import_iges_bodies(
        &mut model,
        &bytes,
        &sha256_hex(&bytes),
        &StepId::new("exchange").unwrap(),
    )?;
    Ok((model, bodies))
}

fn r(n: i64) -> Rational {
    Rational::from_i64(n)
}

#[test]
fn trimmed_spline_boxes_build_as_exact_solids() {
    for (name, solids) in [
        ("3359-iges-trim-pieces-written-end-to-start", 1),
        ("3886-iges-bspline-curve-over-tiny-knot-span", 1),
        ("3913-iges-trim-curve-first-piece-reversed", 1),
        ("3972-iges-two-separate-closed-boxes", 2),
    ] {
        let (model, bodies) = import(name).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(bodies.len(), solids, "{name}");
        for body in bodies {
            assert_eq!(model.body(body).kind, BodyKind::Solid, "{name}");
            assert_eq!(model.faces_of_body(body).len(), 6, "{name}");
            // A 10 x 20 x 30 box of whole bilinear patches.
            let accuracy = Accuracy::default();
            let v = volume(&model, body, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(v.lo <= r(6000) && r(6000) <= v.hi, "{name}: {v:?}");
            let a = area(&model, body, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(a.lo <= r(2200) && r(2200) <= a.hi, "{name}: {a:?}");
        }
    }
}

#[test]
fn a_trimmed_sheet_with_a_hole_stays_an_open_surface() {
    let name = "3912-iges-hole-trim-first-piece-reversed";
    let (model, bodies) = import(name).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(bodies.len(), 1);
    assert_eq!(model.body(bodies[0]).kind, BodyKind::Surface);
    assert_eq!(model.faces_of_body(bodies[0]).len(), 1);
    // A 10 x 10 patch less its 4 x 4 hole.
    let a = area(
        &model,
        bodies[0],
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert!(a.lo <= r(84) && r(84) <= a.hi, "{a:?}");
}

#[test]
fn inexact_exchange_cases_keep_named_refusals() {
    // The dome is a surface of revolution (120), and its arcs carry binary
    // noise (24.999999999999996 for 25); nothing is moved.
    assert!(matches!(
        import("3806-iges-revolved-arc-spherical-cap-dome"),
        Err(ImportRefusal::Unsupported { type_name, .. }) if type_name.contains("120")
    ));
    // One edge stops 0.01 mm short of its corner.
    assert!(matches!(
        import("3845-iges-trim-pieces-miss-by-a-gap"),
        Err(ImportRefusal::NotSolid { detail }) if detail.contains("do not meet exactly")
    ));
}

/// Writes bodies as IGES and builds the file again into a fresh model.
fn again(model: &Model, bodies: &[BodyId]) -> (Model, Vec<BodyId>, catallax_import::StepFile) {
    let mut bytes = Vec::new();
    write_iges(
        model,
        bodies,
        &IgesOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let file = read_iges(&bytes).unwrap_or_else(|e| panic!("{e:?}"));
    let mut rebuilt = Model::new();
    let built = build_file(&mut rebuilt, &file, None).unwrap_or_else(|e| panic!("{e:?}"));
    (rebuilt, built, file)
}

#[test]
fn exchange_cases_keep_structure_and_geometry_through_iges_export() {
    for name in [
        "3359-iges-trim-pieces-written-end-to-start",
        "3886-iges-bspline-curve-over-tiny-knot-span",
        "3913-iges-trim-curve-first-piece-reversed",
        "3972-iges-two-separate-closed-boxes",
        "3912-iges-hole-trim-first-piece-reversed",
    ] {
        let (model, bodies) = import(name).unwrap();
        let (rebuilt, built, file) = again(&model, &bodies);
        assert_eq!(built.len(), bodies.len(), "{name}");
        for (a, b) in bodies.iter().zip(&built) {
            let kind = model.body(*a).kind;
            assert_eq!(rebuilt.body(*b).kind, kind, "{name}");
            assert_eq!(
                rebuilt.faces_of_body(*b).len(),
                model.faces_of_body(*a).len(),
                "{name}"
            );
            let measure = if kind == BodyKind::Solid {
                volume
            } else {
                area
            };
            let accuracy = Accuracy::default();
            let x = measure(&model, *a, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            let y = measure(&rebuilt, *b, &accuracy, &mut Decider::default())
                .unwrap()
                .value;
            assert!(x.lo <= y.hi && y.lo <= x.hi, "{name}: {x:?} {y:?}");
        }
        // Whole spline patches stay spline faces; the trimmed sheet is planar.
        let splines = file
            .named_faces()
            .filter(|(_, f)| matches!(f.surface, Surface::BSpline(_)))
            .count();
        let expected = if name.starts_with("3912") {
            0
        } else {
            6 * bodies.len()
        };
        assert_eq!(splines, expected, "{name}");
        // The sheet is written as an open shell outside any solid.
        assert_eq!(
            file.surface_models.len(),
            usize::from(name.starts_with("3912"))
        );
    }
}

#[test]
fn face_colours_and_levels_survive_iges_export() {
    let (model, bodies) = import("3359-iges-trim-pieces-written-end-to-start").unwrap();
    let faces = model.faces_of_body(bodies[0]);
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let red = [q(1, 1), q(0, 1), q(0, 1)];
    let defined = [q(1, 4), q(1, 2), q(3, 4)];
    let styles = BTreeMap::from([
        (
            faces[0],
            FaceStyle {
                colour: Some(red.clone()),
                layer: None,
            },
        ),
        (
            faces[1],
            FaceStyle {
                colour: Some(defined.clone()),
                layer: Some("7".into()),
            },
        ),
        (
            faces[2],
            FaceStyle {
                colour: None,
                layer: Some("12".into()),
            },
        ),
    ]);
    let mut bytes = Vec::new();
    write_iges_styled(
        &model,
        &bodies,
        &IgesOptions::default(),
        &styles,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let mut read: Vec<FaceStyle> = read_iges_styles(&bytes).unwrap().into_values().collect();
    let mut written: Vec<FaceStyle> = styles.into_values().collect();
    read.sort();
    written.sort();
    assert_eq!(read, written);
    // A layer name that is not a number has no IGES level.
    let named = BTreeMap::from([(
        faces[0],
        FaceStyle {
            colour: None,
            layer: Some("Holes".into()),
        },
    )]);
    let refused = write_iges_styled(
        &model,
        &bodies,
        &IgesOptions::default(),
        &named,
        &mut Decider::default(),
        &mut Vec::new(),
    );
    assert!(refused.is_err());
}
