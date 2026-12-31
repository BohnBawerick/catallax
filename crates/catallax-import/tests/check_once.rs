//! Check once (roadmap item 3.0A step 5; Checkpoint 2 decisions, section 4.1
//! item 5): "Reopening trusts the tolerance recorded at export."
//!
//! Each test writes a numerical body to STEP and opens the file again. No
//! edge or corner of it then has a smaller tolerance than the file records,
//! and only one with a wider gap has a larger one. The same bytes with the
//! stamp's first word changed are the control: a file that records nothing
//! gives each its own.
#[path = "../../catallax-topology/tests/common/analytic.rs"]
mod fixture;
#[path = "common/topped_tube.rs"]
mod topped_tube;
use catallax_import::{
    recorded::recorded_tolerance,
    sha256_hex,
    tolerant::opened::{OpenedStep, Tier, open_step},
};
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::numerical::{self as n, NumericalBody, NumericalOptions};
use fixture::{q, quarter};
use topped_tube::{spline_topped_tube, unstamped, with_uv_curve_over, written};

fn options() -> NumericalOptions {
    NumericalOptions {
        tolerance_mm: q("0.01"),
        vertex_tolerance_mm: None,
    }
}

/// Opens under an allowance large enough to count all the work.
fn open(bytes: &[u8]) -> (OpenedStep, OperationWork) {
    let (opened, work) = with_operation_budget(100_000_000_000, || {
        open_step(
            bytes,
            &sha256_hex(bytes),
            &StepId::new("import").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    (opened.unwrap(), work)
}

/// The quarter cylinder with one of its side planes ten nanometres off the
/// edges that bound it. With every face on its edges the written file is
/// exact; this one has a real gap, so it opens with its tolerance.
fn gapped_quarter() -> NumericalBody {
    let mut definition = quarter();
    let side = definition
        .faces
        .iter_mut()
        .find(|face| face.key == "f2")
        .expect("the quarter has a face f2");
    let catallax_shapes::Surface::Plane(plane) = &mut side.surface else {
        panic!("face f2 of the quarter is a plane");
    };
    plane.origin.y = &plane.origin.y + &catallax_numbers::Real::from(q("0.00001"));
    n::build(definition, options(), &mut Decider::default()).unwrap()
}

/// The tolerances of the edges and corners of an opened file's one body.
fn held(opened: &OpenedStep) -> Vec<Rational> {
    let body = &opened.bodies()[0];
    assert_eq!(body.tier(), Tier::TolerantSolid, "{:?}", body.refusal());
    let solid = opened.solid(0, &mut Decider::default()).unwrap();
    let model = &solid.model;
    let edges = model.edges_of_body(solid.body).into_iter();
    let corners = model.vertices_of_body(solid.body).into_iter();
    let edges = edges.map(|edge| model.edge(edge).tolerance.as_ref());
    let corners = corners.map(|corner| model.vertex(corner).tolerance.as_ref());
    let held: Vec<_> = edges
        .chain(corners)
        .map(|own| own.expect("a tolerance").mm().clone())
        .collect();
    assert!(!held.is_empty());
    held
}

/// Those of a file, in millimetres.
fn stored(bytes: &[u8]) -> Vec<f64> {
    let held = held(&open(bytes).0);
    held.iter().map(Rational::to_f64_nearest).collect()
}

#[test]
fn an_analytic_file_is_reopened_with_the_tolerance_it_records() {
    let (bytes, recorded) = written(&gapped_quarter());
    assert!(recorded > q("0.00001"), "{recorded}");
    reopened_at(&bytes, &recorded, "the quarter");
    // Without its record the file is measured, and states the gap it has.
    let held = stored(&unstamped(&bytes));
    assert!(held.iter().any(|mm| (1e-5..2e-5).contains(mm)), "{held:?}");
}

#[test]
fn a_file_with_a_spline_face_is_reopened_with_the_tolerance_it_records() {
    let body = spline_topped_tube();
    let (bytes, recorded) = written(&body);
    assert!(recorded > q("0.000001"), "{recorded}");

    reopened_at(&bytes, &recorded, "the tube");
    assert!(open(&bytes).0.bodies()[0].changes().is_empty());
}

/// The curves in the parameters of a face are not read, so one that does not
/// go the whole way of its edge takes nothing from the record. Here the
/// interval of one is cut short by hand, from [0, 1] to [0, 0.9].
#[test]
fn a_file_with_a_short_curve_on_a_face_is_reopened_with_the_tolerance_it_records() {
    let (bytes, recorded) = written(&spline_topped_tube());
    let text = std::str::from_utf8(&bytes).unwrap();
    let cut = with_uv_curve_over(text, "0.,0.9").into_bytes();
    assert_ne!(cut, bytes);
    reopened_at(&cut, &recorded, "the cut tube");
}

/// Nothing binds the record to the geometry under it (owner ruling of 20
/// November 2026: no binding and no fingerprint). A file whose wall was
/// moved by hand after export still opens. The edges of the wall then have
/// the gap they have, and the others the tolerance the file records.
#[test]
fn nothing_binds_the_record_to_the_geometry_under_it() {
    let body = n::build(quarter(), options(), &mut Decider::default()).unwrap();
    let (bytes, recorded) = written(&body);
    let text = std::str::from_utf8(&bytes).unwrap();
    let entity = |id: &str| -> &str {
        let start = format!("{id}=");
        text.lines()
            .find(|line| line.starts_with(&start))
            .expect("an entity")
    };
    // The wall that stands across y: its plane's placement, and that one's origin.
    let origin = text
        .lines()
        .filter(|line| line.contains("=PLANE("))
        .find_map(|plane| {
            let placement = plane.split(['(', ',', ')']).nth(2).unwrap();
            let parts: Vec<&str> = entity(placement).split(['(', ',', ')']).collect();
            let across = entity(parts[3]);
            ["(0.0,-1.0,0.0)", "(0.0,1.0,0.0)", "(-0.0,-1.0,-0.0)"]
                .iter()
                .any(|normal| across.contains(normal))
                .then_some(parts[2])
        })
        .expect("the wall across y");
    let moved = text
        .replacen(
            entity(origin),
            &format!("{origin}=CARTESIAN_POINT('',(0.,0.00001,0.));"),
            1,
        )
        .into_bytes();
    assert_ne!(moved, bytes);
    assert_eq!(recorded_tolerance(&moved), Some(recorded.clone()));
    assert!(recorded < q("0.00001"), "{recorded}");
    let found = held(&open(&moved).0);
    assert!(found.contains(&recorded), "{found:?}");
    assert!(found.iter().all(|mm| *mm >= recorded), "{found:?}");
    let wide = |held: Vec<f64>| held.iter().any(|mm| (1e-5..2e-5).contains(mm));
    assert!(wide(found.iter().map(Rational::to_f64_nearest).collect()));
    assert!(wide(stored(&unstamped(&moved))));
}

/// Every tolerance of a body reopened from a file, which must all be the one
/// the file records.
fn reopened_at(bytes: &[u8], recorded: &Rational, what: &str) {
    let read = recorded_tolerance(bytes).unwrap_or_else(|| panic!("{what}: no record"));
    assert_eq!(&read, recorded, "{what}");
    let held = held(&open(bytes).0);
    assert!(held.iter().all(|mm| mm == recorded), "{what}: {held:?}");
}

/// A file whose length unit is a metre holds the same numbers for lengths a
/// thousand times larger, its record among them. It reopens with every length, and
/// the record, at that size.
#[test]
fn a_file_is_reopened_at_the_scale_of_its_length_unit() {
    let in_metres = |bytes: &[u8]| -> Vec<u8> {
        let text = std::str::from_utf8(bytes).unwrap();
        assert!(text.contains("SI_UNIT(.MILLI.,.METRE.)"));
        text.replacen("SI_UNIT(.MILLI.,.METRE.)", "SI_UNIT($,.METRE.)", 1)
            .into_bytes()
    };
    let (bytes, plain) = written(&gapped_quarter());
    let recorded = &plain * &q("1000");
    reopened_at(&in_metres(&bytes), &recorded, "the quarter");

    let (bytes, plain) = written(&spline_topped_tube());
    let recorded = &plain * &q("1000");
    reopened_at(&in_metres(&bytes), &recorded, "the tube");
}

/// SolidDraft's STEP export of the owner's pocket rim rounded at R2: 19
/// faces, torus strips and fitted spline cuts. It records its tolerance.
#[test]
fn the_r2_rim_file_is_reopened_at_little_cost() {
    let bytes =
        include_bytes!("../../catallax-mesh/tests/fixtures/reopened-rolling-ball-rim-r2.step");
    let read = recorded_tolerance(bytes).unwrap();
    assert_eq!(read, q("1e-7"));

    let (opened, work) = open(bytes);
    assert!(held(&opened).iter().all(|mm| *mm == read));
    let solid = opened.solid(0, &mut Decider::default()).unwrap();
    assert_eq!(solid.model.counts(solid.body).faces, 19);
    assert!(opened.bodies()[0].changes().is_empty());
    // An earlier reader took 1,085,655,229 units to measure this file.
    println!(
        "R2 rim: reopened in {} work, native admission {}",
        work.used,
        opened.native_admission_work_used()
    );
    assert!(
        opened.native_admission_work_used() < 20_000_000,
        "{}",
        opened.native_admission_work_used()
    );
    assert!(work.used < 20_000_000, "{}", work.used);
}
