//! IGES bodies the exact build refuses open within a tolerance, with the
//! file's stated resolution as the stated accuracy.

use catallax_import::tolerant::opened::{Tier, open_iges};
use catallax_import::{ImportRefusal, SourceFormat, apply_source, read_iges, sha256_hex};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::StepId;
use catallax_topology::{BodyKind, Model};

fn fixture(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/{name}")).unwrap()
}

fn exact_refusal(bytes: &[u8], name: &str) -> ImportRefusal {
    let mut model = Model::new();
    apply_source(&mut model, SourceFormat::Iges, bytes, name, None)
        .expect_err("the exact build must refuse this face")
}

#[test]
fn sliver_rim_opens_with_its_iges_accuracy() {
    let bytes = fixture("sliver-rim.igs");
    let refusal = exact_refusal(&bytes, "sliver-rim");
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { type_name, .. } if type_name.contains("spline support admission")),
        "{refusal:?}"
    );
    let id = StepId::new("sliver-rim").unwrap();
    let opened = open_iges(
        &bytes,
        &sha256_hex(&bytes),
        &id,
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    assert_eq!(
        opened.stated_accuracy_mm(),
        Rational::parse("0.00000101919").ok()
    );
    let outcome = &opened.bodies()[0];
    assert_eq!(outcome.tier(), Tier::SurfaceBody);
    assert!(outcome.approximate());
    assert!(!outcome.is_loose());
    let filled = opened.solid(0, &mut Decider::default()).unwrap();
    assert_eq!(filled.model.body(filled.body).kind, BodyKind::Solid);
    assert_eq!(filled.faces.len(), 3);
    assert_eq!(filled.edges.len(), 3);
}

#[test]
fn a_loose_spline_face_the_exact_side_refuses_opens_within_a_tolerance() {
    let bytes = fixture("spline-sheet.igs");
    assert_eq!(read_iges(&bytes).unwrap().surface_models.len(), 1);
    let refusal = exact_refusal(&bytes, "spline-sheet");
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { type_name, .. } if type_name.contains("spline curve embedding")),
        "{refusal:?}"
    );
    let id = StepId::new("spline-sheet").unwrap();
    let opened = open_iges(
        &bytes,
        &sha256_hex(&bytes),
        &id,
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    assert_eq!(
        opened.stated_accuracy_mm(),
        Rational::parse("0.000000001").ok()
    );
    let outcome = &opened.bodies()[0];
    assert_eq!(outcome.tier(), Tier::SurfaceBody);
    assert!(outcome.approximate());
    assert!(!outcome.is_loose());
    assert!(outcome.refusal().is_none(), "{:?}", outcome.refusal());
    let filled = opened.solid(0, &mut Decider::default()).unwrap();
    assert_eq!(filled.model.body(filled.body).kind, BodyKind::Surface);
    assert_eq!(filled.faces.len(), 1);
    assert_eq!(filled.edges.len(), 4);
}

#[test]
fn a_rectangularly_trimmed_spline_face_also_opens_within_a_tolerance() {
    let bytes = fixture("spline-rectangular-trim.igs");
    assert_eq!(read_iges(&bytes).unwrap().surface_models.len(), 1);
    let refusal = exact_refusal(&bytes, "spline-rectangular-trim");
    assert!(
        matches!(&refusal, ImportRefusal::Unsupported { type_name, .. } if type_name.contains("spline boundary certification")),
        "{refusal:?}"
    );
    let id = StepId::new("spline-rectangular-trim").unwrap();
    let opened = open_iges(
        &bytes,
        &sha256_hex(&bytes),
        &id,
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    assert_eq!(
        opened.stated_accuracy_mm(),
        Rational::parse("0.000000001").ok()
    );
    let outcome = &opened.bodies()[0];
    assert_eq!(outcome.tier(), Tier::SurfaceBody);
    assert!(outcome.approximate());
    assert!(!outcome.is_loose());
    assert!(outcome.refusal().is_none(), "{:?}", outcome.refusal());
    let filled = opened.solid(0, &mut Decider::default()).unwrap();
    assert_eq!(filled.model.body(filled.body).kind, BodyKind::Surface);
    assert_eq!(filled.faces.len(), 1);
    assert_eq!(filled.edges.len(), 4);
}
