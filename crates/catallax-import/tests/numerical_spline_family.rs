//! The numerical spline face family (roadmap item P22): an imported
//! `OFFSET_SURFACE` of a spline is read as a fitted face with a proved
//! deviation, and its body is admitted and written numerically.
//!
//! The fixture is a block whose top face offsets a rational quadratic ridge
//! by 1 mm. Its edges lie exactly on the true offset, so every gap the
//! admission measures is the fitted face's own error.

use catallax_import::{
    numerical::StepImport,
    sha256_hex,
    tolerant::opened::{self, BodyView},
};
use catallax_numbers::{Decider, Rational, Sign};
use catallax_recipe::StepId;

const RIDGE: &[u8] = include_bytes!("fixtures/offset-spline-ridge.step");
/// The offset face of the fixture.
const OFFSET_FACE: &str = "#151";

#[test]
fn an_offset_spline_face_admits_as_a_fitted_face_with_a_proved_deviation() {
    let mut dec = Decider::default();
    let opened = opened::open_step(
        RIDGE,
        &sha256_hex(RIDGE),
        &StepId::new("source").unwrap(),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let Some(BodyView::Numerical(body)) = opened.body(0) else {
        panic!(
            "the ridge must admit numerically: {:?}",
            opened.bodies()[0].refusal()
        );
    };
    assert_eq!(body.counts().faces, 6);
    let Some(StepImport::Numerical(admitted)) = opened.admission(0) else {
        panic!("a numerical admission records its source repairs");
    };
    let row = admitted
        .record()
        .face_tolerances
        .iter()
        .find(|row| row.face == OFFSET_FACE)
        .expect("the offset face records its fitted deviation");
    let upper = Rational::parse(&row.deviation_upper_mm).unwrap();
    assert_eq!(upper.sign(), Sign::Positive);
    // The fit's target: a quarter of the default 0.01 mm import tolerance.
    assert!(upper <= Rational::parse("1/400").unwrap(), "{upper}");
    println!(
        "offset face deviation upper bound: {} mm",
        row.deviation_upper_mm
    );

    let written = catallax_step::numerical::build(body, &Default::default(), &mut dec).unwrap();
    written.check_written(written.bytes(), &mut dec).unwrap();
    let text = std::str::from_utf8(written.bytes()).unwrap();
    assert!(text.contains("PCURVE"));
}
