//! Plain shapes that a file stores as spline faces are made exact on request, and a
//! spline that is only near a plain shape is not taken for it.

use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::{ToleranceOptions, opened};
use catallax_numbers::Decider;
use catallax_recipe::StepId;

fn proved(bytes: &[u8]) -> Result<(), String> {
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let dec = &mut Decider::default();
    let mut opened =
        opened::open_step(bytes, &sha, &part, ToleranceOptions::default(), dec).unwrap();
    let answer = opened.prove(0, &mut Decider::default());
    answer.map_err(|error| format!("{error:?}"))
}

#[test]
fn a_cylinder_stored_as_spline_faces_is_made_exact() {
    assert_eq!(
        proved(include_bytes!("fixtures/plain/spline-cylinder.step")),
        Ok(())
    );
}

#[test]
fn a_ball_stored_as_a_spline_face_is_made_exact() {
    assert_eq!(
        proved(include_bytes!("fixtures/plain/spline-sphere.step")),
        Ok(())
    );
}

#[test]
fn a_cone_stored_as_spline_faces_is_made_exact() {
    assert_eq!(
        proved(include_bytes!("fixtures/plain/spline-cone.step")),
        Ok(())
    );
}

/// Proves the body and holds its volume to the shape's formula.
fn proved_at(bytes: &[u8], volume: f64) {
    let part = StepId::new("part").unwrap();
    let sha = catallax_import::sha256_hex(bytes);
    let dec = &mut Decider::default();
    let mut opened =
        opened::open_step(bytes, &sha, &part, ToleranceOptions::default(), dec).unwrap();
    opened.prove(0, &mut Decider::default()).unwrap();
    let (weight, _) = weigh_opened(&opened, 0, 1e-9, &mut Decider::default()).unwrap();
    let found = weight.volume.value;
    assert!(
        (found - volume).abs() <= 1e-7 * volume,
        "{found} for {volume}"
    );
}

#[test]
fn a_spline_cylinder_a_kilometre_off_is_made_exact() {
    let bytes = include_bytes!("fixtures/plain/spline-cylinder-far.step");
    proved_at(bytes, std::f64::consts::PI * 100.0 * 20.0);
}

#[test]
fn a_spline_cylinder_a_hundredth_of_a_millimetre_high_is_made_exact() {
    let bytes = include_bytes!("fixtures/plain/spline-cylinder-small.step");
    proved_at(bytes, std::f64::consts::PI * 0.005 * 0.005 * 0.01);
}

#[test]
fn a_spline_cone_a_hundredth_of_a_millimetre_high_is_made_exact() {
    let bytes = include_bytes!("fixtures/plain/spline-cone-small.step");
    proved_at(bytes, std::f64::consts::PI * 0.005 * 0.005 * 0.01 / 3.0);
}

#[test]
fn a_spline_part_of_a_cylinder_a_kilometre_off_is_made_exact() {
    let bytes = include_bytes!("fixtures/plain/spline-partcyl-far.step");
    proved_at(bytes, 2_094.395_102_393_195_4);
}

#[test]
fn a_turned_part_of_a_ring_stored_as_spline_faces_is_made_exact() {
    // Its end circles lie on the ring only after the exact build has moved the
    // surfaces, and it then finds a point of the ring in fractions.
    let bytes = include_bytes!("fixtures/plain/spline-parttorus-turned.step");
    let pi = std::f64::consts::PI;
    proved_at(bytes, 375.0 * pi * pi);
}

#[test]
fn a_body_built_off_its_spline_faces_is_not_called_exact() {
    // A cone 10 m high. The build meets it to its rim by a slope that is good to
    // a nanometre, which is 2e-7 mm off the file's face at that size.
    let bytes = include_bytes!("fixtures/plain/spline-cone-large.step");
    assert!(proved(bytes).is_err());
}

#[test]
fn a_spline_that_is_only_near_a_cylinder_is_not_taken_for_one() {
    // One pair of control points moved 1e-7 mm out.
    let text = include_str!("fixtures/plain/spline-cylinder.step");
    let near = text.replace("8.660254037844,0.)", "8.660254137844,0.)");
    let near = near.replace("8.660254037844,12.)", "8.660254137844,12.)");
    assert_ne!(near, text);
    let refused = proved(near.as_bytes()).unwrap_err();
    assert!(refused.contains("spline support admission"), "{refused}");
}
