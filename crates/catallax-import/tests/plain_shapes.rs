//! Plain shapes that a file stores as spline faces are made exact on request, and a
//! spline that is only near a plain shape is not taken for it.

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

#[test]
fn a_spline_that_is_only_near_a_cylinder_is_not_taken_for_one() {
    // One pair of control points moved 10 nanometres out.
    let text = include_str!("fixtures/plain/spline-cylinder.step");
    let near = text.replace("8.660254037844,0.)", "8.660264037844,0.)");
    let near = near.replace("8.660254037844,12.)", "8.660264037844,12.)");
    assert_ne!(near, text);
    let refused = proved(near.as_bytes()).unwrap_err();
    assert!(refused.contains("spline support admission"), "{refused}");
}
