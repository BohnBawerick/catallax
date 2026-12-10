//! Face colours and layers written to STEP come back on the same faces.

use std::collections::BTreeMap;

use catallax_import::{read_step, read_step_styles};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::Pose;
use catallax_step::{StepOptions, write_step_styled};
use catallax_topology::{FaceStyle, Model, block};

#[test]
fn step_face_colours_and_layers_round_trip() {
    let mut model = Model::new();
    let r = Rational::from_i64;
    let body = block(&mut model, [r(2), r(3), r(5)], &Pose::identity()).unwrap();
    let faces = model.faces_of_body(body);
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let style = |colour: Option<[Rational; 3]>, layer: Option<&str>| FaceStyle {
        colour,
        layer: layer.map(str::to_string),
    };
    let styles = BTreeMap::from([
        (
            faces[0],
            style(Some([q(1, 4), q(1, 2), q(3, 4)]), Some("Holes")),
        ),
        (faces[1], style(Some([q(1, 4), q(1, 2), q(3, 4)]), None)),
        (faces[2], style(None, Some("Holes"))),
        (
            faces[3],
            style(Some([r(1), r(0), r(0)]), Some("Datum faces")),
        ),
    ]);
    let mut bytes = Vec::new();
    write_step_styled(
        &model,
        &[body],
        &StepOptions::default(),
        &styles,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let read = read_step_styles(&bytes).unwrap();
    // Every styled face is a face the geometry reader names.
    let file = read_step(&bytes).unwrap();
    let names: Vec<&str> = file.named_faces().map(|(_, f)| f.name.as_str()).collect();
    assert!(read.keys().all(|key| names.contains(&key.as_str())));
    let mut read: Vec<FaceStyle> = read.into_values().collect();
    let mut written: Vec<FaceStyle> = styles.into_values().collect();
    read.sort();
    written.sort();
    assert_eq!(read, written);
}
