//! Legacy compatibility and Required torus lifts at the outer equator.

mod common;

use catallax_numbers::{Decider, Rational};
use catallax_shapes::{Pose, RVector3, Rotation};
use catallax_step::{Seams, StepOptions, check_seams, write_step, write_step_styled};
use catallax_topology::{FaceStyle, Model, block, torus};
use common::{Step, list, number, r, reference};

fn near_equator_step(seams: Seams) -> Vec<u8> {
    let height = |t: Rational| {
        let square = &t * &t;
        (Rational::from_i64(2) * t) / (Rational::one() + square)
    };
    let low = height(Rational::from_ratio(-4, 10_000_000).unwrap());
    let high = height(Rational::from_ratio(-1, 10_000_000).unwrap());
    let mut model = Model::new();
    let mut dec = Decider::default();
    let ring = torus(&mut model, 4.into(), 1.into(), &Pose::identity()).unwrap();
    let pose = Pose::new(
        Rotation::identity(),
        RVector3::new((-6).into(), (-6).into(), low.clone()).into(),
        &mut dec,
    )
    .unwrap();
    let slab = block(&mut model, [12.into(), 12.into(), high - low], &pose).unwrap();
    let body = catallax_boolean::boolean(
        &mut model,
        ring,
        slab,
        catallax_boolean::BoolOp::Intersect,
        &mut dec,
    )
    .unwrap()
    .body;
    assert!(model.check(body).is_empty());
    let mut bytes = Vec::new();
    write_step(
        &model,
        &[body],
        &StepOptions {
            seams,
            ..StepOptions::default()
        },
        &mut dec,
        &mut bytes,
    )
    .unwrap();
    assert!(check_seams(&bytes).is_ok());
    bytes
}

fn torus_angles(seams: Seams) -> Vec<Rational> {
    let step = Step::parse(
        &near_equator_step(seams),
        &StepOptions::default().product_name,
    );
    step.ids("PCURVE")
        .into_iter()
        .filter_map(|id| {
            let pcurve = step.e(id, "PCURVE");
            let surface = &step.entities[&reference(&pcurve.args[1])];
            (surface.kind == "TOROIDAL_SURFACE").then(|| reference(&pcurve.args[2]))
        })
        .flat_map(|id| list(&step.e(id, "DEFINITIONAL_REPRESENTATION").args[1]))
        .flat_map(|id| list(&step.e(reference(id), "B_SPLINE_CURVE_WITH_KNOTS").args[2]))
        .map(|id| number(list(&step.e(reference(id), "CARTESIAN_POINT").args[1])[1]))
        .collect()
}

fn check_lift(seams: Seams, turn: Rational) {
    let angles = torus_angles(seams);
    // The slab cuts both walls of the torus. The inner wall is near pi
    // under either lift; only the outer wall crosses the chart cut.
    let pi = r("3.141592653589793");
    let outer = || angles.iter().filter(|v| (*v - &pi).abs() > Rational::one());
    let low = outer().min().expect("outer torus pcurves");
    let high = outer().max().unwrap();
    let rounding = r("1e-9");
    assert!((low - &(&turn - &r("8e-7"))).abs() < rounding, "{low}");
    assert!((high - &(&turn - &r("2e-7"))).abs() < rounding, "{high}");
}

#[test]
fn legacy_near_equator_torus_keeps_its_positive_angle_lift() {
    check_lift(Seams::Legacy, r("6.283185307179586"));
}

#[test]
fn required_near_equator_torus_keeps_its_negative_angle_lift() {
    check_lift(Seams::Required, Rational::zero());
}

/// The round on a dome's rim is a torus band across its outer equator,
/// written as two faces cut there, and the dome's pole is written on its own
/// cap. A style on a face belongs on every file face cut from it.
#[test]
fn styled_round_across_the_equator_styles_both_written_halves() {
    let up = serde_json::json!(["1", "0", "0", "0"]);
    let recipe = catallax_recipe::Recipe::parse(
        &serde_json::json!({"format": "catallax-recipe/3", "name": "dome rim", "steps": [
            {"id": "s", "op": "sphere", "radius": "5",
             "pose": {"rotation": up, "translation": ["0", "0", "0"]}},
            {"id": "b-section", "op": "sketch",
             "plane": {"rotation": up, "translation": ["0", "0", "2"]},
             "loops": [[
                {"kind": "line", "id": "s", "to": ["20", "-20"]},
                {"kind": "line", "id": "e", "to": ["20", "20"]},
                {"kind": "line", "id": "n", "to": ["-20", "20"]},
                {"kind": "line", "id": "w", "to": ["-20", "-20"]}]]},
            {"id": "b", "op": "extrude", "profile": "b-section", "distance": "10"},
            {"id": "j", "op": "boolean", "kind": "intersect", "target": "s", "tool": "b"},
            {"id": "round", "op": "fillet", "body": "j", "radius": "1", "edges": [{"between": [
                {"step": "b", "role": "start"},
                {"step": "s", "role": {"side": {"segment": "wall"}}}]}]}],
            "result": "round"})
        .to_string(),
    )
    .unwrap();
    let mut dec = Decider::default();
    let built = catallax_features::evaluate(&recipe, &mut dec).unwrap();
    let style = FaceStyle {
        colour: Some([Rational::one(), Rational::zero(), Rational::zero()]),
        layer: Some("Rounds".to_string()),
    };
    let styles = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .map(|face| (face, style.clone()))
        .collect();
    let mut bytes = Vec::new();
    write_step_styled(
        &built.model,
        &[built.result],
        &StepOptions::default(),
        &styles,
        &mut dec,
        &mut bytes,
    )
    .unwrap();
    let file = catallax_import::read_step(&bytes).unwrap();
    let toroidal = file
        .named_faces()
        .filter(|(_, face)| matches!(face.surface, catallax_import::Surface::Torus(..)))
        .count();
    assert_eq!(toroidal, 2, "the round is cut at its equator");
    let read = catallax_import::read_step_styles(&bytes).unwrap();
    for (_, face) in file.named_faces() {
        assert_eq!(read.get(&face.name), Some(&style), "{}", face.name);
    }
}
