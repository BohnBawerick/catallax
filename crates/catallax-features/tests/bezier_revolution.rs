//! Whole turns of Bezier profiles build exact revolution faces with poles on the axis.
#![allow(missing_docs)]

use catallax_features::{BuildError, evaluate};
use catallax_numbers::{Ball, Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{SplineSupport, Surface};
use catallax_topology::Loop;
use serde_json::{Value, json};

fn source() -> Value {
    serde_json::from_str(include_str!("fixtures/bezier-revolution/vase.json")).unwrap()
}

fn build(source: &Value) -> Result<catallax_features::Built, catallax_numbers::Refusal> {
    let recipe = Recipe::parse(&source.to_string()).unwrap();
    let (built, work) =
        with_operation_budget(20_000_000, || evaluate(&recipe, &mut Decider::default()));
    assert!(!work.exhausted);
    println!("work {}", work.used);
    built.map_err(|error| match error {
        BuildError::Geometry { refusal, .. } => refusal,
        BuildError::Recipe(error) => panic!("{error:?}"),
    })
}

#[test]
fn vase_profile_turns_into_six_revolution_faces_and_a_disk() {
    let built = build(&source()).unwrap();
    let model = &built.model;
    assert!(
        model.check(built.result).is_empty(),
        "{:?}",
        model.check(built.result)
    );
    let faces = model.faces_of_body(built.result);
    assert_eq!(faces.len(), 7);
    let mut poles = 0;
    let mut atlases = 0;
    for face in &faces {
        let face = model.face(*face);
        match model.geom().surface(face.surface) {
            Surface::BSpline(SplineSupport::SplineRevolution(span)) => {
                if span.poles() == [true, false] {
                    poles += 1;
                    assert!(
                        face.loops
                            .iter()
                            .any(|l| matches!(model.loop_(*l), Loop::Vertex(_)))
                    );
                } else {
                    assert_eq!(span.poles(), [false, false]);
                    assert!(span.atlas().is_some());
                    atlases += 1;
                }
            }
            Surface::Plane(_) => {}
            other => panic!("unexpected surface {other:?}"),
        }
    }
    assert_eq!((poles, atlases), (1, 5));
}

#[test]
fn partial_turns_and_axis_crossings_keep_named_refusals() {
    let mut partial = source();
    partial["steps"][1]["angle"] = json!("90");
    assert_eq!(build(&partial).unwrap_err().code, "features.bezier-profile");
    let mut crossing = source();
    crossing["steps"][1]["axis"]["point"] = json!(["1", "0", "0"]);
    assert_eq!(build(&crossing).unwrap_err().code, "revolve.axis-interior");
}

/// The meridian point of a cubic Bezier span at an exact parameter.
fn meridian(controls: &[[Rational; 2]; 4], s: &Rational) -> [Rational; 2] {
    let mut row = controls.to_vec();
    let t = &Rational::one() - s;
    while row.len() > 1 {
        row = row
            .windows(2)
            .map(|w| std::array::from_fn(|i| &(&w[0][i] * &t) + &(&w[1][i] * s)))
            .collect();
    }
    row.swap_remove(0)
}

/// Every wall's carrier, evaluated at binary parameters, lies on its span
/// turned about the y axis: the height is the span's and the distance from
/// the axis its radius. The spans are read from the recipe, not the kernel.
#[test]
fn wall_carriers_are_the_profile_spans_turned_about_the_axis() {
    let built = build(&source()).unwrap();
    let model = &built.model;
    let text = source();
    let q = |v: &Value| Rational::parse(v.as_str().unwrap()).unwrap();
    let mut from = [Rational::zero(), Rational::zero()];
    let mut spans = std::collections::BTreeMap::new();
    for segment in text["steps"][0]["loops"][0].as_array().unwrap() {
        let to = [q(&segment["to"][0]), q(&segment["to"][1])];
        if segment["kind"] == "bezier" {
            let c = &segment["controls"];
            spans.insert(
                segment["id"].as_str().unwrap().to_string(),
                [
                    from.clone(),
                    [q(&c[0][0]), q(&c[0][1])],
                    [q(&c[1][0]), q(&c[1][1])],
                    to.clone(),
                ],
            );
        }
        from = to;
    }
    let dec = Decider::default();
    let mut checked = 0;
    for face in model.faces_of_body(built.result) {
        let Surface::BSpline(SplineSupport::SplineRevolution(span)) =
            model.geom().surface(model.face(face).surface)
        else {
            continue;
        };
        let catallax_recipe::Role::Side { segment, .. } = &model.face_origins(face)[0].role else {
            panic!("a wall keeps its side origin")
        };
        let controls = &spans[segment.as_str()];
        for i in 0..=8 {
            let s = Rational::from_ratio(i, 8).unwrap();
            let [radius, height] = meridian(controls, &s);
            for j in 0..16 {
                let v = Rational::from_ratio(j, 16).unwrap();
                let p = span
                    .carrier()
                    .evaluate(
                        &Ball::from_rational(&s, 256),
                        &Ball::from_rational(&v, 256),
                        &dec,
                    )
                    .unwrap();
                assert!(p[1].contains(&height), "{segment:?} at ({s}, {v})");
                let square = &(&p[0] * &p[0]) + &(&p[2] * &p[2]);
                assert!(
                    square.contains(&(&radius * &radius)),
                    "{segment:?} at ({s}, {v})"
                );
                checked += 1;
            }
        }
    }
    assert_eq!(checked, 6 * 9 * 16);
}
