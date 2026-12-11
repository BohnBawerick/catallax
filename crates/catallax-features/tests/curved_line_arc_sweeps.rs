//! Curved profiles sweep exactly along line-and-arc paths.

use catallax_features::{Built, evaluate};
use catallax_numbers::{Ball, Decider, Rational};
use catallax_recipe::{Recipe, Role};
use serde_json::{Value, json};

/// A profile in the plane z = 0 carried up z, round a quarter bend about the
/// x axis at height 4 and on along y. The bend axis lies 5 from the path.
fn source(loops: Value) -> Value {
    json!({
        "format": "catallax-recipe/4",
        "name": "Curved profile along a line and arc chain",
        "steps": [
            {"id": "profile", "op": "sketch",
             "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": loops},
            {"id": "rail", "op": "path", "start": ["0", "0", "0"], "segments": [
                {"kind": "line", "id": "rise", "to": ["0", "0", "4"]},
                {"kind": "arc", "id": "bend", "centre": ["0", "5", "4"], "to": ["0", "5", "9"], "axis": ["-1", "0", "0"]},
                {"kind": "line", "id": "run", "to": ["0", "9", "9"]}
            ]},
            {"id": "body", "op": "sweep", "profile": "profile", "path": "rail",
             "orientation": "rotation_minimising"}
        ],
        "result": "body"
    })
}

fn build(source: &Value) -> Built {
    let recipe = Recipe::parse(&source.to_string()).unwrap();
    let built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let problems = built.model.check(built.result);
    assert!(problems.is_empty(), "{problems:?}");
    built
}

fn q(n: i64, d: i64) -> Ball {
    Ball::from_rational(&Rational::from_ratio(n, d).unwrap(), 192)
}

fn volume(built: &Built, expected: &Ball) {
    let mass = catallax_measure::mass_properties(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(mass.marks.is_empty());
    assert!(
        mass.value.volume.lo <= expected.lo() && mass.value.volume.hi >= expected.hi(),
        "{:?} versus {expected:?}",
        mass.value.volume
    );
    assert!(mass.value.volume.width() <= Rational::parse("1e-9").unwrap());
}

#[test]
fn circle_profile_bends_round_a_quarter_torus() {
    let built = build(&source(json!([[
        {"kind": "circle", "id": "rim", "centre": ["0", "0"], "radius": "1"}
    ]])));
    // Two unit cylinders of length 4 and a quarter of a torus with major radius 5.
    let pi = Ball::pi(192);
    volume(&built, &(q(8, 1) * pi.clone() + q(5, 2) * pi.clone() * pi));
}

#[test]
fn circle_profile_follows_a_bend_with_a_rational_non_cardinal_angle() {
    let mut source = source(json!([[
        {"kind": "circle", "id": "rim", "centre": ["0", "0"], "radius": "1"}
    ]]));
    // cos = 3/5, sin = 4/5: a rational rotation through an irrational angle.
    source["steps"][1]["segments"] = json!([
        {"kind": "line", "id": "rise", "to": ["0", "0", "4"]},
        {"kind": "arc", "id": "bend", "centre": ["0", "5", "4"], "to": ["0", "2", "8"], "axis": ["-1", "0", "0"]}
    ]);
    let built = build(&source);
    // A unit disc 5 from the axis turns through 2 atan(1/2).
    let pi = Ball::pi(192);
    let angle = q(2, 1) * q(1, 2).atan();
    volume(&built, &(q(4, 1) * pi.clone() + q(5, 1) * pi * angle));
}

#[test]
fn stationary_turn_through_a_rational_rotation_joins_the_spans() {
    // A 2 x 1 rectangle 1 to 2 from the turn axis rises 4, turns through
    // the angle between (0, 0, 4) and (0, 3, 4), then runs 5 along it.
    let mut source = source(json!([[
        {"kind": "line", "id": "a", "to": ["2", "-2"]},
        {"kind": "line", "id": "b", "to": ["2", "-1"]},
        {"kind": "line", "id": "c", "to": ["0", "-1"]},
        {"kind": "line", "id": "d", "to": ["0", "-2"]}
    ]]));
    source["steps"][1]["segments"] = json!([
        {"kind": "line", "id": "rise", "to": ["0", "0", "4"]},
        {"kind": "line", "id": "run", "to": ["0", "3", "8"]}
    ]);
    let built = build(&source);
    // cos = 4/5, so the turn is 2 atan(1/3); the sector of radii 1 and 2 and
    // width 2 has volume 3 times that angle.
    let angle = q(2, 1) * q(1, 3).atan();
    volume(&built, &(q(18, 1) + q(3, 1) * angle));
    let faces = built.model.faces_of_body(built.result);
    let both = |f: &catallax_topology::FaceId| {
        let origins = built.model.face_origins(*f);
        ["rise", "run"].iter().all(|path| {
            origins
                .iter()
                .any(|o| matches!(&o.role, Role::Side { path: Some(p), .. } if p.as_str() == *path))
        })
    };
    assert_eq!(
        faces.iter().filter(|f| both(f)).count(),
        2,
        "the planar width sides stay maximal across the turn"
    );
}

#[test]
fn ellipse_and_bezier_profiles_sweep_along_straight_spans() {
    let mut ellipse = source(json!([[
        {"kind": "ellipse", "id": "rim", "centre": ["0", "0"], "axis": ["1", "0"], "ratio": "1/2"}
    ]]));
    ellipse["steps"][1]["segments"] =
        json!([{"kind": "line", "id": "rise", "to": ["0", "0", "4"]}]);
    let pi = Ball::pi(192);
    volume(&build(&ellipse), &(q(2, 1) * pi));
    // Collinear spans of a fixed frame join across their shared section.
    let mut arch = source(json!([[
        {"kind": "bezier", "id": "arch", "controls": [["0", "2"]], "to": ["1", "0"]},
        {"kind": "line", "id": "base", "to": ["-1", "0"]}
    ]]));
    arch["steps"][1]["segments"] = json!([
        {"kind": "line", "id": "rise", "to": ["0", "0", "4"]},
        {"kind": "line", "id": "more", "to": ["0", "0", "7"]}
    ]);
    arch["steps"][2]["orientation"] = json!("fixed");
    volume(&build(&arch), &q(28, 3));
}
