//! Lofts guided by rails (RECIPE.md section 4.12.1): certified station
//! refinement against each rail, admitted as numerical bodies.
//!
//! The cases follow solidcore's `tests/loft_rails.rs` (Apache-2.0), closed into
//! solid profiles; see docs/evidence/p16-guided-lofts.md.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::{Accuracy, Enclosure};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

const APP_WORK: u64 = 100_000_000;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn square(prefix: &str, half: &str) -> Value {
    let minus = format!("-{half}");
    json!([[
        {"kind": "line", "id": format!("{prefix}_0"), "to": [half, &minus]},
        {"kind": "line", "id": format!("{prefix}_1"), "to": [half, half]},
        {"kind": "line", "id": format!("{prefix}_2"), "to": [&minus, half]},
        {"kind": "line", "id": format!("{prefix}_3"), "to": [&minus, &minus]}
    ]])
}

fn line_rail(id: &str, from: [&str; 3], to: [&str; 3]) -> Value {
    json!({"id": id, "op": "path", "start": from,
        "segments": [{"kind": "line", "id": format!("{id}_line"), "to": to}]})
}

/// A quadratic Bezier rail through `via` as its middle control.
fn arch_rail(id: &str, from: [&str; 3], via: [&str; 3], to: [&str; 3]) -> Value {
    json!({"id": id, "op": "path", "start": from, "segments": [{
        "kind": "spline", "id": format!("{id}_arch"), "degree": 2,
        "control_points": [from, via, to], "weights": ["1", "1", "1"],
        "knots": ["0", "0", "0", "1", "1", "1"]}]})
}

/// A loft through squares of these half widths at heights 0 and 10, the
/// upper loop starting at `upper_start`, guided by `rails`.
fn loft(halves: [&str; 2], upper_start: &str, rails: &[Value]) -> Recipe {
    let mut steps = vec![
        json!({"id": "lower", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
            "loops": square("a", halves[0])}),
        json!({"id": "upper", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "10"]},
            "loops": square("b", halves[1])}),
    ];
    steps.extend(rails.iter().cloned());
    let mut loft = json!({"id": "loft", "op": "loft", "shape": "ruled", "sections": [
        {"profile": "lower", "start": ["a_0"]},
        {"profile": "upper", "start": [upper_start]}
    ]});
    if !rails.is_empty() {
        loft["rails"] = json!(rails.iter().map(|r| r["id"].clone()).collect::<Vec<_>>());
    }
    steps.push(loft);
    Recipe::parse(
        &json!({"format": "catallax-recipe/6", "name": "guided loft",
            "steps": steps, "result": "loft"})
        .to_string(),
    )
    .unwrap()
}

/// The exact volume of the loft without its rails.
fn plain_volume(recipe: &Recipe, expected: &str) {
    let plain = catallax_app::build(recipe, &Default::default(), &mut Decider::default()).unwrap();
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: q("1e-6"),
    };
    let mass = plain
        .mass_properties(&accuracy, &mut Decider::default())
        .unwrap();
    assert!(
        mass.value.volume.contains(&q(expected)),
        "{:?} excludes {expected}",
        mass.value.volume
    );
}

fn near(enclosure: &Enclosure, expected: f64, difference: f64) {
    assert!(
        enclosure.lo.to_f64_nearest() >= expected - difference
            && enclosure.hi.to_f64_nearest() <= expected + difference,
        "{enclosure:?} should lie within {difference} of {expected}"
    );
}

/// Builds the guided loft and checks every rail's certified bound against
/// the tolerance; returns the body and its span count.
fn guided(recipe: &Recipe, rails: usize) -> (numerical_sweeps::SweepBody, usize) {
    let options = NumericalOptions::default();
    let (body, work) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(recipe, options.clone(), &mut Decider::default())
    });
    let body = body.unwrap();
    assert!(!work.exhausted, "{work:?}");
    let checks = &body.checks()[&StepId::new("loft").unwrap()];
    assert_eq!(checks.rail_bounds_mm.len(), rails);
    for bound in &checks.rail_bounds_mm {
        assert!(
            *bound <= options.tolerance_mm.to_f64_nearest(),
            "{checks:?}"
        );
    }
    assert!(
        body.face_origins()
            .values()
            .flatten()
            .all(|origin| origin.step.as_str() == "loft")
    );
    let spans = checks.sections;
    (body, spans)
}

/// An enclosure of the fitted body's volume. It is a check of the shape, so
/// a coarse enclosure suffices.
fn volume(body: &numerical_sweeps::SweepBody) -> Enclosure {
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: q("0.05"),
    };
    let (properties, work) = with_operation_budget(APP_WORK, || {
        body.properties(&accuracy, &mut Decider::default())
    });
    assert!(!work.exhausted, "{work:?}");
    properties.unwrap().fitted.volume
}

/// solidcore's first rail case, `a_straight_rail_tapering_similar_sections_gives_the_frustum`:
/// a straight rail through corresponding corners of similar sections. Every
/// station's map is the identity, so the guided loft is the plain loft, and
/// its volume is the frustum's, 10/3 (4 + 16 + 8) = 280/3.
#[test]
fn a_straight_rail_tapering_similar_sections_gives_the_frustum() {
    plain_volume(&loft(["1", "2"], "b_0", &[]), "280/3");
    let rail = line_rail("rail", ["1", "-1", "0"], ["2", "-2", "10"]);
    let (body, _) = guided(&loft(["1", "2"], "b_0", &[rail]), 1);
    near(&volume(&body), 280.0 / 3.0, 0.05);
}

/// One arched rail through a corner of two equal squares (solidcore's
/// `four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges`, with
/// one rail): the station at height `z = 4t + 6t^2` is the square scaled
/// about the axis to `h = 1 + 2t - 2t^2`, so the volume is
/// `integral of 4 h^2 z' dt = 72`, where the plain loft is the prism of 40.
/// The rail rises unevenly, so no single cubic span follows it and the
/// stations are refined.
#[test]
fn an_arched_rail_bulges_the_sides_of_a_square_loft() {
    plain_volume(&loft(["1", "1"], "b_0", &[]), "40");
    let rail = arch_rail(
        "rail",
        ["1", "-1", "0"],
        ["2", "-2", "2"],
        ["1", "-1", "10"],
    );
    let (body, spans) = guided(&loft(["1", "1"], "b_0", &[rail]), 1);
    assert!(spans > 1, "{spans}");
    near(&volume(&body), 72.0, 0.2);
}

/// Two rails through opposite corners of a square whose correspondence turns
/// a quarter turn. The plain ruled loft pinches to half-diagonal
/// `sqrt(1 + (2t - 1)^2)` (volume 80/3); arched rails keep each station's
/// corners at `(1 + 2t - 2t^2, 2t - 1)`, so the volume is
/// `20 * integral of ((1 + 2t - 2t^2)^2 + (2t - 1)^2) = 128/3`.
#[test]
fn two_rails_turn_and_size_a_twisted_loft() {
    plain_volume(&loft(["1", "1"], "b_1", &[]), "80/3");
    let rails = [
        arch_rail("near", ["1", "-1", "0"], ["2", "0", "5"], ["1", "1", "10"]),
        arch_rail(
            "far",
            ["-1", "1", "0"],
            ["-2", "0", "5"],
            ["-1", "-1", "10"],
        ),
    ];
    let (body, _) = guided(&loft(["1", "1"], "b_1", &rails), 2);
    near(&volume(&body), 128.0 / 3.0, 0.2);
}

/// A rail that meets a later section away from its corresponding point is a
/// typed refusal, and the exact entry refuses any loft with rails.
#[test]
fn rails_off_the_correspondence_and_exact_builds_refuse() {
    let rail = line_rail("rail", ["1", "-1", "0"], ["2", "2", "10"]);
    let recipe = loft(["1", "2"], "b_0", &[rail]);
    let (error, _) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(
            &recipe,
            NumericalOptions::default(),
            &mut Decider::default(),
        )
    });
    assert_eq!(error.err().unwrap().code(), "loft.rail-off-section");
    let error =
        catallax_app::build(&recipe, &Default::default(), &mut Decider::default()).unwrap_err();
    assert_eq!(error.code(), "loft.requires-numerical-evaluation");
}

/// The section matching proposal pairs an upper square drawn from another
/// corner with the lower one: it starts the upper loop at the corner that
/// keeps the loft untwisted, and that loft is the frustum of 280/3.
#[test]
fn the_matching_proposal_starts_each_loop_at_its_corresponding_corner() {
    let mut value = serde_json::to_value(loft(["1", "2"], "b_0", &[])).unwrap();
    value["steps"][1]["loops"] = json!([[
        {"kind": "line", "id": "c_0", "to": ["2", "2"]},
        {"kind": "line", "id": "c_1", "to": ["-2", "2"]},
        {"kind": "line", "id": "c_2", "to": ["-2", "-2"]},
        {"kind": "line", "id": "c_3", "to": ["2", "-2"]}
    ]]);
    value["steps"][2]["sections"][1]["start"] = json!(["c_0"]);
    let recipe = Recipe::parse(&value.to_string()).unwrap();
    let profiles = ["lower", "upper"].map(|id| StepId::new(id).unwrap());
    let proposal =
        catallax_features::loft_proposal::propose(&recipe, &profiles, &mut Decider::default())
            .unwrap();
    assert!(proposal.reversed.is_empty());
    let starts: Vec<_> = proposal
        .sections
        .iter()
        .map(|s| s.start[0].as_str().to_owned())
        .collect();
    assert_eq!(starts, ["a_0", "c_3"]);
    value["steps"][2]["sections"] = serde_json::to_value(&proposal.sections).unwrap();
    plain_volume(&Recipe::parse(&value.to_string()).unwrap(), "280/3");
}

/// One arc rail along two equal circles (solidcore's
/// `six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin` with one
/// rail): the station at height `z` is the circle of radius
/// `h = sqrt(50 - (z - 5)^2) - 4`, so the volume is
/// `pi * integral of h^2 = pi (1130/3 - 100 pi)`.
#[test]
fn an_arc_rail_bulges_a_loft_between_circles() {
    let circle =
        |id: &str| json!([[{"kind": "circle", "id": id, "centre": ["0", "0"], "radius": "1"}]]);
    let mut value = serde_json::to_value(loft(["1", "1"], "b_0", &[])).unwrap();
    value["steps"][0]["loops"] = circle("a_0");
    value["steps"][1]["loops"] = circle("b_0");
    let rail = json!({"id": "rail", "op": "path", "start": ["1", "0", "0"], "segments": [{
        "kind": "arc", "id": "rail_arc", "centre": ["-4", "0", "5"], "to": ["1", "0", "10"],
        "axis": ["0", "-1", "0"]}]});
    value["steps"].as_array_mut().unwrap().insert(2, rail);
    value["steps"][3]["rails"] = json!(["rail"]);
    let (body, _) = guided(&Recipe::parse(&value.to_string()).unwrap(), 1);
    // Enclosing the area of rational-weight fits is the open rational-patch
    // area follow-up (LOFT-CASES.md), so this case checks the volume of a
    // fine preview mesh instead.
    let options = catallax_mesh::PreviewOptions {
        chord_tolerance: q("1e-3"),
        ..Default::default()
    };
    let mesh = body.preview(&options, &mut Decider::default()).unwrap();
    let volume: f64 = mesh
        .triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum();
    let pi = std::f64::consts::PI;
    let expected = pi * (1130.0 / 3.0 - 100.0 * pi);
    assert!(
        (volume - expected).abs() <= 0.5,
        "{volume} against {expected}"
    );
}
