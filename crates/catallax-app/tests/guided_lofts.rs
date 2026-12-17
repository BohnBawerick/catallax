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
    guided_within(recipe, rails, NumericalOptions::default())
}

/// [`guided`] under the stated tolerance.
fn guided_within(
    recipe: &Recipe,
    rails: usize,
    options: NumericalOptions,
) -> (numerical_sweeps::SweepBody, usize) {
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
    eprintln!(
        "{}: {spans} spans, rail bounds {:?} mm, build work {}",
        std::thread::current().name().unwrap_or("guided loft"),
        checks.rail_bounds_mm,
        work.used
    );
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
    catallax_app::build(
        &Recipe::parse(&value.to_string()).unwrap(),
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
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

/// A quadratic Bezier rail from `from` to `to` through `apex` at its middle.
fn bulge_rail(id: &str, from: [&str; 3], apex: [&str; 3], to: [&str; 3]) -> Value {
    let control: Vec<String> = (0..3)
        .map(|i| (q("2") * q(apex[i]) - (q(from[i]) + q(to[i])) * q("1/2")).to_string())
        .collect();
    let via: Vec<&str> = control.iter().map(String::as_str).collect();
    arch_rail(id, from, [via[0], via[1], via[2]], to)
}

/// solidcore's `four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges`:
/// four rails, one up each corner of two equal squares, bulge out through
/// `(1.5 x, 1.5 y, 5)`. Each rail is a quadratic, so the station at height
/// `10 t` is the square scaled to `h = 1 + 2t - 2t^2`, and the volume is
/// `integral of 40 h^2 dt = 72`, against the plain prism's 40.
#[test]
fn four_rails_bulge_the_sides_of_a_square_loft_through_their_bulges() {
    plain_volume(&loft(["1", "1"], "b_0", &[]), "40");
    let corners = [["1", "-1"], ["1", "1"], ["-1", "1"], ["-1", "-1"]];
    let apex = |c: &str| if c.starts_with('-') { "-3/2" } else { "3/2" };
    let rails: Vec<Value> = corners
        .iter()
        .enumerate()
        .map(|(i, [x, y])| {
            bulge_rail(
                &format!("rail{i}"),
                [x, y, "0"],
                [apex(x), apex(y), "5"],
                [x, y, "10"],
            )
        })
        .collect();
    let (body, _) = guided(&loft(["1", "1"], "b_0", &rails), 4);
    near(&volume(&body), 72.0, 0.2);
}

/// solidcore's `a_straight_column_with_a_line_within_the_tolerance_builds_under_three_rails`:
/// three equal squares of side 20 at heights 0, 20 and 40, three straight
/// rails up three corners. Every station map is the identity: the prism of
/// 16000.
#[test]
fn three_rails_up_a_column_of_squares_keep_the_prism() {
    let mut value = serde_json::to_value(loft(["10", "10"], "b_0", &[])).unwrap();
    value["steps"][1]["plane"]["translation"] = json!(["0", "0", "20"]);
    value["steps"].as_array_mut().unwrap().insert(
        2,
        json!({"id": "top", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "40"]},
            "loops": square("c", "10")}),
    );
    value["steps"][3]["sections"] = json!([
        {"profile": "lower", "start": ["a_0"]},
        {"profile": "upper", "start": ["b_0"]},
        {"profile": "top", "start": ["c_0"]}
    ]);
    plain_volume(&Recipe::parse(&value.to_string()).unwrap(), "16000");
    let rails = [
        line_rail("r0", ["10", "-10", "0"], ["10", "-10", "40"]),
        line_rail("r1", ["10", "10", "0"], ["10", "10", "40"]),
        line_rail("r2", ["-10", "10", "0"], ["-10", "10", "40"]),
    ];
    for rail in &rails {
        value["steps"]
            .as_array_mut()
            .unwrap()
            .insert(3, rail.clone());
    }
    value["steps"][6]["rails"] = json!(["r0", "r1", "r2"]);
    let (body, _) = guided(&Recipe::parse(&value.to_string()).unwrap(), 3);
    near(&volume(&body), 16000.0, 1.0);
}

/// solidcore's `six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin`,
/// with exact circles: radius 5 at height 0 and 10 at height 10, six
/// straight rails from rational points of the lower circle to the points
/// above them. Every station map is the similarity of the frustum, whose
/// volume is `1750 pi / 3`.
#[test]
fn six_rails_round_a_circle_to_circle_frustum_stay_on_the_skin() {
    let circle = |id: &str, r: &str| json!([[{"kind": "circle", "id": id, "centre": ["0", "0"], "radius": r}]]);
    let mut value = serde_json::to_value(loft(["1", "1"], "b_0", &[])).unwrap();
    value["steps"][0]["loops"] = circle("a_0", "5");
    value["steps"][1]["loops"] = circle("b_0", "10");
    let pi = std::f64::consts::PI;
    catallax_app::build(
        &Recipe::parse(&value.to_string()).unwrap(),
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let points = [
        ["5", "0"],
        ["3", "4"],
        ["-3", "4"],
        ["-5", "0"],
        ["-3", "-4"],
        ["3", "-4"],
    ];
    let mut ids = Vec::new();
    for (i, [x, y]) in points.iter().enumerate() {
        let id = format!("rail{i}");
        let (tx, ty) = ((q("2") * q(x)).to_string(), (q("2") * q(y)).to_string());
        let rail = line_rail(&id, [x, y, "0"], [&tx, &ty, "10"]);
        value["steps"].as_array_mut().unwrap().insert(2, rail);
        ids.push(id);
    }
    let last = value["steps"].as_array().unwrap().len() - 1;
    value["steps"][last]["rails"] = json!(ids);
    let (body, _) = guided(&Recipe::parse(&value.to_string()).unwrap(), 6);
    near_mesh(&body, 1750.0 * pi / 3.0, 2.0);
}

/// The volume of a fine preview mesh, for fitted rational patches whose area
/// enclosure is the open rational-patch follow-up (LOFT-CASES.md). The
/// preview claims no bound; at a 0.0001 mm chord its volume is well inside the
/// differences checked.
fn mesh_volume(body: &numerical_sweeps::SweepBody) -> f64 {
    let options = catallax_mesh::PreviewOptions {
        chord_tolerance: q("1e-4"),
        max_vertices: 4_000_000,
        ..Default::default()
    };
    let mesh = body.preview(&options, &mut Decider::default()).unwrap();
    mesh.triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
            (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

fn near_mesh(body: &numerical_sweeps::SweepBody, expected: f64, difference: f64) {
    let volume = mesh_volume(body);
    assert!(
        (volume - expected).abs() <= difference,
        "{volume} against {expected}"
    );
}

/// A quarter turn about x: local y becomes world z, and the normal world -y.
const UPRIGHT: [&str; 4] = ["1", "1", "0", "0"];
const IDENTITY: [&str; 4] = ["1", "0", "0", "0"];

fn sketch(id: &str, rotation: [&str; 4], translation: [&str; 3], loops: Value) -> Value {
    json!({"id": id, "op": "sketch",
        "plane": {"rotation": rotation, "translation": translation}, "loops": loops})
}

/// A ruled loft through `sections`, each a sketch step and the segment its
/// loop starts at, guided by `rails`.
fn ruled_loft(mut steps: Vec<Value>, sections: &[(&str, &str)], rails: &[Value]) -> Recipe {
    steps.extend(rails.iter().cloned());
    let sections: Vec<Value> = sections
        .iter()
        .map(|(profile, start)| json!({"profile": profile, "start": [start]}))
        .collect();
    let mut loft = json!({"id": "loft", "op": "loft", "shape": "ruled", "sections": sections});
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

/// An enclosure of the volume of the loft without its rails, built exactly.
fn plain_enclosure(recipe: &Recipe) -> Enclosure {
    let plain = catallax_app::build(recipe, &Default::default(), &mut Decider::default()).unwrap();
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: q("1e-6"),
    };
    plain
        .mass_properties(&accuracy, &mut Decider::default())
        .unwrap()
        .value
        .volume
}

fn point(p: &[Rational]) -> Vec<String> {
    p.iter().map(Rational::to_string).collect()
}

/// A straight rail between two exact points.
fn rail_between(id: &str, from: &[Rational], to: &[Rational]) -> Value {
    json!({"id": id, "op": "path", "start": point(from),
        "segments": [{"kind": "line", "id": format!("{id}_line"), "to": point(to)}]})
}

/// solidcore's `a_half_frustum_along_two_straight_rails_is_exact`: half discs
/// of radius 10 at `y = 0` and 5 at `y = 30`, flat side on `x = 0`, guided
/// by straight rails over the flat side's top edge and along the rim at
/// `z = 0`. Both station maps are the frustum's similarity, so the loft is
/// the half frustum, `pi h (R1^2 + R1 R2 + R2^2) / 6 = 875 pi`.
#[test]
fn a_half_frustum_along_two_straight_rails() {
    let half = |id: &str, y: &str, r: &str| {
        let minus = format!("-{r}");
        sketch(
            id,
            UPRIGHT,
            ["0", y, "0"],
            json!([[
                {"kind": "arc", "id": format!("{id}_rim"), "centre": ["0", "0"], "to": ["0", r], "turn": "ccw"},
                {"kind": "line", "id": format!("{id}_flat"), "to": ["0", &minus]}
            ]]),
        )
    };
    let steps = vec![half("lower", "0", "10"), half("upper", "30", "5")];
    let sections = [("lower", "lower_rim"), ("upper", "upper_rim")];
    let pi = std::f64::consts::PI;
    near(
        &plain_enclosure(&ruled_loft(steps.clone(), &sections, &[])),
        875.0 * pi,
        1e-3,
    );
    let rails = [
        line_rail("top", ["0", "0", "10"], ["0", "30", "5"]),
        line_rail("rim", ["10", "0", "0"], ["5", "30", "0"]),
    ];
    let (body, _) = guided(&ruled_loft(steps, &sections, &rails), 2);
    // Both station maps are the identity, so the guided loft is the plain
    // one; the preview tessellates the fitted half circles a little inside
    // them, which costs about 0.2 % of the volume here.
    near_mesh(&body, 875.0 * pi, 875.0 * pi * 0.003);
}

/// solidcore's `a_column_whose_curves_pair_within_the_tolerance_builds_under_three_rails`,
/// closed into triangles: the bent polyline `(10, 0), (0, 10), (-10, 0)` at
/// heights 0, 20 and 40, closed by its chord, with straight rails up its
/// corners. Catallax sections are exact, so the curves pair exactly. Every
/// station map is the identity: the prism of 100 by 40.
#[test]
fn three_rails_up_a_column_of_triangles_keep_the_prism() {
    let triangle = |id: &str, z: &str| {
        sketch(
            id,
            IDENTITY,
            ["0", "0", z],
            json!([[
                {"kind": "line", "id": format!("{id}_0"), "to": ["0", "10"]},
                {"kind": "line", "id": format!("{id}_1"), "to": ["-10", "0"]},
                {"kind": "line", "id": format!("{id}_2"), "to": ["10", "0"]}
            ]]),
        )
    };
    let steps = vec![triangle("a", "0"), triangle("b", "20"), triangle("c", "40")];
    let sections = [("a", "a_0"), ("b", "b_0"), ("c", "c_0")];
    plain_volume(&ruled_loft(steps.clone(), &sections, &[]), "4000");
    let rails = [
        line_rail("r0", ["10", "0", "0"], ["10", "0", "40"]),
        line_rail("r1", ["0", "10", "0"], ["0", "10", "40"]),
        line_rail("r2", ["-10", "0", "0"], ["-10", "0", "40"]),
    ];
    let (body, _) = guided(&ruled_loft(steps, &sections, &rails), 3);
    near(&volume(&body), 4000.0, 1.0);
}

/// solidcore's `a_line_section_takes_an_arc_sections_weights_under_three_rails`,
/// closed by the radii: the chord from `(10, 0)` to `(0, 10)` at height 0
/// and the quarter arc between the same points at height 40, with straight
/// rails up the three corners. Every station map is the identity, so the
/// guided loft is the plain one. At height `40 v` its section is bounded by
/// the radii and `(1 - v) C(u) + v A(u)`, the chord `C` and the arc `A` at
/// one chart parameter, where `A` is the rational quadratic with controls
/// `(10, 0), (10, 10), (0, 10)` and middle weight `sqrt(1/2)`. Its area is
/// half the integral of `P x P'`, and the volume 40 times its integral.
#[test]
fn three_rails_guide_a_chord_to_a_quarter_arc() {
    let closed = |first: Value| {
        json!([[
            first,
            {"kind": "line", "id": "down", "to": ["0", "0"]},
            {"kind": "line", "id": "out", "to": ["10", "0"]}
        ]])
    };
    let steps = vec![
        sketch(
            "lower",
            IDENTITY,
            ["0", "0", "0"],
            closed(json!({"kind": "line", "id": "chord", "to": ["0", "10"]})),
        ),
        sketch(
            "upper",
            IDENTITY,
            ["0", "0", "40"],
            closed(
                json!({"kind": "arc", "id": "arc", "centre": ["0", "0"], "to": ["0", "10"], "turn": "ccw"}),
            ),
        ),
    ];
    let sections = [("lower", "chord"), ("upper", "arc")];
    catallax_app::build(
        &ruled_loft(steps.clone(), &sections, &[]),
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = |u: f64| {
        let (a, b, c) = ((1.0 - u) * (1.0 - u), 2.0 * w * u * (1.0 - u), u * u);
        let weight = a + b + c;
        [
            (10.0 * a + 10.0 * b) / weight,
            (10.0 * b + 10.0 * c) / weight,
        ]
    };
    let section = |v: f64, u: f64| {
        let a = arc(u);
        [
            (1.0 - v) * 10.0 * (1.0 - u) + v * a[0],
            (1.0 - v) * 10.0 * u + v * a[1],
        ]
    };
    let simpson = |f: &dyn Fn(f64) -> f64| {
        let n = 400;
        let h = 1.0 / f64::from(n);
        (0..=n)
            .map(|i| {
                let weight = if i == 0 || i == n {
                    1.0
                } else if i % 2 == 1 {
                    4.0
                } else {
                    2.0
                };
                weight * f(f64::from(i) * h)
            })
            .sum::<f64>()
            * h
            / 3.0
    };
    let area = |v: f64| {
        simpson(&|u: f64| {
            let h = 1e-6;
            let p = section(v, u);
            let (lo, hi) = (section(v, (u - h).max(0.0)), section(v, (u + h).min(1.0)));
            let span = (u + h).min(1.0) - (u - h).max(0.0);
            let d = [(hi[0] - lo[0]) / span, (hi[1] - lo[1]) / span];
            (p[0] * d[1] - p[1] * d[0]) / 2.0
        })
    };
    let expected = 40.0 * simpson(&area);
    let rails = [
        line_rail("r0", ["10", "0", "0"], ["10", "0", "40"]),
        line_rail("r1", ["0", "10", "0"], ["0", "10", "40"]),
        line_rail("r2", ["0", "0", "0"], ["0", "0", "40"]),
    ];
    let (body, _) = guided(&ruled_loft(steps, &sections, &rails), 3);
    near_mesh(&body, expected, 0.5);
}

/// solidcore's cubic quarter arc of radius `r`: `(r, 0)`, `(r, k r)`,
/// `(k r, r)`, `(0, r)` with `k = 0.5522847498`.
fn cubic_quarter(r: &Rational) -> [[Rational; 2]; 4] {
    let k = &q("0.5522847498") * r;
    let zero = Rational::zero();
    [
        [r.clone(), zero.clone()],
        [r.clone(), k.clone()],
        [k, r.clone()],
        [zero, r.clone()],
    ]
}

/// The point of a cubic Bezier at `t`.
fn bezier_at(p: &[[Rational; 2]; 4], t: &Rational) -> [Rational; 2] {
    let s = &Rational::one() - t;
    let three = q("3");
    let b = [
        &(&s * &s) * &s,
        &(&(&three * &s) * &s) * t,
        &(&(&three * &s) * t) * t,
        &(t * t) * t,
    ];
    std::array::from_fn(|axis| {
        p.iter()
            .zip(&b)
            .fold(Rational::zero(), |sum, (p, b)| &sum + &(&p[axis] * b))
    })
}

/// A quarter disc bounded by the cubic quarter arc of radius `r` and its
/// radii, at height `z`.
fn quarter_disc(id: &str, r: &str, z: &str) -> Value {
    let p = cubic_quarter(&q(r));
    let xy = |p: &[Rational; 2]| point(p);
    sketch(
        id,
        IDENTITY,
        ["0", "0", z],
        json!([[
            {"kind": "bezier", "id": format!("{id}_arc"), "controls": [xy(&p[1]), xy(&p[2])], "to": xy(&p[3])},
            {"kind": "line", "id": format!("{id}_down"), "to": ["0", "0"]},
            {"kind": "line", "id": format!("{id}_out"), "to": [r, "0"]}
        ]]),
    )
}

/// solidcore's `eleven_rails_on_quarter_arcs_with_one_bulging_stay_on_the_skin`
/// and `sixteen_rails_on_single_span_arcs_with_one_bulging_stay_on_the_skin`:
/// quarter discs of radius 5 at height 0 and 10 at height 10, each arc one
/// cubic span, and `count` rails from the arcs' points at equal parameters.
/// The rails are straight along the wall except the one at `bulging`, which
/// passes 1.3 times as far out half way up. Under solidcore's tolerance of
/// 0.001 every rail's bound holds, the plain loft is the frustum
/// `70 A / 3` of the lower area `A`, and the bulge only adds volume.
fn rails_on_quarter_arcs(count: i64, bulging: i64) {
    let steps = vec![
        quarter_disc("lower", "5", "0"),
        quarter_disc("upper", "10", "10"),
    ];
    let sections = [("lower", "lower_arc"), ("upper", "upper_arc")];
    let (lower, upper) = (cubic_quarter(&q("5")), cubic_quarter(&q("10")));
    let rails: Vec<Value> = (0..count)
        .map(|i| {
            let t = &Rational::from_i64(i) / &Rational::from_i64(count - 1);
            let [ax, ay] = bezier_at(&lower, &t);
            let [bx, by] = bezier_at(&upper, &t);
            let (a, b) = ([ax, ay, q("0")], [bx, by, q("10")]);
            let id = format!("rail{i}");
            if i == bulging {
                let out = |axis: usize| &q("13/20") * &(&a[axis] + &b[axis]);
                let apex = [out(0), out(1), q("5")];
                let control: Vec<Rational> = (0..3)
                    .map(|axis| &(&q("2") * &apex[axis]) - &(&q("1/2") * &(&a[axis] + &b[axis])))
                    .collect();
                json!({"id": id, "op": "path", "start": point(&a), "segments": [{
                    "kind": "spline", "id": format!("{id}_arch"), "degree": 2,
                    "control_points": [point(&a), point(&control), point(&b)],
                    "weights": ["1", "1", "1"], "knots": ["0", "0", "0", "1", "1", "1"]}]})
            } else {
                rail_between(&id, &a, &b)
            }
        })
        .collect();
    let plain = plain_enclosure(&ruled_loft(steps.clone(), &sections, &[]));
    // The lower area, half the integral of x y' - y x' along the arc.
    let p: Vec<[f64; 2]> = lower
        .iter()
        .map(|p| [p[0].to_f64_nearest(), p[1].to_f64_nearest()])
        .collect();
    let derivative = |t: f64| {
        let s = 1.0 - t;
        let w = [3.0 * s * s, 6.0 * s * t, 3.0 * t * t];
        std::array::from_fn::<f64, 2, _>(|axis| {
            (0..3).map(|i| w[i] * (p[i + 1][axis] - p[i][axis])).sum()
        })
    };
    let at = |t: f64| {
        let s = 1.0 - t;
        let w = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        std::array::from_fn::<f64, 2, _>(|axis| (0..4).map(|i| w[i] * p[i][axis]).sum())
    };
    let n = 2000;
    let area: f64 = (0..=n)
        .map(|i| {
            let t = f64::from(i) / f64::from(n);
            let ([x, y], [dx, dy]) = (at(t), derivative(t));
            let weight = if i == 0 || i == n {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * (x * dy - y * dx) / 2.0
        })
        .sum::<f64>()
        / f64::from(n)
        / 3.0;
    near(&plain, 70.0 * area / 3.0, 1e-3);
    let options = NumericalOptions {
        tolerance_mm: q("0.001"),
        ..NumericalOptions::default()
    };
    let count = rails.len();
    let (body, _) = guided_within(&ruled_loft(steps, &sections, &rails), count, options);
    let guided = mesh_volume(&body);
    assert!(
        guided > plain.hi.to_f64_nearest(),
        "{guided} against the plain {plain:?}"
    );
}

#[test]
fn eleven_rails_on_quarter_arcs_with_one_bulging_stay_on_the_skin() {
    rails_on_quarter_arcs(11, 5);
}

#[test]
fn sixteen_rails_on_quarter_arcs_with_one_bulging_stay_on_the_skin() {
    rails_on_quarter_arcs(16, 8);
}

fn refused(recipe: &Recipe, code: &str) {
    let (built, _) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(recipe, NumericalOptions::default(), &mut Decider::default())
    });
    assert_eq!(
        built.err().map(|error| error.code().to_owned()).as_deref(),
        Some(code)
    );
}

/// solidcore's `malformed_rail_lofts_are_refused`, in the cases a recipe can
/// state: seventeen rails, and two rails from one point of the first section.
#[test]
fn seventeen_rails_or_two_from_one_point_are_refused() {
    let up = |id: String, [x, y]: [&str; 2]| line_rail(&id, [x, y, "0"], [x, y, "10"]);
    let many: Vec<Value> = (0..17)
        .map(|i| up(format!("rail{i}"), ["1", "-1"]))
        .collect();
    refused(&loft(["1", "1"], "b_0", &many), "loft.rails-unsupported");
    let twins = [
        up("a".into(), ["1", "-1"]),
        up("b".into(), ["1", "-1"]),
        up("c".into(), ["-1", "1"]),
    ];
    refused(&loft(["1", "1"], "b_0", &twins), "loft.rails-meet");
}

/// A quadratic rail through three exact points, passing the middle one at
/// parameter `12/35`, where a rail from `x = 30` to `x = 380` meets `x = 150`.
fn through(id: &str, p: [[Rational; 3]; 3]) -> Value {
    let t = q("12/35");
    let s = &Rational::one() - &t;
    let denominator = &(&q("2") * &t) * &s;
    let control: Vec<Rational> = (0..3)
        .map(|axis| {
            let ends = &(&(&s * &s) * &p[0][axis]) + &(&(&t * &t) * &p[2][axis]);
            &(&p[1][axis] - &ends) / &denominator
        })
        .collect();
    json!({"id": id, "op": "path", "start": point(&p[0]), "segments": [{
        "kind": "spline", "id": format!("{id}_curve"), "degree": 2,
        "control_points": [point(&p[0]), point(&control), point(&p[2])],
        "weights": ["1", "1", "1"], "knots": ["0", "0", "0", "1", "1", "1"]}]})
}

/// solidcore's `a_fuselage_of_one_curve_ellipses_follows_a_rail_beside_its_seam`:
/// ellipses across `x = 30, 150, 380`, centred at heights 0, 5 and 5, with
/// semi-axes 22 by 20, 40 by 40 and 10 by 10 along y and z, each one closed
/// curve from the end of its first axis. Catallax rails pass through
/// corresponding points, so the four rails are quadratics through the
/// sections' quarter points: along `+y`, over the top, along `-y` and
/// under the bottom. Corresponding points interpolate linearly between
/// parallel ellipses, so each section area is quadratic along a piece and
/// the plain loft holds `sum h / 6 (A0 + 4 Am + A1) = 276200 pi`.
#[test]
fn four_rails_guide_a_fuselage_of_ellipses() {
    let at = [
        ("30", "0", "22", "20"),
        ("150", "5", "40", "40"),
        ("380", "5", "10", "10"),
    ];
    let sideways = ["1", "0", "1", "0"];
    let steps: Vec<Value> = at
        .iter()
        .enumerate()
        .map(|(i, (x, z, a, b))| {
            let ratio = (&q(b) / &q(a)).to_string();
            let centre = (-&q(z)).to_string();
            sketch(
                &format!("s{i}"),
                sideways,
                [x, "0", "0"],
                json!([[{"kind": "ellipse", "id": format!("e{i}"), "centre": [centre, "0"],
                    "axis": ["0", a], "ratio": ratio}]]),
            )
        })
        .collect();
    let sections = [("s0", "e0"), ("s1", "e1"), ("s2", "e2")];
    let pi = std::f64::consts::PI;
    near(
        &plain_enclosure(&ruled_loft(steps.clone(), &sections, &[])),
        276_200.0 * pi,
        1e-2,
    );
    // The quarter point of each section at (dy, dz) times its semi-axes.
    let quarter = |dy: i64, dz: i64| -> [[Rational; 3]; 3] {
        std::array::from_fn(|i| {
            let (x, z, a, b) = at[i];
            [
                q(x),
                &Rational::from_i64(dy) * &q(a),
                &q(z) + &(&Rational::from_i64(dz) * &q(b)),
            ]
        })
    };
    let rails = [
        through("side", quarter(1, 0)),
        through("top", quarter(0, 1)),
        through("other_side", quarter(-1, 0)),
        through("bottom", quarter(0, -1)),
    ];
    let options = NumericalOptions {
        tolerance_mm: q("0.05"),
        ..NumericalOptions::default()
    };
    guided_within(&ruled_loft(steps, &sections, &rails), 4, options);
}

/// The degree-five Bezier through six exact points at the parameters `t`:
/// the controls solve the Bernstein system exactly.
fn interpolate(points: &[[Rational; 3]], t: &[Rational]) -> Vec<[Rational; 3]> {
    let n = points.len();
    let binomial = [1, 5, 10, 10, 5, 1];
    let mut rows: Vec<Vec<Rational>> = t
        .iter()
        .zip(points)
        .map(|(t, p)| {
            let s = &Rational::one() - t;
            let mut row: Vec<Rational> = (0..n)
                .map(|j| {
                    let mut value = Rational::from_i64(binomial[j]);
                    for _ in 0..j {
                        value = &value * t;
                    }
                    for _ in j..n - 1 {
                        value = &value * &s;
                    }
                    value
                })
                .collect();
            row.extend(p.iter().cloned());
            row
        })
        .collect();
    for column in 0..n {
        let pivot = (column..n).find(|&r| !rows[r][column].is_zero()).unwrap();
        rows.swap(column, pivot);
        let lead = rows[column][column].clone();
        rows[column] = rows[column].iter().map(|v| v / &lead).collect();
        for r in 0..n {
            if r != column && !rows[r][column].is_zero() {
                let factor = rows[r][column].clone();
                let pivot_row = rows[column].clone();
                rows[r] = rows[r]
                    .iter()
                    .zip(&pivot_row)
                    .map(|(v, p)| v - &(&factor * p))
                    .collect();
            }
        }
    }
    rows.iter()
        .map(|row| [row[n].clone(), row[n + 1].clone(), row[n + 2].clone()])
        .collect()
}

/// solidcore's `a_half_nose_along_two_rails_keeps_its_symmetry_plane_and_its_flat_bottom`:
/// six closed sections on the planes `y = 0 ... 128`, each a line along its
/// flat bottom `z = 10`, a cubic over its top and a line down its inner side
/// on `x = 0`, guided by a rail over the top in `x = 0` and a rail along the
/// bottom corner in `z = 10`, each the quintic through the sections' points.
/// The plain loft keeps both planes, and each rail lies in one, so every
/// station is sized along each plane and not turned: no point of the guided
/// loft passes `x = 0` or `z = 10`, where turned stations tilted the inner
/// side off its plane.
#[test]
fn a_half_nose_along_two_rails_keeps_its_flat_sides() {
    let ys = ["0", "30", "60", "90", "115", "128"];
    let widths = ["21", "39/2", "33/2", "25/2", "17/2", "11/2"];
    let heights = ["40", "39", "36", "31", "23", "18"];
    let steps: Vec<Value> = (0..6)
        .map(|i| {
            let (w, h) = (q(widths[i]), q(heights[i]));
            let rise = &q("10") + &(&q("11/20") * &(&h - &q("10")));
            let inset = &q("11/20") * &w;
            sketch(
                &format!("s{i}"),
                UPRIGHT,
                ["0", ys[i], "0"],
                json!([[
                    {"kind": "line", "id": format!("bottom{i}"), "to": [w.to_string(), "10"]},
                    {"kind": "bezier", "id": format!("over{i}"),
                        "controls": [[w.to_string(), rise.to_string()], [inset.to_string(), h.to_string()]],
                        "to": ["0", h.to_string()]},
                    {"kind": "line", "id": format!("inner{i}"), "to": ["0", "10"]}
                ]]),
            )
        })
        .collect();
    let sections: Vec<(String, String)> = (0..6)
        .map(|i| (format!("s{i}"), format!("bottom{i}")))
        .collect();
    let sections: Vec<(&str, &str)> = sections
        .iter()
        .map(|(a, b)| (a.as_str(), b.as_str()))
        .collect();
    plain_enclosure(&ruled_loft(steps.clone(), &sections, &[]));
    let t: Vec<Rational> = ys.iter().map(|y| &q(y) / &q("128")).collect();
    let rail = |id: &str, at: &dyn Fn(usize) -> [Rational; 3]| {
        let points: Vec<[Rational; 3]> = (0..6).map(at).collect();
        let controls = interpolate(&points, &t);
        json!({"id": id, "op": "path", "start": point(&points[0]), "segments": [{
            "kind": "spline", "id": format!("{id}_curve"), "degree": 5,
            "control_points": controls.iter().map(|c| point(c)).collect::<Vec<_>>(),
            "weights": ["1", "1", "1", "1", "1", "1"],
            "knots": ["0", "0", "0", "0", "0", "0", "1", "1", "1", "1", "1", "1"]}]})
    };
    let rails = [
        rail("top", &|i| [q("0"), q(ys[i]), q(heights[i])]),
        rail("side", &|i| [q(widths[i]), q(ys[i]), q("10")]),
    ];
    let options = NumericalOptions {
        tolerance_mm: q("0.001"),
        ..NumericalOptions::default()
    };
    let (body, _) = guided_within(&ruled_loft(steps, &sections, &rails), 2, options);
    let mesh = body
        .preview(
            &catallax_mesh::PreviewOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
    let low = |axis: usize| {
        mesh.positions
            .iter()
            .map(|p| p[axis])
            .fold(f64::INFINITY, f64::min)
    };
    assert!(low(0) >= -1e-9, "the inner side leaves x = 0: {}", low(0));
    assert!(
        low(2) >= 10.0 - 1e-9,
        "the bottom leaves z = 10: {}",
        low(2)
    );
}

/// solidcore's `perpendicular_sections_with_a_guide_can_have_nonplanar_interior_wires`:
/// a rectangle across `y = 0` and a trapezoid across `z = 0`, whose
/// corresponding corners interpolate to wires off any plane. The exact loft
/// has no certificate for them, so the numerical entry fits the plain loft;
/// a straight rail through the corresponding points `(0, 0, 10)` and
/// `(0, 10, 0)` is that loft's own guided edge, so both hold
/// `integral over x in [-2, 2] of (20 (22.5 + 1.25 x) - 100) / 2 = 700`.
#[test]
fn sections_at_right_angles_build_numerically_with_and_without_a_rail() {
    let steps = vec![
        sketch(
            "first",
            UPRIGHT,
            ["0", "0", "0"],
            json!([[
                {"kind": "line", "id": "a0", "to": ["2", "10"]},
                {"kind": "line", "id": "a1", "to": ["2", "20"]},
                {"kind": "line", "id": "a2", "to": ["-2", "20"]},
                {"kind": "line", "id": "a3", "to": ["-2", "10"]}
            ]]),
        ),
        sketch(
            "last",
            IDENTITY,
            ["0", "0", "0"],
            json!([[
                {"kind": "line", "id": "b0", "to": ["2", "10"]},
                {"kind": "line", "id": "b1", "to": ["2", "25"]},
                {"kind": "line", "id": "b2", "to": ["-2", "20"]},
                {"kind": "line", "id": "b3", "to": ["-2", "10"]}
            ]]),
        ),
    ];
    let sections = [("first", "a0"), ("last", "b0")];
    let plain = ruled_loft(steps.clone(), &sections, &[]);
    let error =
        catallax_app::build(&plain, &Default::default(), &mut Decider::default()).unwrap_err();
    assert_eq!(error.code(), "loft.admissibility-unproven");
    let (body, _) = guided(&plain, 0);
    near(&volume(&body), 700.0, 0.1);
    let rail = line_rail("rail", ["0", "0", "10"], ["0", "10", "0"]);
    let (body, _) = guided(&ruled_loft(steps, &sections, &[rail]), 1);
    near(&volume(&body), 700.0, 0.1);
}
