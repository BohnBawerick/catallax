//! Agreed 6.10 wrap cases W1 to W4 (docs/evidence/p6-wrap.md). On a
//! cylinder, arc length becomes an angle in radians, so a wrap of a rational
//! length is not exact: the numerical evaluator builds it under its stated
//! tolerance. Each volume is compared with the true wrapped solid's: a
//! region of area A raised or sunk by h on a cylinder of radius R adds or
//! takes A h (1 + h / 2R) outward, or A h (1 - h / 2R) inward. On a plane
//! the wrap is exact.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;

const APP_WORK: u64 = 100_000_000;

fn pose(rotation: [&str; 4], translation: [&str; 3]) -> Value {
    json!({"rotation":rotation,"translation":translation})
}

/// A sketch plane tangent to a cylinder on the z axis at x = radius: its x
/// runs down the axis and its y round it.
fn tangent(radius: &str, round: &str) -> Value {
    pose(["1", "0", "1", "0"], [radius, round, "20"])
}

fn rectangle() -> Value {
    json!([[
        {"kind":"line","id":"a","to":["3","-5"]},
        {"kind":"line","id":"b","to":["3","5"]},
        {"kind":"line","id":"c","to":["-3","5"]},
        {"kind":"line","id":"d","to":["-3","-5"]}
    ]])
}

/// A slot 12 long round the axis and 4 wide, with half circles at its ends.
fn slot() -> Value {
    json!([[
        {"kind":"line","id":"a","to":["2","4"]},
        {"kind":"arc","id":"b","centre":["0","4"],"to":["-2","4"],"turn":"ccw"},
        {"kind":"line","id":"c","to":["-2","-4"]},
        {"kind":"arc","id":"d","centre":["0","-4"],"to":["2","-4"],"turn":"ccw"}
    ]])
}

/// A parallelogram with two sides round the axis and two diagonal sides,
/// which wrap to helices.
fn parallelogram() -> Value {
    json!([[
        {"kind":"line","id":"a","to":["-3","3"]},
        {"kind":"line","id":"b","to":["3","5"]},
        {"kind":"line","id":"c","to":["3","-3"]},
        {"kind":"line","id":"d","to":["-3","-5"]}
    ]])
}

fn rod(radius: &str) -> Value {
    json!({"id":"rod","op":"cylinder","radius":radius,"height":"40",
        "pose":pose(["1","0","0","0"],["0","0","0"])})
}

fn wall(step: &str) -> Value {
    json!({"step":step,"role":{"side":{"segment":"wall"}}})
}

fn wrap(body: &str, face: Value, mode: &str, height: Option<&str>) -> Value {
    let mut step = json!({"id":"wrap","op":"wrap","profile":"sketch","body":body,
        "face":face,"mode":mode});
    if let Some(h) = height {
        step["height"] = json!(h);
    }
    step
}

fn recipe(name: &str, mut steps: Vec<Value>, plane: Value, loops: Value, last: Value) -> Recipe {
    steps.push(json!({"id":"sketch","op":"sketch","plane":plane,"loops":loops}));
    steps.push(last);
    let value = json!({"format":"catallax-recipe/6","name":name,"steps":steps,"result":"wrap"});
    Recipe::parse(&value.to_string()).unwrap()
}

/// Builds the wrap under the default 0.01 mm tolerance and returns the
/// volume enclosure's midpoint and width, and the result's face roles.
fn wrapped(recipe: &Recipe) -> ((f64, f64), Vec<Role>) {
    let (body, work) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(recipe, NumericalOptions::default(), &mut Decider::default())
    });
    let body = body.unwrap_or_else(|error| panic!("{}: {error:?} ({work:?})", recipe.name));
    let step = StepId::new("wrap").unwrap();
    let checks = &body.checks()[&step];
    eprintln!(
        "{}: {} pieces, {} checked points, largest error {} mm, build work {}",
        recipe.name, checks.sections, checks.checked_points, checks.max_sample_error_mm, work.used
    );
    assert!(checks.max_sample_error_mm <= 0.0025);
    let roles = body
        .face_origins()
        .values()
        .flatten()
        .filter(|o| o.step == step)
        .map(|o| o.role.clone())
        .collect();
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: Rational::parse("0.01").unwrap(),
    };
    let (properties, work) = with_operation_budget(APP_WORK, || {
        body.properties(&accuracy, &mut Decider::default())
    });
    assert!(!work.exhausted, "{work:?}");
    let volume = properties.unwrap().fitted.volume;
    let (lo, hi) = (volume.lo.to_f64_nearest(), volume.hi.to_f64_nearest());
    (((lo + hi) / 2.0, hi - lo), roles)
}

/// The fitted walls and cap lie within 0.01 mm of the true ones, so the
/// volumes differ by at most that times their area.
fn near(name: &str, actual: (f64, f64), ideal: f64, area: f64) {
    let allowed = 0.01 * area + actual.1;
    eprintln!(
        "{name}: volume {} (width {}), ideal {ideal}, difference {}, allowed {allowed}",
        actual.0,
        actual.1,
        actual.0 - ideal
    );
    assert!((actual.0 - ideal).abs() <= allowed);
}

fn side(roles: &[Role], segment: &str) -> bool {
    roles
        .iter()
        .any(|r| matches!(r, Role::Side { segment: s, .. } if s.as_str() == segment))
}

/// W1: a rectangle 10 round the axis and 6 along it, on a 40 mm rod:
/// scribed, embossed and debossed by 1, and edited.
#[test]
fn w1_a_rectangle_wraps_onto_a_rod() {
    let rod_volume = |r: f64| PI * r * r * 40.0;
    let area = 60.0;
    let cases = [
        ("W1 scribe", "20", "0", "scribe", None, 0.0),
        ("W1 emboss 1", "20", "0", "emboss", Some("1"), 61.5),
        ("W1 deboss 1", "20", "0", "deboss", Some("1"), -58.5),
        ("W1 emboss 2", "20", "0", "emboss", Some("2"), 126.0),
        ("W1 moved round", "20", "7", "emboss", Some("1"), 61.5),
        ("W1 rod 50", "25", "0", "emboss", Some("1"), 61.2),
    ];
    for (name, radius, round, mode, height, change) in cases {
        let recipe = recipe(
            name,
            vec![rod(radius)],
            tangent(radius, round),
            rectangle(),
            wrap("rod", wall("rod"), mode, height),
        );
        let (volume, roles) = wrapped(&recipe);
        let r: f64 = radius.parse().unwrap();
        near(name, volume, rod_volume(r) + change, 2.0 * area + 32.0);
        if mode == "scribe" {
            assert!(roles.contains(&Role::Start), "{name}: {roles:?}");
        } else {
            assert!(roles.contains(&Role::End), "{name}: {roles:?}");
            for segment in ["a", "b", "c", "d"] {
                assert!(side(&roles, segment), "{name}: {roles:?}");
            }
        }
    }
}

/// W2: a slot with half-circle ends, embossed by 1.
#[test]
fn w2_a_slot_embosses_onto_a_rod() {
    let area = 32.0 + 4.0 * PI;
    let recipe = recipe(
        "W2 slot",
        vec![rod("20")],
        tangent("20", "0"),
        slot(),
        wrap("rod", wall("rod"), "emboss", Some("1")),
    );
    let (volume, roles) = wrapped(&recipe);
    near(
        "W2 slot",
        volume,
        PI * 400.0 * 40.0 + area * 1.025,
        2.0 * area + 30.0,
    );
    assert!(side(&roles, "b") && side(&roles, "d"), "{roles:?}");
}

/// W3: a parallelogram with diagonal sides that wrap to helices, scribed
/// and embossed by 1.
#[test]
fn w3_a_parallelogram_wraps_with_helical_sides() {
    let area = 48.0;
    for (name, mode, height, change) in [
        ("W3 scribe", "scribe", None, 0.0),
        ("W3 emboss 1", "emboss", Some("1"), area * 1.025),
    ] {
        let recipe = recipe(
            name,
            vec![rod("20")],
            tangent("20", "0"),
            parallelogram(),
            wrap("rod", wall("rod"), mode, height),
        );
        let (volume, _) = wrapped(&recipe);
        near(name, volume, PI * 400.0 * 40.0 + change, 2.0 * area + 30.0);
    }
}

/// W4: a rectangle debossed by 1 into the wall of a 30 mm bore, outward
/// from the bore's axis.
#[test]
fn w4_a_rectangle_debosses_inside_a_bore() {
    let recipe = recipe(
        "W4 bore",
        vec![
            json!({"id":"outer","op":"cylinder","radius":"25","height":"40",
                "pose":pose(["1","0","0","0"],["0","0","0"])}),
            json!({"id":"bore","op":"cylinder","radius":"15","height":"42",
                "pose":pose(["1","0","0","0"],["0","0","-1"])}),
            json!({"id":"tube","op":"boolean","kind":"subtract","target":"outer","tool":"bore"}),
        ],
        tangent("15", "0"),
        rectangle(),
        wrap("tube", wall("bore"), "deboss", Some("1")),
    );
    let (volume, roles) = wrapped(&recipe);
    near(
        "W4 bore",
        volume,
        PI * (625.0 - 225.0) * 40.0 - 60.0 * (1.0 + 1.0 / 30.0),
        2.0 * 60.0 + 32.0,
    );
    assert!(roles.contains(&Role::End), "{roles:?}");
}

/// SolidDraft's rod: a sketch circle of radius 20 extruded 40. Its wall's
/// seam direction is as long as its radius. W1's rectangle, sketched on a
/// plane turned to stand on x = 20, embossed by 1.
#[test]
fn a_wrap_onto_an_extruded_circle_builds() {
    let rectangle = json!([[
        {"kind":"line","id":"a","to":["5","17"]},
        {"kind":"line","id":"b","to":["5","23"]},
        {"kind":"line","id":"c","to":["-5","23"]},
        {"kind":"line","id":"d","to":["-5","17"]}
    ]]);
    let recipe = recipe(
        "extruded rod",
        vec![
            json!({"id":"circle","op":"sketch","plane":pose(["1","0","0","0"],["0","0","0"]),
                "loops":[[{"kind":"circle","id":"rim","centre":["0","0"],"radius":"20"}]]}),
            json!({"id":"rod","op":"extrude","profile":"circle","distance":"40"}),
        ],
        pose(["-1", "-1", "-1", "-1"], ["20", "0", "0"]),
        rectangle,
        wrap(
            "rod",
            json!({"step":"rod","role":{"side":{"segment":"rim"}}}),
            "emboss",
            Some("1"),
        ),
    );
    let (volume, roles) = wrapped(&recipe);
    near(
        "extruded rod",
        volume,
        PI * 400.0 * 40.0 + 61.5,
        2.0 * 60.0 + 32.0,
    );
    assert!(roles.contains(&Role::End), "{roles:?}");
}

/// A bore cut through a block by an extruded sketch circle of radius 15,
/// with W4's rectangle debossed by 1 into its wall. The block's sides run
/// along the axis, farther from it than the deboss reaches.
#[test]
fn a_wrap_into_a_cut_bore_builds() {
    let recipe = recipe(
        "cut bore",
        vec![
            json!({"id":"block","op":"block","size":["60","60","40"],
                "pose":pose(["1","0","0","0"],["0","0","0"])}),
            json!({"id":"circle","op":"sketch","plane":pose(["1","0","0","0"],["0","0","-1"]),
                "loops":[[{"kind":"circle","id":"hole","centre":["30","30"],"radius":"15"}]]}),
            json!({"id":"bore","op":"extrude","profile":"circle","distance":"42"}),
            json!({"id":"plate","op":"boolean","kind":"subtract","target":"block","tool":"bore"}),
        ],
        pose(["1", "0", "1", "0"], ["45", "30", "20"]),
        rectangle(),
        wrap(
            "plate",
            json!({"step":"bore","role":{"side":{"segment":"hole"}}}),
            "deboss",
            Some("1"),
        ),
    );
    let (volume, roles) = wrapped(&recipe);
    near(
        "cut bore",
        volume,
        144_000.0 - PI * 225.0 * 40.0 - 60.0 * (1.0 + 1.0 / 30.0),
        2.0 * 60.0 + 32.0,
    );
    assert!(roles.contains(&Role::End), "{roles:?}");
}

/// On a plane the wrap is exact: the exact evaluator builds it, and the
/// raised volume is exactly the area times the height.
#[test]
fn a_wrap_onto_a_plane_is_exact() {
    for (mode, height, change) in [("emboss", Some("1"), 60.0), ("deboss", Some("2"), -120.0)] {
        let recipe = recipe(
            "plane",
            vec![json!({"id":"block","op":"block","size":["40","40","10"],
                "pose":pose(["1","0","0","0"],["0","0","0"])})],
            pose(["1", "0", "0", "0"], ["20", "20", "4"]),
            rectangle(),
            wrap("block", json!({"step":"block","role":"end"}), mode, height),
        );
        let mut dec = Decider::default();
        let built = catallax_features::evaluate(&recipe, &mut dec).unwrap();
        let volume = catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let expected = 16000.0 + change;
        let (lo, hi) = (
            volume.value.lo.to_f64_nearest(),
            volume.value.hi.to_f64_nearest(),
        );
        assert!(
            (lo - expected).abs() < 1e-6 && (hi - expected).abs() < 1e-6,
            "{mode}: {lo}..{hi} vs {expected}"
        );
    }
}

/// A scribe on a plane imprints the outline: the volume stays and the face
/// is split in two.
#[test]
fn a_scribe_onto_a_plane_splits_the_face() {
    let recipe = recipe(
        "plane scribe",
        vec![json!({"id":"block","op":"block","size":["40","40","10"],
            "pose":pose(["1","0","0","0"],["0","0","0"])})],
        pose(["1", "0", "0", "0"], ["20", "20", "4"]),
        rectangle(),
        wrap(
            "block",
            json!({"step":"block","role":"end"}),
            "scribe",
            None,
        ),
    );
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let faces = built.model.faces_of_body(built.result);
    eprintln!(
        "plane scribe: {} faces, origins {:?}",
        faces.len(),
        faces
            .iter()
            .map(|f| built.model.face_origins(*f).to_vec())
            .collect::<Vec<_>>()
    );
    assert_eq!(faces.len(), 7);
}

/// A cylinder wrap needs the numerical evaluator; the exact one says so.
#[test]
fn the_exact_evaluator_refuses_a_cylinder_wrap_by_name() {
    let recipe = recipe(
        "exact",
        vec![rod("20")],
        tangent("20", "0"),
        rectangle(),
        wrap("rod", wall("rod"), "emboss", Some("1")),
    );
    let error = catallax_features::evaluate(&recipe, &mut Decider::default()).expect_err("refused");
    assert!(
        format!("{error:?}").contains("wrap.requires-numerical-evaluation"),
        "{error:?}"
    );
}
