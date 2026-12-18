//! Extrusions up to a torus face, and from one, with any profile (RECIPE.md
//! sections 4.1.2 and 4.1.2a). A plane cuts a ring torus along one square
//! root of the torus's minor angle, so the flat walls of a polygon profile
//! meet the torus in exact branches, as a circle's cylinder already did.
//! The rings are those of SolidDraft's extrusion cases: major radius 30,
//! tube radius 10, about the z axis.
use catallax_features::{Built, evaluate};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use serde_json::{Value, json};

const IDENTITY: [&str; 4] = ["1", "0", "0", "0"];
/// A quarter turn about x: local y becomes world z, and the normal world -y.
const UPRIGHT: [&str; 4] = ["1", "1", "0", "0"];
const MAJOR: f64 = 30.0;
const MINOR: f64 = 10.0;

fn pose(rotation: [&str; 4], translation: [&str; 3]) -> Value {
    json!({"rotation": rotation, "translation": translation})
}

fn rectangle(x: [&str; 2], y: [&str; 2]) -> Value {
    json!([[
        {"kind":"line","id":"bottom","to":[x[1],y[0]]},
        {"kind":"line","id":"right","to":[x[1],y[1]]},
        {"kind":"line","id":"top","to":[x[0],y[1]]},
        {"kind":"line","id":"left","to":[x[0],y[0]]}
    ]])
}

fn recipe(name: &str, steps: Vec<Value>, result: &str) -> Recipe {
    let value = json!({"format":"catallax-recipe/6","name":name,"steps":steps,"result":result});
    Recipe::parse(&value.to_string()).unwrap()
}

/// SolidDraft's ring: a circle of radius 10 about (30, 0) in the front plane,
/// turned a whole turn about z.
fn revolved_ring() -> Vec<Value> {
    vec![
        json!({"id":"meridian","op":"sketch","plane":pose(UPRIGHT,["0","0","0"]),
               "loops":[[{"kind":"circle","id":"tube","centre":["30","0"],"radius":"10"}]]}),
        json!({"id":"ring","op":"revolve","profile":"meridian",
               "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"angle":"360"}),
    ]
}

fn stock_ring() -> Vec<Value> {
    vec![
        json!({"id":"ring","op":"torus","major":"30","minor":"10","pose":pose(IDENTITY,["0","0","0"])}),
    ]
}

fn face(step: &str, segment: &str) -> Value {
    json!({"face":{"step":step,"role":{"side":{"segment":segment}}}})
}

fn build(recipe: &Recipe) -> Built {
    let (built, work) =
        with_operation_budget(100_000_000, || evaluate(recipe, &mut Decider::default()));
    let built = built.unwrap_or_else(|error| panic!("{}: {error} ({work:?})", recipe.name));
    assert!(
        built.model.check(built.result).is_empty(),
        "{}",
        recipe.name
    );
    assert!(
        built.model.body(built.result).marks.is_empty(),
        "{}",
        recipe.name
    );
    println!("{}: build work {}", recipe.name, work.used);
    built
}

/// The body's volume enclosure, which must hold `expected` within `tolerance`.
fn volume(built: &Built, expected: f64, tolerance: f64) {
    let (actual, work) = with_operation_budget(100_000_000, || {
        catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let actual = actual.unwrap_or_else(|error| panic!("{error} ({work:?})"));
    let low = actual.value.lo.to_f64_nearest();
    let high = actual.value.hi.to_f64_nearest();
    assert!(
        low - tolerance <= expected && expected <= high + tolerance,
        "{low}..{high} vs {expected}"
    );
}

/// The exact volume holds the rational `expected`.
fn exact_volume(built: &Built, expected: &str) {
    let (actual, work) = with_operation_budget(100_000_000, || {
        catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let actual = actual.unwrap_or_else(|error| panic!("{error} ({work:?})"));
    assert!(
        actual.value.contains(&Rational::parse(expected).unwrap()),
        "{actual:?} excludes {expected}"
    );
}

/// Every face belongs to `step`, with a start, an end and walls.
fn extrusion_names(built: &Built, step: &str) {
    let origins: Vec<_> = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .flat_map(|face| built.model.face_origins(face))
        .collect();
    assert!(origins.iter().all(|origin| origin.step.as_str() == step));
    for role in [Role::Start, Role::End] {
        assert!(origins.iter().any(|origin| origin.role == role), "{role:?}");
    }
    assert!(
        origins
            .iter()
            .any(|origin| matches!(origin.role, Role::Side { .. }))
    );
}

/// Simpson's rule in each direction on 400 steps.
fn simpson2(f: impl Fn(f64, f64) -> f64, x: [f64; 2], y: [f64; 2]) -> f64 {
    let n = 400;
    let weight = |i: i32| {
        if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        }
    };
    let (hx, hy) = ((x[1] - x[0]) / f64::from(n), (y[1] - y[0]) / f64::from(n));
    let mut sum = 0.0;
    for i in 0..=n {
        for j in 0..=n {
            sum += weight(i) * weight(j) * f(x[0] + hx * f64::from(i), y[0] + hy * f64::from(j));
        }
    }
    sum * hx * hy / 9.0
}

/// The height of the torus's upper sheet over `(x, y)`.
fn upper(x: f64, y: f64) -> f64 {
    (MINOR * MINOR - (x.hypot(y) - MAJOR).powi(2)).sqrt()
}

/// SolidDraft's `up_to_a_torus_says_coming_soon_and_keeps_the_part`: a 2 by
/// 2 column from 20 above the ring down to its tube, on the revolved ring
/// and on a stock torus, alone and joined to the ring.
#[test]
fn a_square_column_ends_on_the_ring() {
    let column = |ring: Vec<Value>, wall: &str| {
        let mut steps = ring;
        steps.extend([
            json!({"id":"profile","op":"sketch","plane":pose(IDENTITY,["0","0","20"]),
                   "loops":rectangle(["-1","1"],["34","36"])}),
            json!({"id":"column","op":"extrude_to","target":"ring","profile":"profile",
                   "direction":["0","0","-1"],"limit":face("ring",wall)}),
        ]);
        steps
    };
    let expected = simpson2(|x, y| 20.0 - upper(x, y), [-1.0, 1.0], [34.0, 36.0]);
    let ring = 2.0 * std::f64::consts::PI.powi(2) * MAJOR * MINOR * MINOR;
    for (name, steps) in [
        (
            "column to the revolved ring",
            column(revolved_ring(), "tube"),
        ),
        ("column to a stock ring", column(stock_ring(), "wall")),
    ] {
        let built = build(&recipe(name, steps.clone(), "column"));
        extrusion_names(&built, "column");
        volume(&built, expected, 1e-6);
        let mut joined = steps;
        joined.push(
            json!({"id":"joined","op":"boolean","kind":"union","target":"ring","tool":"column"}),
        );
        volume(
            &build(&recipe(&format!("{name}, joined"), joined, "joined")),
            ring + expected,
            1e-6,
        );
    }
}

/// SolidDraft's `starts_that_cannot_be_built_are_refused_by_name`, its torus
/// start: a 4 by 4 square under the tube starts on the tube's underside and
/// runs 2 along z, into the ring and, by a negative distance, out of it. A
/// translated cap sweeps 2 times the square's area exactly.
#[test]
fn a_square_starts_on_the_rings_underside() {
    let ring = 2.0 * std::f64::consts::PI.powi(2) * MAJOR * MINOR * MINOR;
    for (ring_steps, wall) in [(revolved_ring(), "tube"), (stock_ring(), "wall")] {
        for distance in ["2", "-2"] {
            let mut steps = ring_steps.clone();
            steps.extend([
                json!({"id":"profile","op":"sketch","plane":pose(IDENTITY,["0","0","-20"]),
                       "loops":rectangle(["28","32"],["-2","2"])}),
                json!({"id":"boss","op":"extrude_from","target":"ring","profile":"profile",
                       "start":face("ring",wall),"distance":distance}),
            ]);
            let name = format!("square from the {wall} by {distance}");
            let built = build(&recipe(&name, steps.clone(), "boss"));
            extrusion_names(&built, "boss");
            exact_volume(&built, "32");
            steps.push(
                json!({"id":"joined","op":"boolean","kind":"union","target":"ring","tool":"boss"}),
            );
            let joined = build(&recipe(&format!("{name}, joined"), steps, "joined"));
            // Inside the tube the boss adds nothing; below it, its 32.
            volume(
                &joined,
                ring + if distance == "2" { 0.0 } else { 32.0 },
                1e-6,
            );
        }
    }
}

/// A rectangle beside the ring runs toward the axis up to the tube's outside:
/// two of its walls are planes along the axis, two square to it.
#[test]
fn a_rectangle_beside_the_ring_ends_on_its_outside() {
    let mut steps = stock_ring();
    steps.extend([
        json!({"id":"profile","op":"sketch","plane":pose(UPRIGHT,["0","-60","0"]),
               "loops":rectangle(["28","32"],["-2","2"])}),
        json!({"id":"arm","op":"extrude_to","target":"ring","profile":"profile",
               "direction":["0","1","0"],"limit":face("ring","wall")}),
    ]);
    let built = build(&recipe("arm to the ring", steps, "arm"));
    extrusion_names(&built, "arm");
    let expected = simpson2(
        |x, z| 60.0 - ((MAJOR + (MINOR * MINOR - z * z).sqrt()).powi(2) - x * x).sqrt(),
        [28.0, 32.0],
        [-2.0, 2.0],
    );
    volume(&built, expected, 1e-6);
}
