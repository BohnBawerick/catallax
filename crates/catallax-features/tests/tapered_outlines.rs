//! Agreed 6.9 taper cases T1 to T4 (docs/evidence/p6-tapered-outlines.md):
//! outlines of lines and circular arcs drafted by a true draft angle. Lines
//! taper to planes and arcs to cones of the same angle. Each expected volume
//! is worked out here from the dimensions.
use catallax_features::{Built, evaluate};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::Surface;
use serde_json::{Value, json};
use std::f64::consts::PI;

fn recipe(name: &str, loops: Value, distance: &str, angle: &str) -> Recipe {
    let value = json!({
        "format":"catallax-recipe/6",
        "name":name,
        "steps":[
            {"id":"p","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"loops":loops},
            {"id":"tapered","op":"extrude_tapered","profile":"p","distance":distance,"angle":angle}
        ],
        "result":"tapered"
    });
    Recipe::parse(&value.to_string()).unwrap()
}

fn build(recipe: &Recipe) -> Built {
    let (built, work) =
        with_operation_budget(100_000_000, || evaluate(recipe, &mut Decider::default()));
    let built = built.unwrap_or_else(|error| panic!("{}: {error} ({work:?})", recipe.name));
    let (faults, _) = with_operation_budget(100_000_000, || {
        catallax_boolean::check_body(&built.model, built.result, &mut Decider::default())
    });
    let faults = faults.unwrap_or_else(|error| panic!("{}: {error}", recipe.name));
    assert!(faults.is_empty(), "{}: {faults:?}", recipe.name);
    assert!(
        built.model.body(built.result).marks.is_empty(),
        "{}",
        recipe.name
    );
    eprintln!("{}: {} build work", recipe.name, work.used);
    built
}

fn volume(built: &Built, expected: f64) {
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
    eprintln!(
        "volume [{low}, {high}] against {expected}, {} work",
        work.used
    );
    assert!(
        (low - expected).abs() < 1e-6 && (high - expected).abs() < 1e-6,
        "[{low}, {high}] against {expected}"
    );
}

fn cones(built: &Built) -> usize {
    built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .filter(|face| {
            matches!(
                built.model.geom().surface(built.model.face(*face).surface),
                Surface::Cone(_)
            )
        })
        .count()
}

/// Every face carries one origin of the tapered step: the caps `start` and
/// `end`, and each wall the `side` of its segment.
fn names(built: &Built) -> Vec<String> {
    let mut names: Vec<_> = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .map(|face| {
            let origins = built.model.face_origins(face);
            assert_eq!(origins.len(), 1);
            assert_eq!(origins[0].step.as_str(), "tapered");
            match &origins[0].role {
                Role::Start => "start".to_owned(),
                Role::End => "end".to_owned(),
                Role::Side { segment, .. } => segment.as_str().to_owned(),
                other => panic!("unexpected role {other:?}"),
            }
        })
        .collect();
    names.sort();
    names
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64) -> f64 {
    let n = 4000;
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

fn tangent(degrees: f64) -> f64 {
    degrees.to_radians().tan()
}

/// T1: a slot 10 by 4, two lines and two half circles of radius 2.
fn slot() -> Value {
    json!([[
        {"kind":"line","id":"lower","to":["3","-2"]},
        {"kind":"arc","id":"right","centre":["3","0"],"to":["3","2"],"turn":"ccw"},
        {"kind":"line","id":"upper","to":["-3","2"]},
        {"kind":"arc","id":"left","centre":["-3","0"],"to":["-3","-2"],"turn":"ccw"}
    ]])
}

/// At height z the slot keeps its straight length 6 and its half circles
/// have radius 2 - z tan(angle).
fn slot_volume(depth: f64, degrees: f64) -> f64 {
    simpson(
        |z| {
            let r = 2.0 - z * tangent(degrees);
            12.0 * r + PI * r * r
        },
        0.0,
        depth,
    )
}

#[test]
fn t1_a_slot_tapers_to_planes_and_cones() {
    for (depth, angle) in [("10", "5"), ("10", "3"), ("6", "5"), ("-10", "5")] {
        let built = build(&recipe("T1 slot", slot(), depth, angle));
        assert_eq!(cones(&built), 2);
        assert_eq!(
            names(&built),
            ["end", "left", "lower", "right", "start", "upper"]
        );
        volume(
            &built,
            slot_volume(depth.parse::<f64>().unwrap().abs(), angle.parse().unwrap()),
        );
    }
}

#[test]
fn t4_a_slot_tapers_outward() {
    let built = build(&recipe("T4 outward slot", slot(), "10", "-5"));
    assert_eq!(cones(&built), 2);
    volume(&built, slot_volume(10.0, -5.0));
}

/// T2: a D of radius 5, its diameter a line and its round a half circle,
/// meeting at two sharp corners.
#[test]
fn t2_a_d_shape_meets_at_sharp_conic_corners() {
    let loops = json!([[
        {"kind":"line","id":"flat","to":["5","0"]},
        {"kind":"arc","id":"round","centre":["0","0"],"to":["-5","0"],"turn":"ccw"}
    ]]);
    for angle in ["5", "-5"] {
        let built = build(&recipe("T2 D shape", loops.clone(), "10", angle));
        assert_eq!(cones(&built), 1);
        let t = tangent(angle.parse().unwrap());
        // At height z the flat moves to y = d and the round to radius 5 - d,
        // d = z tan(angle): a circular segment above the chord y = d.
        volume(
            &built,
            simpson(
                |z| {
                    let d = z * t;
                    let r = 5.0 - d;
                    r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
                },
                0.0,
                10.0,
            ),
        );
    }
}

/// T3: a rounded rectangle 20 by 12 with corner radius 3, and a round hole
/// of diameter 6 in its middle that widens as the outside narrows.
#[test]
fn t3_a_rounded_rectangle_with_a_hole() {
    let loops = json!([
        [
            {"kind":"line","id":"south","to":["7","-6"]},
            {"kind":"arc","id":"se","centre":["7","-3"],"to":["10","-3"],"turn":"ccw"},
            {"kind":"line","id":"east","to":["10","3"]},
            {"kind":"arc","id":"ne","centre":["7","3"],"to":["7","6"],"turn":"ccw"},
            {"kind":"line","id":"north","to":["-7","6"]},
            {"kind":"arc","id":"nw","centre":["-7","3"],"to":["-10","3"],"turn":"ccw"},
            {"kind":"line","id":"west","to":["-10","-3"]},
            {"kind":"arc","id":"sw","centre":["-7","-3"],"to":["-7","-6"],"turn":"ccw"}
        ],
        [{"kind":"circle","id":"hole","centre":["0","0"],"radius":"3"}]
    ]);
    for angle in ["5", "-5"] {
        let built = build(&recipe("T3 rounded rectangle", loops.clone(), "10", angle));
        assert_eq!(cones(&built), 5);
        assert_eq!(names(&built).len(), 11);
        let t = tangent(angle.parse().unwrap());
        volume(
            &built,
            simpson(
                |z| {
                    let d = z * t;
                    let (a, b, round, hole) = (10.0 - d, 6.0 - d, 3.0 - d, 3.0 + d);
                    4.0 * a * b - (4.0 - PI) * round * round - PI * hole * hole
                },
                0.0,
                10.0,
            ),
        );
    }
}

/// A taper that would close the slot, or turn a half circle inside out, is
/// refused by name rather than built.
#[test]
fn a_taper_that_closes_the_outline_is_refused() {
    let (built, _) = with_operation_budget(100_000_000, || {
        evaluate(
            &recipe("closed slot", slot(), "30", "5"),
            &mut Decider::default(),
        )
    });
    match built {
        Err(catallax_features::BuildError::Geometry { refusal, .. }) => {
            assert_eq!(refusal.code, "draft.unsupported-arrangement", "{refusal}");
        }
        Err(error) => panic!("not a geometric refusal: {error}"),
        Ok(_) => panic!("a slot of width 4 tapered over 30 by 5 degrees built"),
    }
}
