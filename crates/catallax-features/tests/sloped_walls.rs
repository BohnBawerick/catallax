//! Sloped walls at any angle: a moulded housing with rounded corners, bosses,
//! holes and a rib, and other shapes, joined, cut, measured and exported
//! (docs/evidence/p8-sloped-walls.md). Expected volumes are closed forms of
//! the true angle.
use catallax_features::{built_slopes, evaluate};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

/// What a whole part, its measurement or its file may each spend.
const PART: u64 = 100_000_000;

fn line(id: &str, x: &str, y: &str) -> Value {
    json!({"kind":"line","id":id,"to":[x, y]})
}
fn arc(id: &str, centre: [&str; 2], to: [&str; 2]) -> Value {
    json!({"kind":"arc","id":id,"centre":centre,"to":to,"turn":"ccw"})
}
fn circle(radius: &str) -> Value {
    json!([{"kind":"circle","id":"c","centre":["0","0"],"radius":radius}])
}
fn rounded(a: i32, b: i32, r: i32) -> Value {
    let s = |n: i32| n.to_string();
    let (p, q) = (a - r, b - r);
    json!([
        line("s", &s(p), &s(-b)),
        arc("se", [&s(p), &s(-q)], [&s(a), &s(-q)]),
        line("e", &s(a), &s(q)),
        arc("ne", [&s(p), &s(q)], [&s(p), &s(b)]),
        line("n", &s(-p), &s(b)),
        arc("nw", [&s(-p), &s(q)], [&s(-a), &s(q)]),
        line("w", &s(-a), &s(-q)),
        arc("sw", [&s(-p), &s(-q)], [&s(-p), &s(-b)])
    ])
}

/// Steps under construction; each tool is a tapered prism joined or cut.
struct Part {
    angle: String,
    turn: [&'static str; 4],
    steps: Vec<Value>,
    last: Option<String>,
}

impl Part {
    fn new(angle: &str) -> Self {
        Self {
            angle: angle.into(),
            turn: ["1", "0", "0", "0"],
            steps: Vec::new(),
            last: None,
        }
    }
    fn tool(&mut self, kind: &str, at: [&str; 3], outline: Value, distance: &str) {
        let n = self.steps.len();
        let (sketch, tool, joined) = (format!("s{n}"), format!("t{n}"), format!("j{n}"));
        self.steps
            .push(json!({"id":sketch,"op":"sketch","loops":[outline],
            "plane":{"rotation":self.turn,"translation":at}}));
        self.steps
            .push(json!({"id":tool,"op":"extrude_tapered","profile":sketch,
            "distance":distance,"angle":self.angle}));
        self.last = Some(match self.last.take() {
            None => tool,
            Some(target) => {
                self.steps
                    .push(json!({"id":joined,"op":"boolean","kind":kind,
                    "target":target,"tool":tool}));
                joined
            }
        });
    }
    fn recipe(self) -> Recipe {
        let value = json!({"format":"catallax-recipe/6","name":"part",
            "steps":self.steps,"result":self.last});
        Recipe::parse(&value.to_string()).unwrap()
    }
}

/// Builds, checks, measures and exports a part, and returns the build work.
fn prove(name: &str, recipe: &Recipe, expected: f64) -> u64 {
    let dec = &mut Decider::default();
    let (built, work) = with_operation_budget(PART, || evaluate(recipe, dec));
    let built = built.unwrap_or_else(|error| panic!("{name}: {error} ({work:?})"));
    let (faults, _) = with_operation_budget(PART, || {
        catallax_boolean::check_body(&built.model, built.result, &mut Decider::default())
    });
    assert!(faults.unwrap().is_empty(), "{name}");
    assert!(built.model.body(built.result).marks.is_empty(), "{name}");
    let (volume, _) = with_operation_budget(PART, || {
        catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    let volume = volume
        .unwrap_or_else(|error| panic!("{name}: {error}"))
        .value;
    for bound in [volume.lo.to_f64_nearest(), volume.hi.to_f64_nearest()] {
        assert!(
            (bound - expected).abs() < 1e-6,
            "{name}: {bound}, {expected}"
        );
    }
    let mut file = Vec::new();
    let (written, export) = with_operation_budget(PART, || {
        catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut Decider::default(),
            &mut file,
        )
    });
    written.unwrap_or_else(|error| panic!("{name}: {error}"));
    eprintln!("{name}: {} to build, {} to export", work.used, export.used);
    work.used
}

fn tangent(angle: &str) -> f64 {
    let angle = Rational::parse(angle).unwrap().to_f64_nearest();
    angle.to_radians().tan()
}
/// Exact for the quadratic sections here.
fn integral(section: impl Fn(f64) -> f64, height: f64) -> f64 {
    height / 6.0 * (section(0.0) + 4.0 * section(height / 2.0) + section(height))
}
fn rounded_volume(a: f64, b: f64, r: f64, height: f64, t: f64) -> f64 {
    integral(
        |z| 4.0 * (a - t * z) * (b - t * z) - (4.0 - PI) * (r - t * z).powi(2),
        height,
    )
}
fn round_volume(r: f64, height: f64, t: f64) -> f64 {
    integral(|z| PI * (r - t * z).powi(2), height)
}

/// The agreed housing, open at z = 0, with four bosses and their holes and one
/// rib from wall to wall.
fn housing(angle: &str) -> Recipe {
    let mut part = Part::new(angle);
    part.tool("", ["0", "0", "0"], rounded(50, 30, 6), "25");
    part.tool("subtract", ["0", "0", "0"], rounded(48, 28, 4), "23");
    let corners = [("40", "20"), ("-40", "20"), ("-40", "-20"), ("40", "-20")];
    for (x, y) in corners {
        part.tool("union", [x, y, "23"], circle("3"), "-15");
    }
    for (x, y) in corners {
        part.tool("subtract", [x, y, "8"], circle("1.25"), "12");
    }
    let rib = json!([
        line("s", "0.6", "-28.6"),
        line("e", "0.6", "28.6"),
        line("n", "-0.6", "28.6"),
        line("w", "-0.6", "-28.6")
    ]);
    part.tool("union", ["0", "0", "23"], rib, "-12");
    part.recipe()
}

#[test]
fn the_agreed_housing_builds_measures_and_exports() {
    for (angle, stated) in [("1", 27_591.71), ("2", 27_029.56)] {
        let t = tangent(angle);
        let base =
            rounded_volume(50.0, 30.0, 6.0, 25.0, t) - rounded_volume(48.0, 28.0, 4.0, 23.0, t);
        let bosses = 4.0 * (round_volume(3.0, 15.0, t) - round_volume(1.25, 12.0, t));
        let rib = integral(
            |s| (1.2 - 2.0 * t * s) * (56.0 - 2.0 * t * (23.0 - s)),
            12.0,
        );
        let expected = base + bosses + rib;
        assert!((expected - stated).abs() < 0.005);
        prove(&format!("housing {angle}"), &housing(angle), expected);
    }
}

/// The work of a join does not depend on the angle asked for.
#[test]
fn any_angle_costs_the_same() {
    let mut spent = Vec::new();
    for angle in ["0.25", "0.5", "1", "3", "7.3", "10"] {
        let mut part = Part::new(angle);
        part.tool("", ["0", "0", "0"], circle("15"), "10");
        part.tool("subtract", ["0", "0", "10"], rounded(9, 5, 3), "-8");
        let t = tangent(angle);
        let expected = round_volume(15.0, 10.0, t) - rounded_volume(9.0, 5.0, 3.0, 8.0, t);
        spent.push(prove(&format!("post {angle}"), &part.recipe(), expected));
    }
    let (least, most) = (spent.iter().min().unwrap(), spent.iter().max().unwrap());
    assert!(most < &(2 * least), "{spent:?}");
}

/// Outlines whose sides have irrational lengths give walls with irrational
/// normals at every angle.
#[test]
fn skew_walls_join_and_cut() {
    let outline = |points: &[[i32; 2]]| {
        let mut ends = points.to_vec();
        ends.rotate_left(1);
        Value::Array(
            ends.iter()
                .enumerate()
                .map(|(n, p)| line(&format!("l{n}"), &p[0].to_string(), &p[1].to_string()))
                .collect(),
        )
    };
    // An outline moved in by d encloses A - P d + K d^2.
    let volume = |points: &[[i32; 2]], height: f64, t: f64| {
        let n = points.len();
        let (mut area, mut length, mut corners) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let [a, b, c] = [i, (i + 1) % n, (i + 2) % n].map(|k| points[k].map(f64::from));
            let (u, v) = ([b[0] - a[0], b[1] - a[1]], [c[0] - b[0], c[1] - b[1]]);
            let (lu, lv) = (u[0].hypot(u[1]), v[0].hypot(v[1]));
            area += (a[0] * b[1] - a[1] * b[0]) / 2.0;
            length += lu;
            corners += (lu * lv - u[0] * v[0] - u[1] * v[1]) / (u[0] * v[1] - u[1] * v[0]);
        }
        integral(
            |z| area - length * t * z + corners * (t * z).powi(2),
            height,
        )
    };
    let (outside, pocket) = (
        [[-14, -11], [17, -9], [13, 12], [-9, 15]],
        [[-6, -5], [8, -4], [3, 7]],
    );
    let mut part = Part::new("3");
    part.tool("", ["0", "0", "0"], outline(&outside), "10");
    part.tool("subtract", ["0", "0", "10"], outline(&pocket), "-8");
    let t = tangent("3");
    prove(
        "skew",
        &part.recipe(),
        volume(&outside, 10.0, t) - volume(&pocket, 8.0, t),
    );
}

#[test]
fn a_recipe_lists_the_angles_it_does_not_build_as_asked() {
    let hole = |tip: &str, sink: &str| {
        let value = json!({"format":"catallax-recipe/6","name":"plate","result":"hole","steps":[
            {"id":"block","op":"block","size":["20","20","20"],
             "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
            {"id":"hole","op":"hole","target":"block","diameter":"4","depth":{"blind":"10"},
             "at":[{"id":"a","point":["10","10","20"],"direction":["0","0","-1"]}],
             "tip":{"cone":tip},"head":{"countersink":{"diameter":"8","angle":sink}}}]});
        Recipe::parse(&value.to_string()).unwrap()
    };
    let dec = &mut Decider::default();
    assert!(built_slopes(&hole("120", "90"), dec).unwrap().is_empty());
    let slopes = built_slopes(&hole("118", "82"), dec).unwrap();
    let asked: Vec<_> = slopes.iter().map(|s| s.asked_degrees.to_string()).collect();
    assert_eq!(asked, ["82", "118"]);
    for slope in slopes {
        assert_eq!(slope.step.as_str(), "hole");
        assert!(slope.excess_degrees > Rational::zero());
        assert!(slope.excess_degrees < slope.asked_degrees.mul_pow2(-53));
    }
}
