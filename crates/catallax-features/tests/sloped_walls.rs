//! Sloped walls at any angle: a moulded housing with rounded corners, bosses,
//! holes and a rib, and other shapes, joined, cut, measured and exported
//! (docs/evidence/p8-sloped-walls.md). Expected volumes are closed forms of
//! the true angle.
use catallax_features::{AnglePlan, BuildError, evaluate};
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
    // Two solids a hair apart have the same volume as one.
    assert_eq!(built.model.counts(built.result).lumps, 1, "{name}");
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

/// A 10 x 10 x 8 block tapered by `wall` degrees and a wedge that starts upright
/// on the foot of its wall and turns by `turn` degrees to lie flush with it.
/// The wedge fills the space between the wall and the upright, or cuts it where
/// the wall leans out. `copy` turns the wedge once more as a pattern's second
/// copy, so that only the sum of the two angles is the wall's.
fn flush(wall: &str, turn: &str, copy: Option<&str>, cut: bool) -> Recipe {
    let axis = json!({"point":["10","0","0"],
        "direction":["0", if cut { "1" } else { "-1" },"0"]});
    let mut steps = vec![
        json!({"id":"as","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
            "loops":[[line("s","10","-5"),line("e","10","5"),line("n","0","5"),line("w","0","-5")]]}),
        json!({"id":"a","op":"extrude_tapered","profile":"as","distance":"8",
            "angle": if cut { format!("-{wall}") } else { wall.to_owned() }}),
        json!({"id":"ws","op":"sketch","plane":{"rotation":["1","1","1","1"],"translation":["10","0","0"]},
            "loops":[[line("s","2","0"),line("e","2","6"),line("n","-2","6"),line("w","-2","0")]]}),
        json!({"id":"w","op":"revolve","profile":"ws","axis":axis,"angle":turn}),
    ];
    let mut tool = "w";
    if let Some(copy) = copy {
        steps.push(json!({"id":"p","op":"pattern","body":"w",
            "layout":{"circular":{"axis":axis,"count":2,"angle":copy}}}));
        tool = "p";
    }
    steps.push(
        json!({"id":"u","op":"boolean","kind": if cut { "subtract" } else { "union" },
        "target":"a","tool":tool}),
    );
    let value = json!({"format":"catallax-recipe/6","name":"flush","steps":steps,"result":"u"});
    Recipe::parse(&value.to_string()).unwrap()
}

/// One solid, checked and measured. The wedge has radius 6 and width 4.
fn flush_is_one_solid(wall: &str, turn: &str, copy: Option<&str>, cut: bool) {
    let recipe = flush(wall, turn, copy, cut);
    let t = tangent(wall);
    let lean = if cut { -t } else { t };
    // A block whose walls would meet below the top ends in a ridge or a point.
    let height = if lean > 0.0 {
        8.0_f64.min(5.0 / lean)
    } else {
        8.0
    };
    let block = integral(|z| (10.0 - 2.0 * lean * z).powi(2), height);
    let wedge = 4.0 * 18.0 * Rational::parse(wall).unwrap().to_f64_nearest().to_radians();
    prove(
        &format!("flush {wall} {turn} {copy:?} {cut}"),
        &recipe,
        if cut { block - wedge } else { block + wedge },
    );
}

#[test]
fn a_wedge_turned_flush_to_a_wall_joins_and_cuts_it() {
    for angle in ["1", "3", "18", "20", "36"] {
        for cut in [false, true] {
            flush_is_one_solid(angle, angle, None, cut);
        }
    }
}

#[test]
fn angles_that_match_only_as_a_sum_meet_flush() {
    for (wall, turn, copy) in [("20", "13", "7"), ("3", "2", "1"), ("18", "11", "7")] {
        for cut in [false, true] {
            flush_is_one_solid(wall, turn, Some(copy), cut);
        }
    }
}

/// Bosses with 3 degree walls standing on a ring round an axis.
///
/// Twenty bosses with corners, sloped or straight, still spend the whole
/// allowance on the join: at 18 degrees each corner point costs too much to
/// prove equal. So the ring of twenty that joins here is of round bosses.
#[test]
fn rings_of_sloped_bosses_join_their_disc() {
    let slope = tangent("3");
    let round = integral(|z| PI * (2.0 - slope * z).powi(2), 5.0);
    for (count, angle, outline, each) in [
        (
            3,
            "120",
            rounded(3, 2, 1),
            rounded_volume(3.0, 2.0, 1.0, 5.0, slope),
        ),
        (
            10,
            "36",
            rounded(3, 2, 1),
            rounded_volume(3.0, 2.0, 1.0, 5.0, slope),
        ),
        (20, "18", circle("2"), round),
    ] {
        let value = json!({"format":"catallax-recipe/6","name":"ring","result":"u","steps":[
            {"id":"ds","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[circle("30")]},
            {"id":"d","op":"extrude","profile":"ds","distance":"4"},
            {"id":"bs","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["22","0","4"]},
             "loops":[outline]},
            {"id":"b","op":"extrude_tapered","profile":"bs","distance":"5","angle":"3"},
            {"id":"p","op":"pattern","body":"b","layout":{"circular":{
                "axis":{"point":["0","0","0"],"direction":["0","0","1"]},"count":count,"angle":angle}}},
            {"id":"u","op":"boolean","kind":"union","target":"d","tool":"p"}]});
        let recipe = Recipe::parse(&value.to_string()).unwrap();
        prove(
            &format!("ring {count}"),
            &recipe,
            PI * 900.0 * 4.0 + f64::from(count) * each,
        );
    }
}

/// Whatever leaves two faces a hair apart, the answer is one solid or a
/// refusal by name, never two solids without a word.
#[test]
fn faces_a_hair_apart_never_leave_two_solids() {
    // A second block whose side is tilted by a sketch point off by `hair`.
    let blocks = |hair: &str, kind: &str| {
        let sketch = |id: &str, loop_: Value| {
            json!({"id":id,"op":"sketch","loops":[loop_],
                "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}})
        };
        let far = format!("{}", 10.0);
        let value = json!({"format":"catallax-recipe/6","name":"hair","result":"u","steps":[
            sketch("as", json!([line("s", "10", "0"), line("e", "10", "10"),
                line("n", "0", "10"), line("w", "0", "0")])),
            {"id":"a","op":"extrude","profile":"as","distance":"5"},
            sketch("bs", json!([line("s", "20", "0"), line("e", "20", "10"),
                line("n", hair, "10"), line("w", &far, "0")])),
            {"id":"b","op":"extrude","profile":"bs","distance":"5"},
            {"id":"u","op":"boolean","kind":kind,"target":"a","tool":"b"}]});
        Recipe::parse(&value.to_string()).unwrap()
    };
    for hair in ["10.0000000001", "10.0000000000000000001"] {
        match evaluate(&blocks(hair, "union"), &mut Decider::default()) {
            Ok(built) => assert_eq!(built.model.counts(built.result).lumps, 1, "{hair}"),
            Err(BuildError::Geometry { refusal, .. }) => {
                assert_eq!(refusal.code, catallax_boolean::NEAR_MISS, "{refusal}");
            }
            Err(error) => panic!("{error}"),
        }
    }
    // A gap somebody can mean stays a gap.
    let built = evaluate(&blocks("10.001", "union"), &mut Decider::default()).unwrap();
    let lumps = built.model.counts(built.result).lumps;
    assert_eq!(lumps, 2, "two blocks that share only an edge line");
    // A pin a hair smaller than the ring it stands in.
    let pin = |radius: &str| {
        let value = json!({"format":"catallax-recipe/6","name":"pin","result":"u","steps":[
            {"id":"rs","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[circle("9"), [{"kind":"circle","id":"bore","centre":["0","0"],"radius":"4"}]]},
            {"id":"r","op":"extrude","profile":"rs","distance":"5"},
            {"id":"ps","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[circle(radius)]},
            {"id":"p","op":"extrude","profile":"ps","distance":"5"},
            {"id":"u","op":"boolean","kind":"union","target":"r","tool":"p"}]});
        evaluate(
            &Recipe::parse(&value.to_string()).unwrap(),
            &mut Decider::default(),
        )
    };
    match pin("3.9999999999999999") {
        Err(BuildError::Geometry { refusal, .. }) => {
            assert_eq!(refusal.code, catallax_boolean::NEAR_MISS, "{refusal}");
        }
        other => panic!(
            "{:?}",
            other.map(|built| built.model.counts(built.result).lumps)
        ),
    }
    let clear = pin("3.99").unwrap();
    assert_eq!(clear.model.counts(clear.result).lumps, 2);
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
    let mut built = |recipe: &Recipe| {
        AnglePlan::of(recipe, dec)
            .unwrap()
            .built(recipe, dec)
            .unwrap()
    };
    assert!(built(&hole("120", "90")).is_empty());
    let angles = built(&hole("118", "82"));
    let asked: Vec<_> = angles.iter().map(|s| s.asked_degrees.to_string()).collect();
    assert_eq!(asked, ["82", "118"]);
    for angle in angles {
        assert_eq!(angle.step.as_str(), "hole");
        let [low, high] = angle.difference_degrees;
        assert!(low.is_zero() && high > low && high < angle.asked_degrees.mul_pow2(-53));
    }
}

/// A taper just short of 90 degrees is not built as a flat face.
#[test]
fn a_taper_short_of_a_quarter_turn_is_never_a_quarter_turn() {
    let mut part = Part::new("89.99999999999999");
    part.tool(
        "",
        ["0", "0", "0"],
        circle("15"),
        "0.00000000000000000000000000001",
    );
    match evaluate(&part.recipe(), &mut Decider::default()) {
        Ok(_) => {}
        Err(BuildError::Geometry { refusal, .. }) => {
            assert_ne!(refusal.code, "numbers.division-by-zero");
            assert_ne!(refusal.code, "draft.unsupported-neutral-orientation");
        }
        Err(error) => panic!("{error}"),
    }
}
