//! Parts where a section curve runs over crossings that no piece ends at, and
//! where two crossings lie a hair apart in a flat face both parts share. The
//! expected volumes come from plane geometry.
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

fn volume(name: &str, steps: Vec<Value>, result: &str) -> f64 {
    let recipe = json!({"format":"catallax-recipe/6","name":name,"steps":steps,"result":result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let (volume, _) = with_operation_budget(200_000_000, || {
        let dec = &mut Decider::default();
        let built = catallax_features::evaluate(&recipe, dec)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let faults = catallax_boolean::check_body(&built.model, built.result, dec).unwrap();
        assert!(faults.is_empty(), "{name}");
        assert_eq!(built.model.counts(built.result).lumps, 1, "{name}");
        catallax_measure::volume(&built.model, built.result, &Default::default(), dec)
            .unwrap_or_else(|error| panic!("{name}: {error}"))
            .value
    });
    let (lo, hi) = (volume.lo.to_f64_nearest(), volume.hi.to_f64_nearest());
    assert!(hi - lo < 1e-6, "{name}");
    (lo + hi) / 2.0
}

fn at(value: f64) -> String {
    let text = format!("{value:.4}");
    text.trim_end_matches('0').trim_end_matches('.').to_owned()
}
fn line(id: &str, x: f64, y: f64) -> Value {
    json!({"kind":"line","id":id,"to":[at(x), at(y)]})
}
fn arc(id: &str, centre: [f64; 2], to: [f64; 2], turn: &str) -> Value {
    json!({"kind":"arc","id":id,"centre":centre.map(at),"to":to.map(at),"turn":turn})
}
fn sketch(id: &str, rotation: [&str; 4], origin: [f64; 3], outline: Value) -> Value {
    json!({"id":id,"op":"sketch","loops":[outline],
        "plane":{"rotation":rotation,"translation":origin.map(at)}})
}
fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id":id,"op":"boolean","kind":kind,"target":target,"tool":tool})
}
const FLAT: [&str; 4] = ["1", "0", "0", "0"];

/// A thin slice of a bent flange, taken out of a sheet with a block on it. The
/// block reaches from 1 to 7 along the bend, and a curve of the bend runs
/// through it unseen. Its middle is where some of the slices end.
#[test]
fn slices_of_a_flange_end_anywhere_along_it() {
    // The bend's outside from the sheet's underside to its top, and the corner
    // inside the bend up to the block's side.
    let sheet = 4.0 * PI - 12.0_f64.sqrt() - 4.0 * PI / 3.0;
    let section = sheet + 4.0 - PI;
    for (from, width) in [
        (4.99, 0.01),
        (5.0, 0.01),
        (4.9, 0.1),
        (4.0, 1.0),
        (5.0, 1.0),
        (3.5, 1.5),
        (3.0, 0.5),
        (5.4, 1.5),
    ] {
        let steps = vec![
            sketch(
                "plate_s",
                FLAT,
                [0.0; 3],
                json!([
                    line("s", 80.0, 0.0),
                    line("e", 80.0, 55.0),
                    arc("ne", [75.0, 55.0], [75.0, 60.0], "ccw"),
                    line("n", 5.0, 60.0),
                    arc("nw", [5.0, 55.0], [0.0, 55.0], "ccw"),
                    line("w", 0.0, 0.0)
                ]),
            ),
            json!({"id":"plate","op":"extrude","profile":"plate_s","distance":"2"}),
            json!({"id":"block","op":"block","size":["6","6","20"],
                "pose":{"rotation":FLAT,"translation":["1","52","2"]}}),
            boolean("body", "union", "plate", "block"),
            sketch(
                "slice_s",
                ["1", "1", "1", "1"],
                [from, 56.0, 2.0],
                json!([
                    arc("outer", [0.0, 2.0], [4.0, 2.0], "ccw"),
                    line("out", 4.0, 18.0),
                    line("top", 2.0, 18.0),
                    line("in", 2.0, 2.0),
                    arc("inner", [0.0, 2.0], [0.0, 0.0], "cw"),
                    line("root", 0.0, -2.0)
                ]),
            ),
            json!({"id":"slice","op":"extrude","profile":"slice_s","distance":at(width)}),
            boolean("both", "intersect", "body", "slice"),
        ];
        let name = format!("slice at {from}, {width} wide");
        let (found, expected) = (volume(&name, steps, "both"), section * width);
        assert!(
            (found - expected).abs() < 1e-6,
            "{name}: {found}, {expected}"
        );
    }
}

fn rounded(a: f64, b: f64, r: f64) -> Value {
    let (p, q) = (a - r, b - r);
    json!([
        line("s", p, -b),
        arc("se", [p, -q], [a, -q], "ccw"),
        line("e", a, q),
        arc("ne", [p, q], [p, b], "ccw"),
        line("n", -p, b),
        arc("nw", [-p, q], [-a, q], "ccw"),
        line("w", -a, -q),
        arc("sw", [-p, -q], [-p, -b], "ccw")
    ])
}

/// A 1.2 wide groove along a rounded outline and round a hole of radius `hole`
/// in its way. Every wall leans in by 1 degree. All tools start in the block's
/// top face, where the groove's outer corner and the lines of its inner one
/// cross at two points 0.08 apart.
fn groove(centre: [f64; 2], hole: f64) -> f64 {
    let ring = |r: f64| json!([{"kind":"circle","id":"c","centre":centre.map(at),"radius":at(r)}]);
    let mut steps = vec![json!({"id":"block","op":"block","size":["120","70","4"],
        "pose":{"rotation":FLAT,"translation":["-60","-35","-4"]}})];
    for (id, outline, angle) in [
        ("outer", rounded(48.0, 28.0, 4.0), "1"),
        ("clear", ring(hole + 2.0), "-1"),
        ("inner", rounded(46.8, 26.8, 2.8), "-1"),
        ("round", ring(hole + 3.2), "1"),
    ] {
        let profile = format!("{id}_s");
        steps.push(sketch(&profile, FLAT, [0.0; 3], outline));
        steps.push(json!({"id":id,"op":"extrude_tapered","profile":profile,
            "distance":"-1.6","angle":angle}));
    }
    steps.push(boolean("wide", "subtract", "outer", "clear"));
    steps.push(boolean("core", "subtract", "inner", "round"));
    steps.push(boolean("tool", "subtract", "wide", "core"));
    steps.push(boolean("cut", "subtract", "block", "tool"));
    120.0 * 70.0 * 4.0 - volume(&format!("groove round {centre:?}"), steps, "cut")
}

/// The same volume, by adding up strips of the groove's plan at two depths.
fn groove_by_strips([cx, cy]: [f64; 2], hole: f64) -> f64 {
    let plan = |depth: f64| {
        let lean = depth * 1.0_f64.to_radians().tan();
        let outline = |a: f64, b: f64, r: f64, x: f64| {
            let into = (x.abs() - (a - r)).max(0.0);
            (x.abs() < a).then(|| {
                let h = b - r + (r * r - into * into).max(0.0).sqrt();
                [-h, h]
            })
        };
        let disc = |r: f64, x: f64| {
            let h = r * r - (x - cx).powi(2);
            (h > 0.0).then(|| [cy - h.sqrt(), cy + h.sqrt()])
        };
        let (wide, core) = (48.0 - lean, 46.8 + lean);
        let (clear, round) = (hole + 2.0 + lean, hole + 3.2 - lean);
        let mut breaks = vec![-wide, wide, -core, core, -44.0, 44.0];
        breaks.extend([cx - clear, cx + clear, cx - round, cx + round]);
        breaks.retain(|x| x.abs() <= wide);
        breaks.sort_by(f64::total_cmp);
        let mut area = 0.0;
        for span in breaks.windows(2) {
            let (middle, half) = ((span[0] + span[1]) / 2.0, (span[1] - span[0]) / 2.0);
            // Strips that narrow towards the ends, where a round side is steep.
            for i in 0..2000 {
                let turn = PI * (f64::from(i) + 0.5) / 2000.0;
                let x = middle - half * turn.cos();
                let strips = [
                    outline(wide, 28.0 - lean, 4.0 - lean, x),
                    disc(clear, x),
                    outline(core, 26.8 + lean, 2.8 + lean, x),
                    disc(round, x),
                ];
                let mut ends: Vec<f64> = strips.iter().flatten().flatten().copied().collect();
                ends.sort_by(f64::total_cmp);
                for pair in ends.windows(2) {
                    let y = (pair[0] + pair[1]) / 2.0;
                    let [outer, clear, inner, round] =
                        strips.map(|strip| strip.is_some_and(|[lo, hi]| lo < y && y < hi));
                    if outer && !clear && (!inner || round) {
                        area += (pair[1] - pair[0]) * half * turn.sin() * PI / 2000.0;
                    }
                }
            }
        }
        area
    };
    let off = 0.8 / 3.0_f64.sqrt();
    0.8 * (plan(0.8 - off) + plan(0.8 + off))
}

fn groove_goes_round(centre: [f64; 2], hole: f64) {
    let (found, expected) = (groove(centre, hole), groove_by_strips(centre, hole));
    assert!(
        (found - expected).abs() < 1e-3,
        "{centre:?}: {found}, {expected}"
    );
}

#[test]
fn a_groove_goes_round_a_hole_at_its_long_side() {
    groove_goes_round([7.3, 25.0], 2.0);
}

#[test]
fn a_groove_goes_round_a_hole_at_its_short_side() {
    groove_goes_round([45.0, 0.0], 3.0);
}
