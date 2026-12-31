//! Rounds and bevels on a body with fitted rounds, through the build the application calls.
//!
//! The part is the owner's pocket in a rounded profile, with the six edges of the pocket's
//! rim rounded at 1 mm by the rolling ball (`edits/mod.rs`). Each edit rounds or bevels
//! further edges of that body. What it adds or takes away is known: along a straight edge
//! it is the strip's section by its length.
//!
//! `tools/step-regressions/test_tolerant_edge_edits.py` runs this test with an export
//! directory and reads each file with OpenCASCADE.
use catallax_features::BuildError;
use catallax_import::tolerant::edit::BooleanKind::{Subtract, Unite};
use catallax_numbers::Decider;
use edits::{
    Part, Random, alone, between, block, boolean, build, end, part, round, rounded_pocket,
};
use edits::{side, wrong_line};
use serde_json::{Value, json};
use std::f64::consts::{FRAC_PI_4, TAU};
use std::sync::OnceLock;

mod edits;

/// What a round of 1 mm at a square edge leaves out, for 1 mm of the edge.
const ROUND: f64 = 1.0 - FRAC_PI_4;
const FLOOR_EDGE: f64 = 34.0;
const OUTER_EDGE: f64 = 76.0;

fn volume(part: &Part) -> f64 {
    let weight = part.solid.weigh(1e-9, &mut Decider::default()).unwrap();
    weight.volume.value
}

/// Builds `steps` on the rounded pocket, and writes the file where the regression asks.
fn made(name: &str, steps: Vec<Value>) -> Part {
    let part = part(name, &rounded_pocket(steps));
    if let Some(directory) = std::env::var_os("CATALLAX_TOLERANT_EDGE_STEP_DIR") {
        let file = std::path::PathBuf::from(directory).join(format!("{name}.step"));
        std::fs::write(file, &part.step).unwrap();
    }
    part
}

fn rounded() -> &'static (Part, f64) {
    static ROUNDED: OnceLock<(Part, f64)> = OnceLock::new();
    ROUNDED.get_or_init(|| {
        let part = made("rounded", Vec::new());
        let volume = volume(&part);
        (part, volume)
    })
}

/// An edit that adds `more` mm³ to the rounded pocket and `faces` faces, all named by the
/// last step. Every name that the pocket had is still there.
fn edited(name: &str, steps: Vec<Value>, faces: usize, more: f64) -> Part {
    let last = steps.last().unwrap()["id"].as_str().unwrap().to_owned();
    let (before, volume_before) = rounded();
    let result = made(name, steps);
    assert_eq!(result.made_by(&last), faces, "{name}: faces of {last}");
    for origins in &before.origins {
        assert!(result.origins.contains(origins), "{name}: lost {origins:?}");
    }
    let found = volume(&result) - volume_before;
    assert!(
        (found - more).abs() < 1e-3,
        "{name}: {found} mm³ for {more}"
    );
    result
}

/// The pocket's floor edge under its near wall: concave, 34 mm long, and both of its faces
/// share an edge with the rim's round or run up to it.
fn floor_edge() -> Value {
    between(end("pocket-tool"), side("pocket-tool", "near"))
}

/// The blank's long edge between its bottom and its right side: convex, 76 mm long, ending
/// on the two caps.
fn outer_edge() -> Value {
    between(side("blank", "bottom"), side("blank", "right"))
}

fn fillet(id: &str, body: &str, radius: &str, edges: Vec<Value>) -> Value {
    json!({"id": id, "op": "fillet", "body": body, "radius": radius, "edges": edges})
}

fn chamfer(id: &str, body: &str, distances: &[&str], edges: Vec<Value>) -> Value {
    let mut step = json!({"id": id, "op": "chamfer", "body": body, "distance": distances[0],
        "edges": edges});
    if let Some(other) = distances.get(1) {
        step["other_distance"] = json!(other);
    }
    step
}

/// Where a line enters or leaves the part, as distances along it.
fn ends(part: &Part, line: [[f64; 3]; 2]) -> Vec<f64> {
    let spans = part.solid.spans_inside(&[line], &mut Decider::default());
    let spans = spans.unwrap().remove(0).expect("the line meets no edge");
    spans.into_iter().flatten().collect()
}

fn assert_end(part: &Part, line: [[f64; 3]; 2], at: f64) {
    let ends = ends(part, line);
    assert!(ends.iter().any(|e| (e - at).abs() < 1e-5), "{at}: {ends:?}");
}

#[test]
fn a_second_round_builds() {
    let floor = 4.0 * ROUND * FLOOR_EDGE;
    let second = edited(
        "second-fillet",
        vec![fillet("second", "round", "2", vec![floor_edge()])],
        1,
        floor,
    );
    // The ball's middle runs 2 mm over the floor and 2 mm from the wall.
    let middle = [10.0, -47.335, 27.0];
    let slope = 0.5f64.sqrt();
    assert_end(&second, [middle, [0.0, -slope, -slope]], 2.0);
    // A curvature corner closes three edges that end at one vertex. On one edge the option
    // changes nothing: the same round.
    let mut asked = fillet("second", "round", "2", vec![floor_edge()]);
    asked["corner"] = json!("curvature");
    let curved = edited("second-fillet-curvature-corner", vec![asked], 1, floor);
    assert_end(&curved, [middle, [0.0, -slope, -slope]], 2.0);
    // A convex edge far from the round, and both edges in one step.
    edited(
        "outer-fillet",
        vec![fillet("second", "round", "3", vec![outer_edge()])],
        1,
        -9.0 * ROUND * OUTER_EDGE,
    );
    edited(
        "two-fillets",
        vec![fillet(
            "second",
            "round",
            "2",
            vec![floor_edge(), outer_edge()],
        )],
        2,
        floor - 4.0 * ROUND * OUTER_EDGE,
    );
}

#[test]
fn a_bevel_builds() {
    let mut reversed = outer_edge();
    reversed["between"].as_array_mut().unwrap().reverse();
    edited(
        "chamfer",
        vec![chamfer(
            "bevel",
            "round",
            &["2", "2"],
            vec![outer_edge(), reversed],
        )],
        1,
        -2.0 * OUTER_EDGE,
    );
    // Two setbacks: the first is on the face the reference names first, the floor, and the
    // second up the wall.
    let uneven = edited(
        "uneven-chamfer",
        vec![chamfer(
            "bevel",
            "round",
            &["1.5", "2.5"],
            vec![floor_edge()],
        )],
        1,
        0.5 * 1.5 * 2.5 * FLOOR_EDGE,
    );
    // Down on the bevel 0.3 mm from the wall: a fifth of the way along the floor.
    assert_end(&uneven, [[10.0, -49.035, 40.0], [0.0, 0.0, -1.0]], 13.0);
}

/// The end cap cut to the plane y = -45 - 8 z over the outer edge, so that the edge
/// and its strip end on a plane far from square.
fn oblique_end(edit: Value) -> Vec<Value> {
    vec![
        json!({"id": "clip-profile", "op": "sketch",
        "plane": {"rotation": ["1", "1", "1", "1"], "translation": ["-50", "0", "0"]},
        "loops": [[
            {"kind": "line", "id": "lower", "to": ["-120", "-5"]},
            {"kind": "line", "id": "base", "to": ["-5", "-5"]},
            {"kind": "line", "id": "wall", "to": ["-85", "5"]},
            {"kind": "line", "id": "upper", "to": ["-120", "5"]}
        ]]}),
        json!({"id": "clip-tool", "op": "extrude", "profile": "clip-profile",
            "distance": "100"}),
        boolean("clip", Subtract, "round", "clip-tool"),
        edit,
    ]
}

/// The strip is as long on the bottom as the edge, and shorter up the side, where the cut
/// goes further in. `section` is the area that the strip takes at each height.
#[test]
fn a_round_and_a_bevel_reach_an_oblique_end() {
    let clipped = made("oblique-end", {
        let mut steps = oblique_end(Value::Null);
        steps.pop();
        steps
    });
    let before = volume(&clipped);
    // The length of the part at height z is 45 + 8 z up to the far cap at 76 mm.
    let taken = |width: &dyn Fn(f64) -> f64| {
        let n = 200_000;
        let dz = 2.0 / f64::from(n);
        (0..n)
            .map(|i| (f64::from(i) + 0.5) * dz)
            .map(|z| width(z) * (45.0 + 8.0 * z).min(76.0) * dz)
            .sum::<f64>()
    };
    let bevel = made(
        "oblique-bevel-end",
        oblique_end(chamfer("bevel", "clip", &["2"], vec![outer_edge()])),
    );
    assert_eq!(bevel.made_by("bevel"), 1);
    let (gone, expected) = (before - volume(&bevel), taken(&|z| 2.0 - z));
    assert!((gone - expected).abs() < 1e-3, "{gone} for {expected}");
    let round = made(
        "oblique-round-end",
        oblique_end(fillet("second", "clip", "2", vec![outer_edge()])),
    );
    assert_eq!(round.made_by("second"), 1);
    let width = |z: f64| 2.0 - (4.0 - (2.0 - z) * (2.0 - z)).sqrt();
    let (gone, expected) = (before - volume(&round), taken(&width));
    assert!((gone - expected).abs() < 1e-3, "{gone} for {expected}");
}

#[test]
fn a_round_takes_the_end_of_a_bevel() {
    let bevel = chamfer("bevel", "round", &["2"], vec![outer_edge()]);
    let end = fillet(
        "round-end",
        "bevel",
        "0.25",
        vec![between(json!({"step": "bevel"}), end("blank"))],
    );
    let result = made("rounded-bevel-end", vec![bevel, end]);
    assert_eq!(result.made_by("bevel"), 1);
    assert_eq!(result.made_by("round-end"), 1);
    // Square to the bevel, half way along its end, 0.25 mm in from both.
    let slope = 0.5f64.sqrt();
    let middle = [39.0 - 0.25 * slope, -75.75, 1.0 + 0.25 * slope];
    assert_end(&result, [middle, [0.5, -slope, -0.5]], 0.25);
}

/// A round boss 3 mm in radius and 5 mm high, standing on the flat top.
fn boss_steps() -> Vec<Value> {
    vec![
        round("boss-tool", ["3", "5"], ["-9", "-65", "60"]),
        boolean("boss", Unite, "round", "boss-tool"),
    ]
}

/// The edit of the edge of the boss where its wall meets the top or its own end.
fn round_the_boss(radius: &str, edge: Value) -> Vec<Value> {
    [
        boss_steps(),
        vec![fillet("rim", "boss", radius, vec![edge])],
    ]
    .concat()
}

fn foot_edge() -> Value {
    between(side("blank", "top"), side("boss-tool", "wall"))
}

fn rim_edge() -> Value {
    between(end("boss-tool"), side("boss-tool", "wall"))
}

#[test]
fn edits_follow_one_another() {
    let steps = vec![
        fillet("second", "round", "2", vec![floor_edge()]),
        chamfer("bevel", "second", &["2"], vec![outer_edge()]),
    ];
    let more = 4.0 * ROUND * FLOOR_EDGE - 2.0 * OUTER_EDGE;
    let both = edited("fillet-chamfer", steps.clone(), 1, more);
    let slot = [block("slot-tool", ["20", "-53", "40"], ["6", "7", "30"])];
    let cut = boolean("slot", Subtract, "bevel", "slot-tool");
    let chain = made("fillet-chamfer-cut", [&steps[..], &slot, &[cut]].concat());
    let lines = Random(1).lines([[19.0, -54.0, 24.0], [27.0, -45.0, 64.0]], 300);
    let solids = [&both.solid, &alone(&slot), &chain.solid];
    assert_eq!(wrong_line(solids, Subtract, &lines, 2e-5), None);
    assert_eq!(chain.made_by("slot-tool"), 4);
    assert_eq!(chain.made_by("second"), 1);
    assert_eq!(chain.made_by("bevel"), 1);
}

#[test]
fn a_round_and_a_bevel_run_round_a_boss() {
    let boss = 45.0 * std::f64::consts::PI;
    // The middle of a round's section is this far from the wall, for 1 mm.
    let out = (5.0 / 6.0 - FRAC_PI_4) / ROUND;
    let ring = |r: f64| ROUND * r * r * TAU * (3.0 + out * r);
    let steps = round_the_boss("1", foot_edge());
    let foot = edited("boss-foot-fillet", steps.clone(), 1, boss + ring(1.0));
    // A ball wide enough to reach the line where the flat top runs on into the rounded
    // corner, and 1 mm past it. The top falls 0.02 mm there.
    let wide = made("boss-wide-foot-fillet", round_the_boss("4", foot_edge()));
    assert_eq!(wide.made_by("rim"), 3);
    // A little under the ring on a flat top, as the top is no higher anywhere.
    let less = boss + ring(4.0) - (volume(&wide) - rounded().1);
    assert!((0.0..0.25).contains(&less), "{less}");
    // A cut into the round, across the line where the wall's angle starts.
    let tool = [block(
        "seam-tool",
        ["-6.5", "-65.25", "60.9"],
        ["2", "0.5", "1.2"],
    )];
    let cut = boolean("seam-cut", Subtract, "rim", "seam-tool");
    let cut = made("boss-foot-cut", [&steps[..], &tool, &[cut]].concat());
    let lines = Random(1).lines([[-6.7, -65.3, 60.8], [-4.3, -64.7, 62.2]], 300);
    let solids = [&foot.solid, &alone(&tool), &cut.solid];
    assert_eq!(wrong_line(solids, Subtract, &lines, 2e-5), None);
    // A bevel at the boss's own rim is a cone.
    let steps = [
        boss_steps(),
        vec![chamfer("rim", "boss", &["0.5"], vec![rim_edge()])],
    ]
    .concat();
    let bevel = 0.125 * TAU * (3.0 - 0.5 / 3.0);
    edited("boss-rim-chamfer", steps, 1, boss - bevel);
}

#[test]
fn a_second_pocket_takes_a_bevel_round_its_rim() {
    let well = |corner| {
        let tool = block("well-tool", corner, ["20", "12", "12"]);
        vec![tool, boolean("well", Subtract, "round", "well-tool")]
    };
    let rim = |blank: &str, sides: &[&str]| -> Vec<Value> {
        let edge = |at: &&str| between(side("blank", blank), side("well-tool", at));
        sides.iter().map(edge).collect()
    };
    // In the flat top: each level of the bevel is the pocket's outline moved out.
    let whole = rim("top", &["x_min", "x_max", "y_min", "y_max"]);
    let bevel = chamfer("bevel", "well", &["0.5"], whole);
    let steps = [well(["-12", "-70", "50"]), vec![bevel]].concat();
    edited(
        "second-pocket-chamfer",
        steps,
        4,
        -(2400.0 + 8.0 + 0.5 / 3.0),
    );
    // Across the line where the flat top runs on into the rounded corner.
    let mut across = rim("top", &["x_min", "y_min", "y_max"]);
    across.extend(rim("right-round", &["x_max", "y_min", "y_max"]));
    let bevel = chamfer("bevel", "well", &["0.5"], across);
    let steps = [well(["5", "-70", "50"]), vec![bevel]].concat();
    assert_eq!(made("second-pocket-across", steps).made_by("bevel"), 6);
}

#[test]
fn an_edge_with_no_construction_refuses_by_name() {
    let refused = |steps: Vec<Value>| match build(&rounded_pocket(steps)).0 {
        Err(BuildError::Geometry { step, refusal }) => format!("{step} {}", refusal.code),
        Err(other) => format!("{other:?}"),
        Ok(_) => "built".to_owned(),
    };
    // The pocket's upright corner ends where two strips of the rim's round meet.
    let corner = || {
        vec![between(
            side("pocket-tool", "near"),
            side("pocket-tool", "left"),
        )]
    };
    let found = [
        refused(vec![fillet("second", "round", "1", corner())]),
        refused(vec![chamfer("bevel", "round", &["1"], corner())]),
        // A ball larger than the boss.
        refused(round_the_boss("100", rim_edge())),
        refused(vec![
            json!({"id": "second", "op": "fillet", "body": "round", "radius": "1",
                "edges": "all"}),
        ]),
    ];
    assert_eq!(
        found,
        [
            "second fillet.tolerant-support",
            "bevel chamfer.tolerant-support",
            "rim fillet.radius-too-large",
            "second fillet.tolerant-end"
        ]
    );
}
