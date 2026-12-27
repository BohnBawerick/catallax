//! Every hole a person would call one, on parts made here with known holes,
//! and none where there is only an outside round, a groove or a notch.

use catallax_app::recognition::{Recognised, recognise, recognise_numerical, recognise_tolerant};
use catallax_features::evaluate;
use catallax_import::{
    sha256_hex,
    tolerant::opened::{BodyView, open_step},
};
use catallax_numbers::{Decider, Refusal, with_operation_budget};
use catallax_recipe::{Recipe, StepId};

/// Along z, and turned so that z runs along x.
const UP: [&str; 4] = ["1", "0", "0", "0"];
const ALONG_X: [&str; 4] = ["1", "0", "1", "0"];
/// Turned from z towards x by the angle whose tangent is 3/4.
const TILTED: [&str; 4] = ["3", "0", "1", "0"];

fn placed(shape: &str, at: [&str; 3], turn: [&str; 4]) -> String {
    format!(
        r#"{shape},"pose":{{"rotation":["{}"],"translation":["{}"]}}"#,
        turn.join("\",\""),
        at.join("\",\"")
    )
}

fn drill(radius: &str, height: &str, at: [&str; 3], turn: [&str; 4]) -> String {
    let shape = format!(r#""op":"cylinder","radius":"{radius}","height":"{height}""#);
    placed(&shape, at, turn)
}

fn cone(radii: [&str; 2], height: &str, at: [&str; 3]) -> String {
    let shape = format!(
        r#""op":"cone","base_radius":"{}","top_radius":"{}","height":"{height}""#,
        radii[0], radii[1]
    );
    placed(&shape, at, UP)
}

fn block(size: [&str; 3], at: [&str; 3]) -> String {
    placed(
        &format!(r#""op":"block","size":["{}"]"#, size.join("\",\"")),
        at,
        UP,
    )
}

/// The features of a base with tools cut from it. A tool that starts with
/// `+` is added instead.
fn part(name: &str, base: &str, tools: &[String]) -> Recognised {
    let mut steps = vec![format!(r#"{{"id":"s0",{base}}}"#)];
    for (n, tool) in tools.iter().enumerate() {
        let (kind, tool) = match tool.strip_prefix('+') {
            Some(tool) => ("union", tool),
            None => ("subtract", tool.as_str()),
        };
        steps.push(format!(r#"{{"id":"t{n}",{tool}}}"#));
        steps.push(format!(
            r#"{{"id":"s{}","op":"boolean","kind":"{kind}","target":"s{n}","tool":"t{n}"}}"#,
            n + 1
        ));
    }
    let text = format!(
        r#"{{"format":"catallax-recipe/3","name":"part","steps":[{}],"result":"s{}"}}"#,
        steps.join(","),
        tools.len()
    );
    let recipe = Recipe::parse(&text).unwrap();
    let built = evaluate(&recipe, &mut Decider::default())
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    recognise(&built.model, built.result, &Decider::default()).unwrap()
}

/// A hole's diameter, whether it goes through, and its depth.
type Size = (f64, bool, Option<f64>);

/// The holes, smallest first.
fn holes<F>(found: &Recognised<F>) -> Vec<Size> {
    let round = |x: f64| (x * 1e6).round() / 1e6;
    let mut holes: Vec<Size> = found
        .holes
        .iter()
        .map(|hole| {
            let through = hole.through.expect("every face was read");
            (round(hole.diameter), through, hole.depth.map(round))
        })
        .collect();
    holes.sort_by(|a, b| a.partial_cmp(b).unwrap());
    holes
}

#[test]
fn the_holes_of_a_round_flange_are_found_as_those_of_a_plate_are() {
    let at = |x, y| drill("9/2", "12", [x, y, "-1"], UP);
    let rim = drill("45", "10", ["0", "0", "0"], UP);
    let found = part("one hole", &rim, &[at("32", "0")]);
    assert_eq!(holes(&found), [(9.0, true, Some(10.0))]);

    let found = part(
        "flange",
        &rim,
        &[
            drill("15", "12", ["0", "0", "-1"], UP),
            at("32", "0"),
            at("-32", "0"),
            at("0", "32"),
            drill("9/2", "6", ["0", "-32", "5"], UP),
        ],
    );
    assert_eq!(
        holes(&found),
        [
            (9.0, false, Some(5.0)),
            (9.0, true, Some(10.0)),
            (9.0, true, Some(10.0)),
            (9.0, true, Some(10.0)),
            (30.0, true, Some(10.0))
        ]
    );
    assert_eq!(found.hole_patterns.len(), 1, "{found:?}");
    assert_eq!(found.hole_patterns[0].len(), 3);
    assert!(found.bosses.is_empty() && found.slots.is_empty());
    let blind = found.holes.iter().find(|hole| hole.through == Some(false));
    let blind = blind.unwrap();
    assert_eq!((blind.opens_onto.len(), blind.bottoms.len()), (1, 1));
    // From the mouth on the top face, down.
    let near = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9);
    assert!(near(blind.origin, [0.0, -32.0, 10.0]), "{blind:?}");
    assert!(near(blind.direction, [0.0, 0.0, -1.0]), "{blind:?}");
}

/// What it is, the base, the tools, and the holes.
type Case<'a> = (&'a str, String, Vec<String>, Vec<Size>);

#[test]
fn holes_are_found_wherever_they_start_and_end() {
    let plate = block(["40", "20", "10"], ["0", "0", "0"]);
    let small = block(["20", "10", "6"], ["0", "0", "0"]);
    let cases: Vec<Case> = vec![
        (
            "through and into the side of a rod",
            drill("20", "40", ["0", "0", "0"], UP),
            vec![
                drill("4", "50", ["-25", "0", "26"], ALONG_X),
                drill("3", "20", ["5", "0", "8"], ALONG_X),
            ],
            vec![(6.0, false, None), (8.0, true, None)],
        ),
        (
            "down through the flank of a cone",
            cone(["20", "5"], "15", ["0", "0", "0"]),
            vec![drill("2", "20", ["12", "0", "-1"], UP)],
            vec![(4.0, true, None)],
        ),
        (
            "through a ball beside its middle",
            placed(r#""op":"sphere","radius":"10""#, ["0", "0", "0"], UP),
            vec![
                drill("2", "30", ["3", "0", "-15"], UP),
                drill("3", "15", ["3", "0", "5"], UP),
            ],
            vec![(4.0, true, None), (6.0, false, None)],
        ),
        (
            "at a slant through a plate",
            small.clone(),
            vec![drill("1", "20", ["5", "5", "-5"], TILTED)],
            vec![(2.0, true, None)],
        ),
        (
            "one hole through the side of a wider one",
            small.clone(),
            vec![
                drill("2", "8", ["10", "5", "-1"], UP),
                drill("1", "22", ["-1", "5", "3"], ALONG_X),
            ],
            vec![(2.0, true, Some(20.0)), (4.0, true, Some(6.0))],
        ),
        (
            "two of one size that cross",
            small.clone(),
            vec![
                drill("1", "8", ["10", "5", "-1"], UP),
                drill("1", "22", ["-1", "5", "3"], ALONG_X),
            ],
            vec![(2.0, true, Some(6.0)), (2.0, true, Some(20.0))],
        ),
        (
            "through both walls of a tube, as wide as its bore",
            drill("10", "40", ["0", "0", "0"], UP),
            vec![
                drill("5", "42", ["0", "0", "-1"], UP),
                drill("5", "30", ["-15", "0", "20"], ALONG_X),
            ],
            vec![
                (10.0, true, None),
                (10.0, true, None),
                (10.0, true, Some(40.0)),
            ],
        ),
        (
            "through both walls of a tube, narrower than its bore",
            drill("10", "40", ["0", "0", "0"], UP),
            vec![
                drill("5", "42", ["0", "0", "-1"], UP),
                drill("2", "30", ["-15", "0", "20"], ALONG_X),
            ],
            vec![
                (4.0, true, None),
                (4.0, true, None),
                (10.0, true, Some(40.0)),
            ],
        ),
        (
            "blind, with a groove for a ring",
            block(["20", "20", "20"], ["0", "0", "0"]),
            vec![
                drill("5", "16", ["10", "10", "5"], UP),
                drill("6", "2", ["10", "10", "10"], UP),
            ],
            vec![(10.0, false, Some(15.0))],
        ),
        (
            "through, with two grooves",
            block(["20", "20", "20"], ["0", "0", "0"]),
            vec![
                drill("5", "22", ["10", "10", "-1"], UP),
                drill("6", "1", ["10", "10", "4"], UP),
                drill("6", "1", ["10", "10", "14"], UP),
            ],
            vec![(10.0, true, Some(20.0))],
        ),
        (
            "across a saw cut",
            block(["30", "10", "10"], ["0", "0", "0"]),
            vec![
                drill("2", "32", ["-1", "5", "6"], ALONG_X),
                block(["1", "12", "9"], ["15", "-1", "2"]),
            ],
            vec![(4.0, true, Some(30.0))],
        ),
        (
            "across the slit of a clamp, which opens into its bore",
            block(["30", "10", "30"], ["0", "0", "0"]),
            vec![
                placed(
                    r#""op":"cylinder","radius":"6","height":"12""#,
                    ["15", "11", "12"],
                    ["1", "1", "0", "0"],
                ),
                block(["2", "12", "20"], ["14", "-1", "12"]),
                drill("2", "32", ["-1", "5", "25"], ALONG_X),
            ],
            vec![(4.0, true, Some(30.0)), (12.0, true, Some(10.0))],
        ),
        (
            "through the two ears of a fork",
            block(["30", "10", "10"], ["0", "0", "0"]),
            vec![
                drill("2", "32", ["-1", "5", "6"], ALONG_X),
                block(["20", "12", "9"], ["5", "-1", "2"]),
            ],
            vec![(4.0, true, Some(5.0)), (4.0, true, Some(5.0))],
        ),
        (
            "in line on two sides of a wall between two pockets",
            block(["30", "10", "10"], ["0", "0", "0"]),
            vec![
                drill("2", "14", ["-1", "5", "6"], ALONG_X),
                drill("2", "14", ["17", "5", "6"], ALONG_X),
                block(["2", "12", "9"], ["12", "-1", "2"]),
                block(["2", "12", "9"], ["16", "-1", "2"]),
            ],
            vec![(4.0, true, Some(12.0)), (4.0, true, Some(12.0))],
        ),
        (
            "a long taper that runs on into a drilled hole",
            block(["20", "20", "35"], ["0", "0", "0"]),
            vec![
                drill("4", "7", ["10", "10", "-1"], UP),
                cone(["4", "26/5"], "36", ["10", "10", "5"]),
            ],
            vec![(8.0, true, Some(5.0)), (8.0, true, Some(30.0))],
        ),
        (
            "with a slender lead-in",
            plate.clone(),
            vec![
                drill("4", "12", ["10", "10", "-1"], UP),
                cone(["4", "5"], "4", ["10", "10", "8"]),
            ],
            vec![(8.0, true, Some(8.0))],
        ),
        (
            "between two chambers with no way in",
            block(["20", "20", "40"], ["0", "0", "0"]),
            vec![
                drill("8", "8", ["10", "10", "4"], UP),
                drill("8", "8", ["10", "10", "28"], UP),
                drill("2", "18", ["10", "10", "11"], UP),
            ],
            vec![],
        ),
        (
            "counterbored and countersunk",
            plate.clone(),
            vec![
                drill("2", "12", ["10", "10", "-1"], UP),
                drill("4", "4", ["10", "10", "7"], UP),
                drill("2", "12", ["30", "10", "-1"], UP),
                cone(["2", "5"], "3", ["30", "10", "8"]),
            ],
            vec![
                (4.0, true, Some(7.0)),
                (4.0, true, Some(8.0)),
                (8.0, false, Some(3.0)),
            ],
        ),
        (
            "open at the side by less than half",
            small.clone(),
            vec![drill("2", "8", ["5", "1", "-1"], UP)],
            vec![(4.0, true, Some(6.0))],
        ),
        (
            "with a keyway",
            plate,
            vec![
                drill("4", "12", ["10", "10", "-1"], UP),
                block(["2", "6", "12"], ["9", "10", "-1"]),
            ],
            vec![(8.0, true, Some(10.0))],
        ),
        (
            "with four wide slots that go deeper",
            block(["20", "20", "10"], ["0", "0", "0"]),
            vec![
                drill("4", "12", ["10", "10", "-1"], UP),
                block(["12", "5", "12"], ["4", "15/2", "-1"]),
                block(["5", "12", "12"], ["15/2", "4", "-1"]),
            ],
            vec![(8.0, true, Some(10.0))],
        ),
        (
            "tapered",
            small,
            vec![cone(["1", "2"], "8", ["10", "5", "-1"])],
            vec![(2.25, true, Some(6.0))],
        ),
    ];
    for (name, base, tools, expected) in cases {
        let found = part(name, &base, &tools);
        assert_eq!(holes(&found), expected, "{name}: {found:#?}");
        assert!(found.unread.is_empty(), "{name}");
    }
}

#[test]
fn a_notch_and_a_groove_round_a_boss_are_no_holes() {
    let small = block(["20", "10", "6"], ["0", "0", "0"]);
    let notch = part("notch", &small, &[drill("2", "8", ["15", "-1", "-1"], UP)]);
    assert_eq!(notch, Recognised::default());
    // Drilled on the edge of a board: a hair over half of it is left, and a
    // pin walks out.
    let edge = part("edge", &small, &[drill("2", "8", ["15", "1/50", "-1"], UP)]);
    assert!(edge.holes.is_empty(), "{edge:?}");
    let groove = part(
        "groove",
        &small,
        &[
            drill("4", "4", ["10", "5", "3"], UP),
            format!("+{}", drill("2", "6", ["10", "5", "0"], UP)),
        ],
    );
    assert!(groove.holes.is_empty(), "{groove:?}");
    assert_eq!(groove.bosses.len(), 1, "{groove:?}");
}

/// The holes of a STEP file's one body, whatever kind it opens as.
fn opened(step: &[u8]) -> (Vec<Size>, usize) {
    let mut dec = Decider::default();
    let opened = with_operation_budget(20_000_000, || {
        let id = StepId::new("part").unwrap();
        open_step(step, &sha256_hex(step), &id, Default::default(), &mut dec)
    })
    .0
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    fn read<F>(found: Result<Recognised<F>, Refusal>) -> (Vec<Size>, usize) {
        let found = found.unwrap();
        assert!(found.unread.is_empty());
        (holes(&found), found.bosses.len())
    }
    match opened.body(0).unwrap() {
        BodyView::Certified { model, body } => read(recognise(model, body, &dec)),
        BodyView::Numerical(body) => read(recognise_numerical(body, &dec)),
        BodyView::Tolerant { import, body } => read(recognise_tolerant(import, body, &mut dec)),
        BodyView::Surfaces { .. } => panic!("the part opens as a solid"),
    }
}

/// A rod with a counterbored hole in its side, slightly off square, every face
/// and edge written as a spline. Made by `tools/hole-finder/make_parts.py`.
#[test]
fn walls_written_as_splines_are_read_on_an_opened_part() {
    let (found, _) = opened(include_bytes!("fixtures/counterbored-rod-as-splines.step"));
    let sizes: Vec<_> = found
        .into_iter()
        .map(|(diameter, through, depth)| ((diameter * 100.0).round(), through, depth))
        .collect();
    assert_eq!(
        sizes,
        [(450.0, false, Some(6.963_051)), (810.0, false, None)]
    );
}

/// A pulled ball with a slender tapered hole that runs on into a drilled one,
/// written as splines. Its edges lie farther off the taper than the taper may
/// be off a cone.
#[test]
fn a_small_wall_is_read_from_its_surface_not_its_edges() {
    let (found, _) = opened(include_bytes!("fixtures/slender-taper-as-splines.step"));
    let depths: Vec<_> = found
        .iter()
        .map(|(_, through, depth)| (*through, *depth))
        .collect();
    assert_eq!(depths, [(false, Some(5.0)), (true, None)], "{found:?}");
}

/// A plate written as splines: a blind hole, a bore with a ring groove, and a
/// round groove about a square post, whose sides touch no round wall.
#[test]
fn a_post_of_splines_fills_the_groove_round_it() {
    let (found, _) = opened(include_bytes!("fixtures/post-in-a-groove-as-splines.step"));
    assert_eq!(found, [(4.0, false, Some(5.0)), (6.0, true, Some(12.0))]);
}

/// A plate with a hole and a sealed chamber, and two pins beside it that the
/// file lists as further cavities of the plate.
#[test]
fn a_pin_listed_as_a_cavity_is_no_hole() {
    let (found, _) = opened(include_bytes!("fixtures/pins-listed-as-cavities.step"));
    assert_eq!(found, [(6.0, true, Some(10.0))]);
}
