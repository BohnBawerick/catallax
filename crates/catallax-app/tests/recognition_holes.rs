//! Every hole a person would call one, on parts made here with known holes,
//! and none where there is only an outside round, a groove or a notch.

use catallax_app::recognition::{Recognised, recognise, recognise_numerical, recognise_tolerant};
use catallax_features::evaluate;
use catallax_import::{
    sha256_hex,
    tolerant::opened::{BodyView, open_step},
};
use catallax_numbers::{Decider, with_operation_budget};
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
    recognise(&built.model, built.result).unwrap()
}

/// Diameter and whether it goes through, smallest first.
fn holes(found: &Recognised) -> Vec<(f64, bool)> {
    let mut holes: Vec<_> = found
        .holes
        .iter()
        .map(|hole| ((hole.diameter * 1e6).round() / 1e6, hole.through))
        .collect();
    holes.sort_by(|a, b| a.partial_cmp(b).unwrap());
    holes
}

#[test]
fn the_holes_of_a_round_flange_are_found_as_those_of_a_plate_are() {
    let at = |x, y| drill("9/2", "12", [x, y, "-1"], UP);
    let rim = drill("45", "10", ["0", "0", "0"], UP);
    let found = part("one hole", &rim, &[at("32", "0")]);
    assert_eq!(holes(&found), [(9.0, true)]);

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
            (9.0, false),
            (9.0, true),
            (9.0, true),
            (9.0, true),
            (30.0, true)
        ]
    );
    assert_eq!(found.hole_patterns.len(), 1, "{found:?}");
    assert_eq!(found.hole_patterns[0].len(), 3);
    assert!(found.bosses.is_empty() && found.slots.is_empty());
    let blind = found.holes.iter().find(|hole| !hole.through).unwrap();
    assert_eq!(blind.depth, Some(5.0));
    assert_eq!((blind.opens_onto.len(), blind.bottoms.len()), (1, 1));
    // From the mouth on the top face, down.
    let near = |a: [f64; 3], b: [f64; 3]| a.iter().zip(b).all(|(a, b)| (a - b).abs() < 1e-9);
    assert!(near(blind.origin, [0.0, -32.0, 10.0]), "{blind:?}");
    assert!(near(blind.direction, [0.0, 0.0, -1.0]), "{blind:?}");
}

/// What it is, the base, the tools, and each hole's diameter and whether it
/// goes through.
type Case<'a> = (&'a str, String, Vec<String>, Vec<(f64, bool)>);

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
            vec![(6.0, false), (8.0, true)],
        ),
        (
            "down through the flank of a cone",
            cone(["20", "5"], "15", ["0", "0", "0"]),
            vec![drill("2", "20", ["12", "0", "-1"], UP)],
            vec![(4.0, true)],
        ),
        (
            "through a ball beside its middle",
            placed(r#""op":"sphere","radius":"10""#, ["0", "0", "0"], UP),
            vec![
                drill("2", "30", ["3", "0", "-15"], UP),
                drill("3", "15", ["3", "0", "5"], UP),
            ],
            vec![(4.0, true), (6.0, false)],
        ),
        (
            "at a slant through a plate",
            small.clone(),
            vec![drill("1", "20", ["5", "5", "-5"], TILTED)],
            vec![(2.0, true)],
        ),
        (
            "one hole through the side of another, which cuts it in two",
            small.clone(),
            vec![
                drill("2", "8", ["10", "5", "-1"], UP),
                drill("1", "22", ["-1", "5", "3"], ALONG_X),
            ],
            vec![(2.0, true), (2.0, true), (4.0, true)],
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
            vec![(4.0, true), (4.0, true), (8.0, false)],
        ),
        (
            "open at the side by less than half",
            small.clone(),
            vec![drill("2", "8", ["5", "1", "-1"], UP)],
            vec![(4.0, true)],
        ),
        (
            "with a keyway",
            plate,
            vec![
                drill("4", "12", ["10", "10", "-1"], UP),
                block(["2", "6", "12"], ["9", "10", "-1"]),
            ],
            vec![(8.0, true)],
        ),
        (
            "with four wide slots that go deeper",
            block(["20", "20", "10"], ["0", "0", "0"]),
            vec![
                drill("4", "12", ["10", "10", "-1"], UP),
                block(["12", "5", "12"], ["4", "15/2", "-1"]),
                block(["5", "12", "12"], ["15/2", "4", "-1"]),
            ],
            vec![(8.0, true)],
        ),
        (
            "tapered",
            small,
            vec![cone(["1", "2"], "8", ["10", "5", "-1"])],
            vec![(2.25, true)],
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

/// A rod with a counterbored hole in its side, slightly off square, every face
/// and edge written as a spline. Made by `tools/hole-finder/make_parts.py`.
#[test]
fn walls_written_as_splines_are_read_on_an_opened_part() {
    let step = include_bytes!("fixtures/counterbored-rod-as-splines.step");
    let mut dec = Decider::default();
    let opened = with_operation_budget(20_000_000, || {
        let id = StepId::new("part").unwrap();
        open_step(step, &sha256_hex(step), &id, Default::default(), &mut dec)
    })
    .0
    .unwrap();
    assert_eq!(opened.bodies().len(), 1);
    let sizes = |found: Vec<(f64, bool, bool)>| {
        let mut sizes: Vec<_> = found
            .into_iter()
            .map(|(diameter, through, tapered)| {
                ((diameter * 100.0).round() / 100.0, through, tapered)
            })
            .collect();
        sizes.sort_by(|a, b| a.partial_cmp(b).unwrap());
        sizes
    };
    fn read<F>(found: &Recognised<F>) -> Vec<(f64, bool, bool)> {
        let holes = found.holes.iter();
        holes
            .map(|hole| (hole.diameter, hole.through, hole.tapered))
            .collect()
    }
    let found = match opened.body(0).unwrap() {
        BodyView::Certified { model, body } => read(&recognise(model, body).unwrap()),
        BodyView::Numerical(body) => read(&recognise_numerical(body).unwrap()),
        BodyView::Tolerant { import, body } => {
            read(&recognise_tolerant(import, body, &mut dec).unwrap())
        }
        BodyView::Surfaces { .. } => panic!("the part opens as a solid"),
    };
    assert_eq!(sizes(found), [(4.5, false, false), (8.1, false, false)]);
}
