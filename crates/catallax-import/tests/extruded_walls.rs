//! Extruded parts whose walls nearly touch: the self-crossing check answers them
//! along their axis, within a small allowance, and still refuses a crossing.

mod common;

use std::collections::BTreeMap;

use catallax_import::{ImportRefusal, check_self_intersection, read_step};
use catallax_numbers::{Rational, with_operation_budget};
use common::{Caps, Soup, r};

/// The file turned to stand along (0, -0.8, 0.6), with every coordinate still a
/// finite decimal.
fn tilted(text: &str) -> String {
    let rows = [
        ["0.6", "-0.8", "0"],
        ["0.48", "0.36", "-0.8"],
        ["0.64", "0.48", "0.6"],
    ];
    let rows = rows.map(|row| row.map(r));
    text.lines()
        .map(|line| {
            let point = line.contains("=CARTESIAN_POINT(") || line.contains("=DIRECTION(");
            let Some((head, tail)) = line.split_once("',(").filter(|_| point) else {
                return format!("{line}\n");
            };
            let v: Vec<Rational> = tail
                .trim_end_matches("));")
                .split(',')
                .map(|c| r(c.trim_end_matches('.')))
                .collect();
            let turned = rows.each_ref().map(|row| {
                let sum = row
                    .iter()
                    .zip(&v)
                    .fold(Rational::zero(), |sum, (a, b)| &sum + &(a * b));
                common::dec(&sum)
            });
            format!("{head}',({}));\n", turned.join(","))
        })
        .collect()
}

/// The check on the file as written and tilted.
fn check(text: &str, allowance: u64) -> [Result<(), ImportRefusal>; 2] {
    [text.to_owned(), tilted(text)].map(|text| {
        let file = read_step(text.as_bytes()).unwrap();
        let (result, work) = with_operation_budget(allowance, || check_self_intersection(&file));
        assert!(!work.exhausted, "{result:?}");
        result
    })
}

fn assert_clear(name: &str, text: &str) {
    for result in check(text, 1_000_000) {
        assert!(result.is_ok(), "{name}: {result:?}");
    }
}

fn assert_crossing(name: &str, text: &str) {
    for result in check(text, 20_000_000) {
        assert!(
            matches!(result, Err(ImportRefusal::SelfIntersecting { .. })),
            "{name}: {result:?}"
        );
    }
}

/// A block from z = 0 to 2 and a pin from -1 to 3, a picometre clear of a side or
/// as deep in it. The pin runs past both end faces of the block.
#[test]
fn a_pin_beside_a_block_is_clear_until_it_crosses() {
    let part = |x: &str| {
        let mut s = Soup::new();
        s.box_(["0", "0", "0"], ["4", "4", "2"]);
        s.cylinder([x, "2", "-1"], 2, "4", "1", Caps::Both);
        s.finish()
    };
    for (clear, crossing) in [
        ("-1.000000001", "-0.999999999"),
        ("5.000000001", "4.999999999"),
    ] {
        assert_clear(clear, &part(clear));
        assert_crossing(crossing, &part(crossing));
    }
}

/// A block with a round hole through it and a pin in the hole, near its wall.
#[test]
fn a_pin_in_a_hole_is_clear_until_it_crosses() {
    let part = |x: &str| {
        let mut holes: BTreeMap<usize, Vec<_>> = BTreeMap::new();
        holes.insert(4, vec![(["2", "2", "0"].map(r), 2, 0, r("1"), true)]);
        holes.insert(5, vec![(["2", "2", "1"].map(r), 2, 0, r("1"), false)]);
        let mut s = Soup::new();
        s.box_with_holes(["0", "0", "0"], ["4", "4", "1"], &holes);
        s.hole_wall(["2", "2", "0"], 2, "1", "1");
        s.cylinder([x, "2", "-1"], 2, "3", "0.5", Caps::Both);
        s.finish()
    };
    for (clear, crossing) in [
        ("2.499999999", "2.500000001"),
        ("1.500000001", "1.499999999"),
    ] {
        assert_clear(clear, &part(clear));
        assert_crossing(crossing, &part(crossing));
    }
}

/// A D-shaped bar with a notch: the outline runs from (5, 0) round the circle of
/// radius 5 to (-5, 0) and straight back by way of a corner near (3, 4) on the
/// circle.
fn notched(corner: [&'static str; 2]) -> String {
    let mut s = Soup::new();
    let flat = [["5", "0"], ["-5", "0"], corner];
    let at = |i: usize, z: &'static str| [flat[i][0], flat[i][1], z];
    let up = ["0", "0", "1"];
    let across = ["1", "0", "0"];
    let round =
        ["0", "2"].map(|z| s.arc_edge(["0", "0", z], up, across, "5", [at(0, z), at(1, z)]));
    let post = [0, 1, 2].map(|i| s.line_use(at(i, "0"), at(i, "2")));
    let surface = s.cylinder_surface(["0", "0", "0"], up, across, "5");
    s.face(
        &[
            (round[0], true),
            post[1],
            (round[1], false),
            (post[0].0, !post[0].1),
        ],
        surface,
        true,
    );
    for (i, j) in [(1, 2), (2, 0)] {
        let (p, q) = (flat[i].map(r), flat[j].map(r));
        let normal = [&q[1] - &p[1], &p[0] - &q[0]].map(|c| common::dec(&c));
        let along = [&q[0] - &p[0], &q[1] - &p[1]].map(|c| common::dec(&c));
        let surface = s.plane_surface(
            at(i, "0"),
            [&normal[0], &normal[1], "0"],
            [&along[0], &along[1], "0"],
        );
        let (low, high) = (
            s.line_use(at(i, "0"), at(j, "0")),
            s.line_use(at(j, "2"), at(i, "2")),
        );
        s.face(
            &[low, post[j], high, (post[i].0, !post[i].1)],
            surface,
            true,
        );
    }
    for (z, ring, looks_up) in [("0", round[0], false), ("2", round[1], true)] {
        let surface = s.plane_surface(at(0, z), up, across);
        let sides = [
            s.line_use(at(1, z), at(2, z)),
            s.line_use(at(2, z), at(0, z)),
        ];
        let mut uses = vec![(ring, true), sides[0], sides[1]];
        if !looks_up {
            uses = uses.into_iter().rev().map(|(e, f)| (e, !f)).collect();
        }
        s.face(&uses, surface, looks_up);
    }
    s.finish()
}

/// Both flat walls share a corner with the round one, and all share edges with
/// the end faces.
#[test]
fn walls_that_share_corners_are_clear_until_one_passes_the_other() {
    assert_clear("short of the arc", &notched(["2.999999997", "3.999999996"]));
    assert_crossing("past the arc", &notched(["3.000000003", "4.000000004"]));
}

/// A bar 1 mm thick whose long side is a wave of round walls, each running from
/// one corner on y = 0 to the next.
fn wave(count: i64) -> String {
    let mut s = Soup::new();
    let whole = |v: i64| v.to_string();
    let corner = |i: i64, z: i64| [whole(8 * i), "0".into(), whole(z)];
    let far = |i: i64, z: i64| [whole(8 * i), "-9".into(), whole(z)];
    fn view(p: &[String; 3]) -> [&str; 3] {
        p.each_ref().map(String::as_str)
    }
    let (up, down) = (["0", "0", "1"], ["0", "0", "-1"]);
    let mut rings = [Vec::new(), Vec::new()];
    for i in 0..count {
        // Alternate walls bulge up from a centre below, and down from one above.
        let (y, normal, start) = if i % 2 == 0 {
            ("-3", down, ["-0.8", "0.6", "0"])
        } else {
            ("3", up, ["-0.8", "-0.6", "0"])
        };
        let center = |z: i64| [whole(8 * i + 4), y.into(), whole(z)];
        let round = [0, 1].map(|z| {
            s.arc_edge(
                view(&center(z)),
                normal,
                start,
                "5",
                [view(&corner(i, z)), view(&corner(i + 1, z))],
            )
        });
        let posts = [i, i + 1].map(|i| s.line_use(view(&corner(i, 0)), view(&corner(i, 1))));
        let surface = s.cylinder_surface(view(&center(0)), up, start, "5");
        s.face(
            &[
                (posts[0].0, posts[0].1),
                (round[1], true),
                (posts[1].0, !posts[1].1),
                (round[0], false),
            ],
            surface,
            i % 2 == 0,
        );
        for (ring, edge) in rings.iter_mut().zip(round) {
            ring.push((edge, true));
        }
    }
    let back = [
        (corner(count, 0), corner(count, 1), ["1", "0", "0"]),
        (far(count, 0), far(count, 1), ["0", "-1", "0"]),
        (far(0, 0), far(0, 1), ["-1", "0", "0"]),
        (corner(0, 0), corner(0, 1), ["0", "0", "0"]),
    ];
    for pair in back.windows(2) {
        let [(a, b, normal), (c, d, _)] = pair else {
            unreachable!("windows of two")
        };
        let sides = [(a, c), (c, d), (d, b), (b, a)].map(|(p, q)| s.line_use(view(p), view(q)));
        let surface = s.plane_surface(view(a), *normal, up);
        s.face(&sides, surface, true);
        rings[0].push(sides[0]);
        rings[1].push((sides[2].0, !sides[2].1));
    }
    for (z, ring) in rings.iter().enumerate() {
        let surface = s.plane_surface(["0", "0", ["0", "1"][z]], up, ["1", "0", "0"]);
        s.face(ring, surface, z == 1);
    }
    s.finish()
}

/// A part with many near walls, which the surface intersection spends 16M units on
/// and leaves undecided.
#[test]
fn many_walls_are_answered_in_a_small_allowance() {
    assert_clear("a wave of 60 walls", &wave(60));
}
