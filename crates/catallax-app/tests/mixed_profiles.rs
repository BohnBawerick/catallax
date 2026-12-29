//! Profiles that mix lines, arcs and spline spans, through the application entry.

mod spline_parts;

use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use spline_parts::*;
use std::f64::consts::PI;

#[test]
fn one_arc_one_spline_and_one_line_make_a_part() {
    let outline = [
        line([0.0, 0.0], [30.0, 0.0]),
        arc([30.0, 10.0], [30.0, 0.0], [30.0, 20.0], false),
        spline([[30.0, 20.0], [20.0, 20.0], [5.0, 12.0], [0.0, 0.0]]),
    ];
    let body = build(
        "three",
        &part(prism("three", 5.0, &outline, &[]).to_vec(), "three"),
    );
    close("three", volume("three", &body), 5.0 * area(&outline), 1e-6);
    export("three", &body);
}

#[test]
fn a_round_hole_between_two_splines_is_cut_and_exported() {
    // Both ends of both splines are in line with the middle of the hole.
    let outline = [
        spline([[20.0, 0.0], [8.0, 18.0], [-8.0, 18.0], [-20.0, 0.0]]),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 5.0, &outline, &[]).to_vec();
    steps.extend(bore("eye"));
    let body = build("eye", &part(steps, "cut"));
    close(
        "eye",
        volume("eye", &body),
        5.0 * (area(&outline) - 36.0 * PI),
        1e-6,
    );
    export("eye", &body);
}

/// The area of an outline of splines between two upright lines, from its many
/// short chords.
fn strip(outline: &[Value], [low, high]: [f64; 2]) -> f64 {
    const N: usize = 8192;
    let mut total = 0.0;
    for segment in outline {
        let p = |v: &Value| [v[0].as_f64().unwrap(), v[1].as_f64().unwrap()];
        let c = [
            p(&segment["from"]),
            p(&segment["controls"][0]),
            p(&segment["controls"][1]),
            p(&segment["to"]),
        ];
        let at = |i: usize| -> P {
            let t = i as f64 / N as f64;
            let s = 1.0 - t;
            let weights = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            [0, 1].map(|axis| (0..4).map(|k| weights[k] * c[k][axis]).sum())
        };
        for i in 0..N {
            let (a, b) = (at(i), at(i + 1));
            let height = |x: f64| a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
            let (from, to) = (a[0].clamp(low, high), b[0].clamp(low, high));
            if (to - from).abs() > 0.0 {
                total += (to - from) * (height(from) + height(to)) / 2.0;
            }
        }
    }
    total.abs()
}

#[test]
fn a_slot_across_two_spline_walls_is_cut_and_exported() {
    // The slot goes halfway down, so each wall keeps its lower half whole and
    // loses the middle of its upper half.
    let outline = [
        spline([[20.0, 0.0], [8.0, 18.0], [-9.0, 15.0], [-20.0, 0.0]]),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 6.0, &outline, &[]).to_vec();
    steps.extend([
        json!({"id":"slot_profile","op":"profile","plane":{"base":"XY","origin":[0,0,3]},
            "rectangle":{"center":[1,0],"width":8,"height":60}}),
        json!({"id":"slot","op":"extrude","profile":"slot_profile","distance":5}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"slot"}),
    ]);
    let body = build("slot", &part(steps, "cut"));
    let expected = 6.0 * area(&outline) - 3.0 * strip(&outline, [-3.0, 5.0]);
    close("slot", volume("slot", &body), expected, 1e-4);
    export("slot", &body);
}

#[test]
fn a_round_hole_that_breaks_through_a_spline_wall_is_cut_and_exported() {
    let (bow, radius, centre) = (
        [[20.0, 0.0], [8.0, 18.0], [-9.0, 15.0], [-20.0, 0.0]],
        4.0_f64,
        11.0,
    );
    let outline = [
        spline(bow),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 5.0, &outline, &[]).to_vec();
    steps.extend([
        json!({"id":"hole_profile","op":"profile","plane":"XY",
            "circle":{"center":[0,centre],"radius":radius}}),
        json!({"id":"hole","op":"extrude","profile":"hole_profile","distance":5}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"hole"}),
    ]);
    let body = build("notch", &part(steps, "cut"));
    // What the circle takes away, in upright strips under the bow.
    const N: usize = 1 << 17;
    let at = |i: usize| -> P {
        let t = i as f64 / N as f64;
        let s = 1.0 - t;
        let weights = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        [0, 1].map(|axis| (0..4).map(|k| weights[k] * bow[k][axis]).sum())
    };
    let taken: f64 = (0..N)
        .map(|i| {
            let (a, b) = (at(i), at(i + 1));
            let half = (radius * radius - (a[0] + b[0]).powi(2) / 4.0)
                .max(0.0)
                .sqrt();
            let top = ((a[1] + b[1]) / 2.0).clamp(centre - half, centre + half);
            (a[0] - b[0]) * (top - (centre - half))
        })
        .sum();
    close(
        "notch",
        volume("notch", &body),
        5.0 * (area(&outline) - taken),
        1e-4,
    );
    export("notch", &body);
}

/// The area a disc shares with an outline: over every short chord, the wedge
/// from the disc's centre, which is a triangle inside the disc and a sector
/// outside it.
fn shared(outline: &[Value], centre: P, radius: f64) -> f64 {
    let points: Vec<P> = outline
        .iter()
        .flat_map(|side| {
            let control = |value: &Value| [0, 1].map(|axis| value[axis].as_f64().unwrap());
            let mut row = vec![control(&side["from"])];
            row.extend(
                side["controls"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .map(control),
            );
            row.push(control(&side["to"]));
            let count = if row.len() == 2 { 1 } else { 1 << 16 };
            (0..count).map(move |i| {
                let t = f64::from(i) / f64::from(count);
                let mut row = row.clone();
                while row.len() > 1 {
                    row = row
                        .windows(2)
                        .map(|p| [0, 1].map(|axis| p[0][axis] * (1.0 - t) + p[1][axis] * t))
                        .collect();
                }
                [row[0][0] - centre[0], row[0][1] - centre[1]]
            })
        })
        .collect();
    let cross = |a: P, b: P| a[0] * b[1] - a[1] * b[0];
    let dot = |a: P, b: P| a[0] * b[0] + a[1] * b[1];
    (0..points.len())
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            let along = [b[0] - a[0], b[1] - a[1]];
            let (length, half) = (dot(along, along), -dot(a, along));
            let reach = half * half - length * (dot(a, a) - radius * radius);
            let sector = |a: P, b: P| radius * radius * cross(a, b).atan2(dot(a, b));
            if reach <= 0.0 {
                return sector(a, b);
            }
            let [enter, leave] =
                [-1.0, 1.0].map(|way| ((half + way * reach.sqrt()) / length).clamp(0.0, 1.0));
            let at = |t: f64| [a[0] + along[0] * t, a[1] + along[1] * t];
            sector(a, at(enter)) + cross(at(enter), at(leave)) + sector(at(leave), b)
        })
        .sum::<f64>()
        .abs()
        / 2.0
}

/// A round hole, a round boss and a round piece kept, on walls of either
/// degree. Where the part and the circle mirror one another, the crossings are
/// pairs of roots of one polynomial, or of two that mirror one another.
#[test]
fn round_cuts_through_spline_walls_are_right_on_and_off_a_mirror_line() {
    let wall = |from: P, controls: &[P], to: P| json!({"type":"bezier","from":from,"controls":controls,"to":to});
    let boxed = |top: &[P], bottom: &[P]| {
        let low = if bottom.is_empty() {
            line([-10.0, -6.0], [10.0, -6.0])
        } else {
            wall([-10.0, -6.0], bottom, [10.0, -6.0])
        };
        vec![
            low,
            line([10.0, -6.0], [10.0, 6.0]),
            wall([10.0, 6.0], top, [-10.0, 6.0]),
            line([-10.0, 6.0], [-10.0, -6.0]),
        ]
    };
    let halves = vec![
        line([-10.0, -6.0], [10.0, -6.0]),
        line([10.0, -6.0], [10.0, 6.0]),
        wall([10.0, 6.0], &[[7.0, 9.0], [4.0, 8.0]], [0.0, 8.0]),
        wall([0.0, 8.0], &[[-4.0, 8.0], [-7.0, 9.0]], [-10.0, 6.0]),
        line([-10.0, 6.0], [-10.0, -6.0]),
    ];
    let (leaning, even) = ([[1.0, 9.0]], [[0.0, 9.0]]);
    let cubic = [[4.0, 9.0], [-4.0, 9.0]];
    let (up, down) = ([[8.0, 14.0], [-8.0, 14.0]], [[-8.0, -14.0], [8.0, -14.0]]);
    for (name, outline, centre, radius, kinds) in [
        ("quadratic", boxed(&leaning, &[]), [0.0, 7.0], 2.0, 3),
        ("even quadratic", boxed(&even, &[]), [0.0, 7.0], 2.0, 1),
        ("even quadratic, off", boxed(&even, &[]), [0.5, 7.0], 2.0, 1),
        (
            "two quadratics",
            boxed(&leaning, &[[1.0, -9.0]]),
            [0.0, 0.0],
            7.5,
            1,
        ),
        ("cubic", boxed(&cubic, &[]), [0.0, 8.0], 2.0, 3),
        ("cubic, off", boxed(&cubic, &[]), [0.5, 8.0], 2.0, 1),
        ("two cubics", boxed(&up, &down), [0.0, 0.0], 11.0, 1),
        ("two cubics, off", boxed(&up, &down), [0.5, 0.0], 11.0, 1),
        ("two halves", halves, [0.0, 8.0], 2.0, 1),
    ] {
        // A disc wide enough shares the whole outline.
        let (whole, common) = (
            shared(&outline, centre, 1e3),
            shared(&outline, centre, radius),
        );
        let round = PI * radius * radius;
        for (kind, expected) in [
            ("subtract", 5.0 * (whole - common)),
            ("union", 5.0 * (whole - common) + 8.0 * round),
            ("intersect", 5.0 * common),
        ]
        .into_iter()
        .take(kinds)
        {
            let name = format!("{name}, {kind}");
            let mut steps = prism("block", 5.0, &outline, &[]).to_vec();
            steps.extend([
                json!({"id":"round_profile","op":"profile","plane":{"base":"XY","origin":[0,0,-1]},
                    "circle":{"center":centre,"radius":radius}}),
                json!({"id":"round","op":"extrude","profile":"round_profile","distance":8}),
                json!({"id":"cut","op":"boolean","kind":kind,"target":"block","tool":"round"}),
            ]);
            let body = build(&name, &part(steps, "cut"));
            close(&name, volume(&name, &body), expected, 1e-4);
            if radius < 3.0 && kind != "union" {
                export(&name, &body);
            }
        }
    }
}

/// A round cut whose circle crosses a flat face at plain points.
#[test]
fn a_round_cut_that_ends_at_plain_points_is_measured() {
    let outline = [
        line([0.0, 0.0], [20.0, 0.0]),
        line([20.0, 0.0], [20.0, 20.0]),
        line([20.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let common = 25.0 * (PI - 0.6_f64.acos()) + 12.0;
    for (kind, expected) in [
        ("subtract", 10.0 * (400.0 - common)),
        ("intersect", 10.0 * common),
    ] {
        let mut steps = prism("block", 10.0, &outline, &[]).to_vec();
        steps.extend([
            json!({"id":"round_profile","op":"profile","plane":"XY","circle":{"center":[3,10],"radius":5}}),
            json!({"id":"round","op":"extrude","profile":"round_profile","distance":10}),
            json!({"id":"cut","op":"boolean","kind":kind,"target":"block","tool":"round"}),
        ]);
        let body = build(kind, &part(steps, "cut"));
        close(kind, volume(kind, &body), expected, 1e-8);
    }
}

#[test]
fn a_spline_that_doubles_back_is_an_ordinary_side() {
    // The first span leaves and returns past its own ends; the hole is one
    // span that closes on itself.
    let outline = [
        spline([[10.0, 0.0], [45.0, 40.0], [-45.0, 40.0], [-10.0, 0.0]]),
        arc([0.0, 0.0], [-10.0, 0.0], [10.0, 0.0], false),
    ];
    let drop = vec![spline([
        [0.0, 12.0],
        [12.0, 24.0],
        [-12.0, 24.0],
        [0.0, 12.0],
    ])];
    let mut steps = prism("bulb", 5.0, &outline, std::slice::from_ref(&drop)).to_vec();
    steps.extend(bore("bulb"));
    let body = build("bulb", &part(steps, "cut"));
    close(
        "bulb",
        volume("bulb", &body),
        5.0 * (area(&outline) - area(&drop) - 36.0 * PI),
        1e-5,
    );
    export("bulb", &body);
}

fn gear_case(teeth: usize, expected: f64) {
    let name = format!("gear {teeth}");
    let outline = gear(2.0, teeth, 0.05);
    let mut steps = prism("gear", 20.0, &outline, &[]).to_vec();
    let body = build(&name, &part(steps.clone(), "gear"));
    let whole = 20.0 * area(&outline);
    close(&name, volume(&name, &body), whole, 1e-4);
    export(&name, &body);
    steps.extend(bore("gear"));
    let bored = build(&format!("{name} bored"), &part(steps, "cut"));
    let measured = volume(&name, &bored);
    close(&name, measured, whole - 720.0 * PI, 1e-4);
    // The true profile's volume, integrated from its formulas outside this test.
    close("true gear", measured, expected, 2e-5 * expected);
    export(&format!("{name} bored"), &bored);
}

#[test]
fn a_twenty_tooth_gear_is_an_ordinary_part() {
    gear_case(20, 22_393.116);
}

#[test]
fn a_forty_tooth_gear_is_an_ordinary_part() {
    gear_case(40, 97_434.419);
}

/// The two ends of the range of gears a user may ask for.
#[test]
fn gears_of_seventeen_and_a_hundred_teeth_are_ordinary_parts() {
    gear_case(17, 15_473.330);
    gear_case(100, 624_167.621);
}

/// A keyed bore and six round holes in the web, as one drawing.
#[test]
fn a_gear_with_a_keyway_and_web_holes_is_exchanged() {
    let outline = gear(2.0, 48, 0.05);
    let mut holes = vec![cam().1];
    for i in 0..6 {
        let centre = turned([28.0, 0.0], PI / 3.0 * f64::from(i));
        let [left, right] = [-7.0, 7.0].map(|x| [centre[0] + x, centre[1]]);
        holes.push(vec![
            arc(centre, left, right, false),
            arc(centre, right, left, false),
        ]);
    }
    let body = build(
        "webbed gear",
        &part(prism("gear", 20.0, &outline, &holes).to_vec(), "gear"),
    );
    let section = area(&outline) - holes.iter().map(|hole| area(hole)).sum::<f64>();
    close(
        "webbed gear",
        volume("webbed gear", &body),
        20.0 * section,
        1e-4,
    );
    exchange("webbed gear", &body, true);
}

/// A belt round two pulleys: spline teeth inside, a plain back outside.
#[test]
fn a_toothed_belt_is_exchanged() {
    let (pitch, straight, round) = (5.0, 12_usize, 8_usize);
    let reach = pitch * straight as f64 / 2.0;
    let radius = pitch * round as f64 / PI;
    // The place and the outward way at a length along the belt.
    let at = |s: f64| -> (P, P) {
        let (run, turn) = (2.0 * reach, PI * radius);
        if s <= run {
            ([reach - s, radius], [0.0, 1.0])
        } else if s <= run + turn {
            let way = turned([0.0, 1.0], (s - run) / radius);
            ([radius * way[0] - reach, radius * way[1]], way)
        } else if s <= 2.0 * run + turn {
            ([s - run - turn - reach, -radius], [0.0, -1.0])
        } else {
            let way = turned([0.0, -1.0], (s - 2.0 * run - turn) / radius);
            ([radius * way[0] + reach, radius * way[1]], way)
        }
    };
    let teeth = 2 * (straight + round);
    let mut inner = Vec::new();
    for tooth in 0..teeth {
        let from = pitch * tooth as f64;
        let [a, b, c] = [0.0, 0.4, 1.0].map(|share| at(from + pitch * share));
        let last = if tooth + 1 == teeth { at(0.0) } else { c };
        let lobe = tooth % (straight + round);
        inner.push(if lobe < straight {
            line(a.0, b.0)
        } else {
            let side = if tooth < straight + round {
                -reach
            } else {
                reach
            };
            arc([side, 0.0], a.0, b.0, false)
        });
        let down = |(p, way): (P, P)| [p[0] - 2.5 * way[0], p[1] - 2.5 * way[1]];
        inner.push(spline([b.0, down(b), down(last), last.0]));
    }
    let back = radius + 1.5;
    let outer = [
        line([reach, back], [-reach, back]),
        arc([-reach, 0.0], [-reach, back], [-reach, -back], false),
        line([-reach, -back], [reach, -back]),
        arc([reach, 0.0], [reach, -back], [reach, back], false),
    ];
    let body = build(
        "belt",
        &part(
            prism("belt", 10.0, &outer, std::slice::from_ref(&inner)).to_vec(),
            "belt",
        ),
    );
    close(
        "belt",
        volume("belt", &body),
        10.0 * (area(&outer) - area(&inner)),
        1e-4,
    );
    exchange("belt", &body, true);
}

/// Spline walls round a closed hollow, and a part cut in two through its
/// spline walls.
#[test]
fn hollow_and_parted_spline_solids_are_exchanged() {
    let eye = |grow: f64| {
        let side = |sign: f64| {
            spline([
                [20.0 * grow * sign, 0.0],
                [8.0 * grow * sign, 18.0 * grow * sign],
                [-9.0 * grow * sign, 15.0 * grow * sign],
                [-20.0 * grow * sign, 0.0],
            ])
        };
        [side(1.0), side(-1.0)]
    };
    let whole = area(&eye(1.0));
    let mut core = prism("core", 6.0, &eye(1.0), &[]).to_vec();
    core[0]["plane"] = json!({"base":"XY","origin":[0,0,2]});
    core.extend([
        json!({"id":"stock_profile","op":"profile","plane":"XY",
            "rectangle":{"center":[0,0],"width":50,"height":40}}),
        json!({"id":"stock","op":"extrude","profile":"stock_profile","distance":10}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"stock","tool":"core"}),
    ]);
    let body = build("hollow", &part(core, "cut"));
    let expected = 20_000.0 - 6.0 * whole;
    close("hollow", volume("hollow", &body), expected, 1e-5);
    exchange("hollow", &body, true);
    let mut steps = prism("eye", 6.0, &eye(1.0), &[]).to_vec();
    steps.extend([
        json!({"id":"gap_profile","op":"profile","plane":"XY",
            "rectangle":{"center":[1,0],"width":2,"height":60}}),
        json!({"id":"gap","op":"extrude","profile":"gap_profile","distance":6}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"gap"}),
    ]);
    let body = build("parted", &part(steps, "cut"));
    assert_eq!(body.built.model.body(body.built.result).lumps.len(), 2);
    let expected = 6.0 * (whole - strip(&eye(1.0), [0.0, 2.0]));
    close("parted", volume("parted", &body), expected, 1e-4);
    exchange("parted", &body, true);
}

/// One to three closed hollows, each of its own size, form and height. Every
/// one is written: a file that leaves one out holds that much more.
#[test]
fn a_part_with_several_closed_hollows_is_written_whole() {
    let cores: [(&str, f64, f64, Vec<Value>); 3] = [
        (
            "box",
            5.0,
            2.0,
            vec![
                line([-20.0, -12.0], [-14.0, -12.0]),
                line([-14.0, -12.0], [-14.0, -8.0]),
                line([-14.0, -8.0], [-20.0, -8.0]),
                line([-20.0, -8.0], [-20.0, -12.0]),
            ],
        ),
        (
            "half round",
            4.0,
            7.0,
            vec![
                line([-3.0, 4.0], [3.0, 4.0]),
                arc([0.0, 4.0], [3.0, 4.0], [-3.0, 4.0], false),
            ],
        ),
        (
            "leaf",
            9.0,
            3.0,
            vec![
                spline([[12.0, 0.0], [17.0, -9.0], [21.0, -4.0], [22.0, 0.0]]),
                spline([[22.0, 0.0], [18.0, 7.0], [13.0, 6.0], [12.0, 0.0]]),
            ],
        ),
    ];
    let mut steps = vec![
        json!({"id":"stock_profile","op":"profile","plane":"XY",
            "rectangle":{"center":[0,0],"width":50,"height":40}}),
        json!({"id":"stock","op":"extrude","profile":"stock_profile","distance":15}),
    ];
    let mut expected = 50.0 * 40.0 * 15.0;
    let mut target = "stock".to_owned();
    for (index, (form, height, low, outline)) in cores.iter().enumerate() {
        let id = format!("core{index}");
        let mut core = prism(&id, *height, outline, &[]).to_vec();
        core[0]["plane"] = json!({"base":"XY","origin":[0,0,low]});
        steps.extend(core);
        let cut = format!("cut{index}");
        steps.push(json!({"id":cut,"op":"boolean","kind":"subtract","target":target,"tool":id}));
        target = cut;
        expected -= height * area(outline);
        let name = format!("{} hollows, the last a {form}", index + 1);
        let body = build(&name, &part(steps.clone(), &target));
        let [lump] = body.built.model.body(body.built.result).lumps[..] else {
            panic!("{name}: one solid")
        };
        assert_eq!(body.built.model.lump(lump).shells.len(), index + 2);
        close(&name, volume(&name, &body), expected, 1e-4);
        exchange(&name, &body, true);
    }
}

/// A sketch on a plane with no simple direction, and its mirror image.
#[test]
fn a_leaning_spline_part_and_its_mirror_image_are_exchanged() {
    let outline = [
        line([0.0, 0.0], [30.0, 0.0]),
        arc([30.0, 10.0], [30.0, 0.0], [30.0, 20.0], false),
        spline([[30.0, 20.0], [20.0, 20.0], [5.0, 12.0], [0.0, 0.0]]),
    ];
    let source = part(prism("lean", 5.0, &outline, &[]).to_vec(), "lean");
    let source = catallax_app::soliddraft::convert(&source).unwrap();
    let mut recipe = serde_json::to_value(&source.recipe).unwrap();
    recipe["steps"][0]["plane"] =
        json!({"rotation":["3","1","2","-1"],"translation":["7","-2","1/3"]});
    let expected = 5.0 * area(&outline);
    for name in ["leaning", "leaning mirror"] {
        let body = build_recipe(name, &Recipe::parse(&recipe.to_string()).unwrap());
        close(name, volume(name, &body), expected, 1e-6);
        exchange(name, &body, true);
        recipe["steps"].as_array_mut().unwrap().push(json!({
            "id":"image","op":"mirror","body":"lean",
            "plane":{"point":["0","0","0"],"normal":["1","2","0"]},"keep_original":false}));
        recipe["result"] = json!("image");
    }
}

/// A camshaft lobe: a base arc and a nose arc joined by tangent spline flanks,
/// on a keyed bore of one arc and three lines.
fn cam() -> (Vec<Value>, Vec<Value>) {
    let polar = |c: P, r: f64, degrees: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        [c[0] + r * cos, c[1] + r * sin]
    };
    let (base, nose) = ([0.0, 0.0], [0.0, 20.0]);
    let (low, high) = (polar(base, 12.0, 20.0), polar(nose, 5.0, 10.0));
    let (from, to) = (polar(low, 6.0, 110.0), polar(high, 6.0, -80.0));
    let mirror = |p: P| [-p[0], p[1]];
    let outer = vec![
        arc(base, mirror(low), low, false),
        spline([low, from, to, high]),
        arc(nose, high, mirror(high), false),
        spline([high, to, from, low].map(mirror)),
    ];
    let edge = (25.0_f64 - 2.25).sqrt();
    let hole = vec![
        arc(base, [-1.5, edge], [1.5, edge], false),
        line([1.5, edge], [1.5, 6.5]),
        line([1.5, 6.5], [-1.5, 6.5]),
        line([-1.5, 6.5], [-1.5, edge]),
    ];
    (outer, hole)
}

#[test]
fn a_cam_with_a_keyed_bore_builds_joins_and_exports() {
    let (outer, hole) = cam();
    let section = area(&outer) - area(&hole);
    let mut steps = prism("cam", 8.0, &outer, std::slice::from_ref(&hole)).to_vec();
    let body = build("cam", &part(steps.clone(), "cam"));
    close("cam", volume("cam", &body), 8.0 * section, 1e-5);
    export("cam", &body);
    // A hub plate under the same bore, joined to the lobe.
    steps.extend(prism(
        "hub",
        3.0,
        &[
            line([-30.0, -30.0], [30.0, -30.0]),
            line([30.0, -30.0], [30.0, 40.0]),
            line([30.0, 40.0], [-30.0, 40.0]),
            line([-30.0, 40.0], [-30.0, -30.0]),
        ],
        std::slice::from_ref(&hole),
    ));
    steps.push(json!({"id":"joined","op":"boolean","kind":"union","target":"cam","tool":"hub"}));
    let body = build("joined cam", &part(steps, "joined"));
    close(
        "joined cam",
        volume("joined cam", &body),
        3.0 * (4200.0 - area(&hole)) + 5.0 * section,
        1e-5,
    );
    export("joined cam", &body);
}

#[test]
fn a_mixed_outline_takes_a_fillet_and_its_full_turn_is_a_checked_solid() {
    let outline = vec![
        line([10.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, 12.0]),
        arc([24.0, 12.0], [30.0, 12.0], [24.0, 18.0], false),
        spline([[24.0, 18.0], [18.0, 18.0], [16.0, 9.0], [10.0, 10.0]]),
        line([10.0, 10.0], [10.0, 0.0]),
    ];
    let mut steps = prism("block", 6.0, &outline, &[]).to_vec();
    let source = catallax_app::soliddraft::convert(&part(steps.clone(), "block")).unwrap();
    let mut recipe = serde_json::to_value(&source.recipe).unwrap();
    // The square corner between the first two lines.
    let side = |segment: &str| json!({"step":"block","role":{"side":{"segment":segment}}});
    recipe["steps"].as_array_mut().unwrap().push(json!({
        "id":"round","op":"fillet","body":"block","radius":"2",
        "edges":[{"between":[side("l0s0"), side("l0s1")]}]}));
    recipe["result"] = json!("round");
    let body = build_recipe("rounded", &Recipe::parse(&recipe.to_string()).unwrap());
    close(
        "rounded",
        volume("rounded", &body),
        6.0 * (area(&outline) - (4.0 - PI)),
        1e-5,
    );
    export("rounded", &body);
    // The same outline turned once about an axis beside it. This proves the
    // solid only. The application has no display mesh for a turned spline and
    // the writer no surface for it, with or without arcs in the outline.
    steps[1] = json!({"id":"turned","op":"revolve","profile":"block_profile",
        "axis_origin":[0,0,0],"axis_direction":[0,1,0],"angle_deg":360});
    steps.truncate(2);
    let recipe = catallax_app::soliddraft::convert(&part(steps, "turned"))
        .unwrap()
        .recipe;
    let (turned, work) = with_operation_budget(WORK, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    let turned = turned.unwrap();
    eprintln!("turned: {work:?}");
    assert!(turned.model.check(turned.result).is_empty());
    assert_eq!(turned.model.faces_of_body(turned.result).len(), 5);
    // Neither format has a form for the turned spline. Each refusal names the
    // face and the step that made it, and nothing is written.
    let (model, body, mut out) = (&turned.model, [turned.result], Vec::new());
    let dec = &mut Decider::default();
    let refusal =
        catallax_step::write_step(model, &body, &Default::default(), dec, &mut out).unwrap_err();
    assert_eq!(refusal.code, "step.unsupported-geometry");
    assert!(refusal.detail.starts_with("face ") && refusal.detail.contains("`turned`"));
    let refusal =
        catallax_iges::write_iges(model, &body, &Default::default(), dec, &mut out).unwrap_err();
    assert!(
        matches!(&refusal, catallax_iges::IgesError::Decision(refusal)
            if refusal.code == "iges.unsupported-surface"
                && refusal.detail.starts_with("face ")
                && refusal.detail.contains("`turned`")),
        "{refusal:?}"
    );
    assert!(out.is_empty());
}

#[test]
fn random_mixed_outlines_match_an_independent_area() {
    for seed in 0..24_u64 {
        let name = format!("seed {seed}");
        let mut draw = Draw(seed);
        let (outer, hole) = (draw.outline(8.0, 12.0), draw.outline(2.5, 4.0));
        let section = area(&outer) - area(&hole);
        let mut steps = prism("part", 5.0, &outer, std::slice::from_ref(&hole)).to_vec();
        let body = build(&name, &part(steps.clone(), "part"));
        close(&name, volume(&name, &body), 5.0 * section, 1e-5);
        if seed % 4 == 0 {
            export(&name, &body);
        }
        // The same section cut through a block, and into it.
        for depth in [5.0, 3.0] {
            steps.truncate(2);
            steps[1]["distance"] = json!(depth);
            steps.push(json!({"id":"stock_profile","op":"profile","plane":"XY",
                "rectangle":{"center":[0,0],"width":40,"height":40}}));
            steps.push(json!({"id":"stock","op":"extrude","profile":"stock_profile","distance":5}));
            steps.push(
                json!({"id":"cut","op":"boolean","kind":"subtract","target":"stock","tool":"part"}),
            );
            let cut = build(&name, &part(steps.clone(), "cut"));
            close(&name, volume(&name, &cut), 8000.0 - depth * section, 1e-5);
        }
    }
}
