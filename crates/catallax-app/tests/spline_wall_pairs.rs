//! Spline walls against spline walls: gears that mesh, gears cut out of and
//! joined to other parts, and random prisms, judged by plane geometry that
//! shares nothing with the kernel.

mod spline_parts;

use catallax_app::queries::{BodyRelation, body_relation};
use catallax_features::{Built, evaluate};
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation};
use catallax_topology::{BodyId, transformed_body};
use serde_json::{Value, json};
use spline_parts::*;
use std::f64::consts::PI;

/// An outline as many short chords.
fn chords(outline: &[Value], count: usize) -> Vec<P> {
    outline
        .iter()
        .flat_map(|segment| (0..count).map(move |i| place(segment, i as f64 / count as f64).0))
        .collect()
}

/// The area two closed outlines share, from the lengths they share on level
/// lines. The levels run between the outlines' own corners, so between two
/// corners each length changes evenly.
fn common_area(a: &[P], b: &[P]) -> f64 {
    const PARTS: usize = 8;
    let mut corners: Vec<f64> = a.iter().chain(b).map(|p| p[1]).collect();
    corners.sort_by(f64::total_cmp);
    let mut levels = Vec::with_capacity(PARTS * corners.len());
    for pair in corners.windows(2) {
        let step = (pair[1] - pair[0]) / PARTS as f64;
        if step > 1e-13 {
            levels.extend((0..PARTS).map(|i| (pair[0] + (i as f64 + 0.5) * step, step)));
        }
    }
    let inside = |outline: &[P]| {
        let mut rows = vec![Vec::new(); levels.len()];
        for (i, p) in outline.iter().enumerate() {
            let q = outline[(i + 1) % outline.len()];
            let (under, over) = if p[1] < q[1] { (*p, q) } else { (q, *p) };
            let first = levels.partition_point(|level| level.0 < under[1]);
            for (crossings, (y, _)) in rows.iter_mut().zip(&levels).skip(first) {
                if *y >= over[1] {
                    break;
                }
                let share = (y - under[1]) / (over[1] - under[1]);
                crossings.push(under[0] + share * (over[0] - under[0]));
            }
        }
        for row in &mut rows {
            row.sort_by(f64::total_cmp);
        }
        rows
    };
    let (a, b) = (inside(a), inside(b));
    a.iter()
        .zip(&b)
        .zip(&levels)
        .map(|((a, b), (_, step))| {
            let mut sum = 0.0;
            for x in a.as_chunks::<2>().0 {
                for y in b.as_chunks::<2>().0 {
                    sum += (x[1].min(y[1]) - x[0].max(y[0])).max(0.0);
                }
            }
            sum * step
        })
        .sum()
}

/// What an area comes to with no chords at all. They cut it by the square of
/// their length, so a count and its double tell.
fn finer(counts: [usize; 2], area: impl Fn(usize) -> f64) -> f64 {
    let [coarse, fine] = counts.map(area);
    (4.0 * fine - coarse) / 3.0
}

/// The least distance between two outlines, each a list of segments moved by a
/// turn and a shift: a coarse look at all places, then ever finer grids round
/// each near pair of them.
fn gap(outlines: [&[Value]; 2], moves: [(f64, P); 2]) -> f64 {
    const COARSE: usize = 16;
    let at = |side: usize, (segment, t): (usize, f64)| {
        let (angle, to) = moves[side];
        let p = turned(place(&outlines[side][segment], t.clamp(0.0, 1.0)).0, angle);
        [p[0] + to[0], p[1] + to[1]]
    };
    let away = |a, b| {
        let (p, q) = (at(0, a), at(1, b));
        (p[0] - q[0]).hypot(p[1] - q[1])
    };
    let places = |side: usize| -> Vec<((usize, f64), P)> {
        (0..outlines[side].len())
            .flat_map(|s| (0..=COARSE).map(move |i| (s, i as f64 / COARSE as f64)))
            .map(|place| (place, at(side, place)))
            .collect()
    };
    let (first, second) = (places(0), places(1));
    let mut near = Vec::new();
    let mut least = f64::MAX;
    for (a, p) in &first {
        for (b, q) in &second {
            let way = (p[0] - q[0]).hypot(p[1] - q[1]);
            least = least.min(way);
            if way < least + 1.0 {
                near.push((way, *a, *b));
            }
        }
    }
    near.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (mut way, mut a, mut b) in near.into_iter().take(200) {
        let mut step = 1.0 / COARSE as f64;
        while step > 1e-9 {
            let (a0, b0) = (a, b);
            for i in -2..=2 {
                for j in -2..=2 {
                    let try_a = (a0.0, (a0.1 + step * f64::from(i) / 2.0).clamp(0.0, 1.0));
                    let try_b = (b0.0, (b0.1 + step * f64::from(j) / 2.0).clamp(0.0, 1.0));
                    let found = away(try_a, try_b);
                    if found < way {
                        (way, a, b) = (found, try_a, try_b);
                    }
                }
            }
            if a0 == a && b0 == b {
                step /= 2.0;
            }
        }
        least = least.min(way);
    }
    least
}

/// A turn about the extrusion with a rational half-angle tangent, and the angle
/// it stands for.
fn turn(angle: f64, bits: i32) -> (Rotation, f64) {
    let scale = 2.0_f64.powi(bits);
    let tangent = ((angle / 2.0).tan() * scale).round() / scale;
    let rotation = Rotation::from_quaternion(
        Rational::one(),
        Rational::zero(),
        Rational::zero(),
        Rational::from_f64_exact(tangent).unwrap(),
    );
    (rotation.unwrap(), 2.0 * tangent.atan())
}

/// Where an outline goes: turned about the origin, then moved.
type Move = (f64, P);

struct Gears {
    built: Built,
    outlines: [Vec<Value>; 2],
}

impl Gears {
    fn new() -> Self {
        let outlines = [gear(2.0, 20, 0.05), gear(2.0, 40, 0.05)];
        let mut steps = prism("small", 20.0, &outlines[0], &[]).to_vec();
        steps.extend(prism("large", 20.0, &outlines[1], &[]));
        let recipe = catallax_app::soliddraft::convert(&part(steps, "large"))
            .unwrap()
            .recipe;
        Self {
            built: evaluate(&recipe, &mut Decider::default()).unwrap(),
            outlines,
        }
    }

    fn common_area(&self, moves: [Move; 2]) -> f64 {
        finer([96, 192], |count| {
            let [a, b] = [0, 1].map(|i| {
                let (angle, to) = moves[i];
                chords(&self.outlines[i], count)
                    .into_iter()
                    .map(|p| {
                        let p = turned(p, angle);
                        [p[0] + to[0], p[1] + to[1]]
                    })
                    .collect::<Vec<_>>()
            });
            common_area(&a, &b)
        })
    }

    /// The pair at one place of its motion: the small gear turned by `angle`
    /// and the large one the other way by half of it and `slip`.
    fn placed(&mut self, angle: f64, slip: f64, bits: i32) -> ([BodyId; 2], [Move; 2]) {
        let turns = [
            turn(angle, bits),
            // A tooth of the large gear faces a space of the small one.
            turn(PI / 40.0 - angle / 2.0 + slip, bits),
        ];
        let offsets = [0, 60];
        let mut bodies = Vec::new();
        let mut moves = Vec::new();
        for (i, name) in ["small", "large"].into_iter().enumerate() {
            let (rotation, angle) = &turns[i];
            let to = RVector3::new(
                Rational::zero(),
                Rational::from_i64(offsets[i]),
                Rational::zero(),
            );
            let map = Isometry::from(&Pose::from_rational(rotation.clone(), to));
            let source = self.built.bodies[&StepId::new(name.to_string()).unwrap()];
            bodies.push(transformed_body(
                &mut self.built.model,
                source,
                &map,
                Clone::clone,
            ));
            moves.push((*angle, [0.0, f64::from(offsets[i] as i32)]));
        }
        (bodies.try_into().unwrap(), moves.try_into().unwrap())
    }

    fn relation(&self, name: &str, [a, b]: [BodyId; 2]) -> BodyRelation {
        let start = std::time::Instant::now();
        let (answer, work) = with_operation_budget(WORK, || {
            body_relation(
                &self.built.model,
                a,
                b,
                &Accuracy::default(),
                &mut Decider::default(),
            )
        });
        eprintln!("{name}: answered in {:?}, {work:?}", start.elapsed());
        answer
            .unwrap_or_else(|error| panic!("{name}: {error:?}"))
            .value
    }
}

/// Relates the pair at some of `places` places of the turn, each once turning
/// clear and once with one gear turned into the other's teeth.
fn turn_through(places: usize, steps: &[usize]) {
    let mut gears = Gears::new();
    for &step in steps {
        let angle = 2.0 * PI * (step as f64 + 0.37 * (step % 3) as f64) / places as f64;
        let bits = if step % 4 == 0 { 52 } else { 20 };
        for slip in [0.0, 0.004] {
            let name = format!("step {step}, slip {slip}");
            let (bodies, moves) = gears.placed(angle, slip, bits);
            let expected = gears.common_area(moves);
            match gears.relation(&name, bodies) {
                BodyRelation::Clear { gap: found } => {
                    assert!(slip < 1e-9, "{name}: the planted clash is missed");
                    assert!(expected < 1e-9, "{name}: {expected} mm2 in common");
                    let real = gap(gears.outlines.each_ref().map(Vec::as_slice), moves);
                    eprintln!(
                        "{name}: gap {} to {} against {real}",
                        found.lo.to_f64_nearest(),
                        found.hi.to_f64_nearest()
                    );
                    close(&name, found.lo.to_f64_nearest(), real, 1e-6);
                    close(&name, found.hi.to_f64_nearest(), real, 1e-6);
                }
                BodyRelation::Clash { overlap } => {
                    assert!(expected > 1e-3, "{name}: nothing is in common");
                    close(&name, overlap.lo.to_f64_nearest(), 20.0 * expected, 1e-4);
                }
                BodyRelation::Contact => panic!("{name}: contact"),
            }
        }
    }
}

fn moved(outline: &[Value], angle: f64, to: P) -> Vec<Value> {
    let at = |v: &Value| {
        let p = turned([v[0].as_f64().unwrap(), v[1].as_f64().unwrap()], angle);
        json!([p[0] + to[0], p[1] + to[1]])
    };
    outline
        .iter()
        .map(|segment| {
            let mut segment = segment.clone();
            for key in ["from", "to", "center"] {
                if let Some(p) = segment.get_mut(key) {
                    *p = at(p);
                }
            }
            if let Some(controls) = segment.get_mut("controls").and_then(Value::as_array_mut) {
                for control in controls {
                    *control = at(control);
                }
            }
            segment
        })
        .collect()
}

fn combined(kind: &str, target: &str, tool: &str) -> Value {
    json!({"id":"made","op":"boolean","kind":kind,"target":target,"tool":tool})
}

/// Builds, measures and exports what two prisms make together, and checks each
/// volume against the outlines' own areas.
fn all_three(name: &str, (a, high): (&[Value], f64), (b, low): (&[Value], f64)) {
    let common = low.min(high)
        * finer([512, 1024], |count| {
            common_area(&chords(a, count), &chords(b, count))
        });
    let (first, second) = (high * area(a), low * area(b));
    for (kind, expected) in [
        ("union", first + second - common),
        ("subtract", first - common),
        ("intersect", common),
    ] {
        let mut steps = prism("a", high, a, &[]).to_vec();
        steps.extend(prism("b", low, b, &[]));
        steps.push(combined(kind, "a", "b"));
        let name = format!("{name} {kind}");
        let body = build(&name, &part(steps, "made"));
        close(&name, volume(&name, &body), expected, 1e-4);
        export_step(&name, &body);
    }
}

#[test]
fn a_gear_is_cut_out_of_a_block_and_a_gear_out_of_a_gear() {
    let small = gear(2.0, 20, 0.05);
    let block = [
        line([-30.0, -28.0], [30.0, -28.0]),
        line([30.0, -28.0], [30.0, 28.0]),
        line([30.0, 28.0], [-30.0, 28.0]),
        line([-30.0, 28.0], [-30.0, -28.0]),
    ];
    let mut steps = prism("block", 12.0, &block, &[]).to_vec();
    steps.extend(prism("gear", 8.0, &small, &[]));
    steps.push(combined("subtract", "block", "gear"));
    let body = build("pocket", &part(steps, "made"));
    let expected = 12.0 * 60.0 * 56.0 - 8.0 * area(&small);
    close("pocket", volume("pocket", &body), expected, 1e-4);
    export_step("pocket", &body);
    // So deep that tips reach past roots: flanks, root arcs and tip arcs cross.
    let other = moved(&small, PI / 47.0, [0.7, 37.0]);
    let common = common_area(&chords(&small, 192), &chords(&other, 192));
    let mut steps = prism("gear", 8.0, &small, &[]).to_vec();
    steps.extend(prism("other", 5.0, &other, &[]));
    steps.push(combined("subtract", "gear", "other"));
    let body = build("bitten", &part(steps, "made"));
    let expected = 8.0 * area(&small) - 5.0 * common;
    close("bitten", volume("bitten", &body), expected, 1e-3);
    export_step("bitten", &body);
}

#[test]
fn a_gear_is_joined_to_a_shaft_with_a_keyway() {
    let small = gear(2.0, 20, 0.05);
    let (radius, half, floor) = (8.0_f64, 2.5, 5.0);
    let edge = (radius * radius - half * half).sqrt();
    let shaft = vec![
        arc([0.0; 2], [-half, edge], [half, edge], false),
        line([half, edge], [half, floor]),
        line([half, floor], [-half, floor]),
        line([-half, floor], [-half, edge]),
    ];
    let mut steps = prism("gear", 20.0, &small, &[]).to_vec();
    steps.extend(prism("shaft", 50.0, &shaft, &[]));
    steps.push(combined("union", "gear", "shaft"));
    let body = build("keyed gear", &part(steps, "made"));
    let expected = 20.0 * area(&small) + 30.0 * area(&shaft);
    close("keyed gear", volume("keyed gear", &body), expected, 1e-4);
    export_step("keyed gear", &body);
}

/// Walls over one curve: the same outline at two heights, and an outline that
/// runs along part of another's spline and leaves it.
#[test]
fn walls_that_share_a_curve_join_and_cut() {
    let bow = [[20.0, 0.0], [8.0, 18.0], [-9.0, 15.0], [-20.0, 0.0]];
    let under = spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]);
    let whole = [spline(bow), under.clone()];
    all_three("equal outlines", (&whole, 9.0), (&whole, 4.0));
    // The middle half of the bow: its controls from its blossom.
    let blossom = |t: [f64; 3]| {
        let mut row = bow.to_vec();
        for t in t {
            row = row
                .windows(2)
                .map(|p| [0, 1].map(|i| p[0][i] + t * (p[1][i] - p[0][i])))
                .collect();
        }
        row[0]
    };
    let part_of = [
        blossom([0.25, 0.25, 0.25]),
        blossom([0.25, 0.25, 0.75]),
        blossom([0.25, 0.75, 0.75]),
        blossom([0.75, 0.75, 0.75]),
    ];
    let inner = [
        spline(part_of),
        line(part_of[3], [0.0, -4.0]),
        line([0.0, -4.0], part_of[0]),
    ];
    all_three("part of a side", (&whole, 6.0), (&inner, 6.0));
    all_three("part of a side, higher", (&inner, 9.0), (&whole, 4.0));
}

#[test]
fn a_gear_pair_turns_clear_and_a_planted_clash_is_measured() {
    turn_through(24, &[2, 7]);
}

/// Relates parts `a` and `b` of a recipe, the second moved, and checks the gap.
fn gap_is(name: &str, steps: Vec<Value>, by: [&str; 3], expected: f64) {
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b"))
        .unwrap()
        .recipe;
    let mut built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let [a, b] = ["a", "b"].map(|name| built.bodies[&StepId::new(name.to_string()).unwrap()]);
    let [x, y, z] = by.map(|v| Rational::parse(v).unwrap());
    let map = Isometry::from(&Pose::from_rational(
        Rotation::identity(),
        RVector3::new(x, y, z),
    ));
    let b = transformed_body(&mut built.model, b, &map, Clone::clone);
    let start = std::time::Instant::now();
    let (answer, work) = with_operation_budget(WORK, || {
        body_relation(
            &built.model,
            a,
            b,
            &Accuracy::default(),
            &mut Decider::default(),
        )
    });
    eprintln!("{name}: answered in {:?}, {work:?}", start.elapsed());
    let value = answer
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
        .value;
    let BodyRelation::Clear { gap } = value else {
        panic!("{name}: {value:?}");
    };
    close(name, gap.lo.to_f64_nearest(), expected, 1e-6);
    close(name, gap.hi.to_f64_nearest(), expected, 1e-6);
}

/// Gaps whose nearest place lies inside an arc, gears far apart and at two
/// heights, and a boss with sloped and with rounded rims beside a gear.
#[test]
fn a_gap_is_tight_on_arcs_and_beside_other_faces() {
    let round = |id: &str, height: f64, center: P, radius: f64| {
        let profile = format!("{id}_profile");
        vec![
            json!({"id":profile,"op":"profile","plane":"XY",
                "circle":{"center":center,"radius":radius}}),
            json!({"id":id,"op":"extrude","profile":profile,"distance":height}),
        ]
    };
    let still = ["0", "0", "0"];
    let corner = [
        line([15.0, 15.0], [20.0, 15.0]),
        line([20.0, 15.0], [20.0, 20.0]),
        spline([[20.0, 20.0], [18.0, 21.0], [17.0, 21.0], [15.0, 20.0]]),
        line([15.0, 20.0], [15.0, 15.0]),
    ];
    let mut steps = round("a", 6.0, [0.0; 2], 20.0);
    steps.extend(prism("b", 6.0, &corner, &[]));
    gap_is("corner by a disc", steps, still, 450.0_f64.sqrt() - 20.0);

    let plate = [
        line([-10.0, -10.0], [10.0, -10.0]),
        spline([[10.0, -10.0], [13.0, -4.0], [13.0, 4.0], [10.0, 10.0]]),
        line([10.0, 10.0], [-10.0, 10.0]),
        line([-10.0, 10.0], [-10.0, -10.0]),
    ];
    let bore = vec![
        arc([0.0; 2], [6.0, 0.0], [-6.0, 0.0], false),
        arc([0.0; 2], [-6.0, 0.0], [6.0, 0.0], false),
    ];
    let mut steps = prism("a", 6.0, &plate, &[bore]).to_vec();
    steps.extend(round("b", 6.0, [0.0; 2], 5.9));
    gap_is("pin in a bore", steps, ["0.03", "0.04", "0"], 0.05);

    let teeth = gear(2.0, 20, 0.05);
    for (far, rise) in [
        ("44.001", "0"),
        ("50", "0"),
        ("60", "0"),
        ("60", "20.001"),
        ("60", "25"),
    ] {
        let mut steps = prism("a", 20.0, &teeth, &[]).to_vec();
        steps.extend(prism("b", 20.0, &teeth, &[]));
        let to = [far.parse().unwrap(), 0.0];
        let flat = gap([&teeth, &teeth], [(0.0, [0.0; 2]), (0.0, to)]);
        let up = (rise.parse::<f64>().unwrap() - 20.0).max(0.0);
        let name = format!("gears {far} apart, {rise} up");
        gap_is(&name, steps, [far, "0", rise], flat.hypot(up));
    }

    let (centre, radius) = ([21.0, 21.0], 4.0);
    let rim = [
        arc(centre, [25.0, 21.0], [17.0, 21.0], false),
        arc(centre, [17.0, 21.0], [25.0, 21.0], false),
    ];
    let flat = gap([&teeth, &rim], [(0.0, [0.0; 2]); 2]);
    for rims in [
        json!({"id":"b","op":"chamfer","body":"boss","edges":"all","distance":1.0}),
        json!({"id":"b","op":"fillet","body":"boss","edges":"all","radius":1.0}),
    ] {
        let name = format!("boss with a {}", rims["op"]);
        let mut steps = prism("a", 20.0, &teeth, &[]).to_vec();
        steps.extend(round("boss", 20.0, centre, radius));
        steps.push(rims);
        gap_is(&name, steps, still, flat);
    }
}

/// Bows that meet at one line: outside each other, and one inside the other.
#[test]
fn walls_that_touch_do_not_cross() {
    let bow = [[-20.0, 0.0], [-9.0, 18.0], [9.0, 18.0], [20.0, 0.0]];
    let low = [spline(bow), line([20.0, 0.0], [-20.0, 0.0])];
    let above = [
        spline(bow.map(|p| [p[0], 27.0 - p[1]])),
        line([20.0, 27.0], [-20.0, 27.0]),
    ];
    let tight = [
        spline([[-6.0, 6.0], [-2.0, 16.0], [2.0, 16.0], [6.0, 6.0]]),
        line([6.0, 6.0], [-6.0, 6.0]),
    ];
    let made = |kind: &str, tool: &[Value]| {
        let mut steps = prism("a", 6.0, &low, &[]).to_vec();
        steps.extend(prism("b", 4.0, tool, &[]));
        steps.push(combined(kind, "a", "b"));
        part(steps, "made")
    };
    let both = build("outside union", &made("union", &above));
    assert_eq!(both.built.model.body(both.built.result).lumps.len(), 2);
    let expected = 6.0 * area(&low) + 4.0 * area(&above);
    close(
        "outside union",
        volume("outside union", &both),
        expected,
        1e-4,
    );
    exchange("outside union", &both, false);
    let inner = build("inside intersect", &made("intersect", &tight));
    let expected = 4.0 * area(&tight);
    close(
        "inside intersect",
        volume("inside intersect", &inner),
        expected,
        1e-4,
    );
    // What is left would touch itself along the line.
    let recipe = catallax_app::soliddraft::convert(&made("subtract", &tight))
        .unwrap()
        .recipe;
    let error = evaluate(&recipe, &mut Decider::default()).unwrap_err();
    assert!(
        format!("{error:?}").contains("boolean.self-touching-shell"),
        "{error:?}"
    );
}

#[test]
fn a_split_and_an_imprint_follow_crossing_walls() {
    let mut draw = Draw(1003);
    let a = draw.outline(8.0, 12.0);
    let angle = draw.between(0.0, 2.0 * PI);
    let to = [draw.between(-9.0, 9.0), draw.between(-9.0, 9.0)];
    let b = moved(&draw.outline(6.0, 11.0), angle, to);
    let mut steps = prism("a", 6.0, &a, &[]).to_vec();
    steps.extend(prism("b", 4.0, &b, &[]));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b"))
        .unwrap()
        .recipe;
    let built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let [target, tool] =
        ["a", "b"].map(|name| built.bodies[&StepId::new(name.to_string()).unwrap()]);
    let mut model = built.model;
    let common = 4.0 * common_area(&chords(&a, 1024), &chords(&b, 1024));
    let whole = 6.0 * area(&a);
    let of = |model: &catallax_topology::Model, body| {
        catallax_measure::volume(model, body, &Accuracy::default(), &mut Decider::default())
            .unwrap()
            .value
            .lo
            .to_f64_nearest()
    };
    let (split, _) = with_operation_budget(WORK, || {
        catallax_boolean::split_body(&mut model, target, tool, &mut Decider::default())
    });
    let split = split.unwrap();
    close("inside", of(&model, split.inside), common, 1e-3);
    close("outside", of(&model, split.outside), whole - common, 1e-3);
    let (cut, _) = with_operation_budget(WORK, || {
        catallax_boolean::imprint_body(&mut model, target, tool, &mut Decider::default())
    });
    let cut = cut.unwrap().body;
    assert!(model.check(cut).is_empty());
    assert!(model.faces_of_body(cut).len() > model.faces_of_body(target).len());
    close("imprinted", of(&model, cut), whole, 1e-3);
}

#[test]
fn mirrored_and_random_spline_prisms_match_an_independent_area() {
    // Two bows that mirror one another cross at two mirrored places.
    let bow = [[-20.0, 0.0], [-9.0, 18.0], [9.0, 18.0], [20.0, 0.0]];
    let low = [spline(bow), line([20.0, 0.0], [-20.0, 0.0])];
    let high = [
        spline(bow.map(|p| [p[0], 20.0 - p[1]])),
        line([20.0, 20.0], [-20.0, 20.0]),
    ];
    all_three("mirrored bows", (&low, 6.0), (&high, 4.0));
    // Seeds 4 and 9 cross spline walls at roots with no plain coordinate.
    for seed in [0, 4, 9_u64] {
        let mut draw = Draw(seed);
        let a = draw.outline(8.0, 12.0);
        let angle = draw.between(0.0, 2.0 * PI);
        let b = moved(
            &draw.outline(6.0, 11.0),
            angle,
            [draw.between(-9.0, 9.0), draw.between(-9.0, 9.0)],
        );
        all_three(&format!("seed {seed}"), (&a, 6.0), (&b, 4.0));
    }
}

/// A meshing pair turned together, by angles with roots in them and into a
/// general position in space, answers as it does upright.
#[test]
fn a_gear_pair_turned_together_answers_as_upright() {
    let mut gears = Gears::new();
    let zero = || RPoint3::new(Rational::zero(), Rational::zero(), Rational::zero());
    let up = RVector3::new(Rational::zero(), Rational::zero(), Rational::one());
    let whole = Rational::from_i64;
    let turn = |degrees: i64| {
        Isometry::around_axis(&zero(), &up, &whole(degrees), &mut Decider::default()).unwrap()
    };
    let space = Isometry::from(&Pose::from_rational(
        Rotation::from_quaternion(whole(5), whole(2), whole(-1), whole(3)).unwrap(),
        RVector3::new(whole(7), whole(-4), whole(11)),
    ));
    for (slip, clear) in [(0.0, true), (0.004, false)] {
        let (bodies, moves) = gears.placed(0.3, slip, 20);
        let common = 20.0 * gears.common_area(moves);
        for (name, map) in [
            ("30", turn(30)),
            ("45", turn(45)),
            ("in space", space.clone()),
        ] {
            let there = bodies
                .map(|body| transformed_body(&mut gears.built.model, body, &map, Clone::clone));
            let name = format!("turned {name}, slip {slip}");
            match gears.relation(&name, there) {
                BodyRelation::Clear { gap: found } => {
                    assert!(clear, "{name}");
                    let real = gap(gears.outlines.each_ref().map(Vec::as_slice), moves);
                    close(&name, found.lo.to_f64_nearest(), real, 1e-6);
                    close(&name, found.hi.to_f64_nearest(), real, 1e-6);
                }
                BodyRelation::Clash { overlap } => {
                    assert!(!clear, "{name}");
                    close(&name, overlap.lo.to_f64_nearest(), common, 1e-4);
                }
                BodyRelation::Contact => panic!("{name}: contact"),
            }
        }
    }
}

/// A spline prism and its own copy, turned by angles with roots in them, cross
/// in the area that chords give, within the allowance that the app gives a
/// request.
#[test]
fn walls_turned_by_angles_with_roots_cross() {
    let mut draw = Draw(4711);
    for degrees in [15, 30, 45] {
        for bent in [false, true] {
            let outline = if bent {
                vec![
                    spline([[-6.0, -4.0], [-3.0, -9.0], [4.0, -8.0], [7.0, -3.0]]),
                    spline([[7.0, -3.0], [10.0, 2.0], [6.0, 7.0], [1.0, 6.0]]),
                    spline([[1.0, 6.0], [-5.0, 8.0], [-9.0, 2.0], [-6.0, -4.0]]),
                ]
            } else {
                draw.outline(8.0, 12.0)
            };
            let steps = prism("a", 6.0, &outline, &[]).to_vec();
            let recipe = catallax_app::soliddraft::convert(&part(steps, "a"))
                .unwrap()
                .recipe;
            let mut built = evaluate(&recipe, &mut Decider::default()).unwrap();
            let zero = Rational::zero;
            let map = Isometry::around_axis(
                &RPoint3::new(zero(), zero(), zero()),
                &RVector3::new(zero(), zero(), Rational::one()),
                &Rational::from_i64(degrees),
                &mut Decider::default(),
            )
            .unwrap();
            let other = transformed_body(&mut built.model, built.result, &map, Clone::clone);
            let turned = moved(&outline, (degrees as f64).to_radians(), [0.0; 2]);
            let expected = 6.0
                * finer([512, 1024], |n| {
                    common_area(&chords(&outline, n), &chords(&turned, n))
                });
            let name = format!("{degrees}, all splines {bent}");
            if degrees == 15 && !bent {
                // Two square roots in the turn and arcs beside the splines are
                // too much for the exact volume. That the two clash is still
                // proved.
                let (answer, _) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
                    body_relation(
                        &built.model,
                        built.result,
                        other,
                        &Accuracy::default(),
                        &mut Decider::default(),
                    )
                });
                let found = answer.unwrap_or_else(|error| panic!("{name}: {error:?}"));
                let BodyRelation::Clash { overlap } = found.value else {
                    panic!("{name}: {:?}", found.value);
                };
                assert!(overlap.lo.to_f64_nearest() > 0.0, "{name}");
                assert!(overlap.lo.to_f64_nearest() <= expected, "{name}");
                assert!(overlap.hi.to_f64_nearest() >= expected, "{name}");
                continue;
            }
            let start = std::time::Instant::now();
            let (answer, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
                catallax_app::queries::overlap_volume(
                    &built.model,
                    built.result,
                    other,
                    &Accuracy::default(),
                    &mut Decider::default(),
                )
            });
            eprintln!("{name}: answered in {:?}, {work:?}", start.elapsed());
            let found = answer
                .unwrap_or_else(|error| panic!("{name}: {error:?}"))
                .value;
            close(&name, found.lo.to_f64_nearest(), expected, 1e-4);
        }
    }
}

/// Two plates that share a curved side, and two stacked on one outline, touch.
/// No search of distances proves a gap of zero; the places where they meet do.
#[test]
fn spline_walls_that_fit_touch() {
    let bow = [[10.0, -10.0], [13.0, -4.0], [13.0, 4.0], [10.0, 10.0]];
    let back = [bow[3], bow[2], bow[1], bow[0]];
    let left = [
        line([-10.0, -10.0], bow[0]),
        spline(bow),
        line(bow[3], [-10.0, 10.0]),
        line([-10.0, 10.0], [-10.0, -10.0]),
    ];
    let right = [
        spline(back),
        line(bow[0], [30.0, -10.0]),
        line([30.0, -10.0], [30.0, 10.0]),
        line([30.0, 10.0], bow[3]),
    ];
    let mut steps = prism("a", 6.0, &left, &[]).to_vec();
    steps.extend(prism("b", 9.0, &right, &[]));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b"))
        .unwrap()
        .recipe;
    let mut built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let [a, b] = ["a", "b"].map(|name| built.bodies[&StepId::new(name.to_string()).unwrap()]);
    for (name, other, by, want) in [
        ("side by side", b, ["0", "0", "0"], "contact"),
        ("side by side, higher", b, ["0", "0", "2"], "contact"),
        ("stacked", a, ["0", "0", "6"], "contact"),
        ("moved apart", b, ["1/2", "0", "0"], "clear"),
        ("moved in", b, ["-1/2", "0", "0"], "clash"),
        ("stacked too low", a, ["0", "0", "5"], "clash"),
    ] {
        let [x, y, z] = by.map(|v| Rational::parse(v).unwrap());
        let map = Isometry::translation(RVector3::new(x, y, z));
        let other = transformed_body(&mut built.model, other, &map, Clone::clone);
        let (answer, work) = with_operation_budget(WORK, || {
            body_relation(
                &built.model,
                a,
                other,
                &Accuracy::default(),
                &mut Decider::default(),
            )
        });
        let found = match answer.unwrap_or_else(|e| panic!("{name}: {e}")).value {
            BodyRelation::Contact => "contact",
            BodyRelation::Clear { .. } => "clear",
            BodyRelation::Clash { .. } => "clash",
        };
        eprintln!("{name}: {found}, {work:?}");
        assert_eq!(found, want, "{name}");
    }
}
