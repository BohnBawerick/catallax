//! Gaps between parts in any position: gears stacked, on tilted and on crossed
//! shafts, and turned by angles with roots in them. Every gap is compared with
//! distances sampled on formulas that share nothing with the kernel.

mod spline_parts;

use catallax_app::queries::{BodyRelation, body_relation};
use catallax_features::evaluate;
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation, Vector3};
use catallax_topology::{BodyId, Model, sphere, transformed_body};
use serde_json::{Value, json};
use spline_parts::*;

type V = [f64; 3];
/// A face as a map of the unit square.
type Face = Box<dyn Fn(f64, f64) -> V>;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

/// The walls and caps of an upright part whose outline can be seen whole from
/// the origin.
fn upright(outline: &[Value], height: f64) -> Vec<Face> {
    let mut faces: Vec<Face> = Vec::new();
    for segment in outline {
        let own = segment.clone();
        faces.push(Box::new(move |u, v| {
            let p = place(&own, u).0;
            [p[0], p[1], height * v]
        }));
        for z in [0.0, height] {
            let own = segment.clone();
            faces.push(Box::new(move |u, v| {
                let p = place(&own, u).0;
                [p[0] * v, p[1] * v, z]
            }));
        }
    }
    faces
}

fn moved(faces: Vec<Face>, matrix: [V; 3], to: V) -> Vec<Face> {
    faces
        .into_iter()
        .map(|face| -> Face {
            Box::new(move |u, v| {
                let p = face(u, v);
                std::array::from_fn(|i| (0..3).map(|k| matrix[i][k] * p[k]).sum::<f64>() + to[i])
            })
        })
        .collect()
}

fn far(p: V, q: V) -> f64 {
    ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt()
}

/// The least distance of two sets of faces: a grid on every face, then ever
/// finer steps from the nearest places of the nearest pairs of faces.
fn sampled(a: &[Face], b: &[Face]) -> f64 {
    const N: usize = 8;
    type Places = Vec<([f64; 2], V)>;
    let grid = |faces: &[Face]| -> Vec<(Places, [V; 2])> {
        let mut out = Vec::new();
        for face in faces {
            let mut places = Vec::new();
            for i in 0..=N {
                for j in 0..=N {
                    let at = [i as f64 / N as f64, j as f64 / N as f64];
                    places.push((at, face(at[0], at[1])));
                }
            }
            let ends = [f64::min, f64::max].map(|pick: fn(f64, f64) -> f64| {
                [0, 1, 2].map(|k| places.iter().map(|p| p.1[k]).reduce(pick).unwrap())
            });
            out.push((places, ends));
        }
        out
    };
    let (ga, gb) = (grid(a), grid(b));
    let boxes = |p: &[V; 2], q: &[V; 2]| {
        let gap = |k: usize| (q[0][k] - p[1][k]).max(p[0][k] - q[1][k]).max(0.0);
        (gap(0).powi(2) + gap(1).powi(2) + gap(2).powi(2)).sqrt()
    };
    let mut order: Vec<(f64, usize, usize)> = Vec::new();
    for (i, p) in ga.iter().enumerate() {
        for (j, q) in gb.iter().enumerate() {
            order.push((boxes(&p.1, &q.1), i, j));
        }
    }
    order.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut least = f64::INFINITY;
    let mut near: Vec<(f64, usize, usize, [f64; 4])> = Vec::new();
    for (apart, i, j) in order {
        // A face bends past the box of its grid by less than this.
        if apart > least + 0.2 {
            break;
        }
        let mut best = (f64::INFINITY, [0.0; 4]);
        for p in &ga[i].0 {
            for q in &gb[j].0 {
                let d = far(p.1, q.1);
                if d < best.0 {
                    best = (d, [p.0[0], p.0[1], q.0[0], q.0[1]]);
                }
            }
        }
        least = least.min(best.0);
        near.push((best.0, i, j, best.1));
    }
    near.sort_by(|x, y| x.0.total_cmp(&y.0));
    let mut best = least;
    for (mut d, i, j, mut x) in near.into_iter().take(40) {
        let value = |x: [f64; 4]| far(a[i](x[0], x[1]), b[j](x[2], x[3]));
        let mut step = 1.0 / N as f64;
        while step > 1e-10 {
            let from = x;
            let before = d;
            for k in 0..5_usize.pow(4) {
                let mut y = from;
                for (axis, value) in y.iter_mut().enumerate() {
                    let by = (k / 5_usize.pow(axis as u32)) % 5;
                    *value = (*value + step * (by as f64 - 2.0) / 2.0).clamp(0.0, 1.0);
                }
                let e = value(y);
                if e < d {
                    (d, x) = (e, y);
                }
            }
            if d >= before {
                step /= 3.0;
            }
        }
        best = best.min(d);
    }
    best
}

/// Relates two equal upright parts, the second moved, and checks the gap.
fn gap_is(name: &str, outline: &[Value], height: f64, map: &Isometry) {
    let mut steps = prism("a", height, outline, &[]).to_vec();
    steps.extend(prism("b", height, outline, &[]));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b"))
        .unwrap()
        .recipe;
    let mut built = evaluate(&recipe, &mut Decider::default()).unwrap();
    let [a, b] = ["a", "b"].map(|name| built.bodies[&StepId::new(name.to_string()).unwrap()]);
    let b = transformed_body(&mut built.model, b, map, Clone::clone);
    let column = |k: usize| {
        let unit = [0, 1, 2].map(|i| Rational::from_i64(i64::from(i == k)));
        let v = map.apply_vector(
            &RVector3::new(unit[0].clone(), unit[1].clone(), unit[2].clone()).to_real(),
        );
        [v.x.to_f64(), v.y.to_f64(), v.z.to_f64()]
    };
    let columns = [column(0), column(1), column(2)];
    let matrix = [0, 1, 2].map(|i| [0, 1, 2].map(|k| columns[k][i]));
    let to = &map.translation;
    let to = [to.x.to_f64(), to.y.to_f64(), to.z.to_f64()];
    let expected = sampled(
        &upright(outline, height),
        &moved(upright(outline, height), matrix, to),
    );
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
        .unwrap_or_else(|error| panic!("{name}: {error:?}, sampled {expected}"))
        .value;
    let BodyRelation::Clear { gap } = value else {
        panic!("{name}: {value:?}, sampled {expected}");
    };
    let (lo, hi) = (gap.lo.to_f64_nearest(), gap.hi.to_f64_nearest());
    eprintln!("{name}: {lo} to {hi}, sampled {expected}");
    assert!(lo <= expected + 1e-11, "{name}: {lo} is above {expected}");
    close(name, lo, expected, 1e-7);
    close(name, hi, expected, 1e-7);
}

fn posed(turn: [&str; 4], to: [&str; 3]) -> Isometry {
    let [w, x, y, z] = turn.map(q);
    let [a, b, c] = to.map(q);
    Isometry::from(&Pose::from_rational(
        Rotation::from_quaternion(w, x, y, z).unwrap(),
        RVector3::new(a, b, c),
    ))
}

fn turned(axis: [i64; 3], degrees: &str, to: [&str; 3]) -> Isometry {
    let [x, y, z] = axis.map(Rational::from_i64);
    let zero = Rational::zero;
    let mut map = Isometry::around_axis(
        &RPoint3::new(zero(), zero(), zero()),
        &RVector3::new(x, y, z),
        &q(degrees),
        &mut Decider::default(),
    )
    .unwrap();
    let [a, b, c] = to.map(q);
    map.translation = map
        .translation
        .plus(&Vector3::new(a.into(), b.into(), c.into()));
    map
}

#[test]
fn gears_in_any_position_keep_their_gap() {
    let teeth = gear(2.0, 20, 0.05);
    let still = ["1", "0", "0", "0"];
    for (name, map) in [
        ("a thousandth above", posed(still, ["0", "0", "20.001"])),
        (
            "above and turned",
            posed(["8", "0", "0", "1"], ["1.5", "-2", "20.3"]),
        ),
        (
            "tilted shafts",
            posed(["6", "1", "0", "0"], ["70", "0", "3"]),
        ),
        (
            "tilted shafts, close",
            posed(["12", "1", "1", "0"], ["48", "3", "-2"]),
        ),
        (
            "crossed shafts",
            posed(["1", "1", "0", "0"], ["47", "20", "11"]),
        ),
        (
            "leaning over",
            posed(["5", "2", "1", "0"], ["3", "4", "52"]),
        ),
        (
            "side by side at 15 degrees",
            turned([0, 0, 1], "15", ["46", "1", "0"]),
        ),
        (
            "tilted by 30 degrees",
            turned([1, 1, 0], "30", ["55", "0", "8"]),
        ),
    ] {
        gap_is(name, &teeth, 20.0, &map);
    }
}

/// Blocks that share less than machine numbers can show are not clear, and the
/// same step the other way is.
#[test]
fn a_step_below_rounding_still_tells_clash_from_clear() {
    use catallax_topology::{Model, block};
    let size = || [q("10"), q("10"), q("10")];
    for (shift, clear) in [
        ("9.99999999999999999999", false),
        ("10.00000000000000000001", true),
    ] {
        let mut model = Model::new();
        let a = block(&mut model, size(), &Pose::identity()).unwrap();
        let to = Pose::from_rational(
            Rotation::identity(),
            RVector3::new(q(shift), Rational::from_i64(3), Rational::zero()),
        );
        let b = block(&mut model, size(), &to).unwrap();
        let answer = body_relation(&model, a, b, &Accuracy::default(), &mut Decider::default());
        match answer.unwrap().value {
            BodyRelation::Clear { gap } => assert!(clear && gap.lo == q("1e-20"), "{gap:?}"),
            BodyRelation::Clash { overlap } => assert!(!clear, "{overlap:?}"),
            BodyRelation::Contact => panic!("{shift}: contact"),
        }
    }
}

/// A solid of revolution: how to make it, which axis it turns about, and its
/// profile as a closed row of (radius, height).
struct Turned {
    name: &'static str,
    build: Box<dyn Fn() -> (Model, BodyId)>,
    axis: usize,
    profile: Vec<[f64; 2]>,
}

impl Turned {
    /// How far a place is from the solid's skin, and whether it is inside.
    fn judge(&self, p: V) -> (f64, bool) {
        let up = p[self.axis];
        let out = p[(self.axis + 1) % 3].hypot(p[(self.axis + 2) % 3]);
        let (mut least, mut inside) = (f64::INFINITY, false);
        for (i, a) in self.profile.iter().enumerate() {
            let b = &self.profile[(i + 1) % self.profile.len()];
            let way = [b[0] - a[0], b[1] - a[1]];
            let from = [out - a[0], up - a[1]];
            if (a[1] > up) != (b[1] > up) && out < a[0] + way[0] * (up - a[1]) / way[1] {
                inside = !inside;
            }
            // The part of the profile on the axis is no skin.
            if a[0].max(b[0]) < 1e-12 {
                continue;
            }
            let along = way[0] * from[0] + way[1] * from[1];
            let t = (along / (way[0].powi(2) + way[1].powi(2))).clamp(0.0, 1.0);
            least = least.min((from[0] - t * way[0]).hypot(from[1] - t * way[1]));
        }
        (least, inside)
    }
}

/// The first loop of a recipe's sketch as a row of places.
fn profile(recipe: &Value) -> Vec<[f64; 2]> {
    let at = |p: &Value| -> [f64; 2] {
        [0, 1].map(|k| {
            let (top, below) = {
                let text = p[k].as_str().unwrap();
                text.split_once('/').unwrap_or((text, "1"))
            };
            top.parse::<f64>().unwrap() / below.parse::<f64>().unwrap()
        })
    };
    let segments = recipe["steps"][0]["loops"][0].as_array().unwrap();
    let mut from = at(&segments.last().unwrap()["to"]);
    let mut out = Vec::new();
    for segment in segments {
        let to = at(&segment["to"]);
        let mut row = vec![from];
        if let Some(controls) = segment["controls"].as_array() {
            row.extend(controls.iter().map(&at));
            row.push(to);
            const N: usize = 20_000;
            for i in 0..N {
                let t = i as f64 / N as f64;
                let mut row = row.clone();
                while row.len() > 1 {
                    row = row
                        .windows(2)
                        .map(|w| [0, 1].map(|k| w[0][k] * (1.0 - t) + w[1][k] * t))
                        .collect();
                }
                out.push(row[0]);
            }
        } else {
            out.push(from);
        }
        from = to;
    }
    out
}

fn evaluated(recipe: &Value) -> (Model, BodyId) {
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let built = evaluate(&recipe, &mut Decider::default()).unwrap_or_else(|e| panic!("{e}"));
    (built.model, built.result)
}

/// A profile turned about the upright axis of its sketch.
fn revolved(name: &'static str, segments: Value) -> Turned {
    let recipe = json!({
        "format": "catallax-recipe/3",
        "name": "turned",
        "steps": [
            {
                "id": "profile",
                "op": "sketch",
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
                "loops": [segments]
            },
            {
                "id": "turned",
                "op": "revolve",
                "profile": "profile",
                "axis": {"point": ["0", "0", "0"], "direction": ["0", "1", "0"]},
                "angle": "360"
            }
        ],
        "result": "turned"
    });
    Turned {
        name,
        profile: profile(&recipe),
        build: Box::new(move || evaluated(&recipe)),
        axis: 1,
    }
}

/// Parts with places that have no edge, and some that have no normal: the tips
/// of cones, outside and in a cavity, the poles of domes, smooth and pointed,
/// and full turns of splines without a seam. A ball anywhere near them is clear
/// by the gap that a plain calculation in the profile's plane gives, and never
/// clear where it shares material.
#[test]
fn balls_beside_tips_poles_and_full_turns_are_told_right() {
    use catallax_topology::cone;
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    let vase = include_str!("../../catallax-features/tests/fixtures/bezier-revolution/vase.json");
    let vase: Value = serde_json::from_str(vase).unwrap();
    let open = include_str!(
        "../../catallax-features/tests/fixtures/revolved-shell/pointed-open-cone.json"
    );
    let open: Value = serde_json::from_str(open).unwrap();
    // The inner wall is 1/2 from the outer one, square to it.
    let long = 1.16_f64.sqrt();
    let upright = |base: &'static str, top: &'static str| {
        move || {
            let mut model = Model::new();
            let body = cone(&mut model, q(base), q(top), q("10"), &Pose::identity()).unwrap();
            (model, body)
        }
    };
    let solids = [
        Turned {
            name: "cone",
            build: Box::new(upright("4", "0")),
            axis: 2,
            profile: vec![[0.0, 0.0], [4.0, 0.0], [0.0, 10.0]],
        },
        revolved(
            "revolved cone",
            json!([
                line("base", ["4", "0"]),
                line("wall", ["0", "10"]),
                line("axis", ["0", "0"])
            ]),
        ),
        revolved(
            "cone on its tip under a rod",
            json!([
                line("wall", ["4", "6"]),
                line("step", ["2", "6"]),
                line("rod", ["2", "9"]),
                line("top", ["0", "9"]),
                line("axis", ["0", "0"])
            ]),
        ),
        revolved(
            "block with a drilled point",
            json!([
                line("base", ["8", "0"]),
                line("side", ["8", "12"]),
                line("top", ["3", "12"]),
                line("bore", ["3", "6"]),
                line("point", ["0", "4"]),
                line("axis", ["0", "0"])
            ]),
        ),
        Turned {
            name: "hollow cone",
            build: Box::new(move || evaluated(&open)),
            axis: 1,
            profile: vec![
                [4.0 - 0.5 * long, 0.0],
                [4.0, 0.0],
                [0.0, 10.0],
                [0.0, 10.0 - 0.5 * long / 0.4],
            ],
        },
        revolved(
            "pointed dome",
            json!([
                line("base", ["8", "0"]),
                {"kind": "bezier", "id": "wall", "controls": [["7", "3"], ["3", "4"]], "to": ["0", "6"]},
                line("axis", ["0", "0"])
            ]),
        ),
        revolved(
            "smooth dome",
            json!([
                line("base", ["8", "0"]),
                {"kind": "bezier", "id": "wall", "controls": [["7", "3"], ["3", "6"]], "to": ["0", "6"]},
                line("axis", ["0", "0"])
            ]),
        ),
        Turned {
            name: "vase",
            profile: profile(&vase),
            build: Box::new(move || evaluated(&vase)),
            axis: 1,
        },
    ];
    let mut state = 20_261_228_u64;
    let mut next = |count: i64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as i64 % count
    };
    let mut wrong = Vec::new();
    for solid in &solids {
        let (model, body) = (solid.build)();
        let reach = solid
            .profile
            .iter()
            .flatten()
            .fold(0.0_f64, |m, x| m.max(*x));
        let wide = (reach * 100.0) as i64;
        // Beside and beyond the tip, on the axis, and anywhere.
        let mut balls: Vec<([i64; 3], i64)> = Vec::new();
        for up in [-150, reach as i64 * 100 + 150, 520, 690] {
            balls.push(([0, 0, up], 50));
            balls.push(([13, -7, up], 50));
        }
        if solid.name.contains("cone") {
            balls.extend([
                ([800, 0, 500], 100),
                ([300, 0, 600], 50),
                ([800, 0, 500], 600),
                ([200, 0, 500], 50),
            ]);
        }
        if solid.name == "vase" {
            balls.extend([([2500, 0, 2000], 100), ([2200, 0, 3400], 100)]);
        }
        for _ in 0..24 {
            let p = [
                next(3 * wide) - 3 * wide / 2,
                next(3 * wide) - 3 * wide / 2,
                next(2 * wide) - wide / 2,
            ];
            balls.push((p, 20 + next(wide / 2)));
        }
        let (mut clear, mut clash) = (0, 0);
        for ([x, y, up], radius) in balls {
            // The solid's axis is the third direction of these numbers.
            let mut at = [0; 3];
            at[solid.axis] = up;
            at[(solid.axis + 1) % 3] = x;
            at[(solid.axis + 2) % 3] = y;
            let (far, inside) = solid.judge(at.map(|x| x as f64 / 100.0));
            let truth = if inside { -far } else { far } - radius as f64 / 100.0;
            if truth.abs() < 0.02 {
                continue;
            }
            let [x, y, z] = at.map(|x| Rational::from_ratio(x, 100).unwrap());
            let to = Pose::from_rational(Rotation::identity(), RVector3::new(x, y, z));
            let mut model = model.clone();
            let ball = sphere(&mut model, Rational::from_ratio(radius, 100).unwrap(), &to).unwrap();
            let (answer, _) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
                body_relation(
                    &model,
                    body,
                    ball,
                    &Accuracy::default(),
                    &mut Decider::default(),
                )
            });
            let name = format!("{}: ball {radius} at {at:?}, truth {truth}", solid.name);
            match answer.map(|answer| answer.value) {
                Ok(BodyRelation::Clear { gap }) => {
                    clear += 1;
                    let [lo, hi] = [&gap.lo, &gap.hi].map(Rational::to_f64_nearest);
                    if truth < 0.0 || (lo - truth).abs() > 1e-6 || (hi - truth).abs() > 1e-6 {
                        wrong.push(format!("{name}: clear by {lo} to {hi}"));
                    }
                }
                Ok(BodyRelation::Clash { .. }) => {
                    clash += 1;
                    if truth > 0.0 {
                        wrong.push(format!("{name}: clash"));
                    }
                }
                Ok(BodyRelation::Contact) => wrong.push(format!("{name}: contact")),
                Err(error) => {
                    // The exact overlap of a large ball and a round wall can use up
                    // the allowance. That says nothing false.
                    if truth > 0.0 {
                        wrong.push(format!("{name}: {:?}", error.refusal));
                    }
                }
            }
        }
        eprintln!("{}: {clear} clear, {clash} clash", solid.name);
        assert!(clear > 8, "{}: only {clear} balls are clear", solid.name);
        assert!(
            clash > 0 || solid.profile.len() > 1000,
            "{}: no clash",
            solid.name
        );
    }
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// Two full turns of a spline side by side are apart by the way between their
/// axes less twice the greatest radius.
#[test]
fn two_vases_side_by_side_have_a_gap() {
    let vase = include_str!("../../catallax-features/tests/fixtures/bezier-revolution/vase.json");
    let vase: Value = serde_json::from_str(vase).unwrap();
    let wide = profile(&vase).iter().fold(0.0_f64, |m, p| m.max(p[0]));
    let (mut model, body) = evaluated(&vase);
    let zero = Rational::zero;
    let there = Isometry::translation(RVector3::new(q("50"), zero(), zero()));
    let copy = transformed_body(&mut model, body, &there, Clone::clone);
    let accuracy = Accuracy::default();
    let dec = &mut Decider::default();
    let gap = catallax_measure::solid_gap(&model, body, copy, &accuracy, dec);
    let gap = gap.unwrap().value;
    for end in [&gap.lo, &gap.hi] {
        let end = end.to_f64_nearest();
        assert!((end - (50.0 - 2.0 * wide)).abs() < 1e-6, "{end} for {wide}");
    }
}

/// Upright prisms on round numbers, beside and above each other. Their corners
/// and edges line up, cross at halves and touch in plan, where rounding is most
/// likely to put a place on the wrong side of an edge. The gap follows exactly
/// from the way between their outlines and between their heights.
#[test]
fn prisms_on_round_numbers_have_the_gap_of_their_outlines() {
    type P = [f64; 2];
    let shapes: [&[[i64; 2]]; 5] = [
        &[[-2, -2], [2, -2], [0, 2]],
        &[[0, 0], [8, 0], [8, 4], [4, 4], [4, 8], [0, 8]],
        &[[-3, -2], [3, -2], [3, 2], [-3, 2]],
        &[[0, 0], [6, 2], [8, 8], [2, 6]],
        &[
            [0, 0],
            [8, 0],
            [8, 8],
            [6, 8],
            [6, 2],
            [2, 2],
            [2, 8],
            [0, 8],
        ],
    ];
    let build = |own: usize, shape: &[[i64; 2]], height: i64| -> Vec<Value> {
        let segments: Vec<Value> = (0..shape.len())
            .map(|i| {
                let to = shape[(i + 1) % shape.len()].map(|x| format!("{x}/2"));
                json!({"kind": "line", "id": format!("s{i}"), "to": to})
            })
            .collect();
        let profile = format!("profile{own}");
        vec![
            json!({
                "id": profile.clone(),
                "op": "sketch",
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
                "loops": [segments]
            }),
            json!({
                "id": format!("body{own}"),
                "op": "extrude",
                "profile": profile,
                "distance": format!("{height}/2")
            }),
        ]
    };
    let way = |p: P, a: P, b: P| {
        let along = [b[0] - a[0], b[1] - a[1]];
        let from = [p[0] - a[0], p[1] - a[1]];
        let t = (along[0] * from[0] + along[1] * from[1]) / (along[0].powi(2) + along[1].powi(2));
        let t = t.clamp(0.0, 1.0);
        (from[0] - t * along[0]).hypot(from[1] - t * along[1])
    };
    let side = |a: P, b: P, p: P| (b[0] - a[0]) * (p[1] - a[1]) - (b[1] - a[1]) * (p[0] - a[0]);
    let within = |p: P, row: &[P]| {
        (0..row.len()).fold(false, |inside, i| {
            let (a, b) = (row[i], row[(i + 1) % row.len()]);
            let over = (a[1] > p[1]) != (b[1] > p[1])
                && p[0] < a[0] + (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]);
            inside != over
        })
    };
    let plan = |a: &[P], b: &[P]| {
        if within(a[0], b) || within(b[0], a) {
            return 0.0;
        }
        let mut least = f64::INFINITY;
        for i in 0..a.len() {
            for j in 0..b.len() {
                let (p, q) = (a[i], a[(i + 1) % a.len()]);
                let (r, s) = (b[j], b[(j + 1) % b.len()]);
                if side(p, q, r) * side(p, q, s) < 0.0 && side(r, s, p) * side(r, s, q) < 0.0 {
                    return 0.0;
                }
                least = least
                    .min(way(p, r, s))
                    .min(way(q, r, s))
                    .min(way(r, p, q))
                    .min(way(s, p, q));
            }
        }
        least
    };
    let mut state = 20_261_229_u64;
    let mut next = |count: i64| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as i64 % count
    };
    let mut wrong = Vec::new();
    let mut clear = 0;
    for case in 0..240 {
        let kinds = [next(5) as usize, next(5) as usize];
        let heights = [1 + next(4), 1 + next(4)];
        // In units of 1/64: whole halves, and one step beside them.
        let mut to = [next(17) - 8, next(17) - 8, next(12) - 5].map(|x| 32 * x);
        for x in &mut to {
            *x += next(3) - 1;
        }
        let map = Isometry::translation(RVector3::new(
            Rational::from_ratio(to[0], 64).unwrap(),
            Rational::from_ratio(to[1], 64).unwrap(),
            Rational::from_ratio(to[2], 64).unwrap(),
        ));
        let mut steps = build(0, shapes[kinds[0]], heights[0]);
        steps.extend(build(1, shapes[kinds[1]], heights[1]));
        let recipe = json!({
            "format": "catallax-recipe/3",
            "name": "prisms",
            "steps": steps,
            "result": "body0"
        });
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let built = evaluate(&recipe, &mut Decider::default()).unwrap();
        let [first, second] = ["body0", "body1"].map(|id| built.bodies[&StepId::new(id).unwrap()]);
        let mut model = built.model;
        let moved = transformed_body(&mut model, second, &map, Clone::clone);
        let shift = to.map(|x| x as f64 / 64.0);
        let row = |k: usize, by: P| -> Vec<P> {
            shapes[k]
                .iter()
                .map(|p| [p[0] as f64 / 2.0 + by[0], p[1] as f64 / 2.0 + by[1]])
                .collect()
        };
        let flat = plan(
            &row(kinds[0], [0.0; 2]),
            &row(kinds[1], [shift[0], shift[1]]),
        );
        let tall = heights.map(|h| h as f64 / 2.0);
        let up = (shift[2] - tall[0]).max(-shift[2] - tall[1]).max(0.0);
        let truth = flat.hypot(up);
        let answer = body_relation(
            &model,
            first,
            moved,
            &Accuracy::default(),
            &mut Decider::default(),
        );
        let name = format!("{case}: {kinds:?} high {heights:?} at {to:?}, truth {truth}");
        match answer.map(|answer| answer.value) {
            Ok(BodyRelation::Clear { gap }) => {
                clear += 1;
                let ends = [&gap.lo, &gap.hi].map(Rational::to_f64_nearest);
                if ends.iter().any(|x| (x - truth).abs() > 1e-9) {
                    wrong.push(format!("{name}: {ends:?}"));
                }
            }
            other if truth > 1e-9 => wrong.push(format!("{name}: {other:?}")),
            _ => (),
        }
    }
    assert!(clear > 100, "only {clear} pairs are clear");
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// Two lofts whose faces cannot be told from the rest of their patches. Their
/// edges and caps still give the gap an upper end, and it may not be lost to
/// pairs of those faces, which can give none.
#[test]
fn faces_that_give_no_upper_end_do_not_use_up_the_search() {
    let loft = include_str!("../../catallax-features/tests/fixtures/m10-smooth-loft.json");
    let loft: Value = serde_json::from_str(loft).unwrap();
    let (mut model, body) = evaluated(&loft);
    let accuracy = Accuracy::default();
    let bounds = catallax_measure::bounding_box(&model, body, &accuracy, &mut Decider::default());
    let bounds = bounds.unwrap().value.unwrap();
    let wide = &(&bounds.max[0] - &bounds.min[0]) + &Rational::one();
    let zero = Rational::zero;
    let there = Isometry::translation(RVector3::new(wide, zero(), zero()));
    let copy = transformed_body(&mut model, body, &there, Clone::clone);
    let gap = catallax_measure::solid_gap(&model, body, copy, &accuracy, &mut Decider::default());
    let gap = gap.unwrap().value;
    let [lo, hi] = [&gap.lo, &gap.hi].map(Rational::to_f64_nearest);
    eprintln!("lofts one apart: {lo} to {hi}");
    assert!(
        lo > 0.0 && lo <= 1.0 + 1e-6 && hi >= 1.0 - 1e-6 && hi < 40.0,
        "{lo} to {hi}"
    );
}
