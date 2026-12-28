//! Solids that touch are in contact, however they are turned and whatever the
//! rest of them looks like. Each arrangement is asked where it touches, a
//! little apart and a little too deep, so a touch is never read as either and
//! an overlap somewhere else is still found.
use catallax_app::queries::{
    BodyRelation, CONTACT_WITHIN, body_relation, body_relation_within, contact_faces,
    contact_tolerance,
};
use catallax_boolean::{BoolOp, SUB_TOLERANCE_MERGE, boolean};
use catallax_features::{Built, evaluate};
use catallax_measure::Accuracy;
use catallax_numbers::{BoundKind, Decider, Mark, MarkLog, Rational, Real, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{
    BSplineSurface, Isometry, Plane, Pose, RPoint3, RVector3, RationalPatch, Rotation,
    SplineSupport, Surface,
};
use catallax_topology::{
    BodyId, Loop, Lump, Model, Sense, Shell, Tolerance, block, cone, cylinder, sphere,
    substituted_body, torus, transformed_body,
};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

mod spline_parts;

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

fn at(to: [&str; 3]) -> Pose {
    turned([1, 0, 0, 0], to)
}

fn turned(quaternion: [i64; 4], to: [&str; 3]) -> Pose {
    let [w, x, y, z] = quaternion.map(Rational::from_i64);
    Pose::from_rational(
        Rotation::from_quaternion(w, x, y, z).unwrap(),
        RVector3::new(q(to[0]), q(to[1]), q(to[2])),
    )
}

fn turn(point: [&str; 3], axis: [&str; 3], degrees: &str) -> Isometry {
    Isometry::around_axis(
        &RPoint3::new(q(point[0]), q(point[1]), q(point[2])),
        &RVector3::new(q(axis[0]), q(axis[1]), q(axis[2])),
        &q(degrees),
        &mut Decider::default(),
    )
    .unwrap()
}

fn slide(by: [&str; 3]) -> Isometry {
    Isometry::translation(RVector3::new(q(by[0]), q(by[1]), q(by[2])))
}

fn join(model: &mut Model, a: BodyId, b: BodyId) -> BodyId {
    combine(model, a, b, BoolOp::Unite)
}

fn cut(model: &mut Model, a: BodyId, b: BodyId) -> BodyId {
    combine(model, a, b, BoolOp::Subtract)
}

fn combine(model: &mut Model, a: BodyId, b: BodyId, op: BoolOp) -> BodyId {
    boolean(model, a, b, op, &mut Decider::default())
        .unwrap_or_else(|e| panic!("{}", e.refusal))
        .body
}

fn plate(model: &mut Model) -> BodyId {
    block(model, ["60", "60", "20"].map(q), &at(["-30", "-30", "-20"])).unwrap()
}

/// A plate with its top at z = 0 and a hole of a radius and depth from there.
fn bored(model: &mut Model, radius: &str, depth: &str) -> BodyId {
    let body = plate(model);
    let from = format!("-{depth}");
    let tool = cylinder(model, q(radius), q(depth), &at(["0", "0", &from])).unwrap();
    cut(model, body, tool)
}

/// A pin that reaches `length` below z = 0 from a head of radius 15 on it.
fn headed(model: &mut Model, radius: &str, length: &str) -> BodyId {
    let head = cylinder(model, q("15"), q("5"), &at(["0", "0", "0"])).unwrap();
    let from = format!("-{length}");
    let pin = cylinder(model, q(radius), q(length), &at(["0", "0", &from])).unwrap();
    join(model, head, pin)
}

fn plate_with_pocket(m: &mut Model) -> BodyId {
    let body = plate(m);
    let tool = block(m, ["40", "30", "10"].map(q), &at(["-20", "-15", "-10"])).unwrap();
    cut(m, body, tool)
}

fn lid_with_spigot(m: &mut Model) -> BodyId {
    let lid = block(m, ["60", "60", "4"].map(q), &at(["-30", "-30", "0"])).unwrap();
    let spigot = block(m, ["40", "30", "3"].map(q), &at(["-20", "-15", "-3"])).unwrap();
    join(m, lid, spigot)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Want {
    Touch,
    Apart,
    Overlap,
}
use Want::{Apart, Overlap, Touch};

type Pair = Box<dyn Fn(&mut Model) -> [BodyId; 2]>;
type Place = ([&'static str; 3], Want);
type Arrangement = (&'static str, Pair, Vec<Place>);

/// Two solids, then places of the second one and what they come to there.
fn arrangements() -> Vec<Arrangement> {
    let up = ["0", "0", "1/1000"];
    let down = ["0", "0", "-1/1000"];
    let rest = ["0", "0", "0"];
    let mut all: Vec<Arrangement> = Vec::new();
    all.push((
        "a headed pin in a hole of its size",
        Box::new(|m| [bored(m, "10", "20"), headed(m, "10", "30")]),
        vec![
            (rest, Touch),
            (["1/1000", "0", "0"], Overlap),
            (down, Overlap),
        ],
    ));
    all.push((
        "a headed pin in a wider hole",
        Box::new(|m| [bored(m, "11", "20"), headed(m, "10", "30")]),
        vec![
            (rest, Touch),
            (up, Apart),
            (["1", "0", "0"], Touch),
            (["2", "0", "0"], Overlap),
        ],
    ));
    all.push((
        "a headed pin as long as its blind hole",
        Box::new(|m| [bored(m, "10", "12"), headed(m, "10", "12")]),
        vec![(rest, Touch), (up, Touch), (down, Overlap)],
    ));
    all.push((
        "a headed pin too long for its blind hole",
        Box::new(|m| [bored(m, "11", "12"), headed(m, "10", "13")]),
        vec![(rest, Overlap), (["0", "0", "1"], Touch)],
    ));
    all.push((
        "a countersunk screw",
        Box::new(|m| {
            let screw = |m: &mut Model| {
                let head = cone(m, q("5"), q("10"), q("5"), &at(["0", "0", "-5"])).unwrap();
                let pin = cylinder(m, q("5"), q("20"), &at(["0", "0", "-25"])).unwrap();
                join(m, head, pin)
            };
            let body = plate(m);
            let tool = screw(m);
            [cut(m, body, tool), tool]
        }),
        vec![(rest, Touch), (up, Touch), (down, Overlap)],
    ));
    all.push((
        "a ball",
        Box::new(|m| [plate(m), sphere(m, q("5"), &at(["1", "2", "5"])).unwrap()]),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "a ball inside a plate against its top",
        Box::new(|m| [plate(m), sphere(m, q("5"), &at(["1", "2", "-5"])).unwrap()]),
        vec![(rest, Overlap), (up, Overlap)],
    ));
    all.push((
        "a ball in a hole of its size",
        Box::new(|m| {
            [
                bored(m, "5", "20"),
                sphere(m, q("5"), &at(["0", "0", "-9"])).unwrap(),
            ]
        }),
        vec![(rest, Touch), (["1", "0", "0"], Overlap)],
    ));
    all.push((
        "a ring round a pin of its size",
        Box::new(|m| {
            [
                cylinder(m, q("8"), q("20"), &at(["0", "0", "-10"])).unwrap(),
                torus(m, q("10"), q("2"), &at(["0", "0", "0"])).unwrap(),
            ]
        }),
        vec![(rest, Touch), (up, Touch)],
    ));
    all.push((
        "a ring on a plate",
        Box::new(|m| {
            [
                plate(m),
                torus(m, q("10"), q("2"), &at(["0", "0", "2"])).unwrap(),
            ]
        }),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "a roller on a plate",
        Box::new(|m| {
            let roller = cylinder(m, q("5"), q("20"), &turned([1, 1, 0, 0], ["0", "10", "5"]));
            [plate(m), roller.unwrap()]
        }),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "two rollers side by side",
        Box::new(|m| {
            [
                cylinder(m, q("5"), q("20"), &at(["0", "0", "0"])).unwrap(),
                cylinder(m, q("3"), q("9"), &at(["8", "0", "4"])).unwrap(),
            ]
        }),
        vec![
            (rest, Touch),
            (["1/1000", "0", "0"], Apart),
            (["-1/1000", "0", "0"], Overlap),
        ],
    ));
    all.push((
        "two rollers across each other",
        Box::new(|m| {
            [
                cylinder(m, q("5"), q("20"), &turned([1, 1, 0, 0], ["0", "10", "-5"])).unwrap(),
                cylinder(m, q("3"), q("20"), &turned([1, 0, 1, 0], ["-10", "0", "3"])).unwrap(),
            ]
        }),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "two ridges across each other",
        Box::new(|m| {
            let ridge = |m: &mut Model, turn: [i64; 4]| {
                let body = block(m, ["5", "20", "5"].map(q), &at(["0", "-10", "0"])).unwrap();
                let map = Isometry::from(&turned(turn, ["0", "0", "0"]));
                transformed_body(m, body, &map, Clone::clone)
            };
            // An edge along y on top, with faces at slopes 3/4 and 4/3.
            let low = ridge(m, [2, 0, 1, 0]);
            let map = turn(["0", "0", "0"], ["0", "0", "1"], "90");
            let high = turn(["0", "0", "0"], ["1", "0", "0"], "180").then(&map);
            let low = transformed_body(
                m,
                low,
                &turn(["0", "0", "0"], ["0", "1", "0"], "90"),
                Clone::clone,
            );
            [low, transformed_body(m, low, &high, Clone::clone)]
        }),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "a corner on a plate",
        Box::new(|m| {
            let body = block(m, ["5", "5", "5"].map(q), &at(["0", "0", "0"])).unwrap();
            // The quaternion takes the diagonal's side of the block upwards.
            let map = Isometry::from(&turned([4, 1, -1, 0], ["0", "0", "0"]));
            [plate(m), transformed_body(m, body, &map, Clone::clone)]
        }),
        vec![(rest, Touch), (up, Apart), (down, Overlap)],
    ));
    all.push((
        "two blocks side by side with flush faces",
        Box::new(|m| {
            [
                block(m, ["10", "10", "10"].map(q), &at(["0", "0", "0"])).unwrap(),
                block(m, ["10", "10", "10"].map(q), &at(["10", "0", "0"])).unwrap(),
            ]
        }),
        vec![
            (rest, Touch),
            (["0", "10", "0"], Touch),
            (["0", "10", "10"], Touch),
            (["1/1000", "10", "0"], Apart),
            (["-1/1000", "9", "0"], Overlap),
        ],
    ));
    all.push((
        "a block inside another against its floor",
        Box::new(|m| {
            [
                block(m, ["20", "20", "20"].map(q), &at(["0", "0", "0"])).unwrap(),
                block(m, ["5", "5", "5"].map(q), &at(["3", "3", "0"])).unwrap(),
            ]
        }),
        vec![
            (rest, Overlap),
            (["0", "0", "-5"], Touch),
            (["-3", "0", "0"], Overlap),
        ],
    ));
    all.push((
        "a block in the corner of an angle",
        Box::new(|m| {
            let angle = block(m, ["20", "20", "20"].map(q), &at(["0", "0", "0"])).unwrap();
            let tool = block(m, ["20", "20", "20"].map(q), &at(["5", "-1", "5"])).unwrap();
            let small = block(m, ["5", "5", "5"].map(q), &at(["5", "3", "5"])).unwrap();
            [cut(m, angle, tool), small]
        }),
        vec![
            (rest, Touch),
            (["1/1000", "0", "1/1000"], Apart),
            (["-1/1000", "0", "0"], Overlap),
        ],
    ));
    all.push((
        "a lid with a spigot in its box",
        Box::new(|m| [plate_with_pocket(m), lid_with_spigot(m)]),
        vec![(rest, Touch), (["1/1000", "0", "0"], Overlap)],
    ));
    all
}

/// Whole pairs in other poses: turned by rational amounts about a skew axis,
/// and by 30 degrees, whose cosine is irrational.
fn poses() -> Vec<(&'static str, Isometry)> {
    vec![
        ("as built", slide(["0", "0", "0"])),
        (
            "tumbled",
            Isometry::from(&turned([3, 1, -2, 1], ["7", "-3", "11"])),
        ),
        ("tipped 30", turn(["0", "1", "0"], ["1", "0", "0"], "30")),
    ]
}

fn relation(model: &Model, a: BodyId, b: BodyId) -> (Result<Want, String>, u64, f64) {
    relation_within(model, a, b, &Rational::zero())
}

fn relation_within(
    model: &Model,
    a: BodyId,
    b: BodyId,
    tolerance: &Rational,
) -> (Result<Want, String>, u64, f64) {
    let clock = std::time::Instant::now();
    let (answer, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        let accuracy = Accuracy::default();
        body_relation_within(model, a, b, tolerance, &accuracy, &mut Decider::default())
    });
    let answer = match answer {
        Ok(answer) => Ok(match answer.value {
            BodyRelation::Contact => Touch,
            BodyRelation::Clear { .. } => Apart,
            BodyRelation::Clash { .. } => Overlap,
        }),
        Err(refused) => Err(refused.refusal.to_string()),
    };
    (answer, work.used, clock.elapsed().as_secs_f64())
}

/// A shift that comes to less than the contact tolerance.
const FIT: [f64; 3] = [1.7e-7, -2.3e-7, 1.1e-7];

/// Two parts as an application places them: both leaning by a turn that
/// binary64 rounds, and the second one off by a shift and a very small turn.
fn placed(model: &mut Model, a: BodyId, b: BodyId, shift: [f64; 3]) -> [BodyId; 2] {
    let exact = |x: f64| Rational::from_f64_exact(x).unwrap();
    let pose = |turn: [f64; 4], to: [f64; 3]| {
        let ([w, x, y, z], [a, b, c]) = (turn.map(exact), to.map(exact));
        let turn = Rotation::from_quaternion(w, x, y, z).unwrap();
        Isometry::from(&Pose::from_rational(turn, RVector3::new(a, b, c)))
    };
    let whole = pose([0.8, 0.31, -0.42, 0.17], [12.7, -3.1, 40.3]);
    let off = pose([1.0, 2e-10, -3e-10, 1e-10], shift);
    [(a, whole.clone()), (b, off.then(&whole))]
        .map(|(body, map)| transformed_body(model, body, &map, Clone::clone))
}

/// The same arrangements placed to fit, where nothing touches to the last digit.
#[test]
fn every_kind_of_contact_placed_to_fit() {
    let mut wrong = Vec::new();
    for (name, pair, places) in arrangements() {
        let mut model = Model::new();
        let [a, b] = pair(&mut model);
        for (by, want) in &places {
            let b = transformed_body(&mut model, b, &slide(*by), Clone::clone);
            let [a, b] = placed(&mut model, a, b, FIT);
            let (got, work, seconds) = relation_within(&model, a, b, &contact_tolerance());
            println!("{name}, to fit, {by:?}: {want:?} {got:?}, work {work}, {seconds:.3} s");
            // Too deep in such a pose may be more than the Boolean can take. It is
            // no touch then either.
            let refused = *want == Overlap && got.is_err();
            if got != Ok(*want) && !refused {
                wrong.push(format!(
                    "{name}, moved {by:?}: {want:?} but {got:?} work {work} {seconds:.2}s"
                ));
            }
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

#[test]
fn every_kind_of_contact_in_every_pose() {
    let mut wrong = Vec::new();
    for (name, pair, places) in arrangements() {
        let mut model = Model::new();
        let [a, b] = pair(&mut model);
        for (pose, map) in poses() {
            for (by, want) in &places {
                let first = transformed_body(&mut model, a, &map, Clone::clone);
                let second = transformed_body(&mut model, b, &slide(*by).then(&map), Clone::clone);
                let (got, work, seconds) = relation(&model, first, second);
                println!("{name}, {pose}, moved {by:?}: {got:?}, work {work}, {seconds:.3} s");
                if got != Ok(*want) {
                    wrong.push(format!("{name}, {pose}, moved {by:?}: {want:?} but {got:?} work {work} {seconds:.2}s"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}:\n{}", wrong.len(), wrong.join("\n"));
}

fn piece(id: &str, size: [&str; 3], to: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": to}})
}

/// A round bar along y.
fn bar(id: &str, radius: &str, length: &str, to: [&str; 3]) -> Value {
    json!({"id": id, "op": "cylinder", "radius": radius, "height": length,
        "pose": {"rotation": ["1", "-1", "0", "0"], "translation": to}})
}

fn step(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// A bearing block with a through bore, four tapped holes and a rounded top
/// front edge, and a round cover with a bore and four clearance holes on its
/// front face. The cover reaches over the rounded edge.
fn bearing() -> (Built, BodyId, BodyId) {
    let mut steps = vec![
        piece("base", ["100", "60", "15"], ["-50", "-30", "0"]),
        piece("tower", ["60", "60", "55"], ["-30", "-30", "15"]),
        step("body", "union", "base", "tower"),
        bar("bore", "23.5", "60", ["0", "-30", "42.5"]),
        step("block", "subtract", "body", "bore"),
        bar("disc", "30", "8", ["0", "-38", "42.5"]),
        bar("window", "15", "8", ["0", "-38", "42.5"]),
        step("cover", "subtract", "disc", "window"),
    ];
    let (mut body, mut cover) = ("block".to_owned(), "cover".to_owned());
    for (i, (x, z)) in [
        ("18.5", "61"),
        ("-18.5", "61"),
        ("18.5", "24"),
        ("-18.5", "24"),
    ]
    .into_iter()
    .enumerate()
    {
        let [tap, free] = [format!("tap{i}"), format!("free{i}")];
        steps.push(bar(&tap, "2.5", "60", [x, "-30", z]));
        steps.push(bar(&free, "3.3", "8", [x, "-38", z]));
        let next = format!("block{i}");
        steps.push(step(&next, "subtract", &body, &tap));
        body = next;
        let next = format!("cover{i}");
        steps.push(step(&next, "subtract", &cover, &free));
        cover = next;
    }
    steps.push(
        json!({"id": "rounded", "op": "fillet", "body": body, "radius": "2",
        "edges": [{"between": [{"step": "tower", "role": "end"},
            {"step": "tower", "role": {"side": {"segment": "y_min"}}}]}]}),
    );
    let recipe = json!({"format": "catallax-recipe/3", "name": "bearing", "steps": steps,
        "result": "rounded"});
    let built = evaluate(
        &Recipe::parse(&recipe.to_string()).unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    let body = |id: &str| built.bodies[&StepId::new(id).unwrap()];
    let (block, cover) = (body("rounded"), body(&cover));
    (built, block, cover)
}

#[test]
fn a_cover_on_a_bearing_block_touches_it() {
    let (mut built, body, cover) = bearing();
    let model = &mut built.model;
    let about = |degrees| turn(["0", "0", "42.5"], ["0", "1", "0"], degrees);
    let mut wrong = Vec::new();
    for (name, map, want) in [
        ("on the block", about("0"), Touch),
        ("turned 30", about("30"), Touch),
        ("turned 17", about("17"), Touch),
        (
            "turned 45 and moved",
            about("45").then(&slide(["3", "0", "-1"])),
            Touch,
        ),
        ("lifted", slide(["0", "-1/1000", "0"]), Apart),
        ("pressed", slide(["0", "1/1000", "0"]), Overlap),
        (
            "pressed and turned",
            about("30").then(&slide(["0", "1", "0"])),
            Overlap,
        ),
    ] {
        let placed = transformed_body(model, cover, &map, Clone::clone);
        for (pose, whole) in poses() {
            // A cosine of 17 degrees needs a number of degree 48. The block
            // stands still, as the first part of a pair does.
            if name == "turned 17" && pose != "as built" {
                continue;
            }
            let a = transformed_body(model, body, &whole, Clone::clone);
            let b = transformed_body(model, placed, &whole, Clone::clone);
            let (got, work, seconds) = relation(model, a, b);
            println!("{name}, {pose}: {got:?}, work {work}, {seconds:.3} s");
            // The proof reads a few faces, and so it stays far below what a
            // Boolean of the two parts takes.
            if pose == "as built" && name == "on the block" {
                assert!(work < 400_000, "{work}");
            }
            if got != Ok(want) {
                wrong.push(format!("{name}, {pose}: {want:?} but {got:?}, {work}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A tower drawn by hand on its base is flush only to a few digits. The two
/// front faces are one plane all the same, and the cover touches it.
#[test]
fn a_cover_on_a_face_drawn_flush_by_hand_touches_it() {
    use spline_parts::{line, part, prism};
    let outline = |x: f64, low: f64, high: f64| {
        let corner = [[-x, low], [x, low], [x, high], [-x, high]];
        [0, 1, 2, 3].map(|i| line(corner[i], corner[(i + 1) % 4]))
    };
    let mut steps = prism("base", 60.0, &outline(50.0, 0.0, 15.0), &[]).to_vec();
    steps.extend(prism(
        "tower",
        60.000000001,
        &outline(30.0, 15.0, 70.0),
        &[],
    ));
    steps.push(step("block", "union", "base", "tower"));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "block"));
    let mut built = evaluate(&recipe.unwrap().recipe, &mut Decider::default()).unwrap();
    let (mut body, model) = (built.result, &mut built.model);
    let bar = |model: &mut Model, radius: &str, length: &str, to: [&str; 3]| {
        cylinder(model, q(radius), q(length), &at(to)).unwrap()
    };
    let mut cover = bar(model, "30", "8", ["0", "42.5", "60"]);
    for (radius, free, x, y) in [
        ("23.5", "15", "0", "42.5"),
        ("2.5", "3.3", "18.5", "61"),
        ("2.5", "3.3", "-18.5", "24"),
    ] {
        let tool = bar(model, radius, "80", [x, y, "-10"]);
        body = cut(model, body, tool);
        let tool = bar(model, free, "8", [x, y, "60"]);
        cover = cut(model, cover, tool);
    }
    let merged = |marks: &MarkLog| marks.iter().any(|m| m.code == SUB_TOLERANCE_MERGE);
    assert!(merged(&model.body(body).marks));
    let mut dec = Decider::default();
    let answer = body_relation(model, body, cover, &Accuracy::default(), &mut dec)
        .unwrap_or_else(|e| panic!("{e}"));
    assert!(matches!(answer.value, BodyRelation::Contact), "{answer:?}");
    assert!(answer.marks.iter().all(|m| m.code != CONTACT_WITHIN));
    let faces = contact_faces(model, body, cover, &mut dec).unwrap();
    assert!(!faces.value.first.is_empty() && faces.marks.is_empty());
    let deep = transformed_body(model, cover, &slide(["0", "0", "-1"]), Clone::clone);
    assert_eq!(relation(model, body, deep).0, Ok(Overlap));
}

/// A shaft with a round on its rim in a bore of its size with a round on its
/// own. The two rounds touch along the circle where both begin.
#[test]
fn a_rounded_shaft_in_a_rounded_bore_touches_it() {
    let wall = |step: &str| json!({"step": step, "role": {"side": {"segment": "wall"}}});
    let end = |step: &str| json!({"step": step, "role": "end"});
    let round = |id: &str, body: &str, between: [Value; 2]| {
        json!({"id": id, "op": "fillet", "body": body, "radius": "1",
            "edges": [{"between": between}]})
    };
    let bar = |id: &str, length: &str, low: &str| {
        json!({"id": id, "op": "cylinder", "radius": "10", "height": length,
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", low]}})
    };
    let steps = vec![
        piece("solid", ["60", "60", "20"], ["-30", "-30", "-20"]),
        bar("hole", "20", "-20"),
        step("open", "subtract", "solid", "hole"),
        round("plate", "open", [end("solid"), wall("hole")]),
        bar("bar", "30", "-30"),
        round("shaft", "bar", [end("bar"), wall("bar")]),
    ];
    let recipe = json!({"format": "catallax-recipe/3", "name": "shaft", "steps": steps,
        "result": "plate"});
    let mut built = part(&recipe.to_string());
    let [plate, shaft] = ["plate", "shaft"].map(|id| built.bodies[&StepId::new(id).unwrap()]);
    let (got, work, _) = relation(&built.model, plate, shaft);
    assert_eq!(got, Ok(Touch));
    assert!(work < 1_000_000, "{work}");
    let aside = slide(["1/10", "0", "0"]);
    let aside = transformed_body(&mut built.model, shaft, &aside, Clone::clone);
    assert_eq!(relation(&built.model, plate, aside).0, Ok(Overlap));
}

fn part(text: &str) -> Built {
    evaluate(&Recipe::parse(text).unwrap(), &mut Decider::default()).unwrap()
}

#[test]
fn rounded_and_fitted_parts_touch_too() {
    let mut wrong = Vec::new();
    let mut ask = |name: &str, model: &Model, a, b, want: Want| {
        let (got, work, seconds) = relation(model, a, b);
        println!("{name}: {got:?}, work {work}, {seconds:.3} s");
        if got != Ok(want) {
            wrong.push(format!("{name}: {want:?} but {got:?}, {work}"));
        } else if want == Touch {
            // A fitted face elsewhere on the part takes nothing from it.
            let answer =
                body_relation(model, a, b, &Accuracy::default(), &mut Decider::default()).unwrap();
            if answer.marks.iter().any(|mark| mark.code == CONTACT_WITHIN) {
                wrong.push(format!("{name}: only to within a bound"));
            }
        }
    };
    let mut built = part(include_str!("../../../parts/P3-filleted-boss.json"));
    let boss = built.result;
    for (by, want) in [
        ("40", Touch),
        ("20", Overlap),
        ("41", Apart),
        ("39.999", Overlap),
    ] {
        let next = transformed_body(&mut built.model, boss, &slide([by, "0", "0"]), Clone::clone);
        ask(&format!("P3 {by}"), &built.model, boss, next, want);
    }
    // The housing stands on y = 0, its flange ends at y = 5 and the fitted
    // round between flange and body starts at radius 14.
    let mut built = part(include_str!("../../../parts/P5-flanged-housing.json"));
    let (housing, model) = (built.result, &mut built.model);
    let base = block(model, ["60", "8", "60"].map(q), &at(["-30", "-8", "-30"])).unwrap();
    let along = |y| turned([1, -1, 0, 0], ["0", y, "0"]);
    let pin = cylinder(model, q("8"), q("40"), &along("-5")).unwrap();
    let loose = cylinder(model, q("7"), q("40"), &along("-5")).unwrap();
    let washer = |model: &mut Model, bore: &str| {
        let disc = cylinder(model, q("20"), q("1"), &along("5")).unwrap();
        let tool = cylinder(model, q(bore), q("1"), &along("5")).unwrap();
        cut(model, disc, tool)
    };
    let [wide, narrow] = ["15", "13"].map(|bore| washer(model, bore));
    ask("P5 on a base", model, housing, base, Touch);
    let deep = transformed_body(model, base, &slide(["0", "1", "0"]), Clone::clone);
    ask("P5 in a base", model, housing, deep, Overlap);
    let low = transformed_body(model, base, &slide(["0", "-1", "0"]), Clone::clone);
    ask("P5 over a base", model, housing, low, Apart);
    ask("P5 round a pin of its size", model, housing, pin, Touch);
    ask("P5 round a smaller pin", model, housing, loose, Apart);
    ask("a wide washer on P5", model, housing, wide, Touch);
    ask("a washer into P5's round", model, housing, narrow, Overlap);
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same block with every face known only to within a tolerance.
fn tolerant(model: &mut Model, body: BodyId, mm: &str) -> BodyId {
    let faces = model
        .faces_of_body(body)
        .into_iter()
        .map(|face| {
            let mut face = model.face(face).clone();
            face.tolerance = Some(Tolerance::new(q(mm)).unwrap());
            model.add_face(face)
        })
        .collect();
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let mut body = model.body(body).clone();
    body.lumps = vec![lump];
    model.add_body(body)
}

#[test]
fn a_part_with_a_tolerance_touches_to_within_it() {
    let mut model = Model::new();
    let base = plate(&mut model);
    let cube = block(&mut model, ["10", "10", "10"].map(q), &at(["0", "0", "0"])).unwrap();
    let cube = tolerant(&mut model, cube, "1/1000");
    for (height, want) in [
        ("0", Touch),
        ("1/2000", Touch),
        ("-1/2000", Touch),
        ("1/100", Apart),
        ("-1", Overlap),
    ] {
        let placed = transformed_body(&mut model, cube, &slide(["0", "0", height]), Clone::clone);
        let answer = body_relation(
            &model,
            base,
            placed,
            &Accuracy::default(),
            &mut Decider::default(),
        )
        .unwrap_or_else(|e| panic!("{height}: {e}"));
        let within: Vec<_> = answer
            .marks
            .iter()
            .filter(|mark| mark.code == CONTACT_WITHIN)
            .map(|mark| mark.bound.clone())
            .collect();
        match (&answer.value, want) {
            (BodyRelation::Contact, Touch) => assert_eq!(within, [q("1/1000")], "{height}"),
            (BodyRelation::Clear { gap }, Apart) => {
                assert!(gap.lo > q("89/10000") && gap.lo <= q("9/1000"));
                assert!(gap.hi >= q("11/1000"));
            }
            (BodyRelation::Clash { overlap }, Overlap) => assert!(overlap.lo > q("0")),
            (other, _) => panic!("{height}: {other:?}"),
        }
    }
}

type Point = (i64, i64);

/// A triangle of a lattice of squares, each cut by its two diagonals: its three
/// corners, counter-clockwise, in half units.
fn triangle(cell: Point, side: usize) -> [Point; 3] {
    let (x, y) = (2 * cell.0, 2 * cell.1);
    let corner = [(x, y), (x + 2, y), (x + 2, y + 2), (x, y + 2)];
    [corner[side], corner[(side + 1) % 4], (x + 1, y + 1)]
}

/// The outline of some triangles, or `None` where it is not one simple loop.
fn outline(triangles: &BTreeSet<[Point; 3]>) -> Option<Vec<Point>> {
    let edges: BTreeSet<(Point, Point)> = triangles
        .iter()
        .flat_map(|t| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])])
        .collect();
    let free: Vec<_> = edges
        .iter()
        .filter(|(a, b)| !edges.contains(&(*b, *a)))
        .copied()
        .collect();
    let next: BTreeMap<Point, Point> = free.iter().copied().collect();
    if next.len() != free.len() {
        return None;
    }
    let start = free[0].0;
    let mut path = vec![start];
    while next[path.last()?] != start {
        path.push(next[path.last()?]);
    }
    if path.len() != free.len() {
        return None;
    }
    let turns = |i: usize| {
        let (a, b) = (path[(i + path.len() - 1) % path.len()], path[i]);
        let c = path[(i + 1) % path.len()];
        (b.0 - a.0) * (c.1 - b.1) != (b.1 - a.1) * (c.0 - b.0)
    };
    Some(
        (0..path.len())
            .filter(|&i| turns(i))
            .map(|i| path[i])
            .collect(),
    )
}

/// Random prisms whose corners, sides and faces fall on each other all the
/// time. Counting the triangles both stand on tells what they do.
#[test]
fn random_prisms_on_a_lattice_agree_with_counting() {
    let mut seed = 0x9e37_79b9_u64;
    let mut draw = |below: usize| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as usize % below
    };
    let all: Vec<[Point; 3]> = (0..3)
        .flat_map(|x| (0..3).flat_map(move |y| (0..4).map(move |s| triangle((x, y), s))))
        .collect();
    let beside = |a: &[Point; 3], b: &[Point; 3]| a.iter().filter(|p| b.contains(p)).count() == 2;
    let mut grow = |taken: &BTreeSet<[Point; 3]>| loop {
        let mut found = BTreeSet::from([all[draw(all.len())]]);
        let size = 3 + draw(10);
        for _ in 0..200 {
            let next = all[draw(all.len())];
            if found.len() < size && found.iter().any(|t| beside(t, &next)) {
                found.insert(next);
            }
        }
        if found.is_disjoint(taken)
            && let Some(path) = outline(&found)
        {
            return (found, path);
        }
    };
    let (mut wrong, mut seen) = (Vec::new(), BTreeMap::new());
    for case in 0..160 {
        let none = BTreeSet::new();
        let (first, a) = grow(&none);
        // Two of three pairs share no ground, so that most of them touch.
        let (second, b) = grow(if case % 3 == 0 { &none } else { &first });
        let (low, high) = [(0, 2), (1, 2), (2, 1), (0, 1)][case / 3 % 4];
        let sides = |path: &[Point]| -> Vec<Value> {
            let at = |p: Point| [p.0 as f64, p.1 as f64];
            (0..path.len())
                .map(|i| spline_parts::line(at(path[i]), at(path[(i + 1) % path.len()])))
                .collect()
        };
        let mut steps = spline_parts::prism("a", 2.0, &sides(&a), &[]).to_vec();
        steps.extend(spline_parts::prism("b", f64::from(high), &sides(&b), &[]));
        let recipe = catallax_app::soliddraft::convert(&spline_parts::part(steps, "b"));
        let mut built = evaluate(&recipe.unwrap().recipe, &mut Decider::default()).unwrap();
        let [x, y] = ["a", "b"].map(|name| built.bodies[&StepId::new(name).unwrap()]);
        let corners =
            |s: &BTreeSet<[Point; 3]>| s.iter().flatten().copied().collect::<BTreeSet<_>>();
        let want = if low < 2 && !first.is_disjoint(&second) {
            Overlap
        } else if corners(&first).is_disjoint(&corners(&second)) {
            Apart
        } else {
            Touch
        };
        *seen.entry(format!("{want:?}")).or_insert(0) += 1;
        let map = if case % 2 == 0 {
            slide(["0", "0", "0"])
        } else {
            Isometry::from(&turned([3, 1, -2, 1], ["7", "-3", "11"]))
        };
        let raised = slide(["0", "0", &low.to_string()]).then(&map);
        let x = transformed_body(&mut built.model, x, &map, Clone::clone);
        let y = transformed_body(&mut built.model, y, &raised, Clone::clone);
        let (got, work, _) = relation(&built.model, x, y);
        if got != Ok(want) {
            wrong.push(format!(
                "case {case}: {want:?} but {got:?}, {work}: {a:?} {b:?} {low}"
            ));
        }
    }
    println!("{seen:?}");
    assert!(seen.len() == 3, "{seen:?}");
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The same body with some flat walls given as spline surfaces, as some STEP
/// writers give them. `walls` picks them by a point of the plane.
fn as_splines(model: &mut Model, body: BodyId, walls: &dyn Fn(&Plane) -> bool) -> BodyId {
    let mut dec = Decider::default();
    let mut surfaces = BTreeMap::new();
    for face in model.faces_of_body(body) {
        let stored = model.face(face).clone();
        let Surface::Plane(plane) = model.geom().surface(stored.surface).clone() else {
            continue;
        };
        if !walls(&plane) {
            continue;
        }
        let Loop::Coedges(coedges) = model.loop_(stored.loops[0]) else {
            continue;
        };
        let corners: Vec<_> = coedges
            .iter()
            .map(|&coedge| {
                let used = model.coedge(coedge);
                let edge = model.edge(used.edge);
                let from = if used.sense == Sense::Same {
                    edge.start
                } else {
                    edge.end
                };
                model.geom().position(model.vertex(from.unwrap()).point)
            })
            .collect();
        let [a, b, c, d] = corners.as_slice() else {
            panic!("a wall has four corners");
        };
        // A loop runs round the face's outward side, so this one faces out
        // where the plane did, and in where the face turns it.
        let net = if stored.sense == Sense::Same {
            [a, d, b, c]
        } else {
            [a, b, d, c]
        };
        let knots = || vec![q("0"), q("0"), q("1"), q("1")];
        let net = BSplineSurface::new(
            [1, 1],
            [knots(), knots()],
            [2, 2],
            net.map(Clone::clone).to_vec(),
            vec![Real::one(); 4],
            &mut dec,
        );
        let patch = RationalPatch::new(net.unwrap(), &mut dec).unwrap();
        let id = model
            .geom_mut()
            .add_surface(Surface::BSpline(SplineSupport::RationalPatch(patch)));
        surfaces.insert(stored.surface, id);
    }
    assert!(!surfaces.is_empty());
    let copy = substituted_body(model, body, surfaces, BTreeMap::new(), BTreeMap::new());
    assert!(model.check(copy).is_empty(), "{:?}", model.check(copy));
    copy
}

/// A body whose import moved something by up to `mm`.
fn imported(model: &mut Model, body: BodyId, mm: &str) -> BodyId {
    let mut marked = model.body(body).clone();
    marked.marks.push(Mark::new(
        "import.incidence-repair",
        BoundKind::Distance,
        q(mm),
        "a repaired edge",
    ));
    model.add_body(marked)
}

/// Square pegs that fill their holes: right through, flush, and short of the
/// other side. The hole's walls are planes or flat splines, and either part may
/// carry a bound from its import. At the hole's corners neither part is on one
/// side of anything.
#[test]
fn a_square_peg_that_fills_its_hole_touches_it() {
    let mut m = Model::new();
    let size = ["40", "40", "10"].map(q);
    let plate = block(&mut m, size, &at(["-20", "-20", "0"])).unwrap();
    let hole = block(&mut m, ["10", "10", "10"].map(q), &at(["-5", "-5", "0"])).unwrap();
    let plate = cut(&mut m, plate, hole);
    let inner = |plane: &Plane| {
        let [x, y] = [plane.origin.x.to_f64(), plane.origin.y.to_f64()];
        x.abs() < 6.0 && y.abs() < 6.0 && plane.normal.z.to_f64() == 0.0
    };
    let splined = as_splines(&mut m, plate, &inner);
    let mut pegs = Vec::new();
    for (name, long, low) in [
        ("through", "20", "-5"),
        ("flush", "10", "0"),
        ("short", "6", "2"),
    ] {
        let to = ["-5", "-5", low];
        let peg = block(&mut m, ["10", "10", long].map(q), &at(to)).unwrap();
        pegs.push((name, peg));
    }
    // A lid with a square spigot in a pocket that has a floor.
    let body = plate_with_pocket(&mut m);
    let lid = lid_with_spigot(&mut m);
    let mut pairs = vec![("a lid", body, lid)];
    for &(name, peg) in &pegs {
        pairs.push((name, plate, peg));
        pairs.push((name, splined, peg));
    }
    let mut wrong = Vec::new();
    for (name, host, insert) in pairs {
        for bound in [None, Some("1e-6")] {
            let insert = bound.map_or(insert, |mm| imported(&mut m, insert, mm));
            let deep = slide(["1/1000", "0", "0"]);
            let deep = transformed_body(&mut m, insert, &deep, Clone::clone);
            for (insert, want) in [(insert, Touch), (deep, Overlap)] {
                let (got, work, seconds) = relation(&m, host, insert);
                // With a bound a thin overlap may stay undecided.
                if got != Ok(want) && !(want == Overlap && got.is_err()) {
                    wrong.push(format!(
                        "{name}, {bound:?}: {want:?} but {got:?} {work} {seconds:.2}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The bound of an import counts beside a larger one of a fitted round: it may
/// concern any face.
#[test]
fn an_import_bound_is_not_hidden_by_a_fitted_round() {
    let mut built = part(include_str!("../../../parts/P5-flanged-housing.json"));
    let (housing, model) = (built.result, &mut built.model);
    let base = block(model, ["60", "8", "60"].map(q), &at(["-30", "-8", "-30"])).unwrap();
    for mm in ["1e-6", "0.01"] {
        let repaired = imported(model, housing, mm);
        let mut dec = Decider::default();
        let answer = body_relation(model, repaired, base, &Accuracy::default(), &mut dec).unwrap();
        assert!(matches!(answer.value, BodyRelation::Contact));
        let mark = answer.marks.iter().find(|m| m.code == CONTACT_WITHIN);
        assert_eq!(mark.map(|mark| mark.bound.clone()), Some(q(mm)));
    }
}

/// Two boxes with flat spline faces, touching and a little too deep. Nobody can
/// compare every pair of their surfaces, and that must not count as a proof.
#[test]
fn boxes_with_flat_spline_faces_touch_and_overlap() {
    let mut m = Model::new();
    let cube = block(&mut m, ["1", "1", "1"].map(q), &at(["0", "0", "0"])).unwrap();
    let cube = as_splines(&mut m, cube, &|_| true);
    for (x, want) in [
        ("1", Touch),
        ("3/2", Apart),
        ("1/2", Overlap),
        ("1/4", Overlap),
        ("999/1000", Overlap),
    ] {
        let next = transformed_body(&mut m, cube, &slide([x, "0", "0"]), Clone::clone);
        let got = relation(&m, cube, next).0;
        // How far apart they are is for the gap search, which may not know.
        assert!(
            got == Ok(want) || (want == Apart && got.is_err()),
            "{x}: {got:?}"
        );
    }
}

/// Flush parts whose tops lie in one plane, or whose walls lie in one round,
/// and that overlap all the same. Every edge of the shared patch lies in a face
/// of the other part, so no edge crosses another. The last ones are off each
/// other by less than the bound of an import.
#[test]
fn flush_parts_that_overlap_do_not_touch() {
    let mut m = Model::new();
    let mut pairs = Vec::new();
    let post = block(&mut m, ["10", "10", "10"].map(q), &at(["-5", "-5", "0"])).unwrap();
    let outer = block(&mut m, ["16", "16", "10"].map(q), &at(["-8", "-8", "0"])).unwrap();
    let inner = block(&mut m, ["6", "6", "10"].map(q), &at(["-3", "-3", "0"])).unwrap();
    let tube = cut(&mut m, outer, inner);
    pairs.push(("a post over a square tube", post, tube));
    let mut rod = |radius: &str, long: &str, low: &str| {
        cylinder(&mut m, q(radius), q(long), &at(["0", "0", low])).unwrap()
    };
    let [post, outer, inner] = ["5", "8", "3"].map(|radius| rod(radius, "10", "0"));
    let low = rod("5", "20", "0");
    let high = rod("5", "25", "10");
    let near = rod("50000001/10000000", "25", "10");
    let tube = cut(&mut m, outer, inner);
    pairs.push(("a post over a round tube", post, tube));
    pairs.push(("two rods end in each other", low, high));
    pairs.push(("two rods of nearly one radius", low, near));
    // The same posts on a foot that reaches out below through the tube's hole.
    let post = block(&mut m, ["10", "10", "10"].map(q), &at(["-5", "-5", "0"])).unwrap();
    let foot = block(&mut m, ["4", "4", "5"].map(q), &at(["-2", "-2", "-5"])).unwrap();
    let post = join(&mut m, post, foot);
    let outer = block(&mut m, ["16", "16", "10"].map(q), &at(["-8", "-8", "0"])).unwrap();
    let inner = block(&mut m, ["6", "6", "10"].map(q), &at(["-3", "-3", "0"])).unwrap();
    let tube = cut(&mut m, outer, inner);
    pairs.push(("a footed post over a square tube", post, tube));
    let off = slide(["0", "0", "1/10000000"]);
    let off = transformed_body(&mut m, post, &off, Clone::clone);
    pairs.push(("a footed post nearly flush", off, tube));
    let mut rod = |radius: &str, long: &str, low: &str| {
        cylinder(&mut m, q(radius), q(long), &at(["0", "0", low])).unwrap()
    };
    let [post, outer, inner] = ["5", "8", "3"].map(|radius| rod(radius, "10", "0"));
    let foot = rod("2", "5", "-5");
    let post = join(&mut m, post, foot);
    let tube = cut(&mut m, outer, inner);
    pairs.push(("a footed post over a round tube", post, tube));
    // An L in a larger L, both flush at top and bottom, the inner one on a foot.
    let mut ell = |long: &str, wide: &str, corner: &str| {
        let to = [corner, corner, "0"];
        let one = block(&mut m, [long, wide, "10"].map(q), &at(to)).unwrap();
        let two = block(&mut m, [wide, long, "10"].map(q), &at(to)).unwrap();
        join(&mut m, one, two)
    };
    let (small, large) = (ell("20", "4", "2"), ell("30", "8", "0"));
    // The foot of the small one passes a hole in the large one.
    let hole = block(&mut m, ["2", "2", "10"].map(q), &at(["3", "3", "0"])).unwrap();
    let large = cut(&mut m, large, hole);
    let foot = block(&mut m, ["1", "1", "4"].map(q), &at(["7/2", "7/2", "-4"])).unwrap();
    let small = join(&mut m, small, foot);
    pairs.push(("an L in an L", small, large));
    // Two islands: posts wider than the two holes their feet pass.
    let mut plate = block(&mut m, ["40", "20", "10"].map(q), &at(["-20", "-10", "0"])).unwrap();
    let mut comb = block(&mut m, ["40", "20", "3"].map(q), &at(["-20", "-10", "-8"])).unwrap();
    for x in ["-10", "10"] {
        let hole = cylinder(&mut m, q("3"), q("10"), &at([x, "0", "0"])).unwrap();
        plate = cut(&mut m, plate, hole);
        let foot = cylinder(&mut m, q("2"), q("7"), &at([x, "0", "-6"])).unwrap();
        let post = cylinder(&mut m, q("5"), q("10"), &at([x, "0", "0"])).unwrap();
        let post = join(&mut m, foot, post);
        comb = join(&mut m, comb, post);
    }
    pairs.push(("two islands", comb, plate));
    // A disc whose wall is a band of the wall of a bored rod it is inside of.
    let rod = cylinder(&mut m, q("5"), q("10"), &at(["0", "0", "0"])).unwrap();
    let bore = cylinder(&mut m, q("2"), q("10"), &at(["0", "0", "0"])).unwrap();
    let rod = cut(&mut m, rod, bore);
    let disc = cylinder(&mut m, q("5"), q("4"), &at(["0", "0", "3"])).unwrap();
    let stem = cylinder(&mut m, q("1"), q("9"), &at(["0", "0", "-5"])).unwrap();
    let disc = join(&mut m, disc, stem);
    pairs.push(("a disc in a rod", disc, rod));
    // Two tops that cross at a very small angle in a strip both have.
    let left = block(&mut m, ["10", "10", "10"].map(q), &at(["-9", "0", "-10"])).unwrap();
    let right = block(&mut m, ["10", "12", "10"].map(q), &at(["-1", "-1", "-10"])).unwrap();
    let [cos, sin] = ["1", "1/5000000"].map(q);
    let tilt = Rotation::from_quaternion(cos, q("0"), sin, q("0")).unwrap();
    let tilt = Isometry::from(&Pose::from_rational(
        tilt,
        RVector3::new(q("0"), q("0"), q("0")),
    ));
    let right = transformed_body(&mut m, right, &tilt, Clone::clone);
    pairs.push(("two tops at a small angle", left, right));

    let mut wrong = Vec::new();
    for (name, a, b) in pairs {
        for bound in [None, Some("1e-6")] {
            let a = bound.map_or(a, |mm| imported(&mut m, a, mm));
            for (one, two) in [(a, b), (b, a)] {
                let (got, work, _) = relation(&m, one, two);
                println!("{name}, {bound:?}: {got:?} {work}");
                if !(got == Ok(Overlap) || (bound.is_some() && got.is_err())) {
                    wrong.push(format!("{name}, {bound:?}: {got:?} {work}"));
                }
            }
        }
        for (one, two) in [(a, b), (b, a)] {
            let [one, two] = placed(&mut m, one, two, FIT);
            let (got, work, _) = relation_within(&m, one, two, &contact_tolerance());
            println!("{name}, to fit: {got:?} {work}");
            if matches!(got, Ok(Touch | Apart)) {
                wrong.push(format!("{name}, to fit: {got:?} {work}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The neighbours of those: flush parts side by side, that touch and no more.
#[test]
fn flush_parts_side_by_side_touch() {
    let mut m = Model::new();
    let mut pairs = Vec::new();
    // Two equal L that fill a rectangle's corner region between them.
    let mut ell = |x: &str, y: &str, wide: &str, high: &str, to: [&str; 2]| {
        let one = block(&mut m, [x, wide, "10"].map(q), &at([to[0], to[1], "0"])).unwrap();
        let two = block(&mut m, [high, y, "10"].map(q), &at([to[0], to[1], "0"])).unwrap();
        join(&mut m, one, two)
    };
    let (outer, inner) = (
        ell("30", "30", "8", "8", ["0", "0"]),
        ell("22", "22", "6", "6", ["8", "8"]),
    );
    pairs.push(("an L in the corner of an L", outer, inner));
    // Two round islands that fill their holes, on one plate below.
    let mut plate = block(&mut m, ["40", "20", "10"].map(q), &at(["-20", "-10", "0"])).unwrap();
    let mut comb = block(&mut m, ["40", "20", "3"].map(q), &at(["-20", "-10", "-3"])).unwrap();
    for x in ["-10", "10"] {
        let post = cylinder(&mut m, q("3"), q("10"), &at([x, "0", "0"])).unwrap();
        plate = cut(&mut m, plate, post);
        comb = join(&mut m, comb, post);
    }
    pairs.push(("two islands that fit", comb, plate));
    // A ring flush in a ring.
    let rod = |m: &mut Model, radius: &str| {
        cylinder(m, q(radius), q("10"), &at(["0", "0", "0"])).unwrap()
    };
    let [a, b, c, d] = ["3", "5", "5", "8"].map(|radius| rod(&mut m, radius));
    let (inner, outer) = (cut(&mut m, b, a), cut(&mut m, d, c));
    pairs.push(("a ring in a ring", inner, outer));

    let mut wrong = Vec::new();
    for (name, a, b) in pairs {
        for bound in [None, Some("1e-6")] {
            let a = bound.map_or(a, |mm| imported(&mut m, a, mm));
            for (pose, map) in poses() {
                let [a, b] = [a, b].map(|body| transformed_body(&mut m, body, &map, Clone::clone));
                let (got, work, _) = relation(&m, a, b);
                println!("{name}, {bound:?}, {pose}: {got:?} {work}");
                if got != Ok(Touch) {
                    wrong.push(format!("{name}, {bound:?}, {pose}: {got:?} {work}"));
                }
            }
        }
        let [a, b] = placed(&mut m, a, b, FIT);
        let (got, work, _) = relation_within(&m, a, b, &contact_tolerance());
        println!("{name}, to fit: {got:?} {work}");
        if got != Ok(Touch) {
            wrong.push(format!("{name}, to fit: {got:?} {work}"));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

type Cell = [i64; 3];

/// Whether cubes make a solid whose boundary is a surface everywhere: round each
/// corner of the grid the full cubes hang together by their faces, and so do
/// the empty ones.
fn sound(cubes: &BTreeSet<Cell>) -> bool {
    let hang = |cells: Vec<Cell>| {
        let mut found: Vec<Cell> = cells.first().copied().into_iter().collect();
        let mut seen = 0;
        while seen < found.len() {
            let at = found[seen];
            seen += 1;
            for &next in &cells {
                let far: i64 = (0..3).map(|i| (next[i] - at[i]).abs()).sum();
                if far == 1 && !found.contains(&next) {
                    found.push(next);
                }
            }
        }
        found.len() == cells.len()
    };
    let corners: BTreeSet<Cell> = cubes
        .iter()
        .flat_map(|c| (0..8).map(|k| [c[0] + (k & 1), c[1] + (k >> 1 & 1), c[2] + (k >> 2)]))
        .collect();
    corners.iter().all(|c| {
        let round = (0..8).map(|k| [c[0] - (k & 1), c[1] - (k >> 1 & 1), c[2] - (k >> 2)]);
        let (full, empty): (Vec<_>, Vec<_>) = round.partition(|cell| cubes.contains(cell));
        hang(full) && hang(empty)
    })
}

/// Random solids of unit cubes on one grid, all flush with each other, against
/// counting the cubes. Rings, islands, hollows and corners of every kind come up
/// by themselves. No answer may be wrong, and an exact pair needs one.
#[test]
fn random_solids_of_cubes_agree_with_counting() {
    let count = std::env::var("CUBE_PAIRS").map_or(24, |n| n.parse().unwrap());
    let all: Vec<Cell> = (0..4)
        .flat_map(|x| (0..4).flat_map(move |y| (0..3).map(move |z| [x, y, z])))
        .collect();
    let mut seed = 0x9e37_79b9_u64;
    let mut draw = |below: usize| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 33) as usize % below
    };
    let mut grow = |taken: &BTreeSet<Cell>| {
        let free: Vec<Cell> = all
            .iter()
            .filter(|c| !taken.contains(*c))
            .copied()
            .collect();
        let mut cubes = BTreeSet::from([free[draw(free.len())]]);
        let size = 3 + draw(18);
        for _ in 0..400 {
            let next = free[draw(free.len())];
            let beside = |c: &Cell| (0..3).map(|i| (next[i] - c[i]).abs()).sum::<i64>() == 1;
            if cubes.len() < size && !cubes.contains(&next) && cubes.iter().any(beside) {
                cubes.insert(next);
            }
        }
        // Fill up what does not make a solid yet, or take it away again.
        while !sound(&cubes) {
            let gone = *cubes.iter().nth(draw(cubes.len())).unwrap();
            cubes.remove(&gone);
        }
        cubes
    };
    let mut tally = BTreeMap::<String, usize>::new();
    let mut wrong = Vec::new();
    for case in 0..count {
        let none = BTreeSet::new();
        let one = grow(&none);
        // Two of three pairs share no cube, so that most of them touch.
        let two = grow(if case % 3 == 0 { &none } else { &one });
        let near = |a: &Cell, b: &Cell| (0..3).all(|i| (a[i] - b[i]).abs() <= 1);
        let want = if !one.is_disjoint(&two) {
            Overlap
        } else if one.iter().any(|a| two.iter().any(|b| near(a, b))) {
            Touch
        } else {
            Apart
        };
        let mut m = Model::new();
        let [a, b] = [&one, &two].map(|cubes| {
            let mut whole = None;
            for cube in cubes {
                let to = cube.map(|v| v.to_string());
                let to = at([&to[0], &to[1], &to[2]]);
                let cube = block(&mut m, ["1", "1", "1"].map(q), &to).unwrap();
                whole = Some(match whole {
                    None => cube,
                    Some(sum) => {
                        let dec = &mut Decider::default();
                        match boolean(&mut m, sum, cube, BoolOp::Unite, dec) {
                            Ok(sum) => sum.body,
                            // On the way two cubes may meet along an edge only.
                            Err(_) => return None,
                        }
                    }
                });
            }
            whole
        });
        let (Some(a), Some(b)) = (a, b) else {
            *tally.entry("not built".into()).or_default() += 1;
            continue;
        };
        for bound in [None, Some("1e-6")] {
            let a = bound.map_or(a, |mm| imported(&mut m, a, mm));
            let (got, work, _) = relation(&m, a, b);
            let said = got
                .as_ref()
                .map_or("undecided".into(), |got| format!("{got:?}"));
            let kind = if bound.is_some() { "bounded" } else { "exact" };
            *tally.entry(format!("{kind} {want:?}: {said}")).or_default() += 1;
            if got != Ok(want) && (bound.is_none() || got.is_ok()) {
                wrong.push(format!("{case}, {bound:?}: {want:?} but {got:?} {work}"));
            }
        }
        let [a0, b0] = [a, b];
        let [a, b] = placed(&mut m, a, b, FIT);
        let (got, work, _) = relation_within(&m, a, b, &contact_tolerance());
        let said = got
            .as_ref()
            .map_or("undecided".into(), |got| format!("{got:?}"));
        *tally.entry(format!("to fit {want:?}: {said}")).or_default() += 1;
        if got != Ok(want) {
            wrong.push(format!("{case}, to fit: {want:?} but {got:?} {work}"));
        }
        // Off along every axis by more than the tolerance, nothing touches.
        if want == Touch {
            let off = [0, 1, 2].map(|i| if case >> i & 1 == 0 { 1.3e-6 } else { -1.3e-6 });
            let [a, b] = placed(&mut m, a0, b0, off);
            let (got, work, _) = relation_within(&m, a, b, &contact_tolerance());
            let said = got
                .as_ref()
                .map_or("undecided".into(), |got| format!("{got:?}"));
            *tally.entry(format!("just off: {said}")).or_default() += 1;
            if got == Ok(Touch) {
                wrong.push(format!("{case}, off by {off:?}: {got:?} {work}"));
            }
        }
    }
    println!("cubes: {tally:?}");
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
