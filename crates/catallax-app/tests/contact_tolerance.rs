//! Parts that are made to fit are placed in binary64, so no contact is exact to
//! the last digit. With a tolerance they touch all the same, in every place at
//! once, and nothing thicker than the tolerance ever reads as a touch.
use catallax_app::queries::{
    BodyRelation, CONTACT_WITHIN, body_relation, body_relation_within, contact_faces,
    contact_tolerance,
};
use catallax_boolean::{BoolOp, boolean};
use catallax_features::evaluate;
use catallax_measure::Accuracy;
use catallax_numbers::{BoundKind, Decider, Mark, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Isometry, Pose, RVector3, Rotation};
use catallax_topology::{BodyId, Model, block, cone, cylinder, sphere, torus, transformed_body};
use serde_json::Value;

mod spline_parts;

type V = [f64; 3];
type Turn = [f64; 4];

fn exact(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap()
}

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

/// A binary64 quaternion for a turn about an axis, as an application stores it.
fn about(axis: V, angle: f64) -> Turn {
    let long = axis.iter().map(|v| v * v).sum::<f64>().sqrt();
    let (sin, cos) = (angle / 2.0).sin_cos();
    [
        cos,
        axis[0] / long * sin,
        axis[1] / long * sin,
        axis[2] / long * sin,
    ]
}

/// One turn after another, in binary64.
fn after(a: Turn, b: Turn) -> Turn {
    let ([w, x, y, z], [p, q, r, s]) = (a, b);
    [
        w * p - x * q - y * r - z * s,
        w * q + x * p + y * s - z * r,
        w * r - x * s + y * p + z * q,
        w * s + x * r - y * q + z * p,
    ]
}

/// A vector turned, in binary64.
fn carried(turn: Turn, v: V) -> V {
    let [w, x, y, z] = turn;
    let full = after(after(turn, [0.0, v[0], v[1], v[2]]), [w, -x, -y, -z]);
    [full[1], full[2], full[3]]
}

fn pose(turn: Turn, to: V) -> Pose {
    let [w, x, y, z] = turn.map(exact);
    let [a, b, c] = to.map(exact);
    Pose::from_rational(
        Rotation::from_quaternion(w, x, y, z).unwrap(),
        RVector3::new(a, b, c),
    )
}

/// What a list of the faces in contact may cost. Three leaning pins used all of
/// this and were refused when every pair of faces was asked where it meets.
const LISTED: u64 = 20_000_000;

const STILL: Turn = [1.0, 0.0, 0.0, 0.0];

fn cut(model: &mut Model, a: BodyId, b: BodyId) -> BodyId {
    boolean(model, a, b, BoolOp::Subtract, &mut Decider::default())
        .unwrap()
        .body
}

fn join(model: &mut Model, a: BodyId, b: BodyId) -> BodyId {
    boolean(model, a, b, BoolOp::Unite, &mut Decider::default())
        .unwrap()
        .body
}

fn bar(model: &mut Model, radius: f64, long: f64, to: V) -> BodyId {
    cylinder(model, exact(radius), exact(long), &pose(STILL, to)).unwrap()
}

fn slab(model: &mut Model, size: V, to: V) -> BodyId {
    block(model, size.map(exact), &pose(STILL, to)).unwrap()
}

/// A block with a hole of this outline through it, and a plug that fills six of its
/// ten millimetres and lies on it with a wider head.
fn socket_and_headed_plug(corners: &[[f64; 2]], head: f64) -> (Model, BodyId, BodyId) {
    let outline = straight(corners);
    let around = straight(&[[-15.0, -15.0], [15.0, -15.0], [15.0, 15.0], [-15.0, 15.0]]);
    let (mut m, socket, stem) = prisms(
        (10.0, &around, std::slice::from_ref(&outline)),
        (6.0, &outline),
    );
    let raised = Isometry::from(&pose(STILL, [0.0, 0.0, 4.0]));
    let stem = transformed_body(&mut m, stem, &raised, Clone::clone);
    let head = bar(&mut m, head, 4.0, [0.0, 0.0, 10.0]);
    let plug = join(&mut m, head, stem);
    (m, socket, plug)
}

/// Points evenly round a circle, the first on the first axis.
fn corners(count: u32, radius: f64) -> Vec<[f64; 2]> {
    let angle = |k: u32| std::f64::consts::TAU * f64::from(k) / f64::from(count);
    (0..count)
        .map(|k| [radius * angle(k).cos(), radius * angle(k).sin()])
        .collect()
}

/// Two prisms of a recipe, the first with a hole of the second's outline.
fn socket_and_plug(outline: &[Value]) -> (Model, BodyId, BodyId) {
    let around = straight(&[[-15.0, -15.0], [15.0, -15.0], [15.0, 15.0], [-15.0, 15.0]]);
    prisms((10.0, &around, &[outline.to_vec()]), (14.0, outline))
}

fn straight(points: &[[f64; 2]]) -> Vec<Value> {
    (0..points.len())
        .map(|i| spline_parts::line(points[i], points[(i + 1) % points.len()]))
        .collect()
}

/// Two prisms of one recipe, each with its height and its outline, the first
/// with holes.
fn prisms(
    (high, outline, holes): (f64, &[Value], &[Vec<Value>]),
    (other, second): (f64, &[Value]),
) -> (Model, BodyId, BodyId) {
    use spline_parts::{part, prism};
    let mut steps = prism("a", high, outline, holes).to_vec();
    steps.extend(prism("b", other, second, &[]));
    let recipe = catallax_app::soliddraft::convert(&part(steps, "b")).unwrap();
    let built = evaluate(&recipe.recipe, &mut Decider::default()).unwrap();
    let [a, b] = ["a", "b"].map(|name| built.bodies[&StepId::new(name).unwrap()]);
    (built.model, a, b)
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Got {
    Exact,
    Within,
    Apart,
    Overlap,
}

fn ask(model: &Model, a: BodyId, b: BodyId, tolerance: &Rational) -> (Result<Got, String>, String) {
    let clock = std::time::Instant::now();
    let (answer, work) = with_operation_budget(catallax_app::DEFAULT_BUILD_WORK, || {
        let accuracy = Accuracy::default();
        body_relation_within(model, a, b, tolerance, &accuracy, &mut Decider::default())
    });
    let mut bound = String::new();
    let got = answer
        .map_err(|e| e.refusal.to_string())
        .map(|answer| match answer.value {
            BodyRelation::Contact => {
                match answer.marks.iter().find(|mark| mark.code == CONTACT_WITHIN) {
                    Some(mark) => {
                        // The tolerance and the rounding of coordinates, no more.
                        assert!(mark.bound <= tolerance + &q("1e-7"));
                        bound = mark.bound.to_decimal_bounds(3).1;
                        Got::Within
                    }
                    None => Got::Exact,
                }
            }
            BodyRelation::Clear { .. } => Got::Apart,
            BodyRelation::Clash { .. } => Got::Overlap,
        });
    let spent = format!(
        "{bound} work {} {:.2} s",
        work.used,
        clock.elapsed().as_secs_f64()
    );
    (got, spent)
}

/// Parts that fit, each with places of the second one, straight and leaning. The
/// placements are worked out in binary64, and radii and widths may differ in
/// the last digit.
#[test]
fn parts_that_fit_touch_wherever_they_are_placed() {
    use std::f64::consts::TAU;
    let mut cases: Vec<(String, Model, BodyId, BodyId, Turn, V)> = Vec::new();

    let round = |k: usize| {
        let angle = TAU * k as f64 / 3.0;
        [12.0 * angle.cos(), 12.0 * angle.sin()]
    };
    for pitch in 0..3 {
        let mut m = Model::new();
        let mut plate = slab(&mut m, [40.0, 40.0, 12.3], [-20.0, -20.0, 0.0]);
        let mut lid = bar(&mut m, 18.0, 4.0, [0.0, 0.0, 0.0]);
        for k in 0..3 {
            let [x, y] = round(k);
            let hole = bar(&mut m, 2.0, 12.3, [x, y, 0.0]);
            plate = cut(&mut m, plate, hole);
            let pin = bar(&mut m, 2.0, 5.0, [x, y, -5.0]);
            lid = join(&mut m, lid, pin);
        }
        let turn = about([0.0, 0.0, 1.0], TAU * f64::from(pitch) / 3.0);
        cases.push((
            format!("three pins, {pitch} on"),
            m,
            plate,
            lid,
            turn,
            [0.0, 0.0, 12.3],
        ));
    }
    for (head, sides) in [(false, 1), (false, 3), (true, 0), (true, 1), (true, 3)] {
        let corners = corners(6, 5.0);
        let (m, socket, plug) = if head {
            socket_and_headed_plug(&corners, 8.0)
        } else {
            socket_and_plug(&straight(&corners))
        };
        let turn = about([0.0, 0.0, 1.0], TAU * f64::from(sides) / 6.0);
        let name = format!("hexagon, {sides} on, with a head: {head}");
        cases.push((name, m, socket, plug, turn, [0.0; 3]));
    }
    for angle in [0.0, 0.3, 1.0, 2.2_f64] {
        let mut m = Model::new();
        let one = bar(&mut m, 5.0, 20.0, [0.0; 3]);
        let to = [10.0 * angle.cos(), 10.0 * angle.sin(), 0.0];
        cases.push((format!("two bars at {angle}"), m, one, one, STILL, to));
    }
    for angle in [0.4, 1.4_f64] {
        let mut m = Model::new();
        let plate = slab(&mut m, [80.0, 60.0, 12.3], [-40.0, -30.0, 0.0]);
        let rod = bar(&mut m, 5.0, 20.0, [0.0, 0.0, -10.0]);
        let lying = after(
            about([0.0, 0.0, 1.0], angle),
            about([1.0, 0.0, 0.0], TAU / 4.0),
        );
        cases.push((
            format!("a bar on a plate at {angle}"),
            m,
            plate,
            rod,
            lying,
            [0.0, 0.0, 17.3],
        ));
    }
    {
        let mut m = Model::new();
        let plate = slab(&mut m, [40.0, 40.0, 12.0], [-20.0, -20.0, -12.0]);
        let slot = slab(&mut m, [6.1, 40.0, 3.5], [-3.05, -20.0, -3.5]);
        let plate = cut(&mut m, plate, slot);
        let key = slab(&mut m, [6.1_f64.next_up(), 20.0, 6.0], [-3.05, -10.0, 0.0]);
        cases.push((
            "a key in its slot".into(),
            m,
            plate,
            key,
            STILL,
            [0.0, 0.0, -3.5],
        ));
    }
    {
        let mut m = Model::new();
        let plate = slab(&mut m, [40.0, 40.0, 12.0], [-20.0, -20.0, 0.0]);
        let hole = bar(&mut m, 10.1, 12.0, [0.0; 3]);
        let plate = cut(&mut m, plate, hole);
        let shaft = bar(&mut m, 10.1_f64.next_up(), 30.0, [0.0, 0.0, -9.0]);
        cases.push((
            "a shaft in its bore".into(),
            m,
            plate,
            shaft,
            STILL,
            [0.0; 3],
        ));
    }

    let lean = about([1.0, 2.0, 3.0], 0.7);
    let from = [0.1, 0.2, 0.3];
    let mut wrong = Vec::new();
    for (name, model, a, b, turn, to) in &mut cases {
        for (way, whole) in [("straight", STILL), ("leaning", lean)] {
            let shift = carried(whole, *to);
            let at = [0, 1, 2].map(|i| from[i] + shift[i]);
            let place = |model: &mut Model, body: BodyId, pose: Pose| {
                transformed_body(model, body, &Isometry::from(&pose), Clone::clone)
            };
            let first = place(model, *a, pose(whole, from));
            let second = place(model, *b, pose(after(whole, *turn), at));
            let (got, spent) = ask(model, first, second, &contact_tolerance());
            println!("{name}, {way}: {got:?} {spent}");
            if !matches!(got, Ok(Got::Exact | Got::Within)) {
                wrong.push(format!("{name}, {way}: {got:?} {spent}"));
            }
            // An application asks next which faces have an area in common.
            let (faces, work) = with_operation_budget(LISTED, || {
                contact_faces(model, first, second, &mut Decider::default())
            });
            println!("{name}, {way}: faces listed, work {}", work.used);
            if let Err(refused) = faces {
                wrong.push(format!("{name}, {way}, faces: {}", refused.refusal));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Round parts that are off sideways as well: a ring on a pin and a plug in a
/// countersink. Their faces come nearest along a circle that neither has a
/// corner or an edge on.
#[test]
fn shifted_round_parts_touch_up_to_the_tolerance() {
    let mut m = Model::new();
    let still = pose(STILL, [0.0; 3]);
    let ring = torus(&mut m, q("10"), q("2"), &still).unwrap();
    let low = pose(STILL, [0.0, 0.0, -12.0]);
    let mut pin = |more: &str| cylinder(&mut m, &q("8") + &q(more), q("25"), &low).unwrap();
    let [fits, over, under, thick] = ["0", "3e-6", "-3e-6", "8e-7"].map(&mut pin);
    let plate = slab(&mut m, [40.0, 40.0, 5.0], [-20.0, -20.0, 0.0]);
    let plug = cone(&mut m, q("4"), q("9"), q("5"), &still).unwrap();
    let sunk = cut(&mut m, plate, plug);
    let mut wrong = Vec::new();
    for (name, a, b, by, want) in [
        (
            "a ring on its pin",
            fits,
            ring,
            [3e-7, -2e-7, 1.0],
            Got::Within,
        ),
        (
            "a ring on a thick pin",
            over,
            ring,
            [3e-7, -2e-7, 1.0],
            Got::Overlap,
        ),
        // Neither is more than the tolerance, and both together are.
        (
            "a ring aside on a pin a little thick",
            thick,
            ring,
            [6e-7, 6e-7, 1.0],
            Got::Overlap,
        ),
        (
            "a ring on a thin pin",
            under,
            ring,
            [3e-7, -2e-7, 1.0],
            Got::Apart,
        ),
        (
            "a plug that fits",
            sunk,
            plug,
            [3e-7, -2e-7, 1e-7],
            Got::Within,
        ),
        (
            "a plug too deep",
            sunk,
            plug,
            [3e-7, -2e-7, -5e-6],
            Got::Overlap,
        ),
        (
            "a plug too high",
            sunk,
            plug,
            [3e-7, -2e-7, 5e-6],
            Got::Apart,
        ),
    ] {
        for (way, whole) in [
            ("straight", STILL),
            ("leaning", about([1.0, 2.0, 3.0], 0.7)),
        ] {
            let whole = Isometry::from(&pose(whole, [30.0, -7.0, 11.0]));
            let off = Isometry::from(&pose(STILL, by)).then(&whole);
            let [a, b] = [(a, &whole), (b, &off)]
                .map(|(body, map)| transformed_body(&mut m, body, map, Clone::clone));
            let (got, spent) = ask(&m, a, b, &contact_tolerance());
            println!("{name}, {way}: {got:?} {spent}");
            // Parts that miss by so little may stay undecided, but never touch.
            let open = want != Got::Within && got.is_err();
            if got != Ok(want) && !open {
                wrong.push(format!("{name}, {way}: {got:?} {spent}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Two parts joined by a neck of about the size of rounding are one part. It
/// overlaps each of the two, and another such pair that has one of them, however
/// thin the neck.
#[test]
fn what_shares_a_whole_part_overlaps_it() {
    let mut wrong = Vec::new();
    let lean = Isometry::from(&pose(about([1.0, 2.0, 3.0], 0.7), [0.1, 0.2, 0.3]));
    for kind in ["cube", "ball", "rod"] {
        for lap in [2.0_f64.powi(-49), 1e-12, 1e-7, 5e-7, 1e-3, 2.0] {
            let mut m = Model::new();
            let part = |m: &mut Model, by: f64| match kind {
                "cube" => slab(m, [10.0; 3], [by, by, 0.0]),
                "ball" => sphere(m, q("5"), &pose(STILL, [by, 0.0, 0.0])).unwrap(),
                _ => bar(m, 5.0, 10.0, [by, 0.0, 0.0]),
            };
            let alone = part(&mut m, 0.0);
            let [right, left] = [10.0 - lap, lap - 10.0].map(|by| {
                let (first, second) = (part(&mut m, 0.0), part(&mut m, by));
                join(&mut m, first, second)
            });
            for (way, whole) in [("straight", None), ("leaning", Some(&lean))] {
                let [alone, right, left] = [alone, right, left].map(|body| {
                    whole.map_or(body, |map| {
                        transformed_body(&mut m, body, map, Clone::clone)
                    })
                });
                for (name, a, b) in [
                    ("both, one", right, alone),
                    ("one, both", alone, right),
                    ("both, both", right, left),
                    ("both, both the other way", left, right),
                ] {
                    let (got, spent) = ask(&m, a, b, &contact_tolerance());
                    println!("{kind} by {lap:.1e}, {way}, {name}: {got:?} {spent}");
                    if got != Ok(Got::Overlap) {
                        wrong.push(format!(
                            "{kind} by {lap:.1e}, {way}, {name}: {got:?} {spent}"
                        ));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Just under the tolerance is a touch, and just over it is none, near the
/// origin, leaning, and for parts drawn 10 km out.
#[test]
fn the_tolerance_is_where_a_touch_ends() {
    let mut wrong = Vec::new();
    for far in [0.0, 1e7] {
        let mut m = Model::new();
        let flat = slab(&mut m, [40.0, 40.0, 10.0], [far - 20.0, -20.0, -10.0]);
        let cube = slab(&mut m, [10.0, 10.0, 10.0], [far, 0.0, 0.0]);
        let ball = sphere(&mut m, q("5"), &pose(STILL, [far, 1.0, 5.0])).unwrap();
        let lying = about([1.0, 0.0, 0.0], std::f64::consts::TAU / 4.0);
        let rod = cylinder(&mut m, q("5"), q("12"), &pose(lying, [far, 3.0, 5.0])).unwrap();
        let hole = bar(&mut m, 5.0, 10.0, [far, 0.0, -10.0]);
        let bored = cut(&mut m, flat, hole);
        for (way, whole) in [
            ("straight", STILL),
            ("leaning", about([3.0, -1.0, 2.0], 1.1)),
        ] {
            let whole = Isometry::from(&pose(whole, [0.0; 3]));
            for (name, body) in [("cube", cube), ("ball", ball), ("rod", rod)] {
                for (off, want) in [
                    ("0.95e-6", Got::Within),
                    ("-0.95e-6", Got::Within),
                    ("1.1e-6", Got::Apart),
                    ("-1.1e-6", Got::Overlap),
                ] {
                    let by = RVector3::new(q("0"), q("0"), q(off));
                    let raised = Isometry::translation(by).then(&whole);
                    let a = transformed_body(&mut m, flat, &whole, Clone::clone);
                    let b = transformed_body(&mut m, body, &raised, Clone::clone);
                    let (got, spent) = ask(&m, a, b, &contact_tolerance());
                    println!("{name} at {far}, {way}, {off}: {got:?} {spent}");
                    // A round part a little too deep may stay undecided. It is
                    // no touch either way.
                    let sliver = want == Got::Overlap && name != "cube" && got.is_err();
                    if got != Ok(want) && !sliver {
                        wrong.push(format!("{name} at {far}, {way}, {off}: {got:?} {spent}"));
                    }
                    let plain =
                        body_relation(&m, a, b, &Accuracy::default(), &mut Decider::default());
                    if plain.is_ok_and(|x| matches!(x.value, BodyRelation::Contact)) {
                        wrong.push(format!("{name} at {far}, {way}, {off}: exact contact"));
                    }
                }
            }
            // Two radii the tolerance apart, and one more than that.
            for (more, touches) in [("0.95e-6", true), ("1.1e-6", false)] {
                let pose = pose(STILL, [far, 0.0, -20.0]);
                let shaft = cylinder(&mut m, &q("5") + &q(more), q("30"), &pose).unwrap();
                let a = transformed_body(&mut m, bored, &whole, Clone::clone);
                let b = transformed_body(&mut m, shaft, &whole, Clone::clone);
                let (got, spent) = ask(&m, a, b, &contact_tolerance());
                println!("shaft at {far}, {way}, {more}: {got:?} {spent}");
                if (got == Ok(Got::Within)) != touches || got == Ok(Got::Apart) {
                    wrong.push(format!("shaft at {far}, {way}, {more}: {got:?} {spent}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Faces of every kind on each other, each by a little more and a little less,
/// the parts in either order. Nothing here is a case of its own to the rule: a
/// ball in its cup, a pin that leans in its bore, a drilled and a flatted shaft
/// lying on a plate, splines on splines, and a cover from another program.
#[test]
fn what_fits_touches_and_what_is_too_deep_does_not() {
    use spline_parts::{line, spline};
    let quarter = std::f64::consts::TAU / 4.0;
    let mut parts: Vec<(Model, BodyId, BodyId)> = Vec::new();
    let mut cases: Vec<(String, usize, Turn, V, bool)> = Vec::new();
    let mut add = |name: &str, pair: (Model, BodyId, BodyId), places: &[(Turn, V, bool)]| {
        for (turn, to, fits) in places {
            cases.push((format!("{name} {to:?}"), parts.len(), *turn, *to, *fits));
        }
        parts.push(pair);
    };

    let mut m = Model::new();
    let ball = sphere(&mut m, q("5"), &pose(STILL, [0.0; 3])).unwrap();
    let plate = slab(&mut m, [40.0, 40.0, 10.0], [-20.0, -20.0, -10.0]);
    let cup = cut(&mut m, plate, ball);
    let off = |d: f64| [d, -d, d / 2.0];
    let places = [0.0, 1e-12, 2e-7].map(|d| (STILL, off(d), true));
    add("a ball in its cup", (m.clone(), cup, ball), &places);
    add(
        "a ball too deep",
        (m, cup, ball),
        &[(STILL, [3e-6, 0.0, 0.0], false)],
    );

    for long in [5.0, 100.0] {
        let mut m = Model::new();
        let low = [0.0, 0.0, -long / 2.0];
        let wide = slab(&mut m, [40.0, 40.0, long], [-20.0, -20.0, -long / 2.0]);
        let hole = bar(&mut m, 5.0, long, low);
        let bored = cut(&mut m, wide, hole);
        let pin = bar(&mut m, 5.0, long + 10.0, [0.0, 0.0, -long / 2.0 - 5.0]);
        let lean = |by: f64| about([1.0, 0.0, 0.0], by);
        let places = [
            (lean(3e-9), [0.0; 3], true),
            (lean(1.5e-8), [0.0; 3], true),
            (STILL, [9.5e-7, 0.0, 0.0], true),
            (STILL, [3e-6, 0.0, 0.0], false),
        ];
        add(&format!("a pin through {long}"), (m, bored, pin), &places);
    }

    for (name, side) in [("a flatted rod", 3.0), ("a drilled rod", 0.0)] {
        let mut m = Model::new();
        let plate = slab(&mut m, [40.0, 40.0, 10.0], [-20.0, -20.0, -10.0]);
        let rod = bar(&mut m, 5.0, 5.0, [0.0, 0.0, -2.5]);
        let rod = if side > 0.0 {
            let shave = slab(&mut m, [20.0, 20.0, 5.0], [-10.0, side, -2.5]);
            cut(&mut m, rod, shave)
        } else {
            let across = pose(about([0.0, 1.0, 0.0], quarter), [-10.0, 0.0, 0.0]);
            let drill = cylinder(&mut m, q("1"), q("20"), &across).unwrap();
            cut(&mut m, rod, drill)
        };
        let lying = after(about([0.0, 0.0, 1.0], 0.4), about([1.0, 0.0, 0.0], quarter));
        let tilted = after(about([0.0, 1.0, 0.0], 1.5e-7), lying);
        let places = [
            (lying, [0.0, 0.0, 5.0], true),
            (tilted, [0.0, 0.0, 5.0], true),
            (lying, [0.0, 0.0, 5.0 - 3e-6], false),
        ];
        add(name, (m, plate, rod), &places);
    }

    let outline = [
        spline([[-5.0, -5.0], [-2.0, -7.0], [2.0, -3.0], [5.0, -5.0]]),
        line([5.0, -5.0], [5.0, 5.0]),
        spline([[5.0, 5.0], [2.0, 7.0], [-2.0, 3.0], [-5.0, 5.0]]),
        line([-5.0, 5.0], [-5.0, -5.0]),
    ];
    let half = about([0.0, 0.0, 1.0], 2.0 * quarter);
    let places = [
        (STILL, [0.0; 3], true),
        (STILL, [1e-13, 1e-13, 0.0], true),
        (STILL, [1e-7, 1e-7, 0.0], true),
        (half, [0.0; 3], true),
        (STILL, [0.0, 3e-6, 0.0], false),
    ];
    add("a spline plug", socket_and_plug(&outline), &places);

    // A sharp stem and a hollow one under a head.
    let arrow = vec![[-4.0, -5.0], [6.0, 0.0], [-4.0, 5.0], [-1.0, 0.0]];
    for (name, corners) in [("a triangle", corners(3, 6.0)), ("an arrow", arrow)] {
        let places = [
            (STILL, [3e-7, -2e-7, 4e-7], true),
            (STILL, [-3e-7, 2e-7, -4e-7], true),
            (about([1.0, 1.0, 1.0], 3e-8), [0.0; 3], true),
            (STILL, [0.0, 0.0, -3e-6], false),
            (STILL, [3e-6, 0.0, 0.0], false),
        ];
        let name = format!("{name} with a head");
        add(&name, socket_and_headed_plug(&corners, 9.0), &places);
    }

    let wall = [[0.0, -8.0], [3.0, -3.0], [-3.0, 3.0], [0.0, 8.0]];
    let back = [wall[3], wall[2], wall[1], wall[0]];
    let mut left = straight(&[wall[3], [-10.0, 8.0], [-10.0, -8.0], wall[0]]);
    left[3] = spline(wall);
    let mut right = straight(&[wall[0], [10.0, -8.0], [10.0, 8.0], wall[3]]);
    right[3] = spline(back);
    let places = [
        (STILL, [-5e-7, 0.0, 0.0], true),
        (STILL, [5e-7, 0.0, 0.0], true),
        (STILL, [0.0, 5e-7, 0.0], true),
        (STILL, [-3e-6, 0.0, 0.0], false),
    ];
    add(
        "a wall on a wall",
        prisms((10.0, &left, &[]), (10.0, &right)),
        &places,
    );

    // The cover's faces may be this far from the ones they stand for.
    let mut m = Model::new();
    let plate = slab(&mut m, [40.0, 40.0, 10.0], [-20.0, -20.0, -10.0]);
    let cover = slab(&mut m, [10.0, 10.0, 10.0], [-5.0, -5.0, 0.0]);
    let mut marked = m.body(cover).clone();
    marked.marks.push(Mark::new(
        "import.incidence-repair",
        BoundKind::Distance,
        q("1e-8"),
        "a repaired edge",
    ));
    let cover = m.add_body(marked);
    let places = [5e-8, 5e-7, 9e-7, -5e-7].map(|z| (STILL, [0.0, 0.0, z], true));
    add("a cover from a file", (m.clone(), plate, cover), &places);
    add(
        "a cover too deep",
        (m, plate, cover),
        &[(STILL, [0.0, 0.0, -3e-6], false)],
    );

    let from = [0.1, 0.2, 0.3];
    let mut wrong = Vec::new();
    for (name, pair, turn, to, fits) in &cases {
        let (model, a, b) = &mut parts[*pair];
        for (way, whole) in [
            ("straight", STILL),
            ("leaning", about([1.0, 2.0, 3.0], 0.7)),
        ] {
            let shift = carried(whole, *to);
            let at = [0, 1, 2].map(|i| from[i] + shift[i]);
            let first = Isometry::from(&pose(whole, from));
            let second = Isometry::from(&pose(after(whole, *turn), at));
            let x = transformed_body(model, *a, &first, Clone::clone);
            let y = transformed_body(model, *b, &second, Clone::clone);
            for (order, x, y) in [("", x, y), (", the other first", y, x)] {
                let (got, spent) = ask(model, x, y, &contact_tolerance());
                println!("{name}, {way}{order}: {got:?} {spent}");
                // Placed as they were cut, these meet to the last digit.
                let same = to.iter().chain(&turn[1..]).all(|x| x.abs() < 1e-15);
                let right = match got {
                    Ok(Got::Within) => *fits && !same,
                    Ok(Got::Exact) => *fits,
                    Ok(Got::Overlap) => !fits,
                    Ok(Got::Apart) | Err(_) => false,
                };
                if !right {
                    wrong.push(format!("{name}, {way}{order}: {got:?} {spent}"));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}
