//! A stated box holds the body, and every measure of a moved copy is its source's.
//! The parts are those that an independent check of this rule used, turned by
//! angles and by random fractions, mirrored, and copied from copies.

mod spline_parts;

use catallax_app::queries::{BodyRelation, body_relation};
use catallax_features::{Built, evaluate};
use catallax_measure::{Accuracy, BoundingBox, Enclosure, bounding_box};
use catallax_numbers::{
    Decider, OperationWork, Outcome, Rational, Real, StrictSign, with_operation_budget,
};
use catallax_recipe::Recipe;
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation};
use catallax_topology::{BodyId, Model, transformed_body};
use serde_json::{Value, json};
use spline_parts::*;
use std::f64::consts::PI;

fn native(steps: Vec<Value>, result: &str) -> Recipe {
    let recipe = json!({
        "format": "catallax-recipe/3", "name": "part", "steps": steps, "result": result
    });
    Recipe::parse(&recipe.to_string()).unwrap()
}

fn flat(z: &str) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", z]})
}

/// A block of 20 x 20 x 10 and a boss with four spline walls, from `from` up.
fn bossed(from: &str, height: &str) -> Recipe {
    let side = |id: &str, controls: [[&str; 2]; 2], to: [&str; 2]| json!({"kind": "bezier", "id": id, "controls": controls, "to": to});
    let outline = [
        side("a", [["8", "3"], ["12", "3"]], ["15", "5"]),
        side("b", [["17", "9"], ["17", "11"]], ["15", "15"]),
        side("c", [["12", "17"], ["8", "17"]], ["5", "15"]),
        side("d", [["3", "11"], ["3", "9"]], ["5", "5"]),
    ];
    native(
        vec![
            json!({"id": "block", "op": "block", "size": ["20", "20", "10"], "pose": flat("0")}),
            json!({"id": "drawn", "op": "sketch", "plane": flat(from), "loops": [outline]}),
            json!({"id": "boss", "op": "extrude", "profile": "drawn", "distance": height}),
            json!({"id": "part", "op": "boolean", "kind": "union", "target": "block", "tool": "boss"}),
        ],
        "part",
    )
}

/// A plate on a foot. No wall is a spline.
fn footed() -> Recipe {
    let foot = json!({"rotation": ["1", "0", "0", "0"], "translation": ["7", "7", "0"]});
    native(
        vec![
            json!({"id": "plate", "op": "block", "size": ["20", "20", "2"], "pose": flat("10")}),
            json!({"id": "foot", "op": "block", "size": ["6", "6", "10"], "pose": foot}),
            json!({"id": "part", "op": "boolean", "kind": "union", "target": "plate", "tool": "foot"}),
        ],
        "part",
    )
}

/// Circles about one centre, extruded: rings within rings.
fn rings(radii: &[u32], height: &str) -> Recipe {
    let loops: Vec<Value> = radii
        .iter()
        .enumerate()
        .map(|(i, r)| {
            json!([{"kind": "circle", "id": format!("c{i}"), "centre": ["0", "0"], "radius": r.to_string()}])
        })
        .collect();
    native(
        vec![
            json!({"id": "drawn", "op": "sketch", "plane": flat("0"), "loops": loops}),
            json!({"id": "part", "op": "extrude", "profile": "drawn", "distance": height}),
        ],
        "part",
    )
}

fn wheel(outline: &[Value]) -> Recipe {
    let mut steps = prism("wheel", 20.0, outline, &[]).to_vec();
    steps.extend(bore("wheel"));
    let source = part(steps, "cut");
    catallax_app::soliddraft::convert(&source).unwrap().recipe
}

/// A gear with straight flanks, four lines to a tooth.
fn straight_gear(teeth: usize) -> Vec<Value> {
    let step = 2.0 * PI / teeth as f64;
    let corner = |i: usize| -> P {
        let tooth = (i / 4) as f64 + [0.0, 0.2, 0.5, 0.7][i % 4];
        let radius = teeth as f64 + if i % 4 < 2 { 0.0 } else { -2.25 };
        turned([radius, 0.0], step * tooth).map(|x| (x * 1000.0).round() / 1000.0)
    };
    let count = 4 * teeth;
    (0..count)
        .map(|i| line(corner(i), corner((i + 1) % count)))
        .collect()
}

fn whole(x: i64, y: i64, z: i64) -> RVector3 {
    RVector3::new(x.into(), y.into(), z.into())
}

/// A turn by whole degrees about an axis through the origin.
fn degrees(axis: [i64; 3], angle: i64) -> Isometry {
    let origin = RPoint3::new(0.into(), 0.into(), 0.into());
    let [x, y, z] = axis;
    Isometry::around_axis(
        &origin,
        &whole(x, y, z),
        &angle.into(),
        &mut Decider::default(),
    )
    .unwrap()
}

fn shift(x: i64, y: i64, z: i64) -> Isometry {
    Isometry::translation(whole(x, y, z))
}

fn asked<T>(run: impl FnOnce() -> T) -> (T, OperationWork) {
    with_operation_budget(WORK, run)
}

/// Whether `a <= b`, decided exactly.
fn at_most(a: &Real, b: &Real) -> bool {
    match Decider::default().sign(&(b - a)) {
        Outcome::Proven(sign) => sign == StrictSign::Positive,
        Outcome::ProvenCoincident(_) => true,
        other => panic!("undecided: {other:?}"),
    }
}

/// The box of a body on one request's allowance, with no mark, and with every vertex
/// in it to the last digit.
fn boxed(name: &str, model: &Model, body: BodyId) -> BoundingBox {
    let accuracy = Accuracy::default();
    let (answer, work) = asked(|| bounding_box(model, body, &accuracy, &mut Decider::default()));
    let answer = answer.unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"));
    assert!(
        !work.exhausted && answer.marks.is_empty(),
        "{name}: {:?}, {work:?}",
        answer.marks
    );
    let found = answer.value.unwrap();
    for vertex in model.vertices_of_body(body) {
        let p = model.geom().position(model.vertex(vertex).point);
        for (axis, x) in [&p.x, &p.y, &p.z].into_iter().enumerate() {
            let low = Real::from(found.min[axis].clone());
            let high = Real::from(found.max[axis].clone());
            assert!(at_most(&low, x) && at_most(x, &high), "{name}, axis {axis}");
        }
    }
    found
}

/// The box against a display, whose corners are on the body to rounding and whose
/// triangles are within its tolerance of it.
fn fits(name: &str, model: &Model, body: BodyId, found: &BoundingBox) {
    let options = catallax_mesh::MeshOptions::default();
    let mesh = catallax_mesh::mesh_body(model, body, &options, &mut Decider::default()).unwrap();
    let near = options.chord_tolerance.to_f64_nearest();
    for axis in 0..3 {
        let at = mesh.value.positions.iter().map(|p| p[axis]);
        let (low, high) = at.fold((f64::MAX, f64::MIN), |(a, b), x| (a.min(x), b.max(x)));
        let [min, max] = [&found.min, &found.max].map(|end| end[axis].to_f64_nearest());
        let rounding = 1e-9;
        assert!(
            min <= low + rounding && low <= min + near + rounding,
            "{name}: {min} and {low}"
        );
        assert!(
            high <= max + rounding && max <= high + near + rounding,
            "{name}: {high} and {max}"
        );
    }
}

fn overlap(name: &str, a: &Enclosure, b: &Enclosure) {
    assert!(a.lo <= b.hi && b.lo <= a.hi, "{name}: {a:?} is not {b:?}");
}

/// Every measure that takes a whole body, each on one request's allowance, and all
/// the same answer.
fn weighed(name: &str, model: &Model, body: BodyId) -> catallax_measure::MassProperties {
    use catallax_measure as m;
    let accuracy = Accuracy::default();
    let dec = &mut Decider::default();
    macro_rules! ask {
        ($what:ident) => {{
            let (answer, work) = asked(|| m::$what(model, body, &accuracy, dec));
            assert!(!work.exhausted, "{name}, {}", stringify!($what));
            let answer = answer.unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"));
            assert!(
                answer.marks.is_empty(),
                "{name}, {}: {:?}",
                stringify!($what),
                answer.marks
            );
            answer.value
        }};
    }
    let all = ask!(mass_properties);
    let three = ask!(volume_area_centroid);
    let centre = all.centroid.as_ref().unwrap();
    for volume in [&three.volume, &ask!(volume)] {
        overlap(name, volume, &all.volume);
    }
    for area in [&three.area, &ask!(area)] {
        overlap(name, area, &all.area);
    }
    for other in [three.centroid.unwrap(), ask!(centroid).unwrap()] {
        for (a, b) in other.iter().zip(centre) {
            overlap(name, a, b);
        }
    }
    let tensor = ask!(inertia).unwrap();
    for (a, b) in tensor
        .iter()
        .flatten()
        .zip(all.inertia.iter().flatten().flatten())
    {
        overlap(name, a, b);
    }
    all
}

/// Whether the measures of a copy are its source's, moved.
fn follows(
    name: &str,
    own: &catallax_measure::MassProperties,
    copy: &catallax_measure::MassProperties,
    map: &Isometry,
) {
    assert_eq!(
        (&own.volume, &own.area),
        (&copy.volume, &copy.area),
        "{name}"
    );
    let moved = own.moved(map, &Decider::default()).unwrap();
    let pairs = |m: &catallax_measure::MassProperties| -> Vec<Enclosure> {
        let centre = m.centroid.iter().flatten();
        centre
            .chain(m.inertia.iter().flatten().flatten())
            .cloned()
            .collect()
    };
    for (a, b) in pairs(&moved).iter().zip(&pairs(copy)) {
        overlap(name, a, b);
    }
}

fn parts() -> Vec<(&'static str, Built)> {
    [
        ("boss to 10 + 1/3", bossed("10", "1/3")),
        ("boss to 10.1", bossed("10", "1/10")),
        ("boss under the block", bossed("-1/10", "1/10")),
        ("boss to 15", bossed("10", "5")),
        ("plate on a foot", footed()),
        (
            "nest of nine",
            rings(&[40, 36, 32, 28, 24, 20, 16, 12, 8], "3"),
        ),
        ("tube", rings(&[40, 36], "3")),
        ("disc", rings(&[40], "3")),
        ("gear", wheel(&gear(2.0, 17, 0.05))),
        ("straight gear", wheel(&straight_gear(24))),
    ]
    .into_iter()
    .map(|(name, recipe)| {
        let built = evaluate(&recipe, &mut Decider::default())
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        (name, built)
    })
    .collect()
}

/// A turn by a fraction, a turn by whole degrees, or a mirror, and then a shift.
fn drawn(draw: &mut Draw) -> Isometry {
    let mut number = |most: f64| draw.between(-most, most).round() as i64;
    let axis = [number(5.0), number(5.0), 1 + number(5.0).abs()];
    let to = [number(500.0), number(500.0), number(500.0)];
    let kind = number(1.4);
    let turn = number(179.0);
    let place = shift(to[0], to[1], to[2]);
    let [x, y, z] = axis;
    let map = match kind {
        -1 => {
            let whole = |x: i64| Rational::from_i64(x);
            let turn = Rotation::from_quaternion(whole(turn | 1), whole(x), whole(y), whole(z));
            Isometry::from(&Pose::from_rational(
                turn.unwrap(),
                RVector3::new(0.into(), 0.into(), 0.into()),
            ))
        }
        0 => degrees(axis, turn),
        _ => Isometry::reflection(&RPoint3::new(0.into(), 0.into(), 0.into()), &whole(x, y, z))
            .unwrap(),
    };
    map.then(&place)
}

#[test]
fn a_box_holds_every_part_where_it_was_built() {
    for (name, built) in &parts() {
        let found = boxed(name, &built.model, built.result);
        fits(name, &built.model, built.result, &found);
    }
}

#[test]
fn a_box_holds_every_copy_however_it_was_moved() {
    let mut draw = Draw(20_261_228);
    for (name, mut built) in parts() {
        let source = built.result;
        for turn in 0..12 {
            let map = drawn(&mut draw);
            let name = format!("{name}, turn {turn}");
            let mut copy = transformed_body(&mut built.model, source, &map, Clone::clone);
            if turn % 4 == 3 {
                // A copy of a copy.
                copy = transformed_body(&mut built.model, copy, &drawn(&mut draw), Clone::clone);
            }
            let found = boxed(&name, &built.model, copy);
            fits(&name, &built.model, copy, &found);
        }
    }
}

/// Three copies turned by three angles are boxed on one request's allowance.
#[test]
fn three_turned_copies_are_boxed_in_one_request() {
    for (name, mut built) in parts() {
        let source = built.result;
        let copies = [([0, 0, 1], 17), ([1, 1, 0], 23), ([0, 0, 1], 29)].map(|(axis, angle)| {
            transformed_body(
                &mut built.model,
                source,
                &degrees(axis, angle),
                Clone::clone,
            )
        });
        let accuracy = Accuracy::default();
        let (marks, work) = asked(|| {
            let dec = &mut Decider::default();
            copies.map(|copy| {
                let answer = bounding_box(&built.model, copy, &accuracy, dec);
                answer
                    .unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"))
                    .marks
                    .len()
            })
        });
        eprintln!("{name}: {} for three boxes", work.used);
        assert!(
            !work.exhausted && marks == [0; 3],
            "{name}: {marks:?}, {work:?}"
        );
    }
}

/// The centre, the volume and the moments of a copy are asked one by one, by an
/// assembly for one, and each is its source's.
#[test]
fn every_measure_of_a_copy_is_its_sources() {
    let mut draw = Draw(7);
    for (name, mut built) in parts() {
        let source = built.result;
        let own = weighed(name, &built.model, source);
        for map in [degrees([0, 0, 1], 17), drawn(&mut draw), drawn(&mut draw)] {
            let copy = transformed_body(&mut built.model, source, &map, Clone::clone);
            follows(name, &own, &weighed(name, &built.model, copy), &map);
        }
    }
}

/// Two discs of radius 40 with their centres 200 apart, each turned about its own
/// axis. The gap is 120.
#[test]
fn turned_discs_keep_their_gap() {
    let mut built = evaluate(&rings(&[40], "3"), &mut Decider::default()).unwrap();
    let source = built.result;
    let first = transformed_body(
        &mut built.model,
        source,
        &degrees([0, 0, 1], 17),
        Clone::clone,
    );
    let away = degrees([0, 0, 1], 29).then(&shift(200, 0, 0));
    let second = transformed_body(&mut built.model, source, &away, Clone::clone);
    let (answer, work) = asked(|| {
        let accuracy = Accuracy::default();
        body_relation(
            &built.model,
            first,
            second,
            &accuracy,
            &mut Decider::default(),
        )
    });
    let answer = answer.unwrap();
    assert!(
        !work.exhausted && answer.marks.is_empty(),
        "{:?}, {work:?}",
        answer.marks
    );
    let BodyRelation::Clear { gap } = answer.value else {
        panic!("{:?}", answer.value);
    };
    let right = Rational::from_i64(120);
    assert!(gap.lo <= right && right <= gap.hi, "{gap:?}");
    assert!(gap.width() < Rational::parse("1e-6").unwrap(), "{gap:?}");
}
