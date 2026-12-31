//! A round part cut by a plane that holds its axis to the last digits only.
//!
//! The curves of such a cut are ellipses and hyperbolas with axes of 1e16 mm or
//! 1e-16 mm: right, and of no use to anyone who computes with sixteen digits.
//! What is saved, drawn and weighed has to be the lines they are. Each part is
//! turned to no round angle, and cut into two halves of one volume.

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::{Built, evaluate};
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_mesh::preview::{PreviewMesh, PreviewOptions};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Pose, RVector3, Rotation};
use serde_json::{Value, json};
use std::collections::BTreeSet;
use std::f64::consts::PI;

type Turn = [Rational; 4];

/// How every part is turned, and where the middle of its foot stands.
const PLACE: [&str; 4] = ["7", "2", "-3", "5"];
const FOOT: [&str; 3] = ["31.7", "-12.3", "8.9"];

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

fn product(a: &Turn, b: &Turn) -> Turn {
    let [w, x, y, z] = a;
    let [s, t, u, v] = b;
    [
        w * s - x * t - y * u - z * v,
        w * t + x * s + y * v - z * u,
        w * u - x * v + y * s + z * t,
        w * v + x * u - y * t + z * s,
    ]
}

fn turned(by: &Turn, v: [Rational; 3]) -> [Rational; 3] {
    let [x, y, z] = v;
    let back = [by[0].clone(), -&by[1], -&by[2], -&by[3]];
    let size = by.iter().fold(Rational::zero(), |sum, c| sum + c * c);
    let [_, x, y, z] = product(&product(by, &[Rational::zero(), x, y, z]), &back);
    [x, y, z].map(|c| &c / &size)
}

/// A pose that turns by `turn` and takes the point `from` to `to`.
fn pose(turn: &Turn, from: [Rational; 3], to: &[Rational; 3]) -> Value {
    let at = turned(turn, from);
    let at: Vec<_> = (0..3).map(|i| (&to[i] - &at[i]).to_string()).collect();
    json!({"rotation": turn.each_ref().map(ToString::to_string), "translation": at})
}

/// The two parts of a round part on either side of a plane along its axis.
/// `parts` are steps standing on the origin, the last one the whole. `tilt`
/// turns the plane about the middle of the part, and `off` moves it.
fn halves(parts: &[Value], height: &str, off: &str, tilt: &str) -> [Built; 2] {
    let (place, foot) = (PLACE.map(q), FOOT.map(q));
    let mut steps: Vec<Value> = parts.to_vec();
    for step in &mut steps {
        if step["op"] != "boolean" {
            let low = q(step["pose"].as_str().unwrap());
            step["pose"] = pose(&place, [q("0"), q("0"), -low], &foot);
        }
    }
    let whole = steps.last().unwrap()["id"].clone();
    // The upper side of the block looks along the part's x axis.
    let up = [q("1"), q("0"), q("1"), q("0")];
    let lean = [q("1"), q("0"), q(tilt) / q("2"), q("0")];
    let middle = turned(&place, [q(off), q("0"), q(height) / q("2")]);
    let middle = std::array::from_fn(|i| &foot[i] + &middle[i]);
    steps.push(json!({"id": "tool", "op": "block", "size": ["200", "200", "200"],
        "pose": pose(&product(&product(&place, &lean), &up), [q("100"), q("100"), q("0")], &middle)}));
    ["intersect", "subtract"].map(|kind| {
        let mut steps = steps.clone();
        steps.push(
            json!({"id": "cut", "op": "boolean", "kind": kind, "target": whole, "tool": "tool"}),
        );
        let recipe = json!({"format": "catallax-recipe/6", "name": "cut", "steps": steps,
            "result": "cut"});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        evaluate(&recipe, &mut Decider::default()).unwrap()
    })
}

fn cylinder(id: &str, radius: &str, height: &str, low: &str) -> Value {
    json!({"id": id, "op": "cylinder", "radius": radius, "height": height, "pose": low})
}

fn cone(id: &str, base: &str, top: &str, height: &str) -> Value {
    json!({"id": id, "op": "cone", "base_radius": base, "top_radius": top, "height": height,
        "pose": "0"})
}

fn bored() -> Value {
    json!({"id": "bored", "op": "boolean", "kind": "subtract", "target": "part", "tool": "bore"})
}

/// The volume a drawing holds, and whether it is closed.
fn drawn<F, E>(mesh: &PreviewMesh<F, E>) -> (f64, bool) {
    let at = |i: usize| mesh.positions[i];
    let mut sides = BTreeSet::new();
    let mut open = mesh.omitted.is_empty();
    let mut volume = 0.0;
    let bits = |i: usize| at(i).map(|x| (x + 0.0).to_bits());
    let o = at(0);
    for t in &mesh.triangles {
        let [a, b, c] = t.vertices.map(|i| {
            let p = at(i);
            [p[0] - o[0], p[1] - o[1], p[2] - o[2]]
        });
        volume += (a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        let ids = t.vertices.map(bits);
        for k in 0..3 {
            let (a, b) = (ids[k], ids[(k + 1) % 3]);
            open &= a == b || sides.insert((a, b));
        }
    }
    (
        volume,
        open && sides.iter().all(|&(a, b)| sides.contains(&(b, a))),
    )
}

/// Draws the body, saves it, opens the file and draws what was opened.
fn check(name: &str, built: &Built, volume: f64) {
    let dec = &mut Decider::default();
    let options = PreviewOptions {
        chord_tolerance: q("0.02"),
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    let near = |what: &str, (got, closed): (f64, bool)| {
        assert!(closed, "{name}: {what} is not closed");
        assert!(
            (got - volume).abs() < 1e-2 * volume,
            "{name}: {what} holds {got} mm3, not {volume}"
        );
    };
    let mesh = catallax_mesh::preview_body(&built.model, built.result, &options, dec);
    near("the drawing", drawn(&mesh.unwrap()));
    let mut file = Vec::new();
    let report = catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        dec,
        &mut file,
    )
    .unwrap()
    .value;
    assert!(
        report.max_deviation <= q("0.0000001"),
        "{name}: the file is off by {} mm",
        report.max_deviation.to_f64_nearest()
    );
    let step = StepId::new("part").unwrap();
    let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec).unwrap();
    assert_eq!(opened.bodies().len(), 1, "{name}");
    near(
        "the opened file",
        match opened.body(0).unwrap() {
            BodyView::Certified { model, body } => {
                drawn(&catallax_mesh::preview_body(model, body, &options, dec).unwrap())
            }
            BodyView::Numerical(body) => {
                let (model, body) = body.solid();
                drawn(&catallax_mesh::preview_body(model, body, &options, dec).unwrap())
            }
            BodyView::Tolerant { import, body } => {
                drawn(&drawing::of_opened(import, body, &options, dec).unwrap())
            }
            BodyView::Surfaces { .. } => panic!("{name}: no solid"),
        },
    );
}

/// A small block stands 3 mm before the cut face of half a tube and 4 mm beside
/// it, so the nearest place of the tube is on its straight outer edge.
#[test]
fn a_gap_to_the_edge_of_a_half_is_told() {
    let tube = [
        cylinder("part", "15", "40", "0"),
        cylinder("bore", "10", "50", "-1"),
        bored(),
    ];
    let [half, _] = halves(&tube, "40", "0", "0.000000000000001");
    let mut model = half.model;
    let place = PLACE.map(q);
    let [x, y, z] = turned(&place, ["-5", "19", "15"].map(q));
    let [a, b, c] = FOOT.map(q);
    let [w, i, j, k] = place;
    let pose = Pose::from_rational(
        Rotation::from_quaternion(w, i, j, k).unwrap(),
        RVector3::new(x + a, y + b, z + c),
    );
    let block = catallax_topology::block(&mut model, ["2", "2", "10"].map(q), &pose).unwrap();
    let dec = &mut Decider::default();
    let gap = catallax_measure::solid_gap(&model, half.result, block, &Default::default(), dec);
    let gap = gap.unwrap().value;
    let [low, high] = [&gap.lo, &gap.hi].map(Rational::to_f64_nearest);
    assert!(
        (low - 5.0).abs() < 1e-6 && (high - 5.0).abs() < 1e-6,
        "{low} to {high}"
    );
}

#[test]
fn halves_of_round_parts_are_drawn_saved_and_opened_whole() {
    let tube = [
        cylinder("part", "15", "40", "0"),
        cylinder("bore", "10", "50", "-1"),
        bored(),
    ];
    let sleeve = [
        cone("part", "12", "8", "20"),
        cylinder("bore", "3", "30", "-1"),
        bored(),
    ];
    let spike = [cone("part", "12", "0", "20")];
    let frustum = |r: f64, s: f64, h: f64| PI * h * (r * r + r * s + s * s) / 3.0;
    let cases = [
        // Ellipses of 1e16 and 1e13 mm.
        (
            "tube",
            &tube[..],
            "40",
            "0",
            "0.000000000000001",
            PI * 125.0 * 40.0,
        ),
        (
            "tube",
            &tube[..],
            "40",
            "0",
            "0.000000000001",
            PI * 125.0 * 40.0,
        ),
        // An ellipse of the bore and a hyperbola of the cone.
        (
            "sleeve",
            &sleeve[..],
            "20",
            "0",
            "0.000000000000001",
            frustum(12.0, 8.0, 20.0) - PI * 9.0 * 20.0,
        ),
        // A hyperbola that turns round beside the point of the cone.
        (
            "spike",
            &spike[..],
            "20",
            "0.000000001",
            "0",
            frustum(12.0, 0.0, 20.0),
        ),
    ];
    for (name, parts, height, off, tilt, whole) in cases {
        for (side, built) in halves(parts, height, off, tilt).iter().enumerate() {
            check(&format!("{name} {off} {tilt} {side}"), built, whole / 2.0);
        }
    }
}
