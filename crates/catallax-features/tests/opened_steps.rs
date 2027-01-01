//! Steps on parts opened from files: exact ones, one of splines, one with fitted rounds
//! and one whose numbers are rounded. Each result is held to a volume known beforehand.
mod edits;

use catallax_features::model_body::ModelBody;
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::Surface;
use serde_json::{Value, json};
use std::sync::Arc;

struct Part {
    name: &'static str,
    bytes: Vec<u8>,
    sha256: String,
    opened: Arc<OpenedStep>,
    low: [f64; 3],
    high: [f64; 3],
}

fn part(name: &'static str, bytes: Vec<u8>) -> Part {
    let sha256 = catallax_import::sha256_hex(&bytes);
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let opened = open_step(&bytes, &sha256, &step, Default::default(), dec).unwrap();
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let [low, high] = solid.bounds(dec).unwrap();
    Part {
        name,
        bytes,
        sha256,
        opened: Arc::new(opened),
        low,
        high,
    }
}

/// A block of 12 by 12 by 10, turned about z so that its file holds rounded numbers.
fn turned_block() -> Vec<u8> {
    let (sin, cos) = 0.3f64.sin_cos();
    let rows = [[cos, -sin, 0.0], [sin, cos, 0.0], [0.0, 0.0, 1.0]];
    block()
        .placed(rows, [0.0; 3], &Clone::clone)
        .publish(&mut Decider::default())
        .unwrap()
        .bytes
}

fn block() -> EditSolid {
    edits::alone(&[edits::block("b", ["-6", "-6", "-5"], ["12", "12", "10"])])
}

fn parts() -> Vec<Part> {
    let dec = &mut Decider::default();
    vec![
        part("exact block", block().publish(dec).unwrap().bytes),
        part("turned block", turned_block()),
        part(
            "rounded pocket",
            edits::part("pocket", &edits::rounded_pocket(vec![])).step,
        ),
        part(
            "bored block",
            include_bytes!("fixtures/bored-block.step").to_vec(),
        ),
        part(
            "cone on a peg",
            include_bytes!("fixtures/cone-on-a-peg.step").to_vec(),
        ),
        part(
            "spline ball",
            include_bytes!("fixtures/bored-ball-of-splines.step").to_vec(),
        ),
    ]
}

fn text(x: f64) -> String {
    format!("{}/1000", (x * 1000.0).round() as i64)
}

/// What `steps` make of a part, or why not.
fn made(part: &Part, steps: &[Value]) -> Result<Arc<ModelBody>, String> {
    let mut all = vec![json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": part.sha256},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
    all.extend(steps.iter().cloned());
    let recipe = json!({"format": "catallax-recipe/6", "name": "p", "steps": all, "result": "x"});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let files = ImportFiles::from([(part.sha256.clone(), &part.bytes[..])]);
    let opened = OpenedFiles::from([(part.sha256.clone(), Arc::clone(&part.opened))]);
    let dec = &mut Decider::default();
    let (built, _) = with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, dec)
    });
    let EvaluationOutcome::Model(body) = built.map_err(|error| format!("{error:?}"))?;
    Ok(body)
}

/// The volume of what `steps` make of a part, or why not.
fn volume(part: &Part, steps: &[Value]) -> Result<f64, String> {
    let made = made(part, steps)?;
    let dec = &mut Decider::default();
    let weight = match made.opened() {
        Some(opened) => weigh_opened(opened, 0, WITHIN, dec).unwrap().0,
        None => weigh_body(made.model(), made.body(), WITHIN, dec).unwrap(),
    };
    Ok(weight.volume.value)
}

/// A small square this far under the part, at this place in its box, swept up to the part.
/// Also gives its area.
fn under(part: &Part, [u, v]: [f64; 2], deep: f64) -> (Vec<Value>, f64) {
    let at = |i: usize, f: f64| part.low[i] + f * (part.high[i] - part.low[i]);
    // As the recipe writes them, so that the area is the square's own.
    let round = |x: f64| (x * 1000.0).round() / 1000.0;
    let [x, y] = [round(at(0, u)), round(at(1, v))];
    let w = round(0.02 * (part.high[0] - part.low[0]));
    let corner = |a: f64, b: f64| [text(x + a * w), text(y + b * w)];
    let steps = vec![
        json!({"id": "profile", "op": "sketch",
            "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", text(part.low[2] - deep)]},
            "loops": [[
                {"kind": "line", "id": "a", "to": corner(1.0, -1.0)},
                {"kind": "line", "id": "b", "to": corner(1.0, 1.0)},
                {"kind": "line", "id": "c", "to": corner(-1.0, 1.0)},
                {"kind": "line", "id": "d", "to": corner(-1.0, -1.0)}]]}),
        json!({"id": "x", "op": "extrude_next", "target": "part", "profile": "profile"}),
    ];
    (steps, 4.0 * w * w)
}

#[test]
fn a_prism_goes_up_to_the_next_face_of_an_opened_part() {
    let places = [
        [0.5, 0.5],
        [0.3, 0.62],
        [0.12, 0.5],
        [0.12, 0.5],
        [0.5, 0.5],
        [0.12, 0.5],
    ];
    for (part, place) in parts().iter().zip(places) {
        // Whatever the shape above, starting 5 lower makes the prism 5 longer.
        let [near, far] = [3.0, 8.0].map(|deep| {
            let (steps, area) = under(part, place, deep);
            let found = volume(part, &steps).unwrap_or_else(|why| panic!("{}: {why}", part.name));
            (found, area)
        });
        let (name, area) = (part.name, near.1);
        assert!(
            (far.0 - near.0 - 5.0 * area).abs() < 1e-3 * area,
            "{name}: {near:?} {far:?}"
        );
        // The part reaches its box, or nearly: the ball's skin is farther up.
        assert!(
            near.0 > 3.0 * area * 0.999 && near.0 < 0.5 * (part.high[2] - part.low[2] + 6.0) * area,
            "{name}: {near:?}"
        );
    }
}

#[test]
fn a_twist_and_a_bend_keep_the_volume_of_an_opened_part() {
    for part in &parts() {
        let dec = &mut Decider::default();
        let before = weigh_opened(&part.opened, 0, WITHIN, dec)
            .unwrap()
            .0
            .volume
            .value;
        let middle = 0.5 * (part.low[1] + part.high[1]);
        let twist = json!({"id": "x", "op": "twist", "body": "part",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "angle": "5", "length": "40"});
        // The neutral surface is through the middle of the part.
        let bend = json!({"id": "x", "op": "bend", "body": "part",
            "axis": {"point": ["0", text(middle - 200.0), "0"], "direction": ["0", "0", "1"]},
            "toward": ["0", "1", "0"], "radius": "200"});
        for (op, step) in [("twist", twist), ("bend", bend)] {
            let found = volume(part, &[step]);
            if part.name == "spline ball" {
                let why = found.unwrap_err();
                assert!(why.contains("deform.unsupported-face"), "{op}: {why}");
                continue;
            }
            let found = found.unwrap_or_else(|why| panic!("{} {op}: {why}", part.name));
            // A bend keeps the volume only of a part that is the same on both sides of
            // the neutral surface, and others change by their lean over the radius.
            let may = if op == "twist" { 2e-3 } else { 3e-2 };
            assert!(
                (found - before).abs() < may * before,
                "{} {op}: {found} {before}",
                part.name
            );
        }
    }
}

/// A sketch on the highest flat face of an opened part: a prism on it holds what its
/// square and its length say.
#[test]
fn a_prism_stands_on_a_face_of_an_opened_part() {
    let mut stood = 0;
    for part in parts() {
        let dec = &mut Decider::default();
        let held = part.opened.solid(0, dec).unwrap();
        let level = |face: &catallax_topology::FaceId| {
            let surface = held.model.face(*face).surface;
            let Surface::Plane(plane) = held.model.geom().surface(surface) else {
                return None;
            };
            let [x, y, z] = [&plane.normal.x, &plane.normal.y, &plane.origin.z]
                .map(|v| v.rational_f64().unwrap_or(f64::NAN));
            (x == 0.0 && y == 0.0).then_some(z)
        };
        let top = (held.faces.iter())
            .filter_map(|(name, face)| level(face).map(|z| (name, z)))
            .max_by(|a, b| a.1.total_cmp(&b.1));
        let Some((name, _)) = top else {
            continue;
        };
        let steps = [
            json!({"id": "profile", "op": "sketch",
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
                "loops": [[
                    {"kind": "line", "id": "a", "to": ["1", "-1"]},
                    {"kind": "line", "id": "b", "to": ["1", "1"]},
                    {"kind": "line", "id": "c", "to": ["-1", "1"]},
                    {"kind": "line", "id": "d", "to": ["-1", "-1"]}]]}),
            json!({"id": "x", "op": "extrude_on_face", "profile": "profile", "body": "part",
                "face": {"step": "part", "role": {"imported": {"key": name}}},
                "normal_direction": ["0", "0", "1"], "x_direction": ["1", "0", "0"],
                "offset": "0", "distance": "3"}),
        ];
        let found = volume(&part, &steps).unwrap_or_else(|why| panic!("{}: {why}", part.name));
        assert!((found - 12.0).abs() < 1e-6, "{}: {found}", part.name);
        stood += 1;
    }
    assert!(stood >= 3, "{stood}");
}

/// The name of the highest flat face of an opened part, where it has one.
fn top(part: &Part) -> Option<String> {
    let held = part.opened.solid(0, &mut Decider::default()).unwrap();
    let level = |face: &catallax_topology::FaceId| {
        let surface = held.model.face(*face).surface;
        let Surface::Plane(plane) = held.model.geom().surface(surface) else {
            return None;
        };
        let [x, y, z] = [&plane.normal.x, &plane.normal.y, &plane.origin.z]
            .map(|v| v.rational_f64().unwrap_or(f64::NAN));
        (x == 0.0 && y == 0.0).then_some(z)
    };
    (held.faces.iter())
        .filter_map(|(name, face)| level(face).map(|z| (name, z)))
        .max_by(|a, b| a.1.total_cmp(&b.1))
        .map(|(name, _)| name.clone())
}

/// A square sketch of side 2 about a point of the ground plane.
fn square(x: &str, y: &str) -> Value {
    let at = |a: i64, b: i64| {
        let of = |whole: &str, more: i64| format!("{}", whole.parse::<i64>().unwrap() + more);
        [of(x, a), of(y, b)]
    };
    json!({"id": "profile", "op": "sketch",
        "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
        "loops": [[
            {"kind": "line", "id": "a", "to": at(1, -1)},
            {"kind": "line", "id": "b", "to": at(1, 1)},
            {"kind": "line", "id": "c", "to": at(-1, 1)},
            {"kind": "line", "id": "d", "to": at(-1, -1)}]]})
}

/// The volume and the number of faces of what `steps` make of a part.
fn shape(part: &Part, steps: &[Value]) -> (f64, usize) {
    let made = made(part, steps).unwrap_or_else(|why| panic!("{}: {why}", part.name));
    let dec = &mut Decider::default();
    let weight = weigh_body(made.model(), made.body(), WITHIN, dec).unwrap();
    (
        weight.volume.value,
        made.model().faces_of_body(made.body()).len(),
    )
}

/// A sketch wrapped onto the flat top of an opened part is raised, sunk or scribed.
#[test]
fn a_sketch_wraps_onto_a_flat_face_of_an_opened_part() {
    for part in [part("turned block", turned_block())] {
        let name = top(&part).expect("a flat top");
        let face = json!({"step": "part", "role": {"imported": {"key": name}}});
        let before = shape(
            &part,
            &[json!({"id": "x", "op": "mirror", "body": "part",
            "keep_original": false,
            "plane": {"point": ["0", "0", "0"], "normal": ["1", "0", "0"]}})],
        );
        for (mode, height, change, faces) in [
            ("emboss", Some("2"), 8.0, 5),
            ("deboss", Some("1"), -4.0, 5),
            ("scribe", None, 0.0, 1),
        ] {
            let mut wrap = json!({"id": "x", "op": "wrap", "profile": "profile", "body": "part",
                "face": face, "mode": mode});
            if let Some(height) = height {
                wrap["height"] = json!(height);
            }
            let found = shape(&part, &[square("0", "0"), wrap]);
            let what = format!("{} {mode}: {found:?} after {before:?}", part.name);
            assert!((found.0 - before.0 - change).abs() < 1e-4, "{what}");
            assert_eq!(found.1, before.1 + faces, "{what}");
        }
    }
}

/// A rod of radius 20 and length 40, turned about its axis so that its file holds
/// rounded numbers.
fn turned_rod() -> Vec<u8> {
    let recipe = json!({"format": "catallax-recipe/6", "name": "rod", "result": "rod",
        "steps": [{"id": "rod", "op": "cylinder", "radius": "20", "height": "40",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let (sin, cos) = 0.3f64.sin_cos();
    let rows = [[cos, -sin, 0.0], [sin, cos, 0.0], [0.0, 0.0, 1.0]];
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec)
        .unwrap()
        .placed(rows, [0.0; 3], &Clone::clone)
        .publish(dec)
        .unwrap()
        .bytes
}

/// A rectangle 10 round the axis and 6 along it, raised by 1 off the wall of a rod that
/// is exact only within a tolerance: its wrapped area times the height times 1 + 1/40.
#[test]
#[ignore = "the held wall is one loop with a seam, and the wrap asks for two rims"]
fn a_sketch_wraps_onto_the_wall_of_an_opened_rod() {
    let part = part("turned rod", turned_rod());
    let held = part.opened.solid(0, &mut Decider::default()).unwrap();
    let (name, _) = (held.faces.iter())
        .find(|(_, face)| {
            let surface = held.model.face(*face).surface;
            matches!(held.model.geom().surface(surface), Surface::Cylinder(_))
        })
        .expect("a wall");
    let half = "7071067811865476/10000000000000000";
    let steps = [
        json!({"id": "profile", "op": "sketch",
            "plane": {"rotation": [half, "0", half, "0"], "translation": ["20", "0", "20"]},
            "loops": [[
                {"kind": "line", "id": "a", "to": ["3", "-5"]},
                {"kind": "line", "id": "b", "to": ["3", "5"]},
                {"kind": "line", "id": "c", "to": ["-3", "5"]},
                {"kind": "line", "id": "d", "to": ["-3", "-5"]}]]}),
        json!({"id": "x", "op": "wrap", "profile": "profile", "body": "part",
            "face": {"step": "part", "role": {"imported": {"key": name}}},
            "mode": "emboss", "height": "1"}),
    ];
    let (volume, _) = shape(&part, &steps);
    let truth = std::f64::consts::PI * 400.0 * 40.0 + 61.5;
    assert!((volume - truth).abs() < 0.61, "{volume} for {truth}");
}

/// An imprint cuts the faces of an opened part and leaves its volume.
#[test]
fn an_imprint_cuts_the_faces_of_an_opened_part() {
    let part = part("turned block", turned_block());
    let before = shape(
        &part,
        &[json!({"id": "x", "op": "mirror", "body": "part",
        "keep_original": false, "plane": {"point": ["0", "0", "0"], "normal": ["1", "0", "0"]}})],
    );
    // A block that stands through the top face, and a line over it carried down.
    let by_body = [
        square("0", "0"),
        json!({"id": "tool", "op": "extrude", "profile": "profile", "distance": "9"}),
        json!({"id": "x", "op": "imprint", "target": "part", "tool": "tool"}),
    ];
    let by_path = [
        json!({"id": "line", "op": "path", "start": ["-11", "1/2", "9"],
            "segments": [{"kind": "line", "id": "l", "to": ["11", "1/2", "9"]}]}),
        json!({"id": "x", "op": "imprint", "target": "part", "path": "line",
            "direction": ["0", "0", "1"]}),
    ];
    for (what, steps) in [("body", &by_body[..]), ("path", &by_path[..])] {
        let found = shape(&part, steps);
        assert!(
            (found.0 - before.0).abs() < 1e-4 && found.1 > before.1,
            "{what}: {found:?} after {before:?}"
        );
    }
}
