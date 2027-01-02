//! Steps on parts opened from files: exact ones, one of splines, one with fitted rounds
//! and one whose numbers are rounded. Each result is held to a volume known beforehand.
mod edits;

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

/// The volume of what `steps` make of a part, or the code of the refusal.
fn volume(part: &Part, steps: &[Value]) -> Result<f64, String> {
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
    let dec = &mut Decider::default();
    let weight = match built.map_err(|error| format!("{error:?}"))? {
        EvaluationOutcome::Model(made) if made.opened().is_some() => {
            weigh_opened(made.opened().unwrap(), 0, WITHIN, dec)
                .unwrap()
                .0
        }
        EvaluationOutcome::Model(made) => {
            weigh_body(made.model().unwrap(), made.body().unwrap(), WITHIN, dec).unwrap()
        }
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

/// A block of 40 by 30 by 20 with a pocket 16 wide from 6 up, its axes written to 5
/// digits: the part above the floor of the pocket is kept whole.
#[test]
fn a_cut_level_with_a_pocket_floor_keeps_the_upper_part() {
    let yoke = part(
        "yoke",
        include_bytes!("fixtures/yoke-pocket-5-digits.step").to_vec(),
    );
    let steps = [
        json!({"id": "tool", "op": "block", "size": ["200", "200", "200"],
            "pose": {"rotation": ["1", "0.39952486286338", "-0.12852536154201", "-0.05134907744454"],
                "translation": ["-66.567174765604449", "-71.345727802420839", "-74.12508290792961"]}}),
        json!({"id": "x", "op": "boolean", "kind": "intersect", "target": "part", "tool": "tool"}),
    ];
    let found = volume(&yoke, &steps).unwrap();
    assert!((found - 10080.0).abs() < 0.2, "{found}");
}

/// The rounded pocket has fitted edges; a hole is drilled through it, and it is then
/// bent or twisted. A twist keeps the volume. A bend of radius 200 about the x axis
/// changes it by the height of the centre of mass over the neutral surface.
#[test]
fn a_part_with_fitted_rounds_and_a_hole_bends_and_twists() {
    let hole = json!({"id": "drilled", "op": "hole", "target": "round", "diameter": "6",
        "depth": "through", "tip": "flat",
        "at": [{"id": "a", "point": ["-25", "0", "15"], "direction": ["0", "-1", "0"]}]});
    let weighed = |warp: Option<Value>| {
        let mut text: Value =
            serde_json::from_str(&edits::rounded_pocket(vec![hole.clone()]).to_text()).unwrap();
        text["format"] = json!("catallax-recipe/5");
        if let Some(warp) = warp {
            text["result"] = warp["id"].clone();
            text["steps"].as_array_mut().unwrap().push(warp);
        }
        let recipe = Recipe::parse(&text.to_string()).unwrap();
        let (built, work) = edits::build(&recipe);
        assert!(!work.exhausted, "{work:?}");
        let EvaluationOutcome::Model(made) = built.unwrap();
        let dec = &mut Decider::default();
        weigh_opened(made.opened().expect("a file"), 0, WITHIN, dec)
            .unwrap()
            .0
    };
    let drilled = weighed(None);
    let volume = drilled.volume.value;
    let twisted = weighed(Some(
        json!({"id": "turned", "op": "twist", "body": "drilled",
        "axis": {"point": ["0", "0", "30"], "direction": ["0", "-1", "0"]},
        "angle": "10", "length": "76"}),
    ));
    assert!(
        (twisted.volume.value - volume).abs() < 0.01,
        "{}",
        twisted.volume.value
    );
    let bent = weighed(Some(json!({"id": "bent", "op": "bend", "body": "drilled",
        "axis": {"point": ["0", "0", "-200"], "direction": ["1", "0", "0"]},
        "toward": ["0", "0", "1"], "radius": "200"})));
    let expected = volume * (1.0 + drilled.centroid[2].value / 200.0);
    assert!(
        (bent.volume.value - expected).abs() < 0.05,
        "{}",
        bent.volume.value
    );
}

/// A block of 40 by 25 by 10 whose top plane stands 0.02 mm over the walls it closes.
/// Opened with that gap accepted, each of its edges takes a round.
#[test]
fn every_edge_of_a_block_healed_across_a_step_takes_a_round() {
    let file = String::from_utf8(
        edits::alone(&[edits::block("b", ["0", "0", "0"], ["40", "25", "10"])])
            .publish(&mut Decider::default())
            .unwrap()
            .bytes,
    )
    .unwrap();
    // The point of the placement of the plane of the top, written again higher.
    let entity = |id: &str| {
        let start = file.find(&format!("\n{id}=")).unwrap() + 1;
        file[start..start + file[start..].find(';').unwrap()].to_owned()
    };
    let refs = |text: &str| -> Vec<String> {
        let ids = text.split('=').nth(1).unwrap().split('#').skip(1);
        ids.map(|id| {
            let digits: String = id.chars().take_while(char::is_ascii_digit).collect();
            format!("#{digits}")
        })
        .collect()
    };
    let (placement, point) = file
        .lines()
        .filter(|line| line.contains("=PLANE("))
        .find_map(|line| {
            let placement = entity(&refs(line)[0]);
            let [point, axis] = [0, 1].map(|k| entity(&refs(&placement)[k]));
            let id = refs(&placement)[0].clone();
            (axis.contains("(0.0,0.0,1.0)") && point.ends_with(",10.0))"))
                .then_some((placement, id))
        })
        .expect("the plane of the top");
    let old = entity(&point);
    let at = old
        .split("('',(")
        .nth(1)
        .unwrap()
        .split(',')
        .take(2)
        .collect::<Vec<_>>();
    let raised = format!("#900000=CARTESIAN_POINT('',({},{},10.02))", at[0], at[1]);
    let moved = placement.replacen(&point, "#900000", 1);
    let file = file
        .replace(&placement, &moved)
        .replacen(
            "ENDSEC;\nEND-ISO",
            &format!("{raised};\nENDSEC;\nEND-ISO"),
            1,
        )
        .into_bytes();
    let sha = catallax_import::sha256_hex(&file);
    let step = StepId::new("part").unwrap();
    let options = catallax_import::tolerant::ToleranceOptions {
        maximum_mm: catallax_numbers::Rational::parse("0.03").unwrap(),
        ..Default::default()
    };
    let opened = open_step(&file, &sha, &step, options, &mut Decider::default()).unwrap();
    let solid = EditSolid::of_opened(&opened, &step, None, &mut Decider::default()).unwrap();
    let names: Vec<Value> = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .collect();
    let whole = weigh_opened(&opened, 0, WITHIN, &mut Decider::default())
        .unwrap()
        .0
        .volume
        .value;
    let part = Part {
        name: "stepped block",
        bytes: file,
        sha256: sha,
        opened: Arc::new(opened),
        low: [0.0; 3],
        high: [40.0, 25.0, 10.02],
    };
    let mut rounded = 0;
    for (i, a) in names.iter().enumerate() {
        for b in &names[i + 1..] {
            let round = json!({"id": "x", "op": "fillet", "body": "part", "radius": "2",
                "edges": [{"between": [a, b]}]});
            match volume(&part, &[round]) {
                Ok(found) => {
                    // A square edge loses (1 - pi / 4) r^2 along its length.
                    let long = (whole - found) / (4.0 - std::f64::consts::PI);
                    let near = |want: f64| (long - want).abs() < 0.05;
                    assert!(
                        near(40.0) || near(25.0) || near(10.0) || near(10.02),
                        "{long}"
                    );
                    rounded += 1;
                }
                // The two faces are across the block from each other.
                Err(why) => assert!(why.contains("edge"), "{why}"),
            }
        }
    }
    assert_eq!(rounded, 12);
}

// A rod that lies just under a top meets it along a line that runs into a corner of a
// bore's rim, where two boundaries of the top touch. The volumes are OpenCASCADE's.
#[test]
fn a_rod_cut_just_under_a_top_runs_into_the_corner_of_a_rim() {
    let part = part(
        "rod under a top",
        include_bytes!("fixtures/rod-under-top.step").to_vec(),
    );
    let rod = json!({"id": "tool", "op": "cylinder", "radius": "4", "height": "60", "pose": {
        "rotation": ["1", "-1", "-1", "-1"],
        "translation": ["47.700000000000003", "-37.299999999999997", "8.9"]}});
    for (kind, expected) in [("subtract", 22_007.86), ("union", 25_023.79)] {
        let cut = json!({"id": "x", "op": "boolean", "kind": kind, "target": "part",
            "tool": "tool"});
        let found = volume(&part, &[rod.clone(), cut]).unwrap();
        assert!((found - expected).abs() < 0.01, "{kind}: {found}");
    }
}

/// Both long top edges of a turned wall rounded with half its width meet along its top.
/// Rounded numbers put the meeting radius a hair under that, and the rounds do not cross.
#[test]
fn a_full_round_on_a_turned_wall_builds() {
    let (sin, cos) = (std::f64::consts::PI / 6.0).sin_cos();
    let rows = [[cos, -sin, 0.0], [sin, cos, 0.0], [0.0, 0.0, 1.0]];
    let wall = edits::alone(&[edits::block("b", ["0", "0", "0"], ["40", "10", "20"])])
        .placed(rows, [0.0; 3], &Clone::clone)
        .publish(&mut Decider::default())
        .unwrap()
        .bytes;
    let wall = part("turned wall", wall);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let solid = EditSolid::of_opened(&wall.opened, &step, None, dec).unwrap();
    let names: Vec<Value> = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .collect();
    let face = |way: [f64; 3]| {
        let looks = |name: &&Value| {
            let pattern = serde_json::from_value((*name).clone()).unwrap();
            let found = solid.flat_face(&pattern).unwrap();
            found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
        };
        names.iter().find(looks).unwrap().clone()
    };
    let top = face([0.0, 0.0, 1.0]);
    let edges =
        [[sin, -cos, 0.0], [-sin, cos, 0.0]].map(|way| json!({"between": [face(way), top]}));
    let round = json!({"id": "x", "op": "fillet", "body": "part", "radius": "5", "edges": edges});
    let found = volume(&wall, &[round]).unwrap();
    let expected = 40.0 * (200.0 - 50.0 * (1.0 - std::f64::consts::PI / 4.0));
    assert!((found - expected).abs() < 1e-3, "{found}");
}
