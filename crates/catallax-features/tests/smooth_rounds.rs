//! `fillet_g2` on parts that are not exact: closed rims, a curved face beside a straight
//! edge, and what a further step makes of the result.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_incremental_outcome,
    evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{OriginPattern, Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;

/// A part that the kernel made, written to a file with one corner moved, so that it
/// opens as a part with tolerances.
struct Part {
    file: Vec<u8>,
    sha: String,
    opened: Arc<OpenedStep>,
}

fn pose(translation: [&str; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": translation})
}

fn recipe(steps: &[Value]) -> Recipe {
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "part",
        "steps": steps, "result": steps.last().unwrap()["id"]});
    Recipe::parse(&recipe.to_string()).unwrap()
}

impl Part {
    fn new(steps: &[Value]) -> Self {
        let dec = &mut Decider::default();
        let EvaluationOutcome::Model(made) =
            evaluate_incremental_outcome(&recipe(steps), None, &Default::default(), dec).unwrap();
        let mut file = Vec::new();
        catallax_step::write_step(
            made.model().unwrap(),
            &[made.body().unwrap()],
            &Default::default(),
            dec,
            &mut file,
        )
        .unwrap();
        let mut text = String::from_utf8(file).unwrap();
        // The corner of the plate, or the rim of the cone or the tube.
        for (corner, moved) in [
            ("(20.,20.,0.)", "(20.003,20.,0.)"),
            ("(5.,0.,0.)", "(5.003,0.,0.)"),
            ("(10.,0.,0.)", "(10.003,0.,0.)"),
        ] {
            if text.contains(corner) {
                text = text.replacen(corner, moved, 1);
                break;
            }
        }
        let file = text.into_bytes();
        let sha = sha256_hex(&file);
        let step = StepId::new("part").unwrap();
        let opened = Arc::new(open_step(&file, &sha, &step, Default::default(), dec).unwrap());
        Self { file, sha, opened }
    }

    /// The name of the one face that `wanted` takes.
    fn face(&self, wanted: impl Fn(&EditSolid, &OriginPattern) -> bool) -> Value {
        let step = StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        let solid = EditSolid::of_opened(&self.opened, &step, None, dec).unwrap();
        let mut found = solid
            .origins()
            .flatten()
            .map(|origin| serde_json::to_value(origin).unwrap())
            .filter(|name| wanted(&solid, &serde_json::from_value(name.clone()).unwrap()));
        let first = found.next().expect("a face");
        assert!(found.all(|other| other == first), "one face");
        first
    }

    /// The flat face that looks up at a height.
    fn top(&self, height: f64) -> Value {
        self.face(|solid, name| {
            let found = solid.flat_face(name).unwrap();
            found.is_some_and(|(point, out)| out[2] > 0.999 && (point[2] - height).abs() < 0.1)
        })
    }

    /// The one curved face.
    fn band(&self) -> Value {
        self.face(|solid, name| solid.flat_face(name).unwrap().is_none())
    }

    /// How many faces the part has after the steps.
    fn faces(&self, steps: &[Value]) -> usize {
        let import = json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": self.sha}, "pose": pose(["0", "0", "0"])});
        let mut all = vec![import];
        all.extend_from_slice(steps);
        let files = ImportFiles::from([(self.sha.clone(), &self.file[..])]);
        let parts = OpenedFiles::from([(self.sha.clone(), Arc::clone(&self.opened))]);
        let (built, _) = with_operation_budget(100_000_000, || {
            let dec = &mut Decider::default();
            evaluate_outcome_with_opened(&recipe(&all), None, &files, &parts, dec)
        });
        let EvaluationOutcome::Model(made) = built.unwrap();
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let part = made.opened().expect("a body within a tolerance");
        let solid = EditSolid::of_opened(part, &step, None, dec).unwrap();
        solid.origins().count()
    }

    /// The volume after the steps, which is saved and opened again to the same.
    fn volume(&self, steps: &[Value]) -> Result<f64, String> {
        let import = json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": self.sha}, "pose": pose(["0", "0", "0"])});
        let mut all = vec![import];
        all.extend_from_slice(steps);
        let files = ImportFiles::from([(self.sha.clone(), &self.file[..])]);
        let parts = OpenedFiles::from([(self.sha.clone(), Arc::clone(&self.opened))]);
        let (built, _) = with_operation_budget(100_000_000, || {
            evaluate_outcome_with_opened(
                &recipe(&all),
                None,
                &files,
                &parts,
                &mut Decider::default(),
            )
        });
        let EvaluationOutcome::Model(made) = built.map_err(|error| format!("{error:?}"))?;
        let dec = &mut Decider::default();
        let weigh = |part: &OpenedStep, dec: &mut Decider| {
            weigh_opened(part, 0, 1e-9, dec).unwrap().0.volume.value
        };
        let volume = weigh(made.opened().expect("a body within a tolerance"), dec);
        if let Some(saved) = made.step_bytes() {
            let step = StepId::new("again").unwrap();
            let sha = sha256_hex(saved);
            let again = open_step(saved, &sha, &step, Default::default(), dec).unwrap();
            let reread = weigh(&again, dec);
            assert!((reread - volume).abs() < 1e-3, "{volume} {reread}");
        }
        Ok(volume)
    }

    /// The round of the edge between two faces adds `more`, and then a cube of side 1
    /// comes out of a corner of the plate whole.
    fn rounds(&self, what: &str, faces: [Value; 2], radius: &str, more: f64) {
        let round = json!({"id": "round", "op": "fillet_g2", "body": "part",
            "edges": [{"between": faces}], "radius": radius});
        let before = self.volume(&[]).unwrap();
        let after = self
            .volume(std::slice::from_ref(&round))
            .unwrap_or_else(|why| panic!("{what}: {why}"));
        assert!(
            (after - before - more).abs() < 0.01,
            "{what}: {} for {more}",
            after - before
        );
        let cube = json!({"id": "cube", "op": "block", "size": ["1", "1", "1"],
            "pose": pose(["18", "18", "0"])});
        let cut = json!({"id": "cut", "op": "boolean", "kind": "subtract",
            "target": "round", "tool": "cube"});
        let last = self.volume(&[round, cube, cut]).unwrap();
        assert!((after - last - 1.0).abs() < 0.01, "{what}: {after} {last}");
    }
}

fn plate() -> Value {
    json!({"id": "plate", "op": "block", "size": ["40", "40", "10"],
        "pose": pose(["-20", "-20", "0"])})
}

fn body(tool: Value, kind: &str) -> Vec<Value> {
    let joined = json!({"id": "body", "op": "boolean", "kind": kind,
        "target": "plate", "tool": "tool"});
    vec![plate(), tool, joined]
}

/// The figures are what the exact construction takes and adds on the same shapes.
#[test]
fn the_closed_rims_of_a_boss_and_a_bore_are_rounded() {
    let boss = json!({"id": "tool", "op": "cylinder", "radius": "8", "height": "12",
        "pose": pose(["0", "0", "8"])});
    let boss = Part::new(&body(boss, "union"));
    boss.rounds("root", [boss.band(), boss.top(10.0)], "2", 28.437935);
    boss.rounds("top", [boss.band(), boss.top(20.0)], "2", -25.981418);
    let bore = json!({"id": "tool", "op": "cylinder", "radius": "8", "height": "14",
        "pose": pose(["0", "0", "-2"])});
    let bore = Part::new(&body(bore, "subtract"));
    bore.rounds("bore", [bore.band(), bore.top(10.0)], "2", -28.437935);
}

/// A log lies on the plate, half sunk. The figure is the area between the recipe's
/// section, its circle and the plate, by 40 of length.
#[test]
fn a_straight_edge_between_a_curved_face_and_a_flat_one_is_rounded() {
    let log = json!({"id": "tool", "op": "cylinder", "radius": "8", "height": "40",
        "pose": {"rotation": ["1", "0", "1", "0"], "translation": ["-20", "0", "7"]}});
    let log = Part::new(&body(log, "union"));
    // One of the two long edges: a face of the log and a top face that meet.
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let solid = EditSolid::of_opened(&log.opened, &step, None, dec).unwrap();
    let names: Vec<Value> = solid
        .origins()
        .flatten()
        .map(|origin| serde_json::to_value(origin).unwrap())
        .collect();
    let read = |name: &Value| serde_json::from_value::<OriginPattern>(name.clone()).unwrap();
    let tops = names.iter().filter(|name| {
        let found = solid.flat_face(&read(name)).unwrap();
        found.is_some_and(|(point, out)| out[2] > 0.999 && (point[2] - 10.0).abs() < 0.1)
    });
    let curved: Vec<&Value> = names
        .iter()
        .filter(|name| solid.flat_face(&read(name)).unwrap().is_none())
        .collect();
    let pairs = tops.flat_map(|top| {
        curved
            .iter()
            .map(move |side| [(*side).clone(), top.clone()])
    });
    let meet = pairs
        .into_iter()
        .find(|faces| {
            let round = json!({"id": "round", "op": "fillet_g2", "body": "part",
                "edges": [{"between": faces}], "radius": "1"});
            log.volume(&[round]).is_ok()
        })
        .expect("a long edge");
    log.rounds("log", meet, "1", 1.732600);
}

/// Three edges of a block that meet close on the recipe's patch. The figure is what the
/// exact construction takes off the same block.
#[test]
fn a_square_corner_of_three_is_closed_by_its_patch() {
    let block = Part::new(&[
        json!({"id": "plate", "op": "block", "size": ["40", "40", "10"],
        "pose": pose(["-20", "-20", "0"])}),
    ]);
    let side = |way: [f64; 3]| {
        block.face(|solid, name| {
            let found = solid.flat_face(name).unwrap();
            found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
        })
    };
    let (x, y, z) = (
        side([1.0, 0.0, 0.0]),
        side([0.0, 1.0, 0.0]),
        side([0.0, 0.0, 1.0]),
    );
    let round = json!({"id": "round", "op": "fillet_g2", "body": "part", "radius": "2",
        "edges": [{"between": [x, y]}, {"between": [y, z]}, {"between": [x, z]}]});
    let before = block.volume(&[]).unwrap();
    let after = block.volume(std::slice::from_ref(&round)).unwrap();
    assert!(
        (before - after - 47.999877).abs() < 0.001,
        "{}",
        before - after
    );
    let two = json!({"id": "round", "op": "fillet_g2", "body": "part", "radius": "2",
        "edges": [{"between": [x, z]}, {"between": [y, z]}]});
    let why = block.volume(&[two]).unwrap_err();
    assert!(why.contains("fillet.unsupported-corner"), "{why}");
}

/// The same three edges with an ordinary round whose corner is closed with continuous
/// curvature. The figures are the recipe's definition integrated: the corner's patch,
/// and along each edge the arc passing into the quintic over the setback.
#[test]
fn a_round_passes_into_its_curvature_corner_over_the_setback() {
    let block = Part::new(&[
        json!({"id": "plate", "op": "block", "size": ["40", "40", "10"],
        "pose": pose(["-20", "-20", "0"])}),
    ]);
    let side = |way: [f64; 3]| {
        block.face(|solid, name| {
            let found = solid.flat_face(name).unwrap();
            found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
        })
    };
    let (x, y, z) = (
        side([1.0, 0.0, 0.0]),
        side([0.0, 1.0, 0.0]),
        side([0.0, 0.0, 1.0]),
    );
    let before = block.volume(&[]).unwrap();
    let round = |setback: Option<&str>, fit: Option<&str>| {
        let mut step = json!({"id": "round", "op": "fillet", "body": "part", "radius": "2",
            "corner": "curvature",
            "edges": [{"between": [x, y]}, {"between": [y, z]}, {"between": [x, z]}]});
        if let Some(setback) = setback {
            step["setback"] = json!(setback);
        }
        if let Some(fit) = fit {
            step["fit"] = json!(fit);
        }
        block.volume(&[step]).map(|after| before - after)
    };
    for (setback, fit, off) in [
        (None, None, 73.9901),
        (Some("5"), None, 72.7000),
        (Some("12"), Some("reduce"), 69.4746),
        (Some("12"), Some("taper"), 68.6146),
    ] {
        let got = round(setback, fit).unwrap();
        assert!(
            (got - off).abs() < 0.001,
            "{setback:?} {fit:?}: {got} for {off}"
        );
    }
    for (setback, code) in [
        ("1", "fillet.setback-too-short"),
        ("12", "fillet.setback-too-long"),
    ] {
        let why = round(Some(setback), None).unwrap_err();
        assert!(why.contains(code), "{why}");
    }
}

/// A radius that changes along the edge, on a straight edge of a block from nothing, and
/// beside a curved face. The first figure is what the exact construction takes off; the
/// second is the area between the ball's arc, the log and the plate, integrated along.
#[test]
fn a_changing_radius_rides_the_rolling_strip() {
    let block = Part::new(&[
        json!({"id": "plate", "op": "block", "size": ["40", "40", "10"],
        "pose": pose(["-20", "-20", "0"])}),
    ]);
    let side = |way: [f64; 3]| {
        block.face(|solid, name| {
            let found = solid.flat_face(name).unwrap();
            found.is_some_and(|(_, out)| (0..3).all(|k| (out[k] - way[k]).abs() < 1e-3))
        })
    };
    let (x, y, z) = (
        side([1.0, 0.0, 0.0]),
        side([0.0, 1.0, 0.0]),
        side([0.0, 0.0, 1.0]),
    );
    let before = block.volume(&[]).unwrap();
    for (start, end, off) in [
        ("0", "2", 11.445431),
        ("2", "0", 11.445431),
        ("1", "2", 20.029505),
    ] {
        let round = json!({"id": "round", "op": "fillet_variable", "body": "part", "edges": [{
            "edge": {"between": [x, z]}, "from": {"faces": [x, y, z]},
            "radius": {"kind": "linear", "start": start, "end": end}}]});
        let got = before - block.volume(&[round]).unwrap();
        assert!(
            (got - off).abs() < 0.001,
            "{start} to {end}: {got} for {off}"
        );
    }
}

/// A sketch unrolls onto a tilted tube and onto a cone. The figures are the area of the
/// outline times the height, corrected for how the surface bends: onto a cylinder of
/// radius r by (r +- h/2) / r, onto the cone by the same with its radius at each place.
#[test]
fn a_sketch_wraps_onto_a_tilted_tube_and_onto_a_cone() {
    let tube = |radius: &str| {
        json!({"op": "cylinder", "radius": radius, "height": "40",
            "pose": {"rotation": ["2", "1", "0", "0"], "translation": ["0", "0", "0"]}})
    };
    let mut outer = tube("10");
    outer["id"] = json!("plate");
    let mut inner = tube("4");
    inner["id"] = json!("tool");
    let tube = Part::new(&[outer, inner, body(json!({}), "subtract")[2].clone()]);
    let cone = Part::new(&[json!({"id": "plate", "op": "cone", "base_radius": "5",
        "top_radius": "35", "height": "40", "pose": pose(["0", "0", "0"])})]);
    let curved = |part: &Part, outer: bool| {
        let step = StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        let solid = EditSolid::of_opened(&part.opened, &step, None, dec).unwrap();
        let mut found: Vec<Value> = solid
            .origins()
            .flatten()
            .map(|origin| serde_json::to_value(origin).unwrap())
            .filter(|name| {
                let pattern = serde_json::from_value(name.clone()).unwrap();
                solid.flat_face(&pattern).unwrap().is_none()
            })
            .collect();
        found.dedup();
        // The outer face of the tube is written before the bore.
        if outer {
            found.remove(0)
        } else {
            found.pop().unwrap()
        }
    };
    let sketch = |rotation: [&str; 4], at: [&str; 3], x: [i32; 2], y: [i32; 2]| {
        let line = |id: &str, x: i32, y: i32| json!({"kind": "line", "id": id, "to": [x.to_string(), y.to_string()]});
        json!({"id": "sketch", "op": "sketch",
            "plane": {"rotation": rotation, "translation": at},
            "loops": [[line("a", x[1], y[0]), line("b", x[1], y[1]), line("c", x[0], y[1]),
                line("d", x[0], y[0])]]})
    };
    let beside = sketch(
        ["1", "0", "1", "0"],
        ["12", "0", "0"],
        [-14, -10],
        [-18, -14],
    );
    let tangent = sketch(["1", "0", "2", "0"], ["30", "0", "10"], [2, 6], [-3, 3]);
    for (what, part, face, sketch, up, down) in [
        ("tube", &tube, curved(&tube, true), &beside, 16.8, 15.2),
        ("bore", &tube, curved(&tube, false), &beside, 14.0, 18.0),
        (
            "cone",
            &cone,
            curved(&cone, true),
            &tangent,
            24.585232,
            23.414768,
        ),
    ] {
        let before = part.volume(&[]).unwrap();
        for (mode, height, more) in [
            ("emboss", Some("1"), up),
            ("deboss", Some("1"), -down),
            ("scribe", None, 0.0),
        ] {
            let mut wrap = json!({"id": "wrap", "op": "wrap", "profile": "sketch",
                "body": "part", "face": face, "mode": mode});
            if let Some(height) = height {
                wrap["height"] = json!(height);
            }
            let got = part.volume(&[sketch.clone(), wrap]).unwrap() - before;
            assert!(
                (got - more).abs() < 0.001,
                "{what} {mode}: {got} for {more}"
            );
        }
    }
}

/// A path marks the faces it lies on, curved or flat, and only the chosen ones where it
/// is cast along a direction.
#[test]
fn a_curved_path_marks_the_faces_it_lies_on() {
    let boss = json!({"id": "tool", "op": "cylinder", "radius": "8", "height": "12",
        "pose": pose(["0", "0", "8"])});
    let boss = Part::new(&body(boss, "union"));
    // A circle of two halves about the axis, at a height.
    let ring = |radius: i32, height: &str| {
        let half = |id: &str, to: i32| {
            json!({"kind": "arc", "id": id, "centre": ["0", "0", height],
                "to": [to.to_string(), "0", height], "axis": ["0", "0", "1"]})
        };
        json!({"id": "line", "op": "path", "start": [radius.to_string(), "0", height],
            "segments": [half("c", -radius), half("d", radius)]})
    };
    let mark = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line"});
    let before = boss.faces(&[]);
    for (what, radius, height) in [("round the boss", 8, "14"), ("on its top", 3, "20")] {
        let steps = [ring(radius, height), mark.clone()];
        assert_eq!(boss.faces(&steps), before + 1, "{what}");
        let gain = boss.volume(&steps).unwrap() - boss.volume(&[]).unwrap();
        assert!(gain.abs() < 1e-3, "{what}: {gain}");
    }
    // A line over the plate, cast down: through both its faces and the sides it crosses,
    // or on the chosen face alone.
    let line = json!({"id": "line", "op": "path", "start": ["14", "-30", "30"],
        "segments": [{"kind": "line", "id": "a", "to": ["14", "30", "30"]}]});
    let cast = json!({"id": "mark", "op": "imprint", "target": "part", "path": "line",
        "direction": ["0", "0", "1"]});
    let all = boss.faces(&[line.clone(), cast.clone()]);
    let mut chosen = cast;
    chosen["faces"] = json!([{"face": boss.top(10.0)}]);
    assert_eq!(boss.faces(&[line, chosen]), before + 1);
    assert!(all > before + 1, "{all}");
}
