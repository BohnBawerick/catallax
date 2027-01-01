//! Holds the table of `docs/EXACT-OR-FITTED.md` to what the kernel does: an example for
//! each cell that does not say "never", and a row for each operation.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};
use std::sync::Arc;

const TABLE: &str = include_str!("../../../docs/EXACT-OR-FITTED.md");
/// A 20 by 16 by 6 mm block with a bore of 6 mm, one corner 0.003 mm off its faces.
const LOOSE: &[u8] = include_bytes!("fixtures/bored-block.step");
/// What a construction that says no may charge before it does.
const A_NO: u64 = 1_000_000;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum Way {
    Exact,
    Within,
}

/// The cells of each operation's row: what makes it exact, what takes it within a tolerance.
fn table() -> BTreeMap<&'static str, [&'static str; 2]> {
    let mut rows = BTreeMap::new();
    for line in TABLE.lines().filter(|line| line.starts_with("| `")) {
        let cells: Vec<&str> = line.trim_matches('|').split('|').map(str::trim).collect();
        let [name, exact, within] = cells[..] else {
            panic!("three cells: {line}")
        };
        let told = rows.insert(name.trim_matches('`'), [exact, within]);
        assert!(told.is_none(), "{name} has one row");
    }
    rows
}

fn pose(at: [&str; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at})
}
fn block(id: &str, size: [&str; 3], at: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": pose(at)})
}
fn cone() -> Value {
    json!({"id": "b", "op": "cone", "base_radius": "8", "top_radius": "4", "height": "20",
        "pose": pose(["0", "0", "0"])})
}
/// A square sketch between two corners, in a plane across z at a height.
fn square(low: [&str; 2], high: [&str; 2], z: &str) -> Value {
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    json!({"id": "s", "op": "sketch", "plane": pose(["0", "0", z]), "loops": [[
        line("a", [high[0], low[1]]), line("b", high), line("c", [low[0], high[1]]),
        line("d", low)]]})
}
/// A prism with one side that is a spline.
fn bulged() -> [Value; 2] {
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    [
        json!({"id": "s", "op": "sketch", "plane": pose(["0", "0", "0"]), "loops": [[
            line("l0", ["14", "0"]), line("l1", ["14", "13"]),
            {"kind": "bezier", "id": "l2", "controls": [["10", "17"], ["4", "17"]],
                "to": ["0", "13"]},
            line("l3", ["0", "0"])]]}),
        json!({"id": "b", "op": "extrude", "profile": "s", "distance": "16"}),
    ]
}
/// A prism that leans, so that two of its sides are not square to the edges between its
/// top and the other two.
fn leaning() -> [Value; 2] {
    [
        square(["0", "0"], ["16", "20"], "0"),
        json!({"id": "b", "op": "extrude", "profile": "s", "distance": "14",
            "direction": ["0", "1/4", "1"]}),
    ]
}
/// A turned solid whose side is a spline.
fn vase() -> [Value; 2] {
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    [
        json!({"id": "s", "op": "sketch",
            "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
            "loops": [[line("base", ["12", "0"]),
                {"kind": "bezier", "id": "wall", "controls": [["17", "6"], ["9", "14"]],
                    "to": ["15", "20"]},
                line("top", ["0", "20"]), line("axis", ["0", "0"])]]}),
        json!({"id": "b", "op": "revolve", "profile": "s",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]}, "angle": "360"}),
    ]
}
/// A face of the step `b` by its role.
fn face(role: Value) -> Value {
    json!({"step": "b", "role": role})
}
fn side(segment: &str) -> Value {
    face(json!({"side": {"segment": segment}}))
}
/// A face of the opened part: 127 is its top and 139 its front.
fn given(key: u32) -> Value {
    json!({"step": "b", "role": {"imported": {"key": format!("#{key}")}}})
}
fn hole(at: [&str; 3], axis: [&str; 3]) -> Value {
    json!({"id": "x", "op": "hole", "target": "b", "diameter": "2", "tip": "flat",
        "depth": {"blind": "3"}, "at": [{"id": "h", "point": at, "direction": axis}]})
}

/// The steps of an example, and whether its first one is the opened part.
struct Example {
    steps: Vec<Value>,
    opened: bool,
}

fn examples() -> Vec<(&'static str, Way, Example)> {
    use Way::{Exact, Within};
    let own = |steps: Vec<Value>| Example {
        steps,
        opened: false,
    };
    let part = |steps: Vec<Value>| Example {
        steps,
        opened: true,
    };
    let cube = || block("b", ["20", "16", "6"], ["-10", "-8", "0"]);
    let z = || json!(["0", "0", "1"]);
    let under = || square(["4", "4"], ["6", "6"], "-5");
    let over = || square(["4", "4"], ["6", "6"], "0");
    let round = |faces: [Value; 2]| json!({"id": "x", "op": "fillet", "body": "b", "radius": "1", "edges": [{"between": faces}]});
    let changing = |faces: [Value; 2], end: Value| {
        json!({"id": "x", "op": "fillet_variable", "body": "b", "edges": [{
            "edge": {"between": faces}, "from": {"faces": [faces[0], faces[1], end]},
            "radius": {"kind": "linear", "start": "1", "end": "2"}}]})
    };
    let even = |faces: [Value; 2]| {
        json!({"id": "x", "op": "fillet_g2", "body": "b", "radius": "1",
            "edges": [{"between": faces}]})
    };
    let bevel = |faces: [Value; 2]| {
        json!({"id": "x", "op": "chamfer", "body": "b", "distance": "1",
            "edges": [{"between": faces}]})
    };
    let to = |limit: Value| {
        json!({"id": "x", "op": "extrude_to", "target": "b", "profile": "s", "direction": z(),
            "limit": {"face": limit}})
    };
    let next = || json!({"id": "x", "op": "extrude_next", "target": "b", "profile": "s"});
    let on = |face: Value| {
        json!({"id": "x", "op": "extrude_on_face", "profile": "s", "body": "b", "face": face,
            "normal_direction": z(), "x_direction": ["1", "0", "0"], "offset": "0",
            "distance": "3"})
    };
    let shell = || json!({"id": "x", "op": "shell", "body": "b", "thickness": "1", "open": []});
    let inward = || json!({"id": "x", "op": "offset", "body": "b", "distance": "-1"});
    let plate = |face: Value| {
        json!({"id": "x", "op": "thicken", "body": "b", "faces": [{"face": face}],
            "thickness": "2", "side": "front"})
    };
    let lean = |face: Value| {
        json!({"id": "x", "op": "draft", "body": "b", "faces": [{"face": face}], "pull": z(),
            "angle": "5", "neutral": {"point": ["0", "0", "0"], "normal": z()}})
    };
    let row = || {
        json!({"id": "x", "op": "pattern", "body": "b",
            "layout": {"linear": {"vector": ["100", "0", "0"], "count": 2}}})
    };
    let pair = || {
        json!({"id": "x", "op": "mirror", "body": "b", "keep_original": false,
            "plane": {"point": ["15", "0", "0"], "normal": ["1", "0", "0"]}})
    };
    let half = || {
        json!({"id": "x", "op": "split", "target": "b", "plane": pose(["0", "0", "3"]),
            "keep": "above"})
    };
    let raised = |face: Value| {
        json!({"id": "x", "op": "wrap", "profile": "s", "body": "b", "face": face,
            "mode": "emboss", "height": "1"})
    };
    let peg = |id: &str| {
        json!({"id": id, "op": "cylinder", "radius": "1", "height": "30",
            "pose": pose(["5", "5", "-10"])})
    };
    let mark = || json!({"id": "x", "op": "imprint", "target": "b", "tool": "t"});
    let cut =
        || json!({"id": "x", "op": "boolean", "kind": "subtract", "target": "b", "tool": "t"});
    let ring = || json!({"id": "b", "op": "torus", "major": "5", "minor": "1", "pose": pose(["0", "0", "0"])});
    let flat = |x: &str| block("t", ["20", "20", "20"], [x, "-10", "-10"]);
    let ball = || json!({"id": "t", "op": "sphere", "radius": "3", "pose": pose(["7", "0", "8"])});
    let sections = || {
        vec![
            {
                let mut low = square(["-5", "-5"], ["5", "5"], "0");
                low["id"] = json!("low");
                low
            },
            {
                let mut high = square(["-3", "-4"], ["3", "4"], "10");
                high["id"] = json!("high");
                high
            },
            json!({"id": "x", "op": "loft", "shape": "ruled", "sections": [
                {"profile": "low", "start": ["a"]}, {"profile": "high", "start": ["a"]}]}),
        ]
    };
    let [side_s, side_b] = [bulged(), vase()];
    let with = |first: &[Value], last: Value| {
        let mut all = first.to_vec();
        all.push(last);
        own(all)
    };
    let (top, front) = (|| given(127), || given(139));
    let (x, y) = (|| side("x_max"), || side("y_max"));
    let end = || face(json!("end"));
    vec![
        (
            "block",
            Exact,
            own(vec![block("x", ["1", "2", "3"], ["0", "0", "0"])]),
        ),
        (
            "cylinder",
            Exact,
            own(vec![
                json!({"id": "x", "op": "cylinder", "radius": "2", "height": "5",
                "pose": pose(["0", "0", "0"])}),
            ]),
        ),
        (
            "sphere",
            Exact,
            own(vec![json!({"id": "x", "op": "sphere", "radius": "2",
                "pose": pose(["0", "0", "0"])})]),
        ),
        (
            "cone",
            Exact,
            own(vec![{
                let mut own = cone();
                own["id"] = json!("x");
                own
            }]),
        ),
        (
            "torus",
            Exact,
            own(vec![
                json!({"id": "x", "op": "torus", "major": "5", "minor": "1",
                "pose": pose(["0", "0", "0"])}),
            ]),
        ),
        (
            "extrude",
            Exact,
            own(vec![
                over(),
                json!({"id": "x", "op": "extrude", "profile": "s", "distance": "4"}),
            ]),
        ),
        (
            "extrude_tapered",
            Exact,
            own(vec![
                over(),
                json!({"id": "x", "op": "extrude_tapered", "profile": "s",
                "distance": "4", "angle": "5"}),
            ]),
        ),
        (
            "extrude_through",
            Exact,
            own(vec![
                cube(),
                under(),
                json!({"id": "x", "op": "extrude_through", "target": "b", "profile": "s"}),
            ]),
        ),
        (
            "extrude_from",
            Exact,
            own(vec![
                cube(),
                under(),
                json!({"id": "x", "op": "extrude_from", "target": "b",
                "profile": "s", "start": {"face": end()}, "distance": "4"}),
            ]),
        ),
        ("extrude_to", Exact, own(vec![cube(), under(), to(end())])),
        ("extrude_to", Within, part(vec![under(), to(top())])),
        ("extrude_next", Exact, own(vec![cube(), under(), next()])),
        ("extrude_next", Within, part(vec![under(), next()])),
        (
            "extrude_on_face",
            Exact,
            own(vec![cube(), over(), on(end())]),
        ),
        ("extrude_on_face", Within, part(vec![over(), on(top())])),
        ("revolve", Exact, {
            let mut all = side_b.to_vec();
            all[1]["id"] = json!("x");
            own(all)
        }),
        (
            "hole",
            Exact,
            own(vec![cube(), hole(["5", "5", "6"], ["0", "0", "-1"])]),
        ),
        (
            "hole",
            Within,
            own(vec![cone(), hole(["6", "0", "10"], ["-1", "0", "0"])]),
        ),
        ("boolean", Exact, own(vec![cube(), peg("t"), cut()])),
        ("boolean", Within, own(vec![cone(), ball(), cut()])),
        // A flat takes a side off a ring: one closed cut, or two round the tube.
        ("boolean", Exact, own(vec![ring(), flat("9/2"), cut()])),
        ("boolean", Within, own(vec![ring(), flat("3"), cut()])),
        ("imprint", Exact, own(vec![cube(), peg("t"), mark()])),
        ("imprint", Within, part(vec![peg("t"), mark()])),
        ("split", Exact, own(vec![cube(), half()])),
        ("split", Within, part(vec![half()])),
        ("fillet", Exact, own(vec![cube(), round([x(), y()])])),
        ("fillet", Within, with(&side_s, round([end(), side("l3")]))),
        (
            "fillet_variable",
            Exact,
            own(vec![cube(), changing([x(), y()], end())]),
        ),
        (
            "fillet_variable",
            Within,
            with(&leaning(), changing([end(), side("b")], side("a"))),
        ),
        ("fillet_g2", Exact, own(vec![cube(), even([x(), y()])])),
        (
            "fillet_g2",
            Within,
            with(&leaning(), even([end(), side("b")])),
        ),
        ("chamfer", Exact, own(vec![cube(), bevel([x(), y()])])),
        ("chamfer", Within, part(vec![bevel([top(), front()])])),
        ("shell", Exact, own(vec![cube(), shell()])),
        ("shell", Within, with(&side_b, shell())),
        ("offset", Exact, own(vec![cube(), inward()])),
        ("offset", Within, with(&side_b, inward())),
        ("thicken", Exact, own(vec![cube(), plate(end())])),
        ("thicken", Within, part(vec![plate(top())])),
        ("draft", Exact, own(vec![cube(), lean(x())])),
        ("draft", Within, part(vec![lean(front())])),
        (
            "sweep",
            Exact,
            own(vec![
                over(),
                json!({"id": "p", "op": "path", "start": ["4", "4", "0"], "segments": [
                    {"kind": "line", "id": "q", "to": ["4", "4", "9"]}]}),
                json!({"id": "x", "op": "sweep", "profile": "s", "path": "p",
                    "orientation": "fixed"}),
            ]),
        ),
        ("loft", Exact, own(sections())),
        ("wrap", Exact, own(vec![cube(), over(), raised(end())])),
        ("wrap", Within, part(vec![over(), raised(top())])),
        (
            "fill",
            Exact,
            own(vec![
                cube(),
                json!({"id": "x", "op": "fill", "body": "b", "face": end()}),
            ]),
        ),
        (
            "fill",
            Within,
            part(vec![
                json!({"id": "x", "op": "fill", "body": "b", "face": front()}),
            ]),
        ),
        ("pattern", Exact, own(vec![cube(), row()])),
        ("pattern", Within, part(vec![row()])),
        ("mirror", Exact, own(vec![cube(), pair()])),
        ("mirror", Within, part(vec![pair()])),
        (
            "twist",
            Within,
            own(vec![
                block("b", ["10", "10", "30"], ["-5", "-5", "0"]),
                json!({"id": "x", "op": "twist", "body": "b", "angle": "45", "length": "30",
                    "axis": {"point": ["0", "0", "0"], "direction": z()}}),
            ]),
        ),
        (
            "bend",
            Within,
            own(vec![
                block("b", ["30", "2", "20"], ["-15", "19", "0"]),
                json!({"id": "x", "op": "bend", "body": "b", "toward": ["0", "1", "0"],
                    "radius": "20",
                    "axis": {"point": ["0", "0", "0"], "direction": z()}}),
            ]),
        ),
        ("form", Within, {
            let cage = serde_json::to_value(form_cages::boxed([1, 1, 1])).unwrap();
            own(vec![json!({"id": "x", "op": "form", "cage": cage})])
        }),
        ("import_step", Within, part(vec![])),
    ]
}

#[allow(dead_code)]
#[path = "form_cages/mod.rs"]
mod form_cages;

#[test]
fn every_row_is_what_the_kernel_does() {
    let rows = table();
    let sha = catallax_import::sha256_hex(LOOSE);
    let step = StepId::new("b").unwrap();
    let opened: OpenedStep = open_step(
        LOOSE,
        &sha,
        &step,
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let files = ImportFiles::from([(sha.clone(), LOOSE)]);
    let opened = OpenedFiles::from([(sha.clone(), Arc::new(opened))]);
    let mut wrong = Vec::new();
    let mut shown = BTreeSet::new();
    for (name, way, example) in examples() {
        shown.insert((name, way));
        let mut steps = example.steps;
        if example.opened {
            steps.insert(
                0,
                json!({"id": "b", "op": "import_step",
                "file": {"name": "part.step", "sha256": sha}, "pose": pose(["0", "0", "0"])}),
            );
        }
        let last = steps.last().unwrap();
        assert_eq!(last["op"], name);
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": name, "steps": steps,
            "result": last["id"]});
        let recipe = match Recipe::parse(&recipe.to_string()) {
            Ok(recipe) => recipe,
            Err(why) => {
                wrong.push(format!("{name} {way:?}: {why}"));
                continue;
            }
        };
        let none = OpenedFiles::default();
        let opened = if example.opened { &opened } else { &none };
        let (built, work) = with_operation_budget(20_000_000, || {
            evaluate_outcome_with_opened(&recipe, None, &files, opened, &mut Decider::default())
        });
        match built {
            Ok(EvaluationOutcome::Model(made)) => {
                let found = match made.checkpoint() {
                    Some(_) => Way::Exact,
                    None => Way::Within,
                };
                if found != way {
                    wrong.push(format!("{name} {way:?}: it is {found:?}"));
                }
                if work.refunded > A_NO {
                    wrong.push(format!("{name} {way:?}: a no cost {}", work.refunded));
                }
            }
            Err(why) => wrong.push(format!("{name} {way:?}: {why}")),
        }
    }
    // An exact file reads exactly, which `opened_steps.rs` and the importer's own tests hold.
    shown.insert(("import_step", Way::Exact));
    for (name, cells) in &rows {
        for (way, cell) in [Way::Exact, Way::Within].into_iter().zip(cells) {
            if shown.contains(&(*name, way)) == (*cell == "never") {
                wrong.push(format!("{name} {way:?}: the table says {cell}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Every operation that a recipe can name is in the table, or in the list under it.
#[test]
fn every_operation_has_its_row() {
    let rows = table();
    let (_, after) = TABLE.split_once("do not choose:").unwrap();
    let others: BTreeSet<&str> = after.split('`').skip(1).step_by(2).collect();
    let source = include_str!("../../catallax-recipe/src/operation.rs");
    let (_, names) = source
        .split_once("match self {\n            Operation::Block")
        .unwrap();
    let (names, _) = names.split_once("\n        }").unwrap();
    let names: BTreeSet<&str> = names.split('"').skip(1).step_by(2).collect();
    assert!(names.len() > 40, "{names:?}");
    let told: BTreeSet<&str> = rows.keys().copied().chain(others.iter().copied()).collect();
    assert_eq!(told, names);
    assert!(rows.keys().all(|name| !others.contains(name)));
}
