//! Where a hole starts (docs/RECIPE.md section 4.3): on its start face, clear
//! of that face's lip, and not in what stands in front of it.
//!
//! Every part is drilled twice, exact and read from a file with one corner
//! 0.003 mm off its faces. The volume taken is worked out by hand, and the two
//! results are compared along lines.

use catallax_features::{EvaluationOutcome, ImportFiles, OpenedFiles, evaluate};
use catallax_import::tolerant::{edit::EditSolid, opened::open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{HolePart, Recipe, Role, StepId};
use serde_json::{Value, json};
use std::{f64::consts::PI, sync::Arc};

fn pose(rotation: [&str; 4], at: [&str; 3]) -> Value {
    json!({"rotation": rotation, "translation": at})
}

fn block(id: &str, low: [i32; 3], high: [i32; 3]) -> Value {
    let size: Vec<String> = (0..3).map(|i| (high[i] - low[i]).to_string()).collect();
    let at = low.map(|x| x.to_string());
    json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// Joins or cuts blocks one after another. The result is named `part`.
fn made(first: Value, rest: &[(&str, Value)]) -> Vec<Value> {
    let mut last = first["id"].as_str().unwrap().to_owned();
    let mut steps = vec![first];
    for (i, (kind, tool)) in rest.iter().enumerate() {
        let id = if i + 1 == rest.len() {
            "part".to_owned()
        } else {
            format!("part-{i}")
        };
        steps.push(tool.clone());
        steps.push(boolean(&id, kind, &last, tool["id"].as_str().unwrap()));
        last = id;
    }
    steps
}

/// A profile in the xz plane, 20 long in y.
fn extruded(outline: Value) -> Vec<Value> {
    vec![
        json!({"id": "section", "op": "sketch", "plane": pose(["1", "1", "0", "0"], ["0", "0", "0"]),
            "loops": [outline]}),
        json!({"id": "part", "op": "extrude", "profile": "section", "direction": ["0", "1", "0"],
            "distance": "20"}),
    ]
}

fn line(id: &str, to: [&str; 2]) -> Value {
    json!({"kind": "line", "id": id, "to": to})
}

fn recipe(steps: &[Value], result: &str) -> Recipe {
    let recipe = json!({"format": "catallax-recipe/6", "name": "start", "steps": steps,
        "result": result});
    Recipe::parse(&recipe.to_string()).expect("a valid recipe")
}

fn written(built: &catallax_features::Built) -> Vec<u8> {
    let mut bytes = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    bytes
}

/// An exact body as a file with its first corner moved off its faces.
fn loosened(built: &catallax_features::Built) -> Vec<u8> {
    let text = String::from_utf8(written(built)).unwrap();
    let vertex = text.find("VERTEX_POINT(").expect("a corner");
    let from = vertex + text[vertex..].find(",#").unwrap() + 2;
    let to = from + text[from..].find(')').unwrap();
    let key = format!("#{}=CARTESIAN_POINT(", &text[from..to]);
    let start = text.find(&key).expect("the corner's point");
    let open = start + text[start..].find(",(").unwrap() + 2;
    let close = open + text[open..].find(')').unwrap();
    let mut at: Vec<f64> = text[open..close]
        .split(',')
        .map(|x| x.trim().parse().unwrap())
        .collect();
    at[2] += 0.003;
    let moved: Vec<String> = at.iter().map(|x| format!("{x:?}")).collect();
    let new = format!("#9999999=CARTESIAN_POINT('',({}));\n", moved.join(","));
    let mut out = String::new();
    out.push_str(&text[..from]);
    out.push_str("9999999");
    out.push_str(&text[to..]);
    let end = out.rfind("ENDSEC;").unwrap();
    out.insert_str(end, &new);
    out.into_bytes()
}

/// The parts of upright lines inside a solid, over a square.
fn spans(solid: &EditSolid) -> Vec<Option<Vec<[f64; 2]>>> {
    let at = |k: i32| f64::from(k) * 0.1937 + 0.0713;
    let lines: Vec<_> = (-60..170)
        .flat_map(|i| (-60..170).map(move |j| [[at(i), at(j), -50.0], [0.0, 0.0, 1.0]]))
        .collect();
    solid.spans_inside(&lines, &mut Decider::default()).unwrap()
}

struct Case {
    name: &'static str,
    part: Vec<Value>,
    hole: Value,
    taken: f64,
}

fn hole(at: [&str; 3], direction: [&str; 3], diameter: &str, depth: Value, head: Value) -> Value {
    let mut hole = json!({"id": "drilled", "op": "hole", "target": "part", "diameter": diameter,
        "depth": depth, "tip": "flat",
        "at": [{"id": "h", "point": at, "direction": direction}]});
    if !head.is_null() {
        hole["head"] = head;
    }
    hole
}

/// The mean of a function of x over a disc.
fn over_disc([x, r]: [f64; 2], height: impl Fn(f64) -> f64) -> f64 {
    let n = 200_000;
    (0..n)
        .map(|k| {
            let turn = PI * (f64::from(k) + 0.5) / f64::from(n);
            let u = r * turn.cos();
            // The chord at u, by the turn that reaches it.
            2.0 * (r * turn.sin()).powi(2) * height(x + u) * PI / f64::from(n)
        })
        .sum()
}

fn cases() -> Vec<Case> {
    let down = ["0", "0", "-1"];
    let none = Value::Null;
    let through = || json!("through");
    let blind = |h: &str| json!({"blind": h});
    let channel = || {
        made(
            block("whole", [0, 0, 0], [30, 20, 20]),
            &[("subtract", block("slot", [-1, -1, 2], [31, 16, 18]))],
        )
    };
    // The floor rises from 2 at x = 0 to 8 at x = 24, under a 2 mm roof.
    let sloping = || {
        extruded(json!([
            line("floor", ["24", "8"]),
            line("wall", ["24", "18"]),
            line("ceiling", ["0", "18"]),
            line("edge", ["0", "20"]),
            line("top", ["30", "20"]),
            line("back", ["30", "0"]),
            line("bottom", ["0", "0"]),
            line("front", ["0", "2"]),
        ]))
    };
    // The curve rises to 2 at x = 2, under a roof at 3.
    let arched = || {
        extruded(json!([
            {"kind": "bezier", "id": "wall", "controls": [["2", "4"]], "to": ["4", "0"]},
            line("right", ["4", "-1"]),
            line("bottom", ["-1", "-1"]),
            line("back", ["-1", "4"]),
            line("top", ["4", "4"]),
            line("end", ["4", "3"]),
            line("ceiling", ["0", "3"]),
            line("inner", ["0", "0"]),
        ]))
    };
    // A bar 20 across under a plate 4 above it.
    let bar = || {
        made(
            json!({"id": "bar", "op": "cylinder", "radius": "10", "height": "40",
                "pose": pose(["1", "-1", "0", "0"], ["0", "0", "0"])}),
            &[
                ("union", block("web", [-8, 34, 0], [8, 38, 16])),
                ("union", block("plate", [-8, 2, 14], [8, 38, 16])),
            ],
        )
    };
    let under_plate = || {
        made(
            block("base", [0, 0, 0], [20, 20, 10]),
            &[
                ("union", block("web", [16, 0, 10], [20, 20, 14])),
                ("union", block("plate", [0, 0, 14], [20, 20, 16])),
            ],
        )
    };
    let mut bored = under_plate();
    bored.last_mut().unwrap()["id"] = json!("solid");
    bored.push(
        json!({"id": "bore", "op": "cylinder", "radius": "2", "height": "11",
        "pose": pose(["1", "0", "0", "0"], ["8", "8", "-1"])}),
    );
    bored.push(boolean("part", "subtract", "solid", "bore"));
    let wide = |diameter: &str| json!({"counterbore": {"diameter": diameter, "depth": "2"}});
    let round = |x: f64| (100.0 - x * x).sqrt();
    vec![
        Case {
            name: "channel, blind",
            part: channel(),
            hole: hole(["15", "8", "2"], down, "4", blind("2"), none.clone()),
            taken: 8.0 * PI,
        },
        Case {
            name: "channel, through",
            part: channel(),
            hole: hole(["15", "8", "2"], down, "4", through(), none.clone()),
            taken: 8.0 * PI,
        },
        Case {
            name: "channel, from the outside",
            part: channel(),
            hole: hole(["15", "8", "20"], down, "4", through(), none.clone()),
            taken: 16.0 * PI,
        },
        Case {
            name: "sloping floor",
            part: sloping(),
            hole: hole(["12", "10", "5"], down, "4", through(), none.clone()),
            taken: 20.0 * PI,
        },
        Case {
            name: "sloping floor beside a wall",
            part: sloping(),
            hole: hole(["23", "10", "31/4"], down, "4", through(), none.clone()),
            taken: 31.0 * PI,
        },
        Case {
            name: "top of a bar",
            part: bar(),
            hole: hole(["0", "15", "10"], down, "4", blind("5"), none.clone()),
            taken: over_disc([0.0, 2.0], |x| round(x) - 5.0),
        },
        Case {
            name: "side of a bar",
            part: bar(),
            hole: hole(["6", "15", "8"], down, "4", blind("5"), none.clone()),
            taken: over_disc([6.0, 2.0], |x| round(x) - 3.0),
        },
        Case {
            name: "spline face",
            part: arched(),
            hole: hole(["1", "10", "3/2"], down, "1", through(), none.clone()),
            taken: over_disc([1.0, 0.5], |x| 2.0 * x - 0.5 * x * x + 1.0),
        },
        Case {
            name: "pocket floor narrower than the head",
            part: made(
                block("whole", [0, 0, 0], [20, 20, 10]),
                &[("subtract", block("pocket", [7, 7, 6], [13, 13, 11]))],
            ),
            hole: hole(["10", "10", "6"], down, "4", through(), wide("10")),
            taken: 66.0 * PI,
        },
        Case {
            name: "head beside a wall",
            part: made(
                block("whole", [0, 0, 0], [20, 20, 15]),
                &[("subtract", block("step", [-1, -1, 5], [12, 21, 16]))],
            ),
            hole: hole(["10", "10", "5"], down, "4", through(), wide("8")),
            taken: 44.0 * PI,
        },
        Case {
            name: "point inside the material",
            part: under_plate(),
            hole: hole(["8", "8", "6"], down, "4", blind("3"), none.clone()),
            taken: 28.0 * PI,
        },
        Case {
            name: "an older bore made wider",
            part: bored,
            hole: hole(["8", "8", "10"], down, "6", blind("4"), none),
            taken: 20.0 * PI,
        },
    ]
}

fn volume(built: &catallax_features::Built) -> f64 {
    let found = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    0.5 * (found.lo.to_f64_nearest() + found.hi.to_f64_nearest())
}

fn check(case: &Case) -> Result<(), String> {
    let dec = &mut Decider::default();
    let source = evaluate(&recipe(&case.part, "part"), dec).map_err(|e| format!("part: {e}"))?;
    let mut steps = case.part.clone();
    steps.push(case.hole.clone());
    let (built, work) = with_operation_budget(100_000_000, || {
        evaluate(&recipe(&steps, "drilled"), &mut Decider::default())
    });
    let built = built.map_err(|e| format!("exact: {e}, {work:?}"))?;
    if !built.model.check(built.result).is_empty() {
        return Err("exact: topology".into());
    }
    let taken = volume(&source) - volume(&built);
    if (taken - case.taken).abs() > 1e-5 {
        return Err(format!("exact: {taken} taken, not {}", case.taken));
    }
    // The same part within a tolerance.
    let bytes: &'static [u8] = loosened(&source).leak();
    let sha256 = catallax_import::sha256_hex(bytes);
    let id = StepId::new("part").unwrap();
    let opened = open_step(bytes, &sha256, &id, Default::default(), dec)
        .map_err(|e| format!("open: {e:?}"))?;
    let steps = [
        json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": sha256},
            "pose": pose(["1", "0", "0", "0"], ["0", "0", "0"])}),
        case.hole.clone(),
    ];
    let files = ImportFiles::from([(sha256.clone(), bytes)]);
    let opened = OpenedFiles::from([(sha256, Arc::new(opened))]);
    let (within, work) = with_operation_budget(20_000_000, || {
        catallax_features::evaluate_outcome_with_opened(
            &recipe(&steps, "drilled"),
            None,
            &files,
            &opened,
            &mut Decider::default(),
        )
    });
    let within = match within {
        Ok(EvaluationOutcome::Tolerant(within)) => within,
        Ok(_) => return Err("the loosened part is exact".into()),
        Err(e) => return Err(format!("within a tolerance: {e}, {work:?}")),
    };
    // The exact result as its own file says it.
    let own = written(&built);
    let own = open_step(
        &own,
        &catallax_import::sha256_hex(&own),
        &id,
        Default::default(),
        dec,
    )
    .map_err(|e| format!("exact, reopened: {e:?}"))?;
    let own = EditSolid::of_opened(&own, &id, None, dec).map_err(|e| e.to_string())?;
    let other = EditSolid::of_opened(within.opened(), &id, None, dec).map_err(|e| e.to_string())?;
    let mut read = 0;
    for (i, (a, b)) in spans(&own).iter().zip(&spans(&other)).enumerate() {
        let (Some(a), Some(b)) = (a, b) else { continue };
        read += usize::from(!a.is_empty());
        let ends = |s: &[[f64; 2]]| s.iter().flatten().copied().collect::<Vec<_>>();
        let (a, b) = (ends(a), ends(b));
        if a.len() != b.len() || a.iter().zip(&b).any(|(a, b)| (a - b).abs() > 0.02) {
            return Err(format!("line {i}: exact {a:?}, within a tolerance {b:?}"));
        }
    }
    if read < 100 {
        return Err(format!("only {read} lines through the part"));
    }
    Ok(())
}

#[test]
fn a_hole_starts_on_its_face_in_both_ways() {
    let wrong: Vec<String> = cases()
        .iter()
        .filter_map(|case| check(case).err().map(|e| format!("{}: {e}", case.name)))
        .collect();
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The flat under a wall beside the mouth is a face of its own, with a name.
#[test]
fn the_flat_a_hole_starts_with_has_a_name() {
    let case = cases()
        .into_iter()
        .find(|case| case.name == "head beside a wall")
        .unwrap();
    let mut steps = case.part;
    steps.push(case.hole);
    let built = evaluate(&recipe(&steps, "drilled"), &mut Decider::default()).unwrap();
    let starts = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .flat_map(|face| built.model.face_origins(face).to_vec())
        .filter(|o| {
            matches!(
                o.role,
                Role::Hole {
                    part: HolePart::Start,
                    ..
                }
            )
        })
        .count();
    assert_eq!(starts, 1);
}

/// The field takes the same material.
#[test]
fn a_hole_starts_on_its_face_in_the_field() {
    use catallax_field::{Location, Plan, Workspace};
    use catallax_shapes::RPoint3;
    let mut wrong = Vec::new();
    for (name, places) in [
        (
            "channel, through",
            [("15", "8", "1", false), ("15", "8", "19", true)],
        ),
        (
            "sloping floor",
            [("12", "10", "1", false), ("12", "10", "19", true)],
        ),
        (
            "sloping floor beside a wall",
            [("49/2", "10", "15/2", false), ("49/2", "10", "9", true)],
        ),
        (
            "head beside a wall",
            [("13", "10", "4", false), ("13", "10", "6", true)],
        ),
        (
            "an older bore made wider",
            [("21/2", "8", "9", false), ("21/2", "8", "15", true)],
        ),
    ] {
        let case = cases().into_iter().find(|case| case.name == name).unwrap();
        let mut steps = case.part;
        steps.push(case.hole);
        let plan = match Plan::compile(&recipe(&steps, "drilled")) {
            Ok(plan) => plan,
            Err(e) => {
                wrong.push(format!("{name}: {e}"));
                continue;
            }
        };
        for (x, y, z, material) in places {
            let [x, y, z] = [x, y, z].map(|q| catallax_numbers::Rational::parse(q).unwrap());
            let found = plan
                .proven(&RPoint3::new(x, y, z.clone()), &mut Workspace::default())
                .location;
            if found
                != if material {
                    Location::Inside
                } else {
                    Location::Outside
                }
            {
                wrong.push(format!("{name}: {found:?} at height {z:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}
