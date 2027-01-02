//! A part built from its recipe ("made") against the same steps on its opened twin.
//!
//! The twin is the base part written to STEP, with one corner moved 0.0002 mm, and opened again,
//! so that the editing engine for opened files runs the steps. For each case the test compares the
//! verdict (built, or the refusal code), the volume to 1e-6 mm3, and for a curvature round the work
//! spent, which may differ by a factor of two. KNOWN lists the cases that differ today, each with
//! its class and the fault it belongs to. An entry goes when its fault is cured, and KNOWN is to be
//! empty at the end of the job.

use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate,
    evaluate_outcome_with_opened, model_body::ModelBody,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex};

/// Case name, class, and why. The classes are "verdict", "volume", "not weighed" and "work".
const KNOWN: &[(&str, &str, &str)] = &[
    (
        "P1/S3",
        "volume",
        "T1: chamfer on the twin leaves out the flat face where three bevels meet.",
    ),
    (
        "P1/S5",
        "work",
        "No fault id: the twin costs 8 times the work of the made part here, the other way round from F4.",
    ),
    (
        "P2/S3",
        "volume",
        "T1: chamfer on the twin leaves out the flat face where three bevels meet.",
    ),
    (
        "P2/S5",
        "volume",
        "F4: the made part fits its curvature round, and it weighs about 5e-5 mm3 from the twin.",
    ),
    (
        "P3/S1",
        "verdict",
        "T2: the twin refuses to round all edges of the L.",
    ),
    (
        "P3/S3",
        "volume",
        "T1: the flat corner faces are left out, and they do not account for all of the 5.3 mm3 on the L.",
    ),
    (
        "P3/S5",
        "work",
        "F4: the curvature round costs the made part more than twice the work it costs the twin.",
    ),
    (
        "P4/S5",
        "work",
        "F4: the curvature round costs the made part more than twice the work it costs the twin.",
    ),
    (
        "P4/S6",
        "not weighed",
        "T5: the hollowed pocket part cannot be weighed as a made part.",
    ),
    (
        "P5/S5",
        "volume",
        "F4: the made part fits its curvature round, and it weighs about 5e-5 mm3 from the twin.",
    ),
    (
        "P6/S3",
        "volume",
        "T1: chamfer on the twin leaves out the flat face where three bevels meet.",
    ),
    (
        "P6/S5",
        "work",
        "F4: the curvature round costs the made part more than twice the work it costs the twin.",
    ),
    (
        "P7/S5",
        "volume",
        "F4: the made part fits its curvature round, and it weighs about 5e-5 mm3 from the twin.",
    ),
    (
        "P8/S3",
        "volume",
        "T1: chamfer on the twin leaves out the flat face where three bevels meet.",
    ),
    (
        "P8/S5",
        "work",
        "F4: the curvature round costs the made part more than twice the work it costs the twin.",
    ),
    (
        "H3-r2-curvature",
        "volume",
        "T6: the curvature corner differs by 0.016 mm3.",
    ),
    (
        "H3-r2-g2",
        "volume",
        "T6: the g2 corner differs by 1.2e-6 mm3, which is just over the limit.",
    ),
    (
        "H4-order-abc",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H4-order-acb",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H4-order-bac",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H4-order-bca",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H4-order-cab",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H4-order-cba",
        "verdict",
        "T3: the twin refuses the third of the rounds of 1, 2 and 3 at one corner.",
    ),
    (
        "H7-three-at-corner",
        "volume",
        "T1: chamfer on the twin leaves out the flat face where three bevels meet.",
    ),
    (
        "H7-L-all",
        "volume",
        "T1: ten flat corner faces are left out, and they do not account for all of the 0.67 mm3 on the L.",
    ),
];

fn at(p: [&str; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": p})
}
fn block(id: &str, low: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": at(low)})
}
fn cylinder(id: &str, low: [&str; 3], r: &str, h: &str) -> Value {
    json!({"id": id, "op": "cylinder", "radius": r, "height": h, "pose": at(low)})
}
fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}
fn line(id: &str, to: [&str; 2]) -> Value {
    json!({"kind": "line", "id": id, "to": to})
}
fn recipe(steps: &[Value]) -> Result<Recipe, String> {
    let result = steps.last().unwrap()["id"].clone();
    let value = json!({"format": "catallax-recipe/6", "name": "twin", "steps": steps,
        "result": result});
    Recipe::parse(&value.to_string()).map_err(|e| format!("{e}"))
}

/// A face by where it is: the role on the exact part, and its area and middle.
#[derive(Clone)]
struct Face {
    step: &'static str,
    role: Value,
    area: f64,
    middle: [f64; 3],
}
fn face(step: &'static str, role: &str, area: f64, middle: [f64; 3]) -> Face {
    let role = match role {
        "start" | "end" => json!(role),
        segment => json!({"side": {"segment": segment}}),
    };
    Face {
        step,
        role,
        area,
        middle,
    }
}

/// A base part of the first table, with the faces and points its steps use.
struct Part {
    name: &'static str,
    steps: Vec<Value>,
    faces: Vec<(&'static str, Face)>,
    /// The faces of the one edge of S2 and S5.
    edge: [&'static str; 2],
    /// A straight edge: its two faces and the face at its start.
    straight: Option<[&'static str; 3]>,
    top: &'static str,
    draft: Option<&'static str>,
    hole: Option<[&'static str; 3]>,
    corner: Option<[&'static str; 3]>,
}

fn box_faces(step: &'static str) -> Vec<(&'static str, Face)> {
    vec![
        ("top", face(step, "end", 1200.0, [20.0, 15.0, 15.0])),
        ("front", face(step, "y_min", 600.0, [20.0, 0.0, 7.5])),
        ("left", face(step, "x_min", 450.0, [0.0, 15.0, 7.5])),
    ]
}

fn parts() -> Vec<Part> {
    let base = |id| block(id, ["0", "0", "0"], ["40", "30", "15"]);
    let plain = |name, steps, faces| Part {
        name,
        steps,
        faces,
        edge: ["top", "front"],
        straight: Some(["front", "top", "left"]),
        top: "top",
        draft: Some("front"),
        hole: Some(["7", "7", "15"]),
        corner: Some(["-5", "-5", "10"]),
    };
    let p1 = plain("P1", vec![base("part")], box_faces("part"));

    let bored = 1200.0 - 25.0 * PI;
    let mut f2 = box_faces("b");
    f2[0].1 = face(
        "b",
        "end",
        bored,
        [(1200.0 * 20.0 - 25.0 * PI * 12.0) / bored, 15.0, 15.0],
    );
    f2.push(("bore", face("bore", "wall", 150.0 * PI, [12.0, 15.0, 7.5])));
    let mut p2 = plain(
        "P2",
        vec![
            base("b"),
            cylinder("bore", ["12", "15", "-1"], "5", "17"),
            boolean("part", "subtract", "b", "bore"),
        ],
        f2,
    );
    p2.edge = ["top", "bore"];

    let mut p3 = plain(
        "P3",
        vec![
            base("b"),
            block("cut_tool", ["15", "0", "6"], ["25", "30", "9"]),
            boolean("part", "subtract", "b", "cut_tool"),
        ],
        vec![
            ("top", face("b", "end", 450.0, [7.5, 15.0, 15.0])),
            (
                "front",
                face(
                    "b",
                    "y_min",
                    375.0,
                    [
                        (240.0 * 20.0 + 135.0 * 7.5) / 375.0,
                        0.0,
                        (240.0 * 3.0 + 135.0 * 10.5) / 375.0,
                    ],
                ),
            ),
            ("left", face("b", "x_min", 450.0, [0.0, 15.0, 7.5])),
        ],
    );
    p3.edge = ["top", "left"];
    p3.straight = Some(["top", "left", "front"]);

    let mut f4 = box_faces("b");
    f4[0].1 = face("b", "end", 920.0, [20.0, 15.0, 15.0]);
    let p4 = plain(
        "P4",
        vec![
            base("b"),
            block("cut_tool", ["10", "8", "9"], ["20", "14", "6"]),
            boolean("part", "subtract", "b", "cut_tool"),
        ],
        f4,
    );

    let p5 = Part {
        name: "P5",
        steps: vec![cylinder("part", ["0", "0", "0"], "10", "20")],
        faces: vec![
            ("top", face("part", "end", 100.0 * PI, [0.0, 0.0, 20.0])),
            ("wall", face("part", "wall", 400.0 * PI, [0.0, 0.0, 10.0])),
        ],
        edge: ["top", "wall"],
        straight: None,
        top: "top",
        draft: None,
        hole: None,
        corner: None,
    };

    let mut f6 = box_faces("b");
    f6[0].1 = face("b", "end", 1200.0 - 36.0 * PI, [20.0, 15.0, 15.0]);
    f6.push(("boss", face("boss", "end", 36.0 * PI, [20.0, 15.0, 23.0])));
    let mut p6 = plain(
        "P6",
        vec![
            base("b"),
            cylinder("boss", ["20", "15", "15"], "6", "8"),
            boolean("part", "union", "b", "boss"),
        ],
        f6,
    );
    p6.top = "boss";

    let p7 = Part {
        name: "P7",
        steps: vec![
            cylinder("low", ["0", "0", "0"], "10", "12"),
            cylinder("high", ["0", "0", "12"], "6", "14"),
            boolean("part", "union", "low", "high"),
        ],
        faces: vec![
            ("top", face("high", "end", 36.0 * PI, [0.0, 0.0, 26.0])),
            ("wall", face("high", "wall", 168.0 * PI, [0.0, 0.0, 19.0])),
        ],
        edge: ["top", "wall"],
        straight: None,
        top: "top",
        draft: None,
        hole: None,
        corner: None,
    };

    let slope = (30.0_f64 * 30.0 + 64.0).sqrt();
    let p8 = Part {
        name: "P8",
        steps: vec![
            json!({"id": "section", "op": "sketch",
                "plane": {"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "0"]},
                "loops": [[line("bottom", ["30", "0"]), line("back", ["30", "8"]),
                    line("slope", ["0", "16"]), line("front", ["0", "0"])]]}),
            json!({"id": "part", "op": "extrude", "profile": "section",
                "direction": ["0", "1", "0"], "distance": "20"}),
        ],
        faces: vec![
            (
                "top",
                face("part", "slope", 20.0 * slope, [15.0, 10.0, 12.0]),
            ),
            (
                "start",
                face(
                    "part",
                    "start",
                    360.0,
                    [4800.0 / 360.0, 0.0, 2240.0 / 360.0],
                ),
            ),
            ("left", face("part", "front", 320.0, [0.0, 10.0, 8.0])),
            ("back", face("part", "back", 160.0, [30.0, 10.0, 4.0])),
        ],
        edge: ["top", "start"],
        straight: Some(["start", "top", "left"]),
        top: "top",
        draft: Some("back"),
        hole: Some(["7", "7", "214/15"]),
        corner: Some(["-5", "-5", "11"]),
    };
    vec![p1, p2, p3, p4, p5, p6, p7, p8]
}

fn between(a: Value, b: Value) -> Value {
    json!({"between": [a, b]})
}

/// Step `s` on a part, with faces named by `name`. None where the pair means nothing.
fn steps_of(part: &Part, s: u32, name: Name) -> Option<Vec<Value>> {
    let edge = |pair: [&str; 2]| between(name(pair[0]), name(pair[1]));
    let build = || -> Vec<Value> {
        match s {
            1 => vec![
                json!({"id": "op", "op": "fillet", "body": "part", "radius": "1",
                "edges": "all"}),
            ],
            2 => vec![
                json!({"id": "op", "op": "fillet", "body": "part", "radius": "2",
                "edges": [edge(part.edge)]}),
            ],
            3 => vec![
                json!({"id": "op", "op": "chamfer", "body": "part", "distance": "1",
                "edges": "all"}),
            ],
            4 => {
                let [a, b, end] = part.straight.unwrap();
                vec![
                    json!({"id": "op", "op": "fillet_variable", "body": "part", "edges": [{
                    "edge": edge([a, b]),
                    "from": {"faces": [name(a), name(b), name(end)]},
                    "radius": {"kind": "linear", "start": "1", "end": "2"}}]}),
                ]
            }
            5 => vec![
                json!({"id": "op", "op": "fillet_g2", "body": "part", "radius": "2",
                "edges": [edge(part.edge)]}),
            ],
            6 => vec![
                json!({"id": "op", "op": "shell", "body": "part", "thickness": "1",
                "open": [{"face": name(part.top)}]}),
            ],
            7 => vec![json!({"id": "op", "op": "draft", "body": "part",
                "faces": [{"face": name(part.draft.unwrap())}], "pull": ["0", "0", "1"],
                "angle": "5",
                "neutral": {"point": ["0", "0", "0"], "normal": ["0", "0", "1"]}})],
            8 => vec![
                json!({"id": "op", "op": "hole", "target": "part", "diameter": "4",
                "depth": "through", "tip": "flat",
                "at": [{"id": "h", "point": part.hole.unwrap(), "direction": ["0", "0", "-1"]}]}),
            ],
            9 | 10 => vec![
                block("s_tool", part.corner.unwrap(), ["10", "10", "10"]),
                boolean(
                    "op",
                    if s == 9 { "subtract" } else { "union" },
                    "part",
                    "s_tool",
                ),
            ],
            _ => Vec::new(),
        }
    };
    let means = match s {
        4 => part.straight.is_some(),
        7 => part.draft.is_some(),
        8 => part.hole.is_some(),
        9 | 10 => part.corner.is_some(),
        _ => true,
    };
    means.then(build)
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
fn loosened(built: &catallax_features::Built) -> (Vec<u8>, bool) {
    let text = String::from_utf8(written(built)).unwrap();
    let Some(vertex) = text.find("VERTEX_POINT(") else {
        return (text.into_bytes(), false);
    };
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
    at[2] += 0.0002;
    let moved: Vec<String> = at.iter().map(|x| format!("{x:?}")).collect();
    let new = format!("#9999999=CARTESIAN_POINT('',({}));\n", moved.join(","));
    let mut out = String::new();
    out.push_str(&text[..from]);
    out.push_str("9999999");
    out.push_str(&text[to..]);
    let end = out.rfind("ENDSEC;").unwrap();
    out.insert_str(end, &new);
    (out.into_bytes(), true)
}

fn middle(e: &catallax_measure::Enclosure) -> f64 {
    0.5 * (e.lo.to_f64_nearest() + e.hi.to_f64_nearest())
}

fn exact_volume(
    model: &catallax_topology::Model,
    body: catallax_topology::BodyId,
    dec: &mut Decider,
) -> Result<f64, String> {
    catallax_measure::mass_properties(model, body, &Default::default(), dec)
        .map(|m| middle(&m.value.volume))
        .map_err(|r| format!("measure {}: {}", r.code, r.detail))
}

/// The volume of a result in mm3.
fn volume(done: &ModelBody) -> Result<f64, String> {
    let dec = &mut Decider::default();
    if let Some(checkpoint) = done.checkpoint() {
        let built = checkpoint.built();
        exact_volume(&built.model, built.result, dec)
    } else if let Some(opened) = done.opened() {
        let mut sum = 0.0;
        for i in 0..opened.bodies().len() {
            let weight = weigh_opened(opened, i, 1e-9, dec)
                .map_err(|r| format!("weigh {}: {}", r.code, r.detail))?;
            sum += weight.0.volume.value;
        }
        Ok(sum)
    } else {
        exact_volume(
            done.model().ok_or("no model")?,
            done.body().ok_or("no body")?,
            dec,
        )
    }
}

/// The face count of a result, body by body.
fn face_count(done: &ModelBody) -> String {
    let dec = &mut Decider::default();
    if let Some(checkpoint) = done.checkpoint() {
        let built = checkpoint.built();
        built.model.faces_of_body(built.result).len().to_string()
    } else if let Some(opened) = done.opened() {
        (0..opened.bodies().len())
            .map(|i| {
                weigh_opened(opened, i, 1e-6, dec)
                    .map_or_else(|_| "?".into(), |w| w.1.len().to_string())
            })
            .collect::<Vec<_>>()
            .join("+")
    } else {
        match (done.model(), done.body()) {
            (Some(model), Some(body)) => model.faces_of_body(body).len().to_string(),
            _ => "?".into(),
        }
    }
}

/// What one side of a case came to.
struct Side {
    /// None where it built, and the refusal's code and step where it did not.
    refusal: Option<(String, String)>,
    volume: Result<f64, String>,
    faces: String,
    work: u64,
}

impl Side {
    fn show(&self) -> String {
        if let Some((code, step)) = &self.refusal {
            return format!("refused {code} at {step}");
        }
        match &self.volume {
            Ok(volume) => format!("built {volume:.9} f{}", self.faces),
            Err(why) => {
                let why: String = why.chars().take(120).collect();
                format!("built, not weighed f{} ({why})", self.faces)
            }
        }
    }
}

fn build(steps: &[Value], files: &ImportFiles, opened: &OpenedFiles) -> Side {
    let recipe = recipe(steps).expect("the recipe of a case");
    let (built, work) = with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, files, opened, &mut Decider::default())
    });
    let mut side = Side {
        refusal: None,
        volume: Err("no result".into()),
        faces: "?".into(),
        work: work.used,
    };
    match built {
        Ok(EvaluationOutcome::Model(done)) => {
            side.volume = volume(&done);
            side.faces = face_count(&done);
        }
        Ok(_) => side.refusal = Some(("no model".into(), "-".into())),
        Err(BuildError::Geometry { step, refusal }) => {
            side.refusal = Some((refusal.code.to_string(), step.as_str().to_owned()));
        }
        Err(e) => side.refusal = Some((e.code().to_string(), "-".into())),
    }
    side
}

struct Twin {
    files: ImportFiles<'static>,
    opened: OpenedFiles,
    import: Value,
    /// The opened body's faces: name, area and middle.
    faces: Vec<(String, f64, [f64; 3])>,
}

fn twin(base: &[Value]) -> Twin {
    let dec = &mut Decider::default();
    let source = evaluate(&recipe(base).unwrap(), dec).expect("the base part");
    let (bytes, moved) = loosened(&source);
    assert!(moved, "no corner to move");
    let bytes: &'static [u8] = bytes.leak();
    let sha256 = catallax_import::sha256_hex(bytes);
    let id = StepId::new("part").unwrap();
    let opened: OpenedStep =
        open_step(bytes, &sha256, &id, Default::default(), dec).expect("the twin opens");
    let (weight, names) = weigh_opened(&opened, 0, 1e-9, dec).expect("the twin weighs");
    let faces = names
        .iter()
        .zip(&weight.faces)
        .map(|(n, f)| (n.clone(), f.area.value, f.centroid.map(|c| c.value)))
        .collect();
    Twin {
        files: ImportFiles::from([(sha256.clone(), bytes)]),
        opened: OpenedFiles::from([(sha256.clone(), Arc::new(opened))]),
        import: json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": sha256},
            "pose": at(["0", "0", "0"])}),
        faces,
    }
}

/// A face of the base part by the case's name for it.
type Name<'a> = &'a dyn Fn(&str) -> Value;
type Ops = Box<dyn Fn(Name) -> Vec<Value> + Send + Sync>;

struct Case {
    name: String,
    base: Vec<Value>,
    /// The faces the steps may name, with their area and middle.
    faces: Vec<(&'static str, Face)>,
    ops: Ops,
}

impl Case {
    /// A case where a curvature round is made, so that work is compared too.
    fn curvature(&self) -> bool {
        self.name.ends_with("/S5")
            || self.name.ends_with("-curvature")
            || self.name.ends_with("-g2")
    }

    fn face(&self, key: &str) -> &Face {
        let found = self.faces.iter().find(|(k, _)| *k == key);
        &found.unwrap_or_else(|| panic!("no face {key}")).1
    }

    /// Both sides. Each case opens its own twin, so that no case sees what another one computed.
    fn run(&self) -> (Side, Side) {
        let made_name = |key: &str| {
            let face = self.face(key);
            json!({"step": face.step, "role": face.role})
        };
        let mut steps = self.base.clone();
        steps.extend((self.ops)(&made_name));
        let made = build(&steps, &ImportFiles::new(), &OpenedFiles::new());
        let twin = twin(&self.base);
        let twin_name = |key: &str| {
            let face = self.face(key);
            let found: Vec<_> = twin
                .faces
                .iter()
                .filter(|(_, area, middle)| {
                    (area - face.area).abs() < 1e-2 * face.area
                        && (0..3).all(|i| (middle[i] - face.middle[i]).abs() < 0.05)
                })
                .collect();
            assert_eq!(found.len(), 1, "{}: faces that match {key}", self.name);
            json!({"step": "part", "role": {"imported": {"key": found[0].0}}})
        };
        let mut steps = vec![twin.import.clone()];
        steps.extend((self.ops)(&twin_name));
        (made, build(&steps, &twin.files, &twin.opened))
    }
}

fn class(curvature: bool, made: &Side, twin: &Side) -> &'static str {
    let code = |side: &Side| side.refusal.as_ref().map(|r| r.0.clone());
    if code(made) != code(twin) {
        return "verdict";
    }
    if made.refusal.is_none() {
        match (&made.volume, &twin.volume) {
            (Ok(a), Ok(b)) if (a - b).abs() > 1e-6 => return "volume",
            (Ok(_), Ok(_)) => {}
            _ => return "not weighed",
        }
    }
    if curvature && made.work.max(twin.work) > 2 * made.work.min(twin.work) {
        return "work";
    }
    "same"
}

/// The parts P1 to P8, each with no step (S0) and with the steps S1 to S10 that mean something.
fn part_cases() -> Vec<Case> {
    let mut all = Vec::new();
    for (p, part) in parts().into_iter().enumerate() {
        for s in 0..=10 {
            // Which steps a part takes does not depend on the names of its faces.
            if steps_of(&part, s, &|_| Value::Null).is_none() {
                continue;
            }
            all.push(Case {
                name: format!("{}/S{s}", part.name),
                base: part.steps.clone(),
                faces: part.faces.clone(),
                ops: Box::new(move |name| steps_of(&parts()[p], s, name).unwrap()),
            });
        }
    }
    all
}

/// The faces of the block, which the harder cases name by their role.
fn block_faces() -> Vec<(&'static str, Face)> {
    [
        ("end", 1200.0, [20.0, 15.0, 15.0]),
        ("start", 1200.0, [20.0, 15.0, 0.0]),
        ("y_min", 600.0, [20.0, 0.0, 7.5]),
        ("y_max", 600.0, [20.0, 30.0, 7.5]),
        ("x_min", 450.0, [0.0, 15.0, 7.5]),
        ("x_max", 450.0, [40.0, 15.0, 7.5]),
    ]
    .into_iter()
    .map(|(key, area, middle)| (key, face("part", key, area, middle)))
    .collect()
}

fn case(name: &str, ops: impl Fn(Name) -> Vec<Value> + Send + Sync + 'static) -> Case {
    let parts = parts();
    Case {
        name: name.into(),
        base: parts[0].steps.clone(),
        faces: block_faces(),
        ops: Box::new(ops),
    }
}

/// The three edges at the corner (0, 0, 15): their two faces and the face at their far end.
const CORNER: [[&str; 3]; 3] = [
    ["end", "y_min", "x_max"],
    ["end", "x_min", "y_max"],
    ["x_min", "y_min", "start"],
];

fn corner_edges(n: Name) -> Vec<Value> {
    CORNER.iter().map(|e| between(n(e[0]), n(e[1]))).collect()
}

fn fillet(id: &str, body: &str, radius: &str, edges: Value) -> Value {
    json!({"id": id, "op": "fillet", "body": body, "radius": radius, "edges": edges})
}

fn changing(n: Name, e: [&str; 3], far: &str, near: &str) -> Value {
    json!({"edge": between(n(e[0]), n(e[1])),
        "from": {"faces": [n(e[0]), n(e[1]), n(e[2])]},
        "radius": {"kind": "linear", "start": far, "end": near}})
}

fn hole(extra: Value, direction: [&'static str; 3]) -> Vec<Value> {
    let mut op = json!({"id": "op1", "op": "hole", "target": "part", "diameter": "4",
        "depth": {"blind": "8"}, "tip": "flat",
        "at": [{"id": "h", "point": ["12", "10", "15"], "direction": direction}]});
    for (k, v) in extra.as_object().unwrap() {
        op[k] = v.clone();
    }
    vec![op]
}

fn round_all() -> Value {
    fillet("op1", "part", "2", json!("all"))
}

fn shell(id: &str, body: &str, open: Vec<Value>) -> Value {
    let open: Vec<_> = open.into_iter().map(|f| json!({"face": f})).collect();
    json!({"id": id, "op": "shell", "body": body, "thickness": "1", "open": open})
}

fn offset(id: &str, body: &str, distance: &str) -> Value {
    json!({"id": id, "op": "offset", "body": body, "distance": distance})
}

fn draft(id: &str, body: &str, face: Value) -> Value {
    json!({"id": id, "op": "draft", "body": body, "faces": [{"face": face}],
        "pull": ["0", "0", "1"], "angle": "5",
        "neutral": {"point": ["0", "0", "0"], "normal": ["0", "0", "1"]}})
}

/// The harder cases H1 to H11, on the block and on the L.
fn hard_cases() -> Vec<Case> {
    let mut all = Vec::new();
    // "from" is the x_min end.
    for (name, at0, at40) in [("H1-r2to0", "2", "0"), ("H1-r0to2", "0", "2")] {
        all.push(case(name, move |n| {
            vec![json!({"id": "op1", "op": "fillet_variable", "body": "part",
                "edges": [changing(n, ["end", "y_min", "x_min"], at0, at40)]})]
        }));
    }
    all.push(case("H2-three-changing", |n| {
        let edges: Vec<_> = CORNER.iter().map(|&e| changing(n, e, "1", "2")).collect();
        vec![json!({"id": "op1", "op": "fillet_variable", "body": "part", "edges": edges})]
    }));
    all.push(case("H3-r2", |n| {
        vec![fillet("op1", "part", "2", json!(corner_edges(n)))]
    }));
    all.push(case("H3-r2-curvature", |n| {
        let mut op = fillet("op1", "part", "2", json!(corner_edges(n)));
        op["corner"] = json!("curvature");
        vec![op]
    }));
    all.push(case("H3-r2-g2", |n| {
        vec![
            json!({"id": "op1", "op": "fillet_g2", "body": "part", "radius": "2",
            "edges": corner_edges(n)}),
        ]
    }));
    // a is the edge along x, b along y, c the upright one.
    let orders = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ];
    for (set, radii) in [("H4", ["1", "2", "3"]), ("H4x", ["3", "2", "1"])] {
        for order in orders {
            let letters: String = order.iter().map(|&i| ['a', 'b', 'c'][i]).collect();
            all.push(case(&format!("{set}-order-{letters}"), move |n| {
                let edges = corner_edges(n);
                let mut body = "part";
                let mut steps = Vec::new();
                for (k, id) in ["op1", "op2", "op3"].into_iter().enumerate() {
                    steps.push(fillet(id, body, radii[k], json!([edges[order[k]]])));
                    body = id;
                }
                steps
            }));
        }
    }
    all.push(case("H5-chain", |n| {
        let upright: Vec<_> = [
            ["x_min", "y_min"],
            ["y_min", "x_max"],
            ["x_max", "y_max"],
            ["y_max", "x_min"],
        ]
        .iter()
        .map(|e| between(n(e[0]), n(e[1])))
        .collect();
        let mut rim: Vec<_> = ["y_min", "x_max", "y_max", "x_min"]
            .iter()
            .map(|side| between(n("end"), n(side)))
            .collect();
        rim.push(between(n("end"), json!({"step": "op1"})));
        vec![
            fillet("op1", "part", "5", json!(upright)),
            fillet("op2", "op1", "1", json!(rim)),
        ]
    }));
    all.push(case("H6-imprint-round", |n| {
        vec![
            json!({"id": "line", "op": "path", "start": ["10", "0", "15"],
                "segments": [{"kind": "line", "id": "across", "to": ["10", "30", "15"]}]}),
            json!({"id": "op1", "op": "imprint", "target": "part", "path": "line"}),
            fillet("op2", "op1", "2", json!([between(n("end"), n("y_min"))])),
        ]
    }));
    all.push(case("H7-two-distances", |n| {
        vec![
            json!({"id": "op1", "op": "chamfer", "body": "part", "distance": "1",
            "other_distance": "2", "edges": [between(n("end"), n("y_min"))]}),
        ]
    }));
    all.push(case("H7-three-at-corner", |n| {
        vec![
            json!({"id": "op1", "op": "chamfer", "body": "part", "distance": "1",
            "edges": corner_edges(n)}),
        ]
    }));
    // The L is the base of P3, and no step on it names a face.
    let mut l = case("H7-L-all", |_| {
        vec![
            json!({"id": "op1", "op": "chamfer", "body": "part", "distance": "0.5",
            "edges": "all"}),
        ]
    });
    l.base = parts()[2].steps.clone();
    all.push(l);
    let down = ["0", "0", "-1"];
    all.push(case("H8-blind-flat", move |_| hole(json!({}), down)));
    all.push(case("H8-blind-point", move |_| {
        hole(json!({"tip": {"cone": "118"}}), down)
    }));
    all.push(case("H8-counterbore", move |_| {
        hole(
            json!({"head": {"counterbore": {"diameter": "7", "depth": "2"}}}),
            down,
        )
    }));
    all.push(case("H8-countersink", move |_| {
        hole(
            json!({"head": {"countersink": {"diameter": "7", "angle": "90"}}}),
            down,
        )
    }));
    // tan 20 degrees.
    all.push(case("H8-slant20", |_| {
        hole(json!({}), ["0.36397023", "0", "-1"])
    }));
    all.push(case("H9-draft-then-round", |n| {
        vec![
            draft("op1", "part", n("y_min")),
            fillet("op2", "op1", "2", json!([between(n("end"), n("y_min"))])),
        ]
    }));
    all.push(case("H9-round-then-draft", |n| {
        vec![
            fillet("op1", "part", "2", json!([between(n("end"), n("y_min"))])),
            draft("op2", "op1", n("y_min")),
        ]
    }));
    all.push(case("H10-round-all", |_| vec![round_all()]));
    all.push(case("H10-round-shell-top", |n| {
        vec![round_all(), shell("op2", "op1", vec![n("end")])]
    }));
    all.push(case("H10-round-shell-two", |n| {
        vec![round_all(), shell("op2", "op1", vec![n("end"), n("x_max")])]
    }));
    all.push(case("H10-shell-two", |n| {
        vec![shell("op1", "part", vec![n("end"), n("x_max")])]
    }));
    all.push(case("H10-grow", |_| vec![offset("op1", "part", "0.5")]));
    all.push(case("H10-shrink", |_| vec![offset("op1", "part", "-0.5")]));
    all.push(case("H10-round-grow", |_| {
        vec![round_all(), offset("op2", "op1", "0.5")]
    }));
    all.push(case("H10-round-shrink", |_| {
        vec![round_all(), offset("op2", "op1", "-0.5")]
    }));
    all.push(case("H11-touch-side", |_| {
        vec![
            cylinder("t1", ["20", "3", "-2"], "3", "20"),
            boolean("op1", "subtract", "part", "t1"),
        ]
    }));
    all.push(case("H11-two-touching", |_| {
        vec![
            cylinder("t1", ["15", "15", "-2"], "5", "20"),
            boolean("op1", "subtract", "part", "t1"),
            cylinder("t2", ["25", "15", "-2"], "5", "20"),
            boolean("op2", "subtract", "op1", "t2"),
        ]
    }));
    all.push(case("H11-unite-touching", |_| {
        vec![
            cylinder("t1", ["20", "5", "15"], "5", "10"),
            boolean("op1", "union", "part", "t1"),
        ]
    }));
    all
}

#[test]
fn a_made_part_and_its_twin_agree() {
    let mut cases = part_cases();
    cases.extend(hard_cases());
    let next = AtomicUsize::new(0);
    let results: Vec<Mutex<Option<(Side, Side)>>> =
        cases.iter().map(|_| Mutex::new(None)).collect();
    let workers = std::thread::available_parallelism().map_or(1, |n| n.get().min(16));
    std::thread::scope(|scope| {
        for _ in 0..workers {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    let Some(case) = cases.get(i) else { break };
                    // A new thread for each case: work must not depend on the cases before it.
                    let ran = std::thread::scope(|one| {
                        std::thread::Builder::new()
                            .stack_size(32 << 20)
                            .spawn_scoped(one, || case.run())
                            .unwrap()
                            .join()
                    });
                    // A panic is printed by its thread and leaves this case without a result.
                    *results[i].lock().unwrap() = ran.ok();
                }
            });
        }
    });

    let known: BTreeMap<&str, &str> = KNOWN.iter().map(|k| (k.0, k.1)).collect();
    assert_eq!(known.len(), KNOWN.len(), "a case is in KNOWN twice");
    let mut new = Vec::new();
    let mut stale: Vec<String> = known
        .keys()
        .filter(|name| !cases.iter().any(|c| c.name == **name))
        .map(|name| format!("{name}: no such case"))
        .collect();
    println!("| case | made | twin | work made | work twin | class |");
    for (case, result) in cases.iter().zip(results) {
        let found = match result.into_inner().unwrap() {
            Some((made, twin)) => {
                let found = class(case.curvature(), &made, &twin);
                println!(
                    "| {} | {} | {} | {} | {} | {found} |",
                    case.name,
                    made.show(),
                    twin.show(),
                    made.work,
                    twin.work
                );
                found
            }
            None => {
                println!("| {} | panic |", case.name);
                "panic"
            }
        };
        match known.get(case.name.as_str()) {
            Some(class) if *class != found => {
                stale.push(format!("{}: KNOWN says {class}, now {found}", case.name));
            }
            None if found != "same" => new.push(format!("{}: {found}", case.name)),
            _ => {}
        }
    }
    assert!(
        new.is_empty() && stale.is_empty(),
        "made and twin differ outside KNOWN: {new:#?}\nKNOWN no longer holds: {stale:#?}"
    );
}
