//! Features on an imported part that is not exact.
//!
//! The two blocks are 20 x 16 x 6 mm with a 6 mm bore, and one corner stands
//! 0.003 mm off its faces. The first opens with a numerical body. The second
//! has its upper rim in two arcs, which leaves it with none. The volumes are
//! OpenCASCADE's for the same operations (`docs/evidence/tolerant-parts.md`).
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, TolerantEvaluation,
    evaluate_incremental_outcome, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;

const NUMERICAL: &[u8] = include_bytes!("fixtures/bored-block.step");
const SAMPLED: &[u8] = include_bytes!("fixtures/bored-block-split-rim.step");
/// OpenCASCADE's volume of either block.
const BLOCK: f64 = 1750.5235967061512;

struct Part {
    bytes: &'static [u8],
    sha256: String,
    opened: Arc<OpenedStep>,
}

fn part(bytes: &'static [u8]) -> Part {
    let sha256 = catallax_import::sha256_hex(bytes);
    let opened = open_step(
        bytes,
        &sha256,
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    Part {
        bytes,
        sha256,
        opened: Arc::new(opened),
    }
}

impl Part {
    fn recipe(&self, steps: &[Value]) -> Recipe {
        let mut all = vec![json!({
            "id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": self.sha256},
            "pose": pose([0, 0, 0]),
        })];
        all.extend(steps.iter().cloned());
        let result = all.last().unwrap()["id"].clone();
        Recipe::parse(
            &json!({
                "format": catallax_recipe::FORMAT, "name": "part",
                "steps": all, "result": result,
            })
            .to_string(),
        )
        .unwrap()
    }

    fn build(&self, steps: &[Value]) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
        let recipe = self.recipe(steps);
        let files = ImportFiles::from([(self.sha256.clone(), self.bytes)]);
        let opened = OpenedFiles::from([(self.sha256.clone(), Arc::clone(&self.opened))]);
        with_operation_budget(20_000_000, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
        })
    }

    fn tolerant(&self, name: &str, steps: &[Value]) -> Arc<TolerantEvaluation> {
        let (built, work) = self.build(steps);
        // A rebuild reads what was opened: no step comes near the cost of
        // opening and admitting the file again.
        assert!(work.used < 2_000_000, "{name}: {work:?}");
        match built {
            Ok(EvaluationOutcome::Tolerant(result)) => result,
            other => panic!("{name}: {other:?}"),
        }
    }
}

fn pose(at: [i32; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at.map(|x| x.to_string())})
}

fn block(id: &str, at: [i32; 3], size: [i32; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size.map(|x| x.to_string()), "pose": pose(at)})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// An edge between two of the part's own faces.
fn edge(faces: [&str; 2]) -> Value {
    json!([{"between": faces.map(|key| json!({"step": "part", "role": {"imported": {"key": key}}}))}])
}

/// The name of the part's plane face that a point is on.
fn face_at(part: &Part, normal: [f64; 3], p: [f64; 3]) -> String {
    let source = part.opened.source().bodies()[0]
        .materialize(&mut Decider::default())
        .unwrap()
        .into_owned();
    source
        .shells()
        .iter()
        .flat_map(|shell| &shell.faces)
        .find(|face| match &face.surface {
            catallax_import::Surface::Plane(plane) => {
                let f = |v: &[Rational; 3]| v.each_ref().map(Rational::to_f64_nearest);
                let (o, n) = (f(&plane.origin), f(&plane.axis));
                let along: f64 = (0..3).map(|i| n[i] * normal[i]).sum();
                let off: f64 = (0..3).map(|i| (p[i] - o[i]) * n[i]).sum();
                along.abs() > 0.999 && off.abs() < 0.01
            }
            _ => false,
        })
        .unwrap()
        .name
        .clone()
}

/// The volume inside the display mesh, which is close on these parts.
fn volume(result: &TolerantEvaluation) -> f64 {
    let opened = result.opened();
    let options = catallax_mesh::preview::PreviewOptions {
        chord_tolerance: Rational::parse("0.001").unwrap(),
        ..Default::default()
    };
    (0..opened.bodies().len())
        .map(|i| {
            let Some(BodyView::Tolerant { import, body }) = opened.body(i) else {
                panic!("a result is always a tolerant body");
            };
            let mesh = catallax_mesh::preview::preview_tolerant_body(
                import,
                body,
                &options,
                &mut Decider::default(),
            )
            .unwrap();
            assert_eq!(mesh.faces.len(), import.bodies()[body].counts().faces);
            mesh.triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
                    (a[0] * (b[1] * c[2] - b[2] * c[1])
                        + a[1] * (b[2] * c[0] - b[0] * c[2])
                        + a[2] * (b[0] * c[1] - b[1] * c[0]))
                        / 6.0
                })
                .sum::<f64>()
        })
        .sum()
}

#[test]
fn a_part_with_a_loose_corner_takes_every_feature() {
    for (which, bytes) in [("numerical", NUMERICAL), ("sampled", SAMPLED)] {
        let part = part(bytes);
        assert!(match part.opened.body(0) {
            Some(BodyView::Numerical(_)) => which == "numerical",
            Some(BodyView::Tolerant { .. }) => which == "sampled",
            _ => false,
        });
        let top = face_at(&part, [0.0, 0.0, 1.0], [5.0, 5.0, 6.0]);
        let front = face_at(&part, [0.0, 1.0, 0.0], [0.0, -8.0, 3.0]);
        let cut = [
            block("tool", [5, -9, 3], [3, 4, 4]),
            boolean("cut", "subtract", "part", "tool"),
        ];
        let boss = [
            block("tool", [5, 3, 6], [3, 3, 4]),
            boolean("boss", "union", "part", "tool"),
        ];
        let fillet = [json!({"id": "round", "op": "fillet", "body": "part", "radius": "1",
            "edges": edge([&top, &front])})];
        let chamfer = [json!({"id": "bevel", "op": "chamfer", "body": "part", "distance": "1",
            "edges": edge([&top, &front])})];
        let mirror = [json!({"id": "pair", "op": "mirror", "body": "part", "keep_original": true,
            "plane": {"point": ["15", "0", "0"], "normal": ["1", "0", "0"]}})];
        let pattern = [json!({"id": "row", "op": "pattern", "body": "part",
            "layout": {"linear": {"vector": ["1000", "0", "0"], "count": 2}}})];
        // What each operation takes off or adds, from its own size. The loose
        // corner is at the other end of the long edges.
        let quarter = 1.0 - std::f64::consts::FRAC_PI_4;
        for (name, steps, expected, lumps) in [
            ("cut", &cut[..], BLOCK - 27.0, 1),
            ("boss", &boss[..], BLOCK + 36.0, 1),
            ("fillet", &fillet[..], BLOCK - 20.0 * quarter, 1),
            ("chamfer", &chamfer[..], BLOCK - 10.0, 1),
            ("mirror", &mirror[..], 2.0 * BLOCK, 2),
            ("pattern", &pattern[..], 2.0 * BLOCK, 2),
        ] {
            let result = part.tolerant(&format!("{which} {name}"), steps);
            let tolerance = result.tolerance_mm().to_f64_nearest();
            assert!((0.0029..0.01).contains(&tolerance), "{which} {name}: {tolerance}");
            assert_eq!(result.opened().bodies().len(), lumps, "{which} {name}");
            let ratio = volume(&result) / expected;
            assert!((ratio - 1.0).abs() < 3e-4, "{which} {name}: {ratio}");
            // Every face keeps a name, and the file reads back the same.
            let bytes = result.step_bytes().unwrap();
            let again = open_step(
                bytes,
                &catallax_import::sha256_hex(bytes),
                &StepId::new("again").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap();
            assert_eq!(again.bodies().len(), lumps);
            let faces = |opened: &OpenedStep| -> Vec<String> {
                opened
                    .tolerant_admission()
                    .unwrap()
                    .bodies()
                    .iter()
                    .flat_map(|body| body.definition().shells())
                    .flat_map(|shell| &shell.faces)
                    .map(|face| face.name.clone())
                    .collect()
            };
            let names = faces(result.opened());
            assert_eq!(names.len(), result.face_origins().len());
            assert!(result.face_origins().values().all(|o| !o.is_empty()));
            if again.tolerant_admission().is_some() {
                assert_eq!(names, faces(&again));
            }
        }
    }
}

/// Features follow each other, and later ones find earlier faces by name.
#[test]
fn features_go_on_from_each_other() {
    let part = part(SAMPLED);
    let top = face_at(&part, [0.0, 0.0, 1.0], [5.0, 5.0, 6.0]);
    let result = part.tolerant(
        "chain",
        &[
            block("post", [5, 3, 6], [3, 3, 4]),
            boolean("boss", "union", "part", "post"),
            json!({"id": "round", "op": "fillet", "body": "boss", "radius": "0.5", "edges": [{
                "between": [
                    {"step": "part", "role": {"imported": {"key": top}}},
                    {"step": "post", "role": {"side": {"segment": "front"}}},
                ],
            }]}),
            json!({"id": "drilled", "op": "hole", "target": "round", "diameter": "2",
                "depth": {"blind": "2"}, "tip": {"cone": "118"},
                "at": [{"id": "h", "point": ["-6", "5", "6"], "direction": ["0", "0", "-1"]}]}),
            json!({"id": "row", "op": "pattern", "body": "drilled",
                "layout": {"linear": {"vector": ["0", "30", "0"], "count": 3}}}),
        ],
    );
    assert_eq!(result.opened().bodies().len(), 3);
    let named = |role: &str| {
        result
            .face_origins()
            .values()
            .flatten()
            .filter(|origin| {
                let copied = serde_json::to_value(origin).unwrap();
                copied.to_string().contains(role)
            })
            .count()
    };
    assert_eq!((named("\"blend\""), named("\"wall\""), named("\"tip\"")), (3, 3, 3));
}

/// An exact part opened by the caller is built as it always was.
#[test]
fn an_exact_part_stays_exact() {
    let recipe = Recipe::parse(
        &json!({
            "format": catallax_recipe::FORMAT, "name": "part",
            "steps": [block("a", [0, 0, 0], [2, 3, 4])], "result": "a",
        })
        .to_string(),
    )
    .unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let mut bytes = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let bytes: &'static [u8] = Box::leak(bytes.into_boxed_slice());
    let part = part(bytes);
    let steps = [
        block("tool", [1, 1, 1], [5, 5, 5]),
        boolean("cut", "subtract", "part", "tool"),
    ];
    let files = ImportFiles::from([(part.sha256.clone(), part.bytes)]);
    let (with, work) = part.build(&steps);
    let (without, plain) = with_operation_budget(20_000_000, || {
        evaluate_incremental_outcome(
            &part.recipe(&steps),
            None,
            &files,
            &mut Decider::default(),
        )
    });
    let (Ok(EvaluationOutcome::Exact(with)), Ok(EvaluationOutcome::Exact(without))) =
        (with, without)
    else {
        panic!("an exact part gives an exact result");
    };
    assert_eq!(work.used, plain.used);
    assert_eq!(
        with.built().model.counts(with.built().result),
        without.built().model.counts(without.built().result)
    );
}

/// What cannot be built says why in terms of the shape.
#[test]
fn a_round_too_large_for_its_faces_refuses() {
    let part = part(SAMPLED);
    let top = face_at(&part, [0.0, 0.0, 1.0], [5.0, 5.0, 6.0]);
    let front = face_at(&part, [0.0, 1.0, 0.0], [0.0, -8.0, 3.0]);
    let (built, _) = part.build(&[json!({"id": "round", "op": "fillet", "body": "part",
        "radius": "5.5", "edges": edge([&top, &front])})]);
    let Err(BuildError::Geometry { step, refusal }) = built else {
        panic!("a 5.5 mm round reaches the bore");
    };
    assert_eq!(step.as_str(), "round");
    assert_eq!(refusal.code, "fillet.radius-too-large");
}
