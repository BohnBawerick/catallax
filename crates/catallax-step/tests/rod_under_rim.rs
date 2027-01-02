//! A hole that ends a hair under a rim. The wall's seam is laid away from the
//! place, so that no reader has to lay one through it.
mod common;
use std::sync::Arc;

use catallax_features::model_body::ModelBody;
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::with_operation_budget;
use catallax_recipe::{Recipe, StepId};
use catallax_step::Seams;
use common::*;
use serde_json::json;

const WORK: u64 = 100_000_000;

/// A cylinder of radius 10 with a rod of radius 2 cut through it under its
/// top. Both files are posed, so that no number in them is round, and the
/// rod's wall passes the cylinder's rim a fraction of a nanometre under it, at
/// the two places where the rod leaves the cylinder. Those two places lie
/// where the wall's surface begins and half a turn on, which is where a seam
/// is laid first.
fn drilled() -> Arc<ModelBody> {
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/rod_under_rim");
    let read = |name: &str| std::fs::read(format!("{folder}/{name}.step")).unwrap();
    let bytes = ["wall", "rod"].map(|name| (name, read(name)));
    let mut files = ImportFiles::new();
    let mut opened = OpenedFiles::new();
    let mut steps = Vec::new();
    for (name, file) in &bytes {
        let sha = sha256_hex(file);
        let id = StepId::new(*name).unwrap();
        let (part, _) = with_operation_budget(WORK, || {
            open_step(file, &sha, &id, Default::default(), &mut Decider::default())
        });
        files.insert(sha.clone(), &file[..]);
        opened.insert(sha.clone(), Arc::new(part.unwrap()));
        steps.push(json!({"id": name, "op": "import_step",
            "file": {"name": format!("{name}.step"), "sha256": sha},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}));
    }
    steps.push(json!({"id": "cut", "op": "boolean", "kind": "subtract",
        "target": "wall", "tool": "rod"}));
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "drilled",
        "steps": steps, "result": "cut"});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let (made, _) = with_operation_budget(WORK, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    });
    let EvaluationOutcome::Model(made) = made.unwrap();
    made
}

/// The body as a file under the seam contract.
fn written(made: &ModelBody) -> Vec<u8> {
    let (model, body) = (made.model().unwrap(), made.body().unwrap());
    let options = StepOptions {
        seams: Seams::Required,
        ..StepOptions::default()
    };
    let mut bytes = Vec::new();
    let (answer, _) = with_operation_budget(WORK, || {
        write_step(
            model,
            &[body],
            &options,
            &mut Decider::default(),
            &mut bytes,
        )
    });
    assert!(answer.unwrap().value.regularizations.is_empty());
    bytes
}

/// The file is written with its seams, which the seam contract asks for, and
/// no two of its vertices lie closer than a reader resolves. Laid where the
/// surface begins, the seam had a piece of 3e-10 mm between the hole and the
/// rim, the writer fell back to a wall with no seam, and OpenCASCADE, laying
/// its own seam in that same place, read two shells with a negative volume.
#[test]
fn the_seam_of_a_wall_keeps_clear_of_a_hole_that_ends_a_hair_under_its_rim() {
    let made = drilled();
    let exact = made.model().unwrap().counts(made.body().unwrap());
    assert_eq!((exact.faces, exact.ring_edges), (4, 4));
    let file = Step::parse(&written(&made), "catallax");
    // Both cylinders carry a seam, and every vertex is clear of every other.
    assert!(
        file.count("SEAM_CURVE") >= 2,
        "{}",
        file.count("SEAM_CURVE")
    );
    let points: Vec<[Rational; 3]> = (file.ids("VERTEX_POINT").into_iter())
        .map(|vertex| file.xyz(file.vertex(vertex)))
        .collect();
    let clear = r("2e-7");
    for (i, a) in points.iter().enumerate() {
        for b in &points[i + 1..] {
            let d = sub(a, b);
            assert!(dot(&d, &d) > &clear * &clear, "{a:?} {b:?}");
        }
    }
}

/// The file holds the body the model holds, and the plain options write the
/// same bytes as the seam contract.
#[test]
fn the_file_of_a_wall_with_a_hole_under_its_rim_reads_back_as_the_body() {
    let made = drilled();
    let (model, body) = (made.model().unwrap(), made.body().unwrap());
    let bytes = written(&made);
    let dec = &mut Decider::default();
    let weighed = catallax_measure::weigh::weigh_body(model, body, 1e-9, dec).unwrap();
    let sha = sha256_hex(&bytes);
    let id = StepId::new("back").unwrap();
    let (back, _) = with_operation_budget(WORK, || {
        open_step(
            &bytes,
            &sha,
            &id,
            Default::default(),
            &mut Decider::default(),
        )
    });
    let back = back.unwrap();
    assert_eq!(back.bodies().len(), 1);
    let read = weigh_opened(&back, 0, 1e-9, dec).unwrap().0.volume.value;
    let volume = weighed.volume.value;
    assert!(
        (read - volume).abs() < 1e-6 * volume,
        "{read} read, {volume} made"
    );
    let mut plain = Vec::new();
    let (answer, _) = with_operation_budget(WORK, || {
        let options = StepOptions::default();
        write_step(
            model,
            &[body],
            &options,
            &mut Decider::default(),
            &mut plain,
        )
    });
    answer.unwrap();
    assert!(plain == bytes);
}
