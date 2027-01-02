//! Curves in a face's parameters that end at one corner are written with one
//! end point.
use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::write_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::json;

const WORK: u64 = 100_000_000;

/// The file of a cylinder of radius 10 with a rod of radius 5 cut out of it
/// beside its foot. Both bodies come from posed files with few digits, so the
/// cut is made within a tolerance, and the rod's wall passes the cylinder's
/// rim 5e-8 mm from it: the hole's boundary and the rim touch at one corner.
fn saved() -> String {
    let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/rod_beside_rim");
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
    let body = made.opened().expect("a body within a tolerance");
    assert_eq!(body.bodies().len(), 1);
    let (file, _) = with_operation_budget(WORK, || write_opened(body, 0, &mut Decider::default()));
    String::from_utf8(file.unwrap().bytes).unwrap()
}

/// The entities of a file by their number: the name and what stands in its
/// brackets.
fn entities(file: &str) -> BTreeMap<&str, (&str, &str)> {
    let mut all = BTreeMap::new();
    for record in file.split(";\n") {
        let Some((id, rest)) = record.trim().split_once('=') else {
            continue;
        };
        if let (true, Some((name, fields))) = (id.starts_with('#'), rest.split_once('(')) {
            all.insert(id, (name, fields.strip_suffix(')').unwrap_or(fields)));
        }
    }
    all
}

/// Where a hole's boundary touches a rim, the two end at one corner of the
/// wall, each traced to it its own way. Their ends in the wall's parameters
/// differed in the sixteenth digit, the hole's curve ended a hair across the
/// rim's, and OpenCASCADE cut an edge of 5e-8 mm off each. No two ends of
/// curves on one surface may differ by less than a reader can tell and yet
/// differ.
#[test]
fn curves_that_end_at_one_corner_of_a_face_end_at_one_written_point() {
    let file = saved();
    let all = entities(&file);
    // The first and the last point of every curve in a surface's parameters.
    let mut ends: BTreeMap<&str, Vec<(&str, [f64; 2])>> = BTreeMap::new();
    for (name, fields) in all.values() {
        if *name != "PCURVE" {
            continue;
        }
        let parts: Vec<&str> = fields.split(',').collect();
        let (surface, shape) = (parts[1], parts[2]);
        let curve = all[shape].1.split(['(', ')']).nth(1).unwrap();
        let (kind, spline) = all[curve];
        assert_eq!(kind, "B_SPLINE_CURVE_WITH_KNOTS", "{curve}");
        let points: Vec<&str> = spline
            .split(['(', ')'])
            .nth(1)
            .unwrap()
            .split(',')
            .collect();
        for point in [points[0], points[points.len() - 1]] {
            let place = all[point].1.split(['(', ')']).nth(1).unwrap();
            let place: Vec<f64> = place.split(',').map(|x| x.parse().unwrap()).collect();
            ends.entry(surface)
                .or_default()
                .push((point, [place[0], place[1]]));
        }
    }
    assert!(ends.len() >= 2, "{}", ends.len());
    let near = |a: f64, b: f64| (a - b).abs() <= 1e-9 * (1.0 + a.abs());
    let mut off = Vec::new();
    for (surface, ends) in &ends {
        for (i, (a, p)) in ends.iter().enumerate() {
            for (b, q) in &ends[i + 1..] {
                if a != b && near(p[0], q[0]) && near(p[1], q[1]) {
                    off.push(format!("on {surface}: {a} {p:?} and {b} {q:?}"));
                }
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
