//! Cuts of a body whose own edges are shorter than the distance at which two
//! corners are one.
#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_incremental_outcome,
    evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::OpenedStep;
use catallax_mesh::preview::PreviewOptions;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::TAU;
use std::sync::Arc;

fn recipe(steps: &[Value]) -> Recipe {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part",
        "steps": steps, "result": result});
    Recipe::parse(&recipe.to_string()).unwrap()
}

/// A ring of eight faces round and six across as a form, its cage a torus of
/// tube radius 10 whose middle circle has radius 8.333334. At 8.333333 and a
/// third the hole of such a form closes; this one's is 6e-7 mm in radius, with
/// eight edges of 4.7e-7 mm round it.
fn ring() -> Value {
    let (round, across) = (8usize, 6usize);
    let at = |i: usize, j: usize| {
        let (u, v) = (
            TAU * i as f64 / round as f64,
            TAU * j as f64 / across as f64,
        );
        let out = 8.333334 + 10.0 * v.cos();
        [out * u.cos(), out * u.sin(), 10.0 * v.sin()]
    };
    let spelled = |x: f64| {
        let text = format!("{x:.11}");
        let text = text.trim_end_matches('0').trim_end_matches('.');
        if text == "-0" {
            "0".to_string()
        } else {
            text.to_string()
        }
    };
    let index = |i: usize, j: usize| (i % round) * across + j % across;
    let mut points = Vec::new();
    let mut faces = Vec::new();
    for i in 0..round {
        for j in 0..across {
            points.push(at(i, j).map(spelled));
            faces.push([
                index(i, j),
                index(i + 1, j),
                index(i + 1, j + 1),
                index(i, j + 1),
            ]);
        }
    }
    let (p, f) = (points.len(), faces.len());
    json!({"id": "form", "op": "form", "cage": {"form": 1, "points": points,
        "point_ids": (1..=p).collect::<Vec<_>>(), "faces": faces,
        "face_ids": (p + 1..=p + f).collect::<Vec<_>>(), "next_id": p + f + 1}})
}

fn volume(opened: &OpenedStep) -> f64 {
    let [_] = opened.bodies() else {
        panic!("{} bodies", opened.bodies().len())
    };
    let dec = &mut Decider::default();
    weigh_opened(opened, 0, 1e-9, dec).unwrap().0.volume.value
}

/// The faces of a body that a drawing at two finenesses leaves out.
fn undrawn(opened: &OpenedStep) -> Vec<String> {
    let mut out = Vec::new();
    for chord in ["0.01", "0.001"] {
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..Default::default()
        };
        match drawing::of_opened(opened, 0, &options, &mut Decider::default()) {
            Ok(mesh) => out.extend(mesh.omitted.iter().map(|face| format!("{chord}: {face:?}"))),
            Err(refusal) => out.push(format!("{chord}: {refusal:?}")),
        }
    }
    out
}

/// The ring is saved, opened and cut by blocks. A cut far from the hole dropped
/// six of the hole's eight edges as slivers the cut had made, which left the
/// other two between corners they did not end at, and two or three faces of
/// the result could not be drawn. A cut through the middle was refused, all
/// eight edges being taken to lie in the cutting plane that they are nowhere
/// farther from than corners are joined at.
#[test]
fn a_ring_whose_hole_all_but_closes_is_cut_with_every_face_drawn() {
    let dec = &mut Decider::default();
    let form =
        match evaluate_incremental_outcome(&recipe(&[ring()]), None, &ImportFiles::new(), dec) {
            Ok(EvaluationOutcome::Model(form)) => form,
            other => panic!("{other:?}"),
        };
    let saved = form.publish(dec).unwrap();
    let sha256 = catallax_import::sha256_hex(&saved.bytes);
    let import = json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha256},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}});
    let whole = volume(&saved.opened);
    assert!(
        undrawn(&saved.opened).is_empty(),
        "{:?}",
        undrawn(&saved.opened)
    );
    let cut = |low: [&str; 3], size: [&str; 3]| {
        let tool = json!({"id": "tool", "op": "block", "size": size,
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": low}});
        let cut = json!({"id": "cut", "op": "boolean", "kind": "subtract",
            "target": "part", "tool": "tool"});
        let files = ImportFiles::from([(sha256.clone(), &saved.bytes[..])]);
        let opened = OpenedFiles::from([(sha256.clone(), Arc::clone(&saved.opened))]);
        let dec = &mut Decider::default();
        let steps = [import.clone(), tool, cut];
        match evaluate_outcome_with_opened(&recipe(&steps), None, &files, &opened, dec) {
            Ok(EvaluationOutcome::Model(done)) if done.opened().is_some() => {
                let opened = done.opened().unwrap();
                Ok((volume(opened), undrawn(opened)))
            }
            other => Err(format!("{other:?}")),
        }
    };
    let mut off = Vec::new();
    // Through the middle: half of the ring, which is the same on both sides.
    match cut(["0", "-20", "-20"], ["20", "40", "40"]) {
        Ok((half, undrawn)) => {
            if (half - 0.5 * whole).abs() > 1e-8 * whole || !undrawn.is_empty() {
                off.push(format!("half: {half} of {whole}, not drawn {undrawn:?}"));
            }
        }
        Err(refusal) => off.push(format!("half: {refusal}")),
    }
    // Far from the hole, each with the same cut on the other side of the ring.
    for (name, [here, there], size) in [
        (
            "side",
            [["10", "-20", "-20"], ["-20", "-20", "-20"]],
            ["10", "40", "40"],
        ),
        (
            "top",
            [["-20", "-20", "3"], ["-20", "-20", "-23"]],
            ["40", "40", "20"],
        ),
        (
            "corner",
            [["5", "5", "-20"], ["-20", "-20", "-20"]],
            ["15", "15", "40"],
        ),
    ] {
        match [cut(here, size), cut(there, size)] {
            [Ok((one, first)), Ok((other, second))] => {
                let less = one < whole && other < whole;
                if !less
                    || (one - other).abs() > 1e-8 * whole
                    || !first.is_empty()
                    || !second.is_empty()
                {
                    off.push(format!(
                        "{name}: {one} and {other} of {whole}, not drawn {first:?} {second:?}"
                    ));
                }
            }
            results => off.push(format!("{name}: {results:?}")),
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
