//! Cuts through a prism whose side is one face on a closed profile.
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};
use std::sync::Arc;

/// The volume of what the steps make of the fixture, or why they refuse.
fn made(bytes: &'static [u8], steps: &[Value]) -> Result<f64, String> {
    let sha = catallax_import::sha256_hex(bytes);
    let id = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let part = Arc::new(open_step(bytes, &sha, &id, Default::default(), dec).unwrap());
    let mut all = vec![json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha},
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})];
    all.extend(steps.iter().cloned());
    let result = all.last().unwrap()["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": all,
        "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let files = ImportFiles::from([(sha.clone(), bytes)]);
    let opened = OpenedFiles::from([(sha.clone(), part)]);
    match evaluate_outcome_with_opened(&recipe, None, &files, &opened, dec) {
        Ok(EvaluationOutcome::Model(done)) => {
            let body = done.opened().expect("a body from a file stays one");
            assert_eq!(body.bodies().len(), 1);
            Ok(weigh_opened(body, 0, 1e-9, dec).unwrap().0.volume.value)
        }
        Err(BuildError::Geometry { refusal, .. }) => {
            Err(format!("{} {}", refusal.code, refusal.detail))
        }
        Err(other) => Err(format!("{other:?}")),
    }
}

/// The fixture is a prism 8 high on one closed spline through five points
/// (made by `fixtures/loose-spline-prism/generate.py`), with one corner of
/// its file moved by 0.005 mm. Its side is one face whose profile starts and
/// ends in one place, so that way of the face has no length from end to end.
/// The search for where a plane cuts it took that for no length at all, never
/// halved the profile, and gave up after 400,000 parts. Every plane through
/// the middle parts the prism in two that make up the whole, and a pocket
/// takes what its formula says.
#[test]
fn a_prism_on_a_closed_profile_is_cut_by_planes_and_pocketed() {
    let prism: &[u8] = include_bytes!("fixtures/loose-spline-prism/prism.step");
    let whole = made(prism, &[]).unwrap();
    // The quaternion that turns z onto a direction.
    let turned = |n: [f64; 3]| {
        let long = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        let n = n.map(|x| x / long);
        let w = ((1.0 + n[2]) / 2.0).sqrt();
        [w, -n[1] / (2.0 * w), n[0] / (2.0 * w), 0.0].map(|x| format!("{x:.15}"))
    };
    let split = |n: [f64; 3]| {
        json!({"id": "cut", "op": "split", "target": "part", "keep": "above",
            "plane": {"rotation": turned(n), "translation": ["4.978208", "3.720355", "4"]}})
    };
    let mut off = Vec::new();
    for n in [[1.0, 0.0, 0.0], [1.0, 1.0, 1.0]] {
        let sides = [n, n.map(|x| -x)].map(|n| made(prism, &[split(n)]));
        match &sides {
            [Ok(one), Ok(other)] if (one + other - whole).abs() < 1e-9 * whole => {}
            _ => off.push(format!("across {n:?}: {sides:?} of {whole}")),
        }
    }
    // A pocket 2 by 2 from the flat face `#120`, which is the prism's foot:
    // 0.5 deep, then 3 deep.
    let line = |id: &str, x: &str, y: &str| json!({"kind": "line", "id": id, "to": [x, y]});
    let profile = json!({"id": "profile", "op": "sketch",
        "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
        "loops": [[line("a", "5.180788", "1.790644"), line("b", "5.180788", "3.790644"),
            line("c", "3.180788", "3.790644"), line("d", "3.180788", "1.790644")]]});
    for (offset, distance, taken) in [("0.5", "-3.5", 2.0), ("-0.5", "3.5", 12.0)] {
        let tool = json!({"id": "tool", "op": "extrude_on_face", "profile": "profile",
            "body": "part", "face": {"step": "part", "role": {"imported": {"key": "#120"}}},
            "normal_direction": ["0", "0", "1"], "x_direction": ["1", "0", "0"],
            "offset": offset, "distance": distance});
        let pocket = json!({"id": "pocket", "op": "boolean", "kind": "subtract",
            "target": "part", "tool": "tool"});
        match made(prism, &[profile.clone(), tool, pocket]) {
            Ok(left) if (whole - left - taken).abs() < 1e-9 * whole => {}
            other => off.push(format!("pocket {offset}: {other:?} of {whole}")),
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}
