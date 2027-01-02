//! An edge that a file stores a little off the curve in which its two faces
//! meet. A step that makes that curve again has to take it for the file's edge.
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::json;
use std::sync::Arc;

/// The fixtures are a plate with a D-shaped post and a wall beside it
/// (made by `fixtures/loose-edge-post/generate.py`). The post's slanted top meets its
/// round face along an ellipse, at 45 to 70 degrees, in two edges that a slot
/// parts. The file stores the longer edge 4.5e-5 mm to the side of the true
/// curve in its middle. A draft of 3 degrees leans the wall into the post. The
/// round face is then cut anew and the top is not, so their curve is made again
/// beside the file's edge. It has to be one edge: the draft builds one solid,
/// filed and turned.
#[test]
fn a_draft_takes_the_curve_of_two_faces_for_their_loose_edge() {
    // The volume of the plate, the post and the drafted wall added together,
    // by OpenCASCADE 8 on exact faces.
    let expected = 12991.931163681;
    let filed: &[u8] = include_bytes!("fixtures/loose-edge-post/filed.step");
    let turned: &[u8] = include_bytes!("fixtures/loose-edge-post/turned.step");
    // The pose, the file, a point on the wall's face, a point of the neutral
    // plane and the pull, which is that plane's normal.
    let poses = [
        (
            "filed",
            filed,
            ["11", "0", "15"],
            ["11", "0", "0"],
            ["0", "0", "1"],
        ),
        (
            "turned",
            turned,
            ["10.519351932", "-2.900541622", "15.064198789"],
            ["10.519351932", "2.960425305", "1.256625987"],
            ["0", "-0.390731128489", "0.920504853452"],
        ),
    ];
    let mut failed = Vec::new();
    for (pose, bytes, face, point, pull) in poses {
        let sha = catallax_import::sha256_hex(bytes);
        let id = StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        let part = Arc::new(open_step(bytes, &sha, &id, Default::default(), dec).unwrap());
        let steps = json!([
            {"id": "part", "op": "import_step",
             "file": {"name": "part.step", "sha256": sha},
             "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
            {"id": "draft", "op": "draft", "body": "part",
             "faces": [{"face": {"step": "part"}, "near": face}],
             "pull": pull, "neutral": {"point": point, "normal": pull}, "angle": "-3"},
        ]);
        let recipe = json!({"format": "catallax-recipe/6", "name": "part",
            "steps": steps, "result": "draft"});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let files = ImportFiles::from([(sha.clone(), bytes)]);
        let opened = OpenedFiles::from([(sha.clone(), part)]);
        let dec = &mut Decider::default();
        match evaluate_outcome_with_opened(&recipe, None, &files, &opened, dec) {
            Ok(EvaluationOutcome::Model(done)) => {
                let result = done.opened().expect("a body from a file stays one");
                let solids = result.bodies().len();
                let volume = weigh_opened(result, 0, 1e-9, dec).unwrap().0.volume.value;
                if solids != 1 || (volume - expected).abs() > 1e-6 * expected {
                    failed.push(format!("{pose}: {solids} solids, volume {volume:.9}"));
                }
            }
            Err(BuildError::Geometry { refusal, .. }) => {
                failed.push(format!("{pose}: {} {}", refusal.code, refusal.detail));
            }
            Err(other) => failed.push(format!("{pose}: {other:?}")),
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}
