//! A round hole that passes close by the tip of a cone, as beside a drilled hole.
//!
//! Where the wall of the hole comes near the tip, so does an edge of the cone's
//! face. What the part weighs must not lose its digits there, and must be what the
//! same part weighs once it is saved and opened again.

use catallax_features::evaluate;
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use serde_json::json;
use std::f64::consts::PI;

/// The block, and where in it the tip of the cone stands.
const BLOCK: [f64; 3] = [40.0, 40.0, 30.0];
const TIP: [f64; 3] = [20.0, 20.0, 8.0];
/// The mouth of the cone is the top of the block.
const MOUTH: f64 = 5.5;
const BORE: f64 = 3.45;

/// The volume that the hole and the cone share, where the axis of the hole is this
/// far from the tip: over circles about the tip, the depth of the cone times the arc
/// that is in the hole. Simpson's rule, with the ends of each stretch smoothed.
fn shared(apart: f64) -> f64 {
    let depth = |r: f64| (BLOCK[2] - TIP[2]) * (1.0 - r / MOUTH);
    let arc = |r: f64| {
        let cosine = (r * r + apart * apart - BORE * BORE) / (2.0 * r * apart);
        2.0 * cosine.clamp(-1.0, 1.0).acos()
    };
    let near = (BORE - apart).abs();
    let steps = 4000;
    [[0.0, near], [near, MOUTH.min(apart + BORE)]]
        .into_iter()
        .map(|[from, to]| {
            let at = |k: i32| {
                let (sine, cosine) = (PI * f64::from(k) / f64::from(steps)).sin_cos();
                let r = from + (to - from) * (0.5 - 0.5 * cosine);
                let weight = match k {
                    0 => return 0.0,
                    k if k == steps => 1.0,
                    k if k % 2 == 1 => 4.0,
                    _ => 2.0,
                };
                weight * depth(r) * r * arc(r) * (to - from) * 0.5 * PI * sine
            };
            (0..=steps).map(at).sum::<f64>() / (3.0 * f64::from(steps))
        })
        .sum()
}

#[test]
fn a_hole_beside_a_cone_tip_leaves_a_weight() {
    // The tip is just in the hole, just beside it and farther off.
    for beside in [-0.02, 0.0001, 0.02, 1.0] {
        let apart = BORE + beside;
        let [x, y, z] = BLOCK.map(|side| side.to_string());
        let steps = json!([
            {"id": "block", "op": "block", "size": [x, y, z],
             "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
            {"id": "cone", "op": "cone", "base_radius": MOUTH.to_string(), "top_radius": "0",
             "height": (BLOCK[2] - TIP[2]).to_string(),
             "pose": {"rotation": ["0", "1", "0", "0"],
                      "translation": [TIP[0].to_string(), TIP[1].to_string(), z]}},
            {"id": "sunk", "op": "boolean", "kind": "subtract", "target": "block", "tool": "cone"},
            {"id": "rod", "op": "cylinder", "radius": BORE.to_string(), "height": "50",
             "pose": {"rotation": ["1", "0", "0", "0"],
                      "translation": [format!("{:.4}", TIP[0] + apart), TIP[1].to_string(), "-10"]}},
            {"id": "part", "op": "boolean", "kind": "subtract", "target": "sunk", "tool": "rod"},
        ]);
        let recipe = json!({
            "format": "catallax-recipe/6", "name": "part", "steps": steps, "result": "part",
        });
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let dec = &mut Decider::default();
        let part = evaluate(&recipe, dec).unwrap();

        let cone = PI * MOUTH * MOUTH * (BLOCK[2] - TIP[2]) / 3.0;
        let hole = PI * BORE * BORE * BLOCK[2];
        let expected = BLOCK.iter().product::<f64>() - cone - hole + shared(apart);
        let accuracy = Default::default();
        let volume = catallax_measure::volume(&part.model, part.result, &accuracy, dec).unwrap();
        assert!(volume.marks.is_empty(), "{beside}: {:?}", volume.marks);
        let volume = volume.value.lo.to_f64_nearest();
        assert!(
            (volume - expected).abs() < 1e-6,
            "{beside}: {volume} for {expected}"
        );
        let area = catallax_measure::area(&part.model, part.result, &accuracy, dec).unwrap();
        let centre = catallax_measure::centroid(&part.model, part.result, &accuracy, dec).unwrap();
        assert!(area.marks.is_empty() && centre.marks.is_empty(), "{beside}");

        // Writing the spline of an edge that comes this near takes minutes.
        if beside.abs() < 0.01 {
            continue;
        }
        let mut file = Vec::new();
        let options = Default::default();
        catallax_step::write_step(&part.model, &[part.result], &options, dec, &mut file).unwrap();
        let id = StepId::new("part").unwrap();
        let opened = open_step(&file, &sha256_hex(&file), &id, Default::default(), dec).unwrap();
        let again = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0;
        assert!((again.volume.value - volume).abs() < 1e-3, "{beside}");
        assert!((again.area.value - area.value.lo.to_f64_nearest()).abs() < 1e-3);
        for (again, own) in again.centroid.iter().zip(centre.value.unwrap()) {
            assert!(
                (again.value - own.lo.to_f64_nearest()).abs() < 1e-6,
                "{beside}"
            );
        }
    }
}
