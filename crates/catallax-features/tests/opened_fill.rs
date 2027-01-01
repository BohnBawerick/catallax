//! A face of a part opened within a tolerance is left out and filled again from its edges.
//! A flat face bounded by four lines or arcs comes back as it was, so the volume stays.

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_measure::weigh::WITHIN;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::json;
use std::sync::Arc;

#[test]
fn a_flat_face_of_an_opened_part_is_filled_again() {
    for bytes in [
        &include_bytes!("fixtures/bored-block.step")[..],
        &include_bytes!("fixtures/bored-block-split-rim.step")[..],
    ] {
        let sha = catallax_import::sha256_hex(bytes);
        let dec = &mut Decider::default();
        let step = StepId::new("part").unwrap();
        let opened = open_step(bytes, &sha, &step, Default::default(), dec).unwrap();
        assert!(opened.exact(0).is_none(), "the part is within a tolerance");
        let before = weigh_opened(&opened, 0, WITHIN, dec)
            .unwrap()
            .0
            .volume
            .value;
        let names: Vec<String> = opened
            .solid(0, dec)
            .unwrap()
            .faces
            .iter()
            .map(|(name, _)| name.clone())
            .collect();
        let opened = OpenedFiles::from([(sha.clone(), Arc::new(opened))]);
        let files = ImportFiles::from([(sha.clone(), bytes)]);
        let mut filled = 0;
        for name in &names {
            let steps = json!([
                {"id": "part", "op": "import_step", "file": {"name": "part.step", "sha256": sha},
                    "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
                {"id": "x", "op": "fill", "body": "part",
                    "face": {"step": "part", "role": {"imported": {"key": name}}}}]);
            let recipe =
                json!({"format": "catallax-recipe/6", "name": "p", "steps": steps, "result": "x"});
            let recipe = Recipe::parse(&recipe.to_string()).unwrap();
            let (built, _) = with_operation_budget(20_000_000, || {
                evaluate_outcome_with_opened(
                    &recipe,
                    None,
                    &files,
                    &opened,
                    &mut Decider::default(),
                )
            });
            let made = match built {
                Ok(EvaluationOutcome::Model(made)) if made.opened().is_some() => made,
                Ok(other) => panic!("{name}: {other:?}"),
                // A face with a hole or with other than four edges is not filled.
                Err(why) => {
                    assert!(
                        format!("{why:?}").contains("fill.unsupported-boundary"),
                        "{name}: {why:?}"
                    );
                    continue;
                }
            };
            let dec = &mut Decider::default();
            let after = weigh_opened(made.opened().unwrap(), 0, WITHIN, dec)
                .unwrap()
                .0
                .volume
                .value;
            assert!(
                (after - before).abs() < 1e-6 * before,
                "{name}: {after} {before}"
            );
            filled += 1;
        }
        assert_eq!(filled, 4);
    }
}
