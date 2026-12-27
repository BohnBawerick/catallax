//! Everyday sheet metal and plastic part steps, as the app that uses this
//! engine asks for them. A step that stops building here stops building there.
//!
//! `fixtures/app-steps.json` holds one step of each kind the app's own tests
//! take, one to a line, with the solids and the volume that batch 51 of this
//! engine gave. The one step it refused has the volume of batch 58. Faces are
//! not counted, because a step may come to need fewer.
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::Value;

/// What the app allows one step.
const STEP: u64 = 100_000_000;

/// Builds, checks and measures every `of`th step of one kind from `first` on.
fn steps_hold(sheet: bool, first: usize, of: usize) {
    let steps: Vec<Value> = serde_json::from_str(include_str!("fixtures/app-steps.json")).unwrap();
    let steps = steps.iter().filter(|step| step["sheet"] == sheet);
    let mut failed = Vec::new();
    for step in steps.skip(first).step_by(of) {
        let recipe = Recipe::parse(&step["recipe"].to_string()).unwrap();
        if let Err(why) = holds(&recipe, step) {
            failed.push(format!("{}: {why}", recipe.name));
        }
    }
    assert!(failed.is_empty(), "{failed:#?}");
}

fn holds(recipe: &Recipe, step: &Value) -> Result<(), String> {
    let dec = &mut Decider::default();
    let (built, _) = with_operation_budget(STEP, || catallax_features::evaluate(recipe, dec));
    let built = built.map_err(|error| error.to_string())?;
    let (model, body) = (&built.model, built.result);
    let (faults, _) =
        with_operation_budget(STEP, || catallax_boolean::check_body(model, body, dec));
    let faults = faults.map_err(|error| error.to_string())?;
    let solids = model.counts(body).lumps;
    if !faults.is_empty() || step["solids"] != solids {
        return Err(format!("{solids} solids, faults {faults:?}"));
    }
    let (volume, _) = with_operation_budget(STEP, || {
        catallax_measure::volume(model, body, &Default::default(), dec)
    });
    let volume = volume.map_err(|error| error.to_string())?.value;
    let stated = step["volume"].as_f64().unwrap();
    for bound in [volume.lo.to_f64_nearest(), volume.hi.to_f64_nearest()] {
        if (bound - stated).abs() > 1e-9 * stated {
            return Err(format!("volume {bound}, was {stated}"));
        }
    }
    Ok(())
}

#[test]
fn sheet_metal_steps() {
    steps_hold(true, 0, 1);
}

#[test]
fn plastic_steps_1() {
    steps_hold(false, 0, 4);
}

#[test]
fn plastic_steps_2() {
    steps_hold(false, 1, 4);
}

#[test]
fn plastic_steps_3() {
    steps_hold(false, 2, 4);
}

#[test]
fn plastic_steps_4() {
    steps_hold(false, 3, 4);
}
