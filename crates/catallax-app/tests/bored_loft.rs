//! A smooth loft with a bore along it: its walls stay whole, but it is no longer the loft
//! as it was built, whose weight and file come from the charts kept with it.

use catallax_import::{sha256_hex, tolerant::opened::open_step};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

const RADIUS: f64 = 1.5;
const HEIGHT: f64 = 12.0;

/// Squares of these half widths, 6 mm apart, with a smooth skin over them.
fn recipe(bored: bool) -> Recipe {
    let pose = |at: [&str; 3]| json!({"rotation": ["1", "0", "0", "0"], "translation": at});
    let mut steps: Vec<Value> = Vec::new();
    for (index, (half, z)) in [("3", "0"), ("7/2", "6"), ("6", "12")]
        .into_iter()
        .enumerate()
    {
        let less = format!("-{half}");
        let corners = [[&less, half], [&less, &less], [half, &less], [half, half]];
        let lines = corners
            .iter()
            .enumerate()
            .map(|(k, to)| json!({"kind": "line", "id": format!("e{index}{k}"), "to": to}));
        steps.push(json!({"id": format!("s{index}"), "op": "sketch",
            "plane": pose(["0", "0", z]), "loops": [lines.collect::<Vec<_>>()]}));
    }
    let sections = (0..3).map(|k| json!({"profile": format!("s{k}"), "start": [format!("e{k}0")]}));
    steps.push(json!({"id": "loft", "op": "loft", "shape": "smooth",
        "sections": sections.collect::<Vec<_>>()}));
    // Beside the middle and through both ends.
    steps.push(
        json!({"id": "rod", "op": "cylinder", "radius": "3/2", "height": "40",
        "pose": pose(["1/4", "-1/2", "-10"])}),
    );
    steps.push(json!({"id": "bored", "op": "boolean", "kind": "subtract",
        "target": "loft", "tool": "rod"}));
    let result = if bored { "bored" } else { "loft" };
    let document = json!({"format": "catallax-recipe/6", "name": "part", "steps": steps,
        "result": result});
    Recipe::parse(&document.to_string()).unwrap()
}

#[test]
fn a_smooth_loft_with_a_bore_along_it_has_a_weight_and_a_file() {
    let ((), work) = with_operation_budget(40_000_000, || {
        let dec = &mut Decider::default();
        let accuracy = Accuracy {
            relative: Rational::parse("1/1000000000000").unwrap(),
            absolute: Rational::zero(),
        };
        let middle = |model, body, width: f64, dec: &mut Decider| {
            let found = volume(model, body, &accuracy, dec).unwrap().value;
            let [low, high] = [found.lo, found.hi].map(|end| end.to_f64_nearest());
            assert!(high - low < width, "{low} to {high}");
            (low + high) / 2.0
        };
        let plain = catallax_features::evaluate(&recipe(false), dec).unwrap();
        let bored = catallax_features::evaluate(&recipe(true), dec).unwrap();
        let expected = middle(&plain.model, plain.result, 1e-6, dec)
            - std::f64::consts::PI * RADIUS * RADIUS * HEIGHT;
        let weight = middle(&bored.model, bored.result, 1e-6, dec);
        assert!((weight - expected).abs() < 1e-6, "{weight} for {expected}");

        let mut file = Vec::new();
        catallax_step::write_step(
            &bored.model,
            &[bored.result],
            &Default::default(),
            dec,
            &mut file,
        )
        .unwrap();
        let step = StepId::new("part").unwrap();
        let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec).unwrap();
        assert_eq!(opened.bodies().len(), 1);
        let solid = opened.solid(0, dec).unwrap();
        assert_eq!(solid.model.counts(solid.body).faces, 7);
        // The file states a tolerance, and the weight says what that leaves open.
        let read = middle(&solid.model, solid.body, 1e-3, dec);
        assert!((read - expected).abs() < 1e-6, "{read} for {expected}");
    });
    assert!(!work.exhausted, "{} work units", work.used);
}
