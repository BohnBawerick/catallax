//! Numerical continuation of the actual ruled-loft crossing and its physical hole.

use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_topology::numerical::{FittedBody, NumericalOptions};
use catallax_topology::{BodyKind, Sense, UseCopy};
use serde_json::{Value, json};

#[test]
fn the_loft_crossing_keeps_its_curved_edges_and_two_loop_face_numerically() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut input: Value =
            serde_json::from_str(include_str!("fixtures/loft-spline-prism.json")).unwrap();
        let steps = input["steps"].as_array_mut().unwrap();
        steps.push(json!({"id":"box","op":"block","size":["10","10","1"],
            "pose":{"rotation":["1","0","0","0"],"translation":["-3","1999999/1000000","1"]}}));
        steps.push(
            json!({"id":"cut","op":"boolean","kind":"subtract","target":"loft","tool":"box"}),
        );
        input["result"] = json!("cut");
        let recipe = Recipe::parse(&input.to_string()).unwrap();
        let mut dec = Decider::default();
        let built = catallax_features::evaluate(&recipe, &mut dec).unwrap();
        let tolerance = Rational::parse("1/10000000").unwrap();
        let (edit, shells) = catallax_features::numerical_embedding::embedded(
            &built.model,
            built.result,
            &tolerance,
            &mut dec,
        )
        .unwrap();
        let holed = (0..edit.faces().len())
            .find(|face| edit.uses(*face).unwrap().len() == 2)
            .expect("a face with a hole");
        assert!(
            (0..edit.edges().len())
                .any(|edge| matches!(edit.curve(edge), catallax_shapes::Curve::BSpline(_)))
        );
        let count = built.model.counts(built.result);
        let options = NumericalOptions {
            tolerance_mm: tolerance,
            vertex_tolerance_mm: None,
        };
        let mut measured =
            |edit| FittedBody::measured(edit, BodyKind::Solid, &shells, options.clone(), &mut dec);
        let result = measured(edit.clone()).unwrap();
        assert_eq!(result.model.counts(result.body), count);

        // The same face with its hole walked the wrong way, and without its hole.
        let mut reversed = edit.uses(holed).unwrap();
        reversed[1].reverse();
        for own in &mut reversed[1] {
            if let UseCopy::Straight(ends) = &mut own.copy {
                ends.reverse();
            }
            own.sense = match own.sense {
                Sense::Same => Sense::Reversed,
                Sense::Reversed => Sense::Same,
            };
        }
        let mut missing = edit.uses(holed).unwrap();
        missing.pop();
        for loops in [reversed, missing] {
            let mut broken = edit.clone();
            broken.set_uses(holed, &loops).unwrap();
            assert!(measured(broken).is_err());
        }
    });
    assert!(!work.exhausted, "{} work units", work.used);
    eprintln!(
        "loft crossing and numerical admission: {} work units",
        work.used
    );
}
