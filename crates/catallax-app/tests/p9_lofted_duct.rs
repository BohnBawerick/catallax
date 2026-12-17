//! P9: a rounded-rectangle inlet lofted to a round outlet, then an inset
//! loft subtracted. The correspondence splits each outlet circle at 45
//! degrees to meet the inlet's eight segments, so the side carriers have
//! coefficients in sqrt(2).

use catallax_measure::{Accuracy, Enclosure};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::Value;

const P9: &str = include_str!("../../../tools/checkpoint/phase2/P9-lofted-duct.json");

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

/// The checkpoint recipe's steps from `first` to `result`.
fn steps(first: &str, result: &str) -> Recipe {
    let mut input: Value = serde_json::from_str(P9).unwrap();
    let steps = input["steps"].as_array().unwrap().clone();
    let start = steps.iter().position(|step| step["id"] == first).unwrap();
    let end = steps.iter().position(|step| step["id"] == result).unwrap();
    input["steps"] = steps[start..=end].to_vec().into();
    input["result"] = result.into();
    Recipe::parse(&input.to_string()).unwrap()
}

/// `actual` meets its accuracy and lies within `tolerance` of `expected`.
fn near(actual: &Enclosure, expected: &str, tolerance: &str) {
    assert!(actual.width() <= q("1e-6"), "unmet width: {actual:?}");
    let (expected, tolerance) = (q(expected), q(tolerance));
    assert!(
        actual.lo <= &expected + &tolerance && actual.hi >= &expected - &tolerance,
        "{actual:?} is not within {tolerance} of {expected}"
    );
}

#[test]
fn each_loft_builds_from_algebraic_charts() {
    // On main both refused with loft.admissibility-unproven. The volumes are
    // the definition integrated in floating point, without Catallax; see
    // docs/evidence/p9-algebraic-lofts.md.
    for (first, result, volume) in [
        ("outer_inlet", "outer", "24448.303020513"),
        ("inner_inlet", "inner", "18597.812119658"),
    ] {
        let (built, work) = with_operation_budget(60_000_000, || {
            catallax_features::evaluate(&steps(first, result), &mut Decider::default())
        });
        let built = built.unwrap_or_else(|error| panic!("{result}: {work:?}: {error}"));
        assert!(!work.exhausted, "{result}: {work:?}");
        // Two caps and four sides: the side is G1 where an arc meets a line
        // at the circle's quarter points and creased where the circle's
        // 45-degree points meet the other ends of the arcs.
        assert_eq!(built.model.faces_of_body(built.result).len(), 6, "{result}");
        let accuracy = Accuracy {
            relative: Rational::zero(),
            absolute: q("1e-6"),
        };
        let measured = catallax_measure::volume(
            &built.model,
            built.result,
            &accuracy,
            &mut Decider::default(),
        )
        .unwrap();
        near(&measured.value, volume, "1e-6");
    }
}
