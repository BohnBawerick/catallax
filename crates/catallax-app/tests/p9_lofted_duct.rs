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

/// `actual` is at most `width` wide and meets `expected` within the
/// witness's own rounding.
fn encloses(actual: &Enclosure, width: &Rational, expected: &str) {
    assert!(actual.width() <= *width, "unmet width: {actual:?}");
    let (expected, rounding) = (q(expected), q("1e-6"));
    assert!(
        actual.lo <= &expected + &rounding && actual.hi >= &expected - &rounding,
        "{actual:?} excludes {expected}"
    );
}

#[test]
fn each_loft_builds_from_algebraic_charts() {
    // On main the outer loft refuses with loft.admissibility-unproven. The volumes are
    // the definition integrated in floating point, without Catallax, to about
    // 1e-10. A unit-wide enclosure keeps this test to seconds; at 1e-6 the
    // outer loft's enclosure also holds its witness (see
    // docs/evidence/edit-chain-lofted-duct-lofts.md).
    for (first, result, volume) in [
        ("outer_inlet", "outer", "24448.303020513"),
        ("inner_inlet", "inner", "18597.812119658"),
    ] {
        let (built, work) = with_operation_budget(60_000_000, || {
            catallax_features::evaluate(&steps(first, result), &mut Decider::default())
        });
        let built = built.unwrap_or_else(|error| panic!("{result}: {work:?}: {error}"));
        assert!(!work.exhausted, "{result}: {work:?}");
        // Two caps and four sides. The side is G1 at the outlet circle's
        // quarter points, where each inlet arc ends, and creased at its
        // 45-degree points, where each inlet arc starts.
        assert_eq!(built.model.faces_of_body(built.result).len(), 6, "{result}");
        let accuracy = Accuracy {
            relative: Rational::zero(),
            absolute: Rational::one(),
        };
        let measured = catallax_measure::volume(
            &built.model,
            built.result,
            &accuracy,
            &mut Decider::default(),
        )
        .unwrap();
        encloses(&measured.value, &accuracy.absolute, volume);
    }
}

#[test]
fn the_duct_and_its_edit_build_and_export_inside_one_allowance() {
    // The original duct and the scoreboard's edit, whose inner outlet radius
    // is 10.5. Both lofts and the subtract share one 100M allowance, as one
    // scoreboard phase does. OCCT's volumes of these exports agree with
    // tools/checks/loft_volume.py to about 1e-11 relative; see
    // docs/evidence/edit-chain-lofted-duct-subtract.md.
    let original: Value = serde_json::from_str(P9).unwrap();
    let mut edited = original.clone();
    edited["steps"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .find(|step| step["id"] == "inner_outlet")
        .unwrap()["loops"][0][0]["radius"] = "10.5".into();
    for (label, input) in [("original", original), ("edited", edited)] {
        let recipe = Recipe::parse(&input.to_string()).unwrap();
        let (built, work) = with_operation_budget(100_000_000, || {
            catallax_features::evaluate(&recipe, &mut Decider::default())
        });
        let built = built.unwrap_or_else(|error| panic!("{label}: {work:?}: {error}"));
        assert!(!work.exhausted, "{label}: {work:?}");
        // Four outer side faces, the four inner side faces between the caps
        // and two annular caps.
        assert_eq!(built.model.faces_of_body(built.result).len(), 10, "{label}");
        assert!(built.model.check(built.result).is_empty(), "{label}");
        let mut step = Vec::new();
        let report = catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut Decider::default(),
            &mut step,
        )
        .unwrap_or_else(|error| panic!("{label}: {error}"));
        assert!(report.marks.is_empty(), "{label}");
        let text = String::from_utf8(step).unwrap();
        assert_eq!(text.matches("ADVANCED_FACE(").count(), 10, "{label}");
    }
}
