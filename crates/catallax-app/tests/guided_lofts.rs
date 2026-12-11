//! Lofts guided by rails (RECIPE.md section 4.12.1): certified station
//! refinement against each rail, admitted as numerical bodies.
//!
//! The cases follow solidcore's `tests/loft_rails.rs` (Apache-2.0), closed into
//! solid profiles; see docs/evidence/p16-guided-lofts.md.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::{Accuracy, Enclosure};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

const APP_WORK: u64 = 100_000_000;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn square(prefix: &str, half: &str) -> Value {
    let minus = format!("-{half}");
    json!([[
        {"kind": "line", "id": format!("{prefix}_0"), "to": [half, &minus]},
        {"kind": "line", "id": format!("{prefix}_1"), "to": [half, half]},
        {"kind": "line", "id": format!("{prefix}_2"), "to": [&minus, half]},
        {"kind": "line", "id": format!("{prefix}_3"), "to": [&minus, &minus]}
    ]])
}

fn sketch(id: &str, height: &str, loops: Value) -> Value {
    json!({"id": id, "op": "sketch",
        "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", height]},
        "loops": loops})
}

fn line_rail(id: &str, from: [&str; 3], to: [&str; 3]) -> Value {
    json!({"id": id, "op": "path", "start": from,
        "segments": [{"kind": "line", "id": format!("{id}_line"), "to": to}]})
}

/// A loft through two squares, the second twice the first and 10 higher.
fn frustum(rails: &[Value]) -> Recipe {
    let mut steps = vec![
        sketch("lower", "0", square("a", "1")),
        sketch("upper", "10", square("b", "2")),
    ];
    steps.extend(rails.iter().cloned());
    let mut loft = json!({"id": "loft", "op": "loft", "shape": "ruled", "sections": [
        {"profile": "lower", "start": ["a_0"]},
        {"profile": "upper", "start": ["b_0"]}
    ]});
    if !rails.is_empty() {
        loft["rails"] = json!(rails.iter().map(|r| r["id"].clone()).collect::<Vec<_>>());
    }
    steps.push(loft);
    Recipe::parse(
        &json!({"format": "catallax-recipe/6", "name": "guided frustum",
            "steps": steps, "result": "loft"})
        .to_string(),
    )
    .unwrap()
}

fn near(enclosure: &Enclosure, expected: f64, difference: f64) {
    assert!(
        enclosure.lo.to_f64_nearest() >= expected - difference
            && enclosure.hi.to_f64_nearest() <= expected + difference,
        "{enclosure:?} should lie within {difference} of {expected}"
    );
}

/// solidcore's first rail case, `a_straight_rail_tapering_similar_sections_gives_the_frustum`:
/// a straight rail through corresponding corners of similar sections. Every
/// station's map is the identity, so the guided loft is the plain loft, and
/// its volume is the frustum's, 10/3 (4 + 16 + 8) = 280/3.
#[test]
fn a_straight_rail_tapering_similar_sections_gives_the_frustum() {
    let plain = catallax_app::build(
        &frustum(&[]),
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let mass = plain
        .mass_properties(
            &Accuracy {
                relative: Rational::zero(),
                absolute: q("1e-6"),
            },
            &mut Decider::default(),
        )
        .unwrap();
    assert!(mass.value.volume.contains(&q("280/3")));

    let recipe = frustum(&[line_rail("rail", ["1", "-1", "0"], ["2", "-2", "10"])]);
    let options = NumericalOptions::default();
    let (body, work) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(&recipe, options.clone(), &mut Decider::default())
    });
    let body = body.unwrap();
    assert!(!work.exhausted, "{work:?}");
    let checks = &body.checks()[&StepId::new("loft").unwrap()];
    assert_eq!(checks.rail_bounds_mm.len(), 1);
    assert!(
        checks.rail_bounds_mm[0] <= options.tolerance_mm.to_f64_nearest(),
        "{checks:?}"
    );
    let properties = body
        .properties(&Accuracy::default(), &mut Decider::default())
        .unwrap();
    near(&properties.fitted.volume, 280.0 / 3.0, 0.05);
    assert!(
        body.face_origins()
            .values()
            .flatten()
            .all(|origin| origin.step.as_str() == "loft")
    );
}
