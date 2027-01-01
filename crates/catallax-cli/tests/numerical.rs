//! Numerical wire records cannot promote sampled distances or authorize export.

use catallax_cli::{numerical_build_summary, numerical_summary};
use catallax_numbers::Refusal;
use serde_json::json;

#[test]
fn a_failed_check_never_serializes_partial_geometry_or_step_authority() {
    let result = Err(Refusal::new(
        "numerical.invalid-trim",
        "crossing parameter loop",
    ));
    let record = numerical_build_summary("roof", &result);
    assert_eq!(record["format"], "catallax-numerical-result/1");
    assert_eq!(record["status"], "refused");
    assert_eq!(record["exact"], false);
    assert!(record["result"].is_null());
    assert!(record["numerical"].is_null());
    assert!(record["step"].is_null());
}

#[path = "../../catallax-app/tests/numerical_cases/mod.rs"]
mod numerical_cases;

#[test]
fn numerical_producers_keep_exact_and_gapped_bodies_numerical() {
    use catallax_app::NumericalOptions;
    use catallax_numbers::Decider;
    use numerical_cases::fixture;

    for residual in ["0", "0.001"] {
        let result = fixture(residual).solid(NumericalOptions::default(), &mut Decider::default());
        let record = numerical_build_summary("roof", &result);
        let body = result.unwrap();
        assert_eq!(record["status"], "numerical");
        assert_eq!(record["proof"], "numerical");
        assert_eq!(record["exact"], false);
        assert_eq!(record["definition"], "roof");
        assert_eq!(record["result"]["faces"], 6);
        assert_eq!(
            record["numerical"],
            numerical_summary("1/100", &body.largest_mm(), &[])
        );
        assert!(record["step"].is_null());
        for object in [&record, &record["numerical"]] {
            for key in ["bounded", "measured_bound", "whole_body_bound"] {
                assert!(object.get(key).is_none());
            }
        }
    }
}

#[test]
fn moved_vertices_and_refusals_are_reported_but_never_a_step_result() {
    use catallax_app::NumericalOptions;
    use catallax_numbers::{Decider, NumericalRepair};
    use numerical_cases::{fixture, q, roof};
    let moved = NumericalRepair::VertexMoved {
        vertex: "v0".into(),
        before: ["0", "0", "0"].map(q),
        after: ["0.001", "0", "0"].map(q),
        distance_upper_mm: q("0.001"),
    };
    let record = numerical_summary("1/100", &q("0.002"), &[moved]);
    assert_eq!(record["tolerance_mm"], "1/100");
    assert_eq!(record["checks"][0]["largest_mm"], "1/500");
    assert_eq!(record["repairs"][0]["kind"], "vertex-moved");
    assert_eq!(record["repairs"][0]["vertex"], "v0");
    assert_eq!(record["repairs"][0]["after_mm"][0], "1/1000");
    let mut parts = fixture("0.001");
    let face = parts.faces.iter().position(|f| f.key == "roof").unwrap();
    parts.faces[face].surface = roof("0.1");
    let refused = parts.solid(NumericalOptions::default(), &mut Decider::default());
    let record = numerical_build_summary("roof", &refused);
    assert_eq!(record["status"], "refused");
    assert_eq!(
        record["refusal"]["code"],
        "numbers.numerical-tolerance-exceeded"
    );
    assert!(record["result"].is_null());
    assert!(record["numerical"].is_null());
    assert!(record["step"].is_null());
}

#[test]
fn numerical_refusals_keep_distinct_undecided_residual_bounds() {
    use catallax_numbers::NotExact;
    use numerical_cases::q;
    let record = |bound| {
        numerical_build_summary(
            "roof",
            &Err(
                Refusal::new("test.support-undecided", "support decision stopped").keeping(
                    NotExact {
                        code: "numbers.budget-exhausted",
                        detail: "direction sign unresolved".into(),
                        bound: q(bound),
                    },
                ),
            ),
        )
    };
    let narrow = record("1/3");
    let wide = record("2/3");
    assert_ne!(
        narrow, wide,
        "distinct retained bounds must remain distinguishable"
    );
    for (record, bound) in [(narrow, "1/3"), (wide, "2/3")] {
        assert_eq!(record["refusal"]["code"], "test.support-undecided");
        assert_eq!(record["refusal"]["detail"], "support decision stopped");
        assert_eq!(
            record["refusal"]["undecided"],
            json!({
                "code":"numbers.budget-exhausted", "detail":"direction sign unresolved", "bound":bound
            })
        );
        assert_eq!(record["status"], "refused");
        assert_eq!(record["exact"], false);
        assert!(record["result"].is_null());
        assert!(record["numerical"].is_null());
        assert!(record["step"].is_null());
    }
    let plain = numerical_build_summary(
        "roof",
        &Err(Refusal::new("test.unsupported", "no decision")),
    );
    assert!(plain["refusal"].get("undecided").is_none());
}
