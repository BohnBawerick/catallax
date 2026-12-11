//! Round turns and circular spans reach the ordinary display/property/STEP entry.

use std::collections::BTreeMap;

use catallax_mesh::MeshOptions;
use catallax_numbers::{Ball, Decider, Rational};
use catallax_recipe::Recipe;
use serde_json::json;

#[test]
fn line_arc_and_stationary_turn_consumers_are_closed_and_bounded() {
    let base: serde_json::Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/round-turn-sweep.json"
    ))
    .unwrap();
    for circular in [false, true] {
        let mut source = base.clone();
        if circular {
            source["steps"][1]["segments"] = json!([
                {"kind":"line","id":"rise","to":["0","0","4"]},
                {"kind":"arc","id":"bend","centre":["0","5","4"],"to":["0","5","9"],"axis":["-1","0","0"]},
                {"kind":"line","id":"run","to":["0","9","9"]}
            ]);
        }
        let source = Recipe::parse(&source.to_string()).unwrap();
        for options in [
            MeshOptions::default(),
            MeshOptions {
                chord_tolerance: Rational::from_ratio(1, 50).unwrap(),
                angular_deviation: Some(Rational::from_ratio(1, 2).unwrap()),
                ..Default::default()
            },
        ] {
            let app = catallax_app::build(&source, &options, &mut Decider::default()).unwrap();
            assert!(app.display.marks.is_empty());
            let mesh = &app.display.value;
            assert!(mesh.unavailable_controls.is_empty());
            let mut uses = BTreeMap::<_, (usize, i32)>::new();
            for triangle in &mesh.triangles {
                for i in 0..3 {
                    let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
                    let entry = uses.entry((a.min(b), a.max(b))).or_default();
                    entry.0 += 1;
                    entry.1 += if a < b { 1 } else { -1 };
                }
            }
            assert!(uses.values().all(|&entry| entry == (2, 0)));
            for face in &mesh.faces {
                assert!(face.max_chord_error <= options.chord_tolerance);
                assert_eq!(face.max_angular_deviation, options.angular_deviation);
            }
            let mass = app
                .mass_properties(&Default::default(), &mut Decider::default())
                .unwrap();
            let b = |n| Ball::from_rational(&Rational::from_i64(n), 192);
            let sector = Rational::from_ratio(if circular { 13 } else { 3 }, 2).unwrap();
            let expected = b(16) + Ball::from_rational(&sector, 192) * Ball::pi(192);
            assert!(mass.value.volume.lo <= expected.lo() && mass.value.volume.hi >= expected.hi());
            assert!(mass.value.volume.width() <= Rational::parse("1e-9").unwrap());
            let mut bytes = Vec::new();
            let options = catallax_step::StepOptions::default();
            let report = catallax_step::write_step(
                &app.built.model,
                &[app.built.result],
                &options,
                &mut Decider::default(),
                &mut bytes,
            )
            .unwrap();
            assert!(report.marks.is_empty());
            assert!(report.value.max_deviation <= options.curve_tolerance);
            let text = std::str::from_utf8(&bytes).unwrap();
            assert!(text.starts_with("ISO-10303-21;"));
            assert!(text.contains("MANIFOLD_SOLID_BREP"));
            assert!(text.ends_with("END-ISO-10303-21;\n"));
        }
    }
}

#[test]
fn circle_profile_bend_reaches_display_properties_and_step() {
    let mut source: serde_json::Value = serde_json::from_str(include_str!(
        "../../catallax-features/tests/fixtures/round-turn-sweep.json"
    ))
    .unwrap();
    source["steps"][0]["loops"] =
        json!([[{"kind":"circle","id":"rim","centre":["0","0"],"radius":"1"}]]);
    source["steps"][1]["segments"] = json!([
        {"kind":"line","id":"rise","to":["0","0","4"]},
        {"kind":"arc","id":"bend","centre":["0","5","4"],"to":["0","5","9"],"axis":["-1","0","0"]},
        {"kind":"line","id":"run","to":["0","9","9"]}
    ]);
    let source = Recipe::parse(&source.to_string()).unwrap();
    let app =
        catallax_app::build(&source, &MeshOptions::default(), &mut Decider::default()).unwrap();
    assert!(app.display.marks.is_empty());
    let mesh = &app.display.value;
    let mut uses = BTreeMap::<_, (usize, i32)>::new();
    for triangle in &mesh.triangles {
        for i in 0..3 {
            let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
            let entry = uses.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    assert!(uses.values().all(|&entry| entry == (2, 0)));
    let mass = app
        .mass_properties(&Default::default(), &mut Decider::default())
        .unwrap();
    // Two unit cylinders of length 4 and a quarter torus of major radius 5.
    let pi = Ball::pi(192);
    let b = |n, d| Ball::from_rational(&Rational::from_ratio(n, d).unwrap(), 192);
    let expected = b(8, 1) * pi.clone() + b(5, 2) * pi.clone() * pi;
    assert!(mass.value.volume.lo <= expected.lo() && mass.value.volume.hi >= expected.hi());
    let mut bytes = Vec::new();
    let options = catallax_step::StepOptions::default();
    let report = catallax_step::write_step(
        &app.built.model,
        &[app.built.result],
        &options,
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    assert!(report.marks.is_empty());
    let text = std::str::from_utf8(&bytes).unwrap();
    assert!(text.contains("TOROIDAL_SURFACE"));
    assert!(text.contains("CYLINDRICAL_SURFACE"));
}
