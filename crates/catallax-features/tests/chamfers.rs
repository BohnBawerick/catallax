//! Material, distance order and persistent names for exact bevels.

use catallax_features::{Built, evaluate};
use catallax_numbers::{BudgetPolicy, Decider, Outcome, Rational};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{Curve, Isometry, RPoint3, RVector3, Surface};
use serde_json::{Value, json};

fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 1_000_000,
        ..Default::default()
    })
}
fn build(recipe: &Recipe) -> Built {
    let built = evaluate(recipe, &mut decider()).unwrap();
    assert!(built.model.check(built.result).is_empty());
    built
}
fn point(p: [&str; 3]) -> RPoint3 {
    let [x, y, z] = p.map(|x| Rational::parse(x).unwrap());
    RPoint3::new(x, y, z)
}
fn side(s: &str) -> Value {
    json!({"step":"base", "role":{"side":{"segment":s}}})
}
fn block_recipe(edges: Value, distance: &str, other: Option<&str>) -> Recipe {
    let mut bevel =
        json!({"id":"bevel", "op":"chamfer", "body":"base", "edges":edges, "distance":distance});
    if let Some(other) = other {
        bevel["other_distance"] = json!(other);
    }
    Recipe::parse(&json!({"format":"catallax-recipe/3", "name":"plane bevel", "steps":[
        {"id":"base", "op":"block", "size":["10","12","8"], "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}, bevel
    ], "result":"bevel"}).to_string()).unwrap()
}

#[test]
fn unequal_setbacks_follow_reference_order_and_have_exact_volume() {
    for reverse in [false, true] {
        let mut between = vec![side("x_min"), side("y_min")];
        if reverse {
            between.reverse();
        }
        let recipe = block_recipe(json!([{"between":between}]), "2", Some("3"));
        let mut built = build(&recipe);
        let v = catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut decider(),
        )
        .unwrap()
        .value;
        assert_eq!(v.lo, Rational::from_i64(936));
        assert_eq!(v.hi, v.lo);
        let (outside, inside) = if reverse {
            (["3/2", "1/2", "4"], ["5/2", "1/2", "4"])
        } else {
            (["1/2", "1", "4"], ["1/2", "2", "4"])
        };
        for (p, expected) in [
            (outside, catallax_boolean::Containment::Outside),
            (inside, catallax_boolean::Containment::Inside),
        ] {
            assert!(
                matches!(catallax_boolean::classify_point(&mut built.model, built.result, &point(p), &mut decider()), Outcome::Proven(actual) if actual == expected)
            );
        }
        assert_eq!(built.chamfers.len(), 1);
        assert!(matches!(built.chamfers[0].surface, Surface::Plane(_)));
    }
}

#[test]
fn three_incident_bevels_sew_a_named_triangle_with_unequal_setback_controls() {
    let fixture: Value =
        serde_json::from_str(include_str!("fixtures/chamfer-three-edge.json")).unwrap();
    let mut previous = None;
    for (first, second, expected) in [
        ("1", "1", "2837/3"),
        ("1", "2", "932"),
        ("5/4", "3/4", "15145/16"),
    ] {
        let mut input = fixture.clone();
        input["steps"][1]["distance"] = json!(first);
        input["steps"][1]["other_distance"] = json!(second);
        let recipe = Recipe::parse(&input.to_string()).unwrap();
        let mut built = build(&recipe);
        assert_eq!(built.chamfers.len(), 3);
        let faces = built.model.faces_of_body(built.result);
        assert_eq!(faces.len(), 10);
        let corners: Vec<_> = faces
            .iter()
            .filter(|face| {
                built
                    .model
                    .face_origins(**face)
                    .iter()
                    .any(|origin| matches!(origin.role, Role::Corner { .. }))
            })
            .collect();
        assert_eq!(corners.len(), 1);
        assert!(matches!(
            built
                .model
                .geom()
                .surface(built.model.face(*corners[0]).surface),
            Surface::Plane(_)
        ));
        let volume = catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut decider(),
        )
        .unwrap()
        .value;
        let expected = Rational::parse(expected).unwrap();
        assert_eq!(volume.lo, expected);
        assert_eq!(volume.hi, expected);
        let mut names: Vec<_> = faces
            .iter()
            .map(|face| built.model.face_origins(*face).to_vec())
            .collect();
        names.sort();
        if let Some(previous) = previous {
            assert_eq!(names, previous);
        }
        previous = Some(names);
        for (p, expected) in [
            (
                ["1/4", "1/4", "1/4"],
                catallax_boolean::Containment::Outside,
            ),
            (["2", "2", "2"], catallax_boolean::Containment::Inside),
        ] {
            assert!(
                matches!(catallax_boolean::classify_point(&mut built.model, built.result, &point(p), &mut decider()), Outcome::Proven(actual) if actual == expected)
            );
        }
        let mut bytes = Vec::new();
        let report = catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut decider(),
            &mut bytes,
        )
        .unwrap();
        assert_eq!(report.value.faces, 10);
        assert!(bytes.starts_with(b"ISO-10303-21;"));
    }
}

/// A bevel of two distances on the round rim of a post, of a hole and of a boss
/// that stands on a plate, with either face named first. The first distance lies
/// on the face named first. What it takes away or adds is a triangle turned about
/// the axis, by Pappus.
#[test]
fn unequal_setbacks_on_round_rims_follow_the_faces_named() {
    let still = json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]});
    let wall = json!({"step":"round","role":{"side":{"segment":"wall"}}});
    let end = |step: &str| json!({"step":step,"role":"end"});
    let plate = json!({"id":"plate","op":"block","size":["20","20","4"],
        "pose":{"rotation":["1","0","0","0"],"translation":["-10","-10","0"]}});
    let round = |height: &str| json!({"id":"round","op":"cylinder","radius":"5","height":height,"pose":still});
    let join = |kind: &str| json!({"id":"whole","op":"boolean","kind":kind,"target":"plate","tool":"round"});
    let rounds = 25.0 * std::f64::consts::PI;
    // The rim's flat face, the volume before, whether the flat runs outward from
    // the rim, and whether the bevel adds.
    let cases = [
        (
            "post",
            vec![round("8")],
            "round",
            end("round"),
            8.0 * rounds,
            false,
            false,
        ),
        (
            "hole",
            vec![plate.clone(), round("4"), join("subtract")],
            "whole",
            end("plate"),
            1600.0 - 4.0 * rounds,
            true,
            false,
        ),
        (
            "boss",
            vec![plate, round("10"), join("union")],
            "whole",
            end("plate"),
            1600.0 + 6.0 * rounds,
            true,
            true,
        ),
    ];
    let mut cases = cases.map(|case| (case, wall.clone())).to_vec();
    // Tubes turned from a section, whose sides are listed from each one in turn:
    // the order decides which face of the rim the body holds first.
    let corners = |inner: &str, outer: &str| {
        [
            ("top", [inner, "8"]),
            ("bore", [inner, "0"]),
            ("bottom", [outer, "0"]),
            ("wall", [outer, "8"]),
        ]
        .map(|(id, to)| json!({"kind":"line","id":id,"to":to}))
    };
    let side = |name: &str| json!({"step":"tube","role":{"side":{"segment":name}}});
    for start in 0..4 {
        for (name, inner, outer, face, outward) in [
            ("outer rim", "1", "5", "wall", false),
            ("inner rim", "5", "10", "bore", true),
        ] {
            let mut sides = corners(inner, outer);
            sides.rotate_left(start);
            let steps = vec![
                json!({"id":"section","op":"sketch","plane":still,"loops":[sides]}),
                json!({"id":"tube","op":"revolve","profile":"section","angle":"360",
                    "axis":{"point":["0","0","0"],"direction":["0","1","0"]}}),
            ];
            let area = if outward { 75.0 } else { 24.0 } * std::f64::consts::PI;
            let case = (name, steps, "tube", side("top"), 8.0 * area, outward, false);
            cases.push((case, side(face)));
        }
    }
    for ((name, steps, body, flat, before, outward, adds), wall) in cases {
        for wall_first in [false, true] {
            // One along the first face, three along the second.
            let (between, on_flat, on_wall) = if wall_first {
                ([wall.clone(), flat.clone()], 3.0, 1.0)
            } else {
                ([flat.clone(), wall.clone()], 1.0, 3.0)
            };
            let mut steps = steps.clone();
            steps.push(json!({"id":"bevel","op":"chamfer","body":body,
                "edges":[{"between":between}],"distance":"1","other_distance":"3"}));
            let recipe = json!({"format":"catallax-recipe/3","name":name,"steps":steps,
                "result":"bevel"});
            let built = build(&Recipe::parse(&recipe.to_string()).unwrap());
            let measured = catallax_measure::volume(
                &built.model,
                built.result,
                &Default::default(),
                &mut decider(),
            )
            .unwrap()
            .value;
            let middle = 5.0
                + if outward {
                    on_flat / 3.0
                } else {
                    -on_flat / 3.0
                };
            let ring = std::f64::consts::TAU * middle * on_flat * on_wall / 2.0;
            let expected = if adds { before + ring } else { before - ring };
            let found = measured.lo.to_f64_nearest();
            assert!(
                (found - expected).abs() < 1e-6,
                "{name}, wall first {wall_first}: {found}, not {expected}"
            );
        }
    }
}

#[test]
fn p2_builds_cones_and_setback_edits_keep_all_origins() {
    let mut recipe = Recipe::parse(include_str!("../../../parts/P2-collar.json")).unwrap();
    let mut previous = None;
    for distance in ["1", "3/4"] {
        if let catallax_recipe::Operation::Chamfer { distance: d, .. } = &mut recipe.steps[2].op {
            *d = serde_json::from_value(json!(distance)).unwrap();
        }
        let built = build(&recipe);
        let faces = built.model.faces_of_body(built.result);
        assert_eq!(faces.len(), 6);
        assert_eq!(built.chamfers.len(), 2);
        let mut names = Vec::new();
        for face in faces {
            let origins = built.model.face_origins(face).to_vec();
            if origins.iter().any(|o| matches!(o.role, Role::Bevel { .. })) {
                assert!(matches!(
                    built.model.geom().surface(built.model.face(face).surface),
                    Surface::Cone(_)
                ));
            }
            names.push(origins);
        }
        names.sort();
        if let Some(previous) = previous {
            assert_eq!(names, previous);
        }
        previous = Some(names);
    }
}

#[test]
fn oblique_coaxial_bevels_separate_axially_without_accepting_contact_or_overlap() {
    let recipe = Recipe::parse(include_str!("../../../parts/P2-collar.json")).unwrap();
    let built = build(&recipe);
    let mut a = built.chamfers[0].clone();
    let mut b = built.chamfers[1].clone();
    let map = Isometry::reflection(
        &point(["-500", "0", "0"]),
        &RVector3::new(2.into(), 3.into(), 0.into()),
    )
    .unwrap();
    a.transform(&map).unwrap();
    b.transform(&map).unwrap();
    let ab = a.region_box(&[], &mut decider()).unwrap().unwrap();
    let bb = b.region_box(&[], &mut decider()).unwrap().unwrap();
    assert!((0..3).all(|i| ab[i].hi() >= bb[i].lo() && bb[i].hi() >= ab[i].lo()));
    assert!(a.avoids_region(&b, &[], &[], &mut decider()).unwrap());
    assert!(b.avoids_region(&a, &[], &[], &mut decider()).unwrap());

    let Curve::Circle(a_edge) = &a.edge else {
        panic!("circular edge")
    };
    let Curve::Circle(b_edge) = &b.edge else {
        panic!("circular edge")
    };
    let mut touching = b.clone();
    touching
        .transform(&Isometry::translation(
            a_edge.center.minus(&b_edge.center).as_rational().unwrap(),
        ))
        .unwrap();
    assert!(
        !a.avoids_region(&touching, &[], &[], &mut decider())
            .unwrap()
    );

    let inward = a
        .contacts
        .iter()
        .find_map(|curve| {
            let Curve::Circle(c) = curve else { return None };
            let delta = c.center.minus(&a_edge.center).as_rational().unwrap();
            (!delta.is_zero()).then_some(delta)
        })
        .unwrap();
    let target = a_edge
        .center
        .plus(&inward.scaled(&Rational::parse("1/2").unwrap()).to_real());
    let mut overlapping = b.clone();
    overlapping
        .transform(&Isometry::translation(
            target.minus(&b_edge.center).as_rational().unwrap(),
        ))
        .unwrap();
    assert!(
        !a.avoids_region(&overlapping, &[], &[], &mut decider())
            .unwrap()
    );
}

#[test]
fn tilted_cylinder_opposite_rims_build_with_the_expected_removed_volume() {
    for distance in ["1", "3/4", "2"] {
        let recipe = Recipe::parse(
            &json!({"format":"catallax-recipe/3","name":"tilted rims","steps":[
            {"id":"base","op":"cylinder","radius":"12","height":"12",
                "pose":{"rotation":["13","-5","12","0"],"translation":["0","0","0"]}},
            {"id":"bevel","op":"chamfer","body":"base","distance":distance,"edges":[
                {"between":[side("wall"),{"step":"base","role":"start"}]},
                {"between":[side("wall"),{"step":"base","role":"end"}]}
            ]}
        ],"result":"bevel"})
            .to_string(),
        )
        .unwrap();
        let built = build(&recipe);
        assert_eq!(built.chamfers.len(), 2);
        assert_eq!(built.model.faces_of_body(built.result).len(), 5);
        let volume = catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut decider(),
        )
        .unwrap()
        .value;
        let d = Rational::parse(distance).unwrap();
        let d2 = &d * &d;
        let coefficient = Rational::from_i64(1728)
            - Rational::from_i64(2)
                * (&Rational::from_i64(12) * &d2 - &d2 * &d / Rational::from_i64(3));
        let expected = catallax_numbers::Ball::pi(256)
            * catallax_numbers::Ball::from_rational(&coefficient, 256);
        assert!(volume.lo <= expected.hi() && volume.hi >= expected.lo());
        assert!(volume.width() <= Rational::parse("1e-9").unwrap());
    }
}

#[test]
fn conflicting_or_ambiguous_orders_refuse_without_publishing() {
    let a = side("x_min");
    let b = side("y_min");
    for (edges, expected) in [
        (
            json!([{"between":[a,b]}, {"between":[b,a]}]),
            "chamfer.conflicting-distances",
        ),
        (
            json!([{"between":[{"step":"base"},{"step":"base"}]}]),
            "chamfer.ambiguous-order",
        ),
    ] {
        let recipe = block_recipe(edges, "2", Some("3"));
        let err = evaluate(&recipe, &mut decider()).unwrap_err();
        assert!(
            matches!(err, catallax_features::BuildError::Geometry { refusal, .. } if refusal.code == expected && !refusal.detail.contains("maximum unknown"))
        );
    }
}

#[test]
fn nonpositive_distances_and_unproved_overflow_are_distinct() {
    for (distance, expected) in [
        ("0", "chamfer.non-positive-distance"),
        ("-1", "chamfer.non-positive-distance"),
        ("20", "chamfer.unsupported-overflow"),
    ] {
        let recipe = block_recipe(
            json!([{"between":[side("x_min"),side("y_min")]}]),
            distance,
            None,
        );
        let err = evaluate(&recipe, &mut decider()).unwrap_err();
        assert!(
            matches!(err, catallax_features::BuildError::Geometry { refusal, .. } if refusal.code == expected && !refusal.detail.contains("maximum unknown")),
            "{distance}"
        );
    }
}

#[test]
fn four_top_strips_sew_their_shared_transversal_ends() {
    let top = json!({"step":"base","role":"end"});
    let edges: Vec<_> = ["x_min", "x_max", "y_min", "y_max"]
        .map(|s| json!({"between":[top,side(s)]}))
        .into();
    let recipe = block_recipe(json!(edges), "1", None);
    let built = build(&recipe);
    assert_eq!(built.chamfers.len(), 4);
    let v = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap()
    .value;
    assert_eq!(v.lo, Rational::parse("2818/3").unwrap());
    assert_eq!(v.hi, v.lo);
}

#[test]
fn all_four_collar_edges_have_disjoint_annular_regions() {
    let mut value: Value =
        serde_json::from_str(include_str!("../../../parts/P2-collar.json")).unwrap();
    value["steps"][2]["edges"] = json!("all");
    let built = build(&Recipe::parse(&value.to_string()).unwrap());
    assert_eq!(built.chamfers.len(), 4);
    assert_eq!(built.model.faces_of_body(built.result).len(), 8);
    let v = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap()
    .value;
    let expected = catallax_numbers::Ball::pi(256)
        * catallax_numbers::Ball::from_rational(&Rational::from_i64(1260), 256);
    assert!(v.lo <= expected.hi() && v.hi >= expected.lo());
}

#[test]
fn an_unequal_inner_rim_removes_material_and_preserves_the_opposite_end() {
    let pose = json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]});
    let recipe = Recipe::parse(&json!({"format":"catallax-recipe/3", "name":"inner rim", "steps":[
        {"id":"outer", "op":"cylinder", "radius":"8", "height":"9", "pose":pose},
        {"id":"inner", "op":"cylinder", "radius":"3", "height":"9", "pose":pose},
        {"id":"ring", "op":"boolean", "kind":"subtract", "target":"outer", "tool":"inner"},
        {"id":"bevel", "op":"chamfer", "body":"ring", "distance":"2", "other_distance":"1", "edges":[{"between":[
            {"step":"outer","role":"start"}, {"step":"inner","role":{"side":{"segment":"wall"}}}
        ]}]}
    ], "result":"bevel"}).to_string()).unwrap();
    let mut built = build(&recipe);
    let v = catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap()
    .value;
    let expected = catallax_numbers::Ball::pi(256)
        * catallax_numbers::Ball::from_rational(&Rational::parse("1463/3").unwrap(), 256);
    assert!(v.lo <= expected.hi() && v.hi >= expected.lo());
    for (p, expected) in [
        (["7/2", "0", "1/2"], catallax_boolean::Containment::Outside),
        (["9/2", "0", "1/2"], catallax_boolean::Containment::Inside),
        (["7/2", "0", "17/2"], catallax_boolean::Containment::Inside),
    ] {
        assert!(
            matches!(catallax_boolean::classify_point(&mut built.model, built.result, &point(p), &mut decider()), Outcome::Proven(actual) if actual == expected)
        );
    }
}

#[test]
fn copied_and_reflected_bevels_keep_their_generating_definitions() {
    let recipe = Recipe::parse(&json!({"format":"catallax-recipe/3", "name":"placed bevels", "steps":[
        {"id":"base", "op":"cylinder", "radius":"8", "height":"12", "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
        {"id":"bevel", "op":"chamfer", "body":"base", "distance":"2", "edges":[{"between":[{"step":"base","role":"end"},side("wall")]}]},
        {"id":"copies", "op":"pattern", "body":"bevel", "layout":{"linear":{"vector":["30","0","0"], "count":2}}},
        {"id":"reflected", "op":"mirror", "body":"copies", "plane":{"point":["0","0","0"],"normal":["1","0","0"]}, "keep_original":false}
    ], "result":"reflected"}).to_string()).unwrap();
    let mut built = build(&recipe);
    let definitions: Vec<_> = built
        .chamfers
        .iter()
        .filter(|d| d.origin.step.as_str() == "reflected")
        .collect();
    assert_eq!(definitions.len(), 2);
    for definition in definitions {
        assert!(
            built
                .model
                .faces_of_body(built.result)
                .iter()
                .any(|f| built.model.face_origins(*f).contains(&definition.origin))
        );
    }
    assert!(matches!(
        catallax_boolean::classify_point(
            &mut built.model,
            built.result,
            &point(["-37", "0", "11"]),
            &mut decider()
        ),
        Outcome::ProvenCoincident(_)
    ));
    for (p, expected) in [
        (["-75/2", "0", "11"], catallax_boolean::Containment::Outside),
        (["-36", "0", "11"], catallax_boolean::Containment::Inside),
    ] {
        assert!(
            matches!(catallax_boolean::classify_point(&mut built.model, built.result, &point(p), &mut decider()), Outcome::Proven(actual) if actual == expected)
        );
    }
}

fn corner_case(name: &str) -> Value {
    let fixture: Value =
        serde_json::from_str(include_str!("fixtures/chamfer-corners.json")).unwrap();
    fixture["cases"]
        .as_array()
        .unwrap()
        .iter()
        .find(|case| case["name"] == name)
        .unwrap()
        .clone()
}

fn corner_volume(built: &Built) -> catallax_measure::Enclosure {
    catallax_measure::volume(
        &built.model,
        built.result,
        &Default::default(),
        &mut decider(),
    )
    .unwrap()
    .value
}

#[test]
fn corner_cases_build_exactly_with_their_material() {
    let corners = |built: &Built| {
        built
            .model
            .faces_of_body(built.result)
            .into_iter()
            .filter(|face| {
                built
                    .model
                    .face_origins(*face)
                    .iter()
                    .any(|origin| matches!(origin.role, Role::Corner { .. }))
            })
            .count()
    };
    for (name, corner_faces) in [
        ("unequal-pair-mitre", 0),
        ("mixed-triple-mitre", 0),
        ("four-chamfer-facet", 1),
        ("crossing-ends", 0),
        ("concave-crossing-ends", 0),
    ] {
        let case = corner_case(name);
        let recipe = Recipe::parse(&case["recipe"].to_string()).unwrap();
        let mut built = build(&recipe);
        assert_eq!(corners(&built), corner_faces, "{name}");
        let volume = corner_volume(&built);
        if let Some(expected) = case["volume"].as_str() {
            let expected = Rational::parse(expected).unwrap();
            assert_eq!(volume.lo, expected, "{name}");
            assert_eq!(volume.hi, expected, "{name}");
        } else {
            // 3910/3 + sqrt(6)/2: the square facet sits sqrt(6)/2 below the apex.
            let [lo, hi] = ["2449489742783178", "2449489742783179"]
                .map(|s| Rational::parse(&format!("{s}/1000000000000000")).unwrap());
            let six = Rational::from_i64(6);
            assert!(&lo * &lo < six && &hi * &hi > six);
            let base = Rational::parse("3910/3").unwrap();
            let half = Rational::parse("1/2").unwrap();
            assert!(volume.lo >= &base + &(&lo * &half) - Rational::parse("1e-9").unwrap());
            assert!(volume.hi <= &base + &(&hi * &half) + Rational::parse("1e-9").unwrap());
        }
        for (key, expected) in [
            ("outside", catallax_boolean::Containment::Outside),
            ("inside", catallax_boolean::Containment::Inside),
        ] {
            let p = case[key].as_array().unwrap();
            let p = point([0, 1, 2].map(|i| p[i].as_str().unwrap()));
            assert!(
                matches!(catallax_boolean::classify_point(&mut built.model, built.result, &p, &mut decider()), Outcome::Proven(actual) if actual == expected),
                "{name} {key}"
            );
        }
    }
}

fn corner_refusal(input: &Value) -> catallax_numbers::Refusal {
    let recipe = Recipe::parse(&input.to_string()).unwrap();
    let err = evaluate(&recipe, &mut decider()).unwrap_err();
    let catallax_features::BuildError::Geometry { refusal, .. } = err else {
        panic!("expected a geometric refusal");
    };
    refusal
}

#[test]
fn an_invalid_mixed_mitre_ratio_refuses_at_every_common_scale() {
    for (distance, other_distance) in [("1", "2"), ("1", "3"), ("1/2", "3/2")] {
        let mut case = corner_case("mixed-triple-mitre");
        let bevel = &mut case["recipe"]["steps"][3];
        bevel["distance"] = json!(distance);
        bevel["other_distance"] = json!(other_distance);
        bevel["edges"][0]["between"] = json!([{"step":"base","role":"end"}, side("x_min")]);
        let refusal = corner_refusal(&case["recipe"]);
        assert_eq!(refusal.code, "chamfer.unsupported-topology", "{refusal:?}");
        assert!(
            refusal
                .detail
                .contains("no positive common scale of the two setbacks fits this mitre"),
            "{refusal:?}"
        );
    }
}

#[test]
fn a_collapsed_neighbouring_edge_names_the_common_setback_limit() {
    let mut input = json!({
        "format": "catallax-recipe/4",
        "name": "triangular prism chamfer limit",
        "result": "bevel",
        "steps": [
            {"id":"profile", "op":"sketch",
             "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[[
                 {"kind":"line","id":"x","to":["3","0"]},
                 {"kind":"line","id":"diagonal","to":["0","3"]},
                 {"kind":"line","id":"y","to":["0","0"]}
             ]]},
            {"id":"base", "op":"extrude", "profile":"profile", "distance":"5"},
            {"id":"bevel", "op":"chamfer", "body":"base", "distance":"3/2", "edges":[
                {"between":[{"step":"base","role":"start"},side("x")]},
                {"between":[{"step":"base","role":"start"},side("y")]}
            ]}
        ]
    });
    let refusal = corner_refusal(&input);
    assert_eq!(refusal.code, "chamfer.unsupported-overflow", "{refusal:?}");
    assert!(
        refusal.detail.contains("this corner span stays open only while the distances stay below exactly 1.5 mm and exactly 1.5 mm"),
        "{refusal:?}"
    );
    input["steps"][2]["distance"] = json!("1");
    build(&Recipe::parse(&input.to_string()).unwrap());
}

#[test]
fn crossing_ends_check_the_final_caps_at_both_convexities() {
    for (name, volume) in [
        ("crossing-ends", "172021/192"),
        ("concave-crossing-ends", "1363979/192"),
    ] {
        let mut case = corner_case(name);
        let steps = case["recipe"]["steps"].as_array_mut().unwrap();
        steps.last_mut().unwrap()["distance"] = json!("9/4");
        let built = build(&Recipe::parse(&case["recipe"].to_string()).unwrap());
        let actual = corner_volume(&built);
        let expected = Rational::parse(volume).unwrap();
        assert_eq!(actual.lo, expected, "{name}");
        assert_eq!(actual.hi, expected, "{name}");
    }
}

#[test]
fn crossing_a_convex_bevel_with_a_reflex_one_extends_one_cap() {
    // On the top the rails are 4x + 3y = 5 and x = 9/8. On the front
    // the cap lines are z = 7 + 4x/5 and z = 8 + x - 9/8.
    let top = json!({"step":"base","role":"end"});
    let input = json!({
        "format":"catallax-recipe/4", "name":"stepped wedge", "result":"bevel",
        "steps":[
            {"id":"profile","op":"sketch",
             "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[[
                {"kind":"line","id":"front","to":["10","0"]},
                {"kind":"line","id":"right","to":["10","8"]},
                {"kind":"line","id":"back","to":["-6","8"]},
                {"kind":"line","id":"slope","to":["0","0"]}
             ]]},
            {"id":"base","op":"extrude","profile":"profile","distance":"8"},
            {"id":"wall","op":"block","size":["63/8","8","12"],
             "pose":{"rotation":["1","0","0","0"],"translation":["17/8","0","0"]}},
            {"id":"step","op":"boolean","kind":"union","target":"base","tool":"wall"},
            {"id":"bevel","op":"chamfer","body":"step","distance":"1","edges":[
                {"between":[top,side("slope")]},
                {"between":[top,{"step":"wall","role":{"side":{"segment":"x_min"}}}]}
            ]}
        ]
    });
    let built = build(&Recipe::parse(&input.to_string()).unwrap());
    let vertices = built.model.vertices_of_body(built.result);
    for meeting in [["9/8", "1/6", "8"], ["5/8", "0", "15/2"]] {
        let expected = point(meeting);
        assert!(
            vertices.iter().any(|&v| {
                built
                    .model
                    .geom()
                    .position(built.model.vertex(v).point)
                    .as_rational()
                    .as_ref()
                    == Some(&expected)
            }),
            "missing {meeting:?}"
        );
    }
}

#[test]
fn either_unequal_mitre_strip_can_continue_over_the_reflex_trim() {
    for (reversed, junction) in [(0, ["1", "9/2", "5"]), (1, ["1", "5", "9/2"])] {
        let mut case = corner_case("mixed-triple-mitre");
        let bevel = &mut case["recipe"]["steps"][3];
        bevel["other_distance"] = json!("2");
        let edges = bevel["edges"].as_array_mut().unwrap();
        edges.truncate(2);
        edges[reversed]["between"].as_array_mut().unwrap().reverse();
        let mut built = build(&Recipe::parse(&case["recipe"].to_string()).unwrap());
        assert!(matches!(
            catallax_boolean::classify_point(
                &mut built.model,
                built.result,
                &point(junction),
                &mut decider(),
            ),
            Outcome::ProvenCoincident(_)
        ));
    }
}

#[test]
fn two_crossings_share_one_trimmed_end_cap() {
    let profile = |id: &str, rotation: [&str; 4], y: &str| {
        json!({
            "id":id,"op":"sketch","plane":{"rotation":rotation,"translation":["0",y,"0"]},
            "loops":[[
                {"kind":"line","id":"bottom","to":["8","0"]},
                {"kind":"line","id":"far","to":["8","65/8"]},
                {"kind":"line","id":"slope","to":["0","17/8"]},
                {"kind":"line","id":"near","to":["0","0"]}
            ]]
        })
    };
    let front = json!({"step":"other","role":"end"});
    let floor = json!({"step":"base","role":"start"});
    let input = json!({
        "format":"catallax-recipe/4","name":"two crossing ends","result":"bevel",
        "steps":[
            profile("xy", ["1","0","0","0"], "0"),
            {"id":"base","op":"extrude","profile":"xy","distance":"10"},
            profile("xz", ["1","1","0","0"], "10"),
            {"id":"other","op":"extrude","profile":"xz","distance":"10"},
            {"id":"wedge","op":"boolean","kind":"intersect","target":"base","tool":"other"},
            {"id":"bevel","op":"chamfer","body":"wedge","distance":"1","edges":[
                {"between":[floor,front]},
                {"between":[floor,side("slope")]},
                {"between":[front,{"step":"other","role":{"side":{"segment":"slope"}}}]}
            ]}
        ]
    });
    let built = build(&Recipe::parse(&input.to_string()).unwrap());
    let a = point(["0", "1/18", "17/18"]);
    let b = point(["0", "17/18", "1/18"]);
    assert!(
        built
            .model
            .edges_of_body(built.result)
            .into_iter()
            .any(|id| {
                let edge = built.model.edge(id);
                let ends = [edge.start, edge.end].map(|v| {
                    built
                        .model
                        .geom()
                        .position(built.model.vertex(v.unwrap()).point)
                        .as_rational()
                        .unwrap()
                });
                ends.contains(&a) && ends.contains(&b)
            })
    );
}

#[test]
fn a_curved_neighbour_reports_a_proved_clear_setback() {
    let mut input = json!({
        "format":"catallax-recipe/4","name":"bevel near bore","result":"bevel",
        "steps":[
            {"id":"base","op":"block","size":["10","10","8"],
             "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
            {"id":"bore","op":"cylinder","radius":"1","height":"10",
             "pose":{"rotation":["1","0","0","0"],"translation":["2","2","-1"]}},
            {"id":"part","op":"boolean","kind":"subtract","target":"base","tool":"bore"},
            {"id":"bevel","op":"chamfer","body":"part","distance":"3",
             "edges":[{"between":[side("x_min"),side("y_min")]}]}
        ]
    });
    let refusal = corner_refusal(&input);
    assert!(
        refusal
            .detail
            .contains("clear of the curved support through setbacks"),
        "{refusal:?}"
    );
    input["steps"][3]["distance"] = json!("1/2");
    build(&Recipe::parse(&input.to_string()).unwrap());
}

#[test]
fn a_mixed_mitre_names_its_limit_at_a_non_end_support() {
    let mut case = corner_case("mixed-triple-mitre");
    let steps = case["recipe"]["steps"].as_array_mut().unwrap();
    steps[0]["size"][0] = json!("9/4");
    steps[1]["size"][0] = json!("9/4");
    steps[3]["distance"] = json!("3/2");
    let refusal = corner_refusal(&case["recipe"]);
    assert_eq!(refusal.code, "chamfer.unsupported-overflow");
    assert!(refusal.detail.contains("this corner stays clear of the support only while the distances stay below exactly 1.5 mm and exactly 1.5 mm"), "{refusal:?}");
}

#[test]
fn opposite_top_chamfers_name_the_half_width_limit() {
    let mut case = corner_case("crossing-ends");
    let steps = case["recipe"]["steps"].as_array_mut().unwrap();
    steps.remove(1);
    let top = json!({"step":"base", "role":"end"});
    steps[1]["body"] = json!("base");
    steps[1]["distance"] = json!("6");
    steps[1]["edges"] = json!([
        {"between":[top, side("x_min")]},
        {"between":[top, side("x_max")]}
    ]);
    for (height, limit) in [("10", "5"), ("4", "4")] {
        case["recipe"]["steps"][0]["size"] = json!(["10", "10", height]);
        let refusal = corner_refusal(&case["recipe"]);
        assert_eq!(refusal.code, "chamfer.unsupported-overflow");
        assert!(
            refusal
                .detail
                .contains(&format!("exactly {limit} mm and exactly {limit} mm")),
            "{refusal:?}"
        );
    }
    case["recipe"]["steps"][0]["size"] = json!(["10", "2", "10"]);
    case["recipe"]["steps"][1]["edges"]
        .as_array_mut()
        .unwrap()
        .push(json!({"between":[top, side("y_min")]}));
    let refusal = corner_refusal(&case["recipe"]);
    assert_eq!(refusal.code, "chamfer.unsupported-overflow");
    assert!(
        refusal.detail.contains("exactly 2 mm and exactly 2 mm"),
        "{refusal:?}"
    );
}

#[test]
fn crossing_ends_name_the_first_support_contact() {
    let mut case = corner_case("crossing-ends");
    for (height, setback, limit) in [
        ("3/4", "3/2", "0.75"),
        ("1/4", "3/2", "0.25"),
        ("5/4", "5/2", "1.25"),
    ] {
        case["recipe"]["steps"][0]["size"][2] = json!(height);
        case["recipe"]["steps"][2]["distance"] = json!(setback);
        let refusal = corner_refusal(&case["recipe"]);
        assert_eq!(refusal.code, "chamfer.unsupported-overflow");
        assert!(
            refusal
                .detail
                .contains(&format!("exactly {limit} mm and exactly {limit} mm")),
            "{refusal:?}"
        );
    }
}

#[test]
fn a_noncoplanar_four_chamfer_corner_names_a_zero_limit() {
    let mut case = corner_case("four-chamfer-facet");
    let steps = case["recipe"]["steps"].as_array_mut().unwrap();
    steps.last_mut().unwrap()["other_distance"] = json!("2");
    let refusal = corner_refusal(&case["recipe"]);
    assert_eq!(refusal.code, "chamfer.unsupported-topology");
    assert!(refusal.detail.contains("do not lie in one plane; no setback builds this corner at the current ratio (limit 0 mm)"), "{refusal:?}");
    assert!(!refusal.detail.contains("maximum unknown"), "{refusal:?}");
}

/// A block of 50 by 30 by 20 with two drawn pockets, or bosses, of 16 by 12 by 8, each
/// with a chamfer of 1 mm round its four-sided rim, one chamfer step after the other.
#[test]
fn two_drawn_pockets_or_bosses_each_take_a_chamfer_round_their_rim() {
    let flat = |z: &str| json!({"rotation":["1","0","0","0"], "translation":["0","0",z]});
    let sketch = |id: &str, z: &str, corners: [[&str; 2]; 4]| {
        let sides: Vec<Value> = ["a", "b", "c", "d"]
            .iter()
            .zip(corners)
            .map(|(side, to)| json!({"kind":"line", "id":side, "to":to}))
            .collect();
        json!({"id":id, "op":"sketch", "plane":flat(z), "loops":[sides]})
    };
    let rim = |tool: &str| -> Vec<Value> {
        ["a", "b", "c", "d"]
            .map(|s| json!({"between":[{"step":"base","role":"end"}, {"step":tool,"role":{"side":{"segment":s}}}]}))
            .to_vec()
    };
    // Each rim takes off, or a foot adds, 28 d^2 + 4 d^3 / 3 at a setback d of 1.
    let bevel = 88.0 / 3.0;
    let pocket = 16.0 * 12.0 * 8.0;
    for (kind, reach, expected) in [
        ("subtract", "-8", 30000.0 - 2.0 * (pocket + bevel)),
        ("union", "8", 30000.0 + 2.0 * (pocket + bevel)),
    ] {
        let recipe = json!({"format":"catallax-recipe/4", "name":"two rims", "steps":[
            sketch("plan", "0", [["50","0"], ["50","30"], ["0","30"], ["0","0"]]),
            {"id":"base", "op":"extrude", "profile":"plan", "distance":"20"},
            sketch("s1", "20", [["20","9"], ["20","21"], ["4","21"], ["4","9"]]),
            {"id":"t1", "op":"extrude", "profile":"s1", "distance":reach},
            {"id":"p1", "op":"boolean", "kind":kind, "target":"base", "tool":"t1"},
            // Drawn the other way round, as a mirrored sketch is.
            sketch("s2", "20", [["28","9"], ["28","21"], ["44","21"], ["44","9"]]),
            {"id":"t2", "op":"extrude", "profile":"s2", "distance":reach},
            {"id":"p2", "op":"boolean", "kind":kind, "target":"p1", "tool":"t2"},
            {"id":"c1", "op":"chamfer", "body":"p2", "distance":"1", "edges":rim("t1")},
            {"id":"c2", "op":"chamfer", "body":"c1", "distance":"1", "edges":rim("t2")}
        ], "result":"c2"});
        let built = evaluate(
            &Recipe::parse(&recipe.to_string()).unwrap(),
            &mut Decider::default(),
        )
        .unwrap();
        assert!(built.model.check(built.result).is_empty(), "{kind}");
        let volume = catallax_measure::volume(
            &built.model,
            built.result,
            &Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
        .value;
        let found = volume.lo.to_f64_nearest();
        assert!(
            (found - expected).abs() < 1e-9,
            "{kind}: {found} for {expected}"
        );
    }
}
