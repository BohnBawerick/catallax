//! Independent section integrals, endpoint orientation and exact apex consumers.
use std::collections::BTreeMap;

use catallax_boolean::{Containment, classify_point};
use catallax_features::{Built, EvaluationOutcome, evaluate, evaluate_incremental_outcome};
use catallax_measure::{Accuracy, Enclosure};
use catallax_mesh::{MeshOptions, mesh_body};
use catallax_numbers::{Ball, BudgetPolicy, Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{RPoint3, SplineSupport, Surface};
use catallax_topology::{BodyEdit, LinearFilletBand, Sense};
use serde_json::json;

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}
fn b(n: i64) -> Ball {
    Ball::from_rational(&Rational::from_i64(n), 192)
}
fn decider() -> Decider {
    Decider::new(BudgetPolicy {
        max_work: 100_000_000,
        ..Default::default()
    })
}
fn recipe(start: i64, end: i64, backwards: bool) -> Recipe {
    let side = |name: &str| json!({"step":"b","role":{"side":{"segment":name}}});
    let top = json!({"step":"b","role":"end"});
    Recipe::parse(&json!({"format":"catallax-recipe/5","name":"linear control","result":"round","steps":[
        {"id":"b","op":"block","size":["20","20","10"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
        {"id":"round","op":"fillet_variable","body":"b","edges":[{
            "edge":{"between":[top,side("x_max")]},
            "from":{"faces":[top,side("x_max"),side(if backwards {"y_max"} else {"y_min"})]},
            "radius":{"kind":"linear","start":start.to_string(),"end":end.to_string()}}]}]
    }).to_string()).unwrap()
}
fn build(recipe: &Recipe) -> Built {
    evaluate(recipe, &mut decider()).unwrap()
}
fn encloses(actual: &Enclosure, expected: &Ball) {
    assert!(
        actual.lo <= expected.lo() && actual.hi >= expected.hi(),
        "{actual:?} does not enclose {expected:?}"
    );
}

fn sum<const N: usize>(terms: [&Ball; N]) -> Ball {
    terms.into_iter().fold(b(0), |total, value| &total + value)
}
fn product<const N: usize>(factors: [&Ball; N]) -> Ball {
    factors
        .into_iter()
        .fold(b(1), |total, value| &total * value)
}
fn quotient(numerator: &Ball, denominator: &Ball) -> Ball {
    numerator * &denominator.recip().unwrap()
}

// Integrate the unit square minus its tangent quarter disk. Its area, inward
// first moment, inward square moment and product moment are k, m, n and p.
// This section calculation is independent of the rational carrier and flux code.
fn oracle(a: i64, z: i64) -> (Ball, [Ball; 3], [[Ball; 3]; 3]) {
    let pi = Ball::pi(192);
    let k = &b(1) - &(quotient(&pi, &b(4)));
    let m = &(quotient(&b(5), &b(6))) - &(quotient(&pi, &b(4)));
    let n = &b(1) - &(quotient(&(&b(5) * &pi), &b(16)));
    let p = &(quotient(&b(19), &b(24))) - &(quotient(&pi, &b(4)));
    let (a, z, d) = (b(a), b(z), b(z - a));
    let (a2, z2, d2) = (&a * &a, &z * &z, &d * &d);
    let (a3, z3, d3) = (&a2 * &a, &z2 * &z, &d2 * &d);
    let i2 = quotient(&product([&b(20), &sum([&a2, &(&a * &z), &z2])]), &b(3));
    let i3 = quotient(
        &product([&b(20), &sum([&a3, &(&a2 * &z), &(&a * &z2), &z3])]),
        &b(4),
    );
    let i4 = &b(4)
        * &sum([
            &(&a3 * &a),
            &(&a3 * &z),
            &(&a2 * &z2),
            &(&a * &z3),
            &(&z3 * &z),
        ]);
    let iy2 = &b(400)
        * &sum([
            &(quotient(&a2, &b(2))),
            &(quotient(&product([&b(2), &a, &d]), &b(3))),
            &(quotient(&d2, &b(4))),
        ]);
    let iy3 = &b(400)
        * &sum([
            &(quotient(&a3, &b(2))),
            &(&a2 * &d),
            &(quotient(&product([&b(3), &a, &d2]), &b(4))),
            &(quotient(&d3, &b(5))),
        ]);
    let iyy2 = &b(8000)
        * &sum([
            &(quotient(&a2, &b(3))),
            &(quotient(&(&a * &d), &b(2))),
            &(quotient(&d2, &b(5))),
        ]);
    let volume = &b(4000) - &(&k * &i2);
    let centroid = [
        quotient(
            &sum([&b(40000), &(-product([&b(20), &k, &i2])), &(&m * &i3)]),
            &volume,
        ),
        quotient(&(&b(40000) - &(&k * &iy2)), &volume),
        quotient(
            &sum([&b(20000), &(-product([&b(10), &k, &i2])), &(&m * &i3)]),
            &volume,
        ),
    ];
    let xx = sum([
        &(quotient(&b(1600000), &b(3))),
        &(-product([&b(400), &k, &i2])),
        &product([&b(40), &m, &i3]),
        &(-(&n * &i4)),
    ]);
    let yy = &(quotient(&b(1600000), &b(3))) - &(&k * &iyy2);
    let zz = sum([
        &(quotient(&b(400000), &b(3))),
        &(-product([&b(100), &k, &i2])),
        &product([&b(20), &m, &i3]),
        &(-(&n * &i4)),
    ]);
    let xy = sum([&b(400000), &(-product([&b(20), &k, &iy2])), &(&m * &iy3)]);
    let xz = sum([
        &b(200000),
        &(-product([&b(200), &k, &i2])),
        &product([&b(30), &m, &i3]),
        &(-(&p * &i4)),
    ]);
    let yz = sum([&b(200000), &(-product([&b(10), &k, &iy2])), &(&m * &iy3)]);
    let raw = [
        [xx, xy.clone(), xz.clone()],
        [xy, yy, yz.clone()],
        [xz, yz, zz],
    ];
    let centered: [[Ball; 3]; 3] = std::array::from_fn(|i| {
        std::array::from_fn(|j| &raw[i][j] - &product([&volume, &centroid[i], &centroid[j]]))
    });
    let inertia = std::array::from_fn(|i| {
        std::array::from_fn(|j| {
            if i == j {
                (0..3)
                    .filter(|k| *k != i)
                    .fold(b(0), |sum, k| &sum + &centered[k][k])
            } else {
                -&centered[i][j]
            }
        })
    });
    (volume, centroid, inertia)
}

#[test]
fn linear_sections_match_independent_volume_centroid_and_inertia() {
    for (start, end) in [(1, 2), (0, 2)] {
        let built = build(&recipe(start, end, false));
        assert!(built.model.check(built.result).is_empty());
        let answer = catallax_measure::mass_properties(
            &built.model,
            built.result,
            &Accuracy {
                relative: Rational::zero(),
                absolute: q("1e-7"),
            },
            &mut decider(),
        )
        .unwrap();
        assert!(answer.marks.is_empty(), "{:?}", answer.marks);
        let (volume, centroid, inertia) = oracle(start, end);
        encloses(&answer.value.volume, &volume);
        for (actual, expected) in answer.value.centroid.as_ref().unwrap().iter().zip(centroid) {
            encloses(actual, &expected);
        }
        for (actual, expected) in answer.value.inertia.as_ref().unwrap().iter().zip(inertia) {
            for (actual, expected) in actual.iter().zip(expected) {
                encloses(actual, &expected);
            }
        }
    }
}

#[test]
fn named_endpoint_reversal_changes_material_at_the_authored_station() {
    for (backwards, want) in [(false, Containment::Inside), (true, Containment::Outside)] {
        let mut built = build(&recipe(1, 2, backwards));
        let point = RPoint3::new(q("19.55"), q("5"), q("9.55"));
        let got = classify_point(&mut built.model, built.result, &point, &mut decider());
        assert!(
            matches!(got,Outcome::Proven(found) if found == want),
            "{got:?}, wanted {want:?}"
        );
    }
}

#[test]
fn either_zero_end_has_one_shared_apex_and_a_closed_bounded_display() {
    for (start, end, backwards) in [(0, 2, false), (2, 0, false), (0, 2, true), (2, 0, true)] {
        let mut built = build(&recipe(start, end, backwards));
        let face = built
            .model
            .faces_of_body(built.result)
            .into_iter()
            .find(|f| {
                matches!(
                    built.model.geom().surface(built.model.face(*f).surface),
                    Surface::BSpline(SplineSupport::LinearFillet(_))
                )
            })
            .unwrap();
        let mut wrong = built.model.face(face).clone();
        wrong.sense = if wrong.sense == Sense::Same {
            Sense::Reversed
        } else {
            Sense::Same
        };
        let wrong = built.model.add_face(wrong);
        assert!(LinearFilletBand::of_face(&built.model, wrong, &mut decider()).is_err());
        let options = MeshOptions {
            chord_tolerance: q("0.01"),
            ..Default::default()
        };
        let mesh = mesh_body(&built.model, built.result, &options, &mut decider()).unwrap();
        assert!(mesh.marks.is_empty(), "{:?}", mesh.marks);
        let mut incidence = BTreeMap::<_, (usize, i32)>::new();
        for triangle in &mesh.value.triangles {
            let [a, b, c] = triangle.vertices;
            assert!(a != b && a != c && b != c, "collapsed apex triangle");
            for (a, b) in [(a, b), (b, c), (c, a)] {
                let uses = incidence.entry((a.min(b), a.max(b))).or_default();
                uses.0 += 1;
                uses.1 += if a < b { 1 } else { -1 };
            }
        }
        assert!(
            incidence.values().all(|v| *v == (2, 0)),
            "unshared or misoriented boundary"
        );
        assert!(
            mesh.value
                .faces
                .iter()
                .all(|f| f.max_chord_error <= options.chord_tolerance)
        );
        assert_eq!(
            mesh.value
                .faces
                .iter()
                .map(|f| f.face)
                .collect::<std::collections::BTreeSet<_>>(),
            built
                .model
                .faces_of_body(built.result)
                .into_iter()
                .collect::<std::collections::BTreeSet<_>>(),
            "display omitted or mislabelled a physical face"
        );
        let checked = LinearFilletBand::of_face(&built.model, face, &mut decider())
            .unwrap()
            .unwrap();
        let (rail, _, _, forward) = checked
            .rows()
            .find(|(_, row, _, _)| *row == catallax_shapes::BoundaryRow::Rail)
            .unwrap();
        let rail = built.model.edge(rail);
        let apex = if checked.support().zero_end(0) == forward {
            rail.start
        } else {
            rail.end
        }
        .unwrap();
        let mut apex_indices = std::collections::BTreeSet::new();
        for trace in &mesh.value.edges {
            let edge = built.model.edge(trace.edge);
            if edge.start == Some(apex) {
                apex_indices.insert(trace.vertices[0]);
            }
            if edge.end == Some(apex) {
                apex_indices.insert(*trace.vertices.last().unwrap());
            }
        }
        assert_eq!(apex_indices.len(), 1, "split zero-radius apex");
        let angular = MeshOptions {
            angular_deviation: Some(q("1/12")),
            ..options
        };
        let (controlled, work) = catallax_numbers::with_operation_budget(20_000_000, || {
            mesh_body(&built.model, built.result, &angular, &mut decider())
        });
        let controlled = controlled.unwrap().value;
        assert!(!work.exhausted, "{work:?}");
        let controlled_band = controlled.faces.iter().find(|f| f.face == face).unwrap();
        assert!(controlled_band.max_chord_error <= angular.chord_tolerance);
        let limit = angular.angular_deviation.unwrap().to_f64_nearest();
        let rate = if (end > start) == backwards {
            -0.1
        } else {
            0.1
        };
        let facets = &controlled.triangles[controlled_band.triangles.clone()];
        for triangle in facets {
            let points = triangle.vertices.map(|i| controlled.positions[i]);
            let error = zero_end_facet_angle(points, rate);
            assert!(
                error <= limit + 1e-8,
                "facet deviation {error} at {points:?}"
            );
        }
        let [a, b, c] = facets[0].vertices.map(|i| controlled.positions[i]);
        assert!(zero_end_facet_angle([a, c, b], rate) > limit);
        let mut bytes = Vec::new();
        let report = catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            &mut decider(),
            &mut bytes,
        )
        .unwrap();
        assert!(report.marks.is_empty(), "{:?}", report.marks);
    }
}

fn zero_end_facet_angle(points: [[f64; 3]; 3], rate: f64) -> f64 {
    let [a, b, c] = points;
    let u: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let v: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
    let facet: [f64; 3] =
        std::array::from_fn(|i| u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]);
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for [x, y, z] in points {
        let radius = if rate > 0.0 {
            y * rate
        } else {
            (y - 20.0) * rate
        };
        if radius <= 1e-10 {
            continue;
        }
        let ray = (z - (10.0 - radius)).atan2(x - (20.0 - radius));
        lo = lo.min(ray);
        hi = hi.max(ray);
    }
    assert!(lo.is_finite() && hi.is_finite());
    // The limiting apex normals are the normals on the facet's sector of
    // generators. Their direction is constant along each generator.
    let norm = |a: [f64; 3]| a.iter().map(|x| x * x).sum::<f64>().sqrt();
    [lo, lo.midpoint(hi), hi]
        .into_iter()
        .map(|ray| {
            let (z, x) = ray.sin_cos();
            let carrier = [x, rate * (x + z - 1.0), z];
            let dot = facet
                .into_iter()
                .zip(carrier)
                .map(|(a, b)| a * b)
                .sum::<f64>();
            (dot / (norm(facet) * norm(carrier)))
                .clamp(-1.0, 1.0)
                .acos()
        })
        .fold(0.0, f64::max)
}

#[test]
fn acute_planar_contact_has_the_exact_nonquadrant_section_volume() {
    let side = |segment: &str| json!({"step":"b","role":{"side":{"segment":segment}}});
    let doc = json!({"format":"catallax-recipe/5","name":"acute linear law","result":"round","steps":[
        {"id":"s","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"loops":[[
            {"kind":"line","id":"base","to":["20","0"]},
            {"kind":"line","id":"diagonal","to":["0","20"]},
            {"kind":"line","id":"west","to":["0","0"]}]]},
        {"id":"b","op":"extrude","profile":"s","distance":"20"},
        {"id":"round","op":"fillet_variable","body":"b","edges":[{
            "edge":{"between":[side("base"),side("diagonal")]},
            "from":{"faces":[{"step":"b","role":"start"},side("base"),side("diagonal")]},
            "radius":{"kind":"linear","start":"1","end":"2"}}]}]});
    let built = build(&Recipe::parse(&doc.to_string()).unwrap());
    let expected = b(4000)
        - quotient(&b(140), &b(3))
            * (b(1) + b(2).sqrt().unwrap() - quotient(&(b(3) * Ball::pi(192)), &b(8)));
    let actual = catallax_measure::volume(
        &built.model,
        built.result,
        &Accuracy {
            relative: Rational::zero(),
            absolute: q("1e-8"),
        },
        &mut decider(),
    )
    .unwrap();
    assert!(actual.marks.is_empty());
    encloses(&actual.value, &expected);
}

#[test]
fn disjoint_linear_and_constant_laws_share_one_checked_construction() {
    for (start, end, other) in [(1, 2, 1), (1, 1, 2)] {
        let mut doc = serde_json::to_value(recipe(start, end, false)).unwrap();
        let side = |name: &str| json!({"step":"b","role":{"side":{"segment":name}}});
        let bottom = json!({"step":"b","role":"start"});
        doc["steps"][1]["edges"]
            .as_array_mut()
            .unwrap()
            .push(json!({
                "edge":{"between":[bottom,side("x_min")]},
                "from":{"faces":[bottom,side("x_min"),side("y_min")]},
                "radius":{"kind":"linear","start":other.to_string(),"end":other.to_string()}
            }));
        let mut built = build(&Recipe::parse(&doc.to_string()).unwrap());
        let coefficient = &b(1) - &(quotient(&Ball::pi(192), &b(4)));
        let average_square =
            &(quotient(&b(start * start + start * end + end * end), &b(3))) + &b(other * other);
        let expected = &b(4000) - &product([&b(20), &average_square, &coefficient]);
        let volume = catallax_measure::volume(
            &built.model,
            built.result,
            &Accuracy {
                relative: Rational::zero(),
                absolute: q("1e-8"),
            },
            &mut decider(),
        )
        .unwrap();
        assert!(volume.marks.is_empty());
        encloses(&volume.value, &expected);
        for (point, want) in [
            (["0.1", "5", "0.1"], Containment::Outside),
            (["1", "5", "1"], Containment::Inside),
        ] {
            let [x, y, z] = point.map(q);
            let got = classify_point(
                &mut built.model,
                built.result,
                &RPoint3::new(x, y, z),
                &mut decider(),
            );
            assert!(
                matches!(got,Outcome::Proven(found) if found == want),
                "{got:?}"
            );
        }
    }
}

#[test]
fn two_spellings_of_one_edge_refuse_as_conflicting_laws() {
    let mut doc = serde_json::to_value(recipe(1, 2, false)).unwrap();
    let side = |name: &str| json!({"step":"b","role":{"side":{"segment":name}}});
    let top = json!({"step":"b","role":"end"});
    doc["steps"][1]["edges"]
        .as_array_mut()
        .unwrap()
        .push(json!({
            "edge":{"between":[side("x_max"),top]},
            "from":{"faces":[top,side("x_max"),side("y_min")]},
            "radius":{"kind":"linear","start":"3","end":"5"}
        }));
    let recipe = Recipe::parse(&doc.to_string()).unwrap();
    let outcome = evaluate_incremental_outcome(&recipe, None, &Default::default(), &mut decider());
    let Err(catallax_features::BuildError::Geometry { refusal, .. }) = outcome else {
        panic!("two laws on one edge must refuse");
    };
    assert_eq!(refusal.code, "fillet.conflicting-radius-laws");
}

#[test]
fn shared_endpoint_laws_reject_conflicting_values_before_corner_construction() {
    let mut doc = serde_json::to_value(recipe(1, 2, false)).unwrap();
    let side = |name: &str| json!({"step":"b","role":{"side":{"segment":name}}});
    let top = json!({"step":"b","role":"end"});
    doc["steps"][1]["edges"]
        .as_array_mut()
        .unwrap()
        .push(json!({
            "edge":{"between":[top,side("y_min")]},
            "from":{"faces":[top,side("x_max"),side("y_min")]},
            "radius":{"kind":"linear","start":"3","end":"4"}
        }));
    let recipe = Recipe::parse(&doc.to_string()).unwrap();
    let error = evaluate(&recipe, &mut decider()).unwrap_err();
    let catallax_features::BuildError::Geometry { refusal, .. } = error else {
        panic!("{error:?}");
    };
    assert_eq!(refusal.code, "fillet.incompatible-radius-laws");
}

#[test]
fn rotated_and_reflected_zero_end_copies_keep_volume_membership_and_band_orientation() {
    use catallax_shapes::{Isometry, Pose, RVector3, Rotation};
    let pose = Pose::from_rational(
        Rotation::from_quaternion(q("1"), q("2"), q("3"), q("4")).unwrap(),
        RVector3::new(q("1000"), q("-500"), q("10")),
    );
    let maps = [
        Isometry::from(&pose),
        Isometry::reflection(&RPoint3::origin(), &RVector3::new(q("1"), q("2"), q("3"))).unwrap(),
    ];
    let mut built = build(&recipe(0, 2, false));
    let (expected, _, _) = oracle(0, 2);
    for map in maps {
        let copy =
            catallax_topology::transformed_body(&mut built.model, built.result, &map, Clone::clone);
        assert!(built.model.check(copy).is_empty());
        assert!(LinearFilletBand::in_body(&built.model, copy, &mut decider()).unwrap());
        let measured = catallax_measure::volume(
            &built.model,
            copy,
            &Accuracy {
                relative: Rational::zero(),
                absolute: q("1e-8"),
            },
            &mut decider(),
        )
        .unwrap();
        assert!(measured.marks.is_empty());
        encloses(&measured.value, &expected);
        for (p, want) in [
            (["19.87", "5", "9.87"], Containment::Outside),
            (["19.8", "5", "9.8"], Containment::Inside),
        ] {
            let [x, y, z] = p.map(q);
            let point = map.apply_rational_point(&RPoint3::new(x, y, z)).unwrap();
            let found = classify_point(&mut built.model, copy, &point, &mut decider());
            assert!(
                matches!(found,Outcome::Proven(value) if value == want),
                "{found:?}"
            );
        }
    }
}

#[test]
fn constant_linear_law_keeps_consumed_face_history_at_the_face_limit() {
    let recipe = recipe(10, 10, false);
    let built = build(&recipe);
    let source: catallax_recipe::Origin = serde_json::from_value(json!({
        "step":"b","role":{"side":{"segment":"x_max"}}
    }))
    .unwrap();
    assert!(
        built.consumed.iter().any(|record| {
            record.step == recipe.result
                && record.source.contains(&source)
                && record.by.iter().any(|origin| {
                    origin.step == recipe.result
                        && matches!(&origin.role, catallax_recipe::Role::Blend { .. })
                })
        }),
        "consumed source face lost its replacement history"
    );
    assert!(
        built
            .model
            .faces_of_body(built.result)
            .iter()
            .all(|face| { !built.model.face_origins(*face).contains(&source) }),
        "removed source origin became selectable on a replacement"
    );
    let expected = &b(2000) + &(&b(500) * &Ball::pi(192));
    let actual = catallax_measure::volume(
        &built.model,
        built.result,
        &Accuracy {
            relative: Rational::zero(),
            absolute: q("1e-7"),
        },
        &mut decider(),
    )
    .unwrap();
    assert!(actual.marks.is_empty());
    encloses(&actual.value, &expected);
}

/// A quarter cylinder of radius 10 and height 10 about the z axis, its top
/// arc rounded from 1 mm at (10, 0, 10) to 2 mm at (0, 10, 10). Each section
/// lies in the arc's normal plane, the meridian plane at its angle.
fn quarter_cylinder_round() -> Recipe {
    let top = json!({"step":"q","role":"end"});
    let side = |name: &str| json!({"step":"q","role":{"side":{"segment":name}}});
    Recipe::parse(
        &json!({"format":"catallax-recipe/5","name":"variable arc","result":"round","steps":[
            {"id":"profile","op":"sketch",
             "plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
             "loops":[[
                {"kind":"line","id":"x-side","to":["10","0"]},
                {"kind":"arc","id":"arc","centre":["0","0"],"to":["0","10"],"turn":"ccw"},
                {"kind":"line","id":"y-side","to":["0","0"]}]]},
            {"id":"q","op":"extrude","profile":"profile","distance":"10"},
            {"id":"round","op":"fillet_variable","body":"q","edges":[{
                "edge":{"between":[top, side("arc")]},
                "from":{"faces":[top, side("arc"), side("x-side")]},
                "radius":{"kind":"linear","start":"1","end":"2"}}]}]
        })
        .to_string(),
    )
    .unwrap()
}

#[test]
fn a_linear_law_on_a_circular_edge_follows_its_contact_sections() {
    let recipe = quarter_cylinder_round();
    let (outcome, work) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(&recipe, None, &Default::default(), &mut decider())
    });
    println!("variable arc build work {}", work.used);
    assert!(!work.exhausted, "{work:?}");
    // The law is linear in arc length, so the centre line mixes the angle
    // with its cosine: no rational carrier holds it, and the band is fitted.
    let EvaluationOutcome::Model(result) = outcome.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    let body = BodyEdit::of(result.model().unwrap(), result.body().unwrap()).unwrap();
    assert_eq!(body.faces().len(), 6);
    let made = |face: &usize| {
        let mut origins = body.origins(*face).iter();
        origins.any(|o| o.step.as_str() == "round" && matches!(o.role, Role::Blend { .. }))
    };
    let blends: Vec<_> = (0..body.faces().len()).filter(made).collect();
    let [blend] = blends[..] else {
        panic!("one blend face, found {}", blends.len());
    };
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) = body.surface(blend) else {
        panic!("the band is a fitted spline");
    };
    // At angle t from the x axis the law gives r = 1 + 2 t / pi. The ball's
    // centre is r from the top and from the wall in the meridian plane, and
    // the section is the quarter circle of radius r about it towards the edge.
    let mut dec = decider();
    let mut checked = 0;
    for chart in atlas.charts() {
        let domain = chart.patch().domain();
        let at = |axis: usize, i: i64| {
            let share = Rational::from_ratio(i, 8).unwrap();
            &domain[axis][0] + &(&(&domain[axis][1] - &domain[axis][0]) * &share)
        };
        for i in 0..=8 {
            for j in 0..=8 {
                let uv = [at(0, i), at(1, j)].map(catallax_numbers::Real::from_rational);
                let p = chart.patch().point_at(&uv, &mut dec).unwrap();
                let [x, y, z] = [&p.x, &p.y, &p.z]
                    .map(|v| dec.enclose_at(v, 128).unwrap().mid().to_f64_nearest());
                // The fitted carrier runs on past the end walls; the law is
                // stated over the edge.
                if x < 1e-6 || y < 1e-6 {
                    continue;
                }
                let angle = y.atan2(x);
                let r = 1.0 + 2.0 * angle / std::f64::consts::PI;
                let centre = 10.0 - r;
                let rho = x.hypot(y);
                let reach = (rho - centre).hypot(z - centre);
                assert!(
                    (reach - r).abs() <= 1e-6,
                    "({x}, {y}, {z}) is {reach} from its centre, not {r}"
                );
                assert!(
                    rho >= centre - 1e-6 && z >= centre - 1e-6,
                    "({x}, {y}, {z}) leaves its quarter"
                );
                checked += 1;
            }
        }
    }
    assert!(checked >= 40, "only {checked} section points checked");
    // The band's boundary: a rail on the top at the contact r from the
    // wall, a rail on the wall r below the top, and the end sections in the
    // two end planes, at radius 1 where the law starts and 2 where it ends.
    let mut kinds = Vec::new();
    for own in body.uses(blend).unwrap().iter().flatten() {
        let [from, to] = body.parameters(own.edge);
        let mut seen = [true; 4];
        for i in 0..=16 {
            let share = Rational::from_ratio(i, 16).unwrap();
            let t = from + &(&(to - from) * &share);
            let [x, y, z] = match body.curve(own.edge) {
                catallax_shapes::Curve::BSpline(curve) => curve
                    .evaluate_box([&t, &t], 128, &dec)
                    .unwrap()
                    .map(|v| v.mid().to_f64_nearest()),
                other => panic!("band edge curve {other:?}"),
            };
            let angle = y.atan2(x).clamp(0.0, std::f64::consts::FRAC_PI_2);
            let r = 1.0 + 2.0 * angle / std::f64::consts::PI;
            let rho = x.hypot(y);
            seen[0] &= (z - 10.0).abs() <= 1e-6 && (rho - (10.0 - r)).abs() <= 1e-6;
            seen[1] &= (rho - 10.0).abs() <= 1e-6 && (z - (10.0 - r)).abs() <= 1e-6;
            seen[2] &= y.abs() <= 1e-6 && ((x - 9.0).hypot(z - 9.0) - 1.0).abs() <= 1e-6;
            seen[3] &= x.abs() <= 1e-6 && ((y - 8.0).hypot(z - 8.0) - 2.0).abs() <= 1e-6;
        }
        let [kind] = seen
            .iter()
            .enumerate()
            .filter(|(_, s)| **s)
            .map(|(k, _)| k)
            .collect::<Vec<_>>()[..]
        else {
            panic!(
                "band edge {} is no rail or end section: {seen:?}",
                body.edge_key(own.edge)
            );
        };
        kinds.push(kind);
    }
    kinds.sort_unstable();
    assert_eq!(kinds, [0, 1, 2, 3]);
}

/// The volume of the body that a recipe builds within a tolerance.
fn within_volume(steps: &[serde_json::Value]) -> f64 {
    let last = steps.last().unwrap()["id"].clone();
    let text =
        json!({"format":catallax_recipe::FORMAT_V6,"name":"two walls","steps":steps,"result":last});
    let recipe = Recipe::parse(&text.to_string()).unwrap();
    let built = catallax_features::evaluate_outcome_with_opened(
        &recipe,
        None,
        &Default::default(),
        &Default::default(),
        &mut decider(),
    );
    let EvaluationOutcome::Model(made) = built.unwrap();
    let dec = &mut decider();
    match made.opened() {
        Some(part) => {
            catallax_import::tolerant::edit::weigh_opened(part, 0, 1e-9, dec)
                .unwrap()
                .0
                .volume
                .value
        }
        None => {
            catallax_measure::weigh::weigh_body(
                made.model().unwrap(),
                made.body().unwrap(),
                1e-9,
                dec,
            )
            .unwrap()
            .volume
            .value
        }
    }
}

// The top edge of a boss runs into a wall of two leaning faces that meet at its end,
// so a strip of a changing radius has a curve with each, over a part of its width.
#[test]
fn a_changing_round_ends_on_a_wall_of_two_faces() {
    let pose = |low: [&str; 3]| json!({"rotation":["1","0","0","0"],"translation":low});
    let block = |id: &str, size: [&str; 3], low: [&str; 3]| json!({"id":id,"op":"block","size":size,"pose":pose(low)});
    let plan = |id: &str, left: &str, right: &str| {
        json!({"id":id,"op":"sketch","plane":pose(["0","0","5"]),"loops":[[
            {"kind":"line","id":"a","to":["12",right]},{"kind":"line","id":"b","to":["12","25"]},
            {"kind":"line","id":"c","to":["0","25"]},{"kind":"line","id":"d","to":["0",left]}]]})
    };
    let lean = |id: &str, profile: &str, by: &str| json!({"id":id,"op":"extrude","profile":profile,"distance":"11","direction":["0",by,"1"]});
    let join = |id: &str, a: &str, b: &str| json!({"id":id,"op":"boolean","kind":"union","target":a,"tool":b});
    let mut steps = vec![
        block("base", ["12", "25", "5"], ["0", "0", "0"]),
        block("boss", ["8", "19", "5"], ["2", "0", "5"]),
        plan("p", "37/2", "173/10"),
        lean("w", "p", "1/10"),
        plan("q", "35/2", "187/10"),
        lean("v", "q", "-1/10"),
        join("u1", "base", "boss"),
        join("u2", "u1", "w"),
        join("u3", "u2", "v"),
    ];
    let sharp = within_volume(&steps);
    let top = json!({"step":"boss","role":"end"});
    let side = |name: &str| json!({"step":"boss","role":{"side":{"segment":name}}});
    // The section of the strip is the square less its quarter disk, over 18 mm of
    // edge: (1 - pi/4) * 18 * (1 + 2 + 4) / 3. The leaning walls take a little less.
    let integral = (1.0 - std::f64::consts::FRAC_PI_4) * 42.0;
    for (start, end) in [("1", "2"), ("2", "1")] {
        steps.push(
            json!({"id":"x","op":"fillet_variable","body":"u3","edges":[{
            "edge":{"between":[top,side("x_max")]},
            "from":{"faces":[top,side("x_max"),side("y_min")]},
            "radius":{"kind":"linear","start":start,"end":end}}]}),
        );
        let removed = sharp - within_volume(&steps);
        assert!(
            removed > integral - 0.08 && removed < integral + 0.005,
            "{start} to {end}: {removed} against {integral}"
        );
        steps.pop();
    }
}
