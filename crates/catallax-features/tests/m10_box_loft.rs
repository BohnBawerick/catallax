//! M10: a box against a smooth three-section loft. The loft's roof is one
//! periodic joined atlas face; box planes cut it into exact branches that
//! join across chart seams and meet the other box planes exactly.
use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{
    Plane, Point3, RPoint3, RationalAtlas, SectionHits, SectionSurface, SplineSupport, Surface,
    Vector3,
};
use serde_json::{Value, json};
use std::collections::BTreeSet;

/// A quadratic roof over the floor from (4,0) to (0,0), peaking at y = 2,
/// 3 and 2 at heights 0, 1 and 2.
fn loft_steps() -> Vec<Value> {
    let fixture: Value =
        serde_json::from_str(include_str!("fixtures/m10-smooth-loft.json")).unwrap();
    fixture["steps"].as_array().unwrap().clone()
}

fn scaled(value: &mut Value, scale: &Rational, offset: &Rational) {
    let original = Rational::parse(value.as_str().unwrap()).unwrap();
    *value = json!((&(&original * scale) + offset).to_string());
}

fn loft_pair(
    kind: &str,
    reverse: bool,
    scale: &Rational,
    offset: &[Rational; 3],
    gap: &Rational,
) -> Recipe {
    let mut steps = loft_steps();
    let mut other = loft_steps();
    for step in &mut other {
        step["id"] = json!(format!("other_{}", step["id"].as_str().unwrap()));
        if step["op"] == "sketch" {
            step["plane"]["translation"][0] = json!(gap.to_string());
        } else {
            for section in step["sections"].as_array_mut().unwrap() {
                section["profile"] =
                    json!(format!("other_{}", section["profile"].as_str().unwrap()));
            }
        }
    }
    steps.extend(other);
    for step in &mut steps {
        if step["op"] != "sketch" {
            continue;
        }
        for (value, offset) in step["plane"]["translation"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .zip(offset)
        {
            scaled(value, scale, offset);
        }
        for boundary in step["loops"].as_array_mut().unwrap() {
            for segment in boundary.as_array_mut().unwrap() {
                for coordinate in segment["to"].as_array_mut().unwrap() {
                    scaled(coordinate, scale, &Rational::zero());
                }
                if let Some(controls) = segment.get_mut("controls") {
                    for control in controls.as_array_mut().unwrap() {
                        for coordinate in control.as_array_mut().unwrap() {
                            scaled(coordinate, scale, &Rational::zero());
                        }
                    }
                }
            }
        }
    }
    let (target, tool) = if reverse {
        ("other_loft", "loft")
    } else {
        ("loft", "other_loft")
    };
    steps.push(json!({"id":"cut","op":"boolean","kind":kind,"target":target,"tool":tool}));
    recipe(steps, "cut")
}

#[test]
fn two_spline_lofts_keep_the_subtracted_material_and_finite_branch_ends() {
    use catallax_boolean::Containment::{Inside, Outside};
    for (kind, reverse, scale, offset, gap) in [
        ("subtract", false, "1", ["0", "0", "0"], "1"),
        ("subtract", true, "1", ["0", "0", "0"], "1"),
    ] {
        let ((), work) = with_operation_budget(20_000_000, || {
            let scale = Rational::parse(scale).unwrap();
            let offset = offset.map(|v| Rational::parse(v).unwrap());
            let gap = Rational::parse(gap).unwrap();
            let half_gap = gap.mul_pow2(-1);
            let mut dec = Decider::default();
            let source = loft_pair(kind, reverse, &scale, &offset, &gap);
            let mut built = catallax_features::evaluate(&source, &mut dec).unwrap();
            let body = built.model.body(built.result);
            assert_eq!(body.kind, catallax_topology::BodyKind::Solid);
            assert_eq!(body.lumps.len(), 1);
            assert!(built.model.check(built.result).is_empty());
            let left = (half_gap.clone(), half_gap.clone());
            let right = (&Rational::from_i64(4) + &half_gap, half_gap);
            let middle = (Rational::from_i64(2), Rational::from_ratio(1, 2).unwrap());
            let witnesses = match kind {
                "subtract" => vec![
                    (if reverse { right } else { left }, Inside),
                    (middle, Outside),
                ],
                "union" => vec![
                    (left, Inside),
                    (right, Inside),
                    (middle, Inside),
                    ((Rational::from_i64(-1), Rational::zero()), Outside),
                ],
                "intersect" => vec![(left, Outside), (right, Outside), (middle, Inside)],
                _ => unreachable!(),
            };
            for ((x, y), expected) in witnesses {
                let coordinates = [x, y, Rational::one()].each_ref().map(|v| v * &scale);
                let p = Point3::new(
                    Real::from(&coordinates[0] + &offset[0]),
                    Real::from(&coordinates[1] + &offset[1]),
                    Real::from(&coordinates[2] + &offset[2]),
                );
                assert!(
                    matches!(catallax_boolean::classify_point(&mut built.model,built.result,&p,&mut dec),catallax_numbers::Outcome::Proven(actual) if actual==expected),
                    "{kind} reverse={reverse} {p:?}"
                );
            }
        });
        assert!(
            !work.exhausted,
            "{kind} reverse={reverse} scale={scale} gap={gap}: {} work units",
            work.used
        );
        println!(
            "WORK pair {kind} reverse={reverse} scale={scale} gap={gap}: {}",
            work.used
        );
    }
}

fn recipe(steps: Vec<Value>, result: &str) -> Recipe {
    let value =
        json!({"format":"catallax-recipe/5","name":"m10 box loft","steps":steps,"result":result});
    Recipe::parse(&value.to_string()).unwrap()
}

fn roof(dec: &mut Decider) -> RationalAtlas {
    let built = catallax_features::evaluate(&recipe(loft_steps(), "loft"), dec).unwrap();
    let model = &built.model;
    let mut roofs = model
        .faces_of_body(built.result)
        .into_iter()
        .filter_map(
            |face| match model.geom().surface(model.face(face).surface) {
                Surface::BSpline(SplineSupport::RationalAtlas(atlas)) => Some(atlas.clone()),
                _ => None,
            },
        )
        .collect::<Vec<_>>();
    assert_eq!(roofs.len(), 1);
    roofs.pop().unwrap()
}

fn plane(axis: usize, at: &str) -> SectionSurface {
    let q = |s: &str| Real::from_rational(Rational::parse(s).unwrap());
    let mut origin = [q("0"), q("0"), q("0")];
    origin[axis] = q(at);
    let mut normal = [q("0"), q("0"), q("0")];
    normal[axis] = q("1");
    let mut reference = [q("0"), q("0"), q("0")];
    reference[(axis + 1) % 3] = q("1");
    let [ox, oy, oz] = origin;
    let [nx, ny, nz] = normal;
    let [rx, ry, rz] = reference;
    SectionSurface::Plane(Plane {
        origin: Point3::new(ox, oy, oz),
        normal: Vector3::new(nx, ny, nz),
        ref_dir: Vector3::new(rx, ry, rz),
    })
}

fn enclose(value: &Real, dec: &mut Decider) -> f64 {
    dec.enclose_budgeted_at(value, 64)
        .unwrap()
        .lo()
        .to_f64_nearest()
}

#[test]
fn finite_atlas_face_queries_exclude_off_carrier_points() {
    use catallax_boolean::face_contains;
    for height in ["1", "13/4"] {
        let ((), work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let mut built =
                catallax_features::evaluate(&recipe(loft_steps(), "loft"), &mut dec).unwrap();
            let point = Point3::new(
                Real::from_i64(2),
                Rational::parse(height).unwrap().into(),
                Real::one(),
            );
            let face = built
                .model
                .faces_of_body(built.result)
                .into_iter()
                .find(|face| {
                    matches!(
                        built.model.geom().surface(built.model.face(*face).surface),
                        Surface::BSpline(SplineSupport::RationalAtlas(_))
                    )
                })
                .unwrap();
            assert!(!face_contains(&mut built.model, face, &point, &mut dec).unwrap());
        });
        assert!(!work.exhausted, "{height}: {} units", work.used);
    }
}

#[test]
fn roof_branches_join_chart_seams_and_meet_the_other_box_planes() {
    // (cutting plane, third plane, meetings per branch)
    let cases = [
        ((1, "1"), (2, "1/2"), vec![1, 1]),
        ((1, "1"), (0, "1"), vec![0, 0]),
        ((1, "5/2"), (2, "1/2"), vec![2]),
        ((1, "5/2"), (0, "2"), vec![2]),
        ((2, "1/2"), (1, "1"), vec![2]),
        ((2, "1/2"), (0, "3"), vec![1]),
    ];
    for (cut, third, counts) in cases {
        let (points, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let atlas = roof(&mut dec);
            assert_eq!(atlas.charts().len(), 4);
            assert!(atlas.periodic_u());
            let section = atlas.sections(&plane(cut.0, cut.1), &mut dec).unwrap();
            let mut all = Vec::new();
            for branch in section.branches() {
                // The y = 5/2 cut is a closed loop over the ridge; the others
                // run between the floor edges or the end caps.
                assert_eq!(branch.is_closed(), cut == (1, "5/2"));
                let SectionHits::Points(points) = branch
                    .surface_hits(&plane(third.0, third.1), &mut dec)
                    .unwrap()
                else {
                    panic!("no box plane contains a roof branch")
                };
                let mut enclosed = Vec::new();
                for p in &points {
                    enclosed.push([
                        enclose(&p.x, &mut dec),
                        enclose(&p.y, &mut dec),
                        enclose(&p.z, &mut dec),
                    ]);
                }
                all.push(enclosed);
            }
            all
        });
        assert!(!work.exhausted, "{cut:?} {third:?}: {} units", work.used);
        println!(
            "WORK roof {cut:?} by {third:?}: {} units; {points:?}",
            work.used
        );
        assert_eq!(points.iter().map(Vec::len).collect::<Vec<_>>(), counts);
        let value =
            |(axis, at): (usize, &str)| (axis, Rational::parse(at).unwrap().to_f64_nearest());
        for p in points.iter().flatten() {
            for (axis, at) in [value(cut), value(third)] {
                assert!((p[axis] - at).abs() < 1e-15, "{p:?} off {axis}={at}");
            }
        }
    }
}

/// The Boolean of the loft with a box and its charged work.
fn boolean(kind: &str, case: &str) -> ((usize, usize, usize), u64) {
    let (size, at) = match case {
        // Crosses the roof's sides and ridge between the end caps.
        "side" => (["2", "10", "1"], ["1", "1", "1/2"]),
        // Takes the top off the ridge in one closed loop.
        _ => (["10", "10", "1"], ["-3", "5/2", "1/2"]),
    };
    let mut steps = loft_steps();
    steps.push(json!({"id":"box","op":"block","size":size,
        "pose":{"rotation":["1","0","0","0"],"translation":at}}));
    steps.push(json!({"id":"cut","op":"boolean","kind":kind,"target":"loft","tool":"box"}));
    let recipe = recipe(steps, "cut");
    let (result, work) = with_operation_budget(20_000_000, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    let mut built = result.unwrap_or_else(|error| panic!("{kind} {case} {work:?}: {error:?}"));
    assert!(!work.exhausted, "{kind} {case}: {work:?}");
    let body = built.model.body(built.result);
    assert_eq!(
        body.kind,
        catallax_topology::BodyKind::Solid,
        "{kind} {case}"
    );
    assert_eq!(body.lumps.len(), 1, "{kind} {case}: connected material");
    assert!(body.wires.is_empty(), "{kind} {case}: stray wires");
    let faults = built.model.check(built.result);
    assert!(faults.is_empty(), "{kind} {case}: {faults:?}");
    let faces = built.model.faces_of_body(built.result);
    let edges = built.model.edges_of_body(built.result);
    let vertices: BTreeSet<_> = edges
        .iter()
        .flat_map(|&id| {
            let edge = built.model.edge(id);
            [edge.start, edge.end].into_iter().flatten()
        })
        .collect();
    if case == "side" {
        let above_roof_in_box = RPoint3::new(2.into(), 5.into(), 1.into());
        let expected = if kind == "union" {
            catallax_boolean::Containment::Inside
        } else {
            catallax_boolean::Containment::Outside
        };
        let actual = catallax_boolean::classify_point(
            &mut built.model,
            built.result,
            &above_roof_in_box,
            &mut Decider::default(),
        );
        assert!(
            matches!(actual, catallax_numbers::Outcome::Proven(found) if found == expected),
            "{kind} {case} at {above_roof_in_box:?}: expected {expected:?}, got {actual:?}"
        );
    }
    ((faces.len(), edges.len(), vertices.len()), work.used)
}

// The top cut fits the 20M proof allowance since the P15 third batch: its
// sections are read through certified boxes. Main refused it there.
#[test]
fn box_loft_booleans_build_with_same_answers_on_every_worker_count() {
    let jobs = [
        ("subtract", "side", (9, 18, 12)),
        ("subtract", "top", (7, 12, 8)),
        ("union", "side", (9, 18, 12)),
        ("union", "top", (11, 24, 16)),
        ("intersect", "side", (6, 12, 8)),
        ("intersect", "top", (4, 6, 4)),
    ];
    let mut runs = Vec::new();
    for workers in [1, 2, 4] {
        let mut rows = std::thread::scope(|scope| {
            let handles = (0..workers)
                .map(|worker| {
                    let jobs = &jobs;
                    scope.spawn(move || {
                        jobs.iter()
                            .enumerate()
                            .skip(worker)
                            .step_by(workers)
                            .map(|(i, &(kind, case, _))| (i, boolean(kind, case)))
                            .collect::<Vec<_>>()
                    })
                })
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .flat_map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        rows.sort_by_key(|row| row.0);
        for (i, (answer, work)) in &rows {
            let (kind, case, _) = jobs[*i];
            println!("WORK boolean workers={workers} {kind} {case}: {work} units; {answer:?}");
        }
        let answers = rows.into_iter().map(|row| row.1).collect::<Vec<_>>();
        if let Some(baseline) = runs.first() {
            assert_eq!(&answers, baseline);
        }
        runs.push(answers);
    }
    // Check every worker count before a changed frozen cost can stop the run.
    for answers in &runs {
        for ((kind, case, expected), (answer, _)) in jobs.iter().zip(answers) {
            assert_eq!(answer, expected, "{kind} {case}");
        }
    }
}

#[test]
fn isolated_roof_contact_preserves_the_subtracted_solid() {
    for height in ["3", "3000001/1000000"] {
        for reverse in [false, true] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut steps = loft_steps();
                steps.push(json!({"id":"box","op":"block","size":["10","10","1"],
                    "pose":{"rotation":["1","0","0","0"],
                    "translation":["-3",height,"1/2"]}}));
                let (target, tool) = if reverse {
                    ("box", "loft")
                } else {
                    ("loft", "box")
                };
                let mut dec = Decider::default();
                let source =
                    catallax_features::evaluate(&recipe(steps.clone(), target), &mut dec).unwrap();
                steps.push(json!({"id":"cut","op":"boolean","kind":"subtract",
                    "target":target,"tool":tool}));
                let mut result =
                    catallax_features::evaluate(&recipe(steps, "cut"), &mut dec).unwrap();
                assert_eq!(
                    result.model.counts(result.result),
                    source.model.counts(source.result)
                );
                assert!(result.model.check(result.result).is_empty());
                assert_eq!(
                    result.model.body(result.result).kind,
                    catallax_topology::BodyKind::Solid
                );
                assert_eq!(result.model.body(result.result).lumps.len(), 1);
                for (y, inside) in [(1, !reverse), (4, reverse)] {
                    let expected = if inside {
                        catallax_boolean::Containment::Inside
                    } else {
                        catallax_boolean::Containment::Outside
                    };
                    let point = Point3::new(Real::from_i64(2), Real::from_i64(y), Real::one());
                    assert!(matches!(
                        catallax_boolean::classify_point(&mut result.model, result.result, &point, &mut dec),
                        catallax_numbers::Outcome::Proven(actual) if actual == expected
                    ));
                }
            });
            assert!(
                !work.exhausted,
                "height={height}, reverse={reverse}: {} units",
                work.used
            );
        }
    }
}

#[test]
fn through_all_cut_keeps_one_solid_with_two_openings() {
    let mut steps = loft_steps();
    steps.push(json!({"id":"hole","op":"sketch",
    "plane":{"rotation":["1","0","0","0"],"translation":["3/2","1/2","-1"]},
    "loops":[[
        {"kind":"line","id":"h0","to":["1","0"]},
        {"kind":"line","id":"h1","to":["1","1/2"]},
        {"kind":"line","id":"h2","to":["0","1/2"]},
        {"kind":"line","id":"h3","to":["0","0"]}
    ]]}));
    steps.push(json!({"id":"cut","op":"extrude_through","target":"loft","profile":"hole"}));
    let (built, work) = with_operation_budget(20_000_000, || {
        catallax_features::evaluate(&recipe(steps, "cut"), &mut Decider::default())
    });
    assert!(!work.exhausted, "{} units", work.used);
    let built = built.unwrap();
    assert_eq!(
        built.model.body(built.result).kind,
        catallax_topology::BodyKind::Solid
    );
    assert_eq!(built.model.body(built.result).lumps.len(), 1);
    assert!(built.model.check(built.result).is_empty());
    let openings = built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .filter(|face| {
            let face = built.model.face(*face);
            matches!(built.model.geom().surface(face.surface), Surface::Plane(_))
                && face.loops.len() == 2
        })
        .count();
    assert_eq!(
        openings, 2,
        "both end caps retain the through-hole boundary"
    );
    println!(
        "WORK through-cut: {} units; solid with two openings",
        work.used
    );
}
