//! Complete patch-plane search, exact branch queries and candidate tubes.
use catallax_intersect::{
    Component, Contact, CurveForm, Cyclic, SurfacePair, curve_form, curve_is_closed, cyclic_order,
    intersect_surfaces, on_curve, order_on_curve, tangent_at,
};
use catallax_numbers::{Decider, Outcome, Rational, Real, StrictOrder, with_operation_budget};
use catallax_shapes::{
    BSplineSurface, Curve, GeomStore, Plane, Point3, PointDef, RationalPatch, SectionSurface,
    Surface, Vector3,
};

#[allow(dead_code)]
mod patch_fixtures;
use patch_fixtures::{candidates, equal, height_patch, loft_like, p, r};

#[allow(dead_code)]
#[path = "../examples/tangent_touch/fixtures.rs"]
mod contact_fixtures;

#[test]
fn algebraic_patch_plane_sections_keep_their_exact_curves() {
    let root = Real::from_i64(2).sqrt();
    let half = Real::from(r("1/2"));
    let int = Real::from_i64;
    for (case, oblique, quartic) in [
        ("quadratic iso", false, false),
        ("quadratic graph", true, false),
        ("quartic graph", true, true),
    ] {
        let mut dec = Decider::default();
        let basis = [(-1, 1), (0, -1), (1, 1)];
        let controls = basis
            .into_iter()
            .flat_map(|(x, xx)| {
                basis.map(|(y, yy)| {
                    Point3::new(
                        int(x),
                        int(y),
                        &root * &int(if quartic { xx * yy } else { xx }),
                    )
                })
            })
            .collect();
        let knots = vec![r("-1"), r("-1"), r("-1"), r("1"), r("1"), r("1")];
        let surface = BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            controls,
            vec![Real::one(); 9],
            &mut dec,
        )
        .unwrap();
        let patch = RationalPatch::new(surface, &mut dec).unwrap();
        let plane = Plane {
            origin: Point3::new(half.clone(), int(0), int(0)),
            normal: Vector3::new(int(1), int(i64::from(oblique)), int(0)),
            ref_dir: Vector3::new(int(0), int(0), int(1)),
        };
        let mut geom = GeomStore::new();
        let plane = geom.add_surface(Surface::Plane(plane));
        let patch = geom.add_surface(Surface::BSpline(patch.into()));
        let answer = intersect_surfaces(&mut geom, plane, patch, &mut dec)
            .unwrap_or_else(|error| panic!("{case}: {error:?}"));
        assert!(answer.is_exact(), "{case}");
        let SurfacePair::Meets(components) = answer.value else {
            panic!("{case}: expected an intersection");
        };
        let [Component::Curve { curve, .. }] = components.as_slice() else {
            panic!("{case}: expected one curve");
        };
        let CurveForm::BSpline(curve) = curve_form(&geom, *curve, &mut dec).unwrap() else {
            panic!("{case}: expected an exact spline");
        };

        let ys = if oblique {
            ["-1/2", "1/4", "1"]
        } else {
            ["-1", "0", "1"]
        };
        let expected = ys.map(|y| {
            let y = Real::from(r(y));
            let x = if oblique { &half - &y } else { half.clone() };
            let z = &root * &x.square();
            let z = if quartic { &z * &y.square() } else { z };
            Point3::new(x, y, z)
        });
        let mut actual =
            ["0", "1/2", "1"].map(|t| curve.point_at(&Real::from(r(t)), &mut dec).unwrap());
        if !dec.sign(&(&actual[0].y - &expected[0].y)).is_coincident() {
            actual.reverse();
        }
        for (actual, expected) in actual.iter().zip(&expected) {
            equal(actual, expected, &mut dec);
        }
    }
}

#[test]
fn isolated_interior_and_border_contacts_survive_exact_transforms() {
    for (case, parameters) in [
        ("bowl", ["0", "0"]),
        ("boundary", ["1", "0"]),
        ("hill", ["3/2", "3/2"]),
    ] {
        for copy in contact_fixtures::COPIES {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                let (patch, plane) = contact_fixtures::build(case, copy, &mut dec).unwrap();
                let expected = patch
                    .point_at(&parameters.map(|value| r(value).into()), &mut dec)
                    .unwrap();
                let section = patch
                    .sections(&SectionSurface::Plane(plane), &mut dec)
                    .unwrap();
                assert!(section.branches().is_empty(), "{case} {copy}");
                assert!(section.curves().next().is_none(), "{case} {copy}");
                assert_eq!(section.points().len(), 1, "{case} {copy}");
                equal(&section.points()[0], &expected, &mut dec);
            });
            assert!(!work.exhausted, "{case} {copy}: {} units", work.used);
        }
    }
}

fn cutting_plane(case: &str) -> Plane {
    if case == "loft" {
        return Plane {
            origin: p("5/2", "0", "0"),
            normal: Vector3::new(Real::one(), Real::one(), Real::one()),
            ref_dir: Vector3::new(Real::one(), Real::from_i64(-1), Real::zero()),
        };
    }
    let height = match case {
        "wavy" => r("7/20"),
        "hill" => r("3/10"),
        "tiny" => r("225/256") - r("1/1000000"),
        "tangent" => r("225/256"),
        _ => r("225/256") + r("1/1000000"),
    };
    Plane {
        origin: Point3::new(Real::zero(), Real::zero(), height.into()),
        normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
        ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
    }
}
fn patch(case: &str, dec: &mut Decider) -> RationalPatch {
    if case == "loft" {
        loft_like(dec)
    } else {
        height_patch(case != "wavy", dec)
    }
}
#[test]
fn complete_search_finds_every_open_arc_loop_and_tangent_contact() {
    for (case, branches, arcs, empty, depth) in [
        ("loft", 1, 2, 0, 1),
        ("wavy", 2, 6, 4, 1),
        ("hill", 1, 10, 15, 2),
        ("tiny", 1, 12, 76, 21),
        ("tangent", 0, 0, 0, 0),
        ("above", 0, 0, 12, 2),
    ] {
        let (result, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let patch = patch(case, &mut dec);
            let result = patch.sections(&SectionSurface::Plane(cutting_plane(case)), &mut dec);
            if let Ok(section) = &result
                && case == "loft"
            {
                let [a, b] = section.branches()[0].endpoints();
                let ends = [p("0", "0", "5/2"), p("2", "0", "1/2")];
                if a.x.rational_ref() == Some(&r("0")) {
                    equal(&a, &ends[0], &mut dec);
                    equal(&b, &ends[1], &mut dec);
                } else {
                    equal(&b, &ends[0], &mut dec);
                    equal(&a, &ends[1], &mut dec);
                }
            }
            result
        });
        assert!(!work.exhausted, "{case}: {} units", work.used);
        if case == "tangent" {
            let section = result.unwrap();
            assert!(section.branches().is_empty());
            assert!(section.curves().next().is_none());
            assert_eq!(section.points().len(), 1);
            equal(
                &section.points()[0],
                &p("5/2", "5/2", "225/256"),
                &mut Decider::default(),
            );
            assert!(section.search().unwrap().contact_cells > 0);
            println!("WORK {case}: {} units; one isolated contact", work.used);
            continue;
        }
        let section = result.unwrap();
        let search = section.search().unwrap();
        assert_eq!(section.branches().len(), branches);
        assert_eq!(
            (search.arc_cells, search.empty_cells, search.depth),
            (arcs, empty, depth)
        );
        for b in section.branches() {
            assert_eq!(b.is_closed(), case == "hill" || case == "tiny");
        }
        println!(
            "WORK {case}: {} operation units, {} decision units; {branches} branches, {arcs} arc and {empty} empty cells, depth {depth}",
            work.used, search.work
        );
    }
}

#[test]
fn intersection_pair_returns_exact_branches_and_answers_parameter_queries() {
    for case in ["loft", "wavy", "hill", "tiny", "above", "tangent"] {
        for swap in [false, true] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                let patch = patch(case, &mut dec);
                let plane = cutting_plane(case);
                let mut geom = GeomStore::new();
                let a = geom.add_surface(Surface::Plane(plane.clone()));
                let b = geom.add_surface(Surface::BSpline(patch.into()));
                let result = if swap {
                    intersect_surfaces(&mut geom, b, a, &mut dec)
                } else {
                    intersect_surfaces(&mut geom, a, b, &mut dec)
                };
                let answer = result.unwrap();
                assert!(answer.is_exact());
                if case == "above" {
                    assert_eq!(answer.value, SurfacePair::Disjoint);
                    return;
                }
                let SurfacePair::Meets(components) = answer.value else {
                    panic!("expected exact branch components")
                };
                if case == "tangent" {
                    assert_eq!(components.len(), 1);
                    let Component::Point { point } = components[0] else {
                        panic!("expected the isolated hilltop contact")
                    };
                    equal(&geom.position(point), &p("5/2", "5/2", "225/256"), &mut dec);
                    return;
                }
                assert_eq!(components.len(), if case == "wavy" { 2 } else { 1 });
                for component in components {
                    let Component::Curve {
                        curve,
                        contact,
                        singular,
                    } = component
                    else {
                        panic!("expected curve")
                    };
                    assert_eq!(contact, Contact::Crossing);
                    assert!(singular.is_empty());
                    let Curve::PatchSection(branch) = geom.curve(curve) else {
                        panic!("candidate must not replace the exact branch")
                    };
                    let branch = branch.clone();
                    assert_eq!(branch.follows_surface_first(&mut dec).unwrap(), !swap);
                    assert!(matches!(
                        curve_form(&geom, curve, &mut dec).unwrap(),
                        CurveForm::PatchSection(_)
                    ));
                    assert_eq!(
                        curve_is_closed(&geom, curve, &mut dec).unwrap(),
                        branch.is_closed()
                    );
                    let [start, end] = branch.endpoints();
                    let p = geom.add_point(PointDef::Explicit(start.clone()));
                    let q = geom.add_point(PointDef::Explicit(end));
                    assert!(on_curve(&geom, curve, p, &mut dec).is_coincident());
                    let raw =
                        geom.add_curve(Curve::Intersection(catallax_shapes::IntersectionCurve {
                            surfaces: [a, b],
                            witness: p,
                        }));
                    assert_eq!(
                        curve_form(&geom, raw, &mut dec).unwrap_err().code,
                        "intersect.patch-plane-selector"
                    );
                    let outside = branch.charts()[0]
                        .point_at(&[Real::zero(), Real::zero()], &mut dec)
                        .unwrap();
                    let outside = geom.add_point(PointDef::Explicit(outside));
                    assert!(matches!(
                        on_curve(&geom, curve, outside, &mut dec),
                        Outcome::Proven(_)
                    ));
                    if !branch.is_closed() {
                        assert!(matches!(
                            order_on_curve(&geom, curve, p, q, &mut dec),
                            Outcome::Proven(StrictOrder::Less)
                        ));
                        assert!(matches!(
                            order_on_curve(&geom, curve, q, p, &mut dec),
                            Outcome::Proven(StrictOrder::Greater)
                        ));
                        assert!(order_on_curve(&geom, curve, p, p, &mut dec).is_coincident());
                    } else {
                        let ids = branch
                            .witnesses()
                            .take(3)
                            .map(|p| geom.add_point(PointDef::Explicit(p)))
                            .collect::<Vec<_>>();
                        assert_eq!(ids.len(), 3);
                        assert!(matches!(
                            cyclic_order(&geom, curve, [ids[0], ids[1], ids[2]], &mut dec),
                            Outcome::Proven(Cyclic::Forward)
                        ));
                        assert!(matches!(
                            cyclic_order(&geom, curve, [ids[0], ids[2], ids[1]], &mut dec),
                            Outcome::Proven(Cyclic::Backward)
                        ));
                    }
                    let tangents = tangent_at(&geom, curve, p, &mut dec).unwrap();
                    for tangent in tangents {
                        assert!(dec.sign(&tangent.dot(&plane.normal)).is_coincident());
                        assert!(matches!(
                            dec.sign(&tangent.norm_squared()),
                            Outcome::Proven(_)
                        ));
                    }
                }
            });
            assert!(!work.exhausted, "{case} swap={swap}: {} units", work.used);
            println!("WORK pair {case} swap={swap}: {} units", work.used);
        }
    }
}

#[test]
fn oracle_tubes_respect_the_target_cap_end_caps_and_work_allowance() {
    let tight = candidates(include_str!("fixtures/patch-plane/lofttight.txt"))
        .pop()
        .unwrap();
    let default = candidates(include_str!("fixtures/patch-plane/loft.txt"))
        .pop()
        .unwrap();
    assert_eq!(tight.pieces.len(), 21);
    assert_eq!(default.pieces.len(), 9);
    assert!(candidates(include_str!("fixtures/patch-plane/tiny.txt")).is_empty());
    assert!(candidates(include_str!("fixtures/patch-plane/tangent.txt")).is_empty());
    for name in ["tight", "default", "shifted", "short"] {
        let mut candidate = if name == "default" {
            default.clone()
        } else {
            tight.clone()
        };
        if name == "shifted" {
            for piece in &mut candidate.pieces {
                for p in piece {
                    p[1] = &p[1] + &r("1/1000");
                }
            }
        }
        if name == "short" {
            candidate.pieces[0][0][0] = r("999/1000");
        }
        let (result, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let patch = loft_like(&mut dec);
            let section = patch
                .sections(&SectionSurface::Plane(cutting_plane("loft")), &mut dec)
                .unwrap();
            section.branches()[0].certify_candidate(&candidate, &mut dec)
        });
        println!(
            "WORK tube {name}: {} operation units, exhausted={}",
            work.used, work.exhausted
        );
        assert!(
            !work.exhausted,
            "the first M10 tube exceeded the unchanged 20M allowance"
        );
        if name == "tight" {
            let proof = result.unwrap();
            assert!(proof.bound_mm() <= &r("1/10000"));
            assert_eq!(proof.cap_mm(), &r("1/1000"));
            assert!(proof.transverse_slope_lower() > &Rational::zero());
            assert_eq!(proof.candidate().pieces.len(), 21);
            assert!(!proof.definition().is_closed());
            assert!(matches!(
                proof.proof(),
                catallax_numbers::GeometricProof::Approximation { .. }
            ));
            println!(
                "BOUND tube tight: U={} mm, rho={}, speed={}, slope_lower={}, decision_work={}",
                proof.bound_mm(),
                proof.half_width(),
                proof.speed_bound(),
                proof.transverse_slope_lower(),
                proof.work()
            );
        } else {
            let refusal = result.unwrap_err();
            assert_eq!(
                refusal.code,
                if name == "short" {
                    "intersect.patch-plane-candidate-endpoint"
                } else {
                    "intersect.patch-plane-candidate-cap"
                }
            );
        }
    }
    let mut dec = Decider::default();
    let patch = loft_like(&mut dec);
    let section = patch
        .sections(&SectionSurface::Plane(cutting_plane("loft")), &mut dec)
        .unwrap();
    let (result, work) = with_operation_budget(100, || {
        section.branches()[0].certify_candidate(&tight, &mut dec)
    });
    assert!(work.exhausted);
    assert!(result.is_err());
}

#[test]
fn same_exact_answers_with_one_two_and_four_workers() {
    let cases = ["loft", "wavy", "hill", "tiny", "tangent", "above"];
    let mut baseline = None;
    for workers in [1, 2, 4] {
        let mut rows = std::thread::scope(|scope| {
            let jobs = (0..workers)
                .map(|worker| {
                    scope.spawn(move || {
                        cases
                            .iter()
                            .enumerate()
                            .skip(worker)
                            .step_by(workers)
                            .map(|(index, &case)| {
                                let (answer, work) = with_operation_budget(20_000_000, || {
                                    let mut dec = Decider::default();
                                    let patch = patch(case, &mut dec);
                                    match patch.sections(
                                        &SectionSurface::Plane(cutting_plane(case)),
                                        &mut dec,
                                    ) {
                                        Err(error) => format!("{} {}", error.code, error.detail),
                                        Ok(section) => {
                                            let search = section.search().unwrap();
                                            let mut answer = format!(
                                                "{case} {} {} {}",
                                                search.arc_cells, search.empty_cells, search.depth
                                            );
                                            for branch in section.branches() {
                                                answer.push_str(&format!(
                                                    " closed={}",
                                                    branch.is_closed()
                                                ));
                                                for end in branch.endpoints() {
                                                    for coordinate in [&end.x, &end.y, &end.z] {
                                                        let b = dec
                                                            .enclose_budgeted_at(coordinate, 64)
                                                            .unwrap();
                                                        answer.push_str(&format!(
                                                            " [{},{}]",
                                                            b.lo(),
                                                            b.hi()
                                                        ));
                                                    }
                                                }
                                            }
                                            if case == "loft" {
                                                let candidate = candidates(include_str!(
                                                    "fixtures/patch-plane/lofttight.txt"
                                                ))
                                                .pop()
                                                .unwrap();
                                                let proof = section.branches()[0]
                                                    .certify_candidate(&candidate, &mut dec)
                                                    .unwrap();
                                                answer
                                                    .push_str(&format!(" U={}", proof.bound_mm()));
                                            }
                                            answer
                                        }
                                    }
                                });
                                assert!(
                                    !work.exhausted,
                                    "{case}, {workers} workers: {} units",
                                    work.used
                                );
                                (index, answer, work.used)
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect::<Vec<_>>();
            jobs.into_iter()
                .flat_map(|job| job.join().unwrap())
                .collect::<Vec<_>>()
        });
        rows.sort_by_key(|row| row.0);
        let answers = rows
            .iter()
            .map(|row| (row.1.clone(), row.2))
            .collect::<Vec<_>>();
        let units = rows
            .iter()
            .map(|row| (cases[row.0], row.2))
            .collect::<Vec<_>>();
        println!("WORK workers={workers}: {units:?}");
        if let Some(baseline) = &baseline {
            assert_eq!(&answers, baseline);
        } else {
            baseline = Some(answers);
        }
    }
}

#[test]
fn a_regular_line_and_a_separate_plane_contact_survive_in_both_orders() {
    use catallax_shapes::{BSplineSurface, RationalAtlas};
    for as_atlas in [false, true] {
        for swap in [false, true] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                // z = (u - 2/3) ((u - 1/4)^2 + (v - 1/2)^2).
                let heights = [
                    ["-5/24", "1/8", "-5/24"],
                    ["1/144", "25/144", "1/144"],
                    ["-1/6", "-1/6", "-1/6"],
                    ["13/48", "5/48", "13/48"],
                ];
                let mut controls = Vec::new();
                for (i, row) in heights.iter().enumerate() {
                    for (j, height) in row.iter().enumerate() {
                        controls.push(Point3::new(
                            Rational::from_ratio(i as i64, 3).unwrap().into(),
                            Rational::from_ratio(j as i64, 2).unwrap().into(),
                            r(height).into(),
                        ));
                    }
                }
                let patch = RationalPatch::new(
                    BSplineSurface::new(
                        [3, 2],
                        [
                            ["0", "0", "0", "0", "1", "1", "1", "1"].map(r).to_vec(),
                            ["0", "0", "0", "1", "1", "1"].map(r).to_vec(),
                        ],
                        [4, 3],
                        controls,
                        vec![Real::one(); 12],
                        &mut dec,
                    )
                    .unwrap(),
                    &mut dec,
                )
                .unwrap();
                let mut geom = GeomStore::new();
                let surface = if as_atlas {
                    let mut atlases =
                        RationalAtlas::partition(patch.carrier().clone(), [false; 2], &mut dec)
                            .unwrap();
                    assert_eq!(atlases.len(), 1);
                    Surface::BSpline(atlases.pop().unwrap().into())
                } else {
                    Surface::BSpline(patch.into())
                };
                let a = geom.add_surface(surface);
                let b = geom.add_surface(Surface::Plane(Plane {
                    origin: p("0", "0", "0"),
                    normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
                    ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
                }));
                let answer = if swap {
                    intersect_surfaces(&mut geom, b, a, &mut dec)
                } else {
                    intersect_surfaces(&mut geom, a, b, &mut dec)
                }
                .unwrap();
                assert!(answer.is_exact());
                let SurfacePair::Meets(components) = answer.value else {
                    panic!("expected one line and one isolated point");
                };
                assert_eq!(components.len(), 2);
                let mut curves = 0;
                let mut points = 0;
                for component in components {
                    match component {
                        Component::Point { point } => {
                            points += 1;
                            equal(&geom.position(point), &p("1/4", "1/2", "0"), &mut dec);
                        }
                        Component::Curve { curve, contact, .. } => {
                            curves += 1;
                            assert_eq!(contact, Contact::Crossing);
                            let witness = geom.add_point(PointDef::Explicit(p("2/3", "1/3", "0")));
                            assert!(on_curve(&geom, curve, witness, &mut dec).is_coincident());
                        }
                    }
                }
                assert_eq!((curves, points), (1, 1));
            });
            assert!(!work.exhausted, "swap={swap}: {work:?}");
        }
    }
}
