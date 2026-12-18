//! Sections of a joined atlas face: chart-seam joins, branch identity and
//! meetings with a third analytic surface.
use catallax_intersect::{
    Component, Contact, Cyclic, SurfacePair, cyclic_order, intersect_surfaces, on_curve,
    same_curve, tangent_at,
};
use catallax_numbers::{Decider, Outcome, Rational, Real, with_operation_budget};
use catallax_shapes::{
    AtlasPairMeeting, BSplineSurface, Curve, GeomStore, Plane, Point3, PointDef, RationalAtlas,
    SectionHits, SectionSurface, Surface, Vector3,
};

#[allow(dead_code)]
mod patch_fixtures;
use patch_fixtures::{cutter, height_patch, r};

#[test]
fn finite_segment_crossings_follow_chart_and_traversal_orientation() {
    for split in [false, true] {
        for reverse in [false, true] {
            let mut dec = Decider::default();
            let mut rows = if split { vec![0, 1, 2] } else { vec![0, 2] };
            if reverse {
                rows.reverse();
            }
            let knots = if split {
                vec![0, 0, 1, 2, 2]
            } else {
                vec![0, 0, 2, 2]
            };
            let source = BSplineSurface::new(
                [1, 1],
                [
                    knots.into_iter().map(Rational::from_i64).collect(),
                    [0, 0, 2, 2].map(Rational::from_i64).to_vec(),
                ],
                [rows.len(), 2],
                rows.iter()
                    .flat_map(|&x| {
                        [0, 2].map(|y| {
                            Point3::new(Real::from_i64(x), Real::from_i64(y), Real::zero())
                        })
                    })
                    .collect(),
                vec![Real::one(); 2 * rows.len()],
                &mut dec,
            )
            .unwrap();
            let [atlas]: [RationalAtlas; 1] =
                RationalAtlas::partition(source, [false; 2], &mut dec)
                    .unwrap()
                    .try_into()
                    .unwrap();
            let at = |z| Point3::new(Real::one(), Real::one(), Real::from_i64(z));
            for (a, b, fraction) in [(-1, 3, 0.25_f64), (3, -1, 0.75)] {
                let hits = atlas.segment_crossings(&at(a), &at(b), &mut dec).unwrap();
                assert_eq!(hits.len(), 1);
                assert_eq!(hits[0].preimages.len(), 1 + usize::from(split));
                assert_eq!(
                    enclose(&hits[0].fraction, &mut dec).to_bits(),
                    fraction.to_bits()
                );
                assert_eq!(
                    enclose(&hits[0].normal.z, &mut dec).is_sign_negative(),
                    reverse
                );
            }
            assert!(
                atlas
                    .segment_crossings(&at(1), &at(2), &mut dec)
                    .unwrap()
                    .is_empty()
            );
            assert_eq!(
                atlas
                    .segment_crossings(&at(0), &at(1), &mut dec)
                    .unwrap_err()
                    .code,
                "intersect.atlas-incidence"
            );
            let (answer, work) =
                with_operation_budget(1, || atlas.segment_crossings(&at(-1), &at(3), &mut dec));
            assert!(work.exhausted);
            assert_eq!(answer.unwrap_err().code, "numbers.operation-budget");
        }
    }
}

/// The bicubic hill of the plane slice, as one atlas with a chart per span.
fn hill_atlas(dec: &mut Decider) -> RationalAtlas {
    let source = height_patch(true, dec).carrier().clone();
    let mut atlases = RationalAtlas::partition(source, [false, false], dec).unwrap();
    assert_eq!(atlases.len(), 1);
    atlases.pop().unwrap()
}

fn plane(axis: usize, at: &str, sign: i64) -> SectionSurface {
    let mut origin = [Real::zero(), Real::zero(), Real::zero()];
    origin[axis] = r(at).into();
    let mut normal = [Real::zero(), Real::zero(), Real::zero()];
    normal[axis] = Real::from_i64(sign);
    let mut reference = [Real::zero(), Real::zero(), Real::zero()];
    reference[(axis + 1) % 3] = Real::one();
    let [ox, oy, oz] = origin;
    let [nx, ny, nz] = normal;
    let [rx, ry, rz] = reference;
    SectionSurface::Plane(Plane {
        origin: Point3::new(ox, oy, oz),
        normal: Vector3::new(nx, ny, nz),
        ref_dir: Vector3::new(rx, ry, rz),
    })
}

/// Cutting surfaces on the hill: the plane z = 3/10 and the plane slice's
/// cylinder and sphere cuts, at 0.3, one millionth below the top and at it.
fn cut(name: &str) -> SectionSurface {
    match name {
        "plane-hill" => plane(2, "3/10", 1),
        "plane-tiny" => plane(2, &(r("225/256") - r("1/1000000")).to_string(), 1),
        "plane-tangent" => plane(2, "225/256", 1),
        _ => {
            let (surface, cut) = name.split_once('-').unwrap();
            cutter(surface, cut)
        }
    }
}

const CUTS: [&str; 9] = [
    "plane-hill",
    "plane-tiny",
    "plane-tangent",
    "cylinder-hill",
    "cylinder-tiny",
    "cylinder-tangent",
    "sphere-hill",
    "sphere-tiny",
    "sphere-tangent",
];

fn enclose(value: &Real, dec: &mut Decider) -> f64 {
    dec.enclose_budgeted_at(value, 64)
        .unwrap()
        .lo()
        .to_f64_nearest()
}

#[test]
fn atlas_sections_join_chart_seams_and_match_the_single_patch() {
    for name in CUTS {
        let (single, _) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let patch = height_patch(true, &mut dec);
            patch.sections(&cut(name), &mut dec).map(|s| {
                s.branches()
                    .iter()
                    .map(|b| b.is_closed())
                    .collect::<Vec<_>>()
            })
        });
        // Atlas admission and search, measured on their own.
        let (joined, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let atlas = hill_atlas(&mut dec);
            atlas.sections(&cut(name), &mut dec).map(|s| {
                let charts = s
                    .branches()
                    .iter()
                    .map(|b| b.charts().len())
                    .collect::<Vec<_>>();
                let closed = s
                    .branches()
                    .iter()
                    .map(|b| b.is_closed())
                    .collect::<Vec<_>>();
                (closed, charts, s.search().clone())
            })
        });
        assert!(!work.exhausted, "{name}: {} units", work.used);
        println!("WORK atlas {name}: {} units; {:?}", work.used, joined);
        match (single, joined) {
            (Ok(single), Ok((closed, charts, _))) => {
                assert_eq!(single, closed, "{name}");
                assert!(charts.iter().all(|&c| c == 9));
            }
            (Err(a), Err(b)) => {
                assert!(name.ends_with("tangent"));
                assert_eq!(a.code, b.code);
                assert_eq!(a.detail, b.detail);
            }
            (a, b) => panic!("{name}: single {a:?} but atlas {b:?}"),
        }
    }
}

#[test]
fn atlas_pairs_answer_queries_and_identify_their_branches() {
    for name in ["plane-hill", "cylinder-hill", "sphere-hill", "sphere-tiny"] {
        for swap in [false, true] {
            let ((), work) = with_operation_budget(20_000_000, || {
                let mut dec = Decider::default();
                let atlas = hill_atlas(&mut dec);
                let mut geom = GeomStore::new();
                let a = geom.add_surface(cut(name).surface());
                let b = geom.add_surface(Surface::BSpline(atlas.into()));
                let (first, second) = if swap { (b, a) } else { (a, b) };
                let answer = intersect_surfaces(&mut geom, first, second, &mut dec).unwrap();
                assert!(answer.is_exact());
                let SurfacePair::Meets(components) = answer.value else {
                    panic!("{name}: expected one loop")
                };
                assert_eq!(components.len(), 1);
                let Component::Curve { curve, contact, .. } = &components[0] else {
                    panic!("expected a curve")
                };
                assert_eq!(*contact, Contact::Crossing);
                let Curve::PatchSection(branch) = geom.curve(*curve) else {
                    panic!("expected an exact branch")
                };
                let branch = branch.clone();
                assert!(branch.is_closed());
                assert_eq!(branch.follows_surface_first(&mut dec).unwrap(), !swap);
                let ids = branch
                    .witnesses()
                    .take(3)
                    .map(|p| geom.add_point(PointDef::Explicit(p)))
                    .collect::<Vec<_>>();
                assert!(on_curve(&geom, *curve, ids[0], &mut dec).is_coincident());
                assert!(matches!(
                    cyclic_order(&geom, *curve, [ids[0], ids[1], ids[2]], &mut dec),
                    Outcome::Proven(Cyclic::Forward)
                ));
                assert_eq!(
                    tangent_at(&geom, *curve, ids[0], &mut dec).unwrap().len(),
                    2
                );
                // The same section computed again is the same component; the
                // reversed copy too. A different cut on the same charts is not.
                let again = geom.add_curve(Curve::PatchSection(branch.reversed()));
                assert!(same_curve(&geom, *curve, again, &mut dec).is_coincident());
                let other = hill_atlas(&mut dec)
                    .sections(&plane(2, "1/2", 1), &mut dec)
                    .unwrap()
                    .branches()[0]
                    .clone();
                let other = geom.add_curve(Curve::PatchSection(other));
                assert!(matches!(
                    same_curve(&geom, *curve, other, &mut dec),
                    Outcome::Proven(_)
                ));
            });
            assert!(!work.exhausted, "{name} swap={swap}: {} units", work.used);
            println!("WORK atlas pair {name} swap={swap}: {} units", work.used);
        }
    }
}

/// A quarter-turn rational extrusion of one span, from z = 0 to z = 2, moved
/// by `shift`: the kind of face the straight border proof reads.
fn extrusion(rows: [[&str; 2]; 3], shift: &[Rational; 3], dec: &mut Decider) -> RationalAtlas {
    let points = rows
        .iter()
        .flat_map(|[x, y]| {
            [0, 2].map(|z| {
                let [x, y, z] = [r(x), r(y), Rational::from_i64(z)];
                Point3::new(
                    (&x + &shift[0]).into(),
                    (&y + &shift[1]).into(),
                    (&z + &shift[2]).into(),
                )
            })
        })
        .collect();
    let bezier_knots = |degree: usize| {
        [r("0"), r("1")]
            .into_iter()
            .flat_map(|k| std::iter::repeat_n(k, degree + 1))
            .collect()
    };
    let carrier = BSplineSurface::new(
        [2, 1],
        [bezier_knots(2), bezier_knots(1)],
        [3, 2],
        points,
        ["1", "1", "7/10", "7/10", "1", "1"]
            .map(|w| r(w).into())
            .into(),
        dec,
    )
    .unwrap();
    let [atlas]: [RationalAtlas; 1] = RationalAtlas::partition(carrier, [false; 2], dec)
        .unwrap()
        .try_into()
        .unwrap();
    atlas
}

#[test]
fn atlas_pair_shared_straight_border_has_exact_contact_and_orientation() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let origin = [Rational::zero(), Rational::zero(), Rational::zero()];
    let moved = [r("627/5"), r("-401/5"), r("203/5")];
    // Chart admission cuts the shifted faces far finer. The proof reads the
    // original spans, so both poses answer inside the same allowance.
    let mut cases = Vec::new();
    for shift in [origin, moved] {
        let a = extrusion([["1", "0"], ["1", "99/100"], ["0", "1"]], &shift, &mut dec);
        let b = extrusion([["0", "1"], ["-1", "1"], ["-1", "0"]], &shift, &mut dec);
        let [a, b] = [a, b].map(|atlas| geom.add_surface(Surface::BSpline(atlas.into())));
        cases.push((a, b, [0, 2], shift.clone()));
        cases.push((b, a, [2, 0], shift));
    }
    for (first, second, heights, shift) in cases {
        let (answer, work) = with_operation_budget(3_000_000, || {
            intersect_surfaces(&mut geom, first, second, &mut dec)
        });
        let answer = answer.unwrap();
        assert!(answer.is_exact());
        let SurfacePair::Meets(components) = answer.value else {
            panic!("expected the entire closed shared edge")
        };
        let [Component::Curve { curve, contact, .. }] = &components[..] else {
            panic!("expected only the shared edge")
        };
        assert_eq!(*contact, Contact::Crossing);
        let Curve::BSpline(curve) = geom.curve(*curve) else {
            panic!("expected a finite segment")
        };
        assert_eq!(curve.degree(), 1);
        assert_eq!(curve.control_count(), 2);
        for (point, z) in curve.controls().zip(heights) {
            let [x, y, z] = [
                shift[0].clone(),
                &Rational::one() + &shift[1],
                &Rational::from_i64(z) + &shift[2],
            ];
            assert_eq!(point.rational_components().unwrap(), [&x, &y, &z]);
        }
        assert!(!work.exhausted);
    }
}

#[test]
fn atlas_pair_apart_in_z_declines_the_border_and_searches_as_before() {
    let mut dec = Decider::default();
    let origin = [Rational::zero(), Rational::zero(), Rational::zero()];
    // The second face lifted clear of the first: the rows that shared a
    // border are three apart in z, so root exclusion ends the attempt.
    let lifted = [Rational::zero(), Rational::zero(), Rational::from_i64(3)];
    let a = extrusion([["1", "0"], ["1", "99/100"], ["0", "1"]], &origin, &mut dec);
    let b = extrusion([["0", "1"], ["-1", "1"], ["-1", "0"]], &lifted, &mut dec);
    let (search, alone) = with_operation_budget(3_000_000, || {
        a.patch_meeting_with_cached_spans(&b, &mut dec)
    });
    let (meeting, work) =
        with_operation_budget(3_000_000, || a.patch_meeting_with_border(&b, &mut dec));
    assert!(search.unwrap().branches().is_empty());
    let AtlasPairMeeting::Cells(found) = meeting.unwrap() else {
        panic!("the border proof must decline")
    };
    assert!(found.branches().is_empty());
    // The declined attempt stayed inside its 250,000-unit cap and gave back
    // all it charged, and the search then cost what it costs alone.
    println!(
        "WORK apart in z: search {} refunded {}, with border {} refunded {}",
        alone.used, alone.refunded, work.used, work.refunded
    );
    assert!(!work.exhausted);
    assert_eq!(work.used, alone.used);
    assert!(work.refunded > alone.refunded);
    assert!(work.refunded - alone.refunded < 4_476);
}

/// The meetings of the z = 3/10 loop with a third surface, as enclosed
/// coordinates, or `None` when the loop lies on it.
fn hits(third: &SectionSurface, dec: &mut Decider) -> Option<Vec<[f64; 3]>> {
    let atlas = hill_atlas(dec);
    let section = atlas.sections(&plane(2, "3/10", 1), dec).unwrap();
    assert_eq!(section.branches().len(), 1);
    match section.branches()[0].surface_hits(third, dec).unwrap() {
        SectionHits::Contained => None,
        SectionHits::Points(points) => Some(
            points
                .iter()
                .map(|p| [enclose(&p.x, dec), enclose(&p.y, dec), enclose(&p.z, dec)])
                .collect(),
        ),
    }
}

#[test]
fn third_surface_meetings_are_exact_including_chart_seams() {
    // x(u) = 23/12 exactly on the chart seam u = 1, so those meetings are
    // cell ends. x = 5/2 and y = 5/2 cross the loop inside charts.
    for (name, third, count) in [
        ("x=5/2", plane(0, "5/2", 1), 2),
        ("y=5/2", plane(1, "5/2", 1), 2),
        ("x=23/12 on a seam", plane(0, "23/12", 1), 2),
        ("z=1 above", plane(2, "1", 1), 0),
        (
            "sphere touching z=3/10 inside the loop",
            cutter("sphere", "hill"),
            0,
        ),
    ] {
        let (result, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            hits(&third, &mut dec)
        });
        assert!(!work.exhausted, "{name}: {} units", work.used);
        println!("WORK hits {name}: {} units; {result:?}", work.used);
        let points = result.unwrap();
        assert_eq!(points.len(), count, "{name}");
        for p in &points {
            assert!((p[2] - 0.3).abs() < 1e-15, "{name}: {p:?}");
        }
    }
    // The cutting plane itself, with the opposite normal, contains the loop.
    let (contained, work) = with_operation_budget(20_000_000, || {
        hits(&plane(2, "3/10", -1), &mut Decider::default())
    });
    assert!(!work.exhausted);
    assert!(contained.is_none());
}

#[test]
fn same_atlas_answers_with_one_two_and_four_workers() {
    let jobs: Vec<(&str, SectionSurface)> = vec![
        ("plane-hill", cut("plane-hill")),
        ("sphere-tiny", cut("sphere-tiny")),
        ("cylinder-tangent", cut("cylinder-tangent")),
        ("hits x=5/2", plane(0, "5/2", 1)),
        ("hits x=23/12", plane(0, "23/12", 1)),
    ];
    let mut baseline = None;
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
                            .map(|(index, (name, surface))| {
                                let (answer, work) = with_operation_budget(20_000_000, || {
                                    let mut dec = Decider::default();
                                    if name.starts_with("hits ") {
                                        format!("{:?}", hits(surface, &mut dec))
                                    } else {
                                        match hill_atlas(&mut dec).sections(surface, &mut dec) {
                                            Err(e) => format!("{} {}", e.code, e.detail),
                                            Ok(s) => format!(
                                                "{:?} {:?}",
                                                s.branches()
                                                    .iter()
                                                    .map(|b| b.is_closed())
                                                    .collect::<Vec<_>>(),
                                                s.search()
                                            ),
                                        }
                                    }
                                });
                                assert!(!work.exhausted);
                                (index, answer, work.used)
                            })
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
        let answers = rows
            .iter()
            .map(|row| (row.1.clone(), row.2))
            .collect::<Vec<_>>();
        println!(
            "WORK atlas workers={workers}: {:?}",
            rows.iter()
                .map(|row| (jobs[row.0].0, row.2))
                .collect::<Vec<_>>()
        );
        if let Some(baseline) = &baseline {
            assert_eq!(&answers, baseline);
        } else {
            baseline = Some(answers);
        }
    }
}

/// Two charts joined C1 at u = 0: z = u - e + 2u²/e on the left and
/// z = u - e on the right, with e = 1/1024, over y in [-1/2, 1/2]. The
/// section y = 1/10 meets z = 0 at u = -e and u = +e, one in each span.
fn close_cross_span_atlas(dec: &mut Decider) -> RationalAtlas {
    let e = r("1/1024");
    let z = [
        &(&r("-1") - &e) + &(&r("2") / &e),
        &r("-1/2") - &e,
        &r("1/2") - &e,
        &r("1") - &e,
    ];
    let x = ["-1", "-1/2", "1/2", "1"].map(r);
    let mut controls = Vec::new();
    for (x, z) in x.iter().zip(&z) {
        for y in ["-1/2", "1/2"].map(r) {
            controls.push(Point3::new(x.clone().into(), y.into(), z.clone().into()));
        }
    }
    let source = catallax_shapes::BSplineSurface::new(
        [2, 1],
        [
            ["-1", "-1", "-1", "0", "1", "1", "1"].map(r).to_vec(),
            ["0", "0", "1", "1"].map(r).to_vec(),
        ],
        [4, 2],
        controls,
        vec![Real::one(); 8],
        dec,
    )
    .unwrap();
    let mut atlases = RationalAtlas::partition(source, [false, false], dec).unwrap();
    assert_eq!(atlases.len(), 1);
    assert!(atlases[0].charts().len() >= 2);
    atlases.pop().unwrap()
}

#[test]
fn close_meetings_in_neighbouring_spans_are_both_kept_in_either_direction() {
    for reverse in [false, true] {
        let (xs, work) = with_operation_budget(20_000_000, || {
            let mut dec = Decider::default();
            let atlas = close_cross_span_atlas(&mut dec);
            let section = atlas.sections(&plane(1, "1/10", 1), &mut dec).unwrap();
            assert_eq!(section.branches().len(), 1);
            let branch = &section.branches()[0];
            let branch = if reverse {
                branch.reversed()
            } else {
                branch.clone()
            };
            let SectionHits::Points(points) =
                branch.surface_hits(&plane(2, "0", 1), &mut dec).unwrap()
            else {
                panic!("the branch is not on z = 0")
            };
            points
                .iter()
                .map(|p| enclose(&p.x, &mut dec))
                .collect::<Vec<_>>()
        });
        assert!(!work.exhausted, "reverse={reverse}: {} units", work.used);
        println!(
            "WORK close cross-span reverse={reverse}: {} units; {xs:?}",
            work.used
        );
        let e = 1.0 / 1024.0;
        let mut sorted = xs.clone();
        sorted.sort_by(f64::total_cmp);
        assert_eq!(sorted.len(), 2, "reverse={reverse}: {xs:?}");
        assert!(
            (sorted[0] + e).abs() < 1e-15 && (sorted[1] - e).abs() < 1e-15,
            "{xs:?}"
        );
        // Traversal order: the reversed branch meets them the other way round.
        assert_eq!(xs[0] < xs[1], xs == sorted);
    }
}

/// A biquadratic graph over the square `[-2, 2]^2` with the given heights,
/// controls in u-major order.
fn graph(heights: [i64; 9], dec: &mut Decider) -> RationalAtlas {
    let knots = || [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
    let controls = (0..9i64)
        .map(|k| {
            let (i, j) = (k / 3, k % 3);
            Point3::new(
                Real::from_i64(2 * i - 2),
                Real::from_i64(2 * j - 2),
                Real::from_i64(heights[k as usize]),
            )
        })
        .collect();
    let source = BSplineSurface::new(
        [2, 2],
        [knots(), knots()],
        [3, 3],
        controls,
        vec![Real::one(); 9],
        dec,
    )
    .unwrap();
    let [atlas]: [RationalAtlas; 1] = RationalAtlas::partition(source, [false; 2], dec)
        .unwrap()
        .try_into()
        .unwrap();
    atlas
}

#[test]
fn opposed_paraboloids_touch_at_their_apex_only() {
    // z = x^2 + y^2 and z = -(x^2 + y^2): the SSI corpus pair
    // c3n_parab_parab_apex. Their height difference 2 (x^2 + y^2) is a
    // definite quadratic, so the only meeting is the origin.
    let mut dec = Decider::default();
    let bowl = [8, 0, 8, 0, -8, 0, 8, 0, 8];
    let up = graph(bowl, &mut dec);
    let down = graph(bowl.map(|z| -z), &mut dec);
    let zero = Rational::zero();
    let (meeting, work) =
        with_operation_budget(20_000_000, || up.patch_meeting_with_border(&down, &mut dec));
    let AtlasPairMeeting::Touch { point, refusal } = meeting.unwrap() else {
        panic!("expected an isolated touch")
    };
    assert_eq!(point.rational_components().unwrap(), [&zero, &zero, &zero]);
    assert_eq!(refusal.code, "intersect.spline-pair-tangent");
    assert!(!work.exhausted);
    // Without an operation allowance the touch proof does not run.
    let plain = up.patch_meeting_with_border(&down, &mut dec);
    assert!(matches!(plain, Err(refusal) if refusal.code == "intersect.spline-pair-tangent"));
    let mut geom = GeomStore::new();
    let [a, b] = [up, down].map(|atlas| geom.add_surface(Surface::BSpline(atlas.into())));
    let (answer, _) =
        with_operation_budget(20_000_000, || intersect_surfaces(&mut geom, a, b, &mut dec));
    let answer = answer.unwrap();
    assert!(answer.is_exact());
    let SurfacePair::Meets(components) = answer.value else {
        panic!("expected the touch point")
    };
    let [Component::Point { point }] = &components[..] else {
        panic!("expected one point and no curve")
    };
    assert_eq!(
        geom.position(*point).rational_components().unwrap(),
        [&zero, &zero, &zero]
    );
}

#[test]
fn crossing_saddles_keep_the_tangent_contact_refusal() {
    // z = x^2 - y^2 and its mirror cross along two lines through the apex,
    // where their normals are parallel. The difference is indefinite, so no
    // isolated touch is proved and the refusal stays.
    let mut dec = Decider::default();
    let saddle = [0, 8, 0, -8, 0, -8, 0, 8, 0];
    let up = graph(saddle, &mut dec);
    let down = graph(saddle.map(|z| -z), &mut dec);
    let (meeting, _) =
        with_operation_budget(20_000_000, || up.patch_meeting_with_border(&down, &mut dec));
    assert!(matches!(meeting, Err(refusal) if refusal.code == "intersect.spline-pair-tangent"));
}
