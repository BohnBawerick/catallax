//! Exact curve queries retain their finite section proof.

use catallax_intersect::{
    Component, Contact, CurveSurface, SurfacePair, intersect_curve_surface,
    intersect_curve_surface_framed, intersect_curve_surface_with_line_parameter,
    intersect_surfaces, same_curve,
};
use catallax_numbers::{
    Decider, Fact, FactKind, FactOrigin, Outcome, Rational, Real, TestDeadline, TestDeadlinePoint,
    ZeroProof,
};
use catallax_shapes::{
    Apart, BezierExtrusion, Curve, CurveId, GeomKey, GeomStore, Line, Plane, RPoint3, RVector3,
    Surface, SurfaceId,
};

fn p(x: i64, y: i64, z: i64) -> RPoint3 {
    RPoint3::new(x.into(), y.into(), z.into())
}
fn v(x: i64, y: i64, z: i64) -> RVector3 {
    RVector3::new(x.into(), y.into(), z.into())
}
fn plane(
    geom: &mut GeomStore,
    origin: RPoint3,
    normal: RVector3,
    reference: RVector3,
    dec: &mut Decider,
) -> SurfaceId {
    geom.add_surface(Surface::Plane(
        Plane::new(origin.to_real(), normal.to_real(), reference.to_real(), dec).unwrap(),
    ))
}
fn wall(geom: &mut GeomStore, dec: &mut Decider) -> SurfaceId {
    geom.add_surface(Surface::BSpline(
        BezierExtrusion::new(
            vec![p(0, 0, 0), p(0, 4, 0), p(4, 4, 0), p(4, 0, 0)],
            v(0, 0, 2),
            dec,
        )
        .unwrap()
        .into(),
    ))
}
fn section(
    geom: &mut GeomStore,
    wall: SurfaceId,
    height: i64,
    flip: bool,
    dec: &mut Decider,
) -> CurveId {
    let plane = plane(
        geom,
        p(0, 0, height),
        v(0, 0, if flip { -1 } else { 1 }),
        v(1, 0, 0),
        dec,
    );
    let SurfacePair::Meets(parts) = intersect_surfaces(geom, plane, wall, dec).unwrap().value
    else {
        panic!("section expected")
    };
    let Component::Curve { curve, .. } = parts[0] else {
        panic!("curve expected")
    };
    curve
}

#[test]
fn repeated_and_reversed_sections_have_exact_point_set_equality() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let first = section(&mut geom, wall, 1, false, &mut dec);
    let same = section(&mut geom, wall, 1, false, &mut dec);
    let reversed = section(&mut geom, wall, 1, true, &mut dec);
    let lower = section(&mut geom, wall, 0, false, &mut dec);
    assert!(same_curve(&geom, first, same, &mut dec).is_coincident());
    assert!(same_curve(&geom, first, reversed, &mut dec).is_coincident());
    assert!(matches!(
        same_curve(&geom, first, lower, &mut dec),
        Outcome::Proven(Apart)
    ));
    let line = geom.add_curve(Curve::Line(
        Line::new(p(0, 0, 1).to_real(), v(1, 0, 0).to_real(), &mut dec).unwrap(),
    ));
    assert!(matches!(
        same_curve(&geom, first, line, &mut dec),
        Outcome::Proven(Apart)
    ));
    assert!(matches!(
        same_curve(&geom, line, first, &mut dec),
        Outcome::Proven(Apart)
    ));
    assert!(matches!(
        intersect_curve_surface(&mut geom, first, wall, &mut dec)
            .unwrap()
            .value,
        CurveSurface::Contained
    ));
}

#[test]
fn plane_roots_keep_crossings_tangencies_and_finite_endpoints() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let curve = section(&mut geom, wall, 1, false, &mut dec);
    for (origin, normal, reference, count, contact) in [
        (p(2, 0, 0), v(1, 0, 0), v(0, 1, 0), 1, Contact::Crossing),
        (p(0, 3, 0), v(0, 1, 0), v(1, 0, 0), 1, Contact::Tangent),
        (p(0, 2, 0), v(0, 1, 0), v(1, 0, 0), 2, Contact::Crossing),
        (p(0, 0, 0), v(1, 0, 0), v(0, 1, 0), 1, Contact::Tangent),
    ] {
        let plane = plane(&mut geom, origin, normal, reference, &mut dec);
        let answer = intersect_curve_surface(&mut geom, curve, plane, &mut dec).unwrap();
        assert!(answer.marks.is_empty());
        let CurveSurface::Meets(hits) = answer.value else {
            panic!("finite hits expected")
        };
        assert_eq!(hits.len(), count);
        for hit in hits {
            assert_eq!(hit.contact, contact);
            let point = geom.position(hit.point);
            assert!(dec.sign(&(&point.z - &1.into())).is_coincident());
        }
    }
    for (height, contained) in [(1, true), (0, false)] {
        let plane = plane(&mut geom, p(0, 0, height), v(0, 0, 1), v(1, 0, 0), &mut dec);
        assert_eq!(
            intersect_curve_surface(&mut geom, curve, plane, &mut dec)
                .unwrap()
                .value,
            if contained {
                CurveSurface::Contained
            } else {
                CurveSurface::Disjoint
            }
        );
    }
}

#[test]
fn incidence_without_matching_controls_retains_the_native_curve_definition() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let false_curve = BezierExtrusion::new(
        vec![p(0, 0, 0), p(0, 5, 0), p(4, 5, 0), p(4, 0, 0)],
        v(0, 0, 2),
        &mut dec,
    )
    .unwrap()
    .lower_edge();
    let curve = geom.add_curve(Curve::BSpline(false_curve));
    geom.record_fact(Fact {
        kind: FactKind::Incident,
        a: GeomKey::Curve(curve),
        b: GeomKey::Surface(wall),
        at: None,
        origin: FactOrigin::Construction("test.false-incidence"),
    });
    let plane = plane(&mut geom, p(2, 0, 0), v(1, 0, 0), v(0, 1, 0), &mut dec);
    let answer = intersect_curve_surface(&mut geom, curve, plane, &mut dec).unwrap();
    assert!(answer.marks.is_empty());
    let CurveSurface::Meets(hits) = answer.value else {
        panic!("the native curve needs its complete finite crossing")
    };
    assert_eq!(hits.len(), 1);
    assert_eq!(hits[0].contact, Contact::Crossing);
    let point = geom.position(hits[0].point);
    let expected = RPoint3::new(2.into(), Rational::from_ratio(15, 4).unwrap(), 0.into()).to_real();
    for (actual, expected) in [
        (&point.x, &expected.x),
        (&point.y, &expected.y),
        (&point.z, &expected.z),
    ] {
        assert!(matches!(
            dec.sign(&(actual - expected)),
            Outcome::ProvenCoincident(proof) if proof.proof != ZeroProof::SeparationBound
        ));
    }
}

#[test]
fn finite_section_line_meetings_include_tangent_and_generator_hits() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let curve = section(&mut geom, wall, 1, false, &mut dec);
    for (origin, direction, count) in [
        (p(0, 0, 1), v(1, 0, 0), 2),
        (p(0, 3, 1), v(1, 0, 0), 1),
        (p(0, 4, 1), v(1, 0, 0), 0),
        (p(2, 3, 0), v(0, 0, 1), 1),
        (p(2, 2, 0), v(0, 0, 1), 0),
        (p(0, 2, 0), v(1, 0, 0), 0),
        (p(0, 0, 0), v(0, 0, 1), 1),
    ] {
        let line = geom.add_curve(Curve::Line(
            Line::new(origin.to_real(), direction.to_real(), &mut dec).unwrap(),
        ));
        let points = catallax_intersect::bezier_section_line_points(&geom, curve, line, &mut dec)
            .unwrap()
            .unwrap();
        assert_eq!(points.len(), count);
        for point in points {
            assert!(dec.sign(&(&point.z - &1.into())).is_coincident());
        }
    }
}

#[test]
fn ray_endpoint_contact_on_finite_bezier_support() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let ray = geom.add_curve(Curve::Ray(
        catallax_shapes::Ray::new(p(0, 0, 1).into(), v(1, 0, 0).into(), &mut dec).unwrap(),
    ));
    let CurveSurface::Meets(hits) = intersect_curve_surface(&mut geom, ray, wall, &mut dec)
        .unwrap()
        .value
    else {
        panic!("expected two hits on the finite wall");
    };
    let [apex, interior] = hits.as_slice() else {
        panic!("expected the apex and one interior hit");
    };
    assert_eq!(geom.position(apex.point).as_rational(), Some(p(0, 0, 1)));
    assert_eq!(
        geom.position(interior.point).as_rational(),
        Some(p(4, 0, 1))
    );
    assert_eq!(apex.contact, Contact::Tangent);
    assert_eq!(interior.contact, Contact::Crossing);
}

#[test]
fn finite_ray_deadline_leaves_no_hits_or_incidence() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let controls = [(0, 3), (8, -1), (16, -7), (24, 9)].map(|(x, y)| {
        RPoint3::new(
            Rational::from_ratio(x, 24).unwrap(),
            Rational::from_ratio(y, 24).unwrap(),
            0.into(),
        )
    });
    let wall = geom.add_surface(Surface::BSpline(
        BezierExtrusion::new(controls.into(), v(0, 0, 1), &mut dec)
            .unwrap()
            .into(),
    ));
    let apex = RPoint3::new(0.into(), 0.into(), Rational::from_ratio(1, 2).unwrap());
    let ray = geom.add_curve(Curve::Ray(
        catallax_shapes::Ray::new(apex.into(), v(1, 0, 0).into(), &mut dec).unwrap(),
    ));
    let before = (geom.point_count(), geom.facts().len());
    for query in [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ] {
        let run = |checks| {
            let mut trial = geom.clone();
            let mut dec = Decider::default();
            let clock = TestDeadline::after(TestDeadlinePoint::Work, checks);
            dec.set_deadline(Some(clock.instant()));
            let answer = query(&mut trial, ray, wall, &mut dec);
            drop(clock);
            dec.set_deadline(None);
            match answer {
                Err(error) => {
                    assert_eq!(error.code, "numbers.deadline");
                    assert_eq!((trial.point_count(), trial.facts().len()), before);
                    false
                }
                Ok(answer) => {
                    let CurveSurface::Meets(hits) = answer.value else {
                        panic!("expected finite ray hits");
                    };
                    let [first, second] = hits.as_slice() else {
                        panic!("expected two ray hits");
                    };
                    let quarter = Real::from(Rational::from_ratio(1, 4).unwrap());
                    let half = Real::from(Rational::from_ratio(1, 2).unwrap());
                    for (hit, expected) in [(first, quarter), (second, half.sqrt())] {
                        assert_eq!(hit.contact, Contact::Crossing);
                        assert!(
                            dec.compare(&trial.position(hit.point).x, &expected)
                                .is_coincident()
                        );
                    }
                    true
                }
            }
        };
        let (mut refuses, mut succeeds) = (2, 65_536);
        assert!(!run(refuses));
        assert!(run(succeeds));
        while succeeds - refuses > 1 {
            let checks = (refuses + succeeds) / 2;
            if run(checks) {
                succeeds = checks;
            } else {
                refuses = checks;
            }
        }
    }
}

#[test]
fn whole_line_bezier_query_declines_a_ray() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    let curve = section(&mut geom, wall, 1, false, &mut dec);
    let ray = geom.add_curve(Curve::Ray(
        catallax_shapes::Ray::new(p(5, 0, 1).into(), v(1, 0, 0).into(), &mut dec).unwrap(),
    ));
    assert!(
        catallax_intersect::bezier_section_line_points(&geom, curve, ray, &mut dec)
            .unwrap()
            .is_none()
    );
    for (a, b) in [(curve, ray), (ray, curve)] {
        assert_eq!(same_curve(&geom, a, b, &mut dec), Outcome::Proven(Apart));
    }
    let unproved = geom.add_curve(geom.curve(curve).clone());
    for (a, b) in [(unproved, ray), (ray, unproved)] {
        assert!(matches!(
            same_curve(&geom, a, b, &mut dec),
            Outcome::Refused(error) if error.code == "intersect.parametric-coincidence"
        ));
    }
}

#[test]
fn finite_ray_keeps_only_forward_hits_and_admits_a_tangent_apex() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let controls = [(0, -9), (64, 19), (128, -33), (192, 27)].map(|(x, y)| {
        RPoint3::new(
            Rational::from_ratio(x, 192).unwrap(),
            Rational::from_ratio(y, 192).unwrap(),
            0.into(),
        )
    });
    let wall = geom.add_surface(Surface::BSpline(
        BezierExtrusion::new(controls.into(), v(0, 0, 1), &mut dec)
            .unwrap()
            .into(),
    ));
    let height = Rational::from_ratio(1, 2).unwrap();
    let at = |numerator, denominator| {
        RPoint3::new(
            Rational::from_ratio(numerator, denominator).unwrap(),
            0.into(),
            height.clone(),
        )
        .to_real()
    };
    let line = geom.add_curve(Curve::Line(
        Line::new(at(0, 1), v(1, 0, 0).into(), &mut dec).unwrap(),
    ));
    let [interior_ray, apex_ray, past_ray] = [at(0, 1), at(1, 4), at(1, 2)].map(|apex| {
        geom.add_curve(Curve::Ray(
            catallax_shapes::Ray::new(apex, v(1, 0, 0).into(), &mut dec).unwrap(),
        ))
    });
    let crossing = (at(3, 4), Contact::Crossing);
    for query in [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ] {
        for curve in [line, interior_ray] {
            assert_eq!(
                query(&mut geom, curve, wall, &mut dec).unwrap_err().code,
                "intersect.parametric-surface"
            );
        }
        let apex_hits = [(at(1, 4), Contact::Tangent), crossing.clone()];
        for (ray, expected) in [
            (apex_ray, apex_hits.as_slice()),
            (past_ray, std::slice::from_ref(&crossing)),
        ] {
            let CurveSurface::Meets(hits) = query(&mut geom, ray, wall, &mut dec).unwrap().value
            else {
                panic!("expected finite ray hits");
            };
            assert_eq!(hits.len(), expected.len());
            for (hit, (position, contact)) in hits.iter().zip(expected) {
                assert_eq!(hit.contact, *contact);
                assert!(
                    dec.sign(&geom.position(hit.point).minus(position).norm_squared())
                        .is_coincident()
                );
            }
        }
    }
}

#[test]
fn bezier_generator_hits_follow_the_finite_forward_interval() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let wall = wall(&mut geom, &mut dec);
    for (direction, endpoint, beyond) in [(1, 2, 3), (-1, 0, -1)] {
        let [touch, miss, overlap] = [endpoint, beyond, 1].map(|height| {
            geom.add_curve(Curve::Ray(
                catallax_shapes::Ray::new(
                    p(2, 3, height).into(),
                    v(0, 0, direction).into(),
                    &mut dec,
                )
                .unwrap(),
            ))
        });
        let line = geom.add_curve(Curve::Line(
            Line::new(
                p(2, 3, endpoint).into(),
                v(0, 0, direction).into(),
                &mut dec,
            )
            .unwrap(),
        ));
        for query in [
            intersect_curve_surface,
            intersect_curve_surface_framed,
            intersect_curve_surface_with_line_parameter,
        ] {
            assert_eq!(
                query(&mut geom, miss, wall, &mut dec).unwrap().value,
                CurveSurface::Disjoint
            );
            for curve in [line, overlap] {
                assert_eq!(
                    query(&mut geom, curve, wall, &mut dec).unwrap_err().code,
                    "intersect.parametric-surface"
                );
            }
            for cached in [false, true] {
                let mut contact_decider = Decider::default();
                let CurveSurface::Meets(hits) = query(&mut geom, touch, wall, &mut contact_decider)
                    .unwrap()
                    .value
                else {
                    panic!("expected the shared endpoint of the ray and generator");
                };
                let [hit] = hits.as_slice() else {
                    panic!("expected exactly one endpoint");
                };
                assert_eq!(
                    geom.position(hit.point).as_rational(),
                    Some(p(2, 3, endpoint))
                );
                assert_eq!(hit.contact, Contact::Tangent);
                if cached {
                    assert_eq!(contact_decider.stats().coincident_fact, 1);
                }
            }
        }
    }
}

#[test]
fn coplanar_bezier_rays_clip_the_finite_patch() {
    let mut dec = Decider::default();
    let mut geom = GeomStore::new();
    let patch = BezierExtrusion::new(
        vec![p(0, 0, 0), p(2, 0, 0), p(4, 0, 0)],
        v(0, 0, 2),
        &mut dec,
    )
    .unwrap();
    let wall = geom.add_surface(Surface::BSpline(patch.into()));
    for (origin, direction, expected) in [
        (p(5, 0, 1), v(1, 0, 0), None),
        (p(4, 0, 1), v(1, 0, 0), Some(p(4, 0, 1))),
        (p(-1, 0, 1), v(-1, 0, 0), None),
        (p(0, 0, 1), v(-1, 0, 0), Some(p(0, 0, 1))),
        (p(0, 0, 3), v(1, 0, 0), None),
        (p(3, 0, 3), v(1, 0, -1), Some(p(4, 0, 2))),
        (p(1, 0, -1), v(-1, 0, 1), Some(p(0, 0, 0))),
    ] {
        let ray = geom.add_curve(Curve::Ray(
            catallax_shapes::Ray::new(origin.into(), direction.into(), &mut dec).unwrap(),
        ));
        for query in [
            intersect_curve_surface,
            intersect_curve_surface_framed,
            intersect_curve_surface_with_line_parameter,
        ] {
            let answer = query(&mut geom, ray, wall, &mut dec).unwrap();
            assert!(answer.marks.is_empty());
            if let Some(expected) = &expected {
                let CurveSurface::Meets(hits) = answer.value else {
                    panic!("expected a shared endpoint or corner");
                };
                let [hit] = hits.as_slice() else {
                    panic!("expected exactly one hit");
                };
                assert_eq!(
                    geom.position(hit.point).as_rational().as_ref(),
                    Some(expected)
                );
                assert_eq!(hit.contact, Contact::Tangent);
            } else {
                assert_eq!(answer.value, CurveSurface::Disjoint);
            }
        }
    }
    let line = Line::new(p(2, 0, 1).into(), v(1, 0, 0).into(), &mut dec).unwrap();
    let ray = catallax_shapes::Ray::new(line.origin.clone(), line.dir.clone(), &mut dec).unwrap();
    let overlap = geom.add_curve(Curve::Ray(ray));
    let whole = geom.add_curve(Curve::Line(line));
    for query in [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ] {
        for curve in [overlap, whole] {
            assert_eq!(
                query(&mut geom, curve, wall, &mut dec).unwrap_err().code,
                "intersect.parametric-surface"
            );
        }
    }
}

#[test]
fn section_normal_acceleration_matches_independent_arch_curvatures() {
    use catallax_numbers::{Rational, Real};
    for reverse in [false, true] {
        let mut dec = Decider::default();
        let mut geom = GeomStore::new();
        let wall = wall(&mut geom, &mut dec);
        let curve = section(&mut geom, wall, 1, reverse, &mut dec);
        for (position, tangent, expected) in [
            (p(0, 0, 1), v(0, 1, 0), ["1/6", "0", "0"]),
            (p(2, 3, 1), v(1, 0, 0), ["0", "-2/3", "0"]),
            (p(4, 0, 1), v(0, -1, 0), ["-1/6", "0", "0"]),
        ] {
            for scale in [-3, 1, 2] {
                let tangent = tangent.to_real().scaled(&Real::from_i64(scale));
                let expected = expected.map(|x| Rational::parse(x).unwrap());
                let expected = RVector3::new(
                    expected[0].clone(),
                    expected[1].clone(),
                    expected[2].clone(),
                )
                .to_real()
                .scaled(&Real::from_i64(scale * scale));
                let actual = catallax_intersect::bezier_section_normal_acceleration(
                    &geom,
                    curve,
                    &position.to_real(),
                    &tangent,
                    &mut dec,
                )
                .unwrap()
                .unwrap();
                assert!(
                    dec.sign(&actual.minus(&expected).norm_squared())
                        .is_coincident()
                );
            }
        }
        assert_eq!(
            catallax_intersect::bezier_section_normal_acceleration(
                &geom,
                curve,
                &p(2, 3, 1).to_real(),
                &v(0, 1, 0).to_real(),
                &mut dec
            )
            .unwrap_err()
            .code,
            "intersect.bezier-tangent-mismatch"
        );
        assert_eq!(
            catallax_intersect::bezier_section_normal_acceleration(
                &geom,
                curve,
                &p(6, 3, 1).to_real(),
                &v(1, 0, 0).to_real(),
                &mut dec
            )
            .unwrap_err()
            .code,
            "intersect.bezier-point-off-curve"
        );
    }
}
