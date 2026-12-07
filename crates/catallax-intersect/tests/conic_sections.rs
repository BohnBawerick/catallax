//! Conic sections, nappe/component selection and finite open-curve traces.
mod common;
use common::*;

fn cone(apex: RPoint3, axis: RVector3, slope: Rational) -> Surface {
    let reference = perp(&axis);
    Surface::Cone(
        Cone::new(
            apex.into(),
            axis.into(),
            slope.into(),
            reference.into(),
            &mut catallax_numbers::Decider::default(),
        )
        .unwrap(),
    )
}
fn torus(center: RPoint3, major: Rational, minor: Rational) -> Surface {
    Surface::Torus(
        Torus::new(
            center.into(),
            vi([0, 0, 1]).into(),
            major.into(),
            minor.into(),
            vi([1, 0, 0]).into(),
            &mut catallax_numbers::Decider::default(),
        )
        .unwrap(),
    )
}
fn section(a: Surface, b: Surface) -> (GeomStore, [SurfaceId; 2], SurfacePair) {
    let mut geom = GeomStore::new();
    let supports = [geom.add_surface(a), geom.add_surface(b)];
    let answer = exact(intersect_surfaces(
        &mut geom,
        supports[0],
        supports[1],
        &mut Decider::default(),
    ));
    (geom, supports, answer)
}
fn circles(a: Surface, b: Surface, expected: &[(Point3, Real, Contact)], points: &[Point3]) {
    let (mut geom, supports, answer) = section(a, b);
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected circles: {answer:?}")
    };
    let mut curves = vec![];
    let mut isolated = vec![];
    for component in parts {
        match component {
            Component::Curve {
                curve,
                contact,
                singular,
            } => {
                assert!(singular.is_empty());
                curves.push((curve, contact));
            }
            Component::Point { point } => isolated.push(point),
        }
    }
    assert_eq!(isolated.len(), points.len());
    for (&point, expected) in isolated.iter().zip(points) {
        point_eq(&geom.position(point), expected);
    }
    assert_eq!(curves.len(), expected.len());
    for (&(curve, contact), (center, radius_sq, expected_contact)) in curves.iter().zip(expected) {
        assert_eq!(contact, *expected_contact);
        let form = curve_form(&geom, curve, &mut Decider::default()).unwrap();
        let CurveForm::Circle {
            center: actual,
            radius_sq: radius,
            ..
        } = &form
        else {
            panic!("expected circle, got {form:?}")
        };
        point_eq(actual, center);
        real_eq(radius, radius_sq);
        assert!(curve_is_closed(&geom, curve, &mut Decider::default()).unwrap());
        let point = exact(arc_point(&geom, curve, None, None, &mut Decider::default()));
        for support in supports {
            coincident(geom.side_of(support, &point, &mut Decider::default()));
        }
        let point = closed(&mut geom, point, &supports);
        coincident(on_curve(&geom, curve, point, &mut Decider::default()));
        if contact == Contact::Crossing {
            let cross = geom
                .normal(
                    supports[0],
                    point,
                    &mut catallax_numbers::Decider::default(),
                )
                .expect("surface normal fixture")
                .cross(
                    &geom
                        .normal(
                            supports[1],
                            point,
                            &mut catallax_numbers::Decider::default(),
                        )
                        .expect("surface normal fixture"),
                );
            positive_multiple(
                &tangent_at(&geom, curve, point, &mut Decider::default()).unwrap()[1],
                &cross,
            );
        }
        let trace = exact(trace(&geom, curve, None, None, &mut Decider::default()));
        let equations =
            supports.map(|surface| geom.implicit(surface).expect("analytic fixture support"));
        for piece in trace.pieces() {
            for t in [r("0"), r("1/3"), r("1")] {
                let position = piece
                    .evaluate(&Ball::from_rational(&t, 128), &Decider::default())
                    .unwrap();
                for equation in &equations {
                    assert!(
                        equation
                            .eval_ball(&position, &catallax_numbers::Decider::default())
                            .unwrap()
                            .contains_zero()
                    );
                }
            }
        }
    }
    for (i, &(curve, _)) in curves.iter().enumerate() {
        for (j, &(other, _)) in curves.iter().enumerate() {
            if i == j {
                continue;
            }
            let point = geom.curve(other).parameter_origin(&geom);
            let point = closed(&mut geom, point, &supports);
            assert_eq!(
                on_curve(&geom, curve, point, &mut Decider::default()),
                Outcome::Proven(Apart)
            );
            assert_eq!(
                same_curve(&geom, curve, other, &mut Decider::default()),
                Outcome::Proven(Apart)
            );
        }
    }
}

#[test]
fn plane_cone_closed_sections_exclude_the_other_nappe() {
    let c = cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1));
    circles(
        axis_plane(2, n(2)),
        c.clone(),
        &[(pi([0, 0, 2]).to_real(), rr(4), Contact::Crossing)],
        &[],
    );
    let (_, _, result) = section(axis_plane(2, n(-2)), c.clone());
    assert_eq!(result, SurfacePair::Disjoint);
    let (g, _, result) = section(axis_plane(2, n(0)), c.clone());
    let SurfacePair::Meets(parts) = result else {
        panic!("expected apex")
    };
    let [Component::Point { point }] = parts.as_slice() else {
        panic!("expected isolated apex")
    };
    point_eq(&g.position(*point), &pi([0, 0, 0]).to_real());
    let (g, _, result) = section(plane(pi([0, 0, 3]), vi([1, 0, 2])), c);
    let SurfacePair::Meets(parts) = result else {
        panic!("expected ellipse")
    };
    let [Component::Curve { curve, .. }] = parts.as_slice() else {
        panic!("expected one ellipse")
    };
    let CurveForm::Ellipse {
        center,
        major_sq,
        minor_sq,
        ..
    } = curve_form(&g, *curve, &mut Decider::default()).unwrap()
    else {
        panic!("expected ellipse")
    };
    point_eq(&center, &pi([-2, 0, 4]).to_real());
    real_eq(&major_sq, &rr(20));
    real_eq(&minor_sq, &rr(12));
}

#[test]
fn open_conics_have_ordered_finite_traces_and_correct_contacts() {
    for (plane, endpoints, vertex, cap, second) in [
        (
            plane(pi([-1, 0, 0]), vi([1, 0, -1])),
            [p(["0", "-1", "1"]), p(["0", "1", "1"])],
            p(["-1/2", "0", "1/2"]),
            r("1"),
            r("2"),
        ),
        (
            axis_plane(0, n(1)),
            [p(["1", "-3/4", "5/4"]), p(["1", "3/4", "5/4"])],
            pi([1, 0, 1]),
            r("5/4"),
            r("9/8"),
        ),
    ] {
        let (mut g, supports, result) = section(plane, cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1)));
        let SurfacePair::Meets(parts) = result else {
            panic!("expected open conic")
        };
        let [Component::Curve { curve, .. }] = parts.as_slice() else {
            panic!("expected one component")
        };
        let curve = *curve;
        assert!(!curve_is_closed(&g, curve, &mut Decider::default()).unwrap());
        let [a, b] = endpoints.map(|p| explicit(&mut g, p));
        coincident(on_curve(&g, curve, a, &mut Decider::default()));
        coincident(on_curve(&g, curve, b, &mut Decider::default()));
        assert_eq!(
            order_on_curve(&g, curve, a, b, &mut Decider::default()),
            Outcome::Proven(StrictOrder::Less)
        );
        point_eq(
            &exact(arc_point(
                &g,
                curve,
                Some(a),
                Some(b),
                &mut Decider::default(),
            )),
            &vertex.to_real(),
        );
        let trace = exact(trace(&g, curve, Some(a), Some(b), &mut Decider::default()));
        assert_eq!(trace.pieces().len(), 1);
        let jets = trace.pieces()[0]
            .taylor(&Ball::from_rational(&r("1/2"), 128), 4, &Decider::default())
            .unwrap();
        assert!(jets[0][2].contains(&vertex.z));
        assert!(jets[2][2].contains(&second));
        let equations = supports.map(|s| g.implicit(s).expect("analytic fixture support"));
        for t in [r("0"), r("1/4"), r("1/2"), r("3/4"), r("1")] {
            let position = trace.pieces()[0]
                .evaluate(&Ball::from_rational(&t, 128), &Decider::default())
                .unwrap();
            for equation in &equations {
                assert!(
                    equation
                        .eval_ball(&position, &catallax_numbers::Decider::default())
                        .unwrap()
                        .contains_zero()
                );
            }
        }
        let cutting = g.add_surface(axis_plane(2, cap));
        let CurveSurface::Meets(hits) = exact(intersect_curve_surface(
            &mut g,
            curve,
            cutting,
            &mut Decider::default(),
        )) else {
            panic!("expected two cap hits")
        };
        assert_eq!(hits.len(), 2);
        for (hit, expected) in hits.iter().zip([a, b]) {
            point_eq(&g.position(hit.point), &g.position(expected));
            assert_eq!(hit.contact, Contact::Crossing);
        }
        let touching = g.add_surface(axis_plane(2, vertex.z.clone()));
        let CurveSurface::Meets(hits) = exact(intersect_curve_surface(
            &mut g,
            curve,
            touching,
            &mut Decider::default(),
        )) else {
            panic!("expected vertex tangency")
        };
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].contact, Contact::Tangent);
        point_eq(&g.position(hits[0].point), &vertex.to_real());
        if matches!(
            curve_form(&g, curve, &mut Decider::default()).unwrap(),
            CurveForm::Hyperbola { .. }
        ) {
            let other_nappe = explicit(&mut g, pi([1, 0, -1]));
            assert_eq!(
                on_curve(&g, curve, other_nappe, &mut Decider::default()),
                Outcome::Proven(Apart)
            );
        }
    }
}

#[test]
fn generator_components_are_rays_not_whole_lines() {
    let (mut g, supports, result) = section(
        axis_plane(0, n(0)),
        cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1)),
    );
    let SurfacePair::Meets(parts) = result else {
        panic!("expected generators")
    };
    assert_eq!(parts.len(), 2);
    for part in parts {
        let Component::Curve {
            curve, singular, ..
        } = part
        else {
            panic!("expected ray")
        };
        assert_eq!(singular.len(), 1);
        let CurveForm::Line { dir, .. } = curve_form(&g, curve, &mut Decider::default()).unwrap()
        else {
            panic!("expected line carrier")
        };
        let whole = g.add_curve(Curve::Line(
            Line::new(
                pi([0, 0, 0]).into(),
                dir.clone(),
                &mut catallax_numbers::Decider::default(),
            )
            .unwrap(),
        ));
        assert_eq!(
            same_curve(&g, curve, whole, &mut Decider::default()),
            Outcome::Proven(Apart)
        );
        let position = g.curve(curve).parameter_origin(&g);
        let behind = position.plus(&position.minus(&pi([0, 0, 0]).to_real()).scaled(&rr(-2)));
        let point = closed(&mut g, behind, &supports);
        assert_eq!(
            on_curve(&g, curve, point, &mut Decider::default()),
            Outcome::Proven(Apart)
        );
        coincident(on_curve(&g, curve, singular[0], &mut Decider::default()));
    }
    let (g, _, result) = section(
        plane(pi([0, 0, 0]), vi([1, 0, -1])),
        cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1)),
    );
    let SurfacePair::Meets(parts) = result else {
        panic!("expected tangent generator")
    };
    let [
        Component::Curve {
            curve,
            contact: Contact::Tangent,
            ..
        },
    ] = parts.as_slice()
    else {
        panic!("expected one tangent ray")
    };
    let curve = *curve;
    let Curve::Intersection(definition) = g.curve(curve) else {
        panic!("a ray retains its nappe definition")
    };
    let tangent = tangent_at(&g, curve, definition.witness, &mut Decider::default()).unwrap();
    positive_multiple(&tangent[1], &vi([1, 0, 1]).to_real());
}

#[test]
fn torus_sections_keep_concentric_and_axial_components_distinct() {
    let t = torus(pi([0, 0, 0]), n(3), n(1));
    circles(
        axis_plane(2, r("1/2")),
        t.clone(),
        &[
            (
                p(["0", "0", "1/2"]).to_real(),
                Real::from(r("39/4")) + rr(3) * root(&n(3)),
                Contact::Crossing,
            ),
            (
                p(["0", "0", "1/2"]).to_real(),
                Real::from(r("39/4")) - rr(3) * root(&n(3)),
                Contact::Crossing,
            ),
        ],
        &[],
    );
    circles(
        axis_plane(1, n(0)),
        t.clone(),
        &[
            (pi([3, 0, 0]).to_real(), rr(1), Contact::Crossing),
            (pi([-3, 0, 0]).to_real(), rr(1), Contact::Crossing),
        ],
        &[],
    );
    circles(
        axis_plane(2, n(1)),
        t.clone(),
        &[(pi([0, 0, 1]).to_real(), rr(9), Contact::Tangent)],
        &[],
    );
    let (_, _, result) = section(axis_plane(2, n(2)), t.clone());
    assert_eq!(result, SurfacePair::Disjoint);
    let (g, _, result) = section(axis_plane(0, n(4)), t);
    let SurfacePair::Meets(parts) = result else {
        panic!("expected support tangency")
    };
    let [Component::Point { point }] = parts.as_slice() else {
        panic!("expected isolated point")
    };
    point_eq(&g.position(*point), &pi([4, 0, 0]).to_real());
}

#[test]
fn shared_sphere_cone_and_cylinder_have_exact_nappe_sections() {
    let c = cone(pi([0, 0, 0]), vi([0, 0, 2]), r("3/4"));
    for reversed in [false, true] {
        let y = cyl(pi([8, 0, 5]), vi([2, 0, 0]), n(3));
        let (mut g, supports, answer) = if reversed {
            section(y, c.clone())
        } else {
            section(c.clone(), y)
        };
        let SurfacePair::Meets(parts) = answer else {
            panic!("expected two ellipses, got {answer:?}")
        };
        let [first, second] = parts.as_slice() else {
            panic!("expected two components, got {parts:?}")
        };
        let opposite_nappe = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4")));
        let mut shared = None;
        let mut dec = Decider::default();
        for x in [-6, 6] {
            let witness = explicit(&mut g, pi([x, 0, 8]));
            let opposite = explicit(&mut g, pi([-x, 0, 8]));
            let raw = g.add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: supports,
                witness,
            }));
            assert_eq!(
                curve_form(&g, raw, &mut dec).unwrap_err().code,
                "intersect.unsupported-curve"
            );
            assert!(matches!(
                on_curve(&g, raw, opposite, &mut dec),
                Outcome::Refused(error) if error.code == "intersect.unsupported-curve"
            ));
        }
        for (index, part) in [first, second].into_iter().enumerate() {
            let Component::Curve {
                curve,
                contact: Contact::Crossing,
                singular,
            } = part
            else {
                panic!("expected a crossing ellipse, got {part:?}")
            };
            let [a, b] = singular.as_slice() else {
                panic!("expected two shared singularities")
            };
            if let Some(nodes) = shared {
                assert_eq!([*a, *b], nodes);
            }
            shared = Some([*a, *b]);
            for &node in singular {
                let point = g.position(node);
                real_eq(&point.x, &rr(0));
                real_eq(&point.y.square(), &Real::from(r("144/25")));
                real_eq(&point.z, &Real::from(r("16/5")));
                coincident(on_curve(&g, *curve, node, &mut dec));
            }
            real_eq(&(&g.position(*a).y + &g.position(*b).y), &rr(0));
            let Curve::Ellipse(ellipse) = g.curve(*curve) else {
                panic!("expected a native exact ellipse")
            };
            let x = if index == 0 { "-9/4" } else { "9/4" };
            point_eq(&ellipse.center, &Point3::new(r(x).into(), rr(0), rr(5)));
            real_eq(&ellipse.major_sq, &r("369/16").into());
            real_eq(&ellipse.minor_sq, &rr(9));
            let sample = exact(arc_point(&g, *curve, None, None, &mut dec));
            for support in supports {
                coincident(g.side_of(support, &sample, &mut dec));
            }
            let point = closed(&mut g, sample, &supports);
            coincident(on_curve(&g, *curve, point, &mut dec));
            for framed in [false, true] {
                let hit = if framed {
                    intersect_curve_surface_framed
                } else {
                    intersect_curve_surface
                };
                assert!(matches!(
                    exact(hit(&mut g, *curve, opposite_nappe, &mut dec)),
                    CurveSurface::Disjoint
                ));
            }
        }
    }

    // A factor on the opposite nappe must not appear in the answer.
    let (g, supports, answer) = section(c, cyl(pi([0, 0, 5]), vi([5, 0, 12]), n(3)));
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected one positive-nappe component, got {answer:?}")
    };
    let [
        Component::Curve {
            curve,
            contact: Contact::Crossing,
            singular,
        },
    ] = parts.as_slice()
    else {
        panic!("expected only the positive-nappe ellipse, got {parts:?}")
    };
    assert!(singular.is_empty());
    assert!(matches!(g.curve(*curve), Curve::Ellipse(_)));
    let mut dec = Decider::default();
    let point = exact(arc_point(&g, *curve, None, None, &mut dec));
    assert_eq!(
        dec.sign(&point.z),
        Outcome::Proven(catallax_numbers::StrictSign::Positive)
    );
    for support in supports {
        coincident(g.side_of(support, &point, &mut dec));
    }
}

#[test]
fn shared_sphere_rational_factor_selection_works_after_deadline() {
    let height = (rr(3) * root(&n(10)) - rr(5)) * Real::from(r("4/5"));
    let point = Point3::new(&height * &Real::from(r("3/4")), rr(0), height);
    for direction in [1, -1] {
        for reversed in [false, true] {
            for raw_first in [false, true] {
                let mut g = GeomStore::new();
                let c = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")));
                let y = g.add_surface(cyl(pi([0, 0, 5]), vi([direction, 0, 3 * direction]), n(3)));
                let [a, b] = if reversed { [y, c] } else { [c, y] };
                let witness = g.add_point(PointDef::Explicit(point.clone()));
                let raw = g.add_curve(Curve::Intersection(IntersectionCurve {
                    surfaces: [a, b],
                    witness,
                }));
                if raw_first {
                    assert!(matches!(
                        curve_form(&g, raw, &mut expired()).unwrap(),
                        CurveForm::Ellipse { .. }
                    ));
                }
                for mut dec in [expired(), Decider::default(), expired()] {
                    let SurfacePair::Meets(parts) =
                        exact(intersect_surfaces(&mut g, a, b, &mut dec))
                    else {
                        panic!("expected the retained ellipse");
                    };
                    let [Component::Curve { curve, .. }] = parts.as_slice() else {
                        panic!("expected one curve component");
                    };
                    assert!(matches!(g.curve(*curve), Curve::Ellipse(_)));
                    coincident(on_curve(&g, *curve, witness, &mut Decider::default()));
                    assert!(matches!(
                        curve_form(&g, raw, &mut dec).unwrap(),
                        CurveForm::Ellipse { .. }
                    ));
                }
            }
        }
    }
}

#[test]
fn shared_sphere_raw_ellipse_proof_survives_replay_and_handover() {
    let (mut g, surfaces, answer) = section(
        cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")),
        cyl(pi([0, 0, 5]), vi([5, 0, 12]), n(3)),
    );
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected a shared-sphere ellipse");
    };
    let [Component::Curve { curve, .. }] = parts.as_slice() else {
        panic!("expected one ellipse");
    };
    let alias = g.add_curve(g.curve(*curve).clone());
    let native_alias = g.add_curve(g.curve(*curve).clone());
    let witness = explicit(&mut g, p(["21/8", "0", "7/2"]));
    let raw = g.add_curve(Curve::Intersection(IntersectionCurve { surfaces, witness }));
    let target = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4")));
    let queries = [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ];
    for hit in queries {
        assert_eq!(
            exact(hit(&mut g, alias, target, &mut expired())),
            CurveSurface::Contained
        );
    }
    let mut fork = g.clone();
    fork.journal_begin();
    for (source, alias) in [(raw, alias), (*curve, native_alias)] {
        let Outcome::ProvenCoincident(proof) =
            same_curve(&fork, alias, source, &mut Decider::default())
        else {
            panic!("expected coincident ellipse definitions");
        };
        fork.record_fact(Fact {
            kind: FactKind::Coincident,
            a: GeomKey::Curve(alias),
            b: GeomKey::Curve(source),
            at: None,
            origin: FactOrigin::Proof(proof.proof),
        });
    }
    g.replay(&fork.journal_end());
    let mut dec = Decider::default();
    let saved = catallax_numbers::transfer::encode(&g, &mut dec).unwrap();
    let mut restored: GeomStore = catallax_numbers::transfer::decode(&saved, &mut dec).unwrap();
    for store in [&mut g, &mut restored] {
        for handle in [alias, native_alias, raw, *curve] {
            for hit in queries {
                assert_eq!(
                    exact(hit(store, handle, target, &mut expired())),
                    CurveSurface::Disjoint
                );
            }
        }
    }
}

#[test]
fn shared_sphere_ellipse_proof_upgrades_existing_equality() {
    let (mut g, surfaces, answer) = section(
        cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")),
        cyl(pi([0, 0, 5]), vi([5, 0, 12]), n(3)),
    );
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected a shared-sphere ellipse");
    };
    let [Component::Curve { curve, .. }] = parts.as_slice() else {
        panic!("expected one ellipse");
    };
    let alias = g.add_curve(g.curve(*curve).clone());
    let witness = explicit(&mut g, p(["21/8", "0", "7/2"]));
    let raw = g.add_curve(Curve::Intersection(IntersectionCurve { surfaces, witness }));
    let equality = Fact {
        kind: FactKind::Coincident,
        a: GeomKey::Curve(alias),
        b: GeomKey::Curve(raw),
        at: None,
        origin: FactOrigin::Proof(catallax_numbers::ZeroProof::Algebraic),
    };
    g.record_fact(equality);
    let mut dec = Decider::default();
    let Outcome::ProvenCoincident(proof) = same_curve(&g, alias, raw, &mut dec) else {
        panic!("expected the recorded equality");
    };
    g.record_fact(Fact {
        origin: FactOrigin::Proof(proof.proof),
        ..equality
    });

    let target = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4")));
    assert_eq!(
        exact(intersect_curve_surface(&mut g, alias, target, &mut dec)),
        CurveSurface::Disjoint
    );
}

#[test]
fn standalone_shared_sphere_ellipse_transforms_use_carrier_containment() {
    let (mut g, _, answer) = section(
        cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")),
        cyl(pi([0, 0, 5]), vi([5, 0, 12]), n(3)),
    );
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected a shared-sphere ellipse");
    };
    let [Component::Curve { curve, .. }] = parts.as_slice() else {
        panic!("expected one ellipse");
    };
    let reversed = cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4"));
    let target = g.add_surface(reversed.clone());
    let mut dec = Decider::default();
    assert_eq!(
        exact(intersect_curve_surface(&mut g, *curve, target, &mut dec)),
        CurveSurface::Disjoint
    );

    let pose = Pose::from_rational(Rotation::identity(), vi([0, 0, 7]));
    let map = Isometry::from(&pose);
    for (ellipse, target) in [
        (
            g.curve(*curve).transformed(&pose),
            reversed.transformed(&pose),
        ),
        (map.curve(g.curve(*curve)), map.surface(&reversed)),
    ] {
        let ellipse = g.add_curve(ellipse.unwrap());
        let target = g.add_surface(target);
        for query in [
            intersect_curve_surface,
            intersect_curve_surface_framed,
            intersect_curve_surface_with_line_parameter,
        ] {
            assert_eq!(
                exact(query(&mut g, ellipse, target, &mut dec)),
                CurveSurface::Contained
            );
        }
    }
}

#[test]
fn shared_sphere_tangent_generator_is_a_ray_distinct_from_the_ellipse() {
    let c = cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4"));
    let y = cyl(pi([0, 0, 5]), vi([3, 0, 4]), n(3));
    let (mut g, supports, answer) = section(c, y);
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected a ray and an ellipse, got {answer:?}")
    };
    let [
        Component::Curve {
            curve: ray,
            contact: Contact::Tangent,
            singular: ray_points,
        },
        Component::Curve {
            curve: ellipse,
            contact: Contact::Crossing,
            singular: ellipse_points,
        },
    ] = parts.as_slice()
    else {
        panic!("expected a tangent ray and a crossing ellipse, got {parts:?}")
    };
    let [node, apex] = ray_points.as_slice() else {
        panic!("expected the node and apex on the ray")
    };
    assert_eq!(ellipse_points.as_slice(), &[*node]);
    point_eq(
        &g.position(*node),
        &Point3::new(r("12/5").into(), rr(0), r("16/5").into()),
    );
    point_eq(&g.position(*apex), &pi([0, 0, 0]).to_real());
    let mut dec = Decider::default();
    assert!(matches!(g.curve(*ray), Curve::Ray(_)));
    let CurveForm::Line { origin, dir } = curve_form(&g, *ray, &mut dec).unwrap() else {
        panic!("expected the ray's line carrier");
    };
    point_eq(&origin, &Point3::origin());
    positive_multiple(&dir, &vi([3, 0, 4]).into());
    coincident(on_curve(&g, *ray, *apex, &mut dec));
    coincident(on_curve(&g, *ray, *node, &mut dec));
    coincident(on_curve(&g, *ellipse, *node, &mut dec));
    let on_generator = closed(&mut g, pi([3, 0, 4]).to_real(), &supports);
    coincident(on_curve(&g, *ray, on_generator, &mut dec));
    let raw_ray = g.add_curve(Curve::Intersection(IntersectionCurve {
        surfaces: supports,
        witness: on_generator,
    }));
    assert_eq!(
        curve_form(&g, raw_ray, &mut dec).unwrap_err().code,
        "intersect.unsupported-curve"
    );
    assert_eq!(
        on_curve(&g, *ellipse, on_generator, &mut dec),
        Outcome::Proven(Apart)
    );
    let negative = explicit(&mut g, pi([-3, 0, -4]));
    assert_eq!(
        on_curve(&g, *ray, negative, &mut dec),
        Outcome::Proven(Apart)
    );
    let on_ellipse = exact(arc_point(&g, *ellipse, None, None, &mut dec));
    let point = closed(&mut g, on_ellipse, &supports);
    assert_eq!(on_curve(&g, *ray, point, &mut dec), Outcome::Proven(Apart));

    let target = g.add_surface(cone(pi([-3, 0, -4]), vi([0, 0, 1]), r("3/4")));
    let away = g.add_surface(cone(pi([-3, 0, -4]), vi([0, 0, -1]), r("3/4")));
    let partial = g.add_surface(cone(pi([3, 0, 4]), vi([0, 0, 1]), r("3/4")));
    let apex_only = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4")));
    let witness = explicit(&mut g, p(["-15/4", "0", "5"]));
    let raw_ellipse = g.add_curve(Curve::Intersection(IntersectionCurve {
        surfaces: supports,
        witness,
    }));
    coincident(on_curve(&g, raw_ellipse, *node, &mut dec));
    for outside in [*apex, on_generator] {
        assert_eq!(
            on_curve(&g, raw_ellipse, outside, &mut dec),
            Outcome::Proven(Apart)
        );
    }
    let line = g.add_curve(Curve::Line(Line {
        origin: Point3::origin(),
        dir: vi([3, 0, 4]).into(),
    }));
    assert_eq!(same_curve(&g, *ray, line, &mut dec), Outcome::Proven(Apart));
    let behind = g.add_surface(plane(pi([0, 0, -4]), vi([0, 0, 1])));
    for hit in [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ] {
        let apex_plane = g.add_surface(plane(pi([0, 0, 0]), vi([0, 0, 1])));
        for (curve, expected) in [(*ray, Contact::Tangent), (line, Contact::Crossing)] {
            let CurveSurface::Meets(hits) = exact(hit(&mut g, curve, apex_plane, &mut dec)) else {
                panic!("expected a hit at the apex");
            };
            let [at] = hits.as_slice() else {
                panic!("expected only the apex");
            };
            assert_eq!(at.contact, expected);
            point_eq(&g.position(at.point), &Point3::origin());
        }
        assert_eq!(
            exact(hit(&mut g, *ray, behind, &mut dec)),
            CurveSurface::Disjoint
        );
        assert!(matches!(
            exact(hit(&mut g, *ray, target, &mut dec)),
            CurveSurface::Contained
        ));
        assert!(matches!(
            exact(hit(&mut g, *ray, away, &mut dec)),
            CurveSurface::Disjoint
        ));
        for curve in [*ellipse, raw_ellipse] {
            assert!(matches!(
                exact(hit(&mut g, curve, apex_only, &mut dec)),
                CurveSurface::Disjoint
            ));
        }
        let CurveSurface::Meets(hits) = exact(hit(&mut g, *ray, apex_only, &mut dec)) else {
            panic!("expected the common apex");
        };
        let [at] = hits.as_slice() else {
            panic!("expected a single apex hit");
        };
        point_eq(&g.position(at.point), &Point3::origin());
        assert_eq!(at.contact, Contact::Tangent);
        let mut repeat = Decider::default();
        let CurveSurface::Meets(hits) = exact(hit(&mut g, *ray, apex_only, &mut repeat)) else {
            panic!("expected the repeated apex hit");
        };
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].contact, Contact::Tangent);
        assert_eq!(repeat.stats().coincident_fact, 1);
        for (curve, surface) in [(*ray, partial), (line, target)] {
            assert_eq!(
                hit(&mut g, curve, surface, &mut dec).unwrap_err().code,
                "intersect.partial-containment-required"
            );
        }
    }
}

#[test]
fn existing_circle_and_plane_cone_ellipse_keep_carrier_containment() {
    let (mut g, _, answer) = section(
        plane(p(["0", "0", "32/17"]), vi([-20, 0, 17])),
        cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")),
    );
    let SurfacePair::Meets(parts) = answer else {
        panic!("expected an ellipse");
    };
    let [Component::Curve { curve: ellipse, .. }] = parts.as_slice() else {
        panic!("expected one curve");
    };
    let circle = g.add_curve(Curve::Circle(Circle {
        center: pi([0, 0, 4]).into(),
        normal: vi([0, 0, 1]).into(),
        radius_sq: rr(9),
        ref_dir: vi([1, 0, 0]).into(),
    }));
    let target = g.add_surface(cone(pi([0, 0, 0]), vi([0, 0, -1]), r("3/4")));
    let queries = [
        intersect_curve_surface,
        intersect_curve_surface_framed,
        intersect_curve_surface_with_line_parameter,
    ];
    for hit in queries {
        assert_eq!(
            exact(hit(&mut g, circle, target, &mut Decider::default())),
            CurveSurface::Contained
        );
    }
    for (origin, rescale) in [([0, 0, -5], false), ([0, 0, -5], true), ([5, 0, 7], true)] {
        let mut g = g.clone();
        let Surface::Cylinder(mut cylinder) = cyl(pi(origin), vi([5, 0, 12]), n(3)) else {
            unreachable!();
        };
        if rescale {
            cylinder.axis = cylinder.axis.scaled(&(rr(1) + root(&n(2))));
        }
        let cylinder = g.add_surface(Surface::Cylinder(cylinder));
        g.record_fact(Fact {
            kind: FactKind::Incident,
            a: GeomKey::Curve(*ellipse),
            b: GeomKey::Surface(cylinder),
            at: None,
            origin: FactOrigin::Construction("test.fixture"),
        });
        for hit in queries {
            assert_eq!(
                exact(hit(&mut g, *ellipse, target, &mut expired())),
                CurveSurface::Contained
            );
        }
    }
}

#[test]
fn translated_generator_and_ellipse_hits_use_the_selected_component() {
    let offset = root(&n(2));
    let Surface::Cone(mut c) = cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")) else {
        unreachable!();
    };
    let Surface::Cylinder(mut y) = cyl(pi([0, 0, 5]), vi([3, 0, 4]), n(3)) else {
        unreachable!();
    };
    c.apex.y = offset.clone();
    y.origin.y = offset.clone();
    let c = Surface::Cone(c);
    for axis in [y.axis.clone(), y.axis.scaled(&rr(-1))] {
        let mut y = y.clone();
        y.axis = axis;
        let y = Surface::Cylinder(y);
        for (a, b) in [(&c, &y), (&y, &c)] {
            let (mut g, supports, answer) = section(a.clone(), b.clone());
            let SurfacePair::Meets(parts) = answer else {
                panic!("expected a ray and an ellipse");
            };
            let [
                Component::Curve { curve: ray, .. },
                Component::Curve { curve: ellipse, .. },
            ] = parts.as_slice()
            else {
                panic!("expected two curve components");
            };
            let witness = g.add_point(PointDef::Explicit(Point3::new(
                r("-15/4").into(),
                offset.clone(),
                rr(5),
            )));
            let raw_ellipse = g.add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: supports,
                witness,
            }));
            let generator_witness = g.add_point(PointDef::Explicit(Point3::new(
                rr(3),
                offset.clone(),
                rr(4),
            )));
            let raw_generator = g.add_curve(Curve::Intersection(IntersectionCurve {
                surfaces: supports,
                witness: generator_witness,
            }));
            assert_eq!(
                curve_form(&g, raw_generator, &mut Decider::default())
                    .unwrap_err()
                    .code,
                "intersect.unsupported-curve"
            );
            let ellipse_plane = g.add_surface(plane(p(["40/3", "0", "0"]), vi([12, 0, 41])));
            let ray_plane = g.add_surface(plane(pi([0, 0, 0]), vi([4, 0, -3])));
            let expected = Point3::new(r("12/5").into(), offset.clone(), r("16/5").into());
            for hit in [
                intersect_curve_surface,
                intersect_curve_surface_framed,
                intersect_curve_surface_with_line_parameter,
            ] {
                for (curve, target) in [
                    (*ray, ellipse_plane),
                    (*ellipse, ray_plane),
                    (raw_ellipse, ray_plane),
                ] {
                    let CurveSurface::Meets(hits) =
                        exact(hit(&mut g, curve, target, &mut Decider::default()))
                    else {
                        panic!("expected the selected component to meet the plane");
                    };
                    let [at] = hits.as_slice() else {
                        panic!("expected a single hit at the shared node");
                    };
                    point_eq(&g.position(at.point), &expected);
                }
            }
        }
    }
}

#[test]
fn translated_single_ellipse_uses_the_retained_factor() {
    let offset = root(&n(2));
    let Surface::Cone(mut c) = cone(pi([0, 0, 0]), vi([0, 0, 1]), r("3/4")) else {
        unreachable!();
    };
    let Surface::Cylinder(mut y) = cyl(pi([0, 0, 5]), vi([5, 0, 12]), n(3)) else {
        unreachable!();
    };
    c.apex.y = offset.clone();
    y.origin.y = offset.clone();
    let c = Surface::Cone(c);
    let y = Surface::Cylinder(y);
    for (a, b) in [(&c, &y), (&y, &c)] {
        let (mut g, supports, answer) = section(a.clone(), b.clone());
        let SurfacePair::Meets(parts) = answer else {
            panic!("expected the positive-nappe ellipse");
        };
        let [Component::Curve { curve: ellipse, .. }] = parts.as_slice() else {
            panic!("expected one curve component");
        };
        let witness = g.add_point(PointDef::Explicit(Point3::new(
            r("21/8").into(),
            offset.clone(),
            r("7/2").into(),
        )));
        coincident(on_curve(&g, *ellipse, witness, &mut Decider::default()));
        let raw = g.add_curve(Curve::Intersection(IntersectionCurve {
            surfaces: supports,
            witness,
        }));
        let target = g.add_surface(plane(p(["0", "0", "448/113"]), vi([20, 0, 113])));
        let mut dec = Decider::default();
        assert!(matches!(
            exact(intersect_curve_surface(&mut g, raw, target, &mut dec)),
            CurveSurface::Contained
        ));
        assert!(matches!(
            exact(intersect_curve_surface_framed(
                &mut g, raw, target, &mut dec
            )),
            CurveSurface::Contained
        ));
        assert!(matches!(
            exact(intersect_curve_surface_with_line_parameter(
                &mut g, raw, target, &mut dec,
            )),
            CurveSurface::Contained
        ));
    }
}

#[test]
fn coaxial_cone_and_torus_pairs_reduce_to_exact_circles() {
    let c = cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1));
    let t = torus(pi([0, 0, 0]), n(3), n(1));
    circles(
        c.clone(),
        zc(2),
        &[(pi([0, 0, 2]).to_real(), rr(4), Contact::Crossing)],
        &[],
    );
    circles(
        c.clone(),
        sphere(pi([0, 0, 3]), n(3)),
        &[(pi([0, 0, 3]).to_real(), rr(9), Contact::Crossing)],
        &[pi([0, 0, 0]).to_real()],
    );
    circles(
        c.clone(),
        cone(pi([0, 0, 4]), vi([0, 0, -1]), n(1)),
        &[(pi([0, 0, 2]).to_real(), rr(4), Contact::Crossing)],
        &[],
    );
    circles(
        c,
        torus(pi([0, 0, 3]), n(3), n(1)),
        &[
            (
                Point3::new(rr(0), rr(0), rr(3) + root(&n(2)) / rr(2)),
                Real::from(r("19/2")) + rr(3) * root(&n(2)),
                Contact::Crossing,
            ),
            (
                Point3::new(rr(0), rr(0), rr(3) - root(&n(2)) / rr(2)),
                Real::from(r("19/2")) - rr(3) * root(&n(2)),
                Contact::Crossing,
            ),
        ],
        &[],
    );
    circles(
        cyl(pi([0, 0, 0]), vi([0, 0, 1]), r("7/2")),
        t.clone(),
        &[
            (
                Point3::new(rr(0), rr(0), root(&n(3)) / rr(2)),
                Real::from(r("49/4")),
                Contact::Crossing,
            ),
            (
                Point3::new(rr(0), rr(0), -root(&n(3)) / rr(2)),
                Real::from(r("49/4")),
                Contact::Crossing,
            ),
        ],
        &[],
    );
    circles(
        sphere(pi([0, 0, 0]), n(3)),
        t.clone(),
        &[
            (
                Point3::new(rr(0), rr(0), root(&n(35)) / rr(6)),
                Real::from(r("289/36")),
                Contact::Crossing,
            ),
            (
                Point3::new(rr(0), rr(0), -root(&n(35)) / rr(6)),
                Real::from(r("289/36")),
                Contact::Crossing,
            ),
        ],
        &[],
    );
    circles(
        t.clone(),
        torus(pi([0, 0, 1]), n(3), n(1)),
        &[
            (
                p(["0", "0", "1/2"]).to_real(),
                Real::from(r("39/4")) + rr(3) * root(&n(3)),
                Contact::Crossing,
            ),
            (
                p(["0", "0", "1/2"]).to_real(),
                Real::from(r("39/4")) - rr(3) * root(&n(3)),
                Contact::Crossing,
            ),
        ],
        &[],
    );
    circles(
        t,
        torus(pi([0, 0, 0]), n(4), n(1)),
        &[
            (
                Point3::new(rr(0), rr(0), root(&n(3)) / rr(2)),
                Real::from(r("49/4")),
                Contact::Crossing,
            ),
            (
                Point3::new(rr(0), rr(0), -root(&n(3)) / rr(2)),
                Real::from(r("49/4")),
                Contact::Crossing,
            ),
        ],
        &[],
    );
}

#[test]
fn sphere_inside_tube_and_meridian_tangency_are_certified() {
    let t = torus(pi([0, 0, 0]), n(3), n(1));
    for center in [pi([3, 0, 0]), pi([0, 0, 5]), pi([9, 0, 0])] {
        let (_, _, result) = section(sphere(center, r("1/2")), t.clone());
        assert_eq!(result, SurfacePair::Disjoint);
    }
    circles(
        sphere(pi([3, 0, 0]), n(1)),
        t,
        &[(pi([3, 0, 0]).to_real(), rr(1), Contact::Tangent)],
        &[],
    );
}

#[test]
fn torus_line_contact_uses_the_first_nonzero_derivative() {
    let mut g = GeomStore::new();
    let origin = p(["12/5", "0", "4/5"]);
    let direction = vi([-4, 10, -3]);
    let curve = g.add_curve(Curve::Line(
        Line::new(
            origin.clone().into(),
            direction.clone().into(),
            &mut catallax_numbers::Decider::default(),
        )
        .unwrap(),
    ));
    let surface = g.add_surface(torus(pi([0, 0, 0]), n(3), n(1)));
    // F(origin+t*direction) = t^3 (15625 t - 6000): both roots cross.
    let CurveSurface::Meets(hits) = exact(intersect_curve_surface(
        &mut g,
        curve,
        surface,
        &mut Decider::default(),
    )) else {
        panic!("expected two hits")
    };
    assert_eq!(hits.len(), 2);
    for (hit, t) in hits.iter().zip([r("0"), r("48/125")]) {
        assert_eq!(hit.contact, Contact::Crossing);
        point_eq(
            &g.position(hit.point),
            &origin.plus(&direction.scaled(&t)).to_real(),
        );
    }
}

#[test]
fn circle_results_are_covariant_under_generated_rational_poses() {
    let mut rng = Rng(0x434f4e4943);
    for _ in 0..16 {
        let pose = rng.pose();
        let a = cone(pi([0, 0, 0]), vi([0, 0, 1]), n(1)).transformed(&pose);
        let b = cyl(pi([0, 0, 0]), vi([0, 0, -1]), n(2)).transformed(&pose);
        let expected = pose.apply_point(&pi([0, 0, 2]).to_real());
        circles(
            a.clone(),
            b.clone(),
            &[(expected.clone(), rr(4), Contact::Crossing)],
            &[],
        );
        circles(b, a, &[(expected, rr(4), Contact::Crossing)], &[]);
    }
}
