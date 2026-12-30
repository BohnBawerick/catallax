use super::*;
use numerical::NumericalNativeTrim;

fn curve(controls: Vec<Point3>, end: Rational) -> BSplineCurve {
    let knots = std::iter::repeat_n(q("-1"), 4)
        .chain(std::iter::repeat_n(end, 4))
        .collect();
    BSplineCurve::new(
        3,
        knots,
        controls,
        vec![Real::one(); 4],
        &mut Decider::default(),
    )
    .unwrap()
}

fn input() -> (NumericalDefinition, Vec<NumericalNativeTrim>) {
    let mut definition = tube();
    let coefficients = [q("2"), q("-7/2"), q("9/2"), q("-1")];
    let edge = &mut definition.edges[0];
    let ends = edge
        .vertices
        .map(|i| definition.vertices[i].position.clone());
    let controls = coefficients
        .iter()
        .map(|c| {
            let p: [Rational; 3] =
                std::array::from_fn(|i| &ends[0][i] + &(c * &(&ends[1][i] - &ends[0][i])));
            Point3::new(
                p[0].clone().into(),
                p[1].clone().into(),
                p[2].clone().into(),
            )
        })
        .collect();
    edge.curve = Curve::BSpline(curve(controls, q("2")));
    edge.parameters = [q("0"), q("1")];
    let key = edge.key.clone();
    let mut bindings = Vec::new();
    for face in &definition.faces {
        for (boundary, row) in face.loops.iter().enumerate() {
            for (use_index, used) in row.iter().enumerate() {
                if used.edge != 0 {
                    continue;
                }
                let mut ends = used.uv.clone();
                if used.sense == Sense::Reversed {
                    ends.reverse();
                }
                let controls = coefficients
                    .iter()
                    .map(|c| {
                        let p: [Rational; 2] = std::array::from_fn(|i| {
                            &ends[0][i] + &(c * &(&ends[1][i] - &ends[0][i]))
                        });
                        Point3::new(
                            p[0].clone().into(),
                            p[1].clone().into(),
                            Real::from(2).sqrt(),
                        )
                    })
                    .collect();
                bindings.push(NumericalNativeTrim {
                    tag: catallax_topology::numerical::CopyTag::Independent,
                    face: face.key.clone(),
                    boundary,
                    use_index,
                    edge: key.clone(),
                    curve: curve(controls, q("2")),
                });
            }
        }
    }
    assert_eq!(bindings.len(), 2);
    (definition, bindings)
}

fn controls() -> NumericalOptions {
    NumericalOptions {
        tolerance_mm: q("1e-7"),
        vertex_tolerance_mm: None,
    }
}

fn linear_native(ends: &[[Rational; 2]; 2], spike: bool, dec: &mut Decider) -> BSplineCurve {
    let ts = [q("0"), q("1/32"), q("1/16"), q("3/32"), q("1")];
    let direction: [Rational; 2] = std::array::from_fn(|i| &ends[1][i] - &ends[0][i]);
    let offset = q("1e-4");
    let points = ts
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let mut p: [Rational; 2] =
                std::array::from_fn(|axis| &ends[0][axis] + &(t * &direction[axis]));
            if spike && i == 2 {
                p[0] = &p[0] - &(&direction[1] * &offset);
                p[1] = &p[1] + &(&direction[0] * &offset);
            }
            let [x, y] = p;
            Point3::new(x.into(), y.into(), Real::zero())
        })
        .collect();
    let knots = std::iter::once(q("0"))
        .chain(ts)
        .chain(std::iter::once(q("1")))
        .collect();
    BSplineCurve::new(1, knots, points, vec![Real::one(); 5], dec).unwrap()
}

#[test]
fn exact_exact_distance_pair_keeps_its_knot_grid_in_a_mixed_body() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let mut definition = tube();
        let numerical_face = definition
            .faces
            .iter()
            .position(|face| {
                face.loops.len() == 1
                    && face.loops[0].len() == 4
                    && face.loops[0].iter().all(|trim| trim.edge != 0)
            })
            .unwrap();
        let points: [Point3; 4] = std::array::from_fn(|i| {
            let trim = &definition.faces[numerical_face].loops[0][i];
            let edge = &definition.edges[trim.edge];
            let vertex = edge.vertices[usize::from(trim.sense == Sense::Reversed)];
            let [x, y, z] = definition.vertices[vertex].position.clone();
            Point3::new(x.into(), y.into(), z.into())
        });
        let [p0, p1, p2, p3] = points;
        let mut dec = Decider::default();
        let carrier = BSplineSurface::new(
            [1, 1],
            std::array::from_fn(|_| vec![q("0"), q("0"), q("1"), q("1")]),
            [2, 2],
            vec![p0, p3, p1, p2],
            vec![Real::one(); 4],
            &mut dec,
        )
        .unwrap();
        let atlases =
            catallax_shapes::RationalAtlas::partition(carrier, [false, false], &mut dec).unwrap();
        let [atlas]: [_; 1] = atlases.try_into().unwrap();
        definition.faces[numerical_face].surface =
            Surface::BSpline(SplineSupport::RationalAtlas(atlas));
        let corners = [
            [q("0"), q("0")],
            [q("1"), q("0")],
            [q("1"), q("1")],
            [q("0"), q("1")],
        ];
        for (i, trim) in definition.faces[numerical_face].loops[0]
            .iter_mut()
            .enumerate()
        {
            trim.uv = [corners[i].clone(), corners[(i + 1) % 4].clone()];
        }
        let key = definition.faces[numerical_face].key.clone();
        let mut bindings = Vec::new();
        let mut target = None;
        for (face_index, face) in definition.faces.iter().enumerate() {
            for (boundary, row) in face.loops.iter().enumerate() {
                for (use_index, trim) in row.iter().enumerate() {
                    if trim.edge != 0 && face_index != numerical_face {
                        continue;
                    }
                    let mut ends = trim.uv.clone();
                    if trim.sense == Sense::Reversed {
                        ends.reverse();
                    }
                    if face_index == 0 && trim.edge == 0 {
                        target = Some((bindings.len(), ends.clone()));
                    }
                    bindings.push(NumericalNativeTrim {
                        tag: catallax_topology::numerical::CopyTag::Independent,
                        face: face.key.clone(),
                        boundary,
                        use_index,
                        edge: definition.edges[trim.edge].key.clone(),
                        curve: linear_native(&ends, false, &mut dec),
                    });
                }
            }
        }
        let body = numerical::build_with_sampled_carriers(
            definition,
            bindings,
            std::collections::BTreeSet::from([key]),
            controls(),
            &mut dec,
        )
        .unwrap();
        let encoded = catallax_numbers::transfer::encode(&body, &mut dec).unwrap();
        let body: numerical::NumericalBody =
            catallax_numbers::transfer::decode(&encoded, &mut dec).unwrap();
        assert_eq!(
            catallax_numbers::transfer::encode(&body, &mut dec).unwrap(),
            encoded
        );
        let (slot, ends) = target.unwrap();
        let mut changed = body.native_trims().to_vec();
        changed[slot].curve = linear_native(&ends, true, &mut dec);
        let refusal = body
            .rebuild_with_native_trims(body.definition().clone(), changed, controls(), &mut dec)
            .unwrap_err();
        assert_eq!(refusal.code, "numbers.numerical-tolerance-exceeded");
    });
    assert!(!work.exhausted, "{work:?}");
}

#[test]
fn native_curves_survive_rebuild_vertex_repair_and_support_edit() {
    let ((), work) = with_operation_budget(20_000_000, || {
        let (definition, bindings) = input();
        let original = definition.vertices[0].position.clone();
        let mut dec = Decider::default();
        let body =
            numerical::build_with_native_trims(definition, bindings.clone(), controls(), &mut dec)
                .unwrap();
        let rebuilt = body
            .rebuild(body.definition().clone(), controls(), &mut dec)
            .unwrap();
        let mut moved = original.clone();
        moved[2] = &moved[2] + &q("1e-8");
        let repaired = rebuilt
            .repair_vertex("v0", moved.clone(), &mut dec)
            .unwrap();
        assert_eq!(repaired.evidence().repairs().len(), 1);
        assert_eq!(repaired.definition().vertices[0].position, moved);
        assert_eq!(repaired.source_definition().vertices[0].position, original);
        let face = &repaired.definition().faces[0];
        let Surface::Plane(mut plane) = face.surface.clone() else {
            panic!("plane");
        };
        plane.origin.z = &plane.origin.z + &Real::from(q("1e-8"));
        let edited = repaired
            .replace_surface(&face.key, Surface::Plane(plane), &mut dec)
            .unwrap();
        assert_eq!(edited.history().len(), 3);
        assert_eq!(edited.counts().edges, 24);
        for stage in edited.history() {
            assert_eq!(stage.native_trims.len(), bindings.len());
            assert!(
                stage.native_trims[0]
                    .curve
                    .same_definition(&bindings[0].curve)
            );
        }
        for retained in [edited.native_trims(), edited.source_native_trims()] {
            assert_eq!(retained.len(), bindings.len());
            for (a, b) in retained.iter().zip(&bindings) {
                assert!(a.curve.same_definition(&b.curve));
                assert_eq!(a.curve.domain(), [&q("-1"), &q("2")]);
            }
        }
        assert!(edited.evidence().checks().iter().any(|c|matches!(c,NumericalCheck::Samples{name,..} if name=="trim.native-endpoint-position")));
        assert!(edited.evidence().checks().iter().any(|c|matches!(c,NumericalCheck::Passed{name,..} if name=="trim.sampled-simple-oriented-parameter-loop")));
        let bytes = catallax_numbers::transfer::encode(&edited, &mut dec).unwrap();
        let restored: numerical::NumericalBody =
            catallax_numbers::transfer::decode(&bytes, &mut dec).unwrap();
        assert_eq!(restored.native_trims().len(), bindings.len());
        assert_eq!(restored.source_native_trims().len(), bindings.len());
        assert_eq!(restored.history().len(), 3);
        for stage in restored.history() {
            assert_eq!(stage.native_trims.len(), bindings.len());
        }
        assert_eq!(
            catallax_numbers::transfer::encode(&restored, &mut dec).unwrap(),
            bytes
        );
    });
    assert!(!work.exhausted, "{work:?}");
}

/// Copy tags across a rebuild and a stored body (decision Q8, section 4.4 of
/// the Checkpoint 2 decisions). A rebuild takes the retained u/v curves from
/// the body, so the edited definition decides their tags: a curve keeps a
/// derived tag only while its use still states it. A stored body carries no
/// tag and reads back with every copy independent.
#[test]
fn a_rebuild_resets_a_retained_curve_with_its_use_and_a_stored_body_has_no_tags() {
    use catallax_topology::numerical::{CopyRule, CopySource, CopyTag};
    let ((), work) = with_operation_budget(20_000_000, || {
        let tag = CopyTag::Derived {
            from: CopySource::Edge3d,
            rule: CopyRule::ExactComposition,
            bound: q("0"),
        };
        let (mut definition, mut bindings) = input();
        for trim in definition
            .faces
            .iter_mut()
            .flat_map(|face| face.loops.iter_mut().flatten())
            .filter(|trim| trim.edge == 0)
        {
            trim.tag = tag.clone();
        }
        for binding in &mut bindings {
            binding.tag = tag.clone();
        }
        let stated = |body: &numerical::NumericalBody| {
            body.evidence()
                .checks()
                .iter()
                .filter(|check| {
                    matches!(check, NumericalCheck::Samples { name, .. }
                        if name.ends_with("edge-surface-derived-bound"))
                })
                .count()
        };
        let mut dec = Decider::default();
        let body =
            numerical::build_with_native_trims(definition, bindings.clone(), controls(), &mut dec)
                .unwrap();
        assert_eq!(stated(&body), bindings.len());

        // Nothing edited: every curve keeps its tag.
        let same = body
            .rebuild(body.definition().clone(), controls(), &mut dec)
            .unwrap();
        assert!(same.native_trims().iter().all(|binding| binding.tag == tag));
        assert_eq!(stated(&same), bindings.len());

        // The retained curves dropped and every tag left as it was: the face
        // copy of each use is now its linear u/v ends, a different copy, so
        // the uses reset and are measured.
        let dropped = body.rebuild_with_native_trims(
            body.definition().clone(),
            Vec::new(),
            controls(),
            &mut dec,
        );
        let dropped = dropped.unwrap();
        assert!(
            dropped
                .definition()
                .faces
                .iter()
                .flat_map(|face| face.loops.iter().flatten())
                .all(|trim| trim.tag == CopyTag::Independent)
        );
        assert_eq!(stated(&dropped), 0);

        // The 3D curve edited and every tag left as it was: the rebuild
        // cannot show the stated bound still holds, so the uses and their
        // curves reset and are measured.
        let mut moved = body.definition().clone();
        let edge = &mut moved.edges[0];
        let ends = edge.vertices.map(|i| moved.vertices[i].position.clone());
        let controls_3d = [q("2"), q("-7/2") + q("1e-9"), q("9/2"), q("-1")]
            .iter()
            .map(|c| {
                let p: [Rational; 3] =
                    std::array::from_fn(|i| &ends[0][i] + &(c * &(&ends[1][i] - &ends[0][i])));
                Point3::new(
                    p[0].clone().into(),
                    p[1].clone().into(),
                    p[2].clone().into(),
                )
            })
            .collect();
        edge.curve = Curve::BSpline(curve(controls_3d, q("2")));
        assert!(
            moved
                .faces
                .iter()
                .flat_map(|face| face.loops.iter().flatten())
                .filter(|trim| trim.edge == 0)
                .all(|trim| trim.tag == tag)
        );
        let remeasured = body.rebuild(moved, controls(), &mut dec).unwrap();
        assert!(
            remeasured
                .native_trims()
                .iter()
                .all(|binding| binding.tag == CopyTag::Independent)
        );
        assert_eq!(stated(&remeasured), 0);

        // The uses reset: their curves follow and the uses are measured.
        let mut edited = body.definition().clone();
        edited.reset_copy_tags();
        let reset = body.rebuild(edited, controls(), &mut dec).unwrap();
        assert!(
            reset
                .native_trims()
                .iter()
                .all(|binding| binding.tag == CopyTag::Independent)
        );
        assert_eq!(stated(&reset), 0);

        // A stored body is read back without tags.
        let bytes = catallax_numbers::transfer::encode(&body, &mut dec).unwrap();
        let restored: numerical::NumericalBody =
            catallax_numbers::transfer::decode(&bytes, &mut dec).unwrap();
        assert!(
            restored
                .definition()
                .faces
                .iter()
                .flat_map(|face| face.loops.iter().flatten())
                .all(|trim| trim.tag == CopyTag::Independent)
        );
        assert!(
            restored
                .native_trims()
                .iter()
                .all(|binding| binding.tag == CopyTag::Independent)
        );
    });
    assert!(!work.exhausted, "{work:?}");
}

#[test]
fn duplicate_stale_reversed_and_partial_native_bindings_refuse() {
    let (definition, bindings) = input();
    for control in [
        "duplicate",
        "face",
        "address",
        "edge",
        "partial",
        "reverse",
        "off-curve",
    ] {
        let mut changed = bindings.clone();
        match control {
            "duplicate" => changed.push(bindings[0].clone()),
            "face" => changed[0].face = "missing".into(),
            "address" => changed[0].use_index = usize::MAX,
            "edge" => changed[0].edge = "missing".into(),
            "partial" => {
                changed[0].curve = curve(bindings[0].curve.controls().cloned().collect(), q("1/2"))
            }
            "reverse" => {
                let mut points = bindings[0].curve.controls().cloned().collect::<Vec<_>>();
                points.reverse();
                changed[0].curve = curve(points, q("2"));
            }
            "off-curve" => {
                let mut points = bindings[0].curve.controls().cloned().collect::<Vec<_>>();
                points[1].y = &points[1].y + &Real::from(q("1/100"));
                changed[0].curve = curve(points, q("2"));
            }
            _ => unreachable!(),
        }
        let (result, work) = with_operation_budget(20_000_000, || {
            numerical::build_with_native_trims(
                definition.clone(),
                changed,
                controls(),
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted, "{control}: {work:?}");
        let error = result.unwrap_err();
        assert!(
            matches!(
                error.code,
                "numerical.invalid-trim" | "numbers.numerical-tolerance-exceeded"
            ),
            "{control}: {error:?}"
        );
    }
}

/// Two uses of a cube's face that meet at a vertex, with u/v curves moved
/// apart by 9/1000 mm each. Both curves lie inside the tolerance of their own
/// edge and the vertex is the same; the join between the curves is 18/1000.
#[test]
fn a_join_opened_by_two_native_curves_refuses() {
    let mut dec = Decider::default();
    let mut model = catallax_topology::Model::new();
    let size = [q("3"), q("3"), q("3")];
    let pose = catallax_shapes::Pose::identity();
    let cube = catallax_topology::block(&mut model, size, &pose).unwrap();
    let definition =
        numerical::definition_from_model(&model, cube, "cube".into(), &mut dec).unwrap();
    let face = &definition.faces[0];
    let row = &face.loops[0];
    // The join lies on a zero coordinate, so the shift is not a rounding.
    let (first, axis) = row
        .iter()
        .enumerate()
        .find_map(|(i, t)| (0..2).find(|&a| t.uv[1][a].is_zero()).map(|a| (i, a)))
        .unwrap();
    for (shift, code) in [("0", None), ("9/1000", Some("trim.native-join-position"))] {
        let bindings = [(first, q(shift)), ((first + 1) % row.len(), -&q(shift))]
            .into_iter()
            .map(|(use_index, by)| {
                let trim = &row[use_index];
                let edge = &definition.edges[trim.edge];
                let mut ends = trim.uv.clone();
                if trim.sense == Sense::Reversed {
                    ends.reverse();
                }
                let mut domain = edge.parameters.clone();
                if domain[0] > domain[1] {
                    domain.reverse();
                    ends.reverse();
                }
                for at in &mut ends {
                    at[axis] = &at[axis] + &by;
                }
                let [from, to] = domain;
                let curve = BSplineCurve::new(
                    1,
                    vec![from.clone(), from, to.clone(), to],
                    ends.map(|[u, v]| Point3::new(u.into(), v.into(), 0.into()))
                        .to_vec(),
                    vec![Real::one(); 2],
                    &mut Decider::default(),
                )
                .unwrap();
                NumericalNativeTrim {
                    tag: numerical::CopyTag::Independent,
                    face: face.key.clone(),
                    boundary: 0,
                    use_index,
                    edge: edge.key.clone(),
                    curve,
                }
            })
            .collect();
        let options = NumericalOptions {
            tolerance_mm: q("1/100"),
            vertex_tolerance_mm: None,
        };
        let built =
            numerical::build_with_native_trims(definition.clone(), bindings, options, &mut dec);
        match code {
            None => assert_eq!(built.unwrap().native_trims().len(), 2),
            Some(code) => {
                let refusal = format!("{:?}", built.unwrap_err());
                assert!(refusal.contains(code), "{refusal}");
            }
        }
    }
}
