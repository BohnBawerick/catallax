use super::*;
use catallax_shapes::{Circle, Plane, RPoint3, RVector3};

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn split_annulus(center: &str, split_outer: bool) -> (NumericalFace, Vec<NumericalEdge>) {
    let circle = |x: Rational, radius: Rational| Circle {
        center: RPoint3::new(x, q("0"), q("0")).to_real(),
        normal: RVector3::new(q("0"), q("0"), q("1")).to_real(),
        radius_sq: (&radius * &radius).into(),
        ref_dir: RVector3::new(q("1"), q("0"), q("0")).to_real(),
    };
    let turn = period();
    let mut edges = vec![
        NumericalEdge {
            key: "outer".into(),
            curve: Curve::Circle(circle(q("0"), q("3"))),
            parameters: [q("0"), turn.clone()],
            vertices: [0, 0],
        },
        NumericalEdge {
            key: "inner".into(),
            curve: Curve::Circle(circle(q(center), q("1"))),
            parameters: [q("0"), turn.clone()],
            vertices: [1, 1],
        },
    ];
    let split = usize::from(!split_outer);
    let curve = edges[split].curve.clone();
    for i in 0..2 {
        edges.push(NumericalEdge {
            key: format!("arc-{i}"),
            curve: curve.clone(),
            parameters: [
                &turn * &Rational::from_ratio(2 * i + 1, 4).unwrap(),
                &turn * &Rational::from_ratio(2 * i + 3, 4).unwrap(),
            ],
            vertices: if i == 0 { [2, 3] } else { [3, 2] },
        });
    }
    let loops = [q("0"), q(center)]
        .into_iter()
        .enumerate()
        .map(|(i, x)| {
            let radius = q(if i == 0 { "3" } else { "1" });
            let sense = if i == 0 { Sense::Same } else { Sense::Reversed };
            if i != split {
                let at = [&x + &radius, q("0")];
                vec![NumericalTrim {
                    tag: crate::numerical::CopyTag::Independent,
                    edge: i,
                    sense,
                    uv: [at.clone(), at],
                }]
            } else {
                let a = [x.clone(), radius.clone()];
                let b = [x, -radius];
                let mut trims = vec![
                    NumericalTrim {
                        tag: crate::numerical::CopyTag::Independent,
                        edge: 2,
                        sense,
                        uv: [a.clone(), b.clone()],
                    },
                    NumericalTrim {
                        tag: crate::numerical::CopyTag::Independent,
                        edge: 3,
                        sense,
                        uv: [b, a],
                    },
                ];
                if sense == Sense::Reversed {
                    trims.reverse();
                    for trim in &mut trims {
                        trim.uv.swap(0, 1);
                    }
                }
                trims
            }
        })
        .collect();
    (
        NumericalFace {
            key: "annulus".into(),
            surface: Surface::Plane(Plane {
                origin: RPoint3::new(q("0"), q("0"), q("0")).to_real(),
                normal: RVector3::new(q("0"), q("0"), q("1")).to_real(),
                ref_dir: RVector3::new(q("1"), q("0"), q("0")).to_real(),
            }),
            sense: Sense::Same,
            loops,
        },
        edges,
    )
}

#[test]
fn complete_rims_clear_finite_arc_neighbours_in_both_nesting_directions() {
    for split_outer in [false, true] {
        let (face, edges) = split_annulus("1", split_outer);
        circle_clearance(&face, &edges, &q("1/1000"), &mut Decider::default()).unwrap();
    }
}

#[test]
fn complete_circle_between_an_arc_and_its_chord_cannot_hide_a_nested_hole() {
    let (mut face, mut edges) = split_annulus("1", false);
    // The witness is 199/200 of the way from (1, 0) to (8/5, 4/5),
    // outside the sampled polygon but inside the split circular hole.
    let at = [q("1597/1000"), q("199/250")];
    let mut circle = complete_circle(&face.loops[0], &edges).unwrap().clone();
    circle.center = RPoint3::new(q("319/200"), at[1].clone(), q("0")).to_real();
    circle.radius_sq = q("1/250000").into();
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: edges.len(),
        sense: Sense::Reversed,
        uv: [at.clone(), at],
    }]);
    edges.push(NumericalEdge {
        key: "nested".into(),
        curve: Curve::Circle(circle),
        parameters: [q("0"), period()],
        vertices: [4, 4],
    });

    let tolerance = q("1/1000");
    for (circle, boundary) in [(2, 1), (1, 2)] {
        let sampled = sample_planar_loops(&face, &edges, &mut Decider::default()).unwrap();
        super::super::check_loops(
            &sampled,
            Some(ClearedCircles::for_native_polygon(&face, &edges)),
            &mut Decider::default(),
        )
        .unwrap();
        let error = check_loops(&face, &edges, &tolerance, &mut Decider::default()).unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
        assert!(error.to_string().contains("interior holes overlap or nest"));

        let dec = &mut Decider::default();
        let rims = ClearedCircles {
            face: &face,
            edges: &edges,
            cleared: circle_clearance(&face, &edges, &tolerance, dec).unwrap(),
        };
        let (result, work) = with_operation_budget(1, || {
            assert!(
                rims.nests(
                    circle,
                    boundary,
                    &sampled.loops[boundary],
                    &sampled.loops[circle][0].uv[0],
                    dec,
                )
                .unwrap()
            );
            dec.charge_work(1)
        });
        result.unwrap();
        assert_eq!(work.used, 1);
        assert!(work.refunded > 0);
        assert!(!work.exhausted);
        face.loops.swap(1, 2);
    }

    // Replace the right semicircle with its diameter. The complete circle
    // stays inside the left arc's carrier disk but is outside the D-shaped hole.
    let diameter = &mut edges[3];
    diameter.curve = Curve::Line(catallax_shapes::Line {
        origin: RPoint3::new(q("1"), q("1"), q("0")).to_real(),
        dir: RVector3::new(q("0"), q("-1"), q("0")).to_real(),
    });
    diameter.parameters = [q("0"), q("2")];
    diameter.vertices.swap(0, 1);
    face.loops[1][0].sense = Sense::Same;

    for _ in 0..2 {
        let dec = &mut Decider::default();
        let cleared = circle_clearance(&face, &edges, &tolerance, dec).unwrap();
        let sampled = sample_planar_loops(&face, &edges, dec).unwrap();
        let (result, baseline) = with_operation_budget(u64::MAX, || {
            super::super::check_loops(
                &sampled,
                Some(ClearedCircles::for_native_polygon(&face, &edges)),
                dec,
            )
        });
        result.unwrap();

        let (result, work) = with_operation_budget(baseline.used, || {
            super::super::check_loops(
                &sampled,
                Some(ClearedCircles {
                    face: &face,
                    edges: &edges,
                    cleared,
                }),
                dec,
            )
        });
        result.unwrap();
        assert_eq!(work.used, baseline.used);
        assert_eq!(work.refunded, 0);
        face.loops.swap(1, 2);
    }
}

fn half_annulus(center: [Rational; 2], radius: &Rational) -> NumericalDefinition {
    let (mut face, mut edges) = split_annulus("0", false);
    let quarter = period().mul_pow2(-2);
    let mut small = complete_circle(&face.loops[0], &edges).unwrap().clone();
    let [x, y] = center;
    small.center = RPoint3::new(x.clone(), y.clone(), q("0")).to_real();
    small.radius_sq = (radius * radius).into();
    edges[1].curve = Curve::Circle(small);
    let inner = match &edges[2].curve {
        Curve::Circle(circle) => circle.clone(),
        _ => unreachable!(),
    };
    let mut outer = inner.clone();
    outer.radius_sq = (q("1.005") * q("1.005")).into();
    edges.truncate(2);

    let uv = [
        [q("3"), q("0")],
        [&x + radius, y],
        [q("0"), q("1.005")],
        [q("0"), q("-1.005")],
        [q("0"), q("-1")],
        [q("0"), q("1")],
    ];
    let radial = |start: usize| {
        Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(uv[start][0].clone(), uv[start][1].clone(), q("0")).to_real(),
            dir: RVector3::new(q("0"), q("1"), q("0")).to_real(),
        })
    };
    edges.extend(
        [
            (Curve::Circle(outer), [quarter.clone(), -&quarter]),
            (radial(3), [q("0"), q("0.005")]),
            (Curve::Circle(inner), [-&quarter, quarter.clone()]),
            (radial(5), [q("0"), q("0.005")]),
        ]
        .into_iter()
        .enumerate()
        .map(|(index, (curve, parameters))| NumericalEdge {
            key: format!("half-annulus-{index}"),
            curve,
            vertices: [index + 2, 2 + (index + 1) % 4],
            parameters,
        }),
    );
    face.loops[1] = edges[2..]
        .iter()
        .enumerate()
        .map(|(index, edge)| NumericalTrim {
            tag: CopyTag::Independent,
            edge: index + 2,
            sense: Sense::Same,
            uv: edge.vertices.map(|vertex| uv[vertex].clone()),
        })
        .collect();
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: Sense::Reversed,
        uv: [uv[1].clone(), uv[1].clone()],
    }]);
    NumericalDefinition {
        name: "half-annulus with disjoint circular hole".into(),
        vertices: uv
            .into_iter()
            .enumerate()
            .map(|(index, [x, y])| NumericalVertex {
                key: format!("v{index}"),
                position: [x, y, q("0")],
            })
            .collect(),
        edges,
        faces: vec![face],
    }
}

#[test]
fn overlapping_arc_lenses_preserve_the_surface_admission_budget() {
    let mut definition = half_annulus([q("0.971"), q("0.193")], &q("0.001"));
    let options = NumericalOptions {
        tolerance_mm: q("0.001"),
        ..NumericalOptions::default()
    };
    for main_allowance in [22_074, 22_074] {
        let admit = |limit| {
            with_operation_budget(limit, || {
                build_surface(definition.clone(), options.clone(), &mut Decider::default())
            })
        };
        let (result, uncapped) = admit(u64::MAX);
        result.unwrap();
        assert!(uncapped.refunded > 0);
        assert!(!uncapped.exhausted);
        let (result, work) = admit(main_allowance);
        result.unwrap();
        assert_eq!(work.used, main_allowance);
        assert!(!work.exhausted);
        definition.faces[0].loops.swap(1, 2);
    }
}

#[test]
fn recorded_half_annulus_admits_a_circle_close_to_the_inner_arc() {
    let radius = Rational::one().mul_pow2(-80);
    let angle = Ball::from_rational(&(&period() * &q("1/48")), BITS);
    let center_distance = Rational::one() - radius.mul_pow2(3);
    let mut definition = half_annulus(
        [
            &center_distance * &angle.cos().mid(),
            &center_distance * &angle.sin().mid(),
        ],
        &radius,
    );
    let options = NumericalOptions {
        tolerance_mm: radius.clone(),
        ..NumericalOptions::default()
    };
    for main_allowance in [13_730, 13_730] {
        let (result, work) = with_operation_budget(main_allowance, || {
            admit_recorded(
                BodyKind::Surface,
                definition.clone(),
                Vec::new(),
                options.clone(),
                &radius,
                &mut Decider::default(),
            )
        });
        result.unwrap();
        assert_eq!(work.used, main_allowance);
        assert!(work.refunded > 0);
        assert!(!work.exhausted);
        definition.faces[0].loops.swap(1, 2);
    }
}

#[test]
fn arc_bulges_and_sub_tolerance_rim_gaps_do_not_pass_endpoint_clearance() {
    for (center, split_outer) in [("5/2", false), ("5/2", true), ("1999/1000", false)] {
        let (face, edges) = split_annulus(center, split_outer);
        let error =
            circle_clearance(&face, &edges, &q("1/1000"), &mut Decider::default()).unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
    }
}
