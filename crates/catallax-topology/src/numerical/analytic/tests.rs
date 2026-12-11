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

// The work the base revision fec6609e0 charged each valid fixture, measured
// there with the uncapped allowance. There is one figure for each hole order.
const D_SHAPED_HOLE_MAIN_WORK: [u64; 2] = [7_724, 7_724];
const OUTER_HALF_ANNULUS_MAIN_WORK: u64 = 9_728;
const HALF_ANNULUS_SURFACE_MAIN_WORK: [u64; 2] = [22_074, 22_074];
// Without and with whole turns added to the arcs' parameters.
const HALF_ANNULUS_RECORDED_MAIN_WORK: [[u64; 2]; 2] = [[13_730, 13_730], [13_730, 13_730]];

// The split circular hole of `split_annulus("1", false)` and a complete rim
// 199/200 of the way from (1, 0) to (8/5, 4/5). That is outside the hole's
// sampled polygon and inside its right arc.
fn rim_between_chord_and_arc() -> (NumericalFace, Vec<NumericalEdge>) {
    let (mut face, mut edges) = split_annulus("1", false);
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
        key: "rim".into(),
        curve: Curve::Circle(circle),
        parameters: [q("0"), period()],
        vertices: [4, 4],
    });
    (face, edges)
}

// The same face with the right semicircle replaced by its diameter. The rim
// stays inside the left arc's carrier disk and is outside the D-shaped hole.
fn rim_beside_d_shaped_hole() -> (NumericalFace, Vec<NumericalEdge>) {
    let (mut face, mut edges) = rim_between_chord_and_arc();
    let diameter = &mut edges[3];
    diameter.curve = Curve::Line(catallax_shapes::Line {
        origin: RPoint3::new(q("1"), q("1"), q("0")).to_real(),
        dir: RVector3::new(q("0"), q("-1"), q("0")).to_real(),
    });
    diameter.parameters = [q("0"), q("2")];
    diameter.vertices.swap(0, 1);
    face.loops[1][0].sense = Sense::Same;
    (face, edges)
}

// A hole between radii 1 and 1.005 on the right of the origin, inside a
// complete outer circle, and a complete rim of the given centre and radius.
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

// The half-annulus as the outer loop of its own face, with the rim as its
// only hole. The inner arc is then concave and its chords cut into the bay.
fn rim_in_outer_half_annulus(center: [Rational; 2]) -> (NumericalFace, Vec<NumericalEdge>) {
    let NumericalDefinition {
        edges, mut faces, ..
    } = half_annulus(center, &q("0.001"));
    let mut face = faces.remove(0);
    face.loops.remove(0);
    face.sense = Sense::Reversed;
    face.loops[1][0].sense = Sense::Same;
    (face, edges)
}

// A rim of radius 2^-80 whose centre is eight radii inside the half-annulus's
// inner arc, a third of the way along the chord that starts on the x axis.
// `turns` adds 2^90 turns to both arcs' parameters, which moves no point.
fn recorded_rim_near_inner_arc(turns: bool) -> (NumericalDefinition, Rational) {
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
    if turns {
        let turns = Ball::pi(256).mid().mul_pow2(91);
        for edge in [2, 4] {
            for parameter in &mut definition.edges[edge].parameters {
                *parameter = &*parameter + &turns;
            }
        }
    }
    (definition, radius)
}

// The sampled polygon check alone, which decided nesting before the arcs did.
fn polygon_check(face: &NumericalFace, edges: &[NumericalEdge]) -> Result<(), Refusal> {
    let dec = &mut Decider::default();
    let sampled = sample_planar_loops(face, edges, dec)?;
    super::super::check_loops(
        &sampled,
        Some(ClearedCircles::for_native_polygon(face, edges)),
        dec,
    )
}

// Runs `admit` inside the work the base revision charged the same call,
// measured there with the uncapped allowance. The arc decision charges
// nothing, so the face admits with exactly that work.
fn admits_within<T>(main_work: u64, admit: impl FnOnce() -> Result<T, Refusal>) {
    let (result, work) = with_operation_budget(main_work, admit);
    result.unwrap();
    assert_eq!(work.used, main_work);
    assert!(!work.exhausted);
}

#[test]
fn a_complete_rim_between_a_chord_and_its_arc_is_decided_against_the_arc() {
    let tolerance = q("1/1000");
    let (mut face, edges) = rim_between_chord_and_arc();
    for _ in 0..2 {
        circle_clearance(&face, &edges, &tolerance, &mut Decider::default()).unwrap();
        polygon_check(&face, &edges).unwrap();
        let error = check_loops(&face, &edges, &tolerance, &mut Decider::default()).unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
        assert!(error.to_string().contains("interior holes overlap or nest"));
        face.loops.swap(1, 2);
    }

    let (mut face, edges) = rim_beside_d_shaped_hole();
    for main_work in D_SHAPED_HOLE_MAIN_WORK {
        admits_within(main_work, || {
            check_loops(&face, &edges, &tolerance, &mut Decider::default())
        });
        face.loops.swap(1, 2);
    }
}

#[test]
fn a_complete_rim_in_the_bay_of_a_concave_outer_arc_is_outside_the_face() {
    let tolerance = q("0.0005");
    // The rim is at radius 0.983, opposite the middle of the inner chord that
    // starts on the x axis. That is between the chord and its arc, so inside
    // the outer polygon and off the face.
    let (face, edges) = rim_in_outer_half_annulus([q("0.9641"), q("0.1918")]);
    circle_clearance(&face, &edges, &tolerance, &mut Decider::default()).unwrap();
    polygon_check(&face, &edges).unwrap();
    let error = check_loops(&face, &edges, &tolerance, &mut Decider::default()).unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(
        error
            .to_string()
            .contains("hole is not strictly inside the outer loop")
    );

    // Between the two arcs the rim is on the face.
    let (face, edges) = rim_in_outer_half_annulus([q("1.0025"), q("0")]);
    admits_within(OUTER_HALF_ANNULUS_MAIN_WORK, || {
        check_loops(&face, &edges, &tolerance, &mut Decider::default())
    });
}

#[test]
fn a_rim_in_the_bay_of_a_half_annular_hole_admits_within_the_base_allowance() {
    // The rim is outside the hole's sampled polygon and between a chord and
    // the arc of both of its arcs.
    let mut definition = half_annulus([q("0.971"), q("0.193")], &q("0.001"));
    let options = NumericalOptions {
        tolerance_mm: q("0.001"),
        ..NumericalOptions::default()
    };
    for main_work in HALF_ANNULUS_SURFACE_MAIN_WORK {
        admits_within(main_work, || {
            build_surface(definition.clone(), options.clone(), &mut Decider::default())
        });
        definition.faces[0].loops.swap(1, 2);
    }

    for (turns, main_work) in [false, true]
        .into_iter()
        .zip(HALF_ANNULUS_RECORDED_MAIN_WORK)
    {
        let (mut definition, radius) = recorded_rim_near_inner_arc(turns);
        let options = NumericalOptions {
            tolerance_mm: radius.clone(),
            ..NumericalOptions::default()
        };
        for main_work in main_work {
            admits_within(main_work, || {
                admit_recorded(
                    BodyKind::Surface,
                    definition.clone(),
                    Vec::new(),
                    options.clone(),
                    &radius,
                    &mut Decider::default(),
                )
            });
            definition.faces[0].loops.swap(1, 2);
        }
    }
}

#[test]
fn a_rim_centre_on_a_chord_or_level_with_a_vertex_is_still_decided() {
    // Nine rational points of the unit circle's upper half, from (1, 0).
    let upper = [
        ("1", "0"),
        ("15/17", "8/17"),
        ("3/5", "4/5"),
        ("7/25", "24/25"),
        ("0", "1"),
        ("-7/25", "24/25"),
        ("-3/5", "4/5"),
        ("-15/17", "8/17"),
        ("-1", "0"),
    ]
    .map(|(x, y)| [q(x), q(y)]);
    let chords = |points: Vec<[Rational; 2]>| -> Vec<NumericalTrim> {
        points
            .windows(2)
            .map(|ends| NumericalTrim {
                tag: CopyTag::Independent,
                edge: 0,
                sense: Sense::Same,
                uv: [ends[0].clone(), ends[1].clone()],
            })
            .collect()
    };
    let arc = |scale: &str, lower: bool| -> Vec<[Rational; 2]> {
        let y = q(if lower { "-1" } else { "1" });
        upper
            .iter()
            .map(|[x, height]| [x * &q(scale), &(height * &q(scale)) * &y])
            .collect()
    };
    let line = |from: i64, to: i64| -> Vec<[Rational; 2]> {
        (0..=SUBDIVISIONS)
            .map(|i| {
                let share = Rational::from_ratio(i, SUBDIVISIONS).unwrap();
                let x = Rational::from_i64(from) + &share * &Rational::from_i64(to - from);
                [x, q("0")]
            })
            .collect()
    };
    let (face, edges) = split_annulus("1", false);
    let origin = [q("0"), q("0")];
    let decide = |sampled: &[NumericalTrim], arcs: &[usize], center: [&str; 2]| {
        ClearedCircles {
            face: &face,
            edges: &edges,
            enclosed: BTreeMap::from([(
                (1, 0),
                EnclosedRim {
                    center: center.map(q),
                    arcs: arcs.iter().map(|trim| (*trim, origin.clone())).collect(),
                },
            )]),
        }
        .inside(1, 0, sampled)
    };

    // The unit circle as two semicircles. A centre on a chord, on either
    // side of the carrier, or level with two vertices is inside the circle.
    let mut circle = chords(arc("1", false));
    let mut lower = arc("1", true);
    lower.reverse();
    circle.extend(chords(lower));
    for center in [
        ["16/17", "4/17"],
        ["-16/17", "4/17"],
        ["0", "4/5"],
        ["0", "0"],
    ] {
        assert_eq!(decide(&circle, &[0, 1], center), Some(true), "{center:?}");
    }

    // The upper half-annulus between radii 1 and 2. The same centres lie in
    // its bay, on a chord of the inner arc or clear of it, and are outside.
    let mut inner = arc("1", false);
    inner.reverse();
    let mut annulus = chords(arc("2", false));
    annulus.extend(chords(line(-2, -1)));
    annulus.extend(chords(inner));
    annulus.extend(chords(line(1, 2)));
    for center in [["16/17", "4/17"], ["-16/17", "4/17"], ["0", "1/2"]] {
        assert_eq!(decide(&annulus, &[0, 2], center), Some(false), "{center:?}");
    }
    // Between the arcs only the outer carrier holds the rim.
    assert_eq!(decide(&annulus, &[0], ["0", "3/2"]), Some(true));

    // The decision takes nothing from a request: it answers under an empty
    // allowance and reports the chords it read as uncharged work.
    let (decided, work) = with_operation_budget(0, || decide(&annulus, &[0, 2], ["16/17", "4/17"]));
    assert_eq!(decided, Some(false));
    assert_eq!((work.used, work.exhausted), (0, false));
    assert!(work.uncharged >= annulus.len() as u64);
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
