use super::*;
use catallax_shapes::{Circle, Plane, RPoint3, RVector3};

mod near_zero;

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
        circle_clearance(
            &face,
            &edges,
            &q("1/1000"),
            &q("1/1000"),
            &mut Decider::default(),
        )
        .unwrap();
    }
}

// The work the base revision fec6609e0 charged each valid fixture, measured
// there with the uncapped allowance, less what the polygon check's sweep in
// u saves and what reading rational coordinates charged then: the arc decision
// itself charges nothing. There is one figure for each hole order.
const D_SHAPED_HOLE_MAIN_WORK: [u64; 2] = [1_668, 1_668];
const OUTER_HALF_ANNULUS_MAIN_WORK: u64 = 1_640;
// Less what the nearest places of two edges save with the curves' own slopes.
const HALF_ANNULUS_SURFACE_MAIN_WORK: [u64; 2] = [9_896, 9_896];
const SHORT_ARC_RECORDED_MAIN_WORK: [u64; 2] = [2_196, 2_196];
const FAR_ENDS_RECORDED_MAIN_WORK: [u64; 2] = [1_744, 1_744];
const LEANING_ARC_RECORDED_MAIN_WORK: [u64; 2] = [1_756, 1_756];
const LEANING_ARC_WIDE_RECORDED_MAIN_WORK: [u64; 2] = [1_756, 1_756];
const LINE_END_CHORD_RECORDED_MAIN_WORK: [u64; 2] = [1_778, 1_778];
// Without and with whole turns added to the arcs' parameters.
const HALF_ANNULUS_RECORDED_MAIN_WORK: [[u64; 2]; 2] = [[3_206, 3_206], [3_194, 3_194]];

// The split circular hole of `split_annulus("1", false)` and a complete rim
// 199/200 of the way from (1, 0) to (8/5, 4/5). That is outside the hole's
// sampled polygon and inside its right arc.
fn rim_between_chord_and_arc() -> (NumericalFace, Vec<NumericalEdge>) {
    let (mut face, mut edges) = split_annulus("1", false);
    let at = [q("1597/1000"), q("199/250")];
    let Curve::Circle(mut circle) = edges[face.loops[0][0].edge].curve.clone() else {
        unreachable!()
    };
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
    let Curve::Circle(mut small) = edges[face.loops[0][0].edge].curve.clone() else {
        unreachable!()
    };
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

// A hole bounded by five radians of the unit circle and the line joining the
// arc's ends, inside a complete outer circle, with a complete rim at
// (0.95, 0) inside the hole. The arc's parameters start at 2^126 + 39/4,
// where a 128-bit parameter cannot place a sample on the arc.
fn rim_inside_arc_with_huge_parameters() -> NumericalDefinition {
    let (mut face, mut edges) = split_annulus("0", false);
    let unit = match &edges[2].curve {
        Curve::Circle(circle) => circle.clone(),
        _ => unreachable!(),
    };
    let mut rim = unit.clone();
    rim.center = RPoint3::new(q("0.95"), q("0"), q("0")).to_real();
    rim.radius_sq = q("0.000001").into();
    edges[1].curve = Curve::Circle(rim);
    edges.truncate(2);

    // The hole turns clockwise, so the arc runs from its last parameter.
    let start = Rational::one().mul_pow2(126) + q("39/4");
    let parameters = [&start + &q("5"), start];
    let ends = parameters.each_ref().map(|parameter| {
        let angle = Ball::from_rational(parameter, 512);
        [angle.cos().mid(), angle.sin().mid()]
    });
    // The arc is centred near angle 0.02, so both ends are west of the rim.
    assert!(ends[0][0] < q("-0.7") && ends[0][1] > q("0.5"));
    assert!(ends[1][0] < q("-0.7") && ends[1][1] < q("-0.5"));
    edges.push(NumericalEdge {
        key: "arc".into(),
        curve: Curve::Circle(unit),
        parameters,
        vertices: [2, 3],
    });
    edges.push(NumericalEdge {
        key: "chord".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(ends[1][0].clone(), ends[1][1].clone(), q("0")).to_real(),
            dir: RVector3::new(&ends[0][0] - &ends[1][0], &ends[0][1] - &ends[1][1], q("0"))
                .to_real(),
        }),
        parameters: [q("0"), q("1")],
        vertices: [3, 2],
    });
    let rim_start = [q("0.951"), q("0")];
    face.loops[1] = [[0, 1], [1, 0]]
        .into_iter()
        .zip(2..)
        .map(|(uv, edge)| NumericalTrim {
            tag: CopyTag::Independent,
            edge,
            sense: Sense::Same,
            uv: uv.map(|end| ends[end].clone()),
        })
        .collect();
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: Sense::Reversed,
        uv: [rim_start.clone(), rim_start.clone()],
    }]);
    let [arc_start, arc_end] = ends;
    NumericalDefinition {
        name: "rim inside an arc with huge parameters".into(),
        vertices: [[q("3"), q("0")], rim_start, arc_start, arc_end]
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

// A hole whose top edge steps down along a clockwise arc of 0.0002 radians
// of the unit circle, from (1, 0.0001) to (1, -0.0001), and a complete rim
// at (0.5, 0) outside it. The arc's trim declares its ends 0.0005 nearer the
// carrier's centre and 0.0005 further out. Both are within a tolerance of
// 0.001, and they sit the other way round as seen from that centre.
fn rim_beside_short_arc_with_swapped_ends() -> NumericalDefinition {
    let (mut face, mut edges) = split_annulus("0", false);
    let unit = match &edges[2].curve {
        Curve::Circle(circle) => circle.clone(),
        _ => unreachable!(),
    };
    let mut rim = unit.clone();
    rim.center = RPoint3::new(q("0.5"), q("0"), q("0")).to_real();
    rim.radius_sq = q("0.0001").into();
    edges[1].curve = Curve::Circle(rim);
    edges.truncate(2);

    let corners = [
        ["0.9995", "-0.0001"],
        ["1.0005", "0.0001"],
        ["1.2", "-0.0001"],
        ["1.2", "-0.1"],
        ["0.9", "-0.1"],
        ["0.9", "0.0001"],
    ]
    .map(|corner| corner.map(q));
    edges.push(NumericalEdge {
        key: "arc".into(),
        curve: Curve::Circle(unit),
        parameters: [q("0.0001"), q("-0.0001")],
        vertices: [2, 3],
    });
    for index in 1..6 {
        let [from, to] = [&corners[index], &corners[(index + 1) % 6]];
        edges.push(NumericalEdge {
            key: format!("side-{index}"),
            curve: Curve::Line(catallax_shapes::Line {
                origin: RPoint3::new(from[0].clone(), from[1].clone(), q("0")).to_real(),
                dir: RVector3::new(&to[0] - &from[0], &to[1] - &from[1], q("0")).to_real(),
            }),
            parameters: [q("0"), q("1")],
            vertices: [2 + index, 2 + (index + 1) % 6],
        });
    }
    face.loops[1] = (0..6)
        .map(|index| NumericalTrim {
            tag: CopyTag::Independent,
            edge: 2 + index,
            sense: Sense::Same,
            uv: [corners[index].clone(), corners[(index + 1) % 6].clone()],
        })
        .collect();
    let rim_start = [q("0.51"), q("0")];
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: Sense::Reversed,
        uv: [rim_start.clone(), rim_start.clone()],
    }]);
    NumericalDefinition {
        name: "rim beside a short arc with swapped ends".into(),
        vertices: [[q("3"), q("0")], rim_start]
            .into_iter()
            .chain(corners)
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

// A hole made of a clockwise arc of 0.0002 radians of a unit circle with the
// given normal, closed by a line between the declared ends of the arc's
// trim. A complete rim sits at the carrier's centre, outside that hole.
// `away` turns the face away from its plane, so that its holes turn
// counter-clockwise.
fn rim_at_centre_of_short_arc(
    ends: [[&str; 2]; 2],
    normal: [&str; 3],
    away: bool,
) -> NumericalDefinition {
    let (mut face, mut edges) = split_annulus("0", false);
    let mut unit = match &edges[2].curve {
        Curve::Circle(circle) => circle.clone(),
        _ => unreachable!(),
    };
    let mut rim = unit.clone();
    rim.radius_sq = q("0.000001").into();
    edges[1].curve = Curve::Circle(rim);
    edges.truncate(2);
    let [x, y, z] = normal.map(q);
    unit.normal = RVector3::new(x, y, z).to_real();
    let (face_sense, rim_sense) = if away {
        (Sense::Reversed, Sense::Same)
    } else {
        (Sense::Same, Sense::Reversed)
    };

    let ends = ends.map(|end| end.map(q));
    edges.push(NumericalEdge {
        key: "arc".into(),
        curve: Curve::Circle(unit),
        parameters: [q("0.0001"), q("-0.0001")],
        vertices: [2, 3],
    });
    edges.push(NumericalEdge {
        key: "side".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(ends[1][0].clone(), ends[1][1].clone(), q("0")).to_real(),
            dir: RVector3::new(&ends[0][0] - &ends[1][0], &ends[0][1] - &ends[1][1], q("0"))
                .to_real(),
        }),
        parameters: [q("0"), q("1")],
        vertices: [3, 2],
    });
    face.sense = face_sense;
    face.loops[0][0].sense = face_sense;
    face.loops[1] = [[0, 1], [1, 0]]
        .into_iter()
        .zip(2..)
        .map(|(uv, edge)| NumericalTrim {
            tag: CopyTag::Independent,
            edge,
            sense: Sense::Same,
            uv: uv.map(|end| ends[end].clone()),
        })
        .collect();
    let rim_start = [q("0.001"), q("0")];
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: rim_sense,
        uv: [rim_start.clone(), rim_start.clone()],
    }]);
    NumericalDefinition {
        name: "rim at the centre of a short arc".into(),
        vertices: [[q("3"), q("0")], rim_start]
            .into_iter()
            .chain(ends)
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

// The arc lies in the plane of a face that faces away. Its trim declares the
// ends (1.01, -0.75) and (0.35, 0.54), 0.75 and 0.85 from the arc's own ends
// and within twice a tolerance of 0.48. From the centre they are 94 degrees
// apart, the other way round from the arc.
fn rim_at_centre_of_short_arc_with_far_ends() -> NumericalDefinition {
    rim_at_centre_of_short_arc([["1.01", "-0.75"], ["0.35", "0.54"]], ["0", "0", "1"], true)
}

// The arc leans 37 degrees out of the face's plane, and its trim declares
// the ends of its image, 0.00006 under the arc's own.
fn rim_at_centre_of_short_leaning_arc() -> NumericalDefinition {
    rim_at_centre_of_short_arc(
        [["0.999999995", "0.00008"], ["0.999999995", "-0.00008"]],
        ["0", "3/5", "4/5"],
        false,
    )
}

// A hole made of the left part of the unit circle, closed by a line at
// x = 0.011, and a complete rim of radius 0.002 at (0.039, 0.79), right of
// that line and outside the hole. Both trims declare their joins at
// (0.191, -1) and (0.191, 1), 0.18 from the line's own ends and within twice
// a tolerance of 0.1. The line's polygon runs from each declared end to the
// line's nearest sample, and the upper of those two chords passes between
// the rim's centre and its first declared point, (0.041, 0.79).
fn rim_astride_a_line_end_chord() -> NumericalDefinition {
    let (mut face, mut edges) = split_annulus("0", false);
    let unit = match &edges[2].curve {
        Curve::Circle(circle) => circle.clone(),
        _ => unreachable!(),
    };
    let mut rim = unit.clone();
    rim.center = RPoint3::new(q("0.039"), q("0.79"), q("0")).to_real();
    rim.radius_sq = q("0.000004").into();
    edges[1].curve = Curve::Circle(rim);
    edges.truncate(2);

    let ends = [["0.191", "-1"], ["0.191", "1"]].map(|end| end.map(q));
    edges.push(NumericalEdge {
        key: "arc".into(),
        curve: Curve::Circle(unit),
        parameters: [q("-1.56"), q("-4.7231853")],
        vertices: [2, 3],
    });
    edges.push(NumericalEdge {
        key: "side".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(q("0.011"), q("1"), q("0")).to_real(),
            dir: RVector3::new(q("0"), q("-2"), q("0")).to_real(),
        }),
        parameters: [q("0"), q("1")],
        vertices: [3, 2],
    });
    face.loops[1] = [[0, 1], [1, 0]]
        .into_iter()
        .zip(2..)
        .map(|(uv, edge)| NumericalTrim {
            tag: CopyTag::Independent,
            edge,
            sense: Sense::Same,
            uv: uv.map(|end| ends[end].clone()),
        })
        .collect();
    let rim_start = [q("0.041"), q("0.79")];
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: Sense::Reversed,
        uv: [rim_start.clone(), rim_start.clone()],
    }]);
    NumericalDefinition {
        name: "rim astride a line's end chord".into(),
        vertices: [[q("3"), q("0")], rim_start]
            .into_iter()
            .chain(ends)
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

// The sampled polygon check alone, which decided nesting before the arcs did.
fn polygon_check(face: &NumericalFace, edges: &[NumericalEdge]) -> Result<(), Refusal> {
    let dec = &mut Decider::default();
    let sampled = sample_planar_loops(face, edges, None, dec)?;
    super::super::check_loops(
        &sampled,
        Some(ClearedCircles::for_native_polygon(face, edges)),
        dec,
    )
}

// Runs `admit` inside the work its sampled polygon check needs. The arc
// decision charges nothing, so the face admits with exactly that work.
fn admits_within<T>(main_work: u64, admit: impl FnOnce() -> Result<T, Refusal>) {
    let (result, work) = with_operation_budget(main_work, admit);
    result.unwrap();
    assert_eq!(work.used, main_work);
    assert!(!work.exhausted);
}

// Runs `refuse` inside the work the base revision charged the same call to
// admit it, and expects a proved invalid trim: the 128-bit filter decides
// it, so the refusal needs no proof work beyond the base's.
fn refuses_within<T: std::fmt::Debug>(
    main_work: u64,
    message: &str,
    refuse: impl FnOnce() -> Result<T, Refusal>,
) {
    let (result, work) = with_operation_budget(main_work, refuse);
    assert!(!work.exhausted);
    let error = result.unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.detail.contains(message), "{error:?}");
}

// An independent witness that a bay fixture's hole is off its face. No
// point of the half-disk is farther from the origin than its far end, and
// the inner arc beside it keeps at least `h` from the origin.
fn hole_far_end_inside(def: &NumericalDefinition, h: &Rational) -> bool {
    let far = def.vertices.iter().find(|v| v.key == "far").unwrap();
    let [x, y, _] = &far.position;
    x * x + y * y < h * h
}

#[test]
fn a_complete_rim_between_a_chord_and_its_arc_is_decided_against_the_arc() {
    let tolerance = q("1/1000");
    let (mut face, mut edges) = rim_between_chord_and_arc();
    // The second pass turns both arcs' circles to face away from the plane
    // and negates their parameters, which leaves every point where it was.
    for away in [false, true] {
        if away {
            for edge in &mut edges[2..4] {
                let Curve::Circle(circle) = &mut edge.curve else {
                    unreachable!()
                };
                circle.normal = RVector3::new(q("0"), q("0"), q("-1")).to_real();
                edge.parameters = edge.parameters.each_ref().map(|parameter| -parameter);
            }
        }
        for _ in 0..2 {
            circle_clearance(
                &face,
                &edges,
                &tolerance,
                &tolerance,
                &mut Decider::default(),
            )
            .unwrap();
            polygon_check(&face, &edges).unwrap();
            let error = check_loops(
                &face,
                &edges,
                &tolerance,
                &tolerance,
                &mut Decider::default(),
            )
            .unwrap_err();
            assert_eq!(error.code, "numerical.invalid-trim");
            assert!(error.to_string().contains("interior holes overlap or nest"));
            face.loops.swap(1, 2);
        }
    }

    let (mut face, edges) = rim_beside_d_shaped_hole();
    for main_work in D_SHAPED_HOLE_MAIN_WORK {
        admits_within(main_work, || {
            check_loops(
                &face,
                &edges,
                &tolerance,
                &tolerance,
                &mut Decider::default(),
            )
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
    circle_clearance(
        &face,
        &edges,
        &tolerance,
        &tolerance,
        &mut Decider::default(),
    )
    .unwrap();
    polygon_check(&face, &edges).unwrap();
    let error = check_loops(
        &face,
        &edges,
        &tolerance,
        &tolerance,
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(
        error
            .to_string()
            .contains("hole is not strictly inside the outer loop")
    );

    // Between the two arcs the rim is on the face.
    let (face, edges) = rim_in_outer_half_annulus([q("1.0025"), q("0")]);
    admits_within(OUTER_HALF_ANNULUS_MAIN_WORK, || {
        check_loops(
            &face,
            &edges,
            &tolerance,
            &tolerance,
            &mut Decider::default(),
        )
    });
}

// Close half of the small rim of `half_annulus` with its diameter.
fn half_disk(face: &mut NumericalFace, edges: &mut Vec<NumericalEdge>, boundary: usize) {
    let arc = &mut face.loops[boundary][0];
    arc.uv[1][0] = &arc.uv[0][0] - &q("0.002");
    let half = period().mul_pow2(-1);
    edges[arc.edge].parameters[1] = if arc.sense == Sense::Same {
        half
    } else {
        -half
    };
    arc.sense = Sense::Same;
    edges[arc.edge].vertices[1] = 6;
    let [left, y] = &arc.uv[1];
    edges.push(NumericalEdge {
        key: "diameter".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(left.clone(), y.clone(), q("0")).to_real(),
            dir: RVector3::new(q("1"), q("0"), q("0")).to_real(),
        }),
        parameters: [q("0"), q("0.002")],
        vertices: [6, 1],
    });
    let uv = [arc.uv[1].clone(), arc.uv[0].clone()];
    face.loops[boundary].push(NumericalTrim {
        edge: edges.len() - 1,
        tag: CopyTag::Independent,
        sense: Sense::Same,
        uv,
    });
}

fn half_disk_in_bay() -> NumericalDefinition {
    let mut def = half_annulus([q("0.9641"), q("0.1918")], &q("0.001"));
    let face = &mut def.faces[0];
    face.loops.remove(0);
    face.sense = Sense::Reversed;
    face.loops[1][0].sense = Sense::Same;
    half_disk(face, &mut def.edges, 1);
    let [x, y] = &face.loops[1][0].uv[1];
    def.vertices.push(NumericalVertex {
        key: "diameter-end".into(),
        position: [x.clone(), y.clone(), q("0")],
    });
    // The annulus now owns the face: remove the unused enclosing circle.
    def.vertices.remove(0);
    def.edges.remove(0);
    for edge in &mut def.edges {
        edge.vertices = edge.vertices.map(|v| v - 1);
    }
    for trim in face.loops.iter_mut().flatten() {
        trim.edge -= 1;
    }
    def
}

#[test]
fn a_half_disk_in_the_bay_of_a_concave_arc_is_not_a_hole_of_the_face() {
    let def = half_disk_in_bay();
    polygon_check(&def.faces[0], &def.edges).unwrap();
    let tolerance = q("0.0005");
    let (answer, work) = with_operation_budget(11_830, || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions {
                tolerance_mm: tolerance,
                ..NumericalOptions::default()
            },
            &q("0.000001"),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let err = answer.unwrap_err();
    assert_eq!(err.code, "numerical.invalid-trim");
    assert!(
        err.to_string()
            .contains("hole is not strictly inside the outer loop")
    );
}

#[test]
fn a_displaced_line_cannot_disprove_nesting_of_a_valid_half_disk() {
    let arc_ends = [q("-0.7"), q("0.9")];
    let bay_radius = q("0.436");
    let bay_center = q("0.434");
    let bay_end = |t| {
        let angle = Ball::from_rational(t, BITS);
        [
            &bay_center - &(&bay_radius * &angle.cos().mid()),
            &bay_radius * &angle.sin().mid(),
        ]
    };
    let declared = [
        bay_end(&arc_ends[1]),
        [q("-1"), q("0.4")],
        [q("-1"), q("-0.5")],
        [q("1"), q("-0.5")],
        [q("1"), q("0.4")],
        [q("0.4"), q("0.4")],
        // The first interior wall sample must stay to the right of the bay
        // chord; otherwise the sampled outer loop already crosses itself.
        [q("0.4"), q("0.04")],
        [q("0.00401"), q("0.04")],
        [q("0.00049"), q("-0.0001")],
        [q("0.4"), q("-0.06")],
        [q("0.4"), q("-0.35")],
        bay_end(&arc_ends[0]),
        [q("-0.00075"), q("0")],
        [q("0.000115"), q("0.000035")],
        [q("0.000115"), q("-0.000035")],
    ];
    let mut vertices: Vec<_> = declared
        .iter()
        .enumerate()
        .map(|(i, [x, y])| NumericalVertex {
            key: format!("v{i}"),
            position: [x.clone(), y.clone(), q("0")],
        })
        .collect();
    vertices[8].position[0] = q("0.000245");
    vertices[12].position[0] = q("-0.000335");

    let mut edges = Vec::new();
    let mut trim = |vertices: [usize; 2], curve, parameters| {
        let edge = edges.len();
        edges.push(NumericalEdge {
            key: format!("e{edge}"),
            curve,
            parameters,
            vertices,
        });
        NumericalTrim {
            edge,
            sense: Sense::Same,
            tag: CopyTag::Independent,
            uv: vertices.map(|i| declared[i].clone()),
        }
    };
    let line_end = |i: usize| {
        if i == 8 {
            [q("0"), q("-0.0001")]
        } else {
            declared[i].clone()
        }
    };
    let line = |[a, b]: [usize; 2]| {
        let [x, y] = line_end(a);
        let [u, v] = line_end(b);
        Curve::Line(catallax_shapes::Line {
            dir: RVector3::new(&u - &x, &v - &y, q("0")).to_real(),
            origin: RPoint3::new(x, y, q("0")).to_real(),
        })
    };
    let mut outer: Vec<_> = (0..11)
        .map(|i| trim([i, i + 1], line([i, i + 1]), [q("0"), q("1")]))
        .collect();
    let circle = |x, radius: &Rational| {
        Curve::Circle(Circle {
            center: RPoint3::new(x, q("0"), q("0")).to_real(),
            normal: RVector3::new(q("0"), q("0"), q("-1")).to_real(),
            ref_dir: RVector3::new(q("-1"), q("0"), q("0")).to_real(),
            radius_sq: (radius * radius).into(),
        })
    };
    outer.push(trim([11, 0], circle(bay_center, &bay_radius), arc_ends));
    let half_disk = circle(q("0.000115"), &q("0.000035"));
    let quarter = period().mul_pow2(-2);
    let hole = vec![
        trim([12, 13], half_disk.clone(), [q("0"), quarter.clone()]),
        trim([13, 14], line([13, 14]), [q("0"), q("1")]),
        trim([14, 12], half_disk, [-quarter, q("0")]),
    ];
    let (mut face, _) = split_annulus("0", false);
    face.loops = vec![outer, hole];
    let def = NumericalDefinition {
        name: "half-disk beside a displaced bay wall".into(),
        vertices,
        edges,
        faces: vec![face],
    };
    admit_recorded(
        BodyKind::Surface,
        def,
        Vec::new(),
        NumericalOptions::default(),
        &q("0.0005"),
        &mut Decider::default(),
    )
    .unwrap();
}

#[test]
fn distant_edge_on_arc_does_not_hide_a_hole_in_the_bay() {
    let mut def = half_disk_in_bay();
    let trims = &mut def.faces[0].loops[0];
    let outer = trims.remove(0);
    let [start, end] = def.edges[outer.edge].vertices;
    let y = q("0.1918");
    let waypoints = [
        [q("2"), q("1.005")],
        [q("2"), y.clone()],
        [q("1.5"), y.clone()],
        [q("1.5"), q("-1.005")],
    ];
    let mut vertices = vec![start];
    for [x, y] in waypoints {
        vertices.push(def.vertices.len());
        def.vertices.push(NumericalVertex {
            key: format!("turn-{}", vertices.len()),
            position: [x, y, q("0")],
        });
    }
    vertices.push(end);
    for (i, v) in vertices.windows(2).enumerate() {
        let [a, b] = [v[0], v[1]].map(|j| {
            let [x, y, _] = &def.vertices[j].position;
            [x.clone(), y.clone()]
        });
        let (curve, parameters) = if i == 2 {
            // At witness height, the full projection spans the witness.
            // The finite arc runs from x=2 to x≈1.5, with <1e-6 mm sag.
            (
                Curve::Circle(catallax_shapes::Circle {
                    center: RPoint3::new(q("2"), y.clone(), q("-10000000")).to_real(),
                    normal: RVector3::new(q("0"), q("1"), q("0")).to_real(),
                    ref_dir: RVector3::new(q("0"), q("0"), q("1")).to_real(),
                    radius_sq: q("100000000000000").into(),
                }),
                [q("0"), q("-0.00000005")],
            )
        } else {
            let [dx, dy] = std::array::from_fn(|j| &b[j] - &a[j]);
            let len = dx.abs() + dy.abs();
            (
                Curve::Line(catallax_shapes::Line {
                    origin: RPoint3::new(a[0].clone(), a[1].clone(), q("0")).to_real(),
                    dir: RVector3::new(
                        dx.checked_div(&len).unwrap(),
                        dy.checked_div(&len).unwrap(),
                        q("0"),
                    )
                    .to_real(),
                }),
                [q("0"), len],
            )
        };
        let edge = NumericalEdge {
            key: format!("outer-{i}"),
            curve,
            parameters,
            vertices: [v[0], v[1]],
        };
        let index = if i == 0 {
            def.edges[outer.edge] = edge;
            outer.edge
        } else {
            def.edges.push(edge);
            def.edges.len() - 1
        };
        trims.insert(
            i,
            NumericalTrim {
                edge: index,
                uv: [a, b],
                ..outer.clone()
            },
        );
    }
    polygon_check(&def.faces[0], &def.edges).unwrap();
    let err = admit_recorded(
        BodyKind::Surface,
        def,
        Vec::new(),
        NumericalOptions::default(),
        &q("0.000001"),
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(err.code, "numerical.invalid-trim");
    assert!(err.detail.contains("hole is not strictly inside"));
}

#[test]
fn opposite_joins_at_a_split_end_do_not_obscure_the_point_winding() {
    let (mut face, mut edges) = rim_in_outer_half_annulus([q("0.9988"), q("0")]);
    half_disk(&mut face, &mut edges, 1);
    // Replace the inner semicircle by two quarter arcs. Both visit (1,0)
    // at t=0 but their common declared end lies to the left of the witness.
    let mut right = edges[4].clone();
    edges[4].parameters[1] = q("0");
    edges[4].vertices[1] = 7;
    right.parameters[0] = q("0");
    right.vertices[0] = 7;
    let mut second = face.loops[0][2].clone();
    second.edge = edges.len();
    edges.push(right);
    let join = [q("0.9997"), q("0")];
    face.loops[0][2].uv[1] = join.clone();
    second.uv[0] = join;
    face.loops[0].insert(3, second);
    let mut wind = nesting::FiniteLoops::for_face(&face, &edges).unwrap();
    sample_planar_loops(&face, &edges, Some(&mut wind), &mut Decider::default()).unwrap();
    let p = &face.loops[1][0].uv[0];
    assert_eq!(wind.point_side(p, 0), Some(false));
}

#[test]
fn two_line_and_arc_holes_use_the_projected_arcs_in_either_order() {
    let tolerance = q("0.0005");
    for (distance, nested) in [(q("1.0025"), true), (q("0.991"), false)] {
        let NumericalDefinition {
            mut faces,
            mut edges,
            ..
        } = half_annulus(
            [&distance * &q("99/101"), &distance * &q("20/101")],
            &q("0.001"),
        );
        let face = &mut faces[0];
        half_disk(face, &mut edges, 2);
        // Project both holes by (x,y) -> (x,4y/5). Comparing to carrier
        // circles rather than projected ellipses misplaces the nested hole.
        for edge in &mut edges[1..] {
            match &mut edge.curve {
                Curve::Circle(c) => {
                    c.normal = RVector3::new(q("0"), q("3"), q("4")).to_real();
                    c.center.y = &c.center.y * &q("4/5").into();
                }
                Curve::Line(l) => {
                    l.origin.y = &l.origin.y * &q("4/5").into();
                    l.dir.y = &l.dir.y * &q("4/5").into();
                }
                _ => unreachable!(),
            }
        }
        for trim in face.loops[1..].iter_mut().flatten() {
            for uv in &mut trim.uv {
                uv[1] = &uv[1] * &q("4/5");
            }
        }
        for _ in 0..2 {
            polygon_check(face, &edges).unwrap();
            let admit = || {
                check_loops(
                    face,
                    &edges,
                    &tolerance,
                    &tolerance,
                    &mut Decider::default(),
                )
            };
            if nested {
                let error = admit().unwrap_err();
                assert_eq!(error.code, "numerical.invalid-trim");
                assert!(error.to_string().contains("interior holes overlap or nest"));
            } else {
                admits_within(3_432, admit);
            }
            face.loops.swap(1, 2);
        }
    }
}

// Place the near end of a half-disk on the radius (9999, 200)/10001
// of the inner arc. At this angle the two sampled semicircles of the
// half-annulus put both sides of the true inner arc inside the face.
fn radial_half_disk(
    distance: Rational,
    radius_sq: catallax_numbers::Real,
    h: Rational,
    r: Rational,
    unit: [Rational; 2],
) -> NumericalDefinition {
    let uv = |d: &Rational| unit.each_ref().map(|v| v * d);
    let mut def = half_annulus(uv(&(&distance + &r)), &r);
    let face = &mut def.faces[0];
    face.loops.remove(0);
    face.sense = Sense::Reversed;
    let pi = Ball::pi(512).mid();
    let half_pi = pi.mul_pow2(-1);
    def.edges[2].parameters = [half_pi.clone(), -&half_pi];
    def.edges[4].parameters = [-&half_pi, half_pi];
    let Curve::Circle(inner) = &mut def.edges[4].curve else {
        unreachable!()
    };
    inner.radius_sq = radius_sq;
    for (i, y) in [(4, -&h), (5, h.clone())] {
        def.vertices[i].position[1] = y;
    }
    for trim in &mut face.loops[0] {
        trim.uv = def.edges[trim.edge].vertices.map(|v| {
            let [x, y, _] = &def.vertices[v].position;
            [x.clone(), y.clone()]
        });
    }
    for edge in [3, 5] {
        def.edges[edge].parameters[1] = &q("1.005") - &h;
    }
    let Curve::Line(line) = &mut def.edges[5].curve else {
        unreachable!()
    };
    line.origin = RPoint3::new(q("0"), h, q("0")).to_real();
    let [a, b] = [uv(&distance), uv(&(&distance + &r.mul_pow2(1)))];
    let Curve::Circle(small) = &mut def.edges[1].curve else {
        unreachable!()
    };
    small.ref_dir = RVector3::new(-&unit[0], -&unit[1], q("0")).to_real();
    def.edges[1].parameters[1] = pi;
    def.edges[1].vertices[1] = 6;
    def.vertices[1].position = [a[0].clone(), a[1].clone(), q("0")];
    def.vertices.push(NumericalVertex {
        key: "far".into(),
        position: [b[0].clone(), b[1].clone(), q("0")],
    });
    let arc = &mut face.loops[1][0];
    arc.sense = Sense::Same;
    arc.uv = [a.clone(), b.clone()];
    face.loops[1].push(NumericalTrim {
        edge: def.edges.len(),
        sense: Sense::Same,
        tag: CopyTag::Independent,
        uv: [b.clone(), a],
    });
    def.edges.push(NumericalEdge {
        key: "diameter".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(b[0].clone(), b[1].clone(), q("0")).to_real(),
            dir: RVector3::new(-&unit[0], -&unit[1], q("0")).to_real(),
        }),
        parameters: [q("0"), r.mul_pow2(1)],
        vertices: [6, 1],
    });
    def.vertices.remove(0);
    def.edges.remove(0);
    for edge in &mut def.edges {
        edge.vertices = edge.vertices.map(|v| v - 1);
    }
    for trim in face.loops.iter_mut().flatten() {
        trim.edge -= 1;
    }
    def
}

fn split_half_annulus(
    mut def: NumericalDefinition,
    h: Rational,
    split: Rational,
    alter: impl Fn(&mut catallax_shapes::Circle),
) -> NumericalDefinition {
    let trims = &mut def.faces[0].loops[0];
    // Split both sides at the same angle so the coarser convex polygon
    // cannot cross the inner polygon. Only the concave UV join moves.
    let angle = Ball::from_rational(&split, BITS);
    for (i, r, offset) in [(2, h, q("0.00098")), (0, q("1.005"), q("0"))] {
        let index = trims[i].edge;
        let mut right = def.edges[index].clone();
        let vertex = def.vertices.len();
        let x = &r * &angle.cos().mid();
        let y = &r * &angle.sin().mid();
        def.vertices.push(NumericalVertex {
            key: format!("split-{i}"),
            position: [x.clone(), y.clone(), q("0")],
        });
        def.edges[index].parameters[1] = split.clone();
        def.edges[index].vertices[1] = vertex;
        right.parameters[0] = split.clone();
        right.vertices[0] = vertex;
        right.key = format!("quarter-{i}");
        if i == 2 {
            let Curve::Circle(c) = &mut right.curve else {
                unreachable!()
            };
            c.normal.z = -&c.normal.z;
            alter(c);
            right.parameters = right.parameters.map(|t| -t);
        }
        let mut second = trims[i].clone();
        second.edge = def.edges.len();
        def.edges.push(right);
        let uv = [x - offset, y];
        trims[i].uv[1] = uv.clone();
        second.uv[0] = uv;
        trims.insert(i + 1, second);
    }
    def
}

fn split_bay(split: Rational, alter: impl Fn(&mut catallax_shapes::Circle)) -> NumericalDefinition {
    split_bay_at_radius(q("1.00001"), split, alter)
}

fn split_bay_at_radius(
    h: Rational,
    split: Rational,
    alter: impl Fn(&mut catallax_shapes::Circle),
) -> NumericalDefinition {
    let def = radial_half_disk(
        &h - &q("0.001015"),
        (&h * &h).into(),
        h.clone(),
        q("0.000001"),
        [q("99999991/100000009"), q("60000/100000009")],
    );
    split_half_annulus(def, h, split, alter)
}

fn algebraic_zero() -> catallax_numbers::Real {
    let root = catallax_numbers::Real::from_i64(2).sqrt();
    // sqrt(3+2 sqrt(2)) = 1+sqrt(2), without matching definitions.
    (&catallax_numbers::Real::from_i64(3) + &(&root + &root)).sqrt()
        - (&catallax_numbers::Real::one() + &root)
}

fn half_disk_at_algebraic_split() -> NumericalDefinition {
    split_bay(q("0.000001"), |c| {
        let zero = algebraic_zero();
        c.center.x = zero.clone();
        c.radius_sq = &c.radius_sq + &zero;
        c.ref_dir.x = catallax_numbers::Real::from_i64(2).sqrt();
        c.normal.z = -catallax_numbers::Real::from_i64(3).sqrt();
    })
}

#[test]
fn distinct_circles_join_at_the_same_parameter_origin_in_the_bay() {
    let def = split_bay(q("0"), |c| {
        // Move the center by precisely the increase in radius: the
        // endpoints coincide at (h,0), although neither carrier is the other.
        c.radius_sq = &c.radius_sq + &catallax_numbers::Real::from(q("0.00000001"));
        c.center.x = &catallax_numbers::Real::from(q("1.00001")) - &c.radius_sq.sqrt();
    });
    polygon_check(&def.faces[0], &def.edges).unwrap();
    let err = admit_recorded(
        BodyKind::Surface,
        def,
        Vec::new(),
        NumericalOptions::default(),
        &q("0.0005"),
        &mut Decider::default(),
    )
    .unwrap_err();
    assert_eq!(err.code, "numerical.invalid-trim");
    assert!(err.detail.contains("hole is not strictly inside"));
}

#[test]
fn a_displaced_witness_touching_a_true_arc_needs_no_join_proof() {
    let mut def = radial_half_disk(
        q("1.0001"),
        q("1").into(),
        q("1"),
        q("0.0002"),
        [q("1"), q("0")],
    );
    let hole = &mut def.faces[0].loops[1];
    let p = [q("0.9992"), q("0")];
    hole[0].uv[0] = p.clone();
    hole[1].uv[1] = p;
    let def = split_half_annulus(def, q("1"), q("0"), |c| c.center.x = algebraic_zero());
    let face = &def.faces[0];
    let mut wind = nesting::FiniteLoops::for_face(face, &def.edges).unwrap();
    sample_planar_loops(face, &def.edges, Some(&mut wind), &mut Decider::default()).unwrap();
    // Geometry and polygon sampling are already available. The disk hits
    // the unit arc, so this nesting check must need zero exact-proof work.
    let mut dec = Decider::new(catallax_numbers::BudgetPolicy {
        max_work: 0,
        ..Default::default()
    });
    wind.check(&mut dec).unwrap();
    admits_within(4_423, || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions::default(),
            &q("0.0005"),
            &mut Decider::default(),
        )
    });
}

fn two_split_bay() -> NumericalDefinition {
    let mut def = half_disk_at_algebraic_split();
    // Split the algebraically reparameterized concave arc again, moving
    // its following true endpoint outwards but both declared ends inwards.
    let angle = q("0.00002");
    let t = Ball::from_rational(&angle, BITS);
    let h = q("1.00001");
    let (x, y) = (&h * &t.cos().mid(), &h * &t.sin().mid());
    let trims = &mut def.faces[0].loops[0];
    let i = 4;
    let edge = &mut def.edges[trims[i].edge];
    let mut following = edge.clone();
    let mut tail = trims[i].clone();
    let v = def.vertices.len();
    def.vertices.push(NumericalVertex {
        key: "second-split".into(),
        position: [x.clone(), y.clone(), q("0")],
    });
    edge.parameters[1] = -&angle;
    edge.vertices[1] = v;
    following.parameters[0] = -&angle;
    following.vertices[0] = v;
    following.key = "after-second-split".into();
    let Curve::Circle(c) = &mut following.curve else {
        unreachable!()
    };
    let r = h + q("0.000000001");
    c.radius_sq = (&r * &r).into();
    tail.edge = def.edges.len();
    def.edges.push(following);
    let uv = [x - q("0.00098"), y];
    trims[i].uv[1] = uv.clone();
    tail.uv[0] = uv;
    trims.insert(i + 1, tail);
    def
}

#[test]
fn a_later_split_with_disjoint_ends_does_not_hide_a_hole_in_the_bay() {
    let def = two_split_bay();
    // The second split's following arc is 0.000000001 longer in radius.
    assert!(hole_far_end_inside(&def, &q("1.00001")));
    {
        let face = &def.faces[0];
        let mut wind = nesting::FiniteLoops::for_face(face, &def.edges).unwrap();
        sample_planar_loops(face, &def.edges, Some(&mut wind), &mut Decider::default()).unwrap();
        // The filter refuses it: no proof work is needed.
        let mut dec = Decider::new(catallax_numbers::BudgetPolicy {
            max_work: 0,
            ..Default::default()
        });
        assert_eq!(
            wind.check(&mut dec).unwrap_err().code,
            "numerical.invalid-trim"
        );
    }
    refuses_within(58_313, "not strictly inside", || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions::default(),
            &q("0.0005"),
            &mut Decider::default(),
        )
    });
}

#[test]
fn projected_singleton_ends_at_different_heights_do_not_hide_a_hole_in_the_bay() {
    let def = split_bay_at_radius(q("1"), q("0"), |c| {
        let delta = Rational::one().mul_pow2(-20);
        let r = &q("1") + &delta;
        c.radius_sq = (&r * &r).into();
        c.center.x = (-delta).into();
        c.center.z = Rational::one().mul_pow2(-23).into();
    });
    // The second arc's centre is 2^-20 off the origin and its radius 2^-20
    // longer, so it too keeps at least 1 from the origin.
    assert!(hole_far_end_inside(&def, &q("1")));
    refuses_within(2_506, "not strictly inside", || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions::default(),
            &q("0.0005"),
            &mut Decider::default(),
        )
    });
}

#[test]
fn two_separated_bays_both_refuse_their_holes() {
    let mut first = split_bay(q("0"), |c| {
        c.center.x = algebraic_zero();
        c.center.z = q("0.0000001").into();
    });
    let mut second = two_split_bay();
    // Turn the second bay through half a turn and put it four units left.
    // Join the parallel radial edges by two horizontal lines, making one
    // outer boundary. Each bay keeps its own witness and displaced joins.
    let shift = q("-4");
    let dx = catallax_numbers::Real::from(shift.clone());
    let translate = |x: &catallax_numbers::Real| &dx - x;
    let nv = first.vertices.len();
    let ne = first.edges.len();
    for v in &mut second.vertices {
        v.position[0] = &shift - &v.position[0];
        v.position[1] = -&v.position[1];
        v.key.insert_str(0, "second-");
    }
    for e in &mut second.edges {
        e.vertices = e.vertices.map(|v| nv + v);
        match &mut e.curve {
            Curve::Line(l) => {
                l.origin.x = translate(&l.origin.x);
                l.origin.y = -&l.origin.y;
                l.dir.x = -&l.dir.x;
                l.dir.y = -&l.dir.y;
            }
            Curve::Circle(c) => {
                c.center.x = translate(&c.center.x);
                c.center.y = -&c.center.y;
                c.ref_dir.x = -&c.ref_dir.x;
                c.ref_dir.y = -&c.ref_dir.y;
                c.normal.x = -&c.normal.x;
                c.normal.y = -&c.normal.y;
            }
            _ => unreachable!(),
        }
        e.key.insert_str(0, "second-");
    }
    first.vertices.extend(second.vertices);
    first.edges.extend(second.edges);
    let [mut outer, mut hole]: [_; 2] = second.faces.remove(0).loops.try_into().unwrap();
    for t in outer.iter_mut().chain(&mut hole) {
        t.edge += ne;
        for uv in &mut t.uv {
            uv[0] = &shift - &uv[0];
            uv[1] = -&uv[1];
        }
    }
    let join = outer
        .iter()
        .position(|t| first.edges[t.edge].key == "second-half-annulus-1")
        .unwrap();
    outer.rotate_left(join + 1);
    let boundary = &mut first.faces[0].loops[0];
    let a = boundary.last_mut().unwrap();
    let b = outer.last_mut().unwrap();
    assert_eq!(first.edges[a.edge].key, "half-annulus-3");
    std::mem::swap(&mut a.uv[1], &mut b.uv[1]);
    let av = first.edges[a.edge].vertices[1];
    first.edges[a.edge].vertices[1] = first.edges[b.edge].vertices[1];
    first.edges[b.edge].vertices[1] = av;
    for (trim, dx) in [(a, q("-1")), (b, q("1"))] {
        let edge = &mut first.edges[trim.edge];
        let [x, y] = &trim.uv[0];
        edge.curve = Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(x.clone(), y.clone(), q("0")).to_real(),
            dir: RVector3::new(dx, q("0"), q("0")).to_real(),
        });
        edge.parameters = [q("0"), q("4")];
    }
    boundary.extend(outer);
    first.faces[0].loops.push(hole);
    for key in ["far", "second-far"] {
        let far = first.vertices.iter().find(|v| v.key == key).unwrap();
        let x = &far.position[0] - &q(if key == "far" { "0" } else { "-4" });
        let y = &far.position[1];
        assert!(&x * &x + y * y < q("1.00001") * q("1.00001"));
    }
    refuses_within(69_148, "not strictly inside", || {
        admit_recorded(
            BodyKind::Surface,
            first,
            Vec::new(),
            NumericalOptions::default(),
            &q("0.0005"),
            &mut Decider::default(),
        )
    });
}

#[test]
fn a_hole_in_the_bay_past_an_unprovable_join_needs_no_proof_work() {
    let def = half_disk_at_algebraic_split();
    let face = &def.faces[0];
    let mut wind = nesting::FiniteLoops::for_face(face, &def.edges).unwrap();
    sample_planar_loops(face, &def.edges, Some(&mut wind), &mut Decider::default()).unwrap();
    let mut dec = Decider::new(catallax_numbers::BudgetPolicy {
        max_work: 0,
        ..Default::default()
    });
    assert_eq!(
        wind.check(&mut dec).unwrap_err().code,
        "numerical.invalid-trim"
    );

    let mut expired = Decider::default();
    expired.set_deadline(Some(std::time::Instant::now()));
    assert_eq!(
        wind.check(&mut expired).unwrap_err().code,
        "numbers.deadline"
    );
}

#[test]
fn a_reversed_circle_frame_needs_no_join_proof_to_refuse_a_hole_in_the_bay() {
    let def = half_disk_at_algebraic_split();
    assert!(hole_far_end_inside(&def, &q("1.00001")));
    polygon_check(&def.faces[0], &def.edges).unwrap();
    // The base admitted at this allowance, short of a join proof. The
    // hole's own ends are clear of both arcs, so no join needs one.
    refuses_within(32_080, "not strictly inside", || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions::default(),
            &q("0.0005"),
            &mut Decider::default(),
        )
    });
}

#[test]
fn an_allowed_witness_displacement_cannot_refuse_a_disjoint_half_disk() {
    let tol = q("0.0005");
    let mut def = radial_half_disk(
        q("1.0001"),
        q("1").into(),
        q("1"),
        q("0.0002"),
        [q("9999/10001"), q("200/10001")],
    );
    let declared = [q("9999/10001"), q("200/10001")].map(|v| v * q("0.9999"));
    let hole = &mut def.faces[0].loops[1];
    hole[0].uv[0] = declared.clone();
    hole[1].uv[1] = declared;
    // The curve and vertex stay at radius 1.0001; only the UV end moves.
    // The whole physical half-disk remains outside the unit-radius bay.
    admits_within(1_904, || {
        admit_recorded(
            BodyKind::Surface,
            def,
            Vec::new(),
            NumericalOptions {
                tolerance_mm: tol.clone(),
                ..NumericalOptions::default()
            },
            &tol,
            &mut Decider::default(),
        )
    });
}

#[test]
fn a_strict_gap_below_clearance_precision_is_proved_on_both_sides() {
    // The hole's near end sits 2^-160 inside or outside the inner arc of
    // radius 1.0002^(1/4). Both distances lie in the 128-bit enclosure of
    // that radius, so the filter cannot place it, and the proof must refine.
    let dec = &mut Decider::default();
    let radius_sq = catallax_numbers::Real::from(q("1.0002")).sqrt();
    let radius = |bits| dec.enclose_at(&radius_sq, bits).unwrap().sqrt().unwrap();
    let fine = radius(512);
    let coarse = radius(BITS);
    let step = Rational::one().mul_pow2(-160);
    let recorded = Rational::one().mul_pow2(-180);
    let options = NumericalOptions {
        tolerance_mm: recorded.clone(),
        ..NumericalOptions::default()
    };
    let unit = [q("9999/10001"), q("200/10001")];
    for outside in [false, true] {
        let distance = if outside {
            &fine.hi() + &step
        } else {
            &fine.lo() - &step
        };
        assert!(coarse.lo() < distance && distance < coarse.hi());
        // The independent oracle: with the radius's fourth power 5001/5000,
        // the sign of 5000 d^4 - 5001 places the near end, root-free. Inside,
        // the hole's diameter crosses the finite inner arc; outside, the
        // whole half-disk lies in the material, 0.0004 short of the outer arc.
        let fourth = (&distance * &distance) * (&distance * &distance);
        let oracle = (Rational::from_i64(5000) * fourth - Rational::from_i64(5001)).sign();
        assert_eq!(oracle == Sign::Positive, outside);
        let def = radial_half_disk(
            distance,
            radius_sq.clone(),
            fine.mid(),
            q("0.0002"),
            unit.clone(),
        );
        let admit = |def: NumericalDefinition, mut dec: Decider| {
            admit_recorded(
                BodyKind::Surface,
                def,
                Vec::new(),
                options.clone(),
                &recorded,
                &mut dec,
            )
        };
        let (answer, work) =
            with_operation_budget(DEFAULT_WORK, || admit(def.clone(), Decider::default()));
        assert!(!work.exhausted);
        if outside {
            answer.unwrap();
        } else {
            let error = answer.unwrap_err();
            assert_eq!(error.code, "numerical.invalid-trim");
            assert!(error.detail.contains("not strictly inside"), "{error:?}");
        }
        // The base revision admitted both at these allowances. The proof
        // does not fit them: the request runs out of work, which is neither
        // an admission nor an invalid trim.
        let main_work = if outside { 22_604 } else { 23_094 };
        assert!(work.used > main_work);
        let (old, spent) =
            with_operation_budget(main_work, || admit(def.clone(), Decider::default()));
        assert!(spent.exhausted);
        assert_eq!(old.unwrap_err().code, "numbers.operation-budget");
        // Capped at the filter's precision the decider still settles the
        // carrier signs exactly: the radius is algebraic. That is a proof.
        let capped = admit(
            def.clone(),
            Decider::new(catallax_numbers::BudgetPolicy {
                max_precision_bits: BITS,
                ..Default::default()
            }),
        );
        assert_eq!(capped.is_ok(), outside);
        // With no decision work as well, nothing settles the near end: the
        // decision stays open, which is not an invalid trim.
        {
            let face = &def.faces[0];
            let mut loops = nesting::FiniteLoops::for_face(face, &def.edges).unwrap();
            sample_planar_loops(face, &def.edges, Some(&mut loops), &mut Decider::default())
                .unwrap();
            let mut forced = Decider::new(catallax_numbers::BudgetPolicy {
                max_precision_bits: BITS,
                max_work: 0,
            });
            let error = loops.check(&mut forced).unwrap_err();
            assert_eq!(error.code, nesting::UNRESOLVED, "{error:?}");
            assert!(error.detail.contains("at 128 bits"), "{error:?}");
        }
        // A deadline that has passed is not a geometric answer.
        let mut expired = Decider::default();
        expired.set_deadline(Some(std::time::Instant::now()));
        assert_eq!(admit(def, expired).unwrap_err().code, "numbers.deadline");
    }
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
fn an_arc_that_cannot_be_sampled_still_decides_the_rim_inside_it() {
    let radius = q("0.001");
    let mut definition = rim_inside_arc_with_huge_parameters();
    let options = NumericalOptions {
        tolerance_mm: radius.clone(),
        ..NumericalOptions::default()
    };
    // The sampled polygon of the arc misses the rim and passes on its own.
    let face = &definition.faces[0];
    circle_clearance(
        face,
        &definition.edges,
        &radius,
        &radius,
        &mut Decider::default(),
    )
    .unwrap();
    polygon_check(face, &definition.edges).unwrap();
    for _ in 0..2 {
        let error = admit_recorded(
            BodyKind::Surface,
            definition.clone(),
            Vec::new(),
            options.clone(),
            &radius,
            &mut Decider::default(),
        )
        .unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
        assert!(error.to_string().contains("interior holes overlap or nest"));
        definition.faces[0].loops.swap(1, 2);
    }
}

#[test]
fn a_short_arc_with_declared_ends_off_its_own_keeps_its_rim_outside() {
    // Each face with the caller's limit and the tolerance its file recorded.
    // The last limit is far above the recorded tolerance: clearance keeps
    // the limit, and the recorded tolerance bounds the ends.
    for (mut definition, limit, recorded, main_work) in [
        (
            rim_beside_short_arc_with_swapped_ends(),
            "0.001",
            "0.001",
            SHORT_ARC_RECORDED_MAIN_WORK,
        ),
        (
            rim_at_centre_of_short_arc_with_far_ends(),
            "0.48",
            "0.48",
            FAR_ENDS_RECORDED_MAIN_WORK,
        ),
        (
            rim_at_centre_of_short_leaning_arc(),
            "0.399",
            "0.001",
            LEANING_ARC_RECORDED_MAIN_WORK,
        ),
        // The recorded tolerance is as large. Twice it could carry an end
        // far round the centre, yet the ends are declared beside each other
        // and the arc is short, so one turn fits.
        (
            rim_at_centre_of_short_leaning_arc(),
            "0.399",
            "0.399",
            LEANING_ARC_WIDE_RECORDED_MAIN_WORK,
        ),
    ] {
        let options = NumericalOptions {
            tolerance_mm: q(limit),
            ..NumericalOptions::default()
        };
        for main_work in main_work {
            admits_within(main_work, || {
                admit_recorded(
                    BodyKind::Surface,
                    definition.clone(),
                    Vec::new(),
                    options.clone(),
                    &q(recorded),
                    &mut Decider::default(),
                )
            });
            definition.faces[0].loops.swap(1, 2);
        }
    }
}

#[test]
fn a_leaning_arc_refuses_only_where_two_turns_fit_its_declared_ends() {
    let (mut face, mut edges) = split_annulus("0", false);
    let Curve::Circle(rim) = &mut edges[1].curve else {
        unreachable!()
    };
    rim.radius_sq = q("0.000001").into();
    let at = [q("0.001"), q("0")];
    face.loops.push(vec![NumericalTrim {
        tag: CopyTag::Independent,
        edge: 1,
        sense: Sense::Reversed,
        uv: [at.clone(), at],
    }]);
    // A complete rim sits at the carrier's centre of the split hole's two
    // arcs. Gives the arcs a normal and the first arc's trim a second
    // declared end, then runs clearance and reads how far the arcs lean.
    let mut probe = |normal: [&str; 3], second: [&str; 2], tolerance: &str, ends: &str| {
        for edge in &mut edges[2..4] {
            let Curve::Circle(circle) = &mut edge.curve else {
                unreachable!()
            };
            let [x, y, z] = normal.map(q);
            circle.normal = RVector3::new(x, y, z).to_real();
        }
        face.loops[1][0].uv[1] = second.map(q);
        let dec = &mut Decider::default();
        let Curve::Circle(arc) = &edges[2].curve else {
            unreachable!()
        };
        let conic = Conic::from_curve(&edges[2].curve).unwrap();
        let [_, cosine] = projected_circle(&face, conic, true, &q(tolerance), dec)
            .unwrap()
            .along
            .unwrap();
        let cleared = circle_clearance(&face, &edges, &q(tolerance), &q(ends), dec);
        (cleared.map(|_| ()), lean(&face, arc, &cosine))
    };
    // The first arc is a half turn from (0, 1) to (0, -1). `beside` declares
    // its second end two degrees from its first instead.
    let (across, beside) = (["0", "-1"], ["0.035", "0.999"]);

    // Arcs that lean 37 degrees out of the plane. Their carrier's image
    // holds the rim at a clearance of 0.399. Declared a half turn apart, the
    // ends of a half turn fit one turn only, whatever bounds them.
    let leaning = ["0", "3/5", "4/5"];
    for ends in ["0.001", "0.39", "0.399"] {
        probe(leaning, across, "0.399", ends).0.unwrap();
    }
    // Declared beside the first end, the second end is a half turn from
    // where the span ends, either way round. Both ways fit ends within
    // twice 0.399 of the arc's own, and the arc refuses. Bounds of twice
    // 0.39 are under a quarter turn, where at most one way fits.
    probe(leaning, beside, "0.399", "0.39").0.unwrap();
    let error = probe(leaning, beside, "0.399", "0.399").0.unwrap_err();
    assert_eq!(error.code, "numerical.invalid-trim");
    assert!(error.to_string().contains("leaning circular arc"));

    // A circle in the plane does not lean, whichever way its normal points
    // and however long it is, also where the normal has no exact enclosure.
    // Its arcs never refuse this way, wherever their ends are declared.
    for level in [["0", "0", "1"], ["0", "0", "-1/3"], ["0", "0", "7"]] {
        for second in [across, beside] {
            let (cleared, lean) = probe(level, second, "0.499", "0.499");
            cleared.unwrap();
            assert_eq!(lean, Rational::zero(), "{level:?}");
        }
    }
    // The slightest lean still counts.
    let (_, lean) = probe(
        ["0", "1/1180591620717411303424", "1"],
        across,
        "0.001",
        "0.001",
    );
    assert_eq!(lean.sign(), Sign::Positive);
}

#[test]
fn a_line_is_judged_from_the_witness_of_the_polygon_check() {
    // Recorded admission of a rim whose first declared point and centre lie
    // either side of a line's end chord. The polygon check judges the point,
    // which is outside the hole, and the face admits as it does on the base.
    let mut definition = rim_astride_a_line_end_chord();
    for main_work in LINE_END_CHORD_RECORDED_MAIN_WORK {
        admits_within(main_work, || {
            admit_recorded(
                BodyKind::Surface,
                definition.clone(),
                Vec::new(),
                NumericalOptions::default(),
                &q("0.1"),
                &mut Decider::default(),
            )
        });
        definition.faces[0].loops.swap(1, 2);
    }

    let trim = |edge: usize, from: [&str; 2], to: [&str; 2]| NumericalTrim {
        tag: CopyTag::Independent,
        edge,
        sense: Sense::Same,
        uv: [from.map(q), to.map(q)],
    };
    let (mut face, mut edges) = split_annulus("1", false);
    edges.push(NumericalEdge {
        key: "side".into(),
        curve: Curve::Line(catallax_shapes::Line {
            origin: RPoint3::new(q("-1"), q("0"), q("0")).to_real(),
            dir: RVector3::new(q("2"), q("0"), q("0")).to_real(),
        }),
        parameters: [q("0"), q("1")],
        vertices: [3, 2],
    });
    let (arc, line) = (0, edges.len() - 1);
    let (east, west, origin) = (["1", "0"], ["-1", "0"], ["0", "0"]);
    let half = period().mul_pow2(-1);

    // The upper half of the unit disk: a counter-clockwise half turn, closed
    // by a line whose polygon rises to y = 1/5 between its declared ends.
    // The rim's centre is above that polygon at (0, 3/10), inside the half
    // disk. A witness under it at (0, 1/10) is outside as the polygon check
    // sees the line, and the line is judged from there.
    let risen = [
        ["-1", "0"],
        ["-3/4", "1/5"],
        ["-1/2", "1/5"],
        ["-1/4", "1/5"],
        ["0", "1/5"],
        ["1/4", "1/5"],
        ["1/2", "1/5"],
        ["3/4", "1/5"],
        ["1", "0"],
    ];
    let mut sampled = vec![trim(arc, east, west); SUBDIVISIONS as usize];
    sampled.extend(risen.windows(2).map(|ends| trim(line, ends[0], ends[1])));
    face.loops = vec![vec![trim(arc, east, west), trim(line, west, east)]];
    let upper = ClearedCircles {
        face: &face,
        edges: &edges,
        enclosed: BTreeMap::from([(
            (1, 0),
            EnclosedRim {
                center: ["0", "3/10"].map(q),
                arcs: BTreeMap::from([(
                    0,
                    HoldingArc {
                        center: origin.map(q),
                        turn: Sign::Positive,
                        span: half.clone(),
                    },
                )]),
                joints: BTreeMap::new(),
            },
        )]),
    };
    assert_eq!(
        upper.inside(1, 0, &["0", "3/10"].map(q), &sampled),
        Some(true)
    );
    assert_eq!(
        upper.inside(1, 0, &["0", "1/10"].map(q), &sampled),
        Some(false)
    );

    // The unit circle in two halves, whose declared chords are one diameter.
    // The centre is in the upper half and the witness in the lower. The
    // diameter parts them, and both are inside the circle.
    face.loops = vec![vec![trim(arc, east, west), trim(arc, west, east)]];
    let halves = [0, 1].map(|index| {
        let (center, turn, span) = (origin.map(q), Sign::Positive, half.clone());
        (index, HoldingArc { center, turn, span })
    });
    let whole = ClearedCircles {
        face: &face,
        edges: &edges,
        enclosed: BTreeMap::from([(
            (1, 0),
            EnclosedRim {
                center: ["0", "1/2"].map(q),
                arcs: BTreeMap::from(halves),
                joints: BTreeMap::new(),
            },
        )]),
    };
    for witness in [["0", "1/2"], ["0", "-1/2"], ["1/4", "0"], ["0", "0"]] {
        assert_eq!(
            whole.inside(1, 0, &witness.map(q), &[]),
            Some(true),
            "{witness:?}"
        );
    }
}

#[test]
fn a_rim_centre_on_a_chord_or_at_a_carrier_centre_is_still_decided() {
    let trim = |from: [&str; 2], to: [&str; 2]| NumericalTrim {
        tag: CopyTag::Independent,
        edge: 0,
        sense: Sense::Same,
        uv: [from.map(q), to.map(q)],
    };
    let (mut face, edges) = split_annulus("1", false);
    // Decides a rim centre against one boundary. Each listed trim is an arc:
    // its carrier's centre, its turn and its parameter span.
    type Arc = (usize, [&'static str; 2], Sign, Rational);
    let mut decide = |boundary: Vec<NumericalTrim>, arcs: &[Arc], center: [&str; 2]| {
        face.loops = vec![boundary];
        ClearedCircles {
            face: &face,
            edges: &edges,
            enclosed: BTreeMap::from([(
                (1, 0),
                EnclosedRim {
                    center: center.map(q),
                    arcs: arcs
                        .iter()
                        .map(|(trim, center, turn, span)| {
                            let (center, turn, span) = (center.map(q), *turn, span.clone());
                            (*trim, HoldingArc { center, turn, span })
                        })
                        .collect(),
                    joints: BTreeMap::new(),
                },
            )]),
        }
        .inside(1, 0, &center.map(q), &[])
    };
    let (origin, east, west) = (["0", "0"], ["1", "0"], ["-1", "0"]);
    let counter = Sign::Positive;
    let half = || period().mul_pow2(-1);

    // The unit circle as two counter-clockwise semicircles. Their chords are
    // one diameter. A centre on it, or at the carrier's centre, is inside.
    let circle = || vec![trim(east, west), trim(west, east)];
    let halves = [(0, origin, counter, half()), (1, origin, counter, half())];
    for center in [
        origin,
        ["1/2", "0"],
        ["-1/2", "0"],
        ["0", "1/2"],
        ["0", "-1/2"],
    ] {
        assert_eq!(decide(circle(), &halves, center), Some(true), "{center:?}");
    }

    // The upper half-annulus between radii 1 and 2. Its bay lies under the
    // inner arc and beside both chords, and is outside.
    let annulus = || {
        vec![
            trim(["2", "0"], ["-2", "0"]),
            trim(["-2", "0"], west),
            trim(west, east),
            trim(east, ["2", "0"]),
        ]
    };
    let both = [
        (0, origin, counter, half()),
        (2, origin, Sign::Negative, half()),
    ];
    for center in [
        origin,
        ["1/2", "0"],
        ["-1/2", "0"],
        ["0", "1/2"],
        ["0", "-1/2"],
    ] {
        assert_eq!(decide(annulus(), &both, center), Some(false), "{center:?}");
    }
    // Between the arcs only the outer carrier holds the rim.
    let outer = [(0, origin, counter, half())];
    assert_eq!(decide(annulus(), &outer, ["0", "3/2"]), Some(true));

    // More than a half turn of the unit circle, closed by its chord at
    // x = 3/5. The carrier's centre is inside and the far cap is outside.
    let (top, bottom) = (["3/5", "4/5"], ["3/5", "-4/5"]);
    let cut = || vec![trim(top, bottom), trim(bottom, top)];
    let long = [(0, origin, counter, q("4.428595"))];
    for (center, inside) in [(origin, true), (["-1/2", "0"], true), (["4/5", "0"], false)] {
        assert_eq!(decide(cut(), &long, center), Some(inside), "{center:?}");
    }

    // A clockwise semicircle from (0, 1) to (0, -1), closed by its chord,
    // whose carrier's centre is rounded a hair off that chord, to either
    // side. A rim centre just on the arc's side of the chord is in the half
    // disk, also straight below the carrier's centre. One across the chord
    // is not.
    let semicircle = || vec![trim(["0", "1"], ["0", "-1"]), trim(["0", "-1"], ["0", "1"])];
    for carrier in [
        ["1/1267650600228229401496703205376", "0"],
        ["-1/1267650600228229401496703205376", "0"],
    ] {
        let arc = [(0, carrier, Sign::Negative, half())];
        let beside = ["1/1267650600228229401496703205376", "-1/2"];
        assert_eq!(
            decide(semicircle(), &arc, beside),
            Some(true),
            "{carrier:?}"
        );
        assert_eq!(
            decide(semicircle(), &arc, ["-1/4", "0"]),
            Some(false),
            "{carrier:?}"
        );
    }

    // A clockwise arc of 0.0002 radians of the unit circle, closed by its
    // chord. Its declared ends sit off its own ends: first just the other
    // way round, then 94 degrees apart the other way round. The arc is
    // still the short one between them, so a rim centre in line with it is
    // on neither side of it.
    let tiny = [(0, origin, Sign::Negative, q("0.0002"))];
    for [from, to] in [
        [["9995/10000", "-1/10000"], ["10005/10000", "1/10000"]],
        [["101/100", "-3/4"], ["7/20", "27/50"]],
    ] {
        let short = || vec![trim(from, to), trim(to, from)];
        for center in [origin, ["1/2", "0"]] {
            assert_eq!(
                decide(short(), &tiny, center),
                Some(false),
                "{from:?} {center:?}"
            );
        }
    }

    // The decision takes nothing from a request: it answers under an empty
    // allowance and reports the trims it read as uncharged work.
    let (decided, work) = with_operation_budget(0, || decide(annulus(), &both, ["1/2", "0"]));
    assert_eq!(decided, Some(false));
    assert_eq!((work.used, work.exhausted), (0, false));
    assert!(work.uncharged >= 4);
}

#[test]
fn arc_bulges_and_sub_tolerance_rim_gaps_do_not_pass_endpoint_clearance() {
    for (center, split_outer) in [("5/2", false), ("5/2", true), ("1999/1000", false)] {
        let (face, edges) = split_annulus(center, split_outer);
        let error = circle_clearance(
            &face,
            &edges,
            &q("1/1000"),
            &q("1/1000"),
            &mut Decider::default(),
        )
        .unwrap_err();
        assert_eq!(error.code, "numerical.invalid-trim");
    }
}
