//! Shells told apart where a face closes at a pole: a dome whose chart draws its
//! top as a line, along which its boundary runs with no edge.
#![allow(clippy::too_many_arguments)]
#[path = "common/parts.rs"]
mod parts;
use catallax_numbers::{Decider, Rational, Refusal, with_operation_budget};
use catallax_shapes::{
    BSplineCurve, Curve, Line, Plane, Point3, RPoint3, RVector3, SplineRevolution, SplineSupport,
    Surface, Vector3, turn, turn_knots,
};
use catallax_topology::{BodyKind, Sense, Shells, numerical::FittedBody};
use parts::{PartEdge, PartFace, PartUse, PartVertex, Parts as Def, within};

fn q(n: i64, d: i64) -> Rational {
    Rational::from_ratio(n, d).unwrap()
}
fn pt(p: &[Rational; 3]) -> Point3 {
    Point3::new(
        p[0].clone().into(),
        p[1].clone().into(),
        p[2].clone().into(),
    )
}
fn vc(p: &[Rational; 3]) -> Vector3 {
    Vector3::new(
        p[0].clone().into(),
        p[1].clone().into(),
        p[2].clone().into(),
    )
}

fn vertex(d: &mut Def, p: [Rational; 3]) -> usize {
    if let Some(i) = d.vertices.iter().position(|v| v.position == p) {
        return i;
    }
    d.vertices.push(PartVertex {
        key: format!("v{}", d.vertices.len()),
        position: p,
    });
    d.vertices.len() - 1
}
fn edge(d: &mut Def, key: String, curve: Curve, v: [usize; 2], t: [Rational; 2]) -> usize {
    d.edges.push(PartEdge {
        key,
        curve,
        vertices: v,
        parameters: t,
    });
    d.edges.len() - 1
}
fn trim(edge: usize, forward: bool, a: [Rational; 2], b: [Rational; 2]) -> PartUse {
    let sense = if forward {
        Sense::Same
    } else {
        Sense::Reversed
    };
    PartUse::new(edge, sense, [a, b])
}

/// A box [lo, lo+side]; normals out of it (solid) or into it (hollow).
fn cube(d: &mut Def, name: &str, lo: [Rational; 3], side: Rational, hollow: bool) {
    let hi: [Rational; 3] = std::array::from_fn(|k| &lo[k] + &side);
    let corner = |m: [usize; 3]| -> [Rational; 3] {
        std::array::from_fn(|k| {
            if m[k] == 1 {
                hi[k].clone()
            } else {
                lo[k].clone()
            }
        })
    };
    let mut made: Vec<([usize; 2], usize)> = Vec::new();
    // +z first, its ring starting at the far corner.
    for (axis, at) in [(2, 1), (0, 1), (1, 1), (2, 0), (0, 0), (1, 0)] {
        let (a1, a2) = ((axis + 1) % 3, (axis + 2) % 3);
        // counter-clockwise about +axis
        let mut ring: Vec<[usize; 3]> = [(1, 1), (0, 1), (0, 0), (1, 0)]
            .iter()
            .map(|&(x, y)| {
                let mut m = [0; 3];
                m[axis] = at;
                m[a1] = x;
                m[a2] = y;
                m
            })
            .collect();
        let normal_positive = (at == 1) != hollow;
        if !normal_positive {
            ring = vec![ring[0], ring[3], ring[2], ring[1]];
        }
        let origin = corner({
            let mut m = [0; 3];
            m[axis] = at;
            m
        });
        let mut normal = [q(0, 1), q(0, 1), q(0, 1)];
        normal[axis] = if normal_positive { q(1, 1) } else { q(-1, 1) };
        let mut reference = [q(0, 1), q(0, 1), q(0, 1)];
        reference[a1] = q(1, 1);
        // v axis = normal x reference
        let vsign = if normal_positive { q(1, 1) } else { q(-1, 1) };
        let uv = |p: &[Rational; 3]| [&p[a1] - &origin[a1], &(&p[a2] - &origin[a2]) * &vsign];
        let mut trims = Vec::new();
        for i in 0..4 {
            let (p, r) = (corner(ring[i]), corner(ring[(i + 1) % 4]));
            let (pi, ri) = (vertex(d, p.clone()), vertex(d, r.clone()));
            let key = [pi.min(ri), pi.max(ri)];
            let e = match made.iter().find(|(k, _)| *k == key) {
                Some((_, e)) => *e,
                None => {
                    let dir: [Rational; 3] = std::array::from_fn(|k| &r[k] - &p[k]);
                    let n = d.edges.len();
                    let e = edge(
                        d,
                        format!("{name}e{n}"),
                        Curve::Line(Line {
                            origin: pt(&p),
                            dir: vc(&dir),
                        }),
                        [pi, ri],
                        [q(0, 1), q(1, 1)],
                    );
                    made.push((key, e));
                    e
                }
            };
            let forward = d.edges[e].vertices[0] == pi;
            trims.push(trim(e, forward, uv(&p), uv(&r)));
        }
        d.faces.push(PartFace {
            key: format!("{name}f{axis}{at}"),
            surface: Surface::Plane(Plane {
                origin: pt(&origin),
                normal: vc(&normal),
                ref_dir: vc(&reference),
            }),
            sense: Sense::Same,
            loops: vec![trims],
        });
    }
}

/// A dome about z: radius r at the rim, pole at height r above centre c.
fn dome(d: &mut Def, c: [Rational; 3], r: Rational, hollow: bool, dec: &mut Decider) {
    let zero = || q(0, 1);
    let surface = SplineRevolution::new(
        2,
        vec![zero(), zero(), zero(), q(1, 1), q(1, 1), q(1, 1)],
        vec![
            [r.clone(), zero()],
            [r.clone(), r.clone()],
            [zero(), r.clone()],
        ],
        RPoint3::new(c[0].clone(), c[1].clone(), c[2].clone()),
        RVector3::new(zero(), zero(), q(1, 1)),
        RVector3::new(q(1, 1), zero(), zero()),
        dec,
    )
    .unwrap();
    let turn = turn();
    let around: Vec<[Rational; 3]> = turn
        .iter()
        .map(|([a, b], _)| [&c[0] + &(&r * a), &c[1] + &(&r * b), c[2].clone()])
        .collect();
    let rim = BSplineCurve::new(
        2,
        turn_knots(),
        around.iter().map(pt).collect(),
        turn.iter().map(|(_, w)| w.clone().into()).collect(),
        dec,
    )
    .unwrap();
    let pole = [c[0].clone(), c[1].clone(), &c[2] + &r];
    let meridian = [
        around[0].clone(),
        [&c[0] + &r, c[1].clone(), &c[2] + &r],
        pole.clone(),
    ];
    let seam_curve = BSplineCurve::new(
        2,
        vec![zero(), zero(), zero(), q(1, 1), q(1, 1), q(1, 1)],
        meridian.iter().map(pt).collect(),
        vec![q(1, 1).into(); 3],
        dec,
    )
    .unwrap();
    let v: Vec<usize> = (0..4).map(|k| vertex(d, around[2 * k].clone())).collect();
    let n = vertex(d, pole);
    let quarters: Vec<usize> = (0..4)
        .map(|k| {
            edge(
                d,
                format!("rim{k}"),
                Curve::BSpline(rim.clone()),
                [v[k], v[(k + 1) % 4]],
                [q(k as i64, 4), q(k as i64 + 1, 4)],
            )
        })
        .collect();
    let seam = edge(
        d,
        "seam".into(),
        Curve::BSpline(seam_curve),
        [v[0], n],
        [zero(), q(1, 1)],
    );
    let uv = |a: i64, b: i64| [q(a, 4), q(b, 4)];
    let (loops, sense) = if hollow {
        let mut l = vec![
            trim(seam, true, uv(0, 0), uv(4, 0)),
            trim(seam, false, uv(4, 4), uv(0, 4)),
        ];
        for k in (0..4).rev() {
            l.push(trim(
                quarters[k],
                false,
                uv(0, k as i64 + 1),
                uv(0, k as i64),
            ));
        }
        (l, Sense::Same)
    } else {
        let mut l: Vec<_> = (0..4)
            .map(|k| trim(quarters[k], true, uv(0, k as i64), uv(0, k as i64 + 1)))
            .collect();
        l.push(trim(seam, true, uv(0, 4), uv(4, 4)));
        l.push(trim(seam, false, uv(4, 0), uv(0, 0)));
        (l, Sense::Reversed)
    };
    d.faces.push(PartFace {
        key: "dome".into(),
        surface: Surface::BSpline(SplineSupport::SplineRevolution(surface)),
        sense,
        loops: vec![loops],
    });
    // The flat bottom: normal -z for a solid dome, +z (into the void) for a hollow.
    let normal = [zero(), zero(), if hollow { q(1, 1) } else { q(-1, 1) }];
    let vsign = if hollow { q(1, 1) } else { q(-1, 1) };
    let on = |i: usize| {
        [
            &around[2 * (i % 4)][0] - &c[0],
            &(&around[2 * (i % 4)][1] - &c[1]) * &vsign,
        ]
    };
    let l: Vec<_> = if hollow {
        (0..4)
            .map(|k| trim(quarters[k], true, on(k), on(k + 1)))
            .collect()
    } else {
        (0..4)
            .rev()
            .map(|k| trim(quarters[k], false, on(k + 1), on(k)))
            .collect()
    };
    d.faces.push(PartFace {
        key: "bottom".into(),
        surface: Surface::Plane(Plane {
            origin: pt(&c),
            normal: vc(&normal),
            ref_dir: vc(&[q(1, 1), zero(), zero()]),
        }),
        sense: Sense::Same,
        loops: vec![l],
    });
}

/// The dome's point at meridian parameter u, angle parameter v, relative to its centre.
fn on_dome(r: f64, u: f64, v: f64) -> [f64; 3] {
    let turn = turn();
    let k = ((v * 4.0).floor() as usize).min(3);
    let t = v * 4.0 - k as f64;
    let b = [(1.0 - t) * (1.0 - t), 2.0 * t * (1.0 - t), t * t];
    let (mut x, mut y, mut w) = (0.0, 0.0, 0.0);
    for i in 0..3 {
        let ([a, bb], wi) = &turn[2 * k + i];
        let wi = wi.to_f64_nearest();
        x += b[i] * wi * a.to_f64_nearest();
        y += b[i] * wi * bb.to_f64_nearest();
        w += b[i] * wi;
    }
    let (x, y) = (x / w, y / w);
    let radius = r * (1.0 - u * u);
    [radius * x, radius * y, r * (2.0 * u - u * u)]
}
fn thousandths(x: f64) -> Rational {
    q((x * 1000.0).round() as i64, 1000)
}

/// A small box centred `out` from the dome's wall, at (u, v) on the dome.
fn beside(d: &mut Def, [u, v]: [f64; 2], out: f64, hollow: bool) {
    let p = on_dome(10., u, v);
    let dir = [p[0], p[1], p[2] - 3.];
    let length = dir.iter().map(|x| x * x).sum::<f64>().sqrt();
    let centre = [20., 20., 10.];
    let low = std::array::from_fn(|k| thousandths(centre[k] + p[k] + out * dir[k] / length - 0.5));
    cube(d, "c", low, thousandths(1.), hollow);
}

/// The body, with how many faces each shell of each of its pieces has.
fn built(
    make: impl FnOnce(&mut Def, &mut Decider),
) -> Result<(FittedBody, Vec<Vec<usize>>), Refusal> {
    let mut parts = Def::default();
    let dec = &mut Decider::default();
    make(&mut parts, dec);
    with_operation_budget(200_000_000, || {
        let edit = parts.laid(false)?;
        let shells: Shells = edit.solid_shells(dec)?;
        let pieces = shells
            .iter()
            .map(|lump| lump.iter().map(Vec::len).collect())
            .collect();
        let solid = FittedBody::measured(edit, BodyKind::Solid, &shells, within("0.001"), dec)?;
        Ok((solid, pieces))
    })
    .0
}

fn in_box(d: &mut Def, dec: &mut Decider) {
    let i = |a: i64| q(a, 1);
    cube(d, "box", [i(0), i(0), i(0)], i(40), false);
    dome(d, [i(20), i(20), i(10)], i(10), true, dec);
}
fn alone(d: &mut Def, dec: &mut Decider) {
    let i = |a: i64| q(a, 1);
    dome(d, [i(20), i(20), i(10)], i(10), false, dec);
}

#[test]
fn a_dome_keeps_the_whole_of_its_face_to_its_pole() {
    type Base = fn(&mut Def, &mut Decider);
    type Pieces = Option<&'static [&'static [usize]]>;
    // The base, how far out of the dome's wall the box is, whether it is a
    // hollow, and the pieces that makes. None where the box crosses the wall, or is a
    // hollow outside the material or material in it.
    let cases: [(Base, f64, bool, Pieces); 6] = [
        (in_box, 0., true, None),
        (in_box, -1.5, true, None),
        (in_box, -1.5, false, Some(&[&[6, 2], &[6]])),
        (alone, 0., true, None),
        (alone, -1.5, true, Some(&[&[2, 6]])),
        (alone, 1.5, true, None),
    ];
    for u in [0.2, 0.5, 0.6, 0.85] {
        for v in [0.1, 0.3, 0.55, 0.8] {
            for (index, (base, out, hollow, expected)) in cases.iter().enumerate() {
                let found = built(|d, dec| {
                    base(d, dec);
                    beside(d, [u, v], *out, *hollow);
                });
                let expected = expected.map(|pieces| -> Vec<Vec<usize>> {
                    pieces.iter().map(|piece| piece.to_vec()).collect()
                });
                match (found, expected) {
                    (Ok((_, found)), Some(expected)) => assert_eq!(found, expected),
                    (Err(refusal), None) => assert!(
                        ["topology.faces-cross", "numerical.shell-nesting"].contains(&refusal.code),
                        "case {index} at {u}, {v}: {refusal:?}"
                    ),
                    (found, expected) => {
                        panic!("case {index} at {u}, {v}: {found:?} for {expected:?}")
                    }
                }
            }
        }
    }
}
