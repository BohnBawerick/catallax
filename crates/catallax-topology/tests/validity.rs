//! Solids with tolerances that are easy to judge wrongly, both ways: good ones
//! that look broken, and broken ones that look good. Their volumes come from
//! formulas. An independent review of the first version made most of them.
use catallax_numbers::{Decider, Fact, FactKind, FactOrigin, MarkLog, Rational, Real};
use catallax_shapes::{
    BSplineCurve, ChartedCurve, ChartedSurface, Circle, Curve, ExtrudedSurface, Line, OffsetCurve,
    Plane, Point3, PointDef, Sphere, Surface, Torus, Vector3,
};
use catallax_shapes::{BSplineSurface, GeomKey, ParamKind};
use catallax_topology::{
    Body, BodyId, BodyKind, Coedge, Edge, Face, FaceId, Loop, Lump, Model, Sense, Shell, Tolerance,
    ToleranceCheck, Trace, TracePath, Vertex,
};
use std::f64::consts::{PI, TAU};

fn q(t: &str) -> Rational {
    Rational::parse(t).unwrap()
}
fn f(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap()
}
fn p(x: &str, y: &str, z: &str) -> Point3 {
    Point3::new(q(x).into(), q(y).into(), q(z).into())
}
fn pf(x: f64, y: f64, z: f64) -> Point3 {
    Point3::new(f(x).into(), f(y).into(), f(z).into())
}
fn v(x: &str, y: &str, z: &str) -> Vector3 {
    Vector3::new(q(x).into(), q(y).into(), q(z).into())
}
fn other(s: Sense) -> Sense {
    if s == Sense::Same {
        Sense::Reversed
    } else {
        Sense::Same
    }
}
fn solid(m: &mut Model, shells: Vec<Vec<FaceId>>) -> BodyId {
    let lumps = shells
        .into_iter()
        .map(|faces| {
            let shell = m.add_shell(Shell { faces });
            m.add_lump(Lump {
                shells: vec![shell],
            })
        })
        .collect();
    m.add_body(Body {
        kind: BodyKind::Solid,
        lumps,
        wires: Vec::new(),
        marks: MarkLog::new(),
    })
}
fn circle(c: Point3, n: Vector3, r2: &str, x: Vector3, dec: &mut Decider) -> Curve {
    Curve::Circle(Circle::new(c, n, q(r2).into(), x, dec).unwrap())
}
fn plane(o: Point3, n: Vector3, x: Vector3, dec: &mut Decider) -> Surface {
    Surface::Plane(Plane::new(o, n, x, dec).unwrap())
}
fn vertex(m: &mut Model, at: Point3, tol: Option<&str>) -> catallax_topology::VertexId {
    let point = m.geom_mut().add_point(PointDef::Explicit(at));
    m.add_vertex(Vertex {
        point,
        tolerance: tol.map(|t| Tolerance::new(q(t)).unwrap()),
    })
}
/// A closed edge on a circle, with one vertex.
fn rim(m: &mut Model, curve: Curve, at: Point3, tol: Option<&str>) -> catallax_topology::EdgeId {
    let start = vertex(m, at, tol);
    let curve = m.geom_mut().add_curve(curve);
    m.add_edge(Edge {
        curve,
        sense: Sense::Same,
        start: Some(start),
        end: Some(start),
        tolerance: None,
    })
}
fn face(
    m: &mut Model,
    s: Surface,
    sense: Sense,
    loops: &[(catallax_topology::EdgeId, Sense)],
) -> FaceId {
    let surface = m.geom_mut().add_surface(s);
    face_on(m, surface, sense, loops)
}
fn face_on(
    m: &mut Model,
    surface: catallax_shapes::SurfaceId,
    sense: Sense,
    loops: &[(catallax_topology::EdgeId, Sense)],
) -> FaceId {
    let loops = loops
        .iter()
        .map(|(edge, sense)| {
            let c = m.add_coedge(Coedge {
                edge: *edge,
                sense: *sense,
            });
            m.add_loop(Loop::Coedges(vec![c]))
        })
        .collect();
    m.add_face(Face {
        surface,
        sense,
        loops,
        tolerance: None,
    })
}
/// Records the incidences an exact entity needs, as a builder does.
fn declare(m: &mut Model, body: BodyId) {
    let mut facts = Vec::new();
    for face in m.faces_of_body(body) {
        let surface = m.face(face).surface;
        for l in m.face(face).loops.clone() {
            let Loop::Coedges(cs) = m.loop_(l).clone() else {
                continue;
            };
            for c in cs {
                let edge = m.edge(m.coedge(c).edge).clone();
                facts.push((GeomKey::Curve(edge.curve), GeomKey::Surface(surface)));
                for v in [edge.start, edge.end].into_iter().flatten() {
                    facts.push((
                        GeomKey::Point(m.vertex(v).point),
                        GeomKey::Curve(edge.curve),
                    ));
                }
            }
        }
    }
    for (a, b) in facts {
        m.geom_mut().record_fact(Fact {
            kind: FactKind::Incident,
            a,
            b,
            at: None,
            origin: FactOrigin::Construction("review"),
        });
    }
}
/// What came of a body: the volume and the area of each shell, and the check.
struct Found {
    shells: Vec<Option<[f64; 2]>>,
    check: ToleranceCheck,
    passed: bool,
}

fn judge(m: &mut Model, body: BodyId) -> Found {
    declare(m, body);
    let mut dec = Decider::default();
    let shells = m.shell_measures(body, &mut dec).unwrap();
    let check = m.check_tolerances(body, &mut dec).unwrap();
    Found {
        shells: shells
            .into_iter()
            .map(|shell| shell.map(|shell| [shell.volume, shell.area]))
            .collect(),
        check,
        passed: !m.passed_checks(body).is_empty(),
    }
}

impl Found {
    /// The body is sound, all of it was looked at, and it measures so.
    fn sound(&self, volume: f64, area: f64, what: &str) {
        assert!(
            self.check.passed() && self.passed,
            "{what}: {:?}",
            self.check
        );
        let sum = |k: usize| self.shells.iter().map(|s| s.unwrap()[k]).sum::<f64>();
        for (found, expected) in [(sum(0), volume), (sum(1), area)] {
            assert!(
                (found / expected - 1.0).abs() < 1e-6,
                "{what}: {found} for {expected}"
            );
        }
    }
    /// The body has a fault of this kind and is not recorded as good.
    fn faulty(&self, code: &str, what: &str) {
        let codes: Vec<_> = self.check.faults.iter().map(|fault| fault.code).collect();
        assert!(codes.contains(&code), "{what}: {:?}", self.check);
        assert!(!self.check.passed() && !self.passed, "{what}");
    }
}

/// A ball of radius 10 cut at x = 5, the larger part kept. The rim does not go
/// round the ball's axis (z).
#[test]
fn ball_with_a_side_flat() {
    for tol in [None, Some("0.000001")] {
        let mut dec = Decider::default();
        let mut m = Model::new();
        let c = circle(
            p("5", "0", "0"),
            v("1", "0", "0"),
            "75",
            v("0", "1", "0"),
            &mut dec,
        );
        let e = rim(&mut m, c, pf(5.0, 75f64.sqrt(), 0.0), tol);
        let ball = Surface::Sphere(
            Sphere::new(
                p("0", "0", "0"),
                q("10").into(),
                v("0", "0", "1"),
                v("1", "0", "0"),
                &mut dec,
            )
            .unwrap(),
        );
        let a = face(&mut m, ball, Sense::Same, &[(e, Sense::Reversed)]);
        let flat = plane(
            p("5", "0", "0"),
            v("1", "0", "0"),
            v("0", "1", "0"),
            &mut dec,
        );
        let b = face(&mut m, flat, Sense::Same, &[(e, Sense::Same)]);
        let body = solid(&mut m, vec![vec![a, b]]);
        let what = format!("ball with a flat, {tol:?}");
        judge(&mut m, body).sound(1125.0 * PI, 375.0 * PI, &what);
    }
}

/// A cylinder r 2 h 5 whose wall is a swept closed spline circle, rims on the
/// same spline, straight traces over the whole spline.
#[test]
fn a_wall_swept_from_a_closed_spline() {
    for tol in [None, Some("0.000001")] {
        let mut dec = Decider::default();
        let mut m = Model::new();
        let s = std::f64::consts::FRAC_1_SQRT_2;
        let ring = |z: f64, dec: &mut Decider| {
            let at = [
                [2.0, 0.0],
                [2.0, 2.0],
                [0.0, 2.0],
                [-2.0, 2.0],
                [-2.0, 0.0],
                [-2.0, -2.0],
                [0.0, -2.0],
                [2.0, -2.0],
                [2.0, 0.0],
            ];
            let knots = ["0", "0", "0", "1", "1", "2", "2", "3", "3", "4", "4", "4"]
                .map(q)
                .to_vec();
            BSplineCurve::new(
                2,
                knots,
                at.iter().map(|a| pf(a[0], a[1], z)).collect(),
                (0..9)
                    .map(|i| {
                        if i % 2 == 0 {
                            f(1.0).into()
                        } else {
                            f(s).into()
                        }
                    })
                    .collect(),
                dec,
            )
            .unwrap()
        };
        let base = ring(0.0, &mut dec);
        let sweep = ExtrudedSurface::new(Curve::BSpline(base), v("0", "0", "5"), &mut dec).unwrap();
        let wall = m
            .geom_mut()
            .add_surface(Surface::Charted(ChartedSurface::Extruded(sweep)));
        let mut faces = Vec::new();
        let mut rims = Vec::new();
        for (end, z) in [0.0, 5.0].into_iter().enumerate() {
            let at = vertex(&mut m, pf(2.0, 0.0, z), tol);
            let curve = m.geom_mut().add_curve(Curve::BSpline(ring(z, &mut dec)));
            let e = m.add_ranged_edge(
                Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(at),
                    end: Some(at),
                    tolerance: tol.map(|t| Tolerance::new(q(t)).unwrap()),
                },
                [q("0"), q("4")],
            );
            let (on, back) = (Sense::Same, Sense::Reversed);
            let [wall_way, flat_way] = if end == 0 { [on, back] } else { [back, on] };
            let v_ = end as f64;
            let c = m.add_traced_coedge(
                Coedge {
                    edge: e,
                    sense: wall_way,
                },
                Trace::new(TracePath::Straight(
                    [[f(0.0), f(v_)], [f(4.0), f(v_)]].into(),
                )),
            );
            rims.push(m.add_loop(Loop::Coedges(vec![c])));
            let flat = plane(
                pf(0.0, 0.0, z),
                v("0", "0", "1"),
                v("1", "0", "0"),
                &mut dec,
            );
            faces.push(face(&mut m, flat, flat_way, &[(e, flat_way)]));
        }
        faces.push(m.add_face(Face {
            surface: wall,
            sense: Sense::Same,
            loops: rims,
            tolerance: None,
        }));
        let body = solid(&mut m, vec![faces]);
        let what = format!("closed spline, {tol:?}");
        judge(&mut m, body).sound(20.0 * PI, 28.0 * PI, &what);
    }
}

/// The inside-out drum: a swept circle wall with exact rims, so the wall has no
/// traces, and tolerant vertices. Every face sense is turned over.
#[test]
fn an_inside_out_solid_that_cannot_be_measured() {
    for turned in [false, true] {
        let mut dec = Decider::default();
        let mut m = Model::new();
        let c = circle(
            p("0", "0", "0"),
            v("0", "0", "1"),
            "4",
            v("1", "0", "0"),
            &mut dec,
        );
        let sweep = ExtrudedSurface::new(c, v("0", "0", "5"), &mut dec).unwrap();
        let wall = m
            .geom_mut()
            .add_surface(Surface::Charted(ChartedSurface::Extruded(sweep)));
        let flip = |s: Sense| if turned { other(s) } else { s };
        let mut faces = Vec::new();
        let mut rims = Vec::new();
        for (end, z) in ["0", "5"].into_iter().enumerate() {
            let c = circle(
                p("0", "0", z),
                v("0", "0", "1"),
                "4",
                v("1", "0", "0"),
                &mut dec,
            );
            let e = rim(&mut m, c, p("2", "0", z), Some("0.000001"));
            let (on, back) = (Sense::Same, Sense::Reversed);
            let [wall_way, flat_way] = if end == 0 { [on, back] } else { [back, on] };
            rims.push((e, flip(wall_way)));
            let flat = plane(p("0", "0", z), v("0", "0", "1"), v("1", "0", "0"), &mut dec);
            faces.push(face(&mut m, flat, flip(flat_way), &[(e, flip(flat_way))]));
        }
        faces.push(face_on(&mut m, wall, flip(Sense::Same), &rims));
        let body = solid(&mut m, vec![faces]);
        let found = judge(&mut m, body);
        if turned {
            found.faulty("topology.inside-out", "turned over");
        } else {
            found.sound(20.0 * PI, 28.0 * PI, "exact rims");
        }
    }
}

/// A turned part with a round of radius 2 at the foot of a boss, and a small
/// second lump far from every real face, where the unused part of the round's
/// ring surface runs.
#[test]
fn a_round_at_the_foot_of_a_boss() {
    for turn in [3.0 * PI / 2.0, -PI / 2.0] {
        let at_phantom = [
            5.0 + 2.0 * (PI / 4.0).cos(),
            0.0,
            2.0 + 2.0 * (PI / 4.0).sin(),
        ];
        for (what, at) in [
            ("lump on the unused part of the ring surface", at_phantom),
            ("lump away from it", [6.9, 0.0, 4.6]),
        ] {
            let mut dec = Decider::default();
            let mut m = Model::new();
            let z = |h: &str, r: &str, r2: &str, m: &mut Model, dec: &mut Decider| {
                let c = circle(p("0", "0", h), v("0", "0", "1"), r2, v("1", "0", "0"), dec);
                let at = vertex(m, p(r, "0", h), Some("0.000001"));
                let curve = m.geom_mut().add_curve(c);
                m.add_ranged_edge(
                    Edge {
                        curve,
                        sense: Sense::Same,
                        start: Some(at),
                        end: Some(at),
                        tolerance: Some(Tolerance::new(q("0.000001")).unwrap()),
                    },
                    [q("0"), f(TAU)],
                )
            };
            let c1 = z("-2", "10", "100", &mut m, &mut dec);
            let c2 = z("0", "10", "100", &mut m, &mut dec);
            let c3 = z("0", "5", "25", &mut m, &mut dec);
            let c4 = z("2", "3", "9", &mut m, &mut dec);
            let c5 = z("6", "3", "9", &mut m, &mut dec);
            let (on, back) = (Sense::Same, Sense::Reversed);
            let cyl = |r2: &str| {
                Surface::Cylinder(catallax_shapes::Cylinder {
                    origin: p("0", "0", "0"),
                    axis: v("0", "0", "1"),
                    radius_sq: q(r2).into(),
                    ref_dir: v("1", "0", "0"),
                })
            };
            let flat = |h: &str, dec: &mut Decider| {
                plane(p("0", "0", h), v("0", "0", "1"), v("1", "0", "0"), dec)
            };
            let bottom = flat("-2", &mut dec);
            let annulus = flat("0", &mut dec);
            let top = flat("6", &mut dec);
            let ring = Surface::Torus(Torus {
                center: p("0", "0", "2"),
                axis: v("0", "0", "1"),
                major: q("5").into(),
                minor: q("2").into(),
                ref_dir: v("1", "0", "0"),
            });
            let mut faces = vec![
                face(&mut m, bottom, back, &[(c1, back)]),
                face(&mut m, cyl("100"), on, &[(c1, on), (c2, back)]),
                face(&mut m, annulus, on, &[(c2, on), (c3, back)]),
                // The round: its material is outside the tube.
                face(&mut m, ring, back, &[(c3, on), (c4, back)]),
                face(&mut m, cyl("9"), on, &[(c4, on), (c5, back)]),
                face(&mut m, top, on, &[(c5, on)]),
            ];
            // A small tetrahedron of its own, with tolerant corners.
            let d = 0.25;
            let pts = [
                at,
                [at[0] + d, at[1], at[2]],
                [at[0], at[1] + d, at[2]],
                [at[0], at[1], at[2] + d],
            ];
            let vs: Vec<_> = pts
                .iter()
                .map(|a| vertex(&mut m, pf(a[0], a[1], a[2]), Some("0.001")))
                .collect();
            let mut edges = std::collections::BTreeMap::new();
            for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                let dir = [
                    pts[b][0] - pts[a][0],
                    pts[b][1] - pts[a][1],
                    pts[b][2] - pts[a][2],
                ];
                let line = Curve::Line(Line {
                    origin: pf(pts[a][0], pts[a][1], pts[a][2]),
                    dir: Vector3::new(f(dir[0]).into(), f(dir[1]).into(), f(dir[2]).into()),
                });
                let curve = m.geom_mut().add_curve(line);
                edges.insert(
                    (a, b),
                    m.add_edge(Edge {
                        curve,
                        sense: Sense::Same,
                        start: Some(vs[a]),
                        end: Some(vs[b]),
                        tolerance: None,
                    }),
                );
            }
            let mut tet = Vec::new();
            for tri in [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]] {
                let [a, b, c] = tri.map(|i| pts[i]);
                let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let w = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                let n = [
                    u[1] * w[2] - u[2] * w[1],
                    u[2] * w[0] - u[0] * w[2],
                    u[0] * w[1] - u[1] * w[0],
                ];
                let x = Vector3::new(f(u[0]).into(), f(u[1]).into(), f(u[2]).into());
                let nv = Vector3::new(f(n[0]).into(), f(n[1]).into(), f(n[2]).into());
                let surface = Surface::Plane(Plane {
                    origin: pf(a[0], a[1], a[2]),
                    normal: nv,
                    ref_dir: x,
                });
                let coedges = (0..3)
                    .map(|k| {
                        let (i, j) = (tri[k], tri[(k + 1) % 3]);
                        let (edge, sense) = if i < j {
                            (edges[&(i, j)], on)
                        } else {
                            (edges[&(j, i)], back)
                        };
                        m.add_coedge(Coedge { edge, sense })
                    })
                    .collect();
                let lp = m.add_loop(Loop::Coedges(coedges));
                let surface = m.geom_mut().add_surface(surface);
                tet.push(m.add_face(Face {
                    surface,
                    sense: on,
                    loops: vec![lp],
                    tolerance: None,
                }));
            }
            // Every rim's copy on the cylinders and on the ring, straight in them.
            for (face_index, rows) in [(1usize, [-2.0, 0.0]), (3, [turn, PI]), (4, [2.0, 6.0])] {
                let loops = m.face(faces[face_index]).loops.clone();
                let surface = m.face(faces[face_index]).surface;
                let sense = m.face(faces[face_index]).sense;
                let traced = loops
                    .iter()
                    .zip(rows)
                    .map(|(l, at)| {
                        let Loop::Coedges(cs) = m.loop_(*l).clone() else {
                            panic!()
                        };
                        let use_ = m.coedge(cs[0]).clone();
                        let c = m.add_traced_coedge(
                            use_,
                            Trace::new(TracePath::Straight(
                                [[f(0.0), f(at)], [f(TAU), f(at)]].into(),
                            )),
                        );
                        m.add_loop(Loop::Coedges(vec![c]))
                    })
                    .collect();
                faces[face_index] = m.add_face(Face {
                    surface,
                    sense,
                    loops: traced,
                    tolerance: None,
                });
            }
            let body = solid(&mut m, vec![faces, tet]);
            let found = judge(&mut m, body);
            assert!(found.check.passed(), "{what} at {turn}: {:?}", found.check);
            // The disc, the round under its quarter circle, the boss, the lump.
            let part = PI * (200.0 + 50.0 - 10.0 * PI + 8.0 - 8.0 / 3.0 + 36.0);
            let volume = found.shells[0].unwrap()[0];
            assert!((volume / part - 1.0).abs() < 1e-6, "{volume} for {part}");
        }
    }
}

/// Two tetrahedra: the long edge of one passes through a small face of the other.
#[test]
fn a_long_edge_through_a_small_face() {
    let mut m = Model::new();
    let (on, back) = (Sense::Same, Sense::Reversed);
    let tet = |pts: [[f64; 3]; 4], m: &mut Model| -> Vec<FaceId> {
        let vs: Vec<_> = pts
            .iter()
            .map(|a| vertex(m, pf(a[0], a[1], a[2]), Some("0.001")))
            .collect();
        let mut edges = std::collections::BTreeMap::new();
        for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
            let dir = Vector3::new(
                f(pts[b][0] - pts[a][0]).into(),
                f(pts[b][1] - pts[a][1]).into(),
                f(pts[b][2] - pts[a][2]).into(),
            );
            let curve = m.geom_mut().add_curve(Curve::Line(Line {
                origin: pf(pts[a][0], pts[a][1], pts[a][2]),
                dir,
            }));
            edges.insert(
                (a, b),
                m.add_edge(Edge {
                    curve,
                    sense: on,
                    start: Some(vs[a]),
                    end: Some(vs[b]),
                    tolerance: Some(Tolerance::new(q("0.000001")).unwrap()),
                }),
            );
        }
        let det = {
            let e: Vec<[f64; 3]> = (1..4)
                .map(|i| [0, 1, 2].map(|k| pts[i][k] - pts[0][k]))
                .collect();
            e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1])
                - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
                + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0])
        };
        let tris = if det > 0.0 {
            [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        } else {
            [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]]
        };
        tris.into_iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|i| pts[i]);
                let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let w = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                let n = [
                    u[1] * w[2] - u[2] * w[1],
                    u[2] * w[0] - u[0] * w[2],
                    u[0] * w[1] - u[1] * w[0],
                ];
                let surface = Surface::Plane(Plane {
                    origin: pf(a[0], a[1], a[2]),
                    normal: Vector3::new(f(n[0]).into(), f(n[1]).into(), f(n[2]).into()),
                    ref_dir: Vector3::new(f(u[0]).into(), f(u[1]).into(), f(u[2]).into()),
                });
                let coedges = (0..3)
                    .map(|k| {
                        let (i, j) = (tri[k], tri[(k + 1) % 3]);
                        let (edge, sense) = if i < j {
                            (edges[&(i, j)], on)
                        } else {
                            (edges[&(j, i)], back)
                        };
                        m.add_coedge(Coedge { edge, sense })
                    })
                    .collect();
                let lp = m.add_loop(Loop::Coedges(coedges));
                let surface = m.geom_mut().add_surface(surface);
                m.add_face(Face {
                    surface,
                    sense: on,
                    loops: vec![lp],
                    tolerance: None,
                })
            })
            .collect()
    };
    // A plate-like tetrahedron, its big face in z = 0 and 1 mm wide near x = 3.
    let small = tet(
        [
            [2.5, -0.5, 0.0],
            [3.5, -0.5, 0.0],
            [3.0, 0.5, 0.0],
            [2.8, -0.2, -0.4],
        ],
        &mut m,
    );
    // A needle whose long edge goes through that face at (3, 0, 0).
    let needle = tet(
        [
            [-44.0, 0.0, -47.0],
            [56.0, 0.0, 53.0],
            [56.2, 0.0, 53.0],
            [56.0, 0.2, 53.0],
        ],
        &mut m,
    );
    let body = solid(&mut m, vec![small, needle]);
    judge(&mut m, body).faulty("topology.zones-touch", "a needle through a face");
}

/// One face without loops on a swept or plain open surface: no boundary at all.
#[test]
fn one_face_with_no_boundary() {
    let mut dec = Decider::default();
    let mut m = Model::new();
    let c = circle(
        p("0", "0", "0"),
        v("0", "0", "1"),
        "4",
        v("1", "0", "0"),
        &mut dec,
    );
    let sweep = ExtrudedSurface::new(c, v("0", "0", "1"), &mut dec).unwrap();
    let surface = m
        .geom_mut()
        .add_surface(Surface::Charted(ChartedSurface::Extruded(sweep)));
    let a = m.add_face(Face {
        surface,
        sense: Sense::Same,
        loops: Vec::new(),
        tolerance: None,
    });
    let body = solid(&mut m, vec![vec![a]]);
    let codes: Vec<_> = m.check(body).into_iter().map(|fault| fault.code).collect();
    assert!(codes.contains(&"topology.unbounded-face"), "{codes:?}");
}

#[test]
fn a_deadline_stays_on_a_curve() {
    let mut dec = Decider::default();
    let mut m = Model::new();
    let knots = ["0", "0", "1", "1"].map(q).to_vec();
    let spline = BSplineCurve::new(
        1,
        knots,
        vec![p("0", "0", "0"), p("1", "0", "0")],
        vec![q("1").into(), q("1").into()],
        &mut dec,
    )
    .unwrap();
    let id = m.geom_mut().add_curve(Curve::BSpline(spline));
    let mut late = Decider::default();
    late.set_deadline(Some(std::time::Instant::now()));
    std::thread::sleep(std::time::Duration::from_millis(5));
    let first = m
        .geom()
        .curve_form(id, &mut late)
        .map(|c| c.is_some())
        .map_err(|e| e.code);
    let second = m
        .geom()
        .curve_form(id, &mut Decider::default())
        .map(|c| c.is_some())
        .map_err(|e| e.code);
    let copy = m.clone();
    let third = copy
        .geom()
        .curve_form(id, &mut Decider::default())
        .map(|c| c.is_some())
        .map_err(|e| e.code);
    assert_eq!(first, Err("numbers.deadline"));
    assert_eq!((second, third), (Ok(true), Ok(true)));
}

#[test]
fn a_swept_offset_circle_is_called_a_strip() {
    let mut dec = Decider::default();
    let c = circle(
        p("0", "0", "0"),
        v("0", "0", "1"),
        "4",
        v("1", "0", "0"),
        &mut dec,
    );
    let off = Curve::Charted(ChartedCurve::Offset(
        OffsetCurve::new(c.clone(), v("0", "0", "1"), Real::from(q("1")), &mut dec).unwrap(),
    ));
    for (what, curve) in [("circle", c), ("offset circle", off)] {
        let s = Surface::Charted(ChartedSurface::Extruded(
            ExtrudedSurface::new(curve, v("0", "0", "1"), &mut dec).unwrap(),
        ));
        assert_eq!(s.domain(), [ParamKind::Periodic, ParamKind::Line], "{what}");
    }
}

/// The swept drum again, its copies or its corners far from its edges, and every
/// tolerance a millionth of a millimetre.
#[test]
fn copies_and_corners_far_from_the_edges() {
    for (what, lift, out) in [
        ("top copy 2.5 mm below its edge", 0.5, 0.0),
        ("corners 0.5 mm off their edges", 1.0, 0.5),
    ] {
        let mut dec = Decider::default();
        let mut m = Model::new();
        let c = circle(
            p("0", "0", "0"),
            v("0", "0", "1"),
            "4",
            v("1", "0", "0"),
            &mut dec,
        );
        let sweep = ExtrudedSurface::new(c, v("0", "0", "5"), &mut dec).unwrap();
        let wall = m
            .geom_mut()
            .add_surface(Surface::Charted(ChartedSurface::Extruded(sweep)));
        let mut faces = Vec::new();
        let mut rims = Vec::new();
        for (end, z) in [0.0, 5.0].into_iter().enumerate() {
            let at = vertex(&mut m, pf(2.0 + out, 0.0, z), Some("0.000001"));
            let c = Curve::Circle(
                Circle::new(
                    pf(0.0, 0.0, z),
                    v("0", "0", "1"),
                    q("4").into(),
                    v("1", "0", "0"),
                    &mut dec,
                )
                .unwrap(),
            );
            let curve = m.geom_mut().add_curve(c);
            let e = m.add_ranged_edge(
                Edge {
                    curve,
                    sense: Sense::Same,
                    start: Some(at),
                    end: Some(at),
                    tolerance: Some(Tolerance::new(q("0.000001")).unwrap()),
                },
                [q("0"), f(TAU)],
            );
            let (on, back) = (Sense::Same, Sense::Reversed);
            let [wall_way, flat_way] = if end == 0 { [on, back] } else { [back, on] };
            let h = if end == 0 { 0.0 } else { lift };
            let use_ = m.add_traced_coedge(
                Coedge {
                    edge: e,
                    sense: wall_way,
                },
                Trace::new(TracePath::Straight([[f(0.0), f(h)], [f(TAU), f(h)]].into())),
            );
            rims.push(m.add_loop(Loop::Coedges(vec![use_])));
            let flat = plane(
                pf(0.0, 0.0, z),
                v("0", "0", "1"),
                v("1", "0", "0"),
                &mut dec,
            );
            faces.push(face(&mut m, flat, flat_way, &[(e, flat_way)]));
        }
        faces.push(m.add_face(Face {
            surface: wall,
            sense: Sense::Same,
            loops: rims,
            tolerance: None,
        }));
        let body = solid(&mut m, vec![faces]);
        let code = if lift < 1.0 {
            "topology.copy-apart"
        } else {
            "topology.end-apart"
        };
        judge(&mut m, body).faulty(code, what);
    }
}

/// A block whose top is a flat spline patch over [0, 10] mm each way, and a
/// small separate tetrahedron 5 mm beside it, one of whose edges crosses the
/// level of the top. Nothing is near anything.
#[test]
fn a_part_beside_a_spline_face() {
    for (what, x, reach, spline) in [
        ("a tetrahedron well clear of the face", -5.0, -4.0, true),
        (
            "the same with one corner lifted and reaching over the face, 2 mm above it",
            -5.0,
            1.0,
            true,
        ),
        (
            "control: the first one beside a plane top",
            -5.0,
            -4.0,
            false,
        ),
        (
            "control: the second one beside a plane top",
            -5.0,
            1.0,
            false,
        ),
    ] {
        let mut dec = Decider::default();
        let mut m = Model::new();
        let (on, back) = (Sense::Same, Sense::Reversed);
        let tol = || Some(Tolerance::new(q("0.000001")).unwrap());
        let corners = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let pts: Vec<[f64; 3]> = [0.0, 10.0]
            .iter()
            .flat_map(|z| corners.iter().map(move |c| [c[0], c[1], *z]))
            .collect();
        let vs: Vec<_> = pts
            .iter()
            .map(|a| vertex(&mut m, pf(a[0], a[1], a[2]), Some("0.000001")))
            .collect();
        let mut edges = std::collections::BTreeMap::new();
        let loops_of = [
            [0, 3, 2, 1],
            [4, 5, 6, 7],
            [0, 1, 5, 4],
            [1, 2, 6, 5],
            [2, 3, 7, 6],
            [3, 0, 4, 7],
        ];
        for row in loops_of {
            for k in 0..4 {
                let (a, b) = (row[k], row[(k + 1) % 4]);
                let key = (a.min(b), a.max(b));
                edges.entry(key).or_insert_with(|| {
                    let (a, b) = key;
                    let dir = Vector3::new(
                        f(pts[b][0] - pts[a][0]).into(),
                        f(pts[b][1] - pts[a][1]).into(),
                        f(pts[b][2] - pts[a][2]).into(),
                    );
                    let curve = m.geom_mut().add_curve(Curve::Line(Line {
                        origin: pf(pts[a][0], pts[a][1], pts[a][2]),
                        dir,
                    }));
                    m.add_ranged_edge(
                        Edge {
                            curve,
                            sense: on,
                            start: Some(vs[a]),
                            end: Some(vs[b]),
                            tolerance: tol(),
                        },
                        [q("0"), q("1")],
                    )
                });
            }
        }
        let knots = || ["0", "0", "1", "1"].map(q).to_vec();
        let net = BSplineSurface::new(
            [1, 1],
            [knots(), knots()],
            [2, 2],
            vec![
                pf(0.0, 0.0, 10.0),
                pf(0.0, 10.0, 10.0),
                pf(10.0, 0.0, 10.0),
                pf(10.0, 10.0, 10.0),
            ],
            (0..4).map(|_| q("1").into()).collect(),
            &mut dec,
        )
        .unwrap();
        let mut faces = Vec::new();
        for (index, row) in loops_of.into_iter().enumerate() {
            let coedges = (0..4)
                .map(|k| {
                    let (a, b) = (row[k], row[(k + 1) % 4]);
                    let edge = edges[&(a.min(b), a.max(b))];
                    let use_ = Coedge {
                        edge,
                        sense: if a < b { on } else { back },
                    };
                    if index == 1 && spline {
                        let uv = |i: usize| [f(pts[i][0] / 10.0), f(pts[i][1] / 10.0)];
                        m.add_traced_coedge(
                            use_,
                            Trace::new(TracePath::Straight([uv(a.min(b)), uv(a.max(b))].into())),
                        )
                    } else {
                        m.add_coedge(use_)
                    }
                })
                .collect();
            let lp = m.add_loop(Loop::Coedges(coedges));
            let surface = if index == 1 && spline {
                Surface::Charted(ChartedSurface::Spline(std::sync::Arc::new(net.clone())))
            } else {
                let [a, b, c] = [pts[row[0]], pts[row[1]], pts[row[2]]];
                let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let w = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                let n = [
                    u[1] * w[2] - u[2] * w[1],
                    u[2] * w[0] - u[0] * w[2],
                    u[0] * w[1] - u[1] * w[0],
                ];
                Surface::Plane(Plane {
                    origin: pf(a[0], a[1], a[2]),
                    normal: Vector3::new(f(n[0]).into(), f(n[1]).into(), f(n[2]).into()),
                    ref_dir: Vector3::new(f(u[0]).into(), f(u[1]).into(), f(u[2]).into()),
                })
            };
            let surface = m.geom_mut().add_surface(surface);
            faces.push(m.add_face(Face {
                surface,
                sense: on,
                loops: vec![lp],
                tolerance: None,
            }));
        }
        let t = [
            [x, 5.0, 9.0],
            [reach, 5.0, 12.0],
            [x, 6.0, 9.0],
            [x, 5.0, 12.0],
        ];
        let tv: Vec<_> = t
            .iter()
            .map(|a| vertex(&mut m, pf(a[0], a[1], a[2]), Some("0.001")))
            .collect();
        let mut te = std::collections::BTreeMap::new();
        for (a, b) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
            let dir = Vector3::new(
                f(t[b][0] - t[a][0]).into(),
                f(t[b][1] - t[a][1]).into(),
                f(t[b][2] - t[a][2]).into(),
            );
            let curve = m.geom_mut().add_curve(Curve::Line(Line {
                origin: pf(t[a][0], t[a][1], t[a][2]),
                dir,
            }));
            te.insert(
                (a, b),
                m.add_edge(Edge {
                    curve,
                    sense: on,
                    start: Some(tv[a]),
                    end: Some(tv[b]),
                    tolerance: tol(),
                }),
            );
        }
        let det = {
            let e: Vec<[f64; 3]> = (1..4)
                .map(|i| [0, 1, 2].map(|k| t[i][k] - t[0][k]))
                .collect();
            e[0][0] * (e[1][1] * e[2][2] - e[1][2] * e[2][1])
                - e[0][1] * (e[1][0] * e[2][2] - e[1][2] * e[2][0])
                + e[0][2] * (e[1][0] * e[2][1] - e[1][1] * e[2][0])
        };
        let tris = if det > 0.0 {
            [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]
        } else {
            [[0, 1, 2], [0, 3, 1], [0, 2, 3], [1, 3, 2]]
        };
        let tet: Vec<FaceId> = tris
            .into_iter()
            .map(|tri| {
                let [a, b, c] = tri.map(|i| t[i]);
                let u = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
                let w = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
                let n = [
                    u[1] * w[2] - u[2] * w[1],
                    u[2] * w[0] - u[0] * w[2],
                    u[0] * w[1] - u[1] * w[0],
                ];
                let surface = Surface::Plane(Plane {
                    origin: pf(a[0], a[1], a[2]),
                    normal: Vector3::new(f(n[0]).into(), f(n[1]).into(), f(n[2]).into()),
                    ref_dir: Vector3::new(f(u[0]).into(), f(u[1]).into(), f(u[2]).into()),
                });
                let coedges = (0..3)
                    .map(|k| {
                        let (i, j) = (tri[k], tri[(k + 1) % 3]);
                        let (edge, sense) = if i < j {
                            (te[&(i, j)], on)
                        } else {
                            (te[&(j, i)], back)
                        };
                        m.add_coedge(Coedge { edge, sense })
                    })
                    .collect();
                let lp = m.add_loop(Loop::Coedges(coedges));
                let surface = m.geom_mut().add_surface(surface);
                m.add_face(Face {
                    surface,
                    sense: on,
                    loops: vec![lp],
                    tolerance: None,
                })
            })
            .collect();
        let body = solid(&mut m, vec![faces, tet]);
        let found = judge(&mut m, body);
        assert!(found.check.passed(), "{what}: {:?}", found.check);
        let volume = found.shells[0].unwrap()[0];
        assert!((volume - 1000.0).abs() < 1e-6, "{what}: {volume}");
    }
}
