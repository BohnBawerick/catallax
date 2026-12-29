//! A solid whose entities have tolerances: what each edge has beside its curve,
//! the rules such a solid obeys, and its volume by its own faces.

use catallax_numbers::{Decider, MarkLog, Rational, Real, transfer};
use catallax_shapes::binary64::CurveForm;
use catallax_shapes::{
    BSplineCurve, ChartedSurface, Circle, Curve, ExtrudedSurface, Isometry, Plane, Point3,
    PointDef, Pose, RPoint3, RVector3, RevolvedSurface, Surface, TorusInside, Vector3,
};
use catallax_topology::{
    Body, BodyCheck, BodyId, BodyKind, Coedge, Edge, Face, Loop, Lump, Model, Sense, Shell,
    Tolerance, ToleranceBasis, Trace, TracePath, Vertex, block, cone, cylinder, sphere, torus,
    transformed_body,
};
use std::f64::consts::{PI, TAU};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}
fn f(x: f64) -> Rational {
    Rational::from_f64_exact(x).unwrap()
}
fn p(x: &str, y: &str, z: &str) -> Point3 {
    Point3::new(q(x).into(), q(y).into(), q(z).into())
}
fn v(x: &str, y: &str, z: &str) -> Vector3 {
    Vector3::new(q(x).into(), q(y).into(), q(z).into())
}
fn tilted() -> Isometry {
    let turn = Isometry::reflection(
        &RPoint3::new(q("3"), q("-1"), q("2")),
        &RVector3::new(q("1"), q("2"), q("3")),
    );
    let back = Isometry::reflection(
        &RPoint3::new(q("0"), q("5"), q("1")),
        &RVector3::new(q("-2"), q("1"), q("1")),
    );
    turn.unwrap().then(&back.unwrap())
}

/// The volume and the area of the one shell of a body.
fn measure(m: &Model, body: BodyId) -> [f64; 2] {
    let shells = m.shell_measures(body, &mut Decider::default()).unwrap();
    let [Some(shell)] = shells[..] else {
        panic!("one measured shell: {shells:?}")
    };
    [shell.volume, shell.area]
}
fn agree(found: [f64; 2], volume: f64, area: f64, what: &str) {
    assert!(
        (found[0] / volume - 1.0).abs() < 1e-7,
        "{what}: volume {} for {volume}",
        found[0]
    );
    assert!(
        (found[1] / area - 1.0).abs() < 1e-7,
        "{what}: area {} for {area}",
        found[1]
    );
}

#[test]
fn a_shell_measures_itself_without_a_trace_or_a_seam() {
    let mut m = Model::new();
    let at = Pose::identity();
    let slant = 5.0f64;
    let bodies = [
        (
            block(&mut m, [q("2"), q("3"), q("5")], &at).unwrap(),
            30.0,
            62.0,
            "block",
        ),
        (
            cylinder(&mut m, q("2"), q("5"), &at).unwrap(),
            20.0 * PI,
            28.0 * PI,
            "cylinder",
        ),
        (
            sphere(&mut m, q("2"), &at).unwrap(),
            32.0 * PI / 3.0,
            16.0 * PI,
            "ball",
        ),
        (
            torus(&mut m, q("5"), q("2"), &at).unwrap(),
            40.0 * PI * PI,
            40.0 * PI * PI,
            "ring",
        ),
        (
            cone(&mut m, q("3"), q("0"), q("4"), &at).unwrap(),
            12.0 * PI,
            9.0 * PI + 3.0 * slant * PI,
            "cone",
        ),
    ];
    for (body, volume, area, what) in bodies {
        agree(measure(&m, body), volume, area, what);
        for map in [
            tilted(),
            Isometry::reflection(&RPoint3::origin(), &RVector3::new(q("1"), q("2"), q("2")))
                .unwrap(),
        ] {
            let moved = transformed_body(&mut m, body, &map, Clone::clone);
            agree(measure(&m, moved), volume, area, what);
        }
    }
}

#[test]
fn a_ring_in_two_bands_is_measured_on_the_right_turn() {
    // Cut at its widest and its narrowest circle. The lower band runs from
    // half a turn of the tube to a whole one, and its outer rim is placed at
    // the start of the turn.
    let mut dec = Decider::default();
    let mut m = Model::new();
    let whole = torus(&mut m, q("5"), q("2"), &Pose::identity()).unwrap();
    let surface = m.face(m.faces_of_body(whole)[0]).surface;
    let rims = ["49", "9"].map(|square| {
        let circle = Circle::new(
            p("0", "0", "0"),
            v("0", "0", "1"),
            q(square).into(),
            v("1", "0", "0"),
            &mut dec,
        );
        let curve = m.geom_mut().add_curve(Curve::Circle(circle.unwrap()));
        m.add_edge(Edge {
            curve,
            sense: Sense::Same,
            start: None,
            end: None,
            tolerance: None,
        })
    });
    let faces = [Sense::Same, Sense::Reversed].map(|way| {
        let loops = [(rims[0], way), (rims[1], other(way))].map(|(edge, sense)| {
            let use_ = m.add_coedge(Coedge { edge, sense });
            m.add_loop(Loop::Coedges(vec![use_]))
        });
        m.add_face(Face {
            surface,
            sense: Sense::Same,
            loops: loops.to_vec(),
            tolerance: None,
        })
    });
    let ring = solid(&mut m, faces.to_vec());
    agree(
        measure(&m, ring),
        40.0 * PI * PI,
        40.0 * PI * PI,
        "ring in bands",
    );
}

/// A solid between two flats at heights 0 and `h` with a wall on a surface
/// known by its parameters. Its two rims are circles, whose copies on the wall
/// are straight in its parameters.
struct Drum {
    wall: ChartedSurface,
    radii: [&'static str; 2],
    h: &'static str,
    /// The wall's place at angle zero and at a whole turn of each rim.
    rims: [[[f64; 2]; 2]; 2],
    /// Whether the wall's own normal looks out.
    out: bool,
}

fn drum(m: &mut Model, drum: &Drum, tolerance: &Tolerance, dec: &mut Decider) -> BodyId {
    let wall = m
        .geom_mut()
        .add_surface(Surface::Charted(drum.wall.clone()));
    let mut faces = Vec::new();
    let mut rims = Vec::new();
    for (end, z) in ["0", drum.h].into_iter().enumerate() {
        let radius = q(drum.radii[end]);
        let point = Point3::new(radius.clone().into(), Real::zero(), q(z).into());
        let point = m.geom_mut().add_point(PointDef::Explicit(point));
        let vertex = m.add_vertex(Vertex {
            point,
            tolerance: Some(tolerance.clone()),
        });
        let circle = Circle::new(
            p("0", "0", z),
            v("0", "0", "1"),
            (&radius * &radius).into(),
            v("1", "0", "0"),
            dec,
        );
        let curve = m.geom_mut().add_curve(Curve::Circle(circle.unwrap()));
        let edge = Edge {
            curve,
            sense: Sense::Same,
            start: Some(vertex),
            end: Some(vertex),
            tolerance: Some(tolerance.clone()),
        };
        let edge = m.add_ranged_edge(edge, [q("0"), f(TAU)]);
        // Seen from outside, the bottom rim runs on round the wall and the top
        // one back; each flat has it the other way.
        let (on, back) = (Sense::Same, Sense::Reversed);
        let [wall_way, flat_way] = if end == 0 { [on, back] } else { [back, on] };
        let trace = Trace::new(TracePath::Straight(
            drum.rims[end].map(|uv| uv.map(f)).into(),
        ));
        let use_ = m.add_traced_coedge(
            Coedge {
                edge,
                sense: wall_way,
            },
            trace,
        );
        rims.push(m.add_loop(Loop::Coedges(vec![use_])));
        let plane = Plane::new(p("0", "0", z), v("0", "0", "1"), v("1", "0", "0"), dec).unwrap();
        let surface = m.geom_mut().add_surface(Surface::Plane(plane));
        let use_ = m.add_coedge(Coedge {
            edge,
            sense: flat_way,
        });
        let ring = m.add_loop(Loop::Coedges(vec![use_]));
        faces.push(m.add_face(Face {
            surface,
            sense: flat_way,
            loops: vec![ring],
            tolerance: None,
        }));
    }
    faces.push(m.add_face(Face {
        surface: wall,
        sense: if drum.out {
            Sense::Same
        } else {
            Sense::Reversed
        },
        loops: rims,
        tolerance: None,
    }));
    solid(m, faces)
}

fn solid(m: &mut Model, faces: Vec<catallax_topology::FaceId>) -> BodyId {
    let shell = m.add_shell(Shell { faces });
    let lump = m.add_lump(Lump {
        shells: vec![shell],
    });
    m.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    })
}

fn segment(from: Point3, to: Point3, dec: &mut Decider) -> Curve {
    let one = || Real::from(q("1"));
    let knots = ["0", "0", "1", "1"].map(q).to_vec();
    Curve::BSpline(BSplineCurve::new(1, knots, vec![from, to], vec![one(), one()], dec).unwrap())
}

/// A cylinder as a swept circle, a cone's middle as a turned line, and a wall
/// that swells, turned from a spline.
fn drums(dec: &mut Decider) -> Vec<(Drum, f64, f64)> {
    let circle = Circle::new(
        p("0", "0", "0"),
        v("0", "0", "1"),
        q("4").into(),
        v("1", "0", "0"),
        dec,
    );
    let swept = ExtrudedSurface::new(Curve::Circle(circle.unwrap()), v("0", "0", "2"), dec);
    let line = segment(p("3", "0", "0"), p("1", "0", "4"), dec);
    let turned = RevolvedSurface::new(line, p("0", "0", "0"), v("0", "0", "1"), dec);
    // r = 1 + 4 s (1 - s) at height 2 s.
    let bow = BSplineCurve::new(
        2,
        ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
        vec![p("1", "0", "0"), p("3", "0", "1"), p("1", "0", "2")],
        vec![q("1").into(), q("1").into(), q("1").into()],
        dec,
    );
    let bowed = RevolvedSurface::new(
        Curve::BSpline(bow.unwrap()),
        p("0", "0", "0"),
        v("0", "0", "1"),
        dec,
    );
    // The area of the bowed wall, by a fine sum of its own.
    let bowed_area: f64 = (0..200_000)
        .map(|k| {
            let s = (f64::from(k) + 0.5) / 200_000.0;
            let (r, slope) = (1.0 + 4.0 * s * (1.0 - s), 4.0 - 8.0 * s);
            TAU * r * slope.hypot(2.0) / 200_000.0
        })
        .sum();
    vec![
        (
            Drum {
                wall: ChartedSurface::Extruded(swept.unwrap()),
                radii: ["2", "2"],
                h: "5",
                rims: [[[0.0, 0.0], [TAU, 0.0]], [[0.0, 2.5], [TAU, 2.5]]],
                out: true,
            },
            20.0 * PI,
            28.0 * PI,
        ),
        (
            Drum {
                wall: ChartedSurface::Revolved(turned.unwrap()),
                radii: ["3", "1"],
                h: "4",
                rims: [[[0.0, 0.0], [TAU, 0.0]], [[0.0, 1.0], [TAU, 1.0]]],
                out: true,
            },
            PI * 4.0 / 3.0 * 13.0,
            PI * (10.0 + 4.0 * 20.0f64.sqrt()),
        ),
        (
            Drum {
                wall: ChartedSurface::Revolved(bowed.unwrap()),
                radii: ["1", "1"],
                h: "2",
                rims: [[[0.0, 0.0], [TAU, 0.0]], [[0.0, 1.0], [TAU, 1.0]]],
                out: true,
            },
            // 2 pi times the integral of (1 + 4 s (1 - s))^2.
            TAU * (1.0 + 8.0 / 6.0 + 16.0 / 30.0),
            TAU + bowed_area,
        ),
    ]
}

#[test]
fn a_solid_on_given_surfaces_is_valid_and_measured_wherever_it_is() {
    let mut dec = Decider::default();
    let tight = Tolerance::measured(q("0.000001"), 17).unwrap();
    for (index, (shape, volume, area)) in drums(&mut dec).into_iter().enumerate() {
        let what = format!("drum {index}");
        let mut m = Model::new();
        let body = drum(&mut m, &shape, &tight, &mut dec);
        assert_eq!(
            m.check_tolerances(body, &mut dec).unwrap().faults,
            vec![],
            "{what}"
        );
        assert_eq!(m.passed_checks(body), [BodyCheck::Tolerances]);
        agree(measure(&m, body), volume, area, &what);
        // The copies are the edges, as closely as binary64 has them.
        for edge in m.edges_of_body(body) {
            let (gap, places) = m.measured_edge_gap(edge, 4, &mut dec).unwrap().unwrap();
            assert!(gap < 1e-14 && places > 16, "{what}: {gap} at {places}");
        }
        for map in [
            tilted(),
            Isometry::reflection(&RPoint3::origin(), &RVector3::new(q("1"), q("2"), q("2")))
                .unwrap(),
        ] {
            let moved = transformed_body(&mut m, body, &map, Clone::clone);
            // A copy is a new body: nothing says yet that it was checked.
            assert!(m.passed_checks(moved).is_empty());
            assert_eq!(
                m.check_tolerances(moved, &mut dec).unwrap().faults,
                vec![],
                "{what} moved"
            );
            agree(measure(&m, moved), volume, area, &what);
            for edge in m.edges_of_body(moved) {
                let (gap, _) = m.measured_edge_gap(edge, 4, &mut dec).unwrap().unwrap();
                assert!(gap < 1e-13, "{what} moved: {gap}");
            }
        }
        // And from a record, with all that an edge has.
        let record = transfer::encode(&m, &mut dec).unwrap();
        let read: Model = transfer::decode(&record, &mut dec).unwrap();
        assert_eq!(read.check(body), vec![]);
        assert_eq!(read.passed_checks(body), [BodyCheck::Tolerances]);
        agree(measure(&read, body), volume, area, &what);
        let edge = read.edges_of_body(body)[0];
        assert_eq!(read.edge_range(edge), m.edge_range(edge));
        let stored = read.edge(edge).tolerance.as_ref().unwrap();
        assert_eq!(stored.basis(), ToleranceBasis::Measured { places: 17 });
    }
}

#[test]
fn a_face_goes_on_to_the_points_of_its_surface() {
    // A bowl of a parabola under a flat: the wall has one rim and shrinks to a
    // point at the bottom. And the lemon inside a ring over its own axis, which
    // has no edge at all.
    let mut dec = Decider::default();
    let mut m = Model::new();
    let profile = BSplineCurve::new(
        2,
        ["0", "0", "0", "1", "1", "1"].map(q).to_vec(),
        vec![p("0", "0", "0"), p("1", "0", "0"), p("2", "0", "4")],
        vec![q("1").into(), q("1").into(), q("1").into()],
        &mut dec,
    );
    let bowl = RevolvedSurface::new(
        Curve::BSpline(profile.unwrap()),
        p("0", "0", "0"),
        v("0", "0", "1"),
        &mut dec,
    );
    let tight = Tolerance::proved(q("0.000001")).unwrap();
    let shape = Drum {
        wall: ChartedSurface::Revolved(bowl.unwrap()),
        radii: ["1", "2"],
        h: "4",
        rims: [[[0.0, 0.0], [TAU, 0.0]], [[0.0, 1.0], [TAU, 1.0]]],
        out: true,
    };
    let whole = drum(&mut m, &shape, &tight, &mut dec);
    // Its top flat and its wall, without the rim at the bottom.
    let faces = m.faces_of_body(whole);
    let mut wall = m.face(faces[2]).clone();
    wall.loops.remove(0);
    let wall = m.add_face(wall);
    let body = solid(&mut m, vec![faces[1], wall]);
    assert_eq!(m.check_tolerances(body, &mut dec).unwrap().faults, vec![]);
    let side = PI / 6.0 * (17.0f64.powf(1.5) - 1.0);
    agree(measure(&m, body), 8.0 * PI, 4.0 * PI + side, "bowl");

    let inside = TorusInside::new(
        p("1", "2", "3"),
        v("0", "0", "1"),
        q("3").into(),
        q("5").into(),
        v("1", "0", "0"),
        &mut dec,
    );
    let surface = m
        .geom_mut()
        .add_surface(Surface::Charted(ChartedSurface::TorusInside(
            inside.unwrap(),
        )));
    let face = m.add_face(Face {
        surface,
        sense: Sense::Reversed,
        loops: Vec::new(),
        tolerance: None,
    });
    let lemon = solid(&mut m, vec![face]);
    let turn = (0.8f64).asin();
    let volume = TAU * (34.0 * 4.0 - 64.0 / 3.0 - 3.0 * (12.0 + 25.0 * turn));
    agree(
        measure(&m, lemon),
        volume,
        2.0 * TAU * 5.0 * (4.0 - 3.0 * turn),
        "lemon",
    );
}

#[test]
fn tolerances_that_take_up_the_solid_are_named() {
    let mut dec = Decider::default();
    let codes = |faults: Vec<catallax_topology::TopologyFault>| -> Vec<&str> {
        let mut codes: Vec<_> = faults.into_iter().map(|fault| fault.code).collect();
        codes.dedup();
        codes
    };
    let (shape, ..) = drums(&mut dec).swap_remove(0);
    let shape = |h: &'static str| Drum {
        h,
        rims: [
            [[0.0, 0.0], [TAU, 0.0]],
            [[0.0, f64_of(h) / 2.0], [TAU, f64_of(h) / 2.0]],
        ],
        wall: shape.wall.clone(),
        ..shape
    };
    let mut m = Model::new();
    // Two rims 0.01 mm apart are clear at 0.002 mm and not at 0.003 mm.
    let clear = drum(
        &mut m,
        &shape("0.01"),
        &Tolerance::new(q("0.002")).unwrap(),
        &mut dec,
    );
    assert_eq!(
        codes(m.check_tolerances(clear, &mut dec).unwrap().faults),
        [""; 0]
    );
    let touching = drum(
        &mut m,
        &shape("0.01"),
        &Tolerance::new(q("0.003")).unwrap(),
        &mut dec,
    );
    assert_eq!(
        codes(m.check_tolerances(touching, &mut dec).unwrap().faults),
        ["topology.zones-touch"]
    );
    assert!(m.passed_checks(touching).is_empty());

    // The same faces, every one turned to look in.
    let tight = Tolerance::new(q("0.000001")).unwrap();
    let body = drum(&mut m, &shape("5"), &tight, &mut dec);
    let faces: Vec<_> = m.faces_of_body(body);
    let turned = faces
        .into_iter()
        .map(|face| {
            let mut face = m.face(face).clone();
            face.sense = other(face.sense);
            face.loops = face
                .loops
                .iter()
                .map(|boundary| {
                    let Loop::Coedges(uses) = m.loop_(*boundary).clone() else {
                        unreachable!("a rim")
                    };
                    let uses = uses
                        .into_iter()
                        .map(|use_| {
                            let mut coedge = m.coedge(use_).clone();
                            coedge.sense = other(coedge.sense);
                            match m.trace(use_).cloned() {
                                Some(trace) => m.add_traced_coedge(coedge, trace),
                                None => m.add_coedge(coedge),
                            }
                        })
                        .collect();
                    m.add_loop(Loop::Coedges(uses))
                })
                .collect();
            m.add_face(face)
        })
        .collect();
    let turned = solid(&mut m, turned);
    assert_eq!(
        codes(m.check_tolerances(turned, &mut dec).unwrap().faults),
        ["topology.inside-out"]
    );

    // An edge that says nothing of its curve or of its copy.
    let wall = m.faces_of_body(body)[2];
    let mut bare = m.face(wall).clone();
    bare.loops = bare
        .loops
        .iter()
        .map(|boundary| {
            let Loop::Coedges(uses) = m.loop_(*boundary).clone() else {
                unreachable!("a rim")
            };
            let coedge = m.coedge(uses[0]).clone();
            let use_ = m.add_coedge(coedge);
            m.add_loop(Loop::Coedges(vec![use_]))
        })
        .collect();
    let faces = m.faces_of_body(body);
    let bare = m.add_face(bare);
    let bare = solid(&mut m, vec![faces[0], faces[1], bare]);
    assert_eq!(codes(m.check(bare)), ["topology.missing-trace"]);
}

fn other(sense: Sense) -> Sense {
    match sense {
        Sense::Same => Sense::Reversed,
        Sense::Reversed => Sense::Same,
    }
}
fn f64_of(text: &str) -> f64 {
    q(text).to_f64_nearest()
}

#[test]
fn a_gap_between_an_edge_and_its_copy_is_found() {
    // The rim is drawn 0.001 mm too high on the wall.
    let mut dec = Decider::default();
    let (mut shape, ..) = drums(&mut dec).swap_remove(0);
    shape.rims[1] = [[0.0, 2.5005], [TAU, 2.5005]];
    let mut m = Model::new();
    let body = drum(
        &mut m,
        &shape,
        &Tolerance::new(q("0.002")).unwrap(),
        &mut dec,
    );
    let gaps: Vec<f64> = m
        .edges_of_body(body)
        .into_iter()
        .map(|edge| m.measured_edge_gap(edge, 4, &mut dec).unwrap().unwrap().0)
        .collect();
    let [least, most] = [gaps[0].min(gaps[1]), gaps[0].max(gaps[1])];
    assert!(least < 1e-14 && (most - 0.001).abs() < 1e-12, "{gaps:?}");
}

#[test]
fn a_form_is_read_once_and_charged_every_time() {
    let mut dec = Decider::default();
    let mut m = Model::new();
    let curve = m
        .geom_mut()
        .add_curve(segment(p("0", "0", "0"), p("1", "2", "3"), &mut dec));
    let first: *const CurveForm = m.geom().curve_form(curve, &mut dec).unwrap().unwrap();
    let copy = m.clone();
    let again: *const CurveForm = copy.geom().curve_form(curve, &mut dec).unwrap().unwrap();
    assert!(std::ptr::eq(first, again));
}
