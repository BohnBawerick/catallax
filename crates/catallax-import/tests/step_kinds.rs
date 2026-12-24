//! One generated part for each curve and surface kind of ISO 10303-42, opened
//! by the reader every file goes through first.
//!
//! The kinds are the standard's list and not the ones our files show. The
//! solids of AP203, AP214 and AP242 may use lines, conics, polylines, splines
//! and surface curves for edges, and elementary, swept and spline surfaces for
//! faces. The others are read too where a solid could use them. The last test
//! names the ones that are not.
#[path = "common/step_file.rs"]
mod step_file;

use std::f64::consts::PI;

use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{self, BodyView, OpenedStep, Tier};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Z};

const Y: P = [0., 1., 0.];

fn open_with(source: &[u8], allowance: u64) -> OpenedStep {
    let (opened, _) = with_operation_budget(allowance, || {
        opened::open_step(
            source,
            &sha256_hex(source),
            &StepId::new("kind").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
    });
    opened
}

/// Opens with no work left for a proof, so what opens is the tolerant solid.
fn open(source: &[u8]) -> OpenedStep {
    let whole = open_with(source, 20_000_000);
    let reading = whole.read_work_used() + whole.native_admission_work_used();
    open_with(source, reading + 50)
}

fn opens_whole(what: &str, source: &[u8], faces: usize) {
    let opened = open(source);
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!(
            "{what}: {:?} {:?}",
            opened.bodies()[0].tier(),
            opened.first_refusal()
        );
    };
    let solid = &import.bodies()[body];
    assert_eq!(solid.counts().faces, faces, "{what}");
    let stated = solid.definition().maximum_tolerance_mm().to_f64_nearest();
    assert!(stated < 1e-6, "{what}: {stated}");
    // What a display or an export needs of it is there too.
    import
        .compile_carriers(body, &mut Decider::default())
        .unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
    import
        .export_body(body, &mut Decider::default())
        .unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
}

fn list(ids: &[usize]) -> String {
    let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    ids.join(",")
}

/// A plate 4 by 3 by 1 whose front follows `curve` from (0, 0) to (4, 0), at
/// the height it is given. The front is the curve swept upwards.
fn plate(curve: impl Fn(&mut File, f64) -> usize) -> Vec<u8> {
    let mut f = File::default();
    let corners = [[0., 0.], [4., 0.], [4., 3.], [0., 3.]];
    let at = |z: f64| corners.map(|[x, y]| -> P { [x, y, z] });
    let (low, high) = (at(0.), at(1.));
    let [a, b] = [low, high].map(|ring| ring.map(|p| f.vertex(p)));
    let fronts = [0., 1.].map(|z| curve(&mut f, z));
    let mut rings = [[0; 4]; 2];
    for (ring, (points, ids)) in [(low, a), (high, b)].into_iter().enumerate() {
        rings[ring][0] = f.edge(ids[0], ids[1], fronts[ring]);
        for i in 1..4 {
            let j = (i + 1) % 4;
            rings[ring][i] = f.segment((ids[i], points[i]), (ids[j], points[j]));
        }
    }
    let posts: Vec<usize> = (0..4)
        .map(|i| f.segment((a[i], low[i]), (b[i], high[i])))
        .collect();
    let up = f.direction(Z);
    let up = f.add(format!("VECTOR('',#{up},1.)"));
    let front = f.add(format!(
        "SURFACE_OF_LINEAR_EXTRUSION('',#{},#{up})",
        fronts[0]
    ));
    let sides = [
        front,
        f.on("PLANE", [corners3(1), X, Y], ""),
        f.on("PLANE", [corners3(2), Y, X], ""),
        f.on("PLANE", [corners3(3), [-1., 0., 0.], Y], ""),
    ];
    let mut faces: Vec<usize> = (0..4)
        .map(|i| {
            let ring = vec![
                (rings[0][i], true),
                (posts[(i + 1) % 4], true),
                (rings[1][i], false),
                (posts[i], false),
            ];
            f.face(sides[i], &[ring], true)
        })
        .collect();
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., 1.], Z, X], "");
    let ring = (0..4).map(|i| (rings[0][3 - i], false)).collect();
    faces.push(f.face(bottom, &[ring], true));
    let ring = (0..4).map(|i| (rings[1][i], true)).collect();
    faces.push(f.face(top, &[ring], true));
    f.solid(&faces)
}
fn corners3(index: usize) -> P {
    [[0., 0., 0.], [4., 0., 0.], [4., 3., 0.], [0., 3., 0.]][index]
}

fn points(f: &mut File, z: f64, plan: &[[f64; 2]]) -> String {
    let ids: Vec<usize> = plan.iter().map(|[x, y]| f.point([*x, *y, z])).collect();
    list(&ids)
}
/// A spline of one of the encodings that leave their knots to the reader.
fn spline(f: &mut File, z: f64, degree: usize, plan: &[[f64; 2]], kind: &str) -> usize {
    let controls = points(f, z, plan);
    f.add(format!(
        "(BOUNDED_CURVE()B_SPLINE_CURVE({degree},({controls}),.UNSPECIFIED.,.F.,.F.){}\
         CURVE()GEOMETRIC_REPRESENTATION_ITEM(){}REPRESENTATION_ITEM(''))",
        if kind == "BEZIER_CURVE" {
            "BEZIER_CURVE()"
        } else {
            ""
        },
        if kind == "BEZIER_CURVE" {
            String::new()
        } else {
            format!("{kind}()")
        },
    ))
}
fn arc(f: &mut File, z: f64) -> usize {
    f.on("CIRCLE", [[2., 1.5, z], Z, X], "2.5")
}
fn front_surface(f: &mut File, z: f64) -> usize {
    f.on("PLANE", [[0., 0., z], Z, X], "")
}

#[test]
fn every_curve_kind_opens() {
    type Curve = fn(&mut File, f64) -> usize;
    const BULGE: [[f64; 2]; 4] = [[0., 0.], [1., -1.], [3., -1.], [4., 0.]];
    let kinds: Vec<(&str, Curve)> = vec![
        ("LINE", |f, z| {
            let origin = f.point([0., 0., z]);
            let direction = f.direction(X);
            let vector = f.add(format!("VECTOR('',#{direction},1.)"));
            f.add(format!("LINE('',#{origin},#{vector})"))
        }),
        ("CIRCLE", arc),
        ("ELLIPSE", |f, z| {
            f.on("ELLIPSE", [[2., 0., z], Z, X], "2.,1.")
        }),
        ("HYPERBOLA", |f, z| {
            f.on("HYPERBOLA", [[2., -(5f64.sqrt()), z], DOWN, Y], "1.,1.")
        }),
        ("PARABOLA", |f, z| {
            f.on("PARABOLA", [[2., -1., z], DOWN, Y], "1.")
        }),
        ("POLYLINE", |f, z| {
            let points = points(f, z, &BULGE);
            f.add(format!("POLYLINE('',({points}))"))
        }),
        ("B_SPLINE_CURVE_WITH_KNOTS", |f, z| {
            let points = points(f, z, &BULGE);
            f.add(format!(
                "B_SPLINE_CURVE_WITH_KNOTS('',2,({points}),.UNSPECIFIED.,.F.,.F.,(3,1,3),(0.,1.,3.),.UNSPECIFIED.)"
            ))
        }),
        ("UNIFORM_CURVE", |f, z| {
            let plan = [[-1., 1.], [1., -1.], [3., -1.], [5., 1.]];
            spline(f, z, 2, &plan, "UNIFORM_CURVE")
        }),
        ("QUASI_UNIFORM_CURVE", |f, z| {
            spline(f, z, 2, &BULGE, "QUASI_UNIFORM_CURVE")
        }),
        ("BEZIER_CURVE", |f, z| {
            spline(f, z, 3, &BULGE, "BEZIER_CURVE")
        }),
        ("RATIONAL_B_SPLINE_CURVE", |f, z| {
            let points = points(f, z, &BULGE);
            f.add(format!(
                "(BOUNDED_CURVE()B_SPLINE_CURVE(3,({points}),.UNSPECIFIED.,.F.,.F.)\
                 B_SPLINE_CURVE_WITH_KNOTS((4,4),(0.,1.),.UNSPECIFIED.)CURVE()\
                 GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_CURVE((1.,2.,2.,1.))\
                 REPRESENTATION_ITEM(''))"
            ))
        }),
        ("TRIMMED_CURVE", |f, z| {
            let circle = arc(f, z);
            let start = PI + 0.75f64.atan();
            f.add(format!(
                "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE({start:?})),(PARAMETER_VALUE({:?})),.T.,.PARAMETER.)",
                3. * PI - start
            ))
        }),
        ("COMPOSITE_CURVE", composite),
        ("BOUNDARY_CURVE", |f, z| {
            let segments = segments(f, z);
            f.add(format!("BOUNDARY_CURVE('',({segments}),.F.)"))
        }),
        ("CURVE_REPLICA", |f, z| {
            let circle = f.on("CIRCLE", [[1., 1.5, z], Z, X], "2.5");
            let (x, y) = (f.direction(X), f.direction(Y));
            let origin = f.point(X);
            let moved = f.add(format!(
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{x},#{y},#{origin},$,$)"
            ));
            f.add(format!("CURVE_REPLICA('',#{circle},#{moved})"))
        }),
        ("OFFSET_CURVE_3D", |f, z| {
            let circle = f.on("CIRCLE", [[2., 1.5, z], Z, X], "2.");
            let up = f.direction(Z);
            f.add(format!("OFFSET_CURVE_3D('',#{circle},-0.5,.F.,#{up})"))
        }),
        ("SURFACE_CURVE", |f, z| {
            let (circle, plane) = (arc(f, z), front_surface(f, z));
            f.add(format!("SURFACE_CURVE('',#{circle},(#{plane}),.CURVE_3D.)"))
        }),
        ("INTERSECTION_CURVE", |f, z| {
            let (circle, plane) = (arc(f, z), front_surface(f, z));
            f.add(format!(
                "INTERSECTION_CURVE('',#{circle},(#{plane},#{plane}),.CURVE_3D.)"
            ))
        }),
        ("SEAM_CURVE", |f, z| {
            let (circle, plane) = (arc(f, z), front_surface(f, z));
            f.add(format!(
                "SEAM_CURVE('',#{circle},(#{plane},#{plane}),.CURVE_3D.)"
            ))
        }),
        ("BOUNDED_SURFACE_CURVE", |f, z| {
            let (circle, plane) = (arc(f, z), front_surface(f, z));
            f.add(format!(
                "BOUNDED_SURFACE_CURVE('',#{circle},(#{plane}),.CURVE_3D.)"
            ))
        }),
    ];
    for (kind, curve) in kinds {
        opens_whole(kind, &plate(curve), 6);
    }
}

fn composite(f: &mut File, z: f64) -> usize {
    let segments = segments(f, z);
    f.add(format!("COMPOSITE_CURVE('',({segments}),.F.)"))
}
/// A line trimmed by its points, and a spline that runs the other way.
fn segments(f: &mut File, z: f64) -> String {
    let (from, to) = (f.point([0., 0., z]), f.point([2., -1., z]));
    let direction = f.direction([2., -1., 0.]);
    let vector = f.add(format!("VECTOR('',#{direction},2.)"));
    let line = f.add(format!("LINE('',#{from},#{vector})"));
    let line = f.add(format!(
        "TRIMMED_CURVE('',#{line},(#{from}),(#{to}),.T.,.CARTESIAN.)"
    ));
    let back = points(f, z, &[[4., 0.], [3.5, -1.], [2., -1.]]);
    let back = f.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,({back}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)"
    ));
    let segments = [(line, ".T."), (back, ".F.")].map(|(curve, sense)| {
        f.add(format!(
            "COMPOSITE_CURVE_SEGMENT(.CONTINUOUS.,{sense},#{curve})"
        ))
    });
    list(&segments)
}

/// A block 4 by 3 whose top is `top`, with its corners at these heights.
fn block(heights: [f64; 4], top: impl Fn(&mut File) -> usize) -> Vec<u8> {
    let mut f = File::default();
    let low: [P; 4] = [0, 1, 2, 3].map(corners3);
    let high: [P; 4] = [0, 1, 2, 3].map(|i| [low[i][0], low[i][1], heights[i]]);
    let [a, b] = [low, high].map(|ring| ring.map(|p| f.vertex(p)));
    let mut ring = |points: [P; 4], ids: [usize; 4]| {
        [0, 1, 2, 3].map(|i| {
            let j = (i + 1) % 4;
            f.segment((ids[i], points[i]), (ids[j], points[j]))
        })
    };
    let rings = [ring(low, a), ring(high, b)];
    let posts = [0, 1, 2, 3].map(|i| f.segment((a[i], low[i]), (b[i], high[i])));
    let outward: [P; 4] = [[0., -1., 0.], X, Y, [-1., 0., 0.]];
    let mut faces: Vec<usize> = (0..4)
        .map(|i| {
            let side = f.on("PLANE", [low[i], outward[i], Z], "");
            let ring = vec![
                (rings[0][i], true),
                (posts[(i + 1) % 4], true),
                (rings[1][i], false),
                (posts[i], false),
            ];
            f.face(side, &[ring], true)
        })
        .collect();
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let under = (0..4).map(|i| (rings[0][3 - i], false)).collect();
    faces.push(f.face(bottom, &[under], true));
    let top = top(&mut f);
    let over = (0..4).map(|i| (rings[1][i], true)).collect();
    faces.push(f.face(top, &[over], true));
    f.solid(&faces)
}

const WARPED: [f64; 4] = [1., 2., 1., 2.];
/// The bilinear patch over the block's warped corners, u along y and v along
/// x turned so that its normal is up.
fn warped(f: &mut File, kind: &str) -> usize {
    let corner = |i: usize| -> P { [corners3(i)[0], corners3(i)[1], WARPED[i]] };
    let [a, b, c, d] = [0, 1, 2, 3].map(|i| f.point(corner(i)));
    let grid = format!("((#{a},#{d}),(#{b},#{c}))");
    let (knots, weights) = match kind {
        "B_SPLINE_SURFACE_WITH_KNOTS" => {
            return f.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,{grid},.UNSPECIFIED.,.F.,.F.,.F.,(2,2),(2,2),(0.,4.),(0.,3.),.UNSPECIFIED.)"
            ));
        }
        "RATIONAL_B_SPLINE_SURFACE" => (
            "B_SPLINE_SURFACE_WITH_KNOTS((2,2),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.)".to_owned(),
            "RATIONAL_B_SPLINE_SURFACE(((2.,2.),(2.,2.)))",
        ),
        kind => (format!("{kind}()"), ""),
    };
    // The parts of a complex instance come in the order of their names.
    let mut parts = vec![
        "BOUNDED_SURFACE()".to_owned(),
        format!("B_SPLINE_SURFACE(1,1,{grid},.UNSPECIFIED.,.F.,.F.,.F.)"),
        knots,
        "GEOMETRIC_REPRESENTATION_ITEM()".to_owned(),
        weights.to_owned(),
        "REPRESENTATION_ITEM('')".to_owned(),
        "SURFACE()".to_owned(),
    ];
    parts.retain(|part| !part.is_empty());
    f.add(format!("({})", parts.concat()))
}

/// A solid between two flats at `-z` and `z`, turned about the z axis, with
/// rims of one radius and `wall` for its side.
fn drum(z: f64, radii: [f64; 2], wall: impl Fn(&mut File) -> usize) -> Vec<u8> {
    let mut f = File::default();
    let [low, high] = [(-z, radii[0]), (z, radii[1])].map(|(z, radius)| f.rim(z, radius));
    let wall = wall(&mut f);
    let bottom = f.on("PLANE", [[0., 0., -z], DOWN, X], "");
    let top = f.on("PLANE", [[0., 0., z], Z, X], "");
    let faces = [
        f.face(wall, &[vec![(low, true)], vec![(high, false)]], true),
        f.face(bottom, &[vec![(low, false)]], true),
        f.face(top, &[vec![(high, true)]], true),
    ];
    f.solid(&faces)
}

#[test]
fn every_surface_kind_opens() {
    type Surface = fn(&mut File) -> usize;
    const BASE: [P; 3] = [[0.; 3], Z, X];
    let flat = |f: &mut File| f.on("PLANE", [[0., 0., 1.], Z, X], "");
    let blocks: Vec<(&str, [f64; 4], Surface)> = vec![
        ("PLANE", [1.; 4], flat),
        ("SURFACE_REPLICA", [1.; 4], |f| {
            let plane = f.on("PLANE", BASE, "");
            let (x, y) = (f.direction(X), f.direction(Y));
            let origin = f.point(Z);
            let moved = f.add(format!(
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{x},#{y},#{origin},1.,$)"
            ));
            f.add(format!("SURFACE_REPLICA('',#{plane},#{moved})"))
        }),
        ("OFFSET_SURFACE", [1.; 4], |f| {
            let plane = f.on("PLANE", BASE, "");
            f.add(format!("OFFSET_SURFACE('',#{plane},1.,.F.)"))
        }),
        ("RECTANGULAR_TRIMMED_SURFACE", [1.; 4], |f| {
            let plane = f.on("PLANE", [[0., 0., 1.], Z, X], "");
            f.add(format!(
                "RECTANGULAR_TRIMMED_SURFACE('',#{plane},0.,4.,0.,3.,.T.,.T.)"
            ))
        }),
        ("CURVE_BOUNDED_SURFACE", [1.; 4], |f| {
            let plane = f.on("PLANE", [[0., 0., 1.], Z, X], "");
            let edge = composite(f, 1.);
            f.add(format!("CURVE_BOUNDED_SURFACE('',#{plane},(#{edge}),.F.)"))
        }),
        ("RECTANGULAR_COMPOSITE_SURFACE", [1.; 4], |f| {
            let plane = f.on("PLANE", [[0., 0., 1.], Z, X], "");
            let patches: Vec<String> = [("0.,1.", ".T."), ("4.,1.", ".F.")]
                .iter()
                .map(|(across, sense)| {
                    let trimmed = f.add(format!(
                        "RECTANGULAR_TRIMMED_SURFACE('',#{plane},{across},0.,3.,.T.,.T.)"
                    ));
                    // The second patch runs from 4 down to 1, so the whole
                    // takes it backwards.
                    let patch = f.add(format!(
                        "SURFACE_PATCH(#{trimmed},.CONTINUOUS.,.CONTINUOUS.,{sense},.T.)"
                    ));
                    format!("(#{patch})")
                })
                .collect();
            f.add(format!(
                "RECTANGULAR_COMPOSITE_SURFACE('',({}))",
                patches.join(",")
            ))
        }),
        ("B_SPLINE_SURFACE_WITH_KNOTS", WARPED, |f| {
            warped(f, "B_SPLINE_SURFACE_WITH_KNOTS")
        }),
        ("UNIFORM_SURFACE", WARPED, |f| warped(f, "UNIFORM_SURFACE")),
        ("QUASI_UNIFORM_SURFACE", WARPED, |f| {
            warped(f, "QUASI_UNIFORM_SURFACE")
        }),
        ("BEZIER_SURFACE", WARPED, |f| warped(f, "BEZIER_SURFACE")),
        ("RATIONAL_B_SPLINE_SURFACE", WARPED, |f| {
            warped(f, "RATIONAL_B_SPLINE_SURFACE")
        }),
    ];
    for (kind, heights, top) in blocks {
        opens_whole(kind, &block(heights, top), 6);
    }
    let drums: Vec<(&str, f64, [f64; 2], Surface)> = vec![
        ("CYLINDRICAL_SURFACE", 1.5, [2.; 2], |f| {
            f.on("CYLINDRICAL_SURFACE", BASE, "2.")
        }),
        ("CONICAL_SURFACE", 1., [2., 4.], |f| {
            f.on("CONICAL_SURFACE", BASE, &format!("3.,{:?}", PI / 4.))
        }),
        ("SPHERICAL_SURFACE", 1.5, [2.; 2], |f| {
            f.on("SPHERICAL_SURFACE", BASE, "2.5")
        }),
        ("TOROIDAL_SURFACE", 0.6, [3.8; 2], |f| {
            f.on("TOROIDAL_SURFACE", BASE, "3.,1.")
        }),
        ("DEGENERATE_TOROIDAL_SURFACE, outer", 1.2, [2.6; 2], |f| {
            f.on("DEGENERATE_TOROIDAL_SURFACE", BASE, "1.,2.,.T.")
        }),
        ("DEGENERATE_TOROIDAL_SURFACE, inner", 1.2, [0.6; 2], |f| {
            f.on("DEGENERATE_TOROIDAL_SURFACE", BASE, "1.,2.,.F.")
        }),
        ("SURFACE_OF_REVOLUTION", 0.6, [3.8; 2], |f| {
            let circle = f.on("CIRCLE", [[3., 0., 0.], [0., -1., 0.], X], "1.");
            let (origin, up) = (f.point([0.; 3]), f.direction(Z));
            let axis = f.add(format!("AXIS1_PLACEMENT('',#{origin},#{up})"));
            f.add(format!("SURFACE_OF_REVOLUTION('',#{circle},#{axis})"))
        }),
    ];
    for (kind, z, radii, wall) in drums {
        opens_whole(kind, &drum(z, radii, wall), 3);
    }
}

/// The kinds of the standard no solid's edge or face may use, which nothing
/// here reads. A file that has one is told so by name.
#[test]
fn a_kind_that_is_not_read_is_named() {
    let curves: [(&str, &str); 3] = [
        ("CLOTHOID", "CLOTHOID('',#1,1.)"),
        ("CIRCULAR_INVOLUTE", "CIRCULAR_INVOLUTE('',#1,1.)"),
        ("OFFSET_CURVE_2D", "OFFSET_CURVE_2D('',#1,1.,.F.)"),
    ];
    let surfaces: [(&str, &str); 2] = [
        (
            "SURFACE_CURVE_SWEPT_SURFACE",
            "SURFACE_CURVE_SWEPT_SURFACE('',#1,#1,#1)",
        ),
        (
            "FIXED_REFERENCE_SWEPT_SURFACE",
            "FIXED_REFERENCE_SWEPT_SURFACE('',#1,#1,#1)",
        ),
    ];
    let named = |kind: &str, source: Vec<u8>| {
        let opened = open(&source);
        assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody, "{kind}");
        let refusal = format!(
            "{:?} | {:?} | {:?}",
            opened.bodies()[0].refusal(),
            opened.bodies()[0].checked_refusal(),
            opened.first_refusal()
        );
        assert!(refusal.contains(kind), "{kind}: {refusal}");
    };
    for (kind, text) in curves {
        named(kind, plate(|f, _| f.add(text.into())));
    }
    for (kind, text) in surfaces {
        named(kind, block([1.; 4], |f| f.add(text.into())));
    }
}
