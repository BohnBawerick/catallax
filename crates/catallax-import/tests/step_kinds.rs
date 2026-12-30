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
#[path = "common/step_parts.rs"]
mod step_parts;
#[path = "common/step_ways.rs"]
mod step_ways;

use std::f64::consts::PI;

use catallax_import::geometry_source::Topology;
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::write_opened;
use catallax_import::tolerant::opened::{self, BodyView, OpenedStep, Tier};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Y, Z};
use step_parts::{block, corners3, drum_with, plate};
use step_ways::{Way, endless, ways};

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
    // More than any part here takes to open, so that little is left to prove.
    let whole = open_with(source, 1_000_000);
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
    write_opened(&opened, 0, &mut Decider::default())
        .unwrap_or_else(|refusal| panic!("{what}: {refusal:?}"));
}

fn list(ids: &[usize]) -> String {
    let ids: Vec<String> = ids.iter().map(|id| format!("#{id}")).collect();
    ids.join(",")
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
        // The inner part's u and v face the axis.
        let same = !kind.ends_with("inner");
        opens_whole(
            kind,
            &drum_with(z, radii, File::rim, |f| (wall(f), same)),
            3,
        );
    }
}

/// How far the edges of an opened way are from the true ones and how long they
/// are, read where the opening put them, on the edges' curves and on the faces.
fn measured(way: &Way, opened: &OpenedStep) -> Result<(f64, f64), String> {
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        return Err(format!(
            "{:?} {:?}",
            opened.bodies()[0].tier(),
            opened.first_refusal()
        ));
    };
    let mut dec = Decider::default();
    let solid = &import.bodies()[body];
    let stated = solid.definition().maximum_tolerance_mm().to_f64_nearest();
    if solid.counts().faces != way.faces || stated > 1e-6 {
        return Err(format!("{} faces, {stated} mm", solid.counts().faces));
    }
    import
        .compile_carriers(body, &mut dec)
        .map_err(|refusal| format!("{refusal:?}"))?;
    write_opened(opened, 0, &mut dec).map_err(|refusal| format!("{refusal:?}"))?;
    let source = import.parsed_source();
    let entity = |name: &str| name.strip_prefix('#').unwrap().parse::<u64>().unwrap();
    let (mut off, mut length) = (0_f64, 0.);
    for trim in &import.evidence().native_trims {
        let Topology::Edge {
            curve: Some(curve), ..
        } = source.topology(entity(&trim.edge), &mut dec).unwrap()
        else {
            panic!("{}: {} has no curve", way.name, trim.edge)
        };
        let Topology::Face {
            surface: Some(surface),
            ..
        } = source.topology(entity(&trim.face), &mut dec).unwrap()
        else {
            panic!("{}: {} has no surface", way.name, trim.face)
        };
        let curve = import.native_curve(curve).expect("compiled");
        let surface = import.native_surface(surface).expect("compiled");
        let mut last: Option<P> = None;
        for sample in &trim.samples {
            let at = curve
                .location(sample.curve.parameters[0])
                .map_err(|refusal| format!("{refusal:?}"))?;
            let on_curve = curve.sample(at, &mut dec).unwrap().point_mm;
            let at = surface
                .location(sample.surface.parameters)
                .map_err(|refusal| format!("{refusal:?}"))?;
            let on_face = surface.sample(at, &mut dec).unwrap().point_mm;
            off = off.max((way.off)(on_curve)).max((way.off)(on_face));
            let apart = |a: P, b: P| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt();
            // Every edge is used twice.
            length += 0.5 * last.map_or(0., |last| apart(last, on_curve));
            last = Some(on_curve);
        }
    }
    Ok((off, length))
}

/// Every legal way of writing a form is the shape the standard says: both
/// senses, over the start of a closed curve, trimmed by parameters, by points
/// and by both, values of zero and below where the standard has them, and one
/// form in another.
#[test]
fn every_way_of_writing_a_form_is_its_true_shape() {
    let mut wrong = Vec::new();
    for way in ways() {
        match measured(&way, &open(&way.source)) {
            // Straight steps between stations are up to 0.7 % short of a turn.
            Ok((off, length))
                if off < 1e-6 && (0.99 * way.length..=way.length + 1e-6).contains(&length) => {}
            found => wrong.push(format!("{}: {found:?}, not {}", way.name, way.length)),
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The part of a ring that crosses itself is the part the file asks for, also
/// where no edge says so.
#[test]
fn a_part_of_a_ring_without_edges_is_that_part() {
    let apex = 2. * PI / 3.;
    let parts: Vec<Way> = ways()
        .into_iter()
        .filter(|way| way.name.contains("part of a ring"))
        .collect();
    let expected = [[apex, 2. * PI - apex], [-apex, apex]];
    assert_eq!(parts.len(), 2);
    for (way, expected) in parts.iter().zip(expected) {
        let opened = open(&way.source);
        let Some(BodyView::Tolerant { import, .. }) = opened.body(0) else {
            panic!("{}: {:?}", way.name, opened.first_refusal());
        };
        let [round, tube] = import.evidence().native_domains[0].bounds;
        assert_eq!(round, [0., 2. * PI], "{}", way.name);
        for (found, expected) in tube.iter().zip(expected) {
            assert!((found - expected).abs() < 1e-12, "{}: {tube:?}", way.name);
        }
        // Its two sides are not one shape, so a mark that is wrong for the part that is
        // meant is a wrong mark, and not the other side's.
        assert!(opened.turned_faces(0).is_empty(), "{}", way.name);
        let marked = String::from_utf8(way.source.clone()).unwrap();
        let (before, after) = marked.split_once("=ADVANCED_FACE(").unwrap();
        let (face, rest) = after.split_once(");").unwrap();
        let other = match face.strip_suffix(".T.") {
            Some(face) => format!("{face}.F."),
            None => format!("{}.T.", face.strip_suffix(".F.").unwrap()),
        };
        let wrong = format!("{before}=ADVANCED_FACE({other});{rest}");
        assert_eq!(
            open(wrong.as_bytes()).turned_faces(0).len(),
            1,
            "{}",
            way.name
        );
    }
}

/// A form that holds itself has no shape. It, or the face on it, is left out, and
/// it ends neither the stack nor the allowance.
#[test]
fn a_form_that_holds_itself_is_left_out() {
    for (kind, source) in endless() {
        let opened = open_with(&source, 20_000_000);
        assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody, "{kind}");
        let body = &opened.bodies()[0];
        assert!(
            body.refusal().is_some() || !body.changes().is_empty(),
            "{kind}: {body:?}"
        );
    }
}

/// Offsets of offsets, as deep as they may go. Those of a surface add up to one
/// and open. Those of a curve do not, and cost what they are allowed and no
/// more.
#[test]
fn a_deep_stack_of_offsets_ends_with_its_allowance() {
    const DEEP: usize = 32;
    let top = block([1.; 4], |f| {
        let mut surface = f.on("PLANE", [[0.; 3], Z, X], "");
        for _ in 0..DEEP {
            surface = f.add(format!("OFFSET_SURFACE('',#{surface},0.03125,.F.)"));
        }
        surface
    });
    opens_whole("offset surfaces", &top, 6);
    let front = plate(|f, z| {
        let up = f.direction(Z);
        let mut curve = f.on("CIRCLE", [[2., 1.5, z], Z, X], "1.5");
        for _ in 0..DEEP {
            curve = f.add(format!("OFFSET_CURVE_3D('',#{curve},-0.03125,.F.,#{up})"));
        }
        curve
    });
    let started = std::time::Instant::now();
    let opened = open_with(&front, 5_000_000);
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    assert!(started.elapsed().as_secs() < 300, "{:?}", started.elapsed());
}

/// A flat top of straight spans with one control on its front edge raised, so
/// that the edge is off it only there. The gap is stated as wide as it is.
#[test]
fn a_gap_is_stated_as_wide_as_it_is() {
    const LIFT: f64 = 0.2;
    for spans in [64_usize, 200] {
        let top = |f: &mut File| {
            let mut grid = Vec::new();
            for i in 0..=spans {
                let x = 4. * i as f64 / spans as f64;
                let lift = if i == spans / 2 { LIFT } else { 0. };
                let row = [[x, 0., 1. + lift], [x, 1.5, 1.], [x, 3., 1.]];
                grid.push(format!("({})", list(&row.map(|p| f.point(p)))));
            }
            let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
            let repeats = |inner: usize| {
                let mut counts = vec!["1"; inner];
                counts.insert(0, "2");
                counts.push("2");
                counts.join(",")
            };
            f.add(format!(
                "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({}),({}),({}),(0.,1.,2.),.UNSPECIFIED.)",
                grid.join(","),
                repeats(spans - 1),
                repeats(1),
                knots.join(","),
            ))
        };
        let opened = open(&block([1.; 4], top));
        let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
            panic!("{spans}: {:?}", opened.first_refusal());
        };
        let stated = import.bodies()[body]
            .definition()
            .maximum_tolerance_mm()
            .to_f64_nearest();
        // The top falls away from under the edge's middle to both sides and
        // inwards: the nearest point is square to that slope.
        let slopes = [LIFT * spans as f64 / 4., LIFT / 1.5];
        let real = LIFT / (1. + slopes[0] * slopes[0] + slopes[1] * slopes[1]).sqrt();
        assert!(
            stated > 0.99 * real && stated < 1.01 * real,
            "{spans} spans: {stated}, not {real}"
        );
    }
}

/// A file that records its tolerance has its plain solid before the pass that
/// takes the record spends anything, so it opens on what any file does.
#[test]
fn a_recorded_tolerance_does_not_cost_a_file_its_solid() {
    let spans = 60;
    let top = |f: &mut File| {
        let mut grid = Vec::new();
        for i in 0..=spans {
            let row: Vec<usize> = (0..=spans)
                .map(|j| {
                    f.point([
                        4. * f64::from(i) / f64::from(spans),
                        3. * f64::from(j) / f64::from(spans),
                        1.,
                    ])
                })
                .collect();
            grid.push(format!("({})", list(&row)));
        }
        let knots: Vec<String> = (0..=spans).map(|i| format!("{i}.")).collect();
        let mut counts = vec!["1"; spans as usize - 1];
        counts.insert(0, "2");
        counts.push("2");
        let (counts, knots) = (counts.join(","), knots.join(","));
        f.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,({counts}),({counts}),({knots}),({knots}),.UNSPECIFIED.)",
            grid.join(",")
        ))
    };
    let plain = block([1.; 4], top);
    let recorded = String::from_utf8(plain.clone()).unwrap().replace(
        "FILE_DESCRIPTION((''),'2;1');",
        "FILE_DESCRIPTION(('catallax numerical approximate','catallax recorded tolerance;rounding_error_mm=0.0000001;recorded_tolerance_mm=0.000001'),'2;1');",
    );
    let whole = open_with(&plain, 20_000_000);
    let allowance = whole.read_work_used() + whole.native_admission_work_used() + 200;
    for (what, source) in [
        ("plain", plain.as_slice()),
        ("recorded", recorded.as_bytes()),
    ] {
        let opened = open_with(source, allowance);
        assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid, "{what}");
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
            "{:?} | {:?}",
            opened.bodies()[0].refusal(),
            opened.bodies()[0].changes(),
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
