//! Native previews keep repaired boundaries in physical millimetres.
#[path = "../../catallax-import/tests/common/mod.rs"]
mod step_fixtures;

use catallax_import::{sha256_hex, tolerant};
use catallax_mesh::{PreviewOptions, preview_tolerant_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};

#[test]
fn reconstructed_pole_edges_preserve_the_half_sphere_display() {
    let source =
        include_bytes!("../../catallax-import/tests/fixtures/half-sphere-missing-poles.step");
    let (import, import_work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source,
            &sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let import = import.unwrap();
    assert!(!import_work.exhausted);
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.02").unwrap(),
        angular_deviation: None,
        max_vertices: 20_000,
    };
    // Preview has no implicit work allowance. This checks geometry, not latency.
    let preview = preview_tolerant_body(&import, 0, &options, &mut Decider::default()).unwrap();
    let mut sphere_area = 0.0;
    let mut plane_area = 0.0;
    let mut highest_y: f64 = 0.0;
    for triangle in &preview.triangles {
        let points = triangle.vertices.map(|index| preview.positions[index]);
        let a: [f64; 3] = std::array::from_fn(|axis| points[1][axis] - points[0][axis]);
        let b: [f64; 3] = std::array::from_fn(|axis| points[2][axis] - points[0][axis]);
        let cross = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        let area = cross[0].hypot(cross[1]).hypot(cross[2]) * 0.5;
        assert!(area.is_finite());
        if triangle.face == "#17" {
            sphere_area += area;
            for point in points {
                assert!((point[0].hypot(point[1]).hypot(point[2]) - 1.0).abs() < 1e-6);
                assert!(point[1] >= -1e-6);
                highest_y = highest_y.max(point[1]);
            }
        } else {
            assert!(points.iter().all(|point| point[1].abs() < 1e-6));
            plane_area += area;
        }
    }
    assert!(highest_y > 0.95);
    assert!(
        (sphere_area - std::f64::consts::TAU).abs() < 0.3,
        "sphere area {sphere_area}"
    );
    assert!(
        (plane_area - std::f64::consts::PI).abs() < 0.15,
        "cut-plane area {plane_area}"
    );
    if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
        let mut obj = String::new();
        for point in &preview.positions {
            obj.push_str(&format!("v {} {} {}\n", point[0], point[1], point[2]));
        }
        for triangle in &preview.triangles {
            obj.push_str(&format!(
                "f {} {} {}\n",
                triangle.vertices[0] + 1,
                triangle.vertices[1] + 1,
                triangle.vertices[2] + 1
            ));
        }
        std::fs::write(std::path::Path::new(&folder).join("native-poles.obj"), obj).unwrap();
    }
}

#[test]
fn repaired_line_previews_ignore_vector_scale_and_source_length_units() {
    use step_fixtures::{BoxFixture, Unit, box_step};
    for (unit, size) in [
        (Unit::Millimetre, ["10", "6", "4"]),
        (Unit::Metre, ["0.01", "0.006", "0.004"]),
    ] {
        let mut fixture = BoxFixture::new(size);
        fixture.unit = unit;
        let source = box_step(fixture)
            .lines()
            .map(|line| {
                if line.contains("=VECTOR(") {
                    let (prefix, _) = line.rsplit_once(',').unwrap();
                    format!("{prefix},2.);")
                } else {
                    line.to_owned()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        let (import, work) = with_operation_budget(20_000_000, || {
            tolerant::admission::import_step(
                source.as_bytes(),
                &sha256_hex(source.as_bytes()),
                Default::default(),
                &mut Decider::default(),
            )
        });
        let import = import.unwrap();
        assert!(!work.exhausted);
        let preview = preview_tolerant_body(
            &import,
            0,
            &PreviewOptions {
                chord_tolerance: Rational::parse("0.02").unwrap(),
                angular_deviation: None,
                max_vertices: 2_000,
            },
            &mut Decider::default(),
        )
        .unwrap();
        for (axis, extent) in [10.0, 6.0, 4.0].into_iter().enumerate() {
            let low = preview
                .positions
                .iter()
                .map(|point| point[axis])
                .fold(f64::INFINITY, f64::min);
            let high = preview
                .positions
                .iter()
                .map(|point| point[axis])
                .fold(f64::NEG_INFINITY, f64::max);
            assert!(low.abs() < 1e-9 && (high - extent).abs() < 1e-9);
        }
        let area = preview
            .triangles
            .iter()
            .map(|triangle| {
                let points = triangle.vertices.map(|index| preview.positions[index]);
                let a: [f64; 3] = std::array::from_fn(|axis| points[1][axis] - points[0][axis]);
                let b: [f64; 3] = std::array::from_fn(|axis| points[2][axis] - points[0][axis]);
                let cross = [
                    a[1] * b[2] - a[2] * b[1],
                    a[2] * b[0] - a[0] * b[2],
                    a[0] * b[1] - a[1] * b[0],
                ];
                cross[0].hypot(cross[1]).hypot(cross[2]) * 0.5
            })
            .sum::<f64>();
        assert!((area - 248.0).abs() < 1e-6, "physical box area {area}");
    }
}

/// A box without its lid is an open sheet: every face of it is drawn, and what is
/// saved of it is the same sheet again.
#[test]
fn an_open_sheet_is_drawn_and_saved_as_one() {
    use catallax_topology::BodyKind;
    use step_fixtures::{BoxFixture, box_step};
    let mut fixture = BoxFixture::new(["10", "6", "4"]);
    fixture.omit = Some(5);
    let mut bytes = box_step(fixture)
        .replace("CLOSED_SHELL", "OPEN_SHELL")
        .replace(
            "MANIFOLD_SOLID_BREP('box',",
            "SHELL_BASED_SURFACE_MODEL('box',(",
        )
        .lines()
        .map(|line| {
            let model = line.contains("SHELL_BASED_SURFACE_MODEL(");
            let end = if model { "));" } else { ");" };
            line.strip_suffix(");")
                .map_or(line.to_owned(), |l| l.to_owned() + end)
                + "\n"
        })
        .collect::<String>()
        .into_bytes();
    for _ in 0..2 {
        let dec = &mut Decider::default();
        let import =
            tolerant::admission::import_step(&bytes, &sha256_hex(&bytes), Default::default(), dec)
                .unwrap();
        let opened = tolerant::opened::OpenedStep::of_native(import);
        let import = opened.tolerant_admission().unwrap();
        let [sheet] = import.bodies() else {
            panic!("{} bodies", import.bodies().len());
        };
        assert_eq!(sheet.kind(), BodyKind::Surface);
        let options = PreviewOptions {
            chord_tolerance: Rational::parse("0.02").unwrap(),
            angular_deviation: None,
            max_vertices: 2_000,
        };
        let preview = preview_tolerant_body(import, 0, &options, dec).unwrap();
        assert!(preview.omitted.is_empty());
        assert_eq!(preview.faces.len(), 5);
        // The volume between the sheet and the origin, a corner of the box, is
        // two thirds of the box: the lid has the last third.
        assert!((volume(&preview) - 160.0).abs() < 1e-6);
        let written = tolerant::edit::write_opened(&opened, 0, dec);
        bytes = written.unwrap().bytes;
    }
}

fn volume(preview: &catallax_mesh::PreviewMesh<String, String>) -> f64 {
    preview
        .triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| preview.positions[index]);
            (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum()
}

// A vertex of a tolerant body is where its edges were made to meet, here
// 0.1 mm off the plane of one of its faces. The triangles at it miss that
// plane by ten times the chord target however often they are split, and each
// carrier sample used to be enclosed at 96 bits: the preview spent the whole
// request allowance on one face and refused.
#[test]
fn a_vertex_admitted_off_a_face_previews_within_the_request_allowance() {
    use step_fixtures::{BoxFixture, box_step};
    let source = box_step(BoxFixture::new(["10", "8", "6"]));
    let vertex = source
        .lines()
        .find_map(|line| line.split_once("=VERTEX_POINT('',")?.1.strip_suffix(");"))
        .unwrap();
    let mut moved = None;
    let source = source
        .lines()
        .map(|line| {
            let Some(rest) = line.strip_prefix(&format!("{vertex}=CARTESIAN_POINT(")) else {
                return line.to_owned();
            };
            let (name, coordinates) = rest.split_once(",(").unwrap();
            let mut point: Vec<f64> = coordinates
                .trim_end_matches(");")
                .trim_end_matches(')')
                .split(',')
                .map(|value| value.parse().unwrap())
                .collect();
            // Along the box's X edge, so the vertex leaves only the X face.
            point[0] += if point[0] == 0.0 { 0.1 } else { -0.1 };
            moved = Some([point[0], point[1], point[2]]);
            format!(
                "{vertex}=CARTESIAN_POINT({name},({:?},{:?},{:?}));",
                point[0], point[1], point[2]
            )
        })
        .collect::<Vec<_>>()
        .join("\n");
    let moved = moved.unwrap();
    let (import, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let import = import.unwrap();
    assert!(!work.exhausted);
    for angular_deviation in [None, Some(Rational::parse("0.2617993875").unwrap())] {
        let options = PreviewOptions {
            chord_tolerance: Rational::parse("0.01").unwrap(),
            angular_deviation,
            max_vertices: 2_000,
        };
        let (preview, work) = with_operation_budget(100_000_000, || {
            preview_tolerant_body(&import, 0, &options, &mut Decider::default())
        });
        let preview = preview.unwrap();
        assert!(work.used < 1_000_000, "preview work {}", work.used);
        assert_eq!(preview.faces.len(), 6);
        // The vertex is drawn where it was admitted, not pulled onto a face.
        assert!(preview.positions.contains(&moved), "{moved:?}");
        // The box, less the sliver the moved corner cuts off.
        let volume = volume(&preview);
        assert!((479.0..480.0).contains(&volume), "volume {volume}");
    }
}

// Curved native carriers: every sample of the sphere is a sine and cosine
// evaluation, and the face takes thousands of them.
#[test]
fn a_native_sphere_previews_within_a_fraction_of_the_request_allowance() {
    let source =
        include_bytes!("../../catallax-import/tests/fixtures/half-sphere-missing-poles.step");
    let (import, work) = with_operation_budget(20_000_000, || {
        tolerant::admission::import_step(
            source,
            &sha256_hex(source),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let import = import.unwrap();
    assert!(!work.exhausted);
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.02").unwrap(),
        angular_deviation: None,
        max_vertices: 20_000,
    };
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(&import, 0, &options, &mut Decider::default())
    });
    let preview = preview.unwrap();
    assert!(work.used < 5_000_000, "preview work {}", work.used);
    // A sphere's point is its unit normal times the radius: every drawn
    // vertex of the curved face lies on the unit sphere it samples.
    let sphere = preview
        .faces
        .iter()
        .map(|face| &preview.triangles[face.triangles.clone()])
        .max_by_key(|triangles| triangles.len())
        .unwrap();
    for triangle in sphere {
        for index in triangle.vertices {
            let radius = preview.positions[index]
                .iter()
                .fold(0.0f64, |radius, value| radius.hypot(*value));
            assert!((radius - 1.0).abs() < 1e-6, "radius {radius}");
        }
    }
}

// SolidDraft's STEP export of a pocket rim rounded at R2 by the rolling ball:
// 19 faces, among them torus strips and fitted spline cuts. Opened by default
// it is a native tolerant body, and its preview used to stop at the 100M
// request allowance. The source preview of the same file takes 4.6M.
//
// Opening it used to measure every edge use again: 1.09G work, 47 s in
// release. The file records the tolerance its export held, so opening now
// takes that and measures nothing (check once, roadmap item 3.0A step 5).
#[test]
fn a_reopened_rolling_ball_rim_previews_within_the_request_allowance() {
    use catallax_import::tolerant::opened::{BodyView, open_step};
    let source = include_bytes!("fixtures/reopened-rolling-ball-rim-r2.step");
    // The default opening installs no allowance for native admission.
    let opened = open_step(
        source,
        &sha256_hex(source),
        &catallax_recipe::StepId::new("import").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("the rim opens as a native tolerant body");
    };
    assert!(import.bodies()[body].recorded_tolerance_mm().is_some());
    // SolidDraft's display request: the default chord and 15 degrees.
    let options = PreviewOptions::from(&catallax_mesh::MeshOptions {
        angular_deviation: Some(Rational::parse("0.2617993875").unwrap()),
        ..Default::default()
    });
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(import, body, &options, &mut Decider::default())
    });
    let preview = preview.unwrap();
    assert!(work.used < 20_000_000, "preview work {}", work.used);
    assert_eq!(preview.faces.len(), 19);
    // The rim's volume is 318,005.673 mm3 by OpenCASCADE 8.0.1.1, the same at
    // every integration accuracy from 1e-3 to 1e-9. This test once held 0.5
    // mm3 round a volume that was itself 7 mm3 under that. The triangles come
    // to 318,003.21: they may miss the round faces by the chord target, 0.01
    // mm, and that is what the 2.5 mm3 are.
    let volume = volume(&preview);
    assert!((volume - 318_005.673).abs() < 2.5, "volume {volume}");
    let (coarse, budget) = with_operation_budget(work.used - 1, || {
        preview_tolerant_body(import, body, &options, &mut Decider::default())
    });
    let coarse = coarse.unwrap();
    assert!(!budget.exhausted);
    assert_eq!(coarse.faces.len(), preview.faces.len());
    assert_ne!(coarse.triangles, preview.triangles);
    assert!(coarse.faces.iter().all(|face| !face.triangles.is_empty()));
}

const PERIODIC_CONE: &str = "ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('conical pole'),'2;1');
FILE_NAME('cone.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(0.,0.,0.));
#2=CARTESIAN_POINT('',(0.,0.,1.));
#3=CARTESIAN_POINT('',(1.,0.,1.));
#4=DIRECTION('',(0.,0.,1.));
#5=DIRECTION('',(1.,0.,0.));
#6=AXIS2_PLACEMENT_3D('',#1,#4,#5);
#7=AXIS2_PLACEMENT_3D('',#2,#4,#5);
#8=CONICAL_SURFACE('',#6,0.,0.7853981633974483);
#9=PLANE('',#7);
#10=CIRCLE('',#7,1.);
#11=VERTEX_POINT('',#3);
#12=EDGE_CURVE('',#11,#11,#10,.T.);
#13=ORIENTED_EDGE('',*,*,#12,.T.);
#14=ORIENTED_EDGE('',*,*,#12,.F.);
#15=EDGE_LOOP('',(#13));
#16=EDGE_LOOP('',(#14));
#17=VERTEX_POINT('',#1);
#18=VERTEX_LOOP('',#17);
#19=FACE_OUTER_BOUND('',#15,.T.);
#20=FACE_OUTER_BOUND('',#16,.T.);
#21=FACE_BOUND('',#18,.T.);
#22=ADVANCED_FACE('',(#20,#21),#8,.T.);
#23=ADVANCED_FACE('',(#19),#9,.T.);
#24=CLOSED_SHELL('',(#22,#23));
#25=MANIFOLD_SOLID_BREP('',#24);
#26=( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );
#27=( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#26))
REPRESENTATION_CONTEXT('','') );
#28=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#25),#27);
ENDSEC;
END-ISO-10303-21;";

#[test]
fn a_periodic_conical_face_closes_at_its_declared_vertex() {
    let source = PERIODIC_CONE.as_bytes();
    let import = tolerant::admission::import_step(
        source,
        &sha256_hex(source),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let view = preview_tolerant_body(
        &import,
        0,
        &PreviewOptions::from(&catallax_mesh::MeshOptions::default()),
        &mut Decider::default(),
    )
    .unwrap();
    let lateral = view.faces.iter().find(|face| face.face == "#22").unwrap();
    let mut touches_apex = false;
    for triangle in &view.triangles[lateral.triangles.clone()] {
        for i in triangle.vertices {
            let [x, y, z] = view.positions[i];
            assert!((-1e-12..=1.0 + 1e-12).contains(&z));
            assert!((x.hypot(y) - z).abs() < 1e-12);
            touches_apex |= z.abs() < 1e-12;
        }
    }
    assert!(touches_apex);
    assert!((volume(&view) - std::f64::consts::PI / 3.0).abs() < 0.1);
}

fn cylinder_with_one_rim() -> String {
    PERIODIC_CONE
        .replace(
            "CONICAL_SURFACE('',#6,0.,0.7853981633974483)",
            "CYLINDRICAL_SURFACE('',#6,1.)",
        )
        .replace(
            "ADVANCED_FACE('',(#20,#21),#8,.T.)",
            "ADVANCED_FACE('',(#20),#8,.T.)",
        )
}

#[test]
fn a_native_face_with_no_finite_trim_does_not_hide_its_neighbour() {
    // The valid disk shares its circle with the unbounded cylindrical face.
    let source = cylinder_with_one_rim();
    let source = source.as_bytes();
    let import = tolerant::admission::import_step(
        source,
        &sha256_hex(source),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_tolerant_body(
            &import,
            0,
            &PreviewOptions::default(),
            &mut Decider::default(),
        )
    });
    let preview = preview.unwrap();
    assert!(!work.exhausted);
    let [disk] = preview.faces.as_slice() else {
        panic!("only the planar disk is drawable: {:?}", preview.faces);
    };
    assert_eq!(disk.face, "#23");
    let area: f64 = preview.triangles[disk.triangles.clone()]
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|i| preview.positions[i]);
            assert!([a, b, c].into_iter().all(|p| (p[2] - 1.0).abs() < 1e-12));
            ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5
        })
        .sum();
    assert!(
        (3.0..std::f64::consts::PI).contains(&area),
        "disk area {area}"
    );
    let (refusal, work) = with_operation_budget(0, || {
        preview_tolerant_body(
            &import,
            0,
            &PreviewOptions::default(),
            &mut Decider::default(),
        )
    });
    assert_eq!(refusal.unwrap_err().code, "numbers.operation-budget");
    assert!(work.exhausted);
}

#[test]
fn native_edges_remain_drawable_when_no_face_has_a_finite_trim() {
    let source = cylinder_with_one_rim().replace(
        "ADVANCED_FACE('',(#19),#9,.T.)",
        "ADVANCED_FACE('',(#19),#8,.T.)",
    );
    let source = source.as_bytes();
    let import = tolerant::admission::import_step(
        source,
        &sha256_hex(source),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let view = preview_tolerant_body(
        &import,
        0,
        &PreviewOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(view.triangles.is_empty());
    let [edge] = view.edges.as_slice() else {
        panic!("the two faces share one drawable edge");
    };
    assert_eq!(edge.edge, "#12");
    assert_eq!(edge.vertices.first(), edge.vertices.last());
    let length: f64 = edge
        .vertices
        .windows(2)
        .map(|pair| {
            let [a, b] = [view.positions[pair[0]], view.positions[pair[1]]];
            ((a[0] - b[0]).hypot(a[1] - b[1])).hypot(a[2] - b[2])
        })
        .sum();
    assert!(
        (6.2..std::f64::consts::TAU).contains(&length),
        "rim length {length}"
    );
}

/// A ball cut flat above, below and on one side. The seam of its round face
/// starts where the top cut's edge does, and there it runs through the side cut.
/// With the two cuts' circles started a quarter turn round, the seam is clear
/// and the side cut lies a whole turn away from the band that is drawn.
#[test]
fn a_round_face_draws_with_an_opening_on_its_seam() {
    for across in [[1., 0., 0.], [0., 1., 0.]] {
        a_ball_with_three_cuts_draws_whole(across);
    }
}

fn a_ball_with_three_cuts_draws_whole(across: [f64; 3]) {
    let mut lines: Vec<String> = Vec::new();
    let mut add = |entity: String| {
        lines.push(entity);
        lines.len()
    };
    let mut frame = |at: [f64; 3], axis: [f64; 3], across: [f64; 3]| {
        let ids = [
            ("CARTESIAN_POINT", at),
            ("DIRECTION", axis),
            ("DIRECTION", across),
        ]
        .map(|(kind, v)| add(format!("{kind}('',({:?},{:?},{:?}))", v[0], v[1], v[2])));
        let start: [f64; 3] = std::array::from_fn(|i| at[i] + 3. * across[i]);
        let start = add(format!(
            "CARTESIAN_POINT('',({:?},{:?},{:?}))",
            start[0], start[1], start[2]
        ));
        let placement = add(format!(
            "AXIS2_PLACEMENT_3D('',#{},#{},#{})",
            ids[0], ids[1], ids[2]
        ));
        (placement, start)
    };
    let cuts = [
        frame([0., 0., 4.], [0., 0., 1.], across),
        frame([0., 0., -4.], [0., 0., -1.], across),
        frame([4., 0., 0.], [1., 0., 0.], [0., 1., 0.]),
    ];
    let centre = frame([0., 0., 0.], [0., 0., 1.], [1., 0., 0.]).0;
    let mut bounds = Vec::new();
    let mut faces = Vec::new();
    for (placement, start) in cuts {
        let vertex = add(format!("VERTEX_POINT('',#{start})"));
        let circle = add(format!("CIRCLE('',#{placement},3.)"));
        let edge = add(format!("EDGE_CURVE('',#{vertex},#{vertex},#{circle},.T.)"));
        let mut bound = |sense: &str| {
            let oriented = add(format!("ORIENTED_EDGE('',*,*,#{edge},{sense})"));
            let ring = add(format!("EDGE_LOOP('',(#{oriented}))"));
            add(format!("FACE_BOUND('',#{ring},.T.)"))
        };
        let (flat, round) = (bound(".T."), bound(".F."));
        bounds.push(format!("#{round}"));
        let plane = add(format!("PLANE('',#{placement})"));
        faces.push(add(format!("ADVANCED_FACE('',(#{flat}),#{plane},.T.)")));
    }
    let sphere = add(format!("SPHERICAL_SURFACE('',#{centre},5.)"));
    let ball = add(format!(
        "ADVANCED_FACE('',({}),#{sphere},.T.)",
        bounds.join(",")
    ));
    faces.push(ball);
    let faces: Vec<String> = faces.iter().map(|face| format!("#{face}")).collect();
    let shell = add(format!("CLOSED_SHELL('',({}))", faces.join(",")));
    add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    let unit = add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))".into());
    add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit}))\
         REPRESENTATION_CONTEXT('',''))"
    ));
    let mut source =
        String::from("ISO-10303-21;HEADER;FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));ENDSEC;DATA;\n");
    for (i, line) in lines.iter().enumerate() {
        source.push_str(&format!("#{}={line};\n", i + 1));
    }
    source.push_str("ENDSEC;END-ISO-10303-21;");
    let import = tolerant::admission::import_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.02").unwrap(),
        angular_deviation: None,
        max_vertices: 20_000,
    };
    let preview = preview_tolerant_body(&import, 0, &options, &mut Decider::default()).unwrap();
    let area: f64 = preview
        .triangles
        .iter()
        .filter(|triangle| triangle.face == format!("#{ball}"))
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| preview.positions[index]);
            let [u, v]: [[f64; 3]; 2] = [b, c].map(|p| std::array::from_fn(|i| p[i] - a[i]));
            (u[1] * v[2] - u[2] * v[1])
                .hypot(u[2] * v[0] - u[0] * v[2])
                .hypot(u[0] * v[1] - u[1] * v[0])
                * 0.5
        })
        .sum();
    // Each cut takes a cap one deep off the ball's 100 pi.
    let expected = 70. * std::f64::consts::PI;
    assert!(
        (area / expected - 1.).abs() < 0.02,
        "{area} is not {expected} with the cuts started toward {across:?}"
    );
}
