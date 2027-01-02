//! Imported source preview, shared boundaries, trimming and resource limits.

#[path = "common/drawing.rs"]
mod drawing;

use catallax_import::tolerant::opened::open_step;
use catallax_import::{Surface, read_step, sha256_hex};
use catallax_mesh::{PreviewMesh, PreviewOptions};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::Tolerance;
use std::collections::{BTreeMap, BTreeSet};

const SOURCE: &[u8] = include_bytes!("../../catallax-import/tests/fixtures/spline-roof.step");

#[test]
fn previews_a_weighted_imported_face_with_shared_edges_and_source_picking() {
    let options = PreviewOptions::default();
    let first = drawing::of_file(SOURCE, &options, &mut Decider::default()).unwrap();
    let second = drawing::of_file(SOURCE, &options, &mut Decider::default()).unwrap();
    assert_eq!(first, second);
    let source = read_step(SOURCE).unwrap();
    let roof = source.solids[0]
        .faces
        .iter()
        .find(|f| matches!(f.surface, Surface::BSpline(_)))
        .unwrap();
    let region = first.faces.iter().find(|f| f.face == roof.name).unwrap();
    let center = first
        .positions
        .iter()
        .position(|p| {
            (p[0] - 0.5).abs() < 1e-9 && (p[1] - 0.5).abs() < 1e-9 && (p[2] - 1.1).abs() < 1e-9
        })
        .unwrap();
    assert!(
        first.triangles[region.triangles.clone()]
            .iter()
            .any(|t| t.vertices.contains(&center))
    );
    let mut uses = BTreeMap::<_, BTreeSet<_>>::new();
    let mut counts = BTreeMap::new();
    for triangle in &first.triangles {
        let p = triangle.vertices.map(|i| first.positions[i]);
        let a: [f64; 3] = std::array::from_fn(|i| p[1][i] - p[0][i]);
        let b: [f64; 3] = std::array::from_fn(|i| p[2][i] - p[0][i]);
        let normal: [f64; 3] = std::array::from_fn(|i| {
            a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
        });
        let outward = (0..3)
            .map(|i| normal[i] * ((p[0][i] + p[1][i] + p[2][i]) / 3.0 - 0.5))
            .sum::<f64>();
        assert!(outward > 0.0);
        for i in 0..3 {
            let (a, b) = (triangle.vertices[i], triangle.vertices[(i + 1) % 3]);
            let key = (a.min(b), a.max(b));
            *counts.entry(key).or_insert(0usize) += 1;
            uses.entry(key).or_default().insert(triangle.face.as_str());
        }
    }
    assert!(counts.values().all(|&n| n == 2));
    for edge in &first.edges {
        let expected: BTreeSet<_> = source.solids[0]
            .faces
            .iter()
            .filter(|f| {
                f.loops
                    .iter()
                    .flat_map(|lp| &lp.edges)
                    .any(|e| e.edge == edge.edge)
            })
            .map(|f| f.name.as_str())
            .collect();
        for pair in edge.vertices.windows(2) {
            assert_eq!(
                uses[&(pair[0].min(pair[1]), pair[0].max(pair[1]))],
                expected
            );
        }
    }
}

fn flat_roof_with_hole() -> Vec<u8> {
    let source = std::str::from_utf8(SOURCE)
        .unwrap()
        .replace("1.25", "1.0")
        .replace("(1.,2.,1.)", "(1.,1.,1.)");
    let parsed = read_step(source.as_bytes()).unwrap();
    let roof = parsed.solids[0]
        .faces
        .iter()
        .find(|f| matches!(f.surface, Surface::BSpline(_)))
        .unwrap();
    let mut records = Vec::new();
    let mut add = |s: String| {
        let id = 10000 + records.len();
        records.push(format!("#{id}={s};\n"));
        id
    };
    let coordinates = [[0.25, 0.25], [0.75, 0.25], [0.75, 0.75], [0.25, 0.75]];
    let mut points = Vec::new();
    let mut vertices = Vec::new();
    for [x, y] in coordinates {
        let p = add(format!("CARTESIAN_POINT('',({x},{y},1.))"));
        points.push(p);
        vertices.push(add(format!("VERTEX_POINT('',#{p})")));
    }
    let mut edges = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let direction = add(format!(
            "DIRECTION('',({},{},0.))",
            coordinates[j][0] - coordinates[i][0],
            coordinates[j][1] - coordinates[i][1]
        ));
        let vector = add(format!("VECTOR('',#{direction},1.)"));
        let line = add(format!("LINE('',#{},#{vector})", points[i]));
        let edge = add(format!(
            "EDGE_CURVE('',#{},#{},#{line},.T.)",
            vertices[i], vertices[j]
        ));
        edges.push(add(format!("ORIENTED_EDGE('',*,*,#{edge},.T.)")));
    }
    let lp = add(format!(
        "EDGE_LOOP('',({}))",
        edges
            .iter()
            .map(|i| format!("#{i}"))
            .collect::<Vec<_>>()
            .join(",")
    ));
    let hole = add(format!("FACE_BOUND('',#{lp},.F.)"));
    let line = source
        .lines()
        .find(|l| l.starts_with(&format!("{}=", roof.name)))
        .unwrap();
    let changed = line.replacen("),#", &format!(",#{hole}),#"), 1);
    let mut source = source.replace(line, &changed);
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &records.concat());
    // Nothing lines the hole, so the faces enclose nothing.
    source
        .replace("CLOSED_SHELL(", "OPEN_SHELL(")
        .replace(
            "MANIFOLD_SOLID_BREP('weighted spline roof',#118)",
            "SHELL_BASED_SURFACE_MODEL('',(#118))",
        )
        .replace("ADVANCED_BREP_", "MANIFOLD_SURFACE_")
        .into_bytes()
}

#[test]
fn trims_a_hole_and_respects_reversed_bound_orientation() {
    let source = flat_roof_with_hole();
    let preview =
        drawing::of_file(&source, &PreviewOptions::default(), &mut Decider::default()).unwrap();
    let file = read_step(SOURCE).unwrap();
    let roof = file.solids[0]
        .faces
        .iter()
        .find(|f| matches!(f.surface, Surface::BSpline(_)))
        .unwrap();
    let mut area = 0.0;
    for triangle in preview.triangles.iter().filter(|t| t.face == roof.name) {
        let p = triangle.vertices.map(|i| preview.positions[i]);
        let center: [f64; 2] = std::array::from_fn(|i| p.iter().map(|p| p[i] / 3.0).sum());
        assert!(!(center[0] > 0.25 && center[0] < 0.75 && center[1] > 0.25 && center[1] < 0.75));
        area += ((p[1][0] - p[0][0]) * (p[2][1] - p[0][1])
            - (p[1][1] - p[0][1]) * (p[2][0] - p[0][0]))
            * 0.5;
    }
    assert!((area - 0.75).abs() < 1e-10);
}

#[test]
fn honors_work_and_vertex_limits_without_a_partial_preview() {
    let options = PreviewOptions {
        max_vertices: 7,
        ..PreviewOptions::default()
    };
    assert!(drawing::of_file(SOURCE, &options, &mut Decider::default()).is_err());
    let mut dec = Decider::default();
    let opened = drawing::unproved(SOURCE);
    let (result, work) = with_operation_budget(10, || {
        drawing::of_opened(&opened, 0, &PreviewOptions::default(), &mut dec)
    });
    assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
    assert!(work.used <= 10);
}

#[test]
fn a_line_that_misses_its_corners_says_by_how_much() {
    // #111 is above the roof, so the line runs beside the corners it should join, 1.25
    // over the roof and 0.5 beside the wall. The box is drawn closed through the corners.
    // The edge says how far its line is from its faces, and each corner how far it is
    // from the line.
    let source = std::str::from_utf8(SOURCE)
        .unwrap()
        .replace("#21=LINE('',#1,#20);", "#21=LINE('',#111,#20);");
    let mut dec = Decider::default();
    let opened = drawing::unproved(source.as_bytes());
    let solid = opened.solid(0, &mut dec).unwrap();
    let edge = solid.edges.iter().find(|(name, _)| name == "#22").unwrap();
    let edge = solid.model.edge(edge.1.unwrap());
    let says = |stated: &Option<Tolerance>, missed: f64| {
        let stated = stated.as_ref().unwrap().mm().to_f64_nearest();
        assert!(
            (missed..missed + 1e-6).contains(&stated),
            "{stated} for {missed}"
        );
    };
    says(&edge.tolerance, 1.25);
    for corner in [edge.start, edge.end] {
        let corner = solid.model.vertex(corner.unwrap());
        says(&corner.tolerance, 0.5f64.hypot(1.25));
    }
    let drawn = drawing::of_opened(&opened, 0, &PreviewOptions::default(), &mut dec).unwrap();
    assert!(drawn.omitted.is_empty());
}

/// The roof written in two halves, each with a row of controls of its own where they
/// meet, and the middle of those rows as far apart as asked. The knot there is written
/// twice, once more than two halves need, and a row between them that is on neither.
fn torn_roof(apart: f64) -> Vec<u8> {
    let at = |x: f64, y: f64, z: f64| format!("CARTESIAN_POINT('',({x:?},{y:?},{z:?}));\n");
    let middle = 7.0 / 6.0;
    let rows = [
        (0.25, 1.0 / 3.0, middle),
        (0.5, 0.5, middle - apart / 2.0),
        (0.5, 9.0, 9.0),
        (0.5, 0.5, middle + apart / 2.0),
        (0.75, 2.0 / 3.0, middle),
    ];
    let mut points = String::new();
    let mut names = vec!["(#107,#108,#109)".to_owned()];
    for (i, (side, x, z)) in rows.into_iter().enumerate() {
        let id = 10000 + 3 * i;
        points += &format!("#{id}={}", at(side, 0.0, 1.0));
        points += &format!("#{}={}", id + 1, at(x, 0.5, z));
        points += &format!("#{}={}", id + 2, at(side, 1.0, 1.0));
        names.push(format!("(#{id},#{},#{})", id + 1, id + 2));
    }
    names.push("(#113,#114,#115)".to_owned());
    let mut source = String::from_utf8(SOURCE.to_vec()).unwrap();
    for (old, new) in [
        (
            "((#107,#108,#109),(#110,#111,#112),(#113,#114,#115))",
            format!("({})", names.join(",")).as_str(),
        ),
        (
            "(3,3),(3,3),(0.1,0.9),(0.2,0.8)",
            "(3,3,1,3),(3,3),(0.1,0.5,0.5,0.9),(0.2,0.8)",
        ),
        (
            "((1.,1.,1.),(1.,2.,1.),(1.,1.,1.))",
            "((1.,1.,1.),(1.,1.5,1.),(1.,1.5,1.),(1.,1.5,1.),(1.,1.5,1.),(1.,1.5,1.),(1.,1.,1.))",
        ),
    ] {
        assert_eq!(source.matches(old).count(), 1, "{old}");
        source = source.replace(old, new);
    }
    source.insert_str(source.rfind("ENDSEC;").unwrap(), &points);
    source.into_bytes()
}

#[test]
fn a_surface_with_a_hairline_tear_is_drawn_whole_and_says_how_far_it_is_off() {
    // The halves meet at 1.1 mm in the middle of the roof.
    let apart = 4e-3;
    let (off, positions) = torn_roof_drawn(apart);
    assert!((0.3 * apart..apart).contains(&off), "{off}");
    let top = highest(&positions, |_| true);
    assert!((top - 1.1).abs() < 1e-9, "{top}");
}

/// How far the roof says it is off, and the points it is drawn with.
fn torn_roof_drawn(apart: f64) -> (f64, Vec<[f64; 3]>) {
    let mut dec = Decider::default();
    let source = torn_roof(apart);
    let opened = drawing::unproved(&source);
    let solid = opened.solid(0, &mut dec).unwrap();
    let roof = (solid.faces.iter()).find(|(name, _)| name == "#117");
    let face = solid.model.face(roof.unwrap().1);
    let off = face.tolerance.as_ref().unwrap().mm().to_f64_nearest();
    let drawn = drawing::of_opened(&opened, 0, &PreviewOptions::default(), &mut dec).unwrap();
    assert!(drawn.omitted.is_empty(), "{:?}", drawn.omitted);
    (off, drawn.positions)
}

fn highest(positions: &[[f64; 3]], of: impl Fn(&[f64; 3]) -> bool) -> f64 {
    (positions.iter().filter(|p| of(p))).fold(f64::NEG_INFINITY, |top, p| top.max(p[2]))
}

#[test]
fn both_sides_of_a_tear_are_drawn_however_wide_it_is() {
    for apart in [0.02, 0.1, 2.0] {
        let (off, positions) = torn_roof_drawn(apart);
        assert!((off - apart).abs() < 1e-9 * apart, "{off} for {apart}");
        // The middle of the row a side ends on carries 0.6 of the weight there, so each
        // side ends 0.3 of the distance from where the whole roof is highest.
        let top = highest(&positions, |_| true);
        assert!(
            (top - (1.1 + 0.3 * apart)).abs() < 0.02,
            "{top} for {apart}"
        );
        // The low side ends under the borders of the roof once the tear is wide.
        let end = 1.1 - 0.3 * apart;
        let low = if end > 1.0 {
            highest(&positions, |p| p[0] < 0.499)
        } else {
            let middle = |x: f64| (x - 0.5).abs() < 0.1;
            (positions.iter())
                .filter(|p| middle(p[0]) && middle(p[1]) && p[2] > 0.2)
                .fold(f64::INFINITY, |low, p| low.min(p[2]))
        };
        assert!((low - end).abs() < 0.02, "{low} for {apart}");
    }
}

/// A flat sheet with a step in it, that jumps from one height to the other along a knot.
/// So do the two edges that go across. The sheet is written as one set off by `lift` from
/// another that lies as much lower.
fn torn_sheet(step: f64, lift: f64) -> Vec<u8> {
    let edge = |a, b, c, d| {
        format!(
            "=B_SPLINE_CURVE_WITH_KNOTS('',1,(#{a},#{b},#{c},#{d}),.UNSPECIFIED.,.F.,.F.,(2,2,2),(0.,0.5,1.),.UNSPECIFIED.);"
        )
    };
    let mut points = String::new();
    let mut point = |id: usize, x: f64, y: f64, z: f64| {
        points += &format!("\n#{id}=CARTESIAN_POINT('',({x:?},{y:?},{z:?}));");
    };
    for (row, (x, z)) in [(0.0, 0.0), (1.0, 0.0), (1.0, step), (2.0, step)]
        .into_iter()
        .enumerate()
    {
        for (side, y) in [0.0, 3.0].into_iter().enumerate() {
            point(50 + 2 * row + side, x, y, z - lift);
            if matches!(row, 1 | 2) {
                point(38 + 2 * row + side, x, y, z);
            }
        }
    }
    let mut source =
        include_str!("../../catallax-import/tests/fixtures/surface-square.step").to_owned();
    for (old, new) in [
        ("(2.,0.,0.)", format!("(2.,0.,{step:?})")),
        ("(2.,3.,0.)", format!("(2.,3.,{step:?})")),
        ("=LINE('',#1,#14);", edge(1, 40, 42, 2)),
        ("=LINE('',#4,#14);", edge(4, 41, 43, 3)),
        (
            "=PLANE('',#8);",
            format!(
                "=OFFSET_SURFACE('',#44,{lift:?},.F.);\n#44=B_SPLINE_SURFACE_WITH_KNOTS('',1,1,((#50,#51),(#52,#53),(#54,#55),(#56,#57)),.UNSPECIFIED.,.F.,.F.,.F.,(2,2,2),(2,2),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);{points}"
            ),
        ),
    ] {
        assert_eq!(source.matches(old).count(), 1, "{old}");
        source = source.replace(old, &new);
    }
    source.into_bytes()
}

fn area_of<F, E>(drawn: &PreviewMesh<F, E>) -> f64 {
    (drawn.triangles.iter())
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|i| drawn.positions[i]);
            let [p, q]: [[f64; 3]; 2] = [b, c].map(|end| std::array::from_fn(|i| end[i] - a[i]));
            let across: [f64; 3] = std::array::from_fn(|i| {
                p[(i + 1) % 3] * q[(i + 2) % 3] - p[(i + 2) % 3] * q[(i + 1) % 3]
            });
            0.5 * across.iter().map(|x| x * x).sum::<f64>().sqrt()
        })
        .sum()
}

#[test]
fn a_sheet_torn_with_its_edges_is_drawn_with_the_way_across() {
    for step in [0.05, 1.0, 40.0] {
        let mut dec = Decider::default();
        let source = torn_sheet(step, 0.0);
        let drawn = drawing::of_file(&source, &PreviewOptions::default(), &mut dec).unwrap();
        assert!(drawn.omitted.is_empty(), "{step}: {:?}", drawn.omitted);
        let area = area_of(&drawn);
        // Two halves of 1 by 3, and the way from one height to the other. An edge is drawn
        // within an eighth of the chord target, 0.01 mm, and a chord that cuts a corner by
        // that much is shorter by no more than that.
        let whole = 6.0 + 3.0 * step;
        let cut = 3.0 * 2.0 * 0.01 / 8.0;
        assert!(
            (whole - cut..whole + 1e-9).contains(&area),
            "{area} for {whole}"
        );
    }
}

#[test]
fn a_sheet_set_off_from_a_torn_one_is_drawn_and_says_how_far_it_may_be_off() {
    let (step, lift) = (1.0, 0.25);
    let mut dec = Decider::default();
    let source = torn_sheet(step, lift);
    let opened = drawing::unproved(&source);
    let solid = opened.solid(0, &mut dec).unwrap();
    let off = |(_, face): &(String, _)| {
        let tolerance = &solid.model.face(*face).tolerance;
        tolerance.as_ref().unwrap().mm().to_f64_nearest()
    };
    // The way across looks along the sheet: what is set off from it is that much farther
    // from the edges of either side.
    let most = solid.faces.iter().map(off).fold(0.0, f64::max);
    assert!(most >= step + lift, "{most}");
    let drawn = drawing::of_opened(&opened, 0, &PreviewOptions::default(), &mut dec).unwrap();
    assert!(drawn.omitted.is_empty(), "{:?}", drawn.omitted);
    // Either half lies where its own edges are, and the way across goes straight from one
    // to the other.
    let near = |a: f64, b: f64| (a - b).abs() < 1e-6;
    for &[x, y, z] in &drawn.positions {
        let halves = near(z, 0.0) && x < 1.0 + 1e-6 || near(z, step) && x > 1.0 - 1e-6;
        let across = near(x, 1.0) && (-1e-6..step + 1e-6).contains(&z);
        let edge = near(y, 0.0) || near(y, 3.0);
        assert!(halves || across || edge, "{x} {y} {z}");
    }
    let (area, whole) = (area_of(&drawn), 6.0 + 3.0 * step);
    let cut = 3.0 * 2.0 * 0.01 / 8.0;
    assert!((whole - cut..whole + 1e-9).contains(&area), "{area}");
    assert!(drawn.triangles.len() < 2000, "{}", drawn.triangles.len());
}

/// A sheet with a crest across its middle that fades out before its edges, 2 by 3. The
/// two sides of the crest are `heights` high there. It is written as one set off by
/// `lift` from another, so either side of the crest is moved along its own normal.
fn crested_sheet(heights: [f64; 2], lift: f64) -> Vec<u8> {
    let rows = [(0.0, 0.0), (0.5, 0.0), (1.0, heights[0])];
    let back = [(1.0, heights[1]), (1.5, 0.0), (2.0, 0.0)];
    let mut points = String::new();
    let mut net = Vec::new();
    for (row, (x, z)) in rows.into_iter().chain(back).enumerate() {
        let ids = (0..5u8).map(|column| {
            let id = 50 + 5 * row + usize::from(column);
            let (y, z) = (0.75 * f64::from(column), if column == 2 { z } else { 0.0 });
            points += &format!("\n#{id}=CARTESIAN_POINT('',({x:?},{y:?},{:?}));", z - lift);
            format!("#{id}")
        });
        net.push(format!("({})", ids.collect::<Vec<_>>().join(",")));
    }
    let source = include_str!("../../catallax-import/tests/fixtures/surface-square.step");
    let old = "=PLANE('',#8);";
    assert_eq!(source.matches(old).count(), 1);
    source
        .replace(
            old,
            &format!(
                "=OFFSET_SURFACE('',#44,{lift:?},.F.);\n#44=B_SPLINE_SURFACE_WITH_KNOTS('',2,4,({}),.UNSPECIFIED.,.F.,.F.,.F.,(3,3,3),(5,5),(0.,0.5,1.),(0.,1.),.UNSPECIFIED.);{points}",
                net.join(",")
            ),
        )
        .into_bytes()
}

/// How much is between a part of a sheet and the ground.
fn below(corners: [[f64; 3]; 3]) -> f64 {
    let [a, b, c] = corners;
    let ground = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
    ground * (a[2] + b[2] + c[2]) / 6.0
}

/// What is set off from a sheet with a corner or a tear in it breaks off there. It is
/// drawn whole, with the straight way from one side to the other.
#[test]
fn a_sheet_that_breaks_off_along_a_line_is_drawn_whole() {
    const FINE: i32 = 200;
    let lift = 0.5;
    for (heights, chord) in [
        ([1.0, 1.0], "0.01"),
        ([1.0, 1.0], "0.1"),
        ([1.0, 1.05], "0.01"),
        ([1.0, 2.0], "0.01"),
        ([1.0, 2.0], "0.1"),
    ] {
        // From its middle out, one side is `6 t^2 (1 - t)^2` of its height at the crest and
        // falls off with the square of the way to its far edge.
        let point = |side: usize, away: f64, t: f64| {
            let (part, height) = (1.0 - away, heights[side]);
            let own = 6.0 * (t * (1.0 - t)).powi(2) * height;
            let out = if side == 0 { 1.0 } else { -1.0 };
            let across = 2.0 * part * own * out;
            let steep = 12.0 * t * (1.0 - t) * (1.0 - 2.0 * t) * height * part * part / 3.0;
            let long = across.hypot(steep).hypot(1.0);
            [
                1.0 - out * away - lift * across / long,
                3.0 * t - lift * steep / long,
                part * part * own - lift + lift / long,
            ]
        };
        let mut whole = 0.0;
        for i in 0..FINE {
            for part in 0..3 {
                for j in 0..FINE {
                    let at = |i: i32, j: i32| {
                        let [along, t] = [i, j].map(|step| f64::from(step) / f64::from(FINE));
                        let [a, b] = [point(0, 0.0, t), point(1, 0.0, t)];
                        match part {
                            0 => point(0, 1.0 - along, t),
                            1 => std::array::from_fn(|k| a[k] + (b[k] - a[k]) * along),
                            _ => point(1, along, t),
                        }
                    };
                    let [a, b] = [at(i, j), at(i + 1, j)];
                    let [c, d] = [at(i + 1, j + 1), at(i, j + 1)];
                    whole += below([a, b, c]) + below([a, c, d]);
                }
            }
        }
        let mut dec = Decider::default();
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..PreviewOptions::default()
        };
        let source = crested_sheet(heights, lift);
        let drawn = drawing::of_file(&source, &options, &mut dec).unwrap();
        assert!(drawn.omitted.is_empty(), "{heights:?}: {:?}", drawn.omitted);
        let corners = drawn.triangles.iter().map(|triangle| triangle.vertices);
        let own: f64 = (corners.clone())
            .map(|corners| below(corners.map(|i| drawn.positions[i])))
            .sum();
        let off = 6.0 * chord.parse::<f64>().unwrap();
        assert!((own - whole).abs() < off, "{heights:?}: {own} for {whole}");
        // It is open along its own four edges only.
        let mut sides = std::collections::BTreeMap::new();
        for [a, b, c] in corners {
            for (a, b) in [(a, b), (b, c), (c, a)] {
                *sides.entry((a.min(b), a.max(b))).or_insert(0) += 1;
            }
        }
        for ((a, b), count) in sides {
            let on_edge = [a, b].iter().all(|at| {
                let [x, y, z] = drawn.positions[*at];
                z.abs() < 1e-6 && (x * (2.0 - x) * y * (3.0 - y)).abs() < 1e-5
            });
            assert!(count == 2 || count == 1 && on_edge, "{heights:?}: {a} {b}");
        }
    }
}

/// A flat arch swept sideways in its own plane. Where the arch runs the way it is swept,
/// a third along, the sheet folds back over itself.
fn folded_sheet() -> Vec<u8> {
    let spline = |a, b, c| {
        format!(
            "=B_SPLINE_CURVE_WITH_KNOTS('',2,(#{a},#{b},#{c}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.);"
        )
    };
    let mut source =
        include_str!("../../catallax-import/tests/fixtures/surface-square.step").to_owned();
    for (old, new) in [
        ("(2.,0.,0.)", "(10.,0.,0.)".to_owned()),
        ("(2.,3.,0.)", "(13.,2.,0.)".to_owned()),
        ("(0.,3.,0.)", "(3.,2.,0.)".to_owned()),
        ("(0.,1.,0.)", "(3.,2.,0.)".to_owned()),
        ("=LINE('',#1,#14);", spline(1, 40, 2)),
        ("=LINE('',#4,#14);", spline(4, 41, 3)),
        (
            "=PLANE('',#8);",
            "=B_SPLINE_SURFACE_WITH_KNOTS('',2,1,((#1,#4),(#40,#41),(#2,#3)),.UNSPECIFIED.,.F.,.F.,.F.,(3,3),(2,2),(0.,1.),(0.,1.),.UNSPECIFIED.);\n#40=CARTESIAN_POINT('',(5.,10.,0.));\n#41=CARTESIAN_POINT('',(8.,12.,0.));"
                .to_owned(),
        ),
    ] {
        assert_eq!(source.matches(old).count(), 1, "{old}");
        source = source.replace(old, &new);
    }
    source.into_bytes()
}

#[test]
fn a_flat_sheet_that_folds_over_itself_is_drawn_on_both_sides_of_the_fold() {
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.001").unwrap(),
        ..PreviewOptions::default()
    };
    let mut dec = Decider::default();
    let source = folded_sheet();
    let opened = open_step(
        &source,
        &sha256_hex(&source),
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    assert!(opened.gaps(0).is_some());
    let drawn = drawing::of_opened(&opened, 0, &options, &mut dec).unwrap();
    assert!(drawn.omitted.is_empty(), "{:?}", drawn.omitted);
    // One side faces up and the other down. The arch goes (10, 20 - 40 t) and the sweep
    // (3, 2), so a strip of the sheet has the area 120 t - 40: -20/3 before the fold and
    // 80/3 after it.
    let mut sides = [0.0; 2];
    for triangle in &drawn.triangles {
        let [a, b, c] = triangle.vertices.map(|i| drawn.positions[i]);
        let area = ((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) * 0.5;
        sides[usize::from(area < 0.0)] += area;
    }
    for (side, area) in sides.into_iter().zip([80.0 / 3.0, -20.0 / 3.0]) {
        assert!((side - area).abs() < 0.02, "{side} for {area}");
    }
}

fn concave_prism(notch_y: f64, reversed: bool) -> Vec<u8> {
    let mut records = Vec::new();
    let mut add = |s: String| {
        let id = records.len() + 1;
        records.push(format!("#{id}={s};\n"));
        id
    };
    let mut outline = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 1.0],
        [0.5, 1.0],
        [0.5, notch_y],
        [0.0, notch_y],
    ];
    if reversed {
        outline.reverse();
    }
    let coordinates: Vec<_> = [0.0, 1.0]
        .into_iter()
        .flat_map(|z| outline.iter().map(move |&[x, y]| [x, y, z]))
        .collect();
    let points: Vec<_> = coordinates
        .iter()
        .map(|[x, y, z]| add(format!("CARTESIAN_POINT('',({x},{y},{z}))")))
        .collect();
    let vertices: Vec<_> = points
        .iter()
        .map(|p| add(format!("VERTEX_POINT('',#{p})")))
        .collect();
    let mut shared = BTreeMap::new();
    let mut faces = Vec::new();
    let caps = [0usize, 6].map(|offset| (offset..offset + 6).collect::<Vec<_>>());
    let sides = (0..6).map(|i| vec![i, (i + 1) % 6, (i + 1) % 6 + 6, i + 6]);
    for polygon in caps.into_iter().chain(sides) {
        let mut oriented = Vec::new();
        for i in 0..polygon.len() {
            let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
            let key = (a.min(b), a.max(b));
            let edge = *shared.entry(key).or_insert_with(|| {
                let (a, b) = key;
                let [dx, dy, dz] = std::array::from_fn(|i| coordinates[b][i] - coordinates[a][i]);
                let direction = add(format!("DIRECTION('',({dx},{dy},{dz}))"));
                let vector = add(format!("VECTOR('',#{direction},1.)"));
                let line = add(format!("LINE('',#{},#{vector})", points[a]));
                add(format!(
                    "EDGE_CURVE('',#{},#{},#{line},.T.)",
                    vertices[a], vertices[b]
                ))
            });
            let sense = if a < b { "T" } else { "F" };
            oriented.push(add(format!("ORIENTED_EDGE('',*,*,#{edge},.{sense}.)")));
        }
        let refs = |ids: &[usize]| {
            ids.iter()
                .map(|id| format!("#{id}"))
                .collect::<Vec<_>>()
                .join(",")
        };
        let lp = add(format!("EDGE_LOOP('',({}))", refs(&oriented)));
        let bound = add(format!("FACE_OUTER_BOUND('',#{lp},.T.)"));
        let a = coordinates[polygon[0]];
        let b = coordinates[polygon[1]];
        let c = coordinates[*polygon.last().unwrap()];
        let u: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
        let v: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
        let n: [f64; 3] = std::array::from_fn(|i| {
            u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3]
        });
        // Cap charts keep the witness midpoint at (0.5, 0.5).
        let (n, u) = if polygon.len() == 6 {
            ([0.0, 0.0, 1.0], [1.0, 0.0, 0.0])
        } else {
            (n, u)
        };
        let normal = add(format!("DIRECTION('',({},{},{}))", n[0], n[1], n[2]));
        let reference = add(format!("DIRECTION('',({},{},{}))", u[0], u[1], u[2]));
        let origin = if polygon.len() == 6 {
            add(format!("CARTESIAN_POINT('',(0.,0.,{}))", a[2]))
        } else {
            points[polygon[0]]
        };
        let frame = add(format!(
            "AXIS2_PLACEMENT_3D('',#{origin},#{normal},#{reference})"
        ));
        let plane = add(format!("PLANE('',#{frame})"));
        faces.push(add(format!("ADVANCED_FACE('',(#{bound}),#{plane},.T.)")));
    }
    let face_refs = faces
        .iter()
        .map(|id| format!("#{id}"))
        .collect::<Vec<_>>()
        .join(",");
    let shell = add(format!("CLOSED_SHELL('',({face_refs}))"));
    let solid = add(format!("MANIFOLD_SOLID_BREP('concave prism',#{shell})"));
    let unit = add("(LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.))".into());
    let context = add(format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{unit})) REPRESENTATION_CONTEXT('',''))"
    ));
    add(format!(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('',(#{solid}),#{context})"
    ));
    format!(
        "ISO-10303-21;\nHEADER;\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n{}ENDSEC;\nEND-ISO-10303-21;\n",
        records.concat()
    )
    .into_bytes()
}

fn assert_concave_prism_shared_edges(notch_y: f64) {
    for reversed in [false, true] {
        let source = concave_prism(notch_y, reversed);
        let preview =
            drawing::of_file(&source, &PreviewOptions::default(), &mut Decider::default()).unwrap();
        let file = read_step(&source).unwrap();
        for edge in &preview.edges {
            let incident: BTreeSet<_> = file.solids[0]
                .faces
                .iter()
                .filter(|face| {
                    face.loops
                        .iter()
                        .flat_map(|lp| &lp.edges)
                        .any(|e| e.edge == edge.edge)
                })
                .map(|face| face.name.as_str())
                .collect();
            assert_eq!(incident.len(), 2);
            for pair in edge.vertices.windows(2) {
                for face in &incident {
                    let uses = preview
                        .triangles
                        .iter()
                        .filter(|t| t.face == *face)
                        .filter(|t| t.vertices.contains(&pair[0]) && t.vertices.contains(&pair[1]))
                        .count();
                    assert_eq!(
                        uses, 1,
                        "edge {} segment {pair:?}, face {face}, notch {notch_y}, reversed {reversed}",
                        edge.edge
                    );
                }
            }
        }
    }
}

#[test]
fn rectangle_seed_at_concave_trim_vertex_preserves_shared_indices() {
    assert_concave_prism_shared_edges(0.5);
}

#[test]
fn rectangle_seed_on_concave_trim_segment_preserves_shared_indices() {
    assert_concave_prism_shared_edges(0.25);
}

/// A strip 0.23 mm wide that goes four times round a radius of 2.6 mm and ends on a slant,
/// as the crest of a thread runs out. Its sides cross the round of the strip on both hands,
/// and two triangles that share such a side must not be turned so that one lies on the other.
#[test]
fn the_crest_of_a_thread_is_drawn_without_folds() {
    let source = include_bytes!("fixtures/thread-crest-with-slanted-ends.step");
    for chord in ["0.1", "0.3"] {
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..PreviewOptions::default()
        };
        let drawn = drawing::of_file(source, &options, &mut Decider::default()).unwrap();
        assert!(drawn.omitted.is_empty(), "{:?}", drawn.omitted);
        let normals: Vec<[f64; 3]> = (drawn.triangles.iter())
            .map(|triangle| {
                let [a, b, c] = triangle.vertices.map(|v| drawn.positions[v]);
                let [u, v] = [b, c].map(|to| std::array::from_fn::<_, 3, _>(|k| to[k] - a[k]));
                std::array::from_fn(|k| {
                    let [i, j] = [(k + 1) % 3, (k + 2) % 3];
                    u[i] * v[j] - u[j] * v[i]
                })
            })
            .collect();
        let mut sides = BTreeMap::<_, Vec<usize>>::new();
        for (index, triangle) in drawn.triangles.iter().enumerate() {
            let [a, b, c] = triangle.vertices;
            for (from, to) in [(a, b), (b, c), (c, a)] {
                sides
                    .entry((from.min(to), from.max(to)))
                    .or_default()
                    .push(index);
            }
        }
        let folded = sides.values().filter(|beside| {
            let [one, two] = beside[..] else { return false };
            (0..3)
                .map(|k| normals[one][k] * normals[two][k])
                .sum::<f64>()
                < 0.0
        });
        assert_eq!(folded.count(), 0, "chord {chord}");
    }
}
