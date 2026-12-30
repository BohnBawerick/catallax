//! A body fitted within a tolerance is written by the one STEP writer: each file is
//! read again as any other file is, and the body in it has the faces and the volume of
//! the one that was written.
#[path = "../../catallax-topology/tests/common/analytic.rs"]
#[allow(dead_code)]
mod analytic;
#[path = "../../catallax-topology/tests/common/cones.rs"]
#[allow(dead_code)]
mod cones;
#[path = "../../catallax-topology/tests/common/tube.rs"]
mod tube;
#[path = "../../catallax-topology/tests/common/unit_circle.rs"]
#[allow(dead_code)]
mod unit_circle;
#[path = "../../catallax-topology/tests/common/winding_bore.rs"]
mod winding_bore;

use catallax_import::assembly::split_step_assembly;
use catallax_import::tolerant::edit::{
    EditSolid, Published, write_fitted, write_fitted_as, write_opened,
};
use catallax_numbers::{Ball, Decider, Rational, Real, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, Point3, RationalPatch, Surface, Vector3,
};
use catallax_topology::numerical::{self as n, NumericalBody, NumericalDefinition};
use cones::periodic as fixture;
use std::f64::consts::PI;
use tube::q;

fn within(tolerance: &str) -> n::NumericalOptions {
    n::NumericalOptions {
        tolerance_mm: q(tolerance),
        vertex_tolerance_mm: None,
    }
}

fn admitted(definition: NumericalDefinition) -> NumericalBody {
    n::build(definition, Default::default(), &mut Decider::default()).unwrap()
}

fn written(body: &NumericalBody) -> Published {
    write_fitted(body, None, &mut Decider::default()).unwrap()
}

/// The faces and the volume of the body in a file, read with nothing but the file.
fn read(file: &Published) -> (usize, f64, f64) {
    let mut dec = Decider::default();
    let step = StepId::new("read").unwrap();
    let opened = catallax_import::tolerant::opened::open_step(
        &file.bytes,
        &catallax_import::sha256_hex(&file.bytes),
        &step,
        Default::default(),
        &mut dec,
    )
    .unwrap();
    let solid = EditSolid::of_opened(&opened, &step, None, &mut dec).unwrap();
    let weight = solid.weigh(1e-9, &mut dec).unwrap();
    (weight.faces.len(), weight.volume.value, weight.volume.error)
}

#[track_caller]
fn holds(name: &str, body: &NumericalBody, faces: usize, volume: f64) -> Published {
    let file = written(body);
    let (found, value, error) = read(&file);
    assert_eq!(found, faces, "{name}: faces");
    assert!(
        (value - volume).abs() <= error + 1e-9 * volume,
        "{name}: volume {value} within {error}, not {volume}"
    );
    // The file states what the body needs, and no more than it was admitted within.
    let largest = body.tolerances().largest_mm();
    let limit = body.evidence().tolerance_mm().max(&largest).clone();
    assert!(file.tolerance_mm >= largest, "{name}: states too little");
    assert!(
        file.tolerance_mm <= (&limit + &file.rounding_mm) * q("1.000000000000001"),
        "{name}: states {} over {limit}",
        file.tolerance_mm
    );
    file
}

#[test]
fn flat_walls_and_a_hole_are_read_again() {
    holds("tube", &admitted(tube::tube()), 10, 12.0);
}

/// The tube turned by 7/24/25 about the y axis.
#[test]
fn walls_that_lie_along_no_axis_are_read_again() {
    let turned = |p: [Rational; 3]| {
        let [a, b, c] = [7, 24, 25].map(Rational::from_i64);
        [
            (&a * &p[0] + &b * &p[2]) / c.clone(),
            p[1].clone(),
            (&a * &p[2] - &b * &p[0]) / c,
        ]
    };
    let point = |p: &Point3| {
        let [x, y, z] = turned([&p.x, &p.y, &p.z].map(|v| v.as_rational().unwrap()));
        Point3::new(x.into(), y.into(), z.into())
    };
    let vector = |v: &Vector3| {
        let p = point(&Point3::new(v.x.clone(), v.y.clone(), v.z.clone()));
        Vector3::new(p.x, p.y, p.z)
    };
    let mut d = tube::tube();
    for vertex in &mut d.vertices {
        vertex.position = turned(vertex.position.clone());
    }
    for edge in &mut d.edges {
        let Curve::Line(line) = &mut edge.curve else {
            unreachable!()
        };
        line.origin = point(&line.origin);
        line.dir = vector(&line.dir);
    }
    for face in &mut d.faces {
        let Surface::Plane(plane) = &mut face.surface else {
            unreachable!()
        };
        plane.origin = point(&plane.origin);
        plane.normal = vector(&plane.normal);
        plane.ref_dir = vector(&plane.ref_dir);
    }
    holds("turned tube", &admitted(d), 10, 12.0);
}

/// The curve goes from the first corner to the second, away to (9, 9, 9), and by both
/// corners again. The edge is its first part, and a reader finds that part in the file.
#[test]
fn an_edge_is_written_without_the_rest_of_its_curve() {
    let mut dec = Decider::default();
    let mut d = tube::tube();
    let ends = d.edges[0].vertices.map(|v| {
        let [x, y, z] = d.vertices[v].position.clone();
        Point3::new(x.into(), y.into(), z.into())
    });
    let [a, b] = ends;
    let away = Point3::new(9.into(), 9.into(), 9.into());
    d.edges[0].curve = Curve::BSpline(
        BSplineCurve::new(
            1,
            [0, 0, 1, 2, 3, 4, 4].map(Rational::from).to_vec(),
            vec![a.clone(), b.clone(), away, a, b],
            vec![Real::one(); 5],
            &mut dec,
        )
        .unwrap(),
    );
    let body = n::build(d, within("1/10000000"), &mut dec).unwrap();
    let file = holds("curve that comes back", &body, 10, 12.0);
    let text = std::str::from_utf8(&file.bytes).unwrap();
    assert!(
        !text.contains("(9.,9.,9.)"),
        "the file holds the whole curve"
    );
}

#[test]
fn a_flat_spline_wall_is_read_again() {
    let mut dec = Decider::default();
    let mut d = tube::tube();
    let controls = [(0, 0), (0, 4), (4, 0), (4, 4)]
        .map(|(x, y)| Point3::new(x.into(), y.into(), 1.into()))
        .to_vec();
    let knots = ["0", "0", "1", "1"].map(q).to_vec();
    let surface = BSplineSurface::new(
        [1, 1],
        [knots.clone(), knots],
        [2, 2],
        controls,
        vec![Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    d.faces[0].surface = Surface::BSpline(RationalPatch::new(surface, &mut dec).unwrap().into());
    for uv in d.faces[0]
        .loops
        .iter_mut()
        .flatten()
        .flat_map(|t| &mut t.uv)
    {
        *uv = uv.clone().map(|x| x / q("4"));
    }
    let file = holds("flat spline wall", &admitted(d), 10, 12.0);
    let text = std::str::from_utf8(&file.bytes).unwrap();
    assert!(text.contains("B_SPLINE_SURFACE"));
}

/// A corner that stands 0.005 mm off its edges, and one that was two before it was sewn.
#[test]
fn a_gap_that_was_admitted_is_stated() {
    let mut off = tube::tube();
    off.vertices[0].position[0] = &off.vertices[0].position[0] + &q("0.005");
    let off = n::build(off, within("0.01"), &mut Decider::default()).unwrap();

    let mut parted = tube::tube();
    let (kept, second) = (parted.edges[0].vertices[0], parted.vertices.len());
    let mut vertex = parted.vertices[kept].clone();
    vertex.key = "second".into();
    vertex.position[0] = &vertex.position[0] + &q("0.005");
    parted.vertices.push(vertex);
    parted.edges[0].vertices[0] = second;
    let sewn = n::sew(
        &parted,
        &[[kept, second]],
        within("0.01"),
        &mut Decider::default(),
    )
    .unwrap();
    for (name, body) in [("corner off its edges", off), ("sewn corner", sewn)] {
        let file = written(&body);
        let (faces, value, error) = read(&file);
        assert_eq!(faces, 10, "{name}");
        assert!(
            (value - 12.0).abs() <= error,
            "{name}: {value} within {error}"
        );
        assert!(
            file.tolerance_mm >= body.tolerances().largest_mm(),
            "{name}"
        );
        assert!(file.tolerance_mm <= q("0.010001"), "{name}");
    }
}

#[test]
fn round_walls_are_read_again() {
    let bored = |radius: f64, count: f64| 16.0 - count * PI * radius * radius;
    for (name, definition, faces, volume) in [
        ("bore", fixture::bore(), 7, bored(1.0, 1.0)),
        (
            "two bores",
            fixture::bores(&["-0.5", "0.5"], "0.4"),
            8,
            bored(0.4, 2.0),
        ),
        ("ring", fixture::annulus("2"), 4, 3.0 * PI),
        ("quarter", analytic::quarter(), 5, PI / 4.0),
    ] {
        holds(name, &admitted(definition), faces, volume);
    }
}

/// A rim whose circle starts a quarter or three quarters of a turn from its corner.
#[test]
fn a_rim_that_starts_away_from_its_corner_is_read_again() {
    let turn = Ball::pi(128).mid() * q("2");
    for (start, way) in [("1/4", [0, -1]), ("3/4", [0, 1]), ("-5/4", [0, 1])] {
        let mut d = fixture::bore();
        let rims = |edge: &&mut n::NumericalEdge| matches!(edge.curve, Curve::Circle(_));
        let rim = d.edges.iter_mut().find(rims).unwrap();
        let Curve::Circle(circle) = &mut rim.curve else {
            unreachable!()
        };
        circle.ref_dir = Vector3::new(way[0].into(), way[1].into(), 0.into());
        rim.parameters = [q(start), &q(start) + &q("1")].map(|t| &t * &turn);
        holds(start, &admitted(d), 7, 16.0 - PI);
    }
}

/// The same round wall drawn a whole turn on, or back.
#[test]
fn a_wall_drawn_a_turn_on_is_the_same_wall() {
    let turn = Ball::pi(128).mid() * q("2");
    for turns in ["-1", "1", "2"] {
        let mut d = fixture::bore();
        let wall = d.faces.last_mut().unwrap();
        for uv in wall.loops.iter_mut().flatten().flat_map(|t| &mut t.uv) {
            uv[0] = &uv[0] + &(&turn * &q(turns));
        }
        holds(&format!("{turns} turns on"), &admitted(d), 7, 16.0 - PI);
    }
}

/// A bore from radius 1 to 3/2, its wall's border listed from each of its four edges.
#[test]
fn a_tapered_wall_is_read_again_from_any_start() {
    let volume = 16.0 - PI * (1.0 + 1.5 + 2.25) / 3.0;
    for start in 0..4 {
        let mut d = cones::positive_bore();
        d.faces.last_mut().unwrap().loops[0].rotate_left(start);
        holds(&format!("start {start}"), &admitted(d), 7, volume);
    }
}

/// A round wall that is a spline surface, with a whole turn in one edge or in two.
#[test]
fn a_spline_wall_that_goes_round_is_read_again() {
    for (axis, split) in [(0, false), (1, false), (0, true)] {
        let mut dec = Decider::default();
        let body = winding_bore::body(axis, split, &mut dec);
        let file = written(&body);
        let (faces, value, error) = read(&file);
        assert_eq!(faces, 7, "axis {axis}, split {split}");
        // tools/step-regressions/test_p22_winding.py reads these files.
        if let Some(folder) = std::env::var_os("CATALLAX_WINDING_STEP_DIR") {
            let name = format!("winding-{axis}-{split}.step");
            std::fs::write(std::path::Path::new(&folder).join(name), &file.bytes).unwrap();
        }
        // The wall is a fitted circle: it holds one of radius 1 within the limit.
        let slack = 2.0 * PI * 0.02;
        assert!(
            (value - (16.0 - PI)).abs() <= error + slack,
            "axis {axis}, split {split}: {value} within {error}"
        );
    }
}

/// The numbers of a file are the nearest of binary64, which is coarser far from zero.
#[test]
fn a_part_far_from_zero_states_what_its_numbers_lose() {
    let far = q("1000000.1");
    let mut d = tube::tube();
    let moved = |p: &Point3| Point3::new(&p.x + &Real::from(far.clone()), p.y.clone(), p.z.clone());
    for vertex in &mut d.vertices {
        vertex.position[0] = &vertex.position[0] + &far;
    }
    for edge in &mut d.edges {
        if let Curve::Line(line) = &mut edge.curve {
            line.origin = moved(&line.origin);
        }
    }
    for face in &mut d.faces {
        if let Surface::Plane(plane) = &mut face.surface {
            plane.origin = moved(&plane.origin);
        }
    }
    let file = written(&admitted(d));
    assert!(
        file.rounding_mm >= q("0.00000000011"),
        "{}",
        file.rounding_mm
    );
    assert!(file.tolerance_mm >= file.rounding_mm);
    assert_eq!(read(&file).0, 10);
}

/// The number and the name of a file's product, and the name of its solid as it is spelled.
fn names(bytes: &[u8]) -> [String; 3] {
    let read = split_step_assembly(bytes, &mut Decider::default()).unwrap();
    let [part] = &read.definitions[..] else {
        panic!("one part");
    };
    let text = std::str::from_utf8(bytes).unwrap();
    let (_, solid) = text.split_once("MANIFOLD_SOLID_BREP(").unwrap();
    let (solid, _) = solid.split_once(",#").unwrap();
    [part.part_number.clone(), part.name.clone(), solid.into()]
}

/// Opens a file and writes its body again.
fn written_again(bytes: &[u8]) -> Published {
    let mut dec = Decider::default();
    let opened = catallax_import::tolerant::opened::open_step(
        bytes,
        &catallax_import::sha256_hex(bytes),
        &StepId::new("again").unwrap(),
        Default::default(),
        &mut dec,
    )
    .unwrap();
    write_opened(&opened, 0, &mut dec).unwrap()
}

/// The solid and its product have the name of the body in its file, and in the file that
/// is made of that one.
#[test]
fn a_body_keeps_its_name_in_its_file() {
    for (name, spelled) in [
        ("Bracket", "'Bracket'"),
        ("Ø4 pin", r"'\X2\00D8\X0\4 pin'"),
        (r"maker's C:\part", r"'maker''s C:\\part'"),
        ("支架", r"'\X2\652F\X0\\X2\67B6\X0\'"),
    ] {
        let mut d = tube::tube();
        d.name = name.into();
        let file = written(&admitted(d));
        let own = [name, name, spelled].map(String::from);
        assert_eq!(names(&file.bytes), own);
        assert_eq!(names(&written_again(&file.bytes).bytes), own, "again");
    }
    // The name a recipe has is the one its result is written under.
    let body = admitted(tube::tube());
    let named = |name| write_fitted_as(&body, name, None, &mut Decider::default()).unwrap();
    assert_eq!(names(&named("Lid").bytes), ["Lid", "Lid", "'Lid'"]);
    let own = "square-through-hole";
    assert_eq!(names(&named("").bytes), [own, own, &format!("'{own}'")]);
}

/// Other programs name a part and the solid in it apart. Where one has no name, the
/// other stands in for it.
#[test]
fn a_solid_and_its_product_keep_names_of_their_own() {
    let file = String::from_utf8(written(&admitted(tube::tube())).bytes).unwrap();
    let own = "'square-through-hole'";
    let product = format!("PRODUCT({own},{own},");
    let solid = format!("MANIFOLD_SOLID_BREP({own},");
    assert!(file.contains(&product) && file.contains(&solid));
    for (p, s, expected) in [
        ("Bracket", "Boss-Extrude1", ["Bracket", "'Boss-Extrude1'"]),
        ("Bracket", "", ["Bracket", "'Bracket'"]),
        ("", "Boss-Extrude1", ["Boss-Extrude1", "'Boss-Extrude1'"]),
        ("", "", ["part", "''"]),
    ] {
        let source = file
            .replace(&product, &format!("PRODUCT('{p}','{p}',"))
            .replace(&solid, &format!("MANIFOLD_SOLID_BREP('{s}',"));
        let [number, name, solid] = names(&written_again(source.as_bytes()).bytes);
        assert_eq!([number.as_str(), &name], [expected[0]; 2], "{p:?} {s:?}");
        assert_eq!(solid, expected[1], "{p:?} {s:?}");
    }
}

#[test]
fn writing_stops_at_the_work_limit() {
    let body = admitted(tube::tube());
    let (result, work) = with_operation_budget(1, || {
        let mut dec = Decider::default();
        write_fitted(&body, None, &mut dec)
    });
    assert!(work.exhausted);
    assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
}

/// The faces, edges and corners of a written file.
fn counted(file: &[u8]) -> [usize; 3] {
    let text = std::str::from_utf8(file).unwrap();
    ["=ADVANCED_FACE(", "=EDGE_CURVE(", "=VERTEX_POINT("].map(|kind| text.matches(kind).count())
}

/// Parts with a pole on them, whose faces the writer cuts open or joins: what it writes is
/// the same part when it is opened and saved again, and holds no edge without a face.
#[test]
fn a_part_with_a_pole_saved_twice_is_the_same_part() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures");
    let mut files: Vec<_> = (std::fs::read_dir(fixtures.join("poles")).unwrap())
        .map(|file| file.unwrap().path())
        .filter(|path| path.extension().is_some_and(|kind| kind == "step"))
        .collect();
    files.push(fixtures.join("half-sphere-missing-poles.step"));
    files.sort();
    let step = StepId::new("part").unwrap();
    let save = |bytes: &[u8]| {
        let hash = catallax_import::sha256_hex(bytes);
        let dec = &mut Decider::default();
        with_operation_budget(2_000_000_000, || {
            use catallax_import::tolerant::opened::open_step;
            let opened = open_step(bytes, &hash, &step, Default::default(), dec).unwrap();
            write_opened(&opened, 0, dec).map(|file| file.bytes)
        })
        .0
    };
    let mut differ = Vec::new();
    for path in files {
        let name = path.file_name().unwrap().to_string_lossy().into_owned();
        let first = save(&std::fs::read(&path).unwrap()).unwrap();
        let again = save(&first).unwrap();
        let text = std::str::from_utf8(&first).unwrap();
        let unused = (text.lines())
            .filter_map(|line| line.split_once("=EDGE_CURVE("))
            .filter(|(id, _)| !text.contains(&format!("=ORIENTED_EDGE('',*,*,{id},")))
            .count();
        if counted(&first) != counted(&again) || unused > 0 {
            differ.push(format!(
                "{name}: {:?}, then {:?}, {unused} edges without a face",
                counted(&first),
                counted(&again)
            ));
        }
    }
    assert!(differ.is_empty(), "{}", differ.join("\n"));
}
