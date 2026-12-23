//! Scene meshes and USD `BrepArray` data become checked solids that take
//! measurements, fillets and cuts.

use catallax_app::scene::{
    BrepArray, CurveKind, FitOptions, Frames, MeshSolid, SceneMesh, SolidFile, SplineSurfaces,
    SurfaceKind, solid_from_mesh, solids_from_brep_array,
};
use catallax_features::{Built, ImportFiles, evaluate, evaluate_with_files};
use catallax_measure::{Accuracy, volume};
use catallax_mesh::{MeshOptions, mesh_body};
use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

type Mesh = (Vec<[f64; 3]>, Vec<[u32; 3]>);

fn at(x: &str, y: &str, z: &str) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": [x, y, z]})
}

fn block(id: &str, size: [&str; 3], pose: Value) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": pose})
}

fn cylinder(id: &str, radius: &str, height: &str, pose: Value) -> Value {
    json!({"id": id, "op": "cylinder", "radius": radius, "height": height, "pose": pose})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

fn recipe(steps: &[Value]) -> Recipe {
    let result = &steps[steps.len() - 1]["id"];
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "part", "steps": steps, "result": result})
            .to_string(),
    )
    .unwrap()
}

/// The part's display mesh as a scene file holds it: binary32, in metres, with
/// every triangle's corners listed again.
fn scene_mesh(built: &Built) -> Mesh {
    let mesh = mesh_body(
        &built.model,
        built.result,
        &MeshOptions::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    let mut points = Vec::new();
    let mut triangles = Vec::new();
    for t in &mesh.triangles {
        let first = points.len() as u32;
        points.extend(
            t.vertices
                .map(|v| mesh.positions[v].map(|x| f64::from((x / 1000.0) as f32))),
        );
        triangles.push([first, first + 1, first + 2]);
    }
    (points, triangles)
}

fn solid(mesh: &Mesh, scale: f64) -> Result<MeshSolid, Refusal> {
    let mesh = SceneMesh {
        points: &mesh.0,
        triangles: &mesh.1,
        millimetres_per_unit: scale,
    };
    solid_from_mesh(&mesh, Some(&FitOptions::default()), &mut Decider::default())
}

/// Builds the imported solid with `more` steps after it, named `part`.
fn import(solid: &MeshSolid, more: &[Value]) -> Built {
    let mut first = serde_json::to_value(solid.import("part")).unwrap();
    first["id"] = "part".into();
    let mut steps = vec![first];
    steps.extend(more.iter().cloned());
    let files = ImportFiles::from([(solid.sha256.clone(), solid.file.as_slice())]);
    let built = evaluate_with_files(&recipe(&steps), &files, &mut Decider::default()).unwrap();
    assert!(built.model.check(built.result).is_empty());
    built
}

fn cubic_mm(built: &Built) -> f64 {
    volume(
        &built.model,
        built.result,
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value
    .lo
    .to_f64_nearest()
}

fn kinds(solid: &MeshSolid) -> String {
    ["plane", "cylinder", "cone", "sphere", "torus"]
        .map(|k| {
            let n = solid.faces.iter().filter(|f| f.surface.kind() == k);
            n.count().to_string()
        })
        .join(" ")
}

/// Every family comes back on its exact surface, and the solid has the volume
/// of the part the mesh was made from.
#[test]
fn a_mesh_of_a_modelled_part_gives_the_part_back() {
    let edge = json!({"between": [{"step": "a", "role": "end"},
        {"step": "a", "role": {"side": {"segment": "wall"}}}]});
    let plate = block("a", ["40", "30", "20"], at("0", "0", "0"));
    let corner = json!({"between": [{"step": "a", "role": {"side": {"segment": "x_max"}}},
        {"step": "a", "role": {"side": {"segment": "y_max"}}}]});
    let bore = cylinder("b", "6", "30", at("20", "15", "-5"));
    let turned = json!({"rotation": ["5", "1", "2", "3"], "translation": ["1/3", "2", "3"]});
    let cases = [
        (
            "6 1 0 0 0",
            vec![
                plate.clone(),
                bore.clone(),
                boolean("c", "subtract", "a", "b"),
            ],
        ),
        (
            "7 1 0 0 0",
            vec![
                plate.clone(),
                json!({"id": "f", "op": "chamfer", "body": "a", "distance": "2", "edges": [corner]}),
                bore,
                boolean("c", "subtract", "f", "b"),
            ],
        ),
        (
            "6 12 0 8 0",
            vec![
                plate,
                json!({"id": "f", "op": "fillet", "body": "a", "radius": "3", "edges": "all"}),
            ],
        ),
        (
            "2 1 0 0 1",
            vec![
                cylinder("a", "8", "20", at("0", "0", "0")),
                json!({"id": "f", "op": "fillet", "body": "a", "radius": "2", "edges": [edge]}),
            ],
        ),
        (
            "1 1 0 1 0",
            vec![
                cylinder("a", "10", "20", at("0", "0", "0")),
                json!({"id": "b", "op": "sphere", "radius": "10", "pose": at("0", "0", "20")}),
                boolean("c", "union", "a", "b"),
            ],
        ),
        (
            "2 0 1 0 0",
            vec![json!({"id": "a", "op": "cone", "base_radius": "10",
            "top_radius": "4", "height": "12", "pose": at("0", "0", "0")})],
        ),
        (
            "1 0 1 0 0",
            vec![json!({"id": "a", "op": "cone", "base_radius": "10",
            "top_radius": "0", "height": "12", "pose": turned})],
        ),
        (
            "0 0 0 0 1",
            vec![
                json!({"id": "a", "op": "torus", "major": "20", "minor": "5",
            "pose": at("1", "2", "3")}),
            ],
        ),
    ];
    for (want, steps) in cases {
        let source = evaluate(&recipe(&steps), &mut Decider::default()).unwrap();
        let solid = solid(&scene_mesh(&source), 1000.0).unwrap();
        assert_eq!(kinds(&solid), want, "{steps:?}");
        assert!(solid.takes_features && solid.unfitted.is_empty(), "{want}");
        assert!(solid.deviation_mm <= FitOptions::default().tolerance_mm);
        let (got, exact) = (cubic_mm(&import(&solid, &[])), cubic_mm(&source));
        assert!(
            (got / exact - 1.0).abs() < 1e-6,
            "{want}: {got} for {exact}"
        );
    }
}

#[test]
fn a_fitted_solid_takes_a_fillet_and_a_cut() {
    let steps = [
        block("part", ["40", "30", "20"], at("0", "0", "0")),
        cylinder("b", "6", "30", at("20", "15", "-5")),
        boolean("c", "subtract", "part", "b"),
    ];
    let source = evaluate(&recipe(&steps), &mut Decider::default()).unwrap();
    let solid = solid(&scene_mesh(&source), 1000.0).unwrap();
    // The faces a user would click: the top and the x = 40 side.
    let face = |axis: usize, at: f64| {
        let found = solid.faces.iter().find(|f| match f.surface {
            catallax_app::scene::FittedSurface::Plane { origin, normal } => {
                (normal[axis] - 1.0).abs() < 1e-12 && (origin[axis] - at).abs() < 1e-9
            }
            _ => false,
        });
        json!({"step": "part", "role": {"imported": {"key": found.unwrap().key}}})
    };
    let edited = import(
        &solid,
        &[
            json!({"id": "round", "op": "fillet", "body": "part", "radius": "3",
            "edges": [{"between": [face(2, 20.0), face(0, 40.0)]}]}),
            block("slot", ["10", "30", "5"], at("0", "0", "15")),
            boolean("cut", "subtract", "round", "slot"),
        ],
    );
    // The bore ends 6 mm short of the slot and 11 mm short of the round.
    let round = (4.0 - std::f64::consts::PI) * 9.0 / 4.0 * 30.0;
    let want = cubic_mm(&source) - round - 10.0 * 30.0 * 5.0;
    assert!((cubic_mm(&edited) - want).abs() < 1e-6);
}

/// Two crossing cylinders meet in a curve with no closed form. The solid
/// passes the checks with a traced edge, and says that features cannot follow.
#[test]
fn a_traced_edge_gives_a_checked_solid_without_features() {
    let across = json!({"rotation": ["1", "1", "0", "0"], "translation": ["0", "0", "20"]});
    let steps = [
        cylinder("a", "10", "40", at("0", "0", "0")),
        cylinder("b", "4", "30", across),
        boolean("c", "union", "a", "b"),
    ];
    let source = evaluate(&recipe(&steps), &mut Decider::default()).unwrap();
    let solid = solid(&scene_mesh(&source), 1000.0).unwrap();
    assert_eq!(kinds(&solid), "3 2 0 0 0");
    assert_eq!((solid.kind, solid.takes_features), (SolidFile::Step, false));
}

fn box_mesh(size: [f64; 3]) -> Mesh {
    let points = (0..8)
        .map(|i| std::array::from_fn(|a| if i >> a & 1 == 0 { 0.0 } else { size[a] }))
        .collect();
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let triangles = quads
        .iter()
        .flat_map(|q| [[q[0], q[1], q[2]], [q[0], q[2], q[3]]])
        .collect();
    (points, triangles)
}

#[test]
fn a_mesh_that_bounds_no_solid_is_refused_with_the_reason() {
    let code = |m: &Mesh| solid(m, 1.0).unwrap_err().code;
    let mut open = box_mesh([4.0, 3.0, 2.0]);
    open.1.pop();
    assert_eq!(code(&open), "import.mesh-open");
    // A second box pushed through the first.
    let mut crossing = box_mesh([4.0, 3.0, 2.0]);
    let (points, triangles) = box_mesh([1.0, 1.0, 5.0]);
    crossing.0.extend(points.iter().map(|p| p.map(|x| x + 0.5)));
    crossing
        .1
        .extend(triangles.iter().map(|t| t.map(|v| v + 8)));
    assert_eq!(code(&crossing), "import.mesh-crossing");
}

/// A mesh with nothing to fit stays the exact flat solid and says why.
#[test]
fn a_mesh_no_surface_fits_stays_flat_and_says_so() {
    // A hexagonal prism is meant to be one: its walls turn by 60 degrees.
    let ring = |z: f64| {
        (0..6).map(move |i| {
            let t = f64::from(i) * std::f64::consts::FRAC_PI_3;
            [0.01 * t.cos(), 0.01 * t.sin(), z]
        })
    };
    let points: Vec<[f64; 3]> = ring(0.0).chain(ring(1.0)).collect();
    let mut triangles = Vec::new();
    for i in 0..6 {
        let j = (i + 1) % 6;
        triangles.extend([[i, j, j + 6], [i, j + 6, i + 6]]);
        if (1..5).contains(&i) {
            triangles.extend([[0, j, i], [6, i + 6, j + 6]]);
        }
    }
    // One triangle with no area, as exporters leave behind.
    triangles.push([0, 0, 1]);
    let solid = solid(&(points, triangles), 1.0).unwrap();
    assert_eq!(solid.kind, SolidFile::Mesh);
    assert_eq!(solid.empty_triangles, [20]);
    assert!(solid.unfitted[0].reason.starts_with("no cylinder, cone"));
    assert_eq!(
        import(&solid, &[])
            .model
            .counts(import(&solid, &[]).result)
            .faces,
        8
    );
}

/// Vertices 4 micrometres off still give the faces back, inside the tolerance.
#[test]
fn a_noisy_mesh_fits_within_the_tolerance() {
    let steps = [
        block("a", ["40", "30", "20"], at("0", "0", "0")),
        cylinder("b", "6", "30", at("20", "15", "-5")),
        boolean("c", "subtract", "a", "b"),
    ];
    let source = evaluate(&recipe(&steps), &mut Decider::default()).unwrap();
    let (mut points, triangles) = scene_mesh(&source);
    for p in &mut points {
        // The same shift for every copy of a vertex, up to 4 micrometres.
        let seed = p[0] * 7919.0 + p[1] * 104_729.0 + p[2] * 1_299_709.0;
        *p = std::array::from_fn(|i| p[i] + 4e-6 * (seed * (i as f64 + 1.0)).sin());
    }
    let solid = solid(&(points, triangles), 1000.0).unwrap();
    assert_eq!(kinds(&solid), "6 1 0 0 0");
    assert!(solid.deviation_mm > 0.001 && solid.deviation_mm <= 0.05);
}

fn frame(origin: [f64; 3], axis: [f64; 3], x: [f64; 3], into: &mut Frames) {
    into.origin.push(origin);
    into.axis.push(axis);
    into.ref_direction.push(x);
}

/// A drum 4 cm across and 3 cm tall: one wall with its seam and two caps.
fn drum() -> BrepArray {
    let (x, z) = ([1.0, 0.0, 0.0], [0.0, 0.0, 1.0]);
    let mut a = BrepArray {
        region_count: vec![2],
        region_shell_count: vec![1, 1],
        region_solid: vec![false, true],
        shell_faceuse_count: vec![3, 3],
        faceuse_face: vec![0, 1, 2, 0, 1, 2],
        faceuse_same: vec![true, true, true, false, false, false],
        face_loop_count: vec![1, 1, 1],
        face_surface: vec![
            SurfaceKind::Cylinder,
            SurfaceKind::Plane,
            SurfaceKind::Plane,
        ],
        loop_edgeuse_count: vec![4, 1, 1],
        loop_vertex: vec![0, 0, 0],
        // The wall: bottom rim, up the seam, top rim back, down the seam.
        edgeuse_edge: vec![0, 2, 1, 2, 0, 1],
        edgeuse_same: vec![true, true, false, false, false, true],
        edge_curve: vec![CurveKind::Circle, CurveKind::Circle, CurveKind::Line],
        edge_range: vec![
            0.0,
            std::f64::consts::TAU,
            0.0,
            std::f64::consts::TAU,
            0.0,
            3.0,
        ],
        edge_vertices: vec![[0, 0], [1, 1], [0, 1]],
        vertices: vec![[2.0, 0.0, 0.0], [2.0, 0.0, 3.0]],
        cylinder_radius: vec![2.0],
        circle_radius: vec![2.0, 2.0],
        line_origin: vec![[2.0, 0.0, 0.0]],
        line_direction: vec![z],
        ..BrepArray::default()
    };
    frame([0.0; 3], z, x, &mut a.cylinders);
    frame([0.0; 3], [0.0, 0.0, -1.0], x, &mut a.planes);
    frame([0.0, 0.0, 3.0], z, x, &mut a.planes);
    frame([0.0; 3], z, x, &mut a.circles);
    frame([0.0, 0.0, 3.0], z, x, &mut a.circles);
    a
}

/// A 2 by 3 by 4 box whose top is a bilinear spline patch.
fn spline_topped_box() -> BrepArray {
    let (vertices, _) = box_mesh([2.0, 3.0, 4.0]);
    // Outward loops of corners: bottom, top, then the sides.
    let loops: [[u32; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let mut a = BrepArray {
        region_count: vec![2],
        region_shell_count: vec![1, 1],
        region_solid: vec![false, true],
        shell_faceuse_count: vec![6, 6],
        faceuse_face: (0..6).chain(0..6).collect(),
        faceuse_same: [[true; 6], [false; 6]].concat(),
        face_loop_count: vec![1; 6],
        loop_edgeuse_count: vec![4; 6],
        loop_vertex: vec![0; 6],
        vertices: vertices.clone(),
        ..BrepArray::default()
    };
    for (f, lp) in loops.iter().enumerate() {
        for i in 0..4 {
            let (p, q) = (lp[i], lp[(i + 1) % 4]);
            let ends = [p.min(q), p.max(q)];
            let e = a.edge_vertices.iter().position(|e| *e == ends);
            let e = e.unwrap_or_else(|| {
                let [s, t] = ends.map(|v| vertices[v as usize]);
                let d: [f64; 3] = std::array::from_fn(|k| t[k] - s[k]);
                let long = d.iter().sum::<f64>();
                a.edge_vertices.push(ends);
                a.edge_curve.push(CurveKind::Line);
                a.edge_range.extend([0.0, long]);
                a.line_origin.push(s);
                a.line_direction.push(d.map(|x| x / long));
                a.edge_vertices.len() - 1
            });
            a.edgeuse_edge.push(e as u32);
            a.edgeuse_same.push(p < q);
        }
        if f == 1 {
            a.face_surface.push(SurfaceKind::Spline);
            a.spline_surfaces = SplineSurfaces {
                control_vertices: [4, 6, 5, 7].map(|v: usize| vertices[v]).into(),
                u_vertex_count: vec![2],
                v_vertex_count: vec![2],
                u_order: vec![2],
                v_order: vec![2],
                u_knots: vec![0.0, 0.0, 1.0, 1.0],
                v_knots: vec![0.0, 0.0, 1.0, 1.0],
                weights: vec![1.0; 4],
            };
        } else {
            let axis = f / 2;
            let k = [2, 1, 0][axis];
            let mut normal = [0.0; 3];
            normal[k] = if f % 2 == 0 { -1.0 } else { 1.0 };
            let mut x = [0.0; 3];
            x[(k + 1) % 3] = 1.0;
            a.face_surface.push(SurfaceKind::Plane);
            frame(vertices[lp[0] as usize], normal, x, &mut a.planes);
        }
    }
    a
}

#[test]
fn brep_array_data_gives_checked_solids() {
    let pi = std::f64::consts::PI;
    for (array, scale, want) in [
        (drum(), 10.0, pi * 400.0 * 30.0),
        (spline_topped_box(), 1.0, 24.0),
    ] {
        let mut made = solids_from_brep_array(&array, scale, &mut Decider::default()).unwrap();
        let solid = made.remove(0).unwrap();
        assert!(made.is_empty() && solid.takes_features && solid.skipped.is_empty());
        let faces: Vec<u32> = solid.faces.iter().map(|f| f.1).collect();
        assert_eq!(
            faces,
            (0..array.face_surface.len() as u32).collect::<Vec<_>>()
        );
        let step = json!({"id": "a", "op": "import_step", "pose": at("0", "0", "0"),
            "file": {"name": "a.step", "sha256": solid.sha256}});
        let files = ImportFiles::from([(solid.sha256.clone(), solid.step.as_slice())]);
        let built = evaluate_with_files(&recipe(&[step]), &files, &mut Decider::default()).unwrap();
        assert!((cubic_mm(&built) / want - 1.0).abs() < 1e-9);
    }
}

#[test]
fn brep_array_data_that_makes_no_solid_is_refused() {
    let run = |a: &BrepArray| solids_from_brep_array(a, 1.0, &mut Decider::default());
    let mut short = drum();
    short.circle_radius.pop();
    assert_eq!(run(&short).unwrap_err().code, "brep-array.size");
    let mut stray = drum();
    stray.edgeuse_edge[0] = 9;
    assert_eq!(run(&stray).unwrap_err().code, "brep-array.index");
    let inner = |a: &BrepArray| run(a).unwrap().remove(0).unwrap_err().code;
    let mut sheet = drum();
    sheet.region_solid = vec![false, false];
    assert_eq!(inner(&sheet), "brep-array.no-solid");
    // The top cap 1 unit above the wall's rim.
    let mut gap = drum();
    gap.planes.origin[1][2] = 4.0;
    assert_eq!(inner(&gap), "brep-array.not-solid");
}
