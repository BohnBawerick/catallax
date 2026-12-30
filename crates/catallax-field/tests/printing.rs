//! Print topology and complete boundary-coverage regressions.
use catallax_field::{
    Plan,
    printing::{self, Mesh, Options},
};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

fn mesh(steps: &str, result: &str) -> Mesh {
    let recipe = Recipe::parse(&format!(r#"{{"format":"catallax-recipe/3","name":"print regression","steps":[{steps}],"result":"{result}"}}"#)).unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    printing::mesh_plan(
        &plan,
        &Options {
            tolerance: Rational::one(),
            ..Options::default()
        },
        &mut Decider::default(),
    )
    .unwrap()
}
fn topology(mesh: &Mesh) -> (usize, isize) {
    let mut edges = BTreeSet::new();
    let mut adjacency: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (x, y) in [(a, b), (b, c), (c, a)] {
            edges.insert(if x < y { (x, y) } else { (y, x) });
            adjacency.entry(x).or_default().push(y);
            adjacency.entry(y).or_default().push(x);
        }
    }
    let mut seen = BTreeSet::new();
    let mut components = 0;
    for &start in adjacency.keys() {
        if seen.contains(&start) {
            continue;
        }
        components += 1;
        let mut pending = vec![start];
        while let Some(v) = pending.pop() {
            if seen.insert(v) {
                pending.extend(&adjacency[&v]);
            }
        }
    }
    (
        components,
        mesh.positions.len() as isize - edges.len() as isize + mesh.triangles.len() as isize,
    )
}
#[test]
fn a_solid_cube_has_one_closed_genus_zero_surface() {
    let mesh = mesh(
        r#"{"id":"box","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}"#,
        "box",
    );
    assert_eq!(topology(&mesh), (1, 2));
    assert!(mesh.max_deviation <= Rational::one());
}
#[test]
fn interval_coverage_does_not_drop_a_component_between_initial_grid_corners() {
    let mesh = mesh(
        r#"{"id":"box","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
    {"id":"tiny","op":"sphere","radius":"0.03125","pose":{"rotation":["1","0","0","0"],"translation":["3.37","0.41","0.43"]}},
    {"id":"both","op":"boolean","kind":"union","target":"box","tool":"tiny"}"#,
        "both",
    );
    assert_eq!(topology(&mesh), (2, 4));
}
#[test]
fn a_through_hole_preserves_the_handle_in_the_printed_surface() {
    let mesh = mesh(
        r#"{"id":"box","op":"block","size":["2","2","2"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
    {"id":"bore","op":"cylinder","radius":"0.4","height":"4","pose":{"rotation":["1","0","0","0"],"translation":["1","1","-1"]}},
    {"id":"part","op":"boolean","kind":"subtract","target":"box","tool":"bore"}"#,
        "part",
    );
    assert_eq!(topology(&mesh), (1, 0));
}

fn vertical_crossings(mesh: &Mesh, x: f64, y: f64) -> Vec<(f64, bool)> {
    let mut hits = Vec::new();
    for triangle in &mesh.triangles {
        let [a, b, c] = triangle.map(|i| mesh.positions[i].map(f64::from));
        let determinant = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
        if determinant.abs() < f64::EPSILON {
            continue;
        }
        let u = ((x - a[0]) * (c[1] - a[1]) - (y - a[1]) * (c[0] - a[0])) / determinant;
        let v = ((b[0] - a[0]) * (y - a[1]) - (b[1] - a[1]) * (x - a[0])) / determinant;
        if u > 0.0 && v > 0.0 && u + v < 1.0 {
            hits.push((
                a[2] + u * (b[2] - a[2]) + v * (c[2] - a[2]),
                determinant > 0.0,
            ));
        }
    }
    hits.sort_by(|a, b| a.0.total_cmp(&b.0));
    hits
}

#[test]
fn public_lattice_print_preserves_cavity_bore_and_outward_orientation() {
    let recipe = Recipe::parse(include_str!("../../../parts/P6-lattice-bracket.json")).unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    let options = Options {
        tolerance: "0.5".parse().unwrap(),
        ..Options::default()
    };
    let mesh = printing::mesh_plan(&plan, &options, &mut Decider::default()).unwrap();
    assert!(mesh.max_deviation <= options.tolerance);
    assert!(mesh.cells <= options.max_cells);
    assert!(mesh.positions.len() <= options.max_vertices);
    let mut edges: BTreeMap<(usize, usize), (usize, i64)> = BTreeMap::new();
    let mut volume6 = 0.0;
    for &[a, b, c] in &mesh.triangles {
        for (x, y) in [(a, b), (b, c), (c, a)] {
            let (key, sense) = if x < y { ((x, y), 1) } else { ((y, x), -1) };
            let entry = edges.entry(key).or_default();
            entry.0 += 1;
            entry.1 += sense;
        }
        let [a, b, c] = [a, b, c].map(|i| mesh.positions[i].map(f64::from));
        volume6 += a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
    }
    assert!(edges.values().all(|value| *value == (2, 0)));
    assert!(volume6 > 0.0);
    // This line misses every radius-0.3 beam and crosses the base cavity.
    let crossings = vertical_crossings(&mesh, 4.43, 4.57);
    assert_eq!(crossings.len(), 4, "{crossings:?}");
    for ((height, positive), (expected_height, expected_positive)) in
        crossings
            .iter()
            .zip([(0.0, false), (1.0, true), (2.0, false), (3.0, true)])
    {
        assert!((height - expected_height).abs() <= 0.5, "{crossings:?}");
        assert_eq!(*positive, expected_positive);
    }
    // An off-axis line strictly inside the radius-0.5 through bore.
    assert!(vertical_crossings(&mesh, 6.03, 5.07).is_empty());
}

#[test]
fn a_regularised_union_does_not_print_its_buried_contact_plane() {
    let mut mesh = mesh(
        r#"{"id":"left","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
    {"id":"right","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["1","0","0"]}},
    {"id":"both","op":"boolean","kind":"union","target":"left","tool":"right"}"#,
        "both",
    );
    assert_eq!(topology(&mesh), (1, 2));
    for point in &mut mesh.positions {
        point.swap(0, 2);
    }
    let crossings = vertical_crossings(&mesh, 0.43, 0.57);
    assert_eq!(crossings.len(), 2, "{crossings:?}");
    assert!(crossings[0].0 <= 0.5 && crossings[1].0 >= 1.5);
}

fn block(id: &str, size: [&str; 3], translation: [&str; 3]) -> Value {
    json!({"id":id,"op":"block","size":size,
        "pose":{"rotation":["1","0","0","0"],"translation":translation}})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id":id,"op":"boolean","kind":kind,"target":target,"tool":tool})
}

fn cubic(region: &str) -> Value {
    json!({"id":"infill","op":"lattice","region":region,"cell":"cubic","size":"4",
        "frame":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},
        "radius":{"constant":"1.25"}})
}

fn fine_lattice(steps: Vec<Value>, result: &str) -> Mesh {
    let recipe = Recipe::parse(
        &json!({"format":"catallax-recipe/3",
        "name":"fine print regression","steps":steps,"result":result})
        .to_string(),
    )
    .unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    let options = Options {
        tolerance: Rational::one(),
        ..Options::default()
    };
    let (result, work) = with_operation_budget(100_000_000, || {
        printing::brep::field(&plan, &options, &mut Decider::default())
    });
    let output = result.unwrap();
    assert!(work.used <= 20_000_000, "{work:?}");
    assert!(output.field_material_isotopy());
    output.mesh().clone()
}

#[test]
fn fine_lattice_print_keeps_faces_shared_with_clipped_blocks() {
    let mut steps = vec![];
    for axis in 0..3 {
        for (side, size, start) in [(0, "5", "0"), (1, "5", "-1")] {
            let mut sizes = ["6"; 3];
            let mut starts = ["-1"; 3];
            sizes[axis] = size;
            starts[axis] = start;
            steps.push(block(&format!("earlier-{axis}-{side}"), sizes, starts));
        }
    }
    steps.push(block("cube", ["4"; 3], ["0"; 3]));
    steps.push(block("inner", ["2"; 3], ["1"; 3]));
    let mut root = "cube".to_owned();
    for axis in 0..3 {
        for side in 0..2 {
            let clipped = format!("clipped-{axis}-{side}");
            let union = format!("union-{axis}-{side}");
            steps.push(boolean(
                &clipped,
                "intersect",
                &format!("earlier-{axis}-{side}"),
                "inner",
            ));
            steps.push(boolean(&union, "union", &root, &clipped));
            root = union;
        }
    }
    steps.push(cubic("inner"));
    steps.push(boolean("result", "union", &root, "infill"));
    let mesh = fine_lattice(steps, "result");
    assert_eq!(topology(&mesh), (1, 2));
    assert_eq!(
        vertical_crossings(&mesh, 1.43, 2.57),
        [(0.0, false), (4.0, true)]
    );
}

#[test]
fn fine_lattice_proof_bounds_shared_boolean_branches() {
    let mut steps = vec![
        block("region", ["0.5"; 3], ["0"; 3]),
        cubic("region"),
        block("a", ["16"; 3], ["-5"; 3]),
        block("b", ["18"; 3], ["-6"; 3]),
    ];
    let mut root = "infill".to_owned();
    for level in 0..30 {
        let left = format!("left-{level}");
        let right = format!("right-{level}");
        let union = format!("union-{level}");
        steps.push(boolean(&left, "intersect", &root, "a"));
        steps.push(boolean(&right, "intersect", &root, "b"));
        steps.push(boolean(&union, "union", &left, &right));
        root = union;
    }
    let mesh = fine_lattice(steps, &root);
    assert_eq!(topology(&mesh), (1, 2));
}

#[test]
fn fine_lattice_print_ignores_the_buried_face_of_abutting_blocks() {
    let steps = vec![
        block("left", ["1"; 3], ["0"; 3]),
        block("right", ["1"; 3], ["1", "0", "0"]),
        boolean("both", "union", "left", "right"),
        block("inner", ["0.5"; 3], ["0.25"; 3]),
        cubic("inner"),
        boolean("result", "union", "both", "infill"),
    ];
    let mut mesh = fine_lattice(steps, "result");
    assert_eq!(topology(&mesh), (1, 2));
    for point in &mut mesh.positions {
        point.swap(0, 2);
    }
    let crossings = vertical_crossings(&mesh, 0.43, 0.57);
    assert_eq!(crossings.len(), 2, "{crossings:?}");
    assert_eq!(
        [crossings[0].0, crossings[1].0].partial_cmp(&[0.0, 2.0]),
        Some(std::cmp::Ordering::Equal)
    );
}

#[test]
fn printing_keeps_cell_and_vertex_refusals() {
    let recipe = Recipe::parse(r#"{"format":"catallax-recipe/3","name":"caps","steps":[
        {"id":"box","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}
    ],"result":"box"}"#).unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    for (max_cells, max_vertices) in [(1, 1_000_000), (2_000_000, 4)] {
        let options = Options {
            tolerance: Rational::one(),
            max_cells,
            max_vertices,
        };
        assert_eq!(
            printing::mesh_plan(&plan, &options, &mut Decider::default())
                .unwrap_err()
                .code,
            "field.print-budget"
        );
    }
}

/// Reference serializers: one small write per field, as before chunking.
fn reference_stl(mesh: &Mesh) -> Vec<u8> {
    let mut out = vec![0u8; 80];
    let label = b"catallax field mesh; millimetres";
    out[..label.len()].copy_from_slice(label);
    out.extend((mesh.triangles.len() as u32).to_le_bytes());
    for triangle in &mesh.triangles {
        let p = triangle.map(|i| mesh.positions[i].map(f64::from));
        let a: [f64; 3] = std::array::from_fn(|i| p[1][i] - p[0][i]);
        let b: [f64; 3] = std::array::from_fn(|i| p[2][i] - p[0][i]);
        let normal: [f64; 3] = std::array::from_fn(|i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            a[j] * b[k] - a[k] * b[j]
        });
        let length = normal.iter().map(|n| n * n).sum::<f64>().sqrt();
        for component in normal {
            out.extend(((component / length) as f32).to_le_bytes());
        }
        for &vertex in triangle {
            for coordinate in mesh.positions[vertex] {
                out.extend(coordinate.to_le_bytes());
            }
        }
        out.extend([0u8; 2]);
    }
    out
}
fn reference_obj(mesh: &Mesh) -> Vec<u8> {
    use std::io::Write;
    let mut out = Vec::new();
    writeln!(out, "# catallax field print mesh; millimetres").unwrap();
    writeln!(out, "# proven_two_sided_deviation {}", mesh.max_deviation).unwrap();
    for p in &mesh.positions {
        writeln!(out, "v {} {} {}", p[0] as f64, p[1] as f64, p[2] as f64).unwrap();
    }
    for t in &mesh.triangles {
        writeln!(out, "f {} {} {}", t[0] + 1, t[1] + 1, t[2] + 1).unwrap();
    }
    out
}
/// Large enough that output spans several internal chunks.
fn sphere_mesh() -> Mesh {
    let recipe = Recipe::parse(r#"{"format":"catallax-recipe/3","name":"print bytes","steps":[{"id":"ball","op":"sphere","radius":"10","pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}],"result":"ball"}"#).unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    printing::mesh_plan(
        &plan,
        &Options {
            tolerance: Rational::from_ratio(1, 2).unwrap(),
            ..Options::default()
        },
        &mut Decider::default(),
    )
    .unwrap()
}
#[test]
fn stl_and_obj_bytes_match_the_unchunked_reference() {
    for mesh in [
        mesh(
            r#"{"id":"box","op":"block","size":["1","1","1"],"pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}"#,
            "box",
        ),
        sphere_mesh(),
    ] {
        let (mut stl, mut obj) = (Vec::new(), Vec::new());
        mesh.write_stl(&mut stl).unwrap();
        mesh.write_obj(&mut obj).unwrap();
        assert_eq!(stl, reference_stl(&mesh));
        assert_eq!(obj, reference_obj(&mesh));
    }
    assert!(reference_stl(&sphere_mesh()).len() > 3 << 16);
}

#[test]
fn exact_f32_tetrahedron_normals_survive_binary64_subtraction_cancellation() {
    let large = 2.0_f32.powi(60);
    let mesh = Mesh {
        positions: vec![
            [large, large, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
        ],
        triangles: vec![[0, 1, 2], [0, 3, 1], [1, 3, 2], [0, 2, 3]],
        max_deviation: Rational::zero(),
        cells: 0,
    };
    let mut bytes = Vec::new();
    mesh.write_stl(&mut bytes).unwrap();
    let exact_positions: Vec<_> = mesh
        .positions
        .iter()
        .map(|point| {
            point.map(|coordinate| Rational::from_f64_exact(f64::from(coordinate)).unwrap())
        })
        .collect();
    for (triangle, facet) in mesh
        .triangles
        .iter()
        .zip(bytes[84..].as_chunks::<50>().0.iter())
    {
        let normal: [f32; 3] = std::array::from_fn(|i| {
            f32::from_le_bytes(facet[i * 4..i * 4 + 4].try_into().unwrap())
        });
        assert!(normal.iter().all(|component| component.is_finite()));
        let [a, b, c] = triangle.map(|i| &exact_positions[i]);
        let ab: [Rational; 3] = std::array::from_fn(|i| &b[i] - &a[i]);
        let ac: [Rational; 3] = std::array::from_fn(|i| &c[i] - &a[i]);
        let dot = (0..3).fold(Rational::zero(), |sum, i| {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            &sum + &(&Rational::from_f64_exact(f64::from(normal[i])).unwrap()
                * &(&(&ab[j] * &ac[k]) - &(&ab[k] * &ac[j])))
        });
        assert!(
            dot > Rational::zero(),
            "normal must agree with encoded facet winding"
        );
    }
    let first: [f32; 3] = std::array::from_fn(|i| {
        f32::from_le_bytes(bytes[84 + i * 4..88 + i * 4].try_into().unwrap())
    });
    assert_eq!(
        first.map(|v| Rational::from_f64_exact(f64::from(v)).unwrap()),
        [Rational::zero(), Rational::zero(), Rational::from_i64(-1)]
    );
}

#[test]
fn stl_writer_rejects_degenerate_and_nonfinite_facets_instead_of_emitting_nan() {
    for positions in [
        vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]],
        vec![[f32::INFINITY, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
    ] {
        let mesh = Mesh {
            positions,
            triangles: vec![[0, 1, 2]],
            max_deviation: Rational::zero(),
            cells: 0,
        };
        assert_eq!(
            mesh.write_stl(&mut Vec::new()).unwrap_err().kind(),
            std::io::ErrorKind::InvalidData
        );
    }
}
#[test]
fn small_sinks_see_few_writes() {
    struct Counting(usize, usize);
    impl std::io::Write for Counting {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            self.0 += 1;
            self.1 += bytes.len();
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mesh = sphere_mesh();
    let mut stl = Counting(0, 0);
    mesh.write_stl(&mut stl).unwrap();
    assert_eq!(stl.1, reference_stl(&mesh).len());
    assert!(stl.0 <= stl.1 / (1 << 16) + 2);
}
#[test]
fn a_failing_sink_reports_the_error_for_both_formats() {
    struct Failing(usize);
    impl std::io::Write for Failing {
        fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
            if self.0 < bytes.len() {
                return Err(std::io::Error::other("disk full"));
            }
            self.0 -= bytes.len();
            Ok(bytes.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }
    let mesh = sphere_mesh();
    for budget in [0, 100, 70_000] {
        let stl = mesh.write_stl(&mut Failing(budget)).unwrap_err();
        assert_eq!(stl.to_string(), "disk full");
        let obj = mesh.write_obj(&mut Failing(budget)).unwrap_err();
        assert_eq!(obj.to_string(), "disk full");
    }
    mesh.write_stl(&mut Failing(usize::MAX)).unwrap();
    mesh.write_obj(&mut Failing(usize::MAX)).unwrap();
}
#[test]
fn the_artifact_path_writes_identical_bytes_to_memory() {
    let mesh = sphere_mesh();
    let dir = std::env::temp_dir().join(format!("catallax-print-bytes-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    mesh.write_stl(&mut std::fs::File::create(dir.join("print.stl")).unwrap())
        .unwrap();
    mesh.write_obj(&mut std::fs::File::create(dir.join("display.obj")).unwrap())
        .unwrap();
    assert_eq!(
        std::fs::read(dir.join("print.stl")).unwrap(),
        reference_stl(&mesh)
    );
    assert_eq!(
        std::fs::read(dir.join("display.obj")).unwrap(),
        reference_obj(&mesh)
    );
    let full = std::fs::File::open("/dev/full");
    if let Ok(full) = full {
        drop(full);
        let mut device = std::fs::OpenOptions::new()
            .write(true)
            .open("/dev/full")
            .unwrap();
        assert!(mesh.write_stl(&mut device).is_err());
        assert!(mesh.write_obj(&mut device).is_err());
    }
}

fn lattice_plan(cell: &str) -> Plan {
    let recipe = Recipe::parse(&format!(
        r#"{{"format":"catallax-recipe/3","name":"lattice print","steps":[{{"id":"region","op":"block","size":["4","4","4"],"pose":{{"rotation":["1","0","0","0"],"translation":["0","0","0"]}}}},{{"id":"beams","op":"lattice","region":"region","cell":{cell},"size":"2","frame":{{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},"radius":{{"constant":"0.25"}}}}],"result":"beams"}}"#
    ))
    .unwrap();
    Plan::compile(&recipe).unwrap()
}
fn coarse() -> Options {
    Options {
        tolerance: "0.25".parse().unwrap(),
        ..Options::default()
    }
}

#[test]
fn a_connected_lattice_prints_as_one_closed_component() {
    let mesh = printing::mesh_plan_connected(
        &lattice_plan(r#""cubic""#),
        &coarse(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(mesh.component_count(), 1);
}

#[test]
fn a_lattice_of_separate_struts_is_refused_not_published() {
    let cell =
        r#"{"custom":{"nodes":[["0.25","0.25","0.25"],["0.75","0.75","0.75"]],"beams":[[0,1]]}}"#;
    let plan = lattice_plan(cell);
    let refusal =
        printing::mesh_plan_connected(&plan, &coarse(), &mut Decider::default()).unwrap_err();
    assert_eq!(refusal.code, "field.print-disconnected");
    let loose = printing::mesh_plan(&plan, &coarse(), &mut Decider::default()).unwrap();
    assert!(loose.component_count() > 1);
}

#[test]
fn concave_profile_supports_are_not_mistaken_for_a_convex_solid() {
    let recipe = Recipe::parse(
        r#"{"format":"catallax-recipe/3","name":"concave extrusion","steps":[
        {"id":"profile","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"loops":[[
            {"kind":"line","id":"a","to":["2","0"]},
            {"kind":"line","id":"b","to":["2","1"]},
            {"kind":"line","id":"c","to":["1","1"]},
            {"kind":"line","id":"d","to":["1","2"]},
            {"kind":"line","id":"e","to":["0","2"]},
            {"kind":"line","id":"f","to":["0","0"]}
        ]]},
        {"id":"boss","op":"extrude","profile":"profile","distance":"2"}
        ],"result":"boss"}"#,
    )
    .unwrap();
    let plan = Plan::compile(&recipe).unwrap();
    assert_eq!(
        printing::mesh_plan(&plan, &Options::default(), &mut Decider::default())
            .unwrap_err()
            .code,
        "field.print-coverage"
    );
}

/// Whether every side of a triangle has its one other side, and the volume inside,
/// with points at one place taken as one. Panics on a triangle without area.
fn held(points: &[[f32; 3]], triangles: impl Iterator<Item = [usize; 3]>) -> (bool, f64) {
    let at = |v: usize| points[v].map(f64::from);
    let sub = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| a[i] - b[i]) };
    let cross = |a: [f64; 3], b: [f64; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let mut sides = BTreeMap::<_, i32>::new();
    let mut volume = 0.0;
    for t in triangles {
        let [a, b, c] = t.map(at);
        let normal = cross(sub(b, a), sub(c, a));
        assert!(
            normal.iter().any(|x| *x != 0.0),
            "no area at {a:?} {b:?} {c:?}"
        );
        let [a, b, c] = [a, b, c].map(|p| sub(p, at(0)));
        volume += a.iter().zip(cross(b, c)).map(|(x, y)| x * y).sum::<f64>() / 6.0;
        let place = t.map(|v| points[v].map(f32::to_bits));
        for k in 0..3 {
            let (from, to) = (place[k], place[(k + 1) % 3]);
            *sides.entry((from.min(to), from.max(to))).or_default() +=
                if from < to { 1 } else { -1 };
        }
    }
    (sides.values().all(|n| *n == 0), volume)
}

/// A half ball of radius 11 at an angle, as OpenCASCADE writes it: with 12 digits, so
/// its rim's arcs end a last digit past a quarter turn, where the mesh has a corner of
/// its own. In the 32 bit numbers of an STL, a 3D PDF and the screen the two are one.
#[test]
fn a_part_with_two_corners_a_hair_apart_is_printed_and_drawn() {
    let bytes = include_bytes!("fixtures/half-ball-at-an-angle.step");
    let sha256 = catallax_import::sha256_hex(bytes);
    let files = catallax_features::ImportFiles::from([(sha256.clone(), &bytes[..])]);
    let part = |at: [&str; 3]| {
        json!({"id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": sha256},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}})
    };
    let mirror = json!({"id": "mirror", "op": "mirror", "body": "part",
        "plane": {"point": ["1", "0", "0"], "normal": ["1", "0", "0"]}, "keep_original": false});
    let volume = 2.0 / 3.0 * std::f64::consts::PI * 11f64.powi(3);
    let slack = 0.2 * 3.0 * std::f64::consts::PI * 121.0;
    for (steps, result) in [
        (vec![part(["0", "0", "0"])], "part"),
        (vec![part(["0", "0", "0"]), mirror.clone()], "mirror"),
        (vec![part(["-912.7", "431.3", "77.1"]), mirror], "mirror"),
    ] {
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "part",
            "steps": steps, "result": result});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let dec = &mut Decider::default();
        let built = catallax_features::evaluate_with_files(&recipe, &files, dec).unwrap();
        let options = Options {
            tolerance: Rational::parse("1/5").unwrap(),
            ..Options::default()
        };
        let (stl, printed) = (printing::brep::mesh(&built, &options, dec).unwrap())
            .stl()
            .unwrap();
        let printed = printed.mesh();
        assert_eq!(stl.len(), 84 + 50 * printed.triangles.len());
        let display = catallax_mesh::mesh_body(
            &built.model,
            built.result,
            &catallax_mesh::MeshOptions::default(),
            dec,
        );
        let display = display.unwrap().value;
        let preview = catallax_mesh::preview_mesh_body(
            &built.model,
            built.result,
            &catallax_mesh::PreviewOptions::default(),
            dec,
        );
        let preview = preview.unwrap();
        let short = |points: &[[f64; 3]]| -> Vec<[f32; 3]> {
            points.iter().map(|p| p.map(|x| x as f32)).collect()
        };
        for (what, (closed, found)) in [
            (
                "print",
                held(&printed.positions, printed.triangles.iter().copied()),
            ),
            (
                "display",
                held(
                    &short(&display.positions),
                    display.triangles.iter().map(|t| t.vertices),
                ),
            ),
            (
                "preview",
                held(
                    &short(&preview.positions),
                    preview.triangles.iter().map(|t| t.vertices),
                ),
            ),
        ] {
            assert!(closed, "{result} {what} is open");
            assert!(
                (found - volume).abs() < slack,
                "{result} {what}: {found} of {volume}"
            );
        }
    }
}
