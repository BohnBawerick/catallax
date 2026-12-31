//! Scene meshes and USD `BrepArray` data become checked solids that take
//! measurements, fillets and cuts.

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_app::scene::{
    BrepArray, CurveKind, FitOptions, Frames, MeshSolid, SceneMesh, SolidFile, SplineSurfaces,
    SurfaceKind, solid_from_mesh, solids_from_brep_array,
};
use catallax_features::{Built, ImportFiles, evaluate, evaluate_with_files};
use catallax_import::tolerant::opened::{BodyView, open_step_placed};
use catallax_measure::{Accuracy, volume};
use catallax_mesh::{MeshOptions, PreviewOptions, mesh_body, preview_body};
use catallax_numbers::{Decider, Refusal, with_operation_budget};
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

fn join(a: &mut Mesh, b: Mesh, by: [f64; 3]) {
    let first = a.0.len() as u32;
    let moved = |p: &[f64; 3]| std::array::from_fn(|i| p[i] + by[i]);
    a.0.extend(b.0.iter().map(moved));
    a.1.extend(b.1.iter().map(|t| t.map(|v| v + first)));
}

/// Turns a profile of radii and heights, run upwards on the outside, about z.
fn revolve(profile: &[[f64; 2]], sides: usize) -> Mesh {
    // Half a step off the axes, so no vertex of a ball reaches its full radius on x.
    let at = |p: [f64; 2], i: usize| {
        let t = (i % sides) as f64 + 0.5;
        let t = t * std::f64::consts::TAU / sides as f64;
        [p[0] * t.cos(), p[0] * t.sin(), p[1]]
    };
    let mut mesh = Mesh::default();
    for i in 0..sides {
        for w in profile.windows(2) {
            let quad = [at(w[0], i), at(w[0], i + 1), at(w[1], i + 1), at(w[1], i)];
            // On the axis two of the corners are one.
            for (corners, radius) in [([0, 1, 2], w[0][0]), ([0, 2, 3], w[1][0])] {
                if radius > 0.0 {
                    let first = mesh.0.len() as u32;
                    mesh.0.extend(corners.map(|k| quad[k]));
                    mesh.1.push([first, first + 1, first + 2]);
                }
            }
        }
    }
    mesh
}

/// A small mesh whose checks would run for minutes comes back when its time or
/// its work allowance ends, and a mesh with too many faces is not tried.
#[test]
fn a_fit_that_runs_out_still_gives_a_solid() {
    let mut dome = vec![[0.0, 0.0], [5.0, 0.0]];
    dome.extend([1, 2, 3].map(|i| {
        let t = f64::from(i) * std::f64::consts::FRAC_PI_6;
        [4.5 + 0.5 * t.cos(), 0.5 * t.sin()]
    }));
    dome.extend((1..=6).map(|i| {
        let t = f64::from(i) * std::f64::consts::PI / 12.0;
        [
            if i == 6 { 0.0 } else { 4.5 * t.cos() },
            0.5 + 4.5 * t.sin(),
        ]
    }));
    let dome = revolve(&dome, 12);
    let start = std::time::Instant::now();
    for limit in [None, Some(std::time::Duration::from_millis(500))] {
        let mut dec = Decider::default();
        dec.set_deadline(limit.map(|limit| std::time::Instant::now() + limit));
        let mesh = SceneMesh {
            points: &dome.0,
            triangles: &dome.1,
            millimetres_per_unit: 1.0,
        };
        let made = solid_from_mesh(&mesh, Some(&FitOptions::default()), &mut dec).unwrap();
        // The flat solid says why; a fitted one makes no promise it cannot keep.
        let late = "fitting its faces took too long";
        match made.kind {
            SolidFile::Mesh => assert_eq!(made.unfitted[0].reason, late),
            SolidFile::Step => assert!(!made.takes_features),
        }
    }
    assert!(start.elapsed().as_secs() < 100);

    let mut cubes = revolve(&[[0.0, 0.0], [3.0, 0.0], [3.0, 9.0], [0.0, 9.0]], 32);
    for i in 0..400 {
        let by = [10.0 + 2.0 * f64::from(i % 20), 2.0 * f64::from(i / 20), 0.0];
        join(&mut cubes, box_mesh([1.0; 3]), by);
    }
    let flat = solid(&cubes, 1.0).unwrap();
    assert!(
        flat.unfitted[0]
            .reason
            .starts_with("it would have 2403 faces")
    );
}

/// The importer's answer counts only when it finishes: a solid whose allowance
/// ends there is still a solid.
#[test]
fn an_importer_that_runs_out_means_no_features() {
    let mut pair = revolve(&[[0.0, 0.0], [3.0, 0.0], [3.0, 9.0], [0.0, 9.0]], 32);
    join(&mut pair, box_mesh([4.0, 3.0, 2.0]), [10.0, 0.0, 0.0]);
    let run = |limit: u64| {
        let (made, work) = with_operation_budget(limit, || solid(&pair, 1.0).unwrap());
        assert!(!work.exhausted);
        (made, work.used)
    };
    let (full, used) = run(20_000_000);
    assert_eq!((full.kind, full.takes_features), (SolidFile::Step, true));
    let (short, _) = run(used - 1);
    assert_eq!((short.kind, short.takes_features), (SolidFile::Step, false));
    assert_eq!(short.file, full.file);
}

/// The ball that fits this cavity reaches 0.025 mm past the wall beside it,
/// though no triangle of the mesh does.
#[test]
fn a_face_that_would_cross_another_stays_flat_and_says_so() {
    let ball: Vec<[f64; 2]> = (0..=17)
        .map(|i| {
            let t = f64::from(i) * std::f64::consts::PI / 17.0;
            [
                if i % 17 == 0 { 0.0 } else { 5.0 * t.sin() },
                -5.0 * t.cos(),
            ]
        })
        .collect();
    let mut cavity = revolve(&ball, 32);
    for t in &mut cavity.1 {
        t.swap(1, 2);
    }
    let block = |wall: f64| {
        let mut mesh = box_mesh([wall + 8.0, 16.0, 16.0]);
        for p in &mut mesh.0 {
            *p = p.map(|x| x - 8.0);
        }
        join(&mut mesh, cavity.clone(), [0.0; 3]);
        solid(&mesh, 1.0).unwrap()
    };
    let clear = block(5.5);
    assert_eq!(
        (kinds(&clear).as_str(), clear.kind),
        ("6 0 0 1 0", SolidFile::Step)
    );
    let crossing = block(4.975);
    assert_eq!(crossing.kind, SolidFile::Mesh);
    let reason = &crossing.unfitted[0].reason;
    assert_eq!(
        reason,
        "its sphere would pass through a plane of the same part"
    );
}

/// The rim of a shallow cone bulges past the mesh's polygon almost along the
/// cone, so only the distance from the solid to the mesh shows it.
#[test]
fn the_deviation_counts_the_solid_s_own_edges() {
    let cone = revolve(&[[0.0, 0.0], [20.0, 0.0], [0.0, 0.62]], 16);
    let fit = |tolerance_mm: f64| {
        let mesh = SceneMesh {
            points: &cone.0,
            triangles: &cone.1,
            millimetres_per_unit: 1.0,
        };
        let options = FitOptions {
            tolerance_mm,
            ..FitOptions::default()
        };
        solid_from_mesh(&mesh, Some(&options), &mut Decider::default()).unwrap()
    };
    assert_eq!(fit(0.05).kind, SolidFile::Mesh);
    let loose = fit(0.5);
    assert_eq!(kinds(&loose), "1 0 1 0 0");
    let bulge = 20.0 * (1.0 - (std::f64::consts::PI / 16.0).cos());
    assert!((loose.deviation_mm - bulge).abs() < 0.01 * bulge);
}

/// A part turned in its file is written square to its own faces: [`MeshSolid::pose`]
/// is what puts it back, also for a caller that opens the file itself.
#[test]
fn the_pose_puts_a_turned_part_back() {
    let turned = json!({"rotation": ["5", "1", "2", "3"], "translation": ["1/3", "2", "3"]});
    let steps = [json!({"id": "a", "op": "cone", "base_radius": "10",
        "top_radius": "0", "height": "12", "pose": turned})];
    let source = evaluate(&recipe(&steps), &mut Decider::default()).unwrap();
    let mesh = scene_mesh(&source);
    let solid = solid(&mesh, 1000.0).unwrap();
    let apex = solid.faces.iter().find_map(|f| match f.surface {
        catallax_app::scene::FittedSurface::Cone { apex, .. } => Some(apex),
        _ => None,
    });
    let turn = |[x, y, z]: [f64; 3], q: [f64; 4]| {
        let [w, a, b, c] = q;
        let n = w * w + a * a + b * b + c * c;
        [
            ((w * w + a * a - b * b - c * c) * x
                + 2.0 * (a * b - w * c) * y
                + 2.0 * (a * c + w * b) * z)
                / n,
            (2.0 * (a * b + w * c) * x
                + (w * w - a * a + b * b - c * c) * y
                + 2.0 * (b * c - w * a) * z)
                / n,
            (2.0 * (a * c - w * b) * x
                + 2.0 * (b * c + w * a) * y
                + (w * w - a * a - b * b + c * c) * z)
                / n,
        ]
    };
    let rotation = solid
        .pose
        .rotation
        .each_ref()
        .map(|x| x.value().to_f64_nearest());
    let placed = turn(apex.unwrap(), rotation);
    let tip = turn([0.0, 0.0, 12.0], [5.0, 1.0, 2.0, 3.0]);
    let tip = [tip[0] + 1.0 / 3.0, tip[1] + 2.0, tip[2] + 3.0];
    let apart = |p: [f64; 3]| (0..3).map(|i| (p[i] - tip[i]).abs()).fold(0.0, f64::max);
    assert!(apart(placed) < 1e-4 && apart(apex.unwrap()) > 1.0);
}

/// The volume and centroid of a closed set of triangles.
fn bulk(triangles: impl Iterator<Item = [[f64; 3]; 3]>) -> (f64, [f64; 3]) {
    let (mut volume, mut moment) = (0.0, [0.0; 3]);
    for [a, b, c] in triangles {
        let part = (a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        volume += part;
        for i in 0..3 {
            moment[i] += part * (a[i] + b[i] + c[i]) / 4.0;
        }
    }
    (volume, moment.map(|m| m / volume))
}

fn drawn(view: Option<BodyView<'_>>) -> (f64, [f64; 3]) {
    let options = PreviewOptions {
        chord_tolerance: catallax_numbers::Rational::parse("0.01").unwrap(),
        angular_deviation: None,
        max_vertices: 200_000,
    };
    let dec = &mut Decider::default();
    match view {
        Some(BodyView::Certified { model, body }) => {
            let mesh = preview_body(model, body, &options, dec).unwrap();
            let corner = |v: usize| mesh.positions[v];
            bulk(mesh.triangles.iter().map(|t| t.vertices.map(corner)))
        }
        Some(BodyView::Numerical(body)) => {
            let (model, body) = body.solid();
            let mesh = preview_body(model, body, &options, dec).unwrap();
            let corner = |v: usize| mesh.positions[v];
            bulk(mesh.triangles.iter().map(|t| t.vertices.map(corner)))
        }
        Some(BodyView::Tolerant { import, body }) => {
            let mesh = drawing::of_opened(import, body, &options, dec).unwrap();
            let corner = |v: usize| mesh.positions[v];
            bulk(mesh.triangles.iter().map(|t| t.vertices.map(corner)))
        }
        _ => panic!("the part opens as a solid"),
    }
}

/// A part opened by itself is where its mesh is, turned as it is, and is written
/// and read back there.
#[test]
fn a_turned_part_opens_where_its_mesh_is() {
    let pose = |shift: [&str; 3]| json!({"rotation": ["5", "1", "2", "3"], "translation": shift});
    let turned = pose(["1/3", "2", "3"]);
    // Across the first axis and 20 mm up it: the turn above, then a quarter turn.
    let across =
        json!({"rotation": ["4", "6", "5", "1"], "translation": ["41/3", "118/39", "697/39"]});
    let boss = [
        cylinder("a", "10", "40", turned.clone()),
        cylinder("b", "4", "30", across),
        boolean("c", "union", "a", "b"),
    ];
    let source = evaluate(&recipe(&boss), &mut Decider::default()).unwrap();
    let mut hollow = scene_mesh(&evaluate(&recipe(&boss[..1]), &mut Decider::default()).unwrap());
    let mut core = scene_mesh(&evaluate(&recipe(&boss[..1]), &mut Decider::default()).unwrap());
    // The same drum at half its size about its middle, turned inside out.
    let (_, middle) = bulk(hollow.1.iter().map(|t| t.map(|v| hollow.0[v as usize])));
    for p in &mut core.0 {
        *p = std::array::from_fn(|i| 0.5 * (p[i] + middle[i]));
    }
    for t in &mut core.1 {
        t.swap(1, 2);
    }
    join(&mut hollow, core, [0.0; 3]);

    // The boss opens within a tolerance and the hollow drum exactly.
    for (mesh, features) in [(scene_mesh(&source), false), (hollow, true)] {
        let solid = solid(&mesh, 1000.0).unwrap();
        assert_eq!(
            (solid.kind, solid.takes_features),
            (SolidFile::Step, features)
        );
        assert!(solid.pose != catallax_recipe::Pose::identity());
        let open = |file: &[u8], pose: &catallax_recipe::Pose| {
            let step = catallax_recipe::StepId::new("part").unwrap();
            let sha256 = catallax_import::sha256_hex(file);
            let options = Default::default();
            open_step_placed(file, &sha256, &step, options, pose, &mut Decider::default()).unwrap()
        };
        let want = bulk(
            mesh.1
                .iter()
                .map(|t| t.map(|v| mesh.0[v as usize].map(|x| 1000.0 * x))),
        );
        let near = |found: (f64, [f64; 3]), volume: f64| {
            let apart = (0..3)
                .map(|i| (found.1[i] - want.1[i]).abs())
                .fold(0.0, f64::max);
            assert!(
                (found.0 / volume - 1.0).abs() < 5e-3 && apart < 0.05,
                "{found:?} for {want:?}"
            );
        };
        let opened = open(&solid.file, &solid.pose);
        near(drawn(opened.body(0)), want.0);
        let written = opened
            .export_step_document(&mut Decider::default())
            .unwrap();
        near(
            drawn(open(written.bytes(), &catallax_recipe::Pose::identity()).body(0)),
            want.0,
        );
    }
}

/// A flat part names its faces too, and says which triangles each replaced, so
/// a colour on them can follow.
#[test]
fn a_flat_part_says_which_triangles_make_each_face() {
    let mesh = box_mesh([40.0, 30.0, 20.0]);
    let solid = solid(&mesh, 1.0).unwrap();
    assert_eq!(solid.kind, SolidFile::Mesh);
    let built = import(&solid, &[]);
    let named: Vec<String> = built
        .model
        .faces_of_body(built.result)
        .iter()
        .map(|face| match &built.model.face_origins(*face)[0].role {
            catallax_recipe::Role::Imported { key } => key.clone(),
            role => panic!("{role:?}"),
        })
        .collect();
    let keys: Vec<String> = solid.faces.iter().map(|f| f.key.clone()).collect();
    assert_eq!(keys, named);
    let triangles: Vec<&[u32]> = solid.faces.iter().map(|f| &f.triangles[..]).collect();
    assert_eq!(
        triangles,
        [[0, 1], [2, 3], [4, 5], [6, 7], [8, 9], [10, 11]]
    );
    let catallax_app::scene::FittedSurface::Plane { origin, normal } = solid.faces[1].surface
    else {
        panic!("a flat face is a plane");
    };
    assert_eq!((origin[2], normal), (20.0, [0.0, 0.0, 1.0]));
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

fn brep(a: &BrepArray, scale: f64) -> Result<catallax_app::scene::BrepSolid, Refusal> {
    solids_from_brep_array(a, scale, &mut Decider::default())?.remove(0)
}

#[test]
fn a_brep_array_solid_that_faces_inwards_is_refused() {
    for mut array in [drum(), spline_topped_box()] {
        for same in &mut array.faceuse_same {
            *same = !*same;
        }
        let refusal = brep(&array, 1.0).unwrap_err();
        assert_eq!(
            (refusal.code, &*refusal.detail),
            ("brep-array.inside-out", "solid 1 faces inwards")
        );
    }
    // One face turned over, on both of its sides.
    let mut one = drum();
    one.faceuse_same[2] = false;
    one.faceuse_same[5] = true;
    assert_eq!(brep(&one, 1.0).unwrap_err().code, "brep-array.inside-out");
}

/// A face has two sides, so naming one again for every region cannot multiply
/// the file.
#[test]
fn a_brep_array_face_bounds_two_regions_at_most() {
    let mut array = drum();
    array.region_count = vec![3];
    array.region_shell_count.push(1);
    array.region_solid.push(true);
    array.shell_faceuse_count.push(3);
    array.faceuse_face.extend([0, 1, 2]);
    array.faceuse_same.extend([false; 3]);
    assert_eq!(brep(&array, 1.0).unwrap_err().code, "brep-array.face-uses");
}

#[test]
fn a_brep_array_number_is_checked_in_millimetres() {
    let k = 0.5f64.sqrt();
    let mut array = spline_topped_box();
    array.planes.axis[0] = [k, k, 0.0];
    array.vertices[0] = [1e306, 0.0, 0.0];
    assert_eq!(brep(&array, 1000.0).unwrap_err().code, "brep-array.number");
}

/// Two boxes 2 long, the second `apart` along x from the first, as two solid
/// regions that may share the face between them.
fn two_boxes(apart: f64, shared: bool) -> BrepArray {
    let mut a = BrepArray::default();
    let mut quads: Vec<[[f64; 3]; 4]> = Vec::new();
    let mut uses: [Vec<(u32, bool)>; 2] = Default::default();
    for (solid, uses) in uses.iter_mut().enumerate() {
        let (points, _) = box_mesh([2.0, 2.0, 2.0]);
        let loops: [[usize; 4]; 6] = [
            [0, 2, 3, 1],
            [4, 5, 7, 6],
            [0, 1, 5, 4],
            [2, 6, 7, 3],
            [1, 3, 7, 5],
            [0, 4, 6, 2],
        ];
        for (f, lp) in loops.iter().enumerate() {
            // The second box's face at its start is the first one's at its end.
            if shared && solid == 1 && f == 5 {
                uses.push((4, true));
                continue;
            }
            uses.push((quads.len() as u32, false));
            quads.push(lp.map(|v| {
                [
                    points[v][0] + solid as f64 * apart,
                    points[v][1],
                    points[v][2],
                ]
            }));
        }
    }
    for quad in &quads {
        let ids = quad.map(|p| {
            let found = a.vertices.iter().position(|v| {
                let near = |k: usize| (v[k] - p[k]).abs() < 1e-9;
                (0..3).all(near)
            });
            found.unwrap_or_else(|| {
                a.vertices.push(p);
                a.vertices.len() - 1
            }) as u32
        });
        for i in 0..4 {
            let (p, q) = (ids[i], ids[(i + 1) % 4]);
            let ends = [p.min(q), p.max(q)];
            let e = a.edge_vertices.iter().position(|e| *e == ends);
            let e = e.unwrap_or_else(|| {
                let [s, t] = ends.map(|v| a.vertices[v as usize]);
                a.edge_vertices.push(ends);
                a.edge_curve.push(CurveKind::Line);
                a.edge_range.extend([0.0, 2.0]);
                a.line_origin.push(s);
                a.line_direction
                    .push(std::array::from_fn(|k| (t[k] - s[k]) / 2.0));
                a.edge_vertices.len() - 1
            });
            a.edgeuse_edge.push(e as u32);
            a.edgeuse_same.push(p < q);
        }
        let side =
            |i: usize| -> [f64; 3] { std::array::from_fn(|k| (quad[i][k] - quad[0][k]) / 2.0) };
        let (u, v) = (side(1), side(3));
        let normal = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        a.face_surface.push(SurfaceKind::Plane);
        frame(quad[0], normal, u, &mut a.planes);
        a.face_loop_count.push(1);
        a.loop_edgeuse_count.push(4);
        a.loop_vertex.push(0);
    }
    a.region_count = vec![2];
    a.region_shell_count = vec![1, 1];
    a.region_solid = vec![true, true];
    for uses in uses {
        a.shell_faceuse_count.push(uses.len() as u32);
        a.faceuse_face.extend(uses.iter().map(|u| u.0));
        a.faceuse_same.extend(uses.iter().map(|u| u.1));
    }
    a
}

#[test]
fn solids_that_overlap_are_refused_and_ones_that_touch_open_without_features() {
    assert!(brep(&two_boxes(3.0, false), 1.0).unwrap().takes_features);
    let touching = brep(&two_boxes(2.0, true), 1.0).unwrap();
    assert_eq!(
        (touching.opened.bodies().len(), touching.takes_features),
        (2, false)
    );
    let refusal = brep(&two_boxes(1.0, false), 1.0).unwrap_err();
    assert_eq!(
        (refusal.code, &*refusal.detail),
        ("brep-array.overlap", "solids 1 and 2 overlap")
    );
}

/// The drum with one more disc that only the space around it names, then the
/// drum without its top.
#[test]
fn what_a_brep_array_leaves_out_or_lacks_is_said_in_plain_words() {
    let mut sheet = drum();
    sheet.shell_faceuse_count = vec![4, 3];
    sheet.faceuse_face = vec![0, 1, 2, 3, 0, 1, 2];
    sheet.faceuse_same.insert(3, true);
    sheet.face_loop_count.push(1);
    sheet.face_surface.push(SurfaceKind::Plane);
    sheet.loop_edgeuse_count.push(1);
    sheet.loop_vertex.push(0);
    sheet.edgeuse_edge.push(1);
    sheet.edgeuse_same.push(true);
    frame(
        [0.0, 0.0, 3.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 0.0],
        &mut sheet.planes,
    );
    let solid = brep(&sheet, 1.0).unwrap();
    assert_eq!(solid.skipped, ["face 3, which bounds no solid"]);

    let mut open = drum();
    open.shell_faceuse_count = vec![2, 2];
    open.faceuse_face = vec![0, 1, 0, 1];
    open.faceuse_same = vec![true, true, false, false];
    let refusal = brep(&open, 1.0).unwrap_err();
    assert_eq!(refusal.code, "brep-array.not-solid");
    assert_eq!(
        &*refusal.detail,
        "its faces do not close into a solid: only one meets edge 1"
    );
}
