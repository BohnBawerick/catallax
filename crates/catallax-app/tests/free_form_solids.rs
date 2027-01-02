//! Meshes of sculpted parts become solids with smooth faces that take a cut, a hole
//! and a fillet.

use std::collections::BTreeSet;
use std::sync::Arc;
use std::time::{Duration, Instant};

use catallax_app::scene::{
    FitOptions, FittedFace, FittedSurface, MeshSolid, SceneMesh, SolidFile, solid_from_mesh,
};
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{OpenedStep, Tier, open_step};
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_mesh::{PreviewOptions, preview_body};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

type Mesh = (Vec<[f64; 3]>, Vec<[u32; 3]>);

const TOLERANCE: f64 = 0.2;

fn at(x: &str, y: &str, z: &str) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": [x, y, z]})
}

fn block(id: &str, size: [&str; 3], pose: Value) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": pose})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// A pebble: a box cage whose surface is round all over, longer than it is wide.
fn pebble() -> Value {
    let corner = |k: usize| {
        [
            ["-24", "24"][k & 1],
            ["-16", "16"][k >> 1 & 1],
            ["-12", "12"][k >> 2],
        ]
    };
    json!({"id": "pebble", "op": "form", "cage": {
        "form": 1,
        "points": (0..8).map(corner).collect::<Vec<_>>(),
        "point_ids": [1, 2, 3, 4, 5, 6, 7, 8],
        "faces": [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]],
        "face_ids": [9, 10, 11, 12, 13, 14],
        "next_id": 15,
    }})
}

/// The pebble on a flat foot, like a computer mouse.
fn mouse() -> Vec<Value> {
    vec![
        pebble(),
        block("under", ["100", "100", "40"], at("-50", "-50", "-44")),
        boolean("mouse", "subtract", "pebble", "under"),
    ]
}

fn evaluated(steps: &[Value], files: &ImportFiles, opened: &OpenedFiles) -> EvaluationOutcome {
    let result = &steps[steps.len() - 1]["id"];
    let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": steps,
        "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    evaluate_outcome_with_opened(&recipe, None, files, opened, &mut Decider::default()).unwrap()
}

fn cubic_mm(outcome: &EvaluationOutcome) -> f64 {
    let dec = &mut Decider::default();
    let EvaluationOutcome::Model(made) = outcome;
    if let Some(opened) = made.opened() {
        return weigh_opened(opened, 0, WITHIN, dec).unwrap().0.volume.value;
    }
    let (model, body) = made.solids(dec).unwrap()[0];
    let weight = weigh_body(model, body, WITHIN, &mut Decider::default());
    weight.unwrap().volume.value
}

/// The part's display mesh, each corner moved by up to `noise`.
fn drawn(outcome: &EvaluationOutcome, chord: &str, noise: f64) -> Mesh {
    let options = PreviewOptions {
        chord_tolerance: Rational::parse(chord).unwrap(),
        angular_deviation: None,
        max_vertices: 100_000,
    };
    let EvaluationOutcome::Model(made) = outcome;
    let (model, body) = made.solids(&mut Decider::default()).unwrap()[0];
    let mesh = preview_body(model, body, &options, &mut Decider::default()).unwrap();
    // Equal numbers each time: a linear congruential generator.
    let mut state = 1u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    };
    let moved = |p: &[f64; 3]| p.map(|x| f64::from((x + noise * next()) as f32));
    let points = mesh.positions.iter().map(moved).collect();
    let triangles = mesh.triangles.iter().map(|t| t.vertices.map(|v| v as u32));
    (points, triangles.collect())
}

fn fitted(mesh: &Mesh, options: FitOptions, dec: &mut Decider) -> Result<MeshSolid, Refusal> {
    let mesh = SceneMesh {
        points: &mesh.0,
        triangles: &mesh.1,
        millimetres_per_unit: 1.0,
    };
    solid_from_mesh(&mesh, Some(&options), dec)
}

fn options() -> FitOptions {
    FitOptions {
        tolerance_mm: TOLERANCE,
        ..FitOptions::default()
    }
}

fn opened(solid: &MeshSolid) -> OpenedStep {
    let id = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    open_step(&solid.file, &solid.sha256, &id, Default::default(), dec).unwrap()
}

/// How many spline faces a solid has, and how many others. Every triangle of the
/// mesh is in one face.
fn faces(solid: &MeshSolid, mesh: &Mesh) -> [usize; 2] {
    let mut own: Vec<u32> = solid
        .faces
        .iter()
        .flat_map(|f| f.triangles.clone())
        .collect();
    own.sort_unstable();
    assert_eq!(own, (0..mesh.1.len() as u32).collect::<Vec<_>>());
    let smooth = solid
        .faces
        .iter()
        .filter(|f| matches!(f.surface, FittedSurface::FreeForm(_)));
    let smooth = smooth.count();
    [smooth, solid.faces.len() - smooth]
}

fn all_fitted(solid: &MeshSolid) {
    let why: Vec<&str> = solid.unfitted.iter().map(|u| u.reason.as_str()).collect();
    assert!(solid.kind == SolidFile::Step && why.is_empty(), "{why:?}");
}

fn near(a: f64, b: f64, share: f64) {
    assert!((a / b - 1.0).abs() < share, "{a} against {b}");
}

#[test]
fn a_sculpted_part_takes_a_cut_a_hole_and_a_fillet() {
    let none = (ImportFiles::new(), OpenedFiles::new());
    let part = evaluated(&mouse(), &none.0, &none.1);
    let mesh = drawn(&part, "0.03", 0.0);
    let solid = fitted(&mesh, options(), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let [smooth, flat] = faces(&solid, &mesh);
    assert!(
        (1..=10).contains(&smooth) && flat == 1,
        "{smooth} and {flat}"
    );
    assert!(solid.deviation_mm <= TOLERANCE);
    let opened = opened(&solid);
    assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
    let dec = &mut Decider::default();
    let weight = weigh_opened(&opened, 0, WITHIN, dec).unwrap().0;
    near(weight.volume.value, cubic_mm(&part), 1e-3);

    let foot = solid
        .faces
        .iter()
        .find(|f| f.surface.kind() == "plane")
        .unwrap();
    let more = |body: &str, foot: Value| {
        vec![
            block("half-tool", ["100", "100", "40"], at("2", "-50", "-20")),
            boolean("half", "subtract", body, "half-tool"),
            json!({"id": "bore", "op": "hole", "target": body, "diameter": "6",
                "depth": "through", "tip": "flat", "at": [{"id": "h", "point": ["1", "2", "-4"],
                "direction": ["0", "0", "1"]}]}),
            json!({"id": "mouth", "op": "fillet", "body": "bore", "radius": "1", "edges":
                [{"between": [foot, {"step": "bore", "role": {"hole": {"at": "h", "part": "wall"}}}]}]}),
        ]
    };
    let imported = json!({"step": "part", "role": {"imported": {"key": foot.key}}});
    let cut = json!({"step": "under", "role": "end"});
    let mut first = serde_json::to_value(solid.import("part")).unwrap();
    first["id"] = "part".into();
    let mut own = vec![first];
    own.extend(more("part", imported));
    let mut true_ones = mouse();
    true_ones.extend(more("mouse", cut));
    let files = ImportFiles::from([(solid.sha256.clone(), solid.file.as_slice())]);
    let kept = OpenedFiles::from([(solid.sha256.clone(), Arc::new(opened))]);
    for (own_to, true_to) in [(3, 5), (4, 6), (5, 7)] {
        let made = cubic_mm(&evaluated(&own[..own_to], &files, &kept));
        let truth = cubic_mm(&evaluated(&true_ones[..true_to], &none.0, &none.1));
        near(made, truth, 1e-3);
    }
}

/// Noise of a tenth of the tolerance takes no more faces and costs no accuracy.
#[test]
fn a_noisy_sculpted_part_keeps_its_few_smooth_faces() {
    let part = evaluated(&mouse(), &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.03", 0.1 * TOLERANCE);
    let solid = fitted(&mesh, options(), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let [smooth, flat] = faces(&solid, &mesh);
    assert!(
        (1..=16).contains(&smooth) && flat <= 3,
        "{smooth} and {flat}"
    );
    assert!(solid.deviation_mm <= TOLERANCE);
    let dec = &mut Decider::default();
    let weight = weigh_opened(&opened(&solid), 0, WITHIN, dec).unwrap().0;
    near(weight.volume.value, cubic_mm(&part), 3e-3);
}

/// Where the simple faces alone make a solid that says most of a part, spline faces take
/// none of them away and lie within half of the tolerance. A single triangle of the bump that
/// was read as a plane is no such face.
#[test]
fn spline_faces_only_add_to_a_part_of_simple_ones() {
    let mut bump = pebble();
    for point in bump["cage"]["points"].as_array_mut().unwrap() {
        for x in point.as_array_mut().unwrap() {
            let wide: f64 = x.as_str().unwrap().parse().unwrap();
            *x = json!((wide / 8.0).to_string());
        }
    }
    let steps = [
        bump,
        block("plate", ["60", "30", "6"], at("-20", "-15", "-6")),
        boolean("cast", "union", "plate", "pebble"),
        json!({"id": "pin", "op": "cylinder", "radius": "4", "height": "20", "pose": at("32", "0", "-15")}),
        boolean("part", "subtract", "cast", "pin"),
    ];
    let part = evaluated(&steps, &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.01", 0.0);
    let plain = FitOptions {
        free_form: false,
        ..fine(0.05)
    };
    let [plain, free] =
        [plain, fine(0.05)].map(|options| fitted(&mesh, options, &mut Decider::default()).unwrap());
    assert_eq!(plain.kind, SolidFile::Step);
    assert!(plain.faces.iter().any(|f| f.facet));
    all_fitted(&free);
    for kind in ["plane", "cylinder"] {
        let said = plain.faces.iter().filter(|f| f.triangles.len() > 1);
        let said = said.filter(|f| !f.facet && f.surface.kind() == kind);
        assert_eq!(kinds(&free, kind), said.count(), "{kind}");
    }
    assert!(kinds(&free, "spline") >= 1);
    assert!(free.deviation_mm <= 0.025, "{}", free.deviation_mm);
    faces(&free, &mesh);
    near(cubic_mm_of(&free), cubic_mm(&part), 1e-4);
}

/// Noise turns the slivers along a foot any way. They still belong to the foot, and do not
/// cut the skin above it into many faces.
#[test]
fn a_noisy_foot_takes_its_slivers_back() {
    let cage = include_str!("../../catallax-features/tests/fixtures/forms/mouse.json");
    let cage: Value = serde_json::from_str(cage).unwrap();
    let steps = [
        json!({"id": "form", "op": "form", "cage": cage}),
        block("under", ["400", "400", "300"], at("-200", "-200", "-300")),
        boolean("part", "subtract", "form", "under"),
    ];
    let part = evaluated(&steps, &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.02", 0.005);
    let solid = fitted(&mesh, fine(0.05), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    assert_eq!(kinds(&solid, "plane"), 1);
    assert!(solid.faces.len() <= 7, "{}", solid.faces.len());
    near(cubic_mm_of(&solid), cubic_mm(&part), 1e-3);
}

/// A pebble cast onto a drilled plate: the plate and its bore are as they were.
#[test]
fn flat_and_round_faces_beside_a_sculpted_one_stay_what_they_are() {
    let mut steps = vec![
        pebble(),
        block("plate", ["60", "30", "6"], at("-20", "-15", "-9")),
        boolean("cast", "union", "pebble", "plate"),
        json!({"id": "pin", "op": "cylinder", "radius": "4", "height": "20", "pose": at("32", "0", "-15")}),
    ];
    steps.push(boolean("part", "subtract", "cast", "pin"));
    let part = evaluated(&steps, &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.03", 0.0);
    let solid = fitted(&mesh, options(), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let of = |kind: &str| {
        let found = solid
            .faces
            .iter()
            .filter(|f| !f.facet && f.surface.kind() == kind);
        found.count()
    };
    assert_eq!([of("plane"), of("cylinder")], [6, 1]);
    assert!((1..=14).contains(&of("spline")), "{}", of("spline"));
    let dec = &mut Decider::default();
    let weight = weigh_opened(&opened(&solid), 0, WITHIN, dec).unwrap().0;
    near(weight.volume.value, cubic_mm(&part), 1e-3);
}

/// What no smooth face follows stays flat, and so does a sculpted part where nobody
/// asks for spline faces.
#[test]
fn a_part_that_gets_no_spline_faces_stays_flat_and_says_why() {
    let part = evaluated(&mouse(), &ImportFiles::new(), &OpenedFiles::new());
    let smooth = drawn(&part, "0.2", 0.0);
    let plain = FitOptions {
        free_form: false,
        ..options()
    };
    // Spikes ten times as high as the tolerance.
    let rough = drawn(&part, "0.2", 10.0 * TOLERANCE);
    for (mesh, options) in [(&smooth, plain), (&rough, options())] {
        let solid = match fitted(mesh, options, &mut Decider::default()) {
            Ok(solid) => solid,
            // Spikes may also run through each other.
            Err(refusal) => {
                assert_eq!(refusal.code, "import.mesh-crossing");
                continue;
            }
        };
        assert_eq!(solid.kind, SolidFile::Mesh);
        assert!(solid.faces.iter().all(|f| f.facet), "{}", solid.faces.len());
        assert!(!solid.unfitted[0].reason.is_empty());
        faces(&solid, mesh);
    }
}

/// Cancel is a deadline. Fitting then ends soon, with the flat solid.
#[test]
fn fitting_a_sculpted_part_stops_at_the_deadline() {
    let part = evaluated(&mouse(), &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.03", 0.0);
    for after in [50, 200, 400] {
        let dec = &mut Decider::default();
        let start = Instant::now();
        dec.set_deadline(Some(start + Duration::from_millis(after)));
        let made = fitted(&mesh, options(), dec);
        assert!(
            start.elapsed() < Duration::from_secs(5),
            "{:?}",
            start.elapsed()
        );
        if let Ok(made) = made {
            let late = made.kind == SolidFile::Mesh;
            assert!(!late || made.unfitted[0].reason == "fitting its faces took too long");
        }
    }
}

/// A round along the whole rim of the foot crosses the smooth edges that end there.
#[test]
fn a_round_runs_along_a_rim_over_smooth_edges() {
    let part = evaluated(&mouse(), &ImportFiles::new(), &OpenedFiles::new());
    let mesh = drawn(&part, "0.03", 0.0);
    let solid = fitted(&mesh, options(), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let plane = |f: &&FittedFace| f.surface.kind() == "plane";
    let foot = solid.faces.iter().find(plane).unwrap();
    let sides = |f: &FittedFace| -> BTreeSet<[u32; 2]> {
        let of = |&t: &u32| {
            let [a, b, c] = mesh.1[t as usize];
            [[a, b], [b, c], [c, a]].map(|[a, b]| [a.min(b), a.max(b)])
        };
        f.triangles.iter().flat_map(of).collect()
    };
    let own = sides(foot);
    let beside = |f: &&FittedFace| f.key != foot.key && !sides(f).is_disjoint(&own);
    let face = |key: &str| json!({"step": "part", "role": {"imported": {"key": key}}});
    let edge = |f: &FittedFace| json!({"between": [face(&foot.key), face(&f.key)]});
    let rim: Vec<Value> = solid.faces.iter().filter(beside).map(edge).collect();
    assert!(rim.len() > 1, "no smooth edge ends at the foot");
    let mut first = serde_json::to_value(solid.import("part")).unwrap();
    first["id"] = "part".into();
    let round = json!({"id": "rim", "op": "fillet", "body": "part", "radius": "1/2", "edges": rim});
    let files = ImportFiles::from([(solid.sha256.clone(), solid.file.as_slice())]);
    let kept = OpenedFiles::from([(solid.sha256.clone(), Arc::new(opened(&solid)))]);
    let whole = cubic_mm(&evaluated(&[first.clone()], &files, &kept));
    let rounded = cubic_mm(&evaluated(&[first, round], &files, &kept));
    // A hundred millimetres of rim lose about a hundredth of a square millimetre each.
    assert!(
        (0.3..5.0).contains(&(whole - rounded)),
        "{whole} and {rounded}"
    );
}

/// A mesh as another program wrote it: a binary STL file.
fn from_stl(bytes: &[u8]) -> Mesh {
    let number = |at: usize| f32::from_le_bytes(bytes[at..at + 4].try_into().unwrap());
    let count = u32::from_le_bytes(bytes[80..84].try_into().unwrap());
    let corner = |k: u32| {
        let at = 84 + 50 * (k / 3) as usize + 12 * (1 + k % 3) as usize;
        [0, 4, 8].map(|i| f64::from(number(at + i)))
    };
    let points = (0..3 * count).map(corner).collect();
    let triangles = (0..count).map(|t| [3 * t, 3 * t + 1, 3 * t + 2]);
    (points, triangles.collect())
}

fn cubic_mm_of(solid: &MeshSolid) -> f64 {
    let opened = opened(solid);
    let weigh = |i| weigh_opened(&opened, i, WITHIN, &mut Decider::default()).unwrap();
    (0..opened.bodies().len())
        .map(|i| weigh(i).0.volume.value)
        .sum()
}

fn kinds(solid: &MeshSolid, kind: &str) -> usize {
    let of = |f: &&FittedFace| !f.facet && f.surface.kind() == kind;
    solid.faces.iter().filter(of).count()
}

/// Turned and extruded parts that OpenCASCADE 8.0.1 drew at 0.03 to 0.06 mm. Any two rings
/// of a turned part lie on a cone, and any few strips of an extruded one on a cylinder.
#[test]
fn meshes_of_another_program_become_smooth_solids() {
    let cases: [(&str, &[u8], f64, usize); 4] = [
        (
            "vase",
            include_bytes!("fixtures/meshes/orvase.stl"),
            90_217.936,
            2,
        ),
        (
            "extrusion",
            include_bytes!("fixtures/meshes/orprism.stl"),
            27_834.448,
            2,
        ),
        (
            "knob",
            include_bytes!("fixtures/meshes/orknob.stl"),
            10_163.446,
            1,
        ),
        (
            "lens",
            include_bytes!("fixtures/meshes/orlens.stl"),
            14_177.648,
            1,
        ),
    ];
    for (name, bytes, truth, flat) in cases {
        let mesh = from_stl(bytes);
        let options = FitOptions {
            tolerance_mm: 0.1,
            ..options()
        };
        let solid = fitted(&mesh, options, &mut Decider::default()).unwrap();
        all_fitted(&solid);
        assert!(solid.faces.len() <= 12, "{name}: {}", solid.faces.len());
        assert_eq!(kinds(&solid, "plane"), flat, "{name}");
        near(cubic_mm_of(&solid), truth, 1e-3);
        if name == "knob" {
            // A hole beside the axis runs through the neck and the foot.
            let mut first = serde_json::to_value(solid.import("part")).unwrap();
            first["id"] = "part".into();
            let bore = json!({"id": "bore", "op": "hole", "target": "part", "diameter": "5",
                "depth": "through", "tip": "flat", "at": [{"id": "h",
                "point": ["3", "2", "33"], "direction": ["0", "0", "-1"]}]});
            let files = ImportFiles::from([(solid.sha256.clone(), solid.file.as_slice())]);
            let kept = OpenedFiles::from([(solid.sha256.clone(), Arc::new(opened(&solid)))]);
            let made = cubic_mm(&evaluated(&[first, bore], &files, &kept));
            near(made, 9_540.788, 1e-3);
        }
    }
}

/// A cone of 0.3 degrees is nearly a cylinder, and one cone all the same.
#[test]
fn a_shallow_cone_is_one_cone() {
    let mesh = from_stl(include_bytes!("fixtures/meshes/orcone.stl"));
    let options = FitOptions {
        tolerance_mm: 0.1,
        ..options()
    };
    let solid = fitted(&mesh, options, &mut Decider::default()).unwrap();
    all_fitted(&solid);
    assert_eq!([kinds(&solid, "cone"), solid.faces.len()], [1, 3]);
    near(cubic_mm_of(&solid), 1_121_132.371, 1e-5);
}

/// A plate of 60 by 40 mm with this top, drawn with squares of 1 mm.
fn plate(top: impl Fn(f64, f64) -> f64) -> Mesh {
    const N: [u32; 2] = [60, 40];
    let place = |i: u32, j: u32| [f64::from(i) - 30.0, f64::from(j) - 20.0];
    let count = (N[0] + 1) * (N[1] + 1);
    let on = |i: u32, j: u32| i * (N[1] + 1) + j;
    let mut points = Vec::new();
    for up in [false, true] {
        for i in 0..=N[0] {
            for j in 0..=N[1] {
                let [x, y] = place(i, j);
                points.push([x, y, if up { top(x, y) } else { 0.0 }]);
            }
        }
    }
    let mut triangles = Vec::new();
    let mut square = |[a, b, c, d]: [u32; 4]| triangles.extend([[a, b, c], [a, c, d]]);
    for i in 0..N[0] {
        for j in 0..N[1] {
            let own = [on(i, j), on(i + 1, j), on(i + 1, j + 1), on(i, j + 1)];
            square(own.map(|v| v + count));
            square([own[0], own[3], own[2], own[1]]);
        }
    }
    let mut wall = |a: u32, b: u32| square([a, b, b + count, a + count]);
    for i in 0..N[0] {
        wall(on(i, 0), on(i + 1, 0));
        wall(on(i + 1, N[1]), on(i, N[1]));
    }
    for j in 0..N[1] {
        wall(on(0, j + 1), on(0, j));
        wall(on(N[0], j), on(N[0], j + 1));
    }
    (points, triangles)
}

fn wave(x: f64, y: f64) -> f64 {
    12.0 + 2.0 * (x / 9.0).sin() * (y / 11.0).cos()
}

/// The same mesh with each corner moved by up to `noise` along each axis.
fn shaken((points, triangles): Mesh, noise: f64) -> Mesh {
    let mut state = 1u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    };
    let moved = points.into_iter().map(|p| p.map(|x| x + noise * next()));
    (moved.collect(), triangles)
}

fn fine(tolerance_mm: f64) -> FitOptions {
    FitOptions {
        tolerance_mm,
        ..FitOptions::default()
    }
}

/// The flat faces beside a wavy one are planes, with noise and without.
#[test]
fn flat_faces_of_a_noisy_part_are_planes() {
    for noise in [0.0, 0.005] {
        let mesh = shaken(plate(wave), noise);
        let solid = fitted(&mesh, fine(0.05), &mut Decider::default()).unwrap();
        all_fitted(&solid);
        let found = ["plane", "spline"].map(|kind| kinds(&solid, kind));
        assert_eq!(found, [5, 1], "with noise of {noise}");
        assert_eq!(solid.faces.len(), 6);
    }
}

/// A crease of 15 degrees parts two faces, and both end cleanly at it.
#[test]
fn a_faint_crease_in_a_wavy_face_stays_sharp() {
    let roof = |x: f64, y: f64| wave(x, y) + 4.0 - 7.5f64.to_radians().tan() * x.abs();
    let solid = fitted(&plate(roof), fine(0.05), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let found = ["plane", "spline"].map(|kind| kinds(&solid, kind));
    assert_eq!(found, [5, 2]);
}

/// Where one spot of a part is crumpled, that spot alone stays flat.
#[test]
fn a_crumpled_spot_does_not_keep_the_rest_from_smooth_faces() {
    let mut mesh = plate(wave);
    for [x, y, z] in &mut mesh.0 {
        let near = (*x - 7.0).hypot(*y - 3.0) < 3.5;
        if near && *z > 0.0 {
            *z += [-0.6, 0.0, 0.6][(*x + 2.0 * *y).rem_euclid(3.0) as usize];
        }
    }
    let solid = fitted(&mesh, fine(0.05), &mut Decider::default()).unwrap();
    assert_eq!(solid.kind, SolidFile::Step);
    let facets = solid.faces.iter().filter(|f| f.facet).count();
    assert!((1..500).contains(&facets), "{facets}");
    assert!(kinds(&solid, "spline") > 0 && kinds(&solid, "plane") >= 5);
    assert!(!solid.unfitted.is_empty());
    faces(&solid, &mesh);
    cubic_mm_of(&solid);
}

/// Two bodies in one mesh are two solids.
#[test]
fn two_bodies_of_one_mesh_are_both_fitted() {
    let (mut points, mut triangles) = plate(wave);
    let count = points.len() as u32;
    let (more, others) = plate(|x, y| wave(y, x) - 2.0);
    points.extend(more.into_iter().map(|[x, y, z]| [x, y + 60.0, z]));
    triangles.extend(others.into_iter().map(|t| t.map(|v| v + count)));
    let mesh = (points, triangles);
    let solid = fitted(&mesh, fine(0.05), &mut Decider::default()).unwrap();
    all_fitted(&solid);
    let found = ["plane", "spline"].map(|kind| kinds(&solid, kind));
    assert_eq!(found, [10, 2]);
    assert_eq!(opened(&solid).bodies().len(), 2);
}
