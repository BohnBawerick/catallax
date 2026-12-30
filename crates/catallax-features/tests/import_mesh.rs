//! Closed mesh import in the B-rep, RECIPE.md section 4.19 and PLAN M22.

use catallax_features::{BuildError, ImportFiles, evaluate_with_files};
use catallax_import::sha256_hex;
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{Origin, Recipe, Role, StepId};
use serde_json::{Value, json};

type Tri = [usize; 3];

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

/// An axis box's corners and twelve outward triangles; `inward` reverses them.
fn cuboid(lo: [i64; 3], hi: [i64; 3], first: usize, inward: bool) -> (Vec<[i64; 3]>, Vec<Tri>) {
    let corners = (0..8)
        .map(|i| std::array::from_fn(|a| if i >> a & 1 == 0 { lo[a] } else { hi[a] }))
        .collect();
    let faces: [[usize; 4]; 6] = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let triangles = faces
        .iter()
        .flat_map(|f| [[f[0], f[1], f[2]], [f[0], f[2], f[3]]])
        .map(|t: Tri| {
            let t = t.map(|v| v + first);
            if inward { [t[0], t[2], t[1]] } else { t }
        })
        .collect();
    (corners, triangles)
}

fn ascii(points: &[[i64; 3]], triangles: &[Tri]) -> Vec<u8> {
    let mut s = String::from("solid part\n");
    for t in triangles {
        s.push_str("facet normal 0 0 0\nouter loop\n");
        for &v in t {
            let [x, y, z] = points[v];
            s.push_str(&format!("vertex {x} {y} {z}\n"));
        }
        s.push_str("endloop\nendfacet\n");
    }
    s.push_str("endsolid part\n");
    s.into_bytes()
}

fn recipe(hash: &str, scale: &str, rotation: [&str; 4], translation: [&str; 3]) -> Recipe {
    Recipe::parse(
        &json!({
            "format": "catallax-recipe/4",
            "name": "mesh import",
            "steps": [{
                "id": "scan", "op": "import_mesh",
                "file": {"name": "part.stl", "sha256": hash},
                "pose": {"rotation": rotation, "translation": translation},
                "scale": scale
            }],
            "result": "scan"
        })
        .to_string(),
    )
    .unwrap()
}

fn build(bytes: &[u8]) -> Result<catallax_features::Built, BuildError> {
    build_posed(bytes, "1", ["1", "0", "0", "0"], ["0", "0", "0"])
}

fn build_posed(
    bytes: &[u8],
    scale: &str,
    rotation: [&str; 4],
    translation: [&str; 3],
) -> Result<catallax_features::Built, BuildError> {
    let hash = sha256_hex(bytes);
    let files = ImportFiles::from([(hash.clone(), bytes)]);
    evaluate_with_files(
        &recipe(&hash, scale, rotation, translation),
        &files,
        &mut Decider::default(),
    )
}

fn exact_volume(built: &catallax_features::Built) -> Rational {
    let v = volume(
        &built.model,
        built.result,
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_eq!(v.lo, v.hi, "a planar polyhedron has an exact volume");
    v.lo
}

fn refusal(bytes: &[u8]) -> String {
    match build(bytes) {
        Err(BuildError::Geometry { step, refusal }) => {
            assert_eq!(step.as_str(), "scan");
            refusal.code.to_string()
        }
        other => panic!("expected a typed geometry refusal, got {other:?}"),
    }
}

/// A square frame: a 6 by 6 block with a 2 by 2 hole through it, height `h`.
/// Its top and bottom faces each have a hole loop, and its genus is one.
fn frame(h: i64) -> (Vec<[i64; 3]>, Vec<Tri>) {
    let outer = [[0, 0], [6, 0], [6, 6], [0, 6]];
    let inner = [[2, 2], [4, 2], [4, 4], [2, 4]];
    let mut points = Vec::new();
    for z in [0, h] {
        for [x, y] in outer.iter().chain(&inner) {
            points.push([*x, *y, z]);
        }
    }
    // Indices: bottom outer 0-3, bottom inner 4-7, top outer 8-11, top inner 12-15.
    let mut triangles = Vec::new();
    for i in 0..4 {
        let j = (i + 1) % 4;
        let (o, oj, n, nj) = (i, j, 4 + i, 4 + j);
        // Top annulus faces up, bottom faces down.
        triangles.push([8 + o, 8 + oj, 8 + nj]);
        triangles.push([8 + o, 8 + nj, 8 + n]);
        triangles.push([o, nj, oj]);
        triangles.push([o, n, nj]);
        // Outer wall faces away from the centre, inner wall towards it.
        triangles.push([o, oj, 8 + oj]);
        triangles.push([o, 8 + oj, 8 + o]);
        triangles.push([n, 8 + nj, nj]);
        triangles.push([n, 8 + n, 8 + nj]);
    }
    (points, triangles)
}

#[test]
fn a_closed_mesh_builds_an_exact_solid_with_merged_planar_faces() {
    let (points, triangles) = cuboid([0, 0, 0], [3, 4, 5], 0, false);
    let built = build(&ascii(&points, &triangles)).unwrap();
    assert!(built.model.check(built.result).is_empty());
    let counts = built.model.counts(built.result);
    assert_eq!(
        (counts.lumps, counts.shells, counts.faces, counts.edges),
        (1, 1, 6, 12)
    );
    assert_eq!(exact_volume(&built), q("60"));
    // Each face is named for its first triangle in the file.
    let names: Vec<Vec<Origin>> = built
        .model
        .faces_of_body(built.result)
        .iter()
        .map(|face| built.model.face_origins(*face).to_vec())
        .collect();
    let key = |n: usize| Role::Imported {
        key: format!("t{}", 2 * n),
    };
    let named = (0..6).map(|n| {
        vec![Origin {
            step: StepId::new("scan").unwrap(),
            role: key(n),
        }]
    });
    assert_eq!(names, named.collect::<Vec<_>>());
}

/// The imported 30 x 40 x 50 box with `more` steps after it.
fn build_with(more: &[Value]) -> catallax_features::Built {
    let (points, triangles) = cuboid([0, 0, 0], [30, 40, 50], 0, false);
    let bytes = ascii(&points, &triangles);
    let hash = sha256_hex(&bytes);
    let import = |id: &str, shift: &str| {
        json!({"id": id, "op": "import_mesh", "file": {"name": "part.stl", "sha256": hash},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": [shift, shift, shift]},
            "scale": "1"})
    };
    let mut steps = vec![import("scan", "0"), import("other", "10")];
    steps.extend(more.iter().cloned());
    let result = &steps[steps.len() - 1]["id"];
    let recipe = json!({"format": "catallax-recipe/5", "name": "mesh import",
        "steps": steps, "result": result});
    let files = ImportFiles::from([(hash.clone(), &bytes[..])]);
    let built = evaluate_with_files(
        &Recipe::parse(&recipe.to_string()).unwrap(),
        &files,
        &mut Decider::default(),
    )
    .unwrap_or_else(|error| panic!("{more:?}: {error}"));
    assert!(built.model.check(built.result).is_empty(), "{more:?}");
    built
}

/// Every step after a mesh import tells its faces apart, so a colour, a sketch
/// or a fillet on one of them stays on it.
#[test]
fn each_face_keeps_a_name_of_its_own_through_every_later_step() {
    let face = |key: &str| json!({"step": "scan", "role": {"imported": {"key": key}}});
    let (top, side) = (face("t2"), face("t10"));
    let moved = json!({"rotation": ["1", "0", "0", "0"], "translation": ["20", "30", "40"]});
    let steps = [
        (
            7,
            json!({"op": "fillet", "body": "scan", "radius": "3",
            "edges": [{"between": [top, side]}]}),
        ),
        (
            7,
            json!({"op": "chamfer", "body": "scan", "distance": "3",
            "edges": [{"between": [top, side]}]}),
        ),
        (
            11,
            json!({"op": "shell", "body": "scan", "open": [{"face": top}], "thickness": "2"}),
        ),
        (6, json!({"op": "offset", "body": "scan", "distance": "-2"})),
        (26, json!({"op": "offset", "body": "scan", "distance": "2"})),
        (
            12,
            json!({"op": "pattern", "body": "scan",
            "layout": {"linear": {"vector": ["100", "0", "0"], "count": 2}}}),
        ),
        (
            12,
            json!({"op": "mirror", "body": "scan", "keep_original": true,
            "plane": {"point": ["-10", "0", "0"], "normal": ["1", "0", "0"]}}),
        ),
        (
            6,
            json!({"op": "mesh_decimate", "body": "scan", "triangles": 12}),
        ),
        (
            9,
            json!({"op": "mesh_boolean", "kind": "subtract", "target": "scan", "tool": "other"}),
        ),
        (
            9,
            json!({"op": "boolean", "kind": "subtract", "target": "scan", "tool": "other"}),
        ),
        (
            9,
            json!({"op": "boolean", "kind": "subtract", "target": "scan", "tool": "block"}),
        ),
    ];
    for (faces, mut step) in steps {
        step["id"] = "last".into();
        let block =
            json!({"id": "block", "op": "block", "size": ["40", "40", "40"], "pose": moved});
        let built = build_with(&[block, step.clone()]);
        let found = built.model.faces_of_body(built.result);
        let names: std::collections::HashSet<&[Origin]> = found
            .iter()
            .map(|face| built.model.face_origins(*face))
            .collect();
        assert_eq!((found.len(), names.len()), (faces, faces), "{step}");
        assert!(!names.contains(&[][..]), "{step}");
    }
}

/// The meshes `m0`, `m1` and so on, with `more` steps after them.
fn build_from(
    meshes: &[(Vec<[i64; 3]>, Vec<Tri>)],
    more: &[Value],
) -> Result<catallax_features::Built, BuildError> {
    let bytes: Vec<Vec<u8>> = meshes.iter().map(|(p, t)| ascii(p, t)).collect();
    let import = |(n, bytes): (usize, &Vec<u8>)| {
        json!({"id": format!("m{n}"), "op": "import_mesh", "scale": "1",
            "file": {"name": "part.stl", "sha256": sha256_hex(bytes)},
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})
    };
    let mut steps: Vec<Value> = bytes.iter().enumerate().map(import).collect();
    steps.extend(more.iter().cloned());
    let result = &steps[steps.len() - 1]["id"];
    let recipe = json!({"format": "catallax-recipe/5", "name": "mesh steps",
        "steps": steps, "result": result});
    let files: ImportFiles = bytes.iter().map(|b| (sha256_hex(b), &b[..])).collect();
    evaluate_with_files(
        &Recipe::parse(&recipe.to_string()).unwrap(),
        &files,
        &mut Decider::default(),
    )
}

/// The keys of the faces, after checking that every edge has a name. It has one
/// only where the two faces it lies between are called differently.
fn keys(built: &catallax_features::Built) -> Vec<String> {
    assert!(built.model.check(built.result).is_empty());
    for edge in built.model.edges_of_body(built.result) {
        assert!(built.model.edge_name(built.result, edge).is_some());
    }
    let faces = built.model.faces_of_body(built.result);
    let key = |face: &_| match &built.model.face_origins(*face)[0].role {
        Role::Imported { key } => key.clone(),
        role => panic!("{role:?}"),
    };
    faces.iter().map(key).collect()
}

/// A name belongs to one plane. A step that bends or cuts a face into pieces
/// that meet ends its name, and each piece has one of its own from then on.
#[test]
fn faces_that_a_mesh_step_makes_of_one_face_do_not_share_its_name() {
    // A box of twelve triangles. Four fewer bend two of its sides.
    let solid = [cuboid([0, 0, 0], [30, 40, 50], 0, false)];
    let fewer = json!({"id": "fewer", "op": "mesh_decimate", "body": "m0", "triangles": 8});
    let after = |more: Value| build_from(&solid, &[fewer.clone(), more]);
    let decimated = build_from(&solid, std::slice::from_ref(&fewer)).unwrap();
    assert_eq!(
        keys(&decimated),
        ["t0", "t2", "t4", "t6", "t8.8", "t8.9", "t10.10", "t10.11"]
    );
    for distance in ["1", "-1"] {
        let offset = json!({"id": "last", "op": "offset", "body": "fewer", "distance": distance});
        let built = after(offset).unwrap();
        assert!(built.model.check(built.result).is_empty());
    }
    let round = |between: Value| {
        json!({"id": "last", "op": "fillet", "body": "fewer", "radius": "1",
            "edges": [{"between": between}]})
    };
    // Each edge is found by its name, also the one that bends an old face.
    let edges = decimated.model.edges_of_body(decimated.result);
    assert_eq!(edges.len(), 12);
    for edge in edges {
        let name = decimated.model.edge_name(decimated.result, edge).unwrap();
        let rounded = after(round(json!(name.between()))).unwrap();
        let faces = rounded.model.faces_of_body(rounded.result).len();
        assert_eq!(faces, 9, "{name:?}");
    }
    // The old name chooses nothing now, and the step that used it says so.
    let face = |key: &str| json!({"step": "m0", "role": {"imported": {"key": key}}});
    let lost = |more: Value| after(more).unwrap_err().to_string();
    let old = lost(round(json!([face("t8"), face("t0")])));
    assert!(old.contains("fillet.lost-edge"), "{old}");
    let old = lost(json!({"id": "last", "op": "shell", "body": "fewer",
        "open": [{"face": face("t8")}], "thickness": "2"}));
    assert!(
        old.contains("no input face") || old.contains("lost-face"),
        "{old}"
    );

    // Two pits whose rims touch at one corner, in the top of a block: the top
    // passes that corner twice and is built triangle by triangle.
    let pit = |x: i64| {
        let points = [
            [5, 0, 0],
            [0, 5, 0],
            [-5, 0, 0],
            [0, -5, 0],
            [0, 0, 5],
            [0, 0, -5],
        ];
        let points = points.map(|p| [p[0] + x, p[1], p[2]]).to_vec();
        let sides = (0..4).flat_map(|i| [[i, (i + 1) % 4, 4], [(i + 1) % 4, i, 5]]);
        (points, sides.collect::<Vec<Tri>>())
    };
    let block = cuboid([-20, -20, -20], [20, 20, 0], 0, false);
    let cut = |id: &str, target: &str, tool: &str| json!({"id": id, "op": "mesh_boolean", "kind": "subtract", "target": target, "tool": tool});
    let steps = [cut("one", "m0", "m1"), cut("two", "one", "m2")];
    let pitted = keys(&build_from(&[block, pit(-5), pit(5)], &steps).unwrap());
    let distinct: std::collections::BTreeSet<&String> = pitted.iter().collect();
    // The pits are two files, so their keys repeat; the top's do not.
    let tops = |keys: Vec<&String>| keys.iter().filter(|key| key.starts_with("t2.")).count();
    let count = tops(pitted.iter().collect());
    assert!(
        count > 2 && count == tops(distinct.into_iter().collect()),
        "{pitted:?}"
    );
}

/// Recipes saved while a mesh had one name for its whole surface still choose
/// what they chose: every face of the import, also through a copy.
#[test]
fn a_reference_to_the_whole_mesh_still_means_each_of_its_faces() {
    let old = json!({"step": "scan", "role": "mesh"});
    let copy = json!({"step": "two", "role": {"copy": {"instance": 1, "of": old}}});
    let two = json!({"id": "two", "op": "pattern", "body": "scan",
        "layout": {"linear": {"vector": ["100", "0", "0"], "count": 2}}});
    let fillet = |body: &str, edges: Value| json!({"id": "round", "op": "fillet", "body": body, "radius": "3", "edges": edges});
    let between = |a: &Value| json!([{"between": [a, a]}]);
    let faces = |steps: &[Value]| {
        let built = build_with(steps);
        built.model.faces_of_body(built.result).len()
    };
    // Six faces, twelve edges and eight corners.
    assert_eq!(faces(&[fillet("scan", between(&old))]), 26);
    assert_eq!(faces(&[two.clone(), fillet("two", between(&copy))]), 6 + 26);
    let near = json!({"face": old, "near": ["15", "20", "50"]});
    let shell = json!({"id": "last", "op": "shell", "body": "scan", "open": [near],
        "thickness": "2"});
    assert_eq!(faces(&[shell]), 11);
}

#[test]
fn a_cavity_is_an_inner_shell_and_a_hole_is_an_inner_loop() {
    let (mut points, mut triangles) = cuboid([0, 0, 0], [6, 6, 6], 0, false);
    let (inner, inner_triangles) = cuboid([2, 2, 2], [4, 4, 4], 8, true);
    points.extend(inner);
    triangles.extend(inner_triangles);
    let built = build(&ascii(&points, &triangles)).unwrap();
    assert!(built.model.check(built.result).is_empty());
    let counts = built.model.counts(built.result);
    assert_eq!((counts.lumps, counts.shells, counts.faces), (1, 2, 12));
    assert_eq!(exact_volume(&built), q("208"));

    let (points, triangles) = frame(3);
    let built = build(&ascii(&points, &triangles)).unwrap();
    assert!(
        built.model.check(built.result).is_empty(),
        "{:?}",
        built.model.check(built.result)
    );
    let counts = built.model.counts(built.result);
    assert_eq!((counts.faces, counts.loops), (10, 12));
    assert_eq!(exact_volume(&built), q("96"));
}

#[test]
fn scale_and_pose_place_the_exact_solid() {
    let (points, triangles) = cuboid([0, 0, 0], [1, 2, 3], 0, false);
    let bytes = ascii(&points, &triangles);
    // A quarter turn about z, then a translation, with 25.4 mm per file unit.
    let built = build_posed(&bytes, "25.4", ["1", "0", "0", "1"], ["10", "0", "-1"]).unwrap();
    assert!(built.model.check(built.result).is_empty());
    assert_eq!(
        exact_volume(&built),
        q("6") * q("25.4") * q("25.4") * q("25.4")
    );
    let bounds = catallax_measure::bounding_box(
        &built.model,
        built.result,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value
    .unwrap();
    // The measured box is an outward enclosure of the exact placed corners.
    let near = |enclosure: &Rational, exact: &str| {
        let gap = (enclosure - &q(exact)).abs();
        assert!(gap < q("1e-9"), "{enclosure} is not near {exact}");
    };
    near(&bounds.min[0], "-40.8");
    near(&bounds.max[0], "10");
    near(&bounds.max[1], "25.4");
    near(&bounds.min[2], "-1");
    near(&bounds.max[2], "75.2");
}

#[test]
fn open_and_crossing_meshes_are_refused_as_impossible_with_the_reason() {
    let (points, mut triangles) = cuboid([0, 0, 0], [2, 2, 2], 0, false);
    let closed = triangles.clone();
    triangles.pop();
    assert_eq!(refusal(&ascii(&points, &triangles)), "import.mesh-open");
    let (mut points, mut triangles) = (points, closed);
    let (other, other_triangles) = cuboid([1, 1, 1], [3, 3, 3], 8, false);
    points.extend(other);
    triangles.extend(other_triangles);
    assert_eq!(refusal(&ascii(&points, &triangles)), "import.mesh-crossing");
}

#[test]
fn missing_or_changed_bytes_are_recipe_errors_and_zero_scale_is_impossible() {
    let (points, triangles) = cuboid([0, 0, 0], [2, 2, 2], 0, false);
    let bytes = ascii(&points, &triangles);
    let hash = sha256_hex(&bytes);
    let saved = recipe(&hash, "1", ["1", "0", "0", "0"], ["0", "0", "0"]);
    let missing =
        evaluate_with_files(&saved, &ImportFiles::new(), &mut Decider::default()).unwrap_err();
    assert!(matches!(&missing, BuildError::Recipe(_)), "{missing}");
    assert!(
        missing.to_string().contains("missing mesh source"),
        "{missing}"
    );
    let changed = b"solid x\nendsolid x\n";
    let files = ImportFiles::from([(hash.clone(), &changed[..])]);
    let wrong = evaluate_with_files(&saved, &files, &mut Decider::default()).unwrap_err();
    assert!(wrong.to_string().contains("sha256 mismatch"), "{wrong}");
    let zero = build_posed(&bytes, "0", ["1", "0", "0", "0"], ["0", "0", "0"]).unwrap_err();
    assert!(
        matches!(
            &zero,
            BuildError::Geometry { refusal, .. } if refusal.code == "import.mesh-scale"
        ),
        "{zero}"
    );
}

#[test]
fn an_empty_mesh_builds_the_empty_solid() {
    let built = build(b"solid nothing\nendsolid nothing\n").unwrap();
    assert_eq!(built.model.counts(built.result).faces, 0);
}
