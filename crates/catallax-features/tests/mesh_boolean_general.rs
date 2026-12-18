//! Mesh Booleans on general input (roadmap 6.13, COVERAGE Q8, RECIPE.md
//! section 4.21): faces in one plane, solids that touch face to face, a mesh
//! with itself, and a generated set of placed pairs whose faces often
//! coincide.
//!
//! Every built answer is checked against exact witnesses that share nothing
//! with the Boolean: the two volume identities V(A u B) + V(A n B) = V(A) +
//! V(B) and V(A - B) + V(A n B) = V(A), and for boxes on a half-unit grid a
//! count of half-unit cells, which also says when a result touches itself
//! along an edge or at a point and so cannot be a manifold solid.

use std::collections::BTreeSet;

use catallax_features::{BuildError, Built, ImportFiles, evaluate_with_files};
use catallax_import::sha256_hex;
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

/// The application's allowance.
const APP_WORK: u64 = 100_000_000;

fn stl(points: &[[f64; 3]], triangles: &[[usize; 3]]) -> Vec<u8> {
    let mut s = String::from("solid part\n");
    for t in triangles {
        s.push_str("facet normal 0 0 0\nouter loop\n");
        for &v in t {
            let [x, y, z] = points[v];
            s.push_str(&format!("vertex {x:.6} {y:.6} {z:.6}\n"));
        }
        s.push_str("endloop\nendfacet\n");
    }
    s.push_str("endsolid part\n");
    s.into_bytes()
}

/// An axis box as twelve outward triangles.
fn cuboid(lo: [f64; 3], hi: [f64; 3]) -> Vec<u8> {
    let points: Vec<[f64; 3]> = (0..8)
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
    let triangles: Vec<[usize; 3]> = faces
        .iter()
        .flat_map(|f| [[f[0], f[1], f[2]], [f[0], f[2], f[3]]])
        .collect();
    stl(&points, &triangles)
}

/// The corners of a regular `n`-gon of radius `r` about the z axis, as the
/// STL writes them (six decimals), so the prism's exact volume can be worked
/// out from the same numbers.
fn polygon(n: usize, r: f64) -> Vec<[f64; 2]> {
    (0..n)
        .map(|i| {
            let t = std::f64::consts::TAU * i as f64 / n as f64;
            let round = |x: f64| format!("{x:.6}").parse::<f64>().unwrap();
            [round(r * t.cos()), round(r * t.sin())]
        })
        .collect()
}

/// A prism over the `n`-gon from `z0` to `z1`, its caps fans from corner 0.
fn prism(n: usize, r: f64, z0: f64, z1: f64) -> Vec<u8> {
    let corners = polygon(n, r);
    let mut points = Vec::new();
    for &z in &[z0, z1] {
        for c in &corners {
            points.push([c[0], c[1], z]);
        }
    }
    let mut triangles = Vec::new();
    for i in 1..n - 1 {
        triangles.push([0, i + 1, i]);
        triangles.push([n, n + i, n + i + 1]);
    }
    for i in 0..n {
        let j = (i + 1) % n;
        triangles.push([i, j, n + j]);
        triangles.push([i, n + j, n + i]);
    }
    stl(&points, &triangles)
}

/// The prism's exact volume from its written corners (the shoelace area
/// times the height).
fn prism_volume(n: usize, r: f64, height: i64) -> Rational {
    let corners: Vec<[Rational; 2]> = polygon(n, r)
        .iter()
        .map(|c| c.map(|x| Rational::parse(&format!("{x:.6}")).unwrap()))
        .collect();
    let mut twice = Rational::zero();
    for i in 0..n {
        let (a, b) = (&corners[i], &corners[(i + 1) % n]);
        twice = &twice + &(&(&a[0] * &b[1]) - &(&a[1] * &b[0]));
    }
    &(&twice / &Rational::from_i64(2)) * &Rational::from_i64(height)
}

/// A closed UV sphere.
fn sphere(centre: [f64; 3], radius: f64, rings: usize, sectors: usize) -> Vec<u8> {
    let mut points = vec![[centre[0], centre[1], centre[2] + radius]];
    for i in 1..rings {
        let phi = std::f64::consts::PI * i as f64 / rings as f64;
        for j in 0..sectors {
            let theta = std::f64::consts::TAU * j as f64 / sectors as f64;
            points.push([
                centre[0] + radius * phi.sin() * theta.cos(),
                centre[1] + radius * phi.sin() * theta.sin(),
                centre[2] + radius * phi.cos(),
            ]);
        }
    }
    points.push([centre[0], centre[1], centre[2] - radius]);
    let south = points.len() - 1;
    let ring = |i: usize, j: usize| 1 + (i - 1) * sectors + j % sectors;
    let mut triangles = Vec::new();
    for j in 0..sectors {
        triangles.push([0, ring(1, j), ring(1, j + 1)]);
        triangles.push([south, ring(rings - 1, j + 1), ring(rings - 1, j)]);
    }
    for i in 1..rings - 1 {
        for j in 0..sectors {
            triangles.push([ring(i, j), ring(i + 1, j), ring(i + 1, j + 1)]);
            triangles.push([ring(i, j), ring(i + 1, j + 1), ring(i, j + 1)]);
        }
    }
    stl(&points, &triangles)
}

/// A torus about the z axis.
fn torus(big: f64, small: f64, n: usize, m: usize) -> Vec<u8> {
    let mut points = Vec::new();
    for i in 0..n {
        let u = std::f64::consts::TAU * i as f64 / n as f64;
        for j in 0..m {
            let v = std::f64::consts::TAU * j as f64 / m as f64;
            let r = big + small * v.cos();
            points.push([r * u.cos(), r * u.sin(), small * v.sin()]);
        }
    }
    let at = |i: usize, j: usize| (i % n) * m + j % m;
    let mut triangles = Vec::new();
    for i in 0..n {
        for j in 0..m {
            triangles.push([at(i, j), at(i + 1, j), at(i + 1, j + 1)]);
            triangles.push([at(i, j), at(i + 1, j + 1), at(i, j + 1)]);
        }
    }
    stl(&points, &triangles)
}

/// A placement: a rational quaternion (not necessarily unit) and a
/// translation, as the recipe writes them.
#[derive(Clone)]
struct Pose {
    rotation: [&'static str; 4],
    translation: [String; 3],
}

impl Pose {
    fn at(translation: [f64; 3]) -> Self {
        Self {
            rotation: ["1", "0", "0", "0"],
            translation: translation.map(|x| format!("{x}")),
        }
    }

    fn json(&self) -> Value {
        json!({"rotation": self.rotation, "translation": self.translation})
    }
}

fn import(id: &str, bytes: &[u8], pose: &Pose) -> Value {
    json!({"id": id, "op": "import_mesh",
        "file": {"name": format!("{id}.stl"), "sha256": sha256_hex(bytes)},
        "pose": pose.json(), "scale": "1"})
}

/// The exact volume and lump count of a built result.
fn measured(built: &Built) -> (Rational, usize) {
    let lumps = built.model.body(built.result).lumps.len();
    if built.model.faces_of_body(built.result).is_empty() {
        return (Rational::zero(), lumps);
    }
    let v = volume(
        &built.model,
        built.result,
        &Accuracy::default(),
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    assert_eq!(v.lo, v.hi, "a planar polyhedron has an exact volume");
    (v.lo, lumps)
}

/// Builds the recipe of the two imports and, when given, one Boolean.
fn evaluate(
    a: &[u8],
    b: &[u8],
    pose: &Pose,
    kind: Option<&str>,
) -> (Result<Built, BuildError>, OperationWork) {
    let mut steps = vec![import("a", a, &Pose::at([0.0; 3])), import("b", b, pose)];
    let result = match kind {
        Some(kind) => {
            steps.push(json!({"id": kind, "op": "mesh_boolean", "kind": kind,
                "target": "a", "tool": "b"}));
            kind
        }
        None => "b",
    };
    let recipe = Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "mesh booleans", "result": result,
            "steps": steps})
        .to_string(),
    )
    .unwrap();
    let files = ImportFiles::from([(sha256_hex(a), a), (sha256_hex(b), b)]);
    with_operation_budget(APP_WORK, || {
        evaluate_with_files(&recipe, &files, &mut Decider::default())
    })
}

/// The exact volume and lump count of the recipe's result, or its refusal code.
fn run(
    a: &[u8],
    b: &[u8],
    pose: &Pose,
    kind: Option<&str>,
) -> (Result<(Rational, usize), String>, OperationWork) {
    let (outcome, work) = evaluate(a, b, pose, kind);
    let outcome = match outcome {
        Ok(built) => Ok(measured(&built)),
        Err(BuildError::Geometry { refusal, .. }) => Err(refusal.code.to_string()),
        Err(other) => panic!("{other:?}"),
    };
    (outcome, work)
}

/// The three Booleans of `a` and the placed `b`, after checking the two
/// exact volume identities on whatever built.
fn booleans(a: &[u8], b: &[u8], pose: &Pose) -> [Result<(Rational, usize), String>; 3] {
    let alone_a = run(a, a, &Pose::at([0.0; 3]), None).0.unwrap().0;
    let alone_b = run(a, b, pose, None).0.unwrap().0;
    let out = ["union", "subtract", "intersect"].map(|kind| {
        let (outcome, work) = run(a, b, pose, Some(kind));
        assert!(!work.exhausted, "{kind}: {work:?}");
        if let Err(code) = &outcome {
            assert_eq!(code, "mesh-boolean.non-manifold", "{kind}");
        }
        outcome
    });
    if let [Ok((union, _)), Ok((subtract, _)), Ok((intersect, _))] = &out {
        assert_eq!(union + intersect, &alone_a + &alone_b);
        assert_eq!(subtract + intersect, alone_a);
    }
    out
}

/// With `CATALLAX_MESH_PROOF` set to a directory, writes the Boolean's STEP
/// file and its exact volume there for the OpenCASCADE read-back in
/// `tools/step-regressions/check_mesh_boolean_general.py`.
fn keep(name: &str, a: &[u8], b: &[u8], pose: &Pose, kind: &str) {
    let Some(directory) = std::env::var_os("CATALLAX_MESH_PROOF") else {
        return;
    };
    let built = evaluate(a, b, pose, Some(kind)).0.unwrap();
    let (volume, _) = measured(&built);
    let mut step = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        &mut Decider::default(),
        &mut step,
    )
    .unwrap();
    let directory = std::path::Path::new(&directory);
    std::fs::write(directory.join(format!("{name}.step")), step).unwrap();
    std::fs::write(
        directory.join(format!("{name}.volume")),
        format!("{:?}\n", volume.to_f64_nearest()),
    )
    .unwrap();
}

fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}

fn built(outcome: &Result<(Rational, usize), String>) -> (Rational, usize) {
    outcome
        .clone()
        .unwrap_or_else(|code| panic!("refused: {code}"))
}

/// M2: two boxes overlapping along x share four face planes. This refused
/// with `mesh-boolean.coplanar` before.
#[test]
fn boxes_sharing_face_planes_combine() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    let b = cuboid([1.0, 0.0, 0.0], [3.0, 2.0, 2.0]);
    let [u, s, i] = booleans(&a, &b, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(12), 1));
    assert_eq!(built(&s), (q(4), 1));
    assert_eq!(built(&i), (q(4), 1));
    for kind in ["union", "subtract", "intersect"] {
        keep(&format!("m2-{kind}"), &a, &b, &Pose::at([0.0; 3]), kind);
    }
}

/// M3 and M6: boxes face to face, whole and offset by half a width.
#[test]
fn boxes_face_to_face_join_into_one_lump() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    let whole = cuboid([2.0, 0.0, 0.0], [4.0, 2.0, 2.0]);
    let [u, s, i] = booleans(&a, &whole, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(16), 1));
    assert_eq!(built(&s), (q(8), 1));
    assert_eq!(built(&i), (q(0), 0));
    let stacked = cuboid([1.0, 0.0, 2.0], [3.0, 2.0, 4.0]);
    let [u, s, i] = booleans(&a, &stacked, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(16), 1));
    assert_eq!(built(&s), (q(8), 1));
    assert_eq!(built(&i), (q(0), 0));
    keep("m3-union", &a, &whole, &Pose::at([0.0; 3]), "union");
    keep("m6-union", &a, &stacked, &Pose::at([0.0; 3]), "union");
}

/// M4: a pocket flush with the top and a slot flush with the top and two
/// sides.
#[test]
fn flush_pockets_and_slots() {
    let a = cuboid([0.0; 3], [4.0; 3]);
    let pocket = cuboid([1.0, 1.0, 2.0], [3.0, 3.0, 4.0]);
    let [u, s, i] = booleans(&a, &pocket, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(64), 1));
    assert_eq!(built(&s), (q(56), 1));
    assert_eq!(built(&i), (q(8), 1));
    let slot = cuboid([1.0, 0.0, 2.0], [3.0, 4.0, 4.0]);
    let [u, s, i] = booleans(&a, &slot, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(64), 1));
    assert_eq!(built(&s), (q(48), 1));
    assert_eq!(built(&i), (q(16), 1));
    keep("m4-pocket", &a, &pocket, &Pose::at([0.0; 3]), "subtract");
    keep("m4-slot", &a, &slot, &Pose::at([0.0; 3]), "subtract");
}

/// M5: a mesh with itself gives itself back, or nothing.
#[test]
fn a_mesh_with_itself() {
    let a = cuboid([0.0; 3], [4.0; 3]);
    let [u, s, i] = booleans(&a, &a, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(64), 1));
    assert_eq!(built(&s), (q(0), 0));
    assert_eq!(built(&i), (q(64), 1));
    keep("m5-union", &a, &a, &Pose::at([0.0; 3]), "union");
    let ball = sphere([0.0; 3], 10.0, 8, 16);
    let whole = run(&ball, &ball, &Pose::at([0.0; 3]), None).0.unwrap();
    let [u, s, i] = booleans(&ball, &ball, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), whole);
    assert_eq!(built(&s), (q(0), 0));
    assert_eq!(built(&i), whole);
}

/// M7: a 32-sided prism through a box, both caps flush with the box's faces.
#[test]
fn a_prism_through_a_box_with_flush_caps() {
    let a = cuboid([-4.0, -4.0, 0.0], [4.0, 4.0, 4.0]);
    let rod = prism(32, 2.0, 0.0, 4.0);
    let v = prism_volume(32, 2.0, 4);
    let [u, s, i] = booleans(&a, &rod, &Pose::at([0.0; 3]));
    assert_eq!(built(&u), (q(256), 1));
    assert_eq!(built(&s), (&q(256) - &v, 1));
    assert_eq!(built(&i), (v, 1));
    keep("m7-subtract", &a, &rod, &Pose::at([0.0; 3]), "subtract");
    keep("m7-intersect", &a, &rod, &Pose::at([0.0; 3]), "intersect");
}

/// M10: boxes that share only an edge have a union that touches itself
/// along it, which no manifold solid can hold; the other two build.
#[test]
fn boxes_sharing_only_an_edge() {
    let a = cuboid([0.0; 3], [2.0; 3]);
    let b = cuboid([2.0, 2.0, 0.0], [4.0, 4.0, 2.0]);
    let [u, s, i] = booleans(&a, &b, &Pose::at([0.0; 3]));
    assert_eq!(u, Err("mesh-boolean.non-manifold".to_string()));
    assert_eq!(built(&s), (q(8), 1));
    assert_eq!(built(&i), (q(0), 0));
}

/// M9: two spheres of 19,800 triangles each inside the application's
/// allowance.
#[test]
fn large_sphere_meshes_stay_inside_the_application_allowance() {
    let a = sphere([0.0; 3], 10.0, 100, 100);
    let b = sphere([7.0, 1.0, 0.5], 9.0, 100, 100);
    for kind in ["union", "subtract", "intersect"] {
        let (outcome, work) = run(&a, &b, &Pose::at([0.5, 0.0, 0.0]), Some(kind));
        println!("{kind}: work {}", work.used);
        assert!(!work.exhausted, "{kind}: {work:?}");
        outcome.unwrap();
    }
}

/// A small seeded generator (xorshift64*), so the set is the same on every
/// machine.
struct Seeded(u64);

impl Seeded {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn below(&mut self, n: u64) -> i64 {
        (self.next() % n) as i64
    }
}

/// A quarter-turn rotation: its quaternion, and the map of coordinates.
type Turn = ([&'static str; 4], fn([i64; 3]) -> [i64; 3]);

/// The quarter turns the generated tools take.
const TURNS: [Turn; 4] = [
    (["1", "0", "0", "0"], |p| p),
    (["1", "0", "0", "1"], |[x, y, z]| [-y, x, z]),
    (["0", "0", "0", "1"], |[x, y, z]| [-x, -y, z]),
    (["1", "1", "0", "0"], |[x, y, z]| [x, -z, y]),
];

/// Half-unit cells of an axis box given in half units.
type Cells = BTreeSet<[i64; 3]>;

fn cells(lo: [i64; 3], hi: [i64; 3]) -> Cells {
    let mut out = Cells::new();
    for x in lo[0]..hi[0] {
        for y in lo[1]..hi[1] {
            for z in lo[2]..hi[2] {
                out.insert([x, y, z]);
            }
        }
    }
    out
}

/// Whether the boundary of a union of cells is a manifold surface: no edge
/// with exactly its two diagonal cells filled, and round every vertex both the
/// filled and the empty cells joined through faces.
fn manifold(set: &Cells) -> bool {
    let mut vertices = BTreeSet::new();
    for c in set {
        for i in 0..8 {
            vertices.insert(std::array::from_fn(|a| c[a] + (i >> a & 1)));
        }
    }
    vertices.iter().all(|v: &[i64; 3]| {
        let filled: Vec<bool> = (0..8)
            .map(|i| set.contains(&std::array::from_fn(|a| v[a] - 1 + (i >> a & 1))))
            .collect();
        let joined = |want: bool| {
            let members: Vec<usize> = (0..8).filter(|&i| filled[i] == want).collect();
            let Some(&first) = members.first() else {
                return true;
            };
            let mut seen = vec![first];
            let mut stack = vec![first];
            while let Some(i) = stack.pop() {
                for a in 0..3 {
                    let j = i ^ (1 << a);
                    if filled[j] == want && !seen.contains(&j) {
                        seen.push(j);
                        stack.push(j);
                    }
                }
            }
            seen.len() == members.len()
        };
        joined(true) && joined(false)
    })
}

fn answer(set: &Cells) -> Result<(Rational, usize), ()> {
    if manifold(set) {
        Ok((
            &Rational::from_i64(set.len() as i64) / &Rational::from_i64(8),
            0,
        ))
    } else {
        Err(())
    }
}

/// M8, boxes: seeded boxes on a half-unit grid, the tool turned by a quarter
/// turn and moved by half units, so faces coincide often. Each result is
/// counted in half-unit cells: its volume must match, and a refusal must be a
/// result that touches itself.
#[test]
fn generated_box_pairs_match_a_count_of_cells() {
    let mut rng = Seeded(0x6d65_7368_2d62_6f6f);
    let (mut refused, mut built_count) = (0, 0);
    for case in 0..200 {
        let lo = [0, 0, 0].map(|_: i64| rng.below(3));
        let a_hi = lo.map(|l| l + 1 + rng.below(5));
        let b_lo = [0, 0, 0].map(|_: i64| rng.below(3) - 1);
        let b_hi = b_lo.map(|l| l + 1 + rng.below(5));
        let (quaternion, turn) = TURNS[rng.below(4) as usize];
        let shift = [0, 0, 0].map(|_: i64| rng.below(7) - 1);
        let half = |v: [i64; 3]| v.map(|x| x as f64 / 2.0);
        let a = cuboid(half(lo), half(a_hi));
        let b = cuboid(half(b_lo), half(b_hi));
        let pose = Pose {
            rotation: quaternion,
            translation: shift.map(|x| format!("{}", x as f64 / 2.0)),
        };
        // The tool's cells after the turn and the move.
        let (p, q) = (turn(b_lo), turn(b_hi));
        let world_lo: [i64; 3] = std::array::from_fn(|i| p[i].min(q[i]) + shift[i]);
        let world_hi: [i64; 3] = std::array::from_fn(|i| p[i].max(q[i]) + shift[i]);
        let ca = cells(lo, a_hi);
        let cb = cells(world_lo, world_hi);
        let expected = [
            answer(&ca.union(&cb).copied().collect()),
            answer(&ca.difference(&cb).copied().collect()),
            answer(&ca.intersection(&cb).copied().collect()),
        ];
        let got = booleans(&a, &b, &pose);
        for (k, (got, expected)) in got.iter().zip(&expected).enumerate() {
            match (got, expected) {
                (Ok((v, _)), Ok((e, _))) => {
                    assert_eq!(v, e, "case {case}, Boolean {k}");
                    built_count += 1;
                }
                (Err(_), Err(())) => refused += 1,
                _ => panic!("case {case}, Boolean {k}: {got:?} against {expected:?}"),
            }
        }
    }
    println!("generated box pairs: {built_count} built, {refused} refused as non-manifold");
    assert_eq!((built_count, refused), (589, 11));
}

/// M8, mixed shapes: boxes, prisms, spheres and tori on the same grid. Every
/// built triple meets both volume identities; a refusal can only say the
/// result is not a manifold solid.
#[test]
fn generated_mixed_pairs_meet_the_volume_identities() {
    let mut rng = Seeded(0x6d69_7865_642d_7365);
    let shape = |rng: &mut Seeded| -> (Vec<u8>, String) {
        match rng.below(4) {
            0 => {
                let hi = [0, 0, 0].map(|_: i64| (1 + rng.below(6)) as f64 / 2.0);
                (cuboid([0.0; 3], hi), format!("box to {hi:?}"))
            }
            1 => {
                let r = (2 + rng.below(4)) as f64 / 2.0;
                let h = (1 + rng.below(6)) as f64 / 2.0;
                (prism(8, r, 0.0, h), format!("octagonal prism r {r} h {h}"))
            }
            2 => {
                let r = (2 + rng.below(4)) as f64 / 2.0;
                (sphere([0.0; 3], r, 6, 12), format!("sphere r {r}"))
            }
            _ => {
                let small = 0.5 + rng.below(2) as f64 / 2.0;
                (torus(2.0, small, 12, 6), format!("torus 2 by {small}"))
            }
        }
    };
    let mut refused = 0;
    for case in 0..100 {
        let (a, a_name) = shape(&mut rng);
        let (b, b_name) = shape(&mut rng);
        let pose = Pose {
            rotation: TURNS[rng.below(4) as usize].0,
            translation: [0, 0, 0].map(|_: i64| format!("{}", (rng.below(7) - 3) as f64 / 2.0)),
        };
        let out = booleans(&a, &b, &pose);
        for (kind, outcome) in ["union", "subtract", "intersect"].iter().zip(&out) {
            if outcome.is_err() {
                refused += 1;
                println!(
                    "case {case}: {kind} of {a_name} and {b_name} turned {:?} moved {:?} refused",
                    pose.rotation, pose.translation
                );
            }
        }
    }
    println!("generated mixed pairs: {refused} Booleans refused as non-manifold");
    // Each refusal was checked by hand: a point or an edge of one solid on a
    // face of the other, or (case 35) the torus's inner saddle vertex on the
    // prism's cap, where the hole pinches to a point.
    assert_eq!(refused, 7);
}
