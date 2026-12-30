//! SolidDraft flange previews retain their complete shared boundary.

use std::collections::{BTreeMap, BTreeSet};

use catallax_import::{sha256_hex, tolerant::opened::open_step};
use catallax_mesh::{MeshOptions, PreviewOptions, Triangle, mesh_body, preview_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::Surface;
use catallax_topology::Sense;

/// A rod about an axis through the origin, turned by a rotation and moved.
fn rod(id: &str, [radius, height]: [&str; 2], turn: &str, at: [&str; 3]) -> String {
    let [x, y, z] = at;
    format!(
        r#"{{"id":"{id}","op":"cylinder","radius":"{radius}","height":"{height}",
        "pose":{{"rotation":[{turn}],"translation":["{x}","{y}","{z}"]}}}}"#
    )
}

/// A round bar less a round tool, viewed inside the default allowance. Gives the
/// area of its flat faces, the number of triangles and the work.
fn viewed(bar: &str, tool: &str) -> (f64, usize, u64) {
    let recipe = format!(
        r#"{{"format":"{}","name":"bar","result":"cut","steps":[{bar},{tool},
        {{"id":"cut","op":"boolean","kind":"subtract","target":"bar","tool":"tool"}}]}}"#,
        catallax_recipe::FORMAT,
    );
    let recipe = Recipe::parse(&recipe).unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let (view, work) = with_operation_budget(20_000_000, || {
        let options = &PreviewOptions::default();
        preview_body(&built.model, built.result, options, &mut Decider::default())
    });
    let view = view.unwrap_or_else(|refusal| panic!("{refusal:?} {work:?}"));
    let flat = view.faces.iter().filter(|face| {
        let surface = built.model.face(face.face).surface;
        matches!(built.model.geom().surface(surface), Surface::Plane(_))
    });
    let flat = flat
        .map(|face| area(&view.positions, &view.triangles[face.triangles.clone()]))
        .sum();
    (flat, view.triangles.len(), work.used)
}

const UPRIGHT: &str = r#""1","0","0","0""#;

/// Two arcs of nearly one circle run on from one corner and part by 0.01 mm. Near
/// the corner they are closer to each other than their chords are to them, and
/// chords cross until they are fine enough. The coarser grid crosses them too.
#[test]
fn arcs_that_part_slowly_from_a_corner_are_drawn() {
    let bar = rod("bar", ["10", "5"], UPRIGHT, ["0", "0", "0"]);
    let round = rod("round", ["10.001", "15"], UPRIGHT, ["0.01", "0", "-5"]);
    // The tool leaves the bar whole above y = 5, and a sliver below.
    let tool = format!(
        r#"{round},{{"id":"kept","op":"block","size":["40","40","25"],
        "pose":{{"rotation":[{UPRIGHT}],"translation":["-20","5","-10"]}}}},
        {{"id":"tool","op":"boolean","kind":"subtract","target":"round","tool":"kept"}}"#
    );
    let (flat, ..) = viewed(&bar, &tool);
    let half = 75.0_f64.sqrt();
    let ends = 2.0 * (100.0 * 0.5_f64.acos() - 5.0 * half);
    let sliver = flat - ends - 2.0 * half * 5.0;
    assert!((0.0..0.6).contains(&sliver), "{flat} {sliver}");
}

/// A bar cut flat along its length has edges as long as the bar, and a small hole
/// across it. The wall keeps the columns it is laid out in, so its triangles are
/// about as many as on the whole bar and not ten times that.
#[test]
fn a_hole_across_a_long_bar_with_a_flat_is_drawn_in_columns() {
    let across = r#""1","1","0","0""#;
    let tool = rod("tool", ["1.85", "60"], across, ["-3.1", "30", "507"]);
    let bar = rod("round", ["10", "1100"], UPRIGHT, ["0", "0", "0"]);
    let (_, whole, _) = viewed(&bar.replace("round", "bar"), &tool);
    let flat = format!(
        r#"{bar},{{"id":"side","op":"block","size":["40","40","1120"],
        "pose":{{"rotation":[{UPRIGHT}],"translation":["-20","-37","-10"]}}}},
        {{"id":"bar","op":"boolean","kind":"subtract","target":"round","tool":"side"}}"#
    );
    let (_, triangles, work) = viewed(&flat, &tool);
    assert!(
        work < 2_000_000 && triangles < 2 * whole,
        "{triangles} {whole} {work}"
    );
}

/// No drawing of a ball bends inwards, not at its poles either, whether the whole ball is
/// there or a part of it, and whichever way its poles look. The drawing of a hollow bends
/// inwards everywhere.
#[test]
fn a_ball_has_no_dents() {
    let ball = |id: &str, radius: &str, turn: &str, [x, y, z]: [&str; 3]| {
        format!(
            r#"{{"id":"{id}","op":"sphere","radius":"{radius}",
            "pose":{{"rotation":[{turn}],"translation":["{x}","{y}","{z}"]}}}}"#
        )
    };
    let block = |id: &str, size: &str, at: &str| {
        format!(
            r#"{{"id":"{id}","op":"block","size":[{size}],
            "pose":{{"rotation":[{UPRIGHT}],"translation":[{at}]}}}}"#
        )
    };
    let with = |id: &str, kind: &str, target: &str, tool: &str| {
        format!(
            r#"{{"id":"{id}","op":"boolean","kind":"{kind}","target":"{target}","tool":"{tool}"}}"#
        )
    };
    let middle = ["0", "0", "0"];
    let across = r#""1","1","0","0""#;
    let half = |at: &str| {
        [
            ball("ball", "12", UPRIGHT, middle),
            block("half", r#""40","40","40""#, at),
            with("part", "intersect", "ball", "half"),
        ]
    };
    let ended = [
        rod("shank", ["4", "20"], UPRIGHT, middle),
        ball("low", "4", UPRIGHT, middle),
        ball("high", "4", UPRIGHT, ["0", "0", "20"]),
        with("one", "union", "shank", "low"),
        with("part", "union", "one", "high"),
    ];
    let mut slot = ended.to_vec();
    slot[4] = with("tool", "union", "one", "high");
    slot.push(block("whole", r#""10","20","40""#, r#""1","-10","-10""#));
    slot.push(with("part", "subtract", "whole", "tool"));
    let parts = [
        (
            "small ball",
            vec![ball("part", "0.8", UPRIGHT, middle)],
            false,
        ),
        (
            "ball smaller than the chord",
            vec![ball("part", "0.03", UPRIGHT, middle)],
            false,
        ),
        (
            "ball far smaller than the chord",
            vec![ball("part", "0.002", UPRIGHT, middle)],
            false,
        ),
        ("ball", vec![ball("part", "5", UPRIGHT, middle)], false),
        (
            "turned ball",
            vec![ball("part", "5", r#""3","1","2","1""#, middle)],
            false,
        ),
        (
            "large ball",
            vec![ball("part", "40", UPRIGHT, ["3", "4", "5"])],
            false,
        ),
        ("dome", half(r#""-20","-20","0""#).to_vec(), false),
        (
            "dome cut through its poles",
            half(r#""0","-20","-20""#).to_vec(),
            false,
        ),
        ("rod", ended.to_vec(), false),
        (
            "rod with its poles aside",
            ended.map(|step| step.replace(UPRIGHT, across)).to_vec(),
            false,
        ),
        ("slot", slot, true),
    ];
    let mut wrong = Vec::new();
    for (name, steps, hollow) in parts {
        let recipe = format!(
            r#"{{"format":"{}","name":"ball","result":"part","steps":[{}]}}"#,
            catallax_recipe::FORMAT,
            steps.join(","),
        );
        let recipe = Recipe::parse(&recipe).unwrap();
        let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
        for chord in ["0.1", "0.01"] {
            let options = PreviewOptions {
                chord_tolerance: Rational::parse(chord).unwrap(),
                ..PreviewOptions::default()
            };
            let view = preview_body(
                &built.model,
                built.result,
                &options,
                &mut Decider::default(),
            );
            let view = view.unwrap_or_else(|refusal| panic!("{name} {chord}: {refusal:?}"));
            let mut balls = 0;
            for face in &view.faces {
                let surface = built.model.face(face.face).surface;
                if !matches!(built.model.geom().surface(surface), Surface::Sphere(_)) {
                    continue;
                }
                balls += 1;
                let folds = inwards(&view.positions, &view.triangles[face.triangles.clone()]);
                let dents = folds.iter().filter(|fold| (**fold > 0.0) != hollow).count();
                if dents > 0 {
                    wrong.push(format!("{name} {chord}: {dents} of {}", folds.len()));
                }
            }
            assert!(balls > 0 && !view.triangles.is_empty(), "{name} {chord}");
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// A half ball from a file, cut through its poles, bends inwards nowhere by more than a few
/// degrees. Its faces run out flat on the cut at the poles, where a triangle laid in the cut
/// would stand at a right angle to the ball.
#[test]
fn a_half_ball_of_a_file_has_no_dents_at_its_poles() {
    let source =
        include_bytes!("../../catallax-import/tests/fixtures/half-ball-poles-on-rim-occt.step");
    let dec = &mut Decider::default();
    let part = StepId::new("part").unwrap();
    let opened = open_step(source, &sha256_hex(source), &part, Default::default(), dec).unwrap();
    let solid = opened.solid(0, dec).unwrap();
    for chord in ["0.1", "0.01"] {
        let options = PreviewOptions {
            chord_tolerance: Rational::parse(chord).unwrap(),
            ..PreviewOptions::default()
        };
        let view = preview_body(&solid.model, solid.body, &options, dec).unwrap();
        assert!(view.omitted.is_empty(), "{chord}: {:?}", view.omitted);
        let folds = inwards(&view.positions, &view.triangles);
        let most = folds.iter().copied().fold(0.0, f64::max);
        assert!(most < 5.0, "{chord}: {most} degrees");
    }
}

/// A half ball of 10 mm whose round is a spline, cut through its poles, is drawn whole at a
/// fine chord. There a pole's triangles are many and thin, and the straight way to the pole
/// from one corner goes through another.
#[test]
fn a_half_ball_of_a_spline_is_drawn_finely_at_its_poles() {
    let source = include_bytes!("../../../tools/guard/parts/pole-nball_t90_b-1e-07_cap.step");
    let dec = &mut Decider::default();
    let part = StepId::new("part").unwrap();
    let opened = open_step(source, &sha256_hex(source), &part, Default::default(), dec).unwrap();
    let solid = opened.solid(0, dec).unwrap();
    let options = PreviewOptions {
        chord_tolerance: Rational::parse("0.003").unwrap(),
        ..PreviewOptions::default()
    };
    let view = preview_body(&solid.model, solid.body, &options, dec).unwrap();
    assert!(view.omitted.is_empty(), "{:?}", view.omitted);
    let sides: BTreeSet<_> = (view.triangles.iter())
        .flat_map(|triangle| [0, 1, 2].map(|k| [k, (k + 1) % 3].map(|k| triangle.vertices[k])))
        .collect();
    assert!(sides.iter().all(|[from, to]| sides.contains(&[*to, *from])));
    let volume: f64 = (view.triangles.iter())
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|v| view.positions[v]);
            (0..3)
                .map(|i| {
                    let [j, k] = [(i + 1) % 3, (i + 2) % 3];
                    a[i] * (b[j] * c[k] - b[k] * c[j]) / 6.0
                })
                .sum::<f64>()
        })
        .sum();
    let ball = 2000.0 * std::f64::consts::PI / 3.0;
    // The chord over the round's 628 mm2.
    assert!((volume - ball).abs() < 1.9, "{volume} {ball}");
}

/// For each side where two of the triangles meet at an angle, the angle in degrees, which
/// is more than nought where they bend inwards.
fn inwards(positions: &[[f64; 3]], triangles: &[Triangle]) -> Vec<f64> {
    let mut sides = BTreeMap::new();
    let mut found = Vec::new();
    for triangle in triangles {
        let [ab, ac] = [1, 2].map(|k| {
            let [from, to] = [0, k].map(|k| positions[triangle.vertices[k]]);
            [0, 1, 2].map(|i| to[i] - from[i])
        });
        let out: [f64; 3] = std::array::from_fn(|i| {
            let [j, k] = [(i + 1) % 3, (i + 2) % 3];
            ab[j] * ac[k] - ab[k] * ac[j]
        });
        let long = out.iter().map(|x| x * x).sum::<f64>().sqrt();
        for k in 0..3 {
            let [from, to, over] = [0, 1, 2].map(|i| triangle.vertices[(k + i) % 3]);
            // The other triangle goes along the side the other way.
            assert!(sides.insert((from, to), (out, long)).is_none());
            let Some((beside, wide)) = sides.get(&(to, from)) else {
                continue;
            };
            let rise = (0..3)
                .map(|i| beside[i] * (positions[over][i] - positions[from][i]))
                .sum::<f64>()
                / wide;
            if rise.abs() > 1e-9 {
                let along = (0..3).map(|i| out[i] * beside[i]).sum::<f64>() / (long * wide);
                found.push(along.clamp(-1.0, 1.0).acos().to_degrees().copysign(rise));
            }
        }
    }
    found
}

#[test]
fn rounded_reference_plane_flange_has_an_early_preview() {
    flange(include_str!("fixtures/rounded-flange.json"));
}

#[test]
fn exact_face_attachment_flange_has_an_early_preview() {
    flange(include_str!("fixtures/attached-flange.json"));
}

fn flange(source: &str) {
    let recipe = Recipe::parse(source).unwrap();
    let (built, work) = with_operation_budget(100_000_000, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    let built = built.unwrap();
    eprintln!("{}: build work={}", recipe.name, work.used);
    assert!(!work.exhausted);
    let options = MeshOptions {
        chord_tolerance: "0.1".parse().unwrap(),
        ..MeshOptions::default()
    };
    let start = std::time::Instant::now();
    let (preview, work) = with_operation_budget(100_000_000, || {
        preview_body(
            &built.model,
            built.result,
            &PreviewOptions::from(&options),
            &mut Decider::default(),
        )
    });
    eprintln!("preview work: {}, time: {:?}", work.used, start.elapsed());
    let preview = preview.unwrap();
    assert!(!work.exhausted);
    assert!(!preview.triangles.is_empty());
    let mut incidence = BTreeMap::<_, (usize, i32)>::new();
    let mut unique = BTreeSet::new();
    for triangle in &preview.triangles {
        let mut vertices = triangle.vertices;
        vertices.sort_unstable();
        assert!(unique.insert(vertices), "duplicate triangle {triangle:?}");
        let cross = triangle_cross(&preview.positions, triangle);
        assert!(cross.iter().any(|&x| x != 0.0), "zero-area triangle");
        let face = built.model.face(triangle.face);
        let Surface::Plane(plane) = built.model.geom().surface(face.surface) else {
            panic!("flange fixture must have planar faces")
        };
        let normal = [&plane.normal.x, &plane.normal.y, &plane.normal.z].map(|x| x.to_f64());
        let alignment = (0..3).map(|i| cross[i] * normal[i]).sum::<f64>();
        assert!(if face.sense == Sense::Same {
            alignment > 0.0
        } else {
            alignment < 0.0
        });
        let origin = [&plane.origin.x, &plane.origin.y, &plane.origin.z].map(|x| x.to_f64());
        let length = normal.iter().map(|x| x * x).sum::<f64>().sqrt();
        for &v in &triangle.vertices {
            let p = preview.positions[v];
            let distance = (0..3)
                .map(|i| (p[i] - origin[i]) * normal[i])
                .sum::<f64>()
                .abs()
                / length;
            assert!(distance <= options.chord_tolerance.to_f64_nearest());
            assert!(p.iter().all(|x| x.is_finite()));
            assert!(
                p[1] <= 10.0 + 1e-10 || p[2] <= 10.0 + 1e-10,
                "filled the bracket recess"
            );
        }
        for i in 0..3 {
            let a = triangle.vertices[i];
            let b = triangle.vertices[(i + 1) % 3];
            let entry = incidence.entry((a.min(b), a.max(b))).or_default();
            entry.0 += 1;
            entry.1 += if a < b { 1 } else { -1 };
        }
    }
    let bad: Vec<_> = incidence
        .iter()
        .filter(|(_, uses)| **uses != (2, 0))
        .collect();
    assert!(bad.is_empty(), "open or overlapping facets: {bad:?}");
    for edge in &preview.edges {
        for pair in edge.vertices.windows(2).filter(|pair| pair[0] != pair[1]) {
            assert_eq!(
                incidence.get(&(pair[0].min(pair[1]), pair[0].max(pair[1]))),
                Some(&(2, 0)),
                "unshared edge {:?}",
                edge.edge
            );
        }
    }
    let certified = mesh_body(
        &built.model,
        built.result,
        &options,
        &mut Decider::default(),
    )
    .unwrap()
    .value;
    // A side thinner than a digit of the part's size has no area to draw. The faces
    // beside it meet, which the count of the sides above has shown.
    assert!(preview.omitted.is_empty(), "{:?}", preview.omitted);
    let drawn: BTreeSet<_> = preview.faces.iter().map(|f| f.face).collect();
    for face in &certified.faces {
        let size = area(
            &certified.positions,
            &certified.triangles[face.triangles.clone()],
        );
        assert!(
            drawn.contains(&face.face) || size < 1e-8,
            "face {:?} of {size} is not drawn",
            face.face
        );
    }
    assert_eq!(
        preview
            .edges
            .iter()
            .map(|e| e.edge)
            .collect::<BTreeSet<_>>(),
        certified.edges.iter().map(|e| e.edge).collect()
    );
    for face in &preview.faces {
        let reference = certified
            .faces
            .iter()
            .find(|f| f.face == face.face)
            .unwrap();
        let measured = area(
            &preview.positions,
            &preview.triangles[face.triangles.clone()],
        );
        let expected = area(
            &certified.positions,
            &certified.triangles[reference.triangles.clone()],
        );
        assert!(
            (measured - expected).abs() < 1e-8,
            "face {:?}: area {measured} vs {expected}",
            face.face
        );
    }
    for edge in &preview.edges {
        let reference = certified
            .edges
            .iter()
            .find(|e| e.edge == edge.edge)
            .unwrap();
        let a: Vec<_> = edge
            .vertices
            .iter()
            .map(|&i| preview.positions[i])
            .collect();
        let b: Vec<_> = reference
            .vertices
            .iter()
            .map(|&i| certified.positions[i])
            .collect();
        for (source, target) in [(&a, &b), (&b, &a)] {
            for &point in source {
                let distance = target
                    .windows(2)
                    .map(|pair| segment_distance(point, pair[0], pair[1]))
                    .fold(f64::INFINITY, f64::min);
                assert!(
                    distance <= options.chord_tolerance.to_f64_nearest(),
                    "edge {:?}: deviation {distance}",
                    edge.edge
                );
            }
        }
    }
    eprintln!(
        "preview triangles={}, certified triangles={}",
        preview.triangles.len(),
        certified.triangles.len()
    );
}

fn triangle_cross(positions: &[[f64; 3]], triangle: &Triangle) -> [f64; 3] {
    let [a, b, c] = triangle.vertices.map(|i| positions[i]);
    let u: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let v: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
    std::array::from_fn(|i| u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3])
}

fn area(positions: &[[f64; 3]], triangles: &[Triangle]) -> f64 {
    triangles
        .iter()
        .map(|t| {
            triangle_cross(positions, t)
                .iter()
                .map(|x| x * x)
                .sum::<f64>()
                .sqrt()
                * 0.5
        })
        .sum()
}

fn segment_distance(p: [f64; 3], a: [f64; 3], b: [f64; 3]) -> f64 {
    let d: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let norm2 = d.iter().map(|x| x * x).sum::<f64>();
    let t = if norm2 == 0.0 {
        0.0
    } else {
        ((0..3).map(|i| (p[i] - a[i]) * d[i]).sum::<f64>() / norm2).clamp(0.0, 1.0)
    };
    (0..3)
        .map(|i| (p[i] - a[i] - t * d[i]).powi(2))
        .sum::<f64>()
        .sqrt()
}
