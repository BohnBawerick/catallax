//! Turns a closed mesh into a solid and says how each area was fitted.
//!
//! ```text
//! mesh_to_solid make RECIPE.json CHORD NOISE OUT.obj
//! mesh_to_solid fit IN.obj TOLERANCE OUT.step [TRUTH.obj] [STEPS.json]
//! mesh_to_solid cancel IN.obj TOLERANCE SECONDS
//! ```
//!
//! `make` draws a recipe's part as a mesh, each vertex moved by up to NOISE. `fit`
//! prints the faces, the weight and the time, the distance to the vertices of a finer
//! mesh of the true part, and the weight after each of the further recipe steps.
//! `cancel` stops the fit by its deadline and prints how long it took to stop.
use std::collections::{BTreeMap, HashMap};
use std::error::Error;
use std::fs;
use std::io::Write;
use std::sync::Arc;
use std::time::{Duration, Instant};

use catallax_app::scene::{FitOptions, SceneMesh, SolidFile, solid_from_mesh};
use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{OpenedStep, open_step};
use catallax_measure::weigh::{WITHIN, weigh_body};
use catallax_mesh::{PreviewOptions, preview_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use serde_json::{Value, json};

type Res<T> = Result<T, Box<dyn Error>>;
type Mesh = (Vec<[f64; 3]>, Vec<[u32; 3]>);

fn read(path: &str) -> Res<Mesh> {
    let (mut points, mut triangles) = (Vec::new(), Vec::new());
    for line in fs::read_to_string(path)?.lines() {
        let mut words = line.split_whitespace();
        match words.next() {
            Some("v") => {
                let p: Vec<f64> = words.take(3).map(str::parse).collect::<Result<_, _>>()?;
                points.push([p[0], p[1], p[2]]);
            }
            Some("f") => {
                let ids: Vec<u32> = words
                    .map(|w| {
                        w.split('/')
                            .next()
                            .unwrap_or(w)
                            .parse::<u32>()
                            .map(|i| i - 1)
                    })
                    .collect::<Result<_, _>>()?;
                for k in 1..ids.len() - 1 {
                    triangles.push([ids[0], ids[k], ids[k + 1]]);
                }
            }
            _ => {}
        }
    }
    Ok((points, triangles))
}

fn volume(outcome: &EvaluationOutcome) -> Res<(f64, usize)> {
    let dec = &mut Decider::default();
    let EvaluationOutcome::Model(made) = outcome;
    if let Some(opened) = made.opened() {
        let (weight, names) = weigh_opened(opened, 0, WITHIN, dec)?;
        return Ok((weight.volume.value, names.len()));
    }
    let (mut sum, mut faces) = (0.0, 0);
    for (model, body) in made.solids(dec)? {
        faces += model.faces_of_body(body).len();
        sum += weigh_body(model, body, WITHIN, &mut Decider::default())?
            .volume
            .value;
    }
    Ok((sum, faces))
}

fn evaluate(steps: &[Value], files: &ImportFiles, opened: &OpenedFiles) -> Res<EvaluationOutcome> {
    let result = steps.last().ok_or("no steps")?["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": steps,
        "result": result});
    let recipe = Recipe::parse(&recipe.to_string())?;
    let dec = &mut Decider::default();
    let (built, _) = with_operation_budget(100_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, files, opened, dec)
    });
    Ok(built.map_err(|e| format!("{e:?}"))?)
}

fn make([recipe, chord, noise, out]: [&str; 4]) -> Res<()> {
    let recipe: Value = serde_json::from_str(&fs::read_to_string(recipe)?)?;
    let steps = recipe["steps"].as_array().ok_or("a recipe has steps")?;
    let built = evaluate(steps, &ImportFiles::new(), &OpenedFiles::new())?;
    let noise: f64 = noise.parse()?;
    let options = PreviewOptions {
        chord_tolerance: Rational::parse(chord)?,
        angular_deviation: None,
        max_vertices: 400_000,
    };
    let EvaluationOutcome::Model(made) = &built;
    let (model, body) = made.solids(&mut Decider::default())?[0];
    let mesh = preview_body(model, body, &options, &mut Decider::default())?;
    // Equal numbers each time: a linear congruential generator.
    let mut state = 1u64;
    let mut next = || {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (state >> 33) as f64 / (1u64 << 30) as f64 - 1.0
    };
    // Less where a triangle is so thin that its corner would pass through it.
    let mut room = vec![f64::INFINITY; mesh.positions.len()];
    for t in &mesh.triangles {
        let ids = t.vertices;
        let p = ids.map(|i| mesh.positions[i].map(f64::from));
        let long = |i: usize, j: usize| (0..3).map(|k| (p[i][k] - p[j][k]).powi(2)).sum::<f64>();
        let [a, b, c] = [long(0, 1), long(1, 2), long(2, 0)];
        let area = (4.0 * a * b - (a + b - c).powi(2)).max(0.0).sqrt() / 4.0;
        let high = 2.0 * area / a.max(b).max(c).sqrt();
        for i in ids {
            room[i] = f64::min(room[i], high);
        }
    }
    let mut text = String::new();
    for (p, room) in mesh.positions.iter().zip(room) {
        let most = noise.min(0.2 * room);
        let p = p.map(|x| x + most * next());
        text.push_str(&format!(
            "v {} {} {}\n",
            p[0] as f32, p[1] as f32, p[2] as f32
        ));
    }
    for t in &mesh.triangles {
        let [a, b, c] = t.vertices.map(|v| v + 1);
        text.push_str(&format!("f {a} {b} {c}\n"));
    }
    fs::File::create(out)?.write_all(text.as_bytes())?;
    let (volume, faces) = volume(&built)?;
    println!(
        "{out}: {} triangles, {faces} faces, {volume} mm3",
        mesh.triangles.len()
    );
    Ok(())
}

fn main() -> Res<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let args: Vec<&str> = args.iter().map(String::as_str).collect();
    match args[..] {
        ["make", a, b, c, d] => make([a, b, c, d]),
        ["fit", mesh, tolerance, out, ref more @ ..] => fit(mesh, tolerance.parse()?, out, more),
        ["cancel", mesh, tolerance, after] => cancel(mesh, tolerance.parse()?, after.parse()?),
        _ => Err("see the head of this file for the arguments".into()),
    }
}

fn cancel(mesh: &str, tolerance_mm: f64, after: f64) -> Res<()> {
    let (points, triangles) = read(mesh)?;
    let scene = SceneMesh {
        points: &points,
        triangles: &triangles,
        millimetres_per_unit: 1.0,
    };
    let options = FitOptions {
        tolerance_mm,
        ..FitOptions::default()
    };
    let mut dec = Decider::default();
    let start = Instant::now();
    dec.set_deadline(Some(start + Duration::from_secs_f64(after)));
    let solid = solid_from_mesh(&scene, Some(&options), &mut dec);
    let why = match solid {
        Ok(solid) => solid.unfitted.first().map(|area| area.reason.clone()),
        Err(refusal) => Some(refusal.code.to_string()),
    };
    println!(
        "asked to stop after {after} s, back after {:.2} s: {why:?}",
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn fit(mesh: &str, tolerance_mm: f64, out: &str, more: &[&str]) -> Res<()> {
    let (points, triangles) = read(mesh)?;
    let scene = SceneMesh {
        points: &points,
        triangles: &triangles,
        millimetres_per_unit: 1.0,
    };
    let options = FitOptions {
        tolerance_mm,
        ..FitOptions::default()
    };
    let start = Instant::now();
    let solid = solid_from_mesh(&scene, Some(&options), &mut Decider::default())?;
    println!(
        "{mesh}: {} triangles, {:.1} s",
        triangles.len(),
        start.elapsed().as_secs_f64()
    );
    fs::write(out, &solid.file)?;
    let mut kinds: BTreeMap<&str, [usize; 2]> = BTreeMap::new();
    for face in &solid.faces {
        let slot = kinds
            .entry(if face.facet {
                "facet"
            } else {
                face.surface.kind()
            })
            .or_default();
        slot[0] += 1;
        slot[1] += face.triangles.len();
    }
    for (kind, [faces, triangles]) in kinds {
        println!("  {faces} {kind} for {triangles} triangles");
    }
    for face in solid.faces.iter().filter(|f| !f.facet) {
        if let catallax_app::scene::FittedSurface::FreeForm(s) = &face.surface {
            println!(
                "    {} spans {:?} triangles {} off {:.4}",
                face.key,
                s.spans(),
                face.triangles.len(),
                face.deviation_mm
            );
        }
    }
    for area in &solid.unfitted {
        println!(
            "  flat: {} triangles: {}",
            area.triangles.len(),
            area.reason
        );
    }
    println!(
        "  off the mesh {:.4} mm, features {}",
        solid.deviation_mm, solid.takes_features
    );
    if solid.kind == SolidFile::Mesh {
        return Ok(());
    }
    let opened: OpenedStep = open_step(
        &solid.file,
        &solid.sha256,
        &StepId::new("part")?,
        Default::default(),
        &mut Decider::default(),
    )
    .map_err(|e| format!("{e:?}"))?;
    println!("  {:?}", opened.bodies()[0].tier());
    let gaps = opened.gaps(0).unwrap_or_default();
    let wide = gaps.iter().flat_map(|g| &g.faces).map(|f| f.widest);
    let wide = wide.max_by(|a, b| a.gap_mm.total_cmp(&b.gap_mm));
    let face = wide.iter().map(|g| g.gap_mm);
    let corner = gaps.iter().filter_map(|g| g.corner).map(|c| c.gap_mm);
    println!(
        "  edges off their faces by up to {:.1e} mm, corners by {:.1e} mm",
        face.fold(0.0, f64::max),
        corner.fold(0.0, f64::max)
    );
    println!("  widest at {:.2?}", wide.map(|g| g.at_mm));
    let (weight, _) = weigh_opened(&opened, 0, WITHIN, &mut Decider::default())?;
    println!(
        "  volume {} give or take {:.1e}",
        weight.volume.value, weight.volume.error
    );
    for path in more {
        if path.ends_with(".obj") {
            truth(path, &points, &triangles, &solid)?;
        } else {
            let text = named(&fs::read_to_string(path)?, &triangles, &solid);
            let steps: Vec<Value> = serde_json::from_str(&text)?;
            let mut all = vec![serde_json::to_value(solid.import("part"))?];
            all[0]["id"] = "part".into();
            let files = ImportFiles::from([(solid.sha256.clone(), solid.file.as_slice())]);
            let kept = OpenedFiles::from([(solid.sha256.clone(), Arc::new(opened.clone()))]);
            for step in steps {
                let name = step["id"].to_string();
                let op = step["op"].to_string();
                all.push(step);
                if op == "\"block\"" {
                    continue;
                }
                let start = Instant::now();
                match evaluate(&all, &files, &kept).and_then(|b| volume(&b)) {
                    Ok((volume, faces)) => println!(
                        "  after {op} {name}: {volume} mm3, {faces} faces, {:.1} s",
                        start.elapsed().as_secs_f64()
                    ),
                    Err(e) => {
                        println!("  after {op} {name}: {e}");
                        all.pop();
                    }
                }
            }
        }
    }
    Ok(())
}

/// Steps with `"@flat"` for the largest flat face and `"@rim"` for its edges with every
/// face beside it.
fn named(text: &str, triangles: &[[u32; 3]], solid: &catallax_app::scene::MeshSolid) -> String {
    let flat = |f: &&catallax_app::scene::FittedFace| f.surface.kind() == "plane";
    let Some(base) = solid
        .faces
        .iter()
        .filter(flat)
        .max_by_key(|f| f.triangles.len())
    else {
        return text.to_owned();
    };
    let face = |key: &str| json!({"step": "part", "role": {"imported": {"key": key}}});
    let corners = |f: &catallax_app::scene::FittedFace| -> std::collections::HashSet<[u32; 2]> {
        let of = |&t: &u32| {
            let t = triangles[t as usize];
            [0, 1, 2].map(|i| [t[i].min(t[(i + 1) % 3]), t[i].max(t[(i + 1) % 3])])
        };
        f.triangles.iter().flat_map(of).collect()
    };
    let own = corners(base);
    let rim: Vec<Value> = (solid.faces.iter())
        .filter(|f| f.key != base.key && !corners(f).is_disjoint(&own))
        .map(|f| json!({"between": [face(&base.key), face(&f.key)]}))
        .collect();
    text.replace("\"@flat\"", &face(&base.key).to_string())
        .replace("\"@rim\"", &Value::from(rim).to_string())
}

/// The distance of points of the true part from the faces beside them.
fn truth(
    path: &str,
    points: &[[f64; 3]],
    triangles: &[[u32; 3]],
    solid: &catallax_app::scene::MeshSolid,
) -> Res<()> {
    let (true_points, _) = read(path)?;
    let faces = &solid.faces;
    // Faces lie square to the part, before its pose.
    let [w, x, y, z] = (solid.pose.rotation.each_ref()).map(|x| x.value().to_f64_nearest());
    let n = w * w + x * x + y * y + z * z;
    let back = |p: [f64; 3]| {
        let q = [-x, -y, -z];
        let cross = |a: [f64; 3], b: [f64; 3]| {
            [0, 1, 2].map(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
        };
        let t = cross(q, p);
        let u = cross(q, t);
        [0, 1, 2].map(|i| p[i] + 2.0 * (w * t[i] + u[i]) / n)
    };
    let mut of = vec![usize::MAX; triangles.len()];
    for (f, face) in faces.iter().enumerate() {
        for &t in &face.triangles {
            of[t as usize] = f;
        }
    }
    let apart = |a: [f64; 3], b: [f64; 3]| (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>();
    let cell = 2.0
        * triangles
            .iter()
            .map(|t| apart(points[t[0] as usize], points[t[1] as usize]).sqrt())
            .sum::<f64>()
        / triangles.len() as f64;
    let key = |p: [f64; 3]| p.map(|x| (x / cell).floor() as i64);
    let mut grid: HashMap<[i64; 3], Vec<(u32, [f64; 3])>> = HashMap::new();
    for (t, corners) in triangles.iter().enumerate() {
        for v in corners {
            let p = points[*v as usize];
            grid.entry(key(p)).or_default().push((t as u32, p));
        }
    }
    let (mut worst, mut squares, mut count) = (0.0f64, 0.0, 0usize);
    let mut place = [0.0; 3];
    for p in true_points {
        let k = key(p);
        let mut near: Vec<(f64, usize)> = Vec::new();
        for i in -1..=1 {
            for j in -1..=1 {
                for l in -1..=1 {
                    for (t, q) in grid
                        .get(&[k[0] + i, k[1] + j, k[2] + l])
                        .into_iter()
                        .flatten()
                    {
                        near.push((apart(p, *q), of[*t as usize]));
                    }
                }
            }
        }
        near.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut seen: Vec<usize> = Vec::new();
        for (_, f) in near.iter().take(12) {
            if *f != usize::MAX && !seen.contains(f) {
                seen.push(*f);
            }
        }
        let Some(d) = seen
            .iter()
            .map(|&f| faces[f].surface.distance(back(p)).abs())
            .min_by(f64::total_cmp)
        else {
            continue;
        };
        count += 1;
        squares += d * d;
        if d > worst {
            (worst, place) = (d, p);
        }
    }
    println!(
        "  off the true part: at most {worst:.4} mm at {place:.2?}, rms {:.5} mm, over {count} points",
        (squares / count as f64).sqrt()
    );
    Ok(())
}
