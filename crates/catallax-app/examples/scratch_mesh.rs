//! Scratch probe: import a made sphere mesh of some size and save it, with times.
use std::time::Instant;

use catallax_app::{EvaluatedApplicationOutcome, body_step, build_incremental_with_files_without_display};
use catallax_import::sha256_hex;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::Recipe;

/// A binary STL of a sphere of radius 20 in rings and sectors: 2 * n * (m - 1) triangles.
fn sphere(n: usize, m: usize) -> Vec<u8> {
    let p = |i: usize, j: usize| -> [f32; 3] {
        let (a, b) = (std::f64::consts::TAU * (i % n) as f64 / n as f64, std::f64::consts::PI * j as f64 / m as f64);
        if j == 0 { return [0.0, 0.0, 20.0]; }
        if j == m { return [0.0, 0.0, -20.0]; }
        [(20.0 * b.sin() * a.cos()) as f32, (20.0 * b.sin() * a.sin()) as f32, (20.0 * b.cos()) as f32]
    };
    let mut triangles = Vec::new();
    for i in 0..n {
        for j in 0..m {
            if j > 0 { triangles.push([p(i, j), p(i, j + 1), p(i + 1, j)]); }
            if j + 1 < m { triangles.push([p(i + 1, j), p(i, j + 1), p(i + 1, j + 1)]); }
        }
    }
    let mut out = vec![0u8; 80];
    out.extend((triangles.len() as u32).to_le_bytes());
    for t in triangles {
        out.extend([0u8; 12]);
        for v in t { for x in v { out.extend(x.to_le_bytes()); } }
        out.extend([0u8; 2]);
    }
    out
}

fn main() {
    let args: Vec<usize> = std::env::args().skip(1).map(|a| a.parse().unwrap()).collect();
    let (n, m) = (args[0], args[1]);
    let stl = sphere(n, m);
    let hash = sha256_hex(&stl);
    let recipe: Recipe = serde_json::from_str(&format!(
        r#"{{"format":"catallax-recipe/5","name":"mesh","steps":[{{"id":"scan","op":"import_mesh","file":{{"name":"part.stl","sha256":"{hash}"}},"pose":{{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},"scale":"1"}}],"result":"scan"}}"#
    )).unwrap();
    let files = [(hash.clone(), &stl[..])].into_iter().collect();
    println!("triangles {}", (stl.len() - 84) / 50);
    let t = Instant::now();
    let (out, work) = with_operation_budget(1_000_000_000, || build_incremental_with_files_without_display(&recipe, None, &files, &mut Decider::default()));
    println!("build {:.2} s work {}", t.elapsed().as_secs_f64(), work.used);
    let body = match out { Ok(EvaluatedApplicationOutcome::Model(b)) => b, Err(e) => { println!("refused {e}"); return; } };
    let t = Instant::now();
    let (bytes, work) = with_operation_budget(1_000_000_000, || body_step(&body, &mut Decider::default()));
    match bytes {
        Ok(b) => println!("save {:.2} s work {} bytes {}", t.elapsed().as_secs_f64(), work.used, b.len()),
        Err(e) => println!("save {:.2} s refused {e}", t.elapsed().as_secs_f64()),
    }
}
