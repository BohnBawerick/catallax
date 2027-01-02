//! Scratch probe: import a made sphere mesh of some size and save it, with times.
use std::time::Instant;
use std::alloc::{GlobalAlloc, Layout, System};
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
use std::sync::Mutex;
use std::collections::HashMap;
use std::cell::Cell;

struct Counting;
static LIVE: AtomicUsize = AtomicUsize::new(0);
static PEAK: AtomicUsize = AtomicUsize::new(0);
static SINCE: AtomicUsize = AtomicUsize::new(0);
const EVERY: usize = 512 * 1024;
static HELD: Mutex<Option<HashMap<usize, (usize, String)>>> = Mutex::new(None);
static MARKS: [AtomicUsize; 1 << 16] = [const { AtomicUsize::new(0) }; 1 << 16];
thread_local!(static INSIDE: Cell<bool> = const { Cell::new(false) });
fn slot(p: usize) -> usize { (p >> 4).wrapping_mul(0x9E3779B97F4A7C15) >> 48 }
// SAFETY: every call is passed to the system allocator.
unsafe impl GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: Layout) -> *mut u8 {
        let now = LIVE.fetch_add(l.size(), Relaxed) + l.size();
        PEAK.fetch_max(now, Relaxed);
        let p = unsafe { System.alloc(l) };
        // One sample for every EVERY bytes asked for.
        let before = SINCE.fetch_add(l.size(), Relaxed);
        let weight = (before + l.size()) / EVERY - before / EVERY;
        if weight > 0 && INSIDE.try_with(|i| !i.replace(true)).unwrap_or(false) {
            let trace = std::backtrace::Backtrace::force_capture().to_string();
            if let Ok(mut held) = HELD.lock() {
                held.get_or_insert_with(HashMap::new).insert(p as usize, (weight * EVERY, trace));
                MARKS[slot(p as usize)].fetch_add(1, Relaxed);
            }
            let _ = INSIDE.try_with(|i| i.set(false));
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: Layout) {
        LIVE.fetch_sub(l.size(), Relaxed);
        if MARKS[slot(p as usize)].load(Relaxed) > 0 && INSIDE.try_with(|i| !i.replace(true)).unwrap_or(false) {
            if let Ok(mut held) = HELD.lock() {
                if held.as_mut().and_then(|h| h.remove(&(p as usize))).is_some() {
                    MARKS[slot(p as usize)].fetch_sub(1, Relaxed);
                }
            }
            let _ = INSIDE.try_with(|i| i.set(false));
        }
        unsafe { System.dealloc(p, l) }
    }
}
#[global_allocator]
static COUNTING: Counting = Counting;

/// The live samples by the first frames of the kernel in their stacks.
fn held_by() {
    INSIDE.with(|i| i.set(true));
    let held = HELD.lock().unwrap();
    let mut by: HashMap<String, usize> = HashMap::new();
    for (bytes, trace) in held.as_ref().unwrap().values() {
        let key: Vec<&str> = trace.lines().map(str::trim).filter(|l| l.contains("catallax_") && !l.starts_with("at ") && !l.contains("scratch_heap")).take(5).collect();
        let key = key.iter().map(|l| l.split_once(": ").map_or(*l, |x| x.1)).collect::<Vec<_>>().join(" < ");
        *by.entry(key).or_default() += bytes;
    }
    let mut rows: Vec<_> = by.into_iter().collect();
    rows.sort_by(|a, b| b.1.cmp(&a.1));
    for (k, v) in rows.into_iter().take(22) {
        println!("{:5} MB {}", v >> 20, k.replace("catallax_", ""));
    }
    INSIDE.with(|i| i.set(false));
}
fn heap(at: &str) {
    println!("{at}: live {} MB peak {} MB", LIVE.load(Relaxed) >> 20, PEAK.load(Relaxed) >> 20);
}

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
    heap("built");
    held_by();
    let body = match out { Ok(EvaluatedApplicationOutcome::Model(b)) => b, Err(e) => { println!("refused {e}"); return; } };
    let t = Instant::now();
    let (bytes, work) = with_operation_budget(1_000_000_000, || body_step(&body, &mut Decider::default()));
    heap("saved");
    match bytes {
        Ok(b) => println!("save {:.2} s work {} bytes {}", t.elapsed().as_secs_f64(), work.used, b.len()),
        Err(e) => println!("save {:.2} s refused {e}", t.elapsed().as_secs_f64()),
    }
}
