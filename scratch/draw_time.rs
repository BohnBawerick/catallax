//! Scratch probe: draws every body of a STEP file at one target and says what it took.
//! draw_time FILE CHORD REPEATS LIMIT
use catallax_import::sha256_hex;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_mesh::preview::{PreviewMesh, PreviewOptions};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use serde_json::json;
use std::collections::BTreeMap;
use std::io::Write;
use std::time::Instant;

struct Seen {
    triangles: usize,
    points: usize,
    omitted: Vec<String>,
    volume: f64,
    open: usize,
}

fn seen<F: std::fmt::Debug, E: std::fmt::Debug>(mesh: PreviewMesh<F, E>) -> Seen {
    let at = &mesh.positions;
    let mut ids = BTreeMap::new();
    let id: Vec<usize> = at
        .iter()
        .map(|p| {
            let n = ids.len();
            *ids.entry(p.map(|v| (v + 0.0).to_bits())).or_insert(n)
        })
        .collect();
    let origin = at.first().copied().unwrap_or_default();
    let mut volume = 0.0;
    let mut sides = BTreeMap::<(usize, usize), i64>::new();
    for t in &mesh.triangles {
        let [a, b, c] = t
            .vertices
            .map(|i| std::array::from_fn::<f64, 3, _>(|k| at[i][k] - origin[k]));
        volume += (a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        let [a, b, c] = t.vertices.map(|i| id[i]);
        for (a, b) in [(a, b), (b, c), (c, a)] {
            *sides.entry((a.min(b), a.max(b))).or_default() += if a < b { 1 } else { -1 };
        }
    }
    Seen {
        triangles: mesh.triangles.len(),
        points: at.len(),
        omitted: mesh.omitted.iter().map(|o| format!("{o:?}").chars().take(260).collect()).collect(),
        volume,
        open: sides.values().filter(|n| **n != 0).count(),
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let bytes = std::fs::read(&args[1]).expect("a file");
    let chord = Rational::parse(&args[2]).expect("a chord");
    let repeats: usize = args[3].parse().expect("a count");
    let limit: u64 = args[4].parse().expect("a limit");
    let options = PreviewOptions {
        chord_tolerance: chord,
        angular_deviation: None,
        max_vertices: 1_000_000,
    };
    let step = StepId::new("part").expect("an id");
    let say = |what: String, run: &dyn Fn() -> Result<Seen, String>| {
        let mut best = f64::INFINITY;
        let mut last = None;
        for _ in 0..repeats {
            let start = Instant::now();
            let found = with_operation_budget(limit, run);
            best = best.min(start.elapsed().as_secs_f64());
            last = Some(found);
            if best > 2.0 {
                break;
            }
        }
        let (found, work) = last.expect("one run");
        let mut row = json!({"body": what, "seconds": best, "work": work.used,
            "refunded": work.refunded, "exhausted": work.exhausted});
        match found {
            Ok(s) => {
                row["triangles"] = json!(s.triangles);
                row["points"] = json!(s.points);
                row["omitted"] = json!(s.omitted);
                row["volume"] = json!(s.volume);
                row["open"] = json!(s.open);
            }
            Err(e) => row["error"] = json!(e),
        }
        println!("{row}");
        std::io::stdout().flush().expect("output");
    };
    let dec = &mut Decider::default();
    match open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), dec) {
        Ok(opened) => {
            for i in 0..opened.bodies().len() {
                if args.get(5).is_some_and(|only| *only != i.to_string()) {
                    continue;
                }
                let Some(view) = opened.body(i) else { continue };
                let kind = match &view {
                    BodyView::Certified { .. } => "exact",
                    BodyView::Numerical(_) => "numerical",
                    BodyView::Tolerant { .. } => "tolerant",
                    BodyView::Surfaces { .. } => continue,
                };
                say(format!("{i}:{kind}"), &|| {
                    let dec = &mut Decider::default();
                    match &view {
                        BodyView::Certified { model, body } => {
                            catallax_mesh::preview_mesh_body(model, *body, &options, dec).map(seen)
                        }
                        BodyView::Numerical(body) => {
                            catallax_mesh::preview_numerical_body(body, &options, dec).map(seen)
                        }
                        BodyView::Tolerant { import, body } => {
                            catallax_mesh::preview_tolerant_body(import, *body, &options, dec)
                                .map(seen)
                        }
                        BodyView::Surfaces { .. } => unreachable!(),
                    }
                    .map_err(|e| format!("{}: {}", e.code, e.detail))
                });
            }
        }
        Err(_) => println!("{}", json!({"body": "open", "error": "refused"})),
    }
    if args.len() > 5 {
        return;
    }
    say("file".to_owned(), &|| {
        let dec = &mut Decider::default();
        catallax_mesh::preview_step(&bytes, &options, dec)
            .map(|found| seen(found.mesh))
            .map_err(|e| format!("{}: {}", e.code, e.detail))
    });
}
