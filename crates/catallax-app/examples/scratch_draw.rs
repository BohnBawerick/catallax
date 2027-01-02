//! Scratch probe: open each STEP file, then weigh and draw every body, with times.
use std::time::Instant;

use catallax_import::{sha256_hex, tolerant::{edit::weigh_opened, opened}};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::numerical::DEFAULT_WORK;

fn rss() -> String {
    let status = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    status.lines().filter(|l| l.starts_with("VmRSS") || l.starts_with("VmHWM")).collect::<Vec<_>>().join(" ")
}

fn main() {
    let only: Option<usize> = std::env::var("ONLY").ok().and_then(|x| x.parse().ok());
    let slow: f64 = std::env::var("SLOW").ok().and_then(|x| x.parse().ok()).unwrap_or(500.0);
    for path in std::env::args().skip(1) {
        let bytes = std::fs::read(&path).unwrap();
        let name = std::path::Path::new(&path).file_stem().unwrap().to_string_lossy().into_owned();
        let start = Instant::now();
        let opened = match opened::open_step(&bytes, &sha256_hex(&bytes), &StepId::new("probe").unwrap(), Default::default(), &mut Decider::default()) {
            Ok(opened) => opened,
            Err(error) => {
                println!("{name} open {:.0} ms error {error:?}", start.elapsed().as_secs_f64() * 1e3);
                continue;
            }
        };
        let n = opened.bodies().len();
        println!("rss after open {}", rss());
        println!("{name} open {:.0} ms bodies {n}", start.elapsed().as_secs_f64() * 1e3);
        let (mut weigh, mut solid, mut mesh, mut refused, mut loose, mut triangles) = (0.0, 0.0, 0.0, 0, 0, 0);
        for index in 0..n {
            if only.is_some_and(|o| o != index) {
                continue;
            }
            let t = Instant::now();
            if std::env::var_os("NO_WEIGH").is_none() {
                let (w, _) = with_operation_budget(DEFAULT_WORK, || weigh_opened(&opened, index, 1e-6, &mut Decider::default()));
                refused += usize::from(w.is_err());
            }
            let a = t.elapsed().as_secs_f64();
            weigh += a;
            if opened.bodies()[index].is_loose() {
                loose += 1;
                continue;
            }
            let t = Instant::now();
            let (made, _) = with_operation_budget(DEFAULT_WORK, || opened.solid(index, &mut Decider::default()).map_err(|e| format!("{e:?}")));
            let b = t.elapsed().as_secs_f64();
            solid += b;
            let t = Instant::now();
            let mut c = 0.0;
            if let Ok(made) = made {
                let (drawn, _) = with_operation_budget(DEFAULT_WORK, || catallax_mesh::preview_body(&made.model, made.body, &Default::default(), &mut Decider::default()));
                c = t.elapsed().as_secs_f64();
                if let Ok(drawn) = drawn {
                    triangles += drawn.triangles.len();
                }
            }
            mesh += c;
            if only.is_some() {
                println!("rss after body {index} {}", rss());
            }
            if index % 25 == 0 {
                println!("rss after body {index} {}", rss());
            }
            if (a + b + c) * 1e3 > slow {
                println!("{name} body {index} {:?} weigh {:.0} solid {:.0} mesh {:.0}", opened.bodies()[index].tier(), a * 1e3, b * 1e3, c * 1e3);
            }
        }
        println!("{name} total weigh {:.1} s solid {:.1} s mesh {:.1} s refused {refused} loose {loose} triangles {triangles}", weigh, solid, mesh);
    }
}
