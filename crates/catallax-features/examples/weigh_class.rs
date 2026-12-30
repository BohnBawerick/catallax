//! scratch probe
use catallax_features::evaluate;
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::{BodyView, open_step};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Pose, RVector3, Rotation};
use serde_json::{Value, json};
use std::f64::consts::PI;
const LOOK: u64 = 100_000_000;

struct Dice(u64);
impl Dice {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 33) as f64) / (1u64 << 31) as f64
    }
    fn of(&mut self, a: f64, b: f64) -> f64 {
        a + (b - a) * self.next()
    }
    fn pick<T: Copy>(&mut self, from: &[T]) -> T {
        from[(self.next() * from.len() as f64) as usize]
    }
}
fn n(x: f64) -> String {
    format!("{x:.6}")
}
fn round(x: f64) -> f64 {
    n(x).parse().unwrap()
}

/// Simpson over smooth pieces after x = a + (b-a) sin^2: tames square-root ends.
fn integral(f: impl Fn(f64) -> f64, stops: &[f64]) -> f64 {
    let mut s = stops.to_vec();
    s.sort_by(f64::total_cmp);
    let m = 4000;
    s.windows(2)
        .map(|w| {
            let (a, b) = (w[0], w[1]);
            if b - a < 1e-15 {
                return 0.0;
            }
            let g = |t: f64| {
                let c = (t * PI).sin();
                f(a + (b - a) * (0.5 - 0.5 * (t * PI).cos())) * (b - a) * 0.5 * PI * c
            };
            (0..=m)
                .map(|i| {
                    (if i == 0 || i == m {
                        1.0
                    } else if i % 2 == 1 {
                        4.0
                    } else {
                        2.0
                    }) * g(i as f64 / m as f64)
                })
                .sum::<f64>()
                / (3.0 * m as f64)
        })
        .sum()
}

fn width(lo: &Rational, hi: &Rational) -> (f64, f64) {
    ((lo + hi).to_f64_nearest() / 2.0, (hi - lo).to_f64_nearest())
}

fn main() {
    let count: usize = std::env::args().nth(1).unwrap().parse().unwrap();
    let seed: u64 = std::env::args().nth(2).unwrap().parse().unwrap();
    let only: Option<usize> = std::env::args().nth(3).map(|a| a.parse().unwrap());
    for case in 0..count {
        if only.is_some_and(|o| o != case) {
            continue;
        }
        let mut d = Dice(seed * 1000 + case as u64);
        for _ in 0..8 {
            d.next();
        }
        // Everything stands along z in one frame, turned as a whole.
        let place = if case % 3 == 0 {
            [1, 0, 0, 0]
        } else {
            d.pick(&[[7, 2, -3, 5], [1, 1, 0, 0], [3, -1, 2, 1], [9, 1, 0, 4]])
        }
        .map(Rational::from_i64);
        let height = round(d.of(20.0, 40.0));
        let near = d.pick(&[1.0, 0.1, 0.02, 1e-2, 1e-3, 1e-4, 1e-5, 0.0]) * d.pick(&[1.0, -1.0]);
        // The bore's radius, and how far its axis is from the pocket's.
        let bore = round(d.of(1.5, 5.0));
        let way = d.of(0.0, 2.0 * PI);
        let (cx, cy) = (round(d.of(-3.0, 3.0)), round(d.of(-3.0, 3.0)));
        let (bx, by) = (
            round(cx + (bore - near) * way.cos()),
            round(cy + (bore - near) * way.sin()),
        );
        let apart = (bx - cx).hypot(by - cy);
        let pocket = d.pick(&[
            "drill",
            "sink",
            "ball",
            "ball_deep",
            "ring",
            "cylinder",
            "slope",
        ]);
        let wide = round(d.of(3.0, 6.0));
        let low = round(d.of(5.0, 9.0));
        let q: [Rational; 4] = place.clone();
        let turn =
            Rotation::from_quaternion(q[0].clone(), q[1].clone(), q[2].clone(), q[3].clone())
                .unwrap();
        let _ = turn;
        let pose = |x: f64, y: f64, z: f64| {
            // turned position by quaternion
            let r = |t: f64| Rational::parse(&n(t)).unwrap();
            let [w, i, j, k] = &q;
            let v = [r(x), r(y), r(z)];
            let two = Rational::from_i64(2);
            let s = w * w + i * i + j * j + k * k;
            let u = [i, j, k];
            let cross = |a: [&Rational; 3], b: &[Rational; 3]| {
                [
                    a[1] * &b[2] - a[2] * &b[1],
                    a[2] * &b[0] - a[0] * &b[2],
                    a[0] * &b[1] - a[1] * &b[0],
                ]
            };
            let t = cross(u, &v).map(|c| &c * &two);
            let t2 = cross(u, &t);
            let at: Vec<String> = (0..3)
                .map(|c| (&v[c] + &(&(&(w * &t[c]) + &t2[c]) / &s)).to_string())
                .collect();
            json!({"rotation": q.each_ref().map(ToString::to_string), "translation": at})
        };
        // z of the pocket's floor below the top, as a function of the distance from its axis; and its kinks.
        let half = d.pick(&[1.0f64, 0.57735, 0.5, 2.0]);
        let mut steps: Vec<Value> = vec![];
        let base = d.pick(&["block", "round", "wedge"]);
        let (whole, side) = match base {
            "block" => {
                steps.push(json!({"id":"b","op":"block","size":["40","40",n(height)],"pose":pose(-20.0,-20.0,0.0)}));
                (1600.0 * height, 0)
            }
            "round" => {
                steps.push(json!({"id":"b","op":"cylinder","radius":"20","height":n(height),"pose":pose(0.0,0.0,0.0)}));
                (PI * 400.0 * height, 0)
            }
            _ => {
                steps.push(json!({"id":"b","op":"cone","base_radius":"25","top_radius":"17","height":n(height),"pose":pose(0.0,0.0,0.0)}));
                (PI * height * (625.0 + 425.0 + 289.0) / 3.0, 0)
            }
        };
        let _ = side;
        let top = height;
        let (own, depth): (f64, Box<dyn Fn(f64) -> f64>);
        let mut cut = |steps: &mut Vec<Value>, k: usize, tool: Value| {
            let from = if k == 0 {
                "b".to_owned()
            } else {
                format!("c{}", k - 1)
            };
            let mut tool = tool;
            tool["id"] = format!("t{k}").into();
            steps.push(tool);
            steps.push(json!({"id":format!("c{k}"),"op":"boolean","kind":"subtract","target":from,"tool":format!("t{k}")}));
        };
        let mut k = 0;
        match pocket {
            "drill" => {
                let tip = round(wide * half);
                cut(
                    &mut steps,
                    k,
                    json!({"op":"cone","base_radius":"0","top_radius":n(wide),"height":n(tip),"pose":pose(cx,cy,low)}),
                );
                k += 1;
                cut(
                    &mut steps,
                    k,
                    json!({"op":"cylinder","radius":n(wide),"height":n(top - low - tip + 1.0),"pose":pose(cx,cy,low + tip)}),
                );
                k += 1;
                own = PI * wide * wide * (tip / 3.0 + top - low - tip);
                depth = Box::new(move |r| {
                    if r < wide {
                        top - low - tip * r / wide
                    } else {
                        0.0
                    }
                });
            }
            "sink" => {
                // a cone whose mouth is the top face
                let tip = top - low;
                let wide2 = round(wide);
                cut(
                    &mut steps,
                    k,
                    json!({"op":"cone","base_radius":"0","top_radius":n(wide2),"height":n(tip),"pose":pose(cx,cy,low)}),
                );
                k += 1;
                own = PI * wide * wide * tip / 3.0;
                depth = Box::new(move |r| {
                    if r < wide {
                        tip * (1.0 - r / wide)
                    } else {
                        0.0
                    }
                });
            }
            "ball" => {
                cut(
                    &mut steps,
                    k,
                    json!({"op":"sphere","radius":n(wide),"pose":pose(cx,cy,top)}),
                );
                k += 1;
                own = 2.0 * PI * wide.powi(3) / 3.0;
                depth = Box::new(move |r| {
                    if r < wide {
                        (wide * wide - r * r).sqrt()
                    } else {
                        0.0
                    }
                });
            }
            "ball_deep" => {
                cut(
                    &mut steps,
                    k,
                    json!({"op":"sphere","radius":n(wide),"pose":pose(cx,cy,top / 2.0)}),
                );
                k += 1;
                own = 4.0 * PI * wide.powi(3) / 3.0;
                depth = Box::new(move |r| {
                    if r < wide {
                        2.0 * (wide * wide - r * r).sqrt()
                    } else {
                        0.0
                    }
                });
            }
            "ring" => {
                let tube = round(wide * 0.3);
                cut(
                    &mut steps,
                    k,
                    json!({"op":"torus","major":n(wide),"minor":n(tube),"pose":pose(cx,cy,top)}),
                );
                k += 1;
                own = PI * PI * tube * tube * wide;
                depth = Box::new(move |r| {
                    if (r - wide).abs() < tube {
                        (tube * tube - (r - wide) * (r - wide)).sqrt()
                    } else {
                        0.0
                    }
                });
            }
            "cylinder" => {
                let floor = top - low;
                cut(
                    &mut steps,
                    k,
                    json!({"op":"cylinder","radius":n(wide),"height":n(floor + 1.0),"pose":pose(cx,cy,low)}),
                );
                k += 1;
                own = PI * wide * wide * floor;
                depth = Box::new(move |r| if r < wide { floor } else { 0.0 });
            }
            _ => {
                // A flat cone frustum pocket
                let tip = round(wide * half);
                let inner = round(wide * 0.05);
                cut(
                    &mut steps,
                    k,
                    json!({"op":"cone","base_radius":n(inner),"top_radius":n(wide),"height":n(tip),"pose":pose(cx,cy,top - tip)}),
                );
                k += 1;
                own = PI * tip * (wide * wide + wide * inner + inner * inner) / 3.0;
                depth = Box::new(move |r| {
                    if r < inner {
                        tip
                    } else if r < wide {
                        tip * (wide - r) / (wide - inner)
                    } else {
                        0.0
                    }
                });
            }
        }
        cut(
            &mut steps,
            k,
            json!({"op":"cylinder","radius":n(bore),"height":n(height + 4.0),"pose":pose(bx,by,-2.0)}),
        );
        // The circle of radius r about the pocket's axis, inside the bore.
        let arc = |r: f64| {
            if r <= 0.0 {
                return if apart < bore { 2.0 * PI } else { 0.0 };
            }
            let c = (r * r + apart * apart - bore * bore) / (2.0 * r * apart);
            2.0 * c.clamp(-1.0, 1.0).acos()
        };
        let mut stops = vec![0.0, (bore - apart).abs(), apart + bore];
        stops.extend(
            [wide, wide * 0.7, wide * 1.3, round(wide * 0.05)]
                .into_iter()
                .filter(|s| *s < apart + bore),
        );
        if pocket == "ring" {
            let t = round(wide * 0.3);
            for s in [wide - t, wide + t] {
                if s < apart + bore {
                    stops.push(s);
                }
            }
        }
        let shared = integral(|r| depth(r) * r * arc(r), &stops);
        let expected = whole - own - PI * bore * bore * height + shared;
        let label = format!(
            "{case} {base} {pocket} near={near:e} turned={}",
            case % 3 != 0
        );
        let recipe =
            json!({"format":"catallax-recipe/6","name":"p","steps":steps,"result":format!("c{k}")});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let (built, w) =
            with_operation_budget(200_000_000, || evaluate(&recipe, &mut Decider::default()));
        let built = match built {
            Ok(b) => b,
            Err(e) => {
                println!("{label} BUILD {e:?} {}", w.used);
                continue;
            }
        };
        let clock = std::time::Instant::now();
        let (v, vw) = with_operation_budget(LOOK, || {
            catallax_measure::volume(
                &built.model,
                built.result,
                &Default::default(),
                &mut Decider::default(),
            )
        });
        let vt = clock.elapsed().as_secs_f64();
        let (a, aw) = with_operation_budget(LOOK, || {
            catallax_measure::area(
                &built.model,
                built.result,
                &Default::default(),
                &mut Decider::default(),
            )
        });
        let (c, cw) = with_operation_budget(LOOK, || {
            catallax_measure::centroid(
                &built.model,
                built.result,
                &Default::default(),
                &mut Decider::default(),
            )
        });
        let vol = v
            .as_ref()
            .map(|v| width(&v.value.lo, &v.value.hi))
            .map_err(|e| e.code.to_string());
        let ar = a
            .as_ref()
            .map(|v| width(&v.value.lo, &v.value.hi))
            .map_err(|e| e.code.to_string());
        let ce = c
            .as_ref()
            .map(|v| {
                v.value
                    .as_ref()
                    .map(|c| c.each_ref().map(|c| width(&c.lo, &c.hi)))
            })
            .map_err(|e| e.code.to_string());
        let mut file = Vec::new();
        let dec = &mut Decider::default();
        let again = catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            dec,
            &mut file,
        )
        .map_err(|e| e.code.to_string())
        .and_then(|_| {
            let step = StepId::new("part").unwrap();
            let opened = open_step(&file, &sha256_hex(&file), &step, Default::default(), dec)
                .map_err(|e| format!("{e:?}"))?;
            let kind = match opened.body(0) {
                Some(BodyView::Certified { .. }) => "exact",
                Some(BodyView::Numerical(_)) => "fitted",
                Some(BodyView::Tolerant { .. }) => "tolerant",
                _ => "none",
            };
            weigh_opened(&opened, 0, 1e-9, dec)
                .map(|(w, _)| (kind, w))
                .map_err(|e| e.code.to_string())
        });
        let mut line = format!("{label} t={vt:.2} work={}/{}/{}", vw.used, aw.used, cw.used);
        let mut bad = false;
        match &vol {
            Ok((v, e)) => {
                bad |= (v - expected).abs() > e + 1e-8 * expected || *e > 1e-9 * expected;
                line += &format!(" V={v:.9} +-{e:.1e} F={:.1e}", v - expected);
            }
            Err(e) => {
                bad = true;
                line += &format!(" V:{e}");
            }
        }
        match &ar {
            Ok((v, e)) => {
                bad |= *e > 1e-9 * v;
                line += &format!(" A={v:.6} +-{e:.1e}");
            }
            Err(e) => {
                bad = true;
                line += &format!(" A:{e}");
            }
        }
        match &ce {
            Ok(Some(c)) => {
                let e = c.iter().map(|c| c.1).fold(0.0, f64::max);
                bad |= e > 1e-8;
                line += &format!(" C+-{e:.1e}");
            }
            Ok(None) => {
                bad = true;
            }
            Err(e) => {
                bad = true;
                line += &format!(" C:{e}");
            }
        }
        match &again {
            Ok((kind, w)) => {
                line += &format!(
                    " {kind} dV={:.1e}/{:.1e}",
                    w.volume.value - vol.as_ref().map_or(expected, |v| v.0),
                    w.volume.error
                );
                bad |= vol.as_ref().is_ok_and(|v| {
                    (w.volume.value - v.0).abs() > w.volume.error + v.1 + 1e-9 * expected
                });
                if let Ok((v, e)) = &ar {
                    line += &format!(" dA={:.1e}/{:.1e}", w.area.value - v, w.area.error);
                    bad |= (w.area.value - v).abs() > w.area.error + e + 1e-9 * v;
                }
                if let Ok(Some(c)) = &ce {
                    let far = (0..3)
                        .map(|i| (w.centroid[i].value - c[i].0).abs())
                        .fold(0.0, f64::max);
                    line += &format!(" dC={far:.1e}");
                    bad |= far > 1e-6;
                }
            }
            Err(e) => line += &format!(" AGAIN {e}"),
        }
        println!("{}{line}", if bad { "BAD " } else { "ok  " });
    }
    let _ = (
        Pose::identity(),
        RVector3::new(Rational::zero(), Rational::zero(), Rational::zero()),
    );
}
