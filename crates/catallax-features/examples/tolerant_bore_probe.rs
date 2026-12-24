//! Scratch probe: opens a STEP file and drills holes in its numerical body.
use catallax_features::hole::{HoleTool, through_tolerant};
use catallax_import::tolerant::opened::{self, BodyView};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::*;
use catallax_shapes::{Curve, Surface};
use catallax_topology::numerical::NumericalBody;
use serde_json::{Value, json};

type V = [f64; 3];
fn sub(a: V, b: V) -> V { std::array::from_fn(|i| a[i] - b[i]) }
fn dot(a: V, b: V) -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] }
fn cross(a: V, b: V) -> V { [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]] }
fn unit(a: V) -> V { let l = dot(a, a).sqrt(); a.map(|c| c / l) }
fn num(x: f64) -> Number { Number::new(Rational::parse(&format!("{x:.9}")).unwrap()) }

struct Place { face: String, point: V, normal: V, exact: [Rational; 3], room: f64, tilted: bool }

fn places(body: &NumericalBody) -> Vec<Place> {
    let d = body.definition();
    let mut dec = Decider::default();
    let mut found = Vec::new();
    for face in &d.faces {
        let Surface::Plane(plane) = &face.surface else { continue };
        let real = |v: &catallax_numbers::Real| v.as_rational().unwrap_or_else(|| Rational::from_f64_exact(v.to_f64()).unwrap());
        let side = if face.sense == catallax_topology::Sense::Same { 1 } else { -1 };
        let exact = [&plane.normal.x, &plane.normal.y, &plane.normal.z].map(|v| real(v) * Rational::from_i64(side));
        let n = unit(exact.each_ref().map(|v| v.to_f64_nearest()));
        let square = exact.iter().fold(Rational::zero(), |s, v| s + v * v);
        let tilted = !(0..3).any(|i| n[i].abs() > 1.0 - 1e-12);
        let _ = square;
        let mut seed = [0.0; 3];
        seed[(0..3).min_by(|a, b| n[*a].abs().total_cmp(&n[*b].abs())).unwrap()] = 1.0;
        let x = unit(cross(n, seed));
        let y = cross(n, x);
        let origin = d.vertices[d.edges[face.loops[0][0].edge].vertices[0]].position.each_ref().map(|v| v.to_f64_nearest());
        let mut sides: Vec<([f64; 2], [f64; 2])> = Vec::new();
        for trim in face.loops.iter().flatten() {
            let e = &d.edges[trim.edge];
            let count = if matches!(e.curve, Curve::Line(_)) { 1 } else { 24 };
            let pts: Vec<[f64; 2]> = (0..=count).map(|i| {
                let t = &e.parameters[0] + &(&(&e.parameters[1] - &e.parameters[0]) * &Rational::from_ratio(i, count).unwrap());
                let p = if i == 0 { d.vertices[e.vertices[0]].position.each_ref().map(|v| v.to_f64_nearest()) }
                    else if i == count { d.vertices[e.vertices[1]].position.each_ref().map(|v| v.to_f64_nearest()) }
                    else { e.curve.evaluate(&catallax_numbers::Ball::from_rational(&t, 128), &dec).unwrap().unwrap().map(|b| b.mid().to_f64_nearest()) };
                let r = sub(p, origin);
                [dot(r, x), dot(r, y)]
            }).collect();
            sides.extend(pts.windows(2).map(|w| (w[0], w[1])));
        }
        let (mut lo, mut hi) = ([f64::INFINITY; 2], [f64::NEG_INFINITY; 2]);
        for (a, _) in &sides { for k in 0..2 { lo[k] = lo[k].min(a[k]); hi[k] = hi[k].max(a[k]); } }
        let mut best: Option<([f64; 2], f64)> = None;
        const N: usize = 41;
        for i in 1..N { for j in 1..N {
            let q = [lo[0] + (hi[0]-lo[0]) * i as f64 / N as f64, lo[1] + (hi[1]-lo[1]) * j as f64 / N as f64];
            let mut inside = false;
            let mut room = f64::INFINITY;
            for (a, b) in &sides {
                if (a[1] > q[1]) != (b[1] > q[1]) && q[0] < (b[0]-a[0]) * (q[1]-a[1]) / (b[1]-a[1]) + a[0] { inside = !inside; }
                let dd = [b[0]-a[0], b[1]-a[1]];
                let l = dd[0]*dd[0]+dd[1]*dd[1];
                let t = if l > 0.0 { (((q[0]-a[0])*dd[0]+(q[1]-a[1])*dd[1])/l).clamp(0.0,1.0) } else { 0.0 };
                room = room.min((q[0]-a[0]-t*dd[0]).hypot(q[1]-a[1]-t*dd[1]));
            }
            if inside && best.is_none_or(|(_, r)| room > r) { best = Some((q, room)); }
        } }
        let Some((q, room)) = best else { continue };
        let point = std::array::from_fn(|i| origin[i] + q[0]*x[i] + q[1]*y[i]);
        found.push(Place { face: face.key.clone(), point, normal: n, exact, room, tilted });
    }
    let _ = &mut dec;
    found.sort_by(|a, b| b.room.total_cmp(&a.room));
    found
}

fn bands(tool: &HoleTool) -> Value {
    json!(tool.bands.iter().map(|b| [b.depth[0].to_f64().max(-1e4), b.depth[1].to_f64().min(1e4), b.radius[0].to_f64(), b.radius[1].to_f64()]).collect::<Vec<_>>())
}

thread_local! { static LAST: std::cell::RefCell<Value> = const { std::cell::RefCell::new(Value::Null) }; }
struct Job { kind: String, at: V, dir: V, r: f64, depth: Option<f64>, head: Option<(bool, f64, f64)>, tip: bool }

fn hard(body: &NumericalBody) -> Vec<Job> {
    let d = body.definition();
    let dec = Decider::default();
    let at64 = |c: &Curve, t: f64| -> V { c.evaluate(&catallax_numbers::Ball::from_rational(&Rational::from_f64_exact(t).unwrap(), 64), &dec).unwrap().unwrap().map(|b| b.mid().to_f64_nearest()) };
    let mut jobs = Vec::new();
    let mut count = std::collections::BTreeMap::new();
    let mut more = |k: &str, n: usize| { let c = count.entry(k.to_owned()).or_insert(0usize); *c += 1; *c <= n };
    let v3 = |p: &catallax_shapes::Vector3| unit([p.x.to_f64(), p.y.to_f64(), p.z.to_f64()]);
    let p3 = |p: &catallax_shapes::Point3| [p.x.to_f64(), p.y.to_f64(), p.z.to_f64()];
    // Over an edge and on a corner.
    for face in &d.faces {
        let Surface::Plane(plane) = &face.surface else { continue };
        let s = if face.sense == catallax_topology::Sense::Same { -1.0 } else { 1.0 };
        let dir = v3(&plane.normal).map(|c| c * s);
        for trim in face.loops[0].iter() {
            let e = &d.edges[trim.edge];
            let ends = e.vertices.map(|v| d.vertices[v].position.each_ref().map(|c| c.to_f64_nearest()));
            let l = dot(sub(ends[1], ends[0]), sub(ends[1], ends[0])).sqrt();
            if l < 1.0 { continue }
            let r = (0.2 * l).min(1.5);
            let mid: V = std::array::from_fn(|i| ends[0][i] + 0.47 * (ends[1][i] - ends[0][i]));
            let kind = if matches!(e.curve, Curve::Line(_)) { "edge-line" } else { "edge-curve" };
            let mid = if kind == "edge-line" { mid } else { at64(&e.curve, 0.53 * e.parameters[0].to_f64_nearest() + 0.47 * e.parameters[1].to_f64_nearest()) };
            if more(kind, 3) { jobs.push(Job { kind: kind.into(), at: mid, dir, r, depth: None, head: None, tip: false }); }
            if more("edge-blind", 2) { jobs.push(Job { kind: "edge-blind".into(), at: mid, dir, r, depth: Some(0.9 * r), head: Some((true, 1.5 * r, 0.4 * r)), tip: true }); }
            if more("corner", 3) { jobs.push(Job { kind: "corner".into(), at: ends[0], dir, r: r * 0.9, depth: None, head: None, tip: false }); }
        }
    }
    // Into curved faces, along the inward normal, and coaxial with bores.
    for face in &d.faces {
        let mut uv = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
        for t in face.loops.iter().flatten() { for q in &t.uv { for k in 0..2 { let x = q[k].to_f64_nearest(); uv[k] = [uv[k][0].min(x), uv[k][1].max(x)]; } } }
        let ball = |x: f64| catallax_numbers::Ball::from_rational(&Rational::from_f64_exact(x).unwrap(), 64);
        let mid = [0.45 * uv[0][0] + 0.55 * uv[0][1], 0.5 * (uv[1][0] + uv[1][1])];
        let name = match &face.surface { Surface::Cylinder(_) => "cylinder", Surface::Cone(_) => "cone", Surface::Sphere(_) => "sphere", Surface::Torus(_) => "torus", Surface::BSpline(_) => "spline", _ => continue };
        let out = if face.sense == catallax_topology::Sense::Same { 1.0 } else { -1.0 };
        let get = |u: f64, v: f64| -> V { face.surface.evaluate(&ball(u), &ball(v), &dec).unwrap().map(|b| b.mid().to_f64_nearest()) };
        let p = get(mid[0], mid[1]);
        let (hu, hv) = ((uv[0][1] - uv[0][0]) * 1e-4, (uv[1][1] - uv[1][0]) * 1e-4);
        let (a, b) = (sub(get(mid[0] + hu, mid[1]), p), sub(get(mid[0], mid[1] + hv), p));
        let n = cross(a, b);
        if dot(n, n) == 0.0 { continue }
        let n = unit(n).map(|c| c * out);
        let size = (dot(a, a).sqrt() * 1e4).min(dot(b, b).sqrt() * 1e4);
        let r = (0.2 * size).min(1.5);
        let kind = format!("into-{name}{}", if out > 0.0 { "" } else { "-bore" });
        if r > 0.02 && more(&kind, 3) {
            let dir = n.map(|c| -c);
            jobs.push(Job { kind: kind.clone(), at: p, dir, r, depth: None, head: None, tip: false });
            jobs.push(Job { kind: format!("{kind}-csink"), at: p, dir, r, depth: Some(3.0 * r), head: Some((false, 1.5 * r, 0.0)), tip: true });
        }
        if let Surface::Cylinder(c) = &face.surface && out < 0.0 {
            let (axis, origin, r) = (v3(&c.axis), p3(&c.origin), c.radius_sq.to_f64().sqrt());
            for other in &d.faces {
                let Surface::Plane(plane) = &other.surface else { continue };
                let s = if other.sense == catallax_topology::Sense::Same { 1.0 } else { -1.0 };
                let n = v3(&plane.normal).map(|c| c * s);
                if dot(n, axis).abs() < 1.0 - 1e-9 { continue }
                let shares = other.loops.iter().flatten().any(|t| face.loops.iter().flatten().any(|u| u.edge == t.edge));
                if !shares || !more("coax", 3) { continue }
                let h = dot(sub(p3(&plane.origin), origin), n) / dot(axis, n);
                let at: V = std::array::from_fn(|i| origin[i] + h * axis[i]);
                let dir = n.map(|c| -c);
                jobs.push(Job { kind: "coax-cbore".into(), at, dir, r, depth: None, head: Some((true, 1.4 * r, 0.3 * r)), tip: false });
                jobs.push(Job { kind: "coax-csink".into(), at, dir, r, depth: None, head: Some((false, 1.4 * r, 0.0)), tip: false });
                jobs.push(Job { kind: "coax-wider".into(), at, dir, r: 1.15 * r, depth: Some(r), head: None, tip: true });
            }
        }
    }
    // Exactly to the far face.
    for place in places(body).iter().take(3) {
        let r = (place.room * 0.45).min(2.0);
        if r < 0.02 { continue }
        for other in &d.faces {
            let Surface::Plane(plane) = &other.surface else { continue };
            let s = if other.sense == catallax_topology::Sense::Same { 1.0 } else { -1.0 };
            let n = v3(&plane.normal).map(|c| c * s);
            let depth = -dot(sub(p3(&plane.origin), place.point), place.normal);
            if dot(n, place.normal) < -1.0 + 1e-9 && depth > 0.1 && more("to-far", 3) {
                let dir = place.normal.map(|c| -c);
                jobs.push(Job { kind: "to-far-flat".into(), at: place.point, dir, r, depth: Some(depth), head: None, tip: false });
                jobs.push(Job { kind: "to-far-drill".into(), at: place.point, dir, r, depth: Some(depth), head: None, tip: true });
            }
        }
    }
    jobs
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (path, out) = (&args[1], &args[2]);
    let most: usize = args.get(3).map_or(4, |v| v.parse().unwrap());
    let bytes = std::fs::read(path).unwrap();
    let id = std::path::Path::new(path).file_stem().unwrap().to_string_lossy().into_owned();
    let sha = catallax_import::sha256_hex(&bytes);
    let step = StepId::new("import_source").unwrap();
    let read = || opened::open_step(&bytes, &sha, &step, Default::default(), &mut Decider::default());
    let started = std::time::Instant::now();
    let (first, work) = with_operation_budget(1_000_000_000, read);
    let opened = if work.exhausted { read() } else { first };
    let Ok(opened) = opened else { println!("{}", json!({"id": id, "refused": true})); return };
    let open_s = started.elapsed().as_secs_f64();
    for index in 0..opened.bodies().len() {
        let Some(BodyView::Numerical(body)) = opened.body(index) else { continue };
        let all = places(body);
        // The roomiest faces, and the roomiest tilted ones.
        let mut chosen: Vec<&Place> = all.iter().filter(|p| !p.tilted).take(most).collect();
        chosen.extend(all.iter().filter(|p| p.tilted).take(most));
        let largest = body.tolerances().largest_mm().to_f64_nearest();
        let (base, wrote) = with_operation_budget(2_000_000_000, || catallax_step::numerical::build(body, &Default::default(), &mut Decider::default()));
        println!("{}", json!({"id": id, "body": index, "base_step": base.err().map(|e| e.code), "base_wrote": wrote.used, "faces": body.counts().faces, "flat": all.len(), "tilted": all.iter().filter(|p| p.tilted).count(), "tolerance": largest, "open_s": open_s}));
        if most == 0 {
            let run = |body: &NumericalBody, key: &str, job: &Job| {
                let at = HolePlacement { id: ElementId::new("h").unwrap(), point: Point3(job.at.map(num)), direction: Vector3(job.dir.map(|c| Number::new(Rational::from_f64_exact(c).unwrap()))) };
                with_operation_budget(200_000_000, || {
                    let mut dec = Decider::default();
                    let head = job.head.map(|(bore, r, h)| if bore { HoleHead::Counterbore { diameter: num(2.0 * r), depth: num(h) } } else { HoleHead::Countersink { diameter: num(2.0 * r), angle: num(90.0) } });
                    let depth = job.depth.map_or(HoleDepth::Through, |d| HoleDepth::Blind(Number::new(Rational::from_f64_exact(d).unwrap())));
                    let tip = if job.tip { HoleTip::Cone(num(118.0)) } else { HoleTip::Flat };
                    let tool = HoleTool::new(&at, num(2.0 * job.r).value(), &depth, &tip, head.as_ref(), &Rational::from_i64(100_000), &mut dec)?;
                    let shape = json!({"point": at.point.0.each_ref().map(|v| v.value().to_f64_nearest()), "dir": job.dir, "bands": bands(&tool)});
                    LAST.with(|last| *last.borrow_mut() = shape);
                    through_tolerant::through(body, key, &tool, &mut dec).map(|d| (d, json!({"point": at.point.0.each_ref().map(|v| v.value().to_f64_nearest()), "dir": job.dir, "bands": bands(&tool)})))
                })
            };
            let mut report = |k: usize, kind: &str, result: Result<(through_tolerant::Drilled, Vec<Value>), catallax_numbers::Refusal>, used: u64, s: f64, r: f64| {
                let mut row = json!({"id": id, "body": index, "place": k, "kind": kind, "r": r, "used": used, "s": s, "tilted": false});
                match result {
                    Err(e) => { row["code"] = e.code.into(); row["detail"] = Value::from(e.detail.chars().take(300).collect::<String>()); row["tools"] = LAST.with(|last| json!([last.borrow().clone()])); }
                    Ok((drilled, tools)) => {
                        row["walls"] = drilled.walls.len().into();
                        row["faults"] = drilled.body.topology_faults().len().into();
                        row["tolerance"] = drilled.body.tolerances().largest_mm().to_f64_nearest().into();
                        row["tools"] = json!(tools);
                        let mut dec = Decider::default();
                        let (written, _) = with_operation_budget(2_000_000_000, || catallax_step::numerical::build(&drilled.body, &Default::default(), &mut dec));
                        match written {
                            Ok(step) => { let name = format!("{out}/{id}-{index}-{k}-{kind}.step"); std::fs::write(&name, step.bytes()).unwrap(); row["step"] = name.into(); }
                            Err(e) => { row["step_code"] = format!("{}: {}", e.code, e.detail).into(); }
                        }
                        if let Err(e) = catallax_mesh::preview::preview_numerical_body(&drilled.body, &Default::default(), &mut dec) { row["mesh_code"] = format!("{}: {}", e.code, e.detail).into(); }
                    }
                }
                println!("{row}");
            };
            let only = std::env::var("BORE_ONLY").ok();
            for (k, job) in hard(body).iter().enumerate() {
                if only.as_ref().is_some_and(|only| !only.split(',').any(|o| o == k.to_string())) { continue }
                let t0 = std::time::Instant::now();
                let (result, work) = run(body, "drilled", job);
                report(k, &job.kind, result.map(|(d, t)| (d, vec![t])), work.used, t0.elapsed().as_secs_f64(), job.r);
            }
            // A second hole through the first.
            for (k, place) in all.iter().take(2).enumerate() {
                if only.as_ref().is_some_and(|only| !only.contains("second")) { continue }
                let r = (place.room * 0.3).min(1.5);
                if r < 0.02 { continue }
                let dir = place.normal.map(|c| -c);
                let first = Job { kind: String::new(), at: place.point, dir, r, depth: None, head: None, tip: false };
                let t = unit(cross(place.normal, [0.31, 0.77, 0.55]));
                let (Ok((one, tool)), _) = run(body, "one", &first) else { println!("{}", json!({"id": id, "kind": "second", "code": "first failed", "detail": "", "r": r, "used": 0, "s": 0.0, "place": k})); continue };
                for (kind, dir, by, head) in [("second-slant", unit(std::array::from_fn(|i| dir[i] + 0.5 * t[i])), 0.3, None), ("second-beside", dir, 1.3, None), ("second-cbore", dir, 0.0, Some((true, 1.8 * r, 0.5 * r)))] {
                    let job = Job { kind: kind.into(), at: std::array::from_fn(|i| place.point[i] + by * r * t[i]), dir, r: if head.is_some() { r } else { 0.8 * r }, depth: None, head, tip: false };
                    let t0 = std::time::Instant::now();
                    let (result, work) = run(&one.body, "two", &job);
                    report(k, kind, result.map(|(d, t)| (d, vec![tool.clone(), t])), work.used, t0.elapsed().as_secs_f64(), r);
                }
            }
            continue;
        }
        for (k, place) in chosen.into_iter().enumerate() {
            let r = (place.room * 0.45).min(2.0);
            if r < 0.02 { continue }
            let d = 2.0 * r;
            let head = |kind: &str| -> Option<HoleHead> { match kind {
                "cbore" => Some(HoleHead::Counterbore { diameter: num(1.7 * d), depth: num(0.6 * r) }),
                "csink" => Some(HoleHead::Countersink { diameter: num(1.7 * d), angle: num(90.0) }),
                _ => None } };
            for kind in ["through", "blind", "drill", "cbore", "csink", "slant"] {
                let depth = if kind == "through" || kind == "slant" { HoleDepth::Through } else { HoleDepth::Blind(num(1.5 * r)) };
                let tip = if kind == "drill" { HoleTip::Cone(num(118.0)) } else { HoleTip::Flat };
                let direction = if kind == "slant" {
                    let mut t = cross(place.normal, [0.31, 0.77, 0.55]);
                    t = unit(t);
                    let v = unit(std::array::from_fn(|i| -place.normal[i] + 0.35 * t[i]));
                    Vector3(v.map(num))
                } else { Vector3(place.exact.each_ref().map(|v| Number::new(-v.clone()))) };
                let r = if kind == "slant" { r * 0.6 } else { r };
                let at = HolePlacement { id: ElementId::new("h").unwrap(), point: Point3(place.point.map(num)), direction };
                let bound = Rational::from_i64(100_000);
                let t0 = std::time::Instant::now();
                let (result, work) = with_operation_budget(200_000_000, || {
                    let mut dec = Decider::default();
                    let tool = HoleTool::new(&at, num(2.0 * r).value(), &depth, &tip, head(kind).as_ref(), &bound, &mut dec)?;
                    let spent = catallax_numbers::current_operation_work().used;
                    if spent > 100_000 { eprintln!("TOOL {kind} {spent}"); }
                    through_tolerant::through(body, "drilled", &tool, &mut dec)
                });
                let mut row = json!({"id": id, "body": index, "place": k, "face": place.face, "tilted": place.tilted, "kind": kind, "r": r,
                    "point": at.point.0.each_ref().map(|v| v.value().to_f64_nearest()), "dir": at.direction.0.each_ref().map(|v| v.value().to_f64_nearest()),
                    "used": work.used, "s": t0.elapsed().as_secs_f64()});
                match result {
                    Err(e) => { row["code"] = e.code.into(); row["detail"] = Value::from(e.detail.chars().take(300).collect::<String>()); }
                    Ok(drilled) => {
                        row["walls"] = drilled.walls.len().into();
                        row["parts"] = json!(drilled.parts.iter().map(|(k, p)| (k.clone(), p.iter().map(|p| p.name()).collect::<Vec<_>>())).collect::<Vec<_>>());
                        row["faults"] = drilled.body.topology_faults().len().into();
                        row["tolerance"] = drilled.body.tolerances().largest_mm().to_f64_nearest().into();
                        let mut dec = Decider::default();
                        let (written, wrote) = with_operation_budget(2_000_000_000, || catallax_step::numerical::build(&drilled.body, &Default::default(), &mut dec));
                        row["wrote"] = wrote.used.into();
                        match written {
                            Ok(step) => { let name = format!("{out}/{id}-{index}-{k}-{kind}.step"); std::fs::write(&name, step.bytes()).unwrap(); row["step"] = name.into(); }
                            Err(e) => { row["step_code"] = format!("{}: {}", e.code, e.detail).into(); }
                        }
                        let mesh = catallax_mesh::preview::preview_numerical_body(&drilled.body, &Default::default(), &mut dec);
                        match mesh { Ok(_) => {}, Err(e) => { row["mesh_code"] = format!("{}: {}", e.code, e.detail).into(); } }
                    }
                }
                println!("{row}");
            }
        }
    }
}
