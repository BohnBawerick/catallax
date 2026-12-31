//! Parts with spline sides for the application tests, and answers about them
//! that share nothing with the kernel.
#![allow(dead_code)]

use catallax_app::ApplicationBody;
use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

pub type P = [f64; 2];

pub fn line(from: P, to: P) -> Value {
    json!({"type":"line","from":from,"to":to})
}
pub fn arc(center: P, from: P, to: P, clockwise: bool) -> Value {
    json!({"type":"arc","center":center,"from":from,"to":to,"clockwise":clockwise})
}
pub fn spline(c: [P; 4]) -> Value {
    json!({"type":"bezier","from":c[0],"controls":[c[1],c[2]],"to":c[3]})
}
pub fn prism(id: &str, height: f64, outer: &[Value], holes: &[Vec<Value>]) -> [Value; 2] {
    let profile = format!("{id}_profile");
    [
        json!({"id":profile,"op":"profile","plane":"XY","loops":{"outer":outer,"holes":holes}}),
        json!({"id":id,"op":"extrude","profile":profile,"distance":height}),
    ]
}
pub fn part(steps: Vec<Value>, result: &str) -> String {
    json!({"format":"soliddraft-recipe/1","name":"mixed","steps":steps,"result":result}).to_string()
}

/// Every step's allowance in the application.
pub const WORK: u64 = 20_000_000;

/// The application's fixed allowance for writing a file.
pub const EXPORT_WORK: u64 = 100_000_000;

pub fn build(name: &str, source: &str) -> ApplicationBody {
    build_recipe(
        name,
        &catallax_app::soliddraft::convert(source).unwrap().recipe,
    )
}

pub fn build_recipe(name: &str, recipe: &Recipe) -> ApplicationBody {
    let start = std::time::Instant::now();
    let (built, work) = with_operation_budget(WORK, || {
        catallax_app::build(recipe, &Default::default(), &mut Decider::default())
    });
    eprintln!("{name}: built in {:?}, {work:?}", start.elapsed());
    let body = built.unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert!(!body.display.value.triangles.is_empty());
    assert!(body.built.model.check(body.built.result).is_empty());
    body
}

pub fn volume(name: &str, body: &ApplicationBody) -> f64 {
    let start = std::time::Instant::now();
    let (mass, work) = with_operation_budget(WORK, || {
        body.mass_properties(&Default::default(), &mut Decider::default())
    });
    eprintln!("{name}: measured in {:?}, {work:?}", start.elapsed());
    let mass = mass.unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert!(mass.marks.is_empty());
    let volume = &mass.value.volume;
    assert!(volume.width() < Rational::parse("1e-4").unwrap());
    volume.lo.to_f64_nearest()
}

pub fn export(name: &str, body: &ApplicationBody) {
    export_fitted(name, body);
    exchange(name, body, true);
}

/// As [`export`] for STEP alone. IGES has no form yet for an edge that a cut
/// keeps as the meeting of two surfaces.
pub fn export_step(name: &str, body: &ApplicationBody) {
    export_fitted(name, body);
    exchange(name, body, false);
}

fn export_fitted(name: &str, body: &ApplicationBody) {
    let start = std::time::Instant::now();
    let tolerance = Rational::parse("1e-4").unwrap();
    let (written, work) = with_operation_budget(WORK, || {
        let mut dec = Decider::default();
        let (definition, trims) =
            catallax_features::numerical_embedding::definition_from_exact_model(
                &body.built.model,
                body.built.result,
                name.into(),
                &tolerance,
                &mut dec,
            )?;
        let embedded = catallax_topology::numerical::build_with_native_trims(
            definition,
            trims,
            catallax_topology::numerical::NumericalOptions {
                tolerance_mm: tolerance.clone(),
                vertex_tolerance_mm: None,
            },
            &mut dec,
        )?;
        // Building checks the written file by itself.
        let step = write_fitted(&embedded, None, &mut dec)?;
        Ok::<_, catallax_numbers::Refusal>(step.bytes.len())
    });
    eprintln!("{name}: exported in {:?}, {work:?}", start.elapsed());
    assert!(written.unwrap_or_else(|error| panic!("{name}: {error:?}")) > 0);
}

/// Writes the body to STEP, and to IGES when asked, and reads each file back. Each writer
/// states a proven bound within its own default of a tenth of a nanometre. A
/// folder in `CATALLAX_EXCHANGE_OUT` keeps the files for another reader, with
/// the volume and the counts it should find.
pub fn exchange(name: &str, built: &ApplicationBody, iges: bool) {
    let (model, id) = (&built.built.model, built.built.result);
    let faces = model.faces_of_body(id).len();
    let tolerance = Rational::parse("1e-7").unwrap();
    let mut files = Vec::new();
    let mut written = 0;
    let start = std::time::Instant::now();
    let ((), work) = with_operation_budget(EXPORT_WORK, || {
        let mut bytes = Vec::new();
        let options = catallax_step::StepOptions {
            seams: catallax_step::Seams::Required,
            ..Default::default()
        };
        let dec = &mut Decider::default();
        let report = catallax_step::write_step(model, &[id], &options, dec, &mut bytes)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(report.marks.is_empty(), "{name}: {:?}", report.marks);
        assert!(report.value.max_deviation <= tolerance);
        eprintln!(
            "{name}: within {} mm",
            report.value.max_deviation.to_f64_nearest()
        );
        // A round face across its cylinder's own seam is written in two.
        written = report.value.faces;
        assert!(written >= faces, "{name}");
        files.push(("step", bytes));
    });
    eprintln!("{name}: STEP in {:?}, {work:?}", start.elapsed());
    if iges {
        let start = std::time::Instant::now();
        let ((), work) = with_operation_budget(WORK, || {
            let mut bytes = Vec::new();
            let dec = &mut Decider::default();
            let report =
                catallax_iges::write_iges(model, &[id], &Default::default(), dec, &mut bytes)
                    .unwrap_or_else(|error| panic!("{name}: {error:?}"));
            assert!(report.max_deviation.unwrap() <= tolerance);
            assert_eq!(report.faces, faces, "{name}");
            files.push(("igs", bytes));
        });
        eprintln!("{name}: IGES in {:?}, {work:?}", start.elapsed());
    }
    for (kind, bytes) in &files {
        eprintln!("{name}: {} bytes of {kind}", bytes.len());
    }
    if let Some(folder) = std::env::var_os("CATALLAX_EXCHANGE_OUT") {
        let folder = std::path::Path::new(&folder);
        let stem = name.replace(' ', "-").replace(',', "");
        for (kind, bytes) in &files {
            std::fs::write(folder.join(format!("{stem}.{kind}")), bytes).unwrap();
        }
        let expected = json!({"volume": volume(name, built), "faces": faces,
            "step_faces": written, "solids": model.body(id).lumps.len()});
        std::fs::write(folder.join(format!("{stem}.json")), expected.to_string()).unwrap();
    }
    let sha = catallax_import::sha256_hex;
    let (opened, work) = with_operation_budget(WORK, || {
        catallax_import::tolerant::opened::open_step(
            &files[0].1,
            &sha(&files[0].1),
            &catallax_recipe::StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let opened = opened.unwrap_or_else(|error| panic!("{name}: {error:?}"));
    let lumps = &model.body(id).lumps;
    assert_eq!(opened.bodies().len(), lumps.len(), "{name}");
    let mut reopened = 0;
    for index in 0..opened.bodies().len() {
        use catallax_import::tolerant::opened::{BodyView, Tier};
        let outcome = &opened.bodies()[index];
        eprintln!("{name}: reopened as {:?}, {work:?}", outcome.tier());
        assert_ne!(outcome.tier(), Tier::SurfaceBody, "{name}");
        assert!(
            outcome.refusal().is_none(),
            "{name}: {:?}",
            outcome.refusal()
        );
        reopened += match opened.body(index).unwrap() {
            BodyView::Certified { model, body } => model.faces_of_body(body).len(),
            BodyView::Numerical(body) => body.counts().faces,
            BodyView::Tolerant { import, body } => import.bodies()[body].counts().faces,
            BodyView::Surfaces { .. } => panic!("{name}: no solid"),
        };
    }
    assert!(
        (faces..=written).contains(&reopened),
        "{name}: {reopened} faces"
    );
    let expected = volume(name, built);
    let read = catallax_import::read_step(&files[0].1).unwrap();
    close(name, read_volume(&read), expected, 1e-7 * expected);
    // The reader has no hollow IGES solids yet.
    if !iges || lumps.iter().any(|lump| model.lump(*lump).shells.len() > 1) {
        return;
    }
    let read = catallax_import::read_iges(&files[1].1);
    let read = read.unwrap_or_else(|error| panic!("{name}: {error:?}"));
    assert_eq!(read.solids.len(), lumps.len(), "{name}");
    let count: usize = read.solids.iter().map(|solid| solid.faces.len()).sum();
    assert_eq!(count, faces, "{name}");
    close(name, read_volume(&read), expected, 1e-7 * expected);
}

type V = [f64; 3];
fn dot(a: V, b: V) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: V, b: V) -> V {
    [0, 1, 2].map(|i| a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3])
}
fn unit(a: &[Rational; 3]) -> V {
    let a = a.each_ref().map(Rational::to_f64_nearest);
    a.map(|value| value / dot(a, a).sqrt())
}

/// The volume of a prism's faces as a file gives them: over the caps, the
/// height times the area its edges sweep. The walls along the axis add nothing.
fn read_volume(file: &catallax_import::StepFile) -> f64 {
    use catallax_import::{Curve, Surface};
    let faces: Vec<_> = file.solids.iter().flat_map(|solid| &solid.faces).collect();
    let axes = |face: &&catallax_import::Face| match &face.surface {
        Surface::Plane(place) => (Some(unit(&place.axis)), None),
        Surface::Cylinder(place, _) => (None, Some(unit(&place.axis))),
        _ => (None, None),
    };
    let along = |a: V, b: V| (dot(a, b).abs() - 1.0).abs() < 1e-9;
    let fits = |axis: V| {
        faces.iter().map(axes).all(|(plane, round)| {
            plane.is_none_or(|n| along(n, axis) || dot(n, axis).abs() < 1e-9)
                && round.is_none_or(|n| along(n, axis))
        })
    };
    let axis = faces
        .iter()
        .filter_map(|face| axes(face).0)
        .find(|n| fits(*n));
    let axis = axis.expect("a prism has a cap");
    let from = faces[0].loops[0].edges[0].start.point.clone();
    let place = |p: &[Rational; 3]| [0, 1, 2].map(|i| (&p[i] - &from[i]).to_f64_nearest());
    let swept = |edge: &catallax_import::OrientedEdge| -> V {
        let (a, b) = (place(&edge.start.point), place(&edge.end.point));
        let way = if edge.curve_same_sense { 1.0 } else { -1.0 };
        let sum = match &edge.curve {
            Curve::Line(..) => cross(a, b),
            Curve::Circle(circle, radius) => {
                let (centre, normal) = (place(&circle.origin), unit(&circle.axis));
                let [p, r] = [a, b].map(|end| [0, 1, 2].map(|i| end[i] - centre[i]));
                let turn = if edge.start.name == edge.end.name {
                    2.0 * PI
                } else {
                    (way * dot(cross(p, r), normal))
                        .atan2(dot(p, r))
                        .rem_euclid(2.0 * PI)
                };
                let radius = radius.to_f64_nearest();
                let chord = cross(centre, [0, 1, 2].map(|i| b[i] - a[i]));
                [0, 1, 2].map(|i| chord[i] + way * radius * radius * turn * normal[i])
            }
            Curve::BSpline(spline) => {
                let row: Vec<V> = spline.geometry.controls().iter().map(place).collect();
                assert_eq!(row.len(), spline.geometry.degree() + 1, "one span");
                let at = |t: f64| {
                    let mut row = row.clone();
                    let mut slope = [0.0; 3];
                    while row.len() > 1 {
                        if row.len() == 2 {
                            let degree = spline.geometry.degree() as f64;
                            slope = [0, 1, 2].map(|i| degree * (row[1][i] - row[0][i]));
                        }
                        row = row
                            .windows(2)
                            .map(|p| [0, 1, 2].map(|i| p[0][i] * (1.0 - t) + p[1][i] * t))
                            .collect();
                    }
                    cross(row[0], slope)
                };
                const N: usize = 256;
                let mut sum = [0.0; 3];
                for i in 0..=N {
                    let weight = match i {
                        0 | N => 1.0,
                        i if i % 2 == 1 => 4.0,
                        _ => 2.0,
                    } / (3 * N) as f64;
                    let part = at(i as f64 / N as f64);
                    sum = [0, 1, 2].map(|k| sum[k] + way * weight * part[k]);
                }
                sum
            }
            other => panic!("no such edge here: {other:?}"),
        };
        sum.map(|value| if edge.forward { value } else { -value })
    };
    let caps = faces
        .iter()
        .filter(|face| axes(face).0.is_some_and(|n| along(n, axis)));
    caps.map(|face| {
        let height = dot(place(&face.loops[0].edges[0].start.point), axis);
        let twice: f64 = face
            .loops
            .iter()
            .map(|bound| {
                let sum: f64 = bound.edges.iter().map(|edge| dot(swept(edge), axis)).sum();
                if bound.orientation { sum } else { -sum }
            })
            .sum();
        height * twice / 2.0
    })
    .sum()
}

pub fn close(name: &str, actual: f64, expected: f64, tolerance: f64) {
    eprintln!("{name}: {actual} against {expected}");
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name}: {actual} against {expected}"
    );
}

/// A segment's point and derivative at `t` of its way.
pub fn place(segment: &Value, t: f64) -> (P, P) {
    let p = |v: &Value| [v[0].as_f64().unwrap(), v[1].as_f64().unwrap()];
    let (from, to) = (p(&segment["from"]), p(&segment["to"]));
    match segment["type"].as_str().unwrap() {
        "line" => {
            let d = [to[0] - from[0], to[1] - from[1]];
            ([from[0] + t * d[0], from[1] + t * d[1]], d)
        }
        "arc" => {
            let c = p(&segment["center"]);
            let a = (from[1] - c[1]).atan2(from[0] - c[0]);
            let b = (to[1] - c[1]).atan2(to[0] - c[0]);
            let r = (from[0] - c[0]).hypot(from[1] - c[1]);
            let turn = if segment["clockwise"].as_bool().unwrap() {
                -(a - b).rem_euclid(2.0 * PI)
            } else {
                (b - a).rem_euclid(2.0 * PI)
            };
            let (sin, cos) = (a + t * turn).sin_cos();
            (
                [c[0] + r * cos, c[1] + r * sin],
                [-r * sin * turn, r * cos * turn],
            )
        }
        _ => {
            let c = [
                from,
                p(&segment["controls"][0]),
                p(&segment["controls"][1]),
                to,
            ];
            let s = 1.0 - t;
            (
                [0, 1].map(|i| {
                    s * s * s * c[0][i]
                        + 3.0 * s * s * t * c[1][i]
                        + 3.0 * s * t * t * c[2][i]
                        + t * t * t * c[3][i]
                }),
                [0, 1].map(|i| {
                    3.0 * (s * s * (c[1][i] - c[0][i])
                        + 2.0 * s * t * (c[2][i] - c[1][i])
                        + t * t * (c[3][i] - c[2][i]))
                }),
            )
        }
    }
}

/// Twice the area a segment sweeps about the origin, by Simpson's rule on the
/// segment's own parametrisation. It shares nothing with the kernel.
pub fn twice_area(segment: &Value) -> f64 {
    const N: usize = 256;
    (0..=N)
        .map(|i| {
            let (q, d) = place(segment, i as f64 / N as f64);
            let weight = if i == 0 || i == N {
                1.0
            } else if i % 2 == 1 {
                4.0
            } else {
                2.0
            };
            weight * (q[0] * d[1] - q[1] * d[0])
        })
        .sum::<f64>()
        / (3 * N) as f64
}
pub fn area(outline: &[Value]) -> f64 {
    outline.iter().map(twice_area).sum::<f64>().abs() / 2.0
}

pub fn turned(p: P, angle: f64) -> P {
    let (sin, cos) = angle.sin_cos();
    [p[0] * cos - p[1] * sin, p[0] * sin + p[1] * cos]
}

/// A cubic through a curve's two end points and end derivatives.
pub fn hermite(curve: &dyn Fn(f64) -> P, from: f64, to: f64) -> [P; 4] {
    let h = 1e-5 * (to - from);
    let slope = |t: f64| {
        let (a, b) = (curve(t - h), curve(t + h));
        [0, 1].map(|i| (b[i] - a[i]) / (2.0 * h) * (to - from) / 3.0)
    };
    let (a, b, da, db) = (curve(from), curve(to), slope(from), slope(to));
    [
        a,
        [0, 1].map(|i| a[i] + da[i]),
        [0, 1].map(|i| b[i] - db[i]),
        b,
    ]
}

/// A spur gear cut by the ISO 53 profile A rack: 20 degrees, tip 1.0, root 1.25
/// and root radius 0.38 of the module. Spline spans follow the root curve and
/// the involute; arcs close the root and the tip. `thin` is taken off each tooth
/// at the pitch circle.
pub fn gear(module: f64, teeth: usize, thin: f64) -> Vec<Value> {
    let (pressure, r) = (PI / 9.0, module * teeth as f64 / 2.0);
    let (rho, half) = (0.38 * module, PI / teeth as f64);
    let depth = 1.25 * module - rho;
    let corner = PI * module / 4.0 + thin / 2.0 - depth * pressure.tan() - rho / pressure.cos();
    let (base, tip) = (r * pressure.cos(), r + module);
    let involute = |a: f64| a.tan() - a;
    // The rack corner's envelope, by the corner's distance past the pitch point.
    let root = move |u: f64| -> P {
        let d = u.hypot(depth);
        turned(
            [u + rho * u / d, r - depth - rho * depth / d],
            (u - corner) / r,
        )
    };
    // The involute, by the length its string has unrolled over the base radius.
    let flank = move |roll: f64| -> P {
        let radius = base * roll.hypot(1.0);
        let angle = half / 2.0 + thin / 2.0 / r + roll - roll.atan() - involute(pressure);
        [radius * angle.sin(), radius * angle.cos()]
    };
    let unrolled = |radius: f64| ((radius / base).powi(2) - 1.0).max(0.0).sqrt();
    let end = depth / pressure.tan();
    let start = unrolled(root(end)[0].hypot(root(end)[1]));
    let mut right = Vec::new();
    for (curve, from, to, count) in [
        (&root as &dyn Fn(f64) -> P, 0.0, end, 4),
        (&flank, start, unrolled(tip), 3),
    ] {
        for i in 0..count {
            let at = |i: usize| from + (to - from) * i as f64 / count as f64;
            right.push(hermite(curve, at(i), at(i + 1)));
        }
    }
    let last = right.len() - 1;
    right[4][0] = right[3][3];
    let mirror = |p: P| [-p[0], p[1]];
    let mut outline = Vec::new();
    // Clockwise, a tooth space at a time.
    for tooth in 0..teeth {
        let turn = -2.0 * half * tooth as f64;
        let place = |p: P| turned(p, turn);
        for span in right.iter().rev() {
            outline.push(spline([3, 2, 1, 0].map(|i| place(mirror(span[i])))));
        }
        outline.push(arc(
            [0.0; 2],
            place(mirror(right[0][0])),
            place(right[0][0]),
            true,
        ));
        for span in &right {
            outline.push(spline(span.map(place)));
        }
        let next = turned(mirror(right[last][3]), turn - 2.0 * half);
        outline.push(arc([0.0; 2], place(right[last][3]), next, true));
    }
    outline
}

/// A 12 mm bore cut through a part 20 thick or less.
pub fn bore(target: &str) -> [Value; 3] {
    [
        json!({"id":"bore_profile","op":"profile","plane":"XY","circle":{"center":[0,0],"radius":6}}),
        json!({"id":"bore","op":"extrude","profile":"bore_profile","distance":20}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":target,"tool":"bore"}),
    ]
}

/// A seeded generator, so that a failing outline can be built again.
pub struct Draw(pub u64);
impl Draw {
    pub fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        low + (high - low) * (self.0 >> 40) as f64 / (1_u64 << 24) as f64
    }

    /// A closed outline round the origin whose sides are lines, arcs and
    /// splines in a random order, each kind at least once.
    pub fn outline(&mut self, low: f64, high: f64) -> Vec<Value> {
        let count = 5 + self.between(0.0, 4.0) as usize;
        let turn = self.between(0.0, 2.0 * PI);
        let corners: Vec<P> = (0..count)
            .map(|i| {
                let angle = turn + 2.0 * PI * (i as f64 + self.between(-0.15, 0.15)) / count as f64;
                let radius = self.between(low, high);
                [radius * angle.cos(), radius * angle.sin()]
            })
            .collect();
        (0..count)
            .map(|i| {
                let (a, b) = (corners[i], corners[(i + 1) % count]);
                let d = [b[0] - a[0], b[1] - a[1]];
                let at = |along: f64, out: f64| {
                    [
                        a[0] + along * d[0] + out * d[1],
                        a[1] + along * d[1] - out * d[0],
                    ]
                };
                let kind = if i < 3 {
                    i
                } else {
                    self.between(0.0, 3.0) as usize
                };
                match kind {
                    0 => line(a, b),
                    1 => {
                        // The centre's distance from the chord sets the bulge.
                        let out = self.between(1.2, 4.0)
                            * if self.between(0.0, 1.0) < 0.5 {
                                -1.0
                            } else {
                                1.0
                            };
                        arc(at(0.5, out), a, b, out > 0.0)
                    }
                    _ => {
                        let (from, to) = (self.between(-0.2, 0.2), self.between(-0.2, 0.2));
                        spline([a, at(0.3, from), at(0.7, to), b])
                    }
                }
            })
            .collect()
    }
}
