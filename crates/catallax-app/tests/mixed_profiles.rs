//! Profiles that mix lines, arcs and spline spans, through the application entry.

use catallax_app::ApplicationBody;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

type P = [f64; 2];

fn line(from: P, to: P) -> Value {
    json!({"type":"line","from":from,"to":to})
}
fn arc(center: P, from: P, to: P, clockwise: bool) -> Value {
    json!({"type":"arc","center":center,"from":from,"to":to,"clockwise":clockwise})
}
fn spline(c: [P; 4]) -> Value {
    json!({"type":"bezier","from":c[0],"controls":[c[1],c[2]],"to":c[3]})
}
fn prism(id: &str, height: f64, outer: &[Value], holes: &[Vec<Value>]) -> [Value; 2] {
    let profile = format!("{id}_profile");
    [
        json!({"id":profile,"op":"profile","plane":"XY","loops":{"outer":outer,"holes":holes}}),
        json!({"id":id,"op":"extrude","profile":profile,"distance":height}),
    ]
}
fn part(steps: Vec<Value>, result: &str) -> String {
    json!({"format":"soliddraft-recipe/1","name":"mixed","steps":steps,"result":result}).to_string()
}

/// Every step's allowance in the application.
const WORK: u64 = 20_000_000;

/// The application's fixed allowance for writing a file.
const EXPORT_WORK: u64 = 100_000_000;

fn build(name: &str, source: &str) -> ApplicationBody {
    build_recipe(
        name,
        &catallax_app::soliddraft::convert(source).unwrap().recipe,
    )
}

fn build_recipe(name: &str, recipe: &Recipe) -> ApplicationBody {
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

fn volume(name: &str, body: &ApplicationBody) -> f64 {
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

fn export(name: &str, body: &ApplicationBody) {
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
        let step = catallax_step::numerical::build(&embedded, &Default::default(), &mut dec)?;
        Ok::<_, catallax_numbers::Refusal>(step.bytes().len())
    });
    eprintln!("{name}: exported in {:?}, {work:?}", start.elapsed());
    assert!(written.unwrap_or_else(|error| panic!("{name}: {error:?}")) > 0);
    exchange(name, body);
}

/// Writes the body to STEP and to IGES and reads both files back. Each writer
/// states a proven bound within its own default of a tenth of a nanometre. A
/// folder in `CATALLAX_EXCHANGE_OUT` keeps the files for another reader, with
/// the volume and the counts it should find.
fn exchange(name: &str, built: &ApplicationBody) {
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
    let start = std::time::Instant::now();
    let ((), work) = with_operation_budget(WORK, || {
        let mut bytes = Vec::new();
        let dec = &mut Decider::default();
        let report = catallax_iges::write_iges(model, &[id], &Default::default(), dec, &mut bytes)
            .unwrap_or_else(|error| panic!("{name}: {error:?}"));
        assert!(report.max_deviation <= tolerance);
        assert_eq!(report.faces, faces, "{name}");
        files.push(("igs", bytes));
    });
    eprintln!("{name}: IGES in {:?}, {work:?}", start.elapsed());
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
    if lumps.iter().any(|lump| model.lump(*lump).shells.len() > 1) {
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

fn close(name: &str, actual: f64, expected: f64, tolerance: f64) {
    eprintln!("{name}: {actual} against {expected}");
    assert!(
        (actual - expected).abs() <= tolerance,
        "{name}: {actual} against {expected}"
    );
}

/// Twice the area a segment sweeps about the origin, by Simpson's rule on the
/// segment's own parametrisation. It shares nothing with the kernel.
fn twice_area(segment: &Value) -> f64 {
    let p = |v: &Value| [v[0].as_f64().unwrap(), v[1].as_f64().unwrap()];
    let (from, to) = (p(&segment["from"]), p(&segment["to"]));
    let at = |t: f64| -> (P, P) {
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
    };
    const N: usize = 256;
    (0..=N)
        .map(|i| {
            let (q, d) = at(i as f64 / N as f64);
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
fn area(outline: &[Value]) -> f64 {
    outline.iter().map(twice_area).sum::<f64>().abs() / 2.0
}

fn turned(p: P, angle: f64) -> P {
    let (sin, cos) = angle.sin_cos();
    [p[0] * cos - p[1] * sin, p[0] * sin + p[1] * cos]
}

/// A cubic through a curve's two end points and end derivatives.
fn hermite(curve: &dyn Fn(f64) -> P, from: f64, to: f64) -> [P; 4] {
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
fn gear(module: f64, teeth: usize, thin: f64) -> Vec<Value> {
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

#[test]
fn one_arc_one_spline_and_one_line_make_a_part() {
    let outline = [
        line([0.0, 0.0], [30.0, 0.0]),
        arc([30.0, 10.0], [30.0, 0.0], [30.0, 20.0], false),
        spline([[30.0, 20.0], [20.0, 20.0], [5.0, 12.0], [0.0, 0.0]]),
    ];
    let body = build(
        "three",
        &part(prism("three", 5.0, &outline, &[]).to_vec(), "three"),
    );
    close("three", volume("three", &body), 5.0 * area(&outline), 1e-6);
    export("three", &body);
}

#[test]
fn a_round_hole_between_two_splines_is_cut_and_exported() {
    // Both ends of both splines are in line with the middle of the hole.
    let outline = [
        spline([[20.0, 0.0], [8.0, 18.0], [-8.0, 18.0], [-20.0, 0.0]]),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 5.0, &outline, &[]).to_vec();
    steps.extend(bore("eye"));
    let body = build("eye", &part(steps, "cut"));
    close(
        "eye",
        volume("eye", &body),
        5.0 * (area(&outline) - 36.0 * PI),
        1e-6,
    );
    export("eye", &body);
}

/// The area of an outline of splines between two upright lines, from its many
/// short chords.
fn strip(outline: &[Value], [low, high]: [f64; 2]) -> f64 {
    const N: usize = 8192;
    let mut total = 0.0;
    for segment in outline {
        let p = |v: &Value| [v[0].as_f64().unwrap(), v[1].as_f64().unwrap()];
        let c = [
            p(&segment["from"]),
            p(&segment["controls"][0]),
            p(&segment["controls"][1]),
            p(&segment["to"]),
        ];
        let at = |i: usize| -> P {
            let t = i as f64 / N as f64;
            let s = 1.0 - t;
            let weights = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
            [0, 1].map(|axis| (0..4).map(|k| weights[k] * c[k][axis]).sum())
        };
        for i in 0..N {
            let (a, b) = (at(i), at(i + 1));
            let height = |x: f64| a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
            let (from, to) = (a[0].clamp(low, high), b[0].clamp(low, high));
            if (to - from).abs() > 0.0 {
                total += (to - from) * (height(from) + height(to)) / 2.0;
            }
        }
    }
    total.abs()
}

#[test]
fn a_slot_across_two_spline_walls_is_cut_and_exported() {
    // The slot goes halfway down, so each wall keeps its lower half whole and
    // loses the middle of its upper half.
    let outline = [
        spline([[20.0, 0.0], [8.0, 18.0], [-9.0, 15.0], [-20.0, 0.0]]),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 6.0, &outline, &[]).to_vec();
    steps.extend([
        json!({"id":"slot_profile","op":"profile","plane":{"base":"XY","origin":[0,0,3]},
            "rectangle":{"center":[1,0],"width":8,"height":60}}),
        json!({"id":"slot","op":"extrude","profile":"slot_profile","distance":5}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"slot"}),
    ]);
    let body = build("slot", &part(steps, "cut"));
    let expected = 6.0 * area(&outline) - 3.0 * strip(&outline, [-3.0, 5.0]);
    close("slot", volume("slot", &body), expected, 1e-4);
    export("slot", &body);
}

#[test]
fn a_round_hole_that_breaks_through_a_spline_wall_is_cut_and_exported() {
    let (bow, radius, centre) = (
        [[20.0, 0.0], [8.0, 18.0], [-9.0, 15.0], [-20.0, 0.0]],
        4.0_f64,
        11.0,
    );
    let outline = [
        spline(bow),
        spline([[-20.0, 0.0], [-8.0, -18.0], [8.0, -18.0], [20.0, 0.0]]),
    ];
    let mut steps = prism("eye", 5.0, &outline, &[]).to_vec();
    steps.extend([
        json!({"id":"hole_profile","op":"profile","plane":"XY",
            "circle":{"center":[0,centre],"radius":radius}}),
        json!({"id":"hole","op":"extrude","profile":"hole_profile","distance":5}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"hole"}),
    ]);
    let body = build("notch", &part(steps, "cut"));
    // What the circle takes away, in upright strips under the bow.
    const N: usize = 1 << 17;
    let at = |i: usize| -> P {
        let t = i as f64 / N as f64;
        let s = 1.0 - t;
        let weights = [s * s * s, 3.0 * s * s * t, 3.0 * s * t * t, t * t * t];
        [0, 1].map(|axis| (0..4).map(|k| weights[k] * bow[k][axis]).sum())
    };
    let taken: f64 = (0..N)
        .map(|i| {
            let (a, b) = (at(i), at(i + 1));
            let half = (radius * radius - (a[0] + b[0]).powi(2) / 4.0)
                .max(0.0)
                .sqrt();
            let top = ((a[1] + b[1]) / 2.0).clamp(centre - half, centre + half);
            (a[0] - b[0]) * (top - (centre - half))
        })
        .sum();
    close(
        "notch",
        volume("notch", &body),
        5.0 * (area(&outline) - taken),
        1e-4,
    );
    export("notch", &body);
}

/// The area a disc shares with an outline: over every short chord, the wedge
/// from the disc's centre, which is a triangle inside the disc and a sector
/// outside it.
fn shared(outline: &[Value], centre: P, radius: f64) -> f64 {
    let points: Vec<P> = outline
        .iter()
        .flat_map(|side| {
            let control = |value: &Value| [0, 1].map(|axis| value[axis].as_f64().unwrap());
            let mut row = vec![control(&side["from"])];
            row.extend(
                side["controls"]
                    .as_array()
                    .into_iter()
                    .flatten()
                    .map(control),
            );
            row.push(control(&side["to"]));
            let count = if row.len() == 2 { 1 } else { 1 << 16 };
            (0..count).map(move |i| {
                let t = f64::from(i) / f64::from(count);
                let mut row = row.clone();
                while row.len() > 1 {
                    row = row
                        .windows(2)
                        .map(|p| [0, 1].map(|axis| p[0][axis] * (1.0 - t) + p[1][axis] * t))
                        .collect();
                }
                [row[0][0] - centre[0], row[0][1] - centre[1]]
            })
        })
        .collect();
    let cross = |a: P, b: P| a[0] * b[1] - a[1] * b[0];
    let dot = |a: P, b: P| a[0] * b[0] + a[1] * b[1];
    (0..points.len())
        .map(|i| {
            let (a, b) = (points[i], points[(i + 1) % points.len()]);
            let along = [b[0] - a[0], b[1] - a[1]];
            let (length, half) = (dot(along, along), -dot(a, along));
            let reach = half * half - length * (dot(a, a) - radius * radius);
            let sector = |a: P, b: P| radius * radius * cross(a, b).atan2(dot(a, b));
            if reach <= 0.0 {
                return sector(a, b);
            }
            let [enter, leave] =
                [-1.0, 1.0].map(|way| ((half + way * reach.sqrt()) / length).clamp(0.0, 1.0));
            let at = |t: f64| [a[0] + along[0] * t, a[1] + along[1] * t];
            sector(a, at(enter)) + cross(at(enter), at(leave)) + sector(at(leave), b)
        })
        .sum::<f64>()
        .abs()
        / 2.0
}

/// A round hole, a round boss and a round piece kept, on walls of either
/// degree. Where the part and the circle mirror one another, the crossings are
/// pairs of roots of one polynomial, or of two that mirror one another.
#[test]
fn round_cuts_through_spline_walls_are_right_on_and_off_a_mirror_line() {
    let wall = |from: P, controls: &[P], to: P| json!({"type":"bezier","from":from,"controls":controls,"to":to});
    let boxed = |top: &[P], bottom: &[P]| {
        let low = if bottom.is_empty() {
            line([-10.0, -6.0], [10.0, -6.0])
        } else {
            wall([-10.0, -6.0], bottom, [10.0, -6.0])
        };
        vec![
            low,
            line([10.0, -6.0], [10.0, 6.0]),
            wall([10.0, 6.0], top, [-10.0, 6.0]),
            line([-10.0, 6.0], [-10.0, -6.0]),
        ]
    };
    let halves = vec![
        line([-10.0, -6.0], [10.0, -6.0]),
        line([10.0, -6.0], [10.0, 6.0]),
        wall([10.0, 6.0], &[[7.0, 9.0], [4.0, 8.0]], [0.0, 8.0]),
        wall([0.0, 8.0], &[[-4.0, 8.0], [-7.0, 9.0]], [-10.0, 6.0]),
        line([-10.0, 6.0], [-10.0, -6.0]),
    ];
    let (leaning, even) = ([[1.0, 9.0]], [[0.0, 9.0]]);
    let cubic = [[4.0, 9.0], [-4.0, 9.0]];
    let (up, down) = ([[8.0, 14.0], [-8.0, 14.0]], [[-8.0, -14.0], [8.0, -14.0]]);
    for (name, outline, centre, radius, kinds) in [
        ("quadratic", boxed(&leaning, &[]), [0.0, 7.0], 2.0, 3),
        ("even quadratic", boxed(&even, &[]), [0.0, 7.0], 2.0, 1),
        ("even quadratic, off", boxed(&even, &[]), [0.5, 7.0], 2.0, 1),
        (
            "two quadratics",
            boxed(&leaning, &[[1.0, -9.0]]),
            [0.0, 0.0],
            7.5,
            1,
        ),
        ("cubic", boxed(&cubic, &[]), [0.0, 8.0], 2.0, 3),
        ("cubic, off", boxed(&cubic, &[]), [0.5, 8.0], 2.0, 1),
        ("two cubics", boxed(&up, &down), [0.0, 0.0], 11.0, 1),
        ("two cubics, off", boxed(&up, &down), [0.5, 0.0], 11.0, 1),
        ("two halves", halves, [0.0, 8.0], 2.0, 1),
    ] {
        // A disc wide enough shares the whole outline.
        let (whole, common) = (
            shared(&outline, centre, 1e3),
            shared(&outline, centre, radius),
        );
        let round = PI * radius * radius;
        for (kind, expected) in [
            ("subtract", 5.0 * (whole - common)),
            ("union", 5.0 * (whole - common) + 8.0 * round),
            ("intersect", 5.0 * common),
        ]
        .into_iter()
        .take(kinds)
        {
            let name = format!("{name}, {kind}");
            let mut steps = prism("block", 5.0, &outline, &[]).to_vec();
            steps.extend([
                json!({"id":"round_profile","op":"profile","plane":{"base":"XY","origin":[0,0,-1]},
                    "circle":{"center":centre,"radius":radius}}),
                json!({"id":"round","op":"extrude","profile":"round_profile","distance":8}),
                json!({"id":"cut","op":"boolean","kind":kind,"target":"block","tool":"round"}),
            ]);
            let body = build(&name, &part(steps, "cut"));
            close(&name, volume(&name, &body), expected, 1e-4);
            if radius < 3.0 && kind != "union" {
                export(&name, &body);
            }
        }
    }
}

/// A round cut whose circle crosses a flat face at plain points.
#[test]
fn a_round_cut_that_ends_at_plain_points_is_measured() {
    let outline = [
        line([0.0, 0.0], [20.0, 0.0]),
        line([20.0, 0.0], [20.0, 20.0]),
        line([20.0, 20.0], [0.0, 20.0]),
        line([0.0, 20.0], [0.0, 0.0]),
    ];
    let common = 25.0 * (PI - 0.6_f64.acos()) + 12.0;
    for (kind, expected) in [
        ("subtract", 10.0 * (400.0 - common)),
        ("intersect", 10.0 * common),
    ] {
        let mut steps = prism("block", 10.0, &outline, &[]).to_vec();
        steps.extend([
            json!({"id":"round_profile","op":"profile","plane":"XY","circle":{"center":[3,10],"radius":5}}),
            json!({"id":"round","op":"extrude","profile":"round_profile","distance":10}),
            json!({"id":"cut","op":"boolean","kind":kind,"target":"block","tool":"round"}),
        ]);
        let body = build(kind, &part(steps, "cut"));
        close(kind, volume(kind, &body), expected, 1e-8);
    }
}

#[test]
fn a_spline_that_doubles_back_is_an_ordinary_side() {
    // The first span leaves and returns past its own ends; the hole is one
    // span that closes on itself.
    let outline = [
        spline([[10.0, 0.0], [45.0, 40.0], [-45.0, 40.0], [-10.0, 0.0]]),
        arc([0.0, 0.0], [-10.0, 0.0], [10.0, 0.0], false),
    ];
    let drop = vec![spline([
        [0.0, 12.0],
        [12.0, 24.0],
        [-12.0, 24.0],
        [0.0, 12.0],
    ])];
    let mut steps = prism("bulb", 5.0, &outline, std::slice::from_ref(&drop)).to_vec();
    steps.extend(bore("bulb"));
    let body = build("bulb", &part(steps, "cut"));
    close(
        "bulb",
        volume("bulb", &body),
        5.0 * (area(&outline) - area(&drop) - 36.0 * PI),
        1e-5,
    );
    export("bulb", &body);
}

/// A 12 mm bore cut through a part 20 thick or less.
fn bore(target: &str) -> [Value; 3] {
    [
        json!({"id":"bore_profile","op":"profile","plane":"XY","circle":{"center":[0,0],"radius":6}}),
        json!({"id":"bore","op":"extrude","profile":"bore_profile","distance":20}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":target,"tool":"bore"}),
    ]
}

fn gear_case(teeth: usize, expected: f64) {
    let name = format!("gear {teeth}");
    let outline = gear(2.0, teeth, 0.05);
    let mut steps = prism("gear", 20.0, &outline, &[]).to_vec();
    let body = build(&name, &part(steps.clone(), "gear"));
    let whole = 20.0 * area(&outline);
    close(&name, volume(&name, &body), whole, 1e-4);
    export(&name, &body);
    steps.extend(bore("gear"));
    let bored = build(&format!("{name} bored"), &part(steps, "cut"));
    let measured = volume(&name, &bored);
    close(&name, measured, whole - 720.0 * PI, 1e-4);
    // The true profile's volume, integrated from its formulas outside this test.
    close("true gear", measured, expected, 2e-5 * expected);
    export(&format!("{name} bored"), &bored);
}

#[test]
fn a_twenty_tooth_gear_is_an_ordinary_part() {
    gear_case(20, 22_393.116);
}

#[test]
fn a_forty_tooth_gear_is_an_ordinary_part() {
    gear_case(40, 97_434.419);
}

/// The two ends of the range of gears a user may ask for.
#[test]
fn gears_of_seventeen_and_a_hundred_teeth_are_ordinary_parts() {
    gear_case(17, 15_473.330);
    gear_case(100, 624_167.621);
}

/// A keyed bore and six round holes in the web, as one drawing.
#[test]
fn a_gear_with_a_keyway_and_web_holes_is_exchanged() {
    let outline = gear(2.0, 48, 0.05);
    let mut holes = vec![cam().1];
    for i in 0..6 {
        let centre = turned([28.0, 0.0], PI / 3.0 * f64::from(i));
        let [left, right] = [-7.0, 7.0].map(|x| [centre[0] + x, centre[1]]);
        holes.push(vec![
            arc(centre, left, right, false),
            arc(centre, right, left, false),
        ]);
    }
    let body = build(
        "webbed gear",
        &part(prism("gear", 20.0, &outline, &holes).to_vec(), "gear"),
    );
    let section = area(&outline) - holes.iter().map(|hole| area(hole)).sum::<f64>();
    close(
        "webbed gear",
        volume("webbed gear", &body),
        20.0 * section,
        1e-4,
    );
    exchange("webbed gear", &body);
}

/// A belt round two pulleys: spline teeth inside, a plain back outside.
#[test]
fn a_toothed_belt_is_exchanged() {
    let (pitch, straight, round) = (5.0, 12_usize, 8_usize);
    let reach = pitch * straight as f64 / 2.0;
    let radius = pitch * round as f64 / PI;
    // The place and the outward way at a length along the belt.
    let at = |s: f64| -> (P, P) {
        let (run, turn) = (2.0 * reach, PI * radius);
        if s <= run {
            ([reach - s, radius], [0.0, 1.0])
        } else if s <= run + turn {
            let way = turned([0.0, 1.0], (s - run) / radius);
            ([radius * way[0] - reach, radius * way[1]], way)
        } else if s <= 2.0 * run + turn {
            ([s - run - turn - reach, -radius], [0.0, -1.0])
        } else {
            let way = turned([0.0, -1.0], (s - 2.0 * run - turn) / radius);
            ([radius * way[0] + reach, radius * way[1]], way)
        }
    };
    let teeth = 2 * (straight + round);
    let mut inner = Vec::new();
    for tooth in 0..teeth {
        let from = pitch * tooth as f64;
        let [a, b, c] = [0.0, 0.4, 1.0].map(|share| at(from + pitch * share));
        let last = if tooth + 1 == teeth { at(0.0) } else { c };
        let lobe = tooth % (straight + round);
        inner.push(if lobe < straight {
            line(a.0, b.0)
        } else {
            let side = if tooth < straight + round {
                -reach
            } else {
                reach
            };
            arc([side, 0.0], a.0, b.0, false)
        });
        let down = |(p, way): (P, P)| [p[0] - 2.5 * way[0], p[1] - 2.5 * way[1]];
        inner.push(spline([b.0, down(b), down(last), last.0]));
    }
    let back = radius + 1.5;
    let outer = [
        line([reach, back], [-reach, back]),
        arc([-reach, 0.0], [-reach, back], [-reach, -back], false),
        line([-reach, -back], [reach, -back]),
        arc([reach, 0.0], [reach, -back], [reach, back], false),
    ];
    let body = build(
        "belt",
        &part(
            prism("belt", 10.0, &outer, std::slice::from_ref(&inner)).to_vec(),
            "belt",
        ),
    );
    close(
        "belt",
        volume("belt", &body),
        10.0 * (area(&outer) - area(&inner)),
        1e-4,
    );
    exchange("belt", &body);
}

/// Spline walls round a closed hollow, and a part cut in two through its
/// spline walls.
#[test]
fn hollow_and_parted_spline_solids_are_exchanged() {
    let eye = |grow: f64| {
        let side = |sign: f64| {
            spline([
                [20.0 * grow * sign, 0.0],
                [8.0 * grow * sign, 18.0 * grow * sign],
                [-9.0 * grow * sign, 15.0 * grow * sign],
                [-20.0 * grow * sign, 0.0],
            ])
        };
        [side(1.0), side(-1.0)]
    };
    let whole = area(&eye(1.0));
    let mut core = prism("core", 6.0, &eye(1.0), &[]).to_vec();
    core[0]["plane"] = json!({"base":"XY","origin":[0,0,2]});
    core.extend([
        json!({"id":"stock_profile","op":"profile","plane":"XY",
            "rectangle":{"center":[0,0],"width":50,"height":40}}),
        json!({"id":"stock","op":"extrude","profile":"stock_profile","distance":10}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"stock","tool":"core"}),
    ]);
    let body = build("hollow", &part(core, "cut"));
    let expected = 20_000.0 - 6.0 * whole;
    close("hollow", volume("hollow", &body), expected, 1e-5);
    exchange("hollow", &body);
    let mut steps = prism("eye", 6.0, &eye(1.0), &[]).to_vec();
    steps.extend([
        json!({"id":"gap_profile","op":"profile","plane":"XY",
            "rectangle":{"center":[1,0],"width":2,"height":60}}),
        json!({"id":"gap","op":"extrude","profile":"gap_profile","distance":6}),
        json!({"id":"cut","op":"boolean","kind":"subtract","target":"eye","tool":"gap"}),
    ]);
    let body = build("parted", &part(steps, "cut"));
    assert_eq!(body.built.model.body(body.built.result).lumps.len(), 2);
    let expected = 6.0 * (whole - strip(&eye(1.0), [0.0, 2.0]));
    close("parted", volume("parted", &body), expected, 1e-4);
    exchange("parted", &body);
}

/// A sketch on a plane with no simple direction, and its mirror image.
#[test]
fn a_leaning_spline_part_and_its_mirror_image_are_exchanged() {
    let outline = [
        line([0.0, 0.0], [30.0, 0.0]),
        arc([30.0, 10.0], [30.0, 0.0], [30.0, 20.0], false),
        spline([[30.0, 20.0], [20.0, 20.0], [5.0, 12.0], [0.0, 0.0]]),
    ];
    let source = part(prism("lean", 5.0, &outline, &[]).to_vec(), "lean");
    let source = catallax_app::soliddraft::convert(&source).unwrap();
    let mut recipe = serde_json::to_value(&source.recipe).unwrap();
    recipe["steps"][0]["plane"] =
        json!({"rotation":["3","1","2","-1"],"translation":["7","-2","1/3"]});
    let expected = 5.0 * area(&outline);
    for name in ["leaning", "leaning mirror"] {
        let body = build_recipe(name, &Recipe::parse(&recipe.to_string()).unwrap());
        close(name, volume(name, &body), expected, 1e-6);
        exchange(name, &body);
        recipe["steps"].as_array_mut().unwrap().push(json!({
            "id":"image","op":"mirror","body":"lean",
            "plane":{"point":["0","0","0"],"normal":["1","2","0"]},"keep_original":false}));
        recipe["result"] = json!("image");
    }
}

/// A camshaft lobe: a base arc and a nose arc joined by tangent spline flanks,
/// on a keyed bore of one arc and three lines.
fn cam() -> (Vec<Value>, Vec<Value>) {
    let polar = |c: P, r: f64, degrees: f64| {
        let (sin, cos) = degrees.to_radians().sin_cos();
        [c[0] + r * cos, c[1] + r * sin]
    };
    let (base, nose) = ([0.0, 0.0], [0.0, 20.0]);
    let (low, high) = (polar(base, 12.0, 20.0), polar(nose, 5.0, 10.0));
    let (from, to) = (polar(low, 6.0, 110.0), polar(high, 6.0, -80.0));
    let mirror = |p: P| [-p[0], p[1]];
    let outer = vec![
        arc(base, mirror(low), low, false),
        spline([low, from, to, high]),
        arc(nose, high, mirror(high), false),
        spline([high, to, from, low].map(mirror)),
    ];
    let edge = (25.0_f64 - 2.25).sqrt();
    let hole = vec![
        arc(base, [-1.5, edge], [1.5, edge], false),
        line([1.5, edge], [1.5, 6.5]),
        line([1.5, 6.5], [-1.5, 6.5]),
        line([-1.5, 6.5], [-1.5, edge]),
    ];
    (outer, hole)
}

#[test]
fn a_cam_with_a_keyed_bore_builds_joins_and_exports() {
    let (outer, hole) = cam();
    let section = area(&outer) - area(&hole);
    let mut steps = prism("cam", 8.0, &outer, std::slice::from_ref(&hole)).to_vec();
    let body = build("cam", &part(steps.clone(), "cam"));
    close("cam", volume("cam", &body), 8.0 * section, 1e-5);
    export("cam", &body);
    // A hub plate under the same bore, joined to the lobe.
    steps.extend(prism(
        "hub",
        3.0,
        &[
            line([-30.0, -30.0], [30.0, -30.0]),
            line([30.0, -30.0], [30.0, 40.0]),
            line([30.0, 40.0], [-30.0, 40.0]),
            line([-30.0, 40.0], [-30.0, -30.0]),
        ],
        std::slice::from_ref(&hole),
    ));
    steps.push(json!({"id":"joined","op":"boolean","kind":"union","target":"cam","tool":"hub"}));
    let body = build("joined cam", &part(steps, "joined"));
    close(
        "joined cam",
        volume("joined cam", &body),
        3.0 * (4200.0 - area(&hole)) + 5.0 * section,
        1e-5,
    );
    export("joined cam", &body);
}

#[test]
fn a_mixed_outline_takes_a_fillet_and_its_full_turn_is_a_checked_solid() {
    let outline = vec![
        line([10.0, 0.0], [30.0, 0.0]),
        line([30.0, 0.0], [30.0, 12.0]),
        arc([24.0, 12.0], [30.0, 12.0], [24.0, 18.0], false),
        spline([[24.0, 18.0], [18.0, 18.0], [16.0, 9.0], [10.0, 10.0]]),
        line([10.0, 10.0], [10.0, 0.0]),
    ];
    let mut steps = prism("block", 6.0, &outline, &[]).to_vec();
    let source = catallax_app::soliddraft::convert(&part(steps.clone(), "block")).unwrap();
    let mut recipe = serde_json::to_value(&source.recipe).unwrap();
    // The square corner between the first two lines.
    let side = |segment: &str| json!({"step":"block","role":{"side":{"segment":segment}}});
    recipe["steps"].as_array_mut().unwrap().push(json!({
        "id":"round","op":"fillet","body":"block","radius":"2",
        "edges":[{"between":[side("l0s0"), side("l0s1")]}]}));
    recipe["result"] = json!("round");
    let body = build_recipe("rounded", &Recipe::parse(&recipe.to_string()).unwrap());
    close(
        "rounded",
        volume("rounded", &body),
        6.0 * (area(&outline) - (4.0 - PI)),
        1e-5,
    );
    export("rounded", &body);
    // The same outline turned once about an axis beside it. This proves the
    // solid only. The application has no display mesh for a turned spline and
    // the writer no surface for it, with or without arcs in the outline.
    steps[1] = json!({"id":"turned","op":"revolve","profile":"block_profile",
        "axis_origin":[0,0,0],"axis_direction":[0,1,0],"angle_deg":360});
    steps.truncate(2);
    let recipe = catallax_app::soliddraft::convert(&part(steps, "turned"))
        .unwrap()
        .recipe;
    let (turned, work) = with_operation_budget(WORK, || {
        catallax_features::evaluate(&recipe, &mut Decider::default())
    });
    let turned = turned.unwrap();
    eprintln!("turned: {work:?}");
    assert!(turned.model.check(turned.result).is_empty());
    assert_eq!(turned.model.faces_of_body(turned.result).len(), 5);
    // Neither format has a form for the turned spline. Each refusal names the
    // face and the step that made it, and nothing is written.
    let (model, body, mut out) = (&turned.model, [turned.result], Vec::new());
    let dec = &mut Decider::default();
    let refusal =
        catallax_step::write_step(model, &body, &Default::default(), dec, &mut out).unwrap_err();
    assert_eq!(refusal.code, "step.unsupported-geometry");
    assert!(refusal.detail.starts_with("face ") && refusal.detail.contains("`turned`"));
    let refusal =
        catallax_iges::write_iges(model, &body, &Default::default(), dec, &mut out).unwrap_err();
    assert!(
        matches!(&refusal, catallax_iges::IgesError::Decision(refusal)
            if refusal.code == "iges.unsupported-surface"
                && refusal.detail.starts_with("face ")
                && refusal.detail.contains("`turned`")),
        "{refusal:?}"
    );
    assert!(out.is_empty());
}

/// A seeded generator, so that a failing outline can be built again.
struct Draw(u64);
impl Draw {
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        low + (high - low) * (self.0 >> 40) as f64 / (1_u64 << 24) as f64
    }

    /// A closed outline round the origin whose sides are lines, arcs and
    /// splines in a random order, each kind at least once.
    fn outline(&mut self, low: f64, high: f64) -> Vec<Value> {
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

#[test]
fn random_mixed_outlines_match_an_independent_area() {
    for seed in 0..24_u64 {
        let name = format!("seed {seed}");
        let mut draw = Draw(seed);
        let (outer, hole) = (draw.outline(8.0, 12.0), draw.outline(2.5, 4.0));
        let section = area(&outer) - area(&hole);
        let mut steps = prism("part", 5.0, &outer, std::slice::from_ref(&hole)).to_vec();
        let body = build(&name, &part(steps.clone(), "part"));
        close(&name, volume(&name, &body), 5.0 * section, 1e-5);
        if seed % 4 == 0 {
            export(&name, &body);
        }
        // The same section cut through a block, and into it.
        for depth in [5.0, 3.0] {
            steps.truncate(2);
            steps[1]["distance"] = json!(depth);
            steps.push(json!({"id":"stock_profile","op":"profile","plane":"XY",
                "rectangle":{"center":[0,0],"width":40,"height":40}}));
            steps.push(json!({"id":"stock","op":"extrude","profile":"stock_profile","distance":5}));
            steps.push(
                json!({"id":"cut","op":"boolean","kind":"subtract","target":"stock","tool":"part"}),
            );
            let cut = build(&name, &part(steps.clone(), "cut"));
            close(&name, volume(&name, &cut), 8000.0 - depth * section, 1e-5);
        }
    }
}
