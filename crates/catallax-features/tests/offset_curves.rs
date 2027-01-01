//! Offset spline curves (RECIPE.md section 4.27, roadmap 6.10): paths offset
//! along a direction, then imprinted on a part or used to split it. Each
//! example builds through `evaluate_incremental_outcome` and rebuilds from
//! its checkpoint after one edit.
use catallax_boolean::{Containment, classify_point};
use catallax_features::{EvaluationCheckpoint, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_numbers::{Decider, Outcome, Rational, with_operation_budget};
use catallax_recipe::{Origin, Recipe, Role, StepId};
use catallax_shapes::RPoint3;
use catallax_topology::BodyKind;
use serde_json::{Value, json};

fn pose() -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]})
}

fn recipe(result: &str, steps: Value) -> Recipe {
    let doc = json!({"format": "catallax-recipe/6", "name": "offset curves",
        "result": result, "steps": steps});
    Recipe::parse(&doc.to_string()).unwrap()
}

fn build(recipe: &Recipe, prefix: Option<EvaluationCheckpoint>) -> EvaluationCheckpoint {
    let (outcome, work) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, prefix, &Default::default(), &mut Decider::default())
    });
    println!("{}: build work {}", recipe.name, work.used);
    assert!(!work.exhausted, "{work:?}");
    match outcome {
        Ok(EvaluationOutcome::Model(checkpoint)) if checkpoint.checkpoint().is_some() => {
            let checkpoint = checkpoint.checkpoint().expect("matched as exact").clone();
            checkpoint
        }
        Ok(_) => panic!("the example builds exactly"),
        Err(error) => panic!("the example builds: {error:?}"),
    }
}

fn refusal(recipe: &Recipe) -> String {
    let (outcome, _) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    });
    match outcome {
        Err(error) => format!("{error:?}"),
        Ok(_) => panic!("the example refuses"),
    }
}

fn origin(step: &str, role: Role) -> Origin {
    Origin {
        step: StepId::new(step).unwrap(),
        role,
    }
}

/// The body is checked, and the faces carrying each origin number as given.
fn faces(checkpoint: &EvaluationCheckpoint, total: usize, named: &[(Origin, usize)]) {
    let built = checkpoint.built();
    assert_eq!(built.model.check(built.result), Vec::new());
    assert_eq!(built.model.body(built.result).kind, BodyKind::Solid);
    assert_eq!(built.model.faces_of_body(built.result).len(), total);
    for (origin, count) in named {
        let found = built.model.faces_with_origin(built.result, origin).len();
        assert_eq!(found, *count, "{origin:?}");
    }
}

/// The volume of a step's body, or of the result, enclosed to 1e-5.
fn volume(checkpoint: &EvaluationCheckpoint, step: Option<&str>) -> [Rational; 2] {
    let built = checkpoint.built();
    let body = step.map_or(built.result, |step| {
        built.bodies[&StepId::new(step).unwrap()]
    });
    let value = catallax_measure::volume(
        &built.model,
        body,
        &Default::default(),
        &mut Decider::default(),
    )
    .unwrap_or_else(|refusal| panic!("volume of {step:?}: {refusal:?}"))
    .value;
    [value.lo, value.hi]
}

/// The result writes as STEP. With `CX_OFFSET_CURVES_STEP` naming a folder,
/// the file is saved there as `name.step` for an OpenCASCADE read-back.
fn exported(checkpoint: &EvaluationCheckpoint, name: &str) {
    let built = checkpoint.built();
    let mut bytes = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &catallax_step::StepOptions::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap_or_else(|refusal| panic!("{name} writes as STEP: {refusal:?}"));
    if let Ok(folder) = std::env::var("CX_OFFSET_CURVES_STEP") {
        std::fs::write(
            std::path::Path::new(&folder).join(format!("{name}.step")),
            bytes,
        )
        .unwrap();
    }
}

fn block(id: &str, size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size, "pose": pose()})
}

fn offset(id: &str, path: &str, distance: &str) -> Value {
    json!({"id": id, "op": "offset_path", "path": path, "direction": ["0", "0", "1"],
        "distance": distance})
}

/// O1: an open cubic spline across a block's top, edge to edge, level at its
/// ends, and its offsets by the distance either way, all imprinted on the
/// top: a band of constant width round the spline.
fn o1(distance: &str) -> Recipe {
    let minus = format!("-{distance}");
    recipe(
        "marked",
        json!([block("b", ["40", "30", "10"]),
            {"id": "p", "op": "path", "start": ["0", "12", "10"], "segments": [
                {"kind": "spline", "id": "s", "degree": 3,
                 "control_points": [["0", "12", "10"], ["15", "12", "10"], ["25", "20", "10"], ["40", "20", "10"]],
                 "weights": ["1", "1", "1", "1"],
                 "knots": ["0", "0", "0", "0", "1", "1", "1", "1"]}]},
            offset("right", "p", distance),
            offset("left", "p", &minus),
            {"id": "m1", "op": "imprint", "target": "b", "path": "p"},
            {"id": "m2", "op": "imprint", "target": "m1", "path": "right"},
            {"id": "marked", "op": "imprint", "target": "m2", "path": "left"}]),
    )
}

#[test]
fn o1_a_band_round_a_spline_divides_the_top_and_follows_an_edit() {
    let first = build(&o1("3"), None);
    // The top in four pieces; the block's other five faces whole.
    faces(&first, 9, &[(origin("b", Role::End), 4)]);
    assert_eq!(volume(&first, None), volume(&first, Some("b")));
    exported(&first, "o1");
    // The band's middle, on the spline, and either side of it.
    let edited = build(&o1("2"), Some(first));
    faces(&edited, 9, &[(origin("b", Role::End), 4)]);
    exported(&edited, "o1-edit");
}

fn spline(id: &str, controls: Value) -> Value {
    json!({"kind": "spline", "id": id, "degree": 3, "control_points": controls,
        "weights": ["1", "1", "1", "1"], "knots": ["0", "0", "0", "0", "1", "1", "1", "1"]})
}

fn imprints(path: Value, distance: &str) -> Recipe {
    let minus = format!("-{distance}");
    recipe(
        "marked",
        json!([block("b", ["40", "30", "10"]), path,
            offset("right", "p", distance),
            offset("left", "p", &minus),
            {"id": "m1", "op": "imprint", "target": "b", "path": "p"},
            {"id": "m2", "op": "imprint", "target": "m1", "path": "right"},
            {"id": "marked", "op": "imprint", "target": "m2", "path": "left"}]),
    )
}

fn up() -> catallax_recipe::Vector3 {
    catallax_recipe::Vector3(["0", "0", "1"].map(|c| catallax_recipe::Number::parse(c).unwrap()))
}

fn q(s: &str) -> Rational {
    Rational::parse(s).unwrap()
}

/// The kernel call on a path step's JSON.
fn offset_of(path: &Value, distance: &str) -> catallax_features::OffsetPath {
    let start = serde_json::from_value(path["start"].clone()).unwrap();
    let segments: Vec<catallax_recipe::PathSegment> =
        serde_json::from_value(path["segments"].clone()).unwrap();
    let tolerance = catallax_features::default_offset_tolerance();
    catallax_features::offset_recipe_path(
        &start,
        &segments,
        &up(),
        &q(distance),
        &tolerance,
        &mut Decider::default(),
    )
    .unwrap()
}

/// Dense points of a path, by an evaluation written here: `n` per line,
/// arc or Bezier span.
fn samples_n(path: &catallax_features::OffsetPath, n: usize) -> Vec<[f64; 3]> {
    let f = |p: &catallax_recipe::Point3| p.0.each_ref().map(|c| c.value().to_f64_nearest());
    let mut from = f(&path.start);
    let mut out = vec![from];
    for segment in &path.segments {
        match segment {
            catallax_recipe::PathSegment::Line { to, .. } => {
                let to = f(to);
                for i in 1..=n {
                    let t = i as f64 / n as f64;
                    out.push(std::array::from_fn(|k| from[k] + t * (to[k] - from[k])));
                }
                from = to;
            }
            catallax_recipe::PathSegment::Spline {
                degree,
                control_points,
                weights,
                knots,
                ..
            } => {
                // Every span is a Bezier span here: interior knots repeat
                // the degree's times.
                let c: Vec<[f64; 3]> = control_points.iter().map(f).collect();
                let w: Vec<f64> = weights.iter().map(|w| w.value().to_f64_nearest()).collect();
                let spans = (knots.len() - 2 * (degree + 1)) / degree + 1;
                for span in 0..spans {
                    let base = span * degree;
                    for i in 1..=n {
                        let t = i as f64 / n as f64;
                        let mut num = [0.0; 3];
                        let mut den = 0.0;
                        for j in 0..=*degree {
                            let b = (0..j)
                                .fold(1.0, |a, m| a * (degree - m) as f64 / (m + 1) as f64)
                                * t.powi(j as i32)
                                * (1.0 - t).powi((degree - j) as i32)
                                * w[base + j];
                            den += b;
                            for k in 0..3 {
                                num[k] += b * c[base + j][k];
                            }
                        }
                        out.push(num.map(|x| x / den));
                    }
                }
                from = c[c.len() - 1];
            }
            catallax_recipe::PathSegment::Arc {
                centre, to, axis, ..
            } => {
                let (c, to) = (f(centre), f(to));
                let a = axis.0.each_ref().map(|x| x.value().to_f64_nearest());
                let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
                let a = a.map(|x| x / l);
                let u: [f64; 3] = std::array::from_fn(|k| from[k] - c[k]);
                let v = [
                    a[1] * u[2] - a[2] * u[1],
                    a[2] * u[0] - a[0] * u[2],
                    a[0] * u[1] - a[1] * u[0],
                ];
                let w: [f64; 3] = std::array::from_fn(|k| to[k] - c[k]);
                let mut theta = (w[0] * v[0] + w[1] * v[1] + w[2] * v[2])
                    .atan2(w[0] * u[0] + w[1] * u[1] + w[2] * u[2]);
                if theta <= 0.0 {
                    theta += std::f64::consts::TAU;
                }
                for i in 1..=n {
                    let t = theta * i as f64 / n as f64;
                    out.push(std::array::from_fn(|k| {
                        c[k] + t.cos() * u[k] + t.sin() * v[k]
                    }));
                }
                from = to;
            }
            other => panic!("a path of lines, arcs and splines: {other:?}"),
        }
    }
    out
}

fn samples(path: &catallax_features::OffsetPath) -> Vec<[f64; 3]> {
    samples_n(path, 50)
}

/// The least distance in plan from `p` to a polyline, and the polyline's
/// height at the nearest point.
fn plan_nearest(polyline: &[[f64; 3]], p: [f64; 3]) -> (f64, f64) {
    polyline
        .windows(2)
        .map(|w| {
            let d = [w[1][0] - w[0][0], w[1][1] - w[0][1]];
            let r = [p[0] - w[0][0], p[1] - w[0][1]];
            let l = d[0] * d[0] + d[1] * d[1];
            let s = if l > 0.0 {
                ((r[0] * d[0] + r[1] * d[1]) / l).clamp(0.0, 1.0)
            } else {
                0.0
            };
            (
                (r[0] - s * d[0]).hypot(r[1] - s * d[1]),
                w[0][2] + s * (w[1][2] - w[0][2]),
            )
        })
        .fold((f64::INFINITY, 0.0), |a, b| if b.0 < a.0 { b } else { a })
}

/// Every sampled point of the offset lies the distance from the source in
/// plan, within the tolerance and the source's sampling, at its foot's
/// height.
fn keeps_distance(
    source: &catallax_features::OffsetPath,
    offset: &catallax_features::OffsetPath,
    distance: f64,
) {
    let dense = samples_n(source, 2000);
    for p in samples(offset) {
        let (gap, height) = plan_nearest(&dense, p);
        assert!((gap - distance).abs() <= 1.1e-3, "{gap} against {distance}");
        assert!((height - p[2]).abs() <= 1e-3, "{height} against {}", p[2]);
    }
}

/// A path's own points, as an offset by zero would give them.
fn source(path: &Value) -> catallax_features::OffsetPath {
    catallax_features::OffsetPath {
        start: serde_json::from_value(path["start"].clone()).unwrap(),
        segments: serde_json::from_value(path["segments"].clone()).unwrap(),
        checks: Default::default(),
    }
}

/// O2: a line, a cubic spline tangent to it, an arc tangent to that and a
/// line to the far edge, across a block's top; offsets both ways imprinted.
fn o2_path() -> Value {
    json!({"id": "p", "op": "path", "start": ["0", "8", "10"], "segments": [
        {"kind": "line", "id": "l", "to": ["8", "8", "10"]},
        spline("s", json!([["8", "8", "10"], ["13", "8", "10"], ["18", "14", "10"], ["24", "14", "10"]])),
        {"kind": "arc", "id": "a", "centre": ["24", "24", "10"], "to": ["34", "24", "10"], "axis": ["0", "0", "1"]},
        {"kind": "line", "id": "e", "to": ["34", "30", "10"]}]})
}

#[test]
fn o2_a_smooth_mixed_path_offsets_both_ways_and_follows_an_edit() {
    let path = o2_path();
    let right = offset_of(&path, "2");
    assert_eq!(
        right.checks.rounded_corners + right.checks.trimmed_corners,
        0
    );
    keeps_distance(&source(&path), &right, 2.0);
    keeps_distance(&source(&path), &offset_of(&path, "-2"), 2.0);
    // Only the offsets are imprinted: they carry the arc as a fitted spline.
    let both = |distance: &str| {
        let minus = format!("-{distance}");
        recipe(
            "marked",
            json!([block("b", ["40", "30", "10"]), path.clone(),
                offset("right", "p", distance),
                offset("left", "p", &minus),
                {"id": "m1", "op": "imprint", "target": "b", "path": "right"},
                {"id": "marked", "op": "imprint", "target": "m1", "path": "left"}]),
        )
    };
    let first = build(&both("2"), None);
    faces(&first, 8, &[(origin("b", Role::End), 3)]);
    assert_eq!(volume(&first, None), volume(&first, Some("b")));
    exported(&first, "o2");
    let edited = build(&both("5/2"), Some(first));
    faces(&edited, 8, &[(origin("b", Role::End), 3)]);
    exported(&edited, "o2-edit");
}

/// O3: a line, then a spline leaving it at a corner, across a block's top.
/// Outside the corner the offset gains an arc about it; inside, both offsets
/// end where they cross.
fn o3_path(corner: &str) -> Value {
    let next = format!("{}", corner.parse::<f64>().unwrap() + 3.0);
    json!({"id": "p", "op": "path", "start": ["0", "10", "10"], "segments": [
        {"kind": "line", "id": "l", "to": [corner, "10", "10"]},
        spline("s", json!([[corner, "10", "10"], [next, "16", "10"],
            ["28", "20", "10"], ["40", "20", "10"]]))]})
}

#[test]
fn o3_corners_round_outside_and_trim_inside() {
    let path = o3_path("15");
    // The line turns left into the spline: its right side is outside.
    let right = offset_of(&path, "3");
    assert_eq!(
        (right.checks.rounded_corners, right.checks.trimmed_corners),
        (1, 0)
    );
    let corner = right
        .segments
        .iter()
        .find(|s| s.id().as_str() == "s-corner")
        .expect("a corner arc");
    let catallax_recipe::PathSegment::Spline {
        degree: 2,
        control_points,
        ..
    } = corner
    else {
        panic!("the corner arc is a rational quadratic: {corner:?}")
    };
    for p in [
        &control_points[0],
        &control_points[control_points.len() - 1],
    ] {
        let r = (0..3)
            .map(|i| {
                (p.0[i].value() - &[q("15"), q("10"), q("10")][i])
                    .to_f64_nearest()
                    .powi(2)
            })
            .sum::<f64>()
            .sqrt();
        assert!((r - 3.0).abs() < 1e-3, "{r}");
    }
    keeps_distance(&source(&path), &right, 3.0);
    let left = offset_of(&path, "-3");
    assert_eq!(
        (left.checks.rounded_corners, left.checks.trimmed_corners),
        (0, 1)
    );
    // The trimmed line ends short of the corner.
    let catallax_recipe::PathSegment::Line { to, .. } = &left.segments[0] else {
        panic!("a line first")
    };
    assert!(to.0[0].value() < &q("15"));

    let first = build(&imprints(path, "3"), None);
    faces(&first, 9, &[(origin("b", Role::End), 4)]);
    assert_eq!(volume(&first, None), volume(&first, Some("b")));
    exported(&first, "o3");
    let edited = build(&imprints(o3_path("18"), "3"), Some(first));
    faces(&edited, 9, &[(origin("b", Role::End), 4)]);
    exported(&edited, "o3-edit");
}

/// O4: a closed loop of four cubic splines near a circle of radius 8 on a
/// block's top, offset outward and inward. Each offset closes, the ring
/// between them has the area 2 s L of the loop's length L, and all three
/// loops imprint on the top.
fn o4_path() -> Value {
    let z = "10";
    let pts = |a: [&str; 2], b: [&str; 2], c: [&str; 2], d: [&str; 2]| {
        json!([
            [a[0], a[1], z],
            [b[0], b[1], z],
            [c[0], c[1], z],
            [d[0], d[1], z]
        ])
    };
    json!({"id": "p", "op": "path", "start": ["20", "7", z], "segments": [
        spline("s1", pts(["20", "7"], ["122/5", "7"], ["28", "53/5"], ["28", "15"])),
        spline("s2", pts(["28", "15"], ["28", "97/5"], ["122/5", "23"], ["20", "23"])),
        spline("s3", pts(["20", "23"], ["78/5", "23"], ["12", "97/5"], ["12", "15"])),
        spline("s4", pts(["12", "15"], ["12", "53/5"], ["78/5", "7"], ["20", "7"]))]})
}

fn o4(distance: &str) -> Recipe {
    imprints(o4_path(), distance)
}

#[test]
fn o4_a_closed_loop_offsets_to_closed_loops_and_follows_an_edit() {
    let path = o4_path();
    let area = |points: &[[f64; 3]]| {
        points
            .windows(2)
            .map(|w| w[0][0] * w[1][1] - w[1][0] * w[0][1])
            .sum::<f64>()
            / 2.0
    };
    let length = |points: &[[f64; 3]]| {
        points
            .windows(2)
            .map(|w| (w[1][0] - w[0][0]).hypot(w[1][1] - w[0][1]))
            .sum::<f64>()
    };
    let own = samples_n(&source(&path), 2000);
    for distance in [2.0f64, 3.0] {
        let outer = offset_of(&path, &format!("{distance}"));
        let inner = offset_of(&path, &format!("-{distance}"));
        for loop_ in [&outer, &inner] {
            let points = samples(loop_);
            assert_eq!(points[0], points[points.len() - 1], "the offset closes");
        }
        keeps_distance(&source(&path), &outer, distance);
        keeps_distance(&source(&path), &inner, distance);
        // Steiner: the loop turns once, so the ring holds 2 s L.
        let ring = area(&samples_n(&outer, 400)) - area(&samples_n(&inner, 400));
        let expected = 2.0 * distance * length(&own);
        assert!((ring - expected).abs() < 0.01, "{ring} against {expected}");
    }
    // The source loop and both offsets cut the top into a disc and three
    // rings, and the block keeps its volume.
    let first = build(&o4("2"), None);
    faces(&first, 9, &[(origin("b", Role::End), 4)]);
    assert_eq!(volume(&first, None), volume(&first, Some("b")));
    exported(&first, "o4");
    let edited = build(&o4("3"), Some(first));
    faces(&edited, 9, &[(origin("b", Role::End), 4)]);
    exported(&edited, "o4-edit");
}

/// O5: a spline that rises from 2 to its rise along z, offset by 4 square to
/// z: heights stay, and in plan the offset keeps the distance.
fn o5_path(rise: &str) -> Value {
    json!({"id": "p", "op": "path", "start": ["-5", "10", "2"], "segments": [
        spline("s", json!([["-5", "10", "2"], ["10", "4", "4"], ["30", "22", rise], ["45", "16", rise]]))]})
}

fn o5(rise: &str) -> Recipe {
    recipe(
        "b",
        json!([
            o5_path(rise),
            offset("o", "p", "4"),
            block("b", ["40", "30", "10"])
        ]),
    )
}

#[test]
fn o5_a_rising_spline_offsets_square_to_the_direction_and_follows_an_edit() {
    for rise in ["6", "9"] {
        let path = o5_path(rise);
        let offset = offset_of(&path, "4");
        keeps_distance(&source(&path), &offset, 4.0);
        let ends = samples(&offset);
        assert!((ends[0][2] - 2.0).abs() < 1e-3);
        assert!((ends[ends.len() - 1][2] - rise.parse::<f64>().unwrap()).abs() < 1e-3);
    }
    let first = build(&o5("6"), None);
    let edited = build(&o5("9"), Some(first));
    faces(&edited, 6, &[]);
}

/// O6: an offset past the tightest bend, and a direction along the path.
#[test]
fn o6_folds_and_tangents_along_the_direction_refuse() {
    let tight = recipe(
        "b",
        json!([
            {"id": "p", "op": "path", "start": ["10", "0", "0"],
             "segments": [{"kind": "spline", "id": "s", "degree": 2,
                "control_points": [["10", "0", "0"], ["10", "10", "0"], ["0", "10", "0"]],
                "weights": ["1", "1", "1"], "knots": ["0", "0", "0", "1", "1", "1"]}]},
            offset("o", "p", "-8"),
            block("b", ["1", "1", "1"])]),
    );
    let text = refusal(&tight);
    assert!(text.contains("offset.curve-folds"), "{text}");
    let along = recipe(
        "b",
        json!([
            {"id": "p", "op": "path", "start": ["0", "0", "0"],
             "segments": [{"kind": "line", "id": "l", "to": ["0", "0", "5"]}]},
            offset("o", "p", "1"),
            block("b", ["1", "1", "1"])]),
    );
    let text = refusal(&along);
    assert!(text.contains("offset.direction-along-tangent"), "{text}");
    // A tolerance at least the distance is a recipe error.
    let mut doc: Value = serde_json::from_str(&along.to_text()).unwrap();
    doc["steps"][1]["tolerance"] = json!("1");
    assert!(Recipe::parse(&doc.to_string()).is_err());
}

/// O7: a curved wall cut from a block by two splits. The path enters and
/// leaves the block straight and bends between; the block is split by the
/// sheet of its offset either way, keeping the material between them.
fn o7_path() -> Value {
    json!({"id": "p", "op": "path", "start": ["-5", "12", "10"], "segments": [
        {"kind": "line", "id": "in", "to": ["5", "12", "10"]},
        spline("s", json!([["5", "12", "10"], ["15", "12", "10"], ["25", "16", "10"], ["35", "16", "10"]])),
        {"kind": "line", "id": "out", "to": ["45", "16", "10"]}]})
}

fn o7(distance: &str) -> Recipe {
    let minus = format!("-{distance}");
    // Travelling +x with +z, a sheet's normal points to -y: the wall lies
    // below the right offset's sheet and above the left one's.
    recipe(
        "wall",
        json!([block("b", ["40", "30", "10"]), o7_path(),
            offset("right", "p", distance),
            offset("left", "p", &minus),
            {"id": "w1", "op": "split", "target": "b", "path": "right",
             "direction": ["0", "0", "1"], "keep": "below"},
            {"id": "wall", "op": "split", "target": "w1", "path": "left",
             "direction": ["0", "0", "1"], "keep": "above"}]),
    )
}

fn located(checkpoint: &EvaluationCheckpoint, point: [f64; 3]) -> Containment {
    let built = checkpoint.built();
    let mut model = built.model.clone();
    let [x, y, z] = point.map(|c| Rational::from_f64_exact(c).unwrap());
    match classify_point(
        &mut model,
        built.result,
        &RPoint3::new(x, y, z),
        &mut Decider::default(),
    ) {
        Outcome::Proven(containment) => containment,
        other => panic!("{point:?}: {other:?}"),
    }
}

/// The wall holds the points within `distance - 1/20` of the path in plan
/// and none of those at `distance + 1/20`, at stations along the spline and
/// on both straight pieces, halfway up the block.
fn wall_width(checkpoint: &EvaluationCheckpoint, distance: f64) {
    // x runs linearly along the spline, so u is (x - 5) / 30.
    let at = |u: f64| -> ([f64; 2], [f64; 2]) {
        let y = [12.0, 12.0, 16.0, 16.0];
        let b = [
            (1.0 - u).powi(3),
            3.0 * u * (1.0 - u).powi(2),
            3.0 * u * u * (1.0 - u),
            u.powi(3),
        ];
        let d = [(1.0 - u).powi(2), 2.0 * u * (1.0 - u), u * u];
        let slope = 3.0 * (0..3).map(|k| d[k] * (y[k + 1] - y[k])).sum::<f64>() / 30.0;
        let point = [5.0 + 30.0 * u, (0..4).map(|k| b[k] * y[k]).sum()];
        let length = slope.hypot(1.0);
        (point, [slope / length, -1.0 / length])
    };
    let mut stations: Vec<([f64; 2], [f64; 2])> =
        (1..10).map(|i| at(f64::from(i) / 10.0)).collect();
    stations.push(([2.0, 12.0], [0.0, -1.0]));
    stations.push(([38.0, 16.0], [0.0, -1.0]));
    for (point, normal) in stations {
        for side in [-1.0, 1.0] {
            for (reach, expected) in [
                (distance - 0.05, Containment::Inside),
                (distance + 0.05, Containment::Outside),
            ] {
                let p = [
                    point[0] + side * reach * normal[0],
                    point[1] + side * reach * normal[1],
                    5.0,
                ];
                assert_eq!(located(checkpoint, p), expected, "{p:?} at {reach}");
            }
        }
    }
}

#[test]
fn o7_two_splits_cut_a_curved_wall_and_follow_an_edit() {
    // Each sheet leaves one cut face per piece of its offset inside the
    // block: the straight piece in, each fitted span of the spline, and the
    // straight piece out. The block keeps its top, bottom and two ends.
    let pieces = |distance: &str| -> usize {
        offset_of(&o7_path(), distance)
            .segments
            .iter()
            .map(|segment| match segment {
                catallax_recipe::PathSegment::Spline { degree, knots, .. } => {
                    (knots.len() - 2 * (degree + 1)) / degree + 1
                }
                _ => 1,
            })
            .sum()
    };
    let cut = |step: &str| origin(step, Role::Cut);
    let first = build(&o7("3"), None);
    let (right, left) = (pieces("3"), pieces("-3"));
    faces(
        &first,
        4 + right + left,
        &[(cut("w1"), right), (cut("wall"), left)],
    );
    wall_width(&first, 3.0);
    let edited = build(&o7("5/2"), Some(first));
    let (right, left) = (pieces("5/2"), pieces("-5/2"));
    faces(
        &edited,
        4 + right + left,
        &[(cut("w1"), right), (cut("wall"), left)],
    );
    wall_width(&edited, 2.5);
}
