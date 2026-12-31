//! Bend and twist (roadmap 3.4, RECIPE.md section 4.20) through the build the
//! application calls, `evaluate_incremental_outcome`: build, save, reopen,
//! edit and STEP.
//!
//! Set `CATALLAX_DEFORM_PROOF` to a directory to keep the STEP files for the
//! raw OpenCASCADE check in `tools/step-regressions/test_bend_twist.py`.
use catallax_features::{
    BuildError, EvaluationOutcome, NumericalFilletEvaluation, evaluate_incremental_outcome,
};
use catallax_import::tolerant::edit::{EditSolid, write_fitted};
use catallax_numbers::{
    Ball, Decider, NumericalCheck, OperationWork, Rational, with_operation_budget,
};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Curve, Surface};
use catallax_topology::numerical::{CopyRule, NumericalBody, audit_derived_copies};
use serde_json::{Value, json};
use std::sync::Arc;

/// A 10 by 10 bar, 100 long on the z axis, and a twist about that axis.
fn twisted_bar(angle: &str) -> Recipe {
    recipe(
        json!({"id": "bar", "op": "block", "size": ["10", "10", "100"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-5", "-5", "0"]}}),
        json!({"id": "twisted", "op": "twist", "body": "bar",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "angle": angle, "length": "100"}),
    )
}

/// A plate 30 long and 2 thick whose mid-plane lies 20 from the z axis,
/// bent round that axis with the mid-plane as the neutral plane.
fn bent_plate(radius: &str, toward: [&str; 3]) -> Recipe {
    recipe(
        json!({"id": "plate", "op": "block", "size": ["30", "2", "20"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-15", "19", "0"]}}),
        json!({"id": "bent", "op": "bend", "body": "plate",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "toward": toward, "radius": radius}),
    )
}

fn recipe(stock: Value, warp: Value) -> Recipe {
    let result = warp["id"].clone();
    Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "bend and twist",
            "result": result, "steps": [stock, warp]})
        .to_string(),
    )
    .unwrap()
}

/// The application's 100M allowance, as the ordinary no-display build gives.
fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

/// The edge uses whose record is the bound of a derived copy: a gap bound
/// the warp proved, not a measurement.
fn proved_edge_uses(body: &NumericalBody) -> usize {
    body.evidence()
        .checks()
        .iter()
        .filter(|check| {
            matches!(check, NumericalCheck::Samples { name, .. } if name.ends_with("derived-bound"))
        })
        .count()
}

/// The numerical result of a build, with the work of the build.
fn numerical(recipe: &Recipe) -> (Arc<NumericalFilletEvaluation>, OperationWork) {
    let (outcome, work) = build(recipe);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Numerical(result) = outcome.unwrap() else {
        panic!("bend and twist build only as numerical geometry");
    };
    (result, work)
}

/// The admitted body, its STEP bytes, and the work of the build.
fn built(recipe: &Recipe) -> (NumericalBody, Vec<u8>, OperationWork) {
    let (result, work) = numerical(recipe);
    // The refit of every face and edge is proved within half of rule T2's
    // 1e-6 mm target, and every edge use stores a proved gap bound.
    let bounds = result.deform_bounds().expect("a warp states its bounds");
    let half_target = Rational::from_f64_exact(5e-7).unwrap();
    for face in &result.body().definition().faces {
        assert!(bounds.faces[&face.key] <= half_target, "face {}", face.key);
    }
    for edge in &result.body().definition().edges {
        assert!(bounds.edges[&edge.key] <= half_target, "edge {}", edge.key);
    }
    assert_eq!(
        proved_edge_uses(result.body()),
        result
            .body()
            .definition()
            .faces
            .iter()
            .flat_map(|face| &face.loops)
            .map(Vec::len)
            .sum::<usize>(),
        "every edge use states a proved bound"
    );
    // The kernel's own gap search, which shares nothing with the proof,
    // finds no use outside its stated bound.
    let audit = audit_derived_copies(result.body(), &mut Decider::default()).unwrap();
    assert_eq!(audit.len(), proved_edge_uses(result.body()));
    for row in &audit {
        assert_eq!(row.rule, CopyRule::WarpRefit);
        assert!(row.holds(), "{row:?}");
    }
    // The faces keep the stock's names: a warp makes no faces of its own.
    for origins in result.face_origins().values() {
        assert!(
            origins
                .iter()
                .all(|o| o.step.as_str() != recipe.result.as_str()),
            "{origins:?}"
        );
        assert!(!origins.is_empty());
    }
    let body = result.body().clone();
    let (step, export) = with_operation_budget(100_000_000, || {
        write_fitted(&body, None, &mut Decider::default())
    });
    assert!(!export.exhausted, "{export:?}");
    let step = step.unwrap();
    println!(
        "{}: build {work:?}, export {export:?}, largest tolerance {} mm, cap {} mm",
        recipe.result,
        body.tolerances().largest_mm().to_f64_nearest(),
        body.tolerances().cap_mm.to_f64_nearest(),
    );
    (body, step.bytes, work)
}

fn keep(name: &str, bytes: &[u8]) {
    if let Some(directory) = std::env::var_os("CATALLAX_DEFORM_PROOF") {
        std::fs::write(std::path::Path::new(&directory).join(name), bytes).unwrap();
    }
}

fn positions(body: &NumericalBody) -> Vec<[f64; 3]> {
    body.definition()
        .vertices
        .iter()
        .map(|v| v.position.each_ref().map(Rational::to_f64_nearest))
        .collect()
}

/// Every expected corner is a vertex of the body, within `within` mm.
fn corners_match(body: &NumericalBody, expected: &[[f64; 3]], within: f64) {
    let actual = positions(body);
    assert_eq!(actual.len(), expected.len());
    for e in expected {
        let nearest = actual
            .iter()
            .map(|a| (0..3).map(|i| (a[i] - e[i]).powi(2)).sum::<f64>().sqrt())
            .fold(f64::INFINITY, f64::min);
        assert!(nearest <= within, "corner {e:?} is {nearest:e} mm away");
    }
}

fn block_corners(low: [f64; 3], size: [f64; 3]) -> Vec<[f64; 3]> {
    (0..8)
        .map(|i| std::array::from_fn(|axis| low[axis] + size[axis] * ((i >> axis) & 1) as f64))
        .collect()
}

fn twist(p: [f64; 3], degrees: f64) -> [f64; 3] {
    let (sin, cos) = (degrees.to_radians() * p[2] / 100.0).sin_cos();
    [cos * p[0] - sin * p[1], sin * p[0] + cos * p[1], p[2]]
}

/// The bend of `bent_plate` with `toward` +y: binormal -x, angle -x / 20.
fn bend(p: [f64; 3]) -> [f64; 3] {
    let (u, v) = (p[1], -p[0]);
    let (sin, cos) = (v / 20.0).sin_cos();
    [-u * sin, u * cos, p[2]]
}

#[test]
fn a_twisted_bar_builds_saves_reopens_edits_and_exports() {
    let recipe = twisted_bar("90");
    let (body, step, work) = built(&recipe);
    assert_eq!(body.definition().faces.len(), 6);
    assert_eq!(body.definition().edges.len(), 12);
    assert!(work.used <= 20_000_000, "{work:?}");
    let cap = body.tolerances().cap_mm.to_f64_nearest();
    let bar = block_corners([-5.0, -5.0, 0.0], [10.0, 10.0, 100.0]);
    corners_match(
        &body,
        &bar.iter().map(|p| twist(*p, 90.0)).collect::<Vec<_>>(),
        cap,
    );
    keep("twisted.step", &step);

    // Saving writes the recipe; reopening rebuilds it to the same file.
    let reopened = Recipe::parse(&recipe.to_text()).unwrap();
    assert_eq!(reopened, recipe);
    let (_, again, rework) = built(&reopened);
    assert_eq!(
        again, step,
        "a reopened twist must write the same STEP bytes"
    );
    assert_eq!(rework.used, work.used);

    // A parameter edit rebuilds the whole twist.
    let (edited, edited_step, _) = built(&twisted_bar("120"));
    corners_match(
        &edited,
        &bar.iter().map(|p| twist(*p, 120.0)).collect::<Vec<_>>(),
        cap,
    );
    assert_ne!(edited_step, step);
    keep("twisted-edited.step", &edited_step);
}

#[test]
fn a_bent_plate_builds_saves_reopens_and_exports() {
    let recipe = bent_plate("20", ["0", "1", "0"]);
    let (body, step, work) = built(&recipe);
    assert_eq!(body.definition().faces.len(), 6);
    assert!(work.used <= 20_000_000, "{work:?}");
    let cap = body.tolerances().cap_mm.to_f64_nearest();
    let plate = block_corners([-15.0, 19.0, 0.0], [30.0, 2.0, 20.0]);
    corners_match(
        &body,
        &plate.iter().map(|p| bend(*p)).collect::<Vec<_>>(),
        cap,
    );
    keep("bent.step", &step);
    let reopened = Recipe::parse(&recipe.to_text()).unwrap();
    let (_, again, _) = built(&reopened);
    assert_eq!(
        again, step,
        "a reopened bend must write the same STEP bytes"
    );
}

#[test]
fn bends_outside_smlibs_domain_refuse_by_name() {
    let refusal = |recipe: &Recipe| {
        let (outcome, work) = build(recipe);
        assert!(!work.exhausted, "{work:?}");
        let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
            panic!("expected a geometric refusal");
        };
        refusal.code
    };
    // The plate lies on the far side of the axis from `toward`.
    assert_eq!(
        refusal(&bent_plate("20", ["0", "-1", "0"])),
        "deform.bend-axis"
    );
    // `toward` parallel to an oblique axis has no part across it. In binary64
    // the cross-axis part of [3, 5, 7] against itself is a rounding residue,
    // so the decision is exact.
    let mut oblique: Value = serde_json::from_str(&bent_plate("20", ["3", "5", "7"]).to_text())
        .expect("canonical recipe text");
    oblique["steps"][1]["axis"]["direction"] = json!(["3", "5", "7"]);
    let oblique = Recipe::parse(&oblique.to_string()).expect("a valid recipe");
    assert_eq!(refusal(&oblique), "deform.definition");
    // Thirty millimetres round a 4 mm radius is more than one turn.
    assert_eq!(
        refusal(&bent_plate("4", ["0", "1", "0"])),
        "deform.bend-overlap"
    );
    // The exact-only build names the numerical path instead of guessing.
    let (exact, _) = with_operation_budget(100_000_000, || {
        catallax_features::evaluate_incremental(&twisted_bar("90"), None, &mut Decider::default())
    });
    let BuildError::Geometry { refusal, .. } = exact.unwrap_err() else {
        panic!("expected a geometric refusal");
    };
    assert_eq!(refusal.code, "deform.requires-numerical-evaluation");
}

#[test]
fn a_toward_nearly_along_the_axis_keeps_its_exact_part_across() {
    // The part of `toward` across the z axis is 1e-400 along +y. It underflows
    // in binary64, so only the exact inputs keep it, and the bend is the one
    // `toward` +y gives.
    let (_, near, _) = built(&bent_plate("20", ["0", "1e-400", "1"]));
    let (_, plain, _) = built(&bent_plate("20", ["0", "1", "0"]));
    assert_eq!(near, plain, "the same frame must write the same STEP bytes");
}

#[test]
fn bend_and_twist_need_recipe_format_five() {
    let mut text: Value = serde_json::from_str(&twisted_bar("90").to_text()).unwrap();
    text["format"] = json!("catallax-recipe/4");
    let error = Recipe::parse(&text.to_string()).unwrap_err();
    assert!(error.to_string().contains("catallax-recipe/5"), "{error}");
}

/// The inverse of the bend of `bent_plate` with `toward` +y and `radius`.
fn unbend(q: [f64; 3], radius: f64) -> [f64; 3] {
    let u = q[0].hypot(q[1]);
    let v = (-q[0]).atan2(q[1]) * radius;
    [-v, u, q[2]]
}

fn bend_at(p: [f64; 3], radius: f64) -> [f64; 3] {
    let (u, v) = (p[1], -p[0]);
    let (sin, cos) = (v / radius).sin_cos();
    [-u * sin, u * cos, p[2]]
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| (a[i] - b[i]).powi(2)).sum::<f64>().sqrt()
}

fn ball(value: f64) -> Ball {
    Ball::from_rational(&Rational::from_f64_exact(value).unwrap(), 128)
}

fn middle(point: &[Ball; 3]) -> [f64; 3] {
    point.each_ref().map(|c| c.mid().to_f64_nearest())
}

/// Phase 6 item P21, first step: a single box bent about one axis by a
/// small angle. Every refitted face and edge stays within the bound the
/// build enclosed for it, at locations the fits never saw.
///
/// The judge shares nothing with the proof. It reads each fitted spline
/// through the kernel's evaluator and compares it with the bend's closed
/// form applied to the box's own planes and lines, which it rebuilds from
/// the corners.
#[test]
fn every_refitted_face_of_a_gently_bent_box_stays_within_its_enclosed_bound() {
    // Thirty millimetres round a 400 mm radius: a turn of 4.3 degrees.
    const RADIUS: f64 = 400.0;
    // The judge's own rounding: the corners come back through the inverse
    // bend in binary64.
    const JUDGE: f64 = 1e-10;
    let recipe = recipe(
        json!({"id": "plate", "op": "block", "size": ["30", "2", "20"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-15", "399", "0"]}}),
        json!({"id": "bent", "op": "bend", "body": "plate",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "toward": ["0", "1", "0"], "radius": "400"}),
    );
    let (result, _) = numerical(&recipe);
    let bounds = result
        .deform_bounds()
        .expect("a bend states what its refit proved");
    let definition = result.body().definition();
    let dec = Decider::default();
    // Where each vertex was before the bend.
    let corners: Vec<[f64; 3]> = positions(result.body())
        .into_iter()
        .map(|q| unbend(q, RADIUS))
        .collect();
    assert_eq!(definition.faces.len(), 6);
    for face in &definition.faces {
        let bound = bounds.faces[&face.key].to_f64_nearest();
        assert!(bound > 0.0 && bound <= 5e-7, "face {}: {bound:e}", face.key);
        // The source plane through the face's corners: the chart is affine,
        // so three corners fix it.
        let [outer] = face.loops.as_slice() else {
            panic!("a box face has one boundary");
        };
        let corner = |index: usize| {
            let trim = &outer[index];
            let edge = &definition.edges[trim.edge];
            let vertex =
                edge.vertices[usize::from(trim.sense == catallax_topology::Sense::Reversed)];
            (
                trim.uv[0].each_ref().map(Rational::to_f64_nearest),
                corners[vertex],
            )
        };
        let (uv0, p0) = corner(0);
        let (uv1, p1) = corner(1);
        let (uv3, p3) = corner(3);
        let (a, b) = (
            [uv1[0] - uv0[0], uv1[1] - uv0[1]],
            [uv3[0] - uv0[0], uv3[1] - uv0[1]],
        );
        let det = a[0] * b[1] - a[1] * b[0];
        assert!(det.abs() > 1.0, "face {}: corners in line", face.key);
        let source = |uv: [f64; 2]| -> [f64; 3] {
            let (du, dv) = (uv[0] - uv0[0], uv[1] - uv0[1]);
            let s = (du * b[1] - dv * b[0]) / det;
            let t = (a[0] * dv - a[1] * du) / det;
            std::array::from_fn(|i| p0[i] + s * (p1[i] - p0[i]) + t * (p3[i] - p0[i]))
        };
        let (uv2, _) = corner(2);
        let mut worst = 0.0_f64;
        for i in 0..=30 {
            for j in 0..=30 {
                // Skewed shares, so the locations miss the fit's nodes and
                // its eighths.
                let (s, t) = ((i as f64 / 30.0).powf(1.3), (j as f64 / 30.0).powf(0.8));
                let uv = [
                    uv0[0] + s * (uv2[0] - uv0[0]),
                    uv0[1] + t * (uv2[1] - uv0[1]),
                ];
                let fitted = middle(
                    &face
                        .surface
                        .evaluate(&ball(uv[0]), &ball(uv[1]), &dec)
                        .unwrap(),
                );
                worst = worst.max(distance(fitted, bend_at(source(uv), RADIUS)));
            }
        }
        println!(
            "face {}: bound {bound:e} mm, largest sampled error {worst:e} mm",
            face.key
        );
        assert!(
            worst <= bound + JUDGE,
            "face {}: {worst:e} over {bound:e}",
            face.key
        );
    }
    assert_eq!(definition.edges.len(), 12);
    for edge in &definition.edges {
        let bound = bounds.edges[&edge.key].to_f64_nearest();
        assert!(bound > 0.0 && bound <= 5e-7, "edge {}: {bound:e}", edge.key);
        let [t0, t1] = edge.parameters.each_ref().map(Rational::to_f64_nearest);
        let [p0, p1] = edge.vertices.map(|vertex| corners[vertex]);
        let mut worst = 0.0_f64;
        for i in 0..=200 {
            let share = (i as f64 / 200.0).powf(1.3);
            let fitted = middle(
                &edge
                    .curve
                    .evaluate(&ball(t0 + share * (t1 - t0)), &dec)
                    .unwrap()
                    .expect("a spline evaluates"),
            );
            let source = std::array::from_fn(|c| p0[c] + share * (p1[c] - p0[c]));
            worst = worst.max(distance(fitted, bend_at(source, RADIUS)));
        }
        assert!(
            worst <= bound + JUDGE,
            "edge {}: {worst:e} over {bound:e}",
            edge.key
        );
    }
}

/// A rod of radius 3 and height 40, 8 from the z axis, twisted about it.
fn twisted_rod(angle: &str) -> Recipe {
    recipe(
        json!({"id": "rod", "op": "cylinder", "radius": "3", "height": "40",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["8", "0", "0"]}}),
        json!({"id": "twisted", "op": "twist", "body": "rod",
            "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
            "angle": angle, "length": "40"}),
    )
}

/// Curved input: a rod beside the twist axis. Its caps are planes with
/// circular rims, and its wall is a cylinder closed by a seam.
#[test]
fn a_twisted_rod_builds_with_proved_bounds_and_exports() {
    let (body, step, _) = built(&twisted_rod("15"));
    assert_eq!(body.definition().faces.len(), 3);
    assert!(
        body.definition()
            .faces
            .iter()
            .all(|face| matches!(face.surface, Surface::BSpline(_)))
    );
    assert!(
        body.definition()
            .edges
            .iter()
            .all(|edge| matches!(edge.curve, Curve::BSpline(_)))
    );
    keep("twisted-rod.step", &step);
}

/// Curved input with holes in faces: a plate drilled through and bent
/// across the hole. The hole's wall is a cylinder and its rims are circles
/// inside planar faces.
#[test]
fn a_drilled_plate_bends_with_proved_bounds_and_exports() {
    let drilled = Recipe::parse(
        &json!({"format": "catallax-recipe/5", "name": "drilled plate", "result": "bent",
            "steps": [
                {"id": "plate", "op": "block", "size": ["30", "20", "2"],
                 "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-15", "0", "19"]}},
                {"id": "drill", "op": "cylinder", "radius": "3", "height": "6",
                 "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "10", "17"]}},
                {"id": "drilled", "op": "boolean", "kind": "subtract", "target": "plate",
                 "tool": "drill"},
                {"id": "bent", "op": "bend", "body": "drilled",
                 "axis": {"point": ["0", "0", "0"], "direction": ["1", "0", "0"]},
                 "toward": ["0", "0", "1"], "radius": "20"}]})
        .to_string(),
    )
    .unwrap();
    let (body, step, _) = built(&drilled);
    assert_eq!(body.definition().faces.len(), 7);
    keep("bent-drilled.step", &step);
}

/// A numerical source: the twisted bar, bent. The second warp refits the
/// first one's splines, knot for knot.
#[test]
fn a_twisted_bar_bends() {
    let mut text: Value = serde_json::from_str(&twisted_bar("90").to_text()).unwrap();
    text["steps"].as_array_mut().unwrap().push(
        json!({"id": "bent", "op": "bend", "body": "twisted",
            "axis": {"point": ["0", "-60", "0"], "direction": ["1", "0", "0"]},
            "toward": ["0", "1", "0"], "radius": "60"}),
    );
    text["result"] = json!("bent");
    let recipe = Recipe::parse(&text.to_string()).unwrap();
    let (body, step, _) = built(&recipe);
    assert_eq!(body.definition().faces.len(), 6);
    assert_eq!(body.definition().edges.len(), 12);
    keep("twisted-bent.step", &step);
}

/// The bent bar's map: its axis goes along x through (0, -60, 0).
fn bent_bar(p: [f64; 3]) -> [f64; 3] {
    let (sine, cosine) = (p[2] / 60.0).sin_cos();
    [p[0], (p[1] + 60.0) * cosine - 60.0, (p[1] + 60.0) * sine]
}

/// A twisted bar cut by a tool, then bent: every corner of the cut bar goes where the
/// bend takes it.
fn cut_and_bent(name: &str, tool: Value, faces: usize) {
    let mut text: Value = serde_json::from_str(&twisted_bar("90").to_text()).unwrap();
    text["steps"].as_array_mut().unwrap().extend([
        tool,
        json!({"id": "cut", "op": "boolean", "kind": "subtract",
            "target": "twisted", "tool": "tool"}),
        json!({"id": "bent", "op": "bend", "body": "cut",
            "axis": {"point": ["0", "-60", "0"], "direction": ["1", "0", "0"]},
            "toward": ["0", "1", "0"], "radius": "60"}),
    ]);
    let result = |text: &mut Value, id: &str| {
        text["result"] = json!(id);
        Recipe::parse(&text.to_string()).unwrap()
    };
    let (cut, _) = build(&result(&mut text, "cut"));
    let EvaluationOutcome::Tolerant(cut) = cut.unwrap() else {
        panic!("{name}: a cut of a refitted body is a body within a tolerance");
    };
    let (bent, work) = build(&result(&mut text, "bent"));
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Tolerant(bent) = bent.unwrap() else {
        panic!("{name}: the bend of a body within a tolerance is one too");
    };
    // The faces keep the names of the cut: a warp makes no faces of its own.
    for origins in bent.face_origins().values() {
        assert!(!origins.is_empty(), "{name}");
        assert!(origins.iter().all(|o| o.step.as_str() != "bent"), "{name}");
    }
    let [(before, _), (after, found)] = [cut.opened(), bent.opened()].map(|opened| {
        let dec = &mut Decider::default();
        let step = StepId::new("read").unwrap();
        let solid = EditSolid::of_opened(opened, &step, None, dec).unwrap();
        let (model, body) = solid.to_model(dec).unwrap();
        let places: Vec<[f64; 3]> = (model.vertices_of_body(body).into_iter())
            .map(|id| {
                let p = model.geom().position(model.vertex(id).point);
                [&p.x, &p.y, &p.z].map(|x| x.plain_rational().unwrap().to_f64_nearest())
            })
            .collect();
        (places, model.faces_of_body(body).len())
    });
    assert_eq!(found, faces, "{name}");
    for corner in before.into_iter().map(bent_bar) {
        let off = |p: &[f64; 3]| (0..3).map(|i| (p[i] - corner[i]).powi(2)).sum::<f64>();
        let nearest = after.iter().map(off).fold(f64::INFINITY, f64::min).sqrt();
        assert!(nearest <= 1e-5, "{name}: {corner:?} is {nearest:e} off");
    }
    keep(&format!("{name}.step"), bent.step_bytes().unwrap());
}

/// A step across the bar's top: every face it cuts is a refitted one.
#[test]
fn a_twisted_bar_bends_after_a_cut() {
    let tool = json!({"id": "tool", "op": "block", "size": ["20", "10", "30"],
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-10", "1", "80"]}});
    cut_and_bent("twisted-cut-bent", tool, 8);
}

/// A blind hole on the slant into the bar's flat end: its rim is an ellipse.
#[test]
fn a_twisted_bar_bends_after_a_slanted_hole() {
    let tool = json!({"id": "tool", "op": "cylinder", "radius": "3/2", "height": "20",
        "pose": {"rotation": ["60/61", "11/61", "0", "0"], "translation": ["0", "1", "92"]}});
    cut_and_bent("twisted-drilled-bent", tool, 8);
}

/// An exact spline face: a prism under a Bezier arch. Its arched wall is a
/// spline surface, its arch edges are splines, and its caps are planes with
/// a spline rim. The gaps of the uses on the spline face come from the
/// kernel's edge prover.
#[test]
fn a_prism_under_a_bezier_arch_twists_and_bends() {
    let warped = |warp: Value| {
        let mut text: Value =
            serde_json::from_str(include_str!("fixtures/spline-face-offset.json")).unwrap();
        text["format"] = json!("catallax-recipe/5");
        let steps = text["steps"].as_array_mut().unwrap();
        steps.pop();
        steps.push(warp);
        Recipe::parse(&text.to_string()).unwrap()
    };
    let (twisted, step, _) = built(&warped(
        json!({"id": "result", "op": "twist", "body": "stock",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "angle": "30", "length": "4"}),
    ));
    assert_eq!(twisted.definition().faces.len(), 4);
    keep("twisted-arch.step", &step);
    let (bent, step, _) = built(&warped(
        json!({"id": "result", "op": "bend", "body": "stock",
        "axis": {"point": ["0", "-20", "0"], "direction": ["0", "0", "1"]},
        "toward": ["0", "1", "0"], "radius": "22"}),
    ));
    assert_eq!(bent.definition().faces.len(), 4);
    keep("bent-arch.step", &step);
}

/// The work of a build that is too large for the application's allowance,
/// printed for docs/evidence/p21-bend-twist.md.
fn measured(name: &str, recipe: &Recipe) {
    let (outcome, work) = with_operation_budget(2_000_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    });
    let EvaluationOutcome::Numerical(result) = outcome.unwrap() else {
        panic!("bend and twist build only as numerical geometry");
    };
    let body = result.body();
    let (step, export) = with_operation_budget(2_000_000_000, || {
        write_fitted(body, None, &mut Decider::default())
    });
    step.unwrap();
    println!(
        "{name}: {} faces, build work {}, export work {}, largest tolerance {:e} mm",
        body.definition().faces.len(),
        work.used,
        export.used,
        body.tolerances().largest_mm().to_f64_nearest(),
    );
    assert!(body.tolerances().largest_mm() <= body.tolerances().cap_mm);
}

/// A full turn of a cylinder wall under a sixty degree twist: about 12,800
/// cubic cells, whose chart admission takes most of the work.
#[test]
#[ignore = "about 190M work to build and 290M to export; run by hand for the evidence"]
fn a_rod_twisted_sixty_degrees_builds_outside_the_allowance() {
    measured("rod twisted 60 degrees", &twisted_rod("60"));
}

/// A numerical source with fitted faces: the pocket with its rim rounded by
/// the rolling ball, twisted. Every edge use takes the gap its source
/// states.
#[test]
#[ignore = "about 270M work to build and 330M to export; run by hand for the evidence"]
fn a_filleted_pocket_twists_outside_the_allowance() {
    let side =
        |step: &str, segment: &str| json!({"step": step, "role": {"side": {"segment": segment}}});
    let mut text: Value =
        serde_json::from_str(include_str!("fixtures/owner-curved-pocket.json")).unwrap();
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| json!({"between": [side("blank", blank), side("pocket-tool", tool)]}))
    .collect();
    text["format"] = json!("catallax-recipe/5");
    let steps = text["steps"].as_array_mut().unwrap();
    steps.push(
        json!({"id": "round", "op": "fillet", "body": "pocket", "radius": "1", "edges": rim}),
    );
    steps.push(json!({"id": "twisted", "op": "twist", "body": "round",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "angle": "10", "length": "50"}));
    text["result"] = json!("twisted");
    measured(
        "filleted pocket twisted",
        &Recipe::parse(&text.to_string()).unwrap(),
    );
}
