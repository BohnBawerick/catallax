//! Bend and twist (roadmap 3.4, RECIPE.md section 4.20) through the build the
//! application calls, `evaluate_incremental_outcome`: build, save, reopen,
//! edit and STEP.
//!
//! Set `CATALLAX_DEFORM_PROOF` to a directory to keep the STEP files for the
//! raw OpenCASCADE check in `tools/step-regressions/test_bend_twist.py`.
use catallax_features::model_body::ModelBody;
use catallax_features::{BuildError, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Ball, Decider, OperationWork, Rational, Real, with_operation_budget};
use catallax_recipe::{Recipe, StepId};
use catallax_shapes::{Curve, Surface};
use catallax_topology::numerical::{CopyRule, CopyTag, audit_traces};
use catallax_topology::{Edge, EdgeId, FaceId, Loop, Model, Sense, VertexId};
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

fn faces(body: &ModelBody) -> Vec<FaceId> {
    body.model().unwrap().faces_of_body(body.body().unwrap())
}

fn edges(body: &ModelBody) -> Vec<EdgeId> {
    body.model().unwrap().edges_of_body(body.body().unwrap())
}

fn surface(body: &ModelBody, face: FaceId) -> &Surface {
    body.model()
        .unwrap()
        .geom()
        .surface(body.model().unwrap().face(face).surface)
}

fn curve(body: &ModelBody, edge: EdgeId) -> &Curve {
    body.model()
        .unwrap()
        .geom()
        .curve(body.model().unwrap().edge(edge).curve)
}

/// Every use of an edge on a face of the body, with the edge.
fn uses(body: &ModelBody) -> Vec<(catallax_topology::CoedgeId, EdgeId)> {
    let model = body.model().unwrap();
    let loops = faces(body)
        .into_iter()
        .flat_map(|face| model.face(face).loops.clone());
    loops
        .flat_map(|boundary| match model.loop_(boundary) {
            Loop::Coedges(coedges) => coedges.clone(),
            Loop::Vertex(_) => panic!("a warped box has no point boundary"),
        })
        .map(|coedge| (coedge, model.coedge(coedge).edge))
        .collect()
}

/// The edge uses whose copy is derived: its bound is one the warp proved, not
/// a measurement.
fn proved_edge_uses(body: &ModelBody) -> usize {
    uses(body)
        .into_iter()
        .filter(|(coedge, _)| {
            let trace = body.model().unwrap().trace(*coedge);
            trace.is_some_and(|trace| matches!(trace.tag, CopyTag::Derived { .. }))
        })
        .count()
}

/// The widest tolerance an edge or a vertex of the body stores, in millimetres.
fn largest_mm(body: &ModelBody) -> Rational {
    let model: &Model = body.model().unwrap();
    let edges = edges(body).into_iter();
    let vertices = model.vertices_of_body(body.body().unwrap()).into_iter();
    edges
        .filter_map(|edge| model.edge(edge).tolerance.as_ref())
        .chain(vertices.filter_map(|vertex| model.vertex(vertex).tolerance.as_ref()))
        .map(|tolerance| tolerance.mm().clone())
        .max()
        .unwrap_or_else(Rational::zero)
}

/// The fitted result of a build, with the work of the build.
fn fitted(recipe: &Recipe) -> (Arc<ModelBody>, OperationWork) {
    let (outcome, work) = build(recipe);
    assert!(!work.exhausted, "{work:?}");
    let EvaluationOutcome::Model(result) = outcome.unwrap();
    assert!(
        result.checkpoint().is_none() && result.opened().is_none(),
        "a fitted body"
    );
    (result, work)
}

/// The admitted body, its STEP bytes, and the work of the build.
fn built(recipe: &Recipe) -> (Arc<ModelBody>, Vec<u8>, OperationWork) {
    let (body, work) = fitted(recipe);
    // The refit of every face and edge is proved within half of rule T2's
    // 1e-6 mm target, and every edge use stores a proved gap bound.
    let bounds = body.deform_bounds().expect("a warp states its bounds");
    let half_target = Rational::from_f64_exact(5e-7).unwrap();
    assert_eq!(bounds.faces.len(), faces(&body).len());
    assert_eq!(bounds.edges.len(), edges(&body).len());
    for face in faces(&body) {
        let bound = body.face_bound(face).expect("every face has a bound");
        assert!(*bound <= half_target, "face {face:?}");
    }
    for edge in edges(&body) {
        let bound = body.edge_bound(edge).expect("every edge has a bound");
        assert!(*bound <= half_target, "edge {edge:?}");
    }
    assert_eq!(
        proved_edge_uses(&body),
        uses(&body).len(),
        "every edge use states a proved bound"
    );
    // The kernel's own gap search, which shares nothing with the proof,
    // finds no use outside its stated bound.
    let audit = audit_traces(
        body.model().unwrap(),
        body.body().unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    assert_eq!(audit.len(), proved_edge_uses(&body));
    for row in &audit {
        assert_eq!(row.rule, CopyRule::WarpRefit);
        assert!(row.holds(), "{row:?}");
    }
    // The faces keep the stock's names: a warp makes no faces of its own.
    for face in faces(&body) {
        let origins = body.model().unwrap().face_origins(face);
        assert!(
            origins
                .iter()
                .all(|o| o.step.as_str() != recipe.result.as_str()),
            "{origins:?}"
        );
        assert!(!origins.is_empty());
    }
    let (step, export) =
        with_operation_budget(100_000_000, || body.publish(&mut Decider::default()));
    assert!(!export.exhausted, "{export:?}");
    let step = step.unwrap();
    println!(
        "{}: build {work:?}, export {export:?}, largest tolerance {} mm, cap {} mm",
        recipe.result,
        largest_mm(&body).to_f64_nearest(),
        body.tolerance_mm().to_f64_nearest(),
    );
    (body, step.bytes, work)
}

fn keep(name: &str, bytes: &[u8]) {
    if let Some(directory) = std::env::var_os("CATALLAX_DEFORM_PROOF") {
        std::fs::write(std::path::Path::new(&directory).join(name), bytes).unwrap();
    }
}

fn place(body: &ModelBody, vertex: VertexId) -> [f64; 3] {
    let model = body.model().unwrap();
    let point = model.geom().position(model.vertex(vertex).point);
    [&point.x, &point.y, &point.z].map(|value: &Real| {
        let exact = value.as_rational().or_else(|| value.plain_rational());
        exact.expect("a warped corner is rational").to_f64_nearest()
    })
}

fn positions(body: &ModelBody) -> Vec<[f64; 3]> {
    let vertices = body.model().unwrap().vertices_of_body(body.body().unwrap());
    vertices.into_iter().map(|v| place(body, v)).collect()
}

/// Every expected corner is a vertex of the body, within `within` mm.
fn corners_match(body: &ModelBody, expected: &[[f64; 3]], within: f64) {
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
    assert_eq!(faces(&body).len(), 6);
    assert_eq!(edges(&body).len(), 12);
    assert!(work.used <= 20_000_000, "{work:?}");
    let cap = body.tolerance_mm().to_f64_nearest();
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
    assert_eq!(faces(&body).len(), 6);
    assert!(work.used <= 20_000_000, "{work:?}");
    let cap = body.tolerance_mm().to_f64_nearest();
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
    let (result, _) = fitted(&recipe);
    let model = result.model().unwrap();
    let dec = Decider::default();
    // Where each vertex was before the bend.
    let corners: std::collections::BTreeMap<VertexId, [f64; 3]> = model
        .vertices_of_body(result.body().unwrap())
        .into_iter()
        .map(|vertex| (vertex, unbend(place(&result, vertex), RADIUS)))
        .collect();
    let ends = |edge: &Edge| [edge.start.unwrap(), edge.end.unwrap()];
    assert_eq!(faces(&result).len(), 6);
    for face in faces(&result) {
        let bound = result.face_bound(face).unwrap().to_f64_nearest();
        assert!(bound > 0.0 && bound <= 5e-7, "face {face:?}: {bound:e}");
        // The source plane through the face's corners: the chart is affine,
        // so three corners fix it.
        let [boundary] = model.face(face).loops.as_slice() else {
            panic!("a box face has one boundary");
        };
        let Loop::Coedges(outer) = model.loop_(*boundary) else {
            panic!("a box face has edges");
        };
        // Where a use starts: in the face's chart, and before the bend.
        let corner = |index: usize| {
            let coedge = model.coedge(outer[index]);
            let edge = model.edge(coedge.edge);
            let range = model.edge_range(coedge.edge).unwrap();
            let along = coedge.sense == Sense::Same;
            let at = &range[usize::from(along != (edge.sense == Sense::Same))];
            let Some(catallax_topology::TracePath::Curve(copy)) =
                model.trace(outer[index]).map(|trace| &trace.path)
            else {
                panic!("a warped use has a copy of its own");
            };
            let uv = copy.evaluate(&Ball::from_rational(at, 128), &dec).unwrap();
            let uv = middle(&uv);
            ([uv[0], uv[1]], corners[&ends(edge)[usize::from(!along)]])
        };
        let (uv0, p0) = corner(0);
        let (uv1, p1) = corner(1);
        let (uv3, p3) = corner(3);
        let (a, b) = (
            [uv1[0] - uv0[0], uv1[1] - uv0[1]],
            [uv3[0] - uv0[0], uv3[1] - uv0[1]],
        );
        let det = a[0] * b[1] - a[1] * b[0];
        assert!(det.abs() > 1.0, "face {face:?}: corners in line");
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
                    &surface(&result, face)
                        .evaluate(&ball(uv[0]), &ball(uv[1]), &dec)
                        .unwrap(),
                );
                worst = worst.max(distance(fitted, bend_at(source(uv), RADIUS)));
            }
        }
        println!("face {face:?}: bound {bound:e} mm, largest sampled error {worst:e} mm");
        assert!(
            worst <= bound + JUDGE,
            "face {face:?}: {worst:e} over {bound:e}"
        );
    }
    assert_eq!(edges(&result).len(), 12);
    for id in edges(&result) {
        let bound = result.edge_bound(id).unwrap().to_f64_nearest();
        assert!(bound > 0.0 && bound <= 5e-7, "edge {id:?}: {bound:e}");
        let edge = model.edge(id);
        let range = model.edge_range(id).unwrap().each_ref();
        let [low, high] = range.map(Rational::to_f64_nearest);
        let [t0, t1] = if edge.sense == Sense::Same {
            [low, high]
        } else {
            [high, low]
        };
        let [p0, p1] = ends(edge).map(|vertex| corners[&vertex]);
        let mut worst = 0.0_f64;
        for i in 0..=200 {
            let share = (i as f64 / 200.0).powf(1.3);
            let fitted = middle(
                &curve(&result, id)
                    .evaluate(&ball(t0 + share * (t1 - t0)), &dec)
                    .unwrap()
                    .expect("a spline evaluates"),
            );
            let source = std::array::from_fn(|c| p0[c] + share * (p1[c] - p0[c]));
            worst = worst.max(distance(fitted, bend_at(source, RADIUS)));
        }
        assert!(
            worst <= bound + JUDGE,
            "edge {id:?}: {worst:e} over {bound:e}"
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
    assert_eq!(faces(&body).len(), 3);
    assert!(
        faces(&body)
            .into_iter()
            .all(|face| matches!(surface(&body, face), Surface::BSpline(_)))
    );
    assert!(
        edges(&body)
            .into_iter()
            .all(|edge| matches!(curve(&body, edge), Curve::BSpline(_)))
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
    assert_eq!(faces(&body).len(), 7);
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
    assert_eq!(faces(&body).len(), 6);
    assert_eq!(edges(&body).len(), 12);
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
    let EvaluationOutcome::Model(cut) = cut.unwrap();
    assert!(cut.opened().is_some(), "a file holds the body");
    let (bent, work) = build(&result(&mut text, "bent"));
    assert!(!work.exhausted, "{name}: {work:?}");
    let EvaluationOutcome::Model(bent) = bent.unwrap();
    assert!(bent.opened().is_some(), "a file holds the body");
    // The faces keep the names of the cut: a warp makes no faces of its own.
    for origins in bent.face_origins().values() {
        assert!(!origins.is_empty(), "{name}");
        assert!(origins.iter().all(|o| o.step.as_str() != "bent"), "{name}");
    }
    let [(before, _), (after, found)] =
        [cut.opened().unwrap(), bent.opened().unwrap()].map(|opened| {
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
    assert_eq!(faces(&twisted).len(), 4);
    keep("twisted-arch.step", &step);
    let (bent, step, _) = built(&warped(
        json!({"id": "result", "op": "bend", "body": "stock",
        "axis": {"point": ["0", "-20", "0"], "direction": ["0", "0", "1"]},
        "toward": ["0", "1", "0"], "radius": "22"}),
    ));
    assert_eq!(faces(&bent).len(), 4);
    keep("bent-arch.step", &step);
}

/// The work of a build that is too large for the application's allowance,
/// printed for docs/evidence/p21-bend-twist.md.
fn measured(name: &str, recipe: &Recipe) {
    let (outcome, work) = with_operation_budget(2_000_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    });
    let EvaluationOutcome::Model(body) = outcome.unwrap();
    assert!(
        body.checkpoint().is_none() && body.opened().is_none(),
        "a fitted body"
    );
    let (step, export) =
        with_operation_budget(2_000_000_000, || body.publish(&mut Decider::default()));
    step.unwrap();
    println!(
        "{name}: {} faces, build work {}, export work {}, largest tolerance {:e} mm",
        faces(&body).len(),
        work.used,
        export.used,
        largest_mm(&body).to_f64_nearest(),
    );
    assert!(largest_mm(&body) <= *body.tolerance_mm());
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

/// A thin wall is bent or twisted as long as its two sides are farther apart
/// than their tolerances, and refused as in every fitted body where not.
#[test]
fn a_thin_plate_twists_until_its_sides_touch() {
    let twisted = |thick: &str| {
        recipe(
            json!({"id": "plate", "op": "block", "size": ["100", "100", thick],
                "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}),
            json!({"id": "twisted", "op": "twist", "body": "plate",
                "axis": {"point": ["50", "50", "0"], "direction": ["1", "0", "0"]},
                "angle": "10", "length": "100"}),
        )
    };
    let (body, _) = fitted(&twisted("0.00001"));
    assert_eq!(faces(&body).len(), 6);
    let (outcome, work) = build(&twisted("0.0000004"));
    let BuildError::Geometry { refusal, .. } = outcome.unwrap_err() else {
        panic!("a geometric refusal: {work:?}");
    };
    assert_eq!(refusal.code, "numerical.tolerance-pair", "{refusal:?}");
}

/// A bend or a twist builds a fitted body, which is saved by `ModelBody::publish`: the exact
/// writer has no form for its surfaces. The file opens again with the volume the step keeps.
#[test]
fn a_bent_block_saves_a_file_that_opens_again() {
    // The neutral plane runs through the middle of the block, so the volume stays.
    let bent = recipe(
        json!({"id": "block", "op": "block", "size": ["50", "30", "25"],
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}),
        json!({"id": "bent", "op": "bend", "body": "block",
            "axis": {"point": ["25", "15", "-178.485932"], "direction": ["0", "1", "0"]},
            "toward": ["0", "0", "1"], "radius": "190.985932"}),
    );
    let (body, _) = fitted(&bent);
    let dec = &mut Decider::default();
    let bytes = body.publish(dec).unwrap().bytes;
    let step = StepId::new("part").unwrap();
    let opened = open_step(&bytes, &sha256_hex(&bytes), &step, Default::default(), dec).unwrap();
    let weight = weigh_opened(&opened, 0, 1e-9, dec).unwrap().0;
    assert!(
        (weight.volume.value - 37_500.0).abs() < 1e-3,
        "{}",
        weight.volume.value
    );
}
