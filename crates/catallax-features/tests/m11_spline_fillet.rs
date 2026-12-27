//! M11: a fillet on an edge between two spline faces of a loft. The M27
//! loft's first two side faces are bilinear patches; the ball rolls inside
//! the material between them, the fitted face is proved against the
//! rolling-ball definition, and the loft's caps cut it.

use std::num::NonZeroUsize;

use catallax_features::{
    BuildError, Built, ImportFiles, evaluate, evaluate_incremental_outcome, evaluate_with_files,
};
use catallax_import::sha256_hex;
use catallax_numbers::{Decider, Rational, Refusal, with_operation_budget};
use catallax_recipe::{Recipe, Role};
use catallax_shapes::{Curve, SplineSupport, Surface};
use catallax_topology::{EdgeId, FaceId, Loop};
use serde_json::{Value, json};

/// The M10 application allowance.
const ALLOWANCE: u64 = 20_000_000;

fn q(value: &str) -> Rational {
    Rational::parse(value).unwrap()
}

fn polygon(prefix: &str, points: &[(&str, &str)]) -> Value {
    json!(
        points
            .iter()
            .enumerate()
            .map(|(i, (x, y))| json!({"kind":"line","id":format!("{prefix}_{i}"),"to":[x,y]}))
            .collect::<Vec<_>>()
    )
}

/// The ruled loft from the square of half-width 1 at height 0 to the
/// quadrilateral `(1,0), (0,2), (-2,0), (0,-1)` at height 2, rounded along
/// the edge between its first two sides, `(1, -1 + h, 2h)`.
fn recipe(radius: &str) -> Recipe {
    let bottom = polygon("a", &[("1", "-1"), ("1", "1"), ("-1", "1"), ("-1", "-1")]);
    let top = polygon("b", &[("1", "0"), ("0", "2"), ("-2", "0"), ("0", "-1")]);
    let section = |i: usize, height: &str, loops: Value| {
        json!({"id":format!("section{i}"),"op":"sketch",
            "plane":{"rotation":["1","0","0","0"],"translation":["0","0",height]},
            "loops":[loops]})
    };
    let side = |segment: &str| json!({"step":"loft","role":{"side":{"segment":segment}}});
    let value = json!({
        "format":"catallax-recipe/5","name":"m11 loft fillet",
        "steps":[
            section(0, "0", bottom),
            section(1, "2", top),
            {"id":"loft","op":"loft","shape":"ruled","sections":[
                {"profile":"section0","start":["a_0"]},
                {"profile":"section1","start":["b_0"]}]},
            {"id":"round","op":"fillet","body":"loft","radius":radius,
             "edges":[{"between":[side("a_0"), side("a_1")]}]}
        ],
        "result":"round"
    });
    Recipe::parse(&value.to_string()).unwrap()
}

/// The loft rounded at the first edge, then at the next, between its second
/// and third sides.
fn twice(radius: &str) -> Recipe {
    let mut value = serde_json::to_value(recipe(radius)).unwrap();
    let side = |segment: &str| json!({"step":"loft","role":{"side":{"segment":segment}}});
    value["steps"].as_array_mut().unwrap().push(json!(
        {"id":"again","op":"fillet","body":"round","radius":radius,
         "edges":[{"between":[side("a_1"), side("a_2")]}]}));
    value["result"] = json!("again");
    Recipe::parse(&value.to_string()).unwrap()
}

fn build(radius: &str) -> (Built, u64) {
    let (built, work) = with_operation_budget(ALLOWANCE, || {
        evaluate(&recipe(radius), &mut Decider::default())
    });
    assert!(!work.exhausted, "{} units", work.used);
    (built.unwrap(), work.used)
}

/// The body exactly: each face's origins, surface kind and loop of edge names
/// and senses, each edge's curve and exact end points, and the fillet
/// carrier's knots, controls and weights.
fn signature(built: &Built) -> Vec<String> {
    let model = &built.model;
    let body = built.result;
    let mut out = Vec::new();
    for face in model.faces_of_body(body) {
        let f = model.face(face);
        let surface = model.geom().surface(f.surface);
        let mut line = format!("face {:?} {:?}", model.face_origins(face), f.sense);
        if let Surface::BSpline(SplineSupport::SplineFillet(fillet)) = surface {
            let carrier = fillet.carrier();
            line += &format!(
                " fillet {:?} {:?} {:?}",
                carrier.knots(),
                carrier.controls(),
                carrier.weights()
            );
        }
        for lp in &f.loops {
            if let Loop::Coedges(cs) = model.loop_(*lp) {
                for c in cs {
                    let coedge = model.coedge(*c);
                    line += &format!(
                        " {:?}{:?}",
                        model.edge_name(body, coedge.edge),
                        coedge.sense
                    );
                }
            }
        }
        out.push(line);
    }
    for edge in model.edges_of_body(body) {
        let e = model.edge(edge);
        let ends: Vec<String> = [e.start, e.end]
            .into_iter()
            .flatten()
            .map(|v| format!("{:?}", model.geom().position(model.vertex(v).point)))
            .collect();
        let curve = match model.geom().curve(e.curve) {
            Curve::BSpline(curve) => format!(
                "bspline {:?} {:?} {:?}",
                curve.knots(),
                curve.controls().collect::<Vec<_>>(),
                curve.weights().collect::<Vec<_>>()
            ),
            Curve::Intersection(_) => "intersection".into(),
            other => format!("{other:?}"),
        };
        out.push(format!(
            "edge {:?} {:?} {curve} {ends:?}",
            model.edge_name(body, edge),
            e.sense
        ));
    }
    out
}

/// Every face's origins and every edge's name, sorted.
fn names(built: &Built) -> (Vec<String>, Vec<String>) {
    let model = &built.model;
    let mut faces: Vec<String> = model
        .faces_of_body(built.result)
        .into_iter()
        .flat_map(|face| model.face_origins(face).iter().map(|o| format!("{o:?}")))
        .collect();
    faces.sort();
    let mut edges: Vec<String> = model
        .edges_of_body(built.result)
        .into_iter()
        .map(|edge| format!("{:?}", model.edge_name(built.result, edge)))
        .collect();
    edges.sort();
    (faces, edges)
}

/// A bound in millimetres, rounded up to whole nanometres.
fn nanometres(upper: &Rational) -> i64 {
    (upper * &q("1000000")).ceil().to_string().parse().unwrap()
}

/// The faces using an edge.
fn users(built: &Built, edge: EdgeId) -> Vec<FaceId> {
    let model = &built.model;
    model
        .faces_of_body(built.result)
        .into_iter()
        .filter(|face| {
            model.face(*face).loops.iter().any(|lp| {
                matches!(model.loop_(*lp), Loop::Coedges(cs)
                    if cs.iter().any(|c| model.coedge(*c).edge == edge))
            })
        })
        .collect()
}

/// The edge is replaced by a proved fillet face. Its rails trim the two
/// side faces, and each cap gains the cut that joins the rails at its
/// height. Returns the fit's spans and its bound in nanometres, rounded up.
fn rounded(built: &Built) -> (usize, i64) {
    let model = &built.model;
    assert_eq!(model.check(built.result), vec![]);
    // Six loft faces and the blend; one edge became two rails and two cuts,
    // and its two vertices became four rail points.
    let faces = model.faces_of_body(built.result);
    let edges = model.edges_of_body(built.result);
    assert_eq!((faces.len(), edges.len()), (7, 15));
    let blends: Vec<FaceId> = faces
        .iter()
        .copied()
        .filter(|face| {
            model
                .face_origins(*face)
                .iter()
                .any(|origin| matches!(origin.role, Role::Blend { .. }))
        })
        .collect();
    let [blend] = blends[..] else {
        panic!("one blend face, not {}", blends.len());
    };
    let Surface::BSpline(SplineSupport::SplineFillet(fillet)) =
        model.geom().surface(model.face(blend).surface)
    else {
        panic!("the blend is a spline fillet face");
    };
    let Loop::Coedges(boundary) = model.loop_(model.face(blend).loops[0]) else {
        panic!("the blend has an edge loop");
    };
    assert_eq!(model.face(blend).loops.len(), 1);
    let (mut rails, mut cuts) = (0, Vec::new());
    for coedge in boundary {
        let edge = model.coedge(*coedge).edge;
        let others: Vec<FaceId> = users(built, edge)
            .into_iter()
            .filter(|face| *face != blend)
            .collect();
        let [other] = others[..] else {
            panic!("each blend edge has one other face");
        };
        match (
            model.geom().curve(model.edge(edge).curve),
            model.geom().surface(model.face(other).surface),
        ) {
            (
                Curve::BSpline(_),
                Surface::BSpline(SplineSupport::RationalAtlas(_) | SplineSupport::RationalPatch(_)),
            ) => rails += 1,
            (Curve::Intersection(_), Surface::Plane(_)) => {
                // Both ends of a cut lie exactly on its cap.
                let e = model.edge(edge);
                let heights: Vec<Rational> = [e.start, e.end]
                    .into_iter()
                    .map(|v| {
                        let p = model.geom().position(model.vertex(v.unwrap()).point);
                        p.z.as_rational().expect("an exact rail point")
                    })
                    .collect();
                assert_eq!(heights[0], heights[1]);
                cuts.push(heights[0].clone());
            }
            other => panic!("unexpected blend boundary {other:?}"),
        }
    }
    cuts.sort();
    assert_eq!((rails, cuts), (2, vec![q("0"), q("2")]));
    (fillet.spans(), nanometres(&fillet.bound().upper))
}

#[test]
fn m27_loft_edge_is_rounded_between_its_caps() {
    let (built, used) = build("1/10");
    println!("M11 loft fillet work: {used}");
    // The loft's charts run `u` over a quarter of the profile each, so the
    // fit differs from the shapes tests' unit charts: 18 spans and a bound
    // of 59 nm, rounded up.
    assert_eq!(rounded(&built), (18, 59));
}

/// The second round of [`twice`]: its failing step, its whole refusal record
/// and the work used.
fn second_round(radius: &str) -> (String, Refusal, u64) {
    let (result, work) = with_operation_budget(ALLOWANCE, || {
        evaluate(&twice(radius), &mut Decider::default())
    });
    let Err(BuildError::Geometry { step, refusal }) = result else {
        panic!("the second round must refuse, not {:?}", result.map(|_| ()));
    };
    (step.as_str().to_owned(), refusal, work.used)
}

/// The same body at 1, 2 and 4 workers and the default: its exact
/// signature, names and work, and the second round's whole refusal record and
/// work. The names are unchanged under a radius edit.
#[test]
fn m27_loft_fillet_matrix_and_radius_edit() {
    catallax_numbers::set_run_ahead_wait(true);
    let mut first: Option<(Vec<String>, Vec<String>, u64)> = None;
    let mut body: Option<Vec<String>> = None;
    let mut refused: Option<(String, Refusal, u64)> = None;
    for threads in [Some(1), Some(2), Some(4), None] {
        catallax_numbers::set_threads(threads.and_then(NonZeroUsize::new));
        let (built, used) = build("1/10");
        let (faces, edges) = names(&built);
        let exact = signature(&built);
        let again = second_round("1/10");
        match (&first, &body, &refused) {
            (Some(seen), Some(exactly), Some(refusal)) => {
                assert_eq!(seen, &(faces, edges, used), "{threads:?} workers");
                assert!(exactly == &exact, "{threads:?} workers: the body differs");
                assert_eq!(refusal, &again, "{threads:?} workers: the refusal differs");
            }
            _ => {
                first = Some((faces, edges, used));
                body = Some(exact);
                refused = Some(again);
            }
        }
    }
    let (built, used) = build("3/32");
    let model = &built.model;
    let fillet = model
        .faces_of_body(built.result)
        .into_iter()
        .find_map(
            |face| match model.geom().surface(model.face(face).surface) {
                Surface::BSpline(SplineSupport::SplineFillet(fillet)) => Some(fillet.clone()),
                _ => None,
            },
        )
        .expect("a fillet face");
    let edit = (fillet.spans(), nanometres(&fillet.bound().upper));
    println!("M11 loft fillet at radius 3/32: {used} units, {edit:?}");
    assert!(edit.1 <= 100);
    let (faces, edges, _) = first.unwrap();
    assert_eq!(names(&built), (faces, edges));
}

/// A second round on a face the first round trimmed is refused: the face is
/// no longer its whole patch, so a rail inside the patch's rectangle is not
/// proved inside the face.
#[test]
fn a_face_trimmed_by_an_earlier_round_is_refused() {
    let (step, refusal, _) = second_round("1/10");
    assert_eq!(
        (step.as_str(), refusal.code, refusal.detail.as_str()),
        (
            "again",
            "fillet.unsupported-spline",
            "a spline fillet's side face must be its whole patch, with no other trims; \
             maximum unknown"
        )
    );
}

/// A rounded loft written to STEP: the fillet carrier, the trimmed patch
/// faces with their rails' exact chart curves, and both cuts written as the
/// carrier composed with a chart curve, within the requested tolerance and
/// under the seam contract. The file goes to `out` when that variable is set.
fn written(built: &Built, label: &str, out: &str) {
    let mut bytes = Vec::new();
    let (report, work) = with_operation_budget(ALLOWANCE, || {
        catallax_step::write_step(
            &built.model,
            &[built.result],
            &catallax_step::StepOptions::default(),
            &mut Decider::default(),
            &mut bytes,
        )
    });
    let report = report.expect("a STEP file").value;
    println!(
        "{label}: {} bytes, {} faces, {} edges, {} approximated curves, deviation {:.4} nm, {} units",
        bytes.len(),
        report.faces,
        report.edges,
        report.approximated_curves,
        (&report.max_deviation * &q("1000000")).to_f64_nearest(),
        work.used
    );
    if let Some(path) = std::env::var_os(out) {
        std::fs::write(path, &bytes).unwrap();
    }
    assert_eq!(
        (report.faces, report.edges, report.approximated_curves),
        (7, 15, 2)
    );
    assert!(report.max_deviation <= catallax_step::StepOptions::default().curve_tolerance);
    // Every edge of every curved face carries its chart curve there.
    catallax_step::check_seams(&bytes).expect("the seam contract");
}

#[test]
fn m27_loft_fillet_writes_step() {
    let (built, _) = build("1/10");
    written(&built, "M11 loft fillet STEP", "CATALLAX_M11_STEP_OUT");
}

/// The M27 loft as OpenCASCADE writes it: four bilinear B-spline side faces
/// between two planes. The importer's tests share the file.
const OCCT_LOFT: &[u8] = include_bytes!("../../catallax-import/tests/fixtures/m27-loft-occt.step");

/// The OpenCASCADE loft imported and rounded along the edge `(1, -1 + h, 2h)`,
/// between the side faces the file names `#277` and `#17`.
fn imported(radius: &str) -> (Built, u64) {
    let hash = sha256_hex(OCCT_LOFT);
    let face = |key: &str| json!({"step":"part","role":{"imported":{"key":key}}});
    let value = json!({
        "format":"catallax-recipe/5","name":"m11 imported fillet",
        "steps":[
            {"id":"part","op":"import_step","file":{"name":"m27-loft-occt.step","sha256":hash},
             "pose":{"rotation":["1","0","0","0"],"translation":["0","0","0"]}},
            {"id":"round","op":"fillet","body":"part","radius":radius,
             "edges":[{"between":[face("#277"), face("#17")]}]}
        ],
        "result":"round"
    });
    let recipe = Recipe::parse(&value.to_string()).unwrap();
    let files = ImportFiles::from([(hash, OCCT_LOFT)]);
    let (built, work) = with_operation_budget(ALLOWANCE, || {
        evaluate_with_files(&recipe, &files, &mut Decider::default())
    });
    assert!(!work.exhausted, "{} units", work.used);
    (built.unwrap(), work.used)
}

/// The same edge on the imported part: the importer proves that its spline
/// faces meet only along their edges, and the fillet rounds the edge between
/// two of them as on the loft body.
#[test]
fn occt_loft_edge_is_rounded_between_its_caps() {
    let (built, used) = imported("1/10");
    println!("M11 imported fillet work: {used}");
    // The file's charts are its own, so the fit differs from the loft
    // body's: 18 spans and a bound of 25 nm, rounded up.
    assert_eq!(rounded(&built), (18, 25));
}

/// The imported part's rounded body is the same at 1, 2 and 4 workers and
/// the default: its exact signature, names and work. A radius edit keeps
/// every name.
#[test]
fn occt_loft_fillet_matrix_and_radius_edit() {
    catallax_numbers::set_run_ahead_wait(true);
    type Run = (Vec<String>, (Vec<String>, Vec<String>), u64);
    let mut first: Option<Run> = None;
    for threads in [Some(1), Some(2), Some(4), None] {
        catallax_numbers::set_threads(threads.and_then(NonZeroUsize::new));
        let (built, used) = imported("1/10");
        let run = (signature(&built), names(&built), used);
        match &first {
            Some(seen) => assert!(seen == &run, "{threads:?} workers: the body differs"),
            None => first = Some(run),
        }
    }
    let (built, used) = imported("3/32");
    let edit = rounded(&built);
    println!("M11 imported fillet at radius 3/32: {used} units, {edit:?}");
    assert!(edit.1 <= 100);
    assert_eq!(names(&built), first.unwrap().1);
}

#[test]
fn occt_loft_fillet_writes_step() {
    let (built, _) = imported("1/10");
    written(
        &built,
        "M11 imported fillet STEP",
        "CATALLAX_M11_IMPORTED_STEP_OUT",
    );
}

fn point_queries() -> Vec<(String, u64, bool)> {
    use catallax_boolean::Containment;
    use catallax_numbers::Outcome;
    use catallax_shapes::Point3;
    let mut records = Vec::new();
    for (label, (mut built, _)) in [("loft", build("1/10")), ("import", imported("1/10"))] {
        for coordinates in [
            ["0", "0", "1"],
            ["4", "0", "1"],
            ["1", "-1/2", "1"],
            ["0", "0", "0"],
            ["19/20", "-1/2", "1"],
            ["99/100", "-1/2", "1"],
        ] {
            let [x, y, z] = coordinates.map(|v| q(v).into());
            let point = Point3::new(x, y, z);
            let (answer, work) = with_operation_budget(ALLOWANCE, || {
                catallax_boolean::classify_point(
                    &mut built.model,
                    built.result,
                    &point,
                    &mut Decider::default(),
                )
            });
            println!("{label} {coordinates:?}: {answer:?}, {} units", work.used);
            match coordinates {
                ["0", "0", "1"] | ["19/20", "-1/2", "1"] => assert!(
                    matches!(answer, Outcome::Proven(Containment::Inside)),
                    "{answer:?}"
                ),
                ["4", "0", "1"] | ["1", "-1/2", "1"] | ["99/100", "-1/2", "1"] => assert!(
                    matches!(answer, Outcome::Proven(Containment::Outside)),
                    "{answer:?}"
                ),
                ["0", "0", "0"] => {
                    assert!(matches!(answer, Outcome::ProvenCoincident(_)), "{answer:?}")
                }
                _ => {}
            }
            records.push((
                format!("{label} {coordinates:?}: {answer:?}"),
                work.used,
                work.exhausted,
            ));
        }
        let faces = built.model.faces_of_body(built.result);
        let blend = faces
            .iter()
            .find_map(
                |face| match built.model.geom().surface(built.model.face(*face).surface) {
                    Surface::BSpline(SplineSupport::SplineFillet(fillet)) => {
                        Some((*face, fillet.clone()))
                    }
                    _ => None,
                },
            )
            .unwrap();
        let tau = blend.1.nodes().find(|tau| **tau > q("1/2")).unwrap();
        let rail = blend.1.rail_point(0, tau).unwrap();
        let mut members = 0;
        for face in faces {
            let (answer, work) = with_operation_budget(ALLOWANCE, || {
                catallax_boolean::face_contains(
                    &mut built.model,
                    face,
                    &rail,
                    &mut Decider::default(),
                )
            });
            println!("{label} rail on {face:?}: {answer:?}, {} units", work.used);
            members += usize::from(answer.as_ref().is_ok_and(|member| *member));
            assert!(answer.is_ok(), "{answer:?}");
            records.push((
                format!("{label} rail on {face:?}: {answer:?}"),
                work.used,
                work.exhausted,
            ));
        }
        assert_eq!(members, 2, "one support face and the blend");
    }
    records
}

#[test]
fn m11_point_queries_match_at_one_two_and_four_workers() {
    catallax_numbers::set_run_ahead_wait(true);
    let mut first = None;
    for threads in [1, 2, 4] {
        catallax_numbers::set_threads(NonZeroUsize::new(threads));
        let records = point_queries();
        if let Some(first) = &first {
            assert_eq!(first, &records, "{threads} workers");
        } else {
            first = Some(records);
        }
    }
    catallax_numbers::set_threads(None);
}

fn smooth_recipe() -> Recipe {
    let mut value = serde_json::to_value(recipe("1/10")).unwrap();
    let steps = value["steps"].as_array_mut().unwrap();
    let mut middle = steps[0].clone();
    middle["id"] = json!("middle");
    middle["plane"]["translation"][2] = json!("1");
    middle["loops"] = json!([polygon(
        "m",
        &[
            ("5/4", "-1/2"),
            ("1/2", "3/2"),
            ("-3/2", "1/2"),
            ("-1/2", "-1")
        ]
    )]);
    steps[2]["shape"] = json!("smooth");
    steps[2]["sections"]
        .as_array_mut()
        .unwrap()
        .insert(1, json!({"profile":"middle","start":["m_0"]}));
    steps.insert(2, middle);
    Recipe::parse(&value.to_string()).unwrap()
}

#[test]
fn retained_side_at_the_slot_station_has_one_owned_seam_crossing() {
    let mut value = serde_json::to_value(smooth_recipe()).unwrap();
    value["steps"].as_array_mut().unwrap().pop();
    value["result"] = json!("loft");
    let mut dec = Decider::default();
    let built = evaluate(&Recipe::parse(&value.to_string()).unwrap(), &mut dec).unwrap();
    let model = &built.model;
    let side = model
        .faces_of_body(built.result)
        .into_iter()
        .find(|id| format!("{id:?}") == "#10")
        .unwrap();
    let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
        model.geom().surface(model.face(side).surface)
    else {
        panic!("the smooth loft side must retain its source atlas");
    };
    let mut crossings = Vec::new();
    for y in ["-3/5", "-1/10"] {
        let point = |x| catallax_shapes::Point3::new(q(x).into(), q(y).into(), q("1").into());
        crossings.extend(
            atlas
                .segment_crossings(&point("7/10"), &point("9/5"), &mut dec)
                .unwrap(),
        );
    }
    assert_eq!(crossings.len(), 1);
    assert_eq!(crossings[0].preimages.len(), 2);
}

/// The rounded smooth loft with a block cut across its two-chart side, the
/// side's chart seam and the blend.
fn slot_recipe() -> Recipe {
    let mut value = serde_json::to_value(smooth_recipe()).unwrap();
    value["steps"].as_array_mut().unwrap().extend([
        json!({"id":"tool","op":"block","size":["1.1","0.5","0.5"],
            "pose":{"rotation":["1","0","0","0"],"translation":["0.7","-0.6","0.75"]}}),
        json!({"id":"slot","op":"boolean","kind":"subtract","target":"round","tool":"tool"}),
    ]);
    value["result"] = json!("slot");
    Recipe::parse(&value.to_string()).unwrap()
}

/// The slot is cut and published: a closed body that keeps every face of
/// the round under its key and origins, with the blend in two parts and the
/// tool's faces inside the round, every new edge proved under the round's
/// cap, and a STEP file that reads back as the body.
#[test]
fn a_slot_across_the_rounded_loft_seam_is_cut_and_published() {
    use catallax_features::EvaluationOutcome;
    use catallax_topology::numerical::tolerance::EntityKind;
    let (round, _) = with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(
            &smooth_recipe(),
            None,
            &ImportFiles::default(),
            &mut Decider::default(),
        )
    });
    let EvaluationOutcome::Numerical(round) = round.unwrap() else {
        panic!("the round is numerical");
    };
    let slot = |workers: usize| {
        catallax_numbers::set_threads(NonZeroUsize::new(workers));
        let run = with_operation_budget(100_000_000, || {
            evaluate_incremental_outcome(
                &slot_recipe(),
                None,
                &ImportFiles::default(),
                &mut Decider::default(),
            )
        });
        catallax_numbers::set_threads(None);
        run
    };
    let (outcome, work) = slot(1);
    let outcome = outcome.unwrap_or_else(|error| panic!("{error:?}, {work:?}"));
    assert!(!work.exhausted, "{work:?}");
    println!(
        "slot: {} of 100,000,000 units, {} to spare",
        work.used,
        100_000_000 - work.used
    );
    let EvaluationOutcome::Numerical(cut) = outcome else {
        panic!("a cut of a body with tolerant entities stays one");
    };
    let body = cut.body();
    let cut_origins = cut.face_origins().clone();
    assert_eq!(body.topology_faults(), Vec::new());
    for (key, origins) in round.face_origins() {
        assert_eq!(cut.face_origins().get(key), Some(origins), "{key}");
    }
    let made: Vec<&String> = cut
        .face_origins()
        .iter()
        .filter(|(_, origins)| origins.iter().any(|origin| origin.step.as_str() == "tool"))
        .map(|(key, _)| key)
        .collect();
    let parts: Vec<&String> = cut
        .face_origins()
        .keys()
        .filter(|key| !round.face_origins().contains_key(*key) && !made.contains(key))
        .collect();
    println!("faces of the tool {made:?}, further parts {parts:?}");
    assert_eq!(made.len(), 5, "{made:?}");
    assert_eq!(parts, ["round/blend/#20/slot/1"]);
    assert_eq!(
        cut.face_origins().get(parts[0].as_str()),
        round.face_origins().get("round/blend/#20")
    );
    assert_eq!(body.counts().faces, cut.face_origins().len());
    let cap = round.body().options().tolerance_mm.clone();
    for edge in &body.definition().edges {
        if let Some(stored) = body.stored_tolerance(EntityKind::Edge, &edge.key) {
            assert!(stored.mm() <= &cap, "{} stores {}", edge.key, stored.mm());
        }
        if edge.key.starts_with("slot/c") {
            assert!(
                body.evidence().checks().iter().any(|check| matches!(
                    check,
                    catallax_numbers::NumericalCheck::Passed { name, scope }
                        if name == "edge.whole-range-gap" && scope == &edge.key
                )),
                "{} has no proof",
                edge.key
            );
        }
    }
    let (written, export) = with_operation_budget(100_000_000, || {
        let mut dec = Decider::default();
        let written = catallax_step::numerical::build(body, &Default::default(), &mut dec)?;
        if let Some(path) = std::env::var_os("CATALLAX_M11_SLOT_STEP_OUT") {
            std::fs::write(path, written.bytes()).unwrap();
        }
        written.check_written(written.bytes(), &mut dec)?;
        Ok::<_, catallax_numbers::Refusal>(written.bytes().to_vec())
    });
    assert!(!export.exhausted, "{export:?}");
    let written = written.unwrap();
    println!("slot STEP: {} bytes, {} units", written.len(), export.used);
    // Four workers give the same body, work and file.
    let (again, again_work) = slot(4);
    let EvaluationOutcome::Numerical(again) = again.unwrap() else {
        panic!("a cut of a body with tolerant entities stays one");
    };
    assert_eq!(again_work.used, work.used);
    assert_eq!(again.face_origins(), &cut_origins);
    let bytes =
        catallax_step::numerical::build(again.body(), &Default::default(), &mut Decider::default())
            .unwrap();
    assert!(
        bytes.bytes() == written.as_slice(),
        "four workers wrote another file"
    );
}

/// The same cut with less allowance than it needs, about 69 million, refuses by
/// name.
#[test]
fn a_slot_past_its_allowance_refuses_by_name() {
    let (result, work) = with_operation_budget(60_000_000, || {
        evaluate_incremental_outcome(
            &slot_recipe(),
            None,
            &ImportFiles::default(),
            &mut Decider::default(),
        )
    });
    let Err(BuildError::Geometry { step, refusal }) = result else {
        panic!("the cut must refuse past its allowance");
    };
    assert_eq!(step.as_str(), "slot");
    assert_eq!(refusal.code, "numbers.operation-budget", "{refusal:?}");
    assert!(work.exhausted, "{work:?}");
}

#[test]
fn m11_smooth_edge_names_the_missing_cross_chart_proof() {
    let mut first = None;
    for threads in [1, 2, 4] {
        catallax_numbers::set_threads(NonZeroUsize::new(threads));
        let (answer, work) = with_operation_budget(ALLOWANCE, || {
            evaluate(&smooth_recipe(), &mut Decider::default())
        });
        let Err(BuildError::Geometry { step, refusal }) = answer else {
            panic!("the smooth edge must name its missing proof");
        };
        assert_eq!(step.as_str(), "round");
        assert_eq!(refusal.code, "fillet.spline-multichart");
        assert!(
            refusal
                .detail
                .contains("cross-chart offset-spine tracing and rail clipping")
        );
        assert!(
            refusal
                .detail
                .contains("0 fitted spans, deviation unmeasured")
        );
        assert!(!work.exhausted);
        println!("smooth edge: {refusal:?}, {} units", work.used);
        let record = (refusal, work.used);
        if let Some(first) = &first {
            assert_eq!(first, &record, "{threads} workers");
        } else {
            first = Some(record);
        }
    }
    catallax_numbers::set_threads(None);
}

#[test]
fn a_certified_rolling_graph_covers_both_rails_and_cap_cuts() {
    use catallax_features::EvaluationOutcome;
    let mut previous = None;
    for workers in [1, 2, 4] {
        catallax_numbers::set_threads(NonZeroUsize::new(workers));
        let (result, work) = with_operation_budget(100_000_000, || {
            let mut dec = Decider::default();
            let EvaluationOutcome::Numerical(rounded) = evaluate_incremental_outcome(
                &smooth_recipe(),
                None,
                &ImportFiles::default(),
                &mut dec,
            )
            .unwrap() else {
                panic!("expected a numerical round")
            };
            let body = rounded.body();
            let (face, strip) = body
                .definition()
                .faces
                .iter()
                .find_map(|face| rounded.rolling_strip(&face.key).map(|strip| (face, strip)))
                .unwrap();
            let cover = strip.rolling_cover(&mut dec).unwrap();
            let mut intervals = cover.intervals();
            let [first, mut last] = intervals.next().unwrap();
            for [a, b] in intervals {
                assert_eq!(a, last);
                last = b;
            }
            assert_eq!([first, last], strip.surface().source().domain()[0]);
            assert!(cover.error_mm() <= strip.spine().tolerance_mm());
            assert!(cover.error_mm() <= &body.tolerances().cap_mm);
            assert_eq!(
                cover.regularity_margin().sign(),
                catallax_numbers::Sign::Positive
            );
            for trim in face.loops.iter().flatten() {
                for [tau, w] in &trim.uv {
                    assert!(first <= tau && tau <= last);
                    assert!((q("0")..=q("1")).contains(w));
                }
            }
            let again = strip.rolling_cover(&mut dec).unwrap();
            assert!(std::sync::Arc::ptr_eq(&cover, &again));
            (
                cover.intervals().len(),
                cover.error_mm().clone(),
                cover.regularity_margin().clone(),
            )
        });
        assert!(!work.exhausted);
        println!(
            "rolling proof: {workers} workers, {} intervals, {:.10e} mm, margin {:.10e}, construction and proof {} work",
            result.0,
            result.1.to_f64_nearest(),
            result.2.to_f64_nearest(),
            work.used
        );
        let evidence = (result, work.used);
        if let Some(previous) = &previous {
            assert_eq!(&evidence, previous);
        }
        previous = Some(evidence);
    }
    catallax_numbers::set_threads(None);
}

/// The slot's tool block in [`slot_recipe`].
fn slot_box() -> [[Rational; 2]; 3] {
    [
        [q("7/10"), q("9/5")],
        [q("-3/5"), q("-1/10")],
        [q("3/4"), q("5/4")],
    ]
}

#[test]
fn a_tool_local_cover_proves_only_the_stations_the_tool_reaches() {
    use catallax_features::EvaluationOutcome;
    let ((missed, local), work) = with_operation_budget(200_000_000, || {
        let mut dec = Decider::default();
        let EvaluationOutcome::Numerical(rounded) =
            evaluate_incremental_outcome(&smooth_recipe(), None, &ImportFiles::default(), &mut dec)
                .unwrap()
        else {
            panic!("expected a numerical round")
        };
        let body = rounded.body();
        let strip = body
            .definition()
            .faces
            .iter()
            .find_map(|f| rounded.rolling_strip(&f.key))
            .unwrap();
        let used = || catallax_numbers::current_operation_work().used;
        let start = used();
        let far = [[q("-1"), q("1")], [q("-1"), q("1")], [q("10"), q("11")]];
        let none = strip.rolling_cover_near(&far, &mut dec).unwrap();
        assert_eq!(none.intervals().len(), 0);
        let missed = used() - start;
        let near = strip.rolling_cover_near(&slot_box(), &mut dec).unwrap();
        let local = used() - start - missed;
        let mut intervals = near.intervals();
        let [first, mut last] = intervals.next().unwrap();
        for [a, b] in intervals {
            assert_eq!(a, last);
            last = b;
        }
        let [lo, hi] = strip.surface().source().domain()[0];
        assert!(
            lo < first && last < hi,
            "the window must leave stations unproved"
        );
        assert!(near.error_mm() <= strip.spine().tolerance_mm());
        assert!(near.error_mm() <= &body.tolerances().cap_mm);
        assert_eq!(
            near.regularity_margin().sign(),
            catallax_numbers::Sign::Positive
        );
        let whole = strip.rolling_cover(&mut dec).unwrap();
        assert!(whole.intervals().len() > near.intervals().len());
        // A later request reuses the whole cover.
        let again = strip.rolling_cover_near(&slot_box(), &mut dec).unwrap();
        assert!(std::sync::Arc::ptr_eq(&whole, &again));
        println!(
            "tool-local cover: {} of {} intervals, {:.10e} mm, margin {:.10e}",
            near.intervals().len(),
            whole.intervals().len(),
            near.error_mm().to_f64_nearest(),
            near.regularity_margin().to_f64_nearest()
        );
        (missed, local)
    });
    assert!(!work.exhausted);
    println!("tool-local cover work: far region {missed}, slot region {local}");
    assert!(missed < 1_000_000, "{missed}");
}

#[test]
fn the_rounded_slot_source_has_checked_native_edge_uses() {
    use catallax_features::EvaluationOutcome;
    // Admission and the edit share the request's enclosure policy.
    // Measure both prerequisites in one enclosure cache. The application
    // budget is covered separately by the slot request itself.
    let ((construction, proof), work) = with_operation_budget(200_000_000, || {
        let mut dec = Decider::default();
        let EvaluationOutcome::Numerical(rounded) =
            evaluate_incremental_outcome(&smooth_recipe(), None, &ImportFiles::default(), &mut dec)
                .unwrap()
        else {
            panic!("expected a numerical round")
        };
        let construction = catallax_numbers::current_operation_work().used;
        let body = rounded.body();
        let strip = body
            .definition()
            .faces
            .iter()
            .find_map(|f| rounded.rolling_strip(&f.key))
            .unwrap();
        let cover = strip.rolling_cover_near(&slot_box(), &mut dec).unwrap();
        assert!(cover.error_mm() <= &body.tolerances().cap_mm);
        let proof = catallax_numbers::current_operation_work().used;
        let bounds =
            catallax_numbers::Ball::with_series_reciprocals(|| body.boolean_edge_bounds(&mut dec))
                .unwrap();
        for edge in &body.definition().edges {
            assert!(bounds.as_map()[edge.key.as_str()] <= body.tolerances().cap_mm);
        }
        (construction, proof)
    });
    println!(
        "publication inputs: construction {construction}, strip {}, native source edges {}, together {}",
        proof - construction,
        work.used - proof,
        work.used
    );
    assert!(!work.exhausted);
}

#[test]
fn tight_refit_stays_within_its_own_cap_after_a_budget_refusal() {
    let ((refit, _, limit), work) =
        with_operation_budget(100_000_000, || round_the_smooth_loft(&q("1/10")));
    assert!(!work.exhausted);
    let refit = refit.unwrap();
    let (proof, work) =
        with_operation_budget(1, || refit.fillet().rolling_cover(&mut Decider::default()));
    assert!(work.exhausted);
    assert_eq!(proof.unwrap_err().code, "numbers.operation-budget");
    let (proof, work) = with_operation_budget(200_000_000, || {
        refit.fillet().rolling_cover(&mut Decider::default())
    });
    assert!(!work.exhausted);
    let proof = proof.unwrap();
    assert!(proof.error_mm() <= &limit);
    println!(
        "tight refit: {} intervals, {:.10e} mm, margin {:.10e}, proof {} work",
        proof.intervals().len(),
        proof.error_mm().to_f64_nearest(),
        proof.regularity_margin().to_f64_nearest(),
        work.used
    );
}

/// The smooth loft as a numerical body, with the edge between its two
/// station-chart side faces rounded at `radius`.
#[allow(clippy::type_complexity)]
fn round_the_smooth_loft(
    radius: &Rational,
) -> (
    Result<catallax_features::fillet::numerical::NumericalFilletBuilt, Refusal>,
    [catallax_shapes::RationalAtlas; 2],
    Rational,
) {
    let mut definition = serde_json::to_value(smooth_recipe()).unwrap();
    definition["steps"].as_array_mut().unwrap().pop();
    definition["result"] = json!("loft");
    let recipe = Recipe::parse(&definition.to_string()).unwrap();
    let mut dec = Decider::default();
    let built = evaluate(&recipe, &mut dec).unwrap();
    let ends = [[q("1"), q("-1"), q("0")], [q("1"), q("0"), q("2")]];
    let edge = built
        .model
        .edges_of_body(built.result)
        .into_iter()
        .find(|id| {
            let edge = built.model.edge(*id);
            let (Some(a), Some(b)) = (edge.start, edge.end) else {
                return false;
            };
            let actual = [a, b].map(|v| {
                let p = built
                    .model
                    .geom()
                    .position(built.model.vertex(v).point)
                    .as_rational()
                    .unwrap();
                [p.x, p.y, p.z]
            });
            actual == ends || actual == [ends[1].clone(), ends[0].clone()]
        })
        .unwrap();
    let faces: [_; 2] = users(&built, edge).try_into().unwrap();
    let supports = faces.map(|face| {
        let Surface::BSpline(SplineSupport::RationalAtlas(atlas)) =
            built.model.geom().surface(built.model.face(face).surface)
        else {
            panic!("the smooth loft must retain its station charts");
        };
        assert!(atlas.charts().len() > 1);
        atlas.clone()
    });
    let tolerance = q("1/10000000");
    let options = catallax_topology::numerical::NumericalOptions {
        tolerance_mm: tolerance.clone(),
        vertex_tolerance_mm: None,
    };
    let (source, native) = catallax_features::numerical_embedding::definition_from_exact_model(
        &built.model,
        built.result,
        recipe.name.clone(),
        &tolerance,
        &mut dec,
    )
    .unwrap();
    let source =
        catallax_topology::numerical::build_with_native_trims(source, native, options, &mut dec)
            .unwrap();
    let rounded = catallax_features::fillet::numerical::build(
        source,
        &format!("{edge:?}"),
        "round",
        radius.clone(),
        tolerance.clone(),
        &mut dec,
    );
    (rounded, supports, tolerance)
}

/// Property test of the producer of blend-row tags in
/// `fillet::numerical::build` (decision Q8, section 4.4 of the Checkpoint 2
/// decisions). The smooth loft's seam edge is rounded at a radius drawn from
/// a seed. Both rails of the blend face are tagged as rows of its surface
/// with a zero bound, admission records that bound without measuring, and
/// the full check on each rail must find the gap inside the bound plus its
/// measurement error.
#[test]
fn the_rails_of_a_numerical_fillet_are_rows_of_its_blend_face() {
    use catallax_numbers::NumericalCheck;
    use catallax_topology::numerical::{CopyRule, CopyTag, audit_derived_copies};
    let mut seed = std::env::var("CATALLAX_TAG_SEED")
        .ok()
        .and_then(|text| text.parse::<u64>().ok())
        .unwrap_or_else(|| {
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(0, |since| since.as_nanos() as u64)
        });
    println!("numerical fillet: CATALLAX_TAG_SEED={seed}");
    for _ in 0..2 {
        // SplitMix64 (Steele, Lea and Flood, OOPSLA 2014).
        seed = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        // A radius between 0.075 and 0.125 mm, in steps of 1/800 mm.
        let radius = Rational::from_ratio(60 + (z % 41) as i64, 800).unwrap();
        println!("radius={radius}");
        let (rounded, work) =
            with_operation_budget(100_000_000, || round_the_smooth_loft(&radius).0.unwrap());
        assert!(!work.exhausted, "{work:?}");
        let body = rounded.body();
        let definition = body.definition();
        let tagged: Vec<_> = definition
            .faces
            .iter()
            .filter(|face| {
                face.loops
                    .iter()
                    .flatten()
                    .any(|trim| trim.tag != CopyTag::Independent)
            })
            .collect();
        assert_eq!(tagged.len(), 1);
        let blend = tagged[0];
        assert!(matches!(
            blend.surface,
            Surface::BSpline(SplineSupport::RationalAtlas(_))
        ));
        let recorded = body
            .evidence()
            .checks()
            .iter()
            .filter(|check| {
                matches!(check, NumericalCheck::Samples { name, samples, .. }
                    if name.ends_with("edge-surface-derived-bound")
                        && samples.iter().all(|sample| sample.distance_upper_mm.is_zero()))
            })
            .count();
        assert_eq!(recorded, 2);
        let rows = audit_derived_copies(body, &mut Decider::default()).unwrap();
        assert_eq!(rows.len(), 2);
        for row in &rows {
            assert_eq!(row.face, blend.key);
            assert_eq!(row.rule, CopyRule::BlendRow);
            assert!(row.bound_mm.is_zero());
            assert!(row.holds(), "a blend rail is off its row: {row:?}");
        }
    }
}

#[test]
fn numerical_fillet_builds_on_the_smooth_loft_across_its_station_seam() {
    let ((rounded, supports, radius, tolerance), work) = with_operation_budget(100_000_000, || {
        let radius = q("1/10");
        let (rounded, supports, tolerance) = round_the_smooth_loft(&radius);
        let rounded = rounded.unwrap();
        println!(
            "numerical smooth-loft body admission: {} work",
            catallax_numbers::current_operation_work().used
        );
        (rounded, supports, radius, tolerance)
    });
    assert!(!work.exhausted, "{work:?}");
    println!("numerical smooth-loft fillet: {} work", work.used);
    // Independent geometry checks do not consume the modeled app request.
    let check_geometry = |rounded: &catallax_features::fillet::numerical::NumericalFilletBuilt,
                          radius: &Rational| {
        let ((), proof_work) = with_operation_budget(100_000_000, || {
            let dec = Decider::default();
            let fillet = rounded.fillet();
            let radial_tolerance = &(&q("2") * radius) * &tolerance;
            for node in fillet.spine().nodes() {
                for side in 0..2 {
                    let uv = &node.parameters[side];
                    let native = supports[side].source().domain();
                    if uv[0] < *native[0][0]
                        || uv[0] > *native[0][1]
                        || uv[1] < *native[1][0]
                        || uv[1] > *native[1][1]
                    {
                        continue;
                    }
                    let point = supports[side]
                        .source()
                        .evaluate_box([&uv[0], &uv[0]], [&uv[1], &uv[1]], 128, &dec)
                        .unwrap();
                    let square = (0..3).fold(
                        catallax_numbers::Ball::from_rational(&q("0"), 128),
                        |sum, k| {
                            let delta = &point[k]
                                - &catallax_numbers::Ball::from_rational(&node.centre[k], 128);
                            &sum + &delta.pow_u32(2)
                        },
                    );
                    assert!((&square.lo() - &(radius * radius)).abs() <= radial_tolerance);
                    assert!((&square.hi() - &(radius * radius)).abs() <= radial_tolerance);
                }
            }
            for edge in rounded
                .body()
                .definition()
                .edges
                .iter()
                .filter(|edge| edge.key.starts_with("round/cap/"))
            {
                let Curve::BSpline(curve) = &edge.curve else {
                    panic!("cap cut must retain its native spline");
                };
                let vertex = &rounded.body().definition().vertices[edge.vertices[0]].position;
                let height = if vertex[2].abs() < (&vertex[2] - &q("2")).abs() {
                    q("0")
                } else {
                    q("2")
                };
                for i in 0..=16 {
                    let s = Rational::from_ratio(i, 16).unwrap();
                    let point = curve.evaluate_box([&s, &s], 128, &dec).unwrap();
                    assert!((&point[2].lo() - &height).abs() <= tolerance);
                    assert!((&point[2].hi() - &height).abs() <= tolerance);
                }
            }
        });
        assert!(!proof_work.exhausted, "{proof_work:?}");
        println!(
            "independent numerical-body geometry checks at radius {radius}: {} work",
            proof_work.used
        );
    };
    check_geometry(&rounded, &radius);
    let names = |body: &catallax_topology::numerical::NumericalBody| {
        (
            body.definition()
                .faces
                .iter()
                .map(|face| face.key.clone())
                .collect::<std::collections::BTreeSet<_>>(),
            body.definition()
                .edges
                .iter()
                .map(|edge| edge.key.clone())
                .collect::<std::collections::BTreeSet<_>>(),
            body.definition()
                .vertices
                .iter()
                .map(|vertex| vertex.key.clone())
                .collect::<std::collections::BTreeSet<_>>(),
        )
    };
    let edited_radius = q("3/20");
    let (edited, work) = with_operation_budget(100_000_000, || {
        rounded.edit_radius(edited_radius.clone(), &mut Decider::default())
    });
    match edited {
        Ok(edited) => {
            assert!(!work.exhausted, "{work:?}");
            assert_eq!(names(rounded.body()), names(edited.body()));
            println!(
                "numerical smooth-loft radius edit keeps names: {} work",
                work.used
            );
            check_geometry(&edited, &edited_radius);
        }
        Err(refusal) => {
            assert!(work.exhausted, "{refusal:?}: {work:?}");
            assert_eq!(refusal.code, "numbers.operation-budget");
            println!(
                "numerical smooth-loft radius edit refuses: {refusal:?}; {} work",
                work.used
            );
        }
    }
    if let Some(path) = std::env::var_os("CATALLAX_M11_STEP_OUT") {
        let (artifact, work) = with_operation_budget(100_000_000, || {
            catallax_step::numerical::build(
                rounded.body(),
                &Default::default(),
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted, "{work:?}");
        std::fs::write(path, artifact.unwrap().bytes()).unwrap();
        println!("initial numerical smooth-loft STEP: {} work", work.used);
    }
}

fn blend(built: &Built) -> (FaceId, catallax_shapes::SplineFillet) {
    built
        .model
        .faces_of_body(built.result)
        .into_iter()
        .find_map(
            |face| match built.model.geom().surface(built.model.face(face).surface) {
                Surface::BSpline(SplineSupport::SplineFillet(fillet)) => {
                    Some((face, fillet.clone()))
                }
                _ => None,
            },
        )
        .unwrap()
}

/// The physical cap cuts enclose their exact graph, rather than the STEP
/// approximation. Independent height bisection supplies interior samples.
#[test]
fn cap_cut_queries_keep_the_exact_definition() {
    use catallax_numbers::Ball;
    let (built, _) = build("1/10");
    let (_, fillet) = blend(&built);
    let mut dec = Decider::default();
    let middle = Ball::from_rational(&q("1/2"), 128);
    let [x, y, z] = fillet
        .carrier()
        .evaluate(&middle, &middle, &dec)
        .unwrap()
        .map(|coordinate| coordinate.mid().into());
    let interior = catallax_shapes::Point3::new(x, y, z);
    let refusal = fillet.side_at(&interior, &mut dec).unwrap_err();
    assert_eq!(refusal.code, "numbers.geometric-gap-unproven");
    assert!(
        refusal.detail.contains("128 bits")
            && refusal.detail.contains("tau=[")
            && refusal.detail.contains("theta=[")
    );
    for height in [0, 2] {
        let trace = fillet
            .cut_trace(
                [q("0"), q("0"), q("1")],
                Rational::from_i64(height),
                &mut dec,
            )
            .unwrap()
            .unwrap();
        for step in 0..=8 {
            let theta = Ball::from_rational(&Rational::from_ratio(step, 8).unwrap(), 128);
            let bound = trace.enclose(&theta, &dec).unwrap();
            let nodes: Vec<_> = fillet.nodes().collect();
            let cut = trace.cut();
            let mut range = [
                nodes[cut.spans[0]].to_f64_nearest(),
                nodes[cut.spans[1] + 1].to_f64_nearest(),
            ];
            for _ in 0..48 {
                let tau = (range[0] + range[1]) * 0.5;
                let point = fillet
                    .carrier()
                    .evaluate(
                        &Ball::from_rational(&Rational::from_f64_exact(tau).unwrap(), 128),
                        &theta,
                        &dec,
                    )
                    .unwrap();
                if point[2].mid().to_f64_nearest() < height as f64 {
                    range[0] = tau;
                } else {
                    range[1] = tau;
                }
            }
            let tau = Ball::from_rational(
                &Rational::from_f64_exact((range[0] + range[1]) * 0.5).unwrap(),
                128,
            );
            let point = fillet.carrier().evaluate(&tau, &theta, &dec).unwrap();
            for (value, bound) in point.into_iter().zip(bound) {
                let sample = value.mid().to_f64_nearest();
                assert!(
                    bound.lo().to_f64_nearest() - 1e-12 <= sample
                        && sample <= bound.hi().to_f64_nearest() + 1e-12
                );
            }
        }
    }
    for edge in built.model.edges_of_body(built.result) {
        let e = built.model.edge(edge);
        if !matches!(built.model.geom().curve(e.curve), Curve::Intersection(_)) {
            continue;
        }
        let trace = catallax_intersect::trace(
            built.model.geom(),
            e.curve,
            e.start.map(|v| built.model.vertex(v).point),
            e.end.map(|v| built.model.vertex(v).point),
            &mut dec,
        )
        .unwrap()
        .value;
        let piece = &trace.pieces()[0];
        let middle = Ball::from_rational(&q("1/2"), 128);
        let tangent = piece.derivative(&middle, &dec).unwrap();
        assert!(tangent[2].lo() <= q("0") && tangent[2].hi() >= q("0"));
        assert!(
            tangent[..2]
                .iter()
                .any(|d| d.lo() > q("0") || d.hi() < q("0"))
        );
        assert_eq!(
            piece.evaluate_exact(&q("1/2"), &mut dec).unwrap_err().code,
            "intersect.fillet-cut-exact-point"
        );
        assert!(piece.evaluate_exact(&q("0"), &mut dec).is_ok());
    }
}

/// A shared surface and a rail point grant no membership to a forged domain.
#[test]
fn incomplete_or_reversed_fillet_domains_refuse() {
    use catallax_topology::Sense;
    let (mut built, _) = build("1/10");
    let (face, fillet) = blend(&built);
    let tau = fillet.nodes().find(|tau| **tau > q("1/2")).unwrap();
    let point = fillet.rail_point(0, tau).unwrap();
    let f = built.model.face(face).clone();
    let Loop::Coedges(cs) = built.model.loop_(f.loops[0]) else {
        panic!("a physical loop");
    };
    let cs = cs.clone();
    for kind in 0..4 {
        let mut changed = f.clone();
        match kind {
            0 => {
                changed.loops = vec![built.model.add_loop(Loop::Coedges(cs[..3].to_vec()))];
            }
            1 => {
                changed.sense = if f.sense == Sense::Same {
                    Sense::Reversed
                } else {
                    Sense::Same
                };
            }
            2 => {
                let mut repeated = cs.clone();
                repeated[1] = repeated[0];
                changed.loops = vec![built.model.add_loop(Loop::Coedges(repeated))];
            }
            _ => changed.loops.clear(),
        }
        let face = built.model.add_face(changed);
        let refused = catallax_boolean::face_contains(
            &mut built.model,
            face,
            &point,
            &mut Decider::default(),
        )
        .unwrap_err();
        assert_eq!(refused.code, "boolean.spline-fillet-domain");
    }
}

fn small_warp_recipe() -> Recipe {
    let mut value = serde_json::to_value(recipe("1/10")).unwrap();
    let points = [
        ("1", "-999/1000"),
        ("999/1000", "1001/1000"),
        ("-1001/1000", "999/1000"),
        ("-999/1000", "-1"),
    ];
    for (segment, (x, y)) in value["steps"][1]["loops"][0]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .zip(points)
    {
        segment["to"] = json!([x, y]);
    }
    Recipe::parse(&value.to_string()).unwrap()
}

type DisplayRecord = Result<(&'static str, catallax_mesh::DisplayMesh), (String, String)>;

fn display(recipe: &Recipe) -> (DisplayRecord, u64) {
    display_from(recipe, None)
}

fn display_from(
    recipe: &Recipe,
    prefix: Option<catallax_features::EvaluationCheckpoint>,
) -> (DisplayRecord, u64) {
    let ((built, answer), work) = with_operation_budget(ALLOWANCE, || {
        let mut dec = Decider::default();
        let built = catallax_features::evaluate_incremental(recipe, prefix, &mut dec)
            .unwrap()
            .into_built();
        eprintln!(
            "F04 construction {:?}",
            catallax_numbers::current_operation_work()
        );
        let before = signature(&built);
        let answer = catallax_mesh::display_mesh_body(
            &built.model,
            built.result,
            &catallax_mesh::MeshOptions::default(),
            &serde_json::to_string(recipe).unwrap(),
            &mut dec,
        );
        assert_eq!(before, signature(&built));
        (built, answer)
    });
    let (kind, display) = match answer {
        catallax_numbers::OperationResult::Proven(answer) => ("proved", answer.value),
        catallax_numbers::OperationResult::Bounded(answer) => {
            assert_eq!(answer.evidence().rule().case_kind, "spline display mesh");
            assert_eq!(answer.evidence().level(), &q("1/100"));
            assert_eq!(
                answer.evidence().measured(),
                &answer.value().measurement.maximum_deviation
            );
            assert!(answer.evidence().measured() <= &q("1/100"));
            assert!(answer.value().measurement.method.contains("derivative"));
            assert!(answer.value().measurement.method.contains("Bernstein"));
            assert_eq!(
                answer.evidence().definition().revision,
                serde_json::to_string(recipe).unwrap()
            );
            let faces = built.model.faces_of_body(built.result);
            assert_eq!(answer.value().measurement.covered_faces, faces.len());
            assert_eq!(
                answer.evidence().definition().scope,
                catallax_numbers::CertificateScope::Entities(
                    faces
                        .iter()
                        .map(|f| format!("face:{}", f.index()))
                        .collect()
                )
            );
            ("bounded", answer.value().clone())
        }
        catallax_numbers::OperationResult::Refused(error) => {
            assert_eq!(error.code, "mesh.spline-display-budget", "{error:?}");
            assert!(error.detail.contains("level 1/100 mm"), "{error:?}");
            assert!(error.detail.contains(&work.used.to_string()), "{error:?}");
            assert!(built.model.check(built.result).is_empty());
            eprintln!(
                "named display refusal at {} request units: {}",
                work.used, error.detail
            );
            return (Err((error.code.to_owned(), error.detail)), work.used);
        }
    };
    assert!(
        !work.exhausted,
        "a returned mesh must fit its shared allowance"
    );
    let mesh = &display.geometry;
    assert_eq!(mesh.faces.len(), 7);
    assert_eq!(mesh.edges.len(), 15);
    for face in &mesh.faces {
        assert!(!face.triangles.is_empty());
        assert!(built.model.faces_of_body(built.result).contains(&face.face));
    }
    let mut uses = std::collections::BTreeMap::<_, Vec<_>>::new();
    for triangle in &mesh.triangles {
        for i in 0..3 {
            let a = triangle.vertices[i];
            let b = triangle.vertices[(i + 1) % 3];
            uses.entry((a.min(b), a.max(b)))
                .or_default()
                .push((triangle.face, a < b));
        }
    }
    assert!(
        uses.values()
            .all(|uses| uses.len() == 2 && uses[0].1 != uses[1].1),
        "zero gaps and consistent winding"
    );
    for edge in &mesh.edges {
        let neighbours: std::collections::BTreeSet<_> =
            users(&built, edge.edge).into_iter().collect();
        for pair in edge.vertices.windows(2) {
            let faces: std::collections::BTreeSet<_> = uses
                [&(pair[0].min(pair[1]), pair[0].max(pair[1]))]
                .iter()
                .map(|(face, _)| *face)
                .collect();
            assert_eq!(
                faces, neighbours,
                "each physical edge is shared by its two input faces"
            );
        }
    }
    eprintln!(
        "display work {}, vertices {}, triangles {}, maximum deviation {} mm",
        work.used,
        mesh.positions.len(),
        mesh.triangles.len(),
        display.measurement.maximum_deviation,
    );
    (Ok((kind, display)), work.used)
}

#[test]
fn display_native_spline_fillet_answers_or_names_its_budget() {
    let mut first = None;
    for threads in [1, 2, 4] {
        catallax_numbers::set_threads(NonZeroUsize::new(threads));
        let record = display(&recipe("1/10"));
        if let Some(previous) = &first {
            assert_eq!(previous, &record, "{threads} workers");
        } else {
            first = Some(record);
        }
    }
    catallax_numbers::set_threads(None);
}

#[test]
fn display_low_curvature_spline_fillet_answers_or_names_its_budget() {
    let mut first = None;
    for threads in [1, 2, 4] {
        catallax_numbers::set_threads(NonZeroUsize::new(threads));
        let record = display(&small_warp_recipe());
        if let Some(previous) = &first {
            assert_eq!(previous, &record, "{threads} workers");
        } else {
            first = Some(record);
        }
    }
    catallax_numbers::set_threads(None);
}

#[test]
fn m11_fitted_lofts_meet_display_tolerances_and_work_limits() {
    let (small_warp, build_work) = with_operation_budget(ALLOWANCE, || {
        evaluate(&small_warp_recipe(), &mut Decider::default())
    });
    assert!(!build_work.exhausted, "{build_work:?}");
    for (name, built) in [
        ("authored ruled loft", build("1/10").0),
        ("imported ruled loft", imported("1/10").0),
        ("small-warp loft", small_warp.unwrap()),
    ] {
        for (chord, limit) in [("1/100", ALLOWANCE), ("1/200", 1_000_000)] {
            let options = catallax_mesh::MeshOptions {
                chord_tolerance: q(chord),
                ..Default::default()
            };
            let (answer, work) = with_operation_budget(limit, || {
                catallax_mesh::mesh_body(
                    &built.model,
                    built.result,
                    &options,
                    &mut Decider::default(),
                )
            });
            eprintln!("{name} at {chord} mm: {} work", work.used);
            let mesh = answer
                .unwrap_or_else(|error| panic!("{name} at {chord} mm: {work:?}, {error:?}"))
                .value;
            assert!(!work.exhausted && work.used < limit, "{name}: {work:?}");
            assert_eq!(
                mesh.faces.len(),
                built.model.faces_of_body(built.result).len()
            );
            assert!(mesh.faces.iter().all(|face| !face.triangles.is_empty()
                && face.max_chord_error <= options.chord_tolerance));
        }
    }
}

#[test]
fn f04_small_warp_edge1_displays_within_the_stated_bound() {
    let record = display(&small_warp_recipe());
    assert!(
        record.0.is_ok(),
        "F04 display refused after {} units: {:?}",
        record.1,
        record.0
    );
    // The shared mesher's certified whole-cell chord and embedding bounds prove this mesh.
    assert_eq!(record.0.as_ref().unwrap().0, "proved");
    let (_, display) = record.0.unwrap();
    assert!(display.measurement.maximum_deviation <= q("1/100"));
}

#[test]
fn f04_soliddraft_small_warp_edge1_displays_in_the_fillet_request() {
    let definition = small_warp_recipe();
    let mut value = serde_json::to_value(&definition).unwrap();
    value["steps"].as_array_mut().unwrap().pop();
    value["result"] = json!("loft");
    let loft = Recipe::parse(&value.to_string()).unwrap();
    let (prefix, work) = with_operation_budget(ALLOWANCE, || {
        catallax_features::evaluate_incremental(&loft, None, &mut Decider::default())
    });
    assert!(!work.exhausted);
    // The selected a_0/a_1 rail is SolidDraft Edge1, from (1,-1,0) to
    // (1,-999/1000,2), with exact midpoint (1,-1999/2000,1).
    let prefix = prefix.unwrap();
    let mut first = None;
    for threads in [1, 2, 4, 24] {
        catallax_numbers::set_threads(NonZeroUsize::new(threads));
        let record = display_from(&definition, Some(prefix.clone()));
        assert!(
            record.0.is_ok(),
            "F04 fillet request refused after {} units: {:?}",
            record.1,
            record.0
        );
        // The shared mesher's certified whole-cell chord and embedding bounds prove this mesh.
        assert_eq!(record.0.as_ref().unwrap().0, "proved");
        let (_, display) = record.0.as_ref().unwrap();
        assert!(display.measurement.maximum_deviation <= q("1/100"));
        if let Some(previous) = &first {
            assert_eq!(previous, &record, "{threads} workers");
        } else {
            first = Some(record);
        }
    }
    catallax_numbers::set_threads(None);
}

#[test]
fn display_spline_fillet_refuses_a_vertex_cap_with_numbers() {
    let (built, work) = with_operation_budget(ALLOWANCE, || {
        evaluate(&small_warp_recipe(), &mut Decider::default())
    });
    assert!(!work.exhausted);
    let built = built.unwrap();
    let before = signature(&built);
    let options = catallax_mesh::MeshOptions {
        max_vertices: 4,
        ..Default::default()
    };
    let (answer, work) = with_operation_budget(ALLOWANCE, || {
        assert!(
            catallax_mesh::mesh_body(
                &built.model,
                built.result,
                &options,
                &mut Decider::default()
            )
            .is_err(),
            "the strict mesh also respects the four-vertex cap"
        );
        catallax_mesh::display_mesh_body(
            &built.model,
            built.result,
            &options,
            &serde_json::to_string(built.recipe()).unwrap(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let catallax_numbers::OperationResult::Refused(error) = answer else {
        panic!("a four-vertex cap cannot display this body");
    };
    assert!(
        matches!(
            error.code,
            "mesh.vertex-limit" | "mesh.spline-fillet-unproven"
        ),
        "{error:?}"
    );
    assert!(error.detail.contains("vertex cap 4"), "{error:?}");
    assert_eq!(before, signature(&built));
    assert!(built.model.check(built.result).is_empty());
}
