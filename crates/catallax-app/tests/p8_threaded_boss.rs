//! P8: a round thread swept as a screw and united with the boss it winds
//! round, then a spring swept the same way and united through the plate.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::{Accuracy, Enclosure, VolumeAreaCentroid};
use catallax_mesh::MeshOptions;
use catallax_numbers::{Decider, OperationWork, Rational, Real, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::Surface;
use catallax_topology::{EdgeId, FaceId, Loop, Sense};
use serde_json::{Value, json};

const P8: &str = include_str!("../../../tools/checkpoint/phase2/P8-spring-threaded-boss.json");
const CASE: &str =
    include_str!("../../../tools/checkpoint/phase2/cases/P8-spring-threaded-boss.json");

/// The checkpoint recipe up to and including one step.
fn prefix(result: &str) -> Value {
    let mut input: Value = serde_json::from_str(P8).unwrap();
    let steps = input["steps"].as_array().unwrap().clone();
    let end = steps.iter().position(|step| step["id"] == result).unwrap();
    input["steps"] = steps[..=end].to_vec().into();
    input["result"] = result.into();
    input
}

fn build(
    recipe: Value,
    allowance: u64,
) -> (
    Result<numerical_sweeps::SweepBody, catallax_app::Error>,
    OperationWork,
) {
    let recipe: Recipe = serde_json::from_value(recipe).unwrap();
    with_operation_budget(allowance, || {
        numerical_sweeps::build(
            &recipe,
            NumericalOptions {
                tolerance_mm: Rational::from_ratio(1, 100).unwrap(),
                vertex_tolerance_mm: None,
            },
            &mut Decider::default(),
        )
    })
}

#[test]
fn the_thread_sweeps_with_a_proved_wall_bound() {
    let (built, work) = build(prefix("thread"), 20_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let checks = body.checks().values().next().unwrap();
    // Eight turns of nine spans, each a quarter of the round section.
    assert_eq!(checks.sections, 72);
    assert_eq!(body.body().counts().unwrap().faces, 72 * 4 + 2);
    let bound = checks
        .proved_wall_bound_mm
        .expect("a screw sweep proves its wall bound");
    assert!(bound > 0.0 && bound <= 0.01 / 4.0, "{bound}");
}

#[test]
fn the_spring_sweeps_with_the_same_builder() {
    let mut recipe = prefix("spring");
    let steps = recipe["steps"].as_array().unwrap().clone();
    recipe["steps"] = steps[steps.len() - 3..].to_vec().into();
    let (built, work) = build(recipe, 20_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    // Five turns of nine spans.
    assert_eq!(body.body().counts().unwrap().faces, 45 * 4 + 2);
}

#[test]
fn the_thread_unites_with_its_boss() {
    // On main this union refused with intersect.parametric-surface.
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let counts = body.body().counts().unwrap();
    // Half of the thread's 288 wall faces lie outside the boss. The boss
    // wall is cut along two meridians, so no edge is left a whole ring.
    assert_eq!(counts.faces, 170, "{counts:?}");
    assert_eq!(counts.ring_edges, 0, "{counts:?}");
    let (file, step_work) =
        with_operation_budget(100_000_000, || body.body().publish(&mut Decider::default()));
    file.unwrap_or_else(|error| panic!("{step_work:?}: {error:?}"));
    assert!(!step_work.exhausted, "{step_work:?}");
    // Drawing it once measured every triangle again in every round of
    // refinement: 5.4M units, 309,000 triangles and 25 times the time.
    let (drawn, work) = with_operation_budget(400_000, || {
        catallax_mesh::preview_body(
            body.body().model().unwrap(),
            body.body().body().unwrap(),
            &(&MeshOptions::default()).into(),
            &mut Decider::default(),
        )
    });
    let drawn = drawn.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert_eq!(drawn.faces.len(), 170);
    assert!(work.used > 0 && !work.exhausted, "{work:?}");
    assert!(drawn.triangles.len() < 60_000, "{}", drawn.triangles.len());
    let volume: f64 = drawn
        .triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| drawn.positions[index]);
            (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        })
        .sum();
    // 14,255.4 mm3 at a chord target ten times finer. A body drawn at 4 times
    // the target for want of work would be 0.15% light.
    assert!((volume - 14_255.4).abs() < 14.0, "{volume}");
}

fn assert_spring_junction(body: &numerical_sweeps::SweepBody, cap_z: f64) {
    let (model, solid) = (body.body().model().unwrap(), body.body().body().unwrap());
    let faces = model.faces_of_body(solid);
    let loops = |face: FaceId| -> Vec<Vec<(EdgeId, Sense)>> {
        model
            .face(face)
            .loops
            .iter()
            .filter_map(|loop_| match model.loop_(*loop_) {
                Loop::Coedges(coedges) => Some(
                    coedges
                        .iter()
                        .map(|coedge| {
                            let coedge = model.coedge(*coedge);
                            (coedge.edge, coedge.sense)
                        })
                        .collect(),
                ),
                _ => None,
            })
            .collect()
    };
    let surface = |face: FaceId| model.geom().surface(model.face(face).surface);
    let vertices = |edge: EdgeId| {
        let edge = model.edge(edge);
        [edge.start, edge.end].map(|vertex| {
            let vertex = vertex.expect("a swept edge has ends");
            let point = model.geom().position(model.vertex(vertex).point);
            [&point.x, &point.y, &point.z].map(Real::to_f64)
        })
    };
    let plate = faces
        .iter()
        .find(|face| {
            matches!(surface(**face), Surface::Plane(plane)
            if plane.origin.z.rational_ref() == Some(&Rational::from_i64(4))
                && plane.normal.x.rational_ref().is_some_and(Rational::is_zero)
                && plane.normal.y.rational_ref().is_some_and(Rational::is_zero))
        })
        .expect("the plate has a top face at z = 4");
    let plate = loops(*plate);
    let mut junctions = plate.iter().skip(1).filter(|loop_| {
        !loop_.is_empty()
            && loop_
                .iter()
                .flat_map(|trim| vertices(trim.0))
                .all(|[x, y, z]| (z - 4.0).abs() <= 0.01 && (15.99..=18.01).contains(&x.hypot(y)))
    });
    let junction = junctions.next().expect("the spring meets the plate top");
    assert!(
        junctions.next().is_none(),
        "the spring crosses the plate top once"
    );
    for trim in junction {
        assert!(
            faces.iter().any(|face| {
                matches!(surface(*face), Surface::BSpline(_))
                    && loops(*face)
                        .iter()
                        .flatten()
                        .any(|wall| wall.0 == trim.0 && wall.1 != trim.1)
            }),
            "plate edge {:?} must be sewn to a spring wall",
            trim.0
        );
    }

    let cap = faces
        .iter()
        .find_map(|face| {
            if !matches!(surface(*face), Surface::Plane(_)) {
                return None;
            }
            let points: Vec<_> = loops(*face)
                .iter()
                .flatten()
                .flat_map(|trim| vertices(trim.0))
                .collect();
            (!points.is_empty()
                && points.iter().all(|&[x, y, z]| {
                    (x - 17.0).abs() <= 1.01 && y.abs() <= 0.01 && (z - cap_z).abs() <= 1.01
                }))
            .then_some(points)
        })
        .expect("five complete turns put the end cap back in the starting plane");
    for (axis, centre) in [(0, 17.0), (2, cap_z)] {
        for end in [centre - 1.0, centre + 1.0] {
            assert!(
                cap.iter().any(|p| (p[axis] - end).abs() <= 0.01),
                "spring cap is missing its radius-one extremum at {end} on axis {axis}"
            );
        }
    }
}

#[test]
fn the_spring_unites_through_the_plate() {
    // On main this union refused with boolean.sampling-budget: the plate's
    // top face cuts 16 wall patches of the spring along curves that are not
    // rows, and the imprint could not sample the face they bound.
    let (built, work) = build(prefix("part"), 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    let counts = body.body().counts().unwrap();
    // The spring leaves the plate through one hole in its top face. Six of
    // its wall patches stay inside the plate and sixteen are cut in two.
    assert_eq!(counts.faces, 341, "{counts:?}");
    assert_eq!(counts.ring_edges, 0, "{counts:?}");
    assert_spring_junction(&body, 2.5 + 15.0);
    let (file, step_work) =
        with_operation_budget(100_000_000, || body.body().publish(&mut Decider::default()));
    file.unwrap_or_else(|error| panic!("{step_work:?}: {error:?}"));
    assert!(!step_work.exhausted, "{step_work:?}");
}

#[test]
fn the_checkpoint_edit_builds() {
    // The head-to-head case's edit: spring rise 15 to 17.5.
    let case: Value = serde_json::from_str(CASE).unwrap();
    let edit = &case["edit"];
    let mut recipe = prefix("part");
    let step = recipe["steps"]
        .as_array()
        .unwrap()
        .iter()
        .position(|step| step["id"] == edit["step"])
        .unwrap();
    let mut target = &mut recipe["steps"][step];
    for key in edit["path"].as_array().unwrap() {
        target = match key.as_u64() {
            Some(index) => &mut target[index as usize],
            None => &mut target[key.as_str().unwrap()],
        };
    }
    assert_eq!(*target, json!("15"));
    *target = edit["value"].clone();
    let (built, work) = build(recipe, 100_000_000);
    let body = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert_eq!(body.body().counts().unwrap().faces, 343);
    assert_spring_junction(&body, 2.5 + 17.5);
}

fn assert_properties(
    found: &VolumeAreaCentroid,
    accuracy: &Accuracy,
    volume: f64,
    area: f64,
    centroid: [f64; 3],
) {
    let check = |label, enclosure: &Enclosure, expected, tolerance, size: f64| {
        let size = Rational::from_f64_exact(size).unwrap();
        let width = (&accuracy.relative * &size).max(accuracy.absolute.clone());
        assert!(enclosure.width() <= width, "{label}: {enclosure:?}");
        assert!(
            enclosure.lo.to_f64_nearest() <= expected + tolerance
                && enclosure.hi.to_f64_nearest() >= expected - tolerance,
            "{label}: expected {expected} within {tolerance}, got {enclosure:?}"
        );
    };
    check("volume", &found.volume, volume, 1e-9, volume);
    check("area", &found.area, area, 0.01, area);
    // A centre is held to its distance from the origin and the size of the part. Its x
    // and y are zero here.
    let size = centroid.iter().fold(0.0, |most: f64, x| most.max(x.abs())) + volume.cbrt();
    for ((value, expected), axis) in found
        .centroid
        .as_ref()
        .unwrap()
        .iter()
        .zip(centroid)
        .zip(["x", "y", "z"])
    {
        check(axis, value, expected, 1e-6, size);
    }
}

fn screw_area(from: f64, to: f64) -> f64 {
    let angle = 16.0 * std::f64::consts::PI;
    let pitch = 12.0 / angle;
    let ds = (to - from) / 4096.0;
    let sum: f64 = (0..4096)
        .map(|i| {
            let s = from + (f64::from(i) + 0.5) * ds;
            let radius = 8.0 + 0.6 * s.cos();
            0.6 * radius.hypot(pitch * s.sin())
        })
        .sum();
    angle * ds * sum
}

#[test]
fn thread_properties_at_default_accuracy_fit_100m() {
    let pi = std::f64::consts::PI;
    let (built, work) = build(prefix("thread"), 20_000_000);
    let thread = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let accuracy = Accuracy::default();
    let (found, work) = with_operation_budget(100_000_000, || {
        thread.properties(&accuracy, &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(found.marks.is_empty(), "{:?}", found.marks);
    assert_properties(
        &found.fitted,
        &accuracy,
        46.08 * pi * pi,
        screw_area(0.0, 2.0 * pi) + 0.72 * pi,
        [0.0, 0.0, 7.0 + 12.0 / 2.0],
    );
}

fn assert_threaded_boss(found: &VolumeAreaCentroid, accuracy: &Accuracy) {
    let pi = std::f64::consts::PI;
    let [plate, boss, thread] = [10_000.0, 1280.0 * pi, (2.304 + 23.04 * pi) * pi];
    let volume = plate + boss + thread;
    let exposed_boss = 2.0 * pi * 8.0 * (20.0 - 8.0 * 1.2);
    let area = 5800.0 + exposed_boss + screw_area(-pi / 2.0, pi / 2.0) + 0.36 * pi;
    assert_properties(
        found,
        accuracy,
        volume,
        area,
        [
            0.0,
            0.0,
            (2.0 * plate + 14.0 * boss + 13.0 * thread) / volume,
        ],
    );
}

// The plate and the boss are planar and cylindrical faces beside the grouped
// screw walls, so this request goes through every refinement choice of the
// area: the walls' panels, the other faces' depth and the precision. An
// engine that kept refining the wrong one would run out of the allowance or
// return too wide an enclosure.
#[test]
fn threaded_boss_properties_at_1e_9_fit_100m() {
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let threaded = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let accuracy = Accuracy {
        relative: Rational::parse("1e-9").unwrap(),
        absolute: Rational::parse("1e-9").unwrap(),
    };
    let (found, work) = with_operation_budget(100_000_000, || {
        threaded.properties(&accuracy, &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(found.marks.is_empty(), "{:?}", found.marks);
    assert_threaded_boss(&found.fitted, &accuracy);
}

// The centroid's x and y are zero. Asked for against themselves they had to meet a
// width of 1e-30, which took 64 million units. Against the size of the part the request
// takes 35.
#[test]
fn threaded_boss_properties_at_default_accuracy_fit_50m() {
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let threaded = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let accuracy = Accuracy::default();
    let (found, work) = with_operation_budget(50_000_000, || {
        threaded.properties(&accuracy, &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(found.marks.is_empty(), "{:?}", found.marks);
    assert_threaded_boss(&found.fitted, &accuracy);
}

// The centroid's x is exactly 0: the plate top cuts the coil between 60 and 300 degrees,
// and the slices at 180 + p and 180 - p add up to whole sections. Held to the size of the
// part it is reached with every other number.
#[test]
fn whole_part_properties_at_default_accuracy_fit_100m() {
    let (built, work) = build(prefix("part"), 100_000_000);
    let part = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let accuracy = Accuracy::default();
    let (found, work) = with_operation_budget(100_000_000, || {
        part.properties(&accuracy, &mut Decider::default())
    });
    let found = found.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    eprintln!("the whole part's properties: {work:?}");
    assert!(!work.exhausted, "{work:?}");
    assert!(found.marks.is_empty(), "{:?}", found.marks);
    // OpenCASCADE's BRepGProp at 1e-9 on the part's STEP export; its own
    // volume moves by 1.2e-6 relative between its tolerances 1e-6 and 1e-9.
    let fitted = &found.fitted;
    let check = |label, enclosure: &Enclosure, expected: f64, tolerance: f64| {
        assert!(
            enclosure.lo.to_f64_nearest() <= expected + tolerance
                && enclosure.hi.to_f64_nearest() >= expected - tolerance,
            "{label}: expected {expected} within {tolerance}, got {enclosure:?}"
        );
    };
    for (label, enclosure, expected) in [
        ("volume", &fitted.volume, 15765.919196684),
        ("area", &fitted.area, 10030.172710679),
    ] {
        let width = &accuracy.relative * &enclosure.lo.abs().max(enclosure.hi.abs());
        assert!(enclosure.width() <= width, "{label}: {enclosure:?}");
        check(label, enclosure, expected, expected * 1e-6);
    }
    let [x, y, z] = fitted.centroid.as_ref().unwrap();
    assert!(x.contains(&Rational::zero()), "{x:?}");
    assert!(x.width() < Rational::parse("1e-10").unwrap(), "{x:?}");
    check("y", y, -0.0889472336096, 1e-6);
    check("z", z, 6.0633681835922, 1e-6);
}

#[test]
fn a_screw_sweep_names_what_it_does_not_build() {
    let twisted = {
        let mut recipe = prefix("thread");
        recipe["steps"][5]["twist"] = json!("10");
        recipe
    };
    let touching = {
        // A pitch of one under a section 1.2 high: the turns would meet.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["rise"] = json!("8");
        recipe
    };
    let one_turn = {
        // At exactly one turn the end section sits one pitch above the start.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["angle"] = json!("360");
        recipe["steps"][4]["segments"][0]["rise"] = json!("1");
        recipe
    };
    let within_bound = {
        // 8.5 turns of pitch 1.201 under the section 1.2 high: the closing
        // part turn leaves less than twice the proved wall bound between turns.
        let mut recipe = prefix("thread");
        recipe["steps"][4]["segments"][0]["angle"] = json!("3060");
        recipe["steps"][4]["segments"][0]["rise"] = json!("20417/2000");
        recipe
    };
    let flat = {
        // A section in a plane square to the axis.
        let mut recipe = prefix("thread");
        recipe["steps"][3]["plane"]["rotation"] = json!(["1", "0", "0", "0"]);
        recipe
    };
    for (recipe, code) in [
        (twisted, "sweep.screw-path"),
        (touching, "sweep.screw-turns-meet"),
        (one_turn, "sweep.screw-turns-meet"),
        (within_bound, "sweep.screw-turns-meet"),
        (flat, "sweep.screw-section"),
    ] {
        let (built, _) = build(recipe, 20_000_000);
        let error = match built {
            Ok(_) => panic!("{code}: built"),
            Err(error) => format!("{error:?}"),
        };
        assert!(error.contains(code), "{code}: {error}");
    }
}

fn assert_display_fits_100m(body: &numerical_sweeps::SweepBody) -> catallax_numbers::OperationWork {
    let options = MeshOptions::default();
    let (display, work) = with_operation_budget(100_000_000, || {
        body.display(&options, &mut Decider::default())
    });
    let display = display.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    assert!(!work.exhausted, "{work:?}");
    assert!(display.marks.is_empty(), "{:?}", display.marks);
    let mesh = &display.fitted_mesh;
    assert!(!mesh.triangles.is_empty());
    for face in &mesh.faces {
        assert!(
            face.max_chord_error <= options.chord_tolerance,
            "face {:?}: {}",
            face.face,
            face.max_chord_error
        );
    }
    work
}

// Each of the 288 screw-wall patches bounds its chord with one derivative
// bound over the whole span. Meshing the thread that way takes 143M, so the
// request spends its allowance, takes the charges back and meshes again with
// each wall span bounded on 4 by 4 exact sub-patches.
#[test]
fn thread_display_fits_100m() {
    let (built, work) = build(prefix("thread"), 20_000_000);
    let thread = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let work = assert_display_fits_100m(&thread);
    assert!(
        work.refunded > 0,
        "the whole-span mesh must be tried first: {work:?}"
    );
}

// The threaded boss's whole-span mesh fits the allowance, so it is the mesh
// main gives, with nothing refunded.
#[test]
fn threaded_boss_display_fits_100m() {
    let (built, work) = build(prefix("threaded"), 100_000_000);
    let threaded = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let work = assert_display_fits_100m(&threaded);
    assert_eq!(work.refunded, 0, "{work:?}");
}

// The plate cuts 16 of the spring's wall patches, whose edges follow traced
// sections. Reading a trace rounds rational coefficients and weights, and with
// a decision's charge on each of those the mesh cost 140M even with local bounds.
#[test]
fn whole_part_display_fits_100m() {
    let (built, work) = build(prefix("part"), 100_000_000);
    let part = built.unwrap_or_else(|error| panic!("{work:?}: {error:?}"));
    let work = assert_display_fits_100m(&part);
    assert!(
        work.refunded > 0,
        "the whole-span mesh must be tried first: {work:?}"
    );
}

/// The threaded boss as SolidDraft writes it: the plate and the boss are
/// sketches extruded, with the sketch planes it emits.
fn extruded_threaded() -> Value {
    let mut recipe = prefix("threaded");
    let plane = |z: &str| json!({"rotation":["-1","0","0","0"],"translation":["0","0",z]});
    let steps: Vec<Value> = recipe["steps"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|step| match step["id"].as_str().unwrap() {
            "plate" => vec![
                json!({"id":"plate_sketch","op":"sketch","plane":plane("0"),"loops":[[
                    {"id":"s0","kind":"line","to":["25","-25"]},
                    {"id":"s1","kind":"line","to":["25","25"]},
                    {"id":"s2","kind":"line","to":["-25","25"]},
                    {"id":"s3","kind":"line","to":["-25","-25"]}]]}),
                json!({"id":"plate","op":"extrude","profile":"plate_sketch",
                    "direction":["0","0","1"],"distance":"4"}),
            ],
            "boss" => vec![
                json!({"id":"boss_sketch","op":"sketch","plane":plane("4"),"loops":[[
                    {"id":"c","kind":"circle","centre":["0","0"],"radius":"8"}]]}),
                json!({"id":"boss","op":"extrude","profile":"boss_sketch",
                    "direction":["0","0","1"],"distance":"20"}),
            ],
            _ => vec![step.clone()],
        })
        .collect();
    recipe["steps"] = steps.into();
    recipe
}

#[test]
fn an_extruded_plate_costs_what_a_block_plate_costs() {
    // On main the extruded plate exhausted even a 1,000M allowance. The
    // result shell is oriented from its first face, here the extrusion's
    // start cap, whose probe lands on the thread's axis. Every thread patch
    // then solved for the preimage of that point. Their control nets clear
    // it, so the same geometry now costs about the same however it was built.
    let (block, block_work) = build(prefix("threaded"), 100_000_000);
    let block = block.unwrap_or_else(|error| panic!("{block_work:?}: {error:?}"));
    let (extruded, extruded_work) = build(extruded_threaded(), 100_000_000);
    let extruded = extruded.unwrap_or_else(|error| panic!("{extruded_work:?}: {error:?}"));
    assert!(!extruded_work.exhausted, "{extruded_work:?}");
    assert_eq!(
        extruded.body().counts().unwrap().faces,
        block.body().counts().unwrap().faces
    );
    assert!(
        extruded_work.used.abs_diff(block_work.used) * 10 <= block_work.used,
        "{extruded_work:?} against {block_work:?}"
    );
}
