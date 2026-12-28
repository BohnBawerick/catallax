//! Parts with many like walls: gears, pulleys and plates full of holes. Twice the
//! walls cost about twice the work, and a moved copy is not worked out again.

mod spline_parts;

use catallax_app::handover::{read_body, write_body};
use catallax_features::{Built, evaluate};
use catallax_measure::MassProperties;
use catallax_mesh::Mesh;
use catallax_numbers::{Decider, OperationWork, Rational, Refusal, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation};
use catallax_topology::{BodyId, Model, transformed_body};
use serde_json::{Value, json};
use spline_parts::*;
use std::f64::consts::PI;

/// A tooth is a tip arc, a flank, a half round and a flank. A half round's ends
/// are rounded, so it turns a hair more or less than half way.
fn pulley(teeth: usize) -> Vec<Value> {
    let radius = 5.0 * teeth as f64 / (2.0 * PI);
    let step = 2.0 * PI / teeth as f64;
    let mut outline = Vec::new();
    for tooth in 0..teeth {
        let on = |r: f64, along: f64| turned([r, 0.0], step * (tooth as f64 + along));
        let ends = [
            on(radius, 0.0),
            on(radius, 0.4),
            on(radius - 1.0, 0.45),
            on(radius - 1.0, 0.95),
        ];
        let last = if tooth + 1 == teeth {
            [radius, 0.0]
        } else {
            on(radius, 1.0)
        };
        let middle = [0, 1].map(|i| (ends[2][i] + ends[3][i]) / 2.0);
        outline.push(arc([0.0; 2], ends[0], ends[1], false));
        outline.push(line(ends[1], ends[2]));
        outline.push(arc(middle, ends[2], ends[3], false));
        outline.push(line(ends[3], last));
    }
    outline
}

fn bored(outline: &[Value]) -> Recipe {
    let mut steps = prism("wheel", 20.0, outline, &[]).to_vec();
    steps.extend(bore("wheel"));
    catallax_app::soliddraft::convert(&part(steps, "cut"))
        .unwrap()
        .recipe
}

/// A square plate with rows of through holes, all of one drilling step.
fn drilled(rows: usize) -> Recipe {
    let size = (5 * rows).to_string();
    let at: Vec<Value> = (0..rows * rows)
        .map(|i| {
            let place = [i % rows, i / rows].map(|k| (5 * k + 2).to_string());
            json!({"id": format!("h{i}"), "point": [place[0], place[1], "4"],
                "direction": ["0", "0", "-1"]})
        })
        .collect();
    let recipe = json!({
        "format": "catallax-recipe/3",
        "name": "plate",
        "steps": [
            {"id": "plate", "op": "block", "size": [size, size, "4"],
             "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
            {"id": "made", "op": "hole", "target": "plate", "at": at,
             "diameter": "3", "depth": "through", "tip": "flat"}
        ],
        "result": "made"
    });
    Recipe::parse(&recipe.to_string()).unwrap()
}

fn counted<T>(run: impl FnOnce() -> T) -> (T, OperationWork) {
    let (value, work) = with_operation_budget(WORK, run);
    assert!(!work.exhausted);
    (value, work)
}

fn display(model: &Model, body: BodyId) -> Result<Mesh, Refusal> {
    let options = catallax_mesh::MeshOptions::default();
    catallax_mesh::mesh_body(model, body, &options, &mut Decider::default()).map(|mesh| mesh.value)
}

fn mass(model: &Model, body: BodyId) -> MassProperties {
    let accuracy = catallax_measure::Accuracy::default();
    let answer =
        catallax_measure::mass_properties(model, body, &accuracy, &mut Decider::default()).unwrap();
    assert!(answer.marks.is_empty());
    answer.value
}

/// Builds, draws, measures and writes a part, and gives what each took.
fn costs(recipe: &Recipe) -> (Built, Vec<(&'static str, OperationWork)>) {
    let (built, build) = counted(|| evaluate(recipe, &mut Decider::default()).unwrap());
    let (model, body) = (&built.model, built.result);
    let (_, draw) = counted(|| display(model, body).unwrap());
    let (_, weigh) = counted(|| mass(model, body));
    let (_, reach) = counted(|| {
        catallax_measure::bounding_box(model, body, &Default::default(), &mut Decider::default())
            .unwrap()
    });
    let (_, write) = counted(|| {
        let options = catallax_step::StepOptions {
            seams: catallax_step::Seams::Required,
            ..Default::default()
        };
        catallax_step::write_step(
            model,
            &[body],
            &options,
            &mut Decider::default(),
            &mut Vec::new(),
        )
        .unwrap()
    });
    let (bytes, save) = counted(|| write_body(&built, &mut Decider::default()).unwrap());
    let (_, open) = counted(|| read_body(&bytes, &mut Decider::default()).unwrap());
    let costs = vec![
        ("save", save),
        ("open", open),
        ("build", build),
        ("display", draw),
        ("mass", weigh),
        ("box", reach),
        ("STEP", write),
    ];
    (built, costs)
}

/// Neither the charged work nor the arithmetic that is only counted may grow
/// with the square of the walls. Longer numbers for a larger part cost up to
/// twice as much for each wall, and a square costs four times or more. The plate
/// of 400 holes and every other part here fit one request's allowance.
#[test]
fn work_grows_with_the_walls_and_not_with_their_square() {
    for (name, few, many, times) in [
        (
            "gear",
            bored(&gear(2.0, 17, 0.05)),
            bored(&gear(2.0, 68, 0.05)),
            4,
        ),
        ("pulley", bored(&pulley(20)), bored(&pulley(80)), 4),
        ("plate", drilled(5), drilled(20), 16),
    ] {
        let (_, few) = costs(&few);
        let (_, many) = costs(&many);
        for ((stage, few), (_, many)) in few.into_iter().zip(many) {
            for (kind, few, many) in [
                ("charged", few.used, many.used),
                ("counted", few.uncharged, many.uncharged),
            ] {
                eprintln!("{name}, {stage}: {few} to {many} {kind}");
                assert!(
                    many <= few * times * 2 + 10_000,
                    "{name}, {stage}: {few} {kind} for the few walls, {many} for {times} times as many"
                );
            }
        }
    }
}

/// A saved part holds what defines its walls once, not the tables that follow and
/// not the same numbers again for each like wall. A gear of 200 teeth has 2,803
/// faces.
#[test]
fn a_gear_of_200_teeth_is_saved_and_opened_within_one_request() {
    let built = evaluate(&bored(&gear(2.0, 200, 0.05)), &mut Decider::default()).unwrap();
    let (bytes, save) = counted(|| write_body(&built, &mut Decider::default()).unwrap());
    let (read, open) = counted(|| read_body(&bytes, &mut Decider::default()).unwrap());
    eprintln!(
        "{} bytes, {} to save, {} to open",
        bytes.len(),
        save.used,
        open.used
    );
    for work in [save, open] {
        assert!(work.used < catallax_app::TARGET_BUILD_WORK, "{work:?}");
    }
    assert_eq!(
        read.model.counts(read.result),
        built.model.counts(built.result)
    );
    assert_eq!(write_body(&read, &mut Decider::default()).unwrap(), bytes);
}

/// What the sine and cosine of an angle in degrees cost once at the precision that
/// mass asks for, however large the part is.
const ANGLE: u64 = 10_000_000;

/// A turned copy's display and mass come from the body it was copied from, at
/// that body's cost, and are where the turn takes them.
#[test]
fn a_turned_copy_is_drawn_and_weighed_as_its_source_was() {
    let outline = pulley(50);
    let mut built = evaluate(&bored(&outline), &mut Decider::default()).unwrap();
    let source = built.result;
    let expected = 20.0 * area(&outline) - 720.0 * PI;
    let whole = Rational::from_i64;
    let axis = |x, y, z| RVector3::new(whole(x), whole(y), whole(z));
    let general = Pose::from_rational(
        Rotation::from_quaternion(whole(5), whole(2), whole(-1), whole(3)).unwrap(),
        axis(7, -4, 11),
    );
    let origin = RPoint3::new(whole(0), whole(0), whole(0));
    let rooted =
        Isometry::around_axis(&origin, &axis(0, 0, 1), &whole(17), &mut Decider::default());
    let mirrored = Isometry::reflection(&origin, &axis(3, 1, 2)).unwrap();
    let (drawn, draw) = counted(|| display(&built.model, source).unwrap());
    let (weighed, weigh) = counted(|| mass(&built.model, source));
    let boxed = |model: &Model, body| {
        catallax_measure::bounding_box(model, body, &Default::default(), &mut Decider::default())
            .unwrap()
    };
    let (_, reach) = counted(|| boxed(&built.model, source));
    close("pulley", weighed.volume.lo.to_f64_nearest(), expected, 1e-4);
    for (name, map) in [
        ("in space", Isometry::from(&general)),
        ("by 17 degrees", rooted.unwrap()),
        ("mirrored", mirrored),
    ] {
        let copy = transformed_body(&mut built.model, source, &map, Clone::clone);
        let (mesh, work) = counted(|| display(&built.model, copy).unwrap());
        assert!(
            work.used <= draw.used * 5 / 4 + ANGLE,
            "{name}: {work:?} after {draw:?}"
        );
        assert_eq!(mesh.triangles.len(), drawn.triangles.len(), "{name}");
        close(name, enclosed(&mesh), expected, 1e-3 * expected);
        let faces = built.model.faces_of_body(copy);
        assert!(mesh.faces.iter().map(|face| face.face).eq(faces), "{name}");
        let tolerance = catallax_mesh::MeshOptions::default().chord_tolerance;
        assert!(
            mesh.faces
                .iter()
                .all(|face| face.max_chord_error <= tolerance)
        );

        let (moved, work) = counted(|| mass(&built.model, copy));
        assert!(
            work.used <= weigh.used * 5 / 4 + ANGLE,
            "{name}: {work:?} after {weigh:?}"
        );
        let [own, turned] = [&weighed.volume, &moved.volume];
        assert!(
            own.lo <= turned.hi && turned.lo <= own.hi,
            "{name}: {turned:?} is not {own:?}"
        );
        let (_, work) = counted(|| boxed(&built.model, copy));
        assert!(
            work.used <= reach.used * 8 + ANGLE,
            "{name}: {work:?} after {reach:?}"
        );
        // The pulley's own centre is on its axis, ten up.
        let centre = map.apply_point(&RPoint3::new(whole(0), whole(0), whole(10)).to_real());
        let centre = [&centre.x, &centre.y, &centre.z].map(|x| x.approx().mid());
        for (found, expected) in moved.centroid.unwrap().iter().zip(centre) {
            close(name, found.lo.to_f64_nearest(), expected, 1e-3);
        }
        let trace = |tensor: &catallax_measure::InertiaTensor| -> f64 {
            (0..3).map(|i| tensor[i][i].lo.to_f64_nearest()).sum()
        };
        let [own, turned] = [&weighed.inertia, &moved.inertia].map(|x| trace(x.as_ref().unwrap()));
        close(name, turned, own, 1e-9 * own);
    }
}

/// The volume inside a closed mesh.
fn enclosed(mesh: &Mesh) -> f64 {
    mesh.triangles
        .iter()
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|i| mesh.positions[i]);
            let cross = [0, 1, 2].map(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                b[j] * c[k] - b[k] * c[j]
            });
            (0..3).map(|i| a[i] * cross[i]).sum::<f64>() / 6.0
        })
        .sum()
}
