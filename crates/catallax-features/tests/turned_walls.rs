//! Walls and moves of ordinary turned parts from STEP files: countersunk holes,
//! frustums, chamfered pins, domes, tips.
//!
//! A turned face is its profile about an axis. A file may state a straight side of
//! it as a cone or as a line that is turned, with the axis either way, and the part
//! may stand anywhere and have any size. None of that may count: every part here is
//! built in several statements and places and held to its profile ([`drawn`]).
mod drawn;

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, StepId};
use drawn::{Ask, Curve, Drawn, Move, Open, P2, Pose, Side, Stated, To, Wall, judged_at, opened};
use serde_json::json;
use std::sync::Arc;

/// A profile of straight sides, through its corners in order.
fn straight(corners: &[P2]) -> Drawn {
    let next = corners.iter().skip(1).chain(&corners[..1]);
    Drawn(next.map(|p| To(*p)).collect())
}

/// Straight sides from a corner on, and a curve back to it or on from it.
fn sides(row: Vec<Side>) -> Drawn {
    Drawn(row)
}

/// The statements and places that each part is built in.
fn ways() -> [(Stated, Pose); 5] {
    let said = |down: bool, cones: bool| Stated { down, cones };
    let far = [31.7, -12.4, 55.3];
    [
        (said(false, false), Pose::default()),
        (
            said(false, false),
            Pose::along([0.0, 0.0, -1.0], [0.0; 3], 1.0),
        ),
        (
            said(true, false),
            Pose::along([0.0, 0.0, 1.0], [4.0, 0.0, -9.0], 1.0),
        ),
        (said(false, true), Pose::along([2.0, -1.0, 0.5], far, 1.0)),
        (said(true, true), Pose::along([-0.3, 0.8, -1.1], far, 1.0)),
    ]
}

/// Builds a part in every way and holds all asks to its profile.
fn told(name: &str, drawn: &Drawn, asks: &[Ask]) -> Vec<String> {
    let mut off = Vec::new();
    for (i, (stated, pose)) in ways().iter().enumerate() {
        let part = opened(&drawn.file(*stated, *pose));
        let name = format!("{name} {i}");
        off.extend(judged_at(&name, &part, (drawn, pose), None, asks));
    }
    off
}

fn countersunk() -> Drawn {
    straight(&[[3.0, 8.0], [1.8, 6.0], [1.8, 0.0], [10.0, 0.0], [10.0, 8.0]])
}

fn frustum() -> Drawn {
    straight(&[[0.0, 0.0], [3.0, 0.0], [1.5, 4.0], [0.0, 4.0]])
}

fn chamfered_pin() -> Drawn {
    straight(&[[0.0, 0.0], [8.0, 0.0], [8.0, 9.0], [7.0, 10.0], [0.0, 10.0]])
}

fn dome() -> Drawn {
    sides(vec![
        To([8.0, 0.0]),
        Curve(vec![[8.0, 4.4], [4.4, 8.0], [0.0, 8.0]]),
        To([0.0, 0.0]),
    ])
}

fn ogive() -> Drawn {
    sides(vec![
        To([6.0, -8.0]),
        To([6.0, 0.0]),
        Curve(vec![[6.0, 5.0], [3.0, 8.0], [0.0, 10.0]]),
        To([0.0, -8.0]),
    ])
}

/// Outside a cone narrows with height, and in a hole it widens.
#[test]
fn a_part_with_sloped_sides_is_hollowed_and_moved() {
    let taper = straight(&[[0.0, 0.0], [10.0, 0.0], [8.0, 10.0], [0.0, 10.0]]);
    let mut off = told(
        "countersunk",
        &countersunk(),
        &[Wall(1.0), Wall(2.0), Move(-0.5), Move(0.5), Open(&[4], 1.0)],
    );
    off.extend(told(
        "frustum",
        &frustum(),
        &[
            Wall(0.3),
            Wall(1.0),
            Move(-1.0),
            Move(1.0),
            Open(&[2], 0.5),
            Open(&[0, 2], 0.5),
            Open(&[1], 0.5),
        ],
    ));
    off.extend(told("taper", &taper, &[Wall(1.0), Move(-1.0), Move(2.0)]));
    off.extend(told(
        "chamfered pin",
        &chamfered_pin(),
        &[
            Wall(0.4),
            Wall(1.0),
            Wall(3.0),
            Move(-1.0),
            Move(1.0),
            Open(&[3], 1.5),
        ],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// Moved toward its axis, a cone stays as far as its own points do. How high they
/// are is not how high the tip of the moved cone is.
#[test]
fn a_cone_moved_to_its_axis_keeps_what_is_not_past_it() {
    let chamfered = straight(&[
        [1.05, 4.7],
        [1.05, 0.0],
        [10.0, 0.0],
        [10.0, 5.0],
        [1.35, 5.0],
    ]);
    let hourglass = straight(&[[3.0, 8.0], [1.0, 4.0], [3.0, 0.0], [10.0, 0.0], [10.0, 8.0]]);
    let pointed = straight(&[[0.0, 0.0], [8.0, 0.0], [0.0, 10.0]]);
    let drilled = straight(&[
        [0.0, 0.0],
        [10.0, 0.0],
        [10.0, 12.0],
        [2.5, 12.0],
        [2.5, 5.0],
        [0.0, 3.5],
    ]);
    let funnel = straight(&[[1.0, 0.0], [2.0, 0.0], [8.0, 10.0], [7.0, 10.0]]);
    let mut off = told(
        "chamfered hole",
        &chamfered,
        &[Move(0.6), Move(1.0), Move(1.2), Move(-0.3), Wall(0.5)],
    );
    off.extend(told(
        "hourglass",
        &hourglass,
        &[
            Move(0.5),
            Move(1.2),
            Move(2.0),
            Move(-0.5),
            Wall(0.8),
            Open(&[4], 0.8),
        ],
    ));
    off.extend(told(
        "pointed cone",
        &pointed,
        &[Wall(1.0), Wall(2.5), Move(-1.0), Move(1.0), Open(&[0], 1.0)],
    ));
    off.extend(told(
        "drilled",
        &drilled,
        &[Move(1.0), Move(2.6), Move(-1.0), Wall(1.0), Open(&[2], 1.0)],
    ));
    off.extend(told(
        "funnel",
        &funnel,
        &[Move(0.6), Move(1.3), Move(-0.2), Wall(0.2)],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// A curve that ends on its axis ends there in a smooth pole or in a tip. The one
/// goes along the axis, and round the other the moved face parts.
#[test]
fn a_curve_that_ends_on_its_axis_is_moved_there_too() {
    let dish = sides(vec![
        To([10.0, -6.0]),
        To([10.0, 4.0]),
        Curve(vec![[6.0, 4.0], [2.0, -1.0], [0.0, -1.0]]),
        To([0.0, -6.0]),
    ]);
    let lens = sides(vec![
        Curve(vec![[4.0, -4.0], [8.0, -2.0], [8.0, 0.0]]),
        Curve(vec![[8.0, 2.0], [4.0, 4.0], [0.0, 5.0]]),
        To([0.0, -5.0]),
    ]);
    // A tip that points into the part, at the end of a hole.
    let dimple = sides(vec![
        To([9.0, 0.0]),
        To([9.0, 8.0]),
        Curve(vec![[6.0, 7.5], [2.0, 6.0], [0.0, 3.0]]),
        To([0.0, 0.0]),
    ]);
    let mut off = told(
        "dome",
        &dome(),
        &[Wall(1.0), Wall(3.0), Move(1.0), Move(-1.0), Open(&[0], 1.0)],
    );
    off.extend(told(
        "dish",
        &dish,
        &[Wall(1.0), Move(1.0), Move(-1.0), Open(&[2], 1.0)],
    ));
    off.extend(told(
        "ogive",
        &ogive(),
        &[Wall(1.0), Move(1.0), Move(0.3), Move(-1.0), Open(&[0], 1.0)],
    ));
    off.extend(told("lens", &lens, &[Wall(1.0), Move(1.0), Move(-0.7)]));
    off.extend(told("dimple", &dimple, &[Wall(0.7), Move(0.7), Move(-0.7)]));
    assert!(off.is_empty(), "{off:#?}");
}

/// The same parts, small and large.
#[test]
fn the_size_of_a_turned_part_does_not_count() {
    let mut off = Vec::new();
    for size in [0.05, 40.0] {
        let pose = Pose::along([1.0, 2.0, -2.0], [3.0, 5.0, -7.0], size);
        for (name, drawn, asks) in [
            (
                "countersunk",
                countersunk(),
                [Wall(1.0), Move(0.5), Move(-0.5)],
            ),
            ("frustum", frustum(), [Wall(0.5), Move(1.0), Move(-1.0)]),
            ("dome", dome(), [Wall(1.0), Move(1.0), Move(-1.0)]),
            ("ogive", ogive(), [Wall(1.0), Move(1.0), Move(-1.0)]),
        ] {
            for cones in [false, true] {
                let stated = Stated { down: cones, cones };
                let part = opened(&drawn.file(stated, pose));
                let name = format!("{name} of size {size}");
                off.extend(judged_at(&name, &part, (&drawn, &pose), None, &asks));
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A profile with many waves.
#[test]
fn a_wavy_turned_face_is_moved() {
    let mut row: Vec<P2> = (1..=9)
        .map(|i| {
            let x = if i % 2 == 1 { 18.8 } else { 21.2 };
            [x, 4.0 * f64::from(i)]
        })
        .collect();
    row.push([20.0, 40.0]);
    let wave = sides(vec![
        To([20.0, 0.0]),
        Curve(row),
        To([0.0, 40.0]),
        To([0.0, 0.0]),
    ]);
    let off = told(
        "wave",
        &wave,
        &[Wall(0.5), Wall(1.5), Move(1.5), Move(-1.0)],
    );
    assert!(off.is_empty(), "{off:#?}");
}

/// As the app has it: a file is imported, and a step of the recipe goes on from
/// it.
#[test]
fn a_turned_part_is_hollowed_by_a_recipe() {
    for (name, drawn) in [
        ("countersunk", countersunk()),
        ("frustum", frustum()),
        ("chamfered pin", chamfered_pin()),
        ("dome", dome()),
    ] {
        for (stated, pose) in ways() {
            let bytes = drawn.file(stated, pose);
            let sha256 = catallax_import::sha256_hex(bytes.as_bytes());
            let dec = &mut Decider::default();
            let step = StepId::new("part").unwrap();
            let source = open_step(bytes.as_bytes(), &sha256, &step, Default::default(), dec);
            let source = OpenedFiles::from([(sha256.clone(), Arc::new(source.unwrap()))]);
            let files = ImportFiles::from([(sha256.clone(), bytes.as_bytes())]);
            for next in [
                json!({"id": "next", "op": "shell", "body": "part", "open": [], "thickness": "1"}),
                json!({"id": "next", "op": "offset", "body": "part", "distance": "-0.5"}),
            ] {
                let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": [
                    {"id": "part", "op": "import_step",
                        "file": {"name": "part.step", "sha256": sha256},
                        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
                    next], "result": "next"});
                let recipe = Recipe::parse(&recipe.to_string()).unwrap();
                let dec = &mut Decider::default();
                let built = evaluate_outcome_with_opened(&recipe, None, &files, &source, dec);
                assert!(
                    matches!(
                        built,
                        Ok(EvaluationOutcome::Model(ref body))
                            if body.checkpoint().is_some() || body.opened().is_some()
                    ),
                    "{name} {stated:?} {pose:?}: {:?}",
                    built.err()
                );
            }
        }
    }
}
