//! Draft on a part that is not exact (RECIPE.md section 4.10).
//!
//! Every volume is worked out by hand: the area of the section at each height,
//! summed over the height.
#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::{
    EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::{Blend, BooleanKind, Draft, EditSolid};
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{EdgeSelection, FaceRef, Recipe, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;

#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

/// A 20 x 16 x 6 mm block with a 6 mm bore, one corner 0.003 mm off its faces.
const LOOSE: &[u8] = include_bytes!("fixtures/bored-block.step");

/// The solid of one recipe step, with its faces' names.
fn made(step: &Value) -> EditSolid {
    let recipe = json!({"format": catallax_recipe::FORMAT, "name": "made",
        "steps": [step], "result": step["id"]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec).unwrap()
}

fn block(id: &str, at: [&str; 3], size: [&str; 3]) -> EditSolid {
    made(&json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}}))
}

/// A regular prism upright on a plane at a height.
fn regular(id: &str, sides: u32, radius: f64, [low, high]: [f64; 2]) -> EditSolid {
    let at = |k: u32| {
        let turn = 2.0 * PI * f64::from(k) / f64::from(sides);
        let place = |middle: f64, x: f64| format!("{:.9}", middle + radius * x);
        json!([place(20.0, turn.cos()), place(15.0, turn.sin())])
    };
    let lines: Vec<Value> = (0..sides)
        .map(|k| json!({"kind": "line", "id": format!("side{k}"), "to": at(k + 1)}))
        .collect();
    let recipe = json!({"format": catallax_recipe::FORMAT, "name": "made",
        "steps": [
            {"id": "outline", "op": "sketch", "loops": [lines],
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", low.to_string()]}},
            {"id": id, "op": "extrude", "profile": "outline", "distance": (high - low).to_string()}],
        "result": id});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec).unwrap()
}

fn rod(id: &str, at: [&str; 3], radius: &str, height: &str) -> EditSolid {
    made(
        &json!({"id": id, "op": "cylinder", "radius": radius, "height": height,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}}),
    )
}

/// The faces of a body whose names, written out, a rule takes.
fn named(solid: &EditSolid, takes: impl Fn(&str) -> bool) -> Vec<FaceRef> {
    let mut all = Vec::new();
    for origins in solid.origins() {
        let origin = serde_json::to_value(&origins[0]).unwrap();
        if takes(&origin.to_string()) {
            all.push(serde_json::from_value(json!({"face": origin})).unwrap());
        }
    }
    assert!(!all.is_empty());
    all
}

fn sides(solid: &EditSolid) -> Vec<FaceRef> {
    named(solid, |name| {
        !name.contains("start") && !name.contains("end")
    })
}

/// Up from a plane square to the pull at a height.
fn up(z: f64, degrees: f64) -> Draft {
    Draft {
        pull: [0.0, 0.0, 1.0],
        neutral: [[0.0, 0.0, z], [0.0, 0.0, 1.0]],
        degrees,
    }
}

/// The volume of a drafted body, by the drawing of the file it is written to.
fn volume(solid: &EditSolid) -> f64 {
    let dec = &mut Decider::default();
    let published = solid.publish(dec).unwrap();
    assert!(published.tolerance_mm.to_f64_nearest() < 1e-4);
    drawn(&published.opened)
}

fn drawn(opened: &OpenedStep) -> f64 {
    let options = catallax_mesh::preview::PreviewOptions {
        chord_tolerance: Rational::parse("0.0005").unwrap(),
        ..Default::default()
    };
    let mut sum = 0.0;
    for i in 0..opened.bodies().len() {
        let Some(BodyView::Tolerant { import, body }) = opened.body(i) else {
            panic!("a result is always a tolerant body");
        };
        let dec = &mut Decider::default();
        let mesh = drawing::of_opened(import, body, &options, dec);
        let mesh = mesh.unwrap();
        for t in &mesh.triangles {
            let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
            sum += (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0;
        }
    }
    sum
}

/// The sum of a section's area over the height, by Simpson's rule in many steps.
fn summed(area: impl Fn(f64) -> f64, [low, high]: [f64; 2]) -> f64 {
    let n = 20_000;
    let h = (high - low) / f64::from(n);
    let one = |k: i32| {
        let z = low + f64::from(k) * h;
        (area(z) + 4.0 * area(z + 0.5 * h) + area(z + h)) * h / 6.0
    };
    (0..n).map(one).sum()
}

fn near(name: &str, found: f64, right: f64) {
    assert!(
        (found - right).abs() <= 1e-4 * right.abs(),
        "{name}: {found} for {right}"
    );
}

fn drafted(solid: &EditSolid, faces: &[FaceRef], draft: &Draft) -> EditSolid {
    solid
        .draft(faces, draft, None, &mut Decider::default())
        .unwrap_or_else(|why| panic!("{draft:?}: {why:?}"))
}

fn slope(degrees: f64) -> f64 {
    degrees.to_radians().tan()
}

/// Straight and round walls, about a plane below, through and above the part.
#[test]
fn walls_lean_about_the_neutral_plane() {
    let plain = block("box", ["0", "0", "0"], ["20", "16", "6"]);
    let bored = plain
        .boolean(
            &rod("bore", ["10", "8", "-1"], "3", "8"),
            BooleanKind::Subtract,
            &mut Decider::default(),
        )
        .unwrap();
    for (height, degrees) in [
        (0.0, 5.0),
        (3.0, 5.0),
        (6.0, 5.0),
        (0.0, -5.0),
        (3.0, -12.5),
    ] {
        let t = slope(degrees);
        let draft = up(height, degrees);
        let name = format!("{degrees} degrees from {height}");
        let block = |z: f64| {
            let d = t * (z - height);
            (20.0 - 2.0 * d) * (16.0 - 2.0 * d)
        };
        let all = sides(&bored);
        let outside = named(&bored, |name| name.contains("box") && name.contains("side"));
        let bore = named(&bored, |name| name.contains("bore"));
        let straight = summed(|z| block(z) - 9.0 * PI, [0.0, 6.0]);
        near(&name, volume(&drafted(&bored, &outside, &draft)), straight);
        // The bore's wall leans into the material too.
        let cone = |z: f64| PI * (3.0 + t * (z - height)).powi(2);
        let both = summed(|z| block(z) - cone(z), [0.0, 6.0]);
        near(&name, volume(&drafted(&bored, &all, &draft)), both);
        let alone = summed(|z| 320.0 - cone(z), [0.0, 6.0]);
        near(&name, volume(&drafted(&bored, &bore, &draft)), alone);
    }
}

/// Walls that go on into each other through rounded corners still do.
#[test]
fn rounded_corners_go_along_with_their_walls() {
    let dec = &mut Decider::default();
    let plain = block("box", ["0", "0", "0"], ["20", "16", "6"]);
    let names: Vec<Value> = sides(&plain)
        .iter()
        .map(|face| serde_json::to_value(face).unwrap()["face"].clone())
        .collect();
    assert_eq!(names.len(), 4);
    let mut pairs = Vec::new();
    for i in 0..4 {
        for j in 0..i {
            pairs.push(json!([{"between": [names[i], names[j]]}]));
        }
    }
    // Two of the six pairs are opposite walls, which share no edge.
    let mut round = plain;
    let mut corners = 0;
    for pair in pairs {
        let edges: EdgeSelection = serde_json::from_value(pair).unwrap();
        let step = StepId::new(format!("round{corners}")).unwrap();
        if let Ok(next) = round.blend(&edges, Blend::Round(3.0), false, &step, dec) {
            round = next;
            corners += 1;
        }
    }
    assert_eq!(corners, 4);
    let walls = named(&round, |name| {
        name.contains("blend") || !name.contains("start") && !name.contains("end")
    });
    assert_eq!(walls.len(), 8);
    for degrees in [3.0, -3.0] {
        let area = |z: f64| {
            let d = slope(degrees) * z;
            (20.0 - 2.0 * d) * (16.0 - 2.0 * d) - (4.0 - PI) * (3.0 - d).powi(2)
        };
        let found = volume(&drafted(&round, &walls, &up(0.0, degrees)));
        near("rounded", found, summed(area, [0.0, 6.0]));
    }
}

/// A bevel that a wall passes is gone, and so is a top that four walls close over.
#[test]
fn what_a_wall_passes_is_gone() {
    let dec = &mut Decider::default();
    let t: f64 = 0.3;
    let plain = block("box", ["0", "0", "0"], ["20", "16", "6"]);
    let top = named(&plain, |name| name.contains("end"));
    let front = sides(&plain);
    let edge = json!([{"between": [
        serde_json::to_value(&top[0]).unwrap()["face"],
        serde_json::to_value(&front[0]).unwrap()["face"]]}]);
    let edge: EdgeSelection = serde_json::from_value(edge).unwrap();
    let step = StepId::new("bevel").unwrap();
    let bevelled = plain
        .blend(&edge, Blend::Bevel([1.0, 1.0]), false, &step, dec)
        .unwrap();
    let found = volume(&drafted(
        &bevelled,
        &front[..1],
        &up(0.0, t.atan().to_degrees()),
    ));
    // The wall is one of the two kinds of side.
    let right = [20.0, 16.0].map(|long| 1920.0 - long * t * 18.0);
    assert!(
        right.iter().any(|v| (found - v).abs() < 1e-3),
        "{found} for {right:?}"
    );

    // A round wall closes to a tip under its cap.
    let post = rod("post", ["0", "0", "0"], "3", "10");
    let cone = drafted(&post, &sides(&post), &up(0.0, 30.0));
    near("cone", volume(&cone), 9.0 * PI * (3.0 / slope(30.0)) / 3.0);

    let cube = block("cube", ["0", "0", "0"], ["10", "10", "6"]);
    let tip = drafted(&cube, &sides(&cube), &up(0.0, 45.0));
    near("pyramid", volume(&tip), 500.0 / 3.0);
    // Four walls meet at the tip. Where one of them leans otherwise, they meet in
    // two corners with an edge between.
    let walls = sides(&tip);
    for degrees in [50.0, 40.0] {
        let c = slope(degrees);
        let end = (10.0 / (1.0 + c)).min(5.0);
        let area = |z: f64| (10.0 - 2.0 * z) * (10.0 - z - c * z);
        let found = volume(&drafted(&tip, &walls[..1], &up(0.0, degrees)));
        near("one wall of four", found, summed(area, [0.0, end]));
    }
}

/// A part that the neutral plane does not come to is tilted about it all the same.
#[test]
fn a_part_above_the_neutral_plane_is_not_lost() {
    let plain = block("box", ["0", "0", "50"], ["20", "16", "6"]);
    let area = |z: f64| {
        let d = slope(0.25) * z;
        (20.0 - 2.0 * d) * (16.0 - 2.0 * d)
    };
    let found = volume(&drafted(&plain, &sides(&plain), &up(0.0, 0.25)));
    near("above", found, summed(area, [50.0, 56.0]));
}

/// A boss stays where it stands when the wall below it leans in under it, and so does
/// a solid that has no chosen face, though the neutral plane does not come to it.
#[test]
fn what_no_wall_belongs_to_stays() {
    let dec = &mut Decider::default();
    let plain = block("box", ["0", "0", "0"], ["20", "16", "6"]);
    let walls = sides(&plain);
    let mut all = plain;
    for other in [
        block("boss", ["13", "4", "6"], ["6", "8", "4"]),
        block("apart", ["40", "0", "3"], ["5", "5", "5"]),
    ] {
        all = all.boolean(&other, BooleanKind::Unite, dec).unwrap();
    }
    // At the top the wall comes in by 1.6 mm, and the boss stands 1 mm from it.
    let area = |z: f64| {
        let d = slope(15.0) * z;
        (20.0 - 2.0 * d) * (16.0 - 2.0 * d)
    };
    let found = volume(&drafted(&all, &walls, &up(0.0, 15.0)));
    near(
        "boss",
        found,
        summed(area, [0.0, 6.0]) + 6.0 * 8.0 * 4.0 + 125.0,
    );
}

/// The walls of a hole that meet inside the part end there, and past the place where
/// they meet the part is whole.
#[test]
fn a_hole_ends_where_its_walls_meet() {
    let dec = &mut Decider::default();
    let plain = block("box", ["0", "0", "0"], ["40", "30", "20"]);
    let t: f64 = 0.5;
    let draft = up(20.0, t.atan().to_degrees());
    let mut cut = |tool: EditSolid| {
        let holed = plain.boolean(&tool, BooleanKind::Subtract, dec).unwrap();
        let walls = named(&holed, |name| {
            name.contains("hole") && name.contains("side")
        });
        volume(&drafted(&holed, &walls, &draft))
    };
    // A pyramid, a roof that is half as deep as it is wide over t, and a cone.
    let square = cut(block("hole", ["16", "11", "-1"], ["8", "8", "22"]));
    near("square", square, 24000.0 - 64.0 * 8.0 / 3.0);
    let pocket = cut(block("hole", ["16", "11", "5"], ["8", "8", "16"]));
    near("pocket", pocket, 24000.0 - 64.0 * 8.0 / 3.0);
    let slot = cut(block("hole", ["14", "12", "-1"], ["12", "6", "22"]));
    near(
        "slot",
        slot,
        24000.0 - (6.0 * 6.0 * 6.0 / 2.0 + 36.0 * 6.0 / 3.0),
    );
    let round = cut(rod("hole", ["20", "15", "-1"], "5", "22"));
    near("round", round, 24000.0 - 25.0 * PI * 10.0 / 3.0);

    // Past the place where the walls of a pentagon meet they lean out of the block's
    // side, and no piece may stay there.
    let area = 5.0 * 18.0 * (0.4 * PI).sin();
    let deep = 6.0 * (0.2 * PI).cos() / t;
    for (height, degrees) in [(0.0, -1.0), (20.0, 1.0)] {
        let holed = plain
            .boolean(
                &regular("hole", 5, 6.0, [-1.0, 21.0]),
                BooleanKind::Subtract,
                dec,
            )
            .unwrap();
        let walls = named(&holed, |name| {
            name.contains("hole") && name.contains("side")
        });
        let draft = up(height, degrees * t.atan().to_degrees());
        let found = volume(&drafted(&holed, &walls, &draft));
        near("pentagon", found, 24000.0 - area * deep / 3.0);
        // The same with the outside leaning out in one step, to 40 + h by 30 + h.
        if height.total_cmp(&0.0).is_eq() {
            let all = named(&holed, |name| name.contains("side"));
            let found = volume(&drafted(&holed, &all, &draft));
            let outside = summed(|h| (40.0 + h) * (30.0 + h), [0.0, 20.0]);
            near("pentagon and outside", found, outside - area * deep / 3.0);
        }
    }

    // Walls that would meet before they begin leave nothing of a hole or a boss.
    let far = up(0.0, t.atan().to_degrees());
    let boss = plain
        .boolean(
            &block("hole", ["16", "11", "20"], ["8", "8", "14"]),
            BooleanKind::Unite,
            dec,
        )
        .unwrap();
    let walls = named(&boss, |name| name.contains("hole") && name.contains("side"));
    near("no boss", volume(&drafted(&boss, &walls, &far)), 24000.0);
    let under = plain
        .boolean(
            &block("hole", ["16", "11", "-1"], ["8", "8", "12"]),
            BooleanKind::Subtract,
            dec,
        )
        .unwrap();
    let walls = named(&under, |name| {
        name.contains("hole") && name.contains("side")
    });
    near("no hole", volume(&drafted(&under, &walls, &draft)), 24000.0);

    // About a plane that is not quite square to the pull the wall is no cone, and its
    // lines come together over a small piece and not in a tip.
    let holed = plain
        .boolean(
            &rod("hole", ["20", "15", "-1"], "5", "22"),
            BooleanKind::Subtract,
            dec,
        )
        .unwrap();
    let wall = named(&holed, |name| {
        name.contains("hole") && name.contains("side")
    });
    // A file with few digits has the wall's axis a little off the pull.
    let few = [1e-5, 0.0, 1.0];
    let along = Draft {
        pull: few,
        neutral: [[20.0, 15.0, 20.0], few],
        ..draft
    };
    let found = volume(&drafted(&holed, &wall, &along));
    near("few digits", found, 24000.0 - 25.0 * PI * 10.0 / 3.0);
    let leaning = Draft {
        neutral: [[20.0, 15.0, 20.0], few],
        ..draft
    };
    let refused = holed.draft(&wall, &leaning, None, dec).unwrap_err();
    assert_eq!(refused.code, "tolerant.draft");
}

/// A wall that goes through a bore behind it opens the bore.
#[test]
fn a_wall_opens_the_bore_behind_it() {
    let bored = block("box", ["0", "0", "0"], ["20", "20", "6"])
        .boolean(
            &rod("bore", ["2.5", "10", "-1"], "2", "8"),
            BooleanKind::Subtract,
            &mut Decider::default(),
        )
        .unwrap();
    let degrees = 0.2f64.atan().to_degrees();
    let mut found: Vec<f64> = named(&bored, |name| name.contains("box") && name.contains("side"))
        .iter()
        .map(|wall| {
            volume(&drafted(
                &bored,
                std::slice::from_ref(wall),
                &up(0.0, degrees),
            ))
        })
        .collect();
    found.sort_by(f64::total_cmp);
    // Three walls keep clear of the bore. What the fourth takes away it takes from
    // the bore too.
    let clear = 6.0 * (400.0 - 4.0 * PI) - 20.0 * 0.2 * 18.0;
    let passed = summed(
        |z| {
            let h: f64 = 2.5 - 0.2 * z;
            if h >= 2.0 {
                return 0.0;
            }
            4.0 * (h / 2.0).acos() - h * (4.0 - h * h).sqrt()
        },
        [0.0, 6.0],
    );
    for v in &found[..3] {
        near("clear of the bore", *v, clear);
    }
    near("into the bore", found[3], clear + passed);
}

/// About a plane that is not square to the pull a round wall is no cone.
#[test]
fn a_round_wall_leans_about_a_slanted_plane() {
    let disc = rod("disc", ["0", "0", "0"], "8", "2");
    let draft = Draft {
        pull: [0.0, 0.0, 1.0],
        neutral: [[0.0, 0.0, 1.0], [1.0, 2.0, 8.0]],
        degrees: 45.0,
    };
    // From the axis the wall is 9 - z - cos u - 2 sin u away.
    let found = volume(&drafted(&disc, &sides(&disc), &draft));
    near("slanted", found, 401.0 * PI / 3.0);
}

/// A recipe goes on from an opened part with a loose corner, and the result opens
/// again from its own file.
#[test]
fn an_opened_part_takes_a_draft() {
    let dec = &mut Decider::default();
    let sha256 = catallax_import::sha256_hex(LOOSE);
    let step = StepId::new("part").unwrap();
    let opened = Arc::new(open_step(LOOSE, &sha256, &step, Default::default(), dec).unwrap());
    let solid = EditSolid::of_opened(&opened, &step, None, dec).unwrap();
    let whole = drawn(&solid.publish(dec).unwrap().opened);
    let build = |face: &FaceRef, angle: &str| {
        let recipe = json!({
            "format": catallax_recipe::FORMAT, "name": "part", "result": "draft",
            "steps": [
                {"id": "part", "op": "import_step",
                    "file": {"name": "part.step", "sha256": sha256},
                    "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
                {"id": "draft", "op": "draft", "body": "part", "faces": [face],
                    "pull": ["0", "0", "1"], "angle": angle,
                    "neutral": {"point": ["0", "0", "0"], "normal": ["0", "0", "1"]}}]});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let files = ImportFiles::from([(sha256.clone(), LOOSE)]);
        let opened = OpenedFiles::from([(sha256.clone(), Arc::clone(&opened))]);
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
    };
    let mut walls = [0; 3];
    for face in named(&solid, |_| true) {
        match build(&face, "10") {
            Ok(EvaluationOutcome::Tolerant(result)) => {
                // Opening took the loose corner 0.003 mm to its faces, and a draft
                // knows the part no better.
                let known = result.tolerance_mm().to_f64_nearest();
                assert!((0.003..0.0031).contains(&known), "{known}");
                let lost = whole - drawn(result.opened());
                // A wall 20 or 16 mm long, or the bore's.
                let t = slope(10.0);
                let bore = summed(|z| PI * ((3.0 + t * z).powi(2) - 9.0), [0.0, 6.0]);
                let all = [20.0 * t * 18.0, 16.0 * t * 18.0, bore];
                let k = all.iter().position(|v| (lost - v).abs() < 0.5);
                walls[k.unwrap_or_else(|| panic!("{lost} for {all:?}"))] += 1;
            }
            // The base and the top lie square to the pull.
            Err(why) => assert!(
                format!("{why:?}").contains("parallel-face-normal"),
                "{why:?}"
            ),
            other => panic!("{other:?}"),
        }
    }
    assert_eq!(walls, [2, 2, 1]);
}

/// A draft with no result says why in terms of the part.
#[test]
fn a_draft_that_has_no_shape_is_refused() {
    let plain = block("box", ["0", "0", "0"], ["20", "16", "6"]);
    let dec = &mut Decider::default();
    let mut code =
        |faces: &[FaceRef], draft: &Draft| plain.draft(faces, draft, None, dec).unwrap_err().code;
    let walls = sides(&plain);
    let base = named(&plain, |name| name.contains("start"));
    assert_eq!(code(&base, &up(0.0, 5.0)), "draft.parallel-face-normal");
    assert_eq!(code(&walls, &up(0.0, 90.0)), "draft.angle");
    let beside = Draft {
        pull: [0.0, 0.0, 1.0],
        neutral: [[-5.0, -5.0, 0.0], [1.0, 0.0, 0.0]],
        degrees: 5.0,
    };
    assert_eq!(code(&walls, &beside), "draft.missing-neutral");
}

/// A face of a smooth form goes smoothly into its neighbours. The search for a corner once
/// intersected two of those, which halves all over their contact and ran for many minutes.
#[test]
fn a_draft_of_a_smooth_form_ends_within_its_allowance() {
    let recipe = Recipe::parse(include_str!("fixtures/form-draft.json")).unwrap();
    let (result, work) = catallax_numbers::with_operation_budget(20_000_000, || {
        catallax_features::evaluate_incremental_outcome(
            &recipe,
            None,
            &Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted, "{work:?}");
    let Err(catallax_features::BuildError::Geometry { refusal, .. }) = result else {
        panic!("a wall that tilts away from faces that stay smooth has no answer");
    };
    assert_eq!(refusal.code, "tolerant.draft");
}
