//! Splits an opened part within its tolerance, and sweeps profiles up to its
//! faces. Every expected volume is a formula of the part's own sizes.

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, TolerantEvaluation,
    evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::{EditSheet, EditSolid};
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
use catallax_mesh::preview::PreviewOptions;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::{FaceRef, Origin, Recipe, Role, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;

mod drawn;
use drawn::{Curve, Drawn, To, exact};

/// A block of 20 by 16 by 6 mm with a bore of 3 mm radius through its middle and
/// one corner 0.003 mm off its faces, so it has no exact model.
const BLOCK: &[u8] = include_bytes!("fixtures/bored-block.step");
const WHOLE: f64 = 20.0 * 16.0 * 6.0 - 54.0 * PI;
const TOP: &str = "#127";
const BASE: &str = "#112";
const SIDE: &str = "#151";
const BORE: &str = "#187";

fn opened(bytes: &[u8]) -> Arc<OpenedStep> {
    let sha256 = catallax_import::sha256_hex(bytes);
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    Arc::new(open_step(bytes, &sha256, &step, Default::default(), dec).unwrap())
}

fn build(steps: &[Value]) -> Result<Arc<TolerantEvaluation>, BuildError> {
    let sha256 = catallax_import::sha256_hex(BLOCK);
    let mut all = vec![
        json!({"id": "part", "op": "import_step", "pose": pose(["0", "0", "0"]),
        "file": {"name": "part.step", "sha256": sha256}}),
    ];
    all.extend(steps.iter().cloned());
    let result = all.last().unwrap()["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part", "steps": all,
        "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let files = ImportFiles::from([(sha256.clone(), BLOCK)]);
    let opened = OpenedFiles::from([(sha256, opened(BLOCK))]);
    let dec = &mut Decider::default();
    let (built, _) = with_operation_budget(20_000_000, || {
        evaluate_outcome_with_opened(&recipe, None, &files, &opened, dec)
    });
    built.map(|built| match built {
        EvaluationOutcome::Tolerant(result) => result,
        other => panic!("{other:?}"),
    })
}

/// The volume inside a fine drawing of the solids of an opened file.
fn drawn_volume(opened: &OpenedStep, chord: &str) -> f64 {
    let options = PreviewOptions {
        chord_tolerance: Rational::parse(chord).unwrap(),
        ..Default::default()
    };
    let bodies = (0..opened.bodies().len()).map(|i| {
        let Some(BodyView::Tolerant { import, body }) = opened.body(i) else {
            panic!("a result is always a tolerant body");
        };
        let dec = &mut Decider::default();
        let mesh = drawing::of_opened(import, body, &options, dec).unwrap();
        assert_eq!(mesh.faces.len(), import.bodies()[body].counts().faces);
        let of = |t: [usize; 3]| {
            let [a, b, c] = t.map(|i| mesh.positions[i]);
            (a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0]))
                / 6.0
        };
        mesh.triangles.iter().map(|t| of(t.vertices)).sum::<f64>()
    });
    bodies.sum()
}

/// The volume of a body as it is written.
fn volume_of(solid: &EditSolid) -> f64 {
    let written = solid.publish(&mut Decider::default()).unwrap();
    drawn_volume(&written.opened, "0.0001")
}

/// The volume of a result, which reads again from the file it is saved as.
fn volume(steps: &[Value]) -> f64 {
    let built = build(steps).unwrap_or_else(|e| panic!("{e:?}"));
    // One corner of the block is written 0.003 mm off its flats. What has none of its
    // three faces is known better.
    let known = built.tolerance_mm().to_f64_nearest();
    assert!(known < 1e-4 || (0.003..0.0031).contains(&known), "{known}");
    assert!(built.face_origins().values().all(|own| !own.is_empty()));
    let again = opened(built.step_bytes().unwrap());
    assert_eq!(again.bodies().len(), built.opened().bodies().len());
    drawn_volume(built.opened(), "0.0001")
}

fn refusal(steps: &[Value]) -> &'static str {
    match build(steps) {
        Err(BuildError::Geometry { refusal, .. }) => refusal.code,
        Err(other) => panic!("{other:?}"),
        Ok(_) => panic!("a step was built that has no result"),
    }
}

fn near(found: f64, wanted: f64) {
    assert!((found - wanted).abs() < 2e-2, "{found} for {wanted}");
}

fn pose(at: [&str; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at})
}

/// A quarter turn that has local z along y and local x along x, local y down.
fn along_y(at: [&str; 3]) -> Value {
    json!({"rotation": ["1", "-1", "0", "0"], "translation": at})
}

fn rectangle(id: &str, plane: Value, [u, v]: [[&str; 2]; 2]) -> Value {
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    json!({"id": id, "op": "sketch", "plane": plane, "loops": [[
        line("a", [u[1], v[0]]), line("b", [u[1], v[1]]),
        line("c", [u[0], v[1]]), line("d", [u[0], v[0]]),
    ]]})
}

fn face(key: &str) -> Value {
    json!({"face": {"step": "part", "role": {"imported": {"key": key}}}})
}

fn up_to(profile: &str, direction: [&str; 3], limit: &str) -> Value {
    json!({"id": "sweep", "op": "extrude_to", "target": "part", "profile": profile,
        "direction": direction, "limit": face(limit)})
}

fn with_part(kind: &str) -> Value {
    json!({"id": "all", "op": "boolean", "kind": kind, "target": "part", "tool": "sweep"})
}

/// The area of a circle past a line at a distance from its middle.
fn segment(r: f64, d: f64) -> f64 {
    r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
}

#[test]
fn a_plane_parts_a_part_into_two_that_make_up_the_whole() {
    let split = |plane: Value, keep: &str| {
        volume(&[
            json!({"id": "half", "op": "split", "target": "part", "plane": plane,
            "keep": keep}),
        ])
    };
    // Along x at 1.5 mm, through the bore. A turn about y puts z along x.
    let across = json!({"rotation": ["1", "0", "1", "0"], "translation": ["1.5", "0", "0"]});
    let above = (8.5 * 16.0 - segment(3.0, 1.5)) * 6.0;
    near(split(across.clone(), "above"), above);
    near(split(across, "below"), WHOLE - above);
    // Leaning, through the middle of the part, which looks the same from both
    // sides.
    let leaning = json!({"rotation": ["3", "1", "1", "0"], "translation": ["0", "0", "3"]});
    near(split(leaning.clone(), "above"), 0.5 * WHOLE);
    near(split(leaning, "below"), 0.5 * WHOLE);
    // In a face of the part: all of it or nothing.
    let top = pose(["0", "0", "6"]);
    near(split(top.clone(), "below"), WHOLE);
    let nothing = json!({"id": "half", "op": "split", "target": "part", "plane": top,
        "keep": "above"});
    assert_eq!(refusal(&[nothing]), "tolerant.empty");
}

/// A turned part has its poles on its axis, and a plane through the axis takes
/// both halves of it to them.
#[test]
fn a_plane_through_the_axis_halves_a_turned_part() {
    let dome = Curve(vec![[6.0, 4.0], [4.0, 7.0], [2.0, 8.0], [0.0, 8.0]]);
    let drawn = Drawn(vec![To([6.0, 0.0]), dome, To([0.0, 0.0])]);
    let part = drawn.imported(None);
    // The volume by the cuts of cones that short steps of the dome turn.
    let whole: f64 = drawn
        .steps(true)
        .iter()
        .map(|[a, b]| (b[1] - a[1]) * (a[0] * a[0] + a[0] * b[0] + b[0] * b[0]) * PI / 3.0)
        .sum();
    let dec = &mut Decider::default();
    for above in [true, false] {
        let normal = [0.4f64.sin(), 0.0, 0.4f64.cos()];
        let half = part
            .split_by_plane([0.0; 3], normal, above, &[], dec)
            .unwrap();
        // Its curved faces are drawn more coarsely than those of the others.
        let found = drawn_volume(&half.publish(dec).unwrap().opened, "0.002");
        assert!(
            (found - 0.5 * whole).abs() < 0.5,
            "{found} for {}",
            0.5 * whole
        );
    }
}

#[test]
fn a_sheet_parts_a_part_into_two_that_make_up_the_whole() {
    let split = |path: &Value, keep: &str| {
        [
            path.clone(),
            json!({"id": "half", "op": "split", "target": "part", "path": "path",
            "direction": ["0", "0", "1"], "keep": keep}),
        ]
    };
    // A tube of 4 mm radius about an edge of the plan, half of it outside.
    let arc = |id: &str, to: [&str; 3]| {
        json!({"kind": "arc", "id": id, "centre": ["10", "0", "0"], "to": to,
            "axis": ["0", "0", "1"]})
    };
    let tube = json!({"id": "path", "op": "path", "start": ["14", "0", "0"],
        "segments": [arc("there", ["6", "0", "0"]), arc("back", ["14", "0", "0"])]});
    // Its normal points away from its axis.
    near(volume(&split(&tube, "below")), 48.0 * PI);
    near(volume(&split(&tube, "above")), WHOLE - 48.0 * PI);
    // Straight, through a cubic that swings from y = -2 to y = 2 past the bore,
    // which it goes through, and straight on. The half turn about the middle of
    // the part takes the curve into itself, so it halves the part.
    let line = |id: &str, to: [&str; 3]| json!({"kind": "line", "id": id, "to": to});
    let wave = json!({"id": "path", "op": "path", "start": ["-12", "-2", "0"], "segments": [
        line("in", ["-6", "-2", "0"]),
        {"kind": "spline", "id": "bend", "degree": 3, "knots": ["0", "0", "0", "0", "1", "1",
            "1", "1"], "weights": ["1", "1", "1", "1"], "control_points": [["-6", "-2", "0"],
            ["-1", "-2", "0"], ["1", "2", "0"], ["6", "2", "0"]]},
        line("out", ["12", "2", "0"])]});
    near(volume(&split(&wave, "above")), 0.5 * WHOLE);
    // One that stops in the material, and one that misses the part.
    let short = json!({"id": "path", "op": "path", "start": ["-12", "5", "0"],
        "segments": [line("in", ["7", "5", "0"])]});
    assert_eq!(refusal(&split(&short, "above")), "boolean.split-sheet-open");
    let past = json!({"id": "path", "op": "path", "start": ["-12", "9", "0"],
        "segments": [line("in", ["12", "9", "0"])]});
    assert_eq!(refusal(&split(&past, "above")), "features.split-side");
}

/// A block with a round hollow, parted along a face of another body: the hollow
/// goes to the side it is on, though nothing of the cut touches it.
#[test]
fn a_hollow_goes_with_the_half_it_is_in() {
    let block = |id: &str, at: [&str; 3], size: [&str; 3]| json!({"id": id, "op": "block", "size": size, "pose": pose(at)});
    let part = exact(&[
        block("box", ["0", "0", "0"], ["20", "10", "10"]),
        json!({"id": "ball", "op": "sphere", "radius": "3", "pose": pose(["5", "5", "5"])}),
        json!({"id": "part", "op": "boolean", "kind": "subtract", "target": "box", "tool": "ball"}),
    ]);
    let tool = exact(&[block("tool", ["12", "-5", "-5"], ["20", "20", "20"])]);
    let wall: FaceRef = serde_json::from_value(json!({"near": ["12", "5", "5"]})).unwrap();
    let cut = Origin {
        step: StepId::new("half").unwrap(),
        role: Role::Cut,
    };
    let dec = &mut Decider::default();
    let sheet = EditSheet::of_faces(&tool, &[wall], &[cut], dec).unwrap();
    // The face looks out of its own body, to the hollow.
    let front = part.split_by_sheet(&sheet, true, dec).unwrap();
    let back = part.split_by_sheet(&sheet, false, dec).unwrap();
    near(volume_of(&front), 1200.0 - 36.0 * PI);
    near(volume_of(&back), 800.0);
}

#[test]
fn a_profile_goes_up_to_a_flat_face() {
    let start = ["5", "2", "-4"];
    let square = [["0", "3"], ["0", "3"]];
    let boss = [
        rectangle("profile", pose(start), square),
        up_to("profile", ["0", "0", "1"], TOP),
    ];
    near(volume(&boss), 90.0);
    // It ends on the top, which has the corner that was moved.
    assert!(build(&boss).unwrap().tolerance_mm().to_f64_nearest() >= 0.003);
    let [profile, sweep] = boss;
    near(volume(&[profile, sweep, with_part("union")]), WHOLE + 36.0);
    // Down from the top to the base, and along a slant.
    let above = rectangle("profile", pose(["5", "2", "6"]), square);
    let down = up_to("profile", ["0", "0", "-1"], BASE);
    near(volume(&[above, down, with_part("subtract")]), WHOLE - 54.0);
    let slant = rectangle("profile", pose(start), square);
    near(
        volume(&[slant, up_to("profile", ["1", "1", "10"], TOP)]),
        90.0,
    );
    // As wide as the face itself: the outline runs along the face's borders.
    let end = rectangle(
        "profile",
        json!({"rotation": ["1", "0", "1", "0"],
        "translation": ["4", "0", "0"]}),
        [["-6", "0"], ["-8", "8"]],
    );
    near(
        volume(&[end, up_to("profile", ["1", "0", "0"], SIDE)]),
        6.0 * 96.0,
    );
    // Past the edge of the face by 0.002 mm, over 0.3 mm of its 16 mm.
    let sliver = rectangle(
        "profile",
        pose(["9.702", "0.3", "-4"]),
        [["0", "0.3"], ["0", "0.3"]],
    );
    let past = [sliver, up_to("profile", ["0", "0", "1"], TOP)];
    assert_eq!(refusal(&past), "features.limit-missed");
    // Over the mouth of the bore, past the edge of the face, along the face, and
    // away from it.
    for (at, way, limit, code) in [
        (
            ["1", "1", "-4"],
            ["0", "0", "1"],
            TOP,
            "features.limit-missed",
        ),
        (
            ["8", "2", "-4"],
            ["0", "0", "1"],
            TOP,
            "features.limit-missed",
        ),
        (
            ["5", "2", "-4"],
            ["0", "0", "1"],
            SIDE,
            "features.limit-parallel",
        ),
        (
            ["5", "2", "-4"],
            ["0", "0", "-1"],
            TOP,
            "features.limit-missed",
        ),
    ] {
        let profile = rectangle("profile", pose(at), square);
        assert_eq!(
            refusal(&[profile, up_to("profile", way, limit)]),
            code,
            "{at:?}"
        );
    }
}

#[test]
fn a_profile_goes_up_to_the_wall_of_a_bore() {
    // From y = -12, 4 mm wide and 3 mm high. The wall is sqrt(9 - x^2) before
    // the middle.
    let plane = along_y(["0", "-12", "0"]);
    let profile = |u| rectangle("profile", plane.clone(), [u, ["-4", "-1"]]);
    let under = 2.0 * 5f64.sqrt() + 9.0 * (2.0f64 / 3.0).asin();
    let sweep = up_to("profile", ["0", "1", "0"], BORE);
    let wide = profile(["-2", "2"]);
    near(volume(&[wide.clone(), sweep.clone()]), 3.0 * (48.0 - under));
    near(
        volume(&[wide.clone(), sweep.clone(), with_part("union")]),
        WHOLE + 48.0,
    );
    let cut = volume(&[wide, sweep.clone(), with_part("subtract")]);
    near(cut, WHOLE - 3.0 * (32.0 - under));
    assert_eq!(
        refusal(&[profile(["-4", "4"]), sweep]),
        "features.limit-missed"
    );
    // From inside the bore, back.
    let inside = rectangle(
        "profile",
        along_y(["0", "0", "0"]),
        [["-2", "2"], ["-4", "-1"]],
    );
    near(
        volume(&[inside, up_to("profile", ["0", "-1", "0"], BORE)]),
        3.0 * under,
    );
}

/// A part whose top is one spline, from its file.
#[test]
fn a_profile_goes_up_to_a_spline_face() {
    let top = Curve(vec![[8.0, 12.0], [5.0, 3.0], [2.0, 9.0], [0.0, 6.0]]);
    let drawn = Drawn(vec![To([10.0, 0.0]), To([10.0, 7.0]), top, To([0.0, 0.0])]);
    let part = drawn.imported(Some(9.0));
    // The area under the spline between two places.
    let under = |from: f64, to: f64| -> f64 {
        let steps = drawn.steps(false);
        let top = steps
            .iter()
            .filter(|[a, b]| a[1] > 1.0 && b[1] > 1.0 && (a[0] - b[0]).abs() > 1e-9);
        top.map(|[a, b]| {
            let at = |x: f64| a[1] + (b[1] - a[1]) * (x - a[0]) / (b[0] - a[0]);
            let [p, q] = [a[0], b[0]].map(|x| x.clamp(from, to));
            (p - q) * 0.5 * (at(p) + at(q))
        })
        .sum()
    };
    let limit: FaceRef = serde_json::from_value(json!({"near": ["5", "7", "4.5"]})).unwrap();
    let end = Origin {
        step: StepId::new("sweep").unwrap(),
        role: Role::End,
    };
    // Inside the face, and as wide as the face itself.
    for ([from, to], [low, high]) in [(["2", "8"], ["-7", "-1"]), (["0", "10"], ["-9", "0"])] {
        let sweep = exact(&[
            rectangle(
                "profile",
                along_y(["0", "-5", "0"]),
                [[from, to], [low, high]],
            ),
            json!({"id": "sweep", "op": "extrude", "profile": "profile", "distance": "40"}),
        ]);
        let dec = &mut Decider::default();
        let made = part
            .sweep_up_to(
                &limit,
                &sweep,
                [0.0, 1.0, 0.0],
                std::slice::from_ref(&end),
                dec,
            )
            .unwrap();
        let [from, to, low, high] = [from, to, low, high].map(|x| x.parse::<f64>().unwrap());
        let wanted = (high - low) * (under(from, to) + 5.0 * (to - from));
        near(volume_of(&made), wanted);
    }
}
