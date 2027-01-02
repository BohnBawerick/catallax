//! Features on an imported part that is not exact.
//!
//! The two blocks are 20 x 16 x 6 mm with a 6 mm bore, and one corner stands
//! 0.003 mm off its faces. The first opens with a numerical body. The second
//! has its upper rim in two arcs, which leaves it with none. The volumes are
//! OpenCASCADE's for the same operations (`docs/evidence/tolerant-parts.md`).
#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::model_body::ModelBody;
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_incremental_outcome,
    evaluate_outcome_with_opened,
};
use catallax_import::direct::{DirectSolid, Edit};
use catallax_import::tolerant::edit::{Blend, BooleanKind, EditSolid, weigh_opened, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, Tier, open_step};
use catallax_import::tolerant::{Change, Filled};
use catallax_measure::weigh::WITHIN;
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::{EdgeSelection, Origin, Recipe, StepId};
use catallax_topology::{BodyId, Model};
use edits::Random;
use serde_json::{Value, json};
use std::sync::Arc;

mod edits;
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;
#[path = "../../catallax-import/tests/common/step_parts.rs"]
mod step_parts;
#[path = "../../catallax-import/tests/common/step_ways.rs"]
mod step_ways;

/// The names of the top and front faces in each file.
const NUMERICAL_FACES: [&str; 2] = ["#127", "#139"];
const SAMPLED_FACES: [&str; 2] = ["#136", "#148"];
const NUMERICAL: &[u8] = include_bytes!("fixtures/bored-block.step");
const SAMPLED: &[u8] = include_bytes!("fixtures/bored-block-split-rim.step");
/// OpenCASCADE's volume of either block.
const BLOCK: f64 = 1750.5235967061512;

/// The tolerance in millimetres that a result of either block states: how far the corner
/// went to where its three flats meet.
const STATED: std::ops::Range<f64> = 0.003..0.0034;

struct Part {
    bytes: &'static [u8],
    sha256: String,
    opened: Arc<OpenedStep>,
}

fn part(bytes: &'static [u8]) -> Part {
    let sha256 = catallax_import::sha256_hex(bytes);
    let opened = open_step(
        bytes,
        &sha256,
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap();
    Part {
        bytes,
        sha256,
        opened: Arc::new(opened),
    }
}

impl Part {
    fn recipe(&self, steps: &[Value]) -> Recipe {
        let mut all = vec![json!({
            "id": "part", "op": "import_step",
            "file": {"name": "part.step", "sha256": self.sha256},
            "pose": pose([0, 0, 0]),
        })];
        all.extend(steps.iter().cloned());
        let result = all.last().unwrap()["id"].clone();
        Recipe::parse(
            &json!({
                "format": "catallax-recipe/6", "name": "part",
                "steps": all, "result": result,
            })
            .to_string(),
        )
        .unwrap()
    }

    fn build(&self, steps: &[Value]) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
        self.build_within(steps, 20_000_000)
    }

    fn build_within(
        &self,
        steps: &[Value],
        allowance: u64,
    ) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
        let recipe = self.recipe(steps);
        let files = ImportFiles::from([(self.sha256.clone(), self.bytes)]);
        let opened = OpenedFiles::from([(self.sha256.clone(), Arc::clone(&self.opened))]);
        with_operation_budget(allowance, || {
            evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut Decider::default())
        })
    }

    fn tolerant(&self, name: &str, steps: &[Value]) -> Arc<ModelBody> {
        let (built, work) = self.build(steps);
        // A rebuild reads what was opened: no step comes near the cost of
        // opening and admitting the file again.
        assert!(work.used < 2_000_000, "{name}: {work:?}");
        match built {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => panic!("{name}: {other:?}"),
        }
    }
}

fn pose(at: [i32; 3]) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at.map(|x| x.to_string())})
}

fn block(id: &str, at: [i32; 3], size: [i32; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size.map(|x| x.to_string()), "pose": pose(at)})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// An edge between two of the part's own faces.
fn edge(faces: [&str; 2]) -> Value {
    json!([{"between": faces.map(|key| json!({"step": "part", "role": {"imported": {"key": key}}}))}])
}

/// The largest tolerance of an opened body, in millimetres.
fn known_mm(solid: &Filled) -> f64 {
    let own = solid.model.largest_tolerance(solid.body);
    own.expect("a tolerance").mm().to_f64_nearest()
}

/// Every edge of a result says how far it is from its faces, and none is farther
/// than the result states.
fn told(opened: &OpenedStep) {
    for i in 0..opened.bodies().len() {
        if opened.exact(i).is_some() || opened.bodies()[i].is_loose() {
            continue;
        }
        let solid = opened.solid(i, &mut Decider::default()).unwrap();
        let most = 1.5 * known_mm(solid) + 1e-6;
        let gaps = opened.gaps(i).expect("what the step measured");
        assert_eq!(gaps.len(), solid.edges.len());
        for (gap, (name, edge)) in gaps.iter().zip(&solid.edges) {
            assert_eq!(gap.edge, *name);
            assert_eq!(gap.faces.is_empty(), edge.is_none(), "{gap:?}");
            let widest = gap.faces.iter().map(|face| &face.widest);
            assert!(
                widest.chain(&gap.corner).all(|g| g.gap_mm <= most),
                "{gap:?}"
            );
        }
    }
}

/// The volume inside the display mesh, which is close on these parts.
fn volume(result: &ModelBody) -> f64 {
    let opened = result.opened().unwrap();
    told(opened);
    let options = catallax_mesh::preview::PreviewOptions {
        chord_tolerance: Rational::parse("0.001").unwrap(),
        ..Default::default()
    };
    (0..opened.bodies().len())
        .map(|i| {
            assert!(opened.gaps(i).is_some());
            let dec = &mut Decider::default();
            let mesh = drawing::of_opened(opened, i, &options, dec).unwrap();
            let solid = opened.solid(i, dec).unwrap();
            assert_eq!(mesh.faces.len(), solid.faces.len());
            mesh.triangles
                .iter()
                .map(|t| {
                    let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
                    (a[0] * (b[1] * c[2] - b[2] * c[1])
                        + a[1] * (b[2] * c[0] - b[0] * c[2])
                        + a[2] * (b[0] * c[1] - b[1] * c[0]))
                        / 6.0
                })
                .sum::<f64>()
        })
        .sum()
}

#[test]
fn a_part_with_a_loose_corner_takes_every_feature() {
    for (which, bytes, faces) in [
        ("numerical", NUMERICAL, NUMERICAL_FACES),
        ("sampled", SAMPLED, SAMPLED_FACES),
    ] {
        let part = part(bytes);
        // Opening puts the corner where its flats meet, and says so.
        assert_eq!(part.opened.bodies()[0].changes().len(), 1);
        let cut = [
            block("tool", [5, -9, 3], [3, 4, 4]),
            boolean("cut", "subtract", "part", "tool"),
        ];
        let boss = [
            block("tool", [5, 3, 6], [3, 3, 4]),
            boolean("boss", "union", "part", "tool"),
        ];
        let fillet = [
            json!({"id": "round", "op": "fillet", "body": "part", "radius": "1",
            "edges": edge(faces)}),
        ];
        let chamfer = [
            json!({"id": "bevel", "op": "chamfer", "body": "part", "distance": "1",
            "edges": edge(faces)}),
        ];
        let mirror = [
            json!({"id": "pair", "op": "mirror", "body": "part", "keep_original": true,
            "plane": {"point": ["15", "0", "0"], "normal": ["1", "0", "0"]}}),
        ];
        let pattern = [json!({"id": "row", "op": "pattern", "body": "part",
            "layout": {"linear": {"vector": ["1000", "0", "0"], "count": 2}}})];
        // What each operation takes off or adds, from its own size. The loose
        // corner is at the other end of the long edges.
        let quarter = 1.0 - std::f64::consts::FRAC_PI_4;
        for (name, steps, expected, lumps) in [
            ("cut", &cut[..], BLOCK - 27.0, 1),
            ("boss", &boss[..], BLOCK + 36.0, 1),
            ("fillet", &fillet[..], BLOCK - 20.0 * quarter, 1),
            ("chamfer", &chamfer[..], BLOCK - 10.0, 1),
            ("mirror", &mirror[..], 2.0 * BLOCK, 2),
            ("pattern", &pattern[..], 2.0 * BLOCK, 2),
        ] {
            let result = part.tolerant(&format!("{which} {name}"), steps);
            let tolerance = result.tolerance_mm().to_f64_nearest();
            assert!(STATED.contains(&tolerance), "{which} {name}: {tolerance}");
            assert_eq!(
                result.opened().unwrap().bodies().len(),
                lumps,
                "{which} {name}"
            );
            let ratio = volume(&result) / expected;
            assert!((ratio - 1.0).abs() < 3e-4, "{which} {name}: {ratio}");
            // Every face keeps a name, and the file reads back the same.
            let bytes = result.step_bytes().unwrap();
            let again = open_step(
                bytes,
                &catallax_import::sha256_hex(bytes),
                &StepId::new("again").unwrap(),
                Default::default(),
                &mut Decider::default(),
            )
            .unwrap();
            assert_eq!(again.bodies().len(), lumps);
            let face_names = |opened: &OpenedStep| -> Vec<String> {
                let dec = &mut Decider::default();
                (0..opened.bodies().len())
                    .flat_map(|i| opened.solid(i, dec).unwrap().faces.clone())
                    .map(|(name, _)| name)
                    .collect()
            };
            let names = face_names(result.opened().unwrap());
            assert_eq!(names.len(), result.face_origins().len());
            assert!(result.face_origins().values().all(|o| !o.is_empty()));
            assert_eq!(names, face_names(&again));
        }
    }
}

/// A cone from 5 mm to 3 mm over 10 mm stands on a rod 8 mm wide and 6 mm high. The file
/// writes its directions to five digits, so the seam of the cone misses the corners it
/// ends at. A path that runs beside the seam goes over it and over the upper rim at one
/// place, where the order of the two says nothing.
#[test]
fn a_seam_that_misses_its_corners_leaves_a_cone_to_be_rounded() {
    let part = part(include_bytes!("fixtures/cone-on-a-peg.step"));
    let steps = [
        json!({"id": "round", "op": "fillet", "body": "part", "radius": "4/5",
        "edges": edge(["#144", "#105"])}),
    ];
    let result = part.tolerant("round", &steps);
    let found = weigh_opened(result.opened().unwrap(), 0, WITHIN, &mut Decider::default()).unwrap();
    // The ball's centre is as far from the cone as from the flat. Between them it fills
    // two right triangles beside the line to the corner, less a sector (Pappus).
    let (r, pi) = (0.8f64, std::f64::consts::PI);
    let lean = 1.04f64.sqrt();
    let centre = 5.0 - 0.2 * r + r * lean;
    let at = [centre - r / lean, r - 0.2 * r / lean];
    let moment = |p: [f64; 2], q: [f64; 2]| (p[0] + q[0]) * (p[0] * q[1] - q[0] * p[1]) / 6.0;
    let corners = [[5.0, 0.0], [centre, 0.0], [centre, r], at];
    let kite: f64 = (0..4)
        .map(|k| moment(corners[k], corners[(k + 1) % 4]))
        .sum();
    let angle = (0.2 / lean).acos();
    let sector = centre * r * r * angle / 2.0 - r.powi(3) / 3.0 * (1.0 - angle.cos());
    let known = pi * (64.0 * 6.0 + 10.0 / 3.0 * 49.0) + 2.0 * pi * (kite - sector);
    let volume = found.0.volume;
    assert!(
        (volume.value - known).abs() <= volume.error && volume.error <= 1e-4 * known,
        "{volume:?} for {known}"
    );
}

/// A rod 10 mm across and 10 mm high whose wall is one spline closed on itself.
/// Its two rims start a quarter turn apart and no seam is written, so wherever
/// the spline's border is put, an edge crosses it.
fn spline_rod() -> &'static [u8] {
    spline_rod_run(1.0)
}

/// [`spline_rod`] whose wall is followed so many times as fast, and as slow, at the ends of
/// its quarters as it would be evenly.
fn spline_rod_run(fast: f64) -> &'static [u8] {
    let mut file = step_file::File::default();
    let mut rows = Vec::new();
    for (x, y) in [
        (5., 0.),
        (5., 5.),
        (0., 5.),
        (-5., 5.),
        (-5., 0.),
        (-5., -5.),
        (0., -5.),
        (5., -5.),
        (5., 0.),
    ] {
        let [low, high] = [0., 10.].map(|z| file.point([x, y, z]));
        rows.push(format!("(#{low},#{high})"));
    }
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let weights: Vec<String> = (0..9)
        .map(|k| [1.0, half * fast, fast * fast, half * fast][k % 4])
        .map(|w| format!("({w:?},{w:?})"))
        .collect();
    let wall = file.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,1,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(2,2),(0.,1.,2.,3.,4.),(0.,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ));
    let y = [0., 1., 0.];
    let [low, high] = [(0., step_file::X), (10., y)].map(|(z, start)| {
        let at = file.vertex([5. * start[0], 5. * start[1], z]);
        let circle = file.on("CIRCLE", [[0., 0., z], step_file::Z, start], "5.");
        file.edge(at, at, circle)
    });
    let base = file.on("PLANE", [[0., 0., 0.], step_file::DOWN, step_file::X], "");
    let top = file.on("PLANE", [[0., 0., 10.], step_file::Z, step_file::X], "");
    let faces = [
        file.face(wall, &[vec![(low, true)], vec![(high, false)]], true),
        file.face(base, &[vec![(low, false)]], true),
        file.face(top, &[vec![(high, true)]], true),
    ];
    file.solid(&faces).leak()
}

#[test]
fn an_edge_may_cross_the_border_of_a_closed_spline() {
    let part = part(spline_rod());
    let slot = block("tool", [-6, -1, 4], [12, 2, 3]);
    let result = part.tolerant(
        "slot",
        &[slot.clone(), boolean("cut", "subtract", "part", "tool")],
    );
    let step = StepId::new("cut").unwrap();
    let result = EditSolid::of_opened(
        result.opened().unwrap(),
        &step,
        None,
        &mut Decider::default(),
    )
    .unwrap();
    // The same rod as a plain cylinder says what is left.
    let plain = tool_solid(&rod(["0", "0", "0"], "5", "10"));
    let wrong = wrong_line(
        [&plain, &tool_solid(&slot), &result],
        BooleanKind::Subtract,
        &Random(1).lines(NEAR, 400),
    );
    assert_eq!(wrong, None);
}

/// The space in and near the block.
const NEAR: [[f64; 3]; 2] = [[-11.0, -9.0, -2.0], [11.0, 9.0, 8.0]];

/// The spline of the rod's wall starts and ends along one line, and a cut may run
/// along that line where the wall still goes all the way round below it. Then
/// only another line of the wall is clear of the cut.
#[test]
fn a_cut_may_run_along_the_border_of_a_closed_spline() {
    let rod = read(spline_rod());
    let dec = &mut Decider::default();
    // A quarter of the rod over 6 mm of its 10, on either side of the line.
    for y in [0, -6] {
        let tool = tool_solid(&block("tool", [0, y, 4], [6, 6, 7]));
        let cut = rod.boolean(&tool, BooleanKind::Subtract, dec).unwrap();
        let written = cut.publish(dec).unwrap();
        let ratio = volume_of(&read(&written.bytes), 200) / (212.5 * std::f64::consts::PI);
        assert!((ratio - 1.0).abs() < 2e-3, "{y}: {ratio}");
    }
}

/// On a wall that is a spline the edges of a cut may be two straight lines of its
/// parameters, which meet a few last digits of the file away from each other. A reader takes
/// that for one place, and nobody can move the end of a straight line along it.
#[test]
fn straight_lines_of_a_spline_may_meet_at_a_corner() {
    let dec = &mut Decider::default();
    let written = |solid: &EditSolid, tool: &Value, dec: &mut Decider| {
        let cut = solid.boolean(&tool_solid(tool), BooleanKind::Subtract, dec);
        read(&cut.and_then(|cut| cut.publish(dec)).unwrap().bytes)
    };
    let (rod_of_spline, whole) = (
        read(spline_rod()),
        tool_solid(&rod(["0", "0", "0"], "5", "10")),
    );
    let lines = Random(2).lines(NEAR, 300);
    for x in ["0", "1.3", "-2.7", "4.1"] {
        let tool = cube([x, "-7", "-1"], ["12", "14", "12"]);
        let result = written(&rod_of_spline, &tool, dec);
        let solids = [&whole, &tool_solid(&tool), &result];
        let wrong = wrong_line(solids, BooleanKind::Subtract, &lines);
        assert_eq!(wrong, None, "{x}");
    }
    // Half of a bored ball.
    let bore = rod(["30", "30", "10"], "2", "20");
    let half = cube(["30", "20", "10"], ["10", "20", "20"]);
    let results = [
        tool_solid(&ball(["30", "30", "20"], "7")),
        read(SPLINE_BALL),
    ]
    .map(|ball| {
        let bored = written(&ball, &bore, dec);
        [written(&bored, &half, dec), bored]
    });
    let near = Random(3).lines([[22.0, 22.0, 12.0], [38.0, 38.0, 28.0]], 300);
    let [[_, bored], [cut, _]] = &results;
    let wrong = wrong_line(
        [bored, &tool_solid(&half), cut],
        BooleanKind::Subtract,
        &near,
    );
    assert_eq!(wrong, None);
}

/// A closed spline may be followed at very uneven speed. Its parameters then say little of
/// how far a boundary goes on it.
#[test]
fn a_closed_spline_of_uneven_speed_may_be_cut() {
    let dec = &mut Decider::default();
    let (uneven, whole) = (
        read(spline_rod_run(20.0)),
        tool_solid(&rod(["0", "0", "0"], "5", "10")),
    );
    let lines = Random(4).lines(NEAR, 300);
    let mut skew = cube(["-7", "-7", "6"], ["14", "14", "12"]);
    skew["pose"]["rotation"] = json!(["10", "1", "2", "0"]);
    for tool in [skew, cube(["1.3", "-7", "-1"], ["12", "14", "12"])] {
        let tool = tool_solid(&tool);
        let cut = uneven.boolean(&tool, BooleanKind::Subtract, dec).unwrap();
        let result = read(&cut.publish(dec).unwrap().bytes);
        let wrong = wrong_line([&whole, &tool, &result], BooleanKind::Subtract, &lines);
        assert_eq!(wrong, None);
    }
}

/// The tool of a recipe step as a solid by itself.
fn tool_solid(tool: &Value) -> EditSolid {
    edits::alone(std::slice::from_ref(tool))
}

/// Compares a result with its two bodies along lines. The part's loose corner is 0.003 mm
/// off its faces.
fn wrong_line(
    solids: [&EditSolid; 3],
    kind: BooleanKind,
    lines: &[[[f64; 3]; 2]],
) -> Option<String> {
    edits::wrong_line(solids, kind, lines, 0.02)
}

const UP: [i32; 4] = [1, 0, 0, 0];

fn turned(rotation: [i32; 4], at: [&str; 3]) -> Value {
    json!({"rotation": rotation.map(|x| x.to_string()), "translation": at})
}

fn cube(at: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id": "tool", "op": "block", "size": size, "pose": turned(UP, at)})
}

fn rod(at: [&str; 3], radius: &str, height: &str) -> Value {
    json!({"id": "tool", "op": "cylinder", "radius": radius, "height": height,
        "pose": turned(UP, at)})
}

fn cone(rotation: [i32; 4], at: [&str; 3], [base, top, height]: [&str; 3]) -> Value {
    json!({"id": "tool", "op": "cone", "base_radius": base, "top_radius": top,
        "height": height, "pose": turned(rotation, at)})
}

fn ball(at: [&str; 3], radius: &str) -> Value {
    json!({"id": "tool", "op": "sphere", "radius": radius, "pose": turned(UP, at)})
}

fn ring(z: &str, major: &str) -> Value {
    json!({"id": "tool", "op": "torus", "major": major, "minor": "1",
        "pose": turned(UP, ["0", "0", z])})
}

/// A tool may touch the part, share a face or an edge with it, or be tangent
/// to it, whatever its surfaces are. Bodies that share no more than a point,
/// a line or a circle stay apart, and the result says where they touch.
#[test]
fn a_tool_may_touch_the_part_in_any_way() {
    let part = part(SAMPLED);
    let step = StepId::new("part").unwrap();
    let block = EditSolid::of_opened(&part.opened, &step, None, &mut Decider::default()).unwrap();
    let knife = json!({"id": "tool", "op": "block", "size": ["3", "3", "3"],
        "pose": turned([2, 1, 0, 0], ["5", "6", "6"])});
    let lines = Random(1).lines(NEAR, 400);
    let mut wrong = Vec::new();
    // The lumps, and whether a contact without an edge is left for the maker
    // to be told of.
    for (name, tool, kind, lumps, touches) in [
        (
            "resting on a face",
            cube(["5", "3", "6"], ["3", "3", "4"]),
            "union",
            1,
            false,
        ),
        (
            "resting on a face",
            cube(["5", "3", "6"], ["3", "3", "4"]),
            "subtract",
            1,
            false,
        ),
        (
            "three faces in common",
            cube(["5", "-8", "3"], ["5", "4", "3"]),
            "subtract",
            1,
            false,
        ),
        (
            "three faces in common",
            cube(["5", "-8", "3"], ["5", "4", "3"]),
            "union",
            1,
            false,
        ),
        (
            "one edge",
            cube(["10", "-2", "6"], ["3", "4", "2"]),
            "union",
            2,
            true,
        ),
        (
            "one corner",
            cube(["10", "8", "6"], ["2", "2", "2"]),
            "union",
            2,
            true,
        ),
        ("an edge on a face", knife, "union", 2, true),
        (
            "a plug in the bore",
            rod(["0", "0", "0"], "3", "6"),
            "union",
            1,
            false,
        ),
        (
            "a plug in the bore",
            rod(["0", "0", "0"], "3", "6"),
            "subtract",
            1,
            false,
        ),
        (
            "half a plug",
            rod(["0", "0", "0"], "3", "3"),
            "union",
            1,
            false,
        ),
        (
            "a bore tangent to a side",
            rod(["6", "-7", "0"], "1", "6"),
            "subtract",
            1,
            true,
        ),
        (
            "a rod beside the part",
            rod(["6", "-9", "0"], "1", "6"),
            "union",
            2,
            true,
        ),
        (
            "a pin against the bore",
            rod(["2", "0", "0"], "1", "6"),
            "union",
            2,
            true,
        ),
        (
            "a bore inside the bore",
            rod(["1", "0", "0"], "2", "6"),
            "subtract",
            1,
            false,
        ),
        (
            "a bore beside the bore",
            rod(["0", "5", "0"], "2", "6"),
            "subtract",
            1,
            true,
        ),
        (
            "a bore round the bore",
            rod(["1", "0", "0"], "4", "6"),
            "subtract",
            1,
            false,
        ),
        (
            "a bore through a corner edge",
            rod(["7", "4", "-1"], "5", "8"),
            "subtract",
            1,
            false,
        ),
        (
            "a cone from the bore",
            cone(UP, ["0", "0", "3"], ["3", "4", "3"]),
            "subtract",
            1,
            false,
        ),
        (
            "a cone on its point",
            cone([0, 1, 0, 0], ["6", "0", "10"], ["2", "0", "4"]),
            "union",
            2,
            true,
        ),
        (
            "a ball on a face",
            ball(["6", "0", "8"], "2"),
            "union",
            2,
            true,
        ),
        (
            "a ball in the bore",
            ball(["0", "0", "3"], "3"),
            "union",
            2,
            true,
        ),
        (
            "a ball in the bore",
            ball(["0", "0", "3"], "3"),
            "subtract",
            1,
            false,
        ),
        (
            "a ball round the bore",
            ball(["0", "0", "3"], "4"),
            "subtract",
            1,
            false,
        ),
        (
            "a ring half in a face",
            ring("6", "5"),
            "subtract",
            1,
            false,
        ),
        ("a ring on a face", ring("7", "5"), "union", 2, true),
        ("a ring round the bore", ring("3", "4"), "subtract", 1, true),
    ] {
        let name = format!("{name}, {kind}");
        let solid = tool_solid(&tool);
        let (built, work) = part.build(&[tool, boolean("result", kind, "part", "tool")]);
        assert!(work.used < 2_000_000, "{name}: {work:?}");
        let result = match built {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => {
                wrong.push(format!("{name}: {other:?}"));
                continue;
            }
        };
        let found = (
            result.opened().unwrap().bodies().len(),
            !result.touches().is_empty(),
        );
        if found != (lumps, touches) {
            wrong.push(format!("{name}: {found:?}, not {:?}", (lumps, touches)));
        }
        let kind = if kind == "union" {
            BooleanKind::Unite
        } else {
            BooleanKind::Subtract
        };
        let result = EditSolid::of_opened(
            result.opened().unwrap(),
            &step,
            None,
            &mut Decider::default(),
        )
        .unwrap();
        wrong.extend(
            wrong_line([&block, &solid, &result], kind, &lines).map(|why| format!("{name}: {why}")),
        );
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Tools at random places and angles, and a pair of bores of one size whose
/// walls touch where they cross. What is in either and what is in both make up
/// the two solids, along every line and so in volume.
#[test]
fn a_boolean_is_one_of_intervals_along_every_line() {
    let mut random = Random(0x9e37_79b9_7f4a_7c15);
    let mut wrong = Vec::new();
    for (i, (name, target, tool)) in random_pairs(&mut random).iter().enumerate() {
        let lines = random.lines(NEAR, 200);
        for kind in [
            BooleanKind::Unite,
            BooleanKind::Intersect,
            BooleanKind::Subtract,
        ] {
            let why = match target.boolean(tool, kind, &mut Decider::default()) {
                Ok(result) => wrong_line([target, tool, &result], kind, &lines),
                Err(refusal) if refusal.code == "tolerant.empty" => None,
                Err(refusal) => Some(format!("{refusal:?}")),
            };
            wrong.extend(why.map(|why| format!("{name} {i} {kind:?}: {why}")));
        }
    }
    // Two of the unions leave a face in two parts. Each part is written as
    // a face of its own, with one boundary round it.
    right_or_refused(wrong, &[]);
}

fn random_pairs(random: &mut Random) -> Vec<(&'static str, EditSolid, EditSolid)> {
    let dec = &mut Decider::default();
    let opened = part(SAMPLED).opened;
    let block = EditSolid::of_opened(&opened, &StepId::new("part").unwrap(), None, dec).unwrap();
    let origin = ["0", "0", "0"];
    let turned_rod = |rotation, at, height: &str| {
        json!({"id": "tool", "op": "cylinder", "radius": "2", "height": height,
            "pose": turned(rotation, at)})
    };
    let along = tool_solid(&turned_rod([1, 0, 1, 0], ["-15", "5.5", "3"], "30"));
    let across = tool_solid(&turned_rod([1, 1, 0, 0], ["6", "10", "3"], "7.5"));
    let bored = block.boolean(&along, BooleanKind::Subtract, dec).unwrap();
    let mut pairs = vec![("equal bores", bored, across)];
    for (name, tool) in [
        ("block", cube(origin, ["9", "5", "7"])),
        ("cylinder", rod(origin, "2.5", "14")),
        ("cone", cone(UP, origin, ["4", "1", "9"])),
        ("ball", ball(origin, "4")),
        ("ring", ring("0", "5")),
    ] {
        let tool = tool_solid(&tool);
        for _ in 0..6 {
            let q = [(); 4].map(|()| random.next(-1.0, 1.0));
            let n: f64 = q.iter().map(|x| x * x).sum();
            let [w, x, y, z] = q;
            let of = |a: f64, b: f64| 2.0 * (a + b) / n;
            let rows = [
                [1.0 - of(y * y, z * z), of(x * y, -w * z), of(x * z, w * y)],
                [of(x * y, w * z), 1.0 - of(x * x, z * z), of(y * z, -w * x)],
                [of(x * z, -w * y), of(y * z, w * x), 1.0 - of(x * x, y * y)],
            ];
            let shift = [9.0, 7.0, 3.0].map(|half| random.next(-half, half));
            pairs.push((name, block.clone(), tool.placed(rows, shift, &Clone::clone)));
        }
    }
    pairs
}

fn turn(solid: &EditSolid, rows: [[f64; 3]; 3], shift: [f64; 3]) -> EditSolid {
    solid.placed(rows, shift, &Clone::clone)
}
const STILL: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
/// A quarter turn about x.
const LAID: [[f64; 3]; 3] = [[1.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]];

fn read(bytes: &[u8]) -> EditSolid {
    let id = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let opened = open_step(
        bytes,
        &catallax_import::sha256_hex(bytes),
        &id,
        Default::default(),
        dec,
    )
    .unwrap();
    EditSolid::of_opened(&opened, &id, None, dec).unwrap()
}

/// Holds a set of steps to this: none gave a wrong result, and the judgement
/// of the written file refused the ones it is known to refuse, each by its
/// name, and no other: a new refusal cannot take the place of one that has
/// gone. Each of
/// those is a result that is right along lines, written with a face whose
/// outline in its surface's parameters the judgement could not confirm as
/// one a reader takes without repair: a point beside a boundary that the
/// file's curves and its edges place on different sides, a boundary that
/// does not go on there, or one over more than a turn. A refusal says so; a
/// wrong result would say nothing.
fn right_or_refused(found: Vec<String>, known: &[&str]) {
    let (refused, wrong): (Vec<String>, Vec<String>) = found
        .into_iter()
        .partition(|why| why.contains("code: \"tolerant.gate\""));
    assert!(wrong.is_empty(), "{wrong:#?}");
    let named: Vec<&str> = refused
        .iter()
        .map(|why| why.split(": ").next().unwrap_or_default())
        .collect();
    assert_eq!(named, known, "{refused:#?}");
}

/// All three Booleans of two solids, judged along lines.
fn judged(name: &str, target: &EditSolid, tool: &EditSolid, wrong: &mut Vec<String>) {
    let lines = Random(7).lines(NEAR, 300);
    for kind in [
        BooleanKind::Unite,
        BooleanKind::Subtract,
        BooleanKind::Intersect,
    ] {
        let why = match target.boolean(tool, kind, &mut Decider::default()) {
            Ok(result) => wrong_line([target, tool, &result], kind, &lines),
            Err(refusal) => Some(format!("{refusal:?}")),
        };
        wrong.extend(why.map(|why| format!("{name} {kind:?}: {why}")));
    }
}

/// Where two walls share a normal, the curve they share crosses itself or ends:
/// a ball inside a bore that touches it on one side, a ring across it, two rods
/// of one size.
#[test]
fn walls_may_touch_where_they_also_cross() {
    let bored = read(SAMPLED);
    let wide = tool_solid(
        &json!({"id": "tool", "op": "torus", "major": "2", "minor": "0.5",
        "pose": turned([1, 1, 0, 0], ["1.5", "0", "3"])}),
    );
    let ball_at = |x: &str, radius: &str| tool_solid(&ball([x, "0", "3"], radius));
    let post = tool_solid(&rod(["0", "0", "-7"], "3", "20"));
    let spline = read(spline_rod());
    let lying = turn(&spline, LAID, [0.0, 5.0, 5.0]);
    let mut wrong = Vec::new();
    for (name, target, tool) in [
        ("a ball against the bore", &bored, &ball_at("-0.5", "3.5")),
        ("a ring across the bore", &bored, &wide),
        ("a ball round a rod", &post, &ball_at("2", "5")),
        ("a larger ball round a rod", &post, &ball_at("3", "6")),
        ("two spline rods", &spline, &lying),
    ] {
        judged(name, target, tool, &mut wrong);
    }
    // In seven of these a face is pinched to nothing at a corner. It is
    // written as the parts it lies in, each with a boundary that passes the
    // corner once. Where the ring crosses the bore's seam, the boundary
    // comes back to a corner, which OpenCASCADE takes for broken.
    right_or_refused(
        wrong,
        &[
            "a ring across the bore Unite",
            "a ring across the bore Subtract",
        ],
    );
}

/// Two bores that touch along a line have no edge there. A third wall may go
/// through the line: it parts each bore's wall there and nothing of itself,
/// since both its hands are in a bore.
///
/// A ball through the end of the line is refused. The two curves it shares
/// with the bores touch to the fourth order where the line ends. The body is
/// right along lines, but the two fitted curves of the file lie on each other
/// for 0.05 mm, part and lie on each other again, and OpenCASCADE's check
/// calls that a boundary that crosses itself.
#[test]
fn a_wall_may_go_through_a_line_where_two_walls_touch() {
    let dec = &mut Decider::default();
    let block = tool_solid(&cube(["0", "0", "0"], ["60", "40", "10"]));
    let bore = |x: &str, y: &str, radius: &str| tool_solid(&rod([x, y, "-1"], radius, "12"));
    let mut touching = block;
    for x in ["27", "33"] {
        touching = touching
            .boolean(&bore(x, "20", "3"), BooleanKind::Subtract, dec)
            .unwrap();
    }
    let lines = Random(11).lines(NEAR, 300);
    let mut wrong = Vec::new();
    for (name, tool, kind, refused) in [
        (
            "a bore through the line",
            bore("30", "17", "3"),
            BooleanKind::Subtract,
            None,
        ),
        (
            "a boss on the line",
            tool_solid(&rod(["30", "25", "6"], "5", "8")),
            BooleanKind::Unite,
            None,
        ),
        (
            "a blind bore beside the line",
            tool_solid(&rod(["30", "23", "4"], "3", "6")),
            BooleanKind::Subtract,
            None,
        ),
        (
            "a ball through the end of the line",
            tool_solid(&ball(["30", "22", "10"], "2")),
            BooleanKind::Unite,
            Some("come together again"),
        ),
    ] {
        let why = match (touching.boolean(&tool, kind, dec), refused) {
            (Ok(result), None) => wrong_line([&touching, &tool, &result], kind, &lines),
            (Ok(_), Some(why)) => Some(format!("not refused: {why}")),
            (Err(refusal), Some(why))
                if refusal.code == "tolerant.gate" && refusal.detail.contains(why) =>
            {
                None
            }
            (Err(refusal), _) => Some(format!("{refusal:?}")),
        };
        wrong.extend(why.map(|why| format!("{name}: {why}")));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// What a written file lists wrongly for a seam, for a reader such as
/// OpenCASCADE. Its reader sets a seam's two curves in the surface's
/// parameters again at each use of the seam, and reads the face right with
/// no repair only where the use listed last goes the seam's way, or against
/// it in a face that looks against its surface. Where the seam ends at a pole
/// of a ball that use leaves the pole and comes right after the seam's other
/// use, for that reader puts an edge of no length at the pole only between two
/// uses that follow each other in the list; and one boundary comes to one of
/// the two poles only. And that reader tells the two curves apart by the sign
/// of the first part of their direction before the second, so a straight one
/// along one parameter must be written with nothing in the other.
fn seams_listed_wrongly(bytes: &[u8]) -> Vec<String> {
    let text = std::str::from_utf8(bytes).unwrap();
    let entities: std::collections::BTreeMap<&str, &str> = text
        .lines()
        .filter_map(|line| line.strip_suffix(';')?.split_once('='))
        .collect();
    let ids = |body: &str| -> Vec<String> {
        body.split(|c: char| !(c == '#' || c.is_ascii_digit()))
            .filter(|token| token.starts_with('#') && token.len() > 1)
            .map(str::to_owned)
            .collect()
    };
    let of = |id: &str| entities[id];
    // The numbers of a point or a direction.
    let numbers = |id: &str| -> Vec<f64> {
        let body = of(id);
        body[body.rfind('(').unwrap() + 1..body.len() - 2]
            .split(',')
            .map(|x| x.trim().parse().unwrap())
            .collect()
    };
    let mut faults = Vec::new();
    for (face, body) in &entities {
        if !body.starts_with("ADVANCED_FACE(") {
            continue;
        }
        let same = body.ends_with(".T.)");
        let surface = ids(body).last().cloned().unwrap();
        // The end of an edge that is at a pole of the ball the face is on, on
        // the ball's axis, and the side of the ball the pole is on.
        let pole = |edge: &str| -> Option<(usize, bool)> {
            let ball = of(&surface);
            if !ball.starts_with("SPHERICAL_SURFACE(") {
                return None;
            }
            let radius: f64 = ball[ball.rfind(',').unwrap() + 1..ball.len() - 1]
                .trim()
                .parse()
                .unwrap();
            let placed = ids(of(&ids(ball)[0]));
            let (centre, axis) = (numbers(&placed[0]), numbers(&placed[1]));
            let mut corners = ids(of(edge)).into_iter().take(2).enumerate();
            corners.find_map(|(end, corner)| {
                let p = numbers(&ids(of(&corner))[0]);
                let from: Vec<f64> = (0..3).map(|i| p[i] - centre[i]).collect();
                let along: f64 = (0..3).map(|i| from[i] * axis[i]).sum();
                let off: f64 = (0..3)
                    .map(|i| (from[i] - along * axis[i]).powi(2))
                    .sum::<f64>()
                    .sqrt();
                (off <= 1e-6 * radius.max(1.0)).then_some((end, along > 0.0))
            })
        };
        // The uses of each of the face's boundaries as listed: each edge, and
        // whether the use goes its way.
        let bounds = ids(body)
            .into_iter()
            .filter(|bound| of(bound).starts_with("FACE_"))
            .map(|bound| ids(of(&bound))[0].clone())
            .filter(|row| of(row).starts_with("EDGE_LOOP("));
        let rows: Vec<Vec<(String, bool)>> = bounds
            .map(|row| {
                let uses = ids(of(&row)).into_iter();
                uses.map(|used| (ids(of(&used))[0].clone(), of(&used).ends_with(".T.)")))
                    .collect()
            })
            .collect();
        for row in &rows {
            let mut sides: Vec<bool> = row
                .iter()
                .filter_map(|(edge, _)| pole(edge))
                .map(|(_, side)| side)
                .collect();
            sides.sort_unstable();
            sides.dedup();
            if sides.len() > 1 {
                faults.push(format!("{face}: one boundary comes to both poles"));
            }
        }
        let listed: Vec<&(String, bool)> = rows.iter().flatten().collect();
        for (k, (edge, forward)) in listed.iter().enumerate() {
            let curve = &ids(of(edge))[2];
            if !of(curve).starts_with("SEAM_CURVE(")
                || listed[k + 1..].iter().any(|(e, _)| e == edge)
            {
                continue;
            }
            if let Some((end, _)) = pole(edge)
                && (end != usize::from(!forward) || k == 0 || listed[k - 1].0 != *edge)
            {
                faults.push(format!(
                    "{face}: the seam {edge} is not listed from its pole on"
                ));
            }
            if *forward != same {
                faults.push(format!(
                    "{face}: the seam {edge} is listed with the wrong use last"
                ));
            }
            for copy in &ids(of(curve))[1..] {
                let shape = &ids(of(copy))[1];
                let line = of(&ids(of(shape))[0]);
                // The writer gives a straight curve as a line of two controls.
                let Some(rest) = line.strip_prefix("B_SPLINE_CURVE_WITH_KNOTS('',1,") else {
                    assert!(!line.starts_with("LINE("), "{face}: {line}");
                    continue;
                };
                let controls = ids(rest.split_once(')').unwrap().0);
                let [from, to] = &controls[..] else {
                    continue;
                };
                let (from, to) = (numbers(from), numbers(to));
                if from.iter().zip(&to).all(|(a, b)| a.total_cmp(b).is_ne()) {
                    faults.push(format!(
                        "{face}: a line of the seam {edge} leans from {from:?} to {to:?}"
                    ));
                }
            }
        }
    }
    faults
}

/// A ball's face that leaves no two opposite points free is written with one of
/// its poles on it and one seam, and it is one face whenever the file is opened
/// and written again: the solid does not come apart by being saved.
#[test]
fn a_ball_is_one_face_whenever_it_is_opened() {
    let dec = &mut Decider::default();
    let block = tool_solid(&cube(["0", "0", "0"], ["20", "20", "10"]));
    let boss = tool_solid(&ball(["10", "0", "11"], "2"));
    let result = block.boolean(&boss, BooleanKind::Unite, dec).unwrap();
    let count = |bytes: &[u8]| {
        ["=SPHERICAL_SURFACE(", "=ADVANCED_FACE(", "=EDGE_CURVE("]
            .map(|kind| std::str::from_utf8(bytes).unwrap().matches(kind).count())
    };
    let file = result.publish(dec).unwrap();
    assert_eq!(count(&file.bytes)[0], 1, "the ball is written as one face");
    assert!(seams_listed_wrongly(&file.bytes).is_empty());
    let opened = read(&file.bytes);
    let again = opened.publish(dec).unwrap();
    assert!(seams_listed_wrongly(&again.bytes).is_empty());
    assert_eq!(count(&again.bytes), count(&file.bytes));
    let reopened = read(&again.bytes);
    for solid in [&opened, &reopened] {
        assert!(solid.origins().all(|names| names.len() == 1));
        assert_eq!(solid.origins().count(), count(&file.bytes)[1]);
    }
    // A step on the opened part finds the one face.
    let lines = Random(23).lines(NEAR, 200);
    let bore = tool_solid(&rod(["10", "0", "9"], "0.5", "6"));
    let drilled = opened.boolean(&bore, BooleanKind::Subtract, dec).unwrap();
    let why = wrong_line([&opened, &bore, &drilled], BooleanKind::Subtract, &lines);
    assert!(why.is_none(), "{why:?}");
}

/// A ball on an edge of a block, through a side of it, on another ball and
/// out of one: the cases an independent review found written so that
/// OpenCASCADE read another solid, by as much as a negative volume, and
/// called it valid. The cause was in the file's listing of the seams of a
/// ball's face, not in the solid: that reader's own union of a block and a
/// ball at an edge comes back from its own file as 3997.38 mm3 for 4030.89.
/// Each result is right along lines, and every file it is given out in, as
/// built, laid over, mirrored and beside a copy of itself, lists every seam
/// as that reader takes it and brings no boundary to both poles. No reader is
/// run here: the files were read with OpenCASCADE 8.0.1 when this was
/// written.
#[test]
fn a_seam_is_listed_as_its_reader_takes_it() {
    let dec = &mut Decider::default();
    let block = tool_solid(&cube(["0", "0", "0"], ["20", "20", "10"]));
    let large = tool_solid(&ball(["0", "0", "0"], "6"));
    let on = |at: [&str; 3], radius: &str| tool_solid(&ball(at, radius));
    let lines = Random(17).lines(NEAR, 300);
    let mirror = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let mut faults = Vec::new();
    for (name, target, tool, kind) in [
        (
            "a ball boss on an edge",
            &block,
            on(["10", "0", "11"], "2"),
            BooleanKind::Unite,
        ),
        (
            "a ball about a point of an edge",
            &block,
            on(["10", "0", "10"], "3"),
            BooleanKind::Unite,
        ),
        (
            "a ball about a corner",
            &block,
            on(["0", "0", "10"], "4"),
            BooleanKind::Unite,
        ),
        (
            "a ball through a side",
            &block,
            on(["11.63095", "0.710758", "5.095204"], "6.41547"),
            BooleanKind::Unite,
        ),
        (
            "a ball on a ball",
            &large,
            on(["2.093367", "5.785953", "4.399314"], "3.336681"),
            BooleanKind::Unite,
        ),
        (
            "a ball out of a ball",
            &large,
            on(["2.093367", "5.785953", "4.399314"], "3.336681"),
            BooleanKind::Subtract,
        ),
    ] {
        let result = match target.boolean(&tool, kind, dec) {
            Ok(result) => result,
            Err(refusal) => {
                faults.push(format!("{name}: {refusal:?}"));
                continue;
            }
        };
        let why = wrong_line([target, &tool, &result], kind, &lines);
        faults.extend(why.map(|why| format!("{name}: {why}")));
        let beside = result.joined(&turn(&result, STILL, [60.0, 0.0, 0.0]), dec);
        for (how, body) in [
            ("as built", Ok(result.clone())),
            ("laid over", Ok(turn(&result, LAID, [0.0; 3]))),
            ("mirrored", Ok(turn(&result, mirror, [0.0; 3]))),
            ("beside a copy", beside),
        ] {
            match body.and_then(|body| body.publish(dec)) {
                Ok(file) => faults.extend(
                    seams_listed_wrongly(&file.bytes)
                        .into_iter()
                        .map(|fault| format!("{name}, {how}: {fault}")),
                ),
                Err(refusal) => faults.push(format!("{name}, {how}: {refusal:?}")),
            }
        }
    }
    assert!(faults.is_empty(), "{faults:#?}");
}

/// A bore may break through a wall, or into another bore, by less than a
/// corner is wide. The search of the edges against the faces and the search
/// of the faces for their curves may then find different places, and each
/// place either finds is a corner before any edge is cut.
#[test]
fn a_bore_may_break_through_by_less_than_a_corner_is_wide() {
    let dec = &mut Decider::default();
    let block = tool_solid(&cube(["0", "0", "0"], ["60", "40", "10"]));
    let bore = |x: &str, y: &str, radius: &str| tool_solid(&rod([x, y, "-1"], radius, "12"));
    let far = bore("10", "10", "2");
    let lines = Random(13).lines(NEAR, 300);
    let mut wrong = Vec::new();
    for (name, first, second) in [
        (
            "two bores a hair into each other",
            bore("24.3", "18.1", "3"),
            bore("28.330717562", "21.495026568", "2.27"),
        ),
        (
            "a bore a hair into a larger one",
            bore("30", "20", "5"),
            bore("37.368487031", "23.115346349", "3"),
        ),
        (
            "a bore a hair through a side",
            bore("20", "2.9999999", "3"),
            bore("40", "30", "2"),
        ),
    ] {
        let mut body = block.clone();
        for tool in [&first, &second, &far] {
            match body.boolean(tool, BooleanKind::Subtract, dec) {
                Ok(result) => {
                    let why = wrong_line([&body, tool, &result], BooleanKind::Subtract, &lines);
                    wrong.extend(why.map(|why| format!("{name}: {why}")));
                    body = result;
                }
                Err(refusal) => {
                    wrong.push(format!("{name}: {refusal:?}"));
                    break;
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The tip of a cone on a wall has no normal, and is a corner of every curve
/// that ends there: a cone halved by a flat wall, and one with its tip on a
/// round one.
#[test]
fn a_drill_tip_may_lie_on_a_wall() {
    let flat = tool_solid(&cube(["0", "-5", "-5"], ["9", "10", "10"]));
    let post = tool_solid(&rod(["0", "0", "-5"], "4", "10"));
    let tip = |x: &str| tool_solid(&cone(UP, [x, "0", "-1"], ["2", "0", "3"]));
    // Pointing down, with its tip on the edge below the flat wall.
    let down = tool_solid(&cone([0, 1, 0, 0], ["0", "0.3", "-2"], ["2", "0", "3"]));
    let mut wrong = Vec::new();
    for (name, target, tool) in [
        ("a flat wall through the axis", &flat, &tip("0")),
        ("a tip on an edge", &flat, &down),
        ("a round wall through the tip", &post, &tip("4")),
        ("a round wall beside the tip", &post, &tip("3.9")),
    ] {
        judged(name, target, tool, &mut wrong);
    }
    right_or_refused(wrong, &[]);
}

/// A strip may go all the way round a slanted end, where it starts and ends at
/// one point and its shape has no closed form.
#[test]
fn a_strip_may_go_all_the_way_round() {
    let dec = &mut Decider::default();
    let step = StepId::new("cut").unwrap();
    let post = tool_solid(&rod(["0", "0", "0"], "4", "20"));
    // A block over the end, leaning by 0.3 radians.
    let (sin, cos) = (0.3f64.sin(), 0.3f64.cos());
    let lean = [[1.0, 0.0, 0.0], [0.0, cos, -sin], [0.0, sin, cos]];
    let over = tool_solid(&cube(["-10", "-10", "0"], ["20", "20", "20"]));
    let over = over.placed(lean, [0.0, 0.0, 10.0], &|origin| Origin {
        step: step.clone(),
        role: origin.role.clone(),
    });
    let cut = post.boolean(&over, BooleanKind::Subtract, dec).unwrap();
    let names: Vec<Value> = cut
        .origins()
        .map(|all| serde_json::to_value(&all[0]).unwrap())
        .collect();
    let before = volume_of(&cut, 60);
    let mut made = 0;
    for blend in [Blend::Round(0.5), Blend::Bevel([0.5, 0.5])] {
        for wall in names.iter().filter(|name| name["step"] != "cut") {
            let slant = names.iter().find(|name| name["step"] == "cut").unwrap();
            let edges: EdgeSelection =
                serde_json::from_value(json!([{"between": [slant, wall]}])).unwrap();
            let Ok(done) = cut.blend(&edges, blend, false, &step, dec) else {
                continue;
            };
            made += 1;
            assert!(done.tolerance_mm() < 1e-4, "{}", done.tolerance_mm());
            let lost = before - volume_of(&done, 60);
            // The edge is 26 mm round, and a strip takes at most an eighth of a
            // square millimetre off it.
            assert!((0.5..4.0).contains(&lost), "{lost}");
        }
    }
    assert_eq!(made, 2);
}

/// A ring of 20 mm with a slit 0.0005 mm wide. The two ends of its spline walls are nearer
/// to each other than a file's numbers are exact, and each has a wall of the slit, so they
/// are not one. A rim that ends at the slit is rounded as on any other part.
#[test]
fn a_slit_narrower_than_a_files_digits_stays_open() {
    let ring = part(include_bytes!("fixtures/slit-ring.step"));
    let round = json!({
        "id": "round", "op": "fillet", "body": "part", "radius": "0.49",
        "edges": edge(["#370", "#418"]),
    });
    let result = ring.tolerant("a rim at a slit", &[round]);
    let found = volume(&result);
    assert!((found - 1608.195).abs() < 0.01, "{found}");
}

/// The volume of a file's bodies as the scene draws them, with every face of them drawn and
/// read.
fn shown(opened: &OpenedStep) -> f64 {
    (0..opened.bodies().len())
        .map(|i| shown_body(opened, i))
        .sum()
}

fn shown_body(opened: &OpenedStep, body: usize) -> f64 {
    let dec = &mut Decider::default();
    let solid = opened.solid(body, dec).unwrap();
    drawn(&solid.model, solid.body)
}

/// The volume of a body's drawing, which has all its faces.
fn drawn(model: &Model, body: BodyId) -> f64 {
    let dec = &mut Decider::default();
    let skin = catallax_mesh::skin::skin_body(model, body, dec).unwrap();
    assert!(skin.unread.is_empty(), "{:?}", skin.unread);
    let options = catallax_mesh::PreviewOptions {
        chord_tolerance: Rational::parse("0.001").unwrap(),
        ..Default::default()
    };
    let mesh = catallax_mesh::preview_body(model, body, &options, dec).unwrap();
    assert!(mesh.omitted.is_empty(), "{:?}", mesh.omitted);
    assert_eq!(mesh.faces.len(), model.faces_of_body(body).len());
    let corners = mesh.triangles.iter().map(|triangle| triangle.vertices);
    corners
        .map(|corners| {
            let [a, b, c] = corners.map(|i| mesh.positions[i]);
            (0..3)
                .map(|i| {
                    let [j, k] = [(i + 1) % 3, (i + 2) % 3];
                    a[i] * (b[j] * c[k] - b[k] * c[j]) / 6.0
                })
                .sum::<f64>()
        })
        .sum()
}

fn drilled(at: [&str; 3], diameter: &str, depth: Value) -> Value {
    json!({
        "id": "drilled", "op": "hole", "target": "part", "diameter": diameter,
        "depth": depth, "tip": {"cone": "118"},
        "at": [{"id": "h", "point": at, "direction": ["0", "0", "-1"]}],
    })
}

/// The slit ring keeps its spline walls as opened and with a hole through it. It is 8 mm
/// high between walls of 6 and 10 mm, which its splines keep to within 0.01 mm.
#[test]
fn a_slit_ring_shows_all_its_walls() {
    use std::f64::consts::PI;
    let ring = part(include_bytes!("fixtures/slit-ring.step"));
    let whole = 8.0 * PI * (100.0 - 36.0);
    let found = shown(&ring.opened);
    assert!((found - whole).abs() < 1.0, "{found} for {whole}");
    let hole = drilled(["-8", "0", "8"], "2", json!("through"));
    let result = ring.tolerant("a hole in a slit ring", &[hole]);
    let left = shown(result.opened().unwrap());
    assert!((found - left - 8.0 * PI).abs() < 0.05, "{found}, {left}");
}

/// A cut can leave the ring's round walls with an edge along one side of the slit only: one
/// opposite the slit makes two halves of the ring, and each has one of its two flats.
#[test]
fn a_slit_ring_shows_its_walls_after_a_cut_at_the_slit() {
    let ring = part(include_bytes!("fixtures/slit-ring.step"));
    let before = shown(&ring.opened);
    // The area between the two circles from their middle out to `half` on one side.
    let under = |radius: f64, half: f64| {
        (half * (radius * radius - half * half).sqrt() + radius * radius * (half / radius).asin())
            / 2.0
    };
    let through = 16.0 * (under(10.0, 3.0) - under(6.0, 3.0));
    let from_outside = 16.0 * (under(10.0, 1.5) - 7.5 * 1.5);
    let cuts = [
        (
            "through the ring on x",
            ["-12", "-3", "-2"],
            ["8", "6", "12"],
            through,
        ),
        (
            "through the ring on y",
            ["-3", "-12", "-2"],
            ["6", "8", "12"],
            through,
        ),
        (
            "in its outside on x",
            ["-10.5", "-1.5", "-1"],
            ["3", "3", "10"],
            from_outside,
        ),
        (
            "in its outside on y",
            ["-1.5", "-10.5", "-1"],
            ["3", "3", "10"],
            from_outside,
        ),
    ];
    for (name, at, size, lost) in cuts {
        let steps = [cube(at, size), boolean("cut", "subtract", "part", "tool")];
        let result = ring.tolerant(name, &steps);
        let left = shown(result.opened().unwrap());
        assert!(
            (before - left - lost).abs() < 0.1,
            "{name}: {before}, {left}, {lost}"
        );
        assert_eq!(open_edges(&result), 0, "{name}");
    }
}

/// A cut along the axis of a drilled hole leaves two lines that meet at the tip of its cone.
/// Drawn from the tip, the one can be taken for the other, which never comes to its end.
#[test]
fn a_hole_cut_through_its_tip_is_drawn_in_little_time() {
    let drilled = part(include_bytes!(
        "../../../tools/guard/parts/walls-drilled.step"
    ));
    let steps = [
        cube(["-6", "20", "5.6"], ["72", "24", "4.8"]),
        boolean("cut", "subtract", "part", "tool"),
    ];
    let EvaluationOutcome::Model(cut) = drilled.build(&steps).0.unwrap();
    let cut = cut.checkpoint().expect("the part and the block are exact");
    let left = drawn(&cut.built().model, cut.built().result);
    assert!((left - 30_660.5).abs() < 0.3, "{left}");
}

/// Through the hollow side of a ring run lines that lie in its surface, and points along one
/// are nearly in one line. No triangle between such points stands on its edge.
#[test]
fn no_triangle_of_a_cut_ring_stands_on_its_edge() {
    let ring = part(include_bytes!(
        "../../catallax-import/tests/fixtures/rings/ring.step"
    ));
    let steps = [
        cube(["-22", "-5.5", "-4.05"], ["22", "11", "8.1"]),
        boolean("cut", "subtract", "part", "tool"),
    ];
    let result = ring.tolerant("a cut ring", &steps);
    let dec = &mut Decider::default();
    let solid = result.opened().unwrap().solid(0, dec).unwrap();
    let options = catallax_mesh::PreviewOptions {
        chord_tolerance: Rational::parse("0.0051").unwrap(),
        ..Default::default()
    };
    let mesh = catallax_mesh::preview_body(&solid.model, solid.body, &options, dec).unwrap();
    let mut beside = std::collections::HashMap::<_, Vec<[f64; 3]>>::new();
    for triangle in &mesh.triangles {
        let corners = triangle.vertices;
        let [a, b, c] = corners.map(|i| mesh.positions[i]);
        let [u, v]: [[f64; 3]; 2] = [b, c].map(|end| std::array::from_fn(|i| end[i] - a[i]));
        let out: [f64; 3] = std::array::from_fn(|i| {
            let [j, k] = [(i + 1) % 3, (i + 2) % 3];
            u[j] * v[k] - u[k] * v[j]
        });
        for i in 0..3 {
            let [from, to] = [corners[i], corners[(i + 1) % 3]];
            let side = (triangle.face, from.min(to), from.max(to));
            beside.entry(side).or_default().push(out);
        }
    }
    let folded = beside.values().filter(|sides| match sides[..] {
        [a, b] => (0..3).map(|i| a[i] * b[i]).sum::<f64>() < 0.0,
        _ => false,
    });
    assert_eq!(folded.count(), 0);
}

/// A tilted part of splines, drilled beside its spline walls: a result has the paths of its
/// edges on its faces, and every face still reads without them.
#[test]
fn every_wall_of_splines_is_read_after_a_hole() {
    let tilted = part(include_bytes!("../../../tools/guard/parts/e-tilted.step"));
    let before = shown(&tilted.opened);
    let hole = drilled(
        ["22.3002", "18.266", "28.4141"],
        "0.9801",
        json!({"blind": "10.0969"}),
    );
    let result = tilted.tolerant("a hole beside spline walls", &[hole]);
    let lost = before - shown(result.opened().unwrap());
    // The drill is no longer than its shank and its tip.
    let radius = 0.49005f64;
    let tip = radius / 59f64.to_radians().tan();
    let most = std::f64::consts::PI * radius * radius * (10.0969 + tip / 3.0);
    assert!((0.1..most + 0.05).contains(&lost), "{lost} of {most}");
}

/// A spline cone whose base lies 0.01 mm below the end of its wall. The wall is written
/// longer to hold the rim, and only there: past the tip it would come back over itself, and
/// the file would be no solid.
#[test]
fn a_loose_cone_is_written_longer_at_its_rim_only() {
    let cone = part(include_bytes!("fixtures/loose-cone.step"));
    let tool = json!({
        "id": "tool", "op": "block", "size": ["8", "8", "6"],
        "pose": {
            "rotation": ["1", "0", "0", "0"],
            "translation": ["1.882313", "1.919866", "7.4362"],
        },
    });
    let cut = boolean("cut", "subtract", "part", "tool");
    let result = cone.tolerant("a cut in a loose cone", &[tool, cut]);
    // A solid with a face that may look either way has no weight.
    let (weight, _) =
        weigh_opened(result.opened().unwrap(), 0, 1e-9, &mut Decider::default()).unwrap();
    let found = weight.volume.value;
    assert!((found - 782.17).abs() < 1.0, "{found}");
}

/// The rim of a countersink may run almost along the wall it is cut into: the
/// wall is so wide that the two are a hundredth apart at most.
#[test]
fn a_rim_may_run_along_its_wall() {
    let post = tool_solid(&rod(["0", "0", "-5"], "40", "10"));
    // Turned to point along x, with its rim on the wall.
    let along = [[0.0, 0.0, 1.0], [0.0, 1.0, 0.0], [-1.0, 0.0, 0.0]];
    let sink = tool_solid(&cone(UP, ["0", "0", "0"], ["1", "2", "1"]));
    let shank = tool_solid(&rod(["0", "0", "1"], "2", "3"));
    let sink = sink
        .boolean(&shank, BooleanKind::Unite, &mut Decider::default())
        .unwrap();
    let mut wrong = Vec::new();
    for off in [0.0, 1e-4, -1e-4, 0.02] {
        let tool = turn(&sink, along, [39.0 + off, 0.0, 0.0]);
        judged(&format!("{off} off"), &post, &tool, &mut wrong);
    }
    right_or_refused(wrong, &[]);
}

/// The volume of a solid from its parts along upright lines.
fn volume_of(solid: &EditSolid, steps: i32) -> f64 {
    let dec = &mut Decider::default();
    let [low, high] = solid.bounds(dec).unwrap();
    let step: [f64; 2] = std::array::from_fn(|i| (high[i] - low[i]) / f64::from(steps));
    let at = |i: usize, k: i32| low[i] + (f64::from(k) + 0.437) * step[i];
    let lines: Vec<_> = (0..steps)
        .flat_map(|i| {
            (0..steps).map(move |j| [[at(0, i), at(1, j), low[2] - 1.0], [0.0, 0.0, 1.0]])
        })
        .collect();
    let spans = solid.spans_inside(&lines, dec).unwrap();
    let long: f64 = spans.iter().flatten().flatten().map(|[a, b]| b - a).sum();
    long * step[0] * step[1]
}

/// Every form and every sense STEP has for one shape reads as that shape, the
/// right way out, and takes a cut.
#[test]
fn every_way_of_writing_a_solid_takes_a_cut() {
    let mut wrong = Vec::new();
    for way in step_ways::ways() {
        let solid = read(&way.source);
        // An inside out or missing face is far more than this off.
        let whole = volume_of(&solid, 12);
        if (whole - way.volume).abs() > 0.1 * way.volume {
            wrong.push(format!("{}: {whole}, not {}", way.name, way.volume));
            continue;
        }
        let dec = &mut Decider::default();
        let [low, high] = solid.bounds(dec).unwrap();
        // A bar through the middle, as long as the part is wide.
        let size: [f64; 3] = std::array::from_fn(|i| high[i] - low[i]);
        let half = [0.3 * size[0], 2.0 * size[1], 0.3 * size[2]];
        let bar = tool_solid(&json!({"id": "tool", "op": "block",
            "size": half.map(|x| format!("{x:.6}")), "pose": pose([0, 0, 0])}));
        let shift = std::array::from_fn(|i| 0.5 * (low[i] + high[i]) - 0.5 * half[i] + 0.01);
        let bar = turn(&bar, STILL, shift);
        let mut random = Random(3);
        let lines: Vec<_> = (0..30)
            .map(|_| {
                let at = std::array::from_fn(|i| random.next(low[i], high[i]));
                [at, [(); 3].map(|()| random.next(-1.0, 1.0))]
            })
            .collect();
        let why = match solid.boolean(&bar, BooleanKind::Subtract, dec) {
            Ok(cut) => wrong_line([&solid, &bar, &cut], BooleanKind::Subtract, &lines),
            Err(refusal) => Some(format!("{refusal:?}")),
        };
        wrong.extend(why.map(|why| format!("{}: {why}", way.name)));
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The seam of a ball that is a spline ends at its pole. The path of the seam on
/// the ball is written up to there however large the ball is: a last stretch left
/// out grows with it.
#[test]
fn a_seam_runs_up_to_the_pole_of_a_large_ball() {
    // The file's own size, and ten times it: a ball 1.4 m wide.
    let file = include_str!("../../../tools/guard/parts/pole-nball_t45_b-0.01_rest_p1_s7.step");
    let bore = tool_solid(&rod(["0", "0", "0"], "10", "4000"));
    for unit in ["(.MILLI.,.METRE.)", "(.CENTI.,.METRE.)"] {
        let solid = read(file.replace("(.MILLI.,.METRE.)", unit).as_bytes());
        let dec = &mut Decider::default();
        let [low, high] = solid.bounds(dec).unwrap();
        let middle: [f64; 3] = std::array::from_fn(|i| 0.5 * (low[i] + high[i]));
        let bore = turn(&bore, STILL, [middle[0], middle[1], middle[2] - 2000.0]);
        let drilled = solid.boolean(&bore, BooleanKind::Subtract, dec).unwrap();
        let mut random = Random(5);
        let lines: Vec<_> = (0..40)
            .map(|_| {
                let at = std::array::from_fn(|i| random.next(low[i], high[i]));
                [at, [(); 3].map(|()| random.next(-1.0, 1.0))]
            })
            .collect();
        let why = wrong_line([&solid, &bore, &drilled], BooleanKind::Subtract, &lines);
        assert!(why.is_none(), "{unit}: {why:?}");
        drilled.publish(dec).unwrap();
    }
}

/// A changed part is written under the name of its recipe, and one that is only opened
/// under the name it came with.
#[test]
fn a_part_is_written_under_its_own_name() {
    let part = part(SAMPLED);
    let holds = |file: &[u8], name: &str| {
        let text = std::str::from_utf8(file).unwrap();
        for entity in [
            format!("PRODUCT('{name}','{name}',"),
            format!("MANIFOLD_SOLID_BREP('{name}',"),
        ] {
            assert!(text.contains(&entity), "{entity}");
        }
    };
    let opened = write_opened(&part.opened, 0, &mut Decider::default()).unwrap();
    holds(&opened.bytes, "block with bore");
    let strip = |op: &str, size: &str| json!({"id": op, "op": op, "body": "part", "edges": edge(SAMPLED_FACES), size: "1"});
    for steps in [
        vec![strip("chamfer", "distance")],
        vec![strip("fillet", "radius")],
        vec![
            block("tool", [-2, -9, 4], [4, 3, 3]),
            boolean("cut", "subtract", "part", "tool"),
        ],
    ] {
        let mut recipe = part.recipe(&steps);
        recipe.name = "Cover plate".into();
        let files = ImportFiles::from([(part.sha256.clone(), part.bytes)]);
        let opened = OpenedFiles::from([(part.sha256.clone(), Arc::clone(&part.opened))]);
        let mut dec = Decider::default();
        let built = evaluate_outcome_with_opened(&recipe, None, &files, &opened, &mut dec);
        let EvaluationOutcome::Model(result) = built.unwrap();
        holds(result.step_bytes().unwrap(), "Cover plate");
    }
}

/// A strip that breaks into a hollow leaves the same body as the hollow cut
/// after it.
#[test]
fn a_strip_may_break_into_a_hollow() {
    let part = part(SAMPLED);
    let step = StepId::new("part").unwrap();
    let solid = |steps: &[Value]| {
        let result = part.tolerant("hollow", steps);
        EditSolid::of_opened(
            result.opened().unwrap(),
            &step,
            None,
            &mut Decider::default(),
        )
        .unwrap()
    };
    let pocket = json!({"id": "tool", "op": "block", "size": ["4", "1.5", "1.5"],
        "pose": turned(UP, ["-2", "-7.7", "4"])});
    let hollow = boolean("hollow", "subtract", "part", "tool");
    let mut wrong = Vec::new();
    for (op, size, value) in [("fillet", "radius", "3"), ("chamfer", "distance", "2")] {
        let strip = |body: &str| {
            let mut strip =
                json!({"id": "strip", "op": op, "body": body, "edges": edge(SAMPLED_FACES)});
            strip[size] = json!(value);
            strip
        };
        let plain = solid(&[strip("part")]);
        let broken = solid(&[pocket.clone(), hollow.clone(), strip("hollow")]);
        let lines = Random(5).lines(NEAR, 1500);
        let bodies = [&plain, &tool_solid(&pocket), &broken];
        wrong.extend(
            wrong_line(bodies, BooleanKind::Subtract, &lines).map(|why| format!("{op}: {why}")),
        );
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A prism whose outline is one quadratic spline with eight knots on a circle
/// and lobes in and out between them, `away` below its profile.
fn lobed(away: f64) -> Vec<u8> {
    let mut file = step_file::File::default();
    let eighth = std::f64::consts::FRAC_PI_4;
    let mut plan: Vec<[f64; 2]> = (0..8)
        .flat_map(|k| {
            let at = |angle: f64, r: f64| [r * angle.cos(), r * angle.sin()];
            let start = eighth * f64::from(k);
            let lobe = if k % 2 == 0 { 0.4 } else { -0.4 };
            let middle = 5.0 / (0.5 * eighth).cos() + lobe;
            [at(start, 5.0), at(start + 0.5 * eighth, middle)]
        })
        .collect();
    plan.push(plan[0]);
    let mut outline = |z: f64| {
        let controls: Vec<String> = plan
            .iter()
            .map(|[x, y]| format!("#{}", file.point([*x, *y, z])))
            .collect();
        let curve = file.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',2,({}),.UNSPECIFIED.,.T.,.F.,(3,2,2,2,2,2,2,2,3),\
             (0.,1.,2.,3.,4.,5.,6.,7.,8.),.UNSPECIFIED.)",
            controls.join(",")
        ));
        let vertex = file.vertex([5.0, 0.0, z]);
        (file.edge(vertex, vertex, curve), curve, vertex)
    };
    let (low, high, profile) = (outline(0.0), outline(10.0), outline(-away).1);
    let seam = file.segment((low.2, [5.0, 0.0, 0.0]), (high.2, [5.0, 0.0, 10.0]));
    let up = file.direction(step_file::Z);
    let vector = file.add(format!("VECTOR('',#{up},1.)"));
    let wall = file.add(format!(
        "SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{vector})"
    ));
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    let top = file.on("PLANE", [[0.0, 0.0, 10.0], step_file::Z, step_file::X], "");
    let round = vec![(low.0, true), (seam, true), (high.0, false), (seam, false)];
    let faces = [
        file.face(wall, &[round], true),
        file.face(base, &[vec![(low.0, false)]], true),
        file.face(top, &[vec![(high.0, true)]], true),
    ];
    file.solid(&faces)
}

/// An outline that meets a round wall at even steps does not lie in it.
#[test]
fn an_edge_that_meets_a_wall_often_is_not_in_it() {
    let mut wrong = Vec::new();
    let tool = tool_solid(&rod(["0", "0", "-1"], "5", "9"));
    judged("eight lobes", &read(&lobed(0.0)), &tool, &mut wrong);
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A wall reaches its face however far away its profile is written.
#[test]
fn a_profile_may_be_far_from_its_wall() {
    let bar = turn(
        &tool_solid(&cube(["-9", "-1", "3"], ["18", "2", "3"])),
        STILL,
        [0.0; 3],
    );
    let mut wrong = Vec::new();
    for away in [10_005.0, 20_000.0, -20_000.0] {
        judged(&format!("{away}"), &read(&lobed(away)), &bar, &mut wrong);
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A hollow belongs to the innermost body round it, whichever is listed first.
#[test]
fn a_hollow_body_may_stand_in_another() {
    let dec = &mut Decider::default();
    let hollow = |outside: f64, inside: f64, dec: &mut Decider| {
        let [outer, inner] = [outside, inside].map(|size| {
            let sides = [(); 3].map(|()| size.to_string());
            let block =
                json!({"id": "tool", "op": "block", "size": sides, "pose": pose([0, 0, 0])});
            turn(&tool_solid(&block), STILL, [-0.5 * size; 3])
        });
        outer.boolean(&inner, BooleanKind::Subtract, dec).unwrap()
    };
    let (housing, inside) = (hollow(20.0, 14.0, dec), hollow(8.0, 4.0, dec));
    let bar = tool_solid(&cube(["-12", "-1", "-1"], ["24", "2", "2"]));
    let mut wrong = Vec::new();
    for (name, one, two) in [
        ("housing first", &housing, &inside),
        ("housing last", &inside, &housing),
    ] {
        let both = one.boolean(two, BooleanKind::Unite, dec).unwrap();
        let written = both.publish(dec).unwrap();
        let mut volumes: Vec<f64> = (0..2)
            .map(|i| {
                let step = StepId::new("part").unwrap();
                let name = written.opened.source().bodies()[i].name().to_owned();
                let body = EditSolid::of_opened(&written.opened, &step, Some(&name), dec);
                volume_of(&body.unwrap(), 40)
            })
            .collect();
        volumes.sort_by(f64::total_cmp);
        if (volumes[0] - 448.0).abs() > 20.0 || (volumes[1] - 5256.0).abs() > 100.0 {
            wrong.push(format!("{name}: {volumes:?}"));
        }
        judged(name, &both, &bar, &mut wrong);
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A through hole goes through from wherever it starts.
#[test]
fn a_through_hole_may_start_far_away() {
    let part = part(SAMPLED);
    let step = StepId::new("part").unwrap();
    for z in ["6", "100", "1000"] {
        let hole = json!({"id": "drilled", "op": "hole", "target": "part", "diameter": "2",
            "depth": "through", "tip": "flat",
            "at": [{"id": "h", "point": ["-6", "4", z], "direction": ["0", "0", "-1"]}]});
        let result = part.tolerant(z, &[hole]);
        let solid = EditSolid::of_opened(
            result.opened().unwrap(),
            &step,
            None,
            &mut Decider::default(),
        )
        .unwrap();
        let line = [[-6.0, 4.0, 20.0], [0.0, 0.0, -1.0]];
        let spans = solid
            .spans_inside(&[line], &mut Decider::default())
            .unwrap();
        assert_eq!(spans, [Some(Vec::new())], "from {z}");
    }
}

/// Blocks in one file, each a body by itself, from a corner and a size.
fn blocks(all: &[[[f64; 3]; 2]]) -> Vec<u8> {
    let mut file = step_file::File::default();
    for [low, size] in all {
        let corner = |i: usize| -> [f64; 3] {
            std::array::from_fn(|k| low[k] + if i >> k & 1 == 1 { size[k] } else { 0.0 })
        };
        let at: Vec<usize> = (0..8).map(|i| file.vertex(corner(i))).collect();
        let mut edges = std::collections::BTreeMap::new();
        let mut faces = Vec::new();
        for axis in 0..3 {
            for side in 0..2 {
                let (u, v) = (1 << ((axis + 1) % 3), 1 << ((axis + 2) % 3));
                let base = side << axis;
                let mut ring = [base, base + u, base + u + v, base + v];
                if side == 0 {
                    ring.reverse();
                }
                let uses = (0..4)
                    .map(|k| {
                        let (a, b) = (ring[k], ring[(k + 1) % 4]);
                        let edge = *edges.entry((a.min(b), a.max(b))).or_insert_with(|| {
                            let ends = [a.min(b), a.max(b)].map(|i| (at[i], corner(i)));
                            file.segment(ends[0], ends[1])
                        });
                        (edge, a < b)
                    })
                    .collect();
                let mut out = [0.0; 3];
                out[axis] = if side == 0 { -1.0 } else { 1.0 };
                let mut along = [0.0; 3];
                along[(axis + 1) % 3] = 1.0;
                let plane = file.on("PLANE", [corner(base), out, along], "");
                faces.push(file.face(plane, &[uses], true));
            }
        }
        let shell = file.shell(&faces);
        file.add(format!("MANIFOLD_SOLID_BREP('',#{shell})"));
    }
    file.finish()
}

/// The bodies of a part that run into each other stay as they are, in a copy
/// too. Only bodies of the part and of its copy that meet become one.
#[test]
fn a_copy_joins_only_where_it_meets_the_part() {
    let dec = &mut Decider::default();
    let pair = read(&blocks(&[
        [[0.0; 3], [10.0; 3]],
        [[5.0, 3.0, 2.0], [10.0; 3]],
    ]));
    let over = [[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    // Apart, the second body against its copy, and every body in the next.
    for (plane, count) in [(100.0, 4), (14.0, 3), (9.0, 1)] {
        let copy = turn(&pair, over, [2.0 * plane, 0.0, 0.0]);
        for both in [pair.joined(&copy, dec), copy.joined(&pair, dec)] {
            let written = both.unwrap().publish(dec).unwrap();
            assert_eq!(written.opened.bodies().len(), count, "at {plane}");
        }
    }
}

/// A tool may stand out of the part by any amount.
#[test]
fn a_tool_may_stand_out_by_any_share_of_the_part() {
    let mut wrong = Vec::new();
    for (thick, over) in [
        (6.0, 0.3),
        (10.0, 0.5),
        (20.0, 1.0),
        (40.0, 2.0),
        (20.0, 0.4),
    ] {
        let size = [thick, 10.0, 10.0].map(|x: f64| x.to_string());
        let block = json!({"id": "tool", "op": "block", "size": size, "pose": pose([0, 0, 0])});
        let block = tool_solid(&block);
        let height = (thick + 2.0 * over).to_string();
        let drill = tool_solid(&rod(["0", "0", "0"], "1", &height));
        // Along x, through the middle.
        let along = [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]];
        let drill = turn(&drill, along, [-over, 5.0, 5.0]);
        judged(&format!("{thick} by {over}"), &block, &drill, &mut wrong);
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A hole goes exactly where it is put, whatever it meets on the way: a face
/// it is not square to, an edge, the part's own bore. The volumes follow from
/// the shapes.
#[test]
fn a_hole_goes_where_a_person_puts_it() {
    use std::f64::consts::PI;
    let counterbore = json!({"counterbore": {"diameter": "4", "depth": "1"}});
    let countersink = json!({"countersink": {"diameter": "4", "angle": "90"}});
    let drill = json!({"cone": "118"});
    let flat = json!("flat");
    let none = Value::Null;
    let tip = PI / 3.0 / 59f64.to_radians().tan();
    // Across the bore's wall, a hole of radius 1 stops at sqrt(9 - y^2).
    let to_the_bore = 10.0 * PI
        - (0..2000)
            .map(|k| -1.0 + (f64::from(k) + 0.5) / 1000.0)
            .map(|y: f64| 2.0 * ((1.0 - y * y) * (9.0 - y * y)).sqrt() / 1000.0)
            .sum::<f64>();
    let down = ["0", "0", "-1"];
    let mut wrong = Vec::new();
    for (bytes, which) in [(NUMERICAL, "numerical"), (SAMPLED, "sampled")] {
        let part = part(bytes);
        let id = StepId::new("part").unwrap();
        let block = EditSolid::of_opened(&part.opened, &id, None, &mut Decider::default());
        let whole = volume_along(&block.unwrap());
        for (name, at, direction, depth, tip, head, removed) in [
            (
                "through",
                ["-6", "5", "6"],
                down,
                json!("through"),
                &flat,
                &none,
                6.0 * PI,
            ),
            (
                "blind",
                ["-6", "5", "6"],
                down,
                json!({"blind": "2"}),
                &drill,
                &none,
                2.0 * PI + tip,
            ),
            (
                "counterbored",
                ["-6", "5", "6"],
                down,
                json!("through"),
                &flat,
                &counterbore,
                9.0 * PI,
            ),
            (
                "countersunk",
                ["-6", "5", "6"],
                down,
                json!({"blind": "3"}),
                &drill,
                &countersink,
                2.0 * PI + 7.0 * PI / 3.0 + tip,
            ),
            // The drill's floor lies in the far face.
            (
                "to the far face",
                ["-6", "5", "6"],
                down,
                json!({"blind": "6"}),
                &flat,
                &none,
                6.0 * PI,
            ),
            (
                "leaning",
                ["-6", "5", "6"],
                ["1", "0", "-2"],
                json!("through"),
                &flat,
                &none,
                3.0 * 5f64.sqrt() * PI,
            ),
            (
                "over an edge",
                ["-3", "8", "6"],
                down,
                json!("through"),
                &flat,
                &none,
                3.0 * PI,
            ),
            (
                "into the bore",
                ["-10", "0", "3"],
                ["1", "0", "0"],
                json!({"blind": "10"}),
                &flat,
                &none,
                to_the_bore,
            ),
        ] {
            let name = format!("{which} {name}");
            let mut hole = json!({"id": "drilled", "op": "hole", "target": "part", "diameter": "2",
                "depth": depth, "tip": tip,
                "at": [{"id": "h", "point": at, "direction": direction}]});
            if !head.is_null() {
                hole["head"] = head.clone();
            }
            let result = part.tolerant(&name, &[hole]);
            assert_eq!(result.opened().unwrap().bodies().len(), 1, "{name}");
            let tolerance = result.tolerance_mm().to_f64_nearest();
            assert!(STATED.contains(&tolerance), "{name}: {tolerance}");
            let solid =
                EditSolid::of_opened(result.opened().unwrap(), &id, None, &mut Decider::default())
                    .unwrap();
            let found = whole - volume_along(&solid);
            if (found - removed).abs() > 0.15 {
                wrong.push(format!("{name}: {found}, not {removed}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The volume of a solid over the block, from its spans along upright lines.
fn volume_along(solid: &EditSolid) -> f64 {
    const STEP: f64 = 0.08;
    let at = |k: i32| (f64::from(k) + 0.437) * STEP;
    let lines = |aside: f64| -> Vec<_> {
        (-130..130)
            .flat_map(|i| (-105..105).map(move |j| (i, j)))
            .map(|(i, j)| [[at(i) + aside, at(j) + aside, -20.0], [0.0, 0.0, 1.0]])
            .collect()
    };
    // A line in an edge's tolerance says nothing, and one beside it does.
    let [first, second] = [0.0, 0.011].map(|x| {
        solid
            .spans_inside(&lines(x), &mut Decider::default())
            .unwrap()
    });
    let spans: Vec<_> = first
        .into_iter()
        .zip(second)
        .map(|(a, b)| a.or(b))
        .collect();
    let long: f64 = spans
        .iter()
        .flatten()
        .flatten()
        .map(|[from, to]| to - from)
        .sum();
    long * STEP * STEP
}

/// The edges of the display mesh that no second triangle closes, with points
/// that fall together taken as one.
fn open_edges(result: &ModelBody) -> usize {
    open_edges_of(result.opened().unwrap())
}

fn open_edges_of(opened: &OpenedStep) -> usize {
    let mut open = 0;
    for i in 0..opened.bodies().len() {
        assert!(opened.gaps(i).is_some());
        let mesh =
            drawing::of_opened(opened, i, &Default::default(), &mut Decider::default()).unwrap();
        let why: Vec<_> = mesh.omitted.iter().map(|left| left.reason()).collect();
        assert!(why.is_empty(), "{why:?}");
        let mut ids = std::collections::BTreeMap::new();
        let weld: Vec<usize> = mesh
            .positions
            .iter()
            .map(|p| {
                let next = ids.len();
                *ids.entry(p.map(|x| (x * 1e7).round() as i64))
                    .or_insert(next)
            })
            .collect();
        let mut uses = std::collections::BTreeMap::new();
        for t in &mesh.triangles {
            let [a, b, c] = t.vertices.map(|v| weld[v]);
            if a == b || b == c || a == c {
                continue;
            }
            for (x, y) in [(a, b), (b, c), (c, a)] {
                let (key, way) = if x < y { ([x, y], 1) } else { ([y, x], -1) };
                *uses.entry(key).or_insert(0) += way;
            }
        }
        open += uses.values().filter(|sum| **sum != 0).count();
    }
    open
}

/// Walls that touch along a line or at a point share a corner where their
/// rims meet, so every face has boundaries that a reader can follow and the
/// display closes: holes that touch each other or the part's own bore, with
/// another hole after them, and a mirror image and a row whose bores touch.
#[test]
fn walls_that_touch_are_drawn_closed() {
    use std::f64::consts::PI;
    let part = part(SAMPLED);
    let hole = |id: &str, target: &str, x: &str, y: &str| {
        json!({"id": id, "op": "hole", "target": target, "diameter": "2",
            "depth": "through", "tip": "flat",
            "at": [{"id": "h", "point": [x, y, "6"], "direction": ["0", "0", "-1"]}]})
    };
    let touching = [
        hole("one", "part", "-6", "3"),
        hole("two", "one", "-6", "5"),
        hole("three", "two", "6", "-4"),
    ];
    let on_the_bore = [hole("one", "part", "4", "0"), hole("two", "one", "-6", "5")];
    let mirror = [
        json!({"id": "pair", "op": "mirror", "body": "part", "keep_original": true,
            "plane": {"point": ["3", "0", "0"], "normal": ["1", "0", "0"]}}),
    ];
    let row = [json!({"id": "row", "op": "pattern", "body": "part",
        "layout": {"linear": {"vector": ["6", "0", "0"], "count": 2}}})];
    // A copy fills the bore of the other where their bores only touch.
    let filled = BLOCK + 9.0 * PI * 6.0;
    for (name, steps, expected) in [
        ("touching holes", &touching[..], BLOCK - 18.0 * PI),
        ("a hole on the bore", &on_the_bore[..], BLOCK - 12.0 * PI),
        ("mirrored bores", &mirror[..], filled + 6.0 * 16.0 * 6.0),
        ("a row of bores", &row[..], filled + 6.0 * 16.0 * 6.0),
    ] {
        let result = part.tolerant(name, steps);
        assert_eq!(open_edges(&result), 0, "{name}");
        let ratio = volume(&result) / expected;
        assert!((ratio - 1.0).abs() < 3e-4, "{name}: {ratio}");
    }
}

/// The wall of a vase is one closed spline face, and its rims start at the seam. A
/// corner there that is loose is still where the rim starts, so the vase hollows as one
/// with a right corner does. Without its wall two plates of 0.8 mm are left.
#[test]
fn a_vase_with_a_loose_corner_at_its_seam_is_hollowed() {
    let loose = include_str!("fixtures/vase-loose-corner.step");
    let corner = "31.69982091114853,1.1970696009288366,8.899383000431925";
    assert_eq!(loose.matches(corner).count(), 1);
    let closer = "31.70000250166878,1.1999997983416335,8.899998356531958";
    let [far, near] = [loose.to_owned(), loose.replace(corner, closer)]
        .map(|file| part(file.into_bytes().leak()));
    let hollow = |wall: &str, open: &[&str]| {
        let open: Vec<Value> = (open.iter())
            .map(|key| json!({"face": {"step": "part", "role": {"imported": {"key": key}}}}))
            .collect();
        json!({"id": "hollow", "op": "shell", "body": "part", "thickness": wall, "open": open})
    };
    for (name, part, step, solids, expected) in [
        ("0.003 mm, no wall", &far, hollow("0.8", &["#17"]), 2, 832.0),
        (
            "0.000003 mm, no wall",
            &near,
            hollow("0.8", &["#17"]),
            2,
            832.0,
        ),
        (
            "0.003 mm, open end",
            &far,
            hollow("1", &["#832"]),
            1,
            2506.9,
        ),
    ] {
        let result = part.tolerant(name, &[step]);
        assert_eq!(result.opened().unwrap().bodies().len(), solids, "{name}");
        assert_eq!(open_edges(&result), 0, "{name}");
        let ratio = volume(&result) / expected;
        assert!((ratio - 1.0).abs() < 1e-3, "{name}: {ratio}");
    }
}

/// The good rim of the vase, with its curve 0.0001 mm on along itself and 0.003 mm off
/// the end of the vase. So the curve starts beside the seam of the wall, by less than the
/// rim is loose, and the rim starts at the seam all the same.
#[test]
fn a_rim_whose_curve_starts_beside_the_seam_takes_an_edit() {
    let file = include_str!("fixtures/vase-loose-corner.step");
    let point = |line: &str| -> Option<(usize, [f64; 3])> {
        let (id, rest) = line
            .strip_prefix('#')?
            .split_once(" = CARTESIAN_POINT('',(")?;
        let mut at = rest.strip_suffix("));")?.split(',').map(str::parse);
        let mut next = || at.next()?.ok();
        Some((id.parse().ok()?, [next()?, next()?, next()?]))
    };
    let rim = 629..=721;
    let ends: Vec<[f64; 3]> = (file.lines().filter_map(point))
        .filter(|(id, _)| [629, 630].contains(id))
        .map(|(_, at)| at)
        .collect();
    let along: [f64; 3] = std::array::from_fn(|i| ends[1][i] - ends[0][i]);
    let long = along.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mut moved = 0;
    let lines = file.lines().map(|line| match point(line) {
        Some((id, at)) if rim.contains(&id) => {
            moved += 1;
            let [x, y, z]: [f64; 3] = std::array::from_fn(|i| at[i] + 1e-4 * along[i] / long);
            format!(
                "#{id} = CARTESIAN_POINT('',({:?},{y:?},{z:?}));\n",
                x + 0.003
            )
        }
        _ => format!("{line}\n"),
    });
    let file: String = lines.collect();
    assert_eq!(moved, 93);
    let mirror = json!({"id": "mirror", "op": "mirror", "body": "part", "keep_original": false,
        "plane": {"point": ["0", "0", "0"], "normal": ["0", "0", "1"]}});
    let mirrored = |name: &str, bytes: &'static [u8]| {
        let result = part(bytes).tolerant(name, std::slice::from_ref(&mirror));
        assert_eq!(open_edges(&result), 0, "{name}");
        volume(&result)
    };
    let whole = mirrored(
        "as it was",
        include_bytes!("fixtures/vase-loose-corner.step"),
    );
    let ratio = mirrored("beside the seam", file.into_bytes().leak()) / whole;
    assert!((ratio - 1.0).abs() < 1e-3, "{ratio}");
}

/// A part with a loose corner against its own copy, moved or mirrored so that
/// walls of the two lie in each other and the loose corner of one is on an edge
/// or a wall of the other. The corner is one place, however far from it its
/// walls meet.
#[test]
fn a_loose_part_joins_its_own_copy() {
    let mut wrong = Vec::new();
    for (which, bytes) in [("numerical", NUMERICAL), ("sampled", SAMPLED)] {
        let opened = part(bytes).opened;
        let id = StepId::new("part").unwrap();
        let dec = &mut Decider::default();
        let part = EditSolid::of_opened(&opened, &id, None, dec).unwrap();
        for (k, at) in [
            [8.0, 0.0, 0.0],
            [-8.0, 0.0, 0.0],
            [0.0, 7.0, 0.0],
            [0.0, -7.0, 0.0],
            [0.0, 0.0, 2.5],
            [0.0, 0.0, -2.5],
            [8.0, 7.0, 0.0],
            [-8.0, 0.0, 2.5],
            [0.0, 0.0, 0.0],
        ]
        .into_iter()
        .enumerate()
        {
            let copy = part.placed(STILL, at, &Clone::clone);
            for kind in [
                BooleanKind::Unite,
                BooleanKind::Subtract,
                BooleanKind::Intersect,
            ] {
                let lines = Random(k as u64 + 1).lines(NEAR, 200);
                let why = match part.boolean(&copy, kind, dec) {
                    Ok(result) => wrong_line([&part, &copy, &result], kind, &lines),
                    // The part without itself.
                    Err(refusal) if refusal.code == "tolerant.empty" && k == 8 => None,
                    Err(refusal) => Some(format!("{refusal:?}")),
                };
                wrong.extend(why.map(|why| format!("{which} {at:?} {kind:?}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A tool far smaller than the wall it stands in is cut all the same: no row
/// of points over the wall has to find it. Balls and a ring on rods up to a
/// thousand times their size, cut out and added, judged along lines through
/// the tool.
#[test]
fn a_small_tool_on_a_large_wall_is_cut() {
    let dec = &mut Decider::default();
    let mut wrong = Vec::new();
    let mut random = Random(3);
    for (wall, sizes) in [
        ("10", &[0.5, 4.0][..]),
        ("25", &[0.5, 1.0][..]),
        ("50", &[0.05, 0.5, 1.0, 2.0][..]),
    ] {
        let post = tool_solid(&rod(["0", "0", "0"], wall, "30"));
        let wall: f64 = wall.parse().unwrap();
        for (k, r) in sizes.iter().flat_map(|r| (0..3).map(move |k| (k, *r))) {
            let (s, c) = (0.37 + 2.1 * f64::from(k) + r).sin_cos();
            let far = wall + 0.3 * r;
            let at = [far * c, far * s, 4.0 + 9.0 * f64::from(k)];
            let ball = tool_solid(
                &json!({"id": "tool", "op": "sphere", "radius": r.to_string(),
                "pose": turned(UP, ["0", "0", "0"])}),
            );
            let ball = turn(&ball, STILL, at);
            let lines: Vec<[[f64; 3]; 2]> = (0..120)
                .map(|_| {
                    [
                        at.map(|x| x + random.next(-r, r)),
                        [(); 3].map(|()| random.next(-1.0, 1.0)),
                    ]
                })
                .collect();
            for kind in [BooleanKind::Subtract, BooleanKind::Unite] {
                let why = match post.boolean(&ball, kind, dec) {
                    Ok(result) => wrong_line([&post, &ball, &result], kind, &lines),
                    Err(refusal) => Some(format!("{refusal:?}")),
                };
                wrong.extend(why.map(|why| format!("wall {wall}, ball {r}, {k}, {kind:?}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Features follow each other, and later ones find earlier faces by name.
#[test]
fn features_go_on_from_each_other() {
    let part = part(SAMPLED);
    let [top, _] = SAMPLED_FACES;
    let result = part.tolerant(
        "chain",
        &[
            block("post", [5, 3, 6], [3, 3, 4]),
            boolean("boss", "union", "part", "post"),
            json!({"id": "round", "op": "fillet", "body": "boss", "radius": "0.5", "edges": [{
                "between": [
                    {"step": "part", "role": {"imported": {"key": top}}},
                    {"step": "post", "role": {"side": {"segment": "y_min"}}},
                ],
            }]}),
            json!({"id": "drilled", "op": "hole", "target": "round", "diameter": "2",
                "depth": {"blind": "2"}, "tip": {"cone": "118"},
                "at": [{"id": "h", "point": ["-6", "5", "6"], "direction": ["0", "0", "-1"]}]}),
            json!({"id": "row", "op": "pattern", "body": "drilled",
                "layout": {"linear": {"vector": ["0", "30", "0"], "count": 3}}}),
        ],
    );
    assert_eq!(result.opened().unwrap().bodies().len(), 3);
    // A face with a pole, as a drill's tip has, is written in two, and both
    // have the face's name: the names are counted, not the written faces.
    let named = |role: &str| {
        result
            .face_origins()
            .values()
            .flatten()
            .map(|origin| serde_json::to_value(origin).unwrap().to_string())
            .filter(|copied| copied.contains(role))
            .collect::<std::collections::BTreeSet<String>>()
            .len()
    };
    assert_eq!(
        (named("\"blend\""), named("\"wall\""), named("\"tip\"")),
        (3, 3, 3)
    );
}

/// IGES of a part and of a feature's result, which state no deviation.
#[test]
fn a_loose_part_writes_iges() {
    use catallax_import::tolerant::edit::{IgesAppearance, write_iges};
    let part = part(NUMERICAL);
    let cut = part.tolerant(
        "cut",
        &[
            block("tool", [5, -9, 3], [3, 4, 4]),
            boolean("cut", "subtract", "part", "tool"),
        ],
    );
    for (opened, faces) in [(part.opened.as_ref(), 7), (cut.opened().unwrap(), 11)] {
        let appearance = IgesAppearance {
            bodies: [(0, "Block".to_owned())].into(),
            ..IgesAppearance::default()
        };
        let mut file = Vec::new();
        let report = write_iges(opened, &appearance, &mut Decider::default(), &mut file).unwrap();
        assert_eq!((report.solids, report.faces), (1, faces));
        assert!(STATED.contains(&report.resolution.to_f64_nearest()));
        assert!(String::from_utf8_lossy(&file).contains("deviation not established"));
        let read = catallax_import::read_iges(&file).unwrap();
        assert_eq!(read.named_faces().count(), faces);
        let names = catallax_import::read_iges_names(&file).unwrap();
        assert_eq!(names.values().collect::<Vec<_>>(), ["Block"]);
    }
}

/// A part of one step, opened from the file it is written to.
fn exact_part(step: Value) -> Part {
    let recipe = Recipe::parse(
        &json!({
            "format": catallax_recipe::FORMAT, "name": "part",
            "result": step["id"], "steps": [step],
        })
        .to_string(),
    )
    .unwrap();
    let built = catallax_features::evaluate(&recipe, &mut Decider::default()).unwrap();
    let mut bytes = Vec::new();
    catallax_step::write_step(
        &built.model,
        &[built.result],
        &Default::default(),
        &mut Decider::default(),
        &mut bytes,
    )
    .unwrap();
    let part = part(Box::leak(bytes.into_boxed_slice()));
    assert!(part.opened.exact(0).is_some());
    part
}

#[test]
fn a_cut_with_no_exact_form_goes_on_within_a_tolerance() {
    // A flat beside a ring's axis cuts it in a curve of the fourth degree.
    let part = exact_part(ring("0", "5"));
    let cut = [
        block("side", [3, -10, -10], [20, 20, 20]),
        boolean("cut", "subtract", "part", "side"),
    ];
    let left = volume(&part.tolerant("a flat beside the axis", &cut));
    // What a disc of radius `r` has past the flat, and the ring's own discs one
    // height after another.
    let past = |r: f64| r * r * (3.0 / r).acos() - 3.0 * (r * r - 9.0).sqrt();
    let layers = 20_000;
    let gone: f64 = (0..layers)
        .map(|i| {
            let z = (f64::from(i) + 0.5) / f64::from(layers) * 2.0 - 1.0;
            let half = (1.0 - z * z).sqrt();
            (past(5.0 + half) - past(5.0 - half)) * 2.0 / f64::from(layers)
        })
        .sum();
    let whole = 10.0 * std::f64::consts::PI.powi(2);
    assert!(
        (left / (whole - gone) - 1.0).abs() < 2e-3,
        "{left} for {}",
        whole - gone
    );
}

/// An exact part opened by the caller is built as it always was.
#[test]
fn an_exact_part_stays_exact() {
    let part = exact_part(block("a", [0, 0, 0], [2, 3, 4]));
    let steps = [
        block("tool", [1, 1, 1], [5, 5, 5]),
        boolean("cut", "subtract", "part", "tool"),
    ];
    let files = ImportFiles::from([(part.sha256.clone(), part.bytes)]);
    let (with, work) = part.build(&steps);
    let (without, plain) = with_operation_budget(20_000_000, || {
        evaluate_incremental_outcome(&part.recipe(&steps), None, &files, &mut Decider::default())
    });
    let [with, without] = [with, without].map(|outcome| {
        let EvaluationOutcome::Model(body) = outcome.unwrap();
        body.checkpoint()
            .expect("an exact part gives an exact result")
            .clone()
    });
    // What the opening proved of the part is not proved again.
    let all = |work: OperationWork| work.used + work.uncharged;
    assert!(all(work) < all(plain), "{work:?} {plain:?}");
    assert_eq!(
        with.built().model.counts(with.built().result),
        without.built().model.counts(without.built().result)
    );
}

/// What cannot be built says why in terms of the shape.
#[test]
fn a_round_too_large_for_its_faces_refuses() {
    let part = part(SAMPLED);
    let (built, _) = part.build(&[json!({"id": "round", "op": "fillet", "body": "part",
        "radius": "25", "edges": edge(SAMPLED_FACES)})]);
    let Err(BuildError::Geometry { step, refusal }) = built else {
        panic!("a 25 mm round is wider than the part");
    };
    assert_eq!(step.as_str(), "round");
    assert_eq!(refusal.code, "fillet.radius-too-large");
}

/// A hollow or a lump far from the tool is part of what a cut must give. A
/// body that lost one is refused, whatever the hollow's face is: a whole ball
/// and a whole ring have no edge but their seams, and are read at points
/// inside them.
#[test]
fn a_hollow_lost_far_from_the_tool_is_refused() {
    let dec = &mut Decider::default();
    let bored = read(SAMPLED);
    let pocket = tool_solid(&cube(["7", "4", "3"], ["4", "5", "4"]));
    let plain = bored.boolean(&pocket, BooleanKind::Subtract, dec).unwrap();
    let ring = json!({"id": "tool", "op": "torus", "major": "2", "minor": "0.8",
        "pose": turned(UP, ["-6.5", "0", "3"])});
    for (name, tool, kind) in [
        (
            "a ball hollow",
            ball(["-6.5", "0", "3"], "1.5"),
            BooleanKind::Subtract,
        ),
        ("a ring hollow", ring, BooleanKind::Subtract),
        (
            "a second lump",
            ball(["30", "0", "3"], "1.5"),
            BooleanKind::Unite,
        ),
    ] {
        let with = bored.boolean(&tool_solid(&tool), kind, dec).unwrap();
        let right = with.boolean(&pocket, BooleanKind::Subtract, dec).unwrap();
        right
            .judged_against([&with, &pocket], BooleanKind::Subtract, dec)
            .unwrap_or_else(|refusal| panic!("{name}: {refusal:?}"));
        // The cut of the part that never had it is the cut that lost it.
        let refusal = plain
            .judged_against([&with, &pocket], BooleanKind::Subtract, dec)
            .expect_err(name);
        assert_eq!(refusal.code, "tolerant.gate", "{name}: {refusal:?}");
        // And the part with it is no cut of the part without.
        let refusal = right
            .judged_against([&bored, &pocket], BooleanKind::Subtract, dec)
            .expect_err(name);
        assert_eq!(refusal.code, "tolerant.gate", "{name}: {refusal:?}");
    }
}

/// A tube about the z axis from z = 0 to 8. Each outer rim is one circle and
/// each inner rim is cut into `arcs` equal arcs, and one corner stands 0.002 mm
/// off its faces.
fn tube(radii: [f64; 2], arcs: usize) -> Vec<u8> {
    tube_to(radii, arcs, None)
}

/// The tube of [`tube`], or with `ball` one that ends on a ball of that
/// radius about the origin: its far end is then a thin ring on the ball.
fn tube_to([outer, inner]: [f64; 2], arcs: usize, ball: Option<f64>) -> Vec<u8> {
    // How high the tube is at a distance from its axis.
    let high = |r: f64| ball.map_or(8.0, |ball| (ball * ball - r * r).sqrt());
    let mut file = step_file::File::default();
    let radius = |r: f64| format!("{r:?}");
    let circle = |file: &mut step_file::File, z: f64, r: f64| {
        file.on(
            "CIRCLE",
            [[0.0, 0.0, z], step_file::Z, step_file::X],
            &radius(r),
        )
    };
    // The outer wall: a rim at each end and the seam between them.
    let ends = [
        file.vertex([outer, 0.0, 0.0]),
        file.vertex([outer, 0.0, high(outer) + 0.002]),
    ];
    let rims = [0.0, high(outer)].map(|z| circle(&mut file, z, outer));
    let rims = [0, 1].map(|k| file.edge(ends[k], ends[k], rims[k]));
    let seam = file.segment(
        (ends[0], [outer, 0.0, 0.0]),
        (ends[1], [outer, 0.0, high(outer)]),
    );
    // The inner wall, its rims in arcs from the seam round.
    let at = |k: usize, z: f64| {
        let (sine, cosine) = (std::f64::consts::TAU * k as f64 / arcs as f64).sin_cos();
        [inner * cosine, inner * sine, z]
    };
    let corners = [0.0, high(inner)].map(|z| {
        (0..arcs)
            .map(|k| file.vertex(at(k, z)))
            .collect::<Vec<usize>>()
    });
    let inner_rims = [0.0, high(inner)].map(|z| {
        let end = usize::from(z > 0.0);
        (0..arcs)
            .map(|k| {
                let curve = circle(&mut file, z, inner);
                file.edge(corners[end][k], corners[end][(k + 1) % arcs], curve)
            })
            .collect::<Vec<usize>>()
    });
    let inner_seam = file.segment(
        (corners[0][0], at(0, 0.0)),
        (corners[1][0], at(0, high(inner))),
    );
    let wall = |file: &mut step_file::File, r: f64| {
        let frame = [[0.0; 3], step_file::Z, step_file::X];
        file.on("CYLINDRICAL_SURFACE", frame, &radius(r))
    };
    let forward = |edges: &[usize]| -> Vec<(usize, bool)> {
        edges.iter().map(|edge| (*edge, true)).collect()
    };
    let back = |edges: &[usize]| -> Vec<(usize, bool)> {
        edges.iter().rev().map(|edge| (*edge, false)).collect()
    };
    let mut faces = Vec::new();
    let surface = wall(&mut file, outer);
    let ring = vec![
        (rims[0], true),
        (seam, true),
        (rims[1], false),
        (seam, false),
    ];
    faces.push(file.face(surface, &[ring], true));
    let surface = wall(&mut file, inner);
    let mut ring = back(&inner_rims[0]);
    ring.push((inner_seam, true));
    ring.extend(forward(&inner_rims[1]));
    ring.push((inner_seam, false));
    faces.push(file.face(surface, &[ring], false));
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    let bounds = [vec![(rims[0], false)], forward(&inner_rims[0])];
    faces.push(file.face(base, &bounds, true));
    // The ball's own axis lies across the tube's, so that neither rim is one
    // of its circles of latitude.
    let top = match ball {
        Some(ball) => file.on(
            "SPHERICAL_SURFACE",
            [[0.0; 3], step_file::X, step_file::Y],
            &radius(ball),
        ),
        None => file.on("PLANE", [[0.0, 0.0, 8.0], step_file::Z, step_file::X], ""),
    };
    let bounds = [vec![(rims[1], true)], back(&inner_rims[1])];
    faces.push(file.face(top, &bounds, true));
    file.solid(&faces)
}

/// A step on the thin tube: its recipe steps, the box that the lines go
/// through, and the right body by a formula, positive inside by about the
/// distance to its boundary.
struct TubeStep {
    name: &'static str,
    steps: Vec<Value>,
    around: [[f64; 3]; 2],
    inside: Box<dyn Fn([f64; 3]) -> f64>,
}

/// Which way a file's loops run is read from the areas they go round, and the
/// area of a rim does not depend on how many arcs it is written in. A tube
/// with a wall a hundredth of its radius takes a cut, a join, a hole and a
/// mirror image whether its inner rim is one circle or several arcs.
#[test]
fn a_thin_tube_takes_every_step_however_its_rims_are_cut() {
    let step = StepId::new("part").unwrap();
    let mut wrong = Vec::new();
    for (radii, arcs) in [
        ([10.0, 9.9], 1),
        ([10.0, 9.9], 2),
        ([10.0, 9.9], 3),
        ([30.0, 29.5], 2),
        ([10.0, 9.0], 4),
    ] {
        let part = part(tube(radii, arcs).leak());
        let [outer, inner] = radii;
        let far = outer as i32;
        // A block through the wall where it crosses the y axis, a hole there
        // on the other side, and a mirror image beside the tube.
        let tool = block("tool", [-1, far - 1, 2], [2, 2, 3]);
        let low = [-1.0, outer - 1.0, 2.0];
        let cube = move |p: [f64; 3]| within(p, low, [low[0] + 2.0, low[1] + 2.0, low[2] + 3.0]);
        let shell = move |p: [f64; 3]| {
            let from_axis = p[0].hypot(p[1]);
            (outer - from_axis)
                .min(from_axis - inner)
                .min(p[2])
                .min(8.0 - p[2])
        };
        let around = [[-2.0, outer - 2.0, 1.0], [2.0, outer + 2.0, 6.0]];
        let below = [[-2.0, -outer - 2.0, 2.0], [2.0, 2.0 - outer, 6.0]];
        let hole = json!({"id": "drilled", "op": "hole", "target": "part", "diameter": "2",
            "depth": {"blind": "3"}, "tip": "flat",
            "at": [{"id": "h", "point": ["0", (-far - 1).to_string(), "4"],
                "direction": ["0", "1", "0"]}]});
        let drill = move |p: [f64; 3]| {
            (1.0 - p[0].hypot(p[2] - 4.0))
                .min(p[1] + outer + 1.0)
                .min(2.0 - outer - p[1])
        };
        let cases = [
            TubeStep {
                name: "cut",
                steps: vec![tool.clone(), boolean("cut", "subtract", "part", "tool")],
                around,
                inside: Box::new(move |p| shell(p).min(-cube(p))),
            },
            TubeStep {
                name: "join",
                steps: vec![tool, boolean("boss", "union", "part", "tool")],
                around,
                inside: Box::new(move |p| shell(p).max(cube(p))),
            },
            TubeStep {
                name: "hole",
                steps: vec![hole],
                around: below,
                inside: Box::new(move |p| shell(p).min(-drill(p))),
            },
        ];
        for TubeStep {
            name,
            steps,
            around,
            inside,
        } in cases
        {
            let name = format!("{name} of {outer} / {inner} in {arcs}");
            let (built, _) = part.build(&steps);
            let result = match built {
                Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
                other => {
                    wrong.push(format!("{name}: {other:?}"));
                    continue;
                }
            };
            let made = EditSolid::of_opened(
                result.opened().unwrap(),
                &step,
                None,
                &mut Decider::default(),
            )
            .unwrap();
            wrong.extend(wrong_place(&made, around, inside).map(|why| format!("{name}: {why}")));
        }
        let (built, _) = part.build(&[json!({"id": "pair", "op": "mirror", "body": "part",
            "keep_original": true,
            "plane": {"point": [(far + 5).to_string(), "0", "0"], "normal": ["1", "0", "0"]}})]);
        match built {
            Ok(EvaluationOutcome::Model(result))
                if result
                    .opened()
                    .is_some_and(|opened| opened.bodies().len() == 2) => {}
            other => wrong.push(format!("mirror of {outer} / {inner} in {arcs}: {other:?}")),
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A thin ring on a ball is on the left of its two rims in the ball's
/// parameters too, however the rims are cut. A file gives the rims there as
/// curves, and what they hold is summed from the curves themselves: over
/// chords a rim in two arcs holds more than the same rim in one, by more than
/// the ring does. The tube that ends on a ball is mirrored, with and without
/// the tube it is the image of, and both are where they belong.
#[test]
fn a_thin_ring_on_a_ball_is_mirrored_however_its_rims_are_cut() {
    let step = StepId::new("part").unwrap();
    let mut wrong = Vec::new();
    for (radii, arcs) in [
        ([10.0, 9.0], 2),
        ([10.0, 9.9], 1),
        ([10.0, 9.9], 2),
        ([10.0, 9.9], 3),
        ([10.0, 9.9], 4),
        ([10.0, 9.99], 2),
        ([5.0, 4.95], 2),
    ] {
        let part = part(tube_to(radii, arcs, Some(15.0)).leak());
        let [outer, inner] = radii;
        let shell = move |p: [f64; 3]| {
            let from_axis = p[0].hypot(p[1]);
            let from_centre = from_axis.hypot(p[2]);
            (outer - from_axis)
                .min(from_axis - inner)
                .min(p[2])
                .min(15.0 - from_centre)
        };
        for keep in [true, false] {
            let name = format!("{outer} / {inner} in {arcs}, original kept {keep}");
            let (built, _) = part.build(&[json!({"id": "pair", "op": "mirror", "body": "part",
                "keep_original": keep,
                "plane": {"point": ["40", "0", "0"], "normal": ["1", "0", "0"]}})]);
            let result = match built {
                Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
                other => {
                    wrong.push(format!("{name}: {:?}", other.map(|_| "not tolerant")));
                    continue;
                }
            };
            if result.opened().unwrap().bodies().len() != 1 + usize::from(keep) {
                wrong.push(format!(
                    "{name}: {} bodies",
                    result.opened().unwrap().bodies().len()
                ));
            }
            let made = EditSolid::of_opened(
                result.opened().unwrap(),
                &step,
                None,
                &mut Decider::default(),
            )
            .unwrap();
            // Round the far ends of the tube and of its image, where the
            // thin rings are.
            for (which, centre) in [("image", 80.0), ("original", 0.0)] {
                if which == "original" && !keep {
                    continue;
                }
                let around = [
                    [centre - outer - 1.0, -outer - 1.0, 9.0],
                    [centre + outer + 1.0, outer + 1.0, 15.0],
                ];
                let why = wrong_place(&made, around, |p| {
                    let image = shell([80.0 - p[0], p[1], p[2]]);
                    if keep { image.max(shell(p)) } else { image }
                });
                wrong.extend(why.map(|why| format!("{name}, {which}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// Where a body has no wall thickness is read on the body a round leaves,
/// not copied from the one before: a contact on a wall that the round takes
/// away is gone, and a strip that comes to lie against a bore is one.
#[test]
fn a_round_says_where_its_body_touches_itself() {
    let dec = &mut Decider::default();
    let step = StepId::new("strip").unwrap();
    let square = |[a, b]: [[f64; 2]; 2]| [a, [b[0], a[1]], b, [a[0], b[1]]];
    let plate = read(&prism(&square([[0.0, 0.0], [40.0, 40.0]]), [0.0, 30.0]));
    // The upright edge at the corner between the walls y = 0 and x = 0.
    let corner = edges_of(&plate, 3, &[0]);
    let round = Blend::Round(5.0);
    // A bore that touches the wall x = 0, where the round takes the wall away.
    let bore = rod_at("1", "40", STILL, [1.0, 2.5, -5.0]);
    let bored = plate.boolean(&bore, BooleanKind::Subtract, dec).unwrap();
    assert!(!bored.touches().is_empty());
    let made = bored.blend(&corner, round, false, &step, dec).unwrap();
    assert!(made.touches().is_empty(), "{:?}", made.touches());
    // A bore clear of both walls that the strip is tangent to: 4 mm from the
    // strip's axis at (5, 5), and 1 mm across.
    let at = 5.0 - 4.0 * 0.5f64.sqrt();
    let bore = rod_at("1", "40", STILL, [at, at, -5.0]);
    let bored = plate.boolean(&bore, BooleanKind::Subtract, dec).unwrap();
    assert!(bored.touches().is_empty(), "{:?}", bored.touches());
    let made = bored.blend(&corner, round, false, &step, dec).unwrap();
    let line = 5.0 - 5.0 * 0.5f64.sqrt();
    let on_line = |p: &[f64; 3]| (p[0] - line).hypot(p[1] - line) < 1e-3;
    assert!(made.touches().iter().any(on_line), "{:?}", made.touches());
}

/// An import that no step changed is its file as it opened, whatever kind
/// its bodies are: every body and every face of the file has its entry, as every
/// edge has of a body that is not exact, and a face that the opening joined from
/// several of the file's has one for each of them.
#[test]
fn an_unchanged_import_keeps_its_bodies_and_names() {
    for (which, bytes, edges) in [("numerical", NUMERICAL, 15), ("sampled", SAMPLED, 16)] {
        let result = part(bytes).tolerant(which, &[]);
        assert_eq!(result.opened().unwrap().bodies().len(), 1, "{which}");
        let solid = result
            .opened()
            .unwrap()
            .solid(0, &mut Decider::default())
            .unwrap();
        let counts = solid.model.counts(solid.body);
        assert_eq!(
            (counts.lumps, counts.shells, counts.faces),
            (1, 1, 7),
            "{which}"
        );
        assert_eq!(solid.edges.len(), edges, "{which}");
        assert_eq!(result.face_origins().len(), 7, "{which}");
    }
    // A ball on a block is written in parts, which open as one face.
    let dec = &mut Decider::default();
    let block = tool_solid(&cube(["0", "0", "0"], ["20", "20", "10"]));
    let boss = tool_solid(&ball(["10", "0", "11"], "2"));
    let file = block
        .boolean(&boss, BooleanKind::Unite, dec)
        .unwrap()
        .publish(dec)
        .unwrap();
    let written = std::str::from_utf8(&file.bytes)
        .unwrap()
        .matches("=ADVANCED_FACE(")
        .count();
    let result = part(file.bytes.leak()).tolerant("ball", &[]);
    assert_eq!(result.face_origins().len(), written);
}

/// A cone that its file hangs from a loop of one vertex at its tip goes up to the tip
/// in the IGES written from it.
#[test]
fn a_cone_keeps_its_tip_in_iges() {
    use catallax_import::tolerant::edit::{IgesAppearance, write_iges};
    let mut file = step_file::File::default();
    let rim = file.rim(0.0, 2.0);
    // From its tip 3 mm up, opening downwards to a radius of 2 mm.
    let tip = [0.0, 0.0, 3.0];
    let cone = file.on(
        "CONICAL_SURFACE",
        [tip, step_file::DOWN, step_file::X],
        &format!("0.,{:?}", (2.0f64 / 3.0).atan()),
    );
    let wall = file.face_closed(cone, &[vec![(rim, true)]], Some(tip), true);
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    let floor = file.face(base, &[vec![(rim, false)]], true);
    let part = part(file.solid(&[wall, floor]).leak());
    let mut out = Vec::new();
    let report = write_iges(
        &part.opened,
        &IgesAppearance::default(),
        &mut Decider::default(),
        &mut out,
    )
    .unwrap();
    assert_eq!((report.solids, report.faces), (1, 2));
    let step = catallax_import::iges_solids_as_step(&out).unwrap();
    let back = open_step(
        &step,
        &catallax_import::sha256_hex(&step),
        &StepId::new("part").unwrap(),
        Default::default(),
        &mut Decider::default(),
    );
    let (back, dec) = (back.unwrap(), &mut Decider::default());
    let (weight, _) = catallax_import::tolerant::edit::weigh_opened(&back, 0, 1e-9, dec).unwrap();
    // A third of its base by its height.
    let volume = 4.0 * std::f64::consts::PI;
    assert!((weight.volume.value - volume).abs() < 1e-4, "{weight:?}");
}

/// The split-rim block with one of its edges written in unequal pieces: the
/// top edge at x = 10 as 4.8 and 11.2 mm of one line, or the bore's upper rim
/// as arcs of 100, 50 and 210 degrees of one circle. Without `loose` the corner
/// is on its faces and the part opens exact.
fn in_pieces(rim: bool, loose: bool) -> &'static [u8] {
    let mut text = String::from_utf8(SAMPLED.to_vec()).unwrap();
    let mut swap = |old: &str, new: &str| {
        assert!(text.contains(old), "{old}");
        text = text.replace(old, new);
    };
    if !loose {
        swap("(-10.,-8.,6.003)", "(-10.,-8.,6.)");
    }
    let more = if rim {
        let at = |degrees: f64| {
            let (sine, cosine) = degrees.to_radians().sin_cos();
            format!("({:?},{:?},6.)", 3.0 * cosine, 3.0 * sine)
        };
        swap(
            "#134=EDGE_LOOP('',(#132,#133));",
            "#134=EDGE_LOOP('',(#311,#312,#313));",
        );
        swap(
            "#195=EDGE_LOOP('',(#190,#191,#192,#193,#194));",
            "#195=EDGE_LOOP('',(#190,#191,#314,#315,#316,#194));",
        );
        format!(
            "#301=CARTESIAN_POINT('',{});\n#302=VERTEX_POINT('',#301);\n\
             #303=CARTESIAN_POINT('',{});\n#304=VERTEX_POINT('',#303);\n\
             #305=EDGE_CURVE('',#80,#302,#93,.T.);\n#306=EDGE_CURVE('',#302,#304,#93,.T.);\n\
             #307=EDGE_CURVE('',#304,#80,#93,.T.);\n\
             #311=ORIENTED_EDGE('',*,*,#307,.F.);\n#312=ORIENTED_EDGE('',*,*,#306,.F.);\n\
             #313=ORIENTED_EDGE('',*,*,#305,.F.);\n#314=ORIENTED_EDGE('',*,*,#305,.T.);\n\
             #315=ORIENTED_EDGE('',*,*,#306,.T.);\n#316=ORIENTED_EDGE('',*,*,#307,.T.);\n",
            at(100.0),
            at(150.0)
        )
    } else {
        swap(
            "#130=EDGE_LOOP('',(#126,#127,#128,#129));",
            "#130=EDGE_LOOP('',(#126,#305,#306,#128,#129));",
        );
        swap(
            "#158=EDGE_LOOP('',(#154,#155,#156,#157));",
            "#158=EDGE_LOOP('',(#154,#155,#307,#308,#157));",
        );
        "#301=CARTESIAN_POINT('',(10.,-3.2,6.));\n#302=VERTEX_POINT('',#301);\n\
         #303=EDGE_CURVE('',#12,#302,#45,.T.);\n#304=EDGE_CURVE('',#302,#14,#45,.T.);\n\
         #305=ORIENTED_EDGE('',*,*,#303,.T.);\n#306=ORIENTED_EDGE('',*,*,#304,.T.);\n\
         #307=ORIENTED_EDGE('',*,*,#304,.F.);\n#308=ORIENTED_EDGE('',*,*,#303,.F.);\n"
            .to_string()
    };
    swap(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{more}ENDSEC;\nEND-ISO-10303-21;"),
    );
    text.into_bytes().leak()
}

/// The bored block with the edge of [`in_pieces`] rounded or bevelled: positive
/// inside, by about the distance to the boundary.
fn block_blended(rim: bool, blend: Blend, p: [f64; 3]) -> f64 {
    let [x, y, z] = p;
    let bored = within(p, [-10.0, -8.0, 0.0], [10.0, 8.0, 6.0]).min(x.hypot(y) - 3.0);
    // How far in from the edge's two faces: from the wall, and from the top.
    let [in_wall, below] = if rim {
        [x.hypot(y) - 3.0, 6.0 - z]
    } else {
        [10.0 - x, 6.0 - z]
    };
    let strip = match blend {
        Blend::Bevel([a, b]) => (in_wall / a + below / b - 1.0) * a.min(b) * 0.5f64.sqrt(),
        Blend::Round(r) if in_wall < r && below < r => r - (r - in_wall).hypot(r - below),
        Blend::Round(_) => f64::MAX,
        Blend::Curvature { .. } => unreachable!("only rounds and bevels are asked"),
    };
    bored.min(strip)
}

/// An edge that its file writes in pieces is one edge to round or bevel. Every
/// piece of it goes, whichever piece the others are joined to, on a part that
/// is loose and on one that opens exact and whose exact builder refuses.
#[test]
fn an_edge_in_pieces_is_rounded_whole() {
    let step = StepId::new("part").unwrap();
    let mut wrong = Vec::new();
    for (rim, loose) in [(false, true), (true, true), (false, false), (true, false)] {
        let part = part(in_pieces(rim, loose));
        let (faces, size, around) = if rim {
            (["#136", "#197"], 0.5, [[-4.5, -4.5, 4.5], [4.5, 4.5, 6.5]])
        } else {
            (["#136", "#160"], 1.0, [[8.0, -9.0, 4.0], [10.5, 9.0, 6.5]])
        };
        for (op, key, blend) in [
            ("chamfer", "distance", Blend::Bevel([size, size])),
            ("fillet", "radius", Blend::Round(size)),
        ] {
            let name = format!("{op}, rim {rim}, loose {loose}");
            let mut strip = json!({"id": "strip", "op": op, "body": "part", "edges": edge(faces)});
            strip[key] = json!(size.to_string());
            let result = part.tolerant(&name, &[strip]);
            let made = EditSolid::of_opened(
                result.opened().unwrap(),
                &step,
                None,
                &mut Decider::default(),
            )
            .unwrap();
            let why = wrong_place(&made, around, |p| block_blended(rim, blend, p));
            wrong.extend(why.map(|why| format!("{name}: {why}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A body handed back with a chosen edge still on it is no round and no bevel
/// of that edge, although nothing of it changed outside the edge's wedge.
#[test]
fn a_round_that_leaves_its_edge_is_refused() {
    let dec = &mut Decider::default();
    for rim in [false, true] {
        let body = read(in_pieces(rim, true));
        // The faces in the file's order: the top, the wall at x = 10, the bore.
        let edges = edges_of(&body, 1, &[if rim { 6 } else { 3 }]);
        for blend in [Blend::Round(0.5), Blend::Bevel([0.5, 0.5])] {
            let refusal = body
                .blended_within(&edges, blend, false, &body, dec)
                .unwrap_err();
            assert_eq!(refusal.code, "tolerant.check", "{blend:?}");
            assert!(
                refusal.detail.contains("leaves its chosen edge"),
                "{refusal:?}"
            );
        }
        // The other edge of the top rounded is not this one rounded.
        let other = edges_of(&body, 1, &[if rim { 3 } else { 6 }]);
        let made = body
            .blend(
                &other,
                Blend::Round(0.5),
                false,
                &StepId::new("strip").unwrap(),
                dec,
            )
            .unwrap();
        let refusal = body
            .blended_within(&edges, Blend::Round(0.5), false, &made, dec)
            .unwrap_err();
        assert_eq!(refusal.code, "tolerant.check");
    }
}

/// Two references that give one edge its two distances the other way round ask
/// for two bevels. Whichever comes first, none is built, on a loose part and
/// on one that opens exact.
#[test]
fn two_distances_the_other_way_round_refuse_in_either_order() {
    let key = |name: &str| json!({"step": "part", "role": {"imported": {"key": name}}});
    let [top, front] = SAMPLED_FACES.map(key);
    for loose in [true, false] {
        let text = String::from_utf8(SAMPLED.to_vec()).unwrap();
        let text = if loose {
            text
        } else {
            text.replace("(-10.,-8.,6.003)", "(-10.,-8.,6.)")
        };
        let part = part(text.into_bytes().leak());
        for [first, second] in [[&top, &front], [&front, &top]] {
            let edges = json!([{"between": [first, second]}, {"between": [second, first]}]);
            let (built, _) = part.build(&[json!({"id": "bevel", "op": "chamfer", "body": "part",
                "distance": "1", "other_distance": "2", "edges": edges})]);
            let Err(BuildError::Geometry { refusal, .. }) = built else {
                panic!("one edge took two bevels, loose {loose}");
            };
            assert_eq!(refusal.code, "chamfer.conflicting-distances", "{refusal:?}");
        }
    }
}

/// The bored block with the top rim of its bore written as arcs that start at
/// the given angles in degrees, the first at 0. With `own`, each arc is on a
/// circle of its own, whose reference direction is at the arc's start.
fn rim_in_arcs(starts: &[f64], own: bool, loose: bool) -> &'static [u8] {
    assert!(starts[0].abs() <= 0.0);
    let mut text = String::from_utf8(SAMPLED.to_vec()).unwrap();
    let mut swap = |old: &str, new: &str| {
        assert!(text.contains(old), "{old}");
        text = text.replace(old, new);
    };
    if !loose {
        swap("(-10.,-8.,6.003)", "(-10.,-8.,6.)");
    }
    let mut more = String::new();
    let mut last = 300;
    let mut add = |entity: String| {
        last += 1;
        more += &format!("#{last}={entity};\n");
        last
    };
    let mut corners = vec![80];
    for degrees in &starts[1..] {
        let (sine, cosine) = degrees.to_radians().sin_cos();
        let point = add(format!(
            "CARTESIAN_POINT('',({:?},{:?},6.))",
            3.0 * cosine,
            3.0 * sine
        ));
        corners.push(add(format!("VERTEX_POINT('',#{point})")));
    }
    let mut edges = Vec::new();
    for (k, degrees) in starts.iter().enumerate() {
        let circle = if own {
            let (sine, cosine) = degrees.to_radians().sin_cos();
            let way = add(format!("DIRECTION('',({cosine:?},{sine:?},0.))"));
            let frame = add(format!("AXIS2_PLACEMENT_3D('',#89,#90,#{way})"));
            add(format!("CIRCLE('',#{frame},3.)"))
        } else {
            93
        };
        let (from, to) = (corners[k], corners[(k + 1) % starts.len()]);
        edges.push(add(format!("EDGE_CURVE('',#{from},#{to},#{circle},.T.)")));
    }
    // The top goes round its hole against the arcs, and the bore with them.
    let against: Vec<String> = edges
        .iter()
        .rev()
        .map(|edge| format!("#{}", add(format!("ORIENTED_EDGE('',*,*,#{edge},.F.)"))))
        .collect();
    let with: Vec<String> = edges
        .iter()
        .map(|edge| format!("#{}", add(format!("ORIENTED_EDGE('',*,*,#{edge},.T.)"))))
        .collect();
    swap(
        "#134=EDGE_LOOP('',(#132,#133));",
        &format!("#134=EDGE_LOOP('',({}));", against.join(",")),
    );
    swap(
        "#195=EDGE_LOOP('',(#190,#191,#192,#193,#194));",
        &format!("#195=EDGE_LOOP('',(#190,#191,{},#194));", with.join(",")),
    );
    swap(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{more}ENDSEC;\nEND-ISO-10303-21;"),
    );
    text.into_bytes().leak()
}

/// An edge that is not named takes its two distances the way the named edge
/// has them that it goes on from. Named edges on either side of it that have
/// them the other way round ask for two bevels of one run. None is built,
/// whichever reference is read first, however the rim is cut into arcs and
/// whether each arc has a circle of its own. References that agree give the
/// one bevel all the way round.
#[test]
fn a_run_between_two_references_has_one_bevel_or_none() {
    let step = StepId::new("part").unwrap();
    let key = |name: &str| json!({"step": "part", "role": {"imported": {"key": name}}});
    let [top, bore] = ["#136", "#197"].map(key);
    let near = |degrees: f64| {
        let (sine, cosine) = degrees.to_radians().sin_cos();
        json!([(3.0 * cosine).to_string(), (3.0 * sine).to_string(), "6"])
    };
    let bevel = |edges: Value| {
        json!({"id": "bevel", "op": "chamfer", "body": "part",
            "distance": "1", "other_distance": "0.3", "edges": edges})
    };
    let mut wrong = Vec::new();
    for (starts, own) in [
        (&[0.0, 100.0, 200.0][..], true),
        (&[0.0, 100.0, 200.0][..], false),
        (&[0.0, 72.0, 144.0, 216.0, 288.0][..], false),
    ] {
        for loose in [true, false] {
            let name = format!("{} arcs, own circles {own}, loose {loose}", starts.len());
            let part = part(rim_in_arcs(starts, own, loose));
            // The top first at 50 degrees, and the bore first at 260.
            let one = json!({"between": [top, bore], "near": near(50.0)});
            let other = json!({"between": [bore, top], "near": near(260.0)});
            for (order, edges) in [("ab", [&one, &other]), ("ba", [&other, &one])] {
                match part.build(&[bevel(json!(edges))]).0 {
                    Err(BuildError::Geometry { refusal, .. })
                        if refusal.code == "chamfer.conflicting-distances" => {}
                    built => wrong.push(format!("{name}, {order}: {:?}", built.map(|_| "built"))),
                }
            }
            // One reference, or two that agree, in either order: the face
            // named first is set back by 1 and the other by 0.3 all the way
            // round, whichever of the two that is.
            let same = json!({"between": [top, bore], "near": near(260.0)});
            for (order, edges, sizes) in [
                ("a", vec![&one], [1.0, 0.3]),
                ("ac", vec![&one, &same], [1.0, 0.3]),
                ("ca", vec![&same, &one], [1.0, 0.3]),
                ("b", vec![&other], [0.3, 1.0]),
            ] {
                let result = match part.build(&[bevel(json!(edges))]).0 {
                    Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
                    other => {
                        wrong.push(format!(
                            "{name}, {order}: {:?}",
                            other.map(|_| "not tolerant")
                        ));
                        continue;
                    }
                };
                let made = EditSolid::of_opened(
                    result.opened().unwrap(),
                    &step,
                    None,
                    &mut Decider::default(),
                )
                .unwrap();
                // From the top to the bore: how far in from the wall, and
                // how far below the top.
                let around = [[-4.5, -4.5, 4.5], [4.5, 4.5, 6.5]];
                let why = wrong_place(&made, around, |p| {
                    block_blended(true, Blend::Bevel(sizes), p)
                });
                wrong.extend(why.map(|why| format!("{name}, {order}: {why}")));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A block of 20 by 8 with round ends, 10 high: its faces are the top, the
/// base, the walls at y = -4 and y = 4, and the round ends at x = 6 and -6.
fn stadium() -> Vec<u8> {
    let mut file = step_file::File::default();
    // The corners of the base and the top, round from (-6, -4).
    let places = [[-6.0, -4.0], [6.0, -4.0], [6.0, 4.0], [-6.0, 4.0]];
    let corners = [0.0, 10.0].map(|z| places.map(|[x, y]| file.vertex([x, y, z])));
    // The rim of each: a line, the end at x = 6, a line back, the other end.
    let rims = [0.0, 10.0].map(|z| {
        let level = usize::from(z > 0.0);
        let at = |k: usize| (corners[level][k], [places[k][0], places[k][1], z]);
        let arc = |file: &mut step_file::File, x: f64, from: usize, to: usize| {
            let circle = file.on("CIRCLE", [[x, 0.0, z], step_file::Z, step_file::X], "4.0");
            file.edge(corners[level][from], corners[level][to], circle)
        };
        [
            file.segment(at(0), at(1)),
            arc(&mut file, 6.0, 1, 2),
            file.segment(at(2), at(3)),
            arc(&mut file, -6.0, 3, 0),
        ]
    });
    let up: Vec<usize> = (0..4)
        .map(|k| {
            let [x, y] = places[k];
            file.segment((corners[0][k], [x, y, 0.0]), (corners[1][k], [x, y, 10.0]))
        })
        .collect();
    let round =
        |rim: &[usize; 4]| -> Vec<(usize, bool)> { rim.iter().map(|e| (*e, true)).collect() };
    let back = |rim: &[usize; 4]| -> Vec<(usize, bool)> {
        rim.iter().rev().map(|e| (*e, false)).collect()
    };
    // A wall over the kth edge of the rims, seen from outside.
    let wall = |k: usize| {
        vec![
            (rims[0][k], true),
            (up[(k + 1) % 4], true),
            (rims[1][k], false),
            (up[k], false),
        ]
    };
    let mut faces = Vec::new();
    let top = file.on("PLANE", [[0.0, 0.0, 10.0], step_file::Z, step_file::X], "");
    faces.push(file.face(top, &[round(&rims[1])], true));
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    faces.push(file.face(base, &[back(&rims[0])], true));
    let front = file.on(
        "PLANE",
        [[0.0, -4.0, 0.0], [0.0, -1.0, 0.0], step_file::X],
        "",
    );
    faces.push(file.face(front, &[wall(0)], true));
    let rear = file.on("PLANE", [[0.0, 4.0, 0.0], step_file::Y, step_file::X], "");
    faces.push(file.face(rear, &[wall(2)], true));
    for (x, k) in [(6.0, 1), (-6.0, 3)] {
        let frame = [[x, 0.0, 0.0], step_file::Z, step_file::X];
        let end = file.on("CYLINDRICAL_SURFACE", frame, "4.0");
        faces.push(file.face(end, &[wall(k)], true));
    }
    file.solid(&faces)
}

/// A bevel of two distances goes all the way round a rim of lines and arcs,
/// whichever of the edge's two faces the reference names first: the first
/// named is set back by the first distance.
#[test]
fn a_bevel_of_two_distances_goes_round_a_rim_either_way_round() {
    let dec = &mut Decider::default();
    let step = StepId::new("strip").unwrap();
    let body = read(&stadium());
    let mut wrong = Vec::new();
    // The top is face 0 and the wall at y = -4 face 2.
    for (name, [first, other], [on_top, on_wall]) in [
        ("the top first", [0, 2], [1.0, 2.0]),
        ("the wall first", [2, 0], [2.0, 1.0]),
    ] {
        let edges = edges_of(&body, first, &[other]);
        let made = match body.blend(&edges, Blend::Bevel([1.0, 2.0]), true, &step, dec) {
            Ok(made) => made,
            Err(refusal) => {
                wrong.push(format!("{name}: {refusal:?}"));
                continue;
            }
        };
        let why = wrong_place(&made, [[-11.0, -5.0, 6.0], [11.0, 5.0, 11.0]], |p| {
            let [x, y, z] = p;
            // How far in from the wall, and how far below the top.
            let in_wall = 4.0 - (x.abs() - 6.0).max(0.0).hypot(y);
            let below = 10.0 - z;
            let strip = (in_wall / on_top + below / on_wall - 1.0) * 0.5f64.sqrt();
            in_wall.min(below).min(z).min(strip)
        });
        wrong.extend(why.map(|why| format!("{name}: {why}")));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// An exact body is handed to a step with every edge it has, also an edge
/// that is no line or conic but the meeting of two of its surfaces: where two
/// rods cross, and where a rod goes through a ball off its middle or through
/// its side. Such an edge has a direction of its own, from its two surfaces,
/// and the curve found for it may run either way; and it may go all the way
/// round with no vertex on it, in a body that has no vertex at all. The body
/// that the step reads is the exact one along lines, whichever of the two
/// bodies is the tool.
#[test]
fn an_exact_body_with_edges_where_surfaces_meet_is_read_as_it_is() {
    let rod_z = |p: [f64; 3], [cx, cy]: [f64; 2], r: f64| {
        (r - (p[0] - cx).hypot(p[1] - cy)).min(10.0 - p[2].abs())
    };
    let rod_y = |p: [f64; 3], [cx, cz]: [f64; 2], r: f64| {
        (r - (p[0] - cx).hypot(p[2] - cz)).min(10.0 - p[1].abs())
    };
    let upright = |id: &str, radius: &str, at: [&str; 3]| {
        json!({"id": id, "op": "cylinder", "radius": radius, "height": "20",
            "pose": turned(UP, at)})
    };
    // A quarter turn about x lays a rod along y, from its place back.
    let laid = |id: &str, radius: &str, at: [&str; 3]| {
        json!({"id": id, "op": "cylinder", "radius": radius, "height": "20",
            "pose": turned([1, 1, 0, 0], at)})
    };
    type Inside = Box<dyn Fn([f64; 3]) -> f64>;
    let cases: Vec<(&str, Value, Value, Inside, Inside)> = vec![
        (
            "two rods",
            upright("a", "3", ["0", "0", "-10"]),
            laid("b", "2", ["0.5", "10", "1"]),
            Box::new(move |p| rod_z(p, [0.0, 0.0], 3.0)),
            Box::new(move |p| rod_y(p, [0.5, 1.0], 2.0)),
        ),
        (
            "a rod through a ball",
            json!({"id": "a", "op": "sphere", "radius": "5", "pose": turned(UP, ["0", "0", "0"])}),
            upright("b", "2", ["1.5", "0", "-10"]),
            Box::new(|p| 5.0 - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()),
            Box::new(move |p| rod_z(p, [1.5, 0.0], 2.0)),
        ),
        (
            "a rod through the side of a ball",
            json!({"id": "a", "op": "sphere", "radius": "5", "pose": turned(UP, ["0", "0", "0"])}),
            upright("b", "2", ["3.5", "0", "-10"]),
            Box::new(|p| 5.0 - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()),
            Box::new(move |p| rod_z(p, [3.5, 0.0], 2.0)),
        ),
        (
            "a ball on a rod",
            upright("a", "2", ["1.5", "0", "-10"]),
            json!({"id": "b", "op": "sphere", "radius": "5", "pose": turned(UP, ["0", "0", "0"])}),
            Box::new(move |p| rod_z(p, [1.5, 0.0], 2.0)),
            Box::new(|p| 5.0 - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()),
        ),
        (
            "a rod across a rod",
            laid("a", "2", ["0.5", "10", "1"]),
            upright("b", "3", ["0", "0", "-10"]),
            Box::new(move |p| rod_y(p, [0.5, 1.0], 2.0)),
            Box::new(move |p| rod_z(p, [0.0, 0.0], 3.0)),
        ),
    ];
    let mut wrong = Vec::new();
    for (name, a, b, in_a, in_b) in &cases {
        for kind in ["union", "subtract"] {
            let name = format!("{name}, {kind}");
            let recipe = json!({"format": catallax_recipe::FORMAT, "name": "made",
                "steps": [a, b, boolean("made", kind, "a", "b")], "result": "made"});
            let recipe = Recipe::parse(&recipe.to_string()).unwrap();
            let dec = &mut Decider::default();
            let built = match catallax_features::evaluate(&recipe, dec) {
                Ok(built) => built,
                Err(error) => {
                    wrong.push(format!("{name}: no exact body: {error:?}"));
                    continue;
                }
            };
            let read = match EditSolid::of_model(&built.model, built.result, dec) {
                Ok(read) => read,
                Err(refusal) => {
                    wrong.push(format!("{name}: {refusal:?}"));
                    continue;
                }
            };
            let why = wrong_place(&read, [[-6.0, -11.0, -11.0], [6.0, 11.0, 11.0]], |p| {
                if kind == "union" {
                    in_a(p).max(in_b(p))
                } else {
                    in_a(p).min(-in_b(p))
                }
            });
            wrong.extend(why.map(|why| format!("{name}: {why}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A number of a recipe, as short as it is.
fn num(x: f64) -> String {
    let text = format!("{x:.6}");
    let text = text.trim_end_matches('0').trim_end_matches('.');
    if text == "-0" {
        "0".into()
    } else {
        text.into()
    }
}

fn place(at: [f64; 3]) -> [String; 3] {
    at.map(num)
}

/// A rod along z, up from a place.
fn zrod(id: &str, radius: f64, at: [f64; 3], long: f64) -> Value {
    json!({"id": id, "op": "cylinder", "radius": num(radius), "height": num(long),
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": place(at)}})
}

/// A rod along y, back from a place: a quarter turn about x.
fn yrod(id: &str, radius: f64, at: [f64; 3], long: f64) -> Value {
    json!({"id": id, "op": "cylinder", "radius": num(radius), "height": num(long),
        "pose": {"rotation": ["1", "1", "0", "0"], "translation": place(at)}})
}

fn slab(id: &str, at: [f64; 3], size: [f64; 3]) -> Value {
    json!({"id": id, "op": "block", "size": place(size),
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": place(at)}})
}

fn round_ball(id: &str, radius: f64) -> Value {
    json!({"id": id, "op": "sphere", "radius": num(radius),
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}})
}

/// An exact body of a recipe as a step reads it, held against a formula
/// along lines through a box. "Ok(false)" where the exact steps build no
/// body, and the reason where the body read is not the one built.
fn handed_over(
    steps: Vec<Value>,
    around: [[f64; 3]; 2],
    inside: impl Fn([f64; 3]) -> f64,
) -> Result<bool, String> {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": catallax_recipe::FORMAT, "name": "made",
        "steps": steps, "result": result});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let Ok(built) = catallax_features::evaluate(&recipe, dec) else {
        return Ok(false);
    };
    let read =
        EditSolid::of_model(&built.model, built.result, dec).map_err(|why| format!("{why:?}"))?;
    match wrong_place(&read, around, inside) {
        Some(why) => Err(why),
        None => Ok(true),
    }
}

/// An edge between two vertices is the arc of its curve that it is, and no
/// other arc that passes the same two points. The common part of two rods
/// meets along a loop; a block takes the top of it away, and what is left of
/// the loop is one edge from one vertex round the long way to the other. It
/// is read by following it from its start to its end, so nothing about the
/// rest of the body decides which arc is taken: not the length of a rod
/// whose ends the loop never reaches, nor the size of the part, nor which
/// rod is named first.
#[test]
fn an_edge_between_two_vertices_is_the_arc_it_is() {
    let mut wrong = Vec::new();
    let mut read = 0;
    for scale in [1.0, 0.1] {
        for half in [31.0, 33.0, 35.0, 40.0] {
            for cut in [25.0, 26.0, 26.3] {
                for swap in [false, true] {
                    let s = |x: f64| x * scale;
                    let a = zrod("a", s(50.0), [0.0, 0.0, s(-40.0)], s(80.0));
                    let b = yrod("b", s(40.0), [s(80.0), s(half), 0.0], s(2.0 * half));
                    let [first, second] = if swap { ["b", "a"] } else { ["a", "b"] };
                    let steps = vec![
                        a,
                        b,
                        boolean("i", "intersect", first, second),
                        slab("k", [0.0, s(-60.0), s(cut)], [s(120.0), s(120.0), s(100.0)]),
                        boolean("made", "subtract", "i", "k"),
                    ];
                    let around = [[s(35.0), s(-32.0), s(-28.0)], [s(52.0), s(32.0), s(28.0)]];
                    let name = format!("size {scale}, rod to {half}, cut at {cut}, swapped {swap}");
                    match handed_over(steps, around, |p| {
                        let a = (s(50.0) - p[0].hypot(p[1])).min(s(40.0) - p[2].abs());
                        let b = (s(40.0) - (p[0] - s(80.0)).hypot(p[2])).min(s(half) - p[1].abs());
                        a.min(b).min(s(cut) - p[2])
                    }) {
                        Ok(true) => read += 1,
                        Ok(false) => wrong.push(format!("{name}: no exact body")),
                        Err(why) => wrong.push(format!("{name}: {why}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{read} read, {wrong:#?}");
}

/// An edge may leave a corner and come back to it. A rod that touches a ball
/// from inside meets it along a figure of eight, and each of its two lobes
/// is one edge from the crossing point back to the crossing point. At that
/// point the two surfaces have one normal and the curve has no one direction,
/// so the lobe is followed from a point of its own, both ways to the corner.
#[test]
fn an_edge_from_a_corner_back_to_itself_is_read() {
    let mut wrong = Vec::new();
    let mut read = 0;
    for scale in [1.0, 0.1, 4.0] {
        for (centre, radius) in [(3.0, 2.0), (2.5, 2.5), (4.0, 1.0)] {
            for kind in ["union", "intersect"] {
                for swap in [false, true] {
                    let s = |x: f64| x * scale;
                    let ball = round_ball("a", s(5.0));
                    let rod = zrod("b", s(radius), [s(centre), 0.0, s(-10.0)], s(20.0));
                    let [first, second] = if swap { ["b", "a"] } else { ["a", "b"] };
                    let steps = vec![ball, rod, boolean("made", kind, first, second)];
                    let around = [[s(-6.0), s(-6.0), s(-11.0)], [s(6.0), s(6.0), s(11.0)]];
                    let name = format!(
                        "size {scale}, rod of {radius} at {centre}, {kind}, swapped {swap}"
                    );
                    match handed_over(steps, around, |p| {
                        let ball = s(5.0) - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                        let rod =
                            (s(radius) - (p[0] - s(centre)).hypot(p[1])).min(s(10.0) - p[2].abs());
                        if kind == "union" {
                            ball.max(rod)
                        } else {
                            ball.min(rod)
                        }
                    }) {
                        Ok(true) => read += 1,
                        Ok(false) => wrong.push(format!("{name}: no exact body")),
                        Err(why) => wrong.push(format!("{name}: {why}")),
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{read} read, {wrong:#?}");
}

/// Whether an exact body is read does not depend on how large it is. The
/// common part of two rods has no vertex, no ball and no ring, only the loop
/// the two walls meet along; it is the same body at every size, and is read
/// at every size.
#[test]
fn an_exact_body_is_read_at_any_size() {
    let mut wrong = Vec::new();
    for scale in [0.1, 0.5, 1.0, 1.5, 2.0, 4.0, 40.0] {
        for swap in [false, true] {
            let s = |x: f64| x * scale;
            let a = zrod("a", s(50.0), [0.0, 0.0, s(-40.0)], s(80.0));
            let b = yrod("b", s(40.0), [s(80.0), s(40.0), 0.0], s(80.0));
            let [first, second] = if swap { ["b", "a"] } else { ["a", "b"] };
            let steps = vec![a, b, boolean("made", "intersect", first, second)];
            let around = [[s(35.0), s(-42.0), s(-42.0)], [s(52.0), s(42.0), s(42.0)]];
            match handed_over(steps, around, |p| {
                let a = (s(50.0) - p[0].hypot(p[1])).min(s(40.0) - p[2].abs());
                let b = (s(40.0) - (p[0] - s(80.0)).hypot(p[2])).min(s(40.0) - p[1].abs());
                a.min(b)
            }) {
                Ok(true) => {}
                Ok(false) => wrong.push(format!("size {scale}, swapped {swap}: no exact body")),
                Err(why) => wrong.push(format!("size {scale}, swapped {swap}: {why}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// More exact bodies with edges where surfaces meet, each read as it is or
/// not built by the exact steps at all: rods across each other through one
/// point with radii that differ by much and by little, a rod through a ball
/// a hair inside and a hair outside the place where it would touch from
/// inside, and a rod through the tube of a ring.
#[test]
fn exact_bodies_near_a_touch_are_read_as_they_are() {
    type Inside = Box<dyn Fn([f64; 3]) -> f64>;
    let mut cases: Vec<(String, Value, Value, Inside, Inside)> = Vec::new();
    for radius in [2.0, 2.9, 2.999] {
        cases.push((
            format!("rods of 3 and {radius}"),
            zrod("a", 3.0, [0.0, 0.0, -10.0], 20.0),
            yrod("b", radius, [0.0, 10.0, 0.0], 20.0),
            Box::new(|p| (3.0 - p[0].hypot(p[1])).min(10.0 - p[2].abs())),
            Box::new(move |p| (radius - p[0].hypot(p[2])).min(10.0 - p[1].abs())),
        ));
    }
    for centre in [2.999, 3.001] {
        cases.push((
            format!("a rod in a ball at {centre}"),
            round_ball("a", 5.0),
            zrod("b", 2.0, [centre, 0.0, -10.0], 20.0),
            Box::new(|p| 5.0 - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt()),
            Box::new(move |p| (2.0 - (p[0] - centre).hypot(p[1])).min(10.0 - p[2].abs())),
        ));
    }
    cases.push((
        "a rod through a ring".into(),
        json!({"id": "a", "op": "torus", "major": "6", "minor": "2",
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}}),
        zrod("b", 1.0, [6.0, 0.0, -10.0], 20.0),
        Box::new(|p| 2.0 - (p[0].hypot(p[1]) - 6.0).hypot(p[2])),
        Box::new(|p| (1.0 - (p[0] - 6.0).hypot(p[1])).min(10.0 - p[2].abs())),
    ));
    let mut wrong = Vec::new();
    let mut read = 0;
    for (name, a, b, in_a, in_b) in &cases {
        for kind in ["union", "subtract", "intersect"] {
            let steps = vec![a.clone(), b.clone(), boolean("made", kind, "a", "b")];
            let around = [[-9.0, -11.0, -11.0], [9.0, 11.0, 11.0]];
            match handed_over(steps, around, |p| match kind {
                "union" => in_a(p).max(in_b(p)),
                "subtract" => in_a(p).min(-in_b(p)),
                _ => in_a(p).min(in_b(p)),
            }) {
                Ok(true) => read += 1,
                Ok(false) => {}
                Err(why) => wrong.push(format!("{name}, {kind}: {why}")),
            }
        }
    }
    assert!(wrong.is_empty(), "{read} read, {wrong:#?}");
    // Most of them are built: the test is of bodies, not of refusals.
    assert!(read >= 9, "{read}");
}

/// Where an exact body stands does not decide how it is read. A rod of 2
/// leans through a rod of 3, by the angle of a three, four, five triangle,
/// through its axis and beside it, at the origin and far from it. Nothing
/// here lies along an axis of the frame, and the bodies are read as they are.
#[test]
fn an_exact_body_is_read_in_any_position() {
    let lean = [0.0, -0.8, 0.6];
    let mut wrong = Vec::new();
    let mut read = 0;
    for far in [[0.0, 0.0, 0.0], [1000.0, -2000.0, 500.0]] {
        for beside in [0.0, 0.5] {
            for kind in ["union", "subtract", "intersect"] {
                let at = |p: [f64; 3]| [p[0] + far[0], p[1] + far[1], p[2] + far[2]];
                let a = zrod("a", 3.0, at([0.0, 0.0, -10.0]), 20.0);
                let b = json!({"id": "b", "op": "cylinder", "radius": "2", "height": "20",
                    "pose": {"rotation": ["2", "1", "0", "0"],
                        "translation": place(at([beside, 8.0, -6.0]))}});
                let steps = vec![a, b, boolean("made", kind, "a", "b")];
                let around = [at([-5.0, -10.0, -11.0]), at([5.0, 10.0, 11.0])];
                let name = format!("{kind}, beside by {beside}, at {far:?}");
                match handed_over(steps, around, |p| {
                    let q = [p[0] - far[0], p[1] - far[1], p[2] - far[2]];
                    let in_a = (3.0 - q[0].hypot(q[1])).min(10.0 - q[2].abs());
                    let q = [q[0] - beside, q[1], q[2]];
                    let high = q[0] * lean[0] + q[1] * lean[1] + q[2] * lean[2];
                    let off = [0, 1, 2].map(|i| q[i] - high * lean[i]);
                    let from_axis = (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt();
                    let in_b = (2.0 - from_axis).min(10.0 - high.abs());
                    match kind {
                        "union" => in_a.max(in_b),
                        "subtract" => in_a.min(-in_b),
                        _ => in_a.min(in_b),
                    }
                }) {
                    Ok(true) => read += 1,
                    Ok(false) => wrong.push(format!("{name}: no exact body")),
                    Err(why) => wrong.push(format!("{name}: {why}")),
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{read} read, {wrong:#?}");
}

/// A ball of radius 7 about (30, 30, 20) as OpenCASCADE writes it when asked
/// for splines: one face, closed round its seam, with a side collapsed to a
/// point at each pole.
const SPLINE_BALL: &[u8] = include_bytes!("fixtures/spline-ball-occt.step");

/// A hollow that a spline ball leaves in a block is a body like any other:
/// it is written, read again and is the block without the ball, alone and
/// with something joined inside it or far from it. Its one face has an edge
/// along its seam from pole to pole, and that edge follows the face.
#[test]
fn a_hollow_left_by_a_spline_ball_is_built_and_read() {
    let ball = part(SPLINE_BALL);
    let step = StepId::new("part").unwrap();
    let centre = [30.0, 30.0, 20.0];
    let from_centre = move |p: [f64; 3]| {
        let d = [p[0] - centre[0], p[1] - centre[1], p[2] - centre[2]];
        (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
    };
    let at = |x: [&str; 3]| json!({"rotation": ["1", "0", "0", "0"], "translation": x});
    type Inside = Box<dyn Fn([f64; 3]) -> f64>;
    let joined: Vec<(&str, Option<Value>, Inside)> = vec![
        ("nothing", None, Box::new(|_| f64::NEG_INFINITY)),
        (
            "a ball inside",
            Some(json!({"id": "i", "op": "sphere", "radius": "2", "pose": at(["30", "30", "20"])})),
            Box::new(move |p| 2.0 - from_centre(p)),
        ),
        (
            "a rod inside",
            Some(zrod("i", 1.4, [30.0, 30.0, 18.0], 4.0)),
            Box::new(|p| (1.4 - (p[0] - 30.0).hypot(p[1] - 30.0)).min(2.0 - (p[2] - 20.0).abs())),
        ),
        (
            "a ring inside",
            Some(
                json!({"id": "i", "op": "torus", "major": "1", "minor": "0.37",
                "pose": at(["30", "30", "20"])}),
            ),
            Box::new(|p| 0.37 - ((p[0] - 30.0).hypot(p[1] - 30.0) - 1.0).hypot(p[2] - 20.0)),
        ),
        (
            "a boss far from it",
            Some(zrod("i", 3.0, [10.0, 10.0, 38.0], 6.0)),
            Box::new(|p| (3.0 - (p[0] - 10.0).hypot(p[1] - 10.0)).min(3.0 - (p[2] - 41.0).abs())),
        ),
    ];
    let mut wrong = Vec::new();
    for (name, island, inside) in &joined {
        let mut steps = vec![
            slab("b", [0.0, 0.0, 0.0], [60.0, 60.0, 40.0]),
            boolean("hollow", "subtract", "b", "part"),
        ];
        if let Some(island) = island {
            steps.push(island.clone());
            steps.push(boolean("made", "union", "hollow", "i"));
        }
        let result = match ball.build(&steps).0 {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => {
                wrong.push(format!("{name}: {:?}", other.map(|_| "not tolerant")));
                continue;
            }
        };
        let made = EditSolid::of_opened(
            result.opened().unwrap(),
            &step,
            None,
            &mut Decider::default(),
        )
        .unwrap();
        let why = wrong_place(&made, [[-1.0, -1.0, -1.0], [61.0, 61.0, 46.0]], |p| {
            let block = within(p, [0.0, 0.0, 0.0], [60.0, 60.0, 40.0]);
            block.min(from_centre(p) - 7.0).max(inside(p))
        });
        wrong.extend(why.map(|why| format!("{name}: {why}")));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A hole through the middle of the spline ball, whose rim is clear of the ball's seam,
/// touches it or crosses it: at one height and another, on either side. What is left is
/// a ring as Archimedes had it, of 4/3 pi (R^2 - r^2)^(3/2) whatever way the hole goes.
///
/// The ball's own file has no edge along the seam. The second ball has one: it was saved
/// with a first hole, square to the seam, and the two holes share 16/3 r^3 over the sine
/// of the angle between them.
#[test]
fn a_spline_ball_takes_a_hole_wherever_its_rim_meets_the_seam() {
    let (large, small) = (7.0f64, 2.0f64);
    let whole = 4.0 / 3.0 * std::f64::consts::PI * large.powi(3);
    let ring = 4.0 / 3.0 * std::f64::consts::PI * (large * large - small * small).powf(1.5);
    let hole = |way: [f64; 3]| {
        let turn = [1.0 + way[2], -way[1], way[0], 0.0].map(|x| format!("{x:.17}"));
        let centre = [30.0, 30.0, 20.0];
        let foot: [String; 3] =
            std::array::from_fn(|i| format!("{:.17}", centre[i] - 20.0 * way[i]));
        [
            json!({"id": "rod", "op": "cylinder", "radius": "2", "height": "40",
                "pose": {"rotation": turn, "translation": foot}}),
            boolean("cut", "subtract", "part", "rod"),
        ]
    };
    let ball = part(SPLINE_BALL);
    let first = ball.tolerant("a hole square to the seam", &hole([0.0, 1.0, 0.0]));
    let drilled = part(first.step_bytes().unwrap().to_vec().leak());
    // The seam is in the plane through the axis on the side of x. A rim touches that
    // plane where the hole leans from it by this much.
    let touch = small / large;
    let whole_ball = ("whole", &ball);
    let drilled_ball = ("drilled", &drilled);
    let mut wrong = Vec::new();
    for ((which, ball), high, side) in [
        (whole_ball, 0.0f64, touch),
        (whole_ball, 0.0, -touch - 1e-7),
        (whole_ball, 0.3, touch),
        (whole_ball, 0.3, 1e-7 - touch),
        (whole_ball, -0.5, -touch),
        (whole_ball, -0.5, 0.3 * touch),
        (drilled_ball, 0.0, -touch),
        (drilled_ball, 0.3, touch),
        (drilled_ball, 0.3, 0.999 * touch),
    ] {
        let name = format!("{which}, {high} high, {side} beside");
        let way = [(1.0 - high * high - side * side).sqrt(), side, high];
        let left = if which == "whole" {
            ring
        } else {
            2.0 * ring - whole + 16.0 / 3.0 * small.powi(3) / (1.0 - side * side).sqrt()
        };
        let result = match ball.build(&hole(way)).0 {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => {
                wrong.push(format!("{name}: {:?}", other.map(|_| "not tolerant")));
                continue;
            }
        };
        let found = weigh_opened(result.opened().unwrap(), 0, 1e-9, &mut Decider::default());
        let holds = found.as_ref().is_ok_and(|(weight, _)| {
            let volume = weight.volume;
            (volume.value - left).abs() <= volume.error && volume.error < 1e-2
        });
        if !holds {
            wrong.push(format!(
                "{name}: {:?} for {left}",
                found.map(|w| w.0.volume)
            ));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A spline ellipsoid or ball takes a block at any size and however it
/// stands: an ellipsoid stretched from a ball and one turned from an ellipse,
/// balls of a twentieth of a millimetre and of a hundred, and one whose poles
/// lie along (1, 2, 3). The block is cut out of the part, the part out of the
/// block, or the two are joined, and each result is the part's own formula
/// and the block's along lines. Every one of these leaves a face that goes
/// round its surface or holds a pole. Such a face is written with a seam,
/// and a result whose seam a reader could not follow is refused, so each of
/// these is built only where its file is one that any reader takes one way
/// (the judgement's own test has the faults).
#[test]
fn a_spline_ellipsoid_takes_a_block_at_any_size() {
    struct Step {
        name: &'static str,
        part: &'static [u8],
        centre: [f64; 3],
        half: [f64; 3],
        at: [f64; 3],
        size: [f64; 3],
        /// The block out of the part, the part out of the block, or both.
        kind: &'static str,
    }
    const SCALED: &[u8] =
        include_bytes!("../../catallax-import/tests/fixtures/spline-ellipsoid-scaled-occt.step");
    const TURNED: &[u8] =
        include_bytes!("../../catallax-import/tests/fixtures/spline-ellipsoid-revolved-occt.step");
    const TINY: &[u8] =
        include_bytes!("../../catallax-import/tests/fixtures/spline-ball-tiny-occt.step");
    const LARGE: &[u8] =
        include_bytes!("../../catallax-import/tests/fixtures/spline-ball-large-occt.step");
    const LEANING: &[u8] =
        include_bytes!("../../catallax-import/tests/fixtures/spline-ball-tilted-occt.step");
    let (middle, ball) = ([20.0; 3], [11.0, 13.0, 17.0]);
    let step = |name, part, centre, half, at, size, kind| Step {
        name,
        part,
        centre,
        half,
        at,
        size,
        kind,
    };
    let steps = [
        step(
            "stretched, out of a block",
            SCALED,
            middle,
            [5.0, 3.0, 9.0],
            [10.5, 12.5, 6.5],
            [10.8, 15.0, 27.0],
            "block less part",
        ),
        step(
            "stretched, joined",
            SCALED,
            middle,
            [5.0, 3.0, 9.0],
            [20.7, 20.18, 19.1],
            [8.0, 4.8, 14.4],
            "both",
        ),
        step(
            "turned, out of a block",
            TURNED,
            middle,
            [5.0, 5.0, 9.0],
            [10.5434, 10.5, 6.5],
            [10.7726, 19.0, 27.0],
            "block less part",
        ),
        step(
            "turned, a block out of it",
            TURNED,
            middle,
            [5.0, 5.0, 9.0],
            [18.7274, 10.5, 18.38],
            [9.9566, 19.0, 18.0],
            "part less block",
        ),
        step(
            "a hundred, a block out of it",
            LARGE,
            ball,
            [100.0; 3],
            [-14.4529, -137.0, -1.0],
            [199.1315, 300.0, 200.0],
            "part less block",
        ),
        step(
            "a twentieth, out of a block",
            TINY,
            ball,
            [0.05; 3],
            [10.9254, 12.925, 16.925],
            [0.1496, 0.15, 0.15],
            "block less part",
        ),
        step(
            "leaning, out of a block",
            LEANING,
            ball,
            [40.0; 3],
            [-35.0, -33.0, -29.0],
            [92.0, 92.0, 92.0],
            "block less part",
        ),
    ];
    let id = StepId::new("part").unwrap();
    let mut wrong = Vec::new();
    for s in &steps {
        let last = match s.kind {
            "block less part" => boolean("made", "subtract", "b", "part"),
            "part less block" => boolean("made", "subtract", "part", "b"),
            _ => boolean("made", "union", "part", "b"),
        };
        let result = match part(s.part).build(&[slab("b", s.at, s.size), last]).0 {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => {
                wrong.push(format!("{}: {:?}", s.name, other.map(|_| "not tolerant")));
                continue;
            }
        };
        let made =
            EditSolid::of_opened(result.opened().unwrap(), &id, None, &mut Decider::default())
                .unwrap();
        // Lines through the box round both, read at steps of a three
        // hundredth of its width: the same share of a part of any size.
        let low: [f64; 3] = std::array::from_fn(|k| s.at[k].min(s.centre[k] - s.half[k]));
        let high: [f64; 3] =
            std::array::from_fn(|k| (s.at[k] + s.size[k]).max(s.centre[k] + s.half[k]));
        let long = (0..3)
            .map(|k| (high[k] - low[k]).powi(2))
            .sum::<f64>()
            .sqrt();
        let least = s.half.iter().copied().fold(f64::MAX, f64::min);
        let mut random = Random(11);
        let lines: Vec<[[f64; 3]; 2]> = (0..200)
            .map(|_| {
                let p = std::array::from_fn(|k| random.next(low[k], high[k]));
                let d: [f64; 3] = std::array::from_fn(|_| random.next(-1.0, 1.0));
                let size = d.iter().map(|x| x * x).sum::<f64>().sqrt();
                [p, d.map(|x| x / size)]
            })
            .collect();
        let spans = made.spans_inside(&lines, &mut Decider::default()).unwrap();
        let mut read = 0;
        let mut first = None;
        for ([p, d], spans) in lines.iter().zip(&spans) {
            let Some(spans) = spans else { continue };
            read += 1;
            for k in -300..=300 {
                let t = long * f64::from(k) / 300.0;
                let q: [f64; 3] = std::array::from_fn(|i| p[i] + t * d[i]);
                // Above zero inside the part, in millimetres near enough.
                let own = least
                    * (1.0
                        - (0..3)
                            .map(|i| ((q[i] - s.centre[i]) / s.half[i]).powi(2))
                            .sum::<f64>()
                            .sqrt());
                let block = within(q, s.at, std::array::from_fn(|i| s.at[i] + s.size[i]));
                let deep = match s.kind {
                    "block less part" => block.min(-own),
                    "part less block" => own.min(-block),
                    _ => own.max(block),
                };
                let found = spans.iter().any(|x| x[0] < t && t < x[1]);
                if deep.abs() > 2e-3 * least && found != (deep > 0.0) {
                    first.get_or_insert(format!("{}: {q:?} is {deep} deep", s.name));
                }
            }
        }
        wrong.extend(first);
        if 10 * read < 9 * lines.len() {
            wrong.push(format!("{}: only {read} lines read", s.name));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A body cut from two rods is a tool like any other. It is joined to an
/// opened part and taken out of it, inside the part, through its walls,
/// through its top and through its base, and each result is the part with
/// the tool joined or taken out along lines.
#[test]
fn a_cut_exact_body_is_a_tool_like_any_other() {
    let step = StepId::new("part").unwrap();
    let part = part(SAMPLED);
    let mut wrong = Vec::new();
    for shift in [
        [0.0, 0.0, 3.0],
        [3.0, 0.0, 3.0],
        [5.5, 0.0, 3.0],
        [0.0, 5.5, 3.0],
        [0.0, 0.0, 5.0],
        [0.0, 0.0, 1.0],
    ] {
        for kind in ["union", "subtract"] {
            let at = |p: [f64; 3]| [p[0] + shift[0], p[1] + shift[1], p[2] + shift[2]];
            let steps = [
                zrod("a", 5.0, at([0.0, 0.0, -4.0]), 8.0),
                yrod("b", 4.0, at([8.0, 3.1, 0.0]), 6.2),
                boolean("i", "intersect", "a", "b"),
                slab("k", at([0.0, -6.0, 2.6]), [12.0, 12.0, 10.0]),
                boolean("tool", "subtract", "i", "k"),
                boolean("made", kind, "part", "tool"),
            ];
            let name = format!("{kind} at {shift:?}");
            let result = match part.build(&steps).0 {
                Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
                other => {
                    wrong.push(format!("{name}: {:?}", other.map(|_| "not tolerant")));
                    continue;
                }
            };
            let made = EditSolid::of_opened(
                result.opened().unwrap(),
                &step,
                None,
                &mut Decider::default(),
            )
            .unwrap();
            let low = at([3.0, -4.0, -3.5]);
            let high = at([6.0, 4.0, 3.5]);
            let why = wrong_place(&made, [low, high], |p| {
                let q = [p[0] - shift[0], p[1] - shift[1], p[2] - shift[2]];
                let a = (5.0 - q[0].hypot(q[1])).min(4.0 - q[2].abs());
                let b = (4.0 - (q[0] - 8.0).hypot(q[2])).min(3.1 - q[1].abs());
                let tool = a.min(b).min(2.6 - q[2]);
                let block =
                    within(p, [-10.0, -8.0, 0.0], [10.0, 8.0, 6.0]).min(p[0].hypot(p[1]) - 3.0);
                if kind == "union" {
                    block.max(tool)
                } else {
                    block.min(-tool)
                }
            });
            wrong.extend(why.map(|why| format!("{name}: {why}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A second lump that stands along a chosen edge has an edge of its own on the
/// same points: a block along the top edge, a plug on the rim of the bore.
/// The chosen edge is the one between its two faces, and it alone is rounded
/// or bevelled.
#[test]
fn a_lump_along_a_chosen_edge_keeps_its_own_edge() {
    let step = StepId::new("part").unwrap();
    let part = part(SAMPLED);
    let mut wrong = Vec::new();
    for rim in [false, true] {
        let (tool, faces, around) = if rim {
            (
                json!({"id": "tool", "op": "cylinder", "radius": "3", "height": "3",
                    "pose": pose([0, 0, 6])}),
                ["#136", "#197"],
                [[-4.5, -4.5, 4.5], [4.5, 4.5, 9.5]],
            )
        } else {
            (
                block("tool", [10, -8, 6], [4, 16, 4]),
                ["#136", "#160"],
                [[8.5, -9.0, 4.5], [14.5, 9.0, 10.5]],
            )
        };
        let lump = move |p: [f64; 3]| {
            if rim {
                post(p, [0.0, 0.0], 3.0, [6.0, 9.0])
            } else {
                within(p, [10.0, -8.0, 6.0], [14.0, 8.0, 10.0])
            }
        };
        for (op, key, blend) in [
            ("chamfer", "distance", Blend::Bevel([0.5, 0.5])),
            ("fillet", "radius", Blend::Round(0.5)),
        ] {
            let name = format!("{op}, rim {rim}");
            let mut strip = json!({"id": "strip", "op": op, "body": "both", "edges": edge(faces)});
            strip[key] = json!("0.5");
            let steps = [
                tool.clone(),
                boolean("both", "union", "part", "tool"),
                strip,
            ];
            let result = match part.build(&steps).0 {
                Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
                other => {
                    wrong.push(format!("{name}: {:?}", other.map(|_| "not tolerant")));
                    continue;
                }
            };
            let made = EditSolid::of_opened(
                result.opened().unwrap(),
                &step,
                None,
                &mut Decider::default(),
            )
            .unwrap();
            let why = wrong_place(&made, around, |p| block_blended(rim, blend, p).max(lump(p)));
            wrong.extend(why.map(|why| format!("{name}: {why}")));
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A point that picks an edge may be at the place where the file cuts that
/// edge in two, as near to one piece as to the other. It picks the edge: on a
/// loose part, and on one that opens exact, where the exact builder sees two
/// edges and the step goes on within a tolerance.
#[test]
fn a_point_at_a_cut_of_an_edge_picks_the_edge() {
    let step = StepId::new("part").unwrap();
    let key = |name: &str| json!({"step": "part", "role": {"imported": {"key": name}}});
    let mut wrong = Vec::new();
    for loose in [true, false] {
        let part = part(in_pieces(false, loose));
        let between = ["#136", "#160"].map(key);
        let edges = json!([{"between": between, "near": ["10", "-3.2", "6"]}]);
        let bevel = json!({"id": "bevel", "op": "chamfer", "body": "part", "distance": "1",
            "edges": edges});
        let result = match part.build(&[bevel]).0 {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => {
                wrong.push(format!(
                    "loose {loose}: {:?}",
                    other.map(|_| "not tolerant")
                ));
                continue;
            }
        };
        let made = EditSolid::of_opened(
            result.opened().unwrap(),
            &step,
            None,
            &mut Decider::default(),
        )
        .unwrap();
        let around = [[8.0, -9.0, 4.0], [10.5, 9.0, 6.5]];
        let why = wrong_place(&made, around, |p| {
            block_blended(false, Blend::Bevel([1.0, 1.0]), p)
        });
        wrong.extend(why.map(|why| format!("loose {loose}: {why}")));
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A prism over an outline, counterclockwise from above. Its faces are the
/// sides in order, the base and the top.
fn prism(outline: &[[f64; 2]], [low, high]: [f64; 2]) -> Vec<u8> {
    let mut file = step_file::File::default();
    let n = outline.len();
    let at = |i: usize, z: f64| [outline[i % n][0], outline[i % n][1], z];
    let rings = [low, high].map(|z| -> Vec<usize> {
        let corners: Vec<usize> = (0..n).map(|i| file.vertex(at(i, z))).collect();
        corners
    });
    let segments: Vec<[usize; 3]> = (0..n)
        .map(|i| {
            let j = (i + 1) % n;
            let [a, b] = [(0, low), (1, high)].map(|(k, z): (usize, f64)| {
                file.segment((rings[k][i], at(i, z)), (rings[k][j], at(j, z)))
            });
            let up = file.segment((rings[0][i], at(i, low)), (rings[1][i], at(i, high)));
            [a, b, up]
        })
        .collect();
    let mut faces = Vec::new();
    for i in 0..n {
        let (p, q) = (at(i, low), at(i + 1, low));
        let along = [q[0] - p[0], q[1] - p[1], 0.0];
        let long = along[0].hypot(along[1]);
        let along = along.map(|x| x / long);
        let plane = file.on("PLANE", [p, [along[1], -along[0], 0.0], along], "");
        let j = (i + 1) % n;
        let ring = vec![
            (segments[i][0], true),
            (segments[j][2], true),
            (segments[i][1], false),
            (segments[i][2], false),
        ];
        faces.push(file.face(plane, &[ring], true));
    }
    let base = file.on("PLANE", [at(0, low), step_file::DOWN, step_file::X], "");
    let top = file.on("PLANE", [at(0, high), step_file::Z, step_file::X], "");
    let under = (0..n).rev().map(|i| (segments[i][0], false)).collect();
    faces.push(file.face(base, &[under], true));
    let over = (0..n).map(|i| (segments[i][1], true)).collect();
    faces.push(file.face(top, &[over], true));
    file.solid(&faces)
}

/// The edges between one face and others, by the order of the faces.
fn edges_of(solid: &EditSolid, face: usize, others: &[usize]) -> EdgeSelection {
    let names: Vec<Value> = solid
        .origins()
        .map(|all| serde_json::to_value(&all[0]).unwrap())
        .collect();
    let pairs: Vec<Value> = others
        .iter()
        .map(|other| json!({"between": [names[face], names[*other]]}))
        .collect();
    serde_json::from_value(json!(pairs)).unwrap()
}

/// Compares a body with a formula along lines: `inside` is positive in the
/// right body and negative outside it, by about the distance to its boundary.
fn wrong_place(
    solid: &EditSolid,
    [low, high]: [[f64; 3]; 2],
    inside: impl Fn([f64; 3]) -> f64,
) -> Option<String> {
    let mut random = Random(11);
    let lines: Vec<[[f64; 3]; 2]> = (0..400)
        .map(|_| {
            let p = std::array::from_fn(|k| random.next(low[k], high[k]));
            let d: [f64; 3] = std::array::from_fn(|_| random.next(-1.0, 1.0));
            let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
            [p, d.map(|x| x / long)]
        })
        .collect();
    let spans = solid.spans_inside(&lines, &mut Decider::default()).unwrap();
    let mut read = 0;
    for ([p, d], spans) in lines.iter().zip(&spans) {
        let Some(spans) = spans else { continue };
        read += 1;
        for k in -60..=60 {
            let t = 0.1 * f64::from(k);
            let q = std::array::from_fn(|i| p[i] + t * d[i]);
            let deep = inside(q);
            let found = spans.iter().any(|s| s[0] < t && t < s[1]);
            if deep.abs() > 1e-3 && found != (deep > 0.0) {
                return Some(format!("{q:?}: {deep} from the boundary"));
            }
        }
    }
    (10 * read < 9 * lines.len()).then(|| format!("only {read} lines read"))
}

/// How far in from its side a rounded or bevelled edge takes a flat face, at a
/// depth below it.
fn setback(blend: Blend, deep: f64) -> f64 {
    match blend {
        Blend::Round(r) if deep < r => r - (r * r - (r - deep) * (r - deep)).sqrt(),
        Blend::Bevel([a, _]) if deep < a => a - deep,
        _ => 0.0,
    }
}

/// A run goes on over a corner of a few degrees, which nobody asked for by
/// name, and its strips end on each other at sharp and at hollow corners.
#[test]
fn a_strip_goes_round_every_corner() {
    // The side from (20, 0) turns by 3 degrees at (10, -0.26), and (8, 9) is
    // the hollow corner of an L.
    let outline = [
        [0.0, 0.0],
        [10.0, -0.26],
        [20.0, 0.0],
        [20.0, 9.0],
        [8.0, 9.0],
        [8.0, 16.0],
        [0.0, 16.0],
    ];
    let solid = read(&prism(&outline, [0.0, 6.0]));
    // The second side is left out.
    let edges = edges_of(&solid, 8, &[0, 2, 3, 4, 5, 6]);
    let step = StepId::new("strip").unwrap();
    for blend in [Blend::Round(1.0), Blend::Bevel([1.0, 1.0])] {
        let made = solid
            .blend(&edges, blend, false, &step, &mut Decider::default())
            .unwrap();
        let inside = |p: [f64; 3]| {
            // The distance in from each side's line; an L is two boxes.
            let side = |i: usize| {
                let ([a, b], [c, d]) = (outline[i], outline[(i + 1) % 7]);
                let long = (c - a).hypot(d - b);
                ((c - a) * (p[1] - b) - (d - b) * (p[0] - a)) / long
            };
            let deep = 6.0 - p[2];
            let back = setback(blend, deep.max(0.0));
            let all = |sides: &[usize]| sides.iter().map(|i| side(*i)).fold(f64::MAX, f64::min);
            let body = all(&[0, 1, 2, 6])
                .min(all(&[3]).max(all(&[4])))
                .min(side(5));
            (body - back).min(deep).min(p[2])
        };
        let wrong = wrong_place(&made, [[-1.0, -1.0, 4.0], [21.0, 17.0, 7.0]], inside);
        assert!(wrong.is_none(), "{blend:?} {wrong:?}");
    }
}

/// Three rounded edges end on one ball at their corner.
#[test]
fn every_edge_of_a_box_is_rounded() {
    let size = [10.0, 8.0, 6.0];
    let solid = read(&blocks(&[[[0.0; 3], size]]));
    let all: EdgeSelection = serde_json::from_value(json!("all")).unwrap();
    let step = StepId::new("strip").unwrap();
    let made = solid
        .blend(
            &all,
            Blend::Round(1.0),
            false,
            &step,
            &mut Decider::default(),
        )
        .unwrap();
    // As far as 1 mm from a box that is 1 mm smaller on every side.
    let inside = |p: [f64; 3]| {
        let off: [f64; 3] = std::array::from_fn(|k| {
            let half = 0.5 * size[k];
            (p[k] - half).abs() - (half - 1.0)
        });
        let out = off.iter().map(|x| x.max(0.0).powi(2)).sum::<f64>().sqrt();
        1.0 - out - off.iter().copied().fold(f64::MIN, f64::max).min(0.0)
    };
    let wrong = wrong_place(&made, [[-0.5; 3], [10.5, 8.5, 6.5]], inside);
    assert!(wrong.is_none(), "{wrong:?}");
    assert_eq!(made.origins().count(), 26);
}

/// What stands closer to an edge than its strip is wide stays, and the strip
/// goes round it.
#[test]
fn a_strip_goes_round_what_stands_in_its_way() {
    let square = |[a, b]: [[f64; 2]; 2]| [a, [b[0], a[1]], b, [a[0], b[1]]];
    let plate = read(&prism(&square([[0.0, 0.0], [30.0, 20.0]]), [0.0, 8.0]));
    let post = read(&prism(&square([[10.0, 0.7], [16.0, 9.0]]), [2.0, 14.0]));
    let post = post.placed(STILL, [0.0; 3], &|origin| Origin {
        step: StepId::new("post").unwrap(),
        role: origin.role.clone(),
    });
    let edges = edges_of(&plate, 5, &[0]);
    let dec = &mut Decider::default();
    let solid = plate.boolean(&post, BooleanKind::Unite, dec).unwrap();
    let step = StepId::new("strip").unwrap();
    for blend in [Blend::Round(2.0), Blend::Bevel([2.0, 2.0])] {
        let made = solid.blend(&edges, blend, false, &step, dec).unwrap();
        let inside = |[x, y, z]: [f64; 3]| {
            let within = |low: [f64; 3], high: [f64; 3]| {
                let p = [x, y, z];
                (0..3)
                    .map(|k| (p[k] - low[k]).min(high[k] - p[k]))
                    .fold(f64::MAX, f64::min)
            };
            let back = setback(blend, (8.0 - z).max(0.0));
            let plate = within([0.0; 3], [30.0, 20.0, 8.0]).min(y - back);
            plate.max(within([10.0, 0.7, 0.0], [16.0, 9.0, 14.0]))
        };
        let wrong = wrong_place(&made, [[-1.0, -1.0, 5.0], [31.0, 5.0, 10.0]], inside);
        assert!(wrong.is_none(), "{blend:?} {wrong:?}");
    }
}

/// An opened part that is exact takes a round that has no exact form as well:
/// the body goes on within a tolerance.
#[test]
fn an_exact_part_goes_on_within_a_tolerance() {
    let outline = [
        [0.0, 0.0],
        [10.0, -0.5],
        [20.0, 0.0],
        [20.0, 9.0],
        [0.0, 9.0],
    ];
    let part = part(prism(&outline, [0.0, 6.0]).leak());
    let names = read(part.bytes);
    let names: Vec<Value> = names
        .origins()
        .map(|all| serde_json::to_value(&all[0]).unwrap())
        .collect();
    let round = json!({"id": "round", "op": "fillet", "body": "part", "radius": "1",
        "edges": [{"between": [names[6], names[0]]}]});
    let steps = [round];
    let result = part.tolerant("round", &steps);
    // The exact attempt may take the whole allowance and leaves it all: what the
    // step costs in the end is enough for both.
    let (_, work) = part.build(&steps);
    assert!(work.refunded > 0, "{work:?}");
    let (short, spent) = part.build_within(&steps, work.used);
    assert!(
        matches!(&short, Ok(EvaluationOutcome::Model(body)) if body.opened().is_some()),
        "{spent:?}"
    );
    // Two sides of 10.0125 mm, less what the corner of 5.7 degrees shares.
    let long = 2.0 * 10.0f64.hypot(0.5);
    let gone = 20.0 * 9.0 * 6.0 + 30.0 - volume(&result);
    let quarter = 1.0 - std::f64::consts::FRAC_PI_4;
    assert!((gone - quarter * long).abs() < 0.03, "{gone}");
}

/// A part with something near an edge, the edges to round or bevel, the sizes,
/// and the right body by a formula.
struct UnderStrip {
    name: &'static str,
    body: EditSolid,
    edges: EdgeSelection,
    blends: Vec<Blend>,
    inside: Box<dyn Fn(Blend, [f64; 3]) -> f64>,
    /// The box that the lines go through.
    around: [[f64; 3]; 2],
    /// The axis that the volume is measured along, and the window across it.
    along: usize,
    window: [[f64; 2]; 2],
    /// What the refusal says, where the step is refused and not built.
    refused: Option<&'static str>,
}

fn within(p: [f64; 3], low: [f64; 3], high: [f64; 3]) -> f64 {
    (0..3)
        .map(|k| (p[k] - low[k]).min(high[k] - p[k]))
        .fold(f64::MAX, f64::min)
}

/// A rod along z, by its axis, radius and ends: positive inside.
fn post([x, y, z]: [f64; 3], [cx, cy]: [f64; 2], r: f64, [low, high]: [f64; 2]) -> f64 {
    (r - (x - cx).hypot(y - cy)).min(high - z).min(z - low)
}

/// A rod of a tool recipe, laid along y if asked, moved to a place.
fn rod_at(radius: &str, height: &str, rows: [[f64; 3]; 3], shift: [f64; 3]) -> EditSolid {
    tool_solid(&rod(["0", "0", "0"], radius, height)).placed(rows, shift, &Clone::clone)
}

/// The volume of a body in a window, along lines, and that of the formula
/// along the same lines.
fn volumes(case: &UnderStrip, blend: Blend, made: &EditSolid) -> [f64; 2] {
    const COUNT: i32 = 40;
    let [u, v] = [(case.along + 1) % 3, (case.along + 2) % 3];
    let [low, high] = case.around;
    let step = [0, 1].map(|i: usize| (case.window[i][1] - case.window[i][0]) / f64::from(COUNT));
    let mut lines = Vec::new();
    for i in 0..COUNT {
        for j in 0..COUNT {
            let mut o = [0.0; 3];
            o[u] = case.window[0][0] + (f64::from(i) + 0.437) * step[0];
            o[v] = case.window[1][0] + (f64::from(j) + 0.437) * step[1];
            o[case.along] = low[case.along] - 1.0;
            let mut d = [0.0; 3];
            d[case.along] = 1.0;
            lines.push([o, d]);
        }
    }
    let spans = made.spans_inside(&lines, &mut Decider::default()).unwrap();
    let far = high[case.along] - low[case.along] + 2.0;
    let mut found = 0.0;
    let mut right = 0.0;
    for ([o, d], spans) in lines.iter().zip(&spans) {
        let Some(spans) = spans else { continue };
        found += spans
            .iter()
            .map(|[a, b]| b.min(far) - a.max(0.0))
            .filter(|long| *long > 0.0)
            .sum::<f64>();
        const FINE: f64 = 0.004;
        let count = (far / FINE) as i32;
        let inside = (0..count)
            .filter(|k| {
                let t = (f64::from(*k) + 0.5) * FINE;
                (case.inside)(blend, std::array::from_fn(|i| o[i] + t * d[i])) > 0.0
            })
            .count();
        right += inside as f64 * FINE;
    }
    [found * step[0] * step[1], right * step[0] * step[1]]
}

/// What a round or bevel makes of a case: right by points and by volume, wrong,
/// or refused.
fn under_strip(case: &UnderStrip, blend: Blend) -> String {
    let step = StepId::new("strip").unwrap();
    let dec = &mut Decider::default();
    let made = match case.body.blend(&case.edges, blend, false, &step, dec) {
        Ok(made) => made,
        Err(refusal) => return format!("refused {}: {}", refusal.code, refusal.detail),
    };
    if let Some(wrong) = wrong_place(&made, case.around, |p| (case.inside)(blend, p)) {
        return format!("wrong at {wrong}");
    }
    let [found, right] = volumes(case, blend, &made);
    if (found - right).abs() > 0.004 * right.abs() + 0.02 {
        return format!("wrong volume {found:.3}, right {right:.3}");
    }
    "right".to_string()
}

/// Parts with a boss, a hole, a rib or several of them near an edge: closer
/// than the strip is wide, on its border, across the edge, and at corners.
fn under_strip_cases() -> Vec<UnderStrip> {
    let square = |[a, b]: [[f64; 2]; 2]| [a, [b[0], a[1]], b, [a[0], b[1]]];
    let plate = read(&prism(&square([[0.0, 0.0], [40.0, 40.0]]), [0.0, 30.0]));
    let names = |solid: &EditSolid| -> Vec<Value> {
        solid
            .origins()
            .map(|all| serde_json::to_value(&all[0]).unwrap())
            .collect()
    };
    // The edge of the top along y = 0.
    let front = edges_of(&plate, 5, &[0]);
    let rounded = |blend: Blend, p: [f64; 3]| {
        let back = setback(blend, (30.0 - p[2]).max(0.0));
        within(p, [0.0; 3], [40.0, 40.0, 30.0]).min(p[1] - back)
    };
    let sizes = |all: &[f64]| -> Vec<Blend> {
        all.iter()
            .flat_map(|r| [Blend::Round(*r), Blend::Bevel([*r, *r])])
            .collect()
    };
    let join = |a: &EditSolid, b: &EditSolid| {
        a.boolean(b, BooleanKind::Unite, &mut Decider::default())
            .unwrap()
    };
    let cut = |a: &EditSolid, b: &EditSolid| {
        a.boolean(b, BooleanKind::Subtract, &mut Decider::default())
            .unwrap()
    };
    let up = |x: f64, y: f64, radius: &str, [low, high]: [f64; 2]| {
        rod_at(radius, &format!("{}", high - low), STILL, [x, y, low])
    };
    let mut out = Vec::new();
    let near = [[17.0, -1.0, 24.0], [23.0, 7.0, 36.0]];
    let window = [[18.0, 22.0], [1.0, 5.0]];
    out.push(UnderStrip {
        name: "a boss closer than the strip is wide",
        body: join(&plate, &up(20.0, 3.0, "1", [29.0, 35.0])),
        edges: front.clone(),
        blends: vec![
            Blend::Round(10.0),
            Blend::Round(7.0),
            Blend::Round(5.0),
            Blend::Bevel([10.0, 10.0]),
        ],
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(post(p, [20.0, 3.0], 1.0, [0.0, 35.0]))
        }),
        around: near,
        along: 2,
        window,
        refused: None,
    });
    out.push(UnderStrip {
        name: "a boss on the border of the strip",
        body: join(&plate, &up(20.0, 5.0, "1", [29.0, 35.0])),
        edges: front.clone(),
        blends: sizes(&[5.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(post(p, [20.0, 5.0], 1.0, [0.0, 35.0]))
        }),
        around: [[17.0, -1.0, 24.0], [23.0, 9.0, 36.0]],
        along: 2,
        window: [[18.0, 22.0], [3.0, 7.0]],
        refused: None,
    });
    out.push(UnderStrip {
        name: "a boss across the edge",
        body: join(&plate, &up(20.0, 0.0, "1.5", [25.0, 35.0])),
        edges: front.clone(),
        blends: sizes(&[5.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(post(p, [20.0, 0.0], 1.5, [25.0, 35.0]))
        }),
        around: [[16.0, -2.0, 24.0], [24.0, 7.0, 36.0]],
        along: 2,
        window: [[17.0, 23.0], [0.2, 5.0]],
        refused: Some("the strip does not reach the wall at its end"),
    });
    out.push(UnderStrip {
        name: "a hole through the strip",
        body: cut(&plate, &up(20.0, 3.0, "1", [-1.0, 31.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).min(-post(p, [20.0, 3.0], 1.0, [-9.0, 99.0]))
        }),
        around: near,
        along: 2,
        window,
        refused: None,
    });
    out.push(UnderStrip {
        name: "a blind hole deeper than the strip",
        body: cut(&plate, &up(20.0, 3.0, "1", [25.0, 31.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).min(-post(p, [20.0, 3.0], 1.0, [25.0, 99.0]))
        }),
        around: near,
        along: 2,
        window,
        refused: None,
    });
    out.push(UnderStrip {
        name: "a dent that the strip takes whole",
        body: cut(&plate, &up(20.0, 2.0, "1", [29.0, 31.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(rounded),
        around: near,
        along: 2,
        window,
        refused: None,
    });
    let two = join(&plate, &up(18.0, 3.0, "1", [29.0, 35.0]));
    out.push(UnderStrip {
        name: "two bosses",
        body: join(&two, &up(22.0, 2.5, "1", [29.0, 33.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p)
                .max(post(p, [18.0, 3.0], 1.0, [0.0, 35.0]))
                .max(post(p, [22.0, 2.5], 1.0, [0.0, 33.0]))
        }),
        around: [[15.0, -1.0, 24.0], [25.0, 7.0, 36.0]],
        along: 2,
        window: [[16.0, 24.0], [1.0, 5.0]],
        refused: None,
    });
    out.push(UnderStrip {
        name: "a boss and a blind hole",
        body: cut(&two, &up(22.0, 3.0, "1", [25.0, 31.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p)
                .max(post(p, [18.0, 3.0], 1.0, [0.0, 35.0]))
                .min(-post(p, [22.0, 3.0], 1.0, [25.0, 99.0]))
        }),
        around: [[15.0, -1.0, 24.0], [25.0, 7.0, 36.0]],
        along: 2,
        window: [[16.0, 24.0], [1.0, 5.0]],
        refused: None,
    });
    let rib = tool_solid(&cube(["10", "1", "29"], ["20", "1", "6"]));
    out.push(UnderStrip {
        name: "a rib along the edge",
        body: join(&plate, &rib),
        edges: front.clone(),
        blends: sizes(&[5.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(within(p, [10.0, 1.0, 0.0], [30.0, 2.0, 35.0]))
        }),
        around: [[8.0, -1.0, 24.0], [32.0, 7.0, 36.0]],
        along: 2,
        window: [[9.0, 31.0], [0.2, 5.0]],
        refused: None,
    });
    let taper = tool_solid(&cone(UP, ["20", "3", "29"], ["1.5", "0.9", "6"]));
    out.push(UnderStrip {
        name: "a boss with sloped walls",
        body: join(&plate, &taper),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            let r = 1.5 - 0.1 * (p[2] - 29.0);
            rounded(blend, p).max(post(p, [20.0, 3.0], r, [0.0, 35.0]))
        }),
        around: near,
        along: 2,
        window: [[17.5, 22.5], [0.5, 5.5]],
        refused: Some("its walls do not go on straight to the strip"),
    });
    out.push(UnderStrip {
        name: "a boss near the end of the edge",
        body: join(&plate, &up(2.0, 3.0, "1", [29.0, 35.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(post(p, [2.0, 3.0], 1.0, [0.0, 35.0]))
        }),
        around: [[-1.0, -1.0, 24.0], [5.0, 7.0, 36.0]],
        along: 2,
        window: [[0.2, 4.0], [1.0, 5.0]],
        refused: None,
    });
    // A pocket that the strip takes whole, with a post in it that stands out
    // above the face: the post is no part of the wedge.
    let pocket = cut(
        &plate,
        &tool_solid(&cube(["17", "1", "29"], ["6", "2", "2"])),
    );
    out.push(UnderStrip {
        name: "a post in a pocket that the strip takes",
        body: join(&pocket, &up(20.0, 2.0, "0.4", [28.5, 33.0])),
        edges: front.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            rounded(blend, p).max(post(p, [20.0, 2.0], 0.4, [0.0, 33.0]))
        }),
        around: near,
        along: 2,
        window,
        refused: Some("takes away a face"),
    });
    // All four edges of the top: two strips meet over each corner.
    let ring = edges_of(&plate, 5, &[0, 1, 2, 3]);
    out.push(UnderStrip {
        name: "a boss where two strips meet",
        body: join(&plate, &up(3.0, 3.0, "1", [29.0, 35.0])),
        edges: ring,
        blends: sizes(&[5.0]),
        inside: Box::new(move |blend, p| {
            let back = setback(blend, (30.0 - p[2]).max(0.0));
            let side = p[0].min(p[1]).min(40.0 - p[0]).min(40.0 - p[1]);
            (side - back)
                .min(30.0 - p[2])
                .min(p[2])
                .max(post(p, [3.0, 3.0], 1.0, [0.0, 35.0]))
        }),
        around: [[-1.0, -1.0, 24.0], [7.0, 7.0, 36.0]],
        along: 2,
        window: [[1.0, 5.0], [1.0, 5.0]],
        refused: None,
    });
    // The three edges of one corner: a ball ends the strips.
    let all = names(&plate);
    let corner: EdgeSelection = serde_json::from_value(json!([
        {"between": [all[5], all[0]]},
        {"between": [all[5], all[3]]},
        {"between": [all[3], all[0]]},
    ]))
    .unwrap();
    out.push(UnderStrip {
        name: "a boss beside a corner of three rounds",
        body: join(&plate, &up(3.0, 3.0, "1", [29.0, 35.0])),
        edges: corner.clone(),
        blends: vec![Blend::Round(5.0)],
        inside: Box::new(move |_, p| {
            // As far as 5 mm from the box set back by 5 mm on three sides.
            let off = [5.0 - p[0], 5.0 - p[1], p[2] - 25.0].map(|x: f64| x.max(0.0));
            let out = off.iter().map(|x| x * x).sum::<f64>().sqrt();
            (5.0 - out)
                .min(40.0 - p[0])
                .min(40.0 - p[1])
                .min(p[2])
                .max(post(p, [3.0, 3.0], 1.0, [0.0, 35.0]))
        }),
        around: [[-1.0, -1.0, 24.0], [7.0, 7.0, 36.0]],
        along: 2,
        window: [[1.0, 5.0], [1.0, 5.0]],
        refused: None,
    });
    out.push(UnderStrip {
        name: "a boss under one strip and on the border of the next",
        body: join(&plate, &up(3.0, 5.5, "1", [29.0, 35.0])),
        edges: corner.clone(),
        blends: vec![Blend::Round(5.0)],
        inside: Box::new(move |_, p| {
            let off = [5.0 - p[0], 5.0 - p[1], p[2] - 25.0].map(|x: f64| x.max(0.0));
            let out = off.iter().map(|x| x * x).sum::<f64>().sqrt();
            (5.0 - out)
                .min(40.0 - p[0])
                .min(40.0 - p[1])
                .min(p[2])
                .max(post(p, [3.0, 5.5], 1.0, [0.0, 35.0]))
        }),
        around: [[-1.0, 1.0, 24.0], [7.0, 9.0, 36.0]],
        along: 2,
        window: [[1.0, 5.0], [3.5, 7.5]],
        refused: Some("runs on past the strip"),
    });
    // An L along z: the floor is y = 10 from x = 10 on, the wall x = 10 above it.
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [10.0, 10.0],
        [10.0, 30.0],
        [0.0, 30.0],
    ];
    let angle = read(&prism(&outline, [0.0, 30.0]));
    let inner = edges_of(&angle, 2, &[3]);
    let filled = |blend: Blend, p: [f64; 3]| {
        let [x, y, z] = p;
        let flat = |low: [f64; 2], high: [f64; 2]| {
            (x - low[0])
                .min(high[0] - x)
                .min(y - low[1])
                .min(high[1] - y)
        };
        let (dx, dy) = (x - 10.0, y - 10.0);
        let size = match blend {
            Blend::Round(r) => r,
            Blend::Bevel([a, b]) => a.max(b),
            Blend::Curvature { .. } => unreachable!("only rounds and bevels are asked"),
        };
        let fill = if dx <= 0.0 || dy <= 0.0 || dx > size || dy > size {
            -1.0
        } else {
            match blend {
                Blend::Round(r) => (r - dx).hypot(r - dy) - r,
                Blend::Bevel([a, _]) => (a - dx - dy) / std::f64::consts::SQRT_2,
                Blend::Curvature { .. } => unreachable!("only rounds and bevels are asked"),
            }
        };
        flat([0.0, 0.0], [40.0, 10.0])
            .max(flat([0.0, 0.0], [10.0, 30.0]))
            .max(fill)
            .min(z)
            .min(30.0 - z)
    };
    // A rod along y from a height up, at x = 13.5 and z = 15: positive inside.
    let lying = |[x, y, z]: [f64; 3], r: f64, [low, high]: [f64; 2]| {
        (r - (x - 13.5).hypot(z - 15.0)).min(y - low).min(high - y)
    };
    let laid = |radius: &str, [low, high]: [f64; 2]| {
        rod_at(radius, &format!("{}", high - low), LAID, [13.5, high, 15.0])
    };
    let floor = [[10.5, 3.0, 12.0], [17.0, 21.0, 18.0]];
    let over = [[12.0, 18.0], [11.0, 16.0]];
    out.push(UnderStrip {
        name: "a blind hole under a hollow round",
        body: cut(&angle, &laid("1.5", [5.0, 11.0])),
        edges: inner.clone(),
        blends: vec![
            Blend::Round(10.0),
            Blend::Round(6.0),
            Blend::Bevel([10.0, 10.0]),
        ],
        inside: Box::new(move |blend, p| filled(blend, p).min(-lying(p, 1.5, [5.0, 99.0]))),
        around: floor,
        along: 1,
        window: over,
        refused: None,
    });
    out.push(UnderStrip {
        name: "a through hole under a hollow round",
        body: cut(&angle, &laid("1.5", [-1.0, 11.0])),
        edges: inner.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| filled(blend, p).min(-lying(p, 1.5, [-9.0, 99.0]))),
        around: floor,
        along: 1,
        window: over,
        refused: None,
    });
    // A hole that leans 20 degrees from the floor's normal towards x.
    let (lean_s, lean_c) = 20.0f64.to_radians().sin_cos();
    let lean = [lean_s, lean_c, 0.0];
    let deep = [13.5 - 5.0 * lean_s, 10.0 - 5.0 * lean_c, 15.0];
    let leaning = rod_at(
        "1.2",
        "12",
        [
            [lean_c, 0.0, lean_s],
            [-lean_s, 0.0, lean_c],
            [0.0, -1.0, 0.0],
        ],
        deep,
    );
    out.push(UnderStrip {
        name: "a leaning hole under a hollow round",
        body: cut(&angle, &leaning),
        edges: inner.clone(),
        blends: sizes(&[10.0]),
        inside: Box::new(move |blend, p| {
            let from: [f64; 3] = std::array::from_fn(|k| p[k] - deep[k]);
            let on: f64 = (0..3).map(|k| from[k] * lean[k]).sum();
            let off = (0..3)
                .map(|k| (from[k] - on * lean[k]).powi(2))
                .sum::<f64>()
                .sqrt();
            filled(blend, p).min(-(1.2 - off).min(on))
        }),
        around: [[10.5, 3.0, 12.0], [19.0, 21.0, 18.0]],
        along: 1,
        window: [[13.0, 17.0], [11.0, 18.0]],
        refused: None,
    });
    out.push(UnderStrip {
        name: "a boss taller than a hollow round",
        body: join(&angle, &laid("1.5", [9.0, 18.0])),
        edges: inner.clone(),
        blends: sizes(&[6.0]),
        inside: Box::new(move |blend, p| filled(blend, p).max(lying(p, 1.5, [0.0, 18.0]))),
        around: floor,
        along: 1,
        window: over,
        refused: None,
    });
    out.push(UnderStrip {
        name: "a bump that a hollow round takes whole",
        body: join(&angle, &rod_at("0.4", "2", LAID, [11.0, 11.0, 15.0])),
        edges: inner,
        blends: sizes(&[10.0]),
        inside: Box::new(filled),
        around: [[10.0, 8.0, 12.0], [15.0, 18.0, 18.0]],
        along: 1,
        window: [[13.0, 17.0], [10.2, 13.0]],
        refused: None,
    });
    out
}

/// What stands closer to an edge than its strip is wide stays, wherever it
/// is: a boss, a rib or a hole, two of them, under one strip or where two or
/// three meet, on a face the strip takes away or under one it fills. Its walls
/// go on to the strip. Walls that do not go on straight refuse, and so does a
/// strip that would have to end on a round wall, a boss that one strip goes
/// round and the next one covers, and a post in a pocket that the strip takes.
/// Nothing is dropped.
#[test]
fn what_stands_under_a_strip_stays() {
    let mut wrong = Vec::new();
    for case in under_strip_cases() {
        for blend in &case.blends {
            let made = under_strip(&case, *blend);
            let right = match case.refused {
                None => made == "right",
                Some(why) => made.starts_with("refused") && made.contains(why),
            };
            if !right {
                wrong.push(format!("{} {blend:?}: {made}", case.name));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A round or bevel changes the body only between its strip and the two faces
/// beside its edge. The check for that fails on the fault it is for: the round
/// of a plate with its boss gone, an angle with its hole filled, and a body
/// with a lump added far from the edge.
#[test]
fn a_round_changes_nothing_outside_its_wedge() {
    let dec = &mut Decider::default();
    let step = StepId::new("strip").unwrap();
    let square = |[a, b]: [[f64; 2]; 2]| [a, [b[0], a[1]], b, [a[0], b[1]]];
    let plate = read(&prism(&square([[0.0, 0.0], [40.0, 40.0]]), [0.0, 30.0]));
    let front = edges_of(&plate, 5, &[0]);
    let boss = rod_at("1", "6", STILL, [20.0, 3.0, 29.0]);
    let with = plate.boolean(&boss, BooleanKind::Unite, dec).unwrap();
    let outline = [
        [0.0, 0.0],
        [40.0, 0.0],
        [40.0, 10.0],
        [10.0, 10.0],
        [10.0, 30.0],
        [0.0, 30.0],
    ];
    let angle = read(&prism(&outline, [0.0, 30.0]));
    let inner = edges_of(&angle, 2, &[3]);
    let hole = rod_at("1.5", "6", LAID, [13.5, 11.0, 15.0]);
    let bored = angle.boolean(&hole, BooleanKind::Subtract, dec).unwrap();
    for blend in [Blend::Round(10.0), Blend::Bevel([10.0, 10.0])] {
        for (plain, part, edges) in [(&plate, &with, &front), (&angle, &bored, &inner)] {
            let right = part.blend(edges, blend, false, &step, dec).unwrap();
            part.blended_within(edges, blend, false, &right, dec)
                .unwrap();
            // The part without what stands under the strip, rounded: what the
            // fault made of the part.
            let bare = plain.blend(edges, blend, false, &step, dec).unwrap();
            let refusal = part
                .blended_within(edges, blend, false, &bare, dec)
                .unwrap_err();
            assert_eq!(refusal.code, "tolerant.check", "{blend:?}");
            assert!(refusal.detail.contains("takes away a face"), "{refusal:?}");
            // A lump far from the edge is no part of a round.
            let lump = tool_solid(&cube(["30", "30", "29"], ["2", "2", "3"]));
            let more = right.boolean(&lump, BooleanKind::Unite, dec).unwrap();
            let refusal = part
                .blended_within(edges, blend, false, &more, dec)
                .unwrap_err();
            assert!(refusal.detail.contains("puts a face"), "{refusal:?}");
        }
    }
}

/// Moves a flat face, found by its name, along its outward normal.
fn moved(solid: &EditSolid, face: &Origin, by: f64) -> Result<EditSolid, String> {
    solid
        .move_flat_face(
            &|own| own == face,
            by,
            &StepId::new("move").unwrap(),
            &mut Decider::default(),
        )
        .map(|made| made.0)
        .map_err(|refusal| refusal.detail)
}

/// The flat face that ends a body in the direction of an axis: the one that
/// takes the end of it along.
fn farthest(part: &EditSolid, axis: usize) -> Origin {
    let end = |body: &EditSolid| body.bounds(&mut Decider::default()).unwrap()[1][axis];
    let to = end(part) + 0.5;
    let mut names = part.origins().map(|all| all[0].clone());
    let goes =
        |face: &Origin| moved(part, face, 0.5).is_ok_and(|made| (end(&made) - to).abs() < 0.02);
    names.find(goes).expect("a flat end")
}

/// How far a move can go, as its refusal says.
fn limit(refusal: &str) -> f64 {
    let (_, most) = refusal.rsplit_once("by ").expect("a limit");
    most.trim_end_matches(" mm").parse().unwrap()
}

/// The roundings round a face go along with it and keep their radius, and those
/// on the walls grow and shrink with them.
#[test]
fn roundings_go_along_with_a_moved_face() {
    let size = [10.0, 8.0, 6.0];
    let solid = read(&blocks(&[[[0.0; 3], size]]));
    let top = solid.origins().nth(5).unwrap()[0].clone();
    let all: EdgeSelection = serde_json::from_value(json!("all")).unwrap();
    let step = StepId::new("strip").unwrap();
    let dec = &mut Decider::default();
    let round = solid
        .blend(&all, Blend::Round(1.0), false, &step, dec)
        .unwrap();
    // A box between two heights with every edge rounded.
    let boxed = |p: [f64; 3], [low, high]: [f64; 2]| {
        let off: [f64; 3] = std::array::from_fn(|k| {
            let [a, b] = if k == 2 { [low, high] } else { [0.0, size[k]] };
            (p[k] - 0.5 * (a + b)).abs() - (0.5 * (b - a) - 1.0)
        });
        let out = off.iter().map(|x| x.max(0.0).powi(2)).sum::<f64>().sqrt();
        1.0 - out - off.iter().copied().fold(f64::MIN, f64::max).min(0.0)
    };
    for (by, faces) in [(0.1, 26), (3.0, 26), (-0.1, 26), (-2.5, 26), (-5.5, 18)] {
        let made = moved(&round, &top, by).unwrap();
        // What is in the box of the new height, less what a low top takes of the
        // roundings below.
        let inside = |p: [f64; 3]| {
            let high = 6.0 + by;
            boxed(p, [0.0, high.max(6.0)]).min(boxed(p, [-9.0, high]))
        };
        let wrong = wrong_place(&made, [[-0.5; 3], [10.5, 8.5, 9.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
        assert_eq!(made.origins().count(), faces, "{by}");
    }
    let refusal = moved(&round, &top, -7.0).err().unwrap();
    assert!((5.8..=6.0).contains(&limit(&refusal)), "{refusal}");
}

/// A boss and a hole that end before the move does go whole, and one that does
/// not is longer or shorter by the move.
#[test]
fn a_moved_face_takes_in_what_ends_on_the_way() {
    let block = read(&blocks(&[[[0.0; 3], [20.0, 16.0, 6.0]]]));
    let top = block.origins().nth(5).unwrap()[0].clone();
    let dec = &mut Decider::default();
    let boss = tool_solid(&rod(["5", "5", "5"], "2", "3"));
    let hole = tool_solid(&rod(["14", "10", "4"], "3/2", "5"));
    let part = block.boolean(&boss, BooleanKind::Unite, dec).unwrap();
    let part = part.boolean(&hole, BooleanKind::Subtract, dec).unwrap();
    for (by, faces) in [(1.0, 10), (3.0, 8), (-1.0, 10), (-3.0, 8)] {
        let made = moved(&part, &top, by).unwrap();
        let high = 6.0 + by;
        let inside = |p: [f64; 3]| {
            let plate = within(p, [0.0; 3], [20.0, 16.0, high]);
            let boss = post(p, [5.0, 5.0], 2.0, [high - 0.5, 8.0]);
            let hole = post(p, [14.0, 10.0], 1.5, [4.0, 20.0]);
            let boss = if high < 8.0 { boss } else { f64::MIN };
            plate.max(boss).min(-hole)
        };
        let wrong = wrong_place(&made, [[-0.5; 3], [20.5, 16.5, 9.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
        assert_eq!(made.origins().count(), faces, "{by}");
    }
}

/// The top of a boss may come down to the ground the boss stands on and no
/// farther: the ground would go with it. The refusal gives the height.
#[test]
fn a_boss_does_not_take_its_ground_with_it() {
    let block = read(&blocks(&[[[0.0; 3], [20.0, 16.0, 6.0]]]));
    let boss = tool_solid(&cube(["5", "5", "5"], ["4", "4", "3"]));
    let dec = &mut Decider::default();
    let part = block.boolean(&boss, BooleanKind::Unite, dec).unwrap();
    let top = farthest(&part, 2);
    let made = moved(&part, &top, -1.0).unwrap();
    let inside = |p: [f64; 3]| {
        within(p, [0.0; 3], [20.0, 16.0, 6.0]).max(within(p, [5.0, 5.0, 5.0], [9.0, 9.0, 7.0]))
    };
    let wrong = wrong_place(&made, [[-0.5; 3], [20.5, 16.5, 8.5]], inside);
    assert!(wrong.is_none(), "{wrong:?}");
    let refusal = moved(&part, &top, -3.0).err().unwrap();
    assert!((1.9..=2.0).contains(&limit(&refusal)), "{refusal}");
}

/// A round end goes on from a flat side without an edge to speak of and never
/// comes to a plane farther out, so the side takes square walls with it.
/// Farther in the plane cuts the round ends.
#[test]
fn a_side_between_round_ends_moves_both_ways() {
    let part = read(&stadium());
    let side = part.origins().nth(3).unwrap()[0].clone();
    let round = |[x, y, z]: [f64; 3]| {
        let out = ((x.abs() - 6.0).max(0.0)).hypot(y);
        (4.0 - out).min(z).min(10.0 - z)
    };
    for by in [0.1, 1.0, -0.1, -1.0] {
        let made = moved(&part, &side, by).unwrap();
        let inside = |p: [f64; 3]| {
            if by > 0.0 {
                round(p).max(within(p, [-6.0, 0.0, 0.0], [6.0, 4.0 + by, 10.0]))
            } else {
                round(p).min(4.0 + by - p[1])
            }
        };
        let wrong = wrong_place(&made, [[-10.5, -4.5, -0.5], [10.5, 5.5, 10.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
    }
}

/// Sides that lean are carried on as they lean, and where they meet the face is
/// gone: the refusal says how far that is.
#[test]
fn leaning_sides_close_over_a_moved_face() {
    let part = read(&prism(
        &[[0.0, 0.0], [20.0, 0.0], [15.0, 10.0], [5.0, 10.0]],
        [0.0, 7.0],
    ));
    let top = part.origins().nth(2).unwrap()[0].clone();
    for by in [0.1, 4.0, -4.0] {
        let made = moved(&part, &top, by).unwrap();
        let inside = |[x, y, z]: [f64; 3]| {
            let lean = (x - 0.5 * y).min(20.0 - x - 0.5 * y) / 1.25f64.sqrt();
            lean.min(y).min(10.0 + by - y).min(z).min(7.0 - z)
        };
        let wrong = wrong_place(&made, [[-0.5; 3], [20.5, 14.5, 7.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
        assert_eq!(made.origins().count(), 6, "{by}");
    }
    let refusal = moved(&part, &top, 12.0).err().unwrap();
    assert!((9.7..=10.0).contains(&limit(&refusal)), "{refusal}");
}

/// A side that is turned from a curve goes on along the curve, as a flat or a
/// spline does, and past the reach of the curve straight on.
#[test]
fn a_turned_side_goes_on_along_its_curve() {
    let dec = &mut Decider::default();
    let mut file = step_file::File::default();
    // From (10, 0) to (8, 10) by the parabola 10 + 8 t - 10 t^2, t = z / 10.
    let row = [[10.0, 0.0, 0.0], [14.0, 0.0, 5.0], [8.0, 0.0, 10.0]].map(|p| file.point(p));
    let curve = file.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
        row[0], row[1], row[2]
    ));
    let (o, z) = (file.point([0.0; 3]), file.direction(step_file::Z));
    let axis = file.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let side = file.add(format!("SURFACE_OF_REVOLUTION('',#{curve},#{axis})"));
    let [low, high] = [(0.0, 10.0), (10.0, 8.0)].map(|(z, r): (f64, f64)| {
        let at = file.vertex([r, 0.0, z]);
        let circle = file.on(
            "CIRCLE",
            [[0.0, 0.0, z], step_file::Z, step_file::X],
            &format!("{r:?}"),
        );
        file.edge(at, at, circle)
    });
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    let top = file.on("PLANE", [[0.0, 0.0, 10.0], step_file::Z, step_file::X], "");
    let faces = [
        file.face(side, &[vec![(low, true)], vec![(high, false)]], true),
        file.face(base, &[vec![(low, false)]], true),
        file.face(top, &[vec![(high, true)]], true),
    ];
    let part = read(&file.solid(&faces));
    let top = part.origins().nth(2).unwrap()[0].clone();
    for by in [1.0, 3.0, 6.5, -1.0] {
        let made = moved(&part, &top, by).unwrap();
        assert_eq!(made.origins().count(), 3, "{by}");
        let inside = |[x, y, z]: [f64; 3]| {
            let t = 0.1 * z;
            let wide = if by > 2.0 && z > 10.0 {
                8.0 - 1.2 * (z - 10.0)
            } else {
                10.0 + 8.0 * t - 10.0 * t * t
            };
            (0.6 * (wide - x.hypot(y))).min(z).min(10.0 + by - z)
        };
        let wrong = wrong_place(&made, [[-13.0, -13.0, -0.5], [13.0, 13.0, 17.0]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
    }
    // The base of a dome: the side goes on below it and still ends at its pole.
    let mut file = step_file::File::default();
    // From (8, 0) to (0, 10) by r = 8 (1 - t) (1 + t), t = z / 10.
    let row = [[8.0, 0.0, 0.0], [8.0, 0.0, 5.0], [0.0, 0.0, 10.0]].map(|p| file.point(p));
    let curve = file.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',2,(#{},#{},#{}),.UNSPECIFIED.,.F.,.F.,(3,3),(0.,1.),.UNSPECIFIED.)",
        row[0], row[1], row[2]
    ));
    let (o, z) = (file.point([0.0; 3]), file.direction(step_file::Z));
    let axis = file.add(format!("AXIS1_PLACEMENT('',#{o},#{z})"));
    let side = file.add(format!("SURFACE_OF_REVOLUTION('',#{curve},#{axis})"));
    let at = file.vertex([8.0, 0.0, 0.0]);
    let circle = file.on("CIRCLE", [[0.0; 3], step_file::Z, step_file::X], "8.0");
    let rim = file.edge(at, at, circle);
    let pole = Some([0.0, 0.0, 10.0]);
    let dome = file.face_closed(side, &[vec![(rim, true)]], pole, true);
    let base = file.on("PLANE", [[0.0; 3], step_file::DOWN, step_file::X], "");
    let faces = [dome, file.face(base, &[vec![(rim, false)]], true)];
    let dome = read(&file.solid(&faces));
    let base = dome.origins().nth(1).unwrap()[0].clone();
    for by in [1.0, -1.0] {
        let made = moved(&dome, &base, by).unwrap();
        let inside = |[x, y, z]: [f64; 3]| {
            let t = 0.1 * z;
            (0.5 * (8.0 * (1.0 - t * t) - x.hypot(y))).min(z + by)
        };
        let wrong = wrong_place(&made, [[-8.5, -8.5, -1.5], [8.5, 8.5, 10.5]], inside);
        assert!(wrong.is_none(), "dome {by}: {wrong:?}");
    }
    // The side comes to its axis 6.67 mm on, and the face can go no farther.
    for by in [7.0, 8.0, 20.0] {
        let refusal = moved(&part, &top, by).err().unwrap();
        assert!((6.5..=6.67).contains(&limit(&refusal)), "{by}: {refusal}");
        // Nor does the check take a wall on its old border from anyone.
        let wall = tool_solid(&rod(["0", "0", "10"], "8", &format!("{by}")));
        let walled = part.boolean(&wall, BooleanKind::Unite, dec).unwrap();
        assert!(
            part.moved_within(&|own| *own == top, by, &walled, dec)
                .is_err()
        );
    }
}

/// A face that its side has closed over is gone, and an upright wall on its old border
/// is no moved face. The check of a moved body says so whoever made the body.
#[test]
fn a_face_that_its_side_closes_over_gets_no_wall() {
    let dec = &mut Decider::default();
    // A cone whose tip would be 8 mm over its top, and a ball that ends 2 mm over it.
    let cone = tool_solid(&cone(UP, ["0", "0", "0"], ["6", "4", "4"]));
    let knife = read(&blocks(&[[[-9.0, -9.0, 3.0], [18.0; 3]]]));
    let cut = tool_solid(&ball(["0", "0", "0"], "5"));
    let cut = cut.boolean(&knife, BooleanKind::Subtract, dec).unwrap();
    let end: Origin = serde_json::from_value(json!({"step": "tool", "role": "end"})).unwrap();
    let flat = knife.origins().nth(4).unwrap()[0].clone();
    for (name, part, top, z, tip) in [("cone", cone, end, "4", 8.0), ("ball", cut, flat, "3", 2.0)]
    {
        assert!(moved(&part, &top, 0.9 * tip).is_ok(), "{name}");
        for by in [1.2 * tip, 3.0 * tip] {
            let refusal = moved(&part, &top, by).err().unwrap();
            let told = limit(&refusal);
            assert!((0.95 * tip..=tip).contains(&told), "{name} {by}: {refusal}");
            let wall = tool_solid(&rod(["0", "0", z], "4", &format!("{by:.1}")));
            let walled = part.boolean(&wall, BooleanKind::Unite, dec).unwrap();
            let told = part.moved_within(&|own| *own == top, by, &walled, dec);
            assert!(told.is_err(), "{name} {by}: a wall was taken for the side");
        }
    }
}

/// The check of a moved face tells a right result from one that did not move,
/// moved half way or too far, or changed somewhere else too.
#[test]
fn a_planted_fault_in_a_moved_body_is_found() {
    let block = read(&blocks(&[[[0.0; 3], [20.0, 16.0, 6.0]]]));
    let top = block.origins().nth(5).unwrap()[0].clone();
    let dec = &mut Decider::default();
    let boss = tool_solid(&rod(["5", "5", "5"], "2", "3"));
    let part = block.boolean(&boss, BooleanKind::Unite, dec).unwrap();
    let hole = tool_solid(&rod(["15", "10", "-1"], "1", "3"));
    for by in [0.5, -0.5] {
        let right = moved(&part, &top, by).unwrap();
        let half = moved(&part, &top, 0.5 * by).unwrap();
        let far = moved(&part, &top, 2.0 * by).unwrap();
        let holed = right.boolean(&hole, BooleanKind::Subtract, dec).unwrap();
        for (name, body, is_right) in [
            ("right", &right, true),
            ("not moved", &part, false),
            ("half way", &half, false),
            ("too far", &far, false),
            ("a hole below", &holed, false),
        ] {
            let told = part.moved_within(&|own| *own == top, by, body, dec);
            assert_eq!(told.is_ok(), is_right, "{by} {name}: {told:?}");
        }
    }
}

/// A bevel round rounded corners goes along with a wall above it, and one flat
/// of it takes the whole strip along.
#[test]
fn a_bevel_goes_round_corners_with_its_walls() {
    // Outward from a rounded rectangle: from its middle, with corners of 2.
    let beside = |p: [f64; 3], half: [f64; 2]| {
        let [a, b] = [p[0].abs() - (half[0] - 2.0), p[1].abs() - (half[1] - 2.0)];
        a.max(0.0).hypot(b.max(0.0)) + a.max(b).min(0.0) - 2.0
    };
    let block = read(&blocks(&[[[-8.0, -6.0, 0.0], [16.0, 12.0, 5.0]]]));
    let dec = &mut Decider::default();
    let names: Vec<Origin> = block.origins().map(|all| all[0].clone()).collect();
    let upright: Vec<Value> = [[0, 2], [0, 3], [1, 2], [1, 3]]
        .iter()
        .map(|[a, b]| json!({"between": [names[*a], names[*b]]}))
        .collect();
    let upright: EdgeSelection = serde_json::from_value(json!(upright)).unwrap();
    let step = StepId::new("round").unwrap();
    let round = block
        .blend(&upright, Blend::Round(2.0), false, &step, dec)
        .unwrap();
    let rim: Vec<Value> = round
        .origins()
        .map(|all| serde_json::to_value(&all[0]).unwrap())
        .filter(|name| *name != serde_json::to_value(&names[5]).unwrap())
        .filter(|name| *name != serde_json::to_value(&names[4]).unwrap())
        .map(|name| json!({"between": [name, names[5]]}))
        .collect();
    let rim: EdgeSelection = serde_json::from_value(json!(rim)).unwrap();
    let step = StepId::new("bevel").unwrap();
    let part = round
        .blend(&rim, Blend::Bevel([1.0, 1.0]), false, &step, dec)
        .unwrap();
    // The wall at x = 8, as it is, out and in.
    for by in [0.0f64, 0.5, -0.5] {
        let made = if by.abs() > 0.0 {
            &moved(&part, &names[1], by).unwrap()
        } else {
            &part
        };
        let inside = |[x, y, z]: [f64; 3]| {
            let out = beside([x - 0.5 * by, y, z], [8.0 + 0.5 * by, 6.0]);
            (-out)
                .min(z)
                .min(5.0 - z)
                .min((4.0 - z - out) * 0.5f64.sqrt())
        };
        let wrong = wrong_place(made, [[-9.0, -7.0, -0.5], [9.0, 7.0, 5.5]], inside);
        assert!(wrong.is_none(), "wall {by}: {wrong:?}");
    }
    // One flat of the bevel, found by where it leaves the body.
    let flats = part
        .origins()
        .filter(|all| format!("{all:?}").contains("bevel"));
    let flats: Vec<Origin> = flats.map(|all| all[0].clone()).collect();
    for by in [0.2, -0.2] {
        let mut tried = 0;
        for flat in &flats {
            let Ok(made) = moved(&part, flat, by) else {
                continue;
            };
            tried += 1;
            let inside = |[x, y, z]: [f64; 3]| {
                let out = beside([x, y, z], [8.0, 6.0]);
                (-out)
                    .min(z)
                    .min(5.0 - z)
                    .min((4.0 - z - out) * 0.5f64.sqrt() + by)
            };
            let wrong = wrong_place(&made, [[-9.0, -7.0, -0.5], [9.0, 7.0, 5.5]], inside);
            assert!(wrong.is_none(), "bevel {by}: {wrong:?}");
        }
        assert!(tried >= 4, "{by}: only {tried} flats of the bevel moved");
    }
}

/// Whatever the ground under a boss is, the boss comes down to it and no
/// farther. The same holds for a groove that is filled up to the land beside it.
#[test]
fn ground_of_any_shape_stays_under_a_boss() {
    let dec = &mut Decider::default();
    let boss = |at, size| tool_solid(&cube(at, size));
    let sloped = |[x, y, z]: [f64; 3]| {
        let slope = (5.0 + 0.1 * x - y) / 1.01f64.sqrt();
        slope.min(x).min(20.0 - x).min(y).min(z).min(16.0 - z)
    };
    let shaft = |p: [f64; 3]| post(p, [0.0; 2], 10.0, [0.0, 40.0]);
    let round = |p: [f64; 3]| 10.0 - p.iter().map(|x| x * x).sum::<f64>().sqrt();
    let slab = [[0.0, 0.0], [20.0, 0.0], [20.0, 7.0], [0.0, 5.0]];
    type Case<'a> = (
        &'a str,
        EditSolid,
        EditSolid,
        &'a dyn Fn([f64; 3]) -> f64,
        [[f64; 3]; 2],
        usize,
        [f64; 3],
    );
    // A boss on its ground, its box, the way its top looks, a move that ends
    // over the ground, how far it is to the highest ground beside the boss, and a
    // move past it.
    let cases: [Case<'_>; 3] = [
        (
            "sloped",
            read(&prism(&slab, [0.0, 16.0])),
            boss(["8", "4", "6"], ["4", "5", "4"]),
            &sloped,
            [[8.0, 4.0, 6.0], [12.0, 9.0, 10.0]],
            1,
            [2.5, 2.8, 3.5],
        ),
        (
            "shaft",
            tool_solid(&rod(["0", "0", "0"], "10", "40")),
            boss(["8", "-2", "18"], ["4", "4", "4"]),
            &shaft,
            [[8.0, -2.0, 18.0], [12.0, 2.0, 22.0]],
            0,
            [1.5, 2.0, 4.0],
        ),
        (
            "ball",
            tool_solid(&ball(["0", "0", "0"], "10")),
            boss(["-2", "-2", "8"], ["4", "4", "4"]),
            &round,
            [[-2.0, -2.0, 8.0], [2.0, 2.0, 12.0]],
            2,
            [2.0, 12.0 - 96f64.sqrt(), 4.0],
        ),
    ];
    for (name, ground, boss, below, [low, high], axis, [short, most, far]) in cases {
        let part = ground.boolean(&boss, BooleanKind::Unite, dec).unwrap();
        let top = farthest(&part, axis);
        let made = moved(&part, &top, -short).unwrap();
        let mut high = high;
        high[axis] -= short;
        let wrong = wrong_place(&made, [[-11.0; 3], [21.0, 13.0, 41.0]], |p| {
            below(p).max(within(p, low, high))
        });
        assert!(wrong.is_none(), "{name}: {wrong:?}");
        let Err(refusal) = moved(&part, &top, -far) else {
            panic!("{name}: the ground went with the boss");
        };
        let told = limit(&refusal);
        assert!(
            (most - 0.1..=most + 1e-3).contains(&told),
            "{name}: {refusal}"
        );
        // All of the ground planed off is no right answer either, whoever gives
        // it.
        high[axis] += short - far;
        let knife: [[f64; 3]; 2] = [
            std::array::from_fn(|k| if k == axis { high[k] } else { -50.0 }),
            [100.0; 3],
        ];
        let planed = part
            .boolean(&read(&blocks(&[knife])), BooleanKind::Subtract, dec)
            .unwrap();
        let told = part.moved_within(&|own| *own == top, -far, &planed, dec);
        assert!(told.is_err(), "{name}");
    }
    // A channel whose floor slopes to both sides of a groove.
    let outline = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 10.0],
        [18.0, 10.0],
        [18.0, 6.0],
        [12.0, 5.4],
        [12.0, 3.0],
        [8.0, 3.0],
        [8.0, 5.0],
        [2.0, 4.4],
        [2.0, 10.0],
        [0.0, 10.0],
    ];
    let part = read(&prism(&outline, [0.0, 16.0]));
    let floor = part.origins().nth(6).unwrap()[0].clone();
    assert!(moved(&part, &floor, 1.5).is_ok());
    let refusal = moved(&part, &floor, 3.0).err().unwrap();
    assert!((1.9..=2.0).contains(&limit(&refusal)), "{refusal}");
}

/// What lies under the sides of the moved face is no ground: the faces of holes
/// and grooves in a side that leans, and a rounding that goes on into the next one
/// round a corner.
#[test]
fn a_side_may_have_holes_and_grooves_and_roundings() {
    let dec = &mut Decider::default();
    // A corner cut off at 45 degrees, between two sides.
    let outline = [
        [0.0, 0.0],
        [20.0, 0.0],
        [20.0, 18.0],
        [18.0, 20.0],
        [0.0, 20.0],
    ];
    let mut part = read(&prism(&outline, [0.0, 10.0]));
    let flat = part.origins().nth(2).unwrap()[0].clone();
    for (at, size) in [
        (["16", "14", "4"], ["6", "2", "2"]),
        (["19", "9", "-1"], ["3", "3", "12"]),
    ] {
        part = part
            .boolean(&tool_solid(&cube(at, size)), BooleanKind::Subtract, dec)
            .unwrap();
    }
    for by in [-1.0, -8.0] {
        let made = moved(&part, &flat, by).unwrap();
        let inside = |p: [f64; 3]| {
            let hole = within(p, [16.0, 14.0, 4.0], [22.0, 16.0, 6.0]);
            let groove = within(p, [19.0, 9.0, -1.0], [22.0, 12.0, 11.0]);
            within(p, [0.0; 3], [20.0, 20.0, 10.0])
                .min(-hole)
                .min(-groove)
                .min((38.0 - p[0] - p[1]) * 0.5f64.sqrt() + by)
        };
        let wrong = wrong_place(&made, [[-0.5; 3], [20.5, 20.5, 10.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
    }
    // A lying rod with a round end: its flat ends on a ring round the corner.
    let ball = tool_solid(&ball(["0", "0", "0"], "5"));
    let rod = tool_solid(&rod(["0", "0", "0"], "5", "20"));
    let part = rod.boolean(&ball, BooleanKind::Unite, dec).unwrap();
    let knife = read(&blocks(&[[[4.0, -9.0, -9.0], [9.0, 18.0, 40.0]]]));
    let part = part.boolean(&knife, BooleanKind::Subtract, dec).unwrap();
    let flat = knife.origins().next().unwrap()[0].clone();
    for by in [-0.5, -3.0] {
        let made = moved(&part, &flat, by).unwrap();
        let inside = |p: [f64; 3]| {
            let round = 5.0 - p.iter().map(|x| x * x).sum::<f64>().sqrt();
            post(p, [0.0; 2], 5.0, [0.0, 20.0])
                .max(round)
                .min(4.0 + by - p[0])
        };
        let wrong = wrong_place(&made, [[-5.5, -5.5, -5.5], [5.5, 5.5, 20.5]], inside);
        assert!(wrong.is_none(), "{by}: {wrong:?}");
    }
}

/// The floor of a pocket goes up until the pocket is gone. Past that the
/// refusal does not say that the block is.
#[test]
fn a_pocket_floor_goes_up_to_the_rim() {
    let dec = &mut Decider::default();
    let block = read(&blocks(&[[[0.0; 3], [20.0, 16.0, 8.0]]]));
    let pocket = tool_solid(&cube(["8", "6", "3"], ["4", "4", "6"]));
    let part = block.boolean(&pocket, BooleanKind::Subtract, dec).unwrap();
    let floor: Origin = serde_json::from_value(json!({"step": "tool", "role": "start"})).unwrap();
    let full = moved(&part, &floor, 5.0).unwrap();
    let whole = |p: [f64; 3]| within(p, [0.0; 3], [20.0, 16.0, 8.0]);
    let wrong = wrong_place(&full, [[-0.5; 3], [20.5, 16.5, 8.5]], whole);
    assert!(wrong.is_none(), "{wrong:?}");
    for by in [6.0, 8.0] {
        let refusal = moved(&part, &floor, by).err().unwrap();
        assert!(!refusal.contains("nothing is left"), "{refusal}");
        assert!((limit(&refusal) - 5.0).abs() < 1e-9, "{refusal}");
    }
}

/// Opens a file for direct edits.
fn direct(bytes: &[u8]) -> DirectSolid {
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let hash = catallax_import::sha256_hex(bytes);
    let opened = open_step(bytes, &hash, &step, Default::default(), dec).unwrap();
    DirectSolid::from_opened(Arc::new(opened), 0, dec).unwrap()
}

/// Moves a face by its key, and checks that no two faces have one key after it.
fn pushed(solid: &DirectSolid, face: &str, by: &str) -> DirectSolid {
    let edit = Edit::OffsetFace {
        face: face.into(),
        distance_mm: Rational::parse(by).unwrap(),
    };
    let dec = &mut Decider::default();
    let made = solid
        .apply(edit, Default::default(), Default::default(), dec)
        .unwrap();
    let mut keys: Vec<&str> = made.faces().iter().map(|face| face.name.as_str()).collect();
    keys.sort_unstable();
    let count = keys.len();
    keys.dedup();
    assert_eq!(keys.len(), count, "{face} by {by}: a key twice in {keys:?}");
    made
}

/// The keys of the flat faces whose corners all have one coordinate.
fn walls_at(solid: &DirectSolid, axis: usize, value: f64) -> Vec<String> {
    let is_there = |face: &&catallax_import::Face| {
        let mut edges = face.loops.iter().flat_map(|row| &row.edges);
        edges.all(|e| (e.start.point[axis].to_f64_nearest() - value).abs() < 1e-6)
    };
    let flat =
        |face: &&catallax_import::Face| matches!(face.surface, catallax_import::Surface::Plane(_));
    let faces = solid.faces().iter().filter(flat).filter(is_there);
    faces.map(|face| face.name.clone()).collect()
}

/// A person who moves a face twice moves the same face twice. The walls it takes
/// with it are new faces with keys of their own.
#[test]
fn a_moved_face_keeps_its_key() {
    let part = direct(&stadium());
    let [side] = &walls_at(&part, 1, 4.0)[..] else {
        panic!("one side at y = 4");
    };
    let once = pushed(&part, side, "1");
    assert_eq!(walls_at(&once, 1, 5.0), std::slice::from_ref(side));
    for x in [-6.0, 6.0] {
        let [wall] = &walls_at(&once, 0, x)[..] else {
            panic!("one wall at x = {x}");
        };
        assert!(part.faces().iter().all(|face| face.name != *wall), "{wall}");
    }
    let twice = pushed(&once, side, "1");
    assert_eq!(walls_at(&twice, 1, 6.0), std::slice::from_ref(side));
    let stated = twice.stated().unwrap();
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let body = EditSolid::of_opened(&stated.opened, &step, None, dec).unwrap();
    let inside = |p: [f64; 3]| {
        let out = ((p[0].abs() - 6.0).max(0.0)).hypot(p[1]);
        let round = (4.0 - out).min(p[2]).min(10.0 - p[2]);
        round.max(within(p, [-6.0, 0.0, 0.0], [6.0, 6.0, 10.0]))
    };
    let wrong = wrong_place(&body, [[-10.5, -4.5, -0.5], [10.5, 6.5, 10.5]], inside);
    assert!(wrong.is_none(), "{wrong:?}");
}

/// Faces that are parted by one move after another never come to share a key.
#[test]
fn parted_faces_have_keys_of_their_own() {
    let dec = &mut Decider::default();
    let mut part = read(&blocks(&[[[0.0; 3], [40.0, 20.0, 10.0]]]));
    for x in ["20", "8"] {
        let pocket = tool_solid(&cube([x, "5", "6"], ["3", "10", "5"]));
        part = part.boolean(&pocket, BooleanKind::Subtract, dec).unwrap();
    }
    let mut part = direct(&part.publish(dec).unwrap().bytes);
    let walls = [20.0, 23.0, 8.0, 11.0].map(|x| walls_at(&part, 0, x));
    for wall in walls {
        let [wall] = &wall[..] else {
            panic!("one wall of a pocket");
        };
        part = pushed(&part, wall, "-6");
    }
}

/// The search for a refused move's distance starts after the first whole check,
/// so it still finds as much as main did on these three public parts.
#[test]
fn a_refused_move_offers_main_distance() {
    let cases: [(&[u8], &str, &str, f64); 3] = [
        (
            include_bytes!("fixtures/refusal/lift-plate.step"),
            "#1324",
            "-78.620",
            2.2,
        ),
        (
            include_bytes!("fixtures/refusal/feather-blade.step"),
            "#1541",
            "-46.629",
            43.7,
        ),
        (
            include_bytes!("fixtures/refusal/valve-panel.step"),
            "#1405",
            "0.53",
            0.513,
        ),
    ];
    for (bytes, face, by, main) in cases {
        let solid = direct(bytes);
        let asked = Rational::parse(by).unwrap();
        let edit = |distance_mm| Edit::OffsetFace {
            face: face.into(),
            distance_mm,
        };
        let dec = &mut Decider::default();
        let refusal = solid
            .clone()
            .apply(
                edit(asked.clone()),
                Default::default(),
                Default::default(),
                dec,
            )
            .unwrap_err();
        let catallax_import::numerical::ImportError::Numerical(refusal) = refusal else {
            panic!("{refusal:?}");
        };
        assert_eq!(
            refusal.code, "direct.move-face",
            "{face} by {by}: {refusal:?}"
        );
        let offered = limit(&refusal.detail);
        assert!(
            offered + 1e-9 >= main,
            "{face} by {by}: offered {offered}, main {main}: {}",
            refusal.detail
        );
        let signed = if by.starts_with('-') {
            -offered
        } else {
            offered
        };
        let made = solid.apply(
            edit(Rational::parse(&format!("{signed}")).unwrap()),
            Default::default(),
            Default::default(),
            dec,
        );
        assert!(made.is_ok(), "{face} by {signed}: {made:?}");
    }
}

/// Every distance that a refusal offers has a result, and every refusal has the
/// one code that a caller knows. The parts are blocks with bosses, pockets and
/// holes at random places, some with an edge rounded or bevelled.
#[test]
fn a_distance_that_a_refusal_offers_works() {
    const PARTS: usize = 12;
    let dec = &mut Decider::default();
    let (mut offered, mut wrong) = (0, Vec::new());
    for seed in [5, 91] {
        let random = &mut Random(seed);
        for part in 0..PARTS {
            let Some((solid, told)) = random_part(random) else {
                continue;
            };
            // A strip between two faces of one name has none.
            let named = solid.origins().filter_map(|all| all.first().cloned());
            let names: Vec<Origin> = named.collect();
            for _ in 0..6 {
                let face = &names[random.whole(0, names.len() as i32 - 1) as usize];
                let size = [0.1, 0.5, 1.0, 2.5, 5.0, 11.0][random.whole(0, 5) as usize];
                let by = if random.whole(0, 1) == 0 { size } else { -size };
                let step = StepId::new("move").unwrap();
                let mut go = |by: f64| solid.move_flat_face(&|own| own == face, by, &step, dec);
                let Err(refusal) = go(by) else { continue };
                let what = format!("{seed}/{part} {told}{face:?} by {by}: {refusal:?}");
                if refusal.code != "direct.move-face" {
                    wrong.push(what);
                } else if refusal.detail.contains("it can move") {
                    offered += 1;
                    if let Err(again) = go(limit(&refusal.detail) * by.signum()) {
                        wrong.push(format!("{what}, then {again:?}"));
                    }
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{} of {offered}: {wrong:#?}", wrong.len());
    assert!(offered >= PARTS / 2, "only {offered} distances offered");
}

/// A block with a few things on it and in it, and what they are.
fn random_part(random: &mut Random) -> Option<(EditSolid, String)> {
    let dec = &mut Decider::default();
    let mut solid = tool_solid(&cube(["0", "0", "0"], ["24", "18", "8"]));
    let mut told = String::new();
    for _ in 0..random.whole(1, 4) {
        let (x, y) = (random.whole(-2, 20), random.whole(-2, 14));
        let (w, d, h) = (random.whole(2, 9), random.whole(2, 9), random.whole(2, 7));
        let s = |v: i32| v.to_string();
        let middle = [s(x + 3), s(y + 3)];
        let [mx, my] = [&*middle[0], &*middle[1]];
        let (tool, kind, text) = match random.whole(0, 4) {
            0 => (
                cube([&s(x), &s(y), "7"], [&s(w), &s(d), &s(h)]),
                BooleanKind::Unite,
                "block",
            ),
            1 => (
                rod([mx, my, "7"], &s(w / 2 + 1), &s(h)),
                BooleanKind::Unite,
                "rod",
            ),
            2 => (
                cube([&s(x), &s(y), &s(8 - h)], [&s(w), &s(d), &s(h + 3)]),
                BooleanKind::Subtract,
                "pocket",
            ),
            3 => (
                rod([mx, my, &s(8 - h)], &s(w / 3 + 1), "20"),
                BooleanKind::Subtract,
                "hole",
            ),
            _ => (
                cone(UP, [mx, my, "7"], [&s(w / 2 + 2), "1", &s(h)]),
                BooleanKind::Unite,
                "cone",
            ),
        };
        solid = solid.boolean(&tool_solid(&tool), kind, dec).ok()?;
        told += &format!("{text} at {x},{y} of {w}x{d}x{h}; ");
    }
    if random.whole(0, 2) > 0 {
        let count = solid.origins().count();
        let (a, b) = (
            random.whole(0, count as i32 - 1) as usize,
            random.whole(0, count as i32 - 1) as usize,
        );
        let blend = if random.whole(0, 1) == 0 {
            Blend::Round(0.7)
        } else {
            Blend::Bevel([0.7, 0.7])
        };
        let step = StepId::new("strip").unwrap();
        for k in 0..20 {
            let (a, b) = ((a + k) % count, (b + 3 * k) % count);
            if a == b {
                continue;
            }
            let edge = edges_of(&solid, a, &[b]);
            if let Ok(made) = solid.blend(&edge, blend, false, &step, dec) {
                solid = made;
                told += &format!("{blend:?} between faces {a} and {b}; ");
                break;
            }
        }
    }
    Some((solid, told))
}

/// A hole that is drilled into a plate with corners 0.000003 mm off gives what the
/// same hole cut with a rod gives. The rim of a drilled hole that touches the side
/// is two arcs of one circle between the same two corners. That is not one line
/// walked out and back, and the rim is a boundary of its own. The corners are loose
/// and the side is not: past it by a millionth of a millimetre the hole breaks through.
#[test]
fn a_drilled_hole_beside_the_side_of_a_plate_is_as_one_cut_with_a_rod() {
    let plate = part(include_bytes!(
        "../../catallax-import/tests/fixtures/plate-loose-corners.step"
    ));
    for (at, builds) in [
        ("3.6999999", true),
        ("3.7", true),
        ("3.70000003", false),
        ("3.700001", true),
        ("3.70001", true),
    ] {
        let drilled = [
            json!({"id": "cut", "op": "hole", "target": "part", "diameter": "8",
            "depth": "through", "tip": "flat",
            "at": [{"id": "a", "point": ["56.7", at, "13.9"], "direction": ["-1", "0", "0"]}]}),
        ];
        let along =
            json!({"rotation": ["1", "-1", "-1", "1"], "translation": ["56.7", at, "13.9"]});
        let cut = [
            json!({"id": "tool", "op": "cylinder", "radius": "4", "height": "30", "pose": along}),
            boolean("cut", "subtract", "part", "tool"),
        ];
        for (name, steps) in [("drilled", &drilled[..]), ("cut", &cut[..])] {
            match plate.build(steps).0 {
                Ok(EvaluationOutcome::Model(made)) if made.opened().is_some() => {
                    assert!(builds, "{name} at {at} builds");
                    assert!((volume(&made) - 22_554.867).abs() < 5.0, "{name} at {at}");
                }
                Ok(other) => panic!("{name} at {at}: {other:?}"),
                Err(why) => {
                    assert!(!builds, "{name} at {at}: {why:?}");
                    assert!(
                        why.to_string().contains("lies outside"),
                        "{name} at {at}: {why:?}"
                    );
                }
            }
        }
    }
}

/// A bore or a tapered hole that touches the side of a plate builds. One that is
/// past the side by less than the two are known to is taken to touch it, and as
/// written it lies outside its own face: OpenCASCADE reads the bore as a rod
/// added to the plate. Such a result is refused. One that breaks through is not.
#[test]
fn a_hole_a_hair_past_the_side_of_a_plate_is_not_written() {
    let plate = read(&blocks(&[[[0.0; 3], [60.0, 40.0, 10.0]]]));
    let dec = &mut Decider::default();
    for (at, builds) in [
        ("3", true),
        ("30000001/10000000", true),
        // A hair that rounding leaves: the side is written out to where the bore reaches.
        ("2999999999/1000000000", true),
        ("299999999/100000000", false),
        ("2999999/1000000", true),
    ] {
        let bore = tool_solid(&rod(["20", at, "-1"], "3", "12"));
        let taper = tool_solid(&cone(UP, ["20", at, "0"], ["3", "1", "5"]));
        for (name, tool) in [("bore", bore), ("taper", taper)] {
            let made = plate.boolean(&tool, BooleanKind::Subtract, dec);
            match made {
                Ok(_) => assert!(builds, "{name} at {at} builds"),
                Err(why) => {
                    assert!(!builds, "{name} at {at}: {why:?}");
                    assert!(
                        why.detail.contains("lies outside"),
                        "{name} at {at}: {why:?}"
                    );
                }
            }
        }
    }
}

/// A wall of no thickness holds nothing together. A bore as wide as its block,
/// a row of bores that together are, and a slot that leaves a body only its
/// contact with an older bore each make two pieces. A bore that touches one wall
/// leaves one piece, and says where it touches, whatever edge ran along the
/// contact before.
#[test]
fn a_body_falls_apart_where_only_a_contact_holds_it() {
    use std::f64::consts::PI;
    let dec = &mut Decider::default();
    let plate = |high: f64| {
        let outline = [[0.0, 0.0], [30.0, 0.0], [30.0, 16.0], [0.0, 16.0]];
        read(&prism(&outline, [0.0, high]))
    };
    let bore = |radius: &str, at: [f64; 2]| rod_at(radius, "20", STILL, [at[0], at[1], -5.0]);
    let box_at = |low: [i32; 3], size: [i32; 3]| tool_solid(&block("tool", low, size));
    for (name, tools, pieces, taken) in [
        (
            "as wide as the block",
            vec![bore("8", [15.0, 8.0])],
            2,
            64.0 * PI,
        ),
        (
            "two bores side by side",
            vec![bore("4", [15.0, 4.0]), bore("4", [15.0, 12.0])],
            2,
            32.0 * PI,
        ),
        (
            "a bore, then a slot",
            vec![bore("4", [15.0, 4.0]), box_at([13, 4, -1], [4, 13, 12])],
            2,
            16.0 * PI + 48.0 - under_slot(),
        ),
        (
            "against one wall",
            vec![bore("4", [15.0, 4.0])],
            1,
            16.0 * PI,
        ),
        (
            "against an older bore",
            vec![bore("3", [10.0, 8.0]), bore("3", [16.0, 8.0])],
            1,
            18.0 * PI,
        ),
    ] {
        let mut body = plate(10.0);
        for tool in &tools {
            body = body
                .boolean(tool, BooleanKind::Subtract, dec)
                .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        }
        let made = body
            .publish(dec)
            .unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(made.opened.bodies().len(), pieces, "{name}");
        assert!(!made.touches.is_empty(), "{name}");
        let volume = volume_of(&body, 160);
        let expected = 10.0 * (480.0 - taken);
        assert!(
            (volume / expected - 1.0).abs() < 2e-3,
            "{name}: {volume}, not {expected}"
        );
    }
}

/// The part of a slot 4 wide from the middle of a bore 8 across that the bore
/// took before.
fn under_slot() -> f64 {
    2.0 * (0.5 * 2.0 * 12f64.sqrt() + 8.0 * 0.5f64.asin())
}

/// A strip that rests nowhere on a wall beside its edge is wider than that wall
/// and is refused, by the code the exact way has for it. It may come to the
/// wall's far border, and a hole in the wall may take part of its contact away.
#[test]
fn a_strip_wider_than_the_wall_beside_its_edge_is_refused() {
    let dec = &mut Decider::default();
    let step = StepId::new("strip").unwrap();
    let plate = prism(
        &[[0.0, 0.0], [30.0, 0.0], [30.0, 16.0], [0.0, 16.0]],
        [0.0, 6.0],
    );
    // The wall x = 16 stands 6 high over a ledge, and x = 26 over a slope.
    let outline = [
        [0.0, 0.0],
        [30.0, 0.0],
        [30.0, 5.0],
        [16.0, 5.0],
        [16.0, 11.0],
        [0.0, 11.0],
    ];
    let ledge = prism(&outline, [0.0, 20.0]);
    let slope = [
        [0.0, 0.0],
        [20.0, 0.0],
        [26.0, 6.0],
        [26.0, 12.0],
        [0.0, 12.0],
    ];
    let slope = prism(&slope, [0.0, 20.0]);
    let drilled = read(&plate)
        .boolean(
            &rod_at("1", "8", LAID, [15.0, 4.0, 3.0]),
            BooleanKind::Subtract,
            dec,
        )
        .unwrap();
    for (name, body, face, other, size, fits) in [
        ("plate", read(&plate), 5, 0, 5.0, true),
        ("plate", read(&plate), 5, 0, 6.0, true),
        ("plate", read(&plate), 5, 0, 6.001, false),
        ("plate", read(&plate), 5, 0, 9.0, false),
        ("ledge", read(&ledge), 3, 4, 5.0, true),
        ("ledge", read(&ledge), 3, 4, 7.0, false),
        ("slope", read(&slope), 2, 3, 5.0, true),
        ("slope", read(&slope), 2, 3, 7.0, false),
        ("over a hole in the wall", drilled, 5, 0, 3.0, true),
    ] {
        let edges = edges_of(&body, face, &[other]);
        for blend in [Blend::Round(size), Blend::Bevel([size, size])] {
            let made = body.blend(&edges, blend, false, &step, dec);
            let code = match blend {
                Blend::Round(_) | Blend::Curvature { .. } => "fillet.radius-too-large",
                Blend::Bevel(_) => "chamfer.tolerant-clearance",
            };
            match made {
                Ok(_) => assert!(fits, "{name}: {blend:?} is wider than the wall"),
                Err(refusal) => {
                    assert!(!fits, "{name}: {blend:?}: {refusal:?}");
                    assert_eq!(refusal.code, code, "{name}: {blend:?}: {refusal:?}");
                }
            }
        }
    }
}
/// The solid of a file can be read with what opening the file leaves, whatever the
/// allowance was.
#[test]
fn a_file_is_read_with_what_opening_it_leaves() {
    let step = StepId::new("part").unwrap();
    let mut wrong = Vec::new();
    for (name, bytes) in [
        ("a bored block", NUMERICAL),
        ("a bored block with a split rim", SAMPLED),
        ("a spline ball", SPLINE_BALL),
    ] {
        let sha256 = catallax_import::sha256_hex(bytes);
        let open = |limit: u64| {
            with_operation_budget(limit, || {
                let dec = &mut Decider::default();
                let opened = open_step(bytes, &sha256, &step, Default::default(), dec).unwrap();
                let spent = catallax_numbers::current_operation_work().used;
                let read = EditSolid::of_opened(&opened, &step, None, dec).map(|_| ());
                (opened, spent, read)
            })
        };
        let ((whole, ..), _) = open(20_000_000);
        let solid = whole.native_admission_work_used();
        let least = whole.read_work_used() + 2 * solid + 100;
        for extra in [0, solid / 2, 2 * solid, 5 * solid, 20 * solid] {
            let limit = least + extra;
            let ((_, spent, read), work) = open(limit);
            if read.is_err() || work.exhausted {
                wrong.push(format!("{name}: {spent} of {limit} spent, then {read:?}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// The IGES of a part with a loose corner, of sealed hollows and of a ball of splines
/// with no edge of its own come back through the tolerant opening as the same solid, and
/// are the same part when they are saved again.
#[test]
fn a_tolerant_iges_opens_again_as_its_solid() {
    use catallax_import::tolerant::edit::{IgesAppearance, write_iges};
    let pi = std::f64::consts::PI;
    let loose = part(tube([10.0, 6.0], 2).leak());
    let block = part(NUMERICAL);
    let hollow = block.tolerant(
        "hollow",
        &[json!({"id": "hollow", "op": "shell", "body": "part", "thickness": "1", "open": []})],
    );
    let ball = part(SPLINE_BALL);
    let shell = ball.tolerant(
        "hollow",
        &[json!({"id": "hollow", "op": "shell", "body": "part", "thickness": "1", "open": []})],
    );
    // A tube, the block with its bore and a wall of 1 mm left all round, and a ball.
    // The tube's corner is 0.002 mm off, and an edit counts a tenth more for a gap
    // that was measured at some places.
    for (opened, shells, expected, stated) in [
        (loose.opened.as_ref(), 1, 512.0 * pi, 0.002..0.00221),
        (hollow.opened().unwrap(), 2, 912.0 + 10.0 * pi, STATED),
        (ball.opened.as_ref(), 1, 4.0 / 3.0 * 343.0 * pi, 0.0..1e-6),
        (
            shell.opened().unwrap(),
            2,
            4.0 / 3.0 * 127.0 * pi,
            0.0..1e-6,
        ),
    ] {
        let mut file = Vec::new();
        let report = write_iges(
            opened,
            &IgesAppearance::default(),
            &mut Decider::default(),
            &mut file,
        )
        .unwrap();
        assert!(
            stated.contains(&report.resolution.to_f64_nearest()),
            "{report:?}"
        );
        assert_eq!(
            catallax_import::read_iges(&file).unwrap().solids[0]
                .shells()
                .count(),
            shells
        );
        let step = catallax_import::iges_solids_as_step(&file).unwrap();
        let back = open_step(
            &step,
            &catallax_import::sha256_hex(&step),
            &StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let (weight, _) = weigh_opened(&back, 0, 1e-9, &mut Decider::default()).unwrap();
        // The loose corner moves the tube's volume by less than its gap over
        // its whole boundary.
        assert!(
            (weight.volume.value - expected).abs() < 0.002 * 1000.0,
            "{expected}: {weight:?}"
        );
        // Saved once more it has as many entities of each kind.
        let mut again = Vec::new();
        let appearance = IgesAppearance::default();
        write_iges(&back, &appearance, &mut Decider::default(), &mut again).unwrap();
        let [first, second] = [&file, &again].map(|file| {
            let mut kinds = std::collections::BTreeMap::<String, usize>::new();
            for line in std::str::from_utf8(file).unwrap().lines() {
                if line.as_bytes().get(72) == Some(&b'D') {
                    *kinds.entry(line[..8].trim().to_owned()).or_default() += 1;
                }
            }
            kinds
        });
        assert_eq!(first, second, "{expected}");
    }
}

/// A STEP file of an exact part turned in space, with every digit of its places and few of
/// its directions.
fn turned_file(steps: &[Value], turn: [f64; 4], digits: usize) -> Vec<u8> {
    let recipe = json!({
        "format": "catallax-recipe/6", "name": "part",
        "result": steps.last().unwrap()["id"], "steps": steps,
    });
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    let mut bytes = Vec::new();
    let options = Default::default();
    catallax_step::write_step(&built.model, &[built.result], &options, dec, &mut bytes).unwrap();
    let size = turn.iter().map(|x| x * x).sum::<f64>().sqrt();
    let [w, x, y, z] = turn.map(|x| x / size);
    let rows = [
        [
            1.0 - 2.0 * (y * y + z * z),
            2.0 * (x * y - w * z),
            2.0 * (x * z + w * y),
        ],
        [
            2.0 * (x * y + w * z),
            1.0 - 2.0 * (x * x + z * z),
            2.0 * (y * z - w * x),
        ],
        [
            2.0 * (x * z - w * y),
            2.0 * (y * z + w * x),
            1.0 - 2.0 * (x * x + y * y),
        ],
    ];
    let mut out = String::new();
    for line in String::from_utf8(bytes).unwrap().lines() {
        let direction = line.contains("=DIRECTION(");
        if !direction && !line.contains("=CARTESIAN_POINT(") {
            out += line;
            out.push('\n');
            continue;
        }
        let (head, rest) = line.rsplit_once('(').unwrap();
        let (own, tail) = rest.split_once(')').unwrap();
        let own: Vec<f64> = own.split(',').map(|x| x.parse().unwrap()).collect();
        let length = own.iter().map(|x| x * x).sum::<f64>().sqrt();
        let new = rows.map(|row| {
            let sum: f64 = row.iter().zip(&own).map(|(a, b)| a * b).sum();
            if direction {
                format!("{:.digits$}", sum / length)
            } else {
                format!("{:?}", sum + 7.3)
            }
        });
        out += &format!("{head}({}){tail}\n", new.join(","));
    }
    out.into_bytes()
}

/// A slot just above the floor of a pocket, one just below the top, and two pockets with
/// next to nothing between them, in a plate turned in space. Its corners are written to
/// every digit and its directions to four, so its flats and its lines lean from the
/// corners by more than there is room. The corners say on which side of each other things
/// are, and what is saved opens again.
#[test]
fn what_is_a_hair_apart_stays_so_whatever_its_directions_say() {
    let block = |id: &str, at: [f64; 3], size: [f64; 3]| {
        let text = |x: f64| format!("{x:.6}");
        json!({"id": id, "op": "block", "size": size.map(text), "pose": {
            "rotation": ["1", "0", "0", "0"], "translation": at.map(text)}})
    };
    let open = |bytes: &[u8]| {
        let (sha, step) = (
            catallax_import::sha256_hex(bytes),
            StepId::new("part").unwrap(),
        );
        let dec = &mut Decider::default();
        open_step(bytes, &sha, &step, Default::default(), dec).unwrap()
    };
    let mut moved = 0;
    for d in [1e-6, 1e-5, 1e-4] {
        let floor = ([10.0, 8.0, 8.0], [20.0, 14.0, 12.0]);
        let ways = [
            (
                "a slot over a floor",
                [floor, ([15.0, 0.0, 8.0 + d], [8.0, 30.0, 5.0 - d])],
                20.0 * 14.0 * 12.0 + 8.0 * (5.0 - d) * 16.0,
            ),
            (
                "a slot under the top",
                [floor, ([15.0, 0.0, 12.0], [8.0, 30.0, 8.0 - d])],
                20.0 * 14.0 * 12.0 + 8.0 * (8.0 - d) * 16.0,
            ),
            (
                "pockets side by side",
                [
                    ([5.0, 5.0, 10.0], [10.0, 20.0, 10.0]),
                    ([15.0 + d, 5.0 + d, 12.0], [10.0 - d, 20.0 - 2.0 * d, 8.0]),
                ],
                10.0 * 20.0 * 10.0 + (10.0 - d) * (20.0 - 2.0 * d) * 8.0,
            ),
        ];
        for (name, tools, gone) in ways {
            let mut steps = vec![block("plate", [0.0; 3], [40.0, 30.0, 20.0])];
            for (k, (at, size)) in tools.into_iter().enumerate() {
                let (tool, part) = (format!("tool-{k}"), steps.last().unwrap()["id"].clone());
                steps.push(block(&tool, at, size));
                steps.push(boolean(
                    &format!("cut-{k}"),
                    "subtract",
                    part.as_str().unwrap(),
                    &tool,
                ));
            }
            for turn in [
                [4.0, 1.0, 2.0, 3.0],
                [5.0, 1.0, 3.0, -2.0],
                [11.0, 0.3, -0.7, 0.9],
            ] {
                let name = format!("{name}, {d} mm, {turn:?}");
                let opened = open(&turned_file(&steps, turn, 4));
                let volume = 40.0 * 30.0 * 20.0 - gone;
                let holds = |opened: &OpenedStep| {
                    let of = &opened.bodies()[0];
                    assert_eq!(of.tier(), Tier::TolerantSolid, "{name}: {of:?}");
                    let dec = &mut Decider::default();
                    let weight = weigh_opened(opened, 0, 1e-9, dec).unwrap().0.volume;
                    // Its flats lean by 0.00005, over a part of 50 mm.
                    let off = (weight.value - volume).abs();
                    assert!(off <= weight.error && off < 10.0, "{name}: {weight:?}");
                };
                holds(&opened);
                moved += opened.bodies()[0].changes().len();
                let copy = write_opened(&opened, 0, &mut Decider::default()).unwrap();
                holds(&open(&copy.bytes));
            }
        }
    }
    // Where that leaves them on their own side, the corners go where their flats meet.
    assert!(moved > 0);
}

/// Three quarters of a cone, 12 mm wide and 25 high, cut 0.00001 mm beside its seam. Two
/// corners stand on its rim there, and one of them is written 0.003 mm off, past the
/// other. The arc between them is next to nothing, and no whole turn more.
#[test]
fn corners_that_pass_each_other_on_a_rim_add_no_turn() {
    let part = part(include_bytes!("fixtures/cone-corner-past-its-seam.step"));
    let volume = std::f64::consts::PI * 144.0 * 25.0 / 3.0 * 0.75;
    assert_eq!(part.opened.bodies()[0].tier(), Tier::TolerantSolid);
    let copy = write_opened(&part.opened, 0, &mut Decider::default()).unwrap();
    let copy = copy.bytes;
    let dec = &mut Decider::default();
    let (sha, step) = (
        catallax_import::sha256_hex(&copy),
        StepId::new("part").unwrap(),
    );
    let again = open_step(&copy, &sha, &step, Default::default(), dec).unwrap();
    for opened in [&part.opened, &again] {
        let weight = weigh_opened(opened, 0, 1e-9, dec).unwrap().0.volume;
        let off = (weight.value - volume).abs();
        assert!(off <= weight.error && off < 5.0, "{weight:?} for {volume}");
    }
}

/// A U block turned in space, its corners written to every digit and the directions of
/// its flats and edges to five. So its pocket floor leans from the floor's own corners
/// by up to 0.0002 mm. A tool whose side goes through those corners cuts it all the same.
#[test]
fn a_cut_may_be_level_with_a_flat_written_to_few_digits() {
    let part = part(include_bytes!("fixtures/u-block-5-digit-axes.step"));
    // One corner is where the file has its three flats start.
    let placed: Vec<f64> = (part.opened.bodies()[0].changes().iter())
        .map(|change| match change {
            Change::CornerPlaced {
                distance_upper_mm, ..
            } => Rational::parse(distance_upper_mm).unwrap().to_f64_nearest(),
            other => panic!("{other:?}"),
        })
        .collect();
    assert_eq!(placed.len(), 15);
    assert!(placed.iter().all(|far| *far < 3e-4), "{placed:?}");
    // The edges go with their corners, so nothing is off its flats any more. How far that
    // took the corners is told with the gaps of their edges.
    let gaps = part.opened.gaps(0).unwrap().iter();
    let known = gaps.filter_map(|edge| edge.corner).map(|gap| gap.gap_mm);
    let known = known.fold(0.0, f64::max);
    assert!(placed.iter().all(|far| *far <= known));
    let again = |bytes: &[u8]| {
        let (sha, step) = (
            catallax_import::sha256_hex(bytes),
            StepId::new("again").unwrap(),
        );
        let dec = &mut Decider::default();
        open_step(bytes, &sha, &step, Default::default(), dec).unwrap()
    };
    let holds = |name: &str, opened: &OpenedStep, drawn: f64| {
        let (weight, _) = weigh_opened(opened, 0, 1e-9, &mut Decider::default()).unwrap();
        let found = weight.volume;
        assert!(
            (found.value - drawn).abs() <= found.error && found.error < 3.0,
            "{name}: {found:?} for {drawn}"
        );
        assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid, "{name}");
    };
    let drawn = 30.0 * 40.0 * 20.0 - 30.0 * 16.0 * 14.0;
    holds("opened", &part.opened, drawn);
    let tool = |at: [&str; 3]| {
        json!({"id": "tool", "op": "block", "size": ["200", "200", "200"], "pose": {
            "rotation": ["1", "0.39952486286338", "-0.12852536154201", "-0.05134907744454"],
            "translation": at,
        }})
    };
    let over = tool([
        "-66.567174765604449",
        "-71.345727802420839",
        "-74.12508290792961",
    ]);
    let under = tool([
        "-15.99246212192454",
        "61.98760553091288",
        "-214.3549679653999",
    ]);
    // The block is 30 by 40 by 20 mm, and the pocket 14 deep and 16 wide.
    let (walls, floor) = ((30.0 * 40.0 - 30.0 * 16.0) * 14.0, 30.0 * 40.0 * 6.0);
    for (name, tool, kind, expected) in [
        ("keep the walls", &over, "intersect", walls),
        ("take the walls off", &over, "subtract", floor),
        ("keep the floor", &under, "intersect", floor),
        ("take the floor off", &under, "subtract", walls),
    ] {
        let steps = [tool.clone(), boolean("cut", kind, "part", "tool")];
        let result = part.tolerant(name, &steps);
        assert_eq!(open_edges(&result), 0, "{name}");
        // The floor leans by 0.0002 mm over 480 square millimetres.
        let found = volume(&result);
        assert!((found - expected).abs() < 0.3, "{name}: {found}");
        holds(name, result.opened().unwrap(), expected);
        holds(name, &again(result.step_bytes().unwrap()), expected);
    }
    // A copy of the part as it was opened knows it too, though its own corners are where
    // its flats meet.
    let copy = write_opened(&part.opened, 0, &mut Decider::default()).unwrap();
    holds("a copy", &again(&copy.bytes), drawn);
    // The same with the plane of the floor alone.
    for (keep, expected) in [("above", walls), ("below", floor)] {
        let split = json!({"id": "cut", "op": "split", "target": "part",
            "plane": over["pose"], "keep": keep});
        let result = part.tolerant(keep, &[split]);
        assert_eq!(open_edges(&result), 0, "{keep}");
        let found = volume(&result);
        assert!((found - expected).abs() < 0.3, "{keep}: {found}");
    }
}

/// A block of 30 by 20 by 8 mm with an upright hole or pocket that starts 3 mm
/// from one long side, turned in space and written to so many digits: its file,
/// the edge along that side, and the way back from a place in it.
fn beside_a_hole(square: bool, digits: Option<usize>) -> (Vec<u8>, EdgeSelection) {
    let dec = &mut Decider::default();
    let made = json!({"id": "tool", "op": "block", "size": ["30", "20", "8"],
        "pose": turned(UP, ["-15", "-20", "-8"])});
    let hole = if square {
        json!({"id": "tool", "op": "block", "size": ["6", "5", "4"],
            "pose": turned(UP, ["-3", "-8", "-3"])})
    } else {
        rod(["0", "-5", "-9"], "2", "10")
    };
    let part = tool_solid(&made)
        .boolean(&tool_solid(&hole), BooleanKind::Subtract, dec)
        .unwrap()
        .placed(leant(), AWAY, &Clone::clone);
    let written = part.publish(dec).unwrap();
    let sides = [json!("end"), json!({"side": {"segment": "y_max"}})].map(|role| {
        let face = json!({"step": "tool", "role": role});
        let named = |all: &Vec<Origin>| {
            all.iter()
                .any(|own| serde_json::to_value(own).unwrap() == face)
        };
        let (key, _) = written.origins.iter().find(|(_, all)| named(all)).unwrap();
        json!({"step": "part", "role": {"imported": {"key": key}}})
    });
    let edge = serde_json::from_value(json!([{"between": sides}])).unwrap();
    let bytes = match digits {
        Some(digits) => to_digits(written.bytes, digits, &["CARTESIAN_POINT(", "DIRECTION("]),
        None => written.bytes,
    };
    (bytes, edge)
}

/// A file with the numbers of these entities written to so many decimals.
fn to_digits(bytes: Vec<u8>, digits: usize, of: &[&str]) -> Vec<u8> {
    let mut text = String::new();
    for entity in String::from_utf8(bytes).unwrap().split_inclusive(';') {
        let numbers = of.iter().any(|kind| entity.contains(kind));
        let Some((start, rest)) = entity.rsplit_once('(').filter(|_| numbers) else {
            text += entity;
            continue;
        };
        let (list, end) = rest.split_once(')').unwrap();
        let list = list
            .split(',')
            .map(|x| format!("{:.digits$}", x.trim().parse::<f64>().unwrap()));
        text += &format!("{start}({}){end}", list.collect::<Vec<_>>().join(","));
    }
    text.into_bytes()
}

/// A turn of 0.7 about (1, 2, 3), and a shift.
fn leant() -> [[f64; 3]; 3] {
    let long = 14f64.sqrt();
    let [x, y, z] = [1.0, 2.0, 3.0].map(|k| k / long);
    let (s, c) = 0.7f64.sin_cos();
    let u = 1.0 - c;
    [
        [u * x * x + c, u * x * y - s * z, u * x * z + s * y],
        [u * x * y + s * z, u * y * y + c, u * y * z - s * x],
        [u * x * z - s * y, u * y * z + s * x, u * z * z + c],
    ]
}
const AWAY: [f64; 3] = [12.5, -7.25, 31.0];

/// A round or a bevel takes in the hole, the pocket or the bore it reaches: just past
/// where it first touches one, and far past it, in a file of every digit and in one of
/// four, whose edges are up to 0.0002 mm off their faces.
#[test]
fn a_strip_takes_in_the_hole_it_reaches() {
    let step = StepId::new("strip").unwrap();
    // How far a place is inside the strip's side, by its depths from the edge's two faces.
    let strip = |blend: Blend, a: f64, b: f64| match blend {
        Blend::Bevel([d, _]) => (a + b - d) * 0.5f64.sqrt(),
        Blend::Round(r) if a < r && b < r => r - (r - a).hypot(r - b),
        Blend::Round(_) => f64::MAX,
        Blend::Curvature { .. } => unreachable!("only rounds and bevels are asked"),
    };
    let mut wrong = Vec::new();
    let mut judge = |name: String,
                     body: &EditSolid,
                     edge: &EdgeSelection,
                     blend,
                     inside: &dyn Fn([f64; 3]) -> f64,
                     around| {
        let made = body.blend(edge, blend, false, &step, &mut Decider::default());
        let why = match &made {
            Ok(made) => wrong_place(made, around, inside),
            Err(refusal) => Some(format!("{refusal:?}")),
        };
        wrong.extend(why.map(|why| format!("{name}: {why}")));
    };
    for (square, digits, blend) in [
        (false, None, Blend::Round(3.0001)),
        (true, None, Blend::Round(3.001)),
        (false, Some(4), Blend::Round(5.0)),
        (false, Some(4), Blend::Bevel([4.0, 4.0])),
        (true, Some(4), Blend::Round(3.0)),
        (true, Some(4), Blend::Bevel([5.0, 5.0])),
    ] {
        let (bytes, edge) = beside_a_hole(square, digits);
        let turn = leant();
        let inside = |p: [f64; 3]| {
            let from: [f64; 3] = std::array::from_fn(|k| p[k] - AWAY[k]);
            let q: [f64; 3] = std::array::from_fn(|k| (0..3).map(|i| turn[i][k] * from[i]).sum());
            let hole = if square {
                within(q, [-3.0, -8.0, -3.0], [3.0, -3.0, 1.0])
            } else {
                2.0 - q[0].hypot(q[1] + 5.0)
            };
            within(q, [-15.0, -20.0, -8.0], [15.0, 0.0, 0.0])
                .min(-hole)
                .min(strip(blend, -q[1], -q[2]))
        };
        // About the middle of the edge.
        let around = [AWAY.map(|x| x - 5.0), AWAY.map(|x| x + 5.0)];
        judge(
            format!("{blend:?}, square {square}, {digits:?}"),
            &read(&bytes),
            &edge,
            blend,
            &inside,
            around,
        );
    }
    let bored = read(NUMERICAL);
    let edge = serde_json::from_value(edge(["#127", "#163"])).unwrap();
    for size in [5.001, 6.0] {
        let blend = Blend::Round(size);
        let inside = |p: [f64; 3]| {
            within(p, [-10.0, -8.0, 0.0], [10.0, 8.0, 6.0])
                .min(p[0].hypot(p[1]) - 3.0)
                .min(strip(blend, 8.0 - p[1], 6.0 - p[2]))
        };
        judge(
            format!("bored, {size}"),
            &bored,
            &edge,
            blend,
            &inside,
            [[-6.0, 1.0, 0.0], [6.0, 9.0, 7.0]],
        );
    }
    assert!(wrong.is_empty(), "{wrong:#?}");
}

/// A rod whose file gives its directions to a few digits, so that its rims are up to
/// 0.001 mm off its faces, and a block whose top is level with the rod's end. The sides
/// of the block go through the rim and, beside that, through the wall and the end. In
/// the first those are three corners, and in the second they are one.
#[test]
fn a_block_level_with_the_end_of_a_loose_rod_is_cut() {
    for ((radius, bore), digits, rod_at, block, block_at) in [
        (
            (
                "10.441582680",
                Some((["5.230103365", "2.829613842", "-5"], "1.591608310")),
            ),
            4,
            (
                [
                    [0.679159889898, 0.561736487536, -0.472434082729],
                    [-0.563222066599, 0.811577968077, 0.155312927436],
                    [0.470662031238, 0.160602989709, 0.867573588837],
                ],
                [56.746927499771, -37.092146873474, 15.342911481857],
            ),
            ["9.178084916", "11.740015636", "5.967776775"],
            (
                [
                    [0.840136441606, 0.266414708604, -0.472434082729],
                    [-0.218187351956, 0.963468823584, 0.155312927436],
                    [0.496553158213, -0.027404908707, 0.867573588837],
                ],
                [37.461641039123, -42.084859520723, 21.909074279089],
            ),
        ),
        (
            ("9.817957342", None),
            5,
            (
                [
                    [0.53467210088, -0.576335919471, -0.618031271433],
                    [0.716214760918, 0.697210489622, -0.030560585803],
                    [0.448511048676, -0.426303226693, 0.785559290014],
                ],
                [54.509382247925, 26.118078231812, 58.907346725464],
            ),
            ["11.622080129", "8.512592772", "6.015841961"],
            (
                [
                    [0.775866035946, -0.126764513163, -0.618031271433],
                    [0.137413945801, 0.990042149656, -0.030560585803],
                    [0.615751006305, -0.061215195072, 0.785559290014],
                ],
                [35.434882541941, 24.242604979232, 61.629235702772],
            ),
        ),
    ] {
        let dec = &mut Decider::default();
        let mut made = tool_solid(&rod(["0", "0", "0"], radius, "20"));
        if let Some((at, radius)) = bore {
            let bore = tool_solid(&rod(at, radius, "30"));
            made = made.boolean(&bore, BooleanKind::Subtract, dec).unwrap();
        }
        let turned_rod = made.placed(rod_at.0, rod_at.1, &Clone::clone);
        let bytes = turned_rod.publish(dec).unwrap().bytes;
        let part = read(&to_digits(bytes, digits, &["DIRECTION("]));
        let tool = json!({"id": "tool", "op": "block", "size": block, "pose": pose([0; 3])});
        let tool = tool_solid(&tool).placed(block_at.0, block_at.1, &Clone::clone);
        let mut random = Random(5);
        let lines: Vec<[[f64; 3]; 2]> = (0..300)
            .map(|_| {
                // A place in the block, and any way through it.
                let at = block.map(|long| random.next(0.0, long.parse().unwrap()));
                let way: [f64; 3] = std::array::from_fn(|_| random.next(-1.0, 1.0));
                let long = way.iter().map(|x| x * x).sum::<f64>().sqrt();
                let place = |i: usize| (0..3).map(|k| block_at.0[i][k] * at[k]).sum::<f64>();
                let from = std::array::from_fn(|i| block_at.1[i] + place(i));
                [from, way.map(|x| x / long)]
            })
            .collect();
        for kind in [
            BooleanKind::Subtract,
            BooleanKind::Intersect,
            BooleanKind::Unite,
        ] {
            let made = part
                .boolean(&tool, kind, dec)
                .unwrap_or_else(|why| panic!("{radius}, {kind:?}: {why:?}"));
            assert_eq!(
                wrong_line([&part, &tool, &made], kind, &lines),
                None,
                "{radius}, {kind:?}"
            );
        }
    }
}

/// The file of a part with every place of it moved along x, in the unit of the file.
fn moved_along_x(text: &str, by: f64) -> &'static [u8] {
    const POINT: &str = "CARTESIAN_POINT";
    let mut parts = text.split(POINT);
    let mut moved = parts.next().unwrap().to_owned();
    for rest in parts {
        moved.push_str(POINT);
        let (point, after) = rest.split_once(')').unwrap();
        let (name, numbers) = point.rsplit_once('(').unwrap();
        let mut numbers: Vec<String> = numbers.split(',').map(str::to_owned).collect();
        // A point of a path in a surface has two.
        if numbers.len() == 3 {
            let x = numbers[0].trim().parse::<f64>().unwrap();
            numbers[0] = format!("{:?}", x + by);
        }
        moved.push_str(&format!("{name}({}){after}", numbers.join(",")));
    }
    Box::leak(moved.into_bytes().into_boxed_slice())
}

/// Parts that are not exact and stand 150 m from the origin, as their files have them. The
/// sides of their faces are looked at on a copy brought home, and what was stored of that
/// copy is not the body where it stands: taken for it, every edge was as loose as the part
/// is far.
#[test]
fn a_part_150_m_off_opens_closed_takes_a_hole_and_is_saved() {
    let right = |name: &str, opened: &OpenedStep, volume: f64| {
        let dec = &mut Decider::default();
        assert!(opened.exact(0).is_none(), "{name}");
        assert_eq!(opened.bodies().len(), 1, "{name}");
        let loose = known_mm(opened.solid(0, dec).unwrap());
        assert!(loose < 1e-4, "{name}: {loose} mm");
        assert_eq!(open_edges_of(opened), 0, "{name}");
        let found = weigh_opened(opened, 0, 1e-6, dec).unwrap().0.volume.value;
        assert!(
            (found - volume).abs() < 0.001,
            "{name}: {found} for {volume}"
        );
    };
    let pair = |text: &'static str| {
        let home = part(text.as_bytes());
        let dec = &mut Decider::default();
        let weight = weigh_opened(&home.opened, 0, 1e-6, dec).unwrap().0;
        (part(moved_along_x(text, 150_000.0)), weight.volume.value)
    };
    let (cone, volume) = pair(include_str!("fixtures/cone-on-a-peg.step"));
    right("a cone", &cone.opened, volume);
    let (ring, volume) = pair(include_str!("fixtures/slit-ring.step"));
    right("a ring", &ring.opened, volume);
    // The ring is 8 mm high, and the hole stays between its walls.
    let hole = drilled(["149992", "0", "8"], "2", json!("through"));
    let result = ring.tolerant("a hole far off", &[hole]);
    let left = volume - 8.0 * std::f64::consts::PI;
    right("drilled", result.opened().unwrap(), left);
    let written = write_opened(result.opened().unwrap(), 0, &mut Decider::default()).unwrap();
    let again = part(Box::leak(written.bytes.into_boxed_slice()));
    right("saved", &again.opened, left);
}
