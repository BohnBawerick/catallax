//! Cuts, bosses and patterns of cuts on a body with fitted rounds, through the build the
//! application calls.
//!
//! The part is the owner's pocket in a rounded profile, with the six edges of the pocket's
//! rim rounded at 1 mm by the rolling ball. Its rim faces are cylinders and tori, and the
//! edges where they meet are fitted.
//!
//! Every result is compared with its two bodies along lines, which needs no geometry of the
//! result. `tools/step-regressions/test_tolerant_boolean.py` runs this test with an export
//! directory and reads each file with OpenCASCADE.
use catallax_features::{BuildError, EvaluationOutcome};
use catallax_import::tolerant::edit::BooleanKind::{self, Intersect, Subtract, Unite};
use catallax_import::tolerant::edit::EditSolid;
use catallax_mesh::PreviewOptions;
use catallax_numbers::Decider;
use catallax_recipe::{Recipe, Role, StepId};
use edits::{Part, Random, alone, block, boolean, build, part, round, rounded_pocket, wrong_line};
use serde_json::{Value, json};

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;
mod edits;

/// Writes a file where the regression that reads them all asks for it.
fn export(name: &str, step: &[u8]) {
    if let Some(directory) = std::env::var_os("CATALLAX_TOLERANT_BOOLEAN_STEP_DIR") {
        let file = std::path::PathBuf::from(directory).join(format!("{name}.step"));
        std::fs::write(file, step).unwrap();
    }
}

/// A body with fitted rounds, and the steps on the rounded pocket that make it.
struct Target {
    steps: Vec<Value>,
    part: Part,
}

impl Target {
    fn new(name: &str, steps: Vec<Value>) -> Self {
        let part = part(name, &rounded_pocket(steps.clone()));
        export(name, &part.step);
        Self { steps, part }
    }

    /// The steps of an edit by the last body of `tool`.
    fn with(&self, name: &str, kind: BooleanKind, tool: &[Value]) -> Vec<Value> {
        let id = |steps: &[Value]| {
            steps
                .last()
                .map_or("round", |s| s["id"].as_str().unwrap())
                .to_owned()
        };
        let edit = boolean(name, kind, &id(&self.steps), &id(tool));
        [&self.steps, tool, &[edit]].concat()
    }

    /// The Boolean of the body and the last body of `tool`. Its solid is what the two bodies
    /// say along lines through and near the tool, and it has every name that the body had,
    /// on as many faces more as `faces` says.
    fn edit(&self, name: &str, kind: BooleanKind, tool: &[Value], faces: isize) -> Part {
        let result = part(name, &rounded_pocket(self.with(name, kind, tool)));
        export(name, &result.step);
        let dec = &mut Decider::default();
        let by = alone(tool);
        let [low, high] = by.bounds(dec).unwrap();
        let more = |i: usize| 0.1 * (high[i] - low[i]);
        let near = [
            std::array::from_fn(|i| low[i] - more(i)),
            std::array::from_fn(|i| high[i] + more(i)),
        ];
        let mut random = Random(1);
        let mut lines = random.lines(near, 300);
        lines.extend(random.lines(self.part.solid.bounds(dec).unwrap(), 100));
        let solids = [&self.part.solid, &by, &result.solid];
        assert_eq!(wrong_line(solids, kind, &lines, 2e-5), None, "{name}");
        if kind != Intersect {
            for origins in &self.part.origins {
                assert!(result.origins.contains(origins), "{name}: lost {origins:?}");
            }
        }
        let more = result.origins.len() as isize - self.part.origins.len() as isize;
        assert_eq!(more, faces, "{name}: faces");
        result
    }
}

/// A slot 6 mm wide through the rim where it runs round the R25 corner: across the corner's
/// cylinder, the torus the ball rolled there and the pocket's near wall.
fn slot_tool() -> Value {
    block("slot-tool", ["20", "-53", "40"], ["6", "7", "30"])
}

fn row(id: &str, body: &str, vector: [&str; 3], count: u32) -> Value {
    json!({"id": id, "op": "pattern", "body": body,
        "layout": {"linear": {"vector": vector, "count": count}}})
}

fn round_boss() -> Target {
    Target::new(
        "round-boss",
        vec![
            round("boss-tool", ["3", "5"], ["-9", "-65", "60"]),
            boolean("boss", Unite, "round", "boss-tool"),
        ],
    )
}

fn cut_slot() -> Target {
    Target::new(
        "cut",
        vec![slot_tool(), boolean("slot", Subtract, "round", "slot-tool")],
    )
}

/// Holds every face that a patterned block left in the result to the copy its origin names.
/// The origin says which copy the face is of and which side of the seed block. The face,
/// moved back by that copy's own motion with `back`, lies on that side of the seed block and
/// inside its other two extents. So exchanging the origins of two copies, or of two sides,
/// fails here. `expected` is the number of faces of each copy.
fn assert_pattern_origins(
    recipe: &Recipe,
    [seed, pattern]: [&str; 2],
    expected: &[usize],
    [corner, size]: [[f64; 3]; 2],
    back: &dyn Fn(usize, [f64; 3]) -> [f64; 3],
) {
    let EvaluationOutcome::Tolerant(edited) = build(recipe).0.unwrap() else {
        panic!("{pattern}: a cut across fitted rounds states a tolerance");
    };
    let mut points = std::collections::BTreeMap::<String, Vec<[f64; 3]>>::new();
    let opened = edited.opened();
    for body in 0..opened.bodies().len() {
        let options = PreviewOptions::default();
        let mesh = drawing::of_opened(opened, body, &options, &mut Decider::default()).unwrap();
        for triangle in &mesh.triangles {
            let at = triangle.vertices.map(|i| mesh.positions[i]);
            points
                .entry(triangle.face.to_string())
                .or_default()
                .extend(at);
        }
    }
    let mut counts = vec![0; expected.len()];
    for (key, origins) in edited.face_origins() {
        let mut named = None;
        for origin in origins {
            let found = match &origin.role {
                Role::Copy { instance, of } if origin.step.as_str() == pattern => {
                    assert_eq!(of.step.as_str(), seed);
                    assert_ne!(*instance, 0);
                    (*instance as usize, &of.role)
                }
                role if origin.step.as_str() == seed => (0, role),
                _ => continue,
            };
            assert!(named.is_none_or(|previous: (usize, &Role)| previous.0 == found.0));
            named = Some(found);
        }
        let Some((instance, role)) = named else {
            continue;
        };
        counts[instance] += 1;
        // The coordinate the seed block's side holds fixed, and its value.
        let (axis, value) = match role {
            Role::Start => (2, corner[2]),
            Role::End => (2, corner[2] + size[2]),
            Role::Side { segment, .. } => match segment.as_str() {
                "x_min" => (0, corner[0]),
                "x_max" => (0, corner[0] + size[0]),
                "y_min" => (1, corner[1]),
                "y_max" => (1, corner[1] + size[1]),
                other => panic!("{pattern}: {key} names side {other}"),
            },
            other => panic!("{pattern}: {key} has role {other:?}"),
        };
        assert!(!points[key].is_empty(), "{pattern}: {key} has no display");
        for &at in &points[key] {
            // On the named side, and within the seed block the other two ways, so a face of
            // another copy fails even where the copies share the side's plane.
            let home = back(instance, at);
            let within =
                (0..3).all(|i| home[i] > corner[i] - 1e-5 && home[i] < corner[i] + size[i] + 1e-5);
            assert!(
                (home[axis] - value).abs() < 1e-5 && within,
                "{pattern}: {key} is named copy {instance} of {role:?}, and {at:?} is not on that side of that copy"
            );
        }
    }
    assert_eq!(counts, expected, "{pattern}");
}

#[test]
fn cuts_and_bosses_across_the_rolled_rim_build() {
    let rounded = Target::new("rounded", Vec::new());
    // The slot's two sides, its back and its floor, and the torus in two parts either side
    // of the slot.
    let cut = rounded.edit("cut", Subtract, &[slot_tool()], 5);
    assert_eq!(cut.made_by("slot-tool"), 4);
    // A boss over the straight rim: from inside the top, across the rolled cylinder and the
    // pocket's left wall, out over the pocket. The rolled cylinder is in two parts either
    // side of it.
    let boss = block("boss-tool", ["-8", "-45", "55"], ["12", "5", "8"]);
    let boss = rounded.edit("boss", Unite, &[boss], 7);
    assert_eq!(boss.made_by("boss-tool"), 6);
    // A plane square to the rolled torus's own normal half way round it, 0.15 mm under its
    // crest, takes a sliver off the round. The sliver's outline is one closed curve that
    // meets no edge of either body.
    let sliver = |at: [&str; 3]| {
        json!({"id": "cut-tool", "op": "block", "size": ["12", "8", "3"], "pose": {
            "rotation": ["0.912267237", "-0.387554629", "0.132551490", "0"], "translation": at}})
    };
    let low = sliver(["18.035857804", "-51.915919192", "62.396912170"]);
    rounded.edit("sliver", Subtract, &[low], 1);
    // The same plane 5e-8 mm above the crest.
    let clear = sliver([
        "18.07213453184719",
        "-51.80985313569122",
        "62.49658166033488",
    ]);
    rounded.edit("sliver-miss", Subtract, &[clear], 0);
    // What the slot's tool and the part have in common is the slot's four faces, the parts of
    // the corner's cylinder and of the torus, and the pocket's wall.
    rounded.edit("common", Intersect, &[slot_tool()], -12);
}

#[test]
fn a_tool_flush_with_a_flat_or_just_off_it_builds() {
    let rounded = Target::new("rounded", Vec::new());
    let at = |id, z| block(id, ["-12", "-70", z], ["6", "10", "6"]);
    // The tool's face in the top's plane is not in the result, and the top has the tool's
    // outline as a hole.
    rounded.edit("standing-boss", Unite, &[at("boss-tool", "60")], 5);
    rounded.edit("flush-cut", Subtract, &[at("cut-tool", "54")], 5);
    // Beside the line where the flat top runs on into the rounded corner.
    let beside = block("cut-tool", ["-14.9999", "-70", "54"], ["6", "10", "6"]);
    let name = "a-flush-tool-clears-a-near-parallel-boundary";
    rounded.edit(name, Subtract, &[beside], 5);
    let boss = round("boss-tool", ["3.0001", "5"], ["-9.001", "-65.002", "60"]);
    rounded.edit("offset-round-boss", Unite, &[boss], 2);
    // A gap of 5e-11 and one of 5e-8 mm under a boss.
    for (name, z) in [
        ("boss-just-off", "60.00000000005"),
        ("boss-nearly-on", "60.00000005"),
    ] {
        rounded.edit(name, Unite, &[at("boss-tool", z)], 5);
    }
    // A wall in the plane of the pocket's near wall, half on it and half off it.
    let flush = block("flush-tool", ["20", "-49.335", "40"], ["6", "3", "30"]);
    rounded.edit("flush-with-the-wall", Subtract, &[flush], 0);
    // Through the pocket's near wall and its rounded rim, level with the pocket's floor. The
    // floor is then three faces in one plane: its rest, its part under the tool and the
    // tool's own floor. A Boolean within a tolerance does not merge them.
    let level = block("level-tool", ["2", "-55", "25"], ["6", "10", "45"]);
    rounded.edit("level-with-the-floor", Subtract, &[level], 7);
    // A rod's rim just under the top.
    let rod = round("drill", ["3", "2"], ["-9", "-65", "58.00000011"]);
    rounded.edit(
        "a-circular-rim-just-clear-of-the-top-cuts",
        Subtract,
        &[rod],
        2,
    );
}

#[test]
fn patterns_of_a_tool_build() {
    let rounded = Target::new("rounded", Vec::new());
    // Two slots 10 mm apart. The second runs across the line where the rolled torus meets the
    // rolled cylinder of the flat top, and takes that end of the cylinder whole, so only the
    // torus is left in two parts.
    let tool = [slot_tool(), row("slots", "slot-tool", ["-10", "0", "0"], 2)];
    rounded.edit("linear-pattern", Subtract, &tool, 9);
    assert_pattern_origins(
        &rounded_pocket(rounded.with("linear-pattern", Subtract, &tool)),
        ["slot-tool", "slots"],
        &[4, 4],
        [[20.0, -53.0, 40.0], [6.0, 7.0, 30.0]],
        &|copy, [x, y, z]| [x + 10.0 * copy as f64, y, z],
    );
    // Two narrower slots 15 degrees apart round the corner's own axis, so the second is cut
    // by planes at an angle to every face it meets.
    let tool = [
        block("slot-tool", ["18", "-53", "55"], ["3", "7", "8"]),
        json!({"id": "slots", "op": "pattern", "body": "slot-tool", "layout": {"circular": {
            "axis": {"point": ["15", "0", "35"], "direction": ["0", "1", "0"]},
            "angle": "15", "count": 2}}}),
    ];
    rounded.edit("circular-pattern", Subtract, &tool, 10);
    assert_pattern_origins(
        &rounded_pocket(rounded.with("circular-pattern", Subtract, &tool)),
        ["slot-tool", "slots"],
        &[4, 4],
        [[18.0, -53.0, 55.0], [3.0, 7.0, 8.0]],
        // Back by 15 degrees a copy about the axis through (15, 0, 35) along y.
        &|copy, [x, y, z]| {
            let (sin, cos) = (-(15.0f64 * copy as f64).to_radians()).sin_cos();
            let (dx, dz) = (x - 15.0, z - 35.0);
            [15.0 + dx * cos + dz * sin, y, 35.0 - dx * sin + dz * cos]
        },
    );
    // Three flush cuts 0.005 mm apart.
    let tool = [
        block("cut-tool", ["-12", "-70", "54"], ["2", "10", "6"]),
        row("cuts", "cut-tool", ["2.005", "0", "0"], 3),
    ];
    rounded.edit("close-flush-pattern", Subtract, &tool, 15);
    assert_pattern_origins(
        &rounded_pocket(rounded.with("close-flush-pattern", Subtract, &tool)),
        ["cut-tool", "cuts"],
        &[5, 5, 5],
        [[-12.0, -70.0, 54.0], [2.0, 10.0, 6.0]],
        &|copy, [x, y, z]| [x - 2.005 * copy as f64, y, z],
    );
    let tool = [
        block("boss-tool", ["-12", "-70", "60"], ["2", "10", "6"]),
        row("bosses", "boss-tool", ["2.005", "0", "0"], 3),
    ];
    rounded.edit("row-of-bosses", Unite, &tool, 15);
}

#[test]
fn a_tool_inside_or_clear_of_the_body_builds() {
    let rounded = Target::new("rounded", Vec::new());
    let void = block("void-tool", ["-30", "-30", "10"], ["2", "2", "2"]);
    rounded.edit("hollow", Subtract, &[void], 6);
    let far = block("tool", ["100", "0", "0"], ["2", "2", "2"]);
    rounded.edit("far-subtraction", Subtract, std::slice::from_ref(&far), 0);
    rounded.edit("separate", Unite, &[far], 6);
    let within = block("tool", ["-8", "-69", "57"], ["1", "59", "2"]);
    rounded.edit("contained-union", Unite, &[within], 0);
    let ball = json!({"id": "ball", "op": "sphere", "radius": "3",
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": ["-9", "-65", "60"]}});
    rounded.edit("ball-cut", Subtract, &[ball], 1);
}

#[test]
fn thin_tools_cut_what_they_meet() {
    let rounded = Target::new("rounded", Vec::new());
    let narrow = block("cut-tool", ["-12", "-70", "54"], ["0.0002", "10", "12"]);
    rounded.edit("narrow-cut", Subtract, &[narrow], 5);
    let pin = round("drill", ["0.0001", "2"], ["-9", "-65", "58.01"]);
    rounded.edit("small-closed-circular-section", Subtract, &[pin], 2);
    let channel = json!({"id": "tool", "op": "cylinder", "radius": "0.0005", "height": "60",
        "pose": {"rotation": ["1", "1", "0", "0"], "translation": ["-40", "-10", "15"]}});
    rounded.edit("long-narrow-cylinder", Subtract, &[channel], 3);
    // A rod of 0.00002 mm at an angle of 4e-7 to the top: over it, and through it.
    let shallow = |z: &str| {
        json!({"id": "tool", "op": "cylinder", "radius": "0.00001", "height": "54",
            "pose": {"rotation": ["1", "-1.0000008", "0", "0"], "translation": ["-10", "-74", z]}})
    };
    rounded.edit("shallow-cutter-miss", Subtract, &[shallow("60.0002")], 0);
}

#[test]
fn a_cut_that_leaves_nothing_is_refused_and_a_tool_of_nothing_changes_nothing() {
    let steps = vec![
        json!({"id": "enclosing-profile", "op": "sketch",
        "plane": {"rotation": ["25","-36","0","0"], "translation": ["0","-150","0"]},
        "loops": [[
            {"id": "round", "kind": "arc", "centre": ["10000","0"],
                "to": ["-200","150"], "turn": "ccw"},
            {"id": "chord", "kind": "line", "to": ["-200","-150"]}
        ]]}),
        json!({"id": "tool", "op": "extrude", "profile": "enclosing-profile", "distance": "250"}),
        boolean("cut", Subtract, "round", "tool"),
    ];
    let Err(BuildError::Geometry { step, refusal }) = build(&rounded_pocket(steps)).0 else {
        panic!("a cut that leaves nothing built");
    };
    assert_eq!((step.as_str(), refusal.code), ("cut", "tolerant.empty"));
    // A tool of nothing takes nothing and adds nothing.
    let rounded = Target::new("rounded", Vec::new());
    for kind in [Subtract, Unite] {
        let steps = vec![
            block("tool", ["-25", "-55", "15"], ["2", "2", "2"]),
            boolean("empty", Subtract, "tool", "tool"),
            boolean("edit", kind, "round", "empty"),
        ];
        let same = part("nothing", &rounded_pocket(steps));
        let faces = |part: &Part| {
            let mut faces: Vec<String> = part.origins.iter().map(|o| format!("{o:?}")).collect();
            faces.sort_unstable();
            faces
        };
        assert_eq!(faces(&same), faces(&rounded.part));
        let volume = |part: &Part| {
            let weight = part.solid.weigh(1e-9, &mut Decider::default()).unwrap();
            weight.volume.value
        };
        assert!((volume(&same) - volume(&rounded.part)).abs() < 1e-6);
    }
}

#[test]
fn a_body_that_was_cut_is_cut_again() {
    let slot = cut_slot();
    let boss = block("boss-tool", ["-12", "-70", "60"], ["6", "10", "6"]);
    slot.edit("boss-after-slot", Unite, &[boss], 5);
    let wide = block("wide-tool", ["19", "-52", "59"], ["2", "4", "5"]);
    slot.edit(
        "a-second-cut-crosses-fitted-slot-edges",
        Subtract,
        &[wide],
        3,
    );
    let drill = json!({"id": "drilled", "op": "hole", "target": "slot",
        "at": [{"id": "a", "point": ["-25", "0", "15"], "direction": ["0", "-1", "0"]}],
        "diameter": "6", "depth": "through", "tip": "flat"});
    let steps = [slot.steps.clone(), vec![drill]].concat();
    let drilled = part("hole-after-slot", &rounded_pocket(steps));
    export("hole-after-slot", &drilled.step);
    assert_eq!(drilled.origins.len(), slot.part.origins.len() + 1);
}

#[test]
fn round_tools_about_the_axis_of_a_round_boss_build() {
    let boss = round_boss();
    let at = |id, size, z| round(id, size, ["-9", "-65", z]);
    let name = "disjoint-coaxial-cylinders-stay-clear";
    boss.edit(name, Subtract, &[at("clear-tool", ["3", "5"], "65.01")], 0);
    // A second boss on the first, and a pit in it, 0.001 mm inside its rim.
    let small = |z, height| at("small-tool", ["2.999", height], z);
    boss.edit("concentric-boss", Unite, &[small("65", "2")], 2);
    boss.edit("concentric-cut", Subtract, &[small("62", "4")], 2);
    // Both flat faces of a disk meet the boss's wall in whole circles that cross no edge.
    boss.edit("coaxial-disk", Unite, &[at("disk", ["4", "1"], "62")], 4);
}

#[test]
fn cuts_in_the_wall_and_the_rim_of_a_round_boss_build() {
    let boss = round_boss();
    let drill = round("drill", ["1", "2"], ["-4.99995", "-65", "58"]);
    boss.edit("flush-cut-clears-round-boss-rim", Subtract, &[drill], 2);
    let slot = block("slot-tool", ["-13", "-65", "62"], ["2", "1", "1"]);
    let name = "a-cut-along-a-cylinder-chart-ruling-builds";
    boss.edit(name, Subtract, &[slot], 5);
    let notches = [
        block(
            "notch",
            ["-11.05", "-62.951923789", "62"],
            ["1.1", "1.1", "1"],
        ),
        json!({"id": "notches", "op": "pattern", "body": "notch", "layout": {"circular": {
            "axis": {"point": ["-9", "-65", "60"], "direction": ["0", "0", "1"]},
            "angle": "30", "count": 5}}}),
    ];
    let name = "radial-notches-cross-fixed-cylinder-charts";
    boss.edit(name, Subtract, &notches, 25);
    for (name, rotation) in [
        ("parallel-cutter", ["1", "0", "0", "0"]),
        ("parallel-cutter-coincident-rulings", ["1", "0", "0", "-1"]),
    ] {
        let mut drill = round("drill", ["2", "1"], ["-12", "-63", "62"]);
        drill["pose"]["rotation"] = json!(rotation);
        boss.edit(name, Subtract, &[drill], 3);
    }
    // 0.002 mm square, 0.015 mm inside the rim.
    let pin = block("pin", ["-6.243", "-63.859", "64"], ["0.002", "0.002", "1"]);
    boss.edit("pin-by-the-rim", Subtract, &[pin], 5);
}

/// A notch through the boss's rim, with its wall at the point where the boss's wall was
/// divided and 2e-9 mm to either side of it.
#[test]
fn a_notch_through_the_rim_of_a_round_boss_builds() {
    let boss = round_boss();
    let notch = |y| block("notch", ["-13", y, "64"], ["2", "1", "2"]);
    for (name, y) in [
        ("notch-before-a-chart-vertex", "-65.000000002"),
        ("notch-after-a-chart-vertex", "-64.999999998"),
    ] {
        boss.edit(name, Subtract, &[notch(y)], 4);
    }
    let name = "cutter-crosses-the-boss-rim-at-a-chart-vertex";
    boss.edit(name, Subtract, &[notch("-65")], 4);
    // Two tools that stand on the top and only just miss the notch.
    let cut = Target::new(name, boss.with(name, Subtract, &[notch("-65")]));
    let drill = round("drill", ["0.249999", "1"], ["-12", "-64.75", "65"]);
    cut.edit("cutter-clears-finite-boss-rim", Subtract, &[drill], 0);
    let block = block(
        "drill",
        ["-12.078427124746", "-64.100001", "65"],
        ["0.5", "0.1", "1"],
    );
    cut.edit("block-clears-finite-boss-rim", Subtract, &[block], 0);
}

/// A rod of 0.001 mm by 8 m along the wall of a boss as long.
#[test]
fn a_long_rod_cuts_along_a_tall_boss() {
    let boss = Target::new(
        "tall-round-boss",
        vec![
            round("boss-tool", ["3", "8000"], ["-9", "-65", "60"]),
            boolean("boss", Unite, "round", "boss-tool"),
        ],
    );
    let rod = |at| round("tool", ["0.0005", "7998"], at);
    let through = rod(["-7.2", "-62.6", "61"]);
    boss.edit("long-parallel-cylinder", Subtract, &[through], 3);
    let beside = rod(["-7.1996994", "-62.5995992", "61"]);
    boss.edit("long-parallel-miss", Subtract, &[beside], 0);
}

/// Holds a line through a body that states a tolerance to the lengths of it that are inside.
fn assert_spans(outcome: &EvaluationOutcome, line: [[f64; 3]; 2], expected: &[[f64; 2]]) {
    let EvaluationOutcome::Tolerant(result) = outcome else {
        panic!("the step states a tolerance");
    };
    let dec = &mut Decider::default();
    let step = StepId::new("read").unwrap();
    let solid = EditSolid::of_opened(result.opened(), &step, None, dec).unwrap();
    let spans = solid.spans_inside(&[line], dec).unwrap().remove(0).unwrap();
    assert_eq!(spans.len(), expected.len(), "{spans:?}");
    for (have, want) in spans.iter().flatten().zip(expected.iter().flatten()) {
        assert!((have - want).abs() < 1e-5, "{spans:?} for {expected:?}");
    }
}

#[test]
fn booleans_on_deformed_bodies_build_within_a_tolerance() {
    let bend = json!({"id": "warped", "op": "bend", "body": "stock",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "toward": ["0", "1", "0"], "radius": "20"});
    let twist = json!({"id": "warped", "op": "twist", "body": "stock",
        "axis": {"point": ["0", "0", "0"], "direction": ["0", "0", "1"]},
        "angle": "90", "length": "100"});
    let built = |stock: Value, warp: Value, kind, tool: Value| {
        let edit = boolean("edit", kind, "warped", "tool");
        let recipe = json!({"format": "catallax-recipe/5", "name": "Boolean after deformation",
            "result": "edit", "steps": [stock, warp, tool, edit]});
        build(&Recipe::parse(&recipe.to_string()).unwrap())
            .0
            .unwrap()
    };
    // A window through the middle of the bent plate.
    let plate = block("stock", ["-15", "19", "0"], ["30", "2", "20"]);
    let window = block("tool", ["-1", "18", "5"], ["2", "4", "2"]);
    let cut = built(plate, bend, Subtract, window);
    let across = [0.0, 1.0, 0.0];
    assert_spans(&cut, [[0.0, 0.0, 6.0], across], &[]);
    assert_spans(&cut, [[0.0, 0.0, 10.0], across], &[[19.0, 21.0]]);
    // A lug on the foot of the twisted bar, which has turned 0.9 degrees there.
    let bar = block("stock", ["-5", "-5", "0"], ["10", "10", "100"]);
    let lug = block("tool", ["4", "-1", "0"], ["4", "2", "2"]);
    let joined = built(bar, twist, Unite, lug);
    let side = 5.0 / 0.9f64.to_radians().cos();
    assert_spans(&joined, [[0.0, 0.0, 1.0], [1.0, 0.0, 0.0]], &[[-side, 8.0]]);
}
