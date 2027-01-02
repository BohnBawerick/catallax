//! Tier selection, retained siblings and replay from source plus controls.
mod common;

use catallax_import::{
    ImportRefusal,
    direct::{DirectSolid, Edit},
    sha256_hex,
    tolerant::{
        self,
        edit::write_opened,
        opened::{self, Tier},
    },
};
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{Number, Pose, Role, StepId};
use common::{BoxFixture, box_step, boxes_step, r};

fn open(source: &str) -> opened::OpenedStep {
    opened::open_step(
        source.as_bytes(),
        &sha256_hex(source.as_bytes()),
        &StepId::new("source").unwrap(),
        Default::default(),
        &mut Decider::default(),
    )
    .unwrap()
}

/// What the reader changed so that the body closes.
fn history(file: &opened::OpenedStep) -> serde_json::Value {
    let changes = file.bodies()[0].changes();
    assert!(!changes.is_empty());
    serde_json::to_value(changes).unwrap()
}

fn checked_artifact(file: &opened::OpenedStep) -> ((usize, usize, usize), Vec<u8>) {
    let mut dec = Decider::default();
    let (counts, bytes) = if let Some((model, body)) = file.exact(0) {
        let mut bytes = Vec::new();
        catallax_step::write_step(model, &[body], &Default::default(), &mut dec, &mut bytes)
            .unwrap();
        (model.counts(body), bytes)
    } else {
        let solid = file.solid(0, &mut dec).unwrap();
        let written = write_opened(file, 0, &mut dec).unwrap();
        (solid.model.counts(solid.body), written.bytes)
    };
    ((counts.faces, counts.edges, counts.vertices), bytes)
}

#[test]
fn a_good_sibling_remains_solid_while_an_open_body_retains_all_five_faces() {
    let good = BoxFixture::new(["2", "3", "4"]);
    let mut sheet = BoxFixture::new(["2", "3", "4"]);
    sheet.origin = [r("5"), r("0"), r("0")];
    sheet.omit = Some(0);
    let source = boxes_step(&[good, sheet]);
    let opened = open(&source);
    assert_eq!(opened.bodies().len(), 2);
    assert_eq!(opened.bodies()[0].tier(), Tier::ValidSolid);
    assert!(!opened.bodies()[0].approximate());
    let (model, body) = opened.exact(0).expect("the good sibling stays exact");
    let mut names = model
        .faces_of_body(body)
        .into_iter()
        .flat_map(|face| model.face_origins(face))
        .filter_map(|origin| match &origin.role {
            Role::Imported { key } => Some(key.as_str()),
            _ => None,
        })
        .collect::<Vec<_>>();
    let recognized = catallax_import::read_step(source.as_bytes()).unwrap();
    let mut expected = recognized.solids[0]
        .faces
        .iter()
        .map(|face| face.name.as_str())
        .collect::<Vec<_>>();
    names.sort_unstable();
    expected.sort_unstable();
    assert_eq!(names, expected);
    assert_eq!(opened.bodies()[1].tier(), Tier::SurfaceBody);
    // It was declared a solid, so the reader does not take it for a sheet.
    assert!(opened.bodies()[1].is_loose());
    let source = opened.source();
    let declared = source.body_definition(1, &mut Decider::default()).unwrap();
    assert_eq!(declared.named_faces().count(), 5);
    assert_ne!(source.bodies()[0].name(), source.bodies()[1].name());
}

#[test]
fn a_malformed_source_is_refused_before_its_hash() {
    let refused = opened::open_step(
        b"not a Part 21 document",
        "wrong",
        &StepId::new("source").unwrap(),
        Default::default(),
        &mut Decider::default(),
    );
    assert!(matches!(
        refused,
        Err(tolerant::Error::Source(ImportRefusal::Malformed { .. }))
    ));
}

#[test]
fn admission_exhaustion_keeps_the_complete_prepaid_surface_representation() {
    let source = box_step(BoxFixture::new(["2", "3", "4"]));
    let hash = sha256_hex(source.as_bytes());
    let (baseline, _) = with_operation_budget(20_000_000, || open(&source));
    let (result, work) = with_operation_budget(baseline.read_work_used() + 128, || {
        opened::open_step(
            source.as_bytes(),
            &hash,
            &StepId::new("source").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    let opened = result.unwrap();
    assert!(work.exhausted);
    assert_eq!(opened.source(), baseline.source());
    assert_eq!(opened.bodies()[0].tier(), Tier::SurfaceBody);
    assert!(opened.first_refusal().is_some());
    assert!(opened.bodies()[0].is_loose());
}

#[test]
fn a_gap_that_was_sewn_replays_from_saved_controls_and_is_told() {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let mut sheet = BoxFixture::new(["2", "3", "4"]);
    sheet.origin = [r("5"), r("0"), r("0")];
    sheet.omit = Some(0);
    let source = boxes_step(&[fixture, sheet]);
    let original = open(&source);
    let controls = serde_json::to_vec(&original.saved_controls()).unwrap();
    let controls = serde_json::from_slice(&controls).unwrap();
    let replayed = opened::reopen(
        source.as_bytes(),
        &controls,
        &StepId::new("source").unwrap(),
        &mut Decider::default(),
    )
    .unwrap();
    let artifact = checked_artifact(&original);
    assert_eq!(artifact.0, (6, 12, 8));
    assert_eq!(artifact, checked_artifact(&replayed));
    for file in [&original, &replayed] {
        assert_eq!(file.bodies()[0].tier(), Tier::RepairedSolid);
        assert!(file.bodies()[0].approximate());
        assert_eq!(file.bodies()[1].tier(), Tier::SurfaceBody);
    }
    assert_eq!(history(&original), history(&replayed));
}

/// Until a shell is sewn nothing tells which way its faces look. One whose file marks
/// every face the wrong way round is the same solid as one that marks them right.
#[test]
fn a_shell_that_closes_only_once_it_is_sewn_looks_out_of_its_material() {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let right = boxes_step(&[fixture]);
    let turned = |line: &str| match line.rsplit_once(",.") {
        Some((start, flag)) if line.contains("FACE(") || line.contains("BOUND(") => {
            let flag = if flag.starts_with('T') {
                "F.);"
            } else {
                "T.);"
            };
            format!("{start},.{flag}\n")
        }
        _ => format!("{line}\n"),
    };
    let wrong: String = right.lines().map(turned).collect();
    assert_ne!(wrong, right);
    for source in [right, wrong] {
        let opened = open(&source);
        let weight = tolerant::edit::weigh_opened(&opened, 0, 1e-9, &mut Decider::default());
        let volume = weight.unwrap().0.volume;
        assert!((volume.value - 24.0).abs() < 0.02, "{volume:?}");
    }
}

#[test]
fn a_placed_opening_replays_in_its_pose_and_the_identity_changes_nothing() {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let source = boxes_step(&[fixture]);
    let step = StepId::new("source").unwrap();
    let placed = |pose: &Pose| {
        opened::open_step_placed(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &step,
            Default::default(),
            pose,
            &mut Decider::default(),
        )
        .unwrap()
    };
    let still = open(&source);
    let same = placed(&Pose::identity());
    assert_eq!(history(&still), history(&same));
    assert_eq!(checked_artifact(&still), checked_artifact(&same));
    let text = |file: &opened::OpenedStep| serde_json::to_string(&file.saved_controls()).unwrap();
    assert_eq!(text(&still), text(&same));
    assert!(!text(&still).contains("pose"));

    let number = |text: &str| Number::parse(text).unwrap();
    let mut pose = Pose::identity();
    pose.rotation = ["1", "2", "0", "3"].map(number);
    pose.translation.0 = ["10", "1/3", "-5"].map(number);
    let moved = placed(&pose);
    assert_eq!(moved.bodies()[0].tier(), still.bodies()[0].tier());
    assert_ne!(checked_artifact(&moved), checked_artifact(&still));
    let controls = serde_json::from_str(&text(&moved)).unwrap();
    let replayed = opened::reopen(source.as_bytes(), &controls, &step, &mut Decider::default());
    assert_eq!(
        checked_artifact(&moved),
        checked_artifact(&replayed.unwrap())
    );
    // An edit in the placed frame is the edit in the file's own, moved.
    let edited = |file: opened::OpenedStep| {
        let dec = &mut Decider::default();
        let direct = DirectSolid::from_opened(file.into(), 0, dec).unwrap();
        let edit = Edit::OffsetFace {
            face: direct.faces()[1].name.clone(),
            distance_mm: r("1/2"),
        };
        let tolerances = Default::default();
        let edited = direct.apply(edit, tolerances, Default::default(), dec);
        let mut points: Vec<(String, [f64; 3])> = Vec::new();
        for face in edited.unwrap().faces() {
            for edge in face.loops.iter().flat_map(|l| &l.edges) {
                let point = edge.start.point.each_ref().map(|x| x.to_f64_nearest());
                points.push((format!("{} {}", face.name, edge.start.name), point));
            }
        }
        points
    };
    let place = |[x, y, z]: [f64; 3]| {
        // The matrix of the quaternion (1, 2, 0, 3), over its squared length.
        [
            (-4.0 * x - 6.0 * y + 12.0 * z) / 14.0 + 10.0,
            (6.0 * x - 12.0 * y - 4.0 * z) / 14.0 + 1.0 / 3.0,
            (12.0 * x + 4.0 * y + 6.0 * z) / 14.0 - 5.0,
        ]
    };
    for ((name, before), (same, after)) in edited(still).into_iter().zip(edited(moved)) {
        assert_eq!(name, same);
        let want = place(before);
        let apart = (0..3)
            .map(|i| (want[i] - after[i]).abs())
            .fold(0.0, f64::max);
        assert!(apart < 1e-9, "{name}: {after:?} for {want:?}");
    }
}

/// Whether a point is in space is said by what reaches it, not by how many
/// numbers it has. The readers take a missing one as zero, placed or not.
#[test]
fn a_placed_opening_moves_what_a_body_reaches_however_short_it_is_written() {
    let full = box_step(BoxFixture::new(["2", "3", "4"]));
    let point = full.replace("'p11',(0.0,3.0,0.0)", "'p11',(0.0,3.0)");
    let direction = full.replace("(0.,1.,0.)", "(0.,1.)");
    assert!(point != full && direction != full);
    let number = |text: &str| Number::parse(text).unwrap();
    let mut pose = Pose::identity();
    pose.rotation = ["1", "2", "0", "3"].map(number);
    pose.translation.0 = ["10", "0", "5"].map(number);
    let place = |source: &str| {
        opened::open_step_placed(
            source.as_bytes(),
            &sha256_hex(source.as_bytes()),
            &StepId::new("source").unwrap(),
            Default::default(),
            &pose,
            &mut Decider::default(),
        )
    };
    let corners = |file: opened::OpenedStep| {
        let direct = DirectSolid::from_opened(file.into(), 0, &mut Decider::default()).unwrap();
        let edges = direct.faces().iter().flat_map(|face| &face.loops);
        let ends = edges.flat_map(|l| &l.edges).map(|e| e.start.point.clone());
        ends.collect::<std::collections::BTreeSet<_>>()
    };
    let moved = place(&point).unwrap();
    assert_eq!(moved.bodies()[0].tier(), open(&point).bodies()[0].tier());
    let whole = corners(place(&full).unwrap());
    assert_eq!(corners(moved), whole);
    assert_eq!(corners(place(&direction).unwrap()), whole);

    // A point in a plane of its own stays out of it, and one that nothing says
    // how to read refuses the pose.
    let with = |context: &str| {
        let extra = format!(
            "#900=CARTESIAN_POINT('',(1.,2.));\n#901={context};\n\
             #902=REPRESENTATION('',(#900),#901);\nENDSEC;\nEND-ISO"
        );
        full.replace("ENDSEC;\nEND-ISO", &extra)
    };
    let flat = with("(GEOMETRIC_REPRESENTATION_CONTEXT(2)REPRESENTATION_CONTEXT('',''))");
    let unsaid = with("REPRESENTATION_CONTEXT('','')");
    assert!(flat.contains("#902") && place(&flat).is_ok() && open(&unsaid).bodies().len() == 1);
    let refused = place(&unsaid).unwrap_err();
    assert!(
        format!("{refused:?}").contains("import.file-pose"),
        "{refused:?}"
    );
}

#[test]
fn retained_surface_sewing_requires_closure_within_the_callers_cap() {
    let mut fixture = BoxFixture::new(["2", "3", "4"]);
    fixture.shift = Some((0, [r("0.001"), r("0"), r("0")]));
    let source = box_step(fixture)
        .lines()
        .map(|line| {
            if line.contains("MANIFOLD_SOLID_BREP") {
                let (id, _) = line.split_once('=').unwrap();
                let shell = line.split(",#").nth(1).unwrap().trim_end_matches(");");
                format!("{id}=SHELL_BASED_SURFACE_MODEL('',(#{shell}));")
            } else {
                line.to_owned()
            }
        })
        .collect::<Vec<_>>()
        .join("\n");
    let hash = sha256_hex(source.as_bytes());
    let step = StepId::new("source").unwrap();
    for (cap, expected) in [
        ("0.002", Tier::RepairedSolid),
        ("0.0005", Tier::SurfaceBody),
    ] {
        let options = tolerant::ToleranceOptions {
            maximum_mm: r(cap),
            ..Default::default()
        };
        let opened = opened::open_step(
            source.as_bytes(),
            &hash,
            &step,
            options,
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(opened.bodies()[0].tier(), expected);
        assert!(!opened.source().bodies()[0].declared_solid());
        assert_eq!(
            opened
                .source()
                .definition(&mut Decider::default())
                .unwrap()
                .named_faces()
                .count(),
            6
        );
        if expected == Tier::SurfaceBody {
            assert!(opened.gaps(0).is_some());
            continue;
        }
        let (counts, exported) = checked_artifact(&opened);
        assert_eq!(counts, (6, 12, 8));
        let replayed = opened::reopen(
            source.as_bytes(),
            &opened.saved_controls(),
            &step,
            &mut Decider::default(),
        )
        .unwrap();
        assert_eq!(replayed.bodies()[0].tier(), Tier::RepairedSolid);
        assert_eq!(history(&opened), history(&replayed));
        if let Ok(folder) = std::env::var("CATALLAX_REPAIR_EVIDENCE") {
            std::fs::write(
                std::path::Path::new(&folder).join("stitched-surface.step"),
                &exported,
            )
            .unwrap();
        }
    }
}

#[test]
fn every_body_of_a_document_is_made_exact_within_one_allowance() {
    let fixtures = (0..24)
        .map(|index| {
            let mut fixture = BoxFixture::new(["2", "3", "4"]);
            fixture.origin[0] = r(&(index * 5).to_string());
            fixture
        })
        .collect::<Vec<_>>();
    let source = boxes_step(&fixtures);
    let (opened, work) = with_operation_budget(20_000_000, || open(&source));
    assert!(!work.exhausted);
    assert_eq!(opened.bodies().len(), 24);
    for body in opened.bodies() {
        assert_eq!(body.tier(), Tier::ValidSolid);
    }
}

/// Reading a file is charged by its length. A very large one is opened beside the
/// allowance: one that reading alone would refuse opens with its body whole.
#[test]
fn a_file_too_long_for_a_request_opens_beside_its_allowance() {
    let source = box_step(BoxFixture::new(["2", "3", "4"]));
    // A comment adds length and nothing else.
    let long = source.replace("DATA;", &format!("DATA;/*{}*/", " ".repeat(21_000_000)));
    let (opened, work) = catallax_numbers::with_operation_budget(1_000_000, || open(&long));
    assert_eq!(work.used, 0);
    assert!(opened.bodies()[0].refusal().is_none());
    assert!(!opened.bodies()[0].is_loose());
}

/// A question about the first body of an opened file, and its answer in words.
type Question = (&'static str, fn(&opened::OpenedStep) -> String);

const QUESTIONS: [Question; 14] = [
    ("tier", |file| format!("{:?}", file.bodies()[0].tier())),
    ("approximate", |file| {
        format!("{}", file.bodies()[0].approximate())
    }),
    ("proof left", |file| {
        format!("{}", file.bodies()[0].proof_left())
    }),
    ("loose", |file| format!("{}", file.bodies()[0].is_loose())),
    ("refusal", |file| {
        format!("{:?}", file.bodies()[0].refusal())
    }),
    ("why not exact", |file| {
        format!("{:?}", file.bodies()[0].checked_refusal())
    }),
    ("first refusal", |file| {
        format!("{:?}", file.first_refusal())
    }),
    ("moved", |file| format!("{:?}", file.bodies()[0].moved())),
    ("gaps", |file| format!("{:?}", file.gaps(0))),
    ("exact", |file| {
        let counts =
            |(model, body): (&catallax_topology::Model, _)| format!("{:?}", model.counts(body));
        file.exact(0).map_or_else(String::new, counts)
    }),
    ("the last body", |file| {
        format!(
            "{:?}",
            file.exact(file.bodies().len() - 1).map(|(_, body)| body)
        )
    }),
    ("solid", |file| {
        let solid = file.solid(0, &mut Decider::default());
        solid.map_or_else(
            |error| format!("{error:?}"),
            |solid| {
                format!(
                    "{:?} {:?}",
                    solid.model.counts(solid.body),
                    solid.model.largest_tolerance(solid.body)
                )
            },
        )
    }),
    ("weight", |file| {
        let weight = tolerant::edit::weigh_opened(file, 0, 1e-6, &mut Decider::default());
        format!("{weight:?}")
    }),
    ("written", |file| {
        let bytes =
            write_opened(file, 0, &mut Decider::default()).map(|file| sha256_hex(&file.bytes));
        format!("{bytes:?}")
    }),
];

/// Whether a body is exact is worked out when it is first asked. Whatever is asked first,
/// and whatever work is left then, every answer is the same.
#[test]
fn every_answer_is_the_same_whatever_is_asked_first() {
    let block = |x: &str| {
        let mut block = BoxFixture::new(["2", "3", "4"]);
        block.origin = [r(x), r("0"), r("0")];
        block
    };
    let mut sheet = block("10");
    sheet.omit = Some(0);
    let files = [
        ("two blocks", boxes_step(&[block("0"), block("5")])),
        ("a block and a sheet", boxes_step(&[block("0"), sheet])),
        (
            "a plate",
            include_str!("fixtures/sides/plate-with-a-boss.step").into(),
        ),
        (
            "a narrow ring",
            include_str!("fixtures/sides/ring-with-a-narrow-neck.step").into(),
        ),
        (
            "loose corners",
            include_str!("fixtures/plate-loose-corners.step").into(),
        ),
        (
            "a spline roof",
            include_str!("fixtures/spline-roof.step").into(),
        ),
    ];
    for (name, source) in files {
        let answers = |first: usize, left: Option<u64>| -> Vec<String> {
            let file = open(&source);
            let (_, ask) = QUESTIONS[first];
            // The first question is asked with little left, which may be too little for it.
            if let Some(left) = left {
                with_operation_budget(left, || ask(&file));
            }
            let mut all = vec![String::new(); QUESTIONS.len()];
            for step in 0..QUESTIONS.len() {
                let at = (first + step) % QUESTIONS.len();
                all[at] = with_operation_budget(20_000_000, || QUESTIONS[at].1(&file)).0;
            }
            all
        };
        let expected = answers(0, None);
        for (first, (question, _)) in QUESTIONS.iter().enumerate() {
            for left in [None, Some(1), Some(50_000)] {
                let found = answers(first, left);
                for ((own, other), (about, _)) in found.iter().zip(&expected).zip(QUESTIONS) {
                    assert_eq!(own, other, "{name}: {about} after {question} with {left:?}");
                }
            }
        }
    }
}
