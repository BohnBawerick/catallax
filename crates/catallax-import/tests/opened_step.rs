//! Tier selection, retained siblings and replay from source plus controls.
mod common;

use catallax_import::{
    ImportRefusal,
    direct::{DirectSolid, Edit},
    numerical::StepImport,
    sha256_hex,
    tolerant::{
        self,
        opened::{self, BodyView, Tier},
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

fn history(file: &opened::OpenedStep) -> serde_json::Value {
    if let Some(BodyView::Tolerant { import, .. }) = file.body(0) {
        return serde_json::to_value(import.evidence()).unwrap();
    }
    if let Some(healed) = file.bodies()[0].healing() {
        return serde_json::json!({"healing":healed.report(),"tolerances":healed.tolerances()});
    }
    match file.admission(0).unwrap() {
        StepImport::Numerical(admitted) => serde_json::to_value(admitted.record()).unwrap(),
        _ => panic!("normal-gap repair must retain approximate history"),
    }
}

fn checked_artifact(file: &opened::OpenedStep) -> ((usize, usize, usize), Vec<u8>) {
    let mut dec = Decider::default();
    match file.body(0).unwrap() {
        BodyView::Certified { model, body } => {
            let counts = model.counts(body);
            let mut bytes = Vec::new();
            catallax_step::write_step(model, &[body], &Default::default(), &mut dec, &mut bytes)
                .unwrap();
            ((counts.faces, counts.edges, counts.vertices), bytes)
        }
        BodyView::Numerical(body) => {
            let counts = body.counts();
            let written =
                catallax_step::numerical::build(body, &Default::default(), &mut dec).unwrap();
            written.check_written(written.bytes(), &mut dec).unwrap();
            (
                (counts.faces, counts.edges, counts.vertices),
                written.bytes().to_vec(),
            )
        }
        _ => panic!("stricter checked upgrade required"),
    }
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
    let Some(BodyView::Certified { model, body }) = opened.body(0) else {
        panic!("the good sibling must retain its certified body");
    };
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
    let Some(BodyView::Surfaces { source, .. }) = opened.body(1) else {
        panic!("source surface representation required")
    };
    let source = source.materialize(&mut Decider::default()).unwrap();
    assert_eq!(source.shells()[0].faces.len(), 5);
    assert_ne!(opened.source().bodies()[0].name(), source.name());
}

#[test]
fn malformed_source_and_wrong_hash_keep_the_public_refusal_order() {
    let bytes = b"not a Part 21 document";
    let step = StepId::new("source").unwrap();
    let mut dec = Decider::default();
    assert!(matches!(
        catallax_import::numerical::import_step(
            bytes,
            "wrong",
            &step,
            &Default::default(),
            &mut dec
        ),
        Err(tolerant::Error::Source(ImportRefusal::HashMismatch { .. }))
    ));
    assert!(matches!(
        opened::open_step(bytes, "wrong", &step, Default::default(), &mut dec),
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
    assert!(matches!(
        opened.body(0),
        Some(BodyView::Surfaces {
            candidate: None,
            ..
        })
    ));
}

#[test]
fn normal_gap_replays_from_saved_source_controls_with_approximate_history() {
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
    let retained = history(&original);
    assert_eq!(retained, history(&replayed));
    assert!(
        retained.get("healing").is_some()
            || ["repairs", "changes", "face_tolerances", "source_incidence"]
                .iter()
                .any(|key| retained[*key]
                    .as_array()
                    .is_some_and(|values| !values.is_empty()))
    );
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
    // The older reader takes no pose, so it does not drop one either.
    let older = tolerant::reopen(source.as_bytes(), &controls, &mut Decider::default());
    assert!(older.is_err());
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
fn import_cap_proofs_stay_conservative_while_explicit_checked_bounds_stay_tight() {
    use catallax_import::geometry_source::{Curve, Geometry, ParsedStep};
    use catallax_import::tolerant::ToleranceEntity;
    use std::fmt::Write;
    let fixture = BoxFixture::new(["2", "3", "4"]);
    let mut sheet = BoxFixture::new(["2", "3", "4"]);
    sheet.origin = [r("5"), r("0"), r("0")];
    sheet.omit = Some(0);
    let source = boxes_step(&[fixture, sheet]);
    let mut dec = Decider::default();
    let parsed = ParsedStep::read(source.as_bytes(), &mut dec).unwrap();
    let (line, vector) = parsed
        .entities()
        .find_map(|entity| {
            let Geometry::Curve(Curve::Line(origin, vector)) =
                parsed.geometry(entity, &mut dec).ok()?
            else {
                return None;
            };
            let Geometry::Point(point) = parsed.geometry(origin, &mut dec).ok()? else {
                return None;
            };
            let Geometry::Vector(direction, _) = parsed.geometry(vector, &mut dec).ok()? else {
                return None;
            };
            let Geometry::Direction(direction) = parsed.geometry(direction, &mut dec).ok()? else {
                return None;
            };
            (point.len() == 3
                && point.iter().all(|coordinate| coordinate.is_zero())
                && direction.len() == 3
                && !direction[0].is_zero()
                && direction[1].is_zero()
                && direction[2].is_zero())
            .then_some((entity, vector))
        })
        .expect("the box has an X-directed edge through its origin");
    let new_origin = parsed.entities().max().unwrap() + 1;
    let prefix = format!("#{line}=");
    let mut changed = String::with_capacity(source.len() + 128);
    let mut data = false;
    for row in source.lines() {
        if row == "DATA;" {
            data = true;
        }
        if data && row == "ENDSEC;" {
            writeln!(changed, "#{new_origin}=CARTESIAN_POINT('',(0.,0.001,0.));").unwrap();
            data = false;
        }
        if row.starts_with(&prefix) {
            writeln!(changed, "#{line}=LINE('',#{new_origin},#{vector});").unwrap();
        } else {
            writeln!(changed, "{row}").unwrap();
        }
    }
    let source = changed;
    let hash = sha256_hex(source.as_bytes());
    let step = StepId::new("bounded-incidence").unwrap();
    let cap = r("0.005");
    let options = tolerant::ToleranceOptions {
        maximum_mm: cap.clone(),
        ..Default::default()
    };
    let imported = opened::open_step(
        source.as_bytes(),
        &hash,
        &step,
        options.clone(),
        &mut Decider::default(),
    )
    .unwrap();
    let checked = opened::open_checked_step(
        source.as_bytes(),
        &hash,
        &step,
        options,
        &mut Decider::default(),
    )
    .unwrap();
    for file in [&imported, &checked] {
        assert_eq!(file.bodies()[0].tier(), Tier::RepairedSolid);
        assert!(file.bodies()[0].approximate());
        assert_eq!(checked_artifact(file).0, (6, 12, 8));
        assert_eq!(file.bodies()[1].tier(), Tier::SurfaceBody);
    }
    let healed = imported.bodies()[0].healing().unwrap();
    let import_report = healed.report();
    let mut saw_conservative_cap = false;
    for measurement in import_report.measurements.iter().filter(|measurement| {
        measurement
            .check
            .ends_with(".exact-squared-cap-upper-bound")
    }) {
        let bound = r(&measurement.distance_upper_mm);
        assert!(bound.is_zero() || bound == cap);
        saw_conservative_cap |= bound == cap;
    }
    assert!(saw_conservative_cap);
    assert!(import_report.measurements.iter().any(|measurement| {
        measurement
            .check
            .ends_with(".exact-squared-cap-upper-bound")
            && r(&measurement.distance_upper_mm).is_zero()
    }));
    let body = &healed.bodies()[0];
    let ledger = healed.tolerances();
    let record = ledger
        .bodies
        .iter()
        .find(|record| record.name == body.name())
        .unwrap();
    let edge_change = record
        .changes
        .iter()
        .find(|change| {
            matches!(change.entity, ToleranceEntity::Edge(_))
                && change.cause.starts_with("healing.cap-certified-")
        })
        .expect("a positive line-plane gap must grow an applied edge tolerance");
    assert_eq!(r(&edge_change.after_mm), cap);
    let ToleranceEntity::Edge(edge_name) = &edge_change.entity else {
        unreachable!()
    };
    let edge = body
        .edges()
        .iter()
        .find(|edge| &edge.name == edge_name)
        .unwrap();
    assert_eq!(edge.tolerance_mm(), &cap);
    assert!(
        record
            .edges
            .iter()
            .any(|(name, value)| name == edge_name && r(value) == cap)
    );
    for index in edge.vertices {
        let vertex = &body.vertices()[index];
        assert_eq!(vertex.tolerance_mm(), &cap);
        assert!(
            record
                .vertices
                .iter()
                .any(|(name, value)| { name == &vertex.source.name && r(value) == cap })
        );
        let propagation = record.changes.iter().find(|change| {
            matches!(&change.entity, ToleranceEntity::Vertex(name) if name == &vertex.source.name)
                && change.propagated_from_edge.as_ref() == Some(edge_name)
        }).expect("the applied edge cap must propagate to both endpoints");
        assert_eq!(r(&propagation.after_mm), cap);
        assert!(propagation.cause.starts_with("healing.cap-certified-"));
    }
    let initial = r(&ledger.initial_mm);
    assert!(
        body.edges()
            .iter()
            .any(|edge| edge.tolerance_mm() == &initial)
    );
    assert!(
        body.vertices()
            .iter()
            .any(|vertex| vertex.tolerance_mm() == &initial)
    );
    let strict_report = checked.bodies()[0].healing().unwrap().report();
    assert!(!strict_report.measurements.iter().any(|measurement| {
        measurement
            .check
            .ends_with(".exact-squared-cap-upper-bound")
    }));
    let tight = strict_report
        .measurements
        .iter()
        .filter(|measurement| {
            matches!(
                measurement.check.as_str(),
                "point-to-retained-line-carrier"
                    | "complete-line-segment-between-projected-endpoints-to-plane"
            )
        })
        .map(|measurement| r(&measurement.distance_upper_mm))
        .max()
        .unwrap();
    assert!(tight > r("0") && tight < cap);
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
            opened.source().bodies()[0]
                .materialize(&mut Decider::default())
                .unwrap()
                .shells()[0]
                .faces
                .len(),
            6
        );
        assert!(opened.source().bodies()[0].tolerance_changes().is_empty());
        if expected == Tier::SurfaceBody {
            assert!(matches!(opened.body(0), Some(BodyView::Surfaces { .. })));
            assert!(opened.bodies()[0].refusal().is_some());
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
        if let Ok(folder) = std::env::var("CATALLAX_HEALING_EVIDENCE") {
            std::fs::write(
                std::path::Path::new(&folder).join("stitched-surface.step"),
                &exported,
            )
            .unwrap();
        }
    }
}

#[test]
fn default_opening_preserves_checked_material_in_a_multi_body_document() {
    let fixtures = (0..24)
        .map(|index| {
            let mut fixture = BoxFixture::new(["2", "3", "4"]);
            fixture.origin[0] = r(&(index * 5).to_string());
            fixture
        })
        .collect::<Vec<_>>();
    let source = boxes_step(&fixtures);
    let hash = sha256_hex(source.as_bytes());
    let (checked, checked_work) = with_operation_budget(20_000_000, || {
        opened::open_checked_step(
            source.as_bytes(),
            &hash,
            &StepId::new("source").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
        .unwrap()
    });
    assert!(!checked_work.exhausted);
    let (default, default_work) = with_operation_budget(20_000_000, || open(&source));
    assert!(!default_work.exhausted);
    for index in 0..fixtures.len() {
        assert_eq!(checked.bodies()[index].tier(), Tier::ValidSolid);
        assert_eq!(
            default.bodies()[index].tier(),
            checked.bodies()[index].tier()
        );
        let Some(BodyView::Certified { model, body }) = default.body(index) else {
            panic!("default opening downgraded previously checked material");
        };
        assert_eq!(model.body(body).kind, catallax_topology::BodyKind::Solid);
    }
}
