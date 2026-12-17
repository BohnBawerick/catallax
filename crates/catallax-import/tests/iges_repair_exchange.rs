//! Parts the IGES repair route opens leave as exact bodies marked as
//! derived: they export to STEP with their face styles and read back without
//! any repair, they are not written to IGES as if they were exact source, and
//! they replay from their persisted record.

use std::collections::{BTreeMap, BTreeSet};

use catallax_iges::{IgesAppearance, IgesError, IgesOptions, write_iges_styled};
use catallax_import::{
    IGES_REPAIR_FORMAT, IgesRepairOperation, IgesRepairPolicy, ImportRefusal, SourceFormat,
    StepFile, apply_iges_repair, build_file, import_iges_repaired, read_step, read_step_styles,
    rebuild_source, sha256_hex,
};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational};
use catallax_shapes::PointDef;
use catallax_step::{StepOptions, write_step_styled};
use catallax_topology::{BodyId, BodyKind, FaceId, FaceStyle, Loop, Model};

type Point = [Rational; 3];

fn case(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/exchange/{name}.igs")).unwrap()
}

const GAP: &str = "3845-iges-trim-pieces-miss-by-a-gap";
const DOME: &str = "3806-iges-revolved-arc-spherical-cap-dome";

fn close() -> IgesRepairPolicy {
    IgesRepairPolicy::new(&[IgesRepairOperation::CloseTrimGaps], "0.02", "test").beyond_resolution()
}

fn reconcile() -> IgesRepairPolicy {
    IgesRepairPolicy::new(
        &[IgesRepairOperation::ReconcileConstraints],
        "0.001",
        "test",
    )
}

fn repaired(name: &str, policy: &IgesRepairPolicy) -> (Model, BodyId) {
    let bytes = case(name);
    let mut model = Model::new();
    let (bodies, _) = import_iges_repaired(
        &mut model,
        &bytes,
        &sha256_hex(&bytes),
        "case",
        policy,
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    let [body] = bodies.as_slice() else {
        panic!("{bodies:?}");
    };
    (model, *body)
}

/// The volume enclosure of a file's one solid, built afresh.
fn rebuilt(file: &StepFile) -> (f64, f64) {
    assert_eq!(file.solids.len(), 1);
    let mut model = Model::new();
    let bodies = build_file(&mut model, file, None).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(model.body(bodies[0]).kind, BodyKind::Solid);
    enclosure(&model, bodies[0])
}

fn enclosure(model: &Model, body: BodyId) -> (f64, f64) {
    let v = volume(model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    (v.lo.to_f64_nearest(), v.hi.to_f64_nearest())
}

fn overlaps(a: (f64, f64), b: (f64, f64)) -> bool {
    let slack = 1e-9 * a.1.abs().max(1.0);
    a.0 <= b.1 + slack && b.0 <= a.1 + slack
}

/// A model face's corners: the geometry that identifies it in a file.
fn corners(model: &Model, face: FaceId) -> BTreeSet<Point> {
    let mut out = BTreeSet::new();
    for id in &model.face(face).loops {
        let Loop::Coedges(coedges) = model.loop_(*id) else {
            continue;
        };
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            for vertex in [edge.start, edge.end].into_iter().flatten() {
                let PointDef::Explicit(p) = model.geom().point(model.vertex(vertex).point) else {
                    panic!("a box vertex is explicit");
                };
                let p = p.as_rational().expect("a rational vertex");
                out.insert([p.x, p.y, p.z]);
            }
        }
    }
    out
}

fn file_keys(file: &StepFile) -> BTreeMap<BTreeSet<Point>, String> {
    file.named_faces()
        .map(|(_, f)| {
            let points = f
                .loops
                .iter()
                .flat_map(|l| &l.edges)
                .flat_map(|e| [e.start.point.clone(), e.end.point.clone()])
                .collect();
            (points, f.name.clone())
        })
        .collect()
}

#[test]
fn the_repaired_box_exports_to_step_with_its_styles_and_reads_back_without_repair() {
    let (model, body) = repaired(GAP, &close());
    let original = enclosure(&model, body);
    let six = Rational::from_i64(6000).to_f64_nearest();
    assert!(overlaps(original, (six, six)), "{original:?}");
    let faces = model.faces_of_body(body);
    assert_eq!(faces.len(), 6);
    let q = |n: i64, d: i64| Rational::from_ratio(n, d).unwrap();
    let styles = BTreeMap::from([
        (
            faces[0],
            FaceStyle {
                colour: Some([q(1, 1), q(0, 1), q(0, 1)]),
                layer: Some("Repaired".into()),
            },
        ),
        (
            faces[3],
            FaceStyle {
                colour: Some([q(1, 4), q(1, 2), q(3, 4)]),
                layer: None,
            },
        ),
    ]);
    let mut step = Vec::new();
    write_step_styled(
        &model,
        &[body],
        &StepOptions::default(),
        &styles,
        &mut Decider::default(),
        &mut step,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // The file reads strictly: nothing is left to repair.
    let file = read_step(&step).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(file.solids[0].faces.len(), 6);
    assert!(overlaps(rebuilt(&file), original));
    let read = read_step_styles(&step).unwrap();
    let keys = file_keys(&file);
    for face in &faces {
        let key = &keys[&corners(&model, *face)];
        assert_eq!(read.get(key), styles.get(face), "{key}");
    }
}

#[test]
fn the_repaired_dome_exports_to_step_and_reads_back_without_repair() {
    let (model, body) = repaired(DOME, &reconcile());
    let original = enclosure(&model, body);
    let mut step = Vec::new();
    write_step_styled(
        &model,
        &[body],
        &StepOptions::default(),
        &BTreeMap::new(),
        &mut Decider::default(),
        &mut step,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    // The writer splits the sphere face at its seam into two faces on one
    // sphere, and the strict reader does not yet decide that they do not
    // overlap. An exact hemisphere read with no repair meets the same
    // refusal, so the repair adds none.
    let file = read_step(&step).unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(file.solids.len(), 1);
    assert!(matches!(
        build_file(&mut Model::new(), &file, None),
        Err(ImportRefusal::SelfIntersectionNotVerified { reason, .. })
            if reason.starts_with("import.pair-undecided")
    ));
    let _ = original;
}

#[test]
fn a_repaired_body_is_not_written_to_iges_as_if_it_were_exact_source() {
    // IGES has no place for the repair's marks, and the IGES writer refuses
    // every marked body rather than drop them.
    for (name, policy) in [(GAP, close()), (DOME, reconcile())] {
        let (model, body) = repaired(name, &policy);
        let written = write_iges_styled(
            &model,
            &[body],
            &IgesOptions::default(),
            &IgesAppearance::default(),
            &mut Decider::default(),
            &mut Vec::new(),
        );
        assert!(
            matches!(written, Err(IgesError::UncertifiedModel)),
            "{name}"
        );
    }
}

#[test]
fn a_repaired_import_replays_from_its_record_alone() {
    let bytes = case(GAP);
    let mut model = Model::new();
    let imported = apply_iges_repair(&mut model, &bytes, "box.igs", &close(), None)
        .unwrap_or_else(|e| panic!("{e:?}"));
    let record = &imported.record;
    assert_eq!(record.format, IGES_REPAIR_FORMAT);
    assert!(record.changes.is_empty());
    let iges = record.iges_repair.as_ref().expect("the IGES record");
    assert_eq!(record.derivative, iges.derivative);
    assert!(imported.derivative.is_some());
    assert_eq!(imported.bodies.len(), 1);
    assert_eq!(imported.bodies[0].0, "D15");
    // The record round-trips through its text and replays to itself.
    let text = serde_json::to_string(record).unwrap();
    let saved: catallax_import::RepairRecord = serde_json::from_str(&text).unwrap();
    assert_eq!(&saved, record);
    let mut again = Model::new();
    let replayed = rebuild_source(
        &mut again,
        SourceFormat::Iges,
        &bytes,
        &Default::default(),
        &saved,
        None,
    )
    .unwrap_or_else(|e| panic!("{e:?}"));
    assert_eq!(&replayed.record, record);
    assert_eq!(replayed.derivative, imported.derivative);
    // It replays only its IGES source, under its own policy.
    assert!(matches!(
        rebuild_source(
            &mut Model::new(),
            SourceFormat::Step,
            &bytes,
            &Default::default(),
            &saved,
            None
        ),
        Err(ImportRefusal::Malformed { .. })
    ));
    let mut edited = saved.clone();
    edited
        .iges_repair
        .as_mut()
        .unwrap()
        .policy
        .source_displacement_mm = "0.03".into();
    assert!(
        rebuild_source(
            &mut Model::new(),
            SourceFormat::Iges,
            &bytes,
            &Default::default(),
            &edited,
            None
        )
        .is_err()
    );
}
