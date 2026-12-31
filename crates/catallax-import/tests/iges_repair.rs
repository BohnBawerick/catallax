//! The explicit IGES repair route. Strict reading stays as it was; a repair
//! runs only for operations a caller's policy selects, and every component's
//! outcome is recorded against the immutable source.

use catallax_import::iges_repair::{
    IGES_REPAIR_FORMAT, IGES_REPAIR_MARK, IgesComponent, IgesEntityKind, IgesOutcome,
};
use catallax_import::{
    IgesRepairOperation, IgesRepairPolicy, IgesRepairRecord, ImportRefusal, import_iges_repaired,
    open_iges, read_iges, reopen_iges, sha256_hex,
};
use catallax_measure::{Accuracy, area, volume};
use catallax_numbers::{Decider, Rational};
use catallax_topology::{BodyKind, Model};

mod iges_fixture;
use iges_fixture::Fixture;

fn case(name: &str) -> Vec<u8> {
    std::fs::read(format!("tests/fixtures/iges/exchange/{name}.igs")).unwrap()
}

/// The seven P18 exchange cases.
const CASES: [&str; 7] = [
    "3359-iges-trim-pieces-written-end-to-start",
    "3886-iges-bspline-curve-over-tiny-knot-span",
    "3913-iges-trim-curve-first-piece-reversed",
    "3972-iges-two-separate-closed-boxes",
    "3912-iges-hole-trim-first-piece-reversed",
    "3806-iges-revolved-arc-spherical-cap-dome",
    "3845-iges-trim-pieces-miss-by-a-gap",
];

const GAP: &str = "3845-iges-trim-pieces-miss-by-a-gap";

fn open(
    bytes: &[u8],
    policy: &IgesRepairPolicy,
) -> Result<catallax_import::OpenedIges, ImportRefusal> {
    open_iges(
        bytes,
        &sha256_hex(bytes),
        "case",
        policy,
        &Decider::default(),
    )
}

fn gaps_only() -> IgesRepairPolicy {
    // An operation that cannot close a trim gap: the component is refused
    // with its measurements, and nothing moves.
    IgesRepairPolicy::new(&[IgesRepairOperation::ReconcileConstraints], "0.02", "test")
        .beyond_resolution()
}

#[test]
fn the_strict_policy_reads_every_exchange_case_as_strict_reading_does() {
    for name in CASES {
        let bytes = case(name);
        let opened = open(&bytes, &IgesRepairPolicy::strict());
        match read_iges(&bytes) {
            Ok(file) => {
                let opened = opened.unwrap_or_else(|e| panic!("{name}: {e:?}"));
                assert_eq!(opened.file(), &file, "{name}");
                assert!(opened.record().components.is_empty(), "{name}");
                assert!(opened.derivative().is_none(), "{name}");
                assert!(!opened.repaired(), "{name}");
            }
            Err(refusal) => assert_eq!(opened.unwrap_err(), refusal, "{name}"),
        }
    }
}

#[test]
fn an_exact_file_is_never_repaired() {
    for name in &CASES[..5] {
        let bytes = case(name);
        let opened = open(&bytes, &gaps_only()).unwrap_or_else(|e| panic!("{name}: {e:?}"));
        assert_eq!(opened.file(), &read_iges(&bytes).unwrap(), "{name}");
        assert!(opened.record().components.is_empty(), "{name}");
        assert!(opened.record().derivative.is_none(), "{name}");
    }
}

#[test]
fn a_component_no_operation_repairs_is_refused_with_its_measured_gaps() {
    let bytes = case(GAP);
    let opened = open(&bytes, &gaps_only()).unwrap();
    let record = opened.record();
    assert_eq!(record.format, IGES_REPAIR_FORMAT);
    assert_eq!(record.mm_per_unit, "1");
    assert_eq!(record.resolution_mm.as_deref(), Some("0.000001"));
    assert!(record.derivative.is_none());
    let [component] = record.components.as_slice() else {
        panic!("one component: {:?}", record.components);
    };
    assert_eq!(component.outcome, IgesOutcome::Refused);
    assert_eq!(component.faces, ["D15", "D31", "D47", "D63", "D79", "D95"]);
    assert!(matches!(
        &component.refusal,
        Some(ImportRefusal::NotSolid { detail, .. }) if detail.contains("do not meet exactly")
    ));
    assert!(component.movements.is_empty());
    // Both uses of the short segment stop 0.01 mm short of the corner.
    let gaps: Vec<_> = component
        .gaps
        .iter()
        .map(|g| {
            (
                g.face.as_str(),
                g.pieces.clone(),
                g.distance_lower_mm.as_str(),
                g.distance_upper_mm.as_str(),
            )
        })
        .collect();
    assert_eq!(
        gaps,
        [
            ("D15", ["D3".to_string(), "D5".to_string()], "0.01", "0.01"),
            (
                "D79",
                ["D71".to_string(), "D73".to_string()],
                "0.01",
                "0.01"
            ),
        ]
    );
    assert_eq!(component.gaps[0].from_mm, ["0", "19.99", "0"]);
    // The boundary is a 142 of model-space curve D11, preferring model space,
    // with no parameter-space curve.
    assert_eq!(component.gaps[0].boundary, "D13");
    assert_eq!(component.gaps[0].model_curves, ["D11"]);
    assert!(component.gaps[0].parameter_curves.is_empty());
    assert_eq!(component.gaps[0].preference, Some(2));
    assert_eq!(component.gaps[0].to_mm, ["0", "20", "0"]);
    assert!(opened.file().solids.is_empty() && opened.file().surface_models.is_empty());
    assert_eq!(opened.first_refusal(), component.refusal.as_ref());
}

#[test]
fn units_and_resolution_are_kept_as_written() {
    // The same file in inches: every length and the resolution scale by 25.4.
    let text = String::from_utf8(case(GAP)).unwrap();
    let inches = text.replacen(",1.,2,2HMM,", ",1.,1,2HIN,", 1);
    assert_ne!(inches, text);
    let opened = open(inches.as_bytes(), &gaps_only()).unwrap();
    let record = opened.record();
    assert_eq!(record.mm_per_unit, "25.4");
    assert_eq!(record.resolution_mm.as_deref(), Some("0.0000254"));
    let gap = &record.components[0].gaps[0];
    assert_eq!(gap.distance_lower_mm, "0.254");
    assert_eq!(gap.to_mm, ["0", "508", "0"]);
}

#[test]
fn a_policy_is_explicit_and_within_rule_t3() {
    let bytes = case(GAP);
    let refused = |policy: IgesRepairPolicy| {
        matches!(
            open(&bytes, &policy),
            Err(ImportRefusal::InvalidDecision { id, .. }) if id == "iges-repair-policy"
        )
    };
    let close = IgesRepairOperation::CloseTrimGaps;
    assert!(refused(IgesRepairPolicy::new(&[close], "0.02", " ")));
    assert!(refused(IgesRepairPolicy::new(&[close], "0", "test")));
    assert!(refused(IgesRepairPolicy::new(&[close], "0.2", "test")));
    assert!(refused(IgesRepairPolicy::new(&[close], "1/3", "test")));
    assert!(refused(IgesRepairPolicy::new(
        &[close, close],
        "0.02",
        "test"
    )));
    let mut representation = IgesRepairPolicy::new(&[close], "0.02", "test");
    representation.representation_error_mm = "-0.001".into();
    assert!(refused(representation));
    let mut format = IgesRepairPolicy::strict();
    format.format = "catallax-iges-repair-policy/0".into();
    assert!(refused(format));
    // Without an operation the strict refusal is returned unchanged.
    assert_eq!(
        open(&bytes, &IgesRepairPolicy::strict()).unwrap_err(),
        read_iges(&bytes).unwrap_err()
    );
    // The bytes must be the ones named.
    assert!(matches!(
        open_iges(
            &bytes,
            &"0".repeat(64),
            "case",
            &gaps_only(),
            &Decider::default()
        ),
        Err(ImportRefusal::HashMismatch { .. })
    ));
}

#[test]
fn a_record_reopens_only_against_its_source_and_policy() {
    let bytes = case(GAP);
    let opened = open(&bytes, &gaps_only()).unwrap();
    let text = serde_json::to_string(opened.record()).unwrap();
    let record: IgesRepairRecord = serde_json::from_str(&text).unwrap();
    assert_eq!(&record, opened.record());
    let again = reopen_iges(&bytes, &record, &Decider::default()).unwrap();
    assert_eq!(again.record(), opened.record());
    assert!(matches!(
        reopen_iges(&case(CASES[0]), &record, &Decider::default()),
        Err(ImportRefusal::HashMismatch { .. })
    ));
    let mut edited = record.clone();
    edited.components[0].gaps.pop();
    assert!(matches!(
        reopen_iges(&bytes, &edited, &Decider::default()),
        Err(ImportRefusal::ValidationFailed { .. })
    ));
}

fn close(limit: &str) -> IgesRepairPolicy {
    IgesRepairPolicy::new(&[IgesRepairOperation::CloseTrimGaps], limit, "test").beyond_resolution()
}

fn only(opened: &catallax_import::OpenedIges) -> &IgesComponent {
    let [component] = opened.record().components.as_slice() else {
        panic!("{:?}", opened.record());
    };
    component
}

fn detail(component: &IgesComponent) -> &str {
    match &component.repair_refusal {
        Some(ImportRefusal::ValidationFailed { detail, .. }) => detail,
        other => panic!("{other:?}"),
    }
}

/// Builds a repaired file and returns the measured volume or area of its one
/// body, which must contain \`expected\`, and its kind.
fn build(bytes: &[u8], policy: &IgesRepairPolicy, expected: i64) -> BodyKind {
    let mut model = Model::new();
    let (bodies, _) =
        import_iges_repaired(&mut model, bytes, &sha256_hex(bytes), "case", policy, None)
            .unwrap_or_else(|e| panic!("{e:?}"));
    let [body] = bodies.as_slice() else {
        panic!("{bodies:?}");
    };
    let kind = model.body(*body).kind;
    let value = match kind {
        BodyKind::Solid => {
            assert_eq!(model.faces_of_body(*body).len(), 6);
            volume(&model, *body, &Accuracy::default(), &mut Decider::default())
        }
        _ => area(&model, *body, &Accuracy::default(), &mut Decider::default()),
    }
    .unwrap()
    .value;
    let q = Rational::from_i64(expected);
    assert!(value.lo <= q && q <= value.hi, "{value:?}");
    assert!(
        model
            .body(*body)
            .marks
            .iter()
            .any(|m| m.code == IGES_REPAIR_MARK)
    );
    kind
}

#[test]
fn the_box_closes_its_gap_by_extending_the_shared_segment_to_its_corner() {
    let bytes = case(GAP);
    let opened = open(&bytes, &close("0.02")).unwrap();
    let component = only(&opened);
    assert_eq!(component.outcome, IgesOutcome::Repaired, "{component:?}");
    let moved: Vec<(Vec<String>, IgesEntityKind, &str, &str, &str)> = component
        .movements
        .iter()
        .map(|m| {
            (
                m.before.clone(),
                m.entity_kind,
                m.displacement_upper_mm.as_str(),
                m.stored_mm.as_str(),
                m.cap_mm.as_str(),
            )
        })
        .collect();
    let names = |n: &[&str]| n.iter().map(|s| s.to_string()).collect::<Vec<_>>();
    // The segment's two uses move 0.01 mm along their own line, to where the
    // other pieces meet; rule T4 stores 0.011 mm, inside the opt-in cap.
    assert_eq!(
        moved,
        [
            (
                names(&["D3"]),
                IgesEntityKind::Edge,
                "0.01",
                "0.011",
                "0.02"
            ),
            (
                names(&["D73"]),
                IgesEntityKind::Edge,
                "0.01",
                "0.011",
                "0.02"
            ),
            (
                names(&["D3:2", "D73:1"]),
                IgesEntityKind::Vertex,
                "0.01",
                "0.011",
                "0.02"
            ),
        ]
    );
    assert!(component.movements.iter().all(|m| m.beyond_resolution));
    assert_eq!(component.movements[2].uses, ["D15", "D79"]);
    assert!(component.gaps.is_empty());
    assert_eq!(build(&bytes, &close("0.02"), 6000), BodyKind::Solid);
    // Reopening measures again and gives the same record.
    let again = reopen_iges(&bytes, opened.record(), &Decider::default()).unwrap();
    assert_eq!(again.record(), opened.record());
}

#[test]
fn the_box_needs_an_opt_in_at_least_rule_t4s_stored_movement() {
    let bytes = case(GAP);
    // The edge stores 0.011 mm: over the automatic 0.01 mm edge cap and an
    // opt-in just below it, inside an opt-in at it.
    for limit in ["0.01", "0.0109"] {
        let opened = open(&bytes, &close(limit)).unwrap();
        let component = only(&opened);
        assert_eq!(component.outcome, IgesOutcome::Refused, "{limit}");
        assert!(
            detail(component).contains("rule T3 cap"),
            "{limit}: {}",
            detail(component)
        );
        assert!(opened.file().solids.is_empty());
    }
    assert_eq!(build(&bytes, &close("0.011"), 6000), BodyKind::Solid);
    // 0.01 mm is far beyond the file's 1e-6 mm resolution.
    let within = IgesRepairPolicy::new(&[IgesRepairOperation::CloseTrimGaps], "0.02", "test");
    let opened = open(&bytes, &within).unwrap();
    assert!(detail(only(&opened)).contains("beyond the file's resolution"));
}

#[test]
fn the_segment_closes_in_either_written_direction() {
    let text = String::from_utf8(case(GAP)).unwrap();
    let (forward, backward) = (
        "110,0.0,0.0,0.0,0.0,19.99,0.0;",
        "110,0.0,19.99,0.0,0.0,0.0,0.0;",
    );
    // Swap the two uses' written directions.
    let flipped = text
        .replacen(forward, "@", 1)
        .replacen(backward, forward, 1)
        .replacen("@", backward, 1);
    assert_ne!(flipped, text);
    let opened = open(flipped.as_bytes(), &close("0.02")).unwrap();
    let vertex = &only(&opened).movements[2];
    assert_eq!(vertex.before, ["D3:1", "D73:2"]);
    assert_eq!(
        build(flipped.as_bytes(), &close("0.02"), 6000),
        BodyKind::Solid
    );
}

/// A planar sheet in z = 0 on a 20 x 20 patch, bounded by line pieces given
/// as their (x, y) ends in loop order.
fn sheet(pieces: &[([&str; 2], [&str; 2])]) -> Vec<u8> {
    let mut f = Fixture::new();
    let plane = f.patch([[0, 0, 0], [20, 0, 0], [0, 20, 0], [20, 20, 0]]);
    let lines: Vec<usize> = pieces
        .iter()
        .map(|(a, b)| {
            f.add(
                110,
                0,
                0,
                &format!("{},{},0.,{},{},0.", a[0], a[1], b[0], b[1]),
            )
        })
        .collect();
    f.face(plane, &lines);
    f.bytes()
}

#[test]
fn an_open_sheet_closes_its_corner_on_its_own_lines() {
    let bytes = sheet(&[
        (["0.", "0."], ["19.99", "0."]),
        (["20.", "0."], ["20.", "20."]),
        (["20.", "20."], ["0.", "20."]),
        (["0.", "20."], ["0.", "0."]),
    ]);
    assert!(read_iges(&bytes).is_err());
    let opened = open(&bytes, &close("0.02")).unwrap();
    assert_eq!(only(&opened).outcome, IgesOutcome::Repaired);
    assert_eq!(build(&bytes, &close("0.02"), 400), BodyKind::Surface);
}

#[test]
fn two_lines_short_of_their_corner_both_extend_to_where_they_meet() {
    let bytes = sheet(&[
        (["0.", "0."], ["19.99", "0."]),
        (["20.", "0.01"], ["20.", "20."]),
        (["20.", "20."], ["0.", "20."]),
        (["0.", "20."], ["0.", "0."]),
    ]);
    let opened = open(&bytes, &close("0.02")).unwrap();
    let component = only(&opened);
    assert_eq!(component.outcome, IgesOutcome::Repaired, "{component:?}");
    let kinds: Vec<IgesEntityKind> = component.movements.iter().map(|m| m.entity_kind).collect();
    assert_eq!(
        kinds,
        [
            IgesEntityKind::Edge,
            IgesEntityKind::Edge,
            IgesEntityKind::Vertex,
            IgesEntityKind::Vertex
        ]
    );
    assert_eq!(build(&bytes, &close("0.02"), 400), BodyKind::Surface);
}

#[test]
fn a_gap_two_points_could_close_is_refused_and_nothing_moves() {
    // Both ends lie on one line, so either could move to the other.
    let bytes = sheet(&[
        (["0.", "0."], ["10.", "0."]),
        (["10.01", "0."], ["20.", "0."]),
        (["20.", "0."], ["20.", "20."]),
        (["20.", "20."], ["0.", "20."]),
        (["0.", "20."], ["0.", "0."]),
    ]);
    let opened = open(&bytes, &close("0.02")).unwrap();
    let component = only(&opened);
    assert_eq!(component.outcome, IgesOutcome::Refused);
    assert!(
        detail(component).contains("the file does not choose"),
        "{}",
        detail(component)
    );
    assert!(component.movements.is_empty());
    assert_eq!(component.gaps.len(), 1);
    assert!(opened.file().surface_models.is_empty());
}

#[test]
fn a_short_feature_beside_a_closed_gap_is_kept_apart_by_rule_t5() {
    // A 0.005 mm piece at the corner: extending the bottom line to it would
    // leave the next piece 0.005 mm from a line stored at 0.011 mm.
    let bytes = sheet(&[
        (["0.", "0."], ["19.99", "0."]),
        (["20.", "0."], ["20.", "0.005"]),
        (["20.", "0.005"], ["20.", "20."]),
        (["20.", "20."], ["0.", "20."]),
        (["0.", "20."], ["0.", "0."]),
    ]);
    let opened = open(&bytes, &close("0.02")).unwrap();
    let component = only(&opened);
    assert_eq!(component.outcome, IgesOutcome::Refused);
    assert!(
        detail(component).contains("rule T5"),
        "{}",
        detail(component)
    );
}
