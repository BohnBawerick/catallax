//! The explicit IGES repair route. Strict reading stays as it was; a repair
//! runs only for operations a caller's policy selects, and every component's
//! outcome is recorded against the immutable source.

use catallax_import::iges_repair::{IGES_REPAIR_FORMAT, IgesOutcome};
use catallax_import::{
    IgesRepairOperation, IgesRepairPolicy, IgesRepairRecord, ImportRefusal, open_iges, read_iges,
    reopen_iges, sha256_hex,
};
use catallax_numbers::Decider;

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
        Some(ImportRefusal::NotSolid { detail }) if detail.contains("do not meet exactly")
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
