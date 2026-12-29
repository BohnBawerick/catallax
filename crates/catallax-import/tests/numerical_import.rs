//! Numerical source admission retains its category even for zero residuals.

mod common;
#[path = "common/prism.rs"]
mod prism;

use catallax_import::{
    ImportRefusal, import_step_bodies,
    numerical::{self, ImportError, NumericalImport, StepImport},
    sha256_hex,
};
use catallax_numbers::{Decider, NumericalCheck, Real, with_operation_budget};
use catallax_recipe::StepId;
use catallax_shapes::{Curve, Point3, Pose, Surface};
use catallax_step::numerical::{NumericalStepOptions, build as export};
use catallax_topology::{Model, block, numerical as n};
use common::{BoxFixture, box_step, box_with_placement, boxes_step, r};

fn checked(source: &[u8]) -> Result<StepImport, ImportError> {
    numerical::import_step(
        source,
        &sha256_hex(source),
        &StepId::new("source").unwrap(),
        &n::NumericalOptions::default(),
        &mut Decider::default(),
    )
}
fn admitted(source: &[u8]) -> NumericalImport {
    let StepImport::Numerical(imported) = checked(source).unwrap() else {
        panic!("control must use the numerical path")
    };
    *imported
}
fn displaced_carrier(z: &str, width: &str, multi: bool) -> Vec<u8> {
    let fixture = BoxFixture::new([width, "1", "1"]);
    let text = if multi {
        let mut other = BoxFixture::new([width, "1", "1"]);
        other.origin[0] = r("5");
        boxes_step(&[fixture, other])
    } else {
        box_step(fixture)
    };
    let line = text
        .lines()
        .rfind(|line| line.contains("CARTESIAN_POINT("))
        .unwrap();
    let (prefix, _) = line.split_once(",(").unwrap();
    text.replacen(line, &format!("{prefix},(0.,0.,{z}));"), 1)
        .into_bytes()
}

#[test]
fn a_measured_gap_has_numerical_checks_and_separate_source_history() {
    let source = box_with_placement(5, Some(["0.000001", "0", "1"]), Some(["1", "0", "0"]));
    let imported = admitted(source.as_bytes());
    assert_eq!(imported.bodies().len(), 1);
    assert_eq!(
        imported.record().source.sha256,
        sha256_hex(source.as_bytes())
    );
    let body = &imported.bodies()[0].1;
    assert_eq!(body.options().tolerance_mm, r("0.01"));
    assert_eq!(body.counts().faces, 6);
    let records = body
        .evidence()
        .checks()
        .iter()
        .filter_map(|check| match check {
            NumericalCheck::Samples { name, samples, .. } => Some((name, samples)),
            _ => None,
        })
        .collect::<Vec<_>>();
    assert!(!records.is_empty());
    for (name, samples) in records {
        for sample in samples {
            // The top is out of true by 0.00001 mm across the box, and its corners
            // are on it. What is left is the error of a binary64 reading.
            assert!(sample.distance_upper_mm < r("1e-12"), "{name}");
        }
    }
    // Every vertex of the body's model stores a tolerance, because a
    // vertex is a rounded point. An edge stores one unless its curve lies
    // exactly on both of its surfaces, which re-tightens it to exact.
    assert_eq!(body.topology_faults(), Vec::new());
    assert!(!body.tolerances().entities.is_empty());
    for entity in &body.tolerances().entities {
        let stored = body.stored_tolerance(entity.kind, &entity.key);
        assert!(
            stored.is_some()
                || entity.kind == catallax_topology::numerical::tolerance::EntityKind::Edge,
            "{}",
            entity.key
        );
        assert!(stored.is_none_or(|stored| stored.mm() == &entity.tolerance_mm));
    }
}

/// One corner of a drilled plate is written 3 µm off the three flats it is a
/// corner of. It is where they meet, so the plate has no gap and what is made from
/// it has none.
#[test]
fn a_corner_written_off_its_flats_is_where_they_meet() {
    let outline =
        [[0., 0.], [20., 0.], [20., 12.], [0., 12.]].map(|p| ([p[0] - 5., p[1] - 5.], None));
    let text = String::from_utf8(prism::prism(&outline, 5., Some(1.2))).unwrap();
    let corner = "#1=CARTESIAN_POINT('',(-5.0,-5.0,0.0));";
    let off = "#1=CARTESIAN_POINT('',(-4.9983,-4.9983,0.0017));";
    let imported = admitted(text.replace(corner, off).as_bytes());
    let definition = imported.bodies()[0].1.definition();
    let at = |p: [&str; 3]| p.map(r);
    let mut places: Vec<_> = definition
        .vertices
        .iter()
        .map(|v| v.position.clone())
        .collect();
    assert!(places.contains(&at(["-5", "-5", "0"])));
    assert!(!places.contains(&at(["-4.9983", "-4.9983", "0.0017"])));
    // The three flats say how far their corner went.
    let bounds = &imported.record().face_tolerances;
    assert_eq!(bounds.len(), 3);
    for bound in bounds {
        let moved = r(&bound.deviation_upper_mm);
        assert!(moved > r("0.00294") && moved < r("0.00295"), "{bound:?}");
    }
    // Every other corner is where the file has it.
    places.sort();
    let mut written: Vec<_> = checked_corners(&text);
    written.sort();
    assert_eq!(places, written);
}

/// The places of a file's vertices.
fn checked_corners(text: &str) -> Vec<[catallax_numbers::Rational; 3]> {
    let solid = catallax_import::read_step(text.as_bytes())
        .unwrap()
        .solids
        .remove(0);
    let edges = solid
        .faces
        .iter()
        .flat_map(|face| &face.loops)
        .flat_map(|bound| &bound.edges);
    let ends = edges.flat_map(|edge| [&edge.start, &edge.end]);
    let named: std::collections::BTreeMap<_, _> =
        ends.map(|v| (&v.name, v.point.clone())).collect();
    named.into_values().collect()
}

#[test]
fn a_previously_supported_source_keeps_the_certified_path() {
    let source = box_step(BoxFixture::new(["2", "3", "4"]));
    let StepImport::Certified(imported) = checked(source.as_bytes()).unwrap() else {
        panic!("clean source changed category")
    };
    assert_eq!(imported.bodies().len(), 1);
    assert!(imported.model().check(imported.bodies()[0]).is_empty());
    assert_eq!(imported.source_sha256(), sha256_hex(source.as_bytes()));
}

#[test]
fn oblique_repaired_planes_retain_their_frames_and_checked_trims() {
    let source = box_with_placement(5, Some(["0.000001", "0", "1"]), Some(["1", "0", "0"]));
    // An independent rigid 3-4-5 rotation of every source point and direction.
    let source = source
        .lines()
        .map(|line| {
            if !line.contains("CARTESIAN_POINT(") && !line.contains("DIRECTION(") {
                return line.to_owned();
            }
            let (prefix, coordinates) = line.split_once(",(").unwrap();
            let p = coordinates
                .trim_end_matches("));")
                .split(',')
                .map(|value| r(value.trim_end_matches('.')))
                .collect::<Vec<_>>();
            let q = [
                (&r("3") * &p[0] - &r("4") * &p[2]) / r("5"),
                p[1].clone(),
                (&r("4") * &p[0] + &r("3") * &p[2]) / r("5"),
            ];
            format!(
                "{prefix},({},{},{}));",
                common::dec(&q[0]),
                common::dec(&q[1]),
                common::dec(&q[2])
            )
        })
        .collect::<Vec<_>>()
        .join("\n");
    let imported = admitted(source.as_bytes());
    let body = &imported.bodies()[0].1;
    assert_eq!(body.counts().faces, 6);
    assert!(body.definition().faces.iter().any(|face| {
        let Surface::Plane(plane) = &face.surface else {
            return false;
        };
        [
            plane.normal.x.rational_ref(),
            plane.normal.y.rational_ref(),
            plane.normal.z.rational_ref(),
        ]
        .iter()
        .filter(|q| q.is_some_and(|q| !q.is_zero()))
        .count()
            == 2
    }));
    assert!(
        body.evidence()
            .checks()
            .iter()
            .filter_map(|check| match check {
                NumericalCheck::Samples { samples, .. } => Some(samples),
                _ => None,
            })
            .flatten()
            .all(|sample| sample.distance_upper_mm <= r("0.01"))
    );
}

#[test]
fn a_gap_up_to_the_cap_is_admitted_and_a_wider_one_or_a_finer_request_refuses() {
    let imported = admitted(&displaced_carrier("1.009", "1", false));
    assert_eq!(imported.bodies()[0].1.options().tolerance_mm, r("0.01"));
    assert!(checked(&displaced_carrier("1.0101", "1", false)).is_err());
    let within = |top: &str, tolerance: &str| {
        let source = displaced_carrier(top, "1", false);
        numerical::import_step(
            &source,
            &sha256_hex(&source),
            &StepId::new("source").unwrap(),
            &n::NumericalOptions {
                tolerance_mm: r(tolerance),
                vertex_tolerance_mm: None,
            },
            &mut Decider::default(),
        )
    };
    assert!(within("1.005", "0.001").is_err());
    // A caller may allow up to 0.1 mm, for a gap of any size within it.
    for (top, tolerance) in [("1.005", "0.05"), ("1.03", "0.05"), ("1.05", "0.1")] {
        let imported = within(top, tolerance).unwrap_or_else(|e| panic!("{top}: {e:?}"));
        assert!(matches!(imported, StepImport::Numerical(_)), "{top}");
    }
    assert!(within("1.06", "0.05").is_err());
    assert!(within("1.005", "0.2").is_err());
}

#[test]
fn the_exact_entry_rolls_back_all_source_solids_on_failure() {
    let mut model = Model::new();
    let prior = block(&mut model, [r("2"), r("3"), r("4")], &Pose::identity()).unwrap();
    let counts = model.counts(prior);
    let mut expected = model.clone();
    let expected_next = block(&mut expected, [r("7"), r("8"), r("9")], &Pose::identity()).unwrap();
    let source = displaced_carrier("1.02", "1", true);
    assert!(
        import_step_bodies(
            &mut model,
            &source,
            &sha256_hex(&source),
            &StepId::new("source").unwrap()
        )
        .is_err()
    );
    assert_eq!(model.counts(prior), counts);
    assert!(model.check(prior).is_empty());
    let next = block(&mut model, [r("7"), r("8"), r("9")], &Pose::identity()).unwrap();
    assert_eq!(next, expected_next);
    assert_eq!(
        model.faces_of_body(next),
        expected.faces_of_body(expected_next)
    );
}

#[test]
fn exhausted_source_queries_return_no_numerical_body() {
    let source = displaced_carrier("1.001", "1", false);
    let (result, work) = with_operation_budget(1, || checked(&source));
    assert!(work.exhausted);
    assert!(matches!(
        result,
        Err(ImportError::Source(ImportRefusal::ResourceLimit))
    ));
}

#[test]
fn true_crossings_are_not_repaired_numerically() {
    let mut soup = common::Soup::new();
    soup.box_(["0", "0", "0"], ["2", "2", "2"]);
    soup.box_(["1", "1", "1"], ["3", "3", "3"]);
    assert!(matches!(
        checked(soup.finish().as_bytes()),
        Err(ImportError::Source(ImportRefusal::SelfIntersecting { .. }))
    ));
}

fn translate(p: &Point3, delta: &[Real; 3]) -> Point3 {
    Point3::new(&p.x + &delta[0], &p.y + &delta[1], &p.z + &delta[2])
}

#[test]
fn a_numerical_source_takes_a_pose_edit_and_writes_approximate_step() {
    let source = box_with_placement(5, Some(["0.000001", "0", "1"]), Some(["1", "0", "0"]));
    let imported = admitted(source.as_bytes());
    let original = &imported.bodies()[0].1;
    let mut definition = original.definition().clone();
    let shift = [r("3"), r("5"), r("7")];
    let delta = shift.clone().map(Real::from);
    for vertex in &mut definition.vertices {
        for i in 0..3 {
            vertex.position[i] = &vertex.position[i] + &shift[i];
        }
    }
    for edge in &mut definition.edges {
        let Curve::Line(line) = &mut edge.curve else {
            unreachable!()
        };
        line.origin = translate(&line.origin, &delta);
    }
    for face in &mut definition.faces {
        let Surface::Plane(plane) = &mut face.surface else {
            unreachable!()
        };
        plane.origin = translate(&plane.origin, &delta);
    }
    let moved = n::build(
        definition,
        original.options().clone(),
        &mut Decider::default(),
    )
    .unwrap();
    let step = export(
        &moved,
        &NumericalStepOptions::default(),
        &mut Decider::default(),
    )
    .unwrap();
    assert!(String::from_utf8_lossy(step.bytes()).contains("numerical approximate"));
    assert!(step.report().max_scalar_rounding_error_mm <= step.report().scalar_rounding_limit_mm);
    let dir = std::env::temp_dir().join(format!("cx-import-numerical-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("answer.step");
    std::fs::write(&path, step.bytes()).unwrap();
    step.check_written(&std::fs::read(&path).unwrap(), &mut Decider::default())
        .unwrap();
    std::fs::remove_dir_all(&dir).unwrap();
}
