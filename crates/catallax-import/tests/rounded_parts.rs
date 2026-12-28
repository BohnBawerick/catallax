//! Exact import of parts whose file rounds coordinates to binary floating
//! point: rounds that touch or cross their walls, bands of one cylinder either
//! side of a groove, and flats and a cylinder turned by an angle no decimal
//! holds.
//!
//! The files are generated here, in the shapes of public parts that stayed
//! approximate: a rounded rubber strip, a heat-set insert and a hex standoff.
//! No published file is copied.

#[path = "common/prism.rs"]
mod prism;

use catallax_import::tolerant::opened::{self, BodyView};
use catallax_import::{ImportRefusal, Imported, apply, rebuild, sha256_hex};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use catallax_topology::Model;
use prism::{Corner, Part, Rim, prism};

/// A 40 x 19.6 x 10 mm block whose upright corners have 3 mm rounds. The
/// rounds touch the short sides and meet the long ones 0.2 mm before they
/// would touch them, at points no decimal holds. Two of them are written a few
/// binary64 steps off, in their centres or radii.
fn rounded_block() -> Vec<u8> {
    let reach = (9f64 - 2.8 * 2.8).sqrt();
    let round = |x: f64, y: f64, r: f64| Some(([x, y], r));
    prism(
        &[
            ([3. - reach, 0.2], None),
            ([37. + reach, 0.2], round(37., 3., 3.)),
            ([40., 3.], None),
            ([40., 17.], round(37.00000000000001, 17., 2.999999999999999)),
            ([37. + reach, 19.8], None),
            ([3. - reach, 19.8], round(3., 17., 2.9999999999999996)),
            ([0., 17.], None),
            (
                [0., 3.],
                round(3.000000000000001, 3.000000000000001, 2.999999999999999),
            ),
        ],
        10.,
        None,
    )
}

/// A hex standoff 5.5 mm across its flats with a 3 mm hole, turned by an angle
/// no decimal holds. One side bulges in an arc of radius 4 mm.
fn standoff() -> Vec<u8> {
    let radius = 5.5 / 3f64.sqrt();
    let corner = |k: usize| {
        let turn = (0.3 + k as f64) * std::f64::consts::FRAC_PI_3;
        [radius * turn.cos(), radius * turn.sin()]
    };
    let outline: Vec<Corner> = (0..6)
        .map(|k| {
            let (a, b) = (corner(k), corner((k + 1) % 6));
            let arc = (k == 0).then(|| {
                let middle = [(a[0] + b[0]) / 2., (a[1] + b[1]) / 2.];
                let back = (16. - radius * radius / 4.).sqrt();
                let out = middle[0].hypot(middle[1]);
                (middle.map(|c| c - c / out * back), 4.)
            });
            (a, arc)
        })
        .collect();
    prism(&outline, 12., Some(1.5))
}

/// An upright round bar of 2 mm radius with a groove 0.5 mm deep. The bands
/// either side of the groove are pieces of one cylinder, 1 mm apart.
fn grooved_bar() -> Vec<u8> {
    let mut part = Part::default();
    let rims: Vec<Rim> = [(0., 2.), (1., 2.), (1., 1.5), (2., 1.5), (2., 2.), (3., 2.)]
        .into_iter()
        .map(|(z, r)| part.rim(0., 0., z, r))
        .collect();
    for (low, radius) in [(0, 2.), (2, 1.5), (4, 2.)] {
        part.wall(rims[low], rims[low + 1], radius, true);
    }
    for (outer, inner, z, up) in [
        (0, None, 0., false),
        (1, Some(2), 1., true),
        (4, Some(3), 2., false),
        (5, None, 3., true),
    ] {
        let mut bounds = vec![vec![(rims[outer].2, up)]];
        bounds.extend(inner.map(|k: usize| vec![(rims[k].2, !up)]));
        let frame = part.level(0., 0., z);
        let plane = part.add(format!("PLANE('',#{frame})"));
        part.face(plane, &bounds, up);
    }
    part.finish()
}

/// Imports inside the default allowance.
fn import(source: &[u8]) -> Result<(Model, Imported), ImportRefusal> {
    let mut model = Model::new();
    let (result, work) = with_operation_budget(20_000_000, || {
        apply(
            &mut model,
            source,
            "part.step",
            &Default::default(),
            &[],
            None,
        )
    });
    assert!(!work.exhausted, "the import spent its allowance");
    result.map(|imported| (model, imported))
}

/// Imports one exact solid of the given volume, whose record replays.
fn solid(source: &[u8], expected: f64) -> Imported {
    let (model, imported) = import(source).unwrap();
    let [(_, body)] = imported.bodies[..] else {
        panic!("one solid: {:?}", imported.bodies)
    };
    assert!(model.check(body).is_empty());
    let measured = volume(&model, body, &Accuracy::default(), &mut Decider::default())
        .unwrap()
        .value;
    for end in [measured.lo, measured.hi] {
        assert!((end.to_f64_nearest() / expected - 1.).abs() < 1e-9, "{end}");
    }
    let replayed = rebuild(
        &mut Model::new(),
        source,
        &Default::default(),
        &imported.record,
        None,
    )
    .unwrap();
    assert_eq!(replayed.record, imported.record);
    imported
}

/// Opens the swept dome inside the default allowance as an approximate solid,
/// and gives its tolerance in millimetres.
fn open_dome(source: &[u8]) -> Rational {
    let (opened, work) = with_operation_budget(20_000_000, || {
        opened::open_step(
            source,
            &sha256_hex(source),
            &StepId::new("dome").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    let opened = opened.unwrap();
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("an approximate solid: {:?}", opened.first_refusal())
    };
    let mut warnings = import.evidence().warnings.iter();
    assert!(warnings.all(|warning| warning.code != "native-fit-unproved"));
    let tolerance = import.bodies()[body].definition().maximum_tolerance_mm();
    tolerance.clone()
}

const DOME: &str = include_str!("fixtures/rounded/swept-dome-off-its-axis.step");

#[test]
fn a_failed_nearest_point_search_is_not_a_tolerance() {
    // The dome's rims lie on it to within rounding. A search that settles on
    // the far pass of the surface reads a gap of 0.02 mm instead.
    let tolerance = open_dome(DOME.as_bytes());
    assert!(
        tolerance < Rational::parse("0.00001").unwrap(),
        "{tolerance}"
    );
}

#[test]
fn a_real_gap_opens_inside_the_allowance_as_its_own_width() {
    // The dome's arc: its radius and its centre's distance from the axis. The
    // upper rim is written at the height the arc has at radius 1.
    let (arc, off) = (3.35f64, 0.034);
    let height = (arc * arc - (1. + off) * (1. + off)).sqrt();
    for radius in [1.002, 1.01, 1.02, 1.2, 0.98, 0.8] {
        let source = DOME
            .replace(
                "#9=CARTESIAN_POINT('',(1.0,",
                &format!("#9=CARTESIAN_POINT('',({radius:?},"),
            )
            .replace(
                "#15=CIRCLE('',#14,1.0)",
                &format!("#15=CIRCLE('',#14,{radius:?})"),
            );
        assert_eq!(source.matches(&format!("{radius:?}")).count(), 2);
        // The trimmed arc passes the rim on one side of its centre only. The
        // circle it is cut from comes nearer the widest rim on the other.
        let gap = ((radius + off).hypot(height) - arc).abs();
        let tolerance = open_dome(source.as_bytes()).to_f64_nearest();
        assert!(
            tolerance >= gap - 1e-9 && tolerance <= gap + 1e-5,
            "rim {radius}: {tolerance} for a gap of {gap}"
        );
    }
}

/// Every movement a record states, none of which may pass 1 nm.
fn movements(imported: &Imported) -> Vec<Rational> {
    let limit = Rational::parse("0.000001").unwrap();
    let moved: Vec<Rational> = imported
        .record
        .face_tolerances
        .iter()
        .map(|face| Rational::parse(&face.deviation_upper_mm).unwrap())
        .collect();
    assert!(moved.iter().all(|moved| *moved <= limit), "{moved:?}");
    moved
}

#[test]
fn rounds_that_touch_and_cross_their_walls_are_fitted_to_them() {
    let round = (2.8 * (9f64 - 2.8 * 2.8).sqrt() + 9. * (2.8f64 / 3.).asin()) / 2.;
    let imported = solid(&rounded_block(), (784. - 4. * (8.4 - round)) * 10.);
    assert!(imported.derivative.is_none());
    assert!(!movements(&imported).is_empty());
}

#[test]
fn bands_of_one_cylinder_either_side_of_a_groove_are_apart() {
    let imported = solid(&grooved_bar(), std::f64::consts::PI * (4. + 2.25 + 4.));
    assert!(imported.record.face_tolerances.is_empty());
    assert!(imported.derivative.is_none());
}

#[test]
fn a_standoff_turned_by_an_awkward_angle_is_exact_whatever_its_file_states() {
    let side = 5.5 / 3f64.sqrt();
    let half = (side / 8.).asin();
    let bulge = 16. * (half - half.sin() * half.cos());
    let hexagon = 5.5 * 5.5 * 3f64.sqrt() / 2.;
    let hole = std::f64::consts::PI * 2.25;
    let volume = (hexagon + bulge - hole) * 12.;
    let source = standoff();
    let imported = solid(&source, volume);
    // The written file is the source of truth, so no corrected copy is made.
    assert!(imported.derivative.is_none());
    movements(&imported);
    // Many files state an uncertainty their own numbers cannot keep.
    let text = String::from_utf8(source).unwrap();
    let strict = text.replace("LENGTH_MEASURE(1.E-07)", "LENGTH_MEASURE(1.E-17)");
    assert_ne!(strict, text);
    solid(strict.as_bytes(), volume);
}

#[test]
fn a_wall_that_misses_the_others_by_more_than_a_nanometre_is_not_fitted() {
    // One round's centre is written 3 nm from where its walls put it.
    let text = String::from_utf8(standoff()).unwrap();
    let hole = "CYLINDRICAL_SURFACE('',";
    assert!(text.contains(hole));
    let radius = text.replace(",1.5);", ",1.500003);");
    assert_ne!(radius, text);
    let one = radius.replacen(",1.500003);", ",1.5);", 1);
    assert_ne!(one, radius);
    assert!(import(one.as_bytes()).is_err());
}

/// Records that the version before the whole solid was fitted wrote of these
/// files. They bound a repair that is made in another way now.
#[test]
fn a_record_of_an_earlier_repair_says_to_import_again() {
    for (source, saved) in [
        (
            rounded_block(),
            include_str!("fixtures/records/rounded-block.json"),
        ),
        (standoff(), include_str!("fixtures/records/standoff.json")),
    ] {
        let record = serde_json::from_str(saved).unwrap();
        let again = rebuild(
            &mut Model::new(),
            &source,
            &Default::default(),
            &record,
            None,
        );
        let Err(ImportRefusal::ValidationFailed { detail, .. }) = again else {
            panic!("{again:?}")
        };
        assert!(detail.ends_with("import the file again"), "{detail}");
    }
}
