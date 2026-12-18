//! Full turns of polynomial B-spline meridians: what a revolution admits,
//! where it has poles, and which way its normal points.
#![allow(missing_docs)]

use catallax_numbers::{Decider, Outcome, Rational, StrictSign};
use catallax_shapes::{Point3, RPoint3, RVector3, SplineRevolution};

fn q(text: &str) -> Rational {
    Rational::parse(text).unwrap()
}

fn clamped(degree: usize) -> Vec<Rational> {
    std::iter::repeat_n(q("0"), degree + 1)
        .chain(std::iter::repeat_n(q("1"), degree + 1))
        .collect()
}

fn turn(meridian: &[[&str; 2]]) -> Result<SplineRevolution, catallax_numbers::Refusal> {
    let degree = meridian.len() - 1;
    SplineRevolution::new(
        degree,
        clamped(degree),
        meridian.iter().map(|[r, h]| [q(r), q(h)]).collect(),
        RPoint3::new(q("0"), q("0"), q("0")),
        RVector3::new(q("0"), q("1"), q("0")),
        RVector3::new(q("1"), q("0"), q("0")),
        &mut Decider::default(),
    )
}

#[test]
fn a_meridian_ending_on_the_axis_has_a_pole_row() {
    let cone = turn(&[["0", "0"], ["2", "2"]]).unwrap();
    assert_eq!(cone.poles(), [true, false]);
    let carrier = cone.carrier();
    let [rows, columns] = carrier.control_count();
    assert_eq!((rows, columns), (2, 9));
    let first = carrier.controls()[0].rational_components().unwrap();
    for j in 1..columns {
        assert_eq!(carrier.controls()[j].rational_components().unwrap(), first);
    }
    let top = turn(&[["2", "2"], ["0", "2"]]).unwrap();
    assert_eq!(top.poles(), [false, true]);
}

#[test]
fn only_a_span_away_from_the_axis_gets_an_atlas() {
    let mut dec = Decider::default();
    let band = turn(&[["1", "0"], ["2", "1"], ["2", "2"], ["1", "3"]])
        .unwrap()
        .with_atlas(&mut dec)
        .unwrap();
    assert!(band.atlas().is_some());
    let cone = turn(&[["0", "0"], ["2", "2"]])
        .unwrap()
        .with_atlas(&mut dec)
        .unwrap();
    assert!(cone.atlas().is_none());
}

#[test]
fn the_normal_off_a_pole_is_the_left_normal_of_the_meridian() {
    // The cone opens upwards from the origin; at (1, 1, 0) its meridian
    // runs along (1, 1), so the carrier's normal points along (-1, 1).
    let cone = turn(&[["0", "0"], ["2", "2"]]).unwrap();
    let point = Point3::new(q("1").into(), q("1").into(), q("0").into());
    let mut dec = Decider::default();
    let normal = cone.normal_at(&point, &mut dec).unwrap();
    assert!(matches!(
        dec.sign(&(&normal.y - &normal.x)),
        Outcome::Proven(StrictSign::Positive)
    ));
    assert!(matches!(
        dec.sign(&(&normal.x + &normal.y)),
        Outcome::ProvenCoincident(_)
    ));
}

#[test]
fn a_meridian_must_stay_on_its_side_of_the_axis_and_be_regular() {
    let code = |meridian: &[[&str; 2]]| turn(meridian).unwrap_err().code;
    assert_eq!(
        code(&[["0", "0"], ["2", "1"], ["0", "2"]]),
        "shapes.spline-revolution"
    );
    assert_eq!(
        code(&[["1", "0"], ["0", "1"], ["1", "2"]]),
        "shapes.spline-revolution"
    );
    assert_eq!(
        code(&[["1", "0"], ["-1", "1"], ["2", "2"], ["1", "3"]]),
        "shapes.spline-revolution"
    );
    // The derivative's controls (6, 0), (-6, 0) and (3, 0) hold the origin
    // in their hull: no proof that the meridian keeps moving.
    assert_eq!(
        code(&[["1", "0"], ["3", "0"], ["1", "0"], ["2", "0"]]),
        "shapes.spline-revolution"
    );
}

#[test]
fn a_written_copy_keeps_its_pole_rows_whole() {
    let mut dec = Decider::default();
    let cone = turn(&[["0", "0"], ["2", "2"]]).unwrap();
    let carrier = cone.carrier();
    let rebuilt = |nudge: bool, dec: &mut Decider| {
        let mut controls = carrier.controls().to_vec();
        if nudge {
            controls[3] = Point3::new(q("1/1000000").into(), q("0").into(), q("0").into());
        }
        catallax_shapes::BSplineSurface::new(
            carrier.degrees(),
            [carrier.knots()[0].to_vec(), carrier.knots()[1].to_vec()],
            carrier.control_count(),
            controls,
            carrier.weights().to_vec(),
            dec,
        )
        .unwrap()
    };
    let same = rebuilt(false, &mut dec);
    assert!(cone.written(same, &mut dec).is_ok());
    let split = rebuilt(true, &mut dec);
    let refusal = cone.written(split, &mut dec).unwrap_err();
    assert_eq!(refusal.code, "shapes.spline-revolution");
}
