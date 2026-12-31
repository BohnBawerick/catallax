//! A saved spline is its definition. Its tables are made again when they are needed.

use catallax_numbers::{Ball, Decider, Rational, Real, transfer};
use catallax_shapes::{BSplineCurve, BSplineSurface, Point3};

fn points(at: &[[i64; 3]]) -> Vec<Point3> {
    at.iter()
        .map(|p| {
            let [x, y, z] = p.map(Real::from_i64);
            Point3::new(x, y, z)
        })
        .collect()
}

fn whole(values: &[i64]) -> Vec<Rational> {
    values
        .iter()
        .map(|&value| Rational::from_i64(value))
        .collect()
}

fn weights(values: &[i64]) -> Vec<Real> {
    values.iter().map(|&value| Real::from_i64(value)).collect()
}

/// The parameter where a spline is compared.
fn third() -> Rational {
    Rational::from_ratio(1, 3).unwrap()
}

#[test]
fn a_saved_curve_answers_as_before() {
    let dec = &mut Decider::default();
    let made = BSplineCurve::new(
        2,
        whole(&[0, 0, 0, 1, 1, 1]),
        points(&[[0, 0, 0], [1, 2, 0], [3, 0, 1]]),
        weights(&[1, 2, 1]),
        dec,
    )
    .unwrap();
    let at = third();
    let jet = |curve: &BSplineCurve, dec: &mut Decider| {
        format!("{:?}", curve.jet_box([&at, &at], 64, dec).unwrap())
    };
    // Asked first: a question makes the value net, and leaves what it finds with the numbers.
    let expected = jet(&made, dec);
    let bytes = transfer::encode(&made, dec).unwrap();
    let read: BSplineCurve = transfer::decode(&bytes, dec).unwrap();
    assert_eq!(jet(&read, dec), expected);
    assert!(read.same_definition(&made));
    // The tables that the question made are not saved.
    assert_eq!(transfer::encode(&read, dec).unwrap(), bytes);
}

#[test]
fn a_saved_surface_answers_as_before() {
    let dec = &mut Decider::default();
    let made = BSplineSurface::new(
        [2, 1],
        [whole(&[0, 0, 0, 1, 1, 1]), whole(&[0, 0, 1, 1])],
        [3, 2],
        points(&[
            [0, 0, 0],
            [0, 1, 5],
            [1, 2, 0],
            [1, 3, 5],
            [3, 0, 1],
            [3, 1, 6],
        ]),
        weights(&[1, 1, 2, 2, 1, 1]),
        dec,
    )
    .unwrap();
    let at = Ball::from_rational(&third(), 64);
    let jet = |surface: &BSplineSurface, dec: &mut Decider| {
        format!("{:?}", surface.jet(&at, &at, dec).unwrap())
    };
    let expected = jet(&made, dec);
    let bytes = transfer::encode(&made, dec).unwrap();
    let read: BSplineSurface = transfer::decode(&bytes, dec).unwrap();
    assert_eq!(jet(&read, dec), expected);
    assert!(read.same_definition(&made));
    // The tables that the question made are not saved.
    assert_eq!(transfer::encode(&read, dec).unwrap(), bytes);
}
