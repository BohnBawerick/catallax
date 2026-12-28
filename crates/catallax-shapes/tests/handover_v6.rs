//! Splines in the format before version 7, which held every derivative net.

use catallax_numbers::{Ball, Decider, Rational, Real, transfer};
use catallax_shapes::{BSplineCurve, BSplineSurface, Point3};

fn stored(text: &str) -> Vec<u8> {
    text.lines()
        .filter(|line| !line.starts_with('#'))
        .flat_map(str::split_ascii_whitespace)
        .map(|byte| u8::from_str_radix(byte, 16).unwrap())
        .collect()
}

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
fn a_curve_of_version_six_reads_and_is_written_again_without_its_tables() {
    let dec = &mut Decider::default();
    let old = stored(include_str!("handover_v6/curve.hex"));
    let read: BSplineCurve = transfer::decode(&old, dec).unwrap();
    let made = BSplineCurve::new(
        2,
        whole(&[0, 0, 0, 1, 1, 1]),
        points(&[[0, 0, 0], [1, 2, 0], [3, 0, 1]]),
        weights(&[1, 2, 1]),
        dec,
    )
    .unwrap();
    let new = transfer::encode(&read, dec).unwrap();
    assert!(3 * new.len() < old.len(), "{} of {}", new.len(), old.len());
    let again: BSplineCurve = transfer::decode(&new, dec).unwrap();
    let at = third();
    let jet = |curve: &BSplineCurve| format!("{:?}", curve.jet_box([&at, &at], 64, dec).unwrap());
    let expected = jet(&made);
    assert_eq!(jet(&read), expected);
    assert_eq!(jet(&again), expected);
    assert!(read.same_definition(&made) && again.same_definition(&made));
}

#[test]
fn a_surface_of_version_six_reads_and_is_written_again_without_its_tables() {
    let dec = &mut Decider::default();
    let old = stored(include_str!("handover_v6/surface.hex"));
    let read: BSplineSurface = transfer::decode(&old, dec).unwrap();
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
    let new = transfer::encode(&read, dec).unwrap();
    assert!(3 * new.len() < old.len(), "{} of {}", new.len(), old.len());
    let again: BSplineSurface = transfer::decode(&new, dec).unwrap();
    let at = Ball::from_rational(&third(), 64);
    let jet = |surface: &BSplineSurface| format!("{:?}", surface.jet(&at, &at, dec).unwrap());
    let expected = jet(&made);
    assert_eq!(jet(&read), expected);
    assert_eq!(jet(&again), expected);
    assert!(read.same_definition(&made) && again.same_definition(&made));
}
