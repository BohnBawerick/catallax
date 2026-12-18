//! Two splines that meet only at ends they share, as the segments of one path
//! do, meet at exactly those ends; crossings in a span's interior, overlaps and
//! cusps at the shared end stay undecided.

use catallax_intersect::native_spline_end_meetings;
use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{BSplineCurve, Curve, GeomStore, Point3};

fn q(value: &str) -> Real {
    Rational::parse(value).unwrap().into()
}

fn bezier(controls: &[[&str; 2]], weights: &[&str]) -> Curve {
    let degree = controls.len() - 1;
    Curve::BSpline(
        BSplineCurve::new(
            degree,
            ["0", "1"]
                .into_iter()
                .flat_map(|value| std::iter::repeat_n(Rational::parse(value).unwrap(), degree + 1))
                .collect(),
            controls
                .iter()
                .map(|[x, y]| Point3::new(q(x), q(y), Real::zero()))
                .collect(),
            weights.iter().map(|w| q(w)).collect(),
            &mut Decider::default(),
        )
        .unwrap(),
    )
}

fn meetings(a: Curve, b: Curve) -> Option<Vec<[f64; 3]>> {
    let mut geom = GeomStore::new();
    let (a, b) = (geom.add_curve(a), geom.add_curve(b));
    let mut dec = Decider::default();
    let forward = native_spline_end_meetings(&geom, a, b, &mut dec).unwrap();
    let backward = native_spline_end_meetings(&geom, b, a, &mut dec).unwrap();
    assert_eq!(forward.is_some(), backward.is_some());
    forward.map(|points| {
        points
            .iter()
            .map(|p| [&p.x, &p.y, &p.z].map(|c| c.as_rational().unwrap().to_f64_nearest()))
            .collect()
    })
}

#[test]
fn smooth_and_cornered_joins_meet_once_at_the_join() {
    let ones = ["1"; 4];
    let first = || bezier(&[["0", "0"], ["2", "0"], ["4", "2"], ["6", "2"]], &ones);
    // Tangent at the join, and bending back towards the first curve.
    let smooth = bezier(&[["6", "2"], ["8", "2"], ["8", "-2"], ["3", "-1"]], &ones);
    assert_eq!(meetings(first(), smooth), Some(vec![[6.0, 2.0, 0.0]]));
    // A corner of a little under a half turn.
    let sharp = bezier(&[["6", "2"], ["1", "5/2"], ["0", "3"]], &["1", "2", "1"]);
    assert_eq!(meetings(first(), sharp), Some(vec![[6.0, 2.0, 0.0]]));
    // Two curves joined at both ends: a closed loop.
    let back = bezier(&[["6", "2"], ["6", "6"], ["0", "6"], ["0", "0"]], &ones);
    assert_eq!(
        meetings(first(), back),
        Some(vec![[0.0, 0.0, 0.0], [6.0, 2.0, 0.0]])
    );
    // No shared end and apart.
    let apart = bezier(&[["0", "5"], ["6", "7"]], &["1", "1"]);
    assert_eq!(meetings(first(), apart), Some(vec![]));
}

#[test]
fn crossings_overlaps_and_cusps_stay_undecided() {
    let ones = ["1"; 4];
    let first = || bezier(&[["0", "0"], ["2", "0"], ["4", "2"], ["6", "2"]], &ones);
    // Leaves the join and crosses the first curve.
    let crossing = bezier(&[["6", "2"], ["7", "2"], ["3", "-3"], ["2", "3"]], &ones);
    assert_eq!(meetings(first(), crossing), None);
    // Leaves the join back along the first curve's tangent: a cusp.
    let cusp = bezier(&[["6", "2"], ["4", "2"], ["2", "3"]], &["1", "1", "1"]);
    assert_eq!(meetings(first(), cusp), None);
    // The first curve's own second half.
    let half = bezier(&[["3", "1"], ["4", "3/2"], ["5", "2"], ["6", "2"]], &ones);
    assert_eq!(meetings(first(), half), None);
    // A line is not a spline pair.
    let mut geom = GeomStore::new();
    let a = geom.add_curve(first());
    let b = geom.add_curve(Curve::Line(catallax_shapes::Line {
        origin: Point3::new(q("0"), q("0"), q("0")),
        dir: catallax_shapes::Vector3::new(q("1"), q("0"), q("0")),
    }));
    assert!(
        native_spline_end_meetings(&geom, a, b, &mut Decider::default())
            .unwrap()
            .is_none()
    );
}
