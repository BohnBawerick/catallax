//! A spline or a line meets a patch swept along one direction only where its
//! shadow along that direction touches the shadow of the patch's base row:
//! at a row end, within the patch's height. Lines and splines that leave a
//! swept face's ruling smoothly or at a corner meet it there; crossings
//! inside the row and curves lying on the patch stay undecided.

use catallax_intersect::native_translation_meetings;
use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Curve, GeomStore, Line, Point3, RationalAtlas, SplineSupport,
    Surface, Vector3,
};

fn q(value: &str) -> Real {
    Rational::parse(value).unwrap().into()
}

fn point([x, y, z]: [&str; 3]) -> Point3 {
    Point3::new(q(x), q(y), q(z))
}

fn bezier(controls: &[[&str; 3]]) -> BSplineCurve {
    let degree = controls.len() - 1;
    BSplineCurve::new(
        degree,
        ["0", "1"]
            .into_iter()
            .flat_map(|value| std::iter::repeat_n(Rational::parse(value).unwrap(), degree + 1))
            .collect(),
        controls.iter().map(|c| point(*c)).collect(),
        vec![Real::one(); controls.len()],
        &mut Decider::default(),
    )
    .unwrap()
}

/// The cubic span from (5, 12) to (35, 16), level at both ends, swept from
/// z = -10 to z = 10, as a sheet sweeps a path's span. With `bent` the top
/// row's second control moves by an extra (0, 1, 0), so the top row is no
/// longer the bottom row moved and the patch is not a sweep.
fn swept(bent: bool) -> Surface {
    let base = [["5", "12"], ["15", "12"], ["25", "16"], ["35", "16"]];
    let mut net = Vec::new();
    for (index, [x, y]) in base.into_iter().enumerate() {
        net.push(point([x, y, "-10"]));
        let top = if bent && index == 1 { "13" } else { y };
        net.push(point([x, top, "10"]));
    }
    let bezier: Vec<Rational> = ["0", "0", "0", "0", "1", "1", "1", "1"]
        .map(|k| Rational::parse(k).unwrap())
        .to_vec();
    let ruling: Vec<Rational> = ["0", "0", "1", "1"]
        .map(|k| Rational::parse(k).unwrap())
        .to_vec();
    let mut dec = Decider::default();
    let carrier = BSplineSurface::new(
        [3, 1],
        [bezier, ruling],
        [4, 2],
        net,
        vec![Real::one(); 8],
        &mut dec,
    )
    .unwrap();
    let atlas = RationalAtlas::partition(carrier, [false, false], &mut dec)
        .unwrap()
        .pop()
        .unwrap();
    Surface::BSpline(SplineSupport::RationalAtlas(atlas))
}

fn line(origin: [&str; 3], dir: [&str; 3]) -> Curve {
    let [x, y, z] = dir;
    Curve::Line(Line {
        origin: point(origin),
        dir: Vector3::new(q(x), q(y), q(z)),
    })
}

fn meetings(curve: Curve, surface: Surface) -> Option<Vec<[f64; 3]>> {
    let mut geom = GeomStore::new();
    let (curve, surface) = (geom.add_curve(curve), geom.add_surface(surface));
    native_translation_meetings(&geom, curve, surface, &mut Decider::default())
        .unwrap()
        .map(|points| {
            points
                .iter()
                .map(|p| [&p.x, &p.y, &p.z].map(|c| c.as_rational().unwrap().to_f64_nearest()))
                .collect()
        })
}

#[test]
fn curves_leaving_a_ruling_meet_the_sweep_once_there() {
    // The lines a path enters and leaves by, tangent at the base row's ends.
    let before = line(["-5", "12", "10"], ["1", "0", "0"]);
    assert_eq!(
        meetings(before, swept(false)),
        Some(vec![[5.0, 12.0, 10.0]])
    );
    let after = line(["35", "16", "4"], ["1", "0", "0"]);
    assert_eq!(meetings(after, swept(false)), Some(vec![[35.0, 16.0, 4.0]]));
    // A line leaving the ruling at a corner, away from the span.
    let corner = line(["5", "12", "0"], ["1", "-1", "0"]);
    assert_eq!(meetings(corner, swept(false)), Some(vec![[5.0, 12.0, 0.0]]));
    // The same tangent line above the patch's height meets nothing.
    let above = line(["-5", "12", "11"], ["1", "0", "0"]);
    assert_eq!(meetings(above, swept(false)), Some(vec![]));
    // The next span of a smooth path, at the patch's top.
    let next = Curve::BSpline(bezier(&[
        ["35", "16", "10"],
        ["45", "16", "10"],
        ["50", "20", "10"],
        ["55", "30", "10"],
    ]));
    assert_eq!(meetings(next, swept(false)), Some(vec![[35.0, 16.0, 10.0]]));
    // A spline whose shadow is apart from the base row's.
    let apart = Curve::BSpline(bezier(&[["5", "20", "0"], ["35", "24", "0"]]));
    assert_eq!(meetings(apart, swept(false)), Some(vec![]));
}

#[test]
fn crossings_rows_and_other_patches_stay_undecided() {
    // A line across the span's shadow inside the row.
    let across = line(["0", "14", "0"], ["1", "0", "0"]);
    assert_eq!(meetings(across, swept(false)), None);
    // The patch's own row at mid height.
    let row = Curve::BSpline(bezier(&[
        ["5", "12", "0"],
        ["15", "12", "0"],
        ["25", "16", "0"],
        ["35", "16", "0"],
    ]));
    assert_eq!(meetings(row, swept(false)), None);
    // A line along the sweep is not decided here.
    let along = line(["5", "12", "0"], ["0", "0", "1"]);
    assert_eq!(meetings(along, swept(false)), None);
    // A patch whose top row is not its bottom row moved is not a sweep.
    let before = line(["-5", "12", "10"], ["1", "0", "0"]);
    assert_eq!(meetings(before, swept(true)), None);
}
