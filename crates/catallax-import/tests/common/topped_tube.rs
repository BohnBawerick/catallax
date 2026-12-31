//! The square tube with a spline top, written to STEP: a file whose spline face
//! has curves in its own parameters.
#[path = "../../../catallax-topology/tests/common/tube.rs"]
pub mod tube;

use catallax_import::tolerant::edit::write_fitted;
use catallax_numbers::{Decider, Rational};
use catallax_topology::numerical::{self as n, NumericalBody, NumericalOptions};
use tube::q;

fn options() -> NumericalOptions {
    NumericalOptions {
        tolerance_mm: q("0.01"),
        vertex_tolerance_mm: None,
    }
}

/// The body's STEP file and the uncertainty it records.
pub fn written(body: &NumericalBody) -> (Vec<u8>, Rational) {
    let file = write_fitted(body, None, &mut Decider::default()).unwrap();
    (file.bytes, file.tolerance_mm)
}

/// The same file as another system's: the stamp no longer names a Catallax
/// numerical export, so it records nothing.
pub fn unstamped(bytes: &[u8]) -> Vec<u8> {
    let text = std::str::from_utf8(bytes).unwrap();
    assert!(text.contains("catallax numerical approximate;"));
    text.replacen(
        "catallax numerical approximate;",
        "another system approximate;",
        1,
    )
    .into_bytes()
}

/// The square tube with its top face a flat spline patch a micrometre above
/// its edges. A spline face with a real gap is taken by neither the certified
/// import nor the analytic one, so the file opens as a native tolerant body,
/// the way the R2 rim does.
pub fn spline_topped_tube() -> NumericalBody {
    use catallax_shapes::{BSplineSurface, Point3, RationalPatch, Surface};
    let mut definition = tube::tube();
    let mut dec = Decider::default();
    let lifted = catallax_numbers::Real::from(q("1.000001"));
    let controls = [(0, 0), (0, 4), (4, 0), (4, 4)]
        .map(|(x, y)| Point3::new(x.into(), y.into(), lifted.clone()))
        .to_vec();
    let knots = vec![q("0"), q("0"), q("1"), q("1")];
    let surface = BSplineSurface::new(
        [1, 1],
        [knots.clone(), knots],
        [2, 2],
        controls,
        vec![catallax_numbers::Real::one(); 4],
        &mut dec,
    )
    .unwrap();
    definition.faces[0].surface =
        Surface::BSpline(RationalPatch::new(surface, &mut dec).unwrap().into());
    for trim in definition.faces[0].loops.iter_mut().flatten() {
        for uv in trim.uv.iter_mut().flatten() {
            *uv = uv.clone() / q("4");
        }
    }
    n::build(definition, options(), &mut dec).unwrap()
}

/// The file with a curve that lies in the parameters of a face ending a tenth of its
/// last span early. A point of such a curve has two numbers.
pub fn with_a_short_uv_curve(text: &str) -> String {
    let inside = |line: &&str| {
        let first = line.split_once(",(").expect("controls").1;
        let first = first.split([',', ')']).next().expect("a control");
        let start = format!("{first}=CARTESIAN_POINT(");
        let point = text.lines().find(|line| line.starts_with(&start));
        point.expect("a point").matches(',').count() == 2
    };
    let line = text
        .lines()
        .filter(|line| line.contains("=B_SPLINE_CURVE_WITH_KNOTS("))
        .find(inside)
        .expect("a curve in the parameters of a face");
    let (head, tail) = line.rsplit_once("),.").expect("knots");
    let (head, knots) = head.rsplit_once('(').expect("knots");
    let mut knots: Vec<f64> = knots.split(',').map(|k| k.parse().unwrap()).collect();
    let [.., before, last] = &mut knots[..] else {
        panic!("a curve has two knots");
    };
    *last -= 0.1 * (*last - *before);
    let knots: Vec<String> = knots.iter().map(|k| format!("{k:?}")).collect();
    text.replacen(line, &format!("{head}({}),.{tail}", knots.join(",")), 1)
}
