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

/// The file with the first straight u/v curve of its spline face written as a line of
/// two controls over the interval `knots`. Only the top has u/v curves, and a u/v point
/// has two numbers.
pub fn with_uv_curve_over(text: &str, knots: &str) -> String {
    let entity = |id: &str| -> &str {
        let start = format!("{id}=");
        text.lines()
            .find(|line| line.starts_with(&start))
            .expect("an entity")
    };
    let numbers = |id: &str| -> Vec<f64> {
        let inner = entity(id).rsplit('(').next().expect("coordinates");
        let inner = inner.split(')').next().expect("coordinates");
        inner.split(',').map(|x| x.parse().unwrap()).collect()
    };
    let arguments = |line: &str| -> [String; 2] {
        let inner = line.split_once("',").expect("a name").1;
        let (first, second) = inner.split_once(',').expect("two arguments");
        [first, second.trim_end_matches(");")].map(str::to_owned)
    };
    let (line, start, vector) = text
        .lines()
        .filter(|line| line.contains("=LINE("))
        .find_map(|line| {
            let [from, vector] = arguments(line);
            let start = numbers(&from);
            (start.len() == 2).then_some((line, start, vector))
        })
        .expect("a straight u/v curve");
    let [direction, size] = arguments(entity(&vector));
    let (way, size) = (numbers(&direction), size.parse::<f64>().unwrap());
    let next = text
        .lines()
        .filter_map(|line| {
            line.strip_prefix('#')?
                .split('=')
                .next()?
                .parse::<u64>()
                .ok()
        })
        .max()
        .expect("an entity")
        + 1;
    let (mut points, mut names) = (String::new(), Vec::new());
    for (id, part) in (next..).zip([0.0, 1.0]) {
        let [u, v] = [0, 1].map(|i| start[i] + part * size * way[i]);
        points += &format!("#{id}=CARTESIAN_POINT('',({u:?},{v:?}));\n");
        names.push(format!("#{id}"));
    }
    let id = line.split('=').next().expect("a name");
    let controls = names.join(",");
    let made = format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({controls}),.UNSPECIFIED.,.F.,.F.,(2,2),({knots}),.UNSPECIFIED.)"
    );
    text.replacen(line, &format!("{points}{id}={made};"), 1)
}
