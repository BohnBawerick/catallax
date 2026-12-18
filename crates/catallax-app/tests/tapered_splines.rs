//! Agreed 6.9 taper cases T5 and T6 (docs/evidence/p6-tapered-outlines.md):
//! outlines with an ellipse or a Bezier curve have no exact tapered wall, so
//! the numerical evaluator fits each wall to the true draft surface under
//! its stated tolerance. Each fitted volume is compared with the ideal
//! drafted solid's, worked out here from the section areas.

use catallax_app::{NumericalOptions, numerical_sweeps};
use catallax_measure::Accuracy;
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use serde_json::{Value, json};
use std::f64::consts::PI;

const APP_WORK: u64 = 100_000_000;

fn recipe(name: &str, loops: Value, distance: &str, angle: &str) -> Recipe {
    let value = json!({
        "format":"catallax-recipe/6",
        "name":name,
        "steps":[
            {"id":"p","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["0","0","0"]},"loops":loops},
            {"id":"tapered","op":"extrude_tapered","profile":"p","distance":distance,"angle":angle}
        ],
        "result":"tapered"
    });
    Recipe::parse(&value.to_string()).unwrap()
}

/// Builds the fitted body under the default 0.01 mm tolerance and returns
/// its volume enclosure's midpoint and width.
fn fitted_volume(recipe: &Recipe) -> (f64, f64) {
    let (body, work) = with_operation_budget(APP_WORK, || {
        numerical_sweeps::build(recipe, NumericalOptions::default(), &mut Decider::default())
    });
    let body = body.unwrap_or_else(|error| panic!("{}: {error:?} ({work:?})", recipe.name));
    let checks = &body.checks()[&catallax_recipe::StepId::new("tapered").unwrap()];
    eprintln!(
        "{}: {} walls, {} checked points, largest sampled error {} mm, build work {}",
        recipe.name, checks.sections, checks.checked_points, checks.max_sample_error_mm, work.used
    );
    assert!(checks.max_sample_error_mm <= 0.0025);
    let accuracy = Accuracy {
        relative: Rational::zero(),
        absolute: Rational::parse("0.01").unwrap(),
    };
    let (properties, work) = with_operation_budget(APP_WORK, || {
        body.properties(&accuracy, &mut Decider::default())
    });
    assert!(!work.exhausted, "{work:?}");
    let volume = properties.unwrap().fitted.volume;
    let (lo, hi) = (volume.lo.to_f64_nearest(), volume.hi.to_f64_nearest());
    ((lo + hi) / 2.0, hi - lo)
}

fn simpson(f: impl Fn(f64) -> f64, a: f64, b: f64, n: usize) -> f64 {
    let h = (b - a) / n as f64;
    let mut sum = f(a) + f(b);
    for i in 1..n {
        sum += f(a + i as f64 * h) * if i % 2 == 1 { 4.0 } else { 2.0 };
    }
    sum * h / 3.0
}

/// The fitted wall lies within 0.01 mm of the true draft surface, so the
/// volumes differ by at most that times the wall's area.
fn near(name: &str, actual: (f64, f64), ideal: f64, wall_area: f64) {
    let allowed = 0.01 * wall_area + actual.1;
    eprintln!(
        "{name}: fitted volume {} (width {}), ideal {ideal}, difference {}, allowed {allowed}",
        actual.0,
        actual.1,
        actual.0 - ideal
    );
    assert!((actual.0 - ideal).abs() <= allowed);
}

/// T5: a full ellipse 8 by 4. An inward offset by d of a convex curve of
/// area A and perimeter P encloses A - P d + pi d^2 (Steiner's formula), while
/// d stays below the least radius of curvature, here 1.
#[test]
fn t5_a_full_ellipse_tapers_within_the_tolerance() {
    let ellipse =
        json!([[{"kind":"ellipse","id":"rim","centre":["0","0"],"axis":["4","0"],"ratio":"1/2"}]]);
    let perimeter = simpson(
        |t: f64| (16.0 * t.sin().powi(2) + 4.0 * t.cos().powi(2)).sqrt(),
        0.0,
        2.0 * PI,
        20_000,
    );
    for (depth, angle) in [("10", "5"), ("10", "3"), ("6", "5"), ("10", "-5")] {
        let h: f64 = depth.parse().unwrap();
        let t = angle.parse::<f64>().unwrap().to_radians().tan();
        let ideal = 8.0 * PI * h - perimeter * t * h * h / 2.0 + PI * t * t * h * h * h / 3.0;
        let actual = fitted_volume(&recipe("T5 ellipse", ellipse.clone(), depth, angle));
        near(
            &format!("T5 {depth} {angle}"),
            actual,
            ideal,
            perimeter * h * 1.01,
        );
    }
}

/// The arch's cubic Bezier from (0, 0) through controls (0, 4) and (4, 4) to
/// (4, 0), closed by the base line.
fn arch(u: f64) -> ([f64; 2], [f64; 2]) {
    let p = [[0.0, 0.0], [0.0, 4.0], [4.0, 4.0], [4.0, 0.0]];
    let s = 1.0 - u;
    let b = [s * s * s, 3.0 * s * s * u, 3.0 * s * u * u, u * u * u];
    let d = [3.0 * s * s, 6.0 * s * u, 3.0 * u * u];
    let point = [0, 1].map(|k| (0..4).map(|i| b[i] * p[i][k]).sum());
    let tangent = [0, 1].map(|k| (0..3).map(|i| d[i] * (p[i + 1][k] - p[i][k])).sum());
    (point, tangent)
}

/// The area of the arch region with every wall moved in by d (out for
/// negative d), keeping sharp corners: the region is convex, so that is the
/// intersection of its supporting half-planes moved in by d. A box round the
/// region is clipped by those half-planes at 4000 points of the arch and by
/// the base line moved up by d.
fn arch_section(d: f64) -> f64 {
    let n = 4000;
    // Start from a box round the region: moved out, the half-planes widen it.
    let mut polygon: Vec<[f64; 2]> =
        vec![[-10.0, -10.0], [14.0, -10.0], [14.0, 14.0], [-10.0, 14.0]];
    let clip = |polygon: &mut Vec<[f64; 2]>, point: [f64; 2], inward: [f64; 2]| {
        let side = |q: &[f64; 2]| (q[0] - point[0]) * inward[0] + (q[1] - point[1]) * inward[1] - d;
        let mut out = Vec::with_capacity(polygon.len());
        for i in 0..polygon.len() {
            let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
            let (sa, sb) = (side(&a), side(&b));
            if sa >= 0.0 {
                out.push(a);
            }
            if (sa >= 0.0) != (sb >= 0.0) {
                let t = sa / (sa - sb);
                out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
            }
        }
        *polygon = out;
    };
    clip(&mut polygon, [0.0, 0.0], [0.0, 1.0]);
    for i in 0..=n {
        let (point, tangent) = arch(i as f64 / n as f64);
        let length = tangent[0].hypot(tangent[1]);
        // Travelling from (0, 0) over the top to (4, 0), the region is on the right.
        clip(
            &mut polygon,
            point,
            [tangent[1] / length, -tangent[0] / length],
        );
    }
    let mut area = 0.0;
    for i in 0..polygon.len() {
        let (a, b) = (polygon[i], polygon[(i + 1) % polygon.len()]);
        area += a[0] * b[1] - a[1] * b[0];
    }
    area.abs() / 2.0
}

/// T6: the Bezier arch and its base line, meeting at two sharp corners.
#[test]
fn t6_a_bezier_arch_and_a_line_taper_within_the_tolerance() {
    let loops = json!([[
        {"kind":"bezier","id":"arch","controls":[["0","4"],["4","4"]],"to":["4","0"]},
        {"kind":"line","id":"base","to":["0","0"]}
    ]]);
    let arch_length = simpson(
        |u| {
            let t = arch(u).1;
            t[0].hypot(t[1])
        },
        0.0,
        1.0,
        20_000,
    );
    for angle in ["5", "-5"] {
        let t = angle.parse::<f64>().unwrap().to_radians().tan();
        let ideal = simpson(|z| arch_section(z * t), 0.0, 10.0, 20);
        let actual = fitted_volume(&recipe("T6 arch", loops.clone(), "10", angle));
        near(
            &format!("T6 {angle}"),
            actual,
            ideal,
            (arch_length + 4.0) * 10.0 * 1.01,
        );
    }
}
