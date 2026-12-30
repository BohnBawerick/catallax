//! A loop drawn in the parameters of its face. Every loop here has an area in
//! those parameters that a formula gives, so an edge on the wrong turn, at the
//! wrong end of a joint or at the wrong side of a pole shows.

use catallax_numbers::{Decider, Rational, Real};
use catallax_shapes::binary64::{CurveForm, Frame, SurfaceForm};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedSurface, Circle, Curve, Cylinder, Ellipse, Line, Point3,
    Sphere, Surface, Vector3,
};
use catallax_topology::{Followed, LoopEdge, TracePath, follow_loop};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

fn r(x: i64) -> Real {
    Rational::from_i64(x).into()
}
fn p([x, y, z]: [i64; 3]) -> Point3 {
    Point3::new(r(x), r(y), r(z))
}
fn v([x, y, z]: [i64; 3]) -> Vector3 {
    Vector3::new(r(x), r(y), r(z))
}
fn form(curve: Curve) -> CurveForm {
    let form = CurveForm::of(&curve, &mut Decider::default()).unwrap();
    form.expect("a curve with a form")
}
fn circle(center: [i64; 3], normal: [i64; 3], square: i64, start: [i64; 3]) -> CurveForm {
    let mut dec = Decider::default();
    let circle = Circle::new(p(center), v(normal), r(square), v(start), &mut dec);
    form(Curve::Circle(circle.unwrap()))
}
fn line(from: [i64; 3], along: [i64; 3]) -> CurveForm {
    let line = Line::new(p(from), v(along), &mut Decider::default());
    form(Curve::Line(line.unwrap()))
}
fn surface(surface: Surface) -> SurfaceForm {
    SurfaceForm::of(&surface, &mut Decider::default()).unwrap()
}
fn spline(degree: usize, knots: &[i64], controls: Vec<Point3>) -> BSplineCurve {
    let knots = knots.iter().map(|k| Rational::from_i64(*k)).collect();
    let weights = vec![r(1); controls.len()];
    BSplineCurve::new(degree, knots, controls, weights, &mut Decider::default()).unwrap()
}

type Use<'a> = (&'a CurveForm, [f64; 2], bool);

fn follow(wall: &SurfaceForm, uses: &[Use<'_>], leftwards: bool) -> Vec<Followed> {
    let edges: Vec<LoopEdge<'_>> = uses
        .iter()
        .map(|&(curve, range, forward)| LoopEdge {
            curve,
            range,
            forward,
        })
        .collect();
    follow_loop(wall, [None; 2], &edges, leftwards, &mut Decider::default()).unwrap()
}

/// The area the copies go round, with the jumps between them, after each copy
/// was found within a tenth of a millionth of a millimetre of its edge.
fn area(wall: &SurfaceForm, uses: &[Use<'_>], copies: &[Followed]) -> f64 {
    const STEPS: usize = 4000;
    assert_eq!(uses.len(), copies.len());
    let mut round: Vec<[f64; 2]> = Vec::new();
    for ((curve, [low, high], forward), copy) in uses.iter().zip(copies) {
        let bent = match &copy.trace.path {
            TracePath::Straight(_) => None,
            TracePath::Curve(curve) => Some(form(Curve::BSpline(curve.clone()))),
        };
        for k in 0..=STEPS {
            let k = if *forward { k } else { STEPS - k };
            let share = k as f64 / STEPS as f64;
            let t = low + (high - low) * share;
            let uv = match (&copy.trace.path, &bent) {
                (TracePath::Straight(ends), _) => {
                    let [a, b] = ends
                        .each_ref()
                        .map(|e| e.each_ref().map(Rational::to_f64_nearest));
                    [0, 1].map(|i| a[i] + (b[i] - a[i]) * share)
                }
                (_, Some(bent)) => {
                    let at = bent.point(t);
                    [at[0], at[1]]
                }
                _ => unreachable!(),
            };
            let (on, own) = (wall.point(uv), curve.point(t));
            let off = (0..3).map(|i| (on[i] - own[i]).powi(2)).sum::<f64>().sqrt();
            assert!(off < 1e-7, "{off} mm at {t}");
            assert!(off <= copy.gap_mm + 5e-8, "{off} mm, said {}", copy.gap_mm);
            round.push(uv);
        }
    }
    let next = round.iter().cycle().skip(1);
    round
        .iter()
        .zip(next)
        .map(|(a, b)| 0.5 * (a[0] * b[1] - a[1] * b[0]))
        .sum()
}

fn agree(found: f64, expected: f64, slack: f64) {
    assert!((found - expected).abs() < slack, "{found} for {expected}");
}

fn tube() -> SurfaceForm {
    let mut dec = Decider::default();
    let wall = Cylinder::new(p([0; 3]), v([0, 0, 1]), r(2), v([1, 0, 0]), &mut dec);
    surface(Surface::Cylinder(wall.unwrap()))
}

#[test]
fn a_wall_opened_at_its_seam_is_a_whole_turn_wide() {
    let wall = tube();
    let [low, high] = [0, 5].map(|z| circle([0, 0, z], [0, 0, 1], 4, [1, 0, 0]));
    let seam = line([2, 0, 0], [0, 0, 1]);
    let uses = [
        (&low, [0.0, TAU], true),
        (&seam, [0.0, 5.0], true),
        (&high, [0.0, TAU], false),
        (&seam, [0.0, 5.0], false),
    ];
    // From whichever edge the loop is written.
    for first in 0..uses.len() {
        let mut uses = uses;
        uses.rotate_left(first);
        let copies = follow(&wall, &uses, true);
        agree(area(&wall, &uses, &copies), 5.0 * TAU, 1e-9);
        let straight = |copy: &Followed| matches!(copy.trace.path, TracePath::Straight(_));
        assert!(copies.iter().all(straight));
    }
}

#[test]
fn a_slanted_cut_is_a_wave_on_the_wall() {
    // The plane z = x / 2 cuts the wall of radius 2 at the height cos u.
    let wall = tube();
    let cut = Ellipse::new(
        p([0; 3]),
        v([-1, 0, 2]),
        v([2, 0, 1]),
        r(5),
        r(4),
        &mut Decider::default(),
    );
    let cut = form(Curve::Ellipse(cut.unwrap()));
    let low = circle([0, 0, -3], [0, 0, 1], 4, [1, 0, 0]);
    let seam = line([2, 0, 0], [0, 0, 1]);
    let uses = [
        (&low, [0.0, TAU], true),
        (&seam, [-3.0, 1.0], true),
        (&cut, [0.0, TAU], false),
        (&seam, [-3.0, 1.0], false),
    ];
    let copies = follow(&wall, &uses, true);
    agree(area(&wall, &uses, &copies), 6.0 * PI, 1e-5);
    assert!(matches!(copies[2].trace.path, TracePath::Curve(_)));
}

#[test]
fn a_loop_turns_at_a_pole_to_the_side_its_face_is_on() {
    let mut dec = Decider::default();
    let ball = Sphere::new(p([0; 3]), r(2), v([0, 0, 1]), v([1, 0, 0]), &mut dec);
    let ball = surface(Surface::Sphere(ball.unwrap()));
    let equator = circle([0; 3], [0, 0, 1], 4, [1, 0, 0]);
    let up = circle([0; 3], [1, 0, 0], 4, [0, 1, 0]);
    let down = circle([0; 3], [0, 1, 0], 4, [0, 0, 1]);
    let quarter = [0.0, FRAC_PI_2];
    let eighth = [
        (&equator, quarter, true),
        (&up, quarter, true),
        (&down, quarter, true),
    ];
    let copies = follow(&ball, &eighth, true);
    agree(area(&ball, &eighth, &copies), PI * PI / 4.0, 1e-9);
    // The same corner as the edge of a hollow: the other way round.
    let back = [
        (&down, quarter, false),
        (&up, quarter, false),
        (&equator, quarter, false),
    ];
    let copies = follow(&ball, &back, false);
    agree(area(&ball, &back, &copies), -PI * PI / 4.0, 1e-9);
    // The rest of the ball's upper half: three quarters of it, from the same
    // edges. A loop drawn for the wrong side has another area.
    let rest = [
        (&equator, [FRAC_PI_2, TAU], true),
        (&down, quarter, false),
        (&up, quarter, false),
    ];
    let copies = follow(&ball, &rest, true);
    agree(area(&ball, &rest, &copies), 3.0 * PI * PI / 4.0, 1e-9);
    let wrong = follow(&ball, &rest, false);
    assert!((area(&ball, &rest, &wrong) - 3.0 * PI * PI / 4.0).abs() > 1.0);
}

#[test]
fn half_a_ball_with_one_seam_is_a_whole_turn_wide() {
    let mut dec = Decider::default();
    let ball = Sphere::new(p([0; 3]), r(2), v([0, 0, 1]), v([1, 0, 0]), &mut dec);
    let ball = surface(Surface::Sphere(ball.unwrap()));
    let equator = circle([0; 3], [0, 0, 1], 4, [1, 0, 0]);
    let seam = circle([0; 3], [0, 1, 0], 4, [0, 0, 1]);
    let quarter = [0.0, FRAC_PI_2];
    let uses = [
        (&equator, [0.0, TAU], true),
        (&seam, quarter, false),
        (&seam, quarter, true),
    ];
    let copies = follow(&ball, &uses, true);
    agree(area(&ball, &uses, &copies), PI * PI, 1e-9);
}

#[test]
fn a_tube_that_closes_without_repeating_has_its_joint_at_both_ends() {
    let ring = [[4, 0], [4, 3], [-1, 5], [-5, 1], [-3, -5], [4, -3], [4, 0]];
    let knots = [0, 0, 0, 0, 1, 2, 3, 4, 4, 4, 4];
    let row = |z: i64| -> Vec<Point3> { ring.iter().map(|[x, y]| p([*x, *y, z])).collect() };
    let knot = |k: &i64| Rational::from_i64(*k);
    // The wall with its last row so much off the first.
    let wall = |off: &str| {
        let mut controls: Vec<Point3> = ring
            .iter()
            .flat_map(|[x, y]| [p([*x, *y, 0]), p([*x, *y, 6])])
            .collect();
        for end in &mut controls[12..] {
            end.y = Rational::parse(off).unwrap().into();
        }
        let weights = vec![r(1); controls.len()];
        let wall = BSplineSurface::new(
            [3, 1],
            [
                knots.iter().map(knot).collect(),
                [0, 0, 1, 1].iter().map(knot).collect(),
            ],
            [7, 2],
            controls,
            weights,
            &mut Decider::default(),
        );
        surface(Surface::Charted(ChartedSurface::Spline(
            wall.unwrap().into(),
        )))
    };
    // Public part 00003693 has a chamfer that misses itself by so much.
    assert_eq!(wall("0.0003").periods(), [Some(4.0), None]);
    assert_eq!(wall("0.003").periods(), [None; 2]);
    let wall = wall("0");
    let [low, high] = [0, 6].map(|z| form(Curve::BSpline(spline(3, &knots, row(z)))));
    let seam = line([4, 0, 0], [0, 0, 1]);
    let uses = [
        (&low, [0.0, 4.0], true),
        (&seam, [0.0, 6.0], true),
        (&high, [0.0, 4.0], false),
        (&seam, [0.0, 6.0], false),
    ];
    for first in 0..uses.len() {
        let mut uses = uses;
        uses.rotate_left(first);
        let copies = follow(&wall, &uses, true);
        agree(area(&wall, &uses, &copies), 4.0, 1e-6);
    }
    // From a corner that is not on the joint, both rims run over it.
    let from = low.point(1.5);
    let exact = |x: f64| Real::from(Rational::from_f64_exact(x).unwrap());
    let from = Point3::new(exact(from[0]), exact(from[1]), r(0));
    let line = Line::new(from, v([0, 0, 1]), &mut Decider::default());
    let seam = form(Curve::Line(line.unwrap()));
    let uses = [
        (&low, [1.5, 5.5], true),
        (&seam, [0.0, 6.0], true),
        (&high, [1.5, 5.5], false),
        (&seam, [0.0, 6.0], false),
    ];
    let copies = follow(&wall, &uses, true);
    agree(area(&wall, &uses, &copies), 4.0, 1e-6);
}

/// A great circle that passes beside the pole of a ball of 10 mm, from a millimetre away to
/// a hundred millionth of one, with an edge that ends there and one that goes on past it.
/// The angle turns within that little way, and the copy goes with it.
#[test]
fn an_edge_beside_a_pole_keeps_its_copy() {
    let ball = Sphere::new(
        p([0; 3]),
        r(10),
        v([0, 0, 1]),
        v([1, 0, 0]),
        &mut Decider::default(),
    );
    let ball = surface(Surface::Sphere(ball.unwrap()));
    for power in 1..=9 {
        let rim = circle([0; 3], [10_i64.pow(power), 0, 1], 100, [0, 1, 0]);
        for range in [
            [0.0, FRAC_PI_2],
            [FRAC_PI_2, PI],
            [0.0, PI],
            [0.3, FRAC_PI_2 + 1e-7],
        ] {
            for forward in [true, false] {
                let [copy] = &follow(&ball, &[(&rim, range, forward)], true)[..] else {
                    panic!("one copy")
                };
                assert!(copy.gap_mm < 1e-6, "{power}, {range:?}: {}", copy.gap_mm);
            }
        }
    }
}

/// A meridian of a dome that runs over it unevenly, so that its copy bends, from the top.
/// At the top it has the slope of the way to the next foot, which has to come nearer as the
/// copy is cut there. The edge is on the dome in every digit.
#[test]
fn an_edge_to_a_pole_has_the_slope_that_it_has_there() {
    let bend = |degree, knots: &[i64], row: &[[i64; 2]]| {
        let controls = row.iter().map(|[x, z]| p([*x, 0, *z])).collect();
        form(Curve::BSpline(spline(degree, knots, controls)))
    };
    // z = 24 - x^2 / 96, by x = 48 t and by x = 24 (s + s^2).
    let profile = bend(2, &[0, 0, 0, 1, 1, 1], &[[0, 24], [24, 24], [48, 0]]);
    let edge = [[0, 24], [6, 24], [16, 23], [30, 18], [48, 0]];
    let edge = bend(4, &[0, 0, 0, 0, 0, 1, 1, 1, 1, 1], &edge);
    let axis = Frame {
        o: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let dome = SurfaceForm::Revolved(profile, axis, None);
    for forward in [true, false] {
        let copies = follow(&dome, &[(&edge, [0.0, 1.0], forward)], true);
        assert!(matches!(copies[0].trace.path, TracePath::Curve(_)));
        assert!(copies[0].gap_mm < 2e-8, "{}", copies[0].gap_mm);
    }
}
