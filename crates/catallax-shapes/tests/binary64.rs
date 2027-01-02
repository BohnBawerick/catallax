//! The binary64 evaluator against exact arithmetic, kind by kind, at random
//! places, and its nearest points against every place of a fine grid.

use catallax_numbers::{Ball, Decider, Rational, Real};
use catallax_shapes::binary64::{
    Axis, Conic, CurveForm, Frame, Jet, Knot, Law, Nearest, Net, Round, SetOff, Strand,
    SurfaceForm, Tube, Uv, climb, differenced, vector::*,
};
use catallax_shapes::{
    BSplineCurve, BSplineSurface, Circle, Cone, Curve, Cylinder, Ellipse, EllipticCylinder, Line,
    Plane, Point3, Sphere, Surface, Torus, TorusSheet, Vector3,
};
use std::f64::consts::{PI, TAU};

/// The splitmix64 sequence.
struct Dice(u64);
impl Dice {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn between(&mut self, low: f64, high: f64) -> f64 {
        low + (high - low) * (self.next() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn vector(&mut self, far: f64) -> V {
        [0; 3].map(|_| self.between(-far, far))
    }
}

fn q(value: f64) -> Rational {
    Rational::from_f64_exact(value).unwrap()
}
fn real(value: f64) -> Real {
    Real::from_rational(q(value))
}
fn point(p: V) -> Point3 {
    let [x, y, z] = p.map(real);
    Point3::new(x, y, z)
}
fn way(p: V) -> Vector3 {
    let [x, y, z] = p.map(real);
    Vector3::new(x, y, z)
}
fn ball(value: f64) -> Ball {
    Ball::from_rational(&q(value), 160)
}
fn read(p: &[Ball; 3]) -> V {
    p.each_ref().map(|x| x.mid().to_f64_nearest())
}
fn origin() -> [Rational; 3] {
    [0.0; 3].map(q)
}
/// How far a point is from a close enclosure of the true one.
fn off(p: V, truth: &[Ball; 3]) -> f64 {
    length(std::array::from_fn(|i| {
        (&q(p[i]) - &truth[i].mid()).to_f64_nearest()
    }))
}

/// Exact perpendicular directions on small whole numbers, and the frame they
/// make in binary64.
fn frames() -> Vec<(V, V, V, Frame)> {
    [
        ([0.0; 3], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0]),
        ([10.5, -3.25, 7.0], [1.0, 2.0, 2.0], [2.0, 1.0, -2.0]),
        ([1e5, 2e5, -3e5], [3.0, -1.0, 2.0], [1.0, 5.0, 1.0]),
    ]
    .into_iter()
    .map(|(o, z, x)| {
        assert!(dot(x, z).abs() < 1e-15);
        let [x1, z1] = [x, z].map(|d| unit(d).unwrap());
        (
            o,
            z,
            x,
            Frame {
                o,
                x: x1,
                y: cross(z1, x1),
                z: z1,
            },
        )
    })
    .collect()
}

fn spline_surface(degree: [usize; 2], weighted: bool, dice: &mut Dice) -> BSplineSurface {
    let mut dec = Decider::default();
    let inner = [vec![0.25, 0.5, 0.5], vec![0.125, 0.875]];
    let knots: [Vec<Rational>; 2] = std::array::from_fn(|i| {
        let clamp = |end: f64| std::iter::repeat_n(end, degree[i] + 1);
        clamp(0.0)
            .chain(inner[i].iter().copied().filter(|_| degree[i] > 1))
            .chain(clamp(1.0))
            .map(q)
            .collect()
    });
    let count: [usize; 2] = std::array::from_fn(|i| knots[i].len() - degree[i] - 1);
    let mut controls = Vec::new();
    let mut weights = Vec::new();
    for i in 0..count[0] {
        for j in 0..count[1] {
            let p = add([10.0 * i as f64, 8.0 * j as f64, 0.0], dice.vector(6.0));
            controls.push(point(p));
            weights.push(if weighted {
                real(dice.between(0.5, 2.0))
            } else {
                real(1.0)
            });
        }
    }
    BSplineSurface::new(degree, knots, count, controls, weights, &mut dec).unwrap()
}

fn spline_curve(degree: usize, weighted: bool, dice: &mut Dice) -> BSplineCurve {
    let surface = spline_surface([degree, 1], weighted, dice);
    BSplineCurve::boundary(&surface, catallax_shapes::SplineBoundary::VMin)
}

#[test]
fn every_kind_of_surface_is_where_exact_arithmetic_puts_it() {
    let mut dice = Dice(1);
    let dec = &mut Decider::default();
    for (o, z, x, f) in frames() {
        let (c, a, r) = (point(o), way(z), way(x));
        let one = |value: f64| real(value);
        let table: Vec<(&str, Surface, Round, [f64; 2])> = vec![
            (
                "plane",
                Surface::Plane(Plane::new(c.clone(), a.clone(), r.clone(), dec).unwrap()),
                Round::Plane,
                [-50.0, 50.0],
            ),
            (
                "cylinder",
                Surface::Cylinder(
                    Cylinder::new(c.clone(), a.clone(), one(4.5), r.clone(), dec).unwrap(),
                ),
                Round::Cylinder(4.5),
                [-50.0, 50.0],
            ),
            (
                "elliptic cylinder",
                Surface::EllipticCylinder(
                    EllipticCylinder::new(
                        c.clone(),
                        a.clone(),
                        r.clone(),
                        one(49.0),
                        one(6.25),
                        dec,
                    )
                    .unwrap(),
                ),
                Round::EllipticCylinder([7.0, 2.5]),
                [-50.0, 50.0],
            ),
            (
                "cone",
                Surface::Cone(Cone::new(c.clone(), a.clone(), one(0.375), r.clone(), dec).unwrap()),
                Round::Cone {
                    r: 0.0,
                    slope: 0.375,
                },
                [0.1, 50.0],
            ),
            (
                "sphere",
                Surface::Sphere(
                    Sphere::new(c.clone(), one(12.0), a.clone(), r.clone(), dec).unwrap(),
                ),
                Round::Sphere(12.0),
                [-PI / 2.0, PI / 2.0],
            ),
            (
                "ring",
                Surface::Torus(
                    Torus::new(c.clone(), a.clone(), one(9.0), one(2.0), r.clone(), dec).unwrap(),
                ),
                Round::Torus {
                    major: 9.0,
                    minor: 2.0,
                    tube: Tube::Whole,
                },
                [0.0, TAU],
            ),
            (
                "ring over its axis",
                Surface::TorusSheet(
                    TorusSheet::new(c.clone(), a.clone(), one(2.0), one(5.0), r.clone(), dec)
                        .unwrap(),
                ),
                Round::Torus {
                    major: 2.0,
                    minor: 5.0,
                    tube: Tube::Outer,
                },
                [-1.9, 1.9],
            ),
        ];
        for (name, exact, round, heights) in table {
            for _ in 0..40 {
                let uv = [
                    dice.between(-TAU, TAU),
                    dice.between(heights[0], heights[1]),
                ];
                let (jet, (_, lost)) = (round.jet(&f, uv), round.point(&f, uv));
                let [u, v] = uv.map(ball);
                let gap = off(jet.p, &exact.evaluate(&u, &v, dec).unwrap());
                assert!(
                    gap <= 2.0 * lost,
                    "{name} at {uv:?}: {gap:e} over {:e}",
                    lost
                );
                let slopes = exact.derivatives(&u, &v, dec).unwrap();
                for i in 0..2 {
                    let gap = length(sub(jet.d[i], read(&slopes[i])));
                    assert!(
                        gap <= 1e-13 * (1.0 + length(jet.d[i])),
                        "{name} slope {i} at {uv:?}: {gap:e}"
                    );
                }
                bends(name, uv, |uv| round.jet(&f, uv));
            }
        }
    }
}

/// The second derivatives against differences of the first.
fn bends(name: &str, uv: Uv, jet: impl Fn(Uv) -> catallax_shapes::binary64::Jet) {
    let (at, h) = (jet(uv), 1e-5);
    for (i, j, k) in [(0, 0, 0), (0, 1, 1), (1, 1, 2)] {
        let step = |s: f64| {
            let mut there = uv;
            there[j] += s;
            jet(there).d[i]
        };
        let found = scaled(sub(step(h), step(-h)), 0.5 / h);
        let gap = length(sub(at.dd[k], found));
        let size = 1.0 + length(at.dd[k]) + length(at.d[0]) + length(at.d[1]);
        assert!(gap < 1e-5 * size, "{name} bend {k} at {uv:?}: {gap:e}");
    }
}

#[test]
fn every_spline_is_where_exact_arithmetic_puts_it() {
    let mut dice = Dice(2);
    let dec = &mut Decider::default();
    for degree in [[1, 1], [2, 3], [3, 3], [5, 2], [8, 8], [30, 2]] {
        for weighted in [false, true] {
            let exact = spline_surface(degree, weighted, &mut dice);
            let net = Net::of(&exact, &origin(), dec).unwrap();
            for _ in 0..40 {
                let uv = [0; 2].map(|_| dice.between(0.001, 0.999));
                let (jet, lost) = (net.jet(uv, Knot::Starts), net.lost(uv));
                let [u, v] = uv.map(ball);
                let gap = off(jet.p, &exact.evaluate(&u, &v, dec).unwrap());
                assert!(gap <= lost, "{degree:?} at {uv:?}: {gap:e} over {:e}", lost);
                let slopes = exact.derivatives(&u, &v, dec).unwrap();
                for i in 0..2 {
                    let gap = length(sub(jet.d[i], read(&slopes[i])));
                    assert!(
                        gap <= 1e-12 * (1.0 + length(jet.d[i])),
                        "{degree:?} slope {i}: {gap:e}"
                    );
                }
                assert_eq!(jet.p.map(f64::to_bits), net.point(uv).map(f64::to_bits));
                if [0.125, 0.25, 0.5, 0.875]
                    .iter()
                    .all(|k| uv.iter().all(|t| (t - k).abs() > 1e-4))
                {
                    bends("spline", uv, |uv| net.jet(uv, Knot::Starts));
                }
            }
        }
    }
}

#[test]
fn every_kind_of_curve_is_where_exact_arithmetic_puts_it() {
    let mut dice = Dice(3);
    let dec = &mut Decider::default();
    for (o, z, x, f) in frames() {
        let line = Curve::Line(Line::new(point(o), way(x), dec).unwrap());
        let circle =
            Curve::Circle(Circle::new(point(o), way(z), real(20.25), way(x), dec).unwrap());
        let ellipse = Curve::Ellipse(
            Ellipse::new(point(o), way(z), way(x), real(49.0), real(6.25), dec).unwrap(),
        );
        for _ in 0..40 {
            let t = dice.between(-TAU, TAU);
            let truth = |curve: &Curve| curve.evaluate(&ball(t), dec).unwrap().unwrap();
            let slack = 1e-15 * (length(o) + 50.0);
            assert!(off(along(o, x, t), &truth(&line)) < 4.0 * slack);
            for (curve, conic) in [
                (&circle, Conic::Ellipse([4.5; 2])),
                (&ellipse, Conic::Ellipse([7.0, 2.5])),
            ] {
                let [[a, b], ..] = conic.jet(t);
                assert!(off(f.point([a, b, 0.0]), &truth(curve)) < 4.0 * slack);
            }
        }
    }
    for degree in [1, 2, 3, 5, 8, 40] {
        for weighted in [false, true] {
            let exact = spline_curve(degree, weighted, &mut dice);
            let strand = Strand::of(&exact, &origin(), dec).unwrap();
            for _ in 0..40 {
                let t = dice.between(0.0, 1.0);
                let jet = strand.jet(t, Knot::Starts);
                assert!(off(jet.p, &exact.evaluate(&ball(t), dec).unwrap()) <= strand.lost(t));
            }
        }
    }
}

/// The least distance over a grid.
fn seen(steps: [usize; 2], domain: [[f64; 2]; 2], gap: impl Fn(Uv) -> f64) -> f64 {
    let at = |i: usize, k: usize| {
        domain[i][0] + (domain[i][1] - domain[i][0]) * k as f64 / steps[i] as f64
    };
    (0..=steps[0])
        .flat_map(|i| (0..=steps[1]).map(move |j| (i, j)))
        .map(|(i, j)| gap([at(0, i), at(1, j)]))
        .fold(f64::INFINITY, f64::min)
}
fn proved(name: &str, found: Option<Nearest>, seen: f64) {
    let found = found.unwrap();
    assert!(
        found.short <= 0.0,
        "{name}: not finished, {:e} short",
        found.short
    );
    assert!(
        found.at.gap <= seen + 1e-9,
        "{name}: {} where a grid sees {seen}",
        found.at.gap
    );
    assert!(found.at.settled, "{name}: not settled");
}

#[test]
fn no_place_of_a_round_surface_or_a_conic_is_nearer_than_the_foot() {
    let mut dice = Dice(4);
    let f = frames()[1].3;
    let kinds = [
        (Round::Cylinder(4.5), [-60.0, 60.0]),
        (Round::Cylinder(-4.5), [-60.0, 60.0]),
        (Round::EllipticCylinder([7.0, 2.5]), [-60.0, 60.0]),
        (Round::EllipticCylinder([2.5, 7.0]), [-60.0, 60.0]),
        (Round::Cone { r: 3.0, slope: 0.4 }, [-80.0, 80.0]),
        (Round::Sphere(12.0), [-PI / 2.0, PI / 2.0]),
        (Round::Sphere(-12.0), [-PI / 2.0, PI / 2.0]),
        (
            Round::Torus {
                major: 9.0,
                minor: 2.0,
                tube: Tube::Whole,
            },
            [0.0, TAU],
        ),
        (
            Round::Torus {
                major: 2.0,
                minor: 5.0,
                tube: Tube::Whole,
            },
            [0.0, TAU],
        ),
    ];
    for (round, heights) in kinds {
        for _ in 0..60 {
            let local = dice.vector(20.0);
            let gap = |uv: Uv| length(sub(round.jet(&f, uv).p, f.point(local)));
            let found = gap(round.foot(f.local(f.point(local)), 1e-9, 0.0));
            let seen = seen([240, 240], [[0.0, TAU], heights], gap);
            assert!(
                found <= seen + 1e-9,
                "{round:?} from {local:?}: {found} where a grid sees {seen}"
            );
        }
    }
    let conics = [
        Conic::Ellipse([7.0, 2.5]),
        Conic::Ellipse([-2.5, 7.0]),
        Conic::Hyperbola([3.0, 2.0]),
        Conic::Hyperbola([-1.0, 4.0]),
        Conic::Parabola(1.5),
        Conic::Parabola(-0.3),
    ];
    for conic in conics {
        for turn in 0..400 {
            // On the axes too, where the nearest place is not one alone.
            let [x, y, _] = dice.vector(20.0);
            let p = [[x, y], [x, 0.0], [0.0, y], [0.0, 0.0]][usize::from(turn > 300) * (turn % 4)];
            let gap = |uv: Uv| {
                let [[a, b], ..] = conic.jet(uv[0]);
                (a - p[0]).hypot(b - p[1])
            };
            let (found, seen) = (
                gap([conic.foot(p), 0.0]),
                seen([4000, 0], [[-7.0, 7.0], [0.0, 0.0]], gap),
            );
            assert!(
                found <= seen + 1e-9,
                "{conic:?} from {p:?}: {found} where a grid sees {seen}"
            );
        }
    }
}

#[test]
fn no_place_of_a_spline_is_nearer_than_the_one_found() {
    let mut dice = Dice(5);
    let dec = &mut Decider::default();
    for degree in [[1, 1], [2, 3], [3, 3], [5, 2]] {
        for weighted in [false, true] {
            let exact = spline_surface(degree, weighted, &mut dice);
            let net = Net::of(&exact, &origin(), dec).unwrap();
            for _ in 0..25 {
                let target = add([20.0, 16.0, 0.0], dice.vector(30.0));
                let seen = seen([80, 80], [[0.0, 1.0]; 2], |uv| {
                    length(sub(net.point(uv), target))
                });
                for seed in [None, Some([0.9, 0.1])] {
                    proved("net", net.nearest(target, seed, [false; 2], || true), seen);
                }
            }
        }
    }
    let f = Frame {
        o: [15.0, -40.0, 0.0],
        x: [0.0, 1.0, 0.0],
        y: [0.0, 0.0, 1.0],
        z: [1.0, 0.0, 0.0],
    };
    for degree in [1, 2, 3, 5] {
        for weighted in [false, true] {
            let strand =
                Strand::of(&spline_curve(degree, weighted, &mut dice), &origin(), dec).unwrap();
            for _ in 0..40 {
                let target = add([20.0, 0.0, 0.0], dice.vector(30.0));
                let line = |gap: &dyn Fn(V) -> f64| {
                    seen([4000, 0], [[0.0, 1.0], [0.0, 0.0]], |uv| {
                        gap(strand.point(uv[0]))
                    })
                };
                proved(
                    "strand",
                    strand.nearest(target, None, false, || true),
                    line(&|p| length(sub(p, target))),
                );
                let sweep = [0.5, 0.25, 2.0];
                let flat = |p: V| {
                    let (d, w) = (sub(p, target), unit(sweep).unwrap());
                    length(along(d, w, -dot(d, w)))
                };
                proved(
                    "swept",
                    strand.nearest_swept(target, sweep, false, || true),
                    line(&flat),
                );
                let turned = |p: V| {
                    let (a, b) = (f.local(p), f.local(target));
                    (a[0].hypot(a[1]) - b[0].hypot(b[1])).hypot(a[2] - b[2])
                };
                proved(
                    "turned",
                    strand.nearest_turned(strand.domain(), target, &f, false, || true),
                    line(&turned),
                );
                assert!(strand.half_plane(&f).is_none(), "it winds round the axis");
            }
        }
    }
}

/// A thread passes a point many times between any few samples, and its
/// nearest turn is found whatever place the search is told to start from.
#[test]
fn a_seed_on_another_turn_does_not_hide_the_nearest() {
    let turns = 40;
    let controls: Vec<[f64; 4]> = (0..=8 * turns)
        .map(|k| {
            let (s, c) = (f64::from(k) * PI / 4.0).sin_cos();
            [5.0 * c, 5.0 * s, 0.05 * f64::from(k), 1.0]
        })
        .collect();
    let count = controls.len();
    let knots: Vec<f64> = (0..count + 4).map(|i| i.clamp(3, count) as f64).collect();
    let strand = Strand::new(3, knots, controls).unwrap();
    let [low, high] = strand.domain();
    let mut dice = Dice(6);
    for _ in 0..60 {
        let t = dice.between(low, high);
        let target = strand.point(t);
        for seed in [None, Some(low), Some(high), Some(low + 0.37 * (high - low))] {
            let found = strand.nearest(target, seed, false, || true).unwrap();
            assert!(
                found.at.gap < 1e-9 && (found.at.uv[0] - t).abs() < 1e-6,
                "{t} from {seed:?}: {found:?}"
            );
        }
    }
}

/// The search stops at its limit where every place is as near, and says so
/// in a number no larger than the truth allows.
#[test]
fn a_search_is_paid_for_and_says_what_it_did_not_finish() {
    let mut dice = Dice(7);
    let dec = &mut Decider::default();
    let net = Net::of(&spline_surface([3, 3], true, &mut dice), &origin(), dec).unwrap();
    let mut left = 5;
    let found = net.nearest([20.0, 16.0, 30.0], None, [false; 2], || {
        left -= 1;
        left > 0
    });
    assert!(found.is_none());
    // An eighth of a ball as one rational patch, asked for its centre.
    let w = std::f64::consts::FRAC_1_SQRT_2;
    let arc = [[1.0, 0.0, 1.0], [1.0, 1.0, w], [0.0, 1.0, 1.0]];
    let controls = arc
        .iter()
        .flat_map(|[c, s, a]| {
            arc.map(|[out, up, b]| {
                let weight = a * b;
                [
                    5.0 * c * out * weight,
                    5.0 * s * out * weight,
                    5.0 * up * weight,
                    weight,
                ]
            })
        })
        .collect();
    let quarter = || vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let eighth = Net::new([2, 2], [quarter(), quarter()], controls).unwrap();
    let found = eighth.nearest([0.0; 3], None, [false; 2], || true).unwrap();
    assert!(
        (found.at.gap - 5.0).abs() < 1e-12 && found.short < 1e-2,
        "{found:?}"
    );
}

/// A point just inside what is set off from a spline is as far from a ring of
/// the spline as from its nearest place. The search still ends after a few
/// looks, with the place that a grid has, on either side, for a surface, for a
/// curve that is swept and for one that is turned.
#[test]
fn a_point_beside_what_is_set_off_is_found_at_little_cost() {
    let mut dice = Dice(41);
    let clamped = |count: usize| {
        let mut knots = vec![0.0; 4];
        knots.extend((1..count - 3).map(|k| k as f64));
        knots.extend([(count - 3) as f64; 4]);
        knots
    };
    let law_of = |kind: usize, target: V, f: &Frame| match kind {
        0 => Law::Own(target),
        1 => Law::Swept(target, f.z),
        _ => {
            let [x, y, up] = f.local(target);
            Law::Turned(*f, [x.hypot(y), up])
        }
    };
    let mut most = [0; 3];
    for round in 0..240 {
        let kind = round % 3;
        let (z, other) = (unit(dice.vector(1.0)).unwrap(), dice.vector(1.0));
        let x = unit(cross(other, z)).unwrap();
        let f = Frame {
            o: dice.vector(500.0),
            x,
            y: cross(z, x),
            z,
        };
        let count = 5 + round % 5;
        let across = if kind == 0 { 6 } else { 1 };
        let bend = dice.between(0.0, 3.0);
        let mut controls = Vec::new();
        for i in 0..count {
            for j in 0..across {
                let own = [
                    10.0 * i as f64 + dice.between(-1.0, 1.0),
                    10.0 * j as f64 + dice.between(-1.0, 1.0),
                    dice.between(-bend, bend),
                ];
                // A swept curve lies any way across the sweep. A turned one is in a
                // plane of the axis, away from it.
                let own = match kind {
                    0 => own,
                    1 => [own[0], own[2], 3.0 * own[1]],
                    _ => [0.6 * (30.0 + own[2]), 0.8 * (30.0 + own[2]), own[0]],
                };
                let w = dice.between(0.8, 1.25);
                let p = f.point(own);
                controls.push([w * p[0], w * p[1], w * p[2], w]);
            }
        }
        let (degree, knots) = if kind == 0 {
            ([3, 3], [clamped(count), clamped(across)])
        } else {
            ([3, 0], [clamped(count), vec![0.0, 1.0]])
        };
        let net = Net::new(degree, knots, controls).unwrap();
        // Every fourth is set off by a length far more than the part is wide, but
        // for a turned one, which that would take across its axis.
        let wide = round % 4 == 3 && bend < 0.6 && kind != 2;
        let arm = if wide { 30.0 } else { dice.between(0.2, 6.0) };
        let arm = arm * if round % 2 == 0 { 1.0 } else { -1.0 };
        // The point set off, in what the distance is measured in.
        let set = |uv: Uv| -> V {
            let at = net.slopes(uv, Knot::Starts);
            match kind {
                0 => along(at.p, unit(cross(at.d[0], at.d[1])).unwrap(), arm),
                1 => along(at.p, unit(cross(at.d[0], f.z)).unwrap(), arm),
                _ => {
                    let own = f.half_plane(Jet {
                        d: [at.d[0], [0.0; 3]],
                        ..at
                    });
                    let [out, up, _] = own.d[0];
                    along(own.p, unit([up, -out, 0.0]).unwrap(), arm)
                }
            }
        };
        let domain = net.domain();
        let inner: Uv = std::array::from_fn(|i| {
            let [low, high] = domain[i];
            // On a border too, where the target may lie past it.
            let share = if round % 5 == i {
                1.0
            } else {
                dice.between(0.1, 0.9)
            };
            low + (high - low) * share
        });
        let near = set(inner);
        let away = {
            let at = net.slopes(inner, Knot::Starts).p;
            match kind {
                0 => unit(sub(near, at)).unwrap(),
                1 => {
                    let d = sub(near, at);
                    unit(along(d, f.z, -dot(d, f.z))).unwrap()
                }
                _ => {
                    let own = f.local(at);
                    unit(sub(near, [own[0].hypot(own[1]), own[2], 0.0])).unwrap()
                }
            }
        };
        for beside in [-0.1, -1e-3, -1e-5, 0.0, 1e-5, 1e-3, 0.1] {
            let past = {
                let own = |uv| set(uv);
                let back: Uv =
                    std::array::from_fn(|i| inner[i] - if round % 5 == i { 1e-3 } else { 0.0 });
                unit(sub(near, own(back))).unwrap_or([0.0; 3])
            };
            let there = along(along(near, away, beside), past, 2.0 * beside.abs());
            let target = match kind {
                0 => there,
                1 => along(there, f.z, 7.0),
                _ => f.point([-there[0], 0.0, there[1]]),
            };
            let law = law_of(kind, target, &f);
            let gap = |uv: Uv| {
                let d = sub(set(uv), there);
                length(if kind == 1 {
                    along(d, f.z, -dot(d, f.z))
                } else {
                    d
                })
            };
            let mut looks = 0;
            let off = SetOff {
                by: [arm.abs(); 2],
                square: None,
            };
            let found = net.search(&law, off, domain, None, 1e-9, |uv, _| {
                looks += 1;
                let flat = |p: V| {
                    if kind == 1 {
                        along(p, f.z, -dot(sub(p, there), f.z))
                    } else {
                        p
                    }
                };
                let inside = |uv: Uv| -> Uv {
                    std::array::from_fn(|i| uv[i].clamp(domain[i][0], domain[i][1]))
                };
                let limits = domain.map(Some);
                let jet = |uv| differenced(|uv| Some(flat(set(inside(uv)))), uv);
                let found = climb(jet, there, uv, limits, [false; 2], 1e-11)?;
                Some(Some((found, Some(found.uv))))
            });
            let name = format!("round {round}, kind {kind}, off {arm}, beside {beside:e}");
            let steps = if kind == 0 { [160, 160] } else { [4000, 1] };
            let least = seen(steps, domain, gap).min(3.0 * beside.abs());
            proved(&name, found, least);
            most[kind] = most[kind].max(looks);
            assert!(looks < 200, "{name}: {looks} looks");
        }
    }
    println!("looks at most {most:?}");
}

/// A hat 2^-40 wide whose three knots are not binary64 numbers. With what their
/// rounding leaves out its value is right to rounding. Without it the knots
/// are known to a few percent of the span. Past the border the functions go on
/// and still add up to one.
#[test]
fn narrow_spans_keep_their_width_and_end_spans_go_on() {
    let (centre, step) = (2.2, 2.0_f64.powi(-41));
    let third = 2.0_f64.powi(-43) / 3.0;
    let knots = [0.0, 0.0, centre - step, centre, centre + step, 4.0, 4.0];
    let low = [0.0, 0.0, third, -third, third, 0.0, 0.0];
    let t = centre - step / 4.0;
    let axis = Axis::new(1, &knots, 5).unwrap();
    let expected = (step * 0.75 - third) / (step - 2.0 * third);
    let [near] = axis.rows::<1>(2, t);
    let [exact] = axis.with_low(&low).rows::<1>(2, t);
    assert!((exact[1] - expected).abs() <= 4.0 * f64::EPSILON);
    assert!((near[1] - expected).abs() > 1e-3);
    let knots = [0.0, 0.0, 0.0, 0.0, 0.3, 0.7, 1.0, 1.0, 1.0, 1.0];
    let axis = Axis::new(3, &knots, 6).unwrap();
    for t in [0.0, 0.1, 0.3, 0.5, 0.7, 0.99, 1.0, 1.2, -0.2] {
        let [shares, slopes] = axis.rows::<2>(axis.span(t, Knot::Starts), t);
        assert!((shares.iter().sum::<f64>() - 1.0).abs() < 1e-14, "{t}");
        assert!(slopes.iter().sum::<f64>().abs() < 1e-12, "{t}");
    }
    assert_eq!(
        [1.0, 1.2, -0.2, 0.3].map(|t| axis.span(t, Knot::Starts)),
        [5, 5, 3, 4]
    );
    assert_eq!(axis.span(0.3, Knot::Ends), 3);
    for broken in [[1.0, 0.0, 1.0, 1.0], [0.0; 4], [0.0, 0.0, f64::NAN, 1.0]] {
        assert!(Axis::new(1, &broken, 2).is_none());
    }
}

/// A conic between any two parameters is a spline with those ends and the same
/// points. The quotient that places its last knot can round past the end.
#[test]
fn every_part_of_a_conic_is_a_spline_with_its_ends() {
    let mut dice = Dice(9);
    let (.., f) = frames().into_iter().next().unwrap();
    for conic in [
        Conic::Ellipse([6.0, 2.5]),
        Conic::Hyperbola([3.0, 1.5]),
        Conic::Parabola(-1.25),
    ] {
        for _ in 0..4000 {
            let low = dice.between(-3.0, 2.0);
            let high = low + dice.between(1e-6, TAU);
            let strand = conic.strand(&f, [low, high]).unwrap();
            assert_eq!(
                strand.domain().map(f64::to_bits),
                [low, high].map(f64::to_bits)
            );
            let x = dice.between(low, high);
            let inner = strand.breaks();
            let after = inner.partition_point(|knot| *knot <= x);
            let from = if after == 0 { low } else { inner[after - 1] };
            let to = inner.get(after).copied().unwrap_or(high);
            let [[a, b], ..] = conic.jet(conic.between([from, to], x));
            let gap = length(sub(strand.point(x), f.point([a, b, 0.0])));
            assert!(
                gap < 1e-12 * (1.0 + a.hypot(b)),
                "{conic:?} at {x}: {gap:e}"
            );
        }
    }
}

/// The least value over a range by force: many places, and every low one of
/// them closed in on.
fn forced([low, high]: [f64; 2], count: usize, gap: impl Fn(f64) -> f64) -> f64 {
    let at = |k: usize| low + (high - low) * k as f64 / count as f64;
    let row: Vec<f64> = (0..=count).map(|k| gap(at(k))).collect();
    let mut least = f64::INFINITY;
    for k in 0..=count {
        let beside = [k.saturating_sub(1), (k + 1).min(count)];
        if beside.iter().any(|i| row[*i] < row[k]) {
            continue;
        }
        let [mut from, mut to] = beside.map(at);
        for _ in 0..90 {
            let [a, b] = [(2.0 * from + to) / 3.0, (from + 2.0 * to) / 3.0];
            if gap(a) <= gap(b) {
                to = b;
            } else {
                from = a;
            }
        }
        least = least.min(row[k]).min(gap(0.5 * (from + to)));
    }
    least
}

/// Offsets from an axis, down to what no sum keeps.
const BESIDE: [f64; 12] = [
    0.0, 1e-300, 1e-19, 1e-17, 1e-16, 1e-15, 1e-13, 1e-12, 1e-9, 1e-6, 1e-3, 0.3,
];

/// Thin, nearly round and round ellipses, tiny and huge, for points on both
/// axes and beside them. Next to the long axis the nearest place jumps from one
/// side of the ellipse's tip to the other, and what says where is as small as
/// the offset.
#[test]
fn the_nearest_place_of_a_conic_is_found_beside_its_axes() {
    let along = [
        0.0,
        1e-9,
        0.2,
        0.45,
        0.75,
        0.9,
        1.0 - 1e-12,
        1.0,
        1.0 + 1e-9,
        1.4,
        30.0,
    ];
    for size in [1e-4, 20.0, 1e5] {
        for ratio in [
            1.0,
            1.0 + 1e-15,
            1.0 + 1e-9,
            1.001,
            1.3,
            2.0,
            40.0,
            1e3,
            1e6,
        ] {
            for [a, b] in [
                [size, size / ratio],
                [size / ratio, size],
                [-size, size / ratio],
            ] {
                let conic = Conic::Ellipse([a, b]);
                // The middles of the bends at the tips, where the feet part.
                let focus = (a * a - b * b).abs() / size;
                for step in along {
                    for reach in [size, focus] {
                        for beside in BESIDE {
                            let (x, y) = (step * reach, beside * size);
                            for p in [[x, y], [y, x], [-x, y], [x, -y]] {
                                let gap = |t: f64| {
                                    let [[c, s], ..] = conic.jet(t);
                                    (c - p[0]).hypot(s - p[1])
                                };
                                let (found, truth) =
                                    (gap(conic.foot(p)), forced([-PI, PI], 90, gap));
                                let allowed = 1e-13 * (size + p[0].abs() + p[1].abs());
                                assert!(
                                    found <= truth + allowed,
                                    "{conic:?} from {p:?}: {found} where there is {truth}"
                                );
                            }
                        }
                    }
                }
            }
        }
    }
    for size in [1e-3, 1.0, 1e4] {
        for conic in [
            Conic::Hyperbola([size, 0.5 * size]),
            Conic::Hyperbola([size, 1e3 * size]),
            Conic::Hyperbola([-1e3 * size, size]),
            Conic::Parabola(size),
            Conic::Parabola(-size),
        ] {
            for step in along {
                for beside in BESIDE {
                    let (x, y) = (3.0 * step * size, beside * size);
                    for p in [[x, y], [y, x], [-x, y], [x, -y]] {
                        let gap = |t: f64| {
                            let [[c, s], ..] = conic.jet(t);
                            (c - p[0]).hypot(s - p[1])
                        };
                        let t = conic.foot(p);
                        let (found, truth) = (gap(t), forced([-12.0, 12.0], 480, gap));
                        let [[c, s], ..] = conic.jet(t);
                        let allowed = 1e-13 * (size + c.abs() + s.abs() + p[0].abs() + p[1].abs());
                        assert!(
                            found <= truth + allowed,
                            "{conic:?} from {p:?}: {found} where there is {truth}"
                        );
                    }
                }
            }
        }
    }
}

/// The same through a tilted frame far from the origin, where a point on the
/// axis comes out a rounding beside it.
#[test]
fn a_tilted_ellipse_far_away_has_its_nearest_place() {
    for (.., f) in frames() {
        for far in [0.0, 1e3, 1e6] {
            let f = Frame {
                o: add(f.o, [far, -far, 0.5 * far]),
                ..f
            };
            for x in [-9.0, -3.0, 0.0, 1e-3, 9.0, 14.99, 15.0, 15.01, 19.0, 25.0] {
                let p = f.point([x, 0.0, 0.0]);
                let gap =
                    |uv: Uv| length(sub(Round::EllipticCylinder([20.0, 10.0]).jet(&f, uv).p, p));
                let found = gap(Round::EllipticCylinder([20.0, 10.0]).foot(f.local(p), 1e-9, 0.0));
                let truth = forced([-PI, PI], 720, |t| gap([t, 0.0]));
                assert!(
                    found <= truth + 1e-9 + 1e-15 * far,
                    "{x} at {far}: {found} where there is {truth}"
                );
            }
        }
    }
}

/// A ring of every kind: thin, as wide as its circle, wider, and with a tube
/// that was set off past its middle. A part of one keeps to itself.
#[test]
fn the_nearest_place_of_a_ring_is_on_the_part_there_is() {
    let mut dice = Dice(11);
    for minor in [1.0, -0.5, -1.0, 2.999, -2.999, 3.0, 3.001, 5.0, -5.0, 40.0] {
        let end = libm::acos(-(3.0 / f64::abs(minor)).min(1.0));
        let parts: &[(Tube, [f64; 2])] = if f64::abs(minor) > 3.0 && minor > 0.0 {
            &[
                (Tube::Whole, [-PI, PI]),
                (Tube::Outer, [-end, end]),
                (Tube::Inner, [end, TAU - end]),
            ]
        } else {
            &[(Tube::Whole, [-PI, PI])]
        };
        for &(tube, range) in parts {
            let ring = Round::Torus {
                major: 3.0,
                minor,
                tube,
            };
            for turn in 0..300 {
                let [x, y, z] = dice.vector(8.0);
                let on = ring.place([dice.between(-PI, PI), dice.between(range[0], range[1])]);
                let p = match turn % 5 {
                    0 => [x, y, 0.0],
                    1 => [0.0, 0.0, z],
                    2 => on,
                    _ => [x, y, z],
                };
                let gap = |uv: Uv| length(sub(ring.place(uv), p));
                let [u, v] = ring.foot(p, 1e-12, 0.0);
                assert!(
                    tube == Tube::Whole || (range[0] - 1e-9..=range[1] + 1e-9).contains(&v),
                    "{ring:?}: {v} is not in {range:?}"
                );
                let side = libm::atan2(p[1], p[0]);
                let truth = [side, side + PI]
                    .map(|u| forced(range, 360, |v| gap([u, v])))
                    .into_iter()
                    .fold(f64::INFINITY, f64::min);
                let found = gap([u, v]);
                assert!(
                    found <= truth + 1e-9,
                    "{ring:?} from {p:?}: {found} where there is {truth}"
                );
            }
        }
    }
}

/// A profile turned about an axis near it and as far away as ten kilometres.
/// Far off, the square of the distance is a small difference of large numbers.
#[test]
fn a_turned_curve_hides_nothing_however_far_its_axis_is() {
    let mut dice = Dice(12);
    let base = Frame {
        o: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    for far in [0.0, 5.0, 1e2, 1e4, 1e6, 1e7] {
        for rough in [1e-4, 1e-2, 1.0] {
            for turn in 0..60 {
                let count = 5 + turn % 9;
                let side = [libm::cos(0.7), libm::sin(0.7)];
                let mut knots = vec![0.0; 4];
                knots.extend((1..count - 3).map(|k| k as f64));
                knots.extend(vec![(count - 3) as f64; 4]);
                let controls: Vec<[f64; 4]> = (0..count)
                    .map(|k| {
                        let w = if turn % 3 == 0 {
                            dice.between(0.2, 5.0)
                        } else {
                            1.0
                        };
                        let out = far + 1.0 + dice.between(0.0, rough);
                        // Half of them lie in one plane with the axis.
                        let lean = (turn % 4 / 2) as f64 * dice.between(-rough, rough);
                        // Half of them pass each point many times.
                        let up = if turn % 2 == 0 {
                            dice.between(0.0, 3.0 * rough)
                        } else {
                            k as f64
                        };
                        [
                            w * (out * side[0] - lean * side[1]),
                            w * (out * side[1] + lean * side[0]),
                            w * up,
                            w,
                        ]
                    })
                    .collect();
                let strand = Strand::new(3, knots, controls).unwrap();
                let half = strand.half_plane(&base);
                assert!(half.is_some() || turn % 4 > 1, "axis {far}: a flat profile");
                let on = strand.point(dice.between(0.0, (count - 3) as f64));
                let shift = dice.vector([1e-3 * rough, rough, 3.0][turn % 3]);
                let target = add(on, shift);
                let law = |p: V| {
                    let (a, b) = (base.local(p), base.local(target));
                    (a[0].hypot(a[1]) - b[0].hypot(b[1])).hypot(a[2] - b[2])
                };
                let truth = forced(strand.domain(), 900, |t| law(strand.point(t)));
                let turned = strand.nearest_turned(strand.domain(), target, &base, false, || true);
                let [x, y, up] = base.local(target);
                let laid = half.map(|flat| {
                    flat.nearest_in(strand.domain(), [x.hypot(y), up, 0.0], None, || true)
                });
                for found in [Some(turned), laid].into_iter().flatten() {
                    let found = found.unwrap();
                    let own = law(strand.point(found.at.uv[0]));
                    assert!(found.short <= 0.0);
                    assert!(
                        own <= truth + 1e-9 + 32.0 * f64::EPSILON * far,
                        "axis {far}, rough {rough}: {own:e} where there is {truth:e}"
                    );
                }
            }
        }
    }
}

/// A profile that goes over the axis, or stands off from it beside it, makes
/// another surface than the same curve in a plane, and is told apart.
#[test]
fn a_curve_across_the_axis_is_no_half_plane_of_it() {
    let base = Frame {
        o: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let half = |from: V, to: V| {
        let ends = [from, to].map(|[x, y, z]| [x, y, z, 1.0]);
        Strand::new(1, vec![0.0, 0.0, 1.0, 1.0], ends.to_vec())
            .unwrap()
            .half_plane(&base)
    };
    assert!(half([-1.0, 0.0, 0.0], [3.0, 0.0, 1.0]).is_none());
    assert!(half([1.0, 1e-3, 0.0], [3.0, 0.0, 1.0]).is_none());
    assert!(half([0.0, 1e-9, 0.0], [3.0, 0.0, 1.0]).is_none());
    assert!(half([0.0, 0.0, 0.0], [0.0, 0.0, 1.0]).is_none());
    let flat = half([0.0, 0.0, 0.0], [-3.0, -4.0, 1.0]).unwrap();
    assert!(length(sub(flat.point(1.0), [5.0, 1.0, 0.0])) < 1e-14);
}

/// Smooth nets of many spans, whose slopes are bounded for whole groups of
/// them: near the surface, at its bends' middles and far off, with and without
/// weights, a crease and a side that is one point.
#[test]
fn a_group_of_spans_is_closed_only_where_nothing_in_it_is_nearer() {
    let mut dice = Dice(13);
    for kind in 0..5 {
        for turn in 0..12 {
            let (m, n) = (4 + turn % 9, 4 + (turn * 5) % 7);
            let line = |count: usize| {
                let mut knots = vec![0.0; 4];
                knots.extend((1..count - 3).map(|k| k as f64));
                knots.extend(vec![(count - 3) as f64; 4]);
                knots
            };
            let bend = dice.between(0.3, 5.5);
            let mut knots = [line(m), line(n)];
            if kind == 3 && m >= 7 {
                // Three equal knots inside.
                knots[0][5] = knots[0][4];
                knots[0][6] = knots[0][4];
            }
            let controls = (0..m * n)
                .map(|k| {
                    let (i, j) = ((k / n) as f64 / (m - 1) as f64, (k % n) as f64);
                    let w = if kind == 1 {
                        dice.between(0.3, 3.0)
                    } else {
                        1.0
                    };
                    let r = if kind == 4 { j } else { 10.0 };
                    let wave = if kind == 2 {
                        dice.between(-0.4, 0.4)
                    } else {
                        0.0
                    };
                    let (s, c) = libm::sincos(bend * i);
                    [w * (r + wave) * c, w * (r + wave) * s, w * 2.0 * j, w]
                })
                .collect();
            let net = Net::new([3, 3], knots, controls).unwrap();
            let domain = net.domain();
            for k in 0..14 {
                let place = [0, 1].map(|i| dice.between(domain[i][0], domain[i][1]));
                let far = [1e-7, 1e-3, 0.1, 2.0, 9.0, 11.0, 60.0][k % 7];
                let target = add(net.point(place), dice.vector(far));
                let mut truth = f64::INFINITY;
                // A grid, and steps of a grid ever finer round its lowest places.
                let count = 60;
                let gap = |uv: Uv| length(sub(net.point(uv), target));
                let wide = [0, 1].map(|i| (domain[i][1] - domain[i][0]) / count as f64);
                let at = |i: usize, j: usize| [i, j].map(|x| x as f64);
                let place = |[i, j]: Uv| [domain[0][0] + wide[0] * i, domain[1][0] + wide[1] * j];
                let mut row: Vec<(f64, Uv)> = (0..=count)
                    .flat_map(|i| (0..=count).map(move |j| at(i, j)))
                    .map(|uv| (gap(place(uv)), uv))
                    .collect();
                row.sort_by(|a, b| a.0.total_cmp(&b.0));
                for (_, start) in row.iter().take(8) {
                    let (mut best, mut step) = (*start, 1.0);
                    let hold = |x: f64| x.clamp(0.0, count as f64);
                    while step > 1e-10 {
                        let around = (-2..=2).flat_map(|i| (-2..=2).map(move |j| (i, j)));
                        let next = around
                            .map(|(i, j)| {
                                [
                                    hold(best[0] + 0.5 * step * f64::from(i)),
                                    hold(best[1] + 0.5 * step * f64::from(j)),
                                ]
                            })
                            .min_by(|a, b| gap(place(*a)).total_cmp(&gap(place(*b))))
                            .unwrap();
                        if gap(place(next)) < gap(place(best)) {
                            best = next;
                        } else {
                            step *= 0.5;
                        }
                    }
                    truth = truth.min(gap(place(best)));
                }
                for seed in [None, Some([domain[0][1], domain[1][0]])] {
                    let found = net.nearest(target, seed, [false; 2], || true).unwrap();
                    assert!(found.short <= 0.0);
                    assert!(
                        found.at.gap <= truth + 2e-9,
                        "kind {kind}, {far} off: {} where there is {truth}",
                        found.at.gap
                    );
                }
            }
        }
    }
}

/// A ball as a spline, whose sides are poles and whose seam has two names.
fn spline_ball(f: &Frame, centre: V, size: f64) -> Net {
    let place = |eighth: usize| {
        let (sin, cos) = libm::sincos(PI / 4.0 * eighth as f64);
        let (out, weight) = if eighth.is_multiple_of(2) {
            (1.0, 1.0)
        } else {
            (2.0_f64.sqrt(), 0.5_f64.sqrt())
        };
        [out * cos, out * sin, weight]
    };
    let mut controls = Vec::new();
    for turn in 0..9 {
        let [x, y, across] = place(turn);
        for up in 0..5 {
            let [out, height, along] = place(up + 6);
            let w = across * along;
            let p = f.vector([out * x, out * y, height]);
            let p = add(centre, scaled(p, size));
            controls.push([w * p[0], w * p[1], w * p[2], w]);
        }
    }
    let knots = [
        vec![
            0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0,
        ],
        vec![0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0],
    ];
    Net::new([2, 2], knots, controls).unwrap()
}

/// From a pole every way leads on, and the start has the angle of only one.
/// Steps from there reach a point that lies any other way, as near the pole as
/// a point can be told from it, on the surface and beside it.
#[test]
fn steps_from_a_pole_turn_to_the_point() {
    for (size, centre) in [(7.0, [30.0, 30.0, 20.0]), (70.0, [1e3, -2e3, 5.0])] {
        for (.., f) in frames() {
            let net = spline_ball(&f, centre, size);
            let limits = net.domain().map(Some);
            for pole in [0.0_f64, 1.0] {
                for deep in [1e-7_f64, 1e-6, 1e-4, 1e-2, 0.1, 0.3] {
                    for to in 0..12 {
                        let v = (pole - deep).abs();
                        let on = net.point([f64::from(to) / 12.0, v]);
                        let out = sub(on, centre);
                        for off in [0.0, 1e-3, -0.05] {
                            let p = add(on, scaled(out, off));
                            for from in 0..12 {
                                let start = [f64::from(from) / 12.0, pole];
                                let jet = |uv| Some(net.jet(uv, Knot::Starts));
                                let round = [true, false];
                                let found = climb(jet, p, start, limits, round, net.grain(p));
                                let found = found.unwrap();
                                assert!(
                                    found.gap <= length(sub(p, on)) + 8.0 * net.grain(p),
                                    "size {size}, {deep:e} from the pole, way {to} of 12 \
                                     from {from}, {off} off: {:e} short",
                                    found.gap - length(sub(p, on))
                                );
                            }
                        }
                    }
                }
            }
        }
    }
}

/// Steps along a meridian from any start on it keep its angle, up to the poles
/// themselves, where the angle moves nothing and rounding would give any.
#[test]
fn steps_along_a_seam_and_into_a_pole_keep_their_angle() {
    for (size, centre) in [
        (7.0, [30.0, 30.0, 20.0]),
        (0.01, [0.0; 3]),
        (3e3, [1e4, -2e4, 5.0]),
    ] {
        for (.., f) in frames() {
            let net = spline_ball(&f, centre, size);
            for u in [0.0, 1.0, 0.13, 0.25, 0.61] {
                for back in [false, true] {
                    let mut uv = [u, 0.5];
                    for k in 1..=40 {
                        // Closer and closer to the pole, and then on it.
                        let v = if k == 40 { 0.0 } else { 0.5 * 0.6_f64.powi(k) };
                        let v = if back { 1.0 - v } else { v };
                        let p = net.point([u, v]);
                        let jet = |uv| Some(net.jet(uv, Knot::Starts));
                        let limits = net.domain().map(Some);
                        let found = climb(jet, p, uv, limits, [true, false], net.grain(p)).unwrap();
                        // As far as the point tells the angle.
                        let speed = length(net.jet([u, v], Knot::Starts).d[0]);
                        let allowed = if speed > net.grain(p) {
                            1e-9 + 4.0 * net.grain(p) / speed
                        } else {
                            1.0
                        };
                        let off = (found.uv[0] - uv[0]).abs();
                        assert!(
                            off <= allowed.min(1e-3) || speed <= net.grain(p) && off <= 1e-3,
                            "size {size}, angle {u}, {v:e}: from {} to {}",
                            uv[0],
                            found.uv[0]
                        );
                        assert!(found.gap <= 1e-9 * size + net.grain(p));
                        uv = found.uv;
                    }
                }
            }
        }
    }
}

/// A point almost as far off as a surface bends, where the distance hardly
/// changes along it. The foot is still found to what the figures tell: the
/// rounding of a point over the share of the distance that is left.
#[test]
fn a_foot_is_sharp_where_the_surface_bends_about_the_point() {
    let mut dice = Dice(14);
    for (.., f) in frames() {
        for left in [1e-3, 1e-5, 1e-7] {
            let bend = 16.0;
            // z = -x^2 / 32 - y^2 / 64 over a square of 8.
            let row = |x: f64| [(-4.0, 16.0), (0.0, -16.0), (4.0, 16.0)].map(|(a, s)| (x + a, s));
            let controls: Vec<[f64; 4]> = row(0.0)
                .into_iter()
                .flat_map(|(x, a)| {
                    row(0.0).map(|(y, b)| {
                        let p = f.point([x, y, -a / (2.0 * bend) - b / 64.0]);
                        [p[0], p[1], p[2], 1.0]
                    })
                })
                .collect();
            let line = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
            let net = Net::new([2, 2], [line.clone(), line], controls).unwrap();
            let top = net.point([0.5, 0.5]);
            let target = f.point([0.0, 0.0, -bend * (1.0 - left)]);
            for _ in 0..200 {
                let start = [0, 1].map(|_| dice.between(0.45, 0.55));
                let jet = |uv| Some(net.jet(uv, Knot::Starts));
                let limits = net.domain().map(Some);
                let found = climb(jet, target, start, limits, [false; 2], net.grain(target));
                let off = length(sub(found.unwrap().p, top));
                let told = 0.25 * net.grain(target) / left;
                assert!(off <= told.max(1e-13), "{left} left: {off:e} over {told:e}");
            }
        }
    }
}

/// Long, thin faces that close round an axis: a tube drawn out along a straight
/// line, up to a hundred thousand times as long as it is wide. Its far side is a
/// place where steps end too, no farther off than the tube is wide. A point on
/// the face, wherever that is, has no distance from it.
///
/// One was found in a public part: an ellipse of 22.5 by 5.75, 404 long, whose
/// parameter starts at 1.584. A search that went down once from each long box
/// gave the far side.
#[test]
fn a_long_thin_closed_face_is_never_answered_with_its_far_side() {
    let mut dice = Dice(15);
    let public = ([22.5, 5.75], 404.5, 1.584);
    let mut shapes = vec![public];
    for ratio in [1.0, 3.0, 50.0] {
        for long in [1.0, 1e3, 1e5] {
            shapes.push(([1.0, 1.0 / ratio], long, 0.0));
        }
    }
    for (half, long, from) in shapes {
        for (.., f) in frames() {
            for lean in [0.0, 0.4] {
                let strand = Conic::Ellipse(half).strand(&f, [from, from + TAU]).unwrap();
                let row = strand.net().controls().to_vec();
                // Drawn out along the frame's axis, or leaning from it.
                let way = f.vector([lean * long, 0.0, long]);
                let controls: Vec<[f64; 4]> = row
                    .iter()
                    .flat_map(|c| {
                        [-0.5, 0.5].map(|s| {
                            let w = c[3];
                            [0, 1, 2, 3].map(|x| if x < 3 { c[x] + s * w * way[x] } else { w })
                        })
                    })
                    .collect();
                let knots = strand.net().axis(0).knots().to_vec();
                let ends = vec![-0.5 * long, -0.5 * long, 0.5 * long, 0.5 * long];
                let degree = [strand.net().axis(0).degree(), 1];
                let net = Net::new(degree, [knots, ends], controls).unwrap();
                let [[a, b], [c, d]] = net.domain();
                for turn in 0..60 {
                    let uv = [dice.between(a, b), dice.between(c, d)];
                    let on = net.point(uv);
                    let off = [0.0, 1e-9, 1e-3, 0.3 * half[1]][turn % 4];
                    let target = add(on, dice.vector(off));
                    for seed in [None, Some([0.5 * (a + b), c])] {
                        let found = net.nearest(target, seed, [true, false], || true).unwrap();
                        assert!(found.short <= 0.0);
                        let own = length(sub(target, on));
                        assert!(
                            found.at.gap <= own + 1e-9 + 4.0 * net.grain(target),
                            "{half:?} by {long}, leaning {lean}, at {uv:?}: {} for {own}",
                            found.at.gap
                        );
                    }
                }
            }
        }
    }
}

/// Wherever steps end inside a surface, nothing is left that pulls them on: for
/// points nearer than the surface bends, as far and much farther, from starts
/// close by and across the whole face. Steps that once came no nearer have to
/// find back to full ones.
#[test]
fn steps_end_where_nothing_pulls_on() {
    let mut dice = Dice(16);
    let mut ended = 0;
    for turn in 0..60 {
        let wave = [0.05, 0.4, 1.5][turn % 3];
        let controls = (0..49)
            .map(|k| {
                let w = if turn.is_multiple_of(2) {
                    1.0
                } else {
                    dice.between(0.5, 2.0)
                };
                let (x, y) = ((k / 7) as f64, (k % 7) as f64);
                [w * (x + 0.4 * y), w * y, w * dice.between(-wave, wave), w]
            })
            .collect();
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0, 4.0, 4.0];
        let net = Net::new([3, 3], [knots.clone(), knots], controls).unwrap();
        for k in 0..200 {
            let [near, start] = [0, 1].map(|_| [0, 1].map(|_| dice.between(0.0, 4.0)));
            let target = add(net.point(near), dice.vector([0.1, 1.0, 5.0, 40.0][k % 4]));
            let stop = net.grain(target);
            let jet = |uv| Some(net.jet(uv, Knot::Starts));
            let limits = net.domain().map(Some);
            let found = climb(jet, target, start, limits, [false; 2], stop).unwrap();
            // At a border or a knot the surface may bend otherwise beside it.
            let inside = found.uv.iter().all(|t| (t - t.round()).abs() > 1e-9);
            if !inside {
                continue;
            }
            ended += 1;
            let at = net.jet(found.uv, Knot::Starts);
            let r = sub(target, at.p);
            for d in at.d {
                let pull = dot(r, d).abs() / length(d);
                assert!(
                    pull <= 64.0 * stop,
                    "{target:?} from {start:?}: a pull of {pull:e} is left at {:?}",
                    found.uv
                );
            }
        }
    }
    assert!(ended > 3000, "{ended}");
}

/// A circle turned about an axis that it crosses twice, or that it only touches,
/// with its start anywhere on it. Where it touches the surface is one point for a
/// way: 1.5 (1 + cos t) stays under half of 1e-7 for 2.6e-4 on either side.
#[test]
fn a_turned_circle_has_a_pole_wherever_it_meets_its_axis() {
    let axis = Frame {
        o: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let around = |t: f64| t.rem_euclid(TAU);
    let crossing = libm::acos(-0.021 / 2.79);
    for (major, minor, meets, wide) in [
        (1.5, 1.5, vec![PI], [2e-4, 4e-4]),
        (0.021, 2.79, vec![crossing, -crossing], [0.0, 1e-7]),
    ] {
        for from in [0.0, 0.7, PI, PI - 1e-5, crossing - 5e-4, crossing + 5e-4] {
            let (sin, cos) = libm::sincos(from);
            let frame = Frame {
                o: [major, 0.0, 0.0],
                x: [cos, 0.0, sin],
                y: [-sin, 0.0, cos],
                z: [0.0, -1.0, 0.0],
            };
            let circle = CurveForm::Conic(frame, Conic::Ellipse([minor, minor]));
            let [none, poles] = SurfaceForm::Revolved(circle, axis, None).poles(1e-7);
            assert!(none.is_empty());
            assert_eq!(poles.len(), meets.len(), "{major} from {from}: {poles:?}");
            for pole in poles {
                let near = |at: &f64| {
                    let off = around(pole.at + from - at);
                    off.min(TAU - off) < 1e-6
                };
                assert!(meets.iter().any(near), "{major} from {from}: {pole:?}");
                for side in [pole.at - pole.over[0], pole.over[1] - pole.at] {
                    let held = (wide[0]..=wide[1]).contains(&side);
                    assert!(held, "{major} from {from}: {pole:?}");
                }
            }
        }
    }
}

/// A closed profile that is its own mirror image across its axis draws every point twice,
/// once with each side out. One half of it has every point once, all with one side out, and
/// a nearest place is on that half. The square starts on its corner away from the axis, so
/// that one half of it goes over the joint of the spline.
#[test]
fn one_half_of_a_mirrored_profile_is_the_whole_surface() {
    let axis = Frame {
        o: [0.0; 3],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    let across = |o: V| Frame {
        o,
        x: [0.0, 0.0, 1.0],
        y: [1.0, 0.0, 0.0],
        z: [0.0, 1.0, 0.0],
    };
    let egg = |o: V| CurveForm::Conic(across(o), Conic::Ellipse([9.0, 4.0]));
    let corners = [[4.0, 0.0], [0.0, 9.0], [-4.0, 0.0], [0.0, -9.0], [4.0, 0.0]];
    let square = Strand::new(
        1,
        vec![0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 4.0],
        corners.map(|[x, z]| [x, 0.0, z, 1.0]).to_vec(),
    );
    let square = CurveForm::Spline(square.unwrap(), Some(4.0));
    for (curve, turn, halves) in [
        (egg([0.0; 3]), TAU, [[0.0, PI], [PI, TAU]]),
        (square, 4.0, [[1.0, 3.0], [3.0, 5.0]]),
    ] {
        let whole = SurfaceForm::Revolved(curve.clone(), axis, None);
        for half in halves {
            for at in [0.1, 0.5, 0.9] {
                let found = whole.half(1e-6, half[0] + at * (half[1] - half[0]) - turn);
                let found = found.unwrap();
                assert!(
                    (0..2).all(|i| (found[i] - half[i]).abs() < 1e-7),
                    "{found:?}"
                );
            }
            let own = SurfaceForm::Revolved(curve.clone(), axis, Some(half));
            assert_eq!(own.periods(), [Some(TAU), None]);
            assert_eq!(own.poles(1e-7)[1].len(), 2);
            let mut sides = [false; 2];
            let mut dice = Dice(7);
            for _ in 0..200 {
                let mut share = || (dice.next() >> 11) as f64 / (1u64 << 53) as f64;
                let place = [TAU * share(), turn * (0.01 + 0.98 * share())];
                let p = whole.point(place);
                let found = own.nearest(own.limited(), p, None, || true).unwrap().at;
                assert!(found.gap < 1e-9, "{place:?}: {found:?}");
                assert!((half[0]..=half[1]).contains(&found.uv[1]), "{found:?}");
                if let Some(normal) = own.normal(found.uv) {
                    sides[usize::from(dot(normal, [p[0], p[1], 0.0]) > 0.0)] = true;
                }
            }
            assert_ne!(sides[0], sides[1], "{half:?}");
        }
    }
    let aside = SurfaceForm::Revolved(egg([0.5, 0.0, 0.0]), axis, None);
    assert_eq!(aside.half(1e-6, 1.0), None);
    // Its two sides are no mirror images, and each still ends on the axis.
    let over = (0.125_f64).asin();
    for (at, ends) in [
        (1.0, [TAU - over, TAU + PI + over]),
        (-1.0, [PI + over, TAU - over]),
    ] {
        let side = aside.side(1e-6, at).unwrap();
        assert!(
            (0..2).all(|i| (side[i] - ends[i]).abs() < 1e-7),
            "{side:?} for {ends:?}"
        );
    }
}

/// Beside a pole the way round has next to no width, and one step along it is many
/// thousand turns. The place that steps lead to from there is on the turn of the start, and
/// as exact as from anywhere else: an angle of many turns has lost the digits.
#[test]
fn steps_from_beside_a_pole_stay_on_their_turn() {
    let axis = Frame {
        o: [31.7, -12.3, 8.9],
        x: [1.0, 0.0, 0.0],
        y: [0.0, 1.0, 0.0],
        z: [0.0, 0.0, 1.0],
    };
    // A dome of radius 12: a parabola turned about its own axis.
    let controls = [[0.0, 6.0], [6.0, 6.0], [12.0, 0.0]];
    let controls = controls.map(|[x, z]| [31.7 + x, -12.3, 8.9 + z, 1.0]);
    let knots = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
    let line = CurveForm::Spline(Strand::new(2, knots, controls.to_vec()).unwrap(), None);
    let dome = SurfaceForm::Revolved(line, axis, None);
    let mut found = 0;
    for power in 0..16 {
        for (round, up) in [(0.4, 0.3), (2.0, 0.7), (4.5, 0.9), (6.0, 0.05)] {
            let start = [1.3, 10.0_f64.powi(-power)];
            let target = dome.point([round, up]);
            let by = dome.nearest_by(start, target, || true).unwrap();
            if !by.settled || by.gap > 1e-6 {
                continue;
            }
            found += 1;
            assert!((by.uv[0] - start[0]).abs() <= PI + 1e-9, "{power} {by:?}");
            // Told on the first turn, as a loop is put on one sheet.
            let first = [by.uv[0] - (by.uv[0] / TAU).floor() * TAU, by.uv[1]];
            let off = length(sub(dome.point(first), target));
            assert!(
                off < 1e-12,
                "from 1e-{power} to {round}, {up}: off by {off:e}"
            );
        }
    }
    // From closest to the pole steps can end elsewhere, and say so. The search looks then.
    assert!(found >= 32, "{found} of 64");
}

/// A spline that slows to a stand at its start: its first two controls are a
/// billionth of a millimetre apart along y, and the curve then runs along x.
#[test]
fn the_tangent_of_a_spline_that_stands_still_is_the_way_it_goes() {
    let controls = [
        [0.0, 0.0, 0.0, 1.0],
        [0.0, 1e-9, 0.0, 1.0],
        [1.0, 0.0, 0.0, 1.0],
        [2.0, 0.0, 0.0, 1.0],
    ];
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let curve = CurveForm::Spline(Strand::new(3, knots, controls.to_vec()).unwrap(), None);
    // The derivative at the start is three times the first leg: along y.
    let [_, d, _] = curve.jet(0.0);
    assert!(d[0] == 0.0 && (d[1] - 3e-9).abs() < 1e-20);
    // A ten-thousandth of the range on, the curve has gone 3e-8 along x and
    // 3e-13 along y.
    let way = curve.tangent(0.0).unwrap();
    assert!(way[0] > 1.0 - 1e-9 && way[1].abs() < 2e-5, "{way:?}");
    // Where the curve moves, the tangent is the derivative at length one.
    let [_, d, _] = curve.jet(0.5);
    let way = curve.tangent(0.5).unwrap();
    assert!(length(sub(way, scaled(d, 1.0 / length(d)))) < 1e-15);
}

/// A surface whose slope stands still along a border without being a pole
/// there: the wave `(s, sin 6 s, v)` with `s = u * u`, as the cusp of an
/// offset surface is. The point (-0.5, 0, 0.3) is nearest the border `u = 0`,
/// half a millimetre off, and the wave has farther places where the distance
/// also turns. Steps that start at the border stay there.
#[test]
fn steps_from_a_border_where_the_slope_stands_still_do_not_end_farther_off() {
    let jet = |[u, v]: Uv| {
        let s = u * u;
        let (sine, cosine) = (6.0 * s).sin_cos();
        Some(Jet {
            p: [s, sine, v],
            d: [[2.0 * u, 12.0 * u * cosine, 0.0], [0.0, 0.0, 1.0]],
            dd: [
                [2.0, 12.0 * cosine - 144.0 * s * sine, 0.0],
                [0.0; 3],
                [0.0; 3],
            ],
        })
    };
    let target = [-0.5, 0.0, 0.3];
    let limits = [Some([0.0, 1.2]), Some([-1.0, 1.0])];
    let found = climb(jet, target, [0.0, 0.3], limits, [false; 2], 1e-12).unwrap();
    assert_eq!(found.uv, [0.0, 0.3]);
    assert!(
        (found.gap - 0.5).abs() < 1e-15 && found.settled,
        "{found:?}"
    );
    // From the middle of the wave the steps still come down to a place where
    // the distance turns, as before.
    let found = climb(jet, target, [0.6, 0.0], limits, [false; 2], 1e-12).unwrap();
    assert!(found.settled && found.gap < length(sub(target, jet([0.6, 0.0]).unwrap().p)));
}
