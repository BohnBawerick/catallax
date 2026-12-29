//! The two spline faces of a plate, each of several knot spans, do not meet,
//! and the planner of a pair of surfaces says so at once.
//!
//! A file's solid is checked for faces that cut each other when it is
//! opened. A plate drawn from one spline face has that face twice, a
//! thickness apart, and the pair must not cost the opening its allowance.

use catallax_intersect::{SurfacePair, intersect_surfaces};
use catallax_numbers::{Decider, Rational, Real, with_operation_budget};
use catallax_shapes::{BSplineSurface, GeomStore, Point3, RationalPatch, SplineSupport, Surface};

type Q = Rational;
fn r(text: &str) -> Q {
    Q::parse(text).unwrap()
}
fn q(n: usize) -> Q {
    Q::from_i64(n as i64)
}

/// What one operation may spend.
const ALLOWANCE: u64 = 20_000_000;

#[derive(Clone, Copy, Debug)]
enum Pose {
    Base,
    Far,
    Turned,
    Scaled,
}
const POSES: [Pose; 4] = [Pose::Base, Pose::Far, Pose::Turned, Pose::Scaled];

impl Pose {
    fn apply(self, [x, y, z]: [Q; 3]) -> [Q; 3] {
        match self {
            Pose::Base => [x, y, z],
            Pose::Far => [&x + &q(1000), &y - &q(2000), &z + &r("2/7")],
            Pose::Turned => [
                &(&r("3/5") * &x) + &(&r("4/5") * &z),
                y,
                &(&r("-4/5") * &x) + &(&r("3/5") * &z),
            ],
            Pose::Scaled => {
                let s = r("7/3");
                [&s * &x, &s * &y, &s * &z]
            }
        }
    }
}

/// A cubic sheet of `n` by `n` controls a unit apart at a level, `n - 3`
/// knot spans each way, moved `along` its first direction. One control may
/// lie lower by a depth: a dent, two thirds of that deep on the sheet.
fn sheet(
    n: usize,
    level: &Q,
    dent: Option<([usize; 2], &Q)>,
    along: &Q,
    pose: Pose,
    dec: &mut Decider,
) -> RationalPatch {
    let inner = n - 3;
    let mut knots = vec![q(0); 4];
    knots.extend((1..inner).map(q));
    knots.extend(vec![q(inner); 4]);
    let mut controls = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let low = match dent {
                Some((at, depth)) if at == [i, j] => depth.clone(),
                _ => q(0),
            };
            let [x, y, z] = pose.apply([&q(i) + along, q(j), level - &low]);
            controls.push(Point3::new(x.into(), y.into(), z.into()));
        }
    }
    let carrier = BSplineSurface::new(
        [3, 3],
        [knots.clone(), knots],
        [n, n],
        controls,
        vec![Real::one(); n * n],
        dec,
    )
    .unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

#[test]
fn the_two_faces_of_a_dented_plate_do_not_meet_and_cost_little_to_tell() {
    let dec = &mut Decider::default();
    let depth = r("3/2");
    for n in [8, 24] {
        for lift in ["5", "1/2"] {
            for pose in POSES {
                let name = format!("{n} controls, {lift} thick, {pose:?}");
                let dent = Some(([n / 2, n / 2], &depth));
                let faces = [
                    sheet(n, &q(10), dent, &q(0), pose, dec),
                    sheet(n, &(&q(10) + &r(lift)), dent, &q(0), pose, dec),
                ];
                for order in [[0, 1], [1, 0]] {
                    let (answer, work) = with_operation_budget(ALLOWANCE, || {
                        let mut geom = GeomStore::new();
                        let [a, b] = order.map(|i| {
                            let patch = SplineSupport::RationalPatch(faces[i].clone());
                            geom.add_surface(Surface::BSpline(patch))
                        });
                        intersect_surfaces(&mut geom, a, b, dec)
                    });
                    let answer = answer.unwrap_or_else(|error| panic!("{name}: {error:?}"));
                    assert_eq!(answer.value, SurfacePair::Disjoint, "{name}");
                    assert!(work.used < ALLOWANCE / 10, "{name}: {}", work.used);
                }
            }
        }
    }
}

/// A wall drawn from the first border of a sheet: the sheet's first row of
/// controls, and the same row lifted. Read in the other direction it is the
/// same wall.
fn wall(
    n: usize,
    level: &Q,
    lift: &Q,
    turned: bool,
    pose: Pose,
    dec: &mut Decider,
) -> RationalPatch {
    let inner = n - 3;
    let mut knots = vec![q(0); 4];
    knots.extend((1..inner).map(q));
    knots.extend(vec![q(inner); 4]);
    let mut controls = Vec::with_capacity(2 * n);
    for i in 0..n {
        let i = if turned { n - 1 - i } else { i };
        for up in [q(0), lift.clone()] {
            let [x, y, z] = pose.apply([q(i), q(0), level + &up]);
            controls.push(Point3::new(x.into(), y.into(), z.into()));
        }
    }
    let carrier = BSplineSurface::new(
        [3, 1],
        [knots, [0, 0, 1, 1].map(q).to_vec()],
        [n, 2],
        controls,
        vec![Real::one(); 2 * n],
        dec,
    )
    .unwrap();
    RationalPatch::new(carrier, dec).unwrap()
}

/// A wall and the face it is drawn from are written with one border curve.
/// They meet along it, which no search for shared curves certifies, and the
/// planner says so at once, in the search's own words, whichever way the
/// wall's border is read.
#[test]
fn a_wall_and_the_face_it_is_drawn_from_are_refused_at_once() {
    let dec = &mut Decider::default();
    let depth = r("3/2");
    for n in [8, 24] {
        for turned in [false, true] {
            for pose in POSES {
                let name = format!("{n} controls, turned {turned}, {pose:?}");
                let face = sheet(n, &q(10), Some(([n / 2, n / 2], &depth)), &q(0), pose, dec);
                let wall = wall(n, &q(10), &q(5), turned, pose, dec);
                for order in [[0, 1], [1, 0]] {
                    let (answer, work) = with_operation_budget(ALLOWANCE, || {
                        let mut geom = GeomStore::new();
                        let patches = [&face, &wall];
                        let [a, b] = order.map(|i| {
                            let patch = SplineSupport::RationalPatch(patches[i].clone());
                            geom.add_surface(Surface::BSpline(patch))
                        });
                        intersect_surfaces(&mut geom, a, b, dec)
                    });
                    let refusal = answer.expect_err(&name);
                    assert_eq!(
                        refusal.code, "intersect.spline-pair-boundary-overlap",
                        "{name}"
                    );
                    assert!(work.used < ALLOWANCE / 10, "{name}: {}", work.used);
                }
            }
        }
    }
}
