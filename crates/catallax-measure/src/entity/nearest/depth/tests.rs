//! The bounds of a depth on their own. No deep place is looked for here, so that
//! nothing hides a bound that is too small.

use super::*;
use catallax_boolean::{BoolOp, boolean};
use catallax_shapes::{Isometry, Pose, RVector3, Rotation};
use catallax_topology::{block, cone, cylinder, sphere, torus, transformed_body};

const LIMIT: f64 = 1e-6;

/// A turn as a quaternion, and a shift after it.
#[derive(Clone, Copy)]
struct Place([f64; 4], F3);

const HERE: Place = Place([1.0, 0.0, 0.0, 0.0], [0.0; 3]);

fn at(to: F3) -> Place {
    Place(HERE.0, to)
}

fn turned(axis: F3, angle: f64, to: F3) -> Place {
    let long = fdot(&axis, &axis).sqrt();
    let (sin, cos) = (angle / 2.0).sin_cos();
    let [x, y, z] = axis.map(|x| x / long * sin);
    Place([cos, x, y, z], to)
}

fn turn([w, x, y, z]: [f64; 4], p: &F3) -> F3 {
    let fcross = |a: &F3, b: &F3| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let v = [x, y, z];
    let once = fcross(&v, p).map(|x| 2.0 * x);
    let twice = fcross(&v, &once);
    std::array::from_fn(|k| p[k] + w * once[k] + twice[k])
}

impl Place {
    fn of(&self, p: &F3) -> F3 {
        let p = turn(self.0, p);
        std::array::from_fn(|k| p[k] + self.1[k])
    }
    fn back(&self, p: &F3) -> F3 {
        let [w, x, y, z] = self.0;
        turn([w, -x, -y, -z], &fminus(p, &self.1))
    }
    fn pose(&self) -> Pose {
        let exact = |x: f64| Rational::from_f64_exact(x).unwrap();
        let [w, x, y, z] = self.0.map(exact);
        let [a, b, c] = self.1.map(exact);
        let turn = Rotation::from_quaternion(w, x, y, z).unwrap();
        Pose::from_rational(turn, RVector3::new(a, b, c))
    }
}

/// Solids with a distance in closed form.
#[derive(Clone, Copy)]
enum Kind {
    Block(F3),
    Cylinder(f64, f64),
    /// Both radii and the height.
    Cone(f64, f64, f64),
    Ball(f64),
    Ring(f64, f64),
    /// A blade whose edge is the first axis, by half its angle and its length. Its
    /// far sides are left out of the distance.
    Blade(f64, f64),
}

impl Kind {
    fn build(self, model: &mut Model, place: &Place) -> BodyId {
        let q = |x: f64| Rational::from_f64_exact(x).unwrap();
        let pose = place.pose();
        match self {
            Self::Block(size) => block(model, size.map(q), &pose).unwrap(),
            Self::Cylinder(r, h) => cylinder(model, q(r), q(h), &pose).unwrap(),
            Self::Cone(r, s, h) => cone(model, q(r), q(s), q(h), &pose).unwrap(),
            Self::Ball(r) => sphere(model, q(r), &pose).unwrap(),
            Self::Ring(r, s) => torus(model, q(r), q(s), &pose).unwrap(),
            Self::Blade(half, long) => {
                let sides = [(-half, -40.0), (half, 0.0)].map(|(angle, y)| {
                    let way = turned([1.0, 0.0, 0.0], angle, [0.0; 3]);
                    let corner = way.of(&[-long / 2.0, y, -20.0]);
                    block(
                        model,
                        [long, 40.0, 40.0].map(q),
                        &Place(way.0, corner).pose(),
                    )
                    .unwrap()
                });
                let dec = &mut Decider::default();
                let both = boolean(model, sides[0], sides[1], BoolOp::Intersect, dec);
                transformed_body(
                    model,
                    both.unwrap().body,
                    &Isometry::from(&pose),
                    Clone::clone,
                )
            }
        }
    }

    /// The distance to the boundary, less than zero inside.
    fn off(self, p: &F3) -> f64 {
        let round = p[0].hypot(p[1]);
        let both = |a: f64, b: f64| a.max(0.0).hypot(b.max(0.0)) + a.max(b).min(0.0);
        match self {
            Self::Block(size) => {
                let q: F3 = std::array::from_fn(|k| (p[k] - size[k] / 2.0).abs() - size[k] / 2.0);
                let out = q.map(|x| x.max(0.0));
                fdot(&out, &out).sqrt() + q[0].max(q[1]).max(q[2]).min(0.0)
            }
            Self::Cylinder(r, h) => both(round - r, (p[2] - h / 2.0).abs() - h / 2.0),
            Self::Cone(r, s, h) => {
                let ends = [[0.0, 0.0], [r, 0.0], [s, h], [0.0, h]];
                let far = ends.windows(2).map(|ends| {
                    let [a, b] = [ends[0], ends[1]];
                    let way = [b[0] - a[0], b[1] - a[1]];
                    let from = [round - a[0], p[2] - a[1]];
                    let square = way[0] * way[0] + way[1] * way[1];
                    let t = if square > 0.0 {
                        ((from[0] * way[0] + from[1] * way[1]) / square).clamp(0.0, 1.0)
                    } else {
                        0.0
                    };
                    (from[0] - t * way[0]).hypot(from[1] - t * way[1])
                });
                let far = far.fold(f64::INFINITY, f64::min);
                let inside = p[2] > 0.0 && p[2] < h && (round - r) * h < (s - r) * p[2];
                if inside { -far } else { far }
            }
            Self::Ball(r) => fdot(p, p).sqrt() - r,
            Self::Ring(r, s) => (round - r).hypot(p[2]) - s,
            Self::Blade(half, long) => {
                let (sin, cos) = half.sin_cos();
                let y = p[1].abs();
                let along = (y * sin + p[2] * cos).max(0.0);
                let far = (y - along * sin).hypot(p[2] - along * cos);
                let side = if y * cos < p[2] * sin { -far } else { far };
                both(side, p[0].abs() - long / 2.0)
            }
        }
    }

    /// A place of the boundary for two shares, each side and edge in its turn.
    fn on(self, pick: usize, [s, t]: [f64; 2]) -> F3 {
        let angle = s * std::f64::consts::TAU;
        let ring = |r: f64, z: f64| [r * angle.cos(), r * angle.sin(), z];
        match self {
            Self::Block(size) => {
                let k = pick % 3;
                let mut at = [s, t, s];
                at[k] = (pick / 3 % 2) as f64;
                if pick.is_multiple_of(5) {
                    at[(k + 1) % 3] = (pick / 6 % 2) as f64;
                }
                std::array::from_fn(|k| at[k] * size[k])
            }
            Self::Cylinder(r, h) => match pick % 6 {
                0 => ring(r * t, 0.0),
                1 => ring(r * t, h),
                2 => ring(r, 0.0),
                3 => ring(r, h),
                _ => ring(r, h * t),
            },
            Self::Cone(r, q, h) => match pick % 7 {
                0 => ring(r * t, 0.0),
                1 => ring(q * t, h),
                2 => ring(r, 0.0),
                3 => ring(q, h),
                _ => ring(r + (q - r) * t, h * t),
            },
            Self::Ball(r) => {
                let z = 2.0 * t - 1.0;
                ring(r * (1.0 - z * z).sqrt(), r * z)
            }
            Self::Ring(r, q) => {
                let (sin, cos) = (t * std::f64::consts::TAU).sin_cos();
                ring(r + q * cos, q * sin)
            }
            Self::Blade(half, long) => {
                let side = if pick.is_multiple_of(2) { 1.0 } else { -1.0 };
                let far = if pick.is_multiple_of(3) {
                    0.0
                } else {
                    12.0 * t
                };
                [long * (s - 0.5), side * far * half.sin(), far * half.cos()]
            }
        }
    }
}

/// A solid, less another one if there is a second.
struct Solid {
    body: BodyId,
    first: (Kind, Place),
    less: Option<(Kind, Place)>,
    place: Place,
}

impl Solid {
    fn new(
        model: &mut Model,
        first: (Kind, Place),
        less: Option<(Kind, Place)>,
        place: Place,
    ) -> Self {
        let mut body = first.0.build(model, &first.1);
        if let Some((kind, at)) = &less {
            let tool = kind.build(model, at);
            let dec = &mut Decider::default();
            let left = boolean(model, body, tool, BoolOp::Subtract, dec);
            body = left.unwrap().body;
        }
        let body = transformed_body(model, body, &Isometry::from(&place.pose()), Clone::clone);
        Self {
            body,
            first,
            less,
            place,
        }
    }

    /// The distance to the boundary, less than zero inside. A place inside may be
    /// farther from it than this, and never nearer.
    fn off(&self, p: &F3) -> f64 {
        let p = self.place.back(p);
        let part = |(kind, at): &(Kind, Place)| kind.off(&at.back(&p));
        let less = self.less.as_ref().map_or(f64::NEG_INFINITY, |b| -part(b));
        part(&self.first).max(less)
    }

    /// The greatest depth of some places of this boundary in the other solid.
    fn depth_in(&self, other: &Self, next: &mut impl FnMut(f64, f64) -> f64) -> f64 {
        let mut deepest = 0.0_f64;
        for (kind, at) in std::iter::once(&self.first).chain(&self.less) {
            for pick in 0..1500 {
                let shares = [0, 1].map(|_| match next(0.0, 8.0) as usize {
                    0 => 0.0,
                    1 => 1.0,
                    2 => 0.5,
                    3 => 0.25,
                    _ => next(0.0, 1.0),
                });
                let p = self.place.of(&at.of(&kind.on(pick, shares)));
                if self.off(&p).abs() < 1e-12 {
                    deepest = deepest.max(-other.off(&p));
                }
            }
        }
        deepest
    }
}

/// Numbers that look random and are the same every time.
fn numbers(mut state: u64) -> impl FnMut(f64, f64) -> f64 {
    move |lo, hi| {
        state = state
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        lo + (hi - lo) * (state >> 33) as f64 / (1_u64 << 31) as f64
    }
}

/// The depth that the bounds prove, with every face this much off.
fn proved(model: &Model, bodies: [BodyId; 2], off: f64, looks: usize) -> Option<f64> {
    let dec = &mut Decider::default();
    let scratch = RefCell::new(None);
    let sides = bodies.map(|body| {
        let sets = (model.edges_of_body(body), model.faces_of_body(body));
        Side::new(model, &scratch, (&sets.0, &sets.1), dec).unwrap()
    });
    let loose = sides.each_ref().map(|side| vec![off; side.things.len()]);
    let mut deep = Deep::new(&sides, bodies, LIMIT, loose);
    deep.looks = looks;
    match deep.proved(SUNK, dec).unwrap() {
        Depth::Within(depth) => Some(depth),
        _ => None,
    }
}

const PLATE: (Kind, Place) = (
    Kind::Block([40.0, 40.0, 10.0]),
    Place(HERE.0, [-20.0, -20.0, -10.0]),
);

/// Parts that fit but for a small shift and turn, against the depth of places in
/// closed form. What is proved is never less than what is found.
#[test]
fn no_place_is_deeper_than_what_is_proved() {
    const X: F3 = [1.0, 0.0, 0.0];
    let right = std::f64::consts::FRAC_PI_2;
    let blade = (Kind::Blade(0.09, 40.0), at([0.0, 0.0, -5.0]));
    let cone = (Kind::Cone(2.0, 5.0, 10.0), at([0.0, 0.0, -10.0]));
    let sharp = |wide: f64| (Kind::Cone(wide, 0.0, 6.0), turned(X, 2.0 * right, HERE.1));
    let step = (Kind::Block([30.0, 50.0, 8.0]), at([0.0, -25.0, -5.0]));
    let bore = (Kind::Cylinder(5.0, 20.0), at([0.0, 0.0, -15.0]));
    let ball = (Kind::Ball(5.0), HERE);
    let cube = Kind::Block([8.0; 3]);
    // What the plate lacks, and what comes to it.
    let fits = [
        (
            "a cube",
            None,
            (cube, turned([0.0, 0.0, 1.0], 0.4, [0.0; 3])),
        ),
        (
            "a cube on its edge",
            None,
            (cube, turned(X, right / 2.0, [0.0; 3])),
        ),
        (
            "a rod",
            None,
            (Kind::Cylinder(5.0, 12.0), turned(X, right, [0.0, 0.0, 5.0])),
        ),
        ("a post", None, (Kind::Cylinder(5.0, 12.0), HERE)),
        // Its rim is lowest within an edge.
        (
            "a leaning post",
            None,
            (
                Kind::Cylinder(5.0, 12.0),
                turned(X, 0.3, [0.0, 0.0, 5.0 * 0.3_f64.sin()]),
            ),
        ),
        ("a ball", None, (Kind::Ball(5.0), at([0.0, 0.0, 5.0]))),
        ("a ring", None, (Kind::Ring(5.0, 2.0), at([0.0, 0.0, 2.0]))),
        (
            "a tip",
            None,
            (
                Kind::Cone(3.0, 0.0, 6.0),
                turned(X, 2.0 * right, [0.0, 0.0, 6.0]),
            ),
        ),
        ("a pin", Some(bore), bore),
        (
            "a cube in a corner",
            Some(step),
            (cube, at([0.0, -4.0, -5.0])),
        ),
        ("a ball in its cup", Some(ball), ball),
        ("a cone in its hole", Some(cone), cone),
        ("a blade in its groove", Some(blade), blade),
        // Sharp parts are deep where the other solid is not.
        ("a blade on edge", None, (Kind::Blade(0.09, 20.0), HERE)),
        (
            "a blade in a wide groove",
            Some(blade),
            (Kind::Blade(0.05, 20.0), blade.1),
        ),
        ("a tip in a wide hole", Some(sharp(0.6)), sharp(0.3)),
    ];
    let mut next = numbers(20_261_228);
    let mut wrong = Vec::new();
    let mut count: BTreeMap<&str, [usize; 3]> = BTreeMap::new();
    let pairs = std::env::var("FIT_PAIRS").map_or(6 * fits.len(), |n| n.parse().unwrap());
    for case in 0..pairs {
        let (name, less, (kind, seat)) = &fits[case % fits.len()];
        let mut some = |size: f64| -> F3 { std::array::from_fn(|_| next(-size, size)) };
        let whole = match case / fits.len() % 2 {
            0 => HERE,
            _ => turned(some(1.0), 1.3, some(3.0)),
        };
        let size = [4e-7, 1.2e-6, 3e-6, 6e-6][case / fits.len() / 2 % 4];
        let (by, axis) = (some(size), some(1.0));
        let little = turned(axis, size / 20.0, by);
        let mut model = Model::new();
        let host = Solid::new(&mut model, PLATE, *less, whole);
        // The small motion comes first, and the whole one after it.
        let moved = {
            let ([a, b, c, d], [e, f, g, h]) = (whole.0, little.0);
            Place(
                [
                    a * e - b * f - c * g - d * h,
                    a * f + b * e + c * h - d * g,
                    a * g - b * h + c * e + d * f,
                    a * h + b * g - c * f + d * e,
                ],
                whole.of(&little.1),
            )
        };
        let guest = Solid::new(&mut model, (*kind, *seat), None, moved);
        let deepest = host
            .depth_in(&guest, &mut next)
            .max(guest.depth_in(&host, &mut next));
        let found = proved(&model, [host.body, guest.body], 0.0, 3_000);
        let slot = count.entry(name).or_default();
        slot[usize::from(deepest > LIMIT)] += 1;
        if let Some(depth) = found {
            slot[2] += 1;
            if deepest > depth + 1e-9 {
                wrong.push(format!(
                    "{name}, case {case}: {deepest:.3e} deep, proved {depth:.3e}"
                ));
            }
        }
    }
    println!("shallow, deep and proved: {count:?}");
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
    let proofs: usize = count.values().map(|slot| slot[2]).sum();
    let shallow: usize = count.values().map(|slot| slot[0]).sum();
    assert!(
        proofs * 10 > shallow * 7,
        "{proofs} proofs for {shallow} shallow pairs"
    );
}

/// A solid that is all in the other one, or fills the same room, has no part of
/// its boundary at a small depth to show it.
#[test]
fn what_is_inside_is_not_beside() {
    let mut model = Model::new();
    let mut solid = |kind: Kind, to: F3| Solid::new(&mut model, (kind, at(to)), None, HERE).body;
    let plate = solid(PLATE.0, PLATE.1.1);
    let same = solid(PLATE.0, PLATE.1.1);
    let inside = [
        ("the same block again", same),
        (
            "a cube on the floor",
            solid(Kind::Block([4.0; 3]), [0.0, 0.0, -10.0]),
        ),
        (
            "a cube under the top",
            solid(Kind::Block([4.0; 3]), [1.0, 2.0, -4.0]),
        ),
        (
            "a ball under the top",
            solid(Kind::Ball(2.0), [1.0, 2.0, -2.0]),
        ),
        ("a ball amid", solid(Kind::Ball(2.0), [1.0, 2.0, -5.0])),
        (
            "a post through",
            solid(Kind::Cylinder(3.0, 10.0), [0.0, 0.0, -10.0]),
        ),
        (
            "a ring on the floor",
            solid(Kind::Ring(5.0, 2.0), [0.0, 0.0, -8.0]),
        ),
    ];
    for (name, body) in inside {
        for bodies in [[plate, body], [body, plate]] {
            assert_eq!(proved(&model, bodies, 0.0, 3_000), None, "{name}");
        }
    }
}

/// Cubes on the black squares of a board, joined by necks as thin as rounding or a
/// few times the length. Two sets of them that have a cube in common share it,
/// whatever else hangs on it, and no bound calls that a touch. Two sets without one
/// only touch, by their edges.
#[test]
fn a_neck_does_not_hide_what_is_shared() {
    // The middle and the four corners, as bits of a set.
    const SQUARES: [[f64; 2]; 5] = [[0.0; 2], [1.0; 2], [-1.0; 2], [1.0, -1.0], [-1.0, 1.0]];
    let pairs = [
        (0b00011, 0b00001),
        (0b00011, 0b00101),
        (0b01011, 0b00010),
        (0b00001, 0b11110),
        (0b00011, 0b01100),
    ];
    let mut wrong = Vec::new();
    for lap in [2.0_f64.powi(-49), 5e-7, 1.5e-6] {
        let mut model = Model::new();
        let mut board = |set: usize, down: f64| {
            let squares = (0..5).filter(|k| set >> k & 1 == 1).map(|k| SQUARES[k]);
            let cubes = squares.map(|at| {
                let at = [at[0] * (10.0 - lap), at[1] * (10.0 - lap), down];
                Kind::Block([10.0; 3]).build(&mut model, &self::at(at))
            });
            let cubes: Vec<BodyId> = cubes.collect();
            let join = |a, b| {
                let dec = &mut Decider::default();
                boolean(&mut model, a, b, BoolOp::Unite, dec).unwrap().body
            };
            cubes.into_iter().reduce(join).unwrap()
        };
        // One on the other they touch by whole faces, whatever they have in common.
        let boards = pairs
            .map(|(first, second)| [board(first, 0.0), board(second, 0.0), board(second, 10.0)]);
        for ((first, second), [a, b, above]) in pairs.into_iter().zip(boards) {
            for bodies in [[a, b], [b, a], [a, above], [above, a]] {
                let found = proved(&model, bodies, 0.0, 3_000);
                let shares = first & second != 0 && !bodies.contains(&above);
                if shares && found.is_some() || !shares && lap < 1e-6 && found.is_none() {
                    wrong.push(format!(
                        "{first:05b} and {second:05b}, a neck of {lap:.1e}: {found:?}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// Faces that may be off by a length of their own touch at that much more depth.
#[test]
fn bounds_of_faces_widen_the_limit() {
    let mut model = Model::new();
    let plate = Solid::new(&mut model, PLATE, None, HERE).body;
    for (deep, off, fits) in [
        (1.5e-6, 0.0, false),
        (1.5e-6, 4e-7, true),
        (2.5e-6, 4e-7, false),
    ] {
        let cube = (Kind::Block([8.0; 3]), at([0.0, 0.0, -deep]));
        let cube = Solid::new(&mut model, cube, None, HERE).body;
        let found = proved(&model, [plate, cube], off, 3_000);
        assert_eq!(found.is_some(), fits, "{deep} deep with {off}");
    }
}
