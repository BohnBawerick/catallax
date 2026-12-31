//! Solids put together by hand, against their formulas.

use super::skins::{Bent, NetSkin};
use super::*;
use catallax_shapes::binary64::{Conic, Frame, Net, Round, Tube};
use std::f64::consts::{PI, TAU};
use std::sync::Arc;

const UP: V = [0.0, 0.0, 1.0];
const EAST: V = [1.0, 0.0, 0.0];

/// A frame about an axis, moved by a shift that no answer may depend on.
fn frame(at: V, z: V, x: V, shift: V) -> Frame {
    let y = catallax_shapes::binary64::vector::cross(z, x);
    Frame {
        o: add(at, shift),
        x,
        y,
        z,
    }
}

fn circle(frame: Frame, radius: f64, tolerance: f64) -> Edge<'static> {
    Edge {
        path: Box::new(Bent(frame, Conic::Ellipse([radius; 2]))),
        range: [0.0, TAU],
        breaks: vec![PI],
        tolerance,
    }
}

/// A round surface that is only read in its first turn, as a spline surface has to be:
/// past its ends that has other points.
struct Once {
    skin: RoundSkin,
    ways: [Way; 2],
}

impl Once {
    fn new(frame: Frame, round: Round) -> Self {
        let skin = RoundSkin { frame, round };
        let ways = skin.ways();
        Self { skin, ways }
    }
    /// The turn of a parameter that closes.
    fn turn(&self, i: usize) -> Option<[f64; 2]> {
        self.ways[i].limits.filter(|_| self.ways[i].closes)
    }
}

impl Carrier for Once {
    fn ways(&self) -> [Way; 2] {
        self.ways.clone()
    }
    fn jet(&self, uv: Uv) -> Jet {
        for (i, x) in uv.iter().enumerate() {
            if let Some([low, high]) = self.turn(i) {
                assert!((low - 1e-6..=high + 1e-6).contains(x), "read at {uv:?}");
            }
        }
        self.skin.jet(uv)
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        let uv = self.skin.foot(p, near);
        std::array::from_fn(|i| match self.turn(i) {
            Some([low, high]) => low + (uv[i] - low).rem_euclid(high - low),
            None => uv[i],
        })
    }
}

/// A face whose loops are single edges.
fn face(frame: Frame, round: Round, same: bool, rims: &[(usize, bool)]) -> Face<'static> {
    Face {
        surface: Box::new(Once::new(frame, round)),
        same,
        loops_tell: false,
        loops: rims
            .iter()
            .map(|(edge, forward)| {
                vec![Use {
                    edge: *edge,
                    forward: *forward,
                }]
            })
            .collect(),
        tolerance: 0.0,
    }
}

fn weighed(edges: Vec<Edge<'static>>, faces: Vec<Face<'static>>) -> Result<Weight, Refusal> {
    weigh(&Boundary { edges, faces }, WITHIN, &mut Decider::default())
}

/// The number is right within the error it states, and that is no more than `most`.
fn holds(what: &str, found: Measured, expected: f64, most: f64) {
    assert!(
        (found.value - expected).abs() <= found.error && found.error <= most,
        "{what}: {found:?} is not {expected} within {most}"
    );
}

#[test]
fn balls_rings_and_cones_weigh_what_their_formulas_say() {
    for shift in [[0.0; 3], [300.0, -50.0, 70.0]] {
        let at = |p: V, z: V, x: V| frame(p, z, x, shift);
        let home = || at([0.0; 3], UP, EAST);
        let r = 2.0_f64;
        let ball = 4.0 / 3.0 * PI * r.powi(3);
        let whole = weighed(vec![], vec![face(home(), Round::Sphere(r), true, &[])]).unwrap();
        holds("ball", whole.volume, ball, 1e-8);
        holds("ball's area", whole.area, 4.0 * PI * r * r, 1e-8);
        for i in 0..3 {
            holds("ball's centre", whole.centroid[i], shift[i], 1e-8);
            holds(
                "ball's inertia",
                whole.inertia[i][i],
                0.4 * ball * r * r,
                1e-7,
            );
        }

        // Half a ball, cut through both poles of its parameters.
        let south = [0.0, -1.0, 0.0];
        let cut = at([0.0; 3], south, EAST);
        let half = weighed(
            vec![circle(cut, r, 0.0)],
            vec![
                face(cut, Round::Plane, true, &[(0, true)]),
                face(home(), Round::Sphere(r), true, &[(0, false)]),
            ],
        )
        .unwrap();
        holds("half a ball", half.volume, 0.5 * ball, 1e-7);
        holds("its centre", half.centroid[1], shift[1] + 0.375 * r, 1e-7);
        holds("its round face", half.faces[1].area, TAU * r * r, 1e-7);

        // Most of a ball: its face is what the rim leaves of the whole.
        let a = 1.5;
        let flat = at([a, 0.0, 0.0], EAST, [0.0, 1.0, 0.0]);
        let most = weighed(
            vec![circle(flat, (r * r - a * a).sqrt(), 0.0)],
            vec![
                face(flat, Round::Plane, true, &[(0, true)]),
                face(home(), Round::Sphere(r), true, &[(0, false)]),
            ],
        )
        .unwrap();
        let expected = PI * (2.0 / 3.0 * r.powi(3) + r * r * a - a.powi(3) / 3.0);
        holds("most of a ball", most.volume, expected, 1e-7);

        // The outer and the inner half of a ring, each closed by a cylinder. The
        // inner one runs over the place where the angle of the tube starts again.
        let (major, minor) = (5.0, 1.5);
        let ring = Round::Torus {
            major,
            minor,
            tube: Tube::Outer,
        };
        for outer in [true, false] {
            let rims = [-minor, minor].map(|z| circle(at([0.0, 0.0, z], UP, EAST), major, 0.0));
            let own = weighed(
                rims.into(),
                vec![
                    face(home(), ring, true, &[(0, outer), (1, !outer)]),
                    face(
                        home(),
                        Round::Cylinder(major),
                        !outer,
                        &[(0, !outer), (1, outer)],
                    ),
                ],
            )
            .unwrap();
            let middle = 4.0 * minor / (3.0 * PI) * if outer { 1.0 } else { -1.0 };
            let expected = 0.5 * PI * minor * minor * TAU * (major + middle);
            holds("half a ring", own.volume, expected, 1e-6);
        }

        let (h, rim) = (4.0_f64, 2.0_f64);
        let lid = at([0.0, 0.0, h], UP, EAST);
        let cone = weighed(
            vec![circle(lid, rim, 0.0)],
            vec![
                face(lid, Round::Plane, true, &[(0, true)]),
                face(
                    home(),
                    Round::Cone { r: 0.0, slope: 0.5 },
                    true,
                    &[(0, false)],
                ),
            ],
        )
        .unwrap();
        holds("cone", cone.volume, PI * rim * rim * h / 3.0, 1e-7);
        holds(
            "its side",
            cone.faces[1].area,
            PI * rim * rim.hypot(h),
            1e-7,
        );
        holds("its centre", cone.centroid[2], shift[2] + 0.75 * h, 1e-7);
    }
}

/// A cylinder whose rims are `off` wider than its side.
fn loose(off: f64, shift: V, turned: bool) -> Result<Weight, Refusal> {
    let (r, h) = (3.0, 4.0);
    let at = |z: f64| frame([0.0, 0.0, z], UP, EAST, shift);
    weighed(
        [0.0, h].map(|z| circle(at(z), r + off, off)).into(),
        vec![
            face(at(0.0), Round::Plane, turned, &[(0, false)]),
            face(at(h), Round::Plane, true, &[(1, true)]),
            face(at(0.0), Round::Cylinder(r), true, &[(0, true), (1, false)]),
        ],
    )
}

#[test]
fn an_edge_off_its_faces_is_stated_and_the_place_changes_nothing() {
    let off = 1e-3;
    let near = loose(off, [0.0; 3], false).unwrap();
    let far = loose(off, [900.0, -400.0, 2000.0], false).unwrap();
    assert!(
        (near.volume.value - far.volume.value).abs() < 1e-7,
        "{near:?} {far:?}"
    );
    let (narrow, wide) = (PI * 9.0 * 4.0, PI * (3.0 + off).powi(2) * 4.0);
    assert!(near.volume.value >= narrow - 1e-9 && near.volume.value <= wide);
    // The error holds every solid between the two, and is about the area by the gap.
    assert!(near.volume.value + near.volume.error >= wide);
    assert!(near.volume.value - near.volume.error <= narrow);
    assert!(near.volume.error < 1.1 * near.area.value * off);
    // The area of a bent face changes all over it, and not only along its rims.
    let side = near.faces[2].area;
    let wider = TAU * (3.0 + off) * 4.0;
    assert!(side.value + side.error >= wider && side.error < 3.0 * TAU * 4.0 * off);
}

#[test]
fn a_face_that_goes_round_its_surface_twice_too_often_has_no_weight() {
    // The seam of a ball, there and back, is the boundary of the whole ball.
    let r = 2.0;
    let seam = || Edge {
        range: [-0.5 * PI, 0.5 * PI],
        breaks: Vec::new(),
        ..circle(frame([0.0; 3], [0.0, -1.0, 0.0], EAST, [0.0; 3]), r, 0.0)
    };
    let ball = |times: usize| {
        let mut own = face(
            frame([0.0; 3], UP, EAST, [0.0; 3]),
            Round::Sphere(r),
            true,
            &[],
        );
        let way = |forward| Use { edge: 0, forward };
        own.loops = vec![vec![way(true), way(false)]; times];
        weighed(vec![seam()], vec![own])
    };
    let whole = ball(1).unwrap();
    holds("ball", whole.volume, 4.0 / 3.0 * PI * r.powi(3), 1e-7);
    assert_eq!(ball(3).unwrap_err().code, "measure.open-boundary");
}

#[test]
fn a_solid_that_does_not_close_has_no_weight() {
    let code = |found: Result<Weight, Refusal>| found.unwrap_err().code;
    assert!(loose(0.0, [0.0; 3], false).is_ok());
    // One lid looks into the solid.
    assert_eq!(code(loose(0.0, [0.0; 3], true)), "measure.open-boundary");
    // One lid is missing.
    let at = |z: f64| frame([0.0, 0.0, z], UP, EAST, [0.0; 3]);
    let cup = weighed(
        [0.0, 4.0].map(|z| circle(at(z), 3.0, 0.0)).into(),
        vec![
            face(at(4.0), Round::Plane, true, &[(1, true)]),
            face(
                at(0.0),
                Round::Cylinder(3.0),
                true,
                &[(0, true), (1, false)],
            ),
        ],
    );
    assert_eq!(code(cup), "measure.open-boundary");
    // A hollow without a solid round it.
    let hollow = weighed(vec![], vec![face(at(0.0), Round::Sphere(2.0), false, &[])]);
    assert_eq!(code(hollow), "measure.no-volume");
}

/// A curve from its formula.
struct By<F>(F);

impl<F: Fn(f64) -> [V; 2]> Path for By<F> {
    fn at(&self, t: f64) -> [V; 2] {
        (self.0)(t)
    }
}

fn by(range: [f64; 2], breaks: &[f64], path: impl Fn(f64) -> [V; 2] + 'static) -> Edge<'static> {
    Edge {
        path: Box::new(By(path)),
        range,
        breaks: breaks.to_vec(),
        tolerance: 0.0,
    }
}

fn bounded(frame: Frame, round: Round, row: &[(usize, bool)]) -> Face<'static> {
    let mut face = face(frame, round, true, &[]);
    let used = |(edge, forward): &(usize, bool)| Use {
        edge: *edge,
        forward: *forward,
    };
    face.loops = vec![row.iter().map(used).collect()];
    face
}

/// A slice about the z axis between two half planes: what its rim, a curve of the plane at
/// an angle, sweeps. The frame is that of the round face, which may be off. `lid` is a flat
/// end at a height with the radius there.
fn slice(
    [angle, tolerance]: [f64; 2],
    round: (Frame, Round),
    rim: impl Fn(f64) -> [[f64; 2]; 2] + Copy + 'static,
    range: [f64; 2],
    axis: Option<[f64; 2]>,
    lid: Option<[f64; 2]>,
) -> Result<Weight, Refusal> {
    let rims = [0.0, angle].map(|a: f64| {
        let middle = 0.5 * (range[0] + range[1]);
        by(range, &[middle], move |t| {
            rim(t).map(|[x, z]| [x * a.cos(), x * a.sin(), z])
        })
    });
    let mut edges = Vec::from(rims);
    // Without a lid the rim runs down, and with one it runs up from the tip.
    let down = lid.is_none();
    let mut row = vec![(0, down), (1, !down)];
    let mut flats = [vec![(0, !down)], vec![(1, down)]];
    if let Some([z, r]) = lid {
        for a in [0.0, angle] {
            let out = [a.cos(), a.sin(), 0.0];
            edges.push(by([0.0, r], &[], move |t| {
                [add([0.0, 0.0, z], scaled(out, t)), out]
            }));
        }
        edges.push(by([0.0, angle], &[0.5 * angle], move |t| {
            let (s, c) = t.sin_cos();
            [[r * c, r * s, z], [-r * s, r * c, 0.0]]
        }));
        row.push((4, false));
        flats[0].push((2, false));
    }
    if let Some(ends) = axis {
        flats[0].push((edges.len(), false));
        flats[1].push((edges.len(), true));
        edges.push(by(ends, &[], |t| [[0.0, 0.0, t], UP]));
    }
    if lid.is_some() {
        flats[1].push((3, true));
    }
    for edge in &mut edges {
        edge.tolerance = tolerance;
    }
    let mut faces = vec![bounded(round.0, round.1, &row)];
    for (row, (a, side)) in flats.iter().zip([(0.0, -1.0), (angle, 1.0)]) {
        let turned: f64 = a + side * 0.5 * PI;
        let normal = [turned.cos(), turned.sin(), 0.0];
        faces.push(bounded(
            frame([0.0; 3], normal, UP, [0.0; 3]),
            Round::Plane,
            row,
        ));
    }
    if let Some([z, _]) = lid {
        let end = frame([0.0, 0.0, z], UP, EAST, [0.0; 3]);
        faces.push(bounded(
            end,
            Round::Plane,
            &[(2, true), (4, true), (3, false)],
        ));
    }
    weighed(edges, faces)
}

/// An edge that misses a pole by a rounding goes half round it, and one that misses it by a
/// tolerance ends beside it.
#[test]
fn an_edge_beside_a_pole_weighs_what_one_through_it_does() {
    const R: f64 = 10.0;
    let arc = |t: f64| [[R * t.sin(), R * t.cos()], [R * t.cos(), -R * t.sin()]];
    let ring = Round::Torus {
        major: 3.0,
        minor: 3.0,
        tube: Tube::Outer,
    };
    let round = |t: f64| {
        let (s, c) = t.sin_cos();
        [[3.0 - 3.0 * c, 3.0 * s], [3.0 * s, 3.0 * c]]
    };
    for miss in [
        0.0, 1e-12, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1,
    ] {
        for (angle, about) in [
            (4.4, 0.0_f64),
            (4.4, 1.0),
            (0.3, 2.0),
            (PI, 0.5),
            (6.0, 4.0),
        ] {
            let way = [about.cos(), about.sin(), 0.0];
            let named = |what: &str| format!("a slice of {angle} of a {what}, {miss:e} beside it");
            // The axis of the ball leans. Its surface is the same, so nothing is off but
            // the sums, and those by what is asked for against the size of the ball.
            let (s, c) = (miss / R).sin_cos();
            let z = [s * way[0], s * way[1], c];
            let x = [c * way[0], c * way[1], -s];
            let ball = (frame([0.0; 3], z, x, [0.0; 3]), Round::Sphere(R));
            let found = slice([angle, 0.0], ball, arc, [0.0, PI], Some([-R, R]), None).unwrap();
            holds(
                &named("ball"),
                found.volume,
                2.0 / 3.0 * R.powi(3) * angle,
                WITHIN * (R * 12.0_f64.sqrt()).powi(3),
            );
            // A cone and a ring that touches its axis are moved, by no more than a tolerance.
            if miss > 1e-3 {
                continue;
            }
            let (moved, loose) = (frame(scaled(way, miss), UP, EAST, [0.0; 3]), 2.0 * miss);
            let cone = (moved, Round::Cone { r: 0.0, slope: 0.5 });
            let rim = |t: f64| [[0.5 * t, t], [0.5, 1.0]];
            let (axis, lid) = (Some([0.0, 8.0]), Some([8.0, 4.0]));
            let found = slice([angle, loose], cone, rim, [0.0, 8.0], axis, lid).unwrap();
            let volume = angle * 64.0 / 3.0;
            holds(&named("cone"), found.volume, volume, 1e-9 + 400.0 * miss);
            let found =
                slice([angle, loose], (moved, ring), round, [0.0, TAU], None, None).unwrap();
            let volume = 27.0 * PI * angle;
            holds(&named("ring"), found.volume, volume, 1e-7 + 2000.0 * miss);
        }
    }
}

/// A corner of a ball lies beside its pole, so that both its edges pass near the pole and
/// the corner itself may not. The face is no more than its whole ball and no less than
/// nothing, whichever way round the pole its edges seem to go.
#[test]
fn a_corner_beside_a_pole_weighs_what_its_formula_says() {
    use catallax_shapes::binary64::vector::{cross, unit};
    const R: f64 = 2.0;
    // A large ball beside it makes a pole as near as this count as reached.
    const LARGE: f64 = 20.0;
    let o = [0.0; 3];
    let whole = |r: f64| 4.0 / 3.0 * PI * r.powi(3);
    for corner in [0.5 * PI, 0.055, 0.005] {
        // From the corner at the top down to the middle, in two planes at this angle.
        let sides: [V; 2] = [0.0_f64, corner].map(|a| [a.cos(), a.sin(), 0.0]);
        let p = [UP, sides[0], sides[1]];
        for (miss, about, rest) in (0..240).map(|k| {
            let miss = [1e-6, 7e-6, 1e-5, 2e-5, 1e-4][k % 5];
            (
                miss,
                f64::from(k as u32 / 10) * PI / 12.0 + 0.01,
                k % 10 < 5,
            )
        }) {
            let mut edges = Vec::new();
            let mut flats = Vec::new();
            for k in 0..3 {
                let (a, b) = (p[k], p[(k + 1) % 3]);
                let n = unit(cross(a, b)).unwrap();
                let (c, end) = (cross(n, a), if k == 1 { corner } else { 0.5 * PI });
                edges.push(by([0.0, end], &[0.5 * end], move |t| {
                    let (s, r) = (R * t.sin(), R * t.cos());
                    [
                        add(scaled(a, r), scaled(c, s)),
                        add(scaled(a, -s), scaled(c, r)),
                    ]
                }));
                let row = [(3 + (k + 1) % 3, true), (k, false), (3 + k, false)];
                flats.push((n, a, row));
            }
            edges.extend(p.map(|a| by([0.0, R], &[], move |t| [scaled(a, t), a])));
            // The rest of the ball has every face turned.
            let turned = |row: &[(usize, bool)]| -> Vec<(usize, bool)> {
                match rest {
                    true => row.iter().rev().map(|(k, way)| (*k, !way)).collect(),
                    false => row.to_vec(),
                }
            };
            let lean = miss / R;
            let z = unit([lean * about.cos(), lean * about.sin(), 1.0]).unwrap();
            let y = unit(cross(z, EAST)).unwrap();
            let round = turned(&[(0, true), (1, true), (2, true)]);
            let ball = frame(o, z, cross(y, z), o);
            let mut faces = vec![bounded(ball, Round::Sphere(R), &round)];
            for (n, a, row) in flats {
                let out = scaled(n, if rest { 1.0 } else { -1.0 });
                faces.push(bounded(frame(o, out, a, o), Round::Plane, &turned(&row)));
            }
            let far = frame([3.0 * LARGE, 0.0, 0.0], UP, EAST, o);
            faces.push(face(far, Round::Sphere(LARGE), true, &[]));
            let part = whole(R) * corner / (4.0 * PI);
            let own = if rest { whole(R) - part } else { part };
            let what = format!("corner of {corner}, {miss:e} beside at {about}, rest: {rest}");
            holds(
                &what,
                weighed(edges, faces).unwrap().volume,
                whole(LARGE) + own,
                1e-3,
            );
        }
    }
}

/// A square millimetre that ends at its four sides.
struct Tile {
    corner: V,
    along: [V; 2],
}

impl Carrier for Tile {
    fn ways(&self) -> [Way; 2] {
        std::array::from_fn(|_| Way {
            limits: Some([0.0, 1.0]),
            ..Way::default()
        })
    }
    fn jet(&self, [u, v]: Uv) -> Jet {
        let [du, dv] = self.along;
        let p = add(self.corner, add(scaled(du, u), scaled(dv, v)));
        Jet {
            p,
            d: self.along,
            dd: [[0.0; 3]; 3],
        }
    }
    fn foot(&self, p: V, _: Option<Uv>) -> Uv {
        let from = sub(p, self.corner);
        self.along
            .map(|way| catallax_shapes::binary64::vector::dot(from, way).clamp(0.0, 1.0))
    }
}

/// The edges of a cube lie on the borders of its sides and go to and fro over them by
/// `off`, in waves. Where one passes the border the sums have a corner.
fn woven(off: f64, waves: f64) -> Boundary<'static> {
    let axis = |i: usize| -> V { std::array::from_fn(|k| f64::from(u8::from(k == i))) };
    let mut edges = Vec::new();
    // The edge along each way, at the two ends of the other two.
    for i in 0..3 {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        for (b, c) in [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)] {
            let from = add(scaled(axis(j), b), scaled(axis(k), c));
            let mut edge = by([0.0, 1.0], &[], move |t| {
                let (s, c) = (waves * t).sin_cos();
                // Nothing at the corners, which stay where they are.
                let own = off * t * (1.0 - t) * 4.0;
                let slope = off * 4.0 * (1.0 - 2.0 * t);
                let across = add(axis(j), axis(k));
                [
                    add(add(from, scaled(axis(i), t)), scaled(across, own * s)),
                    add(axis(i), scaled(across, slope * s + own * waves * c)),
                ]
            });
            edge.tolerance = 2.0 * off;
            edges.push(edge);
        }
    }
    let mut faces = Vec::new();
    for i in 0..3 {
        let [j, k] = [(i + 1) % 3, (i + 2) % 3];
        // Along j at the end of k, and along k at the end of j.
        for end in [0_usize, 1] {
            let along_j = |at_k: usize| 4 * j + at_k + 2 * end;
            let along_k = |at_j: usize| 4 * k + end + 2 * at_j;
            let round = [
                (along_j(0), true),
                (along_k(1), true),
                (along_j(1), false),
                (along_k(0), false),
            ];
            let same = end == 1;
            let turned = round.iter().rev().map(|(edge, forward)| (*edge, !forward));
            let row: Vec<_> = if same {
                round.to_vec()
            } else {
                turned.collect()
            };
            faces.push(Face {
                surface: Box::new(Tile {
                    corner: scaled(axis(i), f64::from(u8::from(end == 1))),
                    along: [axis(j), axis(k)],
                }),
                same,
                loops_tell: false,
                loops: vec![
                    row.into_iter()
                        .map(|(edge, forward)| Use { edge, forward })
                        .collect(),
                ],
                tolerance: 0.0,
            });
        }
    }
    Boundary { edges, faces }
}

/// An edge that follows the border of a face passes it many times. Each time costs a few
/// halvings there and not a few along the whole edge, so the work stays small.
#[test]
fn an_edge_that_weaves_over_the_border_of_its_faces_takes_little_work() {
    for off in [0.0, 1e-9, 5e-8, 1e-6, 1e-4] {
        for waves in [40.0, 90.0] {
            let (found, work) = catallax_numbers::with_operation_budget(20_000_000, || {
                weigh(&woven(off, waves), WITHIN, &mut Decider::default())
            });
            let found = found.unwrap();
            holds("cube", found.volume, 1.0, 1e-8 + 20.0 * off);
            holds("cube's area", found.area, 6.0, 1e-8 + 100.0 * off);
            assert!(
                work.used < 800_000,
                "{off:e} off in {waves} waves: {work:?}"
            );
        }
    }
}

/// A tile whose first parameter comes to rest at its end, where it has knots.
struct Resting(Tile);

impl Carrier for Resting {
    fn ways(&self) -> [Way; 2] {
        let [mut along, across] = self.0.ways();
        along.breaks = (1..12).rev().map(|k| 1.0 - 2.3e-6 * f64::from(k)).collect();
        [along, across]
    }
    fn jet(&self, [u, v]: Uv) -> Jet {
        let left = 1.0 - u;
        let mut jet = self.0.jet([1.0 - left * left * left, v]);
        jet.dd[0] = scaled(jet.d[0], -6.0 * left);
        jet.d[0] = scaled(jet.d[0], 3.0 * left * left);
        jet
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        let [x, y] = self.0.foot(p, near);
        [1.0 - (1.0 - x).cbrt(), y]
    }
}

/// The last hundredth of a thousandth of an edge's parameter is one point, and rounding
/// takes it to and fro over the knots of its face there, as on a dome of the pole family
/// with a round at its rim. It is no more than a step of the boundary.
#[test]
fn an_edge_that_rests_at_a_point_passes_its_knots_once() {
    let mut cube = woven(0.0, 1.0);
    for (k, edge) in cube.edges.iter_mut().take(4).enumerate() {
        let from = [
            0.0,
            f64::from(u8::from(k % 2 == 1)),
            f64::from(u8::from(k > 1)),
        ];
        *edge = by([0.0, 1.0], &[], move |t| {
            let x = t * (3.0 - t * (3.0 - t));
            let slope = 3.0 * (1.0 - t) * (1.0 - t);
            [add(from, scaled(EAST, x)), scaled(EAST, slope)]
        });
    }
    let top = &mut cube.faces[5];
    top.surface = Box::new(Resting(Tile {
        corner: UP,
        along: [EAST, [0.0, 1.0, 0.0]],
    }));
    let found = weigh(&cube, WITHIN, &mut Decider::default()).unwrap();
    holds("cube", found.volume, 1.0, 1e-8);
}

/// The three edges of a cube that end short of one corner leave a triangle open there, and
/// no more: the cube still has its weight, however sure its edges are.
#[test]
fn a_corner_that_is_open_counts_for_its_own_size() {
    for short in [1e-3, 1e-2] {
        let mut cube = woven(0.0, 1.0);
        for k in [3, 7, 11] {
            cube.edges[k].range[1] -= short;
        }
        let found = weigh(&cube, WITHIN, &mut Decider::default()).unwrap();
        holds("cube", found.volume, 1.0, 100.0 * short * short);
    }
}

/// How steep the two halves of a creased wall are.
const LEAN: f64 = 0.2;
/// How round its rims go over the crease.
const ROUND: f64 = 1e-2;

/// A block with a wall that has a crease with a flat floor. Its rims go over the crease in
/// a round and lie `under` it. With them comes the volume.
fn creased(crease: f64, floor: f64, under: f64) -> (Vec<Edge<'static>>, Vec<Face<'static>>, f64) {
    let wall = move |x: f64| LEAN * (x - crease).abs().max(floor);
    let rows = [-10.0, crease - floor, crease + floor, 10.0];
    let mut controls = Vec::new();
    for x in rows {
        controls.extend([-1.0, 6.0].map(|z| [x, wall(x), z, 1.0]));
    }
    let share = |x: f64| 0.05 * (x + 10.0);
    let knots = [0.0, 0.0, share(rows[1]), share(rows[2]), 1.0, 1.0].to_vec();
    let net = Net::new([1, 1], [knots, vec![0.0, 0.0, 1.0, 1.0]], controls).unwrap();
    let rim = move |z: f64| {
        by([-10.0, 10.0], &[], move |x| {
            let far = (x - crease).hypot(ROUND);
            [
                [x, LEAN * (far - under), z],
                [1.0, LEAN * (x - crease) / far, 0.0],
            ]
        })
    };
    let line = |a: V, b: V| {
        by([0.0, 1.0], &[], move |t| {
            let way = sub(b, a);
            [add(a, scaled(way, t)), way]
        })
    };
    let corner = |x: f64, z: f64| [x, wall(x), z];
    let back = |x: f64, z: f64| [x, 3.0, z];
    let mut edges = vec![
        rim(0.0),
        rim(5.0),
        line(corner(-10.0, 0.0), corner(-10.0, 5.0)),
        line(corner(10.0, 0.0), corner(10.0, 5.0)),
        line(back(-10.0, 0.0), back(10.0, 0.0)),
        line(back(-10.0, 5.0), back(10.0, 5.0)),
        line(back(-10.0, 0.0), back(-10.0, 5.0)),
        line(back(10.0, 0.0), back(10.0, 5.0)),
        line(corner(-10.0, 0.0), back(-10.0, 0.0)),
        line(corner(-10.0, 5.0), back(-10.0, 5.0)),
        line(corner(10.0, 0.0), back(10.0, 0.0)),
        line(corner(10.0, 5.0), back(10.0, 5.0)),
    ];
    for edge in &mut edges {
        edge.tolerance = 1.1 * LEAN * ROUND.max(under);
    }
    let flat = |at: V, z: V, x: V, row: &[(usize, bool)]| {
        bounded(frame(at, z, x, [0.0; 3]), Round::Plane, row)
    };
    let north = [0.0, 1.0, 0.0];
    let [down, west] = [[0.0, 0.0, -1.0], [-1.0, 0.0, 0.0]];
    let mut creased = flat(
        [0.0; 3],
        UP,
        EAST,
        &[(0, true), (3, true), (1, false), (2, false)],
    );
    creased.surface = Box::new(NetSkin::new(Arc::new(net)));
    let faces = vec![
        creased,
        flat(
            [0.0, 3.0, 0.0],
            north,
            UP,
            &[(4, false), (6, true), (5, true), (7, false)],
        ),
        flat(
            [0.0; 3],
            down,
            EAST,
            &[(0, false), (8, true), (4, true), (10, false)],
        ),
        flat(
            [0.0, 0.0, 5.0],
            UP,
            EAST,
            &[(1, true), (11, true), (5, false), (9, false)],
        ),
        flat(
            [-10.0, 0.0, 0.0],
            west,
            north,
            &[(2, true), (9, true), (6, false), (8, false)],
        ),
        flat(
            [10.0, 0.0, 0.0],
            EAST,
            north,
            &[(10, true), (7, true), (11, false), (3, false)],
        ),
    ];
    let cut = 0.5 * LEAN * ((10.0 + crease).powi(2) + (10.0 - crease).powi(2));
    (edges, faces, 5.0 * (60.0 - cut))
}

/// The rims lie off the wall on the side where it is hollow, as on face 14 of public part
/// 00000064. The nearest place on the wall jumps over both ends of the floor at once there.
#[test]
fn an_edge_over_a_crease_is_weighed_where_its_nearest_place_jumps() {
    for crease in [0.123_456_7, -2.618_03, 3.3, 5.017] {
        let (edges, faces, whole) = creased(crease, 1e-5, 0.0);
        let found = weighed(edges, faces).unwrap();
        holds("block", found.volume, whole, 1.0);
    }
}

/// The rims lie off the wall on the side where it is a ridge, as on face 0 of the third body
/// of public part 00002619. The nearest place on the wall is then the ridge itself for a
/// while: it does not move, and is a rounding to this side of a knot or to that.
#[test]
fn an_edge_off_a_ridge_stays_on_its_knot() {
    for crease in [0.123_456_7, -2.618_03, 3.3, 5.017] {
        let (edges, faces, whole) = creased(crease, 1e-7, 2.0 * ROUND);
        let found = weighed(edges, faces).unwrap();
        holds("block", found.volume, whole, 2.0);
    }
}
