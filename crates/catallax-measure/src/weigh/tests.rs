//! Solids put together by hand, against their formulas.

use super::skins::Bent;
use super::*;
use catallax_shapes::binary64::{Conic, Frame, Round, Tube};
use std::f64::consts::{PI, TAU};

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

/// A face whose loops are single edges.
fn face(frame: Frame, round: Round, same: bool, rims: &[(usize, bool)]) -> Face<'static> {
    Face {
        surface: Box::new(RoundSkin { frame, round }),
        same,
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
