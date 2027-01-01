//! Boundaries of a face that do not bound one: a hole across the outer boundary,
//! outside it, run the wrong way round, or across itself. The corners and the edges
//! are really there, so each body closes and each edge lies on its faces.

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::{Curve, Line, Plane, Point3, Surface, Vector3};
use catallax_topology::numerical::measured_body;
use catallax_topology::{BodyEdit, BodyKind, EdgeUse, Model, Sense, UseCopy};

type Place = [i64; 2];

fn q(n: i64) -> Rational {
    Rational::from_i64(n)
}

fn vector(v: [i64; 3]) -> Vector3 {
    let [x, y, z] = v.map(|n| q(n).into());
    Vector3::new(x, y, z)
}

fn point(p: [i64; 3]) -> Point3 {
    let [x, y, z] = p.map(|n| q(n).into());
    Point3::new(x, y, z)
}

fn plane(at: [i64; 3], normal: [i64; 3], along: [i64; 3]) -> Surface {
    Surface::Plane(Plane {
        origin: point(at),
        normal: vector(normal),
        ref_dir: vector(along),
    })
}

/// Adds a straight edge between two corners.
fn side(edit: &mut BodyEdit, key: &str, at: [[i64; 3]; 2], ends: [usize; 2]) -> usize {
    let line = Curve::Line(Line {
        origin: point(at[0]),
        dir: vector([0, 1, 2].map(|i| at[1][i] - at[0][i])),
    });
    edit.add_edge(key, line, ends, [q(0), q(1)]).unwrap()
}

/// A plate from height 0 to height 2, or its top alone. Each boundary lists its
/// corners with the material on its left as seen from above.
fn plate(boundaries: &[&[Place]], solid: bool) -> Result<(), Refusal> {
    let mut edit = BodyEdit::new();
    let heights: &[i64] = if solid { &[2, 0] } else { &[2] };
    let mut caps = vec![Vec::new(); heights.len()];
    let mut walls = Vec::new();
    for (b, corners) in boundaries.iter().enumerate() {
        let n = corners.len();
        let mut rings = Vec::new();
        for (h, z) in heights.iter().enumerate() {
            let at = |k: usize| [corners[k % n][0], corners[k % n][1], *z];
            let first = edit.vertices().len();
            for k in 0..n {
                edit.add_vertex(&format!("v{b}-{h}-{k}"), at(k).map(q));
            }
            let ring: Vec<usize> = (0..n)
                .map(|k| {
                    let ends = [first + k, first + (k + 1) % n];
                    side(
                        &mut edit,
                        &format!("e{b}-{h}-{k}"),
                        [at(k), at(k + 1)],
                        ends,
                    )
                })
                .collect();
            let along = ring
                .iter()
                .map(|e| EdgeUse::new(*e, Sense::Same, UseCopy::Foot));
            caps[h].push(if h == 0 {
                along.collect::<Vec<_>>()
            } else {
                let back = ring.iter().rev();
                back.map(|e| EdgeUse::new(*e, Sense::Reversed, UseCopy::Foot))
                    .collect()
            });
            rings.push((first, ring));
        }
        if let [(top, above), (bottom, below)] = &rings[..] {
            let posts: Vec<usize> = (0..n)
                .map(|k| {
                    let [x, y] = corners[k];
                    let ends = [bottom + k, top + k];
                    side(
                        &mut edit,
                        &format!("p{b}-{k}"),
                        [[x, y, 0], [x, y, 2]],
                        ends,
                    )
                })
                .collect();
            for k in 0..n {
                let ([x, y], [a, b]) = (corners[k], corners[(k + 1) % n]);
                let way = [a - x, b - y, 0];
                let row = [
                    (below[k], Sense::Same),
                    (posts[(k + 1) % n], Sense::Same),
                    (above[k], Sense::Reversed),
                    (posts[k], Sense::Reversed),
                ];
                walls.push((
                    plane([x, y, 0], [way[1], -way[0], 0], way),
                    row.map(|(e, s)| EdgeUse::new(e, s, UseCopy::Foot)).to_vec(),
                ));
            }
        }
    }
    for (h, rows) in caps.iter().enumerate() {
        let surface = plane([0, 0, heights[h]], [0, 0, 1], [1, 0, 0]);
        let sense = [Sense::Same, Sense::Reversed][h];
        edit.add_face(&format!("cap{h}"), surface, sense, rows, Vec::new())?;
    }
    for (k, (surface, row)) in walls.into_iter().enumerate() {
        edit.add_face(
            &format!("wall{k}"),
            surface,
            Sense::Same,
            &[row],
            Vec::new(),
        )?;
    }
    let kind = if solid {
        BodyKind::Solid
    } else {
        BodyKind::Surface
    };
    let all = (0..edit.faces().len()).collect();
    let (mut model, body): (Model, _) = edit.finish(kind, &vec![vec![all]])?;
    let cap = Rational::parse("0.01").unwrap();
    measured_body(&mut model, body, &cap, &cap, &mut Decider::default()).map(drop)
}

const OUTER: [Place; 4] = [[0, 0], [12, 0], [12, 12], [0, 12]];

/// A hole runs the other way round than the outer boundary.
fn hole(x: i64, y: i64) -> [Place; 4] {
    [[x, y], [x, y + 4], [x + 4, y + 4], [x + 4, y]]
}

#[test]
fn a_plate_with_holes_passes() {
    for solid in [true, false] {
        plate(&[&OUTER], solid).unwrap();
        plate(&[&OUTER, &hole(3, 3)], solid).unwrap();
        plate(&[&OUTER, &hole(1, 1), &hole(6, 6)], solid).unwrap();
    }
}

#[test]
fn a_boundary_that_bounds_no_face_is_refused() {
    let turned = |ring: [Place; 4]| {
        let [a, b, c, d] = ring;
        [d, c, b, a]
    };
    let crossed = [[3, 3], [7, 7], [7, 3], [3, 7]];
    let outer_turned = turned(OUTER);
    let across = hole(10, 3);
    let outside = hole(20, 3);
    let other_way = turned(hole(3, 3));
    let cases: [(&str, Vec<&[Place]>); 7] = [
        ("a hole across a side", vec![&OUTER, &across]),
        ("a hole outside", vec![&OUTER, &outside]),
        ("a hole the wrong way round", vec![&OUTER, &other_way]),
        ("a hole across itself", vec![&OUTER, &crossed]),
        (
            "holes across each other",
            vec![
                &OUTER,
                &[[2, 2], [2, 6], [6, 6], [6, 2]],
                &[[4, 4], [4, 8], [8, 8], [8, 4]],
            ],
        ),
        (
            "a hole in a hole",
            vec![
                &OUTER,
                &[[1, 1], [1, 9], [9, 9], [9, 1]],
                &[[3, 3], [3, 7], [7, 7], [7, 3]],
            ],
        ),
        ("an outer boundary the wrong way round", vec![&outer_turned]),
    ];
    let mut passed = Vec::new();
    for (name, boundaries) in &cases {
        for solid in [true, false] {
            match plate(boundaries, solid) {
                Ok(()) => passed.push(format!("{name}, solid {solid}")),
                Err(refusal) => {
                    println!("{name}, solid {solid}: {} {}", refusal.code, refusal.detail)
                }
            }
        }
    }
    assert!(passed.is_empty(), "accepted: {passed:#?}");
}
