//! Whole skins moved to one side: the shape that comes out, and the places
//! where they stop.

#[path = "common/skin_text.rs"]
mod skin_text;

use catallax_numbers::{Decider, Refusal};
use catallax_topology::numerical::surface::skin::{
    MovedSkin, Skin, SkinCurve, SkinEdge, SkinFace, SkinOptions, SkinRefusal, SkinSurface, SkinUse,
    SkinVertex, WallLimit, WallStop, move_skin,
};
use std::f64::consts::{PI, SQRT_2};

fn moved(skin: &Skin, distance: f64) -> MovedSkin {
    let mut dec = Decider::default();
    move_skin(skin, distance, SkinOptions::default(), &mut dec)
        .unwrap_or_else(|refusal| panic!("{distance}: {}", Refusal::from(refusal)))
}

fn stopped(skin: &Skin, distance: f64) -> WallLimit {
    let mut dec = Decider::default();
    match move_skin(skin, distance, SkinOptions::default(), &mut dec) {
        Err(SkinRefusal::TooFar(limit)) => limit,
        Err(other) => panic!("{distance}: {}", Refusal::from(other)),
        Ok(_) => panic!("{distance} went through"),
    }
}

/// The first control that acts at a parameter, and what each one weighs.
fn basis(knots: &[f64], degree: usize, t: f64) -> (usize, Vec<f64>) {
    let span = knots.partition_point(|k| *k <= t) - 1;
    let mut row = vec![1.0];
    for n in 1..=degree {
        let mut next = vec![0.0; n + 1];
        for (i, x) in row.iter().enumerate() {
            let (low, high) = (knots[span + 1 + i - n], knots[span + 1 + i]);
            next[i] += x * (high - t) / (high - low);
            next[i + 1] += x * (t - low) / (high - low);
        }
        row = next;
    }
    (span - degree, row)
}

/// The same with each one's slope.
fn slopes(knots: &[f64], degree: usize, t: f64) -> (usize, Vec<[f64; 2]>) {
    let (first, row) = basis(knots, degree, t);
    let (_, low) = basis(knots, degree - 1, t);
    let share = |i: usize| low[i] / (knots[first + i + 1 + degree] - knots[first + i + 1]);
    let slope = |i: usize| {
        let before = if i > 0 { share(i - 1) } else { 0.0 };
        let after = if i < degree { share(i) } else { 0.0 };
        degree as f64 * (before - after)
    };
    (first, (0..=degree).map(|i| [row[i], slope(i)]).collect())
}

/// The volume and the area of a closed skin whose faces cover their surfaces.
fn measure(skin: &Skin) -> [f64; 2] {
    let gauss = [
        (0.033_765_242_898_424, 0.085_662_246_189_585),
        (0.169_395_306_766_868, 0.180_380_786_524_069),
        (0.380_690_406_958_402, 0.233_956_967_286_346),
    ];
    let mut sums = [0.0; 2];
    for face in &skin.faces {
        let s = &face.surface;
        let stations: [Vec<_>; 2] = std::array::from_fn(|k| {
            let mut out = Vec::new();
            for pair in s.knots[k].windows(2).filter(|p| p[0] < p[1]) {
                let wide = (pair[1] - pair[0]) / 4.0;
                for part in 0..4 {
                    for (at, weight) in gauss {
                        for at in [at, 1.0 - at] {
                            let t = pair[0] + wide * (f64::from(part) + at);
                            out.push((slopes(&s.knots[k], s.degrees[k], t), weight * wide));
                        }
                    }
                }
            }
            out
        });
        for ((i, bu), wu) in &stations[0] {
            for ((j, bv), wv) in &stations[1] {
                let mut h = [[0.0; 4]; 3];
                for (a, u) in bu.iter().enumerate() {
                    for (b, v) in bv.iter().enumerate() {
                        let p = s.controls[i + a][j + b];
                        let w = s.weights.as_ref().map_or(1.0, |w| w[i + a][j + b]);
                        let factors = [u[0] * v[0], u[1] * v[0], u[0] * v[1]];
                        for (row, f) in h.iter_mut().zip(factors) {
                            for k in 0..3 {
                                row[k] += f * w * p[k];
                            }
                            row[3] += f * w;
                        }
                    }
                }
                let p: [f64; 3] = std::array::from_fn(|k| h[0][k] / h[0][3]);
                let [su, sv]: [[f64; 3]; 2] = std::array::from_fn(|d| {
                    std::array::from_fn(|k| (h[d + 1][k] - p[k] * h[d + 1][3]) / h[0][3])
                });
                let n = [
                    su[1] * sv[2] - su[2] * sv[1],
                    su[2] * sv[0] - su[0] * sv[2],
                    su[0] * sv[1] - su[1] * sv[0],
                ];
                let side = if face.same { 1.0 } else { -1.0 };
                let flux = p[0] * n[0] + p[1] * n[1] + p[2] * n[2];
                sums[0] += side * wu * wv * flux / 3.0;
                sums[1] += wu * wv * (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            }
        }
    }
    sums
}

fn close(a: f64, b: f64, share: f64) {
    assert!((a - b).abs() <= share * b.abs(), "{a} is not {b}");
}

/// Quarter arcs of the unit circle from its rightmost point on.
fn arcs(quarters: usize) -> (Vec<f64>, Vec<([f64; 2], f64)>) {
    let mut knots = vec![0.0; 3];
    let mut row = vec![([1.0, 0.0], 1.0)];
    for k in 0..quarters {
        let turn = |x: f64| ((k as f64 + x) * PI / 2.0).sin_cos();
        let (s, c) = turn(0.5);
        row.push(([SQRT_2 * c, SQRT_2 * s], SQRT_2 / 2.0));
        let (s, c) = turn(1.0);
        row.push(([c, s], 1.0));
        let end = if k + 1 == quarters { 3 } else { 2 };
        knots.extend(vec![k as f64 + 1.0; end]);
    }
    (knots, row)
}

/// The surface a circle of radius `r` makes on its way round an axis at the
/// distance `big`: a ring, or a ball where `big` is zero and the circle a half
/// one. The lines where it closes are edges it uses twice.
fn turned(big: f64, r: f64) -> Skin {
    let ball = big <= 0.0;
    let (round, wide) = arcs(4);
    let (tube, small) = arcs(if ball { 2 } else { 4 });
    // The ball's half circle starts at its lower pole.
    let place = |[x, y]: [f64; 2]| {
        if ball {
            [r * y, -r * x]
        } else {
            [big + r * x, r * y]
        }
    };
    let section: Vec<([f64; 2], f64)> = small.iter().map(|(p, w)| (place(*p), *w)).collect();
    let controls = wide.iter().map(|([c, s], _)| {
        let row = section.iter().map(|([x, z], _)| [c * x, s * x, *z]);
        row.collect()
    });
    let weights = wide
        .iter()
        .map(|(_, w)| section.iter().map(|(_, v)| w * v).collect());
    let surface = SkinSurface {
        degrees: [2, 2],
        knots: [round.clone(), tube.clone()],
        controls: controls.collect(),
        weights: Some(weights.collect()),
    };
    let last = section.len() - 1;
    let vertex = |k: usize| SkinVertex {
        point: [section[k].0[0], 0.0, section[k].0[1]],
        tolerance_mm: 0.0,
    };
    let edge = |knots: Vec<f64>, row: Vec<([f64; 3], f64)>, ends: [usize; 2]| SkinEdge {
        range: [0.0, knots[knots.len() - 1]],
        curve: SkinCurve {
            degree: 2,
            knots,
            controls: row.iter().map(|(p, _)| *p).collect(),
            weights: Some(row.iter().map(|(_, w)| *w).collect()),
        },
        ends,
        tolerance_mm: 0.0,
    };
    let seam = section.iter().map(|([x, z], w)| ([*x, 0.0, *z], *w));
    let seam: Vec<([f64; 3], f64)> = seam.collect();
    let (vertices, edges, uses) = if ball {
        (
            vec![vertex(0), vertex(last)],
            vec![edge(tube, seam, [0, 1])],
            vec![(0, true), (0, false)],
        )
    } else {
        let rim = wide
            .iter()
            .map(|([c, s], w)| ([c * (big + r), s * (big + r), 0.0], *w));
        (
            vec![vertex(0)],
            vec![edge(tube, seam, [0, 0]), edge(round, rim.collect(), [0, 0])],
            vec![(1, true), (0, true), (1, false), (0, false)],
        )
    };
    Skin {
        vertices,
        edges,
        faces: vec![SkinFace {
            surface,
            same: true,
            loops: vec![uses.into_iter().map(usage).collect()],
        }],
    }
}

fn usage((edge, forward): (usize, bool)) -> SkinUse {
    SkinUse { edge, forward }
}

/// A sheet along y over a row of cubic controls in the xz plane.
fn sheet(knots: &[f64], row: &[[f64; 2]], long: f64) -> Skin {
    let count = row.len();
    let at = |k: usize, y: f64| [row[k][0], y, row[k][1]];
    let corners = [
        at(0, 0.0),
        at(count - 1, 0.0),
        at(count - 1, long),
        at(0, long),
    ];
    let edge = |degree, knots: Vec<f64>, controls, ends| SkinEdge {
        range: [0.0, knots[knots.len() - 1]],
        curve: SkinCurve {
            degree,
            knots,
            controls,
            weights: None,
        },
        ends,
        tolerance_mm: 0.0,
    };
    let across = vec![0.0, 0.0, 1.0, 1.0];
    let profile = |y: f64, ends: [usize; 2]| {
        let row = (0..count).map(|k| at(k, y)).collect();
        edge(3, knots.to_vec(), row, ends)
    };
    let ruling =
        |ends: [usize; 2]| edge(1, across.clone(), ends.map(|k| corners[k]).to_vec(), ends);
    Skin {
        vertices: corners
            .map(|point| SkinVertex {
                point,
                tolerance_mm: 0.0,
            })
            .to_vec(),
        edges: vec![
            profile(0.0, [0, 1]),
            ruling([1, 2]),
            profile(long, [3, 2]),
            ruling([0, 3]),
        ],
        faces: vec![SkinFace {
            surface: SkinSurface {
                degrees: [3, 1],
                knots: [knots.to_vec(), across.clone()],
                controls: (0..count).map(|k| vec![at(k, 0.0), at(k, long)]).collect(),
                weights: None,
            },
            same: true,
            loops: vec![
                [(0, true), (1, true), (2, false), (3, false)]
                    .map(usage)
                    .to_vec(),
            ],
        }],
    }
}

/// A closed convex body of six spline faces with eight corners where three
/// meet. What it holds when its skin moves in by d is
/// V - A d + H d^2 - 4 pi d^3 / 3 (Steiner), with one number to find.
#[test]
fn a_closed_skin_keeps_its_shared_edges_and_its_volume() {
    let skin = skin_text::read(include_str!("fixtures/skins/six-faces.txt"));
    let [volume, area] = measure(&skin);
    let mut bends = Vec::new();
    for d in [1.5, 2.0, 5.0] {
        let out = moved(&skin, -d);
        assert!(out.error_mm.iter().all(|e| *e <= 1e-5));
        assert_eq!(out.skin.edges.len(), 12);
        assert!(out.skin.edges.iter().all(|e| e.tolerance_mm <= 3e-5));
        assert!(out.skin.vertices.iter().all(|v| v.tolerance_mm <= 3e-5));
        let [held, _] = measure(&out.skin);
        bends.push((held - volume + area * d) / (d * d) + 4.0 * PI * d / 3.0);
    }
    close(bends[0], bends[2], 1e-3);
    close(bends[1], bends[2], 1e-3);
    let limit = stopped(&skin, -8.0);
    assert_eq!(limit.why, WallStop::Curve);
    let largest = limit.largest_mm.expect("a distance that works");
    assert!((6.7..7.056).contains(&largest), "{largest}");
    moved(&skin, -largest);
}

/// A ring moves in as far as its tube is thick, and out as far as its hole
/// lets it. A ball has two sides that are one point.
#[test]
fn turned_skins_stop_where_their_radii_say() {
    let ring = turned(10.0, 4.0);
    for r in [1.0, 4.5, 9.0] {
        let [held, _] = measure(&moved(&ring, r - 4.0).skin);
        close(held, 2.0 * PI * PI * 10.0 * r * r, 1e-5);
    }
    for (distance, most) in [(-5.0, 4.0), (7.0, 6.0)] {
        let largest = stopped(&ring, distance).largest_mm;
        let largest = largest.expect("a distance that works");
        assert!((0.9 * most..most).contains(&largest), "{largest}");
    }
    let ball = turned(0.0, 8.0);
    for r in [2.0, 12.0] {
        let [held, _] = measure(&moved(&ball, r - 8.0).skin);
        close(held, 4.0 / 3.0 * PI * r * r * r, 1e-5);
    }
    let limit = stopped(&ball, -8.5);
    assert_eq!(limit.why, WallStop::Curve);
    assert!(
        limit
            .largest_mm
            .is_none_or(|most| (7.2..8.0).contains(&most))
    );
}

/// A sheet folded back on itself with a neck of 6 mm. It is curved nowhere
/// near as tightly as the wall is thick, so only two far parts can stop it.
#[test]
fn two_parts_of_a_skin_that_face_each_other_stop_it() {
    let half = [
        [-3.0, 60.0],
        [-3.0, 50.0],
        [-3.0, 40.0],
        [-3.0, 30.0],
        [-14.0, 20.0],
        [-22.0, 6.0],
        [-12.0, -10.0],
    ];
    let mut row = half.to_vec();
    row.extend(half.iter().rev().map(|[x, z]| [-x, *z]));
    let mut knots = vec![0.0; 3];
    knots.extend((0..=11).map(f64::from));
    knots.extend([11.0; 3]);
    let skin = sheet(&knots, &row, 25.0);
    // The surface's own normal points into the fold.
    let limit = stopped(&skin, 3.5);
    assert_eq!(limit.why, WallStop::Meets);
    let [p, q] = limit.points;
    assert!((p[0] + q[0]).abs() < 0.5, "{p:?} {q:?}");
    let largest = limit.largest_mm.expect("a distance that works");
    assert!((2.8..3.0).contains(&largest), "{largest}");
    moved(&skin, 2.9);
    moved(&skin, -3.5);
}

/// Two sheets side by side whose borders lie on each other are not one skin.
#[test]
fn faces_that_meet_without_a_common_edge_are_named() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let row = |from: f64| [0.0, 1.0, 2.0, 3.0].map(|k| [from + 10.0 * k, 0.0]);
    let mut skin = sheet(&knots, &row(0.0), 20.0);
    let mut other = sheet(&knots, &row(30.001), 20.0);
    for edge in &mut other.edges {
        edge.ends = edge.ends.map(|v| v + skin.vertices.len());
    }
    for usage in other
        .faces
        .iter_mut()
        .flat_map(|f| f.loops.iter_mut().flatten())
    {
        usage.edge += skin.edges.len();
    }
    skin.vertices.extend(other.vertices);
    skin.edges.extend(other.edges);
    skin.faces.extend(other.faces);
    let refusal = move_skin(&skin, 1.0, SkinOptions::default(), &mut Decider::default());
    let Err(SkinRefusal::Other(refusal)) = refusal else {
        panic!("two sheets are no skin");
    };
    assert_eq!(refusal.code, "surface-body.skin-malformed");
    assert!(
        refusal.detail.contains("(30.00, 15.00, 0.00)"),
        "{}",
        refusal.detail
    );
}

/// Two flat parts of one face with a corner between them.
#[test]
fn a_crease_is_named_with_its_place() {
    let row = [
        [0.0, 0.0],
        [10.0, 0.0],
        [20.0, 0.0],
        [30.0, 0.0],
        [30.0, 10.0],
        [30.0, 20.0],
        [30.0, 30.0],
    ];
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
    let skin = sheet(&knots, &row, 20.0);
    let refusal = move_skin(&skin, 1.0, SkinOptions::default(), &mut Decider::default());
    let Err(SkinRefusal::Crease { point, .. }) = refusal else {
        panic!("a corner is no tangent skin");
    };
    assert!((point[0] - 30.0).abs() < 1e-9 && point[2].abs() < 1e-9);
}
