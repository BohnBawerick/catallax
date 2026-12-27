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
    let mut ball = turned(0.0, 8.0);
    // A file keeps its poles to so many digits.
    for (k, row) in ball.faces[0].surface.controls.iter_mut().enumerate() {
        row[0][2] += 1e-9 * (k % 3) as f64;
    }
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

/// Two skins as one that share nothing.
fn both(mut a: Skin, b: Skin) -> Skin {
    let (vertices, edges) = (a.vertices.len(), a.edges.len());
    a.vertices.extend(b.vertices);
    a.edges.extend(b.edges.into_iter().map(|mut edge| {
        edge.ends = edge.ends.map(|v| v + vertices);
        edge
    }));
    a.faces.extend(b.faces.into_iter().map(|mut face| {
        for used in face.loops.iter_mut().flatten() {
            used.edge += edges;
        }
        face
    }));
    a
}

/// A flat sheet over a line in the xz plane.
fn flat(a: [f64; 2], b: [f64; 2]) -> Skin {
    let part = |k: usize, i: usize| a[i] + (b[i] - a[i]) * k as f64 / 3.0;
    let row: Vec<[f64; 2]> = (0..4).map(|k| [part(k, 0), part(k, 1)]).collect();
    sheet(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &row, 20.0)
}

fn refused(skin: &Skin, distance: f64) -> SkinRefusal {
    move_skin(
        skin,
        distance,
        SkinOptions::default(),
        &mut Decider::default(),
    )
    .expect_err("a skin that does not move")
}

/// Two sheets side by side, each with a border of its own where they meet. In
/// line they move as with a common edge, a step of a thousandth or not. At an
/// angle they are a crease as with a common edge.
#[test]
fn borders_that_lie_on_each_other_go_on_only_where_they_are_tangent() {
    for step in [0.0, 0.001] {
        let skin = both(
            flat([0.0, 0.0], [10.0, 0.0]),
            flat([10.0, step], [20.0, step]),
        );
        for d in [-1.0, 1.0] {
            assert_eq!(moved(&skin, d).skin.edges.len(), 8);
        }
    }
    for degrees in [1.0f64, 45.0, 85.0] {
        let (s, c) = degrees.to_radians().sin_cos();
        let end = [10.0 + 10.0 * c, 10.0 * s];
        let skin = both(flat([0.0, 0.0], [10.0, 0.0]), flat([10.0, 0.0], end));
        for d in [-2.0, 0.5] {
            let SkinRefusal::Crease { point, .. } = refused(&skin, d) else {
                panic!("{degrees} {d}");
            };
            assert!((point[0] - 10.0).abs() < 1e-6 && point[2].abs() < 1e-6);
        }
    }
}

/// Two sheets at an angle that touch at one corner and nowhere else. To the
/// side they face each other on they are as good as in contact.
#[test]
fn sheets_that_touch_at_a_corner_are_not_one() {
    let mut other = flat([10.0, 0.0], [17.0, 7.0]);
    for y in [
        other
            .vertices
            .iter_mut()
            .map(|v| &mut v.point[1])
            .collect::<Vec<_>>(),
        other
            .edges
            .iter_mut()
            .flat_map(|e| &mut e.curve.controls)
            .map(|p| &mut p[1])
            .collect(),
        other.faces[0]
            .surface
            .controls
            .iter_mut()
            .flatten()
            .map(|p| &mut p[1])
            .collect(),
    ]
    .into_iter()
    .flatten()
    {
        *y += 20.0;
    }
    let skin = both(flat([0.0, 0.0], [10.0, 0.0]), other);
    let stops = [-0.3, 0.3].map(|d| {
        let answer = move_skin(&skin, d, SkinOptions::default(), &mut Decider::default());
        match answer {
            Ok(_) => false,
            Err(SkinRefusal::TooFar(limit)) => {
                assert!(limit.largest_mm.is_none(), "{limit:?}");
                true
            }
            Err(other) => panic!("{d}: {}", Refusal::from(other)),
        }
    });
    assert!(stops.contains(&true), "a corner joins two sheets");
}

/// A ramp of one face that rises 2.5 a turn, open all round. Its second turn
/// is not the sheet of the first.
#[test]
fn a_ramp_stops_at_its_next_turn() {
    let (knots, row) = arcs(5);
    let count = row.len();
    let at = |k: usize, r: f64| [r * row[k].0[0], r * row[k].0[1], 2.51 * k as f64 / 8.0];
    let weights: Vec<f64> = row.iter().map(|(_, w)| *w).collect();
    let across = vec![0.0, 0.0, 1.0, 1.0];
    let helix = |r: f64, ends: [usize; 2]| SkinEdge {
        curve: SkinCurve {
            degree: 2,
            knots: knots.clone(),
            controls: (0..count).map(|k| at(k, r)).collect(),
            weights: Some(weights.clone()),
        },
        range: [0.0, 5.0],
        ends,
        tolerance_mm: 0.0,
    };
    let corners = [
        at(0, 4.0),
        at(0, 5.0),
        at(count - 1, 5.0),
        at(count - 1, 4.0),
    ];
    let ruling = |ends: [usize; 2]| SkinEdge {
        curve: SkinCurve {
            degree: 1,
            knots: across.clone(),
            controls: ends.map(|k| corners[k]).to_vec(),
            weights: None,
        },
        range: [0.0, 1.0],
        ends,
        tolerance_mm: 0.0,
    };
    let skin = Skin {
        vertices: corners
            .map(|point| SkinVertex {
                point,
                tolerance_mm: 0.0,
            })
            .to_vec(),
        edges: vec![
            helix(4.0, [0, 3]),
            ruling([0, 1]),
            helix(5.0, [1, 2]),
            ruling([3, 2]),
        ],
        faces: vec![SkinFace {
            surface: SkinSurface {
                degrees: [2, 1],
                knots: [knots.clone(), across.clone()],
                controls: (0..count).map(|k| vec![at(k, 4.0), at(k, 5.0)]).collect(),
                weights: Some(weights.iter().map(|w| vec![*w; 2]).collect()),
            },
            same: true,
            loops: vec![
                [(0, true), (3, true), (2, false), (1, false)]
                    .map(usage)
                    .to_vec(),
            ],
        }],
    };
    for d in [2.0, 14.0, -14.0] {
        let limit = stopped(&skin, d);
        assert_eq!(limit.why, WallStop::Meets);
        assert!(
            limit
                .largest_mm
                .is_none_or(|most| (1.0..1.26).contains(&most))
        );
    }
    moved(&skin, 1.0);
}

/// An edge of many waves keeps its fit, and a turn too small to see inside a
/// face is no obstacle.
#[test]
fn long_edges_and_small_turns_are_no_obstacle() {
    let count = 323;
    let row: Vec<[f64; 2]> = (0..count)
        .map(|k| [2.0 * k as f64, (k as f64 * PI / 4.0).sin()])
        .collect();
    let mut knots = vec![0.0; 3];
    knots.extend((0..=count - 3).map(|k| k as f64));
    knots.extend([(count - 3) as f64; 3]);
    let out = moved(&sheet(&knots, &row, 20.0), 3.0);
    assert!(out.skin.edges.iter().all(|e| e.tolerance_mm < 1e-4));
    for turn in [1e-5, 1e-3] {
        let row =
            [0.0, 3.0, 7.0, 10.0, 13.0, 17.0, 20.0].map(|x: f64| [x, turn * (x - 10.0).max(0.0)]);
        let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 2.0];
        let out = moved(&sheet(&knots, &row, 10.0), 1.0);
        assert!(out.error_mm[0] <= 1.2e-5 + 1.2 * turn);
    }
}

/// A small flat face on a surface that is folded tight where the face is not.
#[test]
fn what_is_off_a_face_does_not_stop_it() {
    let row = [
        [0.0, 0.0],
        [10.0, 0.0],
        [20.0, 0.0],
        [30.0, 0.0],
        [31.0, 0.0],
        [31.0, 1.0],
        [30.0, 1.0],
    ];
    let mut knots = vec![0.0; 3];
    knots.extend((0..=4).map(f64::from));
    knots.extend([4.0; 3]);
    let mut skin = sheet(&knots, &row, 20.0);
    let small = flat([1.0, 0.0], [5.0, 0.0]);
    skin.vertices = small.vertices;
    skin.edges = small.edges;
    for p in skin.vertices.iter_mut().map(|v| &mut v.point) {
        p[1] = if p[1] > 1.0 { 6.0 } else { 2.0 };
    }
    for p in skin.edges.iter_mut().flat_map(|e| &mut e.curve.controls) {
        p[1] = if p[1] > 1.0 { 6.0 } else { 2.0 };
    }
    moved(&skin, 2.0);
    moved(&skin, -2.0);
}

/// A tube of radius 10 about z, 20 high, with a circle at each end and no edge
/// where its surface closes. The circles start where the quarters say. The hole
/// is a window of 60 degrees across the line where the surface closes.
fn seamless(start: usize, hole: bool) -> Skin {
    let (round, wide) = arcs(4);
    let circle = |z: f64, v: usize| SkinEdge {
        curve: SkinCurve {
            degree: 2,
            knots: round.clone(),
            controls: (0..9)
                .map(|k| {
                    let [c, s] = wide[(k + 2 * start) % 8].0;
                    [10.0 * c, 10.0 * s, z]
                })
                .collect(),
            weights: Some(wide.iter().map(|(_, w)| *w).collect()),
        },
        range: [0.0, 4.0],
        ends: [v, v],
        tolerance_mm: 0.0,
    };
    let first = |z: f64| {
        let [c, s] = wide[2 * start].0;
        SkinVertex {
            point: [10.0 * c, 10.0 * s, z],
            tolerance_mm: 0.0,
        }
    };
    let across = |[c, s]: [f64; 2]| vec![[10.0 * c, 10.0 * s, 0.0], [10.0 * c, 10.0 * s, 20.0]];
    let mut skin = Skin {
        vertices: vec![first(0.0), first(20.0)],
        edges: vec![circle(0.0, 0), circle(20.0, 1)],
        faces: vec![SkinFace {
            surface: SkinSurface {
                degrees: [2, 1],
                knots: [round.clone(), vec![0.0, 0.0, 1.0, 1.0]],
                controls: wide.iter().map(|(p, _)| across(*p)).collect(),
                weights: Some(wide.iter().map(|(_, w)| vec![*w; 2]).collect()),
            },
            same: true,
            loops: vec![vec![usage((0, true))], vec![usage((1, false))]],
        }],
    };
    if hole {
        let (s, c) = 30f64.to_radians().sin_cos();
        let corner = [
            [10.0 * c, -10.0 * s, 8.0],
            [10.0 * c, 10.0 * s, 8.0],
            [10.0 * c, -10.0 * s, 12.0],
            [10.0 * c, 10.0 * s, 12.0],
        ];
        let n = skin.vertices.len();
        skin.vertices.extend(corner.map(|point| SkinVertex {
            point,
            tolerance_mm: 0.0,
        }));
        let arc = |z: f64, ends: [usize; 2]| SkinEdge {
            curve: SkinCurve {
                degree: 2,
                knots: vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0],
                controls: vec![
                    [10.0 * c, -10.0 * s, z],
                    [10.0 / c, 0.0, z],
                    [10.0 * c, 10.0 * s, z],
                ],
                weights: Some(vec![1.0, c, 1.0]),
            },
            range: [0.0, 1.0],
            ends,
            tolerance_mm: 0.0,
        };
        let line = |a: usize, b: usize| SkinEdge {
            curve: SkinCurve {
                degree: 1,
                knots: vec![0.0, 0.0, 1.0, 1.0],
                controls: vec![corner[a], corner[b]],
                weights: None,
            },
            range: [0.0, 1.0],
            ends: [n + a, n + b],
            tolerance_mm: 0.0,
        };
        skin.edges.extend([
            arc(8.0, [n, n + 1]),
            arc(12.0, [n + 2, n + 3]),
            line(0, 2),
            line(1, 3),
        ]);
        skin.faces[0].loops.push(
            [(4, true), (3, true), (5, false), (2, false)]
                .map(usage)
                .to_vec(),
        );
    }
    skin
}

/// The same skin after a map of its points.
fn map_points(mut s: Skin, f: impl Fn([f64; 3]) -> [f64; 3]) -> Skin {
    for p in s
        .vertices
        .iter_mut()
        .map(|v| &mut v.point)
        .chain(s.edges.iter_mut().flat_map(|e| e.curve.controls.iter_mut()))
        .chain(
            s.faces
                .iter_mut()
                .flat_map(|f| f.surface.controls.iter_mut().flatten()),
        )
    {
        *p = f(*p);
    }
    s
}

/// The same skin with the parameters of its surfaces in the other order.
fn swapped(mut skin: Skin) -> Skin {
    fn turn<T: Copy>(rows: &[Vec<T>]) -> Vec<Vec<T>> {
        let row = |j: usize| rows.iter().map(|r| r[j]).collect();
        (0..rows[0].len()).map(row).collect()
    }
    for face in &mut skin.faces {
        let s = &mut face.surface;
        s.controls = turn(&s.controls);
        s.weights = s.weights.as_deref().map(turn);
        s.degrees.swap(0, 1);
        s.knots.swap(0, 1);
        face.same = !face.same;
    }
    skin
}

/// A tube closes on itself whether an edge says so or not.
#[test]
fn a_tube_needs_no_edge_where_it_closes() {
    let skin = seamless(0, false);
    moved(&skin, 1.0);
    moved(&skin, -5.0);
    assert_eq!(stopped(&skin, -11.0).why, WallStop::Curve);
}

/// A small plate half a millimetre inside the tube stops a wall of one
/// wherever it is, also where a window crosses the line where the tube closes.
#[test]
fn a_window_across_the_closing_line_hides_nothing() {
    let plate = |degrees: f64, z: f64| {
        let (s, c) = degrees.to_radians().sin_cos();
        map_points(flat([-0.5, 0.0], [0.5, 0.0]), move |p| {
            [
                9.5 * c - s * p[0],
                9.5 * s + c * p[0],
                z - 1.0 + p[1] / 10.0,
            ]
        })
    };
    for start in [0, 2] {
        let tube = seamless(start, true);
        moved(&tube, -1.0);
        for (degrees, z) in [(180.0, 16.0), (100.0, 16.0), (260.0, 3.0), (45.0, 10.0)] {
            let skin = both(tube.clone(), plate(degrees, z));
            for skin in [swapped(skin.clone()), skin] {
                let limit = stopped(&skin, -1.0);
                assert_eq!(limit.why, WallStop::Meets);
                assert!(limit.largest_mm.is_none_or(|most| most <= 0.25));
            }
        }
    }
}

/// Face b's edge `own` becomes face a's edge `shared`.
fn sewn(a: Skin, b: Skin, shared: usize, own: usize) -> Skin {
    let first = a.edges.len();
    let mut out = both(a, b);
    let gone = first + own;
    let ends_gone = out.edges[gone].ends;
    let ends_kept = out.edges[shared].ends;
    // Match the ends by the nearer point.
    let point = |k: usize| out.vertices[k].point;
    let far = |p: [f64; 3], q: [f64; 3]| (0..3).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>();
    let map: Vec<(usize, usize)> = ends_gone
        .iter()
        .map(|g| {
            let to = if far(point(*g), point(ends_kept[0])) < far(point(*g), point(ends_kept[1])) {
                ends_kept[0]
            } else {
                ends_kept[1]
            };
            (*g, to)
        })
        .collect();
    for edge in &mut out.edges {
        for end in &mut edge.ends {
            if let Some((_, to)) = map.iter().find(|(g, _)| g == end) {
                *end = *to;
            }
        }
    }
    out.edges.remove(gone);
    for face in &mut out.faces {
        for used in face.loops.iter_mut().flatten() {
            if used.edge == gone {
                used.edge = shared;
            } else if used.edge > gone {
                used.edge -= 1;
            }
        }
    }
    out
}

/// One cylinder in two faces with a common ruling, one of them short. Their
/// borders end on each other there and are no crease.
#[test]
fn short_borders_that_meet_end_to_end_are_smooth() {
    let patch = |r: f64, from: f64, turn: f64| {
        let k = 4.0 / 3.0 * (turn.to_radians() / 4.0).tan() * r;
        let at = |degrees: f64| {
            let (s, c) = degrees.to_radians().sin_cos();
            ([r * s, r * c - r], [k * c, -k * s])
        };
        let ((p, t), (q, u)) = (at(from), at(from + turn));
        let row = [p, [p[0] + t[0], p[1] + t[1]], [q[0] - u[0], q[1] - u[1]], q];
        sheet(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &row, 3.0)
    };
    for (r, turn) in [(0.2, 29.0), (0.4, 14.0), (1.0, 5.0), (0.2, 90.0)] {
        let skin = sewn(patch(r, 0.0, 60.0), patch(r, 60.0, turn), 1, 3);
        moved(&skin, 0.5);
        moved(&skin, -0.4 * r);
    }
}

/// A strip a hundredth wide between a border and a rounding is no obstacle,
/// and none to the rounding's own limit.
#[test]
fn a_narrow_strip_by_a_rounding_moves_with_it() {
    let k = 0.552_284_749_83 * 2.0;
    let row = [[10.0, 0.0], [10.0 + k, 0.0], [12.0, k - 2.0], [12.0, -2.0]];
    let round = sheet(&[0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0], &row, 20.0);
    for wide in [0.2, 0.01] {
        let skin = sewn(flat([10.0 - wide, 0.0], [10.0, 0.0]), round.clone(), 1, 3);
        for d in [-0.5, 0.5, -1.7, 1.7] {
            moved(&skin, d);
        }
        let tight = [-2.2, 2.2].map(|d| {
            let answer = move_skin(&skin, d, SkinOptions::default(), &mut Decider::default());
            match answer {
                Ok(_) => false,
                Err(SkinRefusal::TooFar(limit)) => {
                    assert_eq!(limit.why, WallStop::Curve);
                    assert!(
                        limit
                            .largest_mm
                            .is_none_or(|most| (1.7..2.0).contains(&most))
                    );
                    true
                }
                Err(other) => panic!("{wide} {d}: {}", Refusal::from(other)),
            }
        });
        assert!(tight[0] != tight[1], "one side has the radius");
    }
}

/// Two sheets that face the same way and end on one line from the same side
/// lie over each other. That is no way to go on.
#[test]
fn sheets_over_each_other_are_not_one() {
    let knots = [0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    for height in [0.2, 1.0] {
        let under = flat([0.0, 0.0], [10.0, 0.0]);
        let over = sheet(
            &knots,
            &[[0.0, height], [3.0, height], [7.0, 0.0], [10.0, 0.0]],
            20.0,
        );
        for d in [-0.6, 0.6, 2.0] {
            let own = both(under.clone(), over.clone());
            assert!(matches!(refused(&own, d), SkinRefusal::TooFar(_)));
            let common = sewn(under.clone(), over.clone(), 1, 1);
            assert!(matches!(refused(&common, d), SkinRefusal::Other(_)));
        }
    }
}

/// Two tangent faces a hundredth apart at their edge, which says so, take a
/// wall that is thicker than twice that.
#[test]
fn a_loose_edge_is_let_be() {
    let (one, next) = (
        flat([0.0, 0.0], [10.0, 0.0]),
        flat([10.0, 0.01], [20.0, 0.01]),
    );
    let mut skin = sewn(one, next, 1, 3);
    skin.edges[1].tolerance_mm = 0.011;
    for d in [0.02, 0.04, 0.4, -0.4] {
        moved(&skin, d);
    }
}

/// Input that is no skin is told so.
#[test]
fn a_bad_edge_is_no_answer() {
    let base = flat([0.0, 0.0], [10.0, 0.0]);
    let mut unused = base.clone();
    unused.edges.push(base.edges[1].clone());
    let mut empty = base.clone();
    empty.edges[1].curve.controls[0][2] = f64::NAN;
    let mut loose = base.clone();
    loose.edges[0].tolerance_mm = f64::NAN;
    let mut lost = base;
    lost.vertices[0].point[0] = f64::NAN;
    for skin in [unused, empty, loose, lost] {
        let SkinRefusal::Other(refusal) = refused(&skin, 1.0) else {
            panic!("a wall for a skin that is none");
        };
        assert_eq!(refusal.code, "surface-body.skin-malformed");
    }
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
