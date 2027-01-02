//! Steps on parts whose edges are written as splines in ways that public files
//! use: a closed rim whose knots run on past its ends, and edges that go round
//! their face many times, as those of a thread do. Each part is a plain rod, so
//! every volume is known.

use catallax_import::tolerant::{
    edit::{BooleanKind, DrillBand, EditSolid},
    opened::open_step,
};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::{PI, TAU};

#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;
use step_file::{DOWN, File, X, Z};

const RADIUS: f64 = 5.0;

fn on_rod(angle: f64, z: f64) -> [f64; 3] {
    let (sin, cos) = angle.sin_cos();
    [RADIUS * cos, RADIUS * sin, z]
}

fn cubic(file: &mut File, controls: &[[f64; 3]], knots: &[(usize, f64)], closed: bool) -> usize {
    let controls: Vec<String> = controls
        .iter()
        .map(|p| format!("#{}", file.point(*p)))
        .collect();
    let times: Vec<String> = knots.iter().map(|(n, _)| n.to_string()).collect();
    let values: Vec<String> = knots.iter().map(|(_, t)| format!("{t:?}")).collect();
    file.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,{},.F.,({}),({}),.UNSPECIFIED.)",
        controls.join(","),
        step_file::flag(closed),
        times.join(","),
        values.join(",")
    ))
}

/// A rod 10 high whose upper rim is a closed cubic on evenly spaced single
/// knots. None of its controls is on it. The rim's corner is `at` steps round
/// from where the curve starts. With `split` it has a second corner, that many
/// steps further on, and two edges.
fn rod_with_an_open_rim(at: usize, split: Option<usize>) -> Vec<u8> {
    const STEPS: usize = 48;
    let mut file = File::default();
    let step = TAU / STEPS as f64;
    // At a knot the curve is a sixth of the way from its middle control to
    // each of the two beside it.
    let out = 6.0 / (4.0 + 2.0 * step.cos());
    let controls: Vec<[f64; 3]> = (0..STEPS + 3)
        .map(|i| {
            let p = on_rod((i as f64 - 1.0) * step, 10.0);
            [out * p[0], out * p[1], p[2]]
        })
        .collect();
    let knots: Vec<(usize, f64)> = (0..STEPS + 7).map(|i| (1, i as f64 - 3.0)).collect();
    let curve = cubic(&mut file, &controls, &knots, true);
    let corners: Vec<usize> = std::iter::once(at)
        .chain(split.map(|on| at + on))
        .map(|k| file.vertex(on_rod(k as f64 * step, 10.0)))
        .collect();
    let high: Vec<usize> = (0..corners.len())
        .map(|k| file.edge(corners[k], corners[(k + 1) % corners.len()], curve))
        .collect();
    let ring = |with: bool| {
        let mut uses: Vec<_> = high.iter().map(|edge| (*edge, with)).collect();
        if !with {
            uses.reverse();
        }
        uses
    };
    let low = file.rim(0.0, RADIUS);
    let wall = file.on("CYLINDRICAL_SURFACE", [[0.0; 3], Z, X], "5.");
    let base = file.on("PLANE", [[0.0; 3], DOWN, X], "");
    let top = file.on("PLANE", [[0.0, 0.0, 10.0], Z, X], "");
    let faces = [
        file.face(wall, &[vec![(low, true)], ring(false)], true),
        file.face(base, &[vec![(low, false)]], true),
        file.face(top, &[ring(true)], true),
    ];
    file.solid(&faces)
}

/// A dome of radius 5 in two halves that meet at its top. The edges between them
/// are circles that pass the axis of the surface by `off`. The surface is one of
/// revolution, or a spline whose first row is drawn together at the top.
fn dome(off: f64, spline: bool) -> Vec<u8> {
    let mut file = File::default();
    let reach = 4.0 / 3.0 * (PI / 8.0).tan() * RADIUS;
    let quarter = [
        [0.0, 0.0, RADIUS],
        [reach, 0.0, RADIUS],
        [RADIUS, 0.0, reach],
        [RADIUS, 0.0, 0.0],
    ];
    let profile = cubic(&mut file, &quarter, &[(4, 0.0), (4, 1.0)], false);
    let (origin, way) = (file.point([0.0; 3]), file.direction(Z));
    let axis = file.add(format!("AXIS1_PLACEMENT('',#{origin},#{way})"));
    let shell = if spline {
        let part = reach / RADIUS;
        let round = [
            [1.0, 0.0],
            [1.0, part],
            [part, 1.0],
            [0.0, 1.0],
            [-part, 1.0],
            [-1.0, part],
            [-1.0, 0.0],
            [-1.0, -part],
            [-part, -1.0],
            [0.0, -1.0],
            [part, -1.0],
            [1.0, -part],
            [1.0, 0.0],
        ];
        let rows: Vec<String> = quarter
            .iter()
            .map(|[r, _, z]| {
                let row = round.map(|[x, y]| format!("#{}", file.point([r * x, r * y, *z])));
                format!("({})", row.join(","))
            })
            .collect();
        file.add(format!(
            "B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({}),.UNSPECIFIED.,.F.,.T.,.F.,(4,4),(4,3,3,3,4),(0.,1.),(0.,1.,2.,3.,4.),.UNSPECIFIED.)",
            rows.join(",")
        ))
    } else {
        file.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
    };
    let top = file.vertex([0.0, off, RADIUS]);
    let feet = [1.0, -1.0].map(|side| file.vertex([side * RADIUS, 0.0, 0.0]));
    let ribs = [0, 1].map(|k| {
        let about = [0.0, [1.0, -1.0][k], 0.0];
        let curve = file.on("CIRCLE", [[0.0, off, 0.0], about, Z], "5.");
        file.edge(top, feet[k], curve)
    });
    let rims = [0, 1].map(|k| {
        let circle = file.on("CIRCLE", [[0.0; 3], Z, X], "5.");
        file.edge(feet[k], feet[1 - k], circle)
    });
    let base = file.on("PLANE", [[0.0; 3], DOWN, X], "");
    let half = |k: usize| vec![(ribs[k], true), (rims[k], true), (ribs[1 - k], false)];
    let faces = [
        file.face(shell, &[half(0)], spline),
        file.face(shell, &[half(1)], spline),
        file.face(base, &[vec![(rims[1], false), (rims[0], false)]], true),
    ];
    file.solid(&faces)
}

/// A block 20 by 20 whose top is one face with a crease along its middle, from
/// 15 high at the sides to 10. The edge at the front misses the bottom of the
/// crease by a ten thousandth.
fn block_with_a_crease() -> Vec<u8> {
    let mut file = File::default();
    let rows: Vec<String> = [(-10.0, 15.0), (0.0, 10.0), (10.0, 15.0)]
        .iter()
        .map(|(x, z)| {
            let ends = [0.0, 20.0].map(|y| format!("#{}", file.point([*x, y, *z])));
            format!("({})", ends.join(","))
        })
        .collect();
    let top = file.add(format!(
        "B_SPLINE_SURFACE_WITH_KNOTS('',1,1,({}),.UNSPECIFIED.,.F.,.F.,.F.,(2,1,2),(2,2),(0.,1.,2.),(0.,1.),.UNSPECIFIED.)",
        rows.join(",")
    ));
    block_under(file, top, 15.0, [10.0001, 10.0])
}

/// A block 20 by 20 under a given top, with the height of its corners and of the
/// middles of its front and back edges.
fn block_under(mut file: File, top: usize, high: f64, middles: [f64; 2]) -> Vec<u8> {
    let at = |x: f64, y: f64, z: f64| [x, y, z];
    let polyline = |file: &mut File, points: [[f64; 3]; 3]| {
        let ids: Vec<String> = points
            .iter()
            .map(|p| format!("#{}", file.point(*p)))
            .collect();
        file.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,1.,2.),.UNSPECIFIED.)",
            ids.join(",")
        ))
    };
    let corners: Vec<(usize, [f64; 3])> = (0..8)
        .map(|i| {
            let p = at(
                if i & 1 == 0 { -10.0 } else { 10.0 },
                if i & 2 == 0 { 0.0 } else { 20.0 },
                if i & 4 == 0 { 0.0 } else { high },
            );
            (file.vertex(p), p)
        })
        .collect();
    let mut straight = |a: usize, b: usize| file.segment(corners[a], corners[b]);
    let low = [
        straight(0, 1),
        straight(1, 3),
        straight(3, 2),
        straight(2, 0),
    ];
    let up = [0, 1, 3, 2].map(|k| straight(k, k + 4));
    let sides = [straight(5, 7), straight(6, 4)];
    let front = polyline(
        &mut file,
        [corners[4].1, at(0.0, 0.0, middles[0]), corners[5].1],
    );
    let front = file.edge(corners[4].0, corners[5].0, front);
    let back = polyline(
        &mut file,
        [corners[7].1, at(0.0, 20.0, middles[1]), corners[6].1],
    );
    let back = file.edge(corners[7].0, corners[6].0, back);
    let high = [front, sides[0], back, sides[1]];
    let planes = [
        ([0.0, 0.0, 0.0], [0.0, -1.0, 0.0], X),
        ([10.0, 0.0, 0.0], X, [0.0, 1.0, 0.0]),
        ([0.0, 20.0, 0.0], [0.0, 1.0, 0.0], X),
        ([-10.0, 0.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0]),
    ];
    let mut faces: Vec<usize> = (0..4)
        .map(|k| {
            let (origin, normal, reference) = planes[k];
            let plane = file.on("PLANE", [origin, normal, reference], "");
            let next = (k + 1) % 4;
            let ring = vec![
                (low[k], true),
                (up[next], true),
                (high[k], false),
                (up[k], false),
            ];
            file.face(plane, &[ring], true)
        })
        .collect();
    let base = file.on("PLANE", [[0.0; 3], DOWN, X], "");
    faces.push(file.face(
        base,
        &[low.iter().rev().map(|e| (*e, false)).collect()],
        true,
    ));
    faces.push(file.face(top, &[high.iter().map(|e| (*e, true)).collect()], true));
    file.solid(&faces)
}

/// A rod 20 high whose wall is two strips, each going round it `turns` times.
fn rod_in_strips(turns: usize) -> Vec<u8> {
    const HIGH: f64 = 20.0;
    const PIECES: usize = 8;
    let mut file = File::default();
    let count = PIECES * turns;
    let step = TAU / PIECES as f64;
    let reach = 4.0 / 3.0 * (step / 4.0).tan();
    let rise = HIGH / count as f64;
    let mut ends = Vec::new();
    let mut winding = Vec::new();
    for start in [0.0, PI] {
        let mut controls = vec![on_rod(start, 0.0)];
        for i in 0..count {
            let (from, to) = (start + i as f64 * step, start + (i + 1) as f64 * step);
            let z = i as f64 * rise;
            let (a, b) = (on_rod(from, z), on_rod(to, z + rise));
            controls.push([a[0] - reach * a[1], a[1] + reach * a[0], z + rise / 3.0]);
            controls.push([b[0] + reach * b[1], b[1] - reach * b[0], z + rise / 1.5]);
            controls.push(b);
        }
        let knots: Vec<(usize, f64)> = (0..=count)
            .map(|i| (if i == 0 || i == count { 4 } else { 3 }, i as f64))
            .collect();
        let curve = cubic(&mut file, &controls, &knots, false);
        let [low, high] = [0.0, HIGH].map(|z| file.vertex(on_rod(start, z)));
        winding.push(file.edge(low, high, curve));
        ends.push([low, high]);
    }
    let rims = [0, 1].map(|k| {
        let circle = file.on("CIRCLE", [[0.0, 0.0, k as f64 * HIGH], Z, X], "5.");
        [
            file.edge(ends[0][k], ends[1][k], circle),
            file.edge(ends[1][k], ends[0][k], circle),
        ]
    });
    let wall = file.on("CYLINDRICAL_SURFACE", [[0.0; 3], Z, X], "5.");
    let base = file.on("PLANE", [[0.0; 3], DOWN, X], "");
    let top = file.on("PLANE", [[0.0, 0.0, HIGH], Z, X], "");
    let strip = |k: usize| {
        vec![
            (rims[0][k], true),
            (winding[1 - k], true),
            (rims[1][k], false),
            (winding[k], false),
        ]
    };
    let faces = [
        file.face(wall, &[strip(0)], true),
        file.face(wall, &[strip(1)], true),
        file.face(
            base,
            &[vec![(rims[0][1], false), (rims[0][0], false)]],
            true,
        ),
        file.face(top, &[vec![(rims[1][0], true), (rims[1][1], true)]], true),
    ];
    file.solid(&faces)
}

/// Drills the part through with a drill of radius 1 and publishes it. Returns the
/// volume.
fn drilled(name: &str, bytes: &[u8], from: [f64; 3], way: [f64; 3]) -> f64 {
    let dec = &mut Decider::default();
    let id = StepId::new("part").unwrap();
    let sha256 = catallax_import::sha256_hex(bytes);
    let opened = open_step(bytes, &sha256, &id, Default::default(), dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let rod =
        EditSolid::of_opened(&opened, &id, None, dec).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let band = DrillBand {
        depth: [-1.0, 41.0],
        radius: [1.0; 2],
        wall: Vec::new(),
        end: Vec::new(),
    };
    let drill = EditSolid::drill(from, way, &[band], &[]).unwrap();
    let made = rod
        .boolean(&drill, BooleanKind::Subtract, dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let written = made
        .publish(dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(written.tolerance_mm.to_f64_nearest() < 5e-3, "{name}");
    let back = EditSolid::of_opened(&written.opened, &id, None, dec).unwrap();
    let [least, most] = back.bounds(dec).unwrap();
    let step = [0, 1].map(|i| (most[i] - least[i]) / 200.0);
    let at = |i: usize, k: i32| least[i] + (f64::from(k) + 0.437) * step[i];
    let lines: Vec<_> = (0..200)
        .flat_map(|i| (0..200).map(move |j| (i, j)))
        .map(|(i, j)| [[at(0, i), at(1, j), least[2] - 1.0], [0.0, 0.0, 1.0]])
        .collect();
    let spans = back.spans_inside(&lines, dec).unwrap();
    let long: f64 = spans.iter().flatten().flatten().map(|[a, b]| b - a).sum();
    long * step[0] * step[1]
}

fn known(name: &str, bytes: &[u8], [x, y]: [f64; 2], high: f64, expected: f64) {
    let volume = drilled(name, bytes, [x, y, high], DOWN);
    near(name, volume, expected);
}

fn near(name: &str, volume: f64, expected: f64) {
    assert!(
        (volume / expected - 1.0).abs() < 3e-3,
        "{name}: {volume}, not {expected}"
    );
}

#[test]
fn a_rim_whose_knots_run_past_its_ends_stays_where_it_is() {
    for (at, split) in [
        (0, None),
        (7, None),
        (33, None),
        (0, Some(15)),
        (7, Some(41)),
        (33, Some(20)),
    ] {
        let name = format!("a corner {at} steps on, and {split:?}");
        let bytes = rod_with_an_open_rim(at, split);
        known(&name, &bytes, [2.0, 0.5], 10.0, 240.0 * PI);
    }
}

#[test]
fn an_edge_may_go_round_its_face_many_times() {
    // The drill goes through the wall from side to side, so that the strips are
    // written anew. The rod is 2 (25 - y^2)^(1/2) thick there, less an eighth of
    // the bend of that at its middle on average.
    let hole = PI * 2.0 * (RADIUS - 1.0 / (8.0 * RADIUS) - 1.0 / (64.0 * RADIUS.powi(3)));
    for turns in [3, 20] {
        let name = format!("{turns} turns");
        let volume = drilled(
            &name,
            &rod_in_strips(turns),
            [RADIUS, 0.0, 9.7],
            [-1.0, 0.0, 0.0],
        );
        near(&name, volume, 500.0 * PI - hole);
    }
}

#[test]
fn an_edge_may_pass_the_pole_of_its_face_by_a_last_digit() {
    // Over the hole the dome is as high as at its middle, less an eighth of
    // the square of its radius over the height there, to four digits.
    let middle = (RADIUS * RADIUS - 4.25f64).sqrt();
    let bend = (RADIUS * RADIUS + middle * middle) / middle.powi(3);
    let hole = PI * (middle - bend / 8.0);
    let expected = 250.0 / 3.0 * PI - hole;
    for off in [1.5e-10, -1.5e-10, 3e-9, 1e-8] {
        for spline in [false, true] {
            let name = format!("dome, {off:e}, a spline: {spline}");
            known(&name, &dome(off, spline), [2.0, 0.5], 6.0, expected);
        }
    }
}

#[test]
fn an_edge_may_cross_a_crease_that_it_misses_by_a_little() {
    let expected = 5000.0 - 12.5 * PI;
    known(
        "crease",
        &block_with_a_crease(),
        [5.0, 10.0],
        16.0,
        expected,
    );
}

/// A block 10 by 10 by 10 whose front is two faces, parted halfway up by an edge
/// written as a bend of lines that leaves them by `off` in its middle.
fn block_parted_loosely(off: [f64; 2]) -> Vec<u8> {
    let mut file = File::default();
    let at: Vec<[f64; 3]> = [
        [0, 0, 0], [10, 0, 0], [10, 10, 0], [0, 10, 0],
        [0, 0, 10], [10, 0, 10], [10, 10, 10], [0, 10, 10],
        [0, 0, 5], [10, 0, 5],
    ]
    .iter()
    .map(|p| p.map(f64::from))
    .collect();
    let corners: Vec<(usize, [f64; 3])> = at.iter().map(|p| (file.vertex(*p), *p)).collect();
    let mut line = |a: usize, b: usize| file.segment(corners[a], corners[b]);
    let [a, b, c, d] = [line(0, 1), line(1, 2), line(2, 3), line(3, 0)];
    let [e, f, g, h] = [line(4, 5), line(5, 6), line(6, 7), line(7, 4)];
    let [i, j, k, l] = [line(0, 8), line(8, 4), line(1, 9), line(9, 5)];
    let [m, n] = [line(2, 6), line(3, 7)];
    let bend: Vec<String> = [at[8], [5.0, off[0], 5.0 + off[1]], at[9]]
        .iter()
        .map(|p| format!("#{}", file.point(*p)))
        .collect();
    let bend = file.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,(2,1,2),(0.,1.,2.),.UNSPECIFIED.)",
        bend.join(",")
    ));
    let parting = file.edge(corners[8].0, corners[9].0, bend);
    let sides = [
        ([0.0, 0.0, 0.0], DOWN, X, vec![(d, false), (c, false), (b, false), (a, false)]),
        ([0.0, 0.0, 10.0], Z, X, vec![(e, true), (f, true), (g, true), (h, true)]),
        ([0.0; 3], [0.0, -1.0, 0.0], X, vec![(a, true), (k, true), (parting, false), (i, false)]),
        ([0.0; 3], [0.0, -1.0, 0.0], X, vec![(parting, true), (l, true), (e, false), (j, false)]),
        ([10.0, 0.0, 0.0], X, [0.0, 1.0, 0.0], vec![(b, true), (m, true), (f, false), (l, false), (k, false)]),
        ([0.0, 10.0, 0.0], [0.0, 1.0, 0.0], X, vec![(c, true), (n, true), (g, false), (m, false)]),
        ([0.0; 3], [-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], vec![(d, true), (i, true), (j, true), (h, false), (n, false)]),
    ];
    let faces: Vec<usize> = sides
        .into_iter()
        .map(|(origin, normal, reference, ring)| {
            let plane = file.on("PLANE", [origin, normal, reference], "");
            file.face(plane, &[ring], true)
        })
        .collect();
    file.solid(&faces)
}

#[test]
fn a_flat_bottomed_hole_may_end_beside_a_loose_edge() {
    let dec = &mut Decider::default();
    let id = StepId::new("part").unwrap();
    // A drill of radius 2 whose axis is 1 in from the front takes this much of the
    // section of the block.
    let section = 8.0 * PI / 3.0 + 3f64.sqrt();
    let mut failed = Vec::new();
    for off in [[0.004, 0.0], [-0.004, 0.0], [0.0, 0.004], [0.0, -0.004], [0.003, 0.003]] {
        let bytes = block_parted_loosely(off);
        let sha256 = catallax_import::sha256_hex(&bytes);
        for depth in [4.997, 4.999, 5.0, 5.001, 5.003] {
            let opened = open_step(&bytes, &sha256, &id, Default::default(), dec).unwrap();
            let block = EditSolid::of_opened(&opened, &id, None, dec).unwrap();
            let band = DrillBand {
                depth: [-1.0, depth],
                radius: [2.0; 2],
                wall: Vec::new(),
                end: Vec::new(),
            };
            let drill = EditSolid::drill([5.0, 1.0, 10.0], DOWN, &[band], &[]).unwrap();
            let volume = block
                .boolean(&drill, BooleanKind::Subtract, dec)
                .and_then(|made| made.publish(dec))
                .and_then(|made| EditSolid::of_opened(&made.opened, &id, None, dec))
                .and_then(|back| back.weigh(1e-6, dec))
                .map(|weight| weight.volume.value);
            let expected = 1000.0 - section * depth;
            match volume {
                Ok(volume) if (volume - expected).abs() < 0.1 => {}
                other => failed.push(format!("{off:?} {depth}: {other:?}")),
            }
        }
    }
    assert!(failed.is_empty(), "{}", failed.join("\n"));
}
