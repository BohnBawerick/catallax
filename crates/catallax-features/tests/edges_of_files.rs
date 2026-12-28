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
/// from where the curve starts.
fn rod_with_an_open_rim(at: usize) -> Vec<u8> {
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
    let corner = file.vertex(on_rod(at as f64 * step, 10.0));
    let high = file.edge(corner, corner, curve);
    let low = file.rim(0.0, RADIUS);
    let wall = file.on("CYLINDRICAL_SURFACE", [[0.0; 3], Z, X], "5.");
    let base = file.on("PLANE", [[0.0; 3], DOWN, X], "");
    let top = file.on("PLANE", [[0.0, 0.0, 10.0], Z, X], "");
    let faces = [
        file.face(wall, &[vec![(low, true)], vec![(high, false)]], true),
        file.face(base, &[vec![(low, false)]], true),
        file.face(top, &[vec![(high, true)]], true),
    ];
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

/// Drills the rod through beside its axis and publishes it. Returns the volume.
fn drilled(name: &str, bytes: &[u8], high: f64) -> f64 {
    let dec = &mut Decider::default();
    let id = StepId::new("part").unwrap();
    let sha256 = catallax_import::sha256_hex(bytes);
    let opened = open_step(bytes, &sha256, &id, Default::default(), dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let rod =
        EditSolid::of_opened(&opened, &id, None, dec).unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let band = DrillBand {
        depth: [-1.0, high + 1.0],
        radius: [1.0; 2],
        wall: Vec::new(),
        end: Vec::new(),
    };
    let drill = EditSolid::drill([2.0, 0.5, high], [0.0, 0.0, -1.0], &[band], &[]).unwrap();
    let made = rod
        .boolean(&drill, BooleanKind::Subtract, dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    let written = made
        .publish(dec)
        .unwrap_or_else(|e| panic!("{name}: {e:?}"));
    assert!(written.tolerance_mm.to_f64_nearest() < 1e-3, "{name}");
    let back = EditSolid::of_opened(&written.opened, &id, None, dec).unwrap();
    let step = 0.05;
    let at = |k: i32| (f64::from(k) + 0.437) * step;
    let lines: Vec<_> = (-101..101)
        .flat_map(|i| (-101..101).map(move |j| [[at(i), at(j), -1.0], [0.0, 0.0, 1.0]]))
        .collect();
    let spans = back.spans_inside(&lines, dec).unwrap();
    let long: f64 = spans.iter().flatten().flatten().map(|[a, b]| b - a).sum();
    long * step * step
}

#[test]
fn a_rim_whose_knots_run_past_its_ends_stays_where_it_is() {
    for at in [0, 7, 33] {
        let name = format!("a corner {at} steps on");
        let volume = drilled(&name, &rod_with_an_open_rim(at), 10.0);
        let expected = 240.0 * PI;
        assert!(
            (volume / expected - 1.0).abs() < 2e-3,
            "{name}: {volume}, not {expected}"
        );
    }
}

#[test]
fn an_edge_may_go_round_its_face_many_times() {
    for turns in [3, 20, 40] {
        let name = format!("{turns} turns");
        let volume = drilled(&name, &rod_in_strips(turns), 20.0);
        let expected = 480.0 * PI;
        assert!(
            (volume / expected - 1.0).abs() < 2e-3,
            "{name}: {volume}, not {expected}"
        );
    }
}
