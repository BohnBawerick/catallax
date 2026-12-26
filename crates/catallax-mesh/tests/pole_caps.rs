//! Balls cut by a flat whose rim passes through a pole of the ball or beside
//! it, drawn by both ways an approximate part is, and again from the file each is
//! saved as. Wedges of a ball, whose edges end at both poles.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::admission::import_step;
use catallax_import::tolerant::opened::{self, BodyView};
use catallax_mesh::{PreviewMesh, PreviewOptions, preview_step, preview_tolerant_body};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use std::f64::consts::PI;
use step_file::{DOWN, File, P, X, Z};

const RADIUS: f64 = 10.;
const HEIGHT: f64 = 8.;

fn cross(a: P, b: P) -> P {
    std::array::from_fn(|k| {
        let (i, j) = ((k + 1) % 3, (k + 2) % 3);
        a[i] * b[j] - a[j] * b[i]
    })
}

/// How a file writes the ball's surface: as itself, alone or with a point that
/// closes the larger part, swept from half a circle or from a whole one, which
/// goes over it twice, or as a spline, which does not say that it closes.
#[derive(Clone, Copy, Debug)]
enum Ball {
    Sphere,
    Closed,
    Spline,
    HalfCircle,
    WholeCircle(f64),
}

/// The part of the ball above the flat, or below it. Its axis leans by `tilt`,
/// and its rim starts at `start` in `arcs` parts.
fn cut_ball(tilt: f64, start: f64, arcs: usize, above: bool, ball: Ball) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let axis = [
        tilt.sin() * 0.7f64.cos(),
        tilt.sin() * 0.7f64.sin(),
        tilt.cos(),
    ];
    let across = cross(axis, [0.3, 0.5, 0.1]);
    let length = across.iter().map(|c| c * c).sum::<f64>().sqrt();
    let across = across.map(|c| c / length);
    // A sweep of a circle whose first point is so far round it from the equator.
    let sweep = |f: &mut File, first: f64, half: bool| {
        let normal = cross(across, axis);
        let reference = std::array::from_fn(|k| first.cos() * across[k] + first.sin() * axis[k]);
        let mut profile = f.on("CIRCLE", [[0.; 3], normal, reference], "10.");
        if half {
            profile = f.add(format!(
                "TRIMMED_CURVE('',#{profile},(PARAMETER_VALUE({:?})),(PARAMETER_VALUE({:?})),.T.,.PARAMETER.)",
                -PI / 2. - first,
                PI / 2. - first
            ));
        }
        let (at, up) = (f.point([0.; 3]), f.direction(axis));
        let turn = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
        f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{turn})"))
    };
    // The pole inside the larger part, or either where the rim is on one.
    let pole = if RADIUS * tilt.cos() < HEIGHT {
        RADIUS
    } else {
        -RADIUS
    };
    let point =
        (!above && matches!(ball, Ball::Closed | Ball::Spline)).then(|| axis.map(|c| c * pole));
    let ball = match ball {
        Ball::Spline => spline_ball(&mut f, [across, cross(axis, across), axis]),
        Ball::Sphere | Ball::Closed => f.on("SPHERICAL_SURFACE", [[0.; 3], axis, across], "10."),
        Ball::HalfCircle => sweep(&mut f, 0., true),
        Ball::WholeCircle(first) => sweep(&mut f, first, false),
    };
    let rim = (RADIUS * RADIUS - HEIGHT * HEIGHT).sqrt();
    let circle = f.on("CIRCLE", [[0., 0., HEIGHT], Z, X], &format!("{rim:?}"));
    let points: Vec<usize> = (0..arcs)
        .map(|i| {
            let angle = start + 2. * PI * i as f64 / arcs as f64;
            f.vertex([rim * angle.cos(), rim * angle.sin(), HEIGHT])
        })
        .collect();
    let edges: Vec<usize> = (0..arcs)
        .map(|i| f.edge(points[i], points[(i + 1) % arcs], circle))
        .collect();
    let forward = edges.iter().map(|&edge| (edge, true)).collect();
    let back = edges.iter().rev().map(|&edge| (edge, false)).collect();
    let flat = f.on(
        "PLANE",
        [[0., 0., HEIGHT], if above { DOWN } else { Z }, X],
        "",
    );
    let (round, flat_ring) = if above {
        (forward, back)
    } else {
        (back, forward)
    };
    let faces = [
        f.face_closed(ball, &[round], point, true),
        f.face(flat, &[flat_ring], true),
    ];
    let depth = RADIUS - HEIGHT;
    let cap = PI * depth * depth * (3. * RADIUS - depth) / 3.;
    let whole = 4. * PI * RADIUS.powi(3) / 3.;
    (f.solid(&faces), if above { cap } else { whole - cap })
}

/// The ball as a rational spline of degree two each way, once round its axis and
/// from pole to pole.
fn spline_ball(f: &mut File, [x, y, z]: [P; 3]) -> usize {
    // A corner of the square round a circle at every other eighth of a turn.
    let place = |eighth: i32| {
        let (sin, cos) = (PI / 4. * f64::from(eighth)).sin_cos();
        let (out, weight) = if eighth % 2 == 0 {
            (1., 1.)
        } else {
            (2f64.sqrt(), 0.5f64.sqrt())
        };
        (out * cos, out * sin, weight)
    };
    let (mut rows, mut weights) = (Vec::new(), Vec::new());
    for round in 0..9 {
        let (a, b, across) = place(round);
        let (mut row, mut row_weights) = (Vec::new(), Vec::new());
        for up in -2..=2 {
            let (out, height, along) = place(up);
            let at = |k: usize| RADIUS * (out * (a * x[k] + b * y[k]) + height * z[k]);
            row.push(format!("#{}", f.point(std::array::from_fn(at))));
            row_weights.push(format!("{:?}", across * along));
        }
        rows.push(format!("({})", row.join(",")));
        weights.push(format!("({})", row_weights.join(",")));
    }
    f.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(3,2,3),(0.,0.25,0.5,0.75,1.),(0.,0.5,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ))
}

fn volume(preview: &PreviewMesh<String, String>) -> f64 {
    let triangles = preview.triangles.iter();
    triangles
        .map(|triangle| {
            let [a, b, c] = triangle.vertices.map(|index| preview.positions[index]);
            (0..3).map(|k| a[k] * cross(b, c)[k]).sum::<f64>() / 6.
        })
        .sum()
}

fn options() -> PreviewOptions {
    PreviewOptions {
        chord_tolerance: Rational::parse("0.01").unwrap(),
        angular_deviation: None,
        max_vertices: 100_000,
    }
}

/// The volume of the solid as it opens, drawn, and the bytes it is saved as. An
/// exact one is not asked.
fn opened(source: &[u8]) -> Result<Option<(f64, Vec<u8>)>, String> {
    let dec = &mut Decider::default();
    let step = StepId::new("cap").unwrap();
    let opened = with_operation_budget(20_000_000, || {
        opened::open_step(source, &sha256_hex(source), &step, Default::default(), dec)
    })
    .0
    .unwrap();
    match opened.body(0) {
        Some(BodyView::Certified { .. }) => Ok(None),
        Some(BodyView::Tolerant { import, body }) => {
            let drawn = preview_tolerant_body(import, body, &options(), dec)
                .map_err(|refusal| format!("{refusal:?}"))?;
            if !drawn.omitted.is_empty() {
                return Err(format!("{:?}", drawn.omitted));
            }
            let saved = import
                .export_body(body, dec)
                .map_err(|refusal| format!("{refusal:?}"))?;
            Ok(Some((volume(&drawn), saved.into_bytes())))
        }
        _ => Err(format!("{:?}", opened.first_refusal())),
    }
}

#[test]
fn a_ball_cut_through_a_pole_or_beside_it_is_drawn_whole() {
    let lean = (HEIGHT / RADIUS).acos();
    let mut wrong = Vec::new();
    for off in [0., 1e-9, 1e-6, -1e-6, 1e-4, -1e-4, 1e-3, -1e-2] {
        for (start, arcs, above) in [
            (0.2, 1, true),
            (0.7, 1, true),
            (0.2, 2, true),
            (2., 1, false),
        ] {
            for ball in [
                Ball::Sphere,
                Ball::Closed,
                Ball::Spline,
                Ball::HalfCircle,
                Ball::WholeCircle(0.),
                Ball::WholeCircle(1.3),
                Ball::WholeCircle(PI / 2.),
            ] {
                let (source, truth) = cut_ball(lean + off, start, arcs, above, ball);
                let mut check = |way: &str, found: Result<Option<f64>, String>| {
                    let right = |volume: f64| (volume / truth - 1.).abs() < 0.012;
                    if !matches!(found, Ok(found) if found.is_none_or(right)) {
                        wrong.push(format!(
                            "{way} off {off} start {start} arcs {arcs} above {above} {ball:?}: {found:?}, not {truth}"
                        ));
                    }
                };
                let mut file = Some(source.clone());
                for way in ["opened", "opened from its own saved file"] {
                    let Some(bytes) = file.take() else { break };
                    let found = opened(&bytes).map(|found| {
                        found.map(|(volume, saved)| {
                            file = Some(saved);
                            volume
                        })
                    });
                    check(way, found);
                }
                if matches!(ball, Ball::Sphere | Ball::Closed) {
                    let drawn = preview_step(&source, &options(), &mut Decider::default());
                    let drawn = drawn.map(|step| Some(volume(&step.mesh)));
                    check(
                        "from the file",
                        drawn.map_err(|refusal| format!("{refusal:?}")),
                    );
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The part of the ball between two meridians `angle` apart. The further one is
/// in two edges. `turns` says of each edge's copy on the ball, the further lower
/// and upper one and the nearer one, how many turns off the angle it is written,
/// or that there is none.
fn wedge(angle: f64, turns: [Option<f64>; 3]) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let ball = f.on("SPHERICAL_SURFACE", [[0.; 3], Z, X], "10.");
    let (sin, cos) = angle.sin_cos();
    let [south, middle, north] = [
        [0., 0., -RADIUS],
        [RADIUS * cos, RADIUS * sin, 0.],
        [0., 0., RADIUS],
    ];
    let ends = [south, middle, north].map(|p| f.vertex(p));
    let mut meridian = |at: f64, turns: Option<f64>, from: usize, to: usize| {
        let (sin, cos) = at.sin_cos();
        let circle = [[0.; 3], [sin, -cos, 0.], [cos, sin, 0.]];
        let mut curve = f.on("CIRCLE", circle, "10.");
        if let Some(turns) = turns {
            // An edge from the southern half starts late in the circle's turn.
            let latitude = if from == 1 { 0. } else { -2. * PI };
            let start = [at + 2. * PI * turns, latitude];
            curve = f.with_copies(curve, &[(ball, start, [0., 1.])]);
        }
        f.edge(ends[from], ends[to], curve)
    };
    let low = meridian(angle, turns[0], 0, 1);
    let high = meridian(angle, turns[1], 1, 2);
    let near = meridian(0., turns[2], 0, 2);
    let axis = f.segment((ends[0], south), (ends[2], north));
    let flats = [[0., -1., 0.], [-sin, cos, 0.]].map(|out| f.on("PLANE", [[0.; 3], out, Z], ""));
    let faces = [
        f.face(
            ball,
            &[vec![(low, true), (high, true), (near, false)]],
            true,
        ),
        f.face(flats[0], &[vec![(near, true), (axis, false)]], true),
        f.face(
            flats[1],
            &[vec![(high, false), (low, false), (axis, true)]],
            true,
        ),
    ];
    (f.solid(&faces), 2. * angle * RADIUS.powi(3) / 3.)
}

/// At a pole the copies do not say how far the loop turns: each may be written on
/// a turn of its own, or not at all. The pass that measures a file and the one
/// that takes it at the tolerance it records both ask the face. The edge at each
/// pole then spans the wedge's own angle, once there and once back.
#[test]
fn a_wedge_of_a_ball_turns_at_its_poles_by_its_own_angle() {
    let mut wrong = Vec::new();
    for angle in [PI / 2., PI, 3. * PI / 2.] {
        for turns in [
            [Some(0.), Some(0.), Some(0.)],
            [None, None, None],
            [Some(0.), Some(0.), None],
            [Some(-1.), Some(-1.), None],
            [None, None, Some(-1.)],
            [Some(-1.), Some(-1.), Some(-1.)],
            [Some(0.), Some(-1.), Some(0.)],
            [Some(1.), Some(0.), Some(0.)],
            [Some(0.), Some(0.), Some(1.)],
        ] {
            let (source, truth) = wedge(angle, turns);
            let source = String::from_utf8(source).unwrap();
            let recorded = source.replace(
                "FILE_DESCRIPTION((''),",
                "FILE_DESCRIPTION(('catallax numerical approximate','catallax recorded tolerance;\
                 rounding_error_mm=0.0000001;recorded_tolerance_mm=0.00001'),",
            );
            for (source, is_recorded) in [(source, false), (recorded, true)] {
                if is_recorded && turns.contains(&None) {
                    continue;
                }
                let dec = &mut Decider::default();
                let found = with_operation_budget(20_000_000, || {
                    let bytes = source.as_bytes();
                    import_step(bytes, &sha256_hex(bytes), Default::default(), dec)
                })
                .0
                .unwrap();
                let record = found.bodies()[0].recorded_tolerance_mm();
                assert_eq!(record.is_some(), is_recorded);
                let drawn = preview_tolerant_body(&found, 0, &options(), dec).unwrap();
                let volume = volume(&drawn);
                let traces = found.evidence().native_trims.iter();
                let mut spans: Vec<f64> = traces
                    .filter(|trace| trace.edge.contains("/pole/"))
                    .map(|trace| {
                        let [from, to] = [0, trace.samples.len() - 1]
                            .map(|at| trace.samples[at].surface.parameters[0]);
                        to - from
                    })
                    .collect();
                spans.sort_by(f64::total_cmp);
                let turned = std::iter::zip(&spans, [-angle, angle])
                    .all(|(span, angle)| (span - angle).abs() < 1e-6);
                if spans.len() != 2
                    || !turned
                    || (volume / truth - 1.).abs() > 0.012
                    || !drawn.omitted.is_empty()
                {
                    wrong.push(format!(
                        "{angle} {turns:?} recorded {is_recorded}: turns {spans:?}, volume {volume}, not {truth}"
                    ));
                }
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The two ends of a rim may be written a little apart, either way round. The
/// rim is still the whole circle, and no edge of no length.
#[test]
fn a_rim_whose_ends_are_written_apart_goes_all_the_way_round() {
    for off in [1e-9, -1e-9] {
        let mut f = File::default();
        let tube = f.on("CYLINDRICAL_SURFACE", [[0.; 3], Z, X], "10.");
        let mut rim = |z: f64| {
            let ends = [0., off].map(|y| f.vertex([RADIUS, y, z]));
            let circle = f.on("CIRCLE", [[0., 0., z], Z, X], "10.");
            f.edge(ends[0], ends[1], circle)
        };
        let (low, high) = (rim(0.), rim(HEIGHT));
        let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
        let top = f.on("PLANE", [[0., 0., HEIGHT], Z, X], "");
        let faces = [
            f.face(tube, &[vec![(low, true)], vec![(high, false)]], true),
            f.face(bottom, &[vec![(low, false)]], true),
            f.face(top, &[vec![(high, true)]], true),
        ];
        let source = f.solid(&faces);
        let dec = &mut Decider::default();
        let found = import_step(&source, &sha256_hex(&source), Default::default(), dec).unwrap();
        let drawn = preview_tolerant_body(&found, 0, &options(), dec).unwrap();
        let truth = PI * RADIUS * RADIUS * HEIGHT;
        assert!((volume(&drawn) / truth - 1.).abs() < 0.012, "{off}");
        assert!(drawn.omitted.is_empty(), "{off}");
    }
}
