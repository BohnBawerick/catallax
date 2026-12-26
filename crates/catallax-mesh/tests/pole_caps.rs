//! Balls cut by a flat whose rim passes through a pole of the ball or beside
//! it, drawn by both ways an approximate part is, and again from the file each is
//! saved as.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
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
