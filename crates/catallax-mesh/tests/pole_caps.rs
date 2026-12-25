//! Balls cut by a flat whose rim passes through a pole of the ball or beside
//! it, drawn by both ways an approximate part is.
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

/// The part of the ball above the flat, or below it. Its axis leans by `tilt`,
/// and its rim starts at `start` in `arcs` parts.
fn cut_ball(tilt: f64, start: f64, arcs: usize, above: bool, swept: bool) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let axis = [
        tilt.sin() * 0.7f64.cos(),
        tilt.sin() * 0.7f64.sin(),
        tilt.cos(),
    ];
    let across = cross(axis, [0.3, 0.5, 0.1]);
    let length = across.iter().map(|c| c * c).sum::<f64>().sqrt();
    let across = across.map(|c| c / length);
    let ball = if swept {
        let normal = cross(axis, across);
        let circle = f.on("CIRCLE", [[0.; 3], normal, across], "10.");
        let arc = f.add(format!(
            "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE({:?})),(PARAMETER_VALUE({:?})),.T.,.PARAMETER.)",
            -PI / 2.,
            PI / 2.
        ));
        let (at, up) = (f.point([0.; 3]), f.direction(axis));
        let turn = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
        f.add(format!("SURFACE_OF_REVOLUTION('',#{arc},#{turn})"))
    } else {
        f.on("SPHERICAL_SURFACE", [[0.; 3], axis, across], "10.")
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
        f.face(ball, &[round], true),
        f.face(flat, &[flat_ring], true),
    ];
    let depth = RADIUS - HEIGHT;
    let cap = PI * depth * depth * (3. * RADIUS - depth) / 3.;
    let whole = 4. * PI * RADIUS.powi(3) / 3.;
    (f.solid(&faces), if above { cap } else { whole - cap })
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

/// The volume of the solid as it opens, drawn. An exact one is not asked.
fn opened(source: &[u8]) -> Result<Option<f64>, String> {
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
            if drawn.omitted.is_empty() {
                Ok(Some(volume(&drawn)))
            } else {
                Err(format!("{:?}", drawn.omitted))
            }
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
            for swept in [false, true] {
                let (source, truth) = cut_ball(lean + off, start, arcs, above, swept);
                let mut check = |way: &str, found: Result<Option<f64>, String>| {
                    let right = |volume: f64| (volume / truth - 1.).abs() < 0.012;
                    if !matches!(found, Ok(found) if found.is_none_or(right)) {
                        wrong.push(format!(
                            "{way} off {off} start {start} arcs {arcs} above {above} swept {swept}: {found:?}, not {truth}"
                        ));
                    }
                };
                check("opened", opened(&source));
                if !swept {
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
