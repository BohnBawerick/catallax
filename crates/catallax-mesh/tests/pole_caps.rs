//! Balls cut by a flat whose rim passes through a pole of the ball or beside
//! it, drawn by both ways an approximate part is, and again from the file each is
//! saved as. Caps cut open from the rim to the pole, and cones split beside their
//! point. Wedges of a ball, whose edges end at both poles.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::admission::import_step;
use catallax_import::tolerant::edit::write_opened;
use catallax_import::tolerant::opened::{self, BodyView};
use catallax_mesh::{
    PreviewMesh, PreviewOptions, Triangle, preview_mesh_body, preview_step, preview_tolerant_body,
};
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

/// Whether every side of the drawn solid has one triangle on either hand.
fn whole(preview: &PreviewMesh<String, String>) -> bool {
    let mut sides = std::collections::BTreeMap::new();
    for triangle in &preview.triangles {
        let [a, b, c] = triangle.vertices;
        for side in [(a, b), (b, c), (c, a)] {
            *sides.entry(side).or_insert(0) += 1;
        }
    }
    let twins = |(&(a, b), &count): (&(usize, usize), &i32)| {
        count == 1 && sides.get(&(b, a)).is_some_and(|count| *count == 1)
    };
    preview.omitted.is_empty() && !sides.is_empty() && sides.iter().all(twins)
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
/// The volume of the picture, and the file the part is saved as or why it is not.
type Drawn = (f64, Result<Vec<u8>, &'static str>);

fn opened(source: &[u8]) -> Result<Option<Drawn>, String> {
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
            if !whole(&drawn) {
                return Err(format!("not closed, left out {:?}", drawn.omitted));
            }
            let saved = write_opened(&opened, 0, dec);
            let saved = saved.map(|saved| saved.bytes);
            Ok(Some((
                volume(&drawn),
                saved.map_err(|refusal| refusal.code),
            )))
        }
        _ => Err(format!("{:?}", opened.first_refusal())),
    }
}

#[test]
fn a_ball_cut_through_a_pole_or_beside_it_is_drawn_whole() {
    let lean = (HEIGHT / RADIUS).acos();
    let mut wrong = Vec::new();
    let mut unsaved = Vec::new();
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
                            match saved {
                                Ok(saved) => file = Some(saved),
                                Err(code) => unsaved.push(format!(
                                    "off {off} start {start} arcs {arcs} {ball:?}: {code}"
                                )),
                            }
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
    // A spline does not say that it is a ball, so it is not written with its poles
    // elsewhere. Where its rim goes through the pole that its seam ends at, or within
    // the edges' tolerance of it, the file would not say on which side the pole is.
    assert_eq!(
        unsaved,
        [
            "off 0 start 2 arcs 1 Spline: tolerant.trace",
            "off 0.000000001 start 2 arcs 1 Spline: tolerant.trace",
            "off -0.000001 start 0.2 arcs 1 Spline: tolerant.trace",
            "off -0.000001 start 0.2 arcs 2 Spline: tolerant.trace",
            "off -0.0001 start 0.2 arcs 2 Spline: tolerant.trace",
        ]
    );
}

/// The cap round a pole of the ball, whose rim passes the pole `off` inside it, as
/// other programs write it: the ball's face is cut open along a meridian from the
/// rim to the pole. `side` is where the rim comes nearest, from that meridian.
fn seamed_cap(off: f64, side: f64, spline: bool) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let lean: f64 = 0.7;
    let up = [lean.sin() * side.cos(), lean.sin() * side.sin(), lean.cos()];
    let height = RADIUS * lean.cos() - off;
    // Where the meridian over X leaves the flat.
    let from_pole = up[0].atan2(up[2]) + (height / RADIUS / up[0].hypot(up[2])).acos();
    let start = [RADIUS * from_pole.sin(), 0., RADIUS * from_pole.cos()];
    let centre = up.map(|c| c * height);
    let rim = (RADIUS * RADIUS - height * height).sqrt();
    let toward: P = std::array::from_fn(|k| (start[k] - centre[k]) / rim);
    let ball = if spline {
        spline_ball(&mut f, [X, [0., 1., 0.], Z])
    } else {
        f.on("SPHERICAL_SURFACE", [[0.; 3], Z, X], "10.")
    };
    let flat = f.on("PLANE", [centre, up.map(|c| -c), toward], "");
    let ends = [start, [0., 0., RADIUS]].map(|p| f.vertex(p));
    let circle = f.on("CIRCLE", [centre, up, toward], &format!("{rim:?}"));
    let round = f.edge(ends[0], ends[0], circle);
    let circle = f.on("CIRCLE", [[0.; 3], [0., -1., 0.], X], "10.");
    let seam = f.edge(ends[0], ends[1], circle);
    let faces = [
        f.face(
            ball,
            &[vec![(round, true), (seam, true), (seam, false)]],
            true,
        ),
        f.face(flat, &[vec![(round, false)]], true),
    ];
    let depth = RADIUS - height;
    (
        f.solid(&faces),
        PI * depth * depth * (3. * RADIUS - depth) / 3.,
    )
}

/// A number in the twelve digits other programs write.
fn written(value: f64) -> f64 {
    format!("{value:.11e}").parse().unwrap()
}

/// The cap whose flat leans by `lean` and passes a pole of the ball `off` inside it,
/// as other programs write it: the ball's part is two faces, which meet along the
/// meridian that the flat leans to. Upright, the rim ends that meridian at one pole
/// and passes close by the other.
///
/// In twelve digits, as they write it: the rim's own nearest point to a pole is then
/// next to its corner there, and not on it.
fn halved_cap(lean: f64, off: f64) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let up = [lean.sin(), 0., lean.cos()].map(written);
    let height = RADIUS * lean.cos() - off;
    let from_pole = lean + (height / RADIUS).acos();
    let start = [RADIUS * from_pole.sin(), 0., RADIUS * from_pole.cos()].map(written);
    let centre = up.map(|c| written(c * height));
    let rim = written((RADIUS * RADIUS - height * height).sqrt());
    let toward: P = std::array::from_fn(|k| written((start[k] - centre[k]) / rim));
    let ball = f.on("SPHERICAL_SURFACE", [[0.; 3], Z, X], "10.");
    let flat = f.on("PLANE", [centre, up.map(|c| -c), toward], "");
    let [low, pole] = [start, [0., 0., RADIUS]].map(|p| f.vertex(p));
    // The circle starts on the other side, half a turn from the corner.
    let away = toward.map(|c| -c);
    let circle = f.on("CIRCLE", [centre, up, away], &format!("{rim:?}"));
    let (there, back) = (f.edge(low, pole, circle), f.edge(pole, low, circle));
    let circle = f.on("CIRCLE", [[0.; 3], [0., -1., 0.], X], "10.");
    let seam = f.edge(low, pole, circle);
    let faces = [
        f.face(ball, &[vec![(there, true), (seam, false)]], true),
        f.face(ball, &[vec![(seam, true), (back, true)]], true),
        f.face(flat, &[vec![(back, false), (there, false)]], true),
    ];
    let depth = RADIUS - height;
    (
        f.solid(&faces),
        PI * depth * depth * (3. * RADIUS - depth) / 3.,
    )
}

/// The cap whose flat passes a pole of the ball `off` inside it, with a rim fitted in
/// two parts that meet at the pole. Each runs `past` the pole before it turns back to it,
/// as the fitted edges of other programs do. The rim is a chain of chords, which are no
/// more than 3e-6 mm off the ball.
fn spiked_cap(off: f64, past: f64, spline: bool) -> (Vec<u8>, f64) {
    const CHORDS: i32 = 2000;
    let mut f = File::default();
    let (lean, side) = (PI / 3., 0.4f64);
    let up = [lean.sin() * side.cos(), lean.sin() * side.sin(), lean.cos()];
    let height = RADIUS * lean.cos() - off;
    let centre = up.map(|c| c * height);
    let rim = (RADIUS * RADIUS - height * height).sqrt();
    let toward: P = std::array::from_fn(|k| [0., 0., 1.][k] - up[k] * up[2]);
    let toward = toward.map(|c| c / lean.sin());
    let across = cross(up, toward);
    let round = |angle: f64| -> P {
        let (sin, cos) = angle.sin_cos();
        std::array::from_fn(|k| centre[k] + rim * (cos * toward[k] + sin * across[k]))
    };
    let pole = [0., 0., RADIUS];
    // From the far corner, by its angle from the pole.
    let fitted = |f: &mut File, from: f64| {
        let mut places: Vec<P> = (0..CHORDS)
            .map(|i| round(from - from * f64::from(i) / f64::from(CHORDS)))
            .collect();
        places.push(round(-from.signum() * past / rim));
        places.push(pole);
        let points: Vec<String> = places.iter().map(|p| format!("#{}", f.point(*p))).collect();
        let last = points.len() - 1;
        let knots: Vec<String> = (0..=last).map(|k| format!("{k}.")).collect();
        let counts: Vec<&str> = (0..=last)
            .map(|k| if k == 0 || k == last { "2" } else { "1" })
            .collect();
        f.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,({}),({}),.UNSPECIFIED.)",
            points.join(","),
            counts.join(","),
            knots.join(",")
        ))
    };
    let curves = [fitted(&mut f, PI), fitted(&mut f, -PI)];
    let [low, top] = [round(PI), pole].map(|p| f.vertex(p));
    let [left, right] = curves.map(|curve| f.edge(low, top, curve));
    let ball = if spline {
        spline_ball(&mut f, [X, [0., 1., 0.], Z])
    } else {
        f.on("SPHERICAL_SURFACE", [[0.; 3], Z, X], "10.")
    };
    let flat = f.on("PLANE", [centre, up.map(|c| -c), toward], "");
    let faces = [
        f.face(ball, &[vec![(right, true), (left, false)]], true),
        f.face(flat, &[vec![(left, true), (right, false)]], true),
    ];
    let depth = RADIUS - height;
    (
        f.solid(&faces),
        PI * depth * depth * (3. * RADIUS - depth) / 3.,
    )
}

/// A round bar's part beyond a flat `off` from its axis, its top written as a line
/// turned about that axis. The line crosses the axis, so every place of the top has
/// a turn on either side of it.
fn turned_top(off: f64) -> (Vec<u8>, f64) {
    const TALL: f64 = 4.;
    let mut f = File::default();
    let reach = (RADIUS * RADIUS - off * off).sqrt();
    let corner = |f: &mut File, y: f64, z: f64| (f.vertex([off, y, z]), [off, y, z]);
    let [low, high] = [0., TALL].map(|z| [-reach, reach].map(|y| corner(&mut f, y, z)));
    let mut arc = |ends: [(usize, P); 2]| {
        let circle = f.on("CIRCLE", [[0., 0., ends[0].1[2]], Z, X], "10.");
        f.edge(ends[0].0, ends[1].0, circle)
    };
    let arcs = [arc(low), arc(high)];
    let chords = [low, high].map(|[from, to]| f.segment(to, from));
    let posts = [0, 1].map(|i| f.segment(low[i], high[i]));
    let (at, up) = (f.point([0., 0., TALL]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    let along = f.direction(X);
    let along = f.add(format!("VECTOR('',#{along},1.)"));
    let line = f.add(format!("LINE('',#{at},#{along})"));
    let top = f.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"));
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let side = f.on("PLANE", [[off, 0., 0.], [-1., 0., 0.], Z], "");
    let round = f.on("CYLINDRICAL_SURFACE", [[0.; 3], Z, X], "10.");
    let faces = [
        f.face(bottom, &[vec![(chords[0], false), (arcs[0], false)]], true),
        // Turned about the axis, a line that runs out from it faces down.
        f.face(top, &[vec![(arcs[1], true), (chords[1], true)]], false),
        f.face(
            round,
            &[vec![
                (arcs[0], true),
                (posts[1], true),
                (arcs[1], false),
                (posts[0], false),
            ]],
            true,
        ),
        f.face(
            side,
            &[vec![
                (chords[0], true),
                (posts[0], true),
                (chords[1], false),
                (posts[1], false),
            ]],
            true,
        ),
    ];
    let area = RADIUS * RADIUS * (off / RADIUS).acos() - off * reach;
    (f.solid(&faces), area * TALL)
}

/// A quarter of the ball, from a latitude up to the pole, its round face a spline
/// that covers no more than that face: a patch that does not turn, whose upper side
/// is one point, and its lower one too where it starts at the other pole. The loop of
/// that face begins at the pole.
fn spline_quarter(low: f64) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let half = (PI / 2. - low) / 4.;
    let quarter = PI / 4.;
    // The rows of a circle's arc: its ends, and the corner between them.
    let arc = |from: f64, half: f64| {
        [-1., 0., 1.].map(|k: f64| {
            let (out, weight) = if k == 0. {
                (1. / half.cos(), half.cos())
            } else {
                (1., 1.)
            };
            let (sin, cos) = (from + half * (k + 1.)).sin_cos();
            (out * cos, out * sin, weight)
        })
    };
    // Half a circle takes two arcs.
    let [from, over, middle] = arc(low, half);
    let [_, above, to] = arc(low + 2. * half, half);
    let rise = [from, over, middle, above, to];
    let (mut rows, mut weights) = (Vec::new(), Vec::new());
    for (a, b, across) in arc(0., quarter) {
        let (mut row, mut row_weights) = (Vec::new(), Vec::new());
        for (out, height, along) in rise {
            let at = [a * out, b * out, height].map(|c| RADIUS * c);
            row.push(format!("#{}", f.point(at)));
            row_weights.push(format!("{:?}", across * along));
        }
        rows.push(format!("({})", row.join(",")));
        weights.push(format!("({})", row_weights.join(",")));
    }
    let ball = f.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,2,({}),.UNSPECIFIED.,.F.,.F.,.F.)\
         B_SPLINE_SURFACE_WITH_KNOTS((3,3),(3,2,3),(0.,1.),(0.,0.5,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        rows.join(","),
        weights.join(",")
    ));
    let (sin, cos) = low.sin_cos();
    let (height, rim) = (RADIUS * sin, RADIUS * cos);
    let whole = low < -1.5;
    let north = (f.vertex([0., 0., RADIUS]), [0., 0., RADIUS]);
    let foot = (f.vertex([0., 0., height]), [0., 0., height]);
    let feet = if whole {
        [foot, foot]
    } else {
        [[rim, 0., height], [0., rim, height]].map(|p| (f.vertex(p), p))
    };
    let mut meridian = |x: P, foot: usize| {
        let circle = f.on("CIRCLE", [[0.; 3], cross(x, Z), x], "10.");
        f.edge(foot, north.0, circle)
    };
    let (near, far) = (meridian(X, feet[0].0), meridian(step_file::Y, feet[1].0));
    let axis = f.segment(foot, north);
    let sides = [[0., -1., 0.], [-1., 0., 0.]].map(|out| f.on("PLANE", [[0.; 3], out, Z], ""));
    let mut faces = Vec::new();
    if whole {
        faces.push(f.face(ball, &[vec![(near, false), (far, true)]], true));
        faces.push(f.face(sides[0], &[vec![(near, true), (axis, false)]], true));
        faces.push(f.face(sides[1], &[vec![(far, false), (axis, true)]], true));
    } else {
        let circle = f.on("CIRCLE", [[0., 0., height], Z, X], &format!("{rim:?}"));
        let low = f.edge(feet[0].0, feet[1].0, circle);
        let [out, back] = [(foot, feet[0]), (feet[1], foot)].map(|(a, b)| f.segment(a, b));
        let bottom = f.on("PLANE", [[0., 0., height], DOWN, X], "");
        faces.push(f.face(ball, &[vec![(near, false), (low, true), (far, true)]], true));
        faces.push(f.face(
            sides[0],
            &[vec![(out, true), (near, true), (axis, false)]],
            true,
        ));
        faces.push(f.face(
            sides[1],
            &[vec![(back, true), (axis, true), (far, false)]],
            true,
        ));
        faces.push(f.face(
            bottom,
            &[vec![(back, false), (low, false), (out, false)]],
            true,
        ));
    }
    // The cap above the latitude, a quarter of it.
    let depth = RADIUS - height;
    let truth = PI * depth * depth * (3. * RADIUS - depth) / 12.;
    (f.solid(&faces), truth)
}

/// The part of a cone between two flats along its axis, `angle` apart: its boundary
/// runs through the cone's point.
fn cone_wedge(angle: f64) -> (Vec<u8>, f64) {
    const TALL: f64 = 12.;
    let mut f = File::default();
    let (sin, cos) = angle.sin_cos();
    let places = [
        [0.; 3],
        [HEIGHT, 0., 0.],
        [HEIGHT * cos, HEIGHT * sin, 0.],
        [0., 0., TALL],
    ];
    let [centre, near, far, tip] = places.map(|p| (f.vertex(p), p));
    let circle = f.on("CIRCLE", [[0.; 3], Z, X], "8.");
    let arc = f.edge(near.0, far.0, circle);
    let [out, back] = [(centre, near), (far, centre)].map(|(a, b)| f.segment(a, b));
    // Both from their other end, and the cone's loop from the far corner, as
    // OpenCASCADE writes them.
    let [rise, fall] = [(tip, far), (near, tip)].map(|(a, b)| f.segment(a, b));
    let axis = f.segment(centre, tip);
    // In twelve digits the cone's own point is a little off the corner there.
    let slope = written((HEIGHT / TALL).atan());
    let cone = f.on(
        "CONICAL_SURFACE",
        [[0.; 3], DOWN, X],
        &format!("8.,{slope:?}"),
    );
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let flats = [[0., -1., 0.], [-sin, cos, 0.]].map(|out| f.on("PLANE", [[0.; 3], out, Z], ""));
    let faces = [
        f.face(
            cone,
            &[vec![(rise, false), (fall, false), (arc, true)]],
            true,
        ),
        f.face(
            bottom,
            &[vec![(back, false), (arc, false), (out, false)]],
            true,
        ),
        f.face(
            flats[0],
            &[vec![(out, true), (fall, true), (axis, false)]],
            true,
        ),
        f.face(
            flats[1],
            &[vec![(back, true), (axis, true), (rise, true)]],
            true,
        ),
    ];
    (f.solid(&faces), angle * HEIGHT * HEIGHT * TALL / 6.)
}

/// The part of a cone in front of a flat along its axis, `off` behind its point, in
/// the twelve digits other programs write: the cone's own point is then a little off
/// the corner there, and the circle's start off the corner on it.
fn split_cone(off: f64) -> (Vec<u8>, f64) {
    const TALL: f64 = 12.;
    let mut f = File::default();
    let slope = HEIGHT / TALL;
    let reach = (HEIGHT * HEIGHT - off * off).sqrt();
    let cone = f.on(
        "CONICAL_SURFACE",
        [[0.; 3], DOWN, X],
        &format!("8.,{:.12}", slope.atan()),
    );
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let flat = f.on("PLANE", [[-off, 0., 0.], [-1., 0., 0.], Z], "");
    let corners = [[-off, -reach, 0.], [HEIGHT, -2e-15, 0.], [-off, reach, 0.]];
    let [low, front, high] = corners.map(|p| f.vertex(p));
    let point = [0., 0., TALL];
    let tip = f.vertex(point);
    let circle = f.on("CIRCLE", [[0.; 3], Z, X], "8.");
    let arcs = [f.edge(low, front, circle), f.edge(front, high, circle)];
    let hyperbola = f.on(
        "HYPERBOLA",
        [[-off, 0., TALL], X, DOWN],
        &format!("{:?},{off:?}", off / slope),
    );
    let crest = f.edge(low, high, hyperbola);
    let seam = f.segment((front, corners[1]), (tip, point));
    let line = f.segment((low, corners[0]), (high, corners[2]));
    let faces = [
        f.face(
            cone,
            &[vec![
                (arcs[0], true),
                (seam, true),
                (seam, false),
                (arcs[1], true),
                (crest, false),
            ]],
            true,
        ),
        f.face(
            bottom,
            &[vec![(arcs[1], false), (arcs[0], false), (line, true)]],
            true,
        ),
        f.face(flat, &[vec![(line, false), (crest, true)]], true),
    ];
    // Half the cone and the slab behind its axis, which is as good as flat.
    let half = PI * HEIGHT * HEIGHT * TALL / 6.;
    (f.solid(&faces), half + off * HEIGHT * TALL)
}

/// A boundary beside a pole or a point goes round it by almost a turn between two
/// samples that are far apart for it, and the drawing has to follow it at any
/// chord target. An exact solid is drawn by a way of its own.
#[test]
fn a_rim_close_by_a_pole_or_a_point_is_drawn_round_it() {
    let mut parts = Vec::new();
    for off in [1e-7, 1e-4, 1e-2] {
        for side in [0.4, 2., PI] {
            for spline in [false, true] {
                let name = format!("ball {off} {side} {spline}");
                parts.push((name, seamed_cap(off, side, spline)));
            }
        }
    }
    for off in [1e-4, 1e-2] {
        parts.push((format!("cone {off}"), split_cone(off)));
    }
    // Upright flats, whose rims pass by both poles.
    for lean in [89.9, 89.99, 89.999, 90.] {
        for off in [0., 1e-9, 1e-8, -1e-9] {
            let name = format!("upright {lean} {off}");
            parts.push((name, halved_cap(f64::to_radians(lean), off)));
        }
    }
    for off in [0., 1e-7, -1e-7] {
        for past in [0., 1e-6, 9e-5, 2e-3, 0.05] {
            for spline in [false, true] {
                let name = format!("spiked {off} {past} {spline}");
                parts.push((name, spiked_cap(off, past, spline)));
            }
        }
    }
    for off in [0., 1e-7, 1e-4, 0.01, -0.01, 0.1, 0.5] {
        parts.push((format!("turned top {off}"), turned_top(off)));
    }
    for angle in [PI / 2., 0.01, 3.] {
        parts.push((format!("cone wedge {angle}"), cone_wedge(angle)));
    }
    // Patches that do not turn, each with a side that is one point or two.
    for low in [-PI / 2., -0.4] {
        parts.push((format!("quarter {low}"), spline_quarter(low)));
    }
    let mut wrong = Vec::new();
    for (name, (source, truth)) in parts {
        let dec = &mut Decider::default();
        let step = StepId::new("beside").unwrap();
        let opened = with_operation_budget(20_000_000, || {
            opened::open_step(
                &source,
                &sha256_hex(&source),
                &step,
                Default::default(),
                dec,
            )
        })
        .0
        .unwrap();
        for chord in ["0.64", "0.1", "0.01"] {
            let options = PreviewOptions {
                chord_tolerance: Rational::parse(chord).unwrap(),
                ..options()
            };
            let found = match opened.body(0) {
                Some(BodyView::Certified { model, body }) => {
                    preview_mesh_body(model, body, &options, dec).map(|mesh| named(&mesh))
                }
                Some(BodyView::Tolerant { import, body }) => {
                    preview_tolerant_body(import, body, &options, dec)
                }
                _ => panic!("{name}: {:?}", opened.first_refusal()),
            };
            // No triangle is further than the target from faces this size.
            let room = options.chord_tolerance.to_f64_nearest() * 300. + truth * 0.002;
            let room = room.min(truth * 0.25);
            let mut check = |way: &str, found: Result<PreviewMesh<String, String>, _>| match found {
                Ok(mesh) if whole(&mesh) && (volume(&mesh) - truth).abs() < room => {}
                Ok(mesh) => wrong.push(format!(
                    "{name} {way} at {chord}: {} of {truth}, left out {:?}",
                    volume(&mesh),
                    mesh.omitted
                )),
                Err(refusal) => wrong.push(format!("{name} {way} at {chord}: {refusal:?}")),
            };
            check("opened", found);
            // The file's own way does not read a turned line, a hyperbola's trim
            // or a spline that closes on itself unsaid.
            if name.starts_with("upright") || name.starts_with("cone wedge") {
                let drawn = preview_step(&source, &options, dec).map(|step| step.mesh);
                check("from the file", drawn);
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The drawing of an exact solid, its faces by their numbers.
fn named(mesh: &PreviewMesh) -> PreviewMesh<String, String> {
    PreviewMesh {
        positions: mesh.positions.clone(),
        triangles: (mesh.triangles.iter())
            .map(|triangle| Triangle {
                vertices: triangle.vertices,
                face: format!("{:?}", triangle.face),
            })
            .collect(),
        ..PreviewMesh::default()
    }
}

/// The part of the ball between two meridians `angle` apart. The further one is
/// in two edges. `turns` says of each edge's copy on the ball, the further lower
/// and upper one and the nearer one, how many turns off the angle it is written,
/// or that there is none.
fn wedge(angle: f64, turns: [Option<f64>; 3]) -> (Vec<u8>, f64) {
    wedge_of([Z, X], angle, turns)
}

/// The same of a ball whose surface has this axis and starts there.
fn wedge_of([up, start]: [P; 2], angle: f64, turns: [Option<f64>; 3]) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let ball = f.on("SPHERICAL_SURFACE", [[0.; 3], up, start], "10.");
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

/// The file with every corner moved by some distance, each another way. The curves and
/// surfaces stay.
fn loosened(source: &[u8], by: f64, way: usize) -> Vec<u8> {
    let text = std::str::from_utf8(source).unwrap();
    let corners: std::collections::BTreeSet<&str> = text
        .lines()
        .filter_map(|line| line.split_once("=VERTEX_POINT('',")?.1.strip_suffix(");"))
        .collect();
    let mut out = String::new();
    for (i, line) in text.lines().enumerate() {
        let point = line.split_once("=CARTESIAN_POINT('',(");
        match point.filter(|(name, _)| corners.contains(name)) {
            Some((name, rest)) => {
                let at = rest.strip_suffix("));").unwrap().split(',');
                let angle = (i * 5 + way * 7) as f64;
                let d = [
                    angle.sin() * 0.8,
                    angle.cos() * 0.8,
                    0.6 * (2. * angle).sin().signum(),
                ];
                let at = at.zip(d).map(|(c, d)| c.parse::<f64>().unwrap() + d * by);
                let at: Vec<String> = at.map(|c| format!("{c:?}")).collect();
                out.push_str(&format!("{name}=CARTESIAN_POINT('',({}));\n", at.join(",")));
            }
            None => out.push_str(&format!("{line}\n")),
        }
    }
    out.into_bytes()
}

/// An edge that ends at a pole goes on through it, so a corner moved along the edge is on
/// it still. The boundary then crosses itself between the pole and the corner, by no
/// more than the corner was moved.
#[test]
fn a_corner_a_hair_off_its_pole_is_drawn_as_the_pole() {
    let mut parts = vec![
        ("cap".to_owned(), seamed_cap(1., 2., false)),
        ("half cone".to_owned(), cone_wedge(3.)),
        ("quarter cone".to_owned(), cone_wedge(PI / 2.)),
    ];
    for angle in [PI / 4., PI / 2., PI, 3. * PI / 2.] {
        parts.push((format!("wedge {angle}"), wedge(angle, [None; 3])));
    }
    let mut wrong = Vec::new();
    for (name, (source, truth)) in parts {
        for by in [3e-6, 1e-3] {
            for way in 0..3 {
                match opened(&loosened(&source, by, way)) {
                    Ok(None) => {}
                    Ok(Some((volume, Ok(_)))) if (volume / truth - 1.).abs() < 0.01 => {}
                    found => {
                        let found =
                            found.map(|found| found.map(|(volume, saved)| (volume, saved.err())));
                        wrong.push(format!("{name} {by} {way}: {found:?} of {truth}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
}

/// The poles of the ball lie beside the wedge's corners, where its edges do meet: on one
/// of its edges, inside the wedge or outside. The corners are where they are.
#[test]
fn a_corner_truly_beside_a_pole_is_not_taken_for_it() {
    let mut wrong = Vec::new();
    for angle in [0.3, PI / 2., 4.4] {
        for off in [1e-5, 1e-4, 1e-2, 3e-2] {
            for about in [0., angle / 2., angle + 0.5] {
                let (sin, cos) = (off / RADIUS).sin_cos();
                let way = [about.cos(), about.sin()];
                let up = [sin * way[0], sin * way[1], cos];
                let start = [cos * way[0], cos * way[1], -sin];
                let (source, truth) = wedge_of([up, start], angle, [None; 3]);
                match opened(&source) {
                    Ok(None) => {}
                    Ok(Some((volume, Ok(_)))) if (volume / truth - 1.).abs() < 0.01 => {}
                    found => {
                        let found =
                            found.map(|found| found.map(|(volume, saved)| (volume, saved.err())));
                        wrong.push(format!("{angle} {off} {about}: {found:?} of {truth}"));
                    }
                }
            }
        }
    }
    assert!(
        wrong.is_empty(),
        "{} wrong\n{}",
        wrong.len(),
        wrong.join("\n")
    );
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
