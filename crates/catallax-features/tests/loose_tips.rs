//! Round parts whose tip a file has put a little beside its axis, weighed as they open.
//! The stated error holds the volume of the formula.
#[path = "../../catallax-import/tests/common/step_file.rs"]
mod step_file;

use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::weigh_opened;
use catallax_import::tolerant::opened::open_step;
use catallax_measure::weigh::WITHIN;
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use std::f64::consts::PI;
use step_file::{DOWN, File, P, X, Z};

const WIDE: f64 = 9.;
const TALL: f64 = 14.;

/// A pointed top on a flat, turned from a line that ends `off` beside the axis, or bends
/// on the way to it. Its part `angle` round is there, whole or cut off by two flats.
fn turned(off: f64, bent: bool, angle: Option<f64>) -> (Vec<u8>, f64) {
    let mut f = File::default();
    let profile = if bent {
        // Halfway up it is as wide as below.
        vec![[WIDE, 0., 0.], [WIDE, 0., TALL / 2.], [off, 0., TALL]]
    } else {
        vec![[WIDE, 0., 0.], [off, 0., TALL]]
    };
    let count = profile.len();
    let spline = |f: &mut File, turn: f64| {
        let (sin, cos) = turn.sin_cos();
        let points: Vec<String> = profile
            .iter()
            .map(|[x, _, z]| format!("#{}", f.point([x * cos, x * sin, *z])))
            .collect();
        let (many, knots) = if count == 3 {
            ("2,1,2", "0.,1.,2.")
        } else {
            ("2,2", "0.,1.")
        };
        f.add(format!(
            "B_SPLINE_CURVE_WITH_KNOTS('',1,({}),.UNSPECIFIED.,.F.,.F.,({many}),({knots}),.UNSPECIFIED.)",
            points.join(",")
        ))
    };
    let line = spline(&mut f, 0.);
    let (at, up) = (f.point([0.; 3]), f.direction(Z));
    let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
    let top = f.add(format!("SURFACE_OF_REVOLUTION('',#{line},#{axis})"));
    let bottom = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let circle = f.on("CIRCLE", [[0.; 3], Z, X], "9.");
    let start: P = [WIDE, 0., 0.];
    let near = f.vertex(start);
    let tip = [off, 0., TALL];
    let high = f.vertex(tip);
    let rise = f.edge(near, high, line);
    // How much of its cylinder the whole part fills.
    let area = if bent { 2. / 3. } else { 1. / 3. };
    let faces = match angle {
        None => {
            let rim = f.edge(near, near, circle);
            vec![
                f.face(top, &[vec![(rim, true), (rise, true), (rise, false)]], true),
                f.face(bottom, &[vec![(rim, false)]], true),
            ]
        }
        Some(angle) => {
            let (sin, cos) = angle.sin_cos();
            let end = [WIDE * cos, WIDE * sin, 0.];
            let far = f.vertex(end);
            let other = spline(&mut f, angle);
            let fall = f.edge(far, high, other);
            let rim = f.edge(near, far, circle);
            let foot = [0.; 3];
            let middle = f.vertex(foot);
            let post = f.segment((middle, foot), (high, tip));
            let [out, back] = [
                f.segment((middle, foot), (near, start)),
                f.segment((far, end), (middle, foot)),
            ];
            let sides = [[0., -1., 0.], [-sin, cos, 0.]];
            let sides = sides.map(|side| f.on("PLANE", [[0.; 3], side, Z], ""));
            vec![
                f.face(top, &[vec![(rim, true), (fall, true), (rise, false)]], true),
                f.face(
                    bottom,
                    &[vec![(back, false), (rim, false), (out, false)]],
                    true,
                ),
                f.face(
                    sides[0],
                    &[vec![(out, true), (rise, true), (post, false)]],
                    true,
                ),
                f.face(
                    sides[1],
                    &[vec![(back, true), (post, true), (fall, false)]],
                    true,
                ),
            ]
        }
    };
    let share = angle.unwrap_or(2. * PI) / (2. * PI);
    (f.solid(&faces), PI * WIDE * WIDE * TALL * area * share)
}

#[test]
fn a_tip_a_hair_off_its_axis_closes_and_weighs() {
    let mut wrong = Vec::new();
    for bent in [false, true] {
        for angle in [None, Some(PI / 2.), Some(PI), Some(1.5 * PI)] {
            for off in [0., 1e-9, 1e-7, 1e-5, 1e-4, 1e-3] {
                let (source, truth) = turned(off, bent, angle);
                let name = format!("bent {bent}, angle {angle:?}, off {off}");
                let dec = &mut Decider::default();
                let step = StepId::new("tip").unwrap();
                let opened = open_step(
                    &source,
                    &sha256_hex(&source),
                    &step,
                    Default::default(),
                    dec,
                )
                .unwrap();
                match weigh_opened(&opened, 0, WITHIN, dec) {
                    Ok((weight, _)) => {
                        // The line that ends beside the axis adds so much of its own.
                        let own = PI * WIDE * TALL * off;
                        let [value, error] = [weight.volume.value, weight.volume.error];
                        if (value - truth).abs() > error + own + 1e-6 * truth
                            || error > 1e-3 * truth
                        {
                            wrong
                                .push(format!("{name}: {value} give or take {error}, not {truth}"));
                        }
                    }
                    Err(refusal) => wrong.push(format!("{name}: {refusal:?}")),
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
