//! A spline wall that folds back over itself at its rim.
//!
//! Files of other programs have such faces: the last spans of a swept surface
//! run a few micrometres past the rim and come back to it. The normal taken at
//! the rim itself then points into the part. The wall here is a cylinder whose
//! last control row but one stands above its top, and it bulges, so that no reader
//! can take it for a cylinder.

#[path = "common/step_file.rs"]
mod step_file;

use catallax_import::tolerant::edit::{BooleanKind, EditSolid};
use catallax_import::tolerant::{ToleranceOptions, opened::open_step};
use catallax_measure::weigh::WITHIN;
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Z, flag};

const RADIUS: f64 = 5.0;
const HEIGHT: f64 = 10.0;

/// The radius and height of each row of controls, from the bottom to the top.
fn rows(over: f64) -> [[f64; 2]; 4] {
    [
        [RADIUS, 0.],
        [RADIUS + 1.0, HEIGHT / 3.0],
        [RADIUS, HEIGHT + over],
        [RADIUS, HEIGHT],
    ]
}

/// The wall as one patch, all the way round in u and from the bottom to the top
/// in v. Its third row stands `over` above the top.
fn wall(f: &mut File, over: f64) -> usize {
    let half = std::f64::consts::FRAC_1_SQRT_2;
    let ring = [
        ([1., 0.], 1.),
        ([1., 1.], half),
        ([0., 1.], 1.),
        ([-1., 1.], half),
        ([-1., 0.], 1.),
        ([-1., -1.], half),
        ([0., -1.], 1.),
        ([1., -1.], half),
        ([1., 0.], 1.),
    ];
    let rows = rows(over);
    let (mut points, mut weights) = (Vec::new(), Vec::new());
    for ([x, y], w) in ring {
        let row: Vec<String> = rows
            .iter()
            .map(|[r, z]| format!("#{}", f.point([r * x, r * y, *z])))
            .collect();
        points.push(format!("({})", row.join(",")));
        weights.push(format!("({w:?},{w:?},{w:?},{w:?})"));
    }
    f.add(format!(
        "(BOUNDED_SURFACE()B_SPLINE_SURFACE(2,3,({}),.UNSPECIFIED.,{},{},{})\
         B_SPLINE_SURFACE_WITH_KNOTS((3,2,2,2,3),(4,4),(0.,0.25,0.5,0.75,1.),(0.,1.),.UNSPECIFIED.)\
         GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({}))\
         REPRESENTATION_ITEM('')SURFACE())",
        points.join(","),
        flag(false),
        flag(false),
        flag(false),
        weights.join(","),
    ))
}

fn cylinder(over: f64) -> Vec<u8> {
    let mut f = File::default();
    let bottom = f.rim(0.0, RADIUS);
    let top = f.rim(HEIGHT, RADIUS);
    let ends: [P; 2] = [[RADIUS, 0., 0.], [RADIUS, 0., HEIGHT]];
    let [low, high] = ends.map(|p| f.vertex(p));
    let points: Vec<String> = rows(over)
        .iter()
        .map(|[r, z]| format!("#{}", f.point([*r, 0., *z])))
        .collect();
    let curve = f.add(format!(
        "B_SPLINE_CURVE_WITH_KNOTS('',3,({}),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.)",
        points.join(",")
    ));
    let seam = f.edge(low, high, curve);
    let side = wall(&mut f, over);
    let side = f.face(
        side,
        &[vec![
            (bottom, true),
            (seam, true),
            (top, false),
            (seam, false),
        ]],
        true,
    );
    let under = f.on("PLANE", [[0.; 3], DOWN, X], "");
    let under = f.face(under, &[vec![(bottom, false)]], true);
    let over = f.on("PLANE", [[0., 0., HEIGHT], Z, X], "");
    let over = f.face(over, &[vec![(top, true)]], true);
    f.solid(&[side, under, over])
}

fn opened(bytes: &[u8]) -> EditSolid {
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let sha = catallax_import::sha256_hex(bytes);
    let opened = open_step(bytes, &sha, &step, ToleranceOptions::default(), dec).unwrap();
    EditSolid::of_opened(&opened, &step, None, dec).unwrap()
}

/// The integral over the wall of `of(radius)` along its height, by Simpson's rule.
/// The height runs past the top and back, and that stretch cancels itself.
fn along(over: f64, of: impl Fn(f64) -> f64) -> f64 {
    let r = rows(over);
    let n = 100_000_u32;
    let mut sum = 0.0;
    for i in 0..=n {
        let v = f64::from(i) / f64::from(n);
        let u = 1.0 - v;
        let b = [u * u * u, 3.0 * u * u * v, 3.0 * u * v * v, v * v * v];
        let radius: f64 = (0..4).map(|k| b[k] * r[k][0]).sum();
        let rise = 3.0
            * (u * u * (r[1][1] - r[0][1])
                + 2.0 * u * v * (r[2][1] - r[1][1])
                + v * v * (r[3][1] - r[2][1]));
        let weight = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * of(radius) * rise;
    }
    sum / (3.0 * f64::from(n))
}

/// A box takes away the part beyond a flat at `from` along a way `turn` about the
/// axis, which crosses both rims, and gives the other half of the two.
#[test]
fn a_cut_through_a_folded_rim_leaves_both_halves() {
    use std::f64::consts::{FRAC_PI_2, PI};
    // The third row over the top for a wall that folds by 3 micrometres.
    let shallow = 0.16683295605258053;
    let cases = [
        (0.05, 0.0, vec![0.0, FRAC_PI_2, PI]),
        (0.15, 0.0, vec![0.0, FRAC_PI_2, PI]),
        (shallow, 0.0, vec![0.0, 0.3]),
        // Near the side of the wall the corner's own normal splits these, and a
        // side read past the fold does not.
        (shallow, 4.9, vec![0.3]),
        (shallow, 4.999, vec![0.0, 1.1, 2.5]),
    ];
    for (over, from, turns) in cases {
        let part = opened(&cylinder(over));
        let total = along(over, |r| PI * r * r);
        let beyond = along(over, |r| {
            if from >= r {
                0.0
            } else {
                r * r * (from / r).acos() - from * (r * r - from * from).sqrt()
            }
        });
        for turn in turns {
            let (s, c) = f64::sin_cos(turn);
            let mut f = File::default();
            let faces = f.block(
                [[from, -30.0, -30.0], [30.0, 30.0, 30.0]],
                &|p: P| [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]],
                true,
            );
            let tool = opened(&f.solid(&faces));
            for (kind, want) in [
                (BooleanKind::Subtract, total - beyond),
                (BooleanKind::Intersect, beyond),
            ] {
                let cut = part.boolean(&tool, kind, &mut Decider::default());
                let cut =
                    cut.unwrap_or_else(|why| panic!("over {over}, from {from} at {turn}: {why:?}"));
                let weight = cut.weigh(WITHIN, &mut Decider::default()).unwrap();
                let (volume, room) = (weight.volume.value, weight.volume.error.mul_add(3.0, 1e-3));
                assert!(
                    (volume - want).abs() <= room,
                    "over {over}, from {from} at {turn}: {volume} not {want}"
                );
            }
        }
    }
}
