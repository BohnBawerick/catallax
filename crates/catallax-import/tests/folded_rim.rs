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

/// A box takes away the part on one side of a flat through the axis, which
/// crosses both rims. At the folded rim the cut leaves the wall's boundary from
/// a corner whose own normal points into the part.
#[test]
fn a_cut_through_a_folded_rim_is_made() {
    for over in [0.05, 0.15] {
        let part = opened(&cylinder(over));
        for (low, high) in [
            ([0.0, -20.0, -20.0], [20.0, 20.0, 20.0]),
            ([-20.0, -20.0, -20.0], [0.0, 20.0, 20.0]),
            ([-20.0, 0.0, -20.0], [20.0, 20.0, 20.0]),
            ([-20.0, -20.0, -20.0], [20.0, 0.0, 20.0]),
        ] {
            let mut f = File::default();
            let faces = f.block([low, high], &|p| p, true);
            let tool = opened(&f.solid(&faces));
            let cut = part.boolean(&tool, BooleanKind::Subtract, &mut Decider::default());
            assert!(cut.is_ok(), "over {over}, box {low:?}: {:?}", cut.err());
        }
    }
}
