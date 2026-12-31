//! A file's solid as the one solid model. Each file here is written by the test
//! with one form of wall, and its volume comes from a formula. A wall turned the
//! wrong way, an edge on the wrong part of its curve or a copy on the wrong turn
//! of its face gives another volume.
#[path = "common/step_file.rs"]
mod step_file;

use std::f64::consts::{FRAC_PI_4, PI};

use catallax_import::sha256_hex;
use catallax_import::tolerant::{Filled, opened::open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Y, Z};

const O: P = [0.; 3];
const BACK: P = [0., -1., 0.];

fn read(bytes: &[u8], what: &str) -> Filled {
    let mut dec = Decider::default();
    let step = StepId::new("file").unwrap();
    let opened = open_step(
        bytes,
        &sha256_hex(bytes),
        &step,
        Default::default(),
        &mut dec,
    )
    .unwrap_or_else(|error| panic!("{what}: {error:?}"));
    assert_eq!(opened.bodies().len(), 1, "{what}");
    let solid = opened.followed(0, &mut dec);
    solid
        .unwrap_or_else(|error| panic!("{what}: {error:?}"))
        .clone()
}

/// The volume of the solid a file writes, once the model has passed every check.
fn volume(bytes: &[u8], what: &str) -> f64 {
    let mut filled = read(bytes, what);
    let mut dec = Decider::default();
    assert_eq!(filled.model.check(filled.body), [], "{what}");
    let check = filled.model.check_tolerances(filled.body, &mut dec);
    let check = check.unwrap();
    assert!(check.passed(), "{what}: {check:?}");
    for edge in filled.model.edges_of_body(filled.body) {
        let tolerance = filled.model.edge(edge).tolerance.as_ref();
        let mm = tolerance.unwrap().mm().to_f64_nearest();
        assert!(mm < 2e-7, "{what}: an edge is {mm} mm off");
    }
    let shells = filled.model.shell_measures(filled.body, &mut dec).unwrap();
    shells.iter().map(|shell| shell.unwrap().volume).sum()
}

fn agree(found: f64, expected: f64, what: &str) {
    assert!(
        (found / expected - 1.0).abs() < 1e-7,
        "{what}: {found} for {expected}"
    );
}

/// A solid between two flats, its wall made by `wall`. `same` is whether the
/// wall's parameters give the side that looks out.
fn drum(
    [low, high]: [f64; 2],
    height: f64,
    wall: impl Fn(&mut File) -> usize,
    same: bool,
) -> Vec<u8> {
    let mut f = File::default();
    let rims = [f.rim(0., low), f.rim(height, high)];
    let wall = wall(&mut f);
    let faces = [
        f.face(wall, &[vec![(rims[0], true)], vec![(rims[1], false)]], same),
        flat(&mut f, 0., DOWN, (rims[0], false)),
        flat(&mut f, height, Z, (rims[1], true)),
    ];
    f.solid(&faces)
}

fn flat(f: &mut File, z: f64, out: P, rim: (usize, bool)) -> usize {
    let plane = f.on("PLANE", [[0., 0., z], out, X], "");
    f.face(plane, &[vec![rim]], true)
}

fn about(f: &mut File) -> usize {
    let (at, up) = (f.point(O), f.direction(Z));
    f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"))
}

/// The integral of the square root of 25 - z^2 from 0 to 3.
fn quarter() -> f64 {
    0.5 * (12.0 + 25.0 * (0.6f64).asin())
}

type Wall = fn(&mut File) -> usize;

/// A wall by its name: the radii of the two rims, the height, whether its
/// parameters look out, the volume, and how it is written.
type Case = (&'static str, [f64; 2], f64, bool, f64, Wall);

#[test]
fn a_solid_has_its_volume_whatever_form_its_wall_is_written_in() {
    let walls: [Case; 15] = [
        ("cylinder", [2., 2.], 3., true, 12. * PI, |f| {
            f.on("CYLINDRICAL_SURFACE", [O, Z, X], "2.")
        }),
        ("opening cone", [1., 4.], 3., true, 21. * PI, |f| {
            f.on("CONICAL_SURFACE", [O, Z, X], &format!("1.,{FRAC_PI_4:?}"))
        }),
        // Along an axis that points down, the wall opens down.
        ("closing cone", [3., 1.], 2., true, 26. / 3. * PI, |f| {
            f.on(
                "CONICAL_SURFACE",
                [O, DOWN, X],
                &format!("3.,{FRAC_PI_4:?}"),
            )
        }),
        ("ball", [5., 4.], 3., true, 66. * PI, |f| {
            f.on("SPHERICAL_SURFACE", [O, Z, X], "5.")
        }),
        (
            "ring",
            [12., 11.],
            3.,
            true,
            PI * (213. + 14. * quarter()),
            |f| f.on("TOROIDAL_SURFACE", [O, Z, X], "7.,5."),
        ),
        (
            "outside of a crossing ring",
            [6., 5.],
            3.,
            true,
            PI * (69. + 2. * quarter()),
            |f| f.on("DEGENERATE_TOROIDAL_SURFACE", [O, Z, X], "1.,5.,.T."),
        ),
        // Both parts in one surface, as many files write it.
        (
            "crossing ring",
            [6., 5.],
            3.,
            true,
            PI * (69. + 2. * quarter()),
            |f| f.on("TOROIDAL_SURFACE", [O, Z, X], "1.,5."),
        ),
        // Its parameters pass through the axis and look back at it.
        (
            "inside of a crossing ring",
            [2., 1.],
            3.,
            false,
            PI * (93. - 6. * quarter()),
            |f| f.on("DEGENERATE_TOROIDAL_SURFACE", [O, Z, X], "3.,5.,.F."),
        ),
        ("offset cylinder", [2., 2.], 3., true, 12. * PI, |f| {
            let inner = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "1.5");
            f.add(format!("OFFSET_SURFACE('',#{inner},0.5,.F.)"))
        }),
        ("trimmed cylinder", [2., 2.], 3., false, 12. * PI, |f| {
            let whole = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "2.");
            f.add(format!(
                "RECTANGULAR_TRIMMED_SURFACE('',#{whole},0.,6.283185307179586,-1.,4.,.F.,.T.)"
            ))
        }),
        // A copy twice as large and mirrored: its parameters look in.
        ("mirrored copy", [2., 2.], 3., false, 12. * PI, |f| {
            let small = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "1.");
            let (at, x, y, z) = (
                f.point(O),
                f.direction(X),
                f.direction(BACK),
                f.direction(Z),
            );
            let map = f.add(format!(
                "CARTESIAN_TRANSFORMATION_OPERATOR_3D('',#{x},#{y},#{at},2.,#{z})"
            ));
            f.add(format!("SURFACE_REPLICA('',#{small},#{map})"))
        }),
        ("turned parabola", [1., 2.], 3., true, 5.6 * PI, |f| {
            let profile = f.on("PARABOLA", [X, BACK, X], "2.25");
            let axis = about(f);
            f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
        }),
        // The circle crosses the axis, so it draws the ball twice.
        ("turned circle", [5., 4.], 3., true, 66. * PI, |f| {
            let profile = f.on("CIRCLE", [O, BACK, X], "5.");
            let axis = about(f);
            f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
        }),
        // The same, but its profile starts below and the half that a trim
        // leaves is the one on the far side.
        ("turned far half", [5., 4.], 3., false, 66. * PI, |f| {
            let circle = f.on("CIRCLE", [O, BACK, X], "5.");
            let profile = f.add(format!(
                "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE(1.5707963267948966)),\
                 (PARAMETER_VALUE(4.71238898038469)),.T.,.PARAMETER.)"
            ));
            let axis = about(f);
            f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
        }),
        ("swept circle", [2., 2.], 3., true, 12. * PI, |f| {
            let profile = f.on("CIRCLE", [O, Z, X], "2.");
            let up = f.direction(Z);
            let along = f.add(format!("VECTOR('',#{up},1.)"));
            f.add(format!(
                "SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{along})"
            ))
        }),
    ];
    for (what, radii, height, same, expected, wall) in walls {
        agree(
            volume(&drum(radii, height, wall, same), what),
            expected,
            what,
        );
    }
}

#[test]
fn an_edge_runs_the_way_its_file_says() {
    // Rims written on circles about an axis that points down, or on trimmed
    // circles that run back, with edges that say so.
    for trimmed in [false, true] {
        let mut f = File::default();
        let rims = [0., 3.].map(|z| {
            let at = f.vertex([2., 0., z]);
            let axis = if trimmed { Z } else { DOWN };
            let mut circle = f.on("CIRCLE", [[0., 0., z], axis, X], "2.");
            if trimmed {
                circle = f.add(format!(
                    "TRIMMED_CURVE('',#{circle},(PARAMETER_VALUE(6.283185307179586)),\
                     (PARAMETER_VALUE(0.)),.F.,.PARAMETER.)"
                ));
            }
            f.edge_along(at, at, circle, false)
        });
        let wall = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "2.");
        let faces = [
            f.face(wall, &[vec![(rims[0], true)], vec![(rims[1], false)]], true),
            flat(&mut f, 0., DOWN, (rims[0], false)),
            flat(&mut f, 3., Z, (rims[1], true)),
        ];
        agree(
            volume(&f.solid(&faces), "turned rims"),
            12. * PI,
            "turned rims",
        );
    }
}

#[test]
fn an_oval_is_the_same_whichever_axis_comes_first() {
    for (sizes, reference) in [("3.,2.", X), ("2.,3.", Y)] {
        let mut f = File::default();
        let rims = [0., 5.].map(|z| {
            let start: P = if reference == X {
                [3., 0., z]
            } else {
                [0., 2., z]
            };
            let at = f.vertex(start);
            let oval = f.on("ELLIPSE", [[0., 0., z], Z, reference], sizes);
            f.edge(at, at, oval)
        });
        let profile = f.on("ELLIPSE", [O, Z, reference], sizes);
        let up = f.direction(Z);
        let along = f.add(format!("VECTOR('',#{up},2.)"));
        let wall = f.add(format!(
            "SURFACE_OF_LINEAR_EXTRUSION('',#{profile},#{along})"
        ));
        let faces = [
            f.face(wall, &[vec![(rims[0], true)], vec![(rims[1], false)]], true),
            flat(&mut f, 0., DOWN, (rims[0], false)),
            flat(&mut f, 5., Z, (rims[1], true)),
        ];
        agree(volume(&f.solid(&faces), sizes), 30. * PI, sizes);
    }
}

#[test]
fn a_ball_closes_at_its_pole_with_a_seam_and_without() {
    // Whole, with the point that closes it.
    let mut f = File::default();
    let ball = f.on("SPHERICAL_SURFACE", [O, Z, X], "5.");
    let face = f.face_closed(ball, &[], Some([0., 0., 5.]), true);
    let expected = 500. / 3. * PI;
    agree(volume(&f.solid(&[face]), "ball"), expected, "ball");
    // Its upper half, open at the seam and not.
    for seamed in [false, true] {
        let mut f = File::default();
        let start = f.vertex([5., 0., 0.]);
        let circle = f.on("CIRCLE", [O, Z, X], "5.");
        let rim = f.edge(start, start, circle);
        let mut ring = vec![(rim, true)];
        if seamed {
            let top = f.vertex([0., 0., 5.]);
            let circle = f.on("CIRCLE", [O, BACK, X], "5.");
            let seam = f.edge(start, top, circle);
            ring.extend([(seam, true), (seam, false)]);
        }
        let ball = f.on("SPHERICAL_SURFACE", [O, Z, X], "5.");
        let faces = [
            f.face(ball, &[ring], true),
            flat(&mut f, 0., DOWN, (rim, false)),
        ];
        let what = format!("half a ball, seam {seamed}");
        agree(volume(&f.solid(&faces), &what), 250. / 3. * PI, &what);
    }
}

#[test]
fn a_box_with_a_hollow_has_what_is_left() {
    let mut f = File::default();
    let outer = f.block([O, [4., 5., 6.]], &|p| p, true);
    let hollow = f.block([[1., 1., 1.], [2., 3., 4.]], &|p| p, true);
    let bytes = f.hollowed(&outer, &[hollow]);
    agree(volume(&bytes, "hollow box"), 120. - 6., "hollow box");
}

/// Two solids whose walls are splines that close, each with rims and no seam.
#[test]
fn a_spline_that_closes_goes_round() {
    let files: [(&str, &[u8], f64); 2] = [
        (
            "half a ball",
            include_bytes!("../../../tools/capability/data/step-conformance/dome_nurbs.step"),
            16000. / 3. * PI,
        ),
        (
            "ring",
            include_bytes!("../../../tools/capability/data/step-conformance/torus_ring_nurbs.step"),
            500. * PI * PI,
        ),
    ];
    for (what, bytes, expected) in files {
        agree(volume(bytes, what), expected, what);
    }
}

#[test]
fn a_ball_with_a_flat_is_all_but_the_cap() {
    // The poles lie on the ball away from the flat, so the rim goes round
    // neither and the face is what the rim leaves out.
    let mut f = File::default();
    let rim = f.rim(3., 4.);
    let ball = f.on("SPHERICAL_SURFACE", [O, X, Z], "5.");
    let faces = [
        f.face(ball, &[vec![(rim, false)]], true),
        flat(&mut f, 3., Z, (rim, true)),
    ];
    let bytes = f.solid(&faces);
    agree(volume(&bytes, "flat ball"), 448. / 3. * PI, "flat ball");
}

#[test]
fn a_piece_listed_as_a_hollow_is_a_piece() {
    // The second box is a hollow of the first. The third lies apart, and has a
    // hollow of its own.
    let mut f = File::default();
    let at = |x: f64, size: f64| [[x, 1., 1.], [x + size, 1. + size, 1. + size]];
    let outer = f.block([O, [9., 9., 9.]], &|p| p, true);
    let hollows = [
        f.block(at(1., 2.), &|p| p, true),
        f.block(at(20., 6.), &|p| p, false),
        f.block([[21., 2., 2.], [22., 3., 3.]], &|p| p, true),
    ];
    let filled = read(&f.hollowed(&outer, &hollows), "pieces");
    let shells: Vec<usize> = filled
        .model
        .body(filled.body)
        .lumps
        .iter()
        .map(|lump| filled.model.lump(*lump).shells.len())
        .collect();
    assert_eq!(shells, [2, 2]);
    let measured = filled
        .model
        .shell_measures(filled.body, &mut Decider::default());
    let found: f64 = measured.unwrap().iter().map(|m| m.unwrap().volume).sum();
    agree(found, 729. - 8. + 216. - 1., "pieces");
}

#[test]
fn a_hollow_stated_the_wrong_way_round_is_still_one() {
    // The faces of the inner box look into it, and the file turns them once
    // more, as real files do. Lines prove that it is inside, and its marks are put
    // right before the model is filled.
    let mut f = File::default();
    let outer = f.block([O, [9., 9., 9.]], &|p| p, true);
    let hollow = f.block([[2., 2., 2.], [4., 5., 6.]], &|p| p, false);
    let bytes = f.hollowed(&outer, &[hollow]);
    agree(volume(&bytes, "turned hollow"), 729. - 24., "turned hollow");
}

#[test]
fn a_piece_that_reaches_into_another_is_no_hollow() {
    // Parts of an assembly, listed as hollows of the first, that overlap.
    let mut f = File::default();
    let outer = f.block([O, [9., 9., 9.]], &|p| p, true);
    let pin = f.block([[8., 4., 4.], [12., 5., 5.]], &|p| p, false);
    let filled = read(&f.hollowed(&outer, &[pin]), "pin");
    assert_eq!(filled.model.body(filled.body).lumps.len(), 2);
}

#[test]
fn an_edge_that_its_corners_leave_no_length_runs_straight_between_them() {
    // The post under this corner is a line of 4 mm. The corner is written beside its foot.
    let mut f = File::default();
    let faces = f.block([O, [2., 3., 4.]], &|p| p, true);
    let bytes = String::from_utf8(f.solid(&faces)).unwrap();
    let corner = "CARTESIAN_POINT('',(0.0,0.0,4.0))";
    assert!(bytes.contains(corner));
    let bytes = bytes.replacen(corner, "CARTESIAN_POINT('',(0.1,0.0,0.0))", 1);
    let filled = read(bytes.as_bytes(), "a corner 4 mm off");
    let model = &filled.model;
    assert_eq!(model.faces_of_body(filled.body).len(), 6);
    assert_eq!(model.edges_of_body(filled.body).len(), 12);
    // The corner says how far it is from what the file has for it.
    let corners = model.vertices_of_body(filled.body).into_iter();
    let far = corners.filter_map(|corner| model.vertex(corner).tolerance.as_ref());
    let far = far
        .map(|tolerance| tolerance.mm().to_f64_nearest())
        .fold(0.0, f64::max);
    assert!((3.9..4.3).contains(&far), "{far}");
}
