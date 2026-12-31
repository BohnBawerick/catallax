//! What makes faces a solid: along any line it is entered and left in turn. Each
//! file here is written by the test, its volume comes from a formula, and what is
//! wrong with the broken ones is put there by hand.
#[path = "common/broken.rs"]
mod broken;
#[path = "common/step_file.rs"]
mod step_file;

use std::f64::consts::PI;

use broken::{Chance, WAYS, broken, right};
use catallax_import::sha256_hex;
use catallax_import::tolerant::{Filled, opened::open_step};
use catallax_numbers::Decider;
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Y, Z};

const O: P = [0.; 3];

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
    let solid = opened.followed(0, &mut dec);
    solid
        .unwrap_or_else(|error| panic!("{what}: {error:?}"))
        .clone()
}

/// The volume of a sound solid and how many pieces it has.
fn sound(bytes: &[u8], what: &str) -> (f64, usize) {
    let mut filled = read(bytes, what);
    let mut dec = Decider::default();
    let check = filled
        .model
        .check_tolerances(filled.body, &mut dec)
        .unwrap();
    assert!(check.passed(), "{what}: {check:?}");
    let shells = filled.model.shell_measures(filled.body, &mut dec).unwrap();
    let volume = shells.iter().map(|shell| shell.unwrap().volume).sum();
    (volume, filled.model.body(filled.body).lumps.len())
}

/// Asserts that a file does not pass.
fn unsound(bytes: &[u8], what: &str) {
    let mut filled = read(bytes, what);
    let check = filled
        .model
        .check_tolerances(filled.body, &mut Decider::default())
        .unwrap();
    assert!(!check.passed(), "{what} passed");
}

fn agree(found: f64, expected: f64, what: &str) {
    let off = (found / expected - 1.0).abs();
    assert!(off < 1e-7, "{what}: {found} for {expected}");
}

/// The faces of a solid between two flats, on a wall about the z axis. `out` is
/// whether they look away from it.
fn drum(
    f: &mut File,
    [low, high]: [(f64, f64); 2],
    wall: usize,
    out: bool,
    wall_out: bool,
) -> Vec<usize> {
    let rims = [f.rim(low.0, low.1), f.rim(high.0, high.1)];
    let [down, up] = [(low.0, DOWN), (high.0, Z)].map(|(z, way)| {
        let way = if out { way } else { way.map(|x| -x) };
        f.on("PLANE", [[0., 0., z], way, X], "")
    });
    vec![
        f.face(
            wall,
            &[vec![(rims[0], out)], vec![(rims[1], !out)]],
            out == wall_out,
        ),
        f.face(down, &[vec![(rims[0], !out)]], true),
        f.face(up, &[vec![(rims[1], out)]], true),
    ]
}

/// A whole ball, without an edge.
fn ball(f: &mut File, centre: P, radius: f64, out: bool) -> Vec<usize> {
    let ball = f.on("SPHERICAL_SURFACE", [centre, Z, X], &format!("{radius:?}"));
    let top = [centre[0], centre[1], centre[2] + radius];
    vec![f.face_closed(ball, &[], Some(top), out)]
}

fn own(p: P) -> P {
    p
}

/// A file with one wall turned over. On a cylinder and a cone the wall can only be the part
/// between its rims, and the rest of the ring would go through the flats. So lines say which
/// side of it is material, and it opens as the solid it is. The two caps of the ball fit the
/// flats as well as the band between them, and with a wrong mark in the file nothing says
/// which: it stays as the file has it, and does not pass.
#[test]
fn a_wall_that_its_file_turns_over_is_put_right_or_does_not_pass() {
    type Wall = (&'static str, [(f64, f64); 2], &'static str, &'static str);
    let walls: [Wall; 4] = [
        (
            "cylinder",
            [(0., 2.), (3., 2.)],
            "CYLINDRICAL_SURFACE",
            "2.",
        ),
        ("ball", [(-3., 4.), (4., 3.)], "SPHERICAL_SURFACE", "5."),
        (
            "cone",
            [(0., 1.), (3., 4.)],
            "CONICAL_SURFACE",
            "1.,0.7853981633974483",
        ),
        ("ring", [(-3., 11.), (4., 10.)], "TOROIDAL_SURFACE", "7.,5."),
    ];
    for (name, rims, kind, sizes) in walls {
        let made = |looks: bool| {
            let mut f = File::default();
            let wall = f.on(kind, [O, Z, X], sizes);
            let faces = drum(&mut f, rims, wall, true, looks);
            f.solid(&faces)
        };
        let (volume, _) = sound(&made(true), name);
        let what = format!("{name} with its wall turned over");
        if name == "ball" {
            unsound(&made(false), &what);
        } else {
            agree(sound(&made(false), &what).0, volume, &what);
        }
    }
}

#[test]
fn a_hollow_inside_a_curved_wall_is_a_hollow() {
    // A ball cut flat at both ends round a hollow that is wider than its rims.
    let mut f = File::default();
    let wall = f.on("SPHERICAL_SURFACE", [O, Z, X], "10.");
    let outer = drum(&mut f, [(-8., 6.), (8., 6.)], wall, true, true);
    let wall = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "8.");
    let hollow = drum(&mut f, [(-2., 8.), (2., 8.)], wall, true, true);
    let (volume, pieces) = sound(&f.hollowed(&outer, &[hollow]), "barrel");
    let expected = PI * (1600. - 1024. / 3.) - PI * 64. * 4.;
    agree(volume, expected, "barrel");
    assert_eq!(pieces, 1);
    // The same with its hollow stated inside out. The wall could be the caps of its ball as
    // well, so with a wrong mark in the file nothing is proved. No shell is turned over for
    // it: the body stays as the file has it, and does not pass.
    let mut f = File::default();
    let wall = f.on("SPHERICAL_SURFACE", [O, Z, X], "10.");
    let outer = drum(&mut f, [(-8., 6.), (8., 6.)], wall, true, true);
    let wall = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "8.");
    let hollow = drum(&mut f, [(-2., 8.), (2., 8.)], wall, false, true);
    unsound(
        &f.hollowed(&outer, &[hollow]),
        "a barrel with its hollow inside out",
    );
    // Balls in a ball, in the middle and aside.
    for (at, radius) in [(O, 5.), ([3., -2., 1.], 3.)] {
        let mut f = File::default();
        let outer = ball(&mut f, O, 10., true);
        let hollow = ball(&mut f, at, radius, false);
        let (volume, pieces) = sound(&f.hollowed(&outer, &[hollow]), "ball in a ball");
        let expected = 4. / 3. * PI * (1000. - f64::powi(radius, 3));
        agree(volume, expected, "ball in a ball");
        assert_eq!(pieces, 1);
    }
}

#[test]
fn pieces_in_each_other_are_no_solid_and_pieces_apart_are_two() {
    let two = |centre: P, size: f64| {
        let mut f = File::default();
        let one = ball(&mut f, O, 5., true);
        let two = ball(&mut f, centre, size, true);
        f.hollowed(&one, &[two])
    };
    unsound(&two([6., 0., 0.], 5.), "balls that cross");
    unsound(&two([0.3, 0.2, 9.9], 5.), "balls that cross a little");
    let (volume, pieces) = sound(&two([12., 0., 0.], 5.), "balls apart");
    agree(volume, 2. * 4. / 3. * PI * 125., "balls apart");
    assert_eq!(pieces, 2);
    // A pin whose rims are clear of the plate it goes through.
    let mut f = File::default();
    let plate = f.block([[-10., -10., -1.], [10., 10., 1.]], &own, true);
    let wall = f.on("CYLINDRICAL_SURFACE", [O, Z, X], "1.");
    let pin = drum(&mut f, [(-5., 1.), (5., 1.)], wall, true, true);
    unsound(&f.hollowed(&plate, &[pin]), "a pin through a plate");
    // A round hollow that breaks out of the side of its block.
    let mut f = File::default();
    let block = f.block([[-5.; 3], [5.; 3]], &own, true);
    let hollow = ball(&mut f, [4., 0., 0.], 3., false);
    unsound(&f.hollowed(&block, &[hollow]), "a hollow through a wall");
}

#[test]
fn a_dome_made_by_turning_an_arc_goes_on_to_its_top() {
    // A ball and an egg cut flat at z = 3, their walls turned about the axis.
    for (name, across, along) in [("ball", 5.0f64, 5.0f64), ("egg", 4., 6.)] {
        let mut f = File::default();
        let radius = across * (1. - (3. / along).powi(2)).sqrt();
        let rim = f.rim(3., radius);
        let profile = if name == "ball" {
            f.on("CIRCLE", [O, [0., -1., 0.], X], "5.")
        } else {
            f.on(
                "ELLIPSE",
                [O, [0., -1., 0.], X],
                &format!("{across:?},{along:?}"),
            )
        };
        let (at, up) = (f.point(O), f.direction(Z));
        let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
        let wall = f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
        let floor = f.on("PLANE", [[0., 0., 3.], DOWN, X], "");
        let faces = [
            f.face_closed(wall, &[vec![(rim, true)]], Some([0., 0., along]), true),
            f.face(floor, &[vec![(rim, false)]], true),
        ];
        let (volume, _) = sound(&f.solid(&faces), name);
        // Of a turned ellipse, between z = 3 and its top.
        let to = |z: f64| PI * across * across * (z - z.powi(3) / (3. * along * along));
        agree(volume, to(along) - to(3.), name);
    }
}

/// An ellipse turned about its own axis has every point on two halves. The edges of a
/// face are followed on the half that the surface says, all the way: an edge that
/// changed over would be as far from its copy as the egg is wide.
#[test]
fn edges_on_an_egg_stay_on_one_half_of_it() {
    // An egg and a flat dish: half as wide, half as high, and where they are cut.
    let egg = |f: &mut File, across: f64, along: f64| {
        let sizes = format!("{along:?},{across:?}");
        let profile = f.on("ELLIPSE", [O, [0., -1., 0.], Z], &sizes);
        let (at, up) = (f.point(O), f.direction(Z));
        let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
        f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"))
    };
    let upto = |across: f64, along: f64, z: f64| {
        PI * across * across * (z - z.powi(3) / (3. * along * along))
    };
    let mut files = Vec::new();
    for (across, along, top) in [(4., 9., 0.), (9., 4., 2.), (9., 4., -3.)] {
        let mut f = File::default();
        let wall = egg(&mut f, across, along);
        let rim = f.rim(top, across * f64::sqrt(1. - (top / along) * (top / along)));
        let lid = f.on("PLANE", [[0., 0., top], Z, X], "");
        let faces = [
            f.face_closed(wall, &[vec![(rim, false)]], Some([0., 0., -along]), true),
            f.face(lid, &[vec![(rim, true)]], true),
        ];
        let volume = upto(across, along, top) + upto(across, along, along);
        files.push((
            format!("{across} x {along} cut at {top}"),
            f.solid(&faces),
            volume,
        ));
    }
    for bore in [1., 1.5] {
        let mut f = File::default();
        let wall = egg(&mut f, 4., 9.);
        let high = 9. * f64::sqrt(1. - bore * bore / 16.);
        let rims = [f.rim(-high, bore), f.rim(high, bore)];
        let hole = f.on("CYLINDRICAL_SURFACE", [O, Z, X], &format!("{bore:?}"));
        let faces = [
            f.face(wall, &[vec![(rims[0], true)], vec![(rims[1], false)]], true),
            f.face(
                hole,
                &[vec![(rims[0], false)], vec![(rims[1], true)]],
                false,
            ),
        ];
        // What is outside the bore: the shell method.
        let volume = 4. / 3. * PI * 9. / 4. * (16. - bore * bore).powf(1.5);
        files.push((format!("a bore of {bore}"), f.solid(&faces), volume));
    }
    for (what, bytes, expected) in files {
        let (volume, _) = sound(&bytes, &what);
        agree(volume, expected, &what);
        let filled = read(&bytes, &what);
        for edge in filled.model.edges_of_body(filled.body) {
            let tolerance = filled.model.edge(edge).tolerance.as_ref();
            let mm = tolerance.unwrap().mm().to_f64_nearest();
            assert!(mm < 1e-6, "{what}: an edge is {mm} mm off");
        }
    }
}

#[test]
fn a_rim_through_a_pole_or_just_beside_it_keeps_its_place() {
    // A ball cut by a plane that passes its north pole on either side, or goes
    // through it. Beside the pole the rim turns by half round it in no time.
    for past in [0., 0.01, -0.01, 1e-5, -1e-5, 1e-8, -1e-8] {
        let what = format!("a plane {past} mm past the pole");
        let far = 3. + past;
        let radius = f64::sqrt(25. - far * far);
        let (out, side) = ([0.8, 0., 0.6], [-0.6, 0., 0.8]);
        let centre = out.map(|x| far * x);
        let mut f = File::default();
        let top = f.vertex(std::array::from_fn(|i| centre[i] + radius * side[i]));
        let rim = f.on("CIRCLE", [centre, out, side], &format!("{radius:?}"));
        let rim = f.edge(top, top, rim);
        let wall = f.on("SPHERICAL_SURFACE", [O, Z, X], "5.");
        let flat = f.on("PLANE", [centre, out, Y], "");
        let faces = [
            f.face(wall, &[vec![(rim, false)]], true),
            f.face(flat, &[vec![(rim, true)]], true),
        ];
        let bytes = f.solid(&faces);
        let (volume, _) = sound(&bytes, &what);
        // The ball without its cap.
        let high = 5. - far;
        let cap = PI * high * high * (15. - high) / 3.;
        agree(volume, 4. / 3. * PI * 125. - cap, &what);
        let filled = read(&bytes, &what);
        for edge in filled.model.edges_of_body(filled.body) {
            let tolerance = filled.model.edge(edge).tolerance.as_ref();
            let mm = tolerance.unwrap().mm().to_f64_nearest();
            assert!(mm < 3e-7, "{what}: the rim is {mm} mm off");
        }
    }
}

#[test]
fn what_is_broken_is_seen_and_what_is_not_passes() {
    let drum_of = |kind: &str, sizes: &str, rims: [(f64, f64); 2]| {
        let mut f = File::default();
        let wall = f.on(kind, [O, Z, X], sizes);
        let faces = drum(&mut f, rims, wall, true, true);
        f.solid(&faces)
    };
    let mut hollow = File::default();
    let outer = hollow.block([[0.; 3], [10., 8., 6.]], &own, true);
    let inner = hollow.block([[2.; 3], [5., 5., 4.]], &own, false);
    let bodies = [
        ("hollow block", hollow.hollowed(&outer, &[inner])),
        (
            "cylinder",
            drum_of("CYLINDRICAL_SURFACE", "2.", [(0., 2.), (3., 2.)]),
        ),
        (
            "ball between flats",
            drum_of("SPHERICAL_SURFACE", "5.", [(-3., 4.), (4., 3.)]),
        ),
        (
            "ring between flats",
            drum_of("TOROIDAL_SURFACE", "7.,5.", [(-3., 11.), (4., 10.)]),
        ),
    ];
    let mut looked = 0;
    for (name, bytes) in bodies {
        let mut filled = read(&bytes, name);
        let check = filled
            .model
            .check_tolerances(filled.body, &mut Decider::default())
            .unwrap();
        assert!(check.passed(), "{name}: {check:?}");
        for round in 0..3 {
            let mut chance = Chance(7 + round);
            for way in 0..WAYS.len() {
                let Some((mut model, body, what)) = broken(&filled, way, &mut chance) else {
                    continue;
                };
                looked += 1;
                let check = model
                    .check_tolerances(body, &mut Decider::default())
                    .unwrap();
                assert!(
                    right(way, &what, check.passed()),
                    "{name}: {what}: {check:?}"
                );
            }
        }
    }
    assert!(looked > 180, "only {looked} changes could be made");
}
