//! A solid with hollows takes the steps any other solid does.
#[path = "common/step_file.rs"]
mod step_file;

use std::sync::Arc;

use catallax_import::direct::{DirectSolid, Edit};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::{EditSolid, write_fitted, write_opened};
use catallax_import::tolerant::opened::{OpenedStep, Tier, open_step};
use catallax_import::{Surface, numerical::ImportError};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{Decider, Rational, with_operation_budget};
use catallax_recipe::StepId;
use step_file::{DOWN, File, P, X, Z};

fn open(source: &[u8]) -> Arc<OpenedStep> {
    let (opened, work) = with_operation_budget(20_000_000, || {
        open_step(
            source,
            &sha256_hex(source),
            &StepId::new("part").unwrap(),
            Default::default(),
            &mut Decider::default(),
        )
    });
    assert!(!work.exhausted);
    Arc::new(opened.unwrap())
}

fn direct(source: &[u8]) -> DirectSolid {
    DirectSolid::from_opened(open(source), 0, &mut Decider::default()).unwrap()
}

/// The flats in file order.
fn flats(solid: &DirectSolid) -> Vec<String> {
    let faces = solid.faces().iter();
    faces
        .filter(|face| matches!(face.surface, Surface::Plane(_)))
        .map(|face| face.name.clone())
        .collect()
}

fn moved(solid: &DirectSolid, flat: usize, distance: &str) -> Result<DirectSolid, ImportError> {
    let edit = Edit::OffsetFace {
        face: flats(solid)[flat].clone(),
        distance_mm: Rational::parse(distance).unwrap(),
    };
    let dec = &mut Decider::default();
    with_operation_budget(20_000_000, || {
        solid.apply(edit, Default::default(), Default::default(), dec)
    })
    .0
}

/// The faces of each shell, the outer one first.
fn shells(solid: &DirectSolid) -> Vec<usize> {
    let body = solid.admission().expect("an edited solid is fitted").body();
    let [piece] = body.model.body(body.body).lumps[..] else {
        panic!("one piece")
    };
    let shells = body.model.lump(piece).shells.iter();
    shells
        .map(|shell| body.model.shell(*shell).faces.len())
        .collect()
}

fn saved(solid: &DirectSolid) -> Vec<u8> {
    let body = solid.admission().expect("an edited solid is fitted").body();
    let dec = &mut Decider::default();
    let file = write_fitted(&body.model, body.body, "", &body.options.tolerance_mm, dec).unwrap();
    file.bytes.clone()
}

fn exact_volume(source: &[u8]) -> f64 {
    let opened = open(source);
    let (model, body) = opened
        .exact(0)
        .unwrap_or_else(|| panic!("{:?}", opened.first_refusal()));
    let measured = volume(model, body, &Accuracy::default(), &mut Decider::default()).unwrap();
    measured.value.lo.to_f64_nearest()
}

/// Turned to no particular angle, so that no number in the file is exact.
fn turned(p: P) -> P {
    let (s, c) = 0.7f64.sin_cos();
    let p = [c * p[0] - s * p[1], s * p[0] + c * p[1], p[2]];
    let (s, c) = 0.4f64.sin_cos();
    [p[0], c * p[1] - s * p[2], s * p[1] + c * p[2]]
}

const BLOCK: [P; 2] = [[0.; 3], [10., 12., 14.]];
const SMALL: [P; 2] = [[1., 1., 1.], [3., 4., 5.]];
const OTHER: [P; 2] = [[5., 5., 5.], [9., 9., 9.]];

fn hollow(place: &dyn Fn(P) -> P, holes: &[[P; 2]]) -> Vec<u8> {
    let mut f = File::default();
    let outer = f.block(BLOCK, place, true);
    let holes: Vec<_> = holes
        .iter()
        .map(|&hole| f.block(hole, place, true))
        .collect();
    f.hollowed(&outer, &holes)
}

#[test]
fn walls_of_a_solid_and_of_its_hollows_move_and_save() {
    let whole = 1680. - 24. - 64.;
    // The high end of x of the block, of one hollow and of the other. A hollow's
    // faces look into it, so moved out of the material they make it smaller.
    let moves = [(1, 0.5 * 168.), (7, 0.5 * 12.), (13, 0.5 * 16.)];
    let straight = direct(&hollow(&|p| p, &[SMALL, OTHER]));
    for (flat, more) in moves {
        let after = moved(&straight, flat, "0.5").unwrap();
        assert_eq!(shells(&after), [6, 6, 6]);
        let volume = exact_volume(&saved(&after));
        assert!((volume - whole - more).abs() < 1e-9, "{flat}: {volume}");
    }
    let turned = direct(&hollow(&turned, &[SMALL, OTHER]));
    for (flat, _) in moves {
        let after = moved(&turned, flat, "0.5").unwrap();
        let again = direct(&saved(&after));
        assert_eq!(shells(&moved(&again, 0, "-0.5").unwrap()), [6, 6, 6]);
    }
}

/// The volume of a moved body from its parts along upright lines, to about 1 %.
fn volume_along(solid: &DirectSolid) -> f64 {
    const LINES: i32 = 90;
    let stated = solid.stated().expect("a body within a stated tolerance");
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let body = EditSolid::of_opened(&stated.opened, &step, None, dec).unwrap();
    let [low, high] = body.bounds(dec).unwrap();
    let steps: [f64; 2] = std::array::from_fn(|i| (high[i] - low[i]) / f64::from(LINES));
    let at = |i: usize, k: i32| low[i] + (f64::from(k) + 0.437) * steps[i];
    let lines: Vec<_> = (0..LINES)
        .flat_map(|i| {
            (0..LINES).map(move |j| [[at(0, i), at(1, j), low[2] - 1.0], [0.0, 0.0, 1.0]])
        })
        .collect();
    let spans = body.spans_inside(&lines, dec).unwrap();
    let long: f64 = spans.iter().flatten().flatten().map(|[a, b]| b - a).sum();
    long * steps[0] * steps[1]
}

#[test]
fn a_wall_moved_into_a_hollow_opens_it() {
    for place in [&(|p| p) as &dyn Fn(P) -> P, &turned] {
        let beside = [[5., 1., 1.], [9., 4., 5.]];
        let solid = direct(&hollow(place, &[SMALL, beside]));
        // The outer wall into a hollow, and one hollow into the other.
        for (flat, distance, volume) in [(1, "-3", 1128.), (7, "-3", 1584.)] {
            let after = moved(&solid, flat, distance).unwrap();
            let found = volume_along(&after);
            assert!((found - volume).abs() < 0.01 * volume, "{flat}: {found}");
        }
        assert!(moved(&solid, 1, "-0.5").is_ok());
    }
}

/// A bar in a bar, in no particular place: the shells are told apart by what
/// their faces are, not by their corners.
#[test]
fn a_round_hollow_is_placed_and_edited() {
    let mut f = File::default();
    let mut bar = |foot: P, radius: f64, height: f64| {
        let zero = turned([0.; 3]);
        let along = |d: P| -> P {
            let end = turned(d);
            std::array::from_fn(|k| end[k] - zero[k])
        };
        let size = format!("{radius:?}");
        let ends = [foot, [foot[0], foot[1], foot[2] + height]];
        let rims = ends.map(|p| {
            let at = f.vertex(turned([p[0] + radius, p[1], p[2]]));
            let circle = f.on("CIRCLE", [turned(p), along(Z), along(X)], &size);
            f.edge(at, at, circle)
        });
        let axis = [turned(foot), along(Z), along(X)];
        let wall = f.on("CYLINDRICAL_SURFACE", axis, &size);
        let low = f.on("PLANE", [turned(ends[0]), along(DOWN), along(X)], "");
        let high = f.on("PLANE", [turned(ends[1]), along(Z), along(X)], "");
        vec![
            f.face(wall, &[vec![(rims[0], true)], vec![(rims[1], false)]], true),
            f.face(low, &[vec![(rims[0], false)]], true),
            f.face(high, &[vec![(rims[1], true)]], true),
        ]
    };
    let (outer, inner) = (bar([0.; 3], 6., 14.), bar([1., 1., 2.], 3., 9.));
    let solid = direct(&f.hollowed(&outer, &[inner]));
    for flat in 0..4 {
        assert_eq!(shells(&moved(&solid, flat, "0.25").unwrap()), [3, 3]);
    }
    // Its end through the end of the bar.
    let after = moved(&solid, 3, "-4").unwrap();
    let volume = std::f64::consts::PI * (36. * 14. - 9. * 12.);
    let found = volume_along(&after);
    assert!((found - volume).abs() < 0.01 * volume, "{found}");
}

/// Two closed shells of a surface model are a solid and its hollow, whichever
/// the file lists first.
#[test]
fn the_order_a_file_lists_its_shells_in_says_nothing() {
    for hollow_first in [false, true] {
        let mut f = File::default();
        let faces = [f.block(BLOCK, &|p| p, true), f.block(SMALL, &|p| p, false)];
        let mut ids = faces.map(|faces| f.shell(&faces));
        if hollow_first {
            ids.reverse();
        }
        f.add(format!(
            "SHELL_BASED_SURFACE_MODEL('',(#{},#{}))",
            ids[0], ids[1]
        ));
        let source = f.finish();
        assert!(
            (exact_volume(&source) - 1656.).abs() < 1e-9,
            "{hollow_first}"
        );
        let mut f = File::default();
        let blocks = [(BLOCK, true), (SMALL, false)];
        let mut faces = Vec::new();
        for (block, out) in if hollow_first {
            [blocks[1], blocks[0]]
        } else {
            blocks
        } {
            faces.extend(f.block(block, &|p| p, out));
        }
        let solid = direct(&f.solid(&faces));
        assert_eq!(shells(&moved(&solid, 0, "0.5").unwrap()), [6, 6]);
    }
}

#[test]
fn a_hollow_written_among_the_faces_of_one_shell_is_found() {
    for place in [&(|p| p) as &dyn Fn(P) -> P, &turned] {
        let mut f = File::default();
        let mut faces = f.block(BLOCK, place, true);
        faces.extend(f.block(SMALL, place, false));
        let opened = open(&f.solid(&faces));
        assert_ne!(opened.bodies()[0].tier(), Tier::SurfaceBody);
        let solid = DirectSolid::from_opened(opened, 0, &mut Decider::default()).unwrap();
        assert_eq!(shells(&moved(&solid, 7, "0.5").unwrap()), [6, 6]);
    }
    // A block in the hollow is a second piece. It is saved as a solid of its own, and no
    // edit takes the two for one.
    let mut f = File::default();
    let mut faces = f.block(BLOCK, &|p| p, true);
    faces.extend(f.block(OTHER, &|p| p, false));
    faces.extend(f.block([[6.; 3], [8.; 3]], &|p| p, true));
    let opened = open(&f.solid(&faces));
    assert!(opened.gaps(0).is_some(), "{:?}", opened.first_refusal());
    let saved = write_opened(&opened, 0, &mut Decider::default()).unwrap();
    let text = String::from_utf8_lossy(&saved.bytes);
    let count = |kind: &str| text.matches(kind).count();
    assert_eq!(
        [count("=BREP_WITH_VOIDS("), count("=MANIFOLD_SOLID_BREP(")],
        [1; 2]
    );
    let solid = DirectSolid::from_opened(opened, 0, &mut Decider::default()).unwrap();
    assert!(moved(&solid, 0, "0.5").is_err());
}

/// The volume of a body that an edit was made of, and of its mirror image: what is
/// saved, read back.
fn as_edited(source: &[u8], what: &str) -> [Result<f64, String>; 2] {
    let opened = open(source);
    let step = StepId::new("part").unwrap();
    let dec = &mut Decider::default();
    let body = match EditSolid::of_opened(&opened, &step, None, dec) {
        Ok(body) => body,
        // What could not be taken for a solid has no edit at all.
        Err(refusal) => return [(); 2].map(|()| Err(format!("{what}: {refusal:?}"))),
    };
    let rows = [[-1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let image = body.placed(rows, [2., 0., 0.], &|own| own.clone());
    [body, image].map(|body| {
        let weight = body
            .weigh(1e-3, dec)
            .map_err(|e| format!("{what}: {e:?}"))?;
        let saved = body.publish(dec).map_err(|e| format!("{what}: {e:?}"))?;
        let again = EditSolid::of_opened(&saved.opened, &step, None, dec).unwrap();
        let read = again
            .weigh(1e-3, dec)
            .map_err(|e| format!("{what}: {e:?}"))?;
        assert!(
            (read.volume.value - weight.volume.value).abs() < 1e-3 * weight.volume.value,
            "{what}"
        );
        Ok(read.volume.value)
    })
}

/// A hollow that lies against a wall, a corner or an edge from inside, however the
/// file states which way it faces. Lines do not say that it is inside, since the two
/// are met in the same place, and so the word of the file stands.
#[test]
fn a_hollow_against_a_wall_stays_a_hollow() {
    let cube = [[0.; 3], [10.; 3]];
    for (what, hole, volume) in [
        ("a wall", [[0., 3., 3.], [4., 7., 7.]], 936.),
        ("an edge", [[0., 0., 3.], [4., 4., 7.]], 936.),
        ("a corner", [[0.; 3], [4.; 3]], 936.),
        ("two walls", [[0., 1., 1.], [10., 9., 9.]], 360.),
        ("nearly a wall", [[1e-6, 3., 3.], [4., 7., 7.]], 936.),
    ] {
        for out in [true, false] {
            let mut f = File::default();
            let outer = f.block(cube, &|p| p, true);
            let hole = f.block(hole, &|p| p, out);
            for found in as_edited(&f.hollowed(&outer, &[hole]), what) {
                let found = found.unwrap();
                assert!((found - volume).abs() < 1e-3, "{what}, {out}: {found}");
            }
        }
    }
}

/// Two hollows that cross are not what is left of the solid, and no edit takes them
/// for it.
#[test]
fn hollows_that_cross_are_refused() {
    let mut f = File::default();
    let outer = f.block([[0.; 3], [10.; 3]], &|p| p, true);
    let holes = [[[2.; 3], [6.; 3]], [[4., 3., 3.], [8., 5., 5.]]];
    let holes = holes.map(|hole| f.block(hole, &|p| p, true));
    for made in as_edited(&f.hollowed(&outer, &holes), "crossing") {
        assert!(made.is_err(), "{made:?}");
    }
}

/// An egg from an ellipse turned about its long axis, whole or cut flat. Its profile
/// draws each point twice, once with each side out, and every edit has to be made with
/// the side that is out, whichever half the file starts on. Where a cut leaves a choice and
/// the marks of the file contradict each other, it is refused and never another solid.
#[test]
fn an_egg_keeps_its_side_through_an_edit() {
    let (across, along) = (4.0f64, 9.0f64);
    // Of the egg up to a height.
    let below = |z: f64| {
        std::f64::consts::PI
            * across
            * across
            * (z - z.powi(3) / (3. * along * along) + 2. * along / 3.)
    };
    for (long, side) in [(Z, [-1., 0., 0.]), (DOWN, X), (Z, X), (DOWN, [-1., 0., 0.])] {
        for same in [true, false] {
            for top in [-5., 0., 5.] {
                let what = format!("cut at {top}, {long:?} {side:?} {same}");
                let mut f = File::default();
                let normal = [0., long[2] * side[0], 0.];
                let sizes = format!("{along:?},{across:?}");
                let profile = f.on("ELLIPSE", [[0.; 3], normal, long], &sizes);
                let (at, up) = (f.point([0.; 3]), f.direction(Z));
                let axis = f.add(format!("AXIS1_PLACEMENT('',#{at},#{up})"));
                let wall = f.add(format!("SURFACE_OF_REVOLUTION('',#{profile},#{axis})"));
                let radius = across * (1. - (top / along).powi(2)).sqrt();
                let rim = f.rim(top, radius);
                let tip = Some([0., 0., -along]);
                let lid = f.on("PLANE", [[0., 0., top], Z, X], "");
                let faces = [
                    f.face_closed(wall, &[vec![(rim, false)]], tip, same),
                    f.face(lid, &[vec![(rim, true)]], true),
                ];
                for found in as_edited(&f.solid(&faces), &what) {
                    match found {
                        Ok(found) => {
                            assert!((found / below(top) - 1.).abs() < 1e-3, "{what}: {found}");
                        }
                        Err(why) => assert!(!same && why.contains("side-not-sure"), "{why}"),
                    }
                }
            }
        }
    }
}
