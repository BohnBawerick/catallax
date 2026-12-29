//! A solid with hollows takes the steps any other solid does.
#[path = "common/step_file.rs"]
mod step_file;

use std::sync::Arc;

use catallax_import::direct::{DirectSolid, Edit};
use catallax_import::sha256_hex;
use catallax_import::tolerant::edit::EditSolid;
use catallax_import::tolerant::opened::{BodyView, OpenedStep, open_step};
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
    let BodyView::Numerical(body) = solid.body() else {
        panic!("an edited solid is fitted")
    };
    let [piece] = &body.pieces()[..] else {
        panic!("one piece")
    };
    piece.iter().map(Vec::len).collect()
}

fn saved(solid: &DirectSolid) -> Vec<u8> {
    let BodyView::Numerical(body) = solid.body() else {
        panic!("an edited solid is fitted")
    };
    let dec = &mut Decider::default();
    let file = catallax_step::numerical::build(body, &Default::default(), dec).unwrap();
    file.bytes().to_vec()
}

fn exact_volume(source: &[u8]) -> f64 {
    let opened = open(source);
    let Some(BodyView::Certified { model, body }) = opened.body(0) else {
        panic!("{:?}", opened.first_refusal())
    };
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
        assert!(matches!(opened.body(0), Some(BodyView::Numerical(_))));
        let solid = DirectSolid::from_opened(opened, 0, &mut Decider::default()).unwrap();
        assert_eq!(shells(&moved(&solid, 7, "0.5").unwrap()), [6, 6]);
    }
    // A block in the hollow is a second piece. It opens and saves as the file
    // has it, and no edit takes the two for one solid.
    let mut f = File::default();
    let mut faces = f.block(BLOCK, &|p| p, true);
    faces.extend(f.block(OTHER, &|p| p, false));
    faces.extend(f.block([[6.; 3], [8.; 3]], &|p| p, true));
    let opened = open(&f.solid(&faces));
    let Some(BodyView::Tolerant { import, body }) = opened.body(0) else {
        panic!("{:?}", opened.first_refusal())
    };
    let saved = import.export_body(body, &mut Decider::default()).unwrap();
    assert!(!String::from_utf8_lossy(saved.bytes()).contains("BREP_WITH_VOIDS"));
    let solid = DirectSolid::from_opened(opened, 0, &mut Decider::default()).unwrap();
    assert!(moved(&solid, 0, "0.5").is_err());
}
