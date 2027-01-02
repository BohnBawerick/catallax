//! Walls, and bodies grown and shrunk, where a moved face runs into itself or
//! into the face it goes on from, or comes past the axis it is turned about.
//!
//! Every part is drawn once as a profile in a plane ([`drawn`]).
mod drawn;

use catallax_numbers::Decider;
use catallax_recipe::StepId;
use drawn::{Arc, Curve, Drawn, Move, P2, To, Wall, exact, judged};
use serde_json::json;

/// A curve that leaves a flat top smoothly and comes back under it.
fn hook(by: f64) -> Drawn {
    let at = |x: f64, y: f64| [x + by, y];
    Drawn(vec![
        To(at(0.0, -8.0)),
        To(at(4.5, -8.0)),
        To(at(4.5, -0.74)),
        Curve(vec![at(5.5, -0.74), at(6.5, -0.74), at(7.0, -1.4)]),
        Curve(vec![at(12.0, -8.0), at(18.0, 0.0), at(12.0, 0.0)]),
        To(at(0.0, 0.0)),
    ])
}

/// A face and the one it goes on from smoothly may still cross elsewhere. The
/// flat top moved in by a millimetre runs into the hook that comes back under it.
#[test]
fn a_face_is_cut_along_the_one_it_goes_on_from() {
    let mut off = Vec::new();
    let drawn = hook(0.0);
    let part = drawn.imported(Some(20.0));
    off.extend(judged(
        "hook",
        &part,
        &drawn,
        Some(20.0),
        &[Wall(0.3), Wall(1.0), Move(-1.0)],
    ));
    let turned = hook(10.0);
    let part = turned.imported(None);
    off.extend(judged(
        "turned hook",
        &part,
        &turned,
        None,
        &[Wall(0.3), Wall(1.0)],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// A block with a side that goes in and out again through a narrow mouth.
fn grooved(side: Vec<P2>, from: f64) -> Drawn {
    Drawn(vec![
        To([0.0, 0.0]),
        To([30.0, 0.0]),
        To([30.0, from]),
        Curve(side),
        To([30.0, 20.0]),
        To([0.0, 20.0]),
    ])
}

/// A groove whose lips are round, its mouth 0.95 mm wide.
fn smooth_groove() -> Drawn {
    let side = vec![
        [30.0, 7.0],
        [30.6, 9.8],
        [28.0, 9.7],
        [16.0, 2.0],
        [16.0, 18.0],
        [28.0, 10.3],
        [30.6, 10.2],
        [30.0, 13.0],
        [30.0, 16.0],
    ];
    grooved(side, 4.0)
}

/// Grown past the mouth of a groove, the two sides of one turned face run into
/// each other. A ring-shaped hollow is left where the groove is wider.
#[test]
fn a_turned_face_is_cut_along_itself() {
    let sharp = grooved(vec![[16.0, 2.0], [16.0, 18.0], [30.0, 10.4]], 9.6);
    let mut off = Vec::new();
    for (name, drawn, asks) in [
        (
            "groove",
            smooth_groove(),
            vec![Move(0.4), Move(0.5), Move(0.7), Move(1.0)],
        ),
        ("sharp groove", sharp, vec![Move(0.3), Move(0.8), Move(1.2)]),
    ] {
        let part = drawn.imported(None);
        off.extend(judged(name, &part, &drawn, None, &asks));
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A turned face moved past its axis ends on it in a point. A waist parts the
/// hollow in two, a round at the foot of a pin goes with the pin, and a ring
/// grown over its own hole has none.
#[test]
fn a_turned_face_ends_on_its_axis() {
    let mut off = Vec::new();
    let waist = Drawn(vec![
        To([5.0, -8.0]),
        To([5.0, -3.0]),
        Arc([5.0, 0.0], [5.0, 3.0], false),
        To([5.0, 8.0]),
        To([0.0, 8.0]),
        To([0.0, -8.0]),
    ]);
    let asks = [
        Wall(1.0),
        Wall(1.9),
        Wall(2.2),
        Wall(2.5),
        Wall(3.0),
        Move(-2.5),
    ];
    off.extend(judged("waist", &waist.revolved(), &waist, None, &asks));
    let pin = |second: bool| {
        let mut row = vec![
            To([20.0, 0.0]),
            To([20.0, 12.0]),
            To([4.0, 12.0]),
            Arc([4.0, 13.0], [3.0, 13.0], false),
            To([3.0, 30.0]),
        ];
        if second {
            row.extend([
                To([2.5, 30.0]),
                Arc([2.5, 31.0], [1.5, 31.0], false),
                To([1.5, 45.0]),
                To([0.0, 45.0]),
            ]);
        } else {
            row.push(To([0.0, 30.0]));
        }
        row.push(To([0.0, 0.0]));
        Drawn(row)
    };
    for (name, second, asks) in [
        ("pin", false, vec![Move(-2.9), Move(-3.5), Wall(3.5)]),
        ("two pins", true, vec![Wall(1.4), Wall(2.9), Wall(4.0)]),
    ] {
        let drawn = pin(second);
        off.extend(judged(name, &drawn.revolved(), &drawn, None, &asks));
    }
    // Grown by more than its hole is wide, a bush has none: the pipes about the
    // two rims meet on the axis.
    let bush = Drawn(vec![
        To([10.0, 0.0]),
        To([10.0, 6.0]),
        To([2.0, 6.0]),
        To([2.0, 0.0]),
    ]);
    let asks = [Move(1.5), Move(2.5), Move(4.0), Wall(1.0)];
    off.extend(judged("bush", &bush.revolved(), &bush, None, &asks));
    let ring = Drawn(vec![
        Arc([5.0, 0.0], [1.0, 0.0], true),
        Arc([5.0, 0.0], [9.0, 0.0], true),
    ]);
    let part = exact(&[
        json!({"id": "part", "op": "torus", "major": "5", "minor": "4",
        "pose": {"rotation": ["0.5", "-0.5", "-0.5", "-0.5"], "translation": ["0", "0", "0"]}}),
    ]);
    off.extend(judged(
        "ring",
        &part,
        &ring,
        None,
        &[Move(0.9), Move(1.35), Move(2.0)],
    ));
    assert!(off.is_empty(), "{off:#?}");
}

/// Two sides of one smooth skin that would meet are cut along each other: a neck
/// thinner than twice the wall stays solid, and what is wide beside it is
/// hollow. So are the pipes about the edges of a groove that closes when its
/// body is grown.
#[test]
fn a_skin_is_cut_along_itself() {
    let bulb = Drawn(vec![
        Curve(vec![[25.0, -8.0], [25.0, 8.0], [10.0, 0.0]]),
        To([10.0, -0.5]),
    ]);
    let mut off = Vec::new();
    let part = bulb.imported(Some(20.0));
    let asks = [Wall(0.15), Wall(0.5), Wall(1.0), Move(-1.0)];
    off.extend(judged("bulb", &part, &bulb, Some(20.0), &asks));
    let groove = smooth_groove();
    let part = groove.imported(Some(12.0));
    let asks = [Move(0.4), Move(0.7), Move(1.0)];
    off.extend(judged("drawn groove", &part, &groove, Some(12.0), &asks));
    let part = bulb.imported(None);
    let asks = [Wall(0.15), Move(-0.15), Wall(0.5)];
    off.extend(judged("turned bulb", &part, &bulb, None, &asks));
    assert!(off.is_empty(), "{off:#?}");
}

/// The figure of a refusal that stopped at the first place that shows a wall is
/// too thick: no thicker one works.
fn bound(detail: &str) -> f64 {
    let figure = detail.split("no wall thicker than ").nth(1).unwrap();
    let figure = figure.strip_suffix(" mm is proved to work").unwrap();
    figure.parse().unwrap()
}

/// Two corners too tight for a wall are both looked at, whichever face comes
/// first. The figure is that of the tighter one, and a wall of it is made.
#[test]
fn the_smallest_limit_is_named_in_any_order() {
    let corner = |near: P2, at: P2, far: P2| {
        let toward = |p: P2| [0, 1].map(|i| p[i] + 0.8 * (at[i] - p[i]));
        Curve(vec![toward(near), toward(far), far])
    };
    // A corner of 5 mm at the lower right and one of 8 mm at the upper right, and
    // the same part with its sides listed from the other one on.
    let sides = vec![
        To([25.0, 0.0]),
        corner([25.0, 0.0], [30.0, 0.0], [30.0, 5.0]),
        To([30.0, 12.0]),
        corner([30.0, 12.0], [30.0, 20.0], [22.0, 20.0]),
        To([0.0, 20.0]),
        To([0.0, 0.0]),
    ];
    let mut turned = sides.clone();
    turned.rotate_left(3);
    let id = StepId::new("wall").unwrap();
    let largest = [sides, turned].map(|sides| {
        let drawn = Drawn(sides);
        let part = drawn.imported(Some(24.0));
        let dec = &mut Decider::default();
        let refusal = part.shell(&[], 6.0, &id, dec).unwrap_err();
        assert_eq!(refusal.code, "tolerant.too-thick");
        assert!(refusal.detail.contains("(29."), "{}", refusal.detail);
        let most = bound(&refusal.detail);
        let off = judged("corners", &part, &drawn, Some(24.0), &[Wall(most)]);
        assert!(off.is_empty(), "{off:#?}");
        most
    });
    assert!((largest[0] - largest[1]).abs() < 1e-9, "{largest:?}");
}

/// A pipe about an edge folds where the edge bends more tightly than the pipe is
/// wide, however short the bend. A hole with one small corner in its outline is
/// refused past the corner's radius, by a figure that no offset may pass, and is
/// grown over short of it. The figure is a bound from the first place that shows
/// the corner, so the offset of the figure itself is not asked for.
#[test]
fn a_short_bend_in_an_edge_is_read() {
    // Mostly a large oval, with a corner of less than a millimetre at one place.
    let outline = vec![
        [2.0, 5.0],
        [2.0, 9.0],
        [5.0, 13.0],
        [10.0, 14.0],
        [13.1, 14.0],
        [14.0, 14.0],
        [14.0, 13.1],
        [14.0, 9.0],
        [14.0, 6.0],
        [12.0, 2.0],
        [8.0, 2.0],
        [6.0, 2.0],
        [4.0, 2.0],
    ];
    let frame = |inner: &Drawn| {
        // The hole is reached through a slit, so that one profile holds it.
        let mut row = vec![To([20.0, -4.0]), To([20.0, 20.0]), To([-4.0, 20.0])];
        row.extend([To([-4.0, -4.0]), To([4.0, -4.0]), To([4.0, 2.0])]);
        row.extend(inner.0.iter().cloned());
        row.push(To([4.6, -4.0]));
        Drawn(row)
    };
    let mut inner = outline;
    inner.pop();
    inner.push([4.6, 2.0]);
    let drawn = frame(&Drawn(vec![Curve(inner)]));
    let part = drawn.imported(Some(6.0));
    let id = StepId::new("wall").unwrap();
    let dec = &mut Decider::default();
    let refusal = part.offset(1.5, &id, dec).unwrap_err();
    println!("short bend: {}: {}", refusal.code, refusal.detail);
    assert_eq!(refusal.code, "tolerant.too-thick");
    let most = bound(&refusal.detail);
    assert!((0.2..0.32).contains(&most), "{most}");
    let off = judged("short bend", &part, &drawn, Some(6.0), &[Move(0.2)]);
    assert!(off.is_empty(), "{off:#?}");
}

/// A fin twice as thick as the wall has the two walls moved into it come to lie
/// in one plane, back to back, with nothing between them. The rounds under the
/// fin go on into them, and meet each other where they were.
#[test]
fn walls_that_come_to_lie_back_to_back_are_no_faces() {
    let fin = Drawn(vec![
        To([0.0, 0.0]),
        To([30.0, 0.0]),
        To([30.0, 10.0]),
        To([18.0, 10.0]),
        To([18.0, 20.0]),
        To([16.0, 20.0]),
        To([16.0, 10.0]),
        To([0.0, 10.0]),
    ]);
    let part = fin.imported(Some(10.0));
    let off = judged("fin", &part, &fin, Some(10.0), &[Wall(1.0)]);
    assert!(off.is_empty(), "{off:#?}");
    // Opened at an end, the walls cut that face along one line.
    let end = serde_json::from_value(json!({"near": ["5", "2", "0"]})).unwrap();
    let wall = part
        .shell(
            &[end],
            1.0,
            &StepId::new("wall").unwrap(),
            &mut Decider::default(),
        )
        .expect("a wall");
    let weight = wall.weigh(1e-6, &mut Decider::default()).expect("a weight");
    // Less than the part, ten high, is the hollow of the base and what the two
    // rounds leave under the fin, nine high.
    let hollow = 28.0 * 8.0 + 2.0 - std::f64::consts::FRAC_PI_2;
    let volume = 3200.0 - 9.0 * hollow;
    assert!(
        (weight.volume.value - volume).abs() < 1e-5,
        "{} for {volume}",
        weight.volume.value
    );
}

/// Two pockets sunk into one face, the rib between them twice as thick as the
/// wall: the walls moved out of the pockets lie back to back and end on the
/// opened face, both along one line of it. One pocket is longer, so each wall
/// also goes on alone past the other's end.
#[test]
fn a_face_is_cut_once_along_walls_that_lie_back_to_back() {
    let block = |id: &str, at: [&str; 3], size: [&str; 3]| {
        json!({"id": id, "op": "block", "size": size,
            "pose": {"rotation": ["1", "0", "0", "0"], "translation": at}})
    };
    let sink = |id: &str, from: &str, tool: &str| json!({"id": id, "op": "boolean", "kind": "subtract", "target": from, "tool": tool});
    let part = exact(&[
        block("body", ["0", "0", "0"], ["40", "20", "10"]),
        block("left", ["6", "6", "6"], ["8", "8", "6"]),
        block("right", ["16", "8", "6"], ["8", "10", "6"]),
        sink("one", "body", "left"),
        sink("two", "one", "right"),
    ]);
    let top = serde_json::from_value(json!({"near": ["2", "2", "10"]})).unwrap();
    let wall = part
        .shell(
            &[top],
            1.0,
            &StepId::new("wall").unwrap(),
            &mut Decider::default(),
        )
        .expect("a wall");
    let weight = wall.weigh(1e-6, &mut Decider::default()).expect("a weight");
    // What is within a millimetre under and beside a pocket, with the pocket:
    // its block, slabs on the sides and under, and the rounds between them.
    let pi = std::f64::consts::PI;
    let left = 256.0 + 128.0 + 64.0 + 4.0 * pi + 8.0 * pi + 2.0 * pi / 3.0;
    let right = 320.0 + 144.0 + 80.0 + 4.0 * pi + 9.0 * pi + 2.0 * pi / 3.0;
    let hollow = 38.0 * 18.0 * 9.0 - left - right;
    let volume = 8000.0 - 256.0 - 320.0 - hollow;
    assert!(
        (weight.volume.value - volume).abs() < 1e-5,
        "{} for {volume}",
        weight.volume.value
    );
}
