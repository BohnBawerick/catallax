//! Walls of one thickness, and bodies grown and shrunk, on solids that state a
//! tolerance.
//!
//! On a body of straight blocks the wall is held to its definition with
//! nothing of how it is built: a point of the body belongs to the wall where
//! its distance from the kept faces is no more than the thickness. The volumes
//! of the two forms are worked by an independent program (Peters' construction
//! in numpy, with the inner face as the outer one moved by the wall), and the
//! others are formulas.
#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use catallax_features::model_body::ModelBody;
use catallax_features::{
    BuildError, EvaluationOutcome, ImportFiles, OpenedFiles, evaluate_incremental_outcome,
    evaluate_outcome_with_opened,
};
use catallax_import::tolerant::edit::{EditSolid, weigh_opened};
use catallax_import::tolerant::opened::open_step;
use catallax_numbers::{Decider, Rational};
use catallax_recipe::{FaceRef, Recipe, Role, StepId};
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::sync::Arc;

type P = [f64; 3];

fn recipe(steps: &[Value]) -> Recipe {
    let result = steps.last().unwrap()["id"].clone();
    let recipe = json!({"format": "catallax-recipe/6", "name": "part",
        "steps": steps, "result": result});
    Recipe::parse(&recipe.to_string()).unwrap()
}

fn pose(at: P) -> Value {
    json!({"rotation": ["1", "0", "0", "0"], "translation": at.map(|x| x.to_string())})
}

fn block(id: &str, [low, high]: [P; 2]) -> Value {
    let size: P = std::array::from_fn(|i| high[i] - low[i]);
    json!({"id": id, "op": "block", "size": size.map(|x| x.to_string()), "pose": pose(low)})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

fn near(p: P) -> Value {
    json!({"near": p.map(|x| x.to_string())})
}

/// The result of exact steps as a solid with tolerances.
fn solid(steps: &[Value]) -> EditSolid {
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe(steps), dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec).unwrap()
}

/// Two blocks, added or the second taken out of the first.
struct Blocks {
    parts: [[P; 2]; 2],
    adds: bool,
}

impl Blocks {
    fn solid(&self) -> EditSolid {
        let kind = if self.adds { "union" } else { "subtract" };
        solid(&[
            block("a", self.parts[0]),
            block("b", self.parts[1]),
            boolean("part", kind, "a", "b"),
        ])
    }

    fn holds(&self, p: P) -> bool {
        let [a, b] = self
            .parts
            .map(|[low, high]| (0..3).all(|i| p[i] > low[i] && p[i] < high[i]));
        if self.adds { a || b } else { a && !b }
    }

    /// The boundary in rectangles, without those that a point of `open` is in
    /// the plane and the face of.
    fn faces(&self, open: &[(usize, f64, f64)]) -> Vec<[P; 2]> {
        let cuts: [Vec<f64>; 3] = std::array::from_fn(|i| {
            let mut all: Vec<f64> = self.parts.iter().flatten().map(|p| p[i]).collect();
            all.sort_by(f64::total_cmp);
            all.dedup();
            all
        });
        let mut out = Vec::new();
        for axis in 0..3 {
            let [u, v] = [(axis + 1) % 3, (axis + 2) % 3];
            for at in &cuts[axis] {
                for a in cuts[u].windows(2) {
                    for b in cuts[v].windows(2) {
                        let mut middle = [*at; 3];
                        (middle[u], middle[v]) = (0.5 * (a[0] + a[1]), 0.5 * (b[0] + b[1]));
                        let [below, above] = [-1e-3, 1e-3].map(|off| {
                            let mut p = middle;
                            p[axis] += off;
                            self.holds(p)
                        });
                        let way = if above { -1.0 } else { 1.0 };
                        let opened = open.iter().any(|(k, x, side)| {
                            *k == axis && (x - at).abs() < 1e-9 && side * way > 0.0
                        });
                        if below != above && !opened {
                            let (mut low, mut high) = (middle, middle);
                            (low[u], high[u]) = (a[0], a[1]);
                            (low[v], high[v]) = (b[0], b[1]);
                            out.push([low, high]);
                        }
                    }
                }
            }
        }
        out
    }
}

/// The distance of a point from the nearest of some rectangles.
fn distance(faces: &[[P; 2]], p: P) -> f64 {
    let from = |[low, high]: &[P; 2]| {
        let off: P = std::array::from_fn(|i| (low[i] - p[i]).max(p[i] - high[i]).max(0.0));
        (off[0] * off[0] + off[1] * off[1] + off[2] * off[2]).sqrt()
    };
    faces.iter().map(from).fold(f64::INFINITY, f64::min)
}

/// Compares a solid with what its definition says of points along lines all
/// through it. `told` answers `None` too near the limit.
fn differs(solid: &EditSolid, told: impl Fn(P) -> Option<bool>) -> Vec<P> {
    let dec = &mut Decider::default();
    let [low, high] = solid.bounds(dec).unwrap();
    let mut seed = 7u64;
    let mut next = |low: f64, high: f64| {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        low + (high - low) * ((seed >> 11) as f64 / (1u64 << 53) as f64)
    };
    let lines: Vec<[P; 2]> = (0..400)
        .map(|_| {
            [
                std::array::from_fn(|i| next(low[i], high[i])),
                [(); 3].map(|()| next(-1.0, 1.0)),
            ]
        })
        .collect();
    let spans = solid.spans_inside(&lines, dec).unwrap();
    assert!(spans.iter().filter(|s| s.is_none()).count() < 20);
    let mut wrong = Vec::new();
    for ([o, d], spans) in lines.iter().zip(spans) {
        let Some(spans) = spans else { continue };
        let long = d.iter().map(|x| x * x).sum::<f64>().sqrt();
        for k in -300..300 {
            let t = 0.25 * f64::from(k);
            let p: P = std::array::from_fn(|i| o[i] + t * d[i] / long);
            let inside = spans.iter().any(|[a, b]| (*a..*b).contains(&t));
            if told(p).is_some_and(|told| told != inside) {
                wrong.push(p);
            }
        }
    }
    wrong
}

/// The wall of a stepped block, a block with a tower on it and one with a
/// pocket, closed and open at the top, on the step, at the foot of a wall and on
/// several sides, is all that is within the thickness of the faces that are
/// kept and nothing else. So is what a body grows or shrinks to.
#[test]
fn a_wall_is_what_lies_within_its_thickness() {
    const NEAR: f64 = 2e-3;
    let base = [[0.0, 0.0, 0.0], [60.0, 40.0, 12.0]];
    let tall = [[0.0, 0.0, 0.0], [60.0, 40.0, 24.0]];
    let step = Blocks {
        parts: [base, [[0.0, 0.0, 12.0], [14.0, 40.0, 36.0]]],
        adds: true,
    };
    let tower = Blocks {
        parts: [base, [[20.0, 10.0, 12.0], [40.0, 30.0, 30.0]]],
        adds: true,
    };
    let pocket = Blocks {
        parts: [tall, [[10.0, 10.0, 12.0], [30.0, 30.0, 24.0]]],
        adds: false,
    };
    // An opening is named by a point of it, its axis, its place and its side.
    let foot = |p: P| (p, (2, 12.0, 1.0));
    let under = ([30.0, 20.0, 0.0], (2, 0.0, -1.0));
    let side = ([0.0, 20.0, 20.0], (0, 0.0, -1.0));
    let peak = ([7.0, 20.0, 36.0], (2, 36.0, 1.0));
    let brim = ([2.0, 2.0, 24.0], (2, 24.0, 1.0));
    let id = StepId::new("wall").unwrap();
    for (name, blocks, open) in [
        ("step closed", &step, vec![]),
        ("step", &step, vec![foot([30.0, 20.0, 12.0])]),
        ("step and top", &step, vec![foot([30.0, 20.0, 12.0]), peak]),
        ("step, two sides", &step, vec![under, side]),
        ("tower closed", &tower, vec![]),
        ("tower, foot", &tower, vec![foot([2.0, 2.0, 12.0])]),
        ("pocket closed", &pocket, vec![]),
        ("pocket, floor", &pocket, vec![foot([20.0, 20.0, 12.0])]),
        ("pocket, brim", &pocket, vec![brim]),
    ] {
        let part = blocks.solid();
        let dec = &mut Decider::default();
        let references: Vec<FaceRef> = open
            .iter()
            .map(|(p, _)| serde_json::from_value(near(*p)).unwrap())
            .collect();
        let hollow = part.shell(&references, 2.0, &id, dec).unwrap();
        let places: Vec<_> = open.iter().map(|(_, place)| *place).collect();
        let (kept, all) = (blocks.faces(&places), blocks.faces(&[]));
        let wrong = differs(&hollow, |p| {
            let (wall, skin) = (distance(&kept, p), distance(&all, p));
            (skin > NEAR && (wall - 2.0).abs() > NEAR).then(|| blocks.holds(p) && wall < 2.0)
        });
        assert!(
            wrong.is_empty(),
            "{name}: {:?}",
            &wrong[..wrong.len().min(5)]
        );
    }
    for (name, blocks) in [("step", &step), ("tower", &tower), ("pocket", &pocket)] {
        for by in [-1.5, 1.5] {
            let dec = &mut Decider::default();
            let moved = blocks.solid().offset(by, &id, dec).unwrap();
            let all = blocks.faces(&[]);
            let wrong = differs(&moved, |p| {
                let off = distance(&all, p);
                let signed = if blocks.holds(p) { -off } else { off };
                ((signed - by).abs() > NEAR).then_some(signed < by)
            });
            assert!(
                wrong.is_empty(),
                "{name} by {by}: {:?}",
                &wrong[..wrong.len().min(5)]
            );
        }
    }
}

/// The volume inside the display mesh. The error of the outer side and that of
/// the hollow go against each other.
fn volume(result: &ModelBody) -> f64 {
    let opened = result.opened().unwrap();
    let options = catallax_mesh::preview::PreviewOptions {
        chord_tolerance: Rational::parse("0.002").unwrap(),
        ..Default::default()
    };
    let of = |i: usize| -> f64 {
        assert!(opened.gaps(i).is_some());
        let dec = &mut Decider::default();
        let mesh = drawing::of_opened(opened, i, &options, dec);
        let mesh = mesh.unwrap();
        let six = mesh.triangles.iter().map(|t| {
            let [a, b, c] = t.vertices.map(|i| mesh.positions[i]);
            a[0] * (b[1] * c[2] - b[2] * c[1])
                + a[1] * (b[2] * c[0] - b[0] * c[2])
                + a[2] * (b[0] * c[1] - b[1] * c[0])
        });
        six.sum::<f64>() / 6.0
    };
    (0..opened.bodies().len()).map(of).sum()
}

fn built(steps: &[Value]) -> Result<Arc<ModelBody>, (String, String)> {
    let dec = &mut Decider::default();
    match evaluate_incremental_outcome(&recipe(steps), None, &ImportFiles::new(), dec) {
        Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => Ok(result),
        Err(BuildError::Geometry { refusal, .. }) => Err((refusal.code.into(), refusal.detail)),
        other => panic!("{other:?}"),
    }
}

fn cage(name: &str) -> Value {
    let folder = env!("CARGO_MANIFEST_DIR");
    let path = format!("{folder}/tests/fixtures/forms/{name}.json");
    let cage: Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    json!({"id": "form", "op": "form", "cage": cage})
}

fn shell(body: &str, thickness: &str, open: &[P]) -> Value {
    json!({"id": "wall", "op": "shell", "body": body, "thickness": thickness,
        "open": open.iter().map(|p| near(*p)).collect::<Vec<_>>()})
}

/// The two agreed parts: the mouse with a wall of 2, open below, and the bottle
/// with a wall of 1.5, open at its mouth, by what it holds.
#[test]
fn the_mouse_and_the_bottle_have_their_worked_volumes() {
    let far = |z: [f64; 2]| [[-150.0, -150.0, z[0]], [150.0, 150.0, z[1]]];
    let mouse = built(&[
        cage("mouse"),
        block("under", far([-100.0, 0.0])),
        boolean("cut", "subtract", "form", "under"),
        shell("cut", "2", &[[0.0, 0.0, 0.0]]),
    ])
    .unwrap();
    let ratio = volume(&mouse) / 21_459.5;
    assert!((ratio - 1.0).abs() < 5e-4, "mouse: {ratio}");
    // Every inner face says which face it is the inner side of.
    let origins = mouse.face_origins();
    let inner = origins.values().flatten();
    let inner = inner
        .filter(|o| matches!(o.role, Role::Inner { .. }))
        .count();
    assert_eq!(inner, 20);
    let bottle = built(&[
        cage("bottle"),
        block("under", far([-95.0, 5.0])),
        boolean("foot", "subtract", "form", "under"),
        block("over", far([200.0, 300.0])),
        boolean("cut", "subtract", "foot", "over"),
        shell("cut", "1.5", &[[0.0, 0.0, 200.0]]),
    ])
    .unwrap();
    let holds = (714_355.36 - volume(&bottle)) / 1000.0;
    assert!((holds / 648.6 - 1.0).abs() < 5e-4, "bottle: {holds} ml");
}

/// A form box of 36 by 18 by 48 with one side pulled out by 6.
fn pulled_box() -> Value {
    let size = [36.0, 18.0, 48.0];
    let corner =
        |k: usize| -> P { std::array::from_fn(|i| if k >> i & 1 == 1 { size[i] } else { 0.0 }) };
    let mut points: Vec<P> = (0..8).map(corner).collect();
    let mut faces: Vec<[usize; 4]> = vec![
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let (side, first) = (faces[5], points.len());
    points.extend(side.map(|i| [points[i][0] + 6.0, points[i][1], points[i][2]]));
    for i in 0..4 {
        let j = (i + 1) % 4;
        faces.push([side[i], side[j], first + j, first + i]);
    }
    faces[5] = [first, first + 1, first + 2, first + 3];
    let (p, f) = (points.len() as u64, faces.len() as u64);
    let points: Vec<[String; 3]> = points.iter().map(|q| q.map(|x| x.to_string())).collect();
    json!({"id": "form", "op": "form", "cage": {"form": 1, "points": points,
        "point_ids": (1..=p).collect::<Vec<_>>(), "faces": faces,
        "face_ids": (p + 1..=p + f).collect::<Vec<_>>(), "next_id": p + f + 1}})
}

/// The side of a form cuts the rounded strip along an edge and the ball of
/// the corner beside it in two curves that touch where strip and ball join,
/// and an edge of the opening ends 6e-5 mm from there. The wall is built, by
/// two measures that share nothing: the faces weighed, and the faces drawn.
/// A wall's volume over its thickness falls evenly as the wall grows (the
/// formula of Steiner for a shape moved inward), so a face lost or turned at
/// one thickness shows.
#[test]
fn a_form_is_hollowed_where_two_cuts_touch_beside_a_short_edge() {
    let walls = [0.4, 0.5, 0.6];
    let per = walls.map(|wall: f64| {
        let done = built(&[
            pulled_box(),
            shell("form", &wall.to_string(), &[[18.0, 9.0, 0.0]]),
        ])
        .unwrap_or_else(|refusal| panic!("a wall of {wall}: {refusal:?}"));
        let opened = done.opened().unwrap();
        let dec = &mut Decider::default();
        let weighed: f64 = (0..opened.bodies().len())
            .map(|i| weigh_opened(opened, i, 1e-9, dec).unwrap().0.volume.value)
            .sum();
        // The drawing keeps within 0.002 of every face, the outer and the inner.
        let drawn = volume(&done);
        let may = 0.002 * 2.0 * weighed / wall;
        assert!(
            (drawn - weighed).abs() < may,
            "a wall of {wall}: {drawn} drawn, {weighed} weighed"
        );
        weighed / wall
    });
    assert!(per[0] > per[1] && per[1] > per[2], "{per:?}");
    let uneven = (per[0] - per[1]) - (per[1] - per[2]);
    assert!(uneven.abs() < 0.02 * (per[0] - per[2]), "{per:?}");
}

/// A block 30 by 12 by 10 with a round notch of radius 5 in the middle of one
/// long side, which leaves a neck of 7 under the notch.
fn notched() -> [Value; 2] {
    let line = |id: &str, to: [&str; 2]| json!({"kind": "line", "id": id, "to": to});
    let sketch = json!({"id": "s", "op": "sketch", "plane": pose([0.0; 3]), "loops": [[
        line("a", ["30", "0"]), line("b", ["30", "12"]), line("c", ["20", "12"]),
        {"kind": "arc", "id": "d", "centre": ["15", "12"], "to": ["10", "12"], "turn": "cw"},
        line("e", ["0", "12"]), line("f", ["0", "0"])]]});
    let part = json!({"id": "part", "op": "extrude", "profile": "s",
        "direction": ["0", "0", "1"], "distance": "10"});
    [sketch, part]
}

/// The volume of that block's wall of a thickness, all round or open at one
/// end: the block less what is farther than the wall from every face, which is
/// a rectangle less the notch's circle grown by the wall, as high as is left.
fn notched_wall(wall: f64, open_end: bool) -> f64 {
    // What of a circle lies farther than `d` to one side of its centre.
    let beyond = |r: f64, d: f64| {
        if d < r {
            r * r * (d / r).acos() - d * (r * r - d * d).sqrt()
        } else {
            0.0
        }
    };
    let grown = 5.0 + wall;
    let inside = (30.0 - 2.0 * wall) * (12.0 - 2.0 * wall)
        - (beyond(grown, wall) - beyond(grown, 12.0 - wall));
    let high = 10.0 - if open_end { wall } else { 2.0 * wall };
    (360.0 - 12.5 * PI) * 10.0 - inside * high
}

/// With a wall of half the neck the inner faces under the notch touch along a
/// line. With a wall 1e-7 mm thicker the grown notch goes 2e-7 mm through the
/// moved side, over 0.0037 mm: two true crossings, deeper than the two faces
/// are known to, as two bodies that are cut would have them. The hollow then
/// has two corners there and the hollow's two halves end apart. It was refused,
/// the search taking any dip that comes back for one touch.
#[test]
fn walls_that_go_through_each_other_by_a_hair_have_two_corners() {
    let [sketch, part] = notched();
    let end = json!([{"face": {"step": "part", "role": "end"}}]);
    let mut off = Vec::new();
    for wall in ["3.4999999", "3.5", "3.5000001", "3.501"] {
        for (open, open_end) in [(json!([]), false), (end.clone(), true)] {
            let shell = json!({"id": "wall", "op": "shell", "body": "part", "open": open,
                "thickness": wall});
            let expected = notched_wall(wall.parse().unwrap(), open_end);
            match built(&[sketch.clone(), part.clone(), shell]) {
                Ok(done) => {
                    let opened = done.opened().unwrap();
                    let dec = &mut Decider::default();
                    let volume = weigh_opened(opened, 0, 1e-9, dec).unwrap().0.volume.value;
                    if opened.bodies().len() != 1 || (volume - expected).abs() > 1e-8 * expected {
                        off.push(format!(
                            "{wall}, open end {open_end}: {volume} for {expected}"
                        ));
                    }
                }
                Err(refusal) => off.push(format!("{wall}, open end {open_end}: {refusal:?}")),
            }
        }
    }
    assert!(off.is_empty(), "{off:#?}");
}

/// A wall that has no room is refused with the place and the largest that has:
/// where a shape is curved too tightly, and where nothing is left inside.
#[test]
fn a_wall_too_thick_names_the_place_and_the_largest() {
    let (code, detail) = built(&[cage("grip"), shell("form", "2", &[])]).unwrap_err();
    assert_eq!(code, "tolerant.too-thick");
    assert!(
        detail.contains("curved too tightly at (-12.2")
            && detail.contains("no wall thicker than 1.83 mm is proved to work"),
        "{detail}"
    );
    let part = solid(&[block("part", [[0.0; 3], [30.0, 20.0, 6.0]])]);
    let id = StepId::new("wall").unwrap();
    let refusal = part.shell(&[], 3.5, &id, &mut Decider::default());
    let detail = refusal.unwrap_err().detail;
    assert!(
        detail.contains("3.00)") && detail.contains("2.98 mm"),
        "{detail}"
    );
}

/// The volume of a solid by lines through it.
fn volume_of(solid: &EditSolid) -> f64 {
    const LINES: i32 = 240;
    let dec = &mut Decider::default();
    let [low, high] = solid.bounds(dec).unwrap();
    let step: [f64; 2] = std::array::from_fn(|i| (high[i] - low[i]) / f64::from(LINES));
    let at = |i: usize, k: i32| low[i] + (f64::from(k) + 0.437) * step[i];
    let lines: Vec<[P; 2]> = (0..LINES)
        .flat_map(|i| (0..LINES).map(move |j| (i, j)))
        .map(|(i, j)| [[at(0, i), at(1, j), low[2] - 1.0], [0.0, 0.0, 1.0]])
        .collect();
    let spans = solid.spans_inside(&lines, dec).unwrap();
    let long: f64 = spans.iter().flatten().flatten().map(|[a, b]| b - a).sum();
    long * step[0] * step[1]
}

/// A cut with the wall on both of its sides parts nothing and is not left. In a
/// drum with a hole beside its rim the wall of the hole just reaches the drum's
/// side, inside the wall of that, and would touch it along a curve.
#[test]
fn a_cut_that_parts_nothing_is_not_left() {
    let id = StepId::new("wall").unwrap();
    let round = |id: &str, at: P, r: &str| json!({"id": id, "op": "cylinder", "radius": r, "height": "10", "pose": pose(at)});
    let drum = solid(&[
        round("a", [0.0; 3], "10"),
        round("b", [5.0, 0.0, 0.0], "3"),
        boolean("part", "subtract", "a", "b"),
    ]);
    let open = |p: P| -> Vec<FaceRef> { vec![serde_json::from_value(near(p)).unwrap()] };
    let dec = &mut Decider::default();
    let wall = drum.shell(&open([-5.0, 0.0, 10.0]), 2.0, &id, dec).unwrap();
    // The hollow is a disc of 8 less what one of 5 about the hole covers of it.
    let covered = 25.0 * (-0.28f64).acos() + 64.0 * 0.8f64.acos() - 24.0;
    let expected = 910.0 * PI - 8.0 * (64.0 * PI - covered);
    let found = volume_of(&wall);
    assert!(
        (found / expected - 1.0).abs() < 3e-3,
        "{found} for {expected}"
    );
    // Three outside, three inside and one rim.
    assert_eq!(wall.publish(dec).unwrap().origins.len(), 7);
    // A bevel of one under a wall of two leaves a corner that two lines go on
    // through.
    let line = |i: usize, [x, y]: [i32; 2]| json!({"kind": "line", "id": format!("s{i}"), "to": [x.to_string(), y.to_string()]});
    let corners = [[30, 0], [30, 20], [0, 20], [0, 1], [1, 0]];
    let row: Vec<Value> = corners
        .into_iter()
        .enumerate()
        .map(|(i, p)| line(i, p))
        .collect();
    let bevelled = solid(&[
        json!({"id": "section", "op": "sketch", "plane": {"rotation": ["1", "0", "0", "0"],
            "translation": ["0", "0", "0"]}, "loops": [row]}),
        json!({"id": "part", "op": "extrude", "profile": "section", "distance": "10"}),
    ]);
    let wall = bevelled
        .shell(&open([15.0, 10.0, 10.0]), 2.0, &id, dec)
        .unwrap();
    let found = volume_of(&wall);
    let expected = 599.5 * 10.0 - 26.0 * 16.0 * 8.0;
    assert!(
        (found / expected - 1.0).abs() < 3e-3,
        "{found} for {expected}"
    );
}

/// Imported parts, with a corner off its faces: rounds and bevels smaller than
/// the wall leave a sharp corner inside, a drill's tip a ball, and a pin thinner
/// than the wall stays whole. The steps after a wall go on from it.
#[test]
fn an_imported_part_is_hollowed_and_goes_on() {
    const BLOCK: &[u8] = include_bytes!("fixtures/bored-block.step");
    let sha256 = catallax_import::sha256_hex(BLOCK);
    let dec = &mut Decider::default();
    let step = StepId::new("part").unwrap();
    let opened = Arc::new(open_step(BLOCK, &sha256, &step, Default::default(), dec).unwrap());
    let import = json!({"id": "part", "op": "import_step",
        "file": {"name": "part.step", "sha256": sha256}, "pose": pose([0.0; 3])});
    let build = |steps: &[Value]| {
        let files = ImportFiles::from([(sha256.clone(), BLOCK)]);
        let opened = OpenedFiles::from([(sha256.clone(), Arc::clone(&opened))]);
        let mut all = vec![import.clone()];
        all.extend(steps.iter().cloned());
        let dec = &mut Decider::default();
        match evaluate_outcome_with_opened(&recipe(&all), None, &files, &opened, dec) {
            Ok(EvaluationOutcome::Model(result)) if result.opened().is_some() => result,
            other => panic!("{other:?}"),
        }
    };
    let whole = 20.0 * 16.0 * 6.0 - 54.0 * PI;
    let inside = 18.0 * 14.0 - 16.0 * PI;
    let closed = shell("part", "1", &[]);
    let hole = json!({"id": "drilled", "op": "hole", "target": "wall", "diameter": "2",
        "depth": "through", "tip": "flat",
        "at": [{"id": "h", "point": ["-6", "4", "6"], "direction": ["0", "0", "-1"]}]});
    for (name, steps, expected) in [
        ("closed", vec![closed.clone()], whole - 4.0 * inside),
        (
            "open above",
            vec![shell("part", "1", &[[6.0, 6.0, 6.0]])],
            whole - 5.0 * inside,
        ),
        (
            "open above and at an end",
            vec![shell("part", "1", &[[6.0, 6.0, 6.0], [10.0, 0.0, 3.0]])],
            whole - 5.0 * (19.0 * 14.0 - 16.0 * PI),
        ),
        (
            "drilled after",
            vec![closed, hole],
            whole - 4.0 * inside - 2.0 * PI,
        ),
    ] {
        let found = volume(&build(&steps));
        assert!(
            (found / expected - 1.0).abs() < 1e-3,
            "{name}: {found} for {expected}"
        );
    }
    // Volumes by OpenCASCADE, of files whose wall it measures from both sides.
    let rod = |id: &str, at: P, r: &str, h: &str| json!({"id": id, "op": "cylinder", "radius": r, "height": h, "pose": pose(at)});
    let id = StepId::new("wall").unwrap();
    let pins = solid(&[
        block("a", [[0.0; 3], [60.0, 40.0, 12.0]]),
        rod("b", [15.0, 20.0, 12.0], "6", "10"),
        boolean("ab", "union", "a", "b"),
        rod("c", [45.0, 20.0, 12.0], "1.5", "10"),
        boolean("abc", "union", "ab", "c"),
    ]);
    let drilled = solid(&[
        block("a", [[0.0; 3], [60.0, 40.0, 16.0]]),
        json!({"id": "b", "op": "hole", "target": "a", "diameter": "6", "depth": {"blind": "8"},
            "tip": {"cone": "118"},
            "at": [{"id": "h", "point": ["15", "20", "16"], "direction": ["0", "0", "-1"]}]}),
    ]);
    let dec = &mut Decider::default();
    let hollow = pins.shell(&[], 2.0, &id, dec).unwrap();
    let found = volume_of(&hollow);
    assert!((found / 13_346.31 - 1.0).abs() < 3e-3, "pins: {found}");
    // The tip leaves its ball in the wall, and all of it is as thick as asked.
    let hollow = drilled.shell(&[], 1.5, &id, dec).unwrap();
    let under = [[15.0, 20.0, -1.0], [0.0, 0.0, 1.0]];
    let beside = [[15.0, 20.3, -1.0], [0.0, 0.0, 1.0]];
    let spans = hollow.spans_inside(&[under, beside], dec).unwrap();
    let tip = 8.0 - 3.0 / 59f64.to_radians().tan();
    // The line through the tip itself meets a corner and says nothing.
    assert_eq!(spans[0], None);
    let spans = spans[1].as_ref().unwrap();
    assert_eq!(spans.len(), 2, "{spans:?}");
    let ball = tip - (1.5f64 * 1.5 - 0.09).sqrt();
    assert!(
        (spans[1][0] - 1.0 - ball).abs() < 1e-6,
        "{spans:?} for {ball}"
    );
}
