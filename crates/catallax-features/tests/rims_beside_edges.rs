//! Rounds and bevels of hole rims together with the edges round them. Each
//! strip changes a small region, and two strips whose regions stay apart build
//! together however their full cylinders, tori and cones cross elsewhere.
//!
//! The volumes are worked by hand. At a depth `t` below the face the outline
//! has moved by `d(t)`, so its area is `A - P d + K d^2`, and a hole's is
//! `A + P d + K d^2`, where `K` sums `cot(angle / 2)` over sharp corners and
//! is pi for a circle. OpenCASCADE's fillets and chamfers give the same
//! volumes and refuse the same sizes.

use std::f64::consts::PI;

use catallax_features::{BuildError, evaluate, fillet::radius_limit};
use catallax_measure::{Accuracy, volume};
use catallax_numbers::{BudgetPolicy, Decider, Rational, Refusal};
use catallax_recipe::Recipe;
use serde_json::{Value, json};

/// One closed outline: its segments, area, perimeter and corner sum.
struct Outline {
    segments: Vec<Value>,
    area: f64,
    perimeter: f64,
    corners: f64,
}

fn circle(id: &str, centre: [&str; 2], radius: &str) -> Outline {
    let r: f64 = radius.parse().unwrap();
    Outline {
        segments: vec![json!({"kind": "circle", "id": id, "centre": centre, "radius": radius})],
        area: PI * r * r,
        perimeter: 2.0 * PI * r,
        corners: PI,
    }
}

fn polygon(id: &str, points: &[[i32; 2]]) -> Outline {
    let n = points.len();
    let at = |i: usize| points[i % n].map(f64::from);
    let mut outline = Outline {
        segments: Vec::new(),
        area: 0.0,
        perimeter: 0.0,
        corners: 0.0,
    };
    for i in 0..n {
        let ([x, y], [nx, ny], [px, py]) = (at(i), at(i + 1), at(i + n - 1));
        outline
            .segments
            .push(json!({"kind": "line", "id": format!("{id}{i}"),
            "to": points[(i + 1) % n].map(|v| v.to_string())}));
        outline.area += (x * ny - nx * y) / 2.0;
        outline.perimeter += (nx - x).hypot(ny - y);
        let angle = ((py - y).atan2(px - x) - (ny - y).atan2(nx - x)).rem_euclid(2.0 * PI);
        outline.corners += 1.0 / (angle / 2.0).tan();
    }
    outline
}

/// A slot along x from `[x0, y]` to `[x1, y]`.
fn slot(id: &str, [x0, x1]: [i32; 2], y: i32, r: i32) -> Outline {
    let p = |x: i32, y: i32| [x.to_string(), y.to_string()];
    let name = |part: &str| format!("{id}-{part}");
    let long = f64::from(x1 - x0);
    let radius = f64::from(r);
    Outline {
        segments: vec![
            json!({"kind": "line", "id": name("low"), "to": p(x1, y - r)}),
            json!({"kind": "arc", "id": name("right"), "centre": p(x1, y), "to": p(x1, y + r), "turn": "ccw"}),
            json!({"kind": "line", "id": name("high"), "to": p(x0, y + r)}),
            json!({"kind": "arc", "id": name("left"), "centre": p(x0, y), "to": p(x0, y - r), "turn": "ccw"}),
        ],
        area: 2.0 * radius * long + PI * radius * radius,
        perimeter: 2.0 * long + 2.0 * PI * radius,
        corners: PI,
    }
}

/// The volume a recipe builds, or why it does not.
fn measured(recipe: &Value) -> Result<f64, Refusal> {
    let mut dec = Decider::new(BudgetPolicy {
        max_work: 100_000_000,
        ..Default::default()
    });
    match evaluate(&Recipe::parse(&recipe.to_string()).unwrap(), &mut dec) {
        Ok(built) => volume(&built.model, built.result, &Accuracy::default(), &mut dec)
            .map(|v| f64::midpoint(v.value.lo.to_f64_nearest(), v.value.hi.to_f64_nearest())),
        Err(BuildError::Geometry { refusal, .. }) => Err(refusal),
        Err(BuildError::Recipe(error)) => panic!("invalid test recipe: {error:?}"),
    }
}

const FLAT: [&str; 4] = ["1", "0", "0", "0"];
/// No edge or axis stays along a coordinate axis.
const TILTED: [&str; 4] = ["5", "1", "2", "3"];

/// A plate of the first outline with the others as through holes.
struct Plate {
    height: i32,
    outlines: Vec<Outline>,
    rotation: [&'static str; 4],
}

impl Plate {
    /// Rounds or bevels every edge of the chosen outlines on the given faces,
    /// and the volume that has to leave.
    fn blended(
        &self,
        operation: &str,
        size: &str,
        faces: &[&str],
        chosen: &[usize],
    ) -> (Result<f64, Refusal>, f64) {
        let r = Rational::parse(size).unwrap().to_f64_nearest();
        let [first, second] = if operation == "fillet" {
            [r * r * (1.0 - PI / 4.0), r.powi(3) * (5.0 / 3.0 - PI / 2.0)]
        } else {
            [r * r / 2.0, r.powi(3) / 3.0]
        };
        let height = f64::from(self.height);
        let mut want = 0.0;
        let mut edges = Vec::new();
        for (i, outline) in self.outlines.iter().enumerate() {
            let hole = if i == 0 { 1.0 } else { -1.0 };
            want += hole * outline.area * height;
            if !chosen.contains(&i) {
                continue;
            }
            for face in faces {
                want -= outline.perimeter * first - hole * outline.corners * second;
                edges.extend(outline.segments.iter().map(|segment| {
                    json!({"between": [{"step": "plate", "role": face},
                        {"step": "plate", "role": {"side": {"segment": segment["id"]}}}]})
                }));
            }
        }
        let loops: Vec<_> = self.outlines.iter().map(|o| &o.segments).collect();
        let size_name = if operation == "fillet" {
            "radius"
        } else {
            "distance"
        };
        let recipe = json!({"format": "catallax-recipe/3", "name": "rims", "result": "blend",
        "steps": [
            {"id": "section", "op": "sketch", "loops": loops,
                "plane": {"rotation": self.rotation, "translation": ["11", "4", "-9"]}},
            {"id": "plate", "op": "extrude", "profile": "section",
                "distance": self.height.to_string()},
            {"id": "blend", "op": operation, "body": "plate", "edges": edges, size_name: size}
        ]});
        (measured(&recipe), want)
    }
}

/// 60 x 40 x 10 with a hole of radius 5, 15 from the nearest side: the rounds
/// of the rim and of that side meet at 5.
fn plate(rotation: [&'static str; 4]) -> Plate {
    Plate {
        height: 10,
        outlines: vec![
            polygon("side", &[[0, 0], [60, 0], [60, 40], [0, 40]]),
            circle("bore", ["40", "25"], "5"),
        ],
        rotation,
    }
}

#[test]
fn a_plate_and_its_hole_round_together_until_the_rounds_meet() {
    for rotation in [FLAT, TILTED] {
        let plate = plate(rotation);
        for operation in ["fillet", "chamfer"] {
            for size in ["1", "2", "3", "4", "4.9", "4.99"] {
                for faces in [&["end"][..], &["end", "start"]] {
                    let (got, want) = plate.blended(operation, size, faces, &[0, 1]);
                    let got = got.unwrap_or_else(|e| panic!("{operation} {size} {faces:?}: {e:?}"));
                    assert!(
                        (got - want).abs() < 1e-6 * want,
                        "{operation} {size}: {got} {want}"
                    );
                }
            }
            for size in ["5", "6", "30"] {
                let (got, _) = plate.blended(operation, size, &["end"], &[0, 1]);
                let refusal = got.expect_err("the strips meet on the top face");
                if operation == "fillet" {
                    assert!(
                        refusal.detail.contains("the rounds of two edges meet"),
                        "{refusal:?}"
                    );
                    assert!(refusal.detail.contains("exactly 5 mm"), "{refusal:?}");
                    assert!(refusal.detail.contains("bore"), "{refusal:?}");
                }
                if let Some(limit) = radius_limit(&refusal) {
                    assert_eq!(limit, Rational::from_i64(5), "{refusal:?}");
                }
            }
        }
    }
}

/// Parts that did not lead to the rule, each to just under the size at which
/// its strips meet.
#[test]
fn rims_beside_other_rims_and_slanted_edges_build_to_where_they_meet() {
    let all = |plate: &Plate| (0..plate.outlines.len()).collect::<Vec<_>>();
    for rotation in [FLAT, TILTED] {
        for (what, height, outlines, size, over) in [
            // The holes are 13 across and 13 up from each other: they meet at
            // (13 sqrt 2 - 10) / 2 = 4.19.
            (
                "two holes on a diagonal",
                12,
                vec![
                    polygon("side", &[[0, 0], [80, 0], [80, 60], [0, 60]]),
                    circle("first", ["30", "20"], "5"),
                    circle("second", ["43", "33"], "5"),
                ],
                "4.19",
                "4.2",
            ),
            // The incircle of the 60, 80, 100 triangle has radius 20.
            (
                "a triangle round its hole",
                10,
                vec![
                    polygon("side", &[[0, 0], [80, 0], [0, 60]]),
                    circle("bore", ["20", "20"], "8"),
                ],
                "5.99",
                "6",
            ),
            // One rim round the other, 20 - 9 - 5 apart at the narrow side.
            (
                "an off-centre tube",
                20,
                vec![
                    circle("wall", ["0", "0"], "20"),
                    circle("bore", ["3", "4"], "9"),
                ],
                "2.99",
                "3",
            ),
        ] {
            let plate = Plate {
                height,
                outlines,
                rotation,
            };
            for operation in ["fillet", "chamfer"] {
                let (got, want) = plate.blended(operation, size, &["end"], &all(&plate));
                let got = got.unwrap_or_else(|e| panic!("{what}, {operation}: {e:?}"));
                assert!(
                    (got - want).abs() < 1e-6 * want,
                    "{what}, {operation}: {got} {want}"
                );
                let (got, _) = plate.blended(operation, over, &["end"], &all(&plate));
                assert!(got.is_err(), "{what}, {operation} {over}");
            }
        }
    }
}

#[test]
fn slots_square_holes_and_round_ends_round_beside_the_edges_near_them() {
    let outer = || polygon("side", &[[0, 0], [80, 0], [80, 60], [0, 60]]);
    for (what, outlines, size) in [
        ("slot", vec![outer(), slot("slot", [25, 55], 30, 6)], "4.5"),
        // The two round ends are half circles 4 apart.
        (
            "short slot",
            vec![outer(), slot("slot", [38, 42], 30, 6)],
            "4.5",
        ),
        (
            "square",
            vec![
                outer(),
                polygon("window", &[[20, 20], [40, 20], [40, 40], [20, 40]]),
            ],
            "4.9",
        ),
        // Each hole is centred in a round end 9 wide of it.
        (
            "link",
            vec![
                slot("side", [0, 50], 0, 15),
                circle("left", ["0", "0"], "6"),
                circle("right", ["50", "0"], "6"),
            ],
            "4.4",
        ),
    ] {
        let all: Vec<_> = (0..outlines.len()).collect();
        let plate = Plate {
            height: 12,
            outlines,
            rotation: TILTED,
        };
        for operation in ["fillet", "chamfer"] {
            let (got, want) = plate.blended(operation, size, &["end"], &all);
            let got = got.unwrap_or_else(|e| panic!("{what}, {operation}: {e:?}"));
            assert!(
                (got - want).abs() < 1e-6 * want,
                "{what}, {operation}: {got} {want}"
            );
        }
    }
}

/// The rounds of an inward corner run on to where they meet, past both walls.
/// A square hole's reaches (r, r) out from its corner, so the round of a hole
/// `off` along both sides is sqrt(2) (off - r) - 5 - r away from it. Two square
/// holes corner to corner each reach r, so they need off > 2 r.
#[test]
fn rounds_at_inward_corners_keep_off_what_stands_beside_the_corner() {
    let window = |id: &str, [x, y]: [i32; 2]| {
        polygon(id, &[[x, y], [x + 20, y], [x + 20, y + 20], [x, y + 20]])
    };
    for rotation in [FLAT, TILTED] {
        for (what, second, builds) in [
            ("a hole 9 off", circle("second", ["49", "49"], "5"), false),
            (
                "a hole 10.3 off",
                circle("second", ["50.3", "50.3"], "5"),
                false,
            ),
            (
                "a hole 10.4 off",
                circle("second", ["50.4", "50.4"], "5"),
                true,
            ),
            ("a square hole 7 off", window("second", [47, 47]), false),
            ("a square hole 9 off", window("second", [49, 49]), true),
        ] {
            let plate = Plate {
                height: 12,
                outlines: vec![
                    polygon("side", &[[0, 0], [100, 0], [100, 80], [0, 80]]),
                    window("first", [20, 20]),
                    second,
                ],
                rotation,
            };
            for operation in ["fillet", "chamfer"] {
                let (got, want) = plate.blended(operation, "4", &["end"], &[0, 1, 2]);
                match got {
                    Ok(got) => assert!(
                        builds && (got - want).abs() < 1e-6 * want,
                        "{what}, {operation}: {got} {want}"
                    ),
                    Err(refusal) => assert!(!builds, "{what}, {operation}: {refusal:?}"),
                }
            }
        }
    }
}

/// Two steps, an outline drawn up by `height` with one fillet over `edges`.
fn rounded_prism(points: &[[i32; 2]], height: &str, radius: &str, edges: &[[Value; 2]]) -> Value {
    let edges: Vec<_> = edges.iter().map(|e| json!({"between": e})).collect();
    json!({"format": "catallax-recipe/3", "name": "prism", "result": "round", "steps": [
        {"id": "section", "op": "sketch", "loops": [polygon("side", points).segments],
            "plane": {"rotation": FLAT, "translation": ["0", "0", "0"]}},
        {"id": "p", "op": "extrude", "profile": "section", "distance": height},
        {"id": "round", "op": "fillet", "body": "p", "radius": radius, "edges": edges}
    ]})
}
fn side(index: usize) -> Value {
    json!({"step": "p", "role": {"side": {"segment": format!("side{index}")}}})
}

/// The two inner top edges of a U with legs 30 wide and a gap of 10 round away
/// from each other, so the gap between them says nothing of the radius that
/// fits. The width of a leg does.
#[test]
fn rounds_that_move_apart_name_the_width_they_leave() {
    let outline = [
        [0, 0],
        [70, 0],
        [70, 60],
        [40, 60],
        [40, 20],
        [30, 20],
        [30, 60],
        [0, 60],
    ];
    let end = || json!({"step": "p", "role": "end"});
    let round = |radius: &str| {
        measured(&rounded_prism(
            &outline,
            "40",
            radius,
            &[[end(), side(3)], [end(), side(5)]],
        ))
    };
    let want = (70.0 * 60.0 - 400.0) * 40.0 - 80.0 * 29.0 * 29.0 * (1.0 - PI / 4.0);
    let got = round("29").unwrap();
    assert!((got - want).abs() < 1e-6 * want, "{got} {want}");
    let refusal = round("31").unwrap_err();
    assert_eq!(
        radius_limit(&refusal),
        Some(Rational::from_i64(30)),
        "{refusal:?}"
    );
}

/// The foot and the top of a wall 2 high share it, so their rounds meet at 1.
/// Past that neither their cylinders nor their tori touch, although both rounds
/// have used the middle of the wall.
#[test]
fn the_foot_and_the_top_of_a_low_wall_round_until_they_meet_on_it() {
    let step = |radius: &str| {
        let outline = [[0, 0], [40, 0], [40, 10], [20, 10], [20, 12], [0, 12]];
        measured(&rounded_prism(
            &outline,
            "30",
            radius,
            &[[side(2), side(3)], [side(3), side(4)]],
        ))
    };
    let boss = |radius: &str| {
        let pose = |z: &str| json!({"rotation": FLAT, "translation": ["0", "0", z]});
        let wall = json!({"step": "boss", "role": {"side": {"segment": "wall"}}});
        measured(
            &json!({"format": "catallax-recipe/3", "name": "boss", "result": "round", "steps": [
                {"id": "p", "op": "cylinder", "radius": "30", "height": "10", "pose": pose("0")},
                {"id": "boss", "op": "cylinder", "radius": "8", "height": "2", "pose": pose("10")},
                {"id": "body", "op": "boolean", "kind": "union", "target": "p", "tool": "boss"},
                {"id": "round", "op": "fillet", "body": "body", "radius": radius, "edges": [
                    {"between": [{"step": "p", "role": "end"}, wall]},
                    {"between": [{"step": "boss", "role": "end"}, wall]}
                ]}
            ]}),
        )
    };
    let r: f64 = 0.95;
    let second = r.powi(3) * (5.0 / 3.0 - PI / 2.0);
    // What the foot of a straight wall gains its top loses. A round boss gains
    // more, since the foot lies outside its wall and the top inside it.
    for (what, got, want) in [
        ("step", step("0.95"), 13_200.0),
        ("boss", boss("0.95"), 9128.0 * PI + 2.0 * PI * second),
    ] {
        let got = got.unwrap_or_else(|e| panic!("{what}: {e:?}"));
        assert!((got - want).abs() < 1e-6 * want, "{what}: {got} {want}");
    }
    for radius in ["1.01", "1.5", "1.9"] {
        for (what, got) in [("step", step(radius)), ("boss", boss(radius))] {
            let refusal = got.expect_err("the rounds overlap on the wall");
            assert!(
                refusal.detail.contains("the rounds of two edges meet")
                    && refusal.detail.contains("exactly 1 mm"),
                "{what} {radius}: {refusal:?}"
            );
        }
    }
}
