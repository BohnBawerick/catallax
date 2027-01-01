//! Slot ends: a slot with a floor is blind wherever and however the floor
//! lies, and a slot with no floor goes through, also across two walls.

use catallax_app::recognition::{Recognised, recognise};
use catallax_features::evaluate;
use catallax_numbers::Decider;
use catallax_recipe::Recipe;
use serde_json::{Value, json};

fn num(value: f64) -> String {
    let rounded = (value * 1e9).round() / 1e9;
    let mut text = format!("{rounded:.9}");
    while text.ends_with('0') {
        text.pop();
    }
    if text.ends_with('.') {
        text.pop();
    }
    if text == "-0" {
        "0".to_owned()
    } else {
        text
    }
}

/// A rigid placement: `raw` is the quaternion written to the recipe and `q`
/// is its unit copy, used to place coordinates in the rotated part.
#[derive(Clone, Copy)]
struct Frame {
    raw: [f64; 4],
    q: [f64; 4],
}

impl Frame {
    fn new(raw: [f64; 4]) -> Self {
        let length = raw.iter().map(|x| x * x).sum::<f64>().sqrt();
        let q = raw.map(|x| x / length);
        Self { raw, q }
    }

    fn identity() -> Self {
        Self::new([1.0, 0.0, 0.0, 0.0])
    }

    fn rotate(&self, p: [f64; 3]) -> [f64; 3] {
        let [w, x, y, z] = self.q;
        [
            (1.0 - 2.0 * (y * y + z * z)) * p[0]
                + 2.0 * (x * y - z * w) * p[1]
                + 2.0 * (x * z + y * w) * p[2],
            2.0 * (x * y + z * w) * p[0]
                + (1.0 - 2.0 * (x * x + z * z)) * p[1]
                + 2.0 * (y * z - x * w) * p[2],
            2.0 * (x * z - y * w) * p[0]
                + 2.0 * (y * z + x * w) * p[1]
                + (1.0 - 2.0 * (x * x + y * y)) * p[2],
        ]
    }

    fn pose(&self, at: [f64; 3]) -> Value {
        let t = self.rotate(at);
        json!({
            "rotation": self.raw.map(num),
            "translation": t.map(num),
        })
    }
}

fn block(id: &str, size: [f64; 3], at: [f64; 3], frame: Frame) -> Value {
    json!({
        "id": id,
        "op": "block",
        "size": size.map(num),
        "pose": frame.pose(at),
    })
}

fn cylinder(id: &str, radius: f64, height: f64, at: [f64; 3], frame: Frame) -> Value {
    json!({
        "id": id,
        "op": "cylinder",
        "radius": num(radius),
        "height": num(height),
        "pose": frame.pose(at),
    })
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({
        "id": id,
        "op": "boolean",
        "kind": kind,
        "target": target,
        "tool": tool,
    })
}

fn recognise_steps(name: &str, steps: Vec<Value>, result: &str) -> Recognised {
    let text = json!({
        "format": "catallax-recipe/3",
        "name": name,
        "steps": steps,
        "result": result,
    })
    .to_string();
    let recipe = Recipe::parse(&text).unwrap_or_else(|error| panic!("{name}: {error:?}"));
    let built = evaluate(&recipe, &mut Decider::default())
        .unwrap_or_else(|error| panic!("{name}: {error:?}"));
    recognise(&built.model, built.result, &mut Decider::default())
        .unwrap_or_else(|error| panic!("{name}: {error:?}"))
}

/// A capsule tool: two round ends of radius `radius` at `[x, y]` joined by a
/// box, from `z_low` up to `z_high`, in the local frame of `frame`.
fn capsule(
    prefix: &str,
    radius: f64,
    ends: [[f64; 2]; 2],
    y: f64,
    z_low: f64,
    z_high: f64,
    frame: Frame,
) -> (Vec<Value>, String) {
    let [[x0, _], [x1, _]] = ends;
    let height = z_high - z_low;
    let low = x0.min(x1);
    let wide = (x1 - x0).abs();
    let first = format!("{prefix}c0");
    let second = format!("{prefix}c1");
    let join = format!("{prefix}b");
    let union_ends = format!("{prefix}u0");
    let union_all = format!("{prefix}u1");
    let steps = vec![
        cylinder(&first, radius, height, [x0, y, z_low], frame),
        cylinder(&second, radius, height, [x1, y, z_low], frame),
        block(
            &join,
            [wide, 2.0 * radius, height],
            [low, y - radius, z_low],
            frame,
        ),
        boolean(&union_ends, "union", &first, &second),
        boolean(&union_all, "union", &union_ends, &join),
    ];
    (steps, union_all)
}

/// A block with one slot cut through it, its capsule tool cut to `z_low` so
/// that a floor lies there when `z_low` is inside the block.
fn blind_or_through(
    name: &str,
    block_size: [f64; 3],
    frame: Frame,
    radius: f64,
    ends: [[f64; 2]; 2],
    y: f64,
    depth: f64,
) -> Recognised {
    let height = block_size[2];
    let z_low = height - depth;
    let z_high = height + 1.0;
    let mut steps = vec![block("base", block_size, [0.0, 0.0, 0.0], frame)];
    let (tool_steps, tool) = capsule("t", radius, ends, y, z_low, z_high, frame);
    steps.extend(tool_steps);
    steps.push(boolean("cut", "subtract", "base", &tool));
    recognise_steps(name, steps, "cut")
}

fn through_slot(
    name: &str,
    block_size: [f64; 3],
    frame: Frame,
    radius: f64,
    ends: [[f64; 2]; 2],
    y: f64,
) -> Recognised {
    let mut steps = vec![block("base", block_size, [0.0, 0.0, 0.0], frame)];
    let (tool_steps, tool) = capsule("t", radius, ends, y, -1.0, block_size[2] + 1.0, frame);
    steps.extend(tool_steps);
    steps.push(boolean("cut", "subtract", "base", &tool));
    recognise_steps(name, steps, "cut")
}

fn check(name: &str, found: &Recognised, count: usize, width: f64, length: f64, through: bool) {
    assert!(found.unread.is_empty(), "{name}: unread faces: {:?}", found.unread);
    assert_eq!(
        found.slots.len(),
        count,
        "{name}: wanted {count} slots, found {:#?}",
        found.slots
    );
    for slot in &found.slots {
        assert!(
            (slot.width - width).abs() <= 0.15,
            "{name}: width {} wanted {width}",
            slot.width
        );
        assert!(
            (slot.length - length).abs() <= 0.15,
            "{name}: length {} wanted {length}",
            slot.length
        );
        assert_eq!(
            slot.through,
            Some(through),
            "{name}: through={:?} wanted {through}",
            slot.through
        );
    }
}

/// The 8 mm wide, 28 mm long, 7 mm deep slot of the readers check, built from
/// a fused capsule tool in a 70 x 40 x 18 block.
fn blind_slot(name: &str, frame: Frame) -> Recognised {
    blind_or_through(
        name,
        [70.0, 40.0, 18.0],
        frame,
        4.0,
        [[20.0, 20.0], [40.0, 20.0]],
        20.0,
        7.0,
    )
}

#[test]
fn a_blind_slot_with_a_split_floor_is_blind() {
    let found = blind_slot("blind", Frame::identity());
    check("blind split floor", &found, 1, 8.0, 28.0, false);
}

#[test]
fn a_blind_slot_at_an_odd_angle_is_blind() {
    let found = blind_slot("blind rotated", Frame::new([7.0, 2.0, 3.0, 5.0]));
    check("blind odd angle", &found, 1, 8.0, 28.0, false);
}

#[test]
fn a_two_millimetre_part_has_a_blind_slot() {
    let found = blind_or_through(
        "blind tiny",
        [2.0, 2.0, 2.0],
        Frame::identity(),
        0.2,
        [[0.8, 1.0], [1.2, 1.0]],
        1.0,
        0.5,
    );
    check("tiny blind", &found, 1, 0.4, 0.8, false);
}

#[test]
fn a_five_hundred_millimetre_part_has_a_blind_slot() {
    let found = blind_or_through(
        "blind large",
        [500.0, 300.0, 200.0],
        Frame::identity(),
        30.0,
        [[200.0, 150.0], [300.0, 150.0]],
        150.0,
        50.0,
    );
    check("large blind", &found, 1, 60.0, 160.0, false);
}

#[test]
fn a_blind_slot_with_a_stepped_floor_is_blind() {
    let frame = Frame::identity();
    let height = 18.0;
    let mut steps = vec![block("base", [70.0, 40.0, 18.0], [0.0; 3], frame)];
    let (tool_steps, tool) = capsule(
        "t",
        4.0,
        [[20.0, 20.0], [40.0, 20.0]],
        20.0,
        height - 5.0,
        height + 1.0,
        frame,
    );
    steps.extend(tool_steps);
    // A deeper pocket in the middle of the floor leaves a step.
    steps.push(block(
        "step",
        [12.0, 4.0, 10.0],
        [24.0, 18.0, height - 10.0],
        frame,
    ));
    steps.push(boolean("tool", "union", &tool, "step"));
    steps.push(boolean("cut", "subtract", "base", "tool"));
    let found = recognise_steps("stepped", steps, "cut");
    check("stepped floor", &found, 1, 8.0, 28.0, false);
}

#[test]
fn a_blind_slot_open_at_one_side_is_blind() {
    // The capsule is tangent to the block's y = 0 side, so one side of the
    // slot is open and its floor still closes the other end.
    let found = blind_or_through(
        "open side blind",
        [70.0, 40.0, 18.0],
        Frame::identity(),
        4.0,
        [[20.0, 4.0], [40.0, 4.0]],
        4.0,
        7.0,
    );
    check("open side blind", &found, 1, 8.0, 28.0, false);
}

#[test]
fn a_blind_slot_with_a_slanted_floor_is_blind() {
    let frame = Frame::identity();
    let mut steps = vec![block("base", [70.0, 40.0, 18.0], [0.0; 3], frame)];
    // The capsule runs clear through the block and is cut by a tilted box
    // whose bottom plane is the slanted floor.
    let (tool_steps, tool) = capsule(
        "t",
        4.0,
        [[20.0, 20.0], [40.0, 20.0]],
        20.0,
        -1.0,
        19.0,
        frame,
    );
    steps.extend(tool_steps);
    let tilt = Frame::new([10.0, 0.0, 2.0, 0.0]);
    let plane = [30.0, 20.0, 12.0];
    let size = [300.0, 200.0, 100.0];
    let half = tilt.rotate([size[0] / 2.0, size[1] / 2.0, 0.0]);
    let origin = std::array::from_fn(|i| plane[i] - half[i]);
    steps.push(block("tilt", size, origin, tilt));
    steps.push(boolean("slanted", "intersect", &tool, "tilt"));
    steps.push(boolean("cut", "subtract", "base", "slanted"));
    let found = recognise_steps("slanted floor", steps, "cut");
    check("slanted floor", &found, 1, 8.0, 28.0, false);
}

#[test]
fn a_through_slot_stays_through() {
    let found = through_slot(
        "through",
        [70.0, 40.0, 14.0],
        Frame::identity(),
        5.0,
        [[22.0, 20.0], [44.0, 20.0]],
        20.0,
    );
    check("through", &found, 1, 10.0, 32.0, true);
}

#[test]
fn a_through_slot_at_an_odd_angle_stays_through() {
    let found = through_slot(
        "through rotated",
        [100.0, 60.0, 20.0],
        Frame::new([5.0, 1.0, 2.0, 3.0]),
        6.0,
        [[38.0, 30.0], [62.0, 30.0]],
        30.0,
    );
    check("through odd angle", &found, 1, 12.0, 36.0, true);
}

#[test]
fn a_through_slot_open_at_one_side_stays_through() {
    let found = through_slot(
        "through open side",
        [70.0, 40.0, 14.0],
        Frame::identity(),
        5.0,
        [[22.0, 5.0], [44.0, 5.0]],
        5.0,
    );
    check("through open side", &found, 1, 10.0, 32.0, true);
}

#[test]
fn a_slot_through_a_wall_into_a_hollow_stays_through() {
    let frame = Frame::identity();
    let mut steps = vec![
        block("base", [70.0, 40.0, 30.0], [0.0; 3], frame),
        block("void", [30.0, 20.0, 15.0], [20.0, 10.0, 5.0], frame),
        boolean("shell", "subtract", "base", "void"),
    ];
    // The tool passes through the 10 mm top wall and ends in the void.
    let (tool_steps, tool) = capsule(
        "t",
        4.0,
        [[25.0, 20.0], [45.0, 20.0]],
        20.0,
        19.0,
        31.0,
        frame,
    );
    steps.extend(tool_steps);
    steps.push(boolean("cut", "subtract", "shell", &tool));
    let found = recognise_steps("through wall into hollow", steps, "cut");
    check("into hollow", &found, 1, 8.0, 28.0, true);
}

#[test]
fn a_slot_through_two_walls_stays_through() {
    let frame = Frame::identity();
    let mut steps = vec![
        block("base", [70.0, 40.0, 30.0], [0.0; 3], frame),
        block("void", [30.0, 20.0, 20.0], [20.0, 10.0, 5.0], frame),
        boolean("shell", "subtract", "base", "void"),
    ];
    let (tool_steps, tool) = capsule(
        "t",
        4.0,
        [[25.0, 20.0], [45.0, 20.0]],
        20.0,
        -1.0,
        31.0,
        frame,
    );
    steps.extend(tool_steps);
    steps.push(boolean("cut", "subtract", "shell", &tool));
    let found = recognise_steps("through two walls", steps, "cut");
    check("two walls", &found, 2, 8.0, 28.0, true);
}
