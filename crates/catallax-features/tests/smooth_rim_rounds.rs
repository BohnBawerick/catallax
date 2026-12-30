//! Rounds along rims that run over many smooth spline faces.
//!
//! Nothing here asks how a strip was made. A ball that rests on two faces
//! touches the rounded body all along the arc between its two contacts. So from
//! the centre of such a ball, found on the faces alone, the body's boundary is
//! one radius away in every direction of that arc.

#[path = "../../catallax-mesh/tests/common/drawing.rs"]
mod drawing;

use std::collections::BTreeMap;

use catallax_features::form::form_surface;
use catallax_features::{
    EvaluationOutcome, ImportFiles, TolerantEvaluation, evaluate_incremental_outcome,
};
use catallax_import::tolerant::edit::{Blend, EditSolid};
use catallax_import::tolerant::opened::BodyView;
use catallax_mesh::preview::PreviewOptions;
use catallax_numbers::{Decider, with_operation_budget};
use catallax_recipe::{EdgeSelection, Recipe, StepId};
use catallax_topology::numerical::DEFAULT_WORK;
use serde_json::{Value, json};

#[allow(dead_code)]
mod form_cages;
use form_cages::fixture;

type V = [f64; 3];

fn along(a: V, d: V, s: f64) -> V {
    std::array::from_fn(|i| a[i] + d[i] * s)
}

/// A ball's centre with the directions of its two contacts.
type Ball = (V, [V; 2]);

/// Where the boundary is not one radius from a ball's centre along its arc.
/// `outside` says that the balls are outside the material.
fn off_the_ball(solid: &EditSolid, balls: &[Ball], radius: f64, outside: bool) -> Option<String> {
    let mut lines = Vec::new();
    for (centre, [a, b]) in balls {
        for share in [0.1, 0.3, 0.5, 0.7, 0.9] {
            let way: V = std::array::from_fn(|i| (1.0 - share) * a[i] + share * b[i]);
            let long = way.iter().map(|x| x * x).sum::<f64>().sqrt();
            lines.push([*centre, way.map(|x| x / long)]);
        }
    }
    let spans = solid.spans_inside(&lines, &mut Decider::default()).unwrap();
    let mut read = 0;
    for (line, spans) in lines.iter().zip(spans) {
        // A line that meets an edge of a strip says nothing.
        let Some(spans) = spans else { continue };
        read += 1;
        let reach = if outside {
            spans.iter().map(|s| s[0]).find(|t| *t > 0.0)
        } else {
            let own = spans.iter().find(|s| s[0] < 0.0 && s[1] > 0.0);
            own.map(|s| s[1])
        };
        if reach.is_none_or(|t| (t - radius).abs() > 1e-5) {
            return Some(format!("{reach:?} along {line:?}"));
        }
    }
    (10 * read < 9 * lines.len()).then(|| format!("only {read} of {} lines read", lines.len()))
}

fn block(id: &str, at: [i32; 3], size: [i32; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size.map(|x| x.to_string()),
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": at.map(|x| x.to_string())}})
}

fn boolean(id: &str, kind: &str, target: &str, tool: &str) -> Value {
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// The balls that rest on a form's faces and on a level plane, on the side of
/// the plane where `up` is positive.
fn balls_on_form(name: &str, level: f64, radius: f64, outside: bool) -> Vec<Ball> {
    let side = if outside { 1.0 } else { -1.0 };
    let mut out = Vec::new();
    for face in &form_surface(&fixture(name)).unwrap().faces {
        for k in 0..3 {
            let u = (f64::from(k) + 0.41) / 3.0;
            for turned in [false, true] {
                let read = |v: f64| {
                    let (p, n) = if turned { face.at(v, u) } else { face.at(u, v) };
                    (p, n, along(p, n, side * radius))
                };
                let height = |v: f64| read(v).2[2] - level - radius;
                for i in 0..32 {
                    let (mut low, mut high) = (f64::from(i) / 32.0, f64::from(i + 1) / 32.0);
                    let below = height(low) < 0.0;
                    if below == (height(high) < 0.0) {
                        continue;
                    }
                    for _ in 0..60 {
                        let middle = 0.5 * (low + high);
                        if (height(middle) < 0.0) == below {
                            low = middle;
                        } else {
                            high = middle;
                        }
                    }
                    let (p, n, centre) = read(low);
                    // The other half of the form was cut away.
                    if p[2] > level {
                        out.push((centre, [[0.0, 0.0, -1.0], n.map(|x| -side * x)]));
                    }
                }
            }
        }
    }
    out
}

/// A form cut level, or on a plate, and what is left below the level cut away.
struct Rim {
    form: &'static str,
    level: i32,
    /// A point near the edge that the round is asked for.
    near: [&'static str; 3],
    /// Whether the form stands on a plate, with the ball outside it.
    plate: bool,
    /// How far the boundary may be from a ball where it rests on two places at
    /// once, or nothing where it nowhere does.
    slack: f64,
}

fn rim(form: &'static str, level: i32, near: [&'static str; 3]) -> Rim {
    Rim {
        form,
        level,
        near,
        plate: form == "pod",
        slack: 1e-5,
    }
}

impl Rim {
    fn recipe(&self, radius: &str) -> Recipe {
        let level = self.level;
        let mut steps = vec![json!({"id": "form", "op": "form", "cage": fixture(self.form)})];
        if self.plate {
            steps.extend([
                block("tool", [-100, -45, -8], [200, 90, 8]),
                boolean("both", "union", "form", "tool"),
                block("low", [-200, -200, -408], [400, 400, 400]),
                boolean("cut", "subtract", "both", "low"),
            ]);
        } else {
            steps.extend([
                block("tool", [-200, -200, level - 400], [400, 400, 400]),
                boolean("cut", "subtract", "form", "tool"),
            ]);
        }
        steps.push(
            json!({"id": "round", "op": "fillet", "body": "cut", "radius": radius,
            "edges": [{"between": [{"step": "tool"}, {"step": "form"}], "near": self.near}]}),
        );
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": self.form,
            "steps": steps, "result": "round"});
        Recipe::parse(&recipe.to_string()).unwrap()
    }

    /// Rounds the rim within half the work of a step, and holds the result to
    /// every ball found on the form's faces alone.
    fn rolls(&self, radius: &str) {
        let name = format!("{} at {} rounded {radius}", self.form, self.level);
        let (built, work) = with_operation_budget(DEFAULT_WORK, || build(&self.recipe(radius)));
        let built = built.unwrap_or_else(|error| panic!("{name}: {error}"));
        let EvaluationOutcome::Tolerant(result) = built else {
            panic!("{name}: a rounded form states a tolerance")
        };
        assert!(work.used < DEFAULT_WORK / 2, "{name}: {work:?}");
        let tolerance = result.tolerance_mm().to_f64_nearest();
        assert!(tolerance < self.slack, "{name}: {tolerance}");
        let step = StepId::new("again").unwrap();
        let dec = &mut Decider::default();
        let solid = EditSolid::of_opened(result.opened(), &step, None, dec).unwrap();
        let radius: f64 = radius.parse().unwrap();
        let balls = balls_on_form(self.form, f64::from(self.level), radius, self.plate);
        assert!(balls.len() >= 12, "{name}: {}", balls.len());
        assert_eq!(
            off_the_ball(&solid, &balls, radius, self.plate),
            None,
            "{name}"
        );
        // The drawing leaves no face out and closes.
        let drawn = drawn_volume(&result).unwrap_or_else(|open| panic!("{name}: {open}"));
        assert!(drawn > 0.0, "{name}");
    }
}

fn build(recipe: &Recipe) -> Result<EvaluationOutcome, catallax_features::BuildError> {
    evaluate_incremental_outcome(recipe, None, &ImportFiles::new(), &mut Decider::default())
}

/// The volume of a body as it is drawn, or what keeps the drawing from closing.
fn drawn_volume(result: &TolerantEvaluation) -> Result<f64, String> {
    let mut volume = 0.0;
    for i in 0..result.opened().bodies().len() {
        let Some(BodyView::Tolerant { import, body }) = result.opened().body(i) else {
            return Err(format!("body {i} has no drawing within a tolerance"));
        };
        let dec = &mut Decider::default();
        let mesh = drawing::of_opened(import, body, &PreviewOptions::default(), dec).unwrap();
        if let Some(omission) = mesh.omitted.first() {
            return Err(format!("{omission:?}"));
        }
        let mut uses: BTreeMap<[usize; 2], i32> = BTreeMap::new();
        for triangle in &mesh.triangles {
            let [a, b, c] = triangle.vertices;
            for [x, y] in [[a, b], [b, c], [c, a]] {
                *uses.entry([x.min(y), x.max(y)]).or_default() += if x < y { 1 } else { -1 };
            }
            let [p, q, r] = [a, b, c].map(|v| mesh.positions[v]);
            volume += (0..3)
                .map(|k| {
                    let (l, m) = ((k + 1) % 3, (k + 2) % 3);
                    p[k] * (q[l] * r[m] - q[m] * r[l])
                })
                .sum::<f64>()
                / 6.0;
        }
        if let Some((edge, _)) = uses.iter().find(|(_, sum)| **sum != 0) {
            return Err(format!("open at {:?}", mesh.positions[edge[0]]));
        }
    }
    Ok(volume)
}

/// Rims of forms as a recipe makes and rounds them, from an edge that is near
/// a point: the run goes on from there over every face of the rim.
///
/// The first two refused before. A ball outside the pod's nose finds no place
/// beside the face at the edge, only on the next. The bottle's rim starts and
/// ends inside one face, whose two ends were taken for a corner. The mouse took
/// a hundred times as long, and refused from this edge.
#[test]
fn a_ball_rolls_round_the_rims_of_forms() {
    rim("pod", 0, ["-60", "15", "0"]).rolls("5");
    rim("bottle", 5, ["13", "30", "5"]).rolls("4");
    rim("mouse", 0, ["48.6", "6.9", "0"]).rolls("3");
    rim("palm-stone", 0, ["17", "26", "0"]).rolls("3");
}

/// Beside a bend little wider than the ball, planes square to the edge cross
/// each other before they reach the ball's centre, and the edges there were left
/// out. At 8 mm the centre all but stands still while the edge goes round.
#[test]
fn a_ball_rolls_round_bends_little_wider_than_itself() {
    let mouse = rim("mouse", 0, ["48.6", "6.9", "0"]);
    mouse.rolls("8");
    mouse.rolls("12");
    rim("mouse", 4, ["48.6", "6.9", "4"]).rolls("7");
    rim("palm-stone", 0, ["17", "26", "0"]).rolls("12");
}

/// The plane square to the edge also holds a ball on the other side of the pod.
/// The search went over to that one.
#[test]
fn a_ball_stays_on_its_side_of_a_nose() {
    rim("pod", 0, ["-60", "15", "0"]).rolls("16");
}

/// The ball goes over a corner of a face 0.013 mm before it comes to the end of
/// an edge, and 0.1 mm before it at 5.5 mm. A strip that short showed the last
/// digits of the edge's own direction, and folded.
#[test]
fn a_ball_goes_over_a_face_next_to_an_edges_end() {
    let mouse = rim("mouse", 4, ["48.6", "6.9", "4"]);
    mouse.rolls("4.5");
    mouse.rolls("5.5");
}

/// The mouse bends to 4.8 mm at one spot on each side. There a ball of 5 mm
/// rests on two places 0.034 mm apart, with 0.0000008 mm between it and the face
/// on the way from the one to the other.
#[test]
fn a_ball_rests_on_two_places_of_a_face_at_once() {
    let mouse = Rim {
        slack: 1e-4,
        ..rim("mouse", 4, ["48.6", "6.9", "4"])
    };
    mouse.rolls("5");
}

/// A contact that comes to the border of two faces 0.00001 mm from the end of
/// an edge goes over it there, and no strip starts off its face.
#[test]
fn a_ball_goes_over_a_border_at_an_edges_end() {
    rim("joint", 8, ["52", "6.5", "8"]).rolls("1");
}

/// The plate is 90 mm wide. A ball of 30 mm leaves it, and the refusal says so
/// and where.
#[test]
fn a_ball_too_large_for_its_plate_is_told_where() {
    let refused = build(&rim("pod", 0, ["-60", "15", "0"]).recipe("30"));
    let Err(catallax_features::BuildError::Geometry { refusal, .. }) = refused else {
        panic!(
            "a ball of 30 mm does not fit on the plate: {:?}",
            refused.is_ok()
        )
    };
    assert_eq!(refusal.code, "fillet.radius-too-large");
    assert!(refusal.detail.contains("near ("), "{}", refusal.detail);
}

/// The mouse as the app cuts it, with a square of 421 mm drawn 63 mm below. One
/// strip of its rim was so thin that its own sides crossed. The body was sound,
/// its drawing left that face out, and so it had no volume.
#[test]
fn a_rounded_rim_is_drawn_closed() {
    let corner = |x: &str, y: &str, id: &str| json!({"kind": "line", "id": id, "to": [x, y]});
    let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": "drawn", "result": "round",
        "steps": [
            {"id": "form", "op": "form", "cage": fixture("mouse")},
            {"id": "square", "op": "sketch",
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "-63"]},
                "loops": [[corner("210.5", "-210.5", "a"), corner("210.5", "210.5", "b"),
                    corner("-210.5", "210.5", "c"), corner("-210.5", "-210.5", "d")]]},
            {"id": "tool", "op": "extrude", "profile": "square", "distance": "63"},
            {"id": "cut", "op": "boolean", "kind": "subtract", "target": "form", "tool": "tool"},
            {"id": "round", "op": "fillet", "body": "cut", "radius": "3",
                "edges": [{"between": [{"step": "tool"}, {"step": "form"}]}]}]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let EvaluationOutcome::Tolerant(result) = build(&recipe).unwrap() else {
        panic!("a rounded form states a tolerance")
    };
    // OpenCASCADE's volume of the same file. Chords of 0.01 mm lie inside.
    let volume = drawn_volume(&result).unwrap();
    assert!((0.0..60.0).contains(&(142_191.93 - volume)), "{volume}");
}

/// A prism with a smooth wall of four spline faces has an exact model. Turned
/// off the axes in binary64 it is one of the bodies that are exact only within
/// a tolerance, and its rim is one run over the four faces.
#[test]
fn a_ball_rolls_round_the_rim_of_a_turned_prism() {
    let spans: [[[i32; 2]; 3]; 4] = [
        [[30, 11], [16, 20], [0, 20]],
        [[-16, 20], [-30, 11], [-30, 0]],
        [[-30, -9], [-12, -16], [0, -16]],
        [[12, -16], [30, -9], [30, 0]],
    ];
    let (height, radius) = (12.0, 3.0);
    let text = |p: [i32; 2]| p.map(|x| x.to_string());
    let wall: Vec<Value> = spans
        .iter()
        .enumerate()
        .map(|(i, [a, b, to])| {
            json!({"kind": "bezier", "id": format!("s{i}"), "controls": [text(*a), text(*b)],
                "to": text(*to)})
        })
        .collect();
    let recipe = json!({"format": catallax_recipe::FORMAT, "name": "prism", "result": "prism",
        "steps": [
            {"id": "outline", "op": "sketch", "loops": [wall],
                "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]}},
            {"id": "prism", "op": "extrude", "profile": "outline", "distance": "12"}]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    let exact = EditSolid::of_model(&built.model, built.result, dec).unwrap();
    // A turn about z, then one about x, and a shift.
    let ((s, c), (t, d)) = (0.7f64.sin_cos(), 0.4f64.sin_cos());
    let rows = [[c, -s, 0.0], [d * s, d * c, -t], [t * s, t * c, d]];
    let shift = [3.1, -7.7, 11.3];
    let turned = |p: V| -> V {
        std::array::from_fn(|i| rows[i].iter().zip(p).map(|(a, b)| a * b).sum::<f64>())
    };
    let edges: EdgeSelection = serde_json::from_value(json!([{"between": [
        {"step": "prism", "role": "end"},
        {"step": "prism", "role": {"side": {"segment": "s1"}}}]}]))
    .unwrap();
    let rounded = exact
        .placed(rows, shift, &Clone::clone)
        .blend(
            &edges,
            Blend::Round(radius),
            false,
            &StepId::new("round").unwrap(),
            dec,
        )
        .unwrap();
    assert!(rounded.tolerance_mm() < 1e-5, "{}", rounded.tolerance_mm());
    let mut balls = Vec::new();
    let mut from = [30.0, 0.0];
    for span in spans {
        let [a, b, to] = span.map(|p| p.map(f64::from));
        for k in 0..6 {
            let t = (f64::from(k) + 0.43) / 6.0;
            let s = 1.0 - t;
            let at = |i: usize| {
                let p = s * s * s * from[i] + 3.0 * s * s * t * a[i] + 3.0 * s * t * t * b[i];
                let d =
                    s * s * (a[i] - from[i]) + 2.0 * s * t * (b[i] - a[i]) + t * t * (to[i] - b[i]);
                (p + t * t * t * to[i], d)
            };
            let ([x, dx], [y, dy]) = (<[f64; 2]>::from(at(0)), <[f64; 2]>::from(at(1)));
            let long = dx.hypot(dy);
            let out = [dy / long, -dx / long, 0.0];
            let centre = along([x, y, height - radius], out, -radius);
            let place = turned(centre);
            let centre = std::array::from_fn(|i| place[i] + shift[i]);
            balls.push((centre, [turned([0.0, 0.0, 1.0]), turned(out)]));
        }
        from = to;
    }
    assert_eq!(off_the_ball(&rounded, &balls, radius, false), None);
}
