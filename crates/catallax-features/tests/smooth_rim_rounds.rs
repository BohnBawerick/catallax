//! Rounds along rims that run over many smooth spline faces.
//!
//! Nothing here asks how a strip was made. A ball that rests on two faces
//! touches the rounded body all along the arc between its two contacts. So from
//! the centre of such a ball, found on the faces alone, the body's boundary is
//! one radius away in every direction of that arc.

use catallax_features::form::form_surface;
use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::{Blend, EditSolid};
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

/// Rims of forms as a recipe makes and rounds them, from an edge that is near
/// a point: the run goes on from there over every face of the rim.
///
/// The first two refused before. A ball outside the pod's nose finds no place
/// beside the face at the edge, only on the next. The bottle's rim starts and
/// ends inside one face, whose two ends were taken for a corner. The mouse took
/// a hundred times as long, and refused from this edge.
#[test]
fn a_ball_rolls_round_the_rims_of_forms() {
    let below = |level: i32| {
        vec![
            block("tool", [-200, -200, level - 400], [400, 400, 400]),
            boolean("cut", "subtract", "form", "tool"),
        ]
    };
    let on_a_plate = vec![
        block("tool", [-100, -45, -8], [200, 90, 8]),
        boolean("both", "union", "form", "tool"),
        block("low", [-200, -200, -408], [400, 400, 400]),
        boolean("cut", "subtract", "both", "low"),
    ];
    for (name, steps, level, radius, near, outside) in [
        ("pod", on_a_plate, 0, 5, ["-60", "15", "0"], true),
        ("bottle", below(5), 5, 4, ["13", "30", "5"], false),
        ("mouse", below(0), 0, 3, ["48.6", "6.9", "0"], false),
        ("palm-stone", below(0), 0, 3, ["17", "26", "0"], false),
    ] {
        let mut all = vec![json!({"id": "form", "op": "form", "cage": fixture(name)})];
        all.extend(steps);
        all.push(json!({"id": "round", "op": "fillet", "body": "cut",
            "radius": radius.to_string(),
            "edges": [{"between": [{"step": "tool"}, {"step": "form"}], "near": near}]}));
        let recipe = json!({"format": catallax_recipe::FORMAT_V6, "name": name,
            "steps": all, "result": "round"});
        let recipe = Recipe::parse(&recipe.to_string()).unwrap();
        let (built, work) = with_operation_budget(DEFAULT_WORK, || {
            evaluate_incremental_outcome(
                &recipe,
                None,
                &ImportFiles::new(),
                &mut Decider::default(),
            )
        });
        let built = built.unwrap_or_else(|error| panic!("{name}: {error}"));
        let EvaluationOutcome::Tolerant(result) = built else {
            panic!("{name}: a rounded form states a tolerance")
        };
        assert!(work.used < DEFAULT_WORK / 2, "{name}: {work:?}");
        let tolerance = result.tolerance_mm().to_f64_nearest();
        assert!(tolerance < 1e-5, "{name}: {tolerance}");
        let step = StepId::new("again").unwrap();
        let dec = &mut Decider::default();
        let solid = EditSolid::of_opened(result.opened(), &step, None, dec).unwrap();
        let balls = balls_on_form(name, f64::from(level), f64::from(radius), outside);
        assert!(balls.len() >= 12, "{name}: {}", balls.len());
        let wrong = off_the_ball(&solid, &balls, f64::from(radius), outside);
        assert_eq!(wrong, None, "{name}");
    }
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
