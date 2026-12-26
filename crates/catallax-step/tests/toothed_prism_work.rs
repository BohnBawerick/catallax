//! A toothed prism is a body of many plain faces: planes and cylinders along
//! one direction, every cylinder with its own irrational radius. Writing it
//! costs a small, fixed amount for each face.
use catallax_features::evaluate;
use catallax_numbers::{Decider, OperationWork, Rational, with_operation_budget};
use catallax_recipe::Recipe;
use catallax_step::{Seams, StepOptions, write_step};
use catallax_topology::{BodyId, Model};
use serde_json::{Value, json};

type Point = [Rational; 2];

/// A ring of teeth round a bore. Each tooth is four arcs between points in
/// whole micrometres. An arc's centre lies on its chord's bisector, so both
/// ends are at exactly the same distance from it.
fn ring(teeth: usize) -> Recipe {
    let step = 2.0 * std::f64::consts::PI / teeth as f64;
    let at = |radius: f64, turn: f64| -> Point {
        [turn.cos(), turn.sin()]
            .map(|v| Rational::from_ratio((v * radius * 1e3).round() as i64, 1_000).unwrap())
    };
    let text = |p: &Point| json!([p[0].to_string(), p[1].to_string()]);
    let arc = |id: String, a: &Point, b: &Point, sagitta: i64, turn: &str| -> Value {
        let half = Rational::from_ratio(1, 2).unwrap();
        let away = Rational::from_i64(sagitta);
        let centre = [
            &(&(&a[0] + &b[0]) * &half) - &(&away * &(&b[1] - &a[1])),
            &(&(&a[1] + &b[1]) * &half) + &(&away * &(&b[0] - &a[0])),
        ];
        json!({"kind": "arc", "id": id, "centre": text(&centre), "to": text(b), "turn": turn})
    };
    let mut outline = Vec::new();
    for tooth in 0..teeth {
        let turn = step * tooth as f64;
        let ends = [
            (20.0, 0.0),
            (20.0, 0.4),
            (19.0, 0.5),
            (19.0, 0.9),
            (20.0, 1.0),
        ]
        .map(|(radius, part)| (radius, turn + part * step));
        let mut points = ends.map(|(radius, turn)| at(radius, turn));
        if tooth + 1 == teeth {
            points[4] = at(20.0, 0.0);
        }
        for (side, (sagitta, turn)) in [(9, "ccw"), (3, "ccw"), (-9, "cw"), (3, "ccw")]
            .into_iter()
            .enumerate()
        {
            let id = format!("t{tooth}-{side}");
            outline.push(arc(id, &points[side], &points[side + 1], sagitta, turn));
        }
    }
    let recipe = json!({
        "format": "catallax-recipe/6",
        "name": "toothed ring",
        "steps": [
            {"id": "outline", "op": "sketch",
             "plane": {"rotation": ["1", "0", "0", "0"], "translation": ["0", "0", "0"]},
             "loops": [outline, [{"kind": "circle", "id": "bore", "centre": ["0", "0"], "radius": "5"}]]},
            {"id": "ring", "op": "extrude", "profile": "outline", "distance": "7"}
        ],
        "result": "ring"
    });
    Recipe::parse(&recipe.to_string()).unwrap()
}

fn write(model: &Model, body: BodyId) -> (Vec<u8>, usize) {
    let options = StepOptions {
        seams: Seams::Required,
        ..StepOptions::default()
    };
    let mut file = Vec::new();
    let report = write_step(model, &[body], &options, &mut Decider::default(), &mut file).unwrap();
    (file, report.value.faces)
}

fn counted<T>(run: impl FnOnce() -> T) -> (T, OperationWork) {
    let (value, work) = with_operation_budget(100_000_000, run);
    assert!(!work.exhausted);
    (value, work)
}

#[test]
fn a_toothed_prism_writes_at_a_small_cost_for_each_face() {
    let recipe = ring(24);
    let (built, _) = counted(|| evaluate(&recipe, &mut Decider::default()).unwrap());
    let ((alone, faces), own) = counted(|| write(&built.model, built.result));
    assert_eq!(faces, 24 * 4 + 3);
    assert!(
        own.used < 25_000 * faces as u64,
        "{} for {faces} faces",
        own.used
    );

    // Building the body first leaves the writer nothing it lacks by itself.
    let ((together, _), both) = counted(|| {
        let built = evaluate(&recipe, &mut Decider::default()).unwrap();
        write(&built.model, built.result)
    });
    assert_eq!(alone, together);
    assert!(
        own.used <= both.used,
        "{} alone, {} together",
        own.used,
        both.used
    );
}
