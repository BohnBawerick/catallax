//! What the tests of an edit on a body share: the owner's pocket with a rounded rim, and a
//! judge that reads the result of a Boolean along lines.
#![allow(dead_code)]
use catallax_features::{BuildError, EvaluationOutcome, evaluate_incremental_outcome};
use catallax_import::tolerant::edit::{BooleanKind, EditSolid, write_fitted};
use catallax_numbers::{Decider, OperationWork, with_operation_budget};
use catallax_recipe::{Origin, Recipe, StepId};
use serde_json::{Value, json};

pub fn side(step: &str, segment: &str) -> Value {
    json!({"step": step, "role": {"side": {"segment": segment}}})
}

pub fn end(step: &str) -> Value {
    json!({"step": step, "role": "end"})
}

pub fn between(a: Value, b: Value) -> Value {
    json!({"between": [a, b]})
}

pub fn block(id: &str, corner: [&str; 3], size: [&str; 3]) -> Value {
    json!({"id": id, "op": "block", "size": size,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": corner}})
}

pub fn round(id: &str, [radius, height]: [&str; 2], base: [&str; 3]) -> Value {
    json!({"id": id, "op": "cylinder", "radius": radius, "height": height,
        "pose": {"rotation": ["1", "0", "0", "0"], "translation": base}})
}

pub fn boolean(id: &str, kind: BooleanKind, target: &str, tool: &str) -> Value {
    let kind = match kind {
        BooleanKind::Unite => "union",
        BooleanKind::Subtract => "subtract",
        BooleanKind::Intersect => "intersect",
    };
    json!({"id": id, "op": "boolean", "kind": kind, "target": target, "tool": tool})
}

/// The owner's pocket in a rounded profile with the six edges of its rim rounded at 1 mm,
/// then `steps`. The rolling ball builds that round, so the body has fitted faces and edges
/// beside its exact ones.
pub fn rounded_pocket(steps: Vec<Value>) -> Recipe {
    rounded_on("pocket", Vec::new(), steps)
}

/// The pocket, then `first`, then its rim rounded on `body`, then `steps`.
pub fn rounded_on(body: &str, first: Vec<Value>, steps: Vec<Value>) -> Recipe {
    let mut recipe: Value =
        serde_json::from_str(include_str!("../fixtures/owner-curved-pocket.json")).unwrap();
    let rim: Vec<Value> = [
        ("top", "near"),
        ("top", "left"),
        ("top", "far"),
        ("right-round", "near"),
        ("right-round", "right"),
        ("right-round", "far"),
    ]
    .into_iter()
    .map(|(blank, tool)| between(side("blank", blank), side("pocket-tool", tool)))
    .collect();
    // A curvature corner is an option of format 5.
    if steps.iter().any(|step| step["corner"] == "curvature") {
        recipe["format"] = json!("catallax-recipe/5");
    }
    let all = recipe["steps"].as_array_mut().unwrap();
    all.extend(first);
    all.push(json!({"id": "round", "op": "fillet", "body": body, "radius": "1", "edges": rim}));
    all.extend(steps);
    let last = all.last().unwrap()["id"].clone();
    recipe["result"] = last;
    Recipe::parse(&recipe.to_string()).unwrap()
}

/// The application's 100M allowance, as the ordinary no-display build gives.
pub fn build(recipe: &Recipe) -> (Result<EvaluationOutcome, BuildError>, OperationWork) {
    with_operation_budget(100_000_000, || {
        evaluate_incremental_outcome(recipe, None, &Default::default(), &mut Decider::default())
    })
}

/// The one body of a recipe, and its file.
pub struct Part {
    pub solid: EditSolid,
    pub step: Vec<u8>,
    /// The origins of each face.
    pub origins: Vec<Vec<Origin>>,
}

impl Part {
    /// The faces of the part that name `step`, a copy's among them.
    pub fn made_by(&self, step: &str) -> usize {
        use catallax_recipe::Role;
        let names = |origin: &Origin| match &origin.role {
            Role::Copy { of, .. } => of.step.as_str() == step,
            _ => origin.step.as_str() == step,
        };
        self.origins.iter().filter(|o| o.iter().any(names)).count()
    }
}

/// Builds a recipe within the application's allowance and reads its body.
pub fn part(name: &str, recipe: &Recipe) -> Part {
    let (outcome, work) = build(recipe);
    assert!(!work.exhausted, "{name}: {work:?}");
    let outcome = outcome.unwrap_or_else(|error| panic!("{name}: {error:?}, {work:?}"));
    read(name, outcome)
}

/// The one body of an answer.
pub fn read(name: &str, outcome: EvaluationOutcome) -> Part {
    let dec = &mut Decider::default();
    match outcome {
        EvaluationOutcome::Numerical(built) => {
            let origins = |key: &str| built.face_origins()[key].clone();
            Part {
                solid: EditSolid::of_numerical(built.body(), &origins, dec).unwrap(),
                step: write_fitted(built.body(), None, dec).unwrap().bytes,
                origins: built.face_origins().values().cloned().collect(),
            }
        }
        EvaluationOutcome::Tolerant(built) => {
            let step = StepId::new("read").unwrap();
            Part {
                solid: EditSolid::of_opened(built.opened(), &step, None, dec).unwrap(),
                step: built.step_bytes().unwrap().to_vec(),
                origins: built.face_origins().values().cloned().collect(),
            }
        }
        EvaluationOutcome::Model(built) => {
            let (model, body, within) = (built.model(), built.body(), built.tolerance_mm());
            let solid = EditSolid::of_model_within(model, body, within, dec).unwrap();
            Part {
                step: solid.publish(dec).unwrap().bytes,
                solid,
                origins: built.face_origins().values().cloned().collect(),
            }
        }
        EvaluationOutcome::Exact(_) => panic!("{name}: a body with fitted faces is not exact"),
    }
}

/// The body that some steps make by themselves.
pub fn alone(steps: &[Value]) -> EditSolid {
    let recipe = json!({"format": catallax_recipe::FORMAT, "name": "alone",
        "steps": steps, "result": steps.last().unwrap()["id"]});
    let recipe = Recipe::parse(&recipe.to_string()).unwrap();
    let dec = &mut Decider::default();
    let built = catallax_features::evaluate(&recipe, dec).unwrap();
    EditSolid::of_model(&built.model, built.result, dec).unwrap()
}

/// Numbers in a range that look random and are the same each run.
pub struct Random(pub u64);
impl Random {
    pub fn next(&mut self, low: f64, high: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        low + (high - low) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    /// A whole number from one to another, both among them.
    pub fn whole(&mut self, low: i32, high: i32) -> i32 {
        let steps = self.next(0.0, f64::from(high - low + 1)) as i32;
        (low + steps).min(high)
    }
    /// Lines through points in a box, in any direction.
    pub fn lines(&mut self, [low, high]: [[f64; 3]; 2], count: usize) -> Vec<[[f64; 3]; 2]> {
        (0..count)
            .map(|_| {
                let at = std::array::from_fn(|i| self.next(low[i], high[i]));
                [at, [(); 3].map(|()| self.next(-1.0, 1.0))]
            })
            .collect()
    }
}

/// Compares a result with its two bodies along lines, where a Boolean of solids is one of
/// intervals and needs no geometry. No other kernel, mesh or volume is asked. Lengths up to
/// `within` are not judged. Returns the first line that is wrong.
pub fn wrong_line(
    [target, tool, result]: [&EditSolid; 3],
    kind: BooleanKind,
    lines: &[[[f64; 3]; 2]],
    within: f64,
) -> Option<String> {
    let dec = &mut Decider::default();
    let [a, b, found] = [target, tool, result].map(|s| s.spans_inside(lines, dec).unwrap());
    let inside = |spans: &[[f64; 2]], t: f64| spans.iter().any(|s| s[0] < t && t < s[1]);
    let mut read = 0;
    for (i, line) in lines.iter().enumerate() {
        let (Some(a), Some(b), Some(found)) = (&a[i], &b[i], &found[i]) else {
            continue;
        };
        read += 1;
        let mut ends: Vec<f64> = [a, b, found]
            .into_iter()
            .flatten()
            .flatten()
            .copied()
            .collect();
        ends.sort_by(f64::total_cmp);
        for pair in ends.windows(2) {
            let t = 0.5 * (pair[0] + pair[1]);
            let (a, b) = (inside(a, t), inside(b, t));
            let expected = match kind {
                BooleanKind::Unite => a || b,
                BooleanKind::Subtract => a && !b,
                BooleanKind::Intersect => a && b,
            };
            if pair[1] - pair[0] > within && expected != inside(found, t) {
                return Some(format!("{pair:?} along {line:?}: {a} {b}"));
            }
        }
    }
    (10 * read < 9 * lines.len()).then(|| format!("only {read} of {} lines read", lines.len()))
}
