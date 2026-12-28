use catallax_features::{EvaluationOutcome, ImportFiles, evaluate_incremental_outcome};
use catallax_import::tolerant::edit;
use catallax_measure::weigh::{WITHIN, weigh_body, weigh_numerical};
use catallax_numbers::{Decider, with_operation_budget};
fn main() {
    for path in std::env::args().skip(1) {
        let recipe = catallax_recipe::Recipe::parse(&std::fs::read_to_string(&path).unwrap()).unwrap();
        let dec = &mut Decider::default();
        let name = path.rsplit('/').next().unwrap().to_owned();
        let out = match evaluate_incremental_outcome(&recipe, None, &ImportFiles::new(), dec) { Ok(o) => o, Err(e) => { println!("{}", serde_json::json!({"file": name, "refused": format!("{e:?}").chars().take(160).collect::<String>()})); continue } };
        let start = std::time::Instant::now();
        let (kind, (found, work)) = match &out {
            EvaluationOutcome::Exact(b) => ("exact", with_operation_budget(20_000_000, || weigh_body(&b.built().model, b.built().result, WITHIN, dec))),
            EvaluationOutcome::Numerical(b) => ("numerical", with_operation_budget(20_000_000, || weigh_numerical(b.body(), WITHIN, dec))),
            EvaluationOutcome::Tolerant(b) => ("tolerant", with_operation_budget(20_000_000, || edit::weigh_opened(b.opened(), 0, WITHIN, dec).map(|f| f.0))),
        };
        let ms = start.elapsed().as_secs_f64() * 1e3;
        match found { Ok(w) => println!("{}", serde_json::json!({"file": name, "kind": kind, "ms": ms, "work": work.used, "volume": w.volume.value, "error": w.volume.error})), Err(e) => println!("{}", serde_json::json!({"file": name, "kind": kind, "ms": ms, "work": work.used, "weigh": format!("{}: {}", e.code, e.detail)})) }
    }
}
