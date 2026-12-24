//! Exact answer and certified-display capture for the hosted edit comparison.
//! `claims.json` holds what the answer states, in the manifest's vocabulary,
//! for tools/checks/grade.py.
use catallax_numbers::{Decider, Mark, with_operation_budget, with_operation_log};
use catallax_recipe::Recipe;
use catallax_step::{StepOptions, StepReport, write_step};
use serde_json::{Value, json};
use std::{env, fs, path::PathBuf, time::Instant};

fn marks<'a>(marks: impl Iterator<Item = &'a Mark>) -> Vec<Value> {
    marks
        .map(|mark| json!({"code":mark.code,"bound":mark.bound.to_string()}))
        .collect()
}

fn step_claims(report: &StepReport) -> Value {
    json!({"max_deviation":report.max_deviation.to_string(),
        "definition_deviation":report.definition_deviation.as_ref().map(ToString::to_string),
        "approximated_curves":report.approximated_curves,
        "added_vertices":report.added_vertices,"added_edges":report.added_edges,
        "solids":report.solids,"faces":report.faces,"edges":report.edges,"vertices":report.vertices})
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let input = PathBuf::from(env::args_os().nth(1).ok_or("native recipe path")?);
    let out = PathBuf::from(env::args_os().nth(2).ok_or("output directory")?);
    fs::create_dir_all(&out)?;
    let source: Value = serde_json::from_slice(&fs::read(input)?)?;
    let recipe = Recipe::parse(&source.to_string())?;
    let ((answer, mut operations), work) = with_operation_budget(20_000_000, || {
        with_operation_log(|| -> Result<(Value, Value), Box<dyn std::error::Error>> {
            let mut dec = Decider::default();
            let start = Instant::now();
            let body = catallax_app::build_incremental_without_display(&recipe, None, &mut dec)?;
            let build_ms = start.elapsed().as_secs_f64() * 1000.0;
            let start = Instant::now();
            let mesh = body.display(&Default::default(), &mut dec)?;
            let display_ms = start.elapsed().as_secs_f64() * 1000.0;
            let built = body.checkpoint.built();
            let mut obj = Vec::new();
            mesh.value.write_obj(&mut obj)?;
            fs::write(out.join("display.obj"), obj)?;
            fs::write(out.join("mesh.txt"), format!("{mesh:#?}\n"))?;
            let mut bytes = Vec::new();
            let step = write_step(
                &built.model,
                &[built.result],
                &StepOptions::default(),
                &mut dec,
                &mut bytes,
            )?;
            fs::write(out.join("answer.step"), bytes)?;
            fs::write(out.join("stats.txt"), format!("{:#?}\n", dec.stats()))?;
            let names = &body.names;
            let claims = json!({"status":"answered","step":step_claims(&step.value),
                "marks":marks(step.marks.iter()),
                "names":{
                    "faces":names.faces.values().map(|origins| json!({"origins":origins})).collect::<Vec<_>>(),
                    "edges":names.edges.values().map(|name| json!({"name":name})).collect::<Vec<_>>(),
                    "vertices":names.vertices.values().map(|name| json!({"name":name})).collect::<Vec<_>>()}});
            Ok((json!({"build_ms":build_ms,"display_ms":display_ms}), claims))
        })
    });
    let (report, mut claims) = answer?;
    assert!(!work.exhausted);
    fs::write(out.join("work.txt"), format!("{}\n", work.used))?;
    let timings: Vec<_> = operations
        .iter()
        .map(|operation| json!({"id":operation.id,"operation":operation.operation,"wall_ms":operation.wall_ms}))
        .collect();
    // STEP cost observers remain in the timing stream, outside the native
    // operation-outcome certificate. Output bytes, marks and work stay checked.
    operations.retain(|operation| {
        !operation.operation.starts_with("step.")
            && !operation.operation.starts_with("section.trace-")
    });
    // Compare operation outcomes, not dispatch counts or cumulative work prefixes.
    // Actual total work and final decision counters remain in their own files.
    claims["operations"] = operations
        .iter()
        .map(|entry| {
            json!({"kernel":entry.kernel,"id":entry.id,"operation":entry.operation,
                "status":match (&entry.after, &entry.refusal) {
                    (None, _) => "interrupted",
                    (_, Some(_)) => "refused",
                    _ => "answered",
                },
                "refusal":entry.refusal.as_ref().map(|refusal| json!({"code":refusal.code})),
                "marks":marks(entry.marks.iter())})
        })
        .collect();
    fs::write(out.join("claims.json"), format!("{claims:#}\n"))?;
    println!("{}", json!({"timing":report,"operations":timings}));
    Ok(())
}
