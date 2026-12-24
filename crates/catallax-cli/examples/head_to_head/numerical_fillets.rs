//! Recipes whose exact build refuses at a fillet that the rolling-ball
//! construction continues, as the application does: the result is a
//! numerical body, never an exact checkpoint.
use super::*;
use catallax_features::{EvaluationOutcome, NumericalFilletEvaluation};
use std::collections::BTreeSet;
use std::sync::Arc;

/// The application's build of `recipe`, which goes on numerically where an
/// exact step refuses. `None` unless it ends in a numerical body.
pub(super) fn build(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    limit: u64,
    exact: &Value,
) -> Option<(Option<Arc<NumericalFilletEvaluation>>, Value)> {
    let (outcome, mut report) = observe(limit, || {
        catallax_features::evaluate_incremental_outcome(
            recipe,
            None,
            files,
            &mut Decider::default(),
        )
    });
    let evaluation = match outcome {
        Some(EvaluationOutcome::Numerical(evaluation)) => Some(evaluation),
        Some(EvaluationOutcome::Exact(_)) => return None,
        Some(EvaluationOutcome::Tolerant(_)) => unreachable!("no opened part is passed"),
        None => None,
    };
    if evaluation.is_none()
        && report["status"] == exact["status"]
        && report["error"] == exact["error"]
    {
        return None;
    }
    report["proof"] = json!("numerical");
    report["exact"] = json!(false);
    report["exact_refusal"] = exact["error"].clone();
    Some((evaluation, report))
}

/// The face origins' keys, for edit survival.
pub(super) fn origin_keys(evaluation: &NumericalFilletEvaluation) -> BTreeSet<String> {
    evaluation
        .face_origins()
        .values()
        .flatten()
        .map(|origin| origin.key())
        .collect()
}

pub(super) fn names(evaluation: &NumericalFilletEvaluation) -> Value {
    let faces: Vec<_> = evaluation
        .face_origins()
        .values()
        .map(|origins| json!({"origins":origins}))
        .collect();
    json!({"faces":faces})
}

/// The phases a numerical body answers: an unproved preview and the STEP
/// export with its written-file check. A numerical body has no certified
/// display or measurement here.
pub(super) fn consumers(
    evaluation: Option<&NumericalFilletEvaluation>,
    out: &Path,
    limit: u64,
) -> io::Result<Value> {
    let Some(evaluation) = evaluation else {
        return Ok(
            json!({"preview":{"status":"not-run","reason":"build required"},
            "display":{"status":"not-run","reason":"build required"},
            "measurement":{"status":"not-run","reason":"build required"},
            "step":{"status":"not-run","reason":"build required"}}),
        );
    };
    let body = evaluation.body();
    let (preview, mut preview_report) = observe(limit, || {
        catallax_mesh::preview_numerical_body(body, &Default::default(), &mut Decider::default())
    });
    preview_report["proof_state"] = json!("unproved");
    if let Some(preview) = &preview {
        preview_report["vertices"] = json!(preview.positions.len());
        preview_report["triangles"] = json!(preview.triangles.len());
    }
    let display = json!({"status":"not-run","proof":"numerical",
        "reason":"no certified display of a numerical fillet body"});
    let measurement = json!({"status":"not-run","proof":"numerical",
        "reason":"no certified measurement of a numerical fillet body"});
    let (artifact, mut export) = observe(limit, || {
        catallax_step::numerical::build(body, &Default::default(), &mut Decider::default())
    });
    export["proof"] = json!("numerical");
    export["exact"] = json!(false);
    export["expected_faces"] = json!(body.counts().faces);
    export["tolerance_mm"] = json!(body.options().tolerance_mm.to_string());
    if let Some(artifact) = artifact {
        let path = out.join("answer.step");
        fs::write(&path, artifact.bytes())?;
        let bytes = fs::read(&path)?;
        if let Err(error) = artifact.check_written(&bytes, &mut Decider::default()) {
            export["status"] = json!("refused");
            export["error"] = json!(error.to_string());
            fs::remove_file(path)?;
        }
    }
    Ok(json!({"preview":preview_report,"display":display,"measurement":measurement,"step":export}))
}
