//! Explicit numerical recipe admission and approximate STEP delivery.

use std::{fs, io, path::Path, sync::Arc};

use catallax_features::{
    BuildError, DeformBounds, EvaluationOutcome, HoleRetryEnd, ImportFiles,
    NumericalFilletEvaluation, NumericalHoleBuilt, OffsetBounds, StandIn, TolerantEvaluation,
    fitted_verdict, model_body::ModelBody,
};
use catallax_import::tolerant::edit::{EditSolid, Published, write_fitted};
use catallax_numbers::{Decider, OperationSpan, Rational, Refusal, Sign, current_operation_work};
use catallax_recipe::{Operation, Recipe, StepId};
use catallax_topology::numerical::{self, NumericalOptions};
use serde::Deserialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};

pub(crate) const FORMAT: &str = "catallax-numerical-step/1";
pub(crate) const MANIFEST: &str = "catallax-numerical-manifest/1";

pub(crate) enum RecipeBuild<T> {
    Standard(Result<T, BuildError>),
    Numerical(io::Result<Value>),
}

/// The numerical evaluator a refusal of the exact evaluation leaves a
/// request to.
#[derive(Clone, Copy)]
enum Route {
    /// The kernel named the evaluator the refused step needs. The request
    /// is a numerical one, answered or refused by that evaluator. The
    /// retained evaluator leaves one case to the exact verdict: the bend,
    /// twist or form the exact evaluation stopped at, where the selected result
    /// does not read it and the evaluator cannot build it either.
    Sweep,
    Retained,
    /// The exact builders gave a verdict of their own, and a construction
    /// on tolerant geometry may still build the step. Its answer replaces
    /// the verdict; a refusal of its own restores it.
    Fitted,
    Hole,
}

/// Refusals that leave the step to the retained evaluator.
const RETAINED_REFUSALS: [&str; 2] = [
    "deform.requires-numerical-evaluation",
    "form.requires-numerical-evaluation",
];

const SWEEP_REFUSALS: [&str; 3] = [
    "sweep.requires-numerical-evaluation",
    "loft.requires-numerical-evaluation",
    "wrap.requires-numerical-evaluation",
];

/// The one decision every request form shares. A numerical evaluator runs
/// only after the evaluation that predates these routes has refused. The
/// refusal must name the evaluator, or be one a fitted construction may
/// still answer, and the evaluator must be able to publish the selected
/// result. A request that evaluation answered, or refused for a reason of
/// its own, never reaches a numerical evaluator.
fn route(recipe: &Recipe, step: &StepId, refusal: &Refusal, plain: bool) -> Option<Route> {
    if SWEEP_REFUSALS.contains(&refusal.code) {
        return Some(Route::Sweep);
    }
    // A retained body publishes only as the selected result. So the result
    // must read a step the evaluator builds numerically: a bend, a twist or
    // a form, or the refused fillet. Otherwise an exact result would be left
    // beside a numerical branch.
    let read = catallax_features::result_ancestry(recipe);
    let retained = retained_steps(recipe).any(|id| read.contains(id));
    if RETAINED_REFUSALS.contains(&refusal.code) {
        return retained.then_some(Route::Retained);
    }
    // A fitted fillet over a field envelope always meets the export guard,
    // and the retained evaluator builds no step that needs sweep admission.
    if (retained || read.contains(step))
        && fitted_verdict(&recipe.step(step)?.op, refusal).is_none()
        && !StandIn::read_by_result(recipe)
        && !catallax_features::general_sweep::requires_numerical(recipe)
    {
        return Some(Route::Fitted);
    }
    (plain
        && *step == recipe.result
        && !crate::import_recipe::uses_files(recipe)
        && catallax_features::numerical_hole_eligible(recipe, refusal))
    .then_some(Route::Hole)
}

/// The steps of a recipe that only the retained evaluator builds.
fn retained_steps(recipe: &Recipe) -> impl Iterator<Item = &StepId> {
    recipe
        .steps
        .iter()
        .filter(|entry| {
            matches!(
                entry.op,
                Operation::Bend { .. } | Operation::Twist { .. } | Operation::Form { .. }
            )
        })
        .map(|entry| &entry.id)
}

/// Runs the exact evaluation, charged in full, and follows the route its
/// refusal opens.
pub(crate) fn build_recipe<T>(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    dec: &mut Decider,
    out: &Path,
    export_tolerance: Option<&Rational>,
    exact: impl FnOnce(&mut Decider) -> Result<T, BuildError>,
) -> RecipeBuild<T> {
    let original = match exact(dec) {
        Ok(built) => return RecipeBuild::Standard(Ok(built)),
        Err(error) => error,
    };
    let response = match &original {
        BuildError::Geometry { step, refusal } if !current_operation_work().exhausted => {
            route(recipe, step, refusal, export_tolerance.is_none())
                .and_then(|route| follow(route, step, recipe, files, out, export_tolerance, dec))
        }
        _ => None,
    };
    match response {
        Some(response) => RecipeBuild::Numerical(response),
        None => RecipeBuild::Standard(Err(original)),
    }
}

/// The sweep evaluator's answer to a loft cut whose exact prefix stopped
/// for want of it. Any other answer of the preflight stands.
pub(crate) fn after_loft_preflight(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    preflight: &Value,
    out: &Path,
    dec: &mut Decider,
) -> Option<io::Result<Value>> {
    let refusal = &preflight["refusal"];
    let code = SWEEP_REFUSALS
        .into_iter()
        .find(|code| refusal["code"] == *code)?;
    if refusal["stage"] != "source-build" || current_operation_work().exhausted {
        return None;
    }
    let step = StepId::new(refusal["step"].as_str()?).ok()?;
    let refusal = Refusal::new(code, refusal["detail"].as_str().unwrap_or_default());
    let opened = route(recipe, &step, &refusal, true)?;
    follow(opened, &step, recipe, files, out, None, dec)
}

/// The response of the evaluator `route` chose after the exact evaluation
/// stopped at `stopped`, or `None` where the exact verdict stands.
fn follow(
    route: Route,
    stopped: &StepId,
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    out: &Path,
    export_tolerance: Option<&Rational>,
    dec: &mut Decider,
) -> Option<io::Result<Value>> {
    *dec = Decider::default();
    let retained = |dec: &mut Decider| {
        catallax_features::evaluate_incremental_outcome(recipe, None, files, dec).map(|outcome| {
            match outcome {
                EvaluationOutcome::Numerical(body) => Fitted::Numerical(body),
                // A hole or a tool against a fitted body leaves one that
                // states a tolerance.
                EvaluationOutcome::Tolerant(body) => Fitted::Tolerant(body),
                EvaluationOutcome::Model(body) => Fitted::Model(body),
                EvaluationOutcome::Exact(_) => {
                    unreachable!("the exact evaluation refused this recipe")
                }
            }
        })
    };
    match route {
        Route::Sweep => Some(publish_sweep(
            recipe,
            files,
            export_tolerance,
            out,
            dec,
            Publication::New,
        )),
        Route::Retained => attempt(|| {
            let built = retained(dec);
            // The route may have opened at a step the selected
            // result does not read. Where the evaluator cannot build that
            // step either, the verdict that opened the route stands.
            if let Err(BuildError::Geometry { step, .. }) = &built
                && step == stopped
                && !catallax_features::result_ancestry(recipe).contains(stopped)
            {
                return Ok(None);
            }
            Ok(Some(publish_recipe(
                built,
                recipe,
                out,
                export_tolerance,
                dec,
            )))
        }),
        Route::Fitted => attempt(|| {
            let built = retained(dec);
            Ok(answered(publish_recipe(
                built,
                recipe,
                out,
                export_tolerance,
                dec,
            )))
        }),
        Route::Hole => attempt(|| {
            let options = NumericalOptions::default();
            let tolerance = options.tolerance_mm.clone();
            let built = match catallax_features::retry_numerical_hole(recipe, options, dec) {
                Ok(built) => built,
                Err(HoleRetryEnd::Declined) => return Err(Declined),
                Err(HoleRetryEnd::Refused) => return Ok(None),
            };
            Ok(answered(publish(
                Admitted::hole(built),
                recipe.result.as_str(),
                &tolerance,
                out,
                dec,
                Publication::New,
            )))
        }),
    }
}

/// A body the evaluation went on to after an exact step refused.
enum Fitted {
    /// Every edge has a proved bound.
    Numerical(Arc<NumericalFilletEvaluation>),
    /// The body was written as STEP, opened from it, and states a tolerance.
    Tolerant(Arc<TolerantEvaluation>),
    /// A form stored as one body of the model.
    Model(Arc<ModelBody>),
}

/// The evaluator never took the request. The exact verdict stands, also
/// where the attempt spent the allowance before the evaluator could tell.
struct Declined;

/// Runs a numerical evaluator that may leave the exact verdict standing.
/// `None` from `run` restores that verdict and returns the charges, and so
/// does `Declined`. A manifest is the response. A spent allowance is the
/// budget refusal, unless the evaluator declined.
fn attempt(
    run: impl FnOnce() -> Result<Option<io::Result<Value>>, Declined>,
) -> Option<io::Result<Value>> {
    catallax_numbers::refund_on_refusal(|| match run() {
        Err(Declined) => Err(()),
        Ok(Some(Err(error))) => Ok(Err(error)),
        Ok(_) if current_operation_work().exhausted => Ok(Ok(refused(
            "numbers.operation-budget",
            "operation work allowance exhausted",
        ))),
        Ok(Some(Ok(manifest))) => Ok(Ok(manifest)),
        Ok(None) => Err(()),
    })
    .ok()
}

/// An optional retry answers, or leaves the exact verdict standing.
fn answered(response: io::Result<Value>) -> Option<io::Result<Value>> {
    match response {
        Ok(manifest) if manifest["status"] != "answered" => None,
        response => Some(response),
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Problem {
    format: String,
    recipe: Value,
    tolerance_mm: String,
}

pub(crate) fn is_problem(value: &Value) -> bool {
    value["format"] == FORMAT
}

pub(crate) fn refused(code: &str, detail: impl ToString) -> Value {
    json!({"format":MANIFEST,"status":"refused","proof":"refused","exact":false,
        "category":"approximate","result":null,"numerical":null,"step":null,"marks":[],
        "refusal":{"code":code,"detail":detail.to_string(),"step":null,"stage":null}})
}

fn invalid_wrapper(detail: impl ToString) -> io::Result<Value> {
    let mut manifest = refused("cli.numerical-step-wrapper", detail);
    manifest["status"] = json!("invalid-question");
    Ok(manifest)
}

pub(crate) fn evaluate(value: &Value, source: &str, out: &Path) -> io::Result<Value> {
    if source != "recipe" {
        return invalid_wrapper("numerical STEP requires the recipe source");
    }
    let problem: Problem = match serde_json::from_value(value.clone()) {
        Ok(problem) => problem,
        Err(error) => return invalid_wrapper(error),
    };
    if problem.format != FORMAT {
        return invalid_wrapper(format!("expected {FORMAT}"));
    }
    let tolerance = match Rational::parse(&problem.tolerance_mm) {
        Ok(tolerance) if tolerance.sign() == Sign::Positive => tolerance,
        _ => return invalid_wrapper("tolerance_mm must be a positive rational string"),
    };
    if let Some(response) = evaluate_definition(&problem.recipe, Some(&tolerance), out) {
        return response;
    }
    let mut dec = Decider::default();
    let imported = match crate::import_recipe::parse(&problem.recipe) {
        Ok(imported) => imported,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    let empty_files = catallax_features::ImportFiles::new();
    let (input, files) = imported
        .as_ref()
        .map_or((&problem.recipe, &empty_files), |(recipe, files)| {
            (*recipe, files)
        });
    let recipe = match catallax_recipe::Recipe::parse(&input.to_string()) {
        Ok(recipe) => recipe,
        Err(error) => {
            let mut manifest = refused("cli.invalid-recipe", error);
            manifest["status"] = json!("invalid-question");
            return Ok(manifest);
        }
    };
    publish_explicit_recipe(&recipe, files, &tolerance, out, &mut dec)
}

pub(crate) fn evaluate_definition(
    value: &Value,
    export_tolerance: Option<&Rational>,
    out: &Path,
) -> Option<io::Result<Value>> {
    match value["format"].as_str()? {
        "catallax-general-sweep/1" => Some(publish_sweep_definition(value, export_tolerance, out)),
        "catallax-numerical-recipe/1" => Some(publish_saved_recipe(value, export_tolerance, out)),
        _ => None,
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct SweepProblem {
    #[serde(rename = "format")]
    _format: String,
    definition: catallax_features::general_sweep::SweepRecipe,
}

fn publish_sweep_definition(
    value: &Value,
    export_tolerance: Option<&Rational>,
    out: &Path,
) -> io::Result<Value> {
    let parsed = if export_tolerance.is_some() {
        serde_json::from_value(value["definition"].clone())
    } else {
        serde_json::from_value(value.clone()).map(|problem: SweepProblem| problem.definition)
    };
    let definition: catallax_features::general_sweep::SweepRecipe = match parsed {
        Ok(definition) => definition,
        Err(error) => return invalid_wrapper(error),
    };
    let tolerance = definition.tolerance_mm.value();
    if export_tolerance.is_some_and(|export| export != tolerance) {
        return invalid_wrapper("sweep and export must declare the same tolerance_mm");
    }
    let mut dec = Decider::default();
    let swept = match catallax_features::general_sweep::build(&definition, &mut dec) {
        Ok(swept) => swept,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    let solid = OneSolid {
        model: swept.model(),
        body: swept.body(),
        tolerance_mm: swept.tolerance_mm(),
        offset: None,
        deformation: None,
    };
    publish_solid(
        &solid,
        &definition.name,
        export_tolerance,
        Some(SweepStages {
            fitting: serde_json::to_value(swept.checks()).expect("finite sweep checks"),
            recipe_work: current_operation_work().used,
            states_admission: export_tolerance.is_none(),
        }),
        out,
        &mut dec,
    )
}

fn publish_saved_recipe(
    value: &Value,
    export_tolerance: Option<&Rational>,
    out: &Path,
) -> io::Result<Value> {
    let mut dec = Decider::default();
    let built = match catallax_features::replay_numerical(&value.to_string(), &mut dec) {
        Ok(built) => built,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    let body = built.into_body();
    if let Some(tolerance) = export_tolerance
        && let Err(error) = check_entity_tolerance(&body, tolerance)
    {
        return Ok(refused(error.code, error.detail));
    }
    let tolerance = capped_tolerance(&body, export_tolerance);
    let result = body.definition().name.clone();
    let admitted = Admitted {
        body,
        recipe_work: current_operation_work().used,
        sweep_checks: Value::Null,
    };
    publish(
        admitted,
        &result,
        &tolerance,
        out,
        &mut dec,
        Publication::New,
    )
}

fn publish_recipe(
    built: Result<Fitted, BuildError>,
    recipe: &Recipe,
    out: &Path,
    export_tolerance: Option<&Rational>,
    dec: &mut Decider,
) -> io::Result<Value> {
    let preflight = |error: Refusal, dec: &Decider| {
        let span = OperationSpan::begin("brep", &recipe.result, "numerical-step-preflight", dec);
        span.finish(dec, Some(&error), None);
        Ok(refused(error.code, error.detail))
    };
    let built = match built {
        Ok(Fitted::Numerical(built)) => built,
        Ok(Fitted::Tolerant(built)) => {
            let ready = tolerant_step(&built, export_tolerance)
                .and_then(|bytes| Ok((bytes, tolerant_counts(&built, dec)?)));
            return match ready {
                Ok((bytes, counts)) => publish_tolerant(&built, bytes, counts, out),
                Err(error) => preflight(error, dec),
            };
        }
        Ok(Fitted::Model(built)) => {
            return publish_model(&built, recipe, out, export_tolerance, dec);
        }
        Err(error) => return Ok(build_refusal(error)),
    };
    let admitted = match Admitted::retained(built, export_tolerance) {
        Ok(admitted) => admitted,
        Err(error) => return preflight(error, dec),
    };
    let tolerance = capped_tolerance(&admitted.body, export_tolerance);
    publish(
        admitted,
        recipe.result.as_str(),
        &tolerance,
        out,
        dec,
        Publication::New,
    )
}

/// The file of a body with a stated tolerance, where it may be published.
fn tolerant_step<'a>(
    built: &'a TolerantEvaluation,
    export_tolerance: Option<&Rational>,
) -> Result<&'a [u8], Refusal> {
    if StandIn::read_by_result(built.recipe()) {
        return Err(stand_in_refusal());
    }
    if let Some(tolerance) = export_tolerance {
        within_tolerance(built.tolerance_mm(), tolerance)?;
    }
    let bytes = built.step_bytes().ok_or_else(|| {
        Refusal::new(
            "step.unchanged-import",
            "no step changed the imported file, so there is none to write",
        )
    })?;
    catallax_step::check_seams(bytes)?;
    Ok(bytes)
}

/// How many lumps, shells, faces, edges and vertices the bodies of a part have in all,
/// in that order.
fn tolerant_counts(built: &TolerantEvaluation, dec: &mut Decider) -> Result<[usize; 5], Refusal> {
    let opened = built.opened();
    let mut all = [0; 5];
    for index in 0..opened.bodies().len() {
        let solid = opened.solid(index, dec)?;
        let own = solid.model.counts(solid.body);
        let own = [own.lumps, own.shells, own.faces, own.edges, own.vertices];
        all = std::array::from_fn(|i| all[i] + own[i]);
    }
    Ok(all)
}

/// Publishes the file a body with a stated tolerance was written to. The body
/// is what those bytes were opened as, so nothing is rounded on the way out.
/// Its tolerance was measured at samples, and no gap is proved.
fn publish_tolerant(
    built: &TolerantEvaluation,
    bytes: &[u8],
    counts: [usize; 5],
    out: &Path,
) -> io::Result<Value> {
    let recipe_work = current_operation_work().used;
    deliver(out, bytes)?;
    let [lumps, shells, faces, edges, vertices] = counts;
    let tolerance = built.tolerance_mm().to_string();
    let measured = json!([{"kind":"measured","name":"edge-and-vertex-to-face","scope":"body",
        "largest_mm":tolerance}]);
    Ok(
        json!({"format":MANIFEST,"status":"answered","proof":"numerical","exact":false,
        "category":"approximate","marks":[],"refusal":null,
        "result":{"lumps":lumps,"shells":shells,"faces":faces,"edges":edges,"vertices":vertices},
        "numerical":{"source":{"tolerance_mm":tolerance,"checks":measured,"repairs":[]},
            "written":{"recorded_tolerance_mm":tolerance,"rounding_error_mm":"0"},
            "sweep_fitting":null,
            "admission":{"verdict":"admitted","largest_entity_tolerance_mm":tolerance},
            "touches_mm":built.touches(),
            "complete_body_bound":"unestablished"},
        "step":{"file":"answer.step","category":"approximate","seams":"required",
            "sha256":format!("{:x}",Sha256::digest(bytes)),"bytes":bytes.len(),
            "checks":FILE_CHECKS,"tolerance_mm":tolerance,
            "complete_body_bound":"unestablished"},
        "work_stages":{"recipe":recipe_work,"numerical_admission":0,
            "step_and_reread":current_operation_work().used-recipe_work}
        }),
    )
}

/// What was checked of a file before it is given out.
const FILE_CHECKS: [&str; 2] = ["seam-contract", "bytes-read-back"];

/// Writes `answer.step` and reads it back. A file that does not hold the bytes it was
/// given is taken away again.
fn deliver(out: &Path, bytes: &[u8]) -> io::Result<()> {
    let path = out.join("answer.step");
    let error = match fs::write(&path, bytes).and_then(|()| fs::read(&path)) {
        Ok(reread) if reread == bytes => return Ok(()),
        Ok(_) => io::Error::other("answer.step is not what was written"),
        Err(error) => error,
    };
    let _ = fs::remove_file(&path);
    Err(error)
}

/// Each key with its bound, as a manifest states them.
fn upper_mm(
    bounds: &std::collections::BTreeMap<String, Rational>,
) -> serde_json::Map<String, Value> {
    bounds
        .iter()
        .map(|(key, value)| (key.clone(), json!(value.to_string())))
        .collect()
}

/// One body of the model that a maker admitted, with what its manifest states.
struct OneSolid<'a> {
    model: &'a catallax_topology::Model,
    body: catallax_topology::BodyId,
    tolerance_mm: &'a Rational,
    offset: Option<&'a OffsetBounds>,
    deformation: Option<&'a DeformBounds>,
}

impl<'a> OneSolid<'a> {
    fn of(built: &'a ModelBody) -> Self {
        Self {
            model: built.model(),
            body: built.body(),
            tolerance_mm: built.tolerance_mm(),
            offset: built.offset_bounds(),
            deformation: built.deform_bounds(),
        }
    }
}

/// What the manifest of a sweep states besides.
struct SweepStages {
    fitting: Value,
    recipe_work: u64,
    states_admission: bool,
}

/// The file of a form, or of a bend or twist, checked before it is given out.
fn publish_model(
    built: &ModelBody,
    recipe: &Recipe,
    out: &Path,
    export_tolerance: Option<&Rational>,
    dec: &mut Decider,
) -> io::Result<Value> {
    let solid = OneSolid::of(built);
    let largest = widest_tolerance(solid.model, solid.body);
    let preflight = if StandIn::read_by_result(built.recipe()) {
        Err(stand_in_refusal())
    } else {
        export_tolerance.map_or(Ok(()), |tolerance| within_tolerance(&largest, tolerance))
    };
    if let Err(error) = preflight {
        let span = OperationSpan::begin("brep", &recipe.result, "numerical-step-preflight", dec);
        span.finish(dec, Some(&error), None);
        return Ok(refused(error.code, error.detail));
    }
    publish_solid(
        &solid,
        recipe.result.as_str(),
        export_tolerance,
        None,
        out,
        dec,
    )
}

/// The file of a body of the model, checked before it is given out.
fn publish_solid(
    solid: &OneSolid<'_>,
    result: &str,
    export_tolerance: Option<&Rational>,
    sweep: Option<SweepStages>,
    out: &Path,
    dec: &mut Decider,
) -> io::Result<Value> {
    let largest = widest_tolerance(solid.model, solid.body);
    // What the body was checked within, which the request caps and never loosens.
    let tolerance = export_tolerance
        .filter(|wrapper| *wrapper < solid.tolerance_mm)
        .unwrap_or(solid.tolerance_mm)
        .to_string();
    let admitted_work = current_operation_work().used;
    let span = OperationSpan::begin("brep", &result, "numerical-step", dec);
    let file = EditSolid::of_model(solid.model, solid.body, dec)
        .and_then(|edit| edit.publish(dec))
        .and_then(|file| {
            catallax_step::check_seams(&file.bytes)?;
            Ok(file)
        });
    span.finish(dec, file.as_ref().err(), None);
    let file = match file {
        Ok(file) => file,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    deliver(out, &file.bytes)?;
    let counts = solid.model.counts(solid.body);
    let declared = solid.tolerance_mm.to_string();
    let recipe_work = sweep
        .as_ref()
        .map_or(admitted_work, |sweep| sweep.recipe_work);
    let states_admission = sweep.as_ref().is_none_or(|sweep| sweep.states_admission);
    let fitting = sweep.map_or(Value::Null, |sweep| sweep.fitting);
    let mut manifest = json!({"format":MANIFEST,"status":"answered","proof":"numerical","exact":false,
        "category":"approximate","marks":[],"refusal":null,
        "result":{"lumps":counts.lumps,"shells":counts.shells,"faces":counts.faces,
            "edges":counts.edges,"vertices":counts.vertices},
        "numerical":{"source":{"tolerance_mm":declared,"checks":[{
            "kind":"measured","name":"edge-and-vertex-to-face","scope":"body",
            "largest_mm":largest.to_string()}],"repairs":[]},
            "written":written_summary(&file),
            "sweep_fitting":fitting,
            "complete_body_bound":"unestablished"},
        "step":{"file":"answer.step","category":"approximate","seams":"required",
            "sha256":format!("{:x}",Sha256::digest(&file.bytes)),"bytes":file.bytes.len(),
            "checks":FILE_CHECKS,"tolerance_mm":tolerance,
            "complete_body_bound":"unestablished"},
        "work_stages":{"recipe":recipe_work,"numerical_admission":admitted_work-recipe_work,
            "step_and_reread":current_operation_work().used-admitted_work}
    });
    if states_admission {
        manifest["numerical"]["admission"] = json!({
            "verdict": "admitted",
            "largest_entity_tolerance_mm": largest.to_string()
        });
    }
    if let Some(bounds) = solid.offset {
        manifest["numerical"]["offset"] = json!({"scope":"fitted-wall-to-exact-offset",
            "reference":"inward-offset-of-input-side", "face_upper_mm":upper_mm(&bounds.faces)});
    }
    if let Some(bounds) = solid.deformation {
        manifest["numerical"]["deformation"] = json!({"scope":"refit-to-warped-source",
            "reference":"warped-input-geometry", "face_upper_mm":upper_mm(&bounds.faces),
            "edge_upper_mm":upper_mm(&bounds.edges)});
    }
    Ok(manifest)
}

/// The widest tolerance stored on a body, or zero where every entity is exact.
fn widest_tolerance(model: &catallax_topology::Model, body: catallax_topology::BodyId) -> Rational {
    let edges = model.edges_of_body(body).into_iter();
    let vertices = model.vertices_of_body(body).into_iter();
    edges
        .filter_map(|edge| model.edge(edge).tolerance.as_ref())
        .chain(vertices.filter_map(|vertex| model.vertex(vertex).tolerance.as_ref()))
        .map(|tolerance| tolerance.mm().clone())
        .max()
        .unwrap_or_else(Rational::zero)
}

/// The file of a fitted body ([`write_fitted`]), checked before it is given out.
pub(crate) fn fitted_file(
    body: &numerical::NumericalBody,
    within: Option<&Rational>,
    dec: &mut Decider,
) -> Result<Published, Refusal> {
    let file = write_fitted(body, within, dec)?;
    catallax_step::check_seams(&file.bytes)?;
    Ok(file)
}

/// The tolerance a retained or saved body exports under. That is the
/// tolerance the body declares. The explicit wrapper's tolerance caps it and
/// never loosens it.
fn capped_tolerance(body: &numerical::NumericalBody, wrapper: Option<&Rational>) -> Rational {
    let declared = body.evidence().tolerance_mm();
    wrapper
        .filter(|wrapper| *wrapper < declared)
        .unwrap_or(declared)
        .clone()
}

/// Whether the explicit wrapper published this answer before the numerical
/// routes existed. Such a manifest keeps its fields. One a newer route
/// publishes also states its admission.
enum Publication {
    Legacy,
    New,
}

fn publish(
    admitted: Admitted,
    result: &str,
    tolerance: &Rational,
    out: &Path,
    dec: &mut Decider,
    publication: Publication,
) -> io::Result<Value> {
    let Admitted {
        body,
        recipe_work,
        sweep_checks,
    } = admitted;
    let admitted_work = current_operation_work().used;
    let span = OperationSpan::begin("brep", &result, "numerical-step", dec);
    let file = fitted_file(&body, Some(tolerance), dec);
    span.finish(dec, file.as_ref().err(), None);
    let file = match file {
        Ok(file) => file,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    deliver(out, &file.bytes)?;
    let counts = body.counts();
    let mut manifest = json!({"format":MANIFEST,"status":"answered","proof":"numerical","exact":false,
        "category":"approximate","marks":[],"refusal":null,
        "result":{"lumps":counts.lumps,"shells":counts.shells,"faces":counts.faces,"edges":counts.edges,"vertices":counts.vertices},
        "numerical":{"source":crate::numerical_evidence_summary(body.evidence()),
            "written":written_summary(&file),
            "sweep_fitting":sweep_checks,
            "complete_body_bound":"unestablished"},
        "step":{"file":"answer.step","category":"approximate","seams":"required",
            "sha256":format!("{:x}",Sha256::digest(&file.bytes)),"bytes":file.bytes.len(),
            "checks":FILE_CHECKS,"tolerance_mm":tolerance.to_string(),
            "complete_body_bound":"unestablished"},
        "work_stages":{"recipe":recipe_work,"numerical_admission":admitted_work-recipe_work,
            "step_and_reread":current_operation_work().used-admitted_work}
    });
    if matches!(publication, Publication::New) {
        manifest["numerical"]["admission"] = json!({
            "verdict": "admitted",
            "largest_entity_tolerance_mm": body.tolerances().largest_mm().to_string()
        });
    }
    Ok(manifest)
}

/// Whether every surface of `body` is one a STEP file has a form for: planes,
/// cylinders, cones, spheres, ring tori, retained rational patches or atlases
/// and extruded polynomial spans. The embedding itself takes more, so that a
/// fillet can read its source body; a body it takes that has no such form
/// keeps its exact refusal rather than paying for an embedding and reporting
/// the writer's.
fn written(model: &catallax_topology::Model, body: catallax_topology::BodyId) -> bool {
    use catallax_shapes::{SplineSupport, Surface};
    model.faces_of_body(body).into_iter().all(|face| {
        matches!(
            model.geom().surface(model.face(face).surface),
            Surface::Plane(_)
                | Surface::Cylinder(_)
                | Surface::Cone(_)
                | Surface::Sphere(_)
                | Surface::Torus(_)
                | Surface::BSpline(
                    SplineSupport::RationalPatch(_)
                        | SplineSupport::RationalAtlas(_)
                        | SplineSupport::BezierExtrusion(_)
                )
        )
    })
}

/// Rule T1's floor in the frame of an exact body's vertices.
pub(crate) fn exact_floor(
    model: &catallax_topology::Model,
    bodies: impl IntoIterator<Item = catallax_topology::BodyId>,
    dec: &mut Decider,
) -> Result<Rational, catallax_numbers::Refusal> {
    let mut points = Vec::new();
    for vertex in bodies
        .into_iter()
        .flat_map(|body| model.vertices_of_body(body))
    {
        dec.charge_work(1)?;
        let p = model.geom().position(model.vertex(vertex).point);
        points.push([
            dec.enclose_budgeted_at(&p.x, 128)?.mid(),
            dec.enclose_budgeted_at(&p.y, 128)?.mid(),
            dec.enclose_budgeted_at(&p.z, 128)?.mid(),
        ]);
    }
    Ok(numerical::tolerance::BodyFrame::of_points(&points).floor_mm())
}

/// Numerical-first STEP for an exact recipe body whose geometry has no exact
/// STEP form (ROADMAP "Numerical first"). The fit target and body cap are
/// set by tolerance rule T2. `None` keeps
/// the exact refusal when this embedding has no form for a carrier of the
/// body. A refusal leaves no STEP file.
pub(crate) fn embedded_exact(
    model: &catallax_topology::Model,
    body: catallax_topology::BodyId,
    recipe: &catallax_recipe::Recipe,
    out: &Path,
    dec: &mut Decider,
) -> io::Result<Option<Result<Value, catallax_numbers::Refusal>>> {
    if !catallax_features::numerical_embedding::embeds(model, body) || !written(model, body) {
        return Ok(None);
    }
    // Rule T2 for own fitted geometry: the embedding aims at the target and
    // the body takes the cap as its class cap. The floor is rule T1's in the
    // frame of the exact body's vertices.
    let eps = match exact_floor(model, [body], dec) {
        Ok(eps) => eps,
        Err(error) => return Ok(Some(Err(error))),
    };
    let fitted = numerical::tolerance::own_fitted(&eps, None);
    let (tolerance, cap) = (fitted.target_mm, fitted.cap_mm);
    let span = OperationSpan::begin("brep", &recipe.result, "numerical-step", dec);
    let assemble = || {
        let embed = |target: &Rational, dec: &mut Decider| {
            catallax_features::numerical_embedding::definition_from_exact_model(
                model,
                body,
                recipe.name.clone(),
                target,
                dec,
            )
        };
        let (mut definition, mut native_trims) = embed(&tolerance, dec)?;
        let target = numerical::tolerance::fitted_target_for_definition(
            &definition,
            &native_trims,
            &eps,
            dec,
        )?;
        if target < tolerance {
            (definition, native_trims) = embed(&target, dec)?;
        }
        let embedded = numerical::build_with_native_trims(
            definition,
            native_trims,
            NumericalOptions {
                tolerance_mm: cap,
                vertex_tolerance_mm: None,
            },
            dec,
        )?;
        let file = fitted_file(&embedded, None, dec)?;
        Ok((embedded, file))
    };
    let built = if catallax_numbers::operation_budget_active() {
        assemble()
    } else {
        catallax_numbers::with_operation_budget(numerical::DEFAULT_WORK, assemble).0
    };
    span.finish(dec, built.as_ref().err(), None);
    match built {
        Ok((embedded, file)) => publish_embedded(&embedded, &file, out).map(|step| Some(Ok(step))),
        Err(error) => Ok(Some(Err(error))),
    }
}

/// Gives out the file of an exact body's fitted form, and says what it is.
pub(crate) fn publish_embedded(
    body: &numerical::NumericalBody,
    file: &Published,
    out: &Path,
) -> io::Result<Value> {
    deliver(out, &file.bytes)?;
    Ok(json!({
        "file":"answer.step","approximate":true,"category":"approximate","proof":"numerical",
        "seams":"required","sha256":format!("{:x}",Sha256::digest(&file.bytes)),
        "bytes":file.bytes.len(),"checks":FILE_CHECKS,
        "tolerance_mm":body.evidence().tolerance_mm().to_string(),
        "complete_body_bound":"unestablished",
        "numerical":{"source":crate::numerical_evidence_summary(body.evidence()),
            "written":written_summary(file)}
    }))
}

struct Admitted {
    body: numerical::NumericalBody,
    recipe_work: u64,
    sweep_checks: Value,
}

impl Admitted {
    fn retained(
        built: Arc<NumericalFilletEvaluation>,
        export_tolerance: Option<&Rational>,
    ) -> Result<Self, Refusal> {
        if StandIn::read_by_result(built.recipe()) {
            return Err(stand_in_refusal());
        }
        if let Some(tolerance) = export_tolerance {
            check_entity_tolerance(built.body(), tolerance)?;
        }
        let (body, _, _) = Arc::unwrap_or_clone(built).into_parts();
        Ok(Self {
            body,
            recipe_work: current_operation_work().used,
            sweep_checks: Value::Null,
        })
    }

    fn hole(built: NumericalHoleBuilt) -> Self {
        let assembly = built.work_stages()[1];
        Self {
            body: built.into_hole().into_body(),
            recipe_work: current_operation_work().used - assembly,
            sweep_checks: Value::Null,
        }
    }
}

fn stand_in_refusal() -> Refusal {
    Refusal::new(
        "field.stand-in-export",
        "numerical STEP requires retained boundary geometry",
    )
}

/// Sweep admission of a recipe at the stated tolerance, or at the numerical
/// default where the request states none.
fn publish_sweep(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    tolerance: Option<&Rational>,
    out: &Path,
    dec: &mut Decider,
    publication: Publication,
) -> io::Result<Value> {
    let tolerance = tolerance
        .cloned()
        .unwrap_or_else(|| NumericalOptions::default().tolerance_mm);
    let prepared = prepare_sweep(recipe, files, &tolerance, dec);
    publish_swept(prepared, recipe, &tolerance, out, dec, publication)
}

type Swept = Result<catallax_features::general_sweep::RecipeCandidate, BuildError>;

fn prepare_sweep(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Swept {
    catallax_features::general_sweep::prepare_recipe_with_files(
        recipe,
        files,
        NumericalOptions {
            tolerance_mm: tolerance.clone(),
            vertex_tolerance_mm: None,
        },
        dec,
    )
}

/// Admits and publishes a prepared sweep, or reports the refusal of its
/// preparation.
fn publish_swept(
    prepared: Swept,
    recipe: &Recipe,
    tolerance: &Rational,
    out: &Path,
    dec: &mut Decider,
    publication: Publication,
) -> io::Result<Value> {
    let admitted = prepared
        .map_err(build_refusal)
        .and_then(|candidate| admit_sweep(recipe, candidate, dec));
    let (built, recipe_work) = match admitted {
        Ok(admitted) => admitted,
        Err(manifest) => return Ok(manifest),
    };
    publish_solid(
        &OneSolid::of(&built.body),
        recipe.result.as_str(),
        Some(tolerance),
        Some(SweepStages {
            fitting: serde_json::to_value(built.checks).expect("finite sweep checks"),
            recipe_work,
            states_admission: matches!(publication, Publication::New),
        }),
        out,
        dec,
    )
}

/// The admitted body of a prepared sweep, with the work its recipe took.
fn admit_sweep(
    recipe: &Recipe,
    candidate: catallax_features::general_sweep::RecipeCandidate,
    dec: &mut Decider,
) -> Result<(catallax_features::general_sweep::RecipeSwept, u64), Value> {
    if StandIn::read_by_result(recipe) {
        let error = stand_in_refusal();
        return Err(refused(error.code, error.detail));
    }
    let recipe_work = current_operation_work().used;
    let (built, _) = candidate
        .admit(dec)
        .map_err(|error| refused(error.code, error.detail))?;
    Ok((built, recipe_work))
}

fn publish_explicit_recipe(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    tolerance: &Rational,
    out: &Path,
    dec: &mut Decider,
) -> io::Result<Value> {
    // The wrapper has always sent a sweep recipe with no attachment to
    // sweep admission by its text, before any exact evaluation.
    if files.is_empty() && catallax_features::general_sweep::requires_numerical(recipe) {
        let prepared = prepare_sweep(recipe, files, tolerance, dec);
        // So no exact refusal has chosen a route here. Preparation may
        // stop at a bend or twist that the exact evaluation would have
        // reached too. Then the retained evaluator is asked, as it is in
        // the other request forms. Otherwise the refusal of preparation
        // stands and no replay starts.
        if let Err(BuildError::Geometry { step, refusal }) = &prepared
            && !current_operation_work().exhausted
            && let Some(Route::Retained) = route(recipe, step, refusal, false)
            && !catallax_features::general_sweep::exact_stops_before(recipe, step)
            && let Some(response) = follow(
                Route::Retained,
                step,
                recipe,
                files,
                out,
                Some(tolerance),
                dec,
            )
        {
            return response;
        }
        return publish_swept(prepared, recipe, tolerance, out, dec, Publication::Legacy);
    }
    use catallax_features::HoleEvaluation;
    let built = match build_recipe(recipe, files, dec, out, Some(tolerance), |dec| {
        if files.is_empty() {
            catallax_features::evaluate_with_numerical_hole(
                recipe,
                NumericalOptions {
                    tolerance_mm: tolerance.clone(),
                    vertex_tolerance_mm: None,
                },
                dec,
            )
        } else {
            catallax_features::evaluate_with_files(recipe, files, dec)
                .map(|built| HoleEvaluation::Standard(Box::new(built)))
        }
    }) {
        RecipeBuild::Standard(Ok(HoleEvaluation::Standard(built))) => built,
        RecipeBuild::Standard(Ok(HoleEvaluation::Numerical(built))) => {
            return publish(
                Admitted::hole(*built),
                recipe.result.as_str(),
                tolerance,
                out,
                dec,
                Publication::Legacy,
            );
        }
        RecipeBuild::Standard(Err(error)) => return Ok(build_refusal(error)),
        RecipeBuild::Numerical(response) => return response,
    };
    match admit_exact(recipe, *built, tolerance, dec) {
        Ok(admitted) => publish(
            admitted,
            recipe.result.as_str(),
            tolerance,
            out,
            dec,
            Publication::Legacy,
        ),
        Err(manifest) => Ok(manifest),
    }
}

fn admit_exact(
    recipe: &Recipe,
    built: catallax_features::Built,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<Admitted, Value> {
    if !built.stand_ins.is_empty() {
        let error = stand_in_refusal();
        return Err(refused(error.code, error.detail));
    }
    let recipe_work = current_operation_work().used;
    let span = OperationSpan::begin("brep", &recipe.result, "numerical-admission", dec);
    let body =
        numerical::definition_from_model(&built.model, built.result, recipe.name.clone(), dec)
            .and_then(|definition| {
                numerical::build(
                    definition,
                    NumericalOptions {
                        tolerance_mm: tolerance.clone(),
                        vertex_tolerance_mm: None,
                    },
                    dec,
                )
            });
    span.finish(dec, body.as_ref().err(), None);
    let body = match body {
        Ok(body) => body,
        Err(error) => return Err(refused(error.code, error.detail)),
    };
    Ok(Admitted {
        body,
        recipe_work,
        sweep_checks: Value::Null,
    })
}

fn check_entity_tolerance(
    body: &numerical::NumericalBody,
    tolerance: &Rational,
) -> Result<(), Refusal> {
    within_tolerance(&body.tolerances().largest_mm(), tolerance)
}

fn within_tolerance(largest: &Rational, tolerance: &Rational) -> Result<(), Refusal> {
    if largest > tolerance {
        return Err(Refusal::new(
            "numbers.numerical-tolerance-exceeded",
            format!("retained entity tolerance {largest} mm exceeds {tolerance} mm"),
        ));
    }
    Ok(())
}

fn build_refusal(error: catallax_features::BuildError) -> Value {
    match error {
        catallax_features::BuildError::Geometry { step, refusal } => {
            geometry_refusal(&step, &refusal)
        }
        error => refused("cli.invalid-recipe", error),
    }
}

fn geometry_refusal(step: &StepId, refusal: &Refusal) -> Value {
    let mut manifest = refused(refusal.code, &refusal.detail);
    manifest["refusal"]["step"] = json!(step.to_string());
    manifest
}

/// What a file records of its own values: the tolerance, and how much of it is for
/// the numbers.
fn written_summary(file: &Published) -> Value {
    json!({
        "recorded_tolerance_mm":file.tolerance_mm.to_string(),
        "rounding_error_mm":file.rounding_mm.to_string()
    })
}
