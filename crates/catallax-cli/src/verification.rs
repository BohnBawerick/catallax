//! Versioned deterministic verification exchange. Legacy commands do not use it.
use std::{fs, path::PathBuf, time::Instant};

use catallax_numbers::{Decider, with_operation_budget};
use serde::Deserialize;
use serde_json::{Value, json};

/// Default complete-request allowance, in arithmetic and checkpoint units.
pub const DEFAULT_WORK: u64 = 100_000_000;

/// Separate delivery summaries for proven, bounded and checked numerical results.
pub use crate::{numerical_build_summary, numerical_evidence_summary, operation_result_summary};

/// One synchronous stream request. Workers run independent requests.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Request {
    /// Must be `catallax-request/1`.
    pub format: String,
    /// `question`, `recipe`, `field`, `print`, `iges`, `compare`, or `name-edit`.
    pub source: String,
    /// Original question or recipe object.
    pub problem: Value,
    /// Owned directory for this request's manifest and exchange artifacts.
    pub out: PathBuf,
    /// Complete-operation work allowance, independent of machine speed.
    #[serde(default = "default_work")]
    pub max_work: u64,
}
fn default_work() -> u64 {
    DEFAULT_WORK
}

/// Portable application-loop question, without artifact paths.
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ExportedQuestion {
    /// Must be `catallax-question/1`.
    pub format: String,
    /// Verification adapter.
    pub source: String,
    /// Complete question or recipe.
    pub problem: Value,
    /// Original deterministic allowance.
    pub max_work: u64,
}

impl ExportedQuestion {
    /// Binds the portable question to an owned artifact directory.
    pub fn request(self, out: PathBuf) -> std::io::Result<Request> {
        if self.format != "catallax-question/1" {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                "expected catallax-question/1",
            ));
        }
        Ok(Request {
            format: "catallax-request/1".into(),
            source: self.source,
            problem: self.problem,
            out,
            max_work: self.max_work,
        })
    }
}

/// A recipe whose STEP file must meet the seam contract.
const SEAMED_STEP_FORMAT: &str = "catallax-step/1";
const FITTED_SWEEP_FORMAT: &str = "catallax-fitted-compare/1";

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct FittedSweep {
    #[serde(rename = "format")]
    _format: String,
    recipe: Value,
    tolerance_mm: String,
}

fn fitted_sweep(problem: &Value) -> Value {
    let parsed = (|| {
        let input: FittedSweep =
            serde_json::from_value(problem.clone()).map_err(|e| e.to_string())?;
        let recipe =
            catallax_recipe::Recipe::parse(&input.recipe.to_string()).map_err(|e| e.to_string())?;
        let tolerance_mm =
            catallax_numbers::Rational::parse(&input.tolerance_mm).map_err(|e| e.to_string())?;
        if tolerance_mm <= catallax_numbers::Rational::zero() {
            return Err("the modelling tolerance must be positive".to_owned());
        }
        Ok((recipe, tolerance_mm))
    })();
    let (recipe, tolerance_mm) = match parsed {
        Ok(parsed) => parsed,
        Err(detail) => {
            let mut manifest = refused("cli.fitted-sweep", detail);
            manifest["status"] = json!("invalid-question");
            return manifest;
        }
    };
    let options = catallax_compare::Options::default();
    let modelling = catallax_topology::numerical::NumericalOptions {
        tolerance_mm,
        ..Default::default()
    };
    match catallax_compare::check_fitted_sweep(
        &recipe,
        &modelling,
        &options,
        &mut Decider::default(),
    ) {
        Ok(report) => json!({
            "format": "catallax-manifest/3",
            "status": "answered",
            "exact": false,
            "comparison": {
                "verdict": "agree",
                "proof": "fitted-sweep-distance",
                "faces": report.faces,
                "display_vertices": report.display_vertices,
                "modelling_tolerance_mm": modelling.tolerance_mm.to_string(),
                "comparison_accuracy_mm": options.accuracy.to_string(),
                "source_upper_mm": report.source_upper_mm.to_string(),
                "display_upper_mm": report.display_upper_mm.to_string(),
                "composed_upper_mm": report.composed_upper_mm.to_string()
            },
            "marks": [], "refusal": null, "step": null
        }),
        Err(error) => refused(error.code, error.detail),
    }
}

fn refused(code: &str, detail: impl ToString) -> Value {
    json!({"format":"catallax-manifest/3", "status":"refused", "exact":false,
        "result":null, "properties":null, "step":null, "marks":[],
        "refusal":{"code":code,"detail":detail.to_string(),"step":null,"stage":null}})
}

fn request_refused(request: &Request, code: &str, detail: impl ToString) -> Value {
    if request.format == "catallax-request/1" && crate::numerical_step::is_problem(&request.problem)
    {
        return crate::numerical_step::refused(code, detail);
    }
    if request.source == "print"
        || (request.source == "field" && request.problem["format"] == "catallax-print/1")
    {
        return crate::printing::request_refused(
            &request.problem,
            request.source == "field",
            code,
            detail,
        );
    }
    if request.format == "catallax-request/1"
        && request.source == "recipe"
        && crate::certified_recipe::is_problem(&request.problem)
    {
        crate::certified_recipe::refused(code, detail)
    } else {
        refused(code, detail)
    }
}

/// Answers one request and publishes a deterministic manifest plus timing.
/// A panic remains an internal error, never a geometric refusal.
pub fn answer(request: &Request) -> std::io::Result<Value> {
    let started = Instant::now();
    // Intersection plans retain shared expression nodes in thread-local caches.
    // A fresh thread prevents previous requests from changing memoized work.
    let response = std::thread::scope(|scope| {
        std::thread::Builder::new()
            .name("catallax-request".into())
            .stack_size(8 * 1024 * 1024)
            .spawn_scoped(scope, || answer_isolated(request))?
            .join()
            .map_err(|_| std::io::Error::other("request thread panicked"))?
    });
    let mut response = response?;
    response["wall_ms"] = json!(started.elapsed().as_secs_f64() * 1000.0);
    Ok(response)
}

fn answer_isolated(request: &Request) -> std::io::Result<Value> {
    crate::prepare_output(&request.out)?;
    let ((result, work), entries) = catallax_numbers::with_operation_log(|| {
        with_operation_budget(request.max_work, || {
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| evaluate(request)))
        })
    });
    let mut manifest = match result {
        Ok(result) => result?,
        Err(_) => {
            let mut value = request_refused(request, "cli.internal-error", "kernel panicked");
            value["status"] = json!("internal-error");
            value
        }
    };
    // The evaluator answers a failed internal check with a refusal, so that it
    // cannot end the caller's program. Here it stays an internal error.
    if manifest["refusal"]["code"] == catallax_numbers::INTERNAL_FAULT {
        manifest["status"] = json!("internal-error");
    }
    if work.exhausted && manifest["status"] != "internal-error" {
        let display_diagnostics = manifest.get("display_diagnostics").cloned();
        let printing = manifest.get("printing").cloned();
        const DETAIL: &str = "operation work allowance exhausted";
        manifest = if manifest["format"] == crate::numerical_step::MANIFEST {
            crate::numerical_step::refused("numbers.operation-budget", DETAIL)
        } else {
            request_refused(request, "numbers.operation-budget", DETAIL)
        };
        if let Some(diagnostics) = display_diagnostics {
            manifest["display_diagnostics"] = diagnostics;
        }
        if let Some(mut printing) = printing {
            printing["file"] = Value::Null;
            printing["watertight"] = Value::Null;
            printing["deviation_bound_mm"] = Value::Null;
            printing["completeness"] = json!("unproven");
            printing["topology"] = json!("unproven");
            printing["orientation"] = json!("unproven");
            printing
                .as_object_mut()
                .expect("print settings")
                .remove("sha256");
            manifest["printing"] = printing;
        }
    }
    // Every route that answers for a recipe goes through here, whatever builds
    // the body and however the request wraps the recipe.
    if request.source != "name-edit"
        && manifest["status"] == "answered"
        && let Some(recipe) = held_recipe(&request.problem)
        && let Err(refusal) = state_built_angles(&mut manifest, &recipe)
    {
        manifest = request_refused(request, refusal.code, refusal.detail);
    }
    if manifest["status"] != "answered" {
        crate::prepare_output(&request.out)?;
    }
    manifest["kernel"] = serde_json::to_value(crate::kernel_info())?;
    let mut measured_faces = manifest["face_measurements"]["faces"]
        .as_array()
        .into_iter()
        .flatten();
    let operations: Vec<_> = entries.iter().enumerate().map(|(sequence, entry)| {
        let decisions = entry.after.as_ref().map(|after| {
            let before = &entry.before;
            json!({
                "total":after.decisions.saturating_sub(before.decisions),
                "filter":after.filter.saturating_sub(before.filter),
                "refined":after.refined.saturating_sub(before.refined),
                "exact":after.exact.saturating_sub(before.exact),
                "coincident_exact":after.coincident_exact.saturating_sub(before.coincident_exact),
                "coincident_separation":after.coincident_separation.saturating_sub(before.coincident_separation),
                "coincident_fact":after.coincident_fact.saturating_sub(before.coincident_fact),
                "not_exact":after.not_exact.saturating_sub(before.not_exact),
                "refused":after.refused.saturating_sub(before.refused),
                "max_bits_high_water":after.max_bits
            })
        });
        let marks: Vec<_> = entry.marks.iter().map(|mark| crate::mark_entry(mark, Some(&entry.id))).collect();
        let mut value = json!({"sequence":sequence,"kernel":entry.kernel,"id":entry.id,"operation":entry.operation,
            "status":if entry.after.is_none() {"interrupted"} else if entry.refusal.is_some() {"refused"} else {"answered"},
            "decisions":decisions,"marks":marks,"local_tolerances":if entry.operation == "face_measure" {
                measured_faces.next().map(|face| json!([face]))
            } else { None },
            "refusal":entry.refusal.as_ref().map(|r| json!({"code":r.code,"detail":r.detail})),
            "work":{"before":entry.work_before,"after":entry.work_after,"used":entry.work_after-entry.work_before,"target":catallax_app::TARGET_BUILD_WORK,
                "over_target":entry.work_after-entry.work_before > catallax_app::TARGET_BUILD_WORK},
            "wall_ms":entry.wall_ms});
        if let Some(path) = entry.path { value["path"] = json!(path); }
        value
    }).collect();
    let log = json!({"format":"catallax-operation-log/1","status":manifest["status"],
        "refusal":manifest["refusal"],"marks":manifest["marks"],
        "work":{"used":work.used,"target":catallax_app::TARGET_BUILD_WORK,
            "over_target":work.used > catallax_app::TARGET_BUILD_WORK},"operations":operations});
    let numerical_step = manifest["format"] == crate::numerical_step::MANIFEST;
    let response = json!({"format":"catallax-response/1", "manifest":manifest,
        "operation_log":log,
        "work":work_summary(work, request.max_work),
        "wall_ms":0});
    let publication = (|| -> std::io::Result<()> {
        fs::write(
            request.out.join("operations.json"),
            serde_json::to_vec_pretty(&response["operation_log"])?,
        )?;
        fs::write(
            request.out.join("question.json"),
            serde_json::to_vec_pretty(&json!({
                "format":"catallax-question/1","source":request.source,"problem":request.problem,
                "max_work":request.max_work
            }))?,
        )?;
        fs::write(
            request.out.join("manifest.json"),
            serde_json::to_vec_pretty(&response["manifest"])?,
        )
    })();
    if publication.is_err() && numerical_step {
        let _ = fs::remove_file(request.out.join("answer.step"));
    }
    publication?;
    Ok(response)
}

/// The recipe a problem is, or holds under `recipe` in any wrapper.
fn held_recipe(problem: &Value) -> Option<catallax_recipe::Recipe> {
    let mut problem = problem;
    while let Some(inner) = problem.get("recipe") {
        problem = inner;
    }
    catallax_recipe::Recipe::parse(&problem.to_string()).ok()
}

/// Adds `built_angles` for the angles `recipe` does not build as asked. Without
/// one the answer stays as it is.
pub(crate) fn state_built_angles(
    answer: &mut Value,
    recipe: &catallax_recipe::Recipe,
) -> Result<(), catallax_numbers::Refusal> {
    let mut dec = Decider::default();
    let angles = catallax_features::AnglePlan::of(recipe, &mut dec)?.built(recipe, &mut dec)?;
    if !angles.is_empty() {
        answer["built_angles"] = angles
            .iter()
            .map(|angle| {
                let [low, high] = &angle.difference_degrees;
                json!({
                    "step": angle.step.to_string(),
                    "asked_degrees": angle.asked_degrees.to_string(),
                    "difference_degrees":
                        [low.to_decimal_bounds(3).0, high.to_decimal_bounds(3).1],
                })
            })
            .collect();
    }
    Ok(())
}

fn evaluate(request: &Request) -> std::io::Result<Value> {
    if request.format != "catallax-request/1" {
        let mut value = refused("cli.invalid-request", "expected catallax-request/1");
        value["status"] = json!("invalid-question");
        return Ok(value);
    }
    if crate::numerical_step::is_problem(&request.problem) {
        return crate::numerical_step::evaluate(&request.problem, &request.source, &request.out);
    }
    match request.source.as_str() {
        "print" => crate::printing::evaluate(&request.problem, &request.out, false),
        "field" if request.problem["format"] == "catallax-print/1" => {
            crate::printing::evaluate(&request.problem, &request.out, true)
        }
        "iges" => crate::iges::evaluate(&request.problem, &request.out),
        "name-edit" => {
            let report = crate::name_checks::check(&request.problem);
            Ok(json!({"format":"catallax-manifest/3",
                "status":if report["status"] == "invalid" {"invalid-question"} else {"answered"},
                "exact":false,"marks":[],"refusal":null,"step":null,"name_edit":report}))
        }
        "question" => {
            let text = serde_json::to_string(&request.problem)?;
            let manifest = match crate::parse_question(&text) {
                Ok(question) => crate::answer_deterministic(&question, &request.out)?,
                Err(error) => crate::failure(
                    error.question_id,
                    crate::Status::InvalidQuestion,
                    "cli.invalid-question",
                    error.detail,
                ),
            };
            let mut value: Value = serde_json::from_str(&crate::render_manifest(&manifest))?;
            value["format"] = json!("catallax-manifest/3");
            Ok(value)
        }
        "recipe" if request.problem["format"] == "catallax-stand-in/1" => {
            crate::stand_in::evaluate(&request.problem, &request.out)
        }
        "recipe" if crate::certified_recipe::is_problem(&request.problem) => {
            crate::certified_recipe::evaluate(&request.problem, &request.out)
        }
        "compare" if request.problem["format"] == FITTED_SWEEP_FORMAT => {
            Ok(fitted_sweep(&request.problem))
        }
        "recipe" | "compare" | "field" => {
            let display_started = Instant::now();
            // A seamed STEP wrapper holds one recipe whose file must meet the
            // seam contract; everything else about the request is unchanged.
            let seamed = request.problem["format"] == SEAMED_STEP_FORMAT;
            let problem = if seamed {
                match request.problem.as_object() {
                    Some(object)
                        if request.source == "recipe"
                            && object.len() == 2
                            && object.contains_key("recipe") =>
                    {
                        &request.problem["recipe"]
                    }
                    _ => {
                        let mut value = refused(
                            "cli.step-wrapper",
                            "catallax-step/1 needs exactly format and recipe, on the recipe source",
                        );
                        value["status"] = json!("invalid-question");
                        return Ok(value);
                    }
                }
            } else {
                &request.problem
            };
            if request.source == "recipe"
                && let Some(response) =
                    crate::numerical_step::evaluate_definition(problem, None, &request.out)
            {
                return response;
            }
            let checks = if problem["format"] == "catallax-face-check/1" {
                if request.source != "recipe" {
                    return Ok(refused(
                        "cli.face-definition",
                        "face checks require the recipe adapter",
                    ));
                }
                match crate::face_checks::FaceChecks::parse(problem) {
                    Ok(checks) => Some(checks),
                    Err(error) => return Ok(refused(error.code, error.detail)),
                }
            } else {
                None
            };
            let imported = match crate::import_recipe::parse(problem) {
                Ok(imported) => imported,
                Err(error) => return Ok(refused(error.code, error.detail)),
            };
            let empty_files = catallax_features::ImportFiles::new();
            let (problem, files) = imported.as_ref().map_or_else(
                || (checks.as_ref().map_or(problem, |c| &c.recipe), &empty_files),
                |(recipe, files)| (*recipe, files),
            );
            let recipe = match catallax_recipe::Recipe::parse(&problem.to_string()) {
                Ok(recipe) => recipe,
                Err(error) => {
                    let mut value = refused("cli.invalid-recipe", error);
                    value["status"] = json!("invalid-question");
                    return Ok(value);
                }
            };
            if request.source == "field" {
                let mut dec = Decider::default();
                let compile_started = Instant::now();
                let work_before = catallax_numbers::current_operation_work().used;
                let plan = match catallax_field::Plan::compile_with_files_checked(
                    &recipe, files, &mut dec,
                ) {
                    Ok(plan) => plan,
                    Err(error) => return Ok(refused(error.code, error.detail)),
                };
                let compile = json!({"decisions":dec.stats().decisions,
                    "work":catallax_numbers::current_operation_work().used.saturating_sub(work_before),
                    "wall_ms":milliseconds(compile_started.elapsed())});
                let options = catallax_field::display::Options::default();
                let span = catallax_numbers::OperationSpan::begin(
                    "field",
                    &recipe.result,
                    "display",
                    &dec,
                );
                let mut diagnostics = catallax_field::display::Diagnostics::default();
                let mesh = catallax_field::display::mesh_plan_reported(
                    &plan,
                    &options,
                    &mut dec,
                    &mut diagnostics,
                );
                span.finish(&dec, mesh.as_ref().err(), None);
                let first_mesh_ms = display_started.elapsed().as_secs_f64() * 1000.0;
                let diagnostics = display_diagnostics(&plan, &diagnostics, compile);
                let mesh = match mesh {
                    Ok(mesh) => mesh,
                    Err(error) if error.code == "field.display-lattice" => {
                        return lattice_preview(
                            &recipe.result,
                            &plan,
                            &request.out,
                            display_started,
                            &mut dec,
                        );
                    }
                    Err(error) => {
                        let mut manifest = refused(error.code, error.detail);
                        manifest["display_diagnostics"] = diagnostics;
                        return Ok(manifest);
                    }
                };
                let mut file = fs::File::create(request.out.join("display.obj"))?;
                mesh.write_obj(&mut file)?;
                return Ok(json!({
                    "format":"catallax-manifest/3","status":"answered","exact":true,
                    "field":{"faces":plan.faces().len(),"proven_empty":plan.is_proven_empty()},
                    "face_measurements":{
                        "format":"catallax-face-measurements/1","faces":[],"edit":null,
                        "display":{"first_mesh_ms":first_mesh_ms,"file":"display.obj",
                            "vertices":mesh.positions.len(),"triangles":mesh.triangles.len(),
                            "chord_tolerance_mm":options.tolerance.to_string(),
                            "deviation_bound_mm":mesh.max_deviation.to_string(),
                            "coverage":"two-sided distance to the defined result boundary",
                            "cells":mesh.cells}
                    },
                    "marks":[],"refusal":null,"step":null,"display_diagnostics":diagnostics
                }));
            }
            if request.source == "compare" {
                let controller = catallax_compare::Controller::default();
                controller.begin().check_with_files(
                    &recipe,
                    files,
                    &catallax_compare::Options::default(),
                );
                let report = controller
                    .latest()
                    .expect("synchronous comparison publishes");
                if let Some(refusal) = &report.refusal {
                    return Ok(refused(refusal.code, &refusal.detail));
                }
                let verdict = match report.verdict {
                    catallax_compare::Verdict::Agree => "agree",
                    catallax_compare::Verdict::Disagree => "disagree",
                    catallax_compare::Verdict::Unresolved => "unresolved",
                };
                let findings: Vec<_> = report.findings.iter().map(|finding| {
                    let (code, detail) = match &finding.reason {
                        catallax_compare::Reason::Gap => ("compare.gap", String::new()),
                        catallax_compare::Reason::Origins => ("compare.origins", String::new()),
                        catallax_compare::Reason::Direction => ("compare.direction", String::new()),
                        catallax_compare::Reason::Unresolved(detail) => ("compare.unresolved", detail.clone()),
                    };
                    json!({"code":code,"detail":detail,"pass":match finding.pass {
                        catallax_compare::Pass::Forward=>"forward",catallax_compare::Pass::Reverse=>"reverse"},
                        "witness":format!("{:?}",finding.point),
                        "brep_faces":format!("{:?}",finding.brep_faces),
                        "field_faces":format!("{:?}",finding.field_faces),
                        "gap":format!("{:?}",finding.gap)})
                }).collect();
                let unsupported: Vec<_> = report.not_comparable.iter().map(|entry| json!({"step":entry.step.to_string(),"operation":entry.operation,"reason":entry.reason})).collect();
                let mut manifest = json!({"format":"catallax-manifest/3","status":"answered", "exact":false,
                    "comparison":{"verdict":verdict,"forward_vertices":report.forward_vertices,
                    "reverse_samples":report.reverse_samples,
                    "sampled_distance_upper_mm":report.sampled_distance_upper.as_ref().map(ToString::to_string),
                    "findings":findings,"not_comparable":unsupported},
                    "marks":[],"refusal":null,"step":null});
                if imported.is_some() {
                    if let Some(error) = &report.refusal {
                        manifest["refusal"] = json!({"code":error.code,"detail":error.detail});
                    }
                    if let Some(agreement) = &report.import_agreement {
                        let volume = |value: &catallax_measure::Enclosure| json!({"lower":value.lo.to_string(),"upper":value.hi.to_string()});
                        let points: Vec<_> = agreement.points.iter().map(|p| json!({
                            "point":[p.point.x.to_string(),p.point.y.to_string(),p.point.z.to_string()],
                            "brep":format!("{:?}",p.brep).to_lowercase(),
                            "field":format!("{:?}",p.field).to_lowercase(),
                        })).collect();
                        manifest["comparison"]["import_agreement"] = json!({
                            "points":points,
                            "brep_volume_mm3":volume(&agreement.brep_volume),
                            "field_volume_mm3":volume(&agreement.field_volume),
                            "volume_difference_upper_mm3":agreement.volume_difference_upper.to_string(),
                            "volume_difference_allowed_mm3":agreement.volume_difference_allowed.to_string(),
                            "volume_agrees":agreement.volume_agrees,
                        });
                    }
                }
                return Ok(manifest);
            }
            let mut dec = Decider::default();
            if request.source == "recipe"
                && checks.is_none()
                && let Some(manifest) =
                    crate::numerical_loft_step::evaluate(&recipe, files, &request.out, &mut dec)?
            {
                return crate::numerical_step::after_loft_preflight(
                    &recipe,
                    files,
                    &manifest,
                    &request.out,
                    &mut dec,
                )
                .unwrap_or(Ok(manifest));
            }
            let built = if checks.is_none() {
                use crate::numerical_step::RecipeBuild;
                match crate::numerical_step::build_recipe(
                    &recipe,
                    files,
                    &mut dec,
                    &request.out,
                    None,
                    |dec| catallax_features::evaluate_with_files(&recipe, files, dec),
                ) {
                    RecipeBuild::Standard(built) => built,
                    RecipeBuild::Numerical(response) => return response,
                }
            } else {
                catallax_features::evaluate_with_files(&recipe, files, &mut dec)
            };
            let mut built = match built {
                Ok(built) => built,
                Err(catallax_features::BuildError::Geometry { step, refusal }) => {
                    let mut value = refused(refusal.code, refusal.detail);
                    value["refusal"]["step"] = json!(step.to_string());
                    return Ok(value);
                }
                Err(error) => return Ok(refused("cli.invalid-recipe", error)),
            };
            if !built.stand_ins.is_empty() {
                return Ok(refused(
                    "field.stand-in-export",
                    "a field envelope alone is not a mass-equivalent stand-in",
                ));
            }
            let measurements = if let Some(checks) = checks {
                match checks.report(&recipe, &mut built, display_started, &mut dec) {
                    Ok(report) => Some(report),
                    Err(error) => return Ok(refused(error.code, error.detail)),
                }
            } else {
                None
            };
            if built.model.blend_base(built.result).is_some() {
                let mut manifest =
                    crate::certified_recipe::fitted_recipe(&recipe, built, &request.out, &mut dec)?;
                // The certified writers take their own options; hold their
                // file to the seam contract after it is written.
                let path = request.out.join("answer.step");
                if seamed && path.exists() {
                    if let Err(refusal) = catallax_step::check_seams(&fs::read(&path)?) {
                        fs::remove_file(&path)?;
                        return Ok(refused(refusal.code, refusal.detail));
                    }
                    manifest["step"]["seams"] = json!("required");
                }
                if let Some(measurements) = measurements {
                    manifest["face_measurements"] = measurements;
                }
                return Ok(manifest);
            }
            let exact_spline = match catallax_topology::DraftedCylinder::of_body(
                &built.model,
                built.result,
                &mut dec,
            ) {
                Ok(cell) => cell.is_some(),
                Err(error) => return Ok(refused(error.code, error.detail)),
            } || crate::exact_conical_bands(&built.model, built.result);
            let exact_spline = match catallax_topology::LinearFilletBand::in_body(
                &built.model,
                built.result,
                &mut dec,
            ) {
                Ok(variable) => exact_spline || variable,
                Err(error) => return Ok(refused(error.code, error.detail)),
            };
            let exact_spline = match catallax_topology::RollingMitreBand::in_body(
                &built.model,
                built.result,
                &mut dec,
            ) {
                Ok(mitre) => exact_spline || mitre,
                Err(error) => return Ok(refused(error.code, error.detail)),
            };
            let exact_spline = match catallax_topology::BezierExtrusionBand::in_body(
                &built.model,
                built.result,
                &mut dec,
            ) {
                Ok(bezier) => exact_spline || bezier,
                Err(error) => return Ok(refused(error.code, error.detail)),
            };
            // The checked loft cell cover retains the exact recipe surface;
            // it needs spline vocabulary, not a fitted-geometry certificate.
            let exact_spline = exact_spline
                || crate::exact_rational_splines(&built.model, built.result)
                || built
                    .model
                    .chart_expansion(built.result)
                    .is_some_and(catallax_topology::ChartExpansion::needs_cells);
            let span =
                catallax_numbers::OperationSpan::begin("brep", &recipe.result, "summarize", &dec);
            let summary = crate::result_summary(
                &built.model,
                built.result,
                &mut dec,
                if exact_spline {
                    crate::SummaryExchange::Certified
                } else {
                    crate::SummaryExchange::Analytic
                },
            );
            span.finish(&dec, summary.as_ref().err(), None);
            let summary = match summary {
                Ok(summary) => summary,
                Err(error) => return Ok(refused(error.code, error.detail)),
            };
            let mut step = Value::Null;
            let mut marks: Vec<_> = built
                .model
                .body(built.result)
                .marks
                .iter()
                .map(|mark| crate::mark_entry(mark, None))
                .collect();
            if summary.kind != "empty" {
                let mut file = fs::File::create(request.out.join("answer.step"))?;
                let span =
                    catallax_numbers::OperationSpan::begin("brep", &recipe.result, "step", &dec);
                let exported = catallax_step::write_step(
                    &built.model,
                    &[built.result],
                    &catallax_step::StepOptions {
                        seams: if seamed {
                            catallax_step::Seams::Required
                        } else {
                            catallax_step::Seams::Legacy
                        },
                        ..Default::default()
                    },
                    &mut dec,
                    &mut file,
                );
                span.finish(
                    &dec,
                    exported.as_ref().err(),
                    exported.as_ref().ok().map(|answer| &answer.marks),
                );
                match exported {
                    Ok(answer) => {
                        let approximate = answer
                            .marks
                            .iter()
                            .any(|mark| mark.code == "step.approximate-pipe-end");
                        marks.extend(
                            answer
                                .marks
                                .iter()
                                .map(|mark| crate::mark_entry(mark, None)),
                        );
                        let report = answer.value;
                        crate::write_step_regularizations(&request.out, &report)?;
                        step = json!({"file":"answer.step","max_deviation":report.max_deviation.to_decimal_bounds(40).1,
                            "approximated_curves":report.approximated_curves,"added_vertices":report.added_vertices,"added_edges":report.added_edges});
                        if approximate {
                            step["approximate"] = json!(true);
                            step["deviation_scope"] = json!("certified-components-only");
                            step["requested_tolerance_mm"] = json!(
                                catallax_step::StepOptions::default()
                                    .curve_tolerance
                                    .to_string()
                            );
                        }
                        if seamed {
                            step["seams"] = json!("required");
                        }
                    }
                    // Numerical first: no exact STEP form becomes a checked
                    // approximate file, never an exact answer.
                    Err(error)
                        if matches!(
                            error.code,
                            "step.unsupported-geometry" | "numbers.geometric-gap-unproven"
                        ) =>
                    {
                        match crate::numerical_step::embedded_exact(
                            &built.model,
                            built.result,
                            &recipe,
                            &request.out,
                            &mut dec,
                        )? {
                            None => return Ok(refused(error.code, error.detail)),
                            Some(Err(numerical)) => {
                                return Ok(refused(numerical.code, numerical.detail));
                            }
                            Some(Ok(value)) => {
                                step = value;
                                marks.push(crate::mark_entry(
                                    &catallax_numbers::Mark::new(
                                        "step.numerical-approximate",
                                        catallax_numbers::BoundKind::Value,
                                        catallax_numbers::Rational::one(),
                                        "numerically checked STEP embedding at the requested tolerance; complete body bound unestablished",
                                    ),
                                    None,
                                ));
                            }
                        }
                    }
                    Err(error) => return Ok(refused(error.code, error.detail)),
                }
            }
            let format = if exact_spline {
                "catallax-manifest/5"
            } else {
                "catallax-manifest/3"
            };
            let mut manifest = json!({"format":format,"status":"answered","exact":marks.is_empty(),
                "result":summary,"marks":marks,"step":step,"refusal":null});
            if let Some(measurements) = measurements {
                manifest["face_measurements"] = measurements;
            }
            Ok(manifest)
        }
        _ => {
            let mut value = refused(
                "cli.invalid-source",
                "use question, recipe, field, print, iges, compare, or name-edit",
            );
            value["status"] = json!("invalid-question");
            Ok(value)
        }
    }
}

fn milliseconds(elapsed: std::time::Duration) -> f64 {
    elapsed.as_secs_f64() * 1000.0
}

/// Deterministic display counters, each beside its observed `wall_ms` clock.
fn display_diagnostics(
    plan: &catallax_field::Plan,
    report: &catallax_field::display::Diagnostics,
    compile: Value,
) -> Value {
    let cost = |c: &catallax_field::display::Cost| {
        json!({
            "cells":c.cells,"max_depth":c.max_depth,"decisions":c.decisions,"work":c.work,
            "wall_ms":c.elapsed.map(milliseconds)
        })
    };
    let faces:Vec<_> = report.faces.iter().map(|f|json!({
        "face":f.face.index(),"origin":plan.faces()[f.face.index()].origin,
        "candidate_cells":f.candidate_cells,"max_depth":f.max_depth,"queries":cost(&f.queries)
    })).collect();
    let supports:Vec<_> = report.supports.iter().enumerate().map(|(i,s)|json!({
        "support":i,"faces":s.faces.iter().map(|f|f.index()).collect::<Vec<_>>(),
        "origins":s.faces.iter().map(|f|&plan.faces()[f.index()].origin).collect::<Vec<_>>(),
        "total":cost(&s.total),"classification":cost(&s.classification),
        "queries":cost(&s.queries),"emission":cost(&s.emission)
    })).collect();
    json!({"format":"catallax-display-diagnostics/1","compile":compile,
        "total":cost(&report.total),"common":cost(&report.common),
        "faces":faces,"supports":supports})
}

/// The certified display refuses periodic beams. The lattice stage shows them from the
/// field alone as an unproved coarse mesh, which is never reported as exact.
fn lattice_preview(
    result: &catallax_recipe::StepId,
    plan: &catallax_field::Plan,
    out: &std::path::Path,
    started: Instant,
    dec: &mut Decider,
) -> std::io::Result<Value> {
    let span = catallax_numbers::OperationSpan::begin("field", result, "preview", dec);
    let preview =
        catallax_field::lattice_stage::default_preview_options(plan, dec).and_then(|options| {
            catallax_field::lattice_stage::preview_plan(plan, &options, dec)
                .map(|preview| (options, preview))
        });
    span.finish(dec, preview.as_ref().err(), None);
    let (options, preview) = match preview {
        Ok(preview) => preview,
        Err(error) => return Ok(refused(error.code, error.detail)),
    };
    let mut file = fs::File::create(out.join("display.obj"))?;
    preview.write_obj(&mut file)?;
    Ok(json!({
        "format":"catallax-manifest/3","status":"answered","exact":false,
        "field":{"faces":plan.faces().len(),"proven_empty":plan.is_proven_empty()},
        "face_measurements":{
            "format":"catallax-face-measurements/1","faces":[],"edit":null,
            "display":{"first_mesh_ms":started.elapsed().as_secs_f64() * 1000.0,
                "file":"display.obj","proof":"unproved",
                "vertices":preview.mesh.positions.len(),"triangles":preview.mesh.triangles.len(),
                "chord_tolerance_mm":options.tolerance.to_string(),
                "cells":preview.mesh.cells}
        },
        "marks":[],"refusal":null,"step":null
    }))
}

fn work_summary(work: catallax_numbers::OperationWork, limit: u64) -> Value {
    json!({"used":work.used,"limit":limit,"exhausted":work.exhausted,
        "refunded":work.refunded,
        "uncharged":work.uncharged,
        "target":catallax_app::TARGET_BUILD_WORK,
        "over_target":work.used > catallax_app::TARGET_BUILD_WORK})
}
