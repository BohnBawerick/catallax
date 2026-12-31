//! Catallax CLI and the legacy `exact-brep` exchange program.
//!
//! Reads question files, answers them with pieces 1 to 7, and writes the
//! manifest and STEP file defined in `docs/JUDGE-INTERFACE.md`. This crate is
//! not a piece; it holds no geometry of its own.

mod bounded;
mod certified_recipe;
mod face_checks;
mod iges;
mod import_recipe;
mod manifest;
mod name_checks;
mod numerical_loft_step;
mod numerical_step;
mod printing;
mod question;
mod recipe_edit;
mod stand_in;
pub mod verification;

pub use bounded::{
    BoundedSummary, numerical_build_summary, numerical_evidence_summary, operation_result_summary,
};

pub use manifest::{
    Bound, KernelInfo, Manifest, MarkEntry, Properties, RefusalEntry, ResultSummary, Stats, Status,
    StepStats, StepSummary, render_manifest,
};
pub use question::{
    ExportRequest, Limits, MeasureRequest, Operand, Question, QuestionError, ShapeSpec, Step,
    parse_question,
};

use std::{
    collections::BTreeMap,
    fs::{self, File},
    io,
    path::Path,
    time::{Duration, Instant},
};

use catallax_numbers::{BoundKind, Decider, Mark, Refusal};
use catallax_topology::{BodyId, BodyKind, Model};

/// The question format this build reads.
pub const QUESTION_FORMAT: &str = "exact-brep-question/2";

/// The manifest format this build writes.
pub const MANIFEST_FORMAT: &str = "exact-brep-manifest/2";

/// The question format whose STEP file carries seam curves and pcurves on
/// every curved face, or refuses `step.seam-unsupported`.
pub const SEAMED_QUESTION_FORMAT: &str = "exact-brep-question/3";

/// The manifest format that answers a [`SEAMED_QUESTION_FORMAT`] question.
pub const SEAMED_MANIFEST_FORMAT: &str = "exact-brep-manifest/3";

/// Answers a question and writes its STEP file when requested.
/// The caller writes the returned manifest with [`render_manifest`].
/// Output failures are I/O errors; geometric refusals are manifests.
pub fn answer(question: &Question, out_dir: &Path) -> io::Result<Manifest> {
    answer_since(question, out_dir, Instant::now())
}

/// Answers using the executable's start time for the deadline and wall time.
pub fn answer_since(question: &Question, out_dir: &Path, started: Instant) -> io::Result<Manifest> {
    answer_with_deadline(question, out_dir, started, true)
}

/// Answers with deterministic operation accounting supplied by the caller.
pub fn answer_deterministic(question: &Question, out_dir: &Path) -> io::Result<Manifest> {
    answer_with_deadline(question, out_dir, Instant::now(), false)
}

fn answer_with_deadline(
    question: &Question,
    out_dir: &Path,
    started: Instant,
    legacy: bool,
) -> io::Result<Manifest> {
    prepare_output(out_dir)?;
    let mut manifest = failure(
        Some(question.id.clone()),
        Status::Refused,
        "cli.internal-error",
        "answer did not complete",
    );
    manifest.format = question.manifest_format();
    let mut model = Model::new();
    let mut dec = Decider::default();
    if legacy {
        dec.set_deadline(started.checked_add(Duration::from_millis(question.limits.deadline_ms)));
    }
    let result = evaluate(
        question,
        out_dir,
        &mut model,
        &mut dec,
        &mut manifest,
        !legacy,
    )
    .and_then(|()| dec.check_deadline().map_err(Failure::from));
    manifest.stats.wall_ms = milliseconds(started.elapsed());
    manifest.stats.decisions = dec.take_stats();
    match result {
        Ok(()) => {}
        Err(Failure::Refusal(refusal, step, stage)) => {
            if refusal.code == "numbers.deadline" {
                prepare_output(out_dir)?;
            }
            manifest.status = Status::Refused;
            manifest.exact = false;
            manifest.result = None;
            manifest.properties = None;
            manifest.step = None;
            manifest.refusal = Some(RefusalEntry {
                code: refusal.code.into(),
                step,
                stage,
                detail: refusal.detail,
            });
        }
        Err(Failure::Io(error)) => return Err(error),
    }
    Ok(manifest)
}

/// Forces how many threads the exact kernel uses for one request, in place of
/// every available core. The count changes no answer, refusal or work count.
pub fn set_threads(count: std::num::NonZeroUsize) {
    catallax_numbers::set_threads(Some(count));
}

/// Creates the output directory and removes stale geometry artifacts.
pub fn prepare_output(out_dir: &Path) -> io::Result<()> {
    fs::create_dir_all(out_dir)?;
    for name in [
        "answer.step",
        "answer.igs",
        "display.obj",
        "print.stl",
        "step-regularizations.json",
    ] {
        match fs::remove_file(out_dir.join(name)) {
            Ok(()) => (),
            Err(error) if error.kind() == io::ErrorKind::NotFound => (),
            Err(error) => return Err(error),
        }
    }
    Ok(())
}

pub(crate) fn write_step_regularizations(
    out_dir: &Path,
    report: &catallax_step::StepReport,
) -> io::Result<()> {
    if report.regularizations.is_empty() {
        return Ok(());
    }
    let records: Vec<_> = report
        .regularizations
        .iter()
        .map(|record| {
            serde_json::json!({
                "face": record.face.index(),
                "edges": record.edges.map(|edge| edge.index()),
                "merged_faces": record.merged_faces.map(|face| face.index()),
                "max_deviation_mm": record.max_deviation.to_string(),
                "removed_faces": record.removed_faces,
                "removed_edges": record.removed_edges,
            })
        })
        .collect();
    fs::write(
        out_dir.join("step-regularizations.json"),
        serde_json::to_vec_pretty(&serde_json::json!({
            "format": "catallax-step-regularizations/1",
            "faces": report.faces, "edges": report.edges, "vertices": report.vertices,
            "max_deviation_mm": report.max_deviation.to_string(),
            "regularizations": records,
        }))?,
    )
}

/// Makes an invalid-question or internal-error manifest.
pub fn failure(
    question_id: Option<String>,
    status: Status,
    code: &str,
    detail: impl Into<String>,
) -> Manifest {
    Manifest {
        bounded: None,
        format: MANIFEST_FORMAT,
        question_id,
        kernel: kernel_info(),
        status,
        exact: false,
        result: None,
        properties: None,
        step: None,
        marks: Vec::new(),
        refusal: Some(RefusalEntry {
            code: code.into(),
            step: None,
            stage: None,
            detail: detail.into(),
        }),
        stats: Stats::default(),
    }
}

fn kernel_info() -> KernelInfo {
    KernelInfo {
        name: "exact-brep".into(),
        version: env!("CARGO_PKG_VERSION").into(),
        commit: env!("CATALLAX_COMMIT").into(),
    }
}

enum Failure {
    Refusal(Refusal, Option<String>, Option<String>),
    Io(io::Error),
}

impl From<Refusal> for Failure {
    fn from(value: Refusal) -> Self {
        Self::Refusal(value, None, None)
    }
}

impl From<io::Error> for Failure {
    fn from(value: io::Error) -> Self {
        Self::Io(value)
    }
}

/// A question body, before measurement, topology summary or STEP export.
/// The model owns its operands and intermediate bodies as well as the result.
pub struct BuiltQuestion {
    /// Geometry and topology produced by the question.
    pub model: Model,
    /// The requested result in `model`.
    pub body: BodyId,
    /// Construction marks only; measurement never changes these.
    pub marks: Vec<MarkEntry>,
    /// Boolean work recorded in question order.
    pub per_step: Vec<StepStats>,
}

/// A construction refusal, with its boolean step and stage when applicable.
#[derive(Debug)]
pub struct BuildError {
    /// The kernel refusal.
    pub refusal: Refusal,
    /// Failing boolean step, or `None` for operand construction.
    pub step: Option<String>,
    /// Failing boolean stage, when known.
    pub stage: Option<String>,
}

impl BuildError {
    /// Stable code for programs, without parsing the explanation.
    pub fn code(&self) -> &'static str {
        self.refusal.code
    }
}
impl std::fmt::Display for BuildError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let Some(step) = &self.step {
            write!(f, "step {step}: ")?;
        }
        write!(f, "{}", self.refusal.detail)
    }
}

impl std::error::Error for BuildError {}

impl From<Refusal> for BuildError {
    fn from(refusal: Refusal) -> Self {
        Self {
            refusal,
            step: None,
            stage: None,
        }
    }
}

impl From<BuildError> for Failure {
    fn from(error: BuildError) -> Self {
        Self::Refusal(error.refusal, error.step, error.stage)
    }
}

/// Builds a parsed question without measuring or exporting it.
///
/// `question.measure`, `question.export` and `question.limits` are output-command
/// settings, not construction work. The caller controls `dec` and its deadline.
/// Request proven properties later with `catallax_measure::mass_properties`,
/// `volume` or `area`, passing the returned model and body.
pub fn build_question(question: &Question, dec: &mut Decider) -> Result<BuiltQuestion, BuildError> {
    let mut model = Model::new();
    let mut per_step = Vec::new();
    let built = build_into(question, &mut model, dec, &mut per_step)?;
    Ok(BuiltQuestion {
        model,
        body: built.body,
        marks: built.marks,
        per_step,
    })
}

struct Built {
    body: BodyId,
    marks: Vec<MarkEntry>,
}

fn build_into(
    question: &Question,
    model: &mut Model,
    dec: &mut Decider,
    per_step: &mut Vec<StepStats>,
) -> Result<Built, BuildError> {
    let mut bodies = BTreeMap::new();
    for (name, operand) in &question.operands {
        let span = catallax_numbers::OperationSpan::begin(
            "brep",
            name,
            match operand.shape {
                ShapeSpec::Block { .. } => "block",
                ShapeSpec::Cylinder { .. } => "cylinder",
                ShapeSpec::Sphere { .. } => "sphere",
                ShapeSpec::Cone { .. } => "cone",
                ShapeSpec::Torus { .. } => "torus",
            },
            dec,
        );
        if let Err(refusal) = dec.check_deadline() {
            span.finish(dec, Some(&refusal), None);
            return Err(refusal.into());
        }
        let pose = &operand.pose;
        let body = match &operand.shape {
            ShapeSpec::Block { size } => catallax_topology::block(model, size.clone(), pose),
            ShapeSpec::Cylinder { radius, height } => {
                catallax_topology::cylinder(model, radius.clone(), height.clone(), pose)
            }
            ShapeSpec::Sphere { radius } => catallax_topology::sphere(model, radius.clone(), pose),
            ShapeSpec::Cone {
                base_radius,
                top_radius,
                height,
            } => catallax_topology::cone(
                model,
                base_radius.clone(),
                top_radius.clone(),
                height.clone(),
                pose,
            ),
            ShapeSpec::Torus { major, minor } => {
                catallax_topology::torus(model, major.clone(), minor.clone(), pose)
            }
        };
        span.finish(
            dec,
            body.as_ref().err(),
            body.as_ref().ok().map(|id| &model.body(*id).marks),
        );
        let body = body?;
        let marks = model
            .body(body)
            .marks
            .iter()
            .map(|mark| mark_entry(mark, None))
            .collect();
        bodies.insert(name.as_str(), Built { body, marks });
    }
    // Each step is a task that waits for the two bodies it names.
    #[cfg(feature = "work-span")]
    let tasks = catallax_numbers::work_span::steps("recipe steps");
    // Step outputs of this question, by step position.
    #[cfg(feature = "work-span")]
    let (outputs, position) = (catallax_numbers::work_span::Instance::new(), |id: &str| {
        question
            .steps
            .iter()
            .position(|step| step.id == id)
            .map_or(u64::MAX, |index| index as u64)
    });
    for step in &question.steps {
        #[cfg(feature = "work-span")]
        let _task = tasks.task();
        #[cfg(feature = "work-span")]
        let _output = {
            use catallax_numbers::work_span;
            for input in &step.args {
                work_span::read_at("recipe step output", outputs.id(), position(input));
            }
            work_span::write_on_drop_at("recipe step output", outputs.id(), position(&step.id))
        };
        let span = catallax_numbers::OperationSpan::begin(
            "brep",
            &step.id,
            match step.op {
                catallax_boolean::BoolOp::Unite => "union",
                catallax_boolean::BoolOp::Intersect => "intersect",
                catallax_boolean::BoolOp::Subtract => "subtract",
                _ => "unknown",
            },
            dec,
        );
        if let Err(refusal) = dec.check_deadline() {
            span.finish(dec, Some(&refusal), None);
            return Err(BuildError {
                refusal,
                step: Some(step.id.clone()),
                stage: Some("intersect".into()),
            });
        }
        let a = &bodies[step.args[0].as_str()];
        let b = &bodies[step.args[1].as_str()];
        if a.body == b.body {
            let body = match step.op {
                catallax_boolean::BoolOp::Unite | catallax_boolean::BoolOp::Intersect => a.body,
                catallax_boolean::BoolOp::Subtract => model.add_body(catallax_topology::Body {
                    kind: BodyKind::Empty,
                    lumps: Vec::new(),
                    wires: Vec::new(),
                    marks: model.body(a.body).marks.clone(),
                }),
                _ => panic!("unknown boolean operation"),
            };
            let marks = a.marks.clone();
            per_step.push(StepStats {
                id: step.id.clone(),
                wall_ms: 0,
                decisions: 0,
                not_exact: 0,
            });
            span.finish(dec, None, Some(&model.body(body).marks));
            bodies.insert(step.id.as_str(), Built { body, marks });
            continue;
        }
        let before = dec.stats().clone();
        let start = Instant::now();
        let result = catallax_boolean::boolean(model, a.body, b.body, step.op, dec);
        span.finish(
            dec,
            result.as_ref().err().map(|error| &error.refusal),
            result.as_ref().ok().map(|answer| &answer.marks),
        );
        per_step.push(StepStats {
            id: step.id.clone(),
            wall_ms: milliseconds(start.elapsed()),
            decisions: dec.stats().decisions - before.decisions,
            not_exact: dec.stats().not_exact - before.not_exact,
        });
        let answer = result.map_err(|error| BuildError {
            refusal: error.refusal,
            step: Some(step.id.clone()),
            stage: Some(stage_name(error.stage).into()),
        })?;
        let added = answer
            .marks
            .len()
            .checked_sub(a.marks.len() + b.marks.len())
            .expect("boolean retains operand marks");
        let mut marks: Vec<_> = answer
            .marks
            .iter()
            .take(added)
            .map(|mark| mark_entry(mark, Some(&step.id)))
            .collect();
        marks.extend_from_slice(&a.marks);
        marks.extend_from_slice(&b.marks);
        bodies.insert(
            step.id.as_str(),
            Built {
                body: answer.body,
                marks,
            },
        );
    }
    Ok(bodies
        .remove(question.result.as_str())
        .expect("parsed result exists"))
}

fn evaluate(
    question: &Question,
    out_dir: &Path,
    model: &mut Model,
    dec: &mut Decider,
    manifest: &mut Manifest,
    extended: bool,
) -> Result<(), Failure> {
    let built = build_into(question, model, dec, &mut manifest.stats.per_step)?;
    manifest.marks.clone_from(&built.marks);
    let request = &question.measure;
    let span = catallax_numbers::OperationSpan::begin("brep", &question.result, "measure", dec);
    let measured = (|| -> Result<Properties, Refusal> {
        let mut properties = Properties {
            volume: None,
            area: None,
            centroid: None,
            inertia: None,
        };
        let mut decimals = Decimals::new(&request.accuracy);
        if request.centroid {
            let answer =
                catallax_measure::volume_area_centroid(model, built.body, &request.accuracy, dec)?;
            manifest
                .marks
                .extend(answer.marks.iter().map(|mark| mark_entry(mark, None)));
            if request.volume {
                properties.volume = Some(decimals.scalar(&answer.value.volume));
            }
            if request.area {
                properties.area = Some(decimals.scalar(&answer.value.area));
            }
            let volume = &answer.value.volume;
            let centre = answer.value.centroid.as_ref();
            properties.centroid = Some(centre.map(|centre| decimals.centre(centre, volume)));
        } else {
            if request.volume {
                let answer = catallax_measure::volume(model, built.body, &request.accuracy, dec)?;
                manifest
                    .marks
                    .extend(answer.marks.iter().map(|mark| mark_entry(mark, None)));
                properties.volume = Some(decimals.scalar(&answer.value));
            }
            if request.area {
                let answer = catallax_measure::area(model, built.body, &request.accuracy, dec)?;
                manifest
                    .marks
                    .extend(answer.marks.iter().map(|mark| mark_entry(mark, None)));
                properties.area = Some(decimals.scalar(&answer.value));
            }
        }
        if request.inertia {
            let answer = catallax_measure::inertia(model, built.body, &request.accuracy, dec)?;
            manifest
                .marks
                .extend(answer.marks.iter().map(|mark| mark_entry(mark, None)));
            properties.inertia = Some(answer.value.as_ref().map(|own| decimals.tensor(own)));
        }
        decimals.mark(&mut manifest.marks);
        Ok(properties)
    })();
    span.finish(dec, measured.as_ref().err(), None);
    let properties = measured?;
    let span = catallax_numbers::OperationSpan::begin("brep", &question.result, "summarize", dec);
    let summary = result_summary(
        model,
        built.body,
        dec,
        if extended {
            SummaryExchange::Analytic
        } else {
            SummaryExchange::Legacy
        },
    );
    span.finish(dec, summary.as_ref().err(), None);
    let summary = summary?;
    if question.export.step && model.body(built.body).kind != BodyKind::Empty {
        let path = out_dir.join("answer.step");
        let mut file = File::create(&path)?;
        let span = catallax_numbers::OperationSpan::begin("brep", &question.result, "step", dec);
        let exported = catallax_step::write_step(
            model,
            &[built.body],
            &question.export.options,
            dec,
            &mut file,
        );
        span.finish(
            dec,
            exported.as_ref().err(),
            exported.as_ref().ok().map(|answer| &answer.marks),
        );
        match exported {
            Ok(answer) => {
                let report = answer.value;
                let approximate = answer
                    .marks
                    .iter()
                    .any(|mark| mark.code == "step.approximate-pipe-end");
                write_step_regularizations(out_dir, &report)?;
                manifest
                    .marks
                    .extend(answer.marks.iter().map(|mark| mark_entry(mark, None)));
                let max_deviation = report.max_deviation.to_decimal_bounds(40).1;
                let decimal_deviation = catallax_numbers::Rational::parse(&max_deviation)
                    .expect("decimal deviation parses");
                if report.max_deviation <= question.export.options.curve_tolerance
                    && decimal_deviation > question.export.options.curve_tolerance
                {
                    manifest.marks.push(mark_entry(
                        &Mark::new(
                            "step.tolerance-not-reached",
                            BoundKind::Distance,
                            decimal_deviation,
                            "outward-rounded deviation exceeds the requested tolerance",
                        ),
                        None,
                    ));
                }
                manifest.step = Some(StepSummary {
                    bounded: None,
                    approximate: approximate.then_some(true),
                    deviation_scope: approximate.then_some("certified-components-only"),
                    file: "answer.step".into(),
                    max_deviation,
                    approximated_curves: report.approximated_curves,
                    added_vertices: report.added_vertices,
                    added_edges: report.added_edges,
                    seams: (question.export.options.seams == catallax_step::Seams::Required)
                        .then_some("required"),
                });
            }
            Err(error) => {
                drop(file);
                fs::remove_file(&path)?;
                if error.code == "step.io-error" {
                    return Err(Failure::Io(io::Error::other(error.detail)));
                }
                return Err(error.into());
            }
        }
    }
    manifest.status = Status::Answered;
    manifest.exact = manifest.marks.is_empty();
    manifest.result = Some(summary);
    manifest.properties = Some(properties);
    manifest.refusal = None;
    Ok(())
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum SummaryExchange {
    Legacy,
    Analytic,
    Certified,
}

/// Whether a body's spline faces are all exact rolling-pipe bands, and one is
/// a cone's. A cone's band keeps its wall rail as the carrier's own rational
/// row, a genuine spline curve with no fit to certify, so its result needs the
/// exact `bspline` vocabulary of manifest/5 rather than manifest/4's
/// tolerance certificate.
pub(crate) fn exact_conical_bands(model: &Model, body: BodyId) -> bool {
    let mut conical = false;
    for face in model.faces_of_body(body) {
        match model.geom().surface(model.face(face).surface) {
            catallax_shapes::Surface::BSpline(catallax_shapes::SplineSupport::RollingPipe(
                pipe,
            )) => conical |= pipe.is_conical(),
            catallax_shapes::Surface::BSpline(_) => return false,
            _ => {}
        }
    }
    conical
}

/// Exact rational supports retain their definitions after trimming and sewing.
/// Fitted supports still need their own certificate and exchange route.
pub(crate) fn exact_rational_splines(model: &Model, body: BodyId) -> bool {
    use catallax_shapes::{SplineSupport, Surface};
    let mut found = false;
    for face in model.faces_of_body(body) {
        match model.geom().surface(model.face(face).surface) {
            Surface::BSpline(SplineSupport::RationalPatch(_) | SplineSupport::RationalAtlas(_)) => {
                found = true;
            }
            Surface::BSpline(_) => return false,
            _ => {}
        }
    }
    found
        || model.edges_of_body(body).into_iter().any(|edge| {
            matches!(
                model.geom().curve(model.edge(edge).curve),
                catallax_shapes::Curve::BSpline(_)
            )
        })
}

pub(crate) fn result_summary(
    model: &Model,
    body: BodyId,
    dec: &mut Decider,
    exchange: SummaryExchange,
) -> Result<ResultSummary, Refusal> {
    let extended = exchange != SummaryExchange::Legacy;
    let certified = exchange == SummaryExchange::Certified;
    let counts = model.counts(body);
    // An exact band carries no gap to certify, so it keeps its own analytic tag.
    let exact_bands = model
        .faces_of_body(body)
        .into_iter()
        .filter(|face| {
            matches!(
                model.geom().surface(model.face(*face).surface),
                catallax_shapes::Surface::BSpline(catallax_shapes::SplineSupport::RollingPipe(_))
            )
        })
        .count();
    let mut faces_by_kind = BTreeMap::new();
    for (kind, count) in counts.faces_by_kind {
        let name = match kind {
            catallax_shapes::SurfaceKind::Plane => "plane",
            catallax_shapes::SurfaceKind::Cylinder => "cylinder",
            catallax_shapes::SurfaceKind::Cone => "cone",
            catallax_shapes::SurfaceKind::Sphere => "sphere",
            catallax_shapes::SurfaceKind::Torus | catallax_shapes::SurfaceKind::TorusSheet => {
                "torus"
            }
            catallax_shapes::SurfaceKind::BSpline if certified => "bspline",
            catallax_shapes::SurfaceKind::BSpline if extended && count == exact_bands => {
                "rolling-pipe"
            }
            catallax_shapes::SurfaceKind::BSpline => {
                return Err(Refusal::new(
                    catallax_numbers::GEOMETRIC_GAP_UNPROVEN,
                    "genuine spline geometry requires the certified manifest/4 exchange",
                ));
            }
            catallax_shapes::SurfaceKind::EllipticCylinder if extended => "elliptic-cylinder",
            catallax_shapes::SurfaceKind::EllipticCylinder => {
                return Err(Refusal::new(
                    "intersect.unsupported-pair",
                    "elliptic-cylinder face kinds require a versioned exchange contract",
                ));
            }
            _ => panic!("unknown surface kind"),
        };
        faces_by_kind.insert(name.into(), count);
    }
    let mut edges_by_kind = BTreeMap::new();
    for edge in model.edges_of_body(body) {
        let name = match catallax_intersect::curve_form(model.geom(), model.edge(edge).curve, dec)?
        {
            catallax_intersect::CurveForm::Line { .. } => "line",
            catallax_intersect::CurveForm::Circle { .. } => "circle",
            catallax_intersect::CurveForm::Ellipse { .. } => "ellipse",
            catallax_intersect::CurveForm::Branch => "intersection",
            catallax_intersect::CurveForm::PatchSection(_) if extended && exact_bands != 0 => {
                "intersection"
            }
            catallax_intersect::CurveForm::PatchSection(_)
            | catallax_intersect::CurveForm::PatchPair(_)
                if certified =>
            {
                "intersection"
            }
            catallax_intersect::CurveForm::BSpline(_) if certified => "bspline",
            catallax_intersect::CurveForm::BSpline(_) => {
                return Err(Refusal::new(
                    catallax_numbers::GEOMETRIC_GAP_UNPROVEN,
                    "genuine spline curves require the certified manifest/4 exchange",
                ));
            }
            catallax_intersect::CurveForm::Parabola { .. } if extended => "parabola",
            catallax_intersect::CurveForm::Hyperbola { .. } if extended => "hyperbola",
            catallax_intersect::CurveForm::Parabola { .. }
            | catallax_intersect::CurveForm::Hyperbola { .. } => {
                return Err(Refusal::new(
                    "intersect.unsupported-curve",
                    "open conic edge kinds require a versioned exchange contract",
                ));
            }
            _ => panic!("unknown curve form"),
        };
        *edges_by_kind.entry(name.into()).or_insert(0) += 1;
    }
    Ok(ResultSummary {
        kind: match model.body(body).kind {
            BodyKind::Empty => "empty",
            BodyKind::Solid => "solid",
            BodyKind::Surface => "surface",
            BodyKind::Wire => "wire",
            _ => return Err(Refusal::new("cli.unsupported-body", "unknown body kind")),
        }
        .into(),
        lumps: counts.lumps,
        shells: counts.shells,
        faces: counts.faces,
        edges: counts.edges,
        ring_edges: counts.ring_edges,
        vertices: counts.vertices,
        faces_by_kind,
        edges_by_kind,
    })
}

/// Writes measured numbers as decimals that still enclose them and stay as narrow as was
/// asked. A centre and a tensor are each held to the size of the whole.
struct Decimals<'a> {
    accuracy: &'a catallax_measure::Accuracy,
    /// The widest one that is wider than asked.
    widest: catallax_numbers::Rational,
}

impl<'a> Decimals<'a> {
    fn new(accuracy: &'a catallax_measure::Accuracy) -> Self {
        Self {
            accuracy,
            widest: catallax_numbers::Rational::zero(),
        }
    }

    fn scalar(&mut self, value: &catallax_measure::Enclosure) -> Bound {
        self.bound(value, self.accuracy)
    }

    fn centre(
        &mut self,
        centre: &[catallax_measure::Enclosure; 3],
        volume: &catallax_measure::Enclosure,
    ) -> [Bound; 3] {
        let asked = self.accuracy.of_centre(centre, volume);
        centre.each_ref().map(|value| self.bound(value, &asked))
    }

    fn tensor(&mut self, tensor: &catallax_measure::InertiaTensor) -> [[Bound; 3]; 3] {
        let asked = self.accuracy.of_tensor(tensor);
        tensor
            .each_ref()
            .map(|row| row.each_ref().map(|value| self.bound(value, &asked)))
    }

    fn bound(
        &mut self,
        value: &catallax_measure::Enclosure,
        asked: &catallax_measure::Accuracy,
    ) -> Bound {
        let allowed = asked.allowed_width(value);
        let mut digits = 40;
        loop {
            let lo = value.lo.to_decimal_bounds(digits).0;
            let hi = value.hi.to_decimal_bounds(digits).1;
            let parsed =
                |text: &str| catallax_numbers::Rational::parse(text).expect("decimal bound parses");
            let width = parsed(&hi) - parsed(&lo);
            if width <= allowed {
                return Bound { lo, hi };
            }
            if value.width() >= allowed {
                self.widest = self.widest.clone().max(width);
                return Bound { lo, hi };
            }
            digits = digits.checked_mul(2).expect("decimal precision fits u32");
        }
    }

    fn mark(self, marks: &mut Vec<MarkEntry>) {
        if !self.widest.is_zero()
            && !marks.iter().any(|mark| {
                mark.code == "measure.accuracy-not-reached"
                    && catallax_numbers::Rational::parse(&mark.bound).expect("mark bound parses")
                        >= self.widest
            })
        {
            marks.push(mark_entry(
                &Mark::new(
                    "measure.accuracy-not-reached",
                    BoundKind::Value,
                    self.widest,
                    "decimal property enclosure exceeds the requested accuracy",
                ),
                None,
            ));
        }
    }
}

fn mark_entry(mark: &Mark, step: Option<&str>) -> MarkEntry {
    MarkEntry {
        code: mark.code.into(),
        kind: match mark.kind {
            BoundKind::Distance => "distance",
            BoundKind::Angle => "angle",
            BoundKind::Value => "value",
        }
        .into(),
        bound: mark.bound.to_decimal_bounds(40).1,
        step: step.map(str::to_owned),
        detail: mark.detail.clone(),
    }
}

fn stage_name(stage: catallax_boolean::Stage) -> &'static str {
    match stage {
        catallax_boolean::Stage::Intersect => "intersect",
        catallax_boolean::Stage::Imprint => "imprint",
        catallax_boolean::Stage::Classify => "classify",
        catallax_boolean::Stage::Keep => "keep",
        catallax_boolean::Stage::Sew => "sew",
    }
}

fn milliseconds(duration: Duration) -> u64 {
    duration.as_millis().try_into().unwrap_or(u64::MAX)
}

/// The JSON object printed by `exact-brep about`.
pub fn about() -> String {
    #[derive(serde::Serialize)]
    struct About {
        #[serde(flatten)]
        kernel: KernelInfo,
        question_formats: [&'static str; 2],
        manifest_format: &'static str,
        seamed_manifest_format: &'static str,
        shapes: [&'static str; 5],
        operations: [&'static str; 3],
        properties: [&'static str; 4],
    }
    serde_json::to_string(&About {
        kernel: kernel_info(),
        question_formats: [QUESTION_FORMAT, SEAMED_QUESTION_FORMAT],
        manifest_format: MANIFEST_FORMAT,
        seamed_manifest_format: SEAMED_MANIFEST_FORMAT,
        shapes: ["block", "cylinder", "sphere", "cone", "torus"],
        operations: ["unite", "subtract", "intersect"],
        properties: ["volume", "area", "centroid", "inertia"],
    })
    .expect("about fields serialize as JSON")
}
