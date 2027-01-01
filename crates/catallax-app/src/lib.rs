//! Application entries for named B-rep builds and their display approximations.
//!
//! [`build`] accepts Catallax recipes. [`build_soliddraft`] first converts the
//! application's JSON format. No SolidDraft backend or external checkout is needed.
//! [`build_certified`] adds geometry-bound inward offset prisms, optional display
//! and original-definition properties without changing the exact build entry.
//! Handles belong to the returned model, not to a later rebuild. Store origins and
//! names for persistent references; do not persist numeric handles.

/// Uniform mass and bounded agreement between independent kernel queries.
pub mod assembly;
mod certified;
pub mod curves;
mod edge_proof;
/// Versioned body transfer between independent kernels.
pub mod handover;
/// Revision-bound preview delivery and caller-scheduled proof.
pub mod lifecycle;
pub use edge_proof::{
    EdgeProof, EdgeProofFailure, EdgeProofKey, EdgeProofOutcome, EdgeProofReport, prove_edge_gaps,
};
pub mod loops;
mod outcome;
/// Separate numerical admission and continuation, with finite trims and actual checks.
/// Numerical results never enter the exact evaluation checkpoint. Export is separate.
/// These producers never label their output exact or bounded. The shared generic
/// result constructors still trust callers, who can explicitly mislabel a body
/// or its sampled values. See [`Admission`] for this guarantee's limits.
///
/// ```compile_fail
/// use catallax_app::Admission;
/// use catallax_features::EvaluationCheckpoint;
/// fn promote(body: Admission) -> EvaluationCheckpoint { body.into() }
/// ```
///
/// ```compile_fail
/// use catallax_app::Admission;
/// use catallax_numbers::Decider;
/// fn export(body: Admission) {
///     catallax_step::write_step(&body, &[], &Default::default(),
///         &mut Decider::default(), &mut Vec::new()).unwrap();
/// }
/// ```
pub use catallax_topology::numerical::{
    Admission, NumericalDefinition, NumericalEdge, NumericalFace, NumericalOptions, NumericalTrim,
    NumericalVertex, build as build_numerical,
};
/// Numerical helical sweep builds, display and properties of their retained fits.
pub mod numerical_sweeps;
/// Saved feature-pattern editing with explicit per-instance bindings.
pub mod pattern;
/// Unproved preview meshes and selection names from retained B-rep definitions.
pub mod preview;
/// Exact sections, silhouettes, overlap volume and shared boundary patches.
pub mod queries;
/// Holes, bosses and slots read off the faces of any body.
pub mod recognition;
/// Drawing views from the kernel: contour generators of curved faces and
/// hidden-line views.
pub mod views;
pub use preview::{
    ConstructionDisplay, ConstructionOptions, PreviewApplicationBody, PreviewDisplay,
    ProgressiveOptions, build_preview, construction_preview, preview_body,
};
/// Checked solids from scene meshes and USD `BrepArray` data.
pub mod scene;
pub mod soliddraft;
pub mod step_assembly;
pub use certified::{CertifiedApplicationBody, build_certified, certify_built};
pub use outcome::EvaluatedApplicationOutcome;

use std::{collections::BTreeMap, fmt};

use catallax_features::{
    BuildError, Built, EvaluationCheckpoint, ImportFiles, evaluate, evaluate_incremental,
    evaluate_incremental_with_files,
};
use catallax_mesh::{FaceCache, Mesh, MeshOptions, mesh_body, mesh_body_cached};
use catallax_numbers::{Answer, Decider, Refusal, operation_budget_active, with_operation_budget};
use catallax_recipe::{EdgeName, Origin, Recipe, VertexName};
use catallax_topology::{BodyId, EdgeId, FaceId, Model, VertexId};

/// Default arithmetic allowance for a build with or without display, or a
/// separate display request. A caller-owned allowance takes precedence.
pub const DEFAULT_BUILD_WORK: u64 = 100_000_000;

/// Speed-phase target for a complete build or query. Exceeding it does not refuse work.
pub const TARGET_BUILD_WORK: u64 = 20_000_000;

// The evaluator guards each recipe step and names it. This covers what a build
// does round the steps, such as the display mesh.
fn guarded<T>(run: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    catallax_numbers::guard(run).unwrap_or_else(|refusal| Err(Error::Display(refusal)))
}

fn measured<T>(run: impl FnOnce() -> Result<T, Refusal>) -> Result<T, Refusal> {
    catallax_numbers::guard(run).and_then(|answer| answer)
}

fn bounded_build<T>(run: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    let run = || guarded(run);
    if operation_budget_active() {
        return run();
    }
    let (result, work) = with_operation_budget(DEFAULT_BUILD_WORK, run);
    if work.exhausted {
        Err(Error::ResourceLimit)
    } else {
        result
    }
}

// Rendering producers return their typed refusal when display work runs out,
// preserving an already completed checkpoint. The request cap stays shared.
fn rendering_build<T>(run: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    let run = || guarded(run);
    if operation_budget_active() {
        run()
    } else {
        with_operation_budget(DEFAULT_BUILD_WORK, run).0
    }
}

/// Names of every entity in the result, keyed by that build's picking handles.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Names {
    /// Complete origin sets, including the union on merged faces.
    pub faces: BTreeMap<FaceId, Vec<Origin>>,
    /// An edge can lack a unique origin-pair name. Its handle remains pickable.
    pub edges: BTreeMap<EdgeId, Option<EdgeName>>,
    /// Vertex names include all incident faces' first origins.
    pub vertices: BTreeMap<VertexId, Option<VertexName>>,
}

/// An exact body and its separate, certified display approximation.
#[derive(Clone, Debug)]
pub struct ApplicationBody {
    /// Model, result body, intermediate bodies and immutable recipe definition.
    pub built: Built,
    /// Shared positions, face-labelled triangles and edge polylines. Marks are retained.
    pub display: Answer<Mesh>,
    /// The names behind every result picking handle.
    pub names: Names,
}

/// An application body whose exact evaluation can be consumed by the next edit.
#[derive(Clone, Debug)]
pub struct IncrementalApplicationBody {
    /// Exact evaluation retained for edits. Read its result through [`EvaluationCheckpoint::built`].
    pub checkpoint: EvaluationCheckpoint,
    /// Display approximation of that result.
    pub display: Answer<Mesh>,
    /// Picking names of that result.
    pub names: Names,
    face_cache: FaceCache,
}

impl IncrementalApplicationBody {
    /// Edits the retained recipe, reusing its unchanged steps and certified faces.
    ///
    /// The checkpoint and display must be the unmodified results of the
    /// previous build. Changed display options start a new face cache.
    pub fn edit(
        &self,
        recipe: &Recipe,
        options: &MeshOptions,
        decider: &mut Decider,
    ) -> Result<Self, Error> {
        bounded_build(|| {
            let checkpoint = evaluate_incremental(recipe, Some(self.checkpoint.clone()), decider)
                .map_err(Error::Build)?;
            Self::from_checkpoint(checkpoint, Some(self), options, decider)
        })
    }

    /// Physical face meshes prepared by this request, excluding cache hits.
    pub fn meshed_faces(&self) -> usize {
        self.face_cache.meshed_faces()
    }

    /// Physical face meshes retained from the previous checked result.
    pub fn reused_faces(&self) -> usize {
        self.face_cache.reused_faces()
    }

    fn from_checkpoint(
        checkpoint: EvaluationCheckpoint,
        previous: Option<&Self>,
        options: &MeshOptions,
        decider: &mut Decider,
    ) -> Result<Self, Error> {
        let built = checkpoint.built();
        check_result(built)?;
        let previous = previous.map(|body| {
            (
                &body.checkpoint.built().model,
                &body.display.value,
                &body.face_cache,
            )
        });
        let (display, face_cache) =
            mesh_body_cached(&built.model, built.result, options, previous, decider)
                .map_err(Error::Display)?;
        let names = result_names(&built.model, built.result);
        Ok(Self {
            checkpoint,
            display,
            names,
            face_cache,
        })
    }
}

/// A checked exact result and picking names, without an unrequested display mesh.
#[derive(Clone, Debug)]
pub struct EvaluatedApplicationBody {
    /// Exact evaluation retained for edits, reusable by either incremental application entry.
    pub checkpoint: EvaluationCheckpoint,
    /// Picking names of the exact result, independent of display.
    pub names: Names,
}

impl EvaluatedApplicationBody {
    /// The checkpoint and picking names of an exact body. `None` of any other.
    #[must_use]
    pub fn of(body: &catallax_features::model_body::ModelBody) -> Option<Self> {
        let checkpoint = body.checkpoint()?.clone();
        let names = body_names(body)?;
        Some(Self { checkpoint, names })
    }

    /// Requests the certified mesh of this checkpoint, retaining its marks.
    ///
    /// This does not cache the mesh. Callers retain displays only for bodies they
    /// show. Each request spends the active caller allowance, or receives the
    /// default application guard when no allowance is active. A display refusal
    /// leaves the exact checkpoint and names available.
    pub fn display(
        &self,
        options: &MeshOptions,
        decider: &mut Decider,
    ) -> Result<Answer<Mesh>, Error> {
        bounded_build(|| {
            let built = self.checkpoint.built();
            mesh_body(&built.model, built.result, options, decider).map_err(Error::Display)
        })
    }
}

/// Exact checkpoint and rendering answer under the preset spline display rule.
#[derive(Clone, Debug)]
pub struct RenderingApplicationBody {
    /// Reusable exact evaluation and retained recipe definition.
    pub checkpoint: EvaluationCheckpoint,
    /// Proven, bounded or refused rendering result. Bounded data has no export conversion.
    pub display: catallax_numbers::OperationResult<catallax_mesh::DisplayMesh>,
    /// Picking names from the exact result.
    pub names: Names,
}

impl EvaluatedApplicationBody {
    /// Requests a rendering answer while retaining the exact checkpoint on refusal.
    pub fn display_result(
        &self,
        options: &MeshOptions,
        decider: &mut Decider,
    ) -> Result<catallax_numbers::OperationResult<catallax_mesh::DisplayMesh>, Error> {
        rendering_build(|| rendering_result(self.checkpoint.built(), options, decider))
    }
}

fn rendering_result(
    built: &Built,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<catallax_numbers::OperationResult<catallax_mesh::DisplayMesh>, Error> {
    let revision = serde_json::to_string(built.recipe())
        .map_err(|error| Error::Display(Refusal::new("app.display-revision", error.to_string())))?;
    Ok(catallax_mesh::display_mesh_body(
        &built.model,
        built.result,
        options,
        &revision,
        decider,
    ))
}

/// Resumes the unchanged steps and builds the exact result and rendering within one 100M allowance.
/// Certified callers can continue using [`build_incremental`] unchanged.
pub fn build_incremental_with_display_result(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<RenderingApplicationBody, Error> {
    rendering_build(|| {
        let checkpoint = evaluate_incremental(recipe, prefix, decider).map_err(Error::Build)?;
        let built = checkpoint.built();
        check_result(built)?;
        if catallax_numbers::current_operation_work().exhausted {
            return Err(Error::ResourceLimit);
        }
        let names = result_names(&built.model, built.result);
        let display = rendering_result(built, options, decider)?;
        Ok(RenderingApplicationBody {
            checkpoint,
            display,
            names,
        })
    })
}

impl ApplicationBody {
    /// Requests proven mass properties, including centroidal unit-density inertia.
    /// A refusal leaves the exact body, picking names and display untouched.
    pub fn mass_properties(
        &self,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<catallax_measure::MassProperties> {
        measured(|| {
            catallax_measure::mass_properties(
                &self.built.model,
                self.built.result,
                accuracy,
                decider,
            )
        })
    }

    /// Requests the mass properties one after another, the volume first, each
    /// with at most `each` units of work. One that runs out refuses alone and
    /// leaves the others proven, where [`Self::mass_properties`] refuses all.
    pub fn properties_in_turn(
        &self,
        accuracy: &catallax_measure::Accuracy,
        each: u64,
        decider: &mut Decider,
    ) -> Result<catallax_measure::PropertiesInTurn, catallax_numbers::Refusal> {
        measured(|| {
            catallax_measure::properties_in_turn(
                &self.built.model,
                self.built.result,
                accuracy,
                each,
                decider,
            )
        })
    }

    /// Requests only centroidal unit-density inertia.
    pub fn inertia(
        &self,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<Option<catallax_measure::InertiaTensor>> {
        measured(|| {
            catallax_measure::inertia(&self.built.model, self.built.result, accuracy, decider)
        })
    }

    /// Requests the exact body's enclosing axis-aligned box, without display padding.
    pub fn bounding_box(
        &self,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<Option<catallax_measure::BoundingBox>> {
        measured(|| {
            catallax_measure::bounding_box(&self.built.model, self.built.result, accuracy, decider)
        })
    }

    /// Requests an area-weighted centroid of one exact face.
    pub fn face_centroid(
        &self,
        face: FaceId,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<[catallax_measure::Enclosure; 3]> {
        measured(|| catallax_measure::face_centroid(&self.built.model, face, accuracy, decider))
    }

    /// Requests a proven enclosing box of one exact face.
    pub fn face_bounding_box(
        &self,
        face: FaceId,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<catallax_measure::BoundingBox> {
        measured(|| catallax_measure::face_bounding_box(&self.built.model, face, accuracy, decider))
    }

    /// Requests the arc length of an exact trimmed edge.
    pub fn edge_length(
        &self,
        edge: EdgeId,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<catallax_measure::Enclosure> {
        measured(|| catallax_measure::edge_length(&self.built.model, edge, accuracy, decider))
    }

    /// Requests the half-arc-length point, not the mean of the edge's endpoints.
    pub fn edge_midpoint(
        &self,
        edge: EdgeId,
        accuracy: &catallax_measure::Accuracy,
        decider: &mut Decider,
    ) -> catallax_numbers::Answered<[catallax_measure::Enclosure; 3]> {
        measured(|| catallax_measure::edge_midpoint(&self.built.model, edge, accuracy, decider))
    }
}

/// Failure stage. No variant returns a partial body or substitutes approximate geometry.
#[derive(Clone, Debug)]
#[non_exhaustive]
pub enum Error {
    /// The application input could not be converted.
    Conversion(soliddraft::ConversionError),
    /// Structural recipe error or step-local geometric refusal, unchanged from features.
    Build(BuildError),
    /// The exact body failed the topology check.
    InvalidBody(Vec<catallax_topology::TopologyFault>),
    /// Display failed, with its original stable refusal code.
    Display(Refusal),
    /// Writing a body's file failed, with its original stable refusal code.
    Export(Refusal),
    /// Definition-native early display could not construct a complete preview.
    ConstructionPreview(Refusal),
    /// The default application work allowance expired; no new result is published.
    ResourceLimit,
    /// A preview/proof allocation could not be reserved from the caller.
    Allocation(Refusal),
}

impl Error {
    /// Stable code for UI error classification, without parsing human explanations.
    pub fn code(&self) -> &'static str {
        match self {
            Self::Conversion(error) => error.code(),
            Self::Build(error) => error.code(),
            Self::Display(refusal)
            | Self::Export(refusal)
            | Self::ConstructionPreview(refusal)
            | Self::Allocation(refusal) => refusal.code,
            Self::InvalidBody(_) => "application.invalid-body",
            Self::ResourceLimit => "application.work-limit",
        }
    }

    /// For a `fillet.radius-too-large` refusal, the radius in millimetres
    /// below which the edge may take a fillet, when the build proved one. See
    /// [`catallax_features::fillet::radius_limit`]. `None` otherwise.
    pub fn fillet_radius_limit(&self) -> Option<catallax_numbers::Rational> {
        match self {
            Self::Build(BuildError::Geometry { refusal, .. }) => {
                catallax_features::fillet::radius_limit(refusal)
            }
            _ => None,
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Conversion(e) => e.fmt(f),
            Self::Build(e) => e.fmt(f),
            Self::InvalidBody(faults) => write!(f, "invalid body: {faults:?}"),
            Self::Display(e) | Self::Export(e) => write!(f, "{}", e.detail),
            Self::ConstructionPreview(e) => write!(f, "{}", e.detail),
            Self::Allocation(e) => write!(f, "{}", e.detail),
            Self::ResourceLimit => write!(f, "aggregate build work exhausted"),
        }
    }
}
impl std::error::Error for Error {}

/// Builds and checks the exact body before deriving display triangles and names.
/// Display controls never change the recipe, topology or origin sets.
pub fn build(
    recipe: &Recipe,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<ApplicationBody, Error> {
    bounded_build(|| build_inner(recipe, options, decider))
}

fn build_inner(
    recipe: &Recipe,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<ApplicationBody, Error> {
    let built = evaluate(recipe, decider).map_err(Error::Build)?;
    let (display, names) = display_and_names(&built, options, decider)?;
    Ok(ApplicationBody {
        built,
        display,
        names,
    })
}

/// Resumes from the steps before the first change, then checks and meshes
/// only the requested result. See [`evaluate_incremental`].
pub fn build_incremental(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<IncrementalApplicationBody, Error> {
    bounded_build(|| {
        let checkpoint = evaluate_incremental(recipe, prefix, decider).map_err(Error::Build)?;
        IncrementalApplicationBody::from_checkpoint(checkpoint, None, options, decider)
    })
}

/// Reuses the unchanged steps, then builds the exact result, display and names.
///
/// Sources are keyed by the SHA-256 in each import step. Every source must be
/// supplied even for a reused prefix; missing or changed bytes are recipe errors.
pub fn build_incremental_with_files(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    files: &ImportFiles<'_>,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<IncrementalApplicationBody, Error> {
    bounded_build(|| {
        let checkpoint = evaluate_incremental_with_files(recipe, prefix, files, decider)
            .map_err(Error::Build)?;
        IncrementalApplicationBody::from_checkpoint(checkpoint, None, options, decider)
    })
}

/// Resumes from the steps before the first change and checks the exact result without meshing it.
///
/// Names and continuation semantics match [`build_incremental`]. Request display
/// separately through [`EvaluatedApplicationBody::display`] only when needed.
/// Build and display each honor the active caller allowance, or the default
/// application guard when called without one. A fillet only the rolling-ball
/// construction builds is refused here; ask
/// [`build_incremental_with_files_without_display`] for it.
pub fn build_incremental_without_display(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    decider: &mut Decider,
) -> Result<EvaluatedApplicationBody, Error> {
    bounded_build(|| {
        let checkpoint = evaluate_incremental(recipe, prefix, decider).map_err(Error::Build)?;
        let built = checkpoint.built();
        check_result(built)?;
        let names = result_names(&built.model, built.result);
        Ok(EvaluatedApplicationBody { checkpoint, names })
    })
}

/// The ordinary no-display build, with immutable STEP, IGES and mesh sources.
///
/// See [`catallax_features::evaluate_incremental_outcome`] for when the build
/// continues on numerical geometry. Numerical results carry their own
/// tolerance, origins and history.
/// The unchanged exact steps are reused, but their source bytes are still verified.
/// Build and separately requested display honor the active caller allowance.
pub fn build_incremental_with_files_without_display(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    files: &ImportFiles<'_>,
    decider: &mut Decider,
) -> Result<EvaluatedApplicationOutcome, Error> {
    build_with_opened_without_display(
        recipe,
        prefix,
        files,
        &catallax_features::OpenedFiles::new(),
        decider,
    )
}

/// [`build_incremental_with_files_without_display`] with STEP files the caller
/// has already opened, by their SHA-256.
///
/// Every step of a recipe can then go on from an imported part that is not
/// exact, and no rebuild opens the file again. See
/// [`catallax_features::evaluate_outcome_with_opened`].
pub fn build_with_opened_without_display(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    files: &ImportFiles<'_>,
    opened: &catallax_features::OpenedFiles,
    decider: &mut Decider,
) -> Result<EvaluatedApplicationOutcome, Error> {
    bounded_build(|| {
        match catallax_features::evaluate_outcome_with_opened(
            recipe, prefix, files, opened, decider,
        )
        .map_err(Error::Build)?
        {
            catallax_features::EvaluationOutcome::Model(body) => {
                if let Some(checkpoint) = body.checkpoint() {
                    check_result(checkpoint.built())?;
                }
                Ok(EvaluatedApplicationOutcome::Model(body))
            }
        }
    })
}

/// The picking names of a body: the origins of its faces, and the names of its edges and
/// vertices. `None` where a file holds the body, which names its own.
#[must_use]
pub fn body_names(body: &catallax_features::model_body::ModelBody) -> Option<Names> {
    Some(result_names(body.model()?, body.body()?))
}

/// The STEP file of a body, by one call whatever made it: the file a step wrote, the exact
/// file of an exact body, and otherwise the body written within its tolerance.
pub fn body_step(
    body: &catallax_features::model_body::ModelBody,
    dec: &mut Decider,
) -> Result<Vec<u8>, Error> {
    if let Some(bytes) = body.step_bytes() {
        return Ok(bytes.to_vec());
    }
    bounded_build(|| {
        let exact = body.checkpoint().map(EvaluationCheckpoint::built);
        let Some(built) = exact else {
            return body
                .publish(dec)
                .map(|file| file.bytes)
                .map_err(Error::Export);
        };
        let mut out = Vec::new();
        catallax_step::write_step(
            &built.model,
            &[built.result],
            &Default::default(),
            dec,
            &mut out,
        )
        .map_err(Error::Export)?;
        Ok(out)
    })
}

fn check_result(built: &Built) -> Result<(), Error> {
    let faults = built.model.check(built.result);
    if faults.is_empty() {
        Ok(())
    } else {
        Err(Error::InvalidBody(faults))
    }
}

fn display_and_names(
    built: &Built,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<(Answer<Mesh>, Names), Error> {
    check_result(built)?;
    let display =
        mesh_body(&built.model, built.result, options, decider).map_err(Error::Display)?;
    let names = result_names(&built.model, built.result);
    Ok((display, names))
}

fn result_names(model: &Model, body: BodyId) -> Names {
    Names {
        faces: model
            .faces_of_body(body)
            .into_iter()
            .map(|face| (face, model.face_origins(face).to_vec()))
            .collect(),
        edges: model
            .edges_of_body(body)
            .into_iter()
            .map(|edge| (edge, model.edge_name(body, edge)))
            .collect(),
        vertices: model
            .vertices_of_body(body)
            .into_iter()
            .map(|vertex| (vertex, model.vertex_name(body, vertex)))
            .collect(),
    }
}

/// A SolidDraft build, with the conversion's original-tag to step-id table.
#[derive(Clone, Debug)]
pub struct SolidDraftBody {
    /// The body, mesh and names.
    pub body: ApplicationBody,
    /// Original tags, including those whose spelling needed normalisation.
    pub steps: BTreeMap<String, catallax_recipe::StepId>,
}

/// Converts `soliddraft-recipe/1` JSON and builds it through [`build`].
pub fn build_soliddraft(
    json: &str,
    options: &MeshOptions,
    decider: &mut Decider,
) -> Result<SolidDraftBody, Error> {
    let converted = soliddraft::convert(json).map_err(Error::Conversion)?;
    let body = build(&converted.recipe, options, decider)?;
    Ok(SolidDraftBody {
        body,
        steps: converted.steps,
    })
}

#[cfg(test)]
mod allowance_tests {
    use super::*;
    use crate::lifecycle::{WorkAllocation, WorkReport};
    use catallax_numbers::{OperationWork, current_operation_work};

    fn build_with_work(units: u64) -> Result<WorkReport, Error> {
        bounded_build(|| {
            let mut decider = Decider::default();
            // Charge deterministic predicate work without a slow fixture.
            let _ = decider.charge_work(units);
            let recipe =
                Recipe::parse(include_str!("../tests/fixtures/rounded-base-flange.json")).unwrap();
            build_incremental_without_display(&recipe, None, &mut decider)?;
            Ok(WorkReport {
                allocation: WorkAllocation::application(0).unwrap(),
                preview: OperationWork {
                    used: 0,
                    exhausted: false,
                    refunded: 0,
                    uncharged: 0,
                },
                proof: Some(current_operation_work()),
            })
        })
    }

    #[test]
    fn build_above_default_allowance_still_refuses() {
        assert!(matches!(
            build_with_work(DEFAULT_BUILD_WORK + 1),
            Err(Error::ResourceLimit)
        ));
    }

    #[test]
    fn target_is_strict_and_sums_actual_stage_work() {
        let mut report = WorkReport {
            allocation: WorkAllocation::application(10_000_000).unwrap(),
            preview: OperationWork {
                used: 10_000_000,
                exhausted: false,
                refunded: 0,
                uncharged: 0,
            },
            proof: None,
        };
        assert!(!report.over_target());
        report.proof = Some(OperationWork {
            used: 10_000_000,
            exhausted: false,
            refunded: 0,
            uncharged: 0,
        });
        assert!(!report.over_target());
        report.proof.as_mut().unwrap().used += 1;
        assert!(report.over_target());
    }
}
