//! Per-body outcomes. Solid refusal retains readable source surfaces and trims.
//! A retained surface representation supplies no exact-model or solid authority.

use catallax_numbers::{
    Decider, Refusal, cap_attempt, capped_attempt, current_operation_work, operation_budget_active,
    optional_work_leaving, with_operation_budget,
};
use catallax_recipe::{Pose, StepId};
use catallax_topology::{BodyId, BodyKind, Model, numerical as n};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;

use super::{Error, ToleranceOptions, TolerantBody, TolerantFile, admission, healing};
use crate::build::BuildRefusal;
use crate::{
    ImportRefusal,
    geometry_source::ParsedStep,
    numerical::{self, OffsetFits, SplineFamily, StepImport},
};

mod repair;
mod selected_step;
pub use repair::{PatchSide, SourceRepair};
pub use selected_step::{SelectedStepBody, SelectedStepFile};

/// Material/topology result, independent of exact versus numerical evidence.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Tier {
    /// A solid admitted without a recorded source interpretation/repair.
    ValidSolid,
    /// An admitted solid with a recorded derivative or numerical interpretation.
    RepairedSolid,
    /// Closed native topology with sampled fits and measured local tolerances.
    /// This is not a certified construction or an exact-model conversion.
    TolerantSolid,
    /// Retained surfaces; closed material is not asserted.
    SurfaceBody,
}

#[derive(Debug)]
enum Storage {
    Source,
    File(usize),
    Certified {
        model: Box<Model>,
        body: BodyId,
        surfaces: Vec<(String, BodyId)>,
    },
    Numerical(Box<StepImport>),
    /// Extended admission replaced this native geometry. Its slot determines
    /// which STEP instance numbers belong to subsequent, unchanged prototypes.
    PromotedNative(Box<StepImport>, usize),
    Tolerant(usize),
}

/// One source body; all identities remain scoped to the file's immutable hash.
#[derive(Debug)]
pub struct BodyOutcome {
    tier: Tier,
    approximate: bool,
    storage: Storage,
    healed: Option<Box<healing::HealedFile>>,
    refusal: Option<Error>,
    checked_refusal: Option<Error>,
    healing_failure: Option<Box<healing::HealingFailure>>,
    upgrade_refusal: Option<Error>,
    first_blocker: Option<admission::NativeStage>,
    source_repairs: Vec<SourceRepair>,
    repaired_faces: Option<Arc<[crate::Face]>>,
    /// The body in the one solid model, once somebody has asked for it.
    solid: std::sync::OnceLock<super::Filled>,
}
impl BodyOutcome {
    fn retained() -> Self {
        Self {
            tier: Tier::SurfaceBody,
            approximate: true,
            storage: Storage::Source,
            healed: None,
            refusal: None,
            checked_refusal: None,
            healing_failure: None,
            upgrade_refusal: None,
            first_blocker: None,
            source_repairs: Vec::new(),
            repaired_faces: None,
            solid: std::sync::OnceLock::new(),
        }
    }
    fn publish_source_repairs(&mut self, original: &ImportRefusal, repairs: Vec<SourceRepair>) {
        self.checked_refusal
            .get_or_insert_with(|| original.clone().into());
        self.refusal = None;
        self.upgrade_refusal = None;
        self.first_blocker = None;
        self.source_repairs = repairs;
    }
    /// Actual outcome, never inferred from declared source closure.
    pub fn tier(&self) -> Tier {
        self.tier
    }
    /// Whether admission is approximate or the result covers only part of the source body.
    pub fn approximate(&self) -> bool {
        self.approximate
    }
    /// Actual remaining construction/admission refusal.
    pub fn refusal(&self) -> Option<&Error> {
        self.refusal.as_ref()
    }
    /// Earlier checked-tier refusal retained after successful fallback or repair.
    pub fn checked_refusal(&self) -> Option<&Error> {
        self.checked_refusal.as_ref()
    }
    /// Successful candidate checks and complete repair history, when attempted.
    pub fn healing(&self) -> Option<&healing::HealedFile> {
        self.healed.as_deref()
    }
    /// Typed failure and stage work; original source remains available.
    pub fn healing_failure(&self) -> Option<&healing::HealingFailure> {
        self.healing_failure.as_deref()
    }
    /// Failure of an optional proof or the work needed to try a source repair.
    pub fn upgrade_refusal(&self) -> Option<&Error> {
        self.upgrade_refusal.as_ref()
    }
    /// First unresolved native repair or check that blocked this body.
    pub fn first_blocker(&self) -> Option<admission::NativeStage> {
        self.first_blocker
    }
    /// Exact changes to the source definition the checked body was built
    /// from, after the definition as written refused: joined touching
    /// loops, a continued spline patch, or faces left out of a surface body.
    pub fn source_repairs(&self) -> &[SourceRepair] {
        &self.source_repairs
    }
    /// Named surface bodies separated from this solid. Their IDs refer to
    /// the same model as the primary certified body, not new source slots.
    pub fn separated_surfaces(&self) -> &[(String, BodyId)] {
        match &self.storage {
            Storage::Certified { surfaces, .. } => surfaces,
            _ => &[],
        }
    }
    pub(crate) fn repaired_faces(&self) -> Option<&Arc<[crate::Face]>> {
        self.repaired_faces.as_ref()
    }
}

/// Evidence-specific access. Retained surfaces do not expose a kernel model.
pub enum BodyView<'a> {
    /// Checked construction; source repair quality is in the BodyOutcome.
    Certified {
        /// Existing checked model; source repair quality remains separate.
        model: &'a Model,
        /// This source body's handle in that model.
        body: BodyId,
    },
    /// Separately checked approximate B-rep with its recorded evidence.
    Numerical(&'a n::NumericalBody),
    /// Native B-rep. Its file owns the source carriers, trims and fit evidence.
    Tolerant {
        /// Whole source document, including original occurrence placement.
        import: &'a admission::TolerantImport,
        /// Source body's index in that document.
        body: usize,
    },
    /// Readable finite source declarations with unresolved boundary checks.
    Surfaces {
        /// Original supported surfaces, trims and shared source identities.
        source: &'a TolerantBody,
        /// Published repair candidate, still without solid admission.
        candidate: Option<&'a TolerantBody>,
    },
}

/// All readable bodies, including siblings of a solid which could not close.
#[derive(Debug)]
pub struct OpenedStep {
    source: Arc<TolerantFile>,
    source_graph: Option<Arc<crate::geometry_source::ParsedStep>>,
    bodies: Vec<BodyOutcome>,
    admission: Option<StepImport>,
    native_admission: Option<Arc<admission::TolerantImport>>,
    first_refusal: Option<Error>,
    read_work_used: u64,
    file_admission_work_used: u64,
    native_admission_work_used: u64,
    checked_upgrade_work_used: u64,
}
impl OpenedStep {
    /// A file that only the native admission has read. No body of it has an
    /// exact or a numerical model.
    pub(super) fn of_native(native: admission::TolerantImport) -> Self {
        let (parsed, source) = native.shared();
        let mut bodies: Vec<_> = source
            .bodies
            .iter()
            .map(|_| BodyOutcome::retained())
            .collect();
        for (index, body) in native.bodies().iter().enumerate() {
            let outcome = &mut bodies[body.source_index()];
            outcome.storage = Storage::Tolerant(index);
            outcome.tier = Tier::TolerantSolid;
        }
        Self {
            source,
            source_graph: Some(parsed),
            bodies,
            admission: None,
            native_admission: Some(Arc::new(native)),
            first_refusal: None,
            read_work_used: 0,
            file_admission_work_used: 0,
            native_admission_work_used: 0,
            checked_upgrade_work_used: 0,
        }
    }
    /// Immutable original body definitions, before any repair.
    pub fn source(&self) -> &TolerantFile {
        &self.source
    }
    /// Original geometry, units and occurrence graph. Default opening retains
    /// this even when native fitting fails; checked-only opening may omit it.
    pub fn parsed_source(&self) -> Option<&crate::geometry_source::ParsedStep> {
        self.source_graph.as_deref()
    }
    /// Source solids followed by surface models, in original reader order.
    pub fn bodies(&self) -> &[BodyOutcome] {
        &self.bodies
    }
    /// The whole-file fast path's actual first refusal, if it did not complete.
    pub fn first_refusal(&self) -> Option<&Error> {
        self.first_refusal.as_ref()
    }
    /// Work for complete source reading/retention.
    pub fn read_work_used(&self) -> u64 {
        self.read_work_used
    }
    /// Work spent on the unchanged whole-file admission path.
    pub fn file_admission_work_used(&self) -> u64 {
        self.file_admission_work_used
    }
    /// Work for body-local native construction, boundary repair and fit checks.
    pub fn native_admission_work_used(&self) -> u64 {
        self.native_admission_work_used
    }
    /// Default opening's body-local checked admission, upgrades and source repairs.
    pub fn checked_upgrade_work_used(&self) -> u64 {
        self.checked_upgrade_work_used
    }
    /// Native evidence for every attempted body, including body-local refusals.
    pub fn tolerant_admission(&self) -> Option<&admission::TolerantImport> {
        self.native_admission.as_deref()
    }
    /// Existing source interpretation/repair evidence for an admitted body.
    pub fn admission(&self, index: usize) -> Option<&StepImport> {
        match &self.bodies.get(index)?.storage {
            Storage::File(_) => self.admission.as_ref(),
            Storage::Numerical(admitted) | Storage::PromotedNative(admitted, _) => Some(admitted),
            _ => None,
        }
    }
    pub(crate) fn repaired_faces(&self, index: usize) -> Option<&Arc<[crate::Face]>> {
        let outcome = self.bodies.get(index)?;
        if let Storage::File(body) = &outcome.storage
            && let Some(StepImport::Certified(shared)) = &self.admission
        {
            return shared.incidence_faces.get(body);
        }
        outcome.repaired_faces()
    }
    /// Save immutable source identity and the existing versioned controls.
    /// Reopen reruns admission/healing; no healed-body codec is introduced.
    pub fn saved_controls(&self) -> super::ToleranceRecord {
        super::ToleranceRecord {
            pose: self.parsed_source().and_then(ParsedStep::pose).cloned(),
            ..self.source.record()
        }
    }
    /// One body as the one solid model holds it, by the file's own geometry. It is
    /// made once and kept.
    pub(crate) fn solid(&self, index: usize, dec: &mut Decider) -> Result<&super::Filled, Error> {
        let outcome = &self.bodies[index];
        if let Some(solid) = outcome.solid.get() {
            return Ok(solid);
        }
        let made = match (&outcome.storage, &self.native_admission) {
            (Storage::Tolerant(body), Some(import)) => import.filled(*body, dec)?,
            _ => self.filled_from_source(index, dec)?,
        };
        Ok(outcome.solid.get_or_init(|| made))
    }

    /// A body as its file declares it, before any repair.
    fn filled_from_source(&self, index: usize, dec: &mut Decider) -> Result<super::Filled, Error> {
        let parsed = self
            .parsed_source()
            .ok_or_else(|| Refusal::new("tolerant.open", "the file's own geometry was not kept"))?;
        let (_, _, contexts) = parsed.native_inventory(dec)?;
        let angles = admission::source_angles(&contexts)?;
        let body = self.source.bodies()[index].materialize(dec)?;
        let asked = super::filled::Asked {
            copies: false,
            stated: None,
        };
        super::filled::fill(
            parsed,
            self.source.mm_per_unit(),
            &angles,
            &body,
            asked,
            dec,
        )
    }

    /// Access one body's actual representation without an implicit promotion.
    pub fn body(&self, index: usize) -> Option<BodyView<'_>> {
        let outcome = self.bodies.get(index)?;
        Some(match &outcome.storage {
            Storage::File(body) => admission_view(self.admission.as_ref()?, *body),
            Storage::Certified { model, body, .. } => BodyView::Certified { model, body: *body },
            Storage::Numerical(admitted) | Storage::PromotedNative(admitted, _) => {
                admission_view(admitted, 0)
            }
            Storage::Tolerant(body) => BodyView::Tolerant {
                import: self.native_admission.as_deref()?,
                body: *body,
            },
            Storage::Source => BodyView::Surfaces {
                source: &self.source.bodies[index],
                candidate: outcome.healed.as_ref().map(|h| &h.bodies()[0]),
            },
        })
    }
}

fn admission_view(admission: &StepImport, index: usize) -> BodyView<'_> {
    match admission {
        StepImport::Certified(a) => BodyView::Certified {
            model: a.model(),
            body: a.bodies()[index],
        },
        StepImport::Numerical(a) => BodyView::Numerical(&a.bodies()[index].1),
    }
}

/// The tier of a body numerical admission took: a surface model's sheet
/// keeps the surface tier, and a solid is a repaired one.
fn numerical_tier(admitted: &StepImport) -> Tier {
    match admitted {
        StepImport::Numerical(a)
            if a.bodies()
                .iter()
                .all(|(_, body)| body.kind() == BodyKind::Surface) =>
        {
            Tier::SurfaceBody
        }
        _ => Tier::RepairedSolid,
    }
}

fn classify(admission: &StepImport, index: usize) -> (Tier, bool) {
    match admission {
        StepImport::Certified(a) => {
            let body = a.model().body(a.bodies()[index]);
            let repaired = !body.marks.is_empty();
            (
                if body.kind == BodyKind::Surface {
                    Tier::SurfaceBody
                } else if repaired {
                    Tier::RepairedSolid
                } else {
                    Tier::ValidSolid
                },
                repaired,
            )
        }
        // Finite numerical source interpretation is explicitly recorded by
        // NumericalImport even when retained 3D geometry has not moved.
        StepImport::Numerical(a) => (
            if a.bodies()[index].1.kind() == BodyKind::Surface {
                Tier::SurfaceBody
            } else {
                Tier::RepairedSolid
            },
            true,
        ),
    }
}

fn control_refusal(error: &Error) -> bool {
    current_operation_work().exhausted
        || matches!(error, Error::Numerical(r) if r.code == "numbers.deadline")
}

/// Whether an edge's hard work cap refused this body (Checkpoint 2
/// decisions, section 4.2 step 8: "A hard per-edge work cap refuses by
/// name").
fn edge_work_cap(error: &Error) -> bool {
    matches!(error, Error::Numerical(refusal) if refusal.code == n::gap::WORK_CAP)
}

/// Whether no checked admission took the body. A sheet that numerical
/// admission took is settled.
fn unsettled(body: &BodyOutcome) -> bool {
    body.tier == Tier::SurfaceBody && !matches!(body.storage, Storage::Numerical(_))
}

fn retain_surface(outcome: &mut BodyOutcome, error: Error) {
    outcome.storage = Storage::Source;
    outcome.tier = Tier::SurfaceBody;
    outcome.approximate = true;
    outcome.refusal = Some(error);
}

// A private strict candidate must finish before the caller's deadline on both
// success and refusal. Expiry cannot publish it or start optional healing.
fn strict_retry(
    outcome: &mut BodyOutcome,
    definition: &crate::StepFile,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<BuildRefusal>, catallax_numbers::Refusal> {
    strict_retry_in(&mut Model::new(), outcome, definition, step, dec, &[])
}

/// Work one body may spend on being rebuilt before its opening goes on to the
/// checked and native admissions.
const REBUILD_WORK: u64 = 200_000_000;

/// [`strict_retry`] with rounded vertices and edges rebuilt on their exact
/// carriers (`build::derived`), for a body whose strict build refused. Only
/// a single solid with something to rebuild is built again, so a body with
/// nothing rounded on a curved face pays only for finding that out.
fn rebuilt_retry(
    outcome: &mut BodyOutcome,
    definition: &crate::StepFile,
    step: &StepId,
    dec: &mut Decider,
) -> Result<bool, catallax_numbers::Refusal> {
    let ([solid], []) = (
        definition.solids.as_slice(),
        definition.surface_models.as_slice(),
    ) else {
        return Ok(false);
    };
    if crate::build::derived::active() {
        return Ok(false);
    }
    let _rebuild = crate::build::derived::scope();
    let mut definition = std::borrow::Cow::Borrowed(definition);
    if solid
        .faces
        .iter()
        .any(|face| matches!(face.surface, crate::Surface::Retained(_)) || retained_edges(face))
    {
        let Some(read) = read_for_build(solid, dec) else {
            return Ok(false);
        };
        definition.to_mut().solids[0] = read;
    } else if crate::build::derived::for_faces(&solid.faces, dec.deadline()).is_none() {
        return Ok(false);
    }
    Ok(strict_retry(outcome, &definition, step, dec)?.is_none())
}

fn retained_edges(face: &crate::Face) -> bool {
    face.loops
        .iter()
        .flat_map(|bound| &bound.edges)
        .any(|edge| matches!(edge.curve, crate::Curve::Retained(_)))
}

/// A solid with each carrier the checked admissions keep as its source read the
/// way an exact build takes it, such as a hyperbola or a ring that touches
/// itself. `None` when one has no such reading.
fn read_for_build(solid: &crate::Solid, dec: &Decider) -> Option<crate::Solid> {
    let mut read = solid.clone();
    for face in &mut read.faces {
        for edge in face.loops.iter_mut().flat_map(|bound| &mut bound.edges) {
            if let crate::Curve::Retained(source) = &edge.curve {
                edge.curve = source.built_curve(dec).ok()?;
            }
        }
        if let crate::Surface::Retained(source) = &face.surface {
            let (surface, opposite) = source.built_surface(&face.loops, dec).ok()?;
            face.surface = surface;
            face.same_sense = face.same_sense != opposite;
        }
    }
    Some(read)
}

fn strict_retry_in(
    model: &mut Model,
    outcome: &mut BodyOutcome,
    definition: &crate::StepFile,
    step: &StepId,
    dec: &mut Decider,
    joined_faces: &[&str],
) -> Result<Option<BuildRefusal>, catallax_numbers::Refusal> {
    let built = crate::build::build_file_with_joined_loops(
        model,
        definition,
        Some(step),
        dec.deadline(),
        joined_faces,
    );
    dec.check_deadline()?;
    match built {
        Ok(mut bodies) if bodies.len() == 1 && !current_operation_work().exhausted => {
            let built = bodies.pop().expect("one checked body");
            let body = built.body;
            outcome.approximate = !model.body(body).marks.is_empty();
            outcome.tier = if model.body(body).kind == BodyKind::Surface {
                Tier::SurfaceBody
            } else if outcome.approximate {
                Tier::RepairedSolid
            } else {
                Tier::ValidSolid
            };
            outcome.repaired_faces = built.incidence_faces.map(Arc::from);
            outcome.storage = Storage::Certified {
                model: Box::new(std::mem::take(model)),
                body,
                surfaces: Vec::new(),
            };
            Ok(None)
        }
        Ok(_) => Ok(Some(ImportRefusal::ResourceLimit.into())),
        Err(error) => Ok(Some(error)),
    }
}

/// Default opening policy: preserve the existing main admission first, then
/// build and heal only its refused or incomplete bodies from the shared source.
/// A failed candidate cannot discard already usable siblings.
///
/// Exhausted optional work retains the prepaid source representation.
/// No implicit work cap is installed for native admission.
pub fn open_step(
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    let pose = Pose::identity();
    open_step_placed(bytes, expected_sha256, step, options, &pose, dec)
}

/// [`open_step`] with the file moved by `pose`, in millimetres, before any
/// body is read. Every view, measurement, edit and export of the result then
/// has the placed body. The identity gives exactly what [`open_step`] gives.
pub fn open_step_placed(
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
    options: ToleranceOptions,
    pose: &Pose,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    guarded(|| {
        let _verdicts = crate::intersect::verdict_scope();
        let before = current_operation_work().used;
        let (parsed, source, angles) =
            admission::prepare_placed(bytes, expected_sha256, options, pose, dec)?;
        let read_work_used = current_operation_work().used.saturating_sub(before);
        open_prepared(step, parsed, source, angles, read_work_used, dec)
    })
}

/// A file that fails an internal check is refused, and the caller keeps running.
fn guarded<T>(run: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    catallax_numbers::guard(run).unwrap_or_else(|fault| Err(fault.into()))
}

fn open_prepared(
    step: &StepId,
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: crate::geometry_source::AngleUnit,
    read_work_used: u64,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    dec.charge_work(source.bodies.len() as u64 + 1)?;
    let mut result = OpenedStep {
        bodies: source
            .bodies
            .iter()
            .map(|_| BodyOutcome::retained())
            .collect(),
        source,
        source_graph: Some(Arc::clone(&parsed)),
        admission: None,
        native_admission: None,
        first_refusal: None,
        read_work_used,
        file_admission_work_used: 0,
        native_admission_work_used: 0,
        checked_upgrade_work_used: 0,
    };
    let recorded = parsed
        .recorded_tolerance(&result.source.mm_per_unit)
        .map(|record| record.tolerance_mm);
    // Every body gets its tolerant solid first. That costs a little for each
    // edge, whatever the shape, where the proofs after it can cost anything.
    let before = current_operation_work().used;
    let mut native = admission::admit(
        Arc::clone(&parsed),
        Arc::clone(&result.source),
        angles,
        admission::AdmissionPolicy::Opening(&vec![true; result.bodies.len()]),
        recorded.as_ref(),
        dec,
    )?;
    dec.check_deadline_if_set()?;
    // The body in the one model is what every later step reads, so it is part of
    // opening the file and no proof can use up its share.
    for (place, body) in native.bodies().iter().enumerate() {
        match native.filled(place, dec) {
            Ok(solid) => {
                let _ = result.bodies[body.source_index()].solid.set(solid);
            }
            // Whoever asks for the body gets the reason.
            Err(_) => dec.check_deadline_if_set()?,
        }
    }
    result.native_admission_work_used = current_operation_work().used.saturating_sub(before);
    // The proofs may spend what is left, but a file whose solid cannot be read
    // any more is of no use. Reading it goes over the same faces and edges once
    // more and works out less: on 628 public and saved files it took at most
    // 0.84 of what building the solid had.
    let reading = result.native_admission_work_used;
    let before = current_operation_work().used;
    let mut spline = PendingSplines::default();
    let checked = || {
        checked_admit(
            &parsed,
            step,
            &mut result,
            healing::IncidenceBounds::CapCertified,
            &mut spline,
            dec,
        )
    };
    let repairs = if operation_budget_active() {
        optional_work_leaving(reading, checked).0
    } else {
        let reservation = catallax_numbers::OperationAllowance::reserve(n::DEFAULT_WORK)?;
        reservation.run(checked).0
    };
    result.checked_upgrade_work_used = current_operation_work().used.saturating_sub(before);
    let open: Vec<bool> = result.bodies.iter().map(unsettled).collect();
    if open.iter().all(|open| !open) {
        return Ok(result);
    }
    native.keep(&open);
    let native = Arc::new(native);
    for (source_index, failure) in native.body_failures() {
        result.bodies[source_index].refusal = Some(failure.error.clone());
        result.bodies[source_index].first_blocker = Some(failure.stage);
        if result.first_refusal.is_none() {
            result.first_refusal = Some(failure.error.clone());
        }
    }
    for (index, body) in native.bodies().iter().enumerate() {
        let outcome = &mut result.bodies[body.source_index()];
        outcome.checked_refusal = outcome.refusal.take();
        outcome.storage = Storage::Tolerant(index);
        outcome.tier = Tier::TolerantSolid;
        outcome.approximate = true;
    }
    result.native_admission = Some(native);
    if !current_operation_work().exhausted {
        let before = current_operation_work().used;
        let upgrade = || {
            let mut native_spline = upgrade_native(&mut result, step, &mut spline, dec);
            repair_refused(&parsed, &mut result, repairs, step, dec);
            admit_sheets(&mut result, &mut spline, dec);
            admit_spline_candidates(&parsed, &mut result, &mut spline, &mut native_spline, dec);
        };
        if operation_budget_active() {
            optional_work_leaving(reading, upgrade);
        } else {
            let reservation = catallax_numbers::OperationAllowance::reserve(n::DEFAULT_WORK)?;
            reservation.run(upgrade);
        }
        result.checked_upgrade_work_used += current_operation_work().used.saturating_sub(before);
    }
    Ok(result)
}

/// Rule T3's admission caps for a tolerant body. Healing raises the body's
/// `maximum_mm` to what it needed, which is no user's opt-in, so a grown
/// value above the automatic 0.01 mm admits at the automatic caps: 0.01 mm
/// for edges and faces, 0.02 mm for vertices. A caller's stricter cap holds.
fn upgrade_options(maximum_mm: &catallax_numbers::Rational) -> n::NumericalOptions {
    n::tolerance::import_options(maximum_mm.clone().min(n::tolerance::import_cap_mm()))
}

fn upgrade_native(
    result: &mut OpenedStep,
    step: &StepId,
    spline: &mut PendingSplines,
    dec: &mut Decider,
) -> Vec<(usize, SplineCandidate)> {
    let native = result.native_admission.as_ref().expect("native outcomes");
    let options = upgrade_options(&result.source.options.maximum_mm);
    let mut candidates = Vec::new();
    for (index, body) in native.bodies().iter().enumerate() {
        let outcome = &mut result.bodies[body.source_index()];
        // An edge of it has spent the work a proof may take.
        if outcome.checked_refusal.as_ref().is_some_and(edge_work_cap) {
            continue;
        }
        let attempt = (|| {
            let definition = native.checked_definition(index, dec)?;
            let strict_refusal = match strict_retry(outcome, &definition, step, dec)? {
                None => {
                    if !result.source.bodies[body.source_index()].declared_solid
                        || native.evidence().repairs.iter().any(|repair| {
                            repair.body() == body.name()
                                && !matches!(repair, healing::HealingChange::TraceRebuilt { .. })
                        })
                    {
                        outcome.tier = Tier::RepairedSolid;
                        outcome.approximate = true;
                    }
                    return Ok(());
                }
                Some(failure) => *failure.error,
            };
            if current_operation_work().exhausted {
                return Err(ImportRefusal::ResourceLimit.into());
            }
            let admitted = numerical::admit_retained_definition(
                &definition,
                None,
                result.source.source_sha256(),
                strict_refusal.clone(),
                &options,
                body.recorded_tolerance_mm(),
                &mut numerical::EdgeCap::of_the_checker(),
                dec,
            )
            .inspect_err(|_| {
                // Healing and the native passes can leave one body two
                // definitions. The spline family tries each of them once.
                let index = body.source_index();
                let known = spline
                    .checked
                    .get(&index)
                    .is_some_and(|candidate| candidate.definition == definition);
                if numerical::spline_parts(&definition) && !known {
                    candidates.push((
                        index,
                        SplineCandidate {
                            offsets: OffsetFits::default(),
                            definition: definition.clone(),
                            refusal: strict_refusal.clone(),
                            recorded: body.recorded_tolerance_mm().cloned(),
                        },
                    ));
                }
            })?;
            outcome.tier = numerical_tier(&admitted);
            outcome.approximate = true;
            outcome.storage = Storage::Numerical(Box::new(admitted));
            Ok::<_, Error>(())
        })();
        if let Err(error) = attempt {
            let stop = control_refusal(&error);
            outcome.upgrade_refusal = Some(error);
            if stop {
                break;
            }
        }
    }
    // A refused stitch must not take away a previously usable source surface.
    // This optional proof checks the original surface, never the refused candidate.
    for (index, source) in result.source.bodies.iter().enumerate() {
        if current_operation_work().exhausted {
            break;
        }
        if source.declared_solid || !matches!(result.bodies[index].storage, Storage::Source) {
            continue;
        }
        let attempt = native
            .checked_source_definition(index, dec)
            .and_then(|definition| {
                strict_retry(&mut result.bodies[index], &definition, step, dec)
                    .map_err(Error::from)?
                    .map_or(Ok(()), |failure| Err((*failure.error).into()))
            });
        if let Err(error) = attempt {
            let stop = control_refusal(&error);
            result.bodies[index].upgrade_refusal = Some(error);
            if stop {
                break;
            }
        }
    }
    candidates
}

/// Checked opening with certified and numerical admission and source repairs.
/// This policy skips sampled native fitting.
pub fn open_checked_step(
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    guarded(|| {
        if !operation_budget_active() {
            return with_operation_budget(n::DEFAULT_WORK, || {
                open_checked_step(bytes, expected_sha256, step, options, dec)
            })
            .0;
        }
        let _verdicts = crate::intersect::verdict_scope();
        let before = current_operation_work().used;
        let (parsed, source) =
            super::read_with_document(bytes, expected_sha256, options, true, dec)?;
        let read_work_used = current_operation_work().used.saturating_sub(before);
        // Reserve output slots before any optional admission can exhaust the query.
        dec.charge_work(source.bodies.len() as u64 + 1)?;
        let bodies = source
            .bodies
            .iter()
            .map(|_| BodyOutcome::retained())
            .collect();
        let mut result = OpenedStep {
            source: Arc::new(source),
            source_graph: None,
            bodies,
            admission: None,
            native_admission: None,
            first_refusal: None,
            read_work_used,
            file_admission_work_used: 0,
            native_admission_work_used: 0,
            checked_upgrade_work_used: 0,
        };
        let mut spline = PendingSplines::default();
        let repairs = checked_admit(
            &parsed,
            step,
            &mut result,
            healing::IncidenceBounds::Tight,
            &mut spline,
            dec,
        );
        repair_refused(&parsed, &mut result, repairs, step, dec);
        admit_sheets(&mut result, &mut spline, dec);
        admit_spline_candidates(&parsed, &mut result, &mut spline, &mut [], dec);
        Ok(result)
    })
}

fn checked_admit(
    parsed: &ParsedStep,
    step: &StepId,
    result: &mut OpenedStep,
    bounds: healing::IncidenceBounds,
    spline: &mut PendingSplines,
    dec: &mut Decider,
) -> Vec<RepairCandidate> {
    checked_admit_under(n::gap::EDGE_WORK, parsed, step, result, bounds, spline, dec)
}

struct RepairCandidate {
    index: usize,
    definition: Option<crate::StepFile>,
    refusal: BuildRefusal,
    /// For a single shell only: the unpublished model owning `sheet_boundary`.
    sheet: Option<Box<Model>>,
}

/// A body with spline parts the analytic family refused, for the spline
/// family to try once every exact repair has had its turn.
struct SplineCandidate {
    offsets: OffsetFits,
    definition: crate::StepFile,
    refusal: ImportRefusal,
    recorded: Option<catallax_numbers::Rational>,
}

#[derive(Default)]
struct PendingSplines {
    checked: BTreeMap<usize, SplineCandidate>,
    original: BTreeMap<usize, SplineCandidate>,
    /// Healed surface models with a boundary, for numerical admission as
    /// surface bodies once every exact repair has had its turn.
    sheets: BTreeMap<usize, SplineCandidate>,
}

/// Numerical admission of the healed sheets of surface models. A body an
/// exact repair or a left-out face took keeps that answer; only one still
/// kept as its source becomes a numerical surface body here. A sheet with
/// spline parts the analytic family refuses goes on to the spline family.
fn admit_sheets(result: &mut OpenedStep, spline: &mut PendingSplines, dec: &mut Decider) {
    let options = upgrade_options(&result.source.options.maximum_mm);
    for (index, candidate) in std::mem::take(&mut spline.sheets) {
        if current_operation_work().exhausted {
            return;
        }
        let outcome = &mut result.bodies[index];
        if !matches!(outcome.storage, Storage::Source) {
            continue;
        }
        match numerical::admit_retained_definition(
            &candidate.definition,
            None,
            result.source.source_sha256(),
            candidate.refusal.clone(),
            &options,
            candidate.recorded.as_ref(),
            &mut numerical::EdgeCap::of_the_checker(),
            dec,
        ) {
            Ok(admitted) => {
                let original = outcome.refusal.take();
                outcome.checked_refusal.get_or_insert_with(|| {
                    original.unwrap_or_else(|| candidate.refusal.clone().into())
                });
                outcome.upgrade_refusal = None;
                outcome.first_blocker = None;
                outcome.tier = numerical_tier(&admitted);
                outcome.approximate = true;
                outcome.storage = Storage::Numerical(Box::new(admitted));
            }
            Err(error) => {
                let stop = control_refusal(&error);
                outcome.refusal = Some(error);
                if numerical::spline_parts(&candidate.definition) {
                    spline.original.remove(&index);
                    spline.checked.insert(index, candidate);
                }
                if stop {
                    return;
                }
            }
        }
    }
}

fn admit_spline_candidates(
    parsed: &ParsedStep,
    result: &mut OpenedStep,
    spline: &mut PendingSplines,
    native: &mut [(usize, SplineCandidate)],
    dec: &mut Decider,
) {
    for family in [
        SplineFamily::Legacy,
        SplineFamily::Adaptive,
        SplineFamily::Extended,
    ] {
        let established = spline.checked.iter_mut().chain(
            native
                .iter_mut()
                .map(|(index, candidate)| (&*index, candidate)),
        );
        let original = (family == SplineFamily::Extended)
            .then_some(&mut spline.original)
            .into_iter()
            .flatten();
        if !admit_spline_family(parsed, result, established.chain(original), family, dec) {
            return;
        }
    }
    // Keep every earlier admission. The legacy family checks the new chart
    // and declines faces with authored pcurves on the original chart.
    for (&index, candidate) in spline.checked.iter_mut().chain(
        native
            .iter_mut()
            .map(|(index, candidate)| (&*index, candidate)),
    ) {
        if !matches!(
            result.bodies[index].storage,
            Storage::Source | Storage::Tolerant(_)
        ) {
            continue;
        }
        let changes = match repair::move_seams(&mut candidate.definition, dec) {
            Ok(changes) if changes.is_empty() => continue,
            Ok(changes) => changes,
            Err(error) => {
                result.bodies[index].upgrade_refusal = Some(error.into());
                return;
            }
        };
        if !admit_spline_family(
            parsed,
            result,
            std::iter::once((&index, &mut *candidate)),
            SplineFamily::Legacy,
            dec,
        ) {
            return;
        }
        let outcome = &mut result.bodies[index];
        if matches!(outcome.storage, Storage::Numerical(_)) {
            outcome.repaired_faces = candidate.definition.solids.pop().map(|s| s.faces.into());
            outcome.publish_source_repairs(&candidate.refusal, changes);
        }
    }
}

/// The spline family, tried last. A body an exact repair, the analytic
/// family or a left-out face took keeps that answer; only one still kept as
/// its source, or as a native tolerant body, can become numerical here.
fn admit_spline_family<'a>(
    parsed: &ParsedStep,
    result: &mut OpenedStep,
    candidates: impl IntoIterator<Item = (&'a usize, &'a mut SplineCandidate)>,
    family: SplineFamily,
    dec: &mut Decider,
) -> bool {
    let options = upgrade_options(&result.source.options.maximum_mm);
    for (
        &index,
        SplineCandidate {
            definition,
            refusal,
            recorded,
            offsets,
        },
    ) in candidates
    {
        if current_operation_work().exhausted {
            return false;
        }
        let outcome = &mut result.bodies[index];
        if !matches!(outcome.storage, Storage::Source | Storage::Tolerant(_)) {
            continue;
        }
        if family != SplineFamily::Legacy && catallax_numbers::operation_work_left() == Some(0) {
            return false;
        }
        match family {
            SplineFamily::Adaptive if !offsets.has_refusal() => continue,
            SplineFamily::Extended
                if !offsets.has_closed_rim() && !numerical::extended_parts(definition) =>
            {
                continue;
            }
            _ => {}
        }
        // The ellipse retry reads the original STEP trims, not the native
        // body’s replacement for an inconsistent authored pcurve.
        if family == SplineFamily::Extended
            && let Storage::Tolerant(slot) = &outcome.storage
            && numerical::has_ellipse_extrusion_declaration(definition)
        {
            let native = result.native_admission.as_ref().expect("native outcomes");
            if native.evidence().repairs.iter().any(|repair| {
                matches!(repair, healing::HealingChange::TraceRebuilt {
                    body, source_pcurve: Some(_), ..
                } if body == native.bodies()[*slot].name())
            }) {
                continue;
            }
        }
        match numerical::admit_retained_definition(
            definition,
            Some((parsed, family, offsets)),
            parsed.source_sha256(),
            refusal.clone(),
            &options,
            recorded.as_ref(),
            &mut numerical::EdgeCap::of_the_checker(),
            dec,
        ) {
            Ok(admitted) => {
                *offsets = OffsetFits::default();
                let original = outcome.refusal.take();
                outcome
                    .checked_refusal
                    .get_or_insert_with(|| original.unwrap_or_else(|| refusal.clone().into()));
                outcome.upgrade_refusal = None;
                outcome.first_blocker = None;
                outcome.tier = numerical_tier(&admitted);
                outcome.approximate = true;
                let admitted = Box::new(admitted);
                outcome.storage = match (&outcome.storage, family) {
                    (Storage::Tolerant(slot), SplineFamily::Extended) => {
                        Storage::PromotedNative(admitted, *slot)
                    }
                    _ => Storage::Numerical(admitted),
                };
            }
            Err(error) => {
                let keep = match family {
                    SplineFamily::Legacy => offsets.wants_retry(),
                    SplineFamily::Adaptive => {
                        offsets.has_closed_rim() || numerical::extended_parts(definition)
                    }
                    SplineFamily::Extended => false,
                };
                if !keep {
                    *offsets = OffsetFits::default();
                }
                if control_refusal(&error) {
                    return false;
                }
            }
        }
    }
    true
}

/// [`checked_admit`] with `edge_work` units for each edge's gap readings in
/// each admission, in place of the checker's cap. Only a test of the cap
/// gives less.
///
/// The admission of the whole file comes first and gives every solid's edges
/// an allowance. Where an edge spends it (Checkpoint 2 decisions, section 4.2
/// step 8: "A hard per-edge work cap refuses by name"), the refusal is one
/// error for the file, and the admission says which solid it was. That body
/// is ended with the cap's refusal: it is not built, healed or measured
/// again body by body, where its edges would get a fresh allowance, and
/// [`upgrade_native`] does not try its tolerant solid. The file's other
/// bodies go on.
fn checked_admit_under(
    edge_work: u64,
    parsed: &ParsedStep,
    step: &StepId,
    result: &mut OpenedStep,
    bounds: healing::IncidenceBounds,
    spline: &mut PendingSplines,
    dec: &mut Decider,
) -> Vec<RepairCandidate> {
    let mut repairs = Vec::new();
    let expected_sha256 = parsed.source_sha256();
    let numerical_options = upgrade_options(&result.source.options.maximum_mm);
    let recorded = parsed.recorded_tolerance(&result.source.mm_per_unit);
    let before = current_operation_work().used;
    let mut cap = numerical::EdgeCap {
        work: edge_work,
        refused: None,
    };
    // The parts of an assembly are admitted one by one. Together, one that is not
    // exact would cost the others their proof, and one that is hard their work.
    let together = !(parsed.is_assembly() && result.bodies.len() > 1);
    let admission = together
        .then(|| numerical::import_document_under(&mut cap, parsed, step, &numerical_options, dec));
    result.file_admission_work_used = current_operation_work().used.saturating_sub(before);
    match admission {
        None => {}
        Some(Ok(admitted)) => {
            let count = match &admitted {
                StepImport::Certified(a) => a.bodies().len(),
                StepImport::Numerical(a) => a.bodies().len(),
            };
            if count == result.bodies.len() && !current_operation_work().exhausted {
                for (index, body) in result.bodies.iter_mut().enumerate() {
                    (body.tier, body.approximate) = classify(&admitted, index);
                    body.storage = Storage::File(index);
                }
                result.admission = Some(admitted);
                match dec.check_deadline() {
                    Ok(()) => return repairs,
                    Err(error) => {
                        result.admission = None;
                        for body in &mut result.bodies {
                            retain_surface(body, error.clone().into());
                        }
                        result.first_refusal = Some(error.into());
                        return repairs;
                    }
                }
            }
            result.first_refusal = Some(
                catallax_numbers::Refusal::new(
                    "import.opened-body-inventory",
                    "file admission did not retain the complete source body inventory",
                )
                .into(),
            );
        }
        Some(Err(error)) => {
            // The file's solids and the source's bodies are the same
            // entities under the same names.
            if let Some(solid) = cap.refused.take()
                && let Some(index) = result
                    .source
                    .bodies
                    .iter()
                    .position(|body| body.name == solid)
            {
                result.bodies[index].refusal = Some(error.clone());
            }
            result.first_refusal = Some(error);
        }
    }
    if result.first_refusal.as_ref().is_some_and(control_refusal) {
        return repairs;
    }
    for index in 0..result.bodies.len() {
        if current_operation_work().exhausted {
            break;
        }
        let outcome = &mut result.bodies[index];
        if outcome.refusal.as_ref().is_some_and(edge_work_cap) {
            continue;
        }
        let mut refused_face = None;
        let read = result
            .source
            .one_body(index, &mut refused_face, dec)
            .and_then(|single| {
                let definition = single.definition(dec)?;
                Ok((single, definition))
            });
        let (single, definition) = match read {
            Ok(body) => body,
            Err(error) => {
                if let (Some(face), Error::Source(refusal)) = (refused_face, &error) {
                    repairs.push(RepairCandidate {
                        index,
                        definition: None,
                        sheet: None,
                        refusal: BuildRefusal {
                            error: Box::new(refusal.clone()),
                            sheet_boundary: None,
                            face: Some(format!("#{face}").into_boxed_str()),
                        },
                    });
                }
                let stop = control_refusal(&error);
                outcome.refusal = Some(error);
                if stop {
                    return repairs;
                }
                continue;
            }
        };
        let mut model = Model::new();
        let strict_refusal = match strict_retry_in(&mut model, outcome, &definition, step, dec, &[])
        {
            Ok(None) => continue,
            Ok(Some(error)) => error,
            Err(error) => {
                retain_surface(outcome, error.into());
                return repairs;
            }
        };
        // Rounded incidence on curved faces, such as an elliptic mitre whose
        // semi-axes no decimal holds: built once more on the faces' exact
        // carriers, as `apply_source` builds it, where there is something to
        // rebuild.
        // A solid this cannot build costs the body nothing: the attempt gives
        // its work back, and one that would take too long stops at its cap.
        let rebuilt = capped_attempt(|| {
            cap_attempt(REBUILD_WORK);
            if rebuilt_retry(outcome, &definition, step, dec)? {
                Ok(())
            } else {
                Err(catallax_numbers::Refusal::new(
                    "import.not-rebuilt",
                    "the solid is not rebuilt from where its faces meet",
                ))
            }
        });
        match rebuilt.map(|()| true).or_else(|error| {
            dec.check_deadline()?;
            if current_operation_work().exhausted {
                return Err(error);
            }
            Ok::<_, catallax_numbers::Refusal>(false)
        }) {
            Ok(true) => continue,
            Ok(false) => {}
            Err(error) => {
                retain_surface(outcome, error.into());
                return repairs;
            }
        }
        let error = (*strict_refusal.error).clone();
        outcome.refusal = Some(error.clone().into());
        if numerical::has_ellipse_extrusion_declaration(&definition) {
            spline.original.insert(
                index,
                SplineCandidate {
                    offsets: OffsetFits::default(),
                    definition: definition.clone(),
                    refusal: error.clone(),
                    recorded: recorded.as_ref().map(|record| record.tolerance_mm.clone()),
                },
            );
        }
        let sheet = (strict_refusal.sheet_boundary.is_some()
            && definition.solids.is_empty()
            && matches!(definition.surface_models.as_slice(), [s] if s.shells.len() == 1))
        .then(|| Box::new(model));
        repairs.push(RepairCandidate {
            index,
            definition: Some(definition),
            refusal: strict_refusal,
            sheet,
        });
        if current_operation_work().exhausted {
            break;
        }
        let healed = match healing::attempt_with_bounds(&single, bounds, dec) {
            Ok(healed) => Box::new(healed),
            Err(failure) => {
                let stop = control_refusal(&failure.error);
                outcome.healing_failure = Some(failure);
                if stop {
                    return repairs;
                }
                continue;
            }
        };
        // Known bad/open boundaries remain surfaces. Pending geometric checks
        // may be resolved by the numerical builder and its source-pair checks.
        if let Err(error) = dec.charge_work(healed.report().issues.len() as u64) {
            outcome.refusal = Some(error.into());
            outcome.healed = Some(healed);
            continue;
        }
        let pending = |issue: &healing::HealingIssue| {
            issue.code.ends_with("-pending")
                || issue.code == "solid.unresolved-prerequisites"
                || issue.code == "wire.small-line-requires-curved-or-empty-boundary-analysis"
        };
        let one_shell = healed.bodies()[0].shells.len() == 1;
        // Closed shells are taken for a solid and its hollows, however the file
        // declares them. The checked build and the fitted one both refuse those
        // that do not lie so.
        let closed = healed.report().issues.iter().all(pending);
        // A surface model's shell with a boundary is a sheet. Numerical
        // admission checks its edge uses as a surface body's: one use on the
        // boundary and two opposite ones inside, so an overused edge still
        // refuses there. Healing may leave nothing else open.
        let sheet = !closed
            && one_shell
            && !result.source.bodies[index].declared_solid
            && healed
                .report()
                .issues
                .iter()
                .all(|issue| pending(issue) || issue.code == "shell.open-or-nonmanifold");
        // Check once: a candidate healing left as the file wrote it is taken
        // with the tolerance the file records. One whose topology healing
        // changed is no longer the file's own, and is measured.
        let recorded = recorded
            .as_ref()
            .filter(|_| healed.report().changes.is_empty())
            .map(|record| &record.tolerance_mm);
        if sheet {
            // The sheet waits until every exact repair has had its turn.
            match healed.definition(dec) {
                Ok(definition) => {
                    spline.sheets.insert(
                        index,
                        SplineCandidate {
                            offsets: OffsetFits::default(),
                            definition,
                            refusal: error.clone(),
                            recorded: recorded.cloned(),
                        },
                    );
                }
                Err(error) => outcome.refusal = Some(error),
            }
        }
        if closed {
            let candidate = healed.definition(dec).map(|mut definition| {
                // Only an already connected, closed candidate reaches here.
                // Source surface declarations remain unchanged in `source`.
                if let Some(surface) = definition.surface_models.pop() {
                    definition.solids.push(crate::Solid::of_shells(
                        surface.name,
                        surface.shells.into_iter().map(|shell| shell.faces),
                    ));
                }
                definition
            });
            match candidate.and_then(|definition| {
                numerical::admit_retained_definition(
                    &definition,
                    None,
                    expected_sha256,
                    error.clone(),
                    &numerical_options,
                    recorded,
                    &mut numerical::EdgeCap {
                        work: edge_work,
                        refused: None,
                    },
                    dec,
                )
                .inspect_err(|_| {
                    if numerical::spline_parts(&definition) {
                        spline.original.remove(&index);
                        spline.checked.insert(
                            index,
                            SplineCandidate {
                                offsets: OffsetFits::default(),
                                definition: definition.clone(),
                                refusal: error.clone(),
                                recorded: recorded.cloned(),
                            },
                        );
                    }
                })
            }) {
                Ok(admitted) => {
                    outcome.tier = numerical_tier(&admitted);
                    outcome.approximate = true;
                    outcome.storage = Storage::Numerical(Box::new(admitted));
                    outcome.refusal = None;
                }
                Err(error) => outcome.refusal = Some(error),
            }
        }
        outcome.healed = Some(healed);
        if let Err(error) = dec.check_deadline() {
            retain_surface(outcome, error.into());
            return repairs;
        }
    }
    repairs
}

fn repair_refused(
    parsed: &ParsedStep,
    result: &mut OpenedStep,
    candidates: Vec<RepairCandidate>,
    step: &StepId,
    dec: &mut Decider,
) {
    let mut leave_out_candidates = Vec::new();
    for RepairCandidate {
        index,
        definition,
        refusal,
        sheet,
    } in candidates
    {
        if current_operation_work().exhausted {
            return;
        }
        let outcome = &mut result.bodies[index];
        if !matches!(outcome.storage, Storage::Source | Storage::Tolerant(_))
            || outcome.refusal.as_ref().is_some_and(edge_work_cap)
        {
            continue;
        }
        let can_leave_out = matches!(outcome.storage, Storage::Source)
            && (refusal.face.is_some()
                || definition.as_ref().is_some_and(|file| {
                    file.named_faces()
                        .any(|(_, face)| matches!(face.surface, crate::Surface::Retained(_)))
                }));
        if let Some(definition) = definition
            // Reopening a shell cannot fix a refused face. In particular do
            // not repeat expensive spline incidence checks in that case.
            && (definition.surface_models.is_empty() || refusal.sheet_boundary.is_some())
            && let Err(error) = repaired_retry(
                outcome, definition, &refusal.error, sheet.zip(refusal.sheet_boundary), step, dec,
            )
        {
            let error = error.into();
            let stop = control_refusal(&error);
            outcome.upgrade_refusal = Some(error);
            if stop {
                return;
            }
        }
        if can_leave_out && matches!(outcome.storage, Storage::Source) {
            leave_out_candidates.push((index, refusal));
        }
    }
    for (index, refusal) in leave_out_candidates {
        if current_operation_work().exhausted {
            break;
        }
        let outcome = &mut result.bodies[index];
        if let Err(error) = leave_out(outcome, &refusal, parsed, &result.source, index, step, dec) {
            let error = error.into();
            let stop = control_refusal(&error);
            outcome.upgrade_refusal = Some(error);
            if stop {
                break;
            }
        }
    }
}

/// After the definition as written refused, builds it again with every exact
/// source repair that applies. A refusal of the repaired definition leaves
/// the body and its original refusal as they were.
fn repaired_retry(
    outcome: &mut BodyOutcome,
    definition: crate::StepFile,
    original: &ImportRefusal,
    sheet: Option<(Box<Model>, catallax_topology::LumpId)>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(), catallax_numbers::Refusal> {
    if matches!(outcome.storage, Storage::Source)
        && (outcome.first_blocker == Some(admission::NativeStage::ShellIncidence)
            || matches!(original, ImportRefusal::NotSolid { .. }))
        && let Some(mut split) = repair::manifold_part(&definition, dec)?
    {
        let mut model = Model::new();
        let built = crate::build::build_file_with_joined_loops(
            &mut model,
            &split,
            Some(step),
            dec.deadline(),
            &[],
        );
        dec.check_deadline()?;
        if let Ok(built) = built
            && !current_operation_work().exhausted
        {
            let mut bodies = built.into_iter();
            let core = bodies.next().expect("one core");
            let mut repairs = Vec::new();
            let mut surfaces = Vec::new();
            for (source, built) in split.surface_models.into_iter().zip(bodies) {
                repairs.push(SourceRepair::SeparatedFace {
                    face: source.shells[0].faces[0].name.clone(),
                    surface: source.name.clone(),
                });
                surfaces.push((source.name, built.body));
            }
            outcome.repaired_faces = Some(
                core.incidence_faces
                    .unwrap_or_else(|| split.solids.pop().expect("one core").faces)
                    .into(),
            );
            outcome.storage = Storage::Certified {
                model: Box::new(model),
                body: core.body,
                surfaces,
            };
            outcome.approximate = true;
            outcome.tier = Tier::RepairedSolid;
            outcome.publish_source_repairs(original, repairs);
            return Ok(());
        }
    }
    if !definition.surface_models.is_empty() && !matches!(outcome.storage, Storage::Source) {
        return Ok(());
    }
    let Some((repaired, repairs)) = repair::repaired(definition, dec)? else {
        return Ok(());
    };
    let joined_faces: Vec<_> = repairs
        .iter()
        .filter_map(|repair| match repair {
            SourceRepair::JoinedTouchingLoops { face, .. } => Some(face.as_str()),
            _ => None,
        })
        .collect();
    if let Some((mut model, lump)) = sheet
        && let [SourceRepair::OpenedSheet { .. }] = repairs.as_slice()
    {
        // Opening the shell changes only the declaration. Its faces and their
        // incidence have already passed the strict build. Check the complete
        // surface body just as a fresh build would, before publishing anything.
        let built = crate::build::finish_surface_model(
            &mut model,
            &repaired.surface_models[0],
            vec![lump],
            &catallax_numbers::MarkLog::new(),
        );
        dec.check_deadline()?;
        let Ok(body) = built else {
            return Ok(());
        };
        if current_operation_work().exhausted {
            return Ok(());
        }
        outcome.tier = Tier::SurfaceBody;
        outcome.storage = Storage::Certified {
            model,
            body,
            surfaces: Vec::new(),
        };
    } else if strict_retry_in(
        &mut Model::new(),
        outcome,
        &repaired,
        step,
        dec,
        &joined_faces,
    )?
    .is_some()
    {
        return Ok(());
    }
    if repairs.iter().any(|repair| {
        matches!(
            repair,
            SourceRepair::ExtendedPatch { .. } | SourceRepair::OpenedSheet { .. }
        )
    }) {
        outcome.approximate = true;
    }
    if outcome.tier == Tier::ValidSolid {
        outcome.tier = Tier::RepairedSolid;
    }
    if outcome.repaired_faces.is_none() {
        outcome.repaired_faces = repaired
            .solids
            .into_iter()
            .next()
            .map(|solid| solid.faces.into());
    }
    outcome.publish_source_repairs(original, repairs);
    Ok(())
}

/// Reads of a refused body without faces, each leaving out a face a refusal names.
const MAX_LEFT_OUT_ROUNDS: usize = 8;

fn describe(refusal: &ImportRefusal) -> String {
    serde_json::to_string(refusal).unwrap_or_default()
}

/// Re-read the refused body so each unread face has its own refusal record.
/// Publish omissions only after the remaining shells pass the surface build.
fn leave_out(
    outcome: &mut BodyOutcome,
    strict_refusal: &BuildRefusal,
    parsed: &ParsedStep,
    source: &TolerantFile,
    index: usize,
    step: &StepId,
    dec: &mut Decider,
) -> Result<(), catallax_numbers::Refusal> {
    let body = &source.bodies[index];
    let Some(entity) = body
        .name
        .strip_prefix('#')
        .and_then(|name| name.parse().ok())
    else {
        return Ok(());
    };
    let (definition, unread) = match parsed.body_definition_leaving_out(
        entity,
        body.declared_solid,
        &source.mm_per_unit,
        dec,
    ) {
        Ok(read) => read,
        Err(ImportRefusal::ResourceLimit) => {
            dec.check_deadline()?;
            return Err(catallax_numbers::Refusal::new(
                "numbers.operation-budget",
                "operation work allowance exhausted",
            ));
        }
        Err(_) => return Ok(()),
    };
    let mut shells = definition.shells;
    let mut left: Vec<SourceRepair> = unread
        .into_iter()
        .map(|(face, error)| SourceRepair::LeftOutFace {
            face,
            refusal: describe(&error),
        })
        .collect();
    // A face on a carrier the checked reader has no mapping for cannot pass
    // the strict build, which refuses it as import.geometry-mapping-required.
    for shell in &mut shells {
        dec.charge_work(shell.faces.len() as u64)?;
        shell.faces.retain(|face| {
            let unmapped = matches!(face.surface, crate::Surface::Retained(_));
            if unmapped {
                left.push(SourceRepair::LeftOutFace {
                    face: face.name.clone(),
                    refusal: "import.geometry-mapping-required: retained source carrier has no admitted native mapping".into(),
                });
            }
            !unmapped
        });
    }
    let mut named = strict_refusal
        .face
        .as_deref()
        .map(|name| (name.to_owned(), describe(&strict_refusal.error)));
    for round in 0..MAX_LEFT_OUT_ROUNDS {
        if let Some((name, refusal)) = named.take() {
            dec.charge_work(shells.iter().map(|shell| shell.faces.len() as u64).sum())?;
            let removed = shells.iter_mut().find_map(|shell| {
                let position = shell.faces.iter().position(|face| face.name == name)?;
                Some(shell.faces.remove(position))
            });
            if let Some(face) = removed {
                left.push(SourceRepair::LeftOutFace {
                    face: face.name,
                    refusal,
                });
            } else if round > 0 {
                return Ok(());
            }
        }
        if left.is_empty() || shells.iter().all(|shell| shell.faces.is_empty()) {
            return Ok(());
        }
        let file = crate::StepFile {
            mm_per_unit: source.mm_per_unit.clone(),
            solids: Vec::new(),
            surface_models: vec![crate::SurfaceModel {
                name: body.name.clone(),
                shells: shells
                    .iter()
                    .filter(|shell| !shell.faces.is_empty())
                    .map(|shell| crate::SurfaceShell {
                        closed: false,
                        ..shell.clone()
                    })
                    .collect(),
            }],
        };
        let mut candidate = BodyOutcome::retained();
        match strict_retry(&mut candidate, &file, step, dec)? {
            None => {
                outcome.storage = candidate.storage;
                outcome.tier = Tier::SurfaceBody;
                outcome.approximate = true;
                outcome.publish_source_repairs(&strict_refusal.error, left);
                return Ok(());
            }
            Some(failure) => {
                let Some(name) = failure.face.as_deref() else {
                    return Ok(());
                };
                named = Some((name.to_owned(), describe(&failure.error)));
            }
        }
    }
    Ok(())
}

/// Reverify the immutable source and saved controls, then replay the ordinary
/// selector in the same request allowance. Derived topology is recomputed.
pub fn reopen(
    bytes: &[u8],
    controls: &super::ToleranceRecord,
    step: &StepId,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    guarded(|| {
        let before = current_operation_work().used;
        super::charge_record(controls, dec)?;
        if controls.format != "catallax-import-tolerances/1" {
            return Err(super::invalid("unsupported tolerance record format"));
        }
        if controls.bodies.iter().any(|body| !body.changes.is_empty()) {
            return Err(catallax_numbers::Refusal::new(
                "import.opened-controls",
                "saved source controls must precede healing",
            )
            .into());
        }
        let parse = |text: &str| {
            let value = catallax_numbers::Rational::parse(text)
                .map_err(|_| super::invalid("invalid rational millimetre value"))?;
            if value.to_string() != text {
                return Err(super::invalid("noncanonical rational millimetre value"));
            }
            Ok(value)
        };
        let options = ToleranceOptions {
            initial_mm: parse(&controls.initial_mm)?,
            maximum_mm: parse(&controls.maximum_mm)?,
        };
        let pose = controls.pose.clone().unwrap_or_else(Pose::identity);
        let (parsed, source, angles) =
            admission::prepare_placed(bytes, &controls.source_sha256, options, &pose, dec)?;
        if source.bodies.len() != controls.bodies.len()
            || source
                .bodies
                .iter()
                .zip(&controls.bodies)
                .any(|(body, saved)| body.name != saved.name)
            || !super::matches_record(&source, controls, dec)?
        {
            return Err(super::invalid(
                "saved source controls differ from the immutable source inventory",
            ));
        }
        let read_work_used = current_operation_work().used.saturating_sub(before);
        open_prepared(step, parsed, source, angles, read_work_used, dec)
    })
}

#[cfg(test)]
#[allow(dead_code)]
#[path = "../../../catallax-topology/tests/common/analytic.rs"]
mod quarter_fixture;

/// Exercise the shared spline pass of both opening entry points with the
/// allowance left after exact and native admission.
#[cfg(test)]
pub(crate) fn assert_two_body_spline_pass(
    bytes: &[u8],
    files: Vec<crate::StepFile>,
    maximum_mm: catallax_numbers::Rational,
    work_left: u64,
) {
    let mut dec = Decider::default();
    let options = ToleranceOptions {
        maximum_mm,
        ..ToleranceOptions::default()
    };
    let (parsed, source) =
        super::read_with_document(bytes, &crate::sha256_hex(bytes), options, true, &mut dec)
            .unwrap();
    let bodies = source
        .bodies
        .iter()
        .map(|_| BodyOutcome::retained())
        .collect();
    let mut opened = OpenedStep {
        source: Arc::new(source),
        source_graph: None,
        bodies,
        admission: None,
        native_admission: None,
        first_refusal: None,
        read_work_used: 0,
        file_admission_work_used: 0,
        native_admission_work_used: 0,
        checked_upgrade_work_used: 0,
    };
    let checked = files
        .into_iter()
        .enumerate()
        .map(|(index, definition)| {
            (
                index,
                SplineCandidate {
                    offsets: OffsetFits::default(),
                    definition,
                    refusal: ImportRefusal::NotSolid {
                        detail: "spline cap requires numerical admission".into(),
                    },
                    recorded: None,
                },
            )
        })
        .collect();
    let mut candidates = PendingSplines {
        checked,
        original: BTreeMap::new(),
        sheets: BTreeMap::new(),
    };
    let ((), work) = with_operation_budget(work_left, || {
        admit_spline_candidates(&parsed, &mut opened, &mut candidates, &mut [], &mut dec);
    });
    assert_eq!(opened.bodies[0].tier, Tier::SurfaceBody);
    assert!(matches!(opened.body(1), Some(BodyView::Numerical(_))));
    assert!(!work.exhausted && work.refunded > 0);
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{TestDeadline, TestDeadlinePoint};

    #[test]
    fn strict_open_parses_the_source_once_even_with_a_recorded_tolerance() {
        use crate::incidence_features::common::{BoxFixture, box_step};
        let source = box_step(BoxFixture::new(["2", "3", "4"]));
        let recorded = source.replace(
            "'synthetic'",
            "'catallax numerical approximate;source_tolerance_mm=0.000001'",
        );
        for source in [source, recorded] {
            let bytes = source.as_bytes();
            let before = crate::part21::parse_count();
            let opened = open_step(
                bytes,
                &crate::sha256_hex(bytes),
                &StepId::new("source").unwrap(),
                ToleranceOptions::default(),
                &mut Decider::default(),
            )
            .unwrap();
            assert!(matches!(opened.body(0), Some(BodyView::Certified { .. })));
            assert_eq!(crate::part21::parse_count() - before, 1);
        }
    }

    fn quarter_step() -> String {
        let body = n::build(
            quarter_fixture::quarter(),
            n::NumericalOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        let file = catallax_step::numerical::build(
            &body,
            &catallax_step::numerical::NumericalStepOptions::default(),
            &mut Decider::default(),
        )
        .unwrap();
        std::str::from_utf8(file.bytes()).unwrap().to_owned()
    }

    /// The quarter cylinder as a numerical export writes it, with one wall
    /// moved by a nanometre and the export's stamp taken off, so the file is
    /// measured as any import is.
    fn gapped_quarter() -> String {
        let text = quarter_step();
        let line = |id: &str| {
            text.lines()
                .find(|line| line.starts_with(&format!("#{id}=")))
                .unwrap()
        };
        let first_reference = |line: &str| -> String {
            let after = line.split_once('=').unwrap().1;
            let after = &after[after.find('#').unwrap() + 1..];
            after.chars().take_while(char::is_ascii_digit).collect()
        };
        let plane = text
            .lines()
            .find(|line| line.contains("=PLANE('f2',"))
            .unwrap();
        let origin = first_reference(line(&first_reference(plane)));
        text.replace(
            line(&origin),
            &format!("#{origin}=CARTESIAN_POINT('',(0.,0.000001,0.));"),
        )
        .replacen(
            "catallax numerical approximate;",
            "another system approximate;",
            1,
        )
    }

    #[test]
    fn strict_retry_retains_the_faces_from_the_incidence_projection() {
        let source = include_str!("../../tests/fixtures/repairs/box-face-on-unread-surface.step")
            .replace("#4=LINE('',#3,#2);", "#4=B_SPLINE_CURVE_WITH_KNOTS('',1,(#5,#7),.UNSPECIFIED.,.F.,.F.,(2,2),(0.,1.),.UNSPECIFIED.);")
            .replace("#29=CARTESIAN_POINT('',(0.,0.,0.));", "#29=CARTESIAN_POINT('',(0.,0.,0.000001));")
            .replace("ADVANCED_FACE('right',(#151),#145", "ADVANCED_FACE('right',(#151),#141");
        let definition = crate::read_step(source.as_bytes()).unwrap();
        let mut outcome = BodyOutcome::retained();
        let refusal = strict_retry(
            &mut outcome,
            &definition,
            &StepId::new("source").unwrap(),
            &mut Decider::default(),
        )
        .unwrap();
        assert!(refusal.is_none(), "{refusal:?}");
        let faces = outcome
            .repaired_faces()
            .expect("the projected faces must be retained");
        let mut dec = Decider::default();
        let opened = open_checked_step(
            source.as_bytes(),
            &crate::sha256_hex(source.as_bytes()),
            &StepId::new("source").unwrap(),
            ToleranceOptions::default(),
            &mut dec,
        )
        .unwrap();
        assert!(matches!(
            opened.admission(0),
            Some(StepImport::Certified(_))
        ));
        let direct =
            crate::direct::DirectSolid::from_opened(Arc::new(opened), 0, &mut dec).unwrap();
        for (faces, z) in [
            (&definition.solids[0].faces[..], "0"),
            (&faces[..], "1/1000000"),
            (direct.source_faces(), "0"),
            (direct.faces(), "1/1000000"),
        ] {
            let bottom = faces.iter().find(|face| face.name == "#40").unwrap();
            let expected = catallax_numbers::Rational::parse(z).unwrap();
            assert!(
                bottom
                    .loops
                    .iter()
                    .flat_map(|boundary| &boundary.edges)
                    .all(|edge| edge.start.point[2] == expected && edge.end.point[2] == expected)
            );
        }
    }

    #[test]
    fn checked_open_leaves_out_the_curved_face_with_a_disconnected_bound() {
        use crate::geometry_source::Topology;

        let source = quarter_step().replacen(
            "catallax numerical approximate;",
            "another system approximate;",
            1,
        );
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(source.as_bytes(), &mut dec).unwrap();
        let record = source
            .lines()
            .find(|line| line.contains("=ADVANCED_FACE('f4',"))
            .unwrap();
        let face = record.split_once('=').unwrap().0[1..].parse().unwrap();
        let Topology::Face { bounds, .. } = parsed.topology(face, &mut dec).unwrap() else {
            panic!("expected the cylindrical face");
        };
        let Topology::FaceBound {
            loop_id: boundary, ..
        } = parsed.topology(bounds[0], &mut dec).unwrap()
        else {
            panic!("expected the cylindrical face bound");
        };
        let Topology::EdgeLoop(mut edges) = parsed.topology(boundary, &mut dec).unwrap() else {
            panic!("expected the cylindrical edge loop");
        };
        edges.remove(1);
        let edges = edges
            .iter()
            .map(|id| format!("#{id}"))
            .collect::<Vec<_>>()
            .join(",");
        let prefix = format!("#{boundary}=");
        let line = source
            .lines()
            .find(|line| line.starts_with(&prefix))
            .unwrap();
        let source = source.replace(line, &format!("{prefix}EDGE_LOOP('',({edges}));"));
        let definition = crate::read_step(source.as_bytes()).unwrap();
        assert!(matches!(
            crate::check_self_intersection(&definition),
            Err(ImportRefusal::SelfIntersectionNotVerified { reason, .. })
                if reason.starts_with("import.pair-setup")
        ));
        let opened = open_checked_step(
            source.as_bytes(),
            &crate::sha256_hex(source.as_bytes()),
            &StepId::new("source").unwrap(),
            ToleranceOptions::default(),
            &mut dec,
        )
        .unwrap();
        let [SourceRepair::LeftOutFace { face: left_out, .. }] =
            opened.bodies()[0].source_repairs()
        else {
            panic!(
                "expected the cylindrical wall to be left out: {:?}",
                opened.bodies()[0].refusal()
            );
        };
        assert_eq!(left_out, &format!("#{face}"));
        let Some(BodyView::Certified { model, body }) = opened.body(0) else {
            panic!("expected a checked surface");
        };
        assert_eq!(model.body(body).kind, BodyKind::Surface);
        assert_eq!(model.faces_of_body(body).len(), 4);
    }

    /// `second` appended to `first` as one file of two bodies, its entities
    /// numbered after those of `first`.
    fn one_file(first: &str, second: &str) -> Vec<u8> {
        let end = first.rfind("ENDSEC;").unwrap();
        let offset = first
            .lines()
            .filter_map(|line| {
                line.strip_prefix('#')?
                    .split('=')
                    .next()?
                    .parse::<u64>()
                    .ok()
            })
            .max()
            .unwrap();
        let data = second.split_once("DATA;").unwrap().1;
        let mut rest = &data[..data.rfind("ENDSEC;").unwrap()];
        let mut renumbered = String::new();
        while let Some(at) = rest.find('#') {
            renumbered.push_str(&rest[..=at]);
            rest = &rest[at + 1..];
            let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
            if digits > 0 {
                let id: u64 = rest[..digits].parse().unwrap();
                renumbered.push_str(&(id + offset).to_string());
                rest = &rest[digits..];
            }
        }
        renumbered.push_str(rest);
        format!(
            "{}{}{}",
            &first[..end],
            renumbered.trim_start(),
            &first[end..]
        )
        .into_bytes()
    }

    /// Section 4.2 step 8 at the first boundary of a reopen: "A hard per-edge
    /// work cap refuses by name." A file of two bodies: a quarter cylinder
    /// with a gap of a nanometre at one wall, then a box. The certified
    /// reading refuses the file for the gap, so the numerical admission of
    /// the whole file measures its solids in order, each edge under one
    /// allowance.
    ///
    /// Under the checker's cap the file is admitted. The least allowance
    /// that admits it is found by halving, and with one unit less the
    /// quarter's costliest edge spends its allowance. The refusal is one
    /// error for the file. The quarter is ended with it: it is not built,
    /// healed or measured again as a body of its own, and is not given to
    /// the native admission. The box goes on and is taken exactly.
    #[test]
    fn a_solid_the_whole_file_admission_capped_is_ended_and_its_sibling_goes_on() {
        use crate::incidence_features::common::{BoxFixture, box_step};
        let bytes = one_file(
            &gapped_quarter(),
            &box_step(BoxFixture::new(["2", "3", "4"])),
        );
        let sha = crate::sha256_hex(&bytes);
        let step = StepId::new("source").unwrap();
        let open_under = |edge_work: u64| {
            with_operation_budget(100_000_000_000, || {
                let mut dec = Decider::default();
                let (parsed, source, _) =
                    admission::prepare(&bytes, &sha, ToleranceOptions::default(), &mut dec)
                        .unwrap();
                let mut result = OpenedStep {
                    bodies: source
                        .bodies
                        .iter()
                        .map(|_| BodyOutcome::retained())
                        .collect(),
                    source,
                    source_graph: Some(Arc::clone(&parsed)),
                    admission: None,
                    native_admission: None,
                    first_refusal: None,
                    read_work_used: 0,
                    file_admission_work_used: 0,
                    native_admission_work_used: 0,
                    checked_upgrade_work_used: 0,
                };
                checked_admit_under(
                    edge_work,
                    &parsed,
                    &step,
                    &mut result,
                    healing::IncidenceBounds::CapCertified,
                    &mut PendingSplines::default(),
                    &mut dec,
                );
                result
            })
        };

        let (whole, _) = open_under(n::gap::EDGE_WORK);
        assert_eq!(whole.bodies.len(), 2);
        assert!(
            matches!(&whole.admission, Some(StepImport::Numerical(file)) if file.bodies().len() == 2),
            "{:?}",
            whole.first_refusal
        );

        let (mut refused, mut admitted) = (0, n::gap::EDGE_WORK);
        while admitted - refused > 1 {
            let middle = refused + (admitted - refused) / 2;
            if open_under(middle).0.admission.is_some() {
                admitted = middle;
            } else {
                refused = middle;
            }
        }
        // The edge that is refused had an allowance it could spend.
        assert!(refused > 0, "an edge that costs one unit");

        let (capped, request) = open_under(refused);
        assert!(!request.exhausted, "{request:?}");
        assert!(capped.admission.is_none());
        assert!(capped.file_admission_work_used > 0);
        assert!(
            capped.first_refusal.as_ref().is_some_and(edge_work_cap),
            "{:?}",
            capped.first_refusal
        );
        let [quarter, sibling] = &capped.bodies[..] else {
            panic!("two bodies")
        };
        assert!(
            quarter.refusal.as_ref().is_some_and(edge_work_cap),
            "{:?}",
            quarter.refusal
        );
        // Ended where the cap refused it: no strict build, no healing and
        // no second measurement were made of it.
        assert!(matches!(quarter.storage, Storage::Source));
        assert_eq!(quarter.tier, Tier::SurfaceBody);
        assert!(quarter.healed.is_none() && quarter.healing_failure.is_none());
        // Its sibling is tried as a body of its own.
        assert!(sibling.refusal.is_none(), "{:?}", sibling.refusal);
        assert_eq!(sibling.tier, Tier::ValidSolid);
        assert!(matches!(sibling.storage, Storage::Certified { .. }));
        println!(
            "quarter and box: the file is admitted with {admitted} units for an edge and refused with {refused}"
        );
    }

    #[test]
    fn strict_retry_expiry_retains_prepaid_surfaces_before_healing() {
        let definition =
            crate::read_step(include_bytes!("../../tests/fixtures/spline-roof.step")).unwrap();
        let step = StepId::new("source").unwrap();
        let source_slot = BodyOutcome::retained;
        let (_, complete) = with_operation_budget(n::DEFAULT_WORK, || {
            strict_retry(
                &mut source_slot(),
                &definition,
                &step,
                &mut Decider::default(),
            )
        });
        let clock = TestDeadline::after(TestDeadlinePoint::Work, 2);
        let mut dec = Decider::default();
        dec.set_deadline(Some(clock.instant()));
        let mut outcome = source_slot();
        let (expired, work) = with_operation_budget(n::DEFAULT_WORK, || {
            strict_retry(&mut outcome, &definition, &step, &mut dec)
        });
        assert_eq!(expired.unwrap_err().code, "numbers.deadline");
        clock.assert_expired();
        // A fresh deadline-free builder would do the entire strict replay and
        // discover expiry only at the outer publication check.
        assert!(work.used < complete.used, "{work:?} versus {complete:?}");
        assert!(!work.exhausted);
        assert!(matches!(outcome.storage, Storage::Source));
        assert_eq!(outcome.tier(), Tier::SurfaceBody);
        assert!(outcome.healed.is_none());
        assert!(outcome.healing_failure.is_none());
    }
}
