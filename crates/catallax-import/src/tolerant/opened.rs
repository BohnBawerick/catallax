//! What each body of a file opens as.
//!
//! There is one way through, and each step only improves on the one before it:
//!
//! 1. The reader ([`admission`]) takes every body once, in binary64, and measures
//!    how far its edges and corners are from its faces. It costs a little for
//!    each edge, whatever the shape.
//! 2. The exact build ([`crate::build`]) takes the body as the reader holds it and
//!    proves it, as written or with its surfaces fitted to each other. An opening
//!    lets it take about what drawing the body will, and no more. That is enough
//!    for most bodies.
//! 3. A body that is not exact keeps what the reader measured. It can be shown,
//!    measured, edited and written like any other.
//!
//! [`OpenedStep::prove`] is the second step without the limit, for a caller whose
//! user asks for the exact body.

use catallax_numbers::{
    Decider, Rational, Refusal, cap_attempt, capped_attempt, current_operation_work,
    operation_budget_active, optional_work_leaving, uncharged_memo,
};
use catallax_recipe::{Pose, StepId};
use catallax_topology::{BodyId, BodyKind, Model, numerical as n};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

pub use super::gaps::{EdgeGap, FaceGap, Gap};
use super::{Error, ToleranceOptions, TolerantBody, TolerantFile, admission, healing};
use crate::geometry_source::{AngleUnit, ParsedStep, UnsureSide, face_name};
use crate::{ImportRefusal, StepFile};

mod selected_step;
pub use selected_step::{SelectedStepBody, SelectedStepFile};

/// What an opening may spend on making one body exact: this much, and this much
/// more for each edge.
const OPENING_SHARE: u64 = 100_000;
const OPENING_SHARE_OF_EDGE: u64 = 1_000;
/// What it may spend on all bodies of a file, about a quarter of a second. Setting
/// a body up for the proof counts as much for each edge as its share grows by.
const OPENING_SHARE_OF_FILE: u64 = 500_000;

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
    /// Surfaces that enclose no material: an open sheet, the source's own surfaces
    /// where not even a sheet could be made of them, or faces that could bound more
    /// than one solid ([`OpenedStep::unsure_side`]).
    SurfaceBody,
}

#[derive(Clone, Debug)]
enum Storage {
    /// Readable surfaces of the source, with no solid or sheet made of them.
    Source,
    /// Built and proved exactly.
    Certified { model: Arc<Model>, body: BodyId },
    /// The reader's body with its measured tolerances, by its place in
    /// [`OpenedStep::tolerant_admission`].
    Tolerant(usize),
}

/// One source body; all identities remain scoped to the file's immutable hash.
#[derive(Clone, Debug)]
pub struct BodyOutcome {
    tier: Tier,
    approximate: bool,
    storage: Storage,
    refusal: Option<Error>,
    checked_refusal: Option<Error>,
    first_blocker: Option<admission::NativeStage>,
    proof_left: bool,
    changes: Vec<healing::HealingChange>,
    repaired_faces: Option<Arc<[crate::Face]>>,
    /// The body in the one solid model, once somebody has asked for it.
    solid: OnceLock<Arc<super::Filled>>,
    /// What its marks leave unsure, where that was not looked at as the file was opened
    /// and somebody has asked since.
    doubt: OnceLock<Option<String>>,
    /// The same with a copy of every edge on each of its faces, for edits.
    followed: OnceLock<Arc<super::Filled>>,
    moved: Vec<crate::FaceTolerance>,
}

impl BodyOutcome {
    fn retained() -> Self {
        Self {
            tier: Tier::SurfaceBody,
            approximate: true,
            storage: Storage::Source,
            refusal: None,
            checked_refusal: None,
            first_blocker: None,
            proof_left: true,
            changes: Vec::new(),
            repaired_faces: None,
            solid: OnceLock::new(),
            doubt: OnceLock::new(),
            followed: OnceLock::new(),
            moved: Vec::new(),
        }
    }
    /// What the body came out as, never inferred from what its file declares.
    pub fn tier(&self) -> Tier {
        self.tier
    }
    /// Whether the body holds measured tolerances, or the reader changed its
    /// topology.
    pub fn approximate(&self) -> bool {
        self.approximate
    }
    /// Why the reader could make neither a solid nor a sheet of the body, or not say for
    /// sure which of two solids it is ([`OpenedStep::unsure_side`]).
    pub fn refusal(&self) -> Option<&Error> {
        self.refusal.as_ref()
    }
    /// Whether the body is not exact only because the proof was not carried to its
    /// end. [`OpenedStep::prove`] does that.
    pub fn proof_left(&self) -> bool {
        self.proof_left
    }
    /// Why the body is not exact. Where [`Self::proof_left`], this is only what the
    /// proof had come to.
    pub fn checked_refusal(&self) -> Option<&Error> {
        self.checked_refusal.as_ref()
    }
    /// The step at which the reader stopped, where [`Self::refusal`] says why.
    pub fn first_blocker(&self) -> Option<admission::NativeStage> {
        self.first_blocker
    }
    /// What the reader changed in how the file's faces meet, so that they make a
    /// solid or a sheet: edges sewn, a hollow told apart, a face left out. An
    /// application must tell its user of a face that was left out.
    pub fn changes(&self) -> &[healing::HealingChange] {
        &self.changes
    }
    /// How far fitting this body's surfaces to each other moved each face, for an
    /// exact body whose file wrote them apart by rounding. At most 1 nm.
    pub fn moved(&self) -> &[crate::FaceTolerance] {
        &self.moved
    }
    /// Whether only surfaces could be read, with no solid or sheet made of them.
    pub fn is_loose(&self) -> bool {
        matches!(self.storage, Storage::Source)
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
    /// Separately checked approximate B-rep with its recorded evidence, as a
    /// direct edit builds one. No file opens as this.
    Numerical(&'a n::NumericalBody),
    /// The reader's body with its measured tolerances: a solid, or a sheet where
    /// its outcome's tier is [`Tier::SurfaceBody`]. Its file owns the source
    /// carriers, trims and measurements.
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
    },
}

/// All readable bodies, including siblings of a solid which could not close. A
/// clone shares the geometry, so it costs little.
#[derive(Clone, Debug)]
pub struct OpenedStep {
    source: Arc<TolerantFile>,
    source_graph: Option<Arc<crate::geometry_source::ParsedStep>>,
    bodies: Vec<BodyOutcome>,
    native_admission: Option<Arc<admission::TolerantImport>>,
    read_work_used: u64,
    native_admission_work_used: u64,
    checked_upgrade_work_used: u64,
    /// The plane-angle unit of the file, once a body has needed it.
    angles: OnceLock<AngleUnit>,
    /// The products of the file, once a body's name has been looked up.
    products: OnceLock<crate::assembly::Tree>,
    /// The solids whose faces this opening proved not to cross.
    proved: Vec<crate::intersect::Proved>,
    step: StepId,
    /// The bodies made exact since.
    asked: std::collections::BTreeSet<usize>,
    /// What was asked of its bodies before.
    told: Arc<Mutex<BTreeMap<usize, Told>>>,
}

/// What was worked out of one body, each with the work that it took. Whoever asks again
/// is charged the same, so that no answer hangs on what was asked before.
#[derive(Clone, Debug, Default)]
struct Told {
    /// Why it is not sure on which side of a face its material is, if it is not.
    unsure: Option<(u64, Option<String>)>,
    /// What it weighs with the names of its faces, for one accuracy.
    weight: Option<(u64, f64, Arc<Weighed>)>,
}

/// What a body weighs, with the name of each of its faces.
pub(super) type Weighed = (catallax_measure::weigh::Weight, Vec<String>);

/// While it lives, a build on this thread takes over what one opening proved
/// ([`OpenedStep::known`]).
#[must_use]
pub struct Known {
    _verdicts: crate::intersect::Verdicts,
}

impl OpenedStep {
    /// Makes one body exact, on the caller's own allowance, however much of it that
    /// takes. An opening does this by itself for a body that is exact at little
    /// cost, so ask only where [`BodyOutcome::proof_left`].
    ///
    /// On success the body's view is [`BodyView::Certified`]. On a refusal the body
    /// stays as it was. Where `proof_left` still holds after one, a larger allowance
    /// may do it.
    pub fn prove(&mut self, index: usize, dec: &mut Decider) -> Result<(), Error> {
        let Some(outcome) = self.bodies.get(index) else {
            return Err(super::invalid("the file has no such body"));
        };
        if matches!(outcome.storage, Storage::Certified { .. }) {
            self.asked.insert(index);
            return Ok(());
        }
        if let (false, Some(refusal)) = (outcome.proof_left, &outcome.checked_refusal) {
            return Err(refusal.clone());
        }
        let native = self.native_admission.clone();
        let parsed = self.source_graph.clone();
        self.told = Arc::default();
        guarded(|| {
            let _verdicts = crate::intersect::verdict_scope();
            crate::intersect::trust(&self.proved);
            let outcome = &mut self.bodies[index];
            let read = Read {
                source: &self.source,
                parsed: parsed.as_deref(),
                native: native.as_deref(),
            };
            let built = build_exact(read, index, outcome, &self.step, None, dec);
            let refusal = match built {
                Ok(exact) => {
                    exact.replace(outcome);
                    self.asked.insert(index);
                    None
                }
                Err(unproved) => {
                    let error = unproved.error.clone();
                    unproved.note(outcome);
                    Some(error)
                }
            };
            self.proved = crate::intersect::passed();
            refusal.map_or(Ok(()), Err)
        })
    }

    /// Lets the builds on this thread reuse this opening's proofs that a solid's
    /// faces do not cross, for as long as the result lives. A proof serves only
    /// the same faces with the same numbers, so a build that reads the file again
    /// answers as it would without, and spends less.
    pub fn known(&self) -> Known {
        let verdicts = crate::intersect::verdict_scope();
        crate::intersect::trust(&self.proved);
        Known {
            _verdicts: verdicts,
        }
    }

    /// A file that only the native admission has read. No body of it has an
    /// exact or a numerical model.
    pub fn of_native(native: admission::TolerantImport) -> Self {
        let step = StepId::new("part").expect("a step name");
        let (parsed, source) = native.shared();
        let mut bodies: Vec<_> = source
            .bodies
            .iter()
            .map(|_| BodyOutcome::retained())
            .collect();
        for (index, body) in native.bodies().iter().enumerate() {
            let outcome = &mut bodies[body.source_index()];
            outcome.storage = Storage::Tolerant(index);
            outcome.tier = tolerant_tier(body);
            outcome.changes = changes_of(&native, body);
        }
        Self {
            source,
            source_graph: Some(parsed),
            bodies,
            native_admission: Some(Arc::new(native)),
            read_work_used: 0,
            native_admission_work_used: 0,
            checked_upgrade_work_used: 0,
            angles: OnceLock::new(),
            products: OnceLock::new(),
            proved: Vec::new(),
            step,
            asked: Default::default(),
            told: Arc::default(),
        }
        .without_guesses()
    }
    /// Immutable original body definitions, before any repair.
    pub fn source(&self) -> &TolerantFile {
        &self.source
    }
    /// Original geometry, units and occurrence graph.
    pub fn parsed_source(&self) -> Option<&crate::geometry_source::ParsedStep> {
        self.source_graph.as_deref()
    }
    /// The face of a body whose material side nothing tells for sure, if it has one:
    /// the marks of the file contradict each other and its faces could bound more than
    /// one solid. Such a body has no weight and no exact form.
    ///
    /// It opens as surfaces ([`Tier::SurfaceBody`]), and no edit takes it: either solid
    /// would be a guess, and a result that is written again no longer shows it.
    pub fn unsure_side(&self, index: usize) -> Option<&UnsureSide> {
        if let Some(Err(side)) = self.sewn(index) {
            return Some(side);
        }
        let id = entity_of(self.source.bodies.get(index)?)?;
        self.parsed_source()?.unsure_side(id)
    }
    /// Why it is not sure on which side of a face the material of a body is, for one that
    /// nothing had looked at ([`Self::sides_unread`]). `look` is asked once.
    pub(super) fn unsure_as_sewn(
        &self,
        index: usize,
        look: impl FnOnce(&mut Decider) -> Result<Option<String>, Refusal>,
        dec: &mut Decider,
    ) -> Result<Option<String>, Refusal> {
        let known = self.told(index, |told| told.unsure.clone());
        if let Some((work, unsure)) = known {
            dec.charge_work(work)?;
            return Ok(unsure);
        }
        let before = current_operation_work().used;
        let unsure = look(dec)?;
        let work = current_operation_work().used.saturating_sub(before);
        self.told(index, |told| told.unsure = Some((work, unsure.clone())));
        Ok(unsure)
    }
    /// What a body weighs, worked out once for the accuracy last asked for.
    pub(super) fn weighed(
        &self,
        index: usize,
        within: f64,
        weigh: impl FnOnce(&mut Decider) -> Result<Weighed, Refusal>,
        dec: &mut Decider,
    ) -> Result<Weighed, Refusal> {
        let known = self.told(index, |told| told.weight.clone());
        if let Some((work, own, weight)) = known
            && own.total_cmp(&within).is_eq()
        {
            dec.charge_work(work)?;
            return Ok(Weighed::clone(&weight));
        }
        let before = current_operation_work().used;
        let weight = weigh(dec)?;
        let work = current_operation_work().used.saturating_sub(before);
        let kept = Arc::new(weight.clone());
        self.told(index, |told| told.weight = Some((work, within, kept)));
        Ok(weight)
    }
    fn told<T>(&self, index: usize, with: impl FnOnce(&mut Told) -> T) -> T {
        // A panic in between leaves what is there whole.
        let mut told = self.told.lock().unwrap_or_else(PoisonError::into_inner);
        with(told.entry(index).or_default())
    }
    /// What the faces of a body say of their marks that closes only once it is sewn.
    fn sewn(&self, index: usize) -> Option<&healing::Sided> {
        let native = self.native_admission.as_deref()?;
        let mut bodies = native.bodies().iter();
        bodies.find(|body| body.source_index() == index)?.sided()
    }
    /// Takes a body for surfaces where nothing says for sure what is material.
    fn without_guesses(mut self) -> Self {
        for index in 0..self.bodies.len() {
            if !matches!(self.bodies[index].storage, Storage::Tolerant(_)) {
                continue;
            }
            if let Some(refusal) = self.unsure_side(index).map(UnsureSide::refusal) {
                self.bodies[index].tier = Tier::SurfaceBody;
                self.bodies[index].refusal = Some(refusal.into());
            }
        }
        self
    }
    /// Whether nothing has looked yet if the marks of a body say where its faces lie.
    pub(super) fn sides_unread(&self, index: usize) -> bool {
        let body = self.source.bodies.get(index);
        self.sewn(index).is_none()
            && self
                .parsed_source()
                .zip(body.and_then(entity_of))
                .is_some_and(|(parsed, id)| parsed.sides_unread(id))
    }
    /// The faces of a body that the file marks the wrong way round. They were turned as
    /// they lie before anything was read from them.
    pub fn turned_faces(&self, index: usize) -> &[crate::geometry_source::TurnedFace] {
        let body = self.source.bodies.get(index);
        self.parsed_source()
            .zip(body.and_then(entity_of))
            .map_or(&[], |(parsed, id)| parsed.turned_faces(id))
    }
    /// Source solids followed by surface models, in original reader order.
    pub fn bodies(&self) -> &[BodyOutcome] {
        &self.bodies
    }
    /// Why the first body that is not exact is not.
    pub fn first_refusal(&self) -> Option<&Error> {
        self.bodies
            .iter()
            .find_map(|body| body.refusal().or(body.checked_refusal()))
    }
    /// Work for complete source reading/retention.
    pub fn read_work_used(&self) -> u64 {
        self.read_work_used
    }
    /// Work the reader spent on every body's solid or sheet.
    pub fn native_admission_work_used(&self) -> u64 {
        self.native_admission_work_used
    }
    /// Work spent on making bodies exact.
    pub fn checked_upgrade_work_used(&self) -> u64 {
        self.checked_upgrade_work_used
    }
    /// The reader's bodies and what it measured, for those that are not exact.
    pub fn tolerant_admission(&self) -> Option<&admission::TolerantImport> {
        self.native_admission.as_deref()
    }
    /// How far the edges of a body are from its faces, as the opening or the step that
    /// made the body measured it, in the order of the body's edges. `None` for an
    /// exact body and for loose surfaces. It measures nothing.
    ///
    /// A gap is the widest over the whole edge. It is not the tolerance that is
    /// stored for the edge, which allows for the face and for what lies between the
    /// places looked at, nor one that a file states.
    pub fn gaps(&self, index: usize) -> Option<&[EdgeGap]> {
        match self.body(index)? {
            BodyView::Tolerant { import, body } => {
                let body = &import.bodies()[body];
                let measured = |gaps: &&[EdgeGap]| gaps.len() == body.definition().edges().len();
                Some(body.gaps()).filter(measured)
            }
            _ => None,
        }
    }
    /// The accuracy that the file states for its own lengths, in millimetres: the
    /// largest uncertainty of its 3D contexts. `None` where it states none.
    pub fn stated_accuracy_mm(&self) -> Option<Rational> {
        self.parsed_source()?.stated_accuracy_mm()
    }
    /// Gives the bodies what a step measured of them.
    pub(super) fn set_gaps(&mut self, gaps: Vec<Vec<EdgeGap>>) {
        if let Some(native) = self.native_admission.as_mut().and_then(Arc::get_mut) {
            native.set_gaps(gaps);
        }
    }
    /// The reader's own version of a body that it does not take as the file wrote
    /// it. What goes on from the body goes on from this.
    pub(super) fn read_otherwise(
        &self,
        index: usize,
    ) -> Option<(&admission::TolerantImport, usize)> {
        let native = self.native_admission.as_deref();
        read_otherwise(&self.source, native, index, self.bodies.get(index)?)
    }
    pub(crate) fn repaired_faces(&self, index: usize) -> Option<&Arc<[crate::Face]>> {
        self.bodies.get(index)?.repaired_faces()
    }
    /// Save immutable source identity and the existing versioned controls.
    /// Reopen reruns admission/healing; no healed-body codec is introduced.
    pub fn saved_controls(&self) -> super::ToleranceRecord {
        super::ToleranceRecord {
            pose: self.parsed_source().and_then(ParsedStep::pose).cloned(),
            proved: self
                .asked
                .iter()
                .map(|&index| self.source.bodies[index].name.clone())
                .collect(),
            ..self.source.record()
        }
    }
    /// One body as the one solid model holds it, by the file's own geometry. It is
    /// made when it is first asked for, and kept. A file can hold thousands of bodies
    /// that nobody looks at, and one takes more room than all else kept of it. The
    /// request that has it made pays for it.
    ///
    /// Its tolerances are those found when the file was opened. An edge has no copy on
    /// its faces, but where only a copy tells which part of a surface is meant.
    pub fn solid(&self, index: usize, dec: &mut Decider) -> Result<&super::Filled, Error> {
        let asked = super::filled::Asked {
            as_listed: false,
            ..super::filled::Asked::DRAWN
        };
        self.made(&self.bodies[index].solid, index, asked, dec)
    }

    /// [`Self::solid`] for an edit, which needs each edge's copy on its faces and the gap
    /// between the two. The copies take most of the time and the room.
    pub(super) fn followed(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<&super::Filled, Error> {
        let asked = super::filled::Asked::KEPT;
        self.made(&self.bodies[index].followed, index, asked, dec)
    }

    fn made<'a>(
        &'a self,
        kept: &'a OnceLock<Arc<super::Filled>>,
        index: usize,
        asked: super::filled::Asked<'_>,
        dec: &mut Decider,
    ) -> Result<&'a super::Filled, Error> {
        if let Some(solid) = kept.get() {
            return Ok(solid);
        }
        let read = match self.body(index) {
            Some(BodyView::Tolerant { import, body }) => Some((import, body)),
            _ => self.read_otherwise(index),
        };
        let stated = self
            .parsed_source()
            .and_then(|parsed| parsed.recorded_tolerance(self.source.mm_per_unit()));
        let asked = super::filled::Asked {
            stated: stated.as_ref(),
            ..asked
        };
        let made = match read {
            Some((import, body)) => import.filled_with(body, asked, dec),
            None => self.filled_from_source(index, asked, dec),
        }?;
        Ok(kept.get_or_init(|| Arc::new(made)))
    }

    /// What `look` says is unsure of a body whose marks [`Self::sides_unread`]. Every step
    /// that takes the body asks, and looking costs as much as the step itself on a part of
    /// many faces, so it is done once, and no request is charged for it.
    pub(super) fn doubt(
        &self,
        index: usize,
        look: impl FnOnce() -> Result<Option<String>, Refusal>,
    ) -> Result<Option<String>, Refusal> {
        let kept = &self.bodies[index].doubt;
        if let Some(doubt) = kept.get() {
            return Ok(doubt.clone());
        }
        let doubt = uncharged_memo(look)?;
        Ok(kept.get_or_init(|| doubt).clone())
    }

    /// The name of the product that a solid of the file is the shape of. Finding that reads
    /// the whole file, however small the body, so it is done once.
    pub(super) fn product_of(&self, solid: u64, dec: &mut Decider) -> Option<String> {
        let parsed = self.parsed_source()?;
        let products = (self.products).get_or_init(|| crate::assembly::Tree::read(parsed, dec));
        products.product_of(parsed.source_graph(), solid)
    }

    /// What the file measures its angles in. Finding that reads the whole file, however
    /// many bodies there are.
    fn angles(
        &self,
        parsed: &crate::geometry_source::ParsedStep,
        dec: &mut Decider,
    ) -> Result<&AngleUnit, Error> {
        if let Some(angles) = self.angles.get() {
            return Ok(angles);
        }
        let (_, _, contexts) = parsed.native_inventory(dec)?;
        let angles = admission::source_angles(&contexts)?;
        Ok(self.angles.get_or_init(|| angles))
    }

    /// The model a body was built and proved exactly in, and where in it. `None` for a
    /// body that is not exact. [`Self::solid`] gives any body.
    pub fn exact(&self, index: usize) -> Option<(&Model, BodyId)> {
        match &self.bodies.get(index)?.storage {
            Storage::Certified { model, body } => Some((model, *body)),
            Storage::Tolerant(_) | Storage::Source => None,
        }
    }

    /// A body as its file declares it, before any repair.
    fn filled_from_source(
        &self,
        index: usize,
        asked: super::filled::Asked<'_>,
        dec: &mut Decider,
    ) -> Result<super::Filled, Error> {
        let parsed = self
            .parsed_source()
            .ok_or_else(|| Refusal::new("tolerant.open", "the file's own geometry was not kept"))?;
        let angles = self.angles(parsed, dec)?;
        let body = self.source.bodies()[index].materialize(dec)?;
        super::filled::fill(parsed, self.source.mm_per_unit(), angles, &body, asked, dec)
    }

    /// Access one body's actual representation without an implicit promotion.
    pub fn body(&self, index: usize) -> Option<BodyView<'_>> {
        let outcome = self.bodies.get(index)?;
        Some(match &outcome.storage {
            Storage::Certified { model, body } => BodyView::Certified { model, body: *body },
            Storage::Tolerant(body) => BodyView::Tolerant {
                import: self.native_admission.as_deref()?,
                body: *body,
            },
            Storage::Source => BodyView::Surfaces {
                source: &self.source.bodies[index],
            },
        })
    }
}

/// Opens every body of a file. Each comes back as a proved exact body, as a body
/// with measured tolerances, or, where its faces make neither a solid nor a
/// sheet, as its readable surfaces.
///
/// Only a body that is exact at little cost comes back exact. See
/// [`BodyOutcome::proof_left`] and [`OpenedStep::prove`] for the others.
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
    angles: AngleUnit,
    read_work_used: u64,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    let _verdicts = crate::intersect::verdict_scope();
    let mut opened = admit_prepared(step, parsed, source, angles, read_work_used, dec)?;
    opened.proved = crate::intersect::passed();
    Ok(opened)
}

fn admit_prepared(
    step: &StepId,
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    read_work_used: u64,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    dec.charge_work(source.bodies.len() as u64 + 1)?;
    let mut bodies: Vec<_> = source
        .bodies
        .iter()
        .map(|_| BodyOutcome::retained())
        .collect();
    let recorded = parsed.recorded_tolerance(&source.mm_per_unit);
    let before = current_operation_work().used;
    let mut native = admission::admit(
        Arc::clone(&parsed),
        Arc::clone(&source),
        angles.clone(),
        admission::AdmissionPolicy::Opening(&vec![true; bodies.len()]),
        recorded.as_ref(),
        dec,
    )?;
    dec.check_deadline_if_set()?;
    let native_admission_work_used = current_operation_work().used.saturating_sub(before);
    for body in native.bodies() {
        bodies[body.source_index()].changes = changes_of(&native, body);
    }
    let before = current_operation_work().used;
    let read = Read {
        source: &source,
        parsed: Some(&parsed),
        native: Some(&native),
    };
    let exact = || make_exact(read, &native, &mut bodies, step, dec);
    if operation_budget_active() {
        // A file whose solid cannot be read any more is of no use. Reading it goes
        // over the same faces and edges once more and works out less.
        optional_work_leaving(native_admission_work_used, exact);
    } else {
        let reservation = catallax_numbers::OperationAllowance::reserve(n::DEFAULT_WORK)?;
        reservation.run(exact);
    }
    let checked_upgrade_work_used = current_operation_work().used.saturating_sub(before);
    // An exact body has no use for the reader's, unless it was built from that.
    let measured: Vec<bool> = (bodies.iter().enumerate())
        .map(|(index, body)| {
            matches!(body.storage, Storage::Source)
                || read_otherwise(&source, Some(&native), index, body).is_some()
        })
        .collect();
    native.keep(&measured);
    for (index, failure) in native.body_failures() {
        bodies[index].refusal = Some(failure.error.clone());
        bodies[index].first_blocker = Some(failure.stage);
    }
    for (index, body) in native.bodies().iter().enumerate() {
        let outcome = &mut bodies[body.source_index()];
        if matches!(outcome.storage, Storage::Certified { .. }) {
            continue;
        }
        outcome.storage = Storage::Tolerant(index);
        outcome.tier = tolerant_tier(body);
    }
    Ok(OpenedStep {
        source,
        source_graph: Some(parsed),
        bodies,
        native_admission: measured.contains(&true).then(|| Arc::new(native)),
        read_work_used,
        native_admission_work_used,
        checked_upgrade_work_used,
        angles: OnceLock::from(angles),
        products: OnceLock::new(),
        proved: Vec::new(),
        step: step.clone(),
        asked: Default::default(),
        told: Arc::default(),
    }
    .without_guesses())
}

fn changes_of(
    native: &admission::TolerantImport,
    body: &admission::TolerantSolid,
) -> Vec<healing::HealingChange> {
    let changes = native.repairs_of(body.name());
    changes
        .filter(|change| change.connects())
        .cloned()
        .collect()
}

/// The reader's own version of a body that it does not take as the file wrote it:
/// it may have joined, split, moved or turned round something, and it takes closed
/// shells for a solid whatever the file declares.
fn read_otherwise<'a>(
    source: &TolerantFile,
    native: Option<&'a admission::TolerantImport>,
    index: usize,
    outcome: &BodyOutcome,
) -> Option<(&'a admission::TolerantImport, usize)> {
    let native = native?;
    let mut bodies = native.bodies().iter();
    let slot = bodies.position(|body| body.source_index() == index)?;
    let solid = native.bodies()[slot].kind() == BodyKind::Solid;
    let undeclared = solid && !source.bodies[index].declared_solid;
    (undeclared || !outcome.changes.is_empty()).then_some((native, slot))
}

fn tolerant_tier(body: &admission::TolerantSolid) -> Tier {
    match body.kind() {
        BodyKind::Surface => Tier::SurfaceBody,
        _ => Tier::TolerantSolid,
    }
}

/// Builds each body exactly where that takes little, those with the fewest edges
/// first, so that a costly body takes nothing from the others wherever its file
/// puts it. A body that is not exact by then is left as it is.
fn make_exact(
    read: Read<'_>,
    native: &admission::TolerantImport,
    bodies: &mut [BodyOutcome],
    step: &StepId,
    dec: &mut Decider,
) {
    let mut edges = vec![usize::MAX; bodies.len()];
    for body in native.bodies() {
        edges[body.source_index()] = body.counts().edges;
    }
    let mut order: Vec<usize> = (0..bodies.len()).collect();
    order.sort_by_key(|&index| edges[index]);
    // What an attempt gave back it has spent all the same.
    let spent = || {
        let work = current_operation_work();
        work.used + work.refunded
    };
    let mut left = OPENING_SHARE_OF_FILE;
    for index in order {
        if left == 0 || current_operation_work().exhausted || dec.check_deadline().is_err() {
            return;
        }
        let before = spent();
        let edges = Some(edges[index]).filter(|edges| *edges < usize::MAX);
        let size = OPENING_SHARE_OF_EDGE * edges.unwrap_or(0) as u64;
        let share = (OPENING_SHARE + size).min(left);
        let outcome = &mut bodies[index];
        match build_exact(read, index, outcome, step, Some(share), dec) {
            Ok(exact) => exact.replace(outcome),
            Err(unproved) => unproved.note(outcome),
        }
        left = left.saturating_sub(spent() - before + size);
    }
}

/// A body that was built and proved.
struct Exact {
    model: Model,
    built: crate::build::BuiltBody,
    /// The faces it was built from, where they are not the file's.
    faces: Option<Arc<[crate::Face]>>,
    approximate: bool,
}

impl Exact {
    fn replace(self, outcome: &mut BodyOutcome) {
        outcome.approximate = self.approximate;
        outcome.tier = match (self.model.body(self.built.body).kind, self.approximate) {
            (BodyKind::Surface, _) => Tier::SurfaceBody,
            (_, true) => Tier::RepairedSolid,
            (_, false) => Tier::ValidSolid,
        };
        outcome.repaired_faces = self.faces;
        outcome.moved = self.built.moved;
        outcome.refusal = None;
        outcome.checked_refusal = None;
        outcome.first_blocker = None;
        outcome.proof_left = false;
        outcome.storage = Storage::Certified {
            model: Arc::new(self.model),
            body: self.built.body,
        };
    }
}

/// Whether a step ended for want of work or time, and not because of the body.
fn ran_out(error: &Error) -> bool {
    current_operation_work().exhausted
        || matches!(error, Error::Numerical(refusal) if refusal.code == "numbers.deadline")
}

/// Why a body did not come out exact, and whether more work may change that.
struct Unproved {
    error: Error,
    left: bool,
}

impl<E: Into<Error>> From<E> for Unproved {
    fn from(error: E) -> Self {
        let error = error.into();
        let left = ran_out(&error);
        Self { error, left }
    }
}

impl Unproved {
    fn note(self, outcome: &mut BodyOutcome) {
        outcome.checked_refusal = Some(self.error);
        outcome.proof_left = self.left;
    }
}

/// A file as it was read: its bodies as they are written, its graph, and what the
/// reader made of the bodies.
#[derive(Clone, Copy)]
struct Read<'a> {
    source: &'a TolerantFile,
    parsed: Option<&'a ParsedStep>,
    native: Option<&'a admission::TolerantImport>,
}

/// The source entity that declares a body.
fn entity_of(body: &TolerantBody) -> Option<crate::geometry_source::EntityId> {
    body.name.strip_prefix('#')?.parse().ok()
}

/// Refuses a body of which it is not sure what is material. No proof holds for one
/// whose faces could bound another body as well. A body that opening the file did not
/// look at, for the work or because it closes only once it is sewn, is looked at here as
/// it is about to be built.
fn sure(
    read: Read<'_>,
    index: usize,
    changed: Option<(&admission::TolerantImport, usize)>,
    dec: &mut Decider,
) -> Result<(), Unproved> {
    let body = &read.source.bodies[index];
    let (Some(parsed), Some(id)) = (read.parsed, entity_of(body)) else {
        return Ok(());
    };
    if let Some(side) = parsed.unsure_side(id) {
        return Err(side.refusal().into());
    }
    match changed.and_then(|(native, slot)| native.bodies()[slot].sided()) {
        Some(Err(side)) => return Err(side.refusal().into()),
        Some(Ok(())) => return Ok(()),
        None => {}
    }
    let solid = changed.map_or(body.declared_solid, |(native, slot)| {
        native.bodies()[slot].kind() == BodyKind::Solid
    });
    if !solid || !parsed.sides_unread(id) {
        return Ok(());
    }
    let scale = &read.source.mm_per_unit;
    let written;
    let built = match changed {
        Some((native, slot)) => native.bodies()[slot].definition(),
        None => {
            written = body.materialize(dec)?;
            written.as_ref()
        }
    };
    let angles = parsed.retained_body(id, scale).angles()?;
    let Some(sides) = super::edit::sides_of(built, parsed, scale, &angles, dec)? else {
        return Ok(());
    };
    if let Some(own) = sides.unsure {
        return Err(UnsureSide::of(built, own).refusal().into());
    }
    match sides.turns.iter().position(|turn| !turn.is_none()) {
        Some(face) => Err(ImportRefusal::NotSolid {
            detail: format!("face {}: {TURNED}", face_name(built, face)),
            refusal: None,
        }
        .into()),
        None => Ok(()),
    }
}

/// Why nothing is said of a body with a wrong mark that opening its file did not turn.
pub(super) const TURNED: &str =
    "the file marks it the wrong way round, and it was not put right while the file was opened";

/// Builds one body exactly, for no more than `share` where there is one.
fn build_exact(
    read: Read<'_>,
    index: usize,
    outcome: &BodyOutcome,
    step: &StepId,
    share: Option<u64>,
    dec: &mut Decider,
) -> Result<Exact, Unproved> {
    let build = |dec: &mut Decider| build_defined(read, index, outcome, step, dec);
    let Some(share) = share else {
        return build(dec);
    };
    let capped = capped_attempt(|| {
        cap_attempt(share);
        Ok(build(dec))
    });
    capped.unwrap_or_else(|_| {
        Err(Unproved {
            error: Refusal::new(
                "import.proof-left",
                "the body opens within its tolerance, and proving it exact takes longer than opening it",
            )
            .into(),
            left: true,
        })
    })
}

fn build_defined(
    read: Read<'_>,
    index: usize,
    outcome: &BodyOutcome,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Exact, Unproved> {
    let Read { source, native, .. } = read;
    let moved = outcome.changes.iter().filter_map(|change| match change {
        healing::HealingChange::CornerPlaced {
            distance_upper_mm, ..
        } => Rational::parse(distance_upper_mm).ok(),
        _ => None,
    });
    let scale = &source.mm_per_unit;
    let recorded = read.parsed.and_then(|parsed| parsed.recorded_moved(scale));
    if let Some(moved) = moved.chain(recorded).max() {
        // Its flats meet exactly now, which proves nothing of where the part has them.
        let far = moved.to_f64_nearest();
        return Err(Unproved {
            error: Refusal::new(
                "import.corner-off-its-flats",
                format!(
                    "the file writes a corner {far:.1e} mm from where its flats or its edges meet, so it does not say exactly what the body is"
                ),
            )
            .into(),
            left: false,
        });
    }
    let changed = read_otherwise(source, native, index, outcome);
    sure(read, index, changed, dec)?;
    let definition: StepFile = match changed {
        Some((native, slot)) => native.checked_definition(slot, dec)?,
        None => source.one_body(index, dec)?.definition(dec)?,
    };
    let mut model = Model::new();
    let built = crate::build::build_file_until(&mut model, &definition, Some(step), dec.deadline());
    // A deadline that passed while it built cannot publish the result.
    dec.check_deadline()?;
    let built = built.map_err(|refusal| {
        let mut unproved = Unproved::from(*refusal.error);
        unproved.left |= refusal.cut_short;
        unproved
    })?;
    let [built] = <[_; 1]>::try_from(built).map_err(|_| ImportRefusal::ResourceLimit)?;
    if current_operation_work().exhausted {
        return Err(ImportRefusal::ResourceLimit.into());
    }
    let approximate = changed.is_some() || !model.body(built.body).marks.is_empty();
    let faces = built.faces.as_deref().map(Arc::from).or_else(|| {
        let faces = || definition.named_faces().map(|(_, face)| face.clone());
        changed.map(|_| faces().collect())
    });
    Ok(Exact {
        model,
        built,
        faces,
        approximate,
    })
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
            let value = Rational::parse(text)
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
        let mut opened = open_prepared(step, parsed, source, angles, read_work_used, dec)?;
        for name in &controls.proved {
            let index = opened
                .source
                .bodies
                .iter()
                .position(|body| body.name == *name);
            // One that the caller's allowance does not reach stays within its tolerance.
            opened
                .prove(
                    index.ok_or_else(|| super::invalid("a proved body is not in the file"))?,
                    dec,
                )
                .ok();
        }
        Ok(opened)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fixtures::{BoxFixture, box_step};
    use catallax_numbers::with_operation_budget;

    fn open(source: &str, work: u64) -> OpenedStep {
        let bytes = source.as_bytes();
        with_operation_budget(work, || {
            open_step(
                bytes,
                &crate::sha256_hex(bytes),
                &StepId::new("source").unwrap(),
                ToleranceOptions::default(),
                &mut Decider::default(),
            )
            .unwrap()
        })
        .0
    }

    #[test]
    fn a_file_is_parsed_once_even_with_a_recorded_tolerance() {
        let source = box_step(BoxFixture::new(["2", "3", "4"]));
        let recorded = source.replace(
            "'synthetic'",
            "'catallax numerical approximate','catallax recorded tolerance;rounding_error_mm=0;recorded_tolerance_mm=0.000001'",
        );
        for source in [source, recorded] {
            let before = crate::part21::parse_count();
            let opened = open(&source, n::DEFAULT_WORK);
            assert!(matches!(opened.body(0), Some(BodyView::Certified { .. })));
            assert_eq!(crate::part21::parse_count() - before, 1);
        }
    }

    /// Making a body is part of the work of the request that asks for it first. One that
    /// cannot pay leaves nothing behind, and one that can does not pay twice.
    #[test]
    fn the_first_request_for_a_body_pays_for_it() {
        let text = include_str!("../../tests/fixtures/sides/plate-with-a-boss.step");
        let opened = open(text, n::DEFAULT_WORK);
        let ask = |work| {
            let ask = || opened.solid(0, &mut Decider::default()).map(|_| ());
            with_operation_budget(work, ask)
        };
        let (poor, _) = ask(1);
        assert_eq!(
            Refusal::from(poor.unwrap_err()).code,
            "numbers.operation-budget"
        );
        assert!(opened.bodies[0].solid.get().is_none());
        let (first, work) = ask(n::DEFAULT_WORK);
        first.unwrap();
        assert!(work.used > 1, "{work:?}");
        let (next, work) = ask(1);
        next.unwrap();
        assert_eq!(work.used, 0);
    }

    /// The copies of the edges are most of a body's cost, and only edits read them.
    #[test]
    fn a_reader_does_not_pay_for_the_copies_of_the_edges() {
        let text = include_str!("../../tests/fixtures/sides/plate-with-a-boss.step");
        let opened = open(text, n::DEFAULT_WORK);
        let dec = &mut Decider::default();
        let copies = |filled: &crate::tolerant::Filled| {
            let edges = filled.edges.iter().filter_map(|(_, edge)| *edge);
            let uses = edges.flat_map(|edge| filled.model.coedges_of_edge(edge));
            uses.filter(|id| filled.model.trace(*id).is_some()).count()
        };
        assert_eq!(copies(opened.solid(0, dec).unwrap()), 0);
        assert!(opened.bodies[0].followed.get().is_none());
        assert!(copies(opened.followed(0, dec).unwrap()) > 0);
    }

    /// What the marks of a body leave unsure is looked for once, however many steps ask,
    /// and none of them pays for it. A look that fails is made again.
    #[test]
    fn the_sides_of_a_body_are_looked_at_once() {
        let opened = open(&box_step(BoxFixture::new(["2", "3", "4"])), n::DEFAULT_WORK);
        let looks = std::cell::Cell::new(0);
        let look = || {
            looks.set(looks.get() + 1);
            let dec = &mut Decider::default();
            dec.charge_work(5)?;
            match looks.get() {
                1 => Err(Refusal::new("tolerant.test", "")),
                _ => Ok(Some("one face".to_owned())),
            }
        };
        assert!(opened.doubt(0, look).is_err());
        let (found, work) = with_operation_budget(1, || [0; 3].map(|_| opened.doubt(0, look)));
        for doubt in found {
            assert_eq!(doubt.unwrap().as_deref(), Some("one face"));
        }
        assert_eq!((looks.get(), work.used), (2, 0));
    }

    /// The same solid, opened with too little left to prove it, can be proved
    /// later, and is after a reopening.
    #[test]
    fn a_proof_that_was_left_is_made_when_it_is_asked_for() {
        let source = box_step(BoxFixture::new(["2", "3", "4"]));
        let whole = open(&source, n::DEFAULT_WORK);
        assert_eq!(whole.bodies()[0].tier(), Tier::ValidSolid);
        assert!(!whole.bodies()[0].proof_left());
        let read = whole.read_work_used() + whole.native_admission_work_used();
        let work = read + whole.checked_upgrade_work_used() / 2;
        let mut short = open(&source, work);
        assert_eq!(short.bodies()[0].tier(), Tier::TolerantSolid);
        assert!(matches!(short.body(0), Some(BodyView::Tolerant { .. })));
        assert!(short.bodies()[0].proof_left());
        assert!(short.bodies()[0].refusal().is_none());
        assert!(short.saved_controls().proved.is_empty());

        short.prove(0, &mut Decider::default()).unwrap();
        assert_eq!(short.bodies()[0].tier(), Tier::ValidSolid);
        assert!(matches!(short.body(0), Some(BodyView::Certified { .. })));
        let (controls, step) = (short.saved_controls(), StepId::new("source").unwrap());
        assert_eq!(controls.proved.len(), 1);
        let again = reopen(source.as_bytes(), &controls, &step, &mut Decider::default());
        assert_eq!(again.unwrap().saved_controls(), controls);
    }

    /// What was too much to look at while the file opened is looked at before a proof,
    /// so a body with a wrong mark is not proved as it is marked.
    #[test]
    fn a_body_that_nothing_has_looked_at_is_looked_at_before_it_is_proved() {
        let text = include_str!("../../tests/fixtures/sides/plate-with-a-boss.step");
        let start = text.find("ADVANCED_FACE").unwrap();
        let end = start + text[start..].find(';').unwrap() - 4;
        let other = [".T.", ".F."][usize::from(&text[end..end + 3] == ".T.")];
        let wrong = format!("{}{other}{}", &text[..end], &text[end + 3..]);
        // The body and the marks are both those of the one file, as they are when it was
        // too much to look at.
        let proved = |text: &str| {
            let dec = &mut Decider::default();
            let parsed = ParsedStep::from_graph(crate::part21::parse(text.as_bytes()).unwrap());
            let (mm_per_unit, declarations, _) = parsed.native_inventory(dec).unwrap();
            let id = declarations[0].entity;
            assert!(parsed.sides_unread(id));
            let angles = parsed.retained_body(id, &mm_per_unit).angles().unwrap();
            let options = ToleranceOptions::default();
            let retained = parsed.retained_body(id, &mm_per_unit);
            let body = TolerantBody::retained(&format!("#{id}"), true, retained, &options);
            let source = TolerantFile {
                source_sha256: String::new(),
                mm_per_unit,
                options,
                bodies: vec![body],
            };
            let step = StepId::new("source").unwrap();
            let mut opened =
                open_prepared(&step, Arc::new(parsed), Arc::new(source), angles, 0, dec).unwrap();
            let answer = opened.prove(0, dec);
            assert!(!opened.bodies()[0].proof_left());
            (answer, opened.bodies()[0].tier())
        };
        let (answer, tier) = proved(text);
        assert!(answer.is_ok(), "{answer:?}");
        assert_eq!(tier, Tier::ValidSolid);
        let (answer, tier) = proved(&wrong);
        assert_ne!(tier, Tier::ValidSolid);
        assert!(
            matches!(&answer, Err(Error::Source(ImportRefusal::NotSolid { detail, .. }))
                if detail.contains("the wrong way round")),
            "{answer:?}"
        );
    }

    /// A corner written off its flats goes where they meet, and the flats stay. The
    /// body is a plain box then, and says which corner its file has elsewhere. That it
    /// closes exactly does not make it the exact body.
    #[test]
    fn a_corner_off_its_flats_goes_where_they_meet() {
        let source = box_step(BoxFixture::new(["2", "3", "4"]));
        let corner = "(0.0,0.0,0.0)";
        let point = source
            .lines()
            .find(|line| line.ends_with(&format!("{corner});")));
        let (id, _) = point.expect("a corner").split_once('=').unwrap();
        let vertex = source
            .lines()
            .find(|line| line.contains("VERTEX_POINT(") && line.ends_with(&format!(",{id});")))
            .expect("its vertex");
        let off = source.replace(
            vertex,
            &format!(
                "#900=CARTESIAN_POINT('',(0.0017,0.0017,0.0017));\n{}",
                vertex.replace(&format!(",{id});"), ",#900);")
            ),
        );
        let opened = open(&off, n::DEFAULT_WORK);
        assert_eq!(opened.bodies()[0].tier(), Tier::TolerantSolid);
        assert!(!opened.bodies()[0].proof_left());
        let changes = opened.bodies()[0].changes();
        let moved = changes.iter().find_map(|change| match change {
            healing::HealingChange::CornerPlaced {
                distance_upper_mm, ..
            } => Some(Rational::parse(distance_upper_mm).unwrap()),
            _ => None,
        });
        let far = 0.0017 * 3f64.sqrt();
        let near = |x: f64| (x - far).abs() < 1e-9;
        assert!(near(moved.unwrap().to_f64_nearest()), "{changes:?}");
        // The three edges at the corner say so, and so the weight.
        let gaps = opened.gaps(0).unwrap().iter();
        let told = gaps.filter(|gap| gap.corner.is_some_and(|gap| near(gap.gap_mm)));
        assert_eq!(told.count(), 3);
        let dec = &mut Decider::default();
        let (weight, _) = crate::tolerant::edit::weigh_opened(&opened, 0, 1e-9, dec).unwrap();
        // The three faces at the corner may be off by that much, all over.
        let three = 2.0 * 3.0 + 3.0 * 4.0 + 2.0 * 4.0;
        assert!((weight.volume.value - 24.0).abs() < 1e-9);
        assert!((three * far..2.0 * three * far).contains(&weight.volume.error));
        let mut asked = opened.clone();
        let refused = asked.prove(0, dec).unwrap_err();
        assert!(format!("{refused:?}").contains("import.corner-off-its-flats"));
    }

    /// An edge written beside its faces says how far it is from each of them and
    /// where, and the file says how exact it means to be.
    #[test]
    fn a_body_says_how_far_its_edges_are_from_their_faces() {
        let source = box_step(BoxFixture::new(["2", "3", "4"]));
        let (_, unit) = source.split_once("GLOBAL_UNIT_ASSIGNED_CONTEXT((").unwrap();
        let unit = unit.split_once(')').unwrap().0;
        let line = source.lines().find(|line| line.contains("=LINE(")).unwrap();
        let (start, vector) = line.rsplit_once(',').unwrap();
        let (id, start) = start.split_once("=LINE('',").unwrap();
        let start = source
            .lines()
            .find(|line| line.starts_with(&format!("{start}=")))
            .and_then(|line| line.split_once(",(")?.1.strip_suffix("));"))
            .unwrap();
        let start: Vec<f64> = start.split(',').map(|x| x.parse().unwrap()).collect();
        let beside: Vec<String> = start.iter().map(|x| format!("{:?}", x + 0.002)).collect();
        let beside = beside.join(",");
        let off = source
            .replace(
                line,
                &format!(
                    "#900=CARTESIAN_POINT('',({beside}));\n\
                     #901=UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(0.005),{unit},'','');\n\
                     {id}=LINE('',#900,{vector}"
                ),
            )
            .replace(
                "GLOBAL_UNIT_ASSIGNED_CONTEXT(",
                "GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#901)) GLOBAL_UNIT_ASSIGNED_CONTEXT(",
            );
        let opened = open(&off, n::DEFAULT_WORK);
        assert_eq!(opened.stated_accuracy_mm(), Rational::parse("0.005").ok());
        let gaps = opened.gaps(0).expect("a body within a tolerance");
        assert_eq!(gaps.len(), 12);
        let near = |a: f64, b: f64| (a - b).abs() < 1e-9;
        let wide: Vec<_> = gaps
            .iter()
            .filter(|edge| edge.faces.iter().any(|face| face.widest.gap_mm > 1e-6))
            .collect();
        let [edge] = wide[..] else {
            panic!("{gaps:?}");
        };
        assert_eq!(edge.faces.len(), 2);
        for face in &edge.faces {
            assert!(near(face.widest.gap_mm, 0.002), "{face:?}");
            let at = face.widest.at_mm.iter().zip(&start);
            let across = at.filter(|(x, start)| near(**x, **start + 0.002));
            assert!(across.count() >= 2, "{face:?}");
        }
        assert!(near(edge.corner.unwrap().gap_mm, 0.002 * 2f64.sqrt()));
        assert!(open(&source, n::DEFAULT_WORK).gaps(0).is_none());
    }

    /// A wall whose two rims have no edge between them is saved with a cut from
    /// one to the other, for readers that want one loop. It takes nothing from the
    /// proof, wherever the rims start.
    #[test]
    fn a_solid_saved_before_its_proof_can_be_proved_after() {
        for corner in ["3.,0.,1.", "0.,3.,1."] {
            let source = format!(
                "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION((''),'2;1');\nFILE_NAME('','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n\
#1=(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.));
#2=(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));
#3=(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());
#4=(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNIT_ASSIGNED_CONTEXT((#1,#2,#3))REPRESENTATION_CONTEXT('',''));
#5=CARTESIAN_POINT('',(0.,0.,0.));
#6=CARTESIAN_POINT('',(0.,0.,1.));
#7=DIRECTION('',(0.,0.,1.));
#8=DIRECTION('',(1.,0.,0.));
#9=AXIS2_PLACEMENT_3D('',#5,#7,#8);
#10=AXIS2_PLACEMENT_3D('',#6,#7,#8);
#11=PLANE('',#9);
#12=PLANE('',#10);
#13=CONICAL_SURFACE('',#9,2.,0.7853981634);
#14=CIRCLE('',#9,2.);
#15=CIRCLE('',#10,3.);
#16=CARTESIAN_POINT('',(2.,0.,0.));
#17=CARTESIAN_POINT('',({corner}));
#18=VERTEX_POINT('',#16);
#19=VERTEX_POINT('',#17);
#20=EDGE_CURVE('',#18,#18,#14,.T.);
#21=EDGE_CURVE('',#19,#19,#15,.T.);
#22=ORIENTED_EDGE('',*,*,#20,.F.);
#23=ORIENTED_EDGE('',*,*,#21,.T.);
#24=ORIENTED_EDGE('',*,*,#20,.T.);
#25=ORIENTED_EDGE('',*,*,#21,.F.);
#26=EDGE_LOOP('',(#22));
#27=EDGE_LOOP('',(#23));
#28=EDGE_LOOP('',(#24));
#29=EDGE_LOOP('',(#25));
#30=FACE_OUTER_BOUND('',#26,.T.);
#31=FACE_OUTER_BOUND('',#27,.T.);
#32=FACE_OUTER_BOUND('',#28,.T.);
#33=FACE_BOUND('',#29,.T.);
#34=ADVANCED_FACE('',(#30),#11,.F.);
#35=ADVANCED_FACE('',(#31),#12,.T.);
#36=ADVANCED_FACE('',(#32,#33),#13,.T.);
#37=CLOSED_SHELL('',(#34,#35,#36));
#38=MANIFOLD_SOLID_BREP('',#37);
#39=ADVANCED_BREP_SHAPE_REPRESENTATION('',(#38),#4);
ENDSEC;
END-ISO-10303-21;
"
            );
            let whole = open(&source, n::DEFAULT_WORK);
            let read = whole.read_work_used() + whole.native_admission_work_used();
            let short = open(&source, read + whole.checked_upgrade_work_used() / 2);
            assert_eq!(short.bodies()[0].tier(), Tier::TolerantSolid);
            assert!(short.bodies()[0].proof_left());
            let saved = super::super::edit::write_opened(&short, 0, &mut Decider::default());
            let text = String::from_utf8(saved.unwrap().bytes).unwrap();
            assert!(text.contains("SEAM_CURVE"));
            let mut again = open(&text, n::DEFAULT_WORK);
            if again.bodies()[0].proof_left() {
                again.prove(0, &mut Decider::default()).unwrap();
            }
            assert_ne!(
                again.bodies()[0].tier(),
                Tier::TolerantSolid,
                "{:?}",
                again.bodies()[0]
            );
        }
    }
}
