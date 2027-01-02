//! What each body of a file opens as.
//!
//! There is one way through, and each step only improves on the one before it:
//!
//! 1. The reader ([`super::reading`]) takes every body once, in binary64, and measures
//!    how far its edges and corners are from its faces. It costs a little for
//!    each edge, whatever the shape.
//! 2. The exact build ([`crate::build`]) takes the body as the reader holds it and
//!    proves it, as written or with its surfaces fitted to each other. An opening
//!    lets it take about what drawing the body will, and no more. That is enough
//!    for most bodies.
//! 3. A body that is not exact is written to the one solid model with what the reader
//!    measured. It can be shown, measured, edited and written like any other.
//!
//! Nothing is kept of the reader's own form of a body. Where it is needed again, the
//! reader reads that one body again.
//!
//! [`OpenedStep::prove`] is the second step without the limit, for a caller whose
//! user asks for the exact body.

use catallax_numbers::{
    Decider, Rational, Refusal, beside_the_allowance, cap_attempt, capped_attempt,
    current_operation_work, operation_budget_active, optional_work, optional_work_leaving,
};
use catallax_recipe::{Pose, StepId};
use catallax_topology::{BodyId, BodyKind, Model, numerical as n};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::{Arc, Mutex, OnceLock, PoisonError};

use super::filled::{Asked, Filled};
pub use super::gaps::{EdgeGap, FaceGap, Gap};
use super::reading::{self, FileSource, Found, Part, Reading, Stage};
use super::{Change, Declaration, DeclaredFile, Error, ToleranceOptions, repair};
use crate::geometry_source::{
    AngleUnit, Holders, ParsedStep, UnsureSide, face_name, reaches_far, way_home,
};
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
    /// A solid or a sheet within the tolerances that the reader measured.
    Tolerant,
}

/// One source body; all identities remain scoped to the file's immutable hash.
#[derive(Clone, Debug)]
pub struct BodyOutcome {
    tier: Tier,
    approximate: bool,
    storage: Storage,
    refusal: Option<Error>,
    checked_refusal: Option<Error>,
    first_blocker: Option<Stage>,
    proof_left: bool,
    changes: Vec<Change>,
    /// What the reader found of the body, where it could read it.
    found: Option<Arc<Found>>,
    repaired_faces: Option<Arc<[crate::Face]>>,
    /// The body in the one solid model. Opening the file writes it for a body that is not
    /// exact, and for any other it is written once somebody has asked for it.
    solid: OnceLock<Arc<Filled>>,
    /// The same with a copy of every edge on each of its faces, for edits.
    followed: OnceLock<Arc<Filled>>,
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
            found: None,
            repaired_faces: None,
            solid: OnceLock::new(),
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
    pub fn first_blocker(&self) -> Option<Stage> {
        self.first_blocker
    }
    /// What the reader changed in how the file's faces meet, so that they make a
    /// solid or a sheet: edges sewn, a hollow told apart, a face left out. An
    /// application must tell its user of a face that was left out.
    pub fn changes(&self) -> &[Change] {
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
    /// Takes over what the reader made of the body.
    fn read(&mut self, part: &Part) {
        self.changes = part.changes.clone();
        self.found = Some(Arc::clone(&part.found));
    }
    /// Keeps the body within the tolerances found, where it did not come out exact.
    fn within_tolerance(&mut self) {
        if let (Storage::Source, Some(found)) = (&self.storage, &self.found) {
            self.tier = match found.kind() {
                BodyKind::Surface => Tier::SurfaceBody,
                _ => Tier::TolerantSolid,
            };
            self.storage = Storage::Tolerant;
        }
    }
    /// Whether the reader does not take the body as the file wrote it: it may have joined,
    /// split, moved or turned round something, and it takes closed shells for a solid
    /// whatever the file declares. What goes on from the body goes on from the reader's.
    fn otherwise(&self, declared: &Declaration) -> bool {
        let closed = self.found.as_ref().is_some_and(|found| found.closed);
        !self.changes.is_empty() || closed && !declared.declared_solid
    }
}

/// All readable bodies, including siblings of a solid which could not close. A
/// clone shares the geometry, so it costs little.
#[derive(Clone, Debug)]
pub struct OpenedStep {
    file: FileSource,
    bodies: Vec<BodyOutcome>,
    read_work_used: u64,
    native_admission_work_used: u64,
    checked_upgrade_work_used: u64,
    /// The products of the file, once a body's name has been looked up.
    products: OnceLock<crate::assembly::Tree>,
    /// The solids whose faces this opening proved not to cross.
    proved: Vec<crate::intersect::Proved>,
    step: StepId,
    /// The bodies made exact since.
    asked: std::collections::BTreeSet<usize>,
    /// What was asked of its bodies before.
    told: Arc<Mutex<BTreeMap<usize, Told>>>,
    /// The file brought home, for bodies that stand far off.
    homes: Arc<Homes>,
    /// [`Self::stated_accuracy_mm`], once it was looked for: finding it reads every entity
    /// of the file, and each body's weight asks for it.
    stated: Arc<OnceLock<Option<Rational>>>,
}

/// What was taken off a far body, in millimetres, and its file as it opens there.
type Home = ([f64; 3], Arc<OpenedStep>);

/// Each far body brought near the origin, in a file of its own.
#[derive(Debug, Default)]
struct Homes {
    /// What holds what in the file, where anything of it is far off at all.
    far: OnceLock<Option<Holders>>,
    /// Each far body, by its place in this file.
    near: Mutex<BTreeMap<usize, Arc<OpenedStep>>>,
}

/// What was worked out of one body, each with the work that it took. Whoever asks again
/// is charged the same, so that no answer hangs on what was asked before.
#[derive(Clone, Debug, Default)]
struct Told {
    /// Why it is not sure on which side of a face its material is, if it is not.
    unsure: Option<(u64, Option<String>)>,
    /// What it weighs with the names of its faces, for one accuracy.
    weight: Option<(u64, f64, Arc<Weighed>)>,
    /// Whether the copies of its edges on its faces were made, paid for and let go.
    followed: bool,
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
    /// On success [`Self::exact`] gives the body. On a refusal the body stays as it was. Where `proof_left` still holds after one, a larger allowance
    /// may do it.
    pub fn prove(&mut self, index: usize, dec: &mut Decider) -> Result<(), Error> {
        let Some(outcome) = self.bodies.get(index) else {
            return Err(super::invalid("the file has no such body"));
        };
        if matches!(outcome.storage, Storage::Certified { .. }) {
            self.asked.insert(index);
            return Ok(());
        }
        // A refusal that opening the file came to stands, and is not asked for again.
        let told = (!outcome.proof_left)
            .then(|| outcome.checked_refusal.clone())
            .flatten();
        self.told = Arc::default();
        guarded(|| {
            let _verdicts = crate::intersect::verdict_scope();
            crate::intersect::trust(&self.proved);
            let outcome = &mut self.bodies[index];
            let built = match &told {
                Some(refusal) => Err(Unproved {
                    error: refusal.clone(),
                    left: false,
                }),
                None => build_exact(&self.file, None, index, outcome, &self.step, None, dec),
            };
            let refusal = match built {
                Ok(exact) => {
                    exact.replace(outcome);
                    None
                }
                // A file may store plain shapes as freeform ones, which an exact build
                // does not take. With each written plain the body is built once more.
                Err(unproved) => match made_plain(&self.file, index, outcome, &self.step, dec)? {
                    Some(exact) => {
                        exact.replace(outcome);
                        None
                    }
                    None => {
                        let error = unproved.error.clone();
                        if told.is_none() {
                            unproved.note(outcome);
                        }
                        Some(error)
                    }
                },
            };
            if refusal.is_none() {
                self.asked.insert(index);
            }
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

    /// A file that an edit wrote, or one body of a file, as the reader read it. Nothing is
    /// proved of it.
    pub(super) fn of_reading(file: &FileSource, reading: &Reading, dec: &mut Decider) -> Self {
        let step = StepId::new("part").expect("a step name");
        let mut opened = Self::unread(file.clone(), step);
        for part in &reading.parts {
            opened.bodies[part.index].read(part);
        }
        // What asked for the file has work of its own to do with it.
        let kept = catallax_numbers::operation_work_left().unwrap_or(0) / 2;
        optional_work_leaving(kept, || {
            write_solids(file, reading, &mut opened.bodies, dec);
        });
        for outcome in &mut opened.bodies {
            outcome.within_tolerance();
        }
        opened.without_guesses()
    }
    /// A file of which no body has been looked at.
    fn unread(file: FileSource, step: StepId) -> Self {
        let bodies = file.declared.bodies.iter();
        Self {
            bodies: bodies.map(|_| BodyOutcome::retained()).collect(),
            file,
            read_work_used: 0,
            native_admission_work_used: 0,
            checked_upgrade_work_used: 0,
            products: OnceLock::new(),
            proved: Vec::new(),
            step,
            asked: Default::default(),
            told: Arc::default(),
            homes: Arc::default(),
            stated: Arc::default(),
        }
    }
    /// A body that stands so far off that binary64 cannot hold what is asked of it
    /// ([`crate::geometry_source::FAR_MM`]), brought home: what was taken off it, in
    /// millimetres, and a file of that body alone as it opens there. Moved on its own
    /// numbers by a whole number of millimetres, it is the same body, and all that is read
    /// of it there is read as near the origin. `None` for a body that stands near it.
    ///
    /// Opening it is work that opening this file did once for the body, and is not charged
    /// again: the deadline still stops it.
    pub(super) fn home(&self, index: usize, dec: &mut Decider) -> Result<Option<Home>, Refusal> {
        let (parsed, scale) = (&self.file.parsed, self.source().mm_per_unit());
        let holders = self.homes.far.get_or_init(|| {
            let ends = parsed.corner_box(None);
            let far = ends.is_some_and(|ends| reaches_far(ends, scale.to_f64_nearest()));
            far.then(|| parsed.holders())
        });
        let Some(holders) = holders else {
            return Ok(None);
        };
        let body = self.source().bodies.get(index).and_then(entity_of);
        let off = body.and_then(|body| {
            let ends = parsed.corner_box(Some(body))?;
            Some((body, way_home(ends, scale)?))
        });
        let Some((body, off)) = off else {
            return Ok(None);
        };
        let taken = off.map(|x| x as f64);
        let near = |homes: &Homes| {
            let near = homes.near.lock().unwrap_or_else(PoisonError::into_inner);
            near.get(&index).cloned()
        };
        if let Some(near) = near(&self.homes) {
            return Ok(Some((taken, near)));
        }
        let moved = beside_the_allowance(|| {
            let moved = parsed.body_brought(body, off, holders, scale, dec)?;
            let options = self.file.declared.options.clone();
            let file = reading::prepare_parsed(moved, options, &Pose::identity(), dec)?;
            open_prepared(&self.step, file, 0, dec)
        })
        .map_err(Refusal::from)?;
        let mut all = self
            .homes
            .near
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        let near = all.entry(index).or_insert_with(|| Arc::new(moved));
        Ok(Some((taken, Arc::clone(near))))
    }

    /// The bodies as the file declares them, before any repair.
    pub fn source(&self) -> &DeclaredFile {
        &self.file.declared
    }
    /// Original geometry, units and occurrence graph.
    pub fn parsed_source(&self) -> &ParsedStep {
        &self.file.parsed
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
        let id = entity_of(self.source().bodies.get(index)?)?;
        self.parsed_source().unsure_side(id)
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
    fn sewn(&self, index: usize) -> Option<&repair::Sided> {
        self.found(index)?.sided.as_ref()
    }
    /// Takes a body for surfaces where nothing says for sure what is material.
    fn without_guesses(mut self) -> Self {
        for index in 0..self.bodies.len() {
            if !matches!(self.bodies[index].storage, Storage::Tolerant) {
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
        let body = self.source().bodies.get(index);
        self.sewn(index).is_none()
            && body
                .and_then(entity_of)
                .is_some_and(|id| self.parsed_source().sides_unread(id))
    }
    /// The faces of a body that the file marks the wrong way round. They were turned as
    /// they lie before anything was read from them.
    pub fn turned_faces(&self, index: usize) -> &[crate::geometry_source::TurnedFace] {
        let body = self.source().bodies.get(index);
        body.and_then(entity_of)
            .map_or(&[], |id| self.parsed_source().turned_faces(id))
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
    /// How far the edges of a body are from its faces, as the opening or the step that
    /// made the body measured it, in the order of the body's edges. `None` for an
    /// exact body and for loose surfaces. It measures nothing.
    ///
    /// A gap is the widest over the whole edge. It is not the tolerance that is
    /// stored for the edge, which allows for the face and for what lies between the
    /// places looked at, nor one that a file states.
    pub fn gaps(&self, index: usize) -> Option<&[EdgeGap]> {
        self.within(index)?.gaps.as_deref()
    }
    /// What the reader found of a body.
    pub(super) fn found(&self, index: usize) -> Option<&Found> {
        self.bodies.get(index)?.found.as_deref()
    }
    /// [`Self::found`] of a body that is held within a tolerance.
    fn within(&self, index: usize) -> Option<&Found> {
        let tolerant = matches!(self.bodies.get(index)?.storage, Storage::Tolerant);
        self.found(index).filter(|_| tolerant)
    }
    /// Whether a body is a solid or a sheet. `None` for loose surfaces.
    pub(crate) fn kind(&self, index: usize) -> Option<BodyKind> {
        match self.exact(index) {
            Some((model, body)) => Some(model.body(body).kind),
            None => Some(self.within(index)?.kind()),
        }
    }
    /// The largest tolerance of a body that is held within one.
    pub(crate) fn known_mm(&self, index: usize) -> Option<&Rational> {
        Some(&self.within(index)?.widest_mm)
    }
    /// How far a corner of any body was moved at most, in the file's own unit, for the note
    /// of a file that is written from this one.
    fn moved_note(&self) -> Option<f64> {
        let found = self.bodies.iter().filter_map(|body| body.found.as_deref());
        let moved = found.map(|found| &found.moved_mm).max()?;
        let moved = (moved / self.source().mm_per_unit()).to_f64_nearest();
        (moved > 0.0).then_some(moved)
    }
    /// The accuracy that the file states for its own lengths, in millimetres: the
    /// largest uncertainty of its 3D contexts. `None` where it states none.
    pub fn stated_accuracy_mm(&self) -> Option<Rational> {
        let stated = || self.parsed_source().stated_accuracy_mm();
        self.stated.get_or_init(stated).clone()
    }
    /// Gives the bodies what a step measured of them.
    pub(super) fn set_gaps(&mut self, gaps: Vec<Vec<EdgeGap>>) {
        for (body, gaps) in self.bodies.iter_mut().zip(gaps) {
            if let Some(found) = &mut body.found {
                Arc::make_mut(found).gaps = Some(gaps);
            }
        }
    }
    /// The faces of a body as the reader has them, where it does not take the body as the
    /// file wrote it.
    pub(crate) fn faces_as_read(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<Option<StepFile>, Error> {
        if !self.bodies[index].otherwise(&self.source().bodies[index]) {
            return Ok(None);
        }
        let part = self.file.read_one(index, dec)?;
        self.file.definition(&part, dec).map(Some)
    }
    pub(crate) fn repaired_faces(&self, index: usize) -> Option<&Arc<[crate::Face]>> {
        self.bodies.get(index)?.repaired_faces()
    }
    /// What to save to open the file again: which file, and how it was read. [`reopen`]
    /// reads the bodies anew.
    pub fn saved_controls(&self) -> super::ToleranceRecord {
        super::ToleranceRecord {
            pose: self.parsed_source().pose().cloned(),
            proved: self
                .asked
                .iter()
                .map(|&index| self.source().bodies[index].name.clone())
                .collect(),
            ..self.source().record()
        }
    }
    /// One body as the one solid model holds it, by the file's own geometry. A body that is
    /// not exact is written as its file is opened. An exact one is written when it is first
    /// asked for, and so is one that the opening had no work left for: the request that has
    /// it written pays for it.
    ///
    /// Its tolerances are those found when the file was opened. An edge has no copy on
    /// its faces, but where only a copy tells which part of a surface is meant.
    pub fn solid(&self, index: usize, dec: &mut Decider) -> Result<&Filled, Error> {
        let body = &self.bodies[index];
        if let Some(solid) = body.solid.get() {
            return Ok(solid);
        }
        let stated = self.file.stated();
        let asked = Asked {
            stated: stated.as_ref(),
            ..OPENED
        };
        let declared = &self.source().bodies[index];
        let made = if matches!(body.storage, Storage::Tolerant) || body.otherwise(declared) {
            let part = self.file.read_one(index, dec)?;
            self.file.fill(&part.draft, asked, dec)?
        } else {
            let draft = declared.draft(&self.source().options, dec)?;
            self.file.fill(&draft, asked, dec)?
        };
        Ok(body.solid.get_or_init(|| Arc::new(made)))
    }

    /// [`Self::solid`] for an edit, which needs each edge's copy on its faces and the gap
    /// between the two. The copies take most of the time and the room.
    pub fn followed(&self, index: usize, dec: &mut Decider) -> Result<&Filled, Error> {
        let kept = &self.bodies[index].followed;
        if let Some(solid) = kept.get() {
            return Ok(solid);
        }
        let paid = self.told(index, |told| told.followed);
        let made = if paid {
            beside_the_allowance(|| self.follow(index, dec))?
        } else {
            self.follow(index, dec)?
        };
        Ok(kept.get_or_init(|| Arc::new(made)))
    }

    /// [`Self::followed`] for one who reads the body once and keeps nothing of it. The
    /// copies of a large body's edges on its faces are large, and once its weight is known
    /// they are needed no more. Whoever asks for them later has them made again, and is
    /// not charged for what was paid for here.
    pub(super) fn followed_once(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<Arc<Filled>, Error> {
        if let Some(solid) = self.bodies[index].followed.get() {
            return Ok(Arc::clone(solid));
        }
        let made = self.follow(index, dec)?;
        self.told(index, |told| told.followed = true);
        Ok(Arc::new(made))
    }

    fn follow(&self, index: usize, dec: &mut Decider) -> Result<Filled, Error> {
        let solid = self.solid(index, dec)?;
        solid.followed(self.file.stated().as_ref(), dec)
    }

    /// The model a body was built and proved exactly in, and where in it. `None` for a
    /// body that is not exact. [`Self::solid`] gives any body.
    pub fn exact(&self, index: usize) -> Option<(&Model, BodyId)> {
        match &self.bodies.get(index)?.storage {
            Storage::Certified { model, body } => Some((model, *body)),
            Storage::Tolerant | Storage::Source => None,
        }
    }

    /// The name of the product that a solid of the file is the shape of. Finding that reads
    /// the whole file, however small the body, so it is done once.
    pub(super) fn product_of(&self, solid: u64, dec: &mut Decider) -> Option<String> {
        let parsed = self.parsed_source();
        let products = (self.products).get_or_init(|| crate::assembly::Tree::read(parsed, dec));
        products.product_of(parsed.source_graph(), solid)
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

/// Opens every body of an IGES file the way [`open_step`] opens a STEP file:
/// its solids and surface models are written as STEP text and opened within
/// the measured tolerances, and the IGES file's own resolution is the stated
/// accuracy. The bytes must hash to `expected_sha256`. The returned opening
/// belongs to the written STEP text, and its body order is the IGES file's
/// solids followed by its surface models.
pub fn open_iges(
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    let actual = crate::sha256_hex(bytes);
    if actual != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.into(),
            actual,
        }
        .into());
    }
    let written = crate::iges_bodies_as_step(bytes)?;
    let sha = crate::sha256_hex(&written);
    open_step(&written, &sha, step, options, dec)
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
        let open = || {
            let before = current_operation_work().used;
            let file = reading::prepare_placed(bytes, expected_sha256, options, pose, dec)?;
            let read_work_used = current_operation_work().used.saturating_sub(before);
            open_prepared(step, file, read_work_used, dec)
        };
        // A file this large costs more to open than a request may spend on all it does,
        // and what opening takes is bounded by the file itself. It is opened beside the
        // allowance, which the steps on its bodies then have whole. The deadline and a
        // cancel still stop it.
        if bytes.len() > LARGE_FILE {
            beside_the_allowance(open)
        } else {
            open()
        }
    })
}

/// The size in bytes past which a file is opened beside the request's allowance.
const LARGE_FILE: usize = 20_000_000;

/// A file that fails an internal check is refused, and the caller keeps running.
fn guarded<T>(run: impl FnOnce() -> Result<T, Error>) -> Result<T, Error> {
    catallax_numbers::guard(run).unwrap_or_else(|fault| Err(fault.into()))
}

/// How opening a file writes a body to the model.
const OPENED: Asked<'static> = Asked {
    as_listed: false,
    ..Asked::DRAWN
};

fn open_prepared(
    step: &StepId,
    file: FileSource,
    read_work_used: u64,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    let _verdicts = crate::intersect::verdict_scope();
    let mut opened = OpenedStep::unread(file, step.clone());
    let (file, bodies) = (&opened.file, &mut opened.bodies);
    dec.charge_work(bodies.len() as u64 + 1)?;
    let before = current_operation_work().used;
    let reading = reading::read(file, &vec![true; bodies.len()], dec)?;
    dec.check_deadline_if_set()?;
    let reading_work = current_operation_work().used.saturating_sub(before);
    for part in &reading.parts {
        bodies[part.index].read(part);
    }
    let before = current_operation_work().used;
    let mut more = || {
        // A file whose solids cannot be written any more is of no use, and writing them
        // costs less than reading them did. It costs least now, with the reading at hand.
        optional_work_leaving(reading_work, || {
            make_exact(file, &reading, bodies, step, dec);
        });
        optional_work(|| write_solids(file, &reading, bodies, dec));
    };
    if operation_budget_active() {
        more();
    } else {
        let reservation = catallax_numbers::OperationAllowance::reserve(n::DEFAULT_WORK)?;
        reservation.run(more);
    }
    for (index, outcome) in bodies.iter_mut().enumerate() {
        outcome.within_tolerance();
        if let (Storage::Source, Some(failure)) = (&outcome.storage, reading.failures.get(&index)) {
            outcome.refusal = Some(failure.error.clone());
            outcome.first_blocker = Some(failure.stage);
        }
    }
    opened.read_work_used = read_work_used;
    opened.native_admission_work_used = reading_work;
    opened.checked_upgrade_work_used = current_operation_work().used.saturating_sub(before);
    opened.proved = crate::intersect::passed();
    Ok(opened.without_guesses())
}

/// Writes each body that is not exact to the one solid model, as far as the work and the
/// time go. One that is left out is read again once somebody asks for it, and whoever asks
/// is told why a body cannot be written.
fn write_solids(
    file: &FileSource,
    reading: &Reading,
    bodies: &mut [BodyOutcome],
    dec: &mut Decider,
) {
    let stated = file.stated();
    let asked = Asked {
        stated: stated.as_ref(),
        ..OPENED
    };
    for part in &reading.parts {
        let outcome = &mut bodies[part.index];
        if matches!(outcome.storage, Storage::Certified { .. }) {
            continue;
        }
        if current_operation_work().exhausted || dec.check_deadline().is_err() {
            return;
        }
        if let Ok(solid) = file.fill(&part.draft, asked, dec) {
            outcome.solid = OnceLock::from(Arc::new(solid));
        }
    }
}

/// Builds each body exactly where that takes little, those with the fewest edges
/// first, so that a costly body takes nothing from the others wherever its file
/// puts it. A body that is not exact by then is left as it is.
fn make_exact(
    file: &FileSource,
    reading: &Reading,
    bodies: &mut [BodyOutcome],
    step: &StepId,
    dec: &mut Decider,
) {
    let mut parts: Vec<Option<&Part>> = vec![None; bodies.len()];
    for part in &reading.parts {
        parts[part.index] = Some(part);
    }
    let mut order: Vec<usize> = (0..bodies.len()).collect();
    order.sort_by_key(|&index| parts[index].map_or(usize::MAX, |part| part.edges));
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
        let part = parts[index];
        let size = OPENING_SHARE_OF_EDGE * part.map_or(0, |part| part.edges) as u64;
        let share = (OPENING_SHARE + size).min(left);
        let outcome = &mut bodies[index];
        match build_exact(file, part, index, outcome, step, Some(share), dec) {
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
        // An exact body is on its own faces. Its solid was within the tolerance.
        if let Some(found) = &mut outcome.found {
            Arc::make_mut(found).gaps = None;
        }
        outcome.solid = OnceLock::new();
        outcome.followed = OnceLock::new();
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

/// The source entity that declares a body.
fn entity_of(body: &Declaration) -> Option<crate::geometry_source::EntityId> {
    body.name.strip_prefix('#')?.parse().ok()
}

/// Refuses a body of which it is not sure what is material. No proof holds for one
/// whose faces could bound another body as well. A body that opening the file did not
/// look at, for the work or because it closes only once it is sewn, is looked at here as
/// it is about to be built.
fn sure(
    file: &FileSource,
    index: usize,
    changed: Option<&Part>,
    dec: &mut Decider,
) -> Result<(), Unproved> {
    let (body, parsed) = (&file.declared.bodies[index], &file.parsed);
    let Some(id) = entity_of(body) else {
        return Ok(());
    };
    if let Some(side) = parsed.unsure_side(id) {
        return Err(side.refusal().into());
    }
    match changed.and_then(|part| part.found.sided.as_ref()) {
        Some(Err(side)) => return Err(side.refusal().into()),
        Some(Ok(())) => return Ok(()),
        None => {}
    }
    let solid = changed.map_or(body.declared_solid, |part| part.found.closed);
    if !solid || !parsed.sides_unread(id) {
        return Ok(());
    }
    let written;
    let built = match changed {
        Some(part) => &part.draft,
        None => {
            written = body.draft(&file.declared.options, dec)?;
            &written
        }
    };
    let scale = &file.declared.mm_per_unit;
    let Some(sides) = super::edit::sides_of(built, parsed, scale, &file.angles, dec)? else {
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

/// The body built exactly with its splines that are plain shapes written as those,
/// or `None` where it has none such or is not built so either.
fn made_plain(
    file: &FileSource,
    index: usize,
    outcome: &BodyOutcome,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<Exact>, Error> {
    let declared = &file.declared;
    let Some(body) = declared.bodies.get(index).and_then(entity_of) else {
        return Ok(None);
    };
    let radians = matches!(file.angles, AngleUnit::Radians);
    // What is not read or not built so leaves the refusal the body has. A cancel or
    // an empty allowance is the request's.
    let built = (|| {
        let plain = file
            .parsed
            .with_plain_shapes(body, &declared.mm_per_unit, radians, dec)?;
        let Some(plain) = plain else {
            return Ok(None);
        };
        let options = declared.options.clone();
        let again = reading::prepare_parsed(plain, options, &Pose::identity(), dec)?;
        let built = build_exact(&again, None, 0, outcome, step, None, dec);
        built.map(Some).map_err(|unproved| unproved.error)
    })();
    built.or_else(|error| {
        if super::native::control(&error) {
            Err(error)
        } else {
            Ok(None)
        }
    })
}

/// Builds one body exactly, for no more than `share` where there is one. `part` is what
/// the reader has of it, where that is still at hand.
fn build_exact(
    file: &FileSource,
    part: Option<&Part>,
    index: usize,
    outcome: &BodyOutcome,
    step: &StepId,
    share: Option<u64>,
    dec: &mut Decider,
) -> Result<Exact, Unproved> {
    let build = |dec: &mut Decider| build_defined(file, part, index, outcome, step, dec);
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
    file: &FileSource,
    part: Option<&Part>,
    index: usize,
    outcome: &BodyOutcome,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Exact, Unproved> {
    let moved = outcome.changes.iter().filter_map(|change| match change {
        Change::CornerPlaced {
            distance_upper_mm, ..
        } => Rational::parse(distance_upper_mm).ok(),
        _ => None,
    });
    let declared = &file.declared;
    let recorded = file.parsed.recorded_moved(&declared.mm_per_unit);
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
    let again;
    let changed = match part {
        _ if !outcome.otherwise(&declared.bodies[index]) => None,
        Some(part) => Some(part),
        None => {
            again = file.read_one(index, dec)?;
            Some(&again)
        }
    };
    sure(file, index, changed, dec)?;
    let definition: StepFile = match changed {
        Some(part) => file.exact_definition(part, dec)?,
        None => declared.exact_definition(index, dec)?,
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

/// Opens a file again as [`OpenedStep::saved_controls`] says it was opened. Another file, or
/// one that was changed, is refused.
pub fn reopen(
    bytes: &[u8],
    controls: &super::ToleranceRecord,
    step: &StepId,
    dec: &mut Decider,
) -> Result<OpenedStep, Error> {
    guarded(|| {
        let before = current_operation_work().used;
        super::charge_record(controls, dec)?;
        if controls.format != super::RECORD_FORMAT {
            return Err(super::invalid("unsupported tolerance record format"));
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
        let file = reading::prepare_placed(bytes, &controls.source_sha256, options, &pose, dec)?;
        let source = &file.declared;
        if source.bodies.len() != controls.bodies.len()
            || source
                .bodies
                .iter()
                .zip(&controls.bodies)
                .any(|(body, saved)| body.name != saved.name)
        {
            return Err(super::invalid(
                "saved source controls differ from the immutable source inventory",
            ));
        }
        let read_work_used = current_operation_work().used.saturating_sub(before);
        let mut opened = open_prepared(step, file, read_work_used, dec)?;
        for name in &controls.proved {
            let index = opened
                .source()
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
            assert!(opened.exact(0).is_some());
            assert_eq!(crate::part21::parse_count() - before, 1);
        }
    }

    /// Opening a file writes its bodies as far as its work goes. Any other is part of the work
    /// of the request that asks for it first. One that cannot pay leaves nothing behind, and
    /// one that can does not pay twice.
    #[test]
    fn the_first_request_for_a_body_pays_for_it() {
        let text = include_str!("../../tests/fixtures/sides/plate-with-a-boss.step");
        let whole = open(text, n::DEFAULT_WORK);
        assert!(whole.exact(0).is_some());
        let read = whole.read_work_used() + whole.native_admission_work_used();
        let short = open(text, read + 50);
        assert!(short.exact(0).is_none() && short.gaps(0).is_some());
        for opened in [whole, short] {
            let ask = |work| {
                let ask = || opened.solid(0, &mut Decider::default()).map(|_| ());
                with_operation_budget(work, ask)
            };
            let (poor, work) = ask(1);
            assert!(poor.is_err() && work.exhausted, "{poor:?}");
            assert!(opened.bodies[0].solid.get().is_none());
            let (first, work) = ask(n::DEFAULT_WORK);
            first.unwrap();
            assert!(work.used > 1, "{work:?}");
            let (next, work) = ask(1);
            next.unwrap();
            assert_eq!(work.used, 0);
        }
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
        assert!(short.gaps(0).is_some());
        assert!(short.bodies()[0].proof_left());
        assert!(short.bodies()[0].refusal().is_none());
        assert!(short.saved_controls().proved.is_empty());

        short.prove(0, &mut Decider::default()).unwrap();
        assert_eq!(short.bodies()[0].tier(), Tier::ValidSolid);
        assert!(short.exact(0).is_some());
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
            let body = Declaration {
                name: format!("#{id}"),
                declared_solid: true,
                source: parsed.retained_body(id, &mm_per_unit),
            };
            let source = DeclaredFile {
                source_sha256: String::new(),
                mm_per_unit,
                options,
                bodies: vec![body],
            };
            let file = FileSource {
                parsed: Arc::new(parsed),
                declared: Arc::new(source),
                angles,
            };
            let step = StepId::new("source").unwrap();
            let mut opened = open_prepared(&step, file, 0, dec).unwrap();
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
            Change::CornerPlaced {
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
        // Opening the file wrote it, as it is not exact.
        assert!(opened.bodies[0].solid.get().is_some());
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
