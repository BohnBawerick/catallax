//! Reads the bodies of a file with the tolerances found: what its faces, edges and
//! corners are off one another, looked at in samples. Nothing here is a certificate.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Rational, Refusal};
use serde::Serialize;

use crate::ImportRefusal;
use crate::geometry_source::{AngleUnit, ParsedStep};

use super::plain::{Held, PlainReader};
use super::{Error, ToleranceOptions, TolerantBody, TolerantFile, healing};

mod fit;

/// Counts of an oriented source-topology candidate.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct TolerantCounts {
    /// Physical faces.
    pub faces: usize,
    /// Active physical edges.
    pub edges: usize,
    /// Active physical vertices.
    pub vertices: usize,
    /// Shell count.
    pub shells: usize,
    /// Whether every shell closes. A body whose shells do not is a sheet, which
    /// only a source that declares no solid can be.
    pub closed: bool,
}

/// A solid or a sheet with measured tolerances. No exact Model extraction is
/// available.
#[derive(Debug)]
pub struct TolerantSolid {
    pub(crate) body: TolerantBody,
    counts: TolerantCounts,
    source_index: usize,
    /// What the reader changed of the file's own body.
    changes: Vec<healing::HealingChange>,
    gaps: Vec<super::gaps::EdgeGap>,
    /// Of a body that closes only once it is sewn, what its faces say of their marks.
    sided: Option<healing::Sided>,
}
impl TolerantSolid {
    /// What the faces say of their marks, of a body that closes only once it is sewn. All
    /// that was wrong is turned. `None` where that is known of the file's own body.
    pub(super) fn sided(&self) -> Option<&healing::Sided> {
        self.sided.as_ref()
    }
    /// What the reader changed of the file's own body.
    pub(super) fn changes(&self) -> &[healing::HealingChange] {
        &self.changes
    }
    /// What the reader measured of each edge, or nothing where it took the file's
    /// word.
    pub(super) fn gaps(&self) -> &[super::gaps::EdgeGap] {
        &self.gaps
    }
    /// Takes what was measured of this body elsewhere.
    pub(super) fn set_gaps(&mut self, gaps: Vec<super::gaps::EdgeGap>) {
        self.gaps = gaps;
    }
    /// Source identity of this body's definition.
    pub fn name(&self) -> &str {
        self.body.name()
    }
    /// Discrete topology counts, not an embedding certificate.
    pub fn counts(&self) -> TolerantCounts {
        self.counts
    }
    /// A solid where every shell closes, and else a surface body.
    pub fn kind(&self) -> catallax_topology::BodyKind {
        if self.counts.closed {
            catallax_topology::BodyKind::Solid
        } else {
            catallax_topology::BodyKind::Surface
        }
    }
    /// Native numerical source topology for display and downstream tolerant work.
    pub fn definition(&self) -> &TolerantBody {
        &self.body
    }
    /// Position in the immutable source inventory, independent of refused siblings.
    pub fn source_index(&self) -> usize {
        self.source_index
    }
}

/// The first native construction stage that prevents a body from being used.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum NativeStage {
    /// The shared request allowance expired before this body could start.
    RequestLimit,
    /// Decode this body's retained source topology and carriers.
    BodyBuild,
    /// Order and reconnect its source wires.
    WireConnection,
    /// Sew mutually matching free boundaries within the sewing cap.
    Sewing,
    /// Check connected shell incidence and orientation.
    ShellIncidence,
    /// Check the body's closed manifold incidence.
    ManifoldIncidence,
    /// Fit finite 3D edges and their endpoints.
    CurveFit,
    /// Fit face coordinates to the source carriers.
    SurfaceFit,
    /// Commit measured local entity tolerances.
    ToleranceGrowth,
}

/// A body-local first blocker. Resource refusals remain resource observations.
#[derive(Clone, Debug)]
pub struct NativeBodyFailure {
    /// Actual repair or check active at the first refusal.
    pub stage: NativeStage,
    /// Original typed failure, not inferred from a file-level outcome.
    pub error: Error,
    /// Work spent on this body before the refusal.
    pub work_used: u64,
}
impl NativeBodyFailure {
    /// A work, deadline or numerical-resolution limit, not a geometry verdict.
    pub fn resource_limited(&self) -> bool {
        super::native::control(&self.error)
    }
}

/// A tolerant source document, including its original occurrence graph.
#[derive(Debug)]
pub struct TolerantImport {
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    bodies: Vec<TolerantSolid>,
    angles: AngleUnit,
    body_errors: Vec<Option<NativeBodyFailure>>,
}
impl TolerantImport {
    /// Immutable supported source definitions. Occurrence links remain in the document.
    pub fn source(&self) -> &TolerantFile {
        &self.source
    }
    /// Tolerant body definitions, in source-model order.
    pub fn bodies(&self) -> &[TolerantSolid] {
        &self.bodies
    }
    /// One of [`Self::bodies`] as the one solid model: the file's own geometry,
    /// with each edge's part of its curve, its copy on each face and the
    /// tolerances found.
    pub fn filled(&self, index: usize, dec: &mut Decider) -> Result<super::Filled, Error> {
        let stated = self.parsed.recorded_tolerance(&self.source.mm_per_unit);
        let asked = super::filled::Asked {
            stated: stated.as_ref(),
            ..super::filled::Asked::KEPT
        };
        self.filled_with(index, asked, dec)
    }
    /// [`Self::filled`] with only what is asked for.
    pub(super) fn filled_with(
        &self,
        index: usize,
        asked: super::filled::Asked<'_>,
        dec: &mut Decider,
    ) -> Result<super::Filled, Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("import.tolerant-broken-reference", "no such body"))?;
        super::filled::fill(
            &self.parsed,
            &self.source.mm_per_unit,
            &self.angles,
            &body.body,
            asked,
            dec,
        )
    }
    /// One of [`Self::bodies`] as the one solid model, to be drawn and dropped: without
    /// the copies of its edges on its faces, which take most of the time and the room of
    /// [`Self::filled`], and with the tolerances found when the file was opened.
    ///
    /// A body whose faces may be marked from the wrong side is a surface here, which is
    /// drawn as it is marked.
    pub fn filled_to_draw(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<super::Filled, Refusal> {
        let body = self.bodies.get(index).ok_or_else(|| {
            Refusal::new(
                "import.tolerant-broken-reference",
                "no such body in the file",
            )
        })?;
        let closed = body.counts.closed;
        super::filled::fill(
            &self.parsed,
            &self.source.mm_per_unit,
            &self.angles,
            &body.body,
            super::filled::Asked {
                solid: Some(closed && self.unsure_side(index).is_none()),
                ..super::filled::Asked::DRAWN
            },
            dec,
        )
        .map_err(super::edit::from_import)
    }
    /// Typed body-local failures. Successful siblings remain usable.
    pub fn body_failures(&self) -> impl Iterator<Item = (usize, &NativeBodyFailure)> {
        self.body_errors
            .iter()
            .enumerate()
            .filter_map(|(index, error)| error.as_ref().map(|error| (index, error)))
    }
    /// First blocker for one source-model slot, without renumbering siblings.
    pub fn body_failure(&self, source_index: usize) -> Option<&NativeBodyFailure> {
        self.body_errors.get(source_index).and_then(Option::as_ref)
    }

    pub(crate) fn checked_definition(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<crate::StepFile, Error> {
        if self.angles != AngleUnit::Radians {
            return Err(invalid(
                "import.checked-angular-context",
                "checked carrier conversion requires radians",
            ));
        }
        let mut file = Self::recognize_definition(self.body_definition(index, dec)?, dec)?;
        if !self.bodies[index].counts.closed {
            return Ok(file);
        }
        for model in file.surface_models.drain(..) {
            file.solids.push(crate::Solid::of_shells(
                model.name,
                model.shells.into_iter().map(|shell| shell.faces),
            ));
        }
        Ok(file)
    }
    fn recognize_definition(
        mut file: crate::StepFile,
        dec: &mut Decider,
    ) -> Result<crate::StepFile, Error> {
        for face in file
            .solids
            .iter_mut()
            .flat_map(|body| &mut body.faces)
            .chain(
                file.surface_models
                    .iter_mut()
                    .flat_map(|body| &mut body.shells)
                    .flat_map(|shell| &mut shell.faces),
            )
        {
            for edge in face
                .loops
                .iter_mut()
                .flat_map(|boundary| &mut boundary.edges)
            {
                if let crate::Curve::Retained(source) = &edge.curve {
                    edge.curve = source.recognized_curve(dec)?;
                }
            }
            if let crate::Surface::Retained(source) = &face.surface {
                face.surface = source.recognized_surface(&face.loops, dec)?;
            }
        }
        Ok(file)
    }
    /// Reconstruct one admitted native candidate as source geometry, without
    /// converting it into a certified kernel model.
    pub fn body_definition(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<crate::StepFile, Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("import.tolerant-body-index", "body index is out of range"))?;
        self.source
            .definition_of(std::slice::from_ref(&body.body), dec)
    }
    /// The face of a body whose material side nothing tells for sure, if it has one. See
    /// [`super::opened::OpenedStep::unsure_side`].
    pub fn unsure_side(&self, index: usize) -> Option<&crate::geometry_source::UnsureSide> {
        let body = self.bodies.get(index)?;
        if let Some(Err(side)) = body.sided() {
            return Some(side);
        }
        let id = body.name().strip_prefix('#')?.parse().ok()?;
        self.parsed.unsure_side(id)
    }
    /// Actual immutable source identity.
    pub fn source_sha256(&self) -> &str {
        &self.source.source_sha256
    }
    /// How far healing moved a corner of the bodies, in the file's length unit, for a
    /// copy of them to say. None where it moved none.
    pub(super) fn moved_note(&self) -> Option<f64> {
        let moved = self.bodies.iter().map(|body| body.body.moved_mm()).max()?;
        let written = (moved / self.source.mm_per_unit.clone()).to_f64_nearest();
        (written > 0.0).then_some(written)
    }

    /// The source's plane-angle unit.
    pub(super) fn angles(&self) -> &AngleUnit {
        &self.angles
    }
    /// The shared parsed file and its body definitions.
    pub(super) fn shared(&self) -> (Arc<ParsedStep>, Arc<TolerantFile>) {
        (Arc::clone(&self.parsed), Arc::clone(&self.source))
    }
    /// Original parsed geometry and occurrence declarations for native display.
    pub fn parsed_source(&self) -> &ParsedStep {
        &self.parsed
    }
    /// Gives each body what was measured of it, in the bodies' order.
    pub(super) fn set_gaps(&mut self, gaps: Vec<Vec<super::gaps::EdgeGap>>) {
        for (body, gaps) in self.bodies.iter_mut().zip(gaps) {
            body.set_gaps(gaps);
        }
    }
    /// Drops the bodies `kept` does not mark, and all it holds of them: an
    /// opening that proved a body exact has no use for its tolerant one.
    pub(super) fn keep(&mut self, kept: &[bool]) {
        self.bodies.retain(|body| kept[body.source_index]);
        for (error, kept) in self.body_errors.iter_mut().zip(kept) {
            error.take_if(|_| !kept);
        }
    }
}

fn invalid(code: &'static str, detail: impl Into<String>) -> Error {
    Refusal::new(code, detail).into()
}

pub(super) fn source_angles(
    contexts: &[crate::geometry_source::ContextUnits],
) -> Result<AngleUnit, Error> {
    let mut selected = None;
    for units in contexts {
        let angles = match units.plane_angle.clone().unwrap_or(AngleUnit::Radians) {
            AngleUnit::ScaledRadians(scale) if scale == Rational::one() => AngleUnit::Radians,
            angles => angles,
        };
        if selected.as_ref().is_some_and(|prior| prior != &angles) {
            return Err(invalid(
                "import.tolerant-ambiguous-units",
                "3D representation contexts assign different plane-angle units",
            ));
        }
        selected = Some(angles);
    }
    Ok(selected.unwrap_or(AngleUnit::Radians))
}

/// What a writer knows of the file it has just written: the parameters and
/// the stations of each edge, so that reading the file back in the same
/// request does not find them again.
#[derive(Default)]
pub(crate) struct Written {
    /// By `EDGE_CURVE`: the parameter range, and the points at the reader's
    /// stations along it.
    pub edges: BTreeMap<u64, ([f64; 2], Vec<[f64; 3]>)>,
    /// By `PCURVE`: the u/v at the same stations of its edge.
    pub pcurves: BTreeMap<u64, Vec<[f64; 2]>>,
}

impl Written {
    /// The parameters of an edge the reader takes its points at.
    pub fn stations(range: [f64; 2]) -> impl Iterator<Item = f64> {
        (0..=fit::STATIONS).map(move |k| super::native::sample_station(range, k, fit::STATIONS))
    }
}

/// Reads a file its own writer has just written (check once). A file that
/// cannot be taken as it was written is refused, and never measured instead.
///
/// The curves and surfaces read for it are given as well, for what else is asked of
/// the file.
pub(super) fn import_written(
    bytes: &[u8],
    expected_sha256: &str,
    written: &Written,
    dec: &mut Decider,
) -> Result<(TolerantImport, Held), Error> {
    let (parsed, source, angles) =
        prepare(bytes, expected_sha256, ToleranceOptions::default(), dec)?;
    if parsed.recorded_tolerance(&source.mm_per_unit).is_none() {
        return Err(invalid(
            "import.invalid-tolerances",
            "the written file records no tolerance",
        ));
    }
    catallax_numbers::Ball::with_series_reciprocals(|| {
        let every = vec![true; source.bodies.len()];
        read_bodies(parsed, source, angles, &every, Some(written), dec)
    })
}

pub(crate) fn prepare(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<(Arc<ParsedStep>, Arc<TolerantFile>, AngleUnit), Error> {
    prepare_placed(
        bytes,
        expected_sha256,
        options,
        &catallax_recipe::Pose::identity(),
        dec,
    )
}

/// [`prepare`] with the file moved by `pose` before any body is read.
pub(crate) fn prepare_placed(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
    pose: &catallax_recipe::Pose,
    dec: &mut Decider,
) -> Result<(Arc<ParsedStep>, Arc<TolerantFile>, AngleUnit), Error> {
    if options.initial_mm < Rational::zero()
        || options.maximum_mm <= Rational::zero()
        || options.initial_mm > options.maximum_mm
    {
        return Err(invalid(
            "import.invalid-tolerances",
            "invalid source tolerance controls",
        ));
    }
    let parsed = ParsedStep::read(bytes, dec)?;
    if parsed.source_sha256() != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.into(),
            actual: parsed.source_sha256().into(),
        }
        .into());
    }
    parsed.schemas()?;
    let parsed = if *pose == catallax_recipe::Pose::identity() {
        parsed
    } else {
        // The pose moves the bodies, and would move a placing link too.
        parsed.assembled(None, true, dec)?
    };
    let (scale, declarations, contexts) = parsed.native_inventory(dec)?;
    let parsed = Arc::new(parsed.placed(pose, &scale, dec)?);
    let angles = source_angles(&contexts)?;
    let mut source = TolerantFile {
        source_sha256: expected_sha256.into(),
        mm_per_unit: scale,
        options: options.clone(),
        bodies: Vec::with_capacity(declarations.len()),
    };
    for declaration in declarations {
        source.bodies.push(TolerantBody::retained(
            &format!("#{}", declaration.entity),
            declaration.kind == crate::geometry_source::ModelDeclarationKind::Solid,
            parsed.retained_body(declaration.entity, &source.mm_per_unit),
            &options,
        ));
    }
    Ok((parsed, Arc::new(source), angles))
}

/// How many times the allowance the reading starts with it may give back before it
/// tries the rest of the bodies with no share ([`over_bodies`]).
const GIVE_BACK: u64 = 4;

/// What one try of one body ended in.
enum Tried<T> {
    Admitted(T),
    /// Refused by its source, its edges' caps or the request's allowance.
    Refused(NativeBodyFailure),
    /// It ran out of its share of the request's allowance, or of all of it.
    /// The try gave back the `given_back` units it charged.
    Stopped {
        failure: NativeBodyFailure,
        given_back: u64,
    },
}

/// Tries the bodies of `order`, each under a share of the request's allowance where it
/// has one, so that one body cannot spend what a later body needs. `left` is what the
/// allowance has left.
///
/// They are tried in passes. In a pass each body may spend an even share of what the
/// pass has left: what the request has left, less what bodies stopped earlier in the
/// pass gave back, over the bodies still to try in it. It may spend half of what the
/// request has left where that is more: a file of many small bodies and a few large
/// ones would read each large one twice, and the small ones come first. A body that
/// runs out of its share gives back what it charged, and is tried again in the next
/// pass with the others that did.
///
/// A pass that ends no body is followed by a last one, in which each may spend all the
/// request has left. One that runs out of that gives it back too and is refused for
/// want of work. So a body that never finishes leaves the next one the allowance it
/// found. A pass in which no body got less than all there was needs no other.
///
/// Once more than [`GIVE_BACK`] times the first allowance has been given back, the rest
/// are tried with no share. More than, and not as much as: tries that each give back
/// all they could reach exactly that, and a unit must not decide whether the next has a
/// share. A try gives back at most what was left when it began, so all of this does at
/// most `GIVE_BACK + 2` times that allowance's work.
///
/// Returns the admitted bodies in the order they were admitted, and the last refusal of
/// each of the others.
fn over_bodies<T>(
    order: Vec<usize>,
    mut attempt: impl FnMut(usize, Option<u64>) -> Tried<T>,
    left: impl Fn() -> Option<u64>,
) -> (Vec<T>, BTreeMap<usize, NativeBodyFailure>) {
    let mut admitted = Vec::with_capacity(order.len());
    let mut refusals = BTreeMap::new();
    let mut to_give_back = left().map(|left| left.saturating_mul(GIVE_BACK).saturating_add(1));
    let mut waiting = order;
    // Whether this pass shares the allowance; the last does not.
    let mut shared = true;
    while !waiting.is_empty() {
        let mut stopped = Vec::new();
        let mut given_back = 0u64;
        // Whether a try in this pass got less than the request had left.
        let mut cut = false;
        for (place, &index) in waiting.iter().enumerate() {
            let share = match left() {
                Some(_) if to_give_back == Some(0) => None,
                Some(left) if shared => {
                    let even = left.saturating_sub(given_back) / (waiting.len() - place) as u64;
                    let share = even.max(left / 2);
                    cut |= share < left;
                    (share < left).then_some(share)
                }
                left => left,
            };
            match attempt(index, share) {
                Tried::Admitted(body) => {
                    refusals.remove(&index);
                    admitted.push(body);
                }
                Tried::Refused(failure) => {
                    refusals.insert(index, failure);
                }
                Tried::Stopped {
                    failure,
                    given_back: units,
                } => {
                    given_back = given_back.saturating_add(units);
                    to_give_back = to_give_back.map(|rest| rest.saturating_sub(units));
                    refusals.insert(index, failure);
                    stopped.push(index);
                }
            }
        }
        if !shared || !cut {
            break;
        }
        shared = stopped.len() < waiting.len();
        waiting = stopped;
    }
    (admitted, refusals)
}

/// Reads the bodies `needed` marks. A file that records the tolerance of its bodies is
/// taken at its word ([`crate::recorded`]).
pub(crate) fn admit(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    needed: &[bool],
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    // Every enclosing sample of a circular carrier divides the terms of its
    // sine and cosine series by the same integers. Their reciprocals are the
    // same balls each time, so they are kept for the admission.
    catallax_numbers::Ball::with_series_reciprocals(|| {
        read_bodies(parsed, source, angles, needed, None, dec)
    })
    .map(|(import, _)| import)
}

/// [`admit`] of the bodies `needed` marks, for an opening that dropped their
/// tolerant solids and did not keep the file's angle unit: it is read again from the
/// parsed source.
pub(crate) fn admit_again(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    needed: &[bool],
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    let (_, _, contexts) = parsed.native_inventory(dec)?;
    let angles = source_angles(&contexts)?;
    admit(parsed, source, angles, needed, dec)
}

/// How many faces a body's shells list, without reading them. A body that says
/// nothing of it counts as the largest.
fn face_count(body: &super::TolerantBody) -> usize {
    use crate::geometry_source::Topology;
    let Some(root) = body.declaration() else {
        return body.shells.iter().map(|shell| shell.faces.len()).sum();
    };
    let parsed = root.source();
    let dec = &mut Decider::default();
    let mut waiting = vec![root.entity()];
    let mut faces = 0;
    // Bounded, as a file may list a shell in itself.
    for _ in 0..10_000 {
        let Some(id) = waiting.pop() else {
            return faces;
        };
        match parsed.topology(id, dec) {
            Ok(Topology::Solid { outer, voids }) => {
                waiting.push(outer);
                waiting.extend(voids);
            }
            Ok(Topology::SurfaceModel(shells) | Topology::FaceModel(shells)) => {
                waiting.extend(shells);
            }
            Ok(Topology::OrientedShell(shell, _)) => waiting.push(shell),
            Ok(Topology::Shell { faces: listed, .. }) => faces += listed.len(),
            _ => return usize::MAX,
        }
    }
    usize::MAX
}

/// [`admit`], with what was read of the last body. `written` is what the writer of the
/// file knows of it, for a file that must be as it was written.
fn read_bodies(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    needed: &[bool],
    written: Option<&Written>,
    dec: &mut Decider,
) -> Result<(TolerantImport, Held), Error> {
    let scale = &source.mm_per_unit;
    let recorded = parsed.recorded_tolerance(scale);
    let moved = parsed.recorded_moved(scale);
    let mut fits = fit::Context::new(PlainReader::new(&parsed, scale, &angles), &angles);
    // The body tried last and whether it may be tried again, and what was read of each
    // other body that may be.
    let mut last = None;
    let mut waiting = BTreeMap::new();
    let attempt = |source_index: usize, share: Option<u64>| -> Tried<TolerantSolid> {
        // What was read of a body is kept for as long as it may be tried again. A body
        // that ran out of its share would pay for all of it a second time. No other body
        // has a use for it. Of a file just written, all that was read is used again.
        if let Some((before, again)) = last.replace((source_index, true))
            && written.is_none()
            && before != source_index
        {
            let held = (fits.reader).swap(waiting.remove(&source_index).unwrap_or_default());
            if again {
                waiting.insert(before, held);
            }
        }
        let before = catallax_numbers::current_operation_work();
        fits.stage = NativeStage::BodyBuild;
        if before.exhausted {
            return Tried::Refused(NativeBodyFailure {
                stage: NativeStage::RequestLimit,
                error: ImportRefusal::ResourceLimit.into(),
                work_used: 0,
            });
        }
        let mut candidate = || {
            let healing::NativeTopologyRepair {
                candidate: mut body,
                changes,
                sided,
            } = healing::repair_native_topology(
                &source.bodies[source_index],
                healing::NativeSource {
                    parsed: &parsed,
                    scale,
                    angles: &angles,
                },
                &mut fits.reader,
                &mut fits.stage,
                dec,
            )?;
            // The record is of the file's own edges, as they are.
            let recorded = recorded.as_ref().filter(|_| changes.is_empty());
            if recorded.is_none() {
                healing::slits::settle_loose_seams(&mut body, &mut fits.reader, dec)?;
                healing::poles::settle_corners(&mut body, &mut fits.reader, dec)?;
            }
            let (counts, gaps) = match (written, recorded) {
                (Some(_), None) => {
                    return Err(invalid(
                        "import.tolerant-broken-topology",
                        "the written file's topology needed a repair, so its recorded tolerance does not describe the repaired body",
                    ));
                }
                (Some(written), Some(recorded)) => {
                    let counts =
                        fit::check_written_body(&mut fits, &mut body, written, recorded, dec)?;
                    (counts, Vec::new())
                }
                (None, recorded) => {
                    let (counts, mut gaps) = fit::check_body(&mut fits, &mut body, recorded, dec)?;
                    // A corner that was moved to its flats has no gap from them any
                    // more. The file has it that far off.
                    for (gap, edge) in gaps.iter_mut().zip(&body.edges) {
                        for vertex in edge.vertices.map(|end| &body.vertices[end]) {
                            let gap_mm = vertex.moved_mm.to_f64_nearest();
                            if gap_mm > 0.0 {
                                let at = &vertex.source.point;
                                let at_mm = at.each_ref().map(Rational::to_f64_nearest);
                                gap.ends(super::gaps::Gap { gap_mm, at_mm });
                            }
                        }
                    }
                    (counts, gaps)
                }
            };
            // The file does not say which corners were moved before it was written, so
            // each may have been.
            if let Some(moved) = &moved {
                for vertex in &mut body.vertices {
                    vertex.moved_mm = vertex.moved_mm.clone().max(moved.clone());
                }
            }
            body.maximum_attained_mm = body.maximum_attained_mm.clone().max(body.moved_mm());
            dec.check_deadline()?;
            if catallax_numbers::current_operation_work().exhausted {
                return Err(ImportRefusal::ResourceLimit.into());
            }
            Ok(TolerantSolid {
                body,
                counts,
                source_index,
                changes,
                gaps,
                sided,
            })
        };
        let (candidate, given_back) = match share {
            Some(units) => catallax_numbers::shared_attempt(units, candidate),
            None => (candidate(), None),
        };
        if let Some(given_back) = given_back {
            return Tried::Stopped {
                failure: NativeBodyFailure {
                    stage: fits.stage,
                    error: ImportRefusal::ResourceLimit.into(),
                    work_used: given_back,
                },
                given_back,
            };
        }
        last = Some((source_index, false));
        match candidate {
            Ok(body) => Tried::Admitted(body),
            Err(error) => Tried::Refused(NativeBodyFailure {
                stage: fits.stage,
                error,
                work_used: catallax_numbers::current_operation_work()
                    .used
                    .saturating_sub(before.used),
            }),
        }
    };
    // Small bodies come first, so that where the allowance does not reach for all, it
    // reaches for as many as it can.
    let mut order: Vec<usize> = (0..needed.len()).filter(|&index| needed[index]).collect();
    order.sort_by_cached_key(|&index| face_count(&source.bodies[index]));
    let (mut bodies, mut refusals) =
        over_bodies(order, attempt, catallax_numbers::operation_work_left);
    bodies.sort_unstable_by_key(TolerantSolid::source_index);
    let held = fits.reader.swap(Held::default());
    let import = TolerantImport {
        body_errors: (0..source.bodies.len())
            .map(|index| refusals.remove(&index))
            .collect(),
        parsed,
        source,
        bodies,
        angles,
    };
    Ok((import, held))
}

#[cfg(test)]
mod round_tests {
    use super::*;
    use crate::fixtures as common;

    fn refused(code: &'static str) -> NativeBodyFailure {
        NativeBodyFailure {
            stage: NativeStage::CurveFit,
            error: Error::Numerical(Refusal::new(code, "a test refusal")),
            work_used: 0,
        }
    }

    #[test]
    fn a_body_that_is_not_needed_is_not_tried() {
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(&cube, &cube);
        let (import, _) = admit_under(&bytes, u64::MAX, [false, true]);
        let read: Vec<usize> = import.bodies.iter().map(|body| body.source_index).collect();
        assert_eq!(read, [1]);
        assert_eq!(import.body_failures().count(), 0);
    }

    #[test]
    fn tries_that_give_back_all_they_could_leave_the_next_one_its_share() {
        // Four bodies that never finish, each stopped exactly at its share. The shared
        // pass gives back half of the allowance four times and the first two tries of
        // the last pass all of it. That is [`GIVE_BACK`] times it and no more, so the
        // third still has a share and gives its work back. With none it would spend the
        // request.
        let shares = |bodies: usize| {
            let mut tried = Vec::new();
            over_bodies(
                (0..bodies).collect(),
                |body, share| {
                    tried.push((body, share));
                    match share {
                        Some(units) => Tried::<usize>::Stopped {
                            failure: refused("a share stop"),
                            given_back: units,
                        },
                        None => Tried::Refused(refused("numbers.operation-budget")),
                    }
                },
                || Some(40),
            );
            tried
        };
        assert_eq!(
            shares(4),
            [
                (0, Some(20)),
                (1, Some(20)),
                (2, Some(20)),
                (3, Some(20)),
                (0, Some(40)),
                (1, Some(40)),
                (2, Some(40)),
                // It has given back more, and the last one is tried with no share.
                (3, None),
            ]
        );
    }

    #[test]
    fn bodies_that_ran_out_are_tried_again_and_after_a_pass_that_ends_none_each_may_spend_all() {
        // The request has 30 units left throughout: the stopped tries give
        // back what they charged and the admitted body charges nothing. The
        // first two bodies need 20 units, the third needs none.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_bodies(
            vec![0, 1, 2],
            |body, share| {
                tried.push((body, share));
                match share {
                    Some(units) if body < 2 && units < 20 => Tried::Stopped {
                        failure: refused("a share stop"),
                        given_back: units,
                    },
                    _ => Tried::Admitted(body),
                }
            },
            || Some(30),
        );
        assert_eq!(
            tried,
            [
                // Half of what the request has left, which is more than an even share.
                (0, Some(15)),
                (1, Some(15)),
                (2, Some(15)),
                // The stopped bodies again: the pass ended a body.
                (0, Some(15)),
                (1, Some(15)),
                // That pass ended none, so in the last each may spend all.
                (0, Some(30)),
                (1, Some(30)),
            ]
        );
        assert_eq!(admitted, [2, 0, 1]);
        assert!(refusals.is_empty());
    }

    /// `second` appended to `first` as one file of two bodies: the entities
    /// of `second` follow those of `first`, numbered after them.
    fn one_file(first: &str, second: &str) -> Vec<u8> {
        let data = |text: &str| -> (usize, usize) {
            let start = text.find("DATA;").expect("a data section") + "DATA;".len();
            let end = text.rfind("ENDSEC;").expect("the end of the data section");
            (start, end)
        };
        let offset = first
            .lines()
            .filter_map(|line| {
                line.strip_prefix('#')?
                    .split('=')
                    .next()?
                    .trim()
                    .parse::<u64>()
                    .ok()
            })
            .max()
            .expect("an entity");
        let (start, end) = data(second);
        let mut renumbered = String::new();
        let mut rest = &second[start..end];
        while let Some(at) = rest.find('#') {
            renumbered.push_str(&rest[..=at]);
            rest = &rest[at + 1..];
            let digits = rest.bytes().take_while(u8::is_ascii_digit).count();
            if digits > 0 {
                let id: u64 = rest[..digits].parse().expect("an entity number");
                renumbered.push_str(&(id + offset).to_string());
                rest = &rest[digits..];
            }
        }
        renumbered.push_str(rest);
        let (_, end) = data(first);
        format!(
            "{}{}{}",
            &first[..end],
            renumbered.trim_start(),
            &first[end..]
        )
        .into_bytes()
    }

    /// What reading a file takes before any body is looked at.
    fn reading(bytes: &[u8]) -> u64 {
        let dec = &mut Decider::default();
        let (_, work) = catallax_numbers::with_operation_budget(u64::MAX, || {
            prepare(
                bytes,
                &crate::sha256_hex(bytes),
                ToleranceOptions::default(),
                dec,
            )
            .unwrap();
        });
        work.used
    }

    fn admit_under(
        bytes: &[u8],
        allowance: u64,
        needed: [bool; 2],
    ) -> (TolerantImport, catallax_numbers::OperationWork) {
        catallax_numbers::with_operation_budget(allowance, || {
            let dec = &mut Decider::default();
            let sha = crate::sha256_hex(bytes);
            let (parsed, source, angles) =
                prepare(bytes, &sha, ToleranceOptions::default(), dec).unwrap();
            admit(parsed, source, angles, &needed, dec).unwrap()
        })
    }

    /// What one body takes as the only one asked for.
    fn alone(bytes: &[u8], needed: [bool; 2]) -> u64 {
        let (import, work) = admit_under(bytes, u64::MAX, needed);
        assert_eq!(import.bodies.len(), 1, "{:?}", import.body_errors);
        work.used - reading(bytes)
    }

    /// A body that runs out of its first share is tried again after the others, and what
    /// was read of it is not paid for a second time. So the ball, whose two faces have
    /// 893 points, fits with the box in less than reading both of them once and trying the
    /// ball twice takes.
    #[test]
    fn a_body_that_is_tried_again_is_not_read_again() {
        let ball = include_str!("../../tests/fixtures/poles/bored-ball-small.step");
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(ball, &cube);
        let admit = |allowance| admit_under(&bytes, allowance, [true, true]);
        let (import, all) = admit(u64::MAX);
        assert_eq!((import.bodies.len(), all.refunded), (2, 0));
        let (import, work) = admit(all.used - all.used / 50);
        assert!(work.refunded > 0, "the ball runs out once: {work:?}");
        assert_eq!(import.bodies.len(), 2, "{:?}", import.body_errors);
    }

    /// ROADMAP 6.1, fair sharing of the allowance: a body that works on until the
    /// request's allowance runs out must not starve the bodies after it. The ball has
    /// fewer faces than the box, so it is tried first, and takes more than the whole
    /// allowance. The box is read all the same, and the ball is refused for want of work.
    #[test]
    fn a_body_that_spends_the_allowance_does_not_starve_the_next() {
        let ball = include_str!("../../tests/fixtures/poles/bored-ball-small.step");
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(ball, &cube);
        let (ball, cube) = (alone(&bytes, [true, false]), alone(&bytes, [false, true]));
        assert!(ball > 3 * cube, "{ball} {cube}");

        let (import, _) = admit_under(&bytes, reading(&bytes) + 3 * cube, [true, true]);
        let read: Vec<usize> = import.bodies.iter().map(|body| body.source_index).collect();
        assert_eq!(read, [1], "{:?}", import.body_errors);
        let ball = import.body_errors[0].as_ref().expect("the ball is refused");
        assert!(ball.resource_limited(), "{ball:?}");
    }
}
