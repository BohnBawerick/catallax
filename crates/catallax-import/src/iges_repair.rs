//! The explicit IGES repair route.
//!
//! Strict reading ([`crate::read_iges`]) never moves anything, and nothing here
//! changes it. This route runs only for operations a caller selects in an
//! [`IgesRepairPolicy`], within the limits that caller approves. It reads the same
//! source-keyed intermediate as strict reading and takes each connected
//! component of trimmed surfaces in turn: a component that reads exactly is
//! kept exactly; any other is repaired by the selected operations, checked
//! again by every strict check, and published only whole. A component that
//! cannot be repaired within the policy is refused with its measured
//! diagnostics and nothing of it is built. Declared B-rep topology (type 186)
//! is never sewn, so it is not repaired here.
//!
//! The [`IgesRepairRecord`] keeps each component's outcome and every movement
//! against the original source. Bodies built from repaired components carry
//! `import.iges-repair` marks, so no answer presents them as the exact source.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{BoundKind, Decider, Integer, Mark, MarkLog, Rational, Sign};
use catallax_recipe::StepId;
use catallax_topology::numerical::tolerance;
use catallax_topology::{BodyId, Model};
use serde::{Deserialize, Serialize};

use crate::exact::{dot, isqrt, sub};
use crate::iges::{Accepted, Reader, Sewing, Strict};
use crate::iges_sew::Piece;
use crate::iges_source::SourcePatch;
use crate::{
    DerivativeRef, ImportRefusal, Solid, SourceRef, StepFile, SurfaceModel, Vec3, sha256_hex,
};

/// Format tag of [`IgesRepairPolicy`].
pub const IGES_REPAIR_POLICY_FORMAT: &str = "catallax-iges-repair-policy/1";
/// Format tag of [`IgesRepairRecord`].
pub const IGES_REPAIR_FORMAT: &str = "catallax-iges-repair/1";
/// Mark code on a body built from a repaired component.
pub const IGES_REPAIR_MARK: &str = "import.iges-repair";

/// A repair a caller may select. None is applied unless the policy names it.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IgesRepairOperation {
    /// Make rounded, redundant constraints of one surface definition agree,
    /// such as a surface of revolution's generating arc and its sweep, by the
    /// smallest change that keeps every other written value.
    ReconcileConstraints,
    /// Close gaps between trim curves by extending or shortening pieces on
    /// their unchanged supports, updating every use of a shared piece.
    CloseTrimGaps,
}

/// What a caller allows the repair route to change. It is saved with the
/// record, and it is the only way a repair is ever enabled: nothing is
/// inferred from a file's extension, a refusal or the STEP defaults.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct IgesRepairPolicy {
    /// [`IGES_REPAIR_POLICY_FORMAT`].
    pub format: String,
    /// Selected operations, each at most once. Empty is strict reading.
    pub operations: Vec<IgesRepairOperation>,
    /// Largest movement of any source point, curve or surface against the
    /// original source, in millimetres, as an exact decimal. Above rule T3's
    /// automatic 0.01 mm it is also the caller's tolerance opt-in, which may
    /// not exceed 0.1 mm.
    pub source_displacement_mm: String,
    /// Largest admitted error of the derived representation against its
    /// repaired definition, in millimetres, as an exact decimal.
    pub representation_error_mm: String,
    /// Whether a movement may exceed the resolution the file states. Without
    /// it, any movement above that resolution, or any movement at all when the
    /// file states none, is refused.
    pub beyond_resolution: bool,
    /// Who approved this policy. Required when an operation is selected.
    pub approver: String,
}

impl IgesRepairPolicy {
    /// Strict reading: no operation, so nothing can move.
    pub fn strict() -> Self {
        Self {
            format: IGES_REPAIR_POLICY_FORMAT.into(),
            operations: Vec::new(),
            source_displacement_mm: "0".into(),
            representation_error_mm: "0".into(),
            beyond_resolution: false,
            approver: String::new(),
        }
    }

    /// A policy selecting `operations` with a source displacement limit, exact
    /// representations only and movement within the file's resolution.
    pub fn new(
        operations: &[IgesRepairOperation],
        source_displacement_mm: &str,
        approver: &str,
    ) -> Self {
        Self {
            format: IGES_REPAIR_POLICY_FORMAT.into(),
            operations: operations.to_vec(),
            source_displacement_mm: source_displacement_mm.into(),
            representation_error_mm: "0".into(),
            beyond_resolution: false,
            approver: approver.into(),
        }
    }

    /// The same policy allowing movement beyond the file's stated resolution.
    pub fn beyond_resolution(mut self) -> Self {
        self.beyond_resolution = true;
        self
    }

    fn validate(&self) -> Result<Limits, ImportRefusal> {
        let invalid = |detail: &str| ImportRefusal::InvalidDecision {
            id: "iges-repair-policy".into(),
            detail: detail.into(),
        };
        if self.format != IGES_REPAIR_POLICY_FORMAT {
            return Err(invalid("unknown IGES repair policy format"));
        }
        let mut operations = BTreeSet::new();
        for operation in &self.operations {
            if !operations.insert(*operation) {
                return Err(invalid("an operation is selected twice"));
            }
        }
        let decimal = |text: &str, what: &str| {
            let value = Rational::parse(text)
                .ok()
                .filter(|v| v.to_decimal_exact().is_some())
                .ok_or_else(|| invalid(&format!("{what} is not an exact decimal")))?;
            if value.sign() == Sign::Negative {
                return Err(invalid(&format!("{what} is negative")));
            }
            Ok(value)
        };
        let displacement = decimal(
            &self.source_displacement_mm,
            "the source displacement limit",
        )?;
        let representation = decimal(
            &self.representation_error_mm,
            "the representation error limit",
        )?;
        if !operations.is_empty() {
            if displacement.is_zero() {
                return Err(invalid(
                    "a selected repair needs a positive source displacement limit",
                ));
            }
            if displacement > tolerance::import_opt_in_limit_mm()
                || representation > tolerance::import_opt_in_limit_mm()
            {
                return Err(invalid(
                    "a limit above 0.1 mm is outside rule T3's largest opt-in",
                ));
            }
            if self.approver.trim().is_empty() {
                return Err(invalid("a selected repair needs an approver"));
            }
        }
        Ok(Limits { operations })
    }
}

/// A validated policy.
pub(crate) struct Limits {
    /// The selected operations.
    pub operations: BTreeSet<IgesRepairOperation>,
}

/// The kind of source entity a movement belongs to, which fixes its rule T3
/// cap. A curve's movement is never charged to a point.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IgesEntityKind {
    /// A point: a piece end where pieces meet.
    Vertex,
    /// A curve: a trim piece or a generating curve.
    Edge,
    /// A surface or a face's region.
    Face,
}

/// What became of one component.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IgesOutcome {
    /// It read exactly; nothing moved.
    Exact,
    /// It was repaired, checked again and built as a labelled derivative.
    Repaired,
    /// It could not be read exactly or repaired within the policy. Nothing of
    /// it is built.
    Refused,
}

/// One measured gap between consecutive trim pieces of a boundary, in the
/// travel the pieces' ends suggest. Coordinates are in millimetres.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct IgesTrimGap {
    /// Face key.
    pub face: String,
    /// The boundary entity, such as `"D11"`.
    pub boundary: String,
    /// The boundary's model-space curve entries, which the pieces come from.
    pub model_curves: Vec<String>,
    /// Parameter-space curve entries the file also writes. Strict reading and
    /// every repair use model space; these are kept as written, not read.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parameter_curves: Vec<String>,
    /// The written trim preference: 0 unspecified, 1 parameter space, 2 model
    /// space, 3 either.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub preference: Option<usize>,
    /// The piece the gap follows and the piece it precedes.
    pub pieces: [String; 2],
    /// Where the first piece ends.
    pub from_mm: [String; 3],
    /// Where the next piece starts.
    pub to_mm: [String; 3],
    /// Certified lower bound of the distance.
    pub distance_lower_mm: String,
    /// Certified upper bound of the distance.
    pub distance_upper_mm: String,
}

/// One movement against the original source, with every cap it was held to.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct IgesMovement {
    /// The operation that moved it.
    pub operation: IgesRepairOperation,
    /// Source entities whose written geometry moved, such as `["D3"]`.
    pub before: Vec<String>,
    /// Entities of the derived source that replace them.
    pub after: Vec<String>,
    /// Uses that changed, as face key and piece.
    pub uses: Vec<String>,
    /// The class whose rule T3 cap applies.
    pub entity_kind: IgesEntityKind,
    /// What was measured, in plain words.
    pub definition: String,
    /// Why it moved.
    pub reason: String,
    /// Certified lower bound of the movement against the original source.
    pub displacement_lower_mm: String,
    /// Certified upper bound of the movement against the original source.
    pub displacement_upper_mm: String,
    /// Rule T4's stored value of this fresh measurement: 1.1 times the upper bound.
    pub stored_mm: String,
    /// The rule T3 cap of this class under the policy.
    pub cap_mm: String,
    /// Upper bound of the derived representation's error against its repaired
    /// definition. Zero for an exact construction.
    pub representation_error_upper_mm: String,
    /// Whether the movement exceeds the file's stated resolution.
    pub beyond_resolution: bool,
}

/// One connected component of trimmed surfaces in one sewing scope.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct IgesComponent {
    /// The instances the scope is read through, as face keys end, such as
    /// `"/D41"`; empty at the top level and in groups.
    pub scope: String,
    /// Face keys, in member order.
    pub faces: Vec<String>,
    /// What became of the component.
    pub outcome: IgesOutcome,
    /// Why it was refused.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub refusal: Option<ImportRefusal>,
    /// Measured trim gaps of a component that did not read exactly.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub gaps: Vec<IgesTrimGap>,
    /// Movements of a repaired component.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub movements: Vec<IgesMovement>,
}

/// The persisted record of one IGES opening under a policy. Reopening the
/// same source under the same policy reproduces it exactly.
#[derive(Clone, PartialEq, Eq, Debug, Serialize, Deserialize)]
pub struct IgesRepairRecord {
    /// [`IGES_REPAIR_FORMAT`].
    pub format: String,
    /// The immutable source.
    pub source: SourceRef,
    /// The policy it was opened under.
    pub policy: IgesRepairPolicy,
    /// Exact millimetres per model unit.
    pub mm_per_unit: String,
    /// The file's stated resolution in millimetres, when it states one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub resolution_mm: Option<String>,
    /// Components in reading order. Empty when the whole file read exactly.
    pub components: Vec<IgesComponent>,
    /// Canonical hash of the derived source data, present when anything moved.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub derivative: Option<DerivativeRef>,
}

/// An IGES file opened under a policy: the source data of its admitted
/// components, exact or derived, and the record of what happened.
#[derive(Clone, Debug)]
pub struct OpenedIges {
    file: StepFile,
    record: IgesRepairRecord,
    derivative: Option<Vec<u8>>,
    labels: BTreeMap<String, MarkLog>,
}

impl OpenedIges {
    /// Source data of every admitted component. Derived where repaired.
    pub fn file(&self) -> &StepFile {
        &self.file
    }

    /// The record to persist beside the source.
    pub fn record(&self) -> &IgesRepairRecord {
        &self.record
    }

    /// Canonical bytes of the derived source data, when anything moved.
    pub fn derivative(&self) -> Option<&[u8]> {
        self.derivative.as_deref()
    }

    /// Whether any component was repaired.
    pub fn repaired(&self) -> bool {
        self.record
            .components
            .iter()
            .any(|c| c.outcome == IgesOutcome::Repaired)
    }

    /// The first component refusal, in reading order.
    pub fn first_refusal(&self) -> Option<&ImportRefusal> {
        self.record
            .components
            .iter()
            .find_map(|c| c.refusal.as_ref())
    }

    /// Marks for the body each derived solid or surface model becomes, by name.
    pub fn labels(&self) -> &BTreeMap<String, MarkLog> {
        &self.labels
    }
}

/// Opens an IGES file under `policy`.
///
/// The bytes must hash to `expected_sha256`. A file that reads exactly is
/// returned as strict reading gives it, with an empty component list, under
/// any policy. Otherwise, without a selected operation, strict reading's
/// refusal is returned unchanged. With one, each component is read exactly,
/// or repaired and checked again, or refused with its diagnostics; refusals of
/// components are in the record, not an error. Malformed files, invalid
/// policies, exhausted work and declared B-rep topology that does not read are
/// errors.
pub fn open_iges(
    bytes: &[u8],
    expected_sha256: &str,
    name: &str,
    policy: &IgesRepairPolicy,
    dec: &Decider,
) -> Result<OpenedIges, ImportRefusal> {
    let actual = sha256_hex(bytes);
    if actual != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.into(),
            actual,
        });
    }
    let limits = policy.validate()?;
    let parsed = crate::iges::parse(bytes)?;
    let record = |components: Vec<IgesComponent>, derivative: Option<&[u8]>| IgesRepairRecord {
        format: IGES_REPAIR_FORMAT.into(),
        source: SourceRef {
            name: name.into(),
            sha256: actual.clone(),
        },
        policy: policy.clone(),
        mm_per_unit: decimal(&parsed.scale),
        resolution_mm: parsed.resolution.as_ref().map(decimal),
        components,
        derivative: derivative.map(|bytes| DerivativeRef {
            sha256: sha256_hex(bytes),
        }),
    };
    // An exact file is never repaired.
    let refusal = match parsed.reader(dec, &Strict).file() {
        Ok(file) => {
            return Ok(OpenedIges {
                file,
                record: record(Vec::new(), None),
                derivative: None,
                labels: BTreeMap::new(),
            });
        }
        Err(refusal) => refusal,
    };
    if limits.operations.is_empty()
        || parsed.has_solid_breps()
        || matches!(refusal, ImportRefusal::ResourceLimit)
    {
        return Err(refusal);
    }
    let sewing = RepairSewing {
        components: RefCell::new(Vec::new()),
        labels: RefCell::new(BTreeMap::new()),
    };
    let file = parsed.reader(dec, &sewing).file_parts()?;
    let components = sewing.components.into_inner();
    let labels = sewing.labels.into_inner();
    let derivative = components
        .iter()
        .any(|c| c.outcome == IgesOutcome::Repaired)
        .then(|| crate::canonical_bytes(&file));
    Ok(OpenedIges {
        record: record(components, derivative.as_deref()),
        file,
        derivative,
        labels,
    })
}

/// Opens the source of a saved record again under the record's own policy
/// and requires the same record: the same components, outcomes, movements and
/// derived hash. Movements are measured afresh against the original source,
/// never compounded on the saved values.
pub fn reopen_iges(
    bytes: &[u8],
    record: &IgesRepairRecord,
    dec: &Decider,
) -> Result<OpenedIges, ImportRefusal> {
    if record.format != IGES_REPAIR_FORMAT {
        return Err(ImportRefusal::Malformed {
            detail: format!("unknown IGES repair record format `{}`", record.format),
        });
    }
    let opened = open_iges(
        bytes,
        &record.source.sha256,
        &record.source.name,
        &record.policy,
        dec,
    )?;
    if opened.record != *record {
        return Err(ImportRefusal::ValidationFailed {
            id: "iges-repair-record".into(),
            detail: "the source reopened under the record's policy gives a different record".into(),
        });
    }
    Ok(opened)
}

/// Opens an IGES file under `policy` and builds every admitted component into
/// `model`, as [`crate::import_iges_bodies`] builds a strict read. Any
/// refused component refuses the whole import and leaves `model` unchanged.
/// Bodies from repaired components carry [`IGES_REPAIR_MARK`] marks.
pub fn import_iges_repaired(
    model: &mut Model,
    bytes: &[u8],
    expected_sha256: &str,
    name: &str,
    policy: &IgesRepairPolicy,
    step: Option<&StepId>,
) -> Result<(Vec<BodyId>, IgesRepairRecord), ImportRefusal> {
    let dec = Decider::default();
    let opened = open_iges(bytes, expected_sha256, name, policy, &dec)?;
    if let Some(refusal) = opened.first_refusal() {
        return Err(refusal.clone());
    }
    crate::check_self_intersection(&opened.file)?;
    let mut candidate = model.clone();
    let bodies = crate::build::build_file_labelled(
        &mut candidate,
        &opened.file,
        step,
        None,
        &[],
        &opened.labels,
    )
    .map_err(|failure| *failure.error)?;
    if catallax_numbers::current_operation_work().exhausted {
        return Err(ImportRefusal::ResourceLimit);
    }
    *model = candidate;
    Ok((bodies.into_iter().map(|b| b.body).collect(), opened.record))
}

/// The repair route's sewing: one component at a time.
struct RepairSewing {
    components: RefCell<Vec<IgesComponent>>,
    labels: RefCell<BTreeMap<String, MarkLog>>,
}

impl Sewing for RepairSewing {
    fn accept(&self, _reader: &Reader<'_>, patch: SourcePatch) -> Result<Accepted, ImportRefusal> {
        Ok(Accepted::Source(patch))
    }

    fn sew(
        &self,
        reader: &Reader<'_>,
        scope: &str,
        patches: Vec<Accepted>,
    ) -> Result<(Vec<Solid>, Vec<SurfaceModel>), ImportRefusal> {
        let sources: Vec<SourcePatch> = patches
            .into_iter()
            .map(|patch| match patch {
                Accepted::Source(source) => source,
                Accepted::Strict(_) => unreachable!("the repair route keeps every surface as read"),
            })
            .collect();
        let mut solids = Vec::new();
        let mut surfaces = Vec::new();
        for members in components(&sources) {
            reader
                .dec
                .check_deadline()
                .map_err(|_| ImportRefusal::ResourceLimit)?;
            let group: Vec<&SourcePatch> = members.iter().map(|i| &sources[*i]).collect();
            let (built, component) = self.component(reader, scope, &group)?;
            if let Some((s, m)) = built {
                if component.outcome == IgesOutcome::Repaired {
                    let marks = movement_marks(&component);
                    let mut labels = self.labels.borrow_mut();
                    for name in s.iter().map(|x| &x.name).chain(m.iter().map(|x| &x.name)) {
                        labels.insert(name.clone(), marks.clone());
                    }
                }
                solids.extend(s);
                surfaces.extend(m);
            }
            self.components.borrow_mut().push(component);
        }
        Ok((solids, surfaces))
    }
}

type Sewn = (Vec<Solid>, Vec<SurfaceModel>);

impl RepairSewing {
    /// One component: exact, repaired or refused. Only exhausted work is an
    /// error; every other failure is the component's refusal.
    fn component(
        &self,
        reader: &Reader<'_>,
        scope: &str,
        group: &[&SourcePatch],
    ) -> Result<(Option<Sewn>, IgesComponent), ImportRefusal> {
        let mut component = IgesComponent {
            scope: scope.into(),
            faces: group.iter().map(|p| p.key.clone()).collect(),
            outcome: IgesOutcome::Exact,
            refusal: None,
            gaps: Vec::new(),
            movements: Vec::new(),
        };
        let refusal = match strict_sew(reader, group.iter().map(|p| (*p).clone())) {
            Ok(sewn) => return Ok((Some(sewn), component)),
            Err(ImportRefusal::ResourceLimit) => return Err(ImportRefusal::ResourceLimit),
            Err(refusal) => refusal,
        };
        // No selected operation repairs what this component needs; its
        // measured gaps are the diagnostic.
        component.outcome = IgesOutcome::Refused;
        component.refusal = Some(refusal);
        component.gaps = trim_gaps(group);
        Ok((None, component))
    }
}

/// Strict conversion and sewing of one component's surfaces.
fn strict_sew(
    reader: &Reader<'_>,
    patches: impl Iterator<Item = SourcePatch>,
) -> Result<Sewn, ImportRefusal> {
    let patches = patches
        .map(|patch| reader.strict_patch(patch))
        .collect::<Result<Vec<_>, _>>()?;
    crate::iges_sew::sew(patches, reader.dec)
}

/// The marks of a repaired component's bodies: one per movement.
fn movement_marks(component: &IgesComponent) -> MarkLog {
    let mut marks = MarkLog::new();
    for movement in &component.movements {
        let bound = Rational::parse(&movement.displacement_upper_mm).expect("recorded decimal");
        marks.push(Mark::new(
            IGES_REPAIR_MARK,
            BoundKind::Distance,
            bound,
            serde_json::to_string(movement).expect("serializable movement"),
        ));
    }
    marks
}

fn find(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}

/// Surfaces joined by a piece they share exactly, as sewing would join them,
/// in the order of their first member.
fn components(sources: &[SourcePatch]) -> Vec<Vec<usize>> {
    let mut parents: Vec<usize> = (0..sources.len()).collect();
    let mut first = BTreeMap::new();
    for (index, source) in sources.iter().enumerate() {
        for bound in &source.boundaries {
            let Ok(read) = &bound.read else { continue };
            for piece in &read.pieces {
                let (key, _) = crate::iges_sew::key(piece);
                match first.get(&key) {
                    Some(&other) => {
                        let (a, b) = (find(&mut parents, other), find(&mut parents, index));
                        parents[b.max(a)] = b.min(a);
                    }
                    None => {
                        first.insert(key, index);
                    }
                }
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for index in 0..sources.len() {
        groups
            .entry(find(&mut parents, index))
            .or_default()
            .push(index);
    }
    let mut ordered: Vec<Vec<usize>> = groups.into_values().collect();
    ordered.sort_by_key(|members| members[0]);
    ordered
}

/// One junction between consecutive pieces of a boundary, in travel order.
pub(crate) struct Junction {
    /// The piece the junction follows and the piece it precedes.
    pub pieces: [usize; 2],
    /// Where the first piece ends, and where the next starts.
    pub from: Vec3,
    pub to: Vec3,
    /// Exact squared distance.
    pub d2: Rational,
}

pub(crate) fn dist2(a: &Vec3, b: &Vec3) -> Rational {
    let d = sub(a, b);
    dot(&d, &d)
}

/// The junctions of a boundary's pieces in written order, each piece taken
/// in the direction whose start lies nearer the previous end, as exact
/// chaining takes it. The last junction closes the loop. Exact junctions
/// are included, with zero distance.
pub(crate) fn junctions(pieces: &[Piece]) -> Vec<Junction> {
    let Some(first) = pieces.first() else {
        return Vec::new();
    };
    if pieces.len() == 1 {
        return vec![Junction {
            pieces: [0, 0],
            from: first.end.clone(),
            to: first.start.clone(),
            d2: dist2(&first.end, &first.start),
        }];
    }
    let next = &pieces[1];
    let near = |p: &Vec3| dist2(p, &next.start).min(dist2(p, &next.end));
    let forward = near(&first.end) <= near(&first.start);
    let origin = if forward { &first.start } else { &first.end };
    let mut at = if forward { &first.end } else { &first.start };
    let mut out = Vec::with_capacity(pieces.len());
    for (i, piece) in pieces.iter().enumerate().skip(1) {
        let (to_start, to_end) = (dist2(at, &piece.start), dist2(at, &piece.end));
        let along = to_start <= to_end;
        let (to, d2) = if along {
            (&piece.start, to_start)
        } else {
            (&piece.end, to_end)
        };
        out.push(Junction {
            pieces: [i - 1, i],
            from: at.clone(),
            to: to.clone(),
            d2,
        });
        at = if along { &piece.end } else { &piece.start };
    }
    out.push(Junction {
        pieces: [pieces.len() - 1, 0],
        from: at.clone(),
        to: origin.clone(),
        d2: dist2(at, origin),
    });
    out
}

/// The measured gaps of a component's readable boundaries.
fn trim_gaps(group: &[&SourcePatch]) -> Vec<IgesTrimGap> {
    let mut gaps = Vec::new();
    for patch in group {
        for bound in &patch.boundaries {
            let Ok(read) = &bound.read else { continue };
            for junction in junctions(&read.pieces) {
                if junction.d2.is_zero() {
                    continue;
                }
                let (lo, hi) = root_bounds(&junction.d2);
                let names = |entities: &[usize]| entities.iter().map(|e| format!("D{e}")).collect();
                gaps.push(IgesTrimGap {
                    face: patch.key.clone(),
                    boundary: format!("D{}", bound.entity),
                    model_curves: names(&read.model_curves),
                    parameter_curves: names(&read.parameter_curves),
                    preference: read.preference,
                    pieces: junction.pieces.map(|i| read.pieces[i].name.clone()),
                    from_mm: coordinates(&junction.from),
                    to_mm: coordinates(&junction.to),
                    distance_lower_mm: decimal(&lo),
                    distance_upper_mm: decimal(&hi),
                });
            }
        }
    }
    gaps
}

/// A point's coordinates as exact decimals where they terminate.
pub(crate) fn coordinates(p: &Vec3) -> [String; 3] {
    std::array::from_fn(|i| p[i].to_decimal_exact().unwrap_or_else(|| p[i].to_string()))
}

/// A terminating decimal's text.
pub(crate) fn decimal(q: &Rational) -> String {
    q.to_decimal_exact().unwrap_or_else(|| q.to_string())
}

/// A decimal enclosure of `sqrt(q)` with at least six significant digits,
/// exact when the root is a decimal at that precision.
pub(crate) fn root_bounds(q: &Rational) -> (Rational, Rational) {
    if q.sign() != Sign::Positive {
        return (Rational::zero(), Rational::zero());
    }
    // About log10(sqrt(q)) from the bit lengths, then digits for six more.
    let bits = q.numerator().bit_length() as i64 - q.denominator().bit_length() as i64;
    let magnitude = (bits.div_euclid(2) * 30103).div_euclid(100_000);
    let digits = u32::try_from((7 - magnitude).max(3)).expect("small digit count");
    let scale = Integer::from_i64(10).pow(digits);
    let s = Rational::from_integer(scale.clone());
    let scaled = &(q * &s) * &s;
    let k = isqrt(&scaled.floor());
    let lo = Rational::new(k.clone(), scale.clone()).expect("nonzero scale");
    let exact = Rational::from_integer(&k * &k) == scaled;
    let hi = if exact {
        lo.clone()
    } else {
        Rational::new(&k + &Integer::one(), scale).expect("nonzero scale")
    };
    (lo, hi)
}
