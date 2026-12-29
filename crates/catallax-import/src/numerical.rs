//! A separate numerical result for source-incidence repair. Exact bodies never
//! receive a numerical cast, and numerical bodies expose no exact model.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{
    Decider, Rational, Real, Refusal, Sign, operation_budget_active, with_operation_budget,
};
use catallax_recipe::StepId;
use catallax_shapes::{Curve, Line, Plane, RPoint3, RVector3, Surface};
use catallax_topology::{BodyId, BodyKind, Model, Sense, numerical as n};

use crate::{ImportRefusal, RepairRecord, Solid, Vec3, geometry_source::ParsedStep};

mod analytic;
pub(crate) use analytic::{
    OffsetFits, SplineFamily, extended_parts, has_ellipse_extrusion_declaration, spline_parts,
};
mod cones;

pub(crate) use analytic::constructed::sew_with_reconstruction;
pub use analytic::constructed::{SewnSurfaceBody, sew_constructed_surfaces};

/// Numerical reconstruction of finite parameter trims, retaining the immutable
/// source's shared vertices and analytic carriers. No geometric displacement or
/// complete source/body deviation bound is inferred from its sampled checks.
#[derive(Clone, Debug)]
pub struct NumericalSourceAdmission {
    /// The strict attempt's actual refusal, before numerical admission.
    pub strict_refusal: ImportRefusal,
    /// Fixed maximum residual at each completed numerical check, in millimetres.
    pub tolerance_mm: Rational,
    /// Versioned source interpretation and repair method.
    pub method: String,
    /// Explicit changes to source topology; source geometry is retained.
    pub topology_repairs: Vec<NumericalTopologyRepair>,
    /// The within-solid source face pairs a check or a proof ran on, in
    /// source order: polygon pairs, and curved pairs a proof decided or left
    /// unresolved.
    /// `pair_summary` counts the rest, so the two together cover every
    /// within-solid pair. Separate solids are not compared, matching the
    /// existing import policy.
    pub intersection_checks: Vec<NumericalSourcePairCheck>,
    /// For each source solid, in source order, the pairs settled without a
    /// check of their own: by face boxes, by a face's incidence refusal, or
    /// left unresolved when the collective proof allowance ran out. A record
    /// per pair grew with the square of the face count.
    pub pair_summary: Vec<NumericalSourcePairSummary>,
    /// One collective prepayment for optional curved source-pair proofs.
    pub optional_exact_work_reserved: u64,
    /// Actual work used inside that collective proof allowance.
    pub optional_exact_work_used: u64,
}

impl NumericalSourceAdmission {
    /// Every within-solid pair the record covers, listed or counted.
    pub fn pair_count(&self) -> u64 {
        pair_count(&self.intersection_checks, &self.pair_summary)
    }
}

/// Listed checks plus the pairs a summary counts.
pub(crate) fn pair_count(
    checks: &[NumericalSourcePairCheck],
    summary: &[NumericalSourcePairSummary],
) -> u64 {
    checks.len() as u64
        + summary
            .iter()
            .map(|solid| {
                solid.apart_pairs
                    + solid.unattempted_pairs
                    + solid
                        .unresolved_faces
                        .iter()
                        .map(|face| face.pairs)
                        .sum::<u64>()
            })
            .sum::<u64>()
}

/// The pairs of one source solid that need no record of their own.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalSourcePairSummary {
    /// Stable source solid name.
    pub solid: String,
    /// Pairs whose sound face boxes are strictly apart. Such faces cannot
    /// cross, and no exact work was needed.
    pub apart_pairs: u64,
    /// Faces whose tolerated incidence prerequisite refused, in the order of
    /// their first pair. Every pair using such a face is unresolved.
    pub unresolved_faces: Vec<NumericalUnresolvedFace>,
    /// Curved pairs the collective proof allowance did not reach. They are
    /// unresolved; `optional_exact_work_reserved` bounds the proofs that ran.
    pub unattempted_pairs: u64,
}

/// A face whose incidence refusal leaves each of its pairs unresolved. A pair
/// of two such faces is counted once, under the face earlier in source order.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalUnresolvedFace {
    /// Stable source face name.
    pub face: String,
    /// The face's typed incidence refusal.
    pub refusal: Box<ImportRefusal>,
    /// How many pairs this face leaves unresolved.
    pub pairs: u64,
}

/// A derived cylinder seam joins two retained noncontractible source rims.
/// Its two coedges share one new 3D line and differ by one UV period.
#[derive(Clone, Debug, serde::Serialize)]
pub struct NumericalTopologyRepair {
    /// Source solid name.
    pub solid: String,
    /// Source cylindrical face name.
    pub face: String,
    /// Original complete circular rim edge names, in joined boundary order.
    pub source_rim_edges: [String; 2],
    /// Original rim anchor vertex names; no new vertex positions are introduced.
    pub source_vertices: [String; 2],
    /// Derived edge key, distinct from source entity names.
    pub derived_seam_edge: String,
    /// The two former one-edge loops become one bounded parameter cell.
    pub method: String,
}

/// Source intersection coverage retained separately from numerical samples.
#[derive(Clone, Debug, serde::Serialize)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum NumericalSourcePairCheck {
    /// The source checker passed this pair under its existing permitted contact
    /// rules. This does not assert separated boundaries.
    CheckedNoCrossing {
        /// Stable source solid name.
        solid: String,
        /// Stable source face names, in source order.
        faces: [String; 2],
        /// Work used by this pair check; shared preparation is recorded separately.
        exact_attempt_work_used: u64,
    },
    /// The source pair could not be checked exactly. This grants no separation.
    Unresolved {
        /// Stable source solid name.
        solid: String,
        /// Stable source face names, in source order.
        faces: [String; 2],
        /// The actual typed incidence prerequisite or undecided pair refusal.
        refusal: Box<ImportRefusal>,
        /// Work used by this pair check, or zero when no attempt completed.
        exact_attempt_work_used: u64,
    },
}

/// A source refusal or a numerical admission refusal. Neither contains partial geometry.
#[derive(Clone, Debug)]
pub enum ImportError {
    /// Recognition, source limits, repair or certified construction refused.
    Source(ImportRefusal),
    /// Numerical definition, tolerance or checked admission refused.
    Numerical(Refusal),
}

impl From<ImportRefusal> for ImportError {
    fn from(value: ImportRefusal) -> Self {
        Self::Source(value)
    }
}
impl From<Refusal> for ImportError {
    fn from(value: Refusal) -> Self {
        Self::Numerical(value)
    }
}

/// An import admitted by the existing certified path.
#[derive(Clone, Debug)]
pub struct CertifiedImport {
    model: Model,
    bodies: Vec<BodyId>,
    pub(crate) incidence_faces: BTreeMap<usize, Arc<[crate::Face]>>,
    source_sha256: String,
}
impl CertifiedImport {
    /// The existing certified model; body marks retain their existing meaning.
    pub fn model(&self) -> &Model {
        &self.model
    }
    /// Source bodies, in source order.
    pub fn bodies(&self) -> &[BodyId] {
        &self.bodies
    }
    /// Actual immutable source digest.
    pub fn source_sha256(&self) -> &str {
        &self.source_sha256
    }
}

#[cfg(test)]
#[path = "../../catallax-topology/tests/common/periodic.rs"]
pub(crate) mod periodic_fixture;
#[cfg(test)]
#[path = "../../catallax-topology/tests/common/unit_circle.rs"]
pub(crate) mod unit_circle;

/// Numerical source bodies and the actual source-repair record.
/// Source repair history is separate from the numerical builder's own repairs.
#[derive(Clone, Debug)]
pub struct NumericalImport {
    bodies: Vec<(String, n::NumericalBody)>,
    record: RepairRecord,
    source_admission: Option<NumericalSourceAdmission>,
}
impl NumericalImport {
    /// Numerical bodies keyed by source solid. Zero residuals remain numerical.
    pub fn bodies(&self) -> &[(String, n::NumericalBody)] {
        &self.bodies
    }
    #[cfg(test)]
    pub(crate) fn authored_body(sha256: &str, body: n::NumericalBody) -> Self {
        Self {
            bodies: vec![(body.definition().name.clone(), body)],
            record: RepairRecord {
                format: crate::REPAIR_FORMAT.into(),
                source: crate::SourceRef {
                    name: "source.step".into(),
                    sha256: sha256.into(),
                },
                derivative: None,
                changes: vec![],
                face_tolerances: vec![],
                source_incidence: vec![],
                cylinder_radius: vec![],
                iges_repair: None,
            },
            source_admission: None,
        }
    }
    #[cfg(test)]
    pub(crate) fn bodies_mut(&mut self) -> &mut [(String, n::NumericalBody)] {
        &mut self.bodies
    }
    /// Complete source interpretation, source limits and source repair history.
    pub fn record(&self) -> &RepairRecord {
        &self.record
    }
    /// Actual numerical source interpretation, when finite analytic trims were
    /// rebuilt without an exact planar derivative. Body evidence lists every
    /// completed location and check; this record grants no exact incidence.
    pub fn source_admission(&self) -> Option<&NumericalSourceAdmission> {
        self.source_admission.as_ref()
    }
}

/// The result category is explicit and must be handled by the consumer.
#[derive(Clone, Debug)]
pub enum StepImport {
    /// An input already handled by the certified import path.
    Certified(Box<CertifiedImport>),
    /// A separately checked numerical B-rep, with no exact-model extraction.
    Numerical(Box<NumericalImport>),
}

fn unsupported(detail: &str) -> ImportError {
    Refusal::new("import.numerical-unsupported-family", detail).into()
}

/// Try the existing certified path, then numerically admit the bounded planar
/// source-incidence family. The raw source stays immutable.
///
/// The numerical path retains the recorded producer's actual source bounds and
/// repairs. It constructs a separate N01/N02 definition and rechecks it at the
/// caller's fixed tolerance. Every returned fallback stays numerical, including
/// zero sampled residuals and derivatives with cheap exact construction proofs.
/// No result is inserted into an exact caller model. The active request allowance
/// applies; without one, the whole query shares the unchanged 20M default.
///
/// Check once: a file that a Catallax numerical export wrote records its
/// tolerance ([`crate::recorded`]). Where this reader takes such a file's
/// entities as they are, with no repair, fitted cone or derived seam, the
/// numerical body is admitted with that tolerance and nothing is measured
/// ([`n::admit_recorded`]). The certified attempt still comes first.
pub fn import_step(
    bytes: &[u8],
    expected_sha256: &str,
    step: &StepId,
    options: &n::NumericalOptions,
    dec: &mut Decider,
) -> Result<StepImport, ImportError> {
    let mut cap = EdgeCap::of_the_checker();
    let mut import = || {
        charge_source(bytes.len() as u64, dec)?;
        // The byte API reads a producer record before checking the hash. Keep
        // that order, but reuse its parse when the hash matches.
        let written = crate::recorded::written_tolerance(bytes);
        let document = written
            .as_ref()
            .map(|_| crate::part21::parse_document(bytes));
        let actual = crate::sha256_hex(bytes);
        if actual != expected_sha256 {
            return Err(ImportRefusal::HashMismatch {
                expected: expected_sha256.into(),
                actual,
            }
            .into());
        }
        let document = document.unwrap_or_else(|| crate::part21::parse_document(bytes))?;
        let size = bytes.len() as u64;
        let parsed = ParsedStep::from_document(document, actual, size, written, dec)?;
        let recorded = parsed.recorded_tolerance_for_recognition();
        import_document(&mut cap, &parsed, step, options, recorded.as_ref(), dec)
    };
    if operation_budget_active() {
        return import();
    }
    let (result, work) = with_operation_budget(n::DEFAULT_WORK, import);
    if work.exhausted {
        return Err(ImportRefusal::ResourceLimit.into());
    }
    result
}

/// The hard work cap of each edge in one admission of a file's solids
/// (Checkpoint 2 decisions, section 4.2 step 8: "A hard per-edge work cap
/// refuses by name"), and the solid it refused.
pub(crate) struct EdgeCap {
    /// Units the gap readings of one edge may spend: the checker's cap
    /// (`gap::EDGE_WORK`). Only a test of the cap gives less.
    pub(crate) work: u64,
    /// The solid whose admission the cap refused, by its name in the file.
    /// The refusal ends the admission of the file, so there is at most one.
    pub(crate) refused: Option<String>,
}

impl EdgeCap {
    pub(crate) fn of_the_checker() -> Self {
        Self {
            work: n::gap::EDGE_WORK,
            refused: None,
        }
    }
}

/// Checked admission of the document already verified by tolerant open.
pub(crate) fn import_document_under(
    cap: &mut EdgeCap,
    parsed: &ParsedStep,
    step: &StepId,
    options: &n::NumericalOptions,
    dec: &mut Decider,
) -> Result<StepImport, ImportError> {
    // Keep the admission allowance and refusal boundary even though the bytes
    // have already been verified. No second hash or parse is performed.
    charge_source(parsed.byte_len(), dec)?;
    let recorded = parsed.recorded_tolerance_for_recognition();
    import_document(cap, parsed, step, options, recorded.as_ref(), dec)
}

fn charge_source(bytes: u64, dec: &mut Decider) -> Result<(), ImportError> {
    dec.charge_work(bytes).map_err(|refusal| {
        if catallax_numbers::current_operation_work().exhausted {
            ImportError::Source(ImportRefusal::ResourceLimit)
        } else {
            ImportError::Numerical(refusal)
        }
    })
}

/// Admits a document whose faces bound one solid each. The checks take any that is closed,
/// and one of which the file does not say for sure which it is has more than one.
fn import_document(
    cap: &mut EdgeCap,
    parsed: &ParsedStep,
    step: &StepId,
    options: &n::NumericalOptions,
    recorded: Option<&crate::recorded::RecordedTolerance>,
    dec: &mut Decider,
) -> Result<StepImport, ImportError> {
    let imported = import_as_marked(cap, parsed, step, options, recorded, dec)?;
    if let Some(side) = parsed.first_unsure() {
        return Err(Refusal::new(
            "import.side-not-sure",
            format!("face {}: {}", side.face, side.reason),
        )
        .into());
    }
    Ok(imported)
}

fn import_as_marked(
    cap: &mut EdgeCap,
    parsed: &ParsedStep,
    step: &StepId,
    options: &n::NumericalOptions,
    recorded: Option<&crate::recorded::RecordedTolerance>,
    dec: &mut Decider,
) -> Result<StepImport, ImportError> {
    let expected_sha256 = parsed.source_sha256();
    let recorded = recorded.map(|record| &record.tolerance_mm);
    let mut model = Model::new();
    let strict = parsed
        .certified_view(&crate::request::decider())
        .and_then(|file| crate::consume::build_step_file(&mut model, &file, step));
    let strict_refusal = match strict {
        Ok(built) => {
            let mut incidence_faces = BTreeMap::new();
            let bodies = built
                .into_iter()
                .enumerate()
                .map(|(index, built)| {
                    if let Some(faces) = built.incidence_faces {
                        incidence_faces.insert(index, Arc::from(faces));
                    }
                    built.body
                })
                .collect();
            return Ok(StepImport::Certified(Box::new(CertifiedImport {
                model,
                bodies,
                incidence_faces,
                source_sha256: expected_sha256.to_owned(),
            })));
        }
        Err(error) if cones::eligible(parsed, &error, dec)? => {
            return analytic::import(cap, parsed, error, options, recorded, dec);
        }
        Err(error @ ImportRefusal::NotSolid { .. }) if matches!(&error, ImportRefusal::NotSolid { detail } if detail.contains("exactly")) => {
            error
        }
        Err(error) if analytic::eligible(&error) => {
            return analytic::import(cap, parsed, error, options, recorded, dec);
        }
        Err(error) => return Err(error.into()),
    };
    // Rule T3: the automatic cap is 0.01 mm; a user may opt in up to 0.1 mm
    // by stating a larger cap.
    if options.tolerance_mm.sign() != Sign::Positive
        || options.tolerance_mm > n::tolerance::import_opt_in_limit_mm()
    {
        return Err(Refusal::new(
            "import.numerical-tolerance",
            "source tolerance must be positive and at most the 0.1 mm a user may opt in to (rule T3)",
        )
        .into());
    }
    let file = parsed.certified_view(&crate::request::decider())?;
    if cones::in_file(&file, None, dec)? {
        return analytic::import(cap, parsed, strict_refusal, options, recorded, dec);
    }
    let imported = match crate::repair::apply_file(
        &mut Model::new(),
        file,
        expected_sha256,
        "source.step",
        &Default::default(),
        &[],
        Some(step),
        crate::repair::Attempt::Continued,
    ) {
        Ok(imported) => imported,
        Err(error) if cones::eligible(parsed, &error, dec)? => {
            return analytic::import(cap, parsed, error, options, recorded, dec);
        }
        Err(error) if analytic::eligible(&error) => {
            return analytic::import(cap, parsed, error, options, recorded, dec);
        }
        Err(error) => return Err(error.into()),
    };
    if !imported.left_open.is_empty() {
        return Err(unsupported("the source repair left an open solid"));
    }
    for bound in &imported.record.face_tolerances {
        let upper = Rational::parse(&bound.deviation_upper_mm).expect("producer bound");
        if upper > options.tolerance_mm {
            return Err(Refusal::new(
                "import.numerical-source-limit",
                format!(
                    "source bound {} mm exceeds the requested {} mm",
                    bound.deviation_upper_mm, options.tolerance_mm
                ),
            )
            .into());
        }
    }
    let definition = imported.comparison.complete_definition().ok_or_else(|| {
        unsupported("the builder did not retain the complete repaired definition")
    })?;
    if !definition.surface_models.is_empty() {
        return Err(unsupported(
            "numerical continuation must retain every surface model and its surface body kind",
        ));
    }
    // The recorded tolerance is that of the file's own entities. A repair
    // moves them, so a repaired source is measured.
    let recorded = recorded.filter(|_| {
        imported.record.changes.is_empty()
            && imported.record.face_tolerances.is_empty()
            && imported.record.cylinder_radius.is_empty()
    });
    let mut bodies = Vec::new();
    for solid in &definition.solids {
        let definition = planar_definition(solid, dec)?;
        bodies.push((
            solid.name.clone(),
            admit(
                BodyKind::Solid,
                &solid.name,
                definition,
                Vec::new(),
                options,
                recorded,
                cap,
                dec,
            )?,
        ));
    }
    Ok(StepImport::Numerical(Box::new(NumericalImport {
        bodies,
        record: imported.record,
        source_admission: None,
    })))
}

/// Admission of one definition read from a file: with the tolerance the file
/// recorded where it has one (check once), and measured under rule T3
/// otherwise.
///
/// A measured admission gives each edge `cap.work` units. Where an edge
/// spends them the refusal is the cap's, and `cap.refused` names `solid`, so
/// a caller that goes on with the file's other bodies can end this one.
/// `kind` is the body's: a surface model's sheet is admitted as a surface.
#[allow(clippy::too_many_arguments)]
fn admit(
    kind: BodyKind,
    solid: &str,
    definition: n::NumericalDefinition,
    native_trims: Vec<n::NumericalNativeTrim>,
    options: &n::NumericalOptions,
    recorded: Option<&Rational>,
    cap: &mut EdgeCap,
    dec: &mut Decider,
) -> Result<n::NumericalBody, Refusal> {
    let body = match recorded {
        Some(recorded) => n::admit_recorded(
            kind,
            definition,
            native_trims,
            options.clone(),
            recorded,
            dec,
        ),
        None => n::admit_import_kind_under(
            kind,
            n::gap::Limits { work: cap.work },
            definition,
            native_trims,
            options.clone(),
            dec,
        )
        .inspect_err(|refusal| {
            if refusal.code == n::gap::WORK_CAP {
                cap.refused = Some(solid.to_owned());
            }
        }),
    }?;
    if body.counts().lumps > 1 {
        // Written back as one solid it would claim to be in one piece.
        return Err(Refusal::new(
            "import.numerical-pieces",
            "the solid's faces close into separate pieces of material",
        ));
    }
    Ok(body)
}

// Only verified, retained source definitions from the opened-file transaction
// enter here. The existing byte entry and its planar-only policy are unchanged.
// `recorded` is the tolerance the file recorded for a definition that is the
// file's own, with no healing between. `family`, the file's source, lets
// spline parts go to the spline family.
#[allow(clippy::too_many_arguments)]
pub(crate) fn admit_retained_definition(
    file: &crate::StepFile,
    family: Option<(
        &crate::geometry_source::ParsedStep,
        SplineFamily,
        &mut OffsetFits,
    )>,
    verified_sha256: &str,
    strict_refusal: ImportRefusal,
    options: &n::NumericalOptions,
    recorded: Option<&Rational>,
    cap: &mut EdgeCap,
    dec: &mut Decider,
) -> Result<StepImport, ImportError> {
    if options.tolerance_mm.sign() != Sign::Positive
        || options.tolerance_mm > n::tolerance::import_opt_in_limit_mm()
    {
        return Err(unsupported(
            "retained numerical tolerance is outside the import cap (rule T3: at most the 0.1 mm a user may opt in to)",
        ));
    }
    // A surface model's sheet is admitted as a surface body.
    let sheet = analytic::surface_sheet(file, dec)?;
    let (file, kind) = match &sheet {
        Some(sheet) => (sheet, BodyKind::Surface),
        None => (file, BodyKind::Solid),
    };
    analytic::admit_definition_kind(
        kind,
        cap,
        file,
        family,
        verified_sha256,
        strict_refusal,
        options,
        true,
        recorded,
        dec,
    )
}

fn point(value: &Vec3) -> catallax_shapes::Point3 {
    RPoint3::new(value[0].clone(), value[1].clone(), value[2].clone()).to_real()
}
fn vector(value: &Vec3) -> catallax_shapes::Vector3 {
    RVector3::new(value[0].clone(), value[1].clone(), value[2].clone()).to_real()
}

fn vertex(
    vertices: &mut Vec<n::NumericalVertex>,
    indices: &mut BTreeMap<Vec3, usize>,
    source: &crate::Vertex,
    dec: &mut Decider,
) -> Result<usize, ImportError> {
    dec.charge_work(1)?;
    if let Some(index) = indices.get(&source.point) {
        return Ok(*index);
    }
    let index = vertices.len();
    indices.insert(source.point.clone(), index);
    vertices.push(n::NumericalVertex {
        key: source.name.clone(),
        position: source.point.clone(),
    });
    Ok(index)
}

fn planar_definition(
    solid: &Solid,
    dec: &mut Decider,
) -> Result<n::NumericalDefinition, ImportError> {
    let mut definition = n::NumericalDefinition {
        name: solid.name.clone(),
        vertices: Vec::new(),
        edges: Vec::new(),
        faces: Vec::new(),
    };
    let mut vertices = BTreeMap::new();
    let mut edges = BTreeMap::new();
    for face in &solid.faces {
        dec.charge_work(1)?;
        let crate::Surface::Plane(plane) = &face.surface else {
            return Err(unsupported("this numerical family requires planar faces"));
        };
        let mut frame = plane.clone();
        let nonzero: Vec<_> = (0..3).filter(|i| !frame.axis[*i].is_zero()).collect();
        if nonzero.len() == 1 {
            // A coordinate plane has a cheap canonical unit frame. This changes
            // only its parameterization, not the retained world-space geometry.
            let axis = nonzero[0];
            let sign = frame.axis[axis].sign();
            frame.axis = std::array::from_fn(|_| Rational::zero());
            frame.axis[axis] = if sign == Sign::Positive {
                Rational::one()
            } else {
                -Rational::one()
            };
            frame.ref_dir = std::array::from_fn(|_| Rational::zero());
            frame.ref_dir[(axis + 1) % 3] = Rational::one();
        }
        let plane = &frame;
        // ElSLib::PlaneParameters uses the inverse orthonormal placement.
        // Keep the accepted plane's actual frame, including oblique directions;
        // retain 128-bit enclosure midpoints as numerical UV coordinates and let
        // N01 check their actual world-space residuals at the fixed tolerance.
        let y = crate::planar_arithmetic::cross(&plane.axis, &plane.ref_dir, dec)?;
        let axes = [&plane.ref_dir, &y];
        let squared = [
            crate::planar_arithmetic::dot(axes[0], axes[0], dec)?,
            crate::planar_arithmetic::dot(axes[1], axes[1], dec)?,
        ];
        if squared.iter().any(|q| q.sign() != Sign::Positive) {
            return Err(unsupported(
                "the retained repaired plane has a degenerate parameter frame",
            ));
        }
        let lengths = squared.map(|q| Real::from(q).sqrt());
        let uv = |p: &Vec3, dec: &mut Decider| -> Result<_, ImportError> {
            let delta = crate::planar_arithmetic::sub(p, &plane.origin, dec)?;
            let mut result = [Rational::zero(), Rational::zero()];
            for i in 0..2 {
                let projection = crate::planar_arithmetic::dot(&delta, axes[i], dec)?;
                let value = &Real::from(projection) / &lengths[i];
                result[i] = dec.enclose_budgeted_at(&value, 128)?.mid();
            }
            Ok(result)
        };
        let mut loops = Vec::new();
        for bound in face.outer_first() {
            if bound.vertex.is_some() {
                return Err(unsupported(
                    "vertex-loop faces are outside this numerical family",
                ));
            }
            for chain in crate::build::chains(&face.name, bound.orientation, &bound.edges)? {
                let mut trims = Vec::new();
                for (edge, forward) in chain {
                    if !matches!(edge.curve, crate::Curve::Line(..)) {
                        return Err(unsupported(
                            "this numerical family requires finite straight boundaries",
                        ));
                    }
                    let (a, b) = if forward {
                        (&edge.start, &edge.end)
                    } else {
                        (&edge.end, &edge.start)
                    };
                    let ai = vertex(&mut definition.vertices, &mut vertices, a, dec)?;
                    let bi = vertex(&mut definition.vertices, &mut vertices, b, dec)?;
                    let pair = [ai.min(bi), ai.max(bi)];
                    let index = if let Some(index) = edges.get(&pair) {
                        *index
                    } else {
                        let index = definition.edges.len();
                        let start = &definition.vertices[pair[0]].position;
                        let end = &definition.vertices[pair[1]].position;
                        let direction = crate::planar_arithmetic::sub(end, start, dec)?;
                        definition.edges.push(n::NumericalEdge {
                            key: edge.edge.clone(),
                            curve: Curve::Line(Line {
                                origin: point(start),
                                dir: vector(&direction),
                            }),
                            vertices: pair,
                            parameters: [Rational::zero(), Rational::one()],
                        });
                        edges.insert(pair, index);
                        index
                    };
                    trims.push(n::NumericalTrim {
                        tag: catallax_topology::numerical::CopyTag::Independent,
                        edge: index,
                        sense: if ai == pair[0] {
                            Sense::Same
                        } else {
                            Sense::Reversed
                        },
                        uv: [uv(&a.point, dec)?, uv(&b.point, dec)?],
                    });
                }
                loops.push(trims);
            }
        }
        definition.faces.push(n::NumericalFace {
            key: face.name.clone(),
            surface: Surface::Plane(Plane {
                origin: point(&plane.origin),
                normal: vector(&plane.axis),
                ref_dir: vector(&plane.ref_dir),
            }),
            sense: if face.same_sense {
                Sense::Same
            } else {
                Sense::Reversed
            },
            loops,
        });
    }
    Ok(definition)
}
