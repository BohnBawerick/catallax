//! Default tolerant B-reps: measured local tolerances and sampled native fits.
//! Certified construction remains a separate, higher-authority result.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use catallax_numbers::{Decider, Rational, Refusal};
use serde::Serialize;

use crate::ImportRefusal;
use crate::geometry_source::{AngleUnit, ParsedStep, step_extend_reachable, step_reachable};

use super::plain::Held;
use super::{Error, ToleranceOptions, TolerantBody, TolerantFile, healing};

mod evidence;
mod fit;
mod index;
mod step;

/// A local tolerance, in millimetres, backed by the stated sampled measurement.
#[derive(Clone, Debug, Serialize)]
pub struct EntityTolerance {
    /// Original source body identity.
    pub body: String,
    /// Vertex, edge or face.
    pub kind: &'static str,
    /// Original entity identity within the immutable source file.
    pub entity: String,
    /// Current local tolerance, including evaluation uncertainty.
    pub tolerance_mm: f64,
    /// Largest observed fit residual, not a whole-domain deviation bound.
    pub maximum_sample_residual_mm: f64,
    /// Number of measured sample incidences.
    pub samples: usize,
}

/// An actual sampled check. It supplies no unsampled geometric theorem.
#[derive(Clone, Debug, Serialize)]
pub struct SampledCheck {
    /// Source body.
    pub body: String,
    /// Original edge or face scope.
    pub scope: String,
    /// Check method and its sampled authority.
    pub check: &'static str,
    /// Number of actual samples.
    pub samples: usize,
    /// Largest observed residual including evaluation uncertainty.
    pub maximum_residual_mm: f64,
    /// Fits which reached the numerical stopping width.
    pub converged: usize,
}

/// One finite edge/surface correspondence sample, in original source parameters.
#[derive(Clone, Debug, Serialize)]
pub struct UvSample {
    /// Fraction along the finite source edge's chosen parameter interval.
    pub fraction: f64,
    /// Native source curve chart and parameter.
    pub curve: super::native::NativeLocation,
    /// Native surface chart and UV.
    pub surface: super::native::NativeLocation,
    /// Final physical curve correspondence residual in millimetres. In a
    /// body taken with the tolerance its file recorded, that tolerance:
    /// nothing was measured.
    pub residual_mm: f64,
    /// Final topology-vertex incidence at a boundary endpoint, in millimetres.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub vertex_residual_mm: Option<f64>,
    /// Numerical convergence status, not a proof of a nearest point.
    pub converged: bool,
}

/// A finite native trim, retaining original source geometry and its UV samples.
#[derive(Clone, Debug, Serialize)]
pub struct NativeTrim {
    /// Source body containing this edge use.
    pub body: String,
    /// Source face.
    pub face: String,
    /// Source boundary index.
    pub boundary: usize,
    /// Position in the repaired boundary, including inserted pole edges.
    pub use_index: usize,
    /// Original shared edge name.
    pub edge: String,
    /// Traversal against the source EDGE_CURVE.
    pub forward: bool,
    /// Original PCURVE used as a seed, if available.
    pub source_pcurve: Option<u64>,
    /// Actual native correspondence samples.
    pub samples: Vec<UvSample>,
    /// Rebuilt boundary trace, rather than a retained source PCURVE.
    pub reconstructed: bool,
    /// Plane projection keeps the source spline's exact knots and weights.
    pub projected: Option<ProjectedTrace>,
    /// The source PCURVE at the parameter of its 3D curve, where the gap
    /// rule for imports gave the use one (decision Q9). It replaces the
    /// source PCURVE as the use's face copy.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reparametrised: Option<ReparametrisedTrace>,
}

/// A face copy in the parameter of its 3D curve: a polynomial B-spline in the
/// surface's original UV units, with knots in the 3D curve's native
/// parameter.
#[derive(Clone, Debug, Serialize)]
pub struct ReparametrisedTrace {
    /// Polynomial degree.
    pub degree: usize,
    /// Full knot vector, ascending.
    pub knots: Vec<f64>,
    /// Controls in the surface's original UV units.
    pub controls: Vec<[f64; 2]>,
    /// Spans the change of parameter took.
    pub spans: usize,
}

impl ReparametrisedTrace {
    /// The UV at a parameter of the 3D curve, by de Boor's recurrence
    /// (Piegl and Tiller, "The NURBS Book", algorithm A3.1). Past either end
    /// the end span's polynomial continues.
    pub fn uv(&self, parameter: f64) -> [f64; 2] {
        let (degree, knots) = (self.degree, &self.knots);
        let last = self.controls.len() - 1;
        let mut span = degree;
        while span < last && parameter >= knots[span + 1] {
            span += 1;
        }
        let mut points: Vec<[f64; 2]> = self.controls[span - degree..=span].to_vec();
        for round in 1..=degree {
            for index in (round..=degree).rev() {
                let low = knots[span + index - degree];
                let high = knots[span + 1 + index - round];
                let share = (parameter - low) / (high - low);
                points[index] = std::array::from_fn(|axis| {
                    (1.0 - share) * points[index - 1][axis] + share * points[index][axis]
                });
            }
        }
        points[degree]
    }
}

/// What the gap rule for imports read of one edge use that carries a source
/// PCURVE (decision Q9, and section 4.2 step 2 of the Checkpoint 2
/// decisions): "measure the geometric gap both ways, reparametrise, then
/// continue with the same-parameter gap".
#[derive(Clone, Debug, Serialize)]
pub struct NativeImportGap {
    /// Source body.
    pub body: String,
    /// Source face.
    pub face: String,
    /// Source edge.
    pub edge: String,
    /// Source boundary index.
    pub boundary: usize,
    /// Position in the boundary.
    pub use_index: usize,
    /// The source PCURVE that was read.
    pub source_pcurve: u64,
    /// Rule T4's tolerance of the same-parameter gap of the source PCURVE,
    /// as the A+ checker read it, in millimetres.
    pub parametric_mm: f64,
    /// The geometric gap, the larger of its two directions with its
    /// rounding error, in millimetres. Absent where the rule leaves the use
    /// as it is: a tolerance at rule T1's least floor, or a straight
    /// residual.
    pub geometric_mm: Option<f64>,
    /// Rule T4's tolerance of the same-parameter gap of the copy in the 3D
    /// curve's parameter, where one was made, in millimetres.
    pub reparametrised_mm: Option<f64>,
    /// `as-imported`, `geometric`, `reparametrised` or `not-lowered`.
    pub outcome: &'static str,
    /// Whether the copy the rule read is the use's face copy. `false` where
    /// this admission then rebuilt the trace from the 3D curve, so the
    /// reading describes a copy the use no longer has.
    pub kept: bool,
    /// Work this use counted against the one allowance of its edge.
    pub work: u64,
}

/// A plane trace that preserves the source curve's parameterization.
#[derive(Clone, Debug, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum ProjectedTrace {
    /// Projected source spline with unchanged exact knots and weights.
    Spline {
        /// Source 3D B-spline basis.
        source_curve: u64,
        /// Measured native plane coordinates of its controls.
        controls: Vec<[f64; 2]>,
    },
    /// Analytic conic in the plane's original UV units.
    Conic {
        /// UV centre.
        centre: [f64; 2],
        /// Unit UV directions for cosine and sine, including reflected frames.
        axes: [[f64; 2]; 2],
        /// Radii along those directions.
        radii: [f64; 2],
    },
}

/// Sampled natural closure of an edgeless native face.
#[derive(Clone, Debug, Serialize)]
pub struct NativeDomain {
    /// Source body.
    pub body: String,
    /// Source face.
    pub face: String,
    /// Original source parameter limits, one [minimum, maximum] per axis.
    pub bounds: [[f64; 2]; 2],
}

/// A numerical warning retained on the result rather than promoted to a theorem.
#[derive(Clone, Debug, Serialize)]
pub struct NativeWarning {
    /// Owning source body; absent only for document-wide authority limitations.
    pub body: Option<String>,
    /// Source scope.
    pub scope: String,
    /// Stable diagnostic code.
    pub code: &'static str,
    /// Actual limitation of the measurement or source interpretation.
    pub detail: String,
}

/// Complete lower-tier provenance. Geometry and source hashes stay immutable.
#[derive(Clone, Debug, Serialize)]
pub struct TolerantEvidence {
    /// Versioned numerical method.
    pub method: &'static str,
    /// Immutable source identity.
    pub source_sha256: String,
    /// The tier never grants certified Model authority.
    pub authority: &'static str,
    /// All measured local entity tolerances.
    pub tolerances: Vec<EntityTolerance>,
    /// Completed numerical checks.
    pub sampled_checks: Vec<SampledCheck>,
    /// Actual topology repairs.
    pub repairs: Vec<healing::HealingChange>,
    /// Completed discrete topology checks.
    pub topology_checks: Vec<healing::HealingCheck>,
    /// Original measured topology-repair displacements.
    pub topology_measurements: Vec<healing::HealingMeasurement>,
    /// Explicit remaining limitations, not suppressed admission errors.
    pub warnings: Vec<NativeWarning>,
    /// Finite source-native edge/face correspondences.
    pub native_trims: Vec<NativeTrim>,
    /// Natural domains whose opposing rims or poles were sampled for closure.
    pub native_domains: Vec<NativeDomain>,
    /// The gap rule's reading of every edge use that carries a source
    /// PCURVE the checker reads.
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub import_gaps: Vec<NativeImportGap>,
}

impl TolerantEvidence {
    /// Drops what the evidence says of these bodies.
    fn leave_out(&mut self, bodies: &BTreeSet<&str>) {
        if bodies.is_empty() {
            return;
        }
        let kept = |body: &String| !bodies.contains(body.as_str());
        self.tolerances.retain(|row| kept(&row.body));
        self.sampled_checks.retain(|row| kept(&row.body));
        self.repairs.retain(|row| !bodies.contains(row.body()));
        self.topology_checks.retain(|row| kept(&row.body));
        self.topology_measurements.retain(|row| kept(&row.body));
        self.warnings
            .retain(|row| row.body.as_ref().is_none_or(kept));
        self.native_trims.retain(|row| kept(&row.body));
        self.native_domains.retain(|row| kept(&row.body));
        self.import_gaps.retain(|row| kept(&row.body));
    }
    /// Adds another admission's evidence on the bodies of the same source. What
    /// both say of the document is said once.
    fn extend(&mut self, other: Self) {
        self.tolerances.extend(other.tolerances);
        self.sampled_checks.extend(other.sampled_checks);
        self.repairs.extend(other.repairs);
        self.topology_checks.extend(other.topology_checks);
        self.topology_measurements
            .extend(other.topology_measurements);
        let of_bodies = |row: &NativeWarning| row.body.is_some();
        self.warnings
            .extend(other.warnings.into_iter().filter(of_bodies));
        self.native_trims.extend(other.native_trims);
        self.native_domains.extend(other.native_domains);
        self.import_gaps.extend(other.import_gaps);
    }
    fn checkpoint(&self) -> [usize; 9] {
        [
            self.tolerances.len(),
            self.sampled_checks.len(),
            self.repairs.len(),
            self.topology_checks.len(),
            self.topology_measurements.len(),
            self.warnings.len(),
            self.native_trims.len(),
            self.native_domains.len(),
            self.import_gaps.len(),
        ]
    }
    fn rollback(&mut self, lengths: [usize; 9]) {
        self.tolerances.truncate(lengths[0]);
        self.sampled_checks.truncate(lengths[1]);
        self.repairs.truncate(lengths[2]);
        self.topology_checks.truncate(lengths[3]);
        self.topology_measurements.truncate(lengths[4]);
        self.warnings.truncate(lengths[5]);
        self.native_trims.truncate(lengths[6]);
        self.native_domains.truncate(lengths[7]);
        self.import_gaps.truncate(lengths[8]);
    }
}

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
    recorded_mm: Option<Rational>,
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
    /// What the reader measured of each edge, or nothing where it took the file's
    /// word.
    pub(super) fn gaps(&self) -> &[super::gaps::EdgeGap] {
        &self.gaps
    }
    /// Takes what was measured of this body elsewhere.
    pub(super) fn set_gaps(&mut self, gaps: Vec<super::gaps::EdgeGap>) {
        self.gaps = gaps;
    }
    /// The tolerance the file recorded at export, where this body was taken
    /// with it and nothing was measured (check once, roadmap item 3.0A
    /// step 5). `None` for a body that was measured.
    pub fn recorded_tolerance_mm(&self) -> Option<&Rational> {
        self.recorded_mm.as_ref()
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

/// Rebuilt native STEP bytes and their exact source-body root bindings.
/// The file has sampled tolerant authority, not certified Model authority.
#[derive(Debug)]
pub struct NativeStepFile {
    bytes: Vec<u8>,
    body_roots: Vec<Vec<u64>>,
    checks: Vec<SampledCheck>,
}
impl NativeStepFile {
    /// Actual serialized bytes.
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }
    /// STEP instance IDs of every material root per source body, in input order.
    pub fn source_body_roots(&self) -> &[Vec<u64>] {
        &self.body_roots
    }
    /// Export-time native UV correspondence measurements.
    pub fn checks(&self) -> &[SampledCheck] {
        &self.checks
    }
    /// Consume the file without copying its bytes.
    pub fn into_bytes(self) -> Vec<u8> {
        self.bytes
    }
}

#[derive(Serialize)]
struct ExportEvidence<'a> {
    export_scope: &'static str,
    source_bodies: Option<&'a [usize]>,
    source_body_roots: &'a [Vec<u64>],
    source_document_evidence: evidence::Scope<'a>,
    export_checks: &'a [SampledCheck],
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
    /// Cut a measured wire crossing.
    CrossingCut,
    /// Fit face coordinates to the source carriers.
    SurfaceFit,
    /// Reconstruct a missing or inconsistent face trace.
    TraceRebuild,
    /// Insert a measured collapsed pole boundary.
    PoleBoundary,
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

/// The carriers of bodies the plain pass opened. That pass reads the source in
/// binary64 and compiles none, so they are compiled when a display or an
/// export first reads the body ([`TolerantImport::compile_carriers`]).
#[derive(Debug, Default)]
struct LateCarriers {
    curves: BTreeMap<u64, OnceLock<super::native::NativeCurve>>,
    surfaces: BTreeMap<u64, OnceLock<super::native::NativeSurface>>,
}

/// A tolerant source document, including its original occurrence graph.
#[derive(Debug)]
pub struct TolerantImport {
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    bodies: Vec<TolerantSolid>,
    evidence: TolerantEvidence,
    carriers: fit::Carriers,
    late: LateCarriers,
    body_errors: Vec<Option<NativeBodyFailure>>,
    rows: OnceLock<index::Rows>,
    shared: OnceLock<index::Shared>,
}
impl TolerantImport {
    fn rows(&self) -> &index::Rows {
        self.rows.get_or_init(|| index::Rows::read(&self.evidence))
    }
    /// The changes made to one body, of the given source name.
    pub(super) fn repairs_of(&self, body: &str) -> impl Iterator<Item = &healing::HealingChange> {
        (self.rows().of(body)[2].iter()).map(|&row| &self.evidence.repairs[row])
    }
    fn shared_entities(&self, dec: &mut Decider) -> Result<&index::Shared, Error> {
        if let Some(shared) = self.shared.get() {
            return Ok(shared);
        }
        let bodies = (self.source.bodies.iter())
            .filter_map(|body| body.name().strip_prefix('#')?.parse().ok())
            .collect();
        let (scale, angles) = (&self.source.mm_per_unit, &self.carriers.angles);
        let shared = index::Shared::read(&self.parsed, scale, angles, &bodies, dec)?;
        Ok(self.shared.get_or_init(|| shared))
    }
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
        let stated = self
            .bodies
            .get(index)
            .and_then(TolerantSolid::recorded_tolerance_mm);
        self.filled_with(index, stated, dec)
    }
    /// [`Self::filled`] with the tolerance that the file states, whether or not
    /// the body was taken with it.
    pub(super) fn filled_with(
        &self,
        index: usize,
        stated: Option<&Rational>,
        dec: &mut Decider,
    ) -> Result<super::Filled, Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("import.tolerant-broken-reference", "no such body"))?;
        super::filled::fill(
            &self.parsed,
            &self.source.mm_per_unit,
            &self.carriers.angles,
            &body.body,
            super::filled::Asked {
                stated,
                ..super::filled::Asked::KEPT
            },
            dec,
        )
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
        if self.carriers.angles != AngleUnit::Radians {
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
    /// All measured tolerances, samples, repairs and limitations.
    pub fn evidence(&self) -> &TolerantEvidence {
        &self.evidence
    }
    /// Actual immutable source identity.
    pub fn source_sha256(&self) -> &str {
        &self.evidence.source_sha256
    }
    /// Rebuild the source document's B-reps and preserve occurrence placement.
    /// The file explicitly carries the tolerant label and per-entity evidence.
    pub fn export_step(&self, dec: &mut Decider) -> Result<NativeStepFile, Error> {
        if self.bodies.len() != self.source.bodies.len() {
            return Err(invalid(
                "import.tolerant-incomplete-document",
                "export usable bodies separately while siblings remain source surfaces",
            ));
        }
        let built = step::rebuild(self, &self.bodies, dec)?;
        let metadata = serde_json::to_string(&ExportEvidence {
            export_scope: "source_document",
            source_bodies: None,
            source_body_roots: &built.body_roots,
            source_document_evidence: evidence::Scope::whole(&self.evidence),
            export_checks: &built.checks,
        })
        .map_err(|error| Refusal::new("import.tolerant-evidence", error.to_string()))?;
        let bytes = self.parsed.write_step_graph(
            &built.changes,
            self.parsed.schemas()?,
            &metadata,
            None,
            Vec::new(),
            crate::geometry_source::StepGraphKind::Native(self.moved_note(&self.bodies)),
            dec,
        )?;
        Ok(NativeStepFile {
            bytes,
            body_roots: built.body_roots,
            checks: built.checks,
        })
    }
    /// How far healing moved a corner of these bodies, in the file's length unit, for a
    /// copy of them to say. None where it moved none.
    pub(super) fn moved_note(&self, bodies: &[TolerantSolid]) -> Option<f64> {
        let moved = bodies.iter().map(|body| body.body.moved_mm()).max()?;
        let written = (moved / self.source.mm_per_unit.clone()).to_f64_nearest();
        (written > 0.0).then_some(written)
    }

    /// The entities of one body in a product of its own: the new ones, with what they
    /// reach in the source graph, and its shape definition and representation.
    pub(super) fn standalone_body(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<(step::Rebuilt, [u64; 2]), Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("import.tolerant-body-index", "body index is out of range"))?;
        super::edit::check_volume(self, index, dec)?;
        let mut built = step::rebuild(self, std::slice::from_ref(body), dec)?;
        let (root, representation) = step::standalone_frame(
            self,
            &mut built.changes,
            body.name(),
            &built.body_roots[0],
            dec,
        )?;
        // A body that closes only once it is sewn has the marks of its file still. On
        // which side its faces lie can be told now, and must be before it is given out.
        let unread = body.sided().is_none()
            && (body.name().strip_prefix('#'))
                .and_then(|id| id.parse().ok())
                .is_some_and(|id| self.parsed.sides_unread(id));
        if unread && body.kind() == catallax_topology::BodyKind::Solid {
            let source = self.parsed.source_graph();
            let reached = step_reachable(source, &built.changes, &[root], dec)?;
            let own = reached.into_iter().map(|id| {
                let new = built.changes.remove(&id);
                (id, new.unwrap_or_else(|| source[&id].clone()))
            });
            let alone = ParsedStep::from_graph(own.collect());
            built.changes = alone.in_place(dec)?.into_graph();
        }
        Ok((built, [root, representation]))
    }

    /// Export selected body-local geometry. Product occurrences and unrelated
    /// bodies are excluded; use `export_step` to preserve the source document.
    pub fn export_body(&self, index: usize, dec: &mut Decider) -> Result<NativeStepFile, Error> {
        let (built, [root, _]) = self.standalone_body(index, dec)?;
        let body = &self.bodies[index];
        let metadata = serde_json::to_string(&ExportEvidence {
            export_scope: "body_local_geometry",
            source_bodies: Some(&[body.source_index]),
            source_body_roots: &built.body_roots,
            source_document_evidence: evidence::Scope::of(
                &self.evidence,
                self.rows().of(body.name()),
            ),
            export_checks: &built.checks,
        })
        .map_err(|error| Refusal::new("import.tolerant-evidence", error.to_string()))?;
        let mut reached = BTreeSet::new();
        step_extend_reachable(
            self.parsed.source_graph(),
            &built.changes,
            &[root],
            &mut reached,
            dec,
        )?;
        let bytes = self.parsed.write_step_graph(
            &built.changes,
            self.parsed.schemas()?,
            &metadata,
            Some(reached),
            Vec::new(),
            crate::geometry_source::StepGraphKind::Native(
                self.moved_note(std::slice::from_ref(body)),
            ),
            dec,
        )?;
        Ok(NativeStepFile {
            bytes,
            body_roots: built.body_roots,
            checks: built.checks,
        })
    }

    /// Source-to-OCCT dimensional factors for independent native export checks.
    /// These describe source units, not an adjustment made by a repair.
    pub fn source_unit_factors(&self) -> [f64; 3] {
        let angle = match &self.carriers.angles {
            AngleUnit::Radians => 1.0,
            AngleUnit::Degrees => std::f64::consts::PI / 180.0,
            AngleUnit::ScaledRadians(scale) => scale.to_f64_nearest(),
        };
        [self.source.mm_per_unit.to_f64_nearest(), angle, 1.0]
    }
    /// The source's plane-angle unit.
    pub(super) fn angles(&self) -> &AngleUnit {
        &self.carriers.angles
    }
    /// The shared parsed file and its body definitions.
    pub(super) fn shared(&self) -> (Arc<ParsedStep>, Arc<TolerantFile>) {
        (Arc::clone(&self.parsed), Arc::clone(&self.source))
    }
    /// Original parsed geometry and occurrence declarations for native display.
    pub fn parsed_source(&self) -> &ParsedStep {
        &self.parsed
    }
    /// Already compiled physical source surface, in its original native UV.
    pub fn native_surface(&self, entity: u64) -> Option<&super::native::NativeSurface> {
        self.carriers
            .surfaces
            .get(&entity)
            .map(Arc::as_ref)
            .or_else(|| self.late.surfaces.get(&entity)?.get())
    }
    /// Already compiled source curve, without a finite-edge proof requirement.
    pub fn native_curve(&self, entity: u64) -> Option<&super::native::NativeCurve> {
        self.carriers
            .curves
            .get(&entity)
            .map(Arc::as_ref)
            .or_else(|| self.late.curves.get(&entity)?.get())
    }
    /// Takes the bodies another admission of the same source took, in place of
    /// its own, with what that says of the ones it refused. What was measured of a
    /// body stays with it: the other took its file's word.
    fn take_over(&mut self, mut other: Self) {
        for body in &mut other.bodies {
            let own = |known: &&mut TolerantSolid| known.source_index == body.source_index;
            if let Some(known) = self.bodies.iter_mut().find(own) {
                body.gaps = std::mem::take(&mut known.gaps);
            }
        }
        self.rows.take();
        let mut own = vec![true; self.source.bodies.len()];
        for body in &other.bodies {
            own[body.source_index] = false;
        }
        self.keep(&own);
        self.evidence.extend(other.evidence);
        self.bodies.extend(other.bodies);
        self.bodies
            .sort_unstable_by_key(TolerantSolid::source_index);
        self.carriers.curves.extend(other.carriers.curves);
        self.carriers.surfaces.extend(other.carriers.surfaces);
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
        self.rows.take();
        self.bodies.retain(|body| kept[body.source_index]);
        for (error, kept) in self.body_errors.iter_mut().zip(kept) {
            error.take_if(|_| !kept);
        }
        let source = Arc::clone(&self.source);
        let dropped = std::iter::zip(&source.bodies, kept)
            .filter(|(_, kept)| !**kept)
            .map(|(body, _)| body.name())
            .collect();
        self.evidence.leave_out(&dropped);
    }
    /// Compiles the carriers of one body that its opening did not, on the
    /// caller's allowance. [`Self::native_surface`] and
    /// [`Self::native_curve`] answer for every carrier of the body after it.
    pub fn compile_carriers(&self, index: usize, dec: &mut Decider) -> Result<(), Error> {
        use crate::geometry_source::Topology;
        let (scale, angles) = (&self.source.mm_per_unit, &self.carriers.angles);
        if self.late.curves.is_empty() && self.late.surfaces.is_empty() {
            return Ok(());
        }
        let Some(solid) = self.bodies.get(index) else {
            return Ok(());
        };
        let names = solid.body.edges.iter().map(|edge| &edge.name).chain(
            solid
                .body
                .shells
                .iter()
                .flat_map(|shell| &shell.faces)
                .map(|face| &face.name),
        );
        for entity in names.filter_map(|name| name.strip_prefix('#')?.parse().ok()) {
            let carrier = match self.parsed.topology(entity, dec)? {
                Topology::Edge { curve, .. } => curve,
                Topology::Face { surface, .. } => surface,
                _ => None,
            };
            let Some(carrier) = carrier else {
                continue;
            };
            if let Some(slot) = self.late.curves.get(&carrier)
                && self.native_curve(carrier).is_none()
            {
                let curve = super::native::NativeCurve::from_source(
                    &self.parsed,
                    carrier,
                    scale,
                    angles.clone(),
                    dec,
                )?;
                slot.get_or_init(|| curve);
            }
            if let Some(slot) = self.late.surfaces.get(&carrier)
                && self.native_surface(carrier).is_none()
            {
                let surface = super::native::NativeSurface::from_source(
                    &self.parsed,
                    carrier,
                    scale,
                    angles.clone(),
                    dec,
                )?;
                slot.get_or_init(|| surface);
            }
        }
        Ok(())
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

/// Admit a separately labelled tolerant document without whole-domain proof gates.
/// Request deadlines and externally installed budgets remain effective.
///
/// A file that records its tolerance is taken with it (check once); see
/// [`crate::recorded`] and [`TolerantSolid::recorded_tolerance_mm`].
pub fn import_step(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    let (parsed, source, angles) = prepare(bytes, expected_sha256, options, dec)?;
    let recorded = parsed.recorded_tolerance(&source.mm_per_unit);
    let imported = admit(
        parsed,
        source,
        angles,
        AdmissionPolicy::Repair,
        recorded.as_ref(),
        dec,
    )?;
    if imported.bodies.is_empty() {
        return Err(imported
            .body_errors
            .into_iter()
            .flatten()
            .next()
            .map(|failure| failure.error)
            .unwrap_or_else(|| {
                invalid(
                    "import.tolerant-broken-topology",
                    "source contains no usable body",
                )
            }));
    }
    Ok(imported)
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
    let recorded = parsed
        .recorded_tolerance(&source.mm_per_unit)
        .ok_or_else(|| {
            invalid(
                "import.invalid-tolerances",
                "the written file records no tolerance",
            )
        })?;
    catallax_numbers::Ball::with_series_reciprocals(|| {
        admit_rounds(
            parsed,
            source,
            angles,
            &[Round::Recorded],
            None,
            Some(&recorded),
            Some(written),
            dec,
        )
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

pub(crate) enum AdmissionPolicy<'a> {
    /// Every sample enclosed, traces followed to the starting tolerance and
    /// boundaries repaired, for [`import_step`].
    Repair,
    /// What an opening takes, for the bodies marked.
    Opening(&'a [bool]),
}

/// One pass over the bodies still to be admitted.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Round {
    /// Check once: the file records its tolerance, so each use's face copy
    /// is read as written and nothing is measured. A body this pass cannot
    /// take keeps the plain pass's solid, or is measured by the pass after
    /// it.
    Recorded,
    /// Every entity is measured (rule T3), with boundary repair.
    Measured,
    /// The topology and stations of a measured pass, read from the source's
    /// own forms in binary64 ([`fit::plain`]). What it finds is in the body's
    /// tolerances.
    Plain,
}

/// How many times the allowance a round starts with it may give back
/// before it tries the rest of its bodies as before ([`over_rounds`]).
const GIVE_BACK: u64 = 4;

/// What one try of one body in one round ended in.
enum Tried<T> {
    Admitted(T),
    /// Refused by its source, its edges' caps or the request's allowance.
    Refused(NativeBodyFailure),
    /// It ran out of its share of the request's allowance, or of all of it.
    /// The try gave back the `given_back` units it charged and left no
    /// evidence behind.
    Stopped {
        failure: NativeBodyFailure,
        given_back: u64,
    },
}

/// Runs the rounds over the source bodies. `attempt` tries one body in one
/// round, under a share of the request's allowance where one is given.
/// `needed`, where given, says which bodies are tried at all. `left` is what
/// the request's allowance has left, if it has one. A round is not started
/// once `exhausted` says the request's allowance is spent.
///
/// A body one round admits is not tried again, and a body one round refuses
/// is tried by the next.
///
/// A round shares the request's allowance between its bodies, so that one
/// body cannot spend what a later body needs (ROADMAP 6.1). It tries them
/// in passes, in source order. In a pass each body may spend an even share
/// of what the pass has left: what the request has left, less what bodies
/// stopped earlier in the pass gave back, over the bodies still to try in
/// the pass. A body that runs out of its share gives back what it charged
/// and is tried again in the next pass, with the other bodies that ran out.
/// A pass that ends no body is followed by a last one, in which each body
/// may spend all the request has left, and a body that runs out of that
/// gives it back too and is refused for want of work. So a body that never
/// finishes leaves the next body the allowance it found. When a later round
/// remains and another body could still be admitted in it, a body that would
/// run in a shared pass with all the request has left and no share runs
/// under `shared_attempt` with all of it and gives it back if it runs out,
/// so the request is not exhausted and the later round still runs. A pass
/// in which no body got less than the request had left is not followed by a
/// last one.
///
/// The plain round costs a little for each edge, and no body works on for ever in
/// it. So there a body may spend half of what is left where that is more than an
/// even share: a file of many small bodies and a few large ones would read each
/// large one twice. The small ones come first there, so none of them goes short.
///
/// In the other rounds a body takes at most its share, so the share of each body
/// after it is no smaller: every body a pass tries may spend at least what the pass
/// started with over the number of bodies it tries. A pass charges and
/// gives back at most what it started with, and the last pass at most that
/// for each of its bodies. Once a round has given back more than
/// [`GIVE_BACK`] times the allowance it started with, it tries the rest of
/// its bodies as before, one after another with no share. More than, and not
/// as much as: tries that each give back all they could reach exactly that
/// many times it, and whether one of them stopped a unit short of its share
/// must not decide whether the next runs with one. A try gives back at most
/// what was left when it began, so a round does at most `GIVE_BACK + 2` times
/// that allowance's work. A shared pass sets a share of all the request
/// has left only for a try that protects a later round, and such a body is
/// not tried again in that round. Otherwise it sets no share at or above
/// what is left. So a file of one body, a request with no allowance and a
/// body that never reaches its share are read as before.
///
/// `order` holds each body once, in the order a round tries them.
///
/// Returns the admitted bodies in the order they were admitted and, by
/// source index, the last refusal of each body that was not.
fn over_rounds<T>(
    order: &[usize],
    rounds: &[Round],
    needed: Option<&[bool]>,
    mut attempt: impl FnMut(Round, usize, Option<u64>) -> Tried<T>,
    left: impl Fn() -> Option<u64>,
    exhausted: impl Fn() -> bool,
) -> (Vec<T>, Vec<Option<NativeBodyFailure>>) {
    let bodies = order.len();
    let mut admitted = Vec::with_capacity(bodies);
    let mut refusals: Vec<Option<NativeBodyFailure>> = (0..bodies).map(|_| None).collect();
    // Admitted.
    let mut ended = vec![false; bodies];
    for (number, round) in rounds.iter().enumerate() {
        let later_rounds_remain = number + 1 < rounds.len();
        let mut waiting: Vec<usize> = order
            .iter()
            .copied()
            .filter(|&index| !ended[index] && !needed.is_some_and(|needed| !needed[index]))
            .collect();
        // What this round may still give back: a unit past [`GIVE_BACK`] times
        // what it starts with, so that giving back exactly that leaves it.
        let mut to_give_back = left().map(|left| left.saturating_mul(GIVE_BACK).saturating_add(1));
        // Whether this pass shares the allowance; the last does not.
        let mut shared = true;
        let mut passes = 0usize;
        while !waiting.is_empty() {
            // A lone needed body among others is still tried first under half
            // the allowance: a capped try keeps what it fitted, gives its work
            // back, and the next pass may use all that is left.
            let cap_lone =
                round == Round::Plain && passes == 0 && past_first_body(waiting.len(), bodies);
            let mut stopped = Vec::new();
            let mut given_back = 0u64;
            // Whether a try in this pass got less than the request had left.
            let mut cut = false;
            for (place, &index) in waiting.iter().enumerate() {
                // Whether this try runs with all the request has left only
                // because a later round must still run.
                let mut whole = false;
                let protect = later_rounds_remain
                    && (0..bodies).any(|other| {
                        other != index
                            && !ended[other]
                            && !needed.is_some_and(|needed| !needed[other])
                    });
                let share = if to_give_back == Some(0) {
                    None
                } else if shared {
                    left().and_then(|left| {
                        let even = left.saturating_sub(given_back) / (waiting.len() - place) as u64;
                        let share = match round {
                            Round::Plain if cap_lone => left / 2,
                            Round::Plain => even.max(left / 2),
                            Round::Recorded | Round::Measured => even,
                        };
                        if share < left {
                            cut = true;
                            Some(share)
                        } else {
                            whole = protect;
                            protect.then_some(left)
                        }
                    })
                } else {
                    left()
                };
                match attempt(*round, index, share) {
                    Tried::Admitted(body) => {
                        ended[index] = true;
                        refusals[index] = None;
                        admitted.push(body);
                    }
                    Tried::Refused(failure) => {
                        refusals[index] = Some(failure);
                    }
                    Tried::Stopped {
                        failure,
                        given_back: units,
                    } => {
                        given_back = given_back.saturating_add(units);
                        to_give_back = to_give_back.map(|rest| rest.saturating_sub(units));
                        refusals[index] = Some(failure);
                        // A body that ran out of all there was is not tried
                        // again in this round.
                        if !whole {
                            stopped.push(index);
                        }
                    }
                }
            }
            if !shared || !cut {
                break;
            }
            shared = stopped.len() < waiting.len();
            waiting = stopped;
            passes += 1;
        }
        if exhausted() {
            break;
        }
    }
    (admitted, refusals)
}

fn past_first_body(waiting: usize, bodies: usize) -> bool {
    waiting == 1 && bodies > 1
}

/// `recorded_mm` is the tolerance the file recorded at export, if any
/// ([`crate::recorded`]).
pub(crate) fn admit(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    policy: AdmissionPolicy<'_>,
    recorded_mm: Option<&Rational>,
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    // Every enclosing sample of a circular carrier divides the terms of its
    // sine and cosine series by the same integers. Their reciprocals are the
    // same balls each time, so they are kept for the admission.
    catallax_numbers::Ball::with_series_reciprocals(|| {
        let run = |rounds: &[Round], needed: Option<&[bool]>, recorded_mm, dec: &mut Decider| {
            admit_rounds(
                Arc::clone(&parsed),
                Arc::clone(&source),
                angles.clone(),
                rounds,
                needed,
                recorded_mm,
                None,
                dec,
            )
            .map(|(import, _)| import)
        };
        let needed = match policy {
            AdmissionPolicy::Repair if recorded_mm.is_none() => {
                return run(&[Round::Measured], None, None, dec);
            }
            AdmissionPolicy::Repair => {
                return run(&[Round::Recorded, Round::Measured], None, recorded_mm, dec);
            }
            AdmissionPolicy::Opening(needed) => needed,
        };
        // Declared solids come before sheets in the plain pass: a sheet left
        // unadmitted is still kept as its surfaces, while a solid left out
        // loses its material. Run sheets only with what the solids did not need.
        let declares = |index: usize| source.bodies[index].declared_solid();
        let has_solids = (0..source.bodies.len()).any(|i| needed[i] && declares(i));
        let has_sheets = (0..source.bodies.len()).any(|i| needed[i] && !declares(i));
        let mut opened = if has_solids && has_sheets {
            let solids: Vec<bool> = (0..source.bodies.len())
                .map(|i| needed[i] && declares(i))
                .collect();
            let sheets: Vec<bool> = (0..source.bodies.len())
                .map(|i| needed[i] && !declares(i))
                .collect();
            let mut opened = run(&[Round::Plain], Some(&solids), None, dec)?;
            if !catallax_numbers::current_operation_work().exhausted {
                let later = catallax_numbers::optional_work(|| {
                    run(&[Round::Plain], Some(&sheets), None, dec)
                });
                match later.0 {
                    Ok(sheets) => opened.take_over(sheets),
                    Err(error) if super::native::control(&error) => {}
                    Err(error) => return Err(error),
                }
            }
            opened
        } else {
            run(&[Round::Plain], Some(needed), None, dec)?
        };
        if recorded_mm.is_some() && !catallax_numbers::current_operation_work().exhausted {
            let recorded = catallax_numbers::optional_work(|| {
                run(&[Round::Recorded], Some(needed), recorded_mm, dec)
            });
            match recorded.0 {
                Ok(recorded) => opened.take_over(recorded),
                Err(error) if super::native::control(&error) => {}
                Err(error) => return Err(error),
            }
        }
        Ok(opened)
    })
}

/// [`admit`] of the bodies `needed` marks, for an opening that dropped their
/// tolerant solids and did not keep the file's angle unit and recorded tolerance:
/// both are read again from the parsed source.
pub(crate) fn admit_again(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    needed: &[bool],
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    let (_, _, contexts) = parsed.native_inventory(dec)?;
    let angles = source_angles(&contexts)?;
    let recorded = parsed.recorded_tolerance(&source.mm_per_unit);
    admit(
        parsed,
        source,
        angles,
        AdmissionPolicy::Opening(needed),
        recorded.as_ref(),
        dec,
    )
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

/// [`admit`] with its rounds stated, and which bodies they try.
#[allow(clippy::too_many_arguments)]
fn admit_rounds(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    rounds: &[Round],
    needed: Option<&[bool]>,
    recorded_mm: Option<&Rational>,
    written: Option<&Written>,
    dec: &mut Decider,
) -> Result<(TolerantImport, Held), Error> {
    let mut fits = fit::Context::new(
        &parsed,
        &source.mm_per_unit,
        angles.clone(),
        Default::default(),
        source.options.maximum_mm.to_f64_nearest(),
    );
    fits.written = written;
    let mut evidence = TolerantEvidence {
        method: "catallax-tolerant-native-v1",
        source_sha256: source.source_sha256.clone(),
        authority: "tolerant: discrete topology and sampled native fits; no whole-domain certificate",
        tolerances: Vec::new(),
        sampled_checks: Vec::new(),
        repairs: Vec::new(),
        topology_checks: Vec::new(),
        topology_measurements: Vec::new(),
        warnings: Vec::new(),
        native_trims: Vec::new(),
        native_domains: Vec::new(),
        import_gaps: Vec::new(),
    };
    // The body tried last and whether it may be tried again, and what was read of each
    // other body that may be.
    let mut last = None;
    let mut waiting = BTreeMap::new();
    // One source body in one round: its topology repair, then its check.
    // Under a share, a try the share stops leaves the evidence as it found it.
    let attempt = |round: Round, source_index: usize, share: Option<u64>| -> Tried<TolerantSolid> {
        let original = &source.bodies[source_index];
        let recorded = match round {
            Round::Recorded => recorded_mm,
            Round::Measured | Round::Plain => None,
        };
        // What was read of a body is kept for as long as it may be tried again. A body
        // that ran out of its share would pay for all of it a second time. No other body
        // has a use for it. Of a file just written, all that was read is used again.
        if let Some((before, again)) = last.replace((source_index, true))
            && written.is_none()
            && before != source_index
        {
            let (plain, native) = waiting.remove(&source_index).unwrap_or_default();
            let held = (fits.reader.swap(plain), fits.swap(native));
            if again {
                waiting.insert(before, held);
            }
        }
        let checkpoint = evidence.checkpoint();
        let before = catallax_numbers::current_operation_work().used;
        fits.stage = NativeStage::BodyBuild;
        if catallax_numbers::current_operation_work().exhausted {
            return Tried::Refused(NativeBodyFailure {
                stage: NativeStage::RequestLimit,
                error: ImportRefusal::ResourceLimit.into(),
                work_used: 0,
            });
        }
        let mut candidate = || {
            let repaired = healing::repair_native_topology(
                original,
                healing::NativeSource {
                    parsed: &parsed,
                    scale: &source.mm_per_unit,
                    angles: &angles,
                },
                &mut fits.curves,
                &mut fits.reader,
                &mut fits.stage,
                dec,
            )?;
            if recorded.is_some() && !repaired.changes.is_empty() {
                // The record is of the file's own entities. A repaired
                // topology is not theirs, so the body is measured.
                return Err(invalid(
                    "import.tolerant-broken-topology",
                    "the file's topology needed a repair, so its recorded tolerance does not describe the repaired body",
                ));
            }
            evidence.repairs.extend(repaired.changes);
            evidence.topology_checks.extend(repaired.checks);
            evidence.topology_measurements.extend(repaired.measurements);
            for issue in repaired.issues {
                if issue.code.starts_with("shell.")
                    || issue.code.starts_with("wire.open")
                    || issue.code == "wire.empty-boundary"
                {
                    return Err(invalid(
                        "import.tolerant-non-manifold",
                        format!(
                            "{} {}: {}",
                            issue.body,
                            issue.scope,
                            issue.code.replace('.', " ")
                        ),
                    ));
                }
                evidence.warnings.push(NativeWarning {
                    body: Some(issue.body),
                    scope: issue.scope,
                    code: "topology-repair-limitation",
                    detail: issue.code,
                });
            }
            let mut body = repaired.candidate;
            // The record of a file is of its edges as they are.
            if recorded.is_none() {
                for name in healing::slits::settle_loose_seams(&mut body, &mut fits.reader, dec)? {
                    evidence.warnings.push(NativeWarning {
                        body: Some(body.name.clone()),
                        scope: name,
                        code: "loose-seam-redrawn",
                        detail: "It ended beside the point where its surface closes, and is drawn to that point.".into(),
                    });
                }
            }
            if recorded.is_none() {
                for name in healing::poles::settle_corners(&mut body, &mut fits.reader, dec)? {
                    evidence.warnings.push(NativeWarning {
                        body: Some(body.name.clone()),
                        scope: name,
                        code: "corner-put-on-pole",
                        detail: "Its corner was beside the point where the surface closes. It is put there, and the edge is drawn to it.".into(),
                    });
                }
            }
            let mut gaps = Vec::new();
            let counts = match (round, recorded) {
                (Round::Plain, _) => {
                    let (fits, evidence) = (&mut fits, &mut evidence);
                    let (counts, measured) =
                        fit::plain::check_body(fits, &mut body, evidence, dec)?;
                    gaps = measured;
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
                    counts
                }
                (_, Some(recorded)) => {
                    fit::check_recorded_body(&mut fits, &mut body, &mut evidence, recorded, dec)?
                }
                _ => fit::check_body(&mut fits, &mut body, &mut evidence, dec)?,
            };
            // The file does not say which corners were moved before it was written, so
            // each may have been.
            if let Some(moved) = parsed.recorded_moved(&source.mm_per_unit) {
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
                recorded_mm: recorded.cloned(),
                gaps,
                sided: repaired.sided,
            })
        };
        let (candidate, given_back) = match share {
            Some(units) => catallax_numbers::shared_attempt(units, candidate),
            None => (candidate(), None),
        };
        if let Some(given_back) = given_back {
            evidence.rollback(checkpoint);
            return Tried::Stopped {
                failure: NativeBodyFailure {
                    stage: fits.stage,
                    error: ImportRefusal::ResourceLimit.into(),
                    work_used: given_back,
                },
                given_back,
            };
        }
        let candidate = candidate.map_err(|error| {
            evidence.rollback(checkpoint);
            if recorded.is_some() && !super::native::control(&error) {
                // Another pass follows. This says why the file's record was
                // not used.
                evidence.warnings.push(NativeWarning {
                    body: Some(original.name.clone()),
                    scope: "body".into(),
                    code: "recorded-tolerance-unused",
                    detail: format!(
                        "the file records a tolerance, but this reader could not take the body as written at {:?} ({error:?}); it is measured instead",
                        fits.stage
                    ),
                });
            }
            NativeBodyFailure {
                stage: fits.stage,
                error,
                work_used: catallax_numbers::current_operation_work()
                    .used
                    .saturating_sub(before),
            }
        });
        let later = rounds.last() != Some(&round);
        last = Some((source_index, candidate.is_err() && later));
        match candidate {
            Ok(body) => Tried::Admitted(body),
            Err(failure) => Tried::Refused(failure),
        }
    };
    // The plain round takes small bodies first, so that where the allowance does not
    // reach for all, it reaches for as many as it can.
    let mut order: Vec<usize> = (0..source.bodies.len()).collect();
    if rounds.contains(&Round::Plain) {
        let sizes: Vec<usize> = source.bodies.iter().map(face_count).collect();
        // A sheet left unadmitted is still kept as its surfaces; a solid left
        // unadmitted loses its material. Take the declared solids first, so a
        // file of many sheets cannot spend the allowance before its solids.
        order.sort_by_key(|&index| (!source.bodies[index].declared_solid(), sizes[index]));
    }
    let (mut bodies, body_errors) = over_rounds(
        &order,
        rounds,
        needed,
        attempt,
        catallax_numbers::operation_work_left,
        || catallax_numbers::current_operation_work().exhausted,
    );
    bodies.sort_unstable_by_key(TolerantSolid::source_index);
    evidence.warnings.push(NativeWarning {
        body: None,
        scope: "document".into(),
        code: "sampled-authority",
        detail: "Native edge/surface fits are sampled. Global embedding, unsampled self-intersection and a complete source-to-result deviation bound are not claimed.".into(),
    });
    let (carriers, mut reader) = fits.into_carriers();
    let held = reader.swap(Held::default());
    let [curves, surfaces] = reader.into_read();
    let late = LateCarriers {
        curves: curves.into_iter().map(|id| (id, OnceLock::new())).collect(),
        surfaces: surfaces
            .into_iter()
            .map(|id| (id, OnceLock::new()))
            .collect(),
    };
    let import = TolerantImport {
        late,
        parsed,
        source,
        bodies,
        evidence,
        carriers,
        body_errors,
        rows: OnceLock::new(),
        shared: OnceLock::new(),
    };
    Ok((import, held))
}

#[cfg(test)]
#[path = "../../tests/common/topped_tube.rs"]
mod topped_tube;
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
    fn a_spent_request_and_a_body_that_is_not_needed_are_as_before() {
        // A body that is not needed is never tried, and no round starts once
        // the request's allowance is spent: a failure of the first round then
        // stands, as it did.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            &[0, 1],
            &[Round::Recorded, Round::Measured],
            Some(&[false, true]),
            |round, body, _| {
                tried.push((round == Round::Measured, body));
                Tried::<usize>::Refused(refused("import.tolerant-fit"))
            },
            || Some(0),
            || true,
        );
        assert_eq!(tried, [(false, 1)]);
        assert!(admitted.is_empty());
        assert!(refusals[0].is_none() && refusals[1].is_some());
    }

    #[test]
    fn tries_that_give_back_all_they_could_leave_the_next_one_its_share() {
        // Four bodies that never finish, each stopped exactly at its share:
        // the shared pass gives back the allowance once and the first three
        // tries of the last pass three times more. That is [`GIVE_BACK`]
        // times it and no more, so the fourth still runs under a share and
        // gives its work back. With no share it would spend the request, and
        // what follows the round would find nothing left.
        let shares = |bodies: usize| {
            let mut tried = Vec::new();
            over_rounds(
                &(0..bodies).collect::<Vec<_>>(),
                &[Round::Recorded],
                None,
                |_, body, share| {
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
                || false,
            );
            tried
        };
        assert_eq!(
            shares(4),
            [
                (0, Some(10)),
                (1, Some(10)),
                (2, Some(10)),
                (3, Some(10)),
                (0, Some(40)),
                (1, Some(40)),
                (2, Some(40)),
                (3, Some(40)),
            ]
        );
        // A fifth body is past it: the round has given back more, and that
        // body is tried as before, with no share.
        assert_eq!(shares(5).last(), Some(&(4, None)));
    }

    #[test]
    fn bodies_that_ran_out_are_tried_again_and_after_a_pass_that_ends_none_each_may_spend_all() {
        // The request has 30 units left throughout: the stopped tries give
        // back what they charged and the admitted body charges nothing. The
        // first two bodies need 20 units, the third needs none.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            &[0, 1, 2],
            &[Round::Recorded],
            None,
            |_, body, share| {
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
            || false,
        );
        assert_eq!(
            tried,
            [
                // Even shares of what the pass has left.
                (0, Some(10)),
                (1, Some(10)),
                (2, Some(10)),
                // The stopped bodies again: the pass ended a body.
                (0, Some(15)),
                (1, Some(15)),
                // That pass ended none, so in the last each may spend all.
                (0, Some(30)),
                (1, Some(30)),
            ]
        );
        assert_eq!(admitted, [2, 0, 1]);
        assert!(refusals.iter().all(Option::is_none));
    }

    #[test]
    fn a_lone_plain_body_is_capped_before_its_second_try() {
        let mut tried = Vec::new();
        let (admitted, _) = over_rounds(
            &[0, 1],
            &[Round::Plain],
            Some(&[true, false]),
            |_, body, share| {
                tried.push((body, share));
                match share {
                    Some(units) => Tried::Stopped {
                        failure: refused("a share stop"),
                        given_back: units,
                    },
                    None => Tried::Admitted(body),
                }
            },
            || Some(20),
            || false,
        );
        assert_eq!(tried, [(0, Some(10)), (0, None)]);
        assert_eq!(admitted, [0]);
    }

    #[test]
    fn a_body_that_runs_out_does_not_cost_another_body_its_second_round() {
        // The first body never finishes. The first round refuses the second,
        // and the next one admits it. Without the give-back, the first body's
        // retry in the first round runs with no share, exhausts the request,
        // and the next round never runs, so the second body stays refused.
        let spent = std::cell::Cell::new(false);
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            &[0, 1],
            &[Round::Recorded, Round::Measured],
            None,
            |round, body, share| {
                let second = round == Round::Measured;
                tried.push((second, body, share));
                match (body, share) {
                    (0, Some(units)) => Tried::Stopped {
                        failure: refused("a share stop"),
                        given_back: units,
                    },
                    (0, None) => {
                        spent.set(true);
                        Tried::Refused(refused("the allowance ran out"))
                    }
                    _ if second => Tried::Admitted(body),
                    _ => Tried::Refused(refused("import.tolerant-fit")),
                }
            },
            || Some(10),
            || spent.get(),
        );
        assert_eq!(
            tried,
            [
                (false, 0, Some(5)),
                (false, 1, Some(5)),
                (false, 0, Some(10)),
                (true, 0, Some(5)),
                (true, 1, Some(5)),
                (true, 0, None),
            ]
        );
        assert_eq!(admitted, [1]);
        assert!(refusals[0].is_some() && refusals[1].is_none());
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
        round: Round,
        allowance: u64,
        needed: [bool; 2],
    ) -> (TolerantImport, catallax_numbers::OperationWork) {
        catallax_numbers::with_operation_budget(allowance, || {
            let dec = &mut Decider::default();
            let sha = crate::sha256_hex(bytes);
            let (parsed, source, angles) =
                prepare(bytes, &sha, ToleranceOptions::default(), dec).unwrap();
            let needed = Some(&needed[..]);
            admit_rounds(parsed, source, angles, &[round], needed, None, None, dec)
                .unwrap()
                .0
        })
    }

    /// What one body takes as the only one a round needs.
    fn alone(bytes: &[u8], round: Round, needed: [bool; 2]) -> u64 {
        let (import, work) = admit_under(bytes, round, u64::MAX, needed);
        assert_eq!(import.bodies.len(), 1, "{:?}", import.body_errors);
        work.used - reading(bytes)
    }

    fn tube_file() -> String {
        let (bytes, _) = topped_tube::written(&topped_tube::spline_topped_tube());
        String::from_utf8(topped_tube::unstamped(&bytes)).unwrap()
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
        let admit = |allowance| admit_under(&bytes, Round::Plain, allowance, [true, true]);
        let (import, all) = admit(u64::MAX);
        assert_eq!((import.bodies.len(), all.refunded), (2, 0));
        let (import, work) = admit(all.used - all.used / 50);
        assert!(work.refunded > 0, "the ball runs out once: {work:?}");
        assert_eq!(import.bodies.len(), 2, "{:?}", import.body_errors);
    }

    /// ROADMAP 6.1, fair sharing of the native admission allowance: a body
    /// that works on until the request's allowance runs out must not starve
    /// the bodies after it. One file of two bodies, read through the measured
    /// round: first the spline-topped tube, then a box. Each is
    /// measured alone first, as the only body the rounds need, which gives
    /// the work of reading the file and of each body.
    ///
    /// The allowance is the reading and twice what the box takes, and the
    /// tube takes more than that. Read one after the other on one allowance,
    /// the tube runs until the allowance is spent and the box is never tried.
    /// With the allowance shared, the box is admitted and the tube is refused
    /// for want of work.
    #[test]
    fn a_body_that_spends_the_allowance_does_not_starve_the_next() {
        let tube = tube_file();
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(&tube, &cube);
        let read = reading(&bytes);
        let round = Round::Measured;
        let alone = |needed| alone(&bytes, round, needed);
        let (tube_work, cube_work) = (alone([true, false]), alone([false, true]));
        let allowance = read + 2 * cube_work;
        assert!(tube_work > 2 * cube_work, "{tube_work} {cube_work}");

        let (import, work) = admit_under(&bytes, round, allowance, [true, true]);
        let admitted: Vec<usize> = import.bodies.iter().map(|body| body.source_index).collect();
        assert_eq!(admitted, [1], "{:?}", import.body_errors);
        let tube = import.body_errors[0].as_ref().expect("the tube is refused");
        assert!(tube.resource_limited(), "{tube:?}");
        println!(
            "reading {read}, tube {tube_work}, box {cube_work}; under {allowance} the box is admitted with {} used",
            work.used
        );
    }
}
