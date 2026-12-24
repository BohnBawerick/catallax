//! Default tolerant B-reps: measured local tolerances and sampled native fits.
//! Certified construction remains a separate, higher-authority result.

use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

use catallax_numbers::{Decider, Rational, Refusal};
use serde::Serialize;

use crate::ImportRefusal;
use crate::geometry_source::{AngleUnit, ParsedStep, step_extend_reachable};

use super::{Error, ToleranceOptions, TolerantBody, TolerantFile, healing};

mod evidence;
mod fit;
mod step;

pub(super) struct NativeBodyFrame {
    built: step::Rebuilt,
    root: u64,
    reached: BTreeSet<u64>,
}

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

/// Counts of a closed, oriented source-topology candidate.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct TolerantCounts {
    /// Physical faces.
    pub faces: usize,
    /// Active physical edges.
    pub edges: usize,
    /// Active physical vertices.
    pub vertices: usize,
    /// Closed shell count.
    pub shells: usize,
}

/// A sampled tolerant solid. No exact Model extraction is available.
#[derive(Debug)]
pub struct TolerantSolid {
    pub(crate) body: TolerantBody,
    counts: TolerantCounts,
    source_index: usize,
    recorded_mm: Option<Rational>,
    /// Whether the last pass opened it, after the measured ones did not.
    pub(super) last_pass: bool,
}
impl TolerantSolid {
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

/// The carriers of bodies the last pass opened. That pass reads the source in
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
        for model in file.surface_models.drain(..) {
            if model.shells.len() != 1 {
                return Err(invalid(
                    "import.checked-body-shells",
                    "checked upgrade requires one closed material shell",
                ));
            }
            file.solids.push(crate::Solid {
                name: model.name,
                faces: model.shells.into_iter().next().expect("one shell").faces,
                voids: Vec::new(),
            });
        }
        Ok(file)
    }
    pub(crate) fn checked_source_definition(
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
        Self::recognize_definition(
            self.source
                .definition_of(&self.source.bodies[index..=index], dec)?,
            dec,
        )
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
            source_document_evidence: evidence::Scope::new(&self.evidence, None),
            export_checks: &built.checks,
        })
        .map_err(|error| Refusal::new("import.tolerant-evidence", error.to_string()))?;
        let bytes = self.parsed.write_step_graph(
            &built.changes,
            self.parsed.schemas()?,
            &metadata,
            None,
            crate::geometry_source::StepGraphKind::Native,
            dec,
        )?;
        Ok(NativeStepFile {
            bytes,
            body_roots: built.body_roots,
            checks: built.checks,
        })
    }
    fn body_frame(&self, index: usize, dec: &mut Decider) -> Result<(NativeBodyFrame, u64), Error> {
        let body = self
            .bodies
            .get(index)
            .ok_or_else(|| invalid("import.tolerant-body-index", "body index is out of range"))?;
        let mut built = step::rebuild(self, std::slice::from_ref(body), dec)?;
        let (root, representation) = step::standalone_frame(
            self,
            &mut built.changes,
            body.name(),
            &built.body_roots[0],
            dec,
        )?;
        Ok((
            NativeBodyFrame {
                built,
                root,
                reached: BTreeSet::new(),
            },
            representation,
        ))
    }

    pub(super) fn reserve_body_frame(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<(NativeBodyFrame, usize), Error> {
        let (mut frame, representation) = self.body_frame(index, dec)?;
        step_extend_reachable(
            self.parsed.source_graph(),
            &frame.built.changes,
            &[representation],
            &mut frame.reached,
            dec,
        )?;
        let count = frame.reached.len();
        Ok((frame, count))
    }

    /// Export selected body-local geometry. Product occurrences and unrelated
    /// bodies are excluded; use `export_step` to preserve the source document.
    pub fn export_body(&self, index: usize, dec: &mut Decider) -> Result<NativeStepFile, Error> {
        let (frame, _) = self.body_frame(index, dec)?;
        self.export_body_frame(index, frame, dec)
    }

    pub(super) fn export_body_frame(
        &self,
        index: usize,
        frame: NativeBodyFrame,
        dec: &mut Decider,
    ) -> Result<NativeStepFile, Error> {
        let bytes = self.write_body_frame(index, &frame.built, frame.root, frame.reached, dec)?;
        Ok(NativeStepFile {
            bytes,
            body_roots: frame.built.body_roots,
            checks: frame.built.checks,
        })
    }

    pub(super) fn export_reserved_frame(
        &self,
        index: usize,
        frame: &NativeBodyFrame,
        dec: &mut Decider,
    ) -> Result<Vec<u8>, Error> {
        self.write_body_frame(index, &frame.built, frame.root, frame.reached.clone(), dec)
    }

    fn write_body_frame(
        &self,
        index: usize,
        built: &step::Rebuilt,
        root: u64,
        mut reached: BTreeSet<u64>,
        dec: &mut Decider,
    ) -> Result<Vec<u8>, Error> {
        let body = &self.bodies[index];
        let metadata = serde_json::to_string(&ExportEvidence {
            export_scope: "body_local_geometry",
            source_bodies: Some(&[body.source_index]),
            source_body_roots: &built.body_roots,
            source_document_evidence: evidence::Scope::new(&self.evidence, Some(body.name())),
            export_checks: &built.checks,
        })
        .map_err(|error| Refusal::new("import.tolerant-evidence", error.to_string()))?;
        let schemas = self.parsed.schemas()?;
        step_extend_reachable(
            self.parsed.source_graph(),
            &built.changes,
            &[root],
            &mut reached,
            dec,
        )?;
        Ok(self.parsed.write_step_graph(
            &built.changes,
            schemas,
            &metadata,
            Some(reached),
            crate::geometry_source::StepGraphKind::Native,
            dec,
        )?)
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

fn source_angles(contexts: &[crate::geometry_source::ContextUnits]) -> Result<AngleUnit, Error> {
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
        recorded.as_ref().map(|record| &record.tolerance_mm),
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

pub(crate) fn prepare(
    bytes: &[u8],
    expected_sha256: &str,
    options: ToleranceOptions,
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
    let parsed = Arc::new(ParsedStep::read(bytes, dec)?);
    if parsed.source_sha256() != expected_sha256 {
        return Err(ImportRefusal::HashMismatch {
            expected: expected_sha256.into(),
            actual: parsed.source_sha256().into(),
        }
        .into());
    }
    parsed.schemas()?;
    let (scale, declarations, contexts) = parsed.native_inventory(dec)?;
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
    Repair,
    MainFirst(&'a [bool]),
}

/// One pass over the bodies still to be admitted.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Round {
    /// Check once: the file records its tolerance, so each use's face copy
    /// is read as written and nothing is measured. A body this pass cannot
    /// take is measured by the passes after it.
    Recorded,
    /// Every entity is measured (rule T3), with boundary repair or without.
    Measured { repair_boundaries: bool },
    /// The last pass, for a body the measured ones did not finish: the same
    /// topology and stations, read in binary64 ([`fit::plain`]). What it
    /// finds is in the body's tolerances, and it costs a hundredth of a
    /// measured pass.
    Plain,
}

/// Whether an edge's hard work cap refused this body (Checkpoint 2
/// decisions, section 4.2 step 8: "A hard per-edge work cap refuses by
/// name").
pub(super) fn edge_work_cap(error: &Error) -> bool {
    matches!(error, Error::Numerical(refusal)
        if refusal.code == catallax_topology::numerical::gap::WORK_CAP)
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
/// is tried by the next, with one exception. An edge has one work allowance
/// for all the rounds of its body (`fit::Context::edge_spent`), so a body
/// that an edge refused by its work cap has nothing left for that edge in
/// the next round, and the repair round may read the edge through another
/// carrier. The cap is hard, so that refusal ends the body: it is not tried
/// again and its refusal stands. Other bodies are not affected.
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
/// A body takes at most its share, so the share of each body after it is
/// no smaller: every body a pass tries may spend at least what the pass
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
/// Returns the admitted bodies in the order they were admitted and, by
/// source index, the last refusal of each body that was not.
fn over_rounds<T>(
    bodies: usize,
    rounds: &[Round],
    needed: Option<&[bool]>,
    mut attempt: impl FnMut(Round, usize, Option<u64>) -> Tried<T>,
    left: impl Fn() -> Option<u64>,
    exhausted: impl Fn() -> bool,
) -> (Vec<T>, Vec<Option<NativeBodyFailure>>) {
    let mut admitted = Vec::with_capacity(bodies);
    let mut refusals: Vec<Option<NativeBodyFailure>> = (0..bodies).map(|_| None).collect();
    // Admitted, or refused for good.
    let mut ended = vec![false; bodies];
    for (number, round) in rounds.iter().enumerate() {
        let later_rounds_remain = number + 1 < rounds.len();
        let mut waiting: Vec<usize> = (0..bodies)
            .filter(|&index| !ended[index] && !needed.is_some_and(|needed| !needed[index]))
            .collect();
        // What this round may still give back: a unit past [`GIVE_BACK`] times
        // what it starts with, so that giving back exactly that leaves it.
        let mut to_give_back = left().map(|left| left.saturating_mul(GIVE_BACK).saturating_add(1));
        // Whether this pass shares the allowance; the last does not.
        let mut shared = true;
        while !waiting.is_empty() {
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
                        let share =
                            left.saturating_sub(given_back) / (waiting.len() - place) as u64;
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
                        ended[index] = edge_work_cap(&failure.error);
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
        }
        if exhausted() {
            break;
        }
    }
    (admitted, refusals)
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
    let edge_work = catallax_topology::numerical::gap::EDGE_WORK;
    // Every enclosing sample of a circular carrier divides the terms of its
    // sine and cosine series by the same integers. Their reciprocals are the
    // same balls each time, so they are kept for the admission.
    catallax_numbers::Ball::with_series_reciprocals(|| {
        admit_under(edge_work, parsed, source, angles, policy, recorded_mm, dec)
    })
}

/// [`admit`] of the bodies `incomplete` marks, for an opening that admitted
/// others first and did not keep the file's angle unit and recorded tolerance:
/// both are read again from the parsed source.
pub(crate) fn admit_again(
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    incomplete: &[bool],
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    let (_, _, contexts) = parsed.native_inventory(dec)?;
    let angles = source_angles(&contexts)?;
    let recorded = parsed.recorded_tolerance(&source.mm_per_unit);
    admit(
        parsed,
        source,
        angles,
        AdmissionPolicy::MainFirst(incomplete),
        recorded.as_ref().map(|record| &record.tolerance_mm),
        dec,
    )
}

/// [`admit`] with `edge_work` units for each edge's gap readings in place of
/// the checker's cap. Only the test of the cap gives less.
fn admit_under(
    edge_work: u64,
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    policy: AdmissionPolicy<'_>,
    recorded_mm: Option<&Rational>,
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    // An opening must end with a solid where it can, so its last pass reads
    // what the measured ones refused or had no work left for.
    let (measured, last, incomplete): (&[bool], Option<Round>, Option<&[bool]>) = match policy {
        AdmissionPolicy::Repair => (&[true], None, None),
        AdmissionPolicy::MainFirst(incomplete) => {
            (&[false, true], Some(Round::Plain), Some(incomplete))
        }
    };
    let rounds: Vec<Round> = recorded_mm
        .map(|_| Round::Recorded)
        .into_iter()
        .chain(
            measured
                .iter()
                .map(|&repair_boundaries| Round::Measured { repair_boundaries }),
        )
        .chain(last)
        .collect();
    admit_rounds(
        edge_work,
        parsed,
        source,
        angles,
        &rounds,
        incomplete,
        recorded_mm,
        dec,
    )
}

/// The work the last pass over a file's bodies may take: what an opening
/// keeps back from its dearer attempts, where it runs under an allowance.
///
/// Reading and checking the topology of an edge and its two uses is most of
/// it, and a file of splines adds what reading their numbers costs. The
/// dearest of 1,244 files measured took seven tenths of this, and most took a
/// fifth.
pub(super) fn plain_work(parsed: &ParsedStep) -> u64 {
    const EDGE: u64 = 500;
    const FILE: u64 = 50_000;
    if !catallax_numbers::operation_budget_active() {
        return 0;
    }
    let edges = parsed
        .source_graph()
        .values()
        .filter(|entity| entity.part("EDGE_CURVE").is_some())
        .count() as u64;
    edges * EDGE + parsed.byte_len() + FILE
}

/// [`admit_under`] with its rounds stated, and which bodies they try.
#[allow(clippy::too_many_arguments)]
fn admit_rounds(
    edge_work: u64,
    parsed: Arc<ParsedStep>,
    source: Arc<TolerantFile>,
    angles: AngleUnit,
    rounds: &[Round],
    incomplete: Option<&[bool]>,
    recorded_mm: Option<&Rational>,
    dec: &mut Decider,
) -> Result<TolerantImport, Error> {
    let mut fits = fit::Context::new(
        &parsed,
        &source.mm_per_unit,
        angles.clone(),
        Default::default(),
        source.options.maximum_mm.to_f64_nearest(),
    );
    fits.edge_work = edge_work;
    let mut reader = super::plain::PlainReader::new(&parsed, &source.mm_per_unit, &angles);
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
    // What the edges of each source body have counted against their
    // allowances so far, by `EDGE_CURVE` name. A body's rounds share it.
    let mut spent: Vec<BTreeMap<String, u64>> = vec![BTreeMap::new(); source.bodies.len()];
    // One source body in one round: its topology repair, then its check.
    // Under a share, a try the share stops leaves the evidence and its
    // edges' ledger as it found them.
    let mut attempt = |round: Round,
                       source_index: usize,
                       share: Option<u64>|
     -> Tried<TolerantSolid> {
        let original = &source.bodies[source_index];
        let ledger = share.map(|_| spent[source_index].clone());
        fits.edge_spent = std::mem::take(&mut spent[source_index]);
        // A recorded pass reads the written source parameters, as the first
        // measured pass of the main-first policy does.
        fits.repair_boundaries = matches!(
            round,
            Round::Measured {
                repair_boundaries: true
            }
        );
        let recorded = match round {
            Round::Recorded => recorded_mm,
            Round::Measured { .. } | Round::Plain => None,
        };
        let checkpoint = evidence.checkpoint();
        let before = catallax_numbers::current_operation_work().used;
        fits.stage = NativeStage::BodyBuild;
        if catallax_numbers::current_operation_work().exhausted {
            spent[source_index] = std::mem::take(&mut fits.edge_spent);
            return Tried::Refused(NativeBodyFailure {
                stage: NativeStage::RequestLimit,
                error: ImportRefusal::ResourceLimit.into(),
                work_used: 0,
            });
        }
        let mut candidate = || {
            let repaired = healing::repair_native_topology(
                original,
                &parsed,
                &source.mm_per_unit,
                &angles,
                &mut fits.curves,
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
            fits.sewn = repaired
                .changes
                .iter()
                .filter_map(|change| match change {
                    healing::HealingChange::EdgesSewn {
                        retained, replaced, ..
                    } => Some((replaced.clone(), retained.clone())),
                    _ => None,
                })
                .collect();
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
                        format!("{} {}: {}", issue.body, issue.scope, issue.code),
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
            let counts = match (round, recorded) {
                (Round::Plain, _) => {
                    fit::plain::check_body(&mut fits, &mut reader, &mut body, &mut evidence, dec)?
                }
                (_, Some(recorded)) => {
                    fit::check_recorded_body(&mut fits, &mut body, &mut evidence, recorded, dec)?
                }
                _ => fit::check_body(&mut fits, &mut body, &mut evidence, dec)?,
            };
            dec.check_deadline()?;
            if catallax_numbers::current_operation_work().exhausted {
                return Err(ImportRefusal::ResourceLimit.into());
            }
            Ok(TolerantSolid {
                body,
                counts,
                source_index,
                recorded_mm: recorded.cloned(),
                last_pass: round == Round::Plain,
            })
        };
        let (candidate, given_back) = match share {
            Some(units) => catallax_numbers::shared_attempt(units, candidate),
            None => (candidate(), None),
        };
        spent[source_index] = std::mem::take(&mut fits.edge_spent);
        if let Some(given_back) = given_back {
            evidence.rollback(checkpoint);
            spent[source_index] = ledger.unwrap_or_default();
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
                // The measured passes follow. This says why the file's
                // record was not used.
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
        match candidate {
            Ok(body) => Tried::Admitted(body),
            Err(failure) => Tried::Refused(failure),
        }
    };
    // The dear passes leave the work the last one takes, so that a body they
    // do not finish is still opened.
    let (dear, last) = rounds.split_at(
        rounds
            .iter()
            .position(|&round| round == Round::Plain)
            .unwrap_or(rounds.len()),
    );
    let kept = if last.is_empty() {
        0
    } else {
        plain_work(&parsed)
    };
    let ((mut bodies, mut body_errors), _) = catallax_numbers::with_work_kept_back(kept, || {
        over_rounds(
            source.bodies.len(),
            dear,
            incomplete,
            &mut attempt,
            catallax_numbers::operation_work_left,
            || catallax_numbers::current_operation_work().exhausted,
        )
    });
    if !last.is_empty() {
        let mut needed: Vec<bool> = (0..source.bodies.len())
            .map(|index| incomplete.is_none_or(|incomplete| incomplete[index]))
            .collect();
        for body in &bodies {
            needed[body.source_index] = false;
        }
        for (needed, error) in needed.iter_mut().zip(&body_errors) {
            *needed &= !error
                .as_ref()
                .is_some_and(|failure| edge_work_cap(&failure.error));
        }
        let (opened, errors) = over_rounds(
            source.bodies.len(),
            last,
            Some(&needed),
            &mut attempt,
            catallax_numbers::operation_work_left,
            || catallax_numbers::current_operation_work().exhausted,
        );
        for body in &opened {
            body_errors[body.source_index] = None;
        }
        bodies.extend(opened);
        // A measured pass that refused the geometry says more about a body
        // than the pass after it does.
        for (first, last) in body_errors.iter_mut().zip(errors) {
            if first
                .as_ref()
                .is_none_or(NativeBodyFailure::resource_limited)
                && last.is_some()
            {
                *first = last;
            }
        }
    }
    bodies.sort_unstable_by_key(TolerantSolid::source_index);
    evidence.warnings.push(NativeWarning {
        body: None,
        scope: "document".into(),
        code: "sampled-authority",
        detail: "Native edge/surface fits are sampled. Global embedding, unsampled self-intersection and a complete source-to-result deviation bound are not claimed.".into(),
    });
    let carriers = fits.into_carriers();
    let [curves, surfaces] = reader.read();
    let late = LateCarriers {
        curves: curves.into_iter().map(|id| (id, OnceLock::new())).collect(),
        surfaces: surfaces
            .into_iter()
            .map(|id| (id, OnceLock::new()))
            .collect(),
    };
    Ok(TolerantImport {
        late,
        parsed,
        source,
        bodies,
        evidence,
        carriers,
        body_errors,
    })
}

#[cfg(test)]
#[path = "../../tests/common/topped_tube.rs"]
mod topped_tube;
#[cfg(test)]
mod round_tests {
    use super::*;
    use crate::incidence_features::common;
    use catallax_topology::numerical::gap::{EDGE_WORK, WORK_CAP};

    const AS_WRITTEN: Round = Round::Measured {
        repair_boundaries: false,
    };
    const REPAIRED: Round = Round::Measured {
        repair_boundaries: true,
    };

    fn refused(code: &'static str) -> NativeBodyFailure {
        NativeBodyFailure {
            stage: NativeStage::CurveFit,
            error: Error::Numerical(Refusal::new(code, "a test refusal")),
            work_used: 0,
        }
    }

    #[test]
    fn a_body_an_edge_cap_refused_is_not_measured_again_and_the_others_go_on() {
        // Three bodies, as written and then with their boundaries repaired.
        // An edge of the first spends its work allowance while the request
        // has allowance to spare. The second fails on its geometry as written
        // and passes once repaired. The third passes as written.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            3,
            &[AS_WRITTEN, REPAIRED],
            None,
            |round, body, share| {
                assert_eq!(share, None);
                let repaired = round == REPAIRED;
                tried.push((repaired, body));
                match (body, repaired) {
                    (0, _) => Tried::Refused(refused(WORK_CAP)),
                    (1, false) => Tried::Refused(refused("import.tolerant-fit")),
                    _ => Tried::Admitted(body),
                }
            },
            || None,
            || false,
        );
        // The repair round does not give the capped body's edges a second
        // allowance. A geometry failure is still repaired.
        assert_eq!(tried, [(false, 0), (false, 1), (false, 2), (true, 1)]);
        assert_eq!(admitted, [2, 1]);
        let codes: Vec<_> = refusals
            .iter()
            .map(
                |refusal| match refusal.as_ref().map(|failure| &failure.error) {
                    Some(Error::Numerical(refusal)) => Some(refusal.code),
                    _ => None,
                },
            )
            .collect();
        assert_eq!(codes, [Some(WORK_CAP), None, None]);
    }

    #[test]
    fn a_spent_request_and_a_body_that_is_not_needed_are_as_before() {
        // A body that is not needed is never tried, and no round starts once
        // the request's allowance is spent: a failure of the first round then
        // stands, as it did.
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            2,
            &[AS_WRITTEN, REPAIRED],
            Some(&[false, true]),
            |round, body, _| {
                tried.push((round == REPAIRED, body));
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
                bodies,
                &[AS_WRITTEN],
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
            3,
            &[AS_WRITTEN],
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
    fn a_body_that_runs_out_does_not_cost_another_body_its_repaired_round() {
        // The first body never finishes. The second fails on its geometry as
        // written and is admitted once repaired. Without the give-back, the
        // first body's retry in the first round runs with no share, exhausts
        // the request, and the repaired round never runs, so the second body
        // stays refused.
        let spent = std::cell::Cell::new(false);
        let mut tried = Vec::new();
        let (admitted, refusals) = over_rounds(
            2,
            &[AS_WRITTEN, REPAIRED],
            None,
            |round, body, share| {
                let repaired = round == REPAIRED;
                tried.push((repaired, body, share));
                match (body, share) {
                    (0, Some(units)) => Tried::Stopped {
                        failure: refused("a share stop"),
                        given_back: units,
                    },
                    (0, None) => {
                        spent.set(true);
                        Tried::Refused(refused("the allowance ran out"))
                    }
                    _ if repaired => Tried::Admitted(body),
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

    /// ROADMAP 6.1, fair sharing of the native admission allowance: a body
    /// that works on until the request's allowance runs out must not starve
    /// the bodies after it. One file of two bodies, read through the measured
    /// rounds a reopen runs: first the spline-topped tube, then a box. Each is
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
        let tube = String::from_utf8(topped_tube::unstamped(
            &topped_tube::written(&topped_tube::spline_topped_tube()).0,
        ))
        .unwrap();
        let cube = common::box_step(common::BoxFixture::new(["3", "3", "3"]));
        let bytes = one_file(&tube, &cube);
        let sha = crate::sha256_hex(&bytes);
        let (read, _) = catallax_numbers::with_operation_budget(u64::MAX, || {
            prepare(
                &bytes,
                &sha,
                ToleranceOptions::default(),
                &mut Decider::default(),
            )
            .unwrap();
            catallax_numbers::current_operation_work().used
        });
        let admit_under = |allowance: u64, needed: [bool; 2]| {
            catallax_numbers::with_operation_budget(allowance, || {
                let mut dec = Decider::default();
                let (parsed, source, angles) =
                    prepare(&bytes, &sha, ToleranceOptions::default(), &mut dec).unwrap();
                admit_rounds(
                    EDGE_WORK,
                    parsed,
                    source,
                    angles,
                    &[AS_WRITTEN, REPAIRED],
                    Some(&needed),
                    None,
                    &mut dec,
                )
                .unwrap()
            })
        };
        let alone = |needed: [bool; 2]| {
            let (import, work) = admit_under(u64::MAX, needed);
            assert_eq!(import.bodies.len(), 1, "{:?}", import.body_errors);
            work.used - read
        };
        let (tube_work, cube_work) = (alone([true, false]), alone([false, true]));
        let allowance = read + 2 * cube_work;
        assert!(tube_work > 2 * cube_work, "{tube_work} {cube_work}");

        let (import, work) = admit_under(allowance, [true, true]);
        let admitted: Vec<usize> = import.bodies.iter().map(|body| body.source_index).collect();
        assert_eq!(admitted, [1], "{:?}", import.body_errors);
        let tube = import.body_errors[0].as_ref().expect("the tube is refused");
        assert!(tube.resource_limited(), "{tube:?}");
        println!(
            "reading {read}, tube {tube_work}, box {cube_work}; under {allowance} the box is admitted with {} used",
            work.used
        );
    }

    /// Section 4.2 step 8: "A hard per-edge work cap refuses by name." A file
    /// of two bodies, read as an import through the measured rounds a reopen
    /// runs. Both are the square tube with a spline top, whose u/v curves the
    /// gap rule reads. The first has one u/v curve at another speed, so that
    /// edge counts more than any edge of the second.
    ///
    /// Under the checker's cap both bodies are measured and admitted, which
    /// gives each edge's count. With one unit less than the costliest edge
    /// counts, the first body is refused by the cap's name, in the stage that
    /// measures its faces, after its edges were read under an allowance they
    /// could spend. The second body is measured and admitted as before, and
    /// carries no refusal.
    /// Section 4.2 step 8 across the rounds of one body: "A hard per-edge
    /// work cap refuses by name." One file of one body: the tube whose first
    /// u/v curve is at another speed, so its edge is the costly one, and
    /// whose last u/v curve covers half its edge's interval, which the gap
    /// rule does not read. As written the body is refused for that last
    /// curve, after the costly edge was read. That is not a cap refusal, so
    /// another round follows on the same source body.
    ///
    /// The control runs the as-written round twice, so the second round
    /// reads the costly edge exactly as the first did. (This tube's edges
    /// are lines, which the repair round reads under the parameters of the
    /// lines it recognises, so that round reads none of the file's u/v
    /// curves and cannot show the edge read twice.)
    ///
    /// With an allowance of what one round counts on the edge, the first
    /// round ends on the unread curve, and the second is refused by the
    /// cap's name: the edge has nothing left. With twice that, both rounds
    /// end on the unread curve. A fresh ledger for the second round would
    /// end it on the unread curve under either allowance.
    #[test]
    fn an_edge_has_one_allowance_for_the_rounds_of_its_body() {
        let plain = String::from_utf8(topped_tube::unstamped(
            &topped_tube::written(&topped_tube::spline_topped_tube()).0,
        ))
        .unwrap();
        let bytes = topped_tube::with_one_uv_curve_over_half_its_interval(
            &topped_tube::with_one_uv_curve_at_another_speed(&plain),
        )
        .into_bytes();
        let sha = crate::sha256_hex(&bytes);
        // The refusal the rounds end on, by its code.
        let ends_on = |rounds: &[Round], edge_work: u64| -> &'static str {
            let (import, request) =
                catallax_numbers::with_operation_budget(100_000_000_000, || {
                    let mut dec = Decider::default();
                    let (parsed, source, angles) =
                        prepare(&bytes, &sha, ToleranceOptions::default(), &mut dec).unwrap();
                    admit_rounds(
                        edge_work, parsed, source, angles, rounds, None, None, &mut dec,
                    )
                    .unwrap()
                });
            assert!(!request.exhausted, "{request:?}");
            assert!(import.bodies.is_empty());
            let failure = import.body_errors[0].as_ref().expect("a refused body");
            // Either refusal comes after the body's faces were being read.
            assert!(failure.work_used > 0, "{failure:?}");
            match &failure.error {
                Error::Numerical(refusal) => refusal.code,
                other => panic!("{other:?}"),
            }
        };
        const UNREAD: &str = "import.tolerant-inconsistent-trace";
        // One round under the checker's cap ends on the unread curve.
        assert_eq!(ends_on(&[AS_WRITTEN], EDGE_WORK), UNREAD);
        // What that round counts on its costliest edge before it ends: the
        // least allowance under which it is not the cap that ends it.
        let (mut capped, mut read) = (0, EDGE_WORK);
        while read - capped > 1 {
            let middle = capped + (read - capped) / 2;
            if ends_on(&[AS_WRITTEN], middle) == WORK_CAP {
                capped = middle;
            } else {
                read = middle;
            }
        }
        assert!(read > 1, "the costly edge counts {read}");
        assert_eq!(ends_on(&[AS_WRITTEN], read), UNREAD);

        // Two rounds on the same source body. The first is not capped and
        // ends on the unread curve. The second reads the costly edge under
        // what the first left.
        let twice = [AS_WRITTEN, AS_WRITTEN];
        assert_eq!(ends_on(&twice, read), WORK_CAP);
        assert_eq!(ends_on(&twice, 2 * read - 1), WORK_CAP);
        assert_eq!(ends_on(&twice, 2 * read), UNREAD);
        println!(
            "one tube, two rounds: the costly edge counts {read} units a round; with {} for an edge the second round is refused by the cap, with {} it is not",
            2 * read - 1,
            2 * read
        );
    }

    #[test]
    fn a_capped_edge_refuses_its_own_body_after_it_was_measured_and_no_other() {
        let plain = String::from_utf8(topped_tube::unstamped(
            &topped_tube::written(&topped_tube::spline_topped_tube()).0,
        ))
        .unwrap();
        let stretched = topped_tube::with_one_uv_curve_at_another_speed(&plain);
        let bytes = one_file(&stretched, &plain);
        let sha = crate::sha256_hex(&bytes);
        let admit_at = |edge_work: u64| {
            catallax_numbers::with_operation_budget(100_000_000_000, || {
                let mut dec = Decider::default();
                let (parsed, source, angles) =
                    prepare(&bytes, &sha, ToleranceOptions::default(), &mut dec).unwrap();
                let needed = vec![true; source.bodies.len()];
                admit_under(
                    edge_work,
                    parsed,
                    source,
                    angles,
                    AdmissionPolicy::MainFirst(&needed),
                    None,
                    &mut dec,
                )
                .unwrap()
            })
        };

        let (whole, _) = admit_at(EDGE_WORK);
        let names: Vec<&str> = whole
            .source
            .bodies
            .iter()
            .map(|body| body.name.as_str())
            .collect();
        assert_eq!(names.len(), 2, "{names:?}");
        assert_eq!(whole.bodies.len(), 2, "{:?}", whole.body_errors);
        let mut counted: BTreeMap<(&str, &str), u64> = BTreeMap::new();
        for row in &whole.evidence.import_gaps {
            *counted
                .entry((row.body.as_str(), row.edge.as_str()))
                .or_default() += row.work;
        }
        let costliest = |body: &str| {
            counted
                .iter()
                .filter(|((of, _), _)| *of == body)
                .map(|(_, work)| *work)
                .max()
                .expect("an edge the gap rule read")
        };
        let (first, second) = (costliest(names[0]), costliest(names[1]));
        assert!(second > 0 && first > second, "{first} and {second}");

        let (capped, request) = admit_at(first - 1);
        assert!(!request.exhausted, "{request:?}");
        let failure = capped.body_errors[0]
            .as_ref()
            .expect("the body with the capped edge");
        assert!(
            matches!(&failure.error, Error::Numerical(refusal) if refusal.code == WORK_CAP),
            "{failure:?}"
        );
        // The stage that reads each face's edge uses through the gap rule,
        // past the body's decoding and its topology, with work spent on the
        // body. Every edge had an allowance it could spend, `first - 1`, and
        // only a reading under an edge's allowance gives the cap's name.
        assert_eq!(failure.stage, NativeStage::SurfaceFit);
        assert!(failure.work_used > 0, "{failure:?}");
        assert!(capped.body_errors[1].is_none(), "{:?}", capped.body_errors);
        let admitted: Vec<usize> = capped
            .bodies
            .iter()
            .map(TolerantSolid::source_index)
            .collect();
        assert_eq!(admitted, [1]);
        // The admitted body's edges were read as under the checker's cap.
        let read: Vec<_> = capped
            .evidence
            .import_gaps
            .iter()
            .map(|row| (row.body.as_str(), row.edge.as_str(), row.work))
            .collect();
        let before: Vec<_> = whole
            .evidence
            .import_gaps
            .iter()
            .filter(|row| row.body == names[1])
            .map(|row| (row.body.as_str(), row.edge.as_str(), row.work))
            .collect();
        assert!(!read.is_empty());
        assert_eq!(read, before);
        println!(
            "two tubes: the costliest edge counts {first} units in the first body and {second} in the second; under {} the first body is refused after {} units of its own",
            first - 1,
            failure.work_used
        );
    }
}
