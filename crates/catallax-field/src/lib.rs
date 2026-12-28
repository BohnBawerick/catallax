//! Recipe-defined analytic fields in safe Rust.
//!
//! [`Plan`] owns a fixed-order evaluation tape and a separate named [`Face`]
//! registry. [`Plan::fast`] is tentative display work, and
//! [`Plan::unproved_preview`] is the same work on the processor's own square
//! root, unproved and for display only. [`Plan::proven`] uses
//! exact support and profile predicates and outward-rounded binary balls, with
//! no platform math library. Sweep and Boolean residuals are not true distance.
//! See `docs/FIELD.md` for the distance proof and unresolved-boundary contract.

#![forbid(unsafe_code)]

/// Bounded clash, global clearance and uniform material mass for placed parts.
pub mod assembly;
mod certified_prism;
mod chamfer;
mod circular_distance;
/// Definition-native, certified display approximations. No B-rep is constructed.
pub mod display;
/// Certified trimmed-face and boundary minimum-distance queries.
pub mod distance;
mod distance_features;
mod distance_samples;
mod draft;
mod draft_source;
mod empty;
mod end_condition;
mod features;
mod fillet;
pub mod fitted_motion;
mod geometry;
mod grade;
mod gyroid;
mod hole_start;
mod import_clipped;
mod import_revolution;
mod import_spline;
mod import_step;
mod lattice;
pub mod lattice_stage;
/// Certified field-only volume, centroid and inertia queries.
pub mod mass;
mod mesh;
/// Bounded opt-in mesh reconstruction; sampled fidelity remains unproved.
pub mod reconstruction;
mod sheet;
pub mod workers;
pub use certified_prism::CertifiedPrismField;
/// Proven two-sided deviation of B-rep faces from their own definitions.
pub mod measurement;
mod metric;
mod offset_spline;
mod ownership;
pub mod patch_distance;
pub mod patch_shell;
mod planar;
mod planar_face;
/// Watertight certified print meshes built directly from the field.
pub mod printing;
mod profile;
/// Exact finite lower rolling-ball region building block; not recipe fillet admission.
pub mod rolling_region;
mod samples;
mod smooth;
/// No-mesh solver queries and conservative cut-cell integration.
pub mod solver;
/// The field's own proof of a rolling ball's spine between two rational patches.
pub mod spline_spine;
mod support;
mod sweep;
mod unproved_batch;
mod unproved_wgsl;

pub use end_condition::CurvedField;
pub use grade::grade_range;
pub use import_spline::{flat_support, patch_witness, support_polynomial};
pub use unproved_batch::UnprovedBatch;

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Ball, Decider, Interval, Rational, Real, RealPoly, Refusal, Sign};
use catallax_recipe::{
    BooleanKind, EdgeSelection, FilletOverflow, Grade, LoftShape, Operation, Origin, Recipe, Role,
    Segment,
};
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Surface, Vector3};

use metric::{Arithmetic, Deterministic, PRECISION, Processor, Scalar};

/// Certified point classification. No tolerance changes a boundary into material.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[non_exhaustive]
pub enum Location {
    /// In the interior of the regularised solid.
    Inside,
    /// Outside the closed regularised solid.
    Outside,
    /// On the solid's boundary, not merely a residual's zero set.
    Boundary,
    /// The exact trim or deterministic local boundary proof did not settle.
    Indeterminate,
}

/// The numerical meaning of an evaluated field.
#[derive(Clone, Copy, PartialEq, Debug)]
#[non_exhaustive]
pub enum Value {
    /// Enclosure of true signed Euclidean distance, negative inside, in millimetres.
    TrueDistance(Interval),
    /// Enclosure of a sweep or Boolean residual in millimetres. Not true distance.
    Residual(Interval),
}

impl Value {
    /// The enclosure, without changing its meaning.
    pub fn enclosure(self) -> Interval {
        match self {
            Self::TrueDistance(v) | Self::Residual(v) => v,
        }
    }
}

/// Enclosure of unsigned distance to the result boundary, in millimetres.
/// An infinite upper end is explicitly unbounded, not a 1 nm certificate.
/// The empty solid has distance `[+infinity, +infinity]`.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct DistanceBound {
    /// Non-negative lower and upper bounds.
    pub millimetres: Interval,
}

/// Outward unit surface direction. Defined only at boundary points.
#[derive(Clone, Copy, PartialEq, Debug)]
#[non_exhaustive]
pub enum Direction {
    /// A unique outward unit normal, enclosed component by component.
    Unique([Interval; 3]),
    /// Edge, corner, apex, or a local configuration with no certified unique normal.
    Ambiguous,
    /// Not a certified boundary point.
    Undefined,
}

/// One authoritative point query.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Query {
    /// Exact classification or an explicit unresolved local boundary.
    pub location: Location,
    /// A true distance or a labelled residual.
    pub value: Value,
    /// A geometric unsigned distance enclosure, distinct from the residual.
    pub distance: DistanceBound,
    /// Surface direction where certified.
    pub direction: Direction,
}

/// Tentative display result. It carries no proof or geometric error certificate.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Approximate {
    /// Negative inside, positive outside. Zero need not be a Boolean boundary.
    pub value: f64,
    /// Whether the real-arithmetic formula is true signed distance.
    /// Floating rounding still makes `value` only an approximation.
    pub true_distance_formula: bool,
}

/// Where an unproved preview value was computed.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[non_exhaustive]
pub enum PreviewHardware {
    /// Ordinary processor binary64 arithmetic, including its square root.
    Processor,
}

/// Unproved preview value from ordinary hardware arithmetic, for display only.
///
/// It is neither [`Approximate`] nor any proven record: it may differ from
/// [`Plan::fast`] and between machines in the last digits, carries no proof
/// or error bound, and never feeds an export, a proven measurement or a proof.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct UnprovedValue {
    /// Negative inside, positive outside. Zero need not be a Boolean boundary.
    pub value: f64,
    /// Whether the real-arithmetic formula is true signed distance.
    pub true_distance_formula: bool,
    /// The hardware that computed `value`.
    pub hardware: PreviewHardware,
}

/// A selectable recipe face candidate. Surviving trimmed domains are queried
/// against the result, never inferred from a winning tape instruction alone.
#[derive(Clone, Debug)]
pub struct Face {
    /// Stable name from the creating recipe operation.
    pub origin: Origin,
    /// Exact world-space supporting surface, independent of the evaluation tape.
    pub surface: Surface,
    polynomial: RealPoly,
    support: RealPoly,
    gradient: [RealPoly; 3],
    leaf: usize,
    in_result: bool,
    domain: usize,
}

/// Handle into one plan's immutable face registry. Not a persistent recipe name.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct FaceId(usize);

impl FaceId {
    /// Index in the owning plan's face registry, never a persistent recipe name.
    pub fn index(self) -> usize {
        self.0
    }
}

/// Whether a supporting-surface point survives Boolean trimming.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
#[non_exhaustive]
pub enum FaceState {
    /// Certified point on the surviving face.
    OnFace,
    /// Not on the supporting surface or outside the surviving trimmed domain.
    NotOnFace,
    /// Degenerate trim or edge incidence needs further geometric proof.
    Indeterminate,
}

/// Selection query on a named face, including subtraction's orientation reversal.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct FaceQuery {
    /// Trim membership, never merely a supporting-surface hit.
    pub state: FaceState,
    /// Outward normal of this face in the result, when unique and proven.
    pub direction: Direction,
}

#[derive(Clone, Copy, Debug)]
enum Instruction {
    Empty,
    Leaf(usize),
    Boolean {
        kind: BooleanKind,
        a: usize,
        b: usize,
    },
}

/// Reusable per-worker storage. One immutable plan can serve any number of workers.
/// Fast point evaluation allocates nothing after this storage has warmed up.
#[derive(Default, Debug)]
pub struct Workspace {
    fast: Vec<f64>,
    values: Vec<Ball>,
    locations: Vec<Location>,
    rays: Vec<Location>,
    opposite_rays: Vec<Location>,
    domains: Vec<FaceState>,
    boundary_nodes: Vec<bool>,
    active: Vec<usize>,
    planes: Vec<Vector3>,
}

/// Reusable batch storage. Results always have the input points' order.
#[derive(Default, Debug)]
pub struct Batch {
    workspace: Workspace,
    proven: Vec<Query>,
    fast: Vec<Approximate>,
}

/// A refusal from the field build of a sampled comparison.
#[derive(Debug)]
pub enum ComparisonBuildRefusal {
    /// The field refused outside the experimental spline route.
    Ordinary(Refusal),
    /// The experimental spline route refused before comparison sampling.
    Spline(Refusal),
}

impl ComparisonBuildRefusal {
    fn refusal(&self) -> &Refusal {
        match self {
            Self::Ordinary(refusal) | Self::Spline(refusal) => refusal,
        }
    }

    fn into_refusal(self) -> Refusal {
        match self {
            Self::Ordinary(refusal) | Self::Spline(refusal) => refusal,
        }
    }
}

impl From<Refusal> for ComparisonBuildRefusal {
    fn from(refusal: Refusal) -> Self {
        Self::Ordinary(refusal)
    }
}

/// An owned, fixed-order field plan compiled from a checked recipe.
/// Face identities remain outside the tape, including folded-away candidates.
#[derive(Clone, Debug)]
pub struct Plan {
    instructions: Vec<Instruction>,
    leaves: Vec<geometry::Leaf>,
    faces: Vec<Face>,
    root: usize,
    leaf_registers: Vec<Option<usize>>,
    // Positive/negative Boolean occurrence bits, compiled once for each leaf.
    leaf_polarities: Vec<u8>,
    // Only explicit canonical expansions rename roles; domain predicates retain
    // the generated feature role, independently of the public stock name.
    definition_roles: BTreeMap<usize, catallax_recipe::Role>,
    // The turn built for each angle of the recipe.
    angles: catallax_features::AnglePlan,
    consumed: Vec<catallax_features::ConsumedFace>,
    // Certified unions of distinct connected interior components, with no
    // hidden shared facet. Their signed minimum is a true Euclidean distance.
    separated_unions: BTreeSet<usize>,
    domains: Vec<ownership::Domain>,
    planar_memberships: distance::PlanarMembershipCache,
}

impl Plan {
    /// Origin of the surviving spline blend on a result that is a rounded
    /// loft shell.
    pub fn spline_blend_origin(&self) -> Option<&Origin> {
        let Instruction::Leaf(index) = self.instructions[self.root] else {
            return None;
        };
        match &self.leaves[index] {
            geometry::Leaf::Shell(shell) => shell.blend_origin(),
            _ => None,
        }
    }

    /// Guaranteed distance range to the named blend, refined against a distance bound.
    pub fn spline_blend_distance(
        &self,
        origin: &Origin,
        point: &RPoint3,
        bound: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<rolling_region::Range>, Refusal> {
        if self.spline_blend_origin() != Some(origin) {
            return Ok(None);
        }
        let Instruction::Leaf(index) = self.instructions[self.root] else {
            unreachable!("the origin belongs to a result leaf");
        };
        let geometry::Leaf::Shell(shell) = &self.leaves[index] else {
            unreachable!("the origin belongs to a loft shell");
        };
        shell.blend_distance(point, bound, dec)
    }

    /// Removed-face provenance from draft operations, in recipe order.
    /// These records never make a vanished face selectable.
    pub fn consumed_faces(&self) -> &[catallax_features::ConsumedFace] {
        &self.consumed
    }

    /// Compiles stock solids, sketch sweeps and regularised booleans.
    /// Unsupported operations and impossible dimensions report a stable refusal.
    /// Sketch validation is shared with features; no B-rep builder is called.
    pub fn compile(recipe: &Recipe) -> Result<Self, Refusal> {
        Self::compile_checked(recipe, &mut Decider::default())
    }

    /// Compiles under the shared deterministic proof policy. Defining domains
    /// and support-normalisation divisors are proved before publishing a plan.
    /// A recipe with `import_step` or `import_mesh` needs its source bytes; see
    /// [`Plan::compile_with_files_checked`].
    pub fn compile_checked(recipe: &Recipe, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::compile_with_files_checked(recipe, &catallax_features::ImportFiles::new(), dec)
    }

    /// Compiles with immutable STEP and mesh bytes keyed by the recipe's SHA-256.
    pub fn compile_with_files(
        recipe: &Recipe,
        files: &catallax_features::ImportFiles<'_>,
    ) -> Result<Self, Refusal> {
        Self::compile_with_files_checked(recipe, files, &mut Decider::default())
    }

    /// Compiles source-bound imports under the caller's existing proof allowance.
    pub fn compile_with_files_checked(
        recipe: &Recipe,
        files: &catallax_features::ImportFiles<'_>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::compile_part_with_files_checked(recipe, recipe, files, dec)
    }

    /// [`Plan::compile_with_files_checked`] for the leading steps of `whole`,
    /// with the angles the whole recipe gives them.
    pub fn compile_part_with_files_checked(
        part: &Recipe,
        whole: &Recipe,
        files: &catallax_features::ImportFiles<'_>,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        Self::compile_recipe(part, whole, files, dec, false)
            .map_err(ComparisonBuildRefusal::into_refusal)
    }

    /// Compiles a sampled comparison plan, enabling experimental proofs for
    /// supported spline fillets on the selected result's lineage.
    pub fn compile_for_comparison(
        recipe: &Recipe,
        files: &catallax_features::ImportFiles<'_>,
        dec: &mut Decider,
    ) -> Result<Self, ComparisonBuildRefusal> {
        Self::compile_recipe(recipe, recipe, files, dec, true)
    }

    fn touching_blocks(a: &Operation, b: &Operation) -> bool {
        let interval = |operation: &Operation, axis: usize| {
            let Operation::Block { size, pose } = operation else {
                return None;
            };
            if pose.rotation[0].value().is_zero()
                || pose.rotation[1..].iter().any(|q| !q.value().is_zero())
                || size
                    .iter()
                    .any(|length| length.value().sign() != Sign::Positive)
            {
                return None;
            }
            let parts = |n: &Rational| {
                Some((
                    i128::from(n.numerator().to_i64()?),
                    i128::from(n.denominator().to_i64()?),
                ))
            };
            let (lo, ld) = parts(pose.translation.0[axis].value())?;
            let (length, d) = parts(size[axis].value())?;
            let hi = (lo * d).checked_add(length * ld)?;
            Some(((lo, ld), (hi, ld * d)))
        };
        let equal = |(n, d): (i128, i128), (m, e): (i128, i128)| {
            n.checked_mul(e)
                .zip(m.checked_mul(d))
                .is_some_and(|(a, b)| a == b)
        };
        (0..3).any(|axis| match (interval(a, axis), interval(b, axis)) {
            (Some((lo, hi)), Some((other_lo, other_hi))) => {
                equal(hi, other_lo) || equal(other_hi, lo)
            }
            _ => false,
        })
    }

    fn selected_fillet_lineage(recipe: &Recipe) -> BTreeSet<&catallax_recipe::StepId> {
        let mut bodies: BTreeMap<_, usize> = BTreeMap::new();
        for (index, step) in recipe.steps.iter().enumerate() {
            let body = match &step.op {
                Operation::Pattern { body, layout } if layout.count() == 1 => bodies[body],
                Operation::Offset { body, distance } => {
                    Self::offset_identity(bodies[body], distance.value()).unwrap_or(index + 1)
                }
                Operation::Fillet {
                    body,
                    edges: EdgeSelection::Refs(refs),
                    radius,
                    overflow,
                    ..
                } if refs.is_empty()
                    && radius.value().sign() == Sign::Positive
                    && !matches!(overflow, Some(FilletOverflow::KeepNeighbours(_))) =>
                {
                    bodies[body]
                }
                Operation::Boolean { kind, target, tool } => {
                    let (a, b) = (bodies[target], bodies[tool]);
                    match Self::boolean_identity(*kind, a, b) {
                        Some(node) => node,
                        None if *kind == BooleanKind::Intersect
                            && Self::touching_blocks(
                                &recipe.steps[a - 1].op,
                                &recipe.steps[b - 1].op,
                            ) =>
                        {
                            0
                        }
                        None => index + 1,
                    }
                }
                _ => index + 1,
            };
            bodies.insert(&step.id, body);
        }
        let mut lineage = BTreeSet::new();
        let mut index = bodies[&recipe.result];
        while index != 0 {
            let step = &recipe.steps[index - 1];
            lineage.insert(&step.id);
            match &step.op {
                Operation::Fillet {
                    body,
                    edges: EdgeSelection::Refs(refs),
                    overflow,
                    ..
                } if !matches!(overflow, Some(FilletOverflow::KeepNeighbours(_))) => {
                    let ([reference], Some(loft)) = (refs.as_slice(), bodies[body].checked_sub(1))
                    else {
                        break;
                    };
                    let loft = &recipe.steps[loft];
                    let Operation::Loft {
                        sections,
                        shape: LoftShape::Ruled,
                        rails,
                    } = &loft.op
                    else {
                        break;
                    };
                    if !rails.is_empty() {
                        break;
                    }
                    let [first, last] = sections.as_slice() else {
                        break;
                    };
                    let sides = |section: &catallax_recipe::LoftSection| {
                        let sketch = &recipe.steps[bodies[&section.profile] - 1];
                        let Operation::Sketch { loops, .. } = &sketch.op else {
                            return None;
                        };
                        let [outline] = loops.as_slice() else {
                            return None;
                        };
                        outline
                            .0
                            .iter()
                            .map(|segment| match segment {
                                Segment::Line { id, .. } => Some(Origin {
                                    step: loft.id.clone(),
                                    role: Role::Side {
                                        segment: id.clone(),
                                        path: None,
                                    },
                                }),
                                _ => None,
                            })
                            .collect::<Option<Vec<_>>>()
                    };
                    if let (Some(first), Some(last)) = (sides(first), sides(last))
                        && first.len() >= 3
                        && first.len() == last.len()
                        && patch_shell::loft_edge(&first, reference).is_some()
                    {
                        lineage.insert(&loft.id);
                        return lineage;
                    }
                    break;
                }
                Operation::Mirror { body, .. } | Operation::Pattern { body, .. } => {
                    index = bodies[body];
                }
                _ => break,
            }
        }
        BTreeSet::new()
    }

    fn compile_recipe(
        recipe: &Recipe,
        whole: &Recipe,
        files: &catallax_features::ImportFiles<'_>,
        dec: &mut Decider,
        spline_proofs: bool,
    ) -> Result<Self, ComparisonBuildRefusal> {
        recipe.check().map_err(|e| {
            ComparisonBuildRefusal::Ordinary(Refusal::new("field.recipe", e.to_string()))
        })?;
        let angles = catallax_features::AnglePlan::of(whole, dec)
            .map_err(ComparisonBuildRefusal::Ordinary)?;
        let spline_sources = if spline_proofs {
            Self::selected_fillet_lineage(recipe)
        } else {
            BTreeSet::new()
        };
        let mut plan = Self {
            instructions: vec![Instruction::Empty],
            leaves: vec![],
            faces: vec![],
            root: 0,
            leaf_registers: vec![],
            leaf_polarities: vec![],
            definition_roles: BTreeMap::new(),
            angles: angles.clone(),
            consumed: Vec::new(),
            separated_unions: BTreeSet::new(),
            domains: vec![ownership::Domain::Source, ownership::Domain::Absent],
            planar_memberships: Default::default(),
        };
        let mut steps = BTreeMap::new();
        let mut profiles = BTreeMap::new();
        let mut bezier_profiles = BTreeSet::new();
        let mut step_faces: BTreeMap<catallax_recipe::StepId, Vec<usize>> = BTreeMap::new();
        let mut step_domains = ownership::Snapshots::new();
        for step in &recipe.steps {
            let span =
                catallax_numbers::OperationSpan::begin("field", &step.id, step.op.name(), dec);
            let first_face = plan.faces.len();
            let selected = spline_sources.contains(&step.id);
            let shell_refusal: fn(Refusal) -> ComparisonBuildRefusal = if selected {
                ComparisonBuildRefusal::Spline
            } else {
                ComparisonBuildRefusal::Ordinary
            };
            let result = (|| -> Result<Option<usize>, ComparisonBuildRefusal> {
                let node = match &step.op {
                    Operation::ImportStep { .. } | Operation::ImportIges { .. } => {
                        plan.import_step(step, files, dec)?
                    }
                    // Reference data, RECIPE.md section 4.19.1: never a body.
                    Operation::ScanImport { .. } => return Ok(None),
                    Operation::Sketch { plane, loops } => {
                        if loops
                            .iter()
                            .flat_map(|boundary| &boundary.0)
                            .any(|segment| {
                                matches!(segment, catallax_recipe::Segment::Bezier { .. })
                            })
                            && !recipe.steps.iter().any(|consumer| {
                                !matches!(consumer.op, Operation::Loft { .. })
                                    && consumer.op.inputs().iter().any(|(id, _)| *id == &step.id)
                            })
                        {
                            catallax_features::Profile::new(plane, loops, dec)
                                .map_err(ComparisonBuildRefusal::Ordinary)?;
                            bezier_profiles.insert(step.id.clone());
                        } else {
                            profiles.insert(
                                step.id.clone(),
                                profile::Profile::new(plane, loops, dec)
                                    .map_err(ComparisonBuildRefusal::Ordinary)?,
                            );
                        }
                        return Ok(None);
                    }
                    Operation::Path { .. } => return Ok(None),
                    Operation::Sweep {
                        profile,
                        path,
                        orientation,
                        guide,
                        twist,
                    } => {
                        if guide.is_some() || twist.as_ref().is_some_and(|n| !n.value().is_zero()) {
                            return Err(Refusal::new(
                                "field.unfinished-operation",
                                "guided and twisted sweeps are numerical B-reps; their field definitions remain in phase 4",
                            ).into());
                        }
                        plan.sweep(
                            &profiles[profile],
                            &recipe.step(path).expect("checked path").op,
                            *orientation,
                            &step.id,
                            dec,
                        )?
                    }
                    Operation::Loft {
                        sections,
                        shape,
                        rails,
                    } => {
                        if !rails.is_empty() {
                            return Err(Refusal::new(
                                "field.unfinished-operation",
                                "lofts guided by rails are numerical B-reps; their field definitions remain in phase 4",
                            )
                            .into());
                        }
                        if sections
                            .iter()
                            .any(|section| bezier_profiles.contains(&section.profile))
                        {
                            plan.bezier_loft(recipe, sections, *shape, dec)?
                        } else {
                            plan.loft(
                                recipe,
                                sections,
                                *shape,
                                &profiles,
                                (&step.id, shell_refusal),
                                dec,
                            )?
                        }
                    }
                    Operation::SmoothBlend {
                        kind,
                        target,
                        tool,
                        radius,
                    } => {
                        if recipe.result != step.id {
                            return Err(Refusal::new(
                                "smooth.not-terminal",
                                format!(
                                    "smooth step {} is not result {}; 0 downstream implicit-boundary consumers admitted",
                                    step.id, recipe.result
                                ),
                            ).into());
                        }

                        for source in [target, tool] {
                            if !matches!(
                                &recipe.step(source).expect("checked operand").op,
                                Operation::Block { .. }
                                    | Operation::Cylinder { .. }
                                    | Operation::Cone { .. }
                                    | Operation::Sphere { .. }
                                    | Operation::Torus { .. }
                            ) {
                                return Err(Refusal::new(
                                    "smooth.distance-unsupported",
                                    format!(
                                        "operand {source}: exact stock distance required; 0 composite distance definitions admitted"
                                    ),
                                ).into());
                            }
                        }
                        plan.smooth(
                            *kind,
                            [steps[target], steps[tool]],
                            [&step_faces[target], &step_faces[tool]],
                            radius.value(),
                            &step.id,
                            dec,
                        )?
                    }
                    Operation::Boolean { kind, target, tool } => {
                        plan.boolean(*kind, steps[target], steps[tool], dec)?
                    }
                    Operation::Offset { body, distance } => {
                        plan.distance_offset(steps[body], distance.value(), &step.id, dec)?
                    }
                    Operation::Shell {
                        body,
                        open,
                        thickness,
                    } => plan.recipe_distance_shell(
                        recipe,
                        (body, &step.id),
                        (&steps, &step_faces),
                        open,
                        thickness.value(),
                        dec,
                    )?,
                    Operation::ShellGraded {
                        body,
                        open,
                        thickness,
                    } => {
                        use catallax_features::graded_wall::Thickness;
                        match Thickness::new(thickness)? {
                            Thickness::Constant(thickness) => plan.recipe_distance_shell(
                                recipe,
                                (body, &step.id),
                                (&steps, &step_faces),
                                open,
                                &thickness,
                                dec,
                            )?,
                            Thickness::Graded(grade) => {
                                plan.graded_shell(steps[body], open, &grade, &step.id, dec)?
                            }
                        }
                    }
                    Operation::Thicken {
                        body,
                        faces,
                        thickness,
                        side,
                    } => plan.distance_thicken(
                        steps[body],
                        faces,
                        thickness.value(),
                        *side,
                        &step.id,
                        recipe.format != catallax_recipe::FORMAT,
                        dec,
                    )?,
                    Operation::ThickenGraded {
                        body,
                        faces,
                        thickness,
                        side,
                    } => {
                        use catallax_features::graded_wall::Thickness;
                        match Thickness::new(thickness)? {
                            Thickness::Constant(thickness) => plan.distance_thicken(
                                steps[body],
                                faces,
                                &thickness,
                                *side,
                                &step.id,
                                true,
                                dec,
                            )?,
                            Thickness::Graded(grade) => plan.graded_thicken(
                                steps[body],
                                faces,
                                &grade,
                                *side,
                                &step.id,
                                dec,
                            )?,
                        }
                    }
                    Operation::Extrude {
                        profile,
                        distance,
                        direction,
                    } => {
                        let built = features::Feature::extrude(
                            &profiles[profile],
                            &step.id,
                            Some(distance.value()),
                            direction.as_ref(),
                            false,
                            dec,
                        )?;
                        plan.feature(built, dec)?
                    }
                    Operation::ExtrudeOnFace {
                        profile,
                        body,
                        face,
                        normal_direction,
                        x_direction,
                        offset,
                        distance,
                        placement,
                    } => {
                        let profile = &profiles[profile];
                        catallax_features::check_face_profile(&profile.pose, dec)?;
                        let planes = planar_face::recovery::skin(
                            &plan,
                            steps[body],
                            Some((&step_faces[body], &step_domains[body])),
                            dec,
                        )?
                        .patches
                        .into_iter()
                        .filter(|patch| patch.origins.iter().any(|origin| face.matches(origin)))
                        .map(|patch| patch.plane)
                        .collect::<Vec<_>>();
                        let [x, y, z] = x_direction.0.each_ref().map(|n| n.value().clone());
                        let [nx, ny, nz] = normal_direction.0.each_ref().map(|n| n.value().clone());
                        let map = catallax_features::face_placement(
                            &planes,
                            &RVector3::new(nx, ny, nz),
                            &RVector3::new(x, y, z),
                            offset.value(),
                            placement,
                            dec,
                        )?;
                        let map = Isometry::from(&map);
                        let mut built = features::Feature::extrude(
                            profile,
                            &step.id,
                            Some(distance.value()),
                            None,
                            false,
                            dec,
                        )?;
                        if let Some((feature, faces)) = &mut built {
                            feature.transform(&map)?;
                            for face in faces {
                                geometry::face_geometry(face, map.surface(&face.surface), dec)?;
                            }
                        }
                        plan.feature(built, dec)?
                    }
                    Operation::ExtrudeThrough {
                        target,
                        profile,
                        direction,
                        side,
                    } => {
                        let built = features::Feature::extrude(
                            &profiles[profile],
                            &step.id,
                            None,
                            direction.as_ref(),
                            steps[target] == 0,
                            dec,
                        )?;
                        let mut tool = plan.feature(built, dec)?;
                        if let Some(
                            side @ (catallax_recipe::ThroughSide::Forward
                            | catallax_recipe::ThroughSide::Backward),
                        ) = side
                        {
                            let profile = &profiles[profile];
                            let normal = profile::rational_vector(
                                &profile.pose,
                                &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
                            );
                            let direction = direction
                                .as_ref()
                                .map(|v| {
                                    let [x, y, z] = v.0.each_ref().map(|n| n.value().clone());
                                    RVector3::new(x, y, z)
                                })
                                .unwrap_or_else(|| normal.clone());
                            let positive = direction.dot(&normal).sign() == Sign::Positive;
                            let forward = *side == catallax_recipe::ThroughSide::Forward;
                            let plane = Surface::Plane(catallax_shapes::Plane {
                                origin: profile
                                    .pose
                                    .apply_point(&catallax_shapes::Point3::origin()),
                                normal: normal
                                    .scaled(&Rational::from_i64(if positive == forward {
                                        -1
                                    } else {
                                        1
                                    }))
                                    .into(),
                                ref_dir: profile.pose.apply_vector(
                                    &RVector3::new(
                                        Rational::one(),
                                        Rational::zero(),
                                        Rational::zero(),
                                    )
                                    .to_real(),
                                ),
                            });
                            let face = geometry::face(
                                plane.clone(),
                                Origin {
                                    step: step.id.clone(),
                                    role: catallax_recipe::Role::Start,
                                },
                                dec,
                            )?;
                            let cap = plan.leaf(
                                geometry::Leaf::Cell(geometry::Cell::new(vec![plane], None)?),
                                vec![face],
                                dec,
                            )?;
                            tool = plan.boolean(BooleanKind::Intersect, tool, cap, dec)?;
                        }
                        plan.boolean(BooleanKind::Subtract, steps[target], tool, dec)?
                    }
                    Operation::Revolve {
                        profile,
                        axis,
                        angle,
                    } => {
                        let built = features::Feature::revolve(
                            &profiles[profile],
                            &step.id,
                            axis,
                            &angles.angle(angle.value(), dec)?,
                            dec,
                        )?;
                        plan.feature(built, dec)?
                    }
                    Operation::Pattern { body, layout } => {
                        catallax_features::pattern_placement(layout, 0, &angles, dec)?;
                        let source = steps[body];
                        let mut result = source;
                        for instance in 1..layout.count() {
                            let map = catallax_features::pattern_placement(
                                layout, instance, &angles, dec,
                            )?;
                            let copy = plan.copy(
                                source,
                                (&step_faces[body], &step_domains[body]),
                                &map,
                                (&step.id, shell_refusal),
                                instance,
                                dec,
                            )?;
                            result = plan.boolean(BooleanKind::Union, result, copy, dec)?;
                        }
                        result
                    }
                    Operation::Mirror {
                        body,
                        plane,
                        keep_original,
                    } => {
                        let map = catallax_features::mirror_placement(plane)?;
                        let source = steps[body];
                        let copy = plan.copy(
                            source,
                            (&step_faces[body], &step_domains[body]),
                            &map,
                            (&step.id, shell_refusal),
                            1,
                            dec,
                        )?;
                        if *keep_original {
                            plan.boolean(BooleanKind::Union, source, copy, dec)?
                        } else {
                            copy
                        }
                    }
                    Operation::Draft {
                        body,
                        faces,
                        pull,
                        neutral,
                        angle,
                        keep_regions,
                    } => {
                        let [x, y, z] = pull.0.each_ref().map(|n| n.value().clone());
                        let definition = catallax_features::draft::DraftDefinition::new(
                            RVector3::new(x, y, z).to_real(),
                            catallax_features::draft::neutral_plane(neutral),
                            &angles.angle(angle.value(), dec)?,
                            dec,
                        )?;
                        if let Some((target, skin, preserved)) = plan.preserved_source(
                            recipe,
                            body,
                            faces,
                            &definition,
                            (&steps, &step_faces),
                            dec,
                        )? {
                            let drafted = plan.draft(
                                (steps[&target], &step_faces[&target], Some(&skin)),
                                faces,
                                &definition,
                                (keep_regions.as_deref(), Some(&preserved)),
                                &step.id,
                                dec,
                            )?;
                            return Ok(Some(plan.restore_preserved(drafted, &preserved, dec)?));
                        }
                        let filtered_planar = faces.iter().any(|reference| {
                            !reference.touching.is_empty() || reference.near.is_some()
                        }) && step_faces[body].iter().all(|f| {
                            matches!(plan.faces[*f].surface, catallax_shapes::Surface::Plane(_))
                        });
                        let boundary = if steps[body] == 0 {
                            Some(catallax_features::draft::arrangement::Skin {
                                vertices: Vec::new(),
                                patches: Vec::new(),
                            })
                        } else if matches!(plan.instructions[steps[body]], Instruction::Leaf(_))
                            && !filtered_planar
                        {
                            None
                        } else {
                            Some(plan.draft_source_skin(recipe, body, &steps, &step_faces, dec)?)
                        };
                        plan.draft(
                            (steps[body], &step_faces[body], boundary.as_ref()),
                            faces,
                            &definition,
                            (keep_regions.as_deref(), None),
                            &step.id,
                            dec,
                        )?
                    }
                    Operation::Chamfer {
                        body,
                        edges,
                        distance,
                        other_distance,
                    } => plan.chamfer(
                        steps[body],
                        &step_faces[body],
                        edges,
                        &chamfer::Setbacks {
                            distances: [
                                distance.value().clone().into(),
                                other_distance
                                    .as_ref()
                                    .unwrap_or(distance)
                                    .value()
                                    .clone()
                                    .into(),
                            ],
                            ordered: other_distance.is_some(),
                        },
                        &step.id,
                        dec,
                    )?,
                    Operation::Fillet {
                        body,
                        edges,
                        radius,
                        overflow,
                        corner,
                        ..
                    } => plan.fillet(
                        steps[body],
                        &step_faces[body],
                        edges,
                        fillet::Settings {
                            radius: &radius.value().clone().into(),
                            closure: corner.unwrap_or(catallax_recipe::FilletCorner::Cliff),
                            roll_over: recipe.format != catallax_recipe::FORMAT,
                            spline_proofs: selected,
                            overflow: overflow.as_ref(),
                        },
                        &step.id,
                        dec,
                    )?,
                    Operation::ExtrudeTo {
                        target,
                        profile,
                        direction,
                        ..
                    }
                    | Operation::ExtrudeNext {
                        target,
                        profile,
                        direction,
                    } => {
                        let limit = if let Operation::ExtrudeTo { limit, .. } = &step.op {
                            Some(limit)
                        } else {
                            None
                        };
                        if !profiles[profile].loops.is_empty()
                            && matches!(
                                recipe.step(target).map(|s| &s.op),
                                Some(Operation::Torus { .. })
                            )
                        {
                            let cap =
                                catallax_features::end_condition::toroidal::AnnularCap::compile(
                                    recipe,
                                    target,
                                    profile,
                                    direction.as_ref(),
                                    limit,
                                    dec,
                                )?;
                            let built = features::Feature::extrude(
                                &profiles[profile],
                                &step.id,
                                Some(cap.distance()),
                                direction.as_ref(),
                                false,
                                dec,
                            )?;
                            let column = plan.feature(built, dec)?;
                            let surface = cap.surface().clone();
                            let face = geometry::face(
                                surface.clone(),
                                Origin {
                                    step: step.id.clone(),
                                    role: catallax_recipe::Role::End,
                                },
                                dec,
                            )?;
                            let target = plan.leaf(
                                geometry::Leaf::Cell(geometry::Cell::new(
                                    vec![surface],
                                    Some(cap.radius().clone()),
                                )?),
                                vec![face],
                                dec,
                            )?;
                            let kind = if cap.branch()
                                == catallax_features::end_condition::curved::Branch::Entry
                            {
                                BooleanKind::Subtract
                            } else {
                                BooleanKind::Intersect
                            };
                            plan.boolean(kind, column, target, dec)?
                        } else if !profiles[profile].loops.is_empty()
                            && matches!(
                                recipe.step(target).map(|s| &s.op),
                                Some(
                                    Operation::Sphere { .. }
                                        | Operation::Cylinder { .. }
                                        | Operation::Cone { .. }
                                )
                            )
                        {
                            let cap =
                                catallax_features::end_condition::curved::AuthoredCap::compile(
                                    recipe,
                                    target,
                                    profile,
                                    direction.as_ref(),
                                    limit,
                                    dec,
                                )?;
                            plan.curved_cap(&cap, &step.id, dec)?
                        } else {
                            let cap = catallax_features::end_condition::Capped::compile(
                                recipe,
                                target,
                                profile,
                                direction.as_ref(),
                                limit,
                                dec,
                            )?;
                            let built = features::Feature::extrude(
                                &profiles[profile],
                                &step.id,
                                None,
                                direction.as_ref(),
                                false,
                                dec,
                            )?;
                            let tool = plan.feature(built, dec)?;
                            let mut envelope = 0;
                            for cell in cap.cells.iter().filter(|c| c.active) {
                                let planes = cap.cell_planes(cell, dec)?;
                                let mut faces = Vec::new();
                                for (plane, role) in &planes {
                                    if let Some(role) = role {
                                        faces.push(geometry::face(
                                            Surface::Plane(plane.clone()),
                                            Origin {
                                                step: step.id.clone(),
                                                role: role.clone(),
                                            },
                                            dec,
                                        )?);
                                    }
                                }
                                let surfaces =
                                    planes.into_iter().map(|(p, _)| Surface::Plane(p)).collect();
                                let node = plan.leaf(
                                    geometry::Leaf::Cell(geometry::Cell::new(
                                        surfaces,
                                        Some(cap.column_radius.clone()),
                                    )?),
                                    faces,
                                    dec,
                                )?;
                                envelope = plan.boolean(BooleanKind::Union, envelope, node, dec)?;
                            }
                            plan.boolean(BooleanKind::Intersect, tool, envelope, dec)?
                        }
                    }
                    Operation::Hole {
                        target,
                        at,
                        diameter,
                        depth,
                        tip,
                        head,
                    } => {
                        catallax_features::hole::validate(
                            diameter.value(),
                            depth,
                            tip,
                            head.as_ref(),
                        )?;
                        let target = steps[target];
                        let bound = plan.node_radius(target, dec)?;
                        let mut tool_node = 0;
                        for placement in at {
                            let tool = catallax_features::hole::HoleTool::new(
                                placement,
                                diameter.value(),
                                depth,
                                tip,
                                head.as_ref(),
                                &bound,
                                &angles,
                                dec,
                            )?;
                            let start = plan.hole_start(target, &tool, bound.to_f64_nearest())?;
                            for (index, band) in tool.bands.iter().enumerate() {
                                if index == 0 && matches!(start, hole_start::Start::Level) {
                                    continue;
                                }
                                let side = tool.surface(band);
                                let lower = tool.cap(&band.depth[0], false);
                                let upper = tool.cap(&band.depth[1], true);
                                let mut faces = vec![geometry::face(
                                    side.clone(),
                                    Origin {
                                        step: step.id.clone(),
                                        role: catallax_recipe::Role::Hole {
                                            at: placement.id.clone(),
                                            part: band.part,
                                        },
                                    },
                                    dec,
                                )?];
                                for part in &band.end {
                                    faces.push(geometry::face(
                                        upper.clone(),
                                        Origin {
                                            step: step.id.clone(),
                                            role: catallax_recipe::Role::Hole {
                                                at: placement.id.clone(),
                                                part: *part,
                                            },
                                        },
                                        dec,
                                    )?);
                                }
                                let named = |surface: Surface, dec: &mut Decider| {
                                    geometry::face(
                                        surface,
                                        Origin {
                                            step: step.id.clone(),
                                            role: catallax_recipe::Role::Hole {
                                                at: placement.id.clone(),
                                                part: catallax_recipe::HolePart::Start,
                                            },
                                        },
                                        dec,
                                    )
                                };
                                let mut surfaces = vec![lower.clone(), upper, side];
                                match &start {
                                    hole_start::Start::Behind(plane) if index == 0 => {
                                        let plane = Surface::Plane(plane.clone());
                                        faces.push(named(plane.clone(), dec)?);
                                        surfaces.push(plane);
                                    }
                                    hole_start::Start::Beyond => {}
                                    _ if index == 1 => faces.push(named(lower, dec)?),
                                    _ => {}
                                }
                                let mut radius = placement
                                    .point
                                    .0
                                    .iter()
                                    .fold(Rational::zero(), |s, n| s + n.value().abs());
                                let mut axial = Rational::zero();
                                let mut radial = Rational::zero();
                                for x in &band.depth {
                                    let b = geometry::enclose(x, 128, dec)?;
                                    axial = axial.max(b.lo().abs().max(b.hi().abs()));
                                }
                                for x in &band.radius {
                                    radial = radial.max(geometry::enclose(x, 128, dec)?.hi());
                                }
                                radius = radius + axial + radial;
                                let node = plan.leaf(
                                    geometry::Leaf::Cell(geometry::Cell::new(
                                        surfaces,
                                        Some(radius),
                                    )?),
                                    faces,
                                    dec,
                                )?;
                                tool_node =
                                    plan.boolean(BooleanKind::Union, tool_node, node, dec)?;
                            }
                        }
                        plan.boolean(BooleanKind::Subtract, target, tool_node, dec)?
                    }
                    Operation::ImportMesh { file, pose, scale } => {
                        let source = files.get(&file.sha256).ok_or_else(|| {
                            Refusal::new(
                                "field.recipe",
                                format!(
                                    "step {}: missing mesh source {} with sha256 {}",
                                    step.id, file.name, file.sha256
                                ),
                            )
                        })?;
                        let actual = catallax_import::sha256_hex(source);
                        if actual != file.sha256 {
                            return Err(Refusal::new(
                                "field.recipe",
                                format!(
                                    "step {}: mesh source {} sha256 mismatch: expected {}, actual {actual}",
                                    step.id, file.name, file.sha256
                                ),
                            ).into());
                        }
                        let read =
                            catallax_import::mesh::ClosedMesh::read(source, scale.value(), dec)?;
                        if read.triangles().is_empty() {
                            0
                        } else {
                            let leaf = mesh::MeshLeaf::new(std::sync::Arc::new(read), pose)?;
                            plan.leaf(geometry::Leaf::Mesh(Box::new(leaf)), vec![], dec)?
                        }
                    }
                    Operation::Lattice {
                        region,
                        cell,
                        size,
                        frame,
                        radius,
                    } => {
                        let resolved = if let Grade::Distance {
                            faces,
                            near,
                            far,
                            span,
                        } = radius
                            && !faces.is_empty()
                        {
                            lattice_stage::check_lattice_distance(
                                size.value(),
                                [near.value(), far.value(), span.value()],
                            )?;
                            plan.compile_face_grade(
                                steps[region],
                                &step_faces[region],
                                radius,
                                dec,
                            )?
                        } else {
                            None
                        };
                        let lattice =
                            lattice::Lattice::new(cell, size.value(), frame, radius, resolved)?;
                        if lattice.is_empty() {
                            0
                        } else {
                            let beams =
                                plan.leaf(geometry::Leaf::Lattice(Box::new(lattice)), vec![], dec)?;
                            plan.boolean(BooleanKind::Intersect, steps[region], beams, dec)?
                        }
                    }
                    Operation::Gyroid {
                        region,
                        period,
                        level,
                        kind,
                        frame,
                    } => {
                        if *kind == catallax_recipe::GyroidKind::Sheet {
                            return Ok(Some(plan.sheet(
                                steps[region],
                                period.value(),
                                level,
                                frame,
                                dec,
                            )?));
                        }
                        let gyroid = if let Grade::Distance {
                            faces,
                            near,
                            far,
                            span,
                        } = level
                            && !faces.is_empty()
                        {
                            gyroid::check_distance_grade(near.value(), far.value(), span.value())?;
                            let resolved = plan.compile_face_grade(
                                steps[region],
                                &step_faces[region],
                                level,
                                dec,
                            )?;
                            gyroid::Gyroid::certified_resolved(
                                period.value(),
                                level,
                                *kind,
                                frame,
                                resolved,
                            )?
                        } else {
                            gyroid::Gyroid::new(period.value(), level, *kind, frame)?
                        };
                        match gyroid.saturated() {
                            Some(true) => steps[region],
                            Some(false) => 0,
                            None => {
                                let network = plan.leaf(
                                    geometry::Leaf::Gyroid(Box::new(gyroid)),
                                    vec![],
                                    dec,
                                )?;
                                plan.boolean(BooleanKind::Intersect, steps[region], network, dec)?
                            }
                        }
                    }
                    _ => {
                        let (leaf, faces) = geometry::compile(&step.op, &step.id, dec)?;
                        plan.leaf(leaf, faces, dec)?
                    }
                };
                Ok(Some(node))
            })();
            span.finish(
                dec,
                result.as_ref().err().map(ComparisonBuildRefusal::refusal),
                None,
            );
            if let Some(node) = result? {
                let mut faces = match &step.op {
                    Operation::Boolean { target, tool, .. } => step_faces[target]
                        .iter()
                        .chain(&step_faces[tool])
                        .copied()
                        .collect(),
                    Operation::ExtrudeThrough { target, .. } | Operation::Hole { target, .. } => {
                        step_faces[target].clone()
                    }
                    Operation::Shell { body, .. } | Operation::ShellGraded { body, .. } => {
                        step_faces[body].clone()
                    }
                    Operation::Lattice { region, .. } | Operation::Gyroid { region, .. } => {
                        step_faces[region].clone()
                    }
                    Operation::Pattern { body, .. }
                    | Operation::Fillet { body, .. }
                    | Operation::Chamfer { body, .. }
                    | Operation::Mirror {
                        body,
                        keep_original: true,
                        ..
                    } => step_faces[body].clone(),
                    _ => Vec::new(),
                };
                faces.extend(first_face..plan.faces.len());
                faces.sort_unstable();
                faces.dedup();
                let domains =
                    plan.snapshot_domains(&step.op, node, &faces, &step_faces, &step_domains);
                step_domains.insert(step.id.clone(), domains);
                step_faces.insert(step.id.clone(), faces);
                steps.insert(step.id.clone(), node);
            }
        }
        plan.root = steps[&recipe.result];
        for (&id, &domain) in step_faces[&recipe.result]
            .iter()
            .zip(&step_domains[&recipe.result])
        {
            plan.faces[id].in_result = true;
            plan.faces[id].domain = domain;
        }
        // The shell's display names enter the completed plan after downstream
        // features have resolved their operands against the modeling registry.
        if let Instruction::Leaf(leaf) = plan.instructions[plan.root]
            && let Some(shell) = plan.result_patch_shell()
        {
            let faces = shell.display_faces(leaf, dec)?;
            plan.faces.extend(faces);
        }
        plan.compact();
        Ok(plan)
    }

    /// Compiles a stock solid through its canonical sketch and sweep, with the
    /// same public origins as the direct analytic compiler.
    pub fn compile_canonical_stock(
        operation: &Operation,
        step: &catallax_recipe::StepId,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let Some(expansion) = catallax_recipe::CanonicalStock::new(operation, step)? else {
            return Ok(None);
        };
        let mut plan = Self::compile_checked(expansion.recipe(), dec)?;
        for (index, face) in plan.faces.iter_mut().enumerate() {
            let origin = expansion.origin(&face.origin);
            if origin != &face.origin {
                plan.definition_roles
                    .insert(index, face.origin.role.clone());
                face.origin = origin.clone();
            }
        }
        Ok(Some(plan))
    }

    fn definition_role(&self, face: usize) -> &catallax_recipe::Role {
        self.definition_roles
            .get(&face)
            .unwrap_or(&self.faces[face].origin.role)
    }

    fn node_radius(&self, node: usize, dec: &mut Decider) -> Result<Rational, Refusal> {
        let mut bounds: Vec<Option<Rational>> = Vec::with_capacity(node + 1);
        for instruction in &self.instructions[..=node] {
            let bound = match *instruction {
                Instruction::Empty => Some(Rational::zero()),
                Instruction::Leaf(i) => self.leaves[i].display_radius(dec)?,
                Instruction::Boolean { kind, a, b } => match kind {
                    BooleanKind::Subtract => bounds[a].clone(),
                    BooleanKind::Union => bounds[a]
                        .as_ref()
                        .zip(bounds[b].as_ref())
                        .map(|(a, b)| a.clone().max(b.clone())),
                    BooleanKind::Intersect => match (&bounds[a], &bounds[b]) {
                        (Some(a), Some(b)) => Some(a.clone().min(b.clone())),
                        (Some(a), None) | (None, Some(a)) => Some(a.clone()),
                        _ => None,
                    },
                },
            };
            bounds.push(bound);
        }
        bounds[node].clone().ok_or_else(|| {
            Refusal::new(
                "field.unbounded-target",
                "hole target has no certified finite bound",
            )
        })
    }

    fn curved_cap(
        &mut self,
        cap: &catallax_features::end_condition::curved::AuthoredCap,
        step: &catallax_recipe::StepId,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        let cells = cap.definition().construction(cap.side_ids(), dec)?;
        let mut leaf = |cell: &catallax_features::end_condition::curved::ConvexCell| -> Result<usize, Refusal> {
            let faces = cell.surfaces().iter().zip(cell.roles()).map(|(surface, role)| {
                geometry::face(surface.clone(), Origin { step: step.clone(), role: role.clone() }, dec)
            }).collect::<Result<Vec<_>, _>>()?;
            self.leaf(
                geometry::Leaf::Cell(geometry::Cell::new(cell.surfaces().to_vec(), Some(cell.radius().clone()))?),
                faces, dec,
            )
        };
        let column = leaf(&cells.column)?;
        let target = leaf(&cells.target)?;
        let clipper = cells.clipper.as_ref().map(&mut leaf).transpose()?;
        if let Some(clipper) = clipper {
            let slab = self.boolean(BooleanKind::Intersect, column, clipper, dec)?;
            self.boolean(BooleanKind::Subtract, slab, target, dec)
        } else {
            self.boolean(BooleanKind::Intersect, column, target, dec)
        }
    }

    fn feature(
        &mut self,
        built: Option<(features::Feature, Vec<Face>)>,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        match built {
            Some((feature, faces)) => self.leaf(geometry::Leaf::Feature(feature), faces, dec),
            None => Ok(0),
        }
    }

    fn leaf(
        &mut self,
        leaf: geometry::Leaf,
        mut faces: Vec<Face>,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        let mut found = None;
        for (id, previous) in self.leaves.iter().enumerate() {
            if previous.same_geometry(&leaf, dec)? {
                found = Some(id);
                break;
            }
        }
        let leaf_id = found.unwrap_or_else(|| {
            let id = self.leaves.len();
            self.leaves.push(leaf);
            id
        });
        for face in &mut faces {
            face.leaf = leaf_id;
        }
        self.faces.extend(faces);
        if let Some(id) = self
            .instructions
            .iter()
            .position(|n| matches!(n, Instruction::Leaf(i) if *i == leaf_id))
        {
            Ok(id)
        } else {
            self.instructions.push(Instruction::Leaf(leaf_id));
            Ok(self.instructions.len() - 1)
        }
    }

    /// Applies an exact rigid motion without changing the recipe or metric.
    pub fn transformed(&self, pose: &Pose, dec: &mut Decider) -> Result<Self, Refusal> {
        let pose = Pose::new(pose.rotation.clone(), pose.translation.clone(), dec)?;
        let map = Isometry::from(&pose);
        let mut result = self.clone();
        result.planar_memberships = Default::default();
        for leaf in &mut result.leaves {
            leaf.transform(&map)?;
            leaf.rebuild_after_transform(dec)?;
        }
        for face in &mut result.faces {
            geometry::face_geometry(face, face.surface.transformed(&pose), dec)?;
        }
        Ok(result)
    }

    fn copy(
        &mut self,
        source: usize,
        source_faces: (&[usize], &[usize]),
        map: &Isometry,
        (step, shell_refusal): (
            &catallax_recipe::StepId,
            fn(Refusal) -> ComparisonBuildRefusal,
        ),
        instance: u32,
        dec: &mut Decider,
    ) -> Result<usize, ComparisonBuildRefusal> {
        let (source_faces, source_domains) = source_faces;
        let end = source + 1;
        let first_face = self.faces.len();
        let mut live = vec![false; end];
        live[source] = true;
        for i in (0..end).rev() {
            if !live[i] {
                continue;
            }
            match self.instructions[i] {
                Instruction::Boolean { a, b, .. } => {
                    live[a] = true;
                    live[b] = true;
                }
                Instruction::Leaf(id) if matches!(&self.leaves[id], geometry::Leaf::Shell(shell) if shell.blend_origin().is_some()) =>
                {
                    return Err(shell_refusal(Refusal::new(
                        "field.spline-copy",
                        "rounded spline shells cannot be copied by a pattern or mirror",
                    )));
                }
                _ => {}
            }
        }
        let mut remap = vec![0; end];
        for i in 1..end {
            if !live[i] {
                continue;
            }
            remap[i] = match self.instructions[i] {
                Instruction::Empty => 0,
                Instruction::Boolean { kind, a, b } => {
                    self.boolean(kind, remap[a], remap[b], dec)?
                }
                Instruction::Leaf(id) => {
                    let mut leaf = self.leaves[id].clone();
                    if let geometry::Leaf::Shell(shell) = &mut leaf {
                        shell.forget_loft_sides();
                    }
                    leaf.transform(map)
                        .map_err(ComparisonBuildRefusal::Ordinary)?;
                    leaf.rebuild_after_transform(dec)
                        .map_err(ComparisonBuildRefusal::Ordinary)?;
                    let mut faces = source_faces
                        .iter()
                        .map(|i| &self.faces[*i])
                        .enumerate()
                        .filter(|(_, f)| f.leaf == id)
                        .map(|(index, f)| {
                            let mut face = f.clone();
                            face.domain = source_domains[index];
                            face
                        })
                        .collect::<Vec<_>>();
                    for face in &mut faces {
                        geometry::face_geometry(face, map.surface(&face.surface), dec)
                            .map_err(ComparisonBuildRefusal::Ordinary)?;
                        face.origin = catallax_features::copy_origin(step, instance, &face.origin);
                    }
                    self.leaf(leaf, faces, dec)
                        .map_err(ComparisonBuildRefusal::Ordinary)?
                }
            };
            if self.separated_unions.contains(&i) {
                self.separated_unions.insert(remap[i]);
            }
        }
        let mut copied = BTreeMap::new();
        for face in first_face..self.faces.len() {
            self.faces[face].domain =
                self.copy_domain(self.faces[face].domain, &remap, &mut copied);
        }
        Ok(remap[source])
    }

    fn boolean(
        &mut self,
        kind: BooleanKind,
        a: usize,
        b: usize,
        dec: &mut Decider,
    ) -> Result<usize, Refusal> {
        use BooleanKind::*;
        if kind == Intersect
            && a != b
            && let (Instruction::Leaf(i), Instruction::Leaf(j)) =
                (self.instructions[a], self.instructions[b])
            && self.leaves[i].separated_by_plane(&self.leaves[j], dec)?
        {
            return Ok(0);
        }
        if let Some(node) = Self::boolean_identity(kind, a, b) {
            return Ok(node);
        }
        self.instructions.push(Instruction::Boolean { kind, a, b });
        Ok(self.instructions.len() - 1)
    }

    fn boolean_identity(kind: BooleanKind, a: usize, b: usize) -> Option<usize> {
        use BooleanKind::*;
        match kind {
            Union if a == b || b == 0 => Some(a),
            Union if a == 0 => Some(b),
            Intersect if a == 0 || b == 0 => Some(0),
            Intersect if a == b => Some(a),
            Subtract if a == 0 || a == b => Some(0),
            Subtract if b == 0 => Some(a),
            _ => None,
        }
    }

    fn compact(&mut self) {
        self.planar_memberships = Default::default();
        let mut live = vec![false; self.instructions.len()];
        live[0] = true;
        live[self.root] = true;
        for i in (0..self.instructions.len()).rev() {
            if live[i]
                && let Instruction::Boolean { a, b, .. } = self.instructions[i]
            {
                live[a] = true;
                live[b] = true;
            }
        }
        let mut remap = vec![0; live.len()];
        let mut tape = Vec::new();
        self.leaf_registers = vec![None; self.leaves.len()];
        for (i, instruction) in self.instructions.iter().copied().enumerate() {
            if !live[i] {
                continue;
            }
            remap[i] = tape.len();
            let instruction = match instruction {
                Instruction::Boolean { kind, a, b } => Instruction::Boolean {
                    kind,
                    a: remap[a],
                    b: remap[b],
                },
                Instruction::Leaf(leaf) => {
                    self.leaf_registers[leaf] = Some(tape.len());
                    instruction
                }
                Instruction::Empty => instruction,
            };
            tape.push(instruction);
        }
        self.separated_unions = self
            .separated_unions
            .iter()
            .filter(|i| live[**i])
            .map(|i| remap[*i])
            .collect();
        self.root = remap[self.root];
        self.compact_domains(&live, &remap);
        self.instructions = tape;
        let mut polarities = vec![0u8; self.instructions.len()];
        polarities[self.root] = 1;
        self.leaf_polarities = vec![0; self.leaves.len()];
        for node in (0..self.instructions.len()).rev() {
            let sign = polarities[node];
            match self.instructions[node] {
                Instruction::Boolean { kind, a, b } => {
                    polarities[a] |= sign;
                    polarities[b] |= if kind == BooleanKind::Subtract {
                        ((sign & 1) << 1) | ((sign & 2) >> 1)
                    } else {
                        sign
                    };
                }
                Instruction::Leaf(leaf) => self.leaf_polarities[leaf] |= sign,
                Instruction::Empty => (),
            }
        }
    }

    /// Whether expression identities or separating primitive halfspaces proved emptiness.
    /// `false` makes no non-emptiness claim for general Boolean expressions.
    pub fn is_proven_empty(&self) -> bool {
        self.root == 0
    }

    /// All source faces, including candidates later trimmed away. Call
    /// [`Self::face_query`] to establish membership in the selected result.
    pub fn faces(&self) -> &[Face] {
        &self.faces
    }

    /// The unrounded closed patch shell when it alone defines the result.
    pub fn result_patch_shell(&self) -> Option<&patch_shell::Shell> {
        let Instruction::Leaf(index) = self.instructions[self.root] else {
            return None;
        };
        match &self.leaves[index] {
            geometry::Leaf::Shell(shell) if shell.blend_origin().is_none() => Some(shell),
            _ => None,
        }
    }
    /// The rolling-ball path pieces the plan's fillets compiled to (4.2a), in
    /// compile order. A piece whose face lies on a ring torus, a sphere or a
    /// cylinder registers it as a named face; other pieces' faces are not
    /// registered.
    pub fn rolling_pieces(&self) -> impl Iterator<Item = &rolling_region::piece::Piece> {
        self.leaves.iter().filter_map(|leaf| match leaf {
            geometry::Leaf::Rolling(piece) => Some(piece.as_ref()),
            _ => None,
        })
    }
    /// Handle for a current result candidate at a face-registry index.
    /// History and unused entries return `None`; Boolean trim membership still
    /// requires [`Self::face_query`]. Split names can have several such handles.
    pub fn result_face(&self, index: usize) -> Option<FaceId> {
        let face = self.faces.get(index)?;
        (face.in_result && self.leaf_registers[face.leaf].is_some()).then_some(FaceId(index))
    }

    /// Resolves a stable recipe name, preferring its surviving replacement support.
    pub fn select(&self, origin: &Origin) -> Option<FaceId> {
        self.faces
            .iter()
            .position(|f| {
                &f.origin == origin && f.in_result && self.leaf_registers[f.leaf].is_some()
            })
            .or_else(|| self.faces.iter().position(|f| &f.origin == origin))
            .map(FaceId)
    }

    /// Tentative scalar evaluation. Rejects NaN, infinities and finite inputs that
    /// overflow the approximate arithmetic. Signed zero is canonicalised to +0.
    pub fn fast(&self, point: [f64; 3], storage: &mut Workspace) -> Result<Approximate, Refusal> {
        Ok(Approximate {
            value: self.tentative::<Deterministic>(point, storage)?,
            true_distance_formula: self.true_distance_formula(),
        })
    }

    /// Unproved preview evaluation on the processor's own arithmetic. Same
    /// formulas, refusals and zero canonicalisation as [`Plan::fast`], but values
    /// may differ from it, and between machines, in the last digits. Display only.
    pub fn unproved_preview(
        &self,
        point: [f64; 3],
        storage: &mut Workspace,
    ) -> Result<UnprovedValue, Refusal> {
        Ok(UnprovedValue {
            value: self.tentative::<Processor>(point, storage)?,
            true_distance_formula: self.true_distance_formula(),
            hardware: PreviewHardware::Processor,
        })
    }

    fn true_distance_formula(&self) -> bool {
        let rounded_shell = |i: usize| matches!(&self.leaves[i], geometry::Leaf::Shell(shell) if shell.blend_origin().is_some());
        if let Instruction::Leaf(i) = self.instructions[self.root] {
            return self.leaves[i].true_distance() && !rounded_shell(i);
        }
        self.separated_unions.contains(&self.root)
    }

    fn tentative<A: Arithmetic>(
        &self,
        point: [f64; 3],
        storage: &mut Workspace,
    ) -> Result<f64, Refusal> {
        if point.iter().any(|p| !p.is_finite()) {
            return Err(Refusal::new(
                "field.non-finite-point",
                "fast coordinates must be finite",
            ));
        }
        storage.fast.clear();
        for instruction in &self.instructions {
            let value = match *instruction {
                Instruction::Empty => f64::INFINITY,
                Instruction::Leaf(i) => {
                    let value = self.leaves[i].fast_distance::<A>(point);
                    if !value.is_finite() {
                        return Err(Refusal::new(
                            "field.fast-range",
                            "use the proven evaluator for this numeric range",
                        ));
                    }
                    value
                }
                Instruction::Boolean { kind, a, b } => match kind {
                    BooleanKind::Union => storage.fast[a].min(storage.fast[b]),
                    BooleanKind::Intersect => storage.fast[a].max(storage.fast[b]),
                    BooleanKind::Subtract => storage.fast[a].max(-storage.fast[b]),
                },
            };
            storage.fast.push(if value == 0.0 { 0.0 } else { value });
        }
        Ok(storage.fast[self.root])
    }

    /// Authoritative evaluation at an exact rational point. Precision and local
    /// witness order are fixed, with no deadline or schedule-dependent refinement.
    /// Difficult Boolean zero sets return `Indeterminate`, never a false proof.
    pub fn proven(&self, point: &RPoint3, storage: &mut Workspace) -> Query {
        self.proven_checked(point, storage, &mut Decider::default())
            .unwrap_or_else(|_| unresolved_query())
    }

    /// Authoritative query under the shared policy, preserving numeric failures.
    pub fn proven_checked(
        &self,
        point: &RPoint3,
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<Query, Refusal> {
        if self.root == 0 {
            let infinity = Interval::point(f64::INFINITY).unwrap();
            return Ok(Query {
                location: Location::Outside,
                value: Value::Residual(infinity),
                distance: DistanceBound {
                    millimetres: infinity,
                },
                direction: Direction::Undefined,
            });
        }
        let coordinates = [point.x.clone(), point.y.clone(), point.z.clone()];
        storage.values.clear();
        storage.locations.clear();
        for instruction in &self.instructions {
            let (value, location) = match *instruction {
                // Empty is folded out of every non-empty expression, so its
                // numeric register is unused and needs no infinite binary ball.
                Instruction::Empty => (Ball::integer(0), Location::Outside),
                Instruction::Leaf(i) => {
                    let location = self.leaves[i].location(&coordinates, dec)?;
                    (
                        self.leaves[i].proven_distance(point, location, dec)?,
                        location,
                    )
                }
                Instruction::Boolean { kind, a, b } => {
                    let value = match kind {
                        BooleanKind::Union => storage.values[a].min(&storage.values[b]),
                        BooleanKind::Intersect => storage.values[a].max(&storage.values[b]),
                        BooleanKind::Subtract => storage.values[a].max(&(-&storage.values[b])),
                    };
                    (
                        value,
                        combine(kind, storage.locations[a], storage.locations[b]),
                    )
                }
            };
            storage.values.push(value);
            storage.locations.push(location);
        }
        let true_distance = matches!(self.instructions[self.root], Instruction::Leaf(i) if self.leaves[i].true_distance())
            || self.separated_unions.contains(&self.root);
        let mut location = storage.locations[self.root];
        storage.active.clear();
        let composite = matches!(self.instructions[self.root], Instruction::Boolean { .. });
        if matches!(location, Location::Boundary | Location::Indeterminate) {
            if composite {
                storage.boundary_nodes.clear();
                storage
                    .boundary_nodes
                    .resize(self.instructions.len(), false);
                storage.boundary_nodes[self.root] = true;
                for slot in (0..self.instructions.len()).rev() {
                    if !storage.boundary_nodes[slot]
                        || matches!(
                            storage.locations[slot],
                            Location::Inside | Location::Outside
                        )
                    {
                        continue;
                    }
                    if let Instruction::Boolean { a, b, .. } = self.instructions[slot] {
                        // A strict child is locally constant, so its hidden boundaries
                        // cannot contribute a surviving face through this Boolean.
                        storage.boundary_nodes[a] = true;
                        storage.boundary_nodes[b] = true;
                    }
                }
            }
            for (id, face) in self.faces.iter().enumerate() {
                if face.in_result
                    && self.leaf_registers[face.leaf].is_some_and(|slot| {
                        (!composite || storage.boundary_nodes[slot])
                            && storage.locations[slot] == Location::Boundary
                    })
                    && polynomial_sign(&face.polynomial, &coordinates, dec)? == Sign::Zero
                    && self.leaves[face.leaf].on_face(
                        &face.origin,
                        self.definition_role(id),
                        &coordinates,
                        dec,
                    )? != Some(false)
                {
                    storage.active.push(id);
                }
            }
        }
        if location == Location::Indeterminate {
            if let Some(proven) = self.planar_location(&coordinates, storage, dec)? {
                location = proven;
            } else if self.boundary_witness(&coordinates, storage, dec)? {
                location = Location::Boundary;
            } else if let Some(proven) = self.smooth_location(&coordinates, storage, dec)? {
                location = proven;
            }
        }
        let direction = if location == Location::Boundary {
            self.direction(&coordinates, storage, dec)?
        } else {
            Direction::Undefined
        };
        let enclosure = storage.values[self.root].to_interval();
        let absolute = unsigned(enclosure);
        let distance = if location == Location::Boundary {
            Interval::point(0.0).unwrap()
        } else if true_distance {
            absolute
        } else {
            Interval::new(absolute.lo(), f64::INFINITY).unwrap()
        };
        Ok(Query {
            location,
            value: if true_distance {
                Value::TrueDistance(enclosure)
            } else {
                Value::Residual(enclosure)
            },
            distance: DistanceBound {
                millimetres: distance,
            },
            direction,
        })
    }

    fn ray(
        &self,
        p: &[Rational; 3],
        d: &Vector3,
        storage: &mut Vec<Location>,
        dec: &mut Decider,
    ) -> Result<Location, Refusal> {
        storage.clear();
        for instruction in &self.instructions {
            let location = match *instruction {
                Instruction::Empty => Location::Outside,
                Instruction::Leaf(i) => self.leaves[i].ray(p, d, dec)?,
                Instruction::Boolean { kind, a, b } => combine(kind, storage[a], storage[b]),
            };
            storage.push(location);
        }
        Ok(storage[self.root])
    }

    fn planar_location(
        &self,
        p: &[Rational; 3],
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<Option<Location>, Refusal> {
        storage.planes.clear();
        for (slot, instruction) in self.instructions.iter().enumerate() {
            if let Instruction::Leaf(i) = *instruction {
                match storage.locations[slot] {
                    Location::Boundary => {
                        if !self.leaves[i].planes_at(p, &mut storage.planes, dec)? {
                            return Ok(None);
                        }
                    }
                    Location::Indeterminate => return Ok(None),
                    _ => (),
                }
            }
        }
        // Most genuine corners have cheap transverse witnesses. Exhaustive
        // plane cells are needed only when that search cannot prove boundary.
        if storage.planes.len() > 1 && self.boundary_witness(p, storage, dec)? {
            return Ok(Some(Location::Boundary));
        }
        planar::classify(&storage.planes, dec, |n, dec| {
            self.ray(p, n, &mut storage.rays, dec)
        })
    }

    /// Settles a point where every leaf on whose boundary it lies is, near
    /// it, one side of the same smooth surface (4.2a: a rolling piece's wall
    /// on the support it shares with the body). Away from that surface each
    /// such leaf, and every leaf the point is strictly inside or outside, is
    /// constant near the point, so the result is constant on each side: the
    /// rays along the surface's normal and against it read the two sides, as
    /// `planar::classify` reads the cells of several planes. Equal monic
    /// polynomials with a nonzero gradient at the point are one smooth
    /// surface there. `None` where a leaf is unsettled or bounded otherwise.
    fn smooth_location(
        &self,
        p: &[Rational; 3],
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<Option<Location>, Refusal> {
        let mut surface: Option<(RealPoly, [RealPoly; 3])> = None;
        for (slot, instruction) in self.instructions.iter().enumerate() {
            let Instruction::Leaf(i) = *instruction else {
                continue;
            };
            match storage.locations[slot] {
                Location::Indeterminate => return Ok(None),
                Location::Boundary => {
                    let Some(polynomial) = self.leaves[i].smooth_side(p, dec)? else {
                        return Ok(None);
                    };
                    let (monic, gradient) = geometry::support_geometry(&polynomial, dec)?;
                    match &surface {
                        None => surface = Some((monic, gradient)),
                        Some((known, _)) => {
                            if !known.equals(&monic, dec)? {
                                return Ok(None);
                            }
                        }
                    }
                }
                Location::Inside | Location::Outside => {}
            }
        }
        let Some((_, gradient)) = surface else {
            return Ok(None);
        };
        let values = p.clone().map(Real::from);
        let n = Vector3::new(
            gradient[0].eval_real(&values),
            gradient[1].eval_real(&values),
            gradient[2].eval_real(&values),
        );
        if geometry::sign(&n.norm_squared(), dec)? == Sign::Zero {
            return Ok(None);
        }
        let ahead = self.ray(p, &n, &mut storage.rays, dec)?;
        let behind = self.ray(p, &n.scaled(&Real::from_i64(-1)), &mut storage.rays, dec)?;
        Ok(match (ahead, behind) {
            (Location::Inside, Location::Inside) => Some(Location::Inside),
            (Location::Outside, Location::Outside) => Some(Location::Outside),
            (Location::Inside, Location::Outside) | (Location::Outside, Location::Inside) => {
                Some(Location::Boundary)
            }
            _ => None,
        })
    }

    fn boundary_witness(
        &self,
        p: &[Rational; 3],
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let mut inside = false;
        let mut outside = false;
        for &id in &storage.active {
            let n = normal(&self.faces[id], p);
            if geometry::sign(&n.norm_squared(), dec)? == Sign::Zero {
                continue;
            }
            for n in [n.clone(), n.scaled(&Real::from_i64(-1))] {
                let loc = self.ray(p, &n, &mut storage.rays, dec)?;
                inside |= loc == Location::Inside;
                outside |= loc == Location::Outside;
            }
            if inside && outside {
                return Ok(true);
            }
        }
        // A fixed rational corpus also reaches box corners and transverse edges.
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    if x == 0 && y == 0 && z == 0 {
                        continue;
                    }
                    let n = RVector3::new(x.into(), y.into(), z.into()).to_real();
                    let loc = self.ray(p, &n, &mut storage.rays, dec)?;
                    inside |= loc == Location::Inside;
                    outside |= loc == Location::Outside;
                    if inside && outside {
                        return Ok(true);
                    }
                }
            }
        }
        Ok(false)
    }

    fn oriented_normal(
        &self,
        face: &Face,
        p: &[Rational; 3],
        storage: &mut Vec<Location>,
        dec: &mut Decider,
    ) -> Result<Option<Vector3>, Refusal> {
        let n = normal(face, p);
        if geometry::sign(&n.norm_squared(), dec)? == Sign::Zero {
            return Ok(None);
        }
        let plus = self.ray(p, &n, storage, dec)?;
        let minus = self.ray(p, &n.scaled(&Real::from_i64(-1)), storage, dec)?;
        Ok(match (plus, minus) {
            (Location::Outside, Location::Inside) => Some(n),
            (Location::Inside, Location::Outside) => Some(n.scaled(&Real::from_i64(-1))),
            _ => None,
        })
    }

    fn direction(
        &self,
        p: &[Rational; 3],
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<Direction, Refusal> {
        let mut result: Option<Vector3> = None;
        for &id in &storage.active {
            let Some(n) = self.oriented_normal(&self.faces[id], p, &mut storage.rays, dec)? else {
                return Ok(Direction::Ambiguous);
            };
            if let Some(previous) = &result {
                if geometry::sign(&n.cross(previous).norm_squared(), dec)? != Sign::Zero
                    || geometry::sign(&n.dot(previous), dec)? != Sign::Positive
                {
                    return Ok(Direction::Ambiguous);
                }
            } else {
                result = Some(n);
            }
        }
        result.map_or(Ok(Direction::Ambiguous), |n| unit_direction(n, dec))
    }

    /// Tests a selected face's actual domain. Invalid handles return a refusal;
    /// buried faces do not become selectable boundary patches by name alone.
    pub fn face_query(
        &self,
        id: FaceId,
        point: &RPoint3,
        storage: &mut Workspace,
    ) -> Result<FaceQuery, Refusal> {
        self.face_query_checked(id, point, storage, &mut Decider::default())
    }

    /// Named-face query with an explicit shared proof policy.
    pub fn face_query_checked(
        &self,
        id: FaceId,
        point: &RPoint3,
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<FaceQuery, Refusal> {
        let origin = &self
            .faces
            .get(id.0)
            .ok_or_else(|| Refusal::new("field.face-id", "face handle is not in this plan"))?
            .origin;
        let mut chosen: Option<(usize, FaceQuery)> = None;
        let mut indeterminate = false;
        for (index, face) in self
            .faces
            .iter()
            .enumerate()
            .filter(|(_, f)| &f.origin == origin)
        {
            let query = self.face_candidate_query(FaceId(index), point, storage, dec)?;
            match query.state {
                FaceState::OnFace => {
                    if let Some((old, previous)) = &mut chosen {
                        if !same_support(&self.faces[*old], face, dec)? {
                            previous.direction = Direction::Ambiguous;
                        }
                    } else {
                        chosen = Some((index, query));
                    }
                }
                FaceState::Indeterminate => indeterminate = true,
                FaceState::NotOnFace => (),
            }
        }
        if let Some((_, mut query)) = chosen {
            if indeterminate {
                query.direction = Direction::Ambiguous;
            }
            return Ok(query);
        }
        Ok(FaceQuery {
            state: if indeterminate {
                FaceState::Indeterminate
            } else {
                FaceState::NotOnFace
            },
            direction: if indeterminate {
                Direction::Ambiguous
            } else {
                Direction::Undefined
            },
        })
    }

    fn face_candidate_query(
        &self,
        id: FaceId,
        point: &RPoint3,
        storage: &mut Workspace,
        dec: &mut Decider,
    ) -> Result<FaceQuery, Refusal> {
        let face = self
            .faces
            .get(id.0)
            .ok_or_else(|| Refusal::new("field.face-id", "face handle is not in this plan"))?;
        let p = [point.x.clone(), point.y.clone(), point.z.clone()];
        let absent = FaceQuery {
            state: FaceState::NotOnFace,
            direction: Direction::Undefined,
        };
        if !face.in_result || face.domain == 1 || self.leaf_registers[face.leaf].is_none() {
            return Ok(absent);
        }
        if polynomial_sign(&face.polynomial, &p, dec)? != Sign::Zero {
            return Ok(absent);
        }
        if matches!(self.instructions[self.root], Instruction::Leaf(i) if i == face.leaf)
            && let geometry::Leaf::Draft(region) = &self.leaves[face.leaf]
            && let Some(n) = region.interior_normal(&face.origin, &p, dec)?
        {
            return Ok(FaceQuery {
                state: FaceState::OnFace,
                direction: unit_direction(n, dec)?,
            });
        }
        match self.leaves[face.leaf].location(&p, dec)? {
            Location::Inside | Location::Outside => return Ok(absent),
            Location::Indeterminate => {
                return Ok(FaceQuery {
                    state: FaceState::Indeterminate,
                    direction: Direction::Ambiguous,
                });
            }
            Location::Boundary => (),
        }
        match self.leaves[face.leaf].on_face(&face.origin, self.definition_role(id.0), &p, dec)? {
            Some(false) => return Ok(absent),
            None => {
                return Ok(FaceQuery {
                    state: FaceState::Indeterminate,
                    direction: Direction::Ambiguous,
                });
            }
            Some(true) => (),
        }
        // For a sole result leaf, the membership and trim proofs above already
        // prove result ownership. A face query needs no distance evaluation.
        if !matches!(self.instructions[self.root], Instruction::Leaf(_)) {
            let query = self.proven_checked(point, storage, dec)?;
            if matches!(query.location, Location::Inside | Location::Outside) {
                return Ok(absent);
            }
            if !storage.active.contains(&id.0) {
                return Ok(absent);
            }
            if self.domain_excludes_point(face.domain, &storage.locations, &mut storage.domains) {
                return Ok(absent);
            }
            for &other in &storage.active {
                if !same_support(face, &self.faces[other], dec)? {
                    return Ok(FaceQuery {
                        state: FaceState::Indeterminate,
                        direction: Direction::Ambiguous,
                    });
                }
            }
        }
        if let Some(query) = self.domain_normal(face, &p, storage, dec)? {
            return Ok(query);
        }
        if matches!(self.instructions[self.root], Instruction::Leaf(i) if i == face.leaf) {
            return Ok(FaceQuery {
                state: FaceState::OnFace,
                direction: Direction::Ambiguous,
            });
        }
        Ok(FaceQuery {
            state: FaceState::Indeterminate,
            direction: Direction::Ambiguous,
        })
    }

    /// Evaluates independent points on the shared pool, in input order.
    /// Under an existing request allowance, preserves the scalar proof-cache
    /// sequence and work exactly. Independent polynomial arithmetic still uses
    /// the pool. Use [`Self::proven_batch_checked`] for ordered numeric jobs
    /// with cold per-item caches and typed refusals.
    pub fn proven_batch<'a>(&self, points: &[RPoint3], storage: &'a mut Batch) -> &'a [Query] {
        if catallax_numbers::operation_budget_active() {
            storage.proven.clear();
            for point in points {
                storage
                    .proven
                    .push(self.proven(point, &mut storage.workspace));
            }
            return &storage.proven;
        }
        storage.proven.clear();
        for points in points.chunks(8192) {
            storage.proven.extend(workers::map_init(
                points,
                Workspace::default,
                |workspace, point| self.proven(point, workspace),
            ));
        }
        &storage.proven
    }

    /// Proven batch queries with typed numeric failures and no partial output.
    /// Each independent item uses cold proof caches and the default numeric policy.
    /// One cancellation checkpoint is charged before each query.
    pub fn proven_batch_checked<'a>(
        &self,
        points: &[RPoint3],
        storage: &'a mut Batch,
    ) -> Result<&'a [Query], Refusal> {
        storage.proven.clear();
        storage
            .proven
            .extend(workers::numeric_map(points, |workspace, point| {
                let mut dec = Decider::default();
                dec.check_deadline()?;
                self.proven_checked(point, workspace, &mut dec)
            })?);
        Ok(&storage.proven)
    }

    /// Checks named-face points on the shared pool with ordered reservations.
    /// Each item uses the default numeric policy and cold proof caches.
    /// One cancellation checkpoint is charged before each query.
    /// Returns a typed refusal without exposing partial results.
    pub fn face_batch_checked(
        &self,
        points: &[(FaceId, RPoint3)],
    ) -> Result<Vec<FaceQuery>, Refusal> {
        workers::numeric_map(points, |workspace, (face, point)| {
            let mut dec = Decider::default();
            dec.check_deadline()?;
            self.face_query_checked(*face, point, workspace, &mut dec)
        })
    }

    /// Tentative batch evaluation. On failure no partial results are retained.
    pub fn fast_batch<'a>(
        &self,
        points: &[[f64; 3]],
        storage: &'a mut Batch,
    ) -> Result<&'a [Approximate], Refusal> {
        let results = workers::map_init(points, Workspace::default, |workspace, &point| {
            self.tentative::<Deterministic>(point, workspace)
        });
        let true_distance_formula = self.true_distance_formula();
        storage.fast.clear();
        for result in results {
            match result {
                Ok(value) => storage.fast.push(Approximate {
                    value,
                    true_distance_formula,
                }),
                Err(error) => {
                    storage.fast.clear();
                    return Err(error);
                }
            }
        }
        Ok(&storage.fast)
    }
}

fn combine(kind: BooleanKind, a: Location, b: Location) -> Location {
    use Location::*;
    match kind {
        BooleanKind::Union => {
            if a == Inside || b == Inside {
                Inside
            } else if a == Outside && b == Outside {
                Outside
            } else {
                Indeterminate
            }
        }
        BooleanKind::Intersect => {
            if a == Outside || b == Outside {
                Outside
            } else if a == Inside && b == Inside {
                Inside
            } else {
                Indeterminate
            }
        }
        BooleanKind::Subtract => {
            if a == Outside || b == Inside {
                Outside
            } else if a == Inside && b == Outside {
                Inside
            } else {
                Indeterminate
            }
        }
    }
}
fn unsigned(value: Interval) -> Interval {
    Interval::new(
        if value.contains_zero() {
            0.0
        } else {
            value.lo().abs().min(value.hi().abs())
        },
        value.lo().abs().max(value.hi().abs()),
    )
    .unwrap()
}
fn polynomial_sign(poly: &RealPoly, p: &[Rational; 3], dec: &mut Decider) -> Result<Sign, Refusal> {
    if let Some(poly) = poly.rational() {
        return Ok(poly.eval(p).sign());
    }
    geometry::sign(&poly.eval_real(&p.clone().map(Real::from)), dec)
}
fn normal(face: &Face, p: &[Rational; 3]) -> Vector3 {
    let values = p.clone().map(Real::from);
    Vector3::new(
        face.gradient[0].eval_real(&values),
        face.gradient[1].eval_real(&values),
        face.gradient[2].eval_real(&values),
    )
}
fn unit_direction(n: Vector3, dec: &mut Decider) -> Result<Direction, Refusal> {
    if let Some(n) = n.as_rational() {
        let norm = Ball::from_rational(&n.norm_squared(), PRECISION)
            .sqrt()
            .expect("nonzero rational norm");
        let components = [n.x, n.y, n.z].map(|r| {
            Ball::from_rational(&r, PRECISION)
                .checked_div(&norm)
                .expect("positive norm")
                .to_interval()
        });
        return Ok(Direction::Unique(components));
    }
    let length = n.norm_squared().sqrt();
    Ok(Direction::Unique([
        geometry::enclose(&(&n.x / &length), PRECISION, dec)?.to_interval(),
        geometry::enclose(&(&n.y / &length), PRECISION, dec)?.to_interval(),
        geometry::enclose(&(&n.z / &length), PRECISION, dec)?.to_interval(),
    ]))
}
fn same_support(a: &Face, b: &Face, dec: &mut Decider) -> Result<bool, Refusal> {
    a.support.equals(&b.support, dec)
}
fn unresolved_query() -> Query {
    Query {
        location: Location::Indeterminate,
        value: Value::Residual(Interval::entire()),
        distance: DistanceBound {
            millimetres: Interval::new(0.0, f64::INFINITY).unwrap(),
        },
        direction: Direction::Ambiguous,
    }
}
