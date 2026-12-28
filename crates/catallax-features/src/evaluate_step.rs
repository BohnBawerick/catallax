//! One B-rep recipe step and its effects on the build.
//!
//! [`run`] builds one step from the values and records that earlier steps
//! published. Its [`Outcome`] holds the value the step made, what it appends
//! to the records carried from step to step, and which records it read. A
//! refusal comes back as the step's outward refusal. The step never changes a
//! published record in place: the evaluator publishes each outcome in step
//! order and keeps the checkpoints.
//!
//! [`Effects::of`] declares, before a step runs, which records it may read or
//! change. The work-span profiler orders steps by it, and an outcome that
//! reaches past the declaration fails a debug assertion in the evaluator.
//! Recipe input IDs name the step values a step reads; the records are what
//! those IDs cannot name. Reads of the model are tracked by the model itself
//! (`Model::watch`), and a step's model additions can be replayed onto a
//! grown model (`Model::replay`); reuse of a step outcome builds on both.

use super::*;
use crate::{chamfer::ChamferDefinition, fillet::FilletDefinition};
use catallax_recipe::{Origin, Step};
use std::cell::Cell;

/// A record the build carries from step to step, besides the model and the
/// value each step makes.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(super) enum Record {
    /// Generating definitions of fillets and their placed copies.
    Fillets,
    /// Faces that fillets and drafts removed.
    Consumed,
    /// Generating definitions of chamfers and their placed copies.
    Chamfers,
    /// Field-only steps carried as their region envelope.
    StandIns,
}

/// A set of records.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub(super) struct Records(u8);

impl Records {
    const fn of(records: &[Record]) -> Self {
        let mut set = 0;
        let mut i = 0;
        while i < records.len() {
            set |= 1 << records[i] as u8;
            i += 1;
        }
        Self(set)
    }
    fn with(self, record: Record) -> Self {
        Self(self.0 | Self::of(&[record]).0)
    }
    fn covers(self, other: Self) -> bool {
        other.0 & !self.0 == 0
    }
    #[cfg(any(test, feature = "work-span"))]
    fn meets(self, other: Self) -> bool {
        self.0 & other.0 != 0
    }
}

/// The feature registries: the records of feature history that the build
/// keeps in step order and that the profiler treats as one shared output.
#[cfg(any(test, feature = "work-span"))]
const FEATURE_REGISTRIES: Records =
    Records::of(&[Record::Fillets, Record::Consumed, Record::Chamfers]);

/// The records a step reads and the records it appends to.
#[derive(Clone, Copy, Default, PartialEq, Eq, Debug)]
pub(super) struct Effects {
    pub(super) reads: Records,
    pub(super) writes: Records,
}

impl Effects {
    /// The records `op` may read or append to, declared before it runs.
    pub(super) fn of(op: &Operation) -> Self {
        use Record::{Chamfers, Consumed, Fillets, StandIns};
        let (reads, writes): (&[Record], &[Record]) = match op {
            Operation::Draft { .. } => (&[], &[Consumed]),
            // A fillet selection can name the strips of earlier fillets.
            Operation::Fillet { .. } | Operation::FilletVariable { .. } => {
                (&[Fillets], &[Fillets, Consumed])
            }
            Operation::Chamfer { .. } => (&[], &[Chamfers]),
            // A placed copy carries the fillet and chamfer records of its source.
            Operation::Pattern { .. } | Operation::Mirror { .. } => {
                (&[Fillets, Chamfers], &[Fillets, Chamfers])
            }
            Operation::Lattice { .. } | Operation::Gyroid { .. } => (&[], &[StandIns]),
            _ => (&[], &[]),
        };
        Self {
            reads: Records::of(reads),
            writes: Records::of(writes),
        }
    }

    /// Whether the step reads or extends the feature registries, and so
    /// waits for the last step that changed them.
    #[cfg(any(test, feature = "work-span"))]
    pub(super) fn feature_registries(self) -> bool {
        Records(self.reads.0 | self.writes.0).meets(FEATURE_REGISTRIES)
    }

    /// Whether every read and write of `actual` is declared here.
    pub(super) fn covers(self, actual: Self) -> bool {
        self.reads.covers(actual.reads) && self.writes.covers(actual.writes)
    }
}

/// Read access to the published records. It notes each record read.
pub(super) struct Published<'a> {
    fillets: &'a [FilletDefinition],
    chamfers: &'a [ChamferDefinition],
    read: Cell<Records>,
}

impl<'a> Published<'a> {
    pub(super) fn new(fillets: &'a [FilletDefinition], chamfers: &'a [ChamferDefinition]) -> Self {
        Self {
            fillets,
            chamfers,
            read: Cell::default(),
        }
    }
    fn note(&self, record: Record) {
        self.read.set(self.read.get().with(record));
    }
    fn fillets(&self) -> &'a [FilletDefinition] {
        self.note(Record::Fillets);
        self.fillets
    }
    fn chamfers(&self) -> &'a [ChamferDefinition] {
        self.note(Record::Chamfers);
        self.chamfers
    }
}

/// What earlier steps published: their values by step ID, and the records.
pub(super) struct Inputs<'a> {
    pub(super) profiles: &'a OrdMap<StepId, Profile>,
    pub(super) paths: &'a OrdMap<StepId, crate::sweep::Path>,
    pub(super) bodies: &'a OrdMap<StepId, BodyValue>,
    pub(super) meshes: &'a OrdMap<StepId, crate::mesh_ops::MeshValue>,
    pub(super) records: Published<'a>,
    /// The turn built for each angle of the whole recipe.
    pub(super) angles: &'a crate::AnglePlan,
}

/// The optional constructions of one evaluation.
pub(super) struct Modes<'a, 'c> {
    /// Certified offsets and the booleans that read them.
    pub(super) certification: Option<&'a mut crate::certified::CertificationContext<'c>>,
    /// Numerical sweeps along helices and guides.
    pub(super) numerical_sweep: Option<&'a mut crate::general_sweep::Context>,
    /// The numerical continuation of fillets, holes and warps.
    pub(super) numerical: Option<&'a mut numerical_fillet::Context>,
}

/// The value one step makes.
pub(super) enum Value {
    /// Reference data, or a path that only the numerical sweep reads.
    Nothing,
    Profile(Profile),
    Path(crate::sweep::Path),
    Body(BodyValue),
    /// A mesh step's body and its exact triangles.
    Mesh(BodyValue, crate::mesh_ops::MeshValue),
    /// An import's body, its repair record and the placed lumps of each
    /// source solid.
    Import(
        BodyValue,
        catallax_import::RepairRecord,
        Vec<crate::import_edit::ImportedSolid>,
    ),
    /// A body with tolerant entities. The numerical continuation holds it;
    /// it never enters an exact checkpoint.
    Numerical,
}

impl Value {
    fn body(&self) -> Option<BodyId> {
        match self {
            Self::Body(value) | Self::Mesh(value, _) | Self::Import(value, ..) => Some(value.body),
            Self::Nothing | Self::Profile(_) | Self::Path(_) | Self::Numerical => None,
        }
    }
}

/// What one step appends to the records, in the order it made them.
#[derive(Default)]
pub(super) struct Changes {
    pub(super) fillets: Vec<FilletDefinition>,
    pub(super) consumed: Vec<crate::ConsumedFace>,
    pub(super) chamfers: Vec<ChamferDefinition>,
    pub(super) stand_ins: Vec<StandIn>,
}

impl Changes {
    fn written(&self) -> Records {
        let mut written = Records::default();
        for (record, empty) in [
            (Record::Fillets, self.fillets.is_empty()),
            (Record::Consumed, self.consumed.is_empty()),
            (Record::Chamfers, self.chamfers.is_empty()),
            (Record::StandIns, self.stand_ins.is_empty()),
        ] {
            if !empty {
                written = written.with(record);
            }
        }
        written
    }
}

/// One step's value, its record changes and the records it touched.
pub(super) struct Outcome {
    pub(super) value: Value,
    pub(super) changes: Changes,
    pub(super) effects: Effects,
}

/// Builds one step. A refusal is the step's outward refusal: a fillet or
/// distance feature that found no contact reports an unknown radius limit.
pub(super) fn run(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    modes: &mut Modes<'_, '_>,
    step: &Step,
    inputs: &Inputs<'_>,
    model: &mut Model,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    let span = catallax_numbers::OperationSpan::begin("brep", &step.id, step.op.name(), dec);
    let mut changes = Changes::default();
    // The exact steps have no construction for many edges of an opened part, and
    // no end within the allowance for some steps on one. The part is a solid like
    // any other, so the step goes on within a stated tolerance, as it does on a
    // part that opened with one. A request that contradicts itself is refused
    // whatever builds it, and is not tried again. Nor is a step that the
    // construction within a tolerance has refused already.
    if let Some(context) = modes.numerical.as_deref_mut() {
        context.tried = None;
    }
    let goes_on = modes
        .numerical
        .as_deref()
        .is_some_and(|context| context.goes_on_from_file(step, recipe));
    let mut exact = |modes: &mut Modes<'_, '_>, model: &mut Model, dec: &mut Decider| {
        build(recipe, files, modes, step, inputs, &mut changes, model, dec)
    };
    let mut result = if goes_on {
        // What the refused attempt charged is left to the second construction.
        catallax_numbers::refund_on_refusal(|| exact(modes, model, dec))
    } else {
        exact(modes, model, dec)
    };
    let again = match (&result, modes.numerical.as_deref_mut()) {
        (Err(refusal), Some(context))
            if goes_on
                && context.tried.is_none()
                && !own_fault(refusal)
                && refusal
                    .undecided()
                    .is_none_or(|cause| cause.code != "numbers.deadline") =>
        {
            Some(context.edited_step(step, inputs.bodies, model, inputs.angles, dec))
        }
        _ => None,
    };
    match again {
        Some(Ok(true)) => {
            changes = Changes::default();
            result = Ok(Value::Numerical);
        }
        Some(Err(within)) => {
            let within = tolerant::from_edit(within, step);
            result = result.map_err(|exact| neither(exact, within));
        }
        Some(Ok(false)) | None => {}
    }
    span.finish(
        dec,
        result.as_ref().err(),
        result
            .as_ref()
            .ok()
            .and_then(Value::body)
            .map(|id| &model.body(id).marks),
    );
    let value = result.map_err(|refusal| outward(&step.op, refusal))?;
    Ok(Outcome {
        value,
        effects: Effects {
            reads: inputs.records.read.get(),
            writes: changes.written(),
        },
        changes,
    })
}

/// Whether a step was refused for what it asks, which no other
/// construction can make good: a radius law that names several edges, an
/// edge given its two distances both ways, a size that is not positive.
///
/// A point that is as near to two edges is not among these. Whether it is
/// depends on how the file cuts its edges: a point at the place where a file
/// cuts one edge in two is as near to both pieces, and the construction
/// within a tolerance joins the pieces before it chooses. Where the point is
/// as near to two edges that are two, that construction says so too.
fn own_fault(refusal: &Refusal) -> bool {
    matches!(
        refusal.code,
        "fillet.ambiguous-edge"
            | "chamfer.ambiguous-order"
            | "chamfer.conflicting-distances"
            | "fillet.non-positive-radius"
            | "chamfer.non-positive-distance"
            | "import.invalid-decision"
            | "import.source-solid"
            | "import.left-open"
    )
}

/// The refusal of a step that the exact builders refused and the
/// construction within a tolerance refused too.
///
/// An attempt that ran out of work or time decided nothing, and is reported
/// as it is: the exact refusal before it would say the step cannot be built.
/// So is a request that contradicts itself.
/// A strip too large for the part is the request's own limit, found at a
/// place, so its code and place stand, with the exact refusal before them.
/// For any other the exact code stands, as it does without an opened file,
/// and the detail says what the second construction found.
fn neither(mut exact: Refusal, mut within: Refusal) -> Refusal {
    // What a step asks that contradicts itself is so whoever finds it.
    if within.undecided().is_some() || own_fault(&within) {
        return within;
    }
    if matches!(
        within.code,
        "fillet.radius-too-large" | "chamfer.tolerant-clearance"
    ) {
        within.detail = format!(
            "exact path refused {}: {}; within a tolerance: {}",
            exact.code, exact.detail, within.detail
        );
        return within;
    }
    exact.detail = format!(
        "{}; within a tolerance the step refused {}: {}",
        exact.detail, within.code, within.detail
    );
    exact
}

/// Runs a fillet's exact builders, and with the numerical continuation hands
/// a refusal of theirs to `fitted`. `None` means the fitted body was built.
///
/// The exact builders are an optional proof of the same fillet: a body they
/// finish is the exact result, charged as it always was. A refusal of theirs
/// is no verdict on the fillet and returns what it charged, so the
/// rolling-ball construction keeps the whole allowance it found. The one
/// exception is a fillet that construction cannot build
/// (`numerical_fillet::fitted_verdict`), whose verdict stands at once. With
/// `capped`, the attempt runs under the cap of its tier, which the builders
/// set once they have resolved their selection (`predictor.rs`): reaching it
/// is a refusal of the attempt like any other. Without it, the attempt runs
/// to its own end, so its answer and its refusal stay those of the exact
/// builders alone.
fn exact_or_fitted<T>(
    numerical: Option<&mut numerical_fillet::Context>,
    capped: bool,
    step: &Step,
    model: &mut Model,
    dec: &mut Decider,
    mut exact: impl FnMut(&mut Model, &mut Decider) -> Result<T, Refusal>,
    fitted: impl FnOnce(
        &mut numerical_fillet::Context,
        &Model,
        Refusal,
        &mut Decider,
    ) -> Result<(), Refusal>,
) -> Result<Option<T>, Refusal> {
    let Some(context) = numerical else {
        return exact(model, dec).map(Some);
    };
    let work = catallax_numbers::current_operation_work;
    // Everything counted for the request so far: refunded work only grows,
    // so this never falls.
    let counted = || {
        let work = work();
        work.used + work.refunded + work.uncharged
    };
    let (used, refunded, before) = (work().used, work().refunded, counted());
    let attempt = if capped {
        catallax_numbers::capped_attempt(|| exact(model, dec))
    } else {
        catallax_numbers::refund_on_refusal(|| exact(model, dec))
    };
    match attempt {
        Ok(result) => {
            crate::predictor::record(
                &step.id,
                crate::predictor::Path::Exact,
                work().used - used,
                counted() - before,
            );
            Ok(Some(result))
        }
        Err(refusal) => {
            let attempt = work().refunded - refunded;
            // Where the fitted construction cannot build the fillet, its
            // verdict stands without the allowance being spent on it again.
            let built = match numerical_fillet::fitted_verdict(&step.op, &refusal) {
                None => fitted(context, model, refusal, dec),
                Some(verdict) => Err(verdict),
            };
            crate::predictor::record(
                &step.id,
                if built.is_ok() {
                    crate::predictor::Path::Fitted
                } else {
                    crate::predictor::Path::Refused
                },
                attempt,
                counted() - before,
            );
            built.map(|()| None)
        }
    }
}

fn outward(op: &Operation, refusal: Refusal) -> Refusal {
    let limit_feature = matches!(
        op,
        Operation::Fillet { .. }
            | Operation::FilletVariable { .. }
            | Operation::FilletG2 { .. }
            | Operation::Shell { .. }
            | Operation::Thicken { .. }
    );
    let contact_refusal = refusal.code.starts_with("fillet.")
        || refusal.code.starts_with("shapes.rolling-")
        || refusal.code.starts_with("distance.")
        || refusal.code.starts_with("offset.");
    if limit_feature && contact_refusal && refusal.undecided().is_none() {
        crate::refusal_limit::unknown(refusal)
    } else {
        refusal
    }
}

#[allow(clippy::too_many_arguments)]
fn build(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    modes: &mut Modes<'_, '_>,
    step: &Step,
    inputs: &Inputs<'_>,
    changes: &mut Changes,
    model: &mut Model,
    dec: &mut Decider,
) -> Result<Value, Refusal> {
    match &step.op {
        Operation::Sketch { plane, loops } => {
            return Profile::new(plane, loops, dec).map(Value::Profile);
        }
        Operation::Path { start, segments } => {
            return if modes.numerical_sweep.is_some()
                && crate::general_sweep::path_needs_numerical(recipe, &step.id)
            {
                Ok(Value::Nothing)
            } else {
                crate::sweep::Path::new(start, segments).map(Value::Path)
            };
        }
        Operation::OffsetPath {
            path,
            direction,
            distance,
            tolerance,
        } => {
            let source = inputs.paths.get(path).ok_or_else(|| {
                Refusal::new(
                    "offset.input",
                    "the path to offset is one only the numerical sweep evaluator builds",
                )
            })?;
            let direction = direction.0.each_ref().map(|c| c.value().clone());
            let tolerance = tolerance
                .as_ref()
                .map_or_else(crate::offset_path::default_tolerance, |t| t.value().clone());
            let offset = crate::offset_path::offset_path(
                source,
                &direction,
                distance.value(),
                &tolerance,
                dec,
            )?;
            return crate::sweep::Path::new(&offset.start, &offset.segments).map(Value::Path);
        }
        // Reference data, RECIPE.md section 4.19.1: no body, and no body
        // operation may read it, so the B-rep has nothing to build.
        Operation::ScanImport { .. } => return Ok(Value::Nothing),
        _ => {}
    }
    let Inputs {
        profiles,
        paths,
        bodies,
        meshes,
        records,
        angles,
    } = inputs;
    let Modes {
        certification,
        numerical_sweep,
        numerical,
    } = modes;
    if let Some(context) = numerical.as_deref_mut() {
        // An imported part that is not exact, what is built on one, and
        // steps on any body with tolerant entities.
        if context.tolerant_step(recipe, step, bodies, model, angles, dec)? {
            return Ok(Value::Numerical);
        }
        // A subtraction or a union of an exact tool with one: a
        // cut, a boss, and a pattern of a cut, which is a patterned tool
        // subtracted once (RECIPE.md section 4.13).
        if let Operation::Boolean { kind, target, tool } = &step.op
            && matches!(kind, BooleanKind::Subtract | BooleanKind::Union)
            && !context.has(tool)
            && context.continues_fillet(target, recipe)
        {
            let tool = &bodies[tool];
            let lumps = model.body(tool.body).lumps.len();
            if lumps == 1 || (*kind == BooleanKind::Subtract && lumps > 1) {
                require_material(model, &[tool.body])?;
                catallax_numbers::record_operation_path("boolean.tolerant");
                context.boolean(model, target, tool.body, *kind, &step.id, recipe, dec)?;
                return Ok(Value::Numerical);
            }
        }
        // A fillet and a chamfer of its edges.
        if let Operation::Fillet {
            body,
            edges,
            radius,
            overflow,
            corner,
            ..
        } = &step.op
            && context.continues_fillet(body, recipe)
        {
            if !numerical_fillet::rolls(overflow.as_ref(), *corner) {
                return Err(numerical_fillet::closure_refusal());
            }
            let edit = crate::boolean_tolerant::blend::Edit::Fillet(radius.value());
            let curvature = *corner == Some(catallax_recipe::FilletCorner::Curvature);
            context.blend(body, edges, &edit, curvature, &step.id, recipe, dec)?;
            return Ok(Value::Numerical);
        }
        if let Operation::Chamfer {
            body,
            edges,
            distance,
            other_distance,
        } = &step.op
            && context.continues_fillet(body, recipe)
        {
            let edit = crate::boolean_tolerant::blend::Edit::Chamfer {
                distances: [
                    distance.value(),
                    other_distance.as_ref().unwrap_or(distance).value(),
                ],
                ordered: other_distance.is_some(),
            };
            context.blend(body, edges, &edit, false, &step.id, recipe, dec)?;
            return Ok(Value::Numerical);
        }
        // And so do a bend and a twist: the body's own definition is refitted.
        if let Operation::Twist { body, .. } | Operation::Bend { body, .. } = &step.op
            && context.has(body)
        {
            let warp = crate::deform::Warp::of(&step.op)?.expect("a bend or twist step");
            let bounds = crate::deform::WarpBounds::of(&step.op)?.expect("a bend or twist step");
            context.deform_numerical(body, &warp, &bounds, &step.id, recipe, dec)?;
            return Ok(Value::Numerical);
        }
        // Any other body within a tolerance goes on as a solid with one.
        if context.general_step(step, bodies, model, angles, recipe, dec)? {
            return Ok(Value::Numerical);
        }
        context.exact_inputs(step)?;
    }
    if let Some((body, radius)) = crate::stock::build(model, &step.op, &step.id, dec)? {
        return Ok(Value::Body(BodyValue { body, radius }));
    }
    Ok(Value::Body(match &step.op {
        Operation::Sketch { .. } => return Ok(Value::Nothing),
        Operation::Form { cage } => {
            let context = numerical.as_deref_mut().ok_or_else(|| {
                Refusal::new(
                    "form.requires-numerical-evaluation",
                    "a form builds within a tolerance; build through the numerical outcome",
                )
            })?;
            context.form(cage, &step.id, recipe, dec)?;
            return Ok(Value::Numerical);
        }
        Operation::ImportStep {
            source_solid,
            file,
            pose,
            decisions,
        }
        | Operation::ImportIges {
            source_solid,
            file,
            pose,
            decisions,
            ..
        } => {
            let format = if matches!(step.op, Operation::ImportIges { .. }) {
                catallax_import::SourceFormat::Iges
            } else {
                catallax_import::SourceFormat::Step
            };
            let repair = match &step.op {
                Operation::ImportIges {
                    repair: Some(policy),
                    ..
                } if policy.repairs() => Some(policy),
                _ => None,
            };
            let mut imported = match repair {
                // RECIPE.md section 4.18.2: an explicit IGES repair policy
                // replaces the gap decisions; the two are never combined.
                Some(_) if !decisions.is_empty() => {
                    return Err(Refusal::new(
                        "import.iges-repair-decisions",
                        "an IGES repair policy and import decisions cannot both be given",
                    ));
                }
                Some(policy) => catallax_import::apply_iges_repair(
                    model,
                    files[&file.sha256],
                    &file.name,
                    policy,
                    Some(&step.id),
                ),
                None => {
                    let decisions = crate::import_edit::import_decisions(&file.sha256, decisions)?;
                    // A file the caller has opened is not proved again.
                    let opened = numerical
                        .as_deref()
                        .and_then(|context| context.opened.get(&file.sha256));
                    let _known = opened.map(|opened| opened.known());
                    let (source, options) = (files[&file.sha256], Default::default());
                    let whole = |model: &mut Model| {
                        catallax_import::apply_source(
                            model,
                            format,
                            source,
                            &file.name,
                            &options,
                            &decisions,
                            Some(&step.id),
                        )
                    };
                    match source_solid {
                        // Decisions are numbered over the whole file.
                        Some(solid) if decisions.is_empty() => {
                            // One solid of a file is not refused for another
                            // that has no exact form.
                            let mixed = opened.is_some_and(|opened| {
                                (0..opened.bodies().len()).any(|i| {
                                    !matches!(
                                        opened.body(i),
                                        Some(catallax_import::tolerant::opened::BodyView::Certified { .. })
                                    )
                                })
                            });
                            let read = if mixed {
                                None
                            } else {
                                Some(catallax_numbers::refund_on_refusal(|| whole(model)))
                            };
                            match read {
                                Some(Ok(imported)) => Ok(imported),
                                read => catallax_import::apply_solid(
                                    model,
                                    format,
                                    source,
                                    solid,
                                    &file.name,
                                    &options,
                                    &decisions,
                                    Some(&step.id),
                                )
                                // A proposal is known by its number in the file.
                                .map_err(|alone| read.and_then(Result::err).unwrap_or(alone)),
                            }
                        }
                        _ => whole(model),
                    }
                }
            }
            .map_err(import_refusal)?;
            if let Some(entity) = source_solid {
                imported.bodies.retain(|(key, _)| key == entity);
                imported.left_open.retain(|key| key == entity);
                if imported.bodies.is_empty() && imported.left_open.is_empty() {
                    return Err(Refusal::new(
                        "import.source-solid",
                        format!("{entity} is not a source solid in {}", file.sha256),
                    ));
                }
            }
            if !imported.left_open.is_empty() {
                return Err(Refusal::new(
                    "import.left-open",
                    format!(
                        "{} not imported until the gap is resolved. The original file was never changed",
                        imported.left_open.join(", ")
                    ),
                ));
            }
            let raw = crate::import_edit::collect_solids(model, &imported.bodies, dec)?;
            let body = if pose == &catallax_recipe::Pose::identity() {
                raw
            } else {
                let placement = crate::profile::placement(pose, dec)?;
                catallax_topology::transformed_body(
                    model,
                    raw,
                    &Isometry::from(&placement),
                    Clone::clone,
                )
            };
            let bounds = catallax_measure::bounding_box(model, body, &Default::default(), dec)?
                .value
                .ok_or_else(|| {
                    Refusal::new("import.not-solid", "the imported body has no bounds")
                })?;
            let radius = (0..3).fold(Rational::zero(), |sum, i| {
                sum + bounds.min[i].abs().max(bounds.max[i].abs())
            });
            let mut first_lump = 0;
            let membership = imported
                .bodies
                .iter()
                .map(|(entity, raw)| {
                    let count = model.body(*raw).lumps.len();
                    let lumps = model.body(body).lumps[first_lump..first_lump + count].to_vec();
                    first_lump += count;
                    crate::import_edit::ImportedSolid {
                        entity: entity.clone(),
                        lumps,
                    }
                })
                .collect();
            return Ok(Value::Import(
                BodyValue { body, radius },
                imported.record,
                membership,
            ));
        }
        Operation::ImportMesh { file, pose, scale } => {
            let mesh =
                catallax_import::mesh::ClosedMesh::read(files[&file.sha256], scale.value(), dec)?;
            let placement = crate::profile::placement(pose, dec)?;
            let placement = Isometry::from(&placement);
            let (body, radius, names) =
                crate::mesh_import::build(model, &mesh, &placement, &step.id, dec)?;
            return Ok(Value::Mesh(
                BodyValue { body, radius },
                crate::mesh_ops::MeshValue::imported(mesh, placement, names),
            ));
        }
        Operation::MeshBoolean { kind, target, tool } => {
            let (body, radius, mesh) =
                crate::mesh_ops::boolean(model, kind, &meshes[target], &meshes[tool], dec)?;
            return Ok(Value::Mesh(BodyValue { body, radius }, mesh));
        }
        Operation::MeshDecimate { body, triangles } => {
            let (body, radius, mesh) =
                crate::mesh_ops::decimate(model, &meshes[body], *triangles, dec)?;
            return Ok(Value::Mesh(BodyValue { body, radius }, mesh));
        }
        Operation::Extrude {
            profile,
            distance,
            direction,
        } => {
            let profile = &profiles[profile];
            let direction = direction.as_ref().map(vector);
            let body = crate::extrude::extrude_with_decider(
                model,
                profile,
                &step.id,
                distance.value(),
                direction.as_ref(),
                dec,
            )?;
            BodyValue {
                body,
                radius: profile_radius(profile) + distance.value().abs(),
            }
        }
        Operation::ExtrudeTapered {
            profile,
            distance,
            angle,
        } => {
            let built = crate::tapered_extrude::with_radius(
                model,
                &profiles[profile],
                &step.id,
                distance.value(),
                &angles.angle(angle.value(), dec)?,
                dec,
            );
            let (body, radius) = match (built, numerical_sweep.as_deref_mut()) {
                // An ellipse or a Bezier curve has no exact tapered wall; the
                // numerical evaluator fits one under its stated tolerance.
                (Err(_), Some(context))
                    if crate::tapered_fit::applies(&profiles[profile])
                        && !angle.value().is_zero() =>
                {
                    context.tapered(
                        model,
                        &profiles[profile],
                        &step.id,
                        distance.value(),
                        &angles.angle(angle.value(), dec)?,
                        dec,
                    )?
                }
                (built, _) => built?,
            };
            BodyValue { body, radius }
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
            crate::check_face_profile(&profile.pose, dec)?;
            let support = &bodies[body];
            let planes = model
                .faces_of_body(support.body)
                .into_iter()
                .filter(|id| {
                    model
                        .face_origins(*id)
                        .iter()
                        .any(|origin| face.matches(origin))
                })
                .map(|id| {
                    let native = model.face(id);
                    let catallax_shapes::Surface::Plane(plane) =
                        model.geom().surface(native.surface)
                    else {
                        return Err(Refusal::new(
                            "extrude.nonplanar-face",
                            "the sketch support is not planar",
                        ));
                    };
                    Ok(plane.clone())
                })
                .collect::<Result<Vec<_>, Refusal>>()?;
            let map = crate::face_placement(
                &planes,
                &vector(normal_direction),
                &vector(x_direction),
                offset.value(),
                placement,
                dec,
            )?;
            let map = Isometry::from(&map);
            let local = crate::extrude::extrude_with_decider(
                model,
                profile,
                &step.id,
                distance.value(),
                None,
                dec,
            )?;
            let body = catallax_topology::transformed_body(model, local, &map, Clone::clone);
            BodyValue {
                body,
                radius: support.radius.clone()
                    + profile_radius(profile)
                    + offset.value().abs()
                    + distance.value().abs()
                    + placement
                        .translation
                        .0
                        .iter()
                        .fold(Rational::zero(), |sum, n| sum + n.value().abs()),
            }
        }
        Operation::Fill {
            boundary,
            body,
            face,
        } => {
            let (body, radius) = match (boundary, body, face) {
                (Some(path), None, None) => {
                    let Some(Operation::Path { start, segments }) =
                        recipe.steps.iter().find(|s| &s.id == path).map(|s| &s.op)
                    else {
                        unreachable!("the structural check found the boundary path");
                    };
                    crate::fill::boundary(model, start, segments, &step.id, dec)?
                }
                (None, Some(target), Some(face)) => {
                    let target = &bodies[target];
                    let (body, reach) =
                        crate::fill::face_of(model, target.body, face, &step.id, dec)?;
                    (body, reach.max(target.radius.clone()))
                }
                _ => unreachable!("the structural check takes one form of fill"),
            };
            BodyValue { body, radius }
        }
        Operation::Loft {
            sections,
            shape,
            rails,
        } => {
            let (body, radius) = if rails.is_empty() {
                match crate::loft::build(model, recipe, sections, *shape, &step.id, profiles, dec) {
                    // Without an exact certificate, the numerical entry fits
                    // the plain loft under its stated tolerance instead
                    // (RECIPE.md section 4.12.1).
                    Err(refusal) if refusal.code == "loft.admissibility-unproven" => {
                        match numerical_sweep.as_deref_mut() {
                            Some(context) => {
                                context.guided_loft(model, recipe, step, profiles, dec)?
                            }
                            None => return Err(refusal),
                        }
                    }
                    built => built?,
                }
            } else {
                let context = numerical_sweep.as_deref_mut().ok_or_else(|| {
                    Refusal::new(
                        "loft.requires-numerical-evaluation",
                        "lofts guided by rails require numerical admission under a stated tolerance",
                    )
                })?;
                context.guided_loft(model, recipe, step, profiles, dec)?
            };
            BodyValue { body, radius }
        }
        Operation::Wrap {
            profile,
            body,
            face,
            mode,
            height,
        } => {
            let source = &bodies[body];
            require_material(model, &[source.body])?;
            let target = crate::wrap::target(model, source.body, face)?;
            let height = height.as_ref().map(|h| h.value().clone());
            let surface = model.geom().surface(model.face(target).surface).clone();
            let built = match surface {
                catallax_shapes::Surface::Plane(_) => crate::wrap::planar(
                    model,
                    &profiles[profile],
                    source.body,
                    target,
                    *mode,
                    height.as_ref(),
                    &step.id,
                    dec,
                )?,
                catallax_shapes::Surface::Cylinder(_) => {
                    let context = numerical_sweep.as_deref_mut().ok_or_else(|| {
                        Refusal::new(
                            "wrap.requires-numerical-evaluation",
                            "a wrap onto a cylinder turns arc length into an angle in radians, so it builds only under a stated tolerance",
                        )
                    })?;
                    context.wrap(
                        model,
                        &profiles[profile],
                        source.body,
                        target,
                        *mode,
                        height.as_ref(),
                        &step.id,
                        dec,
                    )?
                }
                _ => {
                    return Err(Refusal::new(
                        "wrap.face",
                        "a wrap needs a plane or cylinder face",
                    ));
                }
            };
            BodyValue {
                body: built,
                radius: &source.radius + &height.unwrap_or_else(Rational::zero),
            }
        }
        Operation::Sweep {
            profile,
            path,
            orientation,
            guide,
            twist,
        } => {
            let helical = recipe
                .steps
                .iter()
                .find(|s| &s.id == path)
                .is_some_and(|s| {
                    matches!(&s.op,Operation::Path {segments,..}
                    if segments.iter().any(|s|matches!(s,catallax_recipe::PathSegment::Helix {..})))
                });
            if helical || guide.is_some() || twist.as_ref().is_some_and(|n| !n.value().is_zero()) {
                let context = numerical_sweep.as_deref_mut().ok_or_else(|| {
                    Refusal::new(
                        "sweep.requires-numerical-evaluation",
                        "helical sweeps require numerical admission under a stated tolerance",
                    )
                })?;
                let (body, radius) = context.sweep(model, recipe, step, dec)?;
                BodyValue { body, radius }
            } else {
                let profile = &profiles[profile];
                let path = &paths[path];
                let body = path.build(model, profile, &step.id, *orientation, dec)?;
                BodyValue {
                    body,
                    radius: profile_radius(profile) + path.extent(),
                }
            }
        }
        Operation::Revolve {
            profile,
            axis,
            angle,
        } => {
            let profile = &profiles[profile];
            let angle = angles.angle(angle.value(), dec)?;
            let body = crate::revolve::revolve_angle(model, profile, &step.id, axis, &angle, dec)?;
            let origin = RPoint3::new(
                axis.point.0[0].value().clone(),
                axis.point.0[1].value().clone(),
                axis.point.0[2].value().clone(),
            );
            BodyValue {
                body,
                radius: profile_radius(profile) + Rational::from_i64(2) * norm_upper(&origin),
            }
        }
        Operation::ExtrudeThrough {
            target,
            profile,
            direction,
            side,
        } => {
            let target = &bodies[target];
            let body = through(
                model,
                &profiles[profile],
                &step.id,
                target,
                direction.as_ref(),
                *side,
                dec,
            )?;
            BodyValue {
                body,
                radius: target.radius.clone(),
            }
        }
        Operation::ExtrudeFrom {
            target,
            profile,
            direction,
            start,
            distance,
        } => {
            profiles[profile].require_circular("extrude-from.ellipse-profile")?;
            let stock = &bodies[target];
            let (body, radius) = crate::end_condition::face::start(
                model,
                recipe,
                (target, stock.body, &stock.radius),
                (profile, &profiles[profile]),
                direction.as_ref(),
                start,
                distance.value(),
                &step.id,
                dec,
            )?;
            BodyValue { body, radius }
        }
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
            use crate::end_condition::{Capped, curved::AuthoredCap, face, toroidal::AnnularCap};
            let limit = match &step.op {
                Operation::ExtrudeTo { limit, .. } => Some(limit),
                _ => None,
            };
            let profile_value = &profiles[profile];
            let stock = &bodies[target];
            profile_value.require_circular(if limit.is_some() {
                "extrude-to.ellipse-profile"
            } else {
                "extrude-next.ellipse-profile"
            })?;
            let result = (|| -> Result<BodyValue, Refusal> {
                match recipe
                    .step(target)
                    .map(|s| &s.op)
                    .filter(|_| !profile_value.is_empty())
                {
                    Some(Operation::Torus { .. }) => {
                        let cap = AnnularCap::compile(
                            recipe,
                            target,
                            profile,
                            direction.as_ref(),
                            limit,
                            dec,
                        )?;
                        Ok(BodyValue {
                            body: cap.build(model, stock.body, profile_value, &step.id, dec)?,
                            radius: cap.radius().clone(),
                        })
                    }
                    Some(
                        Operation::Sphere { .. }
                        | Operation::Cylinder { .. }
                        | Operation::Cone { .. },
                    ) => {
                        let cap = AuthoredCap::compile(
                            recipe,
                            target,
                            profile,
                            direction.as_ref(),
                            limit,
                            dec,
                        )?;
                        Ok(BodyValue {
                            body: cap.build(model, &step.id, dec)?,
                            radius: cap.radius().clone(),
                        })
                    }
                    _ => {
                        let cap = Capped::compile(
                            recipe,
                            target,
                            profile,
                            direction.as_ref(),
                            limit,
                            dec,
                        )?;
                        Ok(BodyValue {
                            body: cap.build(model, &step.id, dec)?,
                            radius: cap.radius,
                        })
                    }
                }
            })();
            match result {
                Err(error)
                    if recipe.format == catallax_recipe::FORMAT_V6 && face::may_retry(&error) =>
                {
                    let selected = limit
                        .map(|reference| face::select(model, stock.body, reference, dec))
                        .transpose()?;
                    let (body, radius) = face::limit(
                        model,
                        recipe,
                        (target, stock.body, &stock.radius),
                        (profile, profile_value),
                        direction.as_ref(),
                        selected,
                        &step.id,
                        dec,
                    )?;
                    BodyValue { body, radius }
                }
                result => result?,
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
            crate::hole::validate(diameter.value(), depth, tip, head.as_ref())?;
            let target = &bodies[target];
            let mut body = target.body;
            let tools = at
                .iter()
                .map(|placement| {
                    crate::hole::HoleTool::new(
                        placement,
                        diameter.value(),
                        depth,
                        tip,
                        head.as_ref(),
                        &target.radius,
                        angles,
                        dec,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            if model.body(body).kind != BodyKind::Empty {
                let mut disjoint = true;
                for i in 0..tools.len() {
                    for other in &tools[..i] {
                        if !tools[i].disjoint(other, dec)? {
                            disjoint = false;
                            break;
                        }
                    }
                    if !disjoint {
                        break;
                    }
                }
                if disjoint && !tools.is_empty() {
                    let mut lumps = Vec::new();
                    for (tool, placement) in tools.iter().zip(at) {
                        let tool = tool.build(model, &step.id, &placement.id);
                        lumps.extend_from_slice(&model.body(tool).lumps);
                    }
                    let tool = model.add_body(catallax_topology::Body {
                        kind: BodyKind::Solid,
                        lumps,
                        wires: Vec::new(),
                        marks: Default::default(),
                    });
                    body = boolean(model, body, tool, BoolOp::Subtract, dec)
                        .map_err(|e| e.refusal)?
                        .body;
                } else {
                    for (tool, placement) in tools.iter().zip(at) {
                        let tool = tool.build(model, &step.id, &placement.id);
                        body = boolean(model, body, tool, BoolOp::Subtract, dec)
                            .map_err(|e| e.refusal)?
                            .body;
                    }
                }
            }
            BodyValue {
                body,
                radius: target.radius.clone(),
            }
        }
        Operation::Boolean { kind, target, tool } => {
            let a = &bodies[target];
            let b = &bodies[tool];
            require_material(model, &[a.body, b.body])?;
            if let Some(context) = certification.as_deref_mut()
                && (context.has_certificate(target) || context.has_certificate(tool))
            {
                let (body, radius) = context.boolean(
                    model,
                    &step.id,
                    kind,
                    [(target, a.body), (tool, b.body)],
                    dec,
                )?;
                return Ok(Value::Body(BodyValue { body, radius }));
            }
            let (op, radius) = match kind {
                BooleanKind::Union => (BoolOp::Unite, a.radius.clone().max(b.radius.clone())),
                BooleanKind::Subtract => (BoolOp::Subtract, a.radius.clone()),
                BooleanKind::Intersect => {
                    (BoolOp::Intersect, a.radius.clone().min(b.radius.clone()))
                }
            };
            // Recipes allow repeated operands. Apply exact set identities
            // before the two-distinct-operands intersection graph.
            let body = if a.body == b.body {
                if *kind == BooleanKind::Subtract {
                    // An empty result has no fitted face.
                    model.add_body(catallax_topology::Body {
                        kind: BodyKind::Empty,
                        lumps: Vec::new(),
                        wires: Vec::new(),
                        marks: catallax_topology::without_fit_mark(&model.body(a.body).marks),
                    })
                } else {
                    a.body
                }
            } else {
                // Constructing the part merges a sub-tolerance gap between
                // the operands once, here, rather than leaving a sliver.
                catallax_boolean::boolean_merging_gaps(model, a.body, b.body, op, dec)
                    .map_err(|e| e.refusal)?
                    .body
            };
            BodyValue { body, radius }
        }
        Operation::Imprint {
            target,
            tool,
            path,
            direction,
            faces,
        } => {
            let a = &bodies[target];
            require_material(model, &[a.body])?;
            let answer = match (tool, path) {
                (Some(tool), None) => {
                    let b = &bodies[tool];
                    require_material(model, &[b.body])?;
                    catallax_boolean::imprint_body(model, a.body, b.body, dec)
                }
                (None, Some(path)) => {
                    let path = &paths[path];
                    match direction {
                        // RECIPE.md section 4.23: the curves lie on the target.
                        None => {
                            let wire = crate::surface_tools::path_wire(model, path, dec)?;
                            catallax_boolean::imprint_body(model, a.body, wire, dec)
                        }
                        // The curves projected along the direction: where
                        // the sheet they sweep meets the chosen faces.
                        Some(direction) => {
                            let sheet = crate::surface_tools::swept_sheet(
                                model,
                                path,
                                &vector(direction),
                                &a.radius,
                                &[],
                                dec,
                            )?;
                            let sheet = match sheet {
                                Some(sheet) => sheet,
                                None => catallax_topology::empty(model),
                            };
                            if faces.is_empty() {
                                catallax_boolean::imprint_body(model, a.body, sheet, dec)
                            } else {
                                let chosen =
                                    crate::surface_tools::chosen_faces(model, a.body, faces, dec)?;
                                if model.body(sheet).kind == BodyKind::Empty {
                                    catallax_boolean::imprint_body(model, a.body, sheet, dec)
                                } else {
                                    catallax_boolean::imprint_faces(
                                        model, a.body, &chosen, sheet, dec,
                                    )
                                }
                            }
                        }
                    }
                }
                _ => unreachable!("the recipe check gives an imprint exactly one tool"),
            };
            BodyValue {
                body: answer.map_err(|e| e.refusal)?.body,
                radius: a.radius.clone(),
            }
        }
        Operation::Split {
            target,
            plane,
            path,
            direction,
            keep,
        } => {
            let a = &bodies[target];
            require_material(model, &[a.body])?;
            let cut = Origin {
                step: step.id.clone(),
                role: catallax_recipe::Role::Cut,
            };
            let body = match (plane, path, direction) {
                (Some(plane), None, None) => {
                    let plane = crate::profile::placement(plane, dec)?;
                    let (tool, _) =
                        catallax_boolean::half_space(model, &plane, &a.radius, vec![cut])?;
                    let op = match keep {
                        catallax_recipe::SplitSide::Above => BoolOp::Intersect,
                        catallax_recipe::SplitSide::Below => BoolOp::Subtract,
                    };
                    catallax_boolean::boolean_merging_gaps(model, a.body, tool, op, dec)
                        .map_err(|e| e.refusal)?
                        .body
                }
                (None, Some(path), Some(direction)) => crate::surface_tools::split_by_path(
                    model,
                    a.body,
                    &a.radius,
                    &paths[path],
                    &vector(direction),
                    *keep,
                    cut,
                    dec,
                )?,
                _ => unreachable!("the recipe check gives a split a plane or a path and direction"),
            };
            BodyValue {
                body,
                radius: a.radius.clone(),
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
            let definition = crate::draft::DraftDefinition::new(
                vector(pull).to_real(),
                crate::draft::neutral_plane(neutral),
                &angles.angle(angle.value(), dec)?,
                dec,
            )?;
            let target = &bodies[body];
            let (body, history, radius) = crate::draft_build::build(
                model,
                target.body,
                faces,
                &definition,
                keep_regions.as_deref(),
                &step.id,
                dec,
            )?;
            changes.consumed.extend(history);
            BodyValue { body, radius }
        }
        Operation::Fillet {
            body,
            edges,
            radius,
            overflow,
            corner,
            setback,
            fit,
        } => {
            let target = &bodies[body];
            let exact = |model: &mut Model, dec: &mut Decider| {
                let closure = corner.unwrap_or(catallax_recipe::FilletCorner::Cliff);
                if let Some(catallax_recipe::FilletOverflow::KeepNeighbours(limits)) = overflow {
                    crate::fillet_build::fillet_setback::build(
                        model,
                        target.body,
                        edges,
                        &radius.value().clone().into(),
                        limits,
                        closure,
                        &step.id,
                        dec,
                    )
                } else {
                    crate::fillet_build::build(
                        model,
                        target.body,
                        edges,
                        &radius.value().clone().into(),
                        recipe.format != catallax_recipe::FORMAT,
                        closure,
                        &step.id,
                        records.fillets(),
                        &mut changes.consumed,
                        dec,
                    )
                }
            };
            let rounding = numerical_fillet::Rounding::Ball {
                radius: radius.value(),
                corner: *corner,
                setback: setback.as_ref().map(|setback| setback.value()),
                fit: *fit,
            };
            let fitted = |context: &mut numerical_fillet::Context,
                          model: &Model,
                          refusal: Refusal,
                          dec: &mut Decider| {
                context.fillet(
                    model,
                    target,
                    edges,
                    rounding,
                    records.fillets(),
                    &step.id,
                    recipe,
                    refusal,
                    dec,
                )
            };
            let Some((body, definitions)) = exact_or_fitted(
                numerical.as_deref_mut(),
                true,
                step,
                model,
                dec,
                exact,
                fitted,
            )?
            else {
                return Ok(Value::Numerical);
            };
            changes.fillets.extend(definitions);
            BodyValue {
                body,
                radius: &target.radius + &(radius.value() * &Rational::from_i64(2)),
            }
        }
        Operation::FilletVariable { body, edges } => {
            let target = &bodies[body];
            let mut maximum = Rational::zero();
            for law in edges {
                for radius in numerical_fillet::end_radii(&law.radius)? {
                    maximum = maximum.max(radius.clone());
                }
            }
            let exact = |model: &mut Model, dec: &mut Decider| {
                crate::fillet_build::build_variable(
                    model,
                    target.body,
                    edges,
                    &step.id,
                    records.fillets(),
                    &mut changes.consumed,
                    dec,
                )
            };
            let fitted = |context: &mut numerical_fillet::Context,
                          model: &Model,
                          refusal: Refusal,
                          dec: &mut Decider| {
                let selection = catallax_recipe::EdgeSelection::Refs(
                    edges.iter().map(|law| law.edge.clone()).collect(),
                );
                context.fillet(
                    model,
                    target,
                    &selection,
                    numerical_fillet::Rounding::Variable {
                        laws: edges,
                        radius: &maximum,
                    },
                    records.fillets(),
                    &step.id,
                    recipe,
                    refusal,
                    dec,
                )
            };
            let Some((body, definitions)) = exact_or_fitted(
                numerical.as_deref_mut(),
                false,
                step,
                model,
                dec,
                exact,
                fitted,
            )?
            else {
                return Ok(Value::Numerical);
            };
            changes.fillets.extend(definitions);
            BodyValue {
                body,
                radius: &target.radius + &(&maximum * &Rational::from_i64(2)),
            }
        }
        Operation::FilletG2 {
            body,
            edges,
            radius,
            fullness,
        } => {
            let target = &bodies[body];
            let fullness = fullness
                .as_ref()
                .map_or_else(Rational::one, |f| f.value().clone());
            let exact = |model: &mut Model, dec: &mut Decider| {
                crate::fillet_build::build_g2(
                    model,
                    target.body,
                    edges,
                    &radius.value().clone().into(),
                    &fullness.clone().into(),
                    &step.id,
                    dec,
                )
            };
            let fitted = |context: &mut numerical_fillet::Context,
                          model: &Model,
                          refusal: Refusal,
                          dec: &mut Decider| {
                context.fillet(
                    model,
                    target,
                    edges,
                    numerical_fillet::Rounding::Curvature {
                        radius: radius.value(),
                        fullness: &fullness,
                    },
                    &[],
                    &step.id,
                    recipe,
                    refusal,
                    dec,
                )
            };
            let Some(body) = exact_or_fitted(
                numerical.as_deref_mut(),
                false,
                step,
                model,
                dec,
                exact,
                fitted,
            )?
            else {
                return Ok(Value::Numerical);
            };
            BodyValue {
                body,
                radius: &target.radius + &(radius.value() * &Rational::from_i64(2)),
            }
        }
        Operation::Chamfer {
            body,
            edges,
            distance,
            other_distance,
        } => {
            let target = &bodies[body];
            let other = other_distance.as_ref().unwrap_or(distance);
            let distances = [
                distance.value().clone().into(),
                other.value().clone().into(),
            ];
            let (body, definitions) = crate::chamfer_build::build(
                model,
                target.body,
                edges,
                &distances,
                other_distance.is_some(),
                &step.id,
                dec,
            )?;
            changes.chamfers.extend(definitions);
            BodyValue {
                body,
                radius: &(&target.radius + distance.value()) + other.value(),
            }
        }
        Operation::Pattern { body, layout } => {
            // Validate even count-one and empty patterns before set identities.
            crate::pattern_placement(layout, 0, angles, dec)?;
            let source = &bodies[body];
            if layout.count() > 1 {
                require_material(model, &[source.body])?;
            }
            let mut body = source.body;
            let mut radius = source.radius.clone();
            let copied = if layout.count() > 1 {
                CopiedRecords::on(model, source.body, records)
            } else {
                CopiedRecords::default()
            };
            let source_bounds = if layout.count() > 1 {
                catallax_measure::bounding_box(model, source.body, &Default::default(), dec)?.value
            } else {
                None
            };
            let copies_apart = match &source_bounds {
                Some(seed) => crate::placement::copies_apart(layout, seed, angles, dec)?,
                None => false,
            };
            let mut placed_bounds = source_bounds.iter().cloned().collect::<Vec<_>>();
            for instance in 1..layout.count() {
                let map = crate::pattern_placement(layout, instance, angles, dec)?;
                let shift = [&map.translation.x, &map.translation.y, &map.translation.z]
                    .into_iter()
                    .try_fold(Rational::zero(), |sum, v| {
                        let b = dec.enclose_at(v, 128)?;
                        Ok::<_, Refusal>(sum + b.lo().abs().max(b.hi().abs()))
                    })?;
                radius = radius.max(&source.radius + &shift);
                let copy =
                    catallax_topology::transformed_body(model, source.body, &map, |origin| {
                        crate::copy_origin(&step.id, instance, origin)
                    });
                copied.place(records, &map, &step.id, instance, changes)?;
                if copies_apart {
                    body = unite_separated(model, body, copy);
                    continue;
                }
                let copy_bounds = source_bounds
                    .as_ref()
                    .map(|bounds| transformed_bounds(bounds, &map, dec))
                    .transpose()?;
                body = if copy_bounds
                    .as_ref()
                    .is_some_and(|copy| placed_bounds.iter().all(|prior| separated(prior, copy)))
                {
                    unite_separated(model, body, copy)
                } else {
                    boolean(model, body, copy, BoolOp::Unite, dec)
                        .map_err(|e| e.refusal)?
                        .body
                };
                if let Some(bounds) = copy_bounds {
                    placed_bounds.push(bounds);
                }
            }
            BodyValue { body, radius }
        }
        Operation::Mirror {
            body,
            plane,
            keep_original,
        } => {
            let map = crate::mirror_placement(plane)?;
            let source = &bodies[body];
            if *keep_original {
                require_material(model, &[source.body])?;
            }
            let copied = CopiedRecords::on(model, source.body, records);
            let source_bounds = if *keep_original {
                catallax_measure::bounding_box(model, source.body, &Default::default(), dec)?.value
            } else {
                None
            };
            let shift = [&map.translation.x, &map.translation.y, &map.translation.z]
                .into_iter()
                .try_fold(Rational::zero(), |sum, v| {
                    let b = dec.enclose_at(v, 128)?;
                    Ok::<_, Refusal>(sum + b.lo().abs().max(b.hi().abs()))
                })?;
            let copy = catallax_topology::transformed_body(model, source.body, &map, |origin| {
                crate::copy_origin(&step.id, 1, origin)
            });
            copied.place(records, &map, &step.id, 1, changes)?;
            let body = if *keep_original {
                let copy_bounds = source_bounds
                    .as_ref()
                    .map(|bounds| transformed_bounds(bounds, &map, dec))
                    .transpose()?;
                if source_bounds
                    .as_ref()
                    .zip(copy_bounds.as_ref())
                    .is_some_and(|(a, b)| separated(a, b))
                {
                    unite_separated(model, source.body, copy)
                } else {
                    boolean(model, source.body, copy, BoolOp::Unite, dec)
                        .map_err(|e| e.refusal)?
                        .body
                }
            } else {
                copy
            };
            BodyValue {
                body,
                radius: &source.radius + &shift,
            }
        }
        Operation::Lattice {
            region,
            cell,
            size,
            radius,
            ..
        } => {
            // The lattice is field-only. The B-rep carries the PRD section 7
            // stand-in: the region is the outer envelope, and the field kernel
            // adds bodies matching mass, centre of gravity and inertia.
            crate::lattice::validate(cell, size.value(), radius)?;
            let source = &bodies[region];
            changes.stand_ins.push(StandIn {
                step: step.id.clone(),
                region: region.clone(),
            });
            BodyValue {
                body: source.body,
                radius: source.radius.clone(),
            }
        }
        Operation::Gyroid {
            region,
            period,
            level,
            ..
        } => {
            // The gyroid is field-only too, carried by the same region envelope.
            crate::lattice::validate_gyroid(period.value(), level)?;
            let source = &bodies[region];
            changes.stand_ins.push(StandIn {
                step: step.id.clone(),
                region: region.clone(),
            });
            BodyValue {
                body: source.body,
                radius: source.radius.clone(),
            }
        }
        Operation::Offset { body, distance } if certification.is_some() => {
            let input = &bodies[body];
            let (body, radius) = certification
                .as_deref_mut()
                .expect("certified branch")
                .offset(
                    model,
                    profiles,
                    &step.id,
                    (body, input.body, &input.radius),
                    distance.value(),
                    dec,
                )?;
            BodyValue { body, radius }
        }
        Operation::Twist { body, .. } | Operation::Bend { body, .. } => {
            let warp = crate::deform::Warp::of(&step.op)?.expect("a bend or twist step");
            let context = numerical.as_deref_mut().ok_or_else(|| {
                Refusal::new(
                    "deform.requires-numerical-evaluation",
                    "bend and twist build only as numerical geometry; build through the numerical outcome",
                )
            })?;
            let bounds = crate::deform::WarpBounds::of(&step.op)?.expect("a bend or twist step");
            context.deform(model, &bodies[body], &warp, &bounds, &step.id, recipe, dec)?;
            return Ok(Value::Numerical);
        }
        Operation::Offset { body, distance } => {
            let input = &bodies[body];
            let exact = |model: &mut Model, dec: &mut Decider| {
                crate::distance_build::offset(
                    model,
                    input.body,
                    &distance.value().clone().into(),
                    &step.id,
                    dec,
                )
            };
            // An inward offset of a convex spline prism has fitted walls.
            let fitted = |context: &mut numerical_fillet::Context,
                          model: &Model,
                          refusal: Refusal,
                          dec: &mut Decider| {
                if distance.value().sign() != catallax_numbers::Sign::Negative {
                    return Err(refusal);
                }
                context.spline_prism(
                    model,
                    input,
                    crate::distance_build::spline_prism::Request::Inset,
                    &distance.value().abs(),
                    &step.id,
                    recipe,
                    refusal,
                    dec,
                )
            };
            let Some(result) = exact_or_fitted(
                numerical.as_deref_mut(),
                false,
                step,
                model,
                dec,
                exact,
                fitted,
            )?
            else {
                return Ok(Value::Numerical);
            };
            BodyValue {
                body: crate::distance_build::inherit_marks(model, input.body, result),
                radius: &input.radius + &distance.value().abs(),
            }
        }
        Operation::Shell {
            body,
            open,
            thickness,
        } => {
            let input = &bodies[body];
            let exact = |model: &mut Model, dec: &mut Decider| {
                crate::distance_build::shell(
                    model,
                    input.body,
                    open,
                    &thickness.value().clone().into(),
                    &step.id,
                    dec,
                )
            };
            // A shell of a convex spline prism that keeps its sides, or of a
            // solid of revolution with spline meridians, has fitted walls.
            let fitted = |context: &mut numerical_fillet::Context,
                          model: &Model,
                          refusal: Refusal,
                          dec: &mut Decider| {
                let revolved = model.faces_of_body(input.body).into_iter().any(|face| {
                    matches!(
                        model.geom().surface(model.face(face).surface),
                        catallax_shapes::Surface::BSpline(
                            catallax_shapes::SplineSupport::SplineRevolution(_)
                        )
                    )
                });
                if revolved {
                    return context.revolution_shell(
                        model,
                        input,
                        open,
                        thickness.value(),
                        &step.id,
                        recipe,
                        refusal,
                        dec,
                    );
                }
                context.spline_prism(
                    model,
                    input,
                    crate::distance_build::spline_prism::Request::Shell {
                        open,
                        step: &step.id,
                    },
                    thickness.value(),
                    &step.id,
                    recipe,
                    refusal,
                    dec,
                )
            };
            let Some(result) = exact_or_fitted(
                numerical.as_deref_mut(),
                false,
                step,
                model,
                dec,
                exact,
                fitted,
            )?
            else {
                return Ok(Value::Numerical);
            };
            BodyValue {
                body: crate::distance_build::inherit_marks(model, input.body, result),
                radius: input.radius.clone(),
            }
        }
        Operation::Thicken {
            body,
            faces,
            thickness,
            side,
        } => {
            let input = &bodies[body];
            let result = crate::distance_build::thicken(
                model,
                input.body,
                faces,
                &thickness.value().clone().into(),
                *side,
                &step.id,
                recipe.format != catallax_recipe::FORMAT,
                dec,
            )?;
            BodyValue {
                body: crate::distance_build::inherit_marks(model, input.body, result),
                radius: &input.radius + &thickness.value().abs(),
            }
        }
        Operation::ShellGraded {
            body,
            open,
            thickness,
        } => {
            use crate::graded_wall::Thickness;
            let input = &bodies[body];
            let result = match Thickness::new(thickness)? {
                Thickness::Constant(thickness) => crate::distance_build::shell(
                    model,
                    input.body,
                    open,
                    &thickness.into(),
                    &step.id,
                    dec,
                )?,
                Thickness::Graded(grade) => crate::distance_build::graded_shell(
                    model, input.body, open, &grade, &step.id, dec,
                )?,
            };
            BodyValue {
                body: crate::distance_build::inherit_marks(model, input.body, result),
                radius: input.radius.clone(),
            }
        }
        Operation::ThickenGraded {
            body,
            faces,
            thickness,
            side,
        } => {
            use crate::graded_wall::Thickness;
            let input = &bodies[body];
            let (result, thickness) = match Thickness::new(thickness)? {
                Thickness::Constant(thickness) => (
                    crate::distance_build::thicken(
                        model,
                        input.body,
                        faces,
                        &thickness.clone().into(),
                        *side,
                        &step.id,
                        true,
                        dec,
                    )?,
                    thickness,
                ),
                Thickness::Graded(grade) => (
                    crate::distance_build::graded_thicken(
                        model, input.body, faces, &grade, *side, &step.id, dec,
                    )?,
                    grade.maximum().clone(),
                ),
            };
            BodyValue {
                body: crate::distance_build::inherit_marks(model, input.body, result),
                radius: &input.radius + &thickness,
            }
        }
        _ => {
            return Err(Refusal::new(
                "features.unsupported-operation",
                format!(
                    "B-rep recipe operation {} is not implemented",
                    step.op.name()
                ),
            ));
        }
    }))
}

/// The fillet and chamfer records on a source body, by index into the
/// published records. Pattern and mirror give every placed copy of the
/// body a placed copy of each, named for that copy.
#[derive(Default)]
struct CopiedRecords {
    fillets: Vec<usize>,
    chamfers: Vec<usize>,
}

impl CopiedRecords {
    fn on(model: &Model, body: BodyId, records: &Published<'_>) -> Self {
        Self {
            fillets: on_body(model, body, records.fillets()),
            chamfers: on_body(model, body, records.chamfers()),
        }
    }

    /// Appends the copies for `instance` of `step`: fillets, then chamfers.
    fn place(
        &self,
        records: &Published<'_>,
        map: &Isometry,
        step: &StepId,
        instance: u32,
        changes: &mut Changes,
    ) -> Result<(), Refusal> {
        place(
            records.fillets(),
            &self.fillets,
            map,
            step,
            instance,
            &mut changes.fillets,
        )?;
        place(
            records.chamfers(),
            &self.chamfers,
            map,
            step,
            instance,
            &mut changes.chamfers,
        )
    }
}

/// A feature definition that a placed copy carries.
trait Placed: Clone {
    fn origin(&self) -> &Origin;
    fn origin_mut(&mut self) -> &mut Origin;
    fn transform(&mut self, map: &Isometry) -> Result<(), Refusal>;
}

impl Placed for FilletDefinition {
    fn origin(&self) -> &Origin {
        &self.origin
    }
    fn origin_mut(&mut self) -> &mut Origin {
        &mut self.origin
    }
    fn transform(&mut self, map: &Isometry) -> Result<(), Refusal> {
        FilletDefinition::transform(self, map)
    }
}

impl Placed for ChamferDefinition {
    fn origin(&self) -> &Origin {
        &self.origin
    }
    fn origin_mut(&mut self) -> &mut Origin {
        &mut self.origin
    }
    fn transform(&mut self, map: &Isometry) -> Result<(), Refusal> {
        ChamferDefinition::transform(self, map)
    }
}

fn on_body<T: Placed>(model: &Model, body: BodyId, records: &[T]) -> Vec<usize> {
    if records.is_empty() {
        return Vec::new();
    }
    let faces = model.faces_of_body(body);
    records
        .iter()
        .enumerate()
        .filter_map(|(index, record)| {
            faces
                .iter()
                .any(|face| model.face_origins(*face).contains(record.origin()))
                .then_some(index)
        })
        .collect()
}

fn place<T: Placed>(
    records: &[T],
    indices: &[usize],
    map: &Isometry,
    step: &StepId,
    instance: u32,
    out: &mut Vec<T>,
) -> Result<(), Refusal> {
    for &index in indices {
        let mut copy = records[index].clone();
        copy.transform(map)?;
        *copy.origin_mut() = crate::copy_origin(step, instance, copy.origin());
        out.push(copy);
    }
    Ok(())
}

fn vector(v: &catallax_recipe::Vector3) -> RVector3 {
    RVector3::new(
        v.0[0].value().clone(),
        v.0[1].value().clone(),
        v.0[2].value().clone(),
    )
}

fn transformed_bounds(
    bounds: &BoundingBox,
    map: &Isometry,
    dec: &mut Decider,
) -> Result<BoundingBox, Refusal> {
    let local = std::array::from_fn::<_, 3, _>(|i| {
        Ball::from_rational(&bounds.min[i], 128).hull(&Ball::from_rational(&bounds.max[i], 128))
    });
    let mut enclose = |value: &Real| {
        if let Some(value) = value.rational_ref() {
            Ok(Ball::from_rational(value, 128))
        } else {
            dec.enclose_budgeted_at(value, 128)
        }
    };
    let translation = [&map.translation.x, &map.translation.y, &map.translation.z];
    let mut min = std::array::from_fn(|_| Rational::zero());
    let mut max = min.clone();
    for i in 0..3 {
        let mut coordinate = enclose(translation[i])?;
        for (j, local) in local.iter().enumerate() {
            coordinate = &coordinate + &(enclose(&map.matrix()[i][j])? * local.clone());
        }
        min[i] = coordinate.lo();
        max[i] = coordinate.hi();
    }
    Ok(BoundingBox { min, max })
}

fn separated(a: &BoundingBox, b: &BoundingBox) -> bool {
    (0..3).any(|i| a.max[i] < b.min[i] || b.max[i] < a.min[i])
}

fn require_material(model: &Model, bodies: &[BodyId]) -> Result<(), Refusal> {
    if bodies
        .iter()
        .any(|body| model.body(*body).kind == BodyKind::Surface)
    {
        return Err(Refusal::new(
            "boolean.not-solid",
            "a surface body has no solid material",
        ));
    }
    Ok(())
}

// Strictly separated enclosing boxes prove that regularised union is just the
// disjoint collection of the existing immutable lumps. No support intersection
// or replacement geometry is needed, and contact never takes this path.
fn unite_separated(model: &mut Model, a: BodyId, b: BodyId) -> BodyId {
    let mut result = model.body(a).clone();
    result.lumps.extend_from_slice(&model.body(b).lumps);
    result.marks.extend(&model.body(b).marks);
    result.kind = if result.lumps.is_empty() {
        BodyKind::Empty
    } else {
        BodyKind::Solid
    };
    model.add_body(result)
}

fn through(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    target: &BodyValue,
    direction: Option<&catallax_recipe::Vector3>,
    side: Option<ThroughSide>,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let normal = crate::profile::rational_vector(
        &profile.pose,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let direction = direction.map(vector).unwrap_or_else(|| normal.clone());
    if direction.is_zero() {
        return Err(Refusal::new(
            "extrude.zero-direction",
            "extrusion direction must not be zero",
        ));
    }
    let dot = direction.dot(&normal);
    if dot.is_zero() {
        return Err(Refusal::new(
            "extrude.zero-thickness",
            "extrusion direction lies in the sketch plane",
        ));
    }
    if model.body(target.body).kind == BodyKind::Empty || profile.is_empty() {
        return Ok(target.body);
    }
    let origin = crate::profile::rational_point(&profile.pose, &RPoint3::origin());
    let normal_l1 = normal.x.abs() + normal.y.abs() + normal.z.abs();
    // For every target point p, |(p-o).n| <= (radius + |o|_1)|n|_1.
    // The strict extra unit leaves both construction caps outside the target.
    // Rescaling direction changes t inversely, not the resulting through-all set.
    let extent =
        ((&target.radius + &norm_upper(&origin)) * normal_l1) / dot.abs() + Rational::one();
    let (low, high, caps) = match side.unwrap_or(ThroughSide::Both) {
        ThroughSide::Both => (-&extent, extent.clone(), [None, None]),
        ThroughSide::Forward => (Rational::zero(), extent.clone(), [Some(Role::Start), None]),
        ThroughSide::Backward => (-&extent, Rational::zero(), [None, Some(Role::Start)]),
    };
    let mut shifted = profile.clone();
    shifted.pose.translation = shifted
        .pose
        .translation
        .plus(&direction.scaled(&low).to_real());
    let tool = crate::extrude::extrude_vector(
        model,
        &shifted,
        step,
        &direction.scaled(&(high - low)),
        caps,
        None,
        dec,
    )?;
    Ok(boolean(model, target.body, tool, BoolOp::Subtract, dec)
        .map_err(|e| e.refusal)?
        .body)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn effects(step: serde_json::Value) -> Effects {
        Effects::of(&serde_json::from_value::<Step>(step).unwrap().op)
    }

    // Pattern and mirror read and extend both records they copy. The
    // profiler orders exactly the steps that touch the feature registries.
    #[test]
    fn copies_declare_the_records_they_carry() {
        let pose = json!({"rotation":["1","0","0","0"],"translation":["0","0","0"]});
        let end = json!({"step":"b","role":"end"});
        let wall = json!({"step":"b","role":{"side":{"segment":"wall"}}});
        let edge = json!({"between":[end, wall]});
        let copied = Records::of(&[Record::Fillets, Record::Chamfers]);
        for step in [
            json!({"id":"p","op":"pattern","body":"b","layout":{"linear":{"vector":["3","0","0"],"count":2}}}),
            json!({"id":"m","op":"mirror","body":"b","plane":{"point":["0","0","0"],"normal":["1","0","0"]},"keep_original":true}),
        ] {
            let declared = effects(step);
            assert_eq!(declared.reads, copied);
            assert_eq!(declared.writes, copied);
        }
        for (step, registries) in [
            (
                json!({"id":"r","op":"fillet","body":"b","radius":"2","edges":[edge]}),
                true,
            ),
            (
                json!({"id":"r","op":"fillet_variable","body":"b","edges":[{"edge":edge,"from":{"faces":[end,wall]},"radius":{"kind":"linear","start":"1","end":"2"}}]}),
                true,
            ),
            (
                json!({"id":"c","op":"chamfer","body":"b","distance":"2","edges":[edge]}),
                true,
            ),
            (
                json!({"id":"d","op":"draft","body":"b","faces":[{"face":end}],"pull":["0","0","1"],"neutral":{"point":["0","0","0"],"normal":["0","0","1"]},"angle":"5"}),
                true,
            ),
            (
                json!({"id":"l","op":"lattice","region":"b","cell":"cubic","size":"2","frame":pose,"radius":{"constant":"1/4"}}),
                false,
            ),
            (
                json!({"id":"u","op":"boolean","kind":"subtract","target":"a","tool":"b"}),
                false,
            ),
            (
                json!({"id":"b","op":"block","size":["1","1","1"],"pose":pose}),
                false,
            ),
        ] {
            assert_eq!(
                effects(step.clone()).feature_registries(),
                registries,
                "{step}"
            );
        }
    }

    /// What a step says when both of its constructions refuse.
    #[test]
    fn a_second_refusal_is_not_thrown_away() {
        let exact = || Refusal::new("fillet.unsupported-topology", "no exact strip");
        // An attempt that ran out decided nothing, and says so.
        let spent = catallax_numbers::NotExact {
            bound: Rational::from_i64(1),
            code: "numbers.budget-exhausted",
            detail: "out of work".into(),
        };
        let ran_out = Refusal::from(spent);
        let both = neither(exact(), ran_out.clone());
        assert_eq!(both, ran_out);
        assert!(both.undecided().is_some());
        // A strip too large keeps its code and its place.
        let large = Refusal::new("fillet.radius-too-large", "near (1.0000, 2.0000, 3.0000)");
        let both = neither(exact(), large);
        assert_eq!(both.code, "fillet.radius-too-large");
        assert!(both.detail.contains("fillet.unsupported-topology"));
        assert!(both.detail.ends_with("near (1.0000, 2.0000, 3.0000)"));
        // Any other leaves the exact code and adds what it found.
        let other = Refusal::new("tolerant.gate", "a face crosses itself");
        let both = neither(exact(), other);
        assert_eq!(both.code, "fillet.unsupported-topology");
        assert!(both.detail.contains("tolerant.gate: a face crosses itself"));
        // A request that contradicts itself is told so, whichever finds it.
        let torn = Refusal::new("chamfer.conflicting-distances", "two references");
        assert_eq!(neither(exact(), torn.clone()), torn);
        // And it is not built another way.
        assert!(own_fault(&Refusal::new(
            "chamfer.conflicting-distances",
            ""
        )));
        assert!(!own_fault(&exact()));
        // A point as near to two edges may be at a cut of one edge.
        assert!(!own_fault(&Refusal::new("recipe.ambiguous-reference", "")));
    }
}
