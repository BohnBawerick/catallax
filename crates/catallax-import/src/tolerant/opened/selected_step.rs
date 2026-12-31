//! Compose selected body artifacts with their retained source occurrence graph.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{Decider, Refusal, current_operation_work, refund_on_refusal};
use serde::Serialize;

use std::sync::Arc;

use super::{BodyView, OpenedStep, Storage, Tier, admission};
use crate::geometry_source::{
    AngleUnit, ParsedStep, Written, product_representations, step_reachable,
};
use crate::part21::{Entity, Graph, Param};

/// Binding between one source prototype and its actual selected STEP geometry.
#[derive(Clone, Debug, Serialize)]
pub struct SelectedStepBody {
    /// Index in the default opening's source-body inventory.
    pub source_index: usize,
    /// Original source prototype entity, retained as its mapping item.
    pub source_entity: u64,
    /// Actual emitted solid or surface-model roots for this prototype.
    pub roots: Vec<u64>,
    /// Tier of the emitted geometry, independent of exact versus numerical proof.
    pub tier: Tier,
    /// Geometry authority of the selected body writer, or `source` for a body that no
    /// writer takes: its source's own entities stand for it, unrepaired.
    pub proof: &'static str,
    /// Whether the opening records an approximate source interpretation.
    pub approximate: bool,
    /// Emitted face, edge and vertex counts, in that order.
    pub counts: [usize; 3],
    /// Exact selected local tolerance in millimetres, not a global body bound.
    pub tolerance_mm: String,
    /// Length, plane-angle and solid-angle factors of the emitted prototype.
    pub unit_factors: [f64; 3],
}

/// Whole-source STEP with selected geometry and retained occurrence bindings.
#[derive(Debug)]
pub struct SelectedStepFile {
    bytes: Vec<u8>,
    bodies: Vec<SelectedStepBody>,
}

impl SelectedStepFile {
    /// Actual selected-body document bytes.
    pub fn bytes(&self) -> &[u8] {
        &self.bytes
    }
    /// Source prototype bindings and separately labelled geometry authority.
    pub fn bodies(&self) -> &[SelectedStepBody] {
        &self.bodies
    }
    /// Consume the document without copying its bytes.
    pub fn into_bytes(self) -> Vec<u8> {
        self.bytes
    }
}

fn bad(detail: impl Into<String>) -> Refusal {
    Refusal::new("import.selected-document", detail.into())
}

fn source_error(error: impl std::fmt::Debug) -> Refusal {
    bad(format!("{error:?}"))
}

/// Whether a refusal of a writer concerns its body alone, which then stands in the
/// document in another way: an exact one as the reader measured it, and one that cannot
/// be written so as its source has it. Only a spent allowance, a deadline or an undecided
/// question stops the whole document.
fn of_the_body(refusal: &Refusal) -> bool {
    !(current_operation_work().exhausted
        || refusal.undecided().is_some()
        || refusal.code.starts_with("numbers."))
}

fn add(
    graph: &mut Graph,
    next: &mut u64,
    kind: &str,
    parameters: Vec<Param>,
) -> Result<u64, Refusal> {
    let id = *next;
    *next = next
        .checked_add(1)
        .ok_or_else(|| bad("STEP entity index overflow"))?;
    graph.insert(
        id,
        Entity {
            parts: vec![(kind.into(), parameters)],
        },
    );
    Ok(id)
}

fn remap(value: &mut Param, ids: &BTreeMap<u64, u64>, dec: &mut Decider) -> Result<(), Refusal> {
    match value {
        Param::Ref(id) => {
            dec.charge_work(1)?;
            *id = *ids
                .get(id)
                .ok_or_else(|| bad("selected geometry has an unbound reference"))?
        }
        value => {
            if let Some(values) = value.inner_mut() {
                for value in values {
                    remap(value, ids, dec)?;
                }
            }
        }
    }
    Ok(())
}

/// One body as its own writer gives it.
struct Prototype {
    own: Graph,
    roots: Vec<u64>,
    representation: u64,
}

/// The body in a file of its own.
fn read_prototype(bytes: &[u8], dec: &mut Decider) -> Result<Prototype, Refusal> {
    // It was proved as it is marked, so nothing asks again on which side its faces lie.
    dec.charge_work((bytes.len() as u64).div_ceil(4))?;
    let written = ParsedStep::from_graph(crate::part21::parse(bytes).map_err(source_error)?);
    let roots: Vec<_> = written
        .model_declarations(dec)
        .map_err(source_error)?
        .into_iter()
        .map(|model| model.entity)
        .collect();
    if roots.is_empty() {
        return Err(bad("selected writer emitted no prototype geometry"));
    }
    let mut representation = None;
    for id in written.entities() {
        dec.charge_work(1)?;
        if let Ok(frame) = written.representation(id)
            && roots.iter().all(|root| frame.items.contains(root))
            && written
                .representation_context(frame.context)
                .is_ok_and(|context| context.dimension == Some(3))
        {
            representation = Some(id);
            break;
        }
    }
    let representation = representation
        .ok_or_else(|| bad("selected prototype has no complete 3D representation"))?;
    Ok(Prototype {
        own: written.into_graph(),
        roots,
        representation,
    })
}

/// A body's own file, its tier, the authority of its geometry and its tolerance.
type Own = (Prototype, Tier, &'static str, String);

fn own_file(opened: &OpenedStep, index: usize, dec: &mut Decider) -> Result<Own, Refusal> {
    let (bytes, proof, tolerance_mm) = match opened.body(index).unwrap() {
        BodyView::Certified { model, body } => {
            let mut bytes = Vec::new();
            let options = catallax_step::StepOptions::default();
            catallax_step::write_step(model, &[body], &options, dec, &mut bytes)?;
            // Keep complete prototypes byte-for-byte. The wider chart
            // planner can split a periodic face that the ordinary
            // writer left for the receiving kernel to parameterize.
            if catallax_step::check_seams(&bytes).is_err() {
                let required = catallax_step::StepOptions {
                    seams: catallax_step::Seams::Required,
                    ..options.clone()
                };
                let mut complete = Vec::new();
                match refund_on_refusal(|| {
                    catallax_step::write_step(model, &[body], &required, dec, &mut complete)
                }) {
                    Ok(_) => bytes = complete,
                    Err(_) => dec.check_deadline_if_set()?,
                }
            }
            (bytes, "certified", options.curve_tolerance.to_string())
        }
        BodyView::Tolerant { .. } => {
            let file = crate::tolerant::edit::write_opened_part(opened, index, dec)?;
            let tolerance = file.tolerance_mm.to_string();
            (file.bytes, "native_sampled", tolerance)
        }
        BodyView::Numerical(_) | BodyView::Surfaces { .. } => {
            unreachable!("all source bodies were checked before writing")
        }
    };
    let prototype = read_prototype(&bytes, dec)?;
    Ok((
        prototype,
        opened.bodies()[index].tier(),
        proof,
        tolerance_mm,
    ))
}

/// What concerns one body alone. One body can have no STEP form of ours. That must not cost
/// the document every other body: a refused attempt is refunded and gives nothing.
fn tried<T>(
    dec: &mut Decider,
    attempt: impl FnOnce(&mut Decider) -> Result<T, Refusal>,
) -> Result<Option<T>, Refusal> {
    let written = refund_on_refusal(|| match attempt(dec) {
        Err(error) if of_the_body(&error) => Err(error),
        result => Ok(result),
    });
    match written {
        Ok(result) => result.map(Some),
        Err(_) => dec.check_deadline_if_set().map(|()| None),
    }
}

/// Counts an entity that is a face, an edge or a vertex.
fn count(counts: &mut [usize; 3], entity: &Entity) {
    let kinds = [
        &["ADVANCED_FACE", "FACE_SURFACE", "FACE"][..],
        &["EDGE_CURVE"],
        &["VERTEX_POINT"],
    ];
    for (count, names) in counts.iter_mut().zip(kinds) {
        let named = (entity.parts.iter()).any(|(kind, _)| names.contains(&kind.as_str()));
        *count += usize::from(named);
    }
}

/// The entities of one body's file under new names, as text, and the mapped
/// item that takes the place of `source_entity`.
fn written_prototype(
    source: &ParsedStep,
    prototype: Prototype,
    source_entity: u64,
    next: &mut u64,
    dec: &mut Decider,
) -> Result<(Written, Entity, Vec<u64>, [usize; 3]), Refusal> {
    let start = *next;
    let mut part = Graph::new();
    let Prototype {
        mut own,
        roots,
        representation,
    } = prototype;
    let reached = step_reachable(&own, &[representation], dec)?;
    let mut ids = BTreeMap::new();
    for old in &reached {
        let id = *next;
        *next = next
            .checked_add(1)
            .ok_or_else(|| bad("STEP entity index overflow"))?;
        ids.insert(*old, id);
    }
    let mut counts = [0; 3];
    for old in reached {
        let mut entity = own.remove(&old).expect("reached in this graph");
        count(&mut counts, &entity);
        for (_, parameters) in &mut entity.parts {
            for value in parameters {
                remap(value, &ids, dec)?;
            }
        }
        part.insert(ids[&old], entity);
    }
    let origin = add(
        &mut part,
        next,
        "CARTESIAN_POINT",
        vec![
            Param::Str("".into()),
            Param::List(vec![Param::Number("0.".into()); 3]),
        ],
    )?;
    let frame = add(
        &mut part,
        next,
        "AXIS2_PLACEMENT_3D",
        vec![
            Param::Str("".into()),
            Param::Ref(origin),
            Param::Unset,
            Param::Unset,
        ],
    )?;
    let map = add(
        &mut part,
        next,
        "REPRESENTATION_MAP",
        vec![Param::Ref(frame), Param::Ref(ids[&representation])],
    )?;
    let transform = add(
        &mut part,
        next,
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        vec![
            Param::Str("".into()),
            Param::Str("".into()),
            Param::Str("".into()),
            Param::Unset,
            Param::Unset,
            Param::Ref(origin),
            Param::Number("1.".into()),
            Param::Unset,
        ],
    )?;
    let name = source
        .source_graph()
        .get(&source_entity)
        .and_then(|entity| entity.parts.first())
        .and_then(|(_, parameters)| parameters.first())
        .filter(|value| matches!(value, Param::Str(_)))
        .cloned()
        .unwrap_or_else(|| Param::Str("".into()));
    drop(own);
    Ok((
        Written::new(part, start..*next, source.source_graph(), dec)?,
        Entity {
            parts: vec![(
                "MAPPED_ITEM".into(),
                vec![name, Param::Ref(map), Param::Ref(transform)],
            )],
        },
        roots.into_iter().map(|root| ids[&root]).collect(),
        counts,
    ))
}

impl OpenedStep {
    /// The file with what the reader measures of source body `index` alone. `None` when it
    /// refuses the body. An opening keeps none of this for a body that is exact.
    fn measured_again(&self, index: usize, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let parsed = self
            .source_graph
            .clone()
            .ok_or_else(|| bad("opening has no retained source occurrence graph"))?;
        let mut only = vec![false; self.source.bodies.len()];
        only[index] = true;
        let native = match admission::admit_again(parsed, Arc::clone(&self.source), &only, dec) {
            Ok(native) => native,
            Err(error) if super::ran_out(&error) => return Err(source_error(error)),
            Err(_) => return Ok(None),
        };
        let measured = native
            .bodies()
            .iter()
            .any(|body| body.source_index() == index);
        Ok(measured.then(|| Self::of_native(native)))
    }

    /// One body as our writer gives it, or nothing where it has no STEP form of ours.
    fn own_file(&self, index: usize, dec: &mut Decider) -> Result<Option<Own>, Refusal> {
        let written = tried(dec, |dec| own_file(self, index, dec))?;
        if written.is_none()
            && !matches!(self.bodies[index].storage, Storage::Tolerant(_))
            && let Some(measured) = self.measured_again(index, dec)?
        {
            return tried(dec, |dec| own_file(&measured, index, dec));
        }
        Ok(written)
    }

    /// A body that no writer takes, as the source has it.
    fn kept_as_source(
        &self,
        index: usize,
        source_entity: u64,
        dec: &mut Decider,
    ) -> Result<SelectedStepBody, Refusal> {
        let source = self
            .parsed_source()
            .ok_or_else(|| bad("opening has no retained source occurrence graph"))?;
        let mut counts = [0; 3];
        for id in step_reachable(source.source_graph(), &[source_entity], dec)? {
            count(&mut counts, &source.source_graph()[&id]);
        }
        let scale = self.source.mm_per_unit();
        let angle = match self.angles(source, dec).map_err(source_error)? {
            AngleUnit::ScaledRadians(factor) => factor.to_f64_nearest(),
            AngleUnit::Degrees => std::f64::consts::PI / 180.0,
            AngleUnit::Radians => 1.0,
        };
        let tolerance = match self.body(index) {
            Some(BodyView::Tolerant { import, body }) => import.bodies()[body]
                .definition()
                .maximum_tolerance_mm()
                .to_string(),
            _ => "0".into(),
        };
        Ok(SelectedStepBody {
            source_index: index,
            source_entity,
            roots: vec![source_entity],
            tier: self.bodies()[index].tier(),
            proof: "source",
            approximate: self.bodies()[index].approximate(),
            counts,
            tolerance_mm: tolerance,
            unit_factors: [scale.to_f64_nearest(), angle, 1.],
        })
    }

    /// Export the default opening's selected bodies.
    /// Original source occurrence links and transforms are retained, with the names of
    /// the assembly and its parts. A file whose assembly placed its bodies is read again
    /// with each part at its own origin, and each part is written once there, however
    /// often it is placed. The record of an occurrence is that of its part. A file that
    /// was opened with a pose is written with its bodies in place. Each body
    /// keeps its writer's own dimensional context through a representation map. A body
    /// that no writer takes stays as its source has it, and its record says so.
    /// Every source prototype must have a retained representation binding.
    /// A missing source graph or any retained surface body refuses atomically.
    /// The caller's current allowance covers every body writer and composition.
    pub fn export_step_document(&self, dec: &mut Decider) -> Result<SelectedStepFile, Refusal> {
        let source = self
            .parsed_source()
            .ok_or_else(|| bad("opening has no retained source occurrence graph"))?;
        let Some(unplaced) = source.unplaced() else {
            return self.write_document(source, dec);
        };
        let _verdicts = crate::intersect::verdict_scope();
        let apart = unplaced.file.apart(dec).map_err(source_error)?;
        let still = catallax_recipe::Pose::identity();
        let options = self.source.options.clone();
        let (parsed, file, angles) =
            admission::prepare_parsed(apart, options, &still, dec).map_err(source_error)?;
        let opened = super::admit_prepared(&self.step, parsed, file, angles, 0, dec)
            .map_err(source_error)?;
        let mut written = opened.write_document(&unplaced.file, dec)?;
        let parts: BTreeMap<u64, SelectedStepBody> = written
            .bodies
            .drain(..)
            .map(|body| (body.source_entity, body))
            .collect();
        for (source_index, body) in self.source.bodies.iter().enumerate() {
            let part = super::entity_of(body)
                .and_then(|id| parts.get(unplaced.bodies.get(&id).unwrap_or(&id)))
                .ok_or_else(|| bad("an occurrence has no part in the source document"))?;
            written.bodies.push(SelectedStepBody {
                source_index,
                ..part.clone()
            });
        }
        Ok(written)
    }

    /// [`Self::export_step_document`] with the bodies of this opening in the place of those
    /// of `source`, which has them under the same numbers.
    fn write_document(
        &self,
        source: &ParsedStep,
        dec: &mut Decider,
    ) -> Result<SelectedStepFile, Refusal> {
        if self.bodies().is_empty()
            || (0..self.bodies().len())
                .any(|index| matches!(self.body(index), Some(BodyView::Surfaces { .. }) | None))
        {
            return Err(bad(
                "whole-document export requires every source body to have selected geometry",
            ));
        }
        let mut changes = Graph::new();
        let mut written = Vec::new();
        let source_entities: Vec<u64> = self
            .source()
            .bodies()
            .iter()
            .map(|body| {
                body.name()
                    .strip_prefix('#')
                    .and_then(|name| name.parse().ok())
                    .ok_or_else(|| bad("source prototype has no entity binding"))
            })
            .collect::<Result<_, _>>()?;
        let source_roots: BTreeSet<_> = source_entities.iter().copied().collect();
        let links = crate::assembly::RepresentationLinks::read(source.source_graph()).0;
        let product_roots: Vec<u64> = product_representations(source.source_graph(), dec)?
            .into_iter()
            .flat_map(|root| links.all_related(root))
            .collect();
        let represented = step_reachable(source.source_graph(), &product_roots, dec)?;
        if !source_roots.is_subset(&represented) {
            return Err(bad(
                "source prototype is unreachable from every product or occurrence root",
            ));
        }
        let mut next = source
            .entities()
            .next_back()
            .unwrap_or(0)
            .checked_add(1)
            .ok_or_else(|| bad("STEP entity index overflow"))?;
        // Each body is written and judged by itself, so several are at the same time. Its
        // place in the document is given to it in their order.
        let mut bodies = Vec::with_capacity(source_entities.len());
        catallax_numbers::scoped_tasks(
            source_entities.len(),
            |index, dec| self.own_file(index, dec),
            dec,
            |index, own, dec| {
                let source_entity = source_entities[index];
                let start = next;
                let placed = match own? {
                    Some(own) => tried(dec, |dec| {
                        let (prototype, tier, proof, tolerance_mm) = own;
                        let (part, item, roots, counts) =
                            written_prototype(source, prototype, source_entity, &mut next, dec)?;
                        changes.insert(source_entity, item);
                        written.push(part);
                        Ok(SelectedStepBody {
                            source_index: index,
                            source_entity,
                            roots,
                            tier,
                            proof,
                            approximate: self.bodies()[index].approximate(),
                            counts,
                            tolerance_mm,
                            unit_factors: [1.; 3],
                        })
                    })?,
                    None => None,
                };
                bodies.push(match placed {
                    Some(placed) => placed,
                    None => {
                        next = start;
                        self.kept_as_source(index, source_entity, dec)?
                    }
                });
                Ok::<_, Refusal>(())
            },
        )?;
        for (&id, entity) in source.source_graph() {
            for (kind, parameters) in &entity.parts {
                if kind.ends_with("SHAPE_REPRESENTATION")
                    && kind != "SHAPE_REPRESENTATION"
                    && let Some(Param::List(items)) = parameters.get(1)
                    && items
                        .iter()
                        .any(|item| matches!(item, Param::Ref(root) if source_roots.contains(root)))
                {
                    let mut replacement = entity.clone();
                    for (name, _) in &mut replacement.parts {
                        if name == kind {
                            *name = "SHAPE_REPRESENTATION".into();
                        }
                    }
                    changes.insert(id, replacement);
                }
            }
        }
        let evidence = serde_json::to_string(&serde_json::json!({
            "export_scope":"selected_source_document","source_sha256":source.source_sha256(),
            "bodies":bodies,"occurrence_links":"retained_source_entities"}))
        .map_err(|error| bad(error.to_string()))?;
        let moved = self
            .tolerant_admission()
            .and_then(|import| import.moved_note());
        let bytes = source.write_step_graph(
            &changes,
            source.schemas().map_err(source_error)?,
            &evidence,
            written,
            moved,
            dec,
        )?;
        Ok(SelectedStepFile { bytes, bodies })
    }
}
