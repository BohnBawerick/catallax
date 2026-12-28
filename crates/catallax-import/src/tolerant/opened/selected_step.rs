//! Compose selected body artifacts with their retained source occurrence graph.

use std::collections::{BTreeMap, BTreeSet};

use catallax_numbers::{
    Decider, Refusal, current_operation_work, operation_work_left, refund_on_refusal,
    shared_attempt,
};
use catallax_step::numerical::{NumericalStepOptions, SelectionWriteError, build_for_selection};
use serde::Serialize;

use std::sync::Arc;

use super::{
    BodyView, OpenedStep, Storage, Tier, admission,
    admission::{NativeBodyFrame, TolerantImport},
};
use crate::geometry_source::{ParsedStep, StepGraphKind, product_representations, step_reachable};
use crate::part21::{Entity, Graph, Param};

#[cfg(test)]
mod tests;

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
    /// Geometry authority of the selected body writer.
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

/// Whether a body whose own writer refused can still be written from the
/// native tolerant geometry admitted for the same source body. Only a spent
/// allowance, a deadline or an undecided question stops the whole document;
/// any other refusal concerns this body's selected representation alone.
fn native_backup_allowed(error: &SelectionWriteError) -> bool {
    if error.allows_native_fallback() {
        return true;
    }
    let SelectionWriteError::Refused(refusal) = error else {
        return true;
    };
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
    dec.charge_work(1)?;
    match value {
        Param::Ref(id) => {
            *id = *ids
                .get(id)
                .ok_or_else(|| bad("selected geometry has an unbound reference"))?
        }
        Param::List(values) | Param::Typed(_, values) => {
            for value in values {
                remap(value, ids, dec)?;
            }
        }
        _ => {}
    }
    Ok(())
}

fn insert_prototype(
    source: &ParsedStep,
    bytes: &[u8],
    source_entity: u64,
    changes: &mut Graph,
    next: &mut u64,
    dec: &mut Decider,
) -> Result<(Vec<u64>, [usize; 3]), Refusal> {
    let written = ParsedStep::read(bytes, dec).map_err(source_error)?;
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
    let reached = step_reachable(
        written.source_graph(),
        &Graph::new(),
        &[representation],
        dec,
    )?;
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
        let mut entity = written.source_graph()[&old].clone();
        for (index, names) in [
            &["ADVANCED_FACE", "FACE_SURFACE", "FACE"][..],
            &["EDGE_CURVE"][..],
            &["VERTEX_POINT"][..],
        ]
        .iter()
        .enumerate()
        {
            counts[index] += usize::from(
                entity
                    .parts
                    .iter()
                    .any(|(kind, _)| names.contains(&kind.as_str())),
            );
        }
        for (_, parameters) in &mut entity.parts {
            for value in parameters {
                remap(value, &ids, dec)?;
            }
        }
        changes.insert(ids[&old], entity);
    }
    let origin = add(
        changes,
        next,
        "CARTESIAN_POINT",
        vec![
            Param::Str(String::new()),
            Param::List(vec![Param::Number("0.".into()); 3]),
        ],
    )?;
    let frame = add(
        changes,
        next,
        "AXIS2_PLACEMENT_3D",
        vec![
            Param::Str(String::new()),
            Param::Ref(origin),
            Param::Unset,
            Param::Unset,
        ],
    )?;
    let map = add(
        changes,
        next,
        "REPRESENTATION_MAP",
        vec![Param::Ref(frame), Param::Ref(ids[&representation])],
    )?;
    let transform = add(
        changes,
        next,
        "CARTESIAN_TRANSFORMATION_OPERATOR_3D",
        vec![
            Param::Str(String::new()),
            Param::Str(String::new()),
            Param::Str(String::new()),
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
        .unwrap_or_else(|| Param::Str(String::new()));
    changes.insert(
        source_entity,
        Entity {
            parts: vec![(
                "MAPPED_ITEM".into(),
                vec![name, Param::Ref(map), Param::Ref(transform)],
            )],
        },
    );
    Ok((roots.into_iter().map(|root| ids[&root]).collect(), counts))
}

impl OpenedStep {
    /// The native tolerant body admitted for source body `index`, if any.
    fn native_backup(&self, index: usize) -> Option<usize> {
        self.tolerant_admission()?
            .bodies()
            .iter()
            .position(|body| body.source_index() == index)
    }

    /// A native tolerant admission of source body `index` alone, for a body
    /// the opening admitted before any native admission ran, and its slot
    /// there. `None` when that admission refuses the body.
    fn late_native_backup(
        &self,
        index: usize,
        dec: &mut Decider,
    ) -> Result<Option<(TolerantImport, usize)>, Refusal> {
        let parsed = self
            .source_graph
            .clone()
            .ok_or_else(|| bad("opening has no retained source occurrence graph"))?;
        let mut only = vec![false; self.source.bodies.len()];
        only[index] = true;
        let native = match admission::admit_again(parsed, Arc::clone(&self.source), &only, dec) {
            Ok(native) => native,
            Err(error) if super::control_refusal(&error) => return Err(source_error(error)),
            Err(_) => return Ok(None),
        };
        let slot = native
            .bodies()
            .iter()
            .position(|body| body.source_index() == index);
        Ok(slot.map(|slot| (native, slot)))
    }

    /// Export the default opening's selected bodies without another admission.
    /// Original source occurrence links and transforms are retained. Each body
    /// keeps its writer's own dimensional context through a representation map.
    /// Every source prototype must have a retained representation binding.
    /// A missing source graph or any retained surface body refuses atomically.
    /// The caller's current allowance covers every body writer and composition.
    pub fn export_step_document(&self, dec: &mut Decider) -> Result<SelectedStepFile, Refusal> {
        self.compose_selected_step(
            dec,
            None,
            #[cfg(test)]
            &[],
        )
    }

    fn compose_selected_step(
        &self,
        dec: &mut Decider,
        significant_digits: Option<u32>,
        #[cfg(test)] unfunded_prototypes: &[usize],
    ) -> Result<SelectedStepFile, Refusal> {
        let source = self
            .parsed_source()
            .ok_or_else(|| bad("opening has no retained source occurrence graph"))?;
        if self.bodies().is_empty()
            || (0..self.bodies().len())
                .any(|index| matches!(self.body(index), Some(BodyView::Surfaces { .. }) | None))
        {
            return Err(bad(
                "whole-document export requires every source body to have selected geometry",
            ));
        }
        let mut changes = Graph::new();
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
        let represented =
            step_reachable(source.source_graph(), &Graph::new(), &product_roots, dec)?;
        if !source_roots.is_subset(&represented) {
            return Err(bad(
                "source prototype is unreachable from every product or occurrence root",
            ));
        }
        let mut next = source
            .entities()
            .last()
            .unwrap_or(0)
            .checked_add(1)
            .ok_or_else(|| bad("STEP entity index overflow"))?;
        let write_body = |index: usize,
                          fallback: Option<(&TolerantImport, usize, Option<&NativeBodyFrame>)>,
                          changes: &mut Graph,
                          next: &mut u64,
                          dec: &mut Decider| {
            let source_entity = source_entities[index];
            let (view, frame, tier) = if let Some((import, body, frame)) = fallback {
                (
                    BodyView::Tolerant { import, body },
                    frame,
                    Tier::TolerantSolid,
                )
            } else {
                (self.body(index).unwrap(), None, self.bodies()[index].tier())
            };
            // A numerical sheet's file names its surface model generically.
            // The prototype takes the source body's name, as a reopened
            // sheet does.
            let numerical_sheet = matches!(
                &view,
                BodyView::Numerical(body) if body.kind() == catallax_topology::BodyKind::Surface
            );
            let (bytes, proof, tolerance_mm, unit_factors) = match view {
                BodyView::Certified { model, body } => {
                    let mut bytes = Vec::new();
                    let options = catallax_step::StepOptions::default();
                    let separated = self.bodies()[index].separated_surfaces();
                    let ids;
                    let bodies = if separated.is_empty() {
                        std::slice::from_ref(&body)
                    } else {
                        ids = std::iter::once(body)
                            .chain(separated.iter().map(|s| s.1))
                            .collect::<Vec<_>>();
                        &ids
                    };
                    catallax_step::write_step(model, bodies, &options, dec, &mut bytes)?;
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
                            catallax_step::write_step(model, bodies, &required, dec, &mut complete)
                        }) {
                            Ok(_) => bytes = complete,
                            Err(_) => dec.check_deadline_if_set()?,
                        }
                    }
                    (
                        bytes,
                        "certified",
                        options.curve_tolerance.to_string(),
                        [1.; 3],
                    )
                }
                BodyView::Numerical(body) => {
                    #[cfg(test)]
                    if unfunded_prototypes.contains(&index) {
                        // Exercise the real exhaustion/refund path for this prototype only.
                        dec.charge_work(operation_work_left().expect("bounded writer test") + 1)?;
                    }
                    let mut options = NumericalStepOptions::default();
                    if let Some(digits) = significant_digits {
                        options.significant_digits = digits;
                    }
                    let file = build_for_selection(body, &options, dec)?;
                    (
                        file.bytes().to_vec(),
                        "numerical",
                        body.options().tolerance_mm.to_string(),
                        [1.; 3],
                    )
                }
                BodyView::Tolerant { import, body } => {
                    let bytes = match frame {
                        Some(frame) => import.export_reserved_frame(body, frame, dec),
                        None => import.export_body(body, dec).map(|file| file.into_bytes()),
                    }
                    .map_err(source_error)?;
                    let selected = &import.bodies()[body];
                    (
                        bytes,
                        "native_sampled",
                        selected.definition().maximum_tolerance_mm().to_string(),
                        import.source_unit_factors(),
                    )
                }
                BodyView::Surfaces { .. } => {
                    unreachable!("all source bodies were checked before writing")
                }
            };
            let (roots, counts) =
                insert_prototype(source, &bytes, source_entity, changes, next, dec)?;
            let separated = self.bodies()[index].separated_surfaces();
            let sheet = numerical_sheet
                || self.bodies()[index]
                    .source_repairs()
                    .iter()
                    .any(|repair| matches!(repair, super::SourceRepair::OpenedSheet { .. }));
            // Separated surfaces and an opened sheet describe the selected
            // representation; native backup geometry carries neither.
            if fallback.is_none() && (sheet || !separated.is_empty()) {
                let mut names = separated
                    .iter()
                    .map(|s| s.0.as_str())
                    .chain(sheet.then(|| self.source().bodies()[index].name()));
                for id in &roots {
                    let entity = changes
                        .get_mut(id)
                        .ok_or_else(|| bad("missing selected root"))?;
                    for (kind, parameters) in &mut entity.parts {
                        if kind == "SHELL_BASED_SURFACE_MODEL" {
                            let name =
                                names.next().ok_or_else(|| bad("extra separated surface"))?;
                            parameters[0] = Param::Str(name.to_owned());
                        }
                    }
                }
                if names.next().is_some() {
                    return Err(bad("missing separated surface").into());
                }
            }
            Ok::<_, SelectionWriteError>(SelectedStepBody {
                source_index: index,
                source_entity,
                roots,
                tier,
                proof,
                approximate: self.bodies()[index].approximate(),
                counts,
                tolerance_mm,
                unit_factors,
            })
        };
        let mut bodies = Vec::with_capacity(source_entities.len());
        let mut deferred = Vec::new();
        let last_unchanged = self
            .bodies()
            .iter()
            .rposition(|body| !matches!(body.storage, Storage::PromotedNative(..)));
        for (index, body) in self.bodies().iter().enumerate() {
            if let Storage::PromotedNative(_, slot) = body.storage {
                if last_unchanged.is_none_or(|last| index > last) {
                    deferred.push((index, slot, None));
                    continue;
                }
                let native = self.tolerant_admission().expect("promoted native body");
                match native.reserve_body_frame(slot, dec) {
                    Ok((frame, count)) => {
                        let start = next;
                        // insert_prototype adds four fresh mapping records (origin,
                        // frame, map, transform); the source MAPPED_ITEM stays in place.
                        next = next
                            .checked_add(count as u64)
                            .and_then(|n| n.checked_add(4))
                            .ok_or_else(|| bad("STEP entity index overflow"))?;
                        deferred.push((index, slot, Some((start..next, frame))));
                        continue;
                    }
                    Err(error) if super::control_refusal(&error) => {
                        return Err(source_error(error));
                    }
                    // Without a writable native prototype there was no previous
                    // selected document whose instance numbers need preserving.
                    Err(_) => {}
                }
            }
            // A body that replaced its native tolerant geometry keeps that
            // geometry as a backup: one body's writer refusal must not cost
            // the document every other body. The refused attempt is refunded,
            // as a declined promotion is, and leaves no records behind.
            if matches!(body.storage, Storage::Tolerant(_)) {
                bodies.push(write_body(index, None, &mut changes, &mut next, dec)?);
                continue;
            }
            let start = next;
            let written =
                refund_on_refusal(
                    || match write_body(index, None, &mut changes, &mut next, dec) {
                        Err(error) if native_backup_allowed(&error) => Err(error),
                        result => Ok(result),
                    },
                );
            bodies.push(match written {
                Ok(result) => result?,
                Err(error) => {
                    dec.check_deadline_if_set()?;
                    drop(changes.split_off(&start));
                    next = start;
                    // A body the opening admitted before any native admission
                    // ran has no backup yet. Only now, where the document
                    // would otherwise refuse, is it admitted natively alone.
                    let late;
                    let (import, slot) = match self.native_backup(index) {
                        Some(slot) => (self.tolerant_admission().expect("native backup"), slot),
                        None => match self.late_native_backup(index, dec)? {
                            Some(found) => {
                                late = found;
                                (&late.0, late.1)
                            }
                            None => return Err(error.into()),
                        },
                    };
                    write_body(
                        index,
                        Some((import, slot, None)),
                        &mut changes,
                        &mut next,
                        dec,
                    )?
                }
            });
        }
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
        let write_document =
            |changes: &Graph, mut bodies: Vec<SelectedStepBody>, dec: &mut Decider| {
                bodies.sort_unstable_by_key(|body| body.source_index);
                let evidence = serde_json::to_string(&serde_json::json!({
                "export_scope":"selected_source_document","source_sha256":source.source_sha256(),
                "bodies":bodies,"occurrence_links":"retained_source_entities"}))
                .map_err(|error| bad(error.to_string()))?;
                let bytes = source.write_step_graph(
                    changes,
                    source.schemas().map_err(source_error)?,
                    &evidence,
                    None,
                    StepGraphKind::Selected,
                    dec,
                )?;
                Ok::<_, Refusal>(SelectedStepFile { bytes, bodies })
            };
        if deferred.is_empty() {
            return write_document(&changes, bodies, dec);
        }

        type Saved = Option<(std::ops::Range<u64>, NativeBodyFrame)>;
        let native = |&(index, slot, ref reserved): &(usize, usize, Saved),
                      changes: &mut Graph,
                      next: &mut u64,
                      dec: &mut Decider|
         -> Result<SelectedStepBody, Refusal> {
            let import = self.tolerant_admission().expect("promoted native body");
            if let Some((range, frame)) = reserved {
                let mut cursor = range.start;
                write_body(
                    index,
                    Some((import, slot, Some(frame))),
                    changes,
                    &mut cursor,
                    dec,
                )
            } else {
                write_body(index, Some((import, slot, None)), changes, next, dec)
            }
            .map_err(Into::into)
        };

        let promote = |index, changes: &mut Graph, next: &mut u64, dec: &mut Decider| {
            // A declined prototype spends none of the native writer's allowance.
            // Keep all other refusals, including caller exhaustion, in their own scope.
            match refund_on_refusal(|| match write_body(index, None, changes, next, dec) {
                Err(error) if native_backup_allowed(&error) => Err(()),
                result => Ok(result),
            }) {
                Ok(result) => result.map(Some),
                Err(()) => Ok(None),
            }
        };

        // Reservations preserve STEP instance numbers, not promotion priority.
        // Both attempts visit the candidates in their original document order.
        let mut used_native_ranges = Vec::new();
        let (promoted, refunded) =
            shared_attempt(operation_work_left().unwrap_or(u64::MAX), || {
                let mut promoted_bodies = bodies.clone();
                let mut promoted_next = next;
                for entry in &deferred {
                    let body = match promote(entry.0, &mut changes, &mut promoted_next, dec)? {
                        Some(body) => body,
                        None => {
                            dec.check_deadline_if_set()?;
                            if let Some((range, _)) = &entry.2 {
                                used_native_ranges.push(range.clone());
                            }
                            native(entry, &mut changes, &mut promoted_next, dec)?
                        }
                    };
                    promoted_bodies.push(body);
                }
                write_document(&changes, promoted_bodies, dec)
            });
        if refunded.is_none() {
            return promoted;
        }

        dec.check_deadline_if_set()?;
        drop(changes.split_off(&next));
        for range in used_native_ranges {
            for id in range {
                changes.remove(&id);
            }
        }
        for &(index, _, _) in &deferred {
            changes.remove(&source_entities[index]);
        }

        // A single failed promotion has no cheaper mixed selection to try.
        if deferred.len() == 1 {
            bodies.push(native(&deferred[0], &mut changes, &mut next, dec)?);
            return write_document(&changes, bodies, dec);
        }

        // Keep each affordable prefix choice. Its budget must still cover a
        // complete file with the remaining siblings native, including the
        // final byte charge. A provisional suffix never supplies emitted data.
        for (pos, entry) in deferred.iter().enumerate() {
            let start = next;
            let index = entry.0;
            let len = bodies.len();
            let tail = &deferred[pos + 1..];
            if tail.is_empty() {
                let (full, spent) =
                    shared_attempt(operation_work_left().unwrap_or(u64::MAX), || {
                        let Some(body) = promote(index, &mut changes, &mut next, dec)? else {
                            return Ok(None);
                        };
                        bodies.push(body);
                        write_document(&changes, bodies.clone(), dec).map(Some)
                    });
                if spent.is_none()
                    && let Some(file) = full?
                {
                    return Ok(file);
                }
            } else {
                let chosen: Result<(), Option<Refusal>> = refund_on_refusal(|| {
                    let (body, spent) =
                        shared_attempt(operation_work_left().unwrap_or(u64::MAX), || {
                            promote(index, &mut changes, &mut next, dec)
                        });
                    if spent.is_some() {
                        return Err(None);
                    }
                    bodies.push(body.map_err(|error| Some(error.into()))?.ok_or(None)?);
                    let after = next;
                    let mut touched = 0;
                    // Only ask whether this suffix fits. Return its reservations
                    // even on success: the real suffix will be chosen and paid
                    // once, and may contain numerical geometry instead.
                    let fits = refund_on_refusal(|| {
                        let (file, spent) =
                            shared_attempt(operation_work_left().unwrap_or(u64::MAX), || {
                                for later in tail {
                                    touched += 1;
                                    bodies.push(native(later, &mut changes, &mut next, dec)?);
                                }
                                write_document(&changes, bodies.clone(), dec)
                            });
                        Err::<(), _>(if spent.is_some() {
                            Ok(false)
                        } else {
                            file.map(|_| true)
                        })
                    })
                    .unwrap_err();
                    bodies.truncate(len + 1);
                    drop(changes.split_off(&after));
                    for (later, _, reserved) in &tail[..touched] {
                        changes.remove(&source_entities[*later]);
                        if let Some((range, _)) = reserved {
                            for id in range.clone() {
                                changes.remove(&id);
                            }
                        }
                    }
                    next = after;
                    if fits.map_err(Some)? {
                        Ok(())
                    } else {
                        Err(None)
                    }
                });
                match chosen {
                    Ok(()) => continue,
                    Err(Some(error)) => return Err(error),
                    Err(None) => {}
                }
            }
            dec.check_deadline_if_set()?;
            drop(changes.split_off(&start));
            changes.remove(&source_entities[index]);
            next = start;
            bodies.truncate(len);
            bodies.push(native(entry, &mut changes, &mut next, dec)?);
        }
        write_document(&changes, bodies, dec)
    }
}
