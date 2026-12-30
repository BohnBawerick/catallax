//! Continues a recipe from an imported part that is not exact.
//!
//! The steps here read and make a [`EditSolid`]: a closed solid in binary64
//! with the tolerance stored on its entities.

use super::*;
use catallax_import::tolerant::{
    admission::TolerantImport,
    edit::{self, DrillBand, EditSheet, EditSolid, HoleStart},
    opened::{BodyView, OpenedStep},
};
use catallax_recipe::{HoleDepth, HoleHead, HolePart, HoleTip, Origin, Step};

/// STEP files the caller has already opened, by the SHA-256 in the recipe.
/// A part in here is never opened again.
pub type OpenedFiles = BTreeMap<String, Arc<OpenedStep>>;

/// The result of a recipe that goes on from an imported part that is not
/// exact. It always states a tolerance.
#[derive(Clone, Debug)]
pub struct TolerantEvaluation {
    recipe: Arc<Recipe>,
    opened: Arc<OpenedStep>,
    origins: BTreeMap<String, Vec<Origin>>,
    tolerance_mm: Rational,
    touches: Vec<[f64; 3]>,
    step: Option<Arc<Vec<u8>>>,
}

impl TolerantEvaluation {
    /// The body as an opened file gives it, one entry for each lump. Display,
    /// measuring and export read it as they read any import.
    pub fn opened(&self) -> &Arc<OpenedStep> {
        &self.opened
    }
    /// The authored controls.
    pub fn recipe(&self) -> &Recipe {
        &self.recipe
    }
    /// The origins of each face, by its name in the opened body.
    pub fn face_origins(&self) -> &BTreeMap<String, Vec<Origin>> {
        &self.origins
    }
    /// The largest distance, in millimetres, that an edge or a vertex of the
    /// body was measured from its faces, with a margin.
    pub fn tolerance_mm(&self) -> &Rational {
        &self.tolerance_mm
    }
    /// Where the body touches itself, or two of its lumps touch, without a
    /// shared edge, such as two bores that meet along a line: one point for
    /// each contact of two faces. The wall or the gap has no thickness there,
    /// so a maker should be told.
    pub fn touches(&self) -> &[[f64; 3]] {
        &self.touches
    }
    /// The file and the place in it of each body with stored tolerances.
    /// After a step has changed the part these are all its lumps. An import
    /// that no step changed holds the bodies of its file as they opened, and
    /// those that opened numerical or exact are not among these: see
    /// [`Self::views`].
    pub fn bodies(&self) -> impl Iterator<Item = (&TolerantImport, usize)> + '_ {
        self.views().filter_map(|view| match view {
            BodyView::Tolerant { import, body } => Some((import, body)),
            _ => None,
        })
    }
    /// Every body as the opened file holds it, whichever way it opened.
    pub fn views(&self) -> impl Iterator<Item = BodyView<'_>> + '_ {
        (0..self.opened.bodies().len()).filter_map(|i| self.opened.body(i))
    }
    /// How many lumps, shells, faces, edges and vertices the bodies have in
    /// all, in that order.
    pub fn counts(&self) -> [usize; 5] {
        let mut counts = [0; 5];
        for view in self.views() {
            let own = match view {
                BodyView::Tolerant { import, body } => {
                    let body = import.bodies()[body].counts();
                    [1, body.shells, body.faces, body.edges, body.vertices]
                }
                BodyView::Numerical(body) => {
                    let body = body.counts();
                    [
                        body.lumps,
                        body.shells,
                        body.faces,
                        body.edges,
                        body.vertices,
                    ]
                }
                BodyView::Certified { model, body } => {
                    let body = model.counts(body);
                    [
                        body.lumps,
                        body.shells,
                        body.faces,
                        body.edges,
                        body.vertices,
                    ]
                }
                BodyView::Surfaces { .. } => continue,
            };
            for (sum, own) in counts.iter_mut().zip(own) {
                *sum += own;
            }
        }
        counts
    }
    /// The names of the edges of every body that is not exact.
    pub fn edge_names(&self) -> impl Iterator<Item = String> + '_ {
        self.views().flat_map(|view| -> Vec<String> {
            match view {
                BodyView::Tolerant { import, body } => {
                    let edges = import.bodies()[body].definition().edges();
                    edges.iter().map(|edge| edge.name.clone()).collect()
                }
                BodyView::Numerical(body) => {
                    let edges = &body.definition().edges;
                    edges.iter().map(|edge| edge.key.clone()).collect()
                }
                BodyView::Certified { .. } | BodyView::Surfaces { .. } => Vec::new(),
            }
        })
    }
    /// The STEP file the result was written to and opened from. `None` for an
    /// import that no later step has changed.
    pub fn step_bytes(&self) -> Option<&[u8]> {
        self.step.as_deref().map(Vec::as_slice)
    }
}

/// A body with stored tolerances, as later steps read it.
#[derive(Clone)]
pub(super) struct Edited {
    solid: Arc<EditSolid>,
    /// The opened file, while the body is still that file's own.
    source: Option<Arc<OpenedStep>>,
}

pub(super) fn from_edit(mut refusal: Refusal, step: &Step) -> Refusal {
    if refusal.undecided().is_none() && refusal.code.starts_with("tolerant.") {
        refusal.detail = format!("{}: {}", step.op.name(), refusal.detail);
    }
    refusal
}

fn number(value: &Real, dec: &mut Decider) -> Result<f64, Refusal> {
    Ok(dec.enclose_budgeted_at(value, 128)?.mid().to_f64_nearest())
}

fn rows(map: &Isometry, dec: &mut Decider) -> Result<([[f64; 3]; 3], [f64; 3]), Refusal> {
    let mut rows = [[0.0; 3]; 3];
    for (row, exact) in rows.iter_mut().zip(map.matrix()) {
        for (value, exact) in row.iter_mut().zip(exact) {
            *value = number(exact, dec)?;
        }
    }
    let t = &map.translation;
    let shift = [number(&t.x, dec)?, number(&t.y, dec)?, number(&t.z, dec)?];
    Ok((rows, shift))
}

/// A length that every point of a body is within of the origin.
fn reach(solid: &EditSolid, dec: &mut Decider) -> Result<Rational, Refusal> {
    let far = solid
        .bounds(dec)?
        .into_iter()
        .flatten()
        .map(|x| x.abs().ceil());
    Rational::from_f64_exact(far.sum::<f64>())
        .ok_or_else(|| Refusal::new("tolerant.open", "the body has no bounds"))
}

impl numerical_fillet::Context {
    /// A context that takes the parts in `opened` as they were opened, for the part of
    /// that name.
    pub(super) fn with_opened(name: &str, opened: &OpenedFiles) -> Self {
        Self {
            name: name.to_owned(),
            opened: opened.clone(),
            ..Self::default()
        }
    }

    pub(super) fn has_edited(&self, step: &StepId) -> bool {
        self.edits.contains_key(step)
    }

    /// The body of an earlier step as a solid with tolerances.
    fn solid_of(
        &mut self,
        id: &StepId,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<Arc<EditSolid>, Refusal> {
        if let Some(found) = self.edits.get(id) {
            return Ok(Arc::clone(&found.solid));
        }
        if let Some(source) = self.bodies.get(id) {
            let origins = |face: &str| source.face_origins().get(face).cloned().unwrap_or_default();
            let solid = EditSolid::of_numerical(source.body(), &origins, dec)?;
            return Ok(Arc::new(solid.named(&self.name)));
        }
        let solid = EditSolid::of_model(model, bodies[id].body, dec)?;
        Ok(Arc::new(solid.named(&self.name)))
    }

    fn keep(&mut self, step: &Step, solid: EditSolid) {
        self.edits.insert(
            step.id.clone(),
            Edited {
                solid: Arc::new(solid),
                source: None,
            },
        );
    }

    /// Builds a step on a part that is not exact. False hands the step on: it
    /// reads no such part, or has no construction here.
    pub(super) fn tolerant_step(
        &mut self,
        recipe: &Recipe,
        step: &Step,
        inputs: &step::Inputs<'_>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let bodies = inputs.bodies;
        if let Operation::ImportStep {
            file,
            source_solid,
            pose,
            ..
        } = &step.op
        {
            let Some(opened) = self.opened.get(&file.sha256).cloned() else {
                return Ok(false);
            };
            return self
                .import(step, &opened, source_solid.as_deref(), pose, dec)
                .map_err(|refusal| from_edit(refusal, step));
        }
        let reads_edited = step
            .op
            .inputs()
            .iter()
            .any(|(id, _)| self.edits.contains_key(*id));
        // A body with tolerances from the numerical checks is such a solid
        // too, whatever step made it: a form, a bend, a fitted corner. Only
        // what follows a numerical fillet has older constructions of its own, and
        // none of them is a wall or an offset.
        let reads_held = step.op.inputs().iter().any(|(id, _)| self.has(id));
        let older = match &step.op {
            Operation::Boolean { kind, target, tool } => {
                // It unites one lump at a time.
                let row = bodies
                    .get(tool)
                    .is_some_and(|tool| model.body(tool.body).lumps.len() > 1);
                *kind != BooleanKind::Intersect
                    && !(row && *kind == BooleanKind::Union)
                    && !self.has(tool)
                    && !self.has_fitted_corner(target)
                    && self.continues_fillet(target, recipe)
            }
            Operation::Fillet { body, .. } | Operation::Chamfer { body, .. } => {
                self.continues_fillet(body, recipe)
            }
            _ => false,
        };
        if !reads_edited && (!reads_held || older) {
            return Ok(false);
        }
        self.edited_step(step, inputs, model, dec)
            .map_err(|refusal| from_edit(refusal, step))
    }

    /// Takes an opened part. A part with an exact model is left to the exact
    /// importer.
    fn import(
        &mut self,
        step: &Step,
        opened: &Arc<OpenedStep>,
        only: Option<&str>,
        pose: &catallax_recipe::Pose,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let chosen: Vec<usize> = opened
            .source()
            .bodies()
            .iter()
            .enumerate()
            .filter(|(_, body)| only.is_none_or(|name| name == body.name()))
            .map(|(i, _)| i)
            .collect();
        if chosen.is_empty() {
            return Err(Refusal::new(
                "import.source-solid",
                "the file has no solid of that name",
            ));
        }
        if chosen
            .iter()
            .all(|i| matches!(opened.body(*i), Some(BodyView::Certified { .. })))
        {
            return Ok(false);
        }
        self.take(step, opened, only, pose, dec)
    }

    /// Takes an opened part as a solid with a tolerance, exact or not.
    fn take(
        &mut self,
        step: &Step,
        opened: &Arc<OpenedStep>,
        only: Option<&str>,
        pose: &catallax_recipe::Pose,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let map = crate::profile::placement(pose, dec)?;
        let still = map.same_motion(&catallax_shapes::Pose::identity(), dec)?;
        let whole = still
            && (opened.source().bodies().iter())
                .all(|body| only.is_none_or(|name| name == body.name()));
        let mut solid = EditSolid::of_opened(opened, &step.id, only, dec)?.named(&self.name);
        if !still {
            let (rows, shift) = rows(&Isometry::from(&map), dec)?;
            solid = solid.placed(rows, shift, &Origin::clone);
        }
        self.edits.insert(
            step.id.clone(),
            Edited {
                solid: Arc::new(solid),
                source: whole.then(|| Arc::clone(opened)),
            },
        );
        Ok(true)
    }

    /// Whether a step that the construction within a tolerance has works on a
    /// body that came from a file the caller has opened, by way of any steps.
    pub(super) fn goes_on_from_file(&self, step: &Step, recipe: &Recipe) -> bool {
        if let Operation::ImportStep { file, .. } = &step.op {
            return self.opened.contains_key(&file.sha256);
        }
        let inputs = step.op.inputs();
        if self.opened.is_empty()
            || inputs.iter().any(|(id, _)| self.edits.contains_key(*id))
            || !matches!(
                step.op,
                Operation::Boolean { .. }
                    | Operation::Hole { .. }
                    | Operation::Fillet { .. }
                    | Operation::Chamfer { .. }
                    | Operation::Pattern { .. }
                    | Operation::Mirror { .. }
                    | Operation::Shell { .. }
                    | Operation::Offset { .. }
                    | Operation::Draft { .. }
                    | Operation::Split { .. }
                    | Operation::ExtrudeTo { .. }
            )
        {
            return false;
        }
        let mut wanted: Vec<&StepId> = step.op.inputs().iter().map(|(id, _)| *id).collect();
        for earlier in recipe.steps.iter().rev() {
            if !wanted.contains(&&earlier.id) {
                continue;
            }
            if let Operation::ImportStep { file, .. } = &earlier.op
                && self.opened.contains_key(&file.sha256)
            {
                return true;
            }
            wanted.extend(earlier.op.inputs().iter().map(|(id, _)| *id));
        }
        false
    }

    pub(super) fn edited_step(
        &mut self,
        step: &Step,
        inputs: &step::Inputs<'_>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let (bodies, angles) = (inputs.bodies, inputs.angles);
        self.tried = Some(step.id.clone());
        let built = match &step.op {
            // A part that opened exact and that the exact importer has no answer
            // for is a solid like any other.
            Operation::ImportStep {
                file,
                source_solid,
                pose,
                ..
            } => {
                let Some(opened) = self.opened.get(&file.sha256).cloned() else {
                    return Ok(false);
                };
                return self.take(step, &opened, source_solid.as_deref(), pose, dec);
            }
            Operation::Boolean { kind, target, tool } => {
                let a = self.solid_of(target, bodies, model, dec)?;
                let b = self.solid_of(tool, bodies, model, dec)?;
                let kind = match kind {
                    BooleanKind::Union => edit::BooleanKind::Unite,
                    BooleanKind::Subtract => edit::BooleanKind::Subtract,
                    BooleanKind::Intersect => edit::BooleanKind::Intersect,
                };
                a.boolean(&b, kind, dec)?
            }
            Operation::Hole {
                target,
                at,
                diameter,
                depth,
                tip,
                head,
            } => {
                let mut solid = self.solid_of(target, bodies, model, dec)?;
                crate::hole::validate(diameter.value(), depth, tip, head.as_ref())?;
                // Every hole starts on the body the step was given.
                let given = Arc::clone(&solid);
                for placement in at {
                    let [point, axis] = [&placement.point.0, &placement.direction.0]
                        .map(|v| v.each_ref().map(|x| x.value().to_f64_nearest()));
                    // As far as the farthest corner of the body's box, from
                    // wherever the hole starts.
                    let [low, high] = solid.bounds(dec)?;
                    let reach = (0..3)
                        .map(|i| (low[i] - point[i]).abs().max((high[i] - point[i]).abs()))
                        .sum::<f64>();
                    let mouth = mouth(diameter, head.as_ref());
                    let origin = |part| Origin {
                        step: step.id.clone(),
                        role: Role::Hole {
                            at: placement.id.clone(),
                            part,
                        },
                    };
                    let start = given.hole_start(point, axis, mouth, dec)?;
                    let above = match start {
                        HoleStart::Beyond | HoleStart::Behind { .. } => 1.1 * reach,
                        HoleStart::Height(height) => height,
                        HoleStart::Flush { point: on, normal } => {
                            let along = |v: [f64; 3]| (0..3).map(|i| v[i] * normal[i]).sum::<f64>();
                            along(on) - along(point)
                        }
                    };
                    let bands = bands(
                        diameter,
                        depth,
                        tip,
                        head.as_ref(),
                        [above, 1.1 * reach],
                        &origin,
                    );
                    let flat = match start {
                        HoleStart::Height(_) | HoleStart::Flush { .. } => {
                            vec![origin(HolePart::Start)]
                        }
                        _ => Vec::new(),
                    };
                    let mut drill =
                        EditSolid::drill(point, axis, &bands, &flat).ok_or_else(|| {
                            Refusal::new(
                                "hole.zero-direction",
                                "drilling direction must not be zero",
                            )
                        })?;
                    if let HoleStart::Behind { point: on, normal } = start {
                        let room = [2.0 * mouth + 1.0, 1.2 * reach + 1.0];
                        let flat = [origin(HolePart::Start)];
                        drill = drill.drill_behind(point, axis, [on, normal], room, &flat, dec)?;
                    }
                    let mut cut = solid.boolean(&drill, edit::BooleanKind::Subtract, dec)?;
                    // One wall runs above the placement point and below it.
                    // It keeps the names of the parts it has.
                    let names = [HolePart::Entry, HolePart::Wall].map(|part| Origin {
                        step: step.id.clone(),
                        role: Role::Hole {
                            at: placement.id.clone(),
                            part,
                        },
                    });
                    cut.name_sides(point, axis, &names);
                    solid = Arc::new(cut);
                }
                Arc::unwrap_or_clone(solid)
            }
            Operation::Fillet {
                body,
                edges,
                radius,
                overflow,
                corner,
                ..
            } => {
                if !numerical_fillet::rolls(overflow.as_ref(), *corner) {
                    return Err(numerical_fillet::closure_refusal());
                }
                let solid = self.solid_of(body, bodies, model, dec)?;
                let size = edit::Blend::Round(radius.value().to_f64_nearest());
                solid.blend(edges, size, false, &step.id, dec)?
            }
            Operation::Chamfer {
                body,
                edges,
                distance,
                other_distance,
            } => {
                let solid = self.solid_of(body, bodies, model, dec)?;
                let first = distance.value().to_f64_nearest();
                let second = other_distance
                    .as_ref()
                    .map_or(first, |d| d.value().to_f64_nearest());
                let size = edit::Blend::Bevel([first, second]);
                solid.blend(edges, size, other_distance.is_some(), &step.id, dec)?
            }
            Operation::Pattern { body, layout } => {
                crate::pattern_placement(layout, 0, angles, dec)?;
                let source = self.solid_of(body, bodies, model, dec)?;
                let mut copies = Vec::new();
                for instance in 1..layout.count() {
                    let map = crate::pattern_placement(layout, instance, angles, dec)?;
                    let (rows, shift) = rows(&map, dec)?;
                    copies.push(source.placed(rows, shift, &|origin| {
                        crate::copy_origin(&step.id, instance, origin)
                    }));
                }
                // The whole row is judged once, against every copy.
                source.joined_all(&copies, dec)?
            }
            Operation::Shell {
                body,
                open,
                thickness,
            } => {
                let source = self.solid_of(body, bodies, model, dec)?;
                source.shell(open, thickness.value().to_f64_nearest(), &step.id, dec)?
            }
            Operation::Offset { body, distance } => {
                let source = self.solid_of(body, bodies, model, dec)?;
                source.offset(distance.value().to_f64_nearest(), &step.id, dec)?
            }
            Operation::Draft {
                body,
                faces,
                pull,
                neutral,
                angle,
                keep_regions,
            } => {
                let source = self.solid_of(body, bodies, model, dec)?;
                let place = |v: &[catallax_recipe::Number; 3]| {
                    v.each_ref().map(|x| x.value().to_f64_nearest())
                };
                let draft = edit::Draft {
                    pull: place(&pull.0),
                    neutral: [place(&neutral.point.0), place(&neutral.normal.0)],
                    degrees: angle.value().to_f64_nearest(),
                };
                let keep = keep_regions
                    .as_ref()
                    .map(|points| points.iter().map(|p| place(&p.0)).collect::<Vec<_>>());
                source.draft(faces, &draft, keep.as_deref(), dec)?
            }
            Operation::Mirror {
                body,
                plane,
                keep_original,
            } => {
                let source = self.solid_of(body, bodies, model, dec)?;
                let map = crate::mirror_placement(plane)?;
                let (rows, shift) = rows(&map, dec)?;
                let copy = source.placed(rows, shift, &|origin| {
                    crate::copy_origin(&step.id, 1, origin)
                });
                if *keep_original {
                    source.joined(&copy, dec)?
                } else {
                    copy
                }
            }
            Operation::Split {
                target,
                plane,
                path,
                direction,
                keep,
            } => {
                let source = self.solid_of(target, bodies, model, dec)?;
                let above = *keep == catallax_recipe::SplitSide::Above;
                let cut = Origin {
                    step: step.id.clone(),
                    role: Role::Cut,
                };
                match (plane, path, direction) {
                    (Some(plane), None, None) => {
                        let place = crate::profile::placement(plane, dec)?;
                        let (rows, point) = rows(&Isometry::from(&place), dec)?;
                        let normal = rows.map(|row| row[2]);
                        source.split_by_plane(point, normal, above, &[cut], dec)?
                    }
                    (None, Some(path), Some(direction)) => {
                        let path = inputs.paths.get(path).ok_or_else(|| {
                            Refusal::new(
                                "features.split-path",
                                "the path is one only the numerical sweep evaluator builds",
                            )
                        })?;
                        // The sheet is a tool and no part of the model.
                        let mut own = Model::default();
                        let sheet = crate::surface_tools::swept_sheet(
                            &mut own,
                            path,
                            &step::vector(direction),
                            &reach(&source, dec)?,
                            &[cut],
                            dec,
                        )?
                        .ok_or_else(|| {
                            Refusal::new(
                                "features.split-side",
                                "an empty path sweeps no sheet, so no side of it is defined",
                            )
                        })?;
                        let sheet = EditSheet::of_model(&own, sheet, dec)?;
                        source.split_by_sheet(&sheet, above, dec)?
                    }
                    _ => return Ok(false),
                }
            }
            Operation::ExtrudeTo {
                target,
                profile,
                direction,
                limit,
            } => {
                let source = self.solid_of(target, bodies, model, dec)?;
                let reach = reach(&source, dec)?;
                // The profile's own body is a tool and no part of the model.
                let mut own = Model::default();
                let (sweep, way) = crate::end_condition::face::swept_past(
                    &mut own,
                    &inputs.profiles[profile],
                    direction.as_ref(),
                    &reach,
                    &step.id,
                    dec,
                )?;
                let sweep = EditSolid::of_model(&own, sweep, dec)?;
                let mut along = [0.0; 3];
                for (value, exact) in along.iter_mut().zip([&way.x, &way.y, &way.z]) {
                    *value = exact.to_f64_nearest();
                }
                let end = Origin {
                    step: step.id.clone(),
                    role: Role::End,
                };
                source.sweep_up_to(limit, &sweep, along, &[end], dec)?
            }
            _ => return Ok(false),
        };
        self.keep(step, built);
        Ok(true)
    }

    /// The recipe's result, where it is a body with stored tolerances.
    pub(super) fn published(
        &mut self,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<Option<TolerantEvaluation>, Refusal> {
        let Some(edited) = self.edits.remove(&recipe.result) else {
            return Ok(None);
        };
        let recipe = Arc::new(recipe.clone());
        if let Some(opened) = edited.source {
            // Each face of the file by its own name. A face the opening joined
            // from several of the file's, as a ball written in parts, has the
            // names of all of them, and each is a face of the file.
            let origins = edited
                .solid
                .origins()
                .flatten()
                .filter_map(|origin| match &origin.role {
                    Role::Imported { key } => Some((key.clone(), vec![origin.clone()])),
                    _ => None,
                })
                .collect();
            return Ok(Some(TolerantEvaluation {
                recipe,
                opened,
                origins,
                tolerance_mm: Rational::from_f64_exact(edited.solid.tolerance_mm())
                    .unwrap_or_else(Rational::zero),
                touches: Vec::new(),
                step: None,
            }));
        }
        let published = edited.solid.publish(dec)?;
        Ok(Some(TolerantEvaluation {
            recipe,
            opened: published.opened,
            origins: published.origins,
            tolerance_mm: published.tolerance_mm,
            touches: published.touches,
            step: Some(Arc::new(published.bytes)),
        }))
    }
}

/// The radius of a hole at its placement point.
fn mouth(diameter: &catallax_recipe::Number, head: Option<&HoleHead>) -> f64 {
    let widest = match head {
        Some(HoleHead::Counterbore { diameter, .. } | HoleHead::Countersink { diameter, .. }) => {
            diameter
        }
        None => diameter,
    };
    0.5 * widest.value().to_f64_nearest()
}

/// A hole's tool as bands about its axis, from its start down (RECIPE.md
/// section 4.3). `above` is how far it goes above the placement point, and
/// `far` is past every part of the body below it.
fn bands(
    diameter: &catallax_recipe::Number,
    depth: &HoleDepth,
    tip: &HoleTip,
    head: Option<&HoleHead>,
    [above, far]: [f64; 2],
    origin: &dyn Fn(HolePart) -> Origin,
) -> Vec<DrillBand> {
    let size = |n: &catallax_recipe::Number| n.value().to_f64_nearest();
    // The radius a full angle gains over a unit of depth.
    let slope = |angle: &catallax_recipe::Number| libm::tan(0.5 * size(angle).to_radians());
    let r = 0.5 * size(diameter);
    let bottom = match depth {
        HoleDepth::Through => far,
        HoleDepth::Blind(h) => size(h),
    };
    let entry = mouth(diameter, head);
    let band = |depth, radius, part| DrillBand {
        depth,
        radius,
        wall: vec![origin(part)],
        end: Vec::new(),
    };
    let mut bands = vec![band([-above, 0.0], [entry, entry], HolePart::Entry)];
    let mut at = 0.0;
    if let Some(head) = head {
        let (whole, narrows, part) = match head {
            HoleHead::Counterbore { depth, .. } => (size(depth), 0.0, HolePart::CounterboreWall),
            HoleHead::Countersink { angle, .. } => {
                let narrows = slope(angle);
                ((entry - r) / narrows, narrows, HolePart::Countersink)
            }
        };
        at = whole.min(bottom);
        let mut head = band([0.0, at], [entry, entry - at * narrows], part);
        if narrows <= 0.0 && whole <= bottom {
            head.end = vec![origin(HolePart::CounterboreFloor)];
        }
        bands.push(head);
    }
    if bottom > at {
        if head.is_none() {
            // One cylinder above the placement point and below it.
            bands[0].depth[1] = bottom;
            bands[0].wall.push(origin(HolePart::Wall));
        } else {
            bands.push(band([at, bottom], [r, r], HolePart::Wall));
        }
    }
    if matches!(depth, HoleDepth::Blind(_)) {
        let last = bands.last_mut().expect("a band");
        match tip {
            HoleTip::Flat => last.end = vec![origin(HolePart::Floor)],
            HoleTip::Cone(angle) => {
                if last.radius[1] > r {
                    last.end = vec![origin(HolePart::Floor)];
                }
                bands.push(band(
                    [bottom, bottom + r / slope(angle)],
                    [r, 0.0],
                    HolePart::Tip,
                ));
            }
        }
    }
    // A start this near the placement point is at it: no band is that short.
    if above.abs() <= 1e-6 && bands[0].depth[1] <= 0.0 {
        bands.remove(0);
        bands[0].depth[0] = -above;
    }
    bands
}
