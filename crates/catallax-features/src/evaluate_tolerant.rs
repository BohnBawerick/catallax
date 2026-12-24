//! Continues a recipe from an imported part that is not exact.
//!
//! The steps here read and make a [`EditSolid`]: a closed solid in binary64
//! with the tolerance stored on its entities.

use super::*;
use catallax_import::tolerant::{
    edit::{self, DrillBand, EditSolid},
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
    /// The names of the body's edges in the opened file.
    pub fn edge_names(&self) -> impl Iterator<Item = String> + '_ {
        (0..self.opened.bodies().len())
            .filter_map(|i| match self.opened.body(i) {
                Some(BodyView::Tolerant { import, body }) => {
                    Some(import.bodies()[body].definition().edges())
                }
                _ => None,
            })
            .flatten()
            .map(|edge| edge.name.clone())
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

fn from_edit(mut refusal: Refusal, step: &Step) -> Refusal {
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

impl numerical_fillet::Context {
    /// A context that takes the parts in `opened` as they were opened.
    pub(super) fn with_opened(opened: &OpenedFiles) -> Self {
        Self {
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
            return EditSolid::of_numerical(source.body(), &origins, dec).map(Arc::new);
        }
        EditSolid::of_model(model, bodies[id].body, dec).map(Arc::new)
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
        step: &Step,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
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
        // The tools of a hole, and any tool against a fitted corner, are cut
        // by the one Boolean that knows contact and every surface kind.
        let cut_here = match &step.op {
            Operation::Hole { target, .. } => self.has(target),
            Operation::Boolean { kind, target, .. } => {
                *kind != BooleanKind::Intersect && self.has_fitted_corner(target)
            }
            _ => false,
        };
        if !reads_edited && !cut_here {
            return Ok(false);
        }
        self.edited_step(step, bodies, model, dec)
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
        let map = crate::profile::placement(pose, dec)?;
        let still = map.same_motion(&catallax_shapes::Pose::identity(), dec)?;
        let whole = still && chosen.len() == opened.bodies().len();
        let mut solid = EditSolid::of_opened(opened, &step.id, only, dec)?;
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

    fn edited_step(
        &mut self,
        step: &Step,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let built = match &step.op {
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
                for placement in at {
                    let [low, high] = solid.bounds(dec)?;
                    let reach: f64 = low
                        .iter()
                        .zip(&high)
                        .map(|(a, b)| a.abs().max(b.abs()))
                        .sum();
                    let reach = Rational::from_f64_exact(reach).ok_or_else(|| {
                        Refusal::new("tolerant.geometry", "the body has no finite size")
                    })?;
                    let sizes = [diameter.value(), &reach];
                    let drill = drill(placement, sizes, depth, tip, head.as_ref(), &step.id, dec)?;
                    solid = Arc::new(solid.boolean(&drill, edit::BooleanKind::Subtract, dec)?);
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
                crate::pattern_placement(layout, 0, dec)?;
                let source = self.solid_of(body, bodies, model, dec)?;
                let mut all = EditSolid::clone(&source);
                for instance in 1..layout.count() {
                    let map = crate::pattern_placement(layout, instance, dec)?;
                    let (rows, shift) = rows(&map, dec)?;
                    let copy = source.placed(rows, shift, &|origin| {
                        crate::copy_origin(&step.id, instance, origin)
                    });
                    all = all.joined(&copy, dec)?;
                }
                all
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
            let origins = edited
                .solid
                .origins()
                .filter_map(|origins| match origins {
                    [
                        Origin {
                            role: Role::Imported { key },
                            ..
                        },
                    ] => Some((key.clone(), origins.to_vec())),
                    _ => None,
                })
                .collect();
            return Ok(Some(TolerantEvaluation {
                recipe,
                opened,
                origins,
                tolerance_mm: Rational::from_f64_exact(edited.solid.tolerance_mm())
                    .unwrap_or_else(Rational::zero),
                step: None,
            }));
        }
        let published = edited.solid.publish(dec)?;
        Ok(Some(TolerantEvaluation {
            recipe,
            opened: Arc::new(published.opened),
            origins: published.origins,
            tolerance_mm: published.tolerance_mm,
            step: Some(Arc::new(published.bytes)),
        }))
    }
}

/// The drill of one placement, exactly where the recipe puts it: the shape
/// [`crate::hole::HoleTool`] compiles for every kind of target, read once in
/// binary64. `reach` is the size of the body about the origin.
fn drill(
    placement: &catallax_recipe::HolePlacement,
    [diameter, reach]: [&Rational; 2],
    depth: &HoleDepth,
    tip: &HoleTip,
    head: Option<&HoleHead>,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let tool = crate::hole::HoleTool::new(placement, diameter, depth, tip, head, reach, dec)?;
    let origin = |part: HolePart| Origin {
        step: step.clone(),
        role: Role::Hole {
            at: placement.id.clone(),
            part,
        },
    };
    let mut bands: Vec<DrillBand> = Vec::with_capacity(tool.bands.len());
    let mut before: Option<&crate::hole::HoleBand> = None;
    for band in &tool.bands {
        let [low, high] = [number(&band.depth[0], dec)?, number(&band.depth[1], dec)?];
        let end: Vec<Origin> = band.end.iter().copied().map(origin).collect();
        // Bands of one cylinder with no ledge between them are one wall.
        let goes_on = before.replace(band).is_some_and(|last| {
            last.end.is_empty()
                && last
                    .radius
                    .iter()
                    .chain([&band.radius[1]])
                    .all(|r| r.same_definition(&band.radius[0]))
        });
        match bands.last_mut() {
            Some(last) if goes_on => {
                last.depth[1] = high;
                last.wall.push(origin(band.part));
                last.end = end;
            }
            _ => bands.push(DrillBand {
                depth: [low, high],
                radius: [number(&band.radius[0], dec)?, number(&band.radius[1], dec)?],
                wall: vec![origin(band.part)],
                end,
            }),
        }
    }
    let p = &tool.point;
    let point = [number(&p.x, dec)?, number(&p.y, dec)?, number(&p.z, dec)?];
    let d = &tool.axis;
    let axis = [number(&d.x, dec)?, number(&d.y, dec)?, number(&d.z, dec)?];
    Ok(EditSolid::drill(point, axis, &bands).expect("a drill has bands of positive length"))
}
