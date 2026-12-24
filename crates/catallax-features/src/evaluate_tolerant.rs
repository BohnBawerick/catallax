//! Continues a recipe from an imported part that is not exact.
//!
//! The steps here read and make a [`EditSolid`]: a closed solid in binary64
//! with the tolerance stored on its entities. A part's own numerical body is
//! tried first where a construction for one exists, and this path takes what
//! that refuses.

use super::*;
use crate::boolean_tolerant::blend::Edit;
use catallax_import::tolerant::{
    edit::{self, DrillBand, EditSolid},
    opened::{BodyView, OpenedStep},
};
use catallax_recipe::{Origin, Step};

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
        if let Some((opened, only)) = self.parts.get(id) {
            // The part's own file holds surfaces its numerical body refits.
            return EditSolid::of_opened(opened, id, only.as_deref(), dec).map(Arc::new);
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

    /// Builds a step on a part that is not exact. `None` hands the step on:
    /// it reads no such part.
    pub(super) fn tolerant_step(
        &mut self,
        recipe: &Recipe,
        step: &Step,
        profiles: &OrdMap<StepId, Profile>,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &mut Model,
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
                .import(step, &opened, source_solid.as_deref(), pose, recipe, dec)
                .map_err(|refusal| from_edit(refusal, step));
        }
        let mut reads = step.op.inputs().into_iter().map(|(id, _)| id);
        if !reads.clone().any(|id| self.edits.contains_key(id)) {
            if !reads.any(|id| self.imported.contains(id)) {
                return Ok(false);
            }
            // The numerical constructions first. A refusal of theirs returns
            // what it charged, and this path takes the step.
            let built = catallax_numbers::refund_on_refusal(|| -> Result<bool, Refusal> {
                let built = self.numerical_step(recipe, step, bodies, model, dec)?;
                // A later step must be able to go on from it here.
                if built {
                    self.solid_of(&step.id, bodies, model, dec)?;
                }
                Ok(built)
            });
            match built {
                Ok(true) => {
                    self.imported.insert(step.id.clone());
                    return Ok(true);
                }
                Err(refusal) if refusal.code == "numbers.deadline" => return Err(refusal),
                Ok(false) | Err(_) => {
                    self.bodies.remove(&step.id);
                }
            }
        }
        self.edited_step(recipe, step, profiles, bodies, model, dec)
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
        recipe: &Recipe,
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
        if whole
            && let [index] = chosen[..]
            && let Some(BodyView::Numerical(body)) = opened.body(index)
        {
            // The numerical constructions read the admitted body itself.
            let origins = body
                .definition()
                .faces
                .iter()
                .map(|face| {
                    (
                        face.key.clone(),
                        vec![Origin {
                            step: step.id.clone(),
                            role: Role::Imported {
                                key: face.key.clone(),
                            },
                        }],
                    )
                })
                .collect();
            self.bodies.insert(
                step.id.clone(),
                Arc::new(NumericalFilletEvaluation::imported(
                    recipe,
                    body.clone(),
                    origins,
                )),
            );
            self.imported.insert(step.id.clone());
            self.parts
                .insert(step.id.clone(), (Arc::clone(opened), only.map(str::to_owned)));
            return Ok(true);
        }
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

    /// The constructions for a numerical body, on an import's own.
    fn numerical_step(
        &mut self,
        recipe: &Recipe,
        step: &Step,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        match &step.op {
            Operation::Hole {
                target,
                at,
                diameter,
                depth,
                tip,
                head,
            } if self.has(target) => {
                self.hole(
                    target,
                    at,
                    diameter.value(),
                    depth,
                    tip,
                    head.as_ref(),
                    &step.id,
                    recipe,
                    dec,
                )?;
                Ok(true)
            }
            Operation::Boolean { kind, target, tool }
                if matches!(kind, BooleanKind::Subtract | BooleanKind::Union)
                    && self.has(target)
                    && bodies.contains_key(tool) =>
            {
                self.boolean(model, target, bodies[tool].body, *kind, &step.id, recipe, dec)?;
                Ok(true)
            }
            Operation::Fillet {
                body,
                edges,
                radius,
                overflow,
                corner,
                ..
            } if self.has(body) && numerical_fillet::rolls(overflow.as_ref(), *corner) => {
                let curvature = *corner == Some(catallax_recipe::FilletCorner::Curvature);
                self.blend(
                    body,
                    edges,
                    &Edit::Fillet(radius.value()),
                    curvature,
                    &step.id,
                    recipe,
                    dec,
                )?;
                Ok(true)
            }
            Operation::Chamfer {
                body,
                edges,
                distance,
                other_distance,
            } if self.has(body) => {
                let edit = Edit::Chamfer {
                    distances: [
                        distance.value(),
                        other_distance.as_ref().unwrap_or(distance).value(),
                    ],
                    ordered: other_distance.is_some(),
                };
                self.blend(body, edges, &edit, false, &step.id, recipe, dec)?;
                Ok(true)
            }
            _ => Ok(false),
        }
    }

    fn edited_step(
        &mut self,
        recipe: &Recipe,
        step: &Step,
        profiles: &OrdMap<StepId, Profile>,
        bodies: &OrdMap<StepId, BodyValue>,
        model: &mut Model,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let _ = (recipe, profiles);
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
                    let reach = low
                        .iter()
                        .zip(&high)
                        .map(|(a, b)| a.abs().max(b.abs()))
                        .sum::<f64>();
                    let bound = Rational::from_f64_exact(reach.ceil() + 1.0)
                        .unwrap_or_else(Rational::one);
                    let tool = crate::hole::HoleTool::new(
                        placement,
                        diameter.value(),
                        depth,
                        tip,
                        head.as_ref(),
                        &bound,
                        dec,
                    )?;
                    let drill = drill(&tool, &placement.id, &step.id, dec)?;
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

/// A hole's tool as a solid.
fn drill(
    tool: &crate::hole::HoleTool,
    at: &catallax_recipe::ElementId,
    step: &StepId,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let origin = |part: &catallax_recipe::HolePart| Origin {
        step: step.clone(),
        role: Role::Hole {
            at: at.clone(),
            part: *part,
        },
    };
    let mut bands: Vec<DrillBand> = Vec::new();
    for band in &tool.bands {
        let wall = vec![origin(&band.part)];
        let depth = [number(&band.depth[0], dec)?, number(&band.depth[1], dec)?];
        let radius = [number(&band.radius[0], dec)?, number(&band.radius[1], dec)?];
        // The part of a plain wall above the placement point is the same
        // cylinder as the part below.
        if let Some(last) = bands.last_mut()
            && last.end.is_empty()
            && [last.radius[0], last.radius[1], radius[1]]
                .iter()
                .all(|r| (r - radius[0]).abs() < 1e-12)
        {
            last.depth[1] = depth[1];
            last.wall.extend(wall);
            last.end = band.end.iter().map(origin).collect();
            continue;
        }
        bands.push(DrillBand {
            depth,
            radius,
            wall,
            end: band.end.iter().map(origin).collect(),
        });
    }
    let point = [
        number(&tool.point.x, dec)?,
        number(&tool.point.y, dec)?,
        number(&tool.point.z, dec)?,
    ];
    let vector = |v: &catallax_shapes::Vector3, dec: &mut Decider| {
        Ok::<_, Refusal>([number(&v.x, dec)?, number(&v.y, dec)?, number(&v.z, dec)?])
    };
    EditSolid::drill(
        point,
        vector(&tool.axis, dec)?,
        vector(&tool.reference, dec)?,
        &bands,
    )
    .ok_or_else(|| Refusal::new("hole.zero-direction", "the drill has no axis"))
}
