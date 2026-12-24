//! Numerical fillet retention without an exact checkpoint or model conversion.

use super::tolerant::{OpenedFiles, TolerantEvaluation};
use catallax_import::tolerant::opened::OpenedStep;
use super::*;
use crate::boolean_tolerant::finite::{self, Provenance};
use catallax_recipe::{EdgeSelection, FilletCorner, FilletOverflow, Origin, Step};
use catallax_topology::{
    EdgeId, FaceId,
    numerical::{NumericalBody, NumericalOptions, tolerance},
};

/// Rule T1's floor for own fitted geometry built from an exact body: the
/// floor in the frame of the body's vertices.
fn exact_floor(model: &Model, body: BodyId, dec: &mut Decider) -> Result<Rational, Refusal> {
    let mut points = Vec::new();
    for vertex in model.vertices_of_body(body) {
        dec.charge_work(1)?;
        let p = model.geom().position(model.vertex(vertex).point);
        points.push([
            dec.enclose_budgeted_at(&p.x, 128)?.mid(),
            dec.enclose_budgeted_at(&p.y, 128)?.mid(),
            dec.enclose_budgeted_at(&p.z, 128)?.mid(),
        ]);
    }
    Ok(tolerance::BodyFrame::of_points(&points).floor_mm())
}

/// Rule T2's tightening near small features: the smallest distance between
/// two entities of `source` that share no topology, `L`, tightens the fit
/// target to `L/100` where that is under the target.
fn near_small_features(
    source: &NumericalBody,
    eps: &Rational,
    target: Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let reach = tolerance::fitted_feature_reach_mm(eps);
    let smallest = tolerance::features_within(source, &reach, dec)?
        .into_iter()
        .map(|pair| pair.distance_mm)
        .min();
    Ok(match smallest {
        Some(size) => tolerance::own_fitted(eps, Some(&size))
            .target_mm
            .min(target),
        None => target,
    })
}

/// An exact continuation checkpoint or a separately admitted numerical result.
#[derive(Clone, Debug)]
pub enum EvaluationOutcome {
    /// Every retained body and continuation state remains on the exact path.
    Exact(EvaluationCheckpoint),
    /// Scoped numerical checks, never an exact continuation checkpoint.
    Numerical(Arc<NumericalFilletEvaluation>),
    /// A recipe on an imported part that is not exact, built within the
    /// part's stored tolerances. It always states a tolerance.
    Tolerant(Arc<TolerantEvaluation>),
}

/// Immutable authored controls, numerical geometry and canonical face origins.
#[derive(Clone, Debug)]
pub struct NumericalFilletEvaluation {
    recipe: Arc<Recipe>,
    body: NumericalBody,
    origins: BTreeMap<String, Vec<Origin>>,
    deformation: Option<Arc<crate::deform::DeformBounds>>,
    provenance: Option<Arc<Provenance>>,
    offset: Option<Arc<crate::OffsetBounds>>,
}
impl NumericalFilletEvaluation {
    /// An imported part's own numerical body.
    pub(super) fn imported(
        recipe: &Recipe,
        body: NumericalBody,
        origins: BTreeMap<String, Vec<Origin>>,
    ) -> Self {
        Self {
            recipe: Arc::new(recipe.clone()),
            body,
            origins,
            deformation: None,
            provenance: None,
            offset: None,
        }
    }
    /// Numerical geometry, native trims, declared tolerance and edit history.
    pub fn body(&self) -> &NumericalBody {
        &self.body
    }
    /// Authored controls retained for replay and parameter edits.
    pub fn recipe(&self) -> &Recipe {
        &self.recipe
    }
    /// Canonical origins keyed by the numerical definition's stable face keys.
    pub fn face_origins(&self) -> &BTreeMap<String, Vec<Origin>> {
        &self.origins
    }
    /// Stored rolling construction, including its numerical spine and rails.
    /// The fit's sampled error is not a certificate for a section.
    pub fn rolling_strip(&self, face: &str) -> Option<&catallax_shapes::NumericalSplineFillet> {
        self.provenance.as_ref()?.strip(face)
    }
    /// What the refit proved, where this body is the result of a bend or a
    /// twist: for every face and edge, an upper bound on its distance from
    /// the exact warp of the source geometry.
    pub fn deform_bounds(&self) -> Option<&crate::deform::DeformBounds> {
        self.deformation.as_deref()
    }
    /// What the fit proved, where this body is a shell or an inward offset
    /// of a convex spline prism: for every fitted wall, an upper bound on its
    /// distance from the exact offset of its side at the same parameters.
    pub fn offset_bounds(&self) -> Option<&crate::OffsetBounds> {
        self.offset.as_deref()
    }
    /// Consumes the result into its admitted geometry, authored controls and origins.
    pub fn into_parts(self) -> (NumericalBody, Arc<Recipe>, BTreeMap<String, Vec<Origin>>) {
        (self.body, self.recipe, self.origins)
    }
}

#[derive(Default)]
pub(super) struct Context {
    pub(super) bodies: BTreeMap<StepId, Arc<NumericalFilletEvaluation>>,
    /// Bodies held as solids with stored tolerances (`tolerant`).
    pub(super) edits: BTreeMap<StepId, tolerant::Edited>,
    /// Steps in `bodies` that come from an imported part.
    pub(super) imported: BTreeSet<StepId>,
    /// The opened file behind each imported body in `bodies`, and the one
    /// solid of it the recipe names.
    pub(super) parts: BTreeMap<StepId, (Arc<OpenedStep>, Option<String>)>,
    /// Files the caller has already opened.
    pub(super) opened: tolerant::OpenedFiles,
}
impl Context {
    /// Refuses a step that reads a body with tolerant entities and is about
    /// to be built by the exact operations.
    ///
    /// Such a body never reaches the exact intersector (Checkpoint 2
    /// decisions, section 4.5). An operation goes on from one only through a
    /// construction of its own that decides against the tolerances. The
    /// step dispatcher handles those constructions before this guard.
    pub(super) fn exact_inputs(&self, step: &Step) -> Result<(), Refusal> {
        if self.bodies.is_empty() && self.edits.is_empty() {
            return Ok(());
        }
        if let Some((input, _)) = step
            .op
            .inputs()
            .into_iter()
            .find(|(id, _)| self.bodies.contains_key(*id) || self.has_edited(id))
        {
            return Err(Refusal::new(
                "features.tolerant-input",
                format!(
                    "operation {} reads body {input}, which has tolerant entities, and has no construction on such a body",
                    step.op.name()
                ),
            ));
        }
        Ok(())
    }

    /// Whether `step` built a body with tolerant entities.
    pub(super) fn has(&self, step: &StepId) -> bool {
        self.bodies.contains_key(step)
    }

    pub(super) fn has_fitted_corner(&self, id: &StepId) -> bool {
        self.bodies.get(id).is_some_and(|source| {
            source.body.definition().faces.iter().any(|face| {
                matches!(
                    face.surface,
                    catallax_shapes::Surface::BSpline(
                        catallax_shapes::SplineSupport::RationalAtlas(_)
                    )
                ) && source
                    .origins
                    .get(&face.key)
                    .into_iter()
                    .flatten()
                    .any(|origin| {
                        matches!(origin.role, Role::Corner { .. })
                            && face
                                .key
                                .strip_prefix(origin.step.as_str())
                                .is_some_and(|suffix| suffix.starts_with("/corner/"))
                            && source.recipe.steps.iter().any(|step| {
                                step.id == origin.step
                                    && matches!(
                                        step.op,
                                        Operation::FilletG2 { .. }
                                            | Operation::Fillet {
                                                corner: Some(FilletCorner::Curvature),
                                                ..
                                            }
                                    )
                            })
                    })
            })
        })
    }

    pub(super) fn continues_fillet(&self, target: &StepId, recipe: &Recipe) -> bool {
        if !self.has(target) {
            return false;
        }
        let mut ancestor = target;
        for step in recipe.steps.iter().rev() {
            if &step.id != ancestor {
                continue;
            }
            match &step.op {
                Operation::Fillet { .. } => return true,
                Operation::Hole { target, .. } | Operation::Boolean { target, .. } => {
                    ancestor = target
                }
                Operation::Chamfer { body, .. } => ancestor = body,
                _ => return false,
            }
        }
        false
    }

    /// Drills a hole in a body with tolerant entities (Checkpoint 2
    /// decisions, section 4.5: "a hole after a numerical fillet works").
    ///
    /// Each placement is a through hole of one radius, written into the
    /// body's definition and admitted again
    /// ([`crate::hole::through_tolerant`]). A blind hole, a head and a tool
    /// that is not square to the faces it crosses refuse by name.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn hole(
        &mut self,
        target: &StepId,
        at: &[catallax_recipe::HolePlacement],
        diameter: &Rational,
        depth: &catallax_recipe::HoleDepth,
        tip: &catallax_recipe::HoleTip,
        head: Option<&catallax_recipe::HoleHead>,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        crate::hole::validate(diameter, depth, tip, head)?;
        if !matches!(depth, catallax_recipe::HoleDepth::Through) || head.is_some() {
            return Err(Refusal::new(
                "hole.numerical-tool",
                "only a through hole with no head has a construction on a body with tolerant entities",
            ));
        }
        let source = Arc::clone(&self.bodies[target]);
        let mut body = source.body.clone();
        let mut origins = source.origins.clone();
        // The tool's bands are cut at a bound of the body about the origin.
        // A through hole is read along its whole axis, so the bound only
        // has to be a size: the largest vertex coordinate sum.
        let mut bound = Rational::zero();
        for vertex in &body.definition().vertices {
            let mut reach = Rational::zero();
            for value in &vertex.position {
                let size = value.abs();
                dec.reserve_exact_arithmetic(&reach, &size, false)?;
                reach = reach + size;
            }
            dec.reserve_uncounted_arithmetic(&bound, &reach, true)?;
            bound = bound.max(reach);
        }
        for placement in at {
            let tool =
                crate::hole::HoleTool::new(placement, diameter, depth, tip, head, &bound, dec)?;
            let key = format!("{step}/{}", placement.id);
            let drilled = crate::hole::through_tolerant::through(&body, &key, &tool, dec)?;
            for (wall, [low, high]) in drilled.walls {
                // The tool's bands meet at the placement point: the entry
                // above it and the wall below.
                let mut parts = Vec::new();
                if low.sign() == catallax_numbers::Sign::Negative {
                    parts.push(catallax_recipe::HolePart::Entry);
                }
                if high.sign() == catallax_numbers::Sign::Positive {
                    parts.push(catallax_recipe::HolePart::Wall);
                }
                origins.insert(
                    wall,
                    parts
                        .into_iter()
                        .map(|part| Origin {
                            step: step.clone(),
                            role: Role::Hole {
                                at: placement.id.clone(),
                                part,
                            },
                        })
                        .collect(),
                );
            }
            body = drilled.body;
        }
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body,
                origins,
                deformation: None,
                provenance: None,
                offset: None,
            }),
        );
        Ok(())
    }

    /// A fitted corner alone admits only this finite through cut. The
    /// general intersector still requires a rolling-fillet ancestor.
    ///
    /// The tool's cylindrical wall names the bore's walls. Its own surface is
    /// the bore's frame unless `frame` gives one: the wall of the stock
    /// cylinder that the tool's extrusion makes, on the axis at its lower end.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn cut_corner_cylinder(
        &mut self,
        model: &Model,
        target: &StepId,
        tool: BodyId,
        frame: Option<&catallax_shapes::Cylinder>,
        height: &Rational,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let source = &self.bodies[target];
        let (wall, cylinder) = model
            .faces_of_body(tool)
            .into_iter()
            .find_map(
                |face| match model.geom().surface(model.face(face).surface) {
                    catallax_shapes::Surface::Cylinder(c) => Some((face, c)),
                    _ => None,
                },
            )
            .expect("a circular bore tool has a cylindrical wall");
        let drilled = crate::hole::through_tolerant::subtract_cylinder(
            &source.body,
            step.as_str(),
            frame.unwrap_or(cylinder),
            height,
            dec,
        )?;
        if drilled.walls.is_empty() {
            return Err(Refusal::new(
                "hole.numerical-crossings",
                "the bore crosses no fitted faces",
            ));
        }
        let mut origins = source.origins.clone();
        for (key, _) in drilled.walls {
            origins.insert(key, model.face_origins(wall).to_vec());
        }
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body: drilled.body,
                origins,
                deformation: None,
                provenance: None,
                offset: None,
            }),
        );
        Ok(())
    }

    /// Subtracts an exact tool from a body with tolerant entities, or unites
    /// the two (Checkpoint 2 decisions, section 4.5: tolerant entities never
    /// reach the exact intersector).
    ///
    /// The construction is [`crate::boolean_tolerant`]. The tool is embedded
    /// one closed shell at a time, to rule T2's fit target in the source
    /// body's frame, so a patterned tool of several lumps is one operand.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn boolean(
        &mut self,
        model: &Model,
        target: &StepId,
        tool: BodyId,
        kind: catallax_recipe::BooleanKind,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let source = Arc::clone(&self.bodies[target]);
        let fit = tolerance::own_fitted(&source.body.tolerances().floor_mm, None).target_mm;
        let shells = crate::boolean_tolerant::tool_shells(model, tool, &fit, dec)?;
        let certified = if let Some(geometry) = source.provenance.as_deref()
            && let Some(hit) = finite::incidence(&source.body, geometry, model, tool, dec)
        {
            Some(finite::prepare(
                &source.body,
                geometry,
                model,
                tool,
                Some(hit),
                dec,
            )?)
        } else {
            None
        };
        let origins = |face: &str| source.origins.get(face).cloned().unwrap_or_default();
        let built = crate::boolean_tolerant::boolean(
            &source.body,
            &shells,
            kind,
            step.as_str(),
            &origins,
            certified.as_ref(),
            dec,
        )
        .or_else(|error| {
            // A fitted face may be disjoint. Let the ordinary walker exclude
            // it or finish the Boolean before asking for a finite section.
            if error.code == "boolean.tolerant-fitted-face"
                && certified.is_none()
                && let Some(source_geometry) = source.provenance.as_deref()
            {
                let certified =
                    finite::prepare(&source.body, source_geometry, model, tool, None, dec)?;
                return crate::boolean_tolerant::boolean(
                    &source.body,
                    &shells,
                    kind,
                    step.as_str(),
                    &origins,
                    Some(&certified),
                    dec,
                );
            }
            Err(error)
        })?;
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body: built.body,
                origins: built.origins,
                deformation: None,
                provenance: None,
                offset: None,
            }),
        );
        Ok(())
    }

    /// Rounds or bevels edges of a body with tolerant entities (Checkpoint 2
    /// decisions, section 4.5: tolerant entities never reach the exact
    /// intersector).
    ///
    /// See [`crate::boolean_tolerant::blend`] for the supported edges and ends.
    /// `curvature_corner` is a round's `"corner": "curvature"`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn blend(
        &mut self,
        target: &StepId,
        selection: &EdgeSelection,
        edit: &crate::boolean_tolerant::blend::Edit<'_>,
        curvature_corner: bool,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let source = Arc::clone(&self.bodies[target]);
        let built = crate::boolean_tolerant::blend::blend(
            &source.body,
            edit,
            selection,
            curvature_corner,
            step,
            &|face| source.origins.get(face).cloned().unwrap_or_default(),
            dec,
        )?;
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body: built.body,
                origins: built.origins,
                deformation: None,
                provenance: None,
                offset: None,
            }),
        );
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn fillet(
        &mut self,
        model: &Model,
        target: &BodyValue,
        selection: &EdgeSelection,
        rounding: Rounding<'_>,
        earlier: &[crate::fillet::FilletDefinition],
        step: &StepId,
        recipe: &Recipe,
        exact_refusal: Refusal,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let radius = &rounding.radius();
        let ball = matches!(rounding, Rounding::Ball { .. });
        // A refusal of the corner gates keeps its own code past the exact
        // builders' refusal: they know no curvature-continuous corner, so
        // what they refused first says nothing about it.
        let corner_gate = std::cell::Cell::new(false);
        let at_corner_gate = |refusal: Refusal| {
            corner_gate.set(true);
            refusal
        };
        let result = (|| {
            let legacy = recipe.format != catallax_recipe::FORMAT;
            let selected =
                crate::fillet_build::select(model, target.body, selection, legacy, earlier, dec)?;
            if selected.is_empty() {
                return Err(Refusal::new(
                    "features.numerical-fillet-selection",
                    "the selection contains no edges to round",
                ));
            }
            // A curvature corner changes nothing where no three selected
            // edges end at one vertex. Where exactly three do, the rounds
            // are fitted strips that pass into the corner's section, not
            // the ball's own. More than three have no construction.
            let curved = match rounding {
                Rounding::Ball {
                    corner: Some(FilletCorner::Curvature),
                    ..
                } => crate::fillet_build::curvature_corner(crate::fillet_build::most_at_a_vertex(model, &selected))
                    .map_err(at_corner_gate)?,
                _ => false,
            };
            let ball = ball && !curved;
            let faults = model.check(target.body);
            if !faults.is_empty() {
                return Err(Refusal::new(
                    "features.numerical-fillet-source",
                    format!("source topology is invalid: {faults:?}"),
                ));
            }
            // Rule T2 for own fitted geometry: the fitters aim at the
            // target, and every body admitted here takes the cap as its
            // class cap. The floor is rule T1's in the frame of the exact
            // body's vertices.
            let eps = exact_floor(model, target.body, dec)?;
            let fitted = tolerance::own_fitted(&eps, None);
            let cap = NumericalOptions {
                tolerance_mm: fitted.cap_mm.clone(),
                vertex_tolerance_mm: None,
            };
            let tolerance = fitted.target_mm.clone();
            // One edge between two retained spline faces keeps the
            // construction that was fitted and measured for it.
            if ball
                && let [edge] = selected.as_slice()
                && spline_faces(model, target.body, *edge)
            {
                let name = model.edge_name(target.body, *edge).ok_or_else(|| {
                    Refusal::new(
                        "features.numerical-fillet-name",
                        format!("selected edge {edge:?} has no canonical recipe name"),
                    )
                })?;
                let embedded = crate::numerical_embedding::definition_keeping_edges(
                    model,
                    target.body,
                    recipe.name.clone(),
                    &tolerance,
                    &BTreeSet::from([*edge]),
                    dec,
                )?;
                let source = catallax_topology::numerical::build_with_native_trims(
                    embedded.definition,
                    embedded.trims,
                    cap.clone(),
                    dec,
                )?;
                let tolerance = near_small_features(&source, &eps, tolerance, dec)?;
                let edge_key = format!("{edge:?}");
                let mut origins: BTreeMap<_, _> = model
                    .faces_of_body(target.body)
                    .into_iter()
                    .map(|face| (format!("{face:?}"), model.face_origins(face).to_vec()))
                    .collect();
                origins.insert(
                    format!("{step}/blend/{edge_key}"),
                    vec![Origin {
                        step: step.clone(),
                        role: Role::Blend { edge: name },
                    }],
                );
                let built = crate::fillet::numerical::build(
                    source,
                    &edge_key,
                    step.as_str(),
                    radius.clone(),
                    tolerance,
                    dec,
                )?;
                let (body, provenance) = Provenance::spline(model, target.body, step.as_str(), *edge, built)?;
                let origins = body
                    .definition()
                    .faces
                    .iter()
                    .map(|face| {
                        origins
                            .remove(&face.key)
                            .map(|origins| (face.key.clone(), origins))
                            .ok_or_else(|| {
                                Refusal::new(
                                    "features.numerical-fillet-name",
                                    format!("output face {} lost its canonical origins", face.key),
                                )
                            })
                    })
                    .collect::<Result<_, _>>()?;
                return Ok(NumericalFilletEvaluation {
                    recipe: Arc::new(recipe.clone()),
                    body,
                    origins,
                    deformation: None,
                    provenance: Some(Arc::new(provenance)),
                    offset: None,
                });
            }

            // A corner verdict belongs to the selected edges, not to the
            // rolling ball's later contact proof or a chain's closure.
            let general_fan = matches!(rounding, Rounding::Curvature { .. });
            let patch_fullness = match rounding {
                Rounding::Curvature { fullness, .. } => Some(fullness.clone()),
                Rounding::Ball { .. } if curved => Some(Rational::one()),
                _ => None,
            };
            let (grouped, patch) = crate::fillet_build::chains::group(
                model,
                target.body,
                &selected,
                radius,
                &tolerance,
                |vertices, faces, dec| {
                    if patch_fullness.is_some() && selected.len() >= 3 {
                    corner_vertex(model, vertices, faces, general_fan, at_corner_gate, dec)
                    } else {
                        Ok(None)
                    }
                },
                dec,
            )?;
            crate::fillet_build::fillet_limit::check_rolling_contacts(
                model,
                target.body,
                &selected,
                grouped.iter().flat_map(|chain| chain.edges.iter()),
                radius,
                dec,
            )?;
            // The native strips are circular sections of one radius.
            if ball
                && let Some((body, origins)) = crate::fillet::numerical::native::build(
                    model,
                    target.body,
                    &selected,
                    radius,
                    step,
                    recipe.name.clone(),
                    &tolerance,
                    &cap,
                    dec,
                )?
            {
                return Ok(NumericalFilletEvaluation {
                    recipe: Arc::new(recipe.clone()),
                    body,
                    origins,
                    deformation: None,
                    provenance: None,
                    offset: None,
                });
            }
            let laws = rounding.laws(model, target.body, legacy, earlier, dec)?;
            // A law or a curvature-continuous section builds one open strip,
            // or separate closed rings of one edge each: strips that meet
            // need a junction. Refuse those before the walk, which costs
            // millions of work units.
            let one_open_strip = matches!(
                grouped.as_slice(),
                [chain] if chain.edges.len() == 1 && !chain.closed
            );
            let rings = !grouped.is_empty()
                && grouped
                    .iter()
                    .all(|chain| chain.closed && chain.edges.len() == 1);
            let corners = patch.map(|patch| patch.for_strips(&grouped)).transpose()?;
            if !ball && !one_open_strip && !rings
                && (corners.is_none() || grouped.iter().any(|chain| chain.closed))
            {
                return Err(if grouped.iter().any(|chain| chain.closed) {
                    Refusal::new(
                        "fillet.unsupported-topology",
                        "a fitted variable or curvature-continuous ring of several edges, or a ring beside other strips, needs a junction construction",
                    )
                } else {
                    Refusal::new(
                        crate::fillet::UNSUPPORTED_CORNER,
                        "variable and curvature-continuous strips that meet, or several of them, need a junction construction",
                    )
                });
            }
            // The ball's rounds pass into the corner's section within the
            // setback. Curvature-continuous rounds have it already.
            let runs = match (rounding, &corners) {
                (Rounding::Ball { setback, fit, .. }, Some(corners)) => {
                    Some(corner_runs(model, &grouped, corners, radius, setback, fit, dec)?)
                }
                _ => None,
            };
            // Where a band's seam needs a vertex of its own, the embedding
            // cuts a rim arc for it. No selected edge is that arc: the strips
            // are published on the edges as they were selected.
            let keep: BTreeSet<_> = selected.iter().copied().collect();
            let embed = |dec: &mut Decider| {
                crate::numerical_embedding::definition_keeping_edges(
                    model,
                    target.body,
                    recipe.name.clone(),
                    &tolerance,
                    &keep,
                    dec,
                )
            };
            // Walk first. A clear band keeps the same charged read of the
            // source ring vertices, including when the walk refuses.
            let ring_starts = if !ball && rings {
                Some(crate::numerical_embedding::ring_vertex_positions(
                    model, target.body, &keep, dec,
                )?)
            } else {
                None
            };
            let mut touching = crate::fillet::numerical::rolling::TouchingEnds::new();
            if !ball && one_open_strip || corners.is_some() {
                for source in grouped.iter().flat_map(|chain| &chain.edges) {
                    let allow_touching_cylinder = matches!(rounding, Rounding::Curvature { .. })
                        || runs.as_ref().is_some_and(|runs| runs.contains_key(&source.edge));
                    check_ends(
                        model,
                        target.body,
                        source,
                        allow_touching_cylinder,
                        &mut touching,
                        dec,
                    )?;
                }
            }
            let mut profile = crate::fillet::numerical::rolling::Profile {
                radius: radius.clone(),
                laws: laws.as_ref(),
                runs: runs.as_ref(),
                square_corners: corners.as_ref(),
                section: rounding.section(),
                ring_starts: ring_starts.as_ref().map(|r| &r.positions),
            };
            let walk = |profile: &_, dec: &mut Decider| {
                crate::fillet::numerical::rolling::construct_profile(
                    model, target.body, &selected, profile, &tolerance, dec,
                )
            };
            let early = ring_starts.as_ref().is_some_and(|r| r.inside_quadrant);
            let mut chains = if early { None } else { Some(walk(&profile, dec)?) };
            let embedded = embed(dec)?;
            let starts;
            if embedded.moved_seam && let Some(original) = &ring_starts {
                starts = crate::numerical_embedding::ring_vertices_in(&embedded.definition, &selected);
                if starts.iter().any(|(edge, at)| original.positions.get(edge) != Some(at)) {
                    profile.ring_starts = Some(&starts);
                    chains = None;
                }
            }
            let chains = match chains {
                Some(chains) => chains,
                None => walk(&profile, dec)?,
            };
            let source = catallax_topology::numerical::build_with_native_trims(
                embedded.definition, embedded.trims, cap, dec,
            )?;

            let mut source_origins: BTreeMap<_, _> = model
                .faces_of_body(target.body)
                .into_iter()
                .map(|face| (format!("{face:?}"), model.face_origins(face).to_vec()))
                .collect();
            for strip in chains.iter().flat_map(|chain| &chain.strips) {
                let edge = strip.source.edge;
                let name = model.edge_name(target.body, edge).ok_or_else(|| {
                    Refusal::new(
                        "features.numerical-fillet-name",
                        format!("rolled edge {edge:?} has no canonical recipe name"),
                    )
                })?;
                source_origins.insert(
                    format!("{step}/blend/{edge:?}"),
                    vec![Origin {
                        step: step.clone(),
                        role: Role::Blend { edge: name },
                    }],
                );
            }
            // Closed rings each publish their strip round the ring: a ball's
            // strip beside a closed spline band starts at that band's seam
            // ([`crate::fillet::numerical::rolling`]).
            let body = if ring_starts.is_some() || (ball && rings) {
                let mut body = source;
                for chain in &chains {
                    body = crate::fillet::numerical::ring::cap_ring(
                        &body,
                        &chain.strips[0],
                        step.as_str(),
                        &tolerance,
                        dec,
                    )?;
                }
                body
            } else if chains.len() == 1 && chains[0].strips.len() == 1 && !chains[0].closed {
                crate::fillet::numerical::body::cap_strip(
                    &source,
                    &chains[0].strips[0],
                    &touching,
                    step.as_str(),
                    &tolerance,
                    dec,
                )?
            } else if let (Some(corners), Some(fullness)) = (corners, &patch_fullness) {
                let blends = crate::fillet::numerical::vertex::construct_patches(
                    model, &chains, &corners, radius, fullness, general_fan, &tolerance, dec,
                )?;
                for &corner in corners.keys() {
                let vertex = model.vertex_name(target.body, corner).ok_or_else(|| {
                    Refusal::new(
                        "features.numerical-fillet-name",
                        format!("corner {corner:?} has no canonical recipe name"),
                    )
                })?;
                source_origins.insert(
                    format!("{step}/corner/{corner:?}"),
                    vec![Origin {
                        step: step.clone(),
                        role: Role::Corner { vertex },
                    }],
                );
                }
                crate::fillet::numerical::corner_body::build(
                    &source,
                    &chains,
                    &blends,
                    &touching,
                    step.as_str(),
                    &tolerance,
                    dec,
                )?
            } else {
                // A corner ball is a sphere of the strips' one radius.
                // Non-ball profiles were refused before the walk.
                let corners = crate::fillet::numerical::vertex::construct(
                    model, &chains, radius, &tolerance, dec,
                )?;
                for corner in &corners {
                    let vertex =
                        model
                            .vertex_name(target.body, corner.source)
                            .ok_or_else(|| {
                                Refusal::new(
                                    "features.numerical-fillet-name",
                                    format!(
                                        "corner {:?} has no canonical recipe name",
                                        corner.source
                                    ),
                                )
                            })?;
                    source_origins.insert(
                        format!("{step}/corner/{:?}", corner.source),
                        vec![Origin {
                            step: step.clone(),
                            role: Role::Corner { vertex },
                        }],
                    );
                }
                crate::fillet::numerical::vertex_body::build(
                    &source,
                    model,
                    &chains,
                    &corners,
                    step.as_str(),
                    &tolerance,
                    dec,
                )?
            };
            let origins = body
                .definition()
                .faces
                .iter()
                .map(|face| {
                    source_origins
                        .remove(&face.key)
                        .map(|origins| (face.key.clone(), origins))
                        .ok_or_else(|| {
                            Refusal::new(
                                "features.numerical-fillet-name",
                                format!("output face {} lost its canonical origins", face.key),
                            )
                        })
                })
                .collect::<Result<_, _>>()?;
            let provenance = Provenance::rolling(model, target.body, step.as_str(), chains);
            Ok(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body,
                origins,
                deformation: None,
                provenance: Some(Arc::new(provenance)),
                offset: None,
            })
        })()
        .map_err(|refusal: Refusal| {
            if corner_gate.get() {
                fitted_refusal(exact_refusal, refusal)
            } else {
                both_refusals(exact_refusal, refusal)
            }
        })?;
        self.bodies.insert(step.clone(), Arc::new(result));
        Ok(())
    }

    /// Bends or twists an exact body (RECIPE.md section 4.20). Both build
    /// only as fitted geometry: the exact body is embedded, every face and
    /// edge is refitted through the warp with a proved bound, and the edge
    /// tolerances of the admitted body are proved.
    /// The tolerances are the rolling ball's: rule T2's target for the fits
    /// and its cap for admission, over rule T1's floor.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn deform(
        &mut self,
        model: &Model,
        target: &BodyValue,
        warp: &crate::deform::Warp,
        bounds: &crate::deform::WarpBounds,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let faults = model.check(target.body);
        if !faults.is_empty() {
            return Err(Refusal::new(
                "deform.source",
                format!("source topology is invalid: {faults:?}"),
            ));
        }
        let eps = exact_floor(model, target.body, dec)?;
        let fitted = tolerance::own_fitted(&eps, None);
        let (source, trims) = crate::numerical_embedding::definition_from_exact_model(
            model,
            target.body,
            recipe.name.clone(),
            &fitted.target_mm,
            dec,
        )?;
        let origins: BTreeMap<_, _> = model
            .faces_of_body(target.body)
            .into_iter()
            .map(|face| (format!("{face:?}"), model.face_origins(face).to_vec()))
            .collect();
        self.admit_warp(
            &source,
            &trims,
            (warp, bounds),
            (&eps, None),
            // An embedded exact body states no gaps; they are proved.
            &|_, _, _| None,
            &origins,
            step,
            recipe,
            dec,
        )
    }

    /// Bends or twists a body with tolerant entities: the body's own
    /// definition is the source of the refit, and its faces keep their keys
    /// and origins.
    pub(super) fn deform_numerical(
        &mut self,
        target: &StepId,
        warp: &crate::deform::Warp,
        bounds: &crate::deform::WarpBounds,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let source = Arc::clone(&self.bodies[target]);
        let stated = crate::deform::stated_gaps(&source.body);
        self.admit_warp(
            source.body.definition(),
            source.body.native_trims(),
            (warp, bounds),
            (
                &source.body.tolerances().floor_mm,
                Some(source.body.options()),
            ),
            &|face, boundary, use_index| stated[face][boundary][use_index].clone(),
            &source.origins,
            step,
            recipe,
            dec,
        )
    }

    /// Shells or insets a convex spline prism with fitted walls
    /// (`distance_build::spline_prism`). The walls are fitted to rule T2's
    /// target and the result is admitted under its cap, over rule T1's floor
    /// in the frame of the exact body's vertices. Where the body is not such
    /// a prism, the exact refusal stands.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn spline_prism(
        &mut self,
        model: &Model,
        target: &BodyValue,
        request: crate::distance_build::spline_prism::Request<'_>,
        distance: &Rational,
        step: &StepId,
        recipe: &Recipe,
        exact_refusal: Refusal,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if !model.check(target.body).is_empty() {
            return Err(exact_refusal);
        }
        let built = (|| {
            let eps = exact_floor(model, target.body, dec)?;
            let fitted = tolerance::own_fitted(&eps, None);
            let Some(built) = crate::distance_build::spline_prism::fitted(
                model,
                target.body,
                request,
                distance,
                &fitted.target_mm,
                dec,
            )?
            else {
                return Ok(None);
            };
            let (mut definition, trims) = crate::numerical_embedding::definition_from_exact_model(
                &built.model,
                built.body,
                recipe.name.clone(),
                &fitted.target_mm,
                dec,
            )?;
            // A kept Bezier side is written as an atlas of its own carrier:
            // the same surface in the same parameters, so the trims and every
            // stated gap stay as they are.
            for face in &mut definition.faces {
                if let catallax_shapes::Surface::BSpline(
                    catallax_shapes::SplineSupport::BezierExtrusion(support),
                ) = &face.surface
                {
                    let [atlas] = <[_; 1]>::try_from(
                        catallax_shapes::RationalAtlas::partition_with_polynomial_bounds(
                            support.carrier().clone(),
                            [false, false],
                            dec,
                        )?,
                    )
                    .map_err(|_| {
                        Refusal::new(
                            "distance.unsupported-envelope",
                            "a kept Bezier side does not form one regular face",
                        )
                    })?;
                    face.surface = catallax_shapes::Surface::BSpline(
                        catallax_shapes::SplineSupport::RationalAtlas(atlas),
                    );
                }
            }
            let body = catallax_topology::numerical::build_with_native_trims(
                definition,
                trims,
                NumericalOptions {
                    tolerance_mm: fitted.cap_mm.clone(),
                    vertex_tolerance_mm: None,
                },
                dec,
            )?;
            Ok(Some((built, body)))
        })()
        .map_err(|refusal: Refusal| both_refusals(exact_refusal.clone(), refusal))?;
        let Some((built, body)) = built else {
            return Err(exact_refusal);
        };
        let named: BTreeMap<_, _> = built
            .model
            .faces_of_body(built.body)
            .into_iter()
            .map(|face| (format!("{face:?}"), built.model.face_origins(face).to_vec()))
            .collect();
        let mut origins = BTreeMap::new();
        let mut bounds = crate::OffsetBounds::default();
        for face in &body.definition().faces {
            let found = named.get(&face.key).ok_or_else(|| {
                Refusal::new(
                    "features.numerical-shell-name",
                    format!("output face {} lost its canonical origins", face.key),
                )
            })?;
            if let Some((_, bound)) = built.walls.iter().find(|(wall, _)| wall == found) {
                bounds.faces.insert(face.key.clone(), bound.clone());
            }
            origins.insert(face.key.clone(), found.clone());
        }
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body,
                origins,
                deformation: None,
                provenance: None,
                offset: Some(Arc::new(bounds)),
            }),
        );
        Ok(())
    }

    /// Builds the fitted shell of a solid of revolution with spline
    /// meridians (`distance_build::revolution`) and stores it under
    /// `step`. The cavity is fitted to rule T2's target and the result is
    /// admitted under its cap, over rule T1's floor in the frame of the
    /// exact body's vertices. Where the body is not such a solid, the exact
    /// refusal stands.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn revolution_shell(
        &mut self,
        model: &Model,
        target: &BodyValue,
        open: &[catallax_recipe::FaceRef],
        thickness: &Rational,
        step: &StepId,
        recipe: &Recipe,
        exact_refusal: Refusal,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if !model.check(target.body).is_empty() {
            return Err(exact_refusal);
        }
        let built = (|| {
            let eps = exact_floor(model, target.body, dec)?;
            let fitted = tolerance::own_fitted(&eps, None);
            let Some(built) = crate::distance_build::revolution::fitted(
                model,
                target.body,
                open,
                step,
                thickness,
                &fitted.target_mm,
                dec,
            )?
            else {
                return Ok(None);
            };
            let definition = crate::revolution_body::definition(
                recipe.name.clone(),
                &built.pieces,
                catallax_topology::Sense::Reversed,
                dec,
            )?;
            let body = catallax_topology::numerical::build(
                definition,
                NumericalOptions {
                    tolerance_mm: fitted.cap_mm.clone(),
                    vertex_tolerance_mm: None,
                },
                dec,
            )?;
            Ok(Some((built, body)))
        })()
        .map_err(|refusal: Refusal| both_refusals(exact_refusal.clone(), refusal))?;
        let Some((built, body)) = built else {
            return Err(exact_refusal);
        };
        let bounds = crate::OffsetBounds {
            faces: built.bounds,
        };
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body,
                origins: built.origins,
                deformation: None,
                provenance: None,
                offset: Some(Arc::new(bounds)),
            }),
        );
        Ok(())
    }

    /// Refits a definition through a warp, admits it with the proved gap
    /// bound of every edge use, and stores the result under `step`.
    ///
    /// `eps` is rule T1's floor of the source and `limits`, for a numerical
    /// source, what it was admitted under: the result's cap is never under
    /// the source's. `stated` gives the proved gap of a source use where the
    /// source states one.
    #[allow(clippy::too_many_arguments)]
    fn admit_warp(
        &mut self,
        source: &catallax_topology::numerical::NumericalDefinition,
        trims: &[catallax_topology::numerical::NumericalNativeTrim],
        (warp, bounds): (&crate::deform::Warp, &crate::deform::WarpBounds),
        (eps, limits): (&Rational, Option<&NumericalOptions>),
        stated: &dyn Fn(usize, usize, usize) -> Option<Rational>,
        origins: &BTreeMap<String, Vec<Origin>>,
        step: &StepId,
        recipe: &Recipe,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        let fitted = tolerance::own_fitted(eps, None);
        // The cap the result is admitted under is this one at least: the
        // floor below only grows with the warped frame.
        let least_cap = match limits {
            Some(limits) => fitted.cap_mm.clone().max(limits.tolerance_mm.clone()),
            None => fitted.cap_mm.clone(),
        };
        let warped = crate::deform::warp(
            source,
            trims,
            warp,
            bounds,
            fitted.target_mm.to_f64_nearest(),
            &crate::deform::SourceGaps {
                stated,
                cap_mm: crate::deform::below(&least_cap),
                exact: limits.is_none(),
            },
            dec,
        )?;
        // T1's floor is set by the frame the operation runs in; a warp moves
        // the body, so the floor covers the warped vertices as well.
        let moved: Vec<_> = warped
            .definition
            .vertices
            .iter()
            .map(|v| v.position.clone())
            .collect();
        let eps = eps
            .clone()
            .max(tolerance::BodyFrame::of_points(&moved).floor_mm());
        let own = tolerance::own_fitted(&eps, None).cap_mm;
        let cap = NumericalOptions {
            tolerance_mm: match limits {
                Some(limits) => own.max(limits.tolerance_mm.clone()),
                None => own,
            },
            vertex_tolerance_mm: limits.and_then(|limits| limits.vertex_tolerance_mm.clone()),
        };
        let body = catallax_topology::numerical::build_with_sampled_carriers(
            warped.definition,
            warped.native_trims,
            warped.sampled,
            cap,
            dec,
        )?;
        let origins = body
            .definition()
            .faces
            .iter()
            .map(|face| {
                origins
                    .get(&face.key)
                    .map(|origins| (face.key.clone(), origins.clone()))
                    .ok_or_else(|| {
                        Refusal::new(
                            "deform.name",
                            format!("output face {} lost its canonical origins", face.key),
                        )
                    })
            })
            .collect::<Result<_, _>>()?;
        self.bodies.insert(
            step.clone(),
            Arc::new(NumericalFilletEvaluation {
                recipe: Arc::new(recipe.clone()),
                body,
                origins,
                deformation: Some(Arc::new(warped.bounds)),
                provenance: None,
                offset: None,
            }),
        );
        Ok(())
    }
}

/// Whether an edge of `face` leaves `vertex` along the tangent `edge`
/// arrives on, so that `edge` runs on into it. An edge that leaves back along
/// that tangent makes a cusp with `edge` and does not continue it: the
/// rim of a peg at the point where a bar's side runs tangent into its wall.
/// A tangent that cannot be read counts as a continuation.
fn runs_on(
    model: &Model,
    edge: EdgeId,
    vertex: catallax_topology::VertexId,
    incident: &[EdgeId],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let into = |id: EdgeId, dec: &mut Decider| {
        let ends = model.edge(id);
        if ends.start == ends.end {
            return None;
        }
        let positive =
            (ends.start == Some(vertex)) == (ends.sense == catallax_topology::Sense::Same);
        let tangents = catallax_intersect::tangent_at(
            model.geom(),
            ends.curve,
            model.vertex(vertex).point,
            dec,
        )
        .ok()?;
        let tangent = tangents[usize::from(positive)].clone();
        Some(if positive {
            tangent
        } else {
            tangent.scaled(&Real::from_i64(-1))
        })
    };
    let Some(own) = into(edge, dec) else {
        return Ok(true);
    };
    for &other in incident {
        dec.charge_work(1)?;
        let Some(theirs) = into(other, dec) else {
            return Ok(true);
        };
        let cross = own.cross(&theirs);
        let mut parallel = true;
        for axis in [&cross.x, &cross.y, &cross.z] {
            let value = dec.enclose_budgeted_at(axis, 128)?;
            if !value.contains_zero() {
                parallel = false;
                break;
            }
        }
        if parallel
            && dec.enclose_budgeted_at(&own.dot(&theirs), 128)?.lo().sign()
                != catallax_numbers::Sign::Positive
        {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Checks for end faces tangent to a strip support before the walk. A
/// cylinder with a closed rim can cut at a cusp of its rim if it holds no
/// tangent continuation of the selected edge.
fn check_ends(
    model: &Model,
    body: BodyId,
    source: &crate::fillet_build::chains::ChainEdge,
    allow_touching_cylinder: bool,
    touching: &mut crate::fillet::numerical::rolling::TouchingEnds,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let edge = model.edge(source.edge);
    for (end, vertex) in [edge.start, edge.end].into_iter().enumerate() {
        let Some(vertex) = vertex else { continue };
        let point = model.geom().position(model.vertex(vertex).point);
        for face in model.faces_of_body(body) {
            if source.faces.contains(&face) {
                continue;
            }
            let meets = model.face(face).loops.iter().any(|boundary| {
                matches!(model.loop_(*boundary), catallax_topology::Loop::Coedges(uses)
                if uses.iter().any(|coedge| {
                    let other = model.edge(model.coedge(*coedge).edge);
                    other.start == Some(vertex) || other.end == Some(vertex)
                }))
            });
            if !meets {
                continue;
            }
            dec.charge_work(1)?;
            let surface = |face| model.geom().surface(model.face(face).surface);
            // A normal that cannot be read here decides nothing.
            let Ok(normal) = surface(face).normal_at(&point, dec) else {
                continue;
            };
            for support in source.faces {
                let Ok(other) = surface(support).normal_at(&point, dec) else {
                    continue;
                };
                let cross = normal.cross(&other);
                let mut parallel = true;
                for value in [&cross.x, &cross.y, &cross.z] {
                    let enclosure = dec.enclose_budgeted_at(value, 128)?;
                    if enclosure.lo().sign() == catallax_numbers::Sign::Positive
                        || enclosure.hi().sign() == catallax_numbers::Sign::Negative
                    {
                        parallel = false;
                    }
                }
                // A cylinder wall tangent to a support may cut the strip
                // at a cusp of its rim. Other tangent ends keep the
                // parallel-normal refusal without walking incident edges.
                if parallel {
                    if allow_touching_cylinder
                        && matches!(surface(face), catallax_shapes::Surface::Cylinder(_))
                        && model.face(face).loops.iter().any(|boundary| {
                            let catallax_topology::Loop::Coedges(uses) = model.loop_(*boundary)
                            else {
                                return false;
                            };
                            let [coedge] = uses.as_slice() else {
                                return false;
                            };
                            let rim = model.edge(model.coedge(*coedge).edge);
                            rim.start == rim.end
                                && matches!(
                                    model.geom().curve(rim.curve),
                                    catallax_shapes::Curve::Circle(_)
                                )
                        })
                    {
                        let incident: Vec<_> = model
                            .face(face)
                            .loops
                            .iter()
                            .flat_map(|boundary| match model.loop_(*boundary) {
                                catallax_topology::Loop::Coedges(uses) => uses.as_slice(),
                                _ => &[],
                            })
                            .map(|coedge| model.coedge(*coedge).edge)
                            .filter(|id| {
                                let edge = model.edge(*id);
                                edge.start == Some(vertex) || edge.end == Some(vertex)
                            })
                            .collect();
                        if !runs_on(model, source.edge, vertex, &incident, dec)? {
                            touching.insert((source.edge, end));
                            continue;
                        }
                    }
                    let mut at = [0.0; 3];
                    for (slot, value) in at.iter_mut().zip([&point.x, &point.y, &point.z]) {
                        *slot = dec.enclose_budgeted_at(value, 64)?.mid().to_f64_nearest();
                    }
                    let [x, y, z] = at;
                    return Err(Refusal::new(
                        "fillet.unsupported-end",
                        format!(
                            "the edge continues tangentially at ({x:.3}, {y:.3}, {z:.3}) into an edge it is not blended with, so no face cuts its strip off there"
                        ),
                    ));
                }
            }
        }
    }
    Ok(())
}

// Whether the vertex admits the square, three-plane construction.
type PatchVertices = BTreeMap<catallax_topology::VertexId, bool>;

struct PatchCorner {
    vertices: PatchVertices,
    has_pair: bool,
}

impl PatchCorner {
    /// Layout errors use the ordinary fitted-refusal merge rule, after
    /// the contact proof. Only a corner gate overrides the exact verdict.
    fn for_strips(
        self,
        grouped: &[crate::fillet_build::chains::Chain],
    ) -> Result<PatchVertices, Refusal> {
        if grouped
            .iter()
            .any(|chain| !chain.closed && chain.edges.len() != 1)
        {
            return Err(Refusal::new(
                crate::fillet::UNSUPPORTED_CORNER,
                "strips that run on into each other beside a curvature-continuous corner need a junction construction",
            ));
        }
        if self.has_pair {
            return Err(Refusal::new(
                crate::fillet::UNSUPPORTED_CORNER,
                "strips meet two at a vertex beside a curvature-continuous corner, which needs a junction construction",
            ));
        }
        Ok(self.vertices)
    }
}

fn corner_vertex(
    model: &Model,
    at: &BTreeMap<catallax_topology::VertexId, Vec<crate::fillet_build::chains::Endpoint>>,
    incident: &BTreeMap<EdgeId, [FaceId; 2]>,
    general_fan: bool,
    at_gate: impl Fn(Refusal) -> Refusal,
    dec: &mut Decider,
) -> Result<Option<PatchCorner>, Refusal> {
    let unsupported = |detail: &str| Refusal::new(crate::fillet::UNSUPPORTED_CORNER, detail);
    let most = at.values().map(Vec::len).max().unwrap_or(0);
    if most < 3 {
        return Ok(None);
    }
    if most > 5 {
        return Err(at_gate(unsupported(
            "a curvature-continuous patch closes at most five strips",
        )));
    }
    let mut vertices = BTreeMap::new();
    for (vertex, edges) in at {
        dec.charge_work(1)?;
        if edges.len() < 3 {
            continue;
        }
        let mut faces = std::collections::BTreeSet::new();
        for (edge, _) in edges {
            faces.extend(incident[edge]);
        }
        let mut normals = Vec::with_capacity(3);
        for face in &faces {
            if let catallax_shapes::Surface::Plane(plane) =
                model.geom().surface(model.face(*face).surface)
            {
                normals.push(plane.normal.clone());
            }
        }
        // Square to a part in a thousand million: a sketch solver's
        // residues leave a corner that close, and the patch's own sections
        // take the faces as square.
        let mut square = faces.len() == 3 && normals.len() == 3;
        if square {
            for i in 0..3 {
                let (a, b) = (&normals[i], &normals[(i + 1) % 3]);
                let cosine = &a.dot(b).square() / &(&a.norm_squared() * &b.norm_squared());
                let bound = dec.enclose_budgeted_at(&cosine, 128)?;
                square &= bound.hi() <= Rational::parse("1e-18").expect("a decimal");
            }
        }
        if !general_fan && !square {
            return Err(at_gate(unsupported(
                "a curvature-continuous corner patch needs three plane faces square to each other",
            )));
        }
        if faces.len() != edges.len()
            || faces.iter().any(|face| {
                !matches!(
                    model.geom().surface(model.face(*face).surface),
                    catallax_shapes::Surface::Plane(_) | catallax_shapes::Surface::Cylinder(_)
                )
            })
        {
            return Err(at_gate(unsupported(
                "a curvature-continuous corner needs a complete fan of plane or cylinder faces",
            )));
        }
        vertices.insert(*vertex, square);
    }
    Ok(Some(PatchCorner {
        vertices,
        has_pair: at.values().any(|edges| edges.len() == 2),
    }))
}

/// Where the ball's rounds run into the corner at `corner`: the corner's
/// patch starts where its ball touches the faces, the radius from the vertex
/// along each edge between faces square to each other. Each round keeps the
/// corner's section a third of the way on to the setback and is the ball's
/// arc from the setback on. A round that does not end at the corner has no
/// run and stays the ball's arc throughout.
fn corner_runs(
    model: &Model,
    grouped: &[crate::fillet_build::chains::Chain],
    corners: &PatchVertices,
    radius: &Rational,
    setback: Option<&Rational>,
    fit: Option<catallax_recipe::FilletFit>,
    dec: &mut Decider,
) -> Result<crate::fillet::numerical::rolling::Runs, Refusal> {
    let setback = setback
        .cloned()
        .unwrap_or_else(|| radius * &Rational::from_ratio(3, 2).expect("nonzero"));
    if setback <= *radius {
        let corner = *corners.keys().next().expect("at least one corner");
        let point = model.geom().position(model.vertex(corner).point);
        let mut xyz = [0.0; 3];
        for (slot, value) in xyz.iter_mut().zip([&point.x, &point.y, &point.z]) {
            *slot = dec.enclose_budgeted_at(value, 64)?.mid().to_f64_nearest();
        }
        let [x, y, z] = xyz;
        let r = radius.to_f64_nearest();
        return Err(Refusal::new(
            "fillet.setback-too-short",
            format!(
                "the setback must be more than the radius ({r} mm) at the corner ({x:.3}, {y:.3}, {z:.3}): the corner's ball touches the faces {r} mm from it along each edge, and the rounds need room past that to pass into the corner's section"
            ),
        ));
    }
    let run = |setback: Rational| catallax_shapes::NumericalCornerRun {
        corner: radius.clone(),
        flat: radius + &(&(&setback - radius) * &Rational::from_ratio(1, 3).expect("nonzero")),
        setback,
    };
    let mut shortest = setback.clone();
    let mut runs = crate::fillet::numerical::rolling::Runs::new();
    for source in grouped.iter().flat_map(|chain| &chain.edges) {
        let edge = model.edge(source.edge);
        let (Some(start), Some(end)) = (edge.start, edge.end) else {
            continue;
        };
        let ends = [start, end].map(|v| corners.contains_key(&v));
        if !ends[0] && !ends[1] {
            continue;
        }
        let [from, to] =
            [start, end].map(|vertex| model.geom().position(model.vertex(vertex).point));
        let length_sq = to.minus(&from).norm_squared();
        let shared = ends[0] && ends[1];
        let required = if shared {
            setback.mul_pow2(1)
        } else {
            setback.clone()
        };
        let spare = &length_sq - &Real::from_rational(&required * &required);
        let mut reach = setback.clone();
        if crate::profile::sign(&spare, dec)? == catallax_numbers::Sign::Negative {
            let length = dec
                .enclose_budgeted_at(&length_sq, 64)?
                .sqrt()
                .ok_or_else(|| Refusal::new("fillet.setback-too-long", "unresolved edge length"))?
                .lo();
            reach = if shared {
                length.mul_pow2(-1)
            } else {
                length.clone()
            };
            if fit.is_none() || reach <= *radius {
                return Err(Refusal::new(
                    "fillet.setback-too-long",
                    format!(
                        "the setback ({} mm) from its corner does not fit an edge {:.6} mm long",
                        setback.to_f64_nearest(),
                        length.to_f64_nearest()
                    ),
                ));
            }
            shortest = shortest.min(reach.clone());
        }
        runs.insert(source.edge, ends.map(|at| at.then(|| run(reach.clone()))));
    }
    if fit == Some(catallax_recipe::FilletFit::Reduce) && shortest < setback {
        for transition in runs.values_mut().flatten().flatten() {
            *transition = run(shortest.clone());
        }
    }
    Ok(runs)
}

/// Whether both faces of an edge are retained rational spline atlases.
fn spline_faces(model: &Model, body: BodyId, edge: catallax_topology::EdgeId) -> bool {
    let mut faces = 0;
    for face in model.faces_of_body(body) {
        let uses_edge = model.face(face).loops.iter().any(|boundary| {
            matches!(model.loop_(*boundary), catallax_topology::Loop::Coedges(uses)
                if uses.iter().any(|coedge| model.coedge(*coedge).edge == edge))
        });
        if !uses_edge {
            continue;
        }
        if !matches!(
            model.geom().surface(model.face(face).surface),
            catallax_shapes::Surface::BSpline(catallax_shapes::SplineSupport::RationalAtlas(_))
        ) {
            return false;
        }
        faces += 1;
    }
    faces == 2
}

/// Whether the rolling ball builds what these options ask for.
///
/// Rolling over neighbours and a cliff corner are what it does, and what the
/// exact builders do when the options are left out, so naming either changes
/// nothing. Explicit station limits on the neighbours and a smooth corner are
/// constructions it does not have.
pub(super) fn rolls(overflow: Option<&FilletOverflow>, corner: Option<FilletCorner>) -> bool {
    !matches!(overflow, Some(FilletOverflow::KeepNeighbours(_)))
        && !matches!(corner, Some(FilletCorner::Smooth))
}

/// The refusal of options the rolling ball does not build ([`rolls`]).
pub(super) fn closure_refusal() -> Refusal {
    Refusal::new(
        "features.numerical-fillet-closure",
        "the rolling-ball construction cannot honour explicit neighbour limits or a non-cliff corner closure",
    )
}

/// Whether the exact builders refused where the fitted construction must
/// refuse too.
///
/// Both resolve the selection and its radius laws alike. So both refuse a
/// reference that names no edge or no single nearest one, a law that names
/// several edges or neither end of its edge, and laws that share an edge
/// or disagree at a shared end.
/// The fitted strip also cannot replace a failed rolling envelope at a
/// countersink mouth or land a proved off-face cylinder rail.
fn shared_refusal(refusal: &Refusal) -> bool {
    refusal.blocks_fitted_continuation()
        || matches!(
            refusal.code,
            "fillet.lost-edge"
                | "recipe.ambiguous-reference"
                | "fillet.ambiguous-edge"
                | "fillet.invalid-law-endpoint"
                | "fillet.conflicting-radius-laws"
                | "fillet.incompatible-radius-laws"
                | "shapes.rolling-envelope"
        )
}

/// What the fitted construction says of a fillet by its controls alone,
/// before it reads any geometry. `Ok` means it may build the fillet. An
/// error holds the refusal it names, or nothing where the exact refusal
/// stands as it is.
fn by_controls(op: &Operation) -> Result<(), Option<Refusal>> {
    match op {
        Operation::Fillet {
            radius,
            overflow,
            corner,
            ..
        } => {
            if radius.value().sign() != catallax_numbers::Sign::Positive {
                return Err(None);
            }
            if !rolls(overflow.as_ref(), *corner) {
                return Err(Some(closure_refusal()));
            }
            Ok(())
        }
        Operation::FilletVariable { edges, .. } => {
            let positive = |radius: &Rational| radius.sign() == catallax_numbers::Sign::Positive;
            edges.iter().try_for_each(|edge| {
                let radii = end_radii(&edge.radius).map_err(Some)?;
                if radii.into_iter().all(positive) {
                    return Ok(());
                }
                Err(Some(Refusal::new(
                    "fillet.unsupported-variable-contact",
                    "a fitted variable round needs positive radii at both ends; a zero end needs its apex construction",
                )))
            })
        }
        Operation::FilletG2 { .. } => Ok(()),
        // A shell, and an inward offset, of a convex spline prism has fitted
        // walls (`distance_build::spline_prism`).
        Operation::Shell { thickness, .. }
            if thickness.value().sign() == catallax_numbers::Sign::Positive =>
        {
            Ok(())
        }
        Operation::Offset { distance, .. }
            if distance.value().sign() == catallax_numbers::Sign::Negative =>
        {
            Ok(())
        }
        _ => Err(None),
    }
}

/// The verdict on a fillet the exact builders refused with `exact`, where
/// the fitted construction cannot build it either. `None` means the fitted
/// construction may still build it.
///
/// It cannot where it refuses the operation by its controls before it
/// builds anything: a radius that is not positive, station limits on the
/// neighbours, a smooth corner, and a radius law without two positive ends.
/// The verdict is then the exact refusal, with the refusal the fitted
/// construction names for the controls after it. It also cannot after a
/// refusal both constructions share, and the verdict is that refusal.
///
/// This is the one eligibility decision. The evaluator asks it before it
/// hands a refused fillet to the fitted construction, and a caller that
/// would replay a recipe for that construction asks it first.
pub fn fitted_verdict(op: &Operation, exact: &Refusal) -> Option<Refusal> {
    match by_controls(op) {
        Ok(()) => shared_refusal(exact).then(|| exact.clone()),
        Err(None) => Some(exact.clone()),
        Err(Some(numerical)) => Some(both_refusals(exact.clone(), numerical)),
    }
}

/// The radii a law gives the two ends of its edge. This is the one reading
/// of a law for sizing, eligibility and construction.
pub(super) fn end_radii(law: &catallax_recipe::RadiusLaw) -> Result<[&Rational; 2], Refusal> {
    let catallax_recipe::RadiusLaw::Linear { start, end } = law else {
        return Err(Refusal::new(
            "fillet.unsupported-variable-contact",
            "the radius law has no construction definition",
        ));
    };
    Ok([start.value(), end.value()])
}

/// What the rolling ball's strips carry.
#[derive(Clone, Copy)]
pub(super) enum Rounding<'a> {
    /// The scalar fillet: one radius. Its overflow and corner options are
    /// settled before the construction starts ([`fitted_verdict`]).
    Ball {
        radius: &'a Rational,
        corner: Option<FilletCorner>,
        /// Distance from the corner vertex to the start of the run.
        setback: Option<&'a Rational>,
        fit: Option<catallax_recipe::FilletFit>,
    },
    /// A radius law along each selected edge (RECIPE.md section 4.5.2),
    /// with the largest radius of every law.
    Variable {
        laws: &'a [catallax_recipe::VariableFilletEdge],
        radius: &'a Rational,
    },
    /// SMLib's curvature-continuous section (RECIPE.md section 4.5.3).
    Curvature {
        radius: &'a Rational,
        fullness: &'a Rational,
    },
}

impl Rounding<'_> {
    /// The ball radius, or the largest radius of every law.
    fn radius(&self) -> Rational {
        match self {
            Self::Ball { radius, .. }
            | Self::Curvature { radius, .. }
            | Self::Variable { radius, .. } => (*radius).clone(),
        }
    }

    fn section(&self) -> catallax_shapes::NumericalFilletSection {
        match self {
            Self::Curvature { fullness, .. } => {
                catallax_shapes::NumericalFilletSection::Curvature {
                    fullness: (*fullness).clone(),
                }
            }
            _ => catallax_shapes::NumericalFilletSection::Circular,
        }
    }

    /// Each law's edge, the vertex it starts from and its two radii. A zero
    /// end is an apex the fitted strip does not construct.
    fn laws(
        &self,
        model: &Model,
        body: BodyId,
        legacy: bool,
        earlier: &[crate::fillet::FilletDefinition],
        dec: &mut Decider,
    ) -> Result<Option<crate::fillet::numerical::rolling::Laws>, Refusal> {
        let Self::Variable { laws, .. } = self else {
            return Ok(None);
        };
        let unsupported =
            |detail: &str| Refusal::new("fillet.unsupported-variable-contact", detail.to_owned());
        let mut resolved = BTreeMap::new();
        for law in laws.iter() {
            let selection = EdgeSelection::Refs(vec![law.edge.clone()]);
            let [edge] =
                crate::fillet_build::select(model, body, &selection, legacy, earlier, dec)?[..]
            else {
                return Err(Refusal::new(
                    "fillet.ambiguous-edge",
                    "each radius law must resolve to one input edge",
                ));
            };
            let e = model.edge(edge);
            let (Some(a), Some(b)) = (e.start, e.end) else {
                return Err(unsupported(
                    "an endpoint law needs an open edge with two endpoints",
                ));
            };
            let named = |v| {
                model
                    .vertex_name(body, v)
                    .is_some_and(|name| name == law.from)
            };
            let from = match (named(a), named(b)) {
                (true, false) => a,
                (false, true) => b,
                _ => {
                    return Err(Refusal::new(
                        "fillet.invalid-law-endpoint",
                        "from must name exactly one endpoint of its selected edge",
                    ));
                }
            };
            let [start, end] = end_radii(&law.radius)?;
            if resolved
                .insert(edge, (from, [start.clone(), end.clone()]))
                .is_some()
            {
                return Err(Refusal::new(
                    "fillet.conflicting-radius-laws",
                    "two radius laws resolve to the same input edge",
                ));
            }
        }
        Ok(Some(resolved))
    }
}

/// The fitted route's refusal under its own code, with the exact builders'
/// refusal before it in the detail.
fn fitted_refusal(exact: Refusal, mut numerical: Refusal) -> Refusal {
    numerical.detail = format!(
        "exact path refused {}: {}; numerical continuation refused {}: {}",
        exact.code, exact.detail, numerical.code, numerical.detail
    );
    numerical
}

/// Keep the exact refusal code unless the fitted path proves a radius limit
/// or rejects the corner setback. Put a reported radius limit last so callers
/// can still parse it.
fn both_refusals(mut exact: Refusal, numerical: Refusal) -> Refusal {
    const TOO_LARGE: &str = "fillet.radius-too-large";
    // A setback the corner cannot take is the request's own fault, and the
    // exact builders have no say on a curvature corner.
    if matches!(
        numerical.code,
        TOO_LARGE | "fillet.setback-too-short" | "fillet.setback-too-long"
    ) {
        return fitted_refusal(exact, numerical);
    }
    exact.detail = if exact.code == TOO_LARGE {
        format!(
            "numerical continuation refused {}: {}; exact path refused {}: {}",
            numerical.code, numerical.detail, exact.code, exact.detail
        )
    } else {
        format!(
            "{}; numerical continuation refused {}: {}",
            exact.detail, numerical.code, numerical.detail
        )
    };
    exact
}

/// Resumes from a matching exact prefix and evaluates the remaining recipe.
///
/// A fillet the exact builders finish stays exact and keeps its continuation
/// checkpoint. Any refusal of theirs, a spent allowance included, returns what
/// it charged and hands the fillet to the rolling-ball construction, which
/// keeps the request allowance it found. Supported edits on a numerical
/// result use the numerical construction for that operation. A numerical
/// result never enters an exact checkpoint.
pub fn evaluate_incremental_outcome(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    files: &ImportFiles<'_>,
    dec: &mut Decider,
) -> Result<EvaluationOutcome, BuildError> {
    evaluate_outcome_with_opened(recipe, prefix, files, &OpenedFiles::new(), dec)
}

/// [`evaluate_incremental_outcome`] with STEP files the caller has already
/// opened.
///
/// An import whose file is in `opened` is taken as it was opened: nothing is
/// read again, however often the recipe is rebuilt. A part with an exact model
/// goes through the exact importer as before. Any other part, and every step
/// after it, is built within the tolerances stored on it, and the outcome is
/// never exact.
pub fn evaluate_outcome_with_opened(
    recipe: &Recipe,
    prefix: Option<EvaluationCheckpoint>,
    files: &ImportFiles<'_>,
    opened: &OpenedFiles,
    dec: &mut Decider,
) -> Result<EvaluationOutcome, BuildError> {
    let (state, start) = resume_state(recipe, prefix, dec);
    let mut context = Context::with_opened(opened);
    let state = evaluate_impl(
        recipe,
        files,
        None,
        None,
        state,
        start,
        Some(&mut context),
        dec,
    )?;
    if let Some(result) =
        context
            .published(recipe, dec)
            .map_err(|refusal| BuildError::Geometry {
                step: recipe.result.clone(),
                refusal,
            })?
    {
        return Ok(EvaluationOutcome::Tolerant(Arc::new(result)));
    }
    if let Some(result) = context.bodies.remove(&recipe.result) {
        return Ok(EvaluationOutcome::Numerical(result));
    }
    if !context.bodies.is_empty() || !context.edits.is_empty() {
        return Err(BuildError::Geometry {
            step: recipe.result.clone(),
            refusal: Refusal::new(
                "features.numerical-mixed-checkpoint",
                "an exact result with numerical intermediate branches cannot retain an exact-only checkpoint",
            ),
        });
    }
    Ok(EvaluationOutcome::Exact(checkpoint(state, recipe, dec)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_exact_refusal_stays_outward_unless_a_radius_limit_is_proved() {
        let limit = "fillet.radius-too-large";
        let refusal = |code: &'static str, detail: &str| Refusal::new(code, detail);
        // Neither proved a limit: the exact code, its text first.
        let both = both_refusals(
            refusal("shapes.rolling-envelope", "no envelope"),
            refusal("fillet.numerical-spine", "no walk"),
        );
        assert_eq!(both.code, "shapes.rolling-envelope");
        assert_eq!(
            both.detail,
            "no envelope; numerical continuation refused fillet.numerical-spine: no walk"
        );
        // The rolling ball proved the limit: its code, the limit terminal.
        let rolled = both_refusals(
            refusal("fillet.unsupported-topology", "needs one closed ring"),
            refusal(limit, "reaches face #57; radius limit 4 mm"),
        );
        assert_eq!(rolled.code, limit);
        assert!(rolled.detail.starts_with(
            "exact path refused fillet.unsupported-topology: needs one closed ring; numerical continuation refused"
        ));
        assert!(rolled.detail.ends_with("; radius limit 4 mm"));
        // Only the exact builders proved one: their code, the limit terminal.
        let exact = both_refusals(
            refusal(limit, "contact; radius limit 5 mm"),
            refusal("fillet.numerical-chain", "no chain"),
        );
        assert_eq!(exact.code, limit);
        assert!(
            exact
                .detail
                .starts_with("numerical continuation refused fillet.numerical-chain: no chain;")
        );
        assert!(exact.detail.ends_with("; radius limit 5 mm"));
        assert_eq!(
            crate::fillet::radius_limit(&exact),
            Some(Rational::from_i64(5))
        );
        assert_eq!(
            crate::fillet::radius_limit(&rolled),
            Some(Rational::from_i64(4))
        );
    }

    #[test]
    fn naming_the_default_overflow_or_corner_changes_nothing() {
        let roll = FilletOverflow::RollOver;
        let keep = FilletOverflow::KeepNeighbours(Vec::new());
        for overflow in [None, Some(&roll)] {
            for corner in [None, Some(FilletCorner::Cliff)] {
                assert!(rolls(overflow, corner), "{overflow:?} {corner:?}");
            }
            assert!(!rolls(overflow, Some(FilletCorner::Smooth)), "{overflow:?}");
        }
        for corner in [None, Some(FilletCorner::Cliff), Some(FilletCorner::Smooth)] {
            assert!(!rolls(Some(&keep), corner), "{corner:?}");
        }
    }
}
