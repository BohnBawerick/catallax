//! Fitted recipe construction. Only admission publishes a body.

use super::*;
use crate::model_body::{self, Apart, ModelBody};
use catallax_recipe::{ElementId, Operation, Origin, PathSegment, Recipe, Role, Step, StepId};
use catallax_shapes::PointDef;
use catallax_topology::{Body, BodyId, BodyKind, Edge, Lump, Model, Shell, Vertex};
use std::sync::Arc;

/// A private fitted model awaiting numerical embedding and admission.
/// Its geometry is a rational approximation, not an exact answer to the recipe.
pub struct RecipeCandidate {
    model: Model,
    body: BodyId,
    recipe: Recipe,
    options: NumericalOptions,
    checks: BTreeMap<StepId, SweepChecks>,
    /// The body that a step within a tolerance made, which is admitted as it is.
    within: Option<ModelBody>,
}

/// An ordinary saved recipe with an admitted numerical sweep result.
pub struct RecipeSwept {
    /// The fitted body as one body of the model, with the authored recipe
    /// that save and parameter rebuild need.
    pub body: ModelBody,
    /// Pointwise section-law and profile fitting checks per sweep.
    pub checks: BTreeMap<StepId, SweepChecks>,
    /// Original operation origins of every retained fitted face.
    pub face_origins: BTreeMap<String, Vec<Origin>>,
}

fn require_budget() -> Result<(), Refusal> {
    if catallax_numbers::operation_budget_active() {
        Ok(())
    } else {
        Err(Refusal::new(
            "sweep.operation-budget-required",
            "prepare_recipe and admit require one caller-owned work allowance covering both stages",
        ))
    }
}

impl RecipeCandidate {
    /// Embeds the fitted geometry and stores it as one body of the model,
    /// within the stated tolerance. Also returns the fitted model the
    /// embedding read. No exact evaluation checkpoint is returned. The caller
    /// must keep the same operation-budget scope active across
    /// `prepare_recipe` and this call; neither stage resets it.
    pub fn admit(self, dec: &mut Decider) -> Result<(RecipeSwept, (Model, BodyId)), Refusal> {
        require_budget()?;
        if let Some(body) = self.within {
            return Ok((
                RecipeSwept {
                    face_origins: body.face_origins(),
                    body,
                    checks: self.checks,
                },
                (self.model, self.body),
            ));
        }
        let within = &self.options.tolerance_mm;
        let (edit, shells) =
            crate::numerical_embedding::embedded(&self.model, self.body, within, dec)?;
        let floor = model_body::floor_mm(&edit)?;
        let held = model_body::admit(edit, &shells, floor, self.options, Apart::Carried, dec)?;
        let body = ModelBody::new(Arc::new(self.recipe), held);
        Ok((
            RecipeSwept {
                face_origins: body.face_origins(),
                body,
                checks: self.checks,
            },
            (self.model, self.body),
        ))
    }
}

/// Whether the exact evaluator must not claim authority for this recipe.
pub fn requires_numerical(recipe: &Recipe) -> bool {
    recipe
        .steps
        .iter()
        .any(|step| step_requires_numerical(&step.op) || tapered_spline(recipe, &step.op))
}

/// Whether a tapered extrusion drafts an ellipse or a Bezier curve, whose
/// walls only the fitted construction builds.
fn tapered_spline(recipe: &Recipe, op: &Operation) -> bool {
    let Operation::ExtrudeTapered { profile, angle, .. } = op else {
        return false;
    };
    !angle.value().is_zero()
        && recipe.step(profile).is_some_and(|sketch| {
            matches!(&sketch.op, Operation::Sketch { loops, .. }
                if loops.iter().flat_map(|l| &l.0).any(|s| matches!(s,
                    catallax_recipe::Segment::Bezier { .. }
                        | catallax_recipe::Segment::Ellipse { .. }
                        | catallax_recipe::Segment::EllipticArc { .. })))
        })
}

/// Whether the exact evaluator stops ahead of `step` where sweep
/// preparation goes on. That is at an operation that needs the sweep
/// evaluator, or at a path that preparation leaves to its sweep and the
/// exact evaluator refuses to build.
pub fn exact_stops_before(recipe: &Recipe, step: &StepId) -> bool {
    recipe
        .steps
        .iter()
        .take_while(|entry| entry.id != *step)
        .any(|entry| match &entry.op {
            Operation::Path { start, segments } => {
                path_needs_numerical(recipe, &entry.id)
                    && crate::sweep::Path::new(start, segments).is_err()
            }
            op => step_requires_numerical(op) || tapered_spline(recipe, op),
        })
}

/// Whether the exact evaluator stops at this operation for want of the
/// sweep evaluator.
fn step_requires_numerical(op: &Operation) -> bool {
    match op {
        Operation::Path { segments, .. } => segments
            .iter()
            .any(|s| matches!(s, PathSegment::Helix { .. })),
        Operation::Sweep { guide, twist, .. } => {
            guide.is_some() || twist.as_ref().is_some_and(|n| !n.value().is_zero())
        }
        Operation::Loft { rails, .. } => !rails.is_empty(),
        _ => false,
    }
}

pub(crate) fn path_needs_numerical(recipe: &Recipe, path: &StepId) -> bool {
    if recipe.step(path).is_some_and(|step| {
        matches!(&step.op,Operation::Path {segments,..}
        if segments.iter().any(|s|matches!(s,PathSegment::Helix {..})))
    }) {
        return true;
    }
    let mut numerical = false;
    for step in &recipe.steps {
        if let Operation::Loft { rails, .. } = &step.op {
            numerical |= rails.contains(path);
        }
        if let Operation::Sweep {
            path: spine,
            guide,
            twist,
            ..
        } = &step.op
        {
            if spine == path {
                if guide.is_none() && twist.as_ref().is_none_or(|n| n.value().is_zero()) {
                    return false;
                }
                numerical = true;
            }
            numerical |= guide.as_ref() == Some(path);
        }
    }
    numerical
}

/// Constructs the fitted recipe privately. The caller admits it to obtain the
/// body.
/// Requires a caller-owned operation budget that remains active through `admit`.
pub fn prepare_recipe(
    recipe: &Recipe,
    options: NumericalOptions,
    dec: &mut Decider,
) -> Result<RecipeCandidate, crate::BuildError> {
    prepare_recipe_with_files(recipe, &crate::ImportFiles::new(), options, dec)
}

/// As [`prepare_recipe`], resolving import steps from the caller's source
/// bytes. All steps, including imports outside the result, are evaluated.
pub fn prepare_recipe_with_files(
    recipe: &Recipe,
    files: &crate::ImportFiles<'_>,
    options: NumericalOptions,
    dec: &mut Decider,
) -> Result<RecipeCandidate, crate::BuildError> {
    require_budget().map_err(|refusal| crate::BuildError::Geometry {
        step: recipe.result.clone(),
        refusal,
    })?;
    let mut context = Context {
        tolerance: options.tolerance_mm.clone(),
        checks: BTreeMap::new(),
    };
    let refused = |refusal| crate::BuildError::Geometry {
        step: recipe.result.clone(),
        refusal,
    };
    let (model, body, within) =
        match crate::evaluate::numerical_sweep_impl(recipe, files, &mut context, dec)? {
            // A boss wall around a thread has no single sheet of parameters;
            // cut it before the numerical embedding lays its trims out.
            crate::evaluate::Prepared::Exact(mut model, body) => {
                let body = super::meridians::split(&mut model, body, dec).map_err(refused)?;
                (*model, body, None)
            }
            crate::evaluate::Prepared::Within(within) => {
                let (model, body) = match (within.model(), within.body(), within.opened()) {
                    (Some(model), Some(body), _) => (model.clone(), body),
                    (_, _, Some(part)) => {
                        use catallax_import::tolerant::edit::EditSolid;
                        // Every solid of the result, as one body.
                        EditSolid::of_opened(part, &recipe.result, None, dec)
                            .and_then(|solid| solid.to_model(dec))
                            .map_err(refused)?
                    }
                    _ => {
                        let told = "the step holds no body of a model";
                        return Err(refused(Refusal::new("features.unsupported", told)));
                    }
                };
                (model, body, Some(*within))
            }
        };
    Ok(RecipeCandidate {
        model,
        body,
        recipe: recipe.clone(),
        options,
        checks: context.checks,
        within,
    })
}

pub(crate) struct Context {
    pub tolerance: Rational,
    pub checks: BTreeMap<StepId, SweepChecks>,
}
impl Context {
    pub fn sweep(
        &mut self,
        model: &mut Model,
        recipe: &Recipe,
        step: &Step,
        dec: &mut Decider,
    ) -> Result<(BodyId, Rational), Refusal> {
        if let Operation::Sweep {
            orientation: catallax_recipe::SweepOrientation::Screw,
            ..
        } = &step.op
        {
            let (body, radius, checks) =
                super::screw::append(model, recipe, step, &self.tolerance, dec)?;
            self.checks.insert(step.id.clone(), checks);
            return Ok((body, radius));
        }
        let (id, definition) = authored_definition(recipe, step, &self.tolerance)?;
        let (walls, checks, roles) = super::laid_out(&definition, dec)?;
        let (body, radius) = insert(model, &walls, roles, &step.id, Some(&id), dec)?;
        self.checks.insert(step.id.clone(), checks);
        Ok((body, radius))
    }

    /// A wrap onto a cylinder face (RECIPE.md section 4.26), fitted under
    /// the context's tolerance.
    #[allow(clippy::too_many_arguments)]
    pub fn wrap(
        &mut self,
        model: &mut Model,
        profile: &crate::Profile,
        body: BodyId,
        face: catallax_topology::FaceId,
        mode: catallax_recipe::WrapMode,
        height: Option<&Rational>,
        step: &StepId,
        dec: &mut Decider,
    ) -> Result<BodyId, Refusal> {
        let (body, checks) = crate::wrap::cylinder(
            model,
            profile,
            body,
            face,
            mode,
            height,
            step,
            &self.tolerance,
            dec,
        )?;
        self.checks.insert(step.clone(), checks);
        Ok(body)
    }

    /// A tapered extrusion of an outline with ellipses or Bezier curves
    /// (RECIPE.md section 4.1.3), fitted under the context's tolerance.
    pub fn tapered(
        &mut self,
        model: &mut Model,
        profile: &crate::Profile,
        step: &StepId,
        distance: &Rational,
        angle: &catallax_numbers::Angle,
        dec: &mut Decider,
    ) -> Result<(BodyId, Rational), Refusal> {
        let [sine, cosine] = angle.sin_cos(dec)?;
        // Real::to_f64 reads a coarse stored interval; enclose the tangent.
        let slope = dec
            .enclose_at(&(&sine / &cosine), 128)?
            .mid()
            .to_f64_nearest();
        let (body, radius, checks) =
            crate::tapered_fit::build(model, profile, step, distance, slope, &self.tolerance, dec)?;
        self.checks.insert(step.clone(), checks);
        Ok((body, radius))
    }

    /// A loft with rails (RECIPE.md section 4.12.1), fitted under the
    /// context's tolerance.
    pub fn guided_loft(
        &mut self,
        model: &mut Model,
        recipe: &Recipe,
        step: &Step,
        profiles: &im::OrdMap<StepId, crate::Profile>,
        dec: &mut Decider,
    ) -> Result<(BodyId, Rational), Refusal> {
        let (walls, checks, roles) =
            super::guided_loft::laid_out(recipe, step, profiles, &self.tolerance, dec)?;
        let (body, radius) = insert(model, &walls, roles, &step.id, None, dec)?;
        self.checks.insert(step.id.clone(), checks);
        Ok((body, radius))
    }
}

/// Reads the authored section law of an ordinary recipe sweep.
/// This resolves recipe references without constructing any fitted geometry.
pub fn authored_definition(
    recipe: &Recipe,
    step: &Step,
    tolerance: &Rational,
) -> Result<(ElementId, SweepRecipe), Refusal> {
    let Operation::Sweep {
        profile,
        path,
        orientation,
        guide,
        twist,
    } = &step.op
    else {
        return Err(bad("the numerical sweep context needs a sweep step"));
    };
    let sketch = recipe
        .steps
        .iter()
        .find(|s| &s.id == profile)
        .ok_or_else(|| bad("missing sweep profile"))?;
    let Operation::Sketch { plane, loops } = &sketch.op else {
        return Err(bad("sweep needs a sketch"));
    };
    let (id, motion) = recipe_path(recipe, path)?;
    let guide = guide
        .as_ref()
        .map(|id| recipe_path(recipe, id).map(|(_, motion)| motion))
        .transpose()?;
    let definition = SweepRecipe {
        name: step.id.to_string(),
        loops: loops.clone(),
        plane: Some(plane.clone()),
        path: motion,
        orientation: *orientation,
        guide,
        reference: [1, 0, 0].map(Into::into),
        twist_degrees: twist.clone().unwrap_or_else(|| 0.into()),
        end_scale: 1.into(),
        tolerance_mm: tolerance.clone().into(),
        max_sections: 4096,
    };
    Ok((id, definition))
}

fn insert(
    model: &mut Model,
    walls: &BodyEdit,
    roles: Vec<Role>,
    step: &StepId,
    path: Option<&ElementId>,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let mut radius = q(0);
    for face in 0..walls.faces().len() {
        if let Surface::BSpline(support) = walls.surface(face) {
            for point in support.carrier().controls() {
                let mut bound = q(0);
                for value in [&point.x, &point.y, &point.z] {
                    let ball = dec.enclose_budgeted_at(value, 128)?;
                    bound = bound + ball.lo().abs().max(ball.hi().abs());
                }
                radius = radius.max(bound);
            }
        }
    }
    let mut vertices = Vec::with_capacity(walls.vertices().len());
    for vertex in 0..walls.vertices().len() {
        let [x, y, z] = walls.position(vertex)?.map(Into::into);
        let point = PointDef::Explicit(Point3::new(x, y, z));
        let point = model.geom_mut().add_point(point);
        vertices.push(model.add_vertex(Vertex {
            point,
            tolerance: None,
        }));
    }
    let edges: Vec<_> = (0..walls.edges().len())
        .map(|edge| {
            let curve = model.geom_mut().add_curve(walls.curve(edge).clone());
            let [start, end] = walls.edge_ends(edge).map(|end| Some(vertices[end]));
            model.add_edge(Edge {
                curve,
                sense: Sense::Same,
                start,
                end,
                tolerance: None,
            })
        })
        .collect();
    let mut faces = Vec::new();
    for (face, mut role) in roles.into_iter().enumerate() {
        if let Role::Side { path: along, .. } = &mut role {
            *along = path.cloned();
        }
        let paths = walls.uses(face)?.into_iter();
        let paths = paths
            .map(|lp| lp.into_iter().map(|t| (edges[t.edge], t.sense)).collect())
            .collect();
        // These incidences describe only the fitted rational definition: sides
        // share native rows and cap rows use one exact rational affine plane.
        faces.push(crate::extrude::face(
            model,
            walls.surface(face).clone(),
            walls.sense(face),
            paths,
            None,
            vec![Origin {
                step: step.clone(),
                role,
            }],
        ));
    }
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: BodyKind::Solid,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: Default::default(),
    });
    Ok((body, radius))
}

pub(super) fn recipe_path(
    recipe: &Recipe,
    path: &StepId,
) -> Result<(ElementId, SweepPath), Refusal> {
    let rail = recipe.step(path).ok_or_else(|| bad("missing sweep path"))?;
    let Operation::Path { start, segments } = &rail.op else {
        return Err(bad("a sweep input must be a path"));
    };
    let [segment] = segments.as_slice() else {
        return Err(bad(
            "a numerical sweep currently needs one complete authored segment per path",
        ));
    };
    let motion = match segment {
        PathSegment::Line { to, .. } => SweepPath::Line {
            start: start.clone(),
            end: to.clone(),
        },
        PathSegment::Helix {
            centre,
            axis,
            angle,
            rise,
            ..
        } => SweepPath::Helix {
            start: start.clone(),
            centre: centre.clone(),
            axis: axis.clone(),
            angle: angle.clone(),
            rise: rise.clone(),
        },
        PathSegment::Spline {
            degree,
            control_points,
            weights,
            knots,
            ..
        } => SweepPath::Spline {
            degree: *degree,
            control_points: control_points.clone(),
            weights: weights.clone(),
            knots: knots.clone(),
        },
        PathSegment::Arc {
            centre, to, axis, ..
        } => {
            let point = |p: &RecipePoint| {
                catallax_shapes::RPoint3::new(
                    p.0[0].value().clone(),
                    p.0[1].value().clone(),
                    p.0[2].value().clone(),
                )
            };
            let a = point(start).minus(&point(centre));
            let b = point(to).minus(&point(centre));
            let normal = catallax_shapes::RVector3::new(
                axis.0[0].value().clone(),
                axis.0[1].value().clone(),
                axis.0[2].value().clone(),
            );
            if normal.is_zero()
                || a.is_zero()
                || a == b
                || a.norm_squared() != b.norm_squared()
                || !a.dot(&normal).is_zero()
                || !b.dot(&normal).is_zero()
            {
                return Err(bad(
                    "an arc needs distinct endpoints on one nonzero perpendicular circle",
                ));
            }
            let av = [
                a.x.to_f64_nearest(),
                a.y.to_f64_nearest(),
                a.z.to_f64_nearest(),
            ];
            let bv = [
                b.x.to_f64_nearest(),
                b.y.to_f64_nearest(),
                b.z.to_f64_nearest(),
            ];
            let n = unit(axis.0.each_ref().map(number))?;
            let mut angle = libm::atan2(dot(n, cross(av, bv)), dot(av, bv));
            if angle <= 0.0 {
                angle += std::f64::consts::TAU;
            }
            SweepPath::Helix {
                start: start.clone(),
                centre: centre.clone(),
                axis: axis.clone(),
                angle: rational(angle.to_degrees())?.into(),
                rise: 0.into(),
            }
        }
    };
    Ok((segment.id().clone(), motion))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_plain_sweep_can_share_the_numerical_sweeps_path() {
        let mut input: serde_json::Value =
            serde_json::from_str(include_str!("../../tests/fixtures/straight-sweep.json")).unwrap();
        input["steps"][1]["start"] = serde_json::json!(["7", "-3", "11"]);
        input["steps"][1]["segments"][0]["to"] = serde_json::json!(["7", "-3", "14"]);
        let mut twisted = input["steps"][2].clone();
        twisted["id"] = "twisted".into();
        twisted["twist"] = "90".into();
        input["steps"].as_array_mut().unwrap().insert(2, twisted);
        let recipe: Recipe = serde_json::from_value(input).unwrap();
        let (result, work) = catallax_numbers::with_operation_budget(100_000_000, || {
            let mut dec = Decider::default();
            let candidate = prepare_recipe(
                &recipe,
                NumericalOptions {
                    tolerance_mm: Rational::from_ratio(1, 100).unwrap(),
                    vertex_tolerance_mm: None,
                },
                &mut dec,
            )
            .unwrap();
            assert_eq!(candidate.model.body(candidate.body).kind, BodyKind::Solid);
            let mut caps = Vec::new();
            for face in candidate.model.faces_of_body(candidate.body) {
                let Surface::Plane(plane) = candidate
                    .model
                    .geom()
                    .surface(candidate.model.face(face).surface)
                else {
                    panic!("the ordinary consumer must still produce a planar prism");
                };
                if dec.sign(&plane.normal.x).is_coincident()
                    && dec.sign(&plane.normal.y).is_coincident()
                {
                    caps.push(plane.origin.z.as_rational().unwrap());
                }
            }
            caps.sort();
            assert_eq!(caps, vec![q(11), q(14)]);
            Ok::<_, Refusal>(())
        });
        assert!(!work.exhausted);
        result.unwrap();
    }

    #[test]
    fn recipe_preparation_and_admission_require_a_caller_work_scope() {
        let mut input: serde_json::Value =
            serde_json::from_str(include_str!("../../tests/fixtures/straight-sweep.json")).unwrap();
        input["steps"][2]["twist"] = "90".into();
        let recipe: Recipe = serde_json::from_value(input).unwrap();
        let options = || NumericalOptions {
            tolerance_mm: Rational::from_ratio(1, 100).unwrap(),
            vertex_tolerance_mm: None,
        };
        let error = prepare_recipe(&recipe, options(), &mut Decider::default())
            .err()
            .expect("unbudgeted construction must refuse");
        let crate::BuildError::Geometry { refusal, .. } = error else {
            panic!("expected a work-scope refusal")
        };
        assert_eq!(refusal.code, "sweep.operation-budget-required");

        let (prepared, work) = catallax_numbers::with_operation_budget(20_000_000, || {
            prepare_recipe(&recipe, options(), &mut Decider::default())
        });
        assert!(!work.exhausted);
        let candidate = prepared.unwrap();
        let error = candidate
            .admit(&mut Decider::default())
            .err()
            .expect("unbudgeted admission must refuse");
        assert_eq!(error.code, "sweep.operation-budget-required");

        let (result, work) = catallax_numbers::with_operation_budget(1, || {
            prepare_recipe(&recipe, options(), &mut Decider::default())
        });
        let crate::BuildError::Geometry { refusal, .. } = result.err().unwrap() else {
            panic!("expected caller work exhaustion")
        };
        assert_eq!(refusal.code, "numbers.operation-budget");
        assert!(work.exhausted && work.used <= 1);
    }
}
