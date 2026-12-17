//! Existing exact stock builders as immutable, named recipe inputs.

use catallax_numbers::{Decider, MarkLog, Rational, Real, Refusal};
use catallax_recipe::{ElementId, Operation, Origin, Recipe, Role, StepId};
use catallax_shapes::{Cylinder, Point3, RPoint3, RVector3, Surface};
use catallax_topology::{Body, BodyId, Lump, Model, Shell};

fn side(name: &str) -> Role {
    Role::Side {
        segment: ElementId::new(name).expect("fixed stock segment id"),
        path: None,
    }
}

pub(crate) fn build(
    model: &mut Model,
    op: &Operation,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<(BodyId, Rational)>, Refusal> {
    let (raw, roles, local_bound, placement) = match op {
        Operation::Block { size, pose } => {
            let sizes = size.each_ref().map(|n| n.value().clone());
            let bound = sizes.iter().fold(Rational::zero(), |a, b| a + b.clone());
            (
                catallax_topology::block(model, sizes, &crate::profile::placement(pose, dec)?)?,
                vec![
                    side("x_min"),
                    side("x_max"),
                    side("y_min"),
                    side("y_max"),
                    Role::Start,
                    Role::End,
                ],
                bound,
                pose,
            )
        }
        Operation::Cylinder {
            radius,
            height,
            pose,
        } => (
            catallax_topology::cylinder(
                model,
                radius.value().clone(),
                height.value().clone(),
                &crate::profile::placement(pose, dec)?,
            )?,
            vec![Role::Start, Role::End, side("wall")],
            radius.value() + height.value(),
            pose,
        ),
        Operation::Sphere { radius, pose } => (
            catallax_topology::sphere(
                model,
                radius.value().clone(),
                &crate::profile::placement(pose, dec)?,
            )?,
            vec![side("wall")],
            radius.value().clone(),
            pose,
        ),
        Operation::Cone {
            base_radius,
            top_radius,
            height,
            pose,
        } => {
            let placement = crate::profile::placement(pose, dec)?;
            let raw = if base_radius == top_radius {
                catallax_topology::cylinder(
                    model,
                    base_radius.value().clone(),
                    height.value().clone(),
                    &placement,
                )?
            } else {
                catallax_topology::cone(
                    model,
                    base_radius.value().clone(),
                    top_radius.value().clone(),
                    height.value().clone(),
                    &placement,
                )?
            };
            let mut roles = vec![Role::Start];
            if !top_radius.value().is_zero() {
                roles.push(Role::End);
            }
            roles.push(side("wall"));
            (
                raw,
                roles,
                base_radius.value().clone().max(top_radius.value().clone())
                    + height.value().clone(),
                pose,
            )
        }
        Operation::Torus { major, minor, pose } => (
            catallax_topology::torus(
                model,
                major.value().clone(),
                minor.value().clone(),
                &crate::profile::placement(pose, dec)?,
            )?,
            vec![side("wall")],
            major.value() + minor.value(),
            pose,
        ),
        _ => return Ok(None),
    };
    let old_faces = model.faces_of_body(raw);
    assert_eq!(old_faces.len(), roles.len(), "stock builder face count");
    let faces = old_faces
        .into_iter()
        .zip(roles)
        .map(|(old, role)| {
            let face = model.face(old).clone();
            model.add_named_face(
                face,
                vec![Origin {
                    step: step.clone(),
                    role,
                }],
            )
        })
        .collect();
    let shell = model.add_shell(Shell { faces });
    let lump = model.add_lump(Lump {
        shells: vec![shell],
    });
    let body = model.add_body(Body {
        kind: model.body(raw).kind,
        lumps: vec![lump],
        wires: Vec::new(),
        marks: MarkLog::new(),
    });
    let bound = local_bound
        + placement
            .translation
            .0
            .iter()
            .fold(Rational::zero(), |a, n| a + n.value().abs());
    Ok(Some((body, bound)))
}

/// Builds the canonical sketch/extrude or sketch/revolve equivalent of a stock
/// operation, applying its explicit origin correspondence before publishing it.
/// The ordinary evaluator retains the direct analytic stock builders.
pub fn evaluate_canonical_stock(
    operation: &Operation,
    step: &StepId,
    dec: &mut Decider,
) -> Result<Option<crate::Built>, crate::BuildError> {
    let Some(expansion) =
        catallax_recipe::CanonicalStock::new(operation, step).map_err(|refusal| {
            crate::BuildError::Geometry {
                step: step.clone(),
                refusal,
            }
        })?
    else {
        return Ok(None);
    };
    let mut built = crate::evaluate(expansion.recipe(), dec)?;
    built
        .model
        .map_face_origins(built.result, |o| expansion.origin(o).clone());
    built.definition = std::sync::Arc::new(catallax_recipe::Recipe::new(
        "canonical stock feature",
        vec![catallax_recipe::Step {
            id: step.clone(),
            op: operation.clone(),
        }],
        step.clone(),
    ));
    Ok(Some(built))
}

/// The stock cylinder that a normal extrusion of one circle makes: the same
/// solid (section 4.0 of RECIPE.md), placed on the circle's centre at the
/// extrusion's lower end. Any other step, and an extrusion whose direction
/// leaves the sketch normal, has none.
pub(crate) fn circle_cylinder(
    recipe: &Recipe,
    target: &StepId,
    dec: &mut Decider,
) -> Result<Option<Operation>, Refusal> {
    let Some(Operation::Extrude {
        profile,
        distance,
        direction,
    }) = recipe.step(target).map(|step| &step.op)
    else {
        return Ok(None);
    };
    let Some(Operation::Sketch { plane, loops }) = recipe.step(profile).map(|step| &step.op) else {
        return Ok(None);
    };
    let [boundary] = loops.as_slice() else {
        return Ok(None);
    };
    let [catallax_recipe::Segment::Circle { centre, radius, .. }] = boundary.0.as_slice() else {
        return Ok(None);
    };
    let frame = crate::profile::placement(plane, dec)?;
    let axis = crate::profile::rational_vector(
        &frame,
        &RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
    );
    let direction = direction
        .as_ref()
        .map(|v| {
            let [x, y, z] = v.0.each_ref().map(|n| n.value().clone());
            RVector3::new(x, y, z)
        })
        .unwrap_or_else(|| axis.clone());
    if !direction.cross(&axis).is_zero() {
        return Ok(None);
    }
    let backwards = direction.dot(&axis).sign() != distance.value().sign();
    let local = RPoint3::new(
        centre.0[0].value().clone(),
        centre.0[1].value().clone(),
        if backwards {
            -distance.value().abs()
        } else {
            Rational::zero()
        },
    );
    let RPoint3 { x, y, z } = crate::profile::rational_point(&frame, &local);
    let mut pose = plane.clone();
    pose.translation = catallax_recipe::Vector3([x.into(), y.into(), z.into()]);
    Ok(Some(Operation::Cylinder {
        radius: radius.clone(),
        height: distance.value().abs().into(),
        pose,
    }))
}

/// Whether `op` extrudes a sketch of one loop holding one circle, the shape
/// [`circle_cylinder`] reads. Checked from the recipe alone, at no work.
pub(crate) fn circle_extrusion(recipe: &Recipe, op: &Operation) -> bool {
    let Operation::Extrude { profile, .. } = op else {
        return false;
    };
    let Some(Operation::Sketch { loops, .. }) = recipe.step(profile).map(|step| &step.op) else {
        return false;
    };
    matches!(loops.as_slice(), [boundary]
        if matches!(boundary.0.as_slice(), [catallax_recipe::Segment::Circle { .. }]))
}

/// The wall of a stock cylinder, placed as [`catallax_topology::cylinder`]
/// places it: its origin on the axis at the base and its axis along the
/// placement's `z`, into the solid. `None` for any other operation.
pub(crate) fn cylinder_wall(
    op: &Operation,
    dec: &mut Decider,
) -> Result<Option<Cylinder>, Refusal> {
    let Operation::Cylinder { radius, pose, .. } = op else {
        return Ok(None);
    };
    let unit = |axis: usize| {
        let [x, y, z] = std::array::from_fn(|i| Rational::from_i64(i64::from(i == axis)));
        RVector3::new(x, y, z).to_real()
    };
    let local = Surface::Cylinder(Cylinder {
        origin: Point3::origin(),
        axis: unit(2),
        radius_sq: Real::from(radius.value().clone()).square(),
        ref_dir: unit(0),
    });
    match local.transformed(&crate::profile::placement(pose, dec)?) {
        Surface::Cylinder(wall) => Ok(Some(wall)),
        _ => unreachable!("a placed cylinder stays a cylinder"),
    }
}
