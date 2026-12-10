//! Tapered extrusion through the existing exact draft support arrangement.

use crate::{Profile, draft::DraftDefinition};
use catallax_numbers::{Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{FaceRef, Role, StepId};
use catallax_shapes::{Plane, RVector3};
use catallax_topology::{BodyId, Model};
use std::collections::BTreeSet;

/// Extrudes normal to the sketch, then drafts every side about the starting plane.
/// Positive angles narrow the material along the signed extrusion direction.
/// The support arrangement keeps exact algebraic trigonometry and source origins.
/// This uses the same sharp-corner semantics as an Extrude followed by Draft.
pub fn extrude_tapered(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    distance: &Rational,
    angle_degrees: &Rational,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    with_radius(model, profile, step, distance, angle_degrees, dec).map(|(body, _)| body)
}

pub(crate) fn with_radius(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    distance: &Rational,
    angle_degrees: &Rational,
    dec: &mut Decider,
) -> Result<(BodyId, Rational), Refusal> {
    let normal = profile
        .pose
        .rotation
        .apply(&RVector3::new(Rational::zero(), Rational::zero(), Rational::one()).to_real());
    let definition = DraftDefinition::new(
        normal.scaled(&Real::from_i64(if distance.sign() == Sign::Negative {
            -1
        } else {
            1
        })),
        Plane {
            origin: profile
                .pose
                .apply_point(&catallax_shapes::RPoint3::origin().to_real()),
            normal,
            ref_dir: profile.pose.rotation.apply(
                &RVector3::new(Rational::one(), Rational::zero(), Rational::zero()).to_real(),
            ),
        },
        angle_degrees,
        dec,
    )?;
    let body = crate::extrude::extrude_with_decider(model, profile, step, distance, None, dec)?;
    if angle_degrees.is_zero() || profile.is_empty() {
        return Ok((
            body,
            crate::evaluate::profile_radius(profile) + distance.abs(),
        ));
    }
    let origins: BTreeSet<_> = model
        .faces_of_body(body)
        .into_iter()
        .flat_map(|face| model.face_origins(face).iter())
        .filter(|origin| matches!(origin.role, Role::Side { .. }))
        .cloned()
        .collect();
    let selected: Vec<_> = origins
        .into_iter()
        .map(|origin| FaceRef {
            face: Some(origin.into()),
            touching: Vec::new(),
            near: None,
        })
        .collect();
    match crate::draft_build::build(model, body, &selected, &definition, None, step, dec) {
        Ok((body, _, radius)) => Ok((body, radius)),
        Err(error) if error.code == "draft.unsupported-arrangement" => {
            with_holes(model, profile, step, distance, angle_degrees, dec)?.ok_or(error)
        }
        Err(error) => Err(error),
    }
}

/// Drafting every side narrows the material, so each hole widens by the same
/// angle. Where the draft arrangement refuses a hole, the same set is the
/// tapered outer loops less each hole region tapered the other way.
fn with_holes(
    model: &mut Model,
    profile: &Profile,
    step: &StepId,
    distance: &Rational,
    angle_degrees: &Rational,
    dec: &mut Decider,
) -> Result<Option<(BodyId, Rational)>, Refusal> {
    if profile.loops.iter().any(|boundary| boundary.depth > 1)
        || !profile.loops.iter().any(|boundary| boundary.depth == 1)
    {
        return Ok(None);
    }
    let (outer, radius) = with_radius(
        model,
        &profile.loops_at(0),
        step,
        distance,
        angle_degrees,
        dec,
    )?;
    let (holes, _) = with_radius(
        model,
        &profile.loops_at(1),
        step,
        distance,
        &-angle_degrees,
        dec,
    )?;
    let body =
        catallax_boolean::boolean(model, outer, holes, catallax_boolean::BoolOp::Subtract, dec)
            .map_err(|error| error.refusal)?
            .body;
    Ok(Some((body, radius)))
}
