//! First hits on a selected trimmed face whose support has a global equation.
//!
//! The extrusion tool and a copy of the trimmed face share one arrangement.
//! Each cell is classified by the exact real roots of the support equation
//! along its sweep line, so bores, cavities and second sheets resolve to the
//! least positive hit on the selected face itself, not on its support.

use super::*;
use catallax_numbers::RealPoly;

/// A curved support with its global equation.
pub(super) struct Support {
    surface: Surface,
    equation: RealPoly,
}

/// The least hit above a bound, or why there is no answer at this witness.
enum Hit {
    /// The sweep line lies in the support, so its roots are not isolated.
    Undecided,
    /// No root in the range lies on the selected trimmed face.
    Missing,
    /// The least root in the range whose point is on the trimmed face.
    At(Real),
}

impl Support {
    /// Planes keep their own path; finite spline carriers have no equation.
    pub(super) fn new(surface: &Surface) -> Option<Self> {
        if matches!(surface, Surface::Plane(_) | Surface::BSpline(_)) {
            return None;
        }
        Some(Self {
            equation: surface.implicit()?,
            surface: surface.clone(),
        })
    }

    /// Distinct real `s` with `p + s w` on the support, in increasing order.
    /// With `through`, `p` is on the support and its own simple root is left out.
    fn roots(
        &self,
        p: &Point3,
        w: &Vector3,
        through: bool,
        dec: &mut Decider,
    ) -> Result<Option<Vec<Real>>, Refusal> {
        let line = |origin: &Real, step: &Real| {
            &RealPoly::constant(3, origin.clone()) + &RealPoly::var(3, 0).scale(step)
        };
        // Each substitution leaves the line parameter in variable zero.
        let along = self
            .equation
            .substitute(0, &line(&p.x, &w.x))
            .substitute(1, &line(&p.y, &w.y))
            .substitute(2, &line(&p.z, &w.z));
        let terms = along
            .terms()
            .into_iter()
            .filter_map(|(monomial, coefficient)| {
                let power = monomial.exponents()[0];
                if through {
                    (power > 0).then(|| (vec![power - 1], coefficient))
                } else {
                    Some((vec![power], coefficient))
                }
            })
            .collect();
        let along = RealPoly::from_terms(1, terms);
        if along.total_degree(dec)?.is_none() {
            return Ok(None);
        }
        along.real_roots(dec).map(Some)
    }

    /// A cone's equation also holds on the opposite nappe.
    fn on_sheet(&self, x: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(match &self.surface {
            Surface::Cone(cone) => {
                sign(&x.minus(&cone.apex).dot(&cone.axis), dec)? != Sign::Negative
            }
            _ => true,
        })
    }

    /// The least root strictly above `lower`, and strictly below `upper` when
    /// given, whose point is on the closed trimmed face.
    #[allow(clippy::too_many_arguments)]
    fn first_hit(
        &self,
        model: &mut Model,
        face: FaceId,
        p: &Point3,
        w: &Vector3,
        range: (&Real, Option<&Real>),
        through: bool,
        dec: &mut Decider,
    ) -> Result<Hit, Refusal> {
        let (lower, upper) = range;
        let Some(roots) = self.roots(p, w, through, dec)? else {
            return Ok(Hit::Undecided);
        };
        for root in roots {
            if sign(&(&root - lower), dec)? != Sign::Positive {
                continue;
            }
            if let Some(upper) = upper
                && sign(&(&root - upper), dec)? != Sign::Negative
            {
                break;
            }
            let x = p.plus(&w.scaled(&root));
            if self.on_sheet(&x, dec)? && catallax_boolean::face_contains(model, face, &x, dec)? {
                return Ok(Hit::At(root));
            }
        }
        Ok(Hit::Missing)
    }
}

/// Caps a sweep on the first positive hit on one curved trimmed face.
#[allow(clippy::too_many_arguments)]
pub(super) fn build(
    model: &mut Model,
    selected: FaceId,
    support: &Support,
    profile: &Profile,
    direction: &RVector3,
    extent: &Rational,
    step: &StepId,
    dec: &mut Decider,
) -> Result<BodyId, Refusal> {
    let ray = direction.to_real();
    let missed = || {
        bad(
            "features.limit-missed",
            "a profile line meets no positive limiting cap",
        )
    };
    // The face is compact, so the points whose sweep line misses it (and
    // which are not on it) are open. A missing corner therefore has
    // interior profile points beside it that miss it too.
    for corner in profile
        .loops
        .iter()
        .flat_map(|boundary| &boundary.segments)
        .map(|segment| &segment.start)
    {
        let q = profile.pose.apply_point(&Point3::new(
            corner[0].clone().into(),
            corner[1].clone().into(),
            Real::zero(),
        ));
        if matches!(
            support.first_hit(model, selected, &q, &ray, (&Real::zero(), None), false, dec)?,
            Hit::Missing
        ) && !catallax_boolean::face_contains(model, selected, &q, dec)?
        {
            return Err(missed());
        }
    }
    let tool = crate::extrude::extrude_vector(
        model,
        profile,
        step,
        &direction.scaled(extent),
        [Some(Role::Start), None],
        None,
        dec,
    )?;
    let target = model.face(selected).clone();
    let sense = target.sense;
    let cap = model.add_named_face(target, vec![origin(step, Role::End)]);
    let answer = arrange(
        model,
        tool,
        &[cap],
        |model, owner, point, dec| {
            let (uv, time) = sketch_chart(profile, direction, point);
            if owner == cap {
                if sign(&time, dec)? != Sign::Positive
                    || profile_location(profile, &uv, dec)? != RegionLocation::Inside
                {
                    return Ok(Some(PatchSelection::Discard));
                }
                // An earlier hit on the same face hides this cell.
                let zero = Real::zero();
                match support.first_hit(
                    model,
                    selected,
                    point,
                    &ray,
                    (&-&time, Some(&zero)),
                    true,
                    dec,
                )? {
                    Hit::Undecided => return Ok(None),
                    Hit::At(_) => return Ok(Some(PatchSelection::Discard)),
                    Hit::Missing => {}
                }
                let Some(normal) = support.surface.gradient(point) else {
                    return Err(unsupported("the curved limit has no global equation"));
                };
                let sense = match (sign(&normal.dot(&ray), dec)?, sense) {
                    (Sign::Zero, _) => return Ok(None),
                    (Sign::Positive, Sense::Same) | (Sign::Negative, Sense::Reversed) => {
                        Sense::Same
                    }
                    _ => Sense::Reversed,
                };
                return Ok(Some(PatchSelection::Keep(sense)));
            }
            let keep = match support.first_hit(
                model,
                selected,
                point,
                &ray,
                (&-&time, None),
                false,
                dec,
            )? {
                Hit::Undecided => return Ok(None),
                Hit::Missing => PatchSelection::Discard,
                Hit::At(s) => match sign(&s, dec)? {
                    Sign::Positive => PatchSelection::Keep(Sense::Same),
                    Sign::Negative => PatchSelection::Discard,
                    Sign::Zero => return Ok(None),
                },
            };
            // A start cell has time zero, so only a missing hit discards it.
            if named(model, owner, Role::Start) && matches!(keep, PatchSelection::Discard) {
                return Err(missed());
            }
            Ok(Some(keep))
        },
        dec,
    )
    .map_err(|error| error.refusal)?;
    let faces = model.faces_of_body(answer.body);
    if !answer.marks.is_empty()
        || model.body(answer.body).kind != BodyKind::Solid
        || !faces.iter().any(|face| named(model, *face, Role::End))
        || faces
            .iter()
            .any(|face| model.face_origins(*face).is_empty())
        || !model.check(answer.body).is_empty()
    {
        return Err(unsupported(
            "the first hit on the trimmed curved face needs a curtain or an unclosed cap",
        ));
    }
    Ok(answer.body)
}
