//! First hits on a selected trimmed face whose support has a global equation
//! or a finite spline carrier with an exact line solver.
//!
//! The extrusion tool and a copy of the trimmed face share one arrangement.
//! Each cell is classified by the exact hits of its sweep line on the
//! support: the real roots of the support equation, or the spline carrier's
//! certified transverse crossings. Bores, cavities and second sheets resolve
//! to the least positive hit on the selected face itself, not on its support.

use super::*;
use catallax_numbers::RealPoly;

/// How a support meets a whole line.
enum Hits {
    /// The real roots of the support's global equation along the line.
    Equation(RealPoly),
    /// The finite carrier's exact line solver.
    Spline(SplineSupport),
}

/// A curved support with an exact way to meet a line.
pub(super) struct Support {
    surface: Surface,
    hits: Hits,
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
    /// Planes keep their own path. A finite spline carrier meets lines
    /// through its own solver.
    pub(super) fn new(surface: &Surface) -> Option<Self> {
        let hits = match surface {
            Surface::Plane(_) => return None,
            Surface::BSpline(support) => Hits::Spline(support.clone()),
            _ => Hits::Equation(surface.implicit()?),
        };
        Some(Self {
            surface: surface.clone(),
            hits,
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
        let equation = match &self.hits {
            Hits::Equation(equation) => equation,
            Hits::Spline(support) => return spline_roots(support, p, w, through, dec),
        };
        let line = |origin: &Real, step: &Real| {
            &RealPoly::constant(3, origin.clone()) + &RealPoly::var(3, 0).scale(step)
        };
        // Each substitution leaves the line parameter in variable zero.
        let along = equation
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

/// The parameters `s` of the finite carrier's hits `p + s w`, in increasing
/// order, leaving out `p` itself with `through`. `None` when the carrier has
/// no line solver, or when it cannot prove this line's meetings transverse:
/// the witness is then undecided, never a miss.
fn spline_roots(
    support: &SplineSupport,
    p: &Point3,
    w: &Vector3,
    through: bool,
    dec: &mut Decider,
) -> Result<Option<Vec<Real>>, Refusal> {
    let points = match support.line_hits(p, w, dec) {
        Ok(Some(points)) => points,
        Ok(None) => return Ok(None),
        Err(error) if error.code.starts_with("numbers.") => return Err(error),
        Err(_) => return Ok(None),
    };
    let speed = w.norm_squared();
    let mut roots = Vec::with_capacity(points.len());
    for point in points {
        let s = &point.minus(p).dot(w) / &speed;
        if through && sign(&s, dec)? == Sign::Zero {
            continue;
        }
        roots.push(s);
    }
    Ok(Some(roots))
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
    let mut target = model.face(selected).clone();
    // Analytic tool walls meet a Bezier extrusion wall through its exact
    // rational patch form: the same points at the same parameters.
    if let Surface::BSpline(SplineSupport::BezierExtrusion(wall)) =
        model.geom().surface(target.surface).clone()
    {
        let patch = catallax_shapes::RationalPatch::new(wall.carrier().clone(), dec)?;
        target.surface = model
            .geom_mut()
            .add_surface(Surface::BSpline(SplineSupport::RationalPatch(patch)));
    }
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
                let normal = match &support.hits {
                    Hits::Equation(_) => support
                        .surface
                        .gradient(point)
                        .ok_or_else(|| unsupported("the curved limit has no global equation"))?,
                    Hits::Spline(_) => support.surface.normal_at(point, dec)?,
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
