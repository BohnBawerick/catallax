//! How a step is built: exactly, with fitted faces, or within a tolerance.
//!
//! [`run`] is asked once for a step. A step that reads a body with tolerances
//! is built within one, and nothing else is asked. On exact bodies the ways are
//! asked in order, and the first that has a construction for the step builds it:
//!
//! 1. exactly ([`step::build`]);
//! 2. with the faces that no exact surface gives fitted: a round, a shell or an
//!    inward offset ([`Way::Fitted`]);
//! 3. within a stated tolerance, as on a part of a file
//!    ([`numerical_fillet::Context::edited_step`]), where
//!    [`numerical_fillet::Context::goes_on`] says so: every step that edits a
//!    body.
//!
//! A way says no before it builds: at the selection, the kinds of the faces or
//! the meeting of two surfaces. So a no costs next to nothing. What each
//! operation asks of its bodies is the table in `docs/EXACT-OR-FITTED.md`, and
//! `tests/exact_or_fitted.rs` holds every row of it to its way and its cost.

use super::step::{self, Changes, Effects, Inputs, Modes, Outcome, Value};
use super::*;
use catallax_recipe::Step;

/// A way to build a step on exact bodies, for [`step::build`].
pub(super) enum Way {
    /// Exact surfaces and curves throughout.
    Exact,
    /// With fitted faces, after the exact way said no for this reason.
    Fitted(Refusal),
}

/// Builds one step. A refusal is the step's outward refusal: a fillet or
/// distance feature that found no contact reports an unknown radius limit.
pub(super) fn run(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    modes: &mut Modes<'_, '_>,
    step: &Step,
    inputs: &Inputs<'_>,
    model: &mut Model,
    dec: &mut Decider,
) -> Result<Outcome, Refusal> {
    let span = catallax_numbers::OperationSpan::begin("brep", &step.id, step.op.name(), dec);
    let mut changes = Changes::default();
    let made = made(recipe, files, modes, step, inputs, &mut changes, model, dec);
    let body = made.as_ref().ok().and_then(Value::body);
    span.finish(
        dec,
        made.as_ref().err(),
        body.map(|id| &model.body(id).marks),
    );
    let value = made.map_err(|refusal| outward(&step.op, refusal))?;
    Ok(Outcome {
        value,
        effects: Effects::made(inputs, &changes),
        changes,
    })
}

#[allow(clippy::too_many_arguments)]
fn made(
    recipe: &Recipe,
    files: &ImportFiles<'_>,
    modes: &mut Modes<'_, '_>,
    step: &Step,
    inputs: &Inputs<'_>,
    changes: &mut Changes,
    model: &mut Model,
    dec: &mut Decider,
) -> Result<Value, Refusal> {
    let Some(context) = modes.numerical.as_deref_mut() else {
        return step::build(
            Way::Exact,
            recipe,
            files,
            modes,
            step,
            inputs,
            changes,
            model,
            dec,
        );
    };
    if on_tolerances(context, step, inputs, model, dec)? {
        return Ok(Value::Numerical);
    }
    let (fits, goes_on) = (has_fitted_faces(&step.op), context.goes_on(step, recipe));

    let work = catallax_numbers::current_operation_work;
    // Everything counted for the request so far: refunded work only grows,
    // so this never falls.
    let counted = || {
        let work = work();
        work.used + work.refunded + work.uncharged
    };
    let (used, refunded, before) = (work().used, work().refunded, counted());
    let mut exact = || {
        step::build(
            Way::Exact,
            recipe,
            files,
            modes,
            step,
            inputs,
            changes,
            model,
            dec,
        )
    };
    // What a way that says no has charged is left to the next one.
    let exact = match &step.op {
        // The cap of its tier, which the builders set once they have resolved
        // their selection (`predictor.rs`).
        Operation::Fillet { .. } => catallax_numbers::capped_attempt(exact),
        _ if fits || goes_on => catallax_numbers::refund_on_refusal(exact),
        _ => exact(),
    };
    let mut why = match exact {
        Ok(value) => {
            if fits {
                let attempt = work().used - used;
                crate::predictor::record(
                    &step.id,
                    crate::predictor::Path::Exact,
                    attempt,
                    counted() - before,
                );
            }
            return Ok(value);
        }
        Err(why) => why,
    };
    if fits {
        let attempt = work().refunded - refunded;
        *changes = Changes::default();
        let fitted = || match fitted_verdict(&step.op, &why) {
            None => step::build(
                Way::Fitted(why),
                recipe,
                files,
                modes,
                step,
                inputs,
                changes,
                model,
                dec,
            ),
            // The fitted faces cannot be built either.
            Some(verdict) => Err(verdict),
        };
        let fitted = if goes_on {
            catallax_numbers::refund_on_refusal(fitted)
        } else {
            fitted()
        };
        crate::predictor::record(
            &step.id,
            if fitted.is_ok() {
                crate::predictor::Path::Fitted
            } else {
                crate::predictor::Path::Refused
            },
            attempt,
            counted() - before,
        );
        why = match fitted {
            Ok(value) => return Ok(value),
            Err(why) => why,
        };
    }
    let late = why
        .undecided()
        .is_some_and(|cause| cause.code == "numbers.deadline");
    if !goes_on || late || own_fault(&why) || rounds_cross(&why) {
        return Err(why);
    }
    let context = modes.numerical.as_deref_mut().expect("a step that goes on");
    match context.edited_step(step, inputs, model, dec) {
        Ok(true) => {
            *changes = Changes::default();
            Ok(Value::Numerical)
        }
        Ok(false) => Err(why),
        Err(within) => Err(neither(why, tolerant::from_edit(within, step))),
    }
}

/// Whether the exact builders found that the rounds of two edges cross.
fn rounds_cross(refusal: &Refusal) -> bool {
    refusal.code == crate::fillet_build::fillet_limit::ROUNDS_CROSS
        || refusal.causes().iter().any(rounds_cross)
}

/// Builds a step that reads a body with tolerances, or a part of a file that
/// is not exact. False for a step on exact bodies.
fn on_tolerances(
    context: &mut numerical_fillet::Context,
    step: &Step,
    inputs: &Inputs<'_>,
    model: &Model,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    if context.tolerant_step(step, inputs, model, dec)? {
        return Ok(true);
    }
    // A bend and a twist of a fitted body, which is refitted.
    if let Operation::Twist { body, .. } | Operation::Bend { body, .. } = &step.op
        && context.has(body)
    {
        let warp = crate::deform::Warp::of(&step.op)?.expect("a bend or twist step");
        let bounds = crate::deform::WarpBounds::of(&step.op)?.expect("a bend or twist step");
        context.deform_held(body, &warp, &bounds, &step.id, dec)?;
        return Ok(true);
    }
    context.exact_inputs(step)?;
    Ok(false)
}

/// Whether fitted faces can stand in for the exact ones of an operation.
fn has_fitted_faces(op: &Operation) -> bool {
    matches!(
        op,
        Operation::Fillet { .. }
            | Operation::FilletVariable { .. }
            | Operation::FilletG2 { .. }
            | Operation::Offset { .. }
            | Operation::Shell { .. }
    )
}

/// Whether a step was refused for what it asks, which no other construction
/// can make good: a radius law that names several edges, an
/// edge given its two distances both ways, a size that is not positive.
///
/// A point that is as near to two edges is not among these. Whether it is
/// depends on how the file cuts its edges: a point at the place where a file
/// cuts one edge in two is as near to both pieces, and the construction
/// within a tolerance joins the pieces before it chooses. Where the point is
/// as near to two edges that are two, that construction says so too.
pub(super) fn own_fault(refusal: &Refusal) -> bool {
    matches!(
        refusal.code,
        "fillet.ambiguous-edge"
            | "chamfer.ambiguous-order"
            | "chamfer.conflicting-distances"
            | "fillet.non-positive-radius"
            // The exact side proves the edge shorter than the setback, by what
            // no construction in floating point can see.
            | "fillet.setback-too-long"
            | "chamfer.non-positive-distance"
            | "distance.non-positive-thickness"
            | "import.invalid-decision"
            | "import.source-solid"
            | "hole.invalid-angle"
            | "hole.non-positive-diameter"
            | "hole.non-positive-depth"
            | "hole.non-positive-head-depth"
            | "hole.head-too-small"
            | "hole.zero-direction"
    )
}

/// The refusal of a step that the exact builders refused and the
/// construction within a tolerance refused too.
///
/// An attempt that ran out of work or time decided nothing, and is reported
/// as it is: the exact refusal before it would say the step cannot be built.
/// So is a request that contradicts itself.
/// A strip or a wall too large for the part is the request's own limit, found at a
/// place, so its code and place stand, with the exact refusal before them.
/// For any other the exact code stands, as it does without an opened file,
/// and the detail says what the second construction found.
fn neither(mut exact: Refusal, mut within: Refusal) -> Refusal {
    // What a step asks that contradicts itself is so whoever finds it.
    if within.undecided().is_some() || own_fault(&within) {
        return within;
    }
    // Where the exact builders found that the size asked for has no room, their
    // refusal stands as it is, code and text: a caller reads it to find what is
    // in the way and the largest size that works. What the other construction
    // found is kept as its cause.
    let no_room = matches!(
        exact.code,
        "fillet.radius-too-large"
            | "fillet.unsupported-overflow"
            | "fillet.contact-off-face"
            | "chamfer.unsupported-overflow"
    );
    let knows = ["; reaches face ", "; radius limit "]
        .iter()
        .any(|known| exact.detail.contains(known));
    if no_room || knows {
        return exact.with_cause(within);
    }
    if within.code == catallax_import::tolerant::edit::TOO_THICK {
        if exact.code == within.code {
            // One plain sentence for the same too-thick answer: the exact
            // limit when it is known, else the one found within a tolerance.
            if exact.detail.contains("the largest that works is") {
                within.detail.clone_from(&exact.detail);
            }
            return within.with_cause(exact);
        }
        within.detail = format!(
            "exact path refused: {}; within a tolerance: {}",
            exact.detail, within.detail
        );
        return within.with_cause(exact);
    }
    if matches!(
        within.code,
        "fillet.radius-too-large" | "chamfer.tolerant-clearance"
    ) {
        within.detail = format!(
            "exact path refused: {}; within a tolerance: {}",
            exact.detail, within.detail
        );
        return within.with_cause(exact);
    }
    exact.detail = format!(
        "{}; within a tolerance the step refused: {}",
        exact.detail, within.detail
    );
    if exact.code == "boolean.merge-ambiguous" {
        exact.detail.push_str(
            ". Rounded numbers in the part's file can cause this; for a part read from IGES, \
             a STEP file of it may take the step",
        );
    }
    exact.with_cause(within)
}

fn outward(op: &Operation, refusal: Refusal) -> Refusal {
    let limit_feature = matches!(
        op,
        Operation::Fillet { .. }
            | Operation::FilletVariable { .. }
            | Operation::FilletG2 { .. }
            | Operation::Shell { .. }
            | Operation::Thicken { .. }
    );
    let contact_refusal = refusal.code.starts_with("fillet.")
        || refusal.code.starts_with("shapes.rolling-")
        || refusal.code.starts_with("distance.")
        || refusal.code.starts_with("offset.");
    if limit_feature && contact_refusal && refusal.undecided().is_none() {
        crate::refusal_limit::unknown(refusal)
    } else {
        refusal
    }
}

/// Whether the exact builders refused where the fitted construction must
/// refuse too.
///
/// Both resolve the selection and its radius laws alike. So both refuse a
/// reference that names no edge or no single nearest one, a law that names
/// several edges or neither end of its edge, and laws that share an edge
/// or disagree at a shared end.
/// The fitted strip also cannot replace a failed rolling envelope at a
/// countersink mouth or land a proved off-face cylinder rail. No construction
/// makes good a step that is at fault itself ([`own_fault`]).
fn shared_refusal(refusal: &Refusal) -> bool {
    refusal.blocks_fitted_continuation()
        || own_fault(refusal)
        || matches!(
            refusal.code,
            "fillet.lost-edge"
                | "recipe.ambiguous-reference"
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
            if !numerical_fillet::rolls(overflow.as_ref(), *corner) {
                return Err(Some(numerical_fillet::closure_refusal()));
            }
            Ok(())
        }
        Operation::FilletVariable { edges, .. } => {
            let positive = |radius: &Rational| radius.sign() == catallax_numbers::Sign::Positive;
            edges.iter().try_for_each(|edge| {
                let radii = numerical_fillet::end_radii(&edge.radius).map_err(Some)?;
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
        // Either is cut within a tolerance where the exact cut refuses.
        Operation::Boolean { .. } | Operation::Hole { .. } => Ok(()),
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
        Err(Some(numerical)) => Some(numerical_fillet::both_refusals(exact.clone(), numerical)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// What a step says when both of its constructions refuse.
    #[test]
    fn a_second_refusal_is_not_thrown_away() {
        let exact = || Refusal::new("fillet.unsupported-topology", "no exact strip");
        // An attempt that ran out decided nothing, and says so.
        let spent = catallax_numbers::NotExact {
            bound: Rational::from_i64(1),
            code: "numbers.budget-exhausted",
            detail: "out of work".into(),
        };
        let ran_out = Refusal::from(spent);
        let both = neither(exact(), ran_out.clone());
        assert_eq!(both, ran_out);
        assert!(both.undecided().is_some());
        // An exact refusal that the size has no room stands, code and text.
        for code in [
            "chamfer.unsupported-overflow",
            "fillet.unsupported-overflow",
            "fillet.radius-too-large",
        ] {
            let full = Refusal::new(code, "reaches a neighbouring face");
            let second = Refusal::new("chamfer.tolerant-clearance", "wider than a face");
            let both = neither(full.clone(), second.clone());
            assert_eq!(
                (both.code, both.detail.as_str()),
                (code, full.detail.as_str())
            );
            assert_eq!(both.causes(), [second]);
        }
        // A strip too large keeps its code and its place.
        let large = Refusal::new("fillet.radius-too-large", "near (1.0000, 2.0000, 3.0000)");
        let both = neither(exact(), large);
        assert_eq!(both.code, "fillet.radius-too-large");
        assert_eq!(both.causes()[0].code, "fillet.unsupported-topology");
        assert!(both.detail.ends_with("near (1.0000, 2.0000, 3.0000)"));
        // Any other leaves the exact code and adds what it found.
        let other = Refusal::new("tolerant.gate", "a face crosses itself");
        let both = neither(exact(), other);
        assert_eq!(both.code, "fillet.unsupported-topology");
        assert_eq!(both.causes()[0].code, "tolerant.gate");
        assert!(both.detail.contains("a face crosses itself"));
        // A request that contradicts itself is told so, whichever finds it.
        let torn = Refusal::new("chamfer.conflicting-distances", "two references");
        assert_eq!(neither(exact(), torn.clone()), torn);
        // And it is not built another way.
        assert!(own_fault(&Refusal::new(
            "chamfer.conflicting-distances",
            ""
        )));
        assert!(!own_fault(&exact()));
        // A point as near to two edges may be at a cut of one edge.
        assert!(!own_fault(&Refusal::new("recipe.ambiguous-reference", "")));
    }
}
