//! The walls a recipe builds a little past the angle it asks for.

use catallax_numbers::{Decider, Rational, Refusal, WallSlope};
use catallax_recipe::{HoleDepth, HoleHead, HoleTip, Operation, Recipe, StepId};

/// An asked angle that [`WallSlope`] replaces by an exact rational slope.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BuiltSlope {
    /// The step that asks for the angle.
    pub step: StepId,
    /// The angle as the step states it, in degrees: from the pull direction
    /// for a taper or a draft, and the full cone angle for a hole.
    pub asked_degrees: Rational,
    /// The built angle is larger in size, by at most this many degrees.
    pub excess_degrees: Rational,
}

/// Every angle of the recipe that is not built exactly as asked, in step order.
/// The slope depends on the angle alone, so this needs no evaluation.
pub fn built_slopes(recipe: &Recipe, dec: &mut Decider) -> Result<Vec<BuiltSlope>, Refusal> {
    let mut found = Vec::new();
    for step in &recipe.steps {
        let angles = match &step.op {
            Operation::ExtrudeTapered { angle, .. } | Operation::Draft { angle, .. } => {
                vec![(angle.value(), false)]
            }
            Operation::Hole {
                depth, tip, head, ..
            } => {
                let mut angles = Vec::new();
                if let Some(HoleHead::Countersink { angle, .. }) = head {
                    angles.push((angle.value(), true));
                }
                if let (HoleDepth::Blind(_), HoleTip::Cone(angle)) = (depth, tip) {
                    angles.push((angle.value(), true));
                }
                angles
            }
            _ => continue,
        };
        for (asked, full) in angles {
            let shift = i64::from(full);
            let slope = WallSlope::new(&asked.mul_pow2(-shift), dec)?;
            if !slope.excess_degrees().is_zero() {
                found.push(BuiltSlope {
                    step: step.id.clone(),
                    asked_degrees: asked.clone(),
                    excess_degrees: slope.excess_degrees().mul_pow2(shift),
                });
            }
        }
    }
    Ok(found)
}
