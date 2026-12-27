//! No step gives out a solid that has no volume.
//!
//! A face cut from a spline patch is read in the patch's parameters. Structure,
//! display and overlap checks do not read it that way, so a solid whose edges run
//! the wrong way round there, or are known by a place on another patch, passes
//! them all. Only a measurement shows it. Each step that leaves such a face
//! therefore measures its solid once, coarsely.

use catallax_numbers::{Decider, Rational, Refusal, Sign};
use catallax_topology::{BodyId, BodyKind, Model};

/// The refusal of a step whose solid has no volume.
pub(crate) const NO_VOLUME: &str = "feature.no-volume";

/// Refuses a solid with cut patch faces that has no positive volume. A solid
/// that a time, work or precision limit leaves unmeasured, or with another face
/// that no measurement covers, is not judged.
pub(crate) fn check(model: &Model, body: BodyId, dec: &mut Decider) -> Result<(), Refusal> {
    if model.body(body).kind != BodyKind::Solid || !catallax_boolean::has_cut_patch(model, body) {
        return Ok(());
    }
    let accuracy = catallax_measure::Accuracy {
        relative: Rational::one().mul_pow2(-4),
        absolute: Rational::zero(),
    };
    let measured = catallax_numbers::refund_on_refusal(|| {
        catallax_measure::volume(model, body, &accuracy, dec)
    });
    match measured {
        Ok(volume) if volume.value.hi.sign() == Sign::Positive => Ok(()),
        Ok(volume) => Err(Refusal::new(
            NO_VOLUME,
            format!(
                "the solid measures {} to {} cubic millimetres",
                volume.value.lo, volume.value.hi
            ),
        )),
        Err(refusal) if refusal.code == "numbers.deadline" => Err(refusal),
        Err(refusal)
            if matches!(
                refusal.code,
                "numbers.operation-budget" | "numbers.precision-limit"
            ) || refusal.code.starts_with("measure.unsupported") =>
        {
            Ok(())
        }
        Err(refusal) => Err(Refusal::new(
            NO_VOLUME,
            format!("{}: {}", refusal.code, refusal.detail),
        )),
    }
}
