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
        Err(refusal) => {
            let detail = refusal.detail.clone();
            Err(Refusal::new(NO_VOLUME, detail).with_cause(refusal))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{RationalPatch, SplineSupport, Surface};
    use std::collections::BTreeMap;

    /// The fault this step looks for, planted: the wall is on a copy of its
    /// patch, so that its ring is known by a place on another one.
    #[test]
    fn a_solid_whose_ring_is_on_another_patch_is_refused() {
        let recipe = catallax_recipe::Recipe::parse(
            r#"{"format":"catallax-recipe/6","name":"planted","result":"joined","steps":[
            {"id":"section","op":"sketch","plane":{"rotation":["1","1","0","0"],"translation":["0","0","0"]},
             "loops":[[{"kind":"bezier","id":"wall","controls":[["2","4"]],"to":["4","0"]},
                       {"kind":"line","id":"floor","to":["0","0"]}]]},
            {"id":"target","op":"extrude","profile":"section","direction":["0","1","0"],"distance":"4"},
            {"id":"profile","op":"sketch","plane":{"rotation":["1","0","0","0"],"translation":["21/10","19/10","6"]},
             "loops":[[{"kind":"circle","id":"round","centre":["0","0"],"radius":"1/2"}]]},
            {"id":"boss","op":"extrude_from","target":"target","profile":"profile",
             "start":{"face":{"step":"target","role":{"side":{"segment":"wall"}}}},
             "direction":["0","0","-1"],"distance":"-2"},
            {"id":"joined","op":"boolean","kind":"union","target":"target","tool":"boss"}]}"#,
        )
        .unwrap();
        let dec = &mut Decider::default();
        let built = crate::evaluate(&recipe, dec).unwrap();
        let mut model = built.model.clone();
        check(&model, built.result, dec).unwrap();
        let mut copies = BTreeMap::new();
        for face in model.faces_of_body(built.result) {
            let surface = model.face(face).surface;
            let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
                model.geom().surface(surface)
            else {
                continue;
            };
            let copy = RationalPatch::new(patch.carrier().clone(), dec).unwrap();
            let copy = Surface::BSpline(SplineSupport::RationalPatch(copy));
            copies.insert(surface, model.geom_mut().add_surface(copy));
        }
        assert!(!copies.is_empty());
        let planted = catallax_topology::substituted_body(
            &mut model,
            built.result,
            copies,
            BTreeMap::new(),
            BTreeMap::new(),
        );
        assert!(model.check(planted).is_empty());
        assert_eq!(check(&model, planted, dec).unwrap_err().code, NO_VOLUME);
        let faults = catallax_boolean::check_body(&model, planted, dec).unwrap();
        assert!(
            faults
                .iter()
                .any(|fault| fault.code == "topology.patch-boundary")
        );
    }
}
