//! A body of the one solid that is known within a tolerance, warped.

use super::{SourceGaps, Warp, WarpBounds, bad, below, warp};

use catallax_import::tolerant::edit::EditSolid;
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::{ChartedSurface, RationalAtlas, SplineSupport, Surface};
use catallax_topology::BodyEdit;
use catallax_topology::numerical::tolerance;

/// Bends or twists a body that is known within a tolerance. Every face and edge is refitted
/// as an exact body's are, with the same proof. The gaps of such a body are measured, and
/// so are those of the result. The faces keep their origins.
pub(crate) fn warped(
    solid: &EditSolid,
    map: &Warp,
    bounds: &WarpBounds,
    dec: &mut Decider,
) -> Result<EditSolid, Refusal> {
    let (model, body) = solid.to_model(dec)?;
    let within = Rational::from_f64_exact(solid.tolerance_mm())
        .ok_or_else(|| bad("the body has no tolerance"))?;
    let mut source = BodyEdit::of(&model, body)?;
    let shells = source.shells_of(body)?;
    for face in 0..source.faces().len() {
        dec.charge_work(1)?;
        if let Some(surface) = piece(source.surface(face), dec)? {
            source.set_surface(face, surface)?;
        }
    }
    let floor = crate::model_body::floor_mm(&source)?;
    let fitted = tolerance::own_fitted(&floor, None);
    let gaps = SourceGaps {
        proved: false,
        cap_mm: below(&fitted.cap_mm.max(within)),
        exact: false,
    };
    let target = fitted.target_mm.to_f64_nearest();
    let (mut made, _) = warp(&source, map, bounds, target, &gaps, dec)?;
    made.take_tolerances(&source)?;
    let (model, body) = made.finish(model.body(body).kind, &shells)?;
    EditSolid::of_refitted(&model, body, dec)
}

/// A spline surface as the one regular piece that a warp takes.
fn piece(surface: &Surface, dec: &mut Decider) -> Result<Option<Surface>, Refusal> {
    let Surface::Charted(ChartedSurface::Spline(patch)) = surface else {
        return Ok(None);
    };
    let pieces =
        RationalAtlas::partition_with_polynomial_bounds((**patch).clone(), [false; 2], dec)?;
    let [atlas] = <[_; 1]>::try_from(pieces).map_err(|_| {
        super::refusal(
            "deform.unsupported-face",
            "a spline surface of the body is not one regular piece",
        )
    })?;
    Ok(Some(Surface::BSpline(SplineSupport::RationalAtlas(atlas))))
}
