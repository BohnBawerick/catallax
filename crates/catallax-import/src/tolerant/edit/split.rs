//! The part of a solid on one side of a plane or of an open sheet.
//!
//! A half space is a body like any other as far as the solid reaches: a block
//! that stands on the plane and holds all of the solid on its side. So the part
//! above the plane is what the solid shares with that block, the part below is
//! the solid without it, and a face of the solid that lies in the plane is
//! settled as any two faces in one surface are.
//!
//! A sheet has no inside, and to close it would need faces that nobody asked for.
//! So the two bodies are cut along each other and the pieces told apart by what
//! bounds them ([`super::boolean::halves`]). Each half is judged as the solid
//! without the other, which holds the two to make up the whole and share nothing.

use catallax_numbers::{Decider, Refusal};
use catallax_recipe::Origin;

use super::geom::{Bounds, Frame, V, along, dot, sub};
use super::solid::{Solid, refuse};
use super::start::prism;

/// How far past the solid the block goes, as a share of the solid's size.
const PAST: f64 = 0.1;

/// The block that stands on a plane, on the side its normal points to, and
/// holds what a box has there. Its face in the plane carries `cut`.
pub(super) fn half_space(
    point: V,
    normal: V,
    bounds: &Bounds,
    cut: &[Origin],
) -> Result<Solid, Refusal> {
    let zero = || refuse("split.zero-normal", "the plane needs a direction");
    let f = Frame::new(point, normal, None).ok_or_else(zero)?;
    let mut own = Bounds::EMPTY;
    for corner in bounds.corners() {
        own.take([
            dot(sub(corner, point), f.x),
            dot(sub(corner, point), f.y),
            dot(sub(corner, point), f.z),
        ]);
    }
    let past = 1.0 + PAST * bounds.size();
    let own = own.grown(past);
    let high = own.high[2].max(past);
    let at = |[x, y]: [f64; 2], h: f64| along(along(along(point, f.x, x), f.y, y), f.z, h);
    let outline = [
        [own.low[0], own.low[1]],
        [own.high[0], own.low[1]],
        [own.high[0], own.high[1]],
        [own.low[0], own.high[1]],
    ];
    let ends = [0.0, high].map(|h| outline.iter().map(|q| at(*q, h)).collect());
    let mut block = prism(&ends).ok_or_else(zero)?;
    block.faces_mut()[0].origins = cut.to_vec();
    Ok(block)
}
