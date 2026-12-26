//! What a round or a bevel may change.
//!
//! A strip takes away, or fills, the wedge between itself and the two faces
//! beside its edge. Everything else of the body stays as it was: what stands
//! on those faces, what lies behind them, every face the strip does not reach.
//! The step that puts the strips in decides what goes by walking the boundary,
//! and a walk can go too far. So the body is compared with the one before, by
//! its boundary alone: a point of an old face that the new body lacks, and a
//! point of a new face that the old body lacks, must lie in the wedge of a
//! chosen edge ([`Wedge::holds`]). Two valid bodies whose boundaries agree
//! outside a region agree outside it.

use std::collections::BTreeMap;
use std::sync::Arc;

use catallax_numbers::{Decider, Refusal};

use super::geom::{Surface, V, dot};
use super::sheet::JOINT;
use super::solid::{Place, Read, Solid, refuse};
use super::strip::Wedge;

/// How near a point of one body is to a face of the other to be on it, in mm.
const ON: f64 = 1e-5;

/// The points a face is read at: some inside it, and the middle of each edge.
/// An edge may be as far off its face as its tolerance, so the middle is taken
/// on the face's surface.
fn points(read: &Read<'_>, face: usize) -> Vec<V> {
    let solid = read.solid;
    let surface = &solid.faces[face].surface;
    let mut out = read.points_in(face);
    out.truncate(4);
    let uses = solid.faces[face].loops.iter().flatten().take(32);
    out.extend(uses.map(|u| {
        let e = &solid.edges[u.edge];
        surface.point(surface.foot(e.curve.point(e.middle()), None).uv)
    }));
    out
}

/// Refuses a body that differs from the one before outside the wedges of the
/// chosen edges.
pub(super) fn judge(
    before: &Solid,
    after: &Solid,
    wedges: &[Wedge],
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let reads = [Read::new(before, dec)?, Read::new(after, dec)?];
    for k in 0..2 {
        let (from, to) = (&reads[k], &reads[1 - k]);
        // The other body's faces by their surface: a face that stays keeps it.
        let mut by: BTreeMap<*const Surface, Vec<usize>> = BTreeMap::new();
        for (g, face) in to.solid.faces.iter().enumerate() {
            by.entry(Arc::as_ptr(&face.surface)).or_default().push(g);
        }
        for (f, face) in from.solid.faces.iter().enumerate() {
            let all = points(from, f);
            dec.charge_work(1 + all.len() as u64)?;
            for x in all {
                let out = from.normal(f, x);
                let on = |g: usize| {
                    to.boxes[g].grown(ON).holds(x)
                        && to.solid.faces[g].surface.foot(x, None).signed.abs() <= ON
                        && to.beside(g, x, ON) != Place::Out
                        && dot(to.normal(g, x), out) > 0.5
                };
                let same = by.get(&Arc::as_ptr(&face.surface));
                if same.is_some_and(|faces| faces.iter().any(|g| on(*g)))
                    || (0..to.solid.faces.len()).any(on)
                    || wedges.iter().any(|wedge| wedge.holds(x, JOINT))
                {
                    continue;
                }
                let what = if k == 0 {
                    "takes away a face"
                } else {
                    "puts a face"
                };
                return Err(refuse(
                    "tolerant.check",
                    format!(
                        "the round or bevel {what} near ({:.4}, {:.4}, {:.4}), outside the \
                         wedge between its strip and the faces beside its edge",
                        x[0], x[1], x[2]
                    ),
                ));
            }
        }
    }
    Ok(())
}
