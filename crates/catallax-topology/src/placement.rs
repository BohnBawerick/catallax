//! Where a copy of a body came from, and two bodies seen from one of them.
//!
//! Only how two bodies stand to each other matters to a question about both. A
//! turn that both share, by 30 degrees or into a general position in space,
//! fills every coordinate with roots or long fractions that say nothing about
//! the pair. A moved copy keeps its source and its motion, so the pair can be
//! rebuilt with the first body where it was made and the second moved by the
//! one motion that is left between them.

use crate::transform::{counterparts, placed_copy};
use crate::{BodyId, EdgeId, FaceId, Model};
use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::Isometry;
use std::collections::BTreeMap;

/// How a body was made from another one.
#[derive(Clone, Debug)]
pub struct Placement {
    /// The body it copies.
    pub source: BodyId,
    /// The motion from the source to the copy.
    pub map: Isometry,
}

/// Two bodies rebuilt where the first one was made.
#[derive(Clone, Debug)]
pub struct CommonFrame {
    /// Copies of the two bodies, with their face and edge names.
    pub bodies: [BodyId; 2],
    /// The motion that takes them back.
    pub back: Isometry,
    /// Each copy's faces, with the faces they stand for.
    pub faces: BTreeMap<FaceId, FaceId>,
    /// Each copy's edges, with the edges they stand for.
    pub edges: BTreeMap<EdgeId, EdgeId>,
}

/// Whether a motion keeps every model axis along one, so that it leaves the
/// numbers of a part as plain as they were.
pub(crate) fn keeps_axes(map: &Isometry) -> bool {
    map.rational_matrix().is_some_and(|rows| {
        rows.iter()
            .all(|row| row.iter().filter(|x| !x.is_zero()).count() == 1)
    })
}

/// The digits of the longest entry of a rational motion.
fn length(map: &Isometry) -> Option<u64> {
    let bits = |x: &Rational| x.numerator().bit_length().max(x.denominator().bit_length());
    let turn = map.rational_matrix()?;
    let shift = map.translation.rational_components()?;
    turn.iter().flatten().chain(&shift).map(|x| bits(x)).max()
}

/// The body that a chain of turned copies started from, and the motion from it.
/// A body that is no copy is its own, with no motion.
pub fn made_from(model: &Model, mut body: BodyId) -> (BodyId, Isometry) {
    let mut map = Isometry::identity();
    while let Some(placement) = model.placement(body) {
        map = placement.map.then(&map);
        body = placement.source;
    }
    (body, map)
}

/// Rebuilds two turned bodies where the first was made. Nothing where that
/// makes no number plainer: for a body that keeps the model axes, and for two
/// motions that have nothing in common.
pub fn common_frame(
    model: &mut Model,
    bodies: [BodyId; 2],
    dec: &mut Decider,
) -> Result<Option<CommonFrame>, Refusal> {
    if bodies[0] == bodies[1]
        || bodies
            .iter()
            .any(|&body| model.placement(body).is_none() || model.blend_base(body).is_some())
    {
        return Ok(None);
    }
    let [(first, back), (second, other)] = bodies.map(|body| made_from(model, body));
    if keeps_axes(&back) || keeps_axes(&other) {
        return Ok(None);
    }
    let left = other.then(&back.inverse()).reduced(dec)?;
    let plainer = match (length(&back), length(&other)) {
        // One motion is left in place of two, if it is no longer than both.
        (Some(a), Some(b)) => length(&left).is_some_and(|left| left <= a + b),
        // The first body gets its own numbers back, and the second is left with
        // one motion in place of two.
        (None, None) => true,
        _ => false,
    };
    if !plainer {
        return Ok(None);
    }
    let mut faces = BTreeMap::new();
    let mut edges = BTreeMap::new();
    let mut copies = Vec::with_capacity(2);
    for (body, source, map, motion) in [
        (bodies[0], first, Isometry::identity(), &back),
        (bodies[1], second, left, &other),
    ] {
        let copy = placed_copy(model, (source, &map), (body, motion.reversing()));
        let turned = map.reversing() != motion.reversing();
        if !keeps_axes(&map) {
            model.record_placement(copy, Placement { source, map });
        }
        let (own_faces, own_edges) = counterparts(model, copy, body, turned);
        faces.extend(own_faces);
        edges.extend(own_edges);
        copies.push(copy);
    }
    Ok(Some(CommonFrame {
        bodies: [copies[0], copies[1]],
        back,
        faces,
        edges,
    }))
}
