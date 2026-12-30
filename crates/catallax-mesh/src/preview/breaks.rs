//! Lines across a chart where its surface breaks off and goes on somewhere else.
//!
//! What is set off from a surface with a corner in it does so: either side of the
//! corner is moved along a normal of its own. Each side is drawn up to the line as it
//! lies, and the way from one to the other is closed by a strip. Where the line comes
//! to the face's boundary both sides end on the edge, which other faces share.
use std::collections::BTreeMap;

use catallax_numbers::{Decider, Refusal};
use spade::{
    Triangulation,
    handles::{FixedFaceHandle, InnerTag, VertexHandle},
};

use super::{
    chart::SAME_MM,
    imported::{Cdt, Node, SurfaceSamples, facing, middle_of, norm, on_trim, push, sub},
};
use crate::{PreviewMesh, PreviewOptions};

type P = [f64; 3];
type Uv = [f64; 2];

/// A triangle by its points, and its place in the triangulation if it has one.
pub(super) type Placed = ([usize; 3], Option<FixedFaceHandle<InnerTag>>);

/// The lines found so far.
pub(super) struct Breaks {
    /// Where they are along each axis.
    at: [Vec<f64>; 2],
    /// How far beside a line a place is that is no longer on it.
    beside: Uv,
}

/// Whether a point is on the face's boundary.
pub(super) fn on_boundary(node: VertexHandle<'_, Node, (), spade::CdtEdge<bool>, ()>) -> bool {
    node.out_edges().any(|side| on_trim(&side))
}

impl Breaks {
    pub(super) fn new(beside: Uv) -> Self {
        Self {
            at: [Vec::new(), Vec::new()],
            beside,
        }
    }

    pub(super) fn count(&self) -> usize {
        self.at.iter().map(Vec::len).sum()
    }

    /// Whether a place along an axis is on one of the lines across it.
    pub(super) fn has(&self, axis: usize, at: f64) -> bool {
        self.at[axis].iter().any(|line| *line - at == 0.0)
    }

    pub(super) fn add(&mut self, axis: usize, at: f64) {
        self.at[axis].push(at);
    }

    /// The hand of the lines it is on that a place is seen from, or `None` if it is on
    /// none.
    fn hand(&self, uv: Uv, from: Uv) -> Option<[bool; 2]> {
        let on = [0, 1].map(|axis| self.has(axis, uv[axis]));
        (on[0] || on[1]).then(|| [0, 1].map(|axis| on[axis] && from[axis] > uv[axis]))
    }

    /// A place, moved off the lines it is on to the side it is seen from. `None` if it is
    /// on none.
    pub(super) fn seen(&self, uv: Uv, from: Uv) -> Option<Uv> {
        self.hand(uv, from)?;
        Some(std::array::from_fn(|axis| {
            if !self.has(axis, uv[axis]) {
                uv[axis]
            } else if from[axis] > uv[axis] {
                uv[axis] + self.beside[axis]
            } else {
                uv[axis] - self.beside[axis]
            }
        }))
    }

    /// Gives the triangles on either side of a line points of their own there, and closes
    /// the way between them.
    pub(super) fn open<F, E>(
        &self,
        (cdt, chart): (&Cdt, &impl SurfaceSamples),
        same_sense: bool,
        triangles: &mut Vec<Placed>,
        (mesh, options): (&mut PreviewMesh<F, E>, &PreviewOptions),
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        if self.count() == 0 {
            return Ok(());
        }
        dec.charge_traversal(cdt.num_undirected_edges() as u64)?;
        let mut hands: BTreeMap<usize, Vec<([bool; 2], P, usize)>> = BTreeMap::new();
        let mut point = |node: VertexHandle<'_, Node, (), spade::CdtEdge<bool>, ()>, from: Uv| {
            let Node { uv, mesh: own } = *node.data();
            let (Some(hand), Some(seen)) = (self.hand(uv, from), self.seen(uv, from)) else {
                return Ok(own);
            };
            if on_boundary(node) {
                return Ok(own);
            }
            let known = hands.entry(own).or_default();
            if let Some((_, _, index)) = known.iter().find(|(other, ..)| *other == hand) {
                return Ok(*index);
            }
            let at = chart.position(seen, dec)?;
            let same = known.iter().find(|(_, p, _)| norm(sub(*p, at)) <= SAME_MM);
            let index = match same {
                Some((_, _, index)) => *index,
                None if known.is_empty() => {
                    mesh.positions[own] = at;
                    own
                }
                None => push(mesh, at, options)?,
            };
            known.push((hand, at, index));
            Ok::<_, Refusal>(index)
        };
        let mut drawn = vec![false; cdt.num_all_faces()];
        for (vertices, place) in triangles.iter_mut() {
            let Some(place) = *place else { continue };
            drawn[place.index()] = true;
            let nodes = cdt.face(place).vertices();
            let center = middle_of(nodes.map(|node| node.data().uv));
            let mut own = *vertices;
            for node in nodes {
                let to = point(node, center)?;
                for (own, was) in own.iter_mut().zip(*vertices) {
                    if was == node.data().mesh {
                        *own = to;
                    }
                }
            }
            *vertices = own;
        }
        // Round each gap as it would lie open in the chart.
        let mut gaps = Vec::new();
        for side in cdt.undirected_edges() {
            let side = side.as_directed();
            let within = [side, side.rev()].map(|side| drawn[side.face().index()]);
            if !side.is_constraint_edge() || on_trim(&side) || within.contains(&false) {
                continue;
            }
            let mut ends = [side.from(), side.to()];
            let [a, b] = ends.map(|end| end.data().uv);
            let along = |axis: &usize| a[*axis] - b[*axis] == 0.0 && self.has(*axis, a[*axis]);
            let Some(axis) = (0..2).find(along) else {
                continue;
            };
            if a[1 - axis] > b[1 - axis] {
                ends.swap(0, 1);
            }
            let middle: Uv = std::array::from_fn(|i| a[i] * 0.5 + b[i] * 0.5);
            let mut from = [middle; 2];
            from[0][axis] = f64::NEG_INFINITY;
            from[1][axis] = f64::INFINITY;
            let [low, high] = from;
            let [a, b] = ends;
            let mut gap = [
                point(a, low)?,
                point(a, high)?,
                point(b, high)?,
                point(b, low)?,
            ];
            if axis == 1 {
                gap.reverse();
            }
            gaps.push(gap);
        }
        // Where two lines cross, the strips leave a hole between their ends.
        for node in cdt.vertices() {
            let uv = node.data().uv;
            if self.has(0, uv[0]) && self.has(1, uv[1]) && !on_boundary(node) {
                let [low, high] = [f64::NEG_INFINITY, f64::INFINITY];
                gaps.push([
                    point(node, [low, low])?,
                    point(node, [high, low])?,
                    point(node, [high, high])?,
                    point(node, [low, high])?,
                ]);
            }
        }
        for [a, b, c, d] in gaps {
            for half in [[a, b, c], [a, c, d]] {
                if half[0] != half[1] && half[1] != half[2] && half[2] != half[0] {
                    triangles.push((facing(half, same_sense), None));
                }
            }
        }
        for (vertices, _) in triangles.iter_mut() {
            *vertices = facing(*vertices, true);
        }
        triangles.sort_unstable_by_key(|(vertices, _)| *vertices);
        Ok(())
    }
}
