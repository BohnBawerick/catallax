//! Keeps every side of a drawn body between two triangles.
//!
//! Faces share the points of their edges, and a face's triangles may join two of
//! those points by a side across the face. Where two faces meet at a shallow angle
//! or a thin end, both can join the same two, each cutting the same corner off the
//! body. Four triangles then meet in one side, and the body is no longer closed
//! there, though every face covers itself. A face can do the same to itself across
//! its own seam. No finer edge cures it, as the points stay each other's nearest.
//! So a side between two shared points belongs to the face that has it first, and
//! the next face goes round it by a point of its own surface.
use std::collections::{BTreeMap, HashSet};

use spade::{Triangulation, handles::FixedFaceHandle, handles::InnerTag};

use super::imported::{Cdt, Node, on_trim};
use crate::PreviewMesh;

type Uv = [f64; 2];

fn ends(a: usize, b: usize) -> [usize; 2] {
    [a.min(b), a.max(b)]
}

/// The sides already drawn between points that faces share. It is only asked
/// whether it has one, so its order shows nowhere.
#[derive(Default)]
pub(super) struct Shared {
    /// The points made before any face, which its edges and corners are.
    points: usize,
    sides: HashSet<[usize; 2]>,
}

impl Shared {
    /// Before the first face: the chords of the body's edges.
    pub(super) fn of<F, E>(mesh: &PreviewMesh<F, E>) -> Self {
        let chords = mesh.edges.iter().flat_map(|edge| edge.vertices.windows(2));
        Self {
            points: mesh.positions.len(),
            sides: chords.map(|pair| ends(pair[0], pair[1])).collect(),
        }
    }

    /// The middles of those sides across a face that the body has already, or
    /// that the face itself has twice, given its triangles and its boundaries. A side to
    /// a pole can be one of the boundary by another place of the pole.
    pub(super) fn doubled(
        &self,
        cdt: &Cdt,
        triangles: &[FixedFaceHandle<InnerTag>],
        loops: &[Vec<Node>],
    ) -> Vec<Uv> {
        let mut bounds: BTreeMap<[usize; 2], u32> = BTreeMap::new();
        for pair in loops.iter().flat_map(|nodes| nodes.windows(2)) {
            *bounds.entry(ends(pair[0].mesh, pair[1].mesh)).or_default() += 1;
        }
        let mut own: BTreeMap<[usize; 2], u32> = BTreeMap::new();
        let mut across = Vec::new();
        for face in triangles {
            for side in cdt.face(*face).adjacent_edges() {
                let nodes = [side.from(), side.to()].map(|node| *node.data());
                let pair = ends(nodes[0].mesh, nodes[1].mesh);
                *own.entry(pair).or_default() += 1;
                if !on_trim(&side) {
                    across.push((pair, nodes.map(|node| node.uv)));
                }
            }
        }
        across
            .into_iter()
            .filter(|(pair, _)| {
                let bounds = bounds.get(pair).copied().unwrap_or_default();
                own[pair] > 2 || self.sides.contains(pair) && own[pair] > bounds
            })
            .map(|(_, [a, b])| std::array::from_fn(|axis| a[axis] * 0.5 + b[axis] * 0.5))
            .collect()
    }

    /// Whether the body has a side already.
    pub(super) fn has(&self, side: [usize; 2]) -> bool {
        self.sides.contains(&side)
    }

    /// Notes a finished face's sides between shared points.
    pub(super) fn add(&mut self, triangles: &[[usize; 3]]) {
        for &[a, b, c] in triangles {
            for pair in [ends(a, b), ends(b, c), ends(c, a)] {
                if pair[1] < self.points {
                    self.sides.insert(pair);
                }
            }
        }
    }
}
