//! Closed edges a STEP reader can check only once they are cut in two.
use std::collections::{BTreeMap, BTreeSet};

use super::super::super::TolerantBody;
use crate::Surface;

/// The closed edges whose vertex another edge of the same plane face also uses.
///
/// A reader finds where the two edges touch from their curves and names the
/// place by the nearer end of each. A closed edge has one vertex at both ends,
/// and OpenCASCADE 8.0.1 looks for it at the edge's start only. It accepts a
/// touch found at the start, and calls the same touch found at the end
/// `IntersectingWires`. Rounding in the vertex decides which of the two it
/// finds. Each half of a cut edge has its own vertex at either end.
pub(super) fn touched(body: &TolerantBody) -> BTreeSet<usize> {
    let mut found = BTreeSet::new();
    for face in body.shells.iter().flat_map(|shell| &shell.faces) {
        if !matches!(face.surface, Surface::Plane(_)) {
            continue;
        }
        let uses = || {
            face.loops
                .iter()
                .flat_map(|boundary| &boundary.edges)
                .map(|usage| usage.edge)
        };
        let mut met = BTreeMap::<usize, BTreeSet<usize>>::new();
        for edge in uses() {
            for vertex in body.edges[edge].vertices {
                met.entry(vertex).or_default().insert(edge);
            }
        }
        found.extend(uses().filter(|&index| {
            let edge = &body.edges[index];
            let [start, end] = edge.vertices;
            start == end && !edge.degenerate && met[&start].len() > 1
        }));
    }
    found
}
