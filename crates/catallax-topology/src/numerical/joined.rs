//! Faces grouped by the edges they share.

use std::collections::BTreeMap;

/// The faces shared edges join, by their numbers, in the order of each group's
/// first face. `edges` gives the edges of a face.
pub fn joined_by_edges<K: Ord, E: IntoIterator<Item = K>>(
    faces: usize,
    edges: impl Fn(usize) -> E,
) -> Vec<Vec<usize>> {
    fn root(parents: &mut [usize], mut at: usize) -> usize {
        while parents[at] != at {
            parents[at] = parents[parents[at]];
            at = parents[at];
        }
        at
    }
    let mut parents: Vec<usize> = (0..faces).collect();
    let mut first = BTreeMap::new();
    for face in 0..faces {
        for edge in edges(face) {
            let other = *first.entry(edge).or_insert(face);
            let (a, b) = (root(&mut parents, face), root(&mut parents, other));
            parents[a.max(b)] = a.min(b);
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for face in 0..faces {
        let group = root(&mut parents, face);
        groups.entry(group).or_default().push(face);
    }
    groups.into_values().collect()
}
