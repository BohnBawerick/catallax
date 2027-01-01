//! Two vertices made one, where a caller names them.

use super::*;
use crate::BodyEdit;

/// Sews the named pairs of vertices of a laid-out body, each `[keeper, removed]`.
///
/// Pairs must be disjoint: there is no transitive, nearest-neighbour or automatic gap
/// search. An edge that ended at the removed vertex ends at the keeper, where the two are
/// within `tolerance_mm` of each other. No curve and no copy of an edge is moved. Also gives
/// what was moved and how far. The caller still has to measure the body.
pub fn sewn(
    source: &BodyEdit,
    pairs: &[[usize; 2]],
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<(BodyEdit, Vec<NumericalRepair>), Refusal> {
    precision_allowed(dec)?;
    if tolerance_mm.sign() != Sign::Positive {
        return Err(bad("definition", "sewing needs a positive local tolerance"));
    }
    let count = source.vertices().len();
    let mut seen = BTreeSet::new();
    let mut onto: BTreeMap<usize, usize> = BTreeMap::new();
    let mut repairs = Vec::new();
    for &[keeper, removed] in pairs {
        dec.charge_work(1)?;
        if keeper >= count
            || removed >= count
            || keeper == removed
            || !seen.insert(keeper)
            || !seen.insert(removed)
        {
            return Err(bad(
                "definition",
                "sewing pairs must name disjoint distinct vertices",
            ));
        }
        let (before, after) = (source.position(removed)?, source.position(keeper)?);
        let movement = distance(&point_box(&before), &point_box(&after));
        if movement > *tolerance_mm {
            return Err(bad(
                "repair-tolerance-exceeded",
                "sewing gap exceeds the local tolerance",
            ));
        }
        if before != after {
            repairs.push(NumericalRepair::VertexMoved {
                vertex: source.vertex_key(removed).to_owned(),
                before,
                after,
                distance_upper_mm: movement,
            });
        }
        onto.insert(removed, keeper);
    }
    let mut sewn = source.clone();
    for edge in 0..source.edges().len() {
        dec.charge_work(1)?;
        for (end, vertex) in source.edge_ends(edge).into_iter().enumerate() {
            if let Some(keeper) = onto.get(&vertex) {
                let parameter = source.parameters(edge)[end].clone();
                sewn.move_end(edge, end, *keeper, parameter)?;
            }
        }
    }
    Ok((sewn, repairs))
}
