//! Which of many boxes meet, without looking at every two.

/// Every pair of boxes with a common point, in the order of a search of all
/// pairs. A sweep along the axis on which the boxes overlap least looks only at
/// pairs that share a stretch of it, so the work grows with the pairs that are
/// close and not with the square of the boxes. An end that is not a number keeps
/// its box beside every other.
pub(crate) fn near_pairs<const N: usize>(boxes: &[[[f64; 2]; N]]) -> Vec<(usize, usize)> {
    let boxes: Vec<[[f64; 2]; N]> = boxes
        .iter()
        .map(|bounds| {
            bounds.map(|[lo, hi]| {
                [
                    if lo.is_nan() { f64::NEG_INFINITY } else { lo },
                    if hi.is_nan() { f64::INFINITY } else { hi },
                ]
            })
        })
        .collect();
    let sweep = |axis: usize| {
        let mut order: Vec<usize> = (0..boxes.len()).collect();
        order.sort_unstable_by(|&a, &b| {
            boxes[a][axis][0]
                .total_cmp(&boxes[b][axis][0])
                .then(a.cmp(&b))
        });
        // How many of the later boxes in the order begin before each one ends.
        let ends: Vec<usize> = order
            .iter()
            .map(|&i| order.partition_point(|&j| boxes[j][axis][0] <= boxes[i][axis][1]))
            .collect();
        let pairs: usize = ends
            .iter()
            .enumerate()
            .map(|(at, end)| end.saturating_sub(at))
            .sum();
        (pairs, order, ends)
    };
    let Some((_, order, ends)) = (0..N).map(sweep).min_by_key(|(pairs, ..)| *pairs) else {
        return Vec::new();
    };
    let mut found = Vec::new();
    for (at, &a) in order.iter().enumerate() {
        for &b in order.get(at + 1..ends[at]).unwrap_or_default() {
            if (0..N).all(|axis| {
                let (p, q) = (boxes[a][axis], boxes[b][axis]);
                p[0] <= q[1] && q[0] <= p[1]
            }) {
                found.push((a.min(b), a.max(b)));
            }
        }
    }
    found.sort_unstable();
    found
}
