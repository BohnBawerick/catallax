//! Curves and surfaces that no simpler kind holds, fitted once with cubics.

use super::geom::{Node, Patch, Spline, V, dist};

/// How far a fitted curve or surface may stray, in millimetres.
pub(crate) const FIT: f64 = 2e-6;
/// The share of the last fit's error that halving its pieces leaves at most, unless the
/// surface is torn.
const TORN: f64 = 0.6;
/// The most pieces of a fitted curve.
const MOST: usize = 512;

/// A cubic through points of a curve, with more of them until it keeps to the
/// curve. `at` gives a point and its slope, and `breaks` where the curve begins,
/// may change its law and ends.
pub(crate) fn curve(mut at: Vec<f64>, of: &mut dyn FnMut(f64) -> [V; 2]) -> Option<Spline<3>> {
    let [low, high] = [*at.first()?, *at.last()?];
    // The slope on either side of a break, where a corner may stand.
    let step = 1e-9 * (high - low);
    while at.len() <= MOST {
        catallax_numbers::tick();
        let nodes: Vec<Node<3>> = at
            .iter()
            .enumerate()
            .map(|(k, &t)| {
                // Within the pieces there, however little of the parameter they take.
                let beside =
                    |to: Option<&f64>| to.map_or(0.0, |to| (0.25 * (to - t)).clamp(-step, step));
                let ways = [at[..k].last(), at.get(k + 1)].map(beside);
                let [before, after] = ways.map(|way| of(t + way)[1]);
                Node {
                    t,
                    p: of(t)[0],
                    d: [before, after],
                }
            })
            .collect();
        let fit = Spline::hermite(&nodes);
        let mut more = Vec::with_capacity(at.len());
        for pair in at.windows(2) {
            more.push(pair[0]);
            let off = [0.25, 0.5, 0.75].into_iter().any(|s| {
                let t = pair[0] + s * (pair[1] - pair[0]);
                let gap = dist(fit.at(t).0, of(t)[0]);
                gap.is_nan() || gap > FIT
            });
            if off {
                more.push(0.5 * (pair[0] + pair[1]));
            }
        }
        more.push(high);
        if more.len() == at.len() {
            return Some(fit);
        }
        at = more;
    }
    None
}

/// Bicubic pieces through points of a surface, with more of them until they keep
/// to it. Neighbours share the points of the side between them. `cells` says
/// where the surface begins, may change its law and ends in each parameter. `None` where
/// it is torn or bends more than so many pieces can follow.
pub(crate) fn surface(
    [mut us, mut vs]: [Vec<f64>; 2],
    of: &mut dyn FnMut([f64; 2]) -> V,
) -> Option<Patch> {
    // The controls of the cubic through four even points.
    let cubic = |p: [V; 4]| -> [V; 4] {
        let mix = |w: [f64; 4]| {
            std::array::from_fn(|i| (0..4).map(|k| w[k] * p[k][i]).sum::<f64>() / 6.0)
        };
        [
            p[0],
            mix([-5.0, 18.0, -9.0, 2.0]),
            mix([2.0, -9.0, 18.0, -5.0]),
            p[3],
        ]
    };
    // How far the last fit was off, and how often halving hardly helped.
    let (mut before, mut stuck) = (f64::INFINITY, 0);
    while us.len() * vs.len() <= 1 << 14 {
        catallax_numbers::tick();
        let thirds = |at: &[f64]| -> Vec<f64> {
            let mut out: Vec<f64> = at
                .windows(2)
                .flat_map(|w| (0..3).map(|k| w[0] + (w[1] - w[0]) * f64::from(k) / 3.0))
                .collect();
            out.push(at[at.len() - 1]);
            out
        };
        let (across, along) = (thirds(&us), thirds(&vs));
        let points: Vec<Vec<V>> = across
            .iter()
            .map(|u| along.iter().map(|v| of([*u, *v])).collect())
            .collect();
        if points.iter().flatten().flatten().any(|x| !x.is_finite()) {
            return None;
        }
        // Along each row, then down each column.
        let mut controls = points;
        for row in &mut controls {
            for k in (0..row.len() - 1).step_by(3) {
                catallax_numbers::tick();
                let own = cubic([row[k], row[k + 1], row[k + 2], row[k + 3]]);
                row[k..k + 4].copy_from_slice(&own);
            }
        }
        for j in 0..along.len() {
            for k in (0..across.len() - 1).step_by(3) {
                let own = cubic(std::array::from_fn(|i| controls[k + i][j]));
                for (i, c) in own.into_iter().enumerate() {
                    catallax_numbers::tick();
                    controls[k + i][j] = c;
                }
            }
        }
        let knots = |at: &[f64]| -> Vec<f64> {
            let mut out = vec![at[0]];
            out.extend(at.iter().flat_map(|t| [*t; 3]));
            out.push(at[at.len() - 1]);
            out
        };
        let fit = Patch {
            degree: [3, 3],
            knots: [knots(&us), knots(&vs)],
            controls,
            weights: None,
            samples: Default::default(),
        };
        // Between the points along one parameter, on the points of the
        // other: that parameter's own error.
        let mut split = [vec![false; us.len() - 1], vec![false; vs.len() - 1]];
        let mut most = 0.0f64;
        for (i, u) in us.windows(2).enumerate() {
            for (j, v) in vs.windows(2).enumerate() {
                for (a, b) in [
                    (1, 1),
                    (1, 3),
                    (1, 5),
                    (3, 1),
                    (3, 3),
                    (3, 5),
                    (5, 1),
                    (5, 3),
                    (5, 5),
                ] {
                    let at = |w: &[f64], k: i32| w[0] + (w[1] - w[0]) * f64::from(k) / 6.0;
                    for (axis, uv) in [(0, [at(u, a), at(v, b - 1)]), (1, [at(u, a - 1), at(v, b)])]
                    {
                        catallax_numbers::tick();
                        let gap = dist(fit.at(uv).0, of(uv));
                        split[axis][[i, j][axis]] |= gap.is_nan() || gap > 0.5 * FIT;
                        most = most.max(gap);
                    }
                }
            }
        }
        if split.iter().flatten().all(|split| !split) {
            return Some(fit);
        }
        // A cubic over half a piece is sixteen times closer, and even at a corner twice.
        // Where it is neither, the surface is torn and no fit gets there.
        stuck = if most > TORN * before { stuck + 1 } else { 0 };
        if stuck == 3 {
            return None;
        }
        before = most;
        for (cells, split) in [&mut us, &mut vs].into_iter().zip(split) {
            let mut more = Vec::with_capacity(cells.len());
            for (pair, split) in cells.windows(2).zip(split) {
                catallax_numbers::tick();
                more.push(pair[0]);
                if split {
                    more.push(0.5 * (pair[0] + pair[1]));
                }
            }
            more.push(cells[cells.len() - 1]);
            *cells = more;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::geom::{along, cross, unit};
    use super::*;

    /// The flank of a thread has as many arcs as its turns need, here 80 as in public
    /// part 00002619, and its offset takes several pieces for each.
    #[test]
    fn an_offset_of_the_flank_of_a_long_thread_is_followed() {
        const ARC: f64 = 0.2 * std::f64::consts::PI;
        const RISE: f64 = 2.5;
        let mut flank = |[u, v]: [f64; 2]| -> V {
            let (sin, cos) = (v * ARC).sin_cos();
            let r = 5.0 + 8.0 * u;
            // Square to the way out and to the way round.
            let normal = cross(
                [8.0 * cos, 8.0 * sin, 9.0],
                [-r * ARC * sin, r * ARC * cos, RISE],
            );
            let place = [r * cos, r * sin, 9.0 * u + RISE * v];
            along(place, unit(normal).unwrap(), 1.27)
        };
        let arcs = (0..=80).map(f64::from).collect();
        let fit = surface([vec![0.0, 1.0], arcs], &mut flank).expect("a fit");
        assert!(fit.controls[0].len() > 3 * MOST);
        for uv in [[0.03, 0.07], [0.51, 40.4], [0.97, 79.9]] {
            assert!(dist(fit.at(uv).0, flank(uv)) < FIT, "{uv:?}");
        }
    }
}
