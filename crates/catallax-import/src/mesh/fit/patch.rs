//! One spline face over a plane: the height of a smooth area above a plane that
//! all of its triangles face.
//!
//! The plane's own coordinates are the surface's parameters, so the face cannot
//! fold, its corners and edges have their parameters at once, and the fit is one
//! linear least-squares problem for the heights. A small weight on the bending
//! keeps it calm where the area does not reach (penalised splines; Eilers and
//! Marx, 1996). Knots are added only where the error asks for them.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::{CellRow, Cells, Heights};

use super::linalg::{V, add, band_solve, dot, mul, norm, sub};

/// Spans shorter than this share of the mesh's edges hold no more of the mesh.
const FINEST: f64 = 0.6;

/// What the bending costs at first, for spans and places in the mesh's edges: a wave
/// of four edges loses less than a hundredth of its height.
const CALM: f64 = 1e-3;

/// The most spans one face may have.
const MAX_CELLS: usize = 3_600;

/// A smooth surface given by its height over a plane: a bicubic spline.
#[derive(Clone, Debug, PartialEq)]
pub struct FreeFormSurface {
    origin: V,
    /// Two directions in the plane, and its normal, which points out of the material.
    axes: [V; 3],
    /// By millimetres along the first two directions.
    heights: Heights,
}

/// A point to come close to, in the plane's coordinates.
#[derive(Clone, Copy, Debug)]
pub(super) struct Sample {
    pub at: V,
    pub weight: f64,
    /// Whether it lies past the borders and only shows the way on.
    pub beyond: bool,
}

/// A point to go through, in the plane's coordinates, with the slopes to have there.
#[derive(Clone, Copy, Debug)]
pub(super) struct Tie {
    pub at: V,
    pub slope: Option<[f64; 2]>,
    /// How far the surface may pass from it, where not as the goal says.
    pub within: Option<f64>,
}

/// What a fit has to reach.
#[derive(Clone, Copy, Debug)]
pub(super) struct Goal {
    /// How far a sample may lie from the surface.
    pub near: f64,
    /// How far one may at worst, where finer knots bring it no nearer.
    pub enough: f64,
    /// How far a tie may.
    pub tied: f64,
    /// How far the normal at a tie may turn from the one asked for, as a sine. Knots
    /// are added for it, but no fit fails by it.
    pub turn: f64,
    /// The length of a usual edge of the mesh.
    pub edge: f64,
    /// How small the usual miss is to get, while knots still make it clearly
    /// smaller. What they do not take away is the mesh's own noise.
    pub usual: f64,
}

/// The plane's coordinates.
#[derive(Clone, Copy, Debug)]
pub(super) struct Frame {
    pub origin: V,
    pub axes: [V; 3],
}

impl Frame {
    pub fn local(&self, p: V) -> V {
        let d = sub(p, self.origin);
        self.axes.map(|a| dot(d, a))
    }
    pub fn world(&self, p: V) -> V {
        add(self.origin, self.vector(p))
    }
    pub fn vector(&self, v: V) -> V {
        add(
            add(mul(self.axes[0], v[0]), mul(self.axes[1], v[1])),
            mul(self.axes[2], v[2]),
        )
    }
}

/// How wide the span over a place of the plane is, each way.
pub(super) type Spans<'a> = &'a dyn Fn([f64; 2]) -> [f64; 2];

impl FreeFormSurface {
    pub(super) fn frame(&self) -> Frame {
        Frame {
            origin: self.origin,
            axes: self.axes,
        }
    }

    /// How many spans it has each way.
    pub fn spans(&self) -> [usize; 2] {
        self.heights.cells().count()
    }

    /// The full knot vectors of its two directions.
    pub fn knots(&self) -> [&[f64]; 2] {
        self.heights.knots().each_ref().map(Vec::as_slice)
    }

    /// Its control points, a row for each control along the first direction.
    pub fn controls(&self) -> Vec<Vec<[f64; 3]>> {
        let frame = self.frame();
        // Short numbers keep the checks of the written file quick.
        let place = |at| frame.world(at).map(|x| (x * GRID).round() / GRID);
        let rows = self.heights.controls().into_iter();
        rows.map(|row| row.into_iter().map(place).collect())
            .collect()
    }

    /// The height over a place of the plane.
    pub(super) fn height(&self, at: [f64; 2]) -> f64 {
        self.heights.jet(at).0
    }

    /// Its slopes over a place of the plane.
    pub(super) fn slope(&self, at: [f64; 2]) -> [f64; 2] {
        self.heights.jet(at).1
    }

    /// The signed distance of a point, and the unit normal at its foot.
    fn foot(&self, p: V) -> (f64, V) {
        let frame = self.frame();
        let [x, y, z] = frame.local(p);
        let (height, slope) = self.heights.jet([x, y]);
        let normal = |s: [f64; 2]| {
            let n = [-s[0], -s[1], 1.0];
            mul(n, 1.0 / norm(n))
        };
        let mut n = normal(slope);
        let mut d = (z - height) * n[2];
        // The surface bends away from its tangent plane.
        for _ in 0..3 {
            if d.abs() < 1e-3 {
                break;
            }
            let at = [x - d * n[0], y - d * n[1]];
            let (height, slope) = self.heights.jet(at);
            n = normal(slope);
            let next = dot([x - at[0], y - at[1], z - height], n);
            let settled = (next - d).abs() < 1e-6 * d.abs();
            d = next;
            if settled {
                break;
            }
        }
        (d, frame.vector(n))
    }

    pub(super) fn distance(&self, p: V) -> f64 {
        self.foot(p).0
    }

    pub(super) fn normal(&self, p: V) -> V {
        self.foot(p).1
    }

    /// Fits a surface to the first samples and through the ties, with no more knots
    /// than it takes to come as near to the second ones as the goal asks. The inner
    /// error is how far off the last one stays.
    ///
    /// With a surface to start from, the samples are what the function beside it gives for
    /// the spans of each round.
    pub(super) fn fit(
        frame: Frame,
        [all, judged]: [&[Sample]; 2],
        ties: &[Tie],
        start: Option<(&Self, &dyn Fn(Spans) -> Vec<Sample>)>,
        goal: Goal,
        dec: &mut Decider,
    ) -> Result<Result<Self, f64>, Refusal> {
        let mut samples = all.to_vec();
        let mut knots = match start {
            Some((s, _)) => {
                let mut knots = s.heights.knots().clone();
                for (i, k) in knots.iter_mut().enumerate() {
                    widen(k, range(all, ties, i));
                }
                knots
            }
            None => {
                let [x, y] = [0, 1].map(|i| range(all, ties, i));
                let (w, h) = (x[1] - x[0], y[1] - y[0]);
                let short = w.min(h).max(1e-9);
                [(x, w), (y, h)].map(|(range, width)| {
                    even(range, ((3.0 * width / short).round() as usize).clamp(3, 12))
                })
            }
        };
        let mut last = f64::INFINITY;
        let mut kept: Option<(f64, Self)> = None;
        let mut nearest: Option<(f64, Self)> = None;
        let mut seen: Option<Self> = None; // TRACE
        // How dear the bending is, and how fine a span may be, in the mesh's edges.
        // Where the mesh is rough or its triangles are uneven, both give way.
        let (mut calm, mut least) = (CALM, FINEST);
        for round in 0..20 {
            let Some(cells) = Cells::new(&knots) else {
                break;
            };
            if cells.count().iter().product::<usize>() > MAX_CELLS {
                break;
            }
            if let Some((_, places)) = start {
                samples = places(&|at| cells.sides(cells.cell(at)));
            }
            let [rows, row] = cells.controls();
            let band = 3 * row + 4;
            let solve = (rows * row * band * band) as u64;
            dec.charge_work((samples.len() + 4 * ties.len()) as u64 / 4 + solve / 4_000 + 1)?;
            let values = solved(
                cells,
                &samples,
                ties,
                goal.edge,
                calm * goal.edge.powi(4),
                start.map(|s| s.0),
            );
            let Some(heights) = values.and_then(|values| Heights::new(knots.clone(), values))
            else {
                break;
            };
            let surface = Self {
                origin: frame.origin,
                axes: frame.axes,
                heights,
            };
            let (worst, mut bad) = surface.misses(judged, ties, goal);
            let close = bad.is_empty();
            if round < 5 {
                bad.extend(surface.turned(ties, goal));
                bad.sort_unstable();
                bad.dedup();
            }
            if bad.is_empty() {
                let (usual, rough) = surface.usual(judged);
                if usual <= goal.usual {
                    return Ok(Ok(surface));
                }
                if let Some((_, before)) = kept.take_if(|k| usual > 0.7 * k.0) {
                    return Ok(Ok(before));
                }
                bad = rough;
                kept = Some((usual, surface.clone()));
            }
            last = worst;
            if std::env::var_os("FIT_TRACE").is_some() {
                seen = Some(surface.clone());
            } // TRACE
            if !close && worst <= nearest.as_ref().map_or(goal.enough, |n| n.0) {
                nearest = Some((worst, surface.clone()));
            }
            // Only a miss that is too large asks for spans as fine as the mesh.
            let finest = if close { 2.0 } else { least };
            let finer = surface.finer(&bad, finest * goal.edge);
            if close && finer == knots {
                return Ok(Ok(kept.map_or(surface, |k| k.1)));
            }
            // Beside its edges a face has few samples to hold finer spans.
            let floor = if start.is_some() { 0.1 } else { 1e-3 };
            if finer == knots && calm > floor * CALM {
                calm *= 0.03;
                least = f64::max(0.5 * least, 0.25 * FINEST);
                if start.is_none() {
                    // The mesh past the borders only shows the way on. Where it turns
                    // off up a wall it does not.
                    samples.retain(|s| !s.beyond || surface.miss(s.at) <= goal.near);
                }
                continue;
            }
            if finer == knots || round == 19 {
                break;
            }
            knots = finer;
        }
        if kept.is_none()
            && nearest.is_none()
            && start.is_some()
            && std::env::var_os("FIT_TRACE").is_some()
        {
            if let Some(s) = &seen {
                let far = |p: V| {
                    let (z, [dx, dy]) = s.heights.jet([p[0], p[1]]);
                    (p[2] - z) / (1.0 + dx * dx + dy * dy).sqrt()
                };
                let t = ties.iter().max_by(|a, b| {
                    (far(a.at).abs() / a.within.unwrap_or(goal.tied))
                        .total_cmp(&(far(b.at).abs() / b.within.unwrap_or(goal.tied)))
                });
                let m = judged
                    .iter()
                    .filter(|s| !s.beyond)
                    .max_by(|a, b| far(a.at).abs().total_cmp(&far(b.at).abs()));
                let first = start.unwrap().0;
                if let Some(path) =
                    std::env::var_os("FIT_DUMP").filter(|p| !std::path::Path::new(p).exists())
                {
                    use std::fmt::Write as _;
                    let mut out = String::new();
                    let _ = writeln!(out, "{:?}", s.heights.knots());
                    let _ = writeln!(
                        out,
                        "{:?}",
                        s.heights
                            .controls()
                            .concat()
                            .iter()
                            .map(|c| c[2])
                            .collect::<Vec<_>>()
                    );
                    let _ = writeln!(out, "{:?}", first.heights.knots());
                    let _ = writeln!(
                        out,
                        "{:?}",
                        first
                            .heights
                            .controls()
                            .concat()
                            .iter()
                            .map(|c| c[2])
                            .collect::<Vec<_>>()
                    );
                    let _ = writeln!(
                        out,
                        "{:?}",
                        samples
                            .iter()
                            .map(|s| [s.at[0], s.at[1], s.at[2], s.weight])
                            .collect::<Vec<_>>()
                    );
                    let _ = writeln!(
                        out,
                        "{:?}",
                        ties.iter()
                            .map(|t| {
                                let x = t.slope.unwrap_or([1e9; 2]);
                                [t.at[0], t.at[1], t.at[2], x[0], x[1]]
                            })
                            .collect::<Vec<_>>()
                    );
                    let _ = writeln!(
                        out,
                        "{:?}",
                        judged
                            .iter()
                            .filter(|s| !s.beyond)
                            .map(|s| s.at)
                            .collect::<Vec<_>>()
                    );
                    let _ = writeln!(out, "[{}, {}]", goal.edge, calm);
                    let _ = std::fs::write(path, out);
                }
                if let Some(m) = m {
                    let d = |p: &V| ((p[0] - m.at[0]).powi(2) + (p[1] - m.at[1]).powi(2)).sqrt();
                    let mut near: Vec<&Tie> = ties.iter().collect();
                    near.sort_by(|a, b| d(&a.at).total_cmp(&d(&b.at)));
                    let c = s.heights.cells();
                    let fc = first.heights.cells();
                    let q = [m.at[0], m.at[1]];
                    eprintln!(
                        "DUMP at {:.3?} world {:.3?} slope {:?} own {:?} cell {:?} firstcell {:?} calm {calm} least {least}",
                        m.at,
                        frame.world(m.at),
                        s.slope(q),
                        first.slope(q),
                        c.sides(c.cell(q)),
                        fc.sides(fc.cell(q))
                    );
                    for t in near.iter().take(9) {
                        let own = first.slope([t.at[0], t.at[1]]);
                        eprintln!(
                            "DUMP  tie d {:.3} at {:.3?} off {:.5} left {:.5} turn {:.3?} own {:.3?}",
                            d(&t.at),
                            [t.at[0], t.at[1]],
                            t.at[2] - first.height([t.at[0], t.at[1]]),
                            t.at[2] - s.height([t.at[0], t.at[1]]),
                            t.slope.map(|x| [x[0] - own[0], x[1] - own[1]]),
                            own
                        );
                    }
                    let mut near: Vec<&Sample> = samples.iter().collect();
                    near.sort_by(|a, b| d(&a.at).total_cmp(&d(&b.at)));
                    for t in near.iter().take(9) {
                        eprintln!(
                            "DUMP  cover d {:.3} at {:.3?} off {:.5} left {:.5}",
                            d(&t.at),
                            [t.at[0], t.at[1]],
                            t.at[2] - first.height([t.at[0], t.at[1]]),
                            t.at[2] - s.height([t.at[0], t.at[1]])
                        );
                    }
                }
                let ft = |p: V| {
                    let (z, [dx, dy]) = first.heights.jet([p[0], p[1]]);
                    (p[2] - z) / (1.0 + dx * dx + dy * dy).sqrt()
                };
                eprintln!(
                    "TRACE fit cells {:?} size {:?} edge {:.3} ties {} tie {:?} sample {:?}",
                    s.spans(),
                    s.heights.cells().size(),
                    goal.edge,
                    ties.len(),
                    t.map(|t| (
                        far(t.at),
                        ft(t.at),
                        t.within,
                        t.slope,
                        s.slope([t.at[0], t.at[1]]),
                        frame.world(t.at)
                    )),
                    m.map(|m| (far(m.at), ft(m.at), frame.world(m.at)))
                );
            }
        } // TRACE
        Ok(kept.or(nearest).map(|k| k.1).ok_or(last))
    }

    /// How far a point is off, by the height over its place.
    fn miss(&self, at: V) -> f64 {
        let (z, [dx, dy]) = self.heights.jet([at[0], at[1]]);
        (at[2] - z).abs() / (1.0 + dx.powi(2) + dy.powi(2)).sqrt()
    }

    /// The root mean square of the misses, and the spans with more than that.
    fn usual(&self, samples: &[Sample]) -> (f64, Vec<[usize; 2]>) {
        let cells = self.heights.cells();
        let mut of: std::collections::BTreeMap<[usize; 2], (f64, f64)> = Default::default();
        let (mut sum, mut count) = (0.0, 0.0);
        for s in samples.iter().filter(|s| !s.beyond) {
            let at = [s.at[0], s.at[1]];
            let (z, [dx, dy]) = self.heights.jet(at);
            let square = (s.at[2] - z).powi(2) / (1.0 + dx.powi(2) + dy.powi(2));
            sum += square;
            count += 1.0;
            let slot = of.entry(cells.cell(at)).or_default();
            slot.0 += square;
            slot.1 += 1.0;
        }
        let usual = (sum / f64::max(count, 1.0)).sqrt();
        let rough = of.into_iter().filter(|(_, (s, n))| (s / n).sqrt() > usual);
        (usual, rough.map(|(span, _)| span).collect())
    }

    /// The spans with a tie at which the normal turns too far.
    fn turned(&self, ties: &[Tie], goal: Goal) -> Vec<[usize; 2]> {
        let cells = self.heights.cells();
        let off = |t: &&Tie| {
            let own = self.slope([t.at[0], t.at[1]]);
            t.slope.is_some_and(|s| turn(own, s) > goal.turn)
        };
        let cell = |t: &Tie| cells.cell([t.at[0], t.at[1]]);
        ties.iter().filter(off).map(cell).collect()
    }

    /// The largest miss, and the spans with a sample or a tie too far off.
    fn misses(&self, samples: &[Sample], ties: &[Tie], goal: Goal) -> (f64, Vec<[usize; 2]>) {
        let cells = self.heights.cells();
        let mut worst = 0.0f64;
        let mut bad = Vec::new();
        let mut look = |at: V, limit: f64| {
            let (z, [dx, dy]) = self.heights.jet([at[0], at[1]]);
            let off = (at[2] - z).abs() * (1.0 / (1.0 + dx.powi(2) + dy.powi(2)).sqrt());
            if off > limit {
                worst = worst.max(off);
                bad.push(cells.cell([at[0], at[1]]));
            }
        };
        for s in samples.iter().filter(|s| !s.beyond) {
            look(s.at, goal.near);
        }
        for t in ties {
            look(t.at, t.within.unwrap_or(goal.tied));
        }
        bad.sort_unstable();
        bad.dedup();
        (worst, bad)
    }

    /// The knots with the spans halved that do not follow the mesh yet, in the
    /// direction in which the surface bends unevenly there.
    fn finer(&self, bad: &[[usize; 2]], finest: f64) -> [Vec<f64>; 2] {
        let cells = self.heights.cells();
        let mut halve: [Vec<usize>; 2] = Default::default();
        for &at in bad {
            let left = self.heights.uneven(at);
            let wide = cells.sides(at);
            for i in 0..2 {
                let other = 1 - i;
                let leads = left[i] > 0.2 * left[other] || wide[i] > 4.0 * wide[other];
                let can = wide[i] >= 2.0 * finest;
                let stuck = wide[other] < 2.0 * finest;
                if can && (leads || stuck) {
                    halve[i].push(at[i]);
                }
            }
        }
        for spans in &mut halve {
            spans.sort_unstable();
            spans.dedup();
        }
        self.heights.halved(&halve)
    }
}

/// A control's coordinate is written as a whole number of these to the millimetre.
const GRID: f64 = (1u64 << 30) as f64;

/// The sine of the angle between the normals of two slopes.
fn turn(a: [f64; 2], b: [f64; 2]) -> f64 {
    let (n, m) = ([-a[0], -a[1], 1.0], [-b[0], -b[1], 1.0]);
    norm(super::linalg::cross(n, m)) / (norm(n) * norm(m))
}

/// The range the points take in one direction, and a little more.
fn range(samples: &[Sample], ties: &[Tie], axis: usize) -> [f64; 2] {
    let all = samples
        .iter()
        .map(|s| s.at)
        .chain(ties.iter().map(|t| t.at));
    let [lo, hi] = all.fold([f64::INFINITY, f64::NEG_INFINITY], |[lo, hi], p| {
        [lo.min(p[axis]), hi.max(p[axis])]
    });
    let more = 0.01 * (hi - lo).max(1e-6);
    [lo - more, hi + more]
}

/// A knot vector with this many equal spans.
fn even([lo, hi]: [f64; 2], spans: usize) -> Vec<f64> {
    let mut knots = vec![lo; 3];
    knots.extend((0..=spans).map(|i| lo + (hi - lo) * i as f64 / spans as f64));
    knots.extend([hi; 3]);
    knots[spans + 3] = hi;
    knots
}

/// Moves the end knots out to hold the range.
fn widen(knots: &mut [f64], [lo, hi]: [f64; 2]) {
    let n = knots.len();
    if lo < knots[0] {
        knots[..4].fill(lo);
    }
    if hi > knots[n - 1] {
        knots[n - 4..].fill(hi);
    }
}

/// The heights that come closest to the samples, go through the ties and bend least.
/// The bending costs the same wherever the knots are, so narrow spans do not kink
/// where the mesh says nothing. Where there is a first fit, only what bends
/// differently costs.
fn solved(
    cells: Cells,
    samples: &[Sample],
    ties: &[Tie],
    edge: f64,
    bending: f64,
    first: Option<&FreeFormSurface>,
) -> Option<Vec<f64>> {
    let count = cells.controls();
    let n = count[0] * count[1];
    let width = 3 * count[1] + 4;
    // The lower half by rows, the diagonal last.
    let mut matrix = vec![0.0; n * width];
    let mut right = vec![0.0; n];
    let mut put = |cell: [usize; 2], row: &CellRow, weight: f64, value: f64| {
        let id = |k: usize| (cell[0] - 3 + k / 4) * count[1] + cell[1] - 3 + k % 4;
        for a in 0..16 {
            let w = weight * row[a];
            let i = id(a);
            right[i] += w * value;
            for (b, x) in row.iter().enumerate().take(a + 1) {
                matrix[i * width + width - 1 - (i - id(b))] += w * x;
            }
        }
    };
    let mean = samples.iter().map(|s| s.weight).sum::<f64>() / samples.len().max(1) as f64;
    if mean.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    for s in samples {
        let (cell, row) = cells.row([s.at[0], s.at[1]]);
        put(cell, &row, s.weight / mean, s.at[2]);
    }
    for t in ties {
        let (cell, [height, across, along]) = cells.row_and_slopes([t.at[0], t.at[1]]);
        // Far above the slopes: an edge that is missed is a gap.
        put(cell, &height, 1e5, t.at[2]);
        if let Some(slope) = t.slope {
            let w = 3e2 * edge * edge;
            put(cell, &across, w, slope[0]);
            put(cell, &along, w, slope[1]);
        }
    }
    let [w, h] = cells.size();
    let density = samples.len() as f64 / (w * h);
    cells.bends(bending * density, |cell, at, weight, [xx, xy, yy]| {
        let own = first.map_or([0.0; 3], |s| s.heights.bend(at));
        put(cell, &xx, weight, own[0]);
        put(cell, &xy, 2.0 * weight, own[1]);
        put(cell, &yy, weight, own[2]);
    });
    band_solve(&mut matrix, width, &mut right).then_some(right)
}

#[cfg(test)]
mod tests {
    use super::*;

    const FLAT: Frame = Frame {
        origin: [0.0; 3],
        axes: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    };

    fn sampled(f: impl Fn(f64, f64) -> f64, step: f64) -> Vec<Sample> {
        let n = (40.0 / step) as i32;
        (0..=n)
            .flat_map(|i| (0..=n).map(move |j| (f64::from(i) * step, f64::from(j) * step)))
            .map(|(x, y)| Sample {
                at: [x, y, f(x, y)],
                weight: 1.0,
                beyond: false,
            })
            .collect()
    }

    #[test]
    fn a_cubic_surface_comes_back_and_a_wave_takes_more_knots() {
        let goal = Goal {
            near: 1e-3,
            enough: 0.0,
            tied: 1e-4,
            edge: 1.0,
            turn: 1e-3,
            usual: f64::INFINITY,
        };
        let dec = &mut Decider::default();
        let cubic = |x: f64, y: f64| 0.001 * x * x * y / 40.0 - 0.02 * x * y / 4.0 + 3.0;
        let s = FreeFormSurface::fit(FLAT, [&sampled(cubic, 1.0); 2], &[], None, goal, dec)
            .unwrap()
            .unwrap();
        assert_eq!(s.spans(), [3, 3]);
        let wave = |x: f64, _: f64| 2.0 * libm::sin(x / 4.0);
        let s = FreeFormSurface::fit(FLAT, [&sampled(wave, 1.0); 2], &[], None, goal, dec)
            .unwrap()
            .unwrap();
        assert!(s.spans()[0] > 8 && s.spans()[1] <= 6, "{:?}", s.spans());
        for [x, y] in [[3.3, 7.1], [20.2, 30.7], [39.0, 0.4]] {
            assert!(s.distance([x, y, wave(x, y)]).abs() < 2e-3);
        }
    }

    #[test]
    fn ties_hold_where_the_samples_say_otherwise() {
        let goal = Goal {
            near: 0.05,
            enough: 0.0,
            tied: 1e-4,
            edge: 1.0,
            turn: 1e-3,
            usual: f64::INFINITY,
        };
        let bowl = |x: f64, y: f64| 0.01 * ((x - 20.0).powi(2) + (y - 20.0).powi(2));
        let ties: Vec<Tie> = (0..=80)
            .map(|i| {
                let y = f64::from(i) / 2.0;
                Tie {
                    at: [40.0, y, bowl(40.0, y) + 0.01],
                    slope: None,
                    within: None,
                }
            })
            .collect();
        let dec = &mut Decider::default();
        let s = FreeFormSurface::fit(FLAT, [&sampled(bowl, 1.0); 2], &ties, None, goal, dec)
            .unwrap()
            .unwrap();
        for t in &ties {
            assert!(s.distance(t.at).abs() < 1e-4);
        }
    }
}
