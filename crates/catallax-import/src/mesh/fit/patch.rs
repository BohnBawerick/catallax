//! One spline face over a plane: the height of a smooth area above a plane that
//! all of its triangles face.
//!
//! The plane's own coordinates are the surface's parameters, so the face cannot
//! fold, its corners and edges have their parameters at once, and the fit is one
//! linear least-squares problem for the heights. A small weight on the bending
//! keeps it calm where the area does not reach (penalised splines; Eilers and
//! Marx, 1996). Knots are added only where the error asks for them.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::{Axis, Knot};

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
    /// The full knot vectors, in millimetres along the first two directions.
    knots: [Vec<f64>; 2],
    /// Heights of the controls, one row after another along the second direction.
    heights: Vec<f64>,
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
}

/// What a fit has to reach.
#[derive(Clone, Copy, Debug)]
pub(super) struct Goal {
    /// How far a sample may lie from the surface.
    pub near: f64,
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

/// The height and its slopes.
struct Jet {
    z: f64,
    slope: [f64; 2],
}

impl FreeFormSurface {
    pub(super) fn frame(&self) -> Frame {
        Frame {
            origin: self.origin,
            axes: self.axes,
        }
    }

    /// How many spans it has each way.
    pub fn spans(&self) -> [usize; 2] {
        self.knots.each_ref().map(|k| k.len() - 7)
    }

    /// The full knot vectors of its two directions.
    pub fn knots(&self) -> [&[f64]; 2] {
        self.knots.each_ref().map(Vec::as_slice)
    }

    /// Its control points, a row for each control along the first direction.
    pub fn controls(&self) -> Vec<Vec<[f64; 3]>> {
        let frame = self.frame();
        // A linear function's control is its value at the mean of three knots.
        let mean = |k: &[f64], i: usize| (k[i + 1] + k[i + 2] + k[i + 3]) / 3.0;
        let count = self.knots.each_ref().map(|k| k.len() - 4);
        (0..count[0])
            .map(|i| {
                (0..count[1])
                    .map(|j| {
                        let z = self.heights[i * count[1] + j];
                        let at = [mean(&self.knots[0], i), mean(&self.knots[1], j), z];
                        // Short numbers keep the checks of the written file quick.
                        frame.world(at).map(|x| (x * GRID).round() / GRID)
                    })
                    .collect()
            })
            .collect()
    }

    fn jet(&self, at: [f64; 2]) -> Jet {
        let count = self.knots.each_ref().map(|k| k.len() - 4);
        let inside: [f64; 2] =
            std::array::from_fn(|i| at[i].clamp(self.knots[i][0], self.knots[i][count[i]]));
        let axes: [Axis; 2] =
            std::array::from_fn(|i| Axis::taken(3, &self.knots[i], &[], count[i]));
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(inside[i], Knot::Starts));
        let [b, db] = axes[0].rows::<2>(spans[0], inside[0]);
        let [c, dc] = axes[1].rows::<2>(spans[1], inside[1]);
        let (mut z, mut slope) = (0.0, [0.0; 2]);
        for i in 0..4 {
            let row = (spans[0] - 3 + i) * count[1] + spans[1] - 3;
            let (mut value, mut along) = (0.0, 0.0);
            for j in 0..4 {
                let h = self.heights[row + j];
                value += c[j] * h;
                along += dc[j] * h;
            }
            z += b[i] * value;
            slope[0] += db[i] * value;
            slope[1] += b[i] * along;
        }
        // Past its own knots it goes straight on.
        for i in 0..2 {
            z += slope[i] * (at[i] - inside[i]);
        }
        Jet { z, slope }
    }

    /// The second derivatives of the height, none past its own knots.
    fn bend(&self, at: [f64; 2]) -> [f64; 3] {
        let count = self.knots.each_ref().map(|k| k.len() - 4);
        if (0..2).any(|i| at[i] < self.knots[i][0] || at[i] > self.knots[i][count[i]]) {
            return [0.0; 3];
        }
        let axes: [Axis; 2] =
            std::array::from_fn(|i| Axis::taken(3, &self.knots[i], &[], count[i]));
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(at[i], Knot::Starts));
        let b = axes[0].rows::<3>(spans[0], at[0]);
        let c = axes[1].rows::<3>(spans[1], at[1]);
        let sum = |i: usize, j: usize| -> f64 {
            (0..16)
                .map(|k| {
                    let row = (spans[0] - 3 + k / 4) * count[1] + spans[1] - 3;
                    b[i][k / 4] * c[j][k % 4] * self.heights[row + k % 4]
                })
                .sum()
        };
        [sum(2, 0), sum(1, 1), sum(0, 2)]
    }

    /// The height over a place of the plane.
    pub(super) fn height(&self, at: [f64; 2]) -> f64 {
        self.jet(at).z
    }

    /// Its slopes over a place of the plane.
    pub(super) fn slope(&self, at: [f64; 2]) -> [f64; 2] {
        self.jet(at).slope
    }

    /// The signed distance of a point, and the unit normal at its foot.
    fn foot(&self, p: V) -> (f64, V) {
        let frame = self.frame();
        let [x, y, z] = frame.local(p);
        let jet = self.jet([x, y]);
        let normal = |s: [f64; 2]| {
            let n = [-s[0], -s[1], 1.0];
            mul(n, 1.0 / norm(n))
        };
        let mut n = normal(jet.slope);
        let mut d = (z - jet.z) * n[2];
        // The surface bends away from its tangent plane.
        for _ in 0..3 {
            if d.abs() < 1e-3 {
                break;
            }
            let at = [x - d * n[0], y - d * n[1]];
            let jet = self.jet(at);
            n = normal(jet.slope);
            let next = dot([x - at[0], y - at[1], z - jet.z], n);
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
    pub(super) fn fit(
        frame: Frame,
        [all, judged]: [&[Sample]; 2],
        ties: &[Tie],
        start: Option<&Self>,
        goal: Goal,
        dec: &mut Decider,
    ) -> Result<Result<Self, f64>, Refusal> {
        let mut samples = all.to_vec();
        let mut knots = match start {
            Some(s) => {
                let mut knots = s.knots.clone();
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
        // How dear the bending is, and how fine a span may be, in the mesh's edges.
        // Where the mesh is rough or its triangles are uneven, both give way.
        let (mut calm, mut least) = (CALM, FINEST);
        for round in 0..20 {
            let cells = (knots[0].len() - 7) * (knots[1].len() - 7);
            if cells > MAX_CELLS {
                break;
            }
            let count = knots.each_ref().map(|k| k.len() - 4);
            let band = 3 * count[1] + 4;
            let solve = (count[0] * count[1] * band * band) as u64;
            dec.charge_work((samples.len() + 4 * ties.len()) as u64 / 4 + solve / 4_000 + 1)?;
            let Some(heights) = solved(
                &knots,
                &samples,
                ties,
                goal.edge,
                calm * goal.edge.powi(4),
                start,
            ) else {
                break;
            };
            let surface = Self {
                origin: frame.origin,
                axes: frame.axes,
                knots: knots.clone(),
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
        Ok(kept.map(|k| k.1).ok_or(last))
    }

    /// How far a point is off, by the height over its place.
    fn miss(&self, at: V) -> f64 {
        let jet = self.jet([at[0], at[1]]);
        (at[2] - jet.z).abs() / (1.0 + jet.slope[0].powi(2) + jet.slope[1].powi(2)).sqrt()
    }

    /// The root mean square of the misses, and the spans with more than that.
    fn usual(&self, samples: &[Sample]) -> (f64, Vec<[usize; 2]>) {
        let axes: [Axis; 2] =
            std::array::from_fn(|i| Axis::taken(3, &self.knots[i], &[], self.knots[i].len() - 4));
        let mut of: std::collections::BTreeMap<[usize; 2], (f64, f64)> = Default::default();
        let (mut sum, mut count) = (0.0, 0.0);
        for s in samples.iter().filter(|s| !s.beyond) {
            let jet = self.jet([s.at[0], s.at[1]]);
            let lean = 1.0 + jet.slope[0].powi(2) + jet.slope[1].powi(2);
            let square = (s.at[2] - jet.z).powi(2) / lean;
            sum += square;
            count += 1.0;
            let span = std::array::from_fn(|i| axes[i].span(s.at[i], Knot::Starts));
            let slot = of.entry(span).or_default();
            slot.0 += square;
            slot.1 += 1.0;
        }
        let usual = (sum / f64::max(count, 1.0)).sqrt();
        let rough = of.into_iter().filter(|(_, (s, n))| (s / n).sqrt() > usual);
        (usual, rough.map(|(span, _)| span).collect())
    }

    /// The spans with a tie at which the normal turns too far.
    fn turned(&self, ties: &[Tie], goal: Goal) -> Vec<[usize; 2]> {
        let axes: [Axis; 2] =
            std::array::from_fn(|i| Axis::taken(3, &self.knots[i], &[], self.knots[i].len() - 4));
        let off = |t: &&Tie| {
            let own = self.jet([t.at[0], t.at[1]]).slope;
            t.slope.is_some_and(|s| turn(own, s) > goal.turn)
        };
        ties.iter()
            .filter(off)
            .map(|t| std::array::from_fn(|i| axes[i].span(t.at[i], Knot::Starts)))
            .collect()
    }

    /// The largest miss, and the spans with a sample or a tie too far off.
    fn misses(&self, samples: &[Sample], ties: &[Tie], goal: Goal) -> (f64, Vec<[usize; 2]>) {
        let axes: [Axis; 2] =
            std::array::from_fn(|i| Axis::taken(3, &self.knots[i], &[], self.knots[i].len() - 4));
        let mut worst = 0.0f64;
        let mut bad = Vec::new();
        let mut look = |at: V, limit: f64| {
            let jet = self.jet([at[0], at[1]]);
            let lean = 1.0 / (1.0 + jet.slope[0].powi(2) + jet.slope[1].powi(2)).sqrt();
            let off = (at[2] - jet.z).abs() * lean;
            if off > limit {
                worst = worst.max(off);
                bad.push(std::array::from_fn(|i| axes[i].span(at[i], Knot::Starts)));
            }
        };
        for s in samples.iter().filter(|s| !s.beyond) {
            look(s.at, goal.near);
        }
        for t in ties {
            look(t.at, goal.tied);
        }
        bad.sort_unstable();
        bad.dedup();
        (worst, bad)
    }

    /// The knots with the spans halved that do not follow the mesh yet, in the
    /// direction in which the surface bends unevenly there.
    fn finer(&self, bad: &[[usize; 2]], finest: f64) -> [Vec<f64>; 2] {
        let count = self.knots.each_ref().map(|k| k.len() - 4);
        // The third differences of the controls by knots show how much is left
        // over: a cubic's own third derivative is one number.
        let uneven = |axis: usize, at: [usize; 2]| {
            let knots = &self.knots[axis];
            let width = knots[at[axis] + 1] - knots[at[axis]];
            let third = |span: usize| {
                let other = at[1 - axis];
                (0..4)
                    .map(|k| {
                        let line: [f64; 4] = std::array::from_fn(|i| {
                            let (along, across) = (span - 3 + i, other - 3 + k);
                            let [r, c] = if axis == 0 {
                                [along, across]
                            } else {
                                [across, along]
                            };
                            self.heights[r * count[1] + c]
                        });
                        third_derivative(&line, &knots[span - 2..=span + 3])
                    })
                    .sum::<f64>()
                    / 4.0
            };
            let here = third(at[axis]);
            let mut jump = 0.0f64;
            if at[axis] > 3 {
                jump = jump.max((third(at[axis] - 1) - here).abs());
            }
            if at[axis] + 1 < count[axis] {
                jump = jump.max((third(at[axis] + 1) - here).abs());
            }
            jump * width.powi(3)
        };
        let mut halve: [Vec<usize>; 2] = Default::default();
        for &at in bad {
            let left = [uneven(0, at), uneven(1, at)];
            let wide: [f64; 2] =
                std::array::from_fn(|i| self.knots[i][at[i] + 1] - self.knots[i][at[i]]);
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
        std::array::from_fn(|i| {
            halve[i].sort_unstable();
            halve[i].dedup();
            let mut knots = self.knots[i].clone();
            for &span in halve[i].iter().rev() {
                knots.insert(span + 1, (knots[span] + knots[span + 1]) / 2.0);
            }
            knots
        })
    }
}

/// A control's coordinate is written as a whole number of these to the millimetre.
const GRID: f64 = (1u64 << 30) as f64;

/// The third derivative of a cubic span from its four controls and the six knots
/// about it.
fn third_derivative(line: &[f64; 4], knots: &[f64]) -> f64 {
    let mut d = line.to_vec();
    for round in 0..3 {
        let degree = 3 - round;
        d = (0..d.len() - 1)
            .map(|i| {
                let width = knots[i + 3] - knots[i + round];
                degree as f64 * (d[i + 1] - d[i]) / width
            })
            .collect();
    }
    d[0]
}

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
    knots: &[Vec<f64>; 2],
    samples: &[Sample],
    ties: &[Tie],
    edge: f64,
    bending: f64,
    first: Option<&FreeFormSurface>,
) -> Option<Vec<f64>> {
    let count = knots.each_ref().map(|k| k.len() - 4);
    let axes = [
        Axis::new(3, &knots[0], count[0])?,
        Axis::new(3, &knots[1], count[1])?,
    ];
    let n = count[0] * count[1];
    let width = 3 * count[1] + 4;
    // The lower half by rows, the diagonal last.
    let mut matrix = vec![0.0; n * width];
    let mut right = vec![0.0; n];
    let mut put = |spans: [usize; 2], row: &[f64; 16], weight: f64, value: f64| {
        let id = |k: usize| (spans[0] - 3 + k / 4) * count[1] + spans[1] - 3 + k % 4;
        for a in 0..16 {
            let w = weight * row[a];
            let i = id(a);
            right[i] += w * value;
            for (b, x) in row.iter().enumerate().take(a + 1) {
                matrix[i * width + width - 1 - (i - id(b))] += w * x;
            }
        }
    };
    let product =
        |b: &[f64], c: &[f64]| -> [f64; 16] { std::array::from_fn(|k| b[k / 4] * c[k % 4]) };
    let mean = samples.iter().map(|s| s.weight).sum::<f64>() / samples.len().max(1) as f64;
    if mean.partial_cmp(&0.0) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let size = [0, 1].map(|i| knots[i][count[i]] - knots[i][0]);
    for s in samples {
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(s.at[i], Knot::Starts));
        let [b] = axes[0].rows::<1>(spans[0], s.at[0]);
        let [c] = axes[1].rows::<1>(spans[1], s.at[1]);
        put(spans, &product(&b, &c), s.weight / mean, s.at[2]);
    }
    for t in ties {
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(t.at[i], Knot::Starts));
        let [b, db] = axes[0].rows::<2>(spans[0], t.at[0]);
        let [c, dc] = axes[1].rows::<2>(spans[1], t.at[1]);
        // Far above the slopes: an edge that is missed is a gap.
        put(spans, &product(&b, &c), 1e7, t.at[2]);
        if let Some(slope) = t.slope {
            let w = 3e2 * edge * edge;
            put(spans, &product(&db, &c), w, slope[0]);
            put(spans, &product(&b, &dc), w, slope[1]);
        }
    }
    // The bending, by four points of Gauss each way.
    let gauss = [
        (-0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
        (-0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.339_981_043_584_856_3, 0.652_145_154_862_546_1),
        (0.861_136_311_594_052_6, 0.347_854_845_137_453_9),
    ];
    let density = samples.len() as f64 / (size[0] * size[1]);
    let rows: [Vec<Vec<[_; 3]>>; 2] = std::array::from_fn(|i| {
        axes[i]
            .spans()
            .map(|s| {
                let (a, b) = (knots[i][s], knots[i][s + 1]);
                gauss
                    .iter()
                    .map(|(x, _)| axes[i].rows::<3>(s, (a + b + x * (b - a)) / 2.0))
                    .collect()
            })
            .collect()
    });
    let spans: [Vec<usize>; 2] = std::array::from_fn(|i| axes[i].spans().collect());
    for (i, &p) in spans[0].iter().enumerate() {
        for (j, &q) in spans[1].iter().enumerate() {
            let w = knots[0][p + 1] - knots[0][p];
            let h = knots[1][q + 1] - knots[1][q];
            let scale = bending * density * w * h / 4.0;
            for (x, bx) in gauss.iter().zip(&rows[0][i]) {
                for (y, by) in gauss.iter().zip(&rows[1][j]) {
                    let weight = scale * x.1 * y.1;
                    let at = [
                        knots[0][p] + w * (1.0 + x.0) / 2.0,
                        knots[1][q] + h * (1.0 + y.0) / 2.0,
                    ];
                    let [xx, xy, yy] = first.map_or([0.0; 3], |s| s.bend(at));
                    put([p, q], &product(&bx[2], &by[0]), weight, xx);
                    put([p, q], &product(&bx[1], &by[1]), 2.0 * weight, xy);
                    put([p, q], &product(&bx[0], &by[2]), weight, yy);
                }
            }
        }
    }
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
