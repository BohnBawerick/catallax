//! Separation of exact rational patches, proved from the hulls of their nets.
//!
//! A rational Bezier patch with positive weights lies in the convex hull of
//! its control points. Two hulls are apart when their boxes are, or when the
//! projections of their control points on some direction do not overlap.
//! Pairs that are not yet apart are halved by de Casteljau on the
//! homogeneous controls, which keeps that property on each half. Only
//! separation is proved; a pair that stays close is left undecided.
//!
//! A patch of several knot spans is one such net for each span, carried from
//! the patch's controls in the same intervals. It is halved between its spans
//! first, a block of spans lying in the hull of its spans' nets, and a span
//! is halved in itself only once it stands alone.
//!
//! The nets start from each control's cached double enclosure and are
//! carried in hardware intervals rounded outward, so the proof makes no
//! decision and charges one deadline check per pair it visits.

use super::RationalAtlas;
use crate::{BSplineCurve, PatchSectionBranch, Point3, RationalPatch, Vector3};
use catallax_numbers::{Decider, Interval, Rational, Real, RealPoly, Refusal};
use std::sync::Arc;

const MAX_PAIRS: usize = 1 << 16;
const MAX_DEPTH: usize = 20;
/// How often a branch's cells are halved to follow it closely.
const CLOSE_DEPTH: usize = 8;
/// How often they are halved near a line through a point, and how many parts
/// are looked at.
const SIDE_DEPTH: usize = 80;
const MAX_SIDE_PARTS: usize = 4096;

/// One rational Bezier patch's homogeneous controls in intervals, axis 1
/// fastest.
#[derive(Clone)]
pub(crate) struct Net {
    degree: [usize; 2],
    points: Vec<[Interval; 4]>,
}

struct Hull {
    points: Vec<[Interval; 3]>,
    bounds: [[f64; 2]; 3],
    normal: [Interval; 3],
}

impl Net {
    /// Encloses a homogeneous Bezier net of `degree`, `(x w, y w, z w, w)`
    /// per control, axis 1 fastest.
    pub(crate) fn enclose(degree: [usize; 2], controls: &[[Real; 4]]) -> Self {
        let points = controls
            .iter()
            .map(|control| control.each_ref().map(Real::approx))
            .collect();
        Self { degree, points }
    }

    /// The net of one single-span chart, from its stored controls.
    fn chart(patch: &RationalPatch) -> Option<Self> {
        let carrier = patch.carrier();
        let degree = carrier.degrees();
        if carrier.control_count() != degree.map(|d| d + 1) {
            return None;
        }
        let points = carrier
            .controls()
            .iter()
            .zip(carrier.weights())
            .map(|(control, weight)| {
                let weight = weight.approx();
                [
                    control.x.approx() * weight,
                    control.y.approx() * weight,
                    control.z.approx() * weight,
                    weight,
                ]
            })
            .collect();
        Some(Self { degree, points })
    }

    /// The nets of a patch's knot spans that have a length, axis 1 fastest,
    /// and how many there are each way.
    ///
    /// Each is carried from the controls' double enclosures by the blossom
    /// of its span, in intervals rounded outward as the halving is. The
    /// exact controls of a span are sums of products of the patch's own, and
    /// a proof that makes no decision has no use for them.
    fn spans(patch: &RationalPatch) -> Option<(Vec<Self>, [usize; 2])> {
        let carrier = patch.carrier();
        let degree = carrier.degrees();
        let count = carrier.control_count();
        let exact = carrier.knots();
        let knots: [Vec<Interval>; 2] = std::array::from_fn(|axis| {
            exact[axis]
                .iter()
                .map(|knot| Real::from_rational(knot.clone()).approx())
                .collect()
        });
        let live: [Vec<usize>; 2] = std::array::from_fn(|axis| {
            (degree[axis]..count[axis])
                .filter(|&i| exact[axis][i] < exact[axis][i + 1])
                .collect()
        });
        if live.iter().any(Vec::is_empty) {
            return None;
        }
        let controls: Vec<[Interval; 4]> = carrier
            .controls()
            .iter()
            .zip(carrier.weights())
            .map(|(control, weight)| {
                let weight = weight.approx();
                [
                    control.x.approx() * weight,
                    control.y.approx() * weight,
                    control.z.approx() * weight,
                    weight,
                ]
            })
            .collect();
        let [p, q] = degree;
        let mut nets = Vec::with_capacity(live[0].len() * live[1].len());
        for &i in &live[0] {
            for &j in &live[1] {
                // Along axis 1 in each row of controls, then along axis 0.
                let rows: Vec<Vec<[Interval; 4]>> = (i - p..=i)
                    .map(|row| {
                        let across: Vec<[Interval; 4]> =
                            (j - q..=j).map(|k| controls[row * count[1] + k]).collect();
                        span_controls(&across, &knots[1], j)
                    })
                    .collect();
                let mut points = rows.concat();
                for l in 0..=q {
                    let column: Vec<[Interval; 4]> = rows.iter().map(|row| row[l]).collect();
                    for (k, point) in span_controls(&column, &knots[0], i).into_iter().enumerate() {
                        points[k * (q + 1) + l] = point;
                    }
                }
                nets.push(Self { degree, points });
            }
        }
        Some((nets, live.map(|spans| spans.len())))
    }

    /// A polynomial over a rectangle as a net of its values, in the first
    /// coordinate.
    fn graph(poly: &RealPoly, domain: &[[Rational; 2]; 2]) -> Self {
        let mut unit = poly.clone();
        for (axis, [lo, hi]) in domain.iter().enumerate() {
            if !(lo.is_zero() && *hi == Rational::one()) {
                let share = RealPoly::var(2, axis).scale(&Real::from_rational(hi - lo));
                let start = RealPoly::constant(2, Real::from_rational(lo.clone()));
                unit = unit.substitute(axis, &(start + share));
            }
        }
        let terms = unit.terms();
        let degree: [usize; 2] = std::array::from_fn(|axis| {
            terms
                .iter()
                .map(|(power, _)| power.exponents()[axis] as usize)
                .max()
                .unwrap_or(0)
        });
        let choose = |n: usize, k: usize| {
            (0..k).fold(Rational::one(), |value, i| {
                value * Rational::from_ratio((n - i) as i64, i as i64 + 1).expect("nonzero")
            })
        };
        let mut points = Vec::with_capacity((degree[0] + 1) * (degree[1] + 1));
        for i in 0..=degree[0] {
            for j in 0..=degree[1] {
                let mut value = Real::zero();
                for (power, coefficient) in &terms {
                    let [k, l] = [0, 1].map(|axis| power.exponents()[axis] as usize);
                    if k <= i && l <= j {
                        let share = (choose(i, k) * choose(j, l))
                            / (choose(degree[0], k) * choose(degree[1], l));
                        value = &value + &(coefficient * &Real::from_rational(share));
                    }
                }
                let zero = Interval::point(0.0).expect("finite");
                points.push([value.approx(), zero, zero, zero]);
            }
        }
        Self { degree, points }
    }

    fn index(&self, i: usize, j: usize) -> usize {
        i * (self.degree[1] + 1) + j
    }

    fn halves(&self, axis: usize) -> [Self; 2] {
        let half = Interval::point(0.5).expect("finite");
        self.split(axis, half, half)
    }

    /// The parts before and after a share of the net's parameter range.
    fn cut(&self, axis: usize, share: &Rational) -> [Self; 2] {
        self.split(
            axis,
            Real::from_rational(&Rational::one() - share).approx(),
            Real::from_rational(share.clone()).approx(),
        )
    }

    fn split(&self, axis: usize, before: Interval, after: Interval) -> [Self; 2] {
        let n = self.degree[axis];
        let mut low = self.points.clone();
        let mut high = self.points.clone();
        for line in 0..=self.degree[1 - axis] {
            let index = |k: usize| {
                if axis == 0 {
                    self.index(k, line)
                } else {
                    self.index(line, k)
                }
            };
            let mut work: Vec<[Interval; 4]> = (0..=n).map(|k| self.points[index(k)]).collect();
            low[index(0)] = work[0];
            high[index(n)] = work[n];
            for round in 1..=n {
                for k in 0..=n - round {
                    work[k] = std::array::from_fn(|c| work[k][c] * before + work[k + 1][c] * after);
                }
                low[index(round)] = work[0];
                high[index(n - round)] = work[n - round];
            }
        }
        [low, high].map(|points| Self {
            degree: self.degree,
            points,
        })
    }

    fn hull(&self) -> Option<Hull> {
        let mut points = Vec::with_capacity(self.points.len());
        for h in &self.points {
            if h[3].lo().is_nan() || h[3].lo() <= 0.0 || !h.iter().all(Interval::is_finite) {
                return None;
            }
            points.push([h[0] / h[3], h[1] / h[3], h[2] / h[3]]);
        }
        let bounds = std::array::from_fn(|axis| {
            [
                points
                    .iter()
                    .map(|p| p[axis].lo())
                    .fold(f64::INFINITY, f64::min),
                points
                    .iter()
                    .map(|p| p[axis].hi())
                    .fold(f64::NEG_INFINITY, f64::max),
            ]
        });
        // Any fixed direction is sound; the cross product of the diagonals'
        // middles roughly follows the patch normal.
        let [m, n] = self.degree;
        let along = |a: usize, b: usize| -> [f64; 3] {
            std::array::from_fn(|c| points[b][c].mid() - points[a][c].mid())
        };
        let u = along(self.index(0, 0), self.index(m, n));
        let v = along(self.index(m, 0), self.index(0, n));
        let [x, y, z] = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
        .map(|c| Interval::point(if c.is_finite() { c } else { 0.0 }));
        Some(Hull {
            points,
            bounds,
            normal: [x?, y?, z?],
        })
    }

    fn extent(hull: &Hull) -> f64 {
        hull.bounds
            .iter()
            .map(|[lo, hi]| hi - lo)
            .fold(0.0, f64::max)
    }
}

/// A part of a patch, with the equation that cuts it as a net over the same
/// rectangle.
#[derive(Clone)]
struct Part {
    net: Net,
    cut: Net,
}

impl Part {
    fn each(&self, change: impl Fn(&Net) -> Net) -> Self {
        Self {
            net: change(&self.net),
            cut: change(&self.cut),
        }
    }

    fn halves(&self, axis: usize) -> [Self; 2] {
        let [low, high] = self.net.halves(axis);
        let [below, above] = self.cut.halves(axis);
        [
            Self {
                net: low,
                cut: below,
            },
            Self {
                net: high,
                cut: above,
            },
        ]
    }

    /// Whether the cut may enter the part: its net does not keep one sign.
    fn is_met(&self) -> bool {
        !(self.cut.points.iter().all(|value| value[0].lo() > 0.0)
            || self.cut.points.iter().all(|value| value[0].hi() < 0.0))
    }
}

/// The Bezier controls of one knot span of a spline, from the controls that
/// reach the span, the last of them the control `span`: the blossom of the
/// span at its two ends, the first taken once less and the second once more
/// from one control to the next (Ramshaw, "Blossoming: A Connect-the-Dots
/// Approach to Splines", 1987).
fn span_controls(
    controls: &[[Interval; 4]],
    knots: &[Interval],
    span: usize,
) -> Vec<[Interval; 4]> {
    let degree = controls.len() - 1;
    let [from, to] = [knots[span], knots[span + 1]];
    (0..=degree)
        .map(|k| {
            let mut level = controls.to_vec();
            for round in 1..=degree {
                let at = if round <= degree - k { from } else { to };
                for m in (round..=degree).rev() {
                    let knot = span - degree + m;
                    let [low, high] = [knots[knot], knots[knot + degree - round + 1]];
                    let [before, after] = [(high - at) / (high - low), (at - low) / (high - low)];
                    level[m] =
                        std::array::from_fn(|c| level[m - 1][c] * before + level[m][c] * after);
                }
            }
            level[degree]
        })
        .collect()
}

fn apart(a: &Hull, b: &Hull) -> bool {
    if (0..3)
        .any(|axis| a.bounds[axis][1] < b.bounds[axis][0] || b.bounds[axis][1] < a.bounds[axis][0])
    {
        return true;
    }
    [&a.normal, &b.normal].into_iter().any(|direction| {
        let project = |points: &[[Interval; 3]]| -> [f64; 2] {
            let values: Vec<Interval> = points
                .iter()
                .map(|p| p[0] * direction[0] + p[1] * direction[1] + p[2] * direction[2])
                .collect();
            [
                values
                    .iter()
                    .map(Interval::lo)
                    .fold(f64::INFINITY, f64::min),
                values
                    .iter()
                    .map(Interval::hi)
                    .fold(f64::NEG_INFINITY, f64::max),
            ]
        };
        let [alo, ahi] = project(&a.points);
        let [blo, bhi] = project(&b.points);
        ahi < blo || bhi < alo
    })
}

/// A patch as the proof halves it: one net, or a block of the knot spans of
/// a patch that has several.
#[derive(Clone)]
enum Piece {
    Net(Net),
    Block(Block),
}

/// Some of the knot spans of one patch: a rectangle of its grid of spans.
#[derive(Clone)]
struct Block {
    /// The net of every span of the patch, axis 1 fastest.
    nets: Arc<[Net]>,
    /// How many spans the patch has along each axis.
    count: [usize; 2],
    /// The spans of the block along each axis, from one up to another.
    range: [[usize; 2]; 2],
}

impl Block {
    fn long(&self, axis: usize) -> usize {
        self.range[axis][1] - self.range[axis][0]
    }

    fn net(&self, i: usize, j: usize) -> &Net {
        &self.nets[i * self.count[1] + j]
    }

    /// The hull of the block: every control of its spans. Its direction is
    /// taken across the block's four corner controls, as a net's is.
    fn hull(&self) -> Option<Hull> {
        let [[i0, i1], [j0, j1]] = self.range;
        let mut points = Vec::new();
        let mut bounds = [[f64::INFINITY, f64::NEG_INFINITY]; 3];
        for i in i0..i1 {
            for j in j0..j1 {
                let hull = self.net(i, j).hull()?;
                for (all, own) in bounds.iter_mut().zip(hull.bounds) {
                    *all = [all[0].min(own[0]), all[1].max(own[1])];
                }
                points.extend(hull.points);
            }
        }
        let [m, n] = self.net(i0, j0).degree;
        let each = (m + 1) * (n + 1);
        // The place of a span's control among the points gathered above.
        let at = |i: usize, j: usize, k: usize, l: usize| -> [f64; 3] {
            let span = (i - i0) * (j1 - j0) + (j - j0);
            points[span * each + k * (n + 1) + l].map(|c| c.mid())
        };
        let along = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] { std::array::from_fn(|c| b[c] - a[c]) };
        let u = along(at(i0, j0, 0, 0), at(i1 - 1, j1 - 1, m, n));
        let v = along(at(i1 - 1, j0, m, 0), at(i0, j1 - 1, 0, n));
        let [x, y, z] = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ]
        .map(|c| Interval::point(if c.is_finite() { c } else { 0.0 }));
        Some(Hull {
            points,
            bounds,
            normal: [x?, y?, z?],
        })
    }
}

impl Piece {
    /// A patch whole: its one net, or all of its spans as one block.
    /// `None` where the patch has no net the proof can use.
    fn of(patch: &RationalPatch) -> Option<Self> {
        if let Some(net) = Net::chart(patch) {
            return Some(Self::Net(net));
        }
        let (nets, count) = Net::spans(patch)?;
        Some(Self::block(Block {
            nets: nets.into(),
            count,
            range: [[0, count[0]], [0, count[1]]],
        }))
    }

    /// A block of one span is that span's net.
    fn block(block: Block) -> Self {
        if block.long(0) == 1 && block.long(1) == 1 {
            Self::Net(block.net(block.range[0][0], block.range[1][0]).clone())
        } else {
            Self::Block(block)
        }
    }

    /// How many spans it holds.
    fn spans(&self) -> usize {
        match self {
            Self::Net(_) => 1,
            Self::Block(block) => block.long(0) * block.long(1),
        }
    }

    fn hull(&self) -> Option<Hull> {
        match self {
            Self::Net(net) => net.hull(),
            Self::Block(block) => block.hull(),
        }
    }

    /// Its two halves, and whether a span was halved in itself. A block is
    /// cut between its spans, across the direction it has more of. A net is
    /// halved along its longer parameter direction, by turns.
    fn halves(&self, depth: usize) -> ([Self; 2], bool) {
        match self {
            Self::Net(net) => {
                let axis = usize::from(net.degree[1] > net.degree[0] || depth % 2 == 1);
                let axis = if net.degree[axis] == 0 {
                    1 - axis
                } else {
                    axis
                };
                (net.halves(axis).map(Self::Net), true)
            }
            Self::Block(block) => {
                let axis = usize::from(block.long(1) > block.long(0));
                let [from, to] = block.range[axis];
                let middle = from + (to - from) / 2;
                let part = |ends: [usize; 2]| {
                    let mut range = block.range;
                    range[axis] = ends;
                    Self::block(Block {
                        nets: block.nets.clone(),
                        count: block.count,
                        range,
                    })
                };
                ([part([from, middle]), part([middle, to])], false)
            }
        }
    }
}

/// Whether every patch of `first` is proved apart from every patch of
/// `second`. `false` means only that no separation was proved.
pub(crate) fn nets_apart(
    first: &[Net],
    second: &[Net],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let pieces = |nets: &[Net]| -> Vec<Piece> { nets.iter().cloned().map(Piece::Net).collect() };
    pieces_apart(&pieces(first), &pieces(second), dec)
}

/// [`nets_apart`] of patches that may have several spans each.
fn pieces_apart(first: &[Piece], second: &[Piece], dec: &mut Decider) -> Result<bool, Refusal> {
    let mut pending: Vec<(Piece, Piece, usize)> = Vec::new();
    for a in first {
        for b in second {
            pending.push((a.clone(), b.clone(), 0));
        }
    }
    // A patch of many spans is looked at as often for each of them as a
    // patch of one span is in all.
    let most = first
        .iter()
        .chain(second)
        .map(Piece::spans)
        .max()
        .unwrap_or(1)
        .saturating_mul(MAX_PAIRS);
    let mut visited = 0;
    while let Some((a, b, depth)) = pending.pop() {
        dec.check_deadline()?;
        visited += 1;
        if visited > most || depth > MAX_DEPTH {
            return Ok(false);
        }
        let (Some(ha), Some(hb)) = (a.hull(), b.hull()) else {
            return Ok(false);
        };
        if apart(&ha, &hb) {
            continue;
        }
        // Halve the larger hull. Only the halving of a span in itself is a
        // step closer to the surface; a cut between spans is none.
        let (larger, smaller, first_is_larger) = if Net::extent(&ha) >= Net::extent(&hb) {
            (a, b, true)
        } else {
            (b, a, false)
        };
        let (parts, closer) = larger.halves(depth);
        let depth = depth + usize::from(closer);
        for part in parts {
            if first_is_larger {
                pending.push((part, smaller.clone(), depth));
            } else {
                pending.push((smaller.clone(), part, depth));
            }
        }
    }
    Ok(true)
}

impl RationalPatch {
    /// Whether no point of this patch is a point of `other`, proved from the
    /// convex hulls of their control nets, halved where they stay close: a
    /// patch of several spans between its spans first. `false` means only
    /// that no separation was proved.
    pub fn proves_apart_from(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let (Some(first), Some(second)) = (Piece::of(self), Piece::of(other)) else {
            return Ok(false);
        };
        pieces_apart(&[first], &[second], dec)
    }
}

impl RationalAtlas {
    fn nets(&self) -> Option<Vec<Net>> {
        self.charts()
            .iter()
            .map(|chart| Net::chart(chart.patch()))
            .collect()
    }

    /// Whether no point of this atlas is a point of `other`, proved from the
    /// convex hulls of their chart nets, halved where they stay close.
    /// `false` means only that no separation was proved.
    pub fn proves_apart_from(&self, other: &Self, dec: &mut Decider) -> Result<bool, Refusal> {
        let (Some(first), Some(second)) = (self.nets(), other.nets()) else {
            return Ok(false);
        };
        nets_apart(&first, &second, dec)
    }

    /// Whether no point of `curve` lies on this atlas, proved from the hulls
    /// of the curve's Bezier spans against the chart nets, halved where they
    /// stay close. `false` means only that no separation was proved.
    pub fn proves_apart_from_curve(
        &self,
        curve: &BSplineCurve,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let Some(second) = self.nets() else {
            return Ok(false);
        };
        let mut first = Vec::new();
        for (span, _) in curve.spans() {
            let controls = curve.span_bezier_controls(span, dec)?;
            first.push(Net::enclose([controls.len() - 1, 0], &controls));
        }
        nets_apart(&first, &second, dec)
    }
}

impl PatchSectionBranch {
    /// The branch's cells as patches with their cuts. `None` for a chart of
    /// several spans.
    fn parts(&self) -> Option<Vec<Part>> {
        let mut whole: Vec<Option<Part>> = vec![None; self.charts().len()];
        let mut parts = Vec::new();
        for (chart, _, domain, _) in self.display_cells() {
            let patch = &self.charts()[chart];
            if whole[chart].is_none() {
                whole[chart] = Some(Part {
                    net: Net::chart(patch)?,
                    cut: Net::graph(&self.chart_equation(chart)?, patch.domain()),
                });
            }
            let mut part = whole[chart].clone()?;
            for axis in 0..2 {
                let [lo, hi] = &patch.domain()[axis];
                let width = hi - lo;
                // The upper cut first, then the lower one's share of the rest.
                let upper = &domain[axis][1] - lo;
                if upper < width {
                    let share = &upper / &width;
                    part = part.each(|net| net.cut(axis, &share)[0].clone());
                }
                let lower = &domain[axis][0] - lo;
                if lower > Rational::zero() {
                    let share = &lower / &upper;
                    part = part.each(|net| net.cut(axis, &share)[1].clone());
                }
            }
            parts.push(part);
        }
        Some(parts)
    }

    /// The cells halved `depth` times, less the parts that the cut misses.
    fn close_parts(&self, depth: usize) -> Option<Vec<Part>> {
        let mut parts = self.parts()?;
        for halved in 0..depth {
            parts = parts
                .iter()
                .flat_map(|part| part.halves(halved % 2))
                .filter(Part::is_met)
                .collect();
        }
        Some(parts)
    }

    /// A box round the branch, with no decision: the control nets of the parts
    /// of its cells that its cut may enter. `None` for a chart of several spans.
    pub fn enclosing_box(&self) -> Option<[Interval; 3]> {
        let mut bounds: Option<[[f64; 2]; 3]> = None;
        for part in self.close_parts(CLOSE_DEPTH)? {
            let next = part.net.hull()?.bounds;
            bounds = Some(match bounds {
                None => next,
                Some(old) => std::array::from_fn(|axis| {
                    [
                        old[axis][0].min(next[axis][0]),
                        old[axis][1].max(next[axis][1]),
                    ]
                }),
            });
        }
        let [x, y, z] = bounds?.map(|[lo, hi]| Interval::new(lo, hi));
        Some([x?, y?, z?])
    }

    /// Which way along `axis` the line through `point` leaves for the branch:
    /// `true` where every meeting of the two lies ahead of the point, `false`
    /// where every one lies behind it. `None` where neither is proved, or no
    /// part of the branch is near the line. Read in hardware intervals.
    pub fn side_along(&self, point: &Point3, axis: &Vector3) -> Option<bool> {
        let from = [point.x.approx(), point.y.approx(), point.z.approx()];
        let along = [axis.x.approx(), axis.y.approx(), axis.z.approx()];
        let zero = Interval::point(0.0)?;
        let mut pending: Vec<(Part, usize)> =
            self.parts()?.into_iter().map(|part| (part, 0)).collect();
        let mut side = None;
        let mut seen = 0;
        while let Some((part, halved)) = pending.pop() {
            seen += 1;
            if seen > MAX_SIDE_PARTS {
                return None;
            }
            if !part.is_met() {
                continue;
            }
            // How far along the line the part's box can be reached.
            let bounds = part.net.hull()?.bounds;
            let (mut near, mut far) = (f64::NEG_INFINITY, f64::INFINITY);
            for axis in 0..3 {
                let gap = Interval::new(bounds[axis][0], bounds[axis][1])? - from[axis];
                if along[axis] == zero {
                    if gap.lo() > 0.0 || gap.hi() < 0.0 {
                        near = f64::INFINITY;
                    }
                } else if along[axis].sign().is_some() {
                    let reach = gap / along[axis];
                    near = near.max(reach.lo());
                    far = far.min(reach.hi());
                }
            }
            if near > far {
                continue;
            }
            if near > 0.0 || far < 0.0 {
                let ahead = near > 0.0;
                if side.is_some_and(|known| known != ahead) {
                    return None;
                }
                side = Some(ahead);
                continue;
            }
            if halved == SIDE_DEPTH {
                return None;
            }
            for half in part.halves(halved % 2) {
                pending.push((half, halved + 1));
            }
        }
        side
    }

    /// Whether a closed branch goes once round a line that it does not meet.
    /// `false` is no answer. Read in hardware intervals.
    pub fn goes_round(&self, origin: &Point3, axis: &Vector3) -> bool {
        self.turns(origin, axis) == Some(1)
    }

    fn turns(&self, origin: &Point3, axis: &Vector3) -> Option<i64> {
        if !self.is_closed() {
            return None;
        }
        let approx = |v: [&Real; 3]| v.map(Real::approx);
        let axis = approx([&axis.x, &axis.y, &axis.z]);
        let origin = approx([&origin.x, &origin.y, &origin.z]);
        // Two directions square to the axis and to each other.
        let least = (0..3).min_by(|a, b| {
            let size = |i: usize| axis[i].mid().abs();
            size(*a).total_cmp(&size(*b))
        })?;
        let cross = |a: [Interval; 3], b: [Interval; 3]| {
            [
                a[1] * b[2] - a[2] * b[1],
                a[2] * b[0] - a[0] * b[2],
                a[0] * b[1] - a[1] * b[0],
            ]
        };
        let mut unit = [Interval::point(0.0)?; 3];
        unit[least] = Interval::point(1.0)?;
        let first = cross(axis, unit);
        let second = cross(axis, first);
        let seen = |p: [Interval; 3]| {
            [first, second].map(|direction| {
                (p[0] - origin[0]) * direction[0]
                    + (p[1] - origin[1]) * direction[1]
                    + (p[2] - origin[2]) * direction[2]
            })
        };
        // The second direction is longer by the axis's length.
        let length = (0..3)
            .map(|i| axis[i].mid() * axis[i].mid())
            .sum::<f64>()
            .sqrt();
        let cells = self.parts()?;
        let mut total = 0.0;
        for (part, (chart, _, _, ends)) in cells.into_iter().zip(self.display_cells()) {
            let patch = &self.charts()[chart];
            let [from, to] = ends;
            let end = |at: &[Real; 2]| -> Option<[f64; 2]> {
                let p = patch.single_span_point(at)?;
                let [x, y] = seen(approx([&p.x, &p.y, &p.z]));
                Some([x.mid(), y.mid() / length])
            };
            let (a, b) = (end(from)?, end(to)?);
            let size = |v: [f64; 2]| v[0].hypot(v[1]);
            // Every part of the cell lies on one side of a line through the
            // axis, so the cell turns by less than half a turn, and its ends
            // give the turn.
            let middle = [
                a[0] / size(a) + b[0] / size(b),
                (a[1] / size(a) + b[1] / size(b)) / length,
            ];
            let middle = [Interval::point(middle[0])?, Interval::point(middle[1])?];
            let mut parts = vec![part];
            for halved in 0..CLOSE_DEPTH {
                parts = parts
                    .iter()
                    .flat_map(|part| part.halves(halved % 2))
                    .filter(Part::is_met)
                    .collect();
            }
            for part in parts {
                for point in part.net.hull()?.points {
                    let [x, y] = seen(point);
                    if (x * middle[0] + y * middle[1]).lo() <= 0.0 {
                        return None;
                    }
                }
            }
            total += (a[0] * b[1] - a[1] * b[0]).atan2(a[0] * b[0] + a[1] * b[1]);
        }
        let turns = total / std::f64::consts::TAU;
        let whole = turns.round();
        ((turns - whole).abs() < 1e-3).then_some(whole.abs() as i64)
    }

    /// Whether no point of this branch lies on `atlas`, proved from the
    /// hulls of the branch's cells, each its chart restricted to the cell,
    /// against the atlas's chart nets. `false` means only that no separation
    /// was proved.
    pub fn proves_apart_from_atlas(
        &self,
        atlas: &RationalAtlas,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        let nets = atlas.nets();
        self.apart_from(
            nets.map(|nets| nets.into_iter().map(Piece::Net).collect()),
            dec,
        )
    }

    /// [`Self::proves_apart_from_atlas`] for a single patch.
    pub fn proves_apart_from_patch(
        &self,
        patch: &RationalPatch,
        dec: &mut Decider,
    ) -> Result<bool, Refusal> {
        self.apart_from(Piece::of(patch).map(|piece| vec![piece]), dec)
    }

    fn apart_from(&self, second: Option<Vec<Piece>>, dec: &mut Decider) -> Result<bool, Refusal> {
        let Some(second) = second else {
            return Ok(false);
        };
        let enclose = |nets: Vec<([usize; 2], Vec<[Real; 4]>)>| -> Vec<Piece> {
            nets.into_iter()
                .map(|(degree, controls)| Piece::Net(Net::enclose(degree, &controls)))
                .collect()
        };
        let cells = enclose(self.cell_nets(dec)?);
        if pieces_apart(&cells, &second, dec)? {
            return Ok(true);
        }
        // A cell is a whole box round its piece of the branch, and can reach
        // the other surface where the branch does not.
        match self.close_parts(CLOSE_DEPTH) {
            Some(parts) => {
                let close: Vec<Piece> =
                    parts.into_iter().map(|part| Piece::Net(part.net)).collect();
                pieces_apart(&close, &second, dec)
            }
            None => Ok(false),
        }
    }
}
