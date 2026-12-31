//! Spline curves and surfaces.

use super::{
    Axis, Climb, Frame, Jet, Knot, Nearest, UNIT_ROUNDOFF, Uv,
    basis::{FEW, Row},
    climb,
    nearest::{Found, Hold, Kept, Law, Loose, Part, Piece, SetOff, Slopes, search, shares},
    roundings,
    vector::*,
};
use crate::bspline::ControlNumber;
use crate::{BSplineCurve, BSplineSurface};
use catallax_numbers::{Decider, Rational, Real, Refusal};
use std::sync::OnceLock;

/// A spline surface: controls times their weight, with the weight, the second
/// direction running fastest.
#[derive(Clone, Debug)]
pub struct Net {
    degree: [usize; 2],
    knots: [Vec<f64>; 2],
    low: [Vec<f64>; 2],
    count: [usize; 2],
    controls: Vec<[f64; 4]>,
    /// How far out the controls are.
    size: f64,
    tree: OnceLock<Tree>,
}

/// The spans of a net in groups of neighbours, halved down to one.
#[derive(Clone, Debug)]
pub(super) struct Tree {
    pub groups: Vec<Group>,
    /// What the products of two controls count for ([`shares`]).
    pub shares: [Vec<f64>; 2],
}
#[derive(Clone, Debug)]
pub(super) struct Group {
    /// What holds all that the group makes.
    pub hold: Hold,
    /// The groups it is made of, or none for one span each way.
    pub halves: Option<[usize; 2]>,
    /// The parameters it covers.
    pub part: [[f64; 2]; 2],
    /// Its first and last span each way.
    spans: [[usize; 2]; 2],
    slopes: OnceLock<Option<Box<Slopes>>>,
    // Few groups are searched down to it.
    piece: OnceLock<Box<Kept>>,
}

impl Tree {
    /// How the slopes of a group vary, from the net's own controls. `None` where
    /// it has a crease.
    pub fn slopes(&self, net: &Net, index: usize) -> Option<&Slopes> {
        let group = &self.groups[index];
        let made = group.slopes.get_or_init(|| {
            let [rows, columns] = std::array::from_fn(|i| {
                let [first, last] = group.spans[i];
                first - net.degree[i]..=last
            });
            let counts: [[Vec<f64>; 2]; 2] = std::array::from_fn(|i| {
                let (degree, axis) = (net.degree[i], net.axis(i));
                let [first, last] = group.spans[i];
                let from = first - degree;
                // What a step between two controls counts for in the derivative
                // of an order, over the knots that both of them share.
                let row = |order: usize| -> Vec<f64> {
                    if degree < order {
                        // Such a part is one span, or jumps between two.
                        return vec![f64::INFINITY; last - first];
                    }
                    let times = (degree + 1 - order) as f64;
                    (from..=last - order)
                        .map(|k| times / axis.width(k + order, k + degree + 1))
                        .collect()
                };
                [row(1), row(2)]
            });
            let across = columns.clone().count();
            let controls: Vec<[f64; 4]> = rows
                .flat_map(|row| {
                    let own = row * net.count[1];
                    net.controls[own + columns.start()..=own + columns.end()]
                        .iter()
                        .copied()
                })
                .collect();
            let counts = counts
                .each_ref()
                .map(|rows| rows.each_ref().map(|row| &**row));
            Slopes::new(group.hold.middle(), &controls, across, counts).map(Box::new)
        });
        made.as_deref()
    }
    /// What a group that has no halves makes of a region: its span, or the part
    /// of it that lies there.
    pub fn piece(&self, net: &Net, index: usize, region: [[f64; 2]; 2]) -> Option<Part<'_>> {
        let group = &self.groups[index];
        let made = |part| Piece::new(part, net.degree, net.piece(part));
        let part: [[f64; 2]; 2] = std::array::from_fn(|i| {
            let ([from, to], [low, high]) = (group.part[i], region[i]);
            [from.max(low), to.min(high)]
        });
        if part.iter().any(|[from, to]| from >= to) {
            return None;
        }
        Some(if part == group.part {
            Part::Kept(group.piece.get_or_init(|| Box::new(Kept::new(made(part)))))
        } else {
            Part::Loose(Box::new(Loose::new(made(part))))
        })
    }
}

pub(super) fn number(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    match value.rational_f64() {
        Some(value) => Ok(value),
        None => Ok(dec.enclose_at(value, 128)?.mid().to_f64_nearest()),
    }
}

/// Binary64 values of exact knots, and what each leaves out.
fn split(knots: &[Rational]) -> [Vec<f64>; 2] {
    let values: Vec<f64> = knots.iter().map(Rational::to_f64_nearest).collect();
    let mut low: Vec<f64> = knots
        .iter()
        .zip(&values)
        .map(|(knot, value)| {
            Rational::from_f64_exact(*value).map_or(0.0, |value| (knot - &value).to_f64_nearest())
        })
        .collect();
    if low.iter().all(|x| x.abs() <= 0.0) {
        low.clear();
    }
    [values, low]
}

fn unread() -> Refusal {
    Refusal::new(
        "shapes.binary64-spline",
        "the spline has no reading in ordinary numbers: its knots have no width there",
    )
}

/// How often each of the sums over the controls is derived by either parameter.
const ORDERS: [[usize; 2]; 6] = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];

impl Net {
    /// A net from its parts. `None` where a knot vector is none ([`Axis::new`]),
    /// the controls do not fill it, or a weight is not above zero.
    pub fn new(degree: [usize; 2], knots: [Vec<f64>; 2], controls: Vec<[f64; 4]>) -> Option<Self> {
        let count: [usize; 2] =
            std::array::from_fn(|i| (knots[i].len()).saturating_sub(degree[i] + 1));
        for i in 0..2 {
            Axis::new(degree[i], &knots[i], count[i])?;
        }
        let fits = controls.len() == count[0] * count[1]
            && controls
                .iter()
                .all(|c| c[3] > 0.0 && c.iter().all(|x| x.is_finite()));
        let size = controls
            .iter()
            .map(|c| length([c[0], c[1], c[2]]) / c[3])
            .fold(0.0, f64::max);
        (fits && size.is_finite()).then(|| Self {
            degree,
            knots,
            low: [Vec::new(), Vec::new()],
            count,
            controls,
            size,
            tree: OnceLock::new(),
        })
    }
    /// An exact surface, moved by `-origin` before it is rounded. One unit of
    /// work for each number.
    pub fn of(
        source: &BSplineSurface,
        origin: &[Rational; 3],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let knots = source.knots();
        let [rows, columns] = source.control_count();
        let count = rows * columns;
        dec.charge_work((knots[0].len() + knots[1].len() + 4 * count) as u64)?;
        let mut controls = Vec::with_capacity(count);
        for i in 0..count {
            if i % 256 == 0 {
                dec.check_deadline()?;
            }
            controls.push(weighted(source.read_control(i), origin, dec)?);
        }
        let [u, v] = knots.map(split);
        let [[ku, lu], [kv, lv]] = [u, v];
        let mut net = Self::new(source.degrees(), [ku, kv], controls).ok_or_else(unread)?;
        net.low = [lu, lv];
        Ok(net)
    }
    /// An exact surface where it stands.
    pub fn read(source: &BSplineSurface, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::of(source, &std::array::from_fn(|_| Rational::zero()), dec)
    }
    /// One direction.
    pub fn axis(&self, i: usize) -> Axis<'_> {
        Axis {
            degree: self.degree[i],
            knots: &self.knots[i],
            low: &self.low[i],
            count: self.count[i],
        }
    }
    /// The parameters the surface has.
    pub fn domain(&self) -> [[f64; 2]; 2] {
        [self.axis(0).domain(), self.axis(1).domain()]
    }
    /// The distinct knots strictly inside the domain.
    pub fn breaks(&self, i: usize) -> Vec<f64> {
        let [low, high] = self.axis(i).domain();
        let mut out: Vec<f64> = self.knots[i]
            .iter()
            .copied()
            .filter(|k| *k > low && *k < high)
            .collect();
        out.dedup();
        out
    }
    /// The controls times their weights with the weights, the second direction
    /// running fastest.
    pub fn controls(&self) -> &[[f64; 4]] {
        &self.controls
    }
    /// How far from the origin the controls reach.
    pub fn size(&self) -> f64 {
        self.size
    }
    /// The length under which a move at `target` says nothing.
    pub fn grain(&self, target: V) -> f64 {
        16.0 * f64::EPSILON * (self.size + length(target))
    }
    /// The point with its first and second derivatives, held to the domain.
    pub fn jet(&self, uv: Uv, knot: Knot) -> Jet {
        self.sum::<3>(self.held(uv), knot)
    }
    /// The point with its first derivatives, held to the domain.
    pub fn slopes(&self, uv: Uv, knot: Knot) -> Jet {
        self.sum::<2>(self.held(uv), knot)
    }
    /// The point alone, held to the domain, which costs less.
    pub fn point(&self, uv: Uv) -> V {
        self.sum::<1>(self.held(uv), Knot::Starts).p
    }
    /// The point alone. Past a border the last span's polynomial goes on.
    pub fn carried(&self, uv: Uv) -> Jet {
        self.sum::<1>(uv, Knot::Starts)
    }
    fn held(&self, uv: Uv) -> Uv {
        let domain = self.domain();
        std::array::from_fn(|i| uv[i].max(domain[i][0]).min(domain[i][1]))
    }
    /// The sums over the controls with derivatives to an order below `O`, and
    /// the quotient by the weight ("The NURBS Book", algorithm A4.4).
    fn sum<const O: usize>(&self, uv: Uv, knot: Knot) -> Jet {
        Self::over_weight::<O>(&self.sums::<O>(uv, knot))
    }
    /// The points with their first and second derivatives at some places along a line of
    /// parameters, where `across` is the one that changes and `at` the value of the
    /// other. Each is what [`Self::jet`] gives but for rounding. What the fixed value
    /// makes of the controls is worked out once for each span, so a place costs about a
    /// third.
    pub fn jets_along(
        &self,
        across: usize,
        at: f64,
        places: impl Iterator<Item = f64>,
        mut each: impl FnMut(Jet),
    ) {
        let along = 1 - across;
        let axes = [self.axis(0), self.axis(1)];
        let domain = self.domain();
        let at = at.max(domain[along][0]).min(domain[along][1]);
        let fixed_span = axes[along].span(at, Knot::Starts);
        let fixed: [Row; 3] = axes[along].rows(fixed_span, at);
        // From one control to the next, the fixed way and the other.
        let step = if along == 0 {
            [self.count[1], 1]
        } else {
            [1, self.count[1]]
        };
        let mut span = usize::MAX;
        let mut columns: Vec<[[f64; 4]; 3]> = Vec::with_capacity(self.degree[across] + 1);
        for t in places {
            let t = t.max(domain[across][0]).min(domain[across][1]);
            let own = axes[across].span(t, Knot::Starts);
            if own != span {
                span = own;
                columns.clear();
                let first = (fixed_span - self.degree[along]) * step[0]
                    + (span - self.degree[across]) * step[1];
                columns.extend((0..=self.degree[across]).map(|j| {
                    let mut column = [[0.0; 4]; 3];
                    for i in 0..=self.degree[along] {
                        let control = &self.controls[first + i * step[0] + j * step[1]];
                        for (sum, share) in column.iter_mut().zip(&fixed) {
                            for x in 0..4 {
                                sum[x] += share[i] * control[x];
                            }
                        }
                    }
                    column
                }));
            }
            let shares: [Row; 3] = axes[across].rows(span, t);
            let mut sums = [[0.0; 4]; 6];
            for (sum, orders) in sums.iter_mut().zip(ORDERS) {
                let shares = &shares[orders[across]];
                for (share, column) in shares.iter().zip(&columns) {
                    for x in 0..4 {
                        sum[x] += share * column[orders[along]][x];
                    }
                }
            }
            each(Self::over_weight::<3>(&sums));
        }
    }
    /// The quotient of the sums by the weight.
    fn over_weight<const O: usize>(sums: &[[f64; 4]; 6]) -> Jet {
        let w = sums[0][3];
        let p: V = std::array::from_fn(|x| sums[0][x] / w);
        let mut out = Jet {
            p,
            ..Jet::default()
        };
        if O > 1 {
            out.d = [1, 2].map(|k| std::array::from_fn(|x| (sums[k][x] - sums[k][3] * p[x]) / w));
        }
        if O > 2 {
            let second = |k: usize, [a, b]: [usize; 2]| {
                std::array::from_fn(|x| {
                    let once = sums[a + 1][3] * out.d[b][x] + sums[b + 1][3] * out.d[a][x];
                    (sums[k][x] - once - sums[k][3] * p[x]) / w
                })
            };
            out.dd = [second(3, [0, 0]), second(4, [0, 1]), second(5, [1, 1])];
        }
        out
    }
    /// The points times their weight, with their derivatives, held to the
    /// domain.
    pub(super) fn raised(&self, uv: Uv) -> [[f64; 4]; 6] {
        self.sums::<3>(self.held(uv), Knot::Starts)
    }
    /// The sums themselves, with the weight for the fourth coordinate: the
    /// point, its first derivatives and then its second.
    fn sums<const O: usize>(&self, uv: Uv, knot: Knot) -> [[f64; 4]; 6] {
        let axes = [self.axis(0), self.axis(1)];
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(uv[i], knot));
        if self.degree.iter().any(|degree| *degree >= FEW) {
            let [us, vs]: [[Row; O]; 2] = std::array::from_fn(|i| axes[i].rows(spans[i], uv[i]));
            return self.over(
                spans,
                us.each_ref().map(|u| &**u),
                vs.each_ref().map(|v| &**v),
            );
        }
        // This is where most of an opening's time goes, so the rows stay in place.
        let mut rows = [[[0.0; FEW]; O]; 2];
        for (i, rows) in rows.iter_mut().enumerate() {
            let own = rows.each_mut().map(|row| &mut row[..=self.degree[i]]);
            axes[i].fill(spans[i], uv[i], own);
        }
        let [us, vs] = &rows;
        self.over(
            spans,
            us.each_ref().map(|u| &u[..]),
            vs.each_ref().map(|v| &v[..]),
        )
    }
    /// The sums of the controls of two spans with these shares of each.
    fn over<const O: usize>(
        &self,
        spans: [usize; 2],
        us: [&[f64]; O],
        vs: [&[f64]; O],
    ) -> [[f64; 4]; 6] {
        const ORDERS: [[usize; 2]; 6] = [[0, 0], [1, 0], [0, 1], [2, 0], [1, 1], [0, 2]];
        let used = O * (O + 1) / 2;
        let mut sums = [[0.0; 4]; 6];
        for i in 0..=self.degree[0] {
            let row = (spans[0] - self.degree[0] + i) * self.count[1] + spans[1] - self.degree[1];
            let mut inner = [[0.0; 4]; O];
            let controls = &self.controls[row..=row + self.degree[1]];
            for (j, control) in controls.iter().enumerate() {
                for (sum, share) in inner.iter_mut().zip(vs) {
                    for x in 0..4 {
                        sum[x] += share[j] * control[x];
                    }
                }
            }
            for (sum, [a, b]) in sums.iter_mut().zip(ORDERS).take(used) {
                for x in 0..4 {
                    sum[x] += us[a][i] * inner[b][x];
                }
            }
        }
        sums
    }
    /// An estimate of the rounding error of each coordinate of the point at a
    /// place in the domain.
    pub fn lost(&self, uv: Uv) -> f64 {
        let axes = [self.axis(0), self.axis(1)];
        let spans: [usize; 2] = std::array::from_fn(|i| axes[i].span(uv[i], Knot::Starts));
        let [[us], [vs]]: [[Row; 1]; 2] = std::array::from_fn(|i| axes[i].rows(spans[i], uv[i]));
        let (mut sum, mut sizes) = ([0.0; 4], [0.0_f64; 4]);
        for i in 0..=self.degree[0] {
            let row = (spans[0] - self.degree[0] + i) * self.count[1] + spans[1] - self.degree[1];
            for j in 0..=self.degree[1] {
                for x in 0..4 {
                    let part = us[i] * vs[j] * self.controls[row + j][x];
                    sum[x] += part;
                    sizes[x] += part.abs();
                }
            }
        }
        let most = (0..3)
            .map(|x| sizes[x] + (sum[x] / sum[3]).abs() * sizes[3])
            .fold(0.0, f64::max);
        UNIT_ROUNDOFF * (roundings(self.degree[0]) + roundings(self.degree[1])) * most
            / sum[3].abs()
    }
    /// The controls of the part between parameters of one span each way: the
    /// blossom at the part's ends (Ramshaw, "Blossoms are polar forms", 1989).
    pub fn piece(&self, part: [[f64; 2]; 2]) -> Vec<[f64; 4]> {
        let spans: [usize; 2] = std::array::from_fn(|i| {
            let [low, high] = part[i];
            self.axis(i).span(low + 0.5 * (high - low), Knot::Starts)
        });
        self.piece_on(spans, part)
    }
    /// The controls a span's polynomial has between any parameters, in the span
    /// or not.
    pub fn piece_on(&self, spans: [usize; 2], part: [[f64; 2]; 2]) -> Vec<[f64; 4]> {
        let first: [usize; 2] = std::array::from_fn(|i| spans[i] - self.degree[i]);
        let cut = |i: usize, controls: Vec<[f64; 4]>| {
            self.axis(i).restricted(spans[i], &controls, part[i])
        };
        let [m, n] = self.degree;
        let rows: Vec<Vec<[f64; 4]>> = (0..=m)
            .map(|i| {
                let row = (first[0] + i) * self.count[1] + first[1];
                cut(1, self.controls[row..=row + n].to_vec())
            })
            .collect();
        let columns: Vec<Vec<[f64; 4]>> = (0..=n)
            .map(|j| cut(0, rows.iter().map(|row| row[j]).collect()))
            .collect();
        (0..=m)
            .flat_map(|i| columns.iter().map(move |column| column[i]))
            .collect()
    }
    pub(super) fn degree(&self) -> [usize; 2] {
        self.degree
    }
    /// A place in a part with the slopes that the part has there. At a knot where
    /// the part ends they are those on its own side. `None` where the place is not
    /// in the part, or at a corner of it that no one side says.
    pub(super) fn beside(&self, known: &(Uv, Jet), part: &[[f64; 2]; 2]) -> Option<(Uv, Jet)> {
        let ((place, _), domain) = (known, self.domain());
        if (0..2).any(|i| place[i] < part[i][0] || place[i] > part[i][1]) {
            return None;
        }
        let starts = (0..2).any(|i| place[i] <= part[i][0] && part[i][0] > domain[i][0]);
        let ends = (0..2).any(|i| place[i] >= part[i][1] && part[i][1] < domain[i][1]);
        match (starts, ends) {
            (false, false) => Some(*known),
            (true, false) => Some((*place, self.slopes(*place, Knot::Starts))),
            (false, true) => Some((*place, self.slopes(*place, Knot::Ends))),
            (true, true) => None,
        }
    }
    pub(super) fn tree(&self) -> &Tree {
        self.tree.get_or_init(|| {
            let spans: [Vec<usize>; 2] = std::array::from_fn(|i| self.axis(i).spans().collect());
            // Every span each way, and every group that is halved on the way there.
            let ends = spans[0].len() * spans[1].len();
            let mut groups = Vec::with_capacity((2 * ends).saturating_sub(1));
            self.group(
                &spans,
                [[0, spans[0].len()], [0, spans[1].len()]],
                &mut groups,
            );
            Tree {
                groups,
                shares: self.degree.map(shares),
            }
        })
    }
    /// Adds a group of spans, and its halves after it.
    fn group(
        &self,
        spans: &[Vec<usize>; 2],
        part: [[usize; 2]; 2],
        groups: &mut Vec<Group>,
    ) -> usize {
        let own = groups.len();
        let ends = |i: usize| {
            let [from, to] = part[i];
            spans[i][from] - self.degree[i]..=spans[i][to - 1]
        };
        let controls =
            ends(0).flat_map(|row| ends(1).map(move |column| row * self.count[1] + column));
        groups.push(Group {
            hold: Hold::new(
                &controls.map(|at| self.controls[at]).collect::<Vec<_>>(),
                ends(1).count(),
            ),
            halves: None,
            part: std::array::from_fn(|i| {
                let [from, to] = part[i];
                [
                    self.knots[i][spans[i][from]],
                    self.knots[i][spans[i][to - 1] + 1],
                ]
            }),
            spans: std::array::from_fn(|i| {
                let [from, to] = part[i];
                [spans[i][from], spans[i][to - 1]]
            }),
            slopes: OnceLock::new(),
            piece: OnceLock::new(),
        });
        let wide = part.map(|[from, to]| to - from);
        if wide != [1, 1] {
            let i = usize::from(wide[1] > wide[0]);
            let middle = part[i][0] + wide[i] / 2;
            let mut halves = [part; 2];
            halves[0][i][1] = middle;
            halves[1][i][0] = middle;
            let [first, second] = halves;
            let first = self.group(spans, first, groups);
            let second = self.group(spans, second, groups);
            groups[own].halves = Some([first, second]);
        }
        own
    }
    /// The nearest point. `seed` is a place to look first. `round` marks a
    /// direction the surface closes in. `pay` is asked before each point is
    /// worked out, and the answer is `None` once it says no.
    pub fn nearest(
        &self,
        target: V,
        seed: Option<Uv>,
        round: [bool; 2],
        pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        self.nearest_in(self.domain(), target, seed, round, pay)
    }
    /// The nearest point inside a rectangle of the parameters.
    pub fn nearest_in(
        &self,
        region: [[f64; 2]; 2],
        target: V,
        seed: Option<Uv>,
        round: [bool; 2],
        mut pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        let (limits, stop) = (region.map(Some), self.grain(target));
        // A rectangle of no width has no parts to look at.
        let line = region.iter().any(|[from, to]| from >= to);
        let seed = seed.or(line.then(|| region.map(|[from, to]| 0.5 * (from + to))));
        let steps = |start: Uv, pay: &mut dyn FnMut() -> bool| -> Option<Climb> {
            climb(
                |uv| pay().then(|| self.jet(uv, Knot::Starts)),
                target,
                start,
                limits,
                round,
                stop,
            )
        };
        let own = |found: Climb| (found, Some(found.uv));
        let best = match seed {
            Some(seed) => Some(own(steps(seed, &mut pay)?)),
            None => None,
        };
        let slack = (4.0 * stop).max(SLACK);
        search(
            self,
            &Law::Own(target),
            SetOff::default(),
            region,
            best,
            slack,
            |uv, least| {
                if !pay() {
                    return None;
                }
                // Steps start only from a place that is already nearer.
                if least.is_some_and(|least| length(sub(self.point(uv), target)) >= least) {
                    return Some(None);
                }
                steps(uv, &mut pay).map(|found| Some(own(found)))
            },
        )
    }
    /// The nearest place of what `law` makes of the net, or of its points set
    /// off from there, inside a rectangle of the parameters.
    ///
    /// `reach` is given a place of the net and the least distance so far. It
    /// answers with where steps on the carrier itself lead from there, with
    /// nothing where the place promises no better, or with `None` once the
    /// work is not paid for, which ends the search. `best` is an answer already
    /// known, and a point nearer by less than `slack` is not looked for.
    pub fn search(
        &self,
        law: &Law,
        off: SetOff,
        region: [[f64; 2]; 2],
        best: Option<Found>,
        slack: f64,
        reach: impl FnMut(Uv, Option<f64>) -> Option<Option<Found>>,
    ) -> Option<Nearest> {
        search(self, law, off, region, best, slack, reach)
    }
    /// The place on this net whose points, turned or swept, come nearest.
    fn nearest_by(
        &self,
        law: &Law,
        range: [f64; 2],
        slack: f64,
        mut pay: impl FnMut() -> bool,
        mut steps: impl FnMut(f64) -> Option<Climb>,
    ) -> Option<Nearest> {
        search(
            self,
            law,
            SetOff::default(),
            [range, [0.0, 1.0]],
            None,
            slack,
            |uv, least| {
                if !pay() {
                    return None;
                }
                if least.is_some_and(|least| law.gap(self.point(uv)) >= least) {
                    return Some(None);
                }
                steps(uv[0]).map(|found| Some((found, None)))
            },
        )
    }
}

/// A point nearer by less than this, in millimetres, is as near.
pub(super) const SLACK: f64 = 1e-9;

/// A control times its weight about an origin, each rounded once.
fn weighted(
    (point, w): ([ControlNumber<'_>; 3], &Real),
    origin: &[Rational; 3],
    dec: &Decider,
) -> Result<[f64; 4], Refusal> {
    let weight = number(w, dec)?;
    let exact = w.rational_ref();
    let plain = exact == Some(&Rational::one());
    let mut out = [0.0, 0.0, 0.0, weight];
    for ((out, value), origin) in out.iter_mut().zip(point).zip(origin) {
        let near = || match value {
            ControlNumber::Short(value) => Ok(value.to_f64_nearest()),
            ControlNumber::Real(value) => number(value, dec),
        };
        *out = if plain && origin.is_zero() {
            near()?
        } else if let Some((value, w)) = value.as_rational().zip(exact) {
            (&(&value - origin) * w).to_f64_nearest()
        } else {
            (near()? - origin.to_f64_nearest()) * weight
        };
    }
    Ok(out)
}

/// A spline curve.
#[derive(Clone, Debug)]
pub struct Strand(Net);

impl Strand {
    /// A curve from its parts, as [`Net::new`] takes them.
    pub fn new(degree: usize, knots: Vec<f64>, controls: Vec<[f64; 4]>) -> Option<Self> {
        Net::new([degree, 0], [knots, vec![0.0, 1.0]], controls).map(Self)
    }
    /// An exact curve, moved by `-origin` before it is rounded. One unit of
    /// work for each number.
    pub fn of(
        source: &BSplineCurve,
        origin: &[Rational; 3],
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        dec.charge_work((source.knots().len() + 4 * source.control_count()) as u64)?;
        let mut controls = Vec::with_capacity(source.control_count());
        for i in 0..source.control_count() {
            if i % 256 == 0 {
                dec.check_deadline()?;
            }
            controls.push(weighted(source.read_control(i), origin, dec)?);
        }
        let [knots, low] = split(source.knots());
        let mut out = Self::new(source.degree(), knots, controls).ok_or_else(unread)?;
        out.0.low[0] = low;
        Ok(out)
    }
    /// An exact curve where it stands.
    pub fn read(source: &BSplineCurve, dec: &mut Decider) -> Result<Self, Refusal> {
        Self::of(source, &std::array::from_fn(|_| Rational::zero()), dec)
    }
    /// The curve as a surface that does not change along its second parameter.
    pub fn net(&self) -> &Net {
        &self.0
    }
    /// The same curve with every control carried to another place by a map that
    /// takes lines to lines.
    pub fn moved(&self, map: impl Fn(V) -> V) -> Option<Self> {
        let controls = self
            .0
            .controls
            .iter()
            .map(|c| {
                let [x, y, z] = scaled(map(scaled([c[0], c[1], c[2]], 1.0 / c[3])), c[3]);
                [x, y, z, c[3]]
            })
            .collect();
        let mut out = Self::new(self.0.degree[0], self.0.knots[0].clone(), controls)?;
        out.0.low[0].clone_from(&self.0.low[0]);
        Some(out)
    }
    /// The parameters the curve has.
    pub fn domain(&self) -> [f64; 2] {
        self.0.axis(0).domain()
    }
    /// The distinct knots strictly inside the domain.
    pub fn breaks(&self) -> Vec<f64> {
        self.0.breaks(0)
    }
    /// How far from the origin the controls reach.
    pub fn size(&self) -> f64 {
        self.0.size
    }
    /// The point with its derivatives, those of the first parameter, held to
    /// the domain.
    pub fn jet(&self, t: f64, knot: Knot) -> Jet {
        self.0.jet([t, 0.0], knot)
    }
    /// The point with its first derivative, held to the domain, which costs less.
    pub fn slopes(&self, t: f64, knot: Knot) -> Jet {
        self.0.slopes([t, 0.0], knot)
    }
    /// The point alone.
    pub fn point(&self, t: f64) -> V {
        self.0.point([t, 0.0])
    }
    /// An estimate of the rounding error of each coordinate of the point.
    pub fn lost(&self, t: f64) -> f64 {
        self.0.lost([t, 0.0])
    }
    /// The point alone. Past an end the last span's polynomial goes on.
    pub fn carried(&self, t: f64) -> Jet {
        self.0.carried([t, 0.0])
    }
    /// The nearest point, as [`Net::nearest`] finds it.
    pub fn nearest(
        &self,
        target: V,
        seed: Option<f64>,
        round: bool,
        pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        self.0
            .nearest(target, seed.map(|t| [t, 0.0]), [round, false], pay)
    }
    /// The nearest point between two of its parameters.
    pub fn nearest_in(
        &self,
        range: [f64; 2],
        target: V,
        seed: Option<f64>,
        pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        let seed = seed.map(|t| [t, 0.0]);
        self.0
            .nearest_in([range, [0.0, 1.0]], target, seed, [false; 2], pay)
    }
    /// The parameter whose point, swept along `way` as far as it takes, comes
    /// nearest.
    pub fn nearest_swept(
        &self,
        target: V,
        way: V,
        round: bool,
        pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        let way = unit(way)?;
        let flat = |d: V| along(d, way, -dot(d, way));
        self.nearest_plane(
            &Law::Swept(target, way),
            self.domain(),
            target,
            round,
            pay,
            |jet| Jet {
                p: along(jet.p, way, dot(sub(target, jet.p), way)),
                d: jet.d.map(flat),
                dd: jet.dd.map(flat),
            },
        )
    }
    /// The curve in a half plane of the frame's axis: how far out, how high, and
    /// nothing. A point turned about the axis is then as far from it as a point
    /// of that plane is. `None` where the curve leaves every such half plane by
    /// more than rounding tells of the distance from the axis.
    pub fn half_plane(&self, f: &Frame) -> Option<Self> {
        let points = || {
            self.0.controls.iter().map(|c| {
                let [x, y, _] = f.local(scaled([c[0], c[1], c[2]], 1.0 / c[3]));
                [x, y]
            })
        };
        let [x, y] = points().max_by(|a, b| a[0].hypot(a[1]).total_cmp(&b[0].hypot(b[1])))?;
        let far = x.hypot(y);
        if !(far > 0.0 && far.is_finite()) {
            return None;
        }
        let (e, g) = (x / far, y / far);
        let (mut least, mut aside) = (f64::INFINITY, 0.0_f64);
        for [x, y] in points() {
            least = least.min(x * e + y * g);
            aside = aside.max((y * e - x * g).abs());
        }
        // A point `aside` from the plane is farther from the axis than it is out
        // in the plane by the lesser of that and its square over twice the
        // distance out.
        let stop = self.0.grain(f.o);
        let flat = aside <= stop || aside * aside <= 2.0 * least * stop;
        if least < -stop || !flat {
            return None;
        }
        self.moved(|p| {
            let [x, y, z] = f.local(p);
            [x * e + y * g, z, 0.0]
        })
    }
    /// The parameter whose point, turned about the frame's axis as far as it
    /// takes, comes nearest, between two of the curve's parameters. The point given is that
    /// one before it is turned. A curve that has a half plane
    /// ([`Self::half_plane`]) is searched for less there.
    pub fn nearest_turned(
        &self,
        range: [f64; 2],
        target: V,
        f: &Frame,
        round: bool,
        pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        let l = f.local(target);
        let there = [l[0].hypot(l[1]), l[2]];
        // In the half plane of the axis: how far out, and how high.
        self.nearest_plane(&Law::Turned(*f, there), range, target, round, pay, |jet| {
            f.half_plane(jet)
        })
    }
    fn nearest_plane(
        &self,
        law: &Law,
        range: [f64; 2],
        target: V,
        round: bool,
        mut pay: impl FnMut() -> bool,
        map: impl Fn(Jet) -> Jet,
    ) -> Option<Nearest> {
        let aim = match law {
            Law::Own(aim) | Law::Swept(aim, _) => *aim,
            Law::Turned(_, [out, up]) => [*out, *up, 0.0],
        };
        let (limits, stop) = ([Some(range), None], self.0.grain(target));
        let paid = std::cell::RefCell::new(&mut pay);
        let found = self.0.nearest_by(
            law,
            range,
            (4.0 * stop).max(SLACK),
            || (paid.borrow_mut())(),
            |t| {
                climb(
                    |uv| (paid.borrow_mut())().then(|| map(self.jet(uv[0], Knot::Starts))),
                    aim,
                    [t, 0.0],
                    limits,
                    [round, false],
                    stop,
                )
            },
        )?;
        Some(Nearest {
            at: Climb {
                p: self.point(found.at.uv[0]),
                ..found.at
            },
            ..found
        })
    }
}
