//! Pieces of edges and faces for the search of the nearest place.
//!
//! A piece gives a convex hull that holds it, places that are surely on it, and
//! its two halves. Lines, arcs, splines and all faces but planes are rational
//! Bezier curves or tensor patches with positive weights, so one kind of piece
//! serves them: the hull of its controls holds it, its corner controls lie on
//! it, and de Casteljau's cut gives the halves (G. Farin, "Curves and Surfaces
//! for CAGD", 2002). A curve known only as the meeting of two surfaces is a
//! certified trace, held by its middle and the range of its derivative.
//!
//! Every number is a machine interval rounded outward. Nothing here decides or
//! refuses.

use catallax_intersect::CurveTrace;
use catallax_numbers::{Ball, Decider, Interval, Rational, Real};
use catallax_shapes::{Point3, Vector3};
use std::rc::Rc;

use super::poly::Poly;

pub(super) type P3 = [Interval; 3];
/// A control as (x w, y w, z w, w).
pub(super) type Weighted = [Interval; 4];
pub(super) type F3 = [f64; 3];

thread_local! {
    /// Work done on this thread since it was last taken.
    static WORK: std::cell::Cell<u64> = const { std::cell::Cell::new(0) };
}

/// Counts work in machine numbers, in units that take about as long as a unit of
/// exact work, so that one allowance stops both alike.
pub(super) fn work(units: usize) {
    WORK.with(|work| work.set(work.get().saturating_add(units as u64)));
}
pub(super) fn take_work() -> u64 {
    WORK.with(std::cell::Cell::take)
}

pub(super) fn point(value: f64) -> Interval {
    Interval::point(value).unwrap_or_else(Interval::entire)
}
pub(super) fn span(lo: f64, hi: f64) -> Interval {
    Interval::new(lo, hi).unwrap_or_else(Interval::entire)
}
/// The square root of what an interval holds at or above zero.
pub(super) fn root(value: Interval) -> Interval {
    span(value.lo().max(0.0), value.hi().max(0.0))
        .sqrt()
        .unwrap_or_else(Interval::entire)
}
pub(super) fn size(value: Interval) -> Interval {
    if value.lo() >= 0.0 {
        value
    } else if value.hi() <= 0.0 {
        -value
    } else {
        span(0.0, value.hi().max(-value.lo()))
    }
}
pub(super) fn minus(a: &P3, b: &P3) -> P3 {
    std::array::from_fn(|k| a[k] - b[k])
}
pub(super) fn plus(a: &P3, b: &P3) -> P3 {
    std::array::from_fn(|k| a[k] + b[k])
}
pub(super) fn times(a: &P3, by: Interval) -> P3 {
    a.map(|x| x * by)
}
pub(super) fn dot(a: &P3, b: &P3) -> Interval {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross(a: &P3, b: &P3) -> P3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn length(a: &P3) -> Interval {
    root(a[0].square() + a[1].square() + a[2].square())
}
/// A vector over its length, or nothing for one that may be zero.
pub(super) fn unit(a: &P3) -> Option<P3> {
    let by = length(a);
    (by.lo() > 0.0).then(|| a.map(|x| x / by))
}
pub(super) fn middle(a: &P3) -> F3 {
    a.map(|x| x.mid())
}
pub(super) fn fdot(a: &F3, b: &F3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn fminus(a: &F3, b: &F3) -> F3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// A number as an interval. Its kept enclosure serves where that is about as
/// narrow as machine numbers allow for a part of a millimetre or more: a turned
/// part has thousands of numbers, and each finer enclosure is charged.
pub(super) fn read(value: &Real, dec: &mut Decider) -> Interval {
    let kept = value.approx();
    if kept.width() <= 32.0 * f64::EPSILON * kept.mid().abs().max(1.0) {
        return kept;
    }
    dec.enclose_budgeted_at(value, 96)
        .map_or(kept, |ball| of_ball(&ball))
}
pub(super) fn of_ball(ball: &Ball) -> Interval {
    span(
        Interval::from_rational(&ball.lo()).lo(),
        Interval::from_rational(&ball.hi()).hi(),
    )
}
pub(super) fn place(p: &Point3, dec: &mut Decider) -> P3 {
    [&p.x, &p.y, &p.z].map(|x| read(x, dec))
}
pub(super) fn vector(v: &Vector3, dec: &mut Decider) -> P3 {
    [&v.x, &v.y, &v.z].map(|x| read(x, dec))
}

/// The line that a piece turns about.
pub(super) struct Axis {
    pub(super) at: P3,
    pub(super) way: P3,
}

/// A rational Bezier curve or tensor patch with positive weights.
#[derive(Clone)]
pub(super) struct Net {
    controls: Vec<Weighted>,
    /// Controls along the first and the second parameter; one for a parameter
    /// the piece does not have. The first is the outer index.
    pub(super) count: [usize; 2],
    /// The axis that the first parameter turns about.
    pub(super) round: Option<Rc<Axis>>,
    /// The centre and radius of the ball whose skin the piece is part of.
    pub(super) ball: Option<Rc<(P3, Interval)>>,
    /// The sides, first and last along each parameter, where the surface may
    /// turn a corner or end without an edge of the face there.
    sharp: [[bool; 2]; 2],
    hull: Vec<P3>,
    mid: Vec<F3>,
    /// Whether every weight is one.
    plain: bool,
}

fn blend(a: &Weighted, b: &Weighted, t: Interval) -> Weighted {
    let s = point(1.0) - t;
    std::array::from_fn(|k| a[k] * s + b[k] * t)
}

/// De Casteljau's two parts of a row at a parameter.
fn cut(row: &[Weighted], t: Interval) -> [Vec<Weighted>; 2] {
    let mut row = row.to_vec();
    let (mut low, mut high) = (vec![row[0]], vec![row[row.len() - 1]]);
    for count in (1..row.len()).rev() {
        for i in 0..count {
            row[i] = blend(&row[i], &row[i + 1], t);
        }
        low.push(row[0]);
        high.push(row[count - 1]);
    }
    high.reverse();
    [low, high]
}

pub(super) fn weighted(p: &P3, weight: Interval) -> Weighted {
    [p[0] * weight, p[1] * weight, p[2] * weight, weight]
}

impl Net {
    /// Nothing for a net with a weight that is not surely positive.
    pub(super) fn new(controls: Vec<Weighted>, count: [usize; 2]) -> Option<Self> {
        if controls.len() != count[0] * count[1]
            || controls
                .iter()
                .any(|c| c[3].lo().is_nan() || c[3].lo() <= 0.0)
        {
            return None;
        }
        let one = |w: &Interval| w.lo().total_cmp(&1.0).is_eq() && w.hi().total_cmp(&1.0).is_eq();
        let plain = controls.iter().all(|c| one(&c[3]));
        let hull: Vec<P3> = controls
            .iter()
            .map(|c| {
                if plain {
                    [c[0], c[1], c[2]]
                } else {
                    [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
                }
            })
            .collect();
        let mid = hull.iter().map(middle).collect();
        Some(Self {
            controls,
            count,
            round: None,
            ball: None,
            sharp: [[false; 2]; 2],
            hull,
            mid,
            plain,
        })
    }

    pub(super) fn hull(&self) -> &[P3] {
        &self.hull
    }
    pub(super) fn weights(&self) -> Vec<Interval> {
        self.controls.iter().map(|c| c[3]).collect()
    }

    /// The same curve from its other end.
    pub(super) fn reversed(&self) -> Self {
        let mut out = self.clone();
        out.controls.reverse();
        out.hull.reverse();
        out.mid.reverse();
        out
    }

    /// How far two curves of one degree are from each other at most, at equal
    /// parameters. A common factor of the weights says nothing, and a relative
    /// difference of the others moves a place by twice that share of the hull.
    pub(super) fn off(&self, other: &Self) -> Option<f64> {
        if self.count != other.count {
            return None;
        }
        let (mut far, mut share) = (0.0_f64, 0.0_f64);
        for (i, (p, q)) in self.hull.iter().zip(&other.hull).enumerate() {
            far = far.max(length(&minus(p, q)).hi());
            let ratio = |net: &Self| net.controls[i][3] / net.controls[0][3];
            share = share.max(size(ratio(self) / ratio(other) - point(1.0)).hi());
        }
        let wide = bounds(&self.hull)
            .iter()
            .fold(0.0_f64, |m, [lo, hi]| m.max(hi - lo));
        let off = far + 8.0 * share * wide;
        (off.is_finite() && share < 0.1).then_some(off)
    }

    pub(super) fn single(p: P3) -> Self {
        Self::new(vec![weighted(&p, point(1.0))], [1, 1]).expect("one is positive")
    }

    pub(super) fn segment(a: P3, b: P3) -> Self {
        let one = point(1.0);
        Self::new(vec![weighted(&a, one), weighted(&b, one)], [2, 1]).expect("one is positive")
    }

    pub(super) fn about(mut self, axis: &Rc<Axis>) -> Self {
        self.round = Some(axis.clone());
        self
    }

    pub(super) fn of_ball(mut self, ball: &Rc<(P3, Interval)>) -> Self {
        self.ball = Some(ball.clone());
        self
    }

    fn with(&self, controls: Vec<Weighted>) -> Option<Self> {
        let mut net = Self::new(controls, self.count)?;
        net.round.clone_from(&self.round);
        net.ball.clone_from(&self.ball);
        net.sharp = self.sharp;
        Some(net)
    }

    pub(super) fn with_sharp(mut self, sides: [[bool; 2]; 2]) -> Self {
        self.sharp = sides;
        self
    }

    /// Whether the piece may hold a place where the surface has no normal: a
    /// side drawn to one point, such as the tip of a cone, or a side where it may
    /// turn a corner. A ball's poles are smooth.
    fn is_sharp(&self) -> bool {
        let [n, m] = self.count;
        if n < 2 || m < 2 {
            return false;
        }
        let drawn = |axis: usize, at: usize| {
            let row = self.row(1 - axis, at);
            let first = row[0].map(|x| x / row[0][3]);
            row.iter().all(|c| {
                let step = c.map(|x| x / c[3]);
                (0..3).all(|k| (step[k] - first[k]).contains_zero())
            })
        };
        self.sharp.iter().flatten().any(|sharp| *sharp)
            || self.ball.is_none()
                && (drawn(0, 0) || drawn(0, n - 1) || drawn(1, 0) || drawn(1, m - 1))
    }

    /// The curve swept by a vector, from one part of it to another.
    pub(super) fn swept(&self, by: &P3, from: Interval, to: Interval) -> Option<Self> {
        let mut controls = Vec::with_capacity(2 * self.controls.len());
        for c in &self.controls {
            for t in [from, to] {
                controls.push([
                    c[0] + by[0] * t * c[3],
                    c[1] + by[1] * t * c[3],
                    c[2] + by[2] * t * c[3],
                    c[3],
                ]);
            }
        }
        Self::new(controls, [self.count[0], 2])
    }

    fn row(&self, axis: usize, at: usize) -> Vec<Weighted> {
        (0..self.count[axis])
            .map(|i| {
                self.controls[if axis == 0 {
                    i * self.count[1] + at
                } else {
                    at * self.count[1] + i
                }]
            })
            .collect()
    }

    /// The parts before and after a parameter.
    fn parts(&self, axis: usize, t: Interval) -> Option<[Self; 2]> {
        let rows: Vec<[Vec<Weighted>; 2]> = (0..self.count[1 - axis])
            .map(|at| cut(&self.row(axis, at), t))
            .collect();
        let part = |side: usize| -> Vec<Weighted> {
            let mut out = Vec::with_capacity(self.controls.len());
            for i in 0..self.count[0] {
                for j in 0..self.count[1] {
                    let (along, at) = if axis == 0 { (i, j) } else { (j, i) };
                    out.push(rows[at][side][along]);
                }
            }
            out
        };
        let [mut low, mut high] = [self.with(part(0))?, self.with(part(1))?];
        // The cut between them is no side of the surface.
        low.sharp[axis][1] = false;
        high.sharp[axis][0] = false;
        Some([low, high])
    }

    /// The part of a curve between two parameters.
    pub(super) fn between(&self, from: Interval, to: Interval) -> Option<Self> {
        let [_, after] = self.parts(0, from)?;
        let share = (to - from) / (point(1.0) - from);
        let [before, _] = after.parts(0, share)?;
        Some(before)
    }

    /// The same curve or patch with its corner controls put to places known
    /// more closely.
    pub(super) fn ending(mut self, ends: [Option<P3>; 2]) -> Self {
        let last = self.controls.len() - 1;
        for (i, end) in [0, last].into_iter().zip(ends) {
            if let Some(end) = end {
                self.controls[i] = weighted(&end, self.controls[i][3]);
                self.hull[i] = end;
                self.mid[i] = middle(&end);
            }
        }
        self
    }

    fn at<T: Copy>(
        &self,
        read: impl Fn(&Weighted) -> [T; 4],
        blend: impl Fn(&[T; 4], &[T; 4], usize) -> [T; 4],
    ) -> [T; 4] {
        let [n, m] = self.count;
        let mut column = Vec::with_capacity(n);
        for i in 0..n {
            let mut row: Vec<[T; 4]> = (0..m).map(|j| read(&self.controls[i * m + j])).collect();
            for count in (1..m).rev() {
                for j in 0..count {
                    row[j] = blend(&row[j], &row[j + 1], 1);
                }
            }
            column.push(row[0]);
        }
        for count in (1..n).rev() {
            for i in 0..count {
                column[i] = blend(&column[i], &column[i + 1], 0);
            }
        }
        column[0]
    }

    pub(super) fn near(&self, t: [f64; 2]) -> F3 {
        let c = self.at(
            |c| c.map(|x| x.mid()),
            |a, b, axis| std::array::from_fn(|k| a[k] * (1.0 - t[axis]) + b[k] * t[axis]),
        );
        [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
    }

    /// The place at a parameter in the unit square.
    pub(super) fn on(&self, t: [f64; 2]) -> P3 {
        let c = self.at(|c| *c, |a, b, axis| blend(a, b, point(t[axis])));
        [c[0] / c[3], c[1] / c[3], c[2] / c[3]]
    }

    /// A box that holds the derivative along one parameter, times a positive
    /// number, over the whole piece.
    fn slope(&self, axis: usize) -> P3 {
        let [n, m] = self.count;
        let step = if axis == 0 { m } else { 1 };
        let mut out: Option<P3> = None;
        let mut hold = |v: P3| {
            out = Some(match out {
                None => v,
                Some(o) => std::array::from_fn(|k| o[k].hull(&v[k])),
            });
        };
        let pairs = (0..n)
            .flat_map(|i| (0..m).map(move |j| (i, j)))
            .filter(|&(i, j)| if axis == 0 { i + 1 < n } else { j + 1 < m })
            .map(|(i, j)| (i * m + j, i * m + j + step));
        if self.plain {
            for (a, b) in pairs {
                hold(minus(&self.hull[b], &self.hull[a]));
            }
            return out.unwrap_or([Interval::entire(); 3]);
        }
        // With places measured from the middle, S' w = A' - w' S for the sum A
        // of the weighted controls and the sum w of the weights.
        let centre = self.centre().map(point);
        let (mut rate, mut change): (Option<P3>, Option<Interval>) = (None, None);
        for (a, b) in pairs {
            let (a, b) = (&self.controls[a], &self.controls[b]);
            let w = b[3] - a[3];
            let d: P3 = std::array::from_fn(|k| (b[k] - a[k]) - w * centre[k]);
            rate = Some(rate.map_or(d, |r| std::array::from_fn(|k| r[k].hull(&d[k]))));
            change = Some(change.map_or(w, |c| c.hull(&w)));
        }
        let (Some(rate), Some(change)) = (rate, change) else {
            return [Interval::entire(); 3];
        };
        let [bounds_x, bounds_y, bounds_z] = bounds(&self.hull);
        let hull = [bounds_x, bounds_y, bounds_z].map(|[lo, hi]| span(lo, hi));
        std::array::from_fn(|k| rate[k] - change * (hull[k] - centre[k]))
    }

    fn centre(&self) -> F3 {
        let n = self.mid.len() as f64;
        std::array::from_fn(|k| self.mid.iter().map(|p| p[k]).sum::<f64>() / n)
    }

    /// The greatest reach along a parameter, and how far the controls leave the
    /// straight way there.
    fn measure(&self, axis: usize) -> [f64; 2] {
        let [n, m] = self.count;
        if self.count[axis] < 2 {
            return [0.0; 2];
        }
        let (steps, lines) = if axis == 0 { (n, m) } else { (m, n) };
        let at = |i: usize, line: usize| {
            &self.mid[if axis == 0 {
                i * m + line
            } else {
                line * m + i
            }]
        };
        let norm = |v: F3| fdot(&v, &v).sqrt();
        let (mut reach, mut bend) = (0.0_f64, 0.0_f64);
        for line in 0..lines {
            let (a, b) = (at(0, line), at(steps - 1, line));
            for i in 1..steps {
                reach = reach.max(norm(fminus(at(i, line), a)));
                let t = i as f64 / (steps - 1) as f64;
                let straight = std::array::from_fn(|k| a[k] * (1.0 - t) + b[k] * t);
                bend = bend.max(norm(fminus(at(i, line), &straight)));
            }
        }
        [reach, bend]
    }

    /// The place's coordinates times the weight, and the weight.
    pub(super) fn polys(&self) -> [Poly; 4] {
        std::array::from_fn(|k| Poly::new(self.count, self.controls.iter().map(|c| c[k]).collect()))
    }

    /// The curve at the first or last value of one parameter.
    pub(super) fn side(&self, axis: usize, last: bool) -> Option<Self> {
        let at = if last { self.count[axis] - 1 } else { 0 };
        let row = self.row(1 - axis, at);
        let count = row.len();
        let mut side = Self::new(row, [count, 1])?;
        side.ball.clone_from(&self.ball);
        // Only what the first parameter draws turns about the axis.
        if axis == 1 {
            side.round.clone_from(&self.round);
        }
        Some(side)
    }

    /// The part between parameters that may lie beyond the piece's own, where
    /// the same polynomials go on.
    pub(super) fn over(&self, ranges: [[f64; 2]; 2]) -> Option<Self> {
        let one = point(1.0);
        let mut net = self.clone();
        net.round = None;
        net.ball = None;
        for (axis, [from, to]) in ranges.into_iter().enumerate() {
            if self.count[axis] < 2 {
                continue;
            }
            let (from, to) = (point(from), point(to));
            net = if from.lo() < 0.5 {
                let [_, after] = net.parts(axis, from)?;
                let [part, _] = after.parts(axis, (to - from) / (one - from))?;
                part
            } else {
                let [before, _] = net.parts(axis, to)?;
                let [_, part] = before.parts(axis, from / to)?;
                part
            };
        }
        Some(net)
    }

    /// Distance from the axis and height along it of the controls at one turn.
    pub(super) fn meridian(&self) -> Vec<P3> {
        self.hull[..self.count[1]].to_vec()
    }
}

/// Part of one stretch of a certified trace.
#[derive(Clone)]
pub(super) struct Traced {
    curve: Rc<CurveTrace>,
    piece: usize,
    range: [Rational; 2],
    hull: Vec<P3>,
    mid: Vec<F3>,
    ends: [P3; 2],
    slope: P3,
}

impl Traced {
    fn new(
        curve: &Rc<CurveTrace>,
        piece: usize,
        range: [Rational; 2],
        dec: &Decider,
    ) -> Option<Self> {
        const BITS: u32 = 96;
        let trace = &curve.pieces()[piece];
        let at = |t: &Rational| -> Option<P3> {
            let place = trace.evaluate(&Ball::from_rational(t, BITS), dec).ok()?;
            Some(place.each_ref().map(of_ball))
        };
        let whole =
            Ball::from_rational(&range[0], BITS).hull(&Ball::from_rational(&range[1], BITS));
        let ends = [at(&range[0])?, at(&range[1])?];
        let half = Interval::from_rational(&(&range[1] - &range[0]).mul_pow2(-1));
        let slope = trace
            .derivative(&whole, dec)
            .ok()
            .map_or([Interval::entire(); 3], |d| d.each_ref().map(of_ball));
        let centre = at(&(&range[0] + &range[1]).mul_pow2(-1))?;
        let reach = times(&slope, half);
        let mut hull = vec![minus(&centre, &reach), plus(&centre, &reach)];
        let wide = |hull: &[P3]| {
            bounds(hull)
                .iter()
                .fold(0.0_f64, |m, [lo, hi]| m.max(hi - lo))
        };
        if let Ok(held) = trace.enclose(&whole, dec) {
            let held = vec![held.each_ref().map(of_ball)];
            if !wide(&hull).is_finite() || wide(&held) < wide(&hull) / 2.0 {
                hull = held;
            }
        }
        let mid = hull.iter().map(middle).collect();
        Some(Self {
            curve: curve.clone(),
            piece,
            range,
            hull,
            mid,
            ends,
            slope,
        })
    }

    /// The pieces of a trace.
    pub(super) fn all(curve: CurveTrace, dec: &Decider) -> Option<Vec<Cell>> {
        let curve = Rc::new(curve);
        let mut cells = Vec::new();
        for piece in 0..curve.pieces().len() {
            for i in 0..4 {
                let at = |i| Rational::from_ratio(i, 4).expect("nonzero");
                cells.push(Cell::Traced(Box::new(Self::new(
                    &curve,
                    piece,
                    [at(i), at(i + 1)],
                    dec,
                )?)));
            }
        }
        Some(cells)
    }
}

/// A piece of an edge or a face.
#[derive(Clone)]
pub(super) enum Cell {
    Net(Net),
    Traced(Box<Traced>),
}

impl Cell {
    pub(super) fn hull(&self) -> &[P3] {
        match self {
            Self::Net(net) => &net.hull,
            Self::Traced(trace) => &trace.hull,
        }
    }
    pub(super) fn mid(&self) -> &[F3] {
        match self {
            Self::Net(net) => &net.mid,
            Self::Traced(trace) => &trace.mid,
        }
    }
    pub(super) fn net(&self) -> Option<&Net> {
        match self {
            Self::Net(net) => Some(net),
            Self::Traced(_) => None,
        }
    }
    pub(super) fn centre(&self) -> F3 {
        let mid = self.mid();
        std::array::from_fn(|k| mid.iter().map(|p| p[k]).sum::<f64>() / mid.len() as f64)
    }

    /// How many parameters the piece has.
    pub(super) fn dims(&self) -> usize {
        match self {
            Self::Net(net) => net.count.iter().filter(|n| **n > 1).count(),
            Self::Traced(_) => 1,
        }
    }

    /// Places surely on the piece: its ends or corners.
    pub(super) fn corners(&self) -> Vec<P3> {
        match self {
            Self::Net(net) => {
                let [n, m] = net.count;
                let mut at = vec![0, m - 1, (n - 1) * m, n * m - 1];
                at.sort_unstable();
                at.dedup();
                at.into_iter().map(|i| net.hull[i]).collect()
            }
            Self::Traced(trace) => trace.ends.to_vec(),
        }
    }

    /// The first and last place of a curve.
    pub(super) fn ends(&self) -> [P3; 2] {
        match self {
            Self::Net(net) => [net.hull[0], net.hull[net.hull.len() - 1]],
            Self::Traced(trace) => trace.ends,
        }
    }

    pub(super) fn measure(&self, axis: usize) -> [f64; 2] {
        match self {
            Self::Net(net) => net.measure(axis),
            Self::Traced(trace) if axis == 0 => {
                let [a, b] = trace.ends.each_ref().map(middle);
                let way = fminus(&b, &a);
                let reach = fdot(&way, &way).sqrt();
                let wide = bounds(&trace.hull)
                    .iter()
                    .zip(&way)
                    .fold(0.0_f64, |m, ([lo, hi], w)| m.max(hi - lo - w.abs()));
                [reach, wide]
            }
            Self::Traced(_) => [0.0; 2],
        }
    }

    pub(super) fn halves(&self, axis: usize, dec: &Decider) -> Option<[Self; 2]> {
        match self {
            Self::Net(net) => net.parts(axis, point(0.5)).map(|p| p.map(Self::Net)),
            Self::Traced(trace) => {
                let half = (&trace.range[0] + &trace.range[1]).mul_pow2(-1);
                let part = |range| {
                    Traced::new(&trace.curve, trace.piece, range, dec)
                        .map(|part| Self::Traced(Box::new(part)))
                };
                Some([
                    part([trace.range[0].clone(), half.clone()])?,
                    part([half, trace.range[1].clone()])?,
                ])
            }
        }
    }

    /// Whether the piece may hold a place without a normal.
    pub(super) fn is_sharp(&self) -> bool {
        self.net().is_some_and(Net::is_sharp)
    }

    /// Boxes of the derivatives, each times a positive number.
    pub(super) fn slopes(&self) -> Vec<P3> {
        match self {
            Self::Net(net) => (0..2)
                .filter(|&axis| net.count[axis] > 1)
                .map(|axis| net.slope(axis))
                .collect(),
            Self::Traced(trace) => vec![trace.slope],
        }
    }

    /// The place at parameters in the unit square, near and surely.
    pub(super) fn near(&self, t: [f64; 2]) -> F3 {
        match self {
            Self::Net(net) => net.near(t),
            Self::Traced(trace) => {
                let [a, b] = trace.ends.each_ref().map(middle);
                std::array::from_fn(|k| a[k] * (1.0 - t[0]) + b[k] * t[0])
            }
        }
    }
    pub(super) fn on(&self, t: [f64; 2], dec: &Decider) -> Option<P3> {
        match self {
            Self::Net(net) => Some(net.on(t)),
            Self::Traced(trace) => {
                let [lo, hi] = &trace.range;
                let t = lo + &(&(hi - lo) * &Rational::from_f64_exact(t[0])?);
                let place = trace.curve.pieces()[trace.piece]
                    .evaluate(&Ball::from_rational(&t, 96), dec)
                    .ok()?;
                Some(place.each_ref().map(of_ball))
            }
        }
    }
}

/// The box of some places.
pub(super) fn bounds(places: &[P3]) -> [[f64; 2]; 3] {
    [0, 1, 2].map(|k| {
        places
            .iter()
            .fold([f64::INFINITY, f64::NEG_INFINITY], |r, p| {
                [r[0].min(p[k].lo()), r[1].max(p[k].hi())]
            })
    })
}

/// A number no greater than the distance between two boxes.
pub(super) fn boxes_apart(a: &[[f64; 2]; 3], b: &[[f64; 2]; 3]) -> f64 {
    let mut sum = point(0.0);
    for k in 0..3 {
        let gap = (point(b[k][0]) - point(a[k][1]))
            .lo()
            .max((point(a[k][0]) - point(b[k][1])).lo())
            .max(0.0);
        sum = sum + point(gap).square();
    }
    root(sum).lo().max(0.0)
}

/// The nearest point to the origin of the hull of at most four points, and the
/// points it needs.
fn nearest_of(simplex: &[F3]) -> (F3, Vec<usize>) {
    let mut best: (f64, F3, Vec<usize>) = (f64::INFINITY, [0.0; 3], Vec::new());
    for mask in 1_u32..(1 << simplex.len()) {
        let used: Vec<usize> = (0..simplex.len())
            .filter(|i| mask & (1 << i) != 0)
            .collect();
        let base = simplex[used[0]];
        let edges: Vec<F3> = used[1..]
            .iter()
            .map(|&i| fminus(&simplex[i], &base))
            .collect();
        let n = edges.len();
        // Least squares for the shares of the edges.
        let mut rows: Vec<Vec<f64>> = (0..n)
            .map(|i| {
                let mut row: Vec<f64> = edges.iter().map(|e| fdot(&edges[i], e)).collect();
                row.push(-fdot(&edges[i], &base));
                row
            })
            .collect();
        let Some(shares) = solve(&mut rows) else {
            continue;
        };
        if shares.iter().any(|s| *s < 0.0) || shares.iter().sum::<f64>() > 1.0 {
            continue;
        }
        let p: F3 = std::array::from_fn(|k| {
            base[k]
                + edges
                    .iter()
                    .zip(&shares)
                    .map(|(e, s)| e[k] * s)
                    .sum::<f64>()
        });
        let far = fdot(&p, &p);
        if far < best.0 {
            best = (far, p, used);
        }
    }
    (best.1, best.2)
}

/// Solves a small linear system given as rows with their right sides.
pub(super) fn solve(rows: &mut [Vec<f64>]) -> Option<Vec<f64>> {
    let n = rows.len();
    let scale = (0..n).fold(0.0_f64, |m, i| m.max(rows[i][i].abs()));
    for c in 0..n {
        let p = (c..n).max_by(|&x, &y| rows[x][c].abs().total_cmp(&rows[y][c].abs()))?;
        rows.swap(c, p);
        if rows[c][c].abs() <= scale * 1e-14 {
            return None;
        }
        for r in 0..n {
            if r != c {
                let f = rows[r][c] / rows[c][c];
                for k in c..=n {
                    rows[r][k] -= f * rows[c][k];
                }
            }
        }
    }
    Some((0..n).map(|i| rows[i][n] / rows[i][i]).collect())
}

/// The range of some places along a direction.
fn along(places: &[P3], way: &P3) -> [f64; 2] {
    places
        .iter()
        .map(|p| dot(p, way))
        .fold([f64::INFINITY, f64::NEG_INFINITY], |r, x| {
            [r[0].min(x.lo()), r[1].max(x.hi())]
        })
}

/// A number no greater than the distance between two hulls: their gap across a
/// plane. The plane comes from the nearest points of the two hulls, found in
/// plain numbers (E. Gilbert, D. Johnson and S. Keerthi, "A fast procedure for
/// computing the distance between complex objects", IEEE Journal of Robotics
/// and Automation 4, 1988). A poor plane only gives a smaller number.
pub(super) fn hulls_apart(a: &Cell, b: &Cell) -> f64 {
    let (p, q) = (a.mid(), b.mid());
    let mut way = fminus(&a.centre(), &b.centre());
    let mut simplex: Vec<F3> = Vec::with_capacity(4);
    let mut best = (0.0_f64, None);
    work((p.len() + q.len()) / 2 + 4);
    for _ in 0..24 {
        let square = fdot(&way, &way);
        if square <= 1e-300 {
            return 0.0;
        }
        let near = |side: &[F3], sign: f64| {
            side.iter()
                .copied()
                .min_by(|x, y| (sign * fdot(x, &way)).total_cmp(&(sign * fdot(y, &way))))
                .expect("a hull has a point")
        };
        let reached = fminus(&near(p, 1.0), &near(q, -1.0));
        let gap = fdot(&reached, &way) / square.sqrt();
        if gap > best.0 {
            best = (gap, Some(way));
        }
        if square - fdot(&reached, &way) <= 1e-14 * square || simplex.contains(&reached) {
            break;
        }
        simplex.push(reached);
        let (nearest, used) = nearest_of(&simplex);
        if used.is_empty() || used.len() == 4 {
            break;
        }
        simplex = used.into_iter().map(|i| simplex[i]).collect();
        way = nearest;
    }
    let Some(way) = best.1 else {
        return 0.0;
    };
    let way = way.map(point);
    let (x, y) = (along(a.hull(), &way), along(b.hull(), &way));
    let gap = (point(x[0]) - point(y[1])).lo();
    if gap > 0.0 {
        (point(gap) / length(&way)).lo().max(0.0)
    } else {
        0.0
    }
}

/// The controls of the Bezier spans of a spline row. A span's control is the
/// blossom of its two knots.
pub(super) fn spans(degree: usize, knots: &[Rational], row: &[Weighted]) -> Vec<Vec<Weighted>> {
    let n = row.len();
    if n == degree + 1 && knots[1..=degree].iter().all(|k| *k == knots[degree]) {
        let last = knots.len() - 2;
        if knots[n..=last].iter().all(|k| *k == knots[n]) {
            return vec![row.to_vec()];
        }
    }
    let knot: Vec<Interval> = knots.iter().map(Interval::from_rational).collect();
    let mut out = Vec::new();
    for k in degree..n {
        if knots[k] == knots[k + 1] {
            continue;
        }
        let mut span = Vec::with_capacity(degree + 1);
        for high in 0..=degree {
            let mut d: Vec<Weighted> = row[k - degree..=k].to_vec();
            for r in 1..=degree {
                let t = knot[if r <= degree - high { k } else { k + 1 }];
                for i in (r..=degree).rev() {
                    let at = k - degree + i;
                    let share = (t - knot[at]) / (knot[at + degree + 1 - r] - knot[at]);
                    d[i] = blend(&d[i - 1], &d[i], share);
                }
            }
            span.push(d[degree]);
        }
        out.push(span);
    }
    out
}
