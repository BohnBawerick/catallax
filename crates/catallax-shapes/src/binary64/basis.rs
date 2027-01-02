//! The basis functions of a spline.

use std::ops::{Deref, DerefMut};

/// Basis functions of a span that need no storage of their own. Splines of a
/// higher degree are rare.
pub(super) const FEW: usize = 12;

/// One number for each basis function of a span.
#[derive(Clone, Debug)]
pub struct Row {
    count: usize,
    few: [f64; FEW],
    /// All of them, where there are more than a few.
    many: Vec<f64>,
}
impl Row {
    fn new(count: usize) -> Self {
        Self {
            count,
            few: [0.0; FEW],
            many: if count > FEW {
                vec![0.0; count]
            } else {
                Vec::new()
            },
        }
    }
}
impl Deref for Row {
    type Target = [f64];
    fn deref(&self) -> &[f64] {
        if self.count > FEW {
            &self.many
        } else {
            &self.few[..self.count]
        }
    }
}
impl DerefMut for Row {
    fn deref_mut(&mut self) -> &mut [f64] {
        if self.count > FEW {
            &mut self.many
        } else {
            &mut self.few[..self.count]
        }
    }
}

/// Which span a knot belongs to. The points agree. The slopes may not.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Knot {
    /// The one that ends there.
    Ends,
    /// The one that starts there.
    Starts,
}

/// One direction of a spline: its degree and its full knot vector.
#[derive(Clone, Copy, Debug)]
pub struct Axis<'a> {
    pub(super) degree: usize,
    pub(super) knots: &'a [f64],
    /// Each exact knot less its binary64 value, or nothing where all are zero.
    pub(super) low: &'a [f64],
    pub(super) count: usize,
}

impl<'a> Axis<'a> {
    /// The knots of `count` controls. `None` where they are no knot vector: a
    /// wrong number, one that falls or is no number, or no width at all.
    pub fn new(degree: usize, knots: &'a [f64], count: usize) -> Option<Self> {
        (count > degree
            && knots.len() == count + degree + 1
            && knots.iter().all(|knot| knot.is_finite())
            && knots.windows(2).all(|pair| pair[0] <= pair[1])
            && knots[degree] < knots[count])
            .then_some(Self {
                degree,
                knots,
                low: &[],
                count,
            })
    }
    /// Knots that [`Self::new`] has taken once, with what each one's rounding left
    /// out, or nothing.
    pub fn taken(degree: usize, knots: &'a [f64], low: &'a [f64], count: usize) -> Self {
        debug_assert!(Self::new(degree, knots, count).is_some());
        debug_assert!(low.is_empty() || low.len() == knots.len());
        Self {
            degree,
            knots,
            low,
            count,
        }
    }
    /// The same with what each knot's rounding left out, so that a narrow span
    /// far from zero keeps its width.
    pub fn with_low(self, low: &'a [f64]) -> Self {
        debug_assert!(low.is_empty() || low.len() == self.knots.len());
        Self { low, ..self }
    }
    /// The degree.
    pub fn degree(&self) -> usize {
        self.degree
    }
    /// The full knot vector.
    pub fn knots(&self) -> &'a [f64] {
        self.knots
    }
    /// The knots repeated as often as the degree or more. The spline holds no more
    /// than its point there, so it can turn a corner. It need not.
    pub fn corners(&self) -> Vec<f64> {
        self.knots
            .chunk_by(|a, b| a.total_cmp(b).is_eq())
            .filter(|same| same.len() >= self.degree)
            .map(|same| same[0])
            .collect()
    }
    /// How many controls there are.
    pub fn count(&self) -> usize {
        self.count
    }
    /// The parameters the spline has.
    pub fn domain(&self) -> [f64; 2] {
        [self.knots[self.degree], self.knots[self.count]]
    }
    fn low(&self, index: usize) -> f64 {
        self.low.get(index).copied().unwrap_or(0.0)
    }
    /// How far `t` is past a knot. The first step is exact for a knot within a
    /// factor of two of `t` (Sterbenz' lemma; Higham, "Accuracy and Stability
    /// of Numerical Algorithms", theorem 2.5).
    pub(super) fn past(&self, index: usize, t: f64) -> f64 {
        (t - self.knots[index]) - self.low(index)
    }
    pub(super) fn width(&self, from: usize, to: usize) -> f64 {
        self.past(from, self.knots[to]) + self.low(to)
    }
    /// The span with a width that holds `t`. Past an end it is the last one
    /// there, whose polynomial goes on.
    pub fn span(&self, t: f64, knot: Knot) -> usize {
        let inner = &self.knots[self.degree + 1..self.count];
        let mut span = self.degree
            + match knot {
                Knot::Ends => inner.partition_point(|k| *k < t),
                Knot::Starts => inner.partition_point(|k| *k <= t),
            };
        while span > self.degree && self.knots[span] >= self.knots[self.count] {
            span -= 1;
        }
        while self.knots[span] >= self.knots[span + 1] {
            span += 1;
        }
        span
    }
    /// The first knot of every span with a width.
    pub fn spans(&self) -> impl Iterator<Item = usize> + use<'a> {
        let knots = self.knots;
        (self.degree..self.count).filter(move |i| knots[*i] < knots[i + 1])
    }
    /// The mean of the knots inside a control's reach. A linear function has its own
    /// value for that control there (the Greville abscissa).
    pub(super) fn mean(&self, control: usize) -> f64 {
        let inner = &self.knots[control + 1..=control + self.degree];
        inner.iter().sum::<f64>() / self.degree as f64
    }
    /// The last derivative of a span that is not zero, one number all over it, from
    /// the controls the span is made of.
    pub(super) fn last(&self, span: usize, controls: &[f64]) -> f64 {
        let mut d = controls.to_vec();
        for round in 0..self.degree {
            let order = (self.degree - round) as f64;
            d = (0..d.len() - 1)
                .map(|i| {
                    let width = self.width(span + 1 + i + round - self.degree, span + 1 + i);
                    order * (d[i + 1] - d[i]) / width
                })
                .collect();
        }
        d[0]
    }
    /// The functions that are not zero on a span, and as many of their
    /// derivatives as there are more rows.
    ///
    /// Each degree follows from the one below ("The NURBS Book", equations 2.5
    /// and 2.7): the functions and their slopes from the same shares of the
    /// functions below, so each is divided once, and a derivative of a higher
    /// order from the derivatives below.
    pub fn rows<const O: usize>(&self, span: usize, t: f64) -> [Row; O] {
        let mut rows: [Row; O] = std::array::from_fn(|_| Row::new(self.degree + 1));
        self.fill(span, t, rows.each_mut().map(|row| &mut **row));
        rows
    }
    /// The same, written over rows of zeros, each as long as there are functions.
    pub(super) fn fill<const O: usize>(&self, span: usize, t: f64, mut own: [&mut [f64]; O]) {
        let degree = self.degree;
        own[0][0] = 1.0;
        for round in 1..=degree {
            let factor = round as f64;
            let width = |r: usize| self.width(span + 1 + r - round, span + r + 1);
            // A derivative is taken once for each degree that is still to come,
            // so only these orders reach a row that is asked for.
            let orders = O.saturating_sub(degree - round).min(round + 1);
            for order in (2..orders).rev() {
                let (lower, upper) = own.split_at_mut(order);
                let mut before = 0.0;
                for r in 0..round {
                    let share = lower[order - 1][r] / width(r);
                    upper[0][r] = factor * (before - share);
                    before = share;
                }
                upper[0][round] = factor * before;
            }
            let (values, slopes) = own.split_at_mut(1);
            let mut slopes = slopes.first_mut().filter(|_| orders > 1);
            let (mut saved, mut before) = (0.0, 0.0);
            for r in 0..round {
                let right = -self.past(span + r + 1, t);
                let left = self.past(span + 1 + r - round, t);
                let share = values[0][r] / width(r);
                values[0][r] = saved + right * share;
                saved = left * share;
                if let Some(slopes) = &mut slopes {
                    slopes[r] = factor * (before - share);
                }
                before = share;
            }
            values[0][round] = saved;
            if let Some(slopes) = slopes {
                slopes[round] = factor * before;
            }
        }
    }
    /// The Bezier controls of the part of a span between two parameters, from the
    /// controls the span is made of: the blossom at the part's ends (Ramshaw,
    /// "Blossoms are polar forms", 1989).
    pub fn restricted<const D: usize>(
        &self,
        span: usize,
        controls: &[[f64; D]],
        [from, to]: [f64; 2],
    ) -> Vec<[f64; D]> {
        let (degree, first) = (self.degree, span - self.degree);
        (0..=degree)
            .map(|late| {
                let mut points = controls.to_vec();
                for round in 1..=degree {
                    let t = if round <= late { to } else { from };
                    for j in (round..=degree).rev() {
                        let (low, high) = (first + j, first + j + degree + 1 - round);
                        let share = self.past(low, t) / self.width(low, high);
                        points[j] = std::array::from_fn(|x| {
                            (1.0 - share) * points[j - 1][x] + share * points[j][x]
                        });
                    }
                }
                points[degree]
            })
            .collect()
    }
}

/// How many roundings a sum over the basis functions of a degree can gather, in
/// units of the roundoff times the sum of the magnitudes.
///
/// Each level rounds a difference, a quotient and a sum of products. The sum
/// over the controls adds a product and an addition for each, and a control
/// and the division by the weight round once more. Sums of terms that are not
/// negative keep to that (Higham, lemma 3.1; Mainar and Pena, "Error analysis
/// of corner cutting algorithms", 1999).
pub fn roundings(degree: usize) -> f64 {
    (3 * degree + 2 * (degree + 1) + 3) as f64
}

/// The functions of a Bezier piece from zero to one with so many controls, and as
/// many of their derivatives as there are more rows.
pub(super) fn bernstein<const O: usize>(count: usize, s: f64) -> [Row; O] {
    const ENDS: [f64; 2 * FEW] = {
        let mut ends = [0.0; 2 * FEW];
        let mut i = FEW;
        while i < ends.len() {
            ends[i] = 1.0;
            i += 1;
        }
        ends
    };
    let many: Vec<f64>;
    let knots = if count > FEW {
        many = [vec![0.0; count], vec![1.0; count]].concat();
        &many[..]
    } else {
        &ENDS[FEW - count..FEW + count]
    };
    Axis::taken(count - 1, knots, &[], count).rows::<O>(count - 1, s)
}

/// A Bezier piece from zero to one: the sum over its controls and as many of its
/// derivatives as there are more rows.
pub fn bezier<const D: usize, const O: usize>(controls: &[[f64; D]], s: f64) -> [[f64; D]; O] {
    bernstein::<O>(controls.len(), s).map(|row| summed(controls, &row))
}

/// The point of a spline without weights whose controls have `D` numbers, held
/// to its ends. `None` where the knots are none for so many controls.
pub fn blend<const D: usize>(knots: &[f64], controls: &[[f64; D]], t: f64) -> Option<[f64; D]> {
    blends::<D, 1>(knots, controls, t).map(|[point]| point)
}

/// The same with as many of its derivatives as there are more rows.
pub fn blends<const D: usize, const O: usize>(
    knots: &[f64],
    controls: &[[f64; D]],
    t: f64,
) -> Option<[[f64; D]; O]> {
    let degree = knots.len().checked_sub(controls.len() + 1)?;
    let axis = Axis::new(degree, knots, controls.len())?;
    let [low, high] = axis.domain();
    let t = t.max(low).min(high);
    let span = axis.span(t, Knot::Starts);
    let own = &controls[span - degree..=span];
    Some(axis.rows::<O>(span, t).map(|row| summed(own, &row)))
}

fn summed<const D: usize>(controls: &[[f64; D]], shares: &[f64]) -> [f64; D] {
    let mut sum = [0.0; D];
    for (control, share) in controls.iter().zip(shares) {
        for x in 0..D {
            sum[x] += share * control[x];
        }
    }
    sum
}

/// A quotient and its derivatives, from those of what is divided and of the
/// weight ("The NURBS Book", algorithm A4.2). `O` is at most three.
pub fn quotients<const D: usize, const O: usize>(
    sums: [[f64; D]; O],
    weights: [f64; O],
) -> [[f64; D]; O] {
    const { assert!(O <= 3) };
    let mut out = [[0.0; D]; O];
    for k in 0..O {
        for x in 0..D {
            let taken = match k {
                0 => 0.0,
                1 => out[0][x] * weights[1],
                _ => 2.0 * out[1][x] * weights[1] + out[0][x] * weights[2],
            };
            out[k][x] = (sums[k][x] - taken) / weights[0];
        }
    }
    out
}
