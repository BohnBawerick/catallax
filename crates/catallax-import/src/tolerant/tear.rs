//! Splines that a file cuts in two along a knot, made whole.
//!
//! A knot written more often than the degree ends a spline there and begins it again,
//! each side with controls of its own. No spline of the model does so. Two sides that all
//! but meet are joined half way between them. Two that do not each stay as they are, and
//! the straight way from one to the other becomes a part of the spline.

use catallax_numbers::{Decider, Rational};
use catallax_shapes::binary64::vector;
use catallax_shapes::spline_tools::{RationalSplineCurve, RationalSplineSurface};

use super::Error;
use crate::Vec3;

/// How far apart the two sides of a tear may be, in millimetres, to be joined half way
/// between them: as far as an edge may be off without anyone allowing more.
pub(super) const HAIRLINE_MM: f64 = 1e-2;

/// The controls of a spline by their rows across one parameter, each with its weight.
/// Those of a curve are one to a row.
struct Rows {
    degree: usize,
    knots: Vec<Rational>,
    rows: Vec<Vec<(Vec3, Rational)>>,
}

/// A curve without tears, and how far a point of it may be from the one given, in
/// millimetres.
pub(super) fn whole_curve(
    spline: RationalSplineCurve,
    dec: &mut Decider,
) -> Result<(RationalSplineCurve, f64), Error> {
    if !torn(spline.degree(), spline.knots()) {
        return Ok((spline, 0.0));
    }
    let controls = spline.controls().iter().cloned();
    let mut rows = Rows {
        degree: spline.degree(),
        knots: spline.knots().to_vec(),
        rows: (controls.zip(spline.weights().iter().cloned()))
            .map(|control| vec![control])
            .collect(),
    };
    let off = rows.mend(dec)?;
    let (controls, weights) = rows.rows.into_iter().flatten().unzip();
    let whole = RationalSplineCurve::new(rows.degree, rows.knots, controls, weights, dec)?;
    Ok((whole, off))
}

/// A surface without tears, and how far a point of it may be from the one given, in
/// millimetres.
pub(super) fn whole_surface(
    mut spline: RationalSplineSurface,
    dec: &mut Decider,
) -> Result<(RationalSplineSurface, f64), Error> {
    let mut off = 0.0;
    for axis in 0..2 {
        let degree = spline.degrees()[axis];
        if !torn(degree, spline.knots()[axis]) {
            continue;
        }
        let mut count = spline.control_count();
        // Where a control is, by its row across the axis and its place in that.
        let place = |row: usize, along: usize| {
            let [u, v] = if axis == 0 {
                [row, along]
            } else {
                [along, row]
            };
            u * count[1] + v
        };
        let control = |at: usize| (spline.controls()[at].clone(), spline.weights()[at].clone());
        let mut rows = Rows {
            degree,
            knots: spline.knots()[axis].to_vec(),
            rows: (0..count[axis])
                .map(|row| {
                    (0..count[1 - axis])
                        .map(|along| control(place(row, along)))
                        .collect()
                })
                .collect(),
        };
        off += rows.mend(dec)?;
        count[axis] = rows.rows.len();
        let (controls, weights) = (0..count[0] * count[1])
            .map(|at| {
                let uv = [at / count[1], at % count[1]];
                rows.rows[uv[axis]][uv[1 - axis]].clone()
            })
            .unzip();
        let mut knots = spline.knots().map(<[Rational]>::to_vec);
        knots[axis] = rows.knots;
        spline =
            RationalSplineSurface::new(spline.degrees(), knots, count, controls, weights, dec)?;
    }
    Ok((spline, off))
}

/// Whether a knot between the ends is there more often than the degree.
fn torn(degree: usize, knots: &[Rational]) -> bool {
    let inner = &knots[degree + 1..knots.len() - degree - 1];
    inner.windows(degree + 1).any(|run| run[0] == run[degree])
}

impl Rows {
    /// Makes the spline whole at every knot, and gives how far that takes it from the one
    /// written.
    fn mend(&mut self, dec: &mut Decider) -> Result<f64, Error> {
        let degree = self.degree;
        let (mut joined, mut widest) = (0.0, 0.0f64);
        // From the last, so that the places of the others stay.
        let mut end = self.rows.len();
        while end > degree + 1 {
            let run = self.knots[..end].iter().rev();
            let same = run.take_while(|knot| **knot == self.knots[end - 1]).count();
            let first = end - same;
            if first > degree && same > degree {
                dec.charge_work((self.rows.len() * self.rows[0].len()) as u64)?;
                // The rows between these two are on neither side.
                let sides = [first - 1, end - 1 - degree];
                let (apart, off) = self.apart(sides);
                if apart > HAIRLINE_MM {
                    self.bridge(sides, apart);
                    widest = widest.max(off);
                } else {
                    self.join(sides);
                    joined += off / 2.0;
                }
            }
            end = first;
        }
        Ok(joined + widest)
    }

    /// How far apart the controls of two rows are, and how far apart the spline can be
    /// between them, their weights counted.
    fn apart(&self, [one, other]: [usize; 2]) -> (f64, f64) {
        let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        let mut lightest = f64::INFINITY;
        for (p, weight) in self.rows.iter().flatten() {
            let p = near(p);
            low = std::array::from_fn(|i| low[i].min(p[i]));
            high = std::array::from_fn(|i| high[i].max(p[i]));
            lightest = lightest.min(weight.to_f64_nearest());
        }
        let extent = vector::length(vector::sub(high, low));
        let (mut apart, mut heavier) = (0.0f64, 0.0f64);
        for (a, b) in self.rows[one].iter().zip(&self.rows[other]) {
            apart = apart.max(vector::length(vector::sub(near(&a.0), near(&b.0))));
            heavier = heavier.max((&a.1 - &b.1).to_f64_nearest().abs());
        }
        (apart, apart + heavier * extent / lightest)
    }

    /// Makes two rows and all between them the one row half way.
    fn join(&mut self, [one, other]: [usize; 2]) {
        let half = Rational::one().mul_pow2(-1);
        let middle = (self.rows[one].iter().zip(&self.rows[other]))
            .map(|(a, b)| {
                let point = std::array::from_fn(|i| &(&a.0[i] + &b.0[i]) * &half);
                (point, &(&a.1 + &b.1) * &half)
            })
            .collect();
        self.rows.splice(one..=other, [middle]);
        self.knots.drain(one + 1..=other);
    }

    /// Puts the straight way from one row to another between them. It gets as much of the
    /// parameter as its length is of the whole, and what comes after moves on by that.
    fn bridge(&mut self, [one, other]: [usize; 2], apart: f64) {
        let degree = self.degree;
        let whole = &self.knots[self.rows.len()] - &self.knots[degree];
        let length = |at: usize| -> f64 {
            (self.rows.windows(2))
                .map(|pair| [&pair[0], &pair[1]].map(|row| near(&row[at].0)))
                .map(|[a, b]| vector::length(vector::sub(b, a)))
                .sum()
        };
        let longest = (0..self.rows[0].len()).map(length).fold(apart, f64::max);
        let share = Rational::from_f64_exact(apart / longest).expect("a finite share");
        let width = &whole * &share;

        let between: Vec<_> = (1..degree)
            .map(|step| {
                let part = &Rational::from_i64(step as i64) / &Rational::from_i64(degree as i64);
                let rest = &Rational::one() - &part;
                (self.rows[one].iter().zip(&self.rows[other]))
                    .map(|((p, a), (q, b))| {
                        let (a, b) = (&rest * a, &part * b);
                        let weight = &a + &b;
                        let sum = |i: usize| &(&a * &p[i]) + &(&b * &q[i]);
                        (std::array::from_fn(|i| &sum(i) / &weight), weight)
                    })
                    .collect()
            })
            .collect();
        self.rows.splice(one + 1..other, between);

        // The knot is there as often as the degree at either end of the way.
        let [first, end] = [one + 1, other + 1 + degree];
        let knot = self.knots[first].clone();
        for later in &mut self.knots[end..] {
            *later = &*later + &width;
        }
        let far = &knot + &width;
        let ends = (std::iter::repeat_n(knot, degree)).chain(std::iter::repeat_n(far, degree));
        self.knots.splice(first..end, ends);
    }
}

fn near(p: &Vec3) -> [f64; 3] {
    p.each_ref().map(Rational::to_f64_nearest)
}
