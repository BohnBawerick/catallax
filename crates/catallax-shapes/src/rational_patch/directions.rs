//! A chart proof from the control differences of a polynomial spline.
//!
//! The derivatives of a polynomial spline are means of its control
//! differences. Where one direction has a positive product with the cross
//! product of every difference along u and every one along v, the projection
//! along it takes no two points of the part to one (`independent.rs`), and the
//! part is regular. That projection and the least of those products are the
//! certificate a chart keeps.
//!
//! One test can cover many knot spans, and usually covers a whole face. Where
//! it does not, the block of spans is halved, and then a span, in the
//! direction along which its derivatives turn the most. A rim that turns
//! sharply one way is so cut across the turn and not along it. Lengths do not
//! count, so a thin face takes no more charts than a thick one.
//!
//! Differences are formed exactly and rounded once. Every test keeps a margin
//! far above what that and the tests' own arithmetic can lose.

use super::*;
use crate::float_vector::{V, cross as cross_of, dot as dot_of, length, sub, unit};
use crate::independent::{Rounded, common_side};
use std::collections::BTreeMap;

/// The difference of two points, formed exactly, over `width`. `None` when a
/// coordinate is not rational.
fn difference(from: &Point3, to: &Point3, width: f64) -> Option<V> {
    let step = |a: &Real, b: &Real| {
        let step = &b.as_rational()? - &a.as_rational()?;
        Some(step.to_f64_nearest() / width)
    };
    Some([
        step(&from.x, &to.x)?,
        step(&from.y, &to.y)?,
        step(&from.z, &to.z)?,
    ])
}

/// A projection that takes no two points of a part to one, for derivatives by
/// the source's own parameters.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Side {
    /// Two axes of the plane of projection.
    axes: [V; 2],
    /// The least product of the axes' cross product with that of a derivative
    /// by u and one by v.
    least: f64,
    /// The greatest length of each derivative.
    most: [f64; 2],
}

impl Side {
    fn of(first: &[V], second: &[V]) -> Option<Self> {
        let rounded =
            |set: &[V]| -> Vec<Rounded> { set.iter().map(|v| (*v, 1e-15 * length(*v))).collect() };
        if first
            .iter()
            .chain(second)
            .any(|v| !(1e-140..1e140).contains(&length(*v)))
        {
            return None;
        }
        let normal = common_side(&rounded(first), &rounded(second))?;
        let middle = first.iter().filter_map(|v| unit(*v));
        let middle = middle.fold([0.0; 3], |sum, v| std::array::from_fn(|x| sum[x] + v[x]));
        let along = dot_of(middle, normal);
        let ahead = unit(sub(middle, normal.map(|x| x * along)))?;
        // Short numbers keep the equations through the projection short. A
        // narrow part may need the longer ones.
        [26, 48].into_iter().find_map(|bits| {
            let scale = 2f64.powi(bits);
            let short = |v: V| v.map(|x| (x * scale).round() / scale);
            let axes = [short(ahead), short(cross_of(normal, ahead))];
            let normal = cross_of(axes[0], axes[1]);
            let mut least = f64::INFINITY;
            for a in first {
                for b in second {
                    let size = length(*a) * length(*b);
                    let product = dot_of(normal, cross_of(*a, *b)) - 1e-14 * size;
                    if product <= 1e-12 * size {
                        return None;
                    }
                    least = least.min(product);
                }
            }
            let most = |set: &[V]| set.iter().map(|v| length(*v)).fold(0.0, f64::max);
            Some(Self {
                axes,
                least,
                most: [most(first), most(second)],
            })
        })
    }

    /// The projection and its certificate for a cell of these widths, whose
    /// parameters then run over the unit square.
    pub(super) fn certificate(&self, widths: &[Rational; 2]) -> Option<([Vector3; 2], Embedding)> {
        let widths = widths.each_ref().map(Rational::to_f64_nearest);
        let number = |x: f64| Rational::from_f64_exact(x);
        let axis = |k: usize| {
            let [x, y, z] = self.axes[k].map(number);
            Some(Vector3::new(x?.into(), y?.into(), z?.into()))
        };
        let least = number(self.least * widths[0] * widths[1] * (1.0 - 1e-9))?;
        let most = [0, 1].map(|k| number(self.most[k] * widths[k] * (1.0 + 1e-9)));
        let [Some(u), Some(v)] = most else {
            return None;
        };
        (least.sign() == Sign::Positive).then_some((
            [axis(0)?, axis(1)?],
            Embedding::Sided {
                least,
                most: [u, v],
            },
        ))
    }
}

/// The direction, of the two, in which the derivatives of one span turn the
/// most.
fn restless(sets: [&[V]; 2], count: [usize; 2]) -> usize {
    let mut change = [0.0f64; 2];
    for (set, columns) in sets.iter().zip([count[1], count[1] - 1]) {
        let rows = set.len() / columns;
        for (axis, change) in change.iter_mut().enumerate() {
            let (lines, steps) = if axis == 0 {
                (columns, rows)
            } else {
                (rows, columns)
            };
            let at = |line: usize, step: usize| {
                if axis == 0 {
                    set[step * columns + line]
                } else {
                    set[line * columns + step]
                }
            };
            let most = (0..lines)
                .map(|line| {
                    (1..steps)
                        .map(|step| {
                            let (a, b) = (at(line, step - 1), at(line, step));
                            let (Some(p), Some(q)) = (unit(a), unit(b)) else {
                                return 2.0;
                            };
                            length(sub(q, p))
                        })
                        .sum::<f64>()
                })
                .fold(0.0, f64::max);
            *change += most;
        }
    }
    usize::from(change[1] > change[0])
}

/// The control differences of a polynomial spline and what they prove.
pub(crate) struct Directions {
    /// Along u: rows of `count[1]`. Along v: rows of `count[1] - 1`.
    steps: [Vec<V>; 2],
    count: [usize; 2],
    degrees: [usize; 2],
    proved: BTreeMap<[usize; 2], Side>,
}

impl Directions {
    /// `None` for a source this proof does not cover: one whose weights
    /// differ or whose controls are not rational.
    pub(crate) fn new(source: &BSplineSurface, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        if !source.has_constant_weight() {
            return Ok(None);
        }
        let (count, degrees, knots) = (source.control_count(), source.degrees(), source.knots());
        let controls = source.controls();
        let mut steps = [Vec::new(), Vec::new()];
        for (axis, steps) in steps.iter_mut().enumerate() {
            let last = [
                count[0] - usize::from(axis == 0),
                count[1] - usize::from(axis == 1),
            ];
            let widths: Vec<f64> = (0..count[axis] - 1)
                .map(|i| &knots[axis][i + degrees[axis] + 1] - &knots[axis][i + 1])
                .map(|width| width.to_f64_nearest() / degrees[axis] as f64)
                .collect();
            dec.charge_work((last[0] * last[1]) as u64)?;
            for i in 0..last[0] {
                for j in 0..last[1] {
                    let from = i * count[1] + j;
                    let to = from + if axis == 0 { count[1] } else { 1 };
                    // Knots that all meet leave a step no span reads.
                    let width = match widths[[i, j][axis]] {
                        0.0 => 1.0,
                        width => width,
                    };
                    let Some(step) = difference(&controls[from], &controls[to], width) else {
                        return Ok(None);
                    };
                    steps.push(step);
                }
            }
        }
        let mut found = Self {
            steps,
            count,
            degrees,
            proved: BTreeMap::new(),
        };
        let mut spans = [Vec::new(), Vec::new()];
        for span in source.span_indices() {
            for (spans, index) in spans.iter_mut().zip(span) {
                if !spans.contains(&index) {
                    spans.push(index);
                }
            }
        }
        found.prove(&spans[0], &spans[1], dec)?;
        Ok(Some(found))
    }

    /// Proves a block of spans at once, or its halves.
    fn prove(&mut self, u: &[usize], v: &[usize], dec: &mut Decider) -> Result<(), Refusal> {
        let range = |axis: usize, spans: &[usize]| {
            spans[0] - self.degrees[axis]..spans[spans.len() - 1] + 1
        };
        let (rows, columns) = (range(0, u), range(1, v));
        let block = |axis: usize| -> Vec<V> {
            let across = self.count[1] - axis;
            let rows = rows.start..rows.end - (1 - axis);
            let columns = columns.start..columns.end - axis;
            rows.flat_map(|i| {
                self.steps[axis][i * across + columns.start..i * across + columns.end].iter()
            })
            .copied()
            .collect()
        };
        let [first, second] = [block(0), block(1)];
        dec.charge_work((first.len() + second.len()) as u64)?;
        if let Some(side) = Side::of(&first, &second) {
            for i in u {
                for j in v {
                    self.proved.insert([*i, *j], side);
                }
            }
            return Ok(());
        }
        if u.len() == 1 && v.len() == 1 {
            return Ok(());
        }
        if u.len() >= v.len() {
            let (low, high) = u.split_at(u.len() / 2);
            self.prove(low, v, dec)?;
            self.prove(high, v, dec)
        } else {
            let (low, high) = v.split_at(v.len() / 2);
            self.prove(u, low, dec)?;
            self.prove(u, high, dec)
        }
    }

    /// The proof of a whole span, where the source's own differences give it.
    pub(crate) fn span(&self, span: [usize; 2]) -> Option<&Side> {
        self.proved.get(&span)
    }
}

/// Proves one cell from its own Bezier control points, or names the direction
/// to cut it across.
pub(crate) fn cell(
    carrier: &BSplineSurface,
    dec: &mut Decider,
) -> Result<Result<Side, usize>, Refusal> {
    let [nu, nv] = carrier.control_count();
    let controls = carrier.controls();
    let widths = carrier.domain().map(|[lo, hi]| (hi - lo).to_f64_nearest());
    dec.charge_work((2 * nu * nv) as u64)?;
    let mut steps = [Vec::new(), Vec::new()];
    for (axis, steps) in steps.iter_mut().enumerate() {
        let width = widths[axis] / carrier.degrees()[axis] as f64;
        for i in 0..nu - usize::from(axis == 0) {
            for j in 0..nv - usize::from(axis == 1) {
                let from = i * nv + j;
                let to = from + if axis == 0 { nv } else { 1 };
                steps.push(
                    difference(&controls[from], &controls[to], width)
                        .ok_or_else(|| unproven("a chart proof needs rational controls"))?,
                );
            }
        }
    }
    let [first, second] = &steps;
    Ok(Side::of(first, second).ok_or_else(|| restless([first, second], [nu, nv])))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::RationalAtlas;
    use catallax_numbers::with_operation_budget;

    /// A strip of 100 along u whose section is a cubic in the x, z plane.
    fn strip(section: [[i64; 2]; 4], twist: i64) -> BSplineSurface {
        let controls = (0..4)
            .flat_map(|i| {
                section.map(|[x, z]| {
                    Point3::new(
                        Rational::from_ratio(x, 1000).unwrap().into(),
                        Rational::from_ratio(100 * i, 3).unwrap().into(),
                        Rational::from_ratio(z + twist * i * i * x / 100, 1000)
                            .unwrap()
                            .into(),
                    )
                })
            })
            .collect();
        BSplineSurface::new(
            [3, 3],
            std::array::from_fn(|_| [0, 0, 0, 0, 1, 1, 1, 1].map(Rational::from_i64).to_vec()),
            [4, 4],
            controls,
            vec![Real::one(); 16],
            &mut Decider::default(),
        )
        .unwrap()
    }

    fn charts(source: BSplineSurface) -> Result<Vec<Domain>, Refusal> {
        let (atlases, work) = with_operation_budget(20_000_000, || {
            RationalAtlas::partition_with_polynomial_bounds(
                source,
                [false; 2],
                &mut Decider::default(),
            )
        });
        assert!(!work.exhausted, "{work:?}");
        let [atlas] = <[_; 1]>::try_from(atlases?).unwrap();
        assert!(atlas.covers_source());
        for chart in atlas.charts() {
            // The kept certificate, asked again of the chart's own controls
            // by exact numbers.
            let patch = chart.patch();
            let [p, q] = patch.embedding_projection();
            let normal = p.cross(q);
            let controls = patch.carrier().controls();
            let step = |a: usize, b: usize| controls[b].minus(&controls[a]);
            let nine = Rational::from_i64(9);
            for i in 0..12 {
                for j in (0..16).filter(|j| j % 4 != 3) {
                    let area = step(i, i + 4).cross(&step(j, j + 1));
                    let product = &normal.dot(&area).as_rational().unwrap() * &nine;
                    assert!(&product >= patch.embedding_lower_bound());
                }
            }
        }
        Ok(atlas
            .charts()
            .iter()
            .map(|chart| chart.patch().domain().clone())
            .collect())
    }

    #[test]
    fn a_turn_is_cut_across_and_not_along() {
        // A rim that goes out, over a thousandth, and back.
        let rim = [[0, 0], [40_000, 0], [40_000, 1], [0, 1]];
        for twist in [0, 1] {
            let cut = charts(strip(rim, twist)).unwrap();
            assert!(cut.len() < 200, "{} charts", cut.len());
            if twist == 0 {
                assert!(
                    cut.iter()
                        .all(|[u, _]| *u == [Rational::zero(), Rational::one()])
                );
            }
        }
        // A plain arch needs no cut.
        let arch = [[0, 0], [10_000, 20_000], [30_000, 20_000], [40_000, 0]];
        assert_eq!(charts(strip(arch, 0)).unwrap().len(), 1);
    }

    #[test]
    fn a_cusp_is_never_proved() {
        // The section stops and turns back on itself at its middle.
        let cusp = [[0, 0], [30_000, 0], [30_000, 0], [0, 0]];
        assert_eq!(
            charts(strip(cusp, 0)).unwrap_err().code,
            "shapes.rational-atlas-unproven"
        );
        let point = [[0, 0], [30_000, 30_000], [0, 30_000], [30_000, 0]];
        assert_eq!(
            charts(strip(point, 0)).unwrap_err().code,
            "shapes.rational-atlas-unproven"
        );
    }
}
