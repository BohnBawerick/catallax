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

/// The part of a product of two lengths that rounding may take.
const ROUNDING: f64 = 1e-13;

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
    /// The control differences along u and along v, over their knot widths.
    /// `None` for a source this proof does not cover: one whose weights
    /// differ or whose controls are not rational.
    fn steps(source: &BSplineSurface, dec: &mut Decider) -> Result<Option<[Vec<V>; 2]>, Refusal> {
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
        Ok(Some(steps))
    }

    /// The proofs of a source's spans, or `None` for a source this proof does
    /// not cover.
    pub(crate) fn new(source: &BSplineSurface, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        let Some(steps) = Self::steps(source, dec)? else {
            return Ok(None);
        };
        let (count, degrees) = (source.control_count(), source.degrees());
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

/// Proves a whole polynomial patch with one test, where it holds.
pub(crate) fn whole(
    source: &BSplineSurface,
    dec: &mut Decider,
) -> Result<Option<([Vector3; 2], Embedding)>, Refusal> {
    let Some(steps) = Directions::steps(source, dec)? else {
        return Ok(None);
    };
    dec.charge_work((steps[0].len() + steps[1].len()) as u64)?;
    let widths = source.domain().map(|[lo, hi]| hi - lo);
    Ok(Side::of(&steps[0], &steps[1]).and_then(|side| side.certificate(&widths)))
}

/// Whether `projection` fails at some point of the patch, so that no cover of
/// smaller cells can prove it. The least cell there is still has that point,
/// and a search that halves cells would end only at its allowance. `coupled`
/// is for a proof that may weigh the two axes against each other.
/// `false` claims nothing.
pub(crate) fn fails_at_a_point(
    source: &BSplineSurface,
    projection: &[Vector3; 2],
    coupled: bool,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    const MOST: usize = 256;
    let (degrees, count) = (source.degrees(), source.control_count());
    let knots = source.knots().map(|knots| {
        knots
            .iter()
            .map(Rational::to_f64_nearest)
            .collect::<Vec<_>>()
    });
    let near = |value: &Real| {
        let value = value.approx();
        (value.lo() + value.hi()) / 2.0
    };
    // From the first control, so that a far place takes no digits.
    let place = |p: &Point3| [near(&p.x), near(&p.y), near(&p.z)];
    let origin = place(&source.controls()[0]);
    let controls: Vec<(V, f64)> = source
        .controls()
        .iter()
        .zip(source.weights())
        .map(|(p, w)| (sub(place(p), origin), near(w)))
        .collect();
    let spans: Vec<[usize; 2]> = source.span_indices().collect();
    let axes = projection
        .each_ref()
        .map(|axis| [near(&axis.x), near(&axis.y), near(&axis.z)]);
    let wide = source.domain().map(|[lo, hi]| (hi - lo).to_f64_nearest());
    for span in spans.iter().step_by(spans.len().div_ceil(MOST)) {
        dec.charge_work(9)?;
        let weights: [Vec<[Vec<f64>; 2]>; 2] = std::array::from_fn(|axis| {
            let [lo, hi] = [0, 1].map(|i| knots[axis][span[axis] + i]);
            [0.0, 0.5, 1.0]
                .map(|t| basis(&knots[axis], span[axis], degrees[axis], lo + t * (hi - lo)))
                .into()
        });
        for u in &weights[0] {
            for v in &weights[1] {
                // The point and its two derivatives, each with its weight.
                let mut sums = [([0.0; 3], 0.0); 3];
                for i in 0..=degrees[0] {
                    for j in 0..=degrees[1] {
                        let at = (span[0] - degrees[0] + i) * count[1] + span[1] - degrees[1] + j;
                        let (p, w) = controls[at];
                        let shares = [u[0][i] * v[0][j], u[1][i] * v[0][j], u[0][i] * v[1][j]];
                        for (sum, share) in sums.iter_mut().zip(shares) {
                            sum.1 += share * w;
                            for x in 0..3 {
                                sum.0[x] += share * w * p[x];
                            }
                        }
                    }
                }
                let [(point, weight), first, second] = sums;
                let slope = |(step, by): (V, f64)| -> V {
                    std::array::from_fn(|x| step[x] - point[x] * by / weight)
                };
                let a = slope(first).map(|x| x * wide[0]);
                let b = slope(second).map(|x| x * wide[1]);
                let [aa, ab] = [dot_of(axes[0], a), dot_of(axes[0], b)];
                let [ba, bb] = [dot_of(axes[1], a), dot_of(axes[1], b)];
                let size = aa.abs().max(ab.abs()).max(ba.abs()).max(bb.abs());
                // Rounding must not refuse what a proof may still show.
                let room = -1e-6 * size;
                let fails = aa < room
                    || bb < room
                    || if coupled {
                        aa * bb - ab * ba < room * size
                    } else {
                        aa.min(bb) - (ab + ba).abs() / 2.0 < room
                    };
                if fails {
                    return Ok(true);
                }
            }
        }
    }
    Ok(false)
}

/// What came of a search for a cover of one projection.
pub(crate) enum Covered {
    /// Cells that fill the domain, each with the least of the projected
    /// Jacobian's symmetric part on it.
    By(Vec<(Domain, Rational)>),
    /// The projection could not be proved.
    Not,
    /// The source is no polynomial spline with rational controls.
    Unread,
}

/// Proves `projection` over a polynomial patch cell by cell, from the control
/// differences that each cell has.
pub(crate) fn covered(
    source: &BSplineSurface,
    projection: &[Vector3; 2],
    dec: &mut Decider,
) -> Result<Covered, Refusal> {
    const CELLS: usize = 4096;
    const DEPTH: u32 = 24;
    let Some(steps) = Directions::steps(source, dec)? else {
        return Ok(Covered::Unread);
    };
    let near = |value: &Real| value.as_rational().map(|value| value.to_f64_nearest());
    let axis = |axis: &Vector3| Some([near(&axis.x)?, near(&axis.y)?, near(&axis.z)?]);
    let [Some(p), Some(q)] = [axis(&projection[0]), axis(&projection[1])] else {
        return Ok(Covered::Unread);
    };
    let (degrees, columns) = (source.degrees(), source.control_count()[1]);
    let knots = source.knots().map(|knots| {
        knots
            .iter()
            .map(Rational::to_f64_nearest)
            .collect::<Vec<_>>()
    });
    let wide = source.domain().map(|[lo, hi]| (hi - lo).to_f64_nearest());
    let mut cells = Vec::new();
    let mut open: Vec<([usize; 2], Domain, u32)> = source
        .span_indices()
        .map(|span| {
            let domain = std::array::from_fn(|axis| {
                [0, 1].map(|i| source.knots()[axis][span[axis] + i].clone())
            });
            (span, domain, 0)
        })
        .collect();
    while let Some((span, domain, depth)) = open.pop() {
        if cells.len() + open.len() >= CELLS {
            return Ok(Covered::Not);
        }
        let ends = domain
            .each_ref()
            .map(|ends| ends.each_ref().map(Rational::to_f64_nearest));
        // The derivative along an axis is a spline one degree lower there, on
        // the same knots without the first and the last.
        let nets: [Vec<V>; 2] = std::array::from_fn(|along| {
            let of: [usize; 2] = std::array::from_fn(|k| degrees[k] - usize::from(k == along));
            let row = columns - usize::from(along == 1);
            let mut net: Vec<V> = (0..=of[0])
                .flat_map(|i| (0..=of[1]).map(move |j| (i, j)))
                .map(|(i, j)| {
                    let at = [span[0] - degrees[0] + i, span[1] - degrees[1] + j];
                    steps[along][at[0] * row + at[1]]
                })
                .collect();
            if depth > 0 {
                for k in 0..2 {
                    let from = span[k] - degrees[k] + usize::from(k == along);
                    let local = &knots[k][from..from + 2 * of[k] + 2];
                    restrict(&mut net, [of[0] + 1, of[1] + 1], k, local, ends[k]);
                }
            }
            net
        });
        dec.charge_work((nets[0].len() + nets[1].len()) as u64)?;
        let own = |net: &[V], axis: V, wide: f64| {
            net.iter()
                .map(|v| (dot_of(axis, *v) - ROUNDING * length(axis) * length(*v)) * wide)
                .fold(f64::INFINITY, f64::min)
        };
        let other = |net: &[V], axis: V, wide: f64| {
            net.iter()
                .map(|v| (dot_of(axis, *v).abs() + ROUNDING * length(axis) * length(*v)) * wide)
                .fold(0.0, f64::max)
        };
        let least = own(&nets[0], p, wide[0]).min(own(&nets[1], q, wide[1]));
        let aside = (other(&nets[1], p, wide[1]) + other(&nets[0], q, wide[0])) / 2.0;
        let lower = (least - aside) * (1.0 - 1e-9);
        if lower > 0.0
            && let Some(lower) = Rational::from_f64_exact(lower)
        {
            cells.push((domain, lower));
            continue;
        }
        if depth == DEPTH {
            return Ok(Covered::Not);
        }
        let axis = restless([&nets[0], &nets[1]], [degrees[0] + 1, degrees[1] + 1]);
        let middle = (&domain[axis][0] + &domain[axis][1]).mul_pow2(-1);
        for half in 0..2 {
            let mut domain = domain.clone();
            domain[axis][1 - half] = middle.clone();
            open.push((span, domain, depth + 1));
        }
    }
    Ok(Covered::By(cells))
}

/// Turns the control vectors of one knot span into the Bezier control vectors
/// of a part of it, across `axis` of a net of `rows` by `columns`.
fn restrict(
    net: &mut [V],
    [rows, columns]: [usize; 2],
    axis: usize,
    knots: &[f64],
    [lo, hi]: [f64; 2],
) {
    let (lines, count) = if axis == 0 {
        (columns, rows)
    } else {
        (rows, columns)
    };
    let degree = count - 1;
    for line in 0..lines {
        let at = |i: usize| {
            if axis == 0 {
                i * columns + line
            } else {
                line * columns + i
            }
        };
        let row: Vec<V> = (0..count).map(|i| net[at(i)]).collect();
        for high in 0..count {
            // The polar form at the low end and, `high` times, at the high one.
            let mut values = row.clone();
            for r in 1..=degree {
                let t = if r > degree - high { hi } else { lo };
                for j in (r..=degree).rev() {
                    let (from, to) = (knots[j], knots[j + degree + 1 - r]);
                    let up = (t - from) / (to - from);
                    let (a, b) = (values[j - 1], values[j]);
                    values[j] = std::array::from_fn(|x| a[x] + up * (b[x] - a[x]));
                }
            }
            net[at(high)] = values[degree];
        }
    }
}

/// The functions of a knot span at `t`, and their derivatives.
fn basis(knots: &[f64], span: usize, degree: usize, t: f64) -> [Vec<f64>; 2] {
    let first = span - degree;
    let mut value = vec![0.0; degree + 1];
    value[degree] = 1.0;
    let mut slope = vec![0.0; degree + 1];
    for order in 1..=degree {
        let old = value.clone();
        let share = |i: usize| {
            let width = knots[first + i + order] - knots[first + i];
            if width > 0.0 { old[i] / width } else { 0.0 }
        };
        for i in degree - order..=degree {
            let before = if i == degree - order { 0.0 } else { share(i) };
            let after = if i == degree { 0.0 } else { share(i + 1) };
            value[i] = before * (t - knots[first + i]);
            if i < degree {
                value[i] += after * (knots[first + i + order + 1] - t);
            }
            slope[i] = order as f64 * (before - after);
        }
    }
    [value, slope]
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

    /// An arc of two spans that turns by more than one test allows and by less
    /// than a projection does.
    fn bowl(turn: i64) -> BSplineSurface {
        let controls = (0..5)
            .flat_map(|i| {
                (0..5).map(move |j| {
                    let [x, y] = [i - 2, j - 2];
                    let lift = turn * (x * x + y * y) + if x.abs() == 2 { turn } else { 0 };
                    Point3::new(
                        Real::from_i64(100 * x),
                        Real::from_i64(100 * y + 30 * x * y),
                        Real::from_i64(lift),
                    )
                })
            })
            .collect();
        BSplineSurface::new(
            [3, 3],
            std::array::from_fn(|_| [0, 0, 0, 0, 1, 2, 2, 2, 2].map(Rational::from_i64).to_vec()),
            [5, 5],
            controls,
            vec![Real::one(); 25],
            &mut Decider::default(),
        )
        .unwrap()
    }

    #[test]
    fn a_patch_of_several_spans_is_proved_or_refused_at_once() {
        for turn in [0, 20, 60, 200] {
            let source = bowl(turn);
            let (patch, work) = with_operation_budget(20_000_000, || {
                RationalPatch::new(source.clone(), &mut Decider::default())
            });
            assert!(work.used < 100_000, "{turn}: {work:?}");
            let Ok(patch) = patch else { continue };
            // Every cell's control differences keep the stated margin.
            let [p, q] = patch.embedding_projection().clone();
            if !matches!(patch.data.embedding, Embedding::Monotone(_)) {
                continue;
            }
            let wide = source.domain().map(|[lo, hi]| hi - lo);
            let mut filled = Rational::zero();
            for (cell, lower) in patch.embedding_cover() {
                filled = filled + (&cell[0][1] - &cell[0][0]) * (&cell[1][1] - &cell[1][0]);
                let span = source
                    .span_indices()
                    .find(|span| {
                        (0..2).all(|k| {
                            source.knots()[k][span[k]] <= cell[k][0]
                                && cell[k][1] <= source.knots()[k][span[k] + 1]
                        })
                    })
                    .unwrap();
                let part = source
                    .bezier_patch(
                        span,
                        cell.each_ref().map(|x| x.each_ref()),
                        &Decider::default(),
                    )
                    .unwrap();
                let slope = |i: usize, j: usize, along: usize, axis: &Vector3| {
                    let step = part.controls()[j].minus(&part.controls()[i]);
                    let scale = &(&Rational::from_i64(3) * &wide[along])
                        / &(&cell[along][1] - &cell[along][0]);
                    &axis.dot(&step).as_rational().unwrap() * &scale
                };
                for i in 0..12 {
                    for j in (0..16).filter(|j| j % 4 != 3) {
                        let own = slope(i, i + 4, 0, &p).min(slope(j, j + 1, 1, &q));
                        let aside = &slope(j, j + 1, 1, &p) + &slope(i, i + 4, 0, &q);
                        assert!(&(own - aside.abs().mul_pow2(-1)) >= lower, "{turn}");
                    }
                }
            }
            assert_eq!(filled, &wide[0] * &wide[1]);
        }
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
