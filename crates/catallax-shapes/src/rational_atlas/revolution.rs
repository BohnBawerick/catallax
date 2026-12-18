//! A surface of revolution with a strictly monotone height, recognised
//! exactly from an atlas's rational source.
//!
//! In a frame with axis `a` through `c` and directions `e1`, `e2 = a x e1`
//! normal to it, a point's displacement `d` from `c` has a turn, the angle
//! of `(d . e1, d . e2)`, and a height `d . a`. The source is shown to be a
//! surface of revolution whose height grows one way along the parameter that
//! does not turn when, on every knot span of its rational source:
//!
//! - the height has no derivative along the turning parameter, and the turn
//!   none along the other: both are exact polynomial identities;
//! - the turn's derivative along the turning parameter and the height's along
//!   the other each keep one strict sign over the span, the same on every
//!   span, by the tensor Bernstein coefficients of their numerators;
//! - the turn stays inside a half-plane, so the span turns by less than half
//!   a revolution, and the spans' turns along the first row add up to exactly
//!   one revolution.
//!
//! The map from a source point to its turn and height is then one to one: the
//! turn depends on the turning parameter alone and is a bijection of the
//! periodic parameter circle onto the full turn, and the height depends on
//! the other parameter alone and is strictly monotone in it.
//!
//! The frame comes from three points of the first row, which must lie on the
//! row's circle. Every check is exact against that frame, so a wrong frame
//! only fails to certify.

use catallax_numbers::{Decider, MPoly, Rational, Sign};

use crate::{BSplineSurface, Point3, RPoint3, RVector3, Vector3};

/// Most Bernstein cells one sign proof splits a span into.
const CELLS: usize = 256;

/// The axis about which an atlas's source is a surface of revolution with a
/// strictly monotone height. The turn and the height chart the whole source
/// one to one, and the chart's orientation, turn first, matches the source's
/// natural normal.
#[derive(Clone, Debug)]
pub struct RevolutionChart {
    /// A point of the axis.
    pub origin: Point3,
    /// The axis direction; heights grow along it.
    pub axis: Vector3,
    /// A direction normal to the axis, where the turn starts.
    pub reference: Vector3,
    /// A quarter turn on from `reference`: `axis x reference` or its
    /// opposite, whichever orients the chart like the source.
    pub across: Vector3,
}

type Box2 = [[Rational; 2]; 2];

fn binomial(n: usize, k: usize) -> Rational {
    let mut value = Rational::one();
    for i in 0..k {
        value = value * Rational::from_i64((n - i) as i64) / Rational::from_i64((i + 1) as i64);
    }
    value
}

/// The sign every point of the box gives `poly`, when the tensor Bernstein
/// coefficients of its restrictions to at most [`CELLS`] halvings of the box
/// all share one strict sign.
fn strict_sign(poly: &MPoly, area: &Box2) -> Option<Sign> {
    let mut pending = vec![area.clone()];
    let mut sign = None;
    let mut cells = 0;
    while let Some(cell) = pending.pop() {
        cells += 1;
        if cells > CELLS {
            return None;
        }
        let local = cell
            .iter()
            .enumerate()
            .fold(poly.clone(), |poly, (axis, [lo, hi])| {
                let along =
                    &MPoly::constant(2, lo.clone()) + &MPoly::var(2, axis).scale(&(hi - lo));
                poly.substitute(axis, &along)
            });
        let degrees = [0, 1].map(|axis| local.degree_in(axis).unwrap_or(0) as usize);
        let mut power = vec![vec![Rational::zero(); degrees[1] + 1]; degrees[0] + 1];
        for (monomial, coefficient) in local.terms() {
            let [i, j] = [0, 1].map(|axis| monomial.exponents()[axis] as usize);
            power[i][j] = coefficient;
        }
        let mut signs = Vec::new();
        for i in 0..=degrees[0] {
            for j in 0..=degrees[1] {
                let mut value = Rational::zero();
                for (k, row) in power.iter().enumerate().take(i + 1) {
                    let left = binomial(i, k) / binomial(degrees[0], k);
                    for (l, coefficient) in row.iter().enumerate().take(j + 1) {
                        if coefficient.is_zero() {
                            continue;
                        }
                        let right = binomial(j, l) / binomial(degrees[1], l);
                        value = value + &left * &right * coefficient.clone();
                    }
                }
                signs.push(((i, j), value.sign()));
            }
        }
        let corner = |&((i, j), _): &((usize, usize), Sign)| {
            (i == 0 || i == degrees[0]) && (j == 0 || j == degrees[1])
        };
        let corners: Vec<Sign> = signs.iter().filter(|s| corner(s)).map(|s| s.1).collect();
        let first = corners[0];
        // A corner coefficient is the value at that corner: a zero or a
        // change of sign there means no strict sign over the box.
        if first == Sign::Zero || corners.iter().any(|s| *s != first) {
            return None;
        }
        if sign.is_some_and(|known| known != first) {
            return None;
        }
        sign = Some(first);
        if signs.iter().all(|(_, s)| *s == first) {
            continue;
        }
        let widths = cell.each_ref().map(|[lo, hi]| hi - lo);
        let axis = usize::from(widths[1] > widths[0]);
        let middle = (&cell[axis][0] + &cell[axis][1]).mul_pow2(-1);
        let mut low = cell.clone();
        low[axis][1] = middle.clone();
        let mut high = cell;
        high[axis][0] = middle;
        pending.push(high);
        pending.push(low);
    }
    sign
}

/// The phase of a nonzero plane direction on the diamond `|x| + |y| = 1`,
/// in `[0, 4)`: monotone in the angle, a half turn is 2.
fn diamond(x: &Rational, y: &Rational) -> Rational {
    let sum = x.abs() + y.abs();
    let (x, y) = (x / &sum, y / &sum);
    if y.sign() != Sign::Negative {
        if x.sign() != Sign::Negative {
            y
        } else {
            Rational::from_i64(2) - y
        }
    } else if x.sign() == Sign::Negative {
        Rational::from_i64(2) - y
    } else {
        Rational::from_i64(4) + y
    }
}

fn point(polys: &[MPoly; 4], at: &[Rational; 2]) -> Option<RPoint3> {
    let w = polys[3].eval(at);
    if w.sign() != Sign::Positive {
        return None;
    }
    Some(RPoint3::new(
        &polys[0].eval(at) / &w,
        &polys[1].eval(at) / &w,
        &polys[2].eval(at) / &w,
    ))
}

/// The surface of revolution frame of a rational source that turns in
/// exactly one periodic parameter, or `None` when any check fails.
pub(super) fn chart(source: &BSplineSurface, periodic: [bool; 2]) -> Option<RevolutionChart> {
    let turn = match periodic {
        [true, false] => 0,
        [false, true] => 1,
        _ => return None,
    };
    let other = 1 - turn;
    let mut dec = Decider::default();
    let knots = source.knots();
    let mut spans = Vec::new();
    for span in source.span_indices() {
        let area: Box2 = std::array::from_fn(|axis| {
            [
                knots[axis][span[axis]].clone(),
                knots[axis][span[axis] + 1].clone(),
            ]
        });
        spans.push((area, source.rational_span_polynomials(span, &mut dec).ok()?));
    }
    let domain = source.domain().map(|[lo, hi]| [lo.clone(), hi.clone()]);
    let row = domain[other][0].clone();
    // Three points of the first row fix the circle it must be, and the axis.
    let on_row = |t: Rational| {
        let mut at = [Rational::zero(), Rational::zero()];
        at[turn] = t;
        at[other] = row.clone();
        spans
            .iter()
            .find(|(area, _)| {
                area[turn][0] <= at[turn] && at[turn] <= area[turn][1] && area[other][0] == row
            })
            .and_then(|(_, polys)| point(polys, &at))
    };
    let [lo, hi] = &domain[turn];
    let third = (hi - lo) / Rational::from_i64(3);
    let a = on_row(lo.clone())?;
    let b = on_row(lo + &third)?;
    let c = on_row(lo + &(&third * &Rational::from_i64(2)))?;
    let (ab, ac) = (b.minus(&a), c.minus(&a));
    let axis = ab.cross(&ac);
    let axis_sq = axis.norm_squared();
    if axis_sq.is_zero() {
        return None;
    }
    // The circumcentre of the three points.
    let shift = axis
        .cross(
            &ab.scaled(&ac.norm_squared())
                .minus(&ac.scaled(&ab.norm_squared())),
        )
        .scaled(&(Rational::one() / (Rational::from_i64(2) * axis_sq)));
    let centre = a.plus(&shift);
    let reference = a.minus(&centre);
    let across = axis.cross(&reference);
    let mut turning = None;
    let mut rising = None;
    for (area, [x, y, z, w]) in &spans {
        let shifted = [
            x - &w.scale(&centre.x),
            y - &w.scale(&centre.y),
            z - &w.scale(&centre.z),
        ];
        let along = |v: &RVector3| {
            &(&shifted[0].scale(&v.x) + &shifted[1].scale(&v.y)) + &shifted[2].scale(&v.z)
        };
        let (u, v, h) = (along(&reference), along(&across), along(&axis));
        // The height does not change along the turn, nor the turn along the height.
        if !(&(&h.partial(turn) * w) - &(&h * &w.partial(turn))).is_zero()
            || !(&(&u * &v.partial(other)) - &(&v * &u.partial(other))).is_zero()
        {
            return None;
        }
        let spin = &(&u * &v.partial(turn)) - &(&v * &u.partial(turn));
        let climb = &(&h.partial(other) * w) - &(&h * &w.partial(other));
        let spin = strict_sign(&spin, area)?;
        let climb = strict_sign(&climb, area)?;
        if turning.is_some_and(|known| known != spin) || rising.is_some_and(|known| known != climb)
        {
            return None;
        }
        turning = Some(spin);
        rising = Some(climb);
        // The span turns inside the half-plane of its middle direction.
        let mut middle = [Rational::zero(), Rational::zero()];
        middle[turn] = (&area[turn][0] + &area[turn][1]).mul_pow2(-1);
        middle[other] = area[other][0].clone();
        let m = [u.eval(&middle), v.eval(&middle)];
        let facing = &u.scale(&m[0]) + &v.scale(&m[1]);
        if strict_sign(&facing, area)? != Sign::Positive {
            return None;
        }
    }
    // Along the first row the spans' turns add up to one revolution.
    let mut ends: Vec<Rational> = spans
        .iter()
        .filter(|(area, _)| area[other][0] == row)
        .flat_map(|(area, _)| [area[turn][0].clone(), area[turn][1].clone()])
        .collect();
    ends.sort();
    ends.dedup();
    let phase = |t: &Rational| -> Option<Rational> {
        let d = on_row(t.clone())?.minus(&centre);
        Some(diamond(&d.dot(&reference), &d.dot(&across)))
    };
    let mut total = Rational::zero();
    for pair in ends.windows(2) {
        let mut step = phase(&pair[1])? - phase(&pair[0])?;
        if step > Rational::from_i64(2) {
            step = step - Rational::from_i64(4);
        } else if step < Rational::from_i64(-2) {
            step = step + Rational::from_i64(4);
        }
        total = total + step;
    }
    let one = Rational::from_i64(4);
    let spin = turning?;
    if !((spin == Sign::Positive && total == one) || (spin == Sign::Negative && total == -one)) {
        return None;
    }
    // Heights grow along the axis. The turn then runs about it the way the
    // spin and the rise give together, and the natural normal is the turn's
    // tangent across the height's, or the reverse when the height comes first.
    let rising = rising? == Sign::Positive;
    let axis = if rising {
        axis
    } else {
        axis.scaled(&Rational::from_i64(-1))
    };
    let counter = (spin == Sign::Positive) == rising;
    let across = if counter == (turn == 0) {
        axis.cross(&reference)
    } else {
        reference.cross(&axis)
    };
    Some(RevolutionChart {
        origin: centre.to_real(),
        axis: axis.to_real(),
        reference: reference.to_real(),
        across: across.to_real(),
    })
}
