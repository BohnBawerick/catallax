//! Bounds on a written hyperbola arc.

use catallax_numbers::{Rational, Sign};

use crate::exact::sqrt_enclosure;
use crate::exact::{cross, dot};
use crate::{Placement, Vec3};

/// The range of `direction . point` over the arc between two points of the
/// branch that opens along the placement's reference direction. The bounds
/// hold for the written branch and its two written ends.
pub(crate) fn range(
    p: &Placement,
    [a, b]: [&Rational; 2],
    ends: [&Vec3; 2],
    direction: &Vec3,
) -> [Rational; 2] {
    let [first, second] = ends.map(|end| dot(end, direction));
    let mut low = first.clone().min(second.clone());
    let mut high = first.max(second);
    // center + a cosh t x + b sinh t y turns once along a direction when the
    // direction leans towards x more than the asymptotes allow.
    let y = cross(&p.axis, &p.ref_dir);
    let lean = dot(&p.ref_dir, direction);
    let along = |axis: &Vec3, length: &Rational| {
        let part = &dot(axis, direction) * length;
        &(&part * &part) / &dot(axis, axis)
    };
    let turn = &along(&p.ref_dir, a) - &along(&y, b);
    if turn.sign() == Sign::Positive {
        let center = dot(&p.origin, direction);
        let height = sqrt_enclosure(&turn).0;
        if lean.sign() == Sign::Positive {
            low = low.min(&center + &height);
        } else {
            high = high.max(&center - &height);
        }
    }
    [low, high]
}

/// A box around the arc between two points of the branch.
pub(crate) fn bounds(p: &Placement, axes: [&Rational; 2], ends: [&Vec3; 2]) -> [Vec3; 2] {
    let ranges: [[Rational; 2]; 3] = std::array::from_fn(|i| {
        let direction: Vec3 = std::array::from_fn(|k| {
            if i == k {
                Rational::one()
            } else {
                Rational::zero()
            }
        });
        range(p, axes, ends, &direction)
    });
    [
        ranges.each_ref().map(|[low, _]| low.clone()),
        ranges.each_ref().map(|[_, high]| high.clone()),
    ]
}

#[cfg(test)]
mod tests {
    use super::*;

    /// x²/9 - y²/16 = 1 for y from -4 to 16/3, turning at x = 3.
    #[test]
    fn the_turn_of_a_branch_widens_its_box() {
        let int = |v: [i64; 3]| v.map(Rational::from_i64);
        let p = Placement {
            origin: int([0, 0, 0]),
            axis: int([0, 0, 1]),
            ref_dir: int([2, 0, 0]),
        };
        let (a, b) = (Rational::from_i64(3), Rational::from_i64(4));
        let third = |n: i64| Rational::from_ratio(n, 3).unwrap();
        let start = [third(15), third(-16), Rational::zero()];
        let end = [third(15), third(16), Rational::zero()];
        let [low, high] = bounds(&p, [&a, &b], [&start, &end]);
        assert_eq!(low, [third(9), third(-16), Rational::zero()]);
        assert_eq!(high, [third(15), third(16), Rational::zero()]);
    }
}
