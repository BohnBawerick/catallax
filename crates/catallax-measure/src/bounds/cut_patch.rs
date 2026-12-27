//! Smallest and largest coordinates of a face cut from a rational patch.
//!
//! The boundary edges give points of the face. A part of the patch can only
//! pass them where the hull of its controls does, so the search halves such
//! parts until the hull passes by no more than the accuracy asks. A part where
//! the coordinate only rises or only falls holds no extremum of its own, and
//! one that is clear of the boundary and outside the face holds none of the
//! face's. Both are dropped. A part inside the face gives its middle as another
//! point of the face.

use super::{Accuracy, Extrema};
use crate::Enclosure;
use catallax_boolean::PatchRegion;
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use catallax_topology::Model;

/// Most parts one coordinate's search looks at. What is left then widens the
/// answer, which says that the accuracy was not reached.
const MAX_PARTS: usize = 20_000;

struct Part {
    span: [usize; 2],
    sides: [[Rational; 2]; 2],
    /// Whether the part is known to be in the face.
    inside: bool,
}

/// The ranges of one coordinate at a part's controls, as a grid.
fn values(
    region: &PatchRegion,
    part: &Part,
    axis: usize,
    bits: u32,
    dec: &mut Decider,
) -> Result<Vec<Ball>, Refusal> {
    let [u, v] = &part.sides;
    region
        .patch()
        .carrier()
        .span_bezier_controls_on(part.span, [[&u[0], &u[1]], [&v[0], &v[1]]], dec)?
        .iter()
        .map(|h| {
            let value = dec.enclose_budgeted_at(&h[axis], bits)?;
            let weight = dec.enclose_budgeted_at(&h[3], bits)?;
            if weight.lo() <= Rational::zero() {
                return Err(Refusal::new(
                    "numbers.precision-limit",
                    "a patch weight has no positive enclosure",
                ));
            }
            Ok(value.checked_div(&weight).expect("a positive weight"))
        })
        .collect()
}

/// Whether the largest value (or the smallest) over the part's closed
/// rectangle can only be attained where the part ends and the smooth surface
/// goes on, so that no part of the face has its extremum inside this one.
///
/// A coordinate whose controls strictly rise along one parameter strictly
/// rises along it everywhere on the part. Beyond the part's end it goes on
/// rising, unless a knot line with a crease lies there.
fn passes_through(
    region: &PatchRegion,
    part: &Part,
    values: &[Ball],
    columns: usize,
    upper: bool,
) -> bool {
    let carrier = region.patch().carrier();
    let first = carrier.weights().first().and_then(Real::rational_ref);
    // With one weight throughout, the surface's slope has the controls'
    // differences for its own controls. Otherwise every control of a line has
    // to be past every control of the line before.
    let even = first.is_some()
        && carrier
            .weights()
            .iter()
            .all(|weight| weight.rational_ref() == first);
    let rows = values.len() / columns;
    let at = |axis: usize, line: usize, place: usize| {
        if axis == 0 {
            &values[line * columns + place]
        } else {
            &values[place * columns + line]
        }
    };
    (0..2).any(|axis| {
        let (lines, places) = if axis == 0 {
            (rows, columns)
        } else {
            (columns, rows)
        };
        [true, false].into_iter().any(|rising| {
            let strict = lines > 1
                && (1..lines).all(|line| {
                    (0..places).all(|a| {
                        (0..places).filter(|b| !even || a == *b).all(|b| {
                            let (before, after) = (at(axis, line - 1, a), at(axis, line, b));
                            if rising {
                                before.hi() < after.lo()
                            } else {
                                after.hi() < before.lo()
                            }
                        })
                    })
                });
            if !strict {
                return false;
            }
            let end = &part.sides[axis][usize::from(rising == upper)];
            let domain = &region.patch().domain()[axis];
            let crease = carrier.knots()[axis]
                .iter()
                .filter(|knot| *knot == end)
                .count()
                >= carrier.degrees()[axis];
            *end == domain[0] || *end == domain[1] || !crease
        })
    })
}

/// The axis along which the coordinate changes more between neighbouring
/// controls, or the longer one where it changes along neither.
fn split_axis(values: &[Ball], columns: usize, part: &Part) -> usize {
    let mut change = [Rational::zero(), Rational::zero()];
    for (index, value) in values.iter().enumerate() {
        for (axis, step) in [(0, columns), (1, 1)] {
            if (axis == 0 || !(index + 1).is_multiple_of(columns))
                && let Some(next) = values.get(index + step)
            {
                let gap = (value.mid() - next.mid()).abs();
                change[axis] = change[axis].clone().max(gap);
            }
        }
    }
    if change[0] == change[1] {
        let [u, v] = &part.sides;
        usize::from(&u[1] - &u[0] < &v[1] - &v[0])
    } else {
        usize::from(change[0] < change[1])
    }
}

/// Widens `boundary`, the extrema of the face's edges, to those of the face.
pub(super) fn extrema(
    model: &mut Model,
    region: &PatchRegion,
    boundary: Extrema,
    accuracy: &Accuracy,
    bits: u32,
    dec: &mut Decider,
) -> Result<Extrema, Refusal> {
    let mut result = boundary;
    let columns = region.patch().carrier().degrees()[1] + 1;
    for axis in 0..3 {
        for upper in [false, true] {
            let known = if upper {
                &mut result.max[axis]
            } else {
                &mut result.min[axis]
            };
            let (mut attained, mut limit) = if upper {
                (known.lo.clone(), known.hi.clone())
            } else {
                (known.hi.clone(), known.lo.clone())
            };
            let passes = |a: &Rational, b: &Rational| if upper { a > b } else { a < b };
            let mut parts: Vec<Part> = region
                .patch()
                .carrier()
                .span_indices()
                .map(|span| {
                    let knots = region.patch().carrier().knots();
                    Part {
                        span,
                        sides: std::array::from_fn(|side| {
                            [
                                knots[side][span[side]].clone(),
                                knots[side][span[side] + 1].clone(),
                            ]
                        }),
                        inside: false,
                    }
                })
                .collect();
            let mut seen = 0;
            while let Some(mut part) = parts.pop() {
                dec.check_deadline()?;
                let grid = values(region, &part, axis, bits, dec)?;
                let bound = grid
                    .iter()
                    .map(|value| if upper { value.hi() } else { value.lo() })
                    .reduce(|a, b| if passes(&b, &a) { b } else { a })
                    .expect("a patch part has controls");
                if !passes(&bound, &limit) {
                    continue;
                }
                let slack = accuracy
                    .allowed_width(&Enclosure {
                        lo: attained.clone(),
                        hi: attained.clone(),
                    })
                    .mul_pow2(-1);
                let near = if upper {
                    &attained + &slack
                } else {
                    &attained - &slack
                };
                seen += 1;
                if !passes(&bound, &near) || seen > MAX_PARTS {
                    limit = bound;
                    continue;
                }
                if passes_through(region, &part, &grid, columns, upper) {
                    continue;
                }
                if !part.inside {
                    match region.holds_box(model, &part.sides, dec)? {
                        Some(false) => continue,
                        Some(true) => part.inside = true,
                        None => {}
                    }
                }
                if part.inside {
                    let middle = part
                        .sides
                        .each_ref()
                        .map(|[lo, hi]| Real::from_rational((lo + hi).mul_pow2(-1)));
                    let point = region.patch().point_at(&middle, dec)?;
                    let value =
                        dec.enclose_budgeted_at([&point.x, &point.y, &point.z][axis], bits)?;
                    let sure = if upper { value.lo() } else { value.hi() };
                    if passes(&sure, &attained) {
                        attained = sure;
                    }
                }
                // A part that the boundary may cross is kept even, so that it
                // comes clear of the boundary. One in the face only has to
                // follow the coordinate.
                let along = if part.inside {
                    split_axis(&grid, columns, &part)
                } else {
                    let [u, v] = &part.sides;
                    let [du, dv] = region.patch().domain();
                    usize::from(
                        (&u[1] - &u[0]) * (&dv[1] - &dv[0]) < (&v[1] - &v[0]) * (&du[1] - &du[0]),
                    )
                };
                let [lo, hi] = &part.sides[along];
                let middle = (lo + hi).mul_pow2(-1);
                let mut second = Part {
                    span: part.span,
                    sides: part.sides.clone(),
                    inside: part.inside,
                };
                part.sides[along][1] = middle.clone();
                second.sides[along][0] = middle;
                parts.push(part);
                parts.push(second);
            }
            if passes(&attained, &limit) {
                limit = attained.clone();
            }
            *known = if upper {
                Enclosure {
                    lo: attained,
                    hi: limit,
                }
            } else {
                Enclosure {
                    lo: limit,
                    hi: attained,
                }
            };
        }
    }
    Ok(result)
}
