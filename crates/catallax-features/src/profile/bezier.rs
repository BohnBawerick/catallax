//! Polynomial spline spans of a profile: exact contacts, ray crossings and area.
//!
//! A span meets a line or a circle where one rational polynomial in the span's
//! parameter vanishes, so those contacts, tangencies among them, are decided
//! exactly. Two spans are kept apart by their control hulls.

use super::*;
use catallax_numbers::UPoly;
use catallax_shapes::{BezierExtrusion, Point3};

mod separation;

fn carrier(controls: &[P], dec: &mut Decider) -> Result<BezierExtrusion, Refusal> {
    BezierExtrusion::new(
        controls
            .iter()
            .map(|p| RPoint3::new(p[0].clone(), p[1].clone(), Rational::zero()))
            .collect(),
        RVector3::new(Rational::zero(), Rational::zero(), Rational::one()),
        dec,
    )
}

/// Whether every leg of the controls advances along the chord, which the wall
/// over a span needs.
fn advances(controls: &[P]) -> bool {
    let last = controls.len() - 1;
    let chord = sub(&controls[last], &controls[0]);
    controls[0] != controls[1]
        && controls[last - 1] != controls[last]
        && !chord.iter().all(Rational::is_zero)
        && controls
            .windows(2)
            .all(|p| dot(&sub(&p[1], &p[0]), &chord).sign() != Sign::Negative)
}

/// Whether every control lies on one line, so that the curve does too.
fn flat(controls: &[P]) -> bool {
    let start = &controls[0];
    let ways: Vec<P> = controls.iter().map(|p| sub(p, start)).collect();
    ways.iter()
        .find(|way| !way.iter().all(Rational::is_zero))
        .is_none_or(|way| ways.iter().all(|p| cross(p, way).is_zero()))
}

/// Whether a flat span runs from its start to its end without turning back,
/// whatever the order of its controls: its speed along the chord, a quadratic
/// for a cubic, is nowhere negative.
fn runs_one_way(controls: &[P]) -> bool {
    let chord = sub(&controls[controls.len() - 1], &controls[0]);
    let speeds: Vec<Rational> = controls
        .windows(2)
        .map(|p| dot(&sub(&p[1], &p[0]), &chord))
        .collect();
    let forward = |speed: &Rational| speed.sign() != Sign::Negative;
    match speeds.as_slice() {
        // In Bernstein form `a (1-t)^2 + 2 b t (1-t) + c t^2` with `b` below
        // zero reaches down to zero exactly where `b^2 = a c`.
        [a, b, c] => forward(a) && forward(c) && (forward(b) || b * b <= a * c),
        speeds => speeds.iter().all(forward),
    }
}

/// The controls of the same curve between two of its parameters: its blossom
/// at each mix of the two (Piegl and Tiller, "The NURBS Book", section 5.3).
fn between(controls: &[P], [from, to]: [&Rational; 2]) -> Vec<P> {
    let degree = controls.len() - 1;
    (0..=degree)
        .map(|high| {
            let mut row = controls.to_vec();
            for step in 0..degree {
                let t = if step < high { to } else { from };
                row = row
                    .windows(2)
                    .map(|p| std::array::from_fn(|i| &p[0][i] + &(&(&p[1][i] - &p[0][i]) * t)))
                    .collect();
            }
            row.remove(0)
        })
        .collect()
}

/// A span that needs a cut closer to a turn than this has a cusp there.
const HALVINGS: usize = 24;

/// The parameters where a span is cut so that every piece advances along its
/// own chord. The halves of a regular curve come to do so, since their controls
/// close in on their tangents. Then each piece takes in all the halves it can.
fn cuts(controls: &[P]) -> Option<Vec<Rational>> {
    let whole = |ends: [&Rational; 2]| advances(&between(controls, ends));
    let mut ends = vec![Rational::zero()];
    let mut pending = vec![(Rational::one(), 0)];
    while let Some((to, depth)) = pending.pop() {
        let from = ends.last().expect("the start");
        if whole([from, &to]) {
            ends.push(to);
        } else if depth == HALVINGS {
            return None;
        } else {
            let middle = &(from + &to) / &Rational::from_i64(2);
            pending.push((to, depth + 1));
            pending.push((middle, depth + 1));
        }
    }
    let mut kept = vec![Rational::zero()];
    let mut at = 0;
    while at + 1 < ends.len() {
        at = (at + 1..ends.len())
            .rev()
            .find(|next| *next == at + 1 || whole([&ends[at], &ends[*next]]))
            .expect("one half advances");
        kept.push(ends[at].clone());
    }
    Some(kept)
}

/// The checked controls of a span from `start` to `end`, in pieces that each
/// advance along their chord, or none for one that is flat and runs one way
/// from end to end: it is a line.
pub(super) fn spans(
    start: &P,
    interior: &[Point2],
    end: &P,
    dec: &mut Decider,
) -> Result<Vec<Vec<P>>, Refusal> {
    if !(1..=2).contains(&interior.len()) {
        return Err(bad(
            "sketch.bezier-controls",
            "a quadratic or cubic needs one or two interior controls",
        ));
    }
    let controls: Vec<_> = std::iter::once(start.clone())
        .chain(interior.iter().map(point))
        .chain(std::iter::once(end.clone()))
        .collect();
    // A flat span is a line or nothing. Every later step may then take each
    // span to curve: its equation on a line's or a circle's carrier is not zero,
    // and no wall over it is a plane.
    if flat(&controls) {
        return if start != end && runs_one_way(&controls) {
            Ok(Vec::new())
        } else {
            Err(bad(
                "shapes.bezier-extrusion-embedding",
                "a straight polynomial span must not run back over itself",
            ))
        };
    }
    let pieces = match cuts(&controls) {
        Some(ends) if ends.len() > 2 => ends
            .windows(2)
            .map(|at| between(&controls, [&at[0], &at[1]]))
            .collect(),
        _ => vec![controls],
    };
    for piece in &pieces {
        carrier(piece, dec)?;
    }
    Ok(pieces)
}

pub(super) fn contains(controls: &[P], p: &X, dec: &mut Decider) -> Result<bool, Refusal> {
    let curve = carrier(controls, dec)?.lower_edge();
    Ok(curve
        .unique_parameter_of(&Point3::new(p[0].clone(), p[1].clone(), Real::zero()), dec)?
        .is_some())
}

pub(super) fn midpoint(controls: &[P]) -> P {
    let mut row = controls.to_vec();
    for count in (1..row.len()).rev() {
        for i in 0..count {
            row[i] = std::array::from_fn(|j| (&row[i][j] + &row[i + 1][j]) / Rational::from_i64(2));
        }
    }
    row.remove(0)
}

fn power(controls: &[P]) -> Vec<P> {
    let degree = controls.len() - 1;
    let mut row = controls.to_vec();
    let mut result = vec![row[0].clone()];
    for order in 1..=degree {
        for i in 0..degree + 1 - order {
            row[i] = sub(&row[i + 1], &row[i]);
        }
        let factor = if order == 1 || degree == 3 && order == 2 {
            degree as i64
        } else {
            1
        };
        result.push(row[0].clone().map(|x| x * Rational::from_i64(factor)));
    }
    result
}

/// Twice the signed area between the span and the origin, by Green's theorem.
pub(super) fn twice_area(controls: &[P]) -> Rational {
    let coefficients = power(controls);
    let mut area = Rational::zero();
    for (i, a) in coefficients.iter().enumerate() {
        for (j, b) in coefficients.iter().enumerate().skip(1) {
            area = area + cross(a, b) * Rational::from_ratio(j as i64, (i + j) as i64).unwrap();
        }
    }
    area
}

/// The span's coordinates less `origin`, as polynomials in its parameter.
fn offset(controls: &[P], origin: &P) -> [UPoly; 2] {
    let coefficients = power(controls);
    std::array::from_fn(|axis| {
        UPoly::new(
            coefficients
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if i == 0 {
                        &p[axis] - &origin[axis]
                    } else {
                        p[axis].clone()
                    }
                })
                .collect(),
        )
    })
}

impl Side {
    fn along_span(&self, v: &[UPoly; 2]) -> UPoly {
        let combine = |x: Rational, y: Rational| {
            &(&v[0] * &UPoly::constant(x)) + &(&v[1] * &UPoly::constant(y))
        };
        match self {
            Self::Across(a) => combine(-&a[1], a[0].clone()),
            Self::Along(a, offset) => {
                &combine(a[0].clone(), a[1].clone()) - &UPoly::constant(offset.clone())
            }
        }
    }
}

/// Whether two segments, at least one of them a span, have a point in common
/// other than the vertices `shared`.
pub(super) fn meet(
    first: &Arc,
    second: &Arc,
    shared: &[P],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    match (&first.bezier, &second.bezier) {
        (Some(a), Some(b)) => separation::prove(a, b, shared, dec).map(|()| false),
        (Some(a), None) => meets_carrier(a, second, shared, dec),
        (None, Some(b)) => meets_carrier(b, first, shared, dec),
        (None, None) => unreachable!("lines and arcs meet without a span"),
    }
}

/// A span against a line or an arc. The span is on the other segment's carrier
/// exactly where the carrier's equation, a polynomial in the span's parameter,
/// vanishes. Each root is then placed on or off the finite segment.
fn meets_carrier(
    controls: &[P],
    other: &Arc,
    shared: &[P],
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let origin = other.origin();
    let v = offset(controls, origin);
    let mut equation = match &other.circle {
        Some((_, radius_sq, _)) => {
            &(&(&v[0] * &v[0]) + &(&v[1] * &v[1])) - &UPoly::constant(radius_sq.clone())
        }
        None => Side::Across(sub(&other.end, &other.start)).along_span(&v),
    };
    // Neither a circle nor a line holds a whole curved polynomial span, and
    // [`spans`] keeps no flat one, so the equation is not zero. Its roots at the span's ends divide out exactly,
    // and what stays decides the open span, however tangent the join is.
    for (end, at) in [
        (&controls[0], Rational::zero()),
        (&controls[controls.len() - 1], Rational::one()),
    ] {
        let factor = UPoly::new(vec![-&at, Rational::one()]);
        let mut on = false;
        while equation.eval(&at).is_zero() {
            equation = equation
                .div_rem(&factor)
                .expect("a linear divisor is not zero")
                .0;
            on = true;
        }
        let from = sub(end, origin);
        if on && !shared.contains(end) && other.trims(|side| Ok(side.of(&from).sign()))? {
            return Ok(true);
        }
    }
    for mut root in equation.roots_inside_unit(dec)? {
        if other.trims(|side| root.sign_of(&side.along_span(&v), dec))? {
            return Ok(true);
        }
    }
    Ok(false)
}

/// How often the ray from `p` along `direction` crosses the span. The ray's line
/// misses both ends of the span. A tangency without a crossing does not count.
pub(super) fn crossings(
    controls: &[P],
    p: &P,
    direction: &P,
    dec: &mut Decider,
) -> Result<usize, Refusal> {
    let v = offset(controls, p);
    let across = Side::Across(direction.clone()).along_span(&v);
    let ahead = Side::Along(direction.clone(), Rational::zero()).along_span(&v);
    let mut count = 0;
    for (factor, multiplicity) in across.square_free_factors() {
        if multiplicity % 2 == 0 {
            continue;
        }
        for mut root in factor.roots_inside_unit(dec)? {
            count += usize::from(root.sign_of(&ahead, dec)? == Sign::Positive);
        }
    }
    Ok(count)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_area_includes_the_curve_bulge() {
        let p = |x, y| [Rational::from_i64(x), Rational::from_i64(y)];
        for (interior, expected) in [(vec![p(2, 4)], "32/3"), (vec![p(0, 4), p(4, 4)], "96/5")] {
            let mut controls: Vec<_> = std::iter::once(p(0, 0))
                .chain(interior)
                .chain(std::iter::once(p(4, 0)))
                .collect();
            // This traversal is clockwise, and its chord runs through the origin.
            assert_eq!(twice_area(&controls), -Rational::parse(expected).unwrap());
            controls.reverse();
            assert_eq!(twice_area(&controls), Rational::parse(expected).unwrap());
        }
    }
}
