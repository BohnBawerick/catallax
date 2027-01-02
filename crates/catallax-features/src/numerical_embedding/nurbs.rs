//! Fits of splines through sampled places, and places of a carrier near a
//! point. They only propose: numerical admission checks every proposed value
//! again at 128 bits.

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::{Axis, Knot, Net, blend};

/// The first corner of `region` nearest to `target`, where one is within
/// `reach` of it. A vertex of a band mostly is one.
pub(crate) fn corner_at(
    surface: &Net,
    target: [f64; 3],
    region: [[f64; 2]; 2],
    reach: f64,
    dec: &mut Decider,
) -> Result<Option<[f64; 2]>, Refusal> {
    dec.charge_work(4)?;
    let mut best = (reach, None);
    for u in region[0] {
        for v in region[1] {
            let d = distance(surface.point([u, v]), target);
            if d < best.0 {
                best = (d, Some([u, v]));
            }
        }
    }
    Ok(best.1)
}

/// The nearest place in `region` to `target`, looked for at `seed` first. One
/// unit of work for each point worked out.
pub(crate) fn invert(
    surface: &Net,
    target: [f64; 3],
    region: [[f64; 2]; 2],
    seed: Option<[f64; 2]>,
    dec: &mut Decider,
) -> Result<[f64; 2], Refusal> {
    let mut unpaid = None;
    let found = surface.nearest_in(region, target, seed, [false; 2], || {
        match dec.charge_work(1) {
            Ok(()) => true,
            Err(refusal) => {
                unpaid = Some(refusal);
                false
            }
        }
    });
    let Some(found) = found else {
        return Err(unpaid.unwrap_or_else(|| super::fit_failure("a surface has no nearest place")));
    };
    let mut uv = found.at.uv;
    // A location on a region side within binary64 noise is that side.
    for axis in 0..2 {
        let width = region[axis][1] - region[axis][0];
        for side in region[axis] {
            if (uv[axis] - side).abs() <= 1e-12 * width {
                uv[axis] = side;
            }
        }
    }
    Ok(uv)
}

pub(super) fn lerp(range: [f64; 2], share: f64) -> f64 {
    range[0] + share * (range[1] - range[0])
}

pub(super) fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

pub(super) fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(super) fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    let d = sub(a, b);
    dot(d, d).sqrt()
}

/// Cubic not-a-knot interpolation at strictly increasing parameters
/// (de Boor, A Practical Guide to Splines, ch. XIII). The collocation
/// matrix is totally positive, so banded elimination needs no pivoting.
/// The chord through the end values is removed before the solve and its
/// Greville controls restored after it, so a constant coordinate, such as an
/// iso-parameter trim, keeps exactly its value.
/// Returns the expanded knots and one control row per data row.
pub(crate) fn interpolate<const D: usize>(
    parameters: &[f64],
    values: &[[f64; D]],
    dec: &mut Decider,
) -> Result<(Vec<f64>, Vec<[f64; D]>), Refusal> {
    interpolate_degree::<D, 3, 7>(parameters, values, dec)
}

pub(crate) fn interpolate_quintic<const D: usize>(
    parameters: &[f64],
    values: &[[f64; D]],
    dec: &mut Decider,
) -> Result<(Vec<f64>, Vec<[f64; D]>), Refusal> {
    interpolate_degree::<D, 5, 11>(parameters, values, dec)
}

fn interpolate_degree<const D: usize, const P: usize, const W: usize>(
    parameters: &[f64],
    values: &[[f64; D]],
    dec: &mut Decider,
) -> Result<(Vec<f64>, Vec<[f64; D]>), Refusal> {
    let n = parameters.len();
    assert!(n > P && values.len() == n);
    let skip = P.div_ceil(2);
    let mut knots = vec![parameters[0]; P + 1];
    knots.extend_from_slice(&parameters[skip..n - skip]);
    knots.extend(std::iter::repeat_n(parameters[n - 1], P + 1));
    let width = parameters[n - 1] - parameters[0];
    let chord = |t: f64| -> [f64; D] {
        let share = (t - parameters[0]) / width;
        std::array::from_fn(|c| values[0][c] + share * (values[n - 1][c] - values[0][c]))
    };
    // Band storage: column j of row i lives at slot j + P - i.
    let mut band = vec![[0.0f64; W]; n];
    let mut rhs: Vec<[f64; D]> = parameters
        .iter()
        .zip(values)
        .map(|(t, value)| {
            let line = chord(*t);
            std::array::from_fn(|c| value[c] - line[c])
        })
        .collect();
    let axis = Axis::new(P, &knots, n)
        .ok_or_else(|| super::fit_failure("fitted knots are not in order"))?;
    for (i, t) in parameters.iter().enumerate() {
        dec.charge_work(1)?;
        let index = axis.span(*t, Knot::Starts);
        let [basis] = axis.rows::<1>(index, *t);
        for (k, value) in basis.iter().take(P + 1).enumerate() {
            let column = index - P + k;
            let slot = column + P - i;
            band[i][slot] = *value;
        }
    }
    for k in 0..n {
        dec.charge_work(1)?;
        let pivot = band[k][P];
        if pivot.is_nan() || pivot.abs() <= 1e-300 {
            return Err(Refusal::new(
                "step.numerical-fit",
                "interpolation matrix lost a pivot",
            ));
        }
        for i in k + 1..(k + P + 1).min(n) {
            let factor = band[i][k + P - i] / pivot;
            for j in k..(k + P + 1).min(n) {
                catallax_numbers::tick();
                band[i][j + P - i] -= factor * band[k][j + P - k];
            }
            for c in 0..D {
                rhs[i][c] -= factor * rhs[k][c];
            }
        }
    }
    let mut controls = vec![[0.0; D]; n];
    for k in (0..n).rev() {
        let mut value = rhs[k];
        for j in k + 1..(k + P + 1).min(n) {
            for c in 0..D {
                value[c] -= band[k][j + P - k] * controls[j][c];
            }
        }
        for c in 0..D {
            controls[k][c] = value[c] / band[k][P];
        }
    }
    for (i, control) in controls.iter_mut().enumerate() {
        let line = chord(knots[i + 1..=i + P].iter().sum::<f64>() / P as f64);
        for c in 0..D {
            control[c] += line[c];
        }
    }
    controls[0] = values[0];
    controls[n - 1] = values[n - 1];
    Ok((knots, controls))
}

/// A quartic Bezier interpolant through five parameter locations.
pub(super) fn interpolate_quartic<const D: usize>(
    parameters: &[f64; 5],
    values: &[[f64; D]; 5],
    dec: &mut Decider,
) -> Result<(Vec<f64>, Vec<[f64; D]>), Refusal> {
    let width = parameters[4] - parameters[0];
    let chord = |share: f64| -> [f64; D] {
        std::array::from_fn(|axis| values[0][axis] + share * (values[4][axis] - values[0][axis]))
    };
    let mut matrix = [[0.0; 3]; 3];
    let mut rhs = [[0.0; D]; 3];
    for i in 0..3 {
        dec.charge_work(1)?;
        let t = (parameters[i + 1] - parameters[0]) / width;
        let s = 1.0 - t;
        matrix[i] = [
            4.0 * t * s * s * s,
            6.0 * t * t * s * s,
            4.0 * t * t * t * s,
        ];
        let line = chord(t);
        rhs[i] = std::array::from_fn(|axis| values[i + 1][axis] - line[axis]);
    }
    for k in 0..3 {
        dec.charge_work(1)?;
        let pivot = matrix[k][k];
        if !pivot.is_finite() || pivot.abs() <= 1e-300 {
            return Err(super::fit_failure(
                "quartic interpolation lost a separated pivot",
            ));
        }
        for i in k + 1..3 {
            let factor = matrix[i][k] / pivot;
            for j in k..3 {
                catallax_numbers::tick();
                matrix[i][j] -= factor * matrix[k][j];
            }
            for axis in 0..D {
                rhs[i][axis] -= factor * rhs[k][axis];
            }
        }
    }
    let mut controls = [[0.0; D]; 5];
    for k in (0..3).rev() {
        for axis in 0..D {
            let mut value = rhs[k][axis];
            for j in k + 1..3 {
                catallax_numbers::tick();
                value -= matrix[k][j] * controls[j + 1][axis];
            }
            controls[k + 1][axis] = value / matrix[k][k];
        }
    }
    for (i, control) in controls.iter_mut().enumerate() {
        let line = chord(i as f64 / 4.0);
        for axis in 0..D {
            control[axis] += line[axis];
        }
    }
    controls[0] = values[0];
    controls[4] = values[4];
    let mut knots = vec![parameters[0]; 5];
    knots.extend(std::iter::repeat_n(parameters[4], 5));
    Ok((knots, controls.to_vec()))
}

/// Joins equal-degree clamped pieces with C0 continuity at their shared ends.
pub(super) fn concatenate<const D: usize>(
    pieces: Vec<(Vec<f64>, Vec<[f64; D]>)>,
) -> (Vec<f64>, Vec<[f64; D]>) {
    let count = pieces.len();
    let mut knots = Vec::new();
    let mut controls = Vec::new();
    for (index, (piece_knots, piece_controls)) in pieces.into_iter().enumerate() {
        let degree = piece_knots.len() - piece_controls.len() - 1;
        let first = if index == 0 { 0 } else { degree + 1 };
        let last = if index + 1 == count {
            piece_knots.len()
        } else {
            piece_knots.len() - 1
        };
        knots.extend_from_slice(&piece_knots[first..last]);
        controls.extend_from_slice(&piece_controls[usize::from(index != 0)..]);
    }
    (knots, controls)
}

/// The point of an [`interpolate`] result.
pub(crate) fn evaluate<const D: usize>(knots: &[f64], controls: &[[f64; D]], t: f64) -> [f64; D] {
    blend(knots, controls, t).expect("a fit has ordered knots for its controls")
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::{Rational, Real, with_operation_budget};
    use catallax_shapes::{BSplineCurve, BSplineSurface, Point3, SplineBoundary, binary64::Strand};

    fn grid(side: usize) -> BSplineSurface {
        let knots: Vec<_> = std::iter::once(0)
            .chain(0..side as i64)
            .chain(std::iter::once(side as i64 - 1))
            .map(Rational::from_i64)
            .collect();
        let controls = (0..side * side)
            .map(|i| {
                Point3::new(
                    Real::from((i / side) as i64),
                    Real::from((i % side) as i64),
                    Real::from(1),
                )
            })
            .collect();
        BSplineSurface::new(
            [1, 1],
            [knots.clone(), knots],
            [side, side],
            controls,
            vec![Real::from(2); side * side],
            &mut Decider::default(),
        )
        .unwrap()
    }
    #[test]
    fn retained_curve_and_surface_proposals_refine_algebraic_controls_and_weights() {
        let offset = Real::from(Rational::parse("1000000000000333333333333").unwrap()).sqrt()
            - Real::from_i64(1_000_000_000_000);
        let point = |x, y| {
            Point3::new(
                &offset + &Real::from_i64(x),
                Real::from_i64(y),
                Real::zero(),
            )
        };
        let mut dec = Decider::default();
        let source = BSplineSurface::new(
            [1, 1],
            std::array::from_fn(|_| {
                vec![
                    Rational::zero(),
                    Rational::zero(),
                    Rational::one(),
                    Rational::one(),
                ]
            }),
            [2, 2],
            vec![point(0, 0), point(0, 1), point(1, 0), point(1, 1)],
            (0..4)
                .map(|i| Real::one() + &offset * &Real::from_i64(i))
                .collect(),
            &mut dec,
        )
        .unwrap();
        let surface = Net::read(&source, &mut dec).unwrap();
        let boundary = BSplineCurve::boundary(&source, SplineBoundary::UMin);
        let curve = Strand::read(&boundary, &mut dec).unwrap();
        let mut error = 0.0_f64;
        for [u, v] in [[1, 2], [4, 6], [7, 5]] {
            let u = Rational::from_ratio(u, 8).unwrap();
            let v = Rational::from_ratio(v, 8).unwrap();
            let expected = source
                .evaluate_box([&u, &u], [&v, &v], 128, &dec)
                .unwrap()
                .each_ref()
                .map(|value| value.mid().to_f64_nearest());
            error = error.max(distance(
                surface.point([u.to_f64_nearest(), v.to_f64_nearest()]),
                expected,
            ));
            let expected = boundary
                .evaluate_box([&v, &v], 128, &dec)
                .unwrap()
                .each_ref()
                .map(|value| value.mid().to_f64_nearest());
            error = error.max(distance(curve.point(v.to_f64_nearest()), expected));
        }
        assert!(
            error <= 2.5e-8,
            "retained geometry proposal error={error:e} mm"
        );
        println!(
            "refined proposal error={error:e} mm; coarse offset error={:e} mm",
            (offset.to_f64()
                - super::super::scalar(&offset, &dec)
                    .unwrap()
                    .to_f64_nearest())
            .abs()
        );
    }

    #[test]
    fn binary64_copies_charge_their_payload_before_converting() {
        let side = 40;
        let source = grid(side);
        let payload = (2 * (side + 2) + 4 * side * side) as u64;
        let ((), work) = with_operation_budget(2 * payload, || {
            let copy = Net::read(&source, &mut Decider::default()).unwrap();
            assert_eq!(
                copy.point([1.5, 2.5]).partial_cmp(&[1.5, 2.5, 1.0]),
                Some(std::cmp::Ordering::Equal)
            );
        });
        assert!(!work.exhausted && work.used >= payload, "{work:?}");
        let (result, work) = with_operation_budget(payload - 1, || {
            Net::read(&source, &mut Decider::default()).map(|_| ())
        });
        assert!(result.is_err() && work.exhausted, "{work:?}");
        let curve = BSplineCurve::boundary(&source, SplineBoundary::UMin);
        let curve_payload = (curve.knots().len() + 4 * curve.controls().len()) as u64;
        let ((), work) = with_operation_budget(2 * curve_payload, || {
            let copy = Strand::read(&curve, &mut Decider::default()).unwrap();
            assert_eq!(
                copy.point(3.5).partial_cmp(&[0.0, 3.5, 1.0]),
                Some(std::cmp::Ordering::Equal)
            );
        });
        assert!(!work.exhausted && work.used >= curve_payload, "{work:?}");
        let (result, work) = with_operation_budget(curve_payload - 1, || {
            Strand::read(&curve, &mut Decider::default()).map(|_| ())
        });
        assert!(result.is_err() && work.exhausted, "{work:?}");
    }
}
