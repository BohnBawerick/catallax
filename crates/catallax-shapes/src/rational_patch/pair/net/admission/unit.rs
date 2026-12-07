//! Exact Bernstein-to-power conversion without a global parameter round trip.

use super::{Dense, Value, mul, quotient, sub};
use crate::BSplineSurface;
use catallax_numbers::{Decider, Rational, Refusal};

pub(super) fn polynomials(
    source: &BSplineSurface,
    span: [usize; 2],
    dec: &mut Decider,
) -> Result<[Dense; 4], Refusal> {
    let degrees = source.degrees();
    let controls = source.span_bezier_controls(span, dec)?;
    let mut coefficients: [Vec<Rational>; 4] =
        std::array::from_fn(|_| Vec::with_capacity(controls.len()));
    for row in controls {
        for (axis, value) in row.into_iter().enumerate() {
            coefficients[axis].push(value.as_rational().ok_or_else(|| {
                Refusal::new(
                    "shapes.rational-atlas-polynomial-coefficients",
                    "polynomial-bound admission needs exact rational homogeneous span coefficients",
                )
            })?);
        }
    }
    convert(degrees, coefficients, false, dec)
}

pub(super) fn from_rational_coefficients(
    degrees: [usize; 2],
    coefficients: [Vec<Rational>; 4],
    dec: &mut Decider,
) -> Result<[Dense; 4], Refusal> {
    convert(degrees, coefficients, true, dec)
}

fn convert(
    degrees: [usize; 2],
    coefficients: [Vec<Rational>; 4],
    certified: bool,
    dec: &mut Decider,
) -> Result<[Dense; 4], Refusal> {
    let mut local = coefficients.map(|c| Dense { deg: degrees, c });
    let row_len = degrees[0].max(degrees[1]) + 1;
    if certified {
        dec.reserve_exact_steps(row_len as u64)?;
    }
    let mut work = Vec::with_capacity(row_len);
    for (axis, &degree) in degrees.iter().enumerate() {
        let lines = degrees[1 - axis] + 1;
        let mut factors = vec![Rational::one()];
        if certified {
            dec.reserve_exact_steps(degree as u64 + 1)?;
            for k in 0..degree {
                let numerator =
                    dec.exact_mul(&factors[k], &Rational::from_i64((degree - k) as i64))?;
                factors.push(dec.exact_div(&numerator, &Rational::from_i64((k + 1) as i64))?);
            }
        }
        for polynomial in &mut local {
            for line in 0..lines {
                dec.check_deadline()?;
                let index = |k: usize| {
                    if axis == 0 {
                        k * (degrees[1] + 1) + line
                    } else {
                        line * (degrees[1] + 1) + k
                    }
                };
                work.clear();
                if certified {
                    dec.reserve_rational_copies((0..=degree).map(|k| &polynomial.c[index(k)]))?;
                }
                work.extend((0..=degree).map(|k| polynomial.c[index(k)].clone()));
                let mut factor = Rational::one();
                // Power coefficient k is C(degree,k) times forward difference k.
                for k in 0..=degree {
                    if !certified {
                        polynomial.c[index(k)] = mul(&work[0], &factor, dec)?;
                    } else if k == degree {
                        polynomial.c[index(k)] = std::mem::take(&mut work[0]);
                    } else if k != 0 {
                        polynomial.c[index(k)] = dec.exact_mul(&work[0], &factors[k])?;
                    }
                    let active = degree - k + 1;
                    if active == 1 {
                        break;
                    }
                    let mut constant = true;
                    for value in &work[1..active] {
                        let equal = if certified {
                            dec.charge_work(1)?;
                            dec.exact_eq(&work[0], value)?
                        } else {
                            <Rational as Value>::same(&work[0], value, dec)?
                        };
                        if !equal {
                            constant = false;
                            break;
                        }
                    }
                    if constant {
                        for remaining in k + 1..=degree {
                            polynomial.c[index(remaining)] = Rational::zero();
                        }
                        break;
                    }
                    if certified {
                        dec.reserve_exact_steps((active - 1) as u64)?;
                    }
                    for i in 0..active - 1 {
                        work[i] = if certified {
                            dec.exact_sub(&work[i + 1], &work[i])?
                        } else {
                            sub(&work[i + 1], &work[i], dec)?
                        };
                    }
                    if !certified {
                        let numerator =
                            mul(&factor, &Rational::from_i64((degree - k) as i64), dec)?;
                        factor = quotient(&numerator, &Rational::from_i64((k + 1) as i64), dec)?;
                    }
                }
            }
        }
    }
    Ok(local.map(Dense::trimmed))
}
