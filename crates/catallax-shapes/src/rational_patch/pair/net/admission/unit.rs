//! Exact Bernstein-to-power conversion without a global parameter round trip.

use super::{Dense, Value, extend_binomials, mul, quotient, sub};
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

pub(super) fn from_rational_coefficients<const N: usize>(
    degrees: [usize; 2],
    coefficients: [Vec<Rational>; N],
    dec: &mut Decider,
) -> Result<[Dense; N], Refusal> {
    convert(degrees, coefficients, true, dec)
}

fn collapse_constant_axes(polynomial: &mut Dense, dec: &mut Decider) -> Result<(), Refusal> {
    for axis in 0..2 {
        if polynomial.deg[axis] == 0 {
            continue;
        }
        let stride = polynomial.deg[1] + 1;
        dec.reserve_exact_steps(polynomial.c.len() as u64)?;
        let mut constant = true;
        for (index, value) in polynomial.c.iter().enumerate() {
            let first = if axis == 0 {
                index % stride
            } else {
                index / stride * stride
            };
            if first != index && !dec.exact_eq(value, &polynomial.c[first])? {
                constant = false;
                break;
            }
        }
        if constant {
            if axis == 0 {
                polynomial.c.truncate(stride);
            } else {
                dec.reserve_exact_steps(polynomial.c.len() as u64)?;
                let mut column = 0;
                polynomial.c.retain(|_| {
                    let keep = column == 0;
                    column = (column + 1) % stride;
                    keep
                });
            }
            polynomial.deg[axis] = 0;
        }
    }
    Ok(())
}

fn convert<const N: usize>(
    degrees: [usize; 2],
    coefficients: [Vec<Rational>; N],
    certified: bool,
    dec: &mut Decider,
) -> Result<[Dense; N], Refusal> {
    let mut local = coefficients.map(|c| Dense { deg: degrees, c });
    if certified {
        // An axis with identical Bernstein slices contributes only a constant
        // basis function. Convert its representative slice once.
        for polynomial in &mut local {
            collapse_constant_axes(polynomial, dec)?;
        }
    }
    let row_len = degrees[0].max(degrees[1]) + 1;
    if certified {
        dec.reserve_exact_steps(row_len as u64)?;
    }
    let mut work = Vec::with_capacity(row_len);
    for axis in 0..2 {
        let mut factors = Vec::new();
        for polynomial in &mut local {
            let degree = polynomial.deg[axis];
            if certified && degree == 0 {
                continue;
            }
            let stride = polynomial.deg[1] + 1;
            let lines = polynomial.deg[1 - axis] + 1;
            for line in 0..lines {
                dec.check_deadline()?;
                let index = |k: usize| {
                    if axis == 0 {
                        k * stride + line
                    } else {
                        line * stride + k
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
                    } else if k == degree || work[0].is_zero() {
                        polynomial.c[index(k)] = std::mem::take(&mut work[0]);
                    } else if k != 0 {
                        let factor = k.min(degree - k);
                        extend_binomials(degree, factor, &mut factors, dec)?;
                        polynomial.c[index(k)] = dec.exact_mul(&work[0], &factors[factor])?;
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
