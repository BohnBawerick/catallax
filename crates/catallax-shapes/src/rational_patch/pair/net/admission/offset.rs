//! Position error of a fitted normal offset. All ranges are convex hulls of
//! exact tensor Bernstein coefficients on the same closed parameter rectangle.

use super::super::{Dense, add, interval_dot, less, mul};
use super::{quotient, unit};
use crate::BSplineSurface;
use catallax_numbers::{Decider, Rational, Refusal, Sign};

fn three<T>(mut f: impl FnMut(usize) -> Result<T, Refusal>) -> Result<[T; 3], Refusal> {
    Ok([f(0)?, f(1)?, f(2)?])
}

fn difference(
    a: &Dense,
    b: &Dense,
    c: &Dense,
    d: &Dense,
    dec: &mut Decider,
) -> Result<Dense, Refusal> {
    a.mul(b, dec)?.sub(&c.mul(d, dec)?, dec)
}

fn cross(a: &[Dense; 3], b: &[Dense; 3], dec: &mut Decider) -> Result<[Dense; 3], Refusal> {
    three(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        difference(&a[j], &b[k], &a[k], &b[j], dec)
    })
}

fn range(p: &Dense, dec: &mut Decider) -> Result<[Rational; 2], Refusal> {
    p.offset_bernstein(dec)?.range(dec)
}

fn magnitude([lo, hi]: [Rational; 2], dec: &mut Decider) -> Result<Rational, Refusal> {
    let lo = -lo;
    Ok(if less(&lo, &hi, dec)? { hi } else { lo })
}

fn midpoint(p: &Dense, dec: &mut Decider) -> Result<Rational, Refusal> {
    let half = Rational::from_ratio(1, 2).unwrap();
    let mut value = Rational::zero();
    for i in (0..=p.deg[0]).rev() {
        let mut row = Rational::zero();
        for j in (0..=p.deg[1]).rev() {
            row = add(&mul(&row, &half, dec)?, p.at(i, j), dec)?;
        }
        value = add(&mul(&value, &half, dec)?, &row, dec)?;
    }
    Ok(value)
}

struct CellProof {
    error: Option<Rational>,
    varies: [bool; 2],
}

fn prove_cell(
    bounds: [[&Rational; 2]; 2],
    result: CellProof,
    depth: usize,
    splits_left: &mut usize,
    tolerance: &Rational,
    bound: &mut impl FnMut([[&Rational; 2]; 2], &mut Decider) -> Result<CellProof, Refusal>,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    if *splits_left == 0
        || result.varies == [false; 2]
        || result
            .error
            .as_ref()
            .is_some_and(|error| error <= tolerance || depth >= 3)
    {
        return Ok(result.error);
    }
    *splits_left -= 1;
    let half = Rational::from_ratio(1, 2).unwrap();
    let mid = [
        mul(&add(bounds[0][0], bounds[0][1], dec)?, &half, dec)?,
        mul(&add(bounds[1][0], bounds[1][1], dec)?, &half, dec)?,
    ];
    let mut split = |axis: usize| {
        let mut low = bounds;
        let mut high = bounds;
        low[axis][1] = &mid[axis];
        high[axis][0] = &mid[axis];
        Ok::<_, Refusal>([(low, bound(low, dec)?), (high, bound(high, dec)?)])
    };
    let preferred_axis = match result.varies {
        [true, false] => 0,
        [false, true] => 1,
        _ => depth % 2,
    };
    let preferred = split(preferred_axis)?;
    let score = |children: &[(_, CellProof); 2]| {
        let resolved = children
            .iter()
            .filter(|(_, proof)| proof.error.is_some())
            .count();
        let within = children
            .iter()
            .filter(|(_, proof)| proof.error.as_ref().is_some_and(|error| error <= tolerance))
            .count();
        (within, resolved)
    };
    let preferred_score = score(&preferred);
    let children = if preferred_score.0 == 2 || !result.varies[1 - preferred_axis] {
        preferred
    } else {
        let alternate = split(1 - preferred_axis)?;
        if score(&alternate) > preferred_score {
            alternate
        } else {
            preferred
        }
    };
    let mut maximum = Rational::zero();
    for (child_bounds, child_bound) in children {
        let Some(child) = prove_cell(
            child_bounds,
            child_bound,
            depth + 1,
            splits_left,
            tolerance,
            bound,
            dec,
        )?
        else {
            return Ok(result.error);
        };
        if result.error.is_some() && &child > tolerance {
            return Ok(result.error);
        }
        maximum = maximum.max(child);
    }
    Ok(Some(maximum))
}

fn cell_bound(
    s: &[Dense; 4],
    g: &[Dense; 4],
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<CellProof, Refusal> {
    // D = G - S = A / W. The positive parameter rescaling on this
    // rectangle leaves the direction of the oriented normal unchanged.
    let mut w = s[3].mul(&g[3], dec)?;
    let [w_min, _] = range(&w, dec)?;
    if w_min.sign() != Sign::Positive {
        return Ok(CellProof {
            error: None,
            varies: w.deg.map(|degree| degree != 0),
        });
    }
    let a = three(|i| difference(&g[i], &s[3], &s[i], &g[3], dec))?;
    let mut tangent = |axis| {
        let dw = s[3].derivative(axis, dec)?;
        three(|i| difference(&s[i].derivative(axis, dec)?, &s[3], &s[i], &dw, dec))
    };
    let n = cross(&tangent(0)?, &tangent(1)?, dec)?;
    let n_box = three(|i| range(&n[i], dec))?;
    let a_box = three(|i| range(&a[i], dec))?;
    let [side_lo, side_hi] = interval_dot(&a_box, &n_box, dec)?;
    if (distance.sign() == Sign::Positive && side_lo.sign() != Sign::Positive)
        || (distance.sign() == Sign::Negative && side_hi.sign() != Sign::Negative)
    {
        return Ok(CellProof {
            error: None,
            varies: std::array::from_fn(|axis| {
                a.iter().zip(&n).any(|(a, n)| {
                    !a.c.iter().all(Rational::is_zero)
                        && !n.c.iter().all(Rational::is_zero)
                        && (a.deg[axis] != 0 || n.deg[axis] != 0)
                })
            }),
        });
    }
    let normal_axis = n.iter().position(|p| p.c.iter().any(|x| !x.is_zero()));
    if let Some(axis) = normal_axis
        && n[axis + 1..]
            .iter()
            .all(|p| p.c.iter().all(Rational::is_zero))
    {
        let signed = if n_box[axis][0].sign() == Sign::Positive {
            distance.clone()
        } else {
            -distance
        };
        let mut axial = w.clone();
        for c in &mut axial.c {
            *c = mul(c, &signed, dec)?;
        }
        if axial.sub(&a[axis], dec)?.c.iter().all(Rational::is_zero) {
            // The exact axial displacement leaves only tangential error.
            // Its square also bounds the squared-length residual.
            let [i, j] = [(axis + 1) % 3, (axis + 2) % 3];
            let transverse = add(
                &magnitude(a_box[i].clone(), dec)?,
                &magnitude(a_box[j].clone(), dec)?,
                dec,
            )?;
            let error = quotient(&transverse, &w_min, dec)?;
            let mut varies =
                std::array::from_fn(|k| w.deg[k] != 0 || a[i].deg[k] != 0 || a[j].deg[k] != 0);
            if &error > tolerance {
                let limit = mul(tolerance, &midpoint(&w, dec)?, dec)?;
                if midpoint(&a[i], dec)?.abs() > limit || midpoint(&a[j], dec)?.abs() > limit {
                    // The exact centre already exceeds tolerance, so splitting cannot help.
                    varies = [false; 2];
                }
            }
            return Ok(CellProof {
                error: Some(error),
                varies,
            });
        }
    }
    // A separated component is a lower bound on |N|. With a strict dot
    // product above, at least one component's interval excludes zero.
    let mut n_min = Rational::zero();
    for [lo, hi] in n_box {
        let lower = if lo.sign() == Sign::Positive { lo } else { -hi };
        if less(&n_min, &lower, dec)? {
            n_min = lower;
        }
    }
    // The tangential displacement has length |A x N| / (W |N|).
    // Form the cross products before taking hulls to preserve cancellation.
    let mut transverse = Rational::zero();
    for p in cross(&a, &n, dec)? {
        transverse = add(&transverse, &magnitude(range(&p, dec)?, dec)?, dec)?;
    }
    let t = quotient(&transverse, &mul(&w_min, &n_min, dec)?, dec)?;
    for c in &mut w.c {
        *c = mul(c, distance, dec)?;
    }
    let mut defect = w.mul(&w, dec)?;
    for p in &a {
        defect = defect.sub(&p.mul(p, dec)?, dec)?;
    }
    let e = quotient(
        &magnitude(range(&defect, dec)?, dec)?,
        &mul(&w_min, &w_min, dec)?,
        dec,
    )?;
    // e bounds ||D|² - d²|. For the sign-checked axial length h >= 0,
    // |h - |d|| = |h² - d²| / (h + |d|) <= (e + t²) / |d|.
    let axial = quotient(&add(&e, &mul(&t, &t, dec)?, dec)?, &distance.abs(), dec)?;
    Ok(CellProof {
        error: Some(add(&t, &axial, dec)?),
        varies: [true; 2],
    })
}

impl BSplineSurface {
    /// Bounds `|fit - (self + distance * n)|` over the entire closed fit span,
    /// where `n` follows the source's increasing parameter directions. Its
    /// rectangle must lie in the given source span; homogeneous coefficients
    /// must be rational. `None` means the hulls did not separate a denominator
    /// or prove the requested side, not that the offset folds.
    /// The tolerance guides subdivision when a finite bound needs tightening.
    pub fn normal_offset_span_error(
        &self,
        source_span: [usize; 2],
        fit: &Self,
        fit_span: [usize; 2],
        distance: &Rational,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<Rational>, Refusal> {
        if distance.is_zero() {
            return Err(Refusal::new(
                "shapes.normal-offset-distance",
                "expected a nonzero signed offset",
            ));
        }
        let mut bound = |bounds: [[&Rational; 2]; 2], dec: &mut Decider| {
            let s = unit::from_controls(
                self.degrees(),
                self.span_bezier_controls_on(source_span, bounds, dec)?,
                dec,
            )?;
            let g = unit::from_controls(
                fit.degrees(),
                fit.span_bezier_controls_on(fit_span, bounds, dec)?,
                dec,
            )?;
            cell_bound(&s, &g, distance, tolerance, dec)
        };
        let bounds = fit.span_domain(fit_span)?;
        let result = bound(bounds, dec)?;
        prove_cell(bounds, result, 0, &mut 21, tolerance, &mut bound, dec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn proof_finishes_with_only_the_allowance_for_a_cover() {
        for axis in 0..2 {
            let (proof, work) = with_operation_budget(3500, || {
                let dec = &mut Decider::default();
                let zero = Rational::zero();
                let one = Rational::one();
                let unit = [[&zero, &one]; 2];
                let mut bound = |rect: [[&Rational; 2]; 2], dec: &mut Decider| {
                    dec.charge_work(1000)?;
                    let [lo, hi] = rect[axis];
                    let six = Rational::from_i64(6);
                    let half = Rational::from_ratio(1, 2).unwrap();
                    let middle = &(&six * &((lo - &half) * (hi - &half)))
                        + &Rational::from_ratio(3, 2).unwrap();
                    Ok(CellProof {
                        error: (middle.sign() == Sign::Positive).then(Rational::zero),
                        varies: [true; 2],
                    })
                };
                let root = bound(unit, dec)?;
                prove_cell(unit, root, axis, &mut 21, &zero, &mut bound, dec)
            });
            assert_eq!(proof.unwrap(), Some(Rational::zero()));
            assert!(!work.exhausted);
        }
    }
}
