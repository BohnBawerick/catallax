//! Position error of a fitted normal offset. All ranges are convex hulls of
//! exact tensor Bernstein coefficients on the same closed parameter rectangle.

use super::super::{Dense, Grid, less};
use super::unit;
use crate::BSplineSurface;
use catallax_numbers::{Decider, Rational, Refusal, Sign};

fn three<T>(mut f: impl FnMut(usize) -> Result<T, Refusal>) -> Result<[T; 3], Refusal> {
    Ok([f(0)?, f(1)?, f(2)?])
}

fn product(a: &Dense, b: &Dense, dec: &mut Decider) -> Result<Dense, Refusal> {
    if a.deg == [0; 2] && a.c[0] == Rational::one() {
        return Ok(b.clone());
    }
    if b.deg == [0; 2] && b.c[0] == Rational::one() {
        return Ok(a.clone());
    }
    a.mul(b, dec)
}

fn offset_less(a: &Rational, b: &Rational, dec: &mut Decider) -> Result<bool, Refusal> {
    if a.denominator() == b.denominator() || a.sign() != b.sign() {
        dec.charge_work(1)?;
        Ok(a < b)
    } else {
        less(a, b, dec)
    }
}

fn bounds_of(values: &[Rational], dec: &mut Decider) -> Result<[Rational; 2], Refusal> {
    let mut min = &values[0];
    let mut max = min;
    for value in &values[1..] {
        if offset_less(value, min, dec)? {
            min = value;
        }
        if offset_less(max, value, dec)? {
            max = value;
        }
    }
    Ok([min.clone(), max.clone()])
}

fn side_interval(
    a: &[Dense; 3],
    n: &[[Rational; 2]; 3],
    dec: &mut Decider,
) -> Result<[Rational; 2], Refusal> {
    let mut low = Rational::zero();
    let mut high = Rational::zero();
    for (a, [c, d]) in a.iter().zip(n) {
        if c.is_zero() && d.is_zero() {
            continue;
        }
        let [a, b] = range(a, dec)?;
        let products = [
            dec.exact_mul(&a, c)?,
            dec.exact_mul(&a, d)?,
            dec.exact_mul(&b, c)?,
            dec.exact_mul(&b, d)?,
        ];
        let [lo, hi] = bounds_of(&products, dec)?;
        low = dec.exact_add(&low, &lo)?;
        high = dec.exact_add(&high, &hi)?;
    }
    Ok([low, high])
}

fn difference(
    a: &Dense,
    b: &Dense,
    c: &Dense,
    d: &Dense,
    dec: &mut Decider,
) -> Result<Dense, Refusal> {
    product(a, b, dec)?.sub(&product(c, d, dec)?, dec)
}

fn cross(a: &[Dense; 3], b: &[Dense; 3], dec: &mut Decider) -> Result<[Dense; 3], Refusal> {
    three(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        difference(&a[j], &b[k], &a[k], &b[j], dec)
    })
}

fn range(p: &Dense, dec: &mut Decider) -> Result<[Rational; 2], Refusal> {
    bounds_of(&p.offset_bernstein(dec)?.v, dec)
}

fn magnitude([lo, hi]: [Rational; 2], dec: &mut Decider) -> Result<Rational, Refusal> {
    let lo = -lo;
    Ok(if offset_less(&lo, &hi, dec)? { hi } else { lo })
}

fn midpoint(p: &Dense, dec: &mut Decider) -> Result<Rational, Refusal> {
    let half = Rational::from_ratio(1, 2).unwrap();
    let mut value = Rational::zero();
    for i in (0..=p.deg[0]).rev() {
        let mut row = Rational::zero();
        for j in (0..=p.deg[1]).rev() {
            let product = dec.exact_mul(&row, &half)?;
            row = dec.exact_add(&product, p.at(i, j))?;
        }
        let product = dec.exact_mul(&value, &half)?;
        value = dec.exact_add(&product, &row)?;
    }
    Ok(value)
}

struct CellProof {
    error: Option<Rational>,
    varies: [bool; 2],
}

fn prove_cell<T>(
    cell: T,
    result: CellProof,
    depth: usize,
    splits_left: &mut usize,
    tolerance: &Rational,
    split: &mut impl FnMut(&T, usize, &mut Decider) -> Result<[(T, CellProof); 2], Refusal>,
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
    let preferred_axis = match result.varies {
        [true, false] => 0,
        [false, true] => 1,
        _ => depth % 2,
    };
    let preferred = split(&cell, preferred_axis, dec)?;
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
        let alternate = split(&cell, 1 - preferred_axis, dec)?;
        if score(&alternate) > preferred_score {
            alternate
        } else {
            preferred
        }
    };
    let mut maximum = Rational::zero();
    for (child_cell, child_bound) in children {
        let Some(child) = prove_cell(
            child_cell,
            child_bound,
            depth + 1,
            splits_left,
            tolerance,
            split,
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

fn offset_nets(
    surface: &BSplineSurface,
    span: [usize; 2],
    bounds: [[&Rational; 2]; 2],
    dec: &mut Decider,
) -> Result<[Grid; 4], Refusal> {
    let net = surface.rational_bezier_controls_on(span, bounds, dec)?;
    let mut coefficients = [(); 4].map(|_| Vec::with_capacity(net.len()));
    for point in net {
        for (column, value) in coefficients.iter_mut().zip(point) {
            column.push(value);
        }
    }
    let deg = surface.degrees();
    Ok(coefficients.map(|v| Grid { deg, v }))
}

fn split_net(
    [x, y, z, w]: &[Grid; 4],
    axis: usize,
    dec: &mut Decider,
) -> Result<[[Grid; 4]; 2], Refusal> {
    let [x0, x1] = x.split_offset(axis, dec)?;
    let [y0, y1] = y.split_offset(axis, dec)?;
    let [z0, z1] = z.split_offset(axis, dec)?;
    let [w0, w1] = w.split_offset(axis, dec)?;
    Ok([[x0, y0, z0, w0], [x1, y1, z1, w1]])
}

fn offset_polynomials(
    net: &[Grid; 4],
    dec: &mut Decider,
) -> Result<([Dense; 4], Rational), Refusal> {
    let weights = &net[3].v;
    let mut min_weight = &weights[0];
    for weight in &weights[1..] {
        if weight != min_weight && offset_less(weight, min_weight, dec)? {
            min_weight = weight;
        }
    }
    let min_weight = min_weight.clone();
    Ok((
        unit::from_rational_coefficients(
            net[0].deg,
            net.each_ref().map(|grid| grid.v.clone()),
            dec,
        )?,
        min_weight,
    ))
}

fn cell_bound(
    s: &[Dense; 4],
    g: &[Dense; 4],
    w_min: &Rational,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<CellProof, Refusal> {
    // D = G - S = A / W. The positive parameter rescaling on this
    // rectangle leaves the direction of the oriented normal unchanged.
    let mut w = product(&s[3], &g[3], dec)?;
    let a = three(|i| difference(&g[i], &s[3], &s[i], &g[3], dec))?;
    let mut tangent = |axis| {
        let dw = s[3].derivative(axis, dec)?;
        three(|i| difference(&s[i].derivative(axis, dec)?, &s[3], &s[i], &dw, dec))
    };
    let n = cross(&tangent(0)?, &tangent(1)?, dec)?;
    let n_box = three(|i| range(&n[i], dec))?;
    let [side_lo, side_hi] = side_interval(&a, &n_box, dec)?;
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
            *c = dec.exact_mul(c, &signed)?;
        }
        if axial.sub(&a[axis], dec)?.c.iter().all(Rational::is_zero) {
            // The exact axial displacement leaves only tangential error.
            // Its square also bounds the squared-length residual.
            let [i, j] = [(axis + 1) % 3, (axis + 2) % 3];
            let x = magnitude(range(&a[i], dec)?, dec)?;
            let y = magnitude(range(&a[j], dec)?, dec)?;
            let transverse = dec.exact_add(&x, &y)?;
            let error = dec.exact_div(&transverse, w_min)?;
            let mut varies =
                std::array::from_fn(|k| w.deg[k] != 0 || a[i].deg[k] != 0 || a[j].deg[k] != 0);
            if &error > tolerance {
                let weight = midpoint(&w, dec)?;
                let limit = dec.exact_mul(tolerance, &weight)?;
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
        if offset_less(&n_min, &lower, dec)? {
            n_min = lower;
        }
    }
    // The tangential displacement has length |A x N| / (W |N|).
    // Form the cross products before taking hulls to preserve cancellation.
    let mut transverse = Rational::zero();
    for p in cross(&a, &n, dec)? {
        let bound = magnitude(range(&p, dec)?, dec)?;
        transverse = dec.exact_add(&transverse, &bound)?;
    }
    let denominator = dec.exact_mul(w_min, &n_min)?;
    let t = dec.exact_div(&transverse, &denominator)?;
    for c in &mut w.c {
        *c = dec.exact_mul(c, distance)?;
    }
    let mut defect = product(&w, &w, dec)?;
    for p in &a {
        defect = defect.sub(&product(p, p, dec)?, dec)?;
    }
    let defect = magnitude(range(&defect, dec)?, dec)?;
    let weight_squared = dec.exact_mul(w_min, w_min)?;
    let e = dec.exact_div(&defect, &weight_squared)?;
    // e bounds ||D|² - d²|. For the sign-checked axial length h >= 0,
    // |h - |d|| = |h² - d²| / (h + |d|) <= (e + t²) / |d|.
    let t_squared = dec.exact_mul(&t, &t)?;
    let axial = dec.exact_add(&e, &t_squared)?;
    let axial = dec.exact_div(&axial, &distance.abs())?;
    Ok(CellProof {
        error: Some(dec.exact_add(&t, &axial)?),
        varies: [true; 2],
    })
}

impl BSplineSurface {
    /// Bounds `|fit - (self + distance * n)|` over the entire closed fit span,
    /// where `n` follows the source's increasing parameter directions. Its
    /// rectangle must lie in the given source span; homogeneous coefficients
    /// must be rational. `None` means the hulls did not prove the requested side.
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
        let bound = |[source, fit]: &[[Grid; 4]; 2], dec: &mut Decider| {
            let (s, source_min) = offset_polynomials(source, dec)?;
            let (g, fit_min) = offset_polynomials(fit, dec)?;
            let w_min = dec.exact_mul(&source_min, &fit_min)?;
            cell_bound(&s, &g, &w_min, distance, tolerance, dec)
        };
        let bounds = fit.span_domain(fit_span)?;
        let cell = [
            offset_nets(self, source_span, bounds, dec)?,
            offset_nets(fit, fit_span, bounds, dec)?,
        ];
        let result = bound(&cell, dec)?;
        let mut split = |[source, fit]: &[[Grid; 4]; 2], axis, dec: &mut Decider| {
            let [source_lo, source_hi] = split_net(source, axis, dec)?;
            let [fit_lo, fit_hi] = split_net(fit, axis, dec)?;
            let low = [source_lo, fit_lo];
            let high = [source_hi, fit_hi];
            let low_proof = bound(&low, dec)?;
            let high_proof = bound(&high, dec)?;
            Ok([(low, low_proof), (high, high_proof)])
        };
        prove_cell(cell, result, 0, &mut 21, tolerance, &mut split, dec)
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
                let unit = [(); 2].map(|_| [zero.clone(), one.clone()]);
                let bound =
                    |rect: &[[Rational; 2]; 2], dec: &mut Decider| -> Result<CellProof, Refusal> {
                        dec.charge_work(1000)?;
                        let [lo, hi] = &rect[axis];
                        let six = Rational::from_i64(6);
                        let half = Rational::from_ratio(1, 2).unwrap();
                        let middle = &(&six * &((lo - &half) * (hi - &half)))
                            + &Rational::from_ratio(3, 2).unwrap();
                        Ok(CellProof {
                            error: (middle.sign() == Sign::Positive).then(Rational::zero),
                            varies: [true; 2],
                        })
                    };
                let root = bound(&unit, dec)?;
                let mut split = |rect: &[[Rational; 2]; 2], axis: usize, dec: &mut Decider| {
                    let mut low = rect.clone();
                    let mut high = rect.clone();
                    let sum = dec.exact_add(&rect[axis][0], &rect[axis][1])?;
                    let middle = dec.exact_div(&sum, &Rational::from_i64(2))?;
                    low[axis][1] = middle.clone();
                    high[axis][0] = middle;
                    let low_proof = bound(&low, dec)?;
                    let high_proof = bound(&high, dec)?;
                    Ok([(low, low_proof), (high, high_proof)])
                };
                prove_cell(unit, root, axis, &mut 21, &zero, &mut split, dec)
            });
            assert_eq!(proof.unwrap(), Some(Rational::zero()));
            assert!(!work.exhausted);
        }
    }
}
