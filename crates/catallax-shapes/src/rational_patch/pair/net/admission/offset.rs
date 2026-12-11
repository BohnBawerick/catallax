//! Position error of a fitted normal offset. All ranges use convex hulls
//! of tensor Bernstein coefficients on the same closed rectangle.

mod interval;

use super::super::{Dense, Grid};
use super::unit;
use crate::{
    BSplineSurface, OffsetFit,
    bspline::{Net, OffsetCoefficient},
};
use catallax_numbers::{Decider, Rational, Refusal, Sign};

fn three<T>(mut f: impl FnMut(usize) -> Result<T, Refusal>) -> Result<[T; 3], Refusal> {
    Ok([f(0)?, f(1)?, f(2)?])
}

fn product(a: &Dense, b: &Dense, dec: &mut Decider) -> Result<Dense, Refusal> {
    if a.deg == [0; 2] && a.c[0] == Rational::one() {
        dec.reserve_exact_steps(b.c.len() as u64)?;
        dec.reserve_rational_copies(&b.c)?;
        return Ok(b.clone());
    }
    if b.deg == [0; 2] && b.c[0] == Rational::one() {
        dec.reserve_exact_steps(a.c.len() as u64)?;
        dec.reserve_rational_copies(&a.c)?;
        return Ok(a.clone());
    }
    a.mul_with(b, true, dec)
}

fn bounds_of(values: &[Rational], dec: &mut Decider) -> Result<[Rational; 2], Refusal> {
    let mut min = &values[0];
    let mut max = min;
    for value in &values[1..] {
        if dec.exact_cmp(value, min)?.is_lt() {
            min = value;
        }
        if dec.exact_cmp(max, value)?.is_lt() {
            max = value;
        }
    }
    Ok([dec.exact_clone(min)?, dec.exact_clone(max)?])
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
    product(a, b, dec)?.sub_offset(&product(c, d, dec)?, dec)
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

fn absolute(value: Rational, dec: &mut Decider) -> Result<Rational, Refusal> {
    if value.sign() == Sign::Negative {
        dec.exact_sub(&Rational::zero(), &value)
    } else {
        Ok(value)
    }
}

fn magnitude([lo, hi]: [Rational; 2], dec: &mut Decider) -> Result<Rational, Refusal> {
    let lo = dec.exact_sub(&Rational::zero(), &lo)?;
    Ok(if dec.exact_cmp(&lo, &hi)?.is_lt() {
        hi
    } else {
        lo
    })
}

fn constant_ratio_magnitude(
    n: &Dense,
    w: &Dense,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    if n.deg == [0; 2] && n.c[0].is_zero() {
        return Ok(Some(Rational::zero()));
    }
    if n.deg != w.deg {
        return Ok(None);
    }
    // The constant term of W is the positive weight at the cell origin.
    let ratio = dec.exact_div(&n.c[0], &w.c[0])?;
    for (numerator, weight) in n.c.iter().zip(&w.c).skip(1) {
        dec.charge_traversal(1)?;
        let scaled = dec.exact_mul(weight, &ratio)?;
        if !dec.exact_eq(numerator, &scaled)? {
            return Ok(None);
        }
    }
    Ok(Some(absolute(ratio, dec)?))
}

fn midpoint(p: &Dense, dec: &mut Decider) -> Result<Rational, Refusal> {
    dec.reserve_exact_steps(p.c.len() as u64)?;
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

/// For a fit on the correct side of the source, test the actual error at
/// the centre before spending work on a bound over the whole cell.
fn misses_at_midpoint(
    a: &[Dense; 3],
    n: &[Dense; 3],
    w: &Dense,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let w = midpoint(w, dec)?;
    let d = dec.exact_mul(distance, &w)?;
    let t = dec.exact_mul(tolerance, &w)?;
    let d2 = dec.exact_mul(&d, &d)?;
    let t2 = dec.exact_mul(&t, &t)?;
    let mut residual = dec.exact_sub(&d2, &t2)?;
    let mut dot = Rational::zero();
    let mut normal_squared = Rational::zero();
    for (a, n) in a.iter().zip(n) {
        let a = midpoint(a, dec)?;
        let n = midpoint(n, dec)?;
        let a2 = dec.exact_mul(&a, &a)?;
        residual = dec.exact_add(&residual, &a2)?;
        let an = dec.exact_mul(&a, &n)?;
        dot = dec.exact_add(&dot, &an)?;
        let n2 = dec.exact_mul(&n, &n)?;
        normal_squared = dec.exact_add(&normal_squared, &n2)?;
    }
    if residual.sign() != Sign::Positive {
        return Ok(false);
    }
    // A = W (G − S). Both sides of R |N| > 2 d W (A · N) are positive,
    // where R = |A|² + d²W² − t²W². Squaring preserves the strict test.
    let projected = dec.exact_mul(&d, &dot)?;
    let projected = dec.exact_add(&projected, &projected)?;
    let residual2 = dec.exact_mul(&residual, &residual)?;
    let lhs = dec.exact_mul(&residual2, &normal_squared)?;
    let rhs = dec.exact_mul(&projected, &projected)?;
    Ok(dec.exact_cmp(&lhs, &rhs)?.is_gt())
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
    if *splits_left == 0 || result.varies == [false; 2] {
        return Ok(result.error);
    }
    if let Some(error) = &result.error
        && (depth >= 3 || !dec.exact_cmp(error, tolerance)?.is_gt())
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
    let score = |children: &[(_, CellProof); 2], dec: &mut Decider| {
        let mut within = 0;
        let mut resolved = 0;
        for (_, proof) in children {
            if let Some(error) = &proof.error {
                resolved += 1;
                within += usize::from(!dec.exact_cmp(error, tolerance)?.is_gt());
            }
        }
        Ok::<_, Refusal>((within, resolved))
    };
    let preferred_score = score(&preferred, dec)?;
    let (children, score) = if preferred_score.0 == 2 || !result.varies[1 - preferred_axis] {
        (preferred, preferred_score)
    } else {
        let alternate = split(&cell, 1 - preferred_axis, dec)?;
        let alternate_score = score(&alternate, dec)?;
        if alternate_score > preferred_score {
            (alternate, alternate_score)
        } else {
            (preferred, preferred_score)
        }
    };
    if score.0 == 2 {
        let [(_, low), (_, high)] = children;
        let low = low.error.unwrap();
        let high = high.error.unwrap();
        return Ok(Some(if dec.exact_cmp(&low, &high)?.is_lt() {
            high
        } else {
            low
        }));
    }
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
        if result.error.is_some() && dec.exact_cmp(&child, tolerance)?.is_gt() {
            return Ok(result.error);
        }
        if dec.exact_cmp(&child, &maximum)?.is_gt() {
            maximum = child;
        }
    }
    Ok(Some(maximum))
}

fn offset_nets<const N: usize>(
    surface: &Net<[impl OffsetCoefficient; N]>,
    span: [usize; 2],
    bounds: [[&Rational; 2]; 2],
    dec: &mut Decider,
) -> Result<[Grid; N], Refusal> {
    let net = surface.rational_bezier_controls_on(span, bounds, dec)?;
    dec.reserve_exact_steps((N as u64).saturating_mul(net.len() as u64))?;
    let mut coefficients = [(); N].map(|_| Vec::with_capacity(net.len()));
    for point in net {
        for (column, value) in coefficients.iter_mut().zip(point) {
            column.push(value);
        }
    }
    let deg = surface.degrees;
    Ok(coefficients.map(|v| Grid { deg, v }))
}

fn split_net<const N: usize>(
    net: &[Grid; N],
    axis: usize,
    dec: &mut Decider,
) -> Result<[[Grid; N]; 2], Refusal> {
    let mut children = [(); 2].map(|_| {
        [(); N].map(|_| Grid {
            deg: [0; 2],
            v: Vec::new(),
        })
    });
    for (index, grid) in net.iter().enumerate() {
        let [low, high] = grid.split_offset(axis, dec)?;
        children[0][index] = low;
        children[1][index] = high;
    }
    Ok(children)
}

fn offset_polynomials<const N: usize>(
    net: &[Grid; N],
    dec: &mut Decider,
) -> Result<[Dense; N], Refusal> {
    dec.reserve_exact_steps(net.iter().map(|grid| grid.v.len() as u64).sum())?;
    dec.reserve_rational_copies(net.iter().flat_map(|grid| &grid.v))?;
    unit::from_rational_coefficients(net[0].deg, net.each_ref().map(|grid| grid.v.clone()), dec)
}

fn elevate_weights(grid: &Grid, axis: usize, dec: &mut Decider) -> Result<Grid, Refusal> {
    let mut deg = grid.deg;
    deg[axis] += 1;
    let degree = deg[axis];
    let mut v = Dense::offset_zero(deg, dec)?.c;
    let denominator = Rational::from_integer((degree as u64).into());
    let one = Rational::one();
    for i in 0..=degree {
        let alpha = dec.exact_div(&Rational::from_integer((i as u64).into()), &denominator)?;
        let beta = dec.exact_sub(&one, &alpha)?;
        for j in 0..=deg[1 - axis] {
            let at = |i, stride| {
                if axis == 0 {
                    i * stride + j
                } else {
                    j * stride + i
                }
            };
            v[at(i, deg[1] + 1)] = if i == 0 {
                dec.exact_clone(&grid.v[at(0, grid.deg[1] + 1)])?
            } else if i == degree {
                dec.exact_clone(&grid.v[at(i - 1, grid.deg[1] + 1)])?
            } else {
                let left = dec.exact_mul(&alpha, &grid.v[at(i - 1, grid.deg[1] + 1)])?;
                let right = dec.exact_mul(&beta, &grid.v[at(i, grid.deg[1] + 1)])?;
                dec.exact_add(&left, &right)?
            };
        }
    }
    Ok(Grid { deg, v })
}

fn source_weight_min(weights: &Grid, dec: &mut Decider) -> Result<Rational, Refusal> {
    let stride = weights.deg[1] + 1;
    dec.reserve_exact_steps(weights.v.len() as u64)?;
    let mut varies = [false; 2];
    for (index, coefficient) in weights.v.iter().enumerate() {
        if !varies[0] && index >= stride {
            dec.charge_traversal(1)?;
            varies[0] = !dec.exact_eq(coefficient, &weights.v[index - stride])?;
        }
        if !varies[1] && index % stride != 0 {
            dec.charge_traversal(1)?;
            varies[1] = !dec.exact_eq(coefficient, &weights.v[index - 1])?;
        }
        if varies == [true; 2] {
            break;
        }
    }
    let mut elevated = None;
    for (axis, varies) in varies.into_iter().enumerate() {
        if varies {
            for _ in 0..3 {
                elevated = Some(elevate_weights(
                    elevated.as_ref().unwrap_or(weights),
                    axis,
                    dec,
                )?);
            }
        }
    }
    let Some(elevated) = elevated else {
        return dec.exact_clone(&weights.v[0]);
    };
    dec.reserve_exact_steps(elevated.v.len() as u64)?;
    let mut minimum = &elevated.v[0];
    for value in &elevated.v[1..] {
        if dec.exact_cmp(value, minimum)?.is_lt() {
            minimum = value;
        }
    }
    dec.exact_clone(minimum)
}

fn cell_bound(
    s: &[Dense; 4],
    g: &[Dense; 3],
    w_min: &Rational,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<CellProof, Refusal> {
    // D = G - S = A / W. The positive parameter rescaling on this
    // rectangle leaves the direction of the oriented normal unchanged.
    let w = &s[3];
    let a = three(|i| product(&g[i], w, dec)?.sub_offset(&s[i], dec))?;
    let mut tangent = |axis| {
        let dw = s[3].derivative_with(axis, true, dec)?;
        three(|i| {
            difference(
                &s[i].derivative_with(axis, true, dec)?,
                &s[3],
                &s[i],
                &dw,
                dec,
            )
        })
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
            dec.exact_clone(distance)?
        } else {
            dec.exact_sub(&Rational::zero(), distance)?
        };
        let mut axial = Dense::offset_zero(w.deg, dec)?;
        for (target, c) in axial.c.iter_mut().zip(&w.c) {
            *target = dec.exact_mul(c, &signed)?;
        }
        if axial
            .sub_offset(&a[axis], dec)?
            .c
            .iter()
            .all(Rational::is_zero)
        {
            // The exact axial displacement leaves only tangential error.
            // Its square also bounds the squared-length residual.
            let [i, j] = [(axis + 1) % 3, (axis + 2) % 3];
            let x = magnitude(range(&a[i], dec)?, dec)?;
            let y = magnitude(range(&a[j], dec)?, dec)?;
            let transverse = dec.exact_add(&x, &y)?;
            let error = dec.exact_div(&transverse, w_min)?;
            let mut varies =
                std::array::from_fn(|k| w.deg[k] != 0 || a[i].deg[k] != 0 || a[j].deg[k] != 0);
            if dec.exact_cmp(&error, tolerance)?.is_gt() {
                if w.deg != [0; 2]
                    && let Some(x) = constant_ratio_magnitude(&a[i], w, dec)?
                    && let Some(y) = constant_ratio_magnitude(&a[j], w, dec)?
                {
                    return Ok(CellProof {
                        error: Some(dec.exact_add(&x, &y)?),
                        varies: [false; 2],
                    });
                }
                let weight = midpoint(w, dec)?;
                let limit = dec.exact_mul(tolerance, &weight)?;
                let x = absolute(midpoint(&a[i], dec)?, dec)?;
                let y = absolute(midpoint(&a[j], dec)?, dec)?;
                if dec.exact_cmp(&x, &limit)?.is_gt() || dec.exact_cmp(&y, &limit)?.is_gt() {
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
    if misses_at_midpoint(&a, &n, w, distance, tolerance, dec)? {
        // Subdivision cannot certify this fit. Return a cheap upper bound
        // so the caller can refine the fit instead of the proof.
        let mut upper = Rational::zero();
        for coordinate in &a {
            let coordinate = magnitude(range(coordinate, dec)?, dec)?;
            upper = dec.exact_add(&upper, &coordinate)?;
        }
        let upper = dec.exact_div(&upper, w_min)?;
        let distance = absolute(dec.exact_clone(distance)?, dec)?;
        return Ok(CellProof {
            error: Some(dec.exact_add(&upper, &distance)?),
            varies: [false; 2],
        });
    }
    // A separated component is a lower bound on |N|. With a strict dot
    // product above, at least one component's interval excludes zero.
    let mut n_min = Rational::zero();
    for [lo, hi] in n_box {
        let lower = if lo.sign() == Sign::Positive {
            lo
        } else {
            dec.exact_sub(&Rational::zero(), &hi)?
        };
        if dec.exact_cmp(&n_min, &lower)?.is_lt() {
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
    let mut scaled = Dense::offset_zero(w.deg, dec)?;
    for (value, c) in scaled.c.iter_mut().zip(&w.c) {
        *value = dec.exact_mul(c, distance)?;
    }
    let mut defect = product(&scaled, &scaled, dec)?;
    for p in &a {
        defect = defect.sub_offset(&product(p, p, dec)?, dec)?;
    }
    let defect = magnitude(range(&defect, dec)?, dec)?;
    let weight_squared = dec.exact_mul(w_min, w_min)?;
    let e = dec.exact_div(&defect, &weight_squared)?;
    // e bounds ||D|² - d²|. For the sign-checked axial length h >= 0,
    // |h - |d|| = |h² - d²| / (h + |d|) <= (e + t²) / |d|.
    let t_squared = dec.exact_mul(&t, &t)?;
    let axial = dec.exact_add(&e, &t_squared)?;
    let magnitude = if distance.sign() == Sign::Negative {
        dec.exact_sub(&Rational::zero(), distance)?
    } else {
        dec.exact_clone(distance)?
    };
    let axial = dec.exact_div(&axial, &magnitude)?;
    Ok(CellProof {
        error: Some(dec.exact_add(&t, &axial)?),
        varies: [true; 2],
    })
}

impl OffsetFit {
    /// Bounds `|fit - (source + distance * n)|` over the entire closed fit span,
    /// where `n` is the unit normal from the source's u tangent crossed with
    /// its v tangent. The fit rectangle must lie inside the selected source
    /// span, whose homogeneous coefficients must be rational.
    /// Subdivision can tighten the bound without changing the fit.
    /// A returned bound can exceed tolerance. `Ok(None)` means the fit failed
    /// a tolerance witness or the proof could not resolve the whole rectangle.
    /// Zero distance returns `shapes.normal-offset-distance`.
    pub fn normal_offset_span_error(
        &self,
        source: &BSplineSurface,
        source_span: [usize; 2],
        fit_span: [usize; 2],
        distance: &Rational,
        tolerance: &Rational,
        dec: &mut Decider,
    ) -> Result<Option<Rational>, Refusal> {
        source.value_net().normal_offset_span_error(
            source_span,
            &self.0,
            fit_span,
            distance,
            tolerance,
            dec,
        )
    }
}

impl Net {
    fn normal_offset_span_error(
        &self,
        source_span: [usize; 2],
        fit: &Net<[Rational; 3]>,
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
        let bound = |(source, fit): &([Grid; 4], [Grid; 3]), dec: &mut Decider| {
            let s = offset_polynomials(source, dec)?;
            let g = offset_polynomials(fit, dec)?;
            let w_min = source_weight_min(&source[3], dec)?;
            cell_bound(&s, &g, &w_min, distance, tolerance, dec)
        };
        let bounds = fit.span_domain_budgeted(fit_span, dec)?;
        let cell = (
            offset_nets(self, source_span, bounds, dec)?,
            offset_nets(fit, fit_span, bounds, dec)?,
        );
        match interval::prove(&cell.0, &cell.1, distance, tolerance, dec)? {
            interval::Span::Within(bound) => return Ok(Some(bound)),
            interval::Span::Outside => return Ok(None),
            interval::Span::Unresolved => {}
        }
        let result = bound(&cell, dec)?;
        let mut split = |(source, fit): &([Grid; 4], [Grid; 3]), axis, dec: &mut Decider| {
            let [source_lo, source_hi] = split_net(source, axis, dec)?;
            let [fit_lo, fit_hi] = split_net(fit, axis, dec)?;
            let low = (source_lo, fit_lo);
            let high = (source_hi, fit_hi);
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
    use crate::work_test::first_allowance;
    use catallax_numbers::{BudgetPolicy, with_operation_budget};

    #[test]
    fn source_weight_min_charges_both_directional_checks() {
        let side = 8;
        let weights = Grid {
            deg: [side - 1; 2],
            v: vec![Rational::one(); side * side],
        };
        let adjacent_pairs = 2 * side * (side - 1);
        let allowance = (side * side + 1 + adjacent_pairs) as u64;
        let check = |limit| {
            with_operation_budget(limit, || {
                source_weight_min(&weights, &mut Decider::default())
            })
        };
        assert_eq!(
            check(allowance - 1).0.unwrap_err().code,
            "numbers.operation-budget"
        );
        let (minimum, work) = check(allowance);
        assert_eq!(minimum.unwrap(), Rational::one());
        assert_eq!(work.used, allowance);
    }

    #[test]
    fn source_weight_min_uses_the_elevated_unreduced_weights() {
        let one = Rational::one();
        let sixth = Rational::from_ratio(1, 6).unwrap();
        for deg in [[3, 0], [0, 3]] {
            let weights = Grid {
                deg,
                v: vec![one.clone(), sixth.clone(), sixth.clone(), one.clone()],
            };
            assert_eq!(
                source_weight_min(&weights, &mut Decider::default()).unwrap(),
                Rational::from_ratio(1, 4).unwrap()
            );
        }
    }

    #[test]
    fn source_weight_min_skips_repeated_weight_slices() {
        let one = Rational::one();
        let sixth = Rational::from_ratio(1, 6).unwrap();
        let profile = [one.clone(), sixth.clone(), sixth, one];
        for axis in 0..2 {
            let mut deg = [7; 2];
            deg[axis] = 3;
            let v = (0..=deg[0])
                .flat_map(|u| (0..=deg[1]).map(move |v| [u, v][axis]))
                .map(|i| profile[i].clone())
                .collect();
            let mut dec = Decider::new(BudgetPolicy {
                max_work: 64,
                ..BudgetPolicy::default()
            });
            assert_eq!(
                source_weight_min(&Grid { deg, v }, &mut dec).unwrap(),
                Rational::from_ratio(1, 4).unwrap()
            );
        }
    }

    #[test]
    fn sparse_offset_polynomials_pay_for_dense_work_on_both_axes() {
        for axis in 0..2 {
            let mut degree = [0; 2];
            degree[axis] = 257;
            let mut power = Dense::zero(degree);
            power.c[257] = Rational::one();
            let zero = Dense::zero([0; 2]);
            let square = |limit| {
                with_operation_budget(limit, || product(&power, &power, &mut Decider::default())).0
            };
            let difference = |limit| {
                with_operation_budget(limit, || power.sub_offset(&zero, &mut Decider::default())).0
            };
            let bernstein = |limit| {
                with_operation_budget(limit, || power.offset_bernstein(&mut Decider::default())).0
            };
            let square_limit = first_allowance(|limit| square(limit).is_ok());
            let difference_limit = first_allowance(|limit| difference(limit).is_ok());
            let bernstein_limit = first_allowance(|limit| bernstein(limit).is_ok());
            let input_slots = power.c.len() as u64;
            let square_slots = 2 * degree[axis] as u64 + 1;
            assert!(square_limit >= 2 * input_slots + square_slots);
            assert!(difference_limit > input_slots);
            assert!(bernstein_limit >= 2 * input_slots);
            assert_eq!(
                square(square_limit - 1).err().unwrap().code,
                "numbers.operation-budget"
            );
            assert_eq!(
                difference(difference_limit - 1).err().unwrap().code,
                "numbers.operation-budget"
            );
            assert_eq!(
                bernstein(bernstein_limit - 1).unwrap_err().code,
                "numbers.operation-budget"
            );
            assert!(bernstein_limit < 3 * power.c.len() as u64);

            let square = square(square_limit).unwrap();
            assert_eq!(square.deg[axis], 514);
            assert_eq!(square.c.len(), 515);
            assert!(square.c[..514].iter().all(Rational::is_zero));
            assert_eq!(square.c[514], Rational::one());
            assert_eq!(difference(difference_limit).unwrap().c, power.c);
            let coefficients = bernstein(bernstein_limit).unwrap().v;
            assert_eq!(coefficients.len(), 258);
            assert!(coefficients[..257].iter().all(Rational::is_zero));
            assert_eq!(coefficients[257], Rational::one());
        }
    }

    #[test]
    fn offset_bernstein_converts_a_linear_term_in_a_high_degree_basis() {
        for axis in 0..2 {
            let mut degree = [0; 2];
            degree[axis] = 65;
            let mut power = Dense::zero(degree);
            power.c[1] = Rational::one();
            power.c[65] = Rational::one();
            let grid = power.offset_bernstein(&mut Decider::default()).unwrap();
            for (i, value) in grid.v.iter().enumerate() {
                let expected = if i == 65 {
                    Rational::from_i64(2)
                } else {
                    Rational::from_ratio(i as i64, 65).unwrap()
                };
                assert_eq!(value, &expected);
            }
        }
    }

    #[test]
    fn offset_bernstein_skips_unused_lower_powers() {
        for axis in 0..2 {
            let mut degree = [0; 2];
            degree[axis] = 62;
            let mut power = Dense::zero(degree);
            power.c[61] = Rational::from_i64(62);
            power.c[62] = Rational::from_i64(63);
            let convert = |limit| {
                with_operation_budget(limit, || power.offset_bernstein(&mut Decider::default())).0
            };
            let allowance = first_allowance(|limit| convert(limit).is_ok());
            let input_slots = power.c.len() as u64;
            assert!((2 * input_slots..12 * input_slots).contains(&allowance));
            let grid = convert(allowance).unwrap();
            assert!(grid.v[..61].iter().all(Rational::is_zero));
            assert_eq!(grid.v[61], Rational::one());
            assert_eq!(grid.v[62], Rational::from_i64(125));
        }
    }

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

    #[test]
    fn completed_split_does_not_compare_wide_bounds_again() {
        let lower = Rational::one().mul_pow2(8192);
        let tolerance = &lower + &Rational::one();
        for bounds in [[&lower, &tolerance], [&tolerance, &lower]] {
            for (complete_axis, allowance) in [(0, 390), (1, 520)] {
                let (bound, work) = with_operation_budget(allowance, || {
                    prove_cell(
                        (),
                        CellProof {
                            error: None,
                            varies: [true; 2],
                        },
                        0,
                        &mut 2,
                        &tolerance,
                        &mut |_, axis, _| {
                            Ok(std::array::from_fn(|i| {
                                (
                                    (),
                                    CellProof {
                                        error: (i == 0 || axis == complete_axis)
                                            .then(|| bounds[i].clone()),
                                        varies: [true; 2],
                                    },
                                )
                            }))
                        },
                        &mut Decider::default(),
                    )
                });
                assert_eq!(bound.unwrap(), Some(tolerance.clone()));
                assert_eq!(work.used, allowance);
            }
        }
    }
}
