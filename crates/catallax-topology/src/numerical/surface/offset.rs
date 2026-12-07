use super::*;
use catallax_numbers::{MPoly, UPoly};

/// A fitted spline and its proved whole-face position error bound.
/// This certificate makes no claim about offset regularity or solid topology.
#[derive(Debug)]
pub struct CertifiedSplineOffset {
    net: RationalSplineSurface,
    error_upper_mm: Rational,
}

impl CertifiedSplineOffset {
    /// The fitted net, evaluated in the source's parameters.
    pub fn net(&self) -> &RationalSplineSurface {
        &self.net
    }

    /// Upper bound on the Euclidean position error over the whole source face.
    pub fn error_upper_mm(&self) -> &Rational {
        &self.error_upper_mm
    }
}

fn planar_normal(
    source: &RationalSplineSurface,
    dec: &mut Decider,
) -> Result<Option<RationalPoint>, Refusal> {
    let controls = source.controls();
    let mut direction: Option<RationalPoint> = None;
    let mut normal: Option<RationalPoint> = None;
    for point in &controls[1..] {
        dec.charge_work(1)?;
        let [x, y, z] = &controls[0];
        let delta = [
            dec.exact_sub(&point[0], x)?,
            dec.exact_sub(&point[1], y)?,
            dec.exact_sub(&point[2], z)?,
        ];
        if let Some(normal) = &normal {
            let mut dot = Rational::zero();
            for (a, b) in normal.iter().zip(&delta) {
                let term = dec.exact_mul(a, b)?;
                dot = dec.exact_add(&dot, &term)?;
            }
            if !dot.is_zero() {
                return Ok(None);
            }
        } else if let Some(direction) = &direction {
            let mut cross = [(); 3].map(|_| Rational::zero());
            for (c, value) in cross.iter_mut().enumerate() {
                let j = (c + 1) % 3;
                let k = (c + 2) % 3;
                let left = dec.exact_mul(&direction[j], &delta[k])?;
                let right = dec.exact_mul(&direction[k], &delta[j])?;
                *value = dec.exact_sub(&left, &right)?;
            }
            if cross.iter().any(|c| !c.is_zero()) {
                normal = Some(cross);
            }
        } else if delta.iter().any(|c| !c.is_zero()) {
            direction = Some(delta);
        }
    }
    Ok(normal)
}

fn cubic_planar_direction(
    source: &BSplineSurface,
    axis: usize,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let across = 1 - axis;
    let knots = source.knots();
    let degrees = source.degrees();
    let count = source.control_count();
    for j in degrees[across]..count[across] {
        if knots[across][j] == knots[across][j + 1] {
            continue;
        }
        let mut previous: Option<([MPoly; 3], MPoly)> = None;
        for i in degrees[axis]..count[axis] {
            let lo = &knots[axis][i];
            if lo == &knots[axis][i + 1] {
                continue;
            }
            dec.charge_work(1)?;
            let mut span = [j, j];
            span[axis] = i;
            let [x, y, z, w] = source.rational_span_polynomials(span, dec)?;
            let coords = [x, y, z];
            let dw = w.partial_budgeted(axis, dec)?;
            for coordinate in &coords {
                if dw.is_zero() {
                    if coordinate
                        .terms()
                        .iter()
                        .any(|(m, _)| m.exponents()[axis] > 3)
                    {
                        return Ok(false);
                    }
                } else {
                    let mut derivative = coordinate.clone();
                    for order in 1..=4 {
                        let scaled = dw.scale_budgeted(&Rational::from_i64(order), dec)?;
                        let left = derivative
                            .partial_budgeted(axis, dec)?
                            .mul_budgeted(&w, dec)?;
                        let right = derivative.mul_budgeted(&scaled, dec)?;
                        derivative = left.sub_budgeted(&right, dec)?;
                        if derivative.is_zero() {
                            break;
                        }
                    }
                    if !derivative.is_zero() {
                        return Ok(false);
                    }
                }
            }
            if let Some((left, weight)) = previous {
                for (before, after) in left.iter().zip(&coords) {
                    let left = before.mul_budgeted(&w, dec)?;
                    let right = after.mul_budgeted(&weight, dec)?;
                    let mut difference = left.sub_budgeted(&right, dec)?;
                    for order in 0..3 {
                        if !difference.at_coordinate(axis, lo, dec)?.is_zero() {
                            return Ok(false);
                        }
                        if order < 2 {
                            difference = difference.partial_budgeted(axis, dec)?;
                        }
                    }
                }
            }
            previous = Some((coords, w));
        }
    }
    Ok(true)
}

fn cubic_translation(
    source: &BSplineSurface,
    axis: usize,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let across = 1 - axis;
    let knots = source.knots();
    let degrees = source.degrees();
    let count = source.control_count();
    let mut translations = reserve(count[axis] - degrees[axis], dec)?;
    let mut direction: Option<RationalPoint> = None;
    for j in degrees[across]..count[across] {
        if knots[across][j] == knots[across][j + 1] {
            continue;
        }
        let mut previous: Option<[MPoly; 3]> = None;
        let fixed_across = &knots[across][j];
        let spans = (degrees[axis]..count[axis]).filter(|&i| knots[axis][i] < knots[axis][i + 1]);
        for (index, i) in spans.enumerate() {
            dec.charge_work(1)?;
            let lo = &knots[axis][i];
            let mut span = [j, j];
            span[axis] = i;
            let [x, y, z, w] = source.rational_span_polynomials(span, dec)?;
            let weight = w
                .at_coordinate(across, fixed_across, dec)?
                .to_upoly(axis)
                .unwrap();
            let w_start = w.at_coordinate(axis, lo, dec)?;
            let mut profile = [(); 3].map(|_| MPoly::zero(2));
            let mut quotients = [UPoly::zero(), UPoly::zero(), UPoly::zero()];
            for ((out, quotient), numerator) in
                profile.iter_mut().zip(&mut quotients).zip([x, y, z])
            {
                let slice = numerator.at_coordinate(across, fixed_across, dec)?;
                let Some((p, remainder)) = slice
                    .to_upoly(axis)
                    .unwrap()
                    .div_rem_budgeted(&weight, dec)?
                else {
                    return Ok(false);
                };
                if !remainder.is_zero() || p.degree().is_some_and(|d| d > 3) {
                    return Ok(false);
                }
                let polynomial = MPoly::from_terms(
                    2,
                    p.coefficients()
                        .iter()
                        .enumerate()
                        .map(|(power, c)| {
                            let mut exponents = vec![0; 2];
                            exponents[axis] = power as u32;
                            (exponents, c.clone())
                        })
                        .collect(),
                );
                let shift = polynomial.at_coordinate(axis, lo, dec)?;
                let translation = polynomial.sub_budgeted(&shift, dec)?;
                let left = numerator.mul_budgeted(&w_start, dec)?;
                let start = numerator
                    .at_coordinate(axis, lo, dec)?
                    .mul_budgeted(&w, dec)?;
                let right = translation
                    .mul_budgeted(&w, dec)?
                    .mul_budgeted(&w_start, dec)?;
                if left.sub_budgeted(&start, dec)? != right {
                    return Ok(false);
                }
                *out = polynomial;
                *quotient = p;
            }
            if let Some(left) = previous {
                for (old, new) in left.iter().zip(&profile) {
                    let difference = old.sub_budgeted(new, dec)?;
                    let first = difference.partial_budgeted(axis, dec)?;
                    if !difference.at_coordinate(axis, lo, dec)?.is_zero()
                        || !first.at_coordinate(axis, lo, dec)?.is_zero()
                        || !first
                            .partial_budgeted(axis, dec)?
                            .at_coordinate(axis, lo, dec)?
                            .is_zero()
                    {
                        return Ok(false);
                    }
                }
            }
            for power in 1..=3 {
                let coefficient: RationalPoint = quotients.each_ref().map(|p| {
                    p.coefficients()
                        .get(power)
                        .cloned()
                        .unwrap_or_else(Rational::zero)
                });
                if let Some(reference) = &direction {
                    for c in 0..3 {
                        let next = (c + 1) % 3;
                        let left = dec.exact_mul(&reference[c], &coefficient[next])?;
                        let right = dec.exact_mul(&reference[next], &coefficient[c])?;
                        if left != right {
                            return Ok(false);
                        }
                    }
                } else if coefficient.iter().any(|c| !c.is_zero()) {
                    direction = Some(coefficient);
                }
            }
            let derivatives = [
                profile[0].partial_budgeted(axis, dec)?,
                profile[1].partial_budgeted(axis, dec)?,
                profile[2].partial_budgeted(axis, dec)?,
            ];
            if j == degrees[across] {
                translations.push(derivatives);
            } else if translations[index] != derivatives {
                return Ok(false);
            }
            previous = Some(profile);
        }
    }
    Ok(direction.is_some())
}

fn exact_parameter(
    lo: &Rational,
    hi: &Rational,
    i: usize,
    subdivisions: usize,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    if i == 0 {
        return Ok(lo.clone());
    }
    if i == subdivisions {
        return Ok(hi.clone());
    }
    let width = dec.exact_sub(hi, lo)?;
    let fraction = Rational::from_ratio(i as i64, subdivisions as i64).unwrap();
    let offset = dec.exact_mul(&width, &fraction)?;
    dec.exact_add(lo, &offset)
}

impl SplineSurfaceBody {
    /// Fits a signed offset to the sheet's stated tolerance. Every closed knot
    /// rectangle, including its one-sided boundary values, must certify. Only
    /// the positions are certified: a folded offset need not be a solid wall.
    pub fn certified_offset(
        &self,
        distance_mm: Rational,
        dec: &mut Decider,
    ) -> Result<CertifiedSplineOffset, Refusal> {
        guarded(|| {
            if distance_mm.is_zero() {
                return Err(failure("offset distance must be nonzero"));
            }
            let source = &self.source;
            let carrier = source.to_surface(dec)?;
            let mut workspace = carrier.span_workspace();
            let normal = planar_normal(source, dec)?;
            let mut representable = |axis| {
                if normal.is_some() {
                    cubic_planar_direction(&carrier, axis, dec)
                } else {
                    cubic_translation(&carrier, axis, dec)
                }
            };
            let refine = match [representable(0)?, representable(1)?] {
                [true, false] => [false, true],
                [false, true] => [true, false],
                _ => [true, true],
            };
            let divisions = source.degrees().map(|d| d.div_ceil(3).max(1));
            let mut intervals = [
                offset_intervals_with(source, 0, divisions[0], dec, exact_parameter)?,
                offset_intervals_with(source, 1, divisions[1], dec, exact_parameter)?,
            ];
            let displacement = if let Some(normal) = normal {
                let corner = carrier.domain().map(|axis| axis[0].clone());
                let value = jet(&carrier, &corner, &mut workspace, dec)?;
                let step = offset_displacement(&value, &distance_mm, dec)?;
                let mut step = step.each_ref().map(Ball::mid);
                // A coordinate plane has an exactly representable unit normal.
                if normal.iter().filter(|x| !x.is_zero()).count() == 1 {
                    let axis = normal.iter().position(|x| !x.is_zero()).unwrap();
                    let magnitude = distance_mm.abs();
                    let signed = if step[axis].sign() == Sign::Negative {
                        -magnitude
                    } else {
                        magnitude
                    };
                    step = [Rational::zero(), Rational::zero(), Rational::zero()];
                    step[axis] = signed;
                }
                Some(step)
            } else {
                None
            };
            for _ in 0..14 {
                let [nu, nv] = intervals.each_ref().map(Vec::len);
                if product(nu, nv)? > 2048 {
                    break;
                }
                let net = RationalSplineSurface::bicubic_grid_on_knots(
                    [
                        offset_knots(&intervals[0], dec)?,
                        offset_knots(&intervals[1], dec)?,
                    ],
                    |u, v, dec| {
                        if let Some(step) = &displacement {
                            // Rounding the position before interpolation introduces spurious
                            // high-degree terms along directions already represented exactly.
                            let uv = [u, v];
                            let span = span_at(&carrier, uv);
                            let point = carrier.rational_point_on_span(span, uv, dec)?;
                            Ok([
                                dec.exact_add(&point[0], &step[0])?,
                                dec.exact_add(&point[1], &step[1])?,
                                dec.exact_add(&point[2], &step[2])?,
                            ])
                        } else {
                            let value =
                                jet(&carrier, &[u.clone(), v.clone()], &mut workspace, dec)?;
                            Ok(offset_point(&value, &distance_mm, dec)?
                                .each_ref()
                                .map(Ball::mid))
                        }
                    },
                    dec,
                )?;
                let fit = net.to_surface(dec)?;
                let mut splits = [vec![false; nu], vec![false; nv]];
                let mut maximum = Rational::zero();
                for (i, u) in intervals[0].iter().enumerate() {
                    for (j, v) in intervals[1].iter().enumerate() {
                        // Open clamped cubics with simple internal knots: the
                        // first nonempty knot span in either axis has index 3.
                        match carrier.normal_offset_span_error(
                            [u.source_span, v.source_span],
                            &fit,
                            [3 + i, 3 + j],
                            &distance_mm,
                            &self.body.options.tolerance_mm,
                            dec,
                        )? {
                            Some(bound) if bound <= self.body.options.tolerance_mm => {
                                maximum = maximum.max(bound);
                            }
                            Some(_) => {
                                splits[0][i] = refine[0];
                                splits[1][j] = refine[1];
                            }
                            None => {
                                splits[0][i] = true;
                                splits[1][j] = true;
                            }
                        }
                    }
                }
                if splits.iter().all(|flags| !flags.contains(&true)) {
                    return Ok(CertifiedSplineOffset {
                        net,
                        error_upper_mm: maximum,
                    });
                }
                for (axis, flags) in intervals.iter_mut().zip(splits) {
                    let mut next = reserve(axis.len() + flags.iter().filter(|x| **x).count(), dec)?;
                    for (interval, split) in axis.drain(..).zip(flags) {
                        if split {
                            let [lo, hi] = interval.bounds;
                            let mid = exact_parameter(&lo, &hi, 1, 2, dec)?;
                            for bounds in [[lo, mid.clone()], [mid, hi]] {
                                next.push(OffsetInterval {
                                    source_span: interval.source_span,
                                    bounds,
                                });
                            }
                        } else {
                            next.push(interval);
                        }
                    }
                    *axis = next;
                }
            }
            Err(Refusal::new(
                "surface-body.offset-not-certified",
                "could not prove the whole-face offset tolerance within 14 fits and 2048 cells per fit",
            ))
        })
    }
}
