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
        let delta: RationalPoint = std::array::from_fn(|c| &point[c] - &controls[0][c]);
        if let Some(normal) = &normal {
            let dot = (0..3).fold(Rational::zero(), |sum, c| &sum + &(&normal[c] * &delta[c]));
            if !dot.is_zero() {
                return Ok(None);
            }
        } else if let Some(direction) = &direction {
            let cross: RationalPoint = std::array::from_fn(|c| {
                let j = (c + 1) % 3;
                let k = (c + 2) % 3;
                &(&direction[j] * &delta[k]) - &(&direction[k] * &delta[j])
            });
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
            let [Some(x), Some(y), Some(z), Some(w)] = source
                .span_polynomials(span, dec)?
                .each_ref()
                .map(|p| p.as_rational())
            else {
                return Ok(false);
            };
            let coords = [x, y, z];
            let dw = w.partial(axis);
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
                        derivative = &(&derivative.partial(axis) * &w)
                            - &(&derivative * &dw.scale(&Rational::from_i64(order)));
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
                let knot = MPoly::constant(2, lo.clone());
                for (before, after) in left.iter().zip(&coords) {
                    let mut difference = &(before * &w) - &(after * &weight);
                    for order in 0..3 {
                        if !difference.substitute(axis, &knot).is_zero() {
                            return Ok(false);
                        }
                        if order < 2 {
                            difference = difference.partial(axis);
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
        let mut previous: Option<[UPoly; 3]> = None;
        let fixed_across = MPoly::constant(2, knots[across][j].clone());
        let spans = (degrees[axis]..count[axis]).filter(|&i| knots[axis][i] < knots[axis][i + 1]);
        for (index, i) in spans.enumerate() {
            dec.charge_work(1)?;
            let lo = &knots[axis][i];
            let mut span = [j, j];
            span[axis] = i;
            let [Some(x), Some(y), Some(z), Some(w)] = source
                .span_polynomials(span, dec)?
                .each_ref()
                .map(|p| p.as_rational())
            else {
                return Ok(false);
            };
            let fixed_along = MPoly::constant(2, lo.clone());
            let weight = w.substitute(across, &fixed_across).to_upoly(axis).unwrap();
            let w_start = w.substitute(axis, &fixed_along);
            let mut profile = [UPoly::zero(), UPoly::zero(), UPoly::zero()];
            for (out, numerator) in profile.iter_mut().zip([x, y, z]) {
                let slice = numerator.substitute(across, &fixed_across);
                let Some((p, remainder)) = slice.to_upoly(axis).unwrap().div_rem(&weight) else {
                    return Ok(false);
                };
                if !remainder.is_zero() || p.degree().is_some_and(|d| d > 3) {
                    return Ok(false);
                }
                let shift = &p - &UPoly::constant(p.eval(lo));
                let translation = MPoly::from_terms(
                    2,
                    shift
                        .coefficients()
                        .iter()
                        .enumerate()
                        .map(|(power, c)| {
                            let mut exponents = vec![0; 2];
                            exponents[axis] = power as u32;
                            (exponents, c.clone())
                        })
                        .collect(),
                );
                if &(&numerator * &w_start) - &(&numerator.substitute(axis, &fixed_along) * &w)
                    != &(&translation * &w) * &w_start
                {
                    return Ok(false);
                }
                *out = p;
            }
            if let Some(left) = previous {
                for (old, new) in left.iter().zip(&profile) {
                    let difference = old - new;
                    let first = difference.derivative();
                    if !difference.eval(lo).is_zero()
                        || !first.eval(lo).is_zero()
                        || !first.derivative().eval(lo).is_zero()
                    {
                        return Ok(false);
                    }
                }
            }
            for power in 1..=3 {
                let coefficient: RationalPoint = profile.each_ref().map(|p| {
                    p.coefficients()
                        .get(power)
                        .cloned()
                        .unwrap_or_else(Rational::zero)
                });
                if let Some(reference) = &direction {
                    if (0..3).any(|c| {
                        let next = (c + 1) % 3;
                        &reference[c] * &coefficient[next] != &reference[next] * &coefficient[c]
                    }) {
                        return Ok(false);
                    }
                } else if coefficient.iter().any(|c| !c.is_zero()) {
                    direction = Some(coefficient);
                }
            }
            let derivatives = profile.each_ref().map(UPoly::derivative);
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
                offset_intervals(source, 0, divisions[0], dec)?,
                offset_intervals(source, 1, divisions[1], dec)?,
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
                            let point = source.point_at(u, v, dec)?;
                            Ok(std::array::from_fn(|a| &point[a] + &step[a]))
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
                            let mid = parameter(&lo, &hi, 1, 2);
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
