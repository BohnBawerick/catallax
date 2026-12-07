use super::*;

/// A fitted spline and the generating law against which its error was proved.
/// This certificate makes no claim about offset regularity or solid topology.
#[derive(Debug)]
pub struct CertifiedSplineOffset<'a> {
    source: &'a RationalSplineSurface,
    distance_mm: Rational,
    net: RationalSplineSurface,
    error_upper_mm: Rational,
}

impl CertifiedSplineOffset<'_> {
    /// The source, with its original orientation and parameter domain.
    pub fn source(&self) -> &RationalSplineSurface {
        self.source
    }

    /// Signed distance along the source's oriented unit normal, in millimetres.
    pub fn distance_mm(&self) -> &Rational {
        &self.distance_mm
    }

    /// The fitted net, evaluated in the source's parameters.
    pub fn net(&self) -> &RationalSplineSurface {
        &self.net
    }

    /// Upper bound on the Euclidean position error over the whole source face.
    pub fn error_upper_mm(&self) -> &Rational {
        &self.error_upper_mm
    }
}

fn cubic_translation(
    source: &RationalSplineSurface,
    axis: usize,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let count = source.control_count();
    let stride = [count[1], 1];
    let across = 1 - axis;
    let degree = source.degrees()[axis];
    let knots = source.knots()[axis];
    let controls = source.controls();
    let weights = source.weights();
    let last = (count[axis] - 1) * stride[axis];
    let displacement: RationalPoint = std::array::from_fn(|c| &controls[last][c] - &controls[0][c]);
    let Some(component) = displacement.iter().position(|d| !d.is_zero()) else {
        return Ok(false);
    };
    let width = &knots[count[axis]] - &knots[degree];
    let scaled_width = &width * &Rational::from_i64(degree as i64);
    for i in 1..count[axis] {
        let knot_step = &knots[i + degree] - &knots[i];
        let step: RationalPoint = std::array::from_fn(|c| {
            &controls[i * stride[axis]][c] - &controls[(i - 1) * stride[axis]][c]
        });
        if degree <= 3 {
            let along = &step[component];
            let direction = &displacement[component];
            if (!along.is_zero() && along.sign() != direction.sign())
                || (0..3).any(|c| &step[c] * direction != &displacement[c] * along)
            {
                return Ok(false);
            }
        } else if (0..3).any(|c| &step[c] * &scaled_width != &displacement[c] * &knot_step) {
            return Ok(false);
        }
        for j in 0..count[across] {
            dec.charge_work(13)?;
            let index = i * stride[axis] + j * stride[across];
            let prev = index - stride[axis];
            if weights[index] != weights[prev]
                || (0..3).any(|c| &controls[index][c] - &controls[prev][c] != step[c])
            {
                return Ok(false);
            }
        }
    }
    let interior = &knots[degree + 1..count[axis]];
    if interior.is_empty()
        || degree > 3
        || (degree == 3 && interior.windows(2).all(|k| k[0] < k[1]))
    {
        return Ok(true);
    }
    let mut profile = reserve(count[axis], dec)?;
    for i in 0..count[axis] {
        profile.push([
            controls[i * stride[axis]][component].clone(),
            Rational::zero(),
            Rational::zero(),
        ]);
    }
    let profile = RationalSplineCurve::new(
        degree,
        knots.to_vec(),
        profile,
        vec![Rational::one(); count[axis]],
        dec,
    )?
    .to_curve(dec)?;
    let mut previous: Option<catallax_numbers::UPoly> = None;
    for (span, [lo, _]) in profile.spans() {
        dec.charge_work(1)?;
        let poly = profile.span_polynomials(span, dec)?[0]
            .as_rational()
            .and_then(|p| p.to_upoly(0))
            .ok_or_else(|| failure("expected a rational translation profile"))?;
        if let Some(left) = previous {
            let difference = &left - &poly;
            let first = difference.derivative();
            if !difference.eval(lo).is_zero()
                || !first.eval(lo).is_zero()
                || !first.derivative().eval(lo).is_zero()
            {
                return Ok(false);
            }
        }
        previous = Some(poly);
    }
    Ok(true)
}

impl SplineSurfaceBody {
    /// Fits a signed offset to the sheet's stated tolerance. Every closed knot
    /// rectangle, including its one-sided boundary values, must certify. Only
    /// the positions are certified: a folded offset need not be a solid wall.
    pub fn certified_offset(
        &self,
        distance_mm: Rational,
        dec: &mut Decider,
    ) -> Result<CertifiedSplineOffset<'_>, Refusal> {
        guarded(|| {
            if distance_mm.is_zero() {
                return Err(failure("offset distance must be nonzero"));
            }
            let source = &self.source;
            let carrier = source.to_surface(dec)?;
            let mut workspace = carrier.span_workspace();
            let refine = match [
                cubic_translation(source, 0, dec)?,
                cubic_translation(source, 1, dec)?,
            ] {
                [true, false] => [false, true],
                [false, true] => [true, false],
                _ => [true, true],
            };
            let divisions = source.degrees().map(|d| d.div_ceil(3).max(1));
            let mut intervals = [
                offset_intervals(source, 0, divisions[0], dec)?,
                offset_intervals(source, 1, divisions[1], dec)?,
            ];
            for _ in 0..14 {
                let [nu, nv] = intervals.each_ref().map(Vec::len);
                if product(nu, nv)? > 2048 {
                    break;
                }
                let net = offset_candidate(
                    &carrier,
                    &distance_mm,
                    &intervals,
                    &mut workspace,
                    true,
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
                        source,
                        distance_mm,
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
