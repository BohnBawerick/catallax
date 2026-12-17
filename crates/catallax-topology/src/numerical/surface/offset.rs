use super::*;
use catallax_numbers::{Ball, MPoly, UPoly};
use catallax_shapes::{SplineSupport, spline_tools::BicubicGrid};
use std::borrow::Cow;

mod adaptive;

const ADAPTIVE_WORK: u64 = 60_000_000;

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

fn affine_parameters(
    source: &RationalSplineSurface,
    axis: usize,
    dec: &mut Decider,
) -> Result<Vec<Rational>, Refusal> {
    let degree = source.degrees()[axis];
    let count = source.control_count()[axis];
    let knots = source.knots()[axis];
    let [lo, hi] = source.domain()[axis];
    let width = dec.exact_sub(hi, lo)?;
    let degree_value = Rational::from_integer((degree as u64).into());
    let denominator = dec.exact_mul(&width, &degree_value)?;
    dec.reserve_exact_steps(count as u64)?;
    let mut parameters = reserve(count, dec)?;
    parameters.push(Rational::zero());
    let mut sum = Rational::zero();
    for i in 1..count {
        let delta = dec.exact_sub(&knots[i + degree], &knots[i])?;
        sum = dec.exact_add(&sum, &delta)?;
        parameters.push(dec.exact_div(&sum, &denominator)?);
    }
    Ok(parameters)
}

fn affine_directions(
    source: &RationalSplineSurface,
    dec: &mut Decider,
) -> Result<Option<[RationalPoint; 2]>, Refusal> {
    let [du, dv] = source.degrees();
    if du.max(dv) <= 3 {
        return Ok(None);
    }
    let [nu, nv] = source.control_count();
    let controls = source.controls();
    dec.reserve_exact_steps(controls.len() as u64)?;
    let weights = source.weights();
    let origin = &controls[0];
    let mut directions = [[(); 3]; 2].map(|axis| axis.map(|_| Rational::zero()));
    for (direction, endpoint) in directions
        .iter_mut()
        .zip([&controls[(nu - 1) * nv], &controls[nv - 1]])
    {
        for (i, component) in direction.iter_mut().enumerate() {
            *component = dec.exact_sub(&endpoint[i], &origin[i])?;
        }
    }
    let u_parameters = affine_parameters(source, 0, dec)?;
    let v_parameters = affine_parameters(source, 1, dec)?;
    for (u, a) in u_parameters.iter().enumerate() {
        let mut start = [(); 3].map(|_| Rational::zero());
        for (i, component) in start.iter_mut().enumerate() {
            let displacement = dec.exact_mul(&directions[0][i], a)?;
            *component = dec.exact_add(&origin[i], &displacement)?;
        }
        for (v, b) in v_parameters.iter().enumerate() {
            let index = u * nv + v;
            if !dec.exact_eq(&weights[index], &weights[0])? {
                return Ok(None);
            }
            for (i, coordinate) in controls[index].iter().enumerate() {
                let displacement = dec.exact_mul(&directions[1][i], b)?;
                let expected = dec.exact_add(&start[i], &displacement)?;
                if !dec.exact_eq(coordinate, &expected)? {
                    return Ok(None);
                }
            }
        }
    }
    Ok(Some(directions))
}

fn planar_normal(
    source: &RationalSplineSurface,
    dec: &mut Decider,
) -> Result<Option<RationalPoint>, Refusal> {
    let controls = source.controls();
    dec.reserve_exact_steps(controls.len() as u64)?;
    let mut direction: Option<RationalPoint> = None;
    let mut normal: Option<RationalPoint> = None;
    for point in &controls[1..] {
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

fn reserve_classifier_span<'a>(
    polynomials: impl Iterator<Item = &'a MPoly> + Clone,
    weight: &MPoly,
    planar: bool,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    let largest = polynomials
        .clone()
        .map(MPoly::term_count)
        .max()
        .unwrap_or(0) as u64;
    dec.reserve_exact_steps(
        polynomials
            .clone()
            .fold(0u64, |total, p| total.saturating_add(p.term_count() as u64)),
    )?;
    let degree = polynomials
        .clone()
        .filter_map(MPoly::total_degree)
        .max()
        .unwrap_or(0);
    let w = weight.total_degree().unwrap_or(0);
    let output_degree = if planar {
        w.checked_mul(4)
            .and_then(|w| degree.checked_add(w))
            .zip(degree.checked_mul(2))
            .map(|(weighted, seam)| weighted.max(seam))
    } else {
        degree.checked_mul(2).and_then(|d| d.checked_add(3))
    }
    .ok_or_else(|| failure("offset polynomial degree overflows"))?;
    let d = u64::from(output_degree);
    let terms = (d + 1).saturating_mul(d + 2) / 2;
    let limb_work = polynomials
        .map(MPoly::coefficient_limbs)
        .fold(0, u64::saturating_add);
    dec.reserve_exact_steps(
        terms
            .saturating_mul(largest.saturating_add(2))
            .saturating_mul(128)
            .saturating_add(limb_work),
    )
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
        dec.reserve_exact_steps(1)?;
        if dec.exact_eq(&knots[across][j], &knots[across][j + 1])? {
            continue;
        }
        let mut previous: Option<([MPoly; 3], MPoly)> = None;
        for i in degrees[axis]..count[axis] {
            dec.reserve_exact_steps(1)?;
            let lo = &knots[axis][i];
            if dec.exact_eq(lo, &knots[axis][i + 1])? {
                continue;
            }
            let mut span = [j, j];
            span[axis] = i;
            let equations = source.rational_span_polynomials(span, dec)?;
            reserve_classifier_span(
                equations.iter().chain(
                    previous
                        .iter()
                        .flat_map(|(coords, weight)| coords.iter().chain(std::iter::once(weight))),
                ),
                &equations[3],
                true,
                dec,
            )?;
            let [x, y, z, w] = equations;
            let coords = [x, y, z];
            let dw = w.partial_budgeted(axis, dec)?;
            for coordinate in &coords {
                if dw.is_zero() {
                    if coordinate.degree_in(axis).is_some_and(|degree| degree > 3) {
                        return Ok(false);
                    }
                } else {
                    let mut derivative = coordinate.clone_budgeted(dec)?;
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
        dec.reserve_exact_steps(1)?;
        if dec.exact_eq(&knots[across][j], &knots[across][j + 1])? {
            continue;
        }
        let mut previous: Option<[MPoly; 3]> = None;
        let fixed_across = &knots[across][j];
        let mut index = 0;
        for i in degrees[axis]..count[axis] {
            dec.reserve_exact_steps(1)?;
            let lo = &knots[axis][i];
            if dec.exact_eq(lo, &knots[axis][i + 1])? {
                continue;
            }
            let mut span = [j, j];
            span[axis] = i;
            let equations = source.rational_span_polynomials(span, dec)?;
            reserve_classifier_span(
                equations.iter().chain(previous.iter().flatten()),
                &equations[3],
                false,
                dec,
            )?;
            let [x, y, z, w] = equations;
            let weight = w
                .at_coordinate(across, fixed_across, dec)?
                .to_upoly_budgeted(axis, dec)?
                .unwrap();
            let w_start = w.at_coordinate(axis, lo, dec)?;
            let mut profile = [(); 3].map(|_| MPoly::zero(2));
            let mut quotients = [UPoly::zero(), UPoly::zero(), UPoly::zero()];
            for ((out, quotient), numerator) in
                profile.iter_mut().zip(&mut quotients).zip([x, y, z])
            {
                let slice = numerator.at_coordinate(across, fixed_across, dec)?;
                let Some((p, remainder)) = slice
                    .to_upoly_budgeted(axis, dec)?
                    .unwrap()
                    .div_rem_budgeted(&weight, dec)?
                else {
                    return Ok(false);
                };
                if !remainder.is_zero() || p.degree().is_some_and(|d| d > 3) {
                    return Ok(false);
                }
                dec.reserve_rational_copies(p.coefficients())?;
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
                if !left.sub_budgeted(&start, dec)?.eq_budgeted(&right, dec)? {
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
                dec.reserve_rational_copies(
                    quotients.iter().filter_map(|p| p.coefficients().get(power)),
                )?;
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
                        if !dec.exact_eq(&left, &right)? {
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
            } else {
                for (before, after) in translations[index].iter().zip(&derivatives) {
                    if !before.eq_budgeted(after, dec)? {
                        return Ok(false);
                    }
                }
            }
            index += 1;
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
        return dec.exact_clone(lo);
    }
    if i == subdivisions {
        return dec.exact_clone(hi);
    }
    let width = dec.exact_sub(hi, lo)?;
    let fraction = Rational::from_ratio(i as i64, subdivisions as i64).unwrap();
    let offset = dec.exact_mul(&width, &fraction)?;
    dec.exact_add(lo, &offset)
}

fn certified_span_at(
    source: &BSplineSurface,
    uv: [&Rational; 2],
    dec: &mut Decider,
) -> Result<[usize; 2], Refusal> {
    let mut span = [0; 2];
    for axis in 0..2 {
        dec.reserve_exact_steps(1)?;
        span[axis] = if dec.exact_eq(uv[axis], source.domain()[axis][1])? {
            source.control_count()[axis] - 1
        } else {
            dec.exact_knot_upper_bound(source.knots()[axis], uv[axis])? - 1
        };
    }
    Ok(span)
}

fn certified_normal(
    [u, v]: [&RationalPoint; 2],
    dec: &mut Decider,
) -> Result<RationalPoint, Refusal> {
    let mut normal = [(); 3].map(|_| Rational::zero());
    for (axis, component) in normal.iter_mut().enumerate() {
        let j = (axis + 1) % 3;
        let k = (axis + 2) % 3;
        let left = dec.exact_mul(&u[j], &v[k])?;
        let right = dec.exact_mul(&u[k], &v[j])?;
        *component = dec.exact_sub(&left, &right)?;
    }
    Ok(normal)
}

fn certified_squared_length(point: &RationalPoint, dec: &mut Decider) -> Result<Rational, Refusal> {
    let mut squared = Rational::zero();
    for component in point {
        let square = dec.exact_mul(component, component)?;
        squared = dec.exact_add(&squared, &square)?;
    }
    Ok(squared)
}

const ZERO_NORMAL: &str = "surface-body.offset-zero-normal";

fn zero_normal() -> Refusal {
    Refusal::new(ZERO_NORMAL, "surface normal may vanish")
}

fn certified_displacement(
    mut normal: RationalPoint,
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<(RationalPoint, bool), Refusal> {
    let squared = certified_squared_length(&normal, dec)?;
    if squared.is_zero() {
        return Err(zero_normal());
    }
    let exact = dec.exact_rational_sqrt(&squared)?;
    let approximate = exact.is_none();
    let length = if let Some(length) = exact {
        length
    } else {
        let precision = sampling_precision(distance, tolerance, dec);
        let enclosed = dec.exact_ball(&squared, precision)?;
        let length = dec
            .exact_ball_sqrt(&enclosed)?
            .ok_or_else(|| failure("surface normal magnitude is unresolved"))?;
        dec.exact_ball_mid(&length)?
    };
    if length.sign() != Sign::Positive {
        return Err(failure("surface normal magnitude is unresolved"));
    }
    let scale = dec.exact_div(distance, &length)?;
    for component in &mut normal {
        *component = dec.exact_mul(component, &scale)?;
    }
    Ok((normal, approximate))
}

fn sampling_precision(value: &Rational, tolerance: &Rational, dec: &Decider) -> u32 {
    let exponent = |q: &Rational| {
        i128::from(q.numerator().bit_length()) - i128::from(q.denominator().bit_length())
    };
    let needed = (exponent(value) - exponent(tolerance) + 16).max(i128::from(BITS));
    needed.min(i128::from(dec.policy().max_precision_bits)) as u32
}

fn affine_offset(
    source: &RationalSplineSurface,
    directions: [RationalPoint; 2],
    distance: &Rational,
    tolerance: &Rational,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    let normal = certified_normal(directions.each_ref(), dec)?;
    let (step, _) = certified_displacement(normal, distance, tolerance, dec)?;
    let length_squared = certified_squared_length(&step, dec)?;
    let distance_squared = dec.exact_mul(distance, distance)?;
    let residual = dec.exact_sub(&length_squared, &distance_squared)?;
    let residual = if residual.sign() == Sign::Negative {
        dec.exact_sub(&Rational::zero(), &residual)?
    } else {
        residual
    };
    let distance_magnitude = if distance.sign() == Sign::Negative {
        dec.exact_sub(&Rational::zero(), distance)?
    } else {
        dec.exact_clone(distance)?
    };
    let error_upper_mm = dec.exact_div(&residual, &distance_magnitude)?;
    if dec.exact_cmp(&error_upper_mm, tolerance)?.is_gt() {
        return Err(Refusal::new(
            "surface-body.offset-not-certified",
            "could not prove the affine offset within tolerance",
        ));
    }

    let mut origin = step;
    for (coordinate, original) in origin.iter_mut().zip(&source.controls()[0]) {
        *coordinate = dec.exact_add(coordinate, original)?;
    }
    let mut controls = reserve(16, dec)?;
    for u in 0..4 {
        let u = Rational::from_ratio(u, 3).unwrap();
        for v in 0..4 {
            let v = Rational::from_ratio(v, 3).unwrap();
            let mut point = [(); 3].map(|_| Rational::zero());
            for (i, coordinate) in point.iter_mut().enumerate() {
                let along_u = dec.exact_mul(&directions[0][i], &u)?;
                let along_v = dec.exact_mul(&directions[1][i], &v)?;
                let position = dec.exact_add(&origin[i], &along_u)?;
                *coordinate = dec.exact_add(&position, &along_v)?;
            }
            controls.push(point);
        }
    }
    let net = RationalSplineSurface::bicubic_bezier(source.domain(), controls, dec)?;
    Ok(CertifiedSplineOffset {
        net,
        error_upper_mm,
    })
}

/// Significant decimal digits of the net controls [`certified_offset`]
/// returns: fewer than a 17-digit decimal writer keeps, so the written net is
/// the admitted one.
const NET_DIGITS: u32 = 15;

/// `q` rounded to `digits` significant decimal digits.
fn round_decimal(q: &Rational, digits: u32, dec: &mut Decider) -> Result<Rational, Refusal> {
    if q.is_zero() {
        return Ok(Rational::zero());
    }
    let ten = Rational::from_i64(10);
    let mut low = Rational::one();
    for _ in 1..digits {
        low = &low * &ten;
    }
    let high = &low * &ten;
    let mut scaled = q.abs();
    let mut scale = Rational::one();
    while scaled < low {
        dec.charge_work(1)?;
        scaled = &scaled * &ten;
        scale = &scale * &ten;
    }
    while scaled >= high {
        dec.charge_work(1)?;
        scaled = &scaled / &ten;
        scale = &scale / &ten;
    }
    let half = Rational::from_ratio(1, 2).expect("constant");
    let rounded = &Rational::from_integer((&scaled + &half).floor()) / &scale;
    Ok(if q.sign() == Sign::Negative {
        -rounded
    } else {
        rounded
    })
}

/// The shortest decimal within a quarter of the width of the middle of
/// `(lo, hi)`: a split there keeps the net's knots, and so its chart
/// boundaries, writable as they are.
fn decimal_between(lo: &Rational, hi: &Rational, dec: &mut Decider) -> Result<Rational, Refusal> {
    let width = hi - lo;
    let quarter = &width / &Rational::from_i64(4);
    let middle = &(lo + hi) / &Rational::from_i64(2);
    let ten = Rational::from_i64(10);
    let half = Rational::from_ratio(1, 2).expect("constant");
    let mut scale = Rational::one();
    // The step 1/scale is at most a quarter of the width.
    while &Rational::one() / &scale > quarter {
        dec.charge_work(1)?;
        scale = &scale * &ten;
    }
    while &(&Rational::one() / &scale) * &ten <= quarter {
        dec.charge_work(1)?;
        scale = &scale / &ten;
    }
    let rounded = &Rational::from_integer((&(&middle * &scale) + &half).floor()) / &scale;
    Ok(rounded)
}

/// `net` with each control rounded to `digits` significant decimal digits.
fn decimal_net(
    net: RationalSplineSurface,
    digits: u32,
    dec: &mut Decider,
) -> Result<RationalSplineSurface, Refusal> {
    let controls = net
        .controls()
        .iter()
        .map(|point| {
            Ok([
                round_decimal(&point[0], digits, dec)?,
                round_decimal(&point[1], digits, dec)?,
                round_decimal(&point[2], digits, dec)?,
            ])
        })
        .collect::<Result<Vec<_>, Refusal>>()?;
    RationalSplineSurface::new(
        net.degrees(),
        net.knots().map(<[Rational]>::to_vec),
        net.control_count(),
        controls,
        net.weights().to_vec(),
        dec,
    )
}

/// Fits a signed offset of `source` within `tolerance_mm`, as
/// [`SplineSurfaceBody::certified_offset`] does for a sheet, without
/// building the sheet: for a caller that holds only the spline, such as an
/// imported `OFFSET_SURFACE` whose basis is read exactly. The offset is
/// along the unit normal `S_u x S_v`, and the net is evaluated in the
/// source's parameters. Every closed knot rectangle must certify; only the
/// positions are certified. The net's controls are decimals of
/// fifteen significant digits, and the bound holds for them as they are.
pub fn certified_offset(
    source: &RationalSplineSurface,
    distance_mm: Rational,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    certified_offset_using(
        source,
        distance_mm,
        tolerance_mm,
        OffsetStrategy::GlobalThenAdaptive,
        dec,
    )
}

/// Fits an offset with the global strategy only and reports whether the
/// prepared carrier supports an adaptive attempt.
pub fn certified_global_offset(
    source: &RationalSplineSurface,
    distance_mm: Rational,
    tolerance_mm: &Rational,
    adaptive_eligible: &mut bool,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    *adaptive_eligible = false;
    certified_offset_using(
        source,
        distance_mm,
        tolerance_mm,
        OffsetStrategy::Global(Some(adaptive_eligible)),
        dec,
    )
}

/// Tries adaptation after the global fit has already refused the same input.
pub fn certified_adaptive_offset(
    source: &RationalSplineSurface,
    distance_mm: Rational,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    certified_offset_using(
        source,
        distance_mm,
        tolerance_mm,
        OffsetStrategy::Adaptive,
        dec,
    )
}

enum OffsetStrategy<'a> {
    Global(Option<&'a mut bool>),
    GlobalThenAdaptive,
    Adaptive,
}

fn certified_offset_using(
    source: &RationalSplineSurface,
    distance_mm: Rational,
    tolerance_mm: &Rational,
    strategy: OffsetStrategy<'_>,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    guarded(|| {
        if tolerance_mm.sign() != Sign::Positive {
            return Err(failure("offset tolerance must be positive"));
        }
        let source = source.clone().into_clamped(dec)?;
        offset_within(
            &source,
            distance_mm,
            tolerance_mm,
            |dec| Ok(Cow::Owned(source.to_surface(dec)?)),
            Some(NET_DIGITS),
            strategy,
            dec,
        )
    })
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
            offset_within(
                &self.source,
                distance_mm,
                &self.body.options.tolerance_mm,
                |_| {
                    let Surface::BSpline(SplineSupport::RationalPatch(patch)) =
                        &self.body.definition().faces[0].surface
                    else {
                        return Err(failure("sheet has no rational spline carrier"));
                    };
                    Ok(Cow::Borrowed(patch.carrier()))
                },
                None,
                OffsetStrategy::Global(None),
                dec,
            )
        })
    }
}

/// The certified offset of a clamped `source`, with `carrier` its B-spline
/// form, asked for only when the offset is not affine.
fn offset_within<'a>(
    source: &RationalSplineSurface,
    distance_mm: Rational,
    tolerance: &Rational,
    carrier: impl FnOnce(&mut Decider) -> Result<Cow<'a, BSplineSurface>, Refusal>,
    digits: Option<u32>,
    mut strategy: OffsetStrategy<'_>,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    if distance_mm.is_zero() {
        return Err(failure("offset distance must be nonzero"));
    }
    let adaptive_only = matches!(strategy, OffsetStrategy::Adaptive);
    if !adaptive_only && let Some(directions) = affine_directions(source, dec)? {
        return affine_offset(source, directions, &distance_mm, tolerance, dec);
    }
    let carrier = carrier(dec)?;
    let carrier = carrier.as_ref();
    let divisions = source.degrees().map(|d| d.div_ceil(3).max(1));
    let intervals = [
        offset_intervals_with(
            source,
            0,
            divisions[0],
            dec,
            exact_parameter,
            Decider::exact_eq,
        )?,
        offset_intervals_with(
            source,
            1,
            divisions[1],
            dec,
            exact_parameter,
            Decider::exact_eq,
        )?,
    ];
    if product(intervals[0].len(), intervals[1].len())? > 2048 {
        return Err(Refusal::new(
            "surface-body.offset-not-certified",
            "initial offset fit exceeds 2048 cells",
        ));
    }
    let normal = planar_normal(source, dec)?;
    let adaptive_digits = digits.filter(|_| {
        let degrees = source.degrees();
        normal.is_none()
            && degrees.iter().all(|degree| (1..=3).contains(degree))
            && adaptive::fit_kind(degrees, &intervals) != (false, false)
    });
    if let OffsetStrategy::Global(Some(eligible)) = &mut strategy {
        **eligible = adaptive_digits.is_some();
    }
    if !matches!(strategy, OffsetStrategy::Global(_))
        && let Some(decimal_digits) = adaptive_digits
        && catallax_numbers::operation_work_left().is_some_and(|left| left > 0)
    {
        let refusal = if adaptive_only {
            failure("adaptive offset did not certify")
        } else {
            match catallax_numbers::refund_on_refusal(|| {
                global_fit(
                    carrier,
                    intervals.clone(),
                    &distance_mm,
                    tolerance,
                    normal,
                    digits,
                    dec,
                )
            }) {
                Ok(fit) => return Ok(fit),
                Err(refusal) if refusal.code == ZERO_NORMAL => return Err(refusal),
                Err(refusal) => refusal,
            }
        };
        dec.check_deadline()?;
        let fit = catallax_numbers::capped_attempt(|| {
            catallax_numbers::cap_attempt(ADAPTIVE_WORK);
            adaptive::fit(
                source,
                carrier,
                &intervals,
                &distance_mm,
                tolerance,
                decimal_digits,
                dec,
            )
            .and_then(|fit| fit.ok_or_else(|| refusal.clone()))
        });
        if fit.is_err() {
            dec.check_deadline()?;
        }
        return fit.map_err(|_| refusal);
    }
    if adaptive_only {
        return Err(failure(
            "adaptive offset is outside the supported fit conditions",
        ));
    }
    let fit = global_fit(
        carrier,
        intervals,
        &distance_mm,
        tolerance,
        normal,
        digits,
        dec,
    );
    if let OffsetStrategy::Global(Some(eligible)) = strategy
        && fit
            .as_ref()
            .is_err_and(|refusal| refusal.code == ZERO_NORMAL)
    {
        *eligible = false;
    }
    fit
}

fn global_fit(
    carrier: &BSplineSurface,
    mut intervals: [Vec<OffsetInterval>; 2],
    distance_mm: &Rational,
    tolerance: &Rational,
    normal: Option<RationalPoint>,
    digits: Option<u32>,
    dec: &mut Decider,
) -> Result<CertifiedSplineOffset, Refusal> {
    let classify = if normal.is_some() {
        cubic_planar_direction
    } else {
        cubic_translation
    };
    let mut refine = None;
    let displacement = if let Some(normal) = normal {
        let corner = carrier.domain().map(|axis| axis[0]);
        let span = certified_span_at(carrier, corner, dec)?;
        let (_, first) = carrier.rational_first_on_span(span, corner, dec)?;
        let corner_normal = certified_normal(first.each_ref(), dec)?;
        if normal.iter().filter(|x| !x.is_zero()).count() == 1 {
            let axis = normal.iter().position(|x| !x.is_zero()).unwrap();
            let mut step = [(); 3].map(|_| Rational::zero());
            step[axis] = match corner_normal[axis].sign() {
                Sign::Positive => dec.exact_clone(distance_mm)?,
                Sign::Negative => dec.exact_sub(&Rational::zero(), distance_mm)?,
                Sign::Zero => return Err(zero_normal()),
            };
            Some(step)
        } else {
            Some(certified_displacement(corner_normal, distance_mm, tolerance, dec)?.0)
        }
    } else {
        None
    };
    for _ in 0..14 {
        let [nu, nv] = intervals.each_ref().map(Vec::len);
        if product(nu, nv)? > 2048 {
            break;
        }
        let grid = BicubicGrid::prepare(
            [
                offset_knots_with(&intervals[0], dec, |dec, knot| dec.exact_clone(knot))?,
                offset_knots_with(&intervals[1], dec, |dec, knot| dec.exact_clone(knot))?,
            ],
            dec,
        )?;
        let sample =
            |u: &Rational, v: &Rational, dec: &mut Decider| -> Result<RationalPoint, Refusal> {
                let uv = [u, v];
                let span = certified_span_at(carrier, uv, dec)?;
                if let Some(step) = &displacement {
                    // Rounding the position before interpolation introduces spurious
                    // high-degree terms along directions already represented exactly.
                    let point = carrier.rational_point_on_span(span, uv, dec)?;
                    Ok([
                        dec.exact_add(&point[0], &step[0])?,
                        dec.exact_add(&point[1], &step[1])?,
                        dec.exact_add(&point[2], &step[2])?,
                    ])
                } else {
                    let (mut point, first) = carrier.rational_first_on_span(span, uv, dec)?;
                    let normal = certified_normal(first.each_ref(), dec)?;
                    let (step, approximate) =
                        certified_displacement(normal, distance_mm, tolerance, dec)?;
                    for (coordinate, displacement) in point.iter_mut().zip(&step) {
                        *coordinate = if approximate && !displacement.is_zero() {
                            let precision = sampling_precision(displacement, tolerance, dec);
                            let rounded = dec.exact_ball(displacement, precision)?;
                            let rounded = dec.exact_ball_mid(&rounded)?;
                            dec.exact_add(coordinate, &rounded)?
                        } else {
                            dec.exact_add(coordinate, displacement)?
                        };
                    }
                    Ok(point)
                }
            };
        let [u_nodes, v_nodes] = grid.nodes();
        let mut samples = Vec::new();
        samples
            .try_reserve_exact(product(u_nodes.len(), v_nodes.len())?)
            .map_err(|err| failure(err.to_string()))?;
        for u in u_nodes {
            for v in v_nodes {
                samples.push(sample(u, v, dec)?);
            }
        }
        let net = grid.interpolate(samples, dec)?;
        // The bound below is proved for the net as returned, so rounding
        // its controls first costs only the rounding's share of the bound.
        let net = match digits {
            Some(digits) => decimal_net(net, digits, dec)?,
            None => net,
        };
        let fit = net.to_offset_fit(dec)?;
        dec.reserve_exact_steps((nu as u64).saturating_add(nv as u64))?;
        let mut splits = [vec![false; nu], vec![false; nv]];
        let mut maximum = Rational::zero();
        for (i, u) in intervals[0].iter().enumerate() {
            for (j, v) in intervals[1].iter().enumerate() {
                // Open clamped cubics with simple internal knots: the
                // first nonempty knot span in either axis has index 3.
                match fit.normal_offset_span_error(
                    carrier,
                    [u.source_span, v.source_span],
                    [3 + i, 3 + j],
                    distance_mm,
                    tolerance,
                    dec,
                )? {
                    Some(bound) if !dec.exact_cmp(&bound, tolerance)?.is_gt() => {
                        if dec.exact_cmp(&bound, &maximum)?.is_gt() {
                            maximum = bound;
                        }
                    }
                    Some(_) => {
                        let directions = match refine {
                            Some(directions) => directions,
                            None => {
                                let directions = match [
                                    classify(carrier, 0, dec)?,
                                    classify(carrier, 1, dec)?,
                                ] {
                                    [true, false] => [false, true],
                                    [false, true] => [true, false],
                                    _ => [true, true],
                                };
                                refine = Some(directions);
                                directions
                            }
                        };
                        splits[0][i] |= directions[0];
                        splits[1][j] |= directions[1];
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
                    let mid = match digits {
                        Some(_) => decimal_between(&lo, &hi, dec)?,
                        None => exact_parameter(&lo, &hi, 1, 2, dec)?,
                    };
                    for bounds in [[lo, dec.exact_clone(&mid)?], [mid, hi]] {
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
}

/// Refusal code when a normal offset is not proved free of folds.
pub const OFFSET_MAY_FOLD: &str = "surface-body.offset-may-fold";

/// A proof that every signed normal offset of a whole spline face, up to a
/// stated distance, is regular, with an enclosure of the face's fold radius.
/// It is local: two distant parts of the face can still offset onto each
/// other, which solid admission checks separately.
#[derive(Clone, Debug)]
pub struct OffsetRegularity {
    distance_mm: Rational,
    fold_radius_upper_mm: Option<Rational>,
}

impl OffsetRegularity {
    /// The signed distance up to which every offset is proved regular.
    pub fn distance_mm(&self) -> &Rational {
        &self.distance_mm
    }

    /// The fold radius on the offset side, the smallest radius of curvature
    /// of the face towards that side, lies strictly above the first value,
    /// `|distance|`, by the proof. It is at most the second value, the
    /// radius at a knot-span centre, which is `None` when no sampled centre
    /// curves towards that side.
    pub fn fold_radius_mm(&self) -> (Rational, Option<&Rational>) {
        let lower = if self.distance_mm.sign() == Sign::Negative {
            -self.distance_mm.clone()
        } else {
            self.distance_mm.clone()
        };
        (lower, self.fold_radius_upper_mm.as_ref())
    }
}

/// Proves that the signed normal offset of `source` by every distance between
/// 0 and `distance_mm` is regular over every closed knot rectangle,
/// including one-sided values at the knots. The offset follows the unit
/// normal of the increasing u tangent crossed with the v tangent, as
/// [`certified_offset`] does. A rectangle the proof cannot close refuses
/// with [`OFFSET_MAY_FOLD`]: the offset may fold there, or the normal may
/// vanish.
pub fn certify_offset_regularity(
    source: &RationalSplineSurface,
    distance_mm: &Rational,
    dec: &mut Decider,
) -> Result<OffsetRegularity, Refusal> {
    guarded(|| {
        if distance_mm.is_zero() {
            return Err(failure("offset distance must be nonzero"));
        }
        let surface = source.clone().into_clamped(dec)?.to_surface(dec)?;
        let degrees = surface.degrees();
        let count = surface.control_count();
        let knots = surface.knots();
        let positive = distance_mm.sign() == Sign::Positive;
        let half = Rational::from_ratio(1, 2).unwrap();
        let mut upper: Option<Rational> = None;
        for i in degrees[0]..count[0] {
            if !dec.exact_cmp(&knots[0][i], &knots[0][i + 1])?.is_lt() {
                continue;
            }
            for j in degrees[1]..count[1] {
                if !dec.exact_cmp(&knots[1][j], &knots[1][j + 1])?.is_lt() {
                    continue;
                }
                if !surface.normal_offset_span_fold_free([i, j], distance_mm, dec)? {
                    return Err(Refusal::new(
                        OFFSET_MAY_FOLD,
                        format!(
                            "the offset by {distance_mm} mm is not proved free of folds on knot span ({i}, {j})"
                        ),
                    ));
                }
                let mut centre = Vec::with_capacity(2);
                for (axis, index) in [(0, i), (1, j)] {
                    let total = dec.exact_add(&knots[axis][index], &knots[axis][index + 1])?;
                    centre.push(dec.exact_mul(&total, &half)?);
                }
                if let Some(radius) =
                    side_radius(&surface, [&centre[0], &centre[1]], positive, dec)?
                    && upper.as_ref().is_none_or(|least| radius < *least)
                {
                    upper = Some(radius);
                }
            }
        }
        Ok(OffsetRegularity {
            distance_mm: distance_mm.clone(),
            fold_radius_upper_mm: upper,
        })
    })
}

/// An upper bound on the radius of curvature towards the offset side at one
/// point, from an enclosure of the principal curvatures there. `None` when
/// the face does not curve towards that side there, or the enclosure is too
/// wide to say.
fn side_radius(
    surface: &BSplineSurface,
    at: [&Rational; 2],
    positive: bool,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    let ball = |x: &Rational| Ball::from_rational(x, 128);
    let jet = surface.jet(&ball(at[0]), &ball(at[1]), dec)?;
    let dot =
        |a: &[Ball; 3], b: &[Ball; 3]| &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2]);
    let [su, sv] = &jet.first;
    let n = [
        &(&su[1] * &sv[2]) - &(&su[2] * &sv[1]),
        &(&su[2] * &sv[0]) - &(&su[0] * &sv[2]),
        &(&su[0] * &sv[1]) - &(&su[1] * &sv[0]),
    ];
    let Some(length) = dot(&n, &n).sqrt() else {
        return Ok(None);
    };
    let mut form = Vec::with_capacity(3);
    for second in &jet.second {
        let Some(value) = dot(second, &n).checked_div(&length) else {
            return Ok(None);
        };
        form.push(value);
    }
    let (e, f, g) = (dot(su, su), dot(su, sv), dot(sv, sv));
    let two = ball(&Rational::from_i64(2));
    let determinant = &(&e * &g) - &(&f * &f);
    let mean = &(&(&e * &form[2]) + &(&g * &form[0])) - &(&two * &(&f * &form[1]));
    let (Some(mean), Some(gauss)) = (
        mean.checked_div(&(&two * &determinant)),
        (&(&form[0] * &form[2]) - &(&form[1] * &form[1])).checked_div(&determinant),
    ) else {
        return Ok(None);
    };
    let Some(root) = (&(&mean * &mean) - &gauss).sqrt() else {
        return Ok(None);
    };
    // The offset by s folds where 1 - s k vanishes: towards positive s at the
    // largest curvature, towards negative s at the smallest.
    let side = if positive {
        &mean + &root
    } else {
        &root - &mean
    };
    let lowest = side.lo();
    if lowest.sign() != Sign::Positive {
        return Ok(None);
    }
    Ok(Some(dec.exact_div(&Rational::one(), &lowest)?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn classifier_reservation_refuses_large_sparse_input() {
        let polynomial = MPoly::from_terms(
            2,
            (0..=100_000)
                .map(|i| (vec![0, i], Rational::one()))
                .collect(),
        );
        let weight = MPoly::constant(2, Rational::one());
        for planar in [false, true] {
            let (result, _) = with_operation_budget(0, || {
                reserve_classifier_span(
                    [&polynomial, &weight].into_iter(),
                    &weight,
                    planar,
                    &mut Decider::default(),
                )
            });
            assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
        }
    }

    #[test]
    fn classifier_reservation_prices_degree_after_the_term_scan() {
        let weight = MPoly::constant(2, Rational::one());
        for exponent in [vec![257, 0], vec![0, 257]] {
            let polynomial = MPoly::from_terms(
                2,
                vec![(vec![0; 2], Rational::one()), (exponent, Rational::one())],
            );
            for planar in [false, true] {
                let reserve = |limit| {
                    with_operation_budget(limit, || {
                        reserve_classifier_span(
                            [&polynomial, &weight].into_iter(),
                            &weight,
                            planar,
                            &mut Decider::default(),
                        )
                    })
                };
                let (result, work) = reserve(16_384);
                assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
                assert_eq!(work.used, 5);
                reserve(100_000_000).0.unwrap();
            }
        }
    }

    #[test]
    fn classifiers_reserve_work_after_extracting_affine_span() {
        let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        let controls =
            [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0]].map(|point| point.map(Rational::from_i64));
        let source = RationalSplineSurface::new(
            [1; 2],
            [knots.clone(), knots],
            [2; 2],
            controls.to_vec(),
            vec![Rational::one(); 4],
            &Decider::default(),
        )
        .unwrap()
        .to_surface(&mut Decider::default())
        .unwrap();
        let (equations, extraction) = with_operation_budget(100_000, || {
            source.rational_span_polynomials([1; 2], &mut Decider::default())
        });
        assert_eq!(
            equations.unwrap(),
            [
                MPoly::var(2, 0),
                MPoly::var(2, 1),
                MPoly::zero(2),
                MPoly::constant(2, Rational::one()),
            ]
        );
        for axis in 0..2 {
            for planar in [false, true] {
                let classify = || {
                    let mut dec = Decider::default();
                    if planar {
                        cubic_planar_direction(&source, axis, &mut dec)
                    } else {
                        cubic_translation(&source, axis, &mut dec)
                    }
                };
                let (result, _) = with_operation_budget(extraction.used + 1024, classify);
                assert_eq!(result.unwrap_err().code, "numbers.operation-budget");
                let (result, _) = with_operation_budget(100_000, classify);
                assert!(result.unwrap());
            }
        }
    }

    #[test]
    fn irrational_offset_sampling_resolves_requested_tolerance() {
        let tolerance = Rational::one().mul_pow2(-166);
        let normal = [0, -1, 1].map(Rational::from_i64);
        let (sample, approximate) = certified_displacement(
            normal,
            &Rational::one(),
            &tolerance,
            &mut Decider::default(),
        )
        .unwrap();
        assert!(approximate);
        assert!(sample[0].is_zero());
        assert_eq!(sample[1], -&sample[2]);
        assert!(sample[2].sign() == Sign::Positive);

        let length_squared = &Rational::from_i64(2) * &(&sample[2] * &sample[2]);
        let lower = &Rational::one() - &tolerance;
        let upper = &Rational::one() + &tolerance;
        assert!((&lower * &lower..=&upper * &upper).contains(&length_squared));
    }
}
