use crate::{
    CurveForm, CurveTrace, TracePiece,
    chart::{self, Chart},
    math::*,
    query,
};
use catallax_numbers::{Answer, Answered, Decider, Rational, Real, Refusal, Sign};
use catallax_shapes::binary64::{Knot, Strand};
use catallax_shapes::{BSplineCurve, CurveId, GeomStore, Point3, PointId};

fn ends(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
) -> Result<(Point3, Point3), Refusal> {
    Ok(match (from, to) {
        (Some(a), Some(b)) => (geom.position(a), geom.position(b)),
        (None, None) => {
            let p = geom.curve(c).parameter_origin(geom);
            (p.clone(), p)
        }
        _ => {
            return Err(Refusal::new(
                "intersect.arc-ends",
                "an arc needs both of its ends, or neither for a whole curve",
            ));
        }
    })
}
fn segments(
    charts: &[Chart],
    from: &Point3,
    to: &Point3,
    whole: bool,
    dec: &mut Decider,
) -> Result<Vec<(usize, Real, Real)>, Failure> {
    let (i, a) = chart::locate(charts, from, dec)?;
    let (j, b) = if whole {
        (i, a.clone())
    } else {
        chart::locate(charts, to, dec)?
    };
    let full = whole || sign(&from.minus(to).norm_squared(), dec)? == Sign::Zero;
    if !full && i == j && sign(&(&b - &a), dec)? == Sign::Positive {
        return Ok(vec![(i, a, b)]);
    }
    let mut pieces = vec![];
    if sign(&(&Real::one() - &a), dec)? == Sign::Positive {
        pieces.push((i, a.clone(), Real::one()));
    }
    let mut index = (i + 1) % charts.len();
    while index != j {
        pieces.push((index, Real::zero(), Real::one()));
        index = (index + 1) % charts.len();
    }
    if sign(&b, dec)? == Sign::Positive {
        pieces.push((j, Real::zero(), b));
    }
    Ok(pieces)
}
fn open_ends(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    dec: &mut Decider,
) -> Result<(Point3, Point3), Refusal> {
    // Both come from a model, which may have been read from a broken file.
    let refused = |detail: &'static str| Refusal::new("intersect.open-arc", detail);
    let (Some(a), Some(b)) = (from, to) else {
        return Err(refused("an open curve needs both finite arc endpoints"));
    };
    match query::order(geom, c, a, b, dec) {
        catallax_numbers::Outcome::Proven(catallax_numbers::StrictOrder::Less) => {
            Ok((geom.position(a), geom.position(b)))
        }
        catallax_numbers::Outcome::Proven(_) | catallax_numbers::Outcome::ProvenCoincident(_) => {
            Err(refused(
                "open curve endpoints oppose its natural parameter direction",
            ))
        }
        catallax_numbers::Outcome::NotExact(n) => Err(Refusal::from(n)),
        catallax_numbers::Outcome::Refused(e) => Err(e),
    }
}
/// The parameter of the point of a spline nearest a corner that is off it by no more than
/// `within`, in millimetres, as the corners of a body with tolerances are. The search is in
/// binary64, which holds such a gap.
fn nearest_within(
    curve: &BSplineCurve,
    point: &Point3,
    within: &Rational,
    dec: &mut Decider,
) -> Result<Option<Real>, Refusal> {
    let number = |x: &Real| -> Result<f64, Refusal> {
        Ok(match x.as_rational() {
            Some(q) => q.to_f64_nearest(),
            None => dec.enclose_at(x, 64)?.mid().to_f64_nearest(),
        })
    };
    let target = [number(&point.x)?, number(&point.y)?, number(&point.z)?];
    let mut controls = Vec::with_capacity(curve.controls().len());
    for (p, w) in curve.controls().zip(curve.weights()) {
        let w = number(w)?;
        controls.push([number(&p.x)? * w, number(&p.y)? * w, number(&p.z)? * w, w]);
    }
    let knots = curve.knots().iter().map(Rational::to_f64_nearest);
    let (count, degree) = (controls.len(), curve.degree());
    let Some(strand) = Strand::new(degree, knots.collect(), controls) else {
        return Ok(None);
    };
    let [low, high] = strand.domain();
    let off = |p: [f64; 3]| -> [f64; 3] { std::array::from_fn(|i| p[i] - target[i]) };
    let gap = |t: f64| {
        let d = off(strand.jet(t, Knot::Ends).p);
        d.iter().map(|x| x * x).sum::<f64>()
    };
    let samples = 16 * count;
    dec.charge_work(samples as u64 / 16)?;
    let mut best = low;
    for k in 1..=samples {
        let t = low + (high - low) * k as f64 / samples as f64;
        if gap(t) < gap(best) {
            best = t;
        }
    }
    for _ in 0..32 {
        let jet = strand.jet(best, Knot::Ends);
        let d = off(jet.p);
        let slope: f64 = (0..3).map(|i| d[i] * jet.d[0][i]).sum();
        let size: f64 = (0..3).map(|i| jet.d[0][i] * jet.d[0][i]).sum();
        let next = (best - slope / size).clamp(low, high);
        if size <= 0.0 || size.is_nan() || gap(next) >= gap(best) {
            break;
        }
        best = next;
    }
    let near = gap(best).sqrt() <= within.to_f64_nearest();
    Ok(near
        .then(|| Rational::from_f64_exact(best))
        .flatten()
        .map(Real::from_rational))
}

fn spline_ranges(
    geom: &GeomStore,
    c: CurveId,
    curve: &BSplineCurve,
    from: Option<PointId>,
    to: Option<PointId>,
    within: Option<&Rational>,
    dec: &mut Decider,
) -> Result<Vec<(usize, Real, Real)>, Refusal> {
    let closed = crate::curve_is_closed(geom, c, dec)?;
    let [lo, hi] = curve.domain().map(|q| Real::from_rational(q.clone()));
    let (a, b, whole) = match (from, to) {
        (None, None) if closed => (lo.clone(), hi.clone(), false),
        (Some(a), Some(b)) => {
            let mut parameter = |id: PointId| -> Result<Real, Refusal> {
                let point = geom.position(id);
                if let Some(on) = curve.parameter_on(&point, dec)? {
                    return Ok(on.value().clone());
                }
                if let Some(within) = within
                    && let Some(near) = nearest_within(curve, &point, within, dec)?
                {
                    return Ok(near);
                }
                Ok(query::spline_parameter(curve, &point, dec)?.value().clone())
            };
            let start = parameter(a)?;
            let end = if a == b { start.clone() } else { parameter(b)? };
            let equal = sign(&(&end - &start), dec)? == Sign::Zero;
            if equal && !closed {
                return Err(Refusal::new(
                    "intersect.spline-arc",
                    "open spline arc needs distinct ordered endpoints",
                ));
            }
            (start, end, equal)
        }
        _ => {
            return Err(Refusal::new(
                "intersect.spline-arc",
                "an open spline needs both finite arc endpoints",
            ));
        }
    };
    let order = sign(&(&b - &a), dec)?;
    if !closed && order != Sign::Positive {
        return Err(Refusal::new(
            "intersect.spline-arc",
            "open spline endpoints oppose its natural parameter direction",
        ));
    }
    let mut pieces = Vec::new();
    let mut append = |from: &Real, to: &Real| -> Result<(), Refusal> {
        for (span, interval) in curve.spans() {
            dec.check_deadline()?;
            let lower = Real::from_rational(interval[0].clone());
            let upper = Real::from_rational(interval[1].clone());
            let a = if sign(&(from - &lower), dec)? == Sign::Positive {
                from.clone()
            } else {
                lower
            };
            let b = if sign(&(to - &upper), dec)? == Sign::Negative {
                to.clone()
            } else {
                upper
            };
            if sign(&(&b - &a), dec)? == Sign::Positive {
                pieces.push((span, a, b));
            }
        }
        Ok(())
    };
    if whole || order == Sign::Negative {
        append(&a, &hi)?;
        append(&lo, &b)?;
    } else {
        append(&a, &b)?;
    }
    Ok(pieces)
}
fn middle(a: &Real, b: &Real) -> Real {
    (a + b) / Real::from_i64(2)
}

/// A short rational strictly between two parameters, at their middle or near it.
/// Any place between them serves, so their hardware enclosures choose it and
/// nothing needs a proof. A plain middle, as between ends that mirror one
/// another, is the one number in the middle's box with so short a denominator,
/// so an arc keeps its own symmetry. Any other exact middle would carry both
/// ends' roots into every later question about the point. Only ends too close
/// to tell apart keep it.
fn between(a: &Real, b: &Real) -> Real {
    let exact = middle(a, b);
    let (x, y) = (a.approx(), b.approx());
    let (lo, hi) = if x.hi() < y.lo() {
        (x.hi(), y.lo())
    } else {
        (y.hi(), x.lo())
    };
    let gap = hi - lo;
    if exact.rational_ref().is_some() || !(gap > 0.0 && gap.is_finite()) {
        return exact;
    }
    let near = exact.approx();
    if lo < near.lo()
        && near.hi() < hi
        && let (Some(low), Some(high)) = (
            Rational::from_f64_exact(near.lo()),
            Rational::from_f64_exact(near.hi()),
        )
        && let Some(plain) = Rational::simplest_between(&low, &high)
        && plain.denominator().bit_length() <= 20
    {
        return Real::from(plain);
    }
    let unit = 2.0_f64.powi(gap.log2().floor() as i32 - 2);
    let at = ((lo + gap / 2.0) / unit).round() * unit;
    if lo < at
        && at < hi
        && let Some(at) = Rational::from_f64_exact(at)
    {
        return Real::from(at);
    }
    exact
}

/// The middle of an arc in its own parameter, exactly.
pub(super) fn point(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    dec: &mut Decider,
) -> Answered<Point3> {
    point_by(geom, c, from, to, middle, dec)
}

/// Some interior point of an arc, near its middle and with the plainest
/// parameter there.
pub(super) fn sample(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    dec: &mut Decider,
) -> Answered<Point3> {
    point_by(geom, c, from, to, between, dec)
}

fn point_by(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    choose: fn(&Real, &Real) -> Real,
    dec: &mut Decider,
) -> Answered<Point3> {
    let form = query::form(geom, c, dec)?;
    if let CurveForm::BSpline(curve) = &form {
        let ranges = spline_ranges(geom, c, curve, from, to, None, dec)?;
        let (_, a, b) = ranges.first().ok_or_else(|| {
            Refusal::new(
                "intersect.spline-arc",
                "spline arc has no positive parameter span",
            )
        })?;
        let at = choose(a, b);
        let point = curve.point_at(&at, dec)?;
        curve.place_on_rows(&point, &at, dec);
        return Ok(Answer::exact(point));
    }
    if let CurveForm::PatchPair(branch) = &form {
        let from = from.map(|point| geom.position(point));
        let to = to.map(|point| geom.position(point));
        let pieces = branch.trace_arc(from.as_ref(), to.as_ref(), dec)?;
        return Ok(Answer::exact(pieces[0].point_at(
            &catallax_numbers::Rational::from_ratio(1, 2).expect("nonzero denominator"),
            dec,
        )?));
    }
    if let CurveForm::Line { origin, dir } = &form {
        let (a, b) = open_ends(geom, c, from, to, dec)?;
        let along = |p: &Point3| p.minus(origin).dot(dir) / dir.norm_squared();
        let at = choose(&along(&a), &along(&b));
        let rational = |p: &Point3| p.as_rational().is_some();
        return Ok(Answer::exact(
            if at.rational_ref().is_some() && !(rational(&a) && rational(&b)) {
                origin.plus(&dir.scaled(&at))
            } else {
                midpoint(&a, &b)
            },
        ));
    }
    if matches!(
        form,
        CurveForm::Parabola { .. } | CurveForm::Hyperbola { .. }
    ) {
        let (a, b) = open_ends(geom, c, from, to, dec)?;
        let chart = chart::conic_arc(&form, &a, &b, dec)?;
        return Ok(Answer::exact(
            chart.position(&(Real::one() / Real::from_i64(2))),
        ));
    }
    let charts = query::charts(geom, c, dec).map_err(Refusal::from)?;
    let (a, b) = ends(geom, c, from, to)?;
    let pieces = segments(&charts, &a, &b, from == to, dec).map_err(Refusal::from)?;
    let (i, a, b) = pieces.into_iter().next().expect("nonempty arc");
    Ok(Answer::exact(charts[i].position(&choose(&a, &b))))
}
pub(super) fn trace(
    geom: &GeomStore,
    c: CurveId,
    from: Option<PointId>,
    to: Option<PointId>,
    within: Option<&Rational>,
    dec: &mut Decider,
) -> Answered<CurveTrace> {
    if let Some(trace) = crate::fillet_cut::trace(geom, c, from, to, dec)? {
        return Ok(Answer::exact(trace));
    }
    let form = query::form(geom, c, dec)?;
    if let CurveForm::PatchSection(branch) = &form {
        let from = from.map(|point| geom.position(point));
        let to = to.map(|point| geom.position(point));
        let pieces = branch
            .trace_arc(from.as_ref(), to.as_ref(), dec)?
            .into_iter()
            .map(TracePiece::section)
            .collect();
        return Ok(Answer::exact(CurveTrace { pieces }));
    }
    if let CurveForm::PatchPair(branch) = &form {
        let from = from.map(|point| geom.position(point));
        let to = to.map(|point| geom.position(point));
        let pieces = branch
            .trace_arc(from.as_ref(), to.as_ref(), dec)?
            .into_iter()
            .map(TracePiece::from_patch_pair)
            .collect();
        return Ok(Answer::exact(CurveTrace { pieces }));
    }
    if let CurveForm::BSpline(curve) = &form {
        let ranges = spline_ranges(geom, c, curve, from, to, within, dec)?;
        let mut pieces = Vec::with_capacity(ranges.len());
        for (span, from, to) in ranges {
            pieces.push(TracePiece::spline(curve, span, from, to, dec)?);
        }
        return Ok(Answer::exact(CurveTrace { pieces }));
    }
    if matches!(form, CurveForm::Line { .. }) {
        let (a, b) = open_ends(geom, c, from, to, dec)?;
        return Ok(Answer::exact(CurveTrace {
            pieces: vec![TracePiece::new(chart::segment(&a, &b, dec)?)],
        }));
    }
    if matches!(
        form,
        CurveForm::Parabola { .. } | CurveForm::Hyperbola { .. }
    ) {
        let (a, b) = open_ends(geom, c, from, to, dec)?;
        let chart = chart::conic_arc(&form, &a, &b, dec)?;
        return Ok(Answer::exact(CurveTrace {
            pieces: vec![TracePiece::new(chart.coords)],
        }));
    }
    let charts = query::charts(geom, c, dec).map_err(Refusal::from)?;
    let (a, b) = ends(geom, c, from, to)?;
    let segments = segments(&charts, &a, &b, from == to, dec).map_err(Refusal::from)?;
    let mut pieces = vec![];
    for (i, a, b) in segments {
        pieces.push(TracePiece::new(charts[i].restricted(a, b, dec)?));
    }
    Ok(Answer::exact(CurveTrace { pieces }))
}
