//! The tolerance that one reading of the edge-gap checker stores.

use super::gap::{self, FaceCopyRef};
use super::*;
use catallax_numbers::Real;

/// Source: rule T4 of the tolerance rules: the stored tolerance is 1.1 times
/// the measured gap plus the measurement error. As a rational, for the one
/// case decided on an exact value.
pub(super) fn margin() -> Rational {
    Rational::from_ratio(11, 10).expect("nonzero")
}

pub(super) fn exact(value: f64) -> Result<Rational, Refusal> {
    Rational::from_f64_exact(value).ok_or_else(|| bad("trim", "an edge gap is not a finite number"))
}

/// A 128-bit upper bound of the gap at one parameter, from the exact
/// definitions. It runs only where a measurement straddles the limit.
pub(super) fn upper_at(
    curve: &Curve,
    surface: &Surface,
    copy: &FaceCopyRef<'_>,
    ends: [&Rational; 2],
    t: &Rational,
    dec: &mut Decider,
) -> Result<Rational, Refusal> {
    let p = curve_at(curve, t, dec)?
        .ok_or_else(|| bad("unsupported", "edge has no parameter evaluator"))?;
    let at: [Real; 2] = match copy {
        FaceCopyRef::Native(copy) => {
            let point = copy.point_at(&Real::from(t.clone()), dec)?;
            [point.x, point.y]
        }
        FaceCopyRef::Linear(uv) => {
            let share = (t - ends[0]) / (ends[1] - ends[0]);
            std::array::from_fn(|axis| {
                Real::from(&uv[0][axis] + &(&share * &(&uv[1][axis] - &uv[0][axis])))
            })
        }
        FaceCopyRef::Projected => foot(surface, &p, dec)?.map(Real::from),
    };
    let q = point(surface, &at, dec)?;
    Ok(distance(&p, &q))
}

/// Where a point near a plane drops onto it, in the plane's parameters.
fn foot(surface: &Surface, point: &[Ball; 3], dec: &Decider) -> Result<[Rational; 2], Refusal> {
    let at = surface
        .parameters_of(point, dec)?
        .ok_or_else(|| bad("trim", "planar curve projection is unresolved"))?;
    Ok(at.each_ref().map(Ball::mid))
}

/// The point of a surface at its parameters, at 128 bits.
pub(super) fn point(
    surface: &Surface,
    uv: &[Real; 2],
    dec: &mut Decider,
) -> Result<[Ball; 3], Refusal> {
    if let Surface::BSpline(SplineSupport::RationalPatch(patch)) = surface {
        let p = patch.point_at(uv, dec)?;
        [&p.x, &p.y, &p.z]
            .map(|q| dec.enclose_budgeted_at(q, BITS))
            .into_iter()
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| unreachable!())
    } else {
        let mut read = |value: &Real| match value.rational_ref() {
            Some(value) => Ok(Ball::from_rational(value, BITS)),
            None => dec.enclose_budgeted_at(value, BITS),
        };
        let (u, v) = (read(&uv[0])?, read(&uv[1])?);
        surface.evaluate(&u, &v, dec)
    }
}

/// The tolerance stored for one reading (decision Q6, section 4.2 steps 7
/// and 8): 1.1 times the reported gap.
///
/// Precision escalates in one case only: the stored tolerance is over the
/// limit, and it would be at or under it if the binary64 rounding error of
/// the measurement were taken off. `enclose` then gives the gap at the
/// reported parameter at 128 bits, and the upper end of that enclosure
/// replaces the binary64 value. What the samples left unresolved stays in the
/// tolerance; a higher precision does not remove it.
pub(super) fn settled(
    found: &gap::GapMeasure,
    limit: &Rational,
    enclose: impl FnOnce() -> Result<Rational, Refusal>,
) -> Result<Rational, Refusal> {
    let stored = exact(found.stored_mm())?;
    let unresolved = exact((found.error_mm - found.noise_mm).max(0.0))?;
    let least = margin() * (exact(found.raw_mm - found.noise_mm)? + unresolved.clone());
    if stored <= *limit || least > *limit {
        return Ok(stored);
    }
    Ok(margin() * (enclose()? + unresolved))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::Rational;

    fn q(text: &str) -> Rational {
        text.parse().expect("a rational")
    }

    fn reading(raw_mm: f64, noise_mm: f64, parameter: f64) -> gap::GapMeasure {
        gap::GapMeasure {
            raw_mm,
            error_mm: noise_mm,
            noise_mm,
            parameter,
            domain_exit: None,
            method: gap::Method::Sampled,
            plan: Vec::new(),
            refinements: Vec::new(),
            evaluations: 0,
            work: 0,
        }
    }

    /// Two readings over a 0.01 mm limit in binary64 and within their rounding error of
    /// it. At 128 bits one is 1e-16 mm under the gap that stores exactly the limit, and
    /// the other 1e-16 mm over.
    #[test]
    fn a_reading_within_rounding_of_the_limit_is_decided_at_higher_precision() {
        let limit = q("0.01");
        let at_limit = q("1/110");
        for (noise, by, over) in [(1e-13, "-1e-16", false), (1e-14, "1e-16", true)] {
            let found = reading(1.0 / 110.0, noise, 0.25);
            assert!(exact(found.stored_mm()).unwrap() > limit);
            let truth = &at_limit + &q(by);
            let value = settled(&found, &limit, || Ok(truth.clone())).unwrap();
            assert_eq!(value, margin() * truth);
            assert_eq!(value > limit, over);
        }
    }

    /// A reading that is over the limit by more than its rounding error is
    /// stored as measured, and one that is under it is too: neither is
    /// enclosed.
    #[test]
    fn a_reading_clear_of_the_limit_is_not_escalated() {
        let limit = q("0.01");
        for raw in [0.005, 0.02] {
            let found = reading(raw, 1e-13, 0.5);
            let value = settled(&found, &limit, || panic!("escalated")).expect("settled");
            assert_eq!(value, exact(found.stored_mm()).expect("finite"));
        }
    }
}
