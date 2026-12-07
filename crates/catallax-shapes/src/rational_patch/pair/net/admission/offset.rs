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

fn prove_cell(
    bounds: [[&Rational; 2]; 2],
    result: Option<Rational>,
    depth: usize,
    splits_left: &mut usize,
    tolerance: &Rational,
    bound: &mut impl FnMut([[&Rational; 2]; 2], &mut Decider) -> Result<Option<Rational>, Refusal>,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    if *splits_left == 0
        || result
            .as_ref()
            .is_some_and(|error| error <= tolerance || depth >= 3)
    {
        return Ok(result);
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
    let preferred_axis = depth % 2;
    let preferred = split(preferred_axis)?;
    let alternate = split(1 - preferred_axis)?;
    let score = |children: &[(_, Option<Rational>); 2]| {
        let resolved = children.iter().filter(|(_, error)| error.is_some()).count();
        let within = children
            .iter()
            .filter(|(_, error)| error.as_ref().is_some_and(|error| error <= tolerance))
            .count();
        (within, resolved)
    };
    let children = if score(&alternate) > score(&preferred) {
        alternate
    } else {
        preferred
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
            return Ok(result);
        };
        if result.is_some() && &child > tolerance {
            return Ok(result);
        }
        maximum = maximum.max(child);
    }
    Ok(Some(maximum))
}

fn cell_bound(
    s: &[Dense; 4],
    g: &[Dense; 4],
    distance: &Rational,
    dec: &mut Decider,
) -> Result<Option<Rational>, Refusal> {
    // D = G - S = A / W. The positive parameter rescaling on this
    // rectangle leaves the direction of the oriented normal unchanged.
    let mut w = s[3].mul(&g[3], dec)?;
    let [w_min, _] = range(&w, dec)?;
    if w_min.sign() != Sign::Positive {
        return Ok(None);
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
        return Ok(None);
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
    Ok(Some(add(&t, &axial, dec)?))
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
            cell_bound(&s, &g, distance, dec)
        };
        let bounds = fit.span_domain(fit_span)?;
        let result = bound(bounds, dec)?;
        prove_cell(bounds, result, 0, &mut 21, tolerance, &mut bound, dec)
    }
}
