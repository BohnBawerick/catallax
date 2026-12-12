//! A complete circular cut of a single biquadratic Bezier patch, after the
//! cell search reaches its allowance. No tracer samples enter this proof.

use super::*;
use catallax_numbers::{
    Rational, cap_attempt, capped_attempt, operation_budget_active, with_operation_budget,
};
use catallax_shapes::{Plane, Point3, Vector3};

const CIRCLE_WORK: u64 = 32_000;

fn decline() -> Refusal {
    Refusal::new(
        "intersect.rational-patch-section",
        "no interior circular cut proved",
    )
}

pub(super) fn prove(
    plane: &Plane,
    patch: &RationalPatch,
    swap: bool,
    dec: &mut Decider,
) -> Option<CurveForm> {
    let net = patch.carrier();
    if net.degrees() != [2, 2] || net.control_count() != [3, 3] {
        return None;
    }
    let attempt = || {
        cap_attempt(CIRCLE_WORK);
        for (retained, full) in patch
            .domain()
            .iter()
            .flatten()
            .zip(net.domain().into_iter().flatten())
        {
            dec.charge_work(retained.limbs().saturating_add(full.limbs()))?;
            if !dec.exact_eq(retained, full)? {
                return Err(decline());
            }
        }
        let weight = net.weights()[0].rational_ref().ok_or_else(decline)?;
        for other in net.weights() {
            let other = other.rational_ref().ok_or_else(decline)?;
            dec.charge_work(weight.limbs().saturating_add(other.limbs()))?;
            if !dec.exact_eq(weight, other)? {
                return Err(decline());
            }
        }
        circle(net.controls(), plane, swap, dec)
    };
    if operation_budget_active() {
        return capped_attempt(attempt).ok();
    }
    // Standalone calls can share plans with metered calls. Give a cold
    // standalone proof the same limit, without replacing a caller's budget.
    let (circle, work) = with_operation_budget(CIRCLE_WORK, attempt);
    if work.exhausted { None } else { circle.ok() }
}

fn dot(a: [&Rational; 3], b: [&Rational; 3], dec: &mut Decider) -> Result<Rational, Refusal> {
    let mut sum = Rational::zero();
    for (x, y) in a.into_iter().zip(b) {
        let product = dec.exact_mul(x, y)?;
        sum = dec.exact_add(&sum, &product)?;
    }
    Ok(sum)
}

/// In normalized parameters -1 <= s,t <= 1 the net must be exactly
/// V + A s + B t + H (s² + t²). The quadratic Bernstein coefficients
/// of s are [-1,0,1], and those of s² are [1,-1,1].
fn coefficients(
    points: &[Point3],
    axis: usize,
    dec: &mut Decider,
) -> Result<[Rational; 4], Refusal> {
    let read = |i: usize, j: usize, dec: &mut Decider| -> Result<&Rational, Refusal> {
        let p = &points[3 * i + j];
        let q = [&p.x, &p.y, &p.z][axis]
            .rational_ref()
            .ok_or_else(decline)?;
        dec.charge_work(q.limbs())?;
        Ok(q)
    };
    let corner = read(0, 0, dec)?;
    let two = Rational::from_i64(2);
    let end = read(2, 0, dec)?;
    let width = dec.exact_sub(end, corner)?;
    let a = dec.exact_div(&width, &two)?;
    let end = read(0, 2, dec)?;
    let width = dec.exact_sub(end, corner)?;
    let b = dec.exact_div(&width, &two)?;
    let along = dec.exact_add(corner, &a)?;
    let mid = read(1, 0, dec)?;
    let twice_h = dec.exact_sub(&along, mid)?;
    let across = dec.exact_add(corner, &b)?;
    let mid = read(0, 1, dec)?;
    let other = dec.exact_sub(&across, mid)?;
    if !dec.exact_eq(&twice_h, &other)? {
        return Err(decline());
    }
    // The two central second differences agree; exclude every mixed term.
    for j in 1..3 {
        let edge = read(0, j, dec)?;
        let shift = dec.exact_sub(edge, corner)?;
        for i in 1..3 {
            let edge = read(i, 0, dec)?;
            let expected = dec.exact_add(edge, &shift)?;
            let actual = read(i, j, dec)?;
            if !dec.exact_eq(&expected, actual)? {
                return Err(decline());
            }
        }
    }
    let diagonal = dec.exact_add(&along, &b)?;
    Ok([
        dec.exact_sub(&diagonal, &twice_h)?,
        a,
        b,
        dec.exact_div(&twice_h, &two)?,
    ])
}

fn circle(
    points: &[Point3],
    plane: &Plane,
    swap: bool,
    dec: &mut Decider,
) -> Result<CurveForm, Refusal> {
    let [vx, ax, bx, hx] = coefficients(points, 0, dec)?;
    let [vy, ay, by, hy] = coefficients(points, 1, dec)?;
    let [vz, az, bz, hz] = coefficients(points, 2, dec)?;
    let (v, a, b, h) = ([vx, vy, vz], [ax, ay, az], [bx, by, bz], [hx, hy, hz]);
    let n = plane.normal.rational_components().ok_or_else(decline)?;
    let origin = plane.origin.rational_components().ok_or_else(decline)?;
    for q in n.into_iter().chain(origin) {
        dec.charge_work(q.limbs())?;
    }
    if !dot(a.each_ref(), n, dec)?.is_zero()
        || !dot(b.each_ref(), n, dec)?.is_zero()
        || !dot(a.each_ref(), b.each_ref(), dec)?.is_zero()
    {
        return Err(decline());
    }
    let a2 = dot(a.each_ref(), a.each_ref(), dec)?;
    let b2 = dot(b.each_ref(), b.each_ref(), dec)?;
    let nh = dot(n, h.each_ref(), dec)?;
    if a2.is_zero() || !dec.exact_eq(&a2, &b2)? || nh.is_zero() {
        return Err(decline());
    }
    let offset = dot(origin, n, dec)?;
    let vertex = dot(v.each_ref(), n, dec)?;
    let offset = dec.exact_sub(&offset, &vertex)?;
    let level = dec.exact_div(&offset, &nh)?;
    // The complete zero set is s²+t²=level. Strict bounds exclude a point,
    // clipping and contact with the patch border without a square root.
    if level.sign() != Sign::Positive || !dec.exact_cmp(&level, &Rational::one())?.is_lt() {
        return Err(decline());
    }
    let radius_sq = dec.exact_mul(&a2, &level)?;
    let mut center = v;
    for (c, h) in center.iter_mut().zip(&h) {
        let shift = dec.exact_mul(h, &level)?;
        *c = dec.exact_add(c, &shift)?;
    }
    // With the plane first, n × (P_s × P_t) = 2(n·H)(t A - s B).
    let reverse = (nh.sign() == Sign::Positive) != swap;
    let normal = |i, j, dec: &mut Decider| {
        let x = dec.exact_mul(&a[i], &b[j])?;
        let y = dec.exact_mul(&a[j], &b[i])?;
        if reverse {
            dec.exact_sub(&y, &x)
        } else {
            dec.exact_sub(&x, &y)
        }
    };
    let normal = [normal(1, 2, dec)?, normal(2, 0, dec)?, normal(0, 1, dec)?];
    // Reserve for the copies and binary64 enclosures in Real::from_rational.
    for q in center.iter().chain(&normal).chain(&a).chain([&radius_sq]) {
        dec.charge_work(q.limbs().saturating_mul(16))?;
    }
    let [cx, cy, cz] = center.map(Real::from_rational);
    let [nx, ny, nz] = normal.map(Real::from_rational);
    let [ax, ay, az] = a.map(Real::from_rational);
    Ok(CurveForm::Circle {
        center: Point3::new(cx, cy, cz),
        normal: Vector3::new(nx, ny, nz),
        radius_sq: radius_sq.into(),
        ref_dir: Vector3::new(ax, ay, az),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Component, SurfacePair, curve_form, intersect_surfaces};
    use catallax_shapes::{BSplineSurface, GeomStore};

    fn patch(height: impl Fn(i64, i64, i64) -> i64, dec: &mut Decider) -> RationalPatch {
        let basis = [(-1, 1), (0, -1), (1, 1)];
        let points = basis
            .into_iter()
            .flat_map(|(x, xx)| {
                basis.map(|(y, yy)| {
                    Point3::new(
                        Real::from_i64(x),
                        Real::from_i64(y),
                        Real::from_i64(height(x, y, xx + yy)),
                    )
                })
            })
            .collect();
        let knots = [0, 0, 0, 1, 1, 1].map(Rational::from_i64).to_vec();
        let net = BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            points,
            vec![Real::one(); 9],
            dec,
        )
        .unwrap();
        RationalPatch::new(net, dec).unwrap()
    }

    fn plane(height: Rational) -> Plane {
        Plane {
            origin: Point3::new(Real::zero(), Real::zero(), height.into()),
            normal: Vector3::new(Real::zero(), Real::zero(), Real::one()),
            ref_dir: Vector3::new(Real::one(), Real::zero(), Real::zero()),
        }
    }

    #[test]
    fn whole_span_refusal_spends_no_work_on_a_circle() {
        let mut dec = Decider::default();
        let patch = patch(|_, _, _| 0, &mut dec);
        let cut = SectionSurface::Plane(plane(Rational::zero()));
        let (result, work) = with_operation_budget(1_000_000, || {
            super::super::section(&cut, &patch, false, &mut dec)
        });
        assert_eq!(
            result.unwrap_err().detail,
            "the cutting surface contains an entire finite patch span"
        );
        assert_eq!(work.refunded, 0);
    }

    #[test]
    fn standalone_tiny_circle_is_exact_without_a_cached_plan() {
        let mut geom = GeomStore::new();
        let mut dec = Decider::default();
        let patch = patch(|_, _, z| z, &mut dec);
        let level = Rational::from_ratio(1, 1_000_000_000_000).unwrap();
        let plane = geom.add_surface(Surface::Plane(plane(level.clone())));
        let patch = geom.add_surface(Surface::BSpline(patch.into()));
        let answer = intersect_surfaces(&mut geom, plane, patch, &mut dec).unwrap();
        assert!(answer.is_exact());
        let SurfacePair::Meets(components) = answer.value else {
            panic!("missing circle")
        };
        let [Component::Curve { curve, .. }] = components.as_slice() else {
            panic!("expected one curve")
        };
        let CurveForm::Circle { radius_sq, .. } = curve_form(&geom, *curve, &mut dec).unwrap()
        else {
            panic!("expected a circle")
        };
        assert_eq!(radius_sq.rational_ref(), Some(&level));
    }

    #[test]
    fn whole_circle_reverses_with_support_order_and_excludes_clipping_and_mixed_terms() {
        let ((), work) = with_operation_budget(1_000_000, || {
            let mut dec = Decider::default();
            for bulge in [false, true] {
                let patch = patch(|x, y, z| z + i64::from(bulge && x == 0 && y == 0), &mut dec);
                for height in [
                    Rational::from_ratio(1, 10000).unwrap(),
                    Rational::from_i64(2),
                ] {
                    let plane = plane(height.clone());
                    for swap in [false, true] {
                        let circle = prove(&plane, &patch, swap, &mut dec);
                        if bulge || height == Rational::from_i64(2) {
                            assert!(circle.is_none());
                        } else {
                            let Some(CurveForm::Circle {
                                center,
                                normal,
                                radius_sq,
                                ..
                            }) = circle
                            else {
                                panic!("missing interior circle")
                            };
                            assert_eq!(center.x.rational_ref(), Some(&Rational::zero()));
                            assert_eq!(center.y.rational_ref(), Some(&Rational::zero()));
                            assert_eq!(center.z.rational_ref(), Some(&height));
                            assert_eq!(radius_sq.rational_ref(), Some(&height));
                            assert_eq!(
                                normal.z.rational_ref().unwrap().sign(),
                                if swap { Sign::Positive } else { Sign::Negative }
                            );
                        }
                    }
                }
            }
        });
        assert!(!work.exhausted);
    }
}
