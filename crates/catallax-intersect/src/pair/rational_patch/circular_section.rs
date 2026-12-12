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

fn read(value: &Real, dec: &mut Decider) -> Result<Rational, Refusal> {
    value.rational_budgeted(dec)?.ok_or_else(decline)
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
        let weight = read(&net.weights()[0], dec)?;
        for other in &net.weights()[1..] {
            let other = read(other, dec)?;
            if !dec.exact_eq(&weight, &other)? {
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
    // Cartesian controls can be lazy quotients of homogeneous coordinates.
    // Realize each once, under the cap, including the edges reused below.
    let at = |i: usize, j: usize, dec: &mut Decider| {
        let p = &points[3 * i + j];
        read([&p.x, &p.y, &p.z][axis], dec)
    };
    let corner = at(0, 0, dec)?;
    let u = [at(1, 0, dec)?, at(2, 0, dec)?];
    let v = [at(0, 1, dec)?, at(0, 2, dec)?];
    let two = Rational::from_i64(2);
    let width = dec.exact_sub(&u[1], &corner)?;
    let a = dec.exact_div(&width, &two)?;
    let width = dec.exact_sub(&v[1], &corner)?;
    let b = dec.exact_div(&width, &two)?;
    let along = dec.exact_add(&corner, &a)?;
    let twice_h = dec.exact_sub(&along, &u[0])?;
    let across = dec.exact_add(&corner, &b)?;
    let other = dec.exact_sub(&across, &v[0])?;
    if !dec.exact_eq(&twice_h, &other)? {
        return Err(decline());
    }
    // The two central second differences agree; exclude every mixed term.
    for (j, edge) in v.iter().enumerate() {
        let shift = dec.exact_sub(edge, &corner)?;
        for (i, edge) in u.iter().enumerate() {
            let expected = dec.exact_add(edge, &shift)?;
            let actual = at(i + 1, j + 1, dec)?;
            if !dec.exact_eq(&expected, &actual)? {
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

// Keep an identical plane-frame triple instead of constructing three new
// real leaves and binary64 enclosures. Reuse the proof's prior reads.
fn coordinates(
    values: [Rational; 3],
    frame: [&Real; 3],
    known: Option<&[Rational; 3]>,
    dec: &mut Decider,
) -> Result<[Real; 3], Refusal> {
    for i in 0..3 {
        let same = if let Some(q) = known {
            dec.exact_eq(&values[i], &q[i])?
        } else if let Some(q) = frame[i].rational_leaf_ref()
            && q.limbs() == values[i].limbs()
        {
            // The reference is optional. Never evaluate a new expression to
            // reuse it, or read a wide literal that cannot equal this value.
            dec.charge_work(q.limbs())?;
            dec.exact_eq(&values[i], q)?
        } else {
            false
        };
        if !same {
            for q in &values {
                dec.charge_work(q.limbs().saturating_mul(16))?;
            }
            return Ok(values.map(Real::from_rational));
        }
    }
    dec.charge_work(3)?;
    Ok(frame.map(Clone::clone))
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
    let normal_frame = [&plane.normal.x, &plane.normal.y, &plane.normal.z];
    let origin_frame = [&plane.origin.x, &plane.origin.y, &plane.origin.z];
    let read_frame = |[x, y, z]: [&Real; 3], dec: &mut Decider| -> Result<_, Refusal> {
        Ok([read(x, dec)?, read(y, dec)?, read(z, dec)?])
    };
    let n = read_frame(normal_frame, dec)?;
    let origin = read_frame(origin_frame, dec)?;
    if !dot(a.each_ref(), n.each_ref(), dec)?.is_zero()
        || !dot(b.each_ref(), n.each_ref(), dec)?.is_zero()
        || !dot(a.each_ref(), b.each_ref(), dec)?.is_zero()
    {
        return Err(decline());
    }
    let a2 = dot(a.each_ref(), a.each_ref(), dec)?;
    let b2 = dot(b.each_ref(), b.each_ref(), dec)?;
    let nh = dot(n.each_ref(), h.each_ref(), dec)?;
    if a2.is_zero() || !dec.exact_eq(&a2, &b2)? || nh.is_zero() {
        return Err(decline());
    }
    let offset = dot(origin.each_ref(), n.each_ref(), dec)?;
    let vertex = dot(v.each_ref(), n.each_ref(), dec)?;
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
    let [cx, cy, cz] = coordinates(center, origin_frame, Some(&origin), dec)?;
    let [nx, ny, nz] = coordinates(normal, normal_frame, Some(&n), dec)?;
    let reference = [&plane.ref_dir.x, &plane.ref_dir.y, &plane.ref_dir.z];
    let [ax, ay, az] = coordinates(a, reference, None, dec)?;
    dec.charge_work(radius_sq.limbs().saturating_mul(16))?;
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

    fn net(
        height: impl Fn(i64, i64, i64) -> i64,
        weight: Real,
        dec: &mut Decider,
    ) -> BSplineSurface {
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
        BSplineSurface::new(
            [2, 2],
            [knots.clone(), knots],
            [3, 3],
            points,
            vec![weight; 9],
            dec,
        )
        .unwrap()
    }

    fn patch(height: impl Fn(i64, i64, i64) -> i64, dec: &mut Decider) -> RationalPatch {
        RationalPatch::new(net(height, Real::one(), dec), dec).unwrap()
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
    fn expensive_cartesian_quotient_preserves_the_cell_search_refusal() {
        let mut dec = Decider::default();
        let weight = &Rational::one() + &Rational::one().mul_pow2(-6400);
        let source = net(|_, _, z| z, weight.into(), &mut dec);
        let span = source.bezier_patch([2, 2], source.domain(), &dec).unwrap();
        let patch = RationalPatch::new(span, &mut dec).unwrap();
        let mut cut = plane(Rational::from_ratio(1, 1_000_000_000_000).unwrap());
        // Don't let the rational-pair cache realize the quotients first.
        cut.ref_dir.x = Real::from_i64(2).sqrt();
        let mut geom = GeomStore::new();
        let plane = geom.add_surface(Surface::Plane(cut.clone()));
        let patch = geom.add_surface(Surface::BSpline(patch.into()));
        let (result, work) = with_operation_budget(100_000_000, || {
            intersect_surfaces(&mut geom, plane, patch, &mut dec)
        });
        let reason = result.unwrap_err();
        assert!(
            SectionSurface::Plane(cut)
                .plane_at_cell_search_limit(&reason)
                .is_some()
        );
        assert!(!work.exhausted);
        assert!((1..=CIRCLE_WORK).contains(&work.refunded));
    }

    #[test]
    fn lazy_plane_reference_cannot_spend_the_circle_allowance() {
        let mut dec = Decider::default();
        let patch = patch(|_, _, z| z, &mut dec);
        let level = Rational::from_ratio(1, 1_000_000_000_000).unwrap();
        let mut cut = plane(level.clone());
        let wide = Rational::one().mul_pow2(12_800);
        let numerator = Real::from_rational(&wide + &Rational::one());
        let denominator = Real::from_rational(&wide - &Rational::one());
        cut.ref_dir.y = &numerator / &denominator;
        let (result, work) = with_operation_budget(CIRCLE_WORK, || {
            super::super::section(&SectionSurface::Plane(cut), &patch, false, &mut dec)
        });
        assert!(!work.exhausted);
        let plan = result.unwrap();
        let [
            Spec {
                form:
                    CurveForm::Circle {
                        radius_sq, ref_dir, ..
                    },
                ..
            },
        ] = plan.curves.as_slice()
        else {
            panic!("expected one circle")
        };
        assert_eq!(radius_sq.rational_ref(), Some(&level));
        assert_eq!(ref_dir.x.rational_ref(), Some(&Rational::one()));
        assert_eq!(ref_dir.y.rational_ref(), Some(&Rational::zero()));
        assert_eq!(ref_dir.z.rational_ref(), Some(&Rational::zero()));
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
