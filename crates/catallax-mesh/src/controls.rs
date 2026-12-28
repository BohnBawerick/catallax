//! Certificates refer to the rounded coordinates actually returned to callers.

use crate::{
    chart::{self, BITS, Chart, Uv},
    failure,
};
use catallax_numbers::{Ball, Decider, Interval, Rational, Refusal};
use catallax_shapes::{Surface, Vector3};

fn dot(a: &[Ball; 3], b: &[Ball; 3]) -> Ball {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}
fn unit(v: &Vector3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    let norm = v.norm_squared().sqrt();
    let values = [&v.x, &v.y, &v.z].map(|x| dec.enclose_at(&(x / &norm), BITS));
    let [x, y, z] = values;
    Ok([x?, y?, z?])
}
fn normal(chart: &Chart, uv: Uv, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    let (axis, reference) = match &chart.surface {
        Surface::Plane(p) => return unit(&p.normal, dec),
        Surface::Cylinder(c) => (&c.axis, &c.ref_dir),
        Surface::Cone(c) => (&c.axis, &c.ref_dir),
        Surface::Sphere(s) => (&s.axis, &s.ref_dir),
        Surface::Torus(t) => (&t.axis, &t.ref_dir),
        Surface::EllipticCylinder(s) => (&s.axis, &s.major_dir),
        _ => return Err(failure("surface has no normal certificate")),
    };
    let first = unit(reference, dec)?;
    let second = unit(&axis.cross(reference), dec)?;
    let tau = &Ball::pi_checked(BITS, dec)? * &Ball::from_rational(&Rational::from_i64(2), BITS);
    let angle = |i| &Ball::from_rational(&chart::q(uv[i]), BITS) * &tau;
    let u = angle(0);
    let cosine = u.cos();
    let sine = u.sin();
    if let Surface::EllipticCylinder(c) = &chart.surface {
        let major = dec.enclose_at(&c.major_sq.sqrt(), BITS)?;
        let minor = dec.enclose_at(&c.minor_sq.sqrt(), BITS)?;
        let x = &minor * &cosine;
        let y = &major * &sine;
        let norm = (&x * &x + &y * &y)
            .sqrt()
            .ok_or_else(|| failure("ellipse normal exceeds certificate precision"))?;
        if norm.lo() <= Rational::zero() {
            return Err(failure("ellipse normal exceeds certificate precision"));
        }
        return Ok(std::array::from_fn(|i| {
            (&first[i] * &x + &second[i] * &y)
                .checked_div(&norm)
                .unwrap()
        }));
    }
    let axis_unit = unit(axis, dec)?;
    let radial: [Ball; 3] = std::array::from_fn(|i| &(&first[i] * &cosine) + &(&second[i] * &sine));
    match &chart.surface {
        Surface::Cylinder(_) => Ok(radial),
        Surface::Cone(c) => {
            let slope = dec.enclose_at(&c.slope, BITS)?;
            let norm = dec.enclose_at(
                &(catallax_numbers::Real::from(1) + c.slope.square()).sqrt(),
                BITS,
            )?;
            let values = std::array::from_fn(|i| {
                (&radial[i] - &(&axis_unit[i] * &slope))
                    .checked_div(&norm)
                    .unwrap()
            });
            Ok(values)
        }
        Surface::Sphere(_) | Surface::Torus(_) => {
            let v = angle(1);
            let cosine = v.cos();
            let sine = v.sin();
            Ok(std::array::from_fn(|i| {
                &(&radial[i] * &cosine) + &(&axis_unit[i] * &sine)
            }))
        }
        _ => unreachable!(),
    }
}

pub(crate) fn length_squared(a: [f64; 3], b: [f64; 3]) -> Rational {
    (0..3).fold(Rational::zero(), |sum, i| {
        let d = chart::q(a[i]) - chart::q(b[i]);
        sum + &d * &d
    })
}

pub(crate) fn cosine_limit(angle: &Rational, dec: &Decider) -> Result<Rational, Refusal> {
    if *angle >= Ball::pi_checked(BITS, dec)?.hi() {
        Ok(Rational::from_i64(-1))
    } else {
        Ok(Ball::from_rational(angle, BITS).cos().hi())
    }
}

pub(crate) fn cosine_enclosure(angle: &Rational, dec: &Decider) -> Result<Interval, Refusal> {
    if *angle >= Ball::pi_checked(BITS, dec)?.hi() {
        return Ok(Interval::point(-1.0).unwrap());
    }
    let cosine = Ball::from_rational(angle, BITS).cos();
    Ok(Interval::from_rational(&cosine.lo()).hull(&Interval::from_rational(&cosine.hi())))
}

/// A facet's edge product, its length, and the longest edge's square.
struct Facet {
    cross: [Interval; 3],
    norm: Interval,
    longest_squared: f64,
}

/// A facet in hardware numbers, or nothing for one that rounding flattened.
fn filtered_facet(positions: [[f64; 3]; 3]) -> Option<Facet> {
    let [a, b, c] = positions.map(|p| p.map(|x| Interval::point(x).unwrap()));
    let ab: [Interval; 3] = std::array::from_fn(|i| b[i] - a[i]);
    let ac: [Interval; 3] = std::array::from_fn(|i| c[i] - a[i]);
    let cross = [
        ab[1] * ac[2] - ab[2] * ac[1],
        ab[2] * ac[0] - ab[0] * ac[2],
        ab[0] * ac[1] - ab[1] * ac[0],
    ];
    let norm = cross
        .iter()
        .fold(Interval::point(0.0).unwrap(), |sum, x| sum + x.square())
        .sqrt()?;
    if norm.lo() <= 0.0 {
        return None;
    }
    let longest = (0..3)
        .map(|i| {
            let p = positions[i];
            let q = positions[(i + 1) % 3];
            (0..3)
                .fold(Interval::point(0.0).unwrap(), |sum, j| {
                    sum + (Interval::point(p[j]).unwrap() - Interval::point(q[j]).unwrap()).square()
                })
                .hi()
        })
        .fold(0.0_f64, f64::max);
    Some(Facet {
        cross,
        norm,
        longest_squared: longest,
    })
}

impl Facet {
    /// An upper bound on the longest edge over the shortest altitude.
    fn aspect(&self) -> Option<Rational> {
        let ratio = Interval::point(self.longest_squared).unwrap() / self.norm;
        ratio.is_finite().then(|| chart::q(ratio.hi()))
    }
}

/// Whether every corner of a facet can move by `shift` and leave it facing the
/// same way.
pub(crate) fn outlasts(positions: [[f64; 3]; 3], shift: f64) -> bool {
    filtered_facet(positions).is_some_and(|facet| {
        let altitude = Interval::point(facet.longest_squared)
            .and_then(|square| square.sqrt())
            .map(|longest| facet.norm / longest);
        altitude.is_some_and(|altitude| altitude.lo() > 8.0 * shift)
    })
}

/// A bound on a triangle's longest edge over its shortest altitude, or nothing
/// for one that rounding flattened.
pub(crate) fn aspect(positions: [[f64; 3]; 3]) -> Result<Option<Rational>, Refusal> {
    if let Some(aspect) = filtered_facet(positions).and_then(|facet| facet.aspect()) {
        return Ok(Some(aspect));
    }
    Ok(exact_facet(positions)?.map(|(_, _, aspect)| aspect))
}

/// A facet's edge product, its length and its aspect, in exact numbers.
fn exact_facet(
    positions: [[f64; 3]; 3],
) -> Result<Option<([Rational; 3], Ball, Rational)>, Refusal> {
    let [a, b, c] = positions.map(|p| p.map(chart::q));
    let ab: [Rational; 3] = std::array::from_fn(|i| &b[i] - &a[i]);
    let ac: [Rational; 3] = std::array::from_fn(|i| &c[i] - &a[i]);
    let cross = [
        &ab[1] * &ac[2] - &ab[2] * &ac[1],
        &ab[2] * &ac[0] - &ab[0] * &ac[2],
        &ab[0] * &ac[1] - &ab[1] * &ac[0],
    ];
    let norm2 = cross.iter().fold(Rational::zero(), |s, x| s + x * x);
    if norm2.is_zero() {
        return Ok(None);
    }
    let norm = Ball::from_rational(&norm2, BITS).sqrt().unwrap();
    if norm.lo() <= Rational::zero() {
        return Err(failure("triangle normal exceeds certificate precision"));
    }
    let longest = (0..3)
        .map(|i| length_squared(positions[i], positions[(i + 1) % 3]))
        .max()
        .unwrap();
    let aspect = &longest / &norm.lo();
    Ok(Some((cross, norm, aspect)))
}

fn filtered_quality(
    chart: &Chart,
    uvs: &[Uv; 3],
    positions: [[f64; 3]; 3],
    angular_limit: Option<&Rational>,
) -> Option<(Rational, bool)> {
    let facet = filtered_facet(positions)?;
    let aspect = facet.aspect()?;
    let Facet { cross, norm, .. } = facet;
    let Some(limit) = angular_limit else {
        return Some((aspect, true));
    };
    let center = std::array::from_fn(|i| {
        let lo = uvs.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
        let hi = uvs.iter().map(|p| p[i]).fold(f64::NEG_INFINITY, f64::max);
        lo * 0.5 + hi * 0.5
    });
    let spans: [Interval; 2] = std::array::from_fn(|i| {
        let mut lo = 0.0_f64;
        let mut hi = 0.0_f64;
        for p in uvs {
            let delta = Interval::point(p[i]).unwrap() - Interval::point(center[i]).unwrap();
            let lower = if delta.lo() >= 0.0 {
                delta.lo()
            } else if delta.hi() <= 0.0 {
                -delta.hi()
            } else {
                0.0
            };
            lo = lo.max(lower);
            hi = hi.max(delta.lo().abs().max(delta.hi().abs()));
        }
        Interval::new(lo, hi).unwrap()
    });
    let (normal, tau) = chart.filtered_normal(center)?;
    let parameter_span = match &chart.surface {
        Surface::Plane(_) => Interval::point(0.0).unwrap(),
        Surface::Cylinder(_) | Surface::Cone(_) => spans[0],
        Surface::EllipticCylinder(_) => spans[0] * Interval::from_rational(&chart.normal_scale),
        Surface::Sphere(_) | Surface::Torus(_) => spans[0] + spans[1],
        _ => return None,
    };
    let margin = Interval::from_rational(limit) - parameter_span * tau;
    if !margin.is_finite() {
        return None;
    }
    if margin.hi() <= 0.0 {
        return Some((aspect, false));
    }
    if margin.lo() <= 0.0 || margin.hi() > 1.0 {
        return None;
    }
    let cosine = cross
        .iter()
        .zip(normal)
        .fold(Interval::point(0.0).unwrap(), |sum, (&a, b)| sum + a * b)
        / norm;
    // For 0 <= x <= 1, 1-x²/2+x⁴/24 is an upper bound on cos(x).
    // Using the lower margin preserves the whole-parameter normal variation
    // certificate. An inconclusive filter retains the multiprecision proof.
    let x2 = Interval::point(margin.lo()).unwrap().square();
    let upper_cosine = Interval::point(1.0).unwrap() - x2 * Interval::point(0.5).unwrap()
        + x2.square() / Interval::point(24.0).unwrap();
    if !cosine.is_finite() {
        return None;
    }
    if cosine.lo() >= upper_cosine.hi() {
        return Some((aspect, true));
    }
    let upper2 = Interval::point(margin.hi()).unwrap().square();
    let lower_cosine = Interval::point(1.0).unwrap() - upper2 * Interval::point(0.5).unwrap();
    (cosine.hi() < lower_cosine.lo()).then_some((aspect, false))
}

pub(crate) fn quality(
    chart: &Chart,
    uvs: &[Uv; 3],
    positions: [[f64; 3]; 3],
    angular_limit: Option<&Rational>,
    dec: &Decider,
) -> Result<(Option<Rational>, bool), Refusal> {
    if let Some((aspect, angular_reached)) = filtered_quality(chart, uvs, positions, angular_limit)
    {
        return Ok((Some(aspect), angular_reached));
    }
    let Some((cross, norm, aspect)) = exact_facet(positions)? else {
        return Ok((None, angular_limit.is_none()));
    };
    let angular_reached = if let Some(limit) = angular_limit {
        let center = std::array::from_fn(|i| {
            let lo = uvs.iter().map(|p| p[i]).fold(f64::INFINITY, f64::min);
            let hi = uvs.iter().map(|p| p[i]).fold(f64::NEG_INFINITY, f64::max);
            lo * 0.5 + hi * 0.5
        });
        let spans: [Rational; 2] = std::array::from_fn(|i| {
            uvs.iter()
                .map(|p| (chart::q(p[i]) - chart::q(center[i])).abs())
                .max()
                .unwrap()
        });
        let parameter_span = match &chart.surface {
            Surface::Plane(_) => Rational::zero(),
            Surface::Cylinder(_) | Surface::Cone(_) => spans[0].clone(),
            // The ellipse normal angle has derivative ab/(b² cos² u + a² sin² u),
            // bounded by a/b for a >= b > 0.
            Surface::EllipticCylinder(_) => &spans[0] * &chart.normal_scale,
            Surface::Sphere(_) | Surface::Torus(_) => &spans[0] + &spans[1],
            _ => return Err(failure("surface has no normal variation certificate")),
        };
        // Each angular parameter rotates a unit normal. The spherical triangle
        // inequality bounds its variation by the sum of the rotation magnitudes.
        let variation =
            parameter_span * (Ball::pi_checked(BITS, dec)?.hi() * Rational::from_i64(2));
        let margin = limit - &variation;
        if margin <= Rational::zero() {
            false
        } else {
            let facet = cross
                .each_ref()
                .map(|x| Ball::from_rational(x, BITS).checked_div(&norm).unwrap());
            let cosine = dot(&facet, &normal(chart, center, dec)?)
                .lo()
                .max(Rational::from_i64(-1))
                .min(Rational::one());
            cosine >= cosine_limit(&margin, dec)?
        }
    } else {
        true
    };
    Ok((Some(aspect), angular_reached))
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_shapes::{Pose, RVector3, Rotation};
    use catallax_topology::{self as topology, Model};

    #[test]
    fn angular_certificates_distinguish_aligned_staggered_and_reversed_thin_torus_facets() {
        let mut dec = Decider::default();
        let pose = Pose::new(
            Rotation::from_quaternion(1.into(), 2.into(), 3.into(), 4.into()).unwrap(),
            RVector3::new(7.into(), (-3).into(), 2.into()).into(),
            &mut dec,
        )
        .unwrap();
        let mut model = Model::new();
        let body = topology::torus(
            &mut model,
            Rational::parse("8.05").unwrap(),
            Rational::parse("0.05").unwrap(),
            &pose,
        )
        .unwrap();
        let surface = model
            .geom()
            .surface(model.face(model.faces_of_body(body)[0]).surface);
        let chart = Chart::new(surface, &dec).unwrap();
        let limit = Rational::parse("0.2617993877991494").unwrap();
        let tolerance = Rational::parse("0.01").unwrap();
        for (uvs, expected) in [
            ([[0.5, 0.5], [0.515625, 0.5], [0.515625, 0.515625]], true),
            (
                [
                    [0.515625, 0.515625],
                    [0.5, 0.515625],
                    [0.5099439478235901, 0.5],
                ],
                false,
            ),
            ([[0.5, 0.5], [0.515625, 0.515625], [0.515625, 0.5]], false),
        ] {
            let positions = uvs.map(|uv| chart.sample(uv, None, &tolerance, &dec).unwrap().0);
            assert_eq!(
                quality(&chart, &uvs, positions, Some(&limit), &dec)
                    .unwrap()
                    .1,
                expected,
                "{uvs:?}"
            );
        }
    }
}
