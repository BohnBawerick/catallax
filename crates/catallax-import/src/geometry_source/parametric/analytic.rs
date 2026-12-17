use super::{Expr, Frame, MappingError};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal};
use std::cmp::Ordering;
use std::f64::consts::PI;

#[derive(Debug)]
pub(super) enum Kind {
    Plane,
    Cylinder(Rational),
    Cone(Rational, Rational),
    Sphere(Rational),
    Torus(Rational, Rational),
}

/// The unwrapped source chart. Radii and frame origin are in millimetres.
#[derive(Debug)]
pub(super) struct AnalyticChart {
    pub(super) frame: Frame,
    pub(super) length: Rational,
    pub(super) angle: Expr,
    pub(super) kind: Kind,
    pub(super) kept: super::ex::Kept<Constants>,
}

#[derive(Debug)]
pub(super) struct Constants {
    local: LocalChart,
    frame: Vec<Ball>,
}

#[derive(Debug)]
struct LocalChart {
    angle: Option<Ball>,
    kind: LocalKind,
}

#[derive(Debug)]
enum LocalKind {
    Plane {
        length: Ball,
        zero: Ball,
    },
    Cylinder {
        length: Ball,
        radius: Ball,
    },
    Cone {
        length: Ball,
        radius: Ball,
        slope: Ball,
    },
    Sphere {
        radius: Ball,
    },
    Torus {
        major: Ball,
        minor: Ball,
    },
}

impl LocalChart {
    fn sample(
        &self,
        [u, v]: &[Ball; 2],
        mut checkpoint: impl FnMut(u64) -> Result<(), Refusal>,
    ) -> Result<[Ball; 3], Refusal> {
        let Some(angle) = &self.angle else {
            let LocalKind::Plane { length, zero } = &self.kind else {
                unreachable!();
            };
            return Ok([u * length, v * length, zero.clone()]);
        };
        let azimuth = u * angle;
        let sin_u = azimuth.sin();
        checkpoint(1 + super::ex::TURN)?;
        let cos_u = azimuth.cos();
        checkpoint(super::ex::TURN)?;
        let (radial, z) = match &self.kind {
            LocalKind::Plane { .. } => unreachable!(),
            LocalKind::Cylinder { length, radius } => (radius.clone(), v * length),
            LocalKind::Cone {
                length,
                radius,
                slope,
            } => {
                let z = v * length;
                (radius + &(&z * slope), z)
            }
            LocalKind::Sphere { radius } => {
                let latitude = v * angle;
                let radial = radius * &latitude.cos();
                checkpoint(2 + super::ex::TURN)?;
                (radial, radius * &latitude.sin())
            }
            LocalKind::Torus { major, minor } => {
                let meridian = v * angle;
                let radial = major + &(minor * &meridian.cos());
                checkpoint(3 + super::ex::TURN)?;
                (radial, minor * &meridian.sin())
            }
        };
        Ok([&radial * &cos_u, &radial * &sin_u, z])
    }
}

impl AnalyticChart {
    const FRAME_WORK: u64 = 18;

    fn enclose_local(&self, bits: u32, dec: &mut Decider) -> Result<LocalChart, MappingError> {
        let angle = if matches!(self.kind, Kind::Plane) {
            None
        } else {
            Some(self.angle.evaluate(&[], bits, dec)?)
        };
        let number = |value| Ball::from_rational(value, bits);
        let length = || number(&self.length);
        let kind =
            match &self.kind {
                Kind::Plane => LocalKind::Plane {
                    length: length(),
                    zero: number(&Rational::zero()),
                },
                Kind::Cylinder(radius) => LocalKind::Cylinder {
                    length: length(),
                    radius: number(radius),
                },
                Kind::Cone(radius, semi_angle) => {
                    let slope = cone_slope(&number(semi_angle), angle.as_ref().unwrap())
                    .ok_or_else(|| Refusal::new(
                        "import.geometry-parameter-domain",
                        "parameter interval contains a singularity; subdivide the source chart",
                    ))?;
                    LocalKind::Cone {
                        length: length(),
                        radius: number(radius),
                        slope,
                    }
                }
                Kind::Sphere(radius) => LocalKind::Sphere {
                    radius: number(radius),
                },
                Kind::Torus(major, minor) => LocalKind::Torus {
                    major: number(major),
                    minor: number(minor),
                },
            };
        Ok(LocalChart { angle, kind })
    }

    /// What one sample is charged: a unit for each ball sum and product it
    /// runs, and a sine or a cosine at [`super::ex::TURN`].
    ///
    /// Placing the local point in the frame takes nine products and nine
    /// sums. The local point of a plane takes two products. On the other
    /// kinds the azimuth takes a product, a sine and a cosine, and the radial
    /// distance scales both. Then a cylinder scales its height, a product.
    /// A cone scales its height and adds the slope's share to the radius,
    /// two products and a sum. A sphere takes its latitude, the latitude's
    /// sine and cosine, and scales both by the radius, three products. A
    /// torus does the same about its minor circle and adds the major radius,
    /// three products and a sum.
    fn tally(&self) -> u64 {
        let (local, turns) = match self.kind {
            Kind::Plane => (2, 0),
            Kind::Cylinder(_) => (4, 2),
            Kind::Cone(..) => (6, 2),
            Kind::Sphere(_) => (6, 4),
            Kind::Torus(..) => (7, 4),
        };
        Self::FRAME_WORK + local + super::ex::TURN * turns
    }

    pub(super) fn sample(
        &self,
        parameters: &[Ball; 2],
        bits: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        let point = [
            &self.frame.origin.x,
            &self.frame.origin.y,
            &self.frame.origin.z,
        ];
        let [x, y, z] = self
            .frame
            .axes
            .each_ref()
            .map(|axis| [&axis.x, &axis.y, &axis.z]);
        if catallax_numbers::enclosure_price_is_fixed() {
            let tally = self.tally();
            dec.check_work(tally)?;
            let kept = self.kept.at(bits, dec, |own| {
                let local = self.enclose_local(bits, own)?;
                let mut frame = Vec::with_capacity(12);
                for i in 0..3 {
                    for part in [point[i], x[i], y[i], z[i]] {
                        frame.push(own.enclose_at(part, bits)?);
                    }
                }
                Ok(Constants { local, frame })
            })?;
            if let Some(kept) = kept {
                // With a wall deadline, pay for each completed prefix before
                // starting another turn or frame product. Keep the single
                // sample checkpoint and the same total tariff.
                let timed = dec.deadline().is_some();
                let mut remaining = tally;
                let local = kept.local.sample(parameters, |work| {
                    if timed {
                        remaining -= work;
                        dec.charge_traversal(work)?;
                    }
                    Ok(())
                })?;
                if timed {
                    dec.charge_traversal(remaining - Self::FRAME_WORK)?;
                    remaining = Self::FRAME_WORK;
                }
                let mut coordinate = |i: usize| -> Result<Ball, Refusal> {
                    let mut result = kept.frame[4 * i].clone();
                    for (axis, value) in kept.frame[4 * i + 1..4 * i + 4].iter().zip(&local) {
                        result = result + axis * value;
                        if timed && remaining > 2 {
                            dec.charge_traversal(2)?;
                            remaining -= 2;
                        }
                    }
                    Ok(result)
                };
                let placed = [coordinate(0)?, coordinate(1)?, coordinate(2)?];
                dec.charge_work(remaining)?;
                return Ok(placed);
            }
        }
        // The long way, where nothing is kept or the sample is singular.
        dec.charge_work(1)?;
        let local = self
            .enclose_local(bits, dec)?
            .sample(parameters, |_| dec.check_deadline_if_set())?;
        let coordinate = |i: usize| -> Result<Ball, MappingError> {
            // Preserve the expression chart's accumulator order and bounds.
            let mut result = dec.enclose_at(point[i], bits)?;
            for (axis, value) in [x[i], y[i], z[i]].into_iter().zip(&local) {
                result = result + &dec.enclose_at(axis, bits)? * value;
            }
            Ok(result)
        };
        Ok([coordinate(0)?, coordinate(1)?, coordinate(2)?])
    }

    pub(super) fn projection(
        &self,
        bits: u32,
        dec: &mut Decider,
    ) -> Result<Option<AnalyticProjection>, MappingError> {
        let length = self.length.to_f64_nearest();
        let angle = self.angle.evaluate(&[], bits, dec)?;
        let radians = angle.mid().to_f64_nearest();
        if !length.is_finite() || length <= 0.0 || !radians.is_finite() || radians == 0.0 {
            return Ok(None);
        }
        let radius = Rational::to_f64_nearest;
        let kind = match &self.kind {
            Kind::Plane => ProjectionKind::Plane,
            Kind::Cylinder(r) => ProjectionKind::Cylinder(radius(r)),
            Kind::Cone(r, a) => {
                let Some(slope) = cone_slope(&Ball::from_rational(a, bits), &angle) else {
                    return Ok(None);
                };
                ProjectionKind::Cone(radius(r), slope.mid().to_f64_nearest())
            }
            Kind::Sphere(r) => ProjectionKind::Sphere(radius(r)),
            Kind::Torus(r, t) => ProjectionKind::Torus(radius(r), radius(t)),
        };
        let nearest = |x: &Real| -> Result<f64, MappingError> {
            Ok(dec.enclose_at(x, bits)?.mid().to_f64_nearest())
        };
        let centre = [
            nearest(&self.frame.origin.x)?,
            nearest(&self.frame.origin.y)?,
            nearest(&self.frame.origin.z)?,
        ];
        let axis = |v: &catallax_shapes::Vector3| -> Result<_, MappingError> {
            Ok([nearest(&v.x)?, nearest(&v.y)?, nearest(&v.z)?])
        };
        let [x, y, z] = &self.frame.axes;
        Ok(Some(AnalyticProjection {
            centre,
            axes: [axis(x)?, axis(y)?, axis(z)?],
            length,
            radians,
            kind,
        }))
    }
}

fn cone_slope(angle: &Ball, scale: &Ball) -> Option<Ball> {
    let angle = angle * scale;
    angle.sin().checked_div(&angle.cos())
}

#[derive(Debug)]
enum ProjectionKind {
    Plane,
    Cylinder(f64),
    Cone(f64, f64),
    Sphere(f64),
    Torus(f64, f64),
}

/// Rounded inputs propose a location only. The caller verifies its residual
/// with the enclosing sample before accepting it.
#[derive(Debug)]
pub(crate) struct AnalyticProjection {
    centre: [f64; 3],
    axes: [[f64; 3]; 3],
    length: f64,
    radians: f64,
    kind: ProjectionKind,
}

impl AnalyticProjection {
    pub(crate) fn parameters(&self, target: [f64; 3], period: f64) -> Option<[f64; 2]> {
        let delta = std::array::from_fn::<_, 3, _>(|i| target[i] - self.centre[i]);
        let [x, y, z] = std::array::from_fn(|i| {
            let [a, b, c] = self.axes[i];
            a * delta[0] + b * delta[1] + c * delta[2]
        });
        if matches!(self.kind, ProjectionKind::Plane) {
            return Some([x / self.length, y / self.length]);
        }
        let rho = x.hypot(y);
        if rho == 0.0 || !rho.is_finite() || !z.is_finite() {
            return None;
        }
        let phi = y.atan2(x);
        let angular = |a: f64| (a / self.radians).rem_euclid(period);
        let shift = |sign: f64| if sign < 0.0 { PI } else { 0.0 };
        Some(match self.kind {
            ProjectionKind::Plane => unreachable!(),
            ProjectionKind::Cylinder(r) if r.is_finite() && r != 0.0 => {
                [angular(phi + shift(r)), z / self.length]
            }
            ProjectionKind::Cone(r, slope) if r.is_finite() && slope.is_finite() => {
                let inv_norm = 1.0 / slope.hypot(1.0);
                let sheet = |sign: f64| {
                    let h = (z * inv_norm + (sign * rho - r) * (slope * inv_norm)) * inv_norm;
                    let radial = r + slope * h;
                    (sign * radial > 0.0).then(|| {
                        (
                            [angular(phi + shift(sign)), h / self.length],
                            (rho - sign * radial).hypot(z - h),
                        )
                    })
                };
                closer(sheet(1.0), sheet(-1.0))?
            }
            ProjectionKind::Sphere(r) if r.is_finite() && r != 0.0 => [
                angular(phi + shift(r)),
                z.atan2(rho) / self.radians * r.signum(),
            ],
            ProjectionKind::Torus(major, minor)
                if major > 0.0 && minor > 0.0 && minor.is_finite() && major.is_finite() =>
            {
                let meridian = |sign: f64| {
                    let radial = sign * rho - major;
                    let norm = radial.hypot(z);
                    if norm == 0.0
                        || !norm.is_finite()
                        || sign * (major + minor * (radial / norm)) <= 0.0
                    {
                        return None;
                    }
                    Some((
                        [angular(phi + shift(sign)), angular(z.atan2(radial))],
                        (norm - minor).abs(),
                    ))
                };
                closer(
                    meridian(1.0),
                    if minor > major { meridian(-1.0) } else { None },
                )?
            }
            _ => return None,
        })
    }
}

fn closer(a: Option<([f64; 2], f64)>, b: Option<([f64; 2], f64)>) -> Option<[f64; 2]> {
    match (a, b) {
        (Some((a, d)), Some((b, e))) => match d.partial_cmp(&e) {
            Some(Ordering::Less) => Some(a),
            Some(Ordering::Equal) => None,
            Some(Ordering::Greater) | None => Some(b),
        },
        (Some((a, _)), None) | (None, Some((a, _))) => Some(a),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::super::{AngleUnit, ParsedStep};
    use super::*;
    use crate::tolerant::native::NativeSurface;

    fn surfaces() -> ParsedStep {
        let bytes = b"ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('analytic projection'),'2;1');
FILE_NAME('analytic.step','',(''),(''),'','','');
FILE_SCHEMA(('AUTOMOTIVE_DESIGN'));
ENDSEC;
DATA;
#1=CARTESIAN_POINT('',(4.1,-3.2,7.3));
#2=DIRECTION('',(1.,1.,0.));
#3=DIRECTION('',(0.,0.,1.));
#4=AXIS2_PLACEMENT_3D('',#1,#3,#2);
#5=PLANE('',#4);
#6=CYLINDRICAL_SURFACE('',#4,2.5);
#7=CONICAL_SURFACE('',#4,2.5,30.);
#8=SPHERICAL_SURFACE('',#4,2.5);
#9=TOROIDAL_SURFACE('',#4,4.,1.);
#10=TOROIDAL_SURFACE('',#4,1.,2.);
ENDSEC;
END-ISO-10303-21;
";
        ParsedStep::read(bytes, &mut Decider::default()).unwrap()
    }

    #[test]
    fn a_sample_is_charged_a_unit_a_ball_operation() {
        use catallax_numbers::with_operation_budget;

        let source = surfaces();
        let length = Rational::parse("1.25").unwrap();
        // The frame takes 18 operations. The rest is counted by hand from
        // the local point of each kind, with a sine or a cosine at 64.
        for (id, uv, operations, turns) in [
            (5, [0.125, -1.5], 18 + 2, 0),
            (6, [312.0, -1.5], 18 + 4, 2),
            (7, [39.0, -8.0], 18 + 6, 2),
            (8, [70.0, -22.0], 18 + 6, 4),
            (9, [223.0, 262.0], 18 + 7, 4),
        ] {
            let charts = source
                .surface_charts(id, &length, AngleUnit::Degrees, &mut Decider::default())
                .unwrap();
            let point = uv.map(|value| {
                let exact = Rational::from_f64_exact(value).unwrap();
                [exact.clone(), exact]
            });
            // The first sample fills the chart's constants. The second finds
            // them kept. Each ends in a deadline check, a unit more.
            for _ in 0..2 {
                let (sample, work) = with_operation_budget(u64::MAX, || {
                    charts[0].sample_box(&point, 96, &mut Decider::default())
                });
                sample.unwrap();
                assert_eq!(work.used, operations + 64 * turns + 1, "surface #{id}");
            }
        }
    }

    #[test]
    fn cold_plane_deadline_refuses_without_a_fallback_charge() {
        use catallax_numbers::{TestDeadline, TestDeadlinePoint, with_operation_budget};

        let surface = surfaces()
            .surface_charts(
                5,
                &Rational::one(),
                AngleUnit::Degrees,
                &mut Decider::default(),
            )
            .unwrap();
        let point = [
            [Rational::zero(), Rational::zero()],
            [Rational::one(), Rational::one()],
        ];
        let mut dec = Decider::default();
        let clock = TestDeadline::after(TestDeadlinePoint::Enclosure, 5);
        dec.set_deadline(Some(clock.instant()));
        let (late, work) =
            with_operation_budget(21, || surface[0].sample_box(&point, 96, &mut dec));
        assert!(matches!(late, Err(MappingError::Geometry(e)) if e.code == "numbers.deadline"));
        clock.assert_expired();
        assert_eq!((dec.stats().work, work.used), (0, 0));
    }

    #[test]
    fn plane_only_charges_arithmetic_that_ran() {
        use catallax_numbers::{TestDeadline, TestDeadlinePoint, with_operation_budget};

        let surface = surfaces()
            .surface_charts(
                5,
                &Rational::one(),
                AngleUnit::Degrees,
                &mut Decider::default(),
            )
            .unwrap();
        let point = [
            [Rational::zero(), Rational::zero()],
            [Rational::one(), Rational::one()],
        ];
        // The two local products and eighteen frame operations fit in 20
        // units, but their checkpoint does not. No arithmetic may be billed.
        let mut dec = Decider::default();
        let (short, work) =
            with_operation_budget(20, || surface[0].sample_box(&point, 96, &mut dec));
        assert!(
            matches!(short, Err(MappingError::Geometry(e)) if e.code == "numbers.operation-budget")
        );
        assert!(work.exhausted);
        assert_eq!((dec.stats().work, work.used), (0, 0));

        // Warm the constants. After preflight and the local point, each
        // frame multiply-add costs two units.
        with_operation_budget(21, || surface[0].sample_box(&point, 96, &mut dec))
            .0
            .unwrap();
        for (checkpoint, expected) in [(2, 2), (3, 4), (10, 18), (11, 20)] {
            let mut dec = Decider::default();
            let clock = TestDeadline::after(TestDeadlinePoint::Enclosure, checkpoint);
            dec.set_deadline(Some(clock.instant()));
            let (late, _) =
                with_operation_budget(21, || surface[0].sample_box(&point, 96, &mut dec));
            assert!(matches!(late, Err(MappingError::Geometry(e)) if e.code == "numbers.deadline"));
            clock.assert_expired();
            assert_eq!(dec.stats().work, expected);
        }
    }

    #[test]
    fn analytic_samples_keep_enclosures_and_invert_in_source_units() {
        let mut dec = Decider::default();
        let source = surfaces();
        let length = Rational::parse("1.25").unwrap();
        for (id, uv) in [
            (5, [0.125, -1.5]),
            (6, [312.0, -1.5]),
            (7, [39.0, -8.0]),
            (8, [70.0, -22.0]),
            (9, [223.0, 262.0]),
            (10, [44.0, 175.0]),
        ] {
            let charts = source
                .surface_charts(id, &length, AngleUnit::Degrees, &mut dec)
                .unwrap();
            let box_uv = uv.map(|u| {
                [u - 1e-5, u + 1e-5].map(|value| Rational::from_f64_exact(value).unwrap())
            });
            let expected = charts[0].evaluate_box(&box_uv, 96, &mut dec).unwrap();
            let actual = charts[0].sample_box(&box_uv, 96, &mut dec).unwrap();
            for (a, b) in actual.iter().zip(expected) {
                assert_eq!([a.lo(), a.hi()], [b.lo(), b.hi()], "surface #{id}");
            }

            let surface =
                NativeSurface::from_source(&source, id, &length, AngleUnit::Degrees, &mut dec)
                    .unwrap();
            let sample = surface
                .sample(surface.location(uv).unwrap(), &mut dec)
                .unwrap();
            let fit = surface.project(sample.point_mm, None, &mut dec).unwrap();
            assert!(
                fit.converged && fit.iterations == 0,
                "surface #{id}: {fit:?}"
            );
            for (value, expected) in fit.location.parameters.into_iter().zip(uv) {
                assert!((value - expected).abs() < 1e-9, "surface #{id}: {fit:?}");
            }
        }
    }
}
