//! Exact tensor geometry for STEP swept rational spline curves.

use super::*;
use crate::exact::{cross, dot, sub};

fn include(range: &mut Option<[Rational; 2]>, value: Rational) {
    *range = Some(match range.take() {
        Some([lo, hi]) => [lo.min(value.clone()), hi.max(value)],
        None => [value.clone(), value],
    });
}

fn projection_range<'a>(
    points: impl IntoIterator<Item = &'a Vec3>,
    direction: &Vec3,
    dec: &mut Decider,
) -> Result<Option<[Rational; 2]>, ImportRefusal> {
    let mut range = None;
    for point in points {
        dec.charge_work(1).map_err(spline::source_error)?;
        include(&mut range, dot(point, direction));
    }
    Ok(range)
}

fn curve_range(
    edge: &OrientedEdge,
    direction: &Vec3,
    dec: &mut Decider,
) -> Result<[Rational; 2], ImportRefusal> {
    dec.charge_work(1).map_err(spline::source_error)?;
    Ok(match &edge.curve {
        Curve::Retained(source) => return Err(source.admission_refusal()),
        Curve::Line(..) => projection_range([&edge.start.point, &edge.end.point], direction, dec)?
            .expect("two endpoints"),
        Curve::BSpline(curve) => projection_range(curve.geometry.controls(), direction, dec)?
            .expect("validated source controls"),
        Curve::Hyperbola(placement, a, b) => {
            dec.charge_work(3).map_err(spline::source_error)?;
            crate::hyperbola::range(
                placement,
                [a, b],
                [&edge.start.point, &edge.end.point],
                direction,
            )
        }
        Curve::Circle(placement, radius) | Curve::Ellipse(placement, radius, _) => {
            let radius = if let Curve::Ellipse(_, a, b) = &edge.curve {
                a.max(b)
            } else {
                radius
            };
            // The L1 norm bounds the Euclidean support radius in every frame.
            dec.charge_work(3).map_err(spline::source_error)?;
            let norm = direction
                .iter()
                .fold(Rational::zero(), |sum, component| sum + component.abs());
            let spread = radius * &norm;
            let center = dot(&placement.origin, direction);
            [&center - &spread, center + spread]
        }
    })
}

const REVOLUTION_DEGREE: usize = 2;
const REVOLUTION_ROWS: usize = 9;

// Four rational quadratic arcs sweep each profile control through one turn.
// Axis ratios keep the resulting controls and weights rational. With s = a·a,
// the first span turns through 2 atan(sqrt(s)); the second completes a half turn.
pub(crate) fn revolved(
    profile: StepSplineCurve,
    origin: &Vec3,
    axis: &Vec3,
    dec: &Decider,
    source_format: SourceFormat,
) -> Result<StepSplineSurface, ImportRefusal> {
    let mut meter = Decider::new(*dec.policy());
    meter.set_deadline(dec.deadline());
    meter.charge_work(1).map_err(spline::source_error)?;
    meter.charge_work(3).map_err(spline::source_error)?;
    let scale = axis.iter().map(Rational::abs).max().expect("three ratios");
    if scale.is_zero() {
        return Err(malformed("revolution axis must not be zero"));
    }
    // Positive rational rescaling bounds s to [1, 3], so no arc exceeds 120 degrees.
    let direction: Vec3 = std::array::from_fn(|i| &axis[i] / &scale);
    let s = dot(&direction, &direction);
    let one = Rational::one();
    let two = Rational::from_i64(2);
    let next = &one + &s;
    let rotation_weights = [&one, &one, &next, &s, &s, &s, &next, &one, &one];
    let mut controls: [Vec<Vec3>; REVOLUTION_ROWS] = std::array::from_fn(|_| Vec::new());
    let mut weights: [Vec<Rational>; REVOLUTION_ROWS] = std::array::from_fn(|_| Vec::new());
    for (point, weight) in profile
        .geometry
        .controls()
        .iter()
        .zip(profile.geometry.weights())
    {
        meter.charge_work(1).map_err(spline::source_error)?;
        let k = cross(&direction, &sub(point, origin));
        let l = cross(&direction, &k);
        let negative_k = k.each_ref().map(|value| -value.clone());
        for row in 0..REVOLUTION_ROWS {
            meter.charge_work(1).map_err(spline::source_error)?;
            controls[row].push(std::array::from_fn(|i| {
                let offset = match row {
                    0 | 8 => Rational::zero(),
                    1 => k[i].clone(),
                    2 => &(&two * &(&k[i] + &l[i])) / &next,
                    3 => &(&k[i] + &(&two * &l[i])) / &s,
                    4 => &(&two * &l[i]) / &s,
                    5 => &(&negative_k[i] + &(&two * &l[i])) / &s,
                    6 => &(&two * &(&negative_k[i] + &l[i])) / &next,
                    7 => negative_k[i].clone(),
                    _ => unreachable!(),
                };
                &point[i] + &offset
            }));
            weights[row].push(weight * rotation_weights[row]);
        }
    }
    let mut u_knots = Vec::new();
    for value in [0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 4] {
        meter.charge_work(1).map_err(spline::source_error)?;
        u_knots.push(Rational::from_i64(value));
    }
    let mut v_knots = Vec::new();
    for knot in profile.geometry.knots() {
        meter.charge_work(1).map_err(spline::source_error)?;
        v_knots.push(knot.clone());
    }
    let geometry = RationalSplineSurface::new(
        [REVOLUTION_DEGREE, profile.geometry.degree()],
        [u_knots, v_knots],
        [REVOLUTION_ROWS, profile.geometry.controls().len()],
        controls.into_iter().flatten().collect(),
        weights.into_iter().flatten().collect(),
        dec,
    )
    .map_err(spline::source_error)?;
    Ok(StepSplineSurface {
        source_format,
        geometry,
        closed: [Some(true), profile.closed],
        self_intersect: None,
    })
}

/// How far, as a share, the last digits of a file may put an arc out of the plane
/// it is turned in.
const ROUNDED: f64 = 1e-14;

#[derive(Clone)]
pub(crate) struct Revolution {
    profile: StepSplineCurve,
    origin: Vec3,
    axis: Vec3,
}

impl Revolution {
    pub(crate) fn surface(self, dec: &Decider) -> Result<StepSplineSurface, ImportRefusal> {
        revolved(
            self.profile,
            &self.origin,
            &self.axis,
            dec,
            SourceFormat::Step,
        )
    }

    pub(crate) fn sweep_shape(&self) -> ([usize; 2], [usize; 2]) {
        (
            [REVOLUTION_DEGREE, self.profile.geometry.degree()],
            [REVOLUTION_ROWS, self.profile.geometry.controls().len()],
        )
    }

    /// A strip whose normal at its first row is the revolution's starting
    /// normal. A pole at a profile end uses the continuous limit of that
    /// normal from the same meridian half-plane.
    pub(crate) fn meridian_strip(
        &self,
        dec: &mut Decider,
    ) -> Result<Option<RationalSplineSurface>, ImportRefusal> {
        use crate::planar_arithmetic as a;

        let profile = &self.profile.geometry;
        let points = profile.controls();
        let radial = a::sub(&points[0], &self.origin, dec)?;
        let mut tangent = a::cross(&self.axis, &radial, dec)?;
        if tangent.iter().all(Rational::is_zero) {
            let radial = a::sub(&points[1], &self.origin, dec)?;
            tangent = a::cross(&self.axis, &radial, dec)?;
        }
        let scale = tangent.iter().map(Rational::abs).max().unwrap();
        if scale.is_zero() {
            return Ok(None);
        }
        for (index, p) in points.iter().enumerate() {
            let radial = a::sub(p, &self.origin, dec)?;
            let plane = a::dot(&radial, &tangent, dec)?;
            if !plane.is_zero() {
                return Ok(None);
            }
            let azimuth = a::cross(&self.axis, &radial, dec)?;
            let side = a::dot(&azimuth, &tangent, dec)?.sign();
            if side == catallax_numbers::Sign::Negative
                || (side == catallax_numbers::Sign::Zero && index != 0 && index + 1 != points.len())
            {
                return Ok(None);
            }
        }
        let mut direction = tangent;
        for value in &mut direction {
            *value = a::arithmetic(value, &scale, '/', dec)?;
        }
        dec.charge_work(profile.controls().len() as u64)
            .map_err(spline::source_error)?;
        let mut controls = Vec::with_capacity(2 * profile.controls().len());
        controls.extend(profile.controls().iter().cloned());
        for p in profile.controls() {
            controls.push([
                a::arithmetic(&p[0], &direction[0], '+', dec)?,
                a::arithmetic(&p[1], &direction[1], '+', dec)?,
                a::arithmetic(&p[2], &direction[2], '+', dec)?,
            ]);
        }
        let weights = [profile.weights(), profile.weights()].concat();
        let knots = [0, 0, 1, 1].map(Rational::from_i64).to_vec();
        RationalSplineSurface::new(
            [1, profile.degree()],
            [knots, profile.knots().to_vec()],
            [2, profile.controls().len()],
            controls,
            weights,
            dec,
        )
        .map(Some)
        .map_err(spline::source_error)
    }

    /// The same rotations preserve the distance from the certified offset of
    /// the strip's first row. The order of the surface parameters is unchanged.
    pub(crate) fn sweep_fit(
        mut self,
        strip: &RationalSplineSurface,
        dec: &Decider,
    ) -> Result<RationalSplineSurface, ImportRefusal> {
        let length = strip.control_count()[1];
        self.profile.geometry = RationalSplineCurve::new(
            strip.degrees()[1],
            strip.knots()[1].to_vec(),
            strip.controls()[..length].to_vec(),
            strip.weights()[..length].to_vec(),
            dec,
        )
        .map_err(spline::source_error)?;
        Ok(self.surface(dec)?.geometry)
    }
}

/// The exact source frame of an axial ellipse extrusion, before any
/// numerical trim admission. A negative sweep reverses the source normal.
pub(crate) struct AxialEllipse {
    pub(crate) frame: Placement,
    pub(crate) axes: [Rational; 2],
    pub(crate) reversed: bool,
}

impl Reader<'_> {
    /// The sphere or ring a revolved circular arc sweeps, and whether its
    /// outward normal is opposite to the revolution's. `None` when the profile
    /// is not a circle.
    ///
    /// The arc must lie in a plane through the axis, to within the last digits a
    /// file leaves of a tilted one. What they move is for the solid's own fit.
    /// Its centre's distance from the axis, taken towards the arc's own side, is
    /// the ring's
    /// major radius. An arc past the axis from its centre sweeps the inner part
    /// of a ring that crosses itself, which has a point on the axis and no
    /// smooth surface there; it stays unsupported.
    pub(super) fn revolved_arc(&self, id: u64) -> Result<Option<(Surface, bool)>, ImportRefusal> {
        let args = self.args(id, "SURFACE_OF_REVOLUTION")?;
        let profile = reference(args, 1)?;
        let entity = self.entity(profile)?;
        let (Ok(Curve::Circle(circle, radius)), [(kind, trim)]) =
            (self.curve(profile), entity.parts.as_slice())
        else {
            return Ok(None);
        };
        let refused = |why: &str| ImportRefusal::Unsupported {
            entity: format!("#{id}"),
            type_name: format!("SURFACE_OF_REVOLUTION ({why})"),
        };
        let (origin, axis) = self.axis(reference(args, 2)?)?;
        let arm = sub(&circle.origin, &origin);
        // How far the arc's plane leans from the axis, and how far it passes it,
        // against the lengths they come from.
        let size = |v: &Vec3| dot(v, v).to_f64_nearest().sqrt();
        let off = |v: &Vec3| dot(&circle.axis, v).to_f64_nearest().abs() / size(&circle.axis);
        let reach = radius.to_f64_nearest().max(1.0);
        if off(&axis) > ROUNDED * size(&axis) || off(&arm) > ROUNDED * reach {
            return Err(refused("its arc is not in a plane through the axis"));
        }
        let height = &dot(&arm, &axis) / &dot(&axis, &axis);
        let offset: Vec3 = std::array::from_fn(|i| &arm[i] - &(&axis[i] * &height));
        // A centre on the axis but for its last digits is a ball's.
        let distance = if size(&offset) <= ROUNDED * reach {
            Rational::zero()
        } else {
            crate::exact::root_near(&dot(&offset, &offset))
        };
        // Which side of the axis the arc is on: its middle point's.
        let outwards = cross(&circle.axis, &axis);
        let side = if kind == "TRIMMED_CURVE" {
            let middle = self
                .arc_middle(trim)?
                .ok_or_else(|| refused("its arc is not trimmed by angles"))?;
            // A trim that runs backwards turned the circle's axis over.
            let mut across = cross(&circle.axis, &circle.ref_dir);
            if !boolean(trim, 4)? {
                across = across.map(|c| -c);
            }
            let unit = |v: &Vec3| {
                let length = dot(v, v).to_f64_nearest().sqrt();
                dot(v, &outwards).to_f64_nearest() / length
            };
            dot(&offset, &outwards).to_f64_nearest()
                + radius.to_f64_nearest()
                    * (middle.cos() * unit(&circle.ref_dir) + middle.sin() * unit(&across))
        } else if distance > radius {
            dot(&offset, &outwards).to_f64_nearest()
        } else {
            return Err(refused("its whole circle crosses the axis"));
        };
        let outwards = if side < 0.0 {
            outwards.map(|c| -c)
        } else {
            outwards
        };
        let turn = cross(&axis, &outwards);
        let opposite = dot(&circle.axis, &turn).sign() == catallax_numbers::Sign::Positive;
        let frame = |origin: Vec3| {
            Ok::<_, ImportRefusal>(Placement {
                origin,
                ref_dir: placement_reference(&axis, None)
                    .ok_or_else(|| malformed("revolution axis must not be zero"))?,
                axis: axis.clone(),
            })
        };
        if distance.is_zero() {
            return Ok(Some((
                Surface::Sphere(frame(sub(&circle.origin, &offset))?, radius),
                opposite,
            )));
        }
        if dot(&offset, &outwards).sign() == catallax_numbers::Sign::Negative {
            return Err(refused("its arc is past the axis from its centre"));
        }
        let center = sub(&circle.origin, &offset);
        let surface = if distance > radius {
            Surface::Torus(frame(center)?, distance, radius)
        } else {
            Surface::TorusSheet(frame(center)?, distance, radius)
        };
        Ok(Some((surface, opposite)))
    }

    /// The middle angle, in radians, of a circle trimmed by two angles. It only
    /// tells which side of an axis an arc is on.
    fn arc_middle(&self, trim: &[Param]) -> Result<Option<f64>, ImportRefusal> {
        let angle = |i: usize| -> Result<Option<f64>, ImportRefusal> {
            let Some(Param::List(items)) = trim.get(i) else {
                return Ok(None);
            };
            for item in items {
                if let Param::Typed(name, value) = item
                    && name == "PARAMETER_VALUE"
                    && let Some(value) = value.first()
                {
                    return Ok(Some(number(value)?.to_f64_nearest()));
                }
            }
            Ok(None)
        };
        let (Some(first), Some(second)) = (angle(2)?, angle(3)?) else {
            return Ok(None);
        };
        let unit = if degree_context(self.g, self.body)? {
            std::f64::consts::PI / 180.0
        } else {
            1.0
        };
        let run = rules::turned(
            [first, second],
            boolean(trim, 4)?,
            std::f64::consts::TAU / unit,
            rules::ONE_POINT,
        );
        Ok(Some(0.5 * (run[0] + run[1]) * unit))
    }

    /// The point and direction of an `AXIS1_PLACEMENT`.
    fn axis(&self, id: u64) -> Result<(Vec3, Vec3), ImportRefusal> {
        let placement = self.args(id, "AXIS1_PLACEMENT")?;
        if placement.len() != 3 {
            return Err(malformed("AXIS1_PLACEMENT requires three fields"));
        }
        let origin = self.point(reference(placement, 1)?)?;
        let axis = match optional_ref(placement, 2)? {
            Some(id) => self.direction(id)?,
            None => [Rational::zero(), Rational::zero(), Rational::one()],
        };
        Ok((origin, axis))
    }

    pub(super) fn revolution(&self, id: u64) -> Result<Surface, ImportRefusal> {
        Ok(Surface::BSpline(
            self.revolution_source(id)?.surface(self.dec)?,
        ))
    }

    pub(super) fn revolution_source(&self, id: u64) -> Result<Revolution, ImportRefusal> {
        let args = self.args(id, "SURFACE_OF_REVOLUTION")?;
        if args.len() != 3 {
            return Err(malformed("SURFACE_OF_REVOLUTION requires three fields"));
        }
        let Curve::BSpline(profile) = self.curve(reference(args, 1)?)? else {
            return Err(unsupported(id, self.entity(id)?));
        };
        let (origin, axis) = self.axis(reference(args, 2)?)?;
        Ok(Revolution {
            profile,
            origin,
            axis,
        })
    }

    pub(super) fn axial_ellipse(&self, id: u64) -> Result<Option<AxialEllipse>, ImportRefusal> {
        use crate::planar_arithmetic as a;
        use catallax_numbers::Sign;

        let args = self.args(id, "SURFACE_OF_LINEAR_EXTRUSION")?;
        let Curve::Ellipse(frame, first, second) = self.curve(reference(args, 1)?)? else {
            return Ok(None);
        };
        if first == second {
            return Ok(None);
        }
        let vector = self.args(reference(args, 2)?, "VECTOR")?;
        let direction = self.direction(reference(vector, 1)?)?;
        let magnitude = self.length(vector, 2)?;
        if magnitude.is_zero() {
            return Err(malformed("extrusion vector must not be zero"));
        }
        let mut meter = Decider::new(*self.dec.policy());
        meter.set_deadline(self.dec.deadline());
        if a::cross(&direction, &frame.axis, &mut meter)?
            .iter()
            .any(|x| !x.is_zero())
        {
            return Ok(None);
        }
        let alignment = a::dot(&direction, &frame.axis, &mut meter)?.sign();
        if alignment == Sign::Zero {
            return Err(malformed("extrusion direction must not be zero"));
        }
        Ok(Some(AxialEllipse {
            frame,
            axes: [first, second],
            reversed: alignment != magnitude.sign(),
        }))
    }

    pub(super) fn linear_extrusion(
        &self,
        id: u64,
        loops: &[FaceLoop],
    ) -> Result<Surface, ImportRefusal> {
        let args = self.args(id, "SURFACE_OF_LINEAR_EXTRUSION")?;
        let profile = self.curve(reference(args, 1)?)?;
        let Curve::BSpline(profile) = profile else {
            return Err(unsupported(id, self.entity(id)?));
        };
        let axis = self.args(reference(args, 2)?, "VECTOR")?;
        let mut direction = self.direction(reference(axis, 1)?)?;
        let magnitude = self.length(axis, 2)?;
        match magnitude.sign() {
            catallax_numbers::Sign::Zero => {
                return Err(malformed("extrusion vector must not be zero"));
            }
            catallax_numbers::Sign::Negative => direction = direction.map(|v| -v),
            catallax_numbers::Sign::Positive => {}
        }
        let closed = profile.closed;
        let profile = profile.geometry;
        let mut meter = Decider::new(*self.dec.policy());
        meter.set_deadline(self.dec.deadline());
        let [profile_lo, profile_hi] =
            projection_range(profile.controls(), &direction, &mut meter)?
                .expect("validated source controls");
        let mut boundary = None;
        for bound in loops {
            meter.charge_work(1).map_err(spline::source_error)?;
            for edge in &bound.edges {
                for limit in curve_range(edge, &direction, &mut meter)? {
                    include(&mut boundary, limit);
                }
            }
            if let Some(vertex) = &bound.vertex {
                meter.charge_work(1).map_err(spline::source_error)?;
                include(&mut boundary, dot(&vertex.point, &direction));
            }
        }
        let [boundary_lo, boundary_hi] = boundary.ok_or_else(|| ImportRefusal::NotSolid {
            detail: format!("extrusion #{id} has no finite face boundary"),
        })?;
        // Direction ratios rescale v positively without changing the carrier or its normal.
        let norm_sq = dot(&direction, &direction);
        let lo = &(boundary_lo - profile_hi) / &norm_sq;
        let hi = &(boundary_hi - profile_lo) / &norm_sq;
        if lo >= hi {
            return Err(malformed(format!(
                "extrusion #{id} has no finite surface interval"
            )));
        }
        // Positive weights bound the whole profile and each whole trim curve.
        // Projection along the sweep is monotone, so its finite face lies in this strip.
        let mut controls = Vec::new();
        let mut weights = Vec::new();
        for (point, weight) in profile.controls().iter().zip(profile.weights()) {
            for t in [&lo, &hi] {
                meter.charge_work(1).map_err(spline::source_error)?;
                controls.push(std::array::from_fn(|i| &point[i] + &(t * &direction[i])));
                weights.push(weight.clone());
            }
        }
        let mut knots = Vec::new();
        for knot in profile.knots() {
            meter.charge_work(1).map_err(spline::source_error)?;
            knots.push(knot.clone());
        }
        let geometry = RationalSplineSurface::new(
            [profile.degree(), 1],
            [
                knots,
                vec![
                    Rational::zero(),
                    Rational::zero(),
                    Rational::one(),
                    Rational::one(),
                ],
            ],
            [profile.controls().len(), 2],
            controls,
            weights,
            self.dec,
        )
        .map_err(spline::source_error)?;
        Ok(Surface::BSpline(StepSplineSurface {
            source_format: SourceFormat::Step,
            geometry,
            closed: [closed, Some(false)],
            self_intersect: None,
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::cell::Cell;
    use std::time::{Duration, Instant};

    #[test]
    fn projection_stops_on_the_shared_allowance_before_visiting_the_whole_source() {
        let point = [Rational::one(), Rational::zero(), Rational::zero()];
        let visited = Cell::new(0);
        let points = (0..100_000).map(|_| {
            visited.set(visited.get() + 1);
            &point
        });
        let (result, work) = catallax_numbers::with_operation_budget(1, || {
            projection_range(points, &point, &mut Decider::default())
        });
        assert!(matches!(result, Err(ImportRefusal::ResourceLimit)));
        assert!(work.exhausted);
        assert!(visited.get() <= 2);
    }

    fn meridian() -> StepSplineCurve {
        let zero = Rational::zero();
        let one = Rational::one();
        StepSplineCurve {
            geometry: RationalSplineCurve::new(
                1,
                vec![zero.clone(), zero.clone(), one.clone(), one.clone()],
                vec![
                    [one.clone(), zero.clone(), zero.clone()],
                    [one.clone(), zero.clone(), one.clone()],
                ],
                vec![one.clone(), one],
                &Decider::default(),
            )
            .unwrap(),
            closed: Some(false),
            self_intersect: Some(false),
        }
    }

    #[test]
    fn signed_meridian_offset_follows_the_oriented_revolution() {
        let mut dec = Decider::default();
        let one = Rational::one();
        let zero = Rational::zero();
        let quarter = Rational::from_ratio(1, 4).unwrap();
        for distance in [&quarter, &-&quarter] {
            let source = Revolution {
                profile: meridian(),
                origin: [(); 3].map(|_| zero.clone()),
                axis: [zero.clone(), zero.clone(), one.clone()],
            };
            let strip = source.meridian_strip(&mut dec).unwrap().unwrap();
            let fitted = catallax_topology::numerical::surface::certified_offset(
                &strip,
                distance.clone(),
                &quarter,
                &mut dec,
            )
            .unwrap();
            let bound = fitted.error_upper_mm();
            assert!(bound < &Rational::from_ratio(1, 1000).unwrap());
            let surface = source
                .sweep_fit(fitted.net(), &dec)
                .unwrap()
                .to_surface(&mut dec)
                .unwrap();
            let radius = &one + distance;
            for (span, u, x) in [(2, zero.clone(), radius.clone()), (6, 2.into(), -radius)] {
                let actual = surface
                    .rational_point_on_span([span, surface.degrees()[1]], [&u, &quarter], &mut dec)
                    .unwrap();
                let error = sub(&actual, &[x, zero.clone(), quarter.clone()]);
                assert!(dot(&error, &error) <= bound * bound);
            }
        }
    }

    #[test]
    fn a_skew_profile_does_not_have_a_meridian_certificate() {
        let mut dec = Decider::default();
        let zero = Rational::zero();
        let one = Rational::one();
        let mut profile = meridian();
        profile.geometry = RationalSplineCurve::new(
            1,
            profile.geometry.knots().to_vec(),
            vec![
                [one.clone(), zero.clone(), zero.clone()],
                [one.clone(), one.clone(), one.clone()],
            ],
            profile.geometry.weights().to_vec(),
            &dec,
        )
        .unwrap();
        let source = Revolution {
            profile,
            origin: [zero.clone(), zero.clone(), zero.clone()],
            axis: [zero.clone(), zero, one],
        };
        assert!(source.meridian_strip(&mut dec).unwrap().is_none());
    }

    #[test]
    fn revolution_construction_uses_the_shared_allowance_and_deadline() {
        let origin = [Rational::zero(), Rational::zero(), Rational::zero()];
        let axis = [Rational::zero(), Rational::zero(), Rational::one()];
        let profile = meridian();
        let (result, work) = catallax_numbers::with_operation_budget(1, || {
            revolved(
                profile,
                &origin,
                &axis,
                &Decider::default(),
                SourceFormat::Step,
            )
        });
        assert!(matches!(result, Err(ImportRefusal::ResourceLimit)));
        assert!(work.exhausted);
        let mut dec = Decider::default();
        dec.set_deadline(Some(Instant::now() - Duration::from_secs(1)));
        assert!(matches!(
            revolved(meridian(), &origin, &axis, &dec, SourceFormat::Step),
            Err(ImportRefusal::ResourceLimit)
        ));
    }

    #[test]
    fn projection_obeys_the_callers_deadline() {
        let point = [Rational::one(), Rational::zero(), Rational::zero()];
        let mut dec = Decider::default();
        dec.set_deadline(Some(Instant::now() - Duration::from_secs(1)));
        assert!(matches!(
            projection_range([&point], &point, &mut dec),
            Err(ImportRefusal::ResourceLimit)
        ));
    }
}
