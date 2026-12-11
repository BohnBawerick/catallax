//! Exact tensor geometry for STEP swept rational spline curves.

use super::*;
use crate::exact::{cross, dot, sub};
use catallax_trace::vector::Vector3;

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

// Four rational quadratic arcs sweep each profile control through one turn.
// Axis ratios keep the resulting controls and weights rational. With s = a·a,
// the first span turns through 2 atan(sqrt(s)); the second completes a half turn.
fn revolved(
    profile: StepSplineCurve,
    origin: &Vec3,
    axis: &Vec3,
    dec: &Decider,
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
    let mut controls: [Vec<Vec3>; 9] = std::array::from_fn(|_| Vec::new());
    let mut weights: [Vec<Rational>; 9] = std::array::from_fn(|_| Vec::new());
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
        for row in 0..9 {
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
        [2, profile.geometry.degree()],
        [u_knots, v_knots],
        [9, profile.geometry.controls().len()],
        controls.into_iter().flatten().collect(),
        weights.into_iter().flatten().collect(),
        dec,
    )
    .map_err(spline::source_error)?;
    Ok(StepSplineSurface {
        source_format: SourceFormat::Step,
        geometry,
        closed: [Some(true), profile.closed],
        self_intersect: None,
    })
}

pub(crate) struct Revolution {
    profile: StepSplineCurve,
    origin: Vec3,
    axis: Vec3,
}

impl Revolution {
    pub(crate) fn surface(self, dec: &Decider) -> Result<StepSplineSurface, ImportRefusal> {
        revolved(self.profile, &self.origin, &self.axis, dec)
    }

    /// Move the chart seam off a trim that crosses the original seam. Only
    /// reorder exact, complete angular Bezier spans. Endpoint angles choose a
    /// candidate; all projected trims must still pass numerical admission.
    pub(crate) fn offset_chart(
        &self,
        surface: RationalSplineSurface,
        loops: &[FaceLoop],
        dec: &mut Decider,
    ) -> Result<RationalSplineSurface, ImportRefusal> {
        if loops.is_empty() {
            return Ok(surface);
        }
        let vec = |p: &Vec3| {
            let [x, y, z] = p.each_ref().map(Rational::to_f64_nearest);
            Vector3::new(x, y, z)
        };
        let axis = vec(&self.axis);
        let origin = vec(&self.origin);
        let [_, nv] = surface.control_count();
        let radial = |p: &Vec3| axis.cross(vec(p) - origin);
        let first = &surface.controls()[..nv];
        let Some((column, base)) = first
            .iter()
            .enumerate()
            .map(|(j, p)| (j, radial(p)))
            .max_by(|(_, a), (_, b)| a.length().total_cmp(&b.length()))
        else {
            return Ok(surface);
        };
        let length = base.length();
        if length == 0.0 || !length.is_finite() {
            return Ok(surface);
        }
        let x = base / length;
        let y = (axis / axis.length()).cross(x);
        let angle = |p| {
            let r = radial(p);
            (r.length() > length * 1e-10).then(|| r.dot(y).atan2(r.dot(x)))
        };
        let seams: [f64; 4] = std::array::from_fn(|i| {
            angle(&surface.controls()[2 * i * nv + column]).unwrap_or_default()
        });
        let mut clearance = [f64::INFINITY; 4];
        let mut crossed = [false; 4];
        for edge in loops.iter().flat_map(|boundary| &boundary.edges) {
            dec.charge_work(4).map_err(spline::source_error)?;
            if let (Some(a), Some(b)) = (angle(&edge.start.point), angle(&edge.end.point)) {
                let sweep = signed_turn(b - a);
                for (i, seam) in seams.iter().enumerate() {
                    let turn = signed_turn(seam - a);
                    clearance[i] = clearance[i]
                        .min(turn.abs())
                        .min(signed_turn(seam - b).abs());
                    crossed[i] |= turn.signum() == sweep.signum()
                        && turn.abs() > 1e-9
                        && turn.abs() < sweep.abs() - 1e-9;
                }
            }
        }
        if !crossed[0] {
            return Ok(surface);
        }
        let Some(phase) = (1..4)
            .filter(|i| !crossed[*i])
            .max_by(|a, b| clearance[*a].total_cmp(&clearance[*b]))
        else {
            return Ok(surface);
        };
        rephase_revolution(surface, phase, dec)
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
        &self,
        strip: &RationalSplineSurface,
        dec: &Decider,
    ) -> Result<RationalSplineSurface, ImportRefusal> {
        let length = strip.control_count()[1];
        let geometry = RationalSplineCurve::new(
            strip.degrees()[1],
            strip.knots()[1].to_vec(),
            strip.controls()[..length].to_vec(),
            strip.weights()[..length].to_vec(),
            dec,
        )
        .map_err(spline::source_error)?;
        let profile = StepSplineCurve {
            geometry,
            closed: self.profile.closed,
            self_intersect: self.profile.self_intersect,
        };
        Ok(revolved(profile, &self.origin, &self.axis, dec)?.geometry)
    }
}

fn signed_turn(angle: f64) -> f64 {
    let pi = std::f64::consts::PI;
    (angle + pi).rem_euclid(2.0 * pi) - pi
}

fn rephase_revolution(
    surface: RationalSplineSurface,
    phase: usize,
    dec: &mut Decider,
) -> Result<RationalSplineSurface, ImportRefusal> {
    let [nu, nv] = surface.control_count();
    let mut points = Vec::with_capacity(nu * nv);
    let mut weights = Vec::with_capacity(nu * nv);
    for i in 0..nu {
        let row = (i + phase * 2) % (nu - 1);
        let range = row * nv..(row + 1) * nv;
        dec.charge_work(nv as u64).map_err(spline::source_error)?;
        points.extend_from_slice(&surface.controls()[range.clone()]);
        weights.extend_from_slice(&surface.weights()[range]);
    }
    RationalSplineSurface::new(
        surface.degrees(),
        surface.knots().map(<[Rational]>::to_vec),
        [nu, nv],
        points,
        weights,
        dec,
    )
    .map_err(spline::source_error)
}

/// The exact source frame of an axial ellipse extrusion, before any
/// numerical trim admission. A negative sweep reverses the source normal.
pub(crate) struct AxialEllipse {
    pub(crate) frame: Placement,
    pub(crate) axes: [Rational; 2],
    pub(crate) reversed: bool,
}

impl Reader<'_> {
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
        let placement = self.args(reference(args, 2)?, "AXIS1_PLACEMENT")?;
        if placement.len() != 3 {
            return Err(malformed("AXIS1_PLACEMENT requires three fields"));
        }
        let origin = self.point(reference(placement, 1)?)?;
        let axis = match optional_ref(placement, 2)? {
            Some(id) => self.direction(id)?,
            None => [Rational::zero(), Rational::zero(), Rational::one()],
        };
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
        let profile = reference(args, 1)?;
        if self.entity(profile)?.part("ELLIPSE").is_none() {
            return Ok(None);
        }
        let Curve::Ellipse(frame, first, second) = self.curve(profile)? else {
            return Ok(None);
        };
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
    fn rotating_a_revolution_chart_preserves_the_exact_surface() {
        let mut dec = Decider::default();
        let zero = Rational::zero();
        let original = revolved(
            meridian(),
            &[zero.clone(), zero.clone(), zero.clone()],
            &[zero.clone(), zero, Rational::one()],
            &dec,
        )
        .unwrap()
        .geometry;
        let moved = rephase_revolution(original.clone(), 1, &mut dec)
            .unwrap()
            .to_surface(&mut dec)
            .unwrap();
        let original = original.to_surface(&mut dec).unwrap();
        let half = Rational::from_ratio(1, 2).unwrap();
        for span in 0..4 {
            let prior = (span + 1) % 4;
            let u = &Rational::from_i64(span as i64) + &half;
            let v = &Rational::from_i64(prior as i64) + &half;
            assert_eq!(
                moved
                    .rational_point_on_span([2 + 2 * span, 1], [&u, &half], &mut dec)
                    .unwrap(),
                original
                    .rational_point_on_span([2 + 2 * prior, 1], [&v, &half], &mut dec)
                    .unwrap(),
            );
        }
    }

    #[test]
    fn revolution_construction_uses_the_shared_allowance_and_deadline() {
        let origin = [Rational::zero(), Rational::zero(), Rational::zero()];
        let axis = [Rational::zero(), Rational::zero(), Rational::one()];
        let profile = meridian();
        let (result, work) = catallax_numbers::with_operation_budget(1, || {
            revolved(profile, &origin, &axis, &Decider::default())
        });
        assert!(matches!(result, Err(ImportRefusal::ResourceLimit)));
        assert!(work.exhausted);
        let mut dec = Decider::default();
        dec.set_deadline(Some(Instant::now() - Duration::from_secs(1)));
        assert!(matches!(
            revolved(meridian(), &origin, &axis, &dec),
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
