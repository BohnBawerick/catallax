//! Shared exact model-space placements for the two recipe kernels.

use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};
use catallax_recipe::{Origin, PatternLayout, Plane, Role, StepId};
use catallax_shapes::{Isometry, Pose, RPoint3, RVector3, Rotation, Vector3};

/// Places local XY on one supporting plane, oriented toward `normal_direction`.
/// Split faces may supply the same plane; differing planes are an ambiguous reference.
pub fn face_placement(
    planes: &[catallax_shapes::Plane],
    normal_direction: &RVector3,
    x_direction: &RVector3,
    offset: &Rational,
    placement: &catallax_recipe::Pose,
    dec: &mut Decider,
) -> Result<Pose, Refusal> {
    let Some(first) = planes.first() else {
        return Err(Refusal::new(
            "reference.lost-face",
            "no surviving face supplies the sketch plane",
        ));
    };
    for other in &planes[1..] {
        let parallel = first.normal.cross(&other.normal).norm_squared();
        let separation = first.normal.dot(&other.origin.minus(&first.origin));
        if crate::profile::sign(&parallel, dec)? != Sign::Zero
            || crate::profile::sign(&separation, dec)? != Sign::Zero
        {
            return Err(Refusal::new(
                "reference.ambiguous-face",
                "matching faces do not share one plane",
            ));
        }
    }
    let sense = crate::profile::sign(&first.normal.dot(&normal_direction.to_real()), dec)?;
    let normal = match sense {
        Sign::Positive => first.normal.clone(),
        Sign::Negative => first.normal.scaled(&Real::from_i64(-1)),
        Sign::Zero => {
            return Err(Refusal::new(
                "extrude.face-normal",
                "normal direction lies in the supporting plane",
            ));
        }
    };
    let rotation = Rotation::from_frame(&normal, &x_direction.to_real(), dec)?;
    let norm = first.normal.norm_squared();
    let origin = first.normal.scaled(
        &(&first
            .normal
            .dot(&first.origin.minus(&catallax_shapes::Point3::origin()))
            / &norm),
    );
    let normal = rotation.apply(&Vector3::new(Real::zero(), Real::zero(), Real::one()));
    let pose = Pose::new(
        rotation,
        origin.plus(&normal.scaled(&offset.clone().into())),
        dec,
    )?;
    let placement = crate::profile::placement(placement, dec)?;
    // Avoid algebraic zero terms when a copy does not move the tool.
    if placement.same_motion(&Pose::identity(), dec)? {
        return Ok(pose);
    }
    Ok(pose.then(&placement))
}

/// Face extrusion coordinates are local XY, not another world-space frame.
pub fn check_face_profile(pose: &Pose, dec: &mut Decider) -> Result<(), Refusal> {
    if pose.same_motion(&Pose::identity(), dec)? {
        Ok(())
    } else {
        Err(Refusal::new(
            "extrude.face-profile",
            "a face-mounted extrusion requires a local XY profile",
        ))
    }
}

/// Exact placement of one body-pattern copy, including copy zero. `angles` is
/// the plan of the recipe the pattern belongs to.
pub fn pattern_placement(
    layout: &PatternLayout,
    instance: u32,
    angles: &crate::AnglePlan,
    dec: &mut Decider,
) -> Result<Isometry, Refusal> {
    if layout.count() == 0 {
        return Err(Refusal::new(
            "pattern.zero-count",
            "a pattern requires at least one copy",
        ));
    }
    if instance >= layout.count() {
        return Err(Refusal::new(
            "pattern.instance",
            "copy index is outside the pattern",
        ));
    }
    let n = Rational::from_i64(i64::from(instance));
    match layout {
        PatternLayout::Linear { vector, .. } => {
            let [x, y, z] = vector.0.each_ref().map(|v| v.value() * &n);
            Ok(Isometry::translation(RVector3::new(x, y, z)))
        }
        PatternLayout::Circular { axis, angle, .. } => {
            let [x, y, z] = axis.point.0.each_ref().map(|v| v.value().clone());
            let [dx, dy, dz] = axis.direction.0.each_ref().map(|v| v.value().clone());
            let turn = angles.angle(angle.value(), dec)?.times(i64::from(instance));
            Isometry::turning(
                &RPoint3::new(x, y, z),
                &RVector3::new(dx, dy, dz),
                &turn,
                dec,
            )
        }
    }
}

/// Exact reflection in a recipe plane with a normal of any nonzero length.
pub fn mirror_placement(plane: &Plane) -> Result<Isometry, Refusal> {
    let [x, y, z] = plane.point.0.each_ref().map(|v| v.value().clone());
    let [dx, dy, dz] = plane.normal.0.each_ref().map(|v| v.value().clone());
    Isometry::reflection(&RPoint3::new(x, y, z), &RVector3::new(dx, dy, dz))
}

/// Origin of a copied completed body. Copy zero retains its seed origins.
pub fn copy_origin(step: &StepId, instance: u32, source: &Origin) -> Origin {
    if instance == 0 {
        source.clone()
    } else {
        Origin {
            step: step.clone(),
            role: Role::Copy {
                instance,
                of: Box::new(source.clone()),
            },
        }
    }
}

/// Whether every two copies of a circular pattern are further apart than the
/// modelling tolerance, read from a box round its seed.
///
/// A seed strictly inside a sector of one step about the axis has each copy
/// strictly inside its own sector, and sectors that turn no more than once
/// round do not overlap. A `false` answer proves nothing.
pub(crate) fn copies_apart(
    layout: &PatternLayout,
    seed: &catallax_measure::BoundingBox,
    angles: &crate::AnglePlan,
    dec: &mut Decider,
) -> Result<bool, Refusal> {
    let PatternLayout::Circular { axis, count, angle } = layout else {
        return Ok(false);
    };
    let turn = angles.angle(&angle.value().abs(), dec)?;
    let [low, high] = turn
        .difference_degrees()
        .each_ref()
        .map(|by| turn.asked_degrees() + by);
    if low.sign() != Sign::Positive
        || &high * &Rational::from_i64(i64::from(*count)) > Rational::from_i64(360)
    {
        return Ok(false);
    }
    let point = axis.point.0.each_ref().map(|x| x.value().clone());
    let direction = axis.direction.0.each_ref().map(|x| x.value().clone());
    let dot = |a: &[Rational; 3], b: &[Rational; 3]| {
        &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
    };
    let norm = dot(&direction, &direction);
    // The seed's middle, seen from the axis.
    let middle: [Rational; 3] =
        std::array::from_fn(|i| &(&seed.min[i] + &seed.max[i]).mul_pow2(-1) - &point[i]);
    let share = &dot(&middle, &direction) / &norm;
    let out: [Rational; 3] = std::array::from_fn(|i| &middle[i] - &(&direction[i] * &share));
    let reach = dot(&out, &out);
    if reach.is_zero() {
        return Ok(false);
    }
    let side: [Rational; 3] = std::array::from_fn(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        &(&direction[j] * &out[k]) - &(&direction[k] * &out[j])
    });
    dec.charge_counted(|_| {
        let ball = |value: &Rational| Ball::from_rational(value, 128);
        let half = &ball(&low).hull(&ball(&high)) * &Ball::pi(128);
        let half = half.checked_div(&ball(&Rational::from_i64(360)))?;
        let (sine, cosine) = (half.sin(), half.cos());
        let out_length = ball(&reach).sqrt()?;
        let side_length = ball(&(&reach * &norm)).sqrt()?;
        let tolerance = catallax_numbers::ModellingTolerance::default();
        // The sector is convex, so the box's corners decide.
        Some((0..8).all(|corner: usize| {
            let from: [Rational; 3] = std::array::from_fn(|i| {
                let end = if corner >> i & 1 == 0 {
                    &seed.min[i]
                } else {
                    &seed.max[i]
                };
                end - &point[i]
            });
            let (Some(x), Some(y)) = (
                ball(&dot(&from, &out)).checked_div(&out_length),
                ball(&dot(&from, &side).abs()).checked_div(&side_length),
            ) else {
                return false;
            };
            (&(&x * &sine) - &(&y * &cosine)).lo() > *tolerance.millimetres()
        }))
    })
    .map(|answer| answer.unwrap_or(false))
}
