use super::*;
use catallax_numbers::{Real, Sign, StrictSign};

struct BoundaryUpdate {
    vertices: BTreeMap<String, Vertex>,
    curves: BTreeMap<String, Curve>,
    intersection_error_upper_mm: Rational,
}

pub(super) fn move_face(
    faces: &mut [Face],
    key: &str,
    translation: &Vec3,
    turn: Option<&Turn>,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let selected = index(faces, key)?;
    if let Some(turn) = turn {
        return turn_face(faces, selected, translation, turn, tolerance_mm, dec);
    }
    let mut surface = faces[selected].surface.clone();
    let frame = match &mut surface {
        Surface::Plane(p) | Surface::Cylinder(p, _) => p,
        _ => {
            return Err(bad(
                "direct.support-family",
                "move requires a planar or cylindrical support",
            ));
        }
    };
    frame.origin = a::offset(&frame.origin, translation, &Rational::one(), '+', dec)?;
    replace(faces, key, &surface, dec)
}

/// A plane turned by a built angle about a line and then translated. Its equation is exact when
/// the turned plane has a rational one; otherwise it is rounded, and the two
/// residuals bound how far it lies from the exact plane.
struct TurnedPlane {
    placement: Placement,
    /// Bounds on each component's rounding in the exact normal scaled so that
    /// its largest component is plus or minus one.
    normal_error: Vec3,
    /// Bound on the rounding of the scaled equation's right-hand side.
    offset_error: Rational,
}

/// Turns a planar support and reconstructs its boundary. The turn carries the
/// face's orientation with it, so the face keeps its sense.
fn turn_face(
    faces: &mut [Face],
    selected: usize,
    translation: &Vec3,
    turn: &Turn,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let Surface::Plane(old) = &faces[selected].surface else {
        return Err(bad(
            "direct.support-family",
            "a turn requires a planar support",
        ));
    };
    let angle = catallax_numbers::Angle::near(&turn.angle_degrees, dec)?;
    let turned = turned_plane(old, turn, &angle, translation, tolerance_mm, dec)?;
    let update = plane_vertices(faces, selected, old, &turned.placement, dec)?;
    // The scaled exact normal has a component of size one, so the residual of
    // its equation at a point bounds that point's distance from the exact
    // plane. The residual is linear, so the moved face's corners bound it.
    // The face is built at `angle`, not at the asked one. The difference moves a
    // point by at most its size in radians times the point's distance from the
    // turning line, which its distance from one point of that line bounds. A
    // degree is less than 11/630 of a radian.
    let [low, high] = angle.difference_degrees();
    let off = a::arithmetic(
        &low.abs().max(high.abs()),
        &Rational::from_ratio(11, 630).expect("fixed denominator"),
        '*',
        dec,
    )?;
    let hinge = a::offset(&turn.origin_mm, translation, &Rational::one(), '+', dec)?;
    let mut offset_error = Rational::zero();
    for vertex in update.vertices.values() {
        let mut residual = turned.offset_error.clone();
        if !off.is_zero() {
            for coordinate in &a::sub(&vertex.point, &hinge, dec)? {
                let term = a::arithmetic(&off, &coordinate.abs(), '*', dec)?;
                residual = a::arithmetic(&residual, &term, '+', dec)?;
            }
        }
        for (error, coordinate) in turned.normal_error.iter().zip(&vertex.point) {
            if !error.is_zero() {
                let term = a::arithmetic(error, &coordinate.abs(), '*', dec)?;
                residual = a::arithmetic(&residual, &term, '+', dec)?;
            }
        }
        offset_error = a::maximum(offset_error, residual, dec)?;
    }
    update_vertices(faces, &update.vertices, &update.curves, dec)?;
    faces[selected].surface = Surface::Plane(turned.placement);
    Ok(accuracy(offset_error, update.intersection_error_upper_mm))
}

fn turned_plane(
    old: &Placement,
    turn: &Turn,
    angle: &catallax_numbers::Angle,
    translation: &Vec3,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<TurnedPlane, ImportError> {
    let axis = &turn.axis;
    let square = a::dot(axis, axis, dec)?;
    if square.is_zero() {
        return Err(bad("direct.turn-axis", "the turning axis has no direction"));
    }
    let [sine, cosine] = angle.sin_cos(dec)?;
    let length = Real::from(square.clone()).sqrt();
    let versine = &Real::one() - &cosine;
    // Rodrigues' formula with an axis of any length.
    let turned = |v: &Vec3, dec: &mut Decider| -> Result<[Real; 3], ImportError> {
        let across = a::cross(axis, v, dec)?;
        let along = a::arithmetic(&a::dot(axis, v, dec)?, &square, '/', dec)?;
        let mut result = [Real::zero(), Real::zero(), Real::zero()];
        for (i, value) in result.iter_mut().enumerate() {
            let parallel = a::arithmetic(&axis[i], &along, '*', dec)?;
            *value = &(&(&Real::from(v[i].clone()) * &cosine)
                + &(&(&Real::from(across[i].clone()) * &sine) / &length))
                + &(&Real::from(parallel) * &versine);
        }
        Ok(result)
    };
    let normal = turned(&old.axis, dec)?;
    let relative = turned(&a::sub(&old.origin, &turn.origin_mm, dec)?, dec)?;
    let shift = a::offset(&turn.origin_mm, translation, &Rational::one(), '+', dec)?;
    let point: [Real; 3] = std::array::from_fn(|i| &relative[i] + &Real::from(shift[i].clone()));
    // Scale by the largest normal component, which cannot vanish.
    let coarse = Rational::parse("0.015625").expect("constant");
    let mut pivot: Option<(usize, StrictSign, Rational)> = None;
    for (i, value) in normal.iter().enumerate() {
        let ball = dec.enclose_sign(value, &coarse)?;
        if let Some(sign) = ball.sign() {
            let size = ball.mid().abs();
            if pivot.as_ref().is_none_or(|(_, _, best)| size > *best) {
                pivot = Some((i, sign, size));
            }
        }
    }
    let Some((pivot, sign, _)) = pivot else {
        return Err(bad(
            "direct.normal",
            "the turned normal could not be separated from zero",
        ));
    };
    let width = a::arithmetic(tolerance_mm, &Rational::from_i64(1 << 40), '/', dec)?;
    let rounded = |value: &Real, dec: &mut Decider| -> Result<[Rational; 2], ImportError> {
        if let Some(exact) = dec.rational_value(value)? {
            return Ok([exact, Rational::zero()]);
        }
        let ball = dec.enclose(value, &width)?;
        Ok([ball.mid(), ball.rad()])
    };
    let mut scaled = [Rational::zero(), Rational::zero(), Rational::zero()];
    let mut normal_error = scaled.clone();
    let mut right = Real::zero();
    for i in 0..3 {
        let exact = if i == pivot {
            Real::one()
        } else {
            &normal[i] / &normal[pivot]
        };
        right = &right + &(&exact * &point[i]);
        let [value, error] = if i == pivot {
            [Rational::one(), Rational::zero()]
        } else {
            rounded(&exact, dec)?
        };
        scaled[i] = value;
        normal_error[i] = error;
    }
    let [right, offset_error] = rounded(&right, dec)?;
    // Keep the turned normal's direction, so the face keeps its sense.
    let (axis, right) = if sign == StrictSign::Negative {
        (scaled.map(|v| -&v), -&right)
    } else {
        (scaled, right)
    };
    let norm = a::dot(&axis, &axis, dec)?;
    let lift = a::arithmetic(
        &a::arithmetic(&right, &a::dot(&axis, &old.origin, dec)?, '-', dec)?,
        &norm,
        '/',
        dec,
    )?;
    let origin = a::offset(&old.origin, &axis, &lift, '+', dec)?;
    let along = a::arithmetic(&a::dot(&axis, &old.ref_dir, dec)?, &norm, '/', dec)?;
    let mut ref_dir = a::offset(&old.ref_dir, &axis, &along, '-', dec)?;
    if crate::exact::is_zero(&ref_dir) {
        // The pivot component of the axis is one, so this vector is not parallel.
        let across = std::array::from_fn(|i| Rational::from_i64(i64::from(i != pivot)));
        ref_dir = a::cross(&axis, &across, dec)?;
    }
    Ok(TurnedPlane {
        placement: Placement {
            origin,
            axis,
            ref_dir,
        },
        normal_error,
        offset_error,
    })
}

pub(super) fn offset(
    faces: &mut [Face],
    key: &str,
    distance: &Rational,
    options: &n::NumericalOptions,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let selected = index(faces, key)?;
    let signed = if faces[selected].same_sense {
        distance.clone()
    } else {
        -distance
    };
    let mut surface = faces[selected].surface.clone();
    let offset_error_upper_mm = match &mut surface {
        Surface::Plane(p) => {
            let (scale, error) = normal_step(p, &signed, dec)?;
            p.origin = a::offset(&p.origin, &p.axis, &scale, '+', dec)?;
            error
        }
        Surface::Cylinder(_, radius) => {
            *radius = a::arithmetic(radius, &signed, '+', dec)?;
            if radius.sign() != Sign::Positive {
                return Err(bad(
                    "direct.radius",
                    "offset would collapse or reverse the cylindrical support",
                ));
            }
            Rational::zero()
        }
        _ => {
            return Err(bad(
                "direct.support-family",
                "offset requires a planar or cylindrical support",
            ));
        }
    };
    let endpoints = replace(faces, key, &surface, dec)?;
    let intersection_error_upper_mm = match endpoints {
        Construction::Rational => Rational::zero(),
        Construction::Numerical {
            intersection_error_upper_mm,
            ..
        } => intersection_error_upper_mm,
    };
    if offset_error_upper_mm > options.tolerance_mm
        || intersection_error_upper_mm > options.tolerance_mm
    {
        return Err(bad(
            "direct.offset-bound",
            "offset or endpoint construction exceeds the stated tolerance",
        ));
    }
    Ok(accuracy(offset_error_upper_mm, intersection_error_upper_mm))
}

/// The multiple of a plane's axis that moves it by a signed distance, and a
/// bound on the error of that move when the axis has an irrational length.
fn normal_step(
    p: &Placement,
    signed: &Rational,
    dec: &mut Decider,
) -> Result<(Rational, Rational), ImportError> {
    let square = a::dot(&p.axis, &p.axis, dec)?;
    let [lo, hi] = length_bounds(&square, dec)?;
    let mid = a::arithmetic(
        &a::arithmetic(&lo, &hi, '+', dec)?,
        &Rational::from_i64(2),
        '/',
        dec,
    )?;
    let scale = a::arithmetic(signed, &mid, '/', dec)?;
    let e0 = a::arithmetic(&a::arithmetic(&scale, &lo, '*', dec)?, signed, '-', dec)?.abs();
    let e1 = a::arithmetic(&a::arithmetic(&scale, &hi, '*', dec)?, signed, '-', dec)?.abs();
    Ok((scale, a::maximum(e0, e1, dec)?))
}

/// Offsets a planar face together with the tangent blends along it, or a
/// cylindrical face together with the tori that blend it. `None` when the face
/// has no such blend.
pub(super) fn carry_offset(
    faces: &mut [Face],
    key: &str,
    distance: &Rational,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Construction>, ImportError> {
    let selected = index(faces, key)?;
    let signed = if faces[selected].same_sense {
        distance.clone()
    } else {
        -distance
    };
    let p = match &faces[selected].surface {
        Surface::Plane(p) => p,
        Surface::Cylinder(..) => return grow(faces, selected, &signed, dec),
        _ => return Ok(None),
    };
    let (scale, error) = normal_step(p, &signed, dec)?;
    let translation = a::offset(
        &[Rational::zero(), Rational::zero(), Rational::zero()],
        &p.axis,
        &scale,
        '+',
        dec,
    )?;
    carry(faces, key, &translation, error, tolerance_mm, dec)
}

/// Moves a planar face by one translation together with the tangent blends
/// that run along it, which keep their radii. Every other face that the face or
/// its blends touch must contain the translation, so it stays in place while
/// its edges stretch or shrink. `None` when the face is not planar or has no
/// such blend.
pub(super) fn carry(
    faces: &mut [Face],
    key: &str,
    translation: &Vec3,
    offset_error_upper_mm: Rational,
    tolerance_mm: &Rational,
    dec: &mut Decider,
) -> Result<Option<Construction>, ImportError> {
    let selected = index(faces, key)?;
    if !matches!(faces[selected].surface, Surface::Plane(_)) {
        return Ok(None);
    }
    let ownership = owners(faces, dec)?;
    let mut carried = BTreeSet::from([selected]);
    for i in 0..faces.len() {
        if let Some(blend) = super::removal::blend(faces, i, &ownership, tolerance_mm, dec)?
            && blend.supports.contains(&selected)
        {
            carried.insert(i);
        }
    }
    if carried.len() == 1 {
        return Ok(None);
    }
    let incidence = vertex_owners(faces, dec)?;
    let mut vertices = BTreeMap::new();
    for i in &carried {
        for (name, mut vertex) in selected_vertices(&faces[*i]) {
            if let std::collections::btree_map::Entry::Vacant(slot) = vertices.entry(name) {
                vertex.point = a::offset(&vertex.point, translation, &Rational::one(), '+', dec)?;
                slot.insert(vertex);
            }
        }
    }
    for name in vertices.keys() {
        for j in incidence[name].iter().filter(|j| !carried.contains(j)) {
            let contains = match &faces[*j].surface {
                Surface::Plane(p) => a::dot(&p.axis, translation, dec)?.is_zero(),
                Surface::Cylinder(c, _) => parallel(&c.axis, translation, dec)?,
                _ => false,
            };
            if !contains {
                return Err(bad(
                    "direct.neighbourhood",
                    "a face beside a carried blend must contain the move",
                ));
            }
        }
    }
    // A remaining edge with one moved end keeps its direction from the other.
    for (j, face) in faces.iter().enumerate() {
        if carried.contains(&j) {
            continue;
        }
        for edge in face.loops.iter().flat_map(|b| &b.edges) {
            dec.charge_work(1)?;
            let (from, far) = match (
                vertices.contains_key(&edge.start.name),
                vertices.contains_key(&edge.end.name),
            ) {
                (true, false) => (&edge.start, &edge.end.point),
                (false, true) => (&edge.end, &edge.start.point),
                _ => continue,
            };
            let before = a::sub(&from.point, far, dec)?;
            let after = a::sub(&vertices[&from.name].point, far, dec)?;
            if a::dot(&before, &after, dec)?.sign() != Sign::Positive {
                return Err(bad(
                    "direct.topology-change",
                    "the move passes the far end of a remaining edge",
                ));
            }
        }
    }
    let mut curves = BTreeMap::new();
    for i in &carried {
        for edge in faces[*i].loops.iter().flat_map(|b| &b.edges) {
            let curve = match &edge.curve {
                Curve::Line(origin, direction) => Curve::Line(
                    a::offset(origin, translation, &Rational::one(), '+', dec)?,
                    direction.clone(),
                ),
                Curve::Circle(frame, radius) => {
                    let mut next = frame.clone();
                    next.origin =
                        a::offset(&frame.origin, translation, &Rational::one(), '+', dec)?;
                    Curve::Circle(next, radius.clone())
                }
                Curve::Ellipse(frame, major, minor) => {
                    let mut next = frame.clone();
                    next.origin =
                        a::offset(&frame.origin, translation, &Rational::one(), '+', dec)?;
                    Curve::Ellipse(next, major.clone(), minor.clone())
                }
                Curve::Hyperbola(frame, major, minor) => {
                    let mut next = frame.clone();
                    next.origin =
                        a::offset(&frame.origin, translation, &Rational::one(), '+', dec)?;
                    Curve::Hyperbola(next, major.clone(), minor.clone())
                }
                _ => {
                    return Err(bad(
                        "direct.boundary-curve",
                        "a carried edge must be a line, circle or ellipse",
                    ));
                }
            };
            curves.insert(edge.edge.clone(), curve);
        }
    }
    for i in &carried {
        let (Surface::Plane(frame) | Surface::Cylinder(frame, _)) = &mut faces[*i].surface else {
            unreachable!("carried faces are planes and cylinders");
        };
        frame.origin = a::offset(&frame.origin, translation, &Rational::one(), '+', dec)?;
    }
    update_vertices(faces, &vertices, &curves, dec)?;
    Ok(Some(accuracy(offset_error_upper_mm, Rational::zero())))
}

/// Changes a cylinder's radius by `delta` together with the coaxial tori that
/// blend it into its neighbours, such as a fillet round a boss's base. Each
/// torus keeps its tube radius and grows with the cylinder, and so do its other
/// rims, on planes across the axis that stay. A seam across a torus's tube, a
/// meridian as a writer closes the periodic face with, moves out with the
/// tube's centre circle. `None` when the face has no such torus.
fn grow(
    faces: &mut [Face],
    selected: usize,
    delta: &Rational,
    dec: &mut Decider,
) -> Result<Option<Construction>, ImportError> {
    let Surface::Cylinder(axis, radius) = &faces[selected].surface else {
        return Ok(None);
    };
    let ownership = owners(faces, dec)?;
    let mut grown = BTreeSet::from([selected]);
    for edge in faces[selected].loops.iter().flat_map(|b| &b.edges) {
        for j in ownership[&edge.edge].iter().copied() {
            if let Surface::Torus(torus, major, minor) = &faces[j].surface
                && super::removal::coaxial(axis, torus, dec)?
            {
                // A blend touches the cylinder along a whole parallel.
                let gap = a::arithmetic(major, radius, '-', dec)?;
                if gap.abs() != *minor {
                    return Err(bad(
                        "direct.fillet-tangency",
                        "a torus beside the cylinder must be tangent to it",
                    ));
                }
                grown.insert(j);
            }
        }
    }
    if grown.len() == 1 {
        return Ok(None);
    }
    if a::arithmetic(radius, delta, '+', dec)?.sign() != Sign::Positive {
        return Err(bad(
            "direct.radius",
            "offset would collapse or reverse the cylindrical support",
        ));
    }
    let square = a::dot(&axis.axis, &axis.axis, dec)?;
    let mut vertices = BTreeMap::new();
    let mut curves = BTreeMap::new();
    for i in &grown {
        for edge in faces[*i].loops.iter().flat_map(|b| &b.edges) {
            dec.charge_work(1)?;
            match &edge.curve {
                Curve::Circle(frame, rim) if super::removal::coaxial(axis, frame, dec)? => {
                    let next = a::arithmetic(rim, delta, '+', dec)?;
                    if next.sign() != Sign::Positive {
                        return Err(bad("direct.radius", "a grown rim would collapse"));
                    }
                    let scale = a::arithmetic(&next, rim, '/', dec)?;
                    for vertex in [&edge.start, &edge.end] {
                        let along = a::arithmetic(
                            &a::dot(&a::sub(&vertex.point, &axis.origin, dec)?, &axis.axis, dec)?,
                            &square,
                            '/',
                            dec,
                        )?;
                        let centre = a::offset(&axis.origin, &axis.axis, &along, '+', dec)?;
                        let radial = a::sub(&vertex.point, &centre, dec)?;
                        let point = a::offset(&centre, &radial, &scale, '+', dec)?;
                        vertices.insert(
                            vertex.name.clone(),
                            Vertex {
                                name: vertex.name.clone(),
                                point,
                            },
                        );
                    }
                    curves.insert(edge.edge.clone(), Curve::Circle(frame.clone(), next));
                    // A rim leaving the grown faces lies on a plane across the axis.
                    for j in ownership[&edge.edge].iter().filter(|j| !grown.contains(j)) {
                        let Surface::Plane(cap) = &faces[*j].surface else {
                            return Err(bad(
                                "direct.neighbourhood",
                                "a grown rim may leave only onto a plane across the axis",
                            ));
                        };
                        if !parallel(&cap.axis, &axis.axis, dec)? {
                            return Err(bad(
                                "direct.neighbourhood",
                                "a grown rim may leave only onto a plane across the axis",
                            ));
                        }
                    }
                }
                Curve::Line(_, direction)
                    if parallel(direction, &axis.axis, dec)?
                        && ownership[&edge.edge].iter().all(|j| grown.contains(j)) => {}
                Curve::Circle(frame, tube)
                    if ownership[&edge.edge].iter().all(|j| grown.contains(j))
                        && meridian(&faces[*i].surface, frame, tube, dec)? =>
                {
                    // A seam across the tube: it keeps its radius, and its
                    // centre and ends move out along the radial direction of
                    // its plane, by delta, as the tube's centre circle does.
                    let Surface::Torus(torus, major, _) = &faces[*i].surface else {
                        unreachable!("a meridian lies on a torus");
                    };
                    let radial = a::sub(&frame.origin, &torus.origin, dec)?;
                    let step = a::arithmetic(delta, major, '/', dec)?;
                    let mut next = frame.clone();
                    next.origin = a::offset(&frame.origin, &radial, &step, '+', dec)?;
                    // An end on a rim is placed by the rim, which reads it the
                    // same way when it lies exactly on both.
                    for vertex in [&edge.start, &edge.end] {
                        let point = a::offset(&vertex.point, &radial, &step, '+', dec)?;
                        vertices.entry(vertex.name.clone()).or_insert(Vertex {
                            name: vertex.name.clone(),
                            point,
                        });
                    }
                    curves.insert(edge.edge.clone(), Curve::Circle(next, tube.clone()));
                }
                _ => {
                    return Err(bad(
                        "direct.boundary-curve",
                        "a grown face needs coaxial circular rims and straight seams",
                    ));
                }
            }
        }
    }
    for i in &grown {
        match &mut faces[*i].surface {
            Surface::Cylinder(_, radius) | Surface::Torus(_, radius, _) => {
                *radius = a::arithmetic(radius, delta, '+', dec)?;
            }
            _ => unreachable!("grown faces are a cylinder and tori"),
        }
    }
    for i in &grown {
        if let Surface::Torus(_, major, minor) = &faces[*i].surface
            && major <= minor
        {
            return Err(bad(
                "direct.radius",
                "a grown fillet would no longer be a ring torus",
            ));
        }
    }
    update_vertices(faces, &vertices, &curves, dec)?;
    Ok(Some(Construction::Rational))
}

/// Whether a circle is a meridian of a torus: a circle of the tube's radius
/// whose centre is on the tube's centre circle and whose plane holds the axis.
fn meridian(
    surface: &Surface,
    circle: &Placement,
    radius: &Rational,
    dec: &mut Decider,
) -> Result<bool, ImportError> {
    let Surface::Torus(torus, major, minor) = surface else {
        return Ok(false);
    };
    if radius != minor {
        return Ok(false);
    }
    let radial = a::sub(&circle.origin, &torus.origin, dec)?;
    Ok(a::dot(&radial, &torus.axis, dec)?.is_zero()
        && a::dot(&radial, &radial, dec)? == a::arithmetic(major, major, '*', dec)?
        && a::dot(&circle.axis, &torus.axis, dec)?.is_zero()
        && a::dot(&circle.axis, &radial, dec)?.is_zero())
}

pub(super) fn replace(
    faces: &mut [Face],
    key: &str,
    surface: &Surface,
    dec: &mut Decider,
) -> Result<Construction, ImportError> {
    let selected = index(faces, key)?;
    let update = match (&faces[selected].surface, surface) {
        (Surface::Plane(old), Surface::Plane(new)) => {
            plane_vertices(faces, selected, old, new, dec)?
        }
        (Surface::Cylinder(old, r0), Surface::Cylinder(new, r1)) => {
            cylinder_vertices(faces, selected, old, r0, new, r1, dec)?
        }
        _ => {
            return Err(bad(
                "direct.support-family",
                "replacement preserves the planar or cylindrical support family",
            ));
        }
    };
    if let (Surface::Plane(old), Surface::Plane(new)) = (&faces[selected].surface, surface)
        && a::dot(&old.axis, &new.axis, dec)?.sign() == Sign::Negative
    {
        faces[selected].same_sense = !faces[selected].same_sense;
    }
    update_vertices(faces, &update.vertices, &update.curves, dec)?;
    faces[selected].surface = surface.clone();
    Ok(accuracy(
        Rational::zero(),
        update.intersection_error_upper_mm,
    ))
}

fn selected_vertices(face: &Face) -> BTreeMap<String, Vertex> {
    let mut result = BTreeMap::new();
    for boundary in &face.loops {
        for edge in &boundary.edges {
            result.insert(edge.start.name.clone(), edge.start.clone());
            result.insert(edge.end.name.clone(), edge.end.clone());
        }
        if let Some(v) = &boundary.vertex {
            result.insert(v.name.clone(), v.clone());
        }
    }
    result
}

fn project_along(
    point: &Vec3,
    direction: &Vec3,
    support: &Placement,
    dec: &mut Decider,
) -> Result<Vec3, ImportError> {
    let denominator = a::dot(direction, &support.axis, dec)?;
    if denominator.is_zero() {
        return Err(bad(
            "direct.intersection",
            "the incident direction is parallel to the replacement plane",
        ));
    }
    let delta = a::sub(&support.origin, point, dec)?;
    let scale = a::arithmetic(&a::dot(&delta, &support.axis, dec)?, &denominator, '/', dec)?;
    Ok(a::offset(point, direction, &scale, '+', dec)?)
}

fn plane_vertices(
    faces: &[Face],
    selected: usize,
    old: &Placement,
    new: &Placement,
    dec: &mut Decider,
) -> Result<BoundaryUpdate, ImportError> {
    let unchanged_normal = parallel(&old.axis, &new.axis, dec)?;
    if unchanged_normal
        && a::dot(&a::sub(&new.origin, &old.origin, dec)?, &new.axis, dec)?.is_zero()
    {
        return Err(bad(
            "direct.no-change",
            "the replacement plane is the same geometric support",
        ));
    }
    let incidence = vertex_owners(faces, dec)?;
    let mut vertices = selected_vertices(&faces[selected]);
    let mut error = Rational::zero();
    let mut cone_rims = BTreeMap::new();
    for (key, vertex) in &mut vertices {
        let adjacent: Vec<_> = incidence
            .get(key)
            .into_iter()
            .flatten()
            .copied()
            .filter(|i| *i != selected)
            .collect();
        if adjacent.len() == 2
            && adjacent
                .iter()
                .all(|i| matches!(faces[*i].surface, Surface::Plane(_)))
        {
            vertex.point = triple(
                [
                    new,
                    plane(&faces[adjacent[0]].surface)?,
                    plane(&faces[adjacent[1]].surface)?,
                ],
                dec,
            )?;
        } else if adjacent.len() == 1
            && unchanged_normal
            && matches!(
                faces[adjacent[0]].surface,
                Surface::Cone45(..) | Surface::Cone(..)
            )
        {
            // A cap on a cone: its rim slides along the cone's generators.
            let ownership = owners(faces, dec)?;
            let rim = faces[selected]
                .loops
                .iter()
                .flat_map(|b| &b.edges)
                .find(|e| {
                    (&e.start.name == key || &e.end.name == key)
                        && ownership[&e.edge].contains(&adjacent[0])
                })
                .ok_or_else(|| {
                    bad(
                        "direct.neighbourhood",
                        "a conical neighbour must meet the cap along a rim",
                    )
                })?;
            let Curve::Circle(frame, radius) = &rim.curve else {
                return Err(bad(
                    "direct.boundary-curve",
                    "a cap meets a cone along a circular rim",
                ));
            };
            let (next, next_radius) =
                cone_rim(faces, adjacent[0], &rim.edge, frame, radius, new, dec)?;
            let scale = a::arithmetic(&next_radius, radius, '/', dec)?;
            let radial = a::sub(&vertex.point, &frame.origin, dec)?;
            vertex.point = a::offset(&next.origin, &radial, &scale, '+', dec)?;
            cone_rims.insert(rim.edge.clone(), Curve::Circle(next, next_radius));
        } else if adjacent.len() == 1 && unchanged_normal {
            let Surface::Cylinder(cylinder, radius) = &faces[adjacent[0]].surface else {
                return Err(bad(
                    "direct.neighbourhood",
                    "the boundary lacks two independent adjacent planes",
                ));
            };
            if !parallel(&cylinder.axis, &new.axis, dec)? {
                return Err(bad(
                    "direct.neighbourhood",
                    "a cylindrical rim must stay perpendicular to its wall axis",
                ));
            }
            vertex.point = project_along(&vertex.point, &cylinder.axis, new, dec)?;
            error = a::maximum(
                error,
                circle_rim_error(&vertex.point, cylinder, radius, new, dec)?,
                dec,
            )?;
        } else {
            return Err(bad(
                "direct.neighbourhood",
                "the replacement has an ambiguous or unsupported vertex neighbourhood",
            ));
        }
    }
    let mut circles = BTreeMap::new();
    for boundary in &faces[selected].loops {
        for edge in &boundary.edges {
            if let Some(rim) = cone_rims.get(&edge.edge) {
                circles.insert(edge.edge.clone(), rim.clone());
                continue;
            }
            match &edge.curve {
                Curve::Circle(frame, radius)
                    if unchanged_normal && parallel(&frame.axis, &new.axis, dec)? =>
                {
                    let mut next = frame.clone();
                    next.origin = project_along(&frame.origin, &old.axis, new, dec)?;
                    circles.insert(edge.edge.clone(), Curve::Circle(next, radius.clone()));
                }
                Curve::Line(..) => {}
                _ => {
                    return Err(bad(
                        "direct.boundary-curve",
                        "replacement needs straight edges or perpendicular circular rims",
                    ));
                }
            }
        }
    }
    Ok(BoundaryUpdate {
        vertices,
        curves: circles,
        intersection_error_upper_mm: error,
    })
}

/// The rim of a coaxial cone after its cap moves to the plane `new`. The cone's
/// other rim, or its apex, fixes the line every rim lies on, so the new radius is
/// exact.
fn cone_rim(
    faces: &[Face],
    cone: usize,
    edge: &str,
    frame: &Placement,
    radius: &Rational,
    new: &Placement,
    dec: &mut Decider,
) -> Result<(Placement, Rational), ImportError> {
    let (Surface::Cone45(axis, _) | Surface::Cone(axis, ..)) = &faces[cone].surface else {
        return Err(bad(
            "direct.neighbourhood",
            "the rim's neighbour is not a cone",
        ));
    };
    if !parallel(&axis.axis, &new.axis, dec)?
        || !parallel(&axis.axis, &frame.axis, dec)?
        || !parallel(&axis.axis, &a::sub(&frame.origin, &axis.origin, dec)?, dec)?
    {
        return Err(bad(
            "direct.neighbourhood",
            "a conical rim must stay perpendicular to the cone's axis",
        ));
    }
    let square = a::dot(&axis.axis, &axis.axis, dec)?;
    let height = |point: &Vec3, dec: &mut Decider| -> Result<Rational, ImportError> {
        let delta = a::sub(point, &axis.origin, dec)?;
        Ok(a::arithmetic(
            &a::dot(&delta, &axis.axis, dec)?,
            &square,
            '/',
            dec,
        )?)
    };
    let mut others = Vec::new();
    for boundary in &faces[cone].loops {
        if let Some(apex) = &boundary.vertex {
            others.push((height(&apex.point, dec)?, Rational::zero()));
        }
        for other in &boundary.edges {
            if other.edge == edge {
                continue;
            }
            if let Curve::Circle(rim, r) = &other.curve
                && parallel(&rim.axis, &axis.axis, dec)?
            {
                let at = (height(&rim.origin, dec)?, r.clone());
                if !others.contains(&at) {
                    others.push(at);
                }
            }
        }
    }
    let [(far, far_radius)] = others.as_slice() else {
        return Err(bad(
            "direct.neighbourhood",
            "a moved conical rim needs exactly one other rim or apex on its cone",
        ));
    };
    let origin = project_along(&frame.origin, &axis.axis, new, dec)?;
    let before = a::arithmetic(&height(&frame.origin, dec)?, far, '-', dec)?;
    let after = a::arithmetic(&height(&origin, dec)?, far, '-', dec)?;
    if before.is_zero() || after.sign() != before.sign() {
        return Err(bad(
            "direct.topology-change",
            "the cap would reach or pass the cone's other rim or apex",
        ));
    }
    let span = a::arithmetic(radius, far_radius, '-', dec)?;
    let ratio = a::arithmetic(&after, &before, '/', dec)?;
    let next_radius = a::arithmetic(
        far_radius,
        &a::arithmetic(&span, &ratio, '*', dec)?,
        '+',
        dec,
    )?;
    if next_radius.sign() != Sign::Positive {
        return Err(bad(
            "direct.radius",
            "the moved rim would collapse on its cone",
        ));
    }
    let mut next = frame.clone();
    next.origin = origin;
    Ok((next, next_radius))
}

fn cylinder_vertices(
    faces: &[Face],
    selected: usize,
    old: &Placement,
    old_radius: &Rational,
    new: &Placement,
    new_radius: &Rational,
    dec: &mut Decider,
) -> Result<BoundaryUpdate, ImportError> {
    if new_radius.sign() != Sign::Positive || !parallel(&old.axis, &new.axis, dec)? {
        return Err(bad(
            "direct.neighbourhood",
            "cylindrical replacement requires a positive radius and parallel axis",
        ));
    }
    let square = a::dot(&old.axis, &old.axis, dec)?;
    if square.is_zero() {
        return Err(bad("direct.normal", "cylinder axis is zero"));
    }
    let delta = a::sub(&new.origin, &old.origin, dec)?;
    let axial = a::arithmetic(&a::dot(&delta, &old.axis, dec)?, &square, '/', dec)?;
    let shift = a::offset(&delta, &old.axis, &axial, '-', dec)?;
    if crate::exact::is_zero(&shift) && old_radius == new_radius {
        return Err(bad(
            "direct.no-change",
            "the replacement cylinder is the same geometric support",
        ));
    }
    let incidence = vertex_owners(faces, dec)?;
    let ownership = owners(faces, dec)?;
    let mut vertices = selected_vertices(&faces[selected]);
    let mut error = Rational::zero();
    for (key, vertex) in &mut vertices {
        let mut cap = None;
        for adjacent in incidence[key].iter().copied().filter(|i| *i != selected) {
            let plane = plane(&faces[adjacent].surface)?;
            if !parallel(&plane.axis, &old.axis, dec)? {
                return Err(bad(
                    "direct.neighbourhood",
                    "cylinder edits require perpendicular planar end supports",
                ));
            }
            cap.get_or_insert(plane);
        }
        let cap = cap.ok_or_else(|| {
            bad(
                "direct.neighbourhood",
                "a cylindrical boundary endpoint requires a planar end support",
            )
        })?;
        let relative = a::sub(&vertex.point, &old.origin, dec)?;
        let axial = a::arithmetic(&a::dot(&relative, &old.axis, dec)?, &square, '/', dec)?;
        let centre = a::offset(&old.origin, &old.axis, &axial, '+', dec)?;
        let radial = a::sub(&vertex.point, &centre, dec)?;
        let [lo, hi] = length_bounds(&a::dot(&radial, &radial, dec)?, dec)?;
        let length = a::arithmetic(
            &a::arithmetic(&lo, &hi, '+', dec)?,
            &Rational::from_i64(2),
            '/',
            dec,
        )?;
        let scale = a::arithmetic(new_radius, &length, '/', dec)?;
        let centre = a::offset(&centre, &shift, &Rational::one(), '+', dec)?;
        let point = a::offset(&centre, &radial, &scale, '+', dec)?;
        vertex.point = project_along(&point, &old.axis, cap, dec)?;
        for adjacent in incidence[key].iter().copied().filter(|i| *i != selected) {
            let cap = plane(&faces[adjacent].surface)?;
            error = a::maximum(
                error,
                circle_rim_error(&vertex.point, new, new_radius, cap, dec)?,
                dec,
            )?;
        }
    }
    let mut curves = BTreeMap::new();
    for boundary in &faces[selected].loops {
        for edge in &boundary.edges {
            match &edge.curve {
                Curve::Circle(frame, _) if parallel(&frame.axis, &old.axis, dec)? => {
                    let other = ownership[&edge.edge]
                        .iter()
                        .copied()
                        .find(|i| *i != selected)
                        .ok_or_else(|| {
                            bad(
                                "direct.neighbourhood",
                                "a circular rim requires its retained cap",
                            )
                        })?;
                    let cap = plane(&faces[other].surface)?;
                    let mut next = frame.clone();
                    next.origin = project_along(&new.origin, &new.axis, cap, dec)?;
                    curves.insert(edge.edge.clone(), Curve::Circle(next, new_radius.clone()));
                }
                Curve::Line(..) => {}
                _ => {
                    return Err(bad(
                        "direct.boundary-curve",
                        "cylinder edits require straight seams and circular end rims",
                    ));
                }
            }
        }
    }
    Ok(BoundaryUpdate {
        vertices,
        curves,
        intersection_error_upper_mm: error,
    })
}

fn length_bounds(square: &Rational, dec: &mut Decider) -> Result<[Rational; 2], ImportError> {
    if square.sign() != Sign::Positive {
        return Err(bad(
            "direct.normal",
            "a radial or normal direction has zero length",
        ));
    }
    let bits = square
        .numerator()
        .bit_length()
        .saturating_add(square.denominator().bit_length());
    dec.charge_work(
        bits.saturating_mul(bits)
            .saturating_mul(1 + u64::from(bits.max(1).ilog2())),
    )?;
    if let Some(length) = crate::exact::rational_sqrt(square) {
        return Ok([length.clone(), length]);
    }
    let (lo, hi) = a::sqrt_enclosure(square, dec)?;
    if lo.sign() != Sign::Positive {
        return Err(bad(
            "direct.normal-bound",
            "direction length could not be separated from zero",
        ));
    }
    Ok([lo, hi])
}

/// Radial and axial directions are perpendicular. Their L1 error bounds the
/// distance to the exact cylinder/cap intersection at this radial phase.
fn circle_rim_error(
    point: &Vec3,
    cylinder: &Placement,
    radius: &Rational,
    cap: &Placement,
    dec: &mut Decider,
) -> Result<Rational, ImportError> {
    let delta = a::sub(point, &cylinder.origin, dec)?;
    let square = a::dot(&cylinder.axis, &cylinder.axis, dec)?;
    let along = a::arithmetic(&a::dot(&delta, &cylinder.axis, dec)?, &square, '/', dec)?;
    let radial = a::offset(&delta, &cylinder.axis, &along, '-', dec)?;
    let radial_square = a::dot(&radial, &radial, dec)?;
    let radius_square = a::arithmetic(radius, radius, '*', dec)?;
    let mut error = if radial_square == radius_square {
        Rational::zero()
    } else {
        let (lo, hi) = a::sqrt_enclosure(&radial_square, dec)?;
        a::maximum(
            a::arithmetic(&lo, radius, '-', dec)?.abs(),
            a::arithmetic(&hi, radius, '-', dec)?.abs(),
            dec,
        )?
    };
    let separation = a::dot(&a::sub(point, &cap.origin, dec)?, &cap.axis, dec)?.abs();
    if !separation.is_zero() {
        let [lo, _] = length_bounds(&a::dot(&cap.axis, &cap.axis, dec)?, dec)?;
        error = a::arithmetic(
            &error,
            &a::arithmetic(&separation, &lo, '/', dec)?,
            '+',
            dec,
        )?;
    }
    Ok(error)
}

fn accuracy(
    offset_error_upper_mm: Rational,
    intersection_error_upper_mm: Rational,
) -> Construction {
    if offset_error_upper_mm.is_zero() && intersection_error_upper_mm.is_zero() {
        Construction::Rational
    } else {
        Construction::Numerical {
            offset_error_upper_mm,
            intersection_error_upper_mm,
        }
    }
}
