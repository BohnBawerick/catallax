//! Every edge and vertex of a solid rebuilt from where its faces meet.
//!
//! A file writes a hyperbola or an ellipse with rounded axes, so the written
//! curve almost never lies exactly on the cone, cylinder or flat it bounds. The
//! faces define the solid. [`derive`] takes each edge as the one curve in which
//! its two faces meet that stays within 1 nm of the written edge along its whole
//! length, and each vertex as the one point within 1 nm of the written one
//! where the edges at it meet the other faces at it. A line or circle that
//! already lies on both its faces stays as written.
//!
//! Closeness only chooses between meetings. Every rebuilt curve is an exact
//! component of its faces' intersection, and every rebuilt vertex is proved to
//! lie on each edge and each face at it. Anything left undecided refuses the
//! whole solid.

use std::collections::{BTreeMap, BTreeSet};

use catallax_intersect::{Component, CurveForm, CurveSurface, SurfacePair};
use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{
    Circle, Curve as GeomCurve, CurveId, Ellipse, IntersectionCurve, Line, Point3, PointDef,
    PointId, Surface as Carrier, SurfaceId, Vector3,
};
use catallax_topology::Model;

use super::{
    BITS, Derived, Near, Section, cross, dot, enclose, enclose_vector, exact, gap, minus,
    near_curve, near_point, root, written_geometry,
};
use crate::build::{Builder, chains, check_on_surface, on_written_curve};
use crate::exact as rational;
use crate::{Curve, Face as StepFace, OrientedEdge, Placement, Surface, Vec3};

type Balls = [Ball; 3];

/// One edge of the solid, without its seams, and the two faces it joins.
struct Joint<'f> {
    edge: &'f OrientedEdge,
    faces: [usize; 2],
    /// The curve in the working model and how the built one is made. `None`
    /// while the edge stays as written.
    curve: CurveId,
    built: Option<Built>,
}

#[derive(Clone)]
enum Built {
    Closed(GeomCurve),
    Section(Section),
}

impl Joint<'_> {
    fn ring(&self) -> bool {
        self.edge.start.point == self.edge.end.point
    }

    /// Whether a written end of the edge lies on the built edge as it is.
    fn holds(&self, p: &Vec3) -> bool {
        match &self.built {
            None => on_written_curve(&self.edge.curve, p),
            Some(_) => false,
        }
    }
}

/// The edges of a solid that join two different faces. `None` for a solid with
/// an edge used in any other way, or with a carrier or curve outside this
/// module.
fn joints(faces: &[StepFace]) -> Option<BTreeMap<&str, (&OrientedEdge, Vec<usize>)>> {
    let mut joints: BTreeMap<&str, (&OrientedEdge, Vec<usize>)> = BTreeMap::new();
    for (index, face) in faces.iter().enumerate() {
        if matches!(face.surface, Surface::BSpline(_) | Surface::Retained(_)) {
            return None;
        }
        for bound in &face.loops {
            for (edge, _) in chains(&face.name, bound.orientation, &bound.edges)
                .ok()?
                .into_iter()
                .flatten()
            {
                // Of the splines, only a closed ring is placed where its faces meet.
                if matches!(edge.curve, Curve::Retained(_))
                    || (matches!(edge.curve, Curve::BSpline(_))
                        && !crate::spline_build::closed_ring(edge))
                {
                    return None;
                }
                joints
                    .entry(&edge.edge)
                    .or_insert((edge, Vec::new()))
                    .1
                    .push(index);
            }
        }
    }
    joints
        .values()
        .all(|(_, users)| matches!(users[..], [a, b] if a != b))
        .then_some(joints)
}

/// Places every edge that does not lie on both its faces as written, then
/// every corner off its edges. `None` when there is nothing to place, or when
/// one of them has no one place.
pub(in crate::build) fn derive(
    faces: &[StepFace],
    dec: &mut Decider,
) -> Result<Option<Derived>, Refusal> {
    let Some(found) = joints(faces) else {
        return Ok(None);
    };
    dec.charge_work(found.len() as u64)?;
    let held: BTreeSet<&str> = found
        .iter()
        .filter(|(_, (edge, users))| {
            matches!(edge.curve, Curve::Line(..) | Curve::Circle(..))
                && users
                    .iter()
                    .all(|&index| check_on_surface(&faces[index], edge).is_ok())
        })
        .map(|(name, _)| *name)
        .collect();
    if found
        .iter()
        .all(|(name, (edge, _))| held.contains(name) && on_written(edge))
    {
        return Ok(None);
    }
    let Some(carriers) = carriers(faces) else {
        return Ok(None);
    };
    let mut model = Model::new();
    let surfaces: Vec<SurfaceId> = carriers
        .iter()
        .map(|carrier| model.geom_mut().add_surface(carrier.clone()))
        .collect();

    let mut joints: BTreeMap<&str, Joint> = BTreeMap::new();
    for (name, (edge, users)) in found {
        let pair = [users[0], users[1]];
        let (curve, built) = if held.contains(name) {
            let geometry = written_geometry(&edge.curve).expect("a line or circle");
            (model.geom_mut().add_curve(geometry), None)
        } else {
            match meeting(&mut model, faces, &surfaces, edge, pair, dec)? {
                Some((curve, built)) => (curve, Some(built)),
                None => return Ok(None),
            }
        };
        joints.insert(
            name,
            Joint {
                edge,
                faces: pair,
                curve,
                built,
            },
        );
    }

    // A ring has no end in the built solid. Its one written vertex only marks
    // where the file starts it, so it need not lie on the ring exactly.
    let mut corners: BTreeMap<&Vec3, BTreeSet<&str>> = BTreeMap::new();
    let mut marks: BTreeSet<&Vec3> = BTreeSet::new();
    for (&name, joint) in &mut joints {
        let edge = joint.edge;
        if joint.ring() {
            marks.insert(&edge.start.point);
            if joint.built.is_some() {
                continue;
            }
            // It has to be near the ring all the same, whether the ring stays as
            // written or is built where its faces meet.
            if !on_written(edge) {
                let Some(geometry) = written_geometry(&edge.curve) else {
                    return Ok(None);
                };
                if near_curve(&geometry, &edge.start.point, dec)? != Near::Within {
                    return Ok(None);
                }
                if joint.built.is_none() {
                    joint.built = Some(Built::Closed(geometry));
                }
            }
            continue;
        }
        // Two corners that rounding could swap or join are left alone.
        let chord = rational::sub(&edge.end.point, &edge.start.point);
        let least = &gap() * &Rational::from_i64(4);
        if rational::dot(&chord, &chord) <= &least * &least {
            return Ok(None);
        }
        for p in [&edge.start.point, &edge.end.point] {
            corners.entry(p).or_default().insert(name);
        }
    }

    let mut points = BTreeMap::new();
    let mut touched: BTreeSet<usize> = BTreeSet::new();
    for (&p, names) in &corners {
        if marks.contains(p) {
            return Ok(None);
        }
        let at: Vec<&Joint> = names.iter().map(|name| &joints[name]).collect();
        if at.iter().all(|joint| joint.holds(p)) {
            continue;
        }
        let Some(position) = corner(&mut model, &surfaces, &at, p, dec)? else {
            return Ok(None);
        };
        points.insert(p.clone(), position);
        touched.extend(at.iter().flat_map(|joint| joint.faces));
    }

    let mut derived = Derived {
        points,
        surfaces: BTreeMap::new(),
        curves: BTreeMap::new(),
        sections: BTreeMap::new(),
        faces: BTreeSet::new(),
    };
    for (name, joint) in joints {
        let Some(built) = joint.built else {
            continue;
        };
        touched.extend(joint.faces);
        match built {
            Built::Closed(geometry) => {
                derived.curves.insert(name.to_owned(), geometry);
            }
            Built::Section(section) => {
                for index in joint.faces {
                    derived
                        .surfaces
                        .insert(faces[index].name.clone(), carriers[index].clone());
                }
                derived.sections.insert(name.to_owned(), section);
            }
        }
    }
    derived.faces = touched
        .into_iter()
        .map(|index| faces[index].name.clone())
        .collect();
    Ok(Some(derived))
}

/// Whether both written ends of an edge lie on its written line or circle.
fn on_written(edge: &OrientedEdge) -> bool {
    [&edge.start.point, &edge.end.point]
        .iter()
        .all(|p| on_written_curve(&edge.curve, p))
}

/// Each face's own carrier.
fn carriers(faces: &[StepFace]) -> Option<Vec<Carrier>> {
    let mut model = Model::new();
    let mut builder = Builder::with_deadline(&mut model, true, None);
    faces
        .iter()
        .map(|face| builder.surface(face).ok())
        .collect()
}

/// The one component of two faces' intersection that stays within 1 nm of the
/// written edge, running the way the edge's written curve runs.
fn meeting(
    model: &mut Model,
    faces: &[StepFace],
    surfaces: &[SurfaceId],
    edge: &OrientedEdge,
    [a, b]: [usize; 2],
    dec: &mut Decider,
) -> Result<Option<(CurveId, Built)>, Refusal> {
    let answer = match catallax_intersect::intersect_surfaces(
        model.geom_mut(),
        surfaces[a],
        surfaces[b],
        dec,
    ) {
        Ok(answer) if answer.is_exact() => answer,
        Ok(_) => return Ok(None),
        Err(refusal) => return spent(refusal),
    };
    let SurfacePair::Meets(components) = answer.value else {
        return Ok(None);
    };
    let mut found = None;
    for component in components {
        let Component::Curve { curve, .. } = component else {
            continue;
        };
        let form = catallax_intersect::curve_form(model.geom(), curve, dec)?;
        let same = if matches!(edge.curve, Curve::BSpline(_)) {
            let Some(same) = spline_beside(model, edge, curve, dec)? else {
                continue;
            };
            same
        } else {
            let Some(same) = beside(edge, &form, dec)? else {
                continue;
            };
            same
        };
        if found.replace((curve, form, same)).is_some() {
            return Ok(None);
        }
    }
    let Some((curve, form, same)) = found else {
        return Ok(None);
    };
    if let GeomCurve::Intersection(branch) = model.geom().curve(curve).clone() {
        // The order of the two faces sets which way their meeting runs.
        for order in [[a, b], [b, a]] {
            let curve = model
                .geom_mut()
                .add_curve(GeomCurve::Intersection(IntersectionCurve {
                    surfaces: order.map(|index| surfaces[index]),
                    witness: branch.witness,
                }));
            let tangent =
                match catallax_intersect::tangent_at(model.geom(), curve, branch.witness, dec) {
                    Ok([_, leaving]) => enclose_vector(&leaving, dec)?,
                    Err(refusal) => return spent(refusal),
                };
            let witness = model.geom().position(branch.witness);
            let aligned = if matches!(edge.curve, Curve::BSpline(_)) {
                spline_runs_along(edge, &witness, &tangent, dec)?
            } else {
                runs_along(&edge.curve, &enclose(&witness, dec)?, &tangent)
            };
            if aligned == Some(true) {
                let section = Section {
                    faces: order.map(|index| faces[index].name.clone()),
                    witness,
                };
                return Ok(Some((curve, Built::Section(section))));
            }
        }
        return Ok(None);
    }
    let turned = |v: Vector3| {
        if same {
            v
        } else {
            v.scaled(&Real::from_i64(-1))
        }
    };
    let built = match form {
        CurveForm::Line { origin, dir } => GeomCurve::Line(Line {
            origin,
            dir: turned(dir),
        }),
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ref_dir,
        } => GeomCurve::Circle(Circle {
            center,
            normal: turned(normal),
            radius_sq,
            ref_dir,
        }),
        CurveForm::Ellipse {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        } => GeomCurve::Ellipse(Ellipse {
            center,
            normal: turned(normal),
            major_dir,
            major_sq,
            minor_sq,
        }),
        _ => return Ok(None),
    };
    Ok(Some((curve, Built::Closed(built))))
}

/// Whether a direction along the built curve at one of its points is the
/// written curve's own direction there.
fn runs_along(written: &Curve, at: &Balls, direction: &Balls) -> Option<bool> {
    let own = match written {
        Curve::Line(_, direction) => exact(direction),
        Curve::Circle(p, _) => cross(&exact(&p.axis), &minus(at, &exact(&p.origin))),
        Curve::Ellipse(p, a, b) => {
            // The ellipse is a circle stretched along its axes.
            let frame = Frame::written(p)?;
            let arm = minus(at, &frame.center);
            let ratio = Ball::from_rational(&(a / b), BITS);
            let x = &dot(&arm, &frame.y) * &ratio;
            let y = dot(&arm, &frame.x).checked_div(&ratio)?;
            minus(&scaled(&frame.y, &y), &scaled(&frame.x, &x))
        }
        // A branch always moves forward along its second axis.
        Curve::Hyperbola(p, ..) => cross(&exact(&p.axis), &exact(&p.ref_dir)),
        Curve::BSpline(_) | Curve::Retained(_) => return None,
    };
    Some(dot(&own, direction).sign()? == StrictSign::Positive)
}

/// An engine refusal: nothing found, unless the caller's allowance or
/// deadline ended.
fn spent<T>(refusal: Refusal) -> Result<Option<T>, Refusal> {
    if catallax_numbers::current_operation_work().exhausted {
        Err(refusal)
    } else {
        Ok(None)
    }
}

/// The exact corner within 1 nm of a written one: where an edge at it meets a
/// face at it that does not hold the edge. A corner that only parts one curve
/// into two edges goes to the nearest point of that curve. The corner is
/// proved on every edge and face at it.
fn corner(
    model: &mut Model,
    surfaces: &[SurfaceId],
    at: &[&Joint],
    p: &Vec3,
    dec: &mut Decider,
) -> Result<Option<Point3>, Refusal> {
    let faces: BTreeSet<usize> = at.iter().flat_map(|joint| joint.faces).collect();
    let mut curves = Vec::new();
    for joint in at {
        // The simplest curve gives the simplest coordinates.
        let rank: u8 = match catallax_intersect::curve_form(model.geom(), joint.curve, dec)? {
            CurveForm::Line { .. } => 0,
            CurveForm::Circle { .. } => 1,
            _ => 2,
        };
        curves.push((rank, joint.curve, joint.faces));
    }
    curves.sort_by_key(|(rank, ..)| *rank);
    let written = model
        .geom_mut()
        .add_point(PointDef::Explicit(crate::build::point(p)));
    if meets_all(model, surfaces, &curves, &faces, written, dec) {
        return Ok(Some(model.geom().position(written)));
    }
    let mut found = None;
    'search: for &(_, curve, on) in &curves {
        for &face in faces.iter().filter(|face| !on.contains(face)) {
            let answer = match catallax_intersect::intersect_curve_surface(
                model.geom_mut(),
                curve,
                surfaces[face],
                dec,
            ) {
                Ok(answer) if answer.is_exact() => answer,
                Ok(_) => continue,
                Err(refusal) => {
                    spent::<()>(refusal)?;
                    continue;
                }
            };
            let CurveSurface::Meets(hits) = answer.value else {
                continue;
            };
            let mut near = Vec::new();
            for hit in hits {
                match near_point(&model.geom().position(hit.point), p, dec)? {
                    Near::Within => near.push(hit.point),
                    Near::Unknown => return Ok(None),
                    Near::Beyond => {}
                }
            }
            if let [point] = near[..] {
                found = Some(point);
                break 'search;
            }
        }
    }
    let point = match found {
        Some(point) => point,
        None if faces.len() == 2 => {
            let form = catallax_intersect::curve_form(model.geom(), curves[0].1, dec)?;
            let Some(position) = foot(&form, p) else {
                return Ok(None);
            };
            if near_point(&position, p, dec)? != Near::Within {
                return Ok(None);
            }
            model.geom_mut().add_point(PointDef::Explicit(position))
        }
        None => return Ok(None),
    };
    Ok(meets_all(model, surfaces, &curves, &faces, point, dec)
        .then(|| model.geom().position(point)))
}

/// Whether a point is proved to lie on every edge and face at a corner.
fn meets_all(
    model: &Model,
    surfaces: &[SurfaceId],
    curves: &[(u8, CurveId, [usize; 2])],
    faces: &BTreeSet<usize>,
    point: PointId,
    dec: &mut Decider,
) -> bool {
    curves.iter().all(|(_, curve, _)| {
        matches!(
            catallax_intersect::on_curve(model.geom(), *curve, point, dec),
            Outcome::ProvenCoincident(_)
        )
    }) && faces.iter().all(|&face| {
        matches!(
            model.geom().side(surfaces[face], point, dec),
            Outcome::ProvenCoincident(_)
        )
    })
}

/// The point of a line or circle nearest a written point.
fn foot(form: &CurveForm, p: &Vec3) -> Option<Point3> {
    let p = crate::build::point(p);
    match form {
        CurveForm::Line { origin, dir } => {
            let along = &p.minus(origin).dot(dir) / &dir.norm_squared();
            Some(origin.plus(&dir.scaled(&along)))
        }
        CurveForm::Circle {
            center,
            normal,
            radius_sq,
            ..
        } => {
            let arm = p.minus(center);
            let height = &arm.dot(normal) / &normal.norm_squared();
            let flat = arm.minus(&normal.scaled(&height));
            let stretch = (radius_sq / &flat.norm_squared()).sqrt();
            Some(center.plus(&flat.scaled(&stretch)))
        }
        _ => None,
    }
}

fn scaled(v: &Balls, by: &Ball) -> Balls {
    v.each_ref().map(|c| c * by)
}

fn length(v: &Balls) -> Option<Ball> {
    root(&dot(v, v))
}

/// A direction with its length divided out.
fn unit(v: &Balls) -> Option<Balls> {
    let length = length(v)?;
    let [x, y, z] = v.each_ref().map(|c| c.checked_div(&length));
    Some([x?, y?, z?])
}

/// A written conic frame: centre, unit axes and semi-axes along them.
struct Frame {
    center: Balls,
    x: Balls,
    y: Balls,
    normal: Balls,
}

impl Frame {
    fn written(p: &Placement) -> Option<Self> {
        let normal = unit(&exact(&p.axis))?;
        let x = unit(&exact(&p.ref_dir))?;
        Some(Self {
            center: exact(&p.origin),
            y: cross(&normal, &x),
            x,
            normal,
        })
    }

    fn built(
        center: &Point3,
        normal: &Vector3,
        x: &Vector3,
        dec: &Decider,
    ) -> Result<Option<Self>, Refusal> {
        let center = enclose(center, dec)?;
        let (Some(normal), Some(x)) = (
            unit(&enclose_vector(normal, dec)?),
            unit(&enclose_vector(x, dec)?),
        ) else {
            return Ok(None);
        };
        Ok(Some(Self {
            center,
            y: cross(&normal, &x),
            x,
            normal,
        }))
    }
}

/// The distance between two semi-axis vectors that may point opposite ways,
/// and whether they point the same way.
fn axis_gap(a: &Balls, b: &Balls) -> Option<(Ball, bool)> {
    let same = dot(a, b).sign()? == StrictSign::Positive;
    let b = if same {
        b.clone()
    } else {
        scaled(b, &Ball::from_rational(&Rational::from_i64(-1), BITS))
    };
    Some((length(&minus(a, &b))?, same))
}

fn spline_curve(
    edge: &OrientedEdge,
    dec: &mut Decider,
) -> Result<Option<catallax_shapes::BSplineCurve>, Refusal> {
    let Curve::BSpline(source) = &edge.curve else {
        return Ok(None);
    };
    if source.closed != Some(true) {
        return Ok(None);
    }
    Ok(Some(source.geometry.to_curve(dec)?))
}

fn sample_spline(
    curve: &catallax_shapes::BSplineCurve,
    count: usize,
    dec: &mut Decider,
) -> Result<Vec<[f64; 3]>, Refusal> {
    let [lo, hi] = curve.domain();
    let lo = (*lo).clone();
    let hi = (*hi).clone();
    let span = &hi - &lo;
    let mut points = Vec::with_capacity(count + 1);
    for i in 0..=count {
        let fraction = Rational::from_ratio(i as i64, count as i64).expect("count is nonzero");
        let parameter = &lo + &(&span * &fraction);
        let p = curve.point_at(&Real::from_rational(parameter), dec)?;
        points.push([p.x.to_f64(), p.y.to_f64(), p.z.to_f64()]);
    }
    Ok(points)
}

fn trace_samples(
    model: &Model,
    curve: CurveId,
    dec: &mut Decider,
) -> Result<Option<Vec<[f64; 3]>>, Refusal> {
    let answer = catallax_intersect::trace(model.geom(), curve, None, None, dec);
    let trace = match answer {
        Ok(answer) if answer.is_exact() => answer.value,
        Ok(_) => return Ok(None),
        Err(refusal) => return spent(refusal),
    };
    if trace.pieces().is_empty() {
        return Ok(None);
    }
    let mut points = Vec::new();
    for piece in trace.pieces() {
        for i in 0..=16 {
            let fraction = Rational::from_ratio(i, 16).expect("denominator is nonzero");
            let p = piece.evaluate_exact(&fraction, dec)?;
            points.push([p.x.to_f64(), p.y.to_f64(), p.z.to_f64()]);
        }
    }
    Ok(Some(points))
}

fn clouds_near(a: &[[f64; 3]], b: &[[f64; 3]]) -> bool {
    let Some(first) = a.first() else {
        return false;
    };
    let [mut low, mut high] = [*first, *first];
    for p in a {
        for axis in 0..3 {
            low[axis] = low[axis].min(p[axis]);
            high[axis] = high[axis].max(p[axis]);
        }
    }
    let diameter =
        ((high[0] - low[0]).powi(2) + (high[1] - low[1]).powi(2) + (high[2] - low[2]).powi(2))
            .sqrt();
    let limit = (0.08 * diameter.max(1e-12)).powi(2);
    let nearest = |p: &[f64; 3], cloud: &[[f64; 3]]| {
        cloud
            .iter()
            .any(|q| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2) <= limit)
    };
    a.iter().all(|p| nearest(p, b)) && b.iter().all(|q| nearest(q, a))
}

fn spline_beside(
    model: &Model,
    edge: &OrientedEdge,
    curve: CurveId,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    if edge.start.point != edge.end.point {
        return Ok(None);
    }
    let Some(written) = spline_curve(edge, dec)? else {
        return Ok(None);
    };
    let written = sample_spline(&written, 96, dec)?;
    let Some(exact) = trace_samples(model, curve, dec)? else {
        return Ok(None);
    };
    Ok(if clouds_near(&written, &exact) {
        same_way_round(&written, &exact)
    } else {
        None
    })
}

/// Whether two rings' points, each in the order of its curve, go round the same
/// way. A closed edge has no second corner to say it by.
fn same_way_round(written: &[[f64; 3]], exact: &[[f64; 3]]) -> Option<bool> {
    let nearest = |p: &[f64; 3]| {
        let square = |q: &[f64; 3]| (0..3).map(|i| (p[i] - q[i]).powi(2)).sum::<f64>();
        (0..exact.len()).min_by(|&a, &b| square(&exact[a]).total_cmp(&square(&exact[b])))
    };
    let count = exact.len() as i64;
    let mut travel = 0;
    for pair in written.windows(2) {
        let step = (nearest(&pair[1])? as i64 - nearest(&pair[0])? as i64).rem_euclid(count);
        travel += if step > count / 2 { step - count } else { step };
    }
    (travel != 0).then_some(travel > 0)
}

fn spline_runs_along(
    edge: &OrientedEdge,
    witness: &Point3,
    direction: &Balls,
    dec: &mut Decider,
) -> Result<Option<bool>, Refusal> {
    let Some(spline) = spline_curve(edge, dec)? else {
        return Ok(None);
    };
    let [lo, hi] = spline.domain();
    let lo = (*lo).clone();
    let hi = (*hi).clone();
    let span = &hi - &lo;
    let target = [witness.x.to_f64(), witness.y.to_f64(), witness.z.to_f64()];
    let mut best = (Rational::from_i64(0), f64::INFINITY);
    for i in 0..=128 {
        let fraction = Rational::from_ratio(i, 128).expect("denominator is nonzero");
        let parameter = &lo + &(&span * &fraction);
        let p = spline.point_at(&Real::from_rational(parameter.clone()), dec)?;
        let distance = (p.x.to_f64() - target[0]).powi(2)
            + (p.y.to_f64() - target[1]).powi(2)
            + (p.z.to_f64() - target[2]).powi(2);
        if distance < best.1 {
            best = (parameter, distance);
        }
    }
    let step = &span / &Rational::from_i64(1_000_000);
    let before = &best.0 - &step;
    let after = &best.0 + &step;
    let (before, after) = if before < lo {
        (lo.clone(), &lo + &step)
    } else if after > hi {
        (&hi - &step, hi.clone())
    } else {
        (before, after)
    };
    let p0 = spline.point_at(&Real::from_rational(before), dec)?;
    let p1 = spline.point_at(&Real::from_rational(after), dec)?;
    let tangent = [
        p1.x.to_f64() - p0.x.to_f64(),
        p1.y.to_f64() - p0.y.to_f64(),
        p1.z.to_f64() - p0.z.to_f64(),
    ];
    let exact = direction.each_ref().map(|c| c.mid().to_f64_nearest());
    let dot = tangent[0] * exact[0] + tangent[1] * exact[1] + tangent[2] * exact[2];
    Ok(if dot > 0.0 {
        Some(true)
    } else if dot < 0.0 {
        Some(false)
    } else {
        None
    })
}

/// Whether a component stays within 1 nm of the written edge along all of the
/// edge, and then whether both run the same way.
/// `None` when it does not, or when that is not decided.
fn beside(edge: &OrientedEdge, form: &CurveForm, dec: &Decider) -> Result<Option<bool>, Refusal> {
    let radius = |squared: &Real| Ok::<_, Refusal>(root(&dec.enclose_at(squared, BITS)?));
    let ball = |q: &Rational| Ball::from_rational(q, BITS);
    let one = ball(&Rational::one());
    // The centre's movement and each axis vector's, times the most its
    // coefficient reaches on the arc, bound every point's movement.
    let bound = |center: Ball, x: Ball, y: Ball, reach: &Ball| {
        ((&center + &(&(&x + &y) * reach)).hi() < gap()).then_some(())
    };
    Ok(match (&edge.curve, form) {
        (Curve::Line(_, direction), CurveForm::Line { origin, dir }) => {
            let line = GeomCurve::Line(Line {
                origin: origin.clone(),
                dir: dir.clone(),
            });
            let direct = enclose_vector(dir, dec)?;
            // The ends lie on the built line, and the line the file writes
            // passes them. Two lines are furthest apart at an end.
            let written = written_geometry(&edge.curve).expect("a line");
            for end in [&edge.start.point, &edge.end.point] {
                for line in [&line, &written] {
                    if near_curve(line, end, dec)? != Near::Within {
                        return Ok(None);
                    }
                }
            }
            dot(&direct, &exact(direction))
                .sign()
                .map(|sign| sign == StrictSign::Positive)
        }
        (
            Curve::Circle(p, r),
            CurveForm::Circle {
                center,
                normal,
                radius_sq,
                ..
            },
        ) => {
            // Two circles of radius r and s whose planes turn by an angle t
            // have points at the same azimuth within |r - s| + r sin t.
            let (Some(axis), Some(normal), Some(s)) = (
                unit(&exact(&p.axis)),
                unit(&enclose_vector(normal, dec)?),
                radius(radius_sq)?,
            ) else {
                return Ok(None);
            };
            let center = minus(&enclose(center, dec)?, &exact(&p.origin));
            let (Some(center), Some(turn), Some(sign)) = (
                length(&center),
                length(&cross(&axis, &normal)),
                dot(&axis, &normal).sign(),
            ) else {
                return Ok(None);
            };
            let change = &s - &ball(r);
            let change = root(&change.square()).unwrap_or(change);
            bound(center, change, &turn * &ball(r), &one).map(|()| sign == StrictSign::Positive)
        }
        (
            Curve::Circle(p, r),
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            },
        ) => {
            // A section turned by the last digit is an ellipse beside a circle.
            // On the written circle, the axes nearest the ellipse's own serve.
            let (Some(axis), Some(built), Some(a), Some(b)) = (
                unit(&exact(&p.axis)),
                Frame::built(center, normal, major_dir, dec)?,
                radius(major_sq)?,
                radius(minor_sq)?,
            ) else {
                return Ok(None);
            };
            let tilt = scaled(&axis, &dot(&built.x, &axis));
            let Some(x) = unit(&minus(&built.x, &tilt)) else {
                return Ok(None);
            };
            let Some(sign) = dot(&built.normal, &axis).sign() else {
                return Ok(None);
            };
            let y = cross(&axis, &x);
            let r = ball(r);
            let (Some(center), Some((x, _)), Some((y, _))) = (
                length(&minus(&built.center, &exact(&p.origin))),
                axis_gap(&scaled(&built.x, &a), &scaled(&x, &r)),
                axis_gap(&scaled(&built.y, &b), &scaled(&y, &r)),
            ) else {
                return Ok(None);
            };
            bound(center, x, y, &one).map(|()| sign == StrictSign::Positive)
        }
        (
            Curve::Ellipse(p, first, second),
            CurveForm::Ellipse {
                center,
                normal,
                major_dir,
                major_sq,
                minor_sq,
            },
        ) => {
            let (Some(written), Some(built), Some(a), Some(b)) = (
                Frame::written(p),
                Frame::built(center, normal, major_dir, dec)?,
                radius(major_sq)?,
                radius(minor_sq)?,
            ) else {
                return Ok(None);
            };
            let axes = [
                scaled(&written.x, &ball(first)),
                scaled(&written.y, &ball(second)),
            ];
            let [major, minor] = if first >= second {
                axes
            } else {
                let [x, y] = axes;
                [y, x]
            };
            let (Some(center), Some((x, _)), Some((y, _)), Some(sign)) = (
                length(&minus(&built.center, &written.center)),
                axis_gap(&scaled(&built.x, &a), &major),
                axis_gap(&scaled(&built.y, &b), &minor),
                dot(&built.normal, &written.normal).sign(),
            ) else {
                return Ok(None);
            };
            bound(center, x, y, &one).map(|()| sign == StrictSign::Positive)
        }
        (
            Curve::Hyperbola(p, first, second),
            CurveForm::Hyperbola {
                center,
                normal,
                axis_dir,
                transverse_sq,
                conjugate_sq,
                branch,
            },
        ) => {
            let (Some(written), Some(built), Some(a), Some(b)) = (
                Frame::written(p),
                Frame::built(center, normal, axis_dir, dec)?,
                radius(transverse_sq)?,
                radius(conjugate_sq)?,
            ) else {
                return Ok(None);
            };
            // Along the arc the cosine of the hyperbolic angle is largest at
            // an end, and the sine is smaller still.
            let mut reach = one.clone();
            for end in [&edge.start.point, &edge.end.point] {
                let Some(at) =
                    dot(&minus(&exact(end), &written.center), &written.x).checked_div(&ball(first))
                else {
                    return Ok(None);
                };
                reach = reach.hull(&at);
            }
            let reach = ball(&reach.hi());
            let (Some(center), Some((x, facing)), Some((y, same))) = (
                length(&minus(&built.center, &written.center)),
                axis_gap(&scaled(&built.x, &a), &scaled(&written.x, &ball(first))),
                axis_gap(&scaled(&built.y, &b), &scaled(&written.y, &ball(second))),
            ) else {
                return Ok(None);
            };
            // Both name the same branch, and each runs towards its own y.
            if facing != (*branch == StrictSign::Positive) {
                return Ok(None);
            }
            bound(center, x, y, &reach).map(|()| same)
        }
        _ => None,
    })
}
