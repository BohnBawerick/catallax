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
    Circle, Curve as GeomCurve, CurveId, Ellipse, IntersectionCurve, Line, Point3, SurfaceId,
    Vector3,
};
use catallax_topology::Model;

use super::{
    BITS, Derived, Near, Section, cross, dot, enclose, enclose_vector, exact, gap, minus, near,
    near_curve, near_point, root, written_geometry,
};
use crate::build::{Builder, chains, check_on_surface, on_written_curve};
use crate::exact as rational;
use crate::{Curve, Face as StepFace, OrientedEdge, Placement, Surface, Vec3};

type Balls = [Ball; 3];

/// Whether a solid has an edge or face that only this module can place exactly.
fn applies(faces: &[StepFace]) -> bool {
    faces.iter().any(|face| {
        matches!(face.surface, Surface::Torus(..) | Surface::TorusSheet(..))
            || face
                .loops
                .iter()
                .flat_map(|bound| &bound.edges)
                .any(|edge| matches!(edge.curve, Curve::Ellipse(..) | Curve::Hyperbola(..)))
    })
}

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
                if matches!(edge.curve, Curve::BSpline(_) | Curve::Retained(_)) {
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

pub(super) fn derive(faces: &[StepFace], dec: &mut Decider) -> Result<Option<Derived>, Refusal> {
    if !applies(faces) || super::cleanup_suffices(faces) {
        return Ok(None);
    }
    let Some(found) = joints(faces) else {
        return Ok(None);
    };
    dec.charge_work(found.len() as u64)?;
    let placed = |edge: &OrientedEdge, users: &[usize]| {
        matches!(edge.curve, Curve::Line(..) | Curve::Circle(..))
            && users
                .iter()
                .all(|&index| check_on_surface(&faces[index], edge).is_ok())
    };
    let on_written = |edge: &OrientedEdge| {
        [&edge.start.point, &edge.end.point]
            .iter()
            .all(|p| on_written_curve(&edge.curve, p))
    };
    if found
        .values()
        .all(|(edge, users)| placed(edge, users) && on_written(edge))
    {
        return Ok(None);
    }

    let mut model = Model::new();
    let carriers = {
        let mut builder = Builder::with_deadline(&mut model, true, None);
        faces
            .iter()
            .map(|face| builder.surface(face))
            .collect::<Result<Vec<_>, _>>()
    };
    let Ok(carriers) = carriers else {
        return Ok(None);
    };
    let surfaces: Vec<SurfaceId> = carriers
        .iter()
        .map(|carrier| model.geom_mut().add_surface(carrier.clone()))
        .collect();

    let mut joints: BTreeMap<&str, Joint> = BTreeMap::new();
    for (name, (edge, users)) in found {
        let pair = [users[0], users[1]];
        let (curve, built) = if placed(edge, &users) {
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
            if joint.built.is_none() && !on_written(edge) {
                let geometry = written_geometry(&edge.curve).expect("a line or circle");
                if near_curve(&geometry, &edge.start.point, dec)? != Near::Within {
                    return Ok(None);
                }
                joint.built = Some(Built::Closed(geometry));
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
        if at
            .iter()
            .all(|joint| joint.built.is_none() && on_written_curve(&joint.edge.curve, p))
        {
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
        whole: true,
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
        let Some(same) = beside(edge, &form, dec)? else {
            continue;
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
            if runs_along(&edge.curve, &enclose(&witness, dec)?, &tangent) == Some(true) {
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
        let rank = match catallax_intersect::curve_form(model.geom(), joint.curve, dec)? {
            CurveForm::Line { .. } => 0,
            CurveForm::Circle { .. } => 1,
            _ => 2,
        };
        curves.push((rank, joint.curve, joint.faces));
    }
    curves.sort_by_key(|(rank, ..)| *rank);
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
            model
                .geom_mut()
                .add_point(catallax_shapes::PointDef::Explicit(position))
        }
        None => return Ok(None),
    };
    for (_, curve, _) in &curves {
        if !matches!(
            catallax_intersect::on_curve(model.geom(), *curve, point, dec),
            Outcome::ProvenCoincident(_)
        ) {
            return Ok(None);
        }
    }
    for &face in &faces {
        if !matches!(
            model.geom().side(surfaces[face], point, dec),
            Outcome::ProvenCoincident(_)
        ) {
            return Ok(None);
        }
    }
    Ok(Some(model.geom().position(point)))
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

/// Whether a component stays within 1 nm of the written edge along all of the
/// edge, and then whether both run the same way. `None` when it does not, or
/// when that is not decided.
fn beside(edge: &OrientedEdge, form: &CurveForm, dec: &Decider) -> Result<Option<bool>, Refusal> {
    let radius = |squared: &Real| Ok::<_, Refusal>(root(&dec.enclose_at(squared, BITS)?));
    let ball = |q: &Rational| Ball::from_rational(q, BITS);
    let one = ball(&Rational::one());
    // The centre's movement and each axis vector's, times the most its
    // coefficient reaches on the arc, bound every point's movement.
    let moved = |center: Ball, x: Ball, y: Ball, reach: &Ball| {
        near(Some((&center + &(&(&x + &y) * reach)).square())) == Near::Within
    };
    Ok(match (&edge.curve, form) {
        (Curve::Line(_, direction), CurveForm::Line { origin, dir }) => {
            let line = GeomCurve::Line(Line {
                origin: origin.clone(),
                dir: dir.clone(),
            });
            for end in [&edge.start.point, &edge.end.point] {
                if near_curve(&line, end, dec)? != Near::Within {
                    return Ok(None);
                }
            }
            dot(&enclose_vector(dir, dec)?, &exact(direction))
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
            moved(center, change, &turn * &ball(r), &one).then_some(sign == StrictSign::Positive)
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
            moved(center, x, y, &one).then_some(sign == StrictSign::Positive)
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
            moved(center, x, y, &one).then_some(sign == StrictSign::Positive)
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
            (facing == (*branch == StrictSign::Positive) && moved(center, x, y, &reach))
                .then_some(same)
        }
        _ => None,
    })
}
