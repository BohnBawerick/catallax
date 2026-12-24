//! Rounded vertices and edges rebuilt on their faces' exact carriers.
//!
//! A STEP file holds decimals. Where a curved carrier meets another at points
//! no decimal can hold, such as a plane 7 mm from the axis of a radius 10
//! cylinder, the file can only round the edges and vertices there, and the
//! rounded copies miss the carriers. The faces' carriers define the solid. An
//! edge is where its two faces meet and a vertex is where its edges meet, so
//! their written coordinates are derived values, as the architecture treats
//! rounded coordinates.
//!
//! While a [`scope`] is open, [`for_faces`] rebuilds a straight edge whose
//! written line misses one of its two faces as the one component of the faces'
//! carrier intersection that passes within 1 nm of both its written ends. It
//! rebuilds each vertex on such an edge, or off one of its written edges, as
//! the one point within 1 nm of the written one where an incident edge meets
//! another incident face. Then it proves exactly that every rebuilt vertex lies
//! on all its edges and faces. 1 nm is the architecture's near-coincidence
//! limit.
//!
//! Only what no recorded repair reads is rebuilt. Every rebuilt edge or vertex
//! touches a curved face, and a circle is never rebuilt, so planar misses and
//! refitted cylinder rims keep their recorded repairs. A solid that the
//! binary-noise cleanup alone would bring onto its carriers is left to that
//! cleanup, which records its change. A solid with a miss this cannot rebuild
//! is left as written, unless [`meeting`] rebuilds the whole of it: a solid
//! with hyperbolas, ellipses or ring faces.

use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet};
use std::rc::Rc;
use std::time::Instant;

use catallax_intersect::{Component, CurveForm, CurveSurface, SurfacePair};
use catallax_numbers::{Ball, Decider, Outcome, Rational, Real, Refusal, StrictSign};
use catallax_shapes::{
    Circle, Curve as GeomCurve, CurveId, Ellipse, Line, Point3, SurfaceId, Vector3,
};
use catallax_topology::Model;

pub(super) mod meeting;

use super::{Builder, check_on_surface, on_written_curve, point, vector};
use crate::{Curve, Face as StepFace, ImportRefusal, OrientedEdge, Placement, Surface, Vec3};

/// Bits of the distance enclosures.
const BITS: u32 = 128;

/// 1 nm in millimetres.
pub(super) fn gap() -> Rational {
    Rational::from_ratio(1, 1_000_000).expect("nonzero")
}

/// The rebuilt geometry of one solid.
#[derive(Debug)]
pub(crate) struct Derived {
    /// Exact positions by written position.
    pub points: BTreeMap<Vec3, Point3>,
    /// Carriers by face name: one refitted by [`super::refit`], or one that must
    /// stand in the model before its neighbour's edges do.
    pub surfaces: BTreeMap<String, catallax_shapes::Surface>,
    /// Exact lines by edge name, running the way the written lines run.
    pub curves: BTreeMap<String, GeomCurve>,
    /// Edges held as one component of their two faces' intersection, by edge
    /// name.
    pub sections: BTreeMap<String, Section>,
    /// Whether every edge and vertex of the solid lies exactly on its faces, so
    /// that no face needs a repair.
    pub whole: bool,
    /// Names of the faces with a rebuilt vertex or edge. Their written
    /// boundaries lie within 1 nm of the built ones, not on them.
    pub faces: BTreeSet<String>,
}

impl Derived {
    /// Whether this edge's written curve is replaced.
    pub(crate) fn replaces(&self, edge: &str) -> bool {
        self.curves.contains_key(edge) || self.sections.contains_key(edge)
    }
}

/// The component of two faces' intersection through one of its points. It runs
/// the way the intersection of the first face with the second does.
#[derive(Clone, Debug)]
pub(crate) struct Section {
    /// Names of the two faces.
    pub faces: [String; 2],
    /// A point of the component.
    pub witness: Point3,
}

/// A box grown by 1 nm on every side, for a face whose written boundary may
/// lie up to 1 nm from its built one.
pub(crate) fn widen([low, high]: [Vec3; 2]) -> [Vec3; 2] {
    let gap = gap();
    [
        low.map(|value| &value - &gap),
        high.map(|value| &value + &gap),
    ]
}

/// One solid's faces, what was rebuilt for them, and whether a refit gave it.
type Kept = (Vec<StepFace>, Option<Rc<Derived>>, bool);

thread_local! {
    static KEPT: RefCell<Option<Vec<Kept>>> = const { RefCell::new(None) };
}

/// Rebuilds rounded incidence until the outermost scope ends.
pub(crate) struct Scope(bool);

impl Drop for Scope {
    fn drop(&mut self) {
        if self.0 {
            let _ = KEPT.try_with(|kept| kept.borrow_mut().take());
        }
    }
}

pub(crate) fn scope() -> Scope {
    KEPT.with(|kept| {
        let mut kept = kept.borrow_mut();
        let outermost = kept.is_none();
        if outermost {
            *kept = Some(Vec::new());
        }
        Scope(outermost)
    })
}

/// Whether a scope is open, so that pair verdicts are kept apart from those
/// reached without it.
pub(crate) fn active() -> bool {
    KEPT.with(|kept| kept.borrow().is_some())
}

/// The rebuilt geometry of a solid with these faces, once per scope. `None`
/// outside a scope, when nothing misses, and when a miss cannot be rebuilt.
pub(crate) fn for_faces(faces: &[StepFace], deadline: Option<Instant>) -> Option<Rc<Derived>> {
    let found = KEPT.with(|kept| {
        let kept = kept.borrow();
        let kept = kept.as_ref()?;
        Some(
            kept.iter()
                .find(|(seen, ..)| seen.as_slice() == faces)
                .map(|(_, derived, _)| derived.clone()),
        )
    })?;
    if let Some(derived) = found {
        return derived;
    }
    let mut dec = Decider::default();
    dec.set_deadline(crate::request::or_import(deadline));
    let derived = derive(faces, &mut dec)
        .ok()
        .flatten()
        .or_else(|| meeting::derive(faces, &mut dec).ok().flatten())
        .map(Rc::new);
    KEPT.with(|kept| {
        if let Some(kept) = kept.borrow_mut().as_mut() {
            kept.push((faces.to_vec(), derived.clone(), false));
        }
    });
    derived
}

/// The refit these faces are built from now, `None` when they are built from
/// what is written. A verdict proved on one does not hold for another.
pub(crate) fn refit_of(faces: &[StepFace]) -> Option<Rc<Derived>> {
    KEPT.with(|kept| {
        kept.borrow()
            .as_ref()?
            .iter()
            .find(|(seen, _, refit)| *refit && seen.as_slice() == faces)
            .and_then(|(_, derived, _)| derived.clone())
    })
}

/// Builds these faces from their refit until [`forget_refits`] or the end of
/// the outermost scope.
pub(crate) fn keep_refit(faces: &[StepFace], derived: Derived) {
    KEPT.with(|kept| {
        if let Some(kept) = kept.borrow_mut().as_mut() {
            kept.retain(|(seen, ..)| seen.as_slice() != faces);
            kept.push((faces.to_vec(), Some(Rc::new(derived)), true));
        }
    });
}

/// Drops every refit, so that a later attempt starts from the written faces
/// and records each movement it makes.
pub(crate) fn forget_refits() {
    KEPT.with(|kept| {
        if let Some(kept) = kept.borrow_mut().as_mut() {
            kept.retain(|(.., refit)| !refit);
        }
    });
}

/// Where each written edge and vertex is used.
struct Uses<'f> {
    /// Each edge, and the faces that use it, once per use.
    edges: BTreeMap<&'f str, (&'f OrientedEdge, Vec<usize>)>,
    /// Each written vertex, its edges and its faces.
    ends: BTreeMap<&'f Vec3, (BTreeSet<&'f str>, BTreeSet<usize>)>,
    /// Edges whose written curve misses a face.
    missed: BTreeSet<&'f str>,
    /// Vertices off one of their written curves.
    off: BTreeSet<&'f Vec3>,
}

/// The uses and misses of a solid made only of what this module can rebuild.
fn uses(faces: &[StepFace]) -> Option<Uses<'_>> {
    let mut uses = Uses {
        edges: BTreeMap::new(),
        ends: BTreeMap::new(),
        missed: BTreeSet::new(),
        off: BTreeSet::new(),
    };
    for (index, face) in faces.iter().enumerate() {
        if !matches!(
            face.surface,
            Surface::Plane(_)
                | Surface::Cylinder(..)
                | Surface::Cone45(..)
                | Surface::Sphere(..)
                | Surface::Torus(..)
        ) {
            return None;
        }
        for bound in &face.loops {
            if bound.vertex.is_some() {
                return None;
            }
            for e in &bound.edges {
                match e.curve {
                    Curve::Line(..) | Curve::Circle(..) => match check_on_surface(face, e) {
                        Ok(()) => {}
                        Err(ImportRefusal::NotSolid { .. }) => {
                            uses.missed.insert(&e.edge);
                        }
                        Err(_) => return None,
                    },
                    // An ellipse where two curved carriers meet, such as the
                    // mitre of two rounds, has semi-axes and a frame that
                    // decimals seldom hold. On a curved face it is taken as
                    // where the face's carrier meets its neighbour's.
                    Curve::Ellipse(..) => {
                        if !matches!(face.surface, Surface::Plane(_)) {
                            uses.missed.insert(&e.edge);
                        }
                    }
                    _ => return None,
                }
                for p in [&e.start.point, &e.end.point] {
                    if !on_written_curve(&e.curve, p) {
                        uses.off.insert(p);
                    }
                    let (edges, faces) = uses.ends.entry(p).or_default();
                    edges.insert(&e.edge);
                    faces.insert(index);
                }
                uses.edges
                    .entry(&e.edge)
                    .or_insert((e, Vec::new()))
                    .1
                    .push(index);
            }
        }
    }
    Some(uses)
}

/// Whether the binary-noise cleanup alone would leave every edge and vertex
/// of the solid on its carriers. Its retry then reads the solid and records
/// the change, so nothing is rebuilt here.
fn cleanup_suffices(faces: &[StepFace]) -> bool {
    fn clean(value: &mut Rational) {
        if let Some(replacement) = crate::clean::replacement(value) {
            *value = replacement;
        }
    }
    fn placement(p: &mut Placement) {
        p.origin
            .iter_mut()
            .chain(&mut p.axis)
            .chain(&mut p.ref_dir)
            .for_each(clean);
    }
    let mut cleaned = faces.to_vec();
    for face in &mut cleaned {
        match &mut face.surface {
            Surface::Plane(p) => placement(p),
            Surface::Cylinder(p, r)
            | Surface::Cone45(p, r)
            | Surface::Sphere(p, r)
            | Surface::Cone(p, r, _) => {
                placement(p);
                clean(r);
            }
            Surface::Torus(p, major, minor) => {
                placement(p);
                clean(major);
                clean(minor);
            }
            // Neither is ever rebuilt here.
            Surface::TorusSheet(..) | Surface::BSpline(_) | Surface::Retained(_) => {}
        }
        for e in face.loops.iter_mut().flat_map(|bound| &mut bound.edges) {
            match &mut e.curve {
                Curve::Line(origin, direction) => {
                    origin.iter_mut().chain(direction).for_each(clean);
                }
                Curve::Circle(p, r) => {
                    placement(p);
                    clean(r);
                }
                Curve::Ellipse(..)
                | Curve::Hyperbola(..)
                | Curve::BSpline(_)
                | Curve::Retained(_) => {}
            }
            e.start
                .point
                .iter_mut()
                .chain(&mut e.end.point)
                .for_each(clean);
        }
    }
    uses(&cleaned).is_some_and(|uses| uses.missed.is_empty() && uses.off.is_empty())
}

fn derive(faces: &[StepFace], dec: &mut Decider) -> Result<Option<Derived>, Refusal> {
    let Some(uses) = uses(faces) else {
        return Ok(None);
    };
    if (uses.missed.is_empty() && uses.off.is_empty()) || cleanup_suffices(faces) {
        return Ok(None);
    }
    let curved = |index: &usize| !matches!(faces[*index].surface, Surface::Plane(_));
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
        .into_iter()
        .map(|carrier| model.geom_mut().add_surface(carrier))
        .collect();

    // Each missed edge: the one carrier component within 1 nm of both its ends.
    let mut rebuilt: BTreeMap<&str, (CurveId, GeomCurve)> = BTreeMap::new();
    for &name in &uses.missed {
        let (edge, users) = &uses.edges[name];
        let mut pair = users.clone();
        pair.sort_unstable();
        pair.dedup();
        let [a, b] = pair[..] else {
            return Ok(None);
        };
        let ellipse = matches!(edge.curve, Curve::Ellipse(..));
        // A closed ellipse has one vertex, which cannot choose between two
        // components that cross near it, so it is left as written.
        if users.len() != 2
            || !(curved(&a) || curved(&b))
            || !(matches!(edge.curve, Curve::Line(..)) || ellipse)
            || (ellipse && edge.start.point == edge.end.point)
        {
            return Ok(None);
        }
        let meeting = catallax_intersect::intersect_surfaces(
            model.geom_mut(),
            surfaces[a],
            surfaces[b],
            dec,
        )?;
        if !meeting.is_exact() {
            return Ok(None);
        }
        let SurfacePair::Meets(components) = meeting.value else {
            return Ok(None);
        };
        let mut found = None;
        for component in components {
            let Component::Curve { curve, .. } = component else {
                continue;
            };
            let geometry = match catallax_intersect::curve_form(model.geom(), curve, dec)? {
                CurveForm::Line { origin, dir } => GeomCurve::Line(Line { origin, dir }),
                CurveForm::Circle {
                    center,
                    normal,
                    radius_sq,
                    ref_dir,
                } => GeomCurve::Circle(Circle {
                    center,
                    normal,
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
                    normal,
                    major_dir,
                    major_sq,
                    minor_sq,
                }),
                _ => return Ok(None),
            };
            let mut within = true;
            for end in [&edge.start.point, &edge.end.point] {
                match near_curve(&geometry, end, dec)? {
                    Near::Within => {}
                    Near::Beyond => within = false,
                    Near::Unknown => return Ok(None),
                }
            }
            if within {
                // A line is rebuilt as a line and an ellipse as an ellipse.
                if matches!(geometry, GeomCurve::Ellipse(_)) != ellipse
                    || !matches!(geometry, GeomCurve::Line(_) | GeomCurve::Ellipse(_))
                {
                    return Ok(None);
                }
                if found.is_some() {
                    return Ok(None);
                }
                found = Some(geometry);
            }
        }
        let Some(geometry) = found else {
            return Ok(None);
        };
        let curve = model.geom_mut().add_curve(geometry.clone());
        rebuilt.insert(name, (curve, geometry));
    }

    // Each vertex on a rebuilt edge or off a written one: the one point within
    // 1 nm where an incident edge meets another incident face.
    let mut written: BTreeMap<&str, CurveId> = BTreeMap::new();
    let mut points = BTreeMap::new();
    let mut touched: BTreeSet<usize> = BTreeSet::new();
    for (&p, (edges, at)) in &uses.ends {
        if !uses.off.contains(p) && !edges.iter().any(|name| rebuilt.contains_key(name)) {
            continue;
        }
        if !at.iter().any(curved) {
            return Ok(None);
        }
        let mut curves = Vec::new();
        for &name in edges {
            let curve = match rebuilt.get(name) {
                Some((curve, _)) => *curve,
                None => match written.get(name) {
                    Some(curve) => *curve,
                    None => {
                        let Some(geometry) = written_geometry(&uses.edges[name].0.curve) else {
                            return Ok(None);
                        };
                        let curve = model.geom_mut().add_curve(geometry);
                        written.insert(name, curve);
                        curve
                    }
                },
            };
            curves.push((name, curve));
        }
        let mut found = None;
        'search: for &(name, curve) in &curves {
            for &face in at {
                if uses.edges[name].1.contains(&face) {
                    continue;
                }
                let meeting = catallax_intersect::intersect_curve_surface(
                    model.geom_mut(),
                    curve,
                    surfaces[face],
                    dec,
                )?;
                if !meeting.is_exact() {
                    return Ok(None);
                }
                let CurveSurface::Meets(hits) = meeting.value else {
                    continue;
                };
                for hit in hits {
                    match near_point(&model.geom().position(hit.point), p, dec)? {
                        Near::Within if found.is_none() => found = Some(hit.point),
                        Near::Within | Near::Unknown => return Ok(None),
                        Near::Beyond => {}
                    }
                }
                break 'search;
            }
        }
        let Some(found) = found else {
            return Ok(None);
        };
        let position = model.geom().position(found);
        for &(_, curve) in &curves {
            if !matches!(
                catallax_intersect::on_curve(model.geom(), curve, found, dec),
                Outcome::ProvenCoincident(_)
            ) {
                return Ok(None);
            }
        }
        for &face in at {
            if !matches!(
                model.geom().side(surfaces[face], found, dec),
                Outcome::ProvenCoincident(_)
            ) {
                return Ok(None);
            }
        }
        points.insert(p.clone(), position);
        touched.extend(at.iter().copied());
    }

    let mut curves = BTreeMap::new();
    for (name, (_, geometry)) in rebuilt {
        let (edge, users) = &uses.edges[name];
        touched.extend(users.iter().copied());
        let curve = match (&edge.curve, geometry) {
            (Curve::Line(_, direction), GeomCurve::Line(line)) => {
                let along = dot(&enclose_vector(&line.dir, dec)?, &exact(direction));
                let dir = match along.sign() {
                    Some(StrictSign::Positive) => line.dir,
                    Some(StrictSign::Negative) => line.dir.scaled(&Real::from_i64(-1)),
                    None => return Ok(None),
                };
                GeomCurve::Line(Line {
                    origin: line.origin,
                    dir,
                })
            }
            // The rebuilt ellipse turns the way the written one does about
            // its plane's normal.
            (Curve::Ellipse(frame, ..), GeomCurve::Ellipse(ellipse)) => {
                let along = dot(&enclose_vector(&ellipse.normal, dec)?, &exact(&frame.axis));
                let normal = match along.sign() {
                    Some(StrictSign::Positive) => ellipse.normal,
                    Some(StrictSign::Negative) => ellipse.normal.scaled(&Real::from_i64(-1)),
                    None => return Ok(None),
                };
                GeomCurve::Ellipse(Ellipse { normal, ..ellipse })
            }
            _ => unreachable!("a line is rebuilt as a line and an ellipse as an ellipse"),
        };
        curves.insert(name.to_owned(), curve);
    }
    Ok(Some(Derived {
        points,
        surfaces: BTreeMap::new(),
        curves,
        sections: BTreeMap::new(),
        whole: false,
        faces: touched
            .into_iter()
            .map(|index| faces[index].name.clone())
            .collect(),
    }))
}

/// A written line or circle as built geometry.
fn written_geometry(curve: &Curve) -> Option<GeomCurve> {
    Some(match curve {
        Curve::Line(origin, direction) => GeomCurve::Line(Line {
            origin: point(origin),
            dir: vector(direction),
        }),
        Curve::Circle(p, r) => GeomCurve::Circle(catallax_shapes::Circle {
            center: point(&p.origin),
            normal: vector(&p.axis),
            radius_sq: (r * r).into(),
            ref_dir: vector(&p.ref_dir),
        }),
        _ => return None,
    })
}

/// How a written point lies against exact geometry, at 1 nm.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Near {
    Within,
    Beyond,
    Unknown,
}

fn near(squared: Option<Ball>) -> Near {
    let Some(squared) = squared else {
        return Near::Unknown;
    };
    let gap = gap();
    let limit = &gap * &gap;
    if squared.hi() < limit {
        Near::Within
    } else if squared.lo() > limit {
        Near::Beyond
    } else {
        Near::Unknown
    }
}

fn exact(p: &Vec3) -> [Ball; 3] {
    std::array::from_fn(|i| Ball::from_rational(&p[i], BITS))
}

fn enclose(p: &Point3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&p.x, BITS)?,
        dec.enclose_at(&p.y, BITS)?,
        dec.enclose_at(&p.z, BITS)?,
    ])
}

fn enclose_vector(v: &Vector3, dec: &Decider) -> Result<[Ball; 3], Refusal> {
    Ok([
        dec.enclose_at(&v.x, BITS)?,
        dec.enclose_at(&v.y, BITS)?,
        dec.enclose_at(&v.z, BITS)?,
    ])
}

fn minus(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    std::array::from_fn(|i| &a[i] - &b[i])
}

fn dot(a: &[Ball; 3], b: &[Ball; 3]) -> Ball {
    &(&(&a[0] * &b[0]) + &(&a[1] * &b[1])) + &(&a[2] * &b[2])
}

fn cross(a: &[Ball; 3], b: &[Ball; 3]) -> [Ball; 3] {
    [
        &(&a[1] * &b[2]) - &(&a[2] * &b[1]),
        &(&a[2] * &b[0]) - &(&a[0] * &b[2]),
        &(&a[0] * &b[1]) - &(&a[1] * &b[0]),
    ]
}

/// The square root of an enclosure, with any part below zero dropped.
fn root(value: &Ball) -> Option<Ball> {
    let high = value.hi();
    if high.sign() == catallax_numbers::Sign::Negative {
        return None;
    }
    let low = value.lo().max(Rational::zero());
    Ball::from_rational(&low, BITS)
        .hull(&Ball::from_rational(&high, BITS))
        .sqrt()
}

fn near_point(q: &Point3, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    let d = minus(&enclose(q, dec)?, &exact(p));
    Ok(near(Some(dot(&d, &d))))
}

/// The written point against an exact line, circle or ellipse. Other curves
/// are unknown.
fn near_curve(curve: &GeomCurve, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    match curve {
        GeomCurve::Line(line) => {
            let w = minus(&exact(p), &enclose(&line.origin, dec)?);
            let d = enclose_vector(&line.dir, dec)?;
            let c = cross(&w, &d);
            Ok(near(dot(&c, &c).checked_div(&dot(&d, &d))))
        }
        GeomCurve::Circle(circle) => {
            let w = minus(&exact(p), &enclose(&circle.center, dec)?);
            let n = enclose_vector(&circle.normal, dec)?;
            let Some(height) = dot(&w, &n).square().checked_div(&dot(&n, &n)) else {
                return Ok(Near::Unknown);
            };
            let spread = &dot(&w, &w) - &height;
            let radius = dec.enclose_at(&circle.radius_sq, BITS)?;
            let (Some(spread), Some(radius)) = (root(&spread), root(&radius)) else {
                return Ok(Near::Unknown);
            };
            Ok(near(Some(&height + &(&spread - &radius).square())))
        }
        GeomCurve::Ellipse(ellipse) => near_ellipse(ellipse, p, dec),
        _ => Ok(Near::Unknown),
    }
}

/// The written point against an exact ellipse. With x and y its coordinates
/// along the semi-axes a and b, h its height off the plane, and
/// F = x²/a² + y²/b² - 1: from below, the distance is at least h, and a point
/// of the ellipse within 1 nm in the plane would bound |F| by the largest
/// gradient of F on the segment to it, 2 (r + 1 nm) / b², where r is the
/// point's distance from the centre in the plane and b the smaller axis. From
/// above, the point of the ellipse on the ray through (x, y) bounds it.
fn near_ellipse(ellipse: &Ellipse, p: &Vec3, dec: &Decider) -> Result<Near, Refusal> {
    let w = minus(&exact(p), &enclose(&ellipse.center, dec)?);
    let n = enclose_vector(&ellipse.normal, dec)?;
    let major = enclose_vector(&ellipse.major_dir, dec)?;
    let minor = cross(&n, &major);
    let unit = |v: &[Ball; 3]| root(&dot(v, v));
    let (Some(n_len), Some(major_len), Some(minor_len)) = (unit(&n), unit(&major), unit(&minor))
    else {
        return Ok(Near::Unknown);
    };
    let (Some(height), Some(x), Some(y)) = (
        dot(&w, &n).checked_div(&n_len),
        dot(&w, &major).checked_div(&major_len),
        dot(&w, &minor).checked_div(&minor_len),
    ) else {
        return Ok(Near::Unknown);
    };
    if near(Some(height.square())) == Near::Beyond {
        return Ok(Near::Beyond);
    }
    let (Some(a), Some(b)) = (
        root(&dec.enclose_at(&ellipse.major_sq, BITS)?),
        root(&dec.enclose_at(&ellipse.minor_sq, BITS)?),
    ) else {
        return Ok(Near::Unknown);
    };
    let (Some(u), Some(v)) = (x.checked_div(&a), y.checked_div(&b)) else {
        return Ok(Near::Unknown);
    };
    let level = &(&u.square() + &v.square()) - &Ball::from_rational(&Rational::one(), BITS);
    // The smallest |F| can be.
    let least = if level.lo().sign() == catallax_numbers::Sign::Positive {
        level.lo()
    } else if level.hi().sign() == catallax_numbers::Sign::Negative {
        -level.hi()
    } else {
        Rational::zero()
    };
    let gap = Ball::from_rational(&gap(), BITS);
    let small = if b.hi() <= a.lo() {
        b.clone()
    } else {
        a.hull(&b)
    };
    let Some(spread) = root(&(&x.square() + &y.square())) else {
        return Ok(Near::Unknown);
    };
    let twice = Ball::from_rational(&Rational::from_i64(2), BITS);
    if (&(&spread + &gap) * &twice)
        .checked_div(&small.square())
        .is_some_and(|slope| least > (&slope * &gap).hi())
    {
        return Ok(Near::Beyond);
    }
    // The point of the ellipse on the ray through (x, y).
    let Some(length) = root(&(&u.square() + &v.square())) else {
        return Ok(Near::Unknown);
    };
    let (Some(cos), Some(sin)) = (u.checked_div(&length), v.checked_div(&length)) else {
        return Ok(Near::Unknown);
    };
    let along = [&x - &(&a * &cos), &y - &(&b * &sin)];
    Ok(
        match near(Some(
            &height.square() + &(&along[0].square() + &along[1].square()),
        )) {
            Near::Within => Near::Within,
            _ => Near::Unknown,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    fn faces(text: &str) -> Vec<StepFace> {
        crate::read_step(text.as_bytes())
            .unwrap()
            .solids
            .remove(0)
            .faces
    }

    /// A radius 10 bar with a recess whose floor is 7 mm from the axis, as the
    /// exact writer writes it: the floor meets the bar at x = +-sqrt(51).
    #[test]
    fn rounded_irrational_incidence_is_rebuilt_only_in_a_scope() {
        let faces = faces(include_str!(
            "../../tests/fixtures/rounded/bar-recess-irrational-floor.step"
        ));
        assert!(for_faces(&faces, None).is_none());
        let _scope = scope();
        let derived = for_faces(&faces, None).expect("the floor's vertices and lines rebuild");
        assert_eq!((derived.points.len(), derived.curves.len()), (4, 2));
        let mut dec = Decider::default();
        for (written, exact) in &derived.points {
            assert_eq!(near_point(exact, written, &dec).unwrap(), Near::Within);
            let radius = &(&exact.x * &exact.x) + &(&exact.y * &exact.y);
            assert!(matches!(
                dec.sign(&(&radius - &Real::from_i64(100))),
                Outcome::ProvenCoincident(_)
            ));
        }
        for line in derived.curves.values() {
            let GeomCurve::Line(line) = line else {
                panic!("a rebuilt edge is a line")
            };
            assert!(line.origin.as_rational().is_none());
        }
    }

    /// The mitre where rounds of radius 2 on two edges of a block's top meet,
    /// in the plane x - 33 = y - 23: semi-axes 2√2 along (1, 1, 0) and 2
    /// along z.
    #[test]
    fn a_written_point_is_measured_against_an_exact_ellipse() {
        let int = |v: i64| Real::from_i64(v);
        let mitre = GeomCurve::Ellipse(Ellipse {
            center: Point3::new(int(33), int(23), int(23)),
            normal: Vector3::new(int(1), int(-1), int(0)),
            major_dir: Vector3::new(int(1), int(1), int(0)),
            major_sq: int(8),
            minor_sq: int(4),
        });
        let near = |p: [&str; 3]| {
            let p = p.map(|c| Rational::parse(c).unwrap());
            near_curve(&mitre, &p, &Decider::default()).unwrap()
        };
        // The ends of the arc, and its middle as the writer rounds it.
        assert_eq!(near(["35", "25", "23"]), Near::Within);
        assert_eq!(near(["33", "23", "25"]), Near::Within);
        let middle = "24.4142135623730951";
        assert_eq!(near(["34.4142135623730951", middle, middle]), Near::Within);
        // 0.1 nm off is within; 10 nm across the curve or off its plane is not.
        assert_eq!(near(["33", "23", "25.0000001"]), Near::Within);
        assert_eq!(near(["33", "23", "25.00001"]), Near::Beyond);
        assert_eq!(near(["33.00001", "23", "25"]), Near::Beyond);
        assert_eq!(near(["33", "23", "23"]), Near::Beyond);
    }

    /// The same bar with its floor 6 mm from the axis, where it meets the bar at
    /// x = +-8, but with those coordinates written with binary noise. The
    /// cleanup restores them and records the change, so nothing is rebuilt.
    #[test]
    fn a_floor_the_cleanup_restores_is_left_to_it() {
        let faces = faces(include_str!(
            "../../tests/fixtures/rounded/bar-recess-noisy-floor.step"
        ));
        let _scope = scope();
        assert!(uses(&faces).is_some_and(|uses| !uses.off.is_empty()));
        assert!(cleanup_suffices(&faces));
        assert!(for_faces(&faces, None).is_none());
    }
}
