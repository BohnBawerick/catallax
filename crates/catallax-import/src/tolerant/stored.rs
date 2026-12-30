//! A file's curves and surfaces as the model stores them.
//!
//! The model takes geometry as it is given, so this only says which of its kinds
//! a form of the file is, and nothing is fitted. Directions keep the lengths the
//! file writes, so the numbers stay the file's own and no root is taken where
//! none is needed.
//!
//! A trimmed form or a turned round one keeps the points and loses which way it
//! goes. That is said beside the shape ([`Stored::back`]), and whoever uses an
//! edge or a face of it turns the edge or the face.
//!
//! What a nested, trimmed or signed form means is [`rules`]' to say.

use std::f64::consts::{PI, TAU};
use std::sync::Arc;

use catallax_numbers::{Decider, Outcome, Rational, Real, Refusal, StrictSign};
use catallax_shapes::binary64::vector::{self, V};
use catallax_shapes::binary64::{CurveForm, SurfaceForm};
use catallax_shapes::spline_tools::RationalSplineSurface;
use catallax_shapes::{
    BSplineCurve, BSplineSurface, ChartedCurve, ChartedSurface, Circle, Cone, Curve, Cylinder,
    Ellipse, ExtrudedSurface, Hyperbola, Line, OffsetCurve, OffsetSurface, Parabola, Plane, Point3,
    RevolvedSurface, Sphere, Surface, Torus, TorusInside, TorusSheet, Vector3,
};

use super::Error;
use super::edit::fitted::FIT;
use super::native::mapped;
use super::plain::{Meter, PlainReader};
use crate::Vec3;
use crate::exact::{cross, dot};
use crate::geometry_source::{
    AngleUnit, Curve as SourceCurve, EntityId, Geometry, ParsedStep, RingPart,
    Surface as SourceSurface, rules,
};

/// How far apart the two halves of a turned profile may be to be the same surface,
/// as the reader has it.
const HALVES_MM: f64 = 1e-6;

/// How far apart the two sides of a tear along a knot of a surface may be, in
/// millimetres, for the surface to be read as one that is whole there: as far as an edge
/// may be off without anyone allowing more.
const TEAR_MM: f64 = 1e-2;

/// A curve or a surface of the model for one of a file.
#[derive(Clone, Debug)]
pub(super) struct Stored<T> {
    /// The shape.
    pub shape: T,
    /// Whether the file's runs, or faces, the other way.
    pub back: bool,
    /// The part of each parameter that the file's has, where it is less than
    /// all of it.
    pub part: [Option<[f64; 2]>; 2],
    /// How far the shape may be from the file's, in millimetres: above zero for
    /// one that had to be fitted.
    pub off: f64,
}

impl<T> Stored<T> {
    fn new(shape: T, back: bool) -> Self {
        Self {
            shape,
            back,
            part: [None; 2],
            off: 0.0,
        }
    }
}

fn refused(code: &'static str, entity: EntityId, detail: &str) -> Error {
    Refusal::new(code, format!("#{entity}: {detail}")).into()
}
fn broken(entity: EntityId, detail: &str) -> Error {
    refused("import.tolerant-broken-geometry", entity, detail)
}

/// Numbers a reader worked out, exactly as they are.
fn numbers(entity: EntityId, x: &[f64]) -> Result<Vec<Rational>, Error> {
    x.iter()
        .map(|x| Rational::from_f64_exact(*x))
        .collect::<Option<_>>()
        .ok_or_else(|| broken(entity, "a number of it is not finite"))
}
/// A place a reader worked out, where the copy puts it.
fn read_place(entity: EntityId, at: At<'_>, p: V) -> Result<Point3, Error> {
    let p = numbers(entity, &p)?;
    let p: Vec3 = p.try_into().expect("three numbers");
    Ok(placed_point(at, p))
}
/// A length as large as the copy is.
fn grown(at: At<'_>, x: f64) -> f64 {
    at.map_or(x, |at| x * at.size.to_f64_nearest())
}

fn vector([x, y, z]: Vec3) -> Vector3 {
    Vector3::new(x.into(), y.into(), z.into())
}
fn position([x, y, z]: Vec3) -> Point3 {
    Point3::new(x.into(), y.into(), z.into())
}
fn negated(v: &Vector3) -> Vector3 {
    v.scaled(&Real::from_i64(-1))
}
fn is_zero(v: &Vec3) -> bool {
    v.iter().all(Rational::is_zero)
}

/// The length of a direction, as a rational number where it is one.
fn length(v: &Vec3, dec: &mut Decider) -> Result<Real, Error> {
    let root = Real::from(dot(v, v)).sqrt();
    Ok(dec.rational_value(&root)?.map_or(root, Real::from))
}

/// Where a copy puts the points of what it is a copy of.
#[derive(Clone)]
struct Placing {
    /// Where it puts the three unit vectors, each as long as the copy is large.
    columns: [Vector3; 3],
    shift: Point3,
    size: Rational,
    mirror: bool,
}

impl Placing {
    fn vector(&self, v: &Vector3) -> Vector3 {
        let [x, y, z] = &self.columns;
        let along = |f: fn(&Vector3) -> &Real| &(&(f(x) * &v.x) + &(f(y) * &v.y)) + &(f(z) * &v.z);
        Vector3::new(along(|c| &c.x), along(|c| &c.y), along(|c| &c.z))
    }
    /// A direction that says which way round: a copy that mirrors turns it.
    fn axial(&self, v: &Vector3) -> Vector3 {
        let moved = self.vector(v);
        if self.mirror { negated(&moved) } else { moved }
    }
    fn point(&self, p: &Point3) -> Point3 {
        self.shift
            .plus(&self.vector(&Vector3::new(p.x.clone(), p.y.clone(), p.z.clone())))
    }
    /// This copy, copied again by `outer`.
    fn within(&self, outer: &Self) -> Self {
        Self {
            columns: self.columns.each_ref().map(|c| outer.vector(c)),
            shift: outer.point(&self.shift),
            size: &self.size * &outer.size,
            mirror: self.mirror != outer.mirror,
        }
    }
}

/// How a form is placed: as the file writes it, or as a copy.
type At<'a> = Option<&'a Placing>;

fn placed_point(at: At<'_>, p: Vec3) -> Point3 {
    let p = position(p);
    at.map_or_else(|| p.clone(), |at| at.point(&p))
}
fn placed_vector(at: At<'_>, v: Vec3) -> Vector3 {
    let v = vector(v);
    at.map_or_else(|| v.clone(), |at| at.vector(&v))
}
fn placed_axial(at: At<'_>, v: Vec3) -> Vector3 {
    let v = vector(v);
    at.map_or_else(|| v.clone(), |at| at.axial(&v))
}
/// A line that the file does not have, in millimetres.
pub(super) fn line(origin: &Vec3, along: &Vec3, dec: &mut Decider) -> Result<Stored<Curve>, Error> {
    let line = Line::new(position(origin.clone()), vector(along.clone()), dec)?;
    Ok(Stored::new(Curve::Line(line), false))
}
/// A circle that the file does not have, in millimetres.
pub(super) fn circle(
    at: &crate::Placement,
    radius: &Rational,
    dec: &mut Decider,
) -> Result<Stored<Curve>, Error> {
    let circle = Circle::new(
        position(at.origin.clone()),
        vector(at.axis.clone()),
        Real::from(radius * radius),
        vector(at.ref_dir.clone()),
        dec,
    )?;
    Ok(Stored::new(Curve::Circle(circle), false))
}
fn sized(at: At<'_>, x: Rational) -> Rational {
    at.map_or_else(|| x.clone(), |at| &x * &at.size)
}

/// Reads the forms of one file.
pub(super) struct Shapes<'a, 'r> {
    source: &'a ParsedStep,
    length: Rational,
    angles: AngleUnit,
    reader: &'r mut PlainReader<'a>,
}

impl<'a, 'r> Shapes<'a, 'r> {
    /// `reader` reads the same file in the same units.
    pub(super) fn new(
        reader: &'r mut PlainReader<'a>,
        length: &Rational,
        angles: &AngleUnit,
    ) -> Self {
        Self {
            source: reader.source(),
            length: length.clone(),
            angles: angles.clone(),
            reader,
        }
    }

    fn lengths(&self) -> Vec3 {
        std::array::from_fn(|_| self.length.clone())
    }
    fn point(&self, id: EntityId, dec: &mut Decider) -> Result<Vec3, Error> {
        self.source
            .cartesian_point(id, &self.lengths(), dec)
            .map_err(mapped)
    }
    fn direction(&self, id: EntityId, dec: &mut Decider) -> Result<Vec3, Error> {
        let direction = self.source.direction_ratios(id, dec).map_err(mapped)?;
        if is_zero(&direction) {
            return Err(broken(id, "a direction has no length"));
        }
        Ok(direction)
    }
    fn up() -> Vec3 {
        [Rational::zero(), Rational::zero(), Rational::one()]
    }
    /// The origin, the axis and the reference direction square to it.
    fn placement(&self, id: EntityId, dec: &mut Decider) -> Result<[Vec3; 3], Error> {
        let (origin, axis, reference) = match self.source.geometry(id, dec)? {
            Geometry::Axis2Placement3d(origin, axis, reference) => (origin, axis, reference),
            Geometry::Axis2Placement2d(origin, reference) => (origin, None, reference),
            _ => return Err(broken(id, "expected a placement")),
        };
        let axis = match axis {
            Some(axis) => self.direction(axis, dec)?,
            None => Self::up(),
        };
        let reference = match reference {
            Some(id) => Some(self.source.direction_ratios(id, dec).map_err(mapped)?),
            None => None,
        };
        let reference = crate::recognize::placement_reference(&axis, reference)
            .ok_or_else(|| broken(id, "a placement has no axis"))?;
        Ok([self.point(origin, dec)?, axis, reference])
    }
    fn motion(&self, id: EntityId, dec: &mut Decider) -> Result<Placing, Error> {
        let Geometry::Transformation(written) = self.source.geometry(id, dec)? else {
            return Err(broken(id, "expected a transformation"));
        };
        if written.dimension == Some(2) {
            return Err(broken(id, "a transformation of the plane moves a shape"));
        }
        let mut axes = [None, None, None];
        for (axis, id) in axes.iter_mut().zip(written.axes) {
            *axis = match id {
                Some(id) => Some(self.source.direction_ratios(id, dec).map_err(mapped)?),
                None => None,
            };
        }
        let axes = rules::moved_axes(axes)
            .ok_or_else(|| broken(id, "a transformation has a direction of no length"))?;
        let scale = written.scales[0].clone().unwrap_or_else(Rational::one);
        if scale.is_zero() {
            return Err(broken(id, "a transformation makes everything one point"));
        }
        let left = dot(&cross(&axes[0], &axes[1]), &axes[2]) < Rational::zero();
        let mut columns = Vec::with_capacity(3);
        for axis in &axes {
            let share = &Real::from(scale.clone()) / &length(axis, dec)?;
            columns.push(vector(axis.clone()).scaled(&share));
        }
        let columns = columns.try_into().expect("three axes");
        Ok(Placing {
            columns,
            shift: position(self.point(written.origin, dec)?),
            mirror: left != (scale < Rational::zero()),
            size: scale.abs(),
        })
    }

    /// A curve of the file.
    pub(super) fn curve(
        &mut self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<Stored<Curve>, Error> {
        self.curve_at(id, None, 0, dec)
    }

    fn curve_at(
        &mut self,
        id: EntityId,
        at: At<'_>,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Stored<Curve>, Error> {
        if depth > rules::NESTED {
            return Err(rules::too_deep(id).into());
        }
        dec.charge_work(1)?;
        let Geometry::Curve(curve) = self.source.geometry(id, dec)? else {
            return Err(broken(id, "expected a curve"));
        };
        if let Some(why) = curve.undefined() {
            return Err(broken(id, why));
        }
        let length = self.length.clone();
        let mm = |x: &Rational| sized(at, x * &length);
        let negative = |x: &Rational| *x < Rational::zero();
        let square = |x: &Rational| Real::from(x * x);
        Ok(match curve {
            SourceCurve::Line(origin, step) => {
                let Geometry::Vector(direction, _) = self.source.geometry(step, dec)? else {
                    return Err(broken(step, "expected a vector"));
                };
                let origin = placed_point(at, self.point(origin, dec)?);
                let direction = placed_vector(at, self.direction(direction, dec)?);
                Stored::new(Curve::Line(Line::new(origin, direction, dec)?), false)
            }
            SourceCurve::Circle(placement, radius) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let circle = Circle::new(
                    placed_point(at, origin),
                    placed_axial(at, axis),
                    square(&mm(&radius)),
                    placed_vector(at, reference),
                    dec,
                )?;
                Stored::new(Curve::Circle(circle), false)
            }
            SourceCurve::Ellipse(placement, a, b) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let back = negative(&a) != negative(&b);
                let (a, b) = (mm(&a).abs(), mm(&b).abs());
                let center = placed_point(at, origin);
                if a == b {
                    let circle = Circle::new(
                        center,
                        placed_axial(at, axis),
                        square(&a),
                        placed_vector(at, reference),
                        dec,
                    )?;
                    return Ok(Stored::new(Curve::Circle(circle), back));
                }
                // The longer axis comes first: a quarter turn back.
                let (major, minor, along) = if a > b {
                    (a, b, reference)
                } else {
                    (b, a, cross(&reference, &axis))
                };
                let ellipse = Ellipse::new(
                    center,
                    placed_axial(at, axis),
                    placed_vector(at, along),
                    square(&major),
                    square(&minor),
                    dec,
                )?;
                Stored::new(Curve::Ellipse(ellipse), back)
            }
            SourceCurve::Hyperbola(placement, a, b) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let back = negative(&a) != negative(&b);
                let along = if negative(&a) {
                    reference.map(|x| -&x)
                } else {
                    reference
                };
                let hyperbola = Hyperbola::new(
                    placed_point(at, origin),
                    placed_axial(at, axis),
                    placed_vector(at, along),
                    square(&mm(&a)),
                    square(&mm(&b)),
                    dec,
                )?;
                Stored::new(Curve::Charted(ChartedCurve::Hyperbola(hyperbola)), back)
            }
            SourceCurve::Parabola(placement, focal) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                // One that opens the other way is this one turned half round,
                // with its parameter.
                let along = if negative(&focal) {
                    reference.map(|x| -&x)
                } else {
                    reference
                };
                let parabola = Parabola::new(
                    placed_point(at, origin),
                    placed_axial(at, axis),
                    placed_vector(at, along),
                    mm(&focal).abs().into(),
                    dec,
                )?;
                Stored::new(Curve::Charted(ChartedCurve::Parabola(parabola)), false)
            }
            written @ (SourceCurve::BSpline(_) | SourceCurve::Polyline(_)) => {
                let spline = self
                    .source
                    .spline_curve_of(written, &self.lengths(), dec)
                    .map_err(mapped)?
                    .into_clamped(dec)?;
                let mut curve = spline.to_curve(dec)?;
                if let Some(at) = at {
                    curve = BSplineCurve::new(
                        curve.degree(),
                        curve.knots().to_vec(),
                        curve.controls().map(|p| at.point(p)).collect(),
                        curve.weights().cloned().collect(),
                        dec,
                    )?;
                }
                Stored::new(Curve::BSpline(curve), false)
            }
            SourceCurve::SurfaceCurve(parent, ..) => self.curve_at(parent, at, depth + 1, dec)?,
            SourceCurve::Trimmed(parent, _, same_sense, _) => {
                let mut curve = self.curve_at(parent, at, depth + 1, dec)?;
                curve.back ^= !same_sense;
                curve
            }
            SourceCurve::Replica(parent, motion) => {
                let motion = self.motion(motion, dec)?;
                let motion = at.map_or_else(|| motion.clone(), |at| motion.within(at));
                self.curve_at(parent, Some(&motion), depth + 1, dec)?
            }
            SourceCurve::Offset3d(parent, distance, _, reference) => {
                let basis = self.curve_at(parent, at, depth + 1, dec)?;
                // The standard goes along the reference crossed with the slope,
                // the model along the slope crossed with it.
                let mut distance = -&mm(&distance);
                if basis.back {
                    distance = -&distance;
                }
                let reference = placed_axial(at, self.direction(reference, dec)?);
                let offset = OffsetCurve::new(basis.shape, reference, distance.into(), dec)?;
                let mut stored =
                    Stored::new(Curve::Charted(ChartedCurve::Offset(offset)), basis.back);
                stored.off = basis.off;
                stored
            }
            SourceCurve::Composite(..) => {
                let mut meter = Meter::default();
                let plain = self.reader.curve(id, dec)?;
                let fit = plain.as_ref().and_then(|plain| plain.fitted(&mut meter));
                meter.charge(dec)?;
                let (Some(plain), Some(fit)) = (plain, fit) else {
                    return Err(broken(id, "its pieces make no one curve"));
                };
                let controls = fit
                    .controls
                    .iter()
                    .map(|p| read_place(id, at, *p))
                    .collect::<Result<Vec<_>, _>>()?;
                let weights = vec![Real::one(); controls.len()];
                let knots = numbers(id, &fit.knots)?;
                let curve = BSplineCurve::new(fit.degree, knots, controls, weights, dec)?;
                let mut stored = Stored::new(Curve::BSpline(curve), plain.runs_back());
                stored.off = grown(at, FIT);
                stored
            }
            SourceCurve::Pcurve(..) => {
                return Err(broken(id, "an edge has no curve in space"));
            }
        })
    }

    /// A surface of the file.
    pub(super) fn surface(
        &mut self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<Stored<Surface>, Error> {
        self.surface_at(id, None, 0, dec)
    }

    fn surface_at(
        &mut self,
        id: EntityId,
        at: At<'_>,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Stored<Surface>, Error> {
        if depth > rules::NESTED {
            return Err(rules::too_deep(id).into());
        }
        dec.charge_work(1)?;
        let Geometry::Surface(surface) = self.source.geometry(id, dec)? else {
            return Err(broken(id, "expected a surface"));
        };
        let mirror = at.is_some_and(|at| at.mirror);
        let mm = |x: &Rational, length: &Rational| sized(at, x * length);
        let charted = Surface::Charted;
        Ok(match surface {
            SourceSurface::Plane(placement) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let plane = Plane::new(
                    placed_point(at, origin),
                    placed_axial(at, axis),
                    placed_vector(at, reference),
                    dec,
                )?;
                Stored::new(Surface::Plane(plane), false)
            }
            // The model's round surfaces look away from their axis, whichever
            // way their parameters go.
            SourceSurface::Cylinder(placement, radius) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let radius = mm(&radius, &self.length).abs();
                self.cylinder(at, [origin, axis, reference], radius, dec)?
            }
            SourceSurface::Cone(placement, radius, angle) => {
                let frame = self.placement(placement, dec)?;
                self.cone(id, at, frame, &radius, &angle, dec)?
            }
            SourceSurface::Sphere(placement, radius) => {
                let [origin, axis, reference] = self.placement(placement, dec)?;
                let back = radius < Rational::zero();
                let sphere = Sphere::new(
                    placed_point(at, origin),
                    mm(&radius, &self.length).abs().into(),
                    placed_axial(at, axis),
                    placed_vector(at, reference),
                    dec,
                )?;
                Stored::new(Surface::Sphere(sphere), back != mirror)
            }
            SourceSurface::Torus(placement, major, minor, part) => {
                let frame = self.placement(placement, dec)?;
                self.ring(at, frame, rules::ring_radii(&major, &minor), part, dec)?
            }
            SourceSurface::BSpline(written) => {
                let length = self.length.clone();
                let spline = self
                    .source
                    .spline_surface_of(&written, &length, dec)
                    .map_err(mapped)?
                    .into_clamped(dec)?;
                let (spline, off) = mended(spline, dec)?;
                let mut surface = spline.to_surface(dec)?;
                if let Some(at) = at {
                    let count = spline.control_count();
                    surface = BSplineSurface::new(
                        spline.degrees(),
                        spline.knots().map(<[Rational]>::to_vec),
                        count,
                        surface.controls().iter().map(|p| at.point(p)).collect(),
                        surface.weights().to_vec(),
                        dec,
                    )?;
                }
                let mut stored =
                    Stored::new(charted(ChartedSurface::Spline(Arc::new(surface))), false);
                stored.off = grown(at, off);
                stored
            }
            SourceSurface::Extrusion(profile, along) => {
                let Geometry::Vector(direction, magnitude) = self.source.geometry(along, dec)?
                else {
                    return Err(broken(along, "expected a vector"));
                };
                let sense = Rational::from_i64(rules::sweep_sense(&magnitude));
                let direction = self.direction(direction, dec)?.map(|x| &x * &sense);
                let profile = self.curve_at(profile, at, depth + 1, dec)?;
                let swept = ExtrudedSurface::new(profile.shape, placed_vector(at, direction), dec)?;
                let mut stored =
                    Stored::new(charted(ChartedSurface::Extruded(swept)), profile.back);
                stored.off = profile.off;
                stored
            }
            SourceSurface::Revolution(profile, axis) => {
                let profile = self.curve_at(profile, at, depth + 1, dec)?;
                let Geometry::Axis1Placement(origin, axis) = self.source.geometry(axis, dec)?
                else {
                    return Err(broken(axis, "expected an axis"));
                };
                let axis = match axis {
                    Some(axis) => self.direction(axis, dec)?,
                    None => Self::up(),
                };
                let flat = self.reader.surface(id, dec)?;
                if let (Curve::Line(line), Some(up)) =
                    (&profile.shape, flat.and_then(|flat| flat.flat_looks_up()))
                {
                    // Both halves of the line give the plane, and the reader says which
                    // of them it is.
                    let reference = crate::recognize::placement_reference(&axis, None)
                        .ok_or_else(|| broken(id, "a surface has no axis"))?;
                    let sign = Rational::from_i64(if up { 1 } else { -1 });
                    let plane = Plane::new(
                        line.origin.clone(),
                        placed_axial(at, axis.map(|x| &x * &sign)),
                        placed_vector(at, reference),
                        dec,
                    )?;
                    return Ok(Stored::new(Surface::Plane(plane), profile.back));
                }
                let origin = placed_point(at, self.point(origin, dec)?);
                let part = self.profile_part(id, at, &profile.shape, dec)?;
                let turned =
                    RevolvedSurface::new(profile.shape, origin, placed_axial(at, axis), dec)?;
                let (turned, part) = match part {
                    Some(part) => one_half(id, turned, part, dec)?,
                    None => (turned, None),
                };
                let mut stored =
                    Stored::new(charted(ChartedSurface::Revolved(turned)), profile.back);
                stored.part[1] = part;
                stored.off = profile.off;
                stored
            }
            SourceSurface::RectangularTrim(parent, ..)
            | SourceSurface::CurveBounded(parent, ..) => {
                let back = surface_turns(&surface);
                let mut inside = self.surface_at(parent, at, depth + 1, dec)?;
                inside.back ^= back;
                inside
            }
            SourceSurface::Replica(parent, motion) => {
                let motion = self.motion(motion, dec)?;
                let motion = at.map_or_else(|| motion.clone(), |at| motion.within(at));
                self.surface_at(parent, Some(&motion), depth + 1, dec)?
            }
            SourceSurface::Offset(..) => {
                let stack = self.source.offset_stack(id, dec)?;
                let mut basis = self.surface_at(stack.basis, at, depth + 1, dec)?;
                // Along the file's own normal, as the copy carries it.
                let mut distance = mm(&stack.distance, &self.length);
                if basis.back != mirror {
                    distance = -&distance;
                }
                basis.shape = beside(basis.shape, distance, dec)?;
                basis.back ^= stack.back;
                basis
            }
            SourceSurface::RectangularComposite(_) => {
                let mut meter = Meter::default();
                let plain = self.reader.surface(id, dec)?;
                let fit = plain.and_then(|plain| plain.fitted(&mut meter));
                meter.charge(dec)?;
                let fit = fit.ok_or_else(|| broken(id, "its patches make no one surface"))?;
                let count = [fit.controls.len(), fit.controls[0].len()];
                let controls = fit
                    .controls
                    .iter()
                    .flatten()
                    .map(|p| read_place(id, at, *p))
                    .collect::<Result<Vec<_>, _>>()?;
                let weights = vec![Real::one(); controls.len()];
                let [u, v] = &fit.knots;
                let knots = [numbers(id, u)?, numbers(id, v)?];
                let patch = BSplineSurface::new(fit.degree, knots, count, controls, weights, dec)?;
                let mut stored =
                    Stored::new(charted(ChartedSurface::Spline(Arc::new(patch))), false);
                stored.off = grown(at, FIT);
                stored
            }
        })
    }

    fn cylinder(
        &self,
        at: At<'_>,
        [origin, axis, reference]: [Vec3; 3],
        radius: Rational,
        dec: &mut Decider,
    ) -> Result<Stored<Surface>, Error> {
        let cylinder = Cylinder::new(
            placed_point(at, origin),
            placed_axial(at, axis),
            radius.into(),
            placed_vector(at, reference),
            dec,
        )?;
        let mirror = at.is_some_and(|at| at.mirror);
        Ok(Stored::new(Surface::Cylinder(cylinder), mirror))
    }

    /// A cone by its tip. One that does not open is a cylinder, and one that
    /// closes along its axis opens the other way. The slope is the tangent of
    /// the written angle to the last digit of a double, but for 45 degrees.
    fn cone(
        &self,
        id: EntityId,
        at: At<'_>,
        [origin, axis, reference]: [Vec3; 3],
        radius: &Rational,
        angle: &Rational,
        dec: &mut Decider,
    ) -> Result<Stored<Surface>, Error> {
        let slope = match &self.angles {
            AngleUnit::Degrees if angle.abs() == Rational::from_i64(45) => {
                Rational::from_i64(if *angle < Rational::zero() { -1 } else { 1 })
            }
            unit => {
                let one = match unit {
                    AngleUnit::Radians => 1.0,
                    AngleUnit::Degrees => PI / 180.0,
                    AngleUnit::ScaledRadians(one) => one.to_f64_nearest(),
                };
                Rational::from_f64_exact(libm::tan(angle.to_f64_nearest() * one))
                    .ok_or_else(|| broken(id, "a cone opens flat"))?
            }
        };
        let radius = radius * &self.length;
        if slope.is_zero() {
            return self.cylinder(at, [origin, axis, reference], sized(at, radius).abs(), dec);
        }
        // How far along the unit axis the tip is, and which way it opens there.
        let tip = -&(&radius / &slope);
        let share = &Real::from(tip) / &length(&axis, dec)?;
        let apex = position(origin).plus(&vector(axis.clone()).scaled(&share));
        let apex = at.map_or_else(|| apex.clone(), |at| at.point(&apex));
        // A cone is one of its two halves: the one the written radius is on.
        let opens = (radius < Rational::zero()) == (slope < Rational::zero());
        let axis = if opens { axis } else { axis.map(|x| -&x) };
        let cone = Cone::new(
            apex,
            placed_vector(at, axis),
            slope.abs().into(),
            placed_vector(at, reference),
            dec,
        )?;
        let mirror = at.is_some_and(|at| at.mirror);
        Ok(Stored::new(Surface::Cone(cone), mirror))
    }

    fn ring(
        &self,
        at: At<'_>,
        [origin, axis, reference]: [Vec3; 3],
        radii: [Rational; 2],
        part: RingPart,
        dec: &mut Decider,
    ) -> Result<Stored<Surface>, Error> {
        let [major, minor] = radii.map(|x| sized(at, &x * &self.length));
        let center = placed_point(at, origin);
        let axis = placed_axial(at, axis);
        let along = placed_vector(at, reference);
        let mirror = at.is_some_and(|at| at.mirror);
        let shape = if minor < major {
            Surface::Torus(Torus::new(
                center,
                axis,
                major.into(),
                minor.into(),
                along,
                dec,
            )?)
        } else if major.is_zero() {
            // A tube round its own middle is a ball.
            Surface::Sphere(Sphere::new(center, minor.into(), axis, along, dec)?)
        } else {
            match part {
                RingPart::Inner => {
                    let inside =
                        TorusInside::new(center, axis, major.into(), minor.into(), along, dec)?;
                    // Its own normal is that of its parameters, which a copy
                    // that mirrors carries along.
                    let inside = Surface::Charted(ChartedSurface::TorusInside(inside));
                    return Ok(Stored::new(inside, false));
                }
                RingPart::Outer => Surface::TorusSheet(TorusSheet::new(
                    center,
                    axis,
                    major.into(),
                    minor.into(),
                    along,
                    dec,
                )?),
                // Both parts, as the circle that draws them.
                RingPart::Whole => {
                    let off = &Real::from(major) / &along.norm_squared().sqrt();
                    let circle = Circle::new(
                        center.plus(&along.scaled(&off)),
                        along.cross(&axis),
                        Real::from(&minor * &minor),
                        along,
                        dec,
                    )?;
                    let ring = RevolvedSurface::new(Curve::Circle(circle), center, axis, dec)?;
                    let ring = Surface::Charted(ChartedSurface::Revolved(ring));
                    return Ok(Stored::new(ring, false));
                }
            }
        };
        Ok(Stored::new(shape, mirror))
    }

    /// The part of its profile that a turned surface has: what a trim leaves,
    /// or one side of the axis. Another part would give the same points with
    /// the other side out.
    fn profile_part(
        &mut self,
        id: EntityId,
        at: At<'_>,
        profile: &Curve,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 2]>, Error> {
        let Some(surface) = self.reader.surface(id, dec)? else {
            return Ok(None);
        };
        let mut meter = Meter::default();
        let part = surface.profile_part(&mut meter);
        meter.charge(dec)?;
        let (Some(part), Some(form)) = (part, CurveForm::of(profile, dec)?) else {
            return Ok(None);
        };
        let near = |p: V, dec: &mut Decider| -> Result<Option<f64>, Error> {
            let p = match at {
                None => p,
                Some(at) => {
                    let exact = |x: f64| {
                        Rational::from_f64_exact(x)
                            .map(Real::from)
                            .ok_or_else(|| broken(id, "a profile is not finite"))
                    };
                    let p = at.point(&Point3::new(exact(p[0])?, exact(p[1])?, exact(p[2])?));
                    let read = |x: &Real| dec.enclose_at(x, 128).map(|x| x.mid().to_f64_nearest());
                    [read(&p.x)?, read(&p.y)?, read(&p.z)?]
                }
            };
            Ok(form.nearest(whole(&form, p), p, || true).map(|foot| foot.t))
        };
        let [Some(low), Some(middle), Some(high)] = [
            near(part[0], dec)?,
            near(part[1], dec)?,
            near(part[2], dec)?,
        ] else {
            return Ok(None);
        };
        Ok(Some(match form.period() {
            None => [low.min(high), low.max(high)],
            Some(turn) => {
                let wide = (high - low).rem_euclid(turn);
                if (middle - low).rem_euclid(turn) <= wide {
                    [low, low + wide]
                } else {
                    [high, high + turn - wide]
                }
            }
        }))
    }
}

/// A turned surface with the half of its profile that a part of it is on, where the
/// profile is its own mirror image across the axis: every point is on both halves, and
/// the surface says which is meant.
fn one_half(
    id: EntityId,
    turned: RevolvedSurface,
    part: [f64; 2],
    dec: &mut Decider,
) -> Result<(RevolvedSurface, Option<[f64; 2]>), Error> {
    let whole = Surface::Charted(ChartedSurface::Revolved(turned.clone()));
    let form = SurfaceForm::of(&whole, dec)?;
    let [_, turn] = form.periods();
    let middle = 0.5 * (part[0] + part[1]);
    let (Some(half), Some(turn)) = (form.half(HALVES_MM, middle), turn) else {
        return Ok((turned, Some(part)));
    };
    // The part on the turn that the half is on.
    let by = ((0.5 * (half[0] + half[1]) - middle) / turn).round() * turn;
    let part = part.map(|end| end + by);
    let room = 1e-6 * turn;
    if part[0] < half[0] - room || part[1] > half[1] + room {
        // A trim that goes over the axis is on both.
        return Ok((turned, Some(part)));
    }
    let ends = <[Rational; 2]>::try_from(numbers(id, &half)?).expect("two ends");
    let part = [part[0].max(half[0]), part[1].min(half[1])];
    Ok((turned.over(ends.map(Real::from), dec)?, Some(part)))
}

/// A spline surface whole along its knots, and how far it is from the one given, in
/// millimetres.
///
/// A knot written more often than the degree cuts the surface in two there, and each side
/// ends on a row of controls of its own. Rows that lie closer together than [`TEAR_MM`]
/// become the one row half way between them, and the surplus knots go, with the rows
/// between the two, which no point of the surface asks for. A wider tear stays, for the
/// spline rules to refuse.
fn mended(
    mut spline: RationalSplineSurface,
    dec: &mut Decider,
) -> Result<(RationalSplineSurface, f64), Error> {
    let mut off = 0.0;
    for axis in 0..2 {
        let degree = spline.degrees()[axis];
        // From the last, so that the places of the others stay.
        let mut end = spline.control_count()[axis];
        while end > degree + 1 {
            let knots = spline.knots()[axis];
            let run = knots[..end].iter().rev();
            let first = end - run.take_while(|knot| **knot == knots[end - 1]).count();
            if first > degree && end - first > degree {
                let sides = [first - 1, end - 1 - degree];
                let Some((whole, moved)) = joined(&spline, axis, sides, dec)? else {
                    return Ok((spline, off));
                };
                spline = whole;
                off += moved;
            }
            end = first;
        }
    }
    Ok((spline, off))
}

/// The surface with two rows of controls and all between them made one, and how far that
/// moves it. None where the two are too far apart.
fn joined(
    spline: &RationalSplineSurface,
    axis: usize,
    [one, other]: [usize; 2],
    dec: &mut Decider,
) -> Result<Option<(RationalSplineSurface, f64)>, Error> {
    let (points, weights) = (spline.controls(), spline.weights());
    let mut count = spline.control_count();
    dec.charge_work(points.len() as u64)?;
    let place = |[u, v]: [usize; 2]| u * count[1] + v;
    let near = |p: &Vec3| p.each_ref().map(Rational::to_f64_nearest);
    let (mut low, mut high) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for p in points.iter().map(near) {
        for i in 0..3 {
            low[i] = low[i].min(p[i]);
            high[i] = high[i].max(p[i]);
        }
    }
    let extent = vector::length(vector::sub(high, low));
    let lightest = (weights.iter().map(Rational::to_f64_nearest)).fold(f64::INFINITY, f64::min);
    let half = Rational::one().mul_pow2(-1);
    let (mut controls, mut heavy) = (Vec::new(), Vec::new());
    let mut moved: f64 = 0.0;
    for u in 0..count[0] {
        for v in 0..count[1] {
            let here = place([u, v]);
            let row = [u, v][axis];
            if row > one && row <= other {
                continue;
            }
            if row != one {
                controls.push(points[here].clone());
                heavy.push(weights[here].clone());
                continue;
            }
            let mut across = [u, v];
            across[axis] = other;
            let across = place(across);
            let point: Vec3 =
                std::array::from_fn(|i| &(&points[here][i] + &points[across][i]) * &half);
            let weight = &(&weights[here] + &weights[across]) * &half;
            let apart = vector::length(vector::sub(near(&points[here]), near(&points[across])));
            if apart > TEAR_MM {
                return Ok(None);
            }
            // What a changed control and its weight do to a point of the surface at most.
            let by = (&weight - &weights[here]).to_f64_nearest().abs();
            let mm = weight.to_f64_nearest() * apart / 2.0 + by * extent;
            moved = moved.max(mm / lightest);
            controls.push(point);
            heavy.push(weight);
        }
    }
    let mut knots = spline.knots().map(<[Rational]>::to_vec);
    knots[axis].drain(one + 1..=other);
    count[axis] -= other - one;
    let whole = RationalSplineSurface::new(spline.degrees(), knots, count, controls, heavy, dec)?;
    Ok(Some((whole, moved)))
}

fn surface_turns(surface: &SourceSurface) -> bool {
    matches!(
        surface.inside(),
        Some((_, rules::Holds::Part { back: true }))
    )
}

/// The part of a curve to look for the nearest point to `p` in: all of it, or as
/// much of one without ends as can come near.
pub(super) fn whole(form: &CurveForm, p: V) -> [f64; 2] {
    use catallax_shapes::binary64::vector::{length, sub};
    if let Some(limits) = form.limits() {
        return limits;
    }
    if let Some(turn) = form.period() {
        return [0.0, turn];
    }
    if matches!(form, CurveForm::Line(..)) {
        return [f64::NEG_INFINITY, f64::INFINITY];
    }
    let middle = form.point(0.0);
    let far = 2.0 * length(sub(p, middle)) + 1.0;
    let mut reach = 1.0;
    while reach < 1e6
        && [-reach, reach]
            .into_iter()
            .any(|t| length(sub(form.point(t), middle)) < far)
    {
        reach *= 2.0;
    }
    [-reach, reach]
}

/// A surface set off from another along the normal the model gives it. One of a
/// plane, a cylinder or a ball is another of the kind while it has not gone
/// through its own axis.
fn beside(basis: Surface, distance: Rational, dec: &mut Decider) -> Result<Surface, Error> {
    if distance.is_zero() {
        return Ok(basis);
    }
    let off = Real::from(distance.clone());
    Ok(match basis {
        Surface::Plane(mut plane) => {
            let size = plane.normal.norm_squared().sqrt();
            plane.origin = plane.origin.plus(&plane.normal.scaled(&(&off / &size)));
            Surface::Plane(plane)
        }
        Surface::Sphere(mut ball)
            if ball
                .radius
                .rational_ref()
                .is_some_and(|r| r + &distance > Rational::zero()) =>
        {
            ball.radius = &ball.radius + &off;
            Surface::Sphere(ball)
        }
        Surface::Cylinder(wall)
            if matches!(
                dec.sign(&(&wall.radius_sq.sqrt() + &off)),
                Outcome::Proven(StrictSign::Positive)
            ) =>
        {
            let radius = &wall.radius_sq.sqrt() + &off;
            let radius = dec.rational_value(&radius)?.map_or(radius, Real::from);
            Surface::Cylinder(Cylinder::new(
                wall.origin,
                wall.axis,
                radius,
                wall.ref_dir,
                dec,
            )?)
        }
        basis => Surface::Charted(ChartedSurface::Offset(OffsetSurface::new(basis, off, dec)?)),
    })
}

/// Whole turns that bring a range's low end into the first turn of a curve that
/// repeats.
pub(super) fn first_turn([low, high]: [f64; 2]) -> [f64; 2] {
    let by = (low / TAU).floor() * TAU;
    [low - by, high - by]
}
