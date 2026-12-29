//! Curves and surfaces that are known by how their parameters place a point.
//!
//! A file, a fit or an offset gives such a definition and nothing more: no
//! global equation, no embedding and no proof. That is all that a body with
//! tolerances needs. What a face or an edge on one is off by is stored on the
//! face or the edge, never here, so every number below is kept as it was given
//! (Jackson, "Boundary representation modelling with local tolerances", 1995).
//!
//! The kinds and their parameters are those of ISO 10303-42. The side a
//! surface faces is that of its first slope crossed with its second.
//!
//! A motion keeps every parameter: the image at a place is the image of the
//! point there, also for a reflection. Only the inside of a ring, and an offset
//! beside a plane or a round surface, turn round in a mirror as those do ([`crate::Surface::mirrored_parameters`]).

use crate::{
    BSplineSurface, Curve, CurveKind, Isometry, Mover, Point3, SurfaceKind, Vector3, math,
};
use catallax_numbers::{Ball, Decider, Rational, Real, Refusal, Sign};
use std::sync::Arc;

/// `vertex + focal (t^2 axis + 2 t across)`, with unit directions and
/// `across` a quarter turn on from the axis about the normal.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Parabola {
    /// Where the curve turns, at parameter zero.
    pub vertex: Point3,
    /// Nonzero plane normal.
    pub normal: Vector3,
    /// Nonzero direction from the vertex to the focus.
    pub axis_dir: Vector3,
    /// Positive distance from the vertex to the focus.
    pub focal: Real,
}

/// `center + major cosh(t) x + minor sinh(t) y`: one branch, with unit
/// directions and `y` a quarter turn on from `x` about the normal.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Hyperbola {
    /// Centre.
    pub center: Point3,
    /// Nonzero plane normal.
    pub normal: Vector3,
    /// Nonzero direction from the centre to this branch.
    pub major_dir: Vector3,
    /// Positive squared semi-axis along `major_dir`.
    pub major_sq: Real,
    /// Positive squared semi-axis across it.
    pub minor_sq: Real,
}

/// Every point of another curve set off by a distance, along the unit vector
/// square to its slope and to a fixed direction: slope cross reference.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct OffsetCurve {
    basis: Arc<Curve>,
    reference: Vector3,
    distance: Real,
}

/// A curve known by its parameters alone.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub enum ChartedCurve {
    /// Parabola.
    Parabola(Parabola),
    /// One branch of a hyperbola.
    Hyperbola(Hyperbola),
    /// A curve beside another.
    Offset(OffsetCurve),
}

/// A curve turned about an axis: the angle, then the curve's own parameter.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct RevolvedSurface {
    curve: Arc<Curve>,
    origin: Point3,
    axis: Vector3,
    part: Option<[Real; 2]>,
}

/// A curve swept along a vector: the curve's own parameter, then how many
/// times the vector.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct ExtrudedSurface {
    curve: Arc<Curve>,
    direction: Vector3,
}

/// Every point of another surface set off along its unit normal.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct OffsetSurface {
    basis: Arc<crate::Surface>,
    distance: Real,
}

/// The part of a ring that lies inside where the ring crosses its own axis,
/// between the two places on the axis. The outside is a
/// [`crate::TorusSheet`].
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct TorusInside {
    /// Centre.
    pub center: Point3,
    /// Nonzero axis direction.
    pub axis: Vector3,
    /// Positive radius of the circle the tube goes round.
    pub major: Real,
    /// Radius of the tube, greater than `major`.
    pub minor: Real,
    /// Nonzero perpendicular direction where the angle starts.
    pub ref_dir: Vector3,
}

/// A surface known by its parameters alone.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub enum ChartedSurface {
    /// A spline surface as it was given, with positive weights.
    Spline(Arc<BSplineSurface>),
    /// A curve turned about an axis.
    Revolved(RevolvedSurface),
    /// A curve swept along a vector.
    Extruded(ExtrudedSurface),
    /// A surface beside another.
    Offset(OffsetSurface),
    /// The inside of a ring that crosses its own axis.
    TorusInside(TorusInside),
}

/// How deep one definition may hold another. A file can nest offsets without
/// end, and every level multiplies what a point costs.
const DEEPEST: usize = 8;

fn nonzero(v: &Vector3, what: &str, dec: &mut Decider) -> Result<(), Refusal> {
    math::validate_vector(v, dec)?;
    if math::sign(&v.norm_squared(), dec)? == Sign::Zero {
        return Err(Refusal::new(
            "shapes.zero-vector",
            format!("{what} is zero"),
        ));
    }
    Ok(())
}

fn curve_depth(curve: &Curve) -> usize {
    match curve {
        Curve::Charted(ChartedCurve::Offset(c)) => 1 + curve_depth(&c.basis),
        _ => 0,
    }
}

fn surface_depth(surface: &crate::Surface) -> usize {
    match surface {
        crate::Surface::Charted(s) => {
            1 + match s {
                ChartedSurface::Offset(s) => surface_depth(&s.basis),
                ChartedSurface::Revolved(RevolvedSurface { curve, .. })
                | ChartedSurface::Extruded(ExtrudedSurface { curve, .. }) => curve_depth(curve),
                ChartedSurface::Spline(_) | ChartedSurface::TorusInside(_) => 0,
            }
        }
        _ => 0,
    }
}

fn shallow(depth: usize) -> Result<(), Refusal> {
    if depth < DEEPEST {
        Ok(())
    } else {
        Err(Refusal::new(
            "shapes.nested-definition",
            format!("a curve or surface is defined through more than {DEEPEST} others"),
        ))
    }
}

/// Refuses a curve that only names other objects of a store: it has no
/// parameters of its own to build on.
fn parametric(curve: &Curve) -> Result<(), Refusal> {
    match curve {
        Curve::Intersection(_) | Curve::PatchSection(_) | Curve::PatchPair(_) | Curve::Ray(_) => {
            Err(Refusal::new(
                "shapes.curve-without-parameters",
                "a curve that is only known as a meeting cannot be swept, turned or set off",
            ))
        }
        _ => Ok(()),
    }
}

impl Parabola {
    /// Checks the directions and the focal distance.
    pub fn new(
        vertex: Point3,
        normal: Vector3,
        axis_dir: Vector3,
        focal: Real,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        math::validate_point(&vertex, dec)?;
        math::validate_vector(&normal, dec)?;
        math::validate_vector(&axis_dir, dec)?;
        math::validate(&focal, dec)?;
        math::directions(&normal, &axis_dir, dec)?;
        math::positive(&focal, "shapes.non-positive-focal-distance", dec)?;
        math::perpendicular(&normal, &axis_dir, dec)?;
        Ok(Self {
            vertex,
            normal,
            axis_dir,
            focal,
        })
    }
}

impl Hyperbola {
    /// Checks the directions and both squared semi-axes.
    pub fn new(
        center: Point3,
        normal: Vector3,
        major_dir: Vector3,
        major_sq: Real,
        minor_sq: Real,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        math::validate_point(&center, dec)?;
        math::validate_vector(&normal, dec)?;
        math::validate_vector(&major_dir, dec)?;
        math::validate(&major_sq, dec)?;
        math::validate(&minor_sq, dec)?;
        math::directions(&normal, &major_dir, dec)?;
        math::positive(&major_sq, "shapes.hyperbola-axes", dec)?;
        math::positive(&minor_sq, "shapes.hyperbola-axes", dec)?;
        math::perpendicular(&normal, &major_dir, dec)?;
        Ok(Self {
            center,
            normal,
            major_dir,
            major_sq,
            minor_sq,
        })
    }
}

impl OffsetCurve {
    /// A curve beside `basis`. The distance may have either sign.
    pub fn new(
        basis: Curve,
        reference: Vector3,
        distance: Real,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        parametric(&basis)?;
        shallow(curve_depth(&basis))?;
        nonzero(&reference, "the direction an offset is square to", dec)?;
        math::validate(&distance, dec)?;
        Ok(Self {
            basis: Arc::new(basis),
            reference,
            distance,
        })
    }
    /// The curve it is beside.
    pub fn basis(&self) -> &Curve {
        &self.basis
    }
    /// The direction the way across is square to.
    pub fn reference(&self) -> &Vector3 {
        &self.reference
    }
    /// How far across, with its side.
    pub fn distance(&self) -> &Real {
        &self.distance
    }
}

impl RevolvedSurface {
    /// `curve` turned about the axis through `origin`.
    pub fn new(
        curve: Curve,
        origin: Point3,
        axis: Vector3,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        parametric(&curve)?;
        shallow(1 + curve_depth(&curve))?;
        math::validate_point(&origin, dec)?;
        nonzero(&axis, "the axis of a turned surface", dec)?;
        Ok(Self {
            curve: Arc::new(curve),
            origin,
            axis,
            part: None,
        })
    }
    /// The same surface from one part of its curve, the lower parameter first. A
    /// curve that is its own mirror image across the axis gives every point twice,
    /// once with each side out, and one half of it gives the surface once. The curve
    /// has its ends there, and its parameter no longer repeats.
    pub fn over(self, part: [Real; 2], dec: &mut Decider) -> Result<Self, Refusal> {
        for end in &part {
            math::validate(end, dec)?;
        }
        if math::sign(&(&part[1] - &part[0]), dec)? != Sign::Positive {
            return Err(Refusal::new(
                "shapes.empty-range",
                "the part of a turned curve has no length",
            ));
        }
        Ok(Self {
            part: Some(part),
            ..self
        })
    }
    /// The part of the curve that is turned, where it is not all of it.
    pub fn part(&self) -> Option<&[Real; 2]> {
        self.part.as_ref()
    }
    /// The curve that is turned.
    pub fn curve(&self) -> &Curve {
        &self.curve
    }
    /// A point of the axis.
    pub fn origin(&self) -> &Point3 {
        &self.origin
    }
    /// The direction of the axis.
    pub fn axis(&self) -> &Vector3 {
        &self.axis
    }
}

impl ExtrudedSurface {
    /// `curve` swept along `direction`.
    pub fn new(curve: Curve, direction: Vector3, dec: &mut Decider) -> Result<Self, Refusal> {
        parametric(&curve)?;
        shallow(1 + curve_depth(&curve))?;
        nonzero(&direction, "the direction of a swept surface", dec)?;
        Ok(Self {
            curve: Arc::new(curve),
            direction,
        })
    }
    /// The curve that is swept.
    pub fn curve(&self) -> &Curve {
        &self.curve
    }
    /// What one of the second parameter moves a point by.
    pub fn direction(&self) -> &Vector3 {
        &self.direction
    }
}

impl OffsetSurface {
    /// A surface beside `basis`. The distance may have either sign.
    pub fn new(basis: crate::Surface, distance: Real, dec: &mut Decider) -> Result<Self, Refusal> {
        shallow(1 + surface_depth(&basis))?;
        math::validate(&distance, dec)?;
        Ok(Self {
            basis: Arc::new(basis),
            distance,
        })
    }
    /// The surface it is beside.
    pub fn basis(&self) -> &crate::Surface {
        &self.basis
    }
    /// How far along the normal of the other's parameters, with its side.
    pub fn distance(&self) -> &Real {
        &self.distance
    }
}

impl TorusInside {
    /// Checks the directions and `0 < major < minor`.
    pub fn new(
        center: Point3,
        axis: Vector3,
        major: Real,
        minor: Real,
        ref_dir: Vector3,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        math::validate_point(&center, dec)?;
        math::validate_vector(&axis, dec)?;
        math::validate(&major, dec)?;
        math::validate(&minor, dec)?;
        math::validate_vector(&ref_dir, dec)?;
        math::directions(&axis, &ref_dir, dec)?;
        math::positive(&major, "shapes.non-positive-radius", dec)?;
        math::positive(&minor, "shapes.non-positive-radius", dec)?;
        if math::sign(&(&minor - &major), dec)? != Sign::Positive {
            return Err(Refusal::new(
                "shapes.torus-has-no-inside",
                "only a tube wider than its circle has a part inside",
            ));
        }
        math::perpendicular(&axis, &ref_dir, dec)?;
        Ok(Self {
            center,
            axis,
            major,
            minor,
            ref_dir,
        })
    }
}

fn point_fields(p: &Point3) -> [&Real; 3] {
    [&p.x, &p.y, &p.z]
}

fn vector_fields(v: &Vector3) -> [&Real; 3] {
    [&v.x, &v.y, &v.z]
}

/// Whether two lists of numbers are given the same way.
fn same(a: &[&Real], b: &[&Real]) -> bool {
    a.len() == b.len() && std::iter::zip(a, b).all(|(a, b)| a.same_definition(b))
}

impl ChartedCurve {
    pub(crate) fn kind(&self) -> CurveKind {
        match self {
            Self::Parabola(_) => CurveKind::Parabola,
            Self::Hyperbola(_) => CurveKind::Hyperbola,
            Self::Offset(_) => CurveKind::Offset,
        }
    }

    /// The numbers of the definition, without those of a curve inside.
    fn numbers(&self) -> Vec<&Real> {
        let mut out = Vec::with_capacity(11);
        match self {
            Self::Parabola(c) => {
                out.extend(point_fields(&c.vertex));
                out.extend(vector_fields(&c.normal));
                out.extend(vector_fields(&c.axis_dir));
                out.push(&c.focal);
            }
            Self::Hyperbola(c) => {
                out.extend(point_fields(&c.center));
                out.extend(vector_fields(&c.normal));
                out.extend(vector_fields(&c.major_dir));
                out.extend([&c.major_sq, &c.minor_sq]);
            }
            Self::Offset(c) => {
                out.extend(vector_fields(&c.reference));
                out.push(&c.distance);
            }
        }
        out
    }

    pub(crate) fn has_rational_definition(&self) -> bool {
        self.numbers().iter().all(|x| x.rational_ref().is_some())
            && match self {
                Self::Offset(c) => c.basis.has_rational_definition(),
                Self::Parabola(_) | Self::Hyperbola(_) => true,
            }
    }

    pub(crate) fn same_definition(&self, other: &Self) -> bool {
        same(&self.numbers(), &other.numbers())
            && match (self, other) {
                (Self::Offset(a), Self::Offset(b)) => a.basis.same_definition(&b.basis),
                _ => self.kind() == other.kind(),
            }
    }

    pub(crate) fn is_closed(&self) -> Option<bool> {
        match self {
            Self::Parabola(_) | Self::Hyperbola(_) => Some(false),
            Self::Offset(c) => c.basis.is_closed(),
        }
    }

    pub(crate) fn moved(&self, mover: &mut Mover<'_>) -> Result<Self, crate::IntersectionCurve> {
        let map = mover.map();
        Ok(match self {
            Self::Parabola(c) => Self::Parabola(Parabola {
                vertex: map.apply_point(&c.vertex),
                normal: map.axial(&c.normal),
                axis_dir: map.apply_vector(&c.axis_dir),
                focal: c.focal.clone(),
            }),
            Self::Hyperbola(c) => Self::Hyperbola(Hyperbola {
                center: map.apply_point(&c.center),
                normal: map.axial(&c.normal),
                major_dir: map.apply_vector(&c.major_dir),
                major_sq: c.major_sq.clone(),
                minor_sq: c.minor_sq.clone(),
            }),
            // Slope cross reference changes side in a mirror, so the
            // reference turns round there.
            Self::Offset(c) => Self::Offset(OffsetCurve {
                basis: Arc::new(mover.curve(&c.basis)?),
                reference: map.axial(&c.reference),
                distance: c.distance.clone(),
            }),
        })
    }

    /// An enclosure of the point at `t`, or `None` for an offset, which has
    /// only its binary64 form.
    pub(crate) fn evaluate(&self, t: &Ball, dec: &Decider) -> Result<Option<[Ball; 3]>, Refusal> {
        let bits = t.precision();
        let (origin, normal, first, x, y) = match self {
            Self::Parabola(c) => {
                let focal = dec.enclose_at(&c.focal, bits)?;
                let two = Ball::from_rational(&Rational::from_i64(2), bits);
                let (x, y) = (&focal * &t.square(), &(&focal * &two) * t);
                (&c.vertex, &c.normal, &c.axis_dir, x, y)
            }
            Self::Hyperbola(c) => {
                let radius = |square: &Real| {
                    Ok::<_, Refusal>(
                        dec.enclose_at(square, bits)?
                            .sqrt()
                            .expect("a positive squared semi-axis"),
                    )
                };
                let half = Ball::from_rational(&Rational::from_ratio(1, 2).expect("a half"), bits);
                let (up, down) = (t.exp(), (-t).exp());
                let (cosh, sinh) = (&(&up + &down) * &half, &(&up - &down) * &half);
                let (x, y) = (&radius(&c.major_sq)? * &cosh, &radius(&c.minor_sq)? * &sinh);
                (&c.center, &c.normal, &c.major_dir, x, y)
            }
            Self::Offset(_) => return Ok(None),
        };
        let [e, f, _] = math::frame(normal, first, bits, dec)?;
        let aside = math::add(&math::scale(&e, &x), &math::scale(&f, &y));
        Ok(Some(math::add(&math::point(origin, bits, dec)?, &aside)))
    }
}

impl ChartedSurface {
    pub(crate) fn kind(&self) -> SurfaceKind {
        match self {
            Self::Spline(_) => SurfaceKind::Spline,
            Self::Revolved(_) => SurfaceKind::Revolved,
            Self::Extruded(_) => SurfaceKind::Extruded,
            Self::Offset(_) => SurfaceKind::Offset,
            Self::TorusInside(_) => SurfaceKind::TorusInside,
        }
    }

    fn numbers(&self) -> Vec<&Real> {
        let mut out = Vec::with_capacity(11);
        match self {
            Self::Spline(_) => {}
            Self::Revolved(s) => {
                out.extend(point_fields(&s.origin));
                out.extend(vector_fields(&s.axis));
                out.extend(s.part.iter().flatten());
            }
            Self::Extruded(s) => out.extend(vector_fields(&s.direction)),
            Self::Offset(s) => out.push(&s.distance),
            Self::TorusInside(s) => {
                out.extend(point_fields(&s.center));
                out.extend(vector_fields(&s.axis));
                out.extend(vector_fields(&s.ref_dir));
                out.extend([&s.major, &s.minor]);
            }
        }
        out
    }

    pub(crate) fn has_rational_definition(&self) -> bool {
        self.numbers().iter().all(|x| x.rational_ref().is_some())
            && match self {
                Self::Spline(s) => s.has_rational_definition(),
                Self::Revolved(s) => s.curve.has_rational_definition(),
                Self::Extruded(s) => s.curve.has_rational_definition(),
                Self::Offset(s) => s.basis.has_rational_definition(),
                Self::TorusInside(_) => true,
            }
    }

    pub(crate) fn same_definition(&self, other: &Self) -> bool {
        same(&self.numbers(), &other.numbers())
            && match (self, other) {
                (Self::Spline(a), Self::Spline(b)) => a.same_definition(b),
                (Self::Revolved(a), Self::Revolved(b)) => a.curve.same_definition(&b.curve),
                (Self::Extruded(a), Self::Extruded(b)) => a.curve.same_definition(&b.curve),
                (Self::Offset(a), Self::Offset(b)) => a.basis.same_definition(&b.basis),
                _ => self.kind() == other.kind(),
            }
    }

    /// Whether two definitions are one object. Equal numbers that were made
    /// twice are two.
    pub(crate) fn shares_definition(&self, other: &Self) -> bool {
        match (self, other) {
            (Self::Spline(a), Self::Spline(b)) => Arc::ptr_eq(a, b),
            (Self::Revolved(a), Self::Revolved(b)) => {
                Arc::ptr_eq(&a.curve, &b.curve) && self.shares_numbers(other)
            }
            (Self::Extruded(a), Self::Extruded(b)) => {
                Arc::ptr_eq(&a.curve, &b.curve) && self.shares_numbers(other)
            }
            (Self::Offset(a), Self::Offset(b)) => {
                Arc::ptr_eq(&a.basis, &b.basis) && self.shares_numbers(other)
            }
            (Self::TorusInside(_), Self::TorusInside(_)) => self.shares_numbers(other),
            _ => false,
        }
    }

    fn shares_numbers(&self, other: &Self) -> bool {
        let (own, others) = (self.numbers(), other.numbers());
        own.len() == others.len() && std::iter::zip(own, others).all(|(a, b)| a.same_node(b))
    }

    /// The image under a motion, with every parameter kept.
    pub(crate) fn mapped(&self, map: &Isometry) -> Self {
        let curve = |curve: &Arc<Curve>| {
            // The constructors refuse a curve that names objects of a store.
            Arc::new(map.curve(curve).expect("a curve with its own definition"))
        };
        match self {
            Self::Spline(s) => Self::Spline(Arc::new(s.mapped(map))),
            Self::Revolved(s) => Self::Revolved(RevolvedSurface {
                curve: curve(&s.curve),
                origin: map.apply_point(&s.origin),
                axis: map.axial(&s.axis),
                part: s.part.clone(),
            }),
            Self::Extruded(s) => Self::Extruded(ExtrudedSurface {
                curve: curve(&s.curve),
                direction: map.apply_vector(&s.direction),
            }),
            // The normal of the parameters changes side in a mirror. Those of
            // a plane or a round surface do not: their charts turn instead.
            Self::Offset(s) => Self::Offset(OffsetSurface {
                basis: Arc::new(map.surface(&s.basis)),
                distance: if map.reversing() && s.basis.mirrored_parameters() == [false; 2] {
                    -&s.distance
                } else {
                    s.distance.clone()
                },
            }),
            Self::TorusInside(s) => Self::TorusInside(TorusInside {
                center: map.apply_point(&s.center),
                axis: map.apply_vector(&s.axis),
                major: s.major.clone(),
                minor: s.minor.clone(),
                ref_dir: map.apply_vector(&s.ref_dir),
            }),
        }
    }

    /// An enclosure of the point at a place. An offset has only its binary64
    /// form and refuses.
    pub(crate) fn evaluate(&self, u: &Ball, v: &Ball, dec: &Decider) -> Result<[Ball; 3], Refusal> {
        let bits = u.precision().max(v.precision());
        let on = |curve: &Curve, t: &Ball| curve.evaluate(t, dec)?.ok_or_else(only_binary64);
        match self {
            Self::Spline(s) => s.evaluate(u, v, dec),
            Self::Extruded(s) => {
                let way = [
                    dec.enclose_at(&s.direction.x, bits)?,
                    dec.enclose_at(&s.direction.y, bits)?,
                    dec.enclose_at(&s.direction.z, bits)?,
                ];
                Ok(math::add(&on(&s.curve, u)?, &math::scale(&way, v)))
            }
            Self::Revolved(s) => {
                // Rodrigues' formula about the unit axis.
                let p = on(&s.curve, v)?;
                let origin = math::point(&s.origin, bits, dec)?;
                let axis = math::unit(&s.axis, bits, dec)?;
                let d: [Ball; 3] = std::array::from_fn(|i| &p[i] - &origin[i]);
                let along = &(&(&d[0] * &axis[0]) + &(&d[1] * &axis[1])) + &(&d[2] * &axis[2]);
                let across: [Ball; 3] = std::array::from_fn(|i| {
                    let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                    &(&axis[j] * &d[k]) - &(&axis[k] * &d[j])
                });
                let (sin, cos) = (u.sin(), u.cos());
                Ok(std::array::from_fn(|i| {
                    let kept = &axis[i] * &along;
                    let turned = &(&(&d[i] - &kept) * &cos) + &(&across[i] * &sin);
                    &(&origin[i] + &kept) + &turned
                }))
            }
            Self::TorusInside(s) => {
                let [x, y, z] = math::frame(&s.axis, &s.ref_dir, bits, dec)?;
                let (major, minor) = (
                    dec.enclose_at(&s.major, bits)?,
                    dec.enclose_at(&s.minor, bits)?,
                );
                let out = &major + &(&minor * &v.cos());
                let around = math::add(
                    &math::scale(&x, &(&out * &u.cos())),
                    &math::scale(&y, &(&out * &u.sin())),
                );
                let up = math::scale(&z, &(&minor * &v.sin()));
                Ok(math::add(
                    &math::point(&s.center, bits, dec)?,
                    &math::add(&around, &up),
                ))
            }
            Self::Offset(_) => Err(only_binary64()),
        }
    }
}

pub(crate) fn only_binary64() -> Refusal {
    Refusal::new(
        "shapes.no-enclosure",
        "an offset has no enclosing evaluator; its points are worked out in ordinary numbers",
    )
}
