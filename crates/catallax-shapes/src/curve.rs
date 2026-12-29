//! Analytic, finite B-spline and certified intersection curves by definition.

use crate::{BSplineCurve, GeomStore, Point3, PointId, Pose, SurfaceId, Vector3, math};
use catallax_numbers::{Ball, Decider, Rational, Real, RealPoly, Refusal, Sign};

/// The kind of a curve.
#[non_exhaustive]
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug, catallax_numbers::Transfer)]
pub enum CurveKind {
    /// Straight line.
    Line,
    /// Circle.
    Circle,
    /// Ellipse.
    Ellipse,
    /// Intersection component.
    Intersection,
    /// Finite positive-weight B-spline curve.
    BSpline,
    /// Exact analytic section selected by a complete patch-parameter cell cover.
    PatchSection,
    /// Exact meeting selected by a complete two-source parameter cover.
    PatchPair,
    /// Half-line including its apex.
    Ray,
    /// Parabola.
    Parabola,
    /// One branch of a hyperbola.
    Hyperbola,
    /// A curve beside another.
    Offset,
}

/// A line `origin + t dir`.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Line {
    /// Parameter origin.
    pub origin: Point3,
    /// Nonzero natural direction.
    pub dir: Vector3,
}

/// A half-line with a checked nonzero forward direction.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Ray(pub(crate) Line);

impl Ray {
    /// Checks the apex and forward direction before constructing a ray.
    pub fn new(apex: Point3, forward: Vector3, dec: &mut Decider) -> Result<Self, Refusal> {
        Line::new(apex, forward, dec).map(Self)
    }

    /// The whole line through the apex with the ray's forward direction.
    pub fn carrier(&self) -> &Line {
        &self.0
    }

    /// Checks the forward half-space. Callers must establish carrier membership separately.
    pub fn retains(&self, point: &Point3, dec: &mut Decider) -> Result<bool, Refusal> {
        Ok(math::sign(&point.minus(&self.0.origin).dot(&self.0.dir), dec)? != Sign::Negative)
    }
}

/// A circle, counter-clockwise when viewed from its normal tip.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Circle {
    /// Centre.
    pub center: Point3,
    /// Nonzero plane normal.
    pub normal: Vector3,
    /// Positive squared radius.
    pub radius_sq: Real,
    /// Nonzero perpendicular seam direction.
    pub ref_dir: Vector3,
}

/// An ellipse, counter-clockwise when viewed from its normal tip.
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub struct Ellipse {
    /// Centre.
    pub center: Point3,
    /// Nonzero plane normal.
    pub normal: Vector3,
    /// Nonzero perpendicular major-axis and seam direction.
    pub major_dir: Vector3,
    /// Squared major semi-axis.
    pub major_sq: Real,
    /// Squared minor semi-axis, with `0 < minor_sq < major_sq`.
    pub minor_sq: Real,
}

/// A connected regular component of the named surfaces through its witness.
/// Natural direction is `grad f0 x grad f1`.
#[derive(Clone, PartialEq, Eq, Hash, Debug, catallax_numbers::Transfer)]
pub struct IntersectionCurve {
    /// Defining surface pair.
    pub surfaces: [SurfaceId; 2],
    /// Regular witness point.
    pub witness: PointId,
}

impl Line {
    /// Validates all expression domains before proving the direction nonzero.
    pub fn new(origin: Point3, dir: Vector3, dec: &mut Decider) -> Result<Self, Refusal> {
        math::validate_point(&origin, dec)?;
        math::validate_vector(&dir, dec)?;
        if math::sign(&dir.norm_squared(), dec)? == Sign::Zero {
            return Err(Refusal::new("shapes.zero-vector", "line direction is zero"));
        }
        Ok(Self { origin, dir })
    }
}
impl Circle {
    /// Validates expression domains, directions, radius and perpendicularity.
    pub fn new(
        center: Point3,
        normal: Vector3,
        radius_sq: Real,
        ref_dir: Vector3,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        math::validate_point(&center, dec)?;
        math::validate_vector(&normal, dec)?;
        math::validate(&radius_sq, dec)?;
        math::validate_vector(&ref_dir, dec)?;
        math::directions(&normal, &ref_dir, dec)?;
        math::positive(&radius_sq, "shapes.non-positive-radius", dec)?;
        math::perpendicular(&normal, &ref_dir, dec)?;
        Ok(Self {
            center,
            normal,
            radius_sq,
            ref_dir,
        })
    }
}
struct EllipseFrame {
    center: [Ball; 3],
    x: [Ball; 3],
    y: [Ball; 3],
    a: Ball,
    b: Ball,
}

impl EllipseFrame {
    fn new(
        center: &Point3,
        normal: &Vector3,
        reference: &Vector3,
        major: &Real,
        minor: &Real,
        precision: u32,
        dec: &Decider,
    ) -> Result<Self, Refusal> {
        let [x, y, _] = math::frame(normal, reference, precision, dec)?;
        // Keep the chart's rounding order and its two radius enclosures.
        let radius = |sq| {
            Ok::<_, Refusal>(
                dec.ball_at(sq, precision)?
                    .sqrt()
                    .expect("positive squared radius"),
            )
        };
        let (a, b) = (radius(major)?, radius(minor)?);
        Ok(Self {
            center: math::read_point(center, precision, dec)?,
            x,
            y,
            a,
            b,
        })
    }

    fn at(&self, t: &Ball) -> [Ball; 3] {
        let a = &self.a * &t.cos();
        let b = &self.b * &t.sin();
        math::add(
            &self.center,
            &math::add(&math::scale(&self.x, &a), &math::scale(&self.y, &b)),
        )
    }
}

impl Circle {
    /// Exact point at parameter zero, independent of the normal.
    pub fn parameter_origin(&self) -> Point3 {
        self.center.plus(
            &self
                .ref_dir
                .scaled(&(&self.radius_sq / &self.ref_dir.norm_squared()).sqrt()),
        )
    }

    /// The ordinary sample in the plane chart, followed by the projected
    /// centre and the cosine and sine radius vectors. All four use the two
    /// frames already enclosed to evaluate and project that one sample.
    pub fn sample_with_planar_carrier(
        &self,
        t: &Ball,
        plane: &crate::Plane,
        dec: &Decider,
    ) -> Result<[[Ball; 2]; 4], Refusal> {
        let bits = t.precision();
        let frame = EllipseFrame::new(
            &self.center,
            &self.normal,
            &self.ref_dir,
            &self.radius_sq,
            &self.radius_sq,
            bits,
            dec,
        )?;
        let p = frame.at(t);
        let x = math::scale(&frame.x, &frame.a);
        let y = math::scale(&frame.y, &frame.b);
        let inputs = [(&p, true), (&frame.center, true), (&x, false), (&y, false)];
        let project = |axis: &Vector3| {
            math::project_many(
                inputs,
                &plane.origin,
                axis,
                bits.max(64).saturating_add(32),
                dec,
            )
        };
        let u = project(&plane.ref_dir)?;
        let v = project(&plane.normal.cross(&plane.ref_dir))?;
        Ok(std::array::from_fn(|i| {
            [u[i].with_precision(bits), v[i].with_precision(bits)]
        }))
    }
}

impl Ellipse {
    /// Validates expression domains before proving the strict ellipse axes.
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
        if math::sign(&minor_sq, dec)? != Sign::Positive
            || math::sign(&(&major_sq - &minor_sq), dec)? != Sign::Positive
        {
            return Err(Refusal::new(
                "shapes.ellipse-axes",
                "ellipse requires 0 < minor_sq < major_sq",
            ));
        }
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

/// An exact analytic or B-spline curve, or a certified intersection component.
#[non_exhaustive]
#[derive(Clone, Debug, catallax_numbers::Transfer)]
pub enum Curve {
    /// Line.
    Line(Line),
    /// Circle.
    Circle(Circle),
    /// Ellipse.
    Ellipse(Ellipse),
    /// Intersection component.
    Intersection(IntersectionCurve),
    /// Genuine finite B-spline geometry, including shared surface boundaries.
    BSpline(BSplineCurve),
    /// Exact regular section of one finite rational patch by a plane, cylinder
    /// or sphere.
    PatchSection(crate::PatchSectionBranch),
    /// Exact regular component of two finite rational source covers.
    PatchPair(crate::PatchPairCurve),
    /// Half-line with a forward domain on its carrier.
    Ray(Ray),
    /// A curve known by its parameters alone.
    Charted(crate::ChartedCurve),
}

impl Curve {
    /// Curve kind.
    pub fn kind(&self) -> CurveKind {
        match self {
            Self::Line(_) => CurveKind::Line,
            Self::Ray(_) => CurveKind::Ray,
            Self::Circle(_) => CurveKind::Circle,
            Self::Ellipse(_) => CurveKind::Ellipse,
            Self::Intersection(_) => CurveKind::Intersection,
            Self::BSpline(_) => CurveKind::BSpline,
            Self::PatchSection(_) => CurveKind::PatchSection,
            Self::PatchPair(_) => CurveKind::PatchPair,
            Self::Charted(curve) => curve.kind(),
        }
    }

    fn definition_fields(&self) -> Option<[Option<&Real>; 11]> {
        let (origin, axis, reference, major, minor) = match self {
            Self::Line(c) | Self::Ray(Ray(c)) => (&c.origin, &c.dir, None, None, None),
            Self::Circle(c) => (
                &c.center,
                &c.normal,
                Some(&c.ref_dir),
                Some(&c.radius_sq),
                None,
            ),
            Self::Ellipse(c) => (
                &c.center,
                &c.normal,
                Some(&c.major_dir),
                Some(&c.major_sq),
                Some(&c.minor_sq),
            ),
            Self::Intersection(_)
            | Self::BSpline(_)
            | Self::PatchSection(_)
            | Self::PatchPair(_)
            | Self::Charted(_) => {
                return None;
            }
        };
        Some([
            Some(&origin.x),
            Some(&origin.y),
            Some(&origin.z),
            Some(&axis.x),
            Some(&axis.y),
            Some(&axis.z),
            reference.map(|v| &v.x),
            reference.map(|v| &v.y),
            reference.map(|v| &v.z),
            major,
            minor,
        ])
    }

    /// Whether all analytic defining scalars have cheap rational values.
    /// Intersection components require their carrier and selector context.
    pub fn has_rational_definition(&self) -> bool {
        if let Self::BSpline(curve) = self {
            return curve.has_rational_definition();
        }
        if let Self::Charted(curve) = self {
            return curve.has_rational_definition();
        }
        self.definition_fields().is_some_and(|fields| {
            fields
                .into_iter()
                .flatten()
                .all(|value| value.rational_ref().is_some())
        })
    }

    /// Safe definition identity, not a test for different geometric point sets.
    /// A false result requires a geometric predicate before concluding apartness.
    pub fn same_definition(&self, other: &Self) -> bool {
        if self.kind() != other.kind() {
            return false;
        }
        if let (Self::BSpline(a), Self::BSpline(b)) = (self, other) {
            return a.same_definition(b);
        }
        if let (Self::PatchSection(a), Self::PatchSection(b)) = (self, other) {
            return a.same_definition(b);
        }
        if let (Self::PatchPair(a), Self::PatchPair(b)) = (self, other) {
            return a.same_definition(b);
        }
        if let (Self::Charted(a), Self::Charted(b)) = (self, other) {
            return a.same_definition(b);
        }
        match (self.definition_fields(), other.definition_fields()) {
            (Some(a), Some(b)) => a.into_iter().zip(b).all(|(a, b)| match (a, b) {
                (Some(a), Some(b)) => a.same_definition(b),
                (None, None) => true,
                _ => false,
            }),
            (None, None) => {
                matches!((self, other), (Self::Intersection(a), Self::Intersection(b)) if a == b)
            }
            _ => false,
        }
    }

    /// Global defining equations in their documented order, when available.
    /// A multi-span B-spline has no single global equation set. Intersection
    /// and ray equations still require the retained domain selector.
    pub fn equations(&self, store: &GeomStore) -> Option<Vec<RealPoly>> {
        Some(match self {
            Self::Line(c) | Self::Ray(Ray(c)) => {
                math::cross(&math::displacement(&c.origin), &c.dir)
                    .into_iter()
                    .filter(|p| !p.rational().is_some_and(|r| r.is_zero()))
                    .collect()
            }
            Self::Circle(c) => {
                let d = math::displacement(&c.center);
                vec![
                    math::dot(&d, &c.normal),
                    math::norm(&d) - RealPoly::constant(3, c.radius_sq.clone()),
                ]
            }
            Self::Ellipse(c) => {
                let d = math::displacement(&c.center);
                let second = c.normal.cross(&c.major_dir);
                let a = math::dot(&d, &c.major_dir);
                let b = math::dot(&d, &second);
                vec![
                    math::dot(&d, &c.normal),
                    (&a * &a).scale(&(&Real::one() / &(&c.major_dir.norm_squared() * &c.major_sq)))
                        + (&b * &b)
                            .scale(&(&Real::one() / &(&second.norm_squared() * &c.minor_sq)))
                        - RealPoly::constant(3, Real::one()),
                ]
            }
            Self::Intersection(c) => vec![
                store.implicit(c.surfaces[0])?.clone(),
                store.implicit(c.surfaces[1])?.clone(),
            ],
            Self::BSpline(_) | Self::PatchSection(_) | Self::PatchPair(_) | Self::Charted(_) => {
                return None;
            }
        })
    }

    /// Cheap closure query; component closure requires an intersection proof.
    pub fn is_closed(&self) -> Option<bool> {
        match self {
            Self::Line(_) | Self::Ray(_) => Some(false),
            Self::Circle(_) | Self::Ellipse(_) => Some(true),
            Self::Intersection(_) => None,
            Self::BSpline(curve) => curve.is_closed(),
            Self::PatchSection(curve) => Some(curve.is_closed()),
            Self::PatchPair(curve) => Some(curve.is_closed()),
            Self::Charted(curve) => curve.is_closed(),
        }
    }

    /// Applies a validated rigid pose; intersection definitions retain their objects.
    pub fn transformed(&self, pose: &Pose) -> Option<Curve> {
        Some(match self {
            Self::Line(c) => Self::Line(Line {
                origin: pose.apply_point(&c.origin),
                dir: pose.apply_vector(&c.dir),
            }),
            Self::Ray(Ray(c)) => Self::Ray(Ray(Line {
                origin: pose.apply_point(&c.origin),
                dir: pose.apply_vector(&c.dir),
            })),
            Self::Circle(c) => Self::Circle(Circle {
                center: pose.apply_point(&c.center),
                normal: pose.apply_vector(&c.normal),
                radius_sq: c.radius_sq.clone(),
                ref_dir: pose.apply_vector(&c.ref_dir),
            }),
            Self::Ellipse(c) => Self::Ellipse(Ellipse {
                center: pose.apply_point(&c.center),
                normal: pose.apply_vector(&c.normal),
                major_dir: pose.apply_vector(&c.major_dir),
                major_sq: c.major_sq.clone(),
                minor_sq: c.minor_sq.clone(),
            }),
            Self::BSpline(curve) => Self::BSpline(curve.transformed(pose)),
            Self::PatchSection(_) | Self::PatchPair(_) | Self::Charted(_) => {
                return crate::Isometry::from(pose).curve(self);
            }
            Self::Intersection(_) => return None,
        })
    }

    /// [`Self::evaluate`] at one parameter, for a check that looks at a fixed
    /// number of places. Reading known coordinates charges nothing.
    pub fn sample(
        &self,
        parameter: &Rational,
        precision: u32,
        dec: &Decider,
    ) -> Result<Option<[Ball; 3]>, Refusal> {
        let at = Ball::from_rational(parameter, precision);
        match self {
            Self::BSpline(curve) => curve.sample(parameter, precision, dec).map(Some),
            Self::Line(line) => {
                let origin = math::read_point(&line.origin, precision, dec)?;
                let direction = [
                    dec.ball_at(&line.dir.x, precision)?,
                    dec.ball_at(&line.dir.y, precision)?,
                    dec.ball_at(&line.dir.z, precision)?,
                ];
                Ok(Some(math::add(&origin, &math::scale(&direction, &at))))
            }
            _ => self.evaluate(&at, dec),
        }
    }

    /// Certified chart enclosure. Rays and intersection definitions have no chart here.
    pub fn evaluate(&self, t: &Ball, dec: &Decider) -> Result<Option<[Ball; 3]>, Refusal> {
        let precision = t.precision();
        let (center, normal, reference, major, minor) = match self {
            Self::Line(c) => {
                let origin = math::point(&c.origin, precision, dec)?;
                let direction = [
                    dec.enclose_at(&c.dir.x, precision)?,
                    dec.enclose_at(&c.dir.y, precision)?,
                    dec.enclose_at(&c.dir.z, precision)?,
                ];
                return Ok(Some(math::add(&origin, &math::scale(&direction, t))));
            }
            Self::Circle(c) => (&c.center, &c.normal, &c.ref_dir, &c.radius_sq, &c.radius_sq),
            Self::Ellipse(c) => (&c.center, &c.normal, &c.major_dir, &c.major_sq, &c.minor_sq),
            Self::Ray(_) | Self::Intersection(_) | Self::PatchSection(_) | Self::PatchPair(_) => {
                return Ok(None);
            }
            Self::BSpline(curve) => return curve.evaluate(t, dec).map(Some),
            Self::Charted(curve) => return curve.evaluate(t, dec),
        };
        Ok(Some(
            EllipseFrame::new(center, normal, reference, major, minor, precision, dec)?.at(t),
        ))
    }

    /// Exact parameter-origin point, retaining expressions and meeting definitions.
    /// A curve beside another has none: it answers with that of the other.
    pub fn parameter_origin(&self, store: &GeomStore) -> Point3 {
        match self {
            Self::Line(c) | Self::Ray(Ray(c)) => c.origin.clone(),
            Self::Circle(c) => c.parameter_origin(),
            Self::Ellipse(c) => c.center.plus(
                &c.major_dir
                    .scaled(&(&c.major_sq / &c.major_dir.norm_squared()).sqrt()),
            ),
            Self::Intersection(c) => store.position(c.witness),
            Self::BSpline(curve) => curve.control(0).clone(),
            Self::PatchSection(curve) => curve.endpoints()[0].clone(),
            Self::PatchPair(curve) => curve.endpoints()[0].clone(),
            Self::Charted(crate::ChartedCurve::Parabola(c)) => c.vertex.clone(),
            Self::Charted(crate::ChartedCurve::Hyperbola(c)) => c.center.plus(
                &c.major_dir
                    .scaled(&(&c.major_sq / &c.major_dir.norm_squared()).sqrt()),
            ),
            Self::Charted(crate::ChartedCurve::Offset(c)) => c.basis().parameter_origin(store),
        }
    }
}
