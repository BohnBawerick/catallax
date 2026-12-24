//! Binary64 readings of the kernel's curves and surfaces, and the two
//! searches the construction runs on them: where a curve crosses a surface,
//! and on which side of a closed boundary a point lies.
//!
//! Every value here is a proposal. A decision taken from one keeps a margin
//! of the tolerances of the entities it compares, and a value inside the
//! margin refuses.
//!
//! Sines, cosines and arctangents go through the `libm` crate, as in the
//! numerical embedding, so the counted work is the same on every machine.

use catallax_numbers::{Decider, Real, Refusal};
use catallax_shapes::{Curve, Point3, Surface, Vector3};

use crate::numerical_embedding::{
    Circle64,
    nurbs::{Curve64, Surface64},
};

pub(super) type V = [f64; 3];

pub(super) fn add(a: V, b: V) -> V {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}
pub(super) fn sub(a: V, b: V) -> V {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
pub(super) fn mul(a: V, s: f64) -> V {
    [a[0] * s, a[1] * s, a[2] * s]
}
pub(super) fn dot(a: V, b: V) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
pub(super) fn cross(a: V, b: V) -> V {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
pub(super) fn norm(a: V) -> f64 {
    dot(a, a).sqrt()
}
pub(super) fn unit(a: V) -> Option<V> {
    let length = norm(a);
    (length.is_finite() && length > 1e-300).then(|| mul(a, 1.0 / length))
}
pub(super) fn distance(a: V, b: V) -> f64 {
    norm(sub(a, b))
}
pub(super) fn lerp(a: V, b: V, share: f64) -> V {
    add(a, mul(sub(b, a), share))
}

pub(super) fn number(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    Ok(dec.enclose_at(value, 128)?.mid().to_f64_nearest())
}
pub(super) fn point64(point: &Point3, dec: &Decider) -> Result<V, Refusal> {
    Ok([
        number(&point.x, dec)?,
        number(&point.y, dec)?,
        number(&point.z, dec)?,
    ])
}
pub(super) fn vector64(vector: &Vector3, dec: &Decider) -> Result<V, Refusal> {
    Ok([
        number(&vector.x, dec)?,
        number(&vector.y, dec)?,
        number(&vector.z, dec)?,
    ])
}

/// A surface as a signed distance: zero on it, positive on the side its
/// natural normal points to, and changing by at most one per millimetre.
#[derive(Clone, Debug)]
pub(super) enum Implicit {
    Plane {
        origin: V,
        normal: V,
    },
    Cylinder {
        origin: V,
        axis: V,
        radius: f64,
    },
    Torus {
        centre: V,
        axis: V,
        major: f64,
        minor: f64,
    },
    /// A cone's nappe, by the sine and cosine of its half angle. `least` is
    /// the smallest radius the face has round the axis.
    Cone {
        apex: V,
        axis: V,
        sin: f64,
        cos: f64,
        least: f64,
    },
    Sphere {
        centre: V,
        radius: f64,
    },
    /// An elliptical wall: two unit directions across the axis, along the
    /// longer and the shorter half width.
    Elliptic {
        origin: V,
        axis: V,
        across: [V; 2],
        half: [f64; 2],
    },
    /// A finite spline carrier as a signed distance: the distance to its
    /// nearest point, with the sign of the side its natural normal is on.
    /// Next to the carrier it is the distance along that normal, so the
    /// surface goes on smoothly for a little way past its own border.
    Patch(std::sync::Arc<Local>),
    /// A spline carrier read near a point: the distance along its natural
    /// normal from the nearest point of the finite carrier. Only for local
    /// steps beside a section a certified record has already found.
    Local(std::sync::Arc<Local>),
}

/// A finite spline carrier for local projection. It has no closed signed
/// distance, so it never decides a crossing or a containment by itself.
pub(super) struct Local {
    surface: Surface64,
    domain: [[f64; 2]; 2],
    /// Starting places for the projection, spread over every knot span.
    seeds: Vec<([f64; 2], V)>,
    /// The least radius of curvature a walk should assume.
    radius: f64,
}

/// The upper end of a parameter range, read from just inside. A face's upper
/// border can be a corner knot of a shared source, where the jet reads the
/// next span's derivatives.
fn just_inside([lo, hi]: [f64; 2]) -> f64 {
    hi - 1e-13 * (hi - lo).max(hi.abs()).max(1.0)
}

impl std::fmt::Debug for Local {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Local")
            .field("domain", &self.domain)
            .finish()
    }
}

impl Local {
    /// A reading of a spline carrier on its face's part of the parameter
    /// domain: an atlas's source can hold other faces beside it.
    pub(super) fn of(
        support: &catallax_shapes::SplineSupport,
        radius: f64,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let source = support.carrier();
        let mut domain = source
            .domain()
            .map(|[a, b]| [a.to_f64_nearest(), b.to_f64_nearest()]);
        if let catallax_shapes::SplineSupport::RationalAtlas(atlas) = support {
            let mut hull = [[f64::INFINITY, f64::NEG_INFINITY]; 2];
            for chart in atlas.charts() {
                for (axis, [lo, hi]) in chart.patch().domain().iter().enumerate() {
                    hull[axis][0] = hull[axis][0].min(lo.to_f64_nearest());
                    hull[axis][1] = hull[axis][1].max(hi.to_f64_nearest());
                }
            }
            if hull.iter().all(|[lo, hi]| lo < hi) {
                domain = hull;
            }
        }
        let surface = Surface64::new(source, dec)?;
        let mut rows: [Vec<f64>; 2] = Default::default();
        for axis in 0..2 {
            let mut cuts = vec![domain[axis][0]];
            cuts.extend(
                surface
                    .internal_knots(axis)
                    .iter()
                    .filter(|k| domain[axis][0] < **k && **k < domain[axis][1]),
            );
            cuts.push(domain[axis][1]);
            cuts.dedup();
            for pair in cuts.windows(2) {
                for k in 0..4 {
                    rows[axis].push(pair[0] + (pair[1] - pair[0]) * k as f64 / 4.0);
                }
            }
            rows[axis].push(just_inside(domain[axis]));
        }
        dec.charge_work((rows[0].len() * rows[1].len()) as u64)?;
        let mut seeds = Vec::with_capacity(rows[0].len() * rows[1].len());
        for &u in &rows[0] {
            for &v in &rows[1] {
                seeds.push(([u, v], surface.point([u, v])));
            }
        }
        Ok(Self {
            surface,
            domain,
            seeds,
            radius,
        })
    }

    /// The least radius of curvature a walk on it assumes.
    pub(super) fn radius(&self) -> f64 {
        self.radius
    }

    /// A reading of a whole carrier for a cut in the face it holds, with the
    /// least radius of curvature taken from the turn of its normal between
    /// neighbouring seeds.
    pub(super) fn whole(
        support: &catallax_shapes::SplineSupport,
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let mut local = Self::of(support, 1.0, dec)?;
        dec.charge_work(local.seeds.len() as u64)?;
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        let mut normals = Vec::with_capacity(local.seeds.len());
        for (uv, point) in &local.seeds {
            for axis in 0..3 {
                low[axis] = low[axis].min(point[axis]);
                high[axis] = high[axis].max(point[axis]);
            }
            let [_, du, dv] = local.surface.jet(*uv);
            normals.push(unit(cross(du, dv)));
        }
        let size = distance(low, high);
        let mut least = size;
        for (pair, turn) in local.seeds.windows(2).zip(normals.windows(2)) {
            if let [Some(a), Some(b)] = turn {
                let bend = distance(*a, *b);
                if bend > 1e-9 && bend < 1.0 {
                    least = least.min(distance(pair[0].1, pair[1].1) / bend);
                }
            }
        }
        local.radius = least.max(size / 200.0);
        Ok(local)
    }

    pub(super) fn domain(&self) -> [[f64; 2]; 2] {
        self.domain
    }

    pub(super) fn point(&self, uv: [f64; 2]) -> V {
        self.surface.point(uv)
    }

    /// The nearest place of the finite carrier to `p`, its point and its
    /// unit natural normal.
    pub(super) fn foot(&self, p: V) -> Option<([f64; 2], V, V)> {
        let mut uv = self
            .seeds
            .iter()
            .min_by(|a, b| distance(a.1, p).total_cmp(&distance(b.1, p)))?
            .0;
        for _ in 0..64 {
            let [q, du, dv] = self.surface.jet(uv);
            let r = sub(p, q);
            let a = [[dot(du, du), dot(du, dv)], [dot(du, dv), dot(dv, dv)]];
            let b = [dot(du, r), dot(dv, r)];
            let det = a[0][0] * a[1][1] - a[0][1] * a[1][0];
            if !det.is_finite() || det.abs() <= 0.0 {
                return None;
            }
            let step = [
                (b[0] * a[1][1] - b[1] * a[0][1]) / det,
                (a[0][0] * b[1] - a[1][0] * b[0]) / det,
            ];
            let next = [0, 1]
                .map(|i| (uv[i] + step[i]).clamp(self.domain[i][0], just_inside(self.domain[i])));
            let moved = (next[0] - uv[0]).abs() + (next[1] - uv[1]).abs();
            uv = next;
            if moved <= 1e-15 * (1.0 + uv[0].abs() + uv[1].abs()) {
                break;
            }
        }
        let [q, du, dv] = self.surface.jet(uv);
        Some((uv, q, unit(cross(du, dv))?))
    }
}

/// The point of an ellipse about the origin nearest `q`, by halving on the
/// one unknown of its normal line (Eberly, "Distance from a point to an
/// ellipse", 2013).
fn ellipse_foot([a, b]: [f64; 2], q: [f64; 2]) -> [f64; 2] {
    let p = q.map(f64::abs);
    let at = |t: f64| [a * a * p[0] / (t + a * a), b * b * p[1] / (t + b * b)];
    let level = |t: f64| {
        let [x, y] = at(t);
        (x / a).powi(2) + (y / b).powi(2) - 1.0
    };
    let foot = if p[1] <= 0.0 && p[0] < (a * a - b * b) / a {
        // Inside, on the long axis: the foot is off that axis.
        let x = a * a * p[0] / (a * a - b * b);
        [x, b * (1.0 - (x / a).powi(2)).max(0.0).sqrt()]
    } else {
        let mut low = -b * b + b * p[1];
        let mut high = -b * b + libm::hypot(a * p[0], b * p[1]);
        for _ in 0..200 {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
                break;
            }
            if level(middle) > 0.0 {
                low = middle;
            } else {
                high = middle;
            }
        }
        at(0.5 * (low + high))
    };
    [foot[0].copysign(q[0]), foot[1].copysign(q[1])]
}

impl Implicit {
    /// The signed distance of an analytic surface. `None` for a surface
    /// that has no closed one: a spline carrier, an elliptic cylinder and
    /// the outer sheet of a spindle torus.
    pub(super) fn read(surface: &Surface, dec: &Decider) -> Result<Option<Self>, Refusal> {
        let direction =
            |vector: &Vector3| -> Result<Option<V>, Refusal> { Ok(unit(vector64(vector, dec)?)) };
        Ok(match surface {
            Surface::Plane(plane) => match direction(&plane.normal)? {
                Some(normal) => Some(Self::Plane {
                    origin: point64(&plane.origin, dec)?,
                    normal,
                }),
                None => None,
            },
            Surface::Cylinder(cylinder) => match direction(&cylinder.axis)? {
                Some(axis) => Some(Self::Cylinder {
                    origin: point64(&cylinder.origin, dec)?,
                    axis,
                    radius: number(&cylinder.radius_sq, dec)?.sqrt(),
                }),
                None => None,
            },
            Surface::Torus(torus) => match direction(&torus.axis)? {
                Some(axis) => Some(Self::Torus {
                    centre: point64(&torus.center, dec)?,
                    axis,
                    major: number(&torus.major, dec)?,
                    minor: number(&torus.minor, dec)?,
                }),
                None => None,
            },
            _ => None,
        })
    }

    /// [`Self::read`], with cones, spheres and spline carriers too.
    pub(super) fn read_any(surface: &Surface, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        Ok(match surface {
            Surface::Cone(cone) => match unit(vector64(&cone.axis, dec)?) {
                Some(axis) => {
                    let slope = number(&cone.slope, dec)?;
                    let cos = 1.0 / libm::hypot(1.0, slope);
                    Some(Self::Cone {
                        apex: point64(&cone.apex, dec)?,
                        axis,
                        sin: slope * cos,
                        cos,
                        least: f64::INFINITY,
                    })
                }
                None => None,
            },
            Surface::Sphere(sphere) => Some(Self::Sphere {
                centre: point64(&sphere.center, dec)?,
                radius: number(&sphere.radius, dec)?,
            }),
            Surface::EllipticCylinder(wall) => {
                let axis = unit(vector64(&wall.axis, dec)?);
                let major = unit(vector64(&wall.major_dir, dec)?);
                match axis.zip(major) {
                    Some((axis, major)) => Some(Self::Elliptic {
                        origin: point64(&wall.origin, dec)?,
                        axis,
                        across: [major, cross(axis, major)],
                        half: [
                            number(&wall.major_sq, dec)?.sqrt(),
                            number(&wall.minor_sq, dec)?.sqrt(),
                        ],
                    }),
                    None => None,
                }
            }
            Surface::BSpline(support) => Some(Self::Patch(std::sync::Arc::new(Local::whole(
                support, dec,
            )?))),
            _ => Self::read(surface, dec)?,
        })
    }

    /// Height along the axis and the vector across it, from `origin`.
    fn about(origin: V, axis: V, p: V) -> (f64, V) {
        let from = sub(p, origin);
        let height = dot(from, axis);
        (height, sub(from, mul(axis, height)))
    }

    pub(super) fn signed(&self, p: V) -> f64 {
        match self {
            Self::Plane { origin, normal } => dot(sub(p, *origin), *normal),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => norm(Self::about(*origin, *axis, p).1) - radius,
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let (height, across) = Self::about(*centre, *axis, p);
                libm::hypot(norm(across) - major, height) - minor
            }
            Self::Cone {
                apex,
                axis,
                sin,
                cos,
                ..
            } => {
                let (height, across) = Self::about(*apex, *axis, p);
                norm(across) * cos - height * sin
            }
            Self::Sphere { centre, radius } => distance(p, *centre) - radius,
            Self::Elliptic {
                origin,
                across,
                half,
                ..
            } => {
                let from = sub(p, *origin);
                let q = [dot(from, across[0]), dot(from, across[1])];
                let foot = ellipse_foot(*half, q);
                let away = libm::hypot(q[0] - foot[0], q[1] - foot[1]);
                let level = (q[0] / half[0]).powi(2) + (q[1] / half[1]).powi(2) - 1.0;
                away.copysign(level)
            }
            Self::Patch(local) => local.foot(p).map_or(f64::NAN, |(_, q, normal)| {
                let along = dot(sub(p, q), normal);
                let away = distance(p, q);
                // A hundredth of a millimetre past the border the distance
                // is still read along the normal.
                if away <= 0.01 {
                    along
                } else {
                    away.copysign(along)
                }
            }),
            Self::Local(local) => local
                .foot(p)
                .map_or(f64::NAN, |(_, q, normal)| dot(sub(p, q), normal)),
        }
    }

    /// The unit gradient of the signed distance. `None` where it has none:
    /// on an axis, at a centre or on a torus's core circle.
    pub(super) fn gradient(&self, p: V) -> Option<V> {
        match self {
            Self::Plane { normal, .. } => Some(*normal),
            Self::Cylinder { origin, axis, .. } => unit(Self::about(*origin, *axis, p).1),
            Self::Torus {
                centre,
                axis,
                major,
                ..
            } => {
                let (height, across) = Self::about(*centre, *axis, p);
                let outward = unit(across)?;
                unit(add(mul(outward, norm(across) - major), mul(*axis, height)))
            }
            Self::Cone {
                apex,
                axis,
                sin,
                cos,
                ..
            } => {
                let outward = unit(Self::about(*apex, *axis, p).1)?;
                Some(sub(mul(outward, *cos), mul(*axis, *sin)))
            }
            Self::Sphere { centre, .. } => unit(sub(p, *centre)),
            Self::Elliptic {
                origin,
                across,
                half,
                ..
            } => {
                let from = sub(p, *origin);
                let foot = ellipse_foot(*half, [dot(from, across[0]), dot(from, across[1])]);
                unit(add(
                    mul(across[0], foot[0] / (half[0] * half[0])),
                    mul(across[1], foot[1] / (half[1] * half[1])),
                ))
            }
            Self::Local(local) | Self::Patch(local) => local.foot(p).map(|(_, _, normal)| normal),
        }
    }

    /// The two directions a cone's surface shares, at its apex, with the
    /// plane square to `normal`: the unit vectors in the plane at the cone's
    /// half angle to its axis. `None` where the plane only touches the apex.
    pub(super) fn branches(&self, normal: V) -> Option<[V; 2]> {
        let Self::Cone { axis, cos, .. } = self else {
            return None;
        };
        let along = sub(*axis, mul(normal, dot(*axis, normal)));
        let share = cos / norm(along);
        let aside = (1.0 - share * share).max(0.0).sqrt();
        let along = unit(along)?;
        (aside > FLATTEST).then(|| {
            [aside, -aside].map(|out| add(mul(along, share), mul(cross(normal, along), out)))
        })
    }

    /// The surface `by` out along its normals, where that is a surface of the
    /// same kind. Any other is returned as it is.
    pub(super) fn offset(&self, by: f64) -> Self {
        let mut made = self.clone();
        match &mut made {
            Self::Plane { origin, normal } => *origin = add(*origin, mul(*normal, by)),
            Self::Cylinder { radius, .. } | Self::Sphere { radius, .. } => *radius += by,
            Self::Torus { minor, .. } => *minor += by,
            Self::Cone {
                apex, axis, sin, ..
            } => *apex = sub(*apex, mul(*axis, by / *sin)),
            Self::Elliptic { .. } | Self::Local(_) | Self::Patch(_) => {}
        }
        made
    }

    /// The smallest radius of curvature of the surface, for the step of a
    /// walk along it. A plane has none.
    pub(super) fn radius(&self) -> Option<f64> {
        match self {
            Self::Plane { .. } => None,
            Self::Cylinder { radius, .. } => Some(*radius),
            Self::Torus { minor, .. } => Some(*minor),
            Self::Cone { least, .. } => Some(*least),
            Self::Sphere { radius, .. } => Some(*radius),
            Self::Elliptic { half, .. } => Some(half[1] * half[1] / half[0]),
            Self::Local(local) | Self::Patch(local) => Some(local.radius),
        }
    }
}

/// A curve over its own parameter.
pub(super) enum Path {
    Line {
        origin: V,
        direction: V,
    },
    Circle(Circle64),
    /// The centre and the two semi-axes, the longer one first.
    Ellipse {
        centre: V,
        x: V,
        y: V,
    },
    Spline {
        curve: Curve64,
        speed: f64,
    },
}

impl Path {
    /// The reading of a line, a circle, an ellipse or a spline. `None` for
    /// any other curve.
    pub(super) fn read(curve: &Curve, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        Ok(match curve {
            Curve::Line(line) => Some(Self::Line {
                origin: point64(&line.origin, dec)?,
                direction: vector64(&line.dir, dec)?,
            }),
            Curve::Circle(circle) => Some(Self::Circle(Circle64::new(circle, dec)?)),
            Curve::Ellipse(ellipse) => {
                let major = unit(vector64(&ellipse.major_dir, dec)?);
                let normal = unit(vector64(&ellipse.normal, dec)?);
                match (major, normal) {
                    (Some(major), Some(normal)) => Some(Self::Ellipse {
                        centre: point64(&ellipse.center, dec)?,
                        x: mul(major, number(&ellipse.major_sq, dec)?.sqrt()),
                        y: mul(cross(normal, major), number(&ellipse.minor_sq, dec)?.sqrt()),
                    }),
                    _ => None,
                }
            }
            Curve::BSpline(spline) => {
                // The derivative of a spline lies in the hull of its
                // control differences over their knot spans (de Boor, "A
                // Practical Guide to Splines", ch. X). With weights that are
                // not all one the same bound holds for the homogeneous
                // curve, and the largest ratio of two weights covers the
                // division.
                dec.charge_work(spline.control_count() as u64)?;
                let degree = spline.degree();
                let knots = spline.knots();
                let mut controls = Vec::with_capacity(spline.control_count());
                for control in spline.controls() {
                    controls.push(point64(control, dec)?);
                }
                let mut weights = Vec::with_capacity(controls.len());
                for weight in spline.weights() {
                    weights.push(number(weight, dec)?);
                }
                let (least, most) = weights.iter().fold((f64::INFINITY, 0.0f64), |(lo, hi), w| {
                    (lo.min(*w), hi.max(*w))
                });
                let spread = if least > 0.0 {
                    most / least
                } else {
                    f64::INFINITY
                };
                let mut speed = 0.0f64;
                for i in 0..controls.len().saturating_sub(1) {
                    let span =
                        knots[i + degree + 1].to_f64_nearest() - knots[i + 1].to_f64_nearest();
                    if span > 0.0 {
                        speed = speed
                            .max(degree as f64 * distance(controls[i + 1], controls[i]) / span);
                    }
                }
                Some(Self::Spline {
                    curve: Curve64::new(spline, dec)?,
                    speed: speed * spread * spread,
                })
            }
            _ => None,
        })
    }

    pub(super) fn point(&self, t: f64) -> V {
        match self {
            Self::Line { origin, direction } => add(*origin, mul(*direction, t)),
            Self::Circle(circle) => circle.point(t),
            Self::Ellipse { centre, x, y } => {
                let (sin, cos) = libm::sincos(t);
                add(*centre, add(mul(*x, cos), mul(*y, sin)))
            }
            Self::Spline { curve, .. } => curve.point(t),
        }
    }

    /// The derivative by the parameter. A spline's is a central difference
    /// over a step its sixth-order error is far under the margins at.
    pub(super) fn tangent(&self, t: f64, [lo, hi]: [f64; 2]) -> V {
        match self {
            Self::Line { direction, .. } => *direction,
            Self::Circle(circle) => {
                let (sin, cos) = libm::sincos(t);
                std::array::from_fn(|i| circle.radius * (circle.y[i] * cos - circle.x[i] * sin))
            }
            Self::Ellipse { x, y, .. } => {
                let (sin, cos) = libm::sincos(t);
                sub(mul(*y, cos), mul(*x, sin))
            }
            Self::Spline { curve, .. } => {
                let h = (hi - lo).abs() * 1e-5;
                let (a, b) = ((t - h).max(lo.min(hi)), (t + h).min(lo.max(hi)));
                mul(sub(curve.point(b), curve.point(a)), 1.0 / (b - a))
            }
        }
    }

    /// An upper bound of the speed along the curve.
    pub(super) fn speed(&self) -> f64 {
        match self {
            Self::Line { direction, .. } => norm(*direction),
            Self::Circle(circle) => circle.radius,
            Self::Ellipse { x, .. } => norm(*x),
            Self::Spline { speed, .. } => *speed,
        }
    }

    /// The least distance from `p` to the piece between two parameters,
    /// and the parameter it is reached at.
    pub(super) fn nearest(&self, p: V, [a, b]: [f64; 2]) -> (f64, f64) {
        let (lo, hi) = (a.min(b), a.max(b));
        match self {
            Self::Line { origin, direction } => {
                let t =
                    (dot(sub(p, *origin), *direction) / dot(*direction, *direction)).clamp(lo, hi);
                (distance(p, self.point(t)), t)
            }
            Self::Circle(circle) => {
                // The nearest point of the whole circle is at the angle of
                // the point's projection; of an arc, there or at an end.
                let phase = circle.phase(p);
                let turn = std::f64::consts::TAU;
                let t = lo + (phase - lo).rem_euclid(turn);
                let mut best = (f64::INFINITY, lo);
                for candidate in [t, lo, hi] {
                    if candidate >= lo && candidate <= hi {
                        let d = distance(p, circle.point(candidate));
                        if d < best.0 {
                            best = (d, candidate);
                        }
                    }
                }
                best
            }
            Self::Ellipse { .. } | Self::Spline { .. } => {
                // Samples, then a golden-section search round the best one.
                // A point much farther off than the samples are apart is
                // given its distance to the nearest sample, less what the
                // curve can stray between two samples: a lower bound, which
                // is what a clearance is compared by.
                const SAMPLES: usize = 64;
                let speed = self.speed();
                let at = |t: f64| distance(p, self.point(t));
                let mut best = (f64::INFINITY, lo);
                for i in 0..=SAMPLES {
                    let t = lo + (hi - lo) * i as f64 / SAMPLES as f64;
                    let d = at(t);
                    if d < best.0 {
                        best = (d, t);
                    }
                }
                let width = (hi - lo) / SAMPLES as f64;
                let stray = 0.5 * speed * width;
                if best.0 > 16.0 * stray {
                    return (best.0 - stray, best.1);
                }
                let (mut left, mut right) = ((best.1 - width).max(lo), (best.1 + width).min(hi));
                let ratio = 0.618_033_988_749_894_9;
                for _ in 0..48 {
                    let (x, y) = (
                        right - ratio * (right - left),
                        left + ratio * (right - left),
                    );
                    if at(x) < at(y) {
                        right = y;
                    } else {
                        left = x;
                    }
                }
                let t = 0.5 * (left + right);
                let d = at(t);
                if d < best.0 { (d, t) } else { best }
            }
        }
    }
}

/// What a curve does at a surface.
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum Meeting {
    Through {
        at: f64,
    },
    /// It stays within the margin over this stretch without going through,
    /// or goes through at too flat an angle to say where.
    Along {
        from: f64,
        to: f64,
    },
}

/// The sine of the flattest angle a curve may go through a surface at and
/// still be said to cross it at one point. A vertex on an edge of tolerance
/// `t` that crosses at angle `a` is known to `t / sin a`, so a flatter crossing
/// than this would need a vertex tolerance a thousand times the edge's.
pub(super) const FLATTEST: f64 = 1e-3;

/// Where `path` between `a` and `b` meets the surface whose signed distance is
/// `signed`, in order along the path.
///
/// The signed distance changes by at most the path's speed per unit of
/// parameter. A piece whose middle is farther from the surface than half the
/// piece's length plus `margin` is clear of it, on the side of its middle.
/// Every other piece is halved until it is shorter than a quarter of the
/// margin. What is left unresolved between two clear pieces is a crossing
/// when the pieces are on opposite sides, and a stretch along the surface
/// when they are on the same side or the path ends there.
pub(super) fn meetings(
    path: &Path,
    [a, b]: [f64; 2],
    surface: &Implicit,
    margin: f64,
    flatness: f64,
    dec: &mut Decider,
) -> Result<Vec<Meeting>, Refusal> {
    let (lo, hi) = (a.min(b), a.max(b));
    let speed = path.speed();
    dec.charge_work(1)?;
    if hi.partial_cmp(&lo) != Some(std::cmp::Ordering::Greater)
        || !speed.is_finite()
        || speed <= 0.0
    {
        return Ok(vec![Meeting::Along { from: lo, to: hi }]);
    }
    let signed = |p| surface.signed(p);
    let harmonic = match (path, surface) {
        (Path::Circle(circle), Implicit::Plane { normal, .. }) => {
            let [x, y] = [dot(circle.x, *normal), dot(circle.y, *normal)];
            Some((
                signed(circle.center),
                circle.radius * libm::hypot(x, y),
                libm::atan2(y, x),
            ))
        }
        _ => None,
    };
    if let (Path::Line { direction, .. }, Implicit::Plane { normal, .. }) = (path, surface) {
        let start = signed(path.point(lo));
        let end = signed(path.point(hi));
        if start.min(end) > margin || start.max(end) < -margin {
            return Ok(Vec::new());
        }
        let slope = dot(*direction, *normal);
        if start.min(end) < -margin && start.max(end) > margin && slope.abs() >= flatness * speed {
            return Ok(vec![Meeting::Through {
                at: lo - start / slope,
            }]);
        }
        let [from, to] = if slope == 0.0 {
            [lo, hi]
        } else {
            let a = lo + (-margin - start) / slope;
            let b = lo + (margin - start) / slope;
            [a.min(b).clamp(lo, hi), a.max(b).clamp(lo, hi)]
        };
        return Ok(vec![Meeting::Along { from, to }]);
    }

    let radial_line = match (path, surface) {
        (
            Path::Line { origin, direction },
            Implicit::Cylinder {
                origin: axis_origin,
                axis,
                radius,
            },
        ) => Some((
            cross(sub(*origin, *axis_origin), *axis),
            cross(*direction, *axis),
            *radius,
        )),
        _ => None,
    };
    let distance_speed = radial_line.map_or(speed, |(_, motion, _)| norm(motion));
    let signed_at = |t| {
        radial_line.map_or_else(
            || signed(path.point(t)),
            |(origin, motion, radius)| norm(add(origin, mul(motion, t))) - radius,
        )
    };

    let evaluations = std::cell::Cell::new(0u64);
    let mut charge = || -> Result<(), Refusal> {
        evaluations.set(evaluations.get() + 1);
        if evaluations.get().is_multiple_of(8) {
            dec.charge_work(1)?;
        }
        Ok(())
    };
    let mut leaves: Vec<(f64, f64, Option<bool>)> = Vec::new();
    let mut pending = vec![(lo, hi)];
    while let Some((from, to)) = pending.pop() {
        charge()?;
        let middle = 0.5 * (from + to);
        let value = signed_at(middle);
        let reach = 0.5 * (to - from) * distance_speed;
        let [low, high] = if let Some((centre, amplitude, phase)) = harmonic {
            let a = centre + amplitude * libm::cos(from - phase);
            let b = centre + amplitude * libm::cos(to - phase);
            let hits = |angle: f64| {
                let turn = std::f64::consts::TAU;
                ((from - angle) / turn).ceil() <= ((to - angle) / turn).floor()
            };
            [
                if hits(phase + std::f64::consts::PI) {
                    centre - amplitude
                } else {
                    a.min(b)
                },
                if hits(phase) {
                    centre + amplitude
                } else {
                    a.max(b)
                },
            ]
        } else {
            [value - reach, value + reach]
        };
        let side = if low > margin || high < -margin {
            Some(low > margin)
        } else if (low >= -margin && high <= margin)
            || reach < 0.25 * margin
            || middle <= from
            || middle >= to
            // A search this long is a curve that lies in the surface. Read
            // it at a few places instead of halving it down to the margin.
            || (evaluations.get() > 20_000
                && (0..=8).all(|i| {
                    signed_at(from + (to - from) * f64::from(i) / 8.0).abs() <= margin
                }))
        {
            None
        } else {
            pending.push((middle, to));
            pending.push((from, middle));
            continue;
        };
        if let Some(last) = leaves.last_mut().filter(|last| last.2 == side) {
            last.1 = to;
        } else {
            leaves.push((from, to, side));
        }
    }
    let mut found = Vec::new();
    for (index, &(from, to, side)) in leaves.iter().enumerate() {
        if side.is_some() {
            continue;
        }
        let before = index.checked_sub(1).and_then(|i| leaves[i].2);
        let after = leaves.get(index + 1).and_then(|leaf| leaf.2);
        let (Some(before), Some(after)) = (before, after) else {
            found.push(Meeting::Along { from, to });
            continue;
        };
        if before == after {
            found.push(Meeting::Along { from, to });
            continue;
        }
        // One sign on each side: bisect to the crossing.
        let (mut low, mut high) = (from, to);
        for _ in 0..200 {
            let middle = 0.5 * (low + high);
            if middle <= low || middle >= high {
                break;
            }
            charge()?;
            if (signed_at(middle) > 0.0) == before {
                low = middle;
            } else {
                high = middle;
            }
        }
        let at = 0.5 * (low + high);
        // The rate the distance changes at against the speed is the sine of
        // the crossing angle.
        let h = (to - from).max((hi - lo) * 1e-9);
        let (left, right) = ((at - h).max(lo), (at + h).min(hi));
        charge()?;
        charge()?;
        let rate = (signed_at(right) - signed_at(left)) / (right - left);
        if rate.abs() < flatness * norm(path.tangent(at, [lo, hi])) {
            found.push(Meeting::Along { from, to });
        } else {
            found.push(Meeting::Through { at });
        }
    }
    Ok(found)
}

/// The signed number of times a closed boundary in a plane of coordinates
/// winds round `q`. Each piece of the boundary is given by its two ends and
/// a way to read a point of it between them; a piece is halved while `q` is
/// nearer its chord than four times what the piece bulges from it, so the
/// chords that are counted leave `q` on the side the boundary does.
pub(super) struct Winding {
    q: [f64; 2],
    turns: i64,
    evaluations: u64,
}

impl Winding {
    pub(super) fn round(q: [f64; 2]) -> Self {
        Self {
            q,
            turns: 0,
            evaluations: 0,
        }
    }

    pub(super) fn turns(&self) -> i64 {
        self.turns
    }

    /// A straight piece from `a` to `b`: the crossing-number rule with
    /// signs (Sunday, "Inclusion of a point in a polygon", 2001).
    pub(super) fn chord(&mut self, a: [f64; 2], b: [f64; 2]) {
        let side = (b[0] - a[0]) * (self.q[1] - a[1]) - (self.q[0] - a[0]) * (b[1] - a[1]);
        if a[1] <= self.q[1] {
            if b[1] > self.q[1] && side > 0.0 {
                self.turns += 1;
            }
        } else if b[1] <= self.q[1] && side < 0.0 {
            self.turns -= 1;
        }
    }

    /// A curved piece over the parameters `from` to `to`.
    pub(super) fn piece(
        &mut self,
        at: &dyn Fn(f64) -> [f64; 2],
        from: f64,
        to: f64,
        dec: &mut Decider,
    ) -> Result<(), Refusal> {
        self.evaluations += 2;
        if self.evaluations % 8 < 2 {
            dec.charge_traversal(1)?;
        }
        let mut pending = vec![(from, at(from), to, at(to), 0u32)];
        while let Some((s, a, t, b, depth)) = pending.pop() {
            let middle = 0.5 * (s + t);
            self.evaluations += 1;
            if self.evaluations.is_multiple_of(8) {
                dec.charge_traversal(1)?;
            }
            let m = at(middle);
            let chord = [b[0] - a[0], b[1] - a[1]];
            let length = libm::hypot(chord[0], chord[1]);
            // How far the middle of the piece is from the middle of its
            // chord bounds the bulge of a piece that turns one way.
            let bulge = libm::hypot(m[0] - 0.5 * (a[0] + b[0]), m[1] - 0.5 * (a[1] + b[1]));
            let along = if length > 0.0 {
                (((self.q[0] - a[0]) * chord[0] + (self.q[1] - a[1]) * chord[1])
                    / (length * length))
                    .clamp(0.0, 1.0)
            } else {
                0.0
            };
            let away = libm::hypot(
                self.q[0] - a[0] - along * chord[0],
                self.q[1] - a[1] - along * chord[1],
            );
            // The first halvings are made whatever the bulge, so a piece
            // that turns both ways is not read as flat from its middle.
            if depth < 3 || (away < 4.0 * bulge && depth < 48) {
                pending.push((middle, m, t, b, depth + 1));
                pending.push((s, a, middle, m, depth + 1));
            } else {
                self.chord(a, m);
                self.chord(m, b);
            }
        }
        Ok(())
    }
}
