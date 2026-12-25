//! Two solids left a hair apart are a refusal, not an answer.
//!
//! Faces meant to lie on one surface can miss it by less than anybody can
//! state, model or export: two constructions of one plane that differ in the
//! last digit, or a sketch rounded once more than its neighbour. The exact
//! Boolean decides such a pair as it is, and leaves two bodies where one was
//! meant, or a loose skin. Nothing in that answer shows it: its volume agrees to
//! the last digit.
//!
//! So a result in several pieces is looked at once more. Where a face of one
//! operand runs along a face of the other within the 1 nm modelling tolerance
//! without lying on it, the second operand is moved across by twice the
//! tolerance, either way, and the Boolean is run again. Fewer pieces prove that
//! only the hair kept them apart, and the Boolean refuses. Solids that stand
//! clear, touch along an edge or a line, or lie on one surface side by side
//! keep their answer.
//!
//! Finding the pairs is numerical and cannot change an answer by itself: a pair
//! it wrongly suspects costs a second Boolean. It reads planes, cylinders,
//! cones, spheres and tori.

use catallax_intersect::arc_point;
use catallax_numbers::{Decider, ModellingTolerance, Outcome, Rational, Real, Refusal};
use catallax_shapes::{Curve, Isometry, Point3, RVector3, Surface, Vector3};
use catallax_topology::{BodyId, FaceId, Loop, Model, Sense, transformed_body};

use crate::BoolOp;

/// The refusal of a result whose pieces only a gap below the modelling
/// tolerance keeps apart.
pub const NEAR_MISS: &str = "boolean.near-miss";

/// Largest sine between the normals of faces that run along each other: 1 nm
/// over 1 mm.
const LEAN: f64 = 1e-6;
/// The tolerance and half the second look's move, in millimetres.
const REACH: f64 = 1e-6;
/// Directions the second operand is moved in, each both ways.
const DIRECTIONS: usize = 3;
/// The sine of 45 degrees, for eight points of a circle.
const DIAGONAL: f64 = std::f64::consts::FRAC_1_SQRT_2;

type P = [f64; 3];

fn sub(a: P, b: P) -> P {
    std::array::from_fn(|i| a[i] - b[i])
}
fn along(a: P, b: P, t: f64) -> P {
    std::array::from_fn(|i| a[i] + b[i] * t)
}
fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn length(a: P) -> f64 {
    dot(a, a).sqrt()
}
fn unit(a: P) -> Option<P> {
    let n = length(a);
    (n.is_finite() && n > 0.0).then(|| a.map(|x| x / n))
}

/// A binary64 image of an exact number.
fn number(value: &Real, dec: &Decider) -> Result<f64, Refusal> {
    let interval = value.approx();
    if interval.is_finite() && interval.width() < 1e-10 {
        return Ok(interval.mid());
    }
    Ok(dec.enclose_at(value, 64)?.mid().to_f64_nearest())
}
fn point(p: &Point3, dec: &Decider) -> Result<P, Refusal> {
    Ok([number(&p.x, dec)?, number(&p.y, dec)?, number(&p.z, dec)?])
}
fn vector(v: &Vector3, dec: &Decider) -> Result<P, Refusal> {
    Ok([number(&v.x, dec)?, number(&v.y, dec)?, number(&v.z, dec)?])
}

/// A support in binary64.
enum Shape {
    Plane {
        origin: P,
        normal: P,
    },
    Cylinder {
        origin: P,
        axis: P,
        radius: f64,
    },
    Cone {
        apex: P,
        axis: P,
        slope: f64,
    },
    Sphere {
        centre: P,
        radius: f64,
    },
    Torus {
        centre: P,
        axis: P,
        major: f64,
        minor: f64,
    },
}

impl Shape {
    fn of(surface: &Surface, dec: &Decider) -> Result<Option<Self>, Refusal> {
        let direction = |v: &Vector3| Ok::<_, Refusal>(unit(vector(v, dec)?));
        Ok(match surface {
            Surface::Plane(s) => {
                let origin = point(&s.origin, dec)?;
                direction(&s.normal)?.map(|normal| Self::Plane { origin, normal })
            }
            Surface::Cylinder(s) => {
                let (origin, radius) = (point(&s.origin, dec)?, number(&s.radius_sq, dec)?.sqrt());
                direction(&s.axis)?.map(|axis| Self::Cylinder {
                    origin,
                    axis,
                    radius,
                })
            }
            Surface::Cone(s) => {
                let (apex, slope) = (point(&s.apex, dec)?, number(&s.slope, dec)?);
                direction(&s.axis)?.map(|axis| Self::Cone { apex, axis, slope })
            }
            Surface::Sphere(s) => Some(Self::Sphere {
                centre: point(&s.center, dec)?,
                radius: number(&s.radius, dec)?,
            }),
            Surface::Torus(s) => {
                let centre = point(&s.center, dec)?;
                let (major, minor) = (number(&s.major, dec)?, number(&s.minor, dec)?);
                direction(&s.axis)?.map(|axis| Self::Torus {
                    centre,
                    axis,
                    major,
                    minor,
                })
            }
            _ => None,
        })
    }

    /// The signed distance of `p` along the support's outward normal, and that
    /// normal, near the support.
    fn look(&self, p: P) -> Option<(f64, P)> {
        match self {
            Self::Plane { origin, normal } => Some((dot(sub(p, *origin), *normal), *normal)),
            Self::Cylinder {
                origin,
                axis,
                radius,
            } => {
                let from = sub(p, *origin);
                let radial = along(from, *axis, -dot(from, *axis));
                Some((length(radial) - radius, unit(radial)?))
            }
            Self::Cone { apex, axis, slope } => {
                let from = sub(p, *apex);
                let height = dot(from, *axis);
                let radial = along(from, *axis, -height);
                let scale = 1.0 / (1.0 + slope * slope).sqrt();
                let normal = along(unit(radial)?, *axis, -slope).map(|x| x * scale);
                Some(((length(radial) - slope * height) * scale, normal))
            }
            Self::Sphere { centre, radius } => {
                let from = sub(p, *centre);
                Some((length(from) - radius, unit(from)?))
            }
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let from = sub(p, *centre);
                let radial = unit(along(from, *axis, -dot(from, *axis)))?;
                let tube = sub(from, radial.map(|x| x * major));
                Some((length(tube) - minor, unit(tube)?))
            }
        }
    }

    /// Points of a support that has no edges to take them from.
    fn whole(&self) -> Vec<P> {
        let axes = |centre: P, reach: f64| {
            (0..3).flat_map(move |i| {
                [-reach, reach].map(|by| {
                    let mut p = centre;
                    p[i] += by;
                    p
                })
            })
        };
        match self {
            Self::Sphere { centre, radius } => axes(*centre, *radius).collect(),
            Self::Torus {
                centre,
                axis,
                major,
                minor,
            } => {
                let Some((x, y)) = across(*axis) else {
                    return Vec::new();
                };
                around(
                    *centre,
                    x.map(|v| v * (major + minor)),
                    y.map(|v| v * (major + minor)),
                )
                .into_iter()
                .chain(around(
                    along(*centre, *axis, *minor),
                    x.map(|v| v * major),
                    y.map(|v| v * major),
                ))
                .collect()
            }
            _ => Vec::new(),
        }
    }
}

/// Two unit directions square to `axis` and to each other.
fn across(axis: P) -> Option<(P, P)> {
    let i = (0..3).min_by(|a, b| axis[*a].abs().total_cmp(&axis[*b].abs()))?;
    let mut other = [0.0; 3];
    other[i] = 1.0;
    let x = unit(cross(axis, other))?;
    Some((x, cross(axis, x)))
}

/// Eight points of the ellipse with these half axes.
fn around(centre: P, x: P, y: P) -> [P; 8] {
    [
        (1.0, 0.0),
        (DIAGONAL, DIAGONAL),
        (0.0, 1.0),
        (-DIAGONAL, DIAGONAL),
        (-1.0, 0.0),
        (-DIAGONAL, -DIAGONAL),
        (0.0, -1.0),
        (DIAGONAL, -DIAGONAL),
    ]
    .map(|(c, s)| along(along(centre, x, c), y, s))
}

/// A face's support and points spread over its edges.
struct Look {
    face: FaceId,
    outward: bool,
    shape: Shape,
    points: Vec<P>,
}

fn look(model: &Model, face: FaceId, dec: &mut Decider) -> Result<Option<Look>, Refusal> {
    let f = model.face(face);
    let geom = model.geom();
    let Some(shape) = Shape::of(geom.surface(f.surface), dec)? else {
        return Ok(None);
    };
    let mut points = Vec::new();
    for lp in &f.loops {
        let coedges = match model.loop_(*lp) {
            Loop::Vertex(v) => {
                points.push(point(&geom.position(model.vertex(*v).point), dec)?);
                continue;
            }
            Loop::Coedges(coedges) => coedges,
        };
        for coedge in coedges {
            let edge = model.edge(model.coedge(*coedge).edge);
            let ends = [edge.start, edge.end].map(|v| v.map(|v| model.vertex(v).point));
            for end in ends.into_iter().flatten() {
                points.push(point(&geom.position(end), dec)?);
            }
            // The whole circle lies on the support, trimmed or not.
            match geom.curve(edge.curve) {
                Curve::Line(_) => {}
                Curve::Circle(c) => {
                    let radius = number(&c.radius_sq, dec)?.sqrt();
                    if let Some((x, y)) = unit(vector(&c.normal, dec)?).and_then(across) {
                        points.extend(around(
                            point(&c.center, dec)?,
                            x.map(|v| v * radius),
                            y.map(|v| v * radius),
                        ));
                    }
                }
                Curve::Ellipse(c) => {
                    let (major, minor) = (
                        number(&c.major_sq, dec)?.sqrt(),
                        number(&c.minor_sq, dec)?.sqrt(),
                    );
                    if let (Some(x), Some(normal)) = (
                        unit(vector(&c.major_dir, dec)?),
                        unit(vector(&c.normal, dec)?),
                    ) {
                        points.extend(around(
                            point(&c.center, dec)?,
                            x.map(|v| v * major),
                            cross(normal, x).map(|v| v * minor),
                        ));
                    }
                }
                _ => {
                    let [from, to] = if edge.sense == Sense::Same {
                        ends
                    } else {
                        [ends[1], ends[0]]
                    };
                    if let Ok(middle) = arc_point(geom, edge.curve, from, to, dec) {
                        points.push(point(&middle.value, dec)?);
                    }
                }
            }
        }
    }
    if points.is_empty() {
        points = shape.whole();
    }
    Ok(Some(Look {
        face,
        outward: f.sense == Sense::Same,
        shape,
        points,
    }))
}

fn boxes_meet(a: &[P], b: &[P]) -> bool {
    let range = |points: &[P], i: usize| {
        points.iter().fold((f64::MAX, f64::MIN), |(lo, hi), p| {
            (lo.min(p[i]), hi.max(p[i]))
        })
    };
    // A curved face can bulge past its edges, so allow half its spread again.
    (0..3).all(|i| {
        let ((a0, a1), (b0, b1)) = (range(a, i), range(b, i));
        let slack = REACH + 0.5 * ((a1 - a0).max(b1 - b0));
        a0 - slack <= b1 && b0 - slack <= a1
    })
}

/// Whether points lie apart in two directions, so that they cover an area and
/// not only a line.
fn spread(points: &[P]) -> bool {
    let Some(first) = points.first() else {
        return false;
    };
    let far = points
        .iter()
        .map(|p| sub(*p, *first))
        .max_by(|a, b| length(*a).total_cmp(&length(*b)));
    let Some(direction) = far.and_then(unit) else {
        return false;
    };
    points
        .iter()
        .any(|p| length(cross(sub(*p, *first), direction)) > 10.0 * REACH)
}

/// The normal of `b` where the faces run along each other within the tolerance,
/// facing the way this operation can hide.
fn runs_along(a: &Look, b: &Look, op: BoolOp) -> Option<P> {
    let mut near = Vec::new();
    let mut found = None;
    for (points, from, to) in [(&a.points, a, b), (&b.points, b, a)] {
        for &p in points {
            let (Some((_, n)), Some((distance, m))) = (from.shape.look(p), to.shape.look(p)) else {
                continue;
            };
            let facing = dot(n, m)
                * if from.outward == to.outward {
                    1.0
                } else {
                    -1.0
                };
            // A cut leaves a skin beside a face it faces with; a union and a
            // common part hide a gap or a film between faces turned together.
            let hides = if op == BoolOp::Subtract {
                facing > 0.0
            } else {
                facing < 0.0
            };
            if distance.abs() <= REACH && hides && length(cross(n, m)) <= LEAN {
                near.push(p);
                found.get_or_insert(m);
            }
        }
    }
    spread(&near).then_some(found?)
}

/// Refuses a result whose pieces only a gap below the tolerance keeps apart.
/// `again` runs the same Boolean on a model with `b` replaced.
pub(crate) fn check(
    model: &Model,
    [a, b]: [BodyId; 2],
    op: BoolOp,
    pieces: usize,
    dec: &mut Decider,
    mut again: impl FnMut(&mut Model, BodyId, &mut Decider) -> Result<usize, Refusal>,
) -> Result<(), Refusal> {
    debug_assert_eq!(
        Some(REACH),
        Some(ModellingTolerance::default().millimetres().to_f64_nearest())
    );
    if pieces < 2 || a == b {
        return Ok(());
    }
    let mut looks = [Vec::new(), Vec::new()];
    for (body, looks) in [a, b].into_iter().zip(&mut looks) {
        for face in model.faces_of_body(body) {
            looks.extend(look(model, face, dec)?);
        }
    }
    let [first, second] = &looks;
    dec.charge_traversal((first.len() * second.len()) as u64)?;
    let mut directions: Vec<P> = Vec::new();
    for x in first {
        for y in second {
            let (s, t) = (model.face(x.face).surface, model.face(y.face).surface);
            if s == t || directions.len() == DIRECTIONS || !boxes_meet(&x.points, &y.points) {
                continue;
            }
            let Some(normal) = runs_along(x, y, op) else {
                continue;
            };
            if directions.iter().any(|d| length(cross(*d, normal)) <= LEAN) {
                continue;
            }
            // Faces proved to share one surface were decided as they lie.
            if !matches!(
                model.geom().same_surface(s, t, dec),
                Outcome::ProvenCoincident(_)
            ) {
                directions.push(normal);
            }
        }
    }
    for direction in directions {
        for by in [-2.0 * REACH, 2.0 * REACH] {
            let [Some(x), Some(y), Some(z)] = direction.map(|v| Rational::from_f64_exact(v * by))
            else {
                continue;
            };
            let mut moved = model.clone();
            let shift = Isometry::translation(RVector3::new(x, y, z));
            let tool = transformed_body(&mut moved, b, &shift, Clone::clone);
            let joined = match again(&mut moved, tool, dec) {
                Ok(count) => count < pieces,
                Err(refusal) => {
                    dec.check_deadline()?;
                    return Err(Refusal::new(
                        NEAR_MISS,
                        format!(
                            "two faces run along each other within 1 nm without meeting, and the result could not be compared with the solids moved together: {refusal}"
                        ),
                    ));
                }
            };
            if joined {
                return Err(Refusal::new(
                    NEAR_MISS,
                    "faces that run along each other less than 1 nm apart leave separate pieces; make them meet, or move them clearly apart",
                ));
            }
        }
    }
    Ok(())
}
