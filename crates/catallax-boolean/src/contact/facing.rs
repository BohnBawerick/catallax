//! How far the outward normals of two surfaces agree where the surfaces meet.
//!
//! Two planes or surfaces of revolution round one axis are lines and circles in
//! a half plane through it. So are planes and cylinders along one direction in a
//! plane across it. The normals of two lines, a line and a circle or two circles
//! make one angle wherever they meet, by the law of cosines. This is worked out
//! in binary64: the answers are compared with bounds far wider than its rounding.

use super::corner::{V, cross, dot, plus, unit};
use catallax_shapes::{Point3, Surface, Vector3};

/// Normals that agree by no more than this are opposed or at right angles.
pub(super) const LEVEL: f64 = 1e-6;

/// Directions this near each other are one, up to rounding.
pub(super) const TURNED: f64 = 1e-9;

fn vector(v: &Vector3) -> V {
    [v.x.to_f64(), v.y.to_f64(), v.z.to_f64()]
}

/// One surface cut by a plane that shows its true shape.
enum Trace {
    /// A point and the normal.
    Line([f64; 2], [f64; 2]),
    /// The centre and the radius, normal outwards.
    Circle([f64; 2], f64),
}

/// A surface with its place taken from a point of the first one, so that parts
/// drawn far out lose nothing.
enum Form {
    Plane {
        at: V,
        normal: V,
    },
    Cylinder {
        at: V,
        axis: V,
        radius: f64,
    },
    Cone {
        at: V,
        axis: V,
        slope: f64,
    },
    Sphere {
        at: V,
        radius: f64,
    },
    Ring {
        at: V,
        axis: V,
        major: f64,
        minor: f64,
    },
}

fn origin(surface: &Surface) -> Option<&Point3> {
    Some(match surface {
        Surface::Plane(s) => &s.origin,
        Surface::Cylinder(s) => &s.origin,
        Surface::Cone(s) => &s.apex,
        Surface::Sphere(s) => &s.center,
        Surface::Torus(s) => &s.center,
        Surface::TorusSheet(s) => &s.center,
        _ => return None,
    })
}

impl Form {
    fn new(surface: &Surface, from: &Point3) -> Option<Self> {
        let at = vector(&origin(surface)?.minus(from));
        let along = |v: &Vector3| unit(vector(v));
        Some(match surface {
            Surface::Plane(s) => Self::Plane {
                at,
                normal: along(&s.normal)?,
            },
            Surface::Cylinder(s) => Self::Cylinder {
                at,
                axis: along(&s.axis)?,
                radius: s.radius_sq.to_f64().sqrt(),
            },
            Surface::Cone(s) => Self::Cone {
                at,
                axis: along(&s.axis)?,
                slope: s.slope.to_f64(),
            },
            Surface::Sphere(s) => Self::Sphere {
                at,
                radius: s.radius.to_f64(),
            },
            Surface::Torus(s) => Self::Ring {
                at,
                axis: along(&s.axis)?,
                major: s.major.to_f64(),
                minor: s.minor.to_f64(),
            },
            Surface::TorusSheet(s) => Self::Ring {
                at,
                axis: along(&s.axis)?,
                major: s.major.to_f64(),
                minor: s.minor.to_f64(),
            },
            _ => return None,
        })
    }

    fn at(&self) -> V {
        match self {
            Self::Plane { at, .. }
            | Self::Cylinder { at, .. }
            | Self::Cone { at, .. }
            | Self::Sphere { at, .. }
            | Self::Ring { at, .. } => *at,
        }
    }

    fn axis(&self) -> Option<V> {
        match self {
            Self::Plane { .. } | Self::Sphere { .. } => None,
            Self::Cylinder { axis, .. } | Self::Cone { axis, .. } | Self::Ring { axis, .. } => {
                Some(*axis)
            }
        }
    }

    /// The trace in a half plane through an axis, as distance from it and height,
    /// for a surface of revolution round that axis.
    fn round(&self, center: V, axis: V, near: f64, one: f64) -> Option<Trace> {
        let away = plus(self.at(), center, -1.0);
        let height = dot(away, axis);
        let off = cross(away, axis);
        let centred = dot(off, off).sqrt() <= near;
        let along = |a: V| {
            let turned = cross(a, axis);
            dot(turned, turned).sqrt() <= one
        };
        Some(match self {
            Self::Plane { normal, .. } if along(*normal) => {
                Trace::Line([0.0, height], [0.0, dot(*normal, axis).signum()])
            }
            Self::Cylinder {
                axis: a, radius, ..
            } if along(*a) && centred => Trace::Line([*radius, 0.0], [1.0, 0.0]),
            Self::Cone { axis: a, slope, .. } if along(*a) && centred => {
                let long = slope.hypot(1.0);
                let back = -slope * dot(*a, axis).signum() / long;
                Trace::Line([0.0, height], [1.0 / long, back])
            }
            Self::Sphere { radius, .. } if centred => Trace::Circle([0.0, height], *radius),
            Self::Ring {
                axis: a,
                major,
                minor,
                ..
            } if along(*a) && centred => Trace::Circle([*major, height], *minor),
            _ => return None,
        })
    }

    /// The trace in the plane across a direction, for a surface that runs along it.
    fn along(&self, axis: V, across: [V; 2], one: f64) -> Option<Trace> {
        let flat = |v: V| across.map(|e| dot(v, e));
        Some(match self {
            Self::Plane { at, normal } if dot(*normal, axis).abs() <= one => {
                Trace::Line(flat(*at), flat(*normal))
            }
            Self::Cylinder {
                at,
                axis: a,
                radius,
            } => {
                let turned = cross(*a, axis);
                if dot(turned, turned).sqrt() > one {
                    return None;
                }
                Trace::Circle(flat(*at), *radius)
            }
            _ => return None,
        })
    }
}

/// The cosine between the normals of two traces where they meet, and how far it
/// may be off where they only come within `near` of each other.
fn cosine(a: &Trace, b: &Trace, near: f64, turned: f64) -> [f64; 2] {
    match (a, b) {
        (Trace::Line(_, m), Trace::Line(_, n)) => [m[0] * n[0] + m[1] * n[1], turned],
        (Trace::Line(p, n), Trace::Circle(c, r)) | (Trace::Circle(c, r), Trace::Line(p, n)) => {
            let height = (c[0] - p[0]) * n[0] + (c[1] - p[1]) * n[1];
            [-height / r, 2.0 * near / r]
        }
        (Trace::Circle(c, r), Trace::Circle(d, s)) => {
            let square = (c[0] - d[0]).powi(2) + (c[1] - d[1]).powi(2);
            let both = 2.0 * r * s;
            let off = 4.0 * near * (r + s + square.sqrt()) / both;
            [(r * r + s * s - square) / both, off]
        }
    }
}

/// The range of the cosine for the pairs that have no common shape.
fn range(a: &Form, b: &Form, near: f64) -> Option<[f64; 2]> {
    match (a, b) {
        (Form::Plane { normal, .. }, Form::Cylinder { axis, .. })
        | (Form::Cylinder { axis, .. }, Form::Plane { normal, .. }) => {
            let turned = cross(*normal, *axis);
            let most = dot(turned, turned).sqrt();
            Some([-most, most])
        }
        (Form::Plane { normal, .. }, Form::Cone { axis, slope, .. })
        | (Form::Cone { axis, slope, .. }, Form::Plane { normal, .. }) => {
            let long = slope.hypot(1.0);
            let turned = cross(*normal, *axis);
            let middle = -slope * dot(*normal, *axis) / long;
            let most = dot(turned, turned).sqrt() / long;
            Some([middle - most, middle + most])
        }
        (
            Form::Cylinder { at, axis, radius },
            Form::Sphere {
                at: c,
                radius: ball,
            },
        )
        | (
            Form::Sphere {
                at: c,
                radius: ball,
            },
            Form::Cylinder { at, axis, radius },
        ) => {
            let away = cross(plus(*c, *at, -1.0), *axis);
            let square = dot(away, away);
            let off = 4.0 * near * (radius + ball + square.sqrt()) / (radius * ball);
            let least = (radius - square.sqrt()) / ball;
            let most = (radius * radius - square + ball * ball) / (2.0 * radius * ball);
            Some([least - off, most + off])
        }
        // Two bars across each other touch outside where their axes are both
        // radii apart, and nowhere else.
        (
            Form::Cylinder { at, axis, radius },
            Form::Cylinder {
                at: c,
                axis: b,
                radius: s,
            },
        ) => {
            let common = unit(cross(*axis, *b))?;
            let apart = dot(plus(*c, *at, -1.0), common).abs();
            // The heights over the first axis at which they may still meet.
            let first = (apart - s - near) / radius;
            let second = (apart - radius - near) / s;
            (first > 0.9 && second > 0.9).then_some([-1.0, -0.5])
        }
        _ => None,
    }
}

/// The most the outward normals of two surfaces agree, as a cosine, wherever
/// the surfaces come within `loose` of each other. `out` tells which of them
/// face outwards, and directions no farther than `turned` apart are one. Nothing
/// for pairs this does not know.
pub(super) fn most(
    surfaces: [&Surface; 2],
    out: [bool; 2],
    loose: f64,
    turned: f64,
) -> Option<f64> {
    let from = origin(surfaces[0])?;
    let (a, b) = (Form::new(surfaces[0], from)?, Form::new(surfaces[1], from)?);
    let apart = plus(b.at(), a.at(), -1.0);
    let near = turned.mul_add(dot(apart, apart).sqrt(), loose);
    let signed = |[low, high]: [f64; 2]| if out[0] == out[1] { high } else { -low };

    // Round one axis.
    let normal = |form: &Form| match form {
        Form::Plane { normal, .. } => Some(*normal),
        _ => None,
    };
    let axes = [
        (a.at(), a.axis()),
        (b.at(), b.axis()),
        (b.at(), normal(&a)),
        (a.at(), normal(&b)),
        (a.at(), unit(apart).or(Some([0.0, 0.0, 1.0]))),
    ];
    for (center, axis) in axes {
        if let Some(axis) = axis
            && let Some(x) = a.round(center, axis, near, turned)
            && let Some(y) = b.round(center, axis, near, turned)
        {
            let [cosine, off] = cosine(&x, &y, near, turned);
            return Some(signed([cosine - off, cosine + off]));
        }
    }
    // Along one direction.
    if let Some(axis) = [&a, &b].into_iter().find_map(|form| match form {
        Form::Cylinder { axis, .. } => Some(*axis),
        _ => None,
    }) {
        let start = if axis[0].abs() < 0.6 {
            [1.0, 0.0, 0.0]
        } else {
            [0.0, 1.0, 0.0]
        };
        let one = unit(cross(axis, start))?;
        let across = [one, cross(axis, one)];
        if let (Some(x), Some(y)) = (a.along(axis, across, turned), b.along(axis, across, turned)) {
            let [cosine, off] = cosine(&x, &y, near, turned);
            return Some(signed([cosine - off, cosine + off]));
        }
    }
    if let (Some(m), Some(n)) = (normal(&a), normal(&b)) {
        let cosine = dot(m, n);
        return Some(signed([cosine - turned, cosine + turned]));
    }
    range(&a, &b, near).map(signed)
}
