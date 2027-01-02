//! Planes, round surfaces and elliptic cylinders by their charts.

use super::{Conic, Jet, UNIT_ROUNDOFF, Uv, vector::*};
use std::f64::consts::{PI, TAU};

/// A unit vector square to a unit vector.
pub fn square_to(z: V) -> V {
    let least = (0..3)
        .min_by(|&a, &b| z[a].abs().total_cmp(&z[b].abs()))
        .expect("three axes");
    let mut e = [0.0; 3];
    e[least] = 1.0;
    unit_above_tiny(cross(z, e)).expect("a unit vector and an axis away from it")
}

/// A right-handed frame of unit vectors.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Frame {
    /// The origin.
    pub o: V,
    /// Where the first angle starts.
    pub x: V,
    /// A quarter turn on.
    pub y: V,
    /// The axis.
    pub z: V,
}

impl Frame {
    /// A frame from an origin, an axis and a direction near its x axis.
    pub fn new(o: V, z: V, x: Option<V>) -> Option<Self> {
        let z = unit_above_tiny(z)?;
        let x = x
            .and_then(|x| unit_above_tiny(along(x, z, -dot(x, z))))
            .unwrap_or_else(|| square_to(z));
        Some(Self {
            o,
            x,
            y: cross(z, x),
            z,
        })
    }
    /// A vector's coordinates.
    pub fn vector_local(&self, v: V) -> V {
        [dot(v, self.x), dot(v, self.y), dot(v, self.z)]
    }
    /// A point's coordinates in the frame.
    pub fn local(&self, p: V) -> V {
        let d = sub(p, self.o);
        [dot(d, self.x), dot(d, self.y), dot(d, self.z)]
    }
    /// The vector with these coordinates.
    pub fn vector(&self, l: V) -> V {
        std::array::from_fn(|i| l[0] * self.x[i] + l[1] * self.y[i] + l[2] * self.z[i])
    }
    /// The point with these coordinates.
    pub fn point(&self, l: V) -> V {
        add(self.o, self.vector(l))
    }
    /// A curve as it is in the half plane of `z` that it is turned into: how far
    /// out, and how high, with the first and second derivatives of both.
    pub fn half_plane(&self, jet: Jet) -> Jet {
        let own = |d: V| [dot(d, self.x), dot(d, self.y), dot(d, self.z)];
        let (p, d, e) = (self.local(jet.p), own(jet.d[0]), own(jet.dd[0]));
        let out = p[0].hypot(p[1]);
        let (first, second) = if out > 0.0 {
            let first = (p[0] * d[0] + p[1] * d[1]) / out;
            let turn = (p[0] * d[1] - p[1] * d[0]) / out;
            (first, (p[0] * e[0] + p[1] * e[1] + turn * turn) / out)
        } else {
            (d[0].hypot(d[1]), 0.0)
        };
        Jet {
            p: [out, p[2], 0.0],
            d: [[first, d[2], 0.0], [0.0; 3]],
            dd: [[second, e[2], 0.0], [0.0; 3], [0.0; 3]],
        }
    }
}

/// Which part of a ring that crosses its own axis a surface has.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tube {
    /// All of it.
    Whole,
    /// The outside.
    Outer,
    /// The part inside, between the two places where it meets the axis.
    Inner,
}

/// A surface with a chart about a frame. The first parameter is the angle about
/// `z`, or `x` on a plane. The second is the height, or the angle over the
/// equator.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Round {
    /// `z = 0`.
    Plane,
    /// A radius.
    Cylinder(f64),
    /// The half axes along `x` and `y`.
    EllipticCylinder([f64; 2]),
    /// The radius at the origin and the tangent of the half angle.
    Cone {
        /// The radius where the height is zero.
        r: f64,
        /// How much the radius grows with the height.
        slope: f64,
    },
    /// A radius.
    Sphere(f64),
    /// The circle the tube goes round, and the tube.
    Torus {
        /// The radius of the circle.
        major: f64,
        /// The radius of the tube.
        minor: f64,
        /// The part there is.
        tube: Tube,
    },
}

/// Roundings of a chart: two products and two sums for each of three terms, and
/// four units in a sine or cosine and in the products with it.
const ROUNDINGS: f64 = 20.0;

impl Round {
    /// The outward direction at a place, in the frame. It has one at a pole and
    /// on the axis too.
    pub fn outward(&self, [u, v]: Uv) -> V {
        let around = |out: f64, up: f64| {
            let (s, c) = libm::sincos(u);
            [out * c, out * s, up]
        };
        match *self {
            Self::Plane => [0.0, 0.0, 1.0],
            Self::Cylinder(r) => around(r.signum(), 0.0),
            Self::EllipticCylinder([a, b]) => {
                let (s, c) = libm::sincos(u);
                let size = (b * c).hypot(a * s);
                [b * c / size, a * s / size, 0.0]
            }
            Self::Cone { r, slope } => {
                let side = (r + v * slope).signum() / slope.hypot(1.0);
                around(side, -slope * side)
            }
            Self::Sphere(r) | Self::Torus { minor: r, .. } => {
                let (s, c) = libm::sincos(v);
                around(r.signum() * c, r.signum() * s)
            }
        }
    }
    /// A place's coordinates in the frame.
    pub fn place(&self, [u, v]: Uv) -> V {
        let around = |a: f64, b: f64, h: f64| {
            let (s, c) = libm::sincos(u);
            [a * c, b * s, h]
        };
        match *self {
            Self::Plane => [u, v, 0.0],
            Self::Cylinder(r) => around(r, r, v),
            Self::EllipticCylinder([a, b]) => around(a, b, v),
            Self::Cone { r, slope } => around(r + v * slope, r + v * slope, v),
            Self::Sphere(r) => {
                let (s, c) = libm::sincos(v);
                around(r * c, r * c, r * s)
            }
            Self::Torus { major, minor, .. } => {
                let (s, c) = libm::sincos(v);
                around(major + minor * c, major + minor * c, minor * s)
            }
        }
    }
    /// What a point with these coordinates may have lost.
    fn lost(f: &Frame, p: V) -> f64 {
        let own = p[0].abs() + p[1].abs() + p[2].abs();
        UNIT_ROUNDOFF * ROUNDINGS * f.o.iter().fold(own, |most, x| most.max(x.abs()))
    }
    /// The point alone, and what it may have lost.
    pub fn point(&self, f: &Frame, uv: Uv) -> (V, f64) {
        let p = self.place(uv);
        (f.point(p), Self::lost(f, p))
    }
    /// The point and its derivatives at a place.
    pub fn jet(&self, f: &Frame, [u, v]: Uv) -> Jet {
        let zero = [0.0; 3];
        // The point, its derivatives by u and v, and the second ones.
        let turned = |a: f64, b: f64, h: f64, da: f64, db: f64, dh: f64, bent: [f64; 3]| {
            let (s, c) = libm::sincos(u);
            [
                [a * c, b * s, h],
                [-a * s, b * c, 0.0],
                [da * c, db * s, dh],
                [-a * c, -b * s, 0.0],
                [-da * s, db * c, 0.0],
                [bent[0] * c, bent[1] * s, bent[2]],
            ]
        };
        let own = match *self {
            Self::Plane => [
                [u, v, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                zero,
                zero,
                zero,
            ],
            Self::Cylinder(r) => turned(r, r, v, 0.0, 0.0, 1.0, zero),
            Self::EllipticCylinder([a, b]) => turned(a, b, v, 0.0, 0.0, 1.0, zero),
            Self::Cone { r, slope } => {
                let q = r + v * slope;
                turned(q, q, v, slope, slope, 1.0, zero)
            }
            Self::Sphere(r) => {
                let (s, c) = libm::sincos(v);
                turned(
                    r * c,
                    r * c,
                    r * s,
                    -r * s,
                    -r * s,
                    r * c,
                    [-r * c, -r * c, -r * s],
                )
            }
            Self::Torus { major, minor, .. } => {
                let (s, c) = libm::sincos(v);
                let (q, up) = (major + minor * c, minor * s);
                turned(q, q, up, -up, -up, minor * c, [-minor * c, -minor * c, -up])
            }
        };
        let [p, du, dv, uu, uv, vv] = own;
        Jet {
            p: f.point(p),
            d: [f.vector(du), f.vector(dv)],
            dd: [f.vector(uu), f.vector(uv), f.vector(vv)],
        }
    }
    /// The place of the nearest point to one with these coordinates in the
    /// frame. No other place is nearer. Within `axis` of the axis every angle
    /// is as near, and the answer takes `near`.
    pub fn foot(&self, [x, y, z]: V, axis: f64, near: f64) -> Uv {
        let out = x.hypot(y);
        let angle = if out <= axis { near } else { libm::atan2(y, x) };
        // A radius with a sign puts the point across the axis.
        let across = |r: f64| if r < 0.0 { angle + PI } else { angle };
        match *self {
            Self::Plane => [x, y],
            Self::Cylinder(r) => [across(r), z],
            Self::EllipticCylinder([a, b]) => {
                if out <= axis && (a - b).abs() <= axis {
                    return [near, z];
                }
                [Conic::Ellipse([a, b]).foot([x, y]), z]
            }
            Self::Cone { r, slope } => {
                // Along the generator on this side, and the one across.
                let foot = |out: f64| {
                    let v = (z + (out - r) * slope) / (1.0 + slope * slope);
                    ((r + slope * v - out).hypot(v - z), v)
                };
                let (here, there) = (foot(out), foot(-out));
                if here.0 <= there.0 {
                    [angle, here.1]
                } else {
                    [angle + PI, there.1]
                }
            }
            Self::Sphere(r) => [across(r), libm::atan2(z * r.signum(), out)],
            Self::Torus { major, minor, tube } => {
                // A tube with a sign is the same tube with its angle half a turn
                // on. The nearest place of its circle in the half plane of the
                // point, and that of the circle across the axis.
                let (size, turn) = (minor.abs(), if minor < 0.0 { PI } else { 0.0 });
                let gap = |out: f64| ((out - major).hypot(z) - size).abs();
                let (here, there) = (libm::atan2(z, out - major), libm::atan2(z, -out - major));
                // Where a tube wider than the circle meets the axis. A part ends
                // there, and the way to its circle only grows from the foot on.
                let end = libm::acos((-major / size).clamp(-1.0, 1.0));
                let crosses = size > major;
                let (side, v) = match tube {
                    _ if !crosses => (0.0, here),
                    Tube::Whole if gap(-out) < gap(out) => (PI, there),
                    Tube::Whole => (0.0, here),
                    Tube::Outer => (0.0, here.clamp(-end, end)),
                    Tube::Inner => {
                        let from_seam = if there < 0.0 { there + TAU } else { there };
                        (PI, from_seam.clamp(end, TAU - end))
                    }
                };
                [angle + side, v + turn]
            }
        }
    }
}
