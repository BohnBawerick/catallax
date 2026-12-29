use std::f64::consts::TAU;

pub(crate) use catallax_shapes::binary64::vector::{
    add, cross, dot, length as norm, scaled as scale, sub,
};
use catallax_shapes::{
    ParamKind, Point3, Surface, Vector3,
    binary64::{Frame, Round, Tube},
};

use super::{DisplayFrame, DisplaySurface, Uv, Xyz, spline};

pub(super) fn finite(x: f64) -> Option<f64> {
    x.is_finite().then_some(if x == 0.0 { 0.0 } else { x })
}

pub(super) fn positive(x: f64) -> Option<f64> {
    (x > 0.0 && x.is_finite()).then_some(x)
}

pub(super) fn scalar(x: &catallax_numbers::Real) -> f64 {
    x.display_value().unwrap_or(f64::NAN)
}

pub(super) fn point(p: &Point3) -> Option<Xyz> {
    let [x, y, z] = [&p.x, &p.y, &p.z].map(|v| finite(scalar(v)));
    Some([x?, y?, z?])
}

fn vector(p: &Vector3) -> Xyz {
    [&p.x, &p.y, &p.z].map(scalar)
}

pub(crate) fn unit(v: Xyz) -> Option<Xyz> {
    let largest = positive(v[0].abs().max(v[1].abs()).max(v[2].abs()))?;
    let v = v.map(|x| x / largest);
    Some(scale(v, 1.0 / positive(norm(v))?))
}

pub(crate) fn align(x: f64, near: f64, period: f64) -> f64 {
    x + libm::round((near - x) / period) * period
}

pub(super) fn solve_gram(a: Xyz, b: Xyz, rhs: Uv) -> Option<Uv> {
    let aa = dot(a, a);
    let bb = dot(b, b);
    let ab = dot(a, b);
    let det = aa * bb - ab * ab;
    (det > aa * bb * 1e-14 && det.is_finite()).then(|| {
        [
            (bb * rhs[0] - ab * rhs[1]) / det,
            (aa * rhs[1] - ab * rhs[0]) / det,
        ]
    })
}

pub(super) fn frame(
    p: &Point3,
    axis: &Vector3,
    reference: &Vector3,
    origin: Xyz,
) -> Option<DisplayFrame> {
    let z = unit(vector(axis))?;
    let y = unit(cross(z, unit(vector(reference))?))?;
    Some(DisplayFrame {
        origin: sub(point(p)?, origin),
        x: cross(y, z),
        y,
        z,
    })
}

pub(super) fn anchor(s: &Surface) -> Option<Xyz> {
    point(match s {
        Surface::Plane(s) => &s.origin,
        Surface::Cylinder(s) => &s.origin,
        Surface::Cone(s) => &s.apex,
        Surface::Sphere(s) => &s.center,
        Surface::Torus(s) => &s.center,
        Surface::TorusSheet(s) => &s.center,
        Surface::EllipticCylinder(s) => &s.origin,
        Surface::BSpline(s) => s.carrier().controls().first()?,
        _ => return None,
    })
}

pub(super) fn describe(s: &Surface, origin: Xyz) -> Option<DisplaySurface> {
    use DisplaySurface as D;
    let f = |p, a, r| frame(p, a, r, origin);
    let sqrt = |x| positive(libm::sqrt(x));
    Some(match s {
        Surface::Plane(s) => D::Plane(f(&s.origin, &s.normal, &s.ref_dir)?),
        Surface::Cylinder(s) => D::Cylinder {
            frame: f(&s.origin, &s.axis, &s.ref_dir)?,
            radius: sqrt(scalar(&s.radius_sq))?,
        },
        Surface::Cone(s) => D::Cone {
            frame: f(&s.apex, &s.axis, &s.ref_dir)?,
            slope: positive(scalar(&s.slope))?,
        },
        Surface::Sphere(s) => D::Sphere {
            frame: f(&s.center, &s.axis, &s.ref_dir)?,
            radius: positive(scalar(&s.radius))?,
        },
        Surface::Torus(s) => D::Torus {
            frame: f(&s.center, &s.axis, &s.ref_dir)?,
            major: positive(scalar(&s.major))?,
            minor: positive(scalar(&s.minor))?,
        },
        Surface::TorusSheet(s) => D::Torus {
            frame: f(&s.center, &s.axis, &s.ref_dir)?,
            major: positive(scalar(&s.major))?,
            minor: positive(scalar(&s.minor))?,
        },
        Surface::EllipticCylinder(s) => D::EllipticCylinder {
            frame: f(&s.origin, &s.axis, &s.major_dir)?,
            radii: [sqrt(scalar(&s.major_sq))?, sqrt(scalar(&s.minor_sq))?],
        },
        Surface::BSpline(s) => D::BSpline(spline::net(s.carrier(), origin)?),
        _ => return None,
    })
}

pub(crate) struct Projector<'a> {
    surface: &'a DisplaySurface,
    spline: Option<spline::Patch>,
    pub(crate) domain: [Option<[f64; 2]>; 2],
    pub(crate) periods: [Option<f64>; 2],
}

impl<'a> Projector<'a> {
    pub(crate) fn new(surface: &'a DisplaySurface, source: Option<&Surface>) -> Option<Self> {
        use DisplaySurface as D;
        let mut spline = None;
        let (domain, periods) = match surface {
            D::Plane(_) => ([None, None], [None, None]),
            D::Cylinder { .. } | D::Cone { .. } | D::EllipticCylinder { .. } => {
                ([Some([0.0, 1.0]), None], [Some(1.0), None])
            }
            D::Sphere { .. } => ([Some([0.0, 1.0]), Some([-0.25, 0.25])], [Some(1.0), None]),
            D::Torus { major, minor, .. } if matches!(source, Some(Surface::TorusSheet(_))) => {
                let end = libm::acos(-major / minor) / TAU;
                ([Some([0.0, 1.0]), Some([-end, end])], [Some(1.0), None])
            }
            D::Torus { .. } => ([Some([0.0, 1.0]); 2], [Some(1.0); 2]),
            D::BSpline(net) => {
                let patch = spline::Patch::new(net)?;
                let domain = patch.bounds;
                let kinds = match source {
                    Some(Surface::BSpline(s)) => s.param_kinds(),
                    _ => [ParamKind::Finite; 2],
                };
                let periods = std::array::from_fn(|i| {
                    (kinds[i] == ParamKind::PeriodicFinite || patch.closed(i))
                        .then(|| domain[i][1] - domain[i][0])
                });
                spline = Some(patch);
                (domain.map(Some), periods)
            }
            D::Grid(_) => return None,
        };
        Some(Self {
            surface,
            spline,
            domain,
            periods,
        })
    }

    /// The places along one parameter where the surface can turn sharply, all the way
    /// across: see [`catallax_shapes::binary64::Axis::corners`].
    pub(crate) fn corners(&self, axis: usize) -> Vec<f64> {
        let spline = self.spline.as_ref();
        spline.map_or_else(Vec::new, |patch| patch.corners(axis))
    }

    pub(crate) fn canonical(&self, mut uv: Uv) -> Uv {
        for (i, coord) in uv.iter_mut().enumerate() {
            if let Some(period) = self.periods[i] {
                let base = self.domain[i].unwrap()[0];
                // Keep the principal upper endpoint to evaluate a clamped spline.
                if *coord < base || *coord > base + period {
                    *coord -= libm::floor((*coord - base) / period) * period;
                }
            }
        }
        uv
    }

    /// The place of the carrier's nearest point to `p`. `previous` is looked
    /// at first, and is taken for a parameter that says nothing there.
    pub(crate) fn project(&mut self, p: Xyz, previous: Option<Uv>) -> Uv {
        let previous = previous.map(|uv| self.canonical(uv));
        if let Some(patch) = &self.spline {
            return patch.project(p, previous, self.periods);
        }
        let (frame, round, units) = self.round();
        let near = previous.map_or(0.0, |uv| uv[0] * TAU);
        let uv = round.foot(frame.local(p), 0.0, near);
        [uv[0] / units[0], uv[1] / units[1]]
    }

    pub(crate) fn position(&mut self, uv: Uv) -> Xyz {
        match &self.spline {
            Some(patch) => patch.at(uv),
            None => self.jet(uv).0,
        }
    }

    /// The point, and two vectors along the surface that keep their direction
    /// where a parameter stands still, at an apex or a pole.
    pub(crate) fn jet(&mut self, uv: Uv) -> (Xyz, [Xyz; 2]) {
        if let Some(patch) = &self.spline {
            return patch.jet(uv);
        }
        let (frame, round, units) = self.round();
        let uv = [uv[0] * units[0], uv[1] * units[1]];
        let jet = round.jet(&frame, uv);
        let around = match round {
            Round::Plane | Round::EllipticCylinder(_) => jet.d[0],
            _ => Round::Cylinder(1.0).jet(&frame, uv).d[0],
        };
        (jet.p, [around, jet.d[1]])
    }

    /// The carrier's chart, and what one of the display's parameters is in it:
    /// angles count turns.
    fn round(&self) -> (Frame, Round, Uv) {
        use DisplaySurface as D;
        let (f, round, units) = match self.surface {
            D::Plane(frame) => (frame, Round::Plane, [1.0; 2]),
            D::Cylinder { frame, radius } => (frame, Round::Cylinder(*radius), [TAU, 1.0]),
            D::EllipticCylinder { frame, radii } => {
                (frame, Round::EllipticCylinder(*radii), [TAU, 1.0])
            }
            D::Cone { frame, slope } => {
                let cone = Round::Cone {
                    r: 0.0,
                    slope: *slope,
                };
                (frame, cone, [TAU, 1.0])
            }
            D::Sphere { frame, radius } => (frame, Round::Sphere(*radius), [TAU; 2]),
            D::Torus {
                frame,
                major,
                minor,
            } => {
                let ring = Round::Torus {
                    major: *major,
                    minor: *minor,
                    tube: Tube::Outer,
                };
                (frame, ring, [TAU; 2])
            }
            D::BSpline(_) | D::Grid(_) => unreachable!("only direct carriers have a chart"),
        };
        let frame = Frame {
            o: f.origin,
            x: f.x,
            y: f.y,
            z: f.z,
        };
        (frame, round, units)
    }
}
