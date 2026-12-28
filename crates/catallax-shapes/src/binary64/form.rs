//! The binary64 form of every curve and surface a model can hold.
//!
//! A definition keeps the numbers it was given. This is what those numbers are
//! to a reader that asks for points without a proof: one form for each kind,
//! read once ([`crate::GeomStore::curve_form`],
//! [`crate::GeomStore::surface_form`]) and made of the parts beside this file.
//! Parameters are the model's own.

use super::{
    Climb, Conic, Frame, Jet, Knot, Law, Nearest, Net, Round, Strand, Tube, UNIT_ROUNDOFF, Uv,
    climb, net::number, vector::*,
};
use crate::{ChartedCurve, ChartedSurface, Curve, Point3, SplineSupport, Surface, Vector3};
use catallax_numbers::{Decider, Real, Refusal};
use std::borrow::Cow;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, TAU};

/// A curve in binary64.
#[derive(Clone, Debug)]
pub enum CurveForm {
    /// An origin, and what one of the parameter moves a point by.
    Line(V, V),
    /// A conic in the first two directions of a frame.
    Conic(Frame, Conic),
    /// A spline.
    Spline(Strand),
    /// A curve beside another, square to its slope and to the unit vector.
    Offset(Box<CurveForm>, V, f64),
}

/// A surface in binary64. Its normal is its first slope crossed with its
/// second.
#[derive(Clone, Debug)]
pub enum SurfaceForm {
    /// A plane or a round surface about a frame.
    Round(Frame, Round),
    /// A spline.
    Spline(Net),
    /// A curve and what one of the second parameter moves a point by.
    Extruded(CurveForm, V),
    /// A curve, turned about the axis of the frame.
    Revolved(CurveForm, Frame),
    /// A surface beside another, along its normal.
    Offset(Box<SurfaceForm>, f64),
}

/// The nearest place of a curve.
#[derive(Clone, Copy, Debug)]
pub struct CurveFoot {
    /// The parameter.
    pub t: f64,
    /// The point there.
    pub p: V,
    /// How far that is from the target.
    pub gap: f64,
}

/// What one side of a surface's parameters is.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SurfaceSide {
    /// A border, or no end at all.
    Open,
    /// The same curve as the opposite side, but for so many millimetres.
    Joined(f64),
    /// One point, but for so many millimetres. A loop passes through its
    /// vertex there and has no edge for it.
    Point(f64),
}

/// What a point of this size may be off by after a few hundred roundings.
fn grain(size: f64) -> f64 {
    128.0 * UNIT_ROUNDOFF * size
}

/// A unit vector and how it turns, from a vector and how that changes.
fn turning<const N: usize>(v: V, changes: [V; N]) -> Option<(V, [V; N])> {
    let long = length(v);
    let way = unit(v)?;
    Some((
        way,
        changes.map(|c| scaled(along(c, way, -dot(way, c)), 1.0 / long)),
    ))
}

fn triple([x, y, z]: [&Real; 3], dec: &Decider) -> Result<V, Refusal> {
    Ok([number(x, dec)?, number(y, dec)?, number(z, dec)?])
}

fn place(p: &Point3, dec: &Decider) -> Result<V, Refusal> {
    triple([&p.x, &p.y, &p.z], dec)
}

fn vector(v: &Vector3, dec: &Decider) -> Result<V, Refusal> {
    triple([&v.x, &v.y, &v.z], dec)
}

fn no_direction() -> Refusal {
    Refusal::new(
        "shapes.binary64-direction",
        "a direction is too short or too long for ordinary numbers",
    )
}

/// A frame about an axis. The reference is square to the axis in the model, and
/// is made so again after rounding.
fn frame(
    origin: &Point3,
    axis: &Vector3,
    reference: &Vector3,
    dec: &Decider,
) -> Result<Frame, Refusal> {
    let z = unit(vector(axis, dec)?).ok_or_else(no_direction)?;
    let x = unit(vector(reference, dec)?).ok_or_else(no_direction)?;
    let x = unit(along(x, z, -dot(x, z))).ok_or_else(no_direction)?;
    Ok(Frame {
        o: place(origin, dec)?,
        x,
        y: cross(z, x),
        z,
    })
}

/// A frame about an axis with any first direction.
fn about(origin: V, axis: V) -> Option<Frame> {
    let z = unit(axis)?;
    let least = (0..3)
        .min_by(|i, j| z[*i].abs().total_cmp(&z[*j].abs()))
        .expect("three axes");
    let mut x = [0.0; 3];
    x[least] = 1.0;
    let x = unit(along(x, z, -dot(x, z)))?;
    Some(Frame {
        o: origin,
        x,
        y: cross(z, x),
        z,
    })
}

/// The parameters between two ends, with the ends.
fn within(range: [f64; 2], inner: impl IntoIterator<Item = f64>) -> Vec<f64> {
    let mut out = vec![range[0]];
    out.extend(inner.into_iter().filter(|t| *t > range[0] && *t < range[1]));
    out.push(range[1]);
    out
}

/// Every multiple of a step between two ends, with the ends.
fn steps([low, high]: [f64; 2], step: f64) -> Vec<f64> {
    let count = ((high - low) / step).ceil().clamp(1.0, 4096.0);
    let mut out: Vec<f64> = (0..count as usize)
        .map(|k| low + (high - low) * k as f64 / count)
        .collect();
    out.push(high);
    out
}

impl CurveForm {
    /// The form of a curve, or `None` for one that is only known as a meeting
    /// of others and has no parameters.
    pub fn of(curve: &Curve, dec: &mut Decider) -> Result<Option<Self>, Refusal> {
        Ok(Some(match curve {
            Curve::Line(c) => Self::Line(place(&c.origin, dec)?, vector(&c.dir, dec)?),
            Curve::Circle(c) => {
                let r = number(&c.radius_sq, dec)?.sqrt();
                let frame = frame(&c.center, &c.normal, &c.ref_dir, dec)?;
                Self::Conic(frame, Conic::Ellipse([r, r]))
            }
            Curve::Ellipse(c) => {
                let sizes = [&c.major_sq, &c.minor_sq].map(|x| number(x, dec));
                let [a, b] = sizes;
                let frame = frame(&c.center, &c.normal, &c.major_dir, dec)?;
                Self::Conic(frame, Conic::Ellipse([a?.sqrt(), b?.sqrt()]))
            }
            Curve::BSpline(c) => Self::Spline(Strand::read(c, dec)?),
            Curve::Charted(ChartedCurve::Parabola(c)) => {
                let frame = frame(&c.vertex, &c.normal, &c.axis_dir, dec)?;
                Self::Conic(frame, Conic::Parabola(number(&c.focal, dec)?))
            }
            Curve::Charted(ChartedCurve::Hyperbola(c)) => {
                let frame = frame(&c.center, &c.normal, &c.major_dir, dec)?;
                let (a, b) = (number(&c.major_sq, dec)?, number(&c.minor_sq, dec)?);
                Self::Conic(frame, Conic::Hyperbola([a.sqrt(), b.sqrt()]))
            }
            Curve::Charted(ChartedCurve::Offset(c)) => {
                let Some(basis) = Self::of(c.basis(), dec)? else {
                    return Ok(None);
                };
                let reference = unit(vector(c.reference(), dec)?).ok_or_else(no_direction)?;
                Self::Offset(Box::new(basis), reference, number(c.distance(), dec)?)
            }
            Curve::Ray(_)
            | Curve::Intersection(_)
            | Curve::PatchSection(_)
            | Curve::PatchPair(_) => return Ok(None),
        }))
    }

    /// The point, and its first and second derivative. A spline is held to its
    /// ends. The second derivative of an offset is by a small step.
    pub fn jet(&self, t: f64) -> [V; 3] {
        match self {
            Self::Line(o, d) => [along(*o, *d, t), *d, [0.0; 3]],
            Self::Conic(f, conic) => {
                let [p, d, e] = conic.jet(t).map(|[x, y]| [x, y, 0.0]);
                [f.point(p), f.vector(d), f.vector(e)]
            }
            Self::Spline(strand) => {
                let jet = strand.jet(t, Knot::Starts);
                [jet.p, jet.d[0], jet.dd[0]]
            }
            Self::Offset(basis, reference, distance) => {
                let at = |t: f64| {
                    let [p, d, e] = basis.jet(t);
                    match turning(cross(d, *reference), [cross(e, *reference)]) {
                        Some((way, [turn])) => {
                            [along(p, way, *distance), along(d, turn, *distance)]
                        }
                        None => [p, d],
                    }
                };
                let [p, d] = at(t);
                let limits = self.limits();
                let wide = limits.map_or(1.0, |[low, high]| high - low);
                let inside = |t: f64| limits.map_or(t, |[low, high]| t.clamp(low, high));
                let ends = [inside(t - 1e-6 * wide), inside(t + 1e-6 * wide)];
                let [before, after] = ends.map(|t| at(t)[1]);
                [p, d, scaled(sub(after, before), 1.0 / (ends[1] - ends[0]))]
            }
        }
    }

    /// The point alone.
    pub fn point(&self, t: f64) -> V {
        match self {
            Self::Spline(strand) => strand.point(t),
            Self::Line(o, d) => along(*o, *d, t),
            _ => self.jet(t)[0],
        }
    }

    /// A whole turn, for a curve that repeats.
    pub fn period(&self) -> Option<f64> {
        match self {
            Self::Conic(_, Conic::Ellipse(_)) => Some(TAU),
            Self::Offset(basis, ..) => basis.period(),
            _ => None,
        }
    }

    /// The ends of a curve that has them.
    pub fn limits(&self) -> Option<[f64; 2]> {
        match self {
            Self::Spline(strand) => Some(strand.domain()),
            Self::Offset(basis, ..) => basis.limits(),
            _ => None,
        }
    }

    /// Where the pieces of a part begin and end: the curve is smooth in each and
    /// turns by no more than an eighth of a circle where it is a conic.
    pub fn breaks(&self, range: [f64; 2]) -> Vec<f64> {
        match self {
            Self::Line(..) => range.to_vec(),
            Self::Conic(_, Conic::Ellipse(_)) => steps(range, FRAC_PI_4),
            Self::Conic(..) => steps(range, 0.5),
            Self::Spline(strand) => within(range, strand.breaks()),
            Self::Offset(basis, ..) => basis.breaks(range),
        }
    }

    /// What binary64 loses in a point of the curve near `p`.
    pub fn rounding(&self, p: V) -> f64 {
        let own = match self {
            Self::Spline(strand) => strand.size(),
            Self::Line(o, _) | Self::Conic(Frame { o, .. }, _) => length(*o),
            Self::Offset(basis, _, distance) => basis.rounding(p) / grain(1.0) + distance.abs(),
        };
        grain(own + length(p))
    }

    /// A part as a spline, the conic whose parameter it does not keep, and how
    /// far the curve itself may be from it.
    fn core(&self, range: [f64; 2]) -> Option<(Cow<'_, Strand>, Option<Conic>, f64)> {
        match self {
            Self::Line(..) => {
                let ends = range.map(|t| {
                    let [x, y, z] = self.point(t);
                    [x, y, z, 1.0]
                });
                let [low, high] = range;
                let strand = Strand::new(1, vec![low, low, high, high], ends.to_vec())?;
                Some((Cow::Owned(strand), None, 0.0))
            }
            Self::Conic(f, conic) => Some((Cow::Owned(conic.strand(f, range)?), Some(*conic), 0.0)),
            Self::Spline(strand) => Some((Cow::Borrowed(strand), None, 0.0)),
            Self::Offset(basis, _, distance) => {
                let (strand, conic, off) = basis.core(range)?;
                Some((strand, conic, off + distance.abs()))
            }
        }
    }

    /// The nearest point between two parameters. No other is nearer, but for
    /// what the search says it left ([`Nearest::short`]). `None` once `pay` is,
    /// or for a part of no length.
    pub fn nearest(
        &self,
        range: [f64; 2],
        target: V,
        mut pay: impl FnMut() -> bool,
    ) -> Option<CurveFoot> {
        let foot = |t: f64| {
            let p = self.point(t);
            CurveFoot {
                t,
                p,
                gap: length(sub(p, target)),
            }
        };
        if let Self::Line(o, d) = self {
            let t = dot(sub(target, *o), *d) / dot(*d, *d);
            return pay().then(|| foot(t.clamp(range[0], range[1])));
        }
        let (strand, conic, off) = self.core(range)?;
        let own = |t: f64| own_parameter(&strand, conic, t);
        let stop = self.rounding(target);
        let found = strand.net().search(
            &Law::Own(target),
            [off; 2],
            [range, [0.0, 1.0]],
            None,
            stop.max(1e-9),
            |uv, _| {
                let steps = climb(
                    |uv| pay().then(|| flat(self.jet(uv[0]))),
                    target,
                    [own(uv[0]), 0.0],
                    [Some(range), None],
                    [false; 2],
                    stop,
                )?;
                Some(Some((steps, None)))
            },
        )?;
        Some(foot(found.at.uv[0]))
    }

    /// A box that holds the part between two parameters: that of points along
    /// it, wider by the longest step between two of them.
    pub fn bounds(&self, range: [f64; 2]) -> [[f64; 2]; 3] {
        let mut points = Vec::new();
        for part in self.breaks(range).windows(2) {
            let share = |k: u32| part[0] + (part[1] - part[0]) * f64::from(k) / 4.0;
            points.extend((0..4).map(|k| self.point(share(k))));
        }
        points.push(self.point(range[1]));
        if matches!(self, Self::Line(..)) {
            return boxed(&points, 0.0);
        }
        let step = points
            .windows(2)
            .map(|pair| length(sub(pair[1], pair[0])))
            .fold(0.0, f64::max);
        boxed(&points, step)
    }
}

/// The curve's own parameter at one of its spline's.
fn own_parameter(strand: &Strand, conic: Option<Conic>, x: f64) -> f64 {
    let Some(conic) = conic else { return x };
    let breaks = strand.breaks();
    let after = breaks.partition_point(|knot| *knot <= x);
    let [low, high] = strand.domain();
    let from = if after == 0 { low } else { breaks[after - 1] };
    let to = breaks.get(after).copied().unwrap_or(high);
    if from < to {
        conic.between([from, to], x)
    } else {
        x
    }
}

fn flat([p, d, e]: [V; 3]) -> Jet {
    Jet {
        p,
        d: [d, [0.0; 3]],
        dd: [e, [0.0; 3], [0.0; 3]],
    }
}

/// The box of some points, grown on every side.
fn boxed(points: &[V], by: f64) -> [[f64; 2]; 3] {
    std::array::from_fn(|axis| {
        let (low, high) = points
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(low, high), p| {
                (low.min(p[axis]), high.max(p[axis]))
            });
        [low - by, high + by]
    })
}

/// What a nearest point is looked for on: a surface comes down to one of these
/// and to how far it may be from it.
enum Core<'a> {
    Round(&'a Frame, &'a Round),
    Net(&'a Net),
    Swept(&'a CurveForm, V),
    Turned(&'a CurveForm, &'a Frame),
}

impl SurfaceForm {
    /// The form of a surface.
    pub fn of(surface: &Surface, dec: &mut Decider) -> Result<Self, Refusal> {
        let round = |frame: Result<Frame, Refusal>, round: Round| {
            frame.map(|frame| Self::Round(frame, round))
        };
        match surface {
            Surface::Plane(s) => round(frame(&s.origin, &s.normal, &s.ref_dir, dec), Round::Plane),
            Surface::Cylinder(s) => {
                let r = number(&s.radius_sq, dec)?.sqrt();
                round(
                    frame(&s.origin, &s.axis, &s.ref_dir, dec),
                    Round::Cylinder(r),
                )
            }
            Surface::EllipticCylinder(s) => {
                let sizes = [
                    number(&s.major_sq, dec)?.sqrt(),
                    number(&s.minor_sq, dec)?.sqrt(),
                ];
                round(
                    frame(&s.origin, &s.axis, &s.major_dir, dec),
                    Round::EllipticCylinder(sizes),
                )
            }
            Surface::Cone(s) => {
                let slope = number(&s.slope, dec)?;
                round(
                    frame(&s.apex, &s.axis, &s.ref_dir, dec),
                    Round::Cone { r: 0.0, slope },
                )
            }
            Surface::Sphere(s) => {
                let r = number(&s.radius, dec)?;
                round(frame(&s.center, &s.axis, &s.ref_dir, dec), Round::Sphere(r))
            }
            Surface::Torus(s) => {
                let (major, minor) = (number(&s.major, dec)?, number(&s.minor, dec)?);
                let tube = Tube::Whole;
                round(
                    frame(&s.center, &s.axis, &s.ref_dir, dec),
                    Round::Torus { major, minor, tube },
                )
            }
            Surface::TorusSheet(s) => {
                let (major, minor) = (number(&s.major, dec)?, number(&s.minor, dec)?);
                let tube = Tube::Outer;
                round(
                    frame(&s.center, &s.axis, &s.ref_dir, dec),
                    Round::Torus { major, minor, tube },
                )
            }
            Surface::BSpline(support) => Self::support(support, dec),
            Surface::Charted(ChartedSurface::TorusInside(s)) => {
                let (major, minor) = (number(&s.major, dec)?, number(&s.minor, dec)?);
                let tube = Tube::Inner;
                round(
                    frame(&s.center, &s.axis, &s.ref_dir, dec),
                    Round::Torus { major, minor, tube },
                )
            }
            Surface::Charted(ChartedSurface::Spline(s)) => Net::read(s, dec).map(Self::Spline),
            Surface::Charted(ChartedSurface::Extruded(s)) => {
                let curve = CurveForm::of(s.curve(), dec)?.ok_or_else(no_parameters)?;
                Ok(Self::Extruded(curve, vector(s.direction(), dec)?))
            }
            Surface::Charted(ChartedSurface::Revolved(s)) => {
                let curve = CurveForm::of(s.curve(), dec)?.ok_or_else(no_parameters)?;
                let frame = about(place(s.origin(), dec)?, vector(s.axis(), dec)?)
                    .ok_or_else(no_direction)?;
                Ok(Self::Revolved(curve, frame))
            }
            Surface::Charted(ChartedSurface::Offset(s)) => {
                let distance = number(s.distance(), dec)?;
                Ok(Self::of(s.basis(), dec)?.set_off(distance))
            }
        }
    }

    fn support(support: &SplineSupport, dec: &mut Decider) -> Result<Self, Refusal> {
        Net::read(support.carrier(), dec).map(Self::Spline)
    }

    /// The surface set off along its normal. It keeps its parameters, and its
    /// kind wherever such a surface has one.
    fn set_off(self, distance: f64) -> Self {
        match self {
            Self::Round(f, Round::Plane) => {
                let o = along(f.o, f.z, distance);
                Self::Round(Frame { o, ..f }, Round::Plane)
            }
            Self::Round(f, Round::Cylinder(r)) if r + distance > 0.0 => {
                Self::Round(f, Round::Cylinder(r + distance))
            }
            Self::Round(f, Round::Sphere(r)) if r + distance > 0.0 => {
                Self::Round(f, Round::Sphere(r + distance))
            }
            Self::Round(f, Round::Torus { major, minor, tube })
                if minor < major && minor + distance > 0.0 && minor + distance < major =>
            {
                let minor = minor + distance;
                Self::Round(f, Round::Torus { major, minor, tube })
            }
            // Parallel surfaces have the same normals, so offsets add up.
            Self::Offset(basis, own) => Self::Offset(basis, own + distance),
            other => Self::Offset(Box::new(other), distance),
        }
    }

    /// The point with its derivatives. The second ones of an offset are left
    /// out: they need the third of what it is beside.
    pub fn jet(&self, [u, v]: Uv) -> Jet {
        match self {
            Self::Round(f, round) => round.jet(f, [u, v]),
            Self::Spline(net) => net.jet([u, v], Knot::Starts),
            Self::Extruded(curve, way) => {
                let [p, d, e] = curve.jet(u);
                Jet {
                    p: along(p, *way, v),
                    d: [d, *way],
                    dd: [e, [0.0; 3], [0.0; 3]],
                }
            }
            Self::Revolved(curve, f) => {
                let [p, d, e] = curve.jet(v);
                let (sin, cos) = libm::sincos(u);
                let local = |w: V| [dot(w, f.x), dot(w, f.y), dot(w, f.z)];
                let turn = |[x, y, z]: V| [cos * x - sin * y, sin * x + cos * y, z];
                // A quarter turn on, which is how a turned point moves.
                let ahead = |[x, y, _]: V| [-y, x, 0.0];
                let arm = turn(f.local(p));
                let [rise, bend] = [d, e].map(|w| turn(local(w)));
                Jet {
                    p: f.point(arm),
                    d: [ahead(arm), rise].map(|w| f.vector(w)),
                    dd: [ahead(ahead(arm)), ahead(rise), bend].map(|w| f.vector(w)),
                }
            }
            Self::Offset(basis, distance) => {
                let jet = basis.jet([u, v]);
                let [du, dv] = jet.d;
                let [uu, between, vv] = jet.dd;
                let changes = [
                    add(cross(uu, dv), cross(du, between)),
                    add(cross(between, dv), cross(du, vv)),
                ];
                let Some((normal, turns)) = turning(cross(du, dv), changes) else {
                    return jet;
                };
                Jet {
                    p: along(jet.p, normal, *distance),
                    d: [0, 1].map(|i| along(jet.d[i], turns[i], *distance)),
                    ..Jet::default()
                }
            }
        }
    }

    /// The point alone.
    pub fn point(&self, uv: Uv) -> V {
        match self {
            Self::Round(f, round) => round.point(f, uv).0,
            Self::Spline(net) => net.point(uv),
            Self::Extruded(curve, way) => along(curve.point(uv[0]), *way, uv[1]),
            _ => self.jet(uv).p,
        }
    }

    /// The unit normal: the first slope crossed with the second. `None` where
    /// one of them stands still or both go one way.
    pub fn normal(&self, uv: Uv) -> Option<V> {
        let [du, dv] = self.jet(uv).d;
        let n = cross(du, dv);
        (length(n) > 1e-12 * length(du) * length(dv)).then(|| unit(n))?
    }

    /// A whole turn of each parameter that repeats.
    pub fn periods(&self) -> [Option<f64>; 2] {
        match self {
            Self::Round(_, Round::Plane) | Self::Spline(_) => [None; 2],
            Self::Round(_, Round::Torus { tube, .. }) => {
                [Some(TAU), (*tube == Tube::Whole).then_some(TAU)]
            }
            Self::Round(..) => [Some(TAU), None],
            Self::Extruded(curve, _) => [curve.period(), None],
            Self::Revolved(curve, _) => [Some(TAU), curve.period()],
            Self::Offset(basis, _) => basis.periods(),
        }
    }

    /// The ends of each parameter that has them.
    pub fn limits(&self) -> [Option<[f64; 2]>; 2] {
        match self {
            Self::Round(_, Round::Sphere(_)) => [None, Some([-FRAC_PI_2, FRAC_PI_2])],
            Self::Round(_, Round::Cone { r, slope }) => [None, Some([-r / slope, f64::INFINITY])],
            Self::Round(_, Round::Torus { major, minor, tube }) => {
                let end = libm::acos((-major / minor).clamp(-1.0, 1.0));
                match tube {
                    Tube::Whole => [None; 2],
                    Tube::Outer => [None, Some([-end, end])],
                    Tube::Inner => [None, Some([end, TAU - end])],
                }
            }
            Self::Round(..) => [None; 2],
            Self::Spline(net) => net.domain().map(Some),
            Self::Extruded(curve, _) => [curve.limits(), None],
            Self::Revolved(curve, _) => [None, curve.limits()],
            Self::Offset(basis, _) => basis.limits(),
        }
    }

    /// Where the pieces of one parameter begin and end between two values.
    pub fn breaks(&self, axis: usize, range: [f64; 2]) -> Vec<f64> {
        match self {
            Self::Round(_, Round::Plane) => range.to_vec(),
            Self::Round(_, round) => {
                let turns = axis == 0 || matches!(round, Round::Sphere(_) | Round::Torus { .. });
                if turns {
                    steps(range, FRAC_PI_4)
                } else {
                    range.to_vec()
                }
            }
            Self::Spline(net) => within(range, net.breaks(axis)),
            Self::Extruded(curve, _) if axis == 0 => curve.breaks(range),
            Self::Revolved(curve, _) if axis == 1 => curve.breaks(range),
            Self::Extruded(..) => range.to_vec(),
            Self::Revolved(..) => steps(range, FRAC_PI_4),
            Self::Offset(basis, _) => basis.breaks(axis, range),
        }
    }

    /// What each side of the parameters is, first the low then the high side of
    /// the first and of the second. Sides nearer than `near` millimetres are one.
    /// A side with no end is open. `across` is where to look at a parameter that
    /// has no ends of its own.
    pub fn sides(&self, near: f64, across: [[f64; 2]; 2]) -> [[SurfaceSide; 2]; 2] {
        let (periods, limits) = (self.periods(), self.limits());
        std::array::from_fn(|axis| {
            if periods[axis].is_some() {
                return [SurfaceSide::Joined(0.0); 2];
            }
            let other = 1 - axis;
            let range = match (limits[other], periods[other]) {
                (_, Some(turn)) => [0.0, turn],
                (Some([low, high]), _) if high.is_finite() => [low, high],
                _ => across[other],
            };
            let places: Vec<f64> = self
                .breaks(other, range)
                .windows(2)
                .flat_map(|part| [part[0], 0.5 * (part[0] + part[1]), part[1]])
                .collect();
            let row = |at: f64| -> Option<Vec<V>> {
                at.is_finite().then(|| {
                    let on = |t: &f64| {
                        let mut uv = [at; 2];
                        uv[other] = *t;
                        self.point(uv)
                    };
                    places.iter().map(on).collect()
                })
            };
            let Some(ends) = limits[axis] else {
                return [SurfaceSide::Open; 2];
            };
            let rows = ends.map(row);
            let widest = |pairs: &mut dyn Iterator<Item = (V, V)>| {
                pairs.map(|(a, b)| length(sub(a, b))).fold(0.0, f64::max)
            };
            let joined = match &rows {
                [Some(low), Some(high)] => {
                    let off = widest(&mut std::iter::zip(low, high).map(|(a, b)| (*a, *b)));
                    (off <= near).then_some(off)
                }
                _ => None,
            };
            std::array::from_fn(|end| {
                let size = rows[end]
                    .as_ref()
                    .map(|row| widest(&mut row.iter().map(|p| (*p, row[0]))));
                match (size.filter(|size| *size <= near), joined) {
                    (Some(size), _) => SurfaceSide::Point(size),
                    (None, Some(off)) => SurfaceSide::Joined(off),
                    (None, None) => SurfaceSide::Open,
                }
            })
        })
    }

    fn core(&self) -> (Core<'_>, f64) {
        match self {
            Self::Round(f, round) => (Core::Round(f, round), 0.0),
            Self::Spline(net) => (Core::Net(net), 0.0),
            Self::Extruded(curve, way) => (Core::Swept(curve, *way), 0.0),
            Self::Revolved(curve, f) => (Core::Turned(curve, f), 0.0),
            Self::Offset(basis, distance) => {
                let (core, off) = basis.core();
                (core, off + distance.abs())
            }
        }
    }

    /// What binary64 loses in a point of the surface near `p`.
    pub fn rounding(&self, p: V) -> f64 {
        let own = match self.core().0 {
            Core::Round(f, _) | Core::Turned(_, f) => length(f.o),
            Core::Net(net) => net.size(),
            Core::Swept(curve, _) => curve.rounding(p) / grain(1.0),
        };
        grain(own + length(p))
    }

    /// The nearest place inside a rectangle of the parameters, which a surface
    /// that a formula has it for does not ask for. `seed` is a place already
    /// known to be near, and says which turn of a repeating parameter is meant.
    /// `None` once `pay` is.
    pub fn nearest(
        &self,
        region: [[f64; 2]; 2],
        target: V,
        seed: Option<Uv>,
        mut pay: impl FnMut() -> bool,
    ) -> Option<Nearest> {
        let (core, off) = self.core();
        let stop = self.rounding(target);
        let limits = self.limits();
        let mut steps = |start: Uv| -> Option<Climb> {
            climb(
                |uv| pay().then(|| self.jet(uv)),
                target,
                start,
                limits,
                [false; 2],
                stop,
            )
        };
        let best = match seed {
            Some(seed) if !matches!(core, Core::Round(..)) || off > 0.0 => Some(steps(seed)?),
            _ => None,
        };
        let found = match core {
            Core::Round(f, round) => {
                let near = seed.map_or(0.0, |seed| seed[0]);
                let uv = round.foot(f.local(target), stop, near);
                let at = if off > 0.0 {
                    steps(uv)?
                } else {
                    let jet = self.jet(uv);
                    Climb {
                        uv,
                        p: jet.p,
                        d: jet.d,
                        gap: length(sub(jet.p, target)),
                        settled: true,
                    }
                };
                let at = match best {
                    Some(best) if best.gap <= at.gap => best,
                    _ => at,
                };
                Nearest { at, short: 0.0 }
            }
            Core::Net(net) => net.search(
                &Law::Own(target),
                [off; 2],
                region,
                best.map(|at| (at, None)),
                stop.max(1e-9),
                |uv, _| steps(uv).map(|at| Some((at, None))),
            )?,
            Core::Swept(curve, way) => {
                let (strand, conic, inner) = curve.core(region[0])?;
                let law = Law::Swept(target, unit(way)?);
                strand.net().search(
                    &law,
                    [(off - inner).abs(), off + inner],
                    [strand.domain(), [0.0, 1.0]],
                    best.map(|at| (at, None)),
                    stop.max(1e-9),
                    |uv, _| {
                        let u = own_parameter(&strand, conic, uv[0]);
                        let v = dot(sub(target, curve.point(u)), way) / dot(way, way);
                        steps([u, v]).map(|at| Some((at, None)))
                    },
                )?
            }
            Core::Turned(curve, f) => {
                let (strand, conic, inner) = curve.core(region[1])?;
                let l = f.local(target);
                let law = Law::Turned(*f, [l[0].hypot(l[1]), l[2]]);
                strand.net().search(
                    &law,
                    [(off - inner).abs(), off + inner],
                    [strand.domain(), [0.0, 1.0]],
                    best.map(|at| (at, None)),
                    stop.max(1e-9),
                    |uv, _| {
                        let v = own_parameter(&strand, conic, uv[0]);
                        let own = f.local(curve.point(v));
                        let u = libm::atan2(l[1], l[0]) - libm::atan2(own[1], own[0]);
                        steps([u, v]).map(|at| Some((at, None)))
                    },
                )?
            }
        };
        let mut found = found;
        for (axis, period) in self.periods().into_iter().enumerate() {
            if let Some(period) = period {
                let near = seed.map_or(0.5 * (region[axis][0] + region[axis][1]), |s| s[axis]);
                let uv = &mut found.at.uv[axis];
                *uv += ((near - *uv) / period).round() * period;
            }
        }
        Some(found)
    }

    /// A box that holds the part over a rectangle of the parameters: that of a
    /// grid of points, wider by the longest step between two neighbours.
    pub fn bounds(&self, region: [[f64; 2]; 2]) -> [[f64; 2]; 3] {
        let lines = [0, 1].map(|axis| -> Vec<f64> {
            let breaks = self.breaks(axis, region[axis]);
            let mut out: Vec<f64> = breaks
                .windows(2)
                .flat_map(|part| [part[0], 0.5 * (part[0] + part[1])])
                .collect();
            out.push(region[axis][1]);
            out
        });
        let wide = lines[1].len();
        let points: Vec<V> = lines[0]
            .iter()
            .flat_map(|u| lines[1].iter().map(|v| self.point([*u, *v])))
            .collect();
        if matches!(self, Self::Round(_, Round::Plane)) {
            return boxed(&points, 0.0);
        }
        let apart = |i: usize, j: usize| length(sub(points[i], points[j]));
        let step = (0..points.len())
            .map(|i| {
                let over = if (i + 1) % wide == 0 {
                    0.0
                } else {
                    apart(i, i + 1)
                };
                let on = if i + wide < points.len() {
                    apart(i, i + wide)
                } else {
                    0.0
                };
                over.max(on)
            })
            .fold(0.0, f64::max);
        boxed(&points, step)
    }
}

fn no_parameters() -> Refusal {
    Refusal::new(
        "shapes.curve-without-parameters",
        "a curve that is only known as a meeting cannot be swept or turned",
    )
}
