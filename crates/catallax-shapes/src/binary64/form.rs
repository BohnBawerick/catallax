//! The binary64 form of every curve and surface a model can hold.
//!
//! A definition keeps the numbers it was given. This is what those numbers are
//! to a reader that asks for points without a proof: one form for each kind,
//! read once ([`crate::GeomStore::curve_form`],
//! [`crate::GeomStore::surface_form`]) and made of the parts beside this file.
//! Parameters are the model's own.

use super::{
    Climb, Conic, Frame, Jet, Knot, Law, Nearest, Net, Round, SetOff, Strand, Tube, UNIT_ROUNDOFF,
    Uv, climb, net::number, vector::*,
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
    /// A spline, and the width of its parameter where it ends where it starts:
    /// it then repeats.
    Spline(Strand, Option<f64>),
    /// A curve beside another, square to its slope and to the unit vector.
    Offset(Box<CurveForm>, V, f64),
}

/// A surface in binary64. Its normal is its first slope crossed with its
/// second.
#[derive(Clone, Debug)]
pub enum SurfaceForm {
    /// A plane or a round surface about a frame.
    Round(Frame, Round),
    /// A spline, and the width of each parameter whose two sides are one: it
    /// then repeats.
    Spline(Net, [Option<f64>; 2]),
    /// A curve and what one of the second parameter moves a point by.
    Extruded(CurveForm, V),
    /// A curve, turned about the axis of the frame, and the part of it that is
    /// turned where that is not all of it: it then has its ends there and does not
    /// repeat.
    Revolved(CurveForm, Frame, Option<[f64; 2]>),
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

/// Where a parameter makes a surface one point ([`SurfaceForm::poles`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Pole {
    /// The value at which it does so best.
    pub at: f64,
    /// The values about that one at which it does so as well. A profile that only
    /// touches the axis it is turned about is on the axis for a way.
    pub over: [f64; 2],
}

impl Pole {
    fn shifted(self, by: f64) -> Self {
        Self {
            at: self.at + by,
            over: self.over.map(|x| x + by),
        }
    }
    /// The pole on the turn nearest to a value.
    fn beside(self, value: f64, period: Option<f64>) -> Self {
        self.shifted(period.map_or(0.0, |turn| ((value - self.at) / turn).round() * turn))
    }
    /// Whether the surface is one point at a value.
    pub fn holds(&self, value: f64) -> bool {
        (self.over[0]..=self.over[1]).contains(&value)
    }
}

/// The next pole above or below a value of a parameter ([`SurfaceForm::poles`]),
/// on any turn of one that repeats.
pub fn next_pole(poles: &[Pole], period: Option<f64>, at: f64, up: bool) -> Option<Pole> {
    let way = if up { 1.0 } else { -1.0 };
    poles
        .iter()
        .filter_map(|pole| match period {
            Some(period) => {
                let turns = (way * (at - pole.at) / period).floor() + 1.0;
                Some(pole.shifted(turns * way * period))
            }
            None => (way * (pole.at - at) > 0.0).then_some(*pole),
        })
        .min_by(|a, b| (way * a.at).total_cmp(&(way * b.at)))
}

/// Where a curve meets the axis of a frame: where it goes through, and where it
/// only touches.
fn on_axis(curve: &CurveForm, f: &Frame, near: f64) -> Vec<f64> {
    const STEPS: usize = 16;
    let off = |t: f64| {
        let [x, y, _] = f.local(curve.point(t));
        [x, y]
    };
    let far = |[x, y]: [f64; 2]| x.hypot(y);
    if let CurveForm::Line(o, d) = curve {
        let ([x, y, _], end) = (f.local(*o), off(1.0));
        let way = [end[0] - x, end[1] - y];
        let size = way[0] * way[0] + way[1] * way[1];
        let t = -(x * way[0] + y * way[1]) / size;
        return (size > 1e-24 * dot(*d, *d) && far(off(t)) <= near)
            .then_some(t)
            .into_iter()
            .collect();
    }
    let Some(range) = curve
        .limits()
        .or(curve.period().map(|period| [0.0, period]))
        .filter(|range| range.iter().all(|end| end.is_finite()))
    else {
        return Vec::new();
    };
    let mut places: Vec<f64> = curve
        .breaks(range)
        .windows(2)
        .flat_map(|part| {
            (0..STEPS).map(|k| part[0] + (part[1] - part[0]) * k as f64 / STEPS as f64)
        })
        .collect();
    places.push(range[1]);
    // A curve that closes comes to its start from its end. Past any other end
    // there is nothing, and the end stands for it.
    let long = range[1] - range[0];
    let [before, after] = match curve.period() {
        Some(_) => [places[places.len() - 2] - long, places[1] + long],
        None => range,
    };
    places.insert(0, before);
    places.push(after);
    // The search goes over the start of one that closes, which is no end.
    let ends = range.into_iter().filter(|_| curve.period().is_none());
    let mut out: Vec<f64> = ends.filter(|t| far(off(*t)) <= near).collect();
    // Between two places the distance falls and rises again where the curve
    // passes the axis. A third of the way at a time closes in on the least.
    for three in places.windows(3) {
        let [a, b, c] = [three[0], three[1], three[2]].map(|t| far(off(t)));
        if b > a || b > c {
            continue;
        }
        let (mut low, mut high) = (three[0], three[2]);
        for _ in 0..140 {
            let third = (high - low) / 3.0;
            let [one, two] = [low + third, high - third];
            if far(off(one)) <= far(off(two)) {
                high = two;
            } else {
                low = one;
            }
        }
        let t = 0.5 * (low + high);
        if far(off(t)) <= near {
            out.push(if t < range[0] {
                t + long
            } else if t > range[1] {
                t - long
            } else {
                t
            });
        }
    }
    // One that is on the axis where it starts is there at its start, not its end.
    if curve.period().is_some() {
        for t in &mut out {
            if *t > range[1] - 1e-9 * long {
                *t = range[0];
            }
        }
    }
    out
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

/// The normal of a surface at a side that is all one point, where one derivative is
/// nothing: the one it comes to from inside. `across` is what the derivatives give and
/// `changes` how that grows along each parameter. `None` anywhere else.
pub fn shrunk_normal(
    uv: Uv,
    limits: [Option<[f64; 2]>; 2],
    across: V,
    changes: [V; 2],
) -> Option<V> {
    (0..2).find_map(|i| {
        let [low, high] = limits[i]?;
        let wide = Some(high - low).filter(|wide| wide.is_finite());
        let grown = scaled(changes[i], wide.unwrap_or(1.0));
        if length(across) > 1e-9 * length(grown) {
            return None;
        }
        let inward = if uv[i] - low <= high - uv[i] {
            1.0
        } else {
            -1.0
        };
        unit(scaled(grown, inward))
    })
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

fn on_first(uv: Uv, net: &Net, turns: &[Option<f64>; 2]) -> Uv {
    let domain = net.domain();
    [0, 1].map(|i| first(uv[i], domain[i], turns[i]))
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

/// Two sides of a spline this near are one, in millimetres: files write numbers
/// to three places and more.
pub const CLOSES_MM: f64 = 1e-3;

/// The width of a spline's parameter where its two sides are one and the same
/// curve: control for control, with weights in one proportion. Sides that are no
/// farther from what lies between them are not joined but thin.
fn joined(low: &[[f64; 4]], high: &[[f64; 4]], between: &[[f64; 4]], width: f64) -> Option<f64> {
    let own = |c: &[f64; 4]| [c[0] / c[3], c[1] / c[3], c[2] / c[3]];
    let widest = |a: &[[f64; 4]], b: &[[f64; 4]]| {
        a.iter()
            .zip(b)
            .map(|(a, b)| length(sub(own(a), own(b))))
            .fold(0.0, f64::max)
    };
    let share = high[0][3] / low[0][3];
    let even = low
        .iter()
        .zip(high)
        .all(|(a, b)| (b[3] - share * a[3]).abs() <= 1e-9 * b[3]);
    let gap = widest(low, high);
    let away = between
        .chunks(low.len())
        .map(|row| widest(low, row))
        .fold(0.0, f64::max);
    (even && gap <= CLOSES_MM && away > 100.0 * gap && away > 0.0).then_some(width)
}

fn closed_strand(strand: Strand) -> CurveForm {
    let controls = strand.net().controls();
    let last = controls.len() - 1;
    let [low, high] = strand.domain();
    let turn = joined(
        &controls[..1],
        &controls[last..],
        &controls[1..last.max(1)],
        high - low,
    );
    CurveForm::Spline(strand, turn)
}

fn closed_net(net: Net) -> SurfaceForm {
    let controls = net.controls();
    // The second direction runs fastest.
    let across = net.axis(1).count();
    let along = controls.len() / across;
    let turned: Vec<[f64; 4]> = (0..across)
        .flat_map(|j| (0..along).map(move |i| controls[i * across + j]))
        .collect();
    let domain = net.domain();
    let turns = [(controls, across), (&turned[..], along)].map(|(rows, wide)| {
        let last = rows.len() - wide;
        (last > wide).then_some((&rows[..wide], &rows[last..], &rows[wide..last]))
    });
    let turns = [0, 1].map(|i| {
        let (low, high, between) = turns[i]?;
        joined(low, high, between, domain[i][1] - domain[i][0])
    });
    SurfaceForm::Spline(net, turns)
}

/// The place in the first turn that a parameter past its ends names.
fn first(t: f64, [low, high]: [f64; 2], turn: Option<f64>) -> f64 {
    match turn {
        Some(turn) if t < low || t > high => low + (t - low).rem_euclid(turn),
        _ => t,
    }
}

/// The knots of a spline between two parameters, on every turn.
fn on_turns(range: [f64; 2], knots: &[f64], domain: [f64; 2], turn: Option<f64>) -> Vec<f64> {
    let Some(turn) = turn else {
        return within(range, knots.iter().copied());
    };
    let [from, to] = range.map(|t| ((t - domain[0]) / turn).floor().clamp(-64.0, 64.0) as i64);
    let all = (from..=to).flat_map(|k| {
        let by = k as f64 * turn;
        std::iter::once(domain[0])
            .chain(knots.iter().copied())
            .map(move |t| t + by)
    });
    // The end of one turn is the start of the next.
    let mut out = within(range, all);
    out.dedup_by(|b, a| *b - *a <= 1e-14 * turn);
    out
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
            Curve::BSpline(c) => closed_strand(Strand::read(c, dec)?),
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

    /// The way the curve goes at a parameter, as a unit vector. Ask this and not
    /// [`Self::jet`] for a direction: where a spline slows to a stand its
    /// derivative does not say where the curve goes ([`heading`]).
    pub fn tangent(&self, t: f64) -> Option<V> {
        let [_, d, bend] = self.jet(t);
        match self {
            Self::Spline(strand, turn) => {
                let domain = strand.domain();
                heading(d, bend, domain, first(t, domain, *turn), |t| self.point(t))
            }
            _ => unit_above_tiny(d),
        }
    }

    /// The point, and its first and second derivative. A spline is held to its
    /// ends, or goes on from the start where it closes. The second derivative of an offset is by a small step.
    pub fn jet(&self, t: f64) -> [V; 3] {
        match self {
            Self::Line(o, d) => [along(*o, *d, t), *d, [0.0; 3]],
            Self::Conic(f, conic) => {
                let [p, d, e] = conic.jet(t).map(|[x, y]| [x, y, 0.0]);
                [f.point(p), f.vector(d), f.vector(e)]
            }
            Self::Spline(strand, turn) => {
                let jet = strand.jet(first(t, strand.domain(), *turn), Knot::Starts);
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
                let limits = self.limits().filter(|_| self.period().is_none());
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
            Self::Spline(strand, turn) => strand.point(first(t, strand.domain(), *turn)),
            Self::Line(o, d) => along(*o, *d, t),
            _ => self.jet(t)[0],
        }
    }

    /// A whole turn, for a curve that repeats.
    pub fn period(&self) -> Option<f64> {
        match self {
            Self::Conic(_, Conic::Ellipse(_)) => Some(TAU),
            Self::Spline(_, turn) => *turn,
            Self::Offset(basis, ..) => basis.period(),
            _ => None,
        }
    }

    /// The ends of a curve that has them. For one that closes and repeats they
    /// are those of its first turn.
    pub fn limits(&self) -> Option<[f64; 2]> {
        match self {
            Self::Spline(strand, _) => Some(strand.domain()),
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
            Self::Spline(strand, turn) => on_turns(range, &strand.breaks(), strand.domain(), *turn),
            Self::Offset(basis, ..) => basis.breaks(range),
        }
    }

    /// What binary64 loses in a point of the curve near `p`.
    pub fn rounding(&self, p: V) -> f64 {
        let own = match self {
            Self::Spline(strand, _) => strand.size(),
            Self::Line(o, _) | Self::Conic(Frame { o, .. }, _) => length(*o),
            Self::Offset(basis, _, distance) => basis.rounding(p) / grain(1.0) + distance.abs(),
        };
        grain(own + length(p))
    }

    /// A part as a spline, the conic whose parameter it does not keep, and how
    /// far the curve itself may be from it.
    fn core(&self, range: [f64; 2]) -> Option<(Cow<'_, Strand>, Option<Conic>, SetOff)> {
        match self {
            Self::Line(..) => {
                let ends = range.map(|t| {
                    let [x, y, z] = self.point(t);
                    [x, y, z, 1.0]
                });
                let [low, high] = range;
                let strand = Strand::new(1, vec![low, low, high, high], ends.to_vec())?;
                Some((Cow::Owned(strand), None, SetOff::default()))
            }
            Self::Conic(f, conic) => Some((
                Cow::Owned(conic.strand(f, range)?),
                Some(*conic),
                SetOff::default(),
            )),
            Self::Spline(strand, _) => Some((Cow::Borrowed(strand), None, SetOff::default())),
            Self::Offset(basis, reference, distance) => {
                let (strand, conic, off) = basis.core(range)?;
                let off = SetOff {
                    square: Some(*reference),
                    ..off.further(distance.abs())
                };
                Some((strand, conic, off))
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
        if let (Some(turn), Some([low, high])) = (self.period(), self.limits())
            && (range[0] < low || range[1] > high)
        {
            // Turn by turn, each inside the spline's own ends.
            let from = ((range[0] - low) / turn).floor() as i64;
            let to = ((range[1] - low) / turn).ceil() as i64;
            let mut best: Option<CurveFoot> = None;
            for k in from..to.min(from + 64) {
                let by = k as f64 * turn;
                let part = [(range[0] - by).max(low), (range[1] - by).min(high)];
                if part[0] >= part[1] {
                    continue;
                }
                let found = self.nearest(part, target, &mut pay as &mut dyn FnMut() -> bool)?;
                if best.is_none_or(|best| found.gap < best.gap) {
                    best = Some(CurveFoot {
                        t: found.t + by,
                        ..found
                    });
                }
            }
            return best;
        }
        let (strand, conic, off) = self.core(range)?;
        let own = |t: f64| own_parameter(&strand, conic, t);
        let stop = self.rounding(target);
        let found = strand.net().search(
            &Law::Own(target),
            off,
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
    conic.map_or(x, |conic| conic.of_strand(strand, x))
}

/// The way a spline goes at the parameter `t`, as a unit vector, from its first
/// two derivatives there, `d` and `bend`. A spline may slow to a stand, at an
/// end most of all, as one often does that a fit runs into a pole. What is left
/// of its derivative beside that place says where the curve goes for a
/// hundred-millionth of a millimetre and no farther, so there the way is the
/// one from a little before to a little after. `point` gives the spline's
/// point at a parameter between `low` and `high`, its ends.
pub fn heading(
    d: V,
    bend: V,
    [low, high]: [f64; 2],
    t: f64,
    point: impl Fn(f64) -> V,
) -> Option<V> {
    // At a distance s from a stand of any order the derivative is at most s
    // times the next one.
    if length(d) > 1e-5 * (high - low) * length(bend) {
        return unit_above_tiny(d);
    }
    let step = 1e-4 * (high - low);
    let ends = [(t - step).max(low), (t + step).min(high)];
    let [from, to] = ends.map(point);
    unit_above_tiny(sub(to, from)).or_else(|| unit_above_tiny(d))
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
            Surface::Charted(ChartedSurface::Spline(s)) => Net::read(s, dec).map(closed_net),
            Surface::Charted(ChartedSurface::Extruded(s)) => {
                let curve = CurveForm::of(s.curve(), dec)?.ok_or_else(no_parameters)?;
                Ok(Self::Extruded(curve, vector(s.direction(), dec)?))
            }
            Surface::Charted(ChartedSurface::Revolved(s)) => {
                let curve = CurveForm::of(s.curve(), dec)?.ok_or_else(no_parameters)?;
                let frame = about(place(s.origin(), dec)?, vector(s.axis(), dec)?)
                    .ok_or_else(no_direction)?;
                let part = match s.part() {
                    Some([low, high]) => Some([number(low, dec)?, number(high, dec)?]),
                    None => None,
                };
                Ok(Self::Revolved(curve, frame, part))
            }
            Surface::Charted(ChartedSurface::Offset(s)) => {
                let distance = number(s.distance(), dec)?;
                Ok(Self::of(s.basis(), dec)?.set_off(distance))
            }
        }
    }

    fn support(support: &SplineSupport, dec: &mut Decider) -> Result<Self, Refusal> {
        Net::read(support.carrier(), dec).map(closed_net)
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
            Self::Spline(net, turns) => net.jet(on_first([u, v], net, turns), Knot::Starts),
            Self::Extruded(curve, way) => {
                let [p, d, e] = curve.jet(u);
                Jet {
                    p: along(p, *way, v),
                    d: [d, *way],
                    dd: [e, [0.0; 3], [0.0; 3]],
                }
            }
            Self::Revolved(curve, f, _) => {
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
                let across = cross(du, dv);
                if let Some(normal) = shrunk_normal([u, v], basis.limits(), across, changes) {
                    return Jet {
                        p: along(jet.p, normal, *distance),
                        ..jet
                    };
                }
                let Some((normal, turns)) = turning(across, changes) else {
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
            Self::Spline(net, turns) => net.point(on_first(uv, net, turns)),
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
            Self::Round(_, Round::Plane) => [None; 2],
            Self::Spline(_, turns) => *turns,
            Self::Round(_, Round::Torus { tube, .. }) => {
                [Some(TAU), (*tube == Tube::Whole).then_some(TAU)]
            }
            Self::Round(..) => [Some(TAU), None],
            Self::Extruded(curve, _) => [curve.period(), None],
            Self::Revolved(curve, _, part) => {
                [Some(TAU), curve.period().filter(|_| part.is_none())]
            }
            Self::Offset(basis, _) => basis.periods(),
        }
    }

    /// The ends of each parameter that has them. For one that closes and repeats
    /// they are those of its first turn.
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
            Self::Spline(net, _) => net.domain().map(Some),
            Self::Extruded(curve, _) => [curve.limits(), None],
            Self::Revolved(curve, _, part) => [None, part.or_else(|| curve.limits())],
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
            Self::Spline(net, turns) => {
                on_turns(range, &net.breaks(axis), net.domain()[axis], turns[axis])
            }
            Self::Extruded(curve, _) if axis == 0 => curve.breaks(range),
            Self::Revolved(curve, ..) if axis == 1 => curve.breaks(range),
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
                (first, Some(turn)) => {
                    let low = first.map_or(0.0, |[low, _]| low);
                    [low, low + turn]
                }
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

    /// All of the parameters, where each repeats or has two ends.
    pub fn all(&self) -> Option<[[f64; 2]; 2]> {
        let (periods, limits) = (self.periods(), self.limits());
        let whole = |i: usize| match (periods[i], limits[i]) {
            (Some(period), first) => {
                let low = first.map_or(0.0, |[low, _]| low);
                Some([low, low + period])
            }
            (None, ends) => ends.filter(|ends| ends.iter().all(|end| end.is_finite())),
        };
        Some([whole(0)?, whole(1)?])
    }

    /// The parameters as far as they have ends, and a unit each way where they
    /// have none.
    pub fn limited(&self) -> [[f64; 2]; 2] {
        let (periods, limits) = (self.periods(), self.limits());
        [0, 1].map(|i| {
            let [low, high] = limits[i].unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
            match (periods[i], low.is_finite(), high.is_finite()) {
                (Some(period), true, _) => [low, low + period],
                (Some(period), ..) => [0.0, period],
                (None, true, true) => [low, high],
                (None, true, false) => [low, low + 1.0],
                (None, false, true) => [high - 1.0, high],
                (None, false, false) => [-1.0, 1.0],
            }
        })
    }

    /// All of the parameters of a surface without a border, but for so many
    /// millimetres: each side is one point or joined to the opposite one. A
    /// closed profile that meets the axis it is turned about gives two such
    /// surfaces, and `by` is a place of the one that is meant. Where it is not
    /// given the two have to be one and the same.
    pub fn closed(&self, near: f64, by: Option<Uv>) -> Option<[[f64; 2]; 2]> {
        let mut all = self.all()?;
        let sides = self.sides(near, all);
        if sides.as_flattened().contains(&SurfaceSide::Open) {
            return None;
        }
        for (axis, poles) in self.poles(near).into_iter().enumerate() {
            let Some(period) = self.periods()[axis] else {
                continue;
            };
            let at = by.map_or(all[axis][0] + 0.123 * period, |by| by[axis]);
            let beside = |up| next_pole(&poles, Some(period), at, up);
            let (Some(low), Some(high)) = (beside(false), beside(true)) else {
                continue;
            };
            let (low, high) = (low.at, high.at);
            all[axis] = [low, high];
            if by.is_none() && high - low < (1.0 - 1e-9) * period {
                let mut other = all;
                other[axis] = [high, low + period];
                let same = [0.25, 0.5, 0.75].into_iter().all(|share| {
                    let place = other.map(|[low, high]| low + share * (high - low));
                    let p = self.point(place);
                    self.nearest(all, p, None, || true).is_some_and(|foot| {
                        let v = foot.at.uv[axis];
                        foot.at.gap <= near && (low - 1e-9..=high + 1e-9).contains(&v)
                    })
                });
                if !same {
                    return None;
                }
            }
        }
        Some(all)
    }

    /// The values of each parameter at which the surface is one point, whatever
    /// the other one is, but for so many millimetres. For a parameter that
    /// repeats they are those of its first turn.
    pub fn poles(&self, near: f64) -> [Vec<Pole>; 2] {
        let mut out = self.limits().map(|ends| -> Vec<f64> {
            ends.into_iter()
                .flatten()
                .filter(|end| end.is_finite())
                .collect()
        });
        if let Core::Turned(curve, f) = self.core().0 {
            let mut places = on_axis(curve, f, near);
            // A part ends where the curve meets the axis: that is one place, and the
            // rest of the curve is none of it.
            if let (None, Some([low, high])) = (self.periods()[1], self.limits()[1]) {
                let room = 1e-6 * (high - low);
                places.retain(|t| (low + room..=high - room).contains(t));
            }
            out[1].extend(places);
        }
        let (across, limits, periods) = (self.limited(), self.limits(), self.periods());
        let mut axis = 0;
        out.map(|mut places| {
            let (own, other) = (axis, 1 - axis);
            axis += 1;
            let rows: Vec<f64> = self
                .breaks(other, across[other])
                .windows(2)
                .flat_map(|part| [part[0], 0.5 * (part[0] + part[1]), part[1]])
                .collect();
            let one = |at: f64| {
                let on = |t: &f64| {
                    let mut uv = [at; 2];
                    uv[other] = *t;
                    self.point(uv)
                };
                let first = on(&rows[0]);
                rows.iter().all(|t| length(sub(on(t), first)) <= near)
            };
            places.retain(|at| one(*at));
            places.sort_by(f64::total_cmp);
            let mut poles: Vec<Pole> = Vec::with_capacity(places.len());
            for at in places {
                // The search can find one touch twice.
                if poles
                    .last()
                    .is_some_and(|last| last.holds(at) || at - last.at <= 1e-9 * (1.0 + at.abs()))
                {
                    continue;
                }
                let mut uv = across.map(|[low, high]| 0.5 * (low + high));
                uv[own] = at;
                let rate = length(self.jet(uv).d[own]);
                let ends = match (periods[own], limits[own]) {
                    (Some(turn), _) => [at - 0.5 * turn, at + 0.5 * turn],
                    (None, Some(ends)) => ends,
                    (None, None) => [f64::NEG_INFINITY, f64::INFINITY],
                };
                // Where the surface leaves the point at once, a step that moves it
                // by a few times `near` is off the pole.
                let step = 4.0 * near / rate;
                let over = [-1.0, 1.0].map(|way| {
                    let held = |by: f64| (at + way * by).clamp(ends[0], ends[1]);
                    if !(step.is_finite() && one(held(step))) {
                        return at;
                    }
                    let (mut on, mut off) = (step, 2.0 * step);
                    while one(held(off)) {
                        if ends.contains(&held(off)) {
                            return held(off);
                        }
                        (on, off) = (off, 2.0 * off);
                    }
                    for _ in 0..40 {
                        let middle = 0.5 * (on + off);
                        if one(held(middle)) {
                            on = middle;
                        } else {
                            off = middle;
                        }
                    }
                    held(on)
                });
                poles.push(Pole { at, over });
            }
            // The last of a turn and the first of the next can be one touch.
            if let (Some(turn), [first, .., last]) = (periods[own], &*poles)
                && first.holds(last.at - turn)
            {
                poles.pop();
            }
            poles
        })
    }

    /// The side of a closed profile about a value: up to where it meets the axis it is
    /// turned about on either side, but for so many millimetres. It starts in the first
    /// turn. `None` where the profile does not go over its axis, and for any other surface.
    pub fn side(&self, near: f64, at: f64) -> Option<[f64; 2]> {
        let Self::Revolved(curve, _, None) = self else {
            return None;
        };
        let turn = curve.period()?;
        let [_, poles] = self.poles(near);
        let beside = |up| next_pole(&poles, Some(turn), at, up).map(|pole| pole.at);
        let (low, high) = (beside(false)?, beside(true)?);
        if high - low > (1.0 - 1e-9) * turn {
            return None;
        }
        let first = curve.limits().map_or(0.0, |[first, _]| first);
        let by = ((low - first) / turn + 1e-12).floor() * turn;
        Some([low - by, high - by])
    }

    /// The [side](Self::side) of a closed profile about a value, where the other one gives
    /// the same points once more.
    pub fn half(&self, near: f64, at: f64) -> Option<[f64; 2]> {
        let [low, high] = self.side(near, at)?;
        let Self::Revolved(curve, f, None) = self else {
            return None;
        };
        let turn = curve.period()?;
        let half = Self::Revolved(curve.clone(), *f, Some([low, high]));
        let all = half.all()?;
        [0.1, 0.25, 0.5, 0.75, 0.9]
            .into_iter()
            .all(|share| {
                let p = self.point([0.0, high + share * (low + turn - high)]);
                half.nearest(all, p, None, || true)
                    .is_some_and(|foot| foot.at.gap <= near)
            })
            .then_some([low, high])
    }

    /// Whether a place is where one parameter makes the surface one point, which
    /// `poles` says for each, and whether that is the high side of the parameter
    /// as `before`, the place before it, has it.
    pub fn at_pole(
        &self,
        poles: &[Vec<Pole>; 2],
        axis: usize,
        uv: Uv,
        before: Uv,
        near: f64,
    ) -> Option<bool> {
        poles[axis].iter().find_map(|pole| {
            let pole = pole.beside(uv[axis], self.periods()[axis]);
            let mut at = uv;
            at[axis] = pole.at;
            (pole.holds(uv[axis]) || length(sub(self.point(at), self.point(uv))) <= near)
                .then_some(before[axis] < pole.at)
        })
    }

    /// The foot of a point that steps from a place near it lead to. It is a
    /// nearest one only where the start is near enough. `None` once `pay` is.
    pub fn foot_from(&self, start: Uv, target: V, mut pay: impl FnMut() -> bool) -> Option<Climb> {
        // A parameter that repeats has all its places within half a turn of the start.
        // Beside a pole one step along it is many turns, and an angle of a thousand
        // million turns no longer says which place it is.
        let (periods, limits) = (self.periods(), self.limits());
        climb(
            |uv| pay().then(|| self.jet(uv)),
            target,
            start,
            [0, 1].map(|i| match periods[i] {
                Some(period) => Some([-0.5, 0.5].map(|half| start[i] + half * period)),
                None => limits[i],
            }),
            periods.map(|period| period.is_some()),
            self.rounding(target),
        )
    }

    fn core(&self) -> (Core<'_>, f64) {
        match self {
            Self::Round(f, round) => (Core::Round(f, round), 0.0),
            Self::Spline(net, _) => (Core::Net(net), 0.0),
            Self::Extruded(curve, way) => (Core::Swept(curve, *way), 0.0),
            Self::Revolved(curve, f, _) => (Core::Turned(curve, f), 0.0),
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

    /// A place on the turn of each repeating parameter that is beside another place.
    fn beside(&self, mut uv: Uv, near: Uv) -> Uv {
        for (axis, period) in self.periods().into_iter().enumerate() {
            if let Some(period) = period {
                uv[axis] += ((near[axis] - uv[axis]) / period).round() * period;
            }
        }
        uv
    }

    /// Where steps lead from a place that is near the nearest already. None about it
    /// is nearer, and [`Self::nearest`] says whether one is elsewhere. A surface that
    /// a formula has the nearest place for gives that, on the turn beside the one
    /// given. `None` once `pay` is.
    pub fn nearest_by(&self, place: Uv, target: V, pay: impl FnMut() -> bool) -> Option<Climb> {
        let stop = self.rounding(target);
        if let (Core::Round(f, round), 0.0) = self.core() {
            let uv = self.beside(round.foot(f.local(target), stop, place[0]), place);
            let jet = self.jet(uv);
            return Some(Climb {
                uv,
                p: jet.p,
                d: jet.d,
                gap: length(sub(jet.p, target)),
                settled: true,
            });
        }
        self.foot_from(place, target, pay)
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
        let periods = self.periods();
        let mut steps = |start: Uv| self.nearest_by(start, target, &mut pay);
        let best = match seed {
            Some(seed) if !matches!(core, Core::Round(..)) || off > 0.0 => Some(steps(seed)?),
            _ => None,
        };
        let found = match core {
            Core::Round(f, round) => {
                let near = seed.unwrap_or_default();
                let at = if off > 0.0 {
                    steps(round.foot(f.local(target), stop, near[0]))?
                } else {
                    steps(near)?
                };
                let at = match best {
                    Some(best) if best.gap <= at.gap => best,
                    _ => at,
                };
                Nearest { at, short: 0.0 }
            }
            Core::Net(net) => net.search(
                &Law::Own(target),
                SetOff::default().further(off),
                // One that reaches over a joint is looked for on the whole turn.
                [0, 1].map(|i| {
                    let own = net.domain()[i];
                    let over = region[i][0] < own[0] || region[i][1] > own[1];
                    if periods[i].is_some() && over {
                        own
                    } else {
                        region[i]
                    }
                }),
                best.map(|at| (at, None)),
                stop.max(1e-9),
                |uv, _| steps(uv).map(|at| Some((at, None))),
            )?,
            Core::Swept(curve, way) => {
                let (strand, conic, inner) = curve.core(region[0])?;
                let law = Law::Swept(target, unit(way)?);
                strand.net().search(
                    &law,
                    inner.further(off),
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
                let part = self.limits()[1].filter(|_| curve.period().is_some());
                let range = part.map_or(region[1], |[low, high]| {
                    let held = [region[1][0].max(low), region[1][1].min(high)];
                    if held[0] < held[1] { held } else { [low, high] }
                });
                let (strand, conic, inner) = curve.core(range)?;
                let l = f.local(target);
                let law = Law::Turned(*f, [l[0].hypot(l[1]), l[2]]);
                // A part of a spline that repeats can go over its joint: each turn of
                // the part is looked at by itself.
                let [low, high] = strand.domain();
                let runs = match (part, conic, curve.period()) {
                    (Some(_), None, Some(turn)) => {
                        let first = ((range[0] - low) / turn).floor() as i64;
                        let last = ((range[1] - low) / turn).ceil() as i64;
                        (first..last)
                            .map(|k| k as f64 * turn)
                            .map(|by| ([(range[0] - by).max(low), (range[1] - by).min(high)], by))
                            .filter(|([from, to], _)| from < to)
                            .collect()
                    }
                    _ => vec![([low, high], 0.0)],
                };
                let mut found: Option<Nearest> = None;
                for (run, by) in runs {
                    let best = found.as_ref().map(|found| found.at).or(best);
                    let short = found.map_or(0.0, |found| found.short);
                    let mut next = strand.net().search(
                        &law,
                        inner.further(off),
                        [run, [0.0, 1.0]],
                        best.map(|at| (at, None)),
                        stop.max(1e-9),
                        |uv, _| {
                            let v = own_parameter(&strand, conic, uv[0]) + by;
                            let own = f.local(curve.point(v));
                            let u = libm::atan2(l[1], l[0]) - libm::atan2(own[1], own[0]);
                            steps([u, v]).map(|at| Some((at, None)))
                        },
                    )?;
                    next.short = next.short.max(short);
                    found = Some(next);
                }
                found?
            }
        };
        let mut found = found;
        let near = seed.unwrap_or_else(|| region.map(|[low, high]| 0.5 * (low + high)));
        found.at.uv = self.beside(found.at.uv, near);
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
