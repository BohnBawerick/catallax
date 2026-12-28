//! Distances to a whole plane, cylinder, cone, sphere or torus, and the charts
//! of faces.
//!
//! These surfaces turn about an axis, so their distance from a place depends on
//! two numbers only: how far the place is from the axis and how high along it.
//! A piece gives bounds of both at its controls. The first is a convex function
//! of the place, so its greatest value is at a control, and it is no less than
//! any straight measure across the axis. Each distance below is a sum of such
//! terms, and its bound differs from the truth by the square of the piece's
//! size.
//!
//! A piece that turns about a parallel axis itself, such as the rim of a pin in
//! a bore, gives both numbers from its own radii. Then the bound is exact however
//! large the piece is, and round parts on one axis need no search round it.

use super::cell::{
    Axis, Cell, F3, P3, cross, dot, fdot, length, middle, minus, plus, point, read, root, size,
    span, times, unit, vector, work,
};
use catallax_numbers::{Decider, Interval};
use catallax_shapes::{Point3, SplineSupport, Surface, Vector3};
use std::f64::consts::{PI, TAU};

/// Axes and an origin. A chart may use axes of any length.
#[derive(Clone)]
pub(super) struct Frame {
    pub(super) at: P3,
    pub(super) axes: [P3; 3],
}

impl Frame {
    pub(super) fn new(
        at: &Point3,
        axis: &Vector3,
        reference: &Vector3,
        dec: &mut Decider,
    ) -> Option<Self> {
        let up = unit(&vector(axis, dec))?;
        let first = unit(&vector(reference, dec))?;
        Some(Self {
            at: super::cell::place(at, dec),
            axes: [first, cross(&up, &first), up],
        })
    }

    /// A frame about an axis through a place.
    pub(super) fn about(at: P3, up: P3) -> Option<Self> {
        let least = (0..3)
            .min_by(|&i, &j| up[i].mid().abs().total_cmp(&up[j].mid().abs()))
            .expect("three axes");
        let axis = std::array::from_fn(|i| point(if i == least { 1.0 } else { 0.0 }));
        let first = unit(&cross(&up, &axis))?;
        Some(Self {
            at,
            axes: [first, cross(&up, &first), up],
        })
    }

    pub(super) fn local(&self, p: &P3) -> P3 {
        self.turned(&minus(p, &self.at))
    }
    fn turned(&self, v: &P3) -> P3 {
        self.axes.each_ref().map(|axis| dot(axis, v))
    }
    /// The place with these coordinates.
    pub(super) fn world(&self, p: [Interval; 3]) -> P3 {
        let mut at = self.at;
        for (axis, x) in self.axes.iter().zip(p) {
            at = plus(&at, &times(axis, x));
        }
        at
    }
}

#[derive(Clone, Copy)]
pub(super) enum Shape {
    Plane,
    Cylinder(Interval),
    /// The slope, and the length of a step of one along the axis.
    Cone(Interval, Interval),
    Sphere(Interval),
    Torus(Interval, Interval),
}

/// A plane or a round surface as a whole, or a face's chart.
#[derive(Clone)]
pub(super) struct Carrier {
    pub(super) frame: Frame,
    pub(super) shape: Shape,
}

pub(super) type Range = [f64; 2];

/// Bounds at a piece's controls: at least and at most how far from the axis,
/// and how high. A place of the piece mixes them as it mixes the controls.
struct Reach {
    low: Vec<Interval>,
    high: Vec<Interval>,
    up: Vec<Interval>,
}

fn least(values: impl Iterator<Item = Interval>) -> f64 {
    values.fold(f64::INFINITY, |m, x| m.min(x.lo()))
}
fn most(values: impl Iterator<Item = Interval>) -> f64 {
    values.fold(f64::NEG_INFINITY, |m, x| m.max(x.hi()))
}

/// A direction across the axis as plain numbers no longer than one.
fn across(x: f64, y: f64) -> Option<[Interval; 2]> {
    let far = x.hypot(y);
    (far > 0.0).then(|| [x, y].map(|v| point(v / far * (1.0 - 4.0 * f64::EPSILON))))
}

/// The angles of a box that does not hold the origin, or the whole turn.
fn angles(x: Interval, y: Interval) -> Range {
    if x.contains_zero() && y.contains_zero() || !x.is_finite() || !y.is_finite() {
        return [-PI, PI];
    }
    let from = y.mid().atan2(x.mid());
    // The turn from the middle stays under half a turn for a convex box.
    let (s, c) = from.sin_cos();
    let mut range = [0.0_f64; 2];
    for x in [x.lo(), x.hi()] {
        for y in [y.lo(), y.hi()] {
            let turn = (y * c - x * s).atan2(x * c + y * s);
            range = [range[0].min(turn), range[1].max(turn)];
        }
    }
    [from + range[0] - MARGIN, from + range[1] + MARGIN]
}

/// More than the error of one angle worked out in machine numbers.
const MARGIN: f64 = 4e-15;

/// The range of the cosine over a range of angles.
fn cosine([lo, hi]: Range) -> Interval {
    if hi - lo >= TAU {
        return span(-1.0, 1.0);
    }
    let (a, b) = (lo.cos(), hi.cos());
    let (mut low, mut high) = (a.min(b) - MARGIN, a.max(b) + MARGIN);
    if (lo / TAU).ceil() * TAU <= hi {
        high = 1.0;
    }
    if ((lo - PI) / TAU).ceil() * TAU + PI <= hi {
        low = -1.0;
    }
    span(low.max(-1.0), high.min(1.0))
}
fn sine([lo, hi]: Range) -> Interval {
    cosine([lo - PI / 2.0 - MARGIN, hi - PI / 2.0 + MARGIN])
}

impl Carrier {
    /// The surface where it has a distance in closed form.
    pub(super) fn of(surface: &Surface, dec: &mut Decider) -> Option<Self> {
        let (frame, shape) = match surface {
            Surface::Plane(s) => (
                Frame::new(&s.origin, &s.normal, &s.ref_dir, dec)?,
                Shape::Plane,
            ),
            Surface::Cylinder(s) => (
                Frame::new(&s.origin, &s.axis, &s.ref_dir, dec)?,
                Shape::Cylinder(root(read(&s.radius_sq, dec))),
            ),
            Surface::Cone(s) => {
                let slope = read(&s.slope, dec);
                (
                    Frame::new(&s.apex, &s.axis, &s.ref_dir, dec)?,
                    Shape::Cone(slope, root(point(1.0) + slope.square())),
                )
            }
            Surface::Sphere(s) => (
                Frame::new(&s.center, &s.axis, &s.ref_dir, dec)?,
                Shape::Sphere(read(&s.radius, dec)),
            ),
            Surface::Torus(s) => (
                Frame::new(&s.center, &s.axis, &s.ref_dir, dec)?,
                Shape::Torus(read(&s.major, dec), read(&s.minor, dec)),
            ),
            _ => return None,
        };
        Some(Self { frame, shape })
    }

    /// The chart that places a face's boundary: the surface itself, or two
    /// straight measures of a wall and of an elliptic cylinder.
    pub(super) fn chart(surface: &Surface, dec: &mut Decider) -> Option<Self> {
        match surface {
            Surface::BSpline(SplineSupport::BezierExtrusion(wall)) => {
                let inverse = |v: P3| {
                    let square = dot(&v, &v);
                    (square.lo() > 0.0).then(|| v.map(|x| x / square))
                };
                let chord = inverse(vector(wall.chord(), dec))?;
                let up = inverse(vector(wall.direction(), dec))?;
                Some(Self {
                    frame: Frame {
                        at: super::cell::place(&wall.controls()[0], dec),
                        axes: [chord, up, cross(&chord, &up)],
                    },
                    shape: Shape::Plane,
                })
            }
            Surface::EllipticCylinder(s) => {
                let mut frame = Frame::new(&s.origin, &s.axis, &s.major_dir, dec)?;
                let [a, b] = [&s.major_sq, &s.minor_sq].map(|x| root(read(x, dec)));
                if a.lo() <= 0.0 || b.lo() <= 0.0 {
                    return None;
                }
                frame.axes[0] = frame.axes[0].map(|x| x / a);
                frame.axes[1] = frame.axes[1].map(|x| x / b);
                Some(Self {
                    frame,
                    shape: Shape::Cylinder(point(1.0)),
                })
            }
            _ => Self::of(surface, dec),
        }
    }

    pub(super) fn is_plane(&self) -> bool {
        matches!(self.shape, Shape::Plane)
    }

    pub(super) fn is_ring(&self) -> bool {
        matches!(self.shape, Shape::Torus(..))
    }

    /// Which chart coordinates come round again after a whole turn.
    pub(super) fn periodic(&self) -> [bool; 2] {
        match self.shape {
            Shape::Plane => [false, false],
            Shape::Torus(..) => [true, true],
            _ => [true, false],
        }
    }

    fn reaches(&self, cell: &Cell) -> Vec<Reach> {
        let local: Vec<P3> = cell.hull().iter().map(|p| self.frame.local(p)).collect();
        let centre = local
            .iter()
            .fold([0.0; 2], |s, p| [s[0] + p[0].mid(), s[1] + p[1].mid()]);
        let up: Vec<Interval> = local.iter().map(|p| p[2]).collect();
        let high: Vec<Interval> = local
            .iter()
            .map(|p| root(p[0].square() + p[1].square()))
            .collect();
        let low = match across(centre[0], centre[1]) {
            Some([x, y]) => local.iter().map(|p| p[0] * x + p[1] * y).collect(),
            None => vec![point(0.0); local.len()],
        };
        let mut out = vec![Reach { low, high, up }];
        if let Some(net) = cell.net()
            && let Some(axis) = &net.round
        {
            out.extend(self.turning(axis, &net.meridian()));
        }
        out
    }

    /// The bounds of a piece that turns about an axis along this one, from the
    /// controls at one turn.
    fn turning(&self, axis: &Axis, meridian: &[P3]) -> Vec<Reach> {
        // How far the two ways part over a step of one.
        let part = length(&cross(&axis.way, &self.frame.axes[2]));
        if part.hi().is_nan() || part.hi() > 1e-9 {
            return Vec::new();
        }
        let part = span(-part.hi(), part.hi());
        let mut rows = Vec::with_capacity(meridian.len());
        for p in meridian {
            let from = minus(p, &axis.at);
            let high = dot(&from, &axis.way);
            let foot = self.frame.local(&plus(&axis.at, &times(&axis.way, high)));
            let out = length(&minus(&from, &times(&axis.way, high)));
            rows.push((out, foot));
        }
        let mid = rows
            .iter()
            .fold([0.0; 2], |s, (_, f)| [s[0] + f[0].mid(), s[1] + f[1].mid()]);
        let way = across(mid[0], mid[1]);
        let up: Vec<Interval> = rows
            .iter()
            .map(|(out, foot)| foot[2] + *out * part)
            .collect();
        let gap = |foot: &P3| root(foot[0].square() + foot[1].square());
        let high: Vec<Interval> = rows
            .iter()
            .map(|(out, foot)| *out + gap(foot) + *out * part)
            .collect();
        let inner = rows
            .iter()
            .map(|(out, foot)| *out - gap(foot) + *out * part)
            .collect();
        let mut found = vec![Reach {
            low: inner,
            high: high.clone(),
            up: up.clone(),
        }];
        if let Some([x, y]) = way {
            let low = rows
                .iter()
                .map(|(out, foot)| foot[0] * x + foot[1] * y - *out + *out * part)
                .collect();
            found.push(Reach { low, high, up });
        }
        found
    }

    /// A number no greater than the distance from a piece to the surface.
    pub(super) fn apart(&self, cell: &Cell) -> f64 {
        let mut best = 0.0_f64;
        if let (Shape::Sphere(radius), Some(net)) = (self.shape, cell.net())
            && let Some(ball) = &net.ball
        {
            // Two whole spheres.
            let way = length(&minus(&ball.0, &self.frame.at));
            for gap in [
                way - radius - ball.1,
                radius - way - ball.1,
                ball.1 - way - radius,
            ] {
                best = best.max(gap.lo());
            }
        }
        for reach in self.reaches(cell) {
            best = best.max(self.clear(&reach));
        }
        if let (Shape::Plane, Some(net)) = (self.shape, cell.net())
            && let Some(axis) = &net.round
        {
            best = best.max(self.rings(axis, &net.meridian()));
        }
        if best.is_finite() { best } else { 0.0 }
    }

    /// A number no greater than the distance from a plane to the whole rings
    /// that the controls at one turn make about an axis. A ring reaches its
    /// radius times the sine of the angle between the axis and the normal to
    /// either side of its centre.
    fn rings(&self, axis: &Axis, meridian: &[P3]) -> f64 {
        let [low, high] = self.ringed(axis, meridian);
        low.max(-high)
    }

    /// The heights of those rings over the plane.
    fn ringed(&self, axis: &Axis, meridian: &[P3]) -> Range {
        let lean = length(&cross(&axis.way, &self.frame.axes[2]));
        let (mut low, mut high) = (f64::INFINITY, f64::NEG_INFINITY);
        for p in meridian {
            let from = minus(p, &axis.at);
            let up = dot(&from, &axis.way);
            let centre = plus(&axis.at, &times(&axis.way, up));
            let out = length(&minus(&from, &times(&axis.way, up))) * lean;
            let at = self.frame.local(&centre)[2];
            low = low.min((at - out).lo());
            high = high.max((at + out).hi());
        }
        [low, high]
    }

    /// Bounds of the distance of a piece's places to the surface, with a sign
    /// for the side: positive away from the axis or the centre. The first bounds
    /// come from the hull. They miss the truth by the square of the piece's size,
    /// so a piece that nearly lies on the surface gets a second pair, from the
    /// surface's equation written out over the piece ([`Self::written`]).
    pub(super) fn heights(&self, cell: &Cell) -> Range {
        work(cell.mid().len() + 4);
        let mut held: Range = [f64::NEG_INFINITY, f64::INFINITY];
        let meet = |held: &mut Range, [lo, hi]: Range| {
            *held = [held[0].max(lo), held[1].min(hi)];
        };
        for reach in self.reaches(cell) {
            meet(&mut held, self.band(&reach));
        }
        let Some(net) = cell.net() else {
            return held;
        };
        if let (Shape::Sphere(radius), Some(ball)) = (self.shape, &net.ball) {
            let way = length(&minus(&ball.0, &self.frame.at));
            meet(
                &mut held,
                [
                    (size(way - ball.1) - radius).lo(),
                    (way + ball.1 - radius).hi(),
                ],
            );
        }
        if self.is_plane() {
            if let Some(axis) = &net.round {
                meet(&mut held, self.ringed(axis, &net.meridian()));
            }
        } else if held[1] - held[0] > 1e-9
            && let Some(range) = self.written(net)
        {
            meet(&mut held, [range.lo(), range.hi()]);
        }
        held
    }

    /// The signed distances that go with bounds at the controls.
    fn band(&self, reach: &Reach) -> Range {
        let Reach { low, high, up } = reach;
        let n = low.len();
        match self.shape {
            Shape::Plane => [least(up.iter().copied()), most(up.iter().copied())],
            Shape::Cylinder(radius) => [
                (point(least(low.iter().copied())) - radius).lo(),
                (point(most(high.iter().copied())) - radius).hi(),
            ],
            Shape::Cone(slope, step) => [
                least((0..n).map(|i| (low[i] - slope * up[i]) / step)),
                most((0..n).map(|i| (high[i] - slope * up[i]) / step)),
            ],
            Shape::Sphere(radius) => {
                let out = high.iter().map(|x| x.mid()).sum::<f64>().max(0.0);
                let rise = up.iter().map(|x| x.mid()).sum::<f64>();
                let from = across(out, rise).map_or(0.0, |[c, s]| {
                    least((0..n).map(|i| low[i] * c + up[i] * s)).max(0.0)
                });
                let far = most((0..n).map(|i| root(high[i].square() + up[i].square())));
                [(point(from) - radius).lo(), (point(far) - radius).hi()]
            }
            Shape::Torus(major, minor) => {
                let out =
                    (0..n).map(|i| (low[i].mid().max(0.0) + high[i].mid()) / 2.0 - major.mid());
                let rise = up.iter().map(|x| x.mid()).sum::<f64>();
                let from = across(out.sum(), rise).map_or(0.0, |[c, s]| {
                    let from = if c.lo() >= 0.0 { low } else { high };
                    least((0..n).map(|i| (from[i] - major) * c + up[i] * s)).max(0.0)
                });
                let far = most((0..n).map(|i| {
                    let out = size(low[i] - major).hi().max(size(high[i] - major).hi());
                    root(point(out).square() + up[i].square())
                }));
                [(point(from) - minor).lo(), (point(far) - minor).hi()]
            }
        }
    }

    /// The signed distances of a piece from the surface's own equation.
    ///
    /// The equation is the distance times a factor that is positive near the
    /// surface: for a cylinder the squared way from the axis less the squared
    /// radius, which is the distance times the sum of the two lengths. Over the
    /// piece it is a polynomial over the squared weight, and where the piece lies
    /// near the surface everything but the distance cancels in its controls.
    fn written(&self, net: &super::cell::Net) -> Option<Interval> {
        let [px, py, pz, w] = net.polys();
        let from = [px, py, pz];
        let local = |axis: &P3| {
            (0..3)
                .map(|k| from[k].minus(&w.by(self.frame.at[k])).by(axis[k]))
                .reduce(|a, b| a.plus(&b))
                .expect("three coordinates")
        };
        let [x, y, z] = self.frame.axes.each_ref().map(local);
        let ww = w.times(&w);
        let across = x.times(&x).plus(&y.times(&y));
        let positive = |x: Interval| (x.lo() > 0.0).then_some(x);
        match self.shape {
            Shape::Plane => None,
            Shape::Cylinder(radius) => {
                let out = root(across.over(&ww)?);
                let value = across.minus(&ww.by(radius.square())).over(&ww)?;
                Some(value / positive(out + radius)?)
            }
            Shape::Cone(slope, step) => {
                let (out, up) = (root(across.over(&ww)?), z.over(&w)?);
                let value = across.minus(&z.times(&z).by(slope.square())).over(&ww)?;
                Some(value / positive((out + slope * up) * step)?)
            }
            Shape::Sphere(radius) => {
                let all = across.plus(&z.times(&z));
                let far = root(all.over(&ww)?);
                let value = all.minus(&ww.by(radius.square())).over(&ww)?;
                Some(value / positive(far + radius)?)
            }
            Shape::Torus(major, minor) => {
                let (out, up) = (root(across.over(&ww)?), z.over(&w)?);
                let near = root((out - major).square() + up.square());
                let far = (out + major).square() + up.square();
                let less = major.square() - minor.square();
                let sum = across.plus(&z.times(&z)).plus(&ww.by(less));
                let four = point(4.0) * major.square();
                let value = sum
                    .times(&sum)
                    .minus(&across.times(&ww).by(four))
                    .over(&ww.times(&ww))?;
                Some(value / positive((near + minor) * (far - minor.square()))?)
            }
        }
    }

    /// The least radius of the surface near a piece of it or beside it. A step
    /// far shorter than that along the normal changes the distance by its length.
    pub(super) fn bend(&self, cell: &Cell) -> f64 {
        match self.shape {
            Shape::Plane => f64::INFINITY,
            Shape::Cylinder(radius) | Shape::Sphere(radius) => radius.lo(),
            Shape::Cone(..) => self
                .reaches(cell)
                .iter()
                .map(|reach| least(reach.low.iter().copied()))
                .fold(0.0, f64::max),
            Shape::Torus(major, minor) => minor.lo().min((major - minor).lo()),
        }
    }

    /// The places of a flat chart that hold a piece, as corners of a polygon.
    pub(super) fn flat(&self, cell: &Cell) -> Option<Vec<[Interval; 2]>> {
        self.is_plane().then(|| {
            let local = cell.hull().iter().map(|p| self.frame.local(p));
            local.map(|[x, y, _]| [x, y]).collect()
        })
    }

    fn clear(&self, reach: &Reach) -> f64 {
        let Reach { low, high, up } = reach;
        let n = low.len();
        match self.shape {
            Shape::Plane => least(up.iter().copied()).max(-most(up.iter().copied())),
            Shape::Cylinder(radius) => {
                let outside = (point(least(low.iter().copied())) - radius).lo();
                outside.max((radius - point(most(high.iter().copied()))).lo())
            }
            Shape::Cone(slope, step) => {
                let outside = least((0..n).map(|i| low[i] - slope * up[i]));
                let inside = least((0..n).map(|i| slope * up[i] - high[i]));
                let gap = outside.max(inside);
                if gap > 0.0 {
                    (point(gap) / step).lo()
                } else {
                    0.0
                }
            }
            Shape::Sphere(radius) => {
                let out = high.iter().map(|x| x.mid()).sum::<f64>().max(0.0);
                let rise = up.iter().map(|x| x.mid()).sum::<f64>();
                let outside = across(out, rise).map_or(0.0, |[c, s]| {
                    (point(least((0..n).map(|i| low[i] * c + up[i] * s))) - radius).lo()
                });
                let far = most((0..n).map(|i| root(high[i].square() + up[i].square())));
                outside.max((radius - point(far)).lo())
            }
            Shape::Torus(major, minor) => {
                let out =
                    (0..n).map(|i| (low[i].mid().max(0.0) + high[i].mid()) / 2.0 - major.mid());
                let rise = up.iter().map(|x| x.mid()).sum::<f64>();
                let outside = across(out.sum(), rise).map_or(0.0, |[c, s]| {
                    let from = if c.lo() >= 0.0 { low } else { high };
                    (point(least((0..n).map(|i| (from[i] - major) * c + up[i] * s))) - minor).lo()
                });
                let far = most((0..n).map(|i| {
                    let out = size(low[i] - major).hi().max(size(high[i] - major).hi());
                    root(point(out).square() + up[i].square())
                }));
                outside.max((minor - point(far)).lo())
            }
        }
    }

    /// The distance from a place to the surface, and to its nearest place there.
    pub(super) fn distance(&self, p: &P3) -> Interval {
        size(self.side(p))
    }

    /// Whether a piece has places surely on both sides of the surface. A piece is
    /// all of one, so it goes through.
    pub(super) fn is_crossed(&self, cell: &Cell) -> bool {
        let sides: Vec<Interval> = cell.corners().iter().map(|p| self.side(p)).collect();
        sides.iter().any(|x| x.lo() > 0.0) && sides.iter().any(|x| x.hi() < 0.0)
    }

    /// The distance with a sign for the side.
    fn side(&self, p: &P3) -> Interval {
        let [x, y, z] = self.frame.local(p);
        let out = root(x.square() + y.square());
        match self.shape {
            Shape::Plane => z,
            Shape::Cylinder(radius) => out - radius,
            Shape::Cone(slope, step) => (out - slope * z) / step,
            Shape::Sphere(radius) => root(out.square() + z.square()) - radius,
            Shape::Torus(major, minor) => root((out - major).square() + z.square()) - minor,
        }
    }

    /// The same distance in plain numbers.
    pub(super) fn near(&self, p: &F3) -> f64 {
        let from: F3 = std::array::from_fn(|k| p[k] - self.frame.at[k].mid());
        let [x, y, z] = self
            .frame
            .axes
            .each_ref()
            .map(|axis| fdot(&middle(axis), &from));
        let out = x.hypot(y);
        match self.shape {
            Shape::Plane => z,
            Shape::Cylinder(radius) => out - radius.mid(),
            Shape::Cone(slope, step) => (out - slope.mid() * z) / step.mid(),
            Shape::Sphere(radius) => out.hypot(z) - radius.mid(),
            Shape::Torus(major, minor) => (out - major.mid()).hypot(z) - minor.mid(),
        }
    }

    /// Where the nearest places of the surface to a piece lie in its chart. A
    /// piece of the surface itself gives its own place.
    pub(super) fn cover(&self, cell: &Cell) -> [Range; 2] {
        let local: Vec<P3> = cell.hull().iter().map(|p| self.frame.local(p)).collect();
        let along = |k: usize| {
            [
                least(local.iter().map(|p| p[k])),
                most(local.iter().map(|p| p[k])),
            ]
        };
        if self.is_plane() {
            return [along(0), along(1)];
        }
        let centre = local
            .iter()
            .fold([0.0; 2], |s, p| [s[0] + p[0].mid(), s[1] + p[1].mid()]);
        let from = centre[1].atan2(centre[0]);
        let (s, c) = from.sin_cos();
        let mut turn = Some([0.0_f64; 2]);
        for p in &local {
            let (x, y) = (
                p[0] * point(c) + p[1] * point(s),
                p[1] * point(c) - p[0] * point(s),
            );
            if x.lo().is_nan() || x.lo() <= 0.0 {
                turn = None;
                break;
            }
            let [lo, hi] = angles(x, y);
            turn = turn.map(|t| [t[0].min(lo), t[1].max(hi)]);
        }
        let turn = turn.map_or([-PI, PI], |[lo, hi]| {
            [from + lo - MARGIN, from + hi + MARGIN]
        });
        let mut up: Option<Range> = None;
        for reach in self.reaches(cell) {
            let found = self.height(&reach);
            up = Some(match up {
                None => found,
                // Both hold; the narrower is kept, since turned ones may not
                // name the same turn.
                Some(old) if found[1] - found[0] < old[1] - old[0] => found,
                Some(old) => old,
            });
        }
        [turn, up.unwrap_or([f64::NEG_INFINITY, f64::INFINITY])]
    }

    fn height(&self, reach: &Reach) -> Range {
        let Reach { low, high, up } = reach;
        let n = low.len();
        let rise = || span(least(up.iter().copied()), most(up.iter().copied()));
        let out = || {
            let far = most(high.iter().copied());
            span(least(low.iter().copied()).max(0.0).min(far), far)
        };
        match self.shape {
            Shape::Plane | Shape::Cylinder(_) => {
                let rise = rise();
                [rise.lo(), rise.hi()]
            }
            Shape::Cone(slope, step) => {
                let square = step.square();
                [
                    (point(least((0..n).map(|i| up[i] + slope * low[i]))) / square).lo(),
                    (point(most((0..n).map(|i| up[i] + slope * high[i]))) / square).hi(),
                ]
            }
            Shape::Sphere(_) => {
                let [lo, hi] = angles(out(), rise());
                [lo.max(-PI / 2.0 - MARGIN), hi.min(PI / 2.0 + MARGIN)]
            }
            Shape::Torus(major, _) => angles(out() - major, rise()),
        }
    }

    /// The width in the chart of a rim that rounding may hide, and its width in
    /// space, for a face with these edges.
    pub(super) fn rim(&self, edges: &[Cell]) -> ([f64; 2], f64) {
        // More than two angles of one rim may differ by.
        const THIN: f64 = 3e-14;
        let mut size = self
            .frame
            .at
            .iter()
            .fold(0.0_f64, |m, x| m.max(size(*x).hi()));
        let mut out = 0.0_f64;
        for p in edges.iter().flat_map(|cell| cell.hull()) {
            for x in p {
                size = size.max(x.hi().abs()).max(x.lo().abs());
            }
            let [x, y, _] = self.frame.local(p);
            out = out.max(root(x.square() + y.square()).hi());
        }
        let step = THIN * size;
        match self.shape {
            Shape::Plane => {
                let along = |k: usize| step * length(&self.frame.axes[k]).hi();
                ([along(0), along(1)], 2.0 * step)
            }
            Shape::Cylinder(_) => {
                // An elliptic cylinder's chart has its axes for units.
                let unit = length(&self.frame.axes[0])
                    .lo()
                    .min(length(&self.frame.axes[1]).lo());
                ([THIN, step], step + THIN * out / unit)
            }
            Shape::Cone(_, long) => ([THIN, step], step * long.hi() + THIN * out),
            Shape::Sphere(radius) => ([THIN; 2], 2.0 * THIN * radius.hi()),
            Shape::Torus(major, minor) => ([THIN; 2], 2.0 * THIN * (major + minor).hi()),
        }
    }

    /// A box of the directions square to the surface over part of its chart.
    pub(super) fn normals(&self, [turn, up]: &[Range; 2]) -> P3 {
        let (x, y) = (cosine(*turn), sine(*turn));
        let local = match self.shape {
            Shape::Plane => [point(0.0), point(0.0), point(1.0)],
            Shape::Cylinder(_) => [x, y, point(0.0)],
            Shape::Cone(slope, _) => [x, y, -slope],
            Shape::Sphere(_) | Shape::Torus(..) => {
                let out = cosine(*up);
                [x * out, y * out, sine(*up)]
            }
        };
        let mut way = [point(0.0); 3];
        for (axis, by) in self.frame.axes.iter().zip(local) {
            way = plus(&way, &times(axis, by));
        }
        way
    }
}
