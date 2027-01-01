//! Surfaces and curves of the shared binary64 forms, as a boundary takes them.

use super::{Carrier, Path, Way};
use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::vector::{V, add, along, cross, dot, length, scaled, sub, unit};
use catallax_shapes::binary64::{
    Conic, Frame, Jet, Knot, Net, Round, Strand, SurfaceForm, Tube, Uv, climb,
};
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use std::sync::Arc;

/// A plane, a round surface or an elliptic cylinder.
#[derive(Clone, Copy, Debug)]
pub struct RoundSkin {
    /// Where it stands.
    pub frame: Frame,
    /// What it is.
    pub round: Round,
}

/// A whole turn, in quarters.
fn turn() -> Way {
    Way {
        limits: Some([0.0, TAU]),
        closes: true,
        points: Vec::new(),
        breaks: vec![FRAC_PI_2, PI, PI + FRAC_PI_2],
    }
}

impl Carrier for RoundSkin {
    fn ways(&self) -> [Way; 2] {
        let between = |end: f64| Way {
            limits: Some([-end, end]),
            closes: false,
            points: vec![-end, end],
            breaks: vec![-FRAC_PI_2, 0.0, FRAC_PI_2],
        };
        match self.round {
            Round::Plane => Default::default(),
            Round::Cylinder(_) | Round::EllipticCylinder(_) => [turn(), Way::default()],
            Round::Cone { r, slope } => {
                let tip = -r / slope;
                let points = if tip.is_finite() {
                    vec![tip]
                } else {
                    Vec::new()
                };
                [
                    turn(),
                    Way {
                        points,
                        ..Way::default()
                    },
                ]
            }
            Round::Sphere(_) => [turn(), between(FRAC_PI_2)],
            // The outside of a ring that reaches its own axis ends there.
            Round::Torus { major, minor, tube } if tube == Tube::Outer && minor.abs() >= major => {
                [turn(), between((-major / minor.abs()).acos())]
            }
            Round::Torus { .. } => [turn(), turn()],
        }
    }
    fn jet(&self, uv: Uv) -> Jet {
        self.round.jet(&self.frame, uv)
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        let near = near.map_or(0.0, |uv| uv[0]);
        self.round.foot(self.frame.local(p), 0.0, near)
    }
}

/// A surface by its form in binary64: an extruded or turned curve, or one beside another.
pub(super) struct FormSkin {
    form: SurfaceForm,
    ways: [Way; 2],
    region: [[f64; 2]; 2],
}

impl FormSkin {
    /// A side no wider than this is one point.
    const POINT_MM: f64 = 1e-7;

    pub(super) fn new(form: SurfaceForm) -> Self {
        let (periods, ends, region) = (form.periods(), form.limits(), form.limited());
        let mut points = form.poles(Self::POINT_MM).into_iter();
        let ways = std::array::from_fn(|i| {
            let closes = periods[i].is_some();
            let whole = ends[i].is_some_and(|ends| ends.iter().all(|end| end.is_finite()));
            let limits = (closes || whole).then_some(region[i]);
            let within = |t: &f64| region[i][0] < *t && *t < region[i][1];
            let breaks = limits.map_or_else(Vec::new, |range| form.breaks(i, range));
            Way {
                limits,
                closes,
                points: (points.next().unwrap_or_default().iter())
                    .map(|pole| pole.at)
                    .collect(),
                breaks: breaks.into_iter().filter(within).collect(),
            }
        });
        Self { form, ways, region }
    }

    /// A place on the turn that the limits say.
    fn held(&self, mut uv: Uv) -> Uv {
        for (value, way) in uv.iter_mut().zip(&self.ways) {
            if let (true, Some([low, high])) = (way.closes, way.limits) {
                *value -= ((*value - low) / (high - low)).floor() * (high - low);
            }
        }
        uv
    }

    fn search(&self, p: V, near: Option<Uv>) -> Uv {
        let found = self.form.nearest(self.region, p, near, || true);
        let uv = found.map(|found| found.at.uv).or(near);
        self.held(uv.unwrap_or_else(|| self.region.map(|[low, high]| 0.5 * (low + high))))
    }
}

impl Carrier for FormSkin {
    fn ways(&self) -> [Way; 2] {
        self.ways.clone()
    }
    fn jet(&self, uv: Uv) -> Jet {
        self.form.jet(uv)
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        let Some(near) = near else {
            return self.search(p, None);
        };
        match self.form.foot_from(near, p, || true) {
            Some(climb) if climb.settled => self.held(climb.uv),
            _ => self.search(p, Some(near)),
        }
    }
    fn nearest(&self, p: V, near: Uv) -> Uv {
        self.search(p, Some(near))
    }
}

/// A spline surface.
#[derive(Clone, Debug)]
pub struct NetSkin {
    net: Arc<Net>,
    ways: [Way; 2],
}

impl NetSkin {
    /// Takes a spline, and finds which of its sides close on each other or on a point.
    pub fn new(net: Arc<Net>) -> Self {
        let domain = net.domain();
        let ways = std::array::from_fn(|i| {
            let j = 1 - i;
            // Both sides are splines on the same knots, so they are one curve where
            // they meet at enough places between each two.
            let mut ends = vec![domain[j][0]];
            ends.extend(net.breaks(j));
            ends.push(domain[j][1]);
            let steps = net.axis(j).degree() + 1;
            let places: Vec<f64> = ends
                .windows(2)
                .flat_map(|pair| {
                    let [a, b] = [pair[0], pair[1]];
                    (0..=steps).map(move |k| a + (b - a) * k as f64 / steps as f64)
                })
                .collect();
            let side = |end: usize| -> Vec<V> {
                let own = domain[i][end];
                places
                    .iter()
                    .map(|t| net.point(if i == 0 { [own, *t] } else { [*t, own] }))
                    .collect()
            };
            let sides = [side(0), side(1)];
            let same = |a: V, b: V, close: f64| length(sub(a, b)) <= close.max(1e-10 * net.size());
            let points = [0, 1]
                .into_iter()
                .filter(|end| sides[*end].iter().all(|p| same(*p, sides[*end][0], 1e-7)))
                .map(|end| domain[i][end])
                .collect::<Vec<_>>();
            let closes = points.is_empty()
                && sides[0]
                    .iter()
                    .zip(&sides[1])
                    .all(|(a, b)| same(*a, *b, 1e-6));
            Way {
                limits: Some(domain[i]),
                closes,
                points,
                breaks: net.breaks(i),
            }
        });
        Self { net, ways }
    }
}

impl Carrier for NetSkin {
    fn ways(&self) -> [Way; 2] {
        self.ways.clone()
    }
    fn jet(&self, uv: Uv) -> Jet {
        self.net.jet(uv, Knot::Starts)
    }
    fn foot(&self, p: V, near: Option<Uv>) -> Uv {
        let round = self.ways.each_ref().map(|way| way.closes);
        let limits = self.ways.each_ref().map(|way| way.limits);
        let found = match near {
            Some(near) => {
                let jet = |uv| Some(self.net.jet(uv, Knot::Starts));
                climb(jet, p, near, limits, round, self.net.grain(p))
            }
            None => self
                .net
                .nearest(p, None, round, || true)
                .map(|found| found.at),
        };
        found.map_or([f64::NAN; 2], |found| found.uv)
    }
    fn nearest(&self, p: V, near: Uv) -> Uv {
        let round = self.ways.each_ref().map(|way| way.closes);
        let found = self.net.nearest(p, Some(near), round, || true);
        found.map_or([f64::NAN; 2], |found| found.at.uv)
    }
}

/// A straight edge, from zero to one.
pub(super) struct Straight(pub V, pub V);

impl Path for Straight {
    fn at(&self, t: f64) -> [V; 2] {
        let d = sub(self.1, self.0);
        [along(self.0, d, t), d]
    }
}

/// A conic in a frame's first two directions.
pub(super) struct Bent(pub Frame, pub Conic);

impl Path for Bent {
    fn at(&self, t: f64) -> [V; 2] {
        let [p, d, _] = self.1.jet(t);
        [
            self.0.point([p[0], p[1], 0.0]),
            self.0.vector([d[0], d[1], 0.0]),
        ]
    }
}

/// A spline. Past its end one that closes starts again.
pub(super) struct Threaded(pub Strand);

impl Path for Threaded {
    fn at(&self, t: f64) -> [V; 2] {
        let [low, high] = self.0.domain();
        let t = if t > high { t - (high - low) } else { t };
        let jet = self.0.jet(t, Knot::Starts);
        [jet.p, jet.d[0]]
    }
}

/// The curve where two surfaces meet. It is known by points on it, one for each whole
/// number. Between two of them its place is where both surfaces meet the plane square
/// to the chord.
pub(super) struct Meeting {
    skins: [Arc<dyn Carrier>; 2],
    stations: Vec<(V, [Uv; 2])>,
}

/// The most that a curve turns between two of its points.
const BEND: f64 = 0.3;
/// The sine of the angle between two surfaces under which they touch, and nothing but
/// rounding tells which way they meet.
const TOUCH: f64 = 1e-7;
/// Points of one curve at most.
const STATIONS: usize = 20_000;

impl Meeting {
    /// Follows the curve from one point to another, or once round where they are one.
    /// `within` is a point of it, on the way or one of the two. `side` is one where it runs along the first normal cross the second, and minus
    /// one where it runs back. `reach` is how far the points known of the solid are
    /// apart. `None` where the curve is lost.
    pub(super) fn new(
        skins: [Arc<dyn Carrier>; 2],
        [start, end]: [V; 2],
        within: V,
        round: bool,
        side: f64,
        reach: f64,
        dec: &mut Decider,
    ) -> Result<Option<Self>, Refusal> {
        let mut made = Self {
            skins,
            stations: Vec::new(),
        };
        if made
            .follow([start, end], round, side, reach, dec)?
            .is_some()
        {
            return Ok(Some(made));
        }
        // Where the surfaces touch at the first end no direction leads on, so the
        // curve is followed from the other.
        made.stations.clear();
        let back = made.follow([end, start], round, -side, reach, dec)?;
        made.stations.reverse();
        if back.is_some() {
            return Ok(Some(made));
        }
        // Where they touch at both ends it is followed to each of them from between.
        made.stations.clear();
        if made
            .follow([within, start], false, -side, reach, dec)?
            .is_none()
        {
            return Ok(None);
        }
        made.stations.reverse();
        let first = std::mem::take(&mut made.stations);
        if made
            .follow([within, end], false, side, reach, dec)?
            .is_none()
        {
            return Ok(None);
        }
        let second = std::mem::replace(&mut made.stations, first);
        made.stations.extend(second.into_iter().skip(1));
        Ok(Some(made))
    }
    pub(super) fn last(&self) -> f64 {
        (self.stations.len() - 1) as f64
    }
    fn follow(
        &mut self,
        [start, end]: [V; 2],
        round: bool,
        side: f64,
        reach: f64,
        dec: &mut Decider,
    ) -> Result<Option<()>, Refusal> {
        let feet = [0, 1].map(|i| self.skins[i].foot(start, None));
        let normals = [0, 1].map(|i| normal(&*self.skins[i], feet[i]));
        let heading = direction(normals, side);
        // How the surfaces bend is the size of what they meet in, and all there is to
        // tell it where one point is all that is known of the solid.
        let bend = [0, 1].map(|i| bend(&self.skins[i].jet(feet[i])));
        let radius = 1.0 / bend[0].max(bend[1]);
        let reach = if reach > 0.0 { reach } else { radius };
        let (Some(mut heading), true) = (heading, reach > 0.0 && reach.is_finite()) else {
            return Ok(None);
        };
        let grain = 1e-9 * reach;
        self.stations.push((start, feet));
        let (mut at, mut near) = (start, feet);
        let mut step = (reach / 16.0).min((BEND * radius).max(16.0 * grain));
        let mut away = !round;
        loop {
            dec.charge_work(1)?;
            if self.stations.len() > STATIONS || step < grain {
                return Ok(None);
            }
            let left = sub(end, at);
            let far = length(left);
            // The end, where it is ahead and no farther than one step.
            if away && far <= 1.5 * step && dot(left, heading) >= (1.0 - BEND * BEND) * far {
                let feet = [0, 1].map(|i| self.skins[i].foot(end, Some(near[i])));
                let ahead = [0, 1].map(|i| normal(&*self.skins[i], feet[i]));
                let onward = direction(ahead, side);
                // Where the surfaces touch at the end nothing tells its direction.
                let clear = |d: &V| dot(*d, heading) >= 1.0 - BEND * BEND;
                if far <= grain || onward.as_ref().is_none_or(clear) {
                    self.stations.push((end, feet));
                    return Ok(Some(()));
                }
            }
            let guess = along(at, heading, step);
            let next = self.settle(guess, heading, near);
            let Some((p, feet, onward)) = next else {
                step *= 0.5;
                continue;
            };
            let Some(onward) = unit(scaled(onward, side)) else {
                step *= 0.5;
                continue;
            };
            let bent = dot(onward, heading) < 1.0 - 0.5 * BEND * BEND;
            if bent || length(sub(p, guess)) > BEND * step {
                step *= 0.5;
                continue;
            }
            (at, near, heading) = (p, feet, onward);
            self.stations.push((at, near));
            away |= length(sub(at, start)) > 2.0 * grain && self.stations.len() > 3;
            step = (1.5 * step).min(reach / 8.0);
        }
    }
    /// The point on both surfaces in the plane through `guess` square to `way`, by
    /// Newton's steps, with the first normal cross the second.
    fn settle(&self, guess: V, way: V, near: [Uv; 2]) -> Option<(V, [Uv; 2], V)> {
        let mut q = guess;
        let mut feet = near;
        let mut moved = f64::INFINITY;
        for _ in 0..24 {
            feet = [0, 1].map(|i| self.skins[i].foot(q, Some(feet[i])));
            let jets = [0, 1].map(|i| self.skins[i].jet(feet[i]));
            let a = unit(cross(jets[0].d[0], jets[0].d[1]))?;
            let b = unit(cross(jets[1].d[0], jets[1].d[1]))?;
            let onward = cross(a, b);
            let whole = dot(onward, way);
            if whole.abs() < TOUCH {
                return None;
            }
            let off = [
                dot(a, sub(jets[0].p, q)),
                dot(b, sub(jets[1].p, q)),
                dot(way, sub(guess, q)),
            ];
            let step = add(
                add(scaled(cross(b, way), off[0]), scaled(cross(way, a), off[1])),
                scaled(onward, off[2]),
            );
            let step = scaled(step, 1.0 / whole);
            let size = length(step);
            q = add(q, step);
            // The steps close in twice as many digits each, down to the rounding.
            if size <= 4.0 * f64::EPSILON * (length(q) + 1.0) || (size >= moved && moved < 1e-9) {
                return Some((q, feet, onward));
            }
            moved = size;
        }
        (moved < 1e-7).then(|| {
            let normals = [0, 1].map(|i| normal(&*self.skins[i], feet[i]).unwrap_or([0.0; 3]));
            (q, feet, cross(normals[0], normals[1]))
        })
    }
}

/// The size of a surface's two curvatures together, the root of the sum of their
/// squares.
fn bend(jet: &Jet) -> f64 {
    let n = cross(jet.d[0], jet.d[1]);
    let whole = dot(n, n);
    let [e, f, g] = [(0, 0), (0, 1), (1, 1)].map(|(i, j)| dot(jet.d[i], jet.d[j]));
    let [l, m, k] = jet.dd.map(|dd| dot(dd, n));
    let sum = (e * k - 2.0 * f * m + g * l) / (whole * whole.sqrt());
    let product = (l * k - m * m) / (whole * whole);
    let size = (sum * sum - 2.0 * product).max(0.0).sqrt();
    if size.is_finite() { size } else { 0.0 }
}

/// The way a curve runs where two surfaces with these normals meet, if they do not touch.
fn direction(normals: [Option<V>; 2], side: f64) -> Option<V> {
    let [Some(a), Some(b)] = normals else {
        return None;
    };
    let way = cross(a, b);
    (length(way) >= TOUCH).then(|| unit(scaled(way, side)))?
}

fn normal(skin: &dyn Carrier, uv: Uv) -> Option<V> {
    let jet = skin.jet(uv);
    unit(cross(jet.d[0], jet.d[1]))
}

impl Path for Meeting {
    fn at(&self, t: f64) -> [V; 2] {
        let last = self.stations.len() - 2;
        let k = (t.max(0.0) as usize).min(last);
        let ((a, near), (b, _)) = (self.stations[k], self.stations[k + 1]);
        let chord = sub(b, a);
        let guess = along(a, chord, t - k as f64);
        let long = dot(chord, chord);
        let found = unit(chord).and_then(|way| self.settle(guess, way, near));
        match found {
            Some((p, _, onward)) => [p, scaled(onward, long / dot(onward, chord))],
            None => [guess, chord],
        }
    }
}
