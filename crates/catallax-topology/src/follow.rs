//! Draws the edges of a loop in the parameters of a face.
//!
//! Whoever builds an edge that lies near a face and not on it needs the edge's
//! copy there: a reader of files, a fit, a cut. The copy is where the surface
//! comes nearest to the edge, at the edge's own parameter. Point by point that
//! is a search. As a loop it is more, because one point can have many places:
//!
//! - A parameter that repeats, or whose two ends are one, has a place on every
//!   turn. Each edge goes on from where the last one ended.
//! - A side of the parameters that is one point has a place at every angle. An
//!   edge arrives there at the angle it had on the way.
//!
//! A copy is straight where that is as near as the feet are. Otherwise it is a
//! cubic through feet with the slopes the edge has there, cut finer until it is.

use catallax_numbers::{Decider, Rational, Refusal};
use catallax_shapes::binary64::vector::{V, length, sub};
use catallax_shapes::binary64::{CurveForm, Pole, SurfaceForm, bezier, carried_along};
use catallax_shapes::{BSplineCurve, Point3};

use crate::{Trace, TracePath};

/// One edge of a loop, in the order and the way the loop takes it.
#[derive(Clone, Copy, Debug)]
pub struct LoopEdge<'a> {
    /// Its curve.
    pub curve: &'a CurveForm,
    /// The part of the curve it is, the lower parameter first.
    pub range: [f64; 2],
    /// Whether the loop runs along the curve.
    pub forward: bool,
}

/// An edge's copy on a face, and how far apart the two were found.
#[derive(Clone, Debug)]
pub struct Followed {
    /// The copy.
    pub trace: Trace,
    /// The largest distance found between them, in millimetres.
    pub gap_mm: f64,
    /// At how many places they were compared.
    pub places: u32,
}

/// Steps in each smooth piece of an edge that its feet are looked for at.
const STEPS: usize = 4;

/// The most, in parts of a turn, that one foot is round from the next.
const SWING: f64 = 0.125;
/// Two places of a surface this near are one, in millimetres.
const SAME_MM: f64 = 1e-6;
/// How much farther off than the feet a copy may be, in millimetres.
const EXTRA_MM: f64 = 1e-8;
/// How often a piece of a copy is halved before it is taken as it is.
const HALVINGS: u32 = 12;
/// The same for a piece along which the angle turns by more than [`SWING`]. Those are
/// beside a pole, one or two of each size, and a pole can be a millionth of the edge away.
const POLE_HALVINGS: u32 = 40;

/// The widest of a gap between two parameters: at so many even places, and then
/// closer and closer to the widest of them where that is worth it. `known` is a
/// gap that another part has already.
pub fn widest_gap(gap: impl Fn(f64) -> f64, [from, to]: [f64; 2], places: u32, known: f64) -> f64 {
    let step = (to - from) / f64::from(places);
    let (mut at, mut most) = (from, gap(from));
    for k in 1..=places {
        let t = if k == places {
            to
        } else {
            from + f64::from(k) * step
        };
        let here = gap(t);
        // A gap that is no number is wider than any.
        if here.is_nan() {
            return here;
        }
        if here > most {
            (at, most) = (t, here);
        }
    }
    if most < 0.5 * known {
        return most;
    }
    let (mut low, mut high) = ((at - step).max(from), (at + step).min(to));
    for _ in 0..12 {
        let [a, b] = [1.0 / 3.0, 2.0 / 3.0].map(|s| low + s * (high - low));
        let (one, two) = (gap(a), gap(b));
        most = most.max(one).max(two);
        if one > two {
            high = b;
        } else {
            low = a;
        }
    }
    most
}

fn unmeasured(detail: &str) -> Refusal {
    Refusal::new("topology.edge-not-near-face", detail)
}

/// A foot of the edge.
#[derive(Clone, Copy)]
struct Foot {
    t: f64,
    uv: [f64; 2],
    gap: f64,
}

struct Side<'a> {
    edge: LoopEdge<'a>,
    /// In the order of the curve's parameter.
    feet: Vec<Foot>,
}

impl Side<'_> {
    fn end(&self, last: bool) -> Foot {
        // The end that the loop leaves by is the high one where it runs along.
        if last == self.edge.forward {
            self.feet[self.feet.len() - 1]
        } else {
            self.feet[0]
        }
    }
    /// The foot beside an end.
    fn beside(&self, last: bool) -> Foot {
        if last == self.edge.forward {
            self.feet[self.feet.len() - 2]
        } else {
            self.feet[1]
        }
    }
    fn shift(&mut self, axis: usize, by: f64) {
        for foot in &mut self.feet {
            foot.uv[axis] += by;
        }
    }
}

/// What the sides of the surface's parameters are, where the loop can meet them.
struct Sheet<'a> {
    surface: &'a SurfaceForm,
    periods: [Option<f64>; 2],
    limits: [Option<[f64; 2]>; 2],
    /// Where each parameter makes the surface one point.
    poles: [Vec<Pole>; 2],
}

impl Sheet<'_> {
    /// Whether a place is on a side of the other parameter that is one point, and
    /// whether that is the high side as `beside`, the place before it, has it.
    fn pole(&self, axis: usize, uv: [f64; 2], beside: [f64; 2]) -> Option<bool> {
        self.surface
            .at_pole(&self.poles, 1 - axis, uv, beside, SAME_MM)
    }
    /// The foot of a point, from a place near it or from everywhere.
    fn foot(
        &self,
        region: [[f64; 2]; 2],
        p: V,
        seed: Option<[f64; 2]>,
        pay: impl FnMut() -> bool,
    ) -> Result<([f64; 2], f64), Refusal> {
        let found = self
            .surface
            .nearest(region, p, seed, pay)
            .ok_or_else(|| unmeasured("a face has no point near one of its edges"))?;
        Ok((found.at.uv, found.at.gap))
    }
}

/// Where a face with these edges can lie in the parameters of its surface: the
/// surface's own limits, a whole turn, or as far as the edges reach.
fn region(
    surface: &SurfaceForm,
    part: [Option<[f64; 2]>; 2],
    edges: &[LoopEdge<'_>],
) -> [[f64; 2]; 2] {
    let mut reach: f64 = 1.0;
    let foot = surface.point([0.0; 2]);
    for edge in edges {
        for t in edge.range {
            reach = reach.max(length(sub(edge.curve.point(t), foot)));
        }
    }
    let slopes = surface.jet([0.0; 2]).d.map(|d| length(d).max(1e-9));
    std::array::from_fn(|axis| {
        if let Some(part) = part[axis] {
            return part;
        }
        let far = 4.0 * reach / slopes[axis];
        match (surface.periods()[axis], surface.limits()[axis]) {
            (Some(period), first) => {
                let low = first.map_or(0.0, |[low, _]| low);
                [low, low + period]
            }
            (None, Some([low, high])) => [
                if low.is_finite() { low } else { high - far },
                if high.is_finite() { high } else { low + far },
            ],
            (None, None) => [-far, far],
        }
    })
}

/// Draws the edges of one loop on a surface. `leftwards` says that the face is
/// on the left of the loop as the surface's own normal sees it. `part` is where
/// the face is known to lie, if it is: a profile turned about an axis that it
/// crosses gives every point twice, once with each side out.
///
/// The answer has one copy for each edge, in the loop's order. The distances are
/// searched and are no bound.
pub fn follow_loop(
    surface: &SurfaceForm,
    part: [Option<[f64; 2]>; 2],
    edges: &[LoopEdge<'_>],
    leftwards: bool,
    dec: &mut Decider,
) -> Result<Vec<Followed>, Refusal> {
    let region = region(surface, part, edges);
    let sheet = Sheet {
        surface,
        periods: surface.periods(),
        limits: surface.limits(),
        poles: surface.poles(SAME_MM),
    };
    let mut sides = Vec::with_capacity(edges.len());
    let mut last = None;
    for edge in edges {
        let side = feet(&sheet, region, *edge, last, dec)?;
        last = Some(side.end(true).uv);
        sides.push(side);
    }
    join(&sheet, &mut sides, leftwards);
    let mut out = Vec::with_capacity(sides.len());
    for side in &sides {
        out.push(drawn(&sheet, side, dec)?);
    }
    Ok(out)
}

/// The feet of an edge: from its middle outwards, so that no search begins on a
/// joint or at a pole that only an end of the edge is on.
fn feet<'a>(
    sheet: &Sheet<'_>,
    region: [[f64; 2]; 2],
    edge: LoopEdge<'a>,
    last: Option<[f64; 2]>,
    dec: &mut Decider,
) -> Result<Side<'a>, Refusal> {
    let breaks = edge.curve.breaks(edge.range);
    let mut places: Vec<f64> = breaks
        .windows(2)
        .flat_map(|part| {
            (0..STEPS).map(|k| part[0] + (part[1] - part[0]) * k as f64 / STEPS as f64)
        })
        .collect();
    places.push(edge.range[1]);
    // A knot on a break leaves a step of no width.
    places.dedup_by(|b, a| *b <= *a);
    if places.len() < 2 {
        return Err(unmeasured("an edge has no length"));
    }
    dec.charge_work(places.len() as u64)?;
    let middle = places.len() / 2;
    let at = |t: f64, seed: Option<[f64; 2]>| -> Result<Foot, Refusal> {
        let (uv, gap) = sheet.foot(region, edge.curve.point(t), seed, || {
            dec.check_deadline_if_set().is_ok()
        })?;
        Ok(Foot { t, uv, gap })
    };
    // From everywhere, and from where the last edge ended if that is as near.
    let mut first = at(places[middle], None)?;
    if let Some(last) = last {
        let near = at(places[middle], Some(last))?;
        if near.gap <= first.gap + SAME_MM {
            first = near;
        }
    }
    // An edge that passes a pole goes round it in no time. Where a foot is far
    // round from the one before, those between say which way it went.
    let far = |a: &Foot, b: &Foot| {
        (0..2).any(|i| {
            sheet.periods[i].is_some_and(|period| (a.uv[i] - b.uv[i]).abs() > SWING * period)
        }) && length(sub(edge.curve.point(a.t), edge.curve.point(b.t))) > SAME_MM
    };
    let outwards = |places: &mut dyn Iterator<Item = f64>| -> Result<Vec<Foot>, Refusal> {
        let mut out = vec![first];
        for t in places {
            let mut open = vec![t];
            while let Some(t) = open.pop() {
                let from = out[out.len() - 1];
                let foot = at(t, Some(from.uv))?;
                if open.len() < 48 && far(&from, &foot) {
                    open.extend([t, 0.5 * (from.t + t)]);
                } else {
                    out.push(foot);
                }
            }
        }
        Ok(out)
    };
    let after = outwards(&mut places[middle + 1..].iter().copied())?;
    let before = outwards(&mut places[..middle].iter().rev().copied())?;
    let mut feet: Vec<Foot> = before.into_iter().skip(1).rev().collect();
    feet.extend(after);
    // At a pole any angle is as near. The edge has the one it goes there by.
    let count = feet.len();
    for axis in 0..2 {
        for (end, beside, next) in [(0, 1, 2), (count - 1, count - 2, count.saturating_sub(3))] {
            let [on, off] = [feet[end].uv, feet[beside].uv];
            if sheet.pole(axis, on, off).is_some() && sheet.pole(axis, off, off).is_none() {
                // On the line through the two before it, which a straight way
                // to the pole keeps.
                let bend = if count > 3 {
                    feet[beside].uv[axis] - feet[next].uv[axis]
                } else {
                    0.0
                };
                feet[end].uv[axis] = feet[beside].uv[axis] + bend;
            }
        }
    }
    Ok(Side { edge, feet })
}

/// Puts the edges of a loop on one sheet, so that each starts where the one
/// before it ends.
fn join(sheet: &Sheet<'_>, sides: &mut [Side<'_>], leftwards: bool) {
    let count = sides.len();
    for axis in 0..2 {
        let Some(period) = sheet.periods[axis] else {
            continue;
        };
        for index in 0..count {
            let start = sides[index].end(false).uv[axis];
            let turns = if index == 0 {
                let low = sides[0]
                    .feet
                    .iter()
                    .map(|foot| foot.uv[axis])
                    .fold(f64::INFINITY, f64::min);
                let first = sheet.limits[axis].map_or(0.0, |[low, _]| low);
                -((low - first) / period + 1e-9).floor()
            } else {
                let last = sides[index - 1].end(true).uv;
                match sheet.pole(axis, last, sides[index - 1].beside(true).uv) {
                    // Along the side with the face on the left: on along the
                    // low side of the second parameter, back along its high one.
                    Some(high) if !same_way(&sides[index - 1], &sides[index], axis) => {
                        let on = (high == (axis == 1)) == leftwards;
                        let step = (start - last[axis]) / period;
                        if on {
                            (1e-9 - step).ceil()
                        } else {
                            (-1e-9 - step).floor()
                        }
                    }
                    _ => ((last[axis] - start) / period).round(),
                }
            };
            sides[index].shift(axis, turns * period);
        }
    }
}

/// Whether an edge leaves a pole by the angle the one before came by: one curve
/// in two edges.
fn same_way(before: &Side<'_>, after: &Side<'_>, axis: usize) -> bool {
    let (came, goes) = (before.beside(true).uv, after.beside(false).uv);
    std::ptr::eq(before.edge.curve, after.edge.curve)
        && before.edge.forward == after.edge.forward
        && (came[axis] - goes[axis]).abs() < 1e-6
}

/// The copy of an edge, and the largest gap found along it.
fn drawn(sheet: &Sheet<'_>, side: &Side<'_>, dec: &mut Decider) -> Result<Followed, Refusal> {
    let (surface, curve) = (sheet.surface, side.edge.curve);
    let feet = &side.feet;
    let [low, high] = side.edge.range;
    let (first, last) = (feet[0], feet[feet.len() - 1]);
    let apart = |t: f64, uv: [f64; 2]| length(sub(surface.point(uv), curve.point(t)));
    let straight = |t: f64| -> [f64; 2] {
        let share = (t - low) / (high - low);
        std::array::from_fn(|i| first.uv[i] + share * (last.uv[i] - first.uv[i]))
    };
    let mut gap: f64 = 0.0;
    let mut places = 0;
    let mut even = true;
    for pair in feet.windows(2) {
        for t in [pair[0].t, 0.5 * (pair[0].t + pair[1].t), pair[1].t] {
            let here = apart(t, straight(t));
            even &= here <= pair[0].gap.max(pair[1].gap) + EXTRA_MM;
        }
        places += 3;
    }
    if even {
        for pair in feet.windows(2) {
            let range = [pair[0].t, pair[1].t];
            gap = gap.max(widest_gap(|t| apart(t, straight(t)), range, 4, gap));
            places += 4;
        }
    }
    dec.charge_work(1 + u64::from(places) / 16)?;
    let exact = |x: f64| {
        Rational::from_f64_exact(x)
            .ok_or_else(|| unmeasured("a place on a face is not a finite number"))
    };
    if even {
        let end = |foot: Foot| Ok::<_, Refusal>([exact(foot.uv[0])?, exact(foot.uv[1])?]);
        let path = TracePath::Straight([end(first)?, end(last)?].into());
        return Ok(Followed {
            trace: Trace::new(path),
            gap_mm: gap,
            places,
        });
    }
    // Feet with the slopes the curve has along the surface there.
    let slope = |foot: &Foot, beside: &Foot| -> [f64; 2] {
        // At a pole one direction stands still, but for rounding, and has no
        // slope: that of the chord.
        let pole = (0..2).any(|axis| sheet.pole(axis, foot.uv, beside.uv).is_some());
        carried_along(surface.jet(foot.uv).d, curve.jet(foot.t)[1])
            .filter(|_| !pole)
            .unwrap_or_else(|| {
                std::array::from_fn(|i| (beside.uv[i] - foot.uv[i]) / (beside.t - foot.t))
            })
    };
    type Node = (Foot, [f64; 2]);
    let node = |k: usize| -> Node {
        let beside = if k + 1 < feet.len() { k + 1 } else { k - 1 };
        (feet[k], slope(&feet[k], &feet[beside]))
    };
    let mut nodes: Vec<Node> = vec![node(0)];
    for k in 1..feet.len() {
        let mut stack = vec![(node(k), 0)];
        while let Some((to, depth)) = stack.pop() {
            let from = nodes[nodes.len() - 1];
            let wide = to.0.t - from.0.t;
            let allowed = from.0.gap.max(to.0.gap) + EXTRA_MM;
            let widest = [0.25, 0.5, 0.75]
                .map(|s| apart(from.0.t + s * wide, hermite(&from, &to, s)))
                .into_iter()
                .fold(0.0, f64::max);
            places += 3;
            let swings = (0..2).any(|i| {
                sheet.periods[i].is_some_and(|period| {
                    wide * from.1[i].abs().max(to.1[i].abs()) > SWING * period
                })
            });
            let most = if swings { POLE_HALVINGS } else { HALVINGS };
            if widest > allowed && depth < most {
                let t = from.0.t + 0.5 * wide;
                dec.check_deadline()?;
                let region = [0, 1].map(|i| {
                    let (a, b) = (from.0.uv[i].min(to.0.uv[i]), from.0.uv[i].max(to.0.uv[i]));
                    let room = 0.5 * (b - a) + 1e-9;
                    let ends = sheet.limits[i]
                        .filter(|_| sheet.periods[i].is_none())
                        .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
                    [(a - room).max(ends[0]), (b + room).min(ends[1])]
                });
                // Beside a pole the angle turns in no time, and a cubic with such a
                // slope swings out by many turns. The place between the two is on
                // theirs.
                let seed = hermite(&from, &to, 0.5);
                let seed = [0, 1].map(|i| seed[i].max(region[i][0]).min(region[i][1]));
                let found = surface.nearest(region, curve.point(t), Some(seed), || {
                    dec.check_deadline_if_set().is_ok()
                });
                if let Some(found) = found {
                    let foot = Foot {
                        t,
                        uv: found.at.uv,
                        gap: found.at.gap,
                    };
                    // Where both see one bump the halves see it still.
                    let middle = (foot, slope(&foot, &to.0));
                    stack.push((to, depth + 1));
                    stack.push((middle, depth + 1));
                    dec.charge_work(1)?;
                    continue;
                }
            }
            let at = |t: f64| apart(t, hermite(&from, &to, (t - from.0.t) / wide));
            gap = gap.max(widest_gap(at, [from.0.t, to.0.t], 6, gap));
            places += 6;
            nodes.push(to);
        }
    }
    Ok(Followed {
        trace: Trace::new(TracePath::Curve(spline(&nodes, dec)?)),
        gap_mm: gap,
        places: places + nodes.len() as u32,
    })
}

/// The cubic between two feet with their slopes, at a share of the way.
fn hermite(from: &(Foot, [f64; 2]), to: &(Foot, [f64; 2]), s: f64) -> [f64; 2] {
    let wide = to.0.t - from.0.t;
    let third = |node: &(Foot, [f64; 2]), way: f64| -> [f64; 2] {
        [0, 1].map(|i| node.0.uv[i] + way * wide * node.1[i] / 3.0)
    };
    let controls = [from.0.uv, third(from, 1.0), third(to, -1.0), to.0.uv];
    let [at] = bezier::<2, 1>(&controls, s);
    at
}

/// The cubics as one spline at the edge's parameter.
fn spline(nodes: &[(Foot, [f64; 2])], dec: &mut Decider) -> Result<BSplineCurve, Refusal> {
    let exact = |x: f64| {
        Rational::from_f64_exact(x)
            .ok_or_else(|| unmeasured("a place on a face is not a finite number"))
    };
    let place = |[u, v]: [f64; 2]| -> Result<Point3, Refusal> {
        Ok(Point3::new(
            exact(u)?.into(),
            exact(v)?.into(),
            Rational::zero().into(),
        ))
    };
    let mut knots = vec![exact(nodes[0].0.t)?; 4];
    let mut controls = vec![place(nodes[0].0.uv)?];
    for pair in nodes.windows(2) {
        let (from, to) = (&pair[0], &pair[1]);
        let third = (to.0.t - from.0.t) / 3.0;
        controls.push(place([0, 1].map(|i| from.0.uv[i] + third * from.1[i]))?);
        controls.push(place([0, 1].map(|i| to.0.uv[i] - third * to.1[i]))?);
        controls.push(place(to.0.uv)?);
        knots.extend(vec![exact(to.0.t)?; 3]);
    }
    knots.push(exact(nodes[nodes.len() - 1].0.t)?);
    let weights = vec![Rational::one().into(); controls.len()];
    BSplineCurve::new(3, knots, controls, weights, dec)
}
