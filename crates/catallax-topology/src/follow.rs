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
//! A copy is straight where that is as near as the feet are. Otherwise it goes
//! through feet with the slope and the bend that the edge has there, by pieces of
//! the fifth degree, cut finer until it is. A piece of a round arc is then as far
//! off as the sixth power of its length, and a few dozen make a turn.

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
/// How far inside a piece, in parts of it, its slope at an end is read, and how long
/// the steps are that its bend there is read by.
const INSIDE: f64 = 1e-9;
const BESIDE: f64 = 1e-3;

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
        mut pay: impl FnMut() -> bool,
    ) -> Result<([f64; 2], f64), Refusal> {
        // Nothing is nearer than a place on the surface, so the one beside the last
        // foot is taken. At a pole any angle is as near, and there the search has to
        // say which it is.
        if let Some(seed) = seed
            && let Some(by) = self.surface.nearest_by(seed, p, &mut pay)
            && by.settled
            && by.gap <= SAME_MM
            && (0..2).all(|axis| self.pole(axis, by.uv, seed).is_none())
        {
            return Ok((by.uv, by.gap));
        }
        let found = self
            .surface
            .nearest(region, p, seed, pay)
            .ok_or_else(|| unmeasured("a face has no point near one of its edges"))?;
        Ok((found.at.uv, found.at.gap))
    }
}

/// Where a face whose edges go through these points can lie in the parameters of its
/// surface: the surface's own limits, a whole turn, or as far as the points reach.
/// `part` is where it is known to lie, if it is.
pub fn face_region(
    surface: &SurfaceForm,
    part: [Option<[f64; 2]>; 2],
    points: impl IntoIterator<Item = V>,
) -> [[f64; 2]; 2] {
    let mut reach: f64 = 1.0;
    let foot = surface.point([0.0; 2]);
    for point in points {
        reach = reach.max(length(sub(point, foot)));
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
    let ends = edges
        .iter()
        .flat_map(|edge| edge.range.map(|t| edge.curve.point(t)));
    let region = face_region(surface, part, ends);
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
    // From where the last edge ended, if no place anywhere is nearer.
    let near = last
        .map(|last| at(places[middle], Some(last)))
        .transpose()?;
    let first = match near {
        Some(near) if near.gap <= SAME_MM => near,
        _ => {
            let first = at(places[middle], None)?;
            near.filter(|near| near.gap <= first.gap + SAME_MM)
                .unwrap_or(first)
        }
    };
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
    // How the place moves with the parameter where the edge goes on along the
    // surface.
    let moved = |t: f64, uv: [f64; 2]| carried_along(surface.jet(uv).d, curve.jet(t)[1]);
    // An end of a piece that goes on to another foot. All is read just inside the
    // piece, since the edge may turn or bend otherwise beyond it.
    let end = |foot: Foot, other: &Foot| -> End {
        let wide = other.t - foot.t;
        // At a pole one direction stands still, but for rounding, and has no
        // slope: that of the chord.
        let pole = (0..2).any(|axis| sheet.pole(axis, foot.uv, other.uv).is_some());
        let Some(slope) = moved(foot.t + INSIDE * wide, foot.uv).filter(|_| !pole) else {
            let slope = std::array::from_fn(|i| (other.uv[i] - foot.uv[i]) / wide);
            return End {
                foot,
                slope,
                bend: None,
            };
        };
        // By the slopes at one step and at two. Each is read where the slope leads
        // to, and what that leaves out of the two cancels.
        let step = BESIDE * wide;
        let at = |step: f64| moved(foot.t + step, [0, 1].map(|i| foot.uv[i] + step * slope[i]));
        let bend = at(step).zip(at(2.0 * step)).map(|(one, two)| {
            [0, 1].map(|i| (4.0 * one[i] - 3.0 * slope[i] - two[i]) / (2.0 * step))
        });
        End { foot, slope, bend }
    };
    // An end without a slope of its own has that of the way to the other end, which a cut
    // brings nearer.
    let anew = |own: End, other: &Foot| match own.bend {
        Some(_) => own,
        None => end(own.foot, other),
    };
    let mut pieces: Vec<[[f64; 2]; 6]> = Vec::with_capacity(feet.len() - 1);
    let mut knots = vec![low];
    // From break to break at first. The feet between say whether that is near enough,
    // and are where it is cut first.
    let breaks = curve.breaks(side.edge.range);
    let joints: Vec<usize> = (0..feet.len())
        .filter(|&k| k == 0 || k + 1 == feet.len() || breaks.contains(&feet[k].t))
        .collect();
    for pair in joints.windows(2) {
        let own = &feet[pair[0]..=pair[1]];
        let [from, to] = [own[0], own[own.len() - 1]];
        let inner = &own[1..own.len() - 1];
        let mut stack = vec![(end(from, &to), end(to, &from), inner, 0)];
        while let Some((from, to, own, depth)) = stack.pop() {
            let wide = to.foot.t - from.foot.t;
            let allowed = from.foot.gap.max(to.foot.gap) + EXTRA_MM;
            let controls = between(&from, &to);
            let place = |s: f64| -> [f64; 2] {
                let [uv] = bezier::<2, 1>(&controls, s);
                uv
            };
            let near = [0.5, 0.25, 0.75]
                .into_iter()
                .all(|s| apart(from.foot.t + s * wide, place(s)) <= allowed)
                && own.iter().all(|foot| {
                    let uv = place((foot.t - from.foot.t) / wide);
                    apart(foot.t, uv) <= foot.gap + EXTRA_MM
                });
            places += 3 + own.len() as u32;
            if !near && !own.is_empty() {
                let (before, after) = own.split_at(own.len() / 2);
                let middle = after[0];
                stack.push((end(middle, &to.foot), anew(to, &middle), &after[1..], 0));
                stack.push((anew(from, &middle), end(middle, &from.foot), before, 0));
                continue;
            }
            let swings = (0..2).any(|i| {
                sheet.periods[i].is_some_and(|period| {
                    wide * from.slope[i].abs().max(to.slope[i].abs()) > SWING * period
                })
            });
            let most = if swings { POLE_HALVINGS } else { HALVINGS };
            // Two knots can be neighbours in binary64, and nothing is between them.
            let t = from.foot.t + 0.5 * wide;
            if !near && depth < most && from.foot.t < t && t < to.foot.t {
                dec.check_deadline()?;
                let region = [0, 1].map(|i| {
                    let [a, b] = [from.foot.uv[i], to.foot.uv[i]];
                    let (a, b) = (a.min(b), a.max(b));
                    let room = 0.5 * (b - a) + 1e-9;
                    let ends = sheet.limits[i]
                        .filter(|_| sheet.periods[i].is_none())
                        .unwrap_or([f64::NEG_INFINITY, f64::INFINITY]);
                    [(a - room).max(ends[0]), (b + room).min(ends[1])]
                });
                // Beside a pole the angle turns in no time, and a piece with such a
                // slope swings out by many turns. The place between the two is on
                // theirs.
                let seed = place(0.5);
                let seed = [0, 1].map(|i| seed[i].max(region[i][0]).min(region[i][1]));
                // The copy goes on from one foot to the next, so its place is the one
                // that steps from there lead to. The rectangle about them is searched
                // only where they do not end between the two, or end farther off than
                // the way from either foot allows.
                let p = curve.point(t);
                let mut pay = || dec.check_deadline_if_set().is_ok();
                let by = surface.nearest_by(seed, p, &mut pay).filter(|by| {
                    let way = [from.foot, to.foot].map(|foot| length(sub(p, curve.point(foot.t))));
                    // An edge along one parameter leaves the rectangle no width in the
                    // other, and may still bend out of it: by no more than its way.
                    let most = way[0].max(way[1]);
                    let beside = |i: usize| {
                        let room = most / length(by.d[i]);
                        let turn = sheet.periods[i].map_or(f64::INFINITY, |turn| SWING * turn);
                        let room = if room <= turn { room } else { 0.0 };
                        (region[i][0] - room..=region[i][1] + room).contains(&by.uv[i])
                    };
                    by.settled
                        && beside(0)
                        && beside(1)
                        && [from.foot, to.foot]
                            .iter()
                            .zip(way)
                            .all(|(foot, way)| by.gap <= foot.gap + way + EXTRA_MM)
                });
                let found = by.or_else(|| {
                    let found = surface.nearest(region, p, Some(seed), pay)?;
                    Some(found.at)
                });
                if let Some(found) = found {
                    let foot = Foot {
                        t,
                        uv: found.uv,
                        gap: found.gap,
                    };
                    // Where both see one bump the halves see it still.
                    let middle = end(foot, &to.foot);
                    stack.push((middle, anew(to, &foot), own, depth + 1));
                    stack.push((anew(from, &foot), middle, own, depth + 1));
                    dec.charge_work(1)?;
                    continue;
                }
            }
            let at = |t: f64| apart(t, place((t - from.foot.t) / wide));
            gap = gap.max(widest_gap(at, [from.foot.t, to.foot.t], 6, gap));
            places += 6;
            pieces.push(controls);
            knots.push(to.foot.t);
        }
    }
    Ok(Followed {
        trace: Trace::new(TracePath::Curve(spline(&knots, &pieces, dec)?)),
        gap_mm: gap,
        places: places + knots.len() as u32,
    })
}

/// An end of a piece of a copy: a foot, how it moves with the edge's parameter, and
/// how that changes, where the surface has both parameters there.
#[derive(Clone, Copy)]
struct End {
    foot: Foot,
    slope: [f64; 2],
    bend: Option<[f64; 2]>,
}

/// The controls of the piece between two feet: that of the fifth degree with the slope
/// and the bend of each, or the cubic with their slopes where one has no bend, written
/// to the same degree.
fn between(from: &End, to: &End) -> [[f64; 2]; 6] {
    let wide = to.foot.t - from.foot.t;
    let (a, b) = (from.foot.uv, to.foot.uv);
    let mut out = [a, a, a, b, b, b];
    for i in 0..2 {
        let [p, q] = [wide * from.slope[i], wide * to.slope[i]];
        [out[1][i], out[2][i], out[3][i], out[4][i]] = match (from.bend, to.bend) {
            (Some(c), Some(d)) => {
                let [c, d] = [c[i], d[i]].map(|bend| wide * wide * bend / 20.0);
                [
                    a[i] + 0.2 * p,
                    a[i] + 0.4 * p + c,
                    b[i] - 0.4 * q + d,
                    b[i] - 0.2 * q,
                ]
            }
            _ => {
                let [c, d] = [a[i] + p / 3.0, b[i] - q / 3.0];
                [
                    0.4 * a[i] + 0.6 * c,
                    0.1 * a[i] + 0.6 * c + 0.3 * d,
                    0.3 * c + 0.6 * d + 0.1 * b[i],
                    0.6 * d + 0.4 * b[i],
                ]
            }
        };
    }
    out
}

/// The pieces as one spline at the edge's parameter.
fn spline(
    ends: &[f64],
    pieces: &[[[f64; 2]; 6]],
    dec: &mut Decider,
) -> Result<BSplineCurve, Refusal> {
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
    let mut knots = vec![exact(ends[0])?];
    for end in ends {
        knots.extend(vec![exact(*end)?; 5]);
    }
    knots.push(exact(ends[ends.len() - 1])?);
    let mut controls = vec![place(pieces[0][0])?];
    for uv in pieces.iter().flat_map(|piece| &piece[1..]) {
        controls.push(place(*uv)?);
    }
    let weights = vec![Rational::one().into(); controls.len()];
    BSplineCurve::new(5, knots, controls, weights, dec)
}
