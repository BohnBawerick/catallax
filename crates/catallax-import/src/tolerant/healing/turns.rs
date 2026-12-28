//! Whether the loops of a face go round it the way its normal says.
//!
//! STEP states a face twice over: the sense gives its normal, and the loops, each
//! with the flag of its bound, go round it with the face on the left as seen from
//! there (ISO 10303-42, `face_bound`). Writers get the flag wrong. Most often it
//! is on a ring, where nothing else in the file seems to mind: the loops then
//! bound what the face leaves of the ring.
//!
//! Where the loops enclose the face in the surface's own parameters, their signed
//! area tells which way they go, and so whether the two statements agree. A
//! surface that closes both ways is parted in two by its loops, and either part
//! is a face. There a seam tells: an edge that the loops travel both ways lies in
//! the face, and with it they enclose the face like any other.
use std::sync::Arc;

use super::super::TolerantFace;
use super::super::plain::{Meter, PlainReader, PlainSurface};
use super::wire::{plain_curve, readable};
use super::*;

/// Stretches of an edge that are read at least.
const STEPS: u32 = 16;
/// How often a stretch is halved where its ends are far apart on the surface.
const HALVED: u32 = 12;
/// The share of its box that an area is more than.
const LEAST: f64 = 1e-6;

type Uv = [f64; 2];

fn surface_of(
    face: &TolerantFace,
    reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<Option<Arc<PlainSurface>>, Error> {
    let found = match (&face.surface, reader) {
        (Surface::Retained(source), Some(reader)) => {
            readable(reader.surface(source.entity(), dec))?
        }
        (Surface::Retained(source), None) => {
            let Some(angles) = readable(source.angles().map_err(Error::from))? else {
                return Ok(None);
            };
            let mut reader = PlainReader::new(source.source(), source.length_mm(), &angles);
            readable(reader.surface(source.entity(), dec))?
        }
        (surface, _) => Some(PlainSurface::recognized(surface).map(Arc::new)),
    };
    Ok(found.flatten())
}

/// Whether the loops of a face, as the flags of its bounds turn them, agree with
/// its sense. `None` where the loops do not tell. With `shut`, only a surface that
/// closes both ways is asked: any other shows a loop that goes the wrong way as
/// soon as it is used.
pub(super) fn agree(
    body: &TolerantBody,
    face: &TolerantFace,
    shut: bool,
    mut reader: Option<&mut PlainReader<'_>>,
    dec: &mut Decider,
) -> Result<Option<bool>, Error> {
    let uses = || face.loops.iter().flat_map(|bound| &bound.edges);
    let mut count = BTreeMap::<usize, u32>::new();
    for usage in uses() {
        dec.charge_work(1)?;
        *count.entry(usage.edge).or_default() += 1;
    }
    let seam = count.values().any(|count| *count > 1);
    if shut && !seam
        || face.loops.iter().any(|bound| bound.edges.is_empty())
        || uses().any(|usage| body.edges[usage.edge].degenerate)
    {
        return Ok(None);
    }
    let Some(surface) = surface_of(face, reader.as_deref_mut(), dec)? else {
        return Ok(None);
    };
    let mut meter = Meter::default();
    let turns = surface.wraps(&mut meter);
    let poles = surface.poles(&mut meter);
    let closed = surface.shuts(&poles, &mut meter);
    if closed && !seam || shut && !closed {
        meter.charge(dec)?;
        return Ok(None);
    }
    let mut read = Outline {
        surface: &surface,
        poles: &poles,
        turns,
        meter,
        area: [0.0; 2],
        ends: [[f64::INFINITY, f64::NEG_INFINITY]; 2],
        last: None,
        went: [0.0; 2],
        pole: None,
        at_pole: false,
    };
    let mut wound = [0.0_f64; 2];
    let mut goes_round = [false; 2];
    // The parameter that has no value at a pole.
    let mut free = None;
    for bound in &face.loops {
        let mut row: Vec<(usize, bool)> = bound
            .edges
            .iter()
            .map(|usage| (usage.edge, usage.forward == bound.orientation))
            .collect();
        if !bound.orientation {
            row.reverse();
        }
        // It starts where both parameters have a value.
        let Some(first) = row.iter().position(|(edge, forward)| {
            let v = body.edges[*edge].vertices[usize::from(!forward)];
            let p = &body.vertices[v].source.point;
            surface
                .pole_at(p.each_ref().map(Rational::to_f64_nearest), &poles)
                .is_none()
        }) else {
            return Ok(None);
        };
        row.rotate_left(first);
        (read.last, read.went, read.pole) = (None, [0.0; 2], None);
        let mut start = None;
        for (edge, forward) in row {
            let edge = &body.edges[edge];
            let ends = edge.vertices.map(|v| &body.vertices[v].source.point);
            let closed = edge.vertices[0] == edge.vertices[1];
            let reader = reader.as_deref_mut();
            let Some((curve, range)) = plain_curve(edge, ends, closed, reader, dec)? else {
                return Ok(None);
            };
            let [from, to] = if forward { range } else { [range[1], range[0]] };
            let mut at = from;
            let p = curve.point(from, &mut read.meter).0;
            if read.step(p) != Some(true) {
                return Ok(None);
            }
            start = start.or(read.last);
            for k in 1..=STEPS {
                let goal = from + (to - from) * f64::from(k) / f64::from(STEPS);
                let mut halved = 0;
                let mut next = goal;
                let mut whole = true;
                loop {
                    let p = curve.point(next, &mut read.meter).0;
                    match read.step(p) {
                        Some(true) if whole => break,
                        Some(true) => (at, next, halved, whole) = (next, goal, 0, true),
                        Some(false) if halved < HALVED => {
                            (next, halved) = (at + 0.5 * (next - at), halved + 1);
                            whole = false;
                        }
                        _ => return Ok(None),
                    }
                }
                at = goal;
            }
            read.meter.charge(dec)?;
        }
        let (Some(start), Some(end), false) = (start, read.last, read.at_pole) else {
            return Ok(None);
        };
        if let Some((axis, value)) = read.pole {
            // Along a pole the other parameter goes by what brings the loop home.
            let other = 1 - axis;
            if free.is_some_and(|free| free != other) {
                return Ok(None);
            }
            free = Some(other);
            let sign = if other == 0 { 1.0 } else { -1.0 };
            read.area[other] += sign * value * read.went[other];
            continue;
        }
        let round: Uv = std::array::from_fn(|i| {
            turns[i].map_or(0.0, |turn| ((end[i] - start[i]) / turn).round())
        });
        let home: Uv =
            std::array::from_fn(|i| start[i] + turns[i].map_or(0.0, |turn| round[i] * turn));
        read.take(home);
        for i in 0..2 {
            wound[i] += round[i];
            goes_round[i] |= round[i] != 0.0;
        }
    }
    // Loops that go round one parameter enclose the face between them where the
    // other goes on for ever. Then only the area against that one is the face's.
    let round = |i: usize| goes_round[i] || free == Some(i);
    let against = usize::from(round(1));
    if round(0) && round(1)
        || wound[against] != 0.0
        || goes_round[against] && turns[1 - against].is_some()
    {
        return Ok(None);
    }
    let area = read.area[against];
    let wide = read.ends.map(|[low, high]| high - low);
    if area.is_nan() || area.abs() <= LEAST * wide[0] * wide[1] {
        return Ok(None);
    }
    Ok(Some(
        (area > 0.0) == (face.same_sense != surface.faces_back()),
    ))
}

/// Loops followed in the parameters of a surface, past the turns of one that closes.
struct Outline<'a> {
    surface: &'a PlainSurface,
    poles: &'a [([f64; 3], usize)],
    turns: [Option<f64>; 2],
    meter: Meter,
    /// The area under the loops against the first parameter, and against the second.
    area: Uv,
    ends: [Uv; 2],
    last: Option<Uv>,
    /// How far this loop went in each parameter, but for its way along a pole.
    went: Uv,
    /// The parameter that keeps its value at the pole that this loop goes through, and
    /// the value.
    pole: Option<(usize, f64)>,
    at_pole: bool,
}

impl Outline<'_> {
    /// Goes on to a point, where it is near enough to the last to tell the way. `None`
    /// where nothing tells it, as for a loop that goes through two poles.
    fn step(&mut self, p: [f64; 3]) -> Option<bool> {
        let on_pole = self.surface.pole_at(p, self.poles);
        if on_pole.is_some() && self.at_pole {
            return Some(true);
        }
        let seed = self.last.filter(|_| !self.at_pole);
        let seed = seed.map(|last| self.surface.inside(last));
        let found = self.surface.project(p, seed, &mut self.meter);
        if !found.uv.iter().all(|x| x.is_finite()) {
            return None;
        }
        let Some(last) = self.last else {
            self.take(found.uv);
            return Some(true);
        };
        if let Some(axis) = on_pole {
            if self.pole.is_some() {
                return None;
            }
            let mut uv = last;
            uv[axis] = found.uv[axis];
            self.take(uv);
            (self.pole, self.at_pole) = (Some((axis, uv[axis])), true);
            return Some(true);
        }
        if let (Some((axis, value)), true) = (self.pole, self.at_pole) {
            // The loop leaves it at some other place of the other parameter.
            let mut from = found.uv;
            from[axis] = value;
            self.last = Some(from);
            self.at_pole = false;
            self.take(found.uv);
            return Some(true);
        }
        let uv: Uv = std::array::from_fn(|i| {
            found.uv[i]
                + self.turns[i].map_or(0.0, |turn| ((last[i] - found.uv[i]) / turn).round() * turn)
        });
        let near =
            (0..2).all(|i| self.turns[i].is_none_or(|turn| (uv[i] - last[i]).abs() <= 0.25 * turn));
        if near {
            self.take(uv);
        }
        Some(near)
    }
    fn take(&mut self, uv: Uv) {
        if let Some(last) = self.last {
            self.area[0] -= 0.5 * (last[1] + uv[1]) * (uv[0] - last[0]);
            self.area[1] += 0.5 * (last[0] + uv[0]) * (uv[1] - last[1]);
        }
        for i in 0..2 {
            self.went[i] += self.last.map_or(0.0, |last| uv[i] - last[i]);
            self.ends[i] = [self.ends[i][0].min(uv[i]), self.ends[i][1].max(uv[i])];
        }
        self.last = Some(uv);
    }
}
