//! A surface with where it closes and ends, and the feet of an edge's points on it.
use std::borrow::Cow;

use catallax_numbers::{Decider, Refusal};
use catallax_shapes::binary64::{CurveForm, SurfaceForm};
use catallax_topology::{Sense, face_region};

use super::{
    imported::SurfaceSamples,
    region::{Limits, distance, failure},
    turning::ends_apart,
};

type P = [f64; 3];
type Uv = [f64; 2];

/// How far a point of an exact edge may be from its place, by rounding alone.
pub(crate) const SAME_MM: f64 = 1e-6;

/// Where a curve can turn sharply.
fn curve_corners(curve: &CurveForm) -> Vec<f64> {
    match curve {
        CurveForm::Spline(strand, _) => strand.net().axis(0).corners(),
        CurveForm::Offset(basis, ..) => curve_corners(basis),
        CurveForm::Line(..) | CurveForm::Conic(..) => Vec::new(),
    }
}

/// Where a surface can turn sharply along one axis, all the way across.
fn surface_corners(surface: &SurfaceForm, axis: usize) -> Vec<f64> {
    match (surface, axis) {
        (SurfaceForm::Spline(net, _), _) => net.axis(axis).corners(),
        (SurfaceForm::Extruded(curve, _), 0) | (SurfaceForm::Revolved(curve, ..), 1) => {
            curve_corners(curve)
        }
        (SurfaceForm::Offset(basis, _), _) => surface_corners(basis, axis),
        _ => Vec::new(),
    }
}

/// Whether any part of a surface was set off. Only then can it break off along a line.
fn is_set_off(surface: &SurfaceForm) -> bool {
    match surface {
        SurfaceForm::Offset(..) => true,
        SurfaceForm::Extruded(profile, _) | SurfaceForm::Revolved(profile, ..) => {
            matches!(profile, CurveForm::Offset(..))
        }
        SurfaceForm::Round(..) | SurfaceForm::Spline(..) => false,
    }
}

/// A surface as it was before any part of it was set off, if one was.
fn without_offset(surface: &SurfaceForm) -> Option<SurfaceForm> {
    fn curve(set_off: &CurveForm) -> Option<CurveForm> {
        match set_off {
            CurveForm::Offset(basis, ..) => Some(curve(basis).unwrap_or_else(|| (**basis).clone())),
            _ => None,
        }
    }
    match surface {
        SurfaceForm::Offset(basis, _) => {
            Some(without_offset(basis).unwrap_or_else(|| (**basis).clone()))
        }
        SurfaceForm::Extruded(profile, along) => {
            Some(SurfaceForm::Extruded(curve(profile)?, *along))
        }
        SurfaceForm::Revolved(profile, frame, part) => {
            Some(SurfaceForm::Revolved(curve(profile)?, *frame, *part))
        }
        _ => None,
    }
}

/// The same curve with an end where it starts, not going on from there.
fn cut_curve(curve: &mut CurveForm) {
    match curve {
        CurveForm::Spline(_, turn) => *turn = None,
        CurveForm::Offset(basis, ..) => cut_curve(basis),
        CurveForm::Line(..) | CurveForm::Conic(..) => {}
    }
}

/// The same surface with two ends along an axis, where splines close it.
fn cut_surface(surface: &mut SurfaceForm, axis: usize) {
    match (surface, axis) {
        (SurfaceForm::Spline(_, turns), _) => turns[axis] = None,
        (SurfaceForm::Extruded(curve, _), 0) | (SurfaceForm::Revolved(curve, ..), 1) => {
            cut_curve(curve);
        }
        (SurfaceForm::Offset(basis, _), _) => cut_surface(basis, axis),
        _ => {}
    }
}

/// How many places along each parameter a first search on a surface begins from.
const FIRST: u64 = 6;

/// A surface, and where each parameter closes and ends.
pub(crate) struct Chart<'a> {
    pub form: Cow<'a, SurfaceForm>,
    /// For each parameter along which the surface closes on itself, where a turn
    /// starts and its width.
    seams: Limits,
    /// The finite limits of its parameters.
    pub limits: Limits,
    /// Where a point of the face is looked for.
    pub region: [[f64; 2]; 2],
    /// How far the face itself says that it may be off.
    pub off: f64,
}

impl<'a> Chart<'a> {
    /// For a face whose edges and corners are known to a tolerance, with its sense and the
    /// points that each edge goes through as the face's loops go along it.
    pub fn new(
        form: &'a SurfaceForm,
        tolerance: f64,
        (sense, edges): (Sense, &[Vec<P>]),
        dec: &mut Decider,
    ) -> Result<Self, Refusal> {
        let limits = form
            .limits()
            .map(|range| range.filter(|[low, high]| low < high && (high - low).is_finite()));
        let mut chart = Self {
            form: Cow::Borrowed(form),
            seams: [None; 2],
            limits,
            region: face_region(form, [None; 2], edges.iter().flatten().copied()),
            off: 0.0,
        };
        let mut seams = [None; 2];
        for (axis, seam) in seams.iter_mut().enumerate() {
            let turn = form.periods()[axis];
            let Some([low, high]) = limits[axis] else {
                *seam = turn.map(|period| [0.0, period]);
                continue;
            };
            // Sides that the form itself takes for one may be apart by a file's digits.
            let apart = ends_apart(&chart, (axis, limits), dec)?
                .filter(|ends| turn.is_some() || ends.meet(tolerance));
            let slit = match &apart {
                Some(ends) if ends.gap > SAME_MM => chart.slit(axis, (sense, edges), dec)?,
                _ => None,
            };
            if let Some(cut) = slit {
                chart.form = Cow::Owned(cut);
            } else if turn.is_some() || apart.is_some() {
                *seam = Some([low, turn.unwrap_or(high - low)]);
            }
        }
        chart.seams = seams;
        Ok(chart)
    }

    /// The same surface with two ends along a parameter, where its two ends nearly meet and
    /// are the two sides of a slit. `None` where they are one and the face goes on over them.
    ///
    /// Two sides of a slit each have an edge of the face, and not one that both share. After
    /// a cut the face may keep only one of the two: it then stops at that edge, and none of
    /// its edges goes over the join.
    fn slit(
        &self,
        axis: usize,
        (sense, edges): (Sense, &[Vec<P>]),
        dec: &mut Decider,
    ) -> Result<Option<SurfaceForm>, Refusal> {
        let Some(ends) = self.limits[axis] else {
            return Ok(None);
        };
        let mut form = (*self.form).clone();
        cut_surface(&mut form, axis);
        let cut = Self {
            form: Cow::Owned(form),
            seams: [None; 2],
            ..*self
        };
        let half = (ends[1] - ends[0]) / 2.0;
        // Whether an edge lies along each end, whether the face is on the outer side of one,
        // and whether an edge goes over the join.
        let (mut along, mut outside, mut over) = ([false; 2], false, false);
        let mut near = None;
        for edge in edges {
            // Which end the edge has left.
            let mut left = [false; 2];
            let mut feet: Vec<Uv> = Vec::with_capacity(edge.len());
            for (at, point) in edge.iter().enumerate() {
                let (uv, _) = cut.foot(*point, near, SAME_MM, dec)?;
                near = Some(uv);
                let [low, high] = ends.map(|end| {
                    let mut at = uv;
                    at[axis] = end;
                    cut.form.point(at)
                });
                // Where the two meet, as at a pole, a point is on both.
                let off = (distance(low, high) / 4.0).max(SAME_MM);
                left[0] |= distance(*point, low) > off;
                left[1] |= distance(*point, high) > off;
                if let Some(last) = feet.last()
                    && (uv[axis] - last[axis]).abs() > half
                {
                    let from = edge[at - 1];
                    let middle = std::array::from_fn(|i| (from[i] + point[i]) / 2.0);
                    let (by, _) = cut.foot(middle, None, SAME_MM, dec)?;
                    let [low, high] = [uv, *last].map(|uv| uv[axis]);
                    over |= !(low.min(high)..=low.max(high)).contains(&by[axis]);
                }
                feet.push(uv);
            }
            if left[0] != left[1] {
                let end = usize::from(left[0]);
                along[end] = true;
                // The face is to the left of its edges, with its own normal up.
                let way = feet[feet.len() - 1][1 - axis] - feet[0][1 - axis];
                let inwards = (axis == end) != (way > 0.0);
                outside |= inwards != (sense == Sense::Same);
            }
        }
        let slit = along == [true; 2] || along != [false; 2] && !outside && !over;
        Ok(slit.then(|| cut.form.into_owned()))
    }
    pub fn periods(&self) -> [Option<f64>; 2] {
        self.seams.map(|seam| seam.map(|[_, width]| width))
    }
    /// How far each parameter goes, where that is finite.
    pub fn whole(&self) -> Limits {
        let turn = |axis: usize| self.seams[axis].map(|[low, width]| [low, low + width]);
        std::array::from_fn(|axis| self.limits[axis].or(turn(axis)))
    }
    /// A parameter past either end of a closed one is read a turn back, and one past
    /// an open end by rounding alone at that end.
    pub fn wrap(&self, mut uv: Uv) -> Uv {
        for ((value, seam), limits) in uv.iter_mut().zip(self.seams).zip(self.limits) {
            if let Some([low, width]) = seam {
                if !(low..=low + width).contains(value) {
                    *value = low + (*value - low).rem_euclid(width);
                }
            } else if let Some([low, high]) = limits {
                let slack = 1e-12 * (high - low + low.abs());
                if (low - slack..=high + slack).contains(value) {
                    *value = value.clamp(low, high);
                }
            }
        }
        uv
    }
    /// Where an edge comes next that goes on as it went between two feet, each with its
    /// fraction of the way.
    ///
    /// A surface that folds over itself has two places for each point beside the fold,
    /// and an edge crosses the fold where the two are one. Steps from the foot before it
    /// can end on either side. Those from here end on the side that the edge goes on to.
    fn ahead(&self, [(a, from), (b, to)]: [(f64, Uv); 2], fraction: f64) -> Uv {
        // A step much longer than the last says little of where it ends.
        let part = ((fraction - b) / (b - a)).clamp(0.0, 2.0);
        let periods = self.periods();
        std::array::from_fn(|axis| {
            let mut step = to[axis] - from[axis];
            if let Some(period) = periods[axis] {
                step -= (step / period).round() * period;
            }
            let next = to[axis] + part * step;
            match (periods[axis], self.limits[axis]) {
                (None, Some([low, high])) => next.clamp(low, high),
                _ => next,
            }
        })
    }
    /// The nearest place to a point and how far off it is: the one that steps from a
    /// place near it lead to, or where that is further off than `missed` the nearest
    /// there is. With no place near it known, steps from the nearest of a few places on
    /// the face find it, unless they end too far off the point.
    pub fn foot(
        &self,
        target: P,
        near: Option<Uv>,
        missed: f64,
        dec: &mut Decider,
    ) -> Result<(Uv, f64), Refusal> {
        /// A place this much of `missed` off or less is the one that is meant.
        const WELL: f64 = 1.0 / 64.0;
        let near = near.map(|near| self.wrap(near));
        // A search of the whole surface keeps what it reads of a spline, which is many
        // times the spline itself.
        let first = match near {
            None if !matches!(*self.form, SurfaceForm::Round(..)) && !self.breaks_off() => {
                dec.charge_traversal(FIRST * FIRST)?;
                self.nearest_of_a_few(target)
            }
            _ => None,
        };
        let mut refused = None;
        let mut pay = || {
            refused = dec.charge_traversal(1).err();
            refused.is_none()
        };
        let beside = near.and_then(|near| self.form.nearest_by(near, target, &mut pay));
        // Steps over a line where the surface breaks off can settle on the wrong side.
        let mut beside = beside;
        if let Some((near, by)) = near.zip(beside)
            && by.gap > missed * WELL
        {
            for start in self.sides(near, by.uv) {
                let other = self.form.nearest_by(start, target, &mut pay);
                beside = [beside, other]
                    .into_iter()
                    .flatten()
                    .filter(|at| at.settled)
                    .reduce(|a, b| if b.gap < a.gap - SAME_MM { b } else { a });
            }
        }
        let from_first = first
            .and_then(|first| self.form.nearest_by(first, target, &mut pay))
            .filter(|by| by.gap <= missed / 2.0);
        let found = match beside.or(from_first) {
            Some(by) if by.settled && by.gap <= missed => Some(by),
            _ => self
                .form
                .nearest(self.region, target, near, &mut pay)
                .map(|found| found.at),
        };
        if let Some(refusal) = refused {
            return Err(refusal);
        }
        dec.check_deadline()?;
        found
            .map(|at| (at.uv, at.gap))
            .filter(|(uv, _)| uv.iter().all(|value| value.is_finite()))
            .ok_or_else(|| failure("an edge has no place on its face"))
    }
    /// Whether the surface can break off along a line.
    fn breaks_off(&self) -> bool {
        [0, 1].iter().any(|axis| !self.breaks(*axis).is_empty())
    }
    /// The place nearest to a point of a few that lie evenly over the face's own part.
    fn nearest_of_a_few(&self, target: P) -> Option<Uv> {
        let place = |[low, high]: [f64; 2], step: u64| {
            low + (high - low) * (step as f64 + 0.5) / FIRST as f64
        };
        (0..FIRST * FIRST)
            .map(|i| [(self.region[0], i % FIRST), (self.region[1], i / FIRST)])
            .map(|at| at.map(|(range, step)| place(range, step)))
            .map(|uv| (distance(self.form.point(uv), target), uv))
            .min_by(|a, b| a.0.total_cmp(&b.0))
            .filter(|(gap, _)| gap.is_finite())
            .map(|(_, uv)| uv)
    }
    /// Places beside a first one, on either side of the lines where the surface can break
    /// off: those between it and a second one, and the next line either way.
    fn sides(&self, near: Uv, by: Uv) -> Vec<Uv> {
        const BESIDE: f64 = 1.0 / 256.0;
        let mut starts = Vec::new();
        for axis in 0..2 {
            let (first, last) = (near[axis].min(by[axis]), near[axis].max(by[axis]));
            let breaks = self.breaks(axis);
            let from = breaks.partition_point(|at| *at < first).saturating_sub(1);
            let to = (breaks.partition_point(|at| *at <= last) + 1).min(breaks.len());
            let [low, high] = self.region[axis];
            let step = (high - low) * BESIDE;
            for at in &breaks[from..to] {
                starts.extend([at - step, at + step].map(|at| {
                    let mut uv = near;
                    uv[axis] = at.clamp(low, high);
                    uv
                }));
            }
        }
        starts
    }
}

impl SurfaceSamples for Chart<'_> {
    fn corners(&self, axis: usize) -> Vec<f64> {
        surface_corners(&self.form, axis)
    }
    fn breaks(&self, axis: usize) -> Vec<f64> {
        if is_set_off(&self.form) {
            surface_corners(&self.form, axis)
        } else {
            Vec::new()
        }
    }
    fn bridge(&self, axis: usize, own: [f64; 2], across: [f64; 2]) -> bool {
        let Some(basis) = without_offset(&self.form) else {
            return false;
        };
        // The two sides of a tear have the straight way between them put in, and the
        // face then says that it may be off by as much.
        [0.0, 0.25, 0.5, 0.75, 1.0].iter().all(|station| {
            let at = |part: f64| {
                let mut uv = [across[0] + (across[1] - across[0]) * station; 2];
                uv[axis] = own[0] + (own[1] - own[0]) * part;
                basis.point(self.wrap(uv))
            };
            let [from, to] = [at(0.0), at(1.0)];
            distance(from, to) <= self.off
                && [0.25, 0.5, 0.75].iter().all(|part| {
                    let straight = std::array::from_fn(|i| from[i] + (to[i] - from[i]) * part);
                    distance(at(*part), straight) <= SAME_MM
                })
        })
    }
    fn pieces(&self, axis: usize, range: [f64; 2]) -> Vec<f64> {
        self.form.breaks(axis, range)
    }
    fn position(&self, uv: Uv, dec: &mut Decider) -> Result<P, Refusal> {
        dec.check_deadline()?;
        let point = self.form.point(self.wrap(uv));
        if point.iter().all(|value| value.is_finite()) {
            Ok(point)
        } else {
            Err(failure("a sampled point is not finite"))
        }
    }
    fn normal(&self, uv: Uv, _: &mut Decider) -> Result<P, Refusal> {
        self.form
            .normal(self.wrap(uv))
            .ok_or_else(|| failure("a sampled normal collapsed"))
    }
}

/// The place whole turns away that is nearest to another.
pub(crate) fn unrolled(periods: [Option<f64>; 2], mut uv: Uv, near: Uv) -> Uv {
    for (axis, period) in periods.into_iter().enumerate() {
        if let Some(period) = period {
            uv[axis] += ((near[axis] - uv[axis]) / period).round() * period;
        }
    }
    uv
}

/// Goes along the edges of a loop, given by their samples in the order that the loop
/// comes to them, and has each sample's foot read from the ones before it. The first
/// edge is read from its middle outwards, so that no search from nothing begins at a
/// corner, where two parts of the surface can be as near.
///
/// `read` gets which edge it is, the sample with its fraction of the way, and the place
/// to look from. It is asked again for the samples of the first edge, and has to
/// remember them.
pub(crate) fn follow_feet<S: Copy>(
    chart: &Chart<'_>,
    edges: impl IntoIterator<Item = Vec<(f64, S)>>,
    mut read: impl FnMut(usize, (f64, S), Option<Uv>, &mut Decider) -> Result<Uv, Refusal>,
    dec: &mut Decider,
) -> Result<(), Refusal> {
    // A formula has one place for a point whatever the start.
    let folds = !matches!(*chart.form, SurfaceForm::Round(..));
    let mut last: Option<Uv> = None;
    for (edge, own) in edges.into_iter().enumerate() {
        let mut follow = |samples: &mut dyn Iterator<Item = (f64, S)>,
                          mut near: Option<Uv>,
                          dec: &mut Decider| {
            // The two feet before, at two places of the edge: samples in a piece that is
            // as short as rounding are at one.
            let mut before: [Option<(f64, Uv)>; 2] = [None; 2];
            for sample in samples {
                if let ([Some(a), Some(b)], true) = (before, folds) {
                    near = Some(chart.ahead([a, b], sample.0));
                }
                let uv = read(edge, sample, near, dec)?;
                let known = before[1]
                    .filter(|(at, _)| (*at - sample.0).abs() > 0.0)
                    .or(before[0]);
                before = [known, Some((sample.0, uv))];
                near = Some(uv);
            }
            Ok::<_, Refusal>(near)
        };
        if last.is_none() {
            let (first, rest) = own.split_at(own.len() / 2);
            // Back from the middle, and then on from there with those feet known.
            let mut back = rest.iter().take(1).chain(first.iter().rev()).copied();
            follow(&mut back, None, dec)?;
        }
        last = follow(&mut own.into_iter(), last, dec)?;
    }
    Ok(())
}
