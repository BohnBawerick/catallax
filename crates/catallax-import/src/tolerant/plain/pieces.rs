//! Composites: how the pieces of a composite curve or surface lie in the
//! parameters of the whole.
//!
//! ISO 10303-42 adds up the parameter lengths of a composite curve's segments.
//! A patch of a composite surface has a cell of its own, one wide each way.
//! The native charts and the plain reader both lay a composite out from here,
//! so a location means the same in both.

use super::*;
use crate::geometry_source::{TrimSelect, TrimmingPreference};

/// One piece on the whole's parameter.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    /// The segment or patch.
    pub entity: EntityId,
    /// The curve or surface it takes.
    pub parent: EntityId,
    /// Where it lies in the whole's parameter.
    pub whole: [Rational; 2],
    /// The parent's own parameter at both ends, in the whole's direction.
    pub run: [Rational; 2],
}
impl Piece {
    pub(crate) fn slope(&self) -> Rational {
        &(&self.run[1] - &self.run[0]) / &(&self.whole[1] - &self.whole[0])
    }
    /// The part of the whole a domain of the parent's covers, if any.
    pub(crate) fn within(&self, own: &[Option<Rational>; 2]) -> Option<[Option<Rational>; 2]> {
        let slope = self.slope();
        let there = |own: &Rational| &self.whole[0] + &(&(own - &self.run[0]) / &slope);
        let [mut low, mut high] = own.each_ref().map(|end| end.as_ref().map(there));
        if slope < Rational::zero() {
            std::mem::swap(&mut low, &mut high);
        }
        let low = low.map_or(self.whole[0].clone(), |low| low.max(self.whole[0].clone()));
        let high = high.map_or(self.whole[1].clone(), |high| {
            high.min(self.whole[1].clone())
        });
        (low < high).then_some([Some(low), Some(high)])
    }
    fn numbers(&self) -> Stretch {
        Stretch {
            whole: self.whole.each_ref().map(Rational::to_f64_nearest),
            run: self.run.each_ref().map(Rational::to_f64_nearest),
        }
    }
}

/// [`Piece`] in binary64.
#[derive(Clone, Copy, Debug)]
pub(super) struct Stretch {
    pub(super) whole: [f64; 2],
    pub(super) run: [f64; 2],
}
impl Stretch {
    pub(super) fn slope(&self) -> f64 {
        (self.run[1] - self.run[0]) / (self.whole[1] - self.whole[0])
    }
    pub(super) fn own(&self, whole: f64) -> f64 {
        self.run[0] + (whole - self.whole[0]) * self.slope()
    }
    pub(super) fn whole(&self, own: f64) -> f64 {
        rules::held(
            self.whole[0] + (own - self.run[0]) / self.slope(),
            self.whole,
        )
    }
    pub(super) fn span(&self) -> [f64; 2] {
        [self.run[0].min(self.run[1]), self.run[0].max(self.run[1])]
    }
    /// The parameter of the run that names the same place, or its nearer end.
    pub(super) fn on_run(&self, own: f64, period: Option<f64>) -> f64 {
        rules::on_run(self.span(), own, period)
    }
}

fn unbounded(what: &str) -> Error {
    catallax_numbers::Refusal::new(
        "import.geometry-parameter-mapping",
        format!("a piece of a composite is {what}"),
    )
    .into()
}
fn exact(value: f64) -> Result<Rational, Error> {
    Rational::from_f64_exact(value).ok_or_else(|| unbounded("not finite"))
}

impl PlainReader<'_> {
    /// The segments of a composite curve, in order. `depth` is how many forms
    /// hold the composite.
    pub(crate) fn segments(
        &self,
        segments: &[EntityId],
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Vec<Piece>, Error> {
        self.laid_out(segments, depth, dec)
    }
    pub(super) fn laid_out(
        &self,
        segments: &[EntityId],
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Vec<Piece>, Error> {
        let mut at = Rational::zero();
        let mut pieces = Vec::with_capacity(segments.len());
        for &entity in segments {
            let Geometry::CompositeSegment(_, same_sense, parent) =
                self.source.geometry(entity, dec)?
            else {
                return Err(unbounded("no segment"));
            };
            let mut runs = self.runs(parent, depth + 1, dec)?;
            if !same_sense {
                runs.reverse();
                runs.iter_mut().for_each(|run| run.reverse());
            }
            for run in runs {
                let length = (&run[1] - &run[0]).abs();
                if length.is_zero() {
                    continue;
                }
                let end = &at + &length;
                pieces.push(Piece {
                    entity,
                    parent,
                    whole: [at, end.clone()],
                    run,
                });
                at = end;
            }
        }
        if pieces.is_empty() {
            return Err(unbounded("of no length"));
        }
        Ok(pieces)
    }
    /// The part of its profile a swept surface has, where that is less than the
    /// whole turn of the curve it is written from.
    pub(crate) fn swept_arc(
        &self,
        surface: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Option<[Rational; 2]>, Error> {
        let surface = self.read_surface(surface, depth, dec)?;
        let Some([low, high]) = surface.and_then(|surface| surface.arc()) else {
            return Ok(None);
        };
        Ok(Some([exact(low)?, exact(high)?]))
    }
    /// The parameters a bounded curve runs over, from its start to its end: in
    /// two parts where it passes the start of a curve that closes.
    fn runs(
        &self,
        entity: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Vec<[Rational; 2]>, Error> {
        if depth > rules::NESTED {
            return Err(rules::too_deep(entity).into());
        }
        let Geometry::Curve(curve) = self.source.geometry(entity, dec)? else {
            return Err(unbounded("no curve"));
        };
        if let SourceCurve::Trimmed(parent, ends, same_sense, preference) = curve {
            let Some(basis) = self.read_curve(parent, depth + 1, dec)? else {
                return Err(unbounded("a curve this reader has no form for"));
            };
            let mut run = self.trimmed(&basis, &ends, preference, same_sense, dec)?;
            // The points are found in the reader's own parameter.
            let unit = rules::written_unit(&self.source.curve_inside(parent, |_| true, dec)?.0);
            for (end, written) in run.iter_mut().zip(&ends) {
                if let Some(TrimSelect::Parameter(_)) = rules::trim_end(written, preference) {
                    *end = &*end * &unit;
                }
            }
            let limits = basis.limits().filter(|_| basis.period().is_none());
            return within(on_arc(run, basis.arc(), basis.turn())?, limits);
        }
        if let Some((parent, _)) = curve.inside() {
            return self.runs(parent, depth + 1, dec);
        }
        Ok(vec![match curve {
            SourceCurve::BSpline(spline) => {
                knot_domain(&spline.knots, spline.degree, spline.controls.len(), dec)?
            }
            SourceCurve::Polyline(points) => {
                let last = i64::try_from(points.len()).unwrap_or(i64::MAX) - 1;
                [Rational::zero(), Rational::from_i64(last)]
            }
            SourceCurve::Composite(segments, _) => {
                let pieces = self.laid_out(&segments, depth, dec)?;
                let end = pieces.last().map(|piece| piece.whole[1].clone());
                [Rational::zero(), end.unwrap_or_else(Rational::zero)]
            }
            _ => return Err(unbounded("a curve without ends")),
        }])
    }
    /// The run a trim leaves of its basis, from its first end to its second.
    pub(super) fn trimmed(
        &self,
        basis: &PlainCurve,
        ends: &[Vec<TrimSelect>; 2],
        preference: TrimmingPreference,
        same_sense: bool,
        dec: &mut Decider,
    ) -> Result<[Rational; 2], Error> {
        let mut meter = Meter::default();
        let mut run = [Rational::zero(), Rational::zero()];
        for (value, end) in run.iter_mut().zip(ends) {
            *value = match rules::trim_end(end, preference) {
                Some(TrimSelect::Parameter(value)) => value.clone(),
                Some(TrimSelect::Point(point)) => {
                    let point = self.triple(*point, self.length, dec)?;
                    let at = basis.project(point, &mut meter);
                    meter.charge(dec)?;
                    exact(at)?
                }
                None => return Err(unbounded("a trim without ends")),
            };
        }
        let turn = basis.turn().or_else(|| {
            let [low, high] = basis.limits()?;
            basis.closes(&mut meter).then_some(high - low)
        });
        meter.charge(dec)?;
        turned(run, same_sense != basis.back, turn)
    }
    /// The patches of a composite surface with their runs in u and in v.
    pub(crate) fn patches(
        &self,
        rows: &[Vec<EntityId>],
        depth: usize,
        dec: &mut Decider,
    ) -> Result<Vec<[Piece; 2]>, Error> {
        // One wide, and shared by length where the run is in two parts.
        let cell = |index: usize, runs: Vec<[Rational; 2]>| {
            let mut at = Rational::from_i64(i64::try_from(index).unwrap_or(i64::MAX - 1));
            let lengths: Vec<Rational> = runs.iter().map(|run| (&run[1] - &run[0]).abs()).collect();
            let all = lengths
                .iter()
                .fold(Rational::zero(), |sum, length| &sum + length);
            let mut cells = Vec::with_capacity(runs.len());
            for (run, length) in std::iter::zip(runs, lengths) {
                if length.is_zero() {
                    continue;
                }
                let end = &at + &(&length / &all);
                cells.push(([at, end.clone()], run));
                at = end;
            }
            cells
        };
        let mut pieces = Vec::new();
        for (row, patches) in rows.iter().enumerate() {
            for (column, &entity) in patches.iter().enumerate() {
                let Geometry::SurfacePatch(parent, _, senses) =
                    self.source.geometry(entity, dec)?
                else {
                    return Err(unbounded("no patch"));
                };
                let [mut across, mut along] = self.patch_runs(parent, depth + 1, dec)?;
                for (runs, same_sense) in [(&mut across, senses[0]), (&mut along, senses[1])] {
                    if !same_sense {
                        runs.reverse();
                        runs.iter_mut().for_each(|run| run.reverse());
                    }
                }
                let (across, along) = (cell(row, across), cell(column, along));
                let piece = |(whole, run): &([Rational; 2], [Rational; 2])| Piece {
                    entity,
                    parent,
                    whole: whole.clone(),
                    run: run.clone(),
                };
                for u in &across {
                    pieces.extend(along.iter().map(|v| [piece(u), piece(v)]));
                }
            }
        }
        if pieces.is_empty() {
            return Err(unbounded("no patch"));
        }
        Ok(pieces)
    }
    /// The runs of a patch's surface in u and in v, as [`Self::runs`] gives a
    /// curve's.
    fn patch_runs(
        &self,
        parent: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<[Vec<[Rational; 2]>; 2], Error> {
        if depth > rules::NESTED {
            return Err(rules::too_deep(parent).into());
        }
        match self.source.geometry(parent, dec)? {
            Geometry::Surface(SourceSurface::RectangularTrim(inner, [u1, u2, v1, v2], senses)) => {
                let Some(surface) = self.read_surface(inner, depth + 1, dec)? else {
                    return Err(unbounded("a surface this reader has no form for"));
                };
                let mut meter = Meter::default();
                let (periods, limits) = (surface.periods(), surface.limits());
                let turns = surface.turns();
                let closes = surface.closes(&mut meter);
                meter.charge(dec)?;
                let run = |axis: usize, written: [Rational; 2]| {
                    let width = limits[axis]
                        .filter(|_| closes[axis])
                        .map(|[low, high]| high - low);
                    let run = turned(written, senses[axis], turns[axis].or(width))?;
                    let limits = limits[axis].filter(|_| periods[axis].is_none());
                    within(on_arc(run, limits, turns[axis])?, limits)
                };
                Ok([run(0, [u1, u2])?, run(1, [v1, v2])?])
            }
            Geometry::Surface(SourceSurface::CurveBounded(inner, ..)) => {
                self.patch_runs(inner, depth + 1, dec)
            }
            Geometry::Surface(SourceSurface::RectangularComposite(rows)) => {
                let columns = rows.first().map_or(0, Vec::len);
                Ok([rows.len(), columns].map(|count| {
                    let count = i64::try_from(count).unwrap_or(i64::MAX);
                    vec![[Rational::zero(), Rational::from_i64(count)]]
                }))
            }
            Geometry::Surface(SourceSurface::BSpline(spline)) => {
                let count = [
                    spline.controls.len(),
                    spline.controls.first().map_or(0, Vec::len),
                ];
                Ok([
                    vec![knot_domain(
                        &spline.knots[0],
                        spline.degree[0],
                        count[0],
                        dec,
                    )?],
                    vec![knot_domain(
                        &spline.knots[1],
                        spline.degree[1],
                        count[1],
                        dec,
                    )?],
                ])
            }
            _ => Err(unbounded("a surface without limits")),
        }
    }
}

/// [`rules::whole_turns`] on written numbers, which stay exact.
fn turned(
    mut run: [Rational; 2],
    forward: bool,
    turn: Option<f64>,
) -> Result<[Rational; 2], Error> {
    if let Some(turn) = turn {
        let near = run.each_ref().map(Rational::to_f64_nearest);
        let turns = rules::whole_turns(near, forward, turn, rules::ONE_POINT);
        let end = &mut run[usize::from(forward)];
        *end = &*end + &(&exact(turns)? * &exact(turn)?);
    }
    Ok(run)
}

/// A run of an arc on the turn the arc is read on ([`rules::same_place`]).
fn on_arc(
    run: [Rational; 2],
    arc: Option<[f64; 2]>,
    turn: Option<f64>,
) -> Result<[Rational; 2], Error> {
    let (Some(arc), Some(turn)) = (arc, turn) else {
        return Ok(run);
    };
    let [low, high] = [exact(arc[0])?, exact(arc[1])?];
    let place = |end: Rational| {
        let near = end.to_f64_nearest();
        let there = rules::same_place(arc, near, turn);
        if there < arc[0] || there > arc[1] {
            return Ok(end);
        }
        let turns = exact(((there - near) / turn).round())?;
        let end = &end + &(&turns * &exact(turn)?);
        Ok::<_, Error>(end.max(low.clone()).min(high.clone()))
    };
    let [from, to] = run;
    Ok([place(from)?, place(to)?])
}

/// A run in the parameters its curve has: in two parts, the first up to the
/// end it passes, where it goes over the start of one that closes.
fn within(run: [Rational; 2], limits: Option<[f64; 2]>) -> Result<Vec<[Rational; 2]>, Error> {
    let Some(limits) = limits else {
        return Ok(vec![run]);
    };
    let [low, high] = [exact(limits[0])?, exact(limits[1])?];
    let width = &high - &low;
    let [from, to] = run;
    // The part past the end is as far past the start.
    Ok(if from < high && high < to {
        vec![[from, high.clone()], [low, &to - &width]]
    } else if to < high && high < from {
        vec![[&from - &width, low], [high, to]]
    } else {
        vec![[from, to]]
    })
}

fn knot_domain(
    knots: &KnotData,
    degree: usize,
    count: usize,
    dec: &mut Decider,
) -> Result<[Rational; 2], Error> {
    let KnotReading { knots, kept } = readable_knots(knots, degree, count, dec).map_err(mapped)?;
    match (knots.get(degree), knots.get(kept.len())) {
        (Some(low), Some(high)) if low < high => Ok([low.clone(), high.clone()]),
        _ => Err(unbounded("a spline of no length")),
    }
}

impl PlainCurve {
    pub(super) fn composite(parts: Vec<(PlainCurve, Piece)>, angle: f64) -> Self {
        let parts: Vec<_> = parts
            .into_iter()
            .map(|(curve, piece)| (curve, piece.numbers()))
            .collect();
        let size = parts
            .iter()
            .map(|(curve, _)| curve.size)
            .fold(0.0, f64::max);
        Self::new(CurveForm::Pieces(parts), angle, size)
    }
    /// How many knot spans lie before a stretch of the curve, and in it.
    pub(super) fn spans_within(&self, [low, high]: [f64; 2]) -> [usize; 2] {
        match &self.form {
            CurveForm::Spline(knots, _) => {
                let ends = |index: &&usize| knots.knots[**index + 1] <= low;
                let before = knots.spans.iter().take_while(ends).count();
                let until = knots
                    .spans
                    .iter()
                    .take_while(|&&s| knots.knots[s] < high)
                    .count();
                [before, until.saturating_sub(before)]
            }
            CurveForm::Moved(curve, _) | CurveForm::Offset(curve, ..) => {
                curve.spans_within([low, high])
            }
            CurveForm::Pieces(parts) => {
                let count = |(curve, on): &(PlainCurve, Stretch)| curve.spans_within(on.span())[1];
                [0, parts.iter().map(count).sum()]
            }
            _ => [0, 1],
        }
    }
}

/// A parameter of the whole that an edge over the start of a closed composite
/// gives past its end.
pub(super) fn inside(parts: &[(PlainCurve, Stretch)], t: f64) -> f64 {
    parts
        .last()
        .map_or(t, |(_, on)| rules::over_the_start([0.0, on.whole[1]], t))
}
/// The part holding a parameter of the whole: at a joint, the one before.
pub(super) fn part(parts: &[(PlainCurve, Stretch)], t: f64) -> usize {
    parts
        .partition_point(|(_, on)| on.whole[1] < t)
        .min(parts.len() - 1)
}
pub(super) fn piece_chart(parts: &[(PlainCurve, Stretch)], t: f64) -> usize {
    let index = part(parts, t);
    let before: usize = parts[..index]
        .iter()
        .map(|(curve, on)| curve.spans_within(on.span())[1])
        .sum();
    let (curve, on) = &parts[index];
    before
        + curve
            .chart(on.own(t))
            .saturating_sub(curve.spans_within(on.span())[0])
}
pub(super) fn nearest_piece(parts: &[(PlainCurve, Stretch)], target: V3, meter: &mut Meter) -> f64 {
    let mut best = (f64::INFINITY, 0.0);
    for (curve, on) in parts {
        let own = on.on_run(curve.project(target, meter), curve.period());
        let gap = norm(sub(curve.evaluate(own, meter)[0], target));
        if gap < best.0 {
            best = (gap, on.whole(own));
        }
    }
    best.1
}

/// One patch of a composite surface and its cell.
#[derive(Debug)]
pub(super) struct Patch {
    surface: PlainSurface,
    on: [Stretch; 2],
}
impl Patch {
    pub(super) fn new(surface: PlainSurface, pieces: &[Piece; 2]) -> Self {
        Self {
            surface,
            on: pieces.each_ref().map(Piece::numbers),
        }
    }
    pub(super) fn end(&self) -> [f64; 2] {
        self.on.map(|on| on.whole[1])
    }
    pub(super) fn size(&self) -> f64 {
        self.surface.size
    }
    pub(super) fn price(&self) -> u64 {
        self.surface.price
    }
    pub(super) fn charts(&self) -> usize {
        self.surface.charts()
    }
    fn own(&self, uv: [f64; 2]) -> [f64; 2] {
        [self.on[0].own(uv[0]), self.on[1].own(uv[1])]
    }
}
/// The patch holding a location: at a joint, the one before.
fn patch(patches: &[Patch], uv: [f64; 2]) -> usize {
    patches
        .iter()
        .position(|patch| uv[0] <= patch.end()[0] && uv[1] <= patch.end()[1])
        .unwrap_or(patches.len() - 1)
}
pub(super) fn patch_chart(patches: &[Patch], uv: [f64; 2]) -> usize {
    let index = patch(patches, uv);
    let before: usize = patches[..index].iter().map(|p| p.surface.charts()).sum();
    before + patches[index].surface.chart(patches[index].own(uv))
}
pub(super) fn patch_point(patches: &[Patch], uv: [f64; 2]) -> [V3; 3] {
    let patch = &patches[patch(patches, uv)];
    let [point, along, over] = patch.surface.value(patch.own(uv));
    [
        point,
        scale(along, patch.on[0].slope()),
        scale(over, patch.on[1].slope()),
    ]
}
/// A start for the search on the whole: the nearest of what each patch finds.
pub(super) fn nearest_patch(patches: &[Patch], target: V3, meter: &mut Meter) -> [f64; 2] {
    let mut best = (f64::INFINITY, [0.0; 2]);
    for patch in patches {
        let found = patch.surface.project(target, None, meter);
        let periods = patch.surface.periods();
        let own = [0, 1].map(|axis| patch.on[axis].on_run(found.uv[axis], periods[axis]));
        let gap = norm(sub(patch.surface.evaluate(own, meter)[0], target));
        if gap < best.0 {
            best = (gap, [0, 1].map(|axis| patch.on[axis].whole(own[axis])));
        }
    }
    best.1
}
