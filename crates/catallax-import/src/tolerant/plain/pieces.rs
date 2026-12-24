//! Composites: how the pieces of a composite curve or surface lie in the
//! parameters of the whole.
//!
//! ISO 10303-42 adds up the parameter lengths of a composite curve's segments.
//! A patch of a composite surface has a cell of its own, one wide each way.
//! The native charts and the plain reader both lay a composite out from here,
//! so a location means the same in both.

use super::*;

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
        (self.whole[0] + (own - self.run[0]) / self.slope()).clamp(self.whole[0], self.whole[1])
    }
    pub(super) fn span(&self) -> [f64; 2] {
        [self.run[0].min(self.run[1]), self.run[0].max(self.run[1])]
    }
    /// The parameter of the run that names the same place, or its nearer end.
    pub(super) fn on_run(&self, own: f64, period: Option<f64>) -> f64 {
        let [low, high] = self.span();
        let Some(period) = period else {
            return own.clamp(low, high);
        };
        let own = low + (own - low).rem_euclid(period);
        if own - high > low + period - own {
            low
        } else {
            own.min(high)
        }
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
    /// The segments of a composite curve, in order.
    pub(crate) fn segments(
        &self,
        segments: &[EntityId],
        dec: &mut Decider,
    ) -> Result<Vec<Piece>, Error> {
        self.laid_out(segments, 0, dec)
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
            let mut run = self.run(parent, depth + 1, dec)?;
            if !same_sense {
                run.reverse();
            }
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
        if pieces.is_empty() {
            return Err(unbounded("of no length"));
        }
        Ok(pieces)
    }
    /// The parameters a bounded curve runs over, from its start to its end.
    fn run(
        &self,
        mut entity: EntityId,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<[Rational; 2], Error> {
        for _ in depth..=WRAPPERS {
            let Geometry::Curve(curve) = self.source.geometry(entity, dec)? else {
                return Err(unbounded("no curve"));
            };
            match curve {
                SourceCurve::SurfaceCurve(parent, ..)
                | SourceCurve::Replica(parent, _)
                | SourceCurve::Offset3d(parent, ..) => entity = parent,
                SourceCurve::BSpline(spline) => {
                    return knot_domain(&spline.knots, spline.degree, spline.controls.len(), dec);
                }
                SourceCurve::Polyline(points) => {
                    let last = i64::try_from(points.len()).unwrap_or(i64::MAX) - 1;
                    return Ok([Rational::zero(), Rational::from_i64(last)]);
                }
                SourceCurve::Composite(segments, _) => {
                    let pieces = self.laid_out(&segments, depth, dec)?;
                    let end = pieces.last().map(|piece| piece.whole[1].clone());
                    return Ok([Rational::zero(), end.unwrap_or_else(Rational::zero)]);
                }
                SourceCurve::Trimmed(parent, ends, same_sense, _) => {
                    return self.trimmed_run(parent, &ends, same_sense, depth, dec);
                }
                _ => return Err(unbounded("a curve without ends")),
            }
        }
        Err(unbounded("nested too deep"))
    }
    /// A trim's written parameters, or those of its points.
    fn trimmed_run(
        &self,
        parent: EntityId,
        ends: &[Vec<TrimSelect>; 2],
        same_sense: bool,
        depth: usize,
        dec: &mut Decider,
    ) -> Result<[Rational; 2], Error> {
        let Some(curve) = self.read_curve(parent, depth + 1, dec)? else {
            return Err(unbounded("a curve this reader has no form for"));
        };
        let mut meter = Meter::default();
        let mut run = [Rational::zero(), Rational::zero()];
        for (value, end) in run.iter_mut().zip(ends) {
            let written = end.iter().find_map(|select| match select {
                TrimSelect::Parameter(value) => Some(value.clone()),
                TrimSelect::Point(_) => None,
            });
            *value = match (written, end.first()) {
                (Some(value), _) => value,
                (None, Some(TrimSelect::Point(point))) => {
                    let point = self.triple(*point, self.length, dec)?;
                    exact(curve.project(point, &mut meter))?
                }
                _ => return Err(unbounded("a trim without ends")),
            };
        }
        meter.charge(dec)?;
        let period = curve.period().map(exact).transpose()?;
        Ok(turned(run, same_sense, period))
    }
    /// The patches of a composite surface with their runs in u and in v.
    pub(crate) fn patches(
        &self,
        rows: &[Vec<EntityId>],
        dec: &mut Decider,
    ) -> Result<Vec<[Piece; 2]>, Error> {
        let cell = |index: usize| {
            let index = i64::try_from(index).unwrap_or(i64::MAX - 1);
            [Rational::from_i64(index), Rational::from_i64(index + 1)]
        };
        let mut pieces = Vec::new();
        for (row, patches) in rows.iter().enumerate() {
            for (column, &entity) in patches.iter().enumerate() {
                let Geometry::SurfacePatch(parent, _, senses) =
                    self.source.geometry(entity, dec)?
                else {
                    return Err(unbounded("no patch"));
                };
                let [mut across, mut along] = self.patch_runs(parent, dec)?;
                if !senses[0] {
                    across.reverse();
                }
                if !senses[1] {
                    along.reverse();
                }
                pieces.push([(row, across), (column, along)].map(|(index, run)| Piece {
                    entity,
                    parent,
                    whole: cell(index),
                    run,
                }));
            }
        }
        if pieces.is_empty() {
            return Err(unbounded("no patch"));
        }
        Ok(pieces)
    }
    fn patch_runs(&self, parent: EntityId, dec: &mut Decider) -> Result<[[Rational; 2]; 2], Error> {
        match self.source.geometry(parent, dec)? {
            Geometry::Surface(SourceSurface::RectangularTrim(inner, [u1, u2, v1, v2], senses)) => {
                let periods = match self.read_surface(inner, 0, dec)? {
                    Some(surface) => surface.periods(),
                    None => return Err(unbounded("a surface this reader has no form for")),
                };
                Ok([
                    turned([u1, u2], senses[0], periods[0].map(exact).transpose()?),
                    turned([v1, v2], senses[1], periods[1].map(exact).transpose()?),
                ])
            }
            Geometry::Surface(SourceSurface::BSpline(spline)) => {
                let count = [
                    spline.controls.len(),
                    spline.controls.first().map_or(0, Vec::len),
                ];
                Ok([
                    knot_domain(&spline.knots[0], spline.degree[0], count[0], dec)?,
                    knot_domain(&spline.knots[1], spline.degree[1], count[1], dec)?,
                ])
            }
            _ => Err(unbounded("a surface without limits")),
        }
    }
}

/// A run that goes the way its sense says, over the seam if it must.
fn turned(mut run: [Rational; 2], same_sense: bool, period: Option<Rational>) -> [Rational; 2] {
    if let Some(period) = period {
        let (behind, ahead) = if same_sense { (0, 1) } else { (1, 0) };
        while run[ahead] <= run[behind] {
            run[ahead] = &run[ahead] + &period;
        }
    }
    run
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
        Self {
            size: parts
                .iter()
                .map(|(curve, _)| curve.size)
                .fold(0.0, f64::max),
            form: CurveForm::Pieces(parts),
            angle,
            trimmed: false,
            trim: None,
            starts: OnceLock::new(),
            boxes: OnceLock::new(),
        }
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
pub(super) fn patch_point(patches: &[Patch], uv: [f64; 2], meter: &mut Meter) -> [V3; 3] {
    let patch = &patches[patch(patches, uv)];
    let [point, along, over] = patch.surface.evaluate(patch.own(uv), meter);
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
        let found = patch.surface.project(target, None, 0.0, meter);
        let periods = patch.surface.periods();
        let own = [0, 1].map(|axis| patch.on[axis].on_run(found.uv[axis], periods[axis]));
        let gap = norm(sub(patch.surface.evaluate(own, meter)[0], target));
        if gap < best.0 {
            best = (gap, [0, 1].map(|axis| patch.on[axis].whole(own[axis])));
        }
    }
    best.1
}
