//! Sampled source-carrier fits. These types confer no exact-model authority.

mod family_seeds;

use family_seeds::FamilySeeds;

use catallax_numbers::{Decider, Interval, Rational, Refusal};
use libm::hypot;
use serde::Serialize;

use crate::geometry_source::{
    AnalyticProjection, AngleUnit, Binary64Chart, CoordinateSpace, EnclosingChart, EntityId, KEPT,
    MappingError, ParameterChart, ParsedStep, Patch, rules,
};
use std::cmp::Ordering;
use std::sync::OnceLock;

use super::Error;

const SAMPLE_BITS: u32 = 96;
const NEWTON_STEPS: usize = 24;
/// A nearest point farther than this, in millimetres, is looked for again from
/// other starts.
const FAR_MM: f64 = 0.001;
/// Stations along each parameter of a chart's grid: the scan's own, and the
/// finer one a search starts again from when the first leaves it far.
const GRID: usize = 5;
const FINE_GRID: usize = 9;
/// The work one file's repeated searches may use: a tenth of the default
/// allowance, so that they cannot keep a file from opening.
const RESTART_WORK: u64 = 2_000_000;
/// The error a display sample may carry, from rounding and from a reduced
/// periodic parameter together: a tenth of the width projection stops at. A
/// sample binary64 cannot place this well is enclosed.
const DISPLAY_ROUNDING_MM: f64 = 1e-8;

/// A location in one retained native chart, in original source parameters.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeLocation {
    /// Index in the retained carrier's chart cover.
    pub chart: usize,
    /// The second coordinate is zero for a physical curve.
    pub parameters: [f64; 2],
}

/// One evaluated physical sample, not a whole-domain deviation bound.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeSample {
    /// Cartesian position in millimetres.
    pub point_mm: [f64; 3],
    /// Evaluation enclosure and floating conversion uncertainty at this sample.
    pub uncertainty_mm: f64,
}

/// A sampled fit. The residual is not asserted to be the nearest distance.
#[derive(Clone, Copy, Debug, Serialize)]
pub struct NativeProjection {
    /// Chosen source parameters and chart.
    pub location: NativeLocation,
    /// Actual evaluation at the chosen parameters.
    pub sample: NativeSample,
    /// Observed distance plus this evaluation's uncertainty, in millimetres.
    pub residual_mm: f64,
    /// Refinement iterations on the selected path.
    pub iterations: usize,
    /// Whether the sampled residual reached the numerical stopping width.
    pub converged: bool,
    /// Whether the search ended at a nearest point: the residual is then the
    /// gap there. A search that ended anywhere else still found a point of the
    /// carrier, so its residual is only an upper bound on the gap.
    #[serde(skip)]
    pub settled: bool,
}

impl NativeProjection {
    /// Whether this is a better answer than `other`: nearer, and not a point
    /// where a search gave up in place of a nearest point.
    fn replaces(&self, other: &Self) -> bool {
        self.residual_mm < other.residual_mm && (self.settled || !other.settled)
    }
}

/// What repeated searches have used in one file, and the widest gap they hold
/// at the place now being fitted.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Restarts {
    spent: u64,
    held_mm: f64,
}

impl Restarts {
    /// Moves to another edge use or vertex, where no gap is held yet.
    pub(super) fn next_place(&mut self) {
        self.held_mm = 0.0;
    }
}

/// A chart compiled for display, and compiled again about the middle of its
/// domain where the source's own powers cancel past
/// [`DISPLAY_ROUNDING_MM`].
#[derive(Clone, Debug)]
struct DisplayChart {
    source: Binary64Chart,
    centred: Option<Binary64Chart>,
}
impl DisplayChart {
    fn new(chart: &ParameterChart, dec: &mut Decider) -> Result<Self, Error> {
        let source = chart.binary64(dec).map_err(mapped)?;
        let limits = Limits::of(chart);
        // The powers are largest, and cancel most, at the domain's corners.
        let ends = limits
            .bounds
            .map(|[low, high]| [low, high].map(|end| end.unwrap_or(0.0)));
        let cancels = [[0, 0], [0, 1], [1, 0], [1, 1]].into_iter().any(|[u, v]| {
            let (_, bound) = source.glance(&[ends[0][u], ends[1][v]], &[0.0; 2]);
            bound.is_nan() || bound > DISPLAY_ROUNDING_MM
        });
        let centred = if cancels {
            chart.binary64_centred(dec).map_err(mapped)?
        } else {
            None
        };
        Ok(Self { source, centred })
    }

    /// The point, and how far rounding may have moved it, from the first
    /// reading that places it within [`DISPLAY_ROUNDING_MM`].
    fn evaluate(
        &self,
        parameters: &[f64],
        radii: &[f64],
        dec: &mut Decider,
    ) -> Result<([f64; 3], f64), Error> {
        dec.charge_work(self.source.work())?;
        let read = self.source.evaluate(parameters, radii);
        match &self.centred {
            Some(centred) if read.1.is_nan() || read.1 > DISPLAY_ROUNDING_MM => {
                dec.charge_work(centred.work())?;
                Ok(centred.evaluate(parameters, radii))
            }
            _ => Ok(read),
        }
    }
}

#[derive(Clone, Debug)]
struct Carrier {
    source: EntityId,
    charts: Vec<ParameterChart>,
    /// Each chart's limits as the doubles the fit compares parameters with.
    limits: Vec<Limits>,
    dimension: usize,
    period: f64,
    /// What each parameter runs over, over all the charts, where it ends.
    spans: [Option<[f64; 2]>; 2],
    arcs: Arcs,
    /// Each chart's display form, made for the first sample taken on it: a
    /// spline has a chart for every patch, and a face may lie on few of them.
    display: Option<Vec<OnceLock<Box<DisplayChart>>>>,
    filters: Filters,
}

/// A chart's exact limits read once as binary64: the nearest double to each
/// limit, to the middle of a range with both limits and to its width. A fit
/// reads these for every sample, and the reading is the same each time.
#[derive(Clone, Copy, Debug, Default)]
struct Limits {
    bounds: [[Option<f64>; 2]; 2],
    middles: [Option<f64>; 2],
    widths: [Option<f64>; 2],
}

/// How far past a border a point may be and count as on it, over the width of
/// the surface there.
const PAST_BORDER: f64 = 1e-6;

impl Limits {
    fn of(chart: &ParameterChart) -> Self {
        let mut limits = Self::default();
        for (axis, [low, high]) in chart.domain().iter().enumerate() {
            limits.bounds[axis] = [
                low.as_ref().map(Rational::to_f64_nearest),
                high.as_ref().map(Rational::to_f64_nearest),
            ];
            if let (Some(low), Some(high)) = (low, high) {
                limits.middles[axis] = Some((low + high).mul_pow2(-1).to_f64_nearest());
                limits.widths[axis] = Some((high - low).to_f64_nearest().abs());
            }
        }
        limits
    }
}

/// What lets a projection's scan leave out charts and samples that cannot be
/// nearest. Nothing here places a point: see [`Carrier::scan`].
#[derive(Clone, Debug, Default)]
struct Filters {
    /// Where each chart's samples can be, built together when a projection
    /// first scans a carrier of several charts.
    patches: OnceLock<Vec<Patch>>,
    /// Each chart's binary64 enclosure, kept from when a scan first samples
    /// the chart. A chart that no scan samples keeps none.
    charts: Vec<OnceLock<Box<EnclosingChart>>>,
    #[cfg(test)]
    exhaustive: bool,
}

fn broken(detail: &str) -> Error {
    Refusal::new("import.tolerant-broken-geometry", detail).into()
}

pub(super) fn mapped(error: MappingError) -> Error {
    match error {
        MappingError::Source(error) => error.into(),
        MappingError::Geometry(error) => error.into(),
    }
}

pub(super) fn control(error: &Error) -> bool {
    match error {
        Error::Source(crate::ImportRefusal::ResourceLimit) => true,
        Error::Numerical(error) => {
            error.code.contains("budget")
                || error.code.contains("deadline")
                || error.code.contains("precision-limit")
        }
        _ => false,
    }
}

fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    hypot(hypot(a[0] - b[0], a[1] - b[1]), a[2] - b[2])
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn difference(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|axis| a[axis] - b[axis])
}

fn same_location(a: &NativeLocation, b: &NativeLocation) -> bool {
    a.chart == b.chart && a.parameters.map(f64::to_bits) == b.parameters.map(f64::to_bits)
}

fn projection_stopping(target: [f64; 3]) -> f64 {
    1e-7 + 32.0 * f64::EPSILON * target.iter().map(|x| x.abs()).fold(1.0, f64::max)
}

/// A station on a closed parameter range, in either traversal direction.
pub(crate) fn sample_station([start, end]: [f64; 2], station: usize, stations: usize) -> f64 {
    let width = end - start;
    let parameter = start + width * station as f64 / stations as f64;
    let parameter = if parameter.is_finite() {
        parameter
    } else {
        let fraction = station as f64 / stations as f64;
        if width.is_finite() {
            start + width * fraction
        } else {
            start * (1.0 - fraction) + end * fraction
        }
    };
    rules::held(parameter, [start.min(end), start.max(end)])
}

/// The part of a whole turn each parameter has, where a trim leaves less of it.
type Arcs = [Option<[f64; 2]>; 2];

/// Parameters on the turn the arcs are read on ([`rules::same_place`]).
fn on_arcs(mut parameters: [f64; 2], arcs: &Arcs, turn: f64) -> [f64; 2] {
    for (parameter, arc) in parameters.iter_mut().zip(arcs) {
        if let Some(arc) = arc {
            *parameter = rules::same_place(*arc, *parameter, turn);
        }
    }
    parameters
}

impl Carrier {
    fn new(
        source: EntityId,
        charts: Vec<ParameterChart>,
        dimension: usize,
        space: CoordinateSpace,
        angles: &AngleUnit,
    ) -> Result<Self, Error> {
        if charts.is_empty()
            || charts
                .iter()
                .any(|chart| chart.dimension() != dimension || chart.coordinate_space() != space)
        {
            return Err(broken(
                "source carrier has inconsistent dimension or coordinate units",
            ));
        }
        let period = match angles {
            AngleUnit::Radians => std::f64::consts::TAU,
            AngleUnit::Degrees => 360.0,
            AngleUnit::ScaledRadians(factor) => {
                std::f64::consts::TAU / factor.to_f64_nearest().abs()
            }
        };
        if !period.is_finite() || period <= 0.0 {
            return Err(broken("source angle unit is not finite and positive"));
        }
        let limits: Vec<Limits> = charts.iter().map(Limits::of).collect();
        Ok(Self {
            source,
            filters: Filters {
                charts: charts.iter().map(|_| OnceLock::new()).collect(),
                ..Filters::default()
            },
            spans: std::array::from_fn(|axis| {
                limits
                    .iter()
                    .try_fold(
                        [f64::INFINITY, f64::NEG_INFINITY],
                        |[low, high], limits| match limits.bounds[axis] {
                            [Some(from), Some(to)] => Some([low.min(from), high.max(to)]),
                            _ => None,
                        },
                    )
            }),
            limits,
            charts,
            dimension,
            period,
            arcs: [None; 2],
            display: None,
        })
    }

    /// Where each chart's samples can be. The call that builds them compiles
    /// every chart, and hands those enclosures back, in chart order, for the
    /// scan that asked: it keeps the ones of the charts it samples
    /// ([`Self::keep`]) and drops the rest.
    fn patches(&self, dec: &Decider) -> Result<(&[Patch], Vec<Option<EnclosingChart>>), Error> {
        if let Some(patches) = self.filters.patches.get() {
            return Ok((patches, Vec::new()));
        }
        let mut patches = Vec::with_capacity(self.charts.len());
        let mut compiled = Vec::with_capacity(self.charts.len());
        for chart in &self.charts {
            let enclosing = chart.enclosing(dec).map_err(mapped)?;
            patches.push(enclosing.patch());
            compiled.push(Some(enclosing));
        }
        dec.check_deadline_if_set()?;
        Ok((self.filters.patches.get_or_init(|| patches), compiled))
    }

    fn enclosing(&self, chart: usize, dec: &Decider) -> Result<&EnclosingChart, Error> {
        if let Some(enclosing) = self.filters.charts[chart].get() {
            return Ok(enclosing);
        }
        let enclosing = self.charts[chart].enclosing(dec).map_err(mapped)?;
        self.keep(chart, enclosing, dec)
    }

    /// Keeps a chart's enclosure for the scans to come.
    fn keep(
        &self,
        chart: usize,
        enclosing: EnclosingChart,
        dec: &Decider,
    ) -> Result<&EnclosingChart, Error> {
        dec.check_deadline_if_set()?;
        Ok(self.filters.charts[chart].get_or_init(|| Box::new(enclosing)))
    }

    /// This carrier with its samples evaluated in binary64 where that
    /// resolves them. Only [`DisplaySurface`] and [`DisplayCurve`] hold one.
    fn for_display(&self, dec: &mut Decider) -> Result<Self, Error> {
        dec.charge_work(1)?;
        let display = self.charts.iter().map(|_| OnceLock::new()).collect();
        Ok(Self {
            display: Some(display),
            source: self.source,
            charts: self
                .charts
                .iter()
                .map(ParameterChart::for_display)
                .collect(),
            limits: self.limits.clone(),
            dimension: self.dimension,
            period: self.period,
            spans: self.spans,
            arcs: self.arcs,
            filters: Filters::default(),
        })
    }

    fn location(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        if parameters[..self.dimension]
            .iter()
            .any(|value| !value.is_finite())
        {
            return Err(broken("native parameters are not finite"));
        }
        let parameters = on_arcs(parameters, &self.arcs, self.period);
        let strict = self.limits.iter().position(|limits| {
            (0..self.dimension).all(|axis| {
                let [low, high] = limits.bounds[axis];
                low.is_none_or(|low| parameters[axis] >= low)
                    && high.is_none_or(|high| parameters[axis] <= high)
            })
        });
        if let Some(chart) = strict {
            return Ok(NativeLocation { chart, parameters });
        }
        // An edge lies on its face to a tolerance, and one that runs along a
        // border of the surface may be that much past it. The point it means
        // is on the border.
        let beside = |limits: &Limits| {
            let mut own = parameters;
            for axis in 0..self.dimension {
                let [low, high] = limits.bounds[axis];
                let held = low.map_or(own[axis], |low| own[axis].max(low));
                let held = high.map_or(held, |high| held.min(high));
                if (held - own[axis]).abs() > PAST_BORDER * limits.widths[axis].unwrap_or(0.0) {
                    return None;
                }
                own[axis] = held;
            }
            Some(own)
        };
        let mut all = self.limits.iter().enumerate();
        all.find_map(|(chart, limits)| {
            beside(limits).map(|parameters| NativeLocation { chart, parameters })
        })
        .ok_or_else(|| broken("parameters are outside every native source chart"))
    }

    fn periodic_location(
        &self,
        parameters: [f64; 2],
        periods: [Option<f64>; 2],
    ) -> Result<NativeLocation, Error> {
        if let Ok(location) = self.location(parameters) {
            return Ok(location);
        }
        let parameters = on_arcs(parameters, &self.arcs, self.period);
        let canonical = std::array::from_fn(|axis| {
            periods[axis].map_or(parameters[axis], |period| {
                parameters[axis].rem_euclid(period)
            })
        });
        let mut location = self.location(canonical)?;
        location.parameters = parameters;
        Ok(location)
    }

    fn periodic_sample(
        &self,
        location: NativeLocation,
        periods: [Option<f64>; 2],
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        if let Ok(canonical) = self.location(location.parameters) {
            return self.sample(canonical, dec);
        }
        let mut ranges = [[0.0; 2]; 2];
        for axis in 0..self.dimension {
            let parameter = location.parameters[axis];
            if !parameter.is_finite() {
                return Err(broken("periodic parameter is not finite"));
            }
            ranges[axis] = if let Some(period) = periods[axis] {
                let radius = 16.0 * f64::EPSILON * (parameter.abs() + period);
                if !radius.is_finite() || radius >= period / 8.0 {
                    return Err(broken("periodic parameter reduction cannot be resolved"));
                }
                let canonical = parameter.rem_euclid(period);
                [canonical - radius, canonical + radius]
            } else {
                [parameter; 2]
            };
        }
        let mut result: Option<NativeSample> = None;
        for (index, chart) in self.charts.iter().enumerate() {
            for x in -1..=1 {
                if periods[0].is_none() && x != 0 {
                    continue;
                }
                for y in -1..=1 {
                    if (self.dimension == 1 || periods[1].is_none()) && y != 0 {
                        continue;
                    }
                    let offsets = [x, y];
                    let mut bounds: [[Rational; 2]; 2] =
                        std::array::from_fn(|_| [Rational::zero(), Rational::zero()]);
                    let mut intersects = true;
                    for axis in 0..self.dimension {
                        let offset = periods[axis].unwrap_or(0.0) * f64::from(offsets[axis]);
                        let low = Rational::from_f64_exact(ranges[axis][0] + offset)
                            .ok_or_else(|| broken("periodic bound is not finite"))?;
                        let high = Rational::from_f64_exact(ranges[axis][1] + offset)
                            .ok_or_else(|| broken("periodic bound is not finite"))?;
                        let domain = &chart.domain()[axis];
                        bounds[axis] = [
                            domain[0]
                                .as_ref()
                                .map_or(low.clone(), |limit| low.max(limit.clone())),
                            domain[1]
                                .as_ref()
                                .map_or(high.clone(), |limit| high.min(limit.clone())),
                        ];
                        intersects &= bounds[axis][0] <= bounds[axis][1];
                    }
                    if !intersects {
                        continue;
                    }
                    dec.charge_work(1)?;
                    let sample = self.sample_region(index, &bounds[..self.dimension], dec)?;
                    match &mut result {
                        Some(total) => {
                            total.uncertainty_mm = total.uncertainty_mm.max(
                                distance(total.point_mm, sample.point_mm) + sample.uncertainty_mm,
                            )
                        }
                        None => result = Some(sample),
                    }
                }
            }
        }
        result.ok_or_else(|| broken("periodic parameters are outside the source chart cover"))
    }

    fn sample(&self, location: NativeLocation, dec: &mut Decider) -> Result<NativeSample, Error> {
        dec.check_deadline()?;
        dec.charge_work(1)?;
        let chart = self
            .charts
            .get(location.chart)
            .ok_or_else(|| broken("native chart index is out of range"))?;
        // A plain point inside the chart needs no exact box round it.
        let bounded = &self.limits[location.chart].bounds;
        let inside = (0..self.dimension).all(|axis| {
            let [low, high] = bounded[axis];
            let parameter = location.parameters[axis];
            low.is_none_or(|low| low < parameter) && high.is_none_or(|high| parameter < high)
        });
        if inside
            && let Some(shown) = self.shown(location.chart, &location.parameters, &[0.0; 2], dec)?
        {
            return Ok(shown);
        }
        let mut bounds = std::array::from_fn::<_, 2, _>(|_| [Rational::zero(), Rational::zero()]);
        for (axis, bound) in bounds.iter_mut().enumerate().take(self.dimension) {
            let mut parameter = Rational::from_f64_exact(location.parameters[axis])
                .ok_or_else(|| broken("native parameter is not finite"))?;
            if let Some(low) = &chart.domain()[axis][0]
                && parameter < *low
            {
                parameter = low.clone();
            }
            if let Some(high) = &chart.domain()[axis][1]
                && parameter > *high
            {
                parameter = high.clone();
            }
            *bound = [parameter.clone(), parameter];
        }
        self.sample_region(location.chart, &bounds[..self.dimension], dec)
    }

    /// A display carrier's binary64 sample, or `None` where the enclosing
    /// evaluation has to answer, at its price: binary64 has lost the carrier to
    /// cancellation, or `radii` leave the point too loosely known, or the point
    /// is singular.
    fn shown(
        &self,
        chart: usize,
        parameters: &[f64; 2],
        radii: &[f64; 2],
        dec: &mut Decider,
    ) -> Result<Option<NativeSample>, Error> {
        let Some(display) = &self.display else {
            return Ok(None);
        };
        let form = &display[chart];
        let form = match form.get() {
            Some(form) => form,
            None => {
                let made = Box::new(DisplayChart::new(&self.charts[chart], dec)?);
                form.get_or_init(|| made)
            }
        };
        let (point_mm, bound) = form.evaluate(parameters, radii, dec)?;
        let size = point_mm
            .iter()
            .fold(0.0f64, |size, value| size.max(value.abs()));
        Ok((bound <= DISPLAY_ROUNDING_MM).then_some(NativeSample {
            point_mm,
            uncertainty_mm: bound + 8.0 * f64::EPSILON * size,
        }))
    }

    fn sample_region(
        &self,
        chart: usize,
        bounds: &[[Rational; 2]],
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        if self.display.is_some() {
            // The middle of the box, which the callers have already kept
            // inside the chart's domain. A box wider than a point is a
            // periodic parameter's reduction, known only to that width: its
            // radius goes into the evaluation, so the bound says how far the
            // reduction can move the point.
            let mut parameters = [0.0; 2];
            let mut radii = [0.0; 2];
            for (axis, range) in bounds.iter().enumerate() {
                let middle = (&range[0] + &range[1]).mul_pow2(-1);
                let parameter = middle.to_f64_nearest();
                let half = (&range[1] - &range[0]).mul_pow2(-1).to_f64_nearest();
                let rounded = Rational::from_f64_exact(parameter) != Some(middle);
                parameters[axis] = parameter;
                radii[axis] = half * (1.0 + 4.0 * f64::EPSILON)
                    + if rounded {
                        f64::EPSILON * parameter.abs()
                    } else {
                        0.0
                    };
            }
            if let Some(shown) = self.shown(chart, &parameters, &radii, dec)? {
                return Ok(shown);
            }
        }
        let chart = &self.charts[chart];
        let bits = SAMPLE_BITS.min(dec.policy().max_precision_bits);
        let point = if self.display.is_some() {
            chart.evaluate_box(bounds, bits, dec)
        } else {
            chart.sample_box(bounds, bits, dec)
        }
        .map_err(mapped)?;
        let point_mm = point.each_ref().map(|value| value.mid().to_f64_nearest());
        let mut uncertainty_mm: f64 = 0.0;
        for (axis, value) in point.iter().enumerate() {
            let width = (&value.hi() - &value.lo()).to_f64_nearest().abs();
            uncertainty_mm = hypot(
                uncertainty_mm,
                width + 8.0 * f64::EPSILON * point_mm[axis].abs(),
            );
        }
        if point_mm.iter().any(|value| !value.is_finite()) || !uncertainty_mm.is_finite() {
            return Err(broken("source carrier sample has non-finite coordinates"));
        }
        Ok(NativeSample {
            point_mm,
            uncertainty_mm,
        })
    }

    fn try_sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<NativeSample>, Error> {
        match self.sample(location, dec) {
            Ok(sample) => Ok(Some(sample)),
            Err(error) if control(&error) => Err(error),
            // A chart seed can meet a coordinate singularity outside the finite trim.
            Err(_) => Ok(None),
        }
    }

    fn clamp(&self, mut location: NativeLocation) -> NativeLocation {
        for axis in 0..self.dimension {
            let [low, high] = self.limits[location.chart].bounds[axis];
            if let Some(low) = low {
                location.parameters[axis] = location.parameters[axis].max(low);
            }
            if let Some(high) = high {
                location.parameters[axis] = location.parameters[axis].min(high);
            }
        }
        location
    }

    /// The two samples the frame differences along `axis`, and the parameter
    /// span between them, or `None` where the chart leaves no span.
    fn frame_points(
        &self,
        location: NativeLocation,
        axis: usize,
    ) -> Option<(NativeLocation, NativeLocation, f64)> {
        let width = self.limits[location.chart].widths[axis]
            .unwrap_or(1.0 + location.parameters[axis].abs());
        let step = (width * 1e-5).max(1e-8 * (1.0 + location.parameters[axis].abs()));
        let mut left = location;
        let mut right = location;
        left.parameters[axis] -= step;
        right.parameters[axis] += step;
        left = self.clamp(left);
        right = self.clamp(right);
        let span = right.parameters[axis] - left.parameters[axis];
        (span != 0.0 && span.is_finite()).then_some((left, right, span))
    }

    fn jacobian(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<[[f64; 3]; 2]>, Error> {
        let mut derivatives = [[0.0; 3]; 2];
        for (axis, derivative) in derivatives.iter_mut().enumerate().take(self.dimension) {
            let Some((left, right, span)) = self.frame_points(location, axis) else {
                return Ok(None);
            };
            let (Some(a), Some(b)) = (self.try_sample(left, dec)?, self.try_sample(right, dec)?)
            else {
                return Ok(None);
            };
            *derivative = std::array::from_fn(|coordinate| {
                (b.point_mm[coordinate] - a.point_mm[coordinate]) / span
            });
        }
        Ok(Some(derivatives))
    }

    fn initial_projection(
        &self,
        target: [f64; 3],
        location: NativeLocation,
        known: Option<(NativeLocation, NativeSample)>,
        dec: &mut Decider,
    ) -> Result<Option<NativeProjection>, Error> {
        let location = self.clamp(location);
        let sample = match known.filter(|(at, _)| same_location(at, &location)) {
            Some((_, sample)) => sample,
            None => match self.try_sample(location, dec)? {
                Some(sample) => sample,
                None => return Ok(None),
            },
        };
        let residual_mm = distance(sample.point_mm, target) + sample.uncertainty_mm;
        Ok(Some(NativeProjection {
            location,
            residual_mm,
            sample,
            iterations: 0,
            converged: residual_mm <= projection_stopping(target),
            settled: residual_mm <= projection_stopping(target),
        }))
    }

    fn refine(
        &self,
        target: [f64; 3],
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<NativeProjection>, Error> {
        self.initial_projection(target, location, None, dec)?
            .map(|initial| self.refine_from(target, initial, false, dec))
            .transpose()
    }

    /// Where a Newton step from `from` to `parameters` lands: in `from`'s
    /// chart while that holds the parameters, else in the first chart that
    /// does, as [`Self::location`] reads it. Where no chart holds them the
    /// step stops on the nearest limit of `from`'s chart.
    fn stepped(&self, from: NativeLocation, parameters: [f64; 2]) -> NativeLocation {
        let inside = NativeLocation {
            chart: from.chart,
            parameters,
        };
        let held = (0..self.dimension).all(|axis| {
            let [low, high] = self.limits[from.chart].bounds[axis];
            low.is_none_or(|low| parameters[axis] >= low)
                && high.is_none_or(|high| parameters[axis] <= high)
        });
        if held {
            return inside;
        }
        self.location(parameters)
            .unwrap_or_else(|_| self.clamp(inside))
    }

    /// The foot test of [`Self::refine_from`], read from the chart's binary64
    /// enclosure at the points the sampled frame takes. Where every frame the
    /// enclosure allows moves the sample by at most `stopping`, the sample is
    /// a foot point and the frame need not be sampled. Where the enclosure
    /// cannot show that, the sampled frame decides, so this only saves the
    /// frame's samples where they would find a foot point too.
    fn enclosed_foot(
        &self,
        best: &NativeProjection,
        target: [f64; 3],
        stopping: f64,
        dec: &mut Decider,
    ) -> Result<bool, Error> {
        if self.display.is_some() {
            return Ok(false);
        }
        let mut ends = Vec::with_capacity(self.dimension);
        for axis in 0..self.dimension {
            let Some(points) = self.frame_points(best.location, axis) else {
                return Ok(false);
            };
            ends.push(points);
        }
        let enclosing = self.enclosing(best.location.chart, dec)?;
        dec.charge_work(2 * self.dimension as u64 * enclosing.work())?;
        let point = |value: f64| Interval::point(value).unwrap_or(Interval::entire());
        let dot = |a: &[Interval; 3], b: &[Interval; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let mut columns = [[point(0.0); 3]; 2];
        for (axis, (left, right, span)) in ends.into_iter().enumerate() {
            let [a, b] = [left, right].map(|end| enclosing.point_at(end.parameters));
            columns[axis] = std::array::from_fn(|c| (b[c] - a[c]) / point(span));
        }
        let offset = difference(target, best.sample.point_mm).map(point);
        let [u, v] = &columns;
        let along: [Interval; 3] = if self.dimension == 1 {
            let step = dot(u, &offset) / dot(u, u);
            u.map(|value| value * step)
        } else {
            let (a, b, d) = (dot(u, u), dot(u, v), dot(v, v));
            let determinant = a * d - b * b;
            // Near a singular frame the sampled frame takes one parameter
            // alone; leave that to it.
            if !determinant.is_finite() || determinant.lo() <= 1e-24 * (a + d).square().hi() {
                return Ok(false);
            }
            let (first, second) = (dot(u, &offset), dot(v, &offset));
            let step = [
                (d * first - b * second) / determinant,
                (a * second - b * first) / determinant,
            ];
            std::array::from_fn(|c| u[c] * step[0] + v[c] * step[1])
        };
        Ok((along[0].square() + along[1].square() + along[2].square())
            .sqrt()
            .is_some_and(|length| length.is_finite() && length.hi() <= stopping))
    }

    /// Newton's method from `best`, which stops at a foot point. With
    /// `across`, a step that leaves its chart continues in the chart that
    /// holds it ([`Self::stepped`]); without, it stops on the chart's limit,
    /// so that what a chart's scan offers lies in that chart.
    ///
    /// A sample is a foot point when the sampled frame's first-order move
    /// toward the target, the part of the target's offset that lies along the
    /// surface, is no longer than the stopping width: the sample is then that
    /// close to a point where the offset is square to the surface. A sample
    /// within the stopping width of the target is one, and so is the nearest
    /// sample to a target that lies off the surface. Past it, a smaller
    /// residual is only rounding.
    fn refine_from(
        &self,
        target: [f64; 3],
        mut best: NativeProjection,
        across: bool,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        let stopping = projection_stopping(target);
        let mut foot = best.converged;
        for iteration in 0..NEWTON_STEPS {
            if foot || self.enclosed_foot(&best, target, stopping, dec)? {
                foot = true;
                break;
            }
            let Some(jacobian) = self.jacobian(best.location, dec)? else {
                break;
            };
            let residual = difference(target, best.sample.point_mm);
            let a = dot(jacobian[0], jacobian[0]);
            let mut delta = [0.0; 2];
            if self.dimension == 1 {
                if a <= 0.0 || !a.is_finite() {
                    break;
                }
                delta[0] = dot(jacobian[0], residual) / a;
            } else {
                let b = dot(jacobian[0], jacobian[1]);
                let d = dot(jacobian[1], jacobian[1]);
                let determinant = a * d - b * b;
                if !determinant.is_finite() {
                    break;
                }
                if determinant <= 1e-24 * (a + d).powi(2) {
                    let axis = usize::from(d > a);
                    let squared_speed = [a, d][axis];
                    if squared_speed <= 0.0 || !squared_speed.is_finite() {
                        break;
                    }
                    delta[axis] = dot(jacobian[axis], residual) / squared_speed;
                } else {
                    let first = dot(jacobian[0], residual);
                    let second = dot(jacobian[1], residual);
                    delta = [
                        (d * first - b * second) / determinant,
                        (a * second - b * first) / determinant,
                    ];
                }
            }
            let along: [f64; 3] = std::array::from_fn(|coordinate| {
                (0..self.dimension)
                    .map(|axis| jacobian[axis][coordinate] * delta[axis])
                    .sum()
            });
            if hypot(hypot(along[0], along[1]), along[2]) <= stopping {
                foot = true;
                break;
            }
            let mut improved = false;
            for reduction in 0..8 {
                let scale = 2.0f64.powi(-reduction);
                let mut parameters = best.location.parameters;
                for axis in 0..self.dimension {
                    parameters[axis] += scale * delta[axis];
                }
                let location = if across {
                    self.stepped(best.location, parameters)
                } else {
                    self.clamp(NativeLocation {
                        chart: best.location.chart,
                        parameters,
                    })
                };
                // The retained best sample already evaluates these exact bits;
                // evaluating it again cannot satisfy the strict improvement test.
                if same_location(&location, &best.location) {
                    dec.check_deadline()?;
                    continue;
                }
                if let Some(sample) = self.try_sample(location, dec)? {
                    let residual_mm = distance(sample.point_mm, target) + sample.uncertainty_mm;
                    if residual_mm < best.residual_mm {
                        best = NativeProjection {
                            location,
                            sample,
                            residual_mm,
                            iterations: iteration + 1,
                            converged: residual_mm <= stopping,
                            settled: residual_mm <= stopping,
                        };
                        foot = best.converged;
                        improved = true;
                        break;
                    }
                }
            }
            if !improved {
                break;
            }
        }
        best.settled = foot;
        Ok(best)
    }

    fn project(
        &self,
        target: [f64; 3],
        seed: Option<NativeLocation>,
        family: Option<&FamilySeeds>,
        analytic: Option<&AnalyticProjection>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        self.project_known(target, seed, None, family, analytic, dec)
    }

    /// [`Self::project`] given the sample the caller already took at
    /// `known`'s location, which the seed's own sample reuses when it is
    /// that location.
    fn project_known(
        &self,
        target: [f64; 3],
        seed: Option<NativeLocation>,
        known: Option<(NativeLocation, NativeSample)>,
        family: Option<&FamilySeeds>,
        analytic: Option<&AnalyticProjection>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        if target.iter().any(|value| !value.is_finite()) {
            return Err(broken("projection target is not finite"));
        }
        let initial = match seed.filter(|seed| seed.chart < self.charts.len()) {
            Some(seed) => self.initial_projection(target, seed, known, dec)?,
            None => None,
        };
        if let Some(initial) = initial
            && initial.converged
        {
            return Ok(initial);
        }
        // A direct inverse still needs the same enclosed residual test as a
        // Newton iterate. Keep the original search for ambiguous or off-surface points.
        if let Some(parameters) = analytic.and_then(|chart| chart.parameters(target, self.period))
            && let Ok(location) = self.location(parameters)
            && initial.is_none_or(|old| !same_location(&old.location, &location))
            && let Some(candidate) = self.initial_projection(target, location, None, dec)?
            && candidate.converged
        {
            return Ok(candidate);
        }
        let mut best = None;
        if let Some(initial) = initial {
            // The seed's own foot point answers: a target off the surface is
            // not scanned for another sample a rounding nearer.
            let refined = self.refine_from(target, initial, true, dec)?;
            if refined.settled {
                return Ok(refined);
            }
            best = Some(refined);
        }
        if let Some(family) = family {
            let point = target.map(Rational::from_f64_exact);
            if let [Some(x), Some(y), Some(z)] = point {
                for parameters in family.seeds(&[x, y, z], dec).map_err(mapped)? {
                    let parameters = parameters.each_ref().map(Rational::to_f64_nearest);
                    let Ok(location) = self.location(parameters) else {
                        continue;
                    };
                    if let Some(candidate) = self.refine(target, location, dec)? {
                        if candidate.converged {
                            return Ok(candidate);
                        }
                        if best
                            .as_ref()
                            .is_none_or(|old| candidate.residual_mm < old.residual_mm)
                        {
                            best = Some(candidate);
                        }
                    }
                }
            }
        }
        self.scan(target, best, dec)?
            .ok_or_else(|| broken("no finite sample on any retained native chart"))
    }

    /// Searches again where `best` lies far off or is no foot point. The first
    /// search takes the seed's own foot point, or refines one sample of each
    /// chart and stops on that chart's limits, so a surface that passes near a
    /// point twice can hold it on the wrong side. For callers about to take the
    /// residual as a measured gap.
    ///
    /// A real gap leaves every point of an edge far off, and no search finds it
    /// nearer. So once a gap is held at a place, only one twice as wide is
    /// looked into again there, and a file's searches share one allowance. Past
    /// it a far foot point stands as the first search found it.
    fn search_again(
        &self,
        target: [f64; 3],
        mut best: NativeProjection,
        restarts: &mut Restarts,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        let far = FAR_MM.max(2.0 * restarts.held_mm);
        if best.converged || (best.settled && best.residual_mm <= far) {
            return Ok(best);
        }
        let used = || catallax_numbers::current_operation_work().used;
        let before = used();
        if restarts.spent < RESTART_WORK {
            let stop = before.saturating_add(RESTART_WORK - restarts.spent);
            if let Some(found) = self.restart(target, best.settled, stop, dec)?
                && found.replaces(&best)
            {
                best = found;
            }
        }
        best.settled = best.settled || self.at_limit(&best, target, dec)?;
        restarts.spent = restarts.spent.saturating_add(used().saturating_sub(before));
        if best.settled {
            restarts.held_mm = restarts.held_mm.max(best.residual_mm);
        }
        Ok(best)
    }

    /// The nearest point found from the grid samples of every chart, nearest
    /// samples first, until one is on the target or the request has used
    /// `stop` units. With `settled`, only nearest points count.
    fn restart(
        &self,
        target: [f64; 3],
        settled: bool,
        stop: u64,
        dec: &mut Decider,
    ) -> Result<Option<NativeProjection>, Error> {
        let mut nearest: Option<NativeProjection> = None;
        for count in [GRID, FINE_GRID] {
            let mut starts = Vec::new();
            for chart in 0..self.charts.len() {
                for station in self.stations(chart, count, target, dec)? {
                    if catallax_numbers::current_operation_work().used >= stop {
                        return Ok(nearest);
                    }
                    starts.extend(self.initial_projection(target, station, None, dec)?);
                }
            }
            starts.sort_by(|a, b| a.residual_mm.total_cmp(&b.residual_mm));
            for start in starts {
                if catallax_numbers::current_operation_work().used >= stop {
                    return Ok(nearest);
                }
                let found = self.refine_from(target, start, true, dec)?;
                if (found.settled || !settled)
                    && nearest.as_ref().is_none_or(|old| found.replaces(old))
                {
                    nearest = Some(found);
                }
                if found.converged {
                    return Ok(nearest);
                }
            }
        }
        Ok(nearest)
    }

    /// Whether a sample that is no foot point is the nearest because the
    /// carrier ends there: each parameter either cannot move toward the target
    /// or would not come nearer by moving.
    fn at_limit(
        &self,
        best: &NativeProjection,
        target: [f64; 3],
        dec: &mut Decider,
    ) -> Result<bool, Error> {
        let stopping = projection_stopping(target);
        let Some(jacobian) = self.jacobian(best.location, dec)? else {
            return Ok(false);
        };
        let offset = difference(target, best.sample.point_mm);
        for (axis, column) in jacobian.iter().enumerate().take(self.dimension) {
            let speed = dot(*column, *column).sqrt();
            let toward = dot(*column, offset);
            if speed <= 0.0 || !speed.is_finite() || !toward.is_finite() {
                return Ok(false);
            }
            if toward.abs() / speed <= stopping {
                continue;
            }
            let at = best.location.parameters[axis];
            let width = self.limits[best.location.chart].widths[axis].unwrap_or(1.0 + at.abs());
            let step = (width * 1e-5).max(1e-8 * (1.0 + at.abs()));
            // A closed carrier goes on at the other end of its period.
            for turn in [0.0, self.period] {
                let mut past = best.location.parameters;
                past[axis] = at + (step - turn) * toward.signum();
                if let Ok(past) = self.location(past)
                    && let Some(sample) = self.try_sample(past, dec)?
                {
                    if distance(sample.point_mm, target) < best.residual_mm {
                        return Ok(false);
                    }
                    break;
                }
            }
        }
        Ok(true)
    }

    /// The nearest of `best` and what each chart's scan offers: the first of
    /// them, in chart order, with the least residual.
    ///
    /// A scan that offers every chart costs a chart's grid and refinement in
    /// enclosing samples for each one, and a spline surface has a chart for
    /// each knot span. So a chart is left out when binary64 shows that every
    /// sample on it is farther from the target than a residual already held,
    /// and the charts are tried nearest bound first. A sample's residual is at
    /// least its point's true distance from the target less a few roundings
    /// ([`KEPT`]), so a chart left out could only have offered a larger
    /// residual, which never replaces a smaller one. What comes back is what
    /// the scan of every chart returns.
    fn scan(
        &self,
        target: [f64; 3],
        best: Option<NativeProjection>,
        dec: &mut Decider,
    ) -> Result<Option<NativeProjection>, Error> {
        let filtered = self.display.is_none();
        #[cfg(test)]
        let filtered = filtered && !self.filters.exhaustive;
        let [first, second] = self.station_grid();
        let grid = (first * second) as u64;
        let (patches, mut compiled) = if filtered && self.charts.len() > 1 {
            dec.charge_work((self.charts.len() as u64).div_ceil(64))?;
            if best.is_none() {
                // With nothing held, the first chart's grid is sampled
                // whatever the patches say, and it costs at least a unit a
                // station.
                dec.check_work_at_least(grid)?;
            }
            let (patches, compiled) = self.patches(dec)?;
            (Some(patches), compiled)
        } else {
            (None, Vec::new())
        };
        let mut order: Vec<(f64, usize)> = (0..self.charts.len())
            .map(|chart| {
                (
                    patches.map_or(0.0, |patches| patches[chart].floor(target)),
                    chart,
                )
            })
            .collect();
        if patches.is_some() {
            order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        }
        // What was held before the scan comes before every chart.
        let mut best = best.map(|projection| (projection, 0));
        for (floor, chart) in order {
            if let (Some(patches), Some((held, _))) = (patches, &best) {
                if floor * KEPT > held.residual_mm {
                    // Every chart still to try is at least this far.
                    break;
                }
                if patches[chart].subdivision_clear_of(target, held.residual_mm, dec)? {
                    continue;
                }
            }
            let enclosing = if filtered {
                // The grid costs at least a unit a station, and its own
                // charge is known only once the chart is compiled.
                dec.check_work_at_least(grid)?;
                // The scan that built the patches has compiled this chart
                // already.
                Some(match compiled.get_mut(chart).and_then(Option::take) {
                    Some(enclosing) => self.keep(chart, enclosing, dec)?,
                    None => self.enclosing(chart, dec)?,
                })
            } else {
                None
            };
            let Some(candidate) = self.chart_projection(chart, target, enclosing, dec)? else {
                continue;
            };
            let place = chart + 1;
            let nearer = best.as_ref().is_none_or(|(old, held)| {
                match candidate.residual_mm.partial_cmp(&old.residual_mm) {
                    Some(Ordering::Less) => true,
                    Some(Ordering::Equal) => place < *held,
                    _ => false,
                }
            });
            if nearer {
                best = Some((candidate, place));
            }
        }
        dec.check_deadline_if_set()?;
        Ok(best.map(|(projection, _)| projection))
    }

    fn station_grid(&self) -> [usize; 2] {
        self.grid(GRID)
    }

    fn grid(&self, stations: usize) -> [usize; 2] {
        [stations, if self.dimension == 1 { 1 } else { stations }]
    }

    /// One chart's grid, of `count` stations along each parameter.
    fn stations(
        &self,
        chart: usize,
        count: usize,
        target: [f64; 3],
        dec: &mut Decider,
    ) -> Result<Vec<NativeLocation>, Error> {
        let data = &self.charts[chart];
        let limits = &self.limits[chart];
        let center = limits.middles.map(|middle| middle.unwrap_or(0.0));
        // Finite limits already determine the scan ranges. Origin samples
        // and derivatives contribute only to an unbounded search envelope.
        let (base, derivatives) = if data
            .domain()
            .iter()
            .take(self.dimension)
            .any(|bounds| bounds.iter().any(Option::is_none))
        {
            let origin = NativeLocation {
                chart,
                parameters: center,
            };
            (self.try_sample(origin, dec)?, self.jacobian(origin, dec)?)
        } else {
            (None, None)
        };
        let mut ranges = [[0.0; 2]; 2];
        for axis in 0..self.dimension {
            ranges[axis] = match limits.bounds[axis] {
                [Some(low), Some(high)] => [low, high],
                _ => {
                    let physical = base.map_or(1.0, |sample| distance(sample.point_mm, target));
                    let speed =
                        derivatives.map_or(1.0, |values| dot(values[axis], values[axis]).sqrt());
                    let half = ((physical + 1.0) / speed.max(1e-12)).max(self.period / 2.0);
                    [center[axis] - half, center[axis] + half]
                }
            };
        }
        let [first_count, second_count] = self.grid(count);
        let mut stations = Vec::with_capacity(first_count * second_count);
        for first in 0..first_count {
            for second in 0..second_count {
                let mut parameters = center;
                for (axis, station) in [first, second].into_iter().enumerate().take(self.dimension)
                {
                    let fraction = if data.domain()[axis].iter().all(Option::is_some) {
                        station as f64 / (count - 1) as f64
                    } else {
                        0.5 / count as f64 + station as f64 / count as f64
                    };
                    parameters[axis] =
                        ranges[axis][0] + fraction * (ranges[axis][1] - ranges[axis][0]);
                }
                stations.push(NativeLocation { chart, parameters });
            }
        }
        Ok(stations)
    }

    /// What one chart's scan offers: its grid sample nearest the target,
    /// refined.
    fn chart_projection(
        &self,
        chart: usize,
        target: [f64; 3],
        enclosing: Option<&EnclosingChart>,
        dec: &mut Decider,
    ) -> Result<Option<NativeProjection>, Error> {
        let stations = self.stations(chart, GRID, target, dec)?;
        match self.nearest_station(&stations, target, enclosing, dec)? {
            Some(seed) => self.refine(target, seed, dec),
            None => Ok(None),
        }
    }

    /// The first of `stations` whose sample has the least residual.
    ///
    /// With the chart's binary64 enclosure, a station is sampled only while
    /// its point's least distance from the target is no more than a residual
    /// already held, nearest bound first. A station left out has a larger
    /// residual than the one returned, as a chart left out of a scan has.
    fn nearest_station(
        &self,
        stations: &[NativeLocation],
        target: [f64; 3],
        enclosing: Option<&EnclosingChart>,
        dec: &mut Decider,
    ) -> Result<Option<NativeLocation>, Error> {
        let mut order: Vec<(f64, usize)> = (0..stations.len()).map(|index| (0.0, index)).collect();
        if let Some(enclosing) = enclosing {
            dec.charge_work(stations.len() as u64 * enclosing.work())?;
            for (floor, index) in &mut order {
                *floor = enclosing.floor_at(stations[*index].parameters, target);
            }
            order.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        }
        let mut nearest: Option<(usize, f64)> = None;
        for (floor, index) in order {
            if let Some((_, residual)) = nearest
                && floor * KEPT > residual
            {
                break;
            }
            if let Some(sample) = self.try_sample(stations[index], dec)? {
                let residual = distance(sample.point_mm, target) + sample.uncertainty_mm;
                let nearer = nearest.is_none_or(|(held, old)| match residual.partial_cmp(&old) {
                    Some(Ordering::Less) => true,
                    Some(Ordering::Equal) => index < held,
                    _ => false,
                });
                if nearer {
                    nearest = Some((index, residual));
                }
            }
        }
        Ok(nearest.map(|(index, _)| stations[index]))
    }
}

/// A physical source surface with sampled UV fitting, not an embedding proof.
#[derive(Debug)]
pub struct NativeSurface(
    Carrier,
    [Option<f64>; 2],
    Option<FamilySeeds>,
    Option<Box<AnalyticProjection>>,
    bool,
);
impl NativeLocation {
    /// Whether both name the same chart and the same parameter bits, so a
    /// sample at either is the same sample.
    pub(crate) fn same(&self, other: &Self) -> bool {
        same_location(self, other)
    }
}

impl NativeSurface {
    /// Compile source charts without any whole-domain topology admission.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let charts = source
            .surface_charts(entity, length_mm, angles.clone(), dec)
            .map_err(mapped)?;
        Self::of_charts(source, entity, length_mm, angles, charts, dec)
    }
    /// [`Self::from_source`] for a file its own writer has just written. What
    /// is asked of its surfaces is mostly their limits, so a spline works out
    /// each span only when a point of it is asked for.
    pub(super) fn from_written(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let charts = source
            .surface_charts_later(entity, length_mm, angles.clone(), dec)
            .map_err(mapped)?;
        Self::of_charts(source, entity, length_mm, angles, charts, dec)
    }
    fn of_charts(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        charts: Vec<ParameterChart>,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let mut carrier = Carrier::new(entity, charts, 2, CoordinateSpace::Millimetres, &angles)?;
        let (periodic, back) = surface_periodic_axes(source, entity, dec)?;
        // An arc's sweep turns no further than the arc.
        carrier.arcs = std::array::from_fn(|axis| carrier.spans[axis].filter(|_| periodic[axis]));
        let periods = std::array::from_fn(|axis| {
            (periodic[axis] && carrier.arcs[axis].is_none()).then_some(carrier.period)
        });
        let family =
            FamilySeeds::from_source(source, entity, length_mm, &angles, dec).map_err(mapped)?;
        let analytic = carrier.charts[0]
            .analytic_projection(SAMPLE_BITS.min(dec.policy().max_precision_bits), dec)
            .map_err(mapped)?
            .map(Box::new);
        Ok(Self(carrier, periods, family, analytic, back))
    }
    /// This surface for display. See [`DisplaySurface`].
    pub fn for_display(&self, dec: &mut Decider) -> Result<DisplaySurface, Error> {
        Ok(DisplaySurface(Self(
            self.0.for_display(dec)?,
            self.1,
            self.2.clone(),
            None,
            self.4,
        )))
    }
    /// Whether the source surface's normal is against that of its u and v, as
    /// a face's own sense must be read: a trim can turn a surface over and
    /// keeps its parameters.
    pub fn faces_back(&self) -> bool {
        self.4
    }
    /// Original source surface identity.
    pub fn source(&self) -> EntityId {
        self.0.source
    }
    /// Actual native source chart count.
    pub fn chart_count(&self) -> usize {
        self.0.charts.len()
    }
    /// Original exact limits; an absent bound is not an inferred trim.
    pub fn domain(&self, chart: usize) -> &[[Option<Rational>; 2]; 2] {
        self.0.charts[chart].domain()
    }
    /// Angular period in the source's plane-angle unit.
    pub fn angular_period(&self) -> f64 {
        self.0.period
    }
    /// Known angular periods in original source UV units. A closed spline
    /// declaration alone does not authorize a periodic parameter extension.
    pub fn periods(&self) -> [Option<f64>; 2] {
        self.1
    }
    /// A whole turn of each parameter that counts angles, also where the
    /// surface has only part of it.
    pub(crate) fn turns(&self) -> [Option<f64>; 2] {
        std::array::from_fn(|axis| self.1[axis].or(self.0.arcs[axis].map(|_| self.0.period)))
    }
    /// The limits of each parameter that counts no angles, if it ends.
    pub(crate) fn unturned_limits(&self) -> [Option<[f64; 2]>; 2] {
        let turns = self.turns();
        std::array::from_fn(|axis| self.0.spans[axis].filter(|_| turns[axis].is_none()))
    }
    /// Whether the surface ends where it starts along a parameter with limits.
    pub(crate) fn closes(&self, axis: usize, dec: &mut Decider) -> Result<bool, Error> {
        let Some(ends) = self.0.spans[axis] else {
            return Ok(false);
        };
        let across = self.0.spans[1 - axis].unwrap_or([0.0, 1.0]);
        for part in 0..=4 {
            let mut at = [sample_station(across, part, 4); 2];
            let mut points = Vec::with_capacity(2);
            for end in ends {
                at[axis] = end;
                points.push(self.sample(self.location(at)?, dec)?);
            }
            let slack = points[0].uncertainty_mm + points[1].uncertainty_mm;
            if distance(points[0].point_mm, points[1].point_mm) > CLOSES_MM + slack {
                return Ok(false);
            }
        }
        Ok(true)
    }
    /// Keep equivalent periodic UV on one sheet. The first location uses the
    /// native carrier's nonnegative angular branch. An arc has one sheet, and a
    /// parameter that only rounding put past a limit is that limit.
    pub fn align_parameters(&self, parameters: [f64; 2], reference: Option<[f64; 2]>) -> [f64; 2] {
        let mut parameters = on_arcs(parameters, &self.0.arcs, self.0.period);
        for (parameter, limits) in parameters.iter_mut().zip(self.unturned_limits()) {
            let Some(limits) = limits else { continue };
            let inside = rules::held(*parameter, limits);
            if (inside - *parameter).abs() <= rules::ONE_POINT * (limits[1] - limits[0]) {
                *parameter = inside;
            }
        }
        for axis in 0..2 {
            if let Some(period) = self.1[axis] {
                parameters[axis] = match reference {
                    Some(reference) => {
                        parameters[axis]
                            + ((reference[axis] - parameters[axis]) / period).round() * period
                    }
                    None => parameters[axis].rem_euclid(period),
                };
            }
        }
        parameters
    }
    /// Resolve original source UV to its native knot span.
    pub fn location(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        self.0.periodic_location(parameters, self.1)
    }
    /// [`Self::location`], for a parameter that a u/v curve along a border
    /// puts outside every chart by no more than its fit: the border's own.
    pub(super) fn location_at_border(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        self.location(parameters).or_else(|refusal| {
            for chart in &self.0.charts {
                let mut held = parameters;
                for (axis, limits) in chart.domain().iter().enumerate() {
                    let [low, high] = limits
                        .each_ref()
                        .map(|limit| limit.as_ref().map(Rational::to_f64_nearest));
                    held[axis] = held[axis]
                        .max(low.unwrap_or(f64::NEG_INFINITY))
                        .min(high.unwrap_or(f64::INFINITY));
                }
                let near = (0..2).all(|axis| {
                    (held[axis] - parameters[axis]).abs() <= 1e-7 * (1.0 + parameters[axis].abs())
                });
                if near && let Ok(location) = self.location(held) {
                    return Ok(location);
                }
            }
            Err(refusal)
        })
    }
    /// One physical sample in original source UV.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        self.0.periodic_sample(location, self.1, dec)
    }
    /// Finite-difference normal direction at one sample. `None` means the
    /// sampled frame collapsed; it is not a whole-face regularity theorem.
    pub fn sampled_normal(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 3]>, Error> {
        let parameters = std::array::from_fn(|axis| {
            self.1[axis].map_or(location.parameters[axis], |period| {
                location.parameters[axis].rem_euclid(period)
            })
        });
        let location = self.0.location(parameters)?;
        let Some([mut a, mut b]) = self.0.jacobian(location, dec)? else {
            return Ok(None);
        };
        let scale = |vector: &[f64; 3]| vector.iter().map(|value| value.abs()).fold(0.0, f64::max);
        let first = scale(&a);
        let second = scale(&b);
        if first == 0.0 || second == 0.0 || !first.is_finite() || !second.is_finite() {
            return Ok(None);
        }
        a = a.map(|value| value / first);
        b = b.map(|value| value / second);
        let normal = [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ];
        Ok(normal.iter().any(|value| *value != 0.0).then_some(normal))
    }
    /// Fit source UV and report the actual sampled residual and convergence.
    pub fn project(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        self.project_with(point_mm, seed, None, self.3.as_deref(), dec)
    }

    /// [`Self::project`] for a trim station. `seed_sample` is the caller's
    /// sample at `seed`, if it took one.
    pub(super) fn project_for_trim(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        seed_sample: Option<NativeSample>,
        closed: bool,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        // A closed periodic trim publishes both fitted seam anchors. Picking
        // the two inverses independently can snap their span to exactly one
        // turn and change how a STEP reader matches that edge to the face.
        let direct = self
            .3
            .as_deref()
            .filter(|_| !closed || self.1.iter().all(Option::is_none));
        self.project_with(point_mm, seed, seed_sample, direct, dec)
    }

    fn project_with(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        seed_sample: Option<NativeSample>,
        direct: Option<&AnalyticProjection>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        let canonical = seed
            .map(|location| {
                let parameters = std::array::from_fn(|axis| {
                    self.1[axis].map_or(location.parameters[axis], |period| {
                        location.parameters[axis].rem_euclid(period)
                    })
                });
                self.0.location(parameters)
            })
            .transpose()?;
        // A sample taken at the seed is the seed's own where the seed is
        // the chart that holds its parameters, as [`Self::sample`] reads it.
        let known = seed.zip(seed_sample).filter(|(seed, _)| {
            self.0
                .location(seed.parameters)
                .is_ok_and(|holding| same_location(&holding, seed))
        });
        let mut projection =
            self.0
                .project_known(point_mm, canonical, known, self.2.as_ref(), direct, dec)?;
        self.past_pole(point_mm, &mut projection, dec)?;
        if let Some(seed) = seed {
            let parameters =
                self.align_parameters(projection.location.parameters, Some(seed.parameters));
            // A sample at the location the fit already sampled, read the same
            // way, is the one it holds.
            if !self
                .0
                .location(parameters)
                .is_ok_and(|direct| same_location(&direct, &projection.location))
            {
                projection.location = self.location(parameters)?;
                projection.sample = self.sample(projection.location, dec)?;
                projection.residual_mm = distance(projection.sample.point_mm, point_mm)
                    + projection.sample.uncertainty_mm;
            }
        }
        Ok(projection)
    }

    /// Goes on from a search that stopped at the end of a surface where it meets
    /// its axis. The point then lies past the pole, on another meridian, and no
    /// step along this one comes nearer.
    fn past_pole(
        &self,
        point_mm: [f64; 3],
        projection: &mut NativeProjection,
        dec: &mut Decider,
    ) -> Result<(), Error> {
        for (axis, period) in self.1.iter().enumerate() {
            let Some(period) = period else { continue };
            for turn in [0.5, 0.25, 0.75] {
                if projection.converged || projection.settled {
                    return Ok(());
                }
                let mut parameters = projection.location.parameters;
                parameters[axis] = (parameters[axis] + turn * period).rem_euclid(*period);
                let Ok(location) = self.0.location(parameters) else {
                    continue;
                };
                let Some(start) = self.0.initial_projection(point_mm, location, None, dec)? else {
                    continue;
                };
                let found = self.0.refine_from(point_mm, start, true, dec)?;
                if found.residual_mm < projection.residual_mm {
                    *projection = found;
                }
            }
        }
        Ok(())
    }

    /// The projection a tolerance may be measured from: [`Self::project`]'s,
    /// looked for again from other starts where it is far off or no nearest
    /// point. Where that finds none either, it is not `settled`.
    pub(super) fn search_again(
        &self,
        point_mm: [f64; 3],
        projection: NativeProjection,
        restarts: &mut Restarts,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        #[cfg(test)]
        if LOSE_SEARCHES.get() {
            return Ok(NativeProjection {
                converged: false,
                settled: false,
                ..projection
            });
        }
        self.0.search_again(point_mm, projection, restarts, dec)
    }
}

#[cfg(test)]
thread_local! {
    /// Makes no search on a surface settle, wherever its first one ended.
    pub(crate) static LOSE_SEARCHES: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// A [`NativeSurface`] for display: the same charts, periods and seeds, with
/// every sample, normal and projection evaluated in binary64.
///
/// A display takes thousands of samples per face and states no bound on any
/// of them. An enclosing evaluation of each costs a body's whole work
/// allowance, so these samples are rounded evaluations that carry a running
/// rounding bound, and only a sample binary64 cannot place within 1e-8 mm is
/// enclosed. It is a separate type so that nothing which fits, admits or
/// certifies geometry can be handed one. The edge-gap checker has a binary64
/// reading of its own, [`Binary64Carrier`], whose bounds go into what it
/// reports.
#[derive(Debug)]
pub struct DisplaySurface(NativeSurface);
impl DisplaySurface {
    /// Known angular periods in original source UV units.
    pub fn periods(&self) -> [Option<f64>; 2] {
        self.0.periods()
    }
    /// Resolve original source UV to its native knot span.
    pub fn location(&self, parameters: [f64; 2]) -> Result<NativeLocation, Error> {
        self.0.location(parameters)
    }
    /// One physical sample in original source UV.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        self.0.sample(location, dec)
    }
    /// Finite-difference normal direction at one sample, or `None` where the
    /// sampled frame collapsed.
    pub fn sampled_normal(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 3]>, Error> {
        self.0.sampled_normal(location, dec)
    }
    /// The same place, on the turn of each period nearest to `reference`.
    pub fn align_parameters(&self, parameters: [f64; 2], reference: [f64; 2]) -> [f64; 2] {
        self.0.align_parameters(parameters, Some(reference))
    }
    /// Fit source UV to a point and report the sampled residual.
    pub fn project(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        self.0.project(point_mm, seed, dec)
    }
}

/// A [`NativeCurve`] for display, sampled as a [`DisplaySurface`] is.
#[derive(Debug)]
pub struct DisplayCurve(NativeCurve);
impl DisplayCurve {
    /// Resolve an original source parameter to its native knot span.
    pub fn location(&self, parameter: f64) -> Result<NativeLocation, Error> {
        self.0.location(parameter)
    }
    /// One physical curve sample.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        self.0.sample(location, dec)
    }
}

/// How near the ends of a curve are where it closes, in millimetres. The
/// binary64 reader asks the same.
pub(super) const CLOSES_MM: f64 = 1e-4;

/// A physical source curve, independent of any finite-edge certificate:
/// whether it repeats with the angular period, and whether it runs against its
/// parameter.
#[derive(Debug)]
pub struct NativeCurve(Carrier, bool, bool);
impl NativeCurve {
    /// Compile physical source curves without monotonicity or embedding gates.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let charts = source
            .curve_charts(entity, length_mm, angles.clone(), dec)
            .map_err(mapped)?;
        Self::of_charts(source, entity, &angles, charts, dec)
    }
    /// [`Self::from_source`], as [`NativeSurface::from_written`] reads surfaces.
    pub(super) fn from_written(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let charts = source
            .curve_charts_later(entity, length_mm, angles.clone(), dec)
            .map_err(mapped)?;
        Self::of_charts(source, entity, &angles, charts, dec)
    }
    fn of_charts(
        source: &ParsedStep,
        entity: EntityId,
        angles: &AngleUnit,
        charts: Vec<ParameterChart>,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let (angular, back) = angular_curve(source, entity, dec)?;
        Ok(Self(
            Carrier::new(entity, charts, 1, CoordinateSpace::Millimetres, angles)?,
            angular,
            back,
        ))
    }
    /// This curve for display. See [`DisplayCurve`].
    pub fn for_display(&self, dec: &mut Decider) -> Result<DisplayCurve, Error> {
        Ok(DisplayCurve(Self(self.0.for_display(dec)?, self.1, self.2)))
    }
    /// Original curve identity.
    pub fn source(&self) -> EntityId {
        self.0.source
    }
    /// Native source chart count.
    pub fn chart_count(&self) -> usize {
        self.0.charts.len()
    }
    /// Original exact limits, not reconstructed finite-edge parameters.
    pub fn domain(&self, chart: usize) -> &[[Option<Rational>; 2]; 2] {
        self.0.charts[chart].domain()
    }
    /// Resolve an original source parameter to its native knot span.
    pub fn location(&self, parameter: f64) -> Result<NativeLocation, Error> {
        let mut location = self.0.periodic_location(
            [self.over_the_start(parameter), 0.0],
            [self.1.then_some(self.0.period), None],
        )?;
        location.parameters[0] = parameter;
        Ok(location)
    }
    /// Source angular period for periodic analytic curves.
    pub fn angular_period(&self) -> f64 {
        self.0.period
    }
    /// Resolve a finite source EDGE_CURVE traversal from fitted endpoint
    /// parameters, as [`rules::edge_range`] says. A curve that closes without
    /// repeating is seen to by the points at its limits.
    pub fn finite_range(
        &self,
        endpoints: [f64; 2],
        same_sense: bool,
        closed: bool,
        dec: &mut Decider,
    ) -> Result<[f64; 2], Error> {
        let extent = rules::Extent {
            turn: self.1.then_some(self.0.period),
            limits: self.limits(),
        };
        if closed && extent.turn.is_none() && extent.limits.is_none() {
            return Err(broken(
                "closed edge has no finite or periodic source curve domain",
            ));
        }
        let forward = same_sense != self.2;
        rules::edge_range(endpoints, forward, closed, &extent, || {
            let [low, high] = extent.limits.expect("only a curve with limits is asked");
            let [low, high] = [
                self.sample(self.location(low)?, dec)?,
                self.sample(self.location(high)?, dec)?,
            ];
            Ok(distance(low.point_mm, high.point_mm)
                <= CLOSES_MM + low.uncertainty_mm + high.uncertainty_mm)
        })
    }
    /// The parameters the curve has, over all its charts, if it ends.
    fn limits(&self) -> Option<[f64; 2]> {
        self.0.spans[0]
    }
    /// A parameter past the limits as [`Self::finite_range`] gives one for an
    /// edge over the start of a curve that closes.
    fn over_the_start(&self, parameter: f64) -> f64 {
        match self.limits() {
            Some(limits) if !self.1 => rules::over_the_start(limits, parameter),
            _ => parameter,
        }
    }
    /// One physical curve sample.
    pub fn sample(
        &self,
        mut location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<NativeSample, Error> {
        location.parameters[0] = self.over_the_start(location.parameters[0]);
        self.0
            .periodic_sample(location, [self.1.then_some(self.0.period), None], dec)
    }
    /// Fit a source parameter and retain the observed residual.
    pub fn project(
        &self,
        point_mm: [f64; 3],
        seed: Option<NativeLocation>,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        self.0.project(point_mm, seed, None, None, dec)
    }
    /// [`NativeSurface::search_again`] for a curve.
    pub(super) fn search_again(
        &self,
        point_mm: [f64; 3],
        projection: NativeProjection,
        restarts: &mut Restarts,
        dec: &mut Decider,
    ) -> Result<NativeProjection, Error> {
        self.0.search_again(point_mm, projection, restarts, dec)
    }
}

/// Which parameters of a surface repeat with the angular period, and whether it
/// faces back ([`ParsedStep::surface_faces_back`], read in the same walk).
fn surface_periodic_axes(
    source: &ParsedStep,
    entity: EntityId,
    dec: &mut Decider,
) -> Result<([bool; 2], bool), Error> {
    use crate::geometry_source::Surface;
    let (surface, back) = source.surface_inside(entity, |_| true, dec)?;
    let (periodic, turned) = match surface {
        Surface::Cylinder(..) | Surface::Cone(..) | Surface::Sphere(..) => ([true, false], false),
        Surface::Torus(..) => ([true; 2], false),
        Surface::Extrusion(curve, _) => {
            let (angular, back) = angular_curve(source, curve, dec)?;
            ([angular, false], back)
        }
        Surface::Revolution(curve, _) => {
            let (angular, back) = angular_curve(source, curve, dec)?;
            ([true, angular], back)
        }
        _ => ([false; 2], false),
    };
    Ok((periodic, back != turned))
}

/// Whether a curve repeats with the angular period, and whether it runs
/// against its parameter.
fn angular_curve(
    source: &ParsedStep,
    entity: EntityId,
    dec: &mut Decider,
) -> Result<(bool, bool), Error> {
    use crate::geometry_source::Curve;
    let (mut curve, mut back) = source.curve_inside(entity, |_| true, dec)?;
    if let Curve::Pcurve(_, representation) = curve {
        // Its curve is in the surface's parameters and holds no other PCURVE.
        match source.representation(representation)?.items.as_slice() {
            [item] => (curve, back) = source.curve_inside(*item, |_| true, dec)?,
            _ => return Ok((false, back)),
        }
    }
    Ok((
        matches!(curve, Curve::Circle(..) | Curve::Ellipse(..)),
        back,
    ))
}

/// A source PCURVE. Its values are UV coordinates, never Cartesian millimetres.
#[derive(Debug)]
pub struct NativeUvCurve(Carrier, bool);
impl NativeUvCurve {
    /// Compile a retained PCURVE in its original mixed surface-parameter units.
    pub fn from_source(
        source: &ParsedStep,
        entity: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Self, Error> {
        let charts = source
            .curve_charts(entity, length_mm, angles.clone(), dec)
            .map_err(mapped)?;
        let (angular, _) = angular_curve(source, entity, dec)?;
        Ok(Self(
            Carrier::new(
                entity,
                charts,
                1,
                CoordinateSpace::SurfaceParameters,
                &angles,
            )?,
            angular,
        ))
    }
    /// Evaluate UV; the uncertainty is in those same parameter units.
    pub fn sample(
        &self,
        location: NativeLocation,
        dec: &mut Decider,
    ) -> Result<([f64; 2], f64), Error> {
        let value =
            self.0
                .periodic_sample(location, [self.1.then_some(self.0.period), None], dec)?;
        Ok(([value.point_mm[0], value.point_mm[1]], value.uncertainty_mm))
    }

    /// The u/v at the parameter of this curve nearest to `parameter`, and
    /// how far that parameter is from it: zero inside the curve's domain.
    /// A STEP edge has no parameter range of its own, so an end placed on
    /// its 3D curve from its vertex can fall just outside the interval the
    /// file gives the u/v curve.
    pub(crate) fn sample_nearest(
        &self,
        parameter: f64,
        dec: &mut Decider,
    ) -> Result<([f64; 2], f64), Error> {
        let at = |chart: usize, parameter: f64| NativeLocation {
            chart,
            parameters: [parameter, 0.0],
        };
        match self.sample(at(0, parameter), dec) {
            Ok((uv, _)) => return Ok((uv, 0.0)),
            Err(error) if control(&error) => return Err(error),
            Err(_) => {}
        }
        let mut nearest: Option<(usize, f64, f64)> = None;
        for (chart, cover) in self.0.charts.iter().enumerate() {
            let limits = &cover.domain()[0];
            let mut inside = parameter;
            if let Some(low) = &limits[0] {
                inside = inside.max(low.to_f64_nearest());
            }
            if let Some(high) = &limits[1] {
                inside = inside.min(high.to_f64_nearest());
            }
            let moved = (inside - parameter).abs();
            if nearest.is_none_or(|(_, _, least)| moved < least) {
                nearest = Some((chart, inside, moved));
            }
        }
        let (chart, inside, moved) =
            nearest.ok_or_else(|| broken("a u/v curve has no parameter chart"))?;
        let (uv, _) = self.sample(at(chart, inside), dec)?;
        Ok((uv, moved))
    }

    pub(crate) fn hint(
        &self,
        parameter: f64,
        dec: &mut Decider,
    ) -> Result<Option<[f64; 2]>, Error> {
        let Ok(location) = self.0.location([parameter, 0.0]) else {
            return Ok(None);
        };
        Ok(self
            .0
            .try_sample(location, dec)?
            .map(|sample| [sample.point_mm[0], sample.point_mm[1]]))
    }
}

/// A carrier's charts in binary64, for the edge-gap checker.
///
/// The checker of roadmap item 3.0A reads both copies of an edge in binary64
/// and puts the rounding bound of its samples into the measurement error it
/// reports (Checkpoint 2 decisions, section 4.2 step 7: "Record a noise floor
/// from the f64 error estimate instead of escalating precision"). This is
/// that reading of a native carrier: every point comes with the bound its
/// chart's binary64 program states. A point binary64 cannot place has an
/// infinite bound, and the checker's reading of its edge use is then not
/// finite, so the caller measures that use the enclosing way.
///
/// It is a type of its own, like [`DisplaySurface`]: the fits of a body's
/// own samples still enclose, and cannot be handed one.
#[derive(Debug)]
pub(crate) struct Binary64Carrier {
    charts: Vec<crate::geometry_source::Binary64Chart>,
    /// Each chart's limits, rounded to binary64.
    domains: Vec<[[Option<f64>; 2]; 2]>,
    dimension: usize,
    periods: [Option<f64>; 2],
    arcs: Arcs,
    turn: f64,
}

impl Binary64Carrier {
    fn new(carrier: &Carrier, periods: [Option<f64>; 2], dec: &mut Decider) -> Result<Self, Error> {
        let charts = carrier
            .charts
            .iter()
            .map(|chart| chart.binary64(dec).map_err(mapped))
            .collect::<Result<_, _>>()?;
        let domains = carrier
            .charts
            .iter()
            .map(|chart| {
                std::array::from_fn(|axis| {
                    chart.domain()[axis]
                        .each_ref()
                        .map(|limit| limit.as_ref().map(Rational::to_f64_nearest))
                })
            })
            .collect();
        Ok(Self {
            charts,
            domains,
            dimension: carrier.dimension,
            periods,
            arcs: carrier.arcs,
            turn: carrier.period,
        })
    }

    /// The chart whose domain holds `parameters`.
    fn holding(&self, parameters: [f64; 2]) -> Option<usize> {
        self.domains.iter().position(|domain| {
            (0..self.dimension).all(|axis| {
                domain[axis][0].is_none_or(|low| parameters[axis] >= low)
                    && domain[axis][1].is_none_or(|high| parameters[axis] <= high)
            })
        })
    }

    /// Parameters on the turn the surface's arcs are read on.
    pub(crate) fn placed(&self, parameters: [f64; 2]) -> [f64; 2] {
        on_arcs(parameters, &self.arcs, self.turn)
    }

    /// `parameters` moved inside one chart, and how far they moved.
    fn clamped(&self, chart: usize, mut parameters: [f64; 2]) -> ([f64; 2], f64) {
        let mut moved: f64 = 0.0;
        for axis in 0..self.dimension {
            let [low, high] = self.domains[chart][axis];
            let inside = parameters[axis]
                .max(low.unwrap_or(f64::NEG_INFINITY))
                .min(high.unwrap_or(f64::INFINITY));
            moved = moved.max((inside - parameters[axis]).abs());
            parameters[axis] = inside;
        }
        (parameters, moved)
    }

    /// The point at `parameters` and a bound on its rounding error. A
    /// periodic parameter outside the charts is reduced by its period, and
    /// the bound carries what the rounding of that reduction moves the point
    /// by, as [`Carrier::periodic_sample`] states it for an enclosure. Past
    /// the charts of a parameter with no period the nearest border answers.
    /// The bound is infinite where binary64 cannot place the point.
    pub(crate) fn evaluate(&self, parameters: [f64; 2]) -> ([f64; 3], f64) {
        let unplaced = ([0.0; 3], f64::INFINITY);
        if parameters[..self.dimension]
            .iter()
            .any(|value| !value.is_finite())
        {
            return unplaced;
        }
        let mut at = self.placed(parameters);
        let mut radii = [0.0; 2];
        for (axis, radius) in radii.iter_mut().enumerate() {
            if at[axis].to_bits() != parameters[axis].to_bits() {
                *radius = 16.0 * f64::EPSILON * (parameters[axis].abs() + self.turn);
            }
        }
        let mut chart = self.holding(at);
        if chart.is_none() {
            for axis in 0..self.dimension {
                if let Some(period) = self.periods[axis] {
                    radii[axis] = 16.0 * f64::EPSILON * (parameters[axis].abs() + period);
                    at[axis] = parameters[axis].rem_euclid(period);
                }
            }
            chart = self.holding(at);
        }
        let chart = chart.or_else(|| {
            (0..self.charts.len())
                .min_by(|a, b| self.clamped(*a, at).1.total_cmp(&self.clamped(*b, at).1))
        });
        let Some(chart) = chart else {
            return unplaced;
        };
        let (at, _) = self.clamped(chart, at);
        let (point, bound) =
            self.charts[chart].evaluate(&at[..self.dimension], &radii[..self.dimension]);
        if !bound.is_finite() || point.iter().any(|value| !value.is_finite()) {
            return unplaced;
        }
        let size = point
            .iter()
            .fold(0.0f64, |size, value| size.max(value.abs()));
        (point, bound + 8.0 * f64::EPSILON * size)
    }

    /// The work one evaluation counts: what a display sample charges, a
    /// sixty-fourth of a unit per binary64 step, for the costliest chart. The
    /// checker is told this before it evaluates, so it takes the work from
    /// its edge's allowance first, whichever chart a point falls in.
    pub(crate) fn work(&self) -> u64 {
        self.charts
            .iter()
            .map(crate::geometry_source::Binary64Chart::work)
            .max()
            .unwrap_or(0)
    }

    /// Every finite border of a chart along one parameter: the knots of a
    /// spline, the ends of a trimmed carrier.
    pub(crate) fn borders(&self, axis: usize) -> Vec<f64> {
        let mut borders: Vec<f64> = self
            .domains
            .iter()
            .flat_map(|domain| domain[axis])
            .flatten()
            .collect();
        borders.sort_by(f64::total_cmp);
        borders.dedup();
        borders
    }

    /// The least and greatest value the charts reach along one parameter.
    /// `None` on a side where a chart has no limit, and on both sides of a
    /// periodic parameter.
    pub(crate) fn extent(&self, axis: usize) -> [Option<f64>; 2] {
        if self.periods[axis].is_some() {
            return [None, None];
        }
        let side = |which: usize, pick: fn(f64, f64) -> f64| {
            self.domains
                .iter()
                .map(|domain| domain[axis][which])
                .try_fold(None, |best: Option<f64>, limit| {
                    limit.map(|limit| Some(best.map_or(limit, |best| pick(best, limit))))
                })
                .flatten()
        };
        [side(0, f64::min), side(1, f64::max)]
    }

    /// The period of each parameter, where it has one.
    pub(crate) fn periods(&self) -> [Option<f64>; 2] {
        self.periods
    }
}

impl NativeCurve {
    /// This curve for the edge-gap checker. See [`Binary64Carrier`].
    pub(crate) fn binary64(&self, dec: &mut Decider) -> Result<Binary64Carrier, Error> {
        Binary64Carrier::new(&self.0, [self.1.then_some(self.0.period), None], dec)
    }
}

impl NativeSurface {
    /// This surface for the edge-gap checker. See [`Binary64Carrier`].
    pub(crate) fn binary64(&self, dec: &mut Decider) -> Result<Binary64Carrier, Error> {
        Binary64Carrier::new(&self.0, self.1, dec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stations_remain_spaced_when_parameter_arithmetic_overflows() {
        for (range, expected) in [
            ([0.0, 2e307], 1.125e307),
            ([2e307, 0.0], 8.75e306),
            ([-1e308, 1e308], 1.25e307),
            ([1e308, -1e308], -1.25e307),
        ] {
            let station = sample_station(range, 9, 16);
            assert!((station / expected - 1.0).abs() <= f64::EPSILON);
        }
        assert_eq!(sample_station([1.0, 0.3], 16, 16), 0.3_f64.next_up());
        assert_eq!(sample_station([1.0, 2.5e-16], 16, 16), 2.5e-16);
        assert_eq!(sample_station([-1e308, 1e308], 0, 16), -1e308);
        assert_eq!(sample_station([-1e308, 1e308], 16, 16), 1e308);
    }

    #[test]
    fn projection_residual_has_platform_independent_bits() {
        // System hypot on Linux and macOS round these pairs differently.
        for (x, y, expected) in [
            (
                0x3ede_0504_6f1c_e3c4,
                0x4036_b87a_4d48_a1ba,
                0x4036_b87a_4d48_a2f8,
            ),
            (
                0x3fe0_9d39_31a5_8d35,
                0x4027_5b8f_67a1_6f11,
                0x4027_6177_4dbc_bb3e,
            ),
        ] {
            let a = [f64::from_bits(x), f64::from_bits(y), 0.0];
            assert_eq!(distance(a, [0.0; 3]).to_bits(), expected);
        }
    }

    // An open cubic about a metre long on the knot span [0, 1]. Sampled with
    // a period of 1 it is a carrier whose periodic axis has a finite domain,
    // which is where a parameter outside the domain is reduced to a box.
    fn carriers(closed: bool) -> (Carrier, Carrier) {
        let last = if closed { "0.,0.,0." } else { "1000.,0.,0." };
        let text = format!(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('display'),'2;1');\nFILE_NAME('display.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n#1=CARTESIAN_POINT('',(0.,0.,0.));\n#2=CARTESIAN_POINT('',(400.,300.,0.));\n#3=CARTESIAN_POINT('',(800.,-300.,50.));\n#4=CARTESIAN_POINT('',({last}));\n#5=B_SPLINE_CURVE_WITH_KNOTS('',3,(#1,#2,#3,#4),.UNSPECIFIED.,.F.,.F.,(4,4),(0.,1.),.UNSPECIFIED.);\nENDSEC;\nEND-ISO-10303-21;\n"
        );
        let mut dec = Decider::default();
        let parsed = ParsedStep::read(text.as_bytes(), &mut dec).unwrap();
        let charts = parsed
            .curve_charts(
                5,
                &Rational::from_ratio(1, 1).unwrap(),
                AngleUnit::Radians,
                &mut dec,
            )
            .unwrap();
        let enclosing = Carrier::new(
            5,
            charts,
            1,
            CoordinateSpace::Millimetres,
            &AngleUnit::Radians,
        )
        .unwrap();
        let display = enclosing.for_display(&mut dec).unwrap();
        (enclosing, display)
    }

    // A bicubic net of four spans by three, with a wave in it, as a
    // polynomial surface (#1) and a rational one (#2); its first row as a
    // curve (#3), extruded along a direction with irrational components (#6)
    // and revolved (#10); and the polynomial surface offset (#11).
    fn spans() -> ParsedStep {
        let mut text = String::from(
            "ISO-10303-21;\nHEADER;\nFILE_DESCRIPTION(('scan'),'2;1');\nFILE_NAME('scan.step','',(''),(''),'','','');\nFILE_SCHEMA(('AUTOMOTIVE_DESIGN'));\nENDSEC;\nDATA;\n",
        );
        let (mut rows, mut weights) = (Vec::new(), Vec::new());
        for i in 0..7 {
            let (mut row, mut weight) = (Vec::new(), Vec::new());
            for j in 0..6 {
                let id = 100 + i * 6 + j;
                let z = 6.0 * ((i * 3 + j * 5) % 7) as f64 / 7.0 + 0.4 * i as f64;
                text += &format!(
                    "#{id}=CARTESIAN_POINT('',({:?},{:?},{z:?}));\n",
                    i as f64 * 10.0,
                    j as f64 * 12.0
                );
                row.push(format!("#{id}"));
                weight.push(format!("{:?}", 1.0 + ((i + 2 * j) % 3) as f64 * 0.25));
            }
            rows.push(format!("({})", row.join(",")));
            weights.push(format!("({})", weight.join(",")));
        }
        let (net, weights) = (rows.join(","), weights.join(","));
        let knots = "(4,1,1,1,4),(4,1,1,4),(0.,0.25,0.5,0.75,1.),(0.,0.4,0.7,1.),.UNSPECIFIED.";
        text += &format!(
            "#1=B_SPLINE_SURFACE_WITH_KNOTS('',3,3,({net}),.UNSPECIFIED.,.F.,.F.,.F.,{knots});\n\
             #2=(BOUNDED_SURFACE()B_SPLINE_SURFACE(3,3,({net}),.UNSPECIFIED.,.F.,.F.,.F.)B_SPLINE_SURFACE_WITH_KNOTS({knots})GEOMETRIC_REPRESENTATION_ITEM()RATIONAL_B_SPLINE_SURFACE(({weights}))REPRESENTATION_ITEM('')SURFACE());\n"
        );
        text += "#3=B_SPLINE_CURVE_WITH_KNOTS('',3,(#100,#106,#112,#118,#124,#130,#136),.UNSPECIFIED.,.F.,.F.,(4,1,1,1,4),(0.,0.25,0.5,0.75,1.),.UNSPECIFIED.);\n\
                 #4=DIRECTION('',(1.,1.,1.));\n#5=VECTOR('',#4,1.);\n#6=SURFACE_OF_LINEAR_EXTRUSION('',#3,#5);\n\
                 #7=CARTESIAN_POINT('',(0.,-40.,0.));\n#8=DIRECTION('',(1.,0.,0.));\n#9=AXIS1_PLACEMENT('',#7,#8);\n#10=SURFACE_OF_REVOLUTION('',#3,#9);\n\
                 #11=OFFSET_SURFACE('',#1,0.5,.F.);\n\
                 #12=AXIS2_PLACEMENT_3D('',#7,$,$);\n#13=CYLINDRICAL_SURFACE('',#12,5.);\n#14=CONICAL_SURFACE('',#12,5.,0.25);\nENDSEC;\nEND-ISO-10303-21;\n";
        ParsedStep::read(text.as_bytes(), &mut Decider::default()).unwrap()
    }

    fn surface(parsed: &ParsedStep, entity: EntityId) -> NativeSurface {
        NativeSurface::from_source(
            parsed,
            entity,
            &Rational::from_ratio(1, 1).unwrap(),
            AngleUnit::Radians,
            &mut Decider::default(),
        )
        .unwrap()
    }

    #[test]
    fn retained_charts_charge_the_same_after_a_lower_precision_sample() {
        use catallax_numbers::{reuse_operation_enclosures, with_operation_budget};

        let parsed = spans();
        let bounds = [0.125, 0.25].map(|value| {
            let exact = Rational::from_f64_exact(value).unwrap();
            [exact.clone(), exact]
        });
        for entity in [2, 13, 14] {
            let mixed = surface(&parsed, entity);
            let fresh = surface(&parsed, entity);
            let sample = |carrier: &NativeSurface, precision, reuse| {
                let (point, work) = with_operation_budget(u64::MAX, || {
                    if reuse {
                        reuse_operation_enclosures();
                    }
                    carrier.0.charts[0].sample_box(&bounds, precision, &mut Decider::default())
                });
                let bits = point
                    .unwrap()
                    .map(|ball| (ball.mid(), ball.rad(), ball.precision()));
                (bits, work.used)
            };
            let (_, low_work) = sample(&mixed, 64, false);
            let (expected, fresh_work) = sample(&fresh, 96, false);
            let (actual, mixed_work) = sample(&mixed, 96, false);
            assert_eq!(mixed_work, fresh_work, "entity {entity}");
            assert_eq!(low_work, fresh_work, "entity {entity}");
            assert_eq!(actual, expected, "entity {entity}");

            let (walked, walk_work) = sample(&mixed, 96, true);
            assert_eq!(walked, expected, "entity {entity}");
            assert_eq!(sample(&fresh, 96, true).1, walk_work, "entity {entity}");
        }
    }

    #[test]
    fn projection_filter_cache_does_not_change_the_required_allowance() {
        use catallax_numbers::with_operation_budget;

        let parsed = spans();
        let cold = surface(&parsed, 2);
        let warm = surface(&parsed, 2);
        let seed = warm.0.location([0.125, 0.25]).unwrap();
        let target = [5.0, 17.0, 12.0];
        let project = |surface: &NativeSurface, allowance| {
            with_operation_budget(allowance, || {
                surface.0.project(
                    target,
                    Some(seed),
                    surface.2.as_ref(),
                    surface.3.as_deref(),
                    &mut Decider::default(),
                )
            })
        };
        project(&warm, u64::MAX).0.unwrap();
        let (expected, warm_work) = project(&warm, u64::MAX);
        let (actual, cold_work) = project(&cold, warm_work.used);
        assert_eq!(bits(&actual.unwrap()), bits(&expected.unwrap()));
        assert_eq!(cold_work.used, warm_work.used);
        assert!(!cold_work.exhausted);
    }

    #[test]
    fn a_deadline_between_compilation_and_publication_leaves_the_chart_cold() {
        let surface = surface(&spans(), 2);
        let mut dec = Decider::default();
        let chart = surface.0.charts[0].enclosing(&dec).unwrap();
        dec.set_deadline(Some(std::time::Instant::now()));
        assert!(
            matches!(surface.0.keep(0, chart, &dec), Err(Error::Numerical(e)) if e.code == "numbers.deadline")
        );
        assert!(surface.0.filters.charts[0].get().is_none());
    }

    #[test]
    fn a_projection_without_grid_work_left_leaves_its_filters_cold() {
        use catallax_numbers::with_operation_budget;

        let curve = NativeCurve::from_source(
            &spans(),
            3,
            &Rational::one(),
            AngleUnit::Radians,
            &mut Decider::default(),
        )
        .unwrap();
        // Neither the charge for ordering the charts nor, once that is paid,
        // the five stations of a first grid fit.
        for budget in [0, 2, 6] {
            let (result, work) = with_operation_budget(budget, || {
                curve.project([5.0, 17.0, 12.0], None, &mut Decider::default())
            });
            assert!(result.is_err() && work.exhausted);
            assert!(curve.0.filters.patches.get().is_none());
            assert!(
                curve
                    .0
                    .filters
                    .charts
                    .iter()
                    .all(|chart| chart.get().is_none())
            );
        }
    }

    #[test]
    fn a_cold_carrier_spends_what_a_warm_one_spends() {
        use catallax_numbers::with_operation_budget;

        let parsed = spans();
        let warm = surface(&parsed, 2);
        let location = warm.0.location([0.125, 0.25]).unwrap();
        // A sample compiles its chart's program the first time, and a scan
        // the patches and each chart's enclosure. Neither may take from a
        // request what a warm carrier would not.
        let sample = |surface: &NativeSurface, allowance| {
            let (point, work) = with_operation_budget(allowance, || {
                surface.0.sample(location, &mut Decider::default())
            });
            (point.is_ok(), work.used, work.exhausted)
        };
        let scan = |surface: &NativeSurface, allowance| {
            let (found, work) = with_operation_budget(allowance, || {
                surface
                    .0
                    .scan([5.0, 17.0, 12.0], None, &mut Decider::default())
            });
            (found.is_ok(), work.used, work.exhausted)
        };
        let whole = sample(&warm, u64::MAX).1;
        scan(&warm, u64::MAX);
        // The grid's own charge is more than a unit a station here.
        assert!(warm.0.enclosing(0, &Decider::default()).unwrap().work() > 1);
        for allowance in (0..=64).chain(whole - 2..=whole + 1) {
            let cold = surface(&parsed, 2);
            assert_eq!(
                sample(&cold, allowance),
                sample(&warm, allowance),
                "sample, {allowance}"
            );
            let cold = surface(&parsed, 2);
            assert_eq!(
                scan(&cold, allowance),
                scan(&warm, allowance),
                "scan, {allowance}"
            );
        }
    }

    #[test]
    fn a_display_carrier_holds_nothing_native_sampling_kept() {
        let parsed = spans();
        // A rational spline keeps its program, an extrusion its ruling as
        // well, and a cylinder its analytic form with the constants.
        for entity in [2, 6, 13] {
            let native = surface(&parsed, entity);
            let location = native.0.location([0.125, 0.25]).unwrap();
            native.0.sample(location, &mut Decider::default()).unwrap();
            let holds = |carrier: &Carrier| {
                carrier
                    .charts
                    .iter()
                    .any(ParameterChart::holds_sampling_state)
            };
            assert!(holds(&native.0), "entity {entity}");
            let display = native.for_display(&mut Decider::default()).unwrap();
            assert!(!holds(&display.0.0), "entity {entity}");
        }
    }

    fn every_chart(carrier: &Carrier) -> Carrier {
        let mut carrier = carrier.clone();
        carrier.filters.exhaustive = true;
        carrier
    }

    fn bits(projection: &NativeProjection) -> (usize, [u64; 2], [u64; 3], [u64; 2], usize, bool) {
        (
            projection.location.chart,
            projection.location.parameters.map(f64::to_bits),
            projection.sample.point_mm.map(f64::to_bits),
            [projection.sample.uncertainty_mm, projection.residual_mm].map(f64::to_bits),
            projection.iterations,
            projection.converged,
        )
    }

    /// Projects points `lifts` above each of `places`, with no seed and from
    /// `seed`, through the filtered scan and through the scan of every chart.
    /// Returns the work of each.
    fn compared(
        name: &str,
        surface: &NativeSurface,
        places: &[[f64; 2]],
        lifts: &[f64],
        seed: [f64; 2],
    ) -> [u64; 2] {
        let filtered = &surface.0;
        let every = every_chart(filtered);
        let seed = filtered.location(seed).unwrap();
        let mut work = [0; 2];
        for place in places {
            let mut dec = Decider::default();
            let on = filtered
                .sample(filtered.location(*place).unwrap(), &mut dec)
                .unwrap()
                .point_mm;
            for lift in lifts {
                let target = [on[0], on[1], on[2] + lift];
                for seed in [None, Some(seed)] {
                    let project = |carrier: &Carrier| {
                        let (projection, work) =
                            catallax_numbers::with_operation_budget(u64::MAX, || {
                                carrier.project(
                                    target,
                                    seed,
                                    surface.2.as_ref(),
                                    surface.3.as_deref(),
                                    &mut Decider::default(),
                                )
                            });
                        (projection.unwrap(), work.used)
                    };
                    let (kept, some) = project(filtered);
                    let (all, most) = project(&every);
                    assert_eq!(
                        bits(&kept),
                        bits(&all),
                        "{name} at {place:?} lifted {lift}, seed {}",
                        seed.is_some()
                    );
                    work[0] += some;
                    work[1] += most;
                }
            }
        }
        work
    }

    // The filtered scan leaves out charts and grid samples that binary64
    // shows cannot be nearest. Whatever it leaves out, a projection has to
    // come back as the scan of every chart returns it, to the last bit: on
    // the surface, a rounding off it, and far enough off that several spans
    // are within reach.
    #[test]
    fn a_filtered_scan_returns_what_the_scan_of_every_chart_returns() {
        let parsed = spans();
        let lifts = [0.0, 1e-5, 0.3, 7.0];
        let net = [
            [0.1, 0.05],
            [0.26, 0.4],
            [0.5, 0.69],
            [0.74, 0.95],
            [0.99, 0.41],
        ];
        for (name, entity) in [("polynomial", 1), ("rational", 2)] {
            let [some, most] = compared(name, &surface(&parsed, entity), &net, &lifts, [0.6, 0.5]);
            // Twelve charts, of which a target near the surface needs one or two.
            assert!(4 * some < most, "{name}: {some} of {most}");
        }
        let swept = [[0.1, -3.0], [0.25, 0.0], [0.6, 12.5], [0.99, 40.0]];
        let [some, most] = compared("extruded", &surface(&parsed, 6), &swept, &lifts, [0.4, 1.0]);
        assert!(2 * some < most, "extruded: {some} of {most}");
        let turned = [[0.3, 0.1], [2.0, 0.25], [-1.0, 0.6], [5.5, 0.99]];
        compared(
            "revolved",
            &surface(&parsed, 10),
            &turned,
            &lifts,
            [1.0, 0.4],
        );
        compared(
            "offset",
            &surface(&parsed, 11),
            &[[0.3, 0.5]],
            &[1e-5],
            [0.6, 0.5],
        );
    }

    // A target off the surface by more than the stopping width has no sample
    // within that width of it. Seeded a span away, the projection follows
    // Newton's steps into the span that holds the target's foot and stops
    // there: the part of the target's offset along the surface is within the
    // stopping width, and the scan of every chart from no seed finds no
    // sample nearer by more than that width, at a higher price.
    #[test]
    fn a_seeded_projection_stops_at_the_foot_of_a_target_off_the_surface() {
        use catallax_numbers::with_operation_budget;

        let parsed = spans();
        for entity in [1, 2, 11] {
            let surface = surface(&parsed, entity);
            let carrier = &surface.0;
            let every = every_chart(carrier);
            for (place, seed) in [
                ([0.3, 0.5], [0.2, 0.45]),
                ([0.6, 0.2], [0.45, 0.3]),
                ([0.85, 0.75], [0.7, 0.8]),
            ] {
                let mut dec = Decider::default();
                let location = carrier.location(place).unwrap();
                let on = carrier.sample(location, &mut dec).unwrap().point_mm;
                let normal = surface.sampled_normal(location, &mut dec).unwrap().unwrap();
                let length = hypot(hypot(normal[0], normal[1]), normal[2]);
                let seed = carrier.location(seed).unwrap();
                assert_ne!(seed.chart, location.chart);
                for lift in [1e-5, 0.3] {
                    let target: [f64; 3] =
                        std::array::from_fn(|axis| on[axis] + lift * normal[axis] / length);
                    let stopping = projection_stopping(target);
                    let (seeded, seeded_work) = with_operation_budget(u64::MAX, || {
                        carrier.project(target, Some(seed), None, None, &mut Decider::default())
                    });
                    let seeded = seeded.unwrap();
                    let (scanned, scan_work) = with_operation_budget(u64::MAX, || {
                        every.scan(target, None, &mut Decider::default())
                    });
                    let scanned = scanned.unwrap().unwrap();
                    let name = format!("entity {entity} at {place:?} lifted {lift}");
                    assert!(!seeded.converged, "{name}");
                    assert_eq!(seeded.location.chart, location.chart, "{name}");
                    let [u, v] = carrier
                        .jacobian(seeded.location, &mut Decider::default())
                        .unwrap()
                        .unwrap();
                    let offset = difference(target, seeded.sample.point_mm);
                    let (a, b, d) = (dot(u, u), dot(u, v), dot(v, v));
                    let (first, second) = (dot(u, offset), dot(v, offset));
                    let determinant = a * d - b * b;
                    let step = [
                        (d * first - b * second) / determinant,
                        (a * second - b * first) / determinant,
                    ];
                    let along: [f64; 3] =
                        std::array::from_fn(|axis| u[axis] * step[0] + v[axis] * step[1]);
                    assert!(
                        hypot(hypot(along[0], along[1]), along[2]) <= stopping,
                        "{name}"
                    );
                    assert!(
                        seeded.residual_mm <= scanned.residual_mm + stopping,
                        "{name}: {} against {}",
                        seeded.residual_mm,
                        scanned.residual_mm
                    );
                    assert!(
                        distance(seeded.sample.point_mm, scanned.sample.point_mm) <= 4.0 * stopping,
                        "{name}"
                    );
                    assert!(
                        seeded_work.used < scan_work.used,
                        "{name}: {} against {}",
                        seeded_work.used,
                        scan_work.used
                    );
                }
            }
        }
    }

    #[test]
    fn a_filtered_curve_scan_returns_what_the_scan_of_every_chart_returns() {
        let parsed = spans();
        let curve = NativeCurve::from_source(
            &parsed,
            3,
            &Rational::from_ratio(1, 1).unwrap(),
            AngleUnit::Radians,
            &mut Decider::default(),
        )
        .unwrap();
        let every = every_chart(&curve.0);
        let mut work = [0; 2];
        for parameter in [0.0, 0.1, 0.25, 0.6, 0.99] {
            let mut dec = Decider::default();
            let on = curve
                .sample(curve.location(parameter).unwrap(), &mut dec)
                .unwrap()
                .point_mm;
            for lift in [0.0, 1e-5, 0.3, 7.0] {
                let target = [on[0], on[1] + lift, on[2]];
                let project = |carrier: &Carrier| {
                    let (projection, work) =
                        catallax_numbers::with_operation_budget(u64::MAX, || {
                            carrier.project(target, None, None, None, &mut Decider::default())
                        });
                    (projection.unwrap(), work.used)
                };
                let (kept, some) = project(&curve.0);
                let (all, most) = project(&every);
                assert_eq!(bits(&kept), bits(&all), "{parameter} lifted {lift}");
                work[0] += some;
                work[1] += most;
            }
        }
        assert!(2 * work[0] < work[1], "{} of {}", work[0], work[1]);
    }

    fn wrapped(carrier: &Carrier, parameter: f64) -> NativeSample {
        let periods = [Some(1.0), None];
        let location = carrier
            .periodic_location([parameter, 0.0], periods)
            .unwrap();
        carrier
            .periodic_sample(location, periods, &mut Decider::default())
            .unwrap()
    }

    // The reduction of a wrapped parameter is known to 16 units of rounding
    // of the parameter and the period, and this curve never moves slower
    // than 600 mm per unit of parameter: the display sample has to say so.
    #[test]
    fn a_wrapped_display_sample_carries_the_reduction_of_its_parameter() {
        let (enclosing, display) = carriers(false);
        for parameter in [1000.25, -640.5, 77.125] {
            let enclosed = wrapped(&enclosing, parameter);
            let shown = wrapped(&display, parameter);
            let miss = distance(enclosed.point_mm, shown.point_mm);
            assert!(miss <= shown.uncertainty_mm, "{parameter}: {miss}");
            let reduction = 16.0 * f64::EPSILON * (parameter.abs() + 1.0);
            assert!(
                shown.uncertainty_mm >= 600.0 * reduction,
                "{parameter}: {} under {}",
                shown.uncertainty_mm,
                600.0 * reduction
            );
            assert!(shown.uncertainty_mm <= 4.0 * enclosed.uncertainty_mm);
        }
    }

    // A million periods out the reduction is known to 3.6e-9 of a parameter
    // unit, micrometres on this curve and past what a display sample may
    // carry, though binary64 rounds the point itself to 1e-12 mm.
    #[test]
    fn a_reduction_past_the_display_bound_is_enclosed() {
        let (enclosing, display) = carriers(false);
        for parameter in [1_000_000.25, -3_000_000.5] {
            let enclosed = wrapped(&enclosing, parameter);
            let shown = wrapped(&display, parameter);
            assert!(enclosed.uncertainty_mm > DISPLAY_ROUNDING_MM);
            assert_eq!(
                enclosed.point_mm.map(f64::to_bits),
                shown.point_mm.map(f64::to_bits)
            );
            assert_eq!(
                enclosed.uncertainty_mm.to_bits(),
                shown.uncertainty_mm.to_bits()
            );
        }
    }

    // A whole number of periods lands on the seam, where the reduced box is
    // cut into one piece at each end of the domain and the sample spans both.
    // On an open curve it is uncertain by the gap between the ends. On a
    // closed one the two middles are 1,084 reductions apart, and the piece at
    // the far end is 1,283 more wide: a sample that kept only the middles
    // would stop at the first figure.
    #[test]
    fn a_display_sample_on_the_seam_spans_both_ends_like_the_enclosure() {
        for closed in [true, false] {
            let (enclosing, display) = carriers(closed);
            for parameter in [512.0, -100.0, 4096.0] {
                let enclosed = wrapped(&enclosing, parameter);
                let shown = wrapped(&display, parameter);
                let miss = distance(enclosed.point_mm, shown.point_mm);
                assert!(miss <= shown.uncertainty_mm, "{parameter}: {miss}");
                assert!(shown.uncertainty_mm <= 4.0 * enclosed.uncertainty_mm);
                assert!(enclosed.uncertainty_mm <= 4.0 * shown.uncertainty_mm);
                if closed {
                    let reduction = 16.0 * f64::EPSILON * (parameter.abs() + 1.0);
                    assert!(
                        shown.uncertainty_mm >= 1700.0 * reduction,
                        "{parameter}: {} under {}",
                        shown.uncertainty_mm,
                        1700.0 * reduction
                    );
                } else {
                    assert!(shown.uncertainty_mm > 999.999, "{parameter}");
                }
            }
        }
    }
}
