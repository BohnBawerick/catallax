//! Source parameter charts for numerical fitting, with interval enclosures.

mod analytic;
use super::enclosure::{EnclosingChart, Local};
use super::expression::{self as ex, Expr, Triple};
use super::*;
use crate::tolerant::plain::{Piece, PlainReader};
pub(crate) use analytic::AnalyticProjection;
use analytic::{AnalyticChart, Kind};
use catallax_numbers::{Ball, Interval, Rational, Refusal};
use catallax_shapes::{Point3, Vector3};
use std::collections::BTreeSet;
use std::sync::Arc;

/// Plane-angle unit of the containing representation.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum AngleUnit {
    /// Written angular parameters are radians.
    Radians,
    /// Written angular parameters are degrees.
    Degrees,
    /// Exact radians per written angular unit from a representation context.
    ScaledRadians(Rational),
}
impl AngleUnit {
    fn factor(&self) -> Expr {
        match self {
            Self::Radians => Expr::integer(1),
            Self::Degrees => Expr::pi().div(&Expr::integer(180)),
            Self::ScaledRadians(scale) => Expr::rational(scale.clone()),
        }
    }
}

/// Units of a chart's evaluated coordinates.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum CoordinateSpace {
    /// Physical Cartesian coordinates in millimetres.
    Millimetres,
    /// Raw surface parameters, which may mix angular and length units.
    SurfaceParameters,
}

/// One source carrier chart. It is not a finite face, edge or validity proof.
/// Wrapper instances remain listed so topology admission must apply their trims.
#[derive(Clone, Debug)]
pub struct ParameterChart {
    source: EntityId,
    dimension: usize,
    domain: [[Option<Rational>; 2]; 2],
    wrappers: Vec<EntityId>,
    coordinates: Coordinates,
    analytic: Option<Arc<AnalyticChart>>,
    coordinate_space: CoordinateSpace,
    /// A parameter with no limit whose unit step adds one fixed vector to
    /// the point, and that vector: an extrusion's sweep.
    ruling: Option<(usize, Triple)>,
    /// The coordinates as one program for [`Self::sample_box`], made at the
    /// first sample.
    compiled: std::sync::OnceLock<Arc<ex::Compiled>>,
}

/// A chart's coordinates in its parameters.
#[derive(Clone, Debug)]
enum Coordinates {
    Made(Triple),
    /// Of one span of a spline, worked out when they are first asked for.
    Later(Arc<Later>),
}
#[derive(Debug)]
struct Later {
    span: SplineSpan,
    made: std::sync::OnceLock<Triple>,
}
#[derive(Debug)]
enum SplineSpan {
    Curve(Arc<catallax_shapes::BSplineCurve>, usize),
    Surface(Arc<catallax_shapes::BSplineSurface>, [usize; 2]),
}
impl SplineSpan {
    fn chart(self, source: EntityId, dimension: usize) -> ParameterChart {
        let zero = Expr::integer(0);
        let mut chart = chart(source, dimension, [zero.clone(), zero.clone(), zero]);
        chart.coordinates = Coordinates::Later(Arc::new(Later {
            span: self,
            made: std::sync::OnceLock::new(),
        }));
        chart
    }
    fn coordinates(&self, dec: &mut Decider) -> Result<Triple, MappingError> {
        let inputs = [Expr::parameter(0), Expr::parameter(1)];
        match self {
            Self::Curve(curve, span) => {
                polynomials(&curve.span_polynomials(*span, dec)?, &inputs[..1], dec)
            }
            Self::Surface(surface, span) => {
                polynomials(&surface.span_polynomials(*span, dec)?, &inputs, dec)
            }
        }
    }
}
impl ParameterChart {
    fn coordinates(&self, dec: &mut Decider) -> Result<&Triple, MappingError> {
        match &self.coordinates {
            Coordinates::Made(made) => Ok(made),
            Coordinates::Later(later) => {
                if let Some(made) = later.made.get() {
                    return Ok(made);
                }
                let made = later.span.coordinates(dec)?;
                Ok(later.made.get_or_init(|| made))
            }
        }
    }

    /// This chart for a display carrier, which samples through
    /// [`Self::evaluate_box`]. It leaves behind the analytic form, the ruling
    /// and the program, which only [`Self::sample_box`] and a projection's
    /// filters read, and with them the constants they keep.
    pub(crate) fn for_display(&self) -> Self {
        Self {
            source: self.source,
            dimension: self.dimension,
            domain: self.domain.clone(),
            wrappers: self.wrappers.clone(),
            coordinates: self.coordinates.clone(),
            analytic: None,
            coordinate_space: self.coordinate_space,
            ruling: None,
            compiled: std::sync::OnceLock::new(),
        }
    }

    /// Whether the chart holds what only native sampling reads.
    #[cfg(test)]
    pub(crate) fn holds_sampling_state(&self) -> bool {
        self.analytic.is_some() || self.ruling.is_some() || self.compiled.get().is_some()
    }

    /// Original geometry instance requested by the caller.
    pub fn source(&self) -> EntityId {
        self.source
    }
    /// One for a curve or two for a surface.
    pub fn dimension(&self) -> usize {
        self.dimension
    }
    /// Evaluated coordinate units, independent of curve parameter units.
    pub fn coordinate_space(&self) -> CoordinateSpace {
        self.coordinate_space
    }
    /// Basis parameter limits. `None` means unbounded, not an inferred trim.
    pub fn domain(&self) -> &[[Option<Rational>; 2]; 2] {
        &self.domain
    }
    /// Retained trim, composite-segment or replica instances, outermost last.
    pub fn wrappers(&self) -> &[EntityId] {
        &self.wrappers
    }
    /// Enclose the carrier at source parameters. This is a whole-interval
    /// enclosure, not a sampled error estimate or a source-to-body certificate.
    pub fn evaluate(
        &self,
        parameters: &[Ball],
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        self.evaluate_derivative(parameters, &[], dec)
    }
    /// Enclose a mixed parameter derivative. Repeated axes request higher order.
    pub fn evaluate_derivative(
        &self,
        parameters: &[Ball],
        axes: &[usize],
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        if parameters.len() != self.dimension || axes.iter().any(|i| *i >= self.dimension) {
            return Err(error("wrong parameter dimension"));
        }
        for (parameter, limits) in parameters.iter().zip(&self.domain) {
            if limits[0].as_ref().is_some_and(|lo| parameter.lo() < *lo)
                || limits[1].as_ref().is_some_and(|hi| parameter.hi() > *hi)
            {
                return Err(error("parameter interval is outside its source knot span"));
            }
        }
        let bits = parameters.iter().map(Ball::precision).min().unwrap_or(0);
        self.evaluate_expressions(parameters, axes, bits, dec)
    }

    /// Enclose an exact rational parameter box, checking its source-domain
    /// limits before outward arithmetic rounding of the parameters.
    pub fn evaluate_box(
        &self,
        bounds: &[[Rational; 2]],
        precision: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        self.evaluate_box_derivative(bounds, &[], precision, dec)
    }

    pub(crate) fn sample_box(
        &self,
        bounds: &[[Rational; 2]],
        precision: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        let Some(chart) = &self.analytic else {
            return self.sample_coordinates(bounds, precision, dec);
        };
        self.validate_box(bounds, precision, dec)?;
        let parameters = std::array::from_fn(|i| parameter_ball(&bounds[i], precision));
        chart.sample(&parameters, precision, dec)
    }

    /// [`Self::evaluate_box`], from the chart's program: the same balls,
    /// charged a unit for each of the program's steps. The walk answers
    /// where the program declines.
    fn sample_coordinates(
        &self,
        bounds: &[[Rational; 2]],
        precision: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        self.validate_box(bounds, precision, dec)?;
        let compiled = if let Some(compiled) = self.compiled.get() {
            compiled
        } else {
            // A sample costs at least a unit, and its own charge is known
            // only once the program is.
            dec.check_work_at_least(1)?;
            let coordinates = self.coordinates(dec)?;
            self.compiled
                .get_or_init(|| Arc::new(ex::Compiled::new(coordinates)))
        };
        let parameters = bounds
            .iter()
            .map(|range| parameter_ball(range, precision))
            .collect::<Vec<_>>();
        if let Some(point) = compiled.evaluate(&parameters, precision, dec)? {
            return Ok(point);
        }
        self.evaluate_expressions(&parameters, &[], precision, dec)
    }

    pub(crate) fn analytic_projection(
        &self,
        precision: u32,
        dec: &mut Decider,
    ) -> Result<Option<AnalyticProjection>, MappingError> {
        self.analytic
            .as_ref()
            .map_or(Ok(None), |chart| chart.projection(precision, dec))
    }

    /// Enclose a mixed derivative over an exact rational parameter box.
    /// Polynomial extensions only bound rounding around the validated box;
    /// requests outside the source knot span still refuse.
    pub fn evaluate_box_derivative(
        &self,
        bounds: &[[Rational; 2]],
        axes: &[usize],
        precision: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        if axes.iter().any(|i| *i >= self.dimension) {
            return Err(error("wrong parameter dimension"));
        }
        self.validate_box(bounds, precision, dec)?;
        let parameters = bounds
            .iter()
            .map(|range| parameter_ball(range, precision))
            .collect::<Vec<_>>();
        self.evaluate_expressions(&parameters, axes, precision, dec)
    }

    fn validate_box(
        &self,
        bounds: &[[Rational; 2]],
        precision: u32,
        dec: &Decider,
    ) -> Result<(), MappingError> {
        if bounds.len() != self.dimension {
            return Err(error("wrong parameter dimension"));
        }
        if precision == 0 || precision > dec.policy().max_precision_bits {
            return Err(Refusal::new(
                "numbers.precision-limit",
                "parameter evaluation exceeds the caller's precision allowance",
            )
            .into());
        }
        for (range, limits) in bounds.iter().zip(&self.domain) {
            if range[0] > range[1]
                || limits[0].as_ref().is_some_and(|lo| range[0] < *lo)
                || limits[1].as_ref().is_some_and(|hi| range[1] > *hi)
            {
                return Err(error("parameter interval is outside its source knot span"));
            }
        }
        Ok(())
    }

    /// Compile the chart for binary64 enclosures of its samples.
    pub(crate) fn enclosing(&self, dec: &Decider) -> Result<EnclosingChart, MappingError> {
        catallax_numbers::uncharged_memo(|| {
            let mut own = Decider::new(*dec.policy());
            own.set_deadline(dec.deadline());
            self.enclose_chart(&mut own)
        })
    }

    fn enclose_chart(&self, dec: &mut Decider) -> Result<EnclosingChart, MappingError> {
        let ruling = match &self.ruling {
            Some((axis, vector)) => {
                let vector = ex::Enclosing::compile(vector, dec)?.over(&[]);
                vector
                    .iter()
                    .all(Interval::is_finite)
                    .then_some((*axis, vector))
            }
            None => None,
        };
        let coordinates = self.coordinates(dec)?;
        let program = ex::Enclosing::compile(coordinates, dec)?;
        let limits = self.domain.each_ref().map(|limits| {
            limits
                .each_ref()
                .map(|limit| limit.as_ref().map(Interval::from_rational))
        });
        // Where the chart's samples can be, from the expressions in binary64.
        // A sweep whose vector binary64 cannot hold is no ruling here: its
        // parameter is one without limit like any other.
        let ruled = ruling.as_ref().map(|(axis, _)| *axis);
        let mut variables = [ex::Model::unknown(); 2];
        let mut split = [false; 2];
        for axis in 0..self.dimension.min(2) {
            if ruled == Some(axis) {
                variables[axis] =
                    ex::Model::constant(Interval::point(0.0).unwrap_or(Interval::entire()));
            } else if let [Some(low), Some(high)] = &limits[axis] {
                variables[axis] = ex::Model::parameter(axis, low.lo(), high.hi());
                split[axis] = low.lo() < high.hi();
            }
        }
        let mut models = program.models(&variables[..self.dimension.min(2)]);
        // A quarter of a coordinate's range unknown is a chart binary64 has
        // lost to cancellation. Its exact reading takes rational arithmetic
        // of about the size of the expressions again.
        let poor = models.iter().any(|model| {
            let range = model.range();
            !range.is_finite() || model.slack() > 0.25 * range.width()
        });
        let mut local = None;
        // A ruled chart's reading is its point before the sweep: without the
        // sweep's vector it says nothing of the point.
        if poor && (self.ruling.is_none() || ruling.is_some()) {
            dec.charge_work(program.len() as u64)?;
            local = self.local(coordinates, ruled, dec)?;
            if let Some(local) = &local {
                models = local.models;
                split = local.taken;
            }
        }
        Ok(EnclosingChart {
            local,
            models,
            split,
            program,
            dimension: self.dimension,
            limits,
            ruling,
        })
    }

    /// The chart's coordinates as models read exactly about the middle of
    /// its domain, where they are polynomials or quotients of polynomials
    /// with rational coefficients: a spline span, or one swept along
    /// `ruled`, whose parameter is held at zero.
    fn local(
        &self,
        coordinates: &Triple,
        ruled: Option<usize>,
        dec: &Decider,
    ) -> Result<Option<Local>, Refusal> {
        let mut taken = [false; 2];
        let mut frames = [None, None];
        for axis in 0..self.dimension.min(2) {
            if ruled == Some(axis) {
                frames[axis] = Some((Rational::zero(), Rational::zero()));
            } else if let [Some(low), Some(high)] = &self.domain[axis] {
                frames[axis] = Some(((low + high).mul_pow2(-1), (high - low).mul_pow2(-1)));
                taken[axis] = true;
            }
        }
        let Some(spans) = ex::spans(coordinates, &frames, dec)? else {
            return Ok(None);
        };
        let models = spans.map(|(terms, divisor)| {
            let value = ex::Model::of_terms(&terms);
            match divisor {
                Some(divisor) => value.divided(&ex::Model::of_terms(&divisor)),
                None => value,
            }
        });
        let frame = |pick: fn(&(Rational, Rational)) -> &Rational, unused: f64| {
            frames.each_ref().map(|frame| match frame {
                Some(frame) => Interval::from_rational(pick(frame)),
                None => Interval::point(unused).unwrap_or(Interval::entire()),
            })
        };
        Ok(Some(Local {
            models,
            middle: frame(|frame| &frame.0, 0.0),
            half: frame(|frame| &frame.1, 1.0),
            taken,
        }))
    }

    /// Compile the chart for binary64 sampling. The work is charged once,
    /// here, by the size of the chart's expressions.
    pub fn binary64(&self, dec: &mut Decider) -> Result<Binary64Chart, MappingError> {
        Ok(Binary64Chart {
            program: ex::Program::compile(self.coordinates(dec)?, dec)?,
            folded: std::sync::OnceLock::new(),
            dimension: self.dimension,
        })
    }

    /// [`Self::binary64`] with each parameter read from the middle of the
    /// chart's domain, in units of half its width. A spline span is written in
    /// powers of its source parameter, and at a high degree far from zero
    /// those powers cancel past what binary64 holds. The same polynomials
    /// about the span's middle, taken exactly, do not. `None` for a chart
    /// with no limits, or whose coordinates are not such polynomials.
    pub(crate) fn binary64_centred(
        &self,
        dec: &mut Decider,
    ) -> Result<Option<Binary64Chart>, MappingError> {
        let axes = self.dimension.min(2);
        let mut frames = [None, None];
        let mut local = [Expr::integer(0), Expr::integer(0)];
        for axis in 0..axes {
            let [Some(low), Some(high)] = &self.domain[axis] else {
                return Ok(None);
            };
            let (middle, half) = ((low + high).mul_pow2(-1), (high - low).mul_pow2(-1));
            if half.is_zero() {
                return Ok(None);
            }
            local[axis] = Expr::parameter(axis)
                .sub(&Expr::rational(middle.clone()))
                .div(&Expr::rational(half.clone()));
            frames[axis] = Some((middle, half));
        }
        let Some(spans) = ex::spans(self.coordinates(dec)?, &frames, dec)? else {
            return Ok(None);
        };
        let nested = |terms: &[([usize; 2], Rational)]| {
            let zero = Expr::integer(0);
            let mut rows = std::collections::BTreeMap::<usize, Vec<(usize, &Rational)>>::new();
            for ([u, v], coefficient) in terms {
                rows.entry(*v).or_default().push((*u, coefficient));
            }
            // Horner's rule from the highest power, one row of powers of the
            // first parameter for each power of the second.
            let horner = |terms: Vec<(usize, Expr)>, x: &Expr| {
                let highest = terms.iter().map(|(power, _)| *power).max().unwrap_or(0);
                (0..=highest).rev().fold(zero.clone(), |sum, power| {
                    let sum = sum.mul(x);
                    terms
                        .iter()
                        .filter(|(each, _)| *each == power)
                        .fold(sum, |sum, (_, term)| sum.add(term))
                })
            };
            let rows = rows
                .into_iter()
                .map(|(v, row)| {
                    let row = row
                        .into_iter()
                        .map(|(u, coefficient)| (u, Expr::rational(coefficient.clone())))
                        .collect();
                    (v, horner(row, &local[0]))
                })
                .collect();
            horner(rows, &local[1])
        };
        let coordinates = spans.map(|(terms, divisor)| {
            let value = nested(&terms);
            match divisor {
                Some(divisor) => value.div(&nested(&divisor)),
                None => value,
            }
        });
        Ok(Some(Binary64Chart {
            program: ex::Program::compile(&coordinates, dec)?,
            folded: std::sync::OnceLock::new(),
            dimension: self.dimension,
        }))
    }

    fn evaluate_expressions(
        &self,
        parameters: &[Ball],
        axes: &[usize],
        bits: u32,
        dec: &mut Decider,
    ) -> Result<[Ball; 3], MappingError> {
        let mut coordinates = self.coordinates(dec)?.clone();
        for axis in axes {
            coordinates = ex::derivative(&coordinates, *axis, dec)?;
        }
        Ok([
            coordinates[0].evaluate(parameters, bits, dec)?,
            coordinates[1].evaluate(parameters, bits, dec)?,
            coordinates[2].evaluate(parameters, bits, dec)?,
        ])
    }
}

fn parameter_ball([a, b]: &[Rational; 2], precision: u32) -> Ball {
    Ball::from_rational(a, precision).hull(&Ball::from_rational(b, precision))
}
/// A [`ParameterChart`] compiled for binary64 evaluation.
///
/// It evaluates the same expressions as [`ParameterChart::evaluate_box`] at
/// the middle of a parameter box, rounded, with a running bound on the
/// rounding error and on the box's own width in place of an enclosure. Display sampling takes thousands of points per face and claims
/// no bound on any of them; an interval evaluation of each costs a body's
/// whole work allowance. Nothing that fits or certifies geometry may use it.
/// The edge-gap checker of roadmap item 3.0A reads edge copies with it and
/// adds the bound of its samples to the measurement error it reports
/// (Checkpoint 2 decisions, section 4.2 step 7).
#[derive(Clone, Debug)]
pub struct Binary64Chart {
    program: ex::Program,
    /// The program with nothing worked out twice, made for the first sample: a
    /// carrier has a chart for every patch, and most are never sampled.
    folded: std::sync::OnceLock<ex::Program>,
    dimension: usize,
}
impl Binary64Chart {
    fn folded(&self) -> &ex::Program {
        self.folded.get_or_init(|| self.program.folded())
    }
    /// [`Self::evaluate`] for a single look, at the program as it was compiled.
    pub(crate) fn glance(&self, parameters: &[f64], radii: &[f64]) -> ([f64; 3], f64) {
        self.run(&self.program, parameters, radii)
    }
    /// The chart's coordinates at `parameters`, which the caller keeps inside
    /// the chart's domain, and the bound on the point's distance. `radii`
    /// says how far each parameter is known: a parameter reduced modulo a
    /// period is known to the rounding of that reduction, and the bound
    /// carries what that moves the point by, with the rounding of every step.
    /// The bound is not finite at a singular point. Where it is too large for
    /// the caller's purpose, binary64 cannot answer and the caller needs
    /// [`ParameterChart::evaluate_box`].
    pub fn evaluate(&self, parameters: &[f64], radii: &[f64]) -> ([f64; 3], f64) {
        self.run(self.folded(), parameters, radii)
    }
    fn run(&self, program: &ex::Program, parameters: &[f64], radii: &[f64]) -> ([f64; 3], f64) {
        let known: Vec<(f64, f64)> = parameters
            .iter()
            .take(self.dimension)
            .enumerate()
            .map(|(axis, parameter)| (*parameter, radii.get(axis).copied().unwrap_or(0.0)))
            .collect();
        let values = program.evaluate(&known);
        (
            values.map(|(value, _)| value),
            values
                .iter()
                .fold(0.0f64, |bound, (_, each)| bound.hypot(*each)),
        )
    }
    /// Work one evaluation is charged: a sixty-fourth of a unit for each
    /// binary64 step, where an enclosing evaluation charges a unit per node.
    pub fn work(&self) -> u64 {
        self.folded().len().div_ceil(64) as u64
    }
}

/// A composite the plain reader cannot lay out.
fn unread(cause: crate::tolerant::Error) -> MappingError {
    match cause {
        crate::tolerant::Error::Numerical(refusal) => refusal.into(),
        crate::tolerant::Error::Source(refusal) => refusal.into(),
    }
}
fn error(detail: &str) -> MappingError {
    Refusal::new("import.geometry-parameter-mapping", detail).into()
}
fn real_vector(v: &Vector3) -> Triple {
    [
        Expr::constant(v.x.clone()),
        Expr::constant(v.y.clone()),
        Expr::constant(v.z.clone()),
    ]
}
fn real_point(p: &Point3) -> Triple {
    [
        Expr::constant(p.x.clone()),
        Expr::constant(p.y.clone()),
        Expr::constant(p.z.clone()),
    ]
}
fn domain() -> [[Option<Rational>; 2]; 2] {
    [[None, None], [None, None]]
}
fn chart(id: EntityId, dimension: usize, coordinates: Triple) -> ParameterChart {
    ParameterChart {
        source: id,
        dimension,
        domain: domain(),
        wrappers: Vec::new(),
        coordinates: Coordinates::Made(coordinates),
        analytic: None,
        coordinate_space: CoordinateSpace::Millimetres,
        ruling: None,
        compiled: std::sync::OnceLock::new(),
    }
}
fn frame_point(f: &Frame, local: &Triple) -> Triple {
    let mut out = real_point(&f.origin);
    for (axis, value) in f.axes.iter().zip(local) {
        out = ex::add(&out, &ex::scale(&real_vector(axis), value));
    }
    out
}

impl ParsedStep {
    /// Read differentiable source curve carriers in their written parameter
    /// units. Spline spans and composite segments remain separate charts.
    /// Cartesian-only trims remain declarations for the topology mapper.
    pub fn curve_charts(
        &self,
        id: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        Compiler {
            source: self,
            length_mm: length_mm.clone(),
            angles,
            active: BTreeSet::new(),
            inputs: [Expr::parameter(0), Expr::parameter(1)],
            backwards: [false; 2],
        }
        .curve(id, 0, dec)
    }
    /// Read complete source surface carriers, including offsets, sweeps and
    /// spindle tori. Rectangular and curve bounds remain explicit wrappers.
    pub fn surface_charts(
        &self,
        id: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        Compiler {
            source: self,
            length_mm: length_mm.clone(),
            angles,
            active: BTreeSet::new(),
            inputs: [Expr::parameter(0), Expr::parameter(1)],
            backwards: [false; 2],
        }
        .surface(id, dec)
    }
    /// [`Self::curve_charts`], where a spline's charts work out their
    /// coordinates only once they are asked for: a reader that needs no more
    /// than their limits is spared the rest.
    pub(crate) fn curve_charts_later(
        &self,
        id: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        let Geometry::Curve(Curve::BSpline(_)) = self.geometry(id, dec)? else {
            return self.curve_charts(id, length_mm, angles, dec);
        };
        let scale = std::array::from_fn(|_| length_mm.clone());
        let native = Arc::new(self.spline_curve(id, &scale, dec)?.to_curve(dec)?);
        let charts = native.spans().map(|(span, limits)| {
            let mut chart = SplineSpan::Curve(Arc::clone(&native), span).chart(id, 1);
            chart.domain[0] = limits.map(|limit| Some(limit.clone()));
            chart
        });
        Ok(charts.collect())
    }
    /// [`Self::surface_charts`], as [`Self::curve_charts_later`] reads curves.
    pub(crate) fn surface_charts_later(
        &self,
        id: EntityId,
        length_mm: &Rational,
        angles: AngleUnit,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        let Geometry::Surface(Surface::BSpline(_)) = self.geometry(id, dec)? else {
            return self.surface_charts(id, length_mm, angles, dec);
        };
        let native = Arc::new(self.spline_surface(id, length_mm, dec)?.to_surface(dec)?);
        let charts = native.span_indices().map(|span| {
            let mut chart = SplineSpan::Surface(Arc::clone(&native), span).chart(id, 2);
            for (axis, knots) in native.knots().into_iter().enumerate() {
                let limits = [&knots[span[axis]], &knots[span[axis] + 1]];
                chart.domain[axis] = limits.map(|limit| Some(limit.clone()));
            }
            chart
        });
        Ok(charts.collect())
    }
}
struct Compiler<'a> {
    source: &'a ParsedStep,
    length_mm: Rational,
    angles: AngleUnit,
    active: BTreeSet<EntityId>,
    /// The parameters of the carrier being read, in those of the whole: its
    /// own, or where a composite puts its pieces.
    inputs: [Expr; 2],
    /// Whether a parameter runs against the whole's.
    backwards: [bool; 2],
}
impl Compiler<'_> {
    /// Reads with `axis` running over one piece of a composite, and puts what
    /// was read on the piece's part of the whole's parameter.
    fn piece<T>(
        &mut self,
        axis: usize,
        piece: &Piece,
        read: impl FnOnce(&mut Self) -> Result<T, MappingError>,
    ) -> Result<T, MappingError> {
        let slope = piece.slope();
        let own = &piece.run[0] - &(&slope * &piece.whole[0]);
        let input = Expr::rational(own).add(&self.inputs[axis].mul(&Expr::rational(slope.clone())));
        let outer = (
            std::mem::replace(&mut self.inputs[axis], input),
            self.backwards[axis],
        );
        self.backwards[axis] ^= slope < Rational::zero();
        let result = read(self);
        (self.inputs[axis], self.backwards[axis]) = outer;
        result
    }
    fn enter(&mut self, id: EntityId, dec: &mut Decider) -> Result<(), MappingError> {
        dec.charge_work(1)?;
        if self.active.len() > rules::NESTED || !self.active.insert(id) {
            return Err(rules::too_deep(id).into());
        }
        Ok(())
    }
    fn frame(&self, id: EntityId, dec: &mut Decider) -> Result<Frame, MappingError> {
        self.source.axis_placement(id, &self.length_mm, dec)
    }
    fn point(&self, id: EntityId, dec: &mut Decider) -> Result<Triple, MappingError> {
        Ok(self
            .source
            .cartesian_point(id, &std::array::from_fn(|_| self.length_mm.clone()), dec)?
            .map(Expr::rational))
    }
    fn direction(&self, id: EntityId, dec: &mut Decider) -> Result<Triple, MappingError> {
        Ok(real_vector(&self.source.unit_direction(id, dec)?))
    }
    fn length(&self, v: &Rational) -> Expr {
        Expr::rational(v * &self.length_mm)
    }
    fn analytic_chart(
        &self,
        id: EntityId,
        placement: EntityId,
        kind: Kind,
        dec: &mut Decider,
    ) -> Result<ParameterChart, MappingError> {
        let frame = self.frame(placement, dec)?;
        let [u, v] = self.inputs.clone();
        let length = Expr::rational(self.length_mm.clone());
        let angle = self.angles.factor();
        let a = u.mul(&angle);
        let b = v.mul(&angle);
        let height = v.mul(&length);
        let radial = |radius: &Expr, z| [radius.mul(&a.cos()), radius.mul(&a.sin()), z];
        let number = |value: &Rational| Expr::rational(value.clone());
        let local = match &kind {
            Kind::Plane => [u.mul(&length), height, Expr::integer(0)],
            Kind::Cylinder(r) => radial(&number(r), height),
            Kind::Cone(r, semi_angle) => {
                let semi_angle = number(semi_angle).mul(&angle);
                let radius = number(r).add(&height.mul(&semi_angle.sin().div(&semi_angle.cos())));
                radial(&radius, height)
            }
            Kind::Sphere(r) => {
                let radius = number(r);
                radial(&radius.mul(&b.cos()), radius.mul(&b.sin()))
            }
            Kind::Torus(major, minor) => {
                let minor = number(minor);
                radial(
                    &number(major).add(&minor.mul(&b.cos())),
                    minor.mul(&b.sin()),
                )
            }
        };
        let mut result = chart(id, 2, frame_point(&frame, &local));
        if matches!(kind, Kind::Sphere(_)) {
            let latitude = Expr::pi()
                .div(&Expr::integer(2))
                .div(&angle)
                .evaluate(&[], 96, dec)?;
            let limit = latitude.lo().abs().max(latitude.hi().abs());
            result.domain[1] = [Some(-&limit), Some(limit)];
        }
        if self.active.len() == 1 {
            result.analytic = Some(Arc::new(AnalyticChart {
                frame,
                length: self.length_mm.clone(),
                angle,
                kind,
                kept: Default::default(),
            }));
        }
        Ok(result)
    }

    fn torus_coordinates(
        &self,
        placement: EntityId,
        major: &Expr,
        minor: &Expr,
        angles: [&Expr; 2],
        dec: &mut Decider,
    ) -> Result<Triple, MappingError> {
        let [a, b] = angles;
        let radial = major.add(&minor.mul(&b.cos()));
        Ok(frame_point(
            &self.frame(placement, dec)?,
            &[
                radial.mul(&a.cos()),
                radial.mul(&a.sin()),
                minor.mul(&b.sin()),
            ],
        ))
    }
    fn curve(
        &mut self,
        id: EntityId,
        axis: usize,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        self.enter(id, dec)?;
        let Geometry::Curve(curve) = self.source.geometry(id, dec)? else {
            return Err(error("expected CURVE"));
        };
        if let Some(why) = curve.undefined() {
            return Err(error(why));
        }
        let t = self.inputs[axis].clone();
        let zero = Expr::integer(0);
        let mut out = match curve {
            Curve::Line(p, v) => {
                let Geometry::Vector(direction, magnitude) = self.source.geometry(v, dec)? else {
                    return Err(error("expected VECTOR"));
                };
                vec![chart(
                    id,
                    1,
                    ex::add(
                        &self.point(p, dec)?,
                        &ex::scale(
                            &self.direction(direction, dec)?,
                            &t.mul(&self.length(&rules::line_step(&magnitude))),
                        ),
                    ),
                )]
            }
            Curve::Circle(p, r) => {
                let a = t.mul(&self.angles.factor());
                vec![chart(
                    id,
                    1,
                    frame_point(
                        &self.frame(p, dec)?,
                        &[
                            self.length(&r).mul(&a.cos()),
                            self.length(&r).mul(&a.sin()),
                            zero,
                        ],
                    ),
                )]
            }
            Curve::Ellipse(p, a, b) => {
                let t = t.mul(&self.angles.factor());
                vec![chart(
                    id,
                    1,
                    frame_point(
                        &self.frame(p, dec)?,
                        &[
                            self.length(&a).mul(&t.cos()),
                            self.length(&b).mul(&t.sin()),
                            zero,
                        ],
                    ),
                )]
            }
            Curve::Hyperbola(p, a, b) => {
                let positive = t.exp();
                let negative = t.neg().exp();
                let cosh = positive.add(&negative).div(&Expr::integer(2));
                let sinh = positive.sub(&negative).div(&Expr::integer(2));
                vec![chart(
                    id,
                    1,
                    frame_point(
                        &self.frame(p, dec)?,
                        &[self.length(&a).mul(&cosh), self.length(&b).mul(&sinh), zero],
                    ),
                )]
            }
            Curve::Parabola(p, f) => {
                let t = t.mul(&Expr::rational(self.length_mm.clone()));
                vec![chart(
                    id,
                    1,
                    frame_point(
                        &self.frame(p, dec)?,
                        &[
                            t.pow(2).div(&Expr::integer(4).mul(&self.length(&f))),
                            t,
                            zero,
                        ],
                    ),
                )]
            }
            Curve::BSpline(_) | Curve::Polyline(_) => {
                let native = self
                    .source
                    .spline_curve(id, &std::array::from_fn(|_| self.length_mm.clone()), dec)?
                    .to_curve(dec)?;
                let mut charts = Vec::new();
                for (span, interval) in native.spans() {
                    let polys = native.span_polynomials(span, dec)?;
                    let p = polynomials(&polys, std::slice::from_ref(&t), dec)?;
                    let mut c = chart(id, 1, p);
                    c.domain[axis] = [Some(interval[0].clone()), Some(interval[1].clone())];
                    charts.push(c);
                }
                charts
            }
            Curve::Trimmed(parent, _, _, _) => self.curve(parent, axis, dec)?,
            Curve::SurfaceCurve(parent, _, _, _) => self.curve(parent, axis, dec)?,
            Curve::Replica(parent, transform) => {
                let mut charts = self.curve(parent, axis, dec)?;
                for c in &mut charts {
                    let moved = self.transform(c.coordinates(dec)?, transform, dec)?;
                    c.coordinates = Coordinates::Made(moved);
                }
                charts
            }
            Curve::Offset3d(parent, distance, _, direction) => {
                // The side is that of the way the parent runs.
                let against = self.backwards[axis] != self.source.curve_runs_back(parent, dec)?;
                let mut charts = self.curve(parent, axis, dec)?;
                let normal = self.direction(direction, dec)?;
                for c in &mut charts {
                    let tangent = ex::derivative(c.coordinates(dec)?, axis, dec)?;
                    // OCCT negates STEP distance before its tangent x reference convention.
                    let distance = if against {
                        self.length(&distance)
                    } else {
                        self.length(&distance).neg()
                    };
                    let offset = ex::scale(&ex::unit(&ex::cross(&tangent, &normal)), &distance);
                    let moved = ex::add(c.coordinates(dec)?, &offset);
                    c.coordinates = Coordinates::Made(moved);
                }
                charts
            }
            Curve::Composite(segments, _) => {
                let pieces = PlainReader::new(self.source, &self.length_mm, &self.angles).segments(
                    &segments,
                    self.active.len(),
                    dec,
                );
                let mut charts = Vec::new();
                for piece in pieces.map_err(unread)? {
                    let part = self.piece(axis, &piece, |compiler| {
                        compiler.curve(piece.parent, axis, dec)
                    })?;
                    charts.extend(part.into_iter().filter_map(|mut c| {
                        c.wrappers.push(piece.entity);
                        c.domain[axis] = piece.within(&c.domain[axis])?;
                        Some(c)
                    }));
                }
                charts
            }
            Curve::Pcurve(_, representation) => {
                let rep = self.source.representation(representation)?;
                let mut charts = Vec::new();
                let length = std::mem::replace(&mut self.length_mm, Rational::one());
                let angle = std::mem::replace(&mut self.angles, AngleUnit::Radians);
                for item in rep.items {
                    charts.extend(self.curve(item, axis, dec)?);
                }
                self.length_mm = length;
                self.angles = angle;
                for c in &mut charts {
                    c.coordinate_space = CoordinateSpace::SurfaceParameters;
                }
                charts
            }
        };
        for c in &mut out {
            if c.source != id {
                c.wrappers.push(id);
            }
            c.source = id;
        }
        self.active.remove(&id);
        Ok(out)
    }
    /// The curve a surface is swept from, as much of it as the surface has. An
    /// edge's vertices say how much of its curve it takes. A surface takes what
    /// a trim leaves of its profile, and half of one that would sweep every
    /// point twice, as a whole circle does a ball.
    fn profile(
        &mut self,
        surface: EntityId,
        id: EntityId,
        axis: usize,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        let mut charts = self.curve(id, axis, dec)?;
        let arc = PlainReader::new(self.source, &self.length_mm, &self.angles)
            .swept_arc(surface, self.active.len(), dec)
            .map_err(unread)?;
        if let Some([low, high]) = arc {
            for c in &mut charts {
                let [from, to] = &mut c.domain[axis];
                *from = Some(
                    from.take()
                        .map_or(low.clone(), |from| from.max(low.clone())),
                );
                *to = Some(to.take().map_or(high.clone(), |to| to.min(high.clone())));
            }
        }
        Ok(charts)
    }
    fn surface(
        &mut self,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<Vec<ParameterChart>, MappingError> {
        self.enter(id, dec)?;
        let Geometry::Surface(surface) = self.source.geometry(id, dec)? else {
            return Err(error("expected SURFACE"));
        };
        let [u, v] = self.inputs.clone();
        let a = u.mul(&self.angles.factor());
        let b = v.mul(&self.angles.factor());
        let zero = Expr::integer(0);
        let mut out = match surface {
            Surface::Plane(p) => vec![self.analytic_chart(id, p, Kind::Plane, dec)?],
            Surface::Cylinder(p, r) => {
                vec![self.analytic_chart(id, p, Kind::Cylinder(&r * &self.length_mm), dec)?]
            }
            Surface::Cone(p, r, angle) => {
                vec![self.analytic_chart(id, p, Kind::Cone(&r * &self.length_mm, angle), dec)?]
            }
            Surface::Sphere(p, r) => {
                vec![self.analytic_chart(id, p, Kind::Sphere(&r * &self.length_mm), dec)?]
            }
            Surface::Torus(p, major, minor, _) => {
                let [major, minor] =
                    rules::ring_radii(&major, &minor).map(|radius| &radius * &self.length_mm);
                vec![self.analytic_chart(id, p, Kind::Torus(major, minor), dec)?]
            }
            Surface::BSpline(_) => {
                let native = self
                    .source
                    .spline_surface(id, &self.length_mm, dec)?
                    .to_surface(dec)?;
                let mut charts = Vec::new();
                let mut spans = native.span_polynomial_evaluator();
                for span in native.span_indices() {
                    let p = polynomials(&spans.evaluate(span, dec)?, &[u.clone(), v.clone()], dec)?;
                    let mut c = chart(id, 2, p);
                    for axis in 0..2 {
                        let knots = native.knots()[axis];
                        c.domain[axis] = [
                            Some(knots[span[axis]].clone()),
                            Some(knots[span[axis] + 1].clone()),
                        ];
                    }
                    charts.push(c);
                }
                charts
            }
            Surface::Extrusion(profile, vector) => {
                let Geometry::Vector(direction, magnitude) = self.source.geometry(vector, dec)?
                else {
                    return Err(error("expected extrusion VECTOR"));
                };
                let direction = self.direction(direction, dec)?;
                let sense = Expr::integer(rules::sweep_sense(&magnitude));
                let distance = v.mul(&Expr::rational(self.length_mm.clone())).mul(&sense);
                // The sweep one unit of `v` adds, for the binary64 enclosures.
                let per_unit = Expr::rational(self.length_mm.clone()).mul(&sense);
                let mut charts = self.profile(id, profile, 0, dec)?;
                for c in &mut charts {
                    if c.coordinate_space != CoordinateSpace::Millimetres {
                        return Err(error("extrusion profile is a parameter-space curve"));
                    }
                    c.dimension = 2;
                    let swept = ex::add(c.coordinates(dec)?, &ex::scale(&direction, &distance));
                    c.coordinates = Coordinates::Made(swept);
                    c.ruling = Some((1, ex::scale(&direction, &per_unit)));
                }
                charts
            }
            Surface::Revolution(profile, placement) => {
                let Geometry::Axis1Placement(origin, axis) =
                    self.source.geometry(placement, dec)?
                else {
                    return Err(error("expected AXIS1_PLACEMENT"));
                };
                let origin = self.point(origin, dec)?;
                let axis = match axis {
                    Some(id) => self.direction(id, dec)?,
                    None => [zero.clone(), zero.clone(), Expr::integer(1)],
                };
                let mut charts = self.profile(id, profile, 1, dec)?;
                for c in &mut charts {
                    if c.coordinate_space != CoordinateSpace::Millimetres {
                        return Err(error("revolution profile is a parameter-space curve"));
                    }
                    let relative = ex::sub(c.coordinates(dec)?, &origin);
                    let axial = ex::scale(&axis, &ex::dot(&axis, &relative));
                    let radial = ex::sub(&relative, &axial);
                    c.coordinates = Coordinates::Made(ex::add(
                        &origin,
                        &ex::add(
                            &axial,
                            &ex::add(
                                &ex::scale(&radial, &a.cos()),
                                &ex::scale(&ex::cross(&axis, &radial), &a.sin()),
                            ),
                        ),
                    ));
                    c.dimension = 2;
                }
                charts
            }
            Surface::RectangularTrim(parent, _, _) | Surface::CurveBounded(parent, _, _) => {
                self.surface(parent, dec)?
            }
            Surface::Replica(parent, transform) => {
                let mut charts = self.surface(parent, dec)?;
                for c in &mut charts {
                    let moved = self.transform(c.coordinates(dec)?, transform, dec)?;
                    c.coordinates = Coordinates::Made(moved);
                    c.ruling = None;
                }
                charts
            }
            Surface::Offset(..) => {
                let rules::OffsetStack {
                    basis: parent,
                    distance,
                    through,
                    ..
                } = self.source.offset_stack(id, dec)?;
                let ring = match self.source.geometry(parent, dec)? {
                    Geometry::Surface(Surface::Torus(p, major, minor, _)) => {
                        let [major, minor] = rules::ring_radii(&major, &minor);
                        (major > minor && !minor.is_zero()).then_some((p, major, minor))
                    }
                    _ => None,
                };
                let mut charts = if let Some((p, major, minor)) = ring {
                    // The regular basis normal is cos(v)*radial + sin(v)*axis.
                    // Keep signed r+d and the original UV even across a collapse;
                    // no equivalent checked torus or embedding is asserted.
                    vec![chart(
                        parent,
                        2,
                        self.torus_coordinates(
                            p,
                            &self.length(&major),
                            &self.length(&(&minor + &distance)),
                            [&a, &b],
                            dec,
                        )?,
                    )]
                } else {
                    let against = (self.backwards[0] != self.backwards[1])
                        != self.source.surface_faces_back(parent, dec)?;
                    let mut charts = self.surface(parent, dec)?;
                    for c in &mut charts {
                        c.ruling = None;
                        let du = ex::derivative(c.coordinates(dec)?, 0, dec)?;
                        let dv = ex::derivative(c.coordinates(dec)?, 1, dec)?;
                        let distance = if against {
                            self.length(&distance).neg()
                        } else {
                            self.length(&distance)
                        };
                        let moved = ex::add(
                            c.coordinates(dec)?,
                            &ex::scale(&ex::unit(&ex::cross(&du, &dv)), &distance),
                        );
                        c.coordinates = Coordinates::Made(moved);
                    }
                    charts
                };
                for c in &mut charts {
                    c.wrappers.extend(through[1..].iter().rev());
                }
                charts
            }
            Surface::RectangularComposite(rows) => {
                let patches = PlainReader::new(self.source, &self.length_mm, &self.angles).patches(
                    &rows,
                    self.active.len(),
                    dec,
                );
                let mut charts = Vec::new();
                for [across, along] in patches.map_err(unread)? {
                    let part = self.piece(0, &across, |compiler| {
                        compiler.piece(1, &along, |compiler| compiler.surface(across.parent, dec))
                    })?;
                    charts.extend(part.into_iter().filter_map(|mut c| {
                        c.wrappers.push(across.entity);
                        c.domain = [across.within(&c.domain[0])?, along.within(&c.domain[1])?];
                        Some(c)
                    }));
                }
                charts
            }
        };
        for c in &mut out {
            if c.source != id {
                c.wrappers.push(id);
            }
            c.source = id;
        }
        self.active.remove(&id);
        Ok(out)
    }
    fn transform(
        &self,
        p: &Triple,
        id: EntityId,
        dec: &mut Decider,
    ) -> Result<Triple, MappingError> {
        let Geometry::Transformation(t) = self.source.geometry(id, dec)? else {
            return Err(error("expected Cartesian transformation"));
        };
        let x = match t.axes[0] {
            Some(id) => self.direction(id, dec)?,
            None => [Expr::integer(1), Expr::integer(0), Expr::integer(0)],
        };
        let origin = self.point(t.origin, dec)?;
        if t.dimension == Some(2) {
            if t.axes[1].is_some() || t.scales[0].as_ref().is_some_and(|s| *s != Rational::one()) {
                return Err(error(
                    "2D replica scale and second-axis interpretation require explicit mapping",
                ));
            }
            let y = [x[1].neg(), x[0].clone(), Expr::integer(0)];
            return Ok(ex::add(
                &origin,
                &ex::add(&ex::scale(&x, &p[0]), &ex::scale(&y, &p[1])),
            ));
        }
        let scale = t.scales[0].clone().unwrap_or_else(Rational::one);
        if scale == Rational::zero() {
            return Err(error("Cartesian transformation scale is zero"));
        }
        let mut written = [None, None, None];
        for (axis, id) in written.iter_mut().zip(t.axes) {
            *axis = id
                .map(|id| self.source.direction_ratios(id, dec))
                .transpose()?;
        }
        let axes = rules::moved_axes(written)
            .ok_or_else(|| error("Cartesian transformation direction is zero"))?;
        let [x, y, z] = axes.map(|axis| ex::unit(&axis.map(Expr::rational)));
        let rotated = ex::add(
            &ex::add(&ex::scale(&x, &p[0]), &ex::scale(&y, &p[1])),
            &ex::scale(&z, &p[2]),
        );
        Ok(ex::add(
            &origin,
            &ex::scale(&rotated, &Expr::rational(scale)),
        ))
    }
}

fn polynomials(
    p: &[catallax_numbers::RealPoly; 4],
    vars: &[Expr],
    dec: &mut Decider,
) -> Result<Triple, MappingError> {
    let denominator = Expr::polynomial(&p[3], vars, dec)?;
    Ok([
        Expr::polynomial(&p[0], vars, dec)?.div(&denominator),
        Expr::polynomial(&p[1], vars, dec)?.div(&denominator),
        Expr::polynomial(&p[2], vars, dec)?.div(&denominator),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;
    use catallax_numbers::with_operation_budget;

    #[test]
    fn singular_offset_does_not_reserve_allowance_for_the_walk() {
        let u = Expr::parameter(0);
        let du = u.add(&u);
        let offset = chart(
            1,
            2,
            [u.mul(&u), Expr::parameter(1), du.div(&du.mul(&du).sqrt())],
        );
        let at = [
            [Rational::zero(), Rational::zero()],
            [Rational::one(), Rational::one()],
        ];
        let mut dec = Decider::default();
        let (sample, work) = with_operation_budget(8, || offset.sample_box(&at, 96, &mut dec));
        assert!(
            matches!(sample, Err(MappingError::Geometry(e)) if e.code == "numbers.operation-budget")
        );
        // Seven attempted steps and their checkpoint fit. The tree walk
        // then refuses its first debit; the compiled prefix did not refuse.
        assert_eq!((dec.stats().work, work.used), (7, 8));
        assert!(work.exhausted);
    }

    #[test]
    fn partial_sample_allowance_still_reaches_the_tree_domain_refusal() {
        let u = Expr::parameter(0);
        let chart = chart(1, 1, [u.div(&u), u.sin(), u.cos()]);
        let at = [[Rational::zero(), Rational::zero()]];
        let (walk, walk_work) =
            with_operation_budget(64, || chart.evaluate_box(&at, 96, &mut Decider::default()));
        let (sample, sample_work) =
            with_operation_budget(64, || chart.sample_box(&at, 96, &mut Decider::default()));
        for result in [walk, sample] {
            assert!(
                matches!(result, Err(MappingError::Geometry(e)) if e.code == "import.geometry-parameter-domain")
            );
        }
        // The compiled prefix attempted u and its reciprocal, then spent
        // one checkpoint. Neither unattempted turn displaced the tree walk.
        assert_eq!(sample_work.used, walk_work.used + 3);
        assert!(!sample_work.exhausted);
    }
}
